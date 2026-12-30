/***********************************************************************
/
/  GRID CLASS METHOD: ComputeHPSmoothnessAndOrder
/
/  PURPOSE:
/    Evaluates the 3-regime discontinuity/shock sensor S_patch (Lohner 1987
/    on density & effective total pressure + CW84 compressive shock
/    indicator + optional HII ionization-front check) and 5th-vs-2nd-order
/    truncation-error sensor E_trunc over active cells, assigning each
/    patch's hysteretic LocalReconstructionOrder and ActiveGhostZones.
/    Also provides the post-rebuild hierarchy impedance-buffer and
/    bottom-up EffectiveGhostZones pass across MPI ranks.
/
/  REFERENCES:
/    Colella & Woodward (1984), JCP 54, 174
/    Lohner (1987), CMAME 61, 323
/    Borges et al. (2008), JCP 227, 3191
/    Mignone (2014), JCP 270, 784
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#ifdef USE_GRACKLE
extern "C" {
#include "grackle.h"
}
#endif

#include <algorithm>
#include <cstddef>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoLevelPipeline.h"
#include "Hierarchy.h"
#include "HPRefinementParameters.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "rk/HPSmoothnessDevice.h"
#include "rk/RkReconstructHP.h"

namespace enzo::amr {

/* Test whether grids a and b touch or overlap within 0.5 * min(dx_a, dx_b),
   accounting for periodic wrapping across DomainLeftEdge..DomainRightEdge
   when MetaData specifies periodic boundary conditions along an axis. */
bool GridBoxesTouchOrOverlap(grid *a, grid *b, int rank, const TopGridData *meta) noexcept {
  if (a == nullptr || b == nullptr) {
    return false;
  }
  auto fallback_dx = [](grid *g, int d) noexcept -> FLOAT {
    const FLOAT dx = g->GetCellWidthSafe(d);
    if (dx > FLOAT(0.0)) {
      return dx;
    }
    const int ncells = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
    if (ncells > 0) {
      return (g->GetGridRightEdge(d) - g->GetGridLeftEdge(d)) / static_cast<FLOAT>(ncells);
    }
    return FLOAT(0.0);
  };
  const int ndim = (rank < MAX_DIMENSION) ? rank : MAX_DIMENSION;
  for (int d = 0; d < ndim; ++d) {
    const FLOAT dx = enzo::min(fallback_dx(a, d), fallback_dx(b, d));
    const FLOAT tol = FLOAT(0.5) * dx;
    const FLOAT al = a->GetGridLeftEdge(d);
    const FLOAT ar = a->GetGridRightEdge(d);
    const FLOAT bl = b->GetGridLeftEdge(d);
    const FLOAT br = b->GetGridRightEdge(d);
    bool overlap = !(ar + tol < bl || br + tol < al);
    if (!overlap && meta != nullptr && meta->LeftFaceBoundaryCondition[d] == periodic) {
      const FLOAT L = DomainRightEdge[d] - DomainLeftEdge[d];
      overlap =
          !(ar + L + tol < bl || br + tol < al + L) || !(ar + tol < bl + L || br + L + tol < al);
    }
    if (!overlap) {
      return false;
    }
  }
  return true;
}

/* Expand a per-grid binary flag array `mask[0..num_grids-1]` across all
   same-level touching connected components (BFS), including periodic seams
   when `meta` is non-null. */
void ExpandTouchingGridMask(grid *const *grids, int num_grids, const TopGridData *meta, int *mask) {
  if (grids == nullptr || mask == nullptr || num_grids < 2) {
    return;
  }
  std::vector<int> queue;
  queue.reserve(static_cast<std::size_t>(num_grids));
  for (int i = 0; i < num_grids; ++i) {
    if (mask[i] != 0 && grids[i] != nullptr) {
      queue.push_back(i);
    }
  }
  for (std::size_t head = 0; head < queue.size(); ++head) {
    grid *ga = grids[queue[head]];
    const int rank = ga->GetGridRank();
    for (int j = 0; j < num_grids; ++j) {
      if (mask[j] == 0 && grids[j] != nullptr &&
          GridBoxesTouchOrOverlap(ga, grids[j], rank, meta)) {
        mask[j] = 1;
        queue.push_back(j);
      }
    }
  }
}

}  // namespace enzo::amr

namespace {

/* Visit each same-level connected component of >= 2 touching grids (identical across MPI ranks). */
template <typename Fn>
void for_each_touching_component(grid *const *lv_grids, std::size_t n, const TopGridData *meta,
                                 Fn &&fn) {
  if (n < 2) {
    return;
  }
  std::vector<char> visited(n, 0);
  std::vector<std::size_t> comp;
  comp.reserve(n);
  for (std::size_t seed = 0; seed < n; ++seed) {
    if (visited[seed] || lv_grids[seed] == nullptr) {
      continue;
    }
    comp.clear();
    comp.push_back(seed);
    visited[seed] = 1;
    for (std::size_t head = 0; head < comp.size(); ++head) {
      grid *ga = lv_grids[comp[head]];
      const int rank = ga->GetGridRank();
      for (std::size_t j = 0; j < n; ++j) {
        if (!visited[j] && lv_grids[j] != nullptr &&
            enzo::amr::GridBoxesTouchOrOverlap(ga, lv_grids[j], rank, meta)) {
          visited[j] = 1;
          comp.push_back(j);
        }
      }
    }
    if (comp.size() >= 2) {
      fn(comp);
    }
  }
}

/* Enforce same-level CT connected-component min(LocalReconstructionOrder) consensus.
   When `preserve_eff_ghosts` is true, preserve any larger pre-existing EffectiveGhostZones
   rather than resetting it to `req_g`. */
void enforce_ct_order_consensus_level(grid *const *lv_grids, std::size_t n, const TopGridData *meta,
                                      bool preserve_eff_ghosts = false) {
  const int active_ct =
      enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ? MHD_CT_Method : CT_None;
  for_each_touching_component(lv_grids, n, meta, [&](const std::vector<std::size_t> &comp) {
    int p_comp = -1;
    for (std::size_t idx : comp) {
      const int o = lv_grids[idx]->GetLocalReconstructionOrder();
      if (o >= 0 && (p_comp < 0 || o < p_comp)) {
        p_comp = o;
      }
    }
    if (p_comp < 0) {
      return;
    }
    const int req_g = enzo::hp::required_active_ghosts(p_comp, HPParams, active_ct);
    for (std::size_t idx : comp) {
      lv_grids[idx]->SetLocalReconstructionOrder(p_comp);
      lv_grids[idx]->SetActiveGhostZones(req_g);
      const int eff_g =
          preserve_eff_ghosts ? enzo::max(req_g, lv_grids[idx]->GetEffectiveGhostZones()) : req_g;
      lv_grids[idx]->SetEffectiveGhostZones(eff_g);
    }
  });
}

/* Enforce the bottom-up parent-stencil lemma on `coarse_grids` against `fine_grids` so
   every coarse grid touching a fine child keeps enough EffectiveGhostZones for
   InterpolateBoundaryFromParent. */
void enforce_parent_stencil_ghosts_level(grid *const *coarse_grids, std::size_t n_coarse,
                                         grid *const *fine_grids, std::size_t n_fine,
                                         const TopGridData *meta, bool ct_active,
                                         bool preserve_existing) {
  if (coarse_grids == nullptr || n_coarse == 0 || fine_grids == nullptr || n_fine == 0) {
    return;
  }
  const bool global_hp_prolong = !ct_active && (InterpolationMethod == FourthOrderPPM5 ||
                                                InterpolationMethod == FifthOrderWENOZ);
  const int r = (RefineBy >= 1) ? RefineBy : 2;
  for (std::size_t ci = 0; ci < n_coarse; ++ci) {
    grid *cg = coarse_grids[ci];
    if (cg == nullptr) {
      continue;
    }
    int max_eff = preserve_existing
                      ? enzo::max(cg->GetActiveGhostZones(), cg->GetEffectiveGhostZones())
                      : cg->GetActiveGhostZones();
    const int rank = cg->GetGridRank();
    for (std::size_t fi = 0; fi < n_fine; ++fi) {
      grid *fg = fine_grids[fi];
      if (fg != nullptr && enzo::amr::GridBoxesTouchOrOverlap(cg, fg, rank, meta)) {
        /* InterpolateBoundaryFromParent fills all NumberOfGhostZones of child fg. */
        const int c_eff = NumberOfGhostZones;
        const int fg_ord = fg->GetLocalReconstructionOrder();
        const bool fine_needs_high_prolong = !ct_active && HPParams.use_high_order_prolong != 0 &&
                                             (fg_ord >= enzo::hp::kOrderHigh || fg_ord < 0);
        const int s_p = (global_hp_prolong || fine_needs_high_prolong) ? 2 : 1;
        const int eff_pair = enzo::hp::compute_effective_ghosts(
            NumberOfGhostZones, cg->GetActiveGhostZones(), c_eff, r, s_p);
        if (eff_pair > max_eff) {
          max_eff = eff_pair;
        }
      }
    }
    cg->SetEffectiveGhostZones(max_eff);
  }
}

/* Enforce same-level CT connected-component max(EffectiveGhostZones) consensus. */
void enforce_ct_ghost_consensus_level(grid *const *lv_grids, std::size_t n,
                                      const TopGridData *meta) {
  for_each_touching_component(lv_grids, n, meta, [&](const std::vector<std::size_t> &comp) {
    int eff_comp = 0;
    for (std::size_t idx : comp) {
      eff_comp = enzo::max(eff_comp, lv_grids[idx]->GetEffectiveGhostZones());
    }
    for (std::size_t idx : comp) {
      lv_grids[idx]->SetEffectiveGhostZones(eff_comp);
    }
  });
}

/* Promote an adjacent coarse patch's reconstruction order one tier above the
   neighboring fine patch (PC->PLM->Mid->High), clamped to max_order, to damp
   coarse-fine numerical impedance reflections. */
inline int promote_impedance_order(int p_fine, int max_order) noexcept {
  int target = enzo::hp::kOrderPLM;
  if (p_fine <= enzo::hp::kOrderPC) {
    target = enzo::hp::kOrderPLM;
  } else if (p_fine == enzo::hp::kOrderPLM) {
    target = enzo::hp::kOrderMid;
  } else {
    target = enzo::hp::kOrderHigh;
  }
  return enzo::min(max_order, target);
}

}  // namespace

/* Return the chemistry-aware per-grid work multiplier 1 + f_hydro*(C_order - 1)
   used for hp-refinement load balancing on this patch (1.0 when disabled). */
Real grid::ComputeHPGridWorkFactor() const noexcept {
  if (!HPParams.enabled) {
    return Real(1.0);
  }
  const int ord = (LocalReconstructionOrder >= 0)
                      ? LocalReconstructionOrder
                      : enzo::hp::order_for_recon_method(ReconstructionMethod);
  int use_grackle = 0;
#ifdef USE_GRACKLE
  use_grackle = (grackle_data != nullptr && grackle_data->use_grackle == TRUE) ? 1 : 0;
#endif
  return enzo::hp::compute_hp_grid_work_factor(ord, HPParams, TimeStepping, MultiSpecies,
                                               use_grackle);
}

/*
 * Purpose:
 *   Evaluates patch-level discontinuity/shock and truncation-error sensors on
 *   this grid and updates its hysteretic hp-refinement reconstruction order
 *   and active/effective ghost-zone widths.
 *
 * Physics & Discretization:
 *   Computes the 5-point extremum-preserving Lohner (1987) indicator on baryon
 *   density and effective total pressure P_eff = P_gas + B^2/2, the Colella &
 *   Woodward (1984) compressive shock flag, and an optional HII fraction jump
 *   (|Delta x_HII| > 0.3) to form SmoothnessMetric (S_patch). On unshocked
 *   patches, compares 5th-order (WENO5-Z Borges et al. 2008 / PPM5 Mignone
 *   2014) vs. 2nd-order van Leer PLM left states for TruncationErrorMetric.
 *
 * Algorithm Steps:
 *   Step 1: Verify local residency, resolve indices, and select device or host path.
 *   Step 2: Build SmoothnessSensorDesc for shared CPU/GPU evaluation.
 *   Step 3: Reduce per-cell max_axis smoothness, 256-bin histogram + bin_max, and E_trunc.
 *   Step 4: Extract S_q quantile, store MaxSmoothnessMetric & SmoothnessMetric, and classify.
 *
 * Residency & Invariants:
 *   Skips non-local or baryonless patches; dispatches directly on device when kBaryons is
 *   already device-resident to avoid unnecessary D2H transfers.
 */
int grid::ComputeHPSmoothnessAndOrder() {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields <= 0) {
    return SUCCESS;
  }
  // Step 1: Prefer device-resident evaluation when kBaryons is already valid on GPU.
  const bool run_on_device = enzo::target::gpu_active() &&
                             DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons);
  if (enzo::target::gpu_active() && !run_on_device) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }

  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = -1, B2Num = -1, B3Num = -1;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities in ComputeHPSmoothnessAndOrder.\n");
  }
  const int HIINum =
      (MultiSpecies > 0) ? FindField(HIIDensity, FieldType, NumberOfBaryonFields) : -1;
  const bool is_mhd = enzo::hydro::is_mhd(HydroMethod) && B1Num >= 0 && B2Num >= 0 && B3Num >= 0;

  // Step 2: Populate shared POD descriptor using device slab pointers or host BaryonField.
  enzo::hp::SmoothnessSensorDesc desc{};
  desc.rank = GridRank;
  for (int d = 0; d < 3; ++d) {
    desc.dims[d] = GridDimension[d];
    desc.start[d] = GridStartIndex[d];
    desc.end[d] = GridEndIndex[d];
  }
  desc.is_mhd = is_mhd ? 1 : 0;
  desc.high_recon = HPParams.high_scheme;
  desc.gm1 = (Gamma > Real(1.0)) ? (Gamma - Real(1.0)) : Real(0.0);
  desc.rho_floor = enzo::max(DensityFloor, Real(1.0e-20));
  desc.p_floor = Real(1.0e-20);
  desc.t_floor = enzo::max(TemperatureFloor, Real(1.0e-20));
  desc.shock_threshold = HPParams.shock_threshold;

  if (run_on_device) {
    const Real *d_slab = this->GetDeviceBaryonSlab();
    const std::size_t fstride = static_cast<std::size_t>(this->GetBaryonFieldStride());
    auto d_ptr = [&](int idx) noexcept -> const Real * {
      return (idx >= 0) ? (d_slab + static_cast<std::size_t>(idx) * fstride) : nullptr;
    };
    desc.rho = d_ptr(DensNum);
    desc.te = d_ptr(TENum);
    desc.ge = (DualEnergyFormalism && GENum >= 0) ? d_ptr(GENum) : nullptr;
    desc.vel[0] = d_ptr(Vel1Num);
    desc.vel[1] = (MaxVelocityIndex >= 2) ? d_ptr(Vel2Num) : nullptr;
    desc.vel[2] = (MaxVelocityIndex >= 3) ? d_ptr(Vel3Num) : nullptr;
    desc.b[0] = is_mhd ? d_ptr(B1Num) : nullptr;
    desc.b[1] = is_mhd ? d_ptr(B2Num) : nullptr;
    desc.b[2] = is_mhd ? d_ptr(B3Num) : nullptr;
    desc.hii = d_ptr(HIINum);
  } else {
    desc.rho = BaryonField[DensNum];
    desc.te = BaryonField[TENum];
    desc.ge = (DualEnergyFormalism && GENum >= 0) ? BaryonField[GENum] : nullptr;
    desc.vel[0] = BaryonField[Vel1Num];
    desc.vel[1] = (MaxVelocityIndex >= 2 && Vel2Num >= 0) ? BaryonField[Vel2Num] : nullptr;
    desc.vel[2] = (MaxVelocityIndex >= 3 && Vel3Num >= 0) ? BaryonField[Vel3Num] : nullptr;
    desc.b[0] = is_mhd ? BaryonField[B1Num] : nullptr;
    desc.b[1] = is_mhd ? BaryonField[B2Num] : nullptr;
    desc.b[2] = is_mhd ? BaryonField[B3Num] : nullptr;
    desc.hii = (HIINum >= 0) ? BaryonField[HIINum] : nullptr;
  }

  // Step 3: Accumulate 256-bin histogram + exact per-bin max and unshocked truncation error.
  Real s_max = Real(0.0);
  Real e_max = Real(0.0);
  std::uint64_t hist[enzo::hp::kSmoothHistBins] = {};
  Real bin_max[enzo::hp::kSmoothHistBins] = {};
  const std::int64_t n_active = static_cast<std::int64_t>(GridEndIndex[0] - GridStartIndex[0] + 1) *
                                static_cast<std::int64_t>(GridEndIndex[1] - GridStartIndex[1] + 1) *
                                static_cast<std::int64_t>(GridEndIndex[2] - GridStartIndex[2] + 1);

  bool used_device = false;
  if (run_on_device) {
    used_device = enzo::hp::compute_patch_smoothness_device(desc, s_max, e_max, hist, bin_max);
    if (!used_device) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      desc.rho = BaryonField[DensNum];
      desc.te = BaryonField[TENum];
      desc.ge = (DualEnergyFormalism && GENum >= 0) ? BaryonField[GENum] : nullptr;
      desc.vel[0] = BaryonField[Vel1Num];
      desc.vel[1] = (MaxVelocityIndex >= 2 && Vel2Num >= 0) ? BaryonField[Vel2Num] : nullptr;
      desc.vel[2] = (MaxVelocityIndex >= 3 && Vel3Num >= 0) ? BaryonField[Vel3Num] : nullptr;
      desc.b[0] = is_mhd ? BaryonField[B1Num] : nullptr;
      desc.b[1] = is_mhd ? BaryonField[B2Num] : nullptr;
      desc.b[2] = is_mhd ? BaryonField[B3Num] : nullptr;
      desc.hii = (HIINum >= 0) ? BaryonField[HIINum] : nullptr;
    }
  }
  // Fall back to host cell-by-cell sensor reduction when GPU path is inactive or unavailable.
  if (!used_device) {
    for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
      for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
        for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i) {
          Real s_cell = Real(0.0);
          Real e_cell = Real(0.0);
          enzo::hp::eval_smooth_cell(desc, i, j, k, s_cell, e_cell);
          Real s_val = Real(0.0);
          const int b = enzo::hp::smooth_bin_and_clamp(s_cell, s_val);
          hist[b] += 1u;
          if (s_val > bin_max[b]) {
            bin_max[b] = s_val;
          }
          if (s_val > s_max) {
            s_max = s_val;
          }
          if (e_cell > e_max) {
            e_max = e_cell;
          }
        }
      }
    }
  }

  // Step 4: Persist true max and quantile smoothness, then classify order and ghost widths.
  const Real s_q =
      enzo::hp::extract_smooth_quantile(hist, bin_max, n_active, s_max, HPParams.smooth_quantile);
  MaxSmoothnessMetric = s_max;
  SmoothnessMetric = s_q;
  TruncationErrorMetric = e_max;
  const int new_order =
      enzo::hp::classify_hp_order(SmoothnessMetric, e_max, LocalReconstructionOrder, HPParams);
  LocalReconstructionOrder = new_order;
  const int active_ct =
      enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ? MHD_CT_Method : CT_None;
  ActiveGhostZones = enzo::hp::required_active_ghosts(new_order, HPParams, active_ct);
  EffectiveGhostZones = ActiveGhostZones;
  return SUCCESS;
}

/*
 * Purpose:
 *   Hierarchy-wide post-rebuild coordinator that assigns hp-refinement order
 *   and ghost-zone requirements across all AMR levels and MPI ranks.
 *
 * Physics & Discretization:
 *   Synchronizes per-grid sensor orders and shock flags across ranks, applies
 *   a fine-to-coarse impedance-matching buffer on unshocked coarse neighbors to
 *   suppress wave reflections at order jumps, and enforces the bottom-up parent
 *   stencil lemma g_eff(parent) >= ceil(g_eff(child)/r) + s_prolong (G = 4).
 *
 * Algorithm Steps:
 *   Step 1: Gather active grid pointers per level across the hierarchy.
 *   Step 2: Evaluate smoothness/order on rank-local grids and MPI_Allreduce.
 *   Step 3: Promote unshocked coarse grids touching finer grids by one tier.
 *   Step 4: Compute bottom-up EffectiveGhostZones for child prolongation stencils.
 *
 * Residency & Invariants:
 *   Evaluates sensors only on ProcessorNumber == MyProcessorNumber and updates
 *   order/ghost metadata identically on every MPI rank via MPI_MAX allreduce.
 */
int ComputeHPOrderAndImpedanceHierarchy(LevelHierarchyEntry *LevelArray[],
                                        const TopGridData *MetaData) {
  if (!HPParams.enabled) {
    return SUCCESS;
  }

  /* Step 1: Collect all grids per level across the hierarchy. */
  std::vector<std::vector<grid *>> levels(static_cast<std::size_t>(MaximumRefinementLevel + 1));
  std::size_t total_grids = 0;
  for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
    for (LevelHierarchyEntry *t = LevelArray[lv]; t != nullptr; t = t->NextGridThisLevel) {
      if (t->GridData != nullptr) {
        levels[static_cast<std::size_t>(lv)].push_back(t->GridData);
        ++total_grids;
      }
    }
  }
  if (total_grids == 0) {
    return SUCCESS;
  }

  /* Step 2: Evaluate sensor on all rank-local grids and sync across ranks. */
  for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
    for (grid *g : levels[static_cast<std::size_t>(lv)]) {
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        if (g->ComputeHPSmoothnessAndOrder() == FAIL) {
          return FAIL;
        }
      }
    }
  }

  /* Broadcast order and bit-packed shock predicates (bit0=max, bit1=quantile) via MPI_BOR. */
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<int> ord_buf(total_grids, -1);
    std::vector<unsigned int> shk_buf(total_grids, 0u);
    std::size_t k = 0;
    for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
      for (grid *g : levels[static_cast<std::size_t>(lv)]) {
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          ord_buf[k] = g->GetLocalReconstructionOrder();
          const unsigned int bit_max =
              (g->GetMaxSmoothnessMetric() > HPParams.shock_threshold) ? 1u : 0u;
          const unsigned int bit_q =
              (g->GetSmoothnessMetric() > HPParams.shock_threshold) ? 2u : 0u;
          shk_buf[k] = bit_max | bit_q;
        }
        ++k;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, ord_buf.data(), static_cast<int>(total_grids), MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, shk_buf.data(), static_cast<int>(total_grids), MPI_UNSIGNED,
                  MPI_BOR, MPI_COMM_WORLD);
    k = 0;
    for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
      for (grid *g : levels[static_cast<std::size_t>(lv)]) {
        const int o = ord_buf[k];
        g->SetLocalReconstructionOrder(o);
        if (o >= 0) {
          const int active_ct =
              enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ? MHD_CT_Method : CT_None;
          g->SetActiveGhostZones(enzo::hp::required_active_ghosts(o, HPParams, active_ct));
          g->SetEffectiveGhostZones(g->GetActiveGhostZones());
        }
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          g->SetMaxSmoothnessMetric(
              ((shk_buf[k] & 1u) != 0u) ? (HPParams.shock_threshold + Real(0.1)) : Real(0.0));
          g->SetSmoothnessMetric(((shk_buf[k] & 2u) != 0u) ? (HPParams.shock_threshold + Real(0.1))
                                                           : Real(0.0));
        }
        ++k;
      }
    }
  }
#endif

  /* Step 3: Impedance-matching buffer (coarse unshocked patch >= min(max_order, fine + 1)). */
  if (HPParams.impedance_buffer_layers > 0) {
    for (int lv = MaximumRefinementLevel - 1; lv >= 0; --lv) {
      const auto &fine_vec = levels[static_cast<std::size_t>(lv + 1)];
      if (fine_vec.empty()) {
        continue;
      }
      for (grid *cg : levels[static_cast<std::size_t>(lv)]) {
        if (cg->GetSmoothnessMetric() > HPParams.shock_threshold) {
          continue;
        }
        int p_cur = cg->GetLocalReconstructionOrder();
        const int rank = cg->GetGridRank();
        for (grid *fg : fine_vec) {
          if (enzo::amr::GridBoxesTouchOrOverlap(cg, fg, rank, MetaData)) {
            const int p_req =
                promote_impedance_order(fg->GetLocalReconstructionOrder(), HPParams.max_order);
            if (p_req > p_cur) {
              p_cur = p_req;
            }
          }
        }
        if (p_cur > cg->GetLocalReconstructionOrder()) {
          const int active_ct =
              enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ? MHD_CT_Method : CT_None;
          cg->SetLocalReconstructionOrder(p_cur);
          cg->SetActiveGhostZones(enzo::hp::required_active_ghosts(p_cur, HPParams, active_ct));
          cg->SetEffectiveGhostZones(cg->GetActiveGhostZones());
        }
      }
    }
  }

  /* Step 3b: Enforce same-level connected-component LocalReconstructionOrder consensus (min)
     for staggered Constrained Transport so abutting sibling patches compute identical shared-edge
     EMFs across MPI/subgrid seams. */
  const bool ct_active = enzo::hydro::is_mhd_ct(HydroMethod);
  if (ct_active) {
    for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
      auto &lv_grids = levels[static_cast<std::size_t>(lv)];
      enforce_ct_order_consensus_level(lv_grids.data(), lv_grids.size(), MetaData);
    }
  }

  /* Step 4: Bottom-up EffectiveGhostZones enforcing parent-stencil lemma (G = 4). */
  for (int lv = MaximumRefinementLevel - 1; lv >= 0; --lv) {
    auto &coarse_vec = levels[static_cast<std::size_t>(lv)];
    const auto &fine_vec = levels[static_cast<std::size_t>(lv + 1)];
    if (fine_vec.empty()) {
      continue;
    }
    enforce_parent_stencil_ghosts_level(coarse_vec.data(), coarse_vec.size(), fine_vec.data(),
                                        fine_vec.size(), MetaData, ct_active,
                                        /*preserve_existing=*/false);
  }

  /* Step 4b: Propagate max EffectiveGhostZones across touching same-level CT components so
     sibling patches use identical ct_emf_pad and stencil clamping along shared faces/edges. */
  if (ct_active) {
    for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
      auto &lv_grids = levels[static_cast<std::size_t>(lv)];
      enforce_ct_ghost_consensus_level(lv_grids.data(), lv_grids.size(), MetaData);
    }
  }

  return SUCCESS;
}

/*
 * Purpose:
 *   Lazily initializes unset LocalReconstructionOrder (< 0) across all grids on
 *   a single AMR level (e.g., after an ASCII hierarchy restart or CheckpointRestart
 *   when RebuildHierarchy did not run first), synchronizes orders across MPI ranks,
 *   and enforces same-level CT connected-component order and EffectiveGhostZones
 *   consensus so abutting sibling patches compute identical shared-edge EMFs.
 *
 * Preconditions:
 *   Collective across MPI ranks; halos on `grids[0..num_grids-1]` must already be
 *   populated (e.g., via SetBoundaryConditions at EvolveLevel entry).
 */
int ComputeHPOrderAndCTConsensusForLevel(grid *const *grids, int num_grids,
                                         const TopGridData *MetaData,
                                         LevelHierarchyEntry *fine_level) {
  if (!HPParams.enabled || grids == nullptr || num_grids <= 0) {
    return SUCCESS;
  }
  int local_fail = 0;
  for (int i = 0; i < num_grids; ++i) {
    grid *g = grids[i];
    if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber &&
        g->GetLocalReconstructionOrder() < 0) {
      if (g->ComputeHPSmoothnessAndOrder() == FAIL) {
        local_fail = 1;
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int global_fail = local_fail;
    MPI_Allreduce(&local_fail, &global_fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    local_fail = global_fail;
  }
#endif
  if (local_fail != 0) {
    return FAIL;
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<int> ord_buf(static_cast<std::size_t>(num_grids), -1);
    std::vector<int> eff_buf(static_cast<std::size_t>(num_grids), 0);
    for (int i = 0; i < num_grids; ++i) {
      grid *g = grids[i];
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
        ord_buf[static_cast<std::size_t>(i)] = g->GetLocalReconstructionOrder();
        eff_buf[static_cast<std::size_t>(i)] = g->GetEffectiveGhostZones();
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, ord_buf.data(), num_grids, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, eff_buf.data(), num_grids, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    const int active_ct =
        enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ? MHD_CT_Method : CT_None;
    for (int i = 0; i < num_grids; ++i) {
      grid *g = grids[i];
      if (g == nullptr) {
        continue;
      }
      const int o = ord_buf[static_cast<std::size_t>(i)];
      g->SetLocalReconstructionOrder(o);
      if (o >= 0) {
        const int req_g = enzo::hp::required_active_ghosts(o, HPParams, active_ct);
        g->SetActiveGhostZones(req_g);
        g->SetEffectiveGhostZones(enzo::max(req_g, eff_buf[static_cast<std::size_t>(i)]));
      }
    }
  }
#endif
  const bool ct_active = enzo::hydro::is_mhd_ct(HydroMethod);
  const std::size_t n = static_cast<std::size_t>(num_grids);
  if (ct_active) {
    enforce_ct_order_consensus_level(grids, n, MetaData, /*preserve_eff_ghosts=*/true);
  }
  if (fine_level != nullptr) {
    std::vector<grid *> fine_grids;
    for (LevelHierarchyEntry *t = fine_level; t != nullptr; t = t->NextGridThisLevel) {
      if (t->GridData != nullptr) {
        fine_grids.push_back(t->GridData);
      }
    }
    enforce_parent_stencil_ghosts_level(grids, n, fine_grids.data(), fine_grids.size(), MetaData,
                                        ct_active, /*preserve_existing=*/true);
  }
  if (ct_active) {
    enforce_ct_ghost_consensus_level(grids, n, MetaData);
  }
  return SUCCESS;
}
