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
#include "Hierarchy.h"
#include "HPRefinementParameters.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "rk/RkReconstructHP.h"

namespace {

/* Compute the left-biased 2nd-order PLM face state at i+1/2 using the
   harmonic van Leer slope limiter (returns q0 at local extrema). */
inline Real plm_left_vanleer(Real qm1, Real q0, Real qp1) noexcept {
  const Real dl = q0 - qm1;
  const Real dr = qp1 - q0;
  if (dl * dr <= Real(0.0)) {
    return q0;
  }
  const Real slope = Real(2.0) * dl * dr / (dl + dr);
  return q0 + Real(0.5) * slope;
}

/* Test whether grids a and b touch or overlap within 0.5 * min(dx_a, dx_b),
   accounting for periodic wrapping across DomainLeftEdge..DomainRightEdge
   when MetaData specifies periodic boundary conditions along an axis. */
inline bool grid_boxes_touch_or_overlap(grid *a, grid *b, int rank,
                                        const TopGridData *meta) noexcept {
  for (int d = 0; d < rank; ++d) {
    const FLOAT dx = enzo::min(a->GetCellWidth(d, 0), b->GetCellWidth(d, 0));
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
 *   Step 1: Verify local residency, stage baryons on host, and bind field views.
 *   Step 2: Define effective total pressure and 5th-vs-2nd truncation lambdas.
 *   Step 3: Sweep interior cells along each axis to accumulate S_patch & E_trunc.
 *   Step 4: Classify hysteretic LocalReconstructionOrder and required ghost widths.
 *
 * Residency & Invariants:
 *   Skips non-local or baryonless patches; calls RequireOnHost read-only for
 *   kBaryons when GPU execution is active and honors DualEnergyFormalism/MHD.
 */
int grid::ComputeHPSmoothnessAndOrder() {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields <= 0) {
    return SUCCESS;
  }
  // Step 1: Stage baryon fields to host if GPU-resident and resolve indices.
  if (enzo::target::gpu_active()) {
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
  const int v_idx[3] = {Vel1Num, Vel2Num, Vel3Num};
  const int d0 = GridDimension[0];
  const int d1 = GridDimension[1];
  const std::size_t s_axis[3] = {std::size_t(1), static_cast<std::size_t>(d0),
                                 static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1)};
  const Real *rho_arr = BaryonField[DensNum];
  const Real *te_arr = BaryonField[TENum];
  const Real *ge_arr = (DualEnergyFormalism && GENum >= 0) ? BaryonField[GENum] : nullptr;
  const Real *vx_arr = BaryonField[Vel1Num];
  const Real *vy_arr = (MaxVelocityIndex >= 2 && Vel2Num >= 0) ? BaryonField[Vel2Num] : nullptr;
  const Real *vz_arr = (MaxVelocityIndex >= 3 && Vel3Num >= 0) ? BaryonField[Vel3Num] : nullptr;
  const Real *b1_arr = is_mhd ? BaryonField[B1Num] : nullptr;
  const Real *b2_arr = is_mhd ? BaryonField[B2Num] : nullptr;
  const Real *b3_arr = is_mhd ? BaryonField[B3Num] : nullptr;
  const Real *hii_arr = (HIINum >= 0) ? BaryonField[HIINum] : nullptr;

  const Real gm1 = (Gamma > Real(1.0)) ? (Gamma - Real(1.0)) : Real(0.0);
  const Real rho_floor = enzo::max(DensityFloor, Real(1.0e-20));
  const Real p_floor = Real(1.0e-20);
  const int high_recon = HPParams.high_scheme;

  // Step 2: Define P_eff = P_gas + B^2/2 (respecting DualEnergyFormalism and Gamma > 1)
  // and 5th-vs-2nd-order scalar truncation-error normalized by max(|q0|, q_ref).
  auto peff_at = [&](std::size_t c) noexcept -> Real {
    const Real rho = enzo::max(rho_arr[c], rho_floor);
    const Real vx = vx_arr[c];
    const Real vy = (vy_arr != nullptr) ? vy_arr[c] : Real(0.0);
    const Real vz = (vz_arr != nullptr) ? vz_arr[c] : Real(0.0);
    Real me = Real(0.0);
    if (is_mhd) {
      const Real bx = b1_arr[c];
      const Real by = b2_arr[c];
      const Real bz = b3_arr[c];
      me = Real(0.5) * (bx * bx + by * by + bz * bz);
    }
    Real p_gas = Real(0.0);
    if (ge_arr != nullptr && gm1 > Real(0.0)) {
      p_gas = gm1 * rho * enzo::max(ge_arr[c], Real(0.0));
    } else if (gm1 > Real(0.0)) {
      const Real ke = Real(0.5) * (vx * vx + vy * vy + vz * vz);
      p_gas = gm1 * enzo::max(rho * (te_arr[c] - ke) - me, Real(0.0));
    } else {
      p_gas = rho * enzo::max(TemperatureFloor, Real(1.0e-20));
    }
    return enzo::max(p_gas + me, p_floor);
  };

  // Compare high-order (WENO5-Z/PPM5) vs. 2nd-order PLM left state on a clamped 5-pt stencil.
  auto check_trunc = [&](const Real *arr, int i, int j, int k, int axis,
                         Real q_ref) noexcept -> Real {
    if (arr == nullptr) {
      return Real(0.0);
    }
    const int coord[3] = {i, j, k};
    const int pos = coord[axis];
    const int hi = GridDimension[axis] - 1;
    auto cl = [&](int off) noexcept -> std::size_t {
      int p = pos + off;
      if (p < 0)
        p = 0;
      if (p > hi)
        p = hi;
      int cc[3] = {i, j, k};
      cc[axis] = p;
      return static_cast<std::size_t>(cc[0]) + static_cast<std::size_t>(cc[1]) * s_axis[1] +
             static_cast<std::size_t>(cc[2]) * s_axis[2];
    };
    const Real qm2 = arr[cl(-2)];
    const Real qm1 = arr[cl(-1)];
    const Real q0 = arr[cl(0)];
    const Real qp1 = arr[cl(1)];
    const Real qp2 = arr[cl(2)];
    Real q5_l = q0, q5_r = q0;
    enzo::rk::hp::reconstruct_scalar_hp(high_recon, qm2, qm1, q0, qp1, qp2, Real(0.0), q5_l, q5_r);
    const Real q2_l = plm_left_vanleer(qm1, q0, qp1);
    const Real denom = enzo::max(enzo::abs(q0), q_ref);
    if (!(denom > Real(0.0))) {
      return Real(0.0);
    }
    return enzo::abs(q5_l - q2_l) / denom;
  };

  Real s_max = Real(0.0);
  Real e_max = Real(0.0);

  // Step 3: Sweep active interior cells and all coordinate axes with clamped stencils.
  for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; ++k) {
    for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; ++j) {
      for (int i = GridStartIndex[0]; i <= GridEndIndex[0]; ++i) {
        const std::size_t c = static_cast<std::size_t>(i) +
                              static_cast<std::size_t>(j) * s_axis[1] +
                              static_cast<std::size_t>(k) * s_axis[2];
        const int coord[3] = {i, j, k};
        for (int axis = 0; axis < GridRank; ++axis) {
          const int pos = coord[axis];
          const int hi = GridDimension[axis] - 1;
          auto idx_off = [&](int off) noexcept -> std::size_t {
            int p = pos + off;
            if (p < 0)
              p = 0;
            if (p > hi)
              p = hi;
            int cc[3] = {i, j, k};
            cc[axis] = p;
            return static_cast<std::size_t>(cc[0]) + static_cast<std::size_t>(cc[1]) * s_axis[1] +
                   static_cast<std::size_t>(cc[2]) * s_axis[2];
          };
          const std::size_t cm2 = idx_off(-2);
          const std::size_t cm1 = idx_off(-1);
          const std::size_t cp1 = idx_off(1);
          const std::size_t cp2 = idx_off(2);

          // Combine Lohner density/pressure sensors, CW84 shock flag, and HII jump.
          const Real l_rho = enzo::hp::lohner_indicator_5pt(rho_arr[cm2], rho_arr[cm1], rho_arr[c],
                                                            rho_arr[cp1], rho_arr[cp2], rho_floor);
          const Real pm2 = peff_at(cm2);
          const Real pm1 = peff_at(cm1);
          const Real p0 = peff_at(c);
          const Real pp1 = peff_at(cp1);
          const Real pp2 = peff_at(cp2);
          const Real l_p = enzo::hp::lohner_indicator_5pt(pm2, pm1, p0, pp1, pp2, p_floor);

          const Real *va = (v_idx[axis] >= 0) ? BaryonField[v_idx[axis]] : nullptr;
          Real cw_shock = Real(0.0);
          if (va != nullptr) {
            cw_shock = enzo::hp::patch_shock_indicator(pm2, pm1, pp1, pp2, va[cm1], va[cp1]);
          }
          Real ion_jump = Real(0.0);
          if (hii_arr != nullptr) {
            const Real x_l = hii_arr[cm1] / enzo::max(rho_arr[cm1], rho_floor);
            const Real x_r = hii_arr[cp1] / enzo::max(rho_arr[cp1], rho_floor);
            if (enzo::abs(x_r - x_l) > Real(0.3)) {
              ion_jump = Real(1.0);
            }
          }
          const Real s_cell = enzo::max(enzo::max(l_rho, l_p), enzo::max(cw_shock, ion_jump));
          if (s_cell > s_max) {
            s_max = s_cell;
          }

          /* Truncation error only matters if patch is not already shock-flagged. */
          if (s_max < HPParams.shock_threshold) {
            Real e_cell = check_trunc(rho_arr, i, j, k, axis, rho_floor);
            e_cell = enzo::max(e_cell, check_trunc(vx_arr, i, j, k, axis, Real(1.0e-3)));
            e_cell = enzo::max(e_cell, check_trunc(vy_arr, i, j, k, axis, Real(1.0e-3)));
            e_cell = enzo::max(e_cell, check_trunc(vz_arr, i, j, k, axis, Real(1.0e-3)));
            e_cell = enzo::max(e_cell, check_trunc(te_arr, i, j, k, axis, Real(1.0e-3)));
            if (is_mhd) {
              e_cell = enzo::max(e_cell, check_trunc(b1_arr, i, j, k, axis, Real(1.0e-6)));
              e_cell = enzo::max(e_cell, check_trunc(b2_arr, i, j, k, axis, Real(1.0e-6)));
              e_cell = enzo::max(e_cell, check_trunc(b3_arr, i, j, k, axis, Real(1.0e-6)));
            }
            if (e_cell > e_max) {
              e_max = e_cell;
            }
          }
        }
      }
    }
  }

  // Step 4: Update hysteretic order and active/effective ghost widths.
  SmoothnessMetric = s_max;
  TruncationErrorMetric = e_max;
  const int new_order =
      enzo::hp::classify_hp_order(s_max, e_max, LocalReconstructionOrder, HPParams);
  LocalReconstructionOrder = new_order;
  ActiveGhostZones = enzo::hp::required_active_ghosts(new_order, HPParams);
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

  /* Broadcast (LocalReconstructionOrder, SmoothnessMetric > shock_threshold) across ranks. */
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    std::vector<int> ord_buf(total_grids, -1);
    std::vector<int> shk_buf(total_grids, 0);
    std::size_t k = 0;
    for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
      for (grid *g : levels[static_cast<std::size_t>(lv)]) {
        if (g->ReturnProcessorNumber() == MyProcessorNumber) {
          ord_buf[k] = g->GetLocalReconstructionOrder();
          shk_buf[k] = (g->GetSmoothnessMetric() > HPParams.shock_threshold) ? 1 : 0;
        }
        ++k;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, ord_buf.data(), static_cast<int>(total_grids), MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, shk_buf.data(), static_cast<int>(total_grids), MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);
    k = 0;
    for (int lv = 0; lv <= MaximumRefinementLevel; ++lv) {
      for (grid *g : levels[static_cast<std::size_t>(lv)]) {
        const int o = ord_buf[k];
        g->SetLocalReconstructionOrder(o);
        if (o >= 0) {
          g->SetActiveGhostZones(enzo::hp::required_active_ghosts(o, HPParams));
          g->SetEffectiveGhostZones(g->GetActiveGhostZones());
        }
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          g->SetSmoothnessMetric((shk_buf[k] != 0) ? (HPParams.shock_threshold + Real(0.1))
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
          if (grid_boxes_touch_or_overlap(cg, fg, rank, MetaData)) {
            const int p_req =
                promote_impedance_order(fg->GetLocalReconstructionOrder(), HPParams.max_order);
            if (p_req > p_cur) {
              p_cur = p_req;
            }
          }
        }
        if (p_cur > cg->GetLocalReconstructionOrder()) {
          cg->SetLocalReconstructionOrder(p_cur);
          cg->SetActiveGhostZones(enzo::hp::required_active_ghosts(p_cur, HPParams));
          cg->SetEffectiveGhostZones(cg->GetActiveGhostZones());
        }
      }
    }
  }

  /* Step 4: Bottom-up EffectiveGhostZones enforcing parent-stencil lemma (G = 4). */
  for (int lv = MaximumRefinementLevel - 1; lv >= 0; --lv) {
    const auto &fine_vec = levels[static_cast<std::size_t>(lv + 1)];
    if (fine_vec.empty()) {
      continue;
    }
    for (grid *cg : levels[static_cast<std::size_t>(lv)]) {
      int max_eff = cg->GetActiveGhostZones();
      const int rank = cg->GetGridRank();
      const bool global_hp_prolong =
          (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ);
      for (grid *fg : fine_vec) {
        if (grid_boxes_touch_or_overlap(cg, fg, rank, MetaData)) {
          /* InterpolateBoundaryFromParent fills all NumberOfGhostZones of child fg. */
          const int c_eff = NumberOfGhostZones;
          const int s_p =
              (global_hp_prolong || (HPParams.use_high_order_prolong != 0 &&
                                     fg->GetLocalReconstructionOrder() >= enzo::hp::kOrderHigh))
                  ? 2
                  : 1;
          const int r = (RefineBy >= 1) ? RefineBy : 2;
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

  return SUCCESS;
}
