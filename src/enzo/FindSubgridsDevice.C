/***********************************************************************
/
/  GPU LEVEL-PIPELINE SUBGRID FINDING (FindSubgridsLevelDevice)
/
/  PURPOSE:
/    Fused device-resident flagging (Methods 2, 4, 6), buffer zones,
/    static/refine regions, active-mask compaction, and per-grid
/    ProtoSubgrid construction. Extracted from
/    Grid_FlagCellsToBeRefinedByMass.C so single-grid flagging stays
/    focused on host/device baryon & particle mass checks.
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "FindSubgridsDeviceInternal.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "phys_constants.h"

int FindField(int f, int farray[], int n);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace {

using enzo::amr::subgrid_detail::FlagGridDesc;
using enzo::amr::subgrid_detail::kMaxGpuStaticBoxes;
using enzo::amr::subgrid_detail::StaticBoxDesc;

}  // namespace

// Populate ProtoSubgrid metadata (rank, edges, active bounds) from grid g and widen the
// 1-byte active-zone mask into a newly allocated int GridFlaggingField owned by ps.
// Host-only; mask must contain prod(EndIndex[d] - StartIndex[d] + 1) entries.
void enzo::level::LevelPipeline::InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g,
                                                          const std::uint8_t *mask) {
  ps->GridRank = g->GridRank;
  int size = 1;
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    ps->GridLeftEdge[dim] = g->GridLeftEdge[dim];
    ps->GridRightEdge[dim] = g->GridRightEdge[dim];
    ps->StartIndex[dim] = g->GridStartIndex[dim];
    ps->EndIndex[dim] = g->GridEndIndex[dim];
    ps->GridDimension[dim] = ps->EndIndex[dim] - ps->StartIndex[dim] + 1;
    size *= ps->GridDimension[dim];
  }
  ps->GridFlaggingField = new int[size];
  for (int i = 0; i < size; ++i) {
    ps->GridFlaggingField[i] = static_cast<int>(mask[i]);
  }
}

// Purpose & pipeline role:
//   Level-batched GPU replacement for single-grid flagging and subgrid discovery
//   (Grid_FlagCellsToBeRefinedByMass.C path). Evaluates flagging Methods 0/2/4/6/8, buffer
//   dilation, RefineRegion clipping, and StaticRefineRegion boxes on device into 1-byte
//   active masks, then delegates device-resident Berger-Rigoutsos wave-BFS / 1-warp subtree
//   splitting to run_wave_bfs_and_create_subgrids. Returns false without modifying hierarchy
//   links when runtime modes or grid layouts fall outside the fused kernel contract.
//
// Physics, equations & layout:
//   Method 2 flags rho * cell_vol > MinimumMassForRefinement * RefineBy^(level * exp).
//   Method 4 tests a 1-bit-per-cell PMFF bitmask (32x smaller H2D if host-packed, or
//   device-resident from RH_FlagDep); AND-mode masks Methods 2/6 when must-refine
//   particles restrict refinement. Method 6 flags dx^2 > jl_sq * T / rho with
//   jl_sq = (Gamma * pi * k_B / (G * rho_unit * Mu * m_H * L_unit^2)) / safety^2, using
//   JeansRefinementColdTemperature or ideal/multi-species EOS (H2 effective gamma via
//   enzo::eos::compute_h2_gamma_eff for MultiSpecies > 1, metal weight 1/16). Kernel 1
//   evaluates only the tight [gs - nbuf .. ge + nbuf] sub-box needed by Kernel 2. Kernel 2
//   dilates by (2 * NumberOfBufferZones + 1)^3 inside RefineRegion, ORs up to
//   kMaxGpuStaticBoxes (8) static boxes per grid, and aggregates counts via warp ballot.
//
// Algorithm steps:
//   Step 1: Screen runtime options/flagging methods and validate local 3D grids.
//   Step 2: Acquire/pack PMFF bitmask, build FlagGridDesc descriptors & 256-cell offsets.
//   Step 3: Stage inputs via StagingPack and allocate 1-byte d_raw/d_act device scratch.
//   Step 4: Run Kernel 1 (Methods 2/4/6 on tight stencil sub-box into d_raw; 0 B D2H).
//   Step 5: Run Kernel 2 (dilation, RefineRegion, static boxes, warp-aggregated counts).
//   Step 6: Download per-grid flagged counts (4 * nloc B) and gather flagged grid indices.
//   Step 7: Run device-resident wave-BFS / 1-warp subtree splitting & subgrid creation.
//
// Residency & invariants:
//   Local ranks only (ProcessorNumber == MyProcessorNumber; no MPI collectives). Device
//   baryon slabs are kReadOnly; ScopedDevPmffGuard releases external PMFF bitmasks on all
//   exits. Tile offsets align each grid to 256 cells for warp-uniform batch dispatch.
bool enzo::level::LevelPipeline::FindSubgridsLevelDevice(HierarchyEntry *Grids[], int count,
                                                         int level, std::int64_t &TotalFlaggedCells,
                                                         int &FlaggedGrids) {
  // Step 1: Screen unsupported runtime/physics modes before mutating grid links.
  if (!enzo::target::gpu_active() || count <= 0 || Grids == NULL) {
    return false;
  }
  if (level >= MaximumRefinementLevel) {
    for (int j = 0; j < count; ++j) {
      Grids[j]->NextGridNextLevel = NULL;
    }
    return true;
  }
  if (MultiRefineRegionGeometry[0] >= 0) {
    return false;
  }
  if (ProblemType == 60 || ProblemType == 61 || ProblemType == 7 || ProblemType == 28 ||
      ProblemType == 31) {
    return false;
  }
  if (EOSType != 0 || (HydroMethod == MHD_Li && EOSType == 3) || GadgetEquilibriumCooling ||
      CRModel || HydroMethod == Zeus_Hydro || enzo::hydro::is_mhd(HydroMethod)) {
    return false;
  }
  if (NumberOfBufferZones < 0 || NumberOfBufferZones > 2) {
    return false;
  }

  /* Verify all active CellFlaggingMethods are in {0, 2, 4, 6, 8}. */
  int m2_idx = -1, m4_idx = -1;
  bool has_m6 = false, has_valid = false;
  bool ParticleRefinementOnly = true;
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    const int cm = CellFlaggingMethod[m];
    if (cm == INT_UNDEFINED) {
      continue;
    }
    ParticleRefinementOnly &= (cm == 4 || cm == 8);
    if (cm == 0) {
      has_valid = true;
    } else if (cm == 2) {
      m2_idx = m;
      has_valid = true;
    } else if (cm == 4) {
      m4_idx = m;
      has_valid = true;
    } else if (cm == 6) {
      has_m6 = true;
      has_valid = true;
    } else if (cm == 8) {
      has_valid = true;
    } else {
      return false;
    }
  }
  if (!has_valid) {
    return false;
  }

  // Combine Method 4 / must-refine particle predicates: when must-refine particles
  // restrict refinement on this level, Method 4 acts as an AND mask over Methods 2/6.
  const bool RestrictFlaggingToMustRefineParticles = (level == MustRefineParticlesRefineToLevel) &&
                                                     (MustRefineParticlesCreateParticles > 0) &&
                                                     (!ParticleRefinementOnly);
  const bool allow_non_m4 =
      (level >= MustRefineParticlesRefineToLevel || MustRefineParticlesCreateParticles == 0);
  const bool run_m2 = (m2_idx >= 0) && allow_non_m4;
  const bool run_m6 = has_m6 && allow_non_m4;
  const bool run_m4_or = (m4_idx >= 0) && !RestrictFlaggingToMustRefineParticles;
  const bool run_m4_and = (m4_idx >= 0) && RestrictFlaggingToMustRefineParticles;
  const bool need_pmff = run_m4_or || run_m4_and;
  const bool do_static =
      (MustRefineParticlesCreateParticles != 3 && MustRefineParticlesCreateParticles != 4);

  /* Validate all local grids before mutating any state. */
  std::vector<HierarchyEntry *> local_entries;
  std::vector<grid *> local_grid_ptrs;
  local_entries.reserve(static_cast<std::size_t>(count));
  local_grid_ptrs.reserve(static_cast<std::size_t>(count));
  for (int j = 0; j < count; ++j) {
    grid *g = Grids[j]->GridData;
    if (g->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (g->GridRank != 3 || g->NumberOfBaryonFields <= 0) {
      enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask();
      return false;
    }
    if (NumberOfBufferZones > 1) {
      for (int d = 0; d < 3; ++d) {
        if (g->GridStartIndex[d] < NumberOfBufferZones + 1 ||
            g->GridEndIndex[d] + NumberOfBufferZones + 1 >= g->GridDimension[d]) {
          enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask();
          return false;
        }
      }
    }
    local_entries.push_back(Grids[j]);
    local_grid_ptrs.push_back(g);
  }

  // Try reusing the device-resident PMFF bitmask deposited by RH_FlagDep; RAII guard
  // guarantees release on every early fallback exit.
  const int nloc = static_cast<int>(local_entries.size());
  const std::uint32_t *d_pmff_bits_ext = nullptr;
  std::vector<std::int64_t> dev_pmff_word_offs(static_cast<std::size_t>(nloc), -1);
  const bool use_dev_pmff = need_pmff && enzo::level::LevelPipeline::TryConsumeDevicePMFFBitmask(
                                             level, local_grid_ptrs.data(), nloc, d_pmff_bits_ext,
                                             dev_pmff_word_offs.data());
  struct ScopedDevPmffGuard {
    ~ScopedDevPmffGuard() noexcept { enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask(); }
  } dev_pmff_guard;

  if (need_pmff && !use_dev_pmff) {
    for (int gi = 0; gi < nloc; ++gi) {
      if (local_grid_ptrs[static_cast<std::size_t>(gi)]->ParticleMassFlaggingField == NULL) {
        return false;
      }
    }
  }

  for (int j = 0; j < count; ++j) {
    Grids[j]->NextGridNextLevel = NULL;
  }

  if (nloc == 0) {
    return true;
  }

  // Step 2: Compute level-scaled mass thresholds and build per-grid descriptors.
  const Real thresh2 =
      run_m2 ? static_cast<Real>(
                   MinimumMassForRefinement[m2_idx] *
                   enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[m2_idx]))
             : Real(0.0);
  const Real thresh4 =
      need_pmff ? static_cast<Real>(
                      MinimumMassForRefinement[m4_idx] *
                      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[m4_idx]))
                : Real(0.0);

  /* Pack ParticleMassFlaggingField into a 1-bit-per-cell mask on host (32x smaller H2D) only
     when GPU-deposited device PMFF bitmask was not already produced by RH_FlagDep. */
  std::vector<std::vector<std::uint32_t>> per_grid_bits(static_cast<std::size_t>(nloc));
  std::vector<std::uint8_t> per_grid_any_pmff(static_cast<std::size_t>(nloc), 0);
  if (need_pmff && !use_dev_pmff) {
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < nloc; ++gi) {
      grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
      const int gsize = g->GridDimension[0] * g->GridDimension[1] * g->GridDimension[2];
      const Real *pmff = g->ParticleMassFlaggingField;
      bool any_hit = false;
      for (int c = 0; c < gsize; ++c) {
        if (pmff[c] > thresh4) {
          any_hit = true;
          break;
        }
      }
      if (any_hit) {
        const std::size_t nwords = static_cast<std::size_t>((gsize + 31) >> 5);
        auto &bits = per_grid_bits[static_cast<std::size_t>(gi)];
        bits.assign(nwords, 0u);
        for (int c = 0; c < gsize; ++c) {
          if (pmff[c] > thresh4) {
            bits[static_cast<std::size_t>(c >> 5)] |= (1u << (c & 31));
          }
        }
        per_grid_any_pmff[static_cast<std::size_t>(gi)] = 1;
      }
      delete[] g->ParticleMassFlaggingField;
      g->ParticleMassFlaggingField = NULL;
    }
  }

  // Prepare host descriptor arrays, 256-cell tile offset tables for Kernels 1 & 2,
  // and cached field-schema/unit state shared across same-schema/same-time grids.
  const int nbuf = NumberOfBufferZones;
  std::vector<FlagGridDesc> h_grids(static_cast<std::size_t>(nloc));
  std::vector<StaticBoxDesc> h_static_boxes;
  std::vector<std::uint32_t> h_pmff_bits;
  std::vector<std::int32_t> h_toffs1;
  std::vector<std::int32_t> h_toffs2;
  h_toffs1.reserve(static_cast<std::size_t>(nloc) + 1);
  h_toffs2.reserve(static_cast<std::size_t>(nloc) + 1);
  h_toffs1.push_back(0);
  h_toffs2.push_back(0);

  std::size_t total_raw_bytes = 0;
  std::size_t total_act_bytes = 0;

  bool have_units = false;
  FLOAT cached_time = FLOAT(-1.0);
  Real cached_Tunits = Real(1.0);
  FLOAT cached_jlsq = FLOAT(0.0);

  const grid *schema_grid = nullptr;
  std::int16_t c_dens = -1, c_ge = -1, c_te = -1, c_v1 = -1, c_v2 = -1, c_v3 = -1;
  std::int16_t c_de = -1, c_hi = -1, c_hii = -1, c_hei = -1, c_heii = -1, c_heiii = -1;
  std::int16_t c_hm = -1, c_h2i = -1, c_h2ii = -1, c_metal = -1;

  bool any_static_region_at_lvl = false;
  if (do_static) {
    for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
      if (StaticRefineRegionLevel[reg] >= level) {
        any_static_region_at_lvl = true;
        break;
      }
    }
  }

  // Populate FlagGridDesc geometry, tight buffer stencil bounds, static boxes,
  // PMFF offsets, baryon field indices, and Jeans length prefactors per local grid.
  for (int gi = 0; gi < nloc; ++gi) {
    grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
    FlagGridDesc &gd = h_grids[static_cast<std::size_t>(gi)];
    gd.gd0 = g->GridDimension[0];
    gd.gd1 = g->GridDimension[1];
    gd.gd2 = g->GridDimension[2];
    gd.gplane = gd.gd0 * gd.gd1;
    gd.gs0 = g->GridStartIndex[0];
    gd.gs1 = g->GridStartIndex[1];
    gd.gs2 = g->GridStartIndex[2];
    gd.nx = g->GridEndIndex[0] - gd.gs0 + 1;
    gd.ny = g->GridEndIndex[1] - gd.gs1 + 1;
    gd.nz = g->GridEndIndex[2] - gd.gs2 + 1;
    gd.aplane = gd.nx * gd.ny;
    gd.nact = gd.aplane * gd.nz;

    // Tight stencil sub-box actually read by Kernel 2 (omits unused outer ghosts).
    gd.r0_lo = std::max(0, gd.gs0 - nbuf);
    const int r0_hi = std::min(gd.gd0 - 1, gd.gs0 + gd.nx - 1 + nbuf);
    gd.r1_lo = std::max(0, gd.gs1 - nbuf);
    const int r1_hi = std::min(gd.gd1 - 1, gd.gs1 + gd.ny - 1 + nbuf);
    gd.r2_lo = std::max(0, gd.gs2 - nbuf);
    const int r2_hi = std::min(gd.gd2 - 1, gd.gs2 + gd.nz - 1 + nbuf);
    gd.rx = r0_hi - gd.r0_lo + 1;
    const int ry = r1_hi - gd.r1_lo + 1;
    const int rz = r2_hi - gd.r2_lo + 1;
    gd.rplane = gd.rx * ry;
    gd.rsize = gd.rplane * rz;

    gd.cle0 = g->CellLeftEdge[0][0];
    gd.cle1 = g->CellLeftEdge[1][0];
    gd.cle2 = g->CellLeftEdge[2][0];
    gd.cw0 = g->CellWidth[0][0];
    gd.cw1 = g->CellWidth[1][0];
    gd.cw2 = g->CellWidth[2][0];
    gd.cell_vol = static_cast<Real>(gd.cw0) * static_cast<Real>(gd.cw1) * static_cast<Real>(gd.cw2);
    gd.dx2 = gd.cw0 * gd.cw0;

    /* Static refinement region boxes overlapping this grid (when active). */
    gd.static_off = static_cast<int>(h_static_boxes.size());
    gd.n_static = 0;
    if (any_static_region_at_lvl) {
      for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
        if (StaticRefineRegionLevel[reg] < level) {
          continue;
        }
        FLOAT Left[3], Right[3];
        bool ov = true;
        for (int d = 0; d < 3; ++d) {
          Left[d] = enzo::max(StaticRefineRegionLeftEdge[reg][d], g->GridLeftEdge[d]);
          Right[d] = enzo::min(StaticRefineRegionRightEdge[reg][d], g->GridRightEdge[d]);
          if (Left[d] >= Right[d]) {
            ov = false;
            break;
          }
        }
        if (ov) {
          if (gd.n_static >= kMaxGpuStaticBoxes) {
            return false;
          }
          StaticBoxDesc sb_desc{};
          for (int d = 0; d < 3; ++d) {
            sb_desc.lo[d] = enzo::nint((Left[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]);
            sb_desc.hi[d] = enzo::nint((Right[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]) - 1;
          }
          h_static_boxes.push_back(sb_desc);
          gd.n_static++;
        }
      }
    }

    // Resolve PMFF bitmask word offset from either RH_FlagDep device buffer or host pack.
    if (need_pmff && use_dev_pmff) {
      gd.pmff_word_off = dev_pmff_word_offs[static_cast<std::size_t>(gi)];
    } else if (need_pmff && per_grid_any_pmff[static_cast<std::size_t>(gi)]) {
      gd.pmff_word_off = static_cast<std::int64_t>(h_pmff_bits.size());
      const auto &bits = per_grid_bits[static_cast<std::size_t>(gi)];
      h_pmff_bits.insert(h_pmff_bits.end(), bits.begin(), bits.end());
    } else {
      gd.pmff_word_off = -1;
    }

    /* Check if Kernel 1 is guaranteed all-zero for this grid (e.g., AND-mode with 0 PMFF hits,
       or Method-4-only level with 0 PMFF hits). */
    const bool k1_all_zero =
        (run_m4_and && gd.pmff_word_off < 0) || (!run_m2 && !run_m6 && gd.pmff_word_off < 0);
    gd.skip_k1 = k1_all_zero ? 1 : 0;

    if (!k1_all_zero && (run_m2 || run_m6)) {
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      gd.d_baryon = g->GetDeviceBaryonSlab();
      gd.bstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      if (gd.d_baryon == nullptr) {
        return false;
      }

      // Cache field-index lookups across consecutive grids sharing an identical FieldType table.
      const bool same_schema =
          (schema_grid != nullptr && g->NumberOfBaryonFields == schema_grid->NumberOfBaryonFields &&
           std::memcmp(g->FieldType, schema_grid->FieldType,
                       static_cast<std::size_t>(g->NumberOfBaryonFields) * sizeof(int)) == 0);
      if (!same_schema) {
        if (run_m6) {
          int d_n = -1, ge_n = -1, v1_n = -1, v2_n = -1, v3_n = -1, te_n = -1;
          if (g->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n) == FAIL) {
            ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
          }
          c_dens = static_cast<std::int16_t>(d_n);
          c_ge = static_cast<std::int16_t>(ge_n);
          c_te = static_cast<std::int16_t>(te_n);
          c_v1 = static_cast<std::int16_t>(v1_n);
          c_v2 = static_cast<std::int16_t>(v2_n);
          c_v3 = static_cast<std::int16_t>(v3_n);
          if (JeansRefinementColdTemperature <= 0.0 && MultiSpecies > 0) {
            int de_n = -1, hi_n = -1, hii_n = -1, hei_n = -1, heii_n = -1, heiii_n = -1;
            int hm_n = -1, h2i_n = -1, h2ii_n = -1, di_n = -1, dii_n = -1, hdi_n = -1;
            g->IdentifySpeciesFields(de_n, hi_n, hii_n, hei_n, heii_n, heiii_n, hm_n, h2i_n, h2ii_n,
                                     di_n, dii_n, hdi_n);
            c_de = static_cast<std::int16_t>(de_n);
            c_hi = static_cast<std::int16_t>(hi_n);
            c_hii = static_cast<std::int16_t>(hii_n);
            c_hei = static_cast<std::int16_t>(hei_n);
            c_heii = static_cast<std::int16_t>(heii_n);
            c_heiii = static_cast<std::int16_t>(heiii_n);
            c_hm = static_cast<std::int16_t>(hm_n);
            c_h2i = static_cast<std::int16_t>(h2i_n);
            c_h2ii = static_cast<std::int16_t>(h2ii_n);
            int mf = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
            if (mf == -1) {
              mf = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
            }
            c_metal = static_cast<std::int16_t>(mf);
          }
        } else if (run_m2) {
          const int df = FindField(Density, g->FieldType, g->NumberOfBaryonFields);
          if (df < 0) {
            ENZO_FAIL("Cannot find density.\n");
          }
          c_dens = static_cast<std::int16_t>(df);
        }
        schema_grid = g;
      }

      // Copy cached field indices and compute time-dependent Jeans length prefactor
      // jl_sq = (Gamma * pi * k_B / (G * du * Mu * m_H * lu^2)) / safety^2 once per Time.
      gd.dens_f = c_dens;
      if (run_m6) {
        gd.ge_f = c_ge;
        gd.te_f = c_te;
        gd.v1_f = c_v1;
        gd.v2_f = c_v2;
        gd.v3_f = c_v3;
        gd.de_f = c_de;
        gd.hi_f = c_hi;
        gd.hii_f = c_hii;
        gd.hei_f = c_hei;
        gd.heii_f = c_heii;
        gd.heiii_f = c_heiii;
        gd.hm_f = c_hm;
        gd.h2i_f = c_h2i;
        gd.h2ii_f = c_h2ii;
        gd.metal_f = c_metal;
        if (!have_units || g->Time != cached_time) {
          Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
          if (GetUnits(&du, &lu, &tu, &tiu, &vu, g->Time) == FAIL) {
            ENZO_FAIL("Error in GetUnits.\n");
          }
          FLOAT jlsq = static_cast<FLOAT>(
              (double(Gamma * pi * kboltz / GravConst) / (double(du) * double(Mu) * double(mh))) /
              (double(lu) * double(lu)));
          jlsq /= enzo::pow(RefineByJeansLengthSafetyFactor, 2);
          cached_time = g->Time;
          cached_Tunits = tu;
          cached_jlsq = jlsq;
          have_units = true;
        }
        gd.temp_units = cached_Tunits;
        gd.jl_sq = cached_jlsq;
      }
    }

    // Append 256-cell tile offsets (skipping grids whose Kernel 1 or Kernel 2 output is zero).
    if (!k1_all_zero) {
      gd.raw_off = total_raw_bytes;
      total_raw_bytes += static_cast<std::size_t>(gd.rsize);
      enzo::batch::append_tile_offset(h_toffs1, static_cast<std::int64_t>(gd.rsize), 256);
    } else {
      enzo::batch::append_tile_offset(h_toffs1, 0, 256);
    }

    if (!k1_all_zero || gd.n_static > 0) {
      gd.act_off = total_act_bytes;
      total_act_bytes += static_cast<std::size_t>(gd.nact);
      enzo::batch::append_tile_offset(h_toffs2, static_cast<std::int64_t>(gd.nact), 256);
    } else {
      enzo::batch::append_tile_offset(h_toffs2, 0, 256);
    }
  }

  if (h_toffs2.back() <= 0) {
    return true;
  }

  // Step 3: Stage descriptors, static boxes, PMFF bitmasks, tile offsets, and zeroed
  // counters in one StagingPack upload; allocate 128B-aligned 1-byte raw/active scratch.
  enzo::staging::StagingPack h2d_pack;
  const auto s_grids = h2d_pack.reserve(h_grids);
  const auto s_stboxes =
      h2d_pack.reserve<StaticBoxDesc>(h_static_boxes.empty() ? 1 : h_static_boxes.size());
  const auto s_bits = h2d_pack.reserve<std::uint32_t>(h_pmff_bits.empty() ? 1 : h_pmff_bits.size());
  const auto s_t1 = h2d_pack.reserve(h_toffs1);
  const auto s_t2 = h2d_pack.reserve(h_toffs2);
  const auto s_counts = h2d_pack.reserve<int>(static_cast<std::size_t>(nloc));
  h2d_pack.allocate();
  h2d_pack.copy_in(s_grids, h_grids);
  if (!h_static_boxes.empty()) {
    h2d_pack.copy_in(s_stboxes, h_static_boxes);
  }
  h2d_pack.copy_in(s_bits, h_pmff_bits);
  h2d_pack.copy_in(s_t1, h_toffs1);
  h2d_pack.copy_in(s_t2, h_toffs2);
  h2d_pack.zero_in(s_counts);
  h2d_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const std::size_t raw_aligned =
      enzo::staging::align128(std::max<std::size_t>(total_raw_bytes, 16));
  const std::size_t act_aligned =
      enzo::staging::align128(std::max<std::size_t>(total_act_bytes, 16));
  enzo::staging::ScopedDeviceSlab scratch_slab(raw_aligned + act_aligned, /*zero_fill=*/false);

  const auto *d_grids = h2d_pack.device_ptr(s_grids);
  const auto *d_stboxes = h2d_pack.device_ptr(s_stboxes);
  const auto *d_bits =
      (use_dev_pmff && d_pmff_bits_ext != nullptr) ? d_pmff_bits_ext : h2d_pack.device_ptr(s_bits);
  const auto *d_t1 = h2d_pack.device_ptr(s_t1);
  const auto *d_t2 = h2d_pack.device_ptr(s_t2);
  auto *d_counts = h2d_pack.device_ptr(s_counts);
  auto *d_raw = scratch_slab.as<std::uint8_t>();
  auto *d_act = d_raw + raw_aligned;

  // Step 4 (Kernel 1): Evaluate Methods 2, 4, 6, 8 on tight [gs-nbuf..ge+nbuf] box into d_raw.
  if (h_toffs1.back() > 0) {
    const Real gamma_v = static_cast<Real>(Gamma);
    const Real gamma_m1 = static_cast<Real>(Gamma - 1.0);
    const Real mu_val = static_cast<Real>(Mu);
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real cold_T = static_cast<Real>(JeansRefinementColdTemperature);
    // Exact lower bound: when cold_T > 0, temp_val == cold_T (even if < 1 K);
    // otherwise temp_val >= 1.0 K from the species/ideal-gas floor.
    const FLOAT min_jeans_T = static_cast<FLOAT>((cold_T > Real(0.0)) ? cold_T : Real(1.0));
    const int dual_e = DualEnergyFormalism;
    const int ms = MultiSpecies;
    const Real inv_metal_mol = Real(1.0) / Real(16.0);
    const int do_m2 = run_m2 ? 1 : 0;
    const int do_m6 = run_m6 ? 1 : 0;
    const int do_m4_or = run_m4_or ? 1 : 0;
    const int do_m4_and = run_m4_and ? 1 : 0;

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t1, static_cast<std::size_t>(nloc), h_toffs1.back(),
        [=](std::int32_t grid_idx, std::int32_t ridx_i32) noexcept {
          const FlagGridDesc &gd = d_grids[grid_idx];
          const int ridx = static_cast<int>(ridx_i32);
          if (ridx >= gd.rsize) {
            return;
          }

          // Unpack 3D stencil index within tight sub-box and map to full-grid cell offset.
          const int rk = ridx / gd.rplane;
          const int rrem = ridx - rk * gd.rplane;
          const int rj = rrem / gd.rx;
          const int ri = rrem - rj * gd.rx;
          const int idx = (gd.r2_lo + rk) * gd.gplane + (gd.r1_lo + rj) * gd.gd0 + (gd.r0_lo + ri);
          const std::size_t ur = static_cast<std::size_t>(ridx);

          if (do_m4_and) {
            if (!enzo::batch::bitmask_test(d_bits + gd.pmff_word_off,
                                           static_cast<std::size_t>(idx))) {
              d_raw[gd.raw_off + ur] = 0;
              return;
            }
          }

          bool flagged = false;
          Real rho = Real(0.0);
          const std::size_t ui = static_cast<std::size_t>(idx);
          const std::size_t bs = gd.bstride;

          if (do_m2 || do_m6) {
            rho = gd.d_baryon[static_cast<std::size_t>(gd.dens_f) * bs + ui];
          }
          if (do_m2 && (rho * gd.cell_vol > thresh2)) {
            flagged = true;
          }
          if (!flagged && do_m4_or && gd.pmff_word_off >= 0) {
            if (enzo::batch::bitmask_test(d_bits + gd.pmff_word_off, ui)) {
              flagged = true;
            }
          }
          // Method 6 (Jeans length): short-circuit on lower-bound temperature min_jeans_T
          // before loading velocity/species fields for full ideal or multi-species EOS T.
          if (!flagged && do_m6 && rho > Real(0.0) &&
              gd.dx2 > gd.jl_sq * min_jeans_T / static_cast<FLOAT>(rho)) {
            Real temp_val = cold_T;
            if (cold_T <= Real(0.0)) {
              Real ge = Real(0.0);
              if (dual_e) {
                ge = gd.d_baryon[static_cast<std::size_t>(gd.ge_f) * bs + ui];
              } else {
                const Real te = gd.d_baryon[static_cast<std::size_t>(gd.te_f) * bs + ui];
                const Real vx = gd.d_baryon[static_cast<std::size_t>(gd.v1_f) * bs + ui];
                const Real vy = gd.d_baryon[static_cast<std::size_t>(gd.v2_f) * bs + ui];
                const Real vz = gd.d_baryon[static_cast<std::size_t>(gd.v3_f) * bs + ui];
                ge = te - Real(0.5) * (vx * vx + vy * vy + vz * vz);
              }
              Real p = gamma_m1 * rho * ge;
              if (p < tiny_v) {
                p = tiny_v;
              }
              if (ms == 0) {
                temp_val =
                    enzo::max(gd.temp_units * p * mu_val / enzo::max(rho, tiny_v), Real(1.0));
              } else {
                // Multi-species number density (He/4 + H + e-, plus H-/H2 and metals/16)
                // and H2 rotational/vibrational effective gamma correction when MultiSpecies > 1.
                const Real he_sum = gd.d_baryon[static_cast<std::size_t>(gd.hei_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.heii_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.heiii_f) * bs + ui];
                const Real hi_sum = gd.d_baryon[static_cast<std::size_t>(gd.hi_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.hii_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.de_f) * bs + ui];
                Real nd_base = Real(0.25) * he_sum + hi_sum;
                Real nH2 = Real(0.0);
                if (ms > 1) {
                  nH2 = Real(0.5) * (gd.d_baryon[static_cast<std::size_t>(gd.h2i_f) * bs + ui] +
                                     gd.d_baryon[static_cast<std::size_t>(gd.h2ii_f) * bs + ui]);
                  const Real nd_safe = (nd_base == Real(0.0)) ? tiny_v : nd_base;
                  const Real t_approx = enzo::max(gd.temp_units * p / (nd_safe + nH2), Real(1.0));
                  const Real gamma1 =
                      enzo::eos::compute_h2_gamma_eff(t_approx, nd_safe, nH2, gamma_v);
                  p *= (gamma1 - Real(1.0)) / gamma_m1;
                }
                Real nd_tot = nd_base;
                if (ms > 1) {
                  nd_tot += gd.d_baryon[static_cast<std::size_t>(gd.hm_f) * bs + ui] + nH2;
                }
                if (gd.metal_f >= 0) {
                  nd_tot +=
                      gd.d_baryon[static_cast<std::size_t>(gd.metal_f) * bs + ui] * inv_metal_mol;
                }
                temp_val = enzo::max(p * gd.temp_units / enzo::max(nd_tot, tiny_v), Real(1.0));
              }
              temp_val = enzo::max(cold_T, temp_val);
            }
            if (gd.dx2 > gd.jl_sq * temp_val / rho) {
              flagged = true;
            }
          }

          d_raw[gd.raw_off + ur] = flagged ? std::uint8_t(1) : std::uint8_t(0);
        });
  }

  // Step 5 (Kernel 2): Fused buffer dilation + RefineRegion + static boxes + warp-ballot counts.
  {
    const FLOAT rr_l0 = RefineRegionLeftEdge[0];
    const FLOAT rr_l1 = RefineRegionLeftEdge[1];
    const FLOAT rr_l2 = RefineRegionLeftEdge[2];
    const FLOAT rr_r0 = RefineRegionRightEdge[0];
    const FLOAT rr_r1 = RefineRegionRightEdge[1];
    const FLOAT rr_r2 = RefineRegionRightEdge[2];

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t2, static_cast<std::size_t>(nloc), h_toffs2.back(),
        [=](std::int32_t grid_idx, std::int32_t aidx_i32) noexcept {
          const FlagGridDesc &gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          int hit_val = 0;
          if (aidx < gd.nact) {
            const int kk = aidx / gd.aplane;
            const int rem = aidx - kk * gd.aplane;
            const int jj = rem / gd.nx;
            const int ii = rem - jj * gd.nx;
            const int gi_x = gd.gs0 + ii;
            const int gi_y = gd.gs1 + jj;
            const int gi_z = gd.gs2 + kk;

            // Dilate raw flags over (2*nbuf+1)^3 neighborhood inside RefineRegion bounds.
            std::uint8_t out_f = 0;
            if (!gd.skip_k1) {
              const FLOAT cx = gd.cle0 + (static_cast<FLOAT>(gi_x) + FLOAT(0.5)) * gd.cw0;
              const FLOAT cy = gd.cle1 + (static_cast<FLOAT>(gi_y) + FLOAT(0.5)) * gd.cw1;
              const FLOAT cz = gd.cle2 + (static_cast<FLOAT>(gi_z) + FLOAT(0.5)) * gd.cw2;
              if (cx >= rr_l0 && cx <= rr_r0 && cy >= rr_l1 && cy <= rr_r1 && cz >= rr_l2 &&
                  cz <= rr_r2) {
                const std::uint8_t *raw = d_raw + gd.raw_off;
                if (nbuf == 0) {
                  out_f =
                      raw[static_cast<std::size_t>((gi_z - gd.r2_lo) * gd.rplane +
                                                   (gi_y - gd.r1_lo) * gd.rx + (gi_x - gd.r0_lo))];
                } else if (gi_x >= 1 && gi_x < gd.gd0 - 1 && gi_y >= 1 && gi_y < gd.gd1 - 1 &&
                           gi_z >= 1 && gi_z < gd.gd2 - 1) {
                  const int k_lo = enzo::max(int(1), gi_z - nbuf) - gd.r2_lo;
                  const int k_hi = enzo::min(gd.gd2 - 2, gi_z + nbuf) - gd.r2_lo;
                  const int j_lo = enzo::max(int(1), gi_y - nbuf) - gd.r1_lo;
                  const int j_hi = enzo::min(gd.gd1 - 2, gi_y + nbuf) - gd.r1_lo;
                  const int i_lo = enzo::max(int(0), gi_x - nbuf) - gd.r0_lo;
                  const int i_hi = enzo::min(gd.gd0 - 1, gi_x + nbuf) - gd.r0_lo;
                  for (int nz_i = k_lo; nz_i <= k_hi && !out_f; ++nz_i) {
                    const std::size_t z_off = static_cast<std::size_t>(nz_i) * gd.rplane;
                    for (int ny_i = j_lo; ny_i <= j_hi && !out_f; ++ny_i) {
                      const std::size_t yz_off = z_off + static_cast<std::size_t>(ny_i) * gd.rx;
                      for (int nx_i = i_lo; nx_i <= i_hi; ++nx_i) {
                        if (raw[yz_off + static_cast<std::size_t>(nx_i)] != 0) {
                          out_f = 1;
                          break;
                        }
                      }
                    }
                  }
                }
              }
            }

            // OR in any static refinement boxes overlapping this grid (up to kMaxGpuStaticBoxes).
            if (!out_f && gd.n_static > 0) {
              const StaticBoxDesc *st = d_stboxes + gd.static_off;
              for (int sr = 0; sr < gd.n_static; ++sr) {
                if (gi_x >= st[sr].lo[0] && gi_x <= st[sr].hi[0] && gi_y >= st[sr].lo[1] &&
                    gi_y <= st[sr].hi[1] && gi_z >= st[sr].lo[2] && gi_z <= st[sr].hi[2]) {
                  out_f = 1;
                  break;
                }
              }
            }

            d_act[gd.act_off + static_cast<std::size_t>(aidx)] = out_f;
            hit_val = (out_f != 0) ? 1 : 0;
          }
      // Aggregate per-grid flagged counts per warp (one atomic per distinct grid_idx
      // per warp via warp_match_any_i32 + ballot popcount) to cut global atomic contention.
#if defined(__NVPTX__)
          const std::uint32_t active = enzo::device::warp_active_mask();
          const std::uint32_t hit_mask = enzo::device::warp_ballot_nz(active, hit_val != 0);
          if (hit_mask != 0u) {
            const std::uint32_t peer_mask =
                enzo::device::warp_match_any_i32(active, static_cast<std::int32_t>(grid_idx));
            const std::uint32_t same_hits = peer_mask & hit_mask;
            const std::uint32_t leader = peer_mask & (~peer_mask + 1u);
            if ((1u << enzo::device::warp_lane_id()) == leader && same_hits != 0u) {
              enzo::device::atomic_fetch_add_i32(&d_counts[grid_idx],
                                                 __builtin_popcount(same_hits));
            }
          }
#else
          if (hit_val != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            d_counts[grid_idx] += 1;
          }
#endif
        });
  }

  /* Step 6: Download tiny per-grid flagged counts (4 * nloc bytes) and gather flagged grids. */
  std::vector<int> h_counts(static_cast<std::size_t>(nloc), 0);
  h2d_pack.download_into(s_counts, h_counts.data(), static_cast<std::size_t>(nloc), 0,
                         enzo::target::FieldGroupIndex::kCount);

  std::vector<int> flagged_idx;
  flagged_idx.reserve(static_cast<std::size_t>(nloc));
  for (int gi = 0; gi < nloc; ++gi) {
    const int fc = h_counts[static_cast<std::size_t>(gi)];
    TotalFlaggedCells += fc;
    if (fc > 0) {
      FlaggedGrids += 1;
      flagged_idx.push_back(gi);
    }
  }

  // Step 7: Partition flagged active masks directly on device (wave-BFS + 1-warp subtree
  // completion) and materialize child HierarchyEntry objects on host.
  enzo::amr::subgrid_detail::run_wave_bfs_and_create_subgrids(d_act, h_grids, flagged_idx,
                                                              local_entries, level);

  return true;
}
