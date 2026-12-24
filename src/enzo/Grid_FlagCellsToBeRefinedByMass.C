/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY MASS)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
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
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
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
int IdentifyNewSubgridsBySignature(std::vector<ProtoSubgrid *> &SubgridList, int &NumberOfSubgrids);

int grid::FlagCellsToBeRefinedByMass(int level, int method, int RestrictFlag) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* error check */

  int ThisFlaggingMethod = CellFlaggingMethod[method];

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* compute size */

  int i, size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Compute the ModifiedMinimumMass */

  Real ModifiedMinimumMassForRefinement =
      MinimumMassForRefinement[method] *
      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[method]);
  if (ProblemType == 28)
    ModifiedMinimumMassForRefinement = 0;

  /* Direct device fast path for Method 2 (baryon mass) when MassFlaggingField is omitted. */
  if (enzo::target::gpu_active() && !enzo_omp::in_parallel() && ThisFlaggingMethod == 2 &&
      MassFlaggingField == NULL && NumberOfBaryonFields > 0) {
    const int DensField = FindField(Density, FieldType, NumberOfBaryonFields);
    if (DensField < 0) {
      ENZO_FAIL("Cannot find density.\n");
    }
    Real CellVolume = Real(1.0);
    for (int dim = 0; dim < GridRank; dim++)
      CellVolume *= static_cast<Real>(CellWidth[dim][0]);

    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    const Real *d_rho =
        this->GetDeviceBaryonSlab() + static_cast<std::size_t>(DensField) *
                                          static_cast<std::size_t>(this->GetBaryonFieldStride());
    int *d_flag = this->GetDeviceFlaggingField();
    const Real thresh = ModifiedMinimumMassForRefinement;
    const bool restrict_flag = (RestrictFlag != 0);
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    const int NumberOfFlaggedCells =
        enzo::exec::parallel_reduce_sum<int>(size, int(0), pol, [=](int idx) -> int {
          const bool over = (d_rho[idx] * CellVolume > thresh);
          if (restrict_flag) {
            d_flag[idx] = (over && (d_flag[idx] > 0)) ? 1 : 0;
          } else if (over) {
            d_flag[idx] += 1;
          }
          return (d_flag[idx] > 0) ? int(1) : int(0);
        });
    return NumberOfFlaggedCells;
  }

  if (MassFlaggingField == NULL && ThisFlaggingMethod == 2) {
    enzo::print(stderr, "Mass Flagging Field is undefined.\n");
    return -1;
  }

  if (ParticleMassFlaggingField == NULL && ThisFlaggingMethod == 4) {
    enzo::print(stderr, "Mass Flagging Field is undefined.\n");
    return -1;
  }

  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }

  /* Flag points */

  Real *ffield;
  if (ThisFlaggingMethod == 2)
    ffield = MassFlaggingField;
  else if (ThisFlaggingMethod == 4)
    ffield = ParticleMassFlaggingField;
  else {
    ENZO_VFAIL("Unrecognized mass refinement flagging method ({})\n", method)
  }

  /* If RestrictFlag is true, then cells will only be flagged if they
     are flagged by mass.  This happens when using must-refine
     particles and must happen after all of the other flagging
     methods. */

  if (RestrictFlag) {
    for (i = 0; i < size; i++)
      FlaggingField[i] =
          ((ffield[i] > ModifiedMinimumMassForRefinement) && (FlaggingField[i] > 0)) ? 1 : 0;
  } else {
    for (i = 0; i < size; i++)
      FlaggingField[i] += (ffield[i] > ModifiedMinimumMassForRefinement) ? 1 : 0;
  }

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  /* remove MassFlaggingField. */

  if (ThisFlaggingMethod == 2) {
    delete[] MassFlaggingField;
    MassFlaggingField = NULL;
  } else if (ThisFlaggingMethod == 4) {
    delete[] ParticleMassFlaggingField;
    ParticleMassFlaggingField = NULL;
  }

  return NumberOfFlaggedCells;
}

namespace {

constexpr int kMaxGpuStaticBoxes = 8;

struct FlagGridDesc {
  const Real *d_baryon = nullptr;
  std::size_t bstride = 0;
  std::size_t raw_off = 0;
  std::size_t act_off = 0;
  std::int64_t pmff_word_off = -1;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1, gsize = 1;
  int gs0 = 0, gs1 = 0, gs2 = 0;
  int nx = 1, ny = 1, nz = 1;
  int aplane = 1, nact = 1;
  int dens_f = -1, ge_f = -1, te_f = -1;
  int v1_f = -1, v2_f = -1, v3_f = -1;
  int de_f = -1, hi_f = -1, hii_f = -1;
  int hei_f = -1, heii_f = -1, heiii_f = -1;
  int hm_f = -1, h2i_f = -1, h2ii_f = -1;
  int metal_f = -1;
  Real cell_vol = Real(1.0);
  Real temp_units = Real(1.0);
  FLOAT dx2 = FLOAT(0.0);
  FLOAT jl_sq = FLOAT(0.0);
  FLOAT cle0 = FLOAT(0.0), cle1 = FLOAT(0.0), cle2 = FLOAT(0.0);
  FLOAT cw0 = FLOAT(1.0), cw1 = FLOAT(1.0), cw2 = FLOAT(1.0);
  int n_static = 0;
  int st_lo[kMaxGpuStaticBoxes][3];
  int st_hi[kMaxGpuStaticBoxes][3];
  std::uint8_t skip_k1 = 0;
  std::uint8_t pad[3] = {0, 0, 0};
};

}  // namespace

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

bool enzo::level::LevelPipeline::FindSubgridsLevelDevice(HierarchyEntry *Grids[], int count,
                                                         int level, std::int64_t &TotalFlaggedCells,
                                                         int &FlaggedGrids) {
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

  std::vector<FlagGridDesc> h_grids(static_cast<std::size_t>(nloc));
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

  for (int gi = 0; gi < nloc; ++gi) {
    grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
    FlagGridDesc &gd = h_grids[static_cast<std::size_t>(gi)];
    gd.gd0 = g->GridDimension[0];
    gd.gd1 = g->GridDimension[1];
    gd.gd2 = g->GridDimension[2];
    gd.gplane = gd.gd0 * gd.gd1;
    gd.gsize = gd.gplane * gd.gd2;
    gd.gs0 = g->GridStartIndex[0];
    gd.gs1 = g->GridStartIndex[1];
    gd.gs2 = g->GridStartIndex[2];
    gd.nx = g->GridEndIndex[0] - gd.gs0 + 1;
    gd.ny = g->GridEndIndex[1] - gd.gs1 + 1;
    gd.nz = g->GridEndIndex[2] - gd.gs2 + 1;
    gd.aplane = gd.nx * gd.ny;
    gd.nact = gd.aplane * gd.nz;
    gd.cle0 = g->CellLeftEdge[0][0];
    gd.cle1 = g->CellLeftEdge[1][0];
    gd.cle2 = g->CellLeftEdge[2][0];
    gd.cw0 = g->CellWidth[0][0];
    gd.cw1 = g->CellWidth[1][0];
    gd.cw2 = g->CellWidth[2][0];
    gd.cell_vol = static_cast<Real>(gd.cw0) * static_cast<Real>(gd.cw1) * static_cast<Real>(gd.cw2);
    gd.dx2 = gd.cw0 * gd.cw0;

    /* Static refinement region boxes overlapping this grid (when active). */
    gd.n_static = 0;
    if (do_static) {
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
          for (int d = 0; d < 3; ++d) {
            gd.st_lo[gd.n_static][d] =
                enzo::nint((Left[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]);
            gd.st_hi[gd.n_static][d] =
                enzo::nint((Right[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]) - 1;
          }
          gd.n_static++;
        }
      }
    }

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

      if (run_m6) {
        int d_n = -1, ge_n = -1, v1_n = -1, v2_n = -1, v3_n = -1, te_n = -1;
        if (g->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n) == FAIL) {
          ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
        }
        gd.dens_f = d_n;
        gd.ge_f = ge_n;
        gd.te_f = te_n;
        gd.v1_f = v1_n;
        gd.v2_f = v2_n;
        gd.v3_f = v3_n;
        if (JeansRefinementColdTemperature <= 0.0 && MultiSpecies > 0) {
          int de_n = -1, hi_n = -1, hii_n = -1, hei_n = -1, heii_n = -1, heiii_n = -1;
          int hm_n = -1, h2i_n = -1, h2ii_n = -1, di_n = -1, dii_n = -1, hdi_n = -1;
          g->IdentifySpeciesFields(de_n, hi_n, hii_n, hei_n, heii_n, heiii_n, hm_n, h2i_n, h2ii_n,
                                   di_n, dii_n, hdi_n);
          gd.de_f = de_n;
          gd.hi_f = hi_n;
          gd.hii_f = hii_n;
          gd.hei_f = hei_n;
          gd.heii_f = heii_n;
          gd.heiii_f = heiii_n;
          gd.hm_f = hm_n;
          gd.h2i_f = h2i_n;
          gd.h2ii_f = h2ii_n;
          int mf = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
          if (mf == -1) {
            mf = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
          }
          gd.metal_f = mf;
        }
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
      } else if (run_m2) {
        gd.dens_f = FindField(Density, g->FieldType, g->NumberOfBaryonFields);
        if (gd.dens_f < 0) {
          ENZO_FAIL("Cannot find density.\n");
        }
      }
    }

    if (!k1_all_zero) {
      gd.raw_off = total_raw_bytes;
      total_raw_bytes += static_cast<std::size_t>(gd.gsize);
      enzo::batch::append_tile_offset(h_toffs1, static_cast<std::int64_t>(gd.gsize), 256);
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

  enzo::staging::StagingPack h2d_pack;
  const auto s_grids = h2d_pack.reserve(h_grids);
  const auto s_bits = h2d_pack.reserve<std::uint32_t>(h_pmff_bits.empty() ? 1 : h_pmff_bits.size());
  const auto s_t1 = h2d_pack.reserve(h_toffs1);
  const auto s_t2 = h2d_pack.reserve(h_toffs2);
  const auto s_counts = h2d_pack.reserve<int>(static_cast<std::size_t>(nloc));
  h2d_pack.allocate();
  h2d_pack.copy_in(s_grids, h_grids);
  h2d_pack.copy_in(s_bits, h_pmff_bits);
  h2d_pack.copy_in(s_t1, h_toffs1);
  h2d_pack.copy_in(s_t2, h_toffs2);
  h2d_pack.zero_in(s_counts);
  h2d_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  enzo::staging::StagingPack scratch_pack;
  const auto s_raw = scratch_pack.reserve_bytes(std::max<std::size_t>(total_raw_bytes, 16));
  const auto s_act = scratch_pack.reserve_bytes(std::max<std::size_t>(total_act_bytes, 16));
  scratch_pack.allocate();

  const auto *d_grids = h2d_pack.device_ptr(s_grids);
  const auto *d_bits =
      (use_dev_pmff && d_pmff_bits_ext != nullptr) ? d_pmff_bits_ext : h2d_pack.device_ptr(s_bits);
  const auto *d_t1 = h2d_pack.device_ptr(s_t1);
  const auto *d_t2 = h2d_pack.device_ptr(s_t2);
  auto *d_counts = h2d_pack.device_ptr(s_counts);
  auto *d_raw = scratch_pack.device_ptr(s_raw);
  auto *d_act = scratch_pack.device_ptr(s_act);

  /* Kernel 1: Evaluate Methods 2, 4, 6, 8 into compact 1-byte d_raw (0 B Baryons D2H!). */
  if (h_toffs1.back() > 0) {
    const Real gamma_m1 = static_cast<Real>(Gamma - 1.0);
    const Real gamma_inv = Real(1.0) / gamma_m1;
    const Real mu_val = static_cast<Real>(Mu);
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real cold_T = static_cast<Real>(JeansRefinementColdTemperature);
    const int dual_e = DualEnergyFormalism;
    const int ms = MultiSpecies;
    const Real inv_metal_mol = Real(1.0) / Real(16.0);
    const int do_m2 = run_m2 ? 1 : 0;
    const int do_m6 = run_m6 ? 1 : 0;
    const int do_m4_or = run_m4_or ? 1 : 0;
    const int do_m4_and = run_m4_and ? 1 : 0;

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t1, static_cast<std::size_t>(nloc), h_toffs1.back(),
        [=](std::int32_t grid_idx, std::int32_t idx_i32) noexcept {
          const FlagGridDesc gd = d_grids[grid_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= gd.gsize) {
            return;
          }

          if (do_m4_and) {
            if (!enzo::batch::bitmask_test(d_bits + gd.pmff_word_off,
                                           static_cast<std::size_t>(idx))) {
              d_raw[gd.raw_off + static_cast<std::size_t>(idx)] = 0;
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
            if (enzo::batch::bitmask_test(d_bits + gd.pmff_word_off,
                                          static_cast<std::size_t>(idx))) {
              flagged = true;
            }
          }
          if (!flagged && do_m6) {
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
                  Real gamma_h2_inv = Real(2.5);
                  if (nH2 / nd_safe > Real(1e-3)) {
                    const Real x = Real(6100.0) / t_approx;
                    if (x < Real(10.0)) {
                      const Real ex = enzo::exp(x);
                      const Real exm1 = ex - Real(1.0);
                      gamma_h2_inv =
                          Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
                    }
                  }
                  const Real gamma1 =
                      Real(1.0) + (nH2 + nd_safe) / (nH2 * gamma_h2_inv + nd_safe * gamma_inv);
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
            if (rho > Real(0.0) && gd.dx2 > gd.jl_sq * temp_val / rho) {
              flagged = true;
            }
          }

          d_raw[gd.raw_off + ui] = flagged ? std::uint8_t(1) : std::uint8_t(0);
        });
  }

  /* Kernel 2: Fused FlagBufferZones + RefineRegion + StaticRegions + Active Mask + Per-Grid Count. */
  {
    const int nbuf = NumberOfBufferZones;
    const FLOAT rr_l0 = RefineRegionLeftEdge[0];
    const FLOAT rr_l1 = RefineRegionLeftEdge[1];
    const FLOAT rr_l2 = RefineRegionLeftEdge[2];
    const FLOAT rr_r0 = RefineRegionRightEdge[0];
    const FLOAT rr_r1 = RefineRegionRightEdge[1];
    const FLOAT rr_r2 = RefineRegionRightEdge[2];

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t2, static_cast<std::size_t>(nloc), h_toffs2.back(),
        [=](std::int32_t grid_idx, std::int32_t aidx_i32) noexcept {
          const FlagGridDesc gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          if (aidx >= gd.nact) {
            return;
          }

          const int kk = aidx / gd.aplane;
          const int rem = aidx - kk * gd.aplane;
          const int jj = rem / gd.nx;
          const int ii = rem - jj * gd.nx;
          const int gi_x = gd.gs0 + ii;
          const int gi_y = gd.gs1 + jj;
          const int gi_z = gd.gs2 + kk;

          std::uint8_t out_f = 0;
          if (!gd.skip_k1) {
            const FLOAT cx = gd.cle0 + (static_cast<FLOAT>(gi_x) + FLOAT(0.5)) * gd.cw0;
            const FLOAT cy = gd.cle1 + (static_cast<FLOAT>(gi_y) + FLOAT(0.5)) * gd.cw1;
            const FLOAT cz = gd.cle2 + (static_cast<FLOAT>(gi_z) + FLOAT(0.5)) * gd.cw2;
            if (cx >= rr_l0 && cx <= rr_r0 && cy >= rr_l1 && cy <= rr_r1 && cz >= rr_l2 &&
                cz <= rr_r2) {
              const std::uint8_t *raw = d_raw + gd.raw_off;
              if (nbuf == 0) {
                out_f = raw[static_cast<std::size_t>(gi_z * gd.gplane + gi_y * gd.gd0 + gi_x)];
              } else if (gi_x >= 1 && gi_x < gd.gd0 - 1 && gi_y >= 1 && gi_y < gd.gd1 - 1 &&
                         gi_z >= 1 && gi_z < gd.gd2 - 1) {
                const int k_lo = enzo::max(int(1), gi_z - nbuf);
                const int k_hi = enzo::min(gd.gd2 - 2, gi_z + nbuf);
                const int j_lo = enzo::max(int(1), gi_y - nbuf);
                const int j_hi = enzo::min(gd.gd1 - 2, gi_y + nbuf);
                const int i_lo = enzo::max(int(0), gi_x - nbuf);
                const int i_hi = enzo::min(gd.gd0 - 1, gi_x + nbuf);
                for (int nz_i = k_lo; nz_i <= k_hi && !out_f; ++nz_i) {
                  const std::size_t z_off = static_cast<std::size_t>(nz_i) * gd.gplane;
                  for (int ny_i = j_lo; ny_i <= j_hi && !out_f; ++ny_i) {
                    const std::size_t yz_off = z_off + static_cast<std::size_t>(ny_i) * gd.gd0;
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

          if (!out_f && gd.n_static > 0) {
            for (int sr = 0; sr < gd.n_static; ++sr) {
              if (gi_x >= gd.st_lo[sr][0] && gi_x <= gd.st_hi[sr][0] && gi_y >= gd.st_lo[sr][1] &&
                  gi_y <= gd.st_hi[sr][1] && gi_z >= gd.st_lo[sr][2] && gi_z <= gd.st_hi[sr][2]) {
                out_f = 1;
                break;
              }
            }
          }

          d_act[gd.act_off + static_cast<std::size_t>(aidx)] = out_f;
          if (out_f != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            d_counts[grid_idx] += 1;
          }
        });
  }

  /* Download tiny per-grid flagged counts (4 * nloc bytes). */
  std::vector<int> h_counts(static_cast<std::size_t>(nloc), 0);
  h2d_pack.download_into(s_counts, h_counts.data(), static_cast<std::size_t>(nloc), 0,
                         enzo::target::FieldGroupIndex::kCount);

  /* Download compact 1-byte active masks ONLY for grids with flagged_count > 0! */
  std::vector<int> flagged_idx;
  flagged_idx.reserve(static_cast<std::size_t>(nloc));
  std::size_t flagged_mask_bytes = 0;
  for (int gi = 0; gi < nloc; ++gi) {
    const int fc = h_counts[static_cast<std::size_t>(gi)];
    TotalFlaggedCells += fc;
    if (fc > 0) {
      FlaggedGrids += 1;
      flagged_idx.push_back(gi);
      flagged_mask_bytes += static_cast<std::size_t>(h_grids[static_cast<std::size_t>(gi)].nact);
    }
  }

  std::vector<std::uint8_t> h_masks;
  std::vector<std::size_t> mask_offs(flagged_idx.size(), 0);
  if (!flagged_idx.empty()) {
    const std::size_t n_fl = flagged_idx.size();
    if (enzo::target::unified_memory_compiled() || n_fl == 1) {
      h_masks.resize(flagged_mask_bytes);
      std::size_t cur = 0;
      for (std::size_t k = 0; k < n_fl; ++k) {
        const int gi = flagged_idx[k];
        const std::size_t sz = static_cast<std::size_t>(h_grids[static_cast<std::size_t>(gi)].nact);
        mask_offs[k] = cur;
        if (enzo::target::unified_memory_compiled()) {
          std::memcpy(h_masks.data() + cur, d_act + h_grids[static_cast<std::size_t>(gi)].act_off,
                      sz);
        } else {
          enzo::device_pool::memcpy_d2h(h_masks.data() + cur,
                                        d_act + h_grids[static_cast<std::size_t>(gi)].act_off, sz,
                                        0, enzo::target::FieldGroupIndex::kFlagging);
        }
        cur += sz;
      }
    } else if (total_act_bytes <= flagged_mask_bytes + std::size_t(262144)) {
      /* Nearly all active cells belong to flagged grids: single contiguous D2H of d_act. */
      h_masks.resize(total_act_bytes);
      enzo::device_pool::memcpy_d2h(h_masks.data(), d_act, total_act_bytes, 0,
                                    enzo::target::FieldGroupIndex::kFlagging);
      for (std::size_t k = 0; k < n_fl; ++k) {
        mask_offs[k] = h_grids[static_cast<std::size_t>(flagged_idx[k])].act_off;
      }
    } else {
      /* Compact only flagged grids on GPU into dead d_raw scratch (or temp slab), then 1 D2H. */
      h_masks.resize(flagged_mask_bytes);
      std::vector<std::size_t> h_src_offs(n_fl);
      std::vector<std::size_t> h_dst_offs(n_fl + 1, 0);
      for (std::size_t k = 0; k < n_fl; ++k) {
        const int gi = flagged_idx[k];
        h_src_offs[k] = h_grids[static_cast<std::size_t>(gi)].act_off;
        mask_offs[k] = h_dst_offs[k];
        h_dst_offs[k + 1] =
            h_dst_offs[k] + static_cast<std::size_t>(h_grids[static_cast<std::size_t>(gi)].nact);
      }
      enzo::staging::StagingPack cpack;
      const auto s_so = cpack.reserve(h_src_offs);
      const auto s_do = cpack.reserve(h_dst_offs);
      cpack.allocate();
      cpack.copy_in(s_so, h_src_offs);
      cpack.copy_in(s_do, h_dst_offs);
      cpack.upload(0, enzo::target::FieldGroupIndex::kCount);
      const std::size_t *d_so = cpack.device_ptr(s_so);
      const std::size_t *d_do = cpack.device_ptr(s_do);

      const bool reuse_raw = (total_raw_bytes >= flagged_mask_bytes);
      std::uint8_t *d_compact =
          reuse_raw ? d_raw
                    : static_cast<std::uint8_t *>(
                          enzo::device_pool::alloc_device_slab(flagged_mask_bytes));
      enzo::batch::for_each_segmented(
          d_do, n_fl, flagged_mask_bytes, [=](std::size_t k, std::size_t local_i) noexcept {
            d_compact[d_do[k] + local_i] = d_act[d_so[k] + local_i];
          });
      enzo::device_pool::memcpy_d2h(h_masks.data(), d_compact, flagged_mask_bytes, 0,
                                    enzo::target::FieldGroupIndex::kFlagging);
      if (!reuse_raw) {
        enzo::device_pool::free_device_slab(d_compact, flagged_mask_bytes);
      }
    }
  }

  /* Run ProtoSubgrid signature partitioning & child HierarchyEntry creation in parallel across flagged grids. */
  const int nflag = static_cast<int>(flagged_idx.size());
  if (nflag > 0) {
    /* Sort descending by active grid size for load balance across host OMP threads. */
    std::vector<int> f_order(static_cast<std::size_t>(nflag));
    for (int k = 0; k < nflag; ++k) {
      f_order[static_cast<std::size_t>(k)] = k;
    }
    if (nflag > 1) {
      std::sort(f_order.begin(), f_order.end(), [&](int a, int b) {
        return h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(a)])].nact >
               h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(b)])].nact;
      });
    }
    int omp_err_kind = 0;
    int omp_bad_subgrids = 0;
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nflag > 1) schedule(dynamic, 1)
#endif
    for (int oi = 0; oi < nflag; ++oi) {
      exc_guard.run([&]() -> int {
        if (exc_guard.failed()) {
          return SUCCESS;
        }
        const int k = f_order[static_cast<std::size_t>(oi)];
        const int gi = flagged_idx[static_cast<std::size_t>(k)];
        HierarchyEntry *Grid = local_entries[static_cast<std::size_t>(gi)];
        grid *CurrentGrid = Grid->GridData;

        std::vector<ProtoSubgrid *> SubgridList;
        SubgridList.reserve(64);
        int NumberOfSubgrids = 1;
        SubgridList.push_back(new ProtoSubgrid);
        SubgridList[0]->SetLevel(level + 1);
        enzo::level::LevelPipeline::InitProtoSubgridFromMask(
            SubgridList[0], CurrentGrid, h_masks.data() + mask_offs[static_cast<std::size_t>(k)]);

        if (IdentifyNewSubgridsBySignature(SubgridList, NumberOfSubgrids) == FAIL) {
          for (ProtoSubgrid *ps : SubgridList) {
            delete ps;
          }
#ifdef _OPENMP
#pragma omp critical(flag_mass_subgrid_err)
#endif
          {
            if (omp_err_kind == 0) {
              omp_err_kind = 1;
            }
          }
          return SUCCESS;
        }

        if (NumberOfSubgrids > MAX_NUMBER_OF_SUBGRIDS) {
          for (ProtoSubgrid *ps : SubgridList) {
            delete ps;
          }
#ifdef _OPENMP
#pragma omp critical(flag_mass_subgrid_err)
#endif
          {
            if (omp_err_kind == 0) {
              omp_err_kind = 2;
              omp_bad_subgrids = NumberOfSubgrids;
            }
          }
          return SUCCESS;
        }

        HierarchyEntry *PreviousGrid = Grid;
        for (int si = 0; si < NumberOfSubgrids; ++si) {
          HierarchyEntry *ThisGrid = new HierarchyEntry;
          if (PreviousGrid == Grid) {
            Grid->NextGridNextLevel = ThisGrid;
          } else {
            PreviousGrid->NextGridThisLevel = ThisGrid;
          }
          ThisGrid->NextGridNextLevel = NULL;
          ThisGrid->NextGridThisLevel = NULL;
          ThisGrid->ParentGrid = Grid;
          ThisGrid->GridData = new grid;
          ThisGrid->GridData->InheritProperties(CurrentGrid);
          ThisGrid->GridData->PrepareGrid(
              SubgridList[static_cast<std::size_t>(si)]->ReturnGridRank(),
              SubgridList[static_cast<std::size_t>(si)]->ReturnGridDimension(),
              SubgridList[static_cast<std::size_t>(si)]->ReturnGridLeftEdge(),
              SubgridList[static_cast<std::size_t>(si)]->ReturnGridRightEdge(), 0);
          ThisGrid->GridData->SetProcessorNumber(MyProcessorNumber);
          PreviousGrid = ThisGrid;
          delete SubgridList[static_cast<std::size_t>(si)];
        }
        return SUCCESS;
      });
    }

    exc_guard.check_or_rethrow();

    if (omp_err_kind == 1) {
      ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
    }
    if (omp_err_kind == 2) {
      ENZO_VFAIL("PE {} NumberOfSubgrids ({}) > MAX_NUMBER_OF_SUBGRIDS\n", MyProcessorNumber,
                 omp_bad_subgrids)
    }
  }

  return true;
}
