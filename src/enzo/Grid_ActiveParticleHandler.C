/***********************************************************************
/
/  GRID CLASS (HANDLE THE CREATION AND FEEDBACK OF ACTIVE PARTICLES)
/
/  written by: Greg Bryan
/  date:       March, 1997
/  modified1:  April, 2009 by JHW to have multiple types of star 
/              particles
/  modified2:  May, 2011 by MJT to be in support of active particles
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/
#include <assert.h>
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "star/StarFeedbackKernels.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"
#include "ActiveParticle.h"
#include "mctp/MCTracerBaryonCycle.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankParticleStore.h"
#define H_DEBUG 0
/* function prototypes */

int grid::ActiveParticleHandler(HierarchyEntry *SubgridPointer, int level, Real dtLevelAbove,
                                int &NumberOfNewParticles) {
  if (EnabledActiveParticlesCount == 0)
    return SUCCESS;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  /* GPU zero-candidate fast path for density-threshold ActiveParticle types:
     avoids host SubgridField allocation and full-grid baryon D2H when no
     active particles exist and no unrefined cell meets the density threshold. */
  if (enzo::target::gpu_active() && GridRank == 3 && NumberOfActiveParticles == 0) {
    Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == SUCCESS) {
      bool all_have_thresh = true;
      Real min_thresh = huge_number;
      for (int ti = 0; ti < EnabledActiveParticlesCount; ti++) {
        const Real th =
            EnabledActiveParticles[ti]->particle_instance->GetMinFormationDensityThreshold(
                DensityUnits);
        if (th <= Real(0.0)) {
          all_have_thresh = false;
          break;
        }
        min_thresh = enzo::min(min_thresh, th);
      }
      if (all_have_thresh && min_thresh < huge_number) {
        int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
        if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
            SUCCESS) {
          this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
          std::vector<enzo::star::SubgridBox> sub_boxes;
          for (HierarchyEntry *Subgrid = SubgridPointer; Subgrid;
               Subgrid = Subgrid->NextGridThisLevel) {
            grid *sg = Subgrid->GridData;
            if (sg == NULL)
              continue;
            bool overlap = true;
            int ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
            for (int d = 0; d < 3; d++) {
              if (sg->GridRightEdge[d] <= GridLeftEdge[d] ||
                  sg->GridLeftEdge[d] >= GridRightEdge[d]) {
                overlap = false;
                break;
              }
              ss[d] = enzo::nint((sg->GridLeftEdge[d] - GridLeftEdge[d]) / CellWidth[d][0]) +
                      GridStartIndex[d];
              se[d] = enzo::nint((sg->GridRightEdge[d] - GridLeftEdge[d]) / CellWidth[d][0]) +
                      GridStartIndex[d] - 1;
              ss[d] = enzo::max(ss[d], GridStartIndex[d]);
              se[d] = enzo::min(se[d], GridEndIndex[d]);
              if (ss[d] > se[d]) {
                overlap = false;
                break;
              }
            }
            if (overlap) {
              sub_boxes.push_back(
                  {static_cast<std::int32_t>(ss[0]), static_cast<std::int32_t>(se[0]),
                   static_cast<std::int32_t>(ss[1]), static_cast<std::int32_t>(se[1]),
                   static_cast<std::int32_t>(ss[2]), static_cast<std::int32_t>(se[2])});
            }
          }
          enzo::star::StarCandidateFilterParams fprm;
          fprm.dim0 = static_cast<std::int32_t>(GridDimension[0]);
          fprm.dim1 = static_cast<std::int32_t>(GridDimension[1]);
          fprm.dim2 = static_cast<std::int32_t>(GridDimension[2]);
          fprm.gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
          fprm.ge0 = static_cast<std::int32_t>(GridEndIndex[0]);
          fprm.gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
          fprm.ge1 = static_cast<std::int32_t>(GridEndIndex[1]);
          fprm.gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
          fprm.ge2 = static_cast<std::int32_t>(GridEndIndex[2]);
          fprm.f_dens = static_cast<std::int16_t>(DensNum);
          fprm.rho_thresh = min_thresh;
          std::vector<enzo::star::StarCandidateCell> cands;
          const std::int32_t cand_count = enzo::star::FilterStarCandidatesDevice(
              this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), fprm, sub_boxes, cands,
              true);
          if (cand_count == 0) {
            NumberOfNewParticles = 0;
            return SUCCESS;
          }
        }
      }
    }
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* First, set under_subgrid field */
  HierarchyEntry *Subgrid;
  this->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
  for (Subgrid = SubgridPointer; Subgrid; Subgrid = Subgrid->NextGridThisLevel)
    this->ZeroSolutionUnderSubgrid(Subgrid->GridData, ZERO_UNDER_SUBGRID_FIELD);

  /* initialize */

  LCAPERF_START("grid_ActiveParticleHandler");

  /* First we identify the data dependencies */

  struct ActiveParticleFormationDataFlags flags = flags_default;

  int i;
  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleTypeToEvaluate->DescribeSupplementalData(flags);
  }

  struct ActiveParticleFormationData supplemental_data = data_default;
  supplemental_data.level = level;
  supplemental_data.GridID = this->ID;

  enzo::ScratchScope scratch;
  ActiveParticleType::ConstructData(this, flags, supplemental_data, scratch);

  /******************** FORMATION ********************/

  const bool track_mctp = enzo::mctp::IsBaryonCycleActive();
  const int old_nap = NumberOfActiveParticles;
  const int grid_size = this->GetGridSize();
  Real *mctp_rho_pre = nullptr;
  if (track_mctp && supplemental_data.DensNum >= 0 && grid_size > 0) {
    mctp_rho_pre = scratch.alloc<Real>(static_cast<std::size_t>(grid_size));
    const Real *cur_rho = BaryonField[supplemental_data.DensNum];
    std::copy(cur_rho, cur_rho + grid_size, mctp_rho_pre);
  }

  NumberOfNewParticles = 0;
  /* Now we iterate */
  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleTypeToEvaluate->EvaluateFormation(this, supplemental_data);
  }
  NumberOfNewParticles = supplemental_data.NumberOfNewParticles;

  std::vector<enzo::mctp::LocalCellSinkClaim> mctp_captures;
  if (track_mctp && mctp_rho_pre != nullptr && NumberOfNewParticles > 0) {
    auto &store = enzo::mctp::RankMCTracerStore::instance();
    const Real *post_rho = BaryonField[supplemental_data.DensNum];
    std::unordered_map<int, std::vector<int>> cell_to_ords;
    for (int ord = 0; ord < NumberOfNewParticles; ++ord) {
      ActiveParticleType *ap = supplemental_data.NewParticles[ord];
      if (ap == nullptr || !(ap->ReturnMass() > static_cast<double>(10.0 * tiny_number))) {
        continue;
      }
      const int cidx = store.resolve_active_cell_index(this, ap->ReturnPosition());
      if (cidx >= 0 && cidx < grid_size) {
        cell_to_ords[cidx].push_back(ord);
      }
    }
    for (const auto &kv : cell_to_ords) {
      const int cidx = kv.first;
      const Real actual_drho = mctp_rho_pre[cidx] - post_rho[cidx];
      if (!(actual_drho > static_cast<Real>(10.0 * tiny_number))) {
        continue;
      }
      double sum_m = 0.0;
      for (int ord : kv.second) {
        sum_m += supplemental_data.NewParticles[ord]->ReturnMass();
      }
      if (!(sum_m > 0.0)) {
        continue;
      }
      for (int ord : kv.second) {
        ActiveParticleType *ap = supplemental_data.NewParticles[ord];
        enzo::mctp::LocalCellSinkClaim cl{};
        cl.cell_idx = cidx;
        cl.rho_pre = mctp_rho_pre[cidx];
        cl.drained_drho =
            static_cast<Real>(static_cast<double>(actual_drho) * (ap->ReturnMass() / sum_m));
        cl.existing_carrier_id = -1;
        cl.newborn_ordinal = ord;
        const FLOAT *p = ap->ReturnPosition();
        for (int d = 0; d < 3; ++d) {
          cl.carrier_pos[d] = p[d];
        }
        mctp_captures.push_back(cl);
      }
    }
  }

  /* Now we copy the particles from NewParticles into a statically allocated
   * array */

  if (NumberOfNewParticles > 0) {
    this->AddActiveParticles(supplemental_data.NewParticles, 0, NumberOfNewParticles);
    if (debug2)
      enzo::print("Creating {} new active particles\n", NumberOfNewParticles);
  }

  /******************** FEEDBACK ********************/

  std::vector<double> mctp_ap_pre_mass;
  if (track_mctp && NumberOfActiveParticles > 0) {
    mctp_ap_pre_mass.resize(static_cast<std::size_t>(NumberOfActiveParticles), 0.0);
    for (int n = 0; n < NumberOfActiveParticles; ++n) {
      if (ActiveParticles[n] != nullptr) {
        mctp_ap_pre_mass[static_cast<std::size_t>(n)] = ActiveParticles[n]->ReturnMass();
      }
    }
  }

  /* Now we iterate */
  if (NumberOfActiveParticles > 0)
    for (i = 0; i < EnabledActiveParticlesCount; i++) {
      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
      ActiveParticleTypeToEvaluate->EvaluateFeedback(this, supplemental_data);
    }

  std::vector<enzo::mctp::LocalStencilSourceEvent> mctp_releases;
  if (track_mctp && !mctp_ap_pre_mass.empty()) {
    const int ncheck =
        std::min<int>(NumberOfActiveParticles, static_cast<int>(mctp_ap_pre_mass.size()));
    for (int n = 0; n < ncheck; ++n) {
      ActiveParticleType *ap = ActiveParticles[n];
      if (ap == nullptr) {
        continue;
      }
      const double pre_m = mctp_ap_pre_mass[static_cast<std::size_t>(n)];
      const double post_m = ap->ReturnMass();
      const double dm = pre_m - post_m;
      if (!(pre_m > 0.0) || !(dm > static_cast<double>(tiny_number))) {
        continue;
      }
      enzo::mctp::LocalStencilSourceEvent rev{};
      const PINT cur_id = ap->ReturnID();
      if (cur_id >= 0 && cur_id != INT_UNDEFINED) {
        rev.existing_carrier_id = cur_id;
        rev.newborn_ordinal = -1;
      } else {
        rev.existing_carrier_id = -1;
        rev.newborn_ordinal = n - old_nap;
      }
      rev.pre_mass = static_cast<Real>(pre_m);
      rev.ejected_mass = static_cast<Real>(dm);
      const FLOAT *p = ap->ReturnPosition();
      for (int d = 0; d < GridRank && d < 3; ++d) {
        rev.center_ijk[d] = static_cast<int>((p[d] - CellLeftEdge[d][0]) / CellWidth[d][0]);
      }
      rev.dist_rad = std::max(0, ap->GetFeedbackDistRadius());
      rev.dist_step = std::max(0, ap->GetFeedbackDistCellStep());
      mctp_releases.push_back(rev);
    }
  }
  if (track_mctp) {
    enzo::mctp::RecordPendingGridActiveParticleEvents(
        this, old_nap, NumberOfNewParticles, std::move(mctp_captures), std::move(mctp_releases));
  }

  ActiveParticleType::DestroyData(this, supplemental_data);

  this->FreeBaryonFieldSlot(NumberOfBaryonFields);  // refinement flag field

  //if (debug) printf("StarParticle: end\n");

  LCAPERF_STOP("grid_ActiveParticleHandler");
  return SUCCESS;
}

int grid::ActiveParticleHandler_Convert(HierarchyEntry *SubgridPointer, int level, int gridnum,
                                        int &NumberOfNewParticles) {
  if (NumberOfParticles == 0)
    return SUCCESS;
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  if (NumberOfBaryonFields == 0)
    return SUCCESS;
  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                      enzo::target::AccessMode::kReadWrite);
  struct ActiveParticleFormationData supplemental_data = data_default;
  supplemental_data.level = level;
  supplemental_data.GridID = this->ID;
  supplemental_data.NumberOfNewParticles = 0;
  /* First, set under_subgrid field */
  HierarchyEntry *Subgrid;
  this->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
  for (Subgrid = SubgridPointer; Subgrid; Subgrid = Subgrid->NextGridThisLevel)
    this->ZeroSolutionUnderSubgrid(Subgrid->GridData, ZERO_UNDER_SUBGRID_FIELD);

  /* initialize */

  LCAPERF_START("grid_ActiveParticleHandler_Convert");

  int particles2convert = 0;

  enzo::ScratchScope scratch;
  int *hasharray = scratch.alloc<int>(static_cast<std::size_t>(NumberOfParticles));
  for (int i = 0; i < NumberOfParticles; i++)
    hasharray[i] = 1;
  NumberOfNewParticles = 0;
  for (int i = 0; i < NumberOfParticles; i++) {
    const char *ap_name = NULL;
    if (ParticleType[i] == PARTICLE_TYPE_CLUSTER) {
      ap_name = "CenOstriker";
    } else if (ParticleType[i] == PARTICLE_TYPE_SINGLE_STAR) {
      ap_name = "PopIII";
    }
    if (ap_name != NULL) {
      particles2convert++;
      ActiveParticleType_info *my_type = get_active_particle_types()[ap_name];
      int enabled_num = my_type->GetEnabledParticleID();
      hasharray[i] = 0;
      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[enabled_num];
      ActiveParticleTypeToEvaluate->CreateParticle(this, supplemental_data, i);
    }
  }

  /* Now we copy the particles from NewParticles into a statically allocated
   * array */

  //if(totalconverted)
  // printf("%s: Adding %" ISYM " new active particles to grid (total = %" ISYM ")\n", __FUNCTION__,
  //	   supplemental_data.NumberOfNewParticles, totalconverted); fflush(stdout);
  NumberOfNewParticles = supplemental_data.NumberOfNewParticles;
  if (NumberOfNewParticles > 0) {
    this->AddActiveParticles(supplemental_data.NewParticles, 0, NumberOfNewParticles);
    //printf("Creating %" ISYM " new active particles\n", NumberOfNewParticles);
  }
#if H_DEBUG
  if (particles2convert) {
    enzo::print("{}: P{}: particles2convert = {}\t NumberOfParticles = {}\n", __FUNCTION__,
                MyProcessorNumber, particles2convert, NumberOfParticles);
    enzo::print("{}: NumberOfStars = {}\n", __FUNCTION__, ReturnNumberOfStars());
    enzo::print("{}: NumberOfStarParticles = {}\n", __FUNCTION__, ReturnNumberOfStarParticles());
  }
#endif
  if (particles2convert > 0) {
    if (this->IsStoreBackedParticleSlice()) {
      auto &store = enzo::particles::RankParticleStore::instance();
      const int slice_begin = this->GetParticleSliceBegin();
      for (int i = 0; i < NumberOfParticles; i++) {
        if (hasharray[i] == 0) {
          store.mark_deleted_slot(slice_begin + i, nullptr, false);
        }
      }
      if (!enzo_omp::in_parallel()) {
        store.flush_mutations(this->GetStoreGridLevel());
      }
    } else {
      int ii = 0;
      /* Destroy particles that are now active particles */
      for (int i = 0; i < NumberOfParticles; i++) {
        if (hasharray[i] == 1) {
          for (int j = 0; j < MAX_DIMENSION; j++) {
            ParticlePosition[j][ii] = ParticlePosition[j][i];
            ParticleVelocity[j][ii] = ParticleVelocity[j][i];
          }
          ParticleMass[ii] = ParticleMass[i];
          ParticleNumber[ii] = ParticleNumber[i];
          ParticleType[ii] = ParticleType[i];
          for (int j = 0; j < NumberOfParticleAttributes; j++)
            ParticleAttribute[j][ii] = ParticleAttribute[j][i];
          ii++;
        }
      }
      SetNumberOfParticles(ii);
    }
    NumberOfStarParticles = NumberOfStarParticles - particles2convert;
  }

  this->FreeBaryonFieldSlot(NumberOfBaryonFields);  // refinement flag field

  LCAPERF_STOP("grid_ActiveParticleHandler_Convert");
#if H_DEBUG
  if (particles2convert) {
    enzo::print("P{}: NumberOfParticles now on grid = {}\t Number of Star Particles = {}\n",
                MyProcessorNumber, NumberOfParticles, NumberOfStarParticles);
  }
#endif
  return SUCCESS;
}
