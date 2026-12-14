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
#include "ActiveParticle.h"
#define H_DEBUG 0
/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint grid::ActiveParticleHandler(HierarchyEntry *SubgridPointer, Eint level, Real dtLevelAbove,
                                 Eint &NumberOfNewParticles) {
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
      for (Eint ti = 0; ti < EnabledActiveParticlesCount; ti++) {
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
        Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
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
            Eint ss[3] = {0, 0, 0}, se[3] = {-1, -1, -1};
            for (Eint d = 0; d < 3; d++) {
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

  Eint i;
  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleTypeToEvaluate->DescribeSupplementalData(flags);
  }

  struct ActiveParticleFormationData supplemental_data = data_default;
  supplemental_data.level = level;
  supplemental_data.GridID = this->ID;

  ActiveParticleType::ConstructData(this, flags, supplemental_data);

  /******************** FORMATION ********************/

  NumberOfNewParticles = 0;
  /* Now we iterate */
  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleTypeToEvaluate->EvaluateFormation(this, supplemental_data);
    NumberOfNewParticles += supplemental_data.NumberOfNewParticles;
  }

  /* Now we copy the particles from NewParticles into a statically allocated
   * array */

  if (NumberOfNewParticles > 0) {
    this->AddActiveParticles(supplemental_data.NewParticles, 0, NumberOfNewParticles);
    if (debug2)
      enzo::print("Creating {} new active particles\n", NumberOfNewParticles);
  }

  /******************** FEEDBACK ********************/

  /* Now we iterate */
  if (NumberOfActiveParticles > 0)
    for (i = 0; i < EnabledActiveParticlesCount; i++) {
      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
      ActiveParticleTypeToEvaluate->EvaluateFeedback(this, supplemental_data);
    }

  ActiveParticleType::DestroyData(this, supplemental_data);

  //if (debug) printf("StarParticle: end\n");

  LCAPERF_STOP("grid_ActiveParticleHandler");
  return SUCCESS;
}

Eint grid::ActiveParticleHandler_Convert(HierarchyEntry *SubgridPointer, Eint level, Eint gridnum,
                                         Eint &NumberOfNewParticles) {
  if (NumberOfParticles == 0)
    return SUCCESS;
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  if (NumberOfBaryonFields == 0)
    return SUCCESS;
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

  Eint particles2convert = 0;

  Eint *hasharray = new Eint[NumberOfParticles];
  for (Eint i = 0; i < NumberOfParticles; i++)
    hasharray[i] = 1;
  NumberOfNewParticles = 0;
  for (Eint i = 0; i < NumberOfParticles; i++) {
    switch (ParticleType[i]) {
      case PARTICLE_TYPE_CLUSTER:
        //      if (this->Time >= ParticleAttribute[0][i] &&
        //	  this->Time <= ParticleAttribute[0][i] +
        //	  LifetimeFactor * ParticleAttribute[1][i]) {

        //printf("P%" ISYM ": OK we are going to convert particle type %" ISYM " (P2) on grid %" ISYM "\n",
        //		 MyProcessorNumber, ParticleType[i], gridnum);
        {
          particles2convert++;
          char *dummy = new char[MAX_LINE_LENGTH];
          strcpy(dummy, "CenOstriker");
          ActiveParticleType_info *my_type = get_active_particle_types()[dummy];
          Eint enabled_num = my_type->GetEnabledParticleID();
          hasharray[i] = 0;
          /* OK we found a CenOstriker particles - make it into an active particle */
          ActiveParticleType_info *ActiveParticleTypeToEvaluate =
              EnabledActiveParticles[enabled_num];
          ActiveParticleTypeToEvaluate->CreateParticle(this, supplemental_data, i);
        }
        break;

      case PARTICLE_TYPE_SINGLE_STAR:
        //       if (this->Time >= ParticleAttribute[0][i] &&
        //	  this->Time <= ParticleAttribute[0][i] +
        //	  LifetimeFactor * ParticleAttribute[1][i]) {
        //printf("P%" ISYM ": OK we are going to convert particle type %" ISYM " (P3) on grid %" ISYM "\n",
        //     MyProcessorNumber, ParticleType[i], gridnum);
        {
          particles2convert++;
          char *dummy = new char[MAX_LINE_LENGTH];
          strcpy(dummy, "PopIII");
          ActiveParticleType_info *my_type = get_active_particle_types()[dummy];
          Eint enabled_num = my_type->GetEnabledParticleID();
          hasharray[i] = 0;
          /* OK we found a PopIII particles - make it into an active particle */
          ActiveParticleType_info *ActiveParticleTypeToEvaluate =
              EnabledActiveParticles[enabled_num];
          ActiveParticleTypeToEvaluate->CreateParticle(this, supplemental_data, i);
        }
        break;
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
    Eint ii = 0;
    /* Destroy particles that are now active particles */
    for (Eint i = 0; i < NumberOfParticles; i++) {
      if (hasharray[i] == 1) {
        for (Eint j = 0; j < MAX_DIMENSION; j++) {
          ParticlePosition[j][ii] = ParticlePosition[j][i];
          ParticleVelocity[j][ii] = ParticleVelocity[j][i];
          //ParticleAcceleration[j][ii] = ParticleAcceleration[j][i];
        }
        //if(ParticleAcceleration[i] != NULL)
        // ParticleAcceleration[MAX_DIMENSION][ii] = ParticleAcceleration[MAX_DIMENSION][i];

        ParticleMass[ii] = ParticleMass[i];
        ParticleNumber[ii] = ParticleNumber[i];
        ParticleType[ii] = ParticleType[i];
        for (Eint j = 0; j < NumberOfParticleAttributes; j++)
          ParticleAttribute[j][ii] = ParticleAttribute[j][i];
        ii++;
      }
    }
    SetNumberOfParticles(ii);
    NumberOfStarParticles = NumberOfStarParticles - particles2convert;
  }

  LCAPERF_STOP("grid_ActiveParticleHandler_Convert");
#if H_DEBUG
  if (particles2convert) {
    enzo::print("P{}: NumberOfParticles now on grid = {}\t Number of Star Particles = {}\n",
                MyProcessorNumber, NumberOfParticles, NumberOfStarParticles);
  }
#endif
  return SUCCESS;
}
