/***********************************************************************
/
/  GRID CLASS (SPLIT PARTICLES INTO CHILDREN PARTICLES)
/
/  written by: Ji-hoon Kim
/  date:       October, 2009
/  modified1:  

/  PURPOSE: This routine splits particles into 13 (=12+1) children particles 
/           when requested.  See Kitsionas & Whitworth (2002) for the
/           technical details of particle splitting,  which was already 
/           implemented and used in SPH/Gadget.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"

#define NO_DEBUG_PS

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint grid::ParticleSplitter(Eint level, Eint iteration, Eint NumberOfIDs, long *MustRefineIDs) {
  if (ParticleSplitterIterations == 0)
    return SUCCESS;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  if (GridRank <= 2)
    ENZO_FAIL("GridRank <= 2 has never been tested; do you really want to continue?");

  /* Initialize */

  Eint dim, i, j;
  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;

  LCAPERF_START("grid_ParticleSplitter");

  /* Compute size (in floats) of the current grid. */

  for (dim = 0; dim < GridRank; dim++)

    /* Find fields: density, total energy, velocity1-3. */

    this->DebugCheck("ParticleSplitter");
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Find metallicity field and set flag. */

  Eint SNColourNum, MetalNum, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum, MetalIaNum,
      MetalIINum;
  Eint MetallicityField = FALSE;

  if (this->IdentifyColourFields(SNColourNum, MetalNum, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  MetalNum = enzo::max(MetalNum, SNColourNum);
  MetallicityField = (MetalNum > 0) ? TRUE : FALSE;

  /* Compute the redshift. */

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    CosmologyComputeExpansionFactor(Time, &a, &dadt);

  /* Set the units. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  Real CellWidthTemp = Real(CellWidth[0][0]);

  /* Generate a fake grid to keep the particles in. */

  grid *tg = new grid;
  tg->GridRank = GridRank;
  tg->ProcessorNumber = ProcessorNumber;

  /* Allocate space for new particles. */

  Eint ChildrenPerParent =
      CHILDRENPERPARENT;  //12+1 = 13 will be the final number of particles per parent
  Eint MaximumNumberOfNewParticles = ChildrenPerParent * NumberOfParticles + 1;
  tg->AllocateNewParticles(MaximumNumberOfNewParticles);

  Eint NumberOfNewParticles = 0;

  /* ------------------------------------------------------------------- */
  /*                       NOW SPLIT THE PARTICLES                       */
  /* ------------------------------------------------------------------- */

#ifdef DEBUG_PS
  enzo::print(
      stdout,
      "grid::ParticleSplitter:  NumberOfParticles before splitting = {}, MyProcessorNumber = {}\n",
      NumberOfParticles, MyProcessorNumber);
#endif

  if (NumberOfParticles > 0) {
#define NO_PARTICLE_IN_GRID_CHECK

#ifdef PARTICLE_IN_GRID_CHECK
    Eint xindex, yindex, zindex;
    for (i = 0; i < NumberOfParticles; i++) {
      xindex = (Eint)((ParticlePosition[0][i] - CellLeftEdge[0][0]) / CellWidthTemp);
      yindex = (Eint)((ParticlePosition[1][i] - CellLeftEdge[1][0]) / CellWidthTemp);
      zindex = (Eint)((ParticlePosition[2][i] - CellLeftEdge[2][0]) / CellWidthTemp);

      if (xindex < 0 || xindex >= GridDimension[0] || yindex < 0 || yindex >= GridDimension[1] ||
          zindex < 0 || zindex >= GridDimension[2])
        enzo::print(stdout,
                    "grid::PS: parent particle out of grid (C level): xind, yind, zind, level = "
                    "{}, {}, {}, {}\n",
                    xindex, yindex, zindex, level);
    }
#endif

    /* Before splitting, set particle type to must-refine if given in
       the provided list. Only do this for the first iteration because
       in the later iterations, the particle types are propagated to
       the split particles. */

    if (ParticleSplitterMustRefine == TRUE && MustRefineIDs != NULL && iteration == 0) {
      for (i = 0; i < NumberOfParticles; i++) {
        for (j = 0; j < NumberOfIDs; j++) {
          if (this->ParticleNumber[i] == MustRefineIDs[j]) {
            this->ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
            break;
          }
        }  // ENDFOR j
      }  // ENDFOR i
    }

    if (!tg->CreateChildParticles(CellWidthTemp, NumberOfParticles, ParticleMass, ParticleType,
                                  ParticlePosition, ParticleVelocity, ParticleAttribute,
                                  CellLeftEdge, GridDimension, MaximumNumberOfNewParticles,
                                  iteration, &NumberOfNewParticles)) {
      enzo::print(stdout, "Failed to create child particles in grid {}\n", this->GetGridID());
      return FAIL;
    }
  }

  /* Move any new particles into their new homes. */

  if (NumberOfNewParticles > 0) {
#ifdef DEBUG_PS
    enzo::print(stdout,
                "grid::ParticleSplitter:  NumberOfNewParticles = {}, MyProcessorNumber = {}\n",
                NumberOfNewParticles, MyProcessorNumber);
#endif

    /* If specified and no ID list given, set all particle types to
       must-refine */

    if (ParticleSplitterMustRefine == TRUE && MustRefineIDs == NULL) {
      for (i = 0; i < NumberOfNewParticles; i++)
        tg->ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
    }

    /* If not set in the above routine, then set the metal fraction to zero. */

    if (MetallicityField == FALSE && NumberOfParticleAttributes > 1)
      for (i = 0; i < NumberOfNewParticles; i++)
        tg->ParticleAttribute[2][i] = 0.0;

    /* Set the particle numbers (=indices). Following the convention 
       in Grid_StarParticleHandler, particles won't get indices here;  
       instead it will be done in CommunicationUpdateStarParticleCount in ParticleSplitter. 
       Plus, because we create different types of particles, 
       here we set ParticleNumber differently so that they can be dealt with later. */

    for (i = 0; i < NumberOfNewParticles; i++)
      tg->ParticleNumber[i] = INT_UNDEFINED;

    /* Move Particles into this grid (set cell size) using the fake grid. */

    tg->NumberOfParticles = NumberOfNewParticles;
    for (dim = 0; dim < GridRank; dim++) {
      tg->CellWidth[dim] = new FLOAT[1];
      tg->CellWidth[dim][0] = CellWidth[dim][0];
    }
    this->MoveAllParticles(1, &tg);

#ifdef DEBUG_PS
    enzo::print(stdout,
                "grid::ParticleSplitter:  NumberOfParticles(New) = {}, MyProcessorNumber = {}\n",
                NumberOfParticles, MyProcessorNumber);
#endif

  }  // end: if (NumberOfNewParticles > 0)

  /* Clean up. */

  delete tg;  // temporary grid

  LCAPERF_STOP("grid_ParticleSplitter");
  return SUCCESS;
}
