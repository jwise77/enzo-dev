/***********************************************************************
/
/  INITIALIZE RANDOM INITIAL MAGNETIC FIELD SPECTRUM
/
/  written by: Tom Abel
/  date:       June, 2011
/  modified1:
/
/
************************************************************************/
#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CommunicationUtilities.h"

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint MHDDecayingRandomFieldInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                      TopGridData &MetaData, Eint SetBaryonFields) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";

  char line[MAX_LINE_LENGTH];
  Eint level, i;

  /* set default parameters */

  Eint RefineAtStart = TRUE;
  Eint RandomSeed = 1;
  Real rho_medium = 1.0, cs = 1.0, mach = 1.0, Bnaught = 0.0;
  Real Skmin = 1.0, Skmax = 4., Sindex = 11. / 3.;  // Spectrum defaults

  /* read input from file */
  rewind(fptr);
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */

    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "MHDDRF-Density", rho_medium);
    enzo::read_param(line, "MHDDRF-SoundVelocity", cs);
    enzo::read_param(line, "MHDDRF-InitialBfield", Bnaught);
    enzo::read_param(line, "MHDDRF-RandomSeed", RandomSeed);
    // parameters that specify the spectrum. See Turbulence_Generator.C for definitions.
    enzo::read_param(line, "MHDDRF-RMSAlfvenSpeed", mach);
    enzo::read_param(line, "MHDDRF-MinimumWaveNumber", Skmin);
    enzo::read_param(line, "MHDDRF-MaximumWaveNumber", Skmax);
    enzo::read_param(line, "MHDDRF-SpectralIndex", Sindex);

  }  // end input from parameter file

  if (EOSType == 3)
    cs =
        EOSSoundSpeed;  // for an isothermal equations of state this is the speed of sound, no matter what.

  mach = mach / cs;

  /* Convert to code units */

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(" RAW:  rho_medium = {:g},cs = {:g}, v_alfven_RMS = {:g}, Bnaught = {:g} \n",
                rho_medium, cs, mach, Bnaught);
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(" Magnetic spectrum: n = {:g},kmin = {:g}, kmax = {:g} \n", Sindex, Skmin, Skmax);

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0, presu = 1.0, bfieldu = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, MetaData.Time);
  presu = rhou * lenu * lenu / tu / tu;
  bfieldu = sqrt(presu * 4.0 * M_PI);

  rho_medium /= rhou;
  cs /= velu;
  Bnaught /= bfieldu;

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("rhou={:g},velu={:g},lenu={:g},tu={:g},presu={:g},bfieldu={:g}, tempu={:g}\n", rhou,
                velu, lenu, tu, presu, bfieldu, tempu);
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("rho_medium={:g}, cs={:g}, Bnaught={:g}\n", rho_medium, cs, Bnaught);

  HierarchyEntry *CurrentGrid;

  CurrentGrid = &TopGrid;
  while (CurrentGrid != NULL) {
    if (CurrentGrid->GridData->MHDDecayingRandomFieldInitializeGrid(
            rho_medium, cs, mach, Bnaught, RandomSeed, Sindex, Skmin, Skmax, 0, SetBaryonFields) ==
        FAIL) {
      enzo::print(stderr, "Error in MHDDecayingRandomFieldInitializeGrid.\n");
      return FAIL;
    }

    CurrentGrid = CurrentGrid->NextGridThisLevel;
  }

  if (SetBaryonFields) {
    // Compute Normalization
    double v_rms = 0;
    double Volume = 0;
    Real fac = 1;

    CurrentGrid = &TopGrid;
    while (CurrentGrid != NULL) {
      if (CurrentGrid->GridData->PrepareAlfvenVelocityNormalization(&v_rms, &Volume) == FAIL) {
        enzo::print(stderr, "Error in PrepareVelocityNormalization.\n");
        return FAIL;
      }
      CurrentGrid = CurrentGrid->NextGridThisLevel;
      enzo::print(stderr, "v_rms, Volume: {:g}  {:g}\n", v_rms, Volume);
    }

#ifdef USE_MPI
    CommunicationAllReduceValues(&v_rms, 1, MPI_SUM);
    CommunicationAllReduceValues(&Volume, 1, MPI_SUM);
#endif
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "v_alfven_rms, Volume: {:g}  {:g}\n", v_rms, Volume);
    // Carry out the Normalization

    // Normalize Magnetic Fields now
    v_rms = sqrt(v_rms / Volume);  // actuall v_rms
    fac = cs * mach * rho_medium / v_rms;

    CurrentGrid = &TopGrid;
    while (CurrentGrid != NULL) {
      if (CurrentGrid->GridData->NormalizeMagneticFields(fac) == FAIL) {
        enzo::print(stderr, "Error in grid::NormalizeVelocities.\n");
        return FAIL;
      }
      CurrentGrid = CurrentGrid->NextGridThisLevel;
    }

    /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

    if (MinimumMassForRefinement[0] == FLOAT_UNDEFINED) {
      MinimumMassForRefinement[0] = MinimumOverDensityForRefinement[0];
      for (Eint dim = 0; dim < MetaData.TopGridRank; dim++)
        MinimumMassForRefinement[0] *=
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
    }

    /* If requested, refine the grid to the desired level. */

    if (RefineAtStart) {
      /* Declare, initialize and fill out the LevelArray. */

      LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
      for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
        LevelArray[level] = NULL;
      AddLevel(LevelArray, &TopGrid, 0);

      /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */

      for (level = 0; level < MaximumRefinementLevel; level++) {
        enzo::print("In level {}\n", level);
        if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
          enzo::print(stderr, "Error in RebuildHierarchy.\n");
          return FAIL;
        }
        if (LevelArray[level + 1] == NULL)
          break;

        LevelHierarchyEntry *Temp = LevelArray[level + 1];
        while (Temp != NULL) {
          if (Temp->GridData->MHDDecayingRandomFieldInitializeGrid(
                  rho_medium, cs, fac, Bnaught, RandomSeed, Sindex, Skmin, Skmax, level,
                  SetBaryonFields) == FAIL) {
            enzo::print(stderr, "Error in MHDDecayingRandomFieldInitializeGrid.\n");
            return FAIL;
          }
          Temp = Temp->NextGridThisLevel;
        }
      }  // end: loop over levels

      // Normalize Velocities now
      v_rms = sqrt(v_rms / Volume);  // actuall v_rms
      fac = cs * mach / v_rms;

      for (level = MaximumRefinementLevel; level > 0; level--) {
        LevelHierarchyEntry *Temp = LevelArray[level];
        while (Temp != NULL) {
          if (Temp->GridData->NormalizeMagneticFields(fac) == FAIL) {
            enzo::print(stderr, "Error in grid::NormalizeVelocities.\n");
            return FAIL;
          }
          Temp = Temp->NextGridThisLevel;
        }
      }

      /* Loop back from the bottom, restoring the consistency among levels. */

      for (level = MaximumRefinementLevel; level > 0; level--) {
        LevelHierarchyEntry *Temp = LevelArray[level];
        while (Temp != NULL) {
          if (Temp->GridData->ProjectSolutionToParentGrid(*LevelArray[level - 1]->GridData) ==
              FAIL) {
            enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid.\n");
            return FAIL;
          }
          Temp = Temp->NextGridThisLevel;
        }
      }

    }  // end: if (RefineAtStart)

    /* set up field names and units */
    Eint count = 0;
    DataLabel[count++] = DensName;
    DataLabel[count++] = Vel1Name;
    DataLabel[count++] = Vel2Name;
    DataLabel[count++] = Vel3Name;
    DataLabel[count++] = TEName;
    if (DualEnergyFormalism) {
      DataLabel[count++] = GEName;
    }
    if (HydroMethod == MHD_RK) {
      DataLabel[count++] = BxName;
      DataLabel[count++] = ByName;
      DataLabel[count++] = BzName;
      DataLabel[count++] = PhiName;
    }

    for (i = 0; i < count; i++) {
      DataUnits[i] = NULL;
    }

  }  // endif SetBaryonFields

  return SUCCESS;
}
