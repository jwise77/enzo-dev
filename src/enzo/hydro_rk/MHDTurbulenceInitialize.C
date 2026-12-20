/***********************************************************************
/
/  INITIALIZE MAGNETIZED TURBULENT CLOUD
/
/  written by: Peng Wang
/  date:       June, 2007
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
#include "EnzoParamIO.h"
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
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);

Eint MHDTurbulenceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData, Eint SetBaryonFields) {
  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  Eint RefineAtStart = TRUE;
  Eint RandomSeed = 1;
  Real rho_medium = 1.0, cs = 1.0, mach = 1.0, Bnaught = 0.0;

  /* read input from file */
  rewind(fptr);
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */

    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "Density", rho_medium);
    enzo::read_param(line, "SoundVelocity", cs);
    enzo::read_param(line, "MachNumber", mach);
    enzo::read_param(line, "InitialBfield", Bnaught);
    enzo::read_param(line, "RandomSeed", RandomSeed);

  }  // end input from parameter file

  /* Convert to code units */
  if (HydroMethod != MHD_RK) {  // if its not with B-field make sure it is zero
    if (Bnaught != 0.)
      enzo::print(
          "InitialBField was non-zero in paramterfile but hydromethod does not support a magnetic "
          "field. Proceeding with setting the initial field to zero.\n");
    Bnaught = 0.0;
  }

  enzo::print(" RAW:  rho_medium = {:g},cs = {:g}, mach = {:g}, Bnaught = {:g} \n", rho_medium, cs,
              mach, Bnaught);

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0, presu = 1.0, bfieldu = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, MetaData.Time);
  presu = rhou * lenu * lenu / tu / tu;
  bfieldu = sqrt(presu * 4.0 * M_PI);

  rho_medium /= rhou;
  cs /= velu;
  Bnaught /= bfieldu;

  enzo::print("rhou={:g},velu={:g},lenu={:g},tu={:g},presu={:g},bfieldu={:g}, tempu={:g}\n", rhou,
              velu, lenu, tu, presu, bfieldu, tempu);
  enzo::print("rho_medium={:g}, cs={:g}, Bnaught={:g}\n", rho_medium, cs, Bnaught);

  HierarchyEntry *CurrentGrid;

  CurrentGrid = &TopGrid;
  while (CurrentGrid != NULL) {
    if (CurrentGrid->GridData->MHDTurbulenceInitializeGrid(
            rho_medium, cs, mach, Bnaught, RandomSeed, 0, SetBaryonFields) == FAIL) {
      enzo::print(stderr, "Error in MHDTurbulenceInitializeGrid.\n");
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
      if (CurrentGrid->GridData->PrepareVelocityNormalization(&v_rms, &Volume) == FAIL) {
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
    enzo::print(stderr, "v_rms, Volume: {:g}  {:g}\n", v_rms, Volume);
    // Carry out the Normalization

    // Normalize Velocities now
    v_rms = sqrt(v_rms / Volume);  // actuall v_rms
    fac = cs * mach / v_rms;

    CurrentGrid = &TopGrid;
    while (CurrentGrid != NULL) {
      if (CurrentGrid->GridData->NormalizeVelocities(fac) == FAIL) {
        enzo::print(stderr, "Error in grid::NormalizeVelocities.\n");
        return FAIL;
      }
      CurrentGrid = CurrentGrid->NextGridThisLevel;
    }

    /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

    enzo::init::SetDefaultMinMassForRefinement(MetaData);

    /* If requested, refine the grid to the desired level. */

    if (RefineAtStart) {
      if (enzo::init::RefineHierarchyAtStart(
              MetaData, TopGrid,
              [&](grid *g, Eint child_level) {
                if (g->MHDTurbulenceInitializeGrid(rho_medium, cs, fac, Bnaught, RandomSeed,
                                                   child_level - 1, SetBaryonFields) == FAIL) {
                  enzo::print(stderr, "Error in MHDTurbulenceInitializeGrid.\n");
                  return FAIL;
                }
                return SUCCESS;
              },
              enzo::init::RefineAtStartOptions{},
              [&](LevelHierarchyEntry *level_array[]) {
                v_rms = sqrt(v_rms / Volume);  // actual v_rms
                fac = cs * mach / v_rms;
                for (Eint lev = MaximumRefinementLevel; lev > 0; --lev) {
                  LevelHierarchyEntry *Temp = level_array[lev];
                  while (Temp != NULL) {
                    if (Temp->GridData->NormalizeVelocities(fac) == FAIL) {
                      enzo::print(stderr, "Error in grid::NormalizeVelocities.\n");
                      return FAIL;
                    }
                    Temp = Temp->NextGridThisLevel;
                  }
                }
                return SUCCESS;
              }) == FAIL) {
        return FAIL;
      }
    }  // end: if (RefineAtStart)

    /* set up field names and units */
    enzo::init::HydroRKSchemaOptions schema_opts;
    schema_opts.include_mhd = true;
    schema_opts.include_driving = true;
    schema_opts.driving_requires_rk = true;
    enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  }  // endif SetBaryonFields

  return SUCCESS;
}
