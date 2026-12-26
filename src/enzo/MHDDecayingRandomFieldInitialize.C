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

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/*
 * Purpose:
 *   Initializes a decaying random magnetic field spectrum (MHDDecayingRandomField) across
 *   level-0 grids and optional startup AMR levels prior to time evolution.
 *
 * Physics & Units:
 *   Reads medium density, sound speed cs (overridden by IsothermalSoundSpeed when
 *   EOSType == 3), target RMS Alfven speed (converted to Alfvenic Mach number v_A,rms / cs),
 *   mean field Bnaught, and spectral parameters (Skmin, Skmax, Sindex). When
 *   UsePhysicalUnit is set, converts CGS inputs to code units using Gaussian B-field
 *   scaling bfieldu = sqrt(4*pi * presu), then globally normalizes B fluctuations from
 *   the volume-weighted RMS Alfven velocity.
 *
 * Algorithm Steps:
 *   Step 1: Parse parameters from fptr, enforce isothermal cs, and convert to code units.
 *   Step 2: Populate level-0 grids with the unnormalized random magnetic field spectrum.
 *   Step 3: Reduce volume-weighted Alfven variance over MPI and rescale level-0 B fields.
 *   Step 4: Set refinement mass threshold, refine at start if requested, register schema.
 *
 * MPI & Invariants:
 *   Collective across all MPI ranks. Sums v_rms and Volume via CommunicationAllReduceValues
 *   with MPI_SUM for rank-consistent normalization; skips field setup if !SetBaryonFields.
 */
int MHDDecayingRandomFieldInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                     TopGridData &MetaData, int SetBaryonFields) {
  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  int RefineAtStart = TRUE;
  int RandomSeed = 1;
  Real rho_medium = 1.0, cs = 1.0, mach = 1.0, Bnaught = 0.0;
  Real Skmin = 1.0, Skmax = 4., Sindex = 11. / 3.;  // Spectrum defaults

  // Step 1: Parse spectrum/medium parameters from fptr and convert to code units.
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
        IsothermalSoundSpeed;  // for an isothermal equations of state this is the speed of sound, no matter what.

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

  // Step 2: Populate level-0 grids with the unnormalized random magnetic field spectrum.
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
    // Step 3: Reduce volume-weighted Alfven variance across MPI and rescale level-0 B.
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

    // Step 4: Set refinement mass threshold, optionally refine at start, and register schema.
    // Converts minimum initial overdensity to mass unless MinimumMass was explicitly set.

    enzo::init::SetDefaultMinMassForRefinement(MetaData);

    /* If requested, refine the grid to the desired level. */

    if (RefineAtStart) {
      if (enzo::init::RefineHierarchyAtStart(
              MetaData, TopGrid,
              [&](grid *g, int child_level) {
                if (g->MHDDecayingRandomFieldInitializeGrid(
                        rho_medium, cs, fac, Bnaught, RandomSeed, Sindex, Skmin, Skmax,
                        child_level - 1, SetBaryonFields) == FAIL) {
                  enzo::print(stderr, "Error in MHDDecayingRandomFieldInitializeGrid.\n");
                  return FAIL;
                }
                return SUCCESS;
              },
              enzo::init::RefineAtStartOptions{},
              [&](LevelHierarchyEntry *level_array[]) {
                v_rms = sqrt(v_rms / Volume);  // actual v_rms
                fac = cs * mach / v_rms;
                for (int lev = MaximumRefinementLevel; lev > 0; --lev) {
                  LevelHierarchyEntry *Temp = level_array[lev];
                  while (Temp != NULL) {
                    if (Temp->GridData->NormalizeMagneticFields(fac) == FAIL) {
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
    enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  }  // endif SetBaryonFields

  return SUCCESS;
}
