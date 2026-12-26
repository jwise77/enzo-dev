/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A TURBULENCE SIMULATION)
/
/  written by: Alexei Kritsuk
/  date:       January, 2004
/  modified1:  Robert Harkness
/  date:       April 2008
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#ifdef USE_MPE
#include "mpe.h"
#endif /* USE_MPE */
#endif /* USE_MPI */

#include <hdf5.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>

//#include "performance.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "fortran.def"
#include "flowdefs.h"
#include "error.h"
#include "InitsReadFile.h"
void my_exit(int status);

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

/* Initialize a 3D hydrodynamic or MHD turbulence simulation grid from files or uniform ICs.

   Purpose: Configures baryon, MHD, and optional random-forcing fields on a grid for
   driven or decaying turbulence runs, supporting both pre-generated HDF5 initial
   conditions (including ParallelRootGridIO subgrid offsets) and uniform fallback states.

   Physics & Units: Density, velocity, magnetic field, and either total energy, gas
   pressure, or temperature are loaded in code units (or initialized uniformly with
   optional white-noise density perturbations). Specific total energy adds kinetic energy
   (0.5*v^2) and magnetic energy (0.5*B^2/rho) unless using Zeus hydro or isothermal
   MHD_Li (EOSType == 3). Driven turbulence copies or computes RandomForcingField.

   Algorithm Steps:
     Step 1: Optionally open per-rank log and compute ParallelRootGridIO subgrid offset.
     Step 2: Apply the turbulence field schema and map physical/MHD field indices.
     Step 3: Allocate grid/forcing arrays and load density, energy, velocity, and B-fields.
     Step 4: Load, compute, or copy RandomForcingField acceleration templates.
     Step 5: Apply fallback uniform ICs, perturbations, and kinetic/magnetic energies.

   MPI/Residency Invariants: Field schema registration runs on all MPI ranks; disk I/O
   and field population run only on the owning rank (ProcessorNumber == MyProcessorNumber)
   and defer ParallelRootGridIO top-grid reads when TotalRefinement == 1. */
int grid::TurbulenceSimulationInitializeGrid(
    Real TurbulenceSimulationInitialDensity,
    Real TurbulenceSimulationInitialDensityPerturbationAmplitude,
    Real TurbulenceSimulationInitialTemperature, Real TurbulenceSimulationInitialPressure,
    Real TurbulenceSimulationInitialMagneticField[], char *TurbulenceSimulationMagneticNames[],
    char *TurbulenceSimulationDensityName, char *TurbulenceSimulationTotalEnergyName,
    char *TurbulenceSimulationGasPressureName, char *TurbulenceSimulationGasEnergyName,
    char *TurbulenceSimulationVelocityNames[], char *TurbulenceSimulationRandomForcingNames[],
    int TurbulenceSimulationSubgridsAreStatic, int TotalRefinement) {
  /* declarations */

  int dim, i, vel;

  Real *tempbuffer = NULL;

  FILE *log_fptr;

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  /*
  if ( NumberOfProcessors > 64 )
    if (ParallelRootGridIO != TRUE) {
      ENZO_FAIL("ParallelRootGridIO MUST be set for > 64 cpus!\n");
    }
  */

  // Step 1: Optionally open per-rank debug log and compute ParallelRootGridIO offsets.
  char pid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  char logname[MAX_NAME_LENGTH];
  enzo::copy_str(logname, MAX_NAME_LENGTH, "TSlog.");
  enzo::append_str(logname, MAX_NAME_LENGTH, pid);

  if (io_log) {
    log_fptr = fopen(logname, "a");
    enzo::print(log_fptr, "\n");
    enzo::print(log_fptr, "TSIG ParallelRootGridIO = {}\n", ParallelRootGridIO);
    enzo::print(log_fptr, "Processor {}, Target processor {}\n", MyProcessorNumber,
                ProcessorNumber);
    enzo::print(log_fptr, "TotalRefinement = {}\n", TotalRefinement);
  }

  /* Determine if the data should be loaded in or not. */

  int ReadData = TRUE, Offset[] = {0, 0, 0};

  if (ParallelRootGridIO == TRUE && TotalRefinement == 1)
    ReadData = FALSE;

  if (io_log)
    enzo::print(log_fptr, "ReadData = {}\n", ReadData);

  /* Calculate buffer Offset (same as Grid unless doing ParallelRootGridIO
     (TotalRefinement = -1 if used as a signal that we should really load
     in the data regardless of the value of ParallelRootGridIO). */

  if (ParallelRootGridIO == TRUE && TotalRefinement == -1)
    for (dim = 0; dim < GridRank; dim++)
      Offset[dim] = enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);

  // Step 2: Apply the turbulence field schema and record static-subgrid setting.

  const enzo::init::FieldSchema schema = enzo::init::BuildTurbulenceSimulationFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);
  vel = schema.find_or_zero(Velocity1);

  SubgridsAreStatic = TurbulenceSimulationSubgridsAreStatic;

  // Step 3: On the owning rank, allocate arrays and load HDF5 input fields if enabled.

  if (ProcessorNumber == MyProcessorNumber) {
    /* Skip following if NumberOfBaryonFields == 0. */

    if (NumberOfBaryonFields > 0) {
      int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1,
          B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1;
      IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                 B3Num, PhiNum);

      /* Determine the size of the fields. */

      int size = 1;

      for (dim = 0; dim < GridRank; dim++)
        size *= GridDimension[dim];

      /* Allocate space for the fields. */

      if (ReadData == TRUE) {
        this->AllocateGrids();
      }

      /* If set, allocate space for RandomForcing fields. */

      if (RandomForcing == TRUE && ReadData == TRUE)
        for (int dim = 0; dim < GridRank; dim++)
          if (RandomForcingField[dim] == NULL)
            RandomForcingField[dim] = new Real[size];

      /* Read the density field. */

      if (TurbulenceSimulationDensityName != NULL && ReadData)
        if (ReadFile(TurbulenceSimulationDensityName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[0], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading density field.\n");
        }

      /* Read the total energy field. */
      if (TurbulenceSimulationTotalEnergyName != NULL && ReadData &&
          !(HydroMethod == MHD_Li && EOSType == 3))

        if (ReadFile(TurbulenceSimulationTotalEnergyName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[TENum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading total energy field.\n");
        }

      /* Read the gas pressure field. */

      if (TurbulenceSimulationGasPressureName != NULL && ReadData)
        if (ReadFile(TurbulenceSimulationGasPressureName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[TENum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading total energy field.\n");
        }

      /* Read the gas energy field. */

      if (TurbulenceSimulationGasEnergyName != NULL && DualEnergyFormalism && ReadData)
        if (ReadFile(TurbulenceSimulationGasEnergyName, GridRank, GridDimension, GridStartIndex,
                     GridEndIndex, Offset, BaryonField[GENum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading gas energy field.\n");
        }

      /* Read the velocity fields. */

      int part = 0, npart = 0;
      if (TurbulenceSimulationVelocityNames[0] != NULL && ReadData)
        for (dim = 0; dim < GridRank; dim++) {
          if (strcmp(TurbulenceSimulationVelocityNames[0], TurbulenceSimulationVelocityNames[1]) ==
              0) {
            part = dim;
            npart = 3;
          } else {
            part = 0;
            npart = 1;
          }
          if (ReadFile(TurbulenceSimulationVelocityNames[dim], GridRank, GridDimension,
                       GridStartIndex, GridEndIndex, Offset, BaryonField[Vel1Num + dim],
                       &tempbuffer, part, npart) == FAIL) {
            ENZO_VFAIL("Error reading velocity field {}.\n", dim)
          }
        }
      /* Read the magnetic fields. */

      if (TurbulenceSimulationMagneticNames[0] != NULL && ReadData &&
          enzo::hydro::is_mhd(HydroMethod)) {
        for (dim = 0; dim < GridRank; dim++) {
          if (strcmp(TurbulenceSimulationMagneticNames[0], TurbulenceSimulationMagneticNames[1]) ==
              0) {
            part = dim;
            npart = 3;
          } else {
            part = 0;
            npart = 1;
          }
          if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE) {
            if (ReadFile(TurbulenceSimulationMagneticNames[dim], GridRank, MagneticDims[dim],
                         MHDStartIndex[dim], MHDEndIndex[dim], Offset, MagneticField[dim],
                         &tempbuffer, part, npart) == FAIL) {
              ENZO_VFAIL("Error reading magnetic field {}.\n", dim)
            }
          }  //MHDCT
          if (enzo::hydro::is_mhd(HydroMethod)) {
            if (ReadFile(TurbulenceSimulationMagneticNames[dim], GridRank, GridDimension,
                         GridStartIndex, GridEndIndex, Offset, BaryonField[B1Num + dim],
                         &tempbuffer, part, npart) == FAIL) {
              ENZO_VFAIL("Error reading magnetic field {}.\n", dim)
            }
          }  //UseMHD

        }  //dim (field)
        if (enzo::hydro::is_mhd_ct(HydroMethod)) {
          this->CenterMagneticField();
        }
      }
      // Step 4: Populate RandomForcingField from files, freshly computed modes, or velocities.

      if (RandomForcing == TRUE && TurbulenceSimulationRandomForcingNames[0] != NULL) {
        /* Read the random forcing fields. */

        if (ReadData)
          for (dim = 0; dim < GridRank; dim++)
            if (ReadFile(TurbulenceSimulationRandomForcingNames[dim], GridRank, GridDimension,
                         GridStartIndex, GridEndIndex, Offset, RandomForcingField[dim], &tempbuffer,
                         0, 1) == FAIL) {
              ENZO_VFAIL("Error reading RandomForcing field {}.\n", dim)
            }
      } else {
        /* OR: copy random forcing fields from initial velocities. */
        if (ReadData) {
          if (TurbulenceSimulationVelocityNames[0] == NULL) {
            //OR compute a brand new one!
            if (this->ComputeRandomForcingFields(0) == FAIL) {
              enzo::print(stderr, " Error in ComputeRandomForcingFields\n");
              return FAIL;
            }
          }
        }  //read

        if (ReadData == TRUE && RandomForcing == TRUE) {
          for (dim = 0; dim < GridRank; dim++)
            for (i = 0; i < size; i++)
              RandomForcingField[dim][i] = BaryonField[vel + dim][i];
        }
      }

      // Step 5: Fill unread density, MHD, and energy fields with analytical defaults.

      if (ReadData) {
        if (TurbulenceSimulationDensityName == NULL) {
          for (i = 0; i < size; i++) {
            BaryonField[DensNum][i] = TurbulenceSimulationInitialDensity;
          }
        }

        for (i = 0; i < size; i++) {
          BaryonField[DensNum][i] *= 1 + TurbulenceSimulationInitialDensityPerturbationAmplitude *
                                             ((Real)rand() / (Real)(RAND_MAX)-0.5);
        }

        // Initialize fallback cell-centered and staggered CT magnetic fields (and Dedner Phi).
        if (enzo::hydro::is_mhd(HydroMethod)) {
          for (dim = 0; dim < 3; dim++) {
            if (TurbulenceSimulationMagneticNames[dim] == NULL)
              for (i = 0; i < size; i++)
                BaryonField[B1Num + dim][i] = TurbulenceSimulationInitialMagneticField[dim];
          }
          if (HydroMethod == MHD_RK) {
            for (i = 0; i < size; i++)
              BaryonField[PhiNum][i] = 0;
          }
        }
        if (enzo::hydro::is_mhd_ct(HydroMethod) == TRUE &&
            TurbulenceSimulationMagneticNames[0] == NULL) {
          if (MagneticField[0] == NULL || MagneticField[1] == NULL || MagneticField[2] == NULL) {
            this->EnsureMHDSlabAdopted();
            if (MHDFieldSlab_ == NULL) {
              this->AllocateMHDSlab(true);
            }
          }
          for (int field = 0; field < 3; field++) {
            for (i = 0; i < MagneticSize[field]; i++)
              MagneticField[field][i] = TurbulenceSimulationInitialMagneticField[field];
          }  //field
        }
        // Convert pressure/temperature to specific internal energy and add kinetic + B^2/2rho.
        if (!(HydroMethod == MHD_Li && EOSType == 3)) {
          if (TurbulenceSimulationTotalEnergyName == NULL &&
              TurbulenceSimulationGasPressureName != NULL) {
            for (i = 0; i < size; i++)
              BaryonField[1][i] /= (BaryonField[0][i] * (Gamma - 1));
          }

          if (TurbulenceSimulationTotalEnergyName == NULL &&
              TurbulenceSimulationGasPressureName == NULL) {
            if (TurbulenceSimulationInitialTemperature != FLOAT_UNDEFINED) {
              for (i = 0; i < size; i++)
                BaryonField[1][i] = TurbulenceSimulationInitialTemperature / (Gamma - 1.);
            }
            if (TurbulenceSimulationInitialPressure != FLOAT_UNDEFINED) {
              for (i = 0; i < size; i++) {
                BaryonField[1][i] =
                    TurbulenceSimulationInitialPressure / (Gamma - 1.) / BaryonField[0][i];
              }
            }
          }

          if (TurbulenceSimulationGasEnergyName == NULL && DualEnergyFormalism) {
            for (i = 0; i < size; i++)
              BaryonField[2][i] = BaryonField[1][i];
          }

          if (TurbulenceSimulationTotalEnergyName == NULL && HydroMethod != Zeus_Hydro) {
            for (dim = 0; dim < GridRank; dim++)
              for (i = 0; i < size; i++) {
                BaryonField[1][i] += 0.5 * BaryonField[vel + dim][i] * BaryonField[vel + dim][i];
              }
            if (enzo::hydro::is_mhd(HydroMethod)) {
              for (i = 0; i < size; i++) {
                BaryonField[TENum][i] += (0.5 *
                                          (BaryonField[B1Num][i] * BaryonField[B1Num][i] +
                                           BaryonField[B2Num][i] * BaryonField[B2Num][i] +
                                           BaryonField[B3Num][i] * BaryonField[B3Num][i]) /
                                          BaryonField[DensNum][i]);
              }
            }
          }
        }  //EquationOfState
      }  //ReadData

    }  // end: if (NumberOfBaryonFields > 0)

  }  // end: if (ProcessorNumber == MyProcessorNumber)

  OldTime = Time;

  if (io_log)
    fclose(log_fptr);

  return SUCCESS;
}
