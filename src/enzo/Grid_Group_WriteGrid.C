/***********************************************************************
/
/  GRID CLASS (WRITE OUT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2002
/  modified2:  Robert Harkness, July 2006
/  modified3:  Robert Harkness, April 2008
/  modified4:  Matthew Turk, September 2009
/  modified5:  Michael Kuhlen, October 2010, HDF5 hierarchy
/  modified6:  Nathan Goldbaum, November 2011, Active Particle Support
/
/  PURPOSE:
/
************************************************************************/

//  Write grid to file pointer fptr
//     (we assume that the grid is at an appropriate stopping point,
//      where the Old values aren't required)

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "h5utilities.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Grid_WriteGridCommon.h"
#include "ActiveParticle.h"
#include "mctp/RankMCTracerStore.h"

void my_exit(int status);

// HDF5 function prototypes

// function prototypes

void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, int N, int nums[]);
int WriteStringAttr(hid_t dset_id, const char *Alabel, const char *String, FILE *log_fptr);

// Write grid hierarchy metadata, baryon fields, derived diagnostics, MHD-CT staggered
// arrays, particles, active particles, and optional checkpoint state to HDF5 and ASCII.
//
// Format & Conventions:
//   HDF5 array extents are reversed (Fortran order) relative to Enzo's C-order axes.
//   Fields are written in code units except Cooling_Time (converted to positive seconds
//   via TimeUnits). Active-only outputs strip ghost zones unless WriteEverything or
//   WriteGhostZones is TRUE.
//
// Algorithm Steps:
//   Step 1: Build .cpuXXXX file paths and emit rank-0 ASCII hierarchy records.
//   Step 2: Synchronize fields to host, create grid group, optionally update shock fields,
//           and write baryon fields, restart extras, derived diagnostics, and MHD-CT
//           magnetic/electric arrays plus Dark_Matter_Density.
//   Step 3: Write smoothed dark-matter fields when OutputSmoothedDarkMatter > 0.
//   Step 4: Sort and write standard particle arrays when ParticleIOFormat == 0.
//   Step 5: Write enabled active particle types via per-type helper callbacks.
//   Step 6: Write Monte Carlo tracer state when MCTracerParams.IOFormat == 0.
//   Step 7: Write subgrid/boundary fluxes on WriteEverything and close the HDF5 group.
//
// Residency & MPI:
//   Only ROOT_PROCESSOR writes ASCII hierarchy entries; only the owning rank creates
//   the HDF5 group and calls RequireOnHost() before reading baryon/particle/GMFP data.
int grid::Group_WriteGrid(FILE *fptr, char *base_name, int grid_id, hid_t file_id,
                          int WriteEverything) {
  int i, j, dim, field, size, ActiveDim[MAX_DIMENSION];

  int WriteStartIndex[MAX_DIMENSION], WriteEndIndex[MAX_DIMENSION];

  Real *temp;
  Real *temperature = NULL, *dust_temperature = NULL, *cooling_time = NULL;

  hid_t group_id, dset_id;
  hid_t file_type_id;
  hid_t file_dsp_id;
  hid_t old_fields, acc_node;

  hsize_t GMFOutDims[MAX_DIMENSION];
  hsize_t OutDims[MAX_DIMENSION];
  hsize_t FullOutDims[MAX_DIMENSION];
  hsize_t TempIntArray[1];

  herr_t h5_status;
  herr_t h5_error = -1;

  file_type_id = enzo::hdf5_mem_type<Real>();

  char node_name[255];

  int CopyOnlyActive = TRUE;
  if ((WriteEverything == TRUE) || (WriteGhostZones == TRUE))
    CopyOnlyActive = FALSE;

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif
  const char *SmoothedDMLabel[] = {"Dark_Matter_Density", "Velocity_Dispersion",
                                   "Particle_x-velocity", "Particle_y-velocity",
                                   "Particle_z-velocity"};
  /* initialize */

  char id[MAX_GROUP_TAG_SIZE];
  enzo::format_to_buf(id, "{:08d}", grid_id);

  /* make sure quantities defined at least for 3d */

  for (dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  if (WriteBoundary == -1) {
    WriteBoundary = 1;
  }
  if (WriteBoundary == TRUE) {
    for (i = 0; i < 3; i++) {
      WriteStartIndex[i] = 0;
      WriteEndIndex[i] = GridDimension[i] - 1;
    }
  } else {
    for (i = 0; i < 3; i++) {
      WriteStartIndex[i] = GridStartIndex[i];
      WriteEndIndex[i] = GridEndIndex[i];
    }
  }

  for (dim = 0; dim < 3; dim++)
    ActiveDim[dim] = WriteEndIndex[dim] - WriteStartIndex[dim] + 1;

  /* ------------------------------------------------------------------- */
  /* Step 1: Build .cpuXXXX file paths and emit rank-0 ASCII hierarchy metadata. */

  char pid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  char gpid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(gpid, "{:04d}", ProcessorNumber);

  char *groupfilename = new char[MAX_LINE_LENGTH];
  enzo::copy_str(groupfilename, MAX_LINE_LENGTH, base_name);
  enzo::append_str(groupfilename, MAX_LINE_LENGTH, ".cpu");
  enzo::append_str(groupfilename, MAX_LINE_LENGTH, pid);

  char *procfilename = new char[MAX_LINE_LENGTH];
  enzo::copy_str(procfilename, MAX_LINE_LENGTH, base_name);
  enzo::append_str(procfilename, MAX_LINE_LENGTH, ".cpu");
  enzo::append_str(procfilename, MAX_LINE_LENGTH, gpid);

  char *name = new char[MAX_LINE_LENGTH];
  enzo::copy_str(name, MAX_LINE_LENGTH, "/Grid");
  enzo::append_str(name, MAX_LINE_LENGTH, id);

  // Emit full-precision hierarchy records only from rank 0; procfilename names the rank
  // owning this grid's HDF5 .cpuXXXX file.
  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0) {
    enzo::print(fptr, "Task              = {}\n", ProcessorNumber);

    enzo::print(fptr, "GridRank          = {}\n", GridRank);

    enzo::print(fptr, "GridDimension     = ");
    WriteListOfInts(fptr, GridRank, GridDimension);

    enzo::print(fptr, "GridStartIndex    = ");
    WriteListOfInts(fptr, GridRank, GridStartIndex);

    enzo::print(fptr, "GridEndIndex      = ");
    WriteListOfInts(fptr, GridRank, GridEndIndex);

    enzo::print(fptr, "GridLeftEdge      = ");
    WriteListOfFloats(fptr, GridRank, GridLeftEdge);

    enzo::print(fptr, "GridRightEdge     = ");
    WriteListOfFloats(fptr, GridRank, GridRightEdge);

    enzo::print(fptr, "Time              = {}\n", enzo::full_prec(Time));

    if (WriteEverything == TRUE)
      enzo::print(fptr, "OldTime           = {}\n", enzo::full_prec(OldTime));

    enzo::print(fptr, "SubgridsAreStatic = {}\n", SubgridsAreStatic);

    enzo::print(fptr, "NumberOfBaryonFields = {}\n", NumberOfBaryonFields);

    if (NumberOfBaryonFields > 0) {
      enzo::print(fptr, "FieldType = ");

      WriteListOfInts(fptr, NumberOfBaryonFields, FieldType);

      enzo::print(fptr, "BaryonFileName = {}\n", procfilename);

      enzo::print(fptr, "CourantSafetyNumber    = {:f}\n", CourantSafetyNumber);
      enzo::print(fptr, "PPMFlatteningParameter = {}\n", PPMFlatteningParameter);
      enzo::print(fptr, "PPMDiffusionParameter  = {}\n", PPMDiffusionParameter);
      enzo::print(fptr, "PPMSteepeningParameter = {}\n", PPMSteepeningParameter);
    }

    enzo::print(fptr, "NumberOfParticles   = {}\n", NumberOfParticles);
    enzo::print(fptr, "NumberOfActiveParticles = {}\n", NumberOfActiveParticles);
    // Now write out which kind of active particles we have in this grid.
    enzo::print(fptr, "PresentParticleTypes = ");
    if (NumberOfParticles)
      enzo::print(fptr, "DarkMatter ");
    for (int i = 0; i < EnabledActiveParticlesCount; i++) {
      if (ActiveParticleTypeCount[i] > 0) {
        enzo::print(fptr, "{} ", EnabledActiveParticles[i]->particle_name.c_str());
      }
    }
    enzo::print(fptr, "\n");
    // And their counts
    enzo::print(fptr, "ParticleTypeCounts = ");
    if (NumberOfParticles)
      enzo::print(fptr, "{} ", NumberOfParticles);
    for (int i = 0; i < EnabledActiveParticlesCount; i++) {
      if (ActiveParticleTypeCount[i] > 0) {
        enzo::print(fptr, "{} ", ActiveParticleTypeCount[i]);
      }
    }
    enzo::print(fptr, "\n");

    if ((NumberOfParticles > 0) || (NumberOfActiveParticles > 0))
      enzo::print(fptr, "ParticleFileName = {}\n", procfilename);  // must be same as above

    if (SelfGravity)
      enzo::print(fptr, "GravityBoundaryType = {}\n", GravityBoundaryType);
  }

  /* Return if this does not concern us */
  if (MyProcessorNumber != ProcessorNumber) {
    delete[] name;
    delete[] procfilename;
    delete[] groupfilename;
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadOnly);

  /* Open HDF file for writing. */

  group_id = H5Gcreate(file_id, name, 0);
  if (group_id == h5_error) {
    ENZO_FAIL("IO Problem creating Grid Group");
  }

  if (WriteEverything == TRUE) {
    FLOAT dtFixedCopy = this->dtFixed;
    old_fields = H5Gcreate(group_id, "OldFields", 0);
    writeScalarAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "Time", &this->Time);
    writeScalarAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "OldTime", &this->OldTime);
    writeScalarAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "dtFixed", &dtFixedCopy);
  }

  // If requested, find shocks immediately before output.
  if (ShockMethod) {
    // Update the shock fields.
    // If FindShocksOnlyOnOutput > 1, don't update shock fields.
    int temp_shocks_var = FindShocksOnlyOnOutput;
    if (FindShocksOnlyOnOutput <= 1) {
      // Set FindShocksOnlyOnOutput temporarily to 0 so that shocks
      // are found in the ShockHandler routine.
      FindShocksOnlyOnOutput = 0;
      this->ShocksHandler();
      FindShocksOnlyOnOutput = temp_shocks_var;
    }
  }

  /* ------------------------------------------------------------------- */
  /* Step 2: Save baryon fields, restart extras, derived diagnostics, and MHD-CT arrays. */

  if (NumberOfBaryonFields > 0) {
    /* 2a) Set HDF file dimensions (use FORTRAN ordering). */

    for (dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
      FullOutDims[GridRank - dim - 1] = GridDimension[dim];
      GMFOutDims[GridRank - dim - 1] = GravitatingMassFieldDimension[dim];
    }

    /* 2b) Write out co-ordinate values.  Use the centre of each cell. */

    size = 1;

    for (dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];

    /* create temporary buffer */

    temp = new Real[size];

    /* 2c) Loop over fields, writing each one. */

    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (CopyOnlyActive == TRUE) {
        this->write_dataset(GridRank, OutDims, DataLabel[field], group_id, file_type_id,
                            (void *)BaryonField[field], CopyOnlyActive, temp);
        //	fprintf(stderr, "%" ISYM " field\n", field);
      } else {
        this->write_dataset(GridRank, FullOutDims, DataLabel[field], group_id, file_type_id,
                            (void *)BaryonField[field], FALSE);

        /* In this case, we write the OldBaryonField, too */
        if (WriteEverything == TRUE) {
          this->write_dataset(GridRank, FullOutDims, DataLabel[field], old_fields, file_type_id,
                              (void *)OldBaryonField[field], FALSE);
        }
      }

    }  // end of loop over fields

    if (WriteEverything == TRUE) {
      // Persist OldMagneticField face arrays inside OldFields for MHD-CT checkpoints.
      if (enzo::hydro::is_mhd_ct(HydroMethod)) {
        for (field = 0; field < nBfields; field++) {
          if (OldMagneticField[field] != NULL) {
            hsize_t OldMHDOutDims[3];
            for (dim = 0; dim < GridRank; dim++) {
              OldMHDOutDims[GridRank - dim - 1] = MagneticDims[field][dim];
            }
            this->write_dataset(GridRank, OldMHDOutDims, MHDLabel[field], old_fields, file_type_id,
                                (void *)OldMagneticField[field], FALSE);
          }
        }
      }

      /* Clean up our reference here */

      H5Gclose(old_fields);

      if (AccelerationField[0] != NULL) {
        acc_node = H5Gcreate(group_id, "Acceleration", 0);
        if (acc_node == h5_error)
          ENZO_FAIL("Couldn't create Acceleration node!");

        /* If we're to write everything, we must also write
             the AccelerationField */

        for (dim = 0; dim < GridRank; dim++) {
          enzo::format_to_buf(node_name, 254, "AccelerationField{}", dim);
          this->write_dataset(GridRank, FullOutDims, node_name, acc_node, file_type_id,
                              (void *)AccelerationField[dim], FALSE);
        }

        H5Gclose(acc_node);
      }
      if (GravitatingMassField != NULL) {
        this->write_dataset(GridRank, GMFOutDims, "GravitatingMassField", group_id, file_type_id,
                            (void *)GravitatingMassField, FALSE);
      }
      if (PotentialField != NULL) {
        this->write_dataset(GridRank, GMFOutDims, "PotentialField", group_id, file_type_id,
                            (void *)PotentialField, FALSE);
      }
    }

    /* Write observed cost */

    if (this->ObservedCost[0] > 0) {
      hsize_t cost_size = MAX_COMPUTE_TIMERS;
      writeArrayAttribute(group_id, enzo::hdf5_mem_type<Real>(), cost_size, "ObservedCost",
                          this->ObservedCost);
    }

    // Output derived velocity divergence and vorticity (z-only in 2D, all 3 axes in 3D).
    if (VelAnyl == 1) {
      Real *curl_x, *curl_y, *curl_z, *div;

      this->ComputeVectorAnalysisFields(Velocity1, Velocity2, Velocity3, curl_x, curl_y, curl_z,
                                        div);

      this->write_dataset(GridRank, OutDims, "Velocity_Div", group_id, file_type_id, (void *)div,
                          TRUE, temp);
      this->write_dataset(GridRank, OutDims, "Velocity_Vorticity3", group_id, file_type_id,
                          (void *)curl_z, TRUE, temp);

      if (GridRank == 3) {
        this->write_dataset(GridRank, OutDims, "Velocity_Vorticity1", group_id, file_type_id,
                            (void *)curl_x, TRUE, temp);
        this->write_dataset(GridRank, OutDims, "Velocity_Vorticity2", group_id, file_type_id,
                            (void *)curl_y, TRUE, temp);
      }

      delete[] curl_z;
      delete[] div;
      if (GridRank == 3) {
        delete[] curl_x;
        delete[] curl_y;
      }
    }

    // Output magnetic divergence/vorticity for Dedner MHD_RK or face-difference DivB for CT.
    if (BAnyl == 1) {
      if (HydroMethod == MHD_RK) {
        Real *curl_x, *curl_y, *curl_z, *div;

        this->ComputeVectorAnalysisFields(Bfield1, Bfield2, Bfield3, curl_x, curl_y, curl_z, div);

        this->write_dataset(GridRank, OutDims, "B_Div", group_id, file_type_id, (void *)div, TRUE,
                            temp);
        this->write_dataset(GridRank, OutDims, "B_Vorticity3", group_id, file_type_id,
                            (void *)curl_z, TRUE, temp);

        if (GridRank == 3) {
          this->write_dataset(GridRank, OutDims, "B_Vorticity1", group_id, file_type_id,
                              (void *)curl_x, TRUE, temp);
          this->write_dataset(GridRank, OutDims, "B_Vorticity2", group_id, file_type_id,
                              (void *)curl_y, TRUE, temp);
        }

        delete[] curl_z;
        delete[] div;
        if (GridRank == 3) {
          delete[] curl_x;
          delete[] curl_y;
        }
        // Compute CT DivB diagnostic, print grid peak, and write active or full extents.
      } else if (enzo::hydro::is_mhd_ct(HydroMethod)) {
        enzo::print(stdout, "Outputting DivB\n");
        Real *DivB = NULL;
        this->MHD_Diagnose("WriteGrid", DivB);
        Real max_div_b = 0.0;
        for (i = 0; i < size; i++) {
          if (DivB[i] > max_div_b)
            max_div_b = DivB[i];
        }
        enzo::print(stdout, "max(DivB) = {:10.5e}\n", max_div_b);
        if (CopyOnlyActive == TRUE) {
          this->write_dataset(GridRank, OutDims, "DivB", group_id, file_type_id, (void *)DivB, TRUE,
                              temp);
        } else {
          this->write_dataset(GridRank, FullOutDims, "DivB", group_id, file_type_id, (void *)DivB,
                              FALSE);
        }

        delete[] DivB;
      }
    }

    /* If requested, write the gravitational acceleration fields. */
    if (WriteAcceleration) {
      const char *AccelLabel[3] = {"Accel0", "Accel1", "Accel2"};
      for (dim = 0; dim < GridRank; dim++) {
        if (AccelerationField[dim] == NULL) {
          continue;
        }
        if (CopyOnlyActive == TRUE) {
          this->write_dataset(GridRank, OutDims, AccelLabel[dim], group_id, file_type_id,
                              (void *)AccelerationField[dim], TRUE, temp);
        } else {
          this->write_dataset(GridRank, FullOutDims, AccelLabel[dim], group_id, file_type_id,
                              (void *)AccelerationField[dim], FALSE);
        }
      }
    }

    /* If requested, write the External Acceleration field */
    if (WriteExternalAccel == 1) {
      this->ComputeAccelerationFieldExternal();
      this->write_dataset(GridRank, OutDims, "External_Acceleration_x", group_id, file_type_id,
                          (void *)AccelerationField[0], TRUE, temp);
      if (GridRank == 3) {
        this->write_dataset(GridRank, OutDims, "External_Acceleration_y", group_id, file_type_id,
                            (void *)AccelerationField[1], TRUE, temp);
        this->write_dataset(GridRank, OutDims, "External_Acceleration_z", group_id, file_type_id,
                            (void *)AccelerationField[2], TRUE, temp);
      }
    }  // end if for write external acceleration field

    /* If requested, compute and output the temperature field
       as well since its such a pain to compute after the fact. */

    if (OutputTemperature) {
      /* Allocate field and compute temperature. */

      temperature = new Real[size];

      if (this->ComputeTemperatureField(temperature) == FAIL) {
        ENZO_FAIL("Error in grid->ComputeTemperatureField.");
      }

      if (CopyOnlyActive == TRUE) {
        this->write_dataset(GridRank, OutDims, "Temperature", group_id, file_type_id,
                            (void *)temperature, TRUE, temp);
      } else {
        this->write_dataset(GridRank, FullOutDims, "Temperature", group_id, file_type_id,
                            (void *)temperature, FALSE);
      }

      /* Copy active part of field into grid */

      // If outputing dust temperature, keep temperature field for the calculation.
      if (!OutputDustTemperature) {
        delete[] temperature;
      }

    }  // end: if (OutputTemperature)

    // Write staggered face-centered MHD-CT MagneticField components (+1 along normal axis)
    // using a scratch buffer sized for the largest staggered array.
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      hsize_t MHDOutDims[3];
      int MHDActive[3];
      int MHDWriteStartIndex[3], MHDWriteEndIndex[3];
      int BiggieSize = (GridDimension[0] + 1) * (GridDimension[1] + 1) * (GridDimension[2] + 1);
      Real *MHDtmp = new Real[BiggieSize];

      for (field = 0; field < nBfields; field++) {
        if (WriteBoundary == TRUE || WriteEverything == TRUE) {
          for (i = 0; i < 3; i++) {
            MHDWriteStartIndex[i] = 0;
            MHDWriteEndIndex[i] = MagneticDims[field][i] - 1;
          }
        } else {
          for (i = 0; i < 3; i++) {
            MHDWriteStartIndex[i] = MHDStartIndex[field][i];
            MHDWriteEndIndex[i] = MHDEndIndex[field][i];
          }
        }
        for (dim = 0; dim < 3; dim++) {
          MHDActive[dim] = MHDWriteEndIndex[dim] - MHDWriteStartIndex[dim] + 1;
          MHDOutDims[GridRank - dim - 1] = MHDActive[dim];
        }

        this->write_dataset(GridRank, MHDOutDims, MHDLabel[field], group_id, file_type_id,
                            (void *)MagneticField[field], TRUE, MHDtmp, MHDWriteStartIndex,
                            MHDWriteEndIndex, MHDActive, MagneticDims[field]);
      }
      // Optionally write edge-centered ElectricField and time-averaged AvgElectricField.
      if ((MHD_WriteElectric || WriteEverything == TRUE) && ElectricField[0] != NULL) {
        for (field = 0; field < nBfields; field++) {
          if (WriteBoundary == TRUE || WriteEverything == TRUE) {
            for (i = 0; i < 3; i++) {
              MHDWriteStartIndex[i] = 0;
              MHDWriteEndIndex[i] = ElectricDims[field][i] - 1;
            }
          } else {
            for (i = 0; i < 3; i++) {
              MHDWriteStartIndex[i] = MHDeStartIndex[field][i];
              MHDWriteEndIndex[i] = MHDeEndIndex[field][i];
            }
          }
          for (dim = 0; dim < 3; dim++) {
            MHDActive[dim] = MHDWriteEndIndex[dim] - MHDWriteStartIndex[dim] + 1;
            MHDOutDims[GridRank - dim - 1] = MHDActive[dim];
          }

          this->write_dataset(GridRank, MHDOutDims, MHDeLabel[field], group_id, file_type_id,
                              (void *)ElectricField[field], TRUE, MHDtmp, MHDWriteStartIndex,
                              MHDWriteEndIndex, MHDActive, ElectricDims[field]);
          if (AvgElectricField[field] != NULL) {
            char name[30];
            enzo::format_to_buf(name, "AvgElec{}", field);
            this->write_dataset(GridRank, MHDOutDims, name, group_id, file_type_id,
                                (void *)AvgElectricField[field], TRUE, MHDtmp, MHDWriteStartIndex,
                                MHDWriteEndIndex, MHDActive, ElectricDims[field]);
          }
        }
      }  //WriteElectric
      delete[] MHDtmp;
    }  //UseMHDCT

    /* If requested, compute and output the dust temperature field
       as well since its such a pain to compute after the fact. */

    if (OutputDustTemperature != FALSE) {
      /* Get temperature field if we do not already have it. */

      if (!OutputTemperature) {
        temperature = new Real[size];

        if (this->ComputeTemperatureField(temperature) == FAIL) {
          ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
        }
      }

      /* Allocate field and compute temperature. */

      dust_temperature = new Real[size];

      if (this->ComputeDustTemperatureField(temperature, dust_temperature) == FAIL) {
        ENZO_FAIL("Error in grid->ComputeDustTemperatureField.");
      }

      if (CopyOnlyActive == TRUE) {
        this->write_dataset(GridRank, OutDims, "Dust_Temperature", group_id, file_type_id,
                            (void *)dust_temperature, TRUE, temp);
      } else {
        this->write_dataset(GridRank, FullOutDims, "Dust_Temperature", group_id, file_type_id,
                            (void *)dust_temperature, FALSE);
      }

      /* Copy active part of field into grid */

      // If outputing dust temperature, keep temperature field for the calculation.
      if (!OutputTemperature) {
        delete[] temperature;
      }
      delete[] dust_temperature;

    }  // end: if (OutputDustTemperature)

    if (OutputCoolingTime != FALSE) {
      /* Allocate field and compute cooling time. */

      cooling_time = new Real[size];

      Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1,
           TimeUnits = 1;

      GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

      if (this->ComputeCoolingTime(cooling_time) == FAIL) {
        ENZO_FAIL("Error in grid->ComputeCoolingTime.");
      }

      // Make all cooling time values positive and convert to seconds.
      for (i = 0; i < size; i++) {
        cooling_time[i] = fabs(cooling_time[i]) * TimeUnits;
      }

      if (CopyOnlyActive == TRUE) {
        this->write_dataset(GridRank, OutDims, "Cooling_Time", group_id, file_type_id,
                            (void *)cooling_time, TRUE, temp);
      } else {
        this->write_dataset(GridRank, FullOutDims, "Cooling_Time", group_id, file_type_id,
                            (void *)cooling_time, FALSE);
      }

      delete[] cooling_time;

    }  // if (OutputCoolingTime)

    /* Make sure that there is a copy of dark matter field to save
       (and at the right resolution). */

    if (OutputSmoothedDarkMatter == FALSE) {
      if (SelfGravity && NumberOfParticles > 0) {
        this->InitializeGravitatingMassFieldParticles(RefineBy);
        this->ClearGravitatingMassFieldParticles();
        this->DepositParticlePositions(this, Time, GRAVITATING_MASS_FIELD_PARTICLES);
      }

      /* If present, write out the GravitatingMassFieldParticles. */

      if (GravitatingMassFieldParticles != NULL) {
        this->RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
        /* Set dimensions. */

        int StartIndex[] = {0, 0, 0}, EndIndex[] = {0, 0, 0};

        /* Copy active part of field into grid */

        hsize_t *dm_dims = FullOutDims;
        if (CopyOnlyActive == TRUE) {
          dm_dims = OutDims;
          for (dim = 0; dim < GridRank; dim++) {
            StartIndex[dim] =
                enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                           GravitatingMassFieldParticlesCellSize);
            EndIndex[dim] =
                enzo::nint((GridRightEdge[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                           GravitatingMassFieldParticlesCellSize) -
                1;
          }
        } else {
          dm_dims = FullOutDims;
          FLOAT CellRightEdge;
          for (dim = 0; dim < GridRank; dim++) {
            StartIndex[dim] =
                enzo::nint((CellLeftEdge[dim][0] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                           GravitatingMassFieldParticlesCellSize);
            /* This assumes uniform cell width */
            CellRightEdge = CellLeftEdge[dim][0] + CellWidth[0][0] * GridDimension[dim];
            EndIndex[dim] =
                enzo::nint((CellRightEdge - GravitatingMassFieldParticlesLeftEdge[dim]) /
                           GravitatingMassFieldParticlesCellSize) -
                1;
          }
        }

        enzo::io::CopyGravMassParticlesSubbox(GravitatingMassFieldParticles,
                                              GravitatingMassFieldParticlesDimension, StartIndex,
                                              EndIndex, ActiveDim, temp);

        /* It took me a while to understand this, but it looks to me like what's
       going on is that the flattened temp array just has empty space at the end,
       but gets conceptually viewed as a 3D array of the right space.  -mjt */

        this->write_dataset(GridRank, dm_dims, "Dark_Matter_Density", group_id, file_type_id,
                            (void *)temp, FALSE);

      }  // end of (if GravitatingMassFieldParticles != NULL)

    }  // ENDIF !OutputSmoothedDarkMatter

    delete[] temp;

    /* Write BoundaryFluxes info (why? it's just recreated when the grid
                                  is read in) */

  }  // end: if (NumberOfBaryonFields > 0)

  /* ------------------------------------------------------------------- */
  /* Step 3: Save smoothed dark-matter grid fields when OutputSmoothedDarkMatter > 0. */

  if (OutputSmoothedDarkMatter > 0) {
    for (dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
    }

    int NumberOfDMFields = 0;
    switch (OutputSmoothedDarkMatter) {
      case 1:
        NumberOfDMFields = 1;
        break;  // density
      case 2:
        NumberOfDMFields = 5;
        break;  // + rms velocity + 3-velocity
      default:
        NumberOfDMFields = 0;
        break;
    }  // ENDSWITCH

    for (field = 0; field < NumberOfDMFields; field++) {
      // Only the active part was calculated, so no copying in the routine
      if (debug1)
        enzo::print(stdout, "DM field = {}\n", field);
      this->write_dataset(GridRank, OutDims, SmoothedDMLabel[field], group_id, file_type_id,
                          (void *)InterpolatedField[field], FALSE);

      delete[] InterpolatedField[field];
      InterpolatedField[field] = NULL;

    }  // ENDFOR field

  }  // ENDIF OutputSmoothedDarkMatter

  /* ------------------------------------------------------------------- */
  /* Step 4: Sort and write standard particle arrays (ParticleIOFormat == 0). */

  hid_t ParticleGroupID = h5_error;

  if (NumberOfParticles > 0 && ParticleIOFormat == 0) {
    if (MyProcessorNumber == ProcessorNumber) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    }
    /* Sort particles according to their identifier. */

    if (OutputParticleTypeGrouping)
      this->SortParticlesByType();
    else
      this->SortParticlesByNumber();

    this->SortActiveParticlesByNumber();

    /* Create a temporary buffer (64 bit). */

    temp = new Real[NumberOfParticles];

    /* "128-bit" particle positions are stored as what HDF5 calls
       'native long double.' */

    TempIntArray[0] = NumberOfParticles;

    enzo::ScratchScope part_pos_scratch;
    for (dim = 0; dim < GridRank; dim++) {
      const bool wrap_dim = (CheckpointRestart == FALSE) && IsDomainPeriodicAxis(dim);
      const Coord *pos_out = enzo::io::PreparePeriodicParticlePositionsForOutput(
          ParticlePosition[dim], NumberOfParticles, wrap_dim, DomainLeftEdge[dim],
          DomainRightEdge[dim], part_pos_scratch);
      this->write_dataset(1, TempIntArray, ParticlePositionLabel[dim], group_id,
                          enzo::hdf5_mem_type<Coord>(), (void *)pos_out, FALSE);
    }

    /* Copy particle velocities to temp and write them. */

    for (dim = 0; dim < GridRank; dim++) {
      this->write_dataset(1, TempIntArray, ParticleVelocityLabel[dim], group_id,
                          enzo::hdf5_mem_type<Real>(), (void *)ParticleVelocity[dim], FALSE);
    }

    /* Copy mass to temp and write it. */

    this->write_dataset(1, TempIntArray, "particle_mass", group_id, enzo::hdf5_mem_type<Real>(),
                        (void *)ParticleMass, FALSE);

    this->write_dataset(1, TempIntArray, "particle_index", group_id, enzo::hdf5_mem_type<PINT>(),
                        (void *)ParticleNumber, FALSE);

    /* Copy type to temp and write it. */

    if (ParticleTypeInFile == TRUE) {
      /* We leave this here instead of below so that we can output the
         dataspaces.  Ideally this would be handled with a callback function
         passed in.  */

      if (ParticleType == NULL) {
        ENZO_FAIL("Particle Type is NULL!");
      }

      file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
      if (file_dsp_id == h5_error) {
        ENZO_FAIL("Can't create particle_type dataspace");
      }

      dset_id = H5Dcreate(group_id, "particle_type", enzo::hdf5_file_type<int>(), file_dsp_id,
                          H5P_DEFAULT);
      if (dset_id == h5_error) {
        ENZO_FAIL("Can't create particle_type dataset");
      }

      h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                           (void *)ParticleType);
      if (h5_status == h5_error) {
        ENZO_FAIL("Can't write particle_type");
      }

      if (OutputParticleTypeGrouping)
        this->CreateParticleTypeGrouping(dset_id, file_dsp_id, group_id, file_id);

      h5_status = H5Sclose(file_dsp_id);
      if (h5_status == h5_error) {
        ENZO_FAIL("Problem closing particle_type dataspace");
      }

      h5_status = H5Dclose(dset_id);
      if (h5_status == h5_error) {
        ENZO_FAIL("Problem closing particle_type dataset");
      }
    }

    /* Copy particle attributes to temp and write them. */

    for (j = 0; j < NumberOfParticleAttributes; j++) {
      this->write_dataset(1, TempIntArray, ParticleAttributeLabel[j], group_id,
                          enzo::hdf5_mem_type<Real>(), (void *)ParticleAttribute[j], FALSE);
    }

    /* clean up */

    delete[] temp;

  }  // end: if (NumberOfParticles > 0)

  /* ------------------------------------------------------------------- */
  /* Step 5: Write enabled active particle types via per-type helper callbacks. */

  if (NumberOfActiveParticles > 0) {
    /* Iterate over the enabled active particle types */

    ParticleGroupID = H5Gcreate(group_id, "Active Particles", 0);
    for (i = 0; i < EnabledActiveParticlesCount; i++) {
      /* Instantitate an active particle helper of this type
           This class contains the function that allows us to write to disk */

      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];

      /* Write them to disk */

      ActiveParticleTypeToEvaluate->WriteParticles(
          this->ActiveParticles, i, NumberOfActiveParticles,
          ActiveParticleTypeToEvaluate->particle_name, ParticleGroupID);
    }

    h5_status = H5Gclose(ParticleGroupID);
  }  // end: if (NumberOfActiveParticles > 0)

  // Step 6: Write Monte Carlo tracer particles when IOFormat == 0.
  if (MCTracerParams.Enabled && MCTracerParams.IOFormat == 0) {
    if (enzo::mctp::RankMCTracerStore::instance().write_grid_hdf5(
            this, static_cast<std::int64_t>(group_id)) == FAIL) {
      ENZO_FAIL("Error writing Monte Carlo tracer particles in grid::Group_WriteGrid.\n");
    }
  }

  /* Step 7: Write fluxes on full checkpoints and close the HDF5 grid group. */

  if (WriteEverything == TRUE)
    this->WriteAllFluxes(group_id);
  h5_status = H5Gclose(group_id);

  /* 4) Save Gravity info. */

  /* Clean up. */

  delete[] name;
  delete[] procfilename;
  delete[] groupfilename;
  return SUCCESS;
}

// Create and write HDF5 dataset `name` with extents `dims` (length `ndims`) in `group`.
// When `active_only == TRUE`, packs the sub-volume `[grid_start_index, grid_end_index]`
// from `data` (native Real, strides `data_dims`) into caller-supplied `temp` of extent
// `grid_active_dim` before writing; otherwise writes `data` directly (host-only).
int grid::write_dataset(int ndims, hsize_t *dims, const char *name, hid_t group, hid_t data_type,
                        void *data, int active_only, Real *temp, int *grid_start_index,
                        int *grid_end_index, int *grid_active_dim, int *data_dims) {
  hid_t file_dsp_id;
  hid_t dset_id;
  hid_t h5_status;
  herr_t h5_error = -1;
  int i, j, k, dim, ActiveDim[MAX_DIMENSION];

  // Populate optional arguments.
  if (grid_start_index == NULL) {
    grid_start_index = GridStartIndex;
  }
  if (grid_end_index == NULL) {
    grid_end_index = GridEndIndex;
  }
  if (data_dims == NULL) {
    data_dims = GridDimension;
  }
  if (grid_active_dim == NULL) {
    for (dim = 0; dim < 3; dim++)
      ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
  } else {
    for (dim = 0; dim < 3; dim++)
      ActiveDim[dim] = grid_active_dim[dim];
  }

  if (active_only == TRUE) {
    if (data_type != enzo::hdf5_mem_type<Real>())
      ENZO_FAIL("Can't cast to float!");
    Real *data_float = (Real *)data;
    for (k = grid_start_index[2]; k <= grid_end_index[2]; k++)
      for (j = grid_start_index[1]; j <= grid_end_index[1]; j++)
        for (i = grid_start_index[0]; i <= grid_end_index[0]; i++)
          temp[(i - grid_start_index[0]) + (j - grid_start_index[1]) * ActiveDim[0] +
               (k - grid_start_index[2]) * ActiveDim[0] * ActiveDim[1]] =
              data_float[i + j * data_dims[0] + k * data_dims[0] * data_dims[1]];
  } else {
    temp = (Real *)data; /* Should be fine, since we re-cast back to VOID */
  }

  file_dsp_id = H5Screate_simple((std::int32_t)ndims, dims, NULL);
  if (file_dsp_id == h5_error)
    ENZO_VFAIL("Error creating dataspace for {}", name)

  dset_id = H5Dcreate(group, name, data_type, file_dsp_id, H5P_DEFAULT);
  if (dset_id == h5_error)
    ENZO_VFAIL("Error creating dataset {}", name)

  h5_status = H5Dwrite(dset_id, data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error writing dataset {}", name)

  h5_status = H5Sclose(file_dsp_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing dataspace {}", name)

  h5_status = H5Dclose(dset_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing dataset {}", name)

  return SUCCESS;
}

// Create HDF5 group "Fluxes" under `grid_node`, record attribute NumberOfSubgrids, and
// serialize all SubgridFluxStorage[] entries plus optional BoundaryFluxes via
// WriteFluxGroup(). Precondition: owning rank with host-accessible flux arrays.
int grid::WriteAllFluxes(hid_t grid_node) {
  /* We have to set up the group pointer here */

  int i;

  hid_t h5_error = -1;
  hid_t subgrid_group = h5_error;

  hid_t fluxes_node = H5Gcreate(grid_node, "Fluxes", 0);
  if (fluxes_node == h5_error) {
    ENZO_FAIL("Can't create group Fluxes");
  }

  char name[255];

  int nsub_to_write = (this->SubgridFluxStorage != NULL) ? this->NumberOfSubgrids : 0;
  writeScalarAttribute(grid_node, enzo::hdf5_mem_type<int>(), "NumberOfSubgrids", &nsub_to_write);

  for (i = 0; i < nsub_to_write; i++) {
    /* Make our group here */

    enzo::format_to_buf(name, 254, "Subgrid{:08d}", i);

    subgrid_group = H5Gcreate(fluxes_node, name, 0);
    if (subgrid_group == h5_error)
      ENZO_VFAIL("IO Problem creating {}", name)

    this->WriteFluxGroup(subgrid_group, this->SubgridFluxStorage[i]);

    H5Gclose(subgrid_group);
  }

  if (this->BoundaryFluxes != NULL) {
    subgrid_group = H5Gcreate(fluxes_node, "BoundaryFluxes", 0);
    if (subgrid_group == h5_error)
      ENZO_FAIL("IO Problem creating BoundaryFluxes")
    this->WriteFluxGroup(subgrid_group, this->BoundaryFluxes);
    H5Gclose(subgrid_group);
  }
  H5Gclose(fluxes_node);

  return SUCCESS;
}

// Serialize `fluxgroup` into HDF5 group `top_group` across all `GridRank` axes, writing
// Left/Right baryon flux datasets and 3-element int64 StartIndex/EndIndex attributes.
// Ensures flux arrays are host-resident via RequireFluxesOnHost(kReadOnly).
int grid::WriteFluxGroup(hid_t top_group, fluxes *fluxgroup) {
  RequireFluxesOnHost(fluxgroup, enzo::target::AccessMode::kReadOnly);
  hid_t h5_error = -1;
  hid_t axis_group = h5_error;
  hid_t left_group, right_group;
  int j, field, dim;
  hsize_t size;

  char name[255];

  for (dim = 0; dim < GridRank; dim++) {
    /* compute size (in floats) of flux storage */

    enzo::format_to_buf(name, 254, "Axis{}", dim);
    axis_group = H5Gcreate(top_group, name, 0);
    if (axis_group == h5_error)
      ENZO_VFAIL("Can't create {}", name)

    size = 1;

    left_group = H5Gcreate(axis_group, "Left", 0);
    if (left_group == h5_error) {
      ENZO_FAIL("IO Problem with Left");
    }

    right_group = H5Gcreate(axis_group, "Right", 0);
    if (right_group == h5_error) {
      ENZO_FAIL("IO Problem with Right");
    }

    for (j = 0; j < GridRank; j++)
      size *= fluxgroup->LeftFluxEndGlobalIndex[dim][j] -
              fluxgroup->LeftFluxStartGlobalIndex[dim][j] + 1;

    for (field = 0; field < NumberOfBaryonFields; field++) {
      /* Every single baryon field should exist, if this is called after the
         hydro solver but before deallocation. */
      /* Now we just write it out, and we know the name and all that. */

      this->write_dataset(1, &size, DataLabel[field], left_group, enzo::hdf5_mem_type<Real>(),
                          (void *)fluxgroup->LeftFluxes[field][dim], FALSE);

      this->write_dataset(1, &size, DataLabel[field], right_group, enzo::hdf5_mem_type<Real>(),
                          (void *)fluxgroup->RightFluxes[field][dim], FALSE);
    }

    /* The dims are always three long, even if zeros... */
    hsize_t dims = 3;

    writeArrayAttribute(left_group, enzo::hdf5_mem_type<std::int64_t>(), dims, "StartIndex",
                        fluxgroup->LeftFluxStartGlobalIndex[dim]);
    writeArrayAttribute(left_group, enzo::hdf5_mem_type<std::int64_t>(), dims, "EndIndex",
                        fluxgroup->LeftFluxEndGlobalIndex[dim]);

    H5Gclose(left_group);

    writeArrayAttribute(right_group, enzo::hdf5_mem_type<std::int64_t>(), dims, "StartIndex",
                        fluxgroup->RightFluxStartGlobalIndex[dim]);
    writeArrayAttribute(right_group, enzo::hdf5_mem_type<std::int64_t>(), dims, "EndIndex",
                        fluxgroup->RightFluxEndGlobalIndex[dim]);

    H5Gclose(right_group);

    H5Gclose(axis_group);
  }

  return SUCCESS;
}
