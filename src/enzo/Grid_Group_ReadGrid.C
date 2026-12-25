/***********************************************************************
/
/  GRID CLASS (READ GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2002
/  modified2:  Alexei Kritsuk, Jan 2004   a trick for RandomForcing //AK
/  modified3:  Robert Harkness, Jan 2007 for HDF5 memory buffering
/  modified4:  Robert Harkness, April 2008
/  modified5:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

//  Input a grid from file pointer fpt

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoChemicalRegistry.h"
#include "RepartitionRootGrids.h"
#include "particles/RankParticleStore.h"
void my_exit(int status);

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

// HDF5 function prototypes

// function prototypes

int ReadListOfFloats(FILE *fptr, int N, FLOAT floats[]);
int ReadListOfInts(FILE *fptr, int N, int nums[]);

#ifndef NEW_GRID_IO
int grid::Group_ReadGrid(FILE *fptr, int GridID, hid_t file_id, char DataFilename[], int ReadText,
                         int ReadData, bool ReadParticlesOnly) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt | enzo::target::kParticles,
                        enzo::target::AccessMode::kReadWrite);
  }
  int i, j, k, field, size, active_size;
  char name[MAX_LINE_LENGTH], dummy[MAX_LINE_LENGTH];
  char logname[MAX_LINE_LENGTH];
  char procfilename[MAX_LINE_LENGTH];

  char id[MAX_GROUP_TAG_SIZE];
  char pid[MAX_TASK_TAG_SIZE];
  char gpid[MAX_TASK_TAG_SIZE];

  int ActiveDim[MAX_DIMENSION];

  FILE *log_fptr;

  hid_t group_id, dset_id;
  hid_t float_type_id, FLOAT_type_id;
  hid_t file_type_id, FILE_type_id;
  hid_t file_dsp_id;
  hid_t num_type;

  hsize_t OutDims[MAX_DIMENSION];
  hsize_t TempIntArray[MAX_DIMENSION];

  herr_t h5_status;
  herr_t h5_error = -1;

  int num_size;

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

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

#ifdef IO_64
#define io_type double
#else
#define io_type float
#endif

  if (ReadText && HierarchyFileInputFormat == 1) {
    /* Read general grid class data */

    /* make sure quantities defined at least for 3d */

    for (int dim = GridRank; dim < 3; dim++) {
      GridDimension[dim] = 1;
      GridStartIndex[dim] = 0;
      GridEndIndex[dim] = 0;
    }
    if (enzo::fscan_param_line(fptr, "GridRank", GridRank) != 1) {
      ENZO_FAIL("Error reading GridRank.");
    }

    if (fscanf(fptr, "GridDimension = ") != 0) {
      ENZO_FAIL("Error reading GridDimension(0).");
    }

    if (ReadListOfInts(fptr, GridRank, GridDimension) == FAIL) {
      ENZO_FAIL("Error reading GridDimension(1).");
    }

    fscanf(fptr, "GridStartIndex = ");

    if (ReadListOfInts(fptr, GridRank, GridStartIndex) == FAIL) {
      ENZO_FAIL("Error reading GridStartIndex.");
    }

    fscanf(fptr, "GridEndIndex = ");

    if (ReadListOfInts(fptr, GridRank, GridEndIndex) == FAIL) {
      ENZO_FAIL("Error reading GridEndIndex.");
    }

    fscanf(fptr, "GridLeftEdge = ");

    if (ReadListOfFloats(fptr, GridRank, GridLeftEdge) == FAIL) {
      ENZO_FAIL("Error reading GridLeftEdge.");
    }

    fscanf(fptr, "GridRightEdge = ");

    if (ReadListOfFloats(fptr, GridRank, GridRightEdge) == FAIL) {
      ENZO_FAIL("Error reading GridRightEdge.");
    }

    if (enzo::fscan_param_line(fptr, "Time", Time) != 1) {
      ENZO_FAIL("Error reading Time.");
    }

    if (enzo::fscan_param_line(fptr, "SubgridsAreStatic", SubgridsAreStatic) != 1) {
      ENZO_FAIL("Error reading SubgridsAreStatic.");
    }

    /* Read baryon field quantities. */

    if (enzo::fscan_param_line(fptr, "NumberOfBaryonFields", NumberOfBaryonFields) != 1) {
      ENZO_FAIL("Error reading NumberOfBaryonFields.");
    }
    if (NumberOfBaryonFields > 0) {
      if (NumberOfBaryonFields >= MAX_NUMBER_OF_BARYON_FIELDS) {
        enzo::chem::ValidateBaryonFieldCapacity(NumberOfBaryonFields, nullptr, 0,
                                                "grid::Group_ReadGrid");
      }

      fscanf(fptr, "FieldType = ");

      if (ReadListOfInts(fptr, NumberOfBaryonFields, FieldType) == FAIL) {
        ENZO_FAIL("Error reading FieldType.");
      }

      fgetpos(fptr, &BaryonFileNamePosition);  //AK

      if (enzo::fscan_param_str(fptr, "BaryonFileName", procfilename, MAX_LINE_LENGTH) != 1) {
        ENZO_FAIL("Error reading BaryonFileName.");
      }

      enzo::fscan_param_line(fptr, "CourantSafetyNumber", CourantSafetyNumber);
      enzo::fscan_param_line(fptr, "PPMFlatteningParameter", PPMFlatteningParameter);
      enzo::fscan_param_line(fptr, "PPMDiffusionParameter", PPMDiffusionParameter);
      enzo::fscan_param_line(fptr, "PPMSteepeningParameter", PPMSteepeningParameter);
    }

    /* 3) Read particle info */

    if (enzo::fscan_param_line(fptr, "NumberOfParticles", NumberOfParticles) != 1) {
      ENZO_FAIL("error reading NumberOfParticles.");
    }

    if (NumberOfParticles > 0) {
      /* Read particle file name. */

      if (enzo::fscan_param_str(fptr, "ParticleFileName", procfilename, MAX_LINE_LENGTH) != 1) {
        ENZO_FAIL("Error reading ParticleFileName.");
      }
    }

    /* 4) Read gravity info */

    if (SelfGravity)
      if (enzo::fscan_param_line(fptr, "GravityBoundaryType", GravityBoundaryType) != 1) {
        ENZO_FAIL("Error reading GravityBoundaryType.");
      }

    // If HierarchyFile has different Ghostzones (which should be a parameter not a macro ...)
    // (useful in a restart with different hydro/mhd solvers)
    int ghosts = NumberOfGhostZones;
    if (GridStartIndex[0] != ghosts) {
      if (GridID < 2)
        enzo::print(stderr,
                    "Grid_Group_ReadGrid: Adjusting Ghostzones which in the hierarchy file did not "
                    "match the selected HydroMethod.\n");
      for (int dim = 0; dim < GridRank; dim++) {
        GridDimension[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1 + 2 * ghosts;
        GridStartIndex[dim] = ghosts;
        GridEndIndex[dim] = GridStartIndex[dim] + GridDimension[dim] - 1 - 2 * ghosts;
        if (GridID < 2)
          enzo::print(stderr, "dim: GridStart,GridEnd,GridDim:  {}: {} {} {}\n", dim,
                      GridStartIndex[dim], GridEndIndex[dim], GridDimension[dim]);
      }
    }

  }  // (if (ReadText) )

  // if HDF5 Hierarchy file, then copy DataFilename (read in
  // Grid::ReadHierarchyInformationHDF5.C) to procfilename
  if (HierarchyFileInputFormat % 2 == 0) {
    enzo::copy_str(procfilename, DataFilename);
  }
  if (!ReadData && procfilename[0] != '\0') {
    enzo::io::SetPendingRootGridFilename(procfilename);
  }

  int ii = sizeof(io_type);

  switch (ii) {
    case 4:
      float_type_id = enzo::hdf5_mem_type<float>();
      break;

    case 8:
      float_type_id = enzo::hdf5_mem_type<double>();
      break;

    default:
      float_type_id = enzo::hdf5_mem_type<float>();
  }

  int jj = sizeof(FLOAT);

  switch (jj) {
    case 4:
      FLOAT_type_id = enzo::hdf5_mem_type<float>();
      FILE_type_id = enzo::hdf5_file_type<float>();
      break;

    case 8:
      FLOAT_type_id = enzo::hdf5_mem_type<double>();
      FILE_type_id = enzo::hdf5_file_type<double>();
      break;

    case 16:
      FLOAT_type_id = enzo::hdf5_mem_type<long double>();
      FILE_type_id = H5Tcopy(H5T_STD_B8BE);
      H5Tset_size(FILE_type_id, 16);
      break;

    default:
      enzo::print("INCORRECT FLOAT DEFINITION\n");
  }

  enzo::format_to_buf(id, "{:08d}", GridID);

  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  enzo::format_to_buf(gpid, "{:04d}", ProcessorNumber);

  enzo::copy_str(name, "/Grid");
  enzo::append_str(name, id);

  if (NumberOfBaryonFields > 0 && ReadData && !ReadParticlesOnly &&
      (MyProcessorNumber == ProcessorNumber)) {
    enzo::copy_str(logname, procfilename);
    enzo::append_str(logname, ".in_log");
    if (io_log)
      log_fptr = fopen(logname, "a");

#ifndef SINGLE_HDF5_OPEN_ON_INPUT
    if (io_log)
      enzo::print(log_fptr, "H5Fopen with Name {}\n", procfilename);
    file_id = H5Fopen(procfilename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (io_log)
      enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
    if (file_id == h5_error) {
      ENZO_FAIL("Error in IO");
    }

#endif

    if (io_log)
      enzo::print(log_fptr, "H5Gopen with Name {}\n", name);

    group_id = H5Gopen(file_id, name);
    if (group_id == h5_error)
      ENZO_VFAIL("Error in IO ({})", name)

    /* fill in ActiveDim for dims up to 3d */

    for (int dim = 0; dim < 3; dim++)
      ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;

    /* check dimensions of HDF file against this grid
       (note: we don't bother to check the coordinate arrays)  */

    size = 1;
    active_size = 1;

    for (int dim = 0; dim < GridRank; dim++) {
      size *= GridDimension[dim];
      active_size *= ActiveDim[dim];
    }

    //  CAUTION - are the coordinates reversed?

    for (int dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
      if (io_log)
        enzo::print(log_fptr, "Outdims {}\n", (int)OutDims[GridRank - dim - 1]);
    }

    /* allocate temporary space */

    io_type *temp = new io_type[active_size];

    /* loop over fields, reading each one; pre-reserve capacity for pending
       restart RT/feedback fields so RadiativeTransferInitialize avoids
       reallocating and copying every grid's baryon slab. */
    const int extra_rt_fields =
        enzo::rt::ComputePendingRestartFields(FieldType, NumberOfBaryonFields);
    int cap_fields = NumberOfBaryonFields + extra_rt_fields;
    if (cap_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
      cap_fields = MAX_NUMBER_OF_BARYON_FIELDS;
    }
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true, cap_fields);

    for (field = 0; field < NumberOfBaryonFields; field++) {
      /* get data into temporary array */

      file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dopen with Name = {}\n", DataLabel[field]);

      dset_id = H5Dopen(group_id, DataLabel[field]);
      if (io_log)
        enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
      //      if( dset_id == h5_error ){my_exit(EXIT_FAILURE);}
      if (dset_id == h5_error) {
        enzo::print(stderr, "NumberOfBaryonFields = {}", field);
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Dread(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
      if (io_log)
        enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      /* copy active region into whole grid */

      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
            BaryonField[field][i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1]] =
                Real(temp[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                          (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]]);

    }  // end: loop over fields

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      if (MHDLabel[0] == NULL)
        MHDLabel[0] = "BxF";
      if (MHDLabel[1] == NULL)
        MHDLabel[1] = "ByF";
      if (MHDLabel[2] == NULL)
        MHDLabel[2] = "BzF";

      if (MHDUnits[0] == NULL)
        MHDUnits[0] = "None";
      if (MHDUnits[1] == NULL)
        MHDUnits[1] = "None";
      if (MHDUnits[2] == NULL)
        MHDUnits[2] = "None";

      if (MHDeLabel[0] == NULL)
        MHDeLabel[0] = "Ex";
      if (MHDeLabel[1] == NULL)
        MHDeLabel[1] = "Ey";
      if (MHDeLabel[2] == NULL)
        MHDeLabel[2] = "Ez";

      if (MHDeUnits[0] == NULL)
        MHDeUnits[0] = "None";
      if (MHDeUnits[1] == NULL)
        MHDeUnits[1] = "None";
      if (MHDeUnits[2] == NULL)
        MHDeUnits[2] = "None";
      //
      // Set up metadata for MHD.
      //

      for (field = 0; field < 3; field++) {
        MagneticSize[field] = 1;
        ElectricSize[field] = 1;

        for (int dim = 0; dim < 3; dim++) {
          MagneticDims[field][dim] = GridDimension[dim];
          ElectricDims[field][dim] = GridDimension[dim] + 1;

          MHDStartIndex[field][dim] = GridStartIndex[dim];
          MHDEndIndex[field][dim] = GridEndIndex[dim];

          MHDeStartIndex[field][dim] = GridStartIndex[dim];
          MHDeEndIndex[field][dim] = GridEndIndex[dim] + 1;

          MHDAdd[field][dim] = 0;
          if (field == dim) {
            MagneticDims[field][dim]++;
            ElectricDims[field][dim]--;
            MHDEndIndex[field][dim]++;
            MHDeEndIndex[field][dim]--;
            MHDAdd[field][dim] = 1;
          }

          MagneticSize[field] *= MagneticDims[field][dim];
          ElectricSize[field] *= ElectricDims[field][dim];
        }
      }

      //
      // Define some local variables for MHD.
      //
      if (MyProcessorNumber == ProcessorNumber) {
        int MHDActive[3];
        hsize_t MHDOutDims[3];
        // BiggieSize accommodates larger MHD grids: +1 in each dimension for face-centered quantities.
        int BiggieSize = (GridDimension[0] + 1) * (GridDimension[1] + 1) * (GridDimension[2] + 1);
        io_type *MHDtmp = new io_type[BiggieSize];

        //
        // Read Magnetic Field.
        //
        this->AllocateMHDSlab(true);
        for (field = 0; field < 3; field++) {
          for (int dim = 0; dim < 3; dim++)
            MHDActive[dim] = MHDEndIndex[field][dim] - MHDStartIndex[field][dim] + 1;

          for (int dim = 0; dim < GridRank; dim++)
            MHDOutDims[GridRank - dim - 1] = MHDActive[dim];

          file_dsp_id = H5Screate_simple((std::int32_t)GridRank, MHDOutDims, NULL);
          if (io_log)
            enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);

          if (io_log)
            enzo::print(log_fptr, "H5Dopen with Name = {}\n", MHDLabel[field]);

          dset_id = H5Dopen(group_id, MHDLabel[field]);
          if (io_log)
            enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
          if (dset_id == h5_error) {
            delete[] MHDtmp;
            ENZO_VFAIL("Grid_Group_ReadGrid: cannot open {}\n", MHDLabel[field]);
          }

          h5_status =
              H5Dread(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)MHDtmp);
          if (h5_status == h5_error) {
            H5Sclose(file_dsp_id);
            H5Dclose(dset_id);
            delete[] MHDtmp;
            ENZO_VFAIL("Grid_Group_ReadGrid: cannot read {}\n", MHDLabel[field]);
          }

          h5_status = H5Sclose(file_dsp_id);
          if (io_log)
            enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);

          h5_status = H5Dclose(dset_id);
          if (io_log)
            enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);

          if (MagneticField[field] == NULL)
            ENZO_FAIL("ReadGridHDF5: Not enough memory! Lost it on the MagneticField read.");
          for (i = 0; i < MagneticSize[field]; i++)
            MagneticField[field][i] = 0.0;
          for (k = MHDStartIndex[field][2]; k <= MHDEndIndex[field][2]; k++)
            for (j = MHDStartIndex[field][1]; j <= MHDEndIndex[field][1]; j++)
              for (i = MHDStartIndex[field][0]; i <= MHDEndIndex[field][0]; i++) {
                MagneticField[field][i + j * MagneticDims[field][0] +
                                     k * MagneticDims[field][0] * MagneticDims[field][1]] =
                    Real(MHDtmp[(i - MHDStartIndex[field][0]) +
                                (j - MHDStartIndex[field][1]) * MHDActive[0] +
                                (k - MHDStartIndex[field][2]) * MHDActive[0] * MHDActive[1]]);
              }

        }  //End Read Magnetic Field
        delete[] MHDtmp;

        if (this->CenterMagneticField() == FAIL)
          ENZO_FAIL("error with CenterMagneticField , second call");

      }  //processor
    }

    delete[] temp;

  }  // end:   if (NumberOfBaryonFields > 0 && ReadData &&
  //      (MyProcessorNumber == ProcessorNumber)) {

  if (NumberOfBaryonFields > 0 && ReadData) {
    /* Add missing Dedner/divergence-cleaning/potential fields on ALL ranks so
       NumberOfBaryonFields and FieldType stay synchronized across MPI. */
    if (HydroMethod == MHD_RK) {
      int PhiNum;
      if ((PhiNum = FindField(PhiField, FieldType, NumberOfBaryonFields)) < 0) {
        if (MyProcessorNumber == ProcessorNumber) {
          enzo::print(stderr, "Starting with Dedner MHD method with no Phi field. \n");
          enzo::print(stderr, "Adding it in Grid_Group_ReadGrid.C \n");
        }
        static char PhiName[] = "Phi";
        PhiNum = NumberOfBaryonFields;
        int PhiToAdd = PhiField;
        this->AddFields(&PhiToAdd, 1);
        DataLabel[PhiNum] = PhiName;
      }
      if (UsePoissonDivergenceCleaning) {
        int Phi_pNum;
        if ((Phi_pNum = FindField(Phi_pField, FieldType, NumberOfBaryonFields)) < 0) {
          if (MyProcessorNumber == ProcessorNumber) {
            enzo::print(stderr, "Want to use divergence cleaning with no Phi_p field. \n");
            enzo::print(stderr, "Adding it in Grid_Group_ReadGrid.C \n");
          }
          static char Phi_pName[] = "Phi_p";
          Phi_pNum = NumberOfBaryonFields;
          int Phi_pToAdd = Phi_pField;
          this->AddFields(&Phi_pToAdd, 1);
          DataLabel[Phi_pNum] = Phi_pName;
        }
      }
    }
    if (WritePotential || ComputePotential) {
      int GravNum = FindField(GravPotential, FieldType, NumberOfBaryonFields);
      if (GravNum < 0) {
        static char GPotName[] = "Grav_Potential";
        int GravToAdd = GravPotential;
        GravNum = NumberOfBaryonFields;
        this->AddFields(&GravToAdd, 1);
        if (DataLabel[GravNum] == NULL) {
          if (debug && MyProcessorNumber == ProcessorNumber)
            enzo::print(stdout, "Adding Grav_Potential field.\n");
          DataLabel[GravNum] = GPotName;
        }
      }
    }
  }

  /* Compute Flux quantities */

  this->PrepareGridDerivedQuantities();

  if (NumberOfParticles > 0 && ReadData && (MyProcessorNumber == ProcessorNumber)) {
    /* Open file if not already done (note: particle name must = grid name). */

    if (NumberOfBaryonFields == 0 || ReadParticlesOnly) {
      enzo::copy_str(logname, procfilename);
      enzo::append_str(logname, ".in_log");
      if (io_log)
        log_fptr = fopen(logname, "a");

#ifndef SINGLE_HDF5_OPEN_ON_INPUT

      if (io_log)
        enzo::print(log_fptr, "H5Fopen with Name {}\n", procfilename);
      file_id = H5Fopen(procfilename, H5F_ACC_RDONLY, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
      if (file_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

#endif

      if (io_log)
        enzo::print(log_fptr, "H5Gopen with Name {}\n", name);

      group_id = H5Gopen(file_id, name);
      if (group_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

    }  // end: if (NumberOfBaryonFields == 0)

    hid_t pmass_probe = h5_error;
    H5E_BEGIN_TRY {
      pmass_probe = H5Dopen(group_id, "particle_mass");
    }
    H5E_END_TRY
    if (pmass_probe == h5_error) {
      enzo::particles::RankParticleStore::instance().remember_grid_input_source(this, GridID,
                                                                                procfilename);
      if (group_id >= 0) {
        H5Gclose(group_id);
      }
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
      if (file_id >= 0) {
        H5Fclose(file_id);
      }
#endif
      if (sizeof(FLOAT) == 16) {
        H5Tclose(FILE_type_id);
      }
      if (MyProcessorNumber == ProcessorNumber && io_log && log_fptr != NULL) {
        fclose(log_fptr);
      }
      return SUCCESS;
    }
    H5Dclose(pmass_probe);

    /* Allocate room for particles. */

    this->AllocateNewParticles(NumberOfParticles);

    TempIntArray[0] = NumberOfParticles;

    /* Create a temporary buffer (32 bit or twice the size for 64). */

    io_type *temp = NULL;

    jj = sizeof(FLOAT);

    switch (jj) {
      case 4:
        temp = new io_type[NumberOfParticles];
        break;

      case 8:
        temp = new io_type[NumberOfParticles * 2];
        break;

      case 16:
        temp = new io_type[NumberOfParticles * 4];
        break;

      default:
        enzo::print("INCORRECT FLOAT DEFINITION\n");
    }

    if (temp == NULL)
      temp = new io_type[NumberOfParticles];

    /* Read ParticlePosition (use temporary buffer). */

    for (int dim = 0; dim < GridRank; dim++) {
      file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dopen with Name = {}\n", ParticlePositionLabel[dim]);

      dset_id = H5Dopen(group_id, ParticlePositionLabel[dim]);
      if (io_log)
        enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
      if (dset_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      num_type = H5Dget_type(dset_id);
      const H5T_class_t num_class = H5Tget_class(num_type);
      num_size = H5Tget_size(num_type);
      H5Tclose(num_type);

      const hid_t pos_mem_type =
          (sizeof(FLOAT) == 16 && num_class == H5T_BITFIELD && num_size == 16) ? FILE_type_id
                                                                               : FLOAT_type_id;
      h5_status = H5Dread(dset_id, pos_mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                          (void *)ParticlePosition[dim]);
      if (io_log)
        enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }
    }

    /* Read ParticleVelocity. */

    for (int dim = 0; dim < GridRank; dim++) {
      file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dopen with Name = {}\n", ParticleVelocityLabel[dim]);

      dset_id = H5Dopen(group_id, ParticleVelocityLabel[dim]);
      if (io_log)
        enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
      if (dset_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Dread(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
      if (io_log)
        enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      for (i = 0; i < NumberOfParticles; i++)
        ParticleVelocity[dim][i] = Real(temp[i]);
    }

    /* Read ParticleMass into temporary buffer and Copy to ParticleMass. */

    file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
    if (file_dsp_id == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    if (io_log)
      enzo::print(log_fptr, "H5Dopen with Name = particle_mass\n");

    dset_id = H5Dopen(group_id, "particle_mass");
    if (io_log)
      enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
    if (dset_id == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    h5_status = H5Dread(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
    if (io_log)
      enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    for (i = 0; i < NumberOfParticles; i++)
      ParticleMass[i] = Real(temp[i]);

    /* Read ParticleNumber into temporary buffer and Copy to ParticleNumber. */

    PINT *tempPINT = new PINT[NumberOfParticles];

    file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
    if (file_dsp_id == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    if (io_log)
      enzo::print(log_fptr, "H5Dopen  with Name = particle_index\n");

    dset_id = H5Dopen(group_id, "particle_index");
    if (io_log)
      enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
    if (dset_id == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    h5_status = H5Dread(dset_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                        (void *)tempPINT);
    if (io_log)
      enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

    for (i = 0; i < NumberOfParticles; i++)
      ParticleNumber[i] = tempPINT[i];

    // Read ParticleType if present

    H5E_BEGIN_TRY {
      dset_id = H5Dopen(group_id, "particle_type");
    }
    H5E_END_TRY

    if (ParticleTypeInFile == TRUE && dset_id != h5_error) {
      H5Dclose(dset_id);

      /* Read ParticleType into temporary buffer and Copy to ParticleType. */

      int *tempint = new int[NumberOfParticles];

      file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dopen  with Name = particle_type\n");

      dset_id = H5Dopen(group_id, "particle_type");
      if (io_log)
        enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
      if (dset_id == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Dread(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                          (void *)tempint);
      if (io_log)
        enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error in IO");
      }

      for (i = 0; i < NumberOfParticles; i++)
        ParticleType[i] = tempint[i];

      int abs_type;
      for (i = 0; i < NumberOfParticles; i++) {
        abs_type = enzo::abs(ParticleType[i]);
        if (abs_type < PARTICLE_TYPE_GAS || abs_type > NUM_PARTICLE_TYPES - 1) {
          ENZO_VFAIL("file: {}: particle {} has unknown type {}\n", name, i, ParticleType[i])
        }
      }

      delete[] tempint;

    } else {
      /* Otherwise create the type. */

      for (i = 0; i < NumberOfParticles; i++)
        ParticleType[i] = ReturnParticleType(i);
    }

    /* Read ParticleAttributes. */
    if (AddParticleAttributes) {
      for (j = 0; j < NumberOfParticleAttributes; j++) {
        if (ParticleAttribute[j] == NULL)
          ParticleAttribute[j] = new Real[NumberOfParticles];
        for (i = 0; i < NumberOfParticles; i++)
          ParticleAttribute[j][i] = 0;
      }
    } else {
      for (j = 0; j < NumberOfParticleAttributes; j++) {
        H5E_BEGIN_TRY {
          dset_id = H5Dopen(group_id, ParticleAttributeLabel[j]);
        }
        H5E_END_TRY;

        if (dset_id != h5_error) {
          H5Dclose(dset_id);

          file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
          if (io_log)
            enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
          if (file_dsp_id == h5_error) {
            ENZO_FAIL("Error in IO");
          }

          if (io_log)
            enzo::print(log_fptr, "H5Dopen with Name = {}\n", ParticleAttributeLabel[j]);

          dset_id = H5Dopen(group_id, ParticleAttributeLabel[j]);
          if (io_log)
            enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
          if (dset_id == h5_error) {
            ENZO_FAIL("Error in IO");
          }

          h5_status = H5Dread(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
          if (io_log)
            enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
          if (h5_status == h5_error) {
            ENZO_FAIL("Error in IO");
          }

          h5_status = H5Sclose(file_dsp_id);
          if (io_log)
            enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
          if (h5_status == h5_error) {
            ENZO_FAIL("Error in IO");
          }

          h5_status = H5Dclose(dset_id);
          if (io_log)
            enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
          if (h5_status == h5_error) {
            ENZO_FAIL("Error in IO");
          }

          for (i = 0; i < NumberOfParticles; i++)
            ParticleAttribute[j][i] = Real(temp[i]);

        }  // ENDIF dset_id != h5_error
        else {
          if (ParticleAttribute[j] == NULL)
            ParticleAttribute[j] = new Real[NumberOfParticles];
          for (i = 0; i < NumberOfParticles; i++)
            ParticleAttribute[j][i] = 0;

        }  // ENDELSE
      }
    }  // ENDELSE add particle attributes

    delete[] temp;
    delete[] tempPINT;

  }  // end: if (NumberOfParticles > 0) && ReadData && (MyProcessorNumber == ProcessorNumber)

  /* Close file. */

  if ((MyProcessorNumber == ProcessorNumber) &&
      (NumberOfParticles > 0 || (NumberOfBaryonFields > 0 && !ReadParticlesOnly)) && ReadData) {
    h5_status = H5Gclose(group_id);
    if (io_log)
      enzo::print(log_fptr, "H5Gclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

#ifndef SINGLE_HDF5_OPEN_ON_INPUT

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

#endif
  }

  if (sizeof(FLOAT) == 16) {
    H5Tclose(FILE_type_id);
  }

  if (MyProcessorNumber == ProcessorNumber) {
    if (io_log)
      fclose(log_fptr);
  }

  return SUCCESS;
}
#endif
