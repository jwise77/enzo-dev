/***********************************************************************
/
/  INITIALIZE TURBULENT CLOUD
/
/  written by: Peng Wang
/  date:       September, 2007
/  modified1:
/
/
************************************************************************/
#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

#include <stdio.h>
#include <map>
#include <string>
#include <math.h>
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
#include "EnzoPhysConstants.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);

Eint TurbulenceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                          Eint SetBaryonFields) {
  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  Eint RefineAtStart = TRUE;
  Eint PutSink = FALSE;
  Eint SetTurbulence = TRUE;
  Eint RandomSeed = 52761;
  Real CloudDensity = 1.0, CloudSoundSpeed = 1.0, CloudMachNumber = 1.0, CloudAngularVelocity = 0.0,
       InitialBField = 0.0;
  FLOAT CloudRadius = 0.05;
  Eint CloudType = 1;

  /* read input from parameter file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "PutSink", PutSink);
    enzo::read_param(line, "Density", CloudDensity);
    enzo::read_param(line, "SoundVelocity", CloudSoundSpeed);
    enzo::read_param(line, "MachNumber", CloudMachNumber);
    enzo::read_param(line, "AngularVelocity", CloudAngularVelocity);
    enzo::read_param(line, "CloudRadius", CloudRadius);
    enzo::read_param(line, "SetTurbulence", SetTurbulence);
    enzo::read_param(line, "RandomSeed", RandomSeed);
    enzo::read_param(line, "InitialBfield", InitialBField);
    enzo::read_param(line, "CloudType", CloudType);
  }

  /* Convert to code units */

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0, PressureUnits = 1.0, MagneticUnits = 1.0;
  if (UsePhysicalUnit)
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
             MetaData.Time);
  PressureUnits = DensityUnits * pow(VelocityUnits, 2);
  MagneticUnits = sqrt(PressureUnits * 4.0 * M_PI);

  CloudDensity /= DensityUnits;
  CloudSoundSpeed /= VelocityUnits;
  InitialBField /= MagneticUnits;
  CloudAngularVelocity *= TimeUnits;

  enzo::print("Magnetic Units={:g}\n", MagneticUnits);
  enzo::print("B field={:g}\n", InitialBField);
  enzo::print("Plasma beta={:g}\n", CloudDensity * CloudSoundSpeed * CloudSoundSpeed /
                                        (InitialBField * InitialBField / 2.0));
  enzo::print(
      "DensityUnits={:g},VelocityUnits={:g},LengthUnits={:g},TimeUnits={:g} ({:g} "
      "yr),PressureUnits={:g}\n",
      DensityUnits, VelocityUnits, LengthUnits, TimeUnits, TimeUnits / enzo::phys::yr_s,
      PressureUnits);
  enzo::print(
      "CloudDensity={:g}, CloudSoundSpeed={:g}, CloudRadius={}, CloudAngularVelocity={:g}\n",
      CloudDensity, CloudSoundSpeed, enzo::full_prec(CloudRadius), CloudAngularVelocity);

  /* Begin grid initialization */

  HierarchyEntry *CurrentGrid;  // all level 0 grids on this processor first
  CurrentGrid = &TopGrid;
  while (CurrentGrid != NULL) {
    if (CurrentGrid->GridData->TurbulenceInitializeGrid(
            CloudDensity, CloudSoundSpeed, CloudRadius, CloudMachNumber, CloudAngularVelocity,
            InitialBField, SetTurbulence, CloudType, RandomSeed, PutSink, 0,
            SetBaryonFields) == FAIL) {
      enzo::print(stderr, "Error in TurbulenceInitializeGrid.\n");
      return FAIL;
    }
    CurrentGrid = CurrentGrid->NextGridThisLevel;
  }

  if (SetBaryonFields) {
    // Compute Velocity Normalization
    double v_rms = 0;
    double Volume = 0;
    Real fac = 1;

    if (SetTurbulence) {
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
      v_rms = sqrt(v_rms / Volume);  // actuall v_rms
      fac = CloudSoundSpeed * CloudMachNumber / v_rms;

      CurrentGrid = &TopGrid;
      while (CurrentGrid != NULL) {
        if (CurrentGrid->GridData->NormalizeVelocities(fac) == FAIL) {
          enzo::print(stderr, "Error in grid::NormalizeVelocities.\n");
          return FAIL;
        }
        CurrentGrid = CurrentGrid->NextGridThisLevel;
      }
    }

    /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

    enzo::init::SetDefaultMinMassForRefinement(MetaData);

    /*
  if (UsePhysicalUnit){
    MinimumMassForRefinement[0] /= DensityUnits * pow(LengthUnits,3);  //#####
  }
  */

    /* If requested, refine the grid to the desired level. */

    if (RefineAtStart) {
      if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, Eint child_level) {
            if (g->TurbulenceInitializeGrid(CloudDensity, CloudSoundSpeed, CloudRadius, fac,
                                            CloudAngularVelocity, InitialBField, SetTurbulence,
                                            CloudType, RandomSeed, PutSink, child_level,
                                            SetBaryonFields) == FAIL) {
              enzo::print(stderr, "Error in TurbulenceInitializeGrid.\n");
              return FAIL;
            }
            return SUCCESS;
          }) == FAIL) {
        return FAIL;
      }
    }  // end: if (RefineAtStart)

    /* set up field names and units */

    enzo::init::HydroRKSchemaOptions schema_opts;
    schema_opts.include_mhd = true;
    schema_opts.mhd_when_use_mhd = true;
    schema_opts.include_phip = true;
    schema_opts.include_species = true;
    schema_opts.include_rt = true;
    schema_opts.include_driving = true;
    schema_opts.include_grav_potential = true;
    schema_opts.include_accel_fields = true;
    enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts));

    /* If streaming movie output, write header file. */

    //   FILE *header;
    //   char *headerName = (char*) "movieHeader.dat";
    //   int sizeOfFLOAT = sizeof(FLOAT);
    //   int sizeOfRecord = (7+MAX_MOVIE_FIELDS)*sizeof(int) + sizeof(float) +
    //     6*sizeof(FLOAT);
    //   char *movieVersion = (char*) "1.3";
    //   int nMovieFields = 0;
    //   while (MovieDataField[nMovieFields] != INT_UNDEFINED &&
    //          nMovieFields < MAX_MOVIE_FIELDS) nMovieFields++;

    //   if (MovieSkipTimestep != INT_UNDEFINED) {
    //     if ((header = fopen(headerName, "w")) == NULL) {
    //       fprintf(stderr, "Error in opening movie header.\n");
    //       return FAIL;
    //     }
    //     fprintf(header, "MovieVersion = %s\n", movieVersion);
    //     fprintf(header, "RootReso = %" ISYM"\n", MetaData.TopGridDims[0]);
    //     fprintf(header, "FLOATSize = %" ISYM"\n", sizeOfFLOAT);
    //     fprintf(header, "RecordSize = %" ISYM"\n", sizeOfRecord);
    //     fprintf(header, "NumFields = %" ISYM"\n", nMovieFields);
    //     fprintf(header, "NumCPUs = %" ISYM"\n", NumberOfProcessors);
    //     fprintf(header, "FileStem = %s\n", NewMovieName);
    //     fclose(header);
    //   } /* END: write movie header file */
    //   /* Open Amira Data file, if requested */

    //   if (MovieSkipTimestep != INT_UNDEFINED) {
    //     char *AmiraFileName = new char[80];
    //     char *TextureFileName = new char[80];
    //     int *RefineByArray = new int[3];
    //     bool error = FALSE;
    //     //    hid_t DataType = H5T_NATIVE_FLOAT;
    //     char fileID[4], pid[6];
    //     float root_dx = 1.0 / MetaData.TopGridDims[0];

    //     //    staggering stag = CELL_CENTERED;
    //     //    fieldtype field_type = SCALAR;
    //     for (dim = 0; dim < MAX_DIMENSION; dim++) RefineByArray[dim] = RefineBy;

    //     sprintf(pid, "_P%3.3d", MyProcessorNumber);
    //     sprintf(fileID, "%3.3d", NewMovieDumpNumber);

    //     strcpy(AmiraFileName, "AmiraData");
    //     strcat(AmiraFileName, fileID);
    //     strcat(AmiraFileName, pid);
    //     strcat(AmiraFileName, ".hdf5");

    //     strcpy(TextureFileName, "TextureData");
    //     strcat(TextureFileName, fileID);
    //     strcat(TextureFileName, pid);
    //     strcat(TextureFileName, ".hdf5");

    //     int field, nBaryonFields;
    //     int nFields = 0;
    //     while (MovieDataField[nFields] != INT_UNDEFINED)
    //       nFields++;
    //     nBaryonFields = TopGrid.GridData->ReturnNumberOfBaryonFields();

    //     char **FieldNames = new char*[nFields];
    //     for (field = 0; field < nFields; field++) {
    //       FieldNames[field] = new char[64];

    //       if (MovieDataField[field] != TEMPERATURE_FIELD)
    //         strcpy(FieldNames[field], DataLabel[MovieDataField[field]]);
    //       else
    //         strcpy(FieldNames[field], "Temperature");
    //     }
    //     if (Movie3DVolumes > 0)
    //       MetaData.AmiraGrid.AMRHDF5Create(AmiraFileName, RefineByArray,
    //                                        DataType, stag, field_type,
    //                                        MetaData.CycleNumber, MetaData.Time,
    //                                        0, root_dx, 1,
    //                                        (MyProcessorNumber == ROOT_PROCESSOR),
    //                                        nFields, (NewMovieParticleOn > 0),
    //                                        NumberOfParticleAttributes, FieldNames,
    //                                        error);

    //     if (Movie2DTextures > 0)
    //       MetaData.Textures.AMRHDF5Create(TextureFileName, RefineByArray,
    //                                       DataType, stag, field_type,
    //                                       MetaData.CycleNumber, MetaData.Time,
    //                                       0, root_dx, 1,
    //                                       (MyProcessorNumber == ROOT_PROCESSOR),
    //                                       nFields, (NewMovieParticleOn > 0),
    //                                       NumberOfParticleAttributes, FieldNames,
    //                                       error);

    //     if (error) {
    //       fprintf(stderr, "Error in AMRHDF5Writer.\n");
    //       return FAIL;
    //     }

    //     delete [] AmiraFileName;
    //     delete [] TextureFileName;
    //     delete [] RefineByArray;
    //     for (field = 0; field < nFields; field++)
    //       delete [] FieldNames[field];

    //   } /* ENDIF Movie */

  }  // endif SetBaryonFields

  return SUCCESS;
}
