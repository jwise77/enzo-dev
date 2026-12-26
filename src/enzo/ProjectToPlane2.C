/***********************************************************************
/
/  PROJECTS A SECTION OF THE GRID TO A PLANE
/
/  written by: Greg Bryan
/  date:       February, 1996
/  modified1:  John Wise (June, 2008)
/              - changed fields and output to HDF5
/
/  PURPOSE:
/
************************************************************************/
#include "preincludes.h"

// This function projects a specified region of the grid to a plane,
//   along one of the orthogonal directions.

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <hdf5.h>
#include "ErrorExceptions.h"
#include "h5utilities.h"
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
#include "CosmologyParameters.h"
#include "CommunicationUtilities.h"
#include "EnzoTableBroadcast.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif

/* function prototypes */

int ReadMetalCoolingRatios(char *filename);
void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
int DepositParticleMassField(HierarchyEntry *Grid, FLOAT Time = -1.0);
int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int CopyOverlappingParticleMassFields(grid *CurrentGrid, TopGridData *MetaData,
                                      LevelHierarchyEntry *LevelArray[], int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
#ifdef TRANSFER
int RadiativeTransferInitialize(char *ParameterFile, HierarchyEntry &TopGrid, TopGridData &MetaData,
                                ExternalBoundary &Exterior, ImplicitProblemABC *&ImplicitSolver,
                                LevelHierarchyEntry *LevelArray[]);
#endif

#define NUMBER_OF_PROJECTED_FIELDS 28

// MPI-parallel driver projecting a 3D sub-volume across AMR levels 0..ProjectLevel (plus
// deeper star-particle-only passes) onto 28 base 2D fields (plus 11 fine-structure metal lines
// when metal_cool_ratios.dat exists) and writing HDF5 output on ROOT_PROCESSOR.
//
// Physics & outputs: Optionally initializes radiative transfer (TRANSFER), loads metal-line
// cooling ratios via rank-0 broadcast, evaluates comoving redshift and CGS units via GetUnits,
// and writes /Parameters attributes (redshift, boxsize in Mpc/h, proper field of view in Mpc).
// Switch flags select RhoWeighted (divides by ProjectedField[0]) and LuminosityField
// (normalizes map to unit sum and stores total luminosity * LengthUnits^2 in HDF5 attribute).
// Note Rho2Weighted is never set TRUE in the switch, so density_squared stays unused.
//
// Algorithm steps:
//   Step 1: Optionally initialize RT and resolve index/coordinate projection bounds.
//   Step 2: Load optional metal-line table, get units/redshift, and allocate 2D planes.
//   Step 3: Sync ghost zones and project levels 0..ProjectLevel plus deeper star particles.
//   Step 4: Sum all planes across MPI ranks and write HDF5 /Parameters and datasets on root.
//
// MPI & invariants: Matches parent grid times to child times before refined-level boundary
// interpolation and overlapping-zone exchanges; reduces all NumberOfProjectedFields planes via
// CommunicationSumValues (no max-reduced level field exists in this variant).
int ProjectToPlane2(char *ParameterFile, HierarchyEntry &TopGrid, TopGridData &MetaData,
                    LevelHierarchyEntry *LevelArray[], int ProjectStartTemp[], int ProjectEndTemp[],
                    FLOAT ProjectStartCoordinate[], FLOAT ProjectEndCoordinate[], int ProjectLevel,
                    int ProjectionDimension, const char *ProjectionFileName, int ProjectionSmooth,
#ifdef TRANSFER
                    ImplicitProblemABC *ImplicitSolver,
#endif
                    ExternalBoundary *Exterior) {

  /* Declarations */

  int i, j, dim, field, level, size = 1;
  int NumberOfProjectedFields = NUMBER_OF_PROJECTED_FIELDS;
  int ProjectDim[MAX_DIMENSION];
  Real **ProjectedField, TempCellWidth;
  double total_lum;
  FLOAT ProjectLeft[MAX_DIMENSION], ProjectRight[MAX_DIMENSION];

  /* Read radiative transfer parameters */

#ifdef TRANSFER
  RadiativeTransferInitialize(ParameterFile, TopGrid, MetaData, *Exterior, ImplicitSolver,
                              LevelArray);
#endif

  /* Step 1: Copy ProjectStart and ProjectEnd into 64-bit ints for deep projections. */

  std::int64_t ProjectStart[MAX_DIMENSION], ProjectEnd[MAX_DIMENSION], TotalRefineBy = 1;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ProjectStart[dim] = ProjectStartTemp[dim];
    ProjectEnd[dim] = ProjectEndTemp[dim];
  }

  /* If undefined, set parameters. */

  if (ProjectLevel == INT_UNDEFINED)
    ProjectLevel = 0;

  for (level = 0; level < ProjectLevel; level++)
    TotalRefineBy *= RefineBy;

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    /* If the start/end coordinate have been set, use them to set the
       indexes. */

    TempCellWidth = (DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                    Real(MetaData.TopGridDims[dim] * TotalRefineBy);

    if (ProjectStartCoordinate[dim] != FLOAT_UNDEFINED)
      ProjectStart[dim] = enzo::nint<std::int64_t>(
          (ProjectStartCoordinate[dim] - DomainLeftEdge[dim]) / TempCellWidth);

    if (ProjectEndCoordinate[dim] != FLOAT_UNDEFINED)
      ProjectEnd[dim] = enzo::nint<std::int64_t>((ProjectEndCoordinate[dim] - DomainLeftEdge[dim]) /
                                                 TempCellWidth) -
                        1;

    /* If start/end indexes haven't been set, then set some default
       values. */

    if (ProjectStart[dim] == INT_UNDEFINED)
      ProjectStart[dim] = 0;
    if (ProjectEnd[dim] == INT_UNDEFINED)
      ProjectEnd[dim] = MetaData.TopGridDims[dim] * TotalRefineBy - 1;

    /* Compute the dimension and the size. */

    ProjectDim[dim] = ProjectEnd[dim] - ProjectStart[dim] + 1;

    if (dim != ProjectionDimension)
      size *= ProjectDim[dim];

    /* Find the position (this is the same as ProjectStart/EndCoordinate
       if they are set). */

    ProjectLeft[dim] = DomainLeftEdge[dim] + (DomainRightEdge[dim] - DomainLeftEdge[dim]) *
                                                 FLOAT(ProjectStart[dim]) /
                                                 FLOAT(MetaData.TopGridDims[dim] * TotalRefineBy);

    ProjectRight[dim] = DomainLeftEdge[dim] + (DomainRightEdge[dim] - DomainLeftEdge[dim]) *
                                                  FLOAT(ProjectEnd[dim] + 1) /
                                                  FLOAT(MetaData.TopGridDims[dim] * TotalRefineBy);
  }

  if (debug)
    enzo::print("ProjectToPlane: Left = {} {} {}   Right = {} {} {}\n",
                enzo::full_prec(ProjectLeft[0]), enzo::full_prec(ProjectLeft[1]),
                enzo::full_prec(ProjectLeft[2]), enzo::full_prec(ProjectRight[0]),
                enzo::full_prec(ProjectRight[1]), enzo::full_prec(ProjectRight[2]));

  /* Error check. */

  if (ProjectionDimension < 0 || ProjectionDimension > MetaData.TopGridRank) {
    ENZO_VFAIL("Invalid ProjectionDimension ({}).\n", ProjectionDimension)
  }

  /* Step 2: Check for optional metal cooling ratio table (adds 11 fine-structure lines). */

  const int NumberOfMetalLines = 11;
  int MetalLinesUseLookupTable = FALSE;
  char MetalLinesFilename[MAX_LINE_LENGTH] = "metal_cool_ratios.dat";
  if (enzo::file_exists_rank0_bcast(MetalLinesFilename)) {
    NumberOfProjectedFields += NumberOfMetalLines;
    MetalLinesUseLookupTable = TRUE;
    ReadMetalCoolingRatios(MetalLinesFilename);
  }

  /* Get units */

  Real TemperatureUnits, DensityUnits, LengthUnits, VelocityUnits, TimeUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
           MetaData.Time);

  /* Allocate plane. */

  ProjectedField = new Real *[NumberOfProjectedFields];

  for (field = 0; field < NumberOfProjectedFields; field++) {
    ProjectedField[field] = new Real[size];

    for (i = 0; i < size; i++)
      ProjectedField[field][i] = 0;
  }

  /* Determine redshift */

  FLOAT a = 1, dadt, CurrentRedshift = 0.0;
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(LevelArray[0]->GridData->ReturnTime(), &a, &dadt);
    CurrentRedshift = (1.0 + InitialRedshift) / a - 1.0;
  }

  /* --------------------------------------------------------------- */
  /* Step 3: Loop over AMR levels down to ProjectLevel and accumulate projections. */

  for (level = 0; level <= ProjectLevel; level++) {
    if (LevelArray[level] == NULL) {
      continue;
    }

    LevelHierarchyEntry *Temp = LevelArray[level];
    if (level > 0) {
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridHierarchyEntry->ParentGrid->GridData->SetTime(Temp->GridData->ReturnTime());
      }

      // Post two-phase parent boundary interpolation using parent times matched above.
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridData->InterpolateBoundaryFromParent(
            Temp->GridHierarchyEntry->ParentGrid->GridData);
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridData->InterpolateBoundaryFromParent(
            Temp->GridHierarchyEntry->ParentGrid->GridData);
      }
      if (NumberOfProcessors > 1) {
        CommunicationReceiveHandler();
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

      // Post two-phase overlapping sibling ghost-zone copy for this refined level.
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, level);
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, level);
      }
      if (NumberOfProcessors > 1) {
        CommunicationReceiveHandler();
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
    } else {
      for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridData->SetExternalBoundaryValues(Exterior);
      }
    }

    Temp = LevelArray[level];
    while (Temp != NULL) {
      Temp->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);

      LevelHierarchyEntry *Temp2 = LevelArray[level + 1];
      if (level < ProjectLevel)
        while (Temp2 != NULL) {
          Temp->GridData->ZeroSolutionUnderSubgrid(Temp2->GridData, ZERO_UNDER_SUBGRID_FIELD);
          Temp2 = Temp2->NextGridThisLevel;
        }

      Temp->GridData->ProjectToPlane2(ProjectLeft, ProjectRight, ProjectDim, ProjectedField,
                                      ProjectionDimension, ProjectionSmooth,
                                      NumberOfProjectedFields, level, MetalLinesUseLookupTable,
                                      MetalLinesFilename);

      Temp = Temp->NextGridThisLevel;
    }  // end loop over grids
  }  // end loop over levels

  /* Loop over the rest of levels if doing star particle (to complete
     star particle density fields -- the -1 means only star particle stuff). */

  for (level = ProjectLevel + 1; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    LevelHierarchyEntry *Temp = LevelArray[level];
    while (Temp != NULL) {
      Temp->GridData->ProjectToPlane2(ProjectLeft, ProjectRight, ProjectDim, ProjectedField,
                                      ProjectionDimension, ProjectionSmooth,
                                      NumberOfProjectedFields, -1, MetalLinesUseLookupTable,
                                      MetalLinesFilename);
      Temp = Temp->NextGridThisLevel;
    }
  }

  /* Step 4: Sum all projected planes across MPI ranks (note: no max-reduced level field is
     present in this variant). */

  for (field = 0; field < NumberOfProjectedFields; field++)
    CommunicationSumValues(ProjectedField[field], size);

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    /* Write out the projected planes. */

    if (debug)
      enzo::print("Writing projected planes to {}.\n", ProjectionFileName);

    /* Set dimensions (reversed since this is c and we're using f77 order). */

    hsize_t OutDims[2];
    for (dim = 0, i = 0; dim < MetaData.TopGridRank; dim++)
      if (dim != ProjectionDimension)
        OutDims[1 - i++] = ProjectDim[dim];

    /* Open HDF5 file and create dataspace */

    hid_t file_id, dset_id, dspace_id, group_id;
    herr_t status;

    file_id = H5Fcreate(ProjectionFileName, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    group_id = H5Gcreate(file_id, "/Parameters", 0);
    dspace_id = H5Screate_simple(2, OutDims, NULL);

    /* Write HDF5 attributes for simulation parameters */

    int h5_floattype =
        (sizeof(Real) == 4) ? enzo::hdf5_mem_type<float>() : enzo::hdf5_mem_type<double>();
    int h5_inttype = (sizeof(int) == 4) ? enzo::hdf5_mem_type<std::int32_t>()
                                        : enzo::hdf5_mem_type<std::int64_t>();

    int err = 0;
    Real FieldOfView = (ProjectRight[0] - ProjectLeft[0]) * ComovingBoxSize /
                       (1.0 + CurrentRedshift) / HubbleConstantNow;
    Real floatZ = (Real)CurrentRedshift;
    err |= writeScalarAttribute(group_id, h5_floattype, "redshift", &floatZ);
    err |= writeScalarAttribute(group_id, h5_floattype, "boxsize (Mpc/h)", &ComovingBoxSize);
    err |=
        writeScalarAttribute(group_id, h5_floattype, "physical field of view (Mpc)", &FieldOfView);
    H5Gclose(group_id);

    /* Write projected planes to HDF file. */

    Real *density_squared = new Real[size];
    int RhoWeighted, Rho2Weighted, LuminosityField, SubmmField;
    const char *FieldName, *Units;

    for (i = 0; i < size; i++)
      density_squared[i] = ProjectedField[2][i];

    for (i = 0; i < NumberOfProjectedFields; i++) {
      RhoWeighted = FALSE;
      Rho2Weighted = FALSE;
      LuminosityField = FALSE;
      SubmmField = FALSE;

      /* Set dataset name and units */

      switch (i) {
        // Base gas, temperature, density-squared, metallicity, and dark-matter projections.
        case 0:
          FieldName = "projected_gas_density";
          Units = "";
          break;
        case 1:
          RhoWeighted = TRUE;
          FieldName = "projected_rho2_weighted_temperature";
          Units = "K";
          break;
        case 2:
          RhoWeighted = TRUE;
          FieldName = "projected_gas_density_squared";
          Units = "";
          break;
        case 3:
          RhoWeighted = TRUE;
          FieldName = "projected_metallicity";
          Units = "relative to solar";
          break;
        case 4:
          FieldName = "projected_DM_density";
          Units = "";
          break;
        // Ionization/molecular fractions and 21-cm spin/brightness temperature projections.
        case 5:
          RhoWeighted = TRUE;
          FieldName = "projected_electron_fraction";
          Units = "";
          break;
        case 6:
          RhoWeighted = TRUE;
          FieldName = "projected_H2_fraction";
          Units = "";
          break;
        case 7:
          RhoWeighted = TRUE;
          FieldName = "projected_spin_temperature";
          Units = "K";
          break;
        case 8:
          RhoWeighted = TRUE;
          FieldName = "projected_diff_brightness_temp";
          Units = "mK";
          break;
        // H/He collisional excitation and ionization cooling luminosity maps (erg/s/cm^2).
        case 9:
          FieldName = "coll_exc_HI";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 10:
          FieldName = "coll_exc_HeI";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 11:
          FieldName = "coll_exc_HeII";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 12:
          FieldName = "coll_ion_HI";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 13:
          FieldName = "coll_ion_HeI";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 14:
          FieldName = "coll_ion_HeII";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 15:
          FieldName = "coll_ion_HeIS";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        // H/He recombination and dielectronic recombination cooling luminosities.
        case 16:
          FieldName = "recomb_HII";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 17:
          FieldName = "recomb_HeII1";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 18:
          FieldName = "dielec_recomb_HeII";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 19:
          FieldName = "recomb_HeIII";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 20:
          FieldName = "compton_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 21:
          FieldName = "compton_xray";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        // Compton, bremsstrahlung, molecular, CIE, metal, and Balmer cooling luminosities.
        case 22:
          FieldName = "bremsstrahlung";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 23:
          FieldName = "H2_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 24:
          FieldName = "CIE_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 25:
          FieldName = "HD_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        case 26:
          FieldName = "Z_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 27:
          FieldName = "Balmer_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          break;
        // Optional fine-structure C and C+ submillimeter cooling lines (table-driven).
        case 28:
          FieldName = "C+_157.7um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 29:
          FieldName = "Si+_34.8um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 30:
          FieldName = "C_609.2um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 31:
          FieldName = "C_229.9um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 32:
          FieldName = "C_369.0um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        // Optional fine-structure O and Si submillimeter cooling lines (table-driven).
        case 33:
          FieldName = "O_63.1um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 34:
          FieldName = "O_44.2um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 35:
          FieldName = "O_145.6um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 36:
          FieldName = "Si_129.6um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 37:
          FieldName = "Si_44.8um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
        case 38:
          FieldName = "Si_68.4um_cooling_rad";
          Units = "erg/s/cm^2";
          LuminosityField = TRUE;
          SubmmField = TRUE;
          break;
      }  // ENDSWITCH i

      // Normalize by density squared when Rho2Weighted is set (never TRUE in switch above,
      // leaving density_squared unused in the current field table).
      if (Rho2Weighted)
        for (j = 0; j < size; j++)
          ProjectedField[i][j] /= density_squared[j];

      // Normalize RhoWeighted fields (1, 2, 3, 5, 6, 7, 8) by gas column density field 0.
      if (RhoWeighted)
        for (j = 0; j < size; j++)
          ProjectedField[i][j] /= ProjectedField[0][j];

      /* If a luminosity field, calculate total luminosity and scale
	 the field to the total. */

      total_lum = 0;
      if (LuminosityField) {
        for (j = 0; j < size; j++)
          total_lum += ProjectedField[i][j];
        for (j = 0; j < size; j++)
          ProjectedField[i][j] /= total_lum;
        total_lum *= double(LengthUnits) * double(LengthUnits);
      }  // ENDIF luminosity

      /* Create dataset and write data. */

      dset_id = H5Dcreate(file_id, FieldName, h5_floattype, dspace_id, H5P_DEFAULT);
      if ((status = H5Dwrite(dset_id, h5_floattype, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                             ProjectedField[i])) < 0)
        enzo::print(stderr, "Error in writing dataset for {}.\n", FieldName);
      err |= writeStringAttribute(dset_id, "units", Units);
      err |= writeScalarAttribute(dset_id, h5_inttype, "Luminosity", &LuminosityField);
      err |= writeScalarAttribute(dset_id, h5_inttype, "Submm", &SubmmField);
      err |= writeScalarAttribute(dset_id, H5T_NATIVE_DOUBLE, "Total Luminosity", &total_lum);

      if (err)
        ENZO_VFAIL("Error writing attributes for {}!\n", FieldName)

      if ((status = H5Dclose(dset_id)) < 0)
        ENZO_VFAIL("Error in closing dataset for {}!\n", FieldName)

    }  // ENDFOR fields

    if (H5Fclose(file_id) < 0) {
      ENZO_VFAIL("Error closing HDF file {}.\n", ProjectionFileName)
    }

    //    delete [] float_temp;
    delete[] density_squared;

  }  // end: if (MyProcessNumber == ROOT_PROCESSOR)

  for (field = 0; field < NumberOfProjectedFields; field++)
    delete[] ProjectedField[field];
  delete[] ProjectedField;

  return SUCCESS;
}
