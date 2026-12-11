/***********************************************************************
/
/  INITIALIZE PHOTON TEST FROM A RESTART CALCULATION
/
/  written by: Elizabeth Harper-Clark
/  date:       March, 2010
/  modified1:
/
/  PURPOSE:  Based on SuperNovaeRestartInitialize files
/            This routine reads in a previously generated output file
/            (presumably from a cosmology calculation), and then puts 
/            in Sink particles of specified mass and position.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/
 
// This routine intializes a new simulation based on the parameter file.
//
 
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
#include "CosmologyParameters.h"
#include "fortran.def"
 
/* function prototypes */
 
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
Eint ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
		ExternalBoundary *Exterior, Real *Initialdt);
Eint Group_ReadAllData(char *filename, HierarchyEntry *TopGrid, TopGridData &tgd,
		      ExternalBoundary *Exterior, Real *Initialdt,
		      bool ReadParticlesOnly=false);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RadiativeTransferReadParameters(FILE *fptr);
Eint ReadPhotonSources(FILE *fptr, FLOAT CurrentTime);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits,
	     Real *TemperatureUnits, Real *TimeUnits,
	     Real *VelocityUnits, FLOAT Time);
 
 
 
Eint PhotonTestRestartInitialize(FILE *fptr, FILE *Outfptr,
			       HierarchyEntry &TopGrid, TopGridData &MetaData,
			       ExternalBoundary &Exterior)
{
  enzo::print("       PhotonTestRestart STARTED\n"); 
  /* declarations */
 
  char line[MAX_LINE_LENGTH];
  Eint dim,source, level, ret;
  Real dummyf;


  char *PhotonTestRestartName = NULL;


  // Set defaults

  for (source = 0; source < MAX_SOURCES; source++) {
    for (dim=0; dim < MAX_DIMENSION; dim++){
    }
  }



 
  /* Read input from file. */
  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;
 
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
 
    ret = 0;
 
    if (enzo::read_param_str(line, "PhotonTestRestartName", dummy, MAX_LINE_LENGTH) == 1)
      PhotonTestRestartName = dummy;
 
    /* If the dummy char space was used, then make another. */
 
    if (dummy[0] != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      ret++;
    }
 
    /* if the line is suspicious, issue a warning */
 
    if (ret == 0 && strstr(line, "=") && strstr(line, "PhotonTestRestart") &&
	line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
 
  }
 
  /* More error checking. */
 
  if (PhotonTestRestartName == NULL) {
    ENZO_FAIL("Missing restart file name.\n");
  }

  /* -------------------------------------------------------------------- */
  /* Read the restart file. */
 
  if (debug)
    enzo::print("reading restart parameter file {}\n", PhotonTestRestartName);
 
#ifdef USE_HDF5_GROUPS
  if (Group_ReadAllData(PhotonTestRestartName, &TopGrid, MetaData, &Exterior, &dummyf) == FAIL) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Error in Group_ReadAllData {}\n", PhotonTestRestartName);
      enzo::print(stderr, "Probably not in a packed-HDF5 format. Trying other read routines.\n");
    }
#endif
    // If not packed-HDF5, then try usual HDF5 or HDF4
    if (ReadAllData(PhotonTestRestartName, &TopGrid, MetaData, &Exterior, &dummyf)
	== FAIL) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
      ENZO_VFAIL("Error in ParameterFile {}.\n", PhotonTestRestartName)
    }
#ifdef USE_HDF5_GROUPS
  }
#endif

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stderr, "Successfully read restart file {}.\n", PhotonTestRestartName);

  /* -------------------------------------------------------------------- */
  /* check read of the restart file. */

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++){
  

  }
  
  RadiativeTransferReadParameters(fptr);
  rewind(fptr);
  if (ProblemType == 51)
    ReadPhotonSources(fptr, MetaData.Time);

  PhotonTime = MetaData.Time;
  MetaData.FLDTime = MetaData.Time;
  MetaData.dtFLD = 0.0;
 
  PhotonTime = InitialTimeInCodeUnits;

  enzo::print("    PhotonTestRestartName = {}   \n", PhotonTestRestartName); 

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    LevelArray[level] = NULL;
  AddLevel(LevelArray, &TopGrid, 0);    // recursively add levels
 
  /* Convert Mass, Radius and Energy into code units of density, radius
     and thermal energy (by assuming mass and energy is evenly distributed
     within radius). */
 
 
  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
    TemperatureUnits = 1;
 
  FLOAT Time = TopGrid.GridData->ReturnTime();
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits,
	       &TimeUnits, &VelocityUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
 


  /* Loop over all the grids and call the initializer to modify them
     if necessary. */
 
  LevelHierarchyEntry *Temp, *Temp2;
  Eint NumberOfCellsSet = 0;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
 
    Temp = LevelArray[level];
 
    while (Temp != NULL) {
 
      if (Temp->GridData->PhotonTestRestartInitialize(level,&NumberOfCellsSet) == FAIL) {
	ENZO_FAIL("Error in grid->PhotonTestRestartInitialize\n");
      }
      Temp = Temp->NextGridThisLevel;
    }
 
  }
  if (debug)
    enzo::print("PhotonTestRestart: NumberOfCellsSet = {}\n", NumberOfCellsSet);
 
  /* -------------------------------------------------------------------- */
  /* Loop over grid and project solution to parent to maintain consistency. */
 
  for (level = MaximumRefinementLevel; level > 0; level--) {
    Temp = LevelArray[level];
    while (Temp != NULL) {
      if (Temp->GridData->ProjectSolutionToParentGrid(
                *(Temp->GridHierarchyEntry->ParentGrid->GridData)) == FAIL) {
	ENZO_FAIL("Error in grid->ProjectSolutionToParentGrid.\n");
      }
      Temp2 = Temp->NextGridThisLevel;
      delete Temp;   // clean up as we go along
      Temp = Temp2;
    }
  }
 
  /* -------------------------------------------------------------------- */
  /* Write parameters to parameter output file */
 
 
  if (MyProcessorNumber == ROOT_PROCESSOR) {

    enzo::print(Outfptr, "PhotonTestRestartName         = {}\n", PhotonTestRestartName);
 
  }
 
  /* Clean up. */
 
  delete dummy;
 
  return SUCCESS;
}
