#ifdef USE_LIBYT
/***********************************************************************
/
/  INITIALIZE LIBYT INTERFACE
/
/  written by: Matthew Turk
/  date:       April, 2023
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "libyt.h"

// We do this before any Enzo includes

#include <stdlib.h>
#include <stdio.h>

extern char libyt_script_name[512];
extern void *param_yt;
extern void *param_libyt;

/* Allocate global libyt parameter structs, configure inline script options,
   and initialize the embedded Python interpreter via yt_initialize (called on
   all MPI ranks; returns 0). */
int InitializeLibytByItself(int argc, char *argv[]) {
  param_libyt = (void *)malloc(sizeof(yt_param_libyt));
  param_yt = (void *)malloc(sizeof(yt_param_yt));
  yt_param_libyt *params = (yt_param_libyt *)param_libyt;
  params->verbose = YT_VERBOSE_INFO;
  params->script = libyt_script_name;  // inline.py will be loaded
  params->counter = 0;                 // Fig basename will start from count 0
  params->check_data = false;          // do not check hierarchy
  yt_initialize(argc, argv, params);
  enzo::print(stderr, "Finished calling initialize!\n");
  return 0;
}

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "TopGridData.h"

int ExposeDataHierarchy(TopGridData *MetaData, HierarchyEntry *Grid, int &GridID, FLOAT WriteTime,
                        int reset, int ParentID, int level);
void ExposeGridHierarchy(int NumberOfGrids);

int InitializeLibytInterface(int argc, char *argv[]) {
  InitializeLibytByItself(argc, argv);

  return 0;
}

int FinalizeLibytInterface() {
  yt_finalize();
  if (debug)
    enzo::print(stdout, "Completed Python interpreter finalization.\n");
  free(param_libyt);
  return SUCCESS;
}

/* Compute CGS unit conversions and cosmological redshift at CurrentTime, then
   export simulation metadata, cosmology parameters, and grid dimensions to
   libyt user parameters in code units (CurrentTime, OldTime, dtFixed in code
   time; executed on all MPI ranks). */
void ExportParameterFileToLibyt(TopGridData *MetaData, FLOAT CurrentTime, FLOAT OldTime,
                                Real dtFixed) {
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, CurrentTime);

  if (ComovingCoordinates) {
    FLOAT a, dadt, FinalRedshift, CurrentRedshift;
    CosmologyComputeExpansionFactor(MetaData->StopTime, &a, &dadt);

    FinalRedshift = (1 + InitialRedshift) / a - 1;

    /* Compute the current redshift (for information only). */

    CosmologyComputeExpansionFactor(CurrentTime, &a, &dadt);
    CurrentRedshift = (1 + InitialRedshift) / a - 1;

    enzo::set_libyt_user_param("CosmologyCurrentRedshift", 1, &CurrentRedshift);
    enzo::set_libyt_user_param("CosmologyComovingBoxSize", 1, &ComovingBoxSize);
    enzo::set_libyt_user_param("CosmologyOmegaMatterNow", 1, &OmegaMatterNow);
    enzo::set_libyt_user_param("CosmologyOmegaLambdaNow", 1, &OmegaLambdaNow);
    enzo::set_libyt_user_param("CosmologyHubbleConstantNow", 1, &HubbleConstantNow);
    enzo::set_libyt_user_param("CosmologyInitialRedshift", 1, &InitialRedshift);
  }

  enzo::set_libyt_user_param("DensityUnits", 1, &DensityUnits);
  enzo::set_libyt_user_param("LengthUnits", 1, &LengthUnits);
  enzo::set_libyt_user_param("TemperatureUnits", 1, &TemperatureUnits);
  enzo::set_libyt_user_param("TimeUnits", 1, &TimeUnits);
  enzo::set_libyt_user_param("HydroMethod", 1, &HydroMethod);
  enzo::set_libyt_user_param("DualEnergyFormalism", 1, &DualEnergyFormalism);
  enzo::set_libyt_user_param("InitialTime", 1, &CurrentTime);
  enzo::set_libyt_user_param("StopTime", 1, &MetaData->StopTime);
  enzo::set_libyt_user_param("OldTime", 1, &OldTime);
  enzo::set_libyt_user_param("dtFixed", 1, &dtFixed);
  enzo::set_libyt_user_param("ComovingCoordinates", 1, &ComovingCoordinates);

  /* Some of the things we do in InitializePythonInterface we do in the finder functions here:
   *
   *  - HydroMethod
   *  - RefineBy
   *  - DomainLeftEdge
   *  - DomainRightEdge
   *
   * Additionally, we do not need to specify the various conversion factors on
   * a field-by-field basis, as we provide them and supply the fields in code
   * units.
   */

  enzo::set_libyt_user_param("TopGridRank", 1, &MetaData->TopGridRank);
  enzo::set_libyt_user_param("NumberOfLibytCalls", 1, &NumberOfLibytCalls);
  enzo::set_libyt_user_param("NumberOfLibytSubcycleCalls", 1, &NumberOfLibytSubcycleCalls);
  enzo::set_libyt_user_param("NumberOfLibytTopGridCalls", 1, &NumberOfLibytTopGridCalls);
  enzo::set_libyt_user_param("CurrentMaximumDensity", 1, &CurrentMaximumDensity);
  enzo::set_libyt_user_param("AngularVelocity", 1, &AngularVelocity);
  enzo::set_libyt_user_param("VelocityGradient", 1, &VelocityGradient);
  enzo::set_libyt_user_param("dtDataDump", 1, &MetaData->dtDataDump);
  enzo::set_libyt_user_param("TimeLastDataDump", 1, &MetaData->TimeLastDataDump);
  enzo::set_libyt_user_param("WroteData", 1, &MetaData->WroteData);

  enzo::set_libyt_user_param("TopGridDimensions", MAX_DIMENSION, MetaData->TopGridDims);
  enzo::set_libyt_user_param("LeftFaceBoundaryCondition", MAX_DIMENSION,
                             MetaData->LeftFaceBoundaryCondition);

  return;
}

#endif
