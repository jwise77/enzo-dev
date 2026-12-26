/***********************************************************************
/
/  INITIALIZE MHD WAVE 1D TEST
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1: J. S. Oishi
/
/
************************************************************************/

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
#include "EnzoPhysConstants.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/* Parse 1D MHD linear-wave perturbation parameters (DensityPert, Velocity*Pert,
   EtotPert, B*Pert) and RefineAtStart from fptr, convert physical inputs to
   code units using PressureUnits and Gaussian MagneticUnits = sqrt(4*pi*P)
   when UsePhysicalUnit is set, initialize TopGrid (and optional AMR levels),
   register the HydroRK MHD schema, and log parameters on ROOT_PROCESSOR. */
int MHD1DTestWavesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* set default parameters */

  int RefineAtStart = FALSE;
  Real DensityPert = 1.0e-6, VelocityXPert = 0, VelocityYPert = 0, VelocityZPert = 0,
       EtotPert = 1.0, BxPert = 0.0, ByPert = 0.0, BzPert = 0.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */
    ret += enzo::read_param(line, "RefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "VelocityXPert", VelocityXPert);
    ret += enzo::read_param(line, "VelocityYPert", VelocityYPert);
    ret += enzo::read_param(line, "VelocityZPert", VelocityZPert);
    ret += enzo::read_param(line, "EtotPert", EtotPert);
    ret += enzo::read_param(line, "DensityPert", DensityPert);
    ret += enzo::read_param(line, "BxPert", BxPert);
    ret += enzo::read_param(line, "ByPert", ByPert);
    ret += enzo::read_param(line, "BzPert", BzPert);
    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "CollapseTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }
  double PressureUnits = DensityUnits * pow(VelocityUnits, 2);
  double MagneticUnits = sqrt(4.0 * M_PI * PressureUnits);

  enzo::print(
      "DensityUnits={:g},VelocityUnits={:g},LengthUnits={:g},TimeUnits={:g} ({:g} "
      "yr),PressureUnits={:g}\n",
      DensityUnits, VelocityUnits, LengthUnits, TimeUnits, TimeUnits / enzo::phys::yr_s,
      PressureUnits);

  if (UsePhysicalUnit) {
    DensityPert /= DensityUnits;
    VelocityXPert /= VelocityUnits;
    VelocityYPert /= VelocityUnits;
    VelocityZPert /= VelocityUnits;
    EtotPert /= PressureUnits;
    BxPert /= MagneticUnits;
    ByPert /= MagneticUnits;
    BzPert /= MagneticUnits;
  }

  /* set up grid */

  if (TopGrid.GridData->MHD1DTestWavesInitializeGrid(DensityPert, VelocityXPert, VelocityYPert,
                                                     VelocityZPert, EtotPert, BxPert, ByPert,
                                                     BzPert) == FAIL) {
    enzo::print(stderr, "Error in MHD1DTestInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int /*child_level*/) {
          if (g->MHD1DTestWavesInitializeGrid(DensityPert, VelocityXPert, VelocityYPert,
                                              VelocityZPert, EtotPert, BxPert, ByPert,
                                              BzPert) == FAIL) {
            enzo::print(stderr, "Error in MHD1DTestInitializeGrid.\n");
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
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "RefineAtStart      = {}\n", RefineAtStart);
    enzo::print(Outfptr, "DensityPert       = {:f}\n", DensityPert);
    enzo::print(Outfptr, "VelocityXPert = {:f}\n", VelocityXPert);
    enzo::print(Outfptr, "VelocityYPert = {:f}\n", VelocityYPert);
    enzo::print(Outfptr, "VelocityZPert = {:f}\n", VelocityZPert);
    enzo::print(Outfptr, "BxPert = {:f}\n", BxPert);
    enzo::print(Outfptr, "ByPert = {:f}\n", ByPert);
    enzo::print(Outfptr, "BzPert = {:f}\n", BzPert);
    enzo::print(Outfptr, "EtotPert = {:f}\n", EtotPert);
  }
  //return FAIL;
  return SUCCESS;
}
