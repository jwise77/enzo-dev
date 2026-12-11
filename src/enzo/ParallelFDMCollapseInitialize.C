
/***********************************************************************
/
/  INITIALIZE A COLLAPSE TEST
/
/  written by: Greg Bryan
/  date:       May, 1998
/  modified1:
/
/  PURPOSE:
/    Set up a number of spherical objects
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//
#ifdef USE_MPI
#include "mpi.h"
#ifdef USE_MPE
#include "mpe.h"
#endif /* USE_MPE */
#endif /* USE_MPI */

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
#include "TopGridData.h"
#include "fortran.def"
#include "error.h"
#include "message.h"

/* function prototypes */
 
void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
Eint CommunicationAllSumIntegerValues(Eint *Values, Eint Number);

static char *FDMCollapseRePsiName          = NULL;
static char *FDMCollapseImPsiName          = NULL;
static char *FDMCollapseAbsBdName          = NULL;
static Eint   FDMCollapseSubgridsAreStatic    = TRUE;
static Eint   FDMCollapseNumberOfInitialGrids = 1;
static Eint   FDMUseParticles               = FALSE;
static Real FDMParticleMeanDensity        = FLOAT_UNDEFINED;
#define MAX_INITIAL_GRIDS 10

Eint ParallelFDMCollapseInitialize(FILE *fptr, FILE *Outfptr, 
			  HierarchyEntry &TopGrid, TopGridData &MetaData)
{
  const char *DensName = "Density";
  const char *TEName   = "TotalEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *RePsiName = "Re_Psi";
  const char *ImPsiName = "Im_Psi"; 
  const char *FDMDensName = "FDMDensity";
  const char *GravPotName = "GravPotential";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint i, dim, gridnum, ret;
  gridnum = 0;
 
  char *RealPsiName = NULL, *ImagPsiName = NULL, *AbsBdName = NULL;

  /* Set default parameters and names */
 
  Eint   FDMCollapseGridLevel[MAX_INITIAL_GRIDS];
  for (i = 0; i < MAX_INITIAL_GRIDS; i++)
    FDMCollapseGridLevel[i] = 1;
  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
  }

  FDMCollapseGridLevel[0] = 0;

  /* read parameters */
  /* Read input from file. */
 
  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
 
    ret = 0;
 
    /* Read parameters */
 
    if (enzo::read_param_str(line, "FDMCollapseRePsiName", dummy, MAX_LINE_LENGTH) == 1)
      FDMCollapseRePsiName = dummy;
    if (enzo::read_param_str(line, "FDMCollapseImPsiName", dummy, MAX_LINE_LENGTH) == 1)
      FDMCollapseImPsiName = dummy;
    if (enzo::read_param_str(line, "FDMCollapseAbsBdName", dummy, MAX_LINE_LENGTH) == 1)
      FDMCollapseAbsBdName = dummy;

    ret += enzo::read_param(line, "FDMUseParticles", FDMUseParticles);
    ret += enzo::read_param(line, "FDMParticleMeanDensity", FDMParticleMeanDensity);
    ret += enzo::read_param(line, "FDMCollapseAbsorbingBoundary", FDMCollapseAbsorbingBoundary);

        /* If the dummy char space was used, then make another. */
 
    if (dummy[0] != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      ret++;
    }
      
    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "FDMCollapse") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  } 

   /* -------------------------------------------------------------------- */
  /* Generate the root grid and set-up the hierarchy. */
 
  HierarchyEntry *GridsList;
  GridsList = &TopGrid;
 
  /* Initialize the root grid. */
 
  RealPsiName            = FDMCollapseRePsiName;
  ImagPsiName            = FDMCollapseImPsiName;
  AbsBdName              = FDMCollapseAbsBdName;

  Eint TotalRefinement = enzo::nint(enzo::pow(FLOAT(RefineBy), FDMCollapseGridLevel[gridnum]));

  if (GridsList->GridData->ParallelFDMCollapseInitializeGrid(
			   RealPsiName,
			   ImagPsiName,
			   AbsBdName,
         FDMUseParticles,
         FDMParticleMeanDensity,
         FDMCollapseSubgridsAreStatic,
			   TotalRefinement) == FAIL) {
      ENZO_FAIL("Error in grid->ParallelFDMCollapseInitializeGrid.\n");
  }

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = (char*) DensName;
  DataLabel[count++] = (char*) TEName;
  DataLabel[count++] = (char*) Vel1Name;
  DataLabel[count++] = (char*) Vel2Name;
  DataLabel[count++] = (char*) Vel3Name;

  DataLabel[count++] = (char*) RePsiName;
  DataLabel[count++] = (char*) ImPsiName;
  DataLabel[count++] = (char*) FDMDensName;
  
  if(WritePotential)
	DataLabel[count++] = (char*) GravPotName;

  for (i = 0; i < count; i++)
    DataUnits[i] = NULL;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (FDMCollapseRePsiName)
    enzo::print(Outfptr, "FDMCollapseRePsiName          = {}\n", FDMCollapseRePsiName);
    if (FDMCollapseImPsiName)
    enzo::print(Outfptr, "FDMCollapseImPsiName      = {}\n", FDMCollapseImPsiName);
    if (FDMCollapseAbsBdName)
    enzo::print(Outfptr, "FDMCollapseAbsBdName      = {}\n", FDMCollapseAbsBdName);
  }

    delete dummy;

  return SUCCESS;

}

Eint ParallelFDMCollapseReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData)
{
  Eint gridnum = 0;
  char *RealPsiName = NULL, *ImagPsiName = NULL, *AbsBdName = NULL;

  if (MyProcessorNumber == ROOT_PROCESSOR)
  enzo::print("FDMCollapse: ReInitializing grid {}\n", gridnum);

  if (FDMCollapseNumberOfInitialGrids > 1) {
    if (FDMCollapseRePsiName)
      {
        RealPsiName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(RealPsiName, MAX_LINE_LENGTH, "{}.{}", FDMCollapseRePsiName, gridnum);
      }
    if (FDMCollapseImPsiName)
      {
        ImagPsiName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(ImagPsiName, MAX_LINE_LENGTH, "{}.{}", FDMCollapseRePsiName, gridnum);
      }
    if (FDMCollapseAbsBdName)
      {
        AbsBdName = new char[MAX_LINE_LENGTH];
        enzo::format_to_buf(AbsBdName, MAX_LINE_LENGTH, "{}.{}", FDMCollapseAbsBdName, gridnum);
      }
  } else {
    RealPsiName            = FDMCollapseRePsiName;
    ImagPsiName            = FDMCollapseImPsiName;
    AbsBdName              = FDMCollapseAbsBdName;
  }

  /* Call grid initializer.  Use TotalRefinement = -1 to flag real read. */
 
  Eint TotalRefinement = -1;
  HierarchyEntry *Temp = TopGrid;
  while (Temp != NULL) {
 
    if (Temp->GridData->ParallelFDMCollapseInitializeGrid(
			   RealPsiName,
			   ImagPsiName,
			   AbsBdName,
         FDMUseParticles,
         FDMParticleMeanDensity,
         FDMCollapseSubgridsAreStatic,
			   TotalRefinement) == FAIL) {
      ENZO_FAIL("Error in grid->ParallelFDMCollapseInitializeGrid.\n");

    }
 
    Temp = Temp->NextGridThisLevel;
  }
 
  return SUCCESS;
}

