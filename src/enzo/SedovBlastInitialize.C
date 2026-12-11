/***********************************************************************
/
/  INITIALIZE SEDOV BLAST WAVE
/
/  written by: Greg Bryan
/  date:       February, 1995
/  modified1:  Alexei Kritsuk, January 2005. 
/  modified2:  Elizabeth Tasker, Oct 2010: 
/              added more options for energy input distribution
/
/  PURPOSE:
/
/   REFERENCE: Self-similar solution: L.I. Sedov (1946); 
/              see also: Sedov (1959), Similarity and Dimensional Methods
/              in Mechanics, pp. 210, 219, 228;
/              see also: Landau & Lifshitz, Fluid Dynamics, Sect. 99 
/              "The Propagation of Strong Shock Waves" (1959).
/              Experiments, terrestrial/numerical: Taylor (1941, 1949).
/
/   Two dimensional parameters: explosion energy E and ambient density rho_1
/   Two independent variables: radius r, time t
/   One dimensionless combination: r*(rho_1/E/t^2)^(1/5)
/
/
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.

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
#include "phys_constants.h"
#define DEFINE_STORAGE
#include "SedovBlastGlobalData.h"
#undef DEFINE_STORAGE

Eint SedovBlastInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";

  /* parameter declarations */

  FLOAT SedovBlastSubgridLeft, SedovBlastSubgridRight;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  Eint dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

  /* make sure this is 2D or 3D */

  if (MetaData.TopGridRank < 2 || MetaData.TopGridRank > 3) {
    ENZO_VFAIL("Cannot model SedovBlast in {} dimension(s)\n", MetaData.TopGridRank)
  }

  /* There are four parameters:
  
     1) geometry (2D-cylindrical or 3D-spherical), 
     2) gamma, 
     3) E, 
     4) rho_1.

     Set their default values here. */

  SedovBlastType = 0;                            // 2D
  SedovBlastFullBox = 0;                         // full box or one quadrant
  Real SedovBlastVelocity[3] = {0.0, 0.0, 0.0};  // gas initally (t=0) at rest
  Real SedovBlastBField[3] = {0.0, 0.0, 0.0};    // gas initally (t=0) at rest
  FLOAT SedovBlastInitialTime = 0.0;
  Real SedovBlastPressure = 1e-5;  // can be arbitrarily small
  SedovBlastDensity = 1.0;
  SedovBlastInputEnergy = 1.0;
  SedovBlastEnergyZones = 3.5;
  SedovBlastEnergyZonesUsed = 0;
  Real dx = (DomainRightEdge[0] - DomainLeftEdge[0]) / MetaData.TopGridDims[0];

  /* set no subgrids by default. */

  SedovBlastSubgridLeft = 0.0;   // start of subgrid(s)
  SedovBlastSubgridRight = 0.0;  // end of subgrid(s)

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "SedovBlastFullBox", SedovBlastFullBox);
    ret += enzo::read_param(line, "SedovBlastType", SedovBlastType);
    ret += enzo::read_param(line, "SedovBlastInitialTime", SedovBlastInitialTime);
    ret += enzo::read_param(line, "SedovBlastDensity", SedovBlastDensity);
    ret += enzo::read_param(line, "SedovBlastPressure", SedovBlastPressure);
    ret += enzo::read_param(line, "SedovBlastInputEnergy", SedovBlastInputEnergy);
    ret += enzo::read_param(line, "SedovBlastEnergyZones", SedovBlastEnergyZones);
    ret += enzo::read_param(line, "SedovBlastSubgridLeft", SedovBlastSubgridLeft);
    ret += enzo::read_param(line, "SedovBlastSubgridRight", SedovBlastSubgridRight);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "SedovBlast") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* Radius of initial explosion at t = 0 */

  Real dr =
      SedovBlastEnergyZones * dx * enzo::max(enzo::pow(RefineBy, -MaximumRefinementLevel), 0.25);

  /* Set up current problem time, ambient total energy. */

  MetaData.Time = SedovBlastInitialTime;
  SedovBlastTotalEnergy = SedovBlastPressure / ((Gamma - 1.0) * SedovBlastDensity);

  /* compute p_2 as a function of explosion energy E, initial explosion 
     radius dr, and gamma.

     2D:  p_2 = (gamma-1)*E/(pi*r^2)*rho_in
     3D:  p_2 = (gamma-1)*E/(4/3*pi*r^3)*rho_in
          rho_2 = 1 = rho_1
  */

  Real SedovBlastInnerPressure = 1.0;
  if (SedovBlastInitialTime == 0.0) {
    SedovBlastInnerPressure = 3.0 * (Gamma - 1.0) * SedovBlastInputEnergy * SedovBlastDensity /
                              (MetaData.TopGridRank + 1.0) / enzo::pow(dr, MetaData.TopGridRank) /
                              pi;

    if (SedovBlastType == 3)  // single zone energy dump
      SedovBlastInnerPressure =
          (Gamma - 1.0) * SedovBlastInputEnergy * SedovBlastDensity /
          enzo::pow(dx / pow(RefineBy, MaximumRefinementLevel), MetaData.TopGridRank);

    /* Check the self-similarity condition: p2/p1 >> (gamma+1)/(gamma-1). */

    Real pjump = SedovBlastInnerPressure / SedovBlastPressure;
    if (pjump < 10.0 * (Gamma + 1) / (Gamma - 1))
      enzo::print("SBI: WARNING! No self-similarity. Pressure jump {:g}.\n", pjump);

    /* Compute total energy in the explosion region. */

    SedovBlastInnerTotalEnergy = SedovBlastInnerPressure / ((Gamma - 1.0) * SedovBlastDensity);
  }

  /* set periodic boundaries (if FullBox=1),
     otherwise keep reflecting (the default) */

  if (SedovBlastFullBox)
    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      MetaData.LeftFaceBoundaryCondition[dim] = periodic;
      MetaData.RightFaceBoundaryCondition[dim] = periodic;
    }

  /* set up uniform grid as of before explosion */

  if (TopGrid.GridData->InitializeUniformGrid(SedovBlastDensity, SedovBlastTotalEnergy,
                                              SedovBlastTotalEnergy, SedovBlastVelocity,
                                              SedovBlastBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* Create as many subgrids as there are refinement levels 
     needed to resolve the initial explosion region upon the start-up. */

  HierarchyEntry **Subgrid = NULL;
  if (MaximumRefinementLevel > 0)
    Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

  /* Create new HierarchyEntries. */

  Eint lev;
  for (lev = 0; lev < MaximumRefinementLevel; lev++)
    Subgrid[lev] = new HierarchyEntry;

  for (lev = 0; lev < MaximumRefinementLevel; lev++) {
    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      NumberOfSubgridZones[dim] = enzo::nint((SedovBlastSubgridRight - SedovBlastSubgridLeft) /
                                             ((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                              Real(MetaData.TopGridDims[dim]))) *
                                  enzo::pow(RefineBy, lev + 1);
    }

    if (debug)
      enzo::print("SedovBlast:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                  NumberOfSubgridZones[0]);

    if (NumberOfSubgridZones[0] > 0) {
      /* fill them out */

      if (lev == 0)
        TopGrid.NextGridNextLevel = Subgrid[0];
      Subgrid[lev]->NextGridThisLevel = NULL;
      if (lev == MaximumRefinementLevel - 1)
        Subgrid[lev]->NextGridNextLevel = NULL;
      else
        Subgrid[lev]->NextGridNextLevel = Subgrid[lev + 1];
      if (lev == 0)
        Subgrid[lev]->ParentGrid = &TopGrid;
      else
        Subgrid[lev]->ParentGrid = Subgrid[lev - 1];

      /* compute the dimensions and left/right edges for the subgrid */

      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
        LeftEdge[dim] = SedovBlastSubgridLeft;
        RightEdge[dim] = SedovBlastSubgridRight;
      }

      /* create a new subgrid and initialize it */

      Subgrid[lev]->GridData = new grid;
      Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
      Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge,
                                          0);
      if (Subgrid[lev]->GridData->InitializeUniformGrid(SedovBlastDensity, SedovBlastTotalEnergy,
                                                        SedovBlastTotalEnergy, SedovBlastVelocity,
                                                        SedovBlastBField) == FAIL) {
        ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
      }

      /* set up the initial explosion area on the finest resolution subgrid */

      if (lev == MaximumRefinementLevel - 1) {
        if (SedovBlastInitialTime == 0.0) {
          if (Subgrid[lev]->GridData->SedovBlastInitializeGrid(dr, SedovBlastInnerTotalEnergy) ==
              FAIL) {
            ENZO_FAIL("Error in SedovBlastInitialize[Sub]Grid.");
          }
        } else if (Subgrid[lev]->GridData->SedovBlastInitializeGrid3D("sedov.in") == FAIL) {
          ENZO_FAIL("Error in SedovBlastInitialize3D[Sub]Grid.");
        }
        /*
	  if (SedovBlastType == 0) { // 2D
	    if (Subgrid[lev]->GridData->SedovBlastInitializeGrid(dr) == FAIL) {
	      ENZO_FAIL("Error in SedovBlastInitialize[Sub]Grid.");
	    }
	  }
	    if (SedovBlastType == 1) // 3D analytical solution start
	    if (Subgrid[lev]->GridData->SedovBlastInitializeGrid3D("sedov.in") 
		== FAIL) {
	      ENZO_FAIL("Error in SedovBlastInitialize3D[Sub]Grid.");
	    }
	  if (SedovBlastType == 2 || SedovBlastType == 3)  // 3D fixed R deposit
	    if (Subgrid[lev]->GridData->SedovBlastInitializeGrid3DFixedR(dr) 
		== FAIL) {
	      ENZO_FAIL("Error in SedovBlastInitializeFixedR[Sub]Grid.");
	    }
	  */
      }
    } else
      enzo::print("SedovBlast: single grid start-up.\n");
  }

  /* set up subgrids from level 1 to max refinement level -1 */

  for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)
    if (Subgrid[lev]->GridData->ProjectSolutionToParentGrid(*(Subgrid[lev - 1]->GridData)) == FAIL)
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");

  /* set up the root grid */

  if (SedovBlastInitialTime != 0.0)
    enzo::print("SBI: Setting up the top grid at time = {} based on data from {}.\n",
                enzo::full_prec(SedovBlastInitialTime), "sedov.in");

  if (MaximumRefinementLevel > 0) {
    if (Subgrid[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData)) == FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }
  } else {
    if (SedovBlastInitialTime == 0.0) {
      if (TopGrid.GridData->SedovBlastInitializeGrid(dr, SedovBlastInnerTotalEnergy) == FAIL) {
        ENZO_FAIL("Error in SedovBlastInitializeGrid.");
      }
    } else if (TopGrid.GridData->SedovBlastInitializeGrid3D("sedov.in") == FAIL) {
      ENZO_FAIL("Error in SedovBlastInitializeGrid3D.");
    }

    /*
    if (SedovBlastType == 0)  // 2D fixed radius
      if (TopGrid.GridData->SedovBlastInitializeGrid(dr) == FAIL) {
		ENZO_FAIL("Error in SedovBlastInitializeGrid.");
      }
    if (SedovBlastType == 1) // 3D analytical solution start
      if (TopGrid.GridData->SedovBlastInitializeGrid3D("sedov.in") == FAIL) {
		ENZO_FAIL("Error in SedovBlastInitializeGrid3D.");
      }
    if (SedovBlastType == 2 || SedovBlastType == 3)  // 3D fixed radius
      if (TopGrid.GridData->SedovBlastInitializeGrid3DFixedR(dr) == FAIL) {
	ENZO_FAIL("Error in SedovBlastInitializeFixedRGrid.");
      }
    */
  }

  /* set up field names and units */
  Eint i = 0;
  DataLabel[i++] = (char *)DensName;
  DataLabel[i++] = (char *)TEName;
  if (DualEnergyFormalism)
    DataLabel[i++] = (char *)GEName;
  DataLabel[i++] = (char *)Vel1Name;
  DataLabel[i++] = (char *)Vel2Name;
  DataLabel[i++] = (char *)Vel3Name;

  for (Eint j = 0; j < i; j++)
    DataUnits[j] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "SedovBlastFullBox         = {}\n", SedovBlastFullBox);
    enzo::print(Outfptr, "SedovBlastDensity         = {:f}\n", SedovBlastDensity);
    enzo::print(Outfptr, "SedovBlastPressure        = {:f}\n", SedovBlastPressure);
    enzo::print(Outfptr, "SedovBlastInputEnergy     = {:f}\n", SedovBlastInputEnergy);
    enzo::print(Outfptr, "SedovBlastInnerPressure   = {:f}\n", SedovBlastInnerPressure);
    enzo::print(Outfptr, "SedovBlastEnergyZonesUsed = {}\n", SedovBlastEnergyZonesUsed);
    enzo::print(Outfptr, "SedovBlastEnergyRadius  = {:f}\n", dr);
    enzo::print(Outfptr, "SedovBlastType         = {}\n", SedovBlastType);
  }

  return SUCCESS;
}
