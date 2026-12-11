/***********************************************************************
/
/  Initialize the MHD Blast Test.
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:  MHDBlast Test is a general purpose 2 state problem initializer
/
/  PARAMETERS:   
/ 
/       MHDBlastInitStyle  Shape of discontinuity
/                          0 = sphere: 
/                          1,2,3=rectangular slice along x, y,z 
/                          40,41,42=cylander along x,y,z:  
/                          5,6,7,8 = Index Tests: 10*i + 100*j + 1000*k, i,j,k 
/
/
/       MHDBlastCenter     Center in spatial units. 
/       MHDBlastRadius     in space units OF THE LONGEST AXIS, 
/                          MHDBlastInitStyle = 1,2,3 the width of the slab 
/                          MHDBlastInitStyle = 40,41,42 the radius of the infinite cylander
/                          MHDBlastInitStyle = 0, radius of sphere
/
/       Density, Pressure, Magnetic Field, Velocity can be set with the following.  
/       For all fields, one side of the discontinuity is denoted A, one is B.
/       MHDBlastD[A,B] 
/       MHDBlastVelocity[A,B] 
/       MHDBlastB[A,B]
/       MHDBlastGasEnergy[A,B]
/       MHDBlastP[A,B]   (Gas energy is checked first, then pressure)
/       
/       Fields may be perturbed to seed instabilities or linear characteristic advection using
/       the following:
/       MHDBlastPerturbAmplitude  
/       MHDBlastPerturbWavelength     
/       MHDBlastPerturbMethod    
/                               1:  white noise in the velocity
/                               2:  plane symmetric noise in the velocity
/                               7:  plane symmetric, energy preserving
/                               4,5,6: sinusoidal perturbation in vy
/                               8:  Perturbation for RT instability, as in Stone & Gardiner 2007
/                               80: square wave in the left moving fast characteristic
/                               81: square wave in the left moving alfven characteristic
/                               82: square wave in the left moving slow characteristic
/                               83: square wave in the contact discontinuity
/                               84: square wave in the right moving fast characteristic
/                               85: square wave in the right moving alfven characteristic
/                               86: square wave in the right moving slow characteristic
/                               70: sine wave in the left moving fast characteristic
/                               71: sine wave in the left moving alfven characteristic
/                               72: sine wave in the left moving slow characteristic
/                               73: sine wave in the contact discontinuity
/                               74: sine wave in the right moving fast characteristic
/                               75: sine wave in the right moving alfven characteristic
/                               76: sine wave in the right moving slow characteristic
/
/
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <string.h>
#include <stdio.h>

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

/* This initializes genearlized discontinuities.  Good for blast waves, Kelving Helmholtz, shock tubes.  Probably others.

Code flow:
1.) Declare/Define Defaults for  parameters.
2.) Read parameters from file.
3.) Calculate TotalEnergy from quantity given (options are Total Energy, Gas Energy, Pressure.)
4.) Set up data labels, units.  
5.) Declare Hierarchy Object.
6.) Define linked list
7.) Call initializer on each level.
8.) Project to parent.

*/

//in MHD_ObliqueRoutines.C
void RotateVector(Real *Vector, Real *Normal);
Eint SetupNormal(Real Normal[], Real MHDBlastCenter[3], TopGridData &MetaData);

Eint MHDBlastInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                        ExternalBoundary &Exterior) {
  //
  //
  // Labels and Units.  (For IO.)
  //

  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *GPotName = "GravPotential";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";

  // General control variable
  Eint dim;

  // Parameters and their defaults.
  char line[MAX_LINE_LENGTH];
  Eint GasFlag = 0, Pflag = 0, TotalFlag = 0;
  Eint RefineOnStartup = FALSE;
  Eint UseMetal = FALSE, metal_ret = 0;
  Real MetalOffsetInX = 0;

  Real DensityA = 1.0666, DensityB = 1.0, GasEnergyA = 3.666, GasEnergyB = 1000.666,
       TotalEnergyA = 1.0, TotalEnergyB = 1.0;

  Real MetalDensityA = 0.0, MetalDensityB = 0.0;
  Real VelocityA[3] = {0.666, 0.666, 0.666};
  Real VelocityB[3] = {0.3666, 0.3666, 0.3666};
  Real BA[3] = {0.5, 0.0, 0.0};
  Real BB[3] = {0.5, 0.0, 0.0};
  Real Radius = 4.0;
  Eint InitStyle = 0, PerturbMethod = -1;
  Real MHDBlastCenter[3] = {0.5, 0.5, 0.5};
  Real PerturbAmplitude = 0.0;
  Real PerturbWavelength[3] = {0.0, 0.0, 0.0};

  FLOAT MHDBlastSubgridLeft[3] = {DomainLeftEdge[0], DomainLeftEdge[1], DomainLeftEdge[2]};
  FLOAT MHDBlastSubgridRight[3] = {DomainRightEdge[0], DomainRightEdge[1], DomainRightEdge[2]};

  //Obsolete variable names.
  Real Pressure0 = 1.0, Pressure1 = 1.0;
  Real Energy0 = TotalEnergyA, Energy1 = TotalEnergyB;

  //
  // Read Parameter File.
  //

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    //I changed some nomenclature, to make things easier on myself
    //This checks for old nominclature.

    enzo::read_param(line, "MHDBlastDA", DensityA);
    enzo::read_param(line, "MHDBlastDB", DensityB);

    enzo::read_param_array(line, "MHDBlastBA", BA, 3);
    enzo::read_param_array(line, "MHDBlastBB", BB, 3);

    enzo::read_param_array(line, "MHDBlastVelocityA", VelocityA, 3);
    enzo::read_param_array(line, "MHDBlastVelocityB", VelocityB, 3);

    Pflag += enzo::read_param(line, "MHDBlastPA", Pressure0);
    Pflag += enzo::read_param(line, "MHDBlastPB", Pressure1);

    GasFlag += enzo::read_param(line, "MHDBlastGasEnergyA", GasEnergyA);
    GasFlag += enzo::read_param(line, "MHDBlastGasEnergyB", GasEnergyB);

    TotalFlag += enzo::read_param(line, "MHDBlastTotalEnergyA", TotalEnergyA);
    TotalFlag += enzo::read_param(line, "MHDBlastTotalEnergyB", TotalEnergyB);

    metal_ret += enzo::read_param(line, "MHDBlastMetalDensityA", MetalDensityA);
    metal_ret += enzo::read_param(line, "MHDBlastMetalDensityB", MetalDensityB);
    enzo::read_param(line, "MHDBlastMetalOffsetInX", MetalOffsetInX);
    //shift the metal density by this fraction of the box.
    if (metal_ret > 0) {
      UseMetal = TRUE;
    }

    ////

    enzo::read_param(line, "MHDBlastRadius", Radius);

    enzo::read_param(line, "MHDBlastInitStyle", InitStyle);

    enzo::read_param_array(line, "MHDBlastCenter", MHDBlastCenter, 3);

    enzo::read_param_array(line, "MHDBlastSubgridLeft", MHDBlastSubgridLeft, 3);
    enzo::read_param_array(line, "MHDBlastSubgridRight", MHDBlastSubgridRight, 3);

    enzo::read_param(line, "MHDBlastPerturbAmplitude", PerturbAmplitude);
    enzo::read_param(line, "MHDBlastPerturbMethod", PerturbMethod);
    enzo::read_param_array(line, "MHDBlastPerturbWavelength", PerturbWavelength, 3);

    enzo::read_param(line, "MHDBlastRefineOnStartup", RefineOnStartup);

  }  //line loop

  //Re scale the subgrid edges to line up with the parent grid.
  // nCellsL and nCellsR are the number of cells from the domain left edge.

  Eint nCellsL[3], nCellsR[3];
  Eint nCells[3] = {0, 0, 0};
  for (dim = 0; dim < 3; dim++) {
    nCellsL[dim] =
        enzo::nint((MHDBlastSubgridLeft[dim] - DomainLeftEdge[dim]) /
                   (DomainRightEdge[dim] - DomainLeftEdge[dim]) * MetaData.TopGridDims[dim]);

    MHDBlastSubgridLeft[dim] = enzo::max(
        nCellsL[dim] * (DomainRightEdge[dim] - DomainLeftEdge[dim]) / MetaData.TopGridDims[dim],
        DomainLeftEdge[dim]);

    nCellsR[dim] =
        enzo::nint((MHDBlastSubgridRight[dim] - DomainLeftEdge[dim]) /
                   (DomainRightEdge[dim] - DomainLeftEdge[dim]) * MetaData.TopGridDims[dim]);

    MHDBlastSubgridRight[dim] = enzo::min(
        nCellsR[dim] * (DomainRightEdge[dim] - DomainLeftEdge[dim]) / MetaData.TopGridDims[dim],
        DomainRightEdge[dim]);
    nCells[dim] =
        enzo::nint((MHDBlastSubgridRight[dim] - MHDBlastSubgridLeft[dim]) /
                   (DomainRightEdge[dim] - DomainLeftEdge[dim]) * MetaData.TopGridDims[dim]);
  }

  if (RefineOnStartup == 1) {
    enzo::print(stderr, "Subgrid Left {} {} {}\n", enzo::full_prec(MHDBlastSubgridLeft[0]),
                enzo::full_prec(MHDBlastSubgridLeft[1]), enzo::full_prec(MHDBlastSubgridLeft[2]));
    enzo::print(stderr, "Subgrid Right {} {} {}\n", enzo::full_prec(MHDBlastSubgridRight[0]),
                enzo::full_prec(MHDBlastSubgridRight[1]), enzo::full_prec(MHDBlastSubgridRight[2]));
    enzo::print(stderr, "nCells {} {} {}\n", nCells[0], nCells[1], nCells[2]);
  }

  // Long Dimension is used to convert the radius from Physical units to Grid Units;
  // We want the axis, though, so figure out which is the longest edge (in Grid Units)
  // then figure out which one it is.  A more elegant solution would be welcomed.

  Eint LongDimension = 0;
  LongDimension = (nCells[0] > nCells[1]) ? nCells[0] : nCells[1];
  LongDimension = (LongDimension > nCells[2]) ? LongDimension : nCells[2];
  for (dim = 0; dim < 3; dim++)
    if (LongDimension == nCells[dim]) {
      LongDimension = dim;
      break;
    }

  //
  // Calculate Total Energy.
  //

  if (Pflag > 0) {
    GasEnergyA = Pressure0 / ((Gamma - 1) * DensityA);
    GasEnergyB = Pressure1 / ((Gamma - 1) * DensityB);
  }

  //The variable stored is Gas+Kinetic+Magnetic Energy.
  if (GasFlag > 0 || Pflag > 0) {
    Energy0 = GasEnergyA +
              0.5 * (VelocityA[0] * VelocityA[0] + VelocityA[1] * VelocityA[1] +
                     VelocityA[2] * VelocityA[2]) +
              0.5 * (BA[0] * BA[0] + BA[1] * BA[1] + BA[2] * BA[2]) / DensityA;
    Energy1 = GasEnergyB +
              0.5 * (VelocityB[0] * VelocityB[0] + VelocityB[1] * VelocityB[1] +
                     VelocityB[2] * VelocityB[2]) +
              0.5 * (BB[0] * BB[0] + BB[1] * BB[1] + BB[2] * BB[2]) / DensityB;
  }

  if (TotalFlag > 0) {
    Energy0 = TotalEnergyA;
    Energy1 = TotalEnergyB;
  }

  //
  // Initialize the top grid.  Cant' decide if I want a uniform grid here or MHDBlastInitialize.
  //

  if (TopGrid.GridData->MHDBlastInitializeGrid(
          DensityA, DensityB, Energy0, Energy1, VelocityA, VelocityB, BA, BB, MetalDensityA,
          MetalDensityB, UseMetal, MetalOffsetInX, Radius, MHDBlastCenter, LongDimension,
          PerturbAmplitude, PerturbMethod, PerturbWavelength, InitStyle) == FAIL)
    ENZO_FAIL("MHDBlastInitialize:  Error in MHDBlastInitializeGrid.");

  //
  // Generate Hierarchy.
  //
  if (RefineOnStartup == 1) {
    //Create as many subgrids as there are refinement levels
    //needed to resolve the initial explosion region upon the start-up.

    HierarchyEntry **Subgrid = NULL;
    if (MaximumRefinementLevel > 0)
      Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

    //
    //Create new HierarchyEntries.  Note that 'lev' loops are only for the SUBGRIDS.
    //

    Eint lev;
    Eint NumberOfSubgridZones[3], SubgridDims[3];

    for (lev = 0; lev < MaximumRefinementLevel; lev++)
      Subgrid[lev] = new HierarchyEntry;

    for (lev = 0; lev < MaximumRefinementLevel; lev++) {
      //Calculate number of cells on this level.

      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        NumberOfSubgridZones[dim] = nCells[dim] * enzo::pow(RefineBy, lev + 1);

      enzo::print(stderr, "uncle MHDBlast:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                  NumberOfSubgridZones[0]);

      if (NumberOfSubgridZones[0] > 0) {
        // fill them out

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

        //  compute the dimensions and left/right edges for the subgrid

        for (dim = 0; dim < MetaData.TopGridRank; dim++) {
          SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
        }

        // create a new subgrid and initialize it

        Subgrid[lev]->GridData = new grid;
        Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
        Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, MHDBlastSubgridLeft,
                                            MHDBlastSubgridRight, 0);

        if (Subgrid[lev]->GridData->MHDBlastInitializeGrid(
                DensityA, DensityB, Energy0, Energy1, VelocityA, VelocityB, BA, BB, MetalDensityA,
                MetalDensityB, UseMetal, MetalOffsetInX, Radius, MHDBlastCenter, LongDimension,
                PerturbAmplitude, PerturbMethod, PerturbWavelength, InitStyle) == FAIL)
          ENZO_FAIL("MHDBlastInitialize: Error in MHDBlastInitializeGrid.");

      }  //NumberOfSubgridZones > 0
      else {
        enzo::print("SedovBlast: single grid start-up.\n");
      }

    }  //level

    // Make sure each grid has the best data with respect to the finer grids.
    // This projection juggle is to ensure that, regardless of how the hierarchy is evolved, the field gets projected
    // properly here.

    Eint MHD_ProjectEtmp = MHD_ProjectE;
    Eint MHD_ProjectBtmp = MHD_ProjectB;
    MHD_ProjectE = FALSE;
    MHD_ProjectB = TRUE;

    for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)
      if (Subgrid[lev]->GridData->ProjectSolutionToParentGrid(*(Subgrid[lev - 1]->GridData)) ==
          FAIL)
        ENZO_FAIL("Error in ProjectSolutionToParentGrid.");

    // set up the root grid

    if (MaximumRefinementLevel > 0) {
      if (Subgrid[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData)) == FAIL)
        ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }

    // Put the projection options back to the inital.
    MHD_ProjectE = MHD_ProjectEtmp;
    MHD_ProjectB = MHD_ProjectBtmp;

  }  //RefineOnStartup
  Eint i = 0, j = 0;

  DataLabel[i++] = DensName;
  DataUnits[j++] = NULL;
  if (EquationOfState == 0) {
    DataLabel[i++] = TEName;
    DataUnits[j++] = NULL;
  }
  DataLabel[i++] = Vel1Name;
  DataUnits[j++] = NULL;
  DataLabel[i++] = Vel2Name;
  DataUnits[j++] = NULL;
  DataLabel[i++] = Vel3Name;
  DataUnits[j++] = NULL;
  if (UseMHD) {
    DataLabel[i++] = BxName;
    DataUnits[j++] = NULL;
    DataLabel[i++] = ByName;
    DataUnits[j++] = NULL;
    DataLabel[i++] = BzName;
    DataUnits[j++] = NULL;
  }
  if (HydroMethod == MHD_RK) {
    DataLabel[i++] = PhiName;
    DataUnits[j++] = NULL;
  }

  if (DualEnergyFormalism) {
    const char *GEName = "GasEnergy";
    DataLabel[i++] = GEName;
    DataUnits[j++] = NULL;
  }

  if (WritePotential) {
    DataLabel[i++] = GPotName;
    DataUnits[j++] = NULL;
  }
  if (UseMetal) {
    DataLabel[i++] = "Metal_Density";
    DataUnits[j++] = NULL;
  }

  if (UseMHDCT) {
    MHDLabel[0] = "BxF";
    MHDLabel[1] = "ByF";
    MHDLabel[2] = "BzF";

    MHDeLabel[0] = "Ex";
    MHDeLabel[1] = "Ey";
    MHDeLabel[2] = "Ez";

    MHDUnits[0] = "None";
    MHDUnits[1] = "None";
    MHDUnits[2] = "None";

    MHDeUnits[0] = "None";
    MHDeUnits[1] = "None";
    MHDeUnits[2] = "None";
  }

  return SUCCESS;
}
