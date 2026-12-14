/***********************************************************************
/
/  INITIALIZE DRIVEN FLOW SIMULATION
/
/  written by: Wolfram Schmidt
/  date:       May, 2005
/  modified1:  April, 2007
/  modified2: Sep, 2014: updated to support Enzo 2.4   // P. Grete
/
/  PURPOSE: Initializes simulation of flow driven by stochastic forcing
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "phys_constants.h"

StochasticForcing Forcing;
void MHDCTSetupFieldLabels();

Eint DrivenFlowInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                          Eint SetBaryonFields) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";
  const char *StochAccel1Name = "x-acceleration";
  const char *StochAccel2Name = "y-acceleration";
  const char *StochAccel3Name = "z-acceleration";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

  /* set default parameters specifying the random force field */

  Eint DrivenFlowAlpha[3] = {1, 1, 1};            // ratio of domain size to characteristic length
  Eint DrivenFlowSeed = 20150418;                 // seed of random number generator
  Real DrivenFlowBandWidth[3] = {1.0, 1.0, 1.0};  // band width (1.0 = maximal)
  Real DrivenFlowAutoCorrl[3] = {1.0, 1.0,
                                 1.0};  // ratio auto-correlation to large-eddy turn-over time scale
  Real DrivenFlowMach[3] = {1.0, 1.0, 1.0};  // Mach number
  Real DrivenFlowWeight = 1.0;               // weight of solenoidal components

  /* set other default parameters */

  Real DrivenFlowDensity = 1.0;   // initial mass density
  Real DrivenFlowPressure = 1.0;  // initial pressure

  Real DrivenFlowMagField = 0.0;  // initial magnetic field

  forcing_type DrivenFlowProfile = None;  //defined in typedefs.h
  Real DrivenFlowDomainLength[3];
  Real DrivenFlowVelocity[3];
  Real SoundSpeed;

  /* read input from file */
  if (debug)
    enzo::print("DrivenFlowInitialize: reading problem-specific parameters.\n");

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "DrivenFlowProfile", DrivenFlowProfile);

    ret += enzo::read_param_array(line, "DrivenFlowAlpha", DrivenFlowAlpha, 3);
    ret += enzo::read_param(line, "DrivenFlowSeed", DrivenFlowSeed);

    ret += enzo::read_param_array(line, "DrivenFlowBandWidth", DrivenFlowBandWidth, 3);

    ret += enzo::read_param_array(line, "DrivenFlowAutoCorrl", DrivenFlowAutoCorrl, 3);

    ret += enzo::read_param_array(line, "DrivenFlowMach", DrivenFlowMach, 3);

    ret += enzo::read_param(line, "DrivenFlowWeight", DrivenFlowWeight);

    ret += enzo::read_param(line, "DrivenFlowDensity", DrivenFlowDensity);
    ret += enzo::read_param(line, "DrivenFlowPressure", DrivenFlowPressure);
    ret += enzo::read_param(line, "DrivenFlowMagField", DrivenFlowMagField);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "DrivenFlow"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* thermodynamic initial values */

  if (MultiSpecies == 0) {
    if (EquationOfState == 0)
      SoundSpeed = sqrt(Gamma * DrivenFlowPressure / DrivenFlowDensity);
    else
      SoundSpeed = IsothermalSoundSpeed;

  } else {
    enzo::print(stderr, "DrivenFlowInitialize: Multispecies != 0 untested at this point.\n");
    return FALSE;
  }

  if (SelfGravity) {
    enzo::print(stderr, "DrivenFlowInitialize: SelfGravity untested at this point.\n");
    return FALSE;
  }

  if ((HydroMethod != MHD_RK) && (HydroMethod != HD_RK) && (HydroMethod != MHD_Li)) {
    enzo::print(
        stderr,
        "DrivenFlowInitialize: Only support for MUSCL framework and MHDCT at this point.\n");
    return FALSE;
  }

  if (MetaData.TopGridRank != 3) {
    enzo::print(stderr, "DrivenFlowInitialize: Only 3D tested at this point.\n");
    return FALSE;
  }

  // set proper internal unit for magnetic field
  DrivenFlowMagField /= sqrt(4 * pi);

  /* compute characteristic velocity from speed of sound and Mach numbers */

  for (Eint dim = 0; dim < MetaData.TopGridRank; dim++) {
    DrivenFlowVelocity[dim] = DrivenFlowMach[dim] * SoundSpeed;
    DrivenFlowDomainLength[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    if (debug)
      enzo::print("dim = {} vel = {:f} len = {:f}\n", dim, DrivenFlowVelocity[dim],
                  DrivenFlowDomainLength[dim]);
  }

  /* Begin grid initialization */

  HierarchyEntry *CurrentGrid;  // all level 0 grids on this processor first
  CurrentGrid = &TopGrid;
  while (CurrentGrid != NULL) {
    if (CurrentGrid->GridData->DrivenFlowInitializeGrid(
            DrivenFlowDensity, DrivenFlowPressure, DrivenFlowMagField, SetBaryonFields) == FAIL) {
      enzo::print(stderr, "Error in DrivenFlowInitializeGrid.\n");
      return FAIL;
    }
    CurrentGrid = CurrentGrid->NextGridThisLevel;
  }

  if (SetBaryonFields) {
    /* create a stochasitc forcing object with the specified parameters */
    Forcing.Init(MetaData.TopGridRank, DrivenFlowProfile, DrivenFlowAlpha, DrivenFlowDomainLength,
                 DrivenFlowBandWidth, DrivenFlowVelocity, DrivenFlowAutoCorrl, DrivenFlowWeight,
                 DrivenFlowSeed);

    /* set up field names and units */

    Eint count = 0;
    DataLabel[count++] = DensName;

    DataLabel[count++] = Vel1Name;
    DataLabel[count++] = Vel2Name;
    DataLabel[count++] = Vel3Name;

    if (EquationOfState == 0)
      DataLabel[count++] = TEName;
    if (DualEnergyFormalism)
      DataLabel[count++] = GEName;

    if (UseMHD) {
      DataLabel[count++] = BxName;
      DataLabel[count++] = ByName;
      DataLabel[count++] = BzName;
    }
    if (HydroMethod == MHD_RK) {
      DataLabel[count++] = PhiName;
      if (UsePoissonDivergenceCleaning) {
        DataLabel[count++] = "Phip";
      }
    }
    MHDCTSetupFieldLabels();

    DataLabel[count++] = StochAccel1Name;
    DataLabel[count++] = StochAccel2Name;
    DataLabel[count++] = StochAccel3Name;

    for (Eint i = 0; i < count; i++)
      DataUnits[i] = NULL;

    /* Write parameters to parameter output file */

    if (debug)
      enzo::print("DrivenFlowInitialize: writing parameters to output file.\n");

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(Outfptr, "Profile    = {}\n\n", DrivenFlowProfile);

      enzo::print(Outfptr, "Alpha1     = {}\n", DrivenFlowAlpha[0]);
      enzo::print(Outfptr, "Alpha2     = {}\n", DrivenFlowAlpha[1]);
      enzo::print(Outfptr, "Alpha3     = {}\n\n", DrivenFlowAlpha[2]);

      enzo::print(Outfptr, "BandWidth1 = {:f}\n", DrivenFlowBandWidth[0]);
      enzo::print(Outfptr, "BandWidth2 = {:f}\n", DrivenFlowBandWidth[1]);
      enzo::print(Outfptr, "BandWidth3 = {:f}\n\n", DrivenFlowBandWidth[2]);

      enzo::print(Outfptr, "AutoCorrl1 = {:f}\n", DrivenFlowAutoCorrl[0]);
      enzo::print(Outfptr, "AutoCorrl2 = {:f}\n", DrivenFlowAutoCorrl[1]);
      enzo::print(Outfptr, "AutoCorrl3 = {:f}\n\n", DrivenFlowAutoCorrl[2]);

      enzo::print(Outfptr, "SolnWeight = {:f}\n\n", DrivenFlowWeight);

      enzo::print(Outfptr, "Density    = {:f}\n", DrivenFlowDensity);
      enzo::print(Outfptr, "Pressure   = {:f}\n\n", DrivenFlowPressure);

      enzo::print(Outfptr, "Velocity1  = {:f}\n", DrivenFlowVelocity[0]);
      enzo::print(Outfptr, "Velocity2  = {:f}\n", DrivenFlowVelocity[1]);
      enzo::print(Outfptr, "Velocity3  = {:f}\n\n", DrivenFlowVelocity[2]);
    }
  }
  return SUCCESS;
}
