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
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

StochasticForcing Forcing;

// Initializes a 3D driven hydrodynamic or MHD turbulence simulation using stochastic
// spectral forcing (global Forcing object).
//
// Governing Physics & Units:
//   Computes adiabatic SoundSpeed = sqrt(Gamma * P / rho) or isothermal
//   IsothermalSoundSpeed (MHD_Li with EOSType == 3) in code units, sets characteristic
//   forcing velocities DrivenFlowVelocity = DrivenFlowMach * SoundSpeed, and converts
//   input DrivenFlowMagField to internal magnetic units by dividing by sqrt(4 * pi).
//
// Algorithm Steps:
//   Step 1: Parse DrivenFlow* forcing and thermodynamic parameters from fptr.
//   Step 2: Validate solver/physics preconditions and derive velocity and B-field units.
//   Step 3: Populate all level-0 grids with uniform density, pressure, and B-field.
//   Step 4: Initialize global Forcing, register field schema, and log to Outfptr.
//
// Residency & Preconditions:
//   Executed across all MPI ranks (Outfptr output gated on ROOT_PROCESSOR). Requires
//   TopGridRank == 3, MultiSpecies == 0, SelfGravity == 0, and HydroMethod in
//   {MHD_RK, HD_RK, MHD_Li}.
int DrivenFlowInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         int SetBaryonFields) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* set default parameters specifying the random force field */

  int DrivenFlowAlpha[3] = {1, 1, 1};             // ratio of domain size to characteristic length
  int DrivenFlowSeed = 20150418;                  // seed of random number generator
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

  // Step 1: Parse DrivenFlow* forcing and thermodynamic parameters from fptr.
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

  // Step 2: Validate solver/physics preconditions and derive velocity and B-field units.

  if (MultiSpecies == 0) {
    if (!(HydroMethod == MHD_Li && EOSType == 3))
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

  for (int dim = 0; dim < MetaData.TopGridRank; dim++) {
    DrivenFlowVelocity[dim] = DrivenFlowMach[dim] * SoundSpeed;
    DrivenFlowDomainLength[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    if (debug)
      enzo::print("dim = {} vel = {:f} len = {:f}\n", dim, DrivenFlowVelocity[dim],
                  DrivenFlowDomainLength[dim]);
  }

  // Step 3: Populate all level-0 grids with uniform density, pressure, and B-field.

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
    // Step 4: Initialize global Forcing, register field schema, and log to Outfptr.
    Forcing.Init(MetaData.TopGridRank, DrivenFlowProfile, DrivenFlowAlpha, DrivenFlowDomainLength,
                 DrivenFlowBandWidth, DrivenFlowVelocity, DrivenFlowAutoCorrl, DrivenFlowWeight,
                 DrivenFlowSeed);

    enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildDrivenFlowFieldSchema());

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
