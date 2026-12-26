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

/*
 * Purpose: Initializes a 1D spherical gravitational-collapse problem on TopGrid
 * and optional AMR subgrids, registering the Hydro-RK baryon field schema.
 * Physics & Units: When UsePhysicalUnit is active, converts CGS density, pressure,
 * sound speed, and angular velocity via GetUnits(); for Bonnor-Ebert spheres
 * (SphereType == 3), computes critical central density rhoc (xi_e = 6.451, f = 1.3)
 * and ambient density/pressure from SphereRadius and SphereSoundVelocity.
 * Residency: CPU-only initialization executed across all MPI ranks.
 */
int Collapse1DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                         TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  int RefineAtStart = TRUE;
  int UseParticles = FALSE;
  Real MediumDensity = 1.0, MediumPressure = 1.0;
  int SphereType;
  Real SphereDensity, SpherePressure, SphereSoundVelocity, SphereAngVel;
  FLOAT SphereRadius, SphereCoreRadius;

  SphereRadius = 1.0;
  SphereCoreRadius = 0.0;
  SphereDensity = 1.0;
  SpherePressure = 1.0;
  SphereSoundVelocity = 1.0;
  SphereAngVel = 0.0;
  SphereType = 0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */

    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "UseParticles", UseParticles);
    enzo::read_param(line, "MediumDensity", MediumDensity);
    enzo::read_param(line, "MediumPressure", MediumPressure);

    enzo::read_param(line, "SphereType", SphereType);
    enzo::read_param(line, "SphereRadius", SphereRadius);
    enzo::read_param(line, "SphereCoreRadius", SphereCoreRadius);
    enzo::read_param(line, "SphereDensity", SphereDensity);
    enzo::read_param(line, "SpherePressure", SpherePressure);
    enzo::read_param(line, "SphereSoundVelocity", SphereSoundVelocity);
    enzo::read_param(line, "SphereAngVel", SphereAngVel);
    /* if the line is suspicious, issue a warning */

  }  // end input from parameter file

  //printf("InitialFractionHII=%" FSYM"\n", InitialFractionHII);
  //printf("1Frac = %" FSYM", Temp = %" FSYM"\n", FracKeplarianRot[sphere], SphereTemperature[sphere]);

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0, presu = 1.0;
  if (UsePhysicalUnit) {
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, MetaData.Time);
    presu = rhou * lenu * lenu / tu / tu;
  }

  enzo::print("rhou={:g},velu={:g},lenu={:g},tu={:g},presu={:g}\n", rhou, velu, lenu, tu, presu);

  // Bonnor-Ebert sphere: only the sound velocity and sphere radius are free parameters
  if (SphereType == 3) {
    double G = enzo::phys::GravConst;
    double pi = 4.0 * atan(1.0);

    double f = 1.3;  // BE sphere overdensity parameter
    double re = SphereRadius * lenu;
    double cs = SphereSoundVelocity;
    double ksi_e = 6.451;  // critical radius of BE sphere
    double rhoc = ksi_e * ksi_e * f * cs * cs / (re * re * 4 * pi * G);

    SphereDensity = rhoc;
    MediumDensity = rhoc / 14.0 / 100.0;
    MediumPressure = rhoc * cs * cs / 14.0;
    double m_be = 1.18 * pow(cs, 4) / pow(G, 1.5) / sqrt(MediumPressure);
    double msun = enzo::phys::SolarMass;
    m_be /= msun;

    enzo::print("rhoc={:g}, cs={:g}, re={:g}, m={:g}\n", rhoc, cs, re, m_be);
  }

  enzo::print("rhoc={:g}, rhom={:g}, pm={:g}\n", SphereDensity, MediumDensity, MediumPressure);

  MediumDensity /= rhou;
  MediumPressure /= presu;

  SphereDensity /= rhou;
  SpherePressure /= presu;
  SphereSoundVelocity /= velu;
  SphereAngVel *= tu;

  if (TopGrid.GridData->Collapse1DInitializeGrid(
          SphereRadius, SphereCoreRadius, SphereDensity, SpherePressure, SphereSoundVelocity,
          SphereAngVel, SphereType, MediumDensity, MediumPressure) == FAIL) {
    enzo::print(stderr, "Error in CollapseTestInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int /*child_level*/) {
          if (g->Collapse1DInitializeGrid(SphereRadius, SphereCoreRadius, SphereDensity,
                                          SpherePressure, SphereSoundVelocity, SphereAngVel,
                                          SphereType, MediumDensity, MediumPressure) == FAIL) {
            enzo::print(stderr, "Error in Collapse3DInitializeGrid.\n");
            return FAIL;
          }
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildHydroRKFieldSchema(enzo::init::HydroRKSchemaOptions{}), false);

  /* Write parameters to parameter output file */

  /*if (MyProcessorNumber == ROOT_PROCESSOR) {
    fprintf(Outfptr, "NumberOfSpheres    = %" ISYM"\n",
	    n_sphere);
    fprintf(Outfptr, "RefineAtStart      = %" ISYM"\n",
	    RefineAtStart);
    fprintf(Outfptr, "UseParticles       = %" ISYM"\n",
	    UseParticles);
    fprintf(Outfptr, "UseColour          = %" ISYM"\n",
	    UseColour);
    fprintf(Outfptr, "InitialTemperature = %" FSYM"\n",
	    InitialTemperature);
    fprintf(Outfptr, "UniformVelocity    = %" FSYM" %" FSYM" %" FSYM"\n",
	    UniformVelocity[0], UniformVelocity[1],
	    UniformVelocity[2]);
    fprintf(Outfptr, "LengthUnit = %" FSYM"\n",
            LengthUnit);
    fprintf(Outfptr, "DensityUnit = %" FSYM"\n",
            DensityUnit);
    for (sphere = 0; sphere < NumberOfSpheres; sphere++) {
      fprintf(Outfptr, "SphereType[%" ISYM"] = %" ISYM"\n", sphere,
	      SphereType[sphere]);
      fprintf(Outfptr, "SphereRadius[%" ISYM"] = %" GOUTSYM"\n", sphere,
	      SphereRadius[sphere]);
      fprintf(Outfptr, "SphereCoreRadius[%" ISYM"] = %" GOUTSYM"\n", sphere,
	      SphereCoreRadius[sphere]);
      fprintf(Outfptr, "SphereDensity[%" ISYM"] = %" FSYM"\n", sphere,
	      SphereDensity[sphere]);
      fprintf(Outfptr, "SphereTemperature[%" ISYM"] = %" FSYM"\n", sphere,
	      SphereTemperature[sphere]);
      fprintf(Outfptr, "SpherePosition[%" ISYM"] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank,
			SpherePosition[sphere]);
      fprintf(Outfptr, "SphereVelocity[%" ISYM"] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank,
			SphereVelocity[sphere]);
      fprintf(Outfptr, "FracKeplarianRot[%" ISYM"] = %" GOUTSYM"\n", sphere,
              FracKeplarianRot[sphere]);
      fprintf(Outfptr, "SphereTurbulence[%" ISYM"] = %" GOUTSYM"\n", sphere,
              SphereTurbulence[sphere]);
      fprintf(Outfptr, "SphereCutOff[%" ISYM"] = %" GOUTSYM"\n", sphere,
              SphereCutOff[sphere]);
      fprintf(Outfptr, "SphereAng1[%" ISYM"] = %" GOUTSYM"\n", sphere,
              SphereAng1[sphere]);
      fprintf(Outfptr, "SphereAng2[%" ISYM"] = %" GOUTSYM"\n", sphere,
              SphereAng2[sphere]);
      fprintf(Outfptr, "SphereNumShells[%" ISYM"] = %" ISYM"\n", sphere,
              SphereNumShells[sphere]);
    }
    }*/

  return SUCCESS;
}
