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

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);

Eint Collapse3DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint dim, sphere;

  /* set default parameters */

  Eint n_sphere = 1;
  Eint RefineAtStart = TRUE;
  Eint UseParticles = FALSE;
  Real MediumDensity = 1.0, MediumPressure = 1.0;
  Eint SphereType[MAX_SPHERES];
  Real SphereDensity[MAX_SPHERES], SpherePressure[MAX_SPHERES], SphereSoundVelocity[MAX_SPHERES],
      SphereVelocity[MAX_SPHERES][MAX_DIMENSION], UniformVelocity[MAX_DIMENSION],
      SphereAngVel[MAX_SPHERES], SphereTurbulence[MAX_SPHERES], SphereCutOff[MAX_SPHERES],
      SphereAng1[MAX_SPHERES], SphereAng2[MAX_SPHERES];
  Eint SphereNumShells[MAX_SPHERES];
  FLOAT SphereRadius[MAX_SPHERES], SphereCoreRadius[MAX_SPHERES],
      SpherePosition[MAX_SPHERES][MAX_DIMENSION];

  for (sphere = 0; sphere < MAX_SPHERES; sphere++) {
    SphereRadius[sphere] = 1.0;
    SphereCoreRadius[sphere] = 0.0;
    SphereDensity[sphere] = 1.0;
    SpherePressure[sphere] = 1.0;
    SphereSoundVelocity[sphere] = 1.0;
    SphereAngVel[sphere] = 0.0;
    SphereTurbulence[sphere] = 0.0;
    SphereCutOff[sphere] = 6.5;
    SphereAng1[sphere] = 0;
    SphereAng2[sphere] = 0;
    SphereNumShells[sphere] = 1;

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      SpherePosition[sphere][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
      SphereVelocity[sphere][dim] = 0;
    }
    SphereType[sphere] = 0;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    UniformVelocity[dim] = 0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */

    enzo::read_param(line, "NumberOfSpheres", n_sphere);
    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "UseParticles", UseParticles);
    enzo::read_param(line, "MediumDensity", MediumDensity);
    enzo::read_param(line, "MediumPressure", MediumPressure);
    enzo::read_param_array(line, "UniformVelocity", UniformVelocity, 3);

    enzo::read_param_indexed(line, "SphereType", SphereType);
    enzo::read_param_indexed(line, "SphereRadius", SphereRadius);
    enzo::read_param_indexed(line, "SphereCoreRadius", SphereCoreRadius);
    enzo::read_param_indexed(line, "SphereDensity", SphereDensity);
    enzo::read_param_indexed(line, "SpherePressure", SpherePressure);
    enzo::read_param_indexed(line, "SphereSoundVelocity", SphereSoundVelocity);
    enzo::read_param_indexed_array(line, "SpherePosition", SpherePosition);
    enzo::read_param_indexed_array(line, "SphereVelocity", SphereVelocity);
    enzo::read_param_indexed(line, "SphereAngVel", SphereAngVel);
    enzo::read_param_indexed(line, "SphereTurbulence", SphereTurbulence);
    enzo::read_param_indexed(line, "SphereCutOff", SphereCutOff);
    enzo::read_param_indexed(line, "SphereAng1", SphereAng1);
    enzo::read_param_indexed(line, "SphereAng2", SphereAng2);
    enzo::read_param_indexed(line, "SphereNumShells", SphereNumShells);
    /* if the line is suspicious, issue a warning */

  }  // end input from parameter file

  //printf("InitialFractionHII=%" FSYM"\n", InitialFractionHII);
  //printf("1Frac = %" FSYM", Temp = %" FSYM"\n", FracKeplarianRot[sphere], SphereTemperature[sphere]);

  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0, presu = 1.0;
  if (UsePhysicalUnit) {
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, MetaData.Time);
    presu = rhou * lenu * lenu / tu / tu;
  }

  enzo::print("Collapse3D: rhou={:g},velu={:g},lenu={:g},tu={:g},tempu={:g},presu={:g}\n", rhou,
              velu, lenu, tu, tempu, presu);

  // Bonnor-Ebert sphere: only the sound velocity and sphere radius are free parameters
  if (SphereType[0] == 3) {
    double G = enzo::phys::GravConst;
    double pi = 4.0 * atan(1.0);

    double f = 1.0;  // BE sphere overdensity parameter
    f = 1.14405;
    double re = SphereRadius[0] * lenu;
    double cs = SphereSoundVelocity[0];
    double ksi_e = 6.451;  // critical radius of BE sphere

    double rhoc = ksi_e * ksi_e * f * cs * cs / (re * re * 4 * pi * G);
    enzo::print("rhoc={:g}, cs={:g}, re={:g}\n", rhoc, cs, re);
    SphereDensity[0] = rhoc;
    MediumDensity = rhoc / 14.0 / 10.0;
    MediumPressure = rhoc * cs * cs / 14.0;
  }

  MediumDensity /= rhou;
  MediumPressure /= presu;

  //printf("t=%" GSYM"\n", MediumPressure/MediumDensity*tempu);

  for (Eint i = 0; i < n_sphere; i++) {
    SphereDensity[i] /= rhou;
    SpherePressure[i] /= presu;
    SphereSoundVelocity[i] /= velu;
    SphereAngVel[i] *= tu;
  }

  enzo::print("rhoc={:g}, rhom={:g}, pm={:g}\n", SphereDensity[0], MediumDensity, MediumPressure);

  if (TopGrid.GridData->Collapse3DInitializeGrid(n_sphere, SphereRadius, SphereCoreRadius,
                                                 SphereDensity, SpherePressure, SphereSoundVelocity,
                                                 SpherePosition, SphereAngVel, SphereType,
                                                 MediumDensity, MediumPressure, 0) == FAIL) {
    enzo::print(stderr, "Error in CollapseTestInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, Eint child_level) {
          if (g->Collapse3DInitializeGrid(n_sphere, SphereRadius, SphereCoreRadius, SphereDensity,
                                          SpherePressure, SphereSoundVelocity, SpherePosition,
                                          SphereAngVel, SphereType, MediumDensity, MediumPressure,
                                          child_level) == FAIL) {
            enzo::print(stderr, "Error in Collapse3DInitializeGrid.\n");
            return FAIL;
          }
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_species = true;
  schema_opts.include_rt = true;
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "NumberOfSpheres    = {}\n", n_sphere);
    enzo::print(Outfptr, "RefineAtStart      = {}\n", RefineAtStart);
    enzo::print(Outfptr, "UseParticles       = {}\n", UseParticles);
    //    fprintf(Outfptr, "UseColour          = %" ISYM"\n",
    //	    UseColour);
    //    fprintf(Outfptr, "InitialTemperature = %" FSYM"\n",
    //	    InitialTemperature);
    enzo::print(Outfptr, "UniformVelocity    = {:f} {:f} {:f}\n", UniformVelocity[0],
                UniformVelocity[1], UniformVelocity[2]);
    enzo::print(Outfptr, "LengthUnit = {:f}\n", lenu);
    enzo::print(Outfptr, "DensityUnit = {:f}\n", rhou);
    for (sphere = 0; sphere < n_sphere; sphere++) {
      enzo::print(Outfptr, "SphereType[{}] = {}\n", sphere, SphereType[sphere]);
      enzo::print(Outfptr, "SphereRadius[{}] = {}\n", sphere,
                  enzo::full_prec(SphereRadius[sphere]));
      enzo::print(Outfptr, "SphereCoreRadius[{}] = {}\n", sphere,
                  enzo::full_prec(SphereCoreRadius[sphere]));
      enzo::print(Outfptr, "SphereDensity[{}] = {:f}\n", sphere, SphereDensity[sphere]);
      enzo::print(Outfptr, "SphereSoundVelocity[{}] = {:f}\n", sphere, SphereSoundVelocity[sphere]);
      enzo::print(Outfptr, "SpherePosition[{}] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, SpherePosition[sphere]);
      enzo::print(Outfptr, "SphereVelocity[{}] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, SphereVelocity[sphere]);
      //      fprintf(Outfptr, "FracKeplarianRot[%" ISYM"] = %" GOUTSYM"\n", sphere,
      //              FracKeplarianRot[sphere]);
      enzo::print(Outfptr, "SphereTurbulence[{}] = {}\n", sphere,
                  enzo::full_prec(SphereTurbulence[sphere]));
      enzo::print(Outfptr, "SphereCutOff[{}] = {}\n", sphere,
                  enzo::full_prec(SphereCutOff[sphere]));
      enzo::print(Outfptr, "SphereAng1[{}] = {}\n", sphere, enzo::full_prec(SphereAng1[sphere]));
      enzo::print(Outfptr, "SphereAng2[{}] = {}\n", sphere, enzo::full_prec(SphereAng2[sphere]));
      enzo::print(Outfptr, "SphereNumShells[{}] = {}\n", sphere, SphereNumShells[sphere]);
    }
  }

  return SUCCESS;
}
