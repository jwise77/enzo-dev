/***********************************************************************
/
/  INITIALIZE MAGNETIZED CLOUD
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1:
/
/
************************************************************************/
#ifdef USE_MPI
#include <mpi.h>
#endif /* USE_MPI */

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
#include "CommunicationUtilities.h"
#include "EnzoPhysConstants.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

/*
 * Purpose: Initializes a 3D magnetized turbulent collapsing cloud simulation across
 * all level-0 grids, normalizes global turbulent velocity fluctuations to target
 * Mach number, optionally refines at startup, and registers the MHD field schema.
 *
 * Physics & Units: Converts CGS density, pressure, sound speed, angular velocity,
 * and magnetic field (bfieldu = sqrt(4*pi*presu)) via GetUnits(). For Bonnor-Ebert
 * cores (SphereType[0] == 3, xi_e = 6.451, f = 1.5), scales MediumDensity relative
 * to rhoc / 14 and computes MediumPressure from Gamma (or MediumTemperature via Mu).
 *
 * Algorithm Steps:
 *   Step 1: Initialize default cloud/MHD parameters and parse fptr inputs.
 *   Step 2: Resolve CGS-to-code units and Bonnor-Ebert / ambient medium properties.
 *   Step 3: Initialize all local level-0 grids via CollapseMHD3DInitializeGrid.
 *   Step 4: Globally MPI-reduce v_rms and rescale turbulent velocities when SetBaryonFields.
 *   Step 5: Set minimum refinement mass and refine AMR hierarchy if RefineAtStart.
 *   Step 6: Register Hydro-RK + MHD + Phi_p + species + potential field schema.
 *
 * Residency & Invariants: CPU-only initialization across all MPI ranks; uses
 * CommunicationAllReduceValues(..., MPI_SUM) so all ranks apply identical velocity
 * scaling fac and update SphereTurbulence[0].
 */
int CollapseMHD3DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData, int SetBaryonFields) {
  char line[MAX_LINE_LENGTH];
  int dim, sphere;

  // Step 1: Initialize default cloud/MHD parameters and parse input file.

  int n_sphere = 1;
  int RefineAtStart = TRUE;
  int UseParticles = FALSE;
  Real MediumDensity = 1.0, MediumPressure = 1.0;
  Real MediumTemperature = FLOAT_UNDEFINED;
  int SphereType[MAX_SPHERES];
  Real SphereDensity[MAX_SPHERES], SpherePressure[MAX_SPHERES], SphereSoundVelocity[MAX_SPHERES],
      SphereVelocity[MAX_SPHERES][MAX_DIMENSION], UniformVelocity[MAX_DIMENSION],
      SphereAngVel[MAX_SPHERES], SphereTurbulence[MAX_SPHERES], SphereCutOff[MAX_SPHERES],
      SphereAng1[MAX_SPHERES], SphereAng2[MAX_SPHERES];

  FLOAT SphereRadius[MAX_SPHERES], SphereCoreRadius[MAX_SPHERES],
      SpherePosition[MAX_SPHERES][MAX_DIMENSION];
  Real Bnaught = 0.0;
  Real theta_B = 0.0;
  int Bdirection = 2;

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

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      SpherePosition[sphere][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
      SphereVelocity[sphere][dim] = 0;
    }
    SphereType[sphere] = 0;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    UniformVelocity[dim] = 0;

  // Read magnetized collapse and sphere parameters from input deck.
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    enzo::read_param(line, "NumberOfSpheres", n_sphere);
    enzo::read_param(line, "RefineAtStart", RefineAtStart);
    enzo::read_param(line, "UseParticles", UseParticles);
    enzo::read_param(line, "MediumDensity", MediumDensity);
    enzo::read_param(line, "MediumPressure", MediumPressure);
    enzo::read_param(line, "MediumTemperature", MediumTemperature);
    enzo::read_param_array(line, "UniformVelocity", UniformVelocity, 3);
    enzo::read_param(line, "InitialBField", Bnaught);
    enzo::read_param(line, "theta_B", theta_B);
    enzo::read_param(line, "Bdirection", Bdirection);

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
    /* if the line is suspicious, issue a warning */

  }  // end input from parameter file

  // Step 2: Compute code unit factors and Bonnor-Ebert / medium thermodynamic state.
  Real rhou = 1.0, lenu = 1.0, tempu = 1.0, tu = 1.0, velu = 1.0, presu = 1.0, bfieldu = 1.0;
  if (UsePhysicalUnit) {
    GetUnits(&rhou, &lenu, &tempu, &tu, &velu, MetaData.Time);
    presu = rhou * lenu * lenu / tu / tu;
    bfieldu = sqrt(presu * 4.0 * M_PI);
  }

  enzo::print(
      "rhou={:g},velu={:g},lenu={:g},tu={:g} ({:g} yr),tempu={:g},presu={:g}, bfieldu={:g}, "
      "tempu={:g}\n",
      rhou, velu, lenu, tu, tu / enzo::phys::yr_s, tempu, presu, bfieldu, tempu);

  // Bonnor-Ebert sphere: only the sound velocity and sphere radius are free parameters
  if (SphereType[0] == 3) {
    double G = enzo::phys::GravConst;

    double f = 1.5;  // BE sphere overdensity parameter
    double re = SphereRadius[0] * lenu;
    double cs = SphereSoundVelocity[0];
    double ksi_e = 6.451;  // critical radius of BE sphere
    double rhoc = ksi_e * ksi_e * f * cs * cs / (re * re * 4 * M_PI * G);

    SphereDensity[0] = rhoc;
    MediumDensity *=
        rhoc / 14.0;  // in this case medium density is the ratio to decrease the outside density

    MediumPressure = rhoc / 14.0 * cs * cs / Gamma;
    double m_be = pow(f, 1.5) * 1.18 * pow(cs, 4) / pow(G, 1.5) / sqrt(MediumPressure);
    double msun = enzo::phys::SolarMass;
    m_be /= msun;

    enzo::print("rhoc={:g}, cs={:g}, re={:g}, m={:g}\n", rhoc, cs, re, m_be);
  }

  MediumDensity /= rhou;
  if (MediumTemperature > 0) {
    Real MediumEnergy;
    Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
             MetaData.Time);
    MediumEnergy = MediumTemperature / TemperatureUnits / ((Gamma - 1.0) * Mu);
    MediumPressure = (Gamma - 1.0) * MediumDensity * MediumEnergy;
  } else {
    MediumPressure /= presu;
  }

  Bnaught /= bfieldu;

  //printf("t=%" GSYM"\n", MediumPressure/MediumDensity*tempu);

  for (int i = 0; i < n_sphere; i++) {
    SphereDensity[i] /= rhou;
    SpherePressure[i] /= presu;
    SphereSoundVelocity[i] /= velu;
    SphereAngVel[i] *= tu;
  }

  enzo::print("rhoc={:g}, rhom={:g}, pm={:g}\n", SphereDensity[0], MediumDensity, MediumPressure);

  // Step 3: Initialize all level-0 grids owned by this MPI rank.
  HierarchyEntry *CurrentGrid;  // all level 0 grids on this processor first
  CurrentGrid = &TopGrid;
  int count = 0;
  while (CurrentGrid != NULL) {
    enzo::print("count {} {}\n", count++, MyProcessorNumber);
    if (CurrentGrid->GridData->CollapseMHD3DInitializeGrid(
            n_sphere, SphereRadius, SphereCoreRadius, SphereDensity, SpherePressure,
            SphereSoundVelocity, SpherePosition, SphereAngVel, SphereTurbulence, Bnaught, theta_B,
            Bdirection, SphereType, MediumDensity, MediumPressure, 0, SetBaryonFields) == FAIL) {
      enzo::print(stderr, "Error in CollapseMHD3DInitializeGrid.\n");
      return FAIL;
    }
    CurrentGrid = CurrentGrid->NextGridThisLevel;
  }

  if (SetBaryonFields) {
    // Step 4: Globally reduce v_rms and rescale turbulent velocities to target Mach number.
    double v_rms = 0;
    double Volume = 0;
    Real fac = 1;

    if (SphereTurbulence[0] > 0.) {
      CurrentGrid = &TopGrid;
      while (CurrentGrid != NULL) {
        if (CurrentGrid->GridData->PrepareVelocityNormalization(&v_rms, &Volume) == FAIL) {
          enzo::print(stderr, "Error in PrepareVelocityNormalization.\n");
          return FAIL;
        }
        CurrentGrid = CurrentGrid->NextGridThisLevel;
        enzo::print(stderr, "Prepared: v_rms, Volume: {:g}  {:g}\n", v_rms, Volume);
      }

#ifdef USE_MPI
      CommunicationAllReduceValues(&v_rms, 1, MPI_SUM);
      CommunicationAllReduceValues(&Volume, 1, MPI_SUM);
#endif
      enzo::print(stderr, "v_rms, Volume: {:g}  {:g}\n", v_rms, Volume);
      // Carry out the Normalization
      v_rms = sqrt(v_rms / Volume);  // actuall v_rms
      fac = SphereSoundVelocity[0] * SphereTurbulence[0] / v_rms;

      CurrentGrid = &TopGrid;
      while (CurrentGrid != NULL) {
        if (CurrentGrid->GridData->NormalizeVelocities(fac) == FAIL) {
          enzo::print(stderr, "Error in grid::NormalizeVelocities.\n");
          return FAIL;
        }
        CurrentGrid = CurrentGrid->NextGridThisLevel;
      }
      if (fac != 0.)
        SphereTurbulence[0] = fac;
    }

    // Step 5: Apply minimum refinement mass defaults and refine hierarchy if requested.
    enzo::init::SetDefaultMinMassForRefinement(MetaData);

    if (RefineAtStart) {
      if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *g, int child_level) {
            if (g->CollapseMHD3DInitializeGrid(
                    n_sphere, SphereRadius, SphereCoreRadius, SphereDensity, SpherePressure,
                    SphereSoundVelocity, SpherePosition, SphereAngVel, SphereTurbulence, Bnaught,
                    theta_B, Bdirection, SphereType, MediumDensity, MediumPressure, child_level,
                    SetBaryonFields) == FAIL) {
              enzo::print(stderr, "Error in Collapse3DInitializeGrid.\n");
              return FAIL;
            }
            return SUCCESS;
          }) == FAIL) {
        return FAIL;
      }
    }  // end: if (RefineAtStart)

  }  // end if  SetBaryonField

  // Step 6: Register Hydro-RK + MHD + Phi_p + species + potential field schema.
  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.mhd_when_use_mhd = true;
  schema_opts.include_phip = true;
  schema_opts.include_species = true;
  schema_opts.include_grav_potential = true;
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildHydroRKFieldSchema(schema_opts));

  return SUCCESS;
}
