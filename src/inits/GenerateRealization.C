/***********************************************************************
/
/  GENERATES THE FIELD AND PARTICLE REALIZATIONS
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness, July 2002
/
/  PURPOSE:
/
************************************************************************/

#include <limits>
#include <stdlib.h>
#include <stdio.h>

#include "macros_and_parameters.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "Parameters.h"

// function prototypes

extern "C" void FORTRAN_NAME(set_common)(Real *lam0_in, Real *omega0_in, Real *zri_in,
                                         Real *hub_in);
extern "C" Real FORTRAN_NAME(calc_f)(Real *aye);
extern "C" Real FORTRAN_NAME(calc_ayed)(Real *aye);

int GenerateField(int Rank, int Dims[3], int MaxDims[3], int WaveNumberCutoff, FLOAT *Field,
                  int FieldType, int NewCenter[3], int Refinement, int StartIndex[3],
                  int RandomNumberGenerator, int Species);
int WriteField(int Rank, int Dims[3], FLOAT *Field, char *Name, int Part, int Npart, int GridRank,
               int Starts[3], int Ends[3], int RootGridDims[3]);
int WriteIntField(int Rank, int Dims[3], int *Field, char *Name, int Part, int Npart, int GridRank,
                  int Starts[3], int Ends[3], int RootGridDims[3]);

void fcol(FLOAT *x, int n, int m, FILE *log_fptr);

void RemoveSubGridParticles(FLOAT *From, FLOAT *To, int Dims[], int Start[], int End[]);

/*
 * Generates cosmological initial-condition particle and grid realizations.
 *
 * Purpose:
 *   Produces dark matter particle arrays (velocities, positions, masses, types)
 *   and/or baryon grid fields (density, velocities) for the level specified
 *   by Parameters, optionally excising particles inside SubGridParameters.
 *
 * Physics & Units:
 *   Evaluates linear growth rate GrowthFunction = dlog(D+)/dlog(a) (calc_f) and
 *   expansion rate ayed = da/dt (calc_ayed) at aye = 1.0 (InitialRedshift).
 *   Velocities use v = (da/dt) * f * disp_k from Species 1 (DM) or Species 2
 *   (baryons). Particle positions scale v in-place by 1 / (da/dt) (adding
 *   f * disp_k, where f ~ 1 at high InitialRedshift) onto cell centers wrapped to [0, 1).
 *   DM particle mass scales as (OmegaMatterNow - OmegaBaryonNow)/OmegaMatterNow
 *   times the particle-to-grid refinement ratio; baryon density is
 *   max(1 + delta, 0.1) * (OmegaBaryonNow / OmegaMatterNow).
 *
 * Algorithm:
 *   Step 1: Initialize cosmological growth rate f and da/dt via Fortran routines.
 *   Step 2: Compute periodic-shifted [0, 1) edges of the particle subgrid.
 *   Step 3: Generate DM particle velocities, positions, masses, and type tags.
 *   Step 4: Generate baryon grid density and velocity components and dump logs.
 *
 * Preconditions:
 *   Total particle count must fit in signed 32-bit int; SubGridParameters must
 *   share MaxDims with Parameters and align on ParticleRefinement.
 */
int GenerateRealization(parmstruct *Parameters, parmstruct *SubGridParameters) {
  FLOAT *ParticleField, *GridField, LeftEdge[3], RightEdge[3], ParticleOffset;
  int *ParticleTypeField;

  FLOAT GrowthFunction, aye = 1.0, ayed, Temp;
  int i, j, k, dim, index, NumberOfParticles, MaxDimsThisLevel[3];
  std::size_t size;
  std::int64_t big;

  FILE *dumpfile;

#ifdef DUMP_OK
  int dump_ok = 1;
#else
  int dump_ok = 0;
#endif

  if (dump_ok)
    dumpfile = fopen("DumpGR", "a");

  // Step 1: Initialize cosmological growth rate f and da/dt via Fortran routines.

  Real r_lam0 = static_cast<Real>(OmegaLambdaNow);
  Real r_om0 = static_cast<Real>(OmegaMatterNow);
  Real r_zri = static_cast<Real>(InitialRedshift);
  Real r_hub = static_cast<Real>(HubbleConstantNow);
  Real r_aye = static_cast<Real>(aye);
  FORTRAN_NAME(set_common)(&r_lam0, &r_om0, &r_zri, &r_hub);
  GrowthFunction = static_cast<FLOAT>(FORTRAN_NAME(calc_f)(&r_aye)); /* dlog(D)/dlog(a) */
  ayed = static_cast<FLOAT>(FORTRAN_NAME(calc_ayed)(&r_aye));

  if (debug)
    enzo::print("GrowthFunction: dlog(D+)/dlog(a) = {:g}\n", GrowthFunction);

  // Step 2: Compute periodic-shifted [0, 1) edges of the particle subgrid.

  for (dim = 0; dim < Parameters->Rank; dim++) {
    if (Parameters->NewCenter[0] != INT_UNDEFINED &&
        Parameters->MaxDims[dim] != Parameters->ParticleDims[dim] * Parameters->ParticleRefinement)
      LeftEdge[dim] = FLOAT((Parameters->StartIndex[dim] + Parameters->MaxDims[dim] / 2 - 1 -
                             Parameters->NewCenter[dim] + Parameters->MaxDims[dim]) %
                            Parameters->MaxDims[dim]) /
                      FLOAT(Parameters->MaxDims[dim]);
    else
      LeftEdge[dim] = FLOAT(Parameters->StartIndex[dim]) / FLOAT(Parameters->MaxDims[dim]);
    RightEdge[dim] =
        LeftEdge[dim] + FLOAT(Parameters->ParticleDims[dim] * Parameters->ParticleRefinement) /
                            FLOAT(Parameters->MaxDims[dim]);
  }

  if (debug) {
    enzo::print("ParticleSubgridLeftEdge  = {:f} {:f} {:f}\n", LeftEdge[0], LeftEdge[1],
                LeftEdge[2]);
    enzo::print("ParticleSubgridRightEdge = {:f} {:f} {:f}\n", RightEdge[0], RightEdge[1],
                RightEdge[2]);
  }

  // Step 3: Generate DM particle velocities, positions, masses, and type tags.

  if (Parameters->InitializeParticles) {
    // Compute required size and allocate field

    std::int64_t npart64 = 1;
    size = 1;

    for (dim = 0; dim < Parameters->Rank; dim++) {
      size *= static_cast<std::size_t>(Parameters->ParticleDims[dim] + ((dim == 0) ? 2 : 0));
      npart64 *= static_cast<std::int64_t>(Parameters->ParticleDims[dim]);
      enzo::print(stderr, "PARTICLEDIMS {} are {}\n", dim, Parameters->ParticleDims[dim]);
    }
    if (npart64 > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
      enzo::print(stderr, "GenerateRealization: NumberOfParticles ({}) exceeds 32-bit int max.\n",
                  npart64);
      exit(EXIT_FAILURE);
    }
    NumberOfParticles = static_cast<int>(npart64);

#ifdef RH_M
    big = ((std::int64_t)(size)) * ((std::int64_t)(sizeof(FLOAT)));
    enzo::print("Allocate {} bytes ({}) for ParticleField\n", big, size);
#endif

    if ((ParticleField = new FLOAT[size]) == NULL) {
      enzo::print(stderr, "GenerateRealization: malloc failure ({}).\n", size);
      exit(EXIT_FAILURE);
    }

    // Step 3a: Compute nested subgrid exclusion indices when SubGridParameters is set.

    int SubStart[3], SubEnd[3], ParticlesRemoved = 1, Shift[3];

    if (SubGridParameters) {
      for (dim = 0; dim < Parameters->Rank; dim++) {
        enzo::print("Parameters->MaxDims[dim] = {}  SubGridParameters->MaxDims[dim] = {}\n",
                    Parameters->MaxDims[dim], SubGridParameters->MaxDims[dim]);
      }
    }

    if (SubGridParameters) {
      for (dim = 0; dim < Parameters->Rank; dim++) {
        if (Parameters->MaxDims[dim] != SubGridParameters->MaxDims[dim]) {
          enzo::print(stderr, "SubGridParameter MaxDims must match.\n");
          exit(EXIT_FAILURE);
        }
        if (SubGridParameters->StartIndex[dim] % Parameters->ParticleRefinement != 0) {
          enzo::print(stderr, "SubGrid StartIndex must be divisible by refinement.\n");
          exit(EXIT_FAILURE);
        }

        // If this is the top grid, the corner is shifted if recentering

        if (Parameters->MaxDims[dim] ==
                Parameters->ParticleDims[dim] * Parameters->ParticleRefinement &&
            Parameters->NewCenter[dim] != INT_UNDEFINED)
          Shift[dim] = Parameters->NewCenter[dim] - (Parameters->MaxDims[dim] / 2 - 1);
        else
          Shift[dim] = 0;

        enzo::print("Shift[{}] = {}\n", dim, Shift[dim]);

        // Compute start and end indices subgrid region

        SubStart[dim] =
            ((SubGridParameters->StartIndex[dim] - Parameters->StartIndex[dim] - Shift[dim]) %
             Parameters->MaxDims[dim]) /
            Parameters->ParticleRefinement;

        MaxDimsThisLevel[dim] = Parameters->MaxDims[dim] / Parameters->ParticleRefinement;

        SubStart[dim] = (SubStart[dim] + MaxDimsThisLevel[dim]) % MaxDimsThisLevel[dim];

        SubEnd[dim] =
            ((SubGridParameters->StartIndex[dim] - Parameters->StartIndex[dim] +
              SubGridParameters->ParticleDims[dim] * SubGridParameters->ParticleRefinement -
              Shift[dim]) %
             Parameters->MaxDims[dim]) /
                Parameters->ParticleRefinement -
            1;

        SubEnd[dim] = (SubEnd[dim] + MaxDimsThisLevel[dim]) % MaxDimsThisLevel[dim];

        ParticlesRemoved *= SubEnd[dim] - SubStart[dim] + 1;

      }  // end: loop over dims

      NumberOfParticles -= ParticlesRemoved;

      if (debug)
        enzo::print("Removing Particle Region = {} {} {} -> {} {} {}\n", SubStart[0], SubStart[1],
                    SubStart[2], SubEnd[0], SubEnd[1], SubEnd[2]);
    }

    if (debug)
      enzo::print("NumberOfParticles = {}\n", NumberOfParticles);

    // Step 3b: Generate velocity and Zel'dovich-displaced position per axis.

    for (dim = 0; dim < Parameters->Rank; dim++) {
      if (debug)
        enzo::print("GenerateRealization: particle dim {}.\n", dim);

      /* 1) velocities
	    -generate the displacement field (f delta_k -i vec(k)/k^2).
	    -multiply by adot to get velocity */

      GenerateField(Parameters->Rank, Parameters->ParticleDims, Parameters->MaxDims,
                    Parameters->WaveNumberCutoff, ParticleField, 1 + dim, Parameters->NewCenter,
                    Parameters->ParticleRefinement, Parameters->StartIndex,
                    Parameters->RandomNumberGenerator, 1);

      Temp = ayed * GrowthFunction;

      for (std::size_t idx = 0; idx < size; idx++)
        ParticleField[idx] *= Temp;

      /* Remove subgrid particles if necessary (using temp field),
         and write out field. */

#ifdef RH_M
      if (SubGridParameters) {
        big = ((std::int64_t)(size) * (std::int64_t)(sizeof(FLOAT)));
        enzo::print("Allocate {} bytes for TempField\n", big);
      }
#endif

      if (SubGridParameters) {
        FLOAT *TempField = new FLOAT[size];
        RemoveSubGridParticles(ParticleField, TempField, Parameters->ParticleDims, SubStart,
                               SubEnd);
        WriteField(1, &NumberOfParticles, TempField, Parameters->ParticleVelocityName, dim, 3,
                   Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                   Parameters->RootGridDims);
        delete[] TempField;
      } else
        WriteField(1, &NumberOfParticles, ParticleField, Parameters->ParticleVelocityName, dim, 3,
                   Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                   Parameters->RootGridDims);

      /* 2) Make the position field by converting velocity to displacement
	    and adding the initial position. */

      Temp = 1.0 / ayed;

      for (std::size_t idx = 0; idx < size; idx++)
        ParticleField[idx] *= Temp;

      //      ParticleOffset = (Parameters->ParticleRefinement ==
      //			  Parameters->GridRefinement       ) ? 0.5 : 0.0;

      ParticleOffset = 0.5;

#ifdef SHIFT_FOR_LARS
      ParticleOffset = 1.0;
#endif /* SHIFT_FOR_LARS */

      if (debug)
        enzo::print("ParticleOffset = {:g}\n", ParticleOffset);

      // Add periodic-wrapped unperturbed grid coordinates to the displacement field.
      for (k = 0; k < Parameters->ParticleDims[2]; k++)
        for (j = 0; j < Parameters->ParticleDims[1]; j++) {
          index = (k * Parameters->ParticleDims[1] + j) * Parameters->ParticleDims[0];
          Temp = FLOAT(Parameters->ParticleRefinement) / FLOAT(Parameters->MaxDims[dim]);
          if (dim == 0)
            for (i = 0; i < Parameters->ParticleDims[0]; i++)
              ParticleField[index + i] += LeftEdge[dim] + (FLOAT(i) + ParticleOffset) * Temp;
          if (dim == 1)
            for (i = 0; i < Parameters->ParticleDims[0]; i++)
              ParticleField[index + i] += LeftEdge[dim] + (FLOAT(j) + ParticleOffset) * Temp;
          if (dim == 2)
            for (i = 0; i < Parameters->ParticleDims[0]; i++)
              ParticleField[index + i] += LeftEdge[dim] + (FLOAT(k) + ParticleOffset) * Temp;
          for (i = 0; i < Parameters->ParticleDims[0]; i++) {
            if (ParticleField[index + i] < 0.0)
              ParticleField[index + i] += 1.0;
            if (ParticleField[index + i] >= 1.0)
              ParticleField[index + i] -= 1.0;
          }
        }

      /* Remove subgrid particles if necessary (using temp field),
         and write out field. */

#ifdef RH_M
      if (SubGridParameters) {
        big = ((std::int64_t)(size) * (std::int64_t)(sizeof(FLOAT)));
        enzo::print("Allocate {} bytes for TempField\n", big);
      }
#endif

      if (SubGridParameters) {
        FLOAT *TempField = new FLOAT[size];
        RemoveSubGridParticles(ParticleField, TempField, Parameters->ParticleDims, SubStart,
                               SubEnd);
        WriteField(1, &NumberOfParticles, TempField, Parameters->ParticlePositionName, dim, 3,
                   Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                   Parameters->RootGridDims);
        delete[] TempField;
      } else
        WriteField(1, &NumberOfParticles, ParticleField, Parameters->ParticlePositionName, dim, 3,
                   Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                   Parameters->RootGridDims);

    }  // end: loop over dims

    // Step 3c: Compute and write uniform dark matter particle masses.

    if (Parameters->ParticleMassName != NULL) {
      FLOAT ParticleMass = (OmegaMatterNow - OmegaBaryonNow) / OmegaMatterNow;
      for (dim = 0; dim < Parameters->Rank; dim++)
        ParticleMass *= Parameters->ParticleRefinement / Parameters->GridRefinement;
      for (i = 0; i < NumberOfParticles; i++)
        ParticleField[i] = ParticleMass;
      WriteField(1, &NumberOfParticles, ParticleField, Parameters->ParticleMassName, 0, 1,
                 Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                 Parameters->RootGridDims);
    }

    // Free field

    delete[] ParticleField;

    // Step 3d: Allocate and write default dark matter particle type tags.

    if ((ParticleTypeField = new int[size]) == NULL) {
      enzo::print(stderr, "GenerateRealization: malloc failure ({}).\n", size);
      exit(EXIT_FAILURE);
    }

    if (Parameters->ParticleTypeName != NULL) {
      for (i = 0; i < NumberOfParticles; i++)
        ParticleTypeField[i] = PARTICLE_TYPE_DARK_MATTER;

      //  BOGUS PARTICLE ASSIGNMENT FOR TESTING ONLY!!!!
      //      for (i = 0; i < NumberOfParticles; i = i + 9)
      //        ParticleTypeField[i] = PARTICLE_TYPE_TRACER;

      WriteIntField(1, &NumberOfParticles, ParticleTypeField, Parameters->ParticleTypeName, 0, 1,
                    Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                    Parameters->RootGridDims);
    }

    // Free field

    delete[] ParticleTypeField;

  }  // end: if (InitializeParticles)

  // Step 4: Generate baryon grid density and velocity components.

  if (Parameters->InitializeGrids) {
    // Compute required size and allocate field

    size = 1;

    for (dim = 0; dim < Parameters->Rank; dim++)
      size *= static_cast<std::size_t>(Parameters->GridDims[dim] + ((dim == 0) ? 2 : 0));

#ifdef RH_M
    big = ((std::int64_t)(size) * (std::int64_t)(sizeof(FLOAT)));
    enzo::print("Allocate {} bytes for GridField\n", big);
#endif

    if ((GridField = new FLOAT[size]) == NULL) {
      enzo::print(stderr, "GenerateRealization: malloc failure ({}).\n", size);
      exit(EXIT_FAILURE);
    }

    // Step 4a: Generate baryon density field (1 + delta) * (OmegaBaryon / OmegaMatter).

    if (debug)
      enzo::print("Generating grid densities.\n");
    GenerateField(Parameters->Rank, Parameters->GridDims, Parameters->MaxDims,
                  Parameters->WaveNumberCutoff, GridField, 0, Parameters->NewCenter,
                  Parameters->GridRefinement, Parameters->StartIndex,
                  Parameters->RandomNumberGenerator, 2);

    Temp = OmegaBaryonNow / OmegaMatterNow;
    for (std::size_t idx = 0; idx < size; idx++)
      GridField[idx] = enzo::max(GridField[idx] + 1.0, 0.1) * Temp;

    WriteField(Parameters->Rank, Parameters->GridDims, GridField, Parameters->GridDensityName, 0, 1,
               Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
               Parameters->RootGridDims);

    if (dump_ok)
      enzo::print(dumpfile, "Density, size={}\n", size);
    if (dump_ok)
      fcol(GridField, size, 8, dumpfile);

    // Step 4b: Generate baryon velocity components along each active axis.

    for (dim = 0; dim < Parameters->Rank; dim++) {
      if (debug)
        enzo::print("GenerateRealization: grid velocity dim {}.\n", dim);

      /* 1) velocities
	    -generate the displacement field (f delta_k -i vec(k)/k^2).
	    -multiply adot to get velocity */

      GenerateField(Parameters->Rank, Parameters->GridDims, Parameters->MaxDims,
                    Parameters->WaveNumberCutoff, GridField, 1 + dim, Parameters->NewCenter,
                    Parameters->GridRefinement, Parameters->StartIndex,
                    Parameters->RandomNumberGenerator, 2);

      Temp = ayed * GrowthFunction;

      for (std::size_t idx = 0; idx < size; idx++)
        GridField[idx] *= Temp;

      WriteField(Parameters->Rank, Parameters->GridDims, GridField, Parameters->GridVelocityName,
                 dim, 3, Parameters->Rank, Parameters->TopGridStart, Parameters->TopGridEnd,
                 Parameters->RootGridDims);

      if (dump_ok)
        fcol(GridField, size, 8, dumpfile);
    }
  }

  if (dump_ok)
    fclose(dumpfile);

  return SUCCESS;
}

/*
 * Copies particle field values from From to To while excising the 3D
 * inclusive index box [Start, End] occupied by a nested child subgrid.
 */
void RemoveSubGridParticles(FLOAT *From, FLOAT *To, int Dims[], int Start[], int End[]) {
  int i, j, k, findex = 0, tindex = 0;

  for (k = 0; k < Dims[2]; k++)
    for (j = 0; j < Dims[1]; j++)
      for (i = 0; i < Dims[0]; i++, findex++)
        if (k < Start[2] || k > End[2] || j < Start[1] || j > End[1] || i < Start[0] || i > End[0])
          To[tindex++] = From[findex];
}
