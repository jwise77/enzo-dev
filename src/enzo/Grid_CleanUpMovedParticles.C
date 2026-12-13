/***********************************************************************
/
/  GRID CLASS (CLEAN UP THE PARTICLE LIST AFTER A MOVE)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

//

#ifdef _OPENMP
#include <omp.h>
#endif

#include <stdio.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::CleanUpMovedParticles() {
  /* If there are no particles to clean up, we're done. */

  if (NumberOfParticles == 0)
    return SUCCESS;

  Eint i, j, n, dim, NumberOfParticlesRemaining = NumberOfParticles, *Type;
  PINT *Number;
  FLOAT *Position[MAX_DIMENSION];
  Real *Velocity[MAX_DIMENSION], *Mass, *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  const int inner_nt = enzo_omp::inner_threads();
  const bool par_cleanup =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 4096);

  /* Count the number of unmoved particles. */

  if (!par_cleanup) {
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleMass[i] == FLOAT_UNDEFINED)
        NumberOfParticlesRemaining--;

    if (NumberOfParticlesRemaining == NumberOfParticles)
      return SUCCESS;

    if (NumberOfParticlesRemaining == 0) {
      this->DeleteParticles();
    } else if (NumberOfParticlesRemaining * 2 >= NumberOfParticles) {
      /* Compact in-place without reallocating 12 particle arrays. */
      j = 0;
      for (i = 0; i < NumberOfParticles; i++) {
        if (ParticleMass[i] != FLOAT_UNDEFINED) {
          if (j != i) {
            ParticleMass[j] = ParticleMass[i];
            ParticleNumber[j] = ParticleNumber[i];
            ParticleType[j] = ParticleType[i];
            for (dim = 0; dim < GridRank; dim++) {
              ParticlePosition[dim][j] = ParticlePosition[dim][i];
              ParticleVelocity[dim][j] = ParticleVelocity[dim][i];
            }
            for (n = 0; n < NumberOfParticleAttributes; n++)
              ParticleAttribute[n][j] = ParticleAttribute[n][i];
          }
          j++;
        }
      }
    } else {
      Mass = new Real[NumberOfParticlesRemaining];
      Number = new PINT[NumberOfParticlesRemaining];
      Type = new Eint[NumberOfParticlesRemaining];
      for (dim = 0; dim < GridRank; dim++) {
        Position[dim] = new FLOAT[NumberOfParticlesRemaining];
        Velocity[dim] = new Real[NumberOfParticlesRemaining];
      }
      for (i = 0; i < NumberOfParticleAttributes; i++)
        Attribute[i] = new Real[NumberOfParticlesRemaining];

      j = 0;
      for (i = 0; i < NumberOfParticles; i++)
        if (ParticleMass[i] != FLOAT_UNDEFINED) {
          Mass[j] = ParticleMass[i];
          Number[j] = ParticleNumber[i];
          Type[j] = ParticleType[i];
          for (dim = 0; dim < GridRank; dim++) {
            Position[dim][j] = ParticlePosition[dim][i];
            Velocity[dim][j] = ParticleVelocity[dim][i];
          }
          for (n = 0; n < NumberOfParticleAttributes; n++)
            Attribute[n][j] = ParticleAttribute[n][i];
          j++;
        }

      this->DeleteParticles();
      this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);
    }
  } else {
    std::vector<Eint> chunk_keep(static_cast<std::size_t>(inner_nt) + 1, 0);
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
#else
      const int tid = 0;
      const int nt = 1;
#endif
      const Eint istart = (NumberOfParticles * tid) / nt;
      const Eint iend = (NumberOfParticles * (tid + 1)) / nt;
      Eint keep = 0;
      for (Eint pi = istart; pi < iend; pi++)
        if (ParticleMass[pi] != FLOAT_UNDEFINED)
          keep++;
      chunk_keep[tid + 1] = keep;
    }
    for (int t = 0; t < inner_nt; t++)
      chunk_keep[t + 1] += chunk_keep[t];
    NumberOfParticlesRemaining = chunk_keep[inner_nt];

    if (NumberOfParticlesRemaining == NumberOfParticles)
      return SUCCESS;

    if (NumberOfParticlesRemaining == 0) {
      this->DeleteParticles();
    } else if (NumberOfParticlesRemaining * 2 >= NumberOfParticles) {
      /* Compact in-place without reallocating 12 particle arrays. */
      j = 0;
      for (i = 0; i < NumberOfParticles; i++) {
        if (ParticleMass[i] != FLOAT_UNDEFINED) {
          if (j != i) {
            ParticleMass[j] = ParticleMass[i];
            ParticleNumber[j] = ParticleNumber[i];
            ParticleType[j] = ParticleType[i];
            for (dim = 0; dim < GridRank; dim++) {
              ParticlePosition[dim][j] = ParticlePosition[dim][i];
              ParticleVelocity[dim][j] = ParticleVelocity[dim][i];
            }
            for (n = 0; n < NumberOfParticleAttributes; n++)
              ParticleAttribute[n][j] = ParticleAttribute[n][i];
          }
          j++;
        }
      }
    } else {
      Mass = new Real[NumberOfParticlesRemaining];
      Number = new PINT[NumberOfParticlesRemaining];
      Type = new Eint[NumberOfParticlesRemaining];
      for (dim = 0; dim < GridRank; dim++) {
        Position[dim] = new FLOAT[NumberOfParticlesRemaining];
        Velocity[dim] = new Real[NumberOfParticlesRemaining];
      }
      for (i = 0; i < NumberOfParticleAttributes; i++)
        Attribute[i] = new Real[NumberOfParticlesRemaining];

#ifdef _OPENMP
#pragma omp parallel
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
#else
        const int tid = 0;
        const int nt = 1;
#endif
        const Eint istart = (NumberOfParticles * tid) / nt;
        const Eint iend = (NumberOfParticles * (tid + 1)) / nt;
        Eint dst = chunk_keep[tid];
        for (Eint pi = istart; pi < iend; pi++) {
          if (ParticleMass[pi] != FLOAT_UNDEFINED) {
            Mass[dst] = ParticleMass[pi];
            Number[dst] = ParticleNumber[pi];
            Type[dst] = ParticleType[pi];
            for (Eint d = 0; d < GridRank; d++) {
              Position[d][dst] = ParticlePosition[d][pi];
              Velocity[d][dst] = ParticleVelocity[d][pi];
            }
            for (Eint a = 0; a < NumberOfParticleAttributes; a++)
              Attribute[a][dst] = ParticleAttribute[a][pi];
            dst++;
          }
        }
      }

      this->DeleteParticles();
      this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);
    }
  }

  /* Set the new number of particles. */

  NumberOfParticles = NumberOfParticlesRemaining;

  return SUCCESS;
}
