/***********************************************************************
/
/  GRID CLASS (COPY SUBGRID PARTICLES INTO OR OUT OF GRID)
/
/  written by: Greg Bryan
/  date:       January, 1999
/  modified1:  Robert Harkness
/  date:       April, 2006
/  modified2:  May, 2009 by John Wise: modified to move subgrid particles
/
/  PURPOSE:
/
************************************************************************/

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cstdint>
#include <stdio.h>
#include <string.h>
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
#include "Hierarchy.h"

extern thread_local std::vector<Eint> *g_tsp_subgrid_cache;
extern thread_local bool g_tsp_reuse_cache;

Eint grid::TransferSubgridParticles(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                                    Eint StartIndex, Eint EndIndex, particle_data *&List,
                                    bool KeepLocal, bool ParticlesAreLocal, Eint CopyDirection,
                                    Eint IncludeGhostZones, Eint CountOnly) {
  Eint ParticleCounter = 0;
  if (CopyDirection == COPY_OUT && CountOnly == FALSE) {
    for (Eint i = 0; i < NumberOfProcessors; i++)
      ParticleCounter += NumberToMove[i];
  }
  return this->TransferSubgridParticles(Subgrids, NumberOfSubgrids, NumberToMove, ParticleCounter,
                                        StartIndex, EndIndex, List, KeepLocal, ParticlesAreLocal,
                                        CopyDirection, IncludeGhostZones, CountOnly);
}

extern thread_local std::vector<Eint> *g_tsp_subgrid_cache;
extern thread_local bool g_tsp_reuse_cache;

Eint grid::TransferSubgridParticles(grid *Subgrids[], Eint NumberOfSubgrids, Eint *&NumberToMove,
                                    Eint &ParticleCounter, Eint StartIndex, Eint EndIndex,
                                    particle_data *&List, bool KeepLocal, bool ParticlesAreLocal,
                                    Eint CopyDirection, Eint IncludeGhostZones, Eint CountOnly) {
  /* Declarations. */

  Eint i, j, dim, proc;

  /* ----------------------------------------------------------------- */
  /* Copy particle out of grid. */

  if (CopyDirection == COPY_OUT) {
    /* If particles aren't distributed over several processors, exit
       if this isn't the host processor. */

    if (ParticlesAreLocal && MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

    /* If there are no particles to move, we're done. */

    if (NumberOfParticles == 0) {
      // Only delete the subgrid field in the call when we actually
      // move the particles.  The active particle routine analog needs
      // this field.
      if (CountOnly == FALSE) {
        this->FreeBaryonFieldSlot(NumberOfBaryonFields);
      }
      return SUCCESS;
    }

    this->RequireOnHost(enzo::target::kParticles, CountOnly ? enzo::target::AccessMode::kReadOnly
                                                            : enzo::target::AccessMode::kReadWrite);

    /* Count the number of particles already moved */

    Eint PreviousTotalToMove = 0;
    for (i = 0; i < NumberOfProcessors; i++)
      PreviousTotalToMove += NumberToMove[i];

    /* Set boundaries (with and without ghost zones) */

    Eint StartIndex[] = {1, 1, 1}, EndIndex[] = {1, 1, 1};
    if (IncludeGhostZones)
      for (dim = 0; dim < GridRank; dim++) {
        StartIndex[dim] = 0;
        EndIndex[dim] = GridDimension[dim] - 1;
      }
    else
      for (dim = 0; dim < GridRank; dim++) {
        StartIndex[dim] = GridStartIndex[dim];
        EndIndex[dim] = GridEndIndex[dim];
      }

    /* Count particles to move (reuse Pass-1 cached subgrid[] in Pass 2 when available). */

    thread_local std::vector<Eint> subgrid_vec;
    std::vector<Eint> *sg_storage =
        (g_tsp_subgrid_cache != NULL) ? g_tsp_subgrid_cache : &subgrid_vec;
    const bool reuse_cached = (g_tsp_subgrid_cache != NULL && g_tsp_reuse_cache &&
                               static_cast<Eint>(sg_storage->size()) >= NumberOfParticles);
    if (!reuse_cached && static_cast<Eint>(sg_storage->size()) < NumberOfParticles)
      sg_storage->resize(NumberOfParticles);
    Eint *subgrid = sg_storage->data();

    const int inner_nt = enzo_omp::inner_threads();
    const bool par_particles =
        (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 4096);
    Eint bad_subgrid = -2;
    const Real *subgrid_field = BaryonField[NumberOfBaryonFields];
    const FLOAT cle0 = CellLeftEdge[0][0];
    const FLOAT cle1 = (GridRank > 1) ? CellLeftEdge[1][0] : FLOAT(0);
    const FLOAT cle2 = (GridRank > 2) ? CellLeftEdge[2][0] : FLOAT(0);
    const FLOAT inv_cw0 = FLOAT(1.0) / CellWidth[0][0];
    const FLOAT inv_cw1 = (GridRank > 1) ? (FLOAT(1.0) / CellWidth[1][0]) : FLOAT(0);
    const FLOAT inv_cw2 = (GridRank > 2) ? (FLOAT(1.0) / CellWidth[2][0]) : FLOAT(0);
    const Eint gd0 = GridDimension[0];
    const Eint gd1 = GridDimension[1];

    if (reuse_cached) {
      if (!par_particles) {
        if (KeepLocal) {
          Eint cnt_loc = 0;
          for (i = 0; i < NumberOfParticles; i++)
            if (subgrid[i] >= 0)
              cnt_loc++;
          NumberToMove[MyProcessorNumber] += cnt_loc;
        } else {
          for (i = 0; i < NumberOfParticles; i++) {
            const Eint sg = subgrid[i];
            if (sg >= 0)
              NumberToMove[Subgrids[sg]->ReturnProcessorNumber()]++;
          }
        }
      } else if (KeepLocal) {
        Eint cnt_loc = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : cnt_loc) schedule(static)
#endif
        for (Eint pi = 0; pi < NumberOfParticles; pi++)
          if (subgrid[pi] >= 0)
            cnt_loc++;
        NumberToMove[MyProcessorNumber] += cnt_loc;
      } else {
        std::vector<Eint> thread_counts(static_cast<std::size_t>(inner_nt) * NumberOfProcessors, 0);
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
          const Eint istart =
              static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
          const Eint iend =
              static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
          Eint *my_counts =
              thread_counts.data() + static_cast<std::size_t>(tid) * NumberOfProcessors;
          for (Eint pi = istart; pi < iend; pi++) {
            const Eint sg = subgrid[pi];
            if (sg >= 0)
              my_counts[Subgrids[sg]->ReturnProcessorNumber()]++;
          }
        }
        for (int t = 0; t < inner_nt; t++) {
          const Eint *tc = thread_counts.data() + static_cast<std::size_t>(t) * NumberOfProcessors;
          for (Eint p = 0; p < NumberOfProcessors; p++)
            NumberToMove[p] += tc[p];
        }
      }
    } else if (!par_particles) {
      for (i = 0; i < NumberOfParticles; i++) {
        Eint i0 = Eint((ParticlePosition[0][i] - cle0) * inv_cw0);
        Eint j0 = (GridRank > 1) ? Eint((ParticlePosition[1][i] - cle1) * inv_cw1) : 0;
        Eint k0 = (GridRank > 2) ? Eint((ParticlePosition[2][i] - cle2) * inv_cw2) : 0;

        i0 = enzo::max(enzo::min(EndIndex[0], i0), StartIndex[0]);
        j0 = enzo::max(enzo::min(EndIndex[1], j0), StartIndex[1]);
        k0 = enzo::max(enzo::min(EndIndex[2], k0), StartIndex[2]);

        const Eint index = (k0 * gd1 + j0) * gd0 + i0;
        const Eint sg = enzo::nint(subgrid_field[index]) - 1;
        subgrid[i] = sg;
        if (sg < -1 || sg > NumberOfSubgrids - 1) {
          bad_subgrid = sg;
          break;
        }
        if (sg >= 0) {
          proc = KeepLocal ? MyProcessorNumber : Subgrids[sg]->ReturnProcessorNumber();
          NumberToMove[proc]++;
        }
      }
    } else {
      std::vector<Eint> thread_counts(static_cast<std::size_t>(inner_nt) * NumberOfProcessors, 0);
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
        const Eint istart =
            static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
        const Eint iend =
            static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
        Eint *my_counts = thread_counts.data() + static_cast<std::size_t>(tid) * NumberOfProcessors;
        Eint local_bad = -2;
        for (Eint pi = istart; pi < iend; pi++) {
          Eint i0 = Eint((ParticlePosition[0][pi] - cle0) * inv_cw0);
          Eint j0 = (GridRank > 1) ? Eint((ParticlePosition[1][pi] - cle1) * inv_cw1) : 0;
          Eint k0 = (GridRank > 2) ? Eint((ParticlePosition[2][pi] - cle2) * inv_cw2) : 0;

          i0 = enzo::max(enzo::min(EndIndex[0], i0), StartIndex[0]);
          j0 = enzo::max(enzo::min(EndIndex[1], j0), StartIndex[1]);
          k0 = enzo::max(enzo::min(EndIndex[2], k0), StartIndex[2]);

          const Eint index = (k0 * gd1 + j0) * gd0 + i0;
          const Eint sg = enzo::nint(subgrid_field[index]) - 1;
          subgrid[pi] = sg;
          if (sg < -1 || sg > NumberOfSubgrids - 1) {
            local_bad = sg;
            break;
          }
          if (sg >= 0) {
            const Eint p = KeepLocal ? MyProcessorNumber : Subgrids[sg]->ReturnProcessorNumber();
            my_counts[p]++;
          }
        }
        if (local_bad != -2) {
#ifdef _OPENMP
#pragma omp critical(tsp_bad_subgrid)
#endif
          {
            if (bad_subgrid == -2)
              bad_subgrid = local_bad;
          }
        }
      }
      if (bad_subgrid == -2) {
        for (int t = 0; t < inner_nt; t++) {
          const Eint *tc = thread_counts.data() + static_cast<std::size_t>(t) * NumberOfProcessors;
          for (Eint p = 0; p < NumberOfProcessors; p++)
            NumberToMove[p] += tc[p];
        }
      }
    }

    if (bad_subgrid != -2) {
      ENZO_VFAIL("particle subgrid ({}/{}) out of range\n", bad_subgrid, NumberOfSubgrids)
    }

    if (CountOnly == TRUE) {
      return SUCCESS;
    }

    Eint TotalToMove = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++)
      TotalToMove += NumberToMove[proc];

    if (TotalToMove > PreviousTotalToMove) {
      /* Compute the increase in mass for particles moving to the subgrid. */

      Real RefinementFactors[MAX_DIMENSION], MassIncrease = 1.0;
      this->ComputeRefinementFactorsFloat(Subgrids[0], RefinementFactors);
      for (dim = 0; dim < GridRank; dim++)
        MassIncrease *= RefinementFactors[dim];

      /* Move particles (mark those moved by setting mass = FLOAT_UNDEFINED).
         Reserve this grid's contiguous output range atomically so the copy loop
         executes lock-free across OpenMP threads. */

      const Eint GridMovedCount = TotalToMove - PreviousTotalToMove;
      Eint OutStart = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
      {
        OutStart = ParticleCounter;
        ParticleCounter += GridMovedCount;
      }

      if (!par_particles) {
        Eint n1 = OutStart;
        for (i = 0; i < NumberOfParticles; i++) {
          if (subgrid[i] >= 0) {
            if (KeepLocal)
              proc = MyProcessorNumber;
            else
              proc = Subgrids[subgrid[i]]->ReturnProcessorNumber();
            for (dim = 0; dim < GridRank; dim++) {
              List[n1].pos[dim] = ParticlePosition[dim][i];
              List[n1].vel[dim] = ParticleVelocity[dim][i];
            }
            List[n1].mass = ParticleMass[i] * MassIncrease;
            List[n1].id = ParticleNumber[i];
            List[n1].type = ParticleType[i];
            for (j = 0; j < NumberOfParticleAttributes; j++)
              List[n1].attribute[j] = ParticleAttribute[j][i];
            List[n1].grid = subgrid[i];
            List[n1].proc = proc;
            ParticleMass[i] = FLOAT_UNDEFINED;
            n1++;
          }
        }
      } else {
        std::vector<Eint> chunk_off(static_cast<std::size_t>(inner_nt) + 1, 0);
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
          const Eint istart =
              static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
          const Eint iend =
              static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
          Eint cnt = 0;
          for (Eint pi = istart; pi < iend; pi++)
            if (subgrid[pi] >= 0)
              cnt++;
          chunk_off[tid + 1] = cnt;
#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
          {
            chunk_off[0] = OutStart;
            for (int t = 0; t < nt; t++)
              chunk_off[t + 1] += chunk_off[t];
          }
          Eint n1 = chunk_off[tid];
          for (Eint pi = istart; pi < iend; pi++) {
            const Eint sg = subgrid[pi];
            if (sg >= 0) {
              const Eint p = KeepLocal ? MyProcessorNumber : Subgrids[sg]->ReturnProcessorNumber();
              for (Eint d = 0; d < GridRank; d++) {
                List[n1].pos[d] = ParticlePosition[d][pi];
                List[n1].vel[d] = ParticleVelocity[d][pi];
              }
              List[n1].mass = ParticleMass[pi] * MassIncrease;
              List[n1].id = ParticleNumber[pi];
              List[n1].type = ParticleType[pi];
              for (Eint a = 0; a < NumberOfParticleAttributes; a++)
                List[n1].attribute[a] = ParticleAttribute[a][pi];
              List[n1].grid = sg;
              List[n1].proc = p;
              ParticleMass[pi] = FLOAT_UNDEFINED;
              n1++;
            }
          }
        }
      }

      if (TotalToMove != PreviousTotalToMove)
        this->CleanUpMovedParticles();

    }  // ENDIF particles to move

    this->FreeBaryonFieldSlot(NumberOfBaryonFields);

  }  // end: if (COPY_OUT)

  /* ----------------------------------------------------------------- */
  /* Copy particle back into grid. */

  else {
    /* If particles aren't distributed over several processors, exit
       if this isn't the host processor. */

    if (ParticlesAreLocal && MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

    if (NumberOfParticles > 0) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    }

    /* Count up total number. */

    Eint TotalNumberOfParticles;
    Eint NumberOfNewParticles = EndIndex - StartIndex;

    TotalNumberOfParticles = NumberOfParticles + NumberOfNewParticles;

    /* Allocate space for the particles. */

    FLOAT *Position[MAX_DIMENSION] = {NULL};
    Real *Velocity[MAX_DIMENSION] = {NULL}, *Mass = NULL,
         *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};
    PINT *Number = NULL;
    Eint *Type = NULL;

    if (TotalNumberOfParticles > 0) {
      Mass = new Real[TotalNumberOfParticles];
      Number = new PINT[TotalNumberOfParticles];
      Type = new Eint[TotalNumberOfParticles];
      for (dim = 0; dim < GridRank; dim++) {
        Position[dim] = new FLOAT[TotalNumberOfParticles];
        Velocity[dim] = new Real[TotalNumberOfParticles];
      }
      for (i = 0; i < NumberOfParticleAttributes; i++)
        Attribute[i] = new Real[TotalNumberOfParticles];

      if (Velocity[GridRank - 1] == NULL && TotalNumberOfParticles != 0) {
        enzo::print(stderr, "malloc error (out of memory?)\n");
        ENZO_FAIL("Error in Grid_TransferSubgridParticles.C");
      }

      /* Copy this grid's particles and new particles to the new space. */

      [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
      [[maybe_unused]] const bool par_in =
          (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && TotalNumberOfParticles >= 4096);
#ifdef _OPENMP
#pragma omp parallel if (par_in)
#endif
      {
        if (NumberOfParticles > 0) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (Eint pi = 0; pi < NumberOfParticles; pi++) {
            Mass[pi] = ParticleMass[pi];
            Number[pi] = ParticleNumber[pi];
            Type[pi] = ParticleType[pi];
          }
          for (Eint d = 0; d < GridRank; d++) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
            for (Eint pi = 0; pi < NumberOfParticles; pi++) {
              Position[d][pi] = ParticlePosition[d][pi];
              Velocity[d][pi] = ParticleVelocity[d][pi];
            }
          }
          for (Eint a = 0; a < NumberOfParticleAttributes; a++) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
            for (Eint pi = 0; pi < NumberOfParticles; pi++)
              Attribute[a][pi] = ParticleAttribute[a][pi];
          }
        }

        if (NumberOfNewParticles > 0) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (Eint k = 0; k < NumberOfNewParticles; k++) {
            const Eint src = StartIndex + k;
            const Eint dst = NumberOfParticles + k;
            Mass[dst] = List[src].mass;
            Number[dst] = List[src].id;
            Type[dst] = List[src].type;
            for (Eint d = 0; d < GridRank; d++) {
              Position[d][dst] = List[src].pos[d];
              Velocity[d][dst] = List[src].vel[d];
            }
            for (Eint a = 0; a < NumberOfParticleAttributes; a++)
              Attribute[a][dst] = List[src].attribute[a];
          }
        }
      }

    }  // ENDIF TotalNumberOfParticles > 0

    /* Set new number of particles in this grid. */

    NumberOfParticles = TotalNumberOfParticles;

    /* Copy new ones into place. */

    this->DeleteParticles();
    if (TotalNumberOfParticles > 0)
      this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);

  }  // end: if (COPY_IN)

  return SUCCESS;
}
