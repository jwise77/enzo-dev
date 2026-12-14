/***********************************************************************
/
/  GRID CLASS (MOVE ALL PARTICLES FROM SPECIFIED GRID TO THIS GRID)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  May, 2009 by John Wise
/                Move particles to "empty" grid on the processor local
/                to the subgrid.  This distributes memory usage during
/                RebuildHierarchy in simulations with nested grids.
/
/  PURPOSE:
/
/    NOTE: We assume all the from grids are at the same level!
/
************************************************************************/

//

#include <stdio.h>
#include <math.h>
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
#include "ActiveParticle.h"

Eint grid::MoveAllParticles(Eint NumberOfGrids, grid *FromGrid[]) {
  if (NumberOfGrids < 1) {
    ENZO_VFAIL("NumberOfGrids({}) must be > 0.\n", NumberOfGrids)
  }

  /* Determine total number of local particles. */

  Eint NumberOfSubgridParticles = 0;
  Eint NumberOfSubgridActiveParticles = 0;
  Eint TotalNumberOfParticles = NumberOfParticles;
  Eint TotalNumberOfActiveParticles = NumberOfActiveParticles;
  Eint i, j, grid, dim, *Type = NULL;
  PINT *Number = NULL;

  for (grid = 0; grid < NumberOfGrids; grid++)
    if (MyProcessorNumber == FromGrid[grid]->ProcessorNumber) {
      NumberOfSubgridParticles += FromGrid[grid]->NumberOfParticles;
      NumberOfSubgridActiveParticles += FromGrid[grid]->NumberOfActiveParticles;
    }
  if (NumberOfSubgridParticles + NumberOfSubgridActiveParticles == 0)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  for (grid = 0; grid < NumberOfGrids; grid++) {
    if (MyProcessorNumber == FromGrid[grid]->ProcessorNumber &&
        FromGrid[grid]->NumberOfParticles > 0) {
      FromGrid[grid]->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    }
  }

  TotalNumberOfParticles += NumberOfSubgridParticles;
  TotalNumberOfActiveParticles += NumberOfSubgridActiveParticles;

  /* Debugging info. */

  if (debug1)
    enzo::print("MoveAllParticles: {},{} (before: ThisGrid = {},{}).\n", TotalNumberOfParticles,
                TotalNumberOfActiveParticles, NumberOfParticles, NumberOfActiveParticles);

  /* Allocate space for the particles. */

  FLOAT *Position[MAX_DIMENSION] = {NULL};
  Real *Velocity[MAX_DIMENSION] = {NULL}, *Mass = NULL,
       *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};

  Mass = new Real[TotalNumberOfParticles];
  Number = new PINT[TotalNumberOfParticles];
  Type = new Eint[TotalNumberOfParticles];
  for (Eint dim = 0; dim < GridRank; dim++) {
    Position[dim] = new FLOAT[TotalNumberOfParticles];
    Velocity[dim] = new Real[TotalNumberOfParticles];
  }
  for (Eint i = 0; i < NumberOfParticleAttributes; i++)
    Attribute[i] = new Real[TotalNumberOfParticles];

  if (GridRank > 0 && Velocity[GridRank - 1] == NULL) {
    ENZO_FAIL("malloc error (out of memory?)\n");
  }

  /* Compute the decrease in mass for particles moving to this grid
     (We assume here all grids are from the same level). */

  Real RefinementFactors[MAX_DIMENSION];
  this->ComputeRefinementFactorsFloat(FromGrid[0], RefinementFactors);
  Real MassDecrease = 1.0;
  for (dim = 0; dim < GridRank; dim++)
    MassDecrease *= RefinementFactors[dim];
  MassDecrease = 1.0 / MassDecrease;

  /* Copy this grid's particles and all FromGrids' particles in one OpenMP region
     (using prefix-sum offsets to eliminate repeated per-subgrid forks). */

  std::vector<Eint> from_offsets(NumberOfGrids + 1, NumberOfParticles);
  for (grid = 0; grid < NumberOfGrids; grid++) {
    from_offsets[grid + 1] = from_offsets[grid] + FromGrid[grid]->NumberOfParticles;
  }

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const bool par_move =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && TotalNumberOfParticles >= 4096);
#ifdef _OPENMP
#pragma omp parallel if (par_move) private(dim, j)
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
      for (dim = 0; dim < GridRank; dim++) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (Eint pi = 0; pi < NumberOfParticles; pi++) {
          Position[dim][pi] = ParticlePosition[dim][pi];
          Velocity[dim][pi] = ParticleVelocity[dim][pi];
        }
      }
      for (j = 0; j < NumberOfParticleAttributes; j++) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (Eint pi = 0; pi < NumberOfParticles; pi++)
          Attribute[j][pi] = ParticleAttribute[j][pi];
      }
    }

    if (NumberOfGrids > 1 && NumberOfSubgridParticles >= 4096) {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1) nowait
#endif
      for (Eint g = 0; g < NumberOfGrids; g++) {
        const Eint nfp = FromGrid[g]->NumberOfParticles;
        if (nfp == 0)
          continue;
        const Eint off = from_offsets[g];
        Real *src_m = FromGrid[g]->ParticleMass;
        PINT *src_n = FromGrid[g]->ParticleNumber;
        Eint *src_t = FromGrid[g]->ParticleType;
        for (Eint pi = 0; pi < nfp; pi++) {
          Mass[off + pi] = src_m[pi] * MassDecrease;
          Number[off + pi] = src_n[pi];
          Type[off + pi] = src_t[pi];
        }
        for (dim = 0; dim < GridRank; dim++) {
          FLOAT *src_p = FromGrid[g]->ParticlePosition[dim];
          Real *src_v = FromGrid[g]->ParticleVelocity[dim];
          for (Eint pi = 0; pi < nfp; pi++) {
            Position[dim][off + pi] = src_p[pi];
            Velocity[dim][off + pi] = src_v[pi];
          }
        }
        for (j = 0; j < NumberOfParticleAttributes; j++) {
          Real *src_a = FromGrid[g]->ParticleAttribute[j];
          for (Eint pi = 0; pi < nfp; pi++)
            Attribute[j][off + pi] = src_a[pi];
        }
      }
    } else {
      for (Eint g = 0; g < NumberOfGrids; g++) {
        const Eint nfp = FromGrid[g]->NumberOfParticles;
        if (nfp == 0)
          continue;
        const Eint off = from_offsets[g];
        Real *src_m = FromGrid[g]->ParticleMass;
        PINT *src_n = FromGrid[g]->ParticleNumber;
        Eint *src_t = FromGrid[g]->ParticleType;
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (Eint pi = 0; pi < nfp; pi++) {
          Mass[off + pi] = src_m[pi] * MassDecrease;
          Number[off + pi] = src_n[pi];
          Type[off + pi] = src_t[pi];
        }
        for (dim = 0; dim < GridRank; dim++) {
          FLOAT *src_p = FromGrid[g]->ParticlePosition[dim];
          Real *src_v = FromGrid[g]->ParticleVelocity[dim];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (Eint pi = 0; pi < nfp; pi++) {
            Position[dim][off + pi] = src_p[pi];
            Velocity[dim][off + pi] = src_v[pi];
          }
        }
        for (j = 0; j < NumberOfParticleAttributes; j++) {
          Real *src_a = FromGrid[g]->ParticleAttribute[j];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (Eint pi = 0; pi < nfp; pi++)
            Attribute[j][off + pi] = src_a[pi];
        }
      }
    }
  }  // END omp parallel

  /* Delete this grid's old particles and install the merged arrays. */

  this->DeleteParticles();
  this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);

  /* Set new number of particles in this grid. */

  NumberOfParticles = TotalNumberOfParticles;

  /* Delete FromGrid's particles (and set number of particles to zero). */

#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 8) schedule(static)
#endif
  for (grid = 0; grid < NumberOfGrids; grid++) {
    FromGrid[grid]->NumberOfParticles = 0;
    FromGrid[grid]->DeleteParticles();
  }

  /******************** ACTIVE PARTICLES ********************/

  ActiveParticleList<ActiveParticleType> MoveParticles(NumberOfSubgridActiveParticles);

  Eint dlevel = enzo::nint(logf(RefinementFactors[0]) / logf(RefineBy)); /* Fix by JHW */
  //int dlevel = logf(RefinementFactors[0]) / logf(RefineBy);

  for (grid = 0; grid < NumberOfGrids; grid++) {
    for (i = 0; i < FromGrid[grid]->NumberOfActiveParticles; i++) {
      FromGrid[grid]->ActiveParticles[i]->AdjustMassByFactor(MassDecrease);
      FromGrid[grid]->ActiveParticles[i]->ReduceLevel(dlevel);
      FromGrid[grid]->ActiveParticles[i]->AssignCurrentGrid(this);
      FromGrid[grid]->ActiveParticles[i]->SetGridID(this->ID);
      MoveParticles.copy_and_insert(*(FromGrid[grid]->ActiveParticles[i]));
    }
    FromGrid[grid]->DeleteActiveParticles();
  }

  this->AddActiveParticles(MoveParticles, 0, NumberOfSubgridActiveParticles);

  return SUCCESS;
}

/* Old version of MoveAllParticles : 
   might just work for less computationally intensive runs */

Eint grid::MoveAllParticlesOld(Eint NumberOfGrids, grid *FromGrid[]) {
  if (NumberOfGrids < 1) {
    enzo::print(stderr, "NumberOfGrids({}) must be > 0.\n", NumberOfGrids);
    return FAIL;
  }

  /* Determine total number of particles. */

  Eint TotalNumberOfParticles = NumberOfParticles;
  Eint i, j, grid, dim, *Type = NULL;
  PINT *Number = NULL;

  for (grid = 0; grid < NumberOfGrids; grid++)
    TotalNumberOfParticles += FromGrid[grid]->NumberOfParticles;
  if (TotalNumberOfParticles == 0)
    return SUCCESS;

  /* Debugging info. */

  if (debug)
    enzo::print("MoveAllParticles: {} (before: ThisGrid = {}).\n", TotalNumberOfParticles,
                NumberOfParticles);

  /* Allocate space for the particles. */

  FLOAT *Position[MAX_DIMENSION] = {NULL};
  Real *Velocity[MAX_DIMENSION] = {NULL}, *Mass = NULL,
       *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};

  if (MyProcessorNumber == ProcessorNumber) {
    Mass = new Real[TotalNumberOfParticles];
    Number = new PINT[TotalNumberOfParticles];
    Type = new Eint[TotalNumberOfParticles];
    for (Eint dim = 0; dim < GridRank; dim++) {
      Position[dim] = new FLOAT[TotalNumberOfParticles];
      Velocity[dim] = new Real[TotalNumberOfParticles];
    }
    for (Eint i = 0; i < NumberOfParticleAttributes; i++)
      Attribute[i] = new Real[TotalNumberOfParticles];

    if (Velocity[GridRank - 1] == NULL) {
      enzo::print(stderr, "malloc error (out of memory?)\n");
      return FAIL;
    }
  }

  /* Compute the decrease in mass for particles moving to this grid
     (We assume here all grids are from the same level). */

  Real RefinementFactors[MAX_DIMENSION];
  this->ComputeRefinementFactorsFloat(FromGrid[0], RefinementFactors);
  Real MassDecrease = 1.0;
  for (dim = 0; dim < GridRank; dim++)
    MassDecrease *= RefinementFactors[dim];
  MassDecrease = 1.0 / MassDecrease;

  /* Copy this grid's particles to the new space. */

  if (MyProcessorNumber == ProcessorNumber) {
    for (i = 0; i < NumberOfParticles; i++) {
      Mass[i] = ParticleMass[i];
      Number[i] = ParticleNumber[i];
      Type[i] = ParticleType[i];
    }
    for (dim = 0; dim < GridRank; dim++)
      for (i = 0; i < NumberOfParticles; i++) {
        Position[dim][i] = ParticlePosition[dim][i];
        Velocity[dim][i] = ParticleVelocity[dim][i];
      }
    for (j = 0; j < NumberOfParticleAttributes; j++)
      for (i = 0; i < NumberOfParticles; i++)
        Attribute[j][i] = ParticleAttribute[j][i];
  }

  /* Delete this grid's particles (now copied). */

  if (MyProcessorNumber == ProcessorNumber) {
    this->DeleteParticles();

    /* Copy new pointers into their correct position. */

    this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);
  }

  /* Copy FromGrids' particles to new space (starting at NumberOfParticles). */

  Eint Index = NumberOfParticles;
  for (grid = 0; grid < NumberOfGrids; grid++) {
    /* If on the same processor, just copy. */

    if (MyProcessorNumber == ProcessorNumber &&
        MyProcessorNumber == FromGrid[grid]->ProcessorNumber) {
      //      fprintf(stderr, "P(%" ISYM ") copying %" ISYM " particles\n", MyProcessorNumber,
      //	     FromGrid[grid]->NumberOfParticles);

      for (i = 0; i < FromGrid[grid]->NumberOfParticles; i++) {
        Mass[Index + i] = FromGrid[grid]->ParticleMass[i] * MassDecrease;
        Number[Index + i] = FromGrid[grid]->ParticleNumber[i];
        Type[Index + i] = FromGrid[grid]->ParticleType[i];
      }

      for (dim = 0; dim < GridRank; dim++)
        for (i = 0; i < FromGrid[grid]->NumberOfParticles; i++) {
          Position[dim][Index + i] = FromGrid[grid]->ParticlePosition[dim][i];
          Velocity[dim][Index + i] = FromGrid[grid]->ParticleVelocity[dim][i];
        }
      for (j = 0; j < NumberOfParticleAttributes; j++)
        for (i = 0; i < FromGrid[grid]->NumberOfParticles; i++)
          Attribute[j][Index + i] = FromGrid[grid]->ParticleAttribute[j][i];
    }

    /* Otherwise, communicate. */

    else {
      if (MyProcessorNumber == ProcessorNumber ||
          MyProcessorNumber == FromGrid[grid]->ProcessorNumber)
        if (FromGrid[grid]->CommunicationSendParticles(
                this, ProcessorNumber, 0, FromGrid[grid]->NumberOfParticles, Index) == FAIL) {
          enzo::print(stderr, "Error in grid->CommunicationSendParticles.\n");
          return FAIL;
        }

      /* Change mass, as required. */

      if (MyProcessorNumber == ProcessorNumber)
        for (i = Index; i < Index + FromGrid[grid]->NumberOfParticles; i++)
          Mass[i] *= MassDecrease;
    }

    Index += FromGrid[grid]->NumberOfParticles;

  }  // end: loop over grids.

  NumberOfParticles = TotalNumberOfParticles;

  /* Delete FromGrid's particles (and set number of particles to zero). */

  for (grid = 0; grid < NumberOfGrids; grid++) {
    FromGrid[grid]->NumberOfParticles = 0;
    if (MyProcessorNumber == FromGrid[grid]->ProcessorNumber)

      FromGrid[grid]->DeleteParticles();
  }

  return SUCCESS;
}
