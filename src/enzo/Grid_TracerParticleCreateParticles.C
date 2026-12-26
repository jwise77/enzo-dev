/***********************************************************************
/
/  GRID CLASS (CREATES TRACER PARTICLES IN GRID ACCORDING TO PARAMETERS)
/
/  written by: Greg Bryan
/  date:       April, 2004
/  modified:   Robert Harkness
/  date:       September, 2004
/
/  modified1:  Brian O'Shea
/  date:       May 2006
/              this was modified to include non-zero particle masses 
/              (necessary for MPI stuff)
/  modified2:  dcollins
/  date:       Dave Collins is immune to time.
/              reduced count of allocated particles.
/  modified3:  Brian O'Shea
/  date:       Dec. 2013
/              Now works for 1D and 2D in addition to 3D
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "particles/RankParticleStore.h"

/*
 * Purpose:
 *   Populates a uniform Cartesian lattice of massless-advecting tracer
 *   particles (PARTICLE_TYPE_TRACER) inside [LeftEdge, RightEdge] within this
 *   grid, updates global particle counts, and initializes velocities to the
 *   local baryon velocity field via TracerParticleSetVelocity().
 *
 * Units & Discretization:
 *   Positions are cell-centered at LeftEdge[d] + Spacing * (0.5 + idx) in code
 *   length units for active dimensions (0 on inactive axes in 1D/2D) and
 *   clipped to (GridLeftEdge[d], GridRightEdge[d]] in y/z and
 *   (GridLeftEdge[0], GridRightEdge[0]) in x. Assigns nominal non-zero code
 *   mass 1.0e-10 (required for MPI transfer), FLOAT_UNDEFINED attributes, and
 *   IDs from TotalParticleCount (ParallelRootGridIO == FALSE) or local index.
 *
 * Algorithm Steps:
 *   Step 1: Compute lattice dimensions and update non-local counts if needed.
 *   Step 2: Append tracers via RankParticleStore when store-backed and flush.
 *   Step 3: Standalone host-slab fallback: grow slab, fill tracers, set vel.
 *
 * Residency & Invariants:
 *   Store-backed slices append on host and flush via RankParticleStore;
 *   standalone slabs stage existing kParticles read-write on host before
 *   EnsureParticleSlabCapacity when gpu_active() is true. Returns SUCCESS.
 */
int grid::TracerParticleCreateParticles(FLOAT LeftEdge[], FLOAT RightEdge[], FLOAT Spacing,
                                        PINT &TotalParticleCount) {
  // Step 1: Compute lattice bounds and handle non-local ParallelRootGridIO == FALSE counts.
  int i, j, k, dim, NumberOfTracerParticles = 1, Dims[] = {1, 1, 1};
  int NumberToAllocate = 1, ActiveDims[] = {1, 1, 1};
  int count;

  // Compute the (maximum) number of new particles to create

  FLOAT ActiveLeft[MAX_DIMENSION], ActiveRight[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    ActiveLeft[dim] = enzo::max(GridLeftEdge[dim], LeftEdge[dim]);
    ActiveRight[dim] = enzo::min(GridRightEdge[dim], RightEdge[dim]);
    ActiveDims[dim] = enzo::nint((ActiveRight[dim] - ActiveLeft[dim]) / Spacing);
    NumberToAllocate *= ActiveDims[dim];
    Dims[dim] = enzo::nint((RightEdge[dim] - LeftEdge[dim]) / Spacing);
    NumberOfTracerParticles *= Dims[dim];
  }

  if (ParallelRootGridIO == FALSE) {
    // Exit if grid is not on this processor, but not before recording increase
    // in the number of particles, both in this grid and in the metadata

    if (MyProcessorNumber != ProcessorNumber) {
      NumberOfParticles += NumberOfTracerParticles;
      TotalParticleCount += NumberOfTracerParticles;
      return SUCCESS;
    }

  }  // not || rgio

  /*
  // Step 3: Standalone host-slab fallback for grids not backed by RankParticleStore.
  if (ProcessorNumber == MyProcessorNumber) {
    fprintf(stderr, "PX %" ISYM" NOP %" ISYM" TPC %" ISYM" NOTP %" ISYM"\n", MyProcessorNumber,
	    NumberOfParticles, TotalParticleCount, NumberOfTracerParticles);
    fprintf(stderr, "GL %" ISYM"  %12.3e  %12.3e  %12.3e\n", MyProcessorNumber,
	    GridLeftEdge[0], GridLeftEdge[1], GridLeftEdge[2]);
    fprintf(stderr, "GR %" ISYM"  %12.3e  %12.3e  %12.3e\n", MyProcessorNumber,
	    GridRightEdge[0], GridRightEdge[1], GridRightEdge[2]);
  }  // if (ProcessorNumber == MyProcessorNumber)
  */

  // Step 2: Store-backed fast path appends tracers directly into RankParticleStore.
  if (ProcessorNumber == MyProcessorNumber && this->IsStoreBackedParticleSlice()) {
    auto &store = enzo::particles::RankParticleStore::instance();
    const int base_np = NumberOfParticles;
    count = 0;
    FLOAT pos[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
    const Real zero_vel[MAX_DIMENSION] = {Real(0), Real(0), Real(0)};
    Real undef_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    for (int atr = 0; atr < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; atr++) {
      undef_attr[atr] = FLOAT_UNDEFINED;
    }
    // Emit cell-centered tracer lattice points clipped to this grid's interior.
    for (k = 0; k < Dims[2]; k++) {
      pos[2] = (GridRank > 2) ? (LeftEdge[2] + Spacing * (0.5 + k)) : FLOAT(0);
      if (((GridLeftEdge[2] < pos[2]) && (pos[2] <= GridRightEdge[2])) || GridRank < 3) {
        for (j = 0; j < Dims[1]; j++) {
          pos[1] = (GridRank > 1) ? (LeftEdge[1] + Spacing * (0.5 + j)) : FLOAT(0);
          if (((GridLeftEdge[1] < pos[1]) && (pos[1] <= GridRightEdge[1])) || GridRank < 2) {
            for (i = 0; i < Dims[0]; i++) {
              pos[0] = LeftEdge[0] + Spacing * (0.5 + i);
              if ((GridLeftEdge[0] < pos[0]) && (pos[0] < GridRightEdge[0])) {
                const PINT tid = (ParallelRootGridIO == FALSE)
                                     ? static_cast<PINT>(TotalParticleCount + count)
                                     : static_cast<PINT>(base_np + count);
                store.append_host_particle(this->GetStoreGridLevel(),
                                           this->GetParticleStoreLocalGridIdx(), pos, zero_vel,
                                           Real(1.0e-10), tid, PARTICLE_TYPE_TRACER, undef_attr);
                count++;
              }
            }
          }
        }
      }
    }
    if (ParallelRootGridIO == FALSE) {
      TotalParticleCount += NumberOfTracerParticles;
    }
    store.flush_mutations(this->GetStoreGridLevel());
    this->TracerParticleSetVelocity();
    return SUCCESS;
  }

  // Step 3: Standalone host-slab fallback for grids not backed by RankParticleStore.
  if (ProcessorNumber == MyProcessorNumber) {
    if (enzo::target::gpu_active() && NumberOfParticles > 0) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    }

    // Grow particle slab in-place while preserving existing particles.
    this->EnsureParticleSlabCapacity(NumberOfParticles + NumberToAllocate, false);

    // Fill out tracer particle information
    int index = NumberOfParticles;

    count = 0;

    FLOAT pos[MAX_DIMENSION];

    /* loop over all three dimensions and set particle positions. */

    for (k = 0; k < Dims[2]; k++) {
      if (GridRank > 2) {  // set z position
        pos[2] = LeftEdge[2] + Spacing * (0.5 + k);
      } else {  // set z position to zero if there's no z-dimension
        pos[2] = 0.0;
      }

      /* make sure that this particle is within the grid in the z-dimension, OR just keep on
	 going if this is a 1D or 2D simulation. */
      if (((GridLeftEdge[2] < pos[2]) && (pos[2] <= GridRightEdge[2])) || GridRank < 3) {
        for (j = 0; j < Dims[1]; j++) {
          if (GridRank > 1) {  // if it's a 2D or 3D run
            pos[1] = LeftEdge[1] + Spacing * (0.5 + j);
          } else {  // set y position to to zero if there's no y-dimension
            pos[1] = 0.0;
          }

          /* make sure that this particle is within the grid in the y-dimension, OR just keep
	     on going if this is a 1D simulation */
          if (((GridLeftEdge[1] < pos[1]) && (pos[1] <= GridRightEdge[1])) || GridRank < 2) {
            for (i = 0; i < Dims[0]; i++) {
              pos[0] = LeftEdge[0] + Spacing * (0.5 + i);  // always set the x-position

              if ((GridLeftEdge[0] < pos[0]) &&
                  (pos[0] < GridRightEdge[0])) {  // if you're within the grid in the x-dimension

                // keep track of number of particles we're setting!
                count++;

                // Set particle position
                for (dim = 0; dim < GridRank; dim++)
                  ParticlePosition[dim][index] = pos[dim];

                // Set particle mass and type
                ParticleMass[index] = 1.0e-10;  // BWO: particle mass set to nonzero!
                ParticleType[index] = PARTICLE_TYPE_TRACER;

                // Set particle index.  Note that there is currently a problem
                // with star particles, which may overlap this range of indexes
                // if star particles have already been created at this point.
                if (ParallelRootGridIO == FALSE) {
                  ParticleNumber[index] = TotalParticleCount + (index - NumberOfParticles);
                }

                if (ParallelRootGridIO == TRUE) {
                  ParticleNumber[index] = index;
                }

                // Set Particle attributes to FLOAT_UNDEFINED
                for (int atr = 0; atr < NumberOfParticleAttributes; atr++)
                  ParticleAttribute[atr][index] = FLOAT_UNDEFINED;

                // Update particle count index
                index++;
              }
            }  // end: loop over i
          }
        }  // end: loop over j
      }
    }  // end: loop over k

    if (ParallelRootGridIO == TRUE && debug1) {
      enzo::print(stderr, "PG {} actual count {}\n", MyProcessorNumber, count);
    }

    /* Update number of particles and set velocity (note: TracerParticleSetVelocity takes 
       care of the number of dimensions in the simulation. */
    if (ParallelRootGridIO == FALSE) {
      TotalParticleCount += NumberOfTracerParticles;
      NumberOfParticles += NumberOfTracerParticles;
      this->TracerParticleSetVelocity();
    }

    if (ParallelRootGridIO == TRUE) {
      if (MyProcessorNumber == ProcessorNumber) {
        NumberOfParticles += count;
        this->TracerParticleSetVelocity();
      }
    }

  }  // if MyProcessorNumber == ProcessorNumber

  return SUCCESS;
}
