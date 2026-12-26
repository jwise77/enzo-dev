/***********************************************************************
/
/  GRID CLASS (SPLIT PARTICLES INTO CHILDREN PARTICLES)
/
/  written by: Ji-hoon Kim
/  date:       October, 2009
/  modified1:  John Regan October 2013
/              Converted from Fortran to C++
/
/  PURPOSE: This routine splits particles into 13 (=12+1) children particles 
/           when requested.  See Kitsionas & Whitworth (2002) for the
/           technical details of particle splitting,  which was already 
/           implemented and used in SPH/Gadget.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <time.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"

#define NO_DEBUG_PS

void mt_init(unsigned int seed);

std::uint64_t mt_random();

/*
 * Purpose:
 *   Splits eligible parent particles within the configured refinement subvolume
 *   into 13 equal-mass particles (1 modified parent + 12 HCP children) during
 *   particle-splitting refinement.
 *
 * Physics & Discretization:
 *   Implements Kitsionas & Whitworth (2002) hexagonal close-packed (HCP)
 *   splitting: parent mass is divided by (CHILDRENPERPARENT + 1) = 13, and 12
 *   children are placed on an HCP shell of radius rad = dx * separation^iter
 *   with a deterministic random 3D Euler rotation (Marion & Thornton 1995,
 *   Eq. 11.99) seeded by ParticleSplitterRandomSeed.
 *
 * Algorithm Steps:
 *   Step 1: Stage particles on host, compute shell radius, and bound subvolume.
 *   Step 2: Filter eligible parent particles and divide parent mass by 13.
 *   Step 3: Construct 12 HCP template offsets and draw random Euler matrix.
 *   Step 4: Place rotated children, wrap periodic axes, and check domain bounds.
 *   Step 5: Copy parent mass, velocity, type, and attributes; check capacity.
 *
 * Residency & Invariants:
 *   Stages kParticles read-write on host when local; conserves total mass and
 *   linear momentum; fails if a child exits a non-periodic domain or exceeds
 *   MaximumNumberOfNewParticles.
 */
int grid::CreateChildParticles(Real dx, int NumberOfParticles, Real *ParticleMass,
                               int *ParticleType, FLOAT *ParticlePosition[],
                               Real *ParticleVelocity[], Real *ParticleAttribute[],
                               FLOAT *CellLeftEdge[], int *GridDimension,
                               int MaximumNumberOfNewParticles, int iter, int *NumberOfNewParticles)

{
  // Step 1: Stage particles on host, set HCP shell radius, and init MT RNG.
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  int partnum = 0, i = 0, child = 0, m = 0, innerchild = 0;
  int xindex = 0, yindex = 0, zindex = 0;
  Real rad = 0.0, sin60 = 0.0;
  FLOAT NewPos[3][CHILDRENPERPARENT];
  FLOAT LeftEdge[3], RightEdge[3];
  int ChildrenPerParent = CHILDRENPERPARENT, total_children = 0;
  Real alpha[3];
  Real l11 = 0.0, l12 = 0.0, l13 = 0.0;
  Real l21 = 0.0, l22 = 0.0, l23 = 0.0;
  Real l31 = 0.0, l32 = 0.0, l33 = 0.0;
  Real separation = ParticleSplitterChildrenParticleSeparation;
  int iterations = ParticleSplitterIterations;
  Real therandomfraction = 0.0;
  std::uint64_t therandominteger = 0;
  /*
   *   The distance to the children particles rad is the same for all. It is 
   *   currently set to be dx (=CellWidth), but can be changed. 
   *   (i.e. ParticleSplitterChildrenParticleSeparation = 1 by default)
   */

  rad = dx * pow(separation, double(iterations));
  //Reproducible random seed
  mt_init(((unsigned int)ParticleSplitterRandomSeed));

  FLOAT sep[3] = {0, 0, 0}, midpoint[3] = {0, 0, 0}, newsep[3] = {0, 0, 0};

  /* 
   * The following three options determine over what region 
   * particle splitting takes place. 
   * By default the splitting occurs over the entire most refined 
   * region. At times this can be too large so two further options
   * exist controlled via the parameter file. The first just selects
   * a fraction of that region centred on the centre of the most 
   * refined region.
   * The second allows the user to specify the centre of the splitting
   * and the size of the region. 
   */

  /* Default Option */
  for (i = 0; i < 3; i++) {
    LeftEdge[i] = RefineRegionLeftEdge[i];
    RightEdge[i] = RefineRegionRightEdge[i];
  }
  /* Change particle refinement region using per-axis fractions */
  if (ParticleSplitterFraction[0][iter] != 1.0 || ParticleSplitterFraction[1][iter] != 1.0 ||
      ParticleSplitterFraction[2][iter] != 1.0) {
    enzo::print(stderr, "Setting Particle Refinement using fractions.\n");
    for (i = 0; i < 3; i++) {
      sep[i] = RefineRegionRightEdge[i] - RefineRegionLeftEdge[i];
      midpoint[i] = sep[i] / 2.0 + RefineRegionLeftEdge[i];
      newsep[i] = sep[i] * ParticleSplitterFraction[i][iter] / 2.0;
      LeftEdge[i] = midpoint[i] - newsep[i];
      RightEdge[i] = midpoint[i] + newsep[i];
    }
  }
  /* Centre particle refinement region around a specific point */
  if (ParticleSplitterCenter[0] > 0.0 && ParticleSplitterCenterRegion[0][iter] > 0.0 &&
      ParticleSplitterCenterRegion[1][iter] > 0.0 && ParticleSplitterCenterRegion[2][iter] > 0.0) {
    enzo::print(stderr, "Setting Particle Refinement around point.\n");
    for (i = 0; i < 3; i++) {
      midpoint[i] = ParticleSplitterCenter[i];
      newsep[i] = ParticleSplitterCenterRegion[i][iter] / 2.0;
      LeftEdge[i] = midpoint[i] - newsep[i];
      RightEdge[i] = midpoint[i] + newsep[i];
      if (LeftEdge[i] < RefineRegionLeftEdge[i])
        LeftEdge[i] = RefineRegionLeftEdge[i];
      if (RightEdge[i] > RefineRegionRightEdge[i])
        RightEdge[i] = RefineRegionRightEdge[i];
    }
  }

#ifdef DEBUG_PS
  enzo::print(stdout, "{}: Iteration {}: midpoint = ({:f}, {:f}, {:f})\n", __FUNCTION__, iter,
              midpoint[0], midpoint[1], midpoint[2]);
  enzo::print(stdout, "{}: Iteration {}: newsep = ({:f}, {:f}, {:f})\n", __FUNCTION__, iter,
              newsep[0], newsep[1], newsep[2]);
  enzo::print(
      stdout,
      "{}: Iteration {}: Refine Particles between ({:f}, {:f}, {:f}) and ({:f}, {:f}, {:f})\n",
      __FUNCTION__, iter, LeftEdge[0], LeftEdge[1], LeftEdge[2], RightEdge[0], RightEdge[1],
      RightEdge[2]);
#endif

  /* Step 2: Loop over existing (parent) particles; implicitly assumes only DM
   * and conventional star particles (plus MUST_REFINE as of Apr 2018) split.
   */

  for (partnum = 0; partnum < NumberOfParticles; partnum++) {
    if (ParticleMass[partnum] > 0.0 &&
        (ParticleType[partnum] <= 2 || ParticleType[partnum] == PARTICLE_TYPE_MUST_REFINE)) {
      /* 
	   * Check that particle is within the most refined region.
	   * We only care about those particles. We're going to
	   * blatantly discriminate against non-refined types around 
	   * here.
	   */
      if (ParticlePosition[0][partnum] < LeftEdge[0] ||
          ParticlePosition[0][partnum] > RightEdge[0] ||
          ParticlePosition[1][partnum] < LeftEdge[1] ||
          ParticlePosition[1][partnum] > RightEdge[1] ||
          ParticlePosition[2][partnum] < LeftEdge[2] ||
          ParticlePosition[2][partnum] > RightEdge[2]) {
        //fprintf(stdout, "grid::PS: Particle outside RR - ignoring\n");
        continue;
      }

      /* If defining the refinement region strictly by split must-refine
         particles, only split particles already marked as MUST_REFINE. */
      if (ParticleSplitterMustRefineOnly && ParticleType[partnum] != PARTICLE_TYPE_MUST_REFINE) {
        continue;
      }

      /*
	   *  Compute index of the cell that the parent particle resides in.
	   */
      xindex = (int)((ParticlePosition[0][partnum] - CellLeftEdge[0][0]) / dx);
      yindex = (int)((ParticlePosition[1][partnum] - CellLeftEdge[1][0]) / dx);
      zindex = (int)((ParticlePosition[2][partnum] - CellLeftEdge[2][0]) / dx);

      if (xindex < 0 || xindex >= GridDimension[0] || yindex < 0 || yindex >= GridDimension[1] ||
          zindex < 0 || zindex >= GridDimension[2]) {
        enzo::print(stdout, "grid::PS: parent particle out of grid (C level): \n");
        enzo::print(stdout, "xind, yind, zind = {}, {}, {}\n", xindex, yindex, zindex);
        continue;
      }

      /*
	   * CREATE CHILDREN PARTICLES 
	   */
      /* First reduce the mass of the parent down to 1/(children+parent) = 1/13 */
      ParticleMass[partnum] = ParticleMass[partnum] / (Real)(ChildrenPerParent + 1.0);
      /*
       * Step 3: Positioning & Rotation - place 12 HCP children around the
       * parent at (0,0,0) with tetrahedron edge length rad: 6 in-plane (x-y),
       * 3 above at +sqrt(2/3)*rad, and 3 below at -sqrt(2/3)*rad.
       */
      sin60 = sin(pi / 3.0);
      NewPos[0][0] = rad;
      NewPos[1][0] = 0.0;
      NewPos[2][0] = 0.0;

      NewPos[0][1] = 0.5 * rad;
      NewPos[1][1] = sin60 * rad;
      NewPos[2][1] = 0.0;

      NewPos[0][2] = -0.5 * rad;
      NewPos[1][2] = sin60 * rad;
      NewPos[2][2] = 0.0;

      NewPos[0][3] = -1.0 * rad;
      NewPos[1][3] = 0.0;
      NewPos[2][3] = 0.0;

      NewPos[0][4] = -0.5 * rad;
      NewPos[1][4] = -1.0 * sin60 * rad;
      NewPos[2][4] = 0.0;

      NewPos[0][5] = 0.5 * rad;
      NewPos[1][5] = -1.0 * sin60 * rad;
      NewPos[2][5] = 0.0;

      /*
	   * Step[I-2]: 3 children above the parent plane (x-y)
	   * (the height of the tetrahedron of edge r = sqrt(2/3)*r)
	   */
      NewPos[0][6] = 0.5 * rad;
      NewPos[1][6] = 0.2887 * rad;
      NewPos[2][6] = sqrt(2.0 / 3.0) * rad;

      NewPos[0][7] = -0.5 * rad;
      NewPos[1][7] = 0.2887 * rad;
      NewPos[2][7] = sqrt(2.0 / 3.0) * rad;

      NewPos[0][8] = 0.0;
      NewPos[1][8] = -0.5774 * rad;
      NewPos[2][8] = sqrt(2.0 / 3.0) * rad;

      /*
	   * Step[I-3]: 3 children below the parent plane (x-y)
	   */
      NewPos[0][9] = 0.5 * rad;
      NewPos[1][9] = 0.2887 * rad;
      NewPos[2][9] = -1.0 * sqrt(2.0 / 3.0) * rad;

      NewPos[0][10] = -0.5 * rad;
      NewPos[1][10] = 0.2887 * rad;
      NewPos[2][10] = -1.0 * sqrt(2.0 / 3.0) * rad;

      NewPos[0][11] = 0.0;
      NewPos[1][11] = -0.5774 * rad;
      NewPos[2][11] = -1.0 * sqrt(2.0 / 3.0) * rad;

      /*
	   *  ===================================
	   *       Step II - Rotation
	   *  ===================================
	   *
	   *  Provide the particle with Euler rotation (z->x->z) to an arbitrary 
	   *  orientation.  See Eq.(11.99) of Marion & Thornton (1995)
	   *  -----------------------------------------------------------------   
	   *             lambda_11 =  cosCcosA - cosBsinAsinC
	   *             lambda_21 = -sinCcosA - cosBsinAcosC
	   *             lambda_31 =  sinBsinA
	   *             lambda_12 =  cosCsinA + cosBcosAsinC
	   *             lambda_22 = -sinCsinA + cosBcosAcosC
	   *             lambda_32 = -sinBcosA
	   *             lambda_13 =  sinCsinB
	   *             lambda_23 =  cosCsinB
	   *             lambda_33 =  cosB
           *  -----------------------------------------------------------------
	   */

      for (m = 0; m < 3; m++) {
        therandominteger = mt_random();
        therandomfraction = Real((therandominteger % 32768)) / 32768.0;
        alpha[m] = (Real)(therandomfraction * pi * 2.0);
      }

      /* 
	   * Calculate the Euler Angles
	   */
      l11 = cos(alpha[2]) * cos(alpha[0]) - cos(alpha[1]) * sin(alpha[0]) * sin(alpha[2]);
      l21 = -1.0 * sin(alpha[2]) * cos(alpha[0]) -
            1.0 * cos(alpha[1]) * sin(alpha[0]) * cos(alpha[2]);
      l31 = sin(alpha[1]) * sin(alpha[0]);

      l12 = cos(alpha[2]) * sin(alpha[0]) + cos(alpha[1]) * cos(alpha[0]) * sin(alpha[2]);
      l22 = -1.0 * sin(alpha[2]) * sin(alpha[0]) + cos(alpha[1]) * cos(alpha[0]) * cos(alpha[2]);
      l32 = -1.0 * sin(alpha[1]) * cos(alpha[0]);

      l13 = sin(alpha[2]) * sin(alpha[1]);
      l23 = cos(alpha[2]) * sin(alpha[1]);
      l33 = cos(alpha[1]);

      /*
       * Step 4: Rotate HCP template offsets by the Euler matrix, shift to the
       * parent position, and validate domain bounds (wrapping periodic axes).
       */

      for (child = total_children, innerchild = 0; child < total_children + CHILDRENPERPARENT;
           child++, innerchild++) {
        this->ParticlePosition[0][child] =
            ParticlePosition[0][partnum] + l11 * NewPos[0][innerchild] +
            l12 * NewPos[1][innerchild] + l13 * NewPos[2][innerchild];
        this->ParticlePosition[1][child] =
            ParticlePosition[1][partnum] + l21 * NewPos[0][innerchild] +
            l22 * NewPos[1][innerchild] + l23 * NewPos[2][innerchild];
        this->ParticlePosition[2][child] =
            ParticlePosition[2][partnum] + l31 * NewPos[0][innerchild] +
            l32 * NewPos[1][innerchild] + l33 * NewPos[2][innerchild];

        // Wrap periodic axes into [DomainLeftEdge, DomainRightEdge) and abort on exit.
        bool out_of_domain = false;
        for (i = 0; i < GridRank; i++) {
          if (IsDomainPeriodicAxis(i)) {
            const FLOAT domain_w = DomainRightEdge[i] - DomainLeftEdge[i];
            if (this->ParticlePosition[i][child] < DomainLeftEdge[i])
              this->ParticlePosition[i][child] += domain_w;
            else if (this->ParticlePosition[i][child] >= DomainRightEdge[i])
              this->ParticlePosition[i][child] -= domain_w;
          }
          if (this->ParticlePosition[i][child] < DomainLeftEdge[i] ||
              this->ParticlePosition[i][child] > DomainRightEdge[i]) {
            out_of_domain = true;
          }
        }
        if (out_of_domain) {
          enzo::print(stderr, "WARNING - Child kicked outside domain\n");
          enzo::print(stderr, "OldPos[{}] = ({:f} {:f} {:f})\n NewPos[{}] = ({:f} {:f} {:f})\n\n",
                      partnum, ParticlePosition[0][partnum], ParticlePosition[1][partnum],
                      ParticlePosition[2][partnum], child, this->ParticlePosition[0][child],
                      this->ParticlePosition[1][child], this->ParticlePosition[2][child]);
          enzo::print(stderr, "alpha = ({:f}, {:f}, {:f})\n", alpha[0], alpha[1], alpha[2]);
          enzo::print(stderr, "l11 = {:f}\n", l11);
          enzo::print(stderr, "l12 = {:f}\n", l12);
          enzo::print(stderr, "l13 = {:f}\n", l13);
          for (i = 0; i < 3; i++) {
            enzo::print(stderr, "NewPos[{}][{}] = {:f}\n", i, child, NewPos[0][innerchild]);
          }
          enzo::print(stderr, "l11*NewPos[0][{}] = {:f}\n", child, l11 * NewPos[0][innerchild]);
          enzo::print(stderr, "l12*NewPos[1][{}] = {:f}\n", child, l12 * NewPos[1][innerchild]);
          enzo::print(stderr, "l13*NewPos[2][{}] = {:f}\n", child, l13 * NewPos[2][innerchild]);
          enzo::print(stderr, "l21*NewPos[0][{}] = {:f}\n", child, l21 * NewPos[0][innerchild]);
          enzo::print(stderr, "l22*NewPos[1][{}] = {:f}\n", child, l22 * NewPos[1][innerchild]);
          enzo::print(stderr, "l23*NewPos[2][{}] = {:f}\n", child, l23 * NewPos[2][innerchild]);

          return FAIL;
        }

        // Step 5: Copy split mass, velocity, type, and attributes to child.
        this->ParticleMass[child] = ParticleMass[partnum];
        for (i = 0; i < 3; i++)
          this->ParticleVelocity[i][child] = ParticleVelocity[i][partnum];
        this->ParticleType[child] = ParticleType[partnum];
        // Flag that a DM particle was split (originally -99999 or 0)
        if (NumberOfParticleAttributes > 0 && ParticleType[partnum] == PARTICLE_TYPE_DARK_MATTER)
          if (ParticleAttribute[0][partnum] <= 0)
            ParticleAttribute[0][partnum] = tiny_number;
        for (i = 0; i < NumberOfParticleAttributes; i++)
          this->ParticleAttribute[i][child] = ParticleAttribute[i][partnum];
      }

      /* Loop forward by CHILDRENPERPARENT each time. */
      total_children = total_children + CHILDRENPERPARENT;

      if (total_children > MaximumNumberOfNewParticles) {
        enzo::print(stdout, "Total number of Children ({}) exceeded the maximum ({})\n",
                    total_children, MaximumNumberOfNewParticles);
        return FAIL;
      }
    }
  }
#ifdef DEBUG_PS
  if (total_children > 0)
    enzo::print(stdout,
                "Iteration {}: {} new child particles created in this grid from {} parents\n", iter,
                total_children, NumberOfParticles);
#endif

  *NumberOfNewParticles = total_children;
  return SUCCESS;
}
