/***********************************************************************
/
/  GRID CLASS (DEPOSIT MUST-REFINE PARTICLES)
/
/  written by: Greg Bryan
/  date:       February, 1998
/  modified1:  May, 2009 by John Wise
/                Works with local particle storage in RebuildHierarchy,
/                which appropriately distributes memory usage.
/  modified2:  Sep, 2009 by Ji-hoon Kim
/                Now PARTICLE_TYPE_MBH also has the MUST_REFINE feature
/
/  PURPOSE:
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
#include "CosmologyParameters.h"
#include "EnzoCICPrimitives.h"
#include "MustRefineParticleRules.h"

/*
 * Purpose:
 *   Identifies must-refine particles on this grid, deposits a padded CIC mask,
 *   and raises ParticleMassFlaggingField above the refinement mass threshold.
 *
 * Physics & Discretization:
 *   Marks PARTICLE_TYPE_MUST_REFINE, PARTICLE_TYPE_MBH, or original zoom DM
 *   particles (ProblemType == 30, MustRefineParticlesCreateParticles == 3 or 4)
 *   satisfying ParticleMass > MustRefineParticlesMinimumMass. Deposits a
 *   1-cell (16-cell for ProblemType 106/107) padded CIC mask via cic_flag_nd,
 *   subtracts an anti-flag mask when MustRefineParticlesCreateParticles == 4,
 *   and sets ParticleMassFlaggingField = 1.001 * MinimumMassForRefinement *
 *   RefineBy^(level * Exponent) (or 0 for ProblemType == 28).
 *
 * Algorithm Steps:
 *   Step 1: Validate ParticleMassFlaggingField and stage particle/flag slabs.
 *   Step 2: Evaluate refinement rules and optional anti-rules per particle.
 *   Step 3: Deposit CIC must-refine and anti-refine masks onto FlaggingField.
 *   Step 4: Apply MustRefineMass to ParticleMassFlaggingField and clean up.
 *
 * Residency & Invariants:
 *   Stages kParticles read-only on host; manages temporary FlaggingField via
 *   AllocateFlaggingSlab/ReleaseFlaggingSlab unless KeepFlaggingField is true.
 *   Returns NumberOfFlaggedCells, or -1 if ParticleMassFlaggingField is NULL.
 */
int grid::DepositMustRefineParticles(int pmethod, int level, bool KeepFlaggingField) {
  /* Step 1: Validate target flagging field and resolve grid geometry. */
  //printf("grid::DepositMustRefineParticles called \n");
  int i, dim, size = 1;
  FLOAT LeftEdge[MAX_DIMENSION], CellSize;
  int ParticleBufferSize;

  ParticleBufferSize = 1;
  if (ProblemType == 106 || ProblemType == 107)
    ParticleBufferSize = 16;

  /* error check */

  if (ParticleMassFlaggingField == NULL) {
    enzo::print(stderr, "Particle Mass Flagging Field is undefined.\n");
    return -1;
  }

  /* Set Left edge of grid. */

  for (dim = 0; dim < GridRank; dim++) {
    LeftEdge[dim] = CellLeftEdge[dim][0];
    size *= GridDimension[dim];
  }

  CellSize = Real(CellWidth[0][0]);

  /* Temporarily set the flagging field, then we will increase the
     particle mass flagging field above the refinement criteron. */

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  this->AllocateFlaggingSlab(size, true);

  const int FinestNestedLevel = enzo::mrp::finest_nested_ic_level(
      StaticRefineRegionLevel, MAX_STATIC_REGIONS, CosmologySimulationNumberOfInitialGrids,
      MustRefineParticlesRefineToLevel);
  const Real FinestDMMassThreshold = enzo::mrp::must_refine_dm_mass_threshold(
      ProblemType, MustRefineParticlesCreateParticles, level, FinestNestedLevel, GridRank, RefineBy,
      OmegaDarkMatterNow, OmegaMatterNow);

  /* Step 2: Evaluate must-refine rules and optional anti-rules per particle. */
  bool *rules, rule0;
  const int NumberOfRules = 2;
  rules = new bool[NumberOfRules];

  // Rules to prevent refinement, cancelling out the above rules.
  bool *antirules = NULL;
  int *AntiFlaggingField = NULL;
  int NumberOfAntiRules = 0;

  // Add an antirule to unflag over-refined dark matter particles.
  if (MustRefineParticlesCreateParticles == 4) {
    NumberOfAntiRules++;
  }

  if (NumberOfAntiRules > 0) {
    antirules = new bool[NumberOfAntiRules];
    AntiFlaggingField = new int[size];
    for (i = 0; i < size; i++)
      AntiFlaggingField[i] = 0;
  }

  // Flag particles as must refine particles
  int *IsParticleMustRefine, *IsParticleNotMustRefine;
  bool OriginalParticle;
  IsParticleMustRefine = new int[NumberOfParticles];
  if (NumberOfAntiRules > 0) {
    IsParticleNotMustRefine = new int[NumberOfParticles];
  }
  for (i = 0; i < NumberOfParticles; i++) {
    IsParticleMustRefine[i] = 1;
    if (NumberOfParticleAttributes > 0)
      OriginalParticle = (ParticleAttribute[0][i] <= 0.0);
    else
      OriginalParticle = true;

    // Check explicit MRP/MBH types or finest-level original zoom DM mass
    // (excluding root L0 and intermediate coarse nested DM levels such as L1).
    // Also require ParticleAttribute[0] <= 0 so positive creation-time remnants
    // or merged leftovers are excluded.
    rule0 = enzo::mrp::is_must_refine_rule0(ParticleType[i], ParticleMass[i], OriginalParticle,
                                            FinestDMMassThreshold);
    rules[0] = rule0;

    // check particle mass greater than minimum mass
    rules[1] = (ParticleMass[i] > MustRefineParticlesMinimumMass);

    // add more rules here

    //

    // set flag for this particle
    for (int j = 0; j < NumberOfRules; j++)
      IsParticleMustRefine[i] *= rules[j];

    // anti-rules
    if (NumberOfAntiRules > 0) {
      IsParticleNotMustRefine[i] = 1;
      // check for over-refined dark matter particles
      antirules[0] = !rule0;
    }

    // set antiflag for this particle
    for (int j = 0; j < NumberOfAntiRules; j++)
      IsParticleNotMustRefine[i] *= antirules[j];
  }

  // Step 3: Deposit 0/1 CIC masks and subtract any anti-refinement mask.
  const FLOAT *pos_ptrs[3] = {ParticlePosition[0], ParticlePosition[1], ParticlePosition[2]};
  enzo::cic::cic_flag_nd(IsParticleMustRefine, pos_ptrs, GridRank, NumberOfParticles, FlaggingField,
                         LeftEdge, GridDimension, CellSize, ParticleBufferSize);

  if (NumberOfAntiRules > 0) {
    enzo::cic::cic_flag_nd(IsParticleNotMustRefine, pos_ptrs, GridRank, NumberOfParticles,
                           AntiFlaggingField, LeftEdge, GridDimension, CellSize,
                           ParticleBufferSize);

    for (i = 0; i < size; i++) {
      FlaggingField[i] *= !(AntiFlaggingField[i]);
    }
  }

  /* Step 4: Set ParticleMassFlaggingField above threshold and free scratch. */

  Real MustRefineMass = 1.001 * MinimumMassForRefinement[pmethod] *
                        enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[pmethod]);
  if (ProblemType == 28)
    MustRefineMass = 0;

  /* Special case on level == MustRefineParticlesRefineToLevel when we
     restrict the additional AMR to regions with must-refine
     particles, and don't use the particle mass field. */

  int NumberOfFlaggedCells = 0;
  if (!(ProblemType == 30 &&
        (MustRefineParticlesCreateParticles == 3 || MustRefineParticlesCreateParticles == 4) &&
        level == MustRefineParticlesRefineToLevel)) {
    for (i = 0; i < size; i++)
      if (FlaggingField[i]) {
        ParticleMassFlaggingField[i] = MustRefineMass;
        NumberOfFlaggedCells++;
      }
  }

  if (debug1)
    enzo::print("DepositMRPs[{}]: {} flagged cells\n", level, NumberOfFlaggedCells);

  /* Clean up */

  if (!KeepFlaggingField) {
    this->ReleaseFlaggingSlab();
  }

  delete[] IsParticleMustRefine;
  delete[] rules;

  if (NumberOfAntiRules > 0) {
    delete[] AntiFlaggingField;
    delete[] IsParticleNotMustRefine;
    delete[] antirules;
  }

  return NumberOfFlaggedCells;
}
