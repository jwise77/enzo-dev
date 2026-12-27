/***********************************************************************
/
/  GRID CLASS (CLEAR THE FLAGGING FIELD)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, Aug. 2004: added refinement by shear.
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* The following is defined in Grid_DepositParticlePositions.C. */

extern Real DepositParticleMaximumParticleMass;
#ifdef _OPENMP
#pragma omp threadprivate(DepositParticleMaximumParticleMass)
#endif

/*
 * Purpose:
 *   Evaluates all configured CellFlaggingMethod criteria (methods 0-19 and exclusion filters
 *   100-101) for this grid at the given AMR level, returning the total NumberOfFlaggedCells.
 *
 * Physics, Discretization, & Method Coupling:
 *   Supports slope, baryon/particle mass overdensity, shocks, Jeans length, cooling time,
 *   must-refine particles, shear, optical depth, resistive length, static/metallicity
 *   regions, shockwaves, second derivatives, total Jeans length, and metal mass. When
 *   HPParams is active, ComputeHPSmoothnessAndOrder suppresses h-refinement in smooth
 *   high-error cells or caps shock h-refinement above shock_h_refine_max_level.
 *
 * Algorithm Steps:
 *   Step 1: Determine whether must-refine particle restriction applies at this level and
 *           evaluate optional hp-adaptivity smoothness/truncation metrics.
 *   Step 2: Iterate over CellFlaggingMethod entries, dispatching active criteria (with host
 *           transfers as needed) and applying refinement-avoidance filters 100-101.
 *   Step 3: If RestrictFlaggingToMustRefineParticles is set, intersect flagged cells with
 *           must-refine particle locations via FlagCellsToBeRefinedByMass(..., TRUE).
 *   Step 4: Validate that at least one method ran and ensure FlaggingField is on the host
 *           for RebuildHierarchy.
 *
 * Residency & Invariants:
 *   Executes only when ProcessorNumber == MyProcessorNumber. Always leaves FlaggingField
 *   synchronized on the host via RequireOnHost even when zero cells are flagged.
 */
int grid::SetFlaggingField(int &NumberOfFlaggedCells, int level) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  NumberOfFlaggedCells = INT_UNDEFINED;

  /* For must-refine particles, restrict refinement to where they
     exist.  This is already done in Grid_SetParticleMassFlaggingField
     for simulations with particle-only criteria, and we don't have to
     consider this restriction here. */

  // Step 1: Check must-refine particle restriction and optional hp-adaptivity gating.
  int method, pmethod = INT_UNDEFINED;
  bool ParticleRefinementOnly, RestrictFlaggingToMustRefineParticles;
  ParticleRefinementOnly = true;
  for (method = 0; method < MAX_FLAGGING_METHODS; method++)
    ParticleRefinementOnly &= (CellFlaggingMethod[method] == 4 || CellFlaggingMethod[method] == 8 ||
                               CellFlaggingMethod[method] == INT_UNDEFINED);
  RestrictFlaggingToMustRefineParticles = (level == MustRefineParticlesRefineToLevel) &&
                                          (MustRefineParticlesCreateParticles > 0) &&
                                          (!ParticleRefinementOnly);

  // Evaluate hp-adaptivity smoothness and truncation metrics when gradient/shock criteria run.
  bool hp_suppress_smooth = false;
  bool hp_cap_shock = false;
  bool hp_hot_shock_active = false;
  if (HPParams.enabled != 0) {
    bool has_grad_or_shock = false;
    bool has_grad_or_shock_131415 = false;
    for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
      const int cm = CellFlaggingMethod[m];
      if (cm == 1 || cm == 3 || cm == 9 || cm == 14 || cm == 15) {
        has_grad_or_shock = true;
      }
      if (cm == 1 || cm == 3 || cm == 14 || cm == 15) {
        has_grad_or_shock_131415 = true;
      }
    }
    if (has_grad_or_shock) {
      if (this->ComputeHPSmoothnessAndOrder() == FAIL) {
        ENZO_FAIL("Error in ComputeHPSmoothnessAndOrder.");
      }
      hp_suppress_smooth = (SmoothnessMetric < HPParams.smooth_threshold) &&
                           (TruncationErrorMetric > HPParams.trunc_high_threshold) &&
                           (level >= HPParams.suppress_h_min_level);
      hp_cap_shock = (MaxSmoothnessMetric > HPParams.shock_threshold) &&
                     (HPParams.shock_h_refine_max_level >= 0) &&
                     (level >= HPParams.shock_h_refine_max_level);
      hp_hot_shock_active =
          hp_cap_shock && has_grad_or_shock_131415 &&
          (HPParams.shock_h_refine_hot_max_level > HPParams.shock_h_refine_max_level) &&
          (level < HPParams.shock_h_refine_hot_max_level) &&
          (level >= MustRefineParticlesRefineToLevel || MustRefineParticlesCreateParticles == 0);
    }
  }
  // Helper to run hot-shock refinement once, before exclusion filters (100/101) and Step 3.
  bool hp_hot_shock_done = false;
  auto run_hot_shock_if_needed = [&]() {
    if (!hp_hot_shock_active || hp_hot_shock_done) {
      return;
    }
    hp_hot_shock_done = true;
    if (enzo::target::gpu_active()) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    if (FlaggingField == NULL) {
      this->ClearFlaggingField();
    } else if (enzo::target::gpu_active()) {
      this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    }
    const int hot_flagged = this->FlagCellsToBeRefinedByShocks(/*hot_shock_mode=*/true);
    if (hot_flagged < 0) {
      ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByShocks (hot_shock_mode).");
    }
    NumberOfFlaggedCells = (NumberOfFlaggedCells == INT_UNDEFINED)
                               ? hot_flagged
                               : enzo::max(NumberOfFlaggedCells, hot_flagged);
  };

  // Step 2: Dispatch each active CellFlaggingMethod and exclusion filters (100-101).
  for (method = 0; method < MAX_FLAGGING_METHODS; method++) {
    const int cm = CellFlaggingMethod[method];
    if (HPParams.enabled != 0) {
      if ((cm == 1 || cm == 9 || cm == 15) && hp_suppress_smooth) {
        NumberOfFlaggedCells = (NumberOfFlaggedCells == INT_UNDEFINED ? 0 : NumberOfFlaggedCells);
        continue;
      }
      if ((cm == 1 || cm == 3 || cm == 9 || cm == 14 || cm == 15) && hp_cap_shock) {
        NumberOfFlaggedCells = (NumberOfFlaggedCells == INT_UNDEFINED ? 0 : NumberOfFlaggedCells);
        continue;
      }
    }
    if (level >= MustRefineParticlesRefineToLevel || cm == 4 ||
        MustRefineParticlesCreateParticles == 0) {
      switch (cm) {
        case 0: /* no action */
          NumberOfFlaggedCells = (NumberOfFlaggedCells == INT_UNDEFINED ? 0 : NumberOfFlaggedCells);
          break;

          /* ==== METHOD 1: BY SLOPE ==== */

        case 1:

          /* flag all points needing extra resolution (FlagCellsToBeRefinedBySlop
     returns the number of flagged cells). */

          NumberOfFlaggedCells = this->FlagCellsToBeRefinedBySlope();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedBySlope.");
          }
          break;

          /* ==== METHOD 2: BY BARYON MASS OR OVERDENSITY ==== */

        case 2:
          if (enzo::target::gpu_active() && !enzo_omp::in_parallel() && NumberOfBaryonFields > 0 &&
              MassFlaggingField == NULL) {
            NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMass(level, method, FALSE);
            if (NumberOfFlaggedCells < 0) {
              ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByMass (2).");
            }
          } else {
            if (enzo::target::gpu_active()) {
              this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            }
            /* allocate and clear mass flagging field */

            this->ClearMassFlaggingField();

            /* baryons: add baryon density to mass flagging field (so the mass
             flagging field contains the mass in the cell (not the density) */

            if (this->AddFieldMassToMassFlaggingField() == FAIL) {
              ENZO_FAIL("Error in grid->AddFieldMassToMassFlaggingField.");
            }

            /* flag all points that need extra resolution (FlagCellsToBeRefinedByMass
             return the number of flagged cells). */

            NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMass(level, method, FALSE);
            if (NumberOfFlaggedCells < 0) {
              ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByMass (2).");
            }
          }
          break;

          /* ==== METHOD 3: BY SHOCKS ==== */

        case 3:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }

          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByShocks();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByShocks.");
          }
          break;

          /* ==== METHOD 4: BY PARTICLE MASS ==== */

        case 4:

          /* All of the calculation of particle mass flagging fields are
     done in grid::SetParticleMassFlaggingField now.

     Flag all points that need extra resolution (FlagCellsToBeRefinedByMass
     return the number of flagged cells).

     Special case: (MRPCreateParticles > 0) && (level == MRPRefineToLevel).
     See note below the case-statement. */

          pmethod = method;
          if (!RestrictFlaggingToMustRefineParticles) {
            NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMass(level, method, FALSE);
            if (NumberOfFlaggedCells < 0) {
              ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByMass (4).");
            }
          }
          break;

          /* ==== METHOD 6: BY JEANS LENGTH ==== */

        case 6:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }

          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByJeansLength();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByJeansLength.");
          }
          break;

          /* ==== METHOD 7: BY COOLING TIME < DX/SOUND SPEED ==== */

        case 7:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }

          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByCoolingTime();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByCoolingTime.");
          }
          break;

          /* ==== METHOD 8: BY POSITION OF MUST-REFINE PARTICLES  ==== */

        case 8:

          /* Searching for must-refine particles now done in
     grid::SetParticleMassFlaggingField and stored in
     ParticleMassFlaggingField.  This is checked in method #4, which
     is automatically turned if method #8 is specified. */

          break;

          /* ==== METHOD 9: BY SHEAR ==== */

        case 9:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }

          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByShear();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByShear.");
          }
          break;

          /* ==== METHOD 10: BY OPTICAL DEPTH ==== */

        case 10:
#ifdef TRANSFER
          if (RadiativeTransfer) {
            if (enzo::target::gpu_active()) {
              this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
              this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
            }
            NumberOfFlaggedCells = this->FlagCellsToBeRefinedByOpticalDepth();
            if (NumberOfFlaggedCells < 0) {
              ENZO_FAIL("Error in grid->FlagCellsByOpticalDepth.");
            }
          }
#endif /* TRANSFER */
          break;

          /* ==== METHOD 11: BY RESISTIVE LENGTH ==== */

        case 11:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }
          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByResistiveLength();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByResistiveLength.");
          }
          break;

          /* ==== METHOD 12: FORCE REFINEMENT TO SOME LEVEL IN A SET REGION ==== */

        case 12:
          if (level < MustRefineRegionMinRefinementLevel) {
            if (enzo::target::gpu_active()) {
              this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
            }
            NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMustRefineRegion(level);
            if (NumberOfFlaggedCells < 0) {
              ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByMustRefineRegion.");
            }
          }
          break;

          /* ==== METHOD 13: FORCE REFINEMENT BASED ON METALLICITY OF GAS ==== */

        case 13:
          if (level < MetallicityRefinementMinLevel) {
            if (enzo::target::gpu_active()) {
              this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
              this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
            }
            NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMetallicity(level);
            if (NumberOfFlaggedCells < 0) {
              ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByMetallicity.");
            }
          }
          break;

          /* ==== METHOD 14: Refine around Shockwaves ==== */
        case 14:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }
          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByShockwaves(level);
          if (NumberOfFlaggedCells < 0) {
            enzo::print(stderr, "Error in grid->FlagCellsToBeRefinedByShockwaves.\n");
            return FAIL;
          }
          break;

          /* ==== METHOD 15: Refine by Second Derivative ==== */
        case 15:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }

          /* flag all points needing extra resolution
   * (FlagCellsToBeRefinedBySecondDerivative)
   returns the number of flagged cells). */

          NumberOfFlaggedCells = this->FlagCellsToBeRefinedBySecondDerivative();
          if (NumberOfFlaggedCells < 0) {
            ENZO_FAIL("Error in grid->FlagCellsToBeRefinedBySecondDerivative.");
          }
          break;

          /* ==== METHOD 16: Refine on total Jeans length ==== */
        case 16:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }
          //    this->SolveForPotential(level);
          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByTotalJeansLength();
          if (NumberOfFlaggedCells < 0) {
            enzo::print(stderr, "Error in grid->FlagCellsToBeRefinedByTotalJeansLength.\n");
            return FAIL;
          }
          break;

          /* ==== METHOD 17: undefined ==== */

          /* ==== METHOD 18: BY POSITION OF MUST-REFINE PARTICLES ONLY ABOVE A CERTAIN MASS  ==== */
        case 18:

          /* Searching for must-refine particles now done in
     grid::SetParticleMassFlaggingField and stored in
     ParticleMassFlaggingField.  This is checked in method #4, which
     is automatically turned if method #8 is specified. */

          break;

          /* ==== METHOD 19: Refine on metal mass ==== */

        case 19:
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }
          NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMetalMass(level);
          if (NumberOfFlaggedCells < 0) {
            enzo::print(stderr, "Error in grid->FlagCellsToBeRefinedByMetalMass.\n");
            return FAIL;
          }
          break;

          /* ==== METHOD 100: UNDO REFINEMENT IN SOME REGIONS ==== */

          /* Must be done last ... */
        case 100:
          run_hot_shock_if_needed();
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }
          this->FlagCellsToAvoidRefinement();
          if (NumberOfFlaggedCells < 0)
            ENZO_FAIL("Error in grid->FlagCellsToAvoidRefinement");
          break;

        case 101:
          run_hot_shock_if_needed();
          if (enzo::target::gpu_active()) {
            this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
          }
          this->FlagCellsToAvoidRefinementRegion(level);
          if (NumberOfFlaggedCells < 0)
            ENZO_FAIL("Error in grid->FlagCellsToAvoidRefinementRegion");
          break;

        case INT_UNDEFINED:
          break;

        default:
          ENZO_VFAIL("CellFlaggingMethod[{}] = {} unknown\n", method, CellFlaggingMethod[method])
      }

      if (debug1 && NumberOfFlaggedCells > 0)
        enzo::print("SetFlaggingField[method = {}]: NumberOfFlaggedCells = {}.\n",
                    CellFlaggingMethod[method], NumberOfFlaggedCells);
    }
  }  // ENDFOR methods

  run_hot_shock_if_needed();

  // Step 3: Apply must-refine particle AND-mask at MustRefineParticlesRefineToLevel.
  // When MustRefineParticlesCreateParticles > 0 on that level, cells are only refined
  // where both baryon criteria and must-refine particles coincide.

  if (RestrictFlaggingToMustRefineParticles && pmethod != INT_UNDEFINED) {
    NumberOfFlaggedCells = this->FlagCellsToBeRefinedByMass(level, pmethod, TRUE);
    if (NumberOfFlaggedCells < 0) {
      ENZO_FAIL("Error in grid->FlagCellsToBeRefinedByMass (4).");
    }
  }

  // Step 4: Verify at least one valid method ran and sync FlaggingField to host.

  if (NumberOfFlaggedCells == INT_UNDEFINED) {
    ENZO_FAIL("No valid CellFlaggingMethod specified.");
  }

  /* RebuildHierarchy reads FlaggingField on host even when 0 cells were flagged. */
  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }

#ifdef MPI_INSTRUMENTATION
  counter[4]++;
  timer[4] += NumberOfFlaggedCells;
#endif /* MPI_INSTRUMENTATION */

  return SUCCESS;
}
