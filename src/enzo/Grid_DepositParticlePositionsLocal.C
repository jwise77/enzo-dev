/***********************************************************************
/
/  GRID CLASS (DEPOSIT LOCAL PARTICLE POSITIONS ONTO THE SPECIFIED FIELD)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  May, 2009 by John Wise
/                Only consider particles local on the processor.  This
/                happens in FindSubgrids (RebuildHierarchy) when we
/                keep the particles on the subgrid's local processor.
/
/  PURPOSE:
/     This routine deposits the particle living in this grid into either
/       the GravitatingMassField or the GravitatingMassFieldParticles of
/       itself, depending on the value of DepositField.
/
/  NOTE:
/
************************************************************************/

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

/* This controls the maximum particle mass which will be deposited in
   the MASS_FLAGGING_FIELD.  Only set in Grid_SetFlaggingField. */

extern Real DepositParticleMaximumParticleMass;
#ifdef _OPENMP
#pragma omp threadprivate(DepositParticleMaximumParticleMass)
#endif

/*
 * Purpose:
 *   Deposits standard and active particles owned by this grid onto one of its
 *   own mass or flagging fields at DepositTime.
 *
 * Units & Discretization:
 *   Converts code particle mass density (ParticleMass) into cell mass via
 *   MassFactor = prod(CellWidth) for MASS_FLAGGING_FIELD and
 *   PARTICLE_MASS_FLAGGING_FIELD, optionally clamping to the threadprivate
 *   DepositParticleMaximumParticleMass. Drifts particles by DepositTime - Time
 *   before calling DepositPositions and restores -TimeDifference afterward.
 *   When BothFlags is true, zeroes deposited cells where FlaggingField == 0.
 *
 * Algorithm Steps:
 *   Step 1: Stage slabs on host and scale/clamp particle masses if flagging.
 *   Step 2: Gather active-particle masses and positions on host.
 *   Step 3: Drift particles to DepositTime and deposit onto DepositField.
 *   Step 4: Apply BothFlags mask if requested, free scratch, and drift back.
 *
 * Residency & Invariants:
 *   Stages kParticles, kGravMass, and kGravMassParticles read-write on host when
 *   local; reuses thread_local dppl_mass_buf with OpenMP scaling; leaves
 *   particle positions restored to Time.
 */
int grid::DepositParticlePositionsLocal(FLOAT DepositTime, int DepositField, bool BothFlags) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(
        enzo::target::kParticles | enzo::target::kGravMass | enzo::target::kGravMassParticles,
        enzo::target::AccessMode::kReadWrite);
  }
  /* Step 1: Compute flagging MassFactor and scale/clamp standard masses. */

  int dim, i, size;
  Real MassFactor = 1.0, *ParticleMassTemp = NULL, *ParticleMassPointer = NULL;

  /* If there are no particles, don't deposit anything. */

  if (NumberOfParticles == 0 && NumberOfActiveParticles == 0)
    return SUCCESS;

  /* If the Target is this grid and the DepositField is MassFlaggingField,
     then multiply the Particle density by the volume to get the mass. */

  if (DepositField == MASS_FLAGGING_FIELD || DepositField == PARTICLE_MASS_FLAGGING_FIELD)
    for (dim = 0; dim < GridRank; dim++)
      MassFactor *= CellWidth[dim][0];

  /* If required, Change the mass of particles in this grid. */

  thread_local std::vector<Real> dppl_mass_buf;
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  const bool clamp_mass =
      (DepositField == MASS_FLAGGING_FIELD || DepositField == PARTICLE_MASS_FLAGGING_FIELD) &&
      DepositParticleMaximumParticleMass > 0 && MassFactor != 1.0;
  const Real max_pmass = DepositParticleMaximumParticleMass;

  if (MassFactor != 1.0) {
    if (static_cast<int>(dppl_mass_buf.size()) < NumberOfParticles)
      dppl_mass_buf.resize(NumberOfParticles);
    ParticleMassTemp = dppl_mass_buf.data();
    if (clamp_mass) {
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 16384) schedule(static)
#endif
      for (i = 0; i < NumberOfParticles; i++)
        ParticleMassTemp[i] = enzo::min(max_pmass, ParticleMass[i] * MassFactor);
    } else {
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 16384) schedule(static)
#endif
      for (i = 0; i < NumberOfParticles; i++)
        ParticleMassTemp[i] = ParticleMass[i] * MassFactor;
    }
    ParticleMassPointer = ParticleMassTemp;
  } else {
    ParticleMassPointer = ParticleMass;
  }

  /* Step 2: Allocate and fill ActiveParticle arrays only when active particles exist. */

  Real *ActiveParticleMassPointer = NULL;
  FLOAT **ActiveParticlePosition = NULL;
  if (NumberOfActiveParticles > 0) {
    ActiveParticleMassPointer = new Real[NumberOfActiveParticles];
    for (i = 0; i < NumberOfActiveParticles; i++)
      ActiveParticleMassPointer[i] = ActiveParticles[i]->ReturnMass() * MassFactor;
    ActiveParticlePosition = new FLOAT *[GridRank];
    for (dim = 0; dim < GridRank; dim++)
      ActiveParticlePosition[dim] = new FLOAT[NumberOfActiveParticles];
    this->GetActiveParticlePosition(ActiveParticlePosition);
    if (clamp_mass) {
      for (i = 0; i < NumberOfActiveParticles; i++)
        ActiveParticleMassPointer[i] = enzo::min(max_pmass, ActiveParticleMassPointer[i]);
    }
  }

  /* Step 3: Drift particles to DepositTime and deposit standard/active sets. */

  Real TimeDifference = DepositTime - Time;

  /* Move particles to positions at Time + TimeDifference (skip no-op zero dt). */

  if (TimeDifference != 0.0)
    this->UpdateParticlePosition(TimeDifference);

  /* Deposit particles. */

  if (NumberOfParticles > 0) {
    if (this->DepositPositions(ParticlePosition, ParticleMassPointer, NumberOfParticles,
                               DepositField) == FAIL) {
      ENZO_FAIL("Error in grid->DepositPositions\n");
    }
  }

  if (NumberOfActiveParticles > 0) {
    if (this->DepositPositions(ActiveParticlePosition, ActiveParticleMassPointer,
                               NumberOfActiveParticles, DepositField) == FAIL) {
      ENZO_FAIL("Error in grid->DepositPositions\n");
    }
  }

  /* Step 4: Mask unflagged cells if BothFlags is set, clean up, and restore Time. */

  if (BothFlags) {
    Real *DepositFieldPointer = NULL;
    switch (DepositField) {
      case GRAVITATING_MASS_FIELD:
        DepositFieldPointer = GravitatingMassField;
        break;
      case GRAVITATING_MASS_FIELD_PARTICLES:
        DepositFieldPointer = GravitatingMassFieldParticles;
        break;
      case MASS_FLAGGING_FIELD:
        DepositFieldPointer = MassFlaggingField;
        break;
      case PARTICLE_MASS_FLAGGING_FIELD:
        DepositFieldPointer = ParticleMassFlaggingField;
        break;
      default:
        ENZO_VFAIL("DepositField = {} not recognized.\n", DepositField)
    }  // ENDSWITCH

    for (dim = 0, size = 1; dim < GridRank; dim++)
      size *= GridDimension[dim];
    for (i = 0; i < size; i++)
      if (FlaggingField[i] == 0)
        DepositFieldPointer[i] = 0.0;
  }

  /* Delete ActiveParticle arrays if allocated */

  if (ActiveParticlePosition != NULL) {
    for (dim = 0; dim < GridRank; dim++)
      delete[] ActiveParticlePosition[dim];
    delete[] ActiveParticlePosition;
    delete[] ActiveParticleMassPointer;
  }

  if (BothFlags) {
    this->ReleaseFlaggingSlab();
  }

  /* Return particles to positions at Time. */

  if (TimeDifference != 0.0)
    this->UpdateParticlePosition(-TimeDifference);

  return SUCCESS;
}
