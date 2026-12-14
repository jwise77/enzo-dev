/***********************************************************************
/
/  GRID CLASS (SUM THE ENERGY TERMS OVER THE GRID)
/
/  written by: Greg Bryan
/  date:       March, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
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

/* function prototypes */

Eint grid::ComputeEnergy(Real EnergySum[]) {
  /* declarations */

  Eint i, j, k, n, dim, index;

  Real CellVolume = 1, KineticEnergy, mass;
  for (dim = 0; dim < GridRank; dim++)
    CellVolume *= CellWidth[dim][0];

  /* 0,1) baryon energy terms. */

  if (NumberOfBaryonFields > 0) {
    /* Find fields: density, total energy, velocity1-3, magnetic fields. */

    Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    Eint B1Num = 0, B2Num = 0, B3Num = 0;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
    }

    const bool is_zeus = (HydroMethod == Zeus_Hydro);
    const bool is_mhd =
        (UseMHD != 0) || (UseMHDCT != 0) || (HydroMethod == MHD_RK) || (HydroMethod == MHD_Li);

    /* Sum over mesh. */

    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
          const Real rho = BaryonField[DensNum][index];
          mass = rho * CellVolume;

          /* Kinetic energy. */

          const Real vx = BaryonField[Vel1Num][index];
          const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][index] : Real(0);
          const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][index] : Real(0);
          const Real ke_spec = Real(0.5) * (vx * vx + vy * vy + vz * vz);
          KineticEnergy = ke_spec * mass;

          EnergySum[0] += KineticEnergy;

          /* Thermal energy. */

          Real ge = Real(0);
          if (is_zeus) {
            ge = BaryonField[TENum][index];
          } else if (DualEnergyFormalism) {
            ge = BaryonField[GENum][index];
          } else {
            const Real mag_spec = is_mhd
                                      ? (Real(0.5) *
                                         (BaryonField[B1Num][index] * BaryonField[B1Num][index] +
                                          BaryonField[B2Num][index] * BaryonField[B2Num][index] +
                                          BaryonField[B3Num][index] * BaryonField[B3Num][index]) /
                                         rho)
                                      : Real(0);
            ge = BaryonField[TENum][index] - ke_spec - mag_spec;
          }
          EnergySum[1] += enzo::max(ge * mass, Real(0));

        /* Gravitational potential energy (the if statement is to
	     elliminate regions covered by other grids). */

#ifdef UNUSED
          if (SelfGravity && ComputePotential)
            //	    if (BaryonField[NumberOfBaryonFields][index] == 0)
            EnergySum[3] += mass * AccelerationField[GridRank][index];
#endif /* UNUSED */
        }
      }

  }  // end: if (NumberOfBaryonFields > 0)

  /* 2) particle kinetic energy. */

  for (dim = 0; dim < GridRank; dim++)
    for (n = 0; n < NumberOfParticles; n++)
      EnergySum[2] +=
          0.5 * ParticleVelocity[dim][n] * ParticleVelocity[dim][n] * ParticleMass[n] * CellVolume;

  /* 4) Particle gravitational potential energy. */

#ifdef UNUSED
  Eint FieldPosition[MAX_DIMENSION];
  if (SelfGravity && ComputePotential) {
  }
#endif /* UNUSED */

  // BUG?? PotentialSum never defined??
  if (ComputePotential)

    EnergySum[3] += PotentialSum;

  return SUCCESS;
}
