/***********************************************************************
/
/  GRID CLASS (SET INTERNAL ENERGY FLOOR)
/
/  written by: Peng Wang
/  date:       October, 2007
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "EOS.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::SetFloor() {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 1.0);

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
    return FAIL;
  }

#if 0
  Real vx, vy, vz, v2, eint, emin, rho;
  for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {

        Eint igrid = (k * GridDimension[1] + j) * GridDimension[0] + i;
        rho = BaryonField[iden][igrid];
        vx = BaryonField[ivx][igrid];
        vy = BaryonField[ivy][igrid];
        vz = BaryonField[ivz][igrid];
        v2 = vx*vx + vy*vy + vz*vz;
        if (DualEnergyFormalism) {
          eint = BaryonField[ieint][igrid];
        }
        else {
          eint = BaryonField[ietot][igrid] - 0.5*v2;
	}

        emin = 4.0*0.48999*rho*pow(CellWidth[0][0],2)/(Gamma*(Gamma-1.0));

        eint = enzo::max(eint, emin);

        BaryonField[ietot][igrid] = eint + 0.5*v2;

        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = eint;
        }

      } 
    }
  }
#endif

  if (HydroMethod == MHD_RK) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const Real ca_min = MaximumAlvenSpeed;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
          Eint igrid = (k * GridDimension[1] + j) * GridDimension[0] + i;
          Real rho = BaryonField[DensNum][igrid];
          Real Bx = BaryonField[B1Num][igrid];
          Real By = BaryonField[B2Num][igrid];
          Real Bz = BaryonField[B3Num][igrid];

          Real B2 = Bx * Bx + By * By + Bz * Bz;
          Real ca = sqrt(B2) / sqrt(rho);

          if (ca > ca_min) {
            BaryonField[TENum][igrid] -= 0.5 * B2 / rho;
            Real rho1 = B2 / pow(ca_min, 2);
            BaryonField[DensNum][igrid] = rho1;
            BaryonField[TENum][igrid] += 0.5 * B2 / rho1;
            enzo::print("floor set based on MaximumAlvenSpeed: ({} {} {}), rho: {:g}->{:g}\n",
                        enzo::full_prec(CellLeftEdge[0][i]), enzo::full_prec(CellLeftEdge[1][j]),
                        enzo::full_prec(CellLeftEdge[2][k]), rho * DensityUnits,
                        rho1 * DensityUnits);
          }
        }
      }
    }
  }

  return SUCCESS;
}
