#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "CosmologyParameters.h"

/*
 * Purpose:
 *   Initializes 1D–3D cosmic-ray diffusion and streaming verification tests
 *   in code units on the local grid.
 *
 * Physics & Discretization:
 *   Registers the CR test field schema (hydro, CRDensity, optional MHD_RK
 *   magnetic and divergence-cleaning fields) and populates four configurations:
 *     - test_type 0: Isotropic Gaussian CR pulse (D = 0.05) in uniform B.
 *     - test_type 1: Anisotropic diffusion wedge (0.5 < r < 0.7, |phi| < pi/12)
 *       embedded in a circular azimuthal magnetic field.
 *     - test_type 2: 1D linear CR ramp max(2 - |x|, 0) for CR streaming.
 *     - test_type 3: Jiang & Oh (2018) 1D streaming bottleneck with a tanh gas
 *       density cloud centered at x = 200 and left-ghost CR floor Ecr = 3.0.
 *   Note that TotalEnergy and InternalEnergy are seeded directly with pg in
 *   code units, plus 0.5 * B^2 / Rho when HydroMethod == MHD_RK.
 *
 * Algorithm Steps:
 *   Step 1: Register CR test field schema and allocate baryon slab on owner.
 *   Step 2: Compute cell coordinates and select test_type density/B/CR state.
 *   Step 3: Write hydro, CR, dual-energy, and MHD fields into BaryonField.
 *
 * Residency & Invariants:
 *   Non-owning MPI ranks exit after applying the field schema. Requires
 *   CRModel != 0 to populate CRDensity.
 */
int grid::CRTransportTestInitializeGrid(int test_type, Real center, Real rho, Real vx, Real vy,
                                        Real vz, Real pg, Real ecr, Real bx, Real by, Real bz) {
  // Step 1: Register CR test field schema and allocate baryon slab on owner.
  const enzo::init::FieldSchema schema = enzo::init::BuildCRTestFieldSchema();
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ivx = schema.find_or_zero(Velocity1);
  [[maybe_unused]] const int ivy = schema.find_or_zero(Velocity2);
  [[maybe_unused]] const int ivz = schema.find_or_zero(Velocity3);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int iEtot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  [[maybe_unused]] const int iBx = schema.find_or_zero(Bfield1);
  [[maybe_unused]] const int iBy = schema.find_or_zero(Bfield2);
  [[maybe_unused]] const int iBz = schema.find_or_zero(Bfield3);
  [[maybe_unused]] const int iPhi = schema.find_or_zero(PhiField);
  const int iCRD = schema.find(CRDensity);

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  for (dim = 0; dim < GridRank; dim++)
    ;

  if (BaryonField[0] == NULL) {
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);
  }

  Real etot, Ecr, Bx, By, Bz, B2, r2, r, phi, Rho;
  etot = pg;  // / ((Gamma-1.0)*rho) + 0.5*v2;

  // Step 2: Evaluate cell positions and assign test_type gas, B, and CR state.
  FLOAT x, y, z;
  Real D = 0.05;
  int igrid;
  for (int k = 0; k < GridDimension[2]; k++) {
    for (int j = 0; j < GridDimension[1]; j++) {
      for (int i = 0; i < GridDimension[0]; i++) {
        /* Compute position */
        igrid = (k * GridDimension[1] + j) * GridDimension[0] + i;

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = 0;
        z = 0;
        if (GridRank > 1)
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        if (GridRank > 2)
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

        //	 r2 = (x - center) * (x - center) * (y - center)*(y - center) + (z - center) * (z - center);
        r2 = x * x + y * y + z * z;
        phi = fabs(atan2(y, x));
        r = sqrt(r2);

        // by default, set up uniform values
        Ecr = ecr;
        Bx = bx;
        By = by;
        Bz = bz;
        Rho = rho;

        if (test_type == 0) {
          Ecr = 1 + ecr * exp(-r2 / (2 * D));
          Bx = bx;
          By = by;
          Bz = bz;
        }

        // anisotropic diffusion
        else if (test_type == 1) {
          if (r > 0.01) {
            Bx = -y * bx / r;
            By = x * by / r;
            Bz = bz;
          } else {
            Bx = enzo::sign(y) * bx;
            By = by;
            Bz = bz;
          }
          if (bx * by == 0) {
            Bx = bx;
            By = by;
          }

          if ((r < 0.7) && (r > 0.5) && (phi < pi / 12.0))
            Ecr = ecr * 1.2;
          else
            Ecr = ecr;
        }

        // simple cr streaming in 1d
        else if (test_type == 2) {
          Ecr = 2 - fabs(x);
          Ecr = enzo::max(Ecr, 0);
        }

        // cr streaming bottleneck 1d
        // described in appendix of Jiang+Oh 2018
        else if (test_type == 3) {
          Rho = 0.1 + (1.0 - 0.1) * (1.0 + tanh((x - 200.) / 25.)) * (1.0 + tanh((200. - x) / 25.));
          Ecr = 1e-6;
          if (i < GridStartIndex[0])
            Ecr = 3.0;
        }

        // Step 3: Store hydro, CR, dual-energy, and MHD fields into BaryonField.
        BaryonField[iden][igrid] = Rho;
        BaryonField[ivx][igrid] = vx;
        BaryonField[ivy][igrid] = vy;
        BaryonField[ivz][igrid] = vz;
        BaryonField[ietot][igrid] = etot;
        if (CRModel)
          BaryonField[iCRD][igrid] = Ecr;

        if (DualEnergyFormalism) {
          BaryonField[ieint][igrid] = pg;  // / ((Gamma-1.0)*rho);
        }
        if (HydroMethod == MHD_RK) {
          B2 = Bx * Bx + By * By + Bz * Bz;
          BaryonField[iBx][igrid] = Bx;
          BaryonField[iBy][igrid] = By;
          BaryonField[iBz][igrid] = Bz;
          BaryonField[iPhi][igrid] = 0.0;
          BaryonField[iEtot][igrid] += 0.5 * B2 / Rho;
        }
      }
    }
  }

  return SUCCESS;
}
