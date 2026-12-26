/***********************************************************************
/
/  GRID CLASS (INITIALIZE MHD 3D TEST)
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1:
/
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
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
#include "EnzoProblemInitHelpers.h"
#include "EnzoEOS.h"

// ---------------------------------------------------------------------------------------------
// grid::MHD3DTestInitializeGrid
//
// Purpose:
//   Initialize 3D hydro/MHD verification test setups using the HydroRK/MHD field schema:
//   planar MHD shock (0), shear flow (1), Rayleigh-Taylor instability (2, 3), and magnetic
//   explosion (4), together with optional MultiSpecies equilibrium fractions.
//
// Governing Physics, Units & Discretization:
//   - All input states (rhol/u, vxl/u, vyl/u, pl/u, Bxl/u, Byl/u) are in code units. Total
//     specific energy is e_tot = e_int + 0.5 * |v|^2 + 0.5 * |B|^2 / rho (MHD terms omitted
//     in hydro Rayleigh-Taylor cases). EOS() maps pressure and density to e_int.
//   - Type 0: 1D discontinuity at x = 0.1 with zero vz, Bz, and Dedner PhiField.
//   - Type 1: uniform rho = 1, unit sound speed (p = rho / Gamma), vx = 0.5 cos(2*pi*y).
//   - Types 2/3: hydrostatic pressure with steep z ramp (delz = 5e-10) and single-mode (2) or
//     seeded random multi-mode (3) vz perturbation; rejects MHD_RK.
//   - Type 4: divergence-free B = Bxl * curl(A) from Gaussian vector potential A = (-y, x, 0)
//     * f * dL on interior cells (1..N-2) with isothermal pressure p = c_s^2 * rho.
//   - MultiSpecies splits neutral vs. ionized H/He fractions at e_tot > 1e4 / TemperatureUnits
//     / (Gamma - 1) and scales deuterium by CoolData.DeuteriumToHydrogenRatio.
//
// Algorithm Steps:
//   Step 1: Compute neutral/ionized species fractions, units, field schema, allocation, and
//           left/right total specific energies.
//   Step 2: Problem type 0: populate planar MHD shock separated at x = 0.1.
//   Step 3: Problem type 1: populate uniform-density shear flow.
//   Step 4: Problem types 2/3: populate single- or multi-mode Rayleigh-Taylor instability.
//   Step 5: Problem type 4: populate divergence-free magnetic explosion via curl(A).
//   Step 6: Populate MultiSpecies (levels 1-3) fields across the grid.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   CPU-only. Schema registration runs on all ranks; allocation and initialization run only
//   when ProcessorNumber == MyProcessorNumber. Vector-potential buffers are freed locally.
// ---------------------------------------------------------------------------------------------
int grid::MHD3DTestInitializeGrid(int MHD3DProblemType, Real rhol, Real rhou, Real vxl, Real vxu,
                                  Real vyl, Real vyu, Real pl, Real pu, Real Bxl, Real Bxu,
                                  Real Byl, Real Byu) {
  // Step 1: Precompute neutral and ionized primordial species fractions, units, and fields.
  const Real HIIFraction = 1.2e-5;
  const Real HeIIFraction = 1.0e-14;
  const Real HeIIIFraction = 1.0e-17;
  const Real HMFraction = 2.0e-9;
  const Real H2IFraction = 2.0e-20;
  const Real H2IIFraction = 3.0e-14;

  // Ionized
  const Real HIIFractionIon = 0.99 * CoolData.HydrogenFractionByMass;
  const Real HeIIFractionIon = 1.0e-14;
  const Real HeIIIFractionIon = 0.99 * (1.0 - CoolData.HydrogenFractionByMass);

  Real HIFraction, HeIFraction, eFraction;
  Real HIFractionIon, HeIFractionIon, eFractionIon;
  HIFraction = CoolData.HydrogenFractionByMass - HIIFraction;
  HIFractionIon = CoolData.HydrogenFractionByMass - HIIFractionIon;
  if (MultiSpecies > 1)
    HIFraction -= HMFraction + H2IFraction + H2IIFraction;
  HeIFraction = 1.0 - CoolData.HydrogenFractionByMass - HeIIFraction - HeIIIFraction;
  HeIFractionIon = 1.0 - CoolData.HydrogenFractionByMass - HeIIFractionIon - HeIIIFractionIon;
  eFraction = HIIFraction + 0.25 * HeIIFraction + 0.5 * HeIIIFraction;
  eFractionIon = HIIFractionIon + 0.25 * HeIIFractionIon + 0.5 * HeIIIFractionIon;
  if (MultiSpecies > 1)
    eFraction += 0.5 * H2IIFraction - HMFraction;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  const Real IonizedThreshold = 1e4 / TemperatureUnits / (Gamma - 1.0);

  /* create fields */

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.include_cr = true;
  schema_opts.include_species = true;
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ivx = schema.find_or_zero(Velocity1);
  [[maybe_unused]] const int ivy = schema.find_or_zero(Velocity2);
  [[maybe_unused]] const int ivz = schema.find_or_zero(Velocity3);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  [[maybe_unused]] const int iBx = schema.find_or_zero(Bfield1);
  [[maybe_unused]] const int iBy = schema.find_or_zero(Bfield2);
  [[maybe_unused]] const int iBz = schema.find_or_zero(Bfield3);
  [[maybe_unused]] const int iPhi = schema.find_or_zero(PhiField);
  const int TENum = schema.find_or_zero(TotalEnergy);
  const int DeNum = schema.find_or_zero(ElectronDensity);
  const int HINum = schema.find_or_zero(HIDensity);
  const int HIINum = schema.find_or_zero(HIIDensity);
  const int HeINum = schema.find_or_zero(HeIDensity);
  const int HeIINum = schema.find_or_zero(HeIIDensity);
  const int HeIIINum = schema.find_or_zero(HeIIIDensity);
  const int HMNum = schema.find_or_zero(HMDensity);
  const int H2INum = schema.find_or_zero(H2IDensity);
  const int H2IINum = schema.find_or_zero(H2IIDensity);
  const int DINum = schema.find_or_zero(DIDensity);
  const int DIINum = schema.find_or_zero(DIIDensity);
  const int HDINum = schema.find_or_zero(HDIDensity);

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int size = 1, dim;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  this->AllocateGrids();

  /* transform pressure to total energy */
  Real etotl, etotu, v2, B2;
  v2 = vxl * vxl + vyl * vyl;
  B2 = Bxl * Bxl + Byl * Byl;
  etotl = pl / ((Gamma - 1.0) * rhol) + 0.5 * v2 + 0.5 * B2 / rhol;

  v2 = vxu * vxu + vyu * vyu;
  B2 = Bxu * Bxu + Byu * Byu;
  etotu = pu / ((Gamma - 1.0) * rhou) + 0.5 * v2 + 0.5 * B2 / rhou;

  int igrid;
  FLOAT x, y, z;
  // Step 2: Problem type 0 — planar MHD shock with left state at x <= 0.1.
  if (MHD3DProblemType == 0) {
    for (int k = 0; k < GridDimension[2]; k++) {
      for (int j = 0; j < GridDimension[1]; j++) {
        for (int i = 0; i < GridDimension[0]; i++) {
          /* Compute position */
          igrid = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
          if (x <= 0.1) {
            if (k == 2) {
              enzo::print("rhol={:g}, vxl={:g}, pl={:g}\n", rhol, vxl, pl);
            }

            BaryonField[iden][igrid] = rhol;
            BaryonField[ivx][igrid] = vxl;
            BaryonField[ivy][igrid] = vyl;
            BaryonField[ivz][igrid] = 0.0;
            BaryonField[ietot][igrid] = etotl;
            if (DualEnergyFormalism) {
              BaryonField[ieint][igrid] = pl / ((Gamma - 1.0) * rhol);
            }
            BaryonField[iBx][igrid] = Bxl;
            BaryonField[iBy][igrid] = Byl;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          } else {
            // Right (post-shock) state for x > 0.1 with zero vz, Bz, and Dedner PhiField.
            if (k == 2) {
              enzo::print("rhor={:g}, vxr={:g}, pr={:g}\n", rhou, vxu, pu);
            }
            BaryonField[iden][igrid] = rhou;
            BaryonField[ivx][igrid] = vxu;
            BaryonField[ivy][igrid] = vyu;
            BaryonField[ivz][igrid] = 0.0;
            BaryonField[ietot][igrid] = etotu;
            if (DualEnergyFormalism) {
              BaryonField[ieint][igrid] = pu / ((Gamma - 1.0) * rhou);
            }
            BaryonField[iBx][igrid] = Bxu;
            BaryonField[iBy][igrid] = Byu;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
        }
      }
    }
  }

  // Step 3: Problem type 1 — uniform density (rho = 1, c_s = 1) with x-velocity shear.
  if (MHD3DProblemType == 1) {
    Real pres, eintl, h, cs, dpdrho, dpde;
    for (int k = 0; k < GridDimension[2]; k++) {
      for (int j = 0; j < GridDimension[1]; j++) {
        for (int i = 0; i < GridDimension[0]; i++) {
          /* Compute position */
          igrid = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
          z = CellLeftEdge[2][j] + 0.5 * CellWidth[2][j];

          Real rho;
          rho = 1.;
          pres = rho / Gamma;  // sound speed = 1
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
          // impose mode perturbation
          vxl = 0.5 * cos(2.0 * M_PI * y);
          vyl = 0.;
          etotl = eintl + 0.5 * (vxl * vxl + vyl * vyl) + 0.5 * (Bxl * Bxl + Byl * Byl) / rho;
          BaryonField[iden][igrid] = rho;
          BaryonField[ivx][igrid] = vxl;
          BaryonField[ivy][igrid] = vyl;
          BaryonField[ivz][igrid] = 0.0;

          BaryonField[ietot][igrid] = etotl;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = pl / ((Gamma - 1.0) * rho);
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = Bxl;
            BaryonField[iBy][igrid] = Byl;
            BaryonField[iBz][igrid] = 0.0;
            BaryonField[iPhi][igrid] = 0.0;
          }
        }
      }
    }
  }

  // Step 4: Problem types 2 (single-mode) and 3 (multi-mode) Rayleigh-Taylor setup.

  int i, j, k, index, seed;
  Real pres, rho, ramp, dpdrho, dpde, h, cs, vz, eintl = 0.0, eintu = 0.0;
  FLOAT DomainWidth[MAX_DIMENSION];
  //const float delz = 5e-3;  // range in z to apply ramp
  const Real delz = 5e-10;      // range in z to apply ramp
  const Real amplitude = 0.01;  // perturbation amplitude

  if (MHD3DProblemType == 2 || MHD3DProblemType == 3) {
    if (HydroMethod == MHD_RK)
      ENZO_FAIL("Rayleigh-Taylor problem in 3D not setup for MHD yet.");

    seed = 123456789;
    srand(seed);

    for (i = 0; i < MAX_DIMENSION; i++)
      DomainWidth[i] = DomainRightEdge[i] - DomainLeftEdge[i];

    for (k = 0; k < GridDimension[2]; k++) {
      z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

      // Calculate pressure from hydrostatic equilibrium
      ramp = 1.0 / (1.0 + exp(-2.0 * z / delz));
      rho = rhol + ramp * (rhou - rhol);
      pres = pl + UniformGravityConstant[2] * rho * z;
      if (z <= 0)
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
      else
        EOS(pres, rho, eintu, h, cs, dpdrho, dpde, 0, 1);

      for (j = 0; j < GridDimension[1]; j++) {
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        index = GRIDINDEX_NOGHOST(0, j, k);
        for (i = 0; i < GridDimension[0]; i++, index++) {
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];

          // Generate perturbation (2==single, 3==multiple)
          if (MHD3DProblemType == 2)
            vz = 0.125 * amplitude * (1.0 + cos(2.0 * M_PI * x / DomainWidth[0])) *
                 (1.0 + cos(2.0 * M_PI * y / DomainWidth[1])) *
                 (1.0 + cos(2.0 * M_PI * z / DomainWidth[2]));
          else
            vz = amplitude * ((Real)(rand()) / (Real)(RAND_MAX)-0.5) *
                 (1.0 + cos(2.0 * M_PI * z / DomainWidth[2]));

          // Lower domain
          if (z <= 0.0) {
            etotl = eintl + 0.5 * (vxl * vxl + vyl * vyl + vz * vz);
            BaryonField[iden][index] = rhol;
            BaryonField[ivx][index] = vxl;
            BaryonField[ivy][index] = vyl;
            BaryonField[ivz][index] = vz;
            BaryonField[ietot][index] = etotl;

            if (DualEnergyFormalism)
              BaryonField[ieint][index] = pl / ((Gamma - 1.0) * rho);

          }  // ENDIF (lower)

          // Upper domain
          else {
            etotu = eintu + 0.5 * (vxu * vxu + vyu * vyu + vz * vz);
            BaryonField[iden][index] = rhou;
            BaryonField[ivx][index] = vxu;
            BaryonField[ivy][index] = vyu;
            BaryonField[ivz][index] = vz;
            BaryonField[ietot][index] = etotu;

            if (DualEnergyFormalism)
              BaryonField[ieint][index] = pu / ((Gamma - 1.0) * rho);

          }  // ENDELSE (upper)

        }  // ENDFOR i
      }  // ENDFOR j
    }  // ENDFOR k
  }  // ENDIF type == 2||3

  // Step 5: Problem type 4 — magnetic explosion via curl(A) (Tom Abel, May 2011).

  if (MHD3DProblemType == 4) {
    Real pres, eintl, h, cs, dpdrho, dpde, bx, by, bz;

    Real *ax = new Real[size];
    Real *ay = new Real[size];
    Real *az = new Real[size];
    for (int k = 0; k < GridDimension[2]; k++) {
      for (int j = 0; j < GridDimension[1]; j++) {
        for (int i = 0; i < GridDimension[0]; i++) {
          /* Compute position */
          igrid = GRIDINDEX_NOGHOST(i, j, k);
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - 0.5;
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - 0.5;
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - 0.5;
          Real r2 = x * x + y * y + z * z;
          Real R2 = 1. / 16. * 1. / 16.;
          Real f;
          f = exp(-r2 / 2 / R2);
          ax[igrid] = -y * f * CellWidth[0][i];
          ;  //Vector potential
          ay[igrid] = x * f * CellWidth[1][j];
          ;
          az[igrid] = 0. * CellWidth[2][k];
          ;
        }
      }
    }

    for (int k = 1; k < GridDimension[2] - 1; k++) {
      for (int j = 1; j < GridDimension[1] - 1; j++) {
        for (int i = 1; i < GridDimension[0] - 1; i++) {
          Real rho;
          rho = rhol;
          Real vx = 0., vy = 0., vz = 0.;
          int igridyp1, igridym1, igridzp1, igridzm1;

          igrid = GRIDINDEX_NOGHOST(i, j, k);
          igridyp1 = GRIDINDEX_NOGHOST(i, j + 1, k);
          igridym1 = GRIDINDEX_NOGHOST(i, j - 1, k);
          igridzp1 = GRIDINDEX_NOGHOST(i, j, k + 1);
          igridzm1 = GRIDINDEX_NOGHOST(i, j, k - 1);
          // B = Curl A              gives divergence free B-field from vector potential
          bx = Bxl * ((az[igridyp1] - az[igridym1]) / 2 / CellWidth[1][j] -
                      (ay[igridzp1] - ay[igridzm1]) / 2 / CellWidth[2][k]);
          by = Bxl * ((ax[igridzp1] - ax[igridzm1]) / 2 / CellWidth[2][k] -
                      (az[igrid + 1] - az[igrid - 1]) / 2 / CellWidth[0][i]);
          bz = Bxl * ((ay[igrid + 1] - ay[igrid - 1]) / 2 / CellWidth[0][i] -
                      (ax[igridyp1] - ax[igridym1]) / 2 / CellWidth[1][j]);

          pres = IsothermalSoundSpeed * IsothermalSoundSpeed * rho;
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);

          etotl = eintl + 0.5 * (vx * vx + vy * vy + vz * vz) +
                  0.5 * (bx * bx + by * by + bz * bz) / rho;
          BaryonField[iden][igrid] = rho;
          BaryonField[ivx][igrid] = 0.0;
          BaryonField[ivy][igrid] = 0.0;
          BaryonField[ivz][igrid] = 0.0;

          BaryonField[ietot][igrid] = etotl;
          if (DualEnergyFormalism) {
            BaryonField[ieint][igrid] = pres / ((Gamma - 1.0) * rho);
          }
          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][igrid] = bx;
            BaryonField[iBy][igrid] = by;
            BaryonField[iBz][igrid] = bz;
            BaryonField[iPhi][igrid] = 0.0;
          }
        }  // endfor i
      }  // endfor j
    }  // endfor k

    delete[] ax;
    delete[] ay;
    delete[] az;

  }  // if MHD3DProblemType == 4

  // Step 6: Set uniform MultiSpecies fractions using total energy as an ionization proxy.

  if (MultiSpecies > 0) {
    for (k = 0, index = 0; k < GridDimension[2]; k++)
      for (j = 0; j < GridDimension[1]; j++)
        for (i = 0; i < GridDimension[0]; i++, index++) {
          // Assume the velocity perturbations are small and that
          // thermal energy dominates
          if (BaryonField[TENum][index] > IonizedThreshold) {
            BaryonField[DeNum][index] = eFractionIon * BaryonField[0][index];
            BaryonField[HINum][index] = HIFractionIon * BaryonField[0][index];
            BaryonField[HIINum][index] = HIIFractionIon * BaryonField[0][index];
            BaryonField[HeINum][index] = HeIFractionIon * BaryonField[0][index];
            BaryonField[HeIINum][index] = HeIIFractionIon * BaryonField[0][index];
            BaryonField[HeIIINum][index] = HeIIIFractionIon * BaryonField[0][index];
          } else {
            BaryonField[DeNum][index] = eFraction * BaryonField[0][index];
            BaryonField[HINum][index] = HIFraction * BaryonField[0][index];
            BaryonField[HIINum][index] = HIIFraction * BaryonField[0][index];
            BaryonField[HeINum][index] = HeIFraction * BaryonField[0][index];
            BaryonField[HeIINum][index] = HeIIFraction * BaryonField[0][index];
            BaryonField[HeIIINum][index] = HeIIIFraction * BaryonField[0][index];
          }
        }
  }

  // Populate 9-species molecular hydrogen mass fractions (H-, H2, H2+).
  if (MultiSpecies > 1) {
    for (k = 0, index = 0; k < GridDimension[2]; k++)
      for (j = 0; j < GridDimension[1]; j++)
        for (i = 0; i < GridDimension[0]; i++, index++) {
          BaryonField[HMNum][index] = HMFraction * BaryonField[0][index];
          BaryonField[H2INum][index] = H2IFraction * BaryonField[0][index];
          BaryonField[H2IINum][index] = H2IIFraction * BaryonField[0][index];
        }
  }

  // Scale deuterium species by CoolData.DeuteriumToHydrogenRatio from H counterparts.
  if (MultiSpecies > 2) {
    for (k = 0, index = 0; k < GridDimension[2]; k++)
      for (j = 0; j < GridDimension[1]; j++)
        for (i = 0; i < GridDimension[0]; i++, index++) {
          BaryonField[DINum][index] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HINum][index];
          BaryonField[DIINum][index] =
              CoolData.DeuteriumToHydrogenRatio * BaryonField[HIINum][index];
          BaryonField[HDINum][index] =
              CoolData.DeuteriumToHydrogenRatio * BaryonField[H2INum][index];
        }
  }

  return SUCCESS;
}
