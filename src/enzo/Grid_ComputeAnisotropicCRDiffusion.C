/***********************************************************************
/
/  GRID CLASS (Compute and apply anisotropic cosmic ray diffusion)
/
/  written by:  Iryna Butsky 
/  date:        March 2017
/
/  PURPOSE:  Calculates and explicit anisotropic cosmic ray diffusion 
/  
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"

/* Limiter functions */
static Real minmod(Real var1, Real var2); /* minmod limiter */
static Real mcd(Real var1, Real var2);    /* monotonized central diff. limiter */

// Evolves cosmic-ray energy density (CR) over dtFixed via explicit anisotropic diffusion.
//
// Solves dE_CR/dt = div(kappa * b_hat (b_hat . grad E_CR)) in code units, where b_hat =
// B / |B| and kappa = CRkappa / (LengthUnits^2 / TimeUnits). Uses centered normal face
// gradients paired with monotonized central difference (mcd) limited transverse gradients
// for tangential fluxes; falls back to isotropic diffusion when B^2 < tiny_number, adds
// tangential fluxes only if the parallel update produces CR < 0, and floors < 0 / NaN at
// tiny_number.
//
// Algorithm Steps:
//   Step 1: Require host kBaryons RW, build PhysicsContext (hydro, MHD, CR, units),
//           allocate ScratchScope buffers, convert CRkappa, and normalize b_hat = B / |B|.
//   Step 2: Sweep expanded stencil (GridStartIndex - 1 .. GridEndIndex + 1) to compute
//           face-centered normal (Fx, Fy, Fz) and mcd-limited tangential CR fluxes.
//   Step 3: Sweep active cells (GridStartIndex .. GridEndIndex), advance CR by
//           kappa * dCRdt * dtFixed (or isotropic / tangential fallback), and floor errors.
//
// Residency & Invariants: Operates strictly on host BaryonField (kBaryons RW) using
// ScratchScope workspaces; requires at least one ghost zone for 3-point transverse mcd.
int grid::ComputeAnisotropicCRDiffusion() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  // Some locals
  int size = 1, idx, i, j, k;
  Real *cr, *Bx, *By, *Bz, B2 = 0.0, crOld, dCRdt, dCRdt_tan, kappa;
  Real dEcrdy_x = 0.0, dEcrdz_x = 0.0, dEcrdx_y = 0.0, dEcrdz_y = 0.0, dEcrdx_z = 0.0,
       dEcrdy_z = 0.0;
  Real bx_xface = 0.0, by_xface = 0.0, bz_xface = 0.0;
  Real bx_yface = 0.0, by_yface = 0.0, bz_yface = 0.0;
  Real bx_zface = 0.0, by_zface = 0.0, bz_zface = 0.0;

  Real dx[MAX_DIMENSION] = {Real(CellWidth[0][0]),
                            (GridRank > 1) ? Real(CellWidth[1][0]) : Real(1.0),
                            (GridRank > 2) ? Real(CellWidth[2][0]) : Real(1.0)};

  // Step 1: Resolve hydro/MHD/CR indices, code units, and ScratchScope flux buffers.
  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = true;
  opts.require_phi_for_mhd_rk = true;
  opts.include_cr = true;
  opts.include_units = true;
  const auto ctx = this->BuildPhysicsContext(opts);
  size = ctx.size;

  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);
  Real *dEcrdx = scratch.alloc_zeroed<Real>(n_cells);
  Real *dEcrdy = scratch.alloc_zeroed<Real>(n_cells);
  Real *dEcrdz = scratch.alloc_zeroed<Real>(n_cells);
  Real *Fx = scratch.alloc_zeroed<Real>(n_cells);
  Real *Fy = scratch.alloc_zeroed<Real>(n_cells);
  Real *Fz = scratch.alloc_zeroed<Real>(n_cells);
  Real *Fx_tan = scratch.alloc_zeroed<Real>(n_cells);
  Real *Fy_tan = scratch.alloc_zeroed<Real>(n_cells);
  Real *Fz_tan = scratch.alloc_zeroed<Real>(n_cells);
  Real *bx = scratch.alloc_zeroed<Real>(n_cells);
  Real *by = scratch.alloc_zeroed<Real>(n_cells);
  Real *bz = scratch.alloc_zeroed<Real>(n_cells);

  const int CRNum = ctx.hydro.CR;
  cr = BaryonField[CRNum];
  Bx = BaryonField[ctx.mhd.B1];
  By = BaryonField[ctx.mhd.B2];
  Bz = BaryonField[ctx.mhd.B3];

  // Convert CGS CRkappa (cm^2/s) to code units and normalize cell-centered b_hat = B/|B|.
  double units =
      ((double)ctx.units.LengthUnits) * ctx.units.LengthUnits / ((double)ctx.units.TimeUnits);
  kappa = CRkappa / units;  // Constant Kappa Model

  int GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};
  /* Set up start and end indexes to cover all of grid except outermost cells. */
  // Step 3: Trim end index to active cells and advance CR over dtFixed.
  for (int dim = 0; dim < GridRank; dim++) {
    GridStart[dim] = GridStartIndex[dim] - 1;
    GridEnd[dim] = GridEndIndex[dim] + 1;
  }
  for (idx = 0; idx < size; idx++) {
    B2 = Bx[idx] * Bx[idx] + By[idx] * By[idx] + Bz[idx] * Bz[idx];
    if (B2 > tiny_number) {
      const Real b_inv = Real(1.0) / enzo::sqrt(B2);
      bx[idx] = Bx[idx] * b_inv;
      by[idx] = By[idx] * b_inv;
      bz[idx] = Bz[idx] * b_inv;
    } else {
      bx[idx] = Real(0.0);
      by[idx] = Real(0.0);
      bz[idx] = Real(0.0);
    }
  }

  // Step 2: Compute face-centered normal and mcd-limited tangential CR fluxes on stencil.
  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);

        bx_xface = 0.5 * (bx[idx] + bx[ELT(i - 1, j, k)]);
        by_xface = 0.5 * (by[idx] + by[ELT(i - 1, j, k)]);
        bz_xface = 0.5 * (bz[idx] + bz[ELT(i - 1, j, k)]);

        // CR flux through x-face
        dEcrdx[idx] = (cr[ELT(i, j, k)] - cr[ELT(i - 1, j, k)]) / dx[0];
        if (GridRank > 1) {
          dEcrdy_x = mcd(
              mcd(cr[ELT(i, j + 1, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i, j - 1, k)]),
              mcd(cr[ELT(i - 1, j + 1, k)] - cr[ELT(i - 1, j, k)],
                  cr[ELT(i - 1, j, k)] - cr[ELT(i - 1, j - 1, k)]));
          dEcrdy_x /= dx[1];
        }
        if (GridRank > 2) {
          dEcrdz_x = mcd(
              mcd(cr[ELT(i, j, k + 1)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i, j, k - 1)]),
              mcd(cr[ELT(i - 1, j, k + 1)] - cr[ELT(i - 1, j, k)],
                  cr[ELT(i - 1, j, k)] - cr[ELT(i - 1, j, k - 1)]));
          dEcrdz_x /= dx[2];
        }
        Fx[idx] = bx_xface * bx_xface * dEcrdx[idx];
        Fx_tan[idx] = bx_xface * (by_xface * dEcrdy_x + bz_xface * dEcrdz_x);

        // CR flux through y-face
        if (GridRank > 1) {
          bx_yface = 0.5 * (bx[idx] + bx[ELT(i, j - 1, k)]);
          by_yface = 0.5 * (by[idx] + by[ELT(i, j - 1, k)]);
          bz_yface = 0.5 * (bz[idx] + bz[ELT(i, j - 1, k)]);
          dEcrdy[idx] = (cr[ELT(i, j, k)] - cr[ELT(i, j - 1, k)]) / dx[1];
          dEcrdx_y = mcd(
              mcd(cr[ELT(i + 1, j, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i - 1, j, k)]),
              mcd(cr[ELT(i + 1, j - 1, k)] - cr[ELT(i, j - 1, k)],
                  cr[ELT(i, j - 1, k)] - cr[ELT(i - 1, j - 1, k)]));
          dEcrdx_y /= dx[0];

          if (GridRank > 2) {
            dEcrdz_y = mcd(mcd(cr[ELT(i, j, k + 1)] - cr[ELT(i, j, k)],
                               cr[ELT(i, j, k)] - cr[ELT(i, j, k - 1)]),
                           mcd(cr[ELT(i, j - 1, k + 1)] - cr[ELT(i, j - 1, k)],
                               cr[ELT(i, j - 1, k)] - cr[ELT(i, j - 1, k - 1)]));
            dEcrdz_y /= dx[2];
          }
          Fy[idx] = by_yface * by_yface * dEcrdy[idx];
          Fy_tan[idx] = by_yface * (bx_yface * dEcrdx_y + bz_yface * dEcrdz_y);
        }

        // CR flux through z-face
        if (GridRank > 2) {
          bx_zface = 0.5 * (bx[idx] + bx[ELT(i, j, k - 1)]);
          by_zface = 0.5 * (by[idx] + by[ELT(i, j, k - 1)]);
          bz_zface = 0.5 * (bz[idx] + bz[ELT(i, j, k - 1)]);
          dEcrdz[idx] = (cr[ELT(i, j, k)] - cr[ELT(i, j, k - 1)]) / dx[2];
          dEcrdx_z = mcd(
              mcd(cr[ELT(i + 1, j, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i - 1, j, k)]),
              mcd(cr[ELT(i + 1, j, k - 1)] - cr[ELT(i, j, k - 1)],
                  cr[ELT(i, j, k - 1)] - cr[ELT(i - 1, j, k - 1)]));
          dEcrdx_z /= dx[0];

          dEcrdy_z = mcd(
              mcd(cr[ELT(i, j + 1, k)] - cr[ELT(i, j, k)], cr[ELT(i, j, k)] - cr[ELT(i, j - 1, k)]),
              mcd(cr[ELT(i, j + 1, k - 1)] - cr[ELT(i, j, k - 1)],
                  cr[ELT(i, j, k - 1)] - cr[ELT(i, j - 1, k - 1)]));
          dEcrdy_z /= dx[1];

          Fz[idx] = bz_zface * bz_zface * dEcrdz[idx];
          Fz_tan[idx] = bz_zface * (bx_zface * dEcrdx_z + by_zface * dEcrdy_z);
        }

      }  // end triple for

  // Step 3: Trim end index to active cells and advance CR over dtFixed.
  for (int dim = 0; dim < GridRank; dim++) {
    GridEnd[dim]--;
  }

  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);
        crOld = cr[idx];

        B2 = Bx[idx] * Bx[idx] + By[idx] * By[idx] + Bz[idx] * Bz[idx];
        // if negligibly weak or zero B-field, approximate isotropic diffusion
        if (B2 < tiny_number) {
          dCRdt = (dEcrdx[ELT(i + 1, j, k)] - dEcrdx[idx]) / dx[0];
          if (GridRank > 1)
            dCRdt += (dEcrdy[ELT(i, j + 1, k)] - dEcrdy[idx]) / dx[1];
          if (GridRank > 2)
            dCRdt += (dEcrdz[ELT(i, j, k + 1)] - dEcrdz[idx]) / dx[2];
        }

        // else, do anisotropic diffusion
        else {
          dCRdt = (Fx[ELT(i + 1, j, k)] - Fx[idx]) / dx[0];
          if (GridRank > 1)
            dCRdt += (Fy[ELT(i, j + 1, k)] - Fy[idx]) / dx[1];
          if (GridRank > 2)
            dCRdt += (Fz[ELT(i, j, k + 1)] - Fz[idx]) / dx[2];
        }

        BaryonField[CRNum][idx] += kappa * dCRdt * dtFixed;

        // if traditional anisotropic diffusion approach gives unphysical flux, then apply tangential component
        if (BaryonField[CRNum][idx] < 0) {
          dCRdt_tan = (Fx_tan[ELT(i + 1, j, k)] - Fx_tan[idx]) / dx[0];
          if (GridRank > 1)
            dCRdt_tan += (Fy_tan[ELT(i, j + 1, k)] - Fy_tan[idx]) / dx[1];
          if (GridRank > 2)
            dCRdt_tan += (Fz_tan[ELT(i, j, k + 1)] - Fz_tan[idx]) / dx[2];
          BaryonField[CRNum][idx] += kappa * dCRdt_tan * dtFixed;
        }

        if ((cr[idx] < 0) || isnan(cr[idx])) {
          enzo::print(
              "CR = {:e} < 0 (after diff), i,j,k = ({}, {}, {}), \
                      grid lims = ({}, {}, {}), ({}, {}, {})\n",
              cr[idx], i, j, k, GridStart[0], GridStart[1], GridStart[2], GridEnd[0], GridEnd[1],
              GridEnd[2]);
          enzo::print("\t\t>> Old CR: {:e}\n", crOld);
          cr[idx] = tiny_number;
        }  // end err if
      }  // triple for loop

  return SUCCESS;
}

/* monotonized central difference limiter - Van Leer 1977. Uses minmod                                                                   
   limiter for convenience. */
static Real mcd(Real var1, Real var2) {
  Real limited, temp;
  temp = 2.0 * minmod(var1, var2);
  limited = minmod(temp, (var1 + var2) / 2.0);
  return limited;
}

/* minmod limiter (Roe 1986) */
static Real minmod(Real var1, Real var2) {
  /*if the variables are of the same sign, return the minimum,                                                                           
   *if the variables are of opposite sign, return zero*/
  Real limited;
  if (var1 * var2 > 0.0) {
    if (fabs(var1) > fabs(var2))
      limited = var2;
    else
      limited = var1;
  } else
    limited = 0.0;
  return limited;
}
