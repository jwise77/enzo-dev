/***********************************************************************
/
/  GRID CLASS (INITIALIZE MHD 2D TEST)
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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoEOS.h"

namespace enzo {
namespace init {

// Lightweight POD context bundling MHD2DTestInitializeGrid scalar parameters,
// resolved baryon field indices, grid dimensions, solver mode flags, and
// post-loop CT magnetic-field finalization options.
struct MHD2DInitCtx {
  // Input problem parameters
  int problem_type = 0;
  int use_colour = 0;
  Real ramp_width = 0.0;
  Real rhol = 0.0;
  Real rhou = 0.0;
  Real vxl = 0.0;
  Real vxu = 0.0;
  Real vyl = 0.0;
  Real vyu = 0.0;
  Real pl = 0.0;
  Real pu = 0.0;
  Real bxl = 0.0;
  Real bxu = 0.0;
  Real byl = 0.0;
  Real byu = 0.0;

  // Baryon field indices resolved from FieldSchema
  int iden = 0;
  int ivx = 0;
  int ivy = 0;
  int ivz = 0;
  int ietot = 0;
  int ieint = 0;
  int iBx = 0;
  int iBy = 0;
  int iBz = 0;
  int iPhi = 0;
  int iZ = 0;

  // Cached grid dimensions and MHD mode predicates
  int nx = 0;
  int ny = 0;
  bool is_mhd_rk = false;
  bool is_mhd_ct = false;
  bool is_mhd = false;

  // Post-loop CT staggered face-field and centering configuration
  bool set_uniform_ct = false;
  Real uniform_ct_bx = 0.0;
  Real uniform_ct_by = 0.0;
  bool center_magnetic_field = true;
};

// Friend access helper exposing private grid members to the decomposed
// 2D MHD problem-family initializers and field finalizer without adding methods to Grid.h.
struct MHD2DInitializeAccess {
  // Writes staggered 2D CT face-centered magnetic fields at cell (i, j) when
  // MHD_Li (CT) is active, exploiting 2D symmetry for Bx/By and filling both
  // k=0 and k=1 planes for Bz.
  static inline void SetCTFaceFields2D(grid &g, const MHD2DInitCtx &ctx, int i, int j, Real bx_ct,
                                       Real by_ct) {
    if (ctx.is_mhd_ct) {
      int igrid2 = i + g.MagneticDims[0][0] * j;
      g.MagneticField[0][igrid2] = bx_ct;
      igrid2 = i + g.MagneticDims[1][0] * j;
      g.MagneticField[1][igrid2] = by_ct;
      igrid2 = i + g.MagneticDims[2][0] * j;
      g.MagneticField[2][igrid2] = 0;
      igrid2 = i + g.MagneticDims[2][0] * (j + g.MagneticDims[2][1] * 1);
      g.MagneticField[2][igrid2] = 0;
    }
  }

  // Writes cell-centered MHD_RK magnetic fields and divergence-cleaning Phi
  // at cell index igrid when HydroMethod == MHD_RK.
  static inline void SetMHDCellFields2D(grid &g, const MHD2DInitCtx &ctx, int igrid, Real bx,
                                        Real by) {
    if (ctx.is_mhd_rk) {
      g.BaryonField[ctx.iBx][igrid] = bx;
      g.BaryonField[ctx.iBy][igrid] = by;
      g.BaryonField[ctx.iBz][igrid] = 0.0;
      g.BaryonField[ctx.iPhi][igrid] = 0.0;
    }
  }

  // Writes conserved/primitive hydro baryon fields (Density, Velocity1..3,
  // TotalEnergy, and InternalEnergy under DualEnergyFormalism) at igrid.
  static inline void SetHydroCellFields2D(grid &g, const MHD2DInitCtx &ctx, int igrid, Real rho,
                                          Real vx, Real vy, Real etot, Real eint_dual) {
    g.BaryonField[ctx.iden][igrid] = rho;
    g.BaryonField[ctx.ivx][igrid] = vx;
    g.BaryonField[ctx.ivy][igrid] = vy;
    g.BaryonField[ctx.ivz][igrid] = 0.0;
    g.BaryonField[ctx.ietot][igrid] = etot;
    if (DualEnergyFormalism) {
      g.BaryonField[ctx.ieint][igrid] = eint_dual;
    }
  }

  // Purpose: Initializes 2D Rayleigh-Taylor instability setups (MHD2DProblemType
  // 0 and 10) on the target grid.
  //
  // Physics & Discretization:
  //   - Type 0: Sharp-ramp (delx = 5e-5) density interface at y = 0 in
  //     hydrostatic equilibrium under UniformGravityConstant[1], perturbed by a
  //     single cosine vy mode of amplitude 0.01/4, with optional SNColour tracer.
  //   - Type 10: Modified Rayleigh-Taylor on [0, 0.5] x [0.1, 0.9] with smooth
  //     tanh-like exponential density ramp (delx = 0.05) centered at y = 0.5 and
  //     amplitude 0.7/4 perturbation.
  //
  // Steps:
  //   1. For Type 0, validate UniformGravity != 0 and populate hydrostatic P(y),
  //      mode perturbation, MHD_RK/CT fields, and SNColour across y <= 0 and y > 0.
  //   2. For Type 10, populate the shifted y = 0.5 Rayleigh-Taylor profile and
  //      mark uniform CT face fields (Bxl, Byl) for post-loop finalization.
  static int InitRayleighTaylorTests(grid &g, MHD2DInitCtx &ctx) {
    Real pres, eintl, eintu, h, cs, dpdrho, dpde;

    if (ctx.problem_type == 0) {
      // Step 1: Validate UniformGravity and initialize classic RT (interface at y = 0).
      if (!UniformGravity) {
        enzo::print("Rayleigh-Taylor problem must have UniformGravity = 1\n");
        return FAIL;
      }

      const Real delx = 0.00005;  // range in y over which to apply the ramp
      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          const Real ramp = 1. / ((1. + exp(-2 / delx * (y - 0.))));
          const Real rho = ctx.rhol + ramp * (ctx.rhou - ctx.rhol);
          const Real g_acc = UniformGravityConstant[1];

          if (y <= 0.) {
            // Lower half uses constant rhol in hydrostatic pressure P = pl + g*rhol*y.
            pres = ctx.pl + g_acc * ctx.rhol * (y);
            Real rho_eos = rho;
            EOS(pres, rho_eos, eintl, h, cs, dpdrho, dpde, 0, 1);
            const Real vyl =
                .01 * (1.0 + cos(4.0 * M_PI * (x))) * (1.0 + cos(2.0 / 1.5 * M_PI * (y))) * 0.25;
            const Real etotl = eintl + 0.5 * (ctx.vxl * ctx.vxl + vyl * vyl) +
                               0.5 * (ctx.bxl * ctx.bxl + ctx.byl * ctx.byl) / rho;

            SetHydroCellFields2D(g, ctx, igrid, rho, ctx.vxl, vyl, etotl,
                                 ctx.pl / ((Gamma - 1.0) * rho));
            SetMHDCellFields2D(g, ctx, igrid, ctx.bxl, ctx.byl);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, ctx.byl);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = 1.0;
            }
          } else {
            // Upper half uses local ramped rho in hydrostatic pressure P = pl + g*rho*y.
            pres = ctx.pl + g_acc * rho * (y);
            Real rho_eos = rho;
            EOS(pres, rho_eos, eintu, h, cs, dpdrho, dpde, 0, 1);
            const Real vyu =
                0.01 * (1.0 + cos(4.0 * M_PI * (x))) * (1.0 + cos(2.0 / 1.5 * M_PI * (y))) * 0.25;
            const Real etotu = eintu + 0.5 * (ctx.vxu * ctx.vxu + vyu * vyu) +
                               0.5 * (ctx.bxu * ctx.bxu + ctx.byu * ctx.byu) / rho;

            SetHydroCellFields2D(g, ctx, igrid, rho, ctx.vxu, vyu, etotu,
                                 ctx.pu / ((Gamma - 1.0) * rho));
            SetMHDCellFields2D(g, ctx, igrid, ctx.bxu, ctx.byu);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxu, ctx.byu);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = tiny_number;
            }
          }
        }
      }
      return SUCCESS;
    }

    // Step 2: Modified Rayleigh-Taylor (MHD2DProblemType == 10, interface at y = 0.5).
    const Real delx = 0.05;  // range in y over which to apply the ramp
    ctx.set_uniform_ct = true;
    ctx.uniform_ct_bx = ctx.bxl;
    ctx.uniform_ct_by = ctx.byl;

    for (int j = 0; j < ctx.ny; j++) {
      for (int i = 0; i < ctx.nx; i++) {
        const int igrid = i + j * ctx.nx;
        const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
        const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
        const Real ramp = 1. / ((1. + exp(-2 / delx * (y - 0.5))));
        const Real rho = ctx.rhol + ramp * (ctx.rhou - ctx.rhol);
        const Real g_acc = UniformGravityConstant[1];
        pres = ctx.pl + g_acc * rho * (y - 0.5);

        if (y <= 0.5) {
          // Lower domain uses Lower* velocity/B parameters with hydrostatic equilibrium.
          Real rho_eos = rho;
          EOS(pres, rho_eos, eintl, h, cs, dpdrho, dpde, 0, 1);
          const Real vyl = 0.7 * (1.0 + cos(4.0 * M_PI * (x + .25))) *
                           (1.0 + cos(2.0 / .8 * M_PI * (y - 0.5))) * 0.25;
          const Real etotl = eintl + 0.5 * (ctx.vxl * ctx.vxl + vyl * vyl) +
                             0.5 * (ctx.bxl * ctx.bxl + ctx.byl * ctx.byl) / rho;

          SetHydroCellFields2D(g, ctx, igrid, rho, ctx.vxl, vyl, etotl,
                               ctx.pl / ((Gamma - 1.0) * rho));
          SetMHDCellFields2D(g, ctx, igrid, ctx.bxl, ctx.byl);
        } else {
          Real rho_eos = rho;
          EOS(pres, rho_eos, eintu, h, cs, dpdrho, dpde, 0, 1);
          const Real vyu = 0.7 * (1.0 + cos(4.0 * M_PI * (x + .25))) *
                           (1.0 + cos(2.0 / .8 * M_PI * (y - 0.5))) * 0.25;
          const Real etotu = eintu + 0.5 * (ctx.vxu * ctx.vxu + vyu * vyu) +
                             0.5 * (ctx.bxu * ctx.bxu + ctx.byu * ctx.byu) / rho;

          SetHydroCellFields2D(g, ctx, igrid, rho, ctx.vxu, vyu, etotu,
                               ctx.pu / ((Gamma - 1.0) * rho));
          SetMHDCellFields2D(g, ctx, igrid, ctx.bxu, ctx.byu);
        }
      }
    }
    return SUCCESS;
  }

  // Purpose: Initializes 2D Kelvin-Helmholtz shear-instability setups
  // (MHD2DProblemType 3, 4, 9, and 16) on the target grid.
  //
  // Physics & Discretization:
  //   - Type 3: Gardiner & Stone (2005) sharp MHD shear slab (0.25 <= y <= 0.75)
  //     with seeded pseudo-random velocity perturbations (srand(1564)).
  //   - Type 4: Cold/warm ISM shear interface at y = 0.5 scaled by physical
  //     density/velocity units (mh, 10 pc, GravConst) and seeded random noise.
  //   - Type 9: Robertson et al. smooth exponential-ramp KH shear layer with
  //     sinusoidal vy perturbation of amplitude omega = vyu.
  //   - Type 16: Lecoanet et al. (2015) smooth tanh shear layer with Gaussian-
  //     localized sinusoidal vy perturbation; skips CenterMagneticField.
  //
  // Steps:
  //   1. Type 3: Seed RNG (1564) and initialize sharp slab + SNColour.
  //   2. Type 4: Compute ISM units, seed RNG (1564), and initialize y >= 0.5 vs < 0.5.
  //   3. Type 9: Initialize double-exponential ramp profile and interpolated B.
  //   4. Type 16: Initialize Lecoanet tanh profile and disable CT centering.
  static int InitKelvinHelmholtzTests(grid &g, MHD2DInitCtx &ctx) {
    Real eint, h, cs, dpdrho, dpde;

    if (ctx.problem_type == 3) {
      // Step 1: Gardiner & Stone (2005) MHD Kelvin-Helmholtz instability.
      Real rho0 = 2.0, pres = 2.5, rho1 = 1.0;
      const Real vx0 = 0.5, vx1 = -0.5, Bx = 0.5;
      srand(1564);

      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          const Real eps1 = Real(double(rand()) / double(RAND_MAX) * 0.01);
          const Real eps2 = Real(double(rand()) / double(RAND_MAX) * 0.01);

          if (y <= 0.75 && y >= 0.25) {
            // Dense central shear jet (0.25 <= y <= 0.75) moving at vx0 = +0.5.
            EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            // Unperturbed shear vx0 is intentionally used in total energy.
            const Real etot = eint + 0.5 * vx0 * vx0 + 0.5 * (Bx * Bx) / rho0;
            SetHydroCellFields2D(g, ctx, igrid, rho0, vx0 + eps1, eps2, etot, eint);
            SetMHDCellFields2D(g, ctx, igrid, Bx, 0.0);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, ctx.byl);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = 1.0;
            }
          } else {
            EOS(pres, rho1, eint, h, cs, dpdrho, dpde, 0, 1);
            const Real etot = eint + 0.5 * vx1 * vx1 + 0.5 * (Bx * Bx) / rho1;
            SetHydroCellFields2D(g, ctx, igrid, rho1, vx1 + eps1, eps2, etot, eint);
            SetMHDCellFields2D(g, ctx, igrid, Bx, 0.0);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, 0.0);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = tiny_number;
            }
          }
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 4) {
      // Step 2: Cold/warm ISM Kelvin-Helmholtz instability at y = 0.5.
      const Real DensityUnits = enzo::phys::mh;
      const Real LengthUnits = 10.0 * enzo::phys::pc_cm;
      const Real TimeUnits = 1.0 / sqrt(enzo::phys::GravConst * DensityUnits);
      const Real VelocityUnits = LengthUnits / TimeUnits;

      Real rho0 = 100.0 * enzo::phys::mh / DensityUnits;
      Real rho1 = enzo::phys::mh / DensityUnits;
      const Real cs0 = enzo::phys::km_cm / VelocityUnits;
      const Real cs1 = 1e6 / VelocityUnits;
      const Real vx0 = 0;
      const Real vx1 = 1e6 / VelocityUnits;
      const Real Bx = 0.0;
      Real pres0 = rho0 * cs0 * cs0;
      Real pres1 = rho1 * cs1 * cs1;
      srand(1564);

      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          const Real eps1 = Real(double(rand()) / double(RAND_MAX) * 0.01);
          const Real eps2 = Real(double(rand()) / double(RAND_MAX) * 0.01);

          if (y >= 0.5) {
            EOS(pres0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            const Real etot = eint + 0.5 * vx0 * vx0 + 0.5 * (Bx * Bx) / rho0;
            SetHydroCellFields2D(g, ctx, igrid, rho0, vx0 + eps1, eps2, etot, eint);
            SetMHDCellFields2D(g, ctx, igrid, Bx, 0.0);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, ctx.byl);
          } else {
            EOS(pres1, rho1, eint, h, cs, dpdrho, dpde, 0, 1);
            const Real etot = eint + 0.5 * vx1 * vx1 + 0.5 * (Bx * Bx) / rho1;
            SetHydroCellFields2D(g, ctx, igrid, rho1, vx1 + eps1, eps2, etot, eint);
            SetMHDCellFields2D(g, ctx, igrid, Bx, 0.0);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, 0.0);
          }
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 9) {
      // Step 3: Robertson, Kravtsov, Gnedin & Abel ramped Kelvin-Helmholtz.
      const Real omega = ctx.vyu;  // reusing UpperVelocityY as perturbation amplitude
      const Real delx = 0.05;      // range in y over which to apply the ramp

      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];

          const Real ramp =
              1. / ((1. + exp(-2 / delx * (y - 0.25))) * (1. + exp(-2 / delx * (0.75 - y))));
          const Real rho = ctx.rhou + ramp * (ctx.rhol - ctx.rhou);
          const Real vx = ctx.vxu + ramp * (ctx.vxl - ctx.vxu);
          Real vy = 0.0;
          vy += omega * sin(2. * M_PI * x);
          eint = (ctx.pu + ramp * (ctx.pl - ctx.pu)) / ((Gamma - 1.0) * rho);
          const Real etot = eint + 0.5 * (pow(vx, 2) + pow(vy, 2) + pow(0.0, 2));

          SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etot, eint);
          const Real bx_interp = ctx.bxu + ramp * (ctx.bxl - ctx.bxu);
          const Real by_interp = ctx.byu + ramp * (ctx.byl - ctx.byu);
          SetMHDCellFields2D(g, ctx, igrid, bx_interp, by_interp);
          SetCTFaceFields2D(g, ctx, i, j, bx_interp, by_interp);
        }
      }
      return SUCCESS;
    }

    // Step 4: D. Lecoanet et al. (2015) Kelvin-Helmholtz (MHD2DProblemType == 16).
    ctx.center_magnetic_field = false;
    const Real y1 = 0.5;
    const Real y2 = 1.5;
    const Real a = ctx.ramp_width;
    const Real sigma2 = 0.2 * 0.2;

    for (int j = 0; j < ctx.ny; j++) {
      for (int i = 0; i < ctx.nx; i++) {
        const int igrid = i + j * ctx.nx;
        const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
        const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];

        const Real rhoramp = 0.5 * (tanh((y - y1) / a) - tanh((y - y2) / a));
        Real rho = ctx.rhol + rhoramp * (ctx.rhou / ctx.rhol - 1.);
        const Real vx = ctx.vxl * (2. * rhoramp - 1);
        const Real vy = ctx.vyl * sin(2. * M_PI * x) *
                        (exp(-(y - y1) * (y - y1) / sigma2) + exp(-(y - y2) * (y - y2) / sigma2));

        Real P0 = 10;
        Real eint0 = 0.;
        EOS(P0, rho, eint0, h, cs, dpdrho, dpde, 0, 1);
        eint = eint0;
        const Real etot = eint + 0.5 * (pow(vx, 2) + pow(vy, 2) + pow(0.0, 2));

        SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etot, eint);
        SetMHDCellFields2D(g, ctx, igrid, ctx.bxu + rhoramp * (ctx.bxl - ctx.bxu),
                           ctx.byu + rhoramp * (ctx.byl - ctx.byu));
        if (ctx.use_colour) {
          g.BaryonField[ctx.iZ][igrid] = 1. - rhoramp;
        }
      }
    }
    return SUCCESS;
  }

  // Purpose: Initializes 2D MHD rotor, blast-wave, and shock test problems
  // (MHD2DProblemType 1, 2, 5, 6, 7, and 8) on the target grid.
  //
  // Physics & Discretization:
  //   - Type 1: Toth (2000) MHD rotor with solid-body core (r < 0.1), linear
  //     taper shell (0.1 <= r < 0.115), and static ambient medium.
  //   - Type 2: Gardiner & Stone (2005) circular overpressured MHD blast wave.
  //   - Type 5: Rault, Chiavassa & Donat (2003) Mach-2 shock-vortex interaction.
  //   - Type 6/7: Fryxell et al. (2000) spherical/cylindrical Sedov-Taylor blasts.
  //   - Type 8: Standing Mach-2 shock with upstream box density perturbation
  //     for odd-even coupling diagnostics.
  //
  // Steps:
  //   1. Type 1: Initialize rotor core, taper ring, and ambient B fields.
  //   2. Type 2: Initialize circular high-pressure blast core and uniform CT B.
  //   3. Type 5: Initialize Mach-2 Rankine-Hugoniot shock and composite vortex.
  //   4. Type 6 & 7: Initialize spherical or cylindrical Sedov-Taylor blasts.
  //   5. Type 8: Initialize ramped standing shock + upstream density kick.
  static int InitShockBlastRotorTests(grid &g, MHD2DInitCtx &ctx) {
    Real eint, h, cs, dpdrho, dpde, etot;

    if (ctx.problem_type == 1) {
      // Step 1: Toth (2000) MHD rotor test.
      const FLOAT r0 = 0.1, r1 = 0.115;
      Real rho0 = 10.0, rho1 = 1.0, pres = 1.0;
      const Real v0 = 2.0, Bx0 = 5. / sqrt(4. * M_PI);

      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          const FLOAT r = sqrt(pow(x - 0.5, 2) + pow(y - 0.5, 2));

          if (r < r0) {
            // Rigidly rotating core (r < r0 = 0.1) at high density rho0 = 10.
            const Real vx = -v0 * (y - 0.5) / r0;
            const Real vy = v0 * (x - 0.5) / r0;
            EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            etot = eint + 0.5 * (pow(vx, 2) + pow(vy, 2)) + 0.5 * Bx0 * Bx0 / rho0;
            SetHydroCellFields2D(g, ctx, igrid, rho0, vx, vy, etot, eint);
            SetMHDCellFields2D(g, ctx, igrid, Bx0, 0.0);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, ctx.byl);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = 1.0;
            }
          } else if (r < r1) {
            // Linear Toth taper shell (r0 <= r < r1 = 0.115) matching ambient state.
            const FLOAT f = (r1 - r) / (r1 - r0);
            const Real rho = 1.0 + 9.0 * f;
            const Real vx = -f * v0 * (y - 0.5) / r;
            const Real vy = f * v0 * (x - 0.5) / r;
            EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            etot = eint + 0.5 * (pow(vx, 2) + pow(vy, 2)) + 0.5 * Bx0 * Bx0 / (1.0 + 9.0 * f);
            SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etot, eint);
            SetMHDCellFields2D(g, ctx, igrid, Bx0, 0.0);
            SetCTFaceFields2D(g, ctx, i, j, ctx.bxl, 0.0);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = tiny_number;
            }
          } else {
            EOS(pres, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            etot = eint + 0.5 * Bx0 * Bx0 / rho1;
            SetHydroCellFields2D(g, ctx, igrid, rho1, 0.0, 0.0, etot, eint);
            // Ambient branch sets cell B fields directly (matching original implementation).
            g.BaryonField[ctx.iBx][igrid] = Bx0;
            g.BaryonField[ctx.iBy][igrid] = 0.0;
            g.BaryonField[ctx.iBz][igrid] = 0.0;
            g.BaryonField[ctx.iPhi][igrid] = 0.0;
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = tiny_number;
            }
          }
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 2) {
      // Step 2: Gardiner & Stone (2005) MHD blast wave.
      const FLOAT r0 = 0.125;
      Real rho0 = 1.0, pres0 = 100.0, pres1 = 1.0;
      Real Bx0 = 10.0 / sqrt(2), By0 = 10.0 / sqrt(2);
      if (!ctx.is_mhd) {
        Bx0 = By0 = 0.;
      }
      ctx.set_uniform_ct = true;
      ctx.uniform_ct_bx = ctx.bxu;
      ctx.uniform_ct_by = ctx.byu;

      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          const FLOAT r = sqrt(pow(x, 2) + pow(y, 2));

          SetMHDCellFields2D(g, ctx, igrid, Bx0, By0);
          if (r < r0) {
            EOS(pres0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            etot = eint + 0.5 * (Bx0 * Bx0 + By0 * By0) / rho0;
            SetHydroCellFields2D(g, ctx, igrid, rho0, 0.0, 0.0, etot, eint);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = 1.0;
            }
          } else {
            EOS(pres1, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
            etot = eint + 0.5 * (Bx0 * Bx0 + By0 * By0) / rho0;
            SetHydroCellFields2D(g, ctx, igrid, rho0, 0.0, 0.0, etot, eint);
            if (ctx.use_colour) {
              g.BaryonField[ctx.iZ][igrid] = tiny_number;
            }
          }
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 5) {
      // Step 3: Rault, Chiavassa & Donat (2003) shock-vortex interaction.
      const Real rho0 = 1.0, cs0 = 1.0;
      const Real p0 = rho0 * cs0 * cs0;
      const Real eint0 = p0 / ((Gamma - 1.0) * rho0);
      eint = eint0;
      const Real Bx = 0.0;

      // Parameters for the composite vortex tube
      const FLOAT b = 0.175, a = 0.075;
      const Real Mv = 1.7;
      const Real a2 = a * a, b2 = b * b;
      const Real c2 = rho0 * pow(b, 2.0 * Mv * Mv * a2 * b2 / pow(a2 - b2, 2));
      const Real c1 =
          c2 * exp(-0.5 * Mv * Mv + Mv * Mv * a2 / pow(a2 - b2, 2) *
                                        (0.5 * a2 - 2.0 * b2 * log(a) - 0.5 * b2 * b2 / a2));

      // Parameters for the stationary Mach-2 shock at x = xs
      const Real Ms = 2;
      const Real rho1 = rho0 / ((Gamma - 1.0) / (Gamma + 1.0) + 2.0 / ((Gamma + 1.0) * Ms * Ms));
      const Real v1 =
          cs0 * sqrt((2.0 + (Gamma - 1.0) * Ms * Ms) / (2.0 * Gamma * Ms * Ms - Gamma + 1));
      const Real v0 = Ms * cs0;
      const FLOAT xc = 0.2, yc = 0.5, xs = 0.4;

      ctx.set_uniform_ct = true;
      ctx.uniform_ct_bx = ctx.bxl;
      ctx.uniform_ct_by = ctx.byl;

      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          const FLOAT r = sqrt(pow(x - xc, 2) + pow(y - yc, 2));
          const Real sintheta = (y - yc) / r;
          const Real costheta = (x - xc) / r;

          if (r > b && x < xs) {
            // Upstream uniform pre-shock state outside vortex radius b.
            etot = eint0 + 0.5 * v0 * v0;
            SetHydroCellFields2D(g, ctx, igrid, rho0, v0, 0.0, etot, eint);
            if (ctx.is_mhd) {
              g.BaryonField[ctx.ietot][igrid] += 0.5 * (Bx * Bx) / rho0;
            }
          }
          if (r > b && x > xs) {
            // Downstream Rankine-Hugoniot post-shock state outside vortex radius b.
            etot = eint0 + 0.5 * v1 * v1;
            SetHydroCellFields2D(g, ctx, igrid, rho1, v1, 0.0, etot, eint);
            if (ctx.is_mhd) {
              g.BaryonField[ctx.ietot][igrid] += 0.5 * (Bx * Bx) / rho0;
            }
          }
          if (r <= b && r >= a) {
            // Annular composite vortex ring (a <= r <= b) advecting at v0.
            const Real rho = c2 * exp(Mv * Mv * a2 / pow(a2 - b2, 2) *
                                      (0.5 * r * r - 2.0 * b2 * log(r) - 0.5 * b2 * b2 / (r * r)));
            const Real vth = Mv * cs0 * a / (a2 - b2) * (r - b2 / r);
            const Real vx = -vth * sintheta + v0;
            const Real vy = vth * costheta;
            etot = eint0 + 0.5 * pow(vx, 2) + 0.5 * pow(vy, 2);
            SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etot, eint);
            if (ctx.is_mhd) {
              g.BaryonField[ctx.ietot][igrid] += 0.5 * (Bx * Bx) / rho;
            }
          }
          if (r < a) {
            const Real rho = c1 * exp(0.5 * Mv * Mv * r * r / a2);
            const Real vth = Mv * cs0 * r / a;
            const Real vx = -vth * sintheta + v0;
            const Real vy = vth * costheta;
            etot = eint0 + 0.5 * pow(vx, 2) + 0.5 * pow(vy, 2);
            SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etot, eint);
            if (ctx.is_mhd) {
              g.BaryonField[ctx.ietot][igrid] += 0.5 * (Bx * Bx) / rho;
            }
          }
          SetMHDCellFields2D(g, ctx, igrid, Bx, 0.0);
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 6 || ctx.problem_type == 7) {
      // Step 4: Fryxell et al. (2000) spherical (6) or cylindrical (7) Sedov-Taylor blast.
      const Real E0 = 1.0;
      const FLOAT r0 = (ctx.problem_type == 6) ? 0.06 : 0.02;
      Real P0 = (ctx.problem_type == 6) ? (3.0 * (Gamma - 1.0) * E0 / (4.0 * M_PI * pow(r0, 3)))
                                        : (3.0 * (Gamma - 1.0) * E0 / (3.0 * M_PI * pow(r0, 2)));
      Real rho0 = 1.0;
      Real P1 = 1e-5;

      ctx.set_uniform_ct = true;
      ctx.uniform_ct_bx = ctx.bxl;
      ctx.uniform_ct_by = ctx.byl;

      for (int j = 0; j < ctx.ny; j++) {
        const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j] - 0.5;
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i] - 0.5;
          const FLOAT r = sqrt(x * x + y * y);

          if (r <= r0) {
            EOS(P0, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          } else {
            EOS(P1, rho0, eint, h, cs, dpdrho, dpde, 0, 1);
          }
          SetHydroCellFields2D(g, ctx, igrid, rho0, 0.0, 0.0, eint, eint);
          SetMHDCellFields2D(g, ctx, igrid, ctx.bxl, ctx.byl);
          if (ctx.problem_type == 6 && ctx.is_mhd_rk) {
            g.BaryonField[ctx.ietot][igrid] +=
                0.5 * (ctx.bxl * ctx.bxl + ctx.byl * ctx.byl) / g.BaryonField[ctx.iden][igrid];
          }
        }
      }
      return SUCCESS;
    }

    // Step 5: Standing shock with odd-even coupling perturbation (MHD2DProblemType == 8).
    const Real rho0 = 1.0, cs0 = 1.0;
    const Real p0 = rho0 * cs0 * cs0;
    const Real Bx = ctx.bxl;
    const Real Ms = 2;
    const Real rho1 = rho0 / (1 - 2 / (Gamma + 1) * (1 - 1 / Ms / Ms));
    const Real v1 =
        cs0 * sqrt((2.0 + (Gamma - 1.0) * Ms * Ms) / (2.0 * Gamma * Ms * Ms - Gamma + 1));
    const Real v0 = Ms * cs0;
    const Real eint0 = p0 / ((Gamma - 1.0) * rho0);
    const Real eint1 = eint0;  // isothermal so same specific energy
    const FLOAT xs = 0.6, delx = 0.001;

    ctx.set_uniform_ct = true;
    ctx.uniform_ct_bx = ctx.bxl;
    ctx.uniform_ct_by = 0.0;

    for (int j = 0; j < ctx.ny; j++) {
      for (int i = 0; i < ctx.nx; i++) {
        const int igrid = i + j * ctx.nx;
        const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
        const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];

        SetMHDCellFields2D(g, ctx, igrid, Bx, 0.0);

        const Real ramp = 1. / ((1. + exp(-2 / delx * (x - xs))));
        const Real rho = rho0 + ramp * (rho1 - rho0);
        const Real vx = v0 + ramp * (v1 - v0);
        etot = eint0 + 0.5 * pow(v0 + ramp * (v1 - v0), 2);
        SetHydroCellFields2D(g, ctx, igrid, rho, vx, 0.0, etot, eint0 + ramp * (eint1 - eint0));
        if (ctx.is_mhd) {
          g.BaryonField[ctx.ietot][igrid] += 0.5 * (Bx * Bx) / g.BaryonField[ctx.iden][igrid];
        }
        // Perturb density in small box ahead of shock to seed odd-even instability.
        if ((y > .45) && (y < .55) && (x < 0.9 * xs) && (x > 0.8 * xs)) {
          g.BaryonField[ctx.iden][igrid] += 1e-4 * rho0;
        }
      }
    }
    return SUCCESS;
  }

  // Purpose: Initializes 2D wave, acoustic-blast, blob, and colliding-flow
  // test problems (MHD2DProblemType 11, 12, 13, 14, and 15) on the target grid.
  //
  // Physics & Discretization:
  //   - Type 11: Uniform density with sinusoidal vx shear (0.5*cos(2*pi*y)).
  //   - Type 12: Dual spherical overpressured sound-wave launchers at (0.3, 0.5)
  //     and (0.7, 0.5) with smooth exponential ramps of width RampWidth.
  //   - Type 13: Spherical cloud (r0 = 0.075 at (0.5, 0.5)) overrun by Mach-10 flow.
  //   - Type 14: Wengen 2 colliding flow with modulated shear perturbation at y = 0.5.
  //   - Type 15: Uniform density with sinusoidal (cos(2*pi*x) + 1) B-field wave.
  //
  // Steps:
  //   1. Mark uniform CT face values (Bxl, Byl) shared by Types 11..15.
  //   2. Type 11: Set uniform unit-sound-speed background + sinusoidal shear.
  //   3. Type 12: Compute dual-sphere pressure ramp + sinusoidal shear.
  //   4. Type 13: Compute ramped spherical cloud density and velocity profile.
  //   5. Type 14: Compute Wengen 2 colliding-flow ramp, perturbation, and B field.
  //   6. Type 15: Compute sinusoidal B-field profile with EOS-selected pressure.
  static int InitWaveBlobCollidingFlowTests(grid &g, MHD2DInitCtx &ctx) {
    Real pres, eintl, h, cs, dpdrho, dpde;

    // Step 1: All tests in this family share uniform CT face values (Bxl, Byl).
    ctx.set_uniform_ct = true;
    ctx.uniform_ct_bx = ctx.bxl;
    ctx.uniform_ct_by = ctx.byl;

    if (ctx.problem_type == 11) {
      // Step 2: Uniform density with sinusoidal shear velocity.
      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];
          Real rho = 1.;
          pres = rho / Gamma;  // sound speed = 1
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
          const Real vx = 0.5 * cos(2.0 * M_PI * y);
          const Real vy = 0.;
          const Real etotl = eintl + 0.5 * (vx * vx + vy * vy) +
                             0.5 * (ctx.bxl * ctx.bxl + ctx.byl * ctx.byl) / rho;

          SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etotl, ctx.pl / ((Gamma - 1.0) * rho));
          SetMHDCellFields2D(g, ctx, igrid, ctx.bxl, ctx.byl);
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 12) {
      // Step 3: Dual spherical overpressured sound-wave regions.
      const Real r0 = 0.05;
      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];

          Real rad = sqrt(pow(y - 0.5, 2) + pow(x - 0.3, 2));
          Real ramp = 1. / ((1. + exp((-2 * (rad - r0) / ctx.ramp_width))));
          rad = sqrt(pow(y - 0.5, 2) + pow(x - 0.7, 2));
          ramp *= 1. / ((1. + exp((-2 * (rad - r0) / ctx.ramp_width))));

          Real rho = 1.;
          // Reuse pu as fractional perturbation keeping cs = 1 outside spheres.
          const Real P0 = rho / Gamma;
          pres = ctx.pu * P0 + ramp * (P0 - ctx.pu * P0);
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);
          const Real vx = 0.5 * cos(2.0 * M_PI * y);
          const Real vy = 0.;
          const Real etotl = eintl + 0.5 * (vx * vx + vy * vy) +
                             0.5 * (ctx.bxl * ctx.bxl + ctx.byl * ctx.byl) / rho;

          SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etotl, ctx.pl / ((Gamma - 1.0) * rho));
          SetMHDCellFields2D(g, ctx, igrid, ctx.bxl, ctx.byl);
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 13) {
      // Step 4: Blob test (spherical cloud overrun by Mach-10 shock).
      const Real r0 = 0.075;
      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];

          const Real rad = sqrt(pow(y - 0.5, 2) + pow(x - 0.5, 2));
          const Real ramp = 1. / ((1. + exp((-2 * (rad - r0) / ctx.ramp_width))));
          Real rho = ctx.rhol + ramp * (ctx.rhou - ctx.rhol);
          pres = ctx.rhol / Gamma;  // sound speed = 1 in medium
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);

          const Real vx = ctx.vxl + ramp * (ctx.vxu - ctx.vxl);
          const Real vy = ctx.vyl * (x - 0.5);
          const Real etotl = eintl + 0.5 * (vx * vx + vy * vy) +
                             0.5 * (ctx.bxl * ctx.bxl + ctx.byl * ctx.byl) / rho;

          SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etotl, pres / ((Gamma - 1.0) * rho));
          SetMHDCellFields2D(g, ctx, igrid, ctx.bxl, ctx.byl);
        }
      }
      return SUCCESS;
    }

    if (ctx.problem_type == 14) {
      // Step 5: Wengen 2 colliding flow test (Tom Abel, Sept 2010).
      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          const int igrid = i + j * ctx.nx;
          const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
          const FLOAT y = g.CellLeftEdge[1][j] + 0.5 * g.CellWidth[1][j];

          const Real ramp = 1. / (1. + exp(-2 / ctx.ramp_width * (y - 0.5)));
          Real rho = ctx.rhol + ramp * (ctx.rhou - ctx.rhol);
          pres = (EOSType > 0) ? IsothermalSoundSpeed * IsothermalSoundSpeed * rho
                               : IsothermalSoundSpeed * IsothermalSoundSpeed * rho;
          EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);

          const Real f =
              cos(2. * M_PI * x * 10.) * exp(-fabs(y - 0.5) * 10.) * cos(2. * M_PI * x * 3);
          const Real vx = f * (ctx.vxl + ramp * (ctx.vxu - ctx.vxl));
          const Real vy = ctx.vyl + ramp * (ctx.vyu - ctx.vyl);
          const Real bx = ctx.bxl + ramp * (ctx.bxu - ctx.bxl);
          const Real by = ctx.byl + ramp * (ctx.byu - ctx.byl);
          const Real etotl = eintl + 0.5 * (vx * vx + vy * vy) + 0.5 * (bx * bx + by * by) / rho;

          SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etotl, pres / ((Gamma - 1.0) * rho));
          SetMHDCellFields2D(g, ctx, igrid, bx, by);
        }
      }
      return SUCCESS;
    }

    // Step 6: Simple sinusoidal B field (MHD2DProblemType == 15).
    for (int j = 0; j < ctx.ny; j++) {
      for (int i = 0; i < ctx.nx; i++) {
        const int igrid = i + j * ctx.nx;
        const FLOAT x = g.CellLeftEdge[0][i] + 0.5 * g.CellWidth[0][i];
        Real rho = ctx.rhol;
        pres = (EOSType > 0) ? IsothermalSoundSpeed * IsothermalSoundSpeed * rho : rho / Gamma;
        EOS(pres, rho, eintl, h, cs, dpdrho, dpde, 0, 1);

        const Real f = cos(2. * M_PI * x) + 1.;
        const Real vx = 0.;
        const Real vy = 0.;
        const Real bx = ctx.bxl * f;
        const Real by = ctx.byl * f;
        const Real etotl = eintl + 0.5 * (vx * vx + vy * vy) + 0.5 * (bx * bx + by * by) / rho;

        SetHydroCellFields2D(g, ctx, igrid, rho, vx, vy, etotl, pres / ((Gamma - 1.0) * rho));
        SetMHDCellFields2D(g, ctx, igrid, bx, by);
      }
    }
    return SUCCESS;
  }

  // Finalizes 2D Constrained Transport staggered MagneticField faces when uniform
  // CT components were deferred by the problem initializer, then computes
  // cell-centered BaryonField[iBx..iBz] via CenterMagneticField() unless disabled
  // (MHD2DProblemType == 16).
  static void FinalizeMHD2DFieldsFromPrimitives(grid &g, const MHD2DInitCtx &ctx) {
    if (!ctx.is_mhd_ct) {
      return;
    }
    if (ctx.set_uniform_ct) {
      for (int j = 0; j < ctx.ny; j++) {
        for (int i = 0; i < ctx.nx; i++) {
          SetCTFaceFields2D(g, ctx, i, j, ctx.uniform_ct_bx, ctx.uniform_ct_by);
        }
      }
    }
    if (ctx.center_magnetic_field) {
      g.CenterMagneticField();
    }
  }
};

}  // namespace init
}  // namespace enzo

// Purpose: Grid-level dispatcher initializing 2D hydro and MHD test problems
// (MHD2DProblemType 0..16) on this grid patch.
//
// Role in Pipeline:
//   Called during hierarchy startup and initial AMR refinement by
//   MHD2DTestInitialize(). Registers the Hydro/RK/MHD/SNColour FieldSchema,
//   allocates grid baryon/magnetic buffers on the owning MPI rank, and
//   delegates field population to the four problem-family helpers on
//   enzo::init::MHD2DInitializeAccess followed by CT field finalization.
//
// Steps:
//   1. Build and apply the HydroRK field schema and resolve field indices.
//   2. Return early if non-local rank or SetBaryonFields == 0; else AllocateGrids.
//   3. Populate MHD2DInitCtx and dispatch by MHD2DProblemType to one of the
//      four problem-family initializers.
//   4. Run FinalizeMHD2DFieldsFromPrimitives for CT face fill and averaging.
int grid::MHD2DTestInitializeGrid(int MHD2DProblemType, int UseColour, Real RampWidth, Real rhol,
                                  Real rhou, Real vxl, Real vxu, Real vyl, Real vyu, Real pl,
                                  Real pu, Real Bxl, Real Bxu, Real Byl, Real Byu,
                                  int SetBaryonFields) {
  // Step 1: Register baryon field schema and resolve slot indices.
  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_mhd = true;
  schema_opts.mhd_when_use_mhd = true;
  schema_opts.include_phip = true;
  schema_opts.include_sn_colour = (UseColour != 0);
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
  this->ApplyFieldSchema(schema);

  const int iden = schema.find_or_zero(Density);
  const int ivx = schema.find_or_zero(Velocity1);
  const int ivy = schema.find_or_zero(Velocity2);
  const int ivz = schema.find_or_zero(Velocity3);
  const int ietot = schema.find_or_zero(TotalEnergy);
  const int ieint = schema.find_or_zero(InternalEnergy);
  const int iBx = schema.find_or_zero(Bfield1);
  const int iBy = schema.find_or_zero(Bfield2);
  const int iBz = schema.find_or_zero(Bfield3);
  const int iPhi = schema.find_or_zero(PhiField);
  const int iZ = schema.find_or_zero(SNColour);

  // Step 2: Skip allocation/fill on remote ranks or metadata-only passes.
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }
  if (SetBaryonFields == 0) {
    return SUCCESS;
  }

  AllocateGrids();

  // Step 3: Populate context and dispatch to the matching problem-family helper.
  enzo::init::MHD2DInitCtx ctx;
  ctx.problem_type = MHD2DProblemType;
  ctx.use_colour = UseColour;
  ctx.ramp_width = RampWidth;
  ctx.rhol = rhol;
  ctx.rhou = rhou;
  ctx.vxl = vxl;
  ctx.vxu = vxu;
  ctx.vyl = vyl;
  ctx.vyu = vyu;
  ctx.pl = pl;
  ctx.pu = pu;
  ctx.bxl = Bxl;
  ctx.bxu = Bxu;
  ctx.byl = Byl;
  ctx.byu = Byu;
  ctx.iden = iden;
  ctx.ivx = ivx;
  ctx.ivy = ivy;
  ctx.ivz = ivz;
  ctx.ietot = ietot;
  ctx.ieint = ieint;
  ctx.iBx = iBx;
  ctx.iBy = iBy;
  ctx.iBz = iBz;
  ctx.iPhi = iPhi;
  ctx.iZ = iZ;
  ctx.nx = GridDimension[0];
  ctx.ny = GridDimension[1];
  ctx.is_mhd_rk = (HydroMethod == MHD_RK);
  ctx.is_mhd_ct = enzo::hydro::is_mhd_ct(HydroMethod);
  ctx.is_mhd = enzo::hydro::is_mhd(HydroMethod);

  // Dispatch to the physical problem-family initializer matching MHD2DProblemType.
  int status = SUCCESS;
  switch (MHD2DProblemType) {
    case 0:
    case 10:
      status = enzo::init::MHD2DInitializeAccess::InitRayleighTaylorTests(*this, ctx);
      break;
    case 3:
    case 4:
    case 9:
    case 16:
      status = enzo::init::MHD2DInitializeAccess::InitKelvinHelmholtzTests(*this, ctx);
      break;
    case 1:
    case 2:
    case 5:
    case 6:
    case 7:
    case 8:
      status = enzo::init::MHD2DInitializeAccess::InitShockBlastRotorTests(*this, ctx);
      break;
    case 11:
    case 12:
    case 13:
    case 14:
    case 15:
      status = enzo::init::MHD2DInitializeAccess::InitWaveBlobCollidingFlowTests(*this, ctx);
      break;
    default:
      break;
  }

  if (status == FAIL) {
    return FAIL;
  }

  // Step 4: Finalize staggered CT magnetic faces and cell-centered B fields.
  enzo::init::MHD2DInitializeAccess::FinalizeMHD2DFieldsFromPrimitives(*this, ctx);
  return SUCCESS;
}
