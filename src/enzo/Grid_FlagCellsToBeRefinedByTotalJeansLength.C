/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY THE JEAN'S CRITERION)
/
/  written by: Tom Abel 
/  date:       October 2010
/  modified1:  
/
/  PURPOSE: Refine on the Jeans length determined from the inertial tensor
/           rather than purely the baryons own self-gravity
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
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
#include "EnzoGridContext.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "phys_constants.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(smooth2)(Real *source, Real *dest, int *ndim, int *sdim1, int *sdim2,
                                      int *sdim3);

// Purpose:
//   Flags AMR grid cells where the cell width exceeds the total-potential Jeans length divided
//   by RefineByJeansLengthSafetyFactor, preventing artificial gravitational fragmentation.
//
// Physics & Discretization:
//   Computes an effective gravitating density MaxDensity from the 3D Hessian determinant of the
//   gravitational potential Phi (rho_eff = det(H(Phi))^(1/3) / (GravitationalConstant * dx^2)
//   when det > 0, floored by local baryon density BaryonField[DensNum]), capturing dark-matter
//   and tidal contributions alongside gas self-gravity. Flags cells where
//   dx^2 > (pi * k_B / (G * rho_units * m_H * L_units^2 * S^2)) * T / MaxDensity for ideal gas
//   (EOSType == 0, or 4*pi^2 / G for ProblemType 60/61), or where
//   dx^2 > (pi * v_units^2 / (G * rho_units * L_units^2 * S^2)) * c_s^2 / MaxDensity using
//   enzo::eos::eval for non-ideal or barotropic equations of state (EOSType != 0).
//
// Algorithm Steps:
//   Step 1: Validate locality, FlaggingField, and baryon fields; ensure host residency and
//           build the hydro+MHD physics context.
//   Step 2: Allocate ScratchScope arrays and compute/clamp gas temperature (EOSType == 0).
//   Step 3: Extract Phi from PotentialField (cropped from GravitatingMassField) or
//           GravPotential and compute the 3D Hessian determinant to bound MaxDensity.
//   Step 4: Evaluate the Jeans-length refinement criterion across active cells for ideal-gas
//           or general EOS physics.
//   Step 5: Normalize FlaggingField to {0, 1} and return the count of flagged cells.
//
// Residency & Invariants:
//   Host-only CPU execution; calls RequireOnHost for baryons, optional PotentialField, and
//   FlaggingField (when gpu_active()). Requires PotentialField or GravPotential populated on
//   host and clamps 3D Hessian indices to [1, GridDimension - 2] to stay within grid bounds.
int grid::FlagCellsToBeRefinedByTotalJeansLength() {
  // Step 1: Validate locality, FlaggingField, and baryon count; sync host fields & context.
  if (MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  std::uint32_t host_mask = enzo::target::kBaryons;
  if (PotentialField != NULL) {
    host_mask |= enzo::target::kPotential;
  }
  this->RequireOnHost(host_mask, enzo::target::AccessMode::kReadOnly);
  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }

  int i;

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(true, false, true));
  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int GENum = ctx.hydro.GE;
  const int TENum = ctx.hydro.TE;
  const int Vel1Num = ctx.hydro.Vel1;
  const int Vel2Num = ctx.hydro.Vel2;
  const int Vel3Num = ctx.hydro.Vel3;
  const int B1Num = ctx.mhd.B1;
  const int B2Num = ctx.mhd.B2;
  const int B3Num = ctx.mhd.B3;
  const Real DensityUnits = ctx.units.DensityUnits;
  const Real LengthUnits = ctx.units.LengthUnits;
  const Real VelocityUnits = ctx.units.VelocityUnits;

  // Step 2: Allocate ScratchScope arrays and compute/clamp temperature for EOSType == 0.
  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);

  Real *temperature = NULL;
  if (ProblemType != 60 && ProblemType != 61 && EOSType == 0) {  //AK
    temperature = scratch.alloc<Real>(n_cells);
    if (JeansRefinementColdTemperature > 0.0) {
      for (i = 0; i < size; i++)
        temperature[i] = JeansRefinementColdTemperature;
    } else {
      if (this->ComputeTemperatureField(temperature) == FAIL)
        ENZO_FAIL("Error in grid->ComputeTemperature.");
      for (i = 0; i < size; i++)
        temperature[i] = enzo::max(JeansRefinementColdTemperature, temperature[i]);
    }
  }

  // set up temporary array to hold maximal relevant densities as computed from acceleration gradients
  Real *MaxDensity = scratch.alloc<Real>(n_cells);
  for (i = 0; i < size; i++) {
    MaxDensity[i] = BaryonField[DensNum][i];
  }

  // Step 3: Copy Phi from PotentialField or GravPotential and bound MaxDensity via 3D Hessian.
  FLOAT CellWidthSquared = CellWidth[0][0] * CellWidth[0][0];
  int j, jj, k, index;
  Real rhox, rhoy, rhoz, rhoxy, rhoxz, rhoyz;

  Real *Phi = scratch.alloc<Real>(n_cells);
  if (PotentialField != NULL) {
    int Off[MAX_DIMENSION] = {0, 0, 0};
    for (int dim = 0; dim < GridRank; dim++) {
      Off[dim] = (GravitatingMassFieldDimension[dim] - GridDimension[dim]) / 2;
      if (Off[dim] < 0 || GridDimension[dim] + Off[dim] > GravitatingMassFieldDimension[dim]) {
        ENZO_FAIL("FlagCellsToBeRefinedByTotalJeansLength: invalid PotentialField dimensions.\n");
      }
    }
    jj = 0;
    for (k = 0; k < GridDimension[2]; k++) {
      for (j = 0; j < GridDimension[1]; j++) {
        index = (((k + Off[2]) * GravitatingMassFieldDimension[1]) + (j + Off[1])) *
                    GravitatingMassFieldDimension[0] +
                Off[0];
        for (i = 0; i < GridDimension[0]; i++, index++) {
          Phi[jj++] = PotentialField[index];
        }
      }
    }
  } else {
    const int GPotNum = FindField(GravPotential, FieldType, NumberOfBaryonFields);
    if (GPotNum < 0 || BaryonField[GPotNum] == NULL) {
      ENZO_FAIL(
          "FlagCellsToBeRefinedByTotalJeansLength requires PotentialField (enable SelfGravity = 1, "
          "or set ComputePotential = 1 when refining above MaximumGravityRefinementLevel).\n");
    }
    for (i = 0; i < size; i++) {
      Phi[i] = BaryonField[GPotNum][i];
    }
  }

  // Evaluate second-order central-difference Hessian of Phi inside [1, GridDimension - 2].
  rhox = rhoy = rhoz = 0.;
  int ci, cj, ck, cind;
  if (GridRank == 3) {
    const int ks = enzo::max<int>(GridStartIndex[2], 1);
    const int ke = enzo::min<int>(GridEndIndex[2], GridDimension[2] - 2);
    const int js = enzo::max<int>(GridStartIndex[1], 1);
    const int je = enzo::min<int>(GridEndIndex[1], GridDimension[1] - 2);
    const int is = enzo::max<int>(GridStartIndex[0], 1);
    const int ie = enzo::min<int>(GridEndIndex[0], GridDimension[0] - 2);
    for (k = ks; k <= ke; k++) {
      for (j = js; j <= je; j++) {
        for (i = is; i <= ie; i++) {
          index = GRIDINDEX_NOGHOST(i, j, k);

          ci = i;
          cj = j;
          ck = k;
          cind = index;  //  <-  would do this if BC would be correct

          rhox = (Phi[GRIDINDEX_NOGHOST(ci + 1, cj, ck)] + Phi[GRIDINDEX_NOGHOST(ci - 1, cj, ck)] -
                  2. * Phi[cind]);
          rhoy = (Phi[GRIDINDEX_NOGHOST(ci, cj + 1, ck)] + Phi[GRIDINDEX_NOGHOST(ci, cj - 1, ck)] -
                  2. * Phi[cind]);
          rhoz = (Phi[GRIDINDEX_NOGHOST(ci, cj, ck + 1)] + Phi[GRIDINDEX_NOGHOST(ci, cj, ck - 1)] -
                  2. * Phi[cind]);
          rhoxy = (Phi[GRIDINDEX_NOGHOST(ci + 1, cj + 1, ck)] +
                   Phi[GRIDINDEX_NOGHOST(ci - 1, cj - 1, ck)] -
                   Phi[GRIDINDEX_NOGHOST(ci + 1, cj - 1, ck)] -
                   Phi[GRIDINDEX_NOGHOST(ci - 1, cj + 1, ck)]) /
                  4;
          rhoyz = (Phi[GRIDINDEX_NOGHOST(ci, cj + 1, ck + 1)] +
                   Phi[GRIDINDEX_NOGHOST(ci, cj - 1, ck - 1)] -
                   Phi[GRIDINDEX_NOGHOST(ci, cj - 1, ck + 1)] -
                   Phi[GRIDINDEX_NOGHOST(ci, cj + 1, ck - 1)]) /
                  4;
          rhoxz = (Phi[GRIDINDEX_NOGHOST(ci + 1, cj, ck + 1)] +
                   Phi[GRIDINDEX_NOGHOST(ci - 1, cj, ck - 1)] -
                   Phi[GRIDINDEX_NOGHOST(ci + 1, cj, ck - 1)] -
                   Phi[GRIDINDEX_NOGHOST(ci - 1, cj, ck + 1)]) /
                  4;

          double det = 0.;
          det = rhox * rhoy * rhoz + rhoxy * rhoyz * rhoxz + rhoxz * rhoxy * rhoyz -
                rhoxz * rhoy * rhoxz - rhoxy * rhoxy * rhoz - rhox * rhoyz * rhoyz;
          if (det > 0.)
            MaxDensity[index] = pow(det, 0.33334) / GravitationalConstant / CellWidthSquared;

          MaxDensity[index] = enzo::max(MaxDensity[index], BaryonField[DensNum][index]);
        }
      }
    }
  }

  // Step 4: Precompute Jeans-length scale factors (l_J^2 = pi k_B T / (G rho m_H)) and flag.
  FLOAT JLSquared = (double(pi * kboltz / GravConst) / (double(DensityUnits) * double(mh))) /
                    (double(LengthUnits) * double(LengthUnits));

  if (ProblemType == 60 || ProblemType == 61)
    JLSquared = double(4.0 * pi * pi) / GravitationalConstant;  //AK

  /* Decrease the effective Jeans length by RefineByJeansLengthSafetyFactor. */

  const FLOAT safety_sq = enzo::pow(RefineByJeansLengthSafetyFactor, 2);
  JLSquared /= safety_sq;

  const FLOAT jl_cs2_factor = (double(pi) / (double(GravConst) * double(DensityUnits))) *
                              (double(VelocityUnits) * double(VelocityUnits)) /
                              (double(LengthUnits) * double(LengthUnits) * double(safety_sq));
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_barotropic_eos = enzo::eos::is_barotropic(EOSType);
  const bool use_dual = (DualEnergyFormalism != 0);
  const enzo::eos::Params eos_params = enzo::eos::make_params(
      EOSType,
      enzo::eos::UnitScale{static_cast<double>(DensityUnits), static_cast<double>(VelocityUnits)});

  // Evaluate dx^2 > L_J^2 / S^2 across active cells using T (EOSType == 0) or EOS c_s^2.
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        index = GRIDINDEX_NOGHOST(i, j, k);
        if (EOSType == 0) {
          const Real temp_val = (temperature != NULL) ? temperature[index] : Real(1);
          if (CellWidthSquared > JLSquared * temp_val / MaxDensity[index])
            FlaggingField[index]++;
        } else {
          // Isothermal, polytropic, and EOS=6 sound speed evaluated per cell at cell density.
          const Real rho_eval = BaryonField[DensNum][index];
          Real p = Real(0), eint = Real(0), h = Real(0), cs = Real(0), dpdrho = Real(0),
               dpde = Real(0);
          if (is_barotropic_eos) {
            enzo::eos::eval(p, rho_eval, eint, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic,
                            eos_params);
          } else {
            const Real vx = BaryonField[Vel1Num][index];
            const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][index] : Real(0);
            const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][index] : Real(0);
            const Real bx = is_mhd ? BaryonField[B1Num][index] : Real(0);
            const Real by = is_mhd ? BaryonField[B2Num][index] : Real(0);
            const Real bz = is_mhd ? BaryonField[B3Num][index] : Real(0);
            const Real ge_field = use_dual ? BaryonField[GENum][index] : Real(0);
            eint = enzo::eos::extract_internal_energy(BaryonField[TENum][index], ge_field, rho_eval,
                                                      vx, vy, vz, bx, by, bz, use_dual, is_mhd,
                                                      is_zeus);
            enzo::eos::eval(p, rho_eval, eint, h, cs, dpdrho, dpde,
                            enzo::eos::Mode::FromInternalEnergyRho, eos_params);
          }
          if (CellWidthSquared > (jl_cs2_factor * cs * cs) / MaxDensity[index])
            FlaggingField[index]++;
        }
      }
    };
  };

  // Step 5: Normalize FlaggingField to {0, 1} and return total flagged cells.
  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1) ? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  };

  return NumberOfFlaggedCells;
}
