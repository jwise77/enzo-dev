/***********************************************************************
/
/  GRID: ADD RADIO-MODE JET-LIKE FEEDBACK BASED ON STATIC SMBH
/
/  written by: Yuan Li and Greg Bryan
/  date:       December, 2011
/  modified1: 
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "EnzoSubgridKernels.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
extern Real ClusterSMBHColdGasMass;

// Purpose: Inject bipolar radio-mode AGN jet mass, momentum, and thermal energy around
// PointSourceGravityPosition and remove accreted cold disk gas (ProblemType == 108).
//
// Physics & discretization: Requires Zeus_Hydro. Distributes single-jet mass flow
// ClusterSMBHJetMdot (Msun/yr -> code units) across a Gaussian transverse disk profile of
// scale radius ClusterSMBHJetRadius / 2 (cells) and ramps jet speed up to JetVelocity over
// ClusterSMBHTramp (Myr). Partitioned into kinetic energy (ClusterSMBHKineticFraction) and
// thermal energy while preserving magnetic energy via update_mass_and_thermal_at_fixed_B.
//
// Algorithm steps:
//   Step 1: Verify Zeus_Hydro, ownership, level/switch guards, and resolve field indices.
//   Step 2: Convert units, bring kBaryons to host, and bound jet launch and disk boxes.
//   Step 3: If JetOnGrid, normalize Gaussian profile and inject bottom/top jet planes.
//   Step 4: On MaximumRefinementLevel, compute temperatures in scratch and deplete cold gas.
//
// Residency & invariants: Executes on ProcessorNumber == MyProcessorNumber using host
// baryon arrays (RequireOnHost kBaryons) and ScratchScope for temporary temperatures;
// shifts bottom-jet axial velocity by +1 along jet_dim for Zeus staggered faces.
int grid::ClusterSMBHFeedback(int level) {
  // Step 1: Validate Zeus_Hydro, ownership, level/switch guards, and field indices.
  if (HydroMethod != Zeus_Hydro)
    ENZO_FAIL("Error in HydroMethod. Please use Zeus.");

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* Return if not on most-refined level. */
  if (ClusterSMBHCalculateGasMass != 4 && level != MaximumRefinementLevel)
    return SUCCESS; /*jet is not on the most-refined level only for Bondi*/

  /* Return if using method 1 or 2 and Switch is off. */
  if (ClusterSMBHCalculateGasMass != 0 && ClusterSMBHFeedbackSwitch == FALSE)
    return SUCCESS;

  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL)  ///this or thisgrid
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");

  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool use_dual = (DualEnergyFormalism != 0);
  auto update_jet_cell_energy = [&](int idx, Real rho_new, Real ratio, Real e_add) {
    const Real ge_new = BaryonField[TENum][idx] * (Real(1.0) - ratio) + e_add / rho_new;
    const Real bx = is_mhd ? BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? BaryonField[B3Num][idx] : Real(0);
    Real *ge_ptr = use_dual ? &BaryonField[GENum][idx] : nullptr;
    enzo::eos::update_mass_and_thermal_at_fixed_B(
        rho_new, BaryonField[Vel1Num][idx], BaryonField[Vel2Num][idx], BaryonField[Vel3Num][idx],
        bx, by, bz, ge_new, BaryonField[TENum][idx], ge_ptr, use_dual, is_mhd, is_zeus);
  };

  // Step 2: Convert CGS units, sync kBaryons to host, and locate jet and disk index boxes.
  FLOAT JetLeftCorner[MAX_DIMENSION], JetRightCorner[MAX_DIMENSION];
  FLOAT JetCenter[MAX_DIMENSION];

  FLOAT DiskLeftCorner[MAX_DIMENSION], DiskRightCorner[MAX_DIMENSION];

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }
  MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  /* If Time is earlier than ClusterSMBHStartTime, return. */
  if (Time - ClusterSMBHStartTime < 0.0)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  int i, j, k, dim = 0;
  int jet_dim;  // z-axis (should make parameter?)
  jet_dim = ClusterSMBHJetDim % 3;
  Real JetScaleRadius;  // cellwidths
  Real
      JetMdot;  // Jet mass flow in SolarMass/year (need to convert units)-- gets value from parameter ClusterSMBHJetMdot
  Real JetVelocity;
  JetScaleRadius = ClusterSMBHJetRadius /
                   2.0;  //JetScaleRadius is half the radius of the jet launch region in cellwidths
  Real DiskRadius;       //ClusterSMBHDiskRadius = 0.5;  //ClusterSMBHDiskRadiu now a parameter
  DiskRadius = ClusterSMBHDiskRadius * kpc_cm / LengthUnits;  //from kpc to codeunits

  for (dim = 0; dim < GridRank; dim++) {
    JetCenter[dim] = PointSourceGravityPosition[dim];
    JetLeftCorner[dim] = JetCenter[dim];
    JetRightCorner[dim] = JetCenter[dim];
    if (dim != jet_dim) {
      JetLeftCorner[dim] -= ClusterSMBHJetRadius * CellWidth[dim][0];
      JetRightCorner[dim] += ClusterSMBHJetRadius * CellWidth[dim][0];
    }
    DiskLeftCorner[dim] = PointSourceGravityPosition[dim] - DiskRadius;
    DiskRightCorner[dim] = PointSourceGravityPosition[dim] + DiskRadius;
  }

  JetLeftCorner[jet_dim] -= ClusterSMBHJetLaunchOffset * kpc_cm / LengthUnits;
  JetRightCorner[jet_dim] +=
      ClusterSMBHJetLaunchOffset * kpc_cm / LengthUnits;  //from kpc to codeunits

  /* Compute indices of jet launch region. */

  int JetStartIndex[MAX_DIMENSION], JetEndIndex[MAX_DIMENSION];
  bool JetOnGrid = true, DiskOnGrid = true;
  int DiskStartIndex[MAX_DIMENSION], DiskEndIndex[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    /* Compute start and end indices of jet */

    JetStartIndex[dim] = enzo::nint(
        (JetLeftCorner[dim] - CellLeftEdge[dim][0] - 0.5 * CellWidth[dim][0]) / CellWidth[dim][0]);
    JetEndIndex[dim] = enzo::nint(
        (JetRightCorner[dim] - CellLeftEdge[dim][0] - 0.5 * CellWidth[dim][0]) / CellWidth[dim][0]);

    /* If Jet is not on this grid, return. */

    if (JetStartIndex[dim] > GridDimension[dim] - 1 || JetEndIndex[dim] < 0)
      JetOnGrid = false;

    /*For Bondi*/
    if (ClusterSMBHCalculateGasMass == 4 && level != MultiRefineRegionMaximumOuterLevel)
      JetOnGrid = false;

    /*When not Bondi*/
    if (ClusterSMBHCalculateGasMass != 4 && level != MaximumRefinementLevel)
      JetOnGrid = false;

    DiskStartIndex[dim] = enzo::nint(
        (DiskLeftCorner[dim] - CellLeftEdge[dim][0] - 0.5 * CellWidth[dim][0]) / CellWidth[dim][0]);
    DiskEndIndex[dim] =
        enzo::nint((DiskRightCorner[dim] - CellLeftEdge[dim][0] - 0.5 * CellWidth[dim][0]) /
                   CellWidth[dim][0]);
    DiskStartIndex[dim] = enzo::max(DiskStartIndex[dim], GridStartIndex[dim]);
    DiskEndIndex[dim] = enzo::min(DiskEndIndex[dim], GridEndIndex[dim]);

    /* If Disk is not on this grid, return. */
    if (DiskStartIndex[dim] > GridEndIndex[dim] || DiskEndIndex[dim] < GridStartIndex[dim])
      DiskOnGrid = false;
  }  // end: loop over dim

  // Step 3: Normalize the Gaussian jet profile and inject mass, momentum, and energy.
  JetMdot = (ClusterSMBHJetMdot * SolarMass / yr_s) /
            (MassUnits / TimeUnits);  // from M_sun/yr to code units
  if (JetOnGrid == true) {
    const enzo::subgrid::ClusterSMBHJetAxes ax = enzo::subgrid::GetClusterSMBHJetAxes(jet_dim);
    const int vel_num[3] = {Vel1Num, Vel2Num, Vel3Num};
    const int a_out = ax.norm_outer;
    const int a_in = ax.norm_inner;

    Real JetNormalization = 0.0, density_normalization, radius, Tramp;
    for (int o = JetStartIndex[a_out]; o <= JetEndIndex[a_out]; o++) {
      for (int n = JetStartIndex[a_in]; n <= JetEndIndex[a_in]; n++) {
        int coord[3] = {0, 0, 0};
        coord[a_out] = o;
        coord[a_in] = n;
        const FLOAT d0 =
            CellLeftEdge[ax.t0][0] + (coord[ax.t0] + 0.5) * CellWidth[ax.t0][0] - JetCenter[ax.t0];
        const FLOAT d1 =
            CellLeftEdge[ax.t1][0] + (coord[ax.t1] + 0.5) * CellWidth[ax.t1][0] - JetCenter[ax.t1];
        radius = sqrt(enzo::pow(d0, 2) + enzo::pow(d1, 2)) / CellWidth[0][0];
        JetNormalization += exp(-enzo::pow(radius / JetScaleRadius, 2) / 2.0);
      }
    }

    /* Convert to code units. */
    density_normalization = (JetMdot / JetNormalization) * dtFixed / enzo::pow(CellWidth[0][0], 3);
    Tramp = ClusterSMBHTramp * 1.0e6 * yr_s / TimeUnits;  // from Myr to code units

    JetVelocity = sqrt((ClusterSMBHJetEdot * 1.0e44 * ClusterSMBHKineticFraction * 2) /
                       (ClusterSMBHJetMdot * SolarMass / yr_s)) /
                  VelocityUnits;
    JetVelocity *= enzo::min((Time - ClusterSMBHStartTime) / Tramp, 1.0);  //linear ramp

    /* Clip edge of jet launching disk so we don't set cell off the edge of the grid. */

    for (dim = 0; dim < GridRank; dim++) {
      if (dim != jet_dim) {
        JetStartIndex[dim] = enzo::max(JetStartIndex[dim], 0);
        JetEndIndex[dim] = enzo::min(JetEndIndex[dim], GridDimension[dim] - 1);
      }
    }

    const int io_dim = ax.inj_outer;
    const int ii_dim = ax.inj_inner;
    for (int o = JetStartIndex[io_dim]; o <= JetEndIndex[io_dim]; o++) {
      for (int n = JetStartIndex[ii_dim]; n <= JetEndIndex[ii_dim]; n++) {
        int idx[3] = {0, 0, 0};
        idx[io_dim] = o;
        idx[ii_dim] = n;

        const Real pos_t0 =
            CellLeftEdge[ax.t0][idx[ax.t0]] + 0.5 * CellWidth[ax.t0][idx[ax.t0]] - JetCenter[ax.t0];
        const Real pos_t1 =
            CellLeftEdge[ax.t1][idx[ax.t1]] + 0.5 * CellWidth[ax.t1][idx[ax.t1]] - JetCenter[ax.t1];
        radius = sqrt(enzo::pow(pos_t0, 2) + enzo::pow(pos_t1, 2)) / CellWidth[0][0];
        const Real density_add =
            density_normalization * exp(-enzo::pow(radius / JetScaleRadius, 2) / 2.0);
        const Real energy_add = ((1.0 - ClusterSMBHKineticFraction) / ClusterSMBHKineticFraction) *
                                0.5 * density_add * enzo::pow(JetVelocity, 2.0);

        // Decompose JetVelocity into axial/transverse components and update precession angle Phi.
        Real v_axial = 0.0, v_t0 = 0.0, v_t1 = 0.0;
        if (ClusterSMBHJetOpenAngleRadius < 0.00001) {
          v_axial = JetVelocity * cos(ClusterSMBHJetAngleTheta * pi);
          v_t0 = JetVelocity;
          v_t1 = JetVelocity;
          if (ClusterSMBHJetPrecessionPeriod > 0.00001 ||
              ClusterSMBHJetPrecessionPeriod < -0.00001) {
            ClusterSMBHJetAnglePhi =
                Time * 2.0 / (ClusterSMBHJetPrecessionPeriod * 1.0e6 * yr_s / TimeUnits);
          }
        } else {
          const Real denom =
              sqrt(enzo::pow(ClusterSMBHJetOpenAngleRadius, 2) + enzo::pow(radius, 2));
          v_axial = JetVelocity * ClusterSMBHJetOpenAngleRadius / denom;
          const Real v_trans = JetVelocity * radius / denom;
          v_t0 = v_trans * (pos_t0 / CellWidth[0][0]) / radius;
          v_t1 = v_trans * (pos_t1 / CellWidth[0][0]) / radius;
        }

        // Bottom jet (-jet_dim face): inject at Phi + pi and shift Zeus axial face by +1.
        if (JetStartIndex[jet_dim] >= 0) {
          idx[jet_dim] = JetStartIndex[jet_dim];
          const int cidx = GRIDINDEX_NOGHOST(idx[0], idx[1], idx[2]);
          BaryonField[DensNum][cidx] += density_add;
          const Real density_ratio = density_add / BaryonField[DensNum][cidx];
          BaryonField[vel_num[ax.t0]][cidx] =
              density_ratio * v_t0 * sin(ClusterSMBHJetAngleTheta * pi) *
                  cos(ClusterSMBHJetAnglePhi * pi + pi) +
              (1.0 - density_ratio) * BaryonField[vel_num[ax.t0]][cidx];
          BaryonField[vel_num[ax.t1]][cidx] =
              density_ratio * v_t1 * sin(ClusterSMBHJetAngleTheta * pi) *
                  sin(ClusterSMBHJetAnglePhi * pi + pi) +
              (1.0 - density_ratio) * BaryonField[vel_num[ax.t1]][cidx];
          update_jet_cell_energy(cidx, BaryonField[DensNum][cidx], density_ratio, energy_add);

          if (HydroMethod == Zeus_Hydro) {
            if (idx[jet_dim] + 1 <= GridDimension[jet_dim] - 1) {
              int idx_shift[3] = {idx[0], idx[1], idx[2]};
              idx_shift[jet_dim] += 1;
              const int sidx = GRIDINDEX_NOGHOST(idx_shift[0], idx_shift[1], idx_shift[2]);
              BaryonField[vel_num[jet_dim]][sidx] =
                  -density_ratio * v_axial +
                  (1.0 - density_ratio) * BaryonField[vel_num[jet_dim]][sidx];
            }
          } else {
            BaryonField[vel_num[jet_dim]][cidx] =
                -density_ratio * v_axial +
                (1.0 - density_ratio) * BaryonField[vel_num[jet_dim]][cidx];
          }
        }

        // Top jet (+jet_dim face): inject at Phi along +v_axial and update energy at fixed B.
        if (JetEndIndex[jet_dim] <= GridDimension[jet_dim] - 1) {
          idx[jet_dim] = JetEndIndex[jet_dim];
          const int cidx = GRIDINDEX_NOGHOST(idx[0], idx[1], idx[2]);
          BaryonField[DensNum][cidx] += density_add;
          const Real density_ratio = density_add / BaryonField[DensNum][cidx];
          BaryonField[vel_num[ax.t0]][cidx] =
              density_ratio * v_t0 * sin(ClusterSMBHJetAngleTheta * pi) *
                  cos(ClusterSMBHJetAnglePhi * pi) +
              (1.0 - density_ratio) * BaryonField[vel_num[ax.t0]][cidx];
          BaryonField[vel_num[ax.t1]][cidx] =
              density_ratio * v_t1 * sin(ClusterSMBHJetAngleTheta * pi) *
                  sin(ClusterSMBHJetAnglePhi * pi) +
              (1.0 - density_ratio) * BaryonField[vel_num[ax.t1]][cidx];
          BaryonField[vel_num[jet_dim]][cidx] =
              density_ratio * v_axial + (1.0 - density_ratio) * BaryonField[vel_num[jet_dim]][cidx];
          update_jet_cell_energy(cidx, BaryonField[DensNum][cidx], density_ratio, energy_add);
        }
      }
    }
  }  // end JetOnGrid==true

  // Step 4: On MaximumRefinementLevel, deplete cold disk gas via 2*JetMdot or Bondi floor.
  if (level != MaximumRefinementLevel)
    return SUCCESS;

  if (DiskOnGrid == true && ClusterSMBHCalculateGasMass != 0) {
    Real AccretionRate =
        JetMdot * 2.0;  // in codeunit  *2 because Mdot is Mdot of one jet. There are two jets!
    int size = GridDimension[0] * GridDimension[1] * GridDimension[2];
    Real ColdGasTemperature = 3.0e4;  //in K--parameter?
    if (ClusterSMBHCalculateGasMass == 4) {
      ColdGasTemperature = 3.0e8;  //basically whatever--everything gets accreted
    }
    enzo::ScratchScope scratch;
    Real *BaryonFieldTemperature = scratch.alloc<Real>(size);
    this->ComputeTemperatureField(BaryonFieldTemperature);
    for (k = DiskStartIndex[2]; k <= DiskEndIndex[2]; k++) {
      for (j = DiskStartIndex[1]; j <= DiskEndIndex[1]; j++) {
        for (i = DiskStartIndex[0]; i <= DiskEndIndex[0]; i++) {
          if (BaryonFieldTemperature[GRIDINDEX_NOGHOST(i, j, k)] < ColdGasTemperature) {
            if (ClusterSMBHCalculateGasMass == 4) {
              BaryonField[DensNum][GRIDINDEX_NOGHOST(i, j, k)] = 1.0e-35;
            } else {
              BaryonField[DensNum][GRIDINDEX_NOGHOST(i, j, k)] *=
                  1.0 -
                  AccretionRate * dtFixed / ClusterSMBHColdGasMass;  //take out part of the mass
            }
          }
        }
      }
    }
  }

  return SUCCESS;
}
