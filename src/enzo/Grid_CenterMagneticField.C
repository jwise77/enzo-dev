/***********************************************************************
/
/  GRID CLASS ()
/
/  written by: David Collins
/  date:       2005?
/  modified1:
/
/  PURPOSE:    Averages the face centered magnetic field to the cell centered one.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoExec.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "MhdCtDeviceKernels.h"

namespace {

// Averages staggered constrained-transport MagneticField[0..2] onto cell-centered
// BaryonField[B1Num..B3Num] over [Start, End] (clamped to effective ghost bounds).
//
// Physics & Discretization:
//   Uses symmetric 4th-order face-to-cell averaging (-1, 13, 13, -1)/24 under
//   CT_FourthOrder whenever all four stencil faces fall inside valid ghost bounds,
//   otherwise 2nd-order 0.5*(B_i + B_{i+1}). When preserve_thermal_energy is true
//   (for specific TotalEnergy outside EOSType == 3), shifts TotalEnergy by
//   +0.5*(B_new^2 - B_old^2)/rho to keep thermal energy unchanged in low-beta cells.
//
// Algorithm steps:
//   Step 1: Synchronize kMhdCt and kBaryons on host and resolve field indices.
//   Step 2: Clamp loop bounds to effective ghost zones and optional Start/End box.
//   Step 3: Average face fields to cell centers (skipping active cells if ghost_only).
//
// Residency: Host-only CPU helper; returns SUCCESS immediately for CT_None.
int center_magnetic_field_impl(grid *g, int *Start, int *End, bool ghost_only,
                               bool preserve_thermal_energy, Real *const BaryonField[],
                               Real *const MagneticField[], const int GridDimension[3],
                               const int GridStartIndex[3], const int GridEndIndex[3],
                               const int MagneticDims[3][3], int GridRank,
                               int EffectiveGhostZones) {
  if (MHD_CT_Method == CT_None) {
    return SUCCESS;
  }

  // Step 1: Ensure residency and identify hydro/MHD field indices and offsets.
  const bool custom_bounds = (Start != NULL && End != NULL);
  int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
  int B1Num = -1, B2Num = -1, B3Num = -1;
  g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                B3Num);

  const int BiIndex[3] = {B1Num, B2Num, B3Num};
  int Offset[3] = {1, MagneticDims[1][0], MagneticDims[2][1] * MagneticDims[2][0]};
  if (GridRank < 3) {
    Offset[2] = 0;
  }
  if (GridRank < 2) {
    Offset[1] = 0;
  }

  // Step 2: Clamp iteration bounds to effective ghost zones and optional caller box.
  const bool use_4th = (MHD_CT_Method == CT_FourthOrder);
  const bool shift_te = preserve_thermal_energy && (EOSType != 3) && (TENum >= 0) && (DensNum >= 0);
  const int c_lim[3] = {MagneticDims[0][0] - 1, MagneticDims[1][1] - 1, MagneticDims[2][2] - 1};
  const int eff_g = (EffectiveGhostZones > 0) ? EffectiveGhostZones : NumberOfGhostZones;
  int g_lo[3] = {0, 0, 0};
  int g_hi[3] = {GridDimension[0] - 1, GridDimension[1] - 1, GridDimension[2] - 1};
  for (int dim = 0; dim < GridRank; dim++) {
    const int lo = GridStartIndex[dim] - eff_g;
    const int hi = GridEndIndex[dim] + eff_g;
    if (lo > g_lo[dim]) {
      g_lo[dim] = lo;
    }
    if (hi < g_hi[dim]) {
      g_hi[dim] = hi;
    }
  }
  int loop_lo[3] = {g_lo[0], g_lo[1], g_lo[2]};
  int loop_hi[3] = {g_hi[0], g_hi[1], g_hi[2]};
  if (custom_bounds) {
    for (int dim = 0; dim < 3; dim++) {
      if (Start[dim] > loop_lo[dim]) {
        loop_lo[dim] = Start[dim];
      }
      if (End[dim] < loop_hi[dim]) {
        loop_hi[dim] = End[dim];
      }
    }
  }

  const int nx = loop_hi[0] - loop_lo[0] + 1;
  const int ny = loop_hi[1] - loop_lo[1] + 1;
  const int nz = loop_hi[2] - loop_lo[2] + 1;
  if (nx <= 0 || ny <= 0 || nz <= 0) {
    return SUCCESS;
  }

  // Stay on host during host-only grid initialization (e.g., *InitializeGrid or unit tests
  // that call CenterMagneticField before writing remaining host BaryonFields); run on GPU
  // whenever either kMhdCt or kBaryons already has a valid device mirror.
  const bool gpu_res = g->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kMhdCt) ||
                       g->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kBaryons);
  if (enzo::target::gpu_active() && gpu_res && B1Num >= 0 && B2Num >= 0 && B3Num >= 0) {
    g->EnsureMHDSlabAdopted();
    g->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *d_bslab = g->GetDeviceBaryonSlab();
    const Real *d_mhd = g->GetDeviceMHDSlab();
    if (d_bslab != nullptr && d_mhd != nullptr) {
      enzo::mhd_ct::CenterMagDesc d{};
      d.bslab = d_bslab;
      d.mhd = d_mhd;
      d.bstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      for (int f = 0; f < 3; ++f) {
        d.moff[f] = g->GetMHDFieldOffset(f);
        d.gs[f] = GridStartIndex[f];
        d.ge[f] = GridEndIndex[f];
        d.lo[f] = loop_lo[f];
        d.g_lo[f] = g_lo[f];
        d.g_hi[f] = g_hi[f];
        d.c_lim[f] = c_lim[f];
        d.mdim0[f] = MagneticDims[f][0];
        d.mdim1[f] = MagneticDims[f][1];
        d.off[f] = Offset[f];
        d.b_idx[f] = BiIndex[f];
      }
      d.nx = nx;
      d.gd[0] = GridDimension[0];
      d.gd[1] = GridDimension[1];
      d.rank = GridRank;
      d.d_idx = DensNum;
      d.te_idx = TENum;
      d.ghost_only = ghost_only ? 1 : 0;
      d.use_4th = use_4th ? 1 : 0;
      d.shift_te = shift_te ? 1 : 0;
      d.plane = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
      d.ntot = d.plane * static_cast<std::size_t>(nz);
      enzo::mhd_ct::launch_center_magnetic_field(d, /*run_on_gpu=*/true);
      return SUCCESS;
    }
  }

  g->RequireOnHost(enzo::target::kMhdCt | enzo::target::kBaryons,
                   enzo::target::AccessMode::kReadWrite);

  // Step 3: Sweep target cells and apply 4th- or 2nd-order face-to-cell averaging.
  for (int k = loop_lo[2]; k <= loop_hi[2]; k++) {
    for (int j = loop_lo[1]; j <= loop_hi[1]; j++) {
      for (int i = loop_lo[0]; i <= loop_hi[0]; i++) {
        if (ghost_only && i >= GridStartIndex[0] && i <= GridEndIndex[0] &&
            j >= GridStartIndex[1] && j <= GridEndIndex[1] && k >= GridStartIndex[2] &&
            k <= GridEndIndex[2]) {
          continue;
        }
        const int coord[3] = {i, j, k};
        const int indexC = i + GridDimension[0] * (j + GridDimension[1] * k);
        Real b2_old = Real(0.0);
        Real b2_new = Real(0.0);
        if (shift_te) {
          // Record pre-update cell-centered B^2 to keep thermal energy fixed under DEF.
          for (int dim = 0; dim < 3; dim++) {
            const Real bo = BaryonField[BiIndex[dim]][indexC];
            b2_old += bo * bo;
          }
        }
        // Average staggered faces onto the cell center (4th-order when stencil fits).
        for (int dim = 0; dim < 3; dim++) {
          const int indexB1 = i + MagneticDims[dim][0] * (j + MagneticDims[dim][1] * k);
          const int indexB2 = indexB1 + Offset[dim];
          Real b_val;
          if (use_4th && dim < GridRank && coord[dim] - 1 >= g_lo[dim] &&
              coord[dim] + 2 <= g_hi[dim] + 1 && coord[dim] + 2 <= c_lim[dim]) {
            b_val = (-MagneticField[dim][indexB1 - Offset[dim]] +
                     Real(13.0) * (MagneticField[dim][indexB1] + MagneticField[dim][indexB2]) -
                     MagneticField[dim][indexB2 + Offset[dim]]) *
                    Real(1.0 / 24.0);
          } else {
            b_val = Real(0.5) * (MagneticField[dim][indexB1] + MagneticField[dim][indexB2]);
          }
          BaryonField[BiIndex[dim]][indexC] = b_val;
          if (shift_te) {
            b2_new += b_val * b_val;
          }
        }
        if (shift_te) {
          const Real rho = BaryonField[DensNum][indexC];
          if (rho > Real(0.0) && enzo::is_finite_bits(b2_old) && enzo::is_finite_bits(b2_new)) {
            BaryonField[TENum][indexC] += Real(0.5) * (b2_new - b2_old) / rho;
          }
        }
      }
    }
  }
  return SUCCESS;
}

}  // namespace

// Average face-centered constrained-transport MagneticField[0..2] (code units) onto
// cell-centered BaryonField[B1Num..B3Num] across all GridDimension zones. When GridRank < 3
// (or < 2), flat axes use zero face offset to copy directly; Start and End default to
// GridStartIndex/GridEndIndex when NULL. When preserve_thermal_energy is true (for specific
// TotalEnergy outside legacy conserved-energy solves), shifts TotalEnergy by
// +0.5 * (B_new^2 - B_old^2) / rho to preserve thermal energy in low-beta cells.
int grid::CenterMagneticField(int *Start, int *End, bool preserve_thermal_energy) {
  if (MHD_CT_Method == CT_None || ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }
  return center_magnetic_field_impl(this, Start, End, /*ghost_only=*/false, preserve_thermal_energy,
                                    BaryonField, MagneticField, GridDimension, GridStartIndex,
                                    GridEndIndex, MagneticDims, GridRank, EffectiveGhostZones);
}

// Re-center MagneticField[0..2] onto BaryonField[B1Num..B3Num] strictly inside ghost zones
// (skipping active interior [GridStartIndex, GridEndIndex]), optionally preserving thermal
// energy in specific TotalEnergy.
int grid::CenterMagneticFieldGhostOnly(bool preserve_thermal_energy) {
  if (MHD_CT_Method == CT_None || ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }
  return center_magnetic_field_impl(this, NULL, NULL, /*ghost_only=*/true, preserve_thermal_energy,
                                    BaryonField, MagneticField, GridDimension, GridStartIndex,
                                    GridEndIndex, MagneticDims, GridRank, EffectiveGhostZones);
}
