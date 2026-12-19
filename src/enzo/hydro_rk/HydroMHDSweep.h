#ifndef ENZO_HYDRO_RK_HYDRO_MHD_SWEEP_H_
#define ENZO_HYDRO_RK_HYDRO_MHD_SWEEP_H_

#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EOS.h"
#include "EnzoDirectionalAxis.h"
#include "EnzoScratchPool.h"

Eint HydroLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
               Real **FluxLine, Eint ActiveSize, Real dtdx, char direc, Eint ij, Eint ik,
               Eint fallback);
Eint MHDLine(Real **Prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, Real dtdx, char direc, Eint jj, Eint kk,
             Eint fallback);

namespace enzo {
namespace rk {

template <int Axis, bool IsMHD>
Eint SweepDirection(Real **Prim, Real **Flux3D, Eint GridDimension[], Eint GridStartIndex[],
                    Real dtdx, Real min_coeff, Eint fallback) {
  const Eint neq = IsMHD ? NEQ_MHD : NEQ_HYDRO;
  const Eint idual = (DualEnergyFormalism) ? 1 : 0;
  const Eint ntotal = neq + NSpecies + NColor;
  const Eint nprim_total = ntotal - idual;
  const Eint nprim_core = neq - idual;

  const Eint active_size[3] = {
      GridDimension[0] - 2 * NumberOfGhostZones,
      GridDimension[1] > 1 ? GridDimension[1] - 2 * NumberOfGhostZones : 1,
      GridDimension[2] > 1 ? GridDimension[2] - 2 * NumberOfGhostZones : 1,
  };
  const Eint line_active = active_size[Axis];
  const Eint line_dim = GridDimension[Axis];
  const Eint extra = (ReconstructionMethod == PPM) ? 1 : 0;

  enzo::ScratchScope scratch;
  Real **FluxLine = scratch.alloc<Real *>(static_cast<std::size_t>(ntotal));
  Real **Prim1 = scratch.alloc<Real *>(static_cast<std::size_t>(nprim_total));
  Real **priml = scratch.alloc<Real *>(static_cast<std::size_t>(nprim_core));
  Real **primr = scratch.alloc<Real *>(static_cast<std::size_t>(nprim_core));
  Real **species =
      (NSpecies > 0) ? scratch.alloc<Real *>(static_cast<std::size_t>(NSpecies)) : nullptr;
  Real **colors = (NColor > 0) ? scratch.alloc<Real *>(static_cast<std::size_t>(NColor)) : nullptr;

  const std::size_t flux_len = static_cast<std::size_t>(line_active + 1);
  const std::size_t prim_len = static_cast<std::size_t>(line_dim);
  const std::size_t rec_len = static_cast<std::size_t>(line_active + 1 + extra);

  Real *flux_buf = scratch.alloc<Real>(static_cast<std::size_t>(ntotal) * flux_len);
  for (Eint field = 0; field < ntotal; ++field) {
    FluxLine[field] = flux_buf + static_cast<std::size_t>(field) * flux_len;
  }

  Real *prim1_buf = scratch.alloc<Real>(static_cast<std::size_t>(nprim_total) * prim_len);
  for (Eint field = 0; field < nprim_total; ++field) {
    Prim1[field] = prim1_buf + static_cast<std::size_t>(field) * prim_len;
  }

  Real *priml_buf = scratch.alloc<Real>(static_cast<std::size_t>(nprim_core) * rec_len);
  Real *primr_buf = scratch.alloc<Real>(static_cast<std::size_t>(nprim_core) * rec_len);
  for (Eint field = 0; field < nprim_core; ++field) {
    priml[field] = priml_buf + static_cast<std::size_t>(field) * rec_len;
    primr[field] = primr_buf + static_cast<std::size_t>(field) * rec_len;
  }

  if (NSpecies > 0) {
    Real *sp_buf = scratch.alloc<Real>(static_cast<std::size_t>(NSpecies) * flux_len);
    for (Eint field = 0; field < NSpecies; ++field) {
      species[field] = sp_buf + static_cast<std::size_t>(field) * flux_len;
    }
  }
  if (NColor > 0) {
    Real *col_buf = scratch.alloc<Real>(static_cast<std::size_t>(NColor) * flux_len);
    for (Eint field = 0; field < NColor; ++field) {
      colors[field] = col_buf + static_cast<std::size_t>(field) * flux_len;
    }
  }

  // Exact cyclic component map for velocities (ivx, ivy, ivz) and B fields (iBx, iBy, iBz).
  constexpr auto kCyc = enzo::axis::kCyclicMap[Axis];
  constexpr auto kInv = enzo::axis::kInvCyclicMap[Axis];
  constexpr char kDir = enzo::axis::kDirChar[Axis];

  const Eint v_idx[3] = {ivx, ivy, ivz};
  const Eint b_idx[3] = {iBx, iBy, iBz};
  const Eint s_flux_idx[3] = {iS1, iS2, iS3};
  const Eint b_flux_idx[3] = {iBx, iBy, iBz};

  // Outer loop axes preserve exact original sweep traversal order:
  //   Axis 0: outer k (2), inner j (1)
  //   Axis 1: outer k (2), inner i (0)
  //   Axis 2: outer j (1), inner i (0)
  constexpr int kOuterAxis = (Axis == 2) ? 1 : 2;
  constexpr int kInnerAxis = (Axis == 0) ? 1 : 0;

  const Eint grid_stride[3] = {1, GridDimension[0], GridDimension[0] * GridDimension[1]};
  const Eint flux_stride[3] = {
      1,
      active_size[0] + 1,
      (active_size[0] + 1) * (active_size[1] + 1),
  };

  for (Eint out_i = 0; out_i < active_size[kOuterAxis]; ++out_i) {
    for (Eint in_i = 0; in_i < active_size[kInnerAxis]; ++in_i) {
      const Eint base_grid = (out_i + GridStartIndex[kOuterAxis]) * grid_stride[kOuterAxis] +
                             (in_i + GridStartIndex[kInnerAxis]) * grid_stride[kInnerAxis];
      const Eint line_grid_stride = grid_stride[Axis];

      for (Eint s = 0; s < line_dim; ++s) {
        const Eint igrid = base_grid + s * line_grid_stride;
        const Real rho = Prim[iden][igrid];
        const Real vx = Prim[v_idx[kCyc[0]]][igrid];
        const Real vy = Prim[v_idx[kCyc[1]]][igrid];
        const Real vz = Prim[v_idx[kCyc[2]]][igrid];

        if constexpr (IsMHD) {
          const Real Bx = Prim[b_idx[kCyc[0]]][igrid];
          const Real By = Prim[b_idx[kCyc[1]]][igrid];
          const Real Bz = Prim[b_idx[kCyc[2]]][igrid];

          if (DualEnergyFormalism) {
            Prim1[1][s] = Prim[ieint][igrid];
          } else {
            const Real etot = Prim[ietot][igrid];
            const Real v2 = vx * vx + vy * vy + vz * vz;
            const Real B2 = Bx * Bx + By * By + Bz * Bz;
            Prim1[1][s] = etot - 0.5 * v2 - 0.5 * B2 / rho;
          }

          if (EOSType > 0) {
            Real p = 0.0, h, cs, dpdrho, dpde;
            EOS(p, Prim[iden][igrid], Prim1[1][s], h, cs, dpdrho, dpde, EOSType, 0);
            Prim1[1][s] = p;
          }

          Prim1[0][s] = rho;
          Prim1[1][s] =
              enzo::max(Prim1[1][s], (EOSType > 0) ? (min_coeff * rho * rho * (Gamma - Real(1.0)))
                                                   : (min_coeff * rho));
          Prim1[2][s] = vx;
          Prim1[3][s] = vy;
          Prim1[4][s] = vz;
          Prim1[5][s] = Bx;
          Prim1[6][s] = By;
          Prim1[7][s] = Bz;
          Prim1[8][s] = Prim[iPhi][igrid];
          if (CRModel) {
            Prim1[9][s] = Prim[iCR][igrid];
          }
        } else {
          Prim1[0][s] = rho;
          if (DualEnergyFormalism) {
            Prim1[1][s] = Prim[ieint][igrid];
          } else {
            const Real etot = Prim[ietot][igrid];
            const Real v2 = vx * vx + vy * vy + vz * vz;
            Prim1[1][s] = etot - 0.5 * v2;
          }

          if (EOSType > 0) {
            Real p = 0.0, h, cs, dpdrho, dpde;
            EOS(p, Prim[iden][igrid], Prim1[1][s], h, cs, dpdrho, dpde, EOSType, 0);
            Prim1[1][s] = p;
            Prim1[1][s] =
                enzo::max(Prim1[1][s], min_coeff * Prim1[0][s] * Prim1[0][s] * (Gamma - 1.0));
          } else {
            Prim1[1][s] = enzo::max(Prim1[1][s], min_coeff * Prim1[0][s]);
          }

          Prim1[2][s] = vx;
          Prim1[3][s] = vy;
          Prim1[4][s] = vz;
        }
      }

      // Copy species & color fields
      for (Eint field = neq; field < ntotal; ++field) {
        for (Eint s = 0; s < line_dim; ++s) {
          const Eint igrid = base_grid + s * line_grid_stride;
          Prim1[field - idual][s] = Prim[field][igrid];
        }
      }

      if constexpr (IsMHD) {
        if (MHDLine(Prim1, priml, primr, species, colors, FluxLine, line_active, dtdx, kDir, in_i,
                    out_i, fallback) == FAIL) {
          enzo::print("MHDSweep({}): MHDLine failed.\n", kDir);
          return FAIL;
        }
      } else {
        if (HydroLine(Prim1, priml, primr, species, colors, FluxLine, line_active, dtdx, kDir, in_i,
                      out_i, fallback) == FAIL) {
          enzo::print("HydroSweep({}): HydroLine failed.\n", kDir);
          return FAIL;
        }
      }

      const Eint base_flux = out_i * flux_stride[kOuterAxis] + in_i * flux_stride[kInnerAxis];
      const Eint line_flux_stride = flux_stride[Axis];

      if constexpr (Axis == 0) {
        for (Eint field = 0; field < ntotal; ++field) {
          for (Eint s = 0; s < line_active + 1; ++s) {
            Flux3D[field][base_flux + s * line_flux_stride] = FluxLine[field][s];
          }
        }
      } else {
        for (Eint s = 0; s < line_active + 1; ++s) {
          const Eint iflux = base_flux + s * line_flux_stride;
          Flux3D[iD][iflux] = FluxLine[iD][s];
          Flux3D[iS1][iflux] = FluxLine[s_flux_idx[kInv[0]]][s];
          Flux3D[iS2][iflux] = FluxLine[s_flux_idx[kInv[1]]][s];
          Flux3D[iS3][iflux] = FluxLine[s_flux_idx[kInv[2]]][s];
          Flux3D[iEtot][iflux] = FluxLine[iEtot][s];
          if (DualEnergyFormalism) {
            Flux3D[iEint][iflux] = FluxLine[iEint][s];
          }
          if constexpr (IsMHD) {
            Flux3D[iBx][iflux] = FluxLine[b_flux_idx[kInv[0]]][s];
            Flux3D[iBy][iflux] = FluxLine[b_flux_idx[kInv[1]]][s];
            Flux3D[iBz][iflux] = FluxLine[b_flux_idx[kInv[2]]][s];
            Flux3D[iPhi][iflux] = FluxLine[iPhi][s];
            if (CRModel) {
              Flux3D[iCR][iflux] = FluxLine[iCR][s];
            }
          }
          for (Eint field = neq; field < ntotal; ++field) {
            Flux3D[field][iflux] = FluxLine[field][s];
          }
        }
      }
    }
  }

  return SUCCESS;
}

}  // namespace rk
}  // namespace enzo

#endif  // ENZO_HYDRO_RK_HYDRO_MHD_SWEEP_H_
