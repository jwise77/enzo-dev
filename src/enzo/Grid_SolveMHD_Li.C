/***********************************************************************
/
/  GRID CLASS (WRAPPER FOR MHD Li (MHDCT) method)
/
/  written by: dcollins
/  date:       March 19, 2013, 3:54 pm.
/  modified1:  Unified x/y/z sweeps via Axis-parameterized helper
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoDirectionalAxis.h"
#include "EnzoScratchPool.h"

extern "C" void FORTRAN_NAME(pde1dsolver_mhd_new)(
    Real *wx, Real *colours, Eint *idim, Eint *nu, Eint *startindex, Eint *endindex,
    Eint *numberofcolours, Real *dx, Real *dtstrang,
    Real *fluxBx,  // remove
    Real *fluxx,
    Real *fluxEx,  // remove
    Real *fluxcolour, Real *diffcoefx, Real *gamma, Real *csmin, Real *rhomin,
    Eint *MHDCTDualEnergyMethod, Eint *MHDCTSlopeLimiter, Eint *RiemannSolver,
    Eint *ReconstructionMethod, Eint *idiffusion, Eint *MHDCTPowellSource, Real *Theta, Eint *nhy,
    Eint *gravityon, Real *gravityx, FLOAT *a, Eint *EquationOfState, Real *SoundSpeed,
    Eint *hack2);

void TransverseMagneticFlux(Real *Vx, Real *Vy, Real *Vz, Real *Bx, Real *By, Real *Bz, Real *F1,
                            Real *F2, Eint *CellDims, Eint *FaceDims) {
  // For GridRank<3, the electric field still needs to be computed from transverse velocity and
  // magnetic field ("2.5 dimensions").
  for (Eint k = 0; k < CellDims[2]; ++k) {
    for (Eint j = 0; j < CellDims[1]; ++j) {
      for (Eint i = 0; i < CellDims[0]; ++i) {
        const Eint index_face = i + FaceDims[0] * (j + FaceDims[1] * k);
        const Eint index_cell = i + CellDims[0] * (j + CellDims[1] * k);
        F1[index_face] = -(Vy[index_cell] * Bx[index_cell] - Vx[index_cell] * By[index_cell]);
        F2[index_face] = -(Vz[index_cell] * Bx[index_cell] - Vx[index_cell] * Bz[index_cell]);
      }
    }
  }
}

Eint grid::SolveMHD_Li(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                       Real *CellWidthTemp[], std::int64_t GridGlobalStart[], Eint GravityOn,
                       Eint NumberOfColours, Eint colnum[], Real **Fluxes) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadWrite);
  }
  FLOAT a[4] = {1.0, 0.0, 1.0, 0.0};

  Eint line_size = enzo::max(GridDimension[0], enzo::max(GridDimension[1], GridDimension[2]));
  const Eint size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  const Eint ixyz = CycleNumber % 3;
  const Eint n_active[3] = {
      GridEndIndex[0] - GridStartIndex[0] + 1,
      GridEndIndex[1] - GridStartIndex[1] + 1,
      GridEndIndex[2] - GridStartIndex[2] + 1,
  };
  Eint hack = 0;  // flag for testing the solver
  Eint nu = 6;
  Real csmin = 1e-13, rhomin = 1e-6;

  enzo::ScratchScope scratch;
  const Eint line_width = 9;  // number of conserved quantities
  const std::size_t line_n = static_cast<std::size_t>(line_size);
  Real *field_line = scratch.alloc<Real>(line_n * static_cast<std::size_t>(line_width));
  Real *flux_line = scratch.alloc<Real>(line_n * static_cast<std::size_t>(line_width));
  Real *colour_line = scratch.alloc<Real>(line_n * static_cast<std::size_t>(NumberOfColours));
  Real *flux_colour = scratch.alloc<Real>(line_n * static_cast<std::size_t>(NumberOfColours));
  Real *gravity_line = scratch.alloc<Real>(line_n);
  Real *diffusion_line = scratch.alloc<Real>(line_n);
  Real *flux_magnetic_line = scratch.alloc<Real>(line_n);  // for Powell fluxes
  Real *flux_def_line = scratch.alloc<Real>(line_n);       // for dual energy

  Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num);
  const Eint vel_num[3] = {Vel1Num, Vel2Num, Vel3Num};
  const Eint b_num[3] = {B1Num, B2Num, B3Num};

  Real *pressure = scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (EquationOfState == 0) {
    if (DualEnergyFormalism) {
      for (Eint ii = 0; ii < size; ++ii) {
        pressure[ii] = BaryonField[GENum][ii] * BaryonField[DensNum][ii] * (Gamma - 1);
      }
    } else {
      for (Eint ii = 0; ii < size; ++ii) {
        pressure[ii] = (Gamma - 1) * (BaryonField[TENum][ii] -
                                      0.5 *
                                          (BaryonField[Vel1Num][ii] * BaryonField[Vel1Num][ii] +
                                           BaryonField[Vel2Num][ii] * BaryonField[Vel2Num][ii] +
                                           BaryonField[Vel3Num][ii] * BaryonField[Vel3Num][ii]) *
                                          BaryonField[DensNum][ii] -
                                      0.5 * (BaryonField[B1Num][ii] * BaryonField[B1Num][ii] +
                                             BaryonField[B2Num][ii] * BaryonField[B2Num][ii] +
                                             BaryonField[B3Num][ii] * BaryonField[B3Num][ii]));
      }
    }
  } else {
    const Real cs2 = IsothermalSoundSpeed * IsothermalSoundSpeed;
    for (Eint ii = 0; ii < size; ++ii) {
      pressure[ii] = BaryonField[DensNum][ii] * cs2;
    }
  }

  Eint *fistart[3], *fiend[3], *fjstart[3], *fjend[3], *nfi[3], *lindex[3], *rindex[3];
  const std::size_t subgrid_n = static_cast<std::size_t>(NumberOfSubgrids);
  for (Eint dim = 0; dim < 3; ++dim) {
    fistart[dim] = scratch.alloc<Eint>(subgrid_n);
    fiend[dim] = scratch.alloc<Eint>(subgrid_n);
    fjstart[dim] = scratch.alloc<Eint>(subgrid_n);
    fjend[dim] = scratch.alloc<Eint>(subgrid_n);
    nfi[dim] = scratch.alloc<Eint>(subgrid_n);
    lindex[dim] = scratch.alloc<Eint>(subgrid_n);
    rindex[dim] = scratch.alloc<Eint>(subgrid_n);
  }

  for (Eint n = 0; n < NumberOfSubgrids; ++n) {
    for (Eint dim = 0; dim < 3; ++dim) {
      const Eint idim = enzo::axis::kFaceTransverseAxes[dim][0];
      const Eint jdim = enzo::axis::kFaceTransverseAxes[dim][1];
      fistart[dim][n] =
          SubgridFluxes[n]->RightFluxStartGlobalIndex[dim][idim] - GridGlobalStart[idim];
      fiend[dim][n] = SubgridFluxes[n]->RightFluxEndGlobalIndex[dim][idim] - GridGlobalStart[idim];
      fjstart[dim][n] =
          SubgridFluxes[n]->RightFluxStartGlobalIndex[dim][jdim] - GridGlobalStart[jdim];
      fjend[dim][n] = SubgridFluxes[n]->RightFluxEndGlobalIndex[dim][jdim] - GridGlobalStart[jdim];
      nfi[dim][n] = fiend[dim][n] - fistart[dim][n] + 1;
      lindex[dim][n] = SubgridFluxes[n]->LeftFluxStartGlobalIndex[dim][dim] - GridGlobalStart[dim] -
                       1;  // -1 for Fortran indices
      rindex[dim][n] = SubgridFluxes[n]->RightFluxStartGlobalIndex[dim][dim] -
                       GridGlobalStart[dim];  // -1 for Fortran, +1 for right face
    }
  }

  auto run_sweep_axis = [&](Eint dim) {
    const Eint d0 = enzo::axis::kCyclicMap[dim][0];
    const Eint d1 = enzo::axis::kCyclicMap[dim][1];
    const Eint d2 = enzo::axis::kCyclicMap[dim][2];
    const Eint idim = enzo::axis::kFaceTransverseAxes[dim][0];
    const Eint jdim = enzo::axis::kFaceTransverseAxes[dim][1];

    // Y-sweep swaps MagFluxY2 / MagFluxY1 relative to X and Z sweeps.
    Real *mag_f5 = (dim == 1) ? (Fluxes[dim] + MagneticSize[dim]) : Fluxes[dim];
    Real *mag_f6 = (dim == 1) ? Fluxes[dim] : (Fluxes[dim] + MagneticSize[dim]);

    if (n_active[dim] == 1) {
      if (dim > 0) {
        TransverseMagneticFlux(BaryonField[vel_num[d0]], BaryonField[vel_num[d1]],
                               BaryonField[vel_num[d2]], BaryonField[b_num[d0]],
                               BaryonField[b_num[d1]], BaryonField[b_num[d2]], mag_f5, mag_f6,
                               GridDimension, MagneticDims[dim]);
      }
      return;
    }

    if (n_active[dim] <= 1) {
      return;
    }

    Eint startindex = 3;
    Eint endindex = GridDimension[dim] - 2;
    const Real dtdx = dtFixed / CellWidthTemp[dim][0];

    const Eint n0 = GridDimension[dim];
    const Eint n1 = GridDimension[idim];
    const Eint n2 = GridDimension[jdim];

    auto cell_idx = [&](Eint s, Eint c1, Eint c2) -> Eint {
      Eint coord[3];
      coord[dim] = s;
      coord[idim] = c1;
      coord[jdim] = c2;
      return enzo::axis::cell_index_3d(coord[0], coord[1], coord[2], GridDimension[0],
                                       GridDimension[1]);
    };

    auto face_idx = [&](Eint s, Eint c1, Eint c2) -> Eint {
      Eint coord[3];
      coord[dim] = s;
      coord[idim] = c1;
      coord[jdim] = c2;
      return enzo::axis::cell_index_3d(coord[0], coord[1], coord[2], MagneticDims[dim][0],
                                       MagneticDims[dim][1]);
    };

    auto save_subgrid_face = [&](auto &FaceFluxes, Eint offset, Eint s_idx) {
      FaceFluxes[DensNum][dim][offset] = dtdx * flux_line[s_idx + line_size * 0];
      FaceFluxes[vel_num[d0]][dim][offset] = dtdx * flux_line[s_idx + line_size * 1];
      FaceFluxes[vel_num[d1]][dim][offset] = dtdx * flux_line[s_idx + line_size * 2];
      FaceFluxes[vel_num[d2]][dim][offset] = dtdx * flux_line[s_idx + line_size * 3];
      if (EquationOfState == 0) {
        FaceFluxes[TENum][dim][offset] = dtdx * flux_line[s_idx + line_size * 7];
      }
      if (DualEnergyFormalism) {
        FaceFluxes[GENum][dim][offset] = dtdx * flux_def_line[s_idx];
      }
      for (Eint nColour = 0; nColour < NumberOfColours; ++nColour) {
        FaceFluxes[colnum[nColour]][dim][offset] = dtdx * flux_colour[s_idx + line_size * nColour];
      }
    };

    for (Eint c2 = 0; c2 < n2; ++c2) {
      for (Eint c1 = 0; c1 < n1; ++c1) {
        for (Eint s = 0; s < n0; ++s) {
          const Eint index_bf = cell_idx(s, c1, c2);
          const Real rho = BaryonField[DensNum][index_bf];
          field_line[s + line_size * 0] = rho;
          field_line[s + line_size * 1] = BaryonField[vel_num[d0]][index_bf] * rho;
          field_line[s + line_size * 2] = BaryonField[vel_num[d1]][index_bf] * rho;
          field_line[s + line_size * 3] = BaryonField[vel_num[d2]][index_bf] * rho;
          field_line[s + line_size * 4] = BaryonField[b_num[d0]][index_bf];
          field_line[s + line_size * 5] = BaryonField[b_num[d1]][index_bf];
          field_line[s + line_size * 6] = BaryonField[b_num[d2]][index_bf];
          if (EquationOfState == 0) {
            field_line[s + line_size * 7] = BaryonField[TENum][index_bf];
            field_line[s + line_size * 8] = pressure[index_bf] / enzo::pow(rho, Gamma - 1);
          }
          for (Eint nColour = 0; nColour < NumberOfColours; ++nColour) {
            colour_line[s + line_size * nColour] = BaryonField[colnum[nColour]][index_bf];
          }
          if (GravityOn) {
            gravity_line[s] = AccelerationField[dim][index_bf];
          }
        }

        for (Eint s = 1; s < n0; ++s) {
          diffusion_line[s] = 0.0;
        }

        FORTRAN_NAME(pde1dsolver_mhd_new)(
            field_line, colour_line, &line_size, &nu, &startindex, &endindex, &NumberOfColours,
            CellWidthTemp[dim], &dtFixed, flux_magnetic_line, flux_line, flux_def_line, flux_colour,
            diffusion_line, &Gamma, &csmin, &rhomin, &MHDCTDualEnergyMethod, &MHDCTSlopeLimiter,
            &RiemannSolver, &ReconstructionMethod, &PPMDiffusionParameter, &MHDCTPowellSource,
            &Theta_Limiter, &CycleNumber, &GravityOn, gravity_line, a, &EquationOfState,
            &IsothermalSoundSpeed, &hack);

        for (Eint s = 0; s < n0; ++s) {
          const Eint index_bf = cell_idx(s, c1, c2);
          const Real rho_new = field_line[s + line_size * 0];
          BaryonField[DensNum][index_bf] = rho_new;
          BaryonField[vel_num[d0]][index_bf] = field_line[s + line_size * 1] / rho_new;
          BaryonField[vel_num[d1]][index_bf] = field_line[s + line_size * 2] / rho_new;
          BaryonField[vel_num[d2]][index_bf] = field_line[s + line_size * 3] / rho_new;
          BaryonField[b_num[d0]][index_bf] = field_line[s + line_size * 4];
          BaryonField[b_num[d1]][index_bf] = field_line[s + line_size * 5];
          BaryonField[b_num[d2]][index_bf] = field_line[s + line_size * 6];
          if (EquationOfState == 0) {
            BaryonField[TENum][index_bf] = field_line[s + line_size * 7];
            pressure[index_bf] = field_line[s + line_size * 8] * enzo::pow(rho_new, (Gamma - 1));
          }
          for (Eint nColour = 0; nColour < NumberOfColours; ++nColour) {
            BaryonField[colnum[nColour]][index_bf] = colour_line[s + line_size * nColour];
          }
        }

        for (Eint subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
          if ((c1 >= fistart[dim][subgrid] && c1 <= fiend[dim][subgrid]) &&
              (c2 >= fjstart[dim][subgrid] && c2 <= fjend[dim][subgrid])) {
            const Eint offset =
                (c1 - fistart[dim][subgrid]) + (c2 - fjstart[dim][subgrid]) * nfi[dim][subgrid];
            save_subgrid_face(SubgridFluxes[subgrid]->LeftFluxes, offset, lindex[dim][subgrid]);
            save_subgrid_face(SubgridFluxes[subgrid]->RightFluxes, offset, rindex[dim][subgrid]);
          }
        }

        for (Eint s = 3; s < n0 - 1; ++s) {
          const Eint index_face = face_idx(s, c1, c2);
          mag_f5[index_face] = flux_line[s - 1 + line_size * 5];
          mag_f6[index_face] = flux_line[s - 1 + line_size * 6];
        }
      }
    }
  };

  for (Eint n = ixyz; n < ixyz + 3; ++n) {
    run_sweep_axis(n % 3);
  }

  if (DualEnergyFormalism && EquationOfState == 0) {
    for (Eint ii = 0; ii < size; ++ii) {
      BaryonField[GENum][ii] = pressure[ii] / (BaryonField[DensNum][ii] * (Gamma - 1));
    }
  }

  return SUCCESS;
}
