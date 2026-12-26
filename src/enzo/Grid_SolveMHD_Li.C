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
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"

extern "C" void FORTRAN_NAME(pde1dsolver_mhd_new)(
    Real *wx, Real *colours, int *idim, int *nu, int *startindex, int *endindex,
    int *numberofcolours, Real *dx, Real *dtstrang,
    Real *fluxBx,  // remove
    Real *fluxx,
    Real *fluxEx,  // remove
    Real *fluxcolour, Real *diffcoefx, Real *gamma, Real *csmin, Real *rhomin,
    int *MHDCTDualEnergyMethod, int *MHDCTSlopeLimiter, int *RiemannSolver,
    int *ReconstructionMethod, int *idiffusion, int *MHDCTPowellSource, Real *Theta, int *nhy,
    int *gravityon, Real *gravityx, FLOAT *a, int *EquationOfState, Real *SoundSpeed);

// Computes 2.5D face-centered induction fluxes F1 = -(Vy*Bx - Vx*By) and
// F2 = -(Vz*Bx - Vx*Bz) from cell-centered velocity and B on degenerate
// axes (n_active[dim] == 1, dim > 0) for constrained transport. Host-only.
void TransverseMagneticFlux(Real *Vx, Real *Vy, Real *Vz, Real *Bx, Real *By, Real *Bz, Real *F1,
                            Real *F2, int *CellDims, int *FaceDims) {
  for (int k = 0; k < CellDims[2]; ++k) {
    for (int j = 0; j < CellDims[1]; ++j) {
      for (int i = 0; i < CellDims[0]; ++i) {
        const int index_face = i + FaceDims[0] * (j + FaceDims[1] * k);
        const int index_cell = i + CellDims[0] * (j + CellDims[1] * k);
        F1[index_face] = -(Vy[index_cell] * Bx[index_cell] - Vx[index_cell] * By[index_cell]);
        F2[index_face] = -(Vz[index_cell] * Bx[index_cell] - Vx[index_cell] * Bz[index_cell]);
      }
    }
  }
}

// Purpose: Executes cyclic Strang-ordered (CycleNumber % 3) 1D MHDCT
// sweeps via the Fortran pde1dsolver_mhd_new kernel, updating BaryonField,
// subgrid fluxes, and CT magnetic fluxes (Fluxes[dim]).
//
// Governing Physics & Discretization:
//   Packs each 1D pencil into 9 conserved/auxiliary slots
//   [rho, rho*v0, rho*v1, rho*v2, B0, B1, B2, E_tot, s] with cyclic axis
//   permutation kCyclicMap[dim] and modified entropy proxy
//   s = P / rho^(Gamma - 1) (skipped for isothermal EOSType == 3).
//   csmin defaults to sqrt(Gamma * TemperatureFloor / Mu) when
//   TemperatureFloorExplicit is set (else 1e-13); rhomin defaults to
//   DensityFloor when DensityFloorExplicit is set (else 1e-6). Subgrid
//   fluxes are time-integrated by dtdx = dtFixed / CellWidthTemp[dim][0].
//   lindex/rindex shift by -1 for 1-based Fortran indexing. On the y-sweep
//   (dim == 1), mag_f5 and mag_f6 swap halves of Fluxes[dim] to match CT
//   edge orientation.
//
// Algorithm Steps:
//   Step 1: Allocate pooled 1D pencil buffers, identify field indices, and
//           precompute volumetric pressure via volumetric_pressure_mhd.
//   Step 2: Precompute grid-local subgrid face bounds and Fortran indices.
//   Step 3: Loop over cyclic axes calling run_sweep_axis: handle 2.5D
//           degenerate axes, pack pencils, call pde1dsolver_mhd_new,
//           unpack fields, and save subgrid and CT magnetic fluxes.
//   Step 4: Recover specific gas energy GENum from evolved pressure when
//           DualEnergyFormalism is enabled on a non-isothermal EOS.
//
// Residency & Invariants: Host-only (RequireOnHost kBaryons | kAccel
// read-write on the owning rank). All temporary buffers use ScratchScope.
int grid::SolveMHD_Li(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                      Real *CellWidthTemp[], std::int64_t GridGlobalStart[], int GravityOn,
                      int NumberOfColours, int colnum[], Real **Fluxes) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadWrite);
  }
  FLOAT a[4] = {1.0, 0.0, 1.0, 0.0};

  int line_size = enzo::max(GridDimension[0], enzo::max(GridDimension[1], GridDimension[2]));
  const int size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  const int ixyz = CycleNumber % 3;
  const int n_active[3] = {
      GridEndIndex[0] - GridStartIndex[0] + 1,
      GridEndIndex[1] - GridStartIndex[1] + 1,
      GridEndIndex[2] - GridStartIndex[2] + 1,
  };
  int nu = 6;
  Real csmin = TemperatureFloorExplicit ? enzo::sqrt(Gamma * TemperatureFloor / Mu) : Real(1e-13);
  Real rhomin = DensityFloorExplicit ? DensityFloor : Real(1e-6);

  enzo::ScratchScope scratch;
  const int line_width = 9;  // number of conserved quantities
  const std::size_t line_n = static_cast<std::size_t>(line_size);
  Real *field_line = scratch.alloc<Real>(line_n * static_cast<std::size_t>(line_width));
  Real *flux_line = scratch.alloc<Real>(line_n * static_cast<std::size_t>(line_width));
  Real *colour_line = scratch.alloc<Real>(line_n * static_cast<std::size_t>(NumberOfColours));
  Real *flux_colour = scratch.alloc<Real>(line_n * static_cast<std::size_t>(NumberOfColours));
  Real *gravity_line = scratch.alloc<Real>(line_n);
  Real *diffusion_line = scratch.alloc<Real>(line_n);
  Real *flux_magnetic_line = scratch.alloc<Real>(line_n);  // for Powell fluxes
  Real *flux_def_line = scratch.alloc<Real>(line_n);       // for dual energy

  // Step 1: Identify hydro/MHD fields and precompute volumetric pressure.
  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num);
  const int vel_num[3] = {Vel1Num, Vel2Num, Vel3Num};
  const int b_num[3] = {B1Num, B2Num, B3Num};

  Real *pressure = scratch.alloc<Real>(static_cast<std::size_t>(size));
  const bool use_de_mhd = (DualEnergyFormalism != 0);
  int iso_eos = (EOSType == 3) ? 1 : 0;
  for (int ii = 0; ii < size; ++ii) {
    const Real ge_val = use_de_mhd ? BaryonField[GENum][ii] : Real(0.0);
    const Real te_vol = (iso_eos == 0) ? BaryonField[TENum][ii] : Real(0.0);
    pressure[ii] = enzo::eos::volumetric_pressure_mhd(
        BaryonField[DensNum][ii], te_vol, ge_val, BaryonField[Vel1Num][ii],
        BaryonField[Vel2Num][ii], BaryonField[Vel3Num][ii], BaryonField[B1Num][ii],
        BaryonField[B2Num][ii], BaryonField[B3Num][ii], Gamma, IsothermalSoundSpeed, iso_eos,
        use_de_mhd);
  }

  // Step 2: Precompute subgrid face bounds and Fortran-indexed slices.
  int *fistart[3], *fiend[3], *fjstart[3], *fjend[3], *nfi[3], *lindex[3], *rindex[3];
  const std::size_t subgrid_n = static_cast<std::size_t>(NumberOfSubgrids);
  for (int dim = 0; dim < 3; ++dim) {
    fistart[dim] = scratch.alloc<int>(subgrid_n);
    fiend[dim] = scratch.alloc<int>(subgrid_n);
    fjstart[dim] = scratch.alloc<int>(subgrid_n);
    fjend[dim] = scratch.alloc<int>(subgrid_n);
    nfi[dim] = scratch.alloc<int>(subgrid_n);
    lindex[dim] = scratch.alloc<int>(subgrid_n);
    rindex[dim] = scratch.alloc<int>(subgrid_n);
  }

  for (int n = 0; n < NumberOfSubgrids; ++n) {
    for (int dim = 0; dim < 3; ++dim) {
      const int idim = enzo::axis::kFaceTransverseAxes[dim][0];
      const int jdim = enzo::axis::kFaceTransverseAxes[dim][1];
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

  // Step 3: Axis-parameterized 1D sweep closure invoked cyclically below.
  auto run_sweep_axis = [&](int dim) {
    const int d0 = enzo::axis::kCyclicMap[dim][0];
    const int d1 = enzo::axis::kCyclicMap[dim][1];
    const int d2 = enzo::axis::kCyclicMap[dim][2];
    const int idim = enzo::axis::kFaceTransverseAxes[dim][0];
    const int jdim = enzo::axis::kFaceTransverseAxes[dim][1];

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

    // Active sweep bounds and CFL factor in comoving-scaled cell width.
    int startindex = 3;
    int endindex = GridDimension[dim] - 2;
    const Real dtdx = dtFixed / CellWidthTemp[dim][0];

    const int n0 = GridDimension[dim];
    const int n1 = GridDimension[idim];
    const int n2 = GridDimension[jdim];

    auto cell_idx = [&](int s, int c1, int c2) -> int {
      int coord[3];
      coord[dim] = s;
      coord[idim] = c1;
      coord[jdim] = c2;
      return enzo::axis::cell_index_3d(coord[0], coord[1], coord[2], GridDimension[0],
                                       GridDimension[1]);
    };

    auto face_idx = [&](int s, int c1, int c2) -> int {
      int coord[3];
      coord[dim] = s;
      coord[idim] = c1;
      coord[jdim] = c2;
      return enzo::axis::cell_index_3d(coord[0], coord[1], coord[2], MagneticDims[dim][0],
                                       MagneticDims[dim][1]);
    };

    // Copy time-integrated (dtdx-scaled) 1D pencil fluxes to subgrid faces.
    auto save_subgrid_face = [&](auto &FaceFluxes, int offset, int s_idx) {
      FaceFluxes[DensNum][dim][offset] = dtdx * flux_line[s_idx + line_size * 0];
      FaceFluxes[vel_num[d0]][dim][offset] = dtdx * flux_line[s_idx + line_size * 1];
      FaceFluxes[vel_num[d1]][dim][offset] = dtdx * flux_line[s_idx + line_size * 2];
      FaceFluxes[vel_num[d2]][dim][offset] = dtdx * flux_line[s_idx + line_size * 3];
      if (iso_eos == 0) {
        FaceFluxes[TENum][dim][offset] = dtdx * flux_line[s_idx + line_size * 7];
      }
      if (DualEnergyFormalism) {
        FaceFluxes[GENum][dim][offset] = dtdx * flux_def_line[s_idx];
      }
      for (int nColour = 0; nColour < NumberOfColours; ++nColour) {
        FaceFluxes[colnum[nColour]][dim][offset] = dtdx * flux_colour[s_idx + line_size * nColour];
      }
    };

    for (int c2 = 0; c2 < n2; ++c2) {
      for (int c1 = 0; c1 < n1; ++c1) {
        // Pack conserved state, entropy proxy s = P / rho^(Gamma-1), colours.
        for (int s = 0; s < n0; ++s) {
          const int index_bf = cell_idx(s, c1, c2);
          const Real rho = BaryonField[DensNum][index_bf];
          field_line[s + line_size * 0] = rho;
          field_line[s + line_size * 1] = BaryonField[vel_num[d0]][index_bf] * rho;
          field_line[s + line_size * 2] = BaryonField[vel_num[d1]][index_bf] * rho;
          field_line[s + line_size * 3] = BaryonField[vel_num[d2]][index_bf] * rho;
          field_line[s + line_size * 4] = BaryonField[b_num[d0]][index_bf];
          field_line[s + line_size * 5] = BaryonField[b_num[d1]][index_bf];
          field_line[s + line_size * 6] = BaryonField[b_num[d2]][index_bf];
          if (iso_eos == 0) {
            field_line[s + line_size * 7] = BaryonField[TENum][index_bf];
            field_line[s + line_size * 8] = pressure[index_bf] / enzo::pow(rho, Gamma - 1);
          }
          for (int nColour = 0; nColour < NumberOfColours; ++nColour) {
            colour_line[s + line_size * nColour] = BaryonField[colnum[nColour]][index_bf];
          }
          if (GravityOn) {
            gravity_line[s] = AccelerationField[dim][index_bf];
          }
        }

        for (int s = 1; s < n0; ++s) {
          diffusion_line[s] = 0.0;
        }

        // Call 1D Fortran MHDCT Riemann solver on the packed pencil.
        FORTRAN_NAME(pde1dsolver_mhd_new)(
            field_line, colour_line, &line_size, &nu, &startindex, &endindex, &NumberOfColours,
            CellWidthTemp[dim], &dtFixed, flux_magnetic_line, flux_line, flux_def_line, flux_colour,
            diffusion_line, &Gamma, &csmin, &rhomin, &MHDCTDualEnergyMethod, &MHDCTSlopeLimiter,
            &RiemannSolver, &ReconstructionMethod, &PPMDiffusionParameter, &MHDCTPowellSource,
            &Theta_Limiter, &CycleNumber, &GravityOn, gravity_line, a, &iso_eos,
            &IsothermalSoundSpeed);

        // Unpack conserved state and reconstruct pressure from entropy proxy.
        for (int s = 0; s < n0; ++s) {
          const int index_bf = cell_idx(s, c1, c2);
          const Real rho_new = field_line[s + line_size * 0];
          BaryonField[DensNum][index_bf] = rho_new;
          BaryonField[vel_num[d0]][index_bf] = field_line[s + line_size * 1] / rho_new;
          BaryonField[vel_num[d1]][index_bf] = field_line[s + line_size * 2] / rho_new;
          BaryonField[vel_num[d2]][index_bf] = field_line[s + line_size * 3] / rho_new;
          BaryonField[b_num[d0]][index_bf] = field_line[s + line_size * 4];
          BaryonField[b_num[d1]][index_bf] = field_line[s + line_size * 5];
          BaryonField[b_num[d2]][index_bf] = field_line[s + line_size * 6];
          if (iso_eos == 0) {
            BaryonField[TENum][index_bf] = field_line[s + line_size * 7];
            pressure[index_bf] = field_line[s + line_size * 8] * enzo::pow(rho_new, (Gamma - 1));
          }
          for (int nColour = 0; nColour < NumberOfColours; ++nColour) {
            BaryonField[colnum[nColour]][index_bf] = colour_line[s + line_size * nColour];
          }
        }

        // Record subgrid face fluxes and face-centered CT magnetic fluxes.
        for (int subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
          if ((c1 >= fistart[dim][subgrid] && c1 <= fiend[dim][subgrid]) &&
              (c2 >= fjstart[dim][subgrid] && c2 <= fjend[dim][subgrid])) {
            const int offset =
                (c1 - fistart[dim][subgrid]) + (c2 - fjstart[dim][subgrid]) * nfi[dim][subgrid];
            save_subgrid_face(SubgridFluxes[subgrid]->LeftFluxes, offset, lindex[dim][subgrid]);
            save_subgrid_face(SubgridFluxes[subgrid]->RightFluxes, offset, rindex[dim][subgrid]);
          }
        }

        for (int s = 3; s < n0 - 1; ++s) {
          const int index_face = face_idx(s, c1, c2);
          mag_f5[index_face] = flux_line[s - 1 + line_size * 5];
          mag_f6[index_face] = flux_line[s - 1 + line_size * 6];
        }
      }
    }
  };

  for (int n = ixyz; n < ixyz + 3; ++n) {
    run_sweep_axis(n % 3);
  }

  // Step 4: Recover specific internal energy under DualEnergyFormalism.
  if (DualEnergyFormalism && iso_eos == 0) {
    for (int ii = 0; ii < size; ++ii) {
      BaryonField[GENum][ii] = pressure[ii] / (BaryonField[DensNum][ii] * (Gamma - 1));
    }
  }

  return SUCCESS;
}
