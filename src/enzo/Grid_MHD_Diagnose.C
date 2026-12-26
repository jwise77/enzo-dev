
/***********************************************************************
/
/  GRID CLASS (CHECK THE VALIDITY OF THE MHD FIELDS AND MONITOR DIVB)
/
/  PURPOSE:  Computes DivB for both face-centered MHD-CT (enzo::hydro::is_mhd_ct(HydroMethod)) and
/            cell-centered Dedner MHD_RK (including max |Phi| stats).
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include <cmath>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoOpenMP.h"

// Compute and diagnose discrete magnetic-field divergence div(B) on active grid cells,
// writing results into DivB (allocating and zeroing it when passed as NULL) and printing
// summary norms when max(|div(B)|) > 1e-8 under debug && debug1 && debug2.
//
// Discretization:
//   MHD-CT uses forward face differences (B_d(i+1) - B_d(i)) / dx_d over GridRank axes.
//   Dedner MHD_RK uses second-order central differences (B_d(i+1) - B_d(i-1)) / (2*dx_d)
//   and tracks max(|Phi|) when the divergence-cleaning scalar Phi is present.
//
// Algorithm Steps:
//   Step 1: Guard owning rank and MHD solver, ensure host residency, and allocate DivB.
//   Step 2: Validate staggered CT face pointers or resolve cell-centered B/Phi indices.
//   Step 3: Precompute spacing factors and evaluate div(B) plus reductions in parallel.
//   Step 4: Report NaN occurrences and high-verbosity L1/L0/Max (and Max|Phi|) norms.
//
// Residency & OpenMP:
//   Owning rank only; calls RequireOnHost(..., kReadOnly). The OpenMP loop activates only
//   when inner_nt > 1, size >= 4096, and n_k > 1, reducing AbsDivB/TotalDivB/MaxDivB/MaxPhi.
int grid::MHD_Diagnose(const char *label, Real *&DivB) {
  // Step 1: Restrict to owning rank, verify MHD solver, sync to host, and allocate DivB.
  if (MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }

  const bool is_ct = (enzo::hydro::is_mhd_ct(HydroMethod) != 0);
  const bool is_rk = (HydroMethod == MHD_RK);
  if (!is_ct && !is_rk) {
    return SUCCESS;
  }

  if (is_ct) {
    this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
  } else {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }

  const int d0 = GridDimension[0];
  const int d1 = GridDimension[1];
  const int d2 = GridDimension[2];
  const int size = d0 * d1 * d2;

  if (DivB == NULL) {
    DivB = new Real[size];
    for (int i = 0; i < size; ++i) {
      DivB[i] = Real(0.0);
    }
  }

  // Step 2: Validate CT face pointers or look up cell-centered B and Dedner Phi indices.
  int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1;
  if (is_ct) {
    for (int i = 0; i < 3; ++i) {
      if (MagneticField[i] == NULL) {
        enzo::print(stderr, "MHD_Diag called with null MagField\n");
        return SUCCESS;
      }
    }
  } else {
    int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num, PhiNum) == FAIL) {
      enzo::print(stderr, "MHD_Diag: IdentifyPhysicalQuantities failed\n");
      return FAIL;
    }
    if (B1Num < 0 || B2Num < 0 || B3Num < 0) {
      enzo::print(stderr, "MHD_Diag called with missing cell-centered B fields\n");
      return SUCCESS;
    }
  }

  // Step 3: Precompute cell-width reciprocals and initialize divergence reduction scalars.
  const Real dx = CellWidth[0][0];
  const Real dy = (GridRank > 1) ? CellWidth[1][0] : Real(1.0);
  const Real dz = (GridRank > 2) ? CellWidth[2][0] : Real(1.0);
  const Real inv_2dx = Real(0.5) / dx;
  const Real inv_2dy = (GridRank > 1) ? (Real(0.5) / dy) : Real(0.0);
  const Real inv_2dz = (GridRank > 2) ? (Real(0.5) / dz) : Real(0.0);
  const Real MaxTolerance = Real(1e-8);

  Real AbsDivB = Real(0.0);
  Real TotalDivB = Real(0.0);
  Real MaxDivB = Real(-1.0);
  Real MaxPhi = Real(0.0);
  int nan_found = 0;

  const int s0 = GridStartIndex[0], e0 = GridEndIndex[0];
  const int s1 = GridStartIndex[1], e1 = GridEndIndex[1];
  const int s2 = GridStartIndex[2], e2 = GridEndIndex[2];
  [[maybe_unused]] const int n_k = e2 - s2 + 1;
  const int plane = d0 * d1;
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

  // Parallel active-zone stencil: forward face diff (CT) vs. central diff (Dedner RK).
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 4096 && n_k > 1) num_threads(inner_nt) \
    schedule(static) reduction(+ : AbsDivB, TotalDivB) reduction(max : MaxDivB, MaxPhi, nan_found)
#endif
  for (int k = s2; k <= e2; ++k) {
    for (int j = s1; j <= e1; ++j) {
      for (int i = s0; i <= e0; ++i) {
        const int index = i + d0 * (j + d1 * k);
        Real divergence = Real(0.0);
        if (is_ct) {
          divergence =
              (MagneticField[0][indexb1(i + 1, j, k)] - MagneticField[0][indexb1(i, j, k)]) / dx +
              ((GridRank < 2)
                   ? Real(0.0)
                   : (MagneticField[1][indexb2(i, j + 1, k)] - MagneticField[1][indexb2(i, j, k)]) /
                         dy) +
              ((GridRank < 3)
                   ? Real(0.0)
                   : (MagneticField[2][indexb3(i, j, k + 1)] - MagneticField[2][indexb3(i, j, k)]) /
                         dz);
        } else {
          divergence = (BaryonField[B1Num][index + 1] - BaryonField[B1Num][index - 1]) * inv_2dx;
          if (GridRank > 1) {
            divergence +=
                (BaryonField[B2Num][index + d0] - BaryonField[B2Num][index - d0]) * inv_2dy;
          }
          if (GridRank > 2) {
            divergence +=
                (BaryonField[B3Num][index + plane] - BaryonField[B3Num][index - plane]) * inv_2dz;
          }
          if (PhiNum >= 0) {
            const Real aphi = enzo::abs(BaryonField[PhiNum][index]);
            if (aphi > MaxPhi) {
              MaxPhi = aphi;
            }
          }
        }

        // Update NaN flag and L1/L0/Max divergence accumulators for this cell.
        if (std::isnan(divergence)) {
          nan_found = 1;
        }
        const Real adiv = enzo::abs(divergence);
        if (adiv > MaxDivB) {
          MaxDivB = adiv;
        }
        DivB[index] = divergence;
        AbsDivB += adiv;
        TotalDivB += divergence;
      }
    }
  }

  // Step 4: Emit NaN alert and optional L1/L0/Max diagnostic summary above tolerance.
  if (nan_found != 0) {
    enzo::print(stderr, "Nan in divergence.  That's too bad...\n");
  }
  if (MaxDivB > MaxTolerance && debug1 && debug2 && debug) {
    enzo::print(stderr, "++++ DivB larger than tolerable.  Some stats: ++++\n");
    if (is_rk && PhiNum >= 0) {
      enzo::print(stderr,
                  " ++++ L1 norm             L0 norm           L1/GridSize        Max        "
                  "Max|Phi|   {}\n",
                  label);
      enzo::print(stderr, " ++++ {:13.12e} {:13.12e} {:13.12e} {:13.12e} {:13.12e}\n", AbsDivB,
                  TotalDivB, AbsDivB / size, MaxDivB, MaxPhi);
    } else {
      enzo::print(stderr,
                  " ++++ L1 norm             L0 norm           L1/GridSize        Max    {}\n",
                  label);
      enzo::print(stderr, " ++++ {:13.12e} {:13.12e} {:13.12e} {:13.12e}\n", AbsDivB, TotalDivB,
                  AbsDivB / size, MaxDivB);
    }
  }

  return SUCCESS;
}
