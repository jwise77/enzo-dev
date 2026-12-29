/***********************************************************************
/
/  GRID CLASS (UPDATE MAGNETIC FIELDS)
/
/  written by: David Collins
/  date:       2005?
/  modified1:
/
/  PURPOSE: Takes the curl a second time, after UpdateFromFinerGrids
/           replaces ElectricField with the fine grid data.
/  Behavior: In order to keep DivB=0 in a cosmological simulation,
/            the magnetic field that is advanced is
/            B_{half comoving} = B_{comoving}*sqrt(a).
/            The rest of enzo stores B_{comoving} in MagneticField and BaryonField[BiNum].
/            Thus in this routine, the following takes place:
/
/            B_{half comoving}^{N} = B_{comoving}^{N}*sqrt{a^{N}}
/            B_{half}^{N+1} = B_{half}^N - Curl(E_{half comoving})
/            B_{comoving}^{N+1} = B_{half}^{N+1}/sqrt{a^{N+1}}

/  Inputs:  level; if level > 0, the Average Electric field is updated.
/                  THis is unnecessary on the root grid.
/           TimeIsBeforeSetLevelTimestep: The second call to this
/                  routine is after SetLevelTimestep, so
/                  grid->Time = t^{N+1}
/                  but the update still needs t^{N}, t^{N+1},
/                  so t^{N} = grid->Time - grid->dtFixed.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "ErrorExceptions.h"
#include <stdio.h>
#include <math.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoExec.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"

// Recomputes face-centered MagneticField via MHD_Curl (mode 2) after
// UpdateFromFinerGrids overwrites ElectricField with fine-grid values,
// re-centers B, and accumulates AvgElectricField on subgrids (level > 0,
// post-SetLevelTimestep). Under ComovingCoordinates, OldMagneticField is
// scaled by sqrt(a^N) before the curl and rescaled by 1/sqrt(a^N) while
// MagneticField is rescaled by 1/sqrt(a^{N+1}) so div(B) = 0 holds in
// half-comoving variables B_half = B_comoving * sqrt(a). When
// TimeIsBeforeSetLevelTimestep is false (after SetLevelTimestep), the
// interval is [Time - dtFixed, Time]; otherwise [Time, Time + dtFixed].
// Requires host residency for kMhdCt | kOldMhdCt (read-write) on the
// owning rank; no-op otherwise or when MHD_ProjectE != TRUE.
int grid::MHD_UpdateMagneticField(int level, LevelHierarchyEntry *NextLevel,
                                  int TimeIsBeforeSetLevelTimestep) {
  if (MyProcessorNumber != ProcessorNumber || enzo::hydro::is_mhd_ct(HydroMethod) != TRUE)
    return SUCCESS;

  //if we're projecting the magnetic field, this routine isn't necessary.
  //Note that one should never project the magnetic field.
  if (MHD_ProjectE != TRUE)
    return SUCCESS;
  FLOAT aN = 1, dadtN = 0, aNp1 = 1, dadtNp1 = 0, sqrt_aN = 1.0, inv_sqrt_aN = 1.0,
        inv_sqrt_aNp1 = 1.0;
  FLOAT tN, tNp1;  //t^{N}, t^{N+1}
  const bool rk_uct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  int CurlStart[3] = {rk_uct ? GridStartIndex[0] : 0, rk_uct ? GridStartIndex[1] : 0,
                      rk_uct ? GridStartIndex[2] : 0};
  int CurlEnd[3] = {rk_uct ? GridEndIndex[0] : (GridDimension[0] - 1),
                    rk_uct ? GridEndIndex[1] : (GridDimension[1] - 1),
                    rk_uct ? GridEndIndex[2] : (GridDimension[2] - 1)};
  int i, field;

  if (TimeIsBeforeSetLevelTimestep) {
    tN = Time;
    tNp1 = Time + dtFixed;
  } else {
    tN = Time - dtFixed;
    tNp1 = Time;
  }
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(tN, &aN, &dadtN);
    CosmologyComputeExpansionFactor(tNp1, &aNp1, &dadtNp1);
    sqrt_aN = sqrt(aN);
    inv_sqrt_aNp1 = 1. / sqrt(aNp1);
    inv_sqrt_aN = 1. / sqrt_aN;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    this->EnsureMHDSlabAdopted();
    this->EnsureOldMHDSlab();
    this->RequireOnDevice(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    Real *d_mhd = this->GetDeviceMHDSlab();
    const Real *d_old_mhd = this->GetDeviceOldMHDSlab();
    if (d_mhd != nullptr && d_old_mhd != nullptr) {
      struct MhdCurlUpdateGpuDesc {
        Real *mag[3];
        const Real *old_mag[3];
        const Real *elec[3];
        Real *avg_elec[3];
        Real dtdx[3];
        Real sq_an;
        Real inv_sq_anp1;
        int cs[3];
        int nx[3], ny[3], nz[3], n[3];
        int md0[3], md1[3];
        int ed0[3], ed1[3];
        int esz[3];
        int db[3][2];
        int ok[3][2];
        int rank;
      };
      MhdCurlUpdateGpuDesc cd{};
      cd.rank = GridRank;
      cd.sq_an = ComovingCoordinates ? static_cast<Real>(sqrt_aN) : Real(1.0);
      cd.inv_sq_anp1 = ComovingCoordinates ? static_cast<Real>(inv_sqrt_aNp1) : Real(1.0);
      cd.db[0][0] = GridDimension[0] + 1;
      cd.db[0][1] = (GridDimension[0] + 1) * GridDimension[1];
      cd.db[1][0] = GridDimension[0] * (GridDimension[1] + 1);
      cd.db[1][1] = 1;
      cd.db[2][0] = 1;
      cd.db[2][1] = GridDimension[0];
      for (int f = 0; f < 3; ++f) {
        cd.ok[f][0] = 1;
        cd.ok[f][1] = 1;
      }
      if (GridRank < 3) {
        cd.ok[0][1] = 0;
        cd.ok[1][0] = 0;
      }
      if (GridRank < 2) {
        cd.ok[0][0] = 0;
        cd.ok[2][1] = 0;
      }
      int ntot = 0;
      int etot = 0;
      for (int f = 0; f < 3; ++f) {
        cd.mag[f] = d_mhd + this->GetMHDFieldOffset(f);
        cd.old_mag[f] = d_old_mhd + this->GetOldMHDFieldOffset(f);
        cd.elec[f] = d_mhd + this->GetMHDFieldOffset(3 + f);
        cd.avg_elec[f] = d_mhd + this->GetMHDFieldOffset(6 + f);
        cd.dtdx[f] = (f < GridRank && CellWidth[f][0] != 0.0)
                         ? static_cast<Real>(1.0 / CellWidth[f][0])
                         : Real(0.0);
        cd.cs[f] = CurlStart[f];
        cd.md0[f] = MagneticDims[f][0];
        cd.md1[f] = MagneticDims[f][1];
        cd.ed0[f] = ElectricDims[f][0];
        cd.ed1[f] = ElectricDims[f][1];
        cd.esz[f] = ElectricSize[f];
        etot += cd.esz[f];
        if (GridRank == 1 && f == 0) {
          cd.nx[f] = 0;
          cd.ny[f] = 0;
          cd.nz[f] = 0;
          cd.n[f] = 0;
        } else {
          cd.nx[f] = CurlEnd[0] + MHDAdd[0][f] - CurlStart[0] + 1;
          cd.ny[f] = CurlEnd[1] + MHDAdd[1][f] - CurlStart[1] + 1;
          cd.nz[f] = CurlEnd[2] + MHDAdd[2][f] - CurlStart[2] + 1;
          cd.n[f] = cd.nx[f] * cd.ny[f] * cd.nz[f];
        }
        ntot += cd.n[f];
      }
      const int dev = enzo::target::target_device();
      if (ntot > 0) {
        enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    firstprivate(cd, ntot)
        for (int idx = 0; idx < ntot; ++idx) {
          int dimX = 0;
          int l = idx;
          if (l >= cd.n[0]) {
            l -= cd.n[0];
            dimX = 1;
            if (l >= cd.n[1]) {
              l -= cd.n[1];
              dimX = 2;
            }
          }
          const int pl = cd.nx[dimX] * cd.ny[dimX];
          const int kk = cd.cs[2] + l / pl;
          const int rem = l - (kk - cd.cs[2]) * pl;
          const int jj = cd.cs[1] + rem / cd.nx[dimX];
          const int ii = cd.cs[0] + rem - (jj - cd.cs[1]) * cd.nx[dimX];
          const int dimY = (dimX == 0) ? 1 : ((dimX == 1) ? 2 : 0);
          const int dimZ = (dimX == 0) ? 2 : ((dimX == 1) ? 0 : 1);
          const int bdex = ii + cd.md0[dimX] * (jj + cd.md1[dimX] * kk);
          const int e1 = ii + cd.ed0[dimZ] * (jj + cd.ed1[dimZ] * kk);
          const int e2 = e1 + cd.db[dimX][0];
          const int e3 = ii + cd.ed0[dimY] * (jj + cd.ed1[dimY] * kk);
          const int e4 = e3 + cd.db[dimX][1];
          const Real curl =
              ((cd.ok[dimX][0] == 1) ? cd.dtdx[dimY] * (cd.elec[dimZ][e2] - cd.elec[dimZ][e1])
                                     : Real(0.0)) -
              ((cd.ok[dimX][1] == 1) ? cd.dtdx[dimZ] * (cd.elec[dimY][e4] - cd.elec[dimY][e3])
                                     : Real(0.0));
          cd.mag[dimX][bdex] = (cd.sq_an * cd.old_mag[dimX][bdex] - curl) * cd.inv_sq_anp1;
        }
      }
      const bool preserve_te = (TimeIsBeforeSetLevelTimestep == FALSE) && (NextLevel != NULL) &&
                               (ProperNestingBufferZones != 0 || rk_uct) &&
                               (rk_uct || MHDCTUseSpecificEnergy != FALSE);
      CenterMagneticField(NULL, NULL, preserve_te);
      if (level > 0 && TimeIsBeforeSetLevelTimestep == FALSE && etot > 0) {
        if (AvgElectricField[0] == NULL || AvgElectricField[1] == NULL ||
            AvgElectricField[2] == NULL) {
          ENZO_FAIL("AvgElectricField is null!");
        }
        enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    firstprivate(cd, etot)
        for (int idx = 0; idx < etot; ++idx) {
          int f = 0;
          int l = idx;
          if (l >= cd.esz[0]) {
            l -= cd.esz[0];
            f = 1;
            if (l >= cd.esz[1]) {
              l -= cd.esz[1];
              f = 2;
            }
          }
          cd.avg_elec[f][l] += cd.elec[f][l];
        }
      }
      return SUCCESS;
    }
  }
#endif

  this->RequireOnHost(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                      enzo::target::AccessMode::kReadWrite);
  if (ComovingCoordinates) {
    //Since MagneticField = OldMagneticField - Curl,
    //we only need to update OldMagneticField to half-comoving
    for (field = 0; field < 3; field++) {
      for (i = 0; i < MagneticSize[field]; i++) {
        OldMagneticField[field][i] *= sqrt_aN;
      }
    }
  }

  MHD_Curl(CurlStart, CurlEnd, 2);
  if (ComovingCoordinates) {
    if (rk_uct) {
      for (field = 0; field < 3; field++) {
        if (GridRank == 1 && field == 0) {
          continue;
        }
        const int md0 = MagneticDims[field][0];
        const int md1 = MagneticDims[field][1];
        for (int kk = CurlStart[2]; kk <= CurlEnd[2] + MHDAdd[2][field]; kk++) {
          for (int jj = CurlStart[1]; jj <= CurlEnd[1] + MHDAdd[1][field]; jj++) {
            for (int ii = CurlStart[0]; ii <= CurlEnd[0] + MHDAdd[0][field]; ii++) {
              MagneticField[field][ii + md0 * (jj + md1 * kk)] *= inv_sqrt_aNp1;
            }
          }
        }
      }
    } else {
      for (field = 0; field < 3; field++) {
        for (i = 0; i < MagneticSize[field]; i++) {
          MagneticField[field][i] *= inv_sqrt_aNp1;
        }
      }
    }
    for (field = 0; field < 3; field++) {
      for (i = 0; i < MagneticSize[field]; i++) {
        OldMagneticField[field][i] *= inv_sqrt_aN;
      }
    }
  }
  const bool preserve_te = (TimeIsBeforeSetLevelTimestep == FALSE) && (NextLevel != NULL) &&
                           (ProperNestingBufferZones != 0 || rk_uct) &&
                           (rk_uct || MHDCTUseSpecificEnergy != FALSE);
  CenterMagneticField(NULL, NULL, preserve_te);

  //Also update AvgElectricField, if this is a subgrid, and
  //after UpdateFromFinerGrids
  if (level > 0 && TimeIsBeforeSetLevelTimestep == FALSE) {
    for (field = 0; field < 3; field++) {
      if (AvgElectricField[field] == NULL)
        ENZO_FAIL("AvgElectricField is null!");

      for (int i = 0; i < ElectricSize[field]; i++) {
        AvgElectricField[field][i] += ElectricField[field][i];
      }
    }  //field
  }  //level>0

  return SUCCESS;
}
