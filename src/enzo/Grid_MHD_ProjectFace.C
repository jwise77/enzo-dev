/***********************************************************************
/
/  GRID CLASS Project MHD face
/
/  written by: David Collins
/  date:       January, 2005
/  modified1:
/
/  PURPOSE:  This does projection on Electric or Magnetic fields.
/            Only acts on the face of a grid.
/            The reason this is in a seperate routine is because the BaryonFields
/            are all cell centered, so there will be no need to project to non-parents.
/
/
/  NOTE: 
/
************************************************************************/

#include "preincludes.h"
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
#include "mpi/EnzoMpiExchange.h"

// Project staggered MHD-CT face MagneticField or edge AvgElectricField from a single
// periodic image `shift[3]` of this subgrid onto its abutting face/edge on ParentGrid.
//
// Discretization & Weighting:
//   Edge electric fields (MHD_ProjectE) average fine samples along the tangential overlap
//   with weight 1 / Refinement[field]. Face magnetic fields (MHD_ProjectB) average over
//   the transverse face area with weight RelativeVolume * Refinement[field]. Three-face
//   corners (and multi-face B projections) are skipped to avoid duplicate updates.
//
// Algorithm Steps:
//   Step 1: Shift subgrid by `shift[3]`, map overlap to parent/child indices, skip
//           non-overlapping images, and detect abutting boundary faces within 0.1*min(dx).
//   Step 2: Filter invalid corner/multi-face/empty slabs, select SendField, and register
//           the deferred MPI receive (tag 26) during COMMUNICATION_POST_RECEIVE.
//   Step 3: Average subgrid AvgElectricField edges onto ParentGrid.ElectricField.
//   Step 4: Average subgrid MagneticField faces onto ParentGrid.MagneticField.
//   Step 5: Transfer cross-rank buffer, clear MHD_ProjectThisFace, and free temp slots.
//
// Residency & MPI:
//   Caller (MHD_ProjectFace) enforces host residency of kMhdCt fields on local grids.
int grid::MHD_ProjectFaceShift(grid &ParentGrid, const int shift[3]) {
  int i, j, k, dim, field, skipi, skipj, skipk;
  int SkipShift = FALSE, ThisIsAFaceProjection = FALSE;
  int SendField = INT_UNDEFINED;
  int ParentStartIndex[MAX_DIMENSION], ParentDim[MAX_DIMENSION], ParentEndIndex[MAX_DIMENSION];
  int Refinement[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int SubgridStartIndex[MAX_DIMENSION];
  int i1, j1, k1, pindex, gindex;
  int ParentRegionDim[MAX_DIMENSION];
  Real RelativeVolume = 1.0;
  FLOAT MovedSubRight[3], MovedSubLeft[3], OverlapLeft, OverlapRight;
  FLOAT Some;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ParentDim[dim] = 1;
    ParentStartIndex[dim] = 0;
    ParentEndIndex[dim] = 0;
    Dim[dim] = 1;
    SubgridStartIndex[dim] = 0;
    MHD_ProjectThisFace[dim] = FALSE;
  }

  ParentGrid.ComputeRefinementFactors(this, Refinement);
  Some = CellWidth[0][0];
  for (dim = 1; dim < GridRank; dim++) {
    Some = (Some < CellWidth[dim][0]) ? Some : CellWidth[dim][0];
  }
  Some *= 0.1;

  // Step 1: Shift subgrid box by periodic image and compute parent/child overlap indices.
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    MovedSubRight[dim] = 0;
    MovedSubLeft[dim] = 0;
  }
  for (dim = 0; dim < GridRank; dim++) {
    MovedSubRight[dim] =
        GridRightEdge[dim] + shift[dim] * (DomainRightEdge[dim] - DomainLeftEdge[dim]);
    MovedSubLeft[dim] =
        GridLeftEdge[dim] + shift[dim] * (DomainRightEdge[dim] - DomainLeftEdge[dim]);
  }

  // Map overlap into child and parent indices; cross-rank sends pack the parent buffer at 0.
  for (dim = 0; dim < GridRank; dim++) {
    ParentDim[dim] = ParentGrid.GridDimension[dim];
    MHD_ProjectThisFace[dim] = FALSE;
    OverlapLeft = enzo::max(ParentGrid.GridLeftEdge[dim], MovedSubLeft[dim]);
    OverlapRight = enzo::min(ParentGrid.GridRightEdge[dim], MovedSubRight[dim]);

    ParentStartIndex[dim] =
        enzo::nint((OverlapLeft - ParentGrid.GridLeftEdge[dim]) / ParentGrid.CellWidth[dim][0]) +
        ParentGrid.GridStartIndex[dim];

    SubgridStartIndex[dim] =
        enzo::nint((OverlapLeft - MovedSubLeft[dim]) / this->CellWidth[dim][0]) +
        this->GridStartIndex[dim];

    Dim[dim] = enzo::nint((OverlapRight - OverlapLeft) / this->CellWidth[dim][0]);

    if ((MyProcessorNumber == ProcessorNumber) && (ProcessorNumber != ParentGrid.ProcessorNumber)) {
      ParentStartIndex[dim] = 0;
      ParentDim[dim] = Dim[dim] / Refinement[dim];
    }

    ParentEndIndex[dim] = ParentStartIndex[dim] + Dim[dim] / Refinement[dim] - 1;
  }
  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentDim[dim] = 1;
    ParentStartIndex[dim] = 0;
    ParentEndIndex[dim] = 0;
    Dim[dim] = 1;
    SubgridStartIndex[dim] = 0;
    MHD_ProjectThisFace[dim] = FALSE;
  }
  ThisIsAFaceProjection = FALSE;

  // Skip periodic images separated from ParentGrid by more than tolerance Some (0.1*dx).
  for (dim = 0; dim < GridRank; dim++) {
    if (MovedSubRight[dim] < ParentGrid.GridLeftEdge[dim] - Some ||
        MovedSubLeft[dim] > ParentGrid.GridRightEdge[dim] + Some) {
      SkipShift = TRUE;
      break;
    }
  }
  if (SkipShift == TRUE) {
    return SUCCESS;
  }

  // Detect abutting boundary faces along each axis and collapse projection slab to 1 cell.
  for (dim = 0; dim < GridRank; dim++) {
    if (fabs(MovedSubLeft[dim] - ParentGrid.GridRightEdge[dim]) < Some) {
      MHD_ProjectThisFace[dim] = TRUE;
      ThisIsAFaceProjection = TRUE;
      ParentStartIndex[dim] = ParentGrid.GridEndIndex[dim] + 1;
      Dim[dim] = 1;
      if ((MyProcessorNumber == ProcessorNumber) &&
          (MyProcessorNumber != ParentGrid.ProcessorNumber)) {
        ParentStartIndex[dim] = 0;
        ParentDim[dim] = 1;
      }
      ParentEndIndex[dim] = ParentStartIndex[dim];
    } else if (fabs(MovedSubRight[dim] - ParentGrid.GridLeftEdge[dim]) < Some) {
      MHD_ProjectThisFace[dim] = TRUE;
      ThisIsAFaceProjection = TRUE;
      SubgridStartIndex[dim] = GridEndIndex[dim] + 1;
      ParentStartIndex[dim] = ParentGrid.GridStartIndex[dim];
      if ((MyProcessorNumber == ProcessorNumber) &&
          (ProcessorNumber != ParentGrid.ProcessorNumber)) {
        ParentStartIndex[dim] = 0;
        ParentDim[dim] = 1;
      }
      ParentEndIndex[dim] = ParentStartIndex[dim];
      Dim[dim] = 1;
    }
  }

  // Step 2: Reject 3-face corners, multi-face B projections, and empty slabs; pick field.
  auto clear_face_flags = []() noexcept {
    for (int d = 0; d < 3; ++d) {
      MHD_ProjectThisFace[d] = FALSE;
    }
  };

  if (MHD_ProjectThisFace[0] == TRUE && MHD_ProjectThisFace[1] == TRUE &&
      MHD_ProjectThisFace[2] == TRUE) {
    clear_face_flags();
    return SUCCESS;
  }

  if (MHD_ProjectB == TRUE) {
    int numberoffaces = 0;
    for (dim = 0; dim < 3; dim++) {
      if (MHD_ProjectThisFace[dim] == TRUE) {
        numberoffaces++;
      }
    }
    if (numberoffaces > 1) {
      clear_face_flags();
      return SUCCESS;
    }
  }

  for (dim = 0; dim < GridRank; dim++) {
    if (ParentEndIndex[dim] < ParentStartIndex[dim]) {
      clear_face_flags();
      return SUCCESS;
    }
  }

  // Select staggered field type for cross-rank region sizing and transfer.
  if (MHD_ProjectE == TRUE)
    SendField = ELECTRIC_FIELD;
  if (MHD_ProjectB == TRUE)
    SendField = MAGNETIC_FIELD;
  if (SendField == INT_UNDEFINED) {
    clear_face_flags();
    return SUCCESS;
  }

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ParentRegionDim[dim] = ParentEndIndex[dim] - ParentStartIndex[dim] + 1;
  }

  // On POST_RECEIVE, stage deferred callback on tag 26 and post parent receive buffer.
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    if (ProcessorNumber != ParentGrid.ProcessorNumber &&
        MyProcessorNumber == ParentGrid.ProcessorNumber) {
#ifdef USE_MPI
      grid *self = this;
      grid *pgrid = &ParentGrid;
      const int s0 = shift[0];
      const int s1 = shift[1];
      const int s2 = shift[2];
      enzo::mpi::stage_grid_receive(
          pgrid, self, 26, /*parallel_safe=*/false, /*g2_readonly=*/true,
          [self, pgrid, s0, s1, s2](fluxes **[], int[], TopGridData *) -> int {
            const int sh[3] = {s0, s1, s2};
            return self->MHD_ProjectFaceShift(*pgrid, sh);
          });
#endif
      ParentGrid.CommunicationReceiveRegion(&ParentGrid, ProcessorNumber, SendField, NEW_ONLY,
                                            ParentStartIndex, ParentRegionDim, TRUE);
    }
    clear_face_flags();
    return SUCCESS;
  }

  RelativeVolume = 1.0;
  for (dim = 0; dim < 3; dim++)
    RelativeVolume /= Real(Refinement[dim]);

  if (ProcessorNumber == MyProcessorNumber &&
      (CommunicationDirection == COMMUNICATION_SEND ||
       CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
    bool handled_on_gpu = false;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active() && ParentGrid.ProcessorNumber == MyProcessorNumber) {
      this->EnsureMHDSlabAdopted();
      ParentGrid.EnsureMHDSlabAdopted();
      this->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
      ParentGrid.RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
      const Real *d_sub_mhd = this->GetDeviceMHDSlab();
      Real *d_par_mhd = ParentGrid.GetDeviceMHDSlab();
      if (d_sub_mhd != nullptr && d_par_mhd != nullptr) {
        struct ProjFaceGpuDesc {
          const Real *src[3];
          Real *dst[3];
          int pnx[3], pny[3], pnz[3], n[3];
          int ps[3], ss[3];
          int pd0[3], pd1[3];
          int sd0[3], sd1[3];
          int rf[3];
          int active_f[3];
          int face_flag[3];
          Real w[3];
        };
        const int dev = enzo::target::target_device();
        if (MHD_ProjectE == TRUE) {
          ProjFaceGpuDesc pd{};
          int ntot = 0;
          for (int f = 0; f < 3; ++f) {
            pd.ps[f] = ParentStartIndex[f];
            pd.ss[f] = SubgridStartIndex[f];
            pd.rf[f] = (f < GridRank) ? Refinement[f] : 1;
            pd.face_flag[f] = (MHD_ProjectThisFace[f] == TRUE) ? 1 : 0;
            if (MHD_ProjectThisFace[f] == TRUE) {
              pd.active_f[f] = 0;
              pd.n[f] = 0;
              continue;
            }
            pd.active_f[f] = 1;
            pd.src[f] = d_sub_mhd + this->GetMHDFieldOffset(6 + f);
            pd.dst[f] = d_par_mhd + ParentGrid.GetMHDFieldOffset(3 + f);
            const int end0 = ParentEndIndex[0] + ((f == 0 || MHD_ProjectThisFace[0] == TRUE) ? 0 : 1);
            const int end1 = ParentEndIndex[1] + ((f == 1 || MHD_ProjectThisFace[1] == TRUE) ? 0 : 1);
            const int end2 = ParentEndIndex[2] + ((f == 2 || MHD_ProjectThisFace[2] == TRUE) ? 0 : 1);
            pd.pnx[f] = end0 - ParentStartIndex[0] + 1;
            pd.pny[f] = end1 - ParentStartIndex[1] + 1;
            pd.pnz[f] = end2 - ParentStartIndex[2] + 1;
            pd.n[f] = pd.pnx[f] * pd.pny[f] * pd.pnz[f];
            pd.pd0[f] = ParentDim[0] + ((f == 0) ? 0 : 1);
            pd.pd1[f] = ParentDim[1] + ((f == 1) ? 0 : 1);
            pd.sd0[f] = ElectricDims[f][0];
            pd.sd1[f] = ElectricDims[f][1];
            pd.w[f] = Real(1.0) / Real(Refinement[f]);
            ntot += pd.n[f];
          }
          if (ntot > 0) {
            enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    firstprivate(pd, ntot)
            for (int idx = 0; idx < ntot; ++idx) {
              int f = 0;
              int l = idx;
              if (l >= pd.n[0]) {
                l -= pd.n[0];
                f = 1;
                if (l >= pd.n[1]) {
                  l -= pd.n[1];
                  f = 2;
                }
              }
              const int pl = pd.pnx[f] * pd.pny[f];
              const int k1 = l / pl;
              const int rem = l - k1 * pl;
              const int j1 = rem / pd.pnx[f];
              const int i1 = rem - j1 * pd.pnx[f];
              const int pi = pd.ps[0] + i1;
              const int pj = pd.ps[1] + j1;
              const int pk = pd.ps[2] + k1;
              const int si0 = pd.ss[0] + i1 * pd.rf[0];
              const int sj0 = pd.ss[1] + j1 * pd.rf[1];
              const int sk0 = pd.ss[2] + k1 * pd.rf[2];
              const int sstride = (f == 0) ? 1 : ((f == 1) ? pd.sd0[f] : (pd.sd0[f] * pd.sd1[f]));
              const int sbase = si0 + pd.sd0[f] * (sj0 + pd.sd1[f] * sk0);
              Real acc = Real(0.0);
              const int nref = pd.rf[f];
              for (int s = 0; s < nref; ++s) {
                acc += pd.src[f][sbase + s * sstride];
              }
              pd.dst[f][pi + pd.pd0[f] * (pj + pd.pd1[f] * pk)] = acc * pd.w[f];
            }
          }
        }
        if (MHD_ProjectB == TRUE) {
          ProjFaceGpuDesc pd{};
          int ntot = 0;
          for (int f = 0; f < 3; ++f) {
            pd.ps[f] = ParentStartIndex[f];
            pd.ss[f] = SubgridStartIndex[f];
            pd.rf[f] = (f < GridRank) ? Refinement[f] : 1;
            if (ThisIsAFaceProjection == TRUE && MHD_ProjectThisFace[f] != TRUE) {
              pd.active_f[f] = 0;
              pd.n[f] = 0;
              continue;
            }
            pd.active_f[f] = 1;
            pd.src[f] = d_sub_mhd + this->GetMHDFieldOffset(f);
            pd.dst[f] = d_par_mhd + ParentGrid.GetMHDFieldOffset(f);
            const int add0 = (f == 0) ? ((MHD_ProjectThisFace[0] == TRUE) ? 0 : 1) : 0;
            const int add1 = (f == 1) ? ((MHD_ProjectThisFace[1] == TRUE) ? 0 : 1) : 0;
            const int add2 = (f == 2) ? ((MHD_ProjectThisFace[2] == TRUE) ? 0 : 1) : 0;
            pd.pnx[f] = (ParentEndIndex[0] + add0) - ParentStartIndex[0] + 1;
            pd.pny[f] = (ParentEndIndex[1] + add1) - ParentStartIndex[1] + 1;
            pd.pnz[f] = (ParentEndIndex[2] + add2) - ParentStartIndex[2] + 1;
            pd.n[f] = pd.pnx[f] * pd.pny[f] * pd.pnz[f];
            pd.pd0[f] = ParentDim[0] + ((f == 0) ? 1 : 0);
            pd.pd1[f] = ParentDim[1] + ((f == 1) ? 1 : 0);
            pd.sd0[f] = MagneticDims[f][0];
            pd.sd1[f] = MagneticDims[f][1];
            pd.w[f] = RelativeVolume * Real(Refinement[f]);
            ntot += pd.n[f];
          }
          if (ntot > 0) {
            enzo::exec::detail::invoke_pre_omp_offload_hook();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    firstprivate(pd, ntot)
            for (int idx = 0; idx < ntot; ++idx) {
              int f = 0;
              int l = idx;
              if (l >= pd.n[0]) {
                l -= pd.n[0];
                f = 1;
                if (l >= pd.n[1]) {
                  l -= pd.n[1];
                  f = 2;
                }
              }
              const int pl = pd.pnx[f] * pd.pny[f];
              const int k1 = l / pl;
              const int rem = l - k1 * pl;
              const int j1 = rem / pd.pnx[f];
              const int i1 = rem - j1 * pd.pnx[f];
              const int pi = pd.ps[0] + i1;
              const int pj = pd.ps[1] + j1;
              const int pk = pd.ps[2] + k1;
              const int si0 = pd.ss[0] + i1 * pd.rf[0];
              const int sj0 = pd.ss[1] + j1 * pd.rf[1];
              const int sk0 = pd.ss[2] + k1 * pd.rf[2];
              const int ni = (f == 0) ? 1 : pd.rf[0];
              const int nj = (f == 1) ? 1 : pd.rf[1];
              const int nk = (f == 2) ? 1 : pd.rf[2];
              Real acc = Real(0.0);
              for (int sk = 0; sk < nk; ++sk) {
                for (int sj = 0; sj < nj; ++sj) {
                  for (int si = 0; si < ni; ++si) {
                    acc += pd.src[f][(si0 + si) + pd.sd0[f] * ((sj0 + sj) + pd.sd1[f] * (sk0 + sk))];
                  }
                }
              }
              pd.dst[f][pi + pd.pd0[f] * (pj + pd.pd1[f] * pk)] = acc * pd.w[f];
            }
          }
        }
        handled_on_gpu = true;
      }
    }
#endif
    if (!handled_on_gpu) {
      if (enzo::target::gpu_active()) {
        if (ProcessorNumber == MyProcessorNumber) {
          this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
        }
        if (ParentGrid.ProcessorNumber == MyProcessorNumber) {
          ParentGrid.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
        }
      }
      // Step 3: Average subgrid AvgElectricField edges onto ParentGrid.ElectricField.
    if (MHD_ProjectE == TRUE) {
      int MHDeDim[3][3], MHDeParentDim[3][3], MHDeParentSize[3] = {1, 1, 1};
      int MHDeParentEndIndex[3][3];
      Real RefineInv;

      for (field = 0; field < 3; field++) {
        if (MHD_ProjectThisFace[field] == TRUE)
          continue;

        for (dim = 0; dim < 3; dim++) {
          MHDeDim[field][dim] = Dim[dim] + ((field == dim)                       ? 0
                                            : (MHD_ProjectThisFace[dim] == TRUE) ? 0
                                                                                 : 1);
          MHDeParentEndIndex[field][dim] =
              ParentEndIndex[dim] + ((field == dim)                       ? 0
                                     : (MHD_ProjectThisFace[dim] == TRUE) ? 0
                                                                          : 1);
          MHDeParentDim[field][dim] = ParentDim[dim] + ((field == dim) ? 0 : 1);
          MHDeParentSize[field] *= MHDeParentDim[field][dim];
        }

        if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
          if (ParentGrid.ElectricField[field] != NULL) {
            ParentGrid.FreeElectricFieldSlot(field);
          }
          ParentGrid.ElectricField[field] = new Real[MHDeParentSize[field]];
          for (i = 0; i < MHDeParentSize[field]; i++)
            ParentGrid.ElectricField[field][i] = 0.0;
        }

        for (k = ParentStartIndex[2]; k <= MHDeParentEndIndex[field][2]; k++)
          for (j = ParentStartIndex[1]; j <= MHDeParentEndIndex[field][1]; j++)
            for (i = ParentStartIndex[0]; i <= MHDeParentEndIndex[field][0]; i++) {
              pindex = i + MHDeParentDim[field][0] * (j + MHDeParentDim[field][1] * k);
              ParentGrid.ElectricField[field][pindex] = 0.0;
            }
      }

      // Accumulate with weight 1/Refinement[field]; stride by 1 along edge, r across it.
      for (field = 0; field < 3; field++) {
        if (MHD_ProjectThisFace[field] == TRUE)
          continue;

        RefineInv = 1.0 / Refinement[field];
        for (k = 0; k < MHDeDim[field][2]; k += ((field == 2) ? 1 : Refinement[2])) {
          k1 = k / Refinement[2];
          for (j = 0; j < MHDeDim[field][1]; j += ((field == 1) ? 1 : Refinement[1])) {
            j1 = j / Refinement[1];
            pindex = ParentStartIndex[0] + (j1 + ParentStartIndex[1]) * MHDeParentDim[field][0] +
                     (k1 + ParentStartIndex[2]) * MHDeParentDim[field][1] * MHDeParentDim[field][0];
            gindex = SubgridStartIndex[0] + (j + SubgridStartIndex[1]) * ElectricDims[field][0] +
                     (k + SubgridStartIndex[2]) * ElectricDims[field][1] * ElectricDims[field][0];
            for (i = 0; i < MHDeDim[field][0]; i += ((field == 0) ? 1 : Refinement[0])) {
              i1 = i / Refinement[0];
              ParentGrid.ElectricField[field][pindex + i1] +=
                  AvgElectricField[field][gindex + i] * RefineInv;
            }
          }
        }
      }
    }

    // Step 4: Average subgrid face MagneticField onto coincident ParentGrid face.
    if (MHD_ProjectB == TRUE) {
      int MHDDim[3][3], MHDParentDim[3][3], MHDParentSize[3] = {1, 1, 1}, MHDParentEndIndex[3][3];

      for (field = 0; field < 3; field++) {
        if (ThisIsAFaceProjection == TRUE && MHD_ProjectThisFace[field] != TRUE) {
          continue;
        }

        for (dim = 0; dim < 3; dim++) {
          MHDDim[field][dim] =
              Dim[dim] + ((field == dim) ? ((MHD_ProjectThisFace[field] == TRUE) ? 0 : 1) : 0);
          MHDParentEndIndex[field][dim] =
              ParentEndIndex[dim] +
              ((field == dim) ? ((MHD_ProjectThisFace[field] == TRUE) ? 0 : 1) : 0);
          MHDParentDim[field][dim] = ParentDim[dim] + ((field == dim) ? 1 : 0);
          MHDParentSize[field] *= MHDParentDim[field][dim];
        }

        if (ParentGrid.ProcessorNumber != MyProcessorNumber) {
          ParentGrid.FreeMagneticFieldSlot(field);
          ParentGrid.MagneticField[field] = new Real[MHDParentSize[field]];
        }

        for (k = ParentStartIndex[2]; k <= MHDParentEndIndex[field][2]; k++)
          for (j = ParentStartIndex[1]; j <= MHDParentEndIndex[field][1]; j++)
            for (i = ParentStartIndex[0]; i <= MHDParentEndIndex[field][0]; i++) {
              pindex = i + (k * MHDParentDim[field][1] + j) * MHDParentDim[field][0];
              ParentGrid.MagneticField[field][pindex] = 0.0;
            }

        // Stride by Refinement[field] along normal axis; weight = transverse area inverse.
        skipi = (field == 0) ? Refinement[0] : 1;
        skipj = (field == 1) ? Refinement[1] : 1;
        skipk = (field == 2) ? Refinement[2] : 1;
        const Real weight = RelativeVolume * Refinement[field];

        for (k = 0; k < MHDDim[field][2]; k += skipk) {
          k1 = k / Refinement[2];
          for (j = 0; j < MHDDim[field][1]; j += skipj) {
            j1 = j / Refinement[1];
            pindex = ParentStartIndex[0] + (j1 + ParentStartIndex[1]) * MHDParentDim[field][0] +
                     (k1 + ParentStartIndex[2]) * MHDParentDim[field][0] * MHDParentDim[field][1];
            gindex = SubgridStartIndex[0] + (j + SubgridStartIndex[1]) * MagneticDims[field][0] +
                     (k + SubgridStartIndex[2]) * MagneticDims[field][0] * MagneticDims[field][1];
            for (i = 0; i < MHDDim[field][0]; i += skipi) {
              i1 = i / Refinement[0];
              ParentGrid.MagneticField[field][pindex + i1] +=
                  MagneticField[field][gindex + i] * weight;
            }
          }
        }
      }
    }
    }  // if (!handled_on_gpu)
  }

  // Step 5: Send/receive cross-rank buffer, clear face flags, and free third-party slots.
  if (ProcessorNumber != ParentGrid.ProcessorNumber) {
    ParentGrid.CommunicationReceiveRegion(&ParentGrid, ProcessorNumber, SendField, NEW_ONLY,
                                          ParentStartIndex, ParentRegionDim, TRUE);
  }

  clear_face_flags();

  if (MyProcessorNumber != ParentGrid.ProcessorNumber &&
      ProcessorNumber != ParentGrid.ProcessorNumber) {
    for (field = 0; field < 3; field++) {
      ParentGrid.FreeElectricFieldSlot(field);
      ParentGrid.FreeMagneticFieldSlot(field);
    }
  }

  return SUCCESS;
}

// Project staggered MHD-CT face MagneticField or edge AvgElectricField from this subgrid
// onto ParentGrid across all periodic boundary images allowed by LeftFaceBoundaryCondition.
// Filters non-MHD-CT grids and MPI phase/rank ownership, ensures kMhdCt fields are
// host-resident on local grids outside POST_RECEIVE, calls MHD_ProjectFaceShift() for
// each valid shift, and runs DebugCheck afterwards.
int grid::MHD_ProjectFace(grid &ParentGrid, boundary_type LeftFaceBoundaryCondition[],
                          boundary_type RightFaceBoundaryCondition[]) {
  if (enzo::hydro::is_mhd_ct(HydroMethod) != TRUE || NumberOfBaryonFields == 0)
    return SUCCESS;

  if (MyProcessorNumber != ProcessorNumber && MyProcessorNumber != ParentGrid.ProcessorNumber) {
    return SUCCESS;
  }

  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    if (ProcessorNumber == ParentGrid.ProcessorNumber ||
        MyProcessorNumber != ParentGrid.ProcessorNumber) {
      return SUCCESS;
    }
  } else if (CommunicationDirection == COMMUNICATION_SEND) {
    if (MyProcessorNumber != ProcessorNumber) {
      return SUCCESS;
    }
  } else if (CommunicationDirection == COMMUNICATION_RECEIVE) {
    if (MyProcessorNumber != ParentGrid.ProcessorNumber) {
      return SUCCESS;
    }
  }

  // Ensure host residency for cross-rank pairs (local GPU pairs stay device-resident in Shift).
  const bool local_gpu_pair = enzo::target::gpu_active() &&
                              ProcessorNumber == MyProcessorNumber &&
                              ParentGrid.ProcessorNumber == MyProcessorNumber;
  if (!local_gpu_pair) {
    if (MyProcessorNumber == ProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    }
    if (MyProcessorNumber == ParentGrid.ProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      ParentGrid.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    }
  }

  // Sweep all 27 periodic shifts, skipping non-zero offsets on non-periodic/inactive axes.
  int shift[3];
  for (shift[2] = -1; shift[2] <= 1; shift[2]++) {
    for (shift[1] = -1; shift[1] <= 1; shift[1]++) {
      for (shift[0] = -1; shift[0] <= 1; shift[0]++) {
        bool skip_shift = false;
        for (int dim = 0; dim < MAX_DIMENSION; dim++) {
          if ((dim >= GridRank || LeftFaceBoundaryCondition[dim] != periodic) && shift[dim] != 0) {
            skip_shift = true;
            break;
          }
        }
        if (skip_shift) {
          continue;
        }
        if (this->MHD_ProjectFaceShift(ParentGrid, shift) == FAIL) {
          return FAIL;
        }
      }
    }
  }

  if (CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
    this->DebugCheck("MHD ProjectFace, after");
  }
  return SUCCESS;
}
