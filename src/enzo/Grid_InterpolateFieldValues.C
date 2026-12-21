/***********************************************************************
/
/  GRID CLASS (INTERPOLATE FIELD VALUES FROM PARENT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/    This function interpolates boundary values from the parent grid
/    (specified in the argument) to the current grid.  The interpolation
/    used should be monotonic and conservative (and preferably third-
/    order accurate).  The values are also interpolated linearly in time,
/    using the OldBaryonField and BaryonField of the parent.  Make sure
/    that both of these fields have intact boundary values.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "rk/RkProlongHP.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(interpolate)(int *rank, Real *pfield, int pdim[], int pis[], int pie[],
                                          int r[], Real *field, int dim[], int is[], Real *work,
                                          interpolation_type *imethod, int *posflag, int *ierror);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, int parentdim[], int refine[], Real *childx,
    Real *childy, Real *childz, int childdim[], int childstart[], int refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, int otherdim[], int otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    int *DBxFlag, int *DByFlag, int *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey, FLOAT *cellsizez,
    int *face, int *step, int *counter);

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                    int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                    int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                    int *rstart1, int *rstart2, int *rstart3, int *rend1,
                                    int *rend2, int *rend3);
extern "C" void FORTRAN_NAME(combine3d)(Real *source1, Real *weight1, Real *source2, Real *weight2,
                                        Real *dest, int *sdim1, int *sdim2, int *sdim3, int *ddim1,
                                        int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                        int *sstart3, int *dstart1, int *dstart2, int *dstart3,
                                        int *ivel_flag, int *irefine);

int MakeFieldConservative(field_type field);

namespace {

enum IfvMethodCode : std::uint8_t {
  kIfvDebugZero = 0,
  kIfvSecondOrderA = 1,
  kIfvCIC = 2,
  kIfvNGP = 3,
};

struct IfvFieldMeta {
  std::uint8_t is_conservative = 0;
  std::uint8_t method = 0;
  std::uint8_t posflag = 0;
  std::uint8_t pad = 0;
};

struct IfvSubDesc {
  Real *d_child = nullptr;
  const Real *d_parent = nullptr;
  std::size_t child_stride = 0;
  std::size_t parent_stride = 0;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1, gsize = 1;
  int pd0 = 1, pd1 = 1;
  int ps0 = 0, ps1 = 0, ps2 = 0;
  int cdim0 = 1, cdim1 = 1, cdim2 = 1;
  int cplane = 1, ncoarse = 1;
  int r0 = 1, r1 = 1, r2 = 1;
  int off0 = 0, off1 = 0, off2 = 0;
  int nbf = 0;
  int meta_off = 0;
  int dens_f = -1;
  int conservative_interp = 0;
  int dual_energy = 0;
  int use_mhd = 0;
  int ge_f = -1, te_f = -1;
  int v1_f = -1, v2_f = -1, v3_f = -1;
  int b1_f = -1, b2_f = -1, b3_f = -1;
};

bool ifv_subgrid_gpu_eligible(int rank, int nbf, int child_proc, int parent_proc, int child_accel,
                              int parent_accel, const int field_types[],
                              const int SecondOrderBFlag[]) {
  if (!enzo::target::gpu_active() || enzo::hydro::is_mhd_ct(HydroMethod) || RandomForcing) {
    return false;
  }
  if (rank != 3 || nbf <= 0) {
    return false;
  }
  if (child_proc != MyProcessorNumber || parent_proc != MyProcessorNumber) {
    return false;
  }
  if (child_accel != FALSE || parent_accel != FALSE) {
    return false;
  }
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = static_cast<field_type>(field_types[f]);
    if (ft == DebugField) {
      continue;
    }
    interpolation_type lm = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro) {
      lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
    }
    if (FieldTypeNoInterpolate(ft) == TRUE) {
      lm = FirstOrderA;
    }
    const bool ok_method = (lm == SecondOrderA) ||
                           (lm == SecondOrderB && SecondOrderBFlag[f] == 2) ||
                           (lm == SecondOrderC) || (lm == FirstOrderA);
    if (!ok_method) {
      return false;
    }
  }
  return true;
}

}  // namespace

int grid::InterpolateFieldValuesBatch(HierarchyEntry *Subgrids[], const int *local_indices,
                                      int count, LevelHierarchyEntry *OldFineLevel,
                                      TopGridData *MetaData) {
  if (count <= 0 || Subgrids == NULL || local_indices == NULL) {
    return SUCCESS;
  }
  if (!enzo::target::gpu_active() || enzo::hydro::is_mhd_ct(HydroMethod) || RandomForcing) {
    for (int idx = 0; idx < count; ++idx) {
      const int sg = local_indices[idx];
      if (Subgrids[sg]->GridData->InterpolateFieldValues(Subgrids[sg]->ParentGrid->GridData,
                                                         OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  std::vector<IfvSubDesc> h_subs;
  std::vector<IfvFieldMeta> h_metas;
  std::vector<enzo::batch::BatchTile> h_tiles1;
  std::vector<enzo::batch::BatchTile> h_tiles2;
  std::vector<grid *> batch_children;
  h_subs.reserve(static_cast<std::size_t>(count));
  batch_children.reserve(static_cast<std::size_t>(count));

  for (int idx = 0; idx < count; ++idx) {
    const int sg = local_indices[idx];
    grid *child = Subgrids[sg]->GridData;
    grid *parent = Subgrids[sg]->ParentGrid->GridData;

    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    if (InterpolationMethod == SecondOrderB) {
      for (int f = 0; f < child->NumberOfBaryonFields; ++f) {
        SecondOrderBFlag[f] = 2;
      }
    }
    if (HydroMethod == Zeus_Hydro) {
      for (int f = 0; f < child->NumberOfBaryonFields; ++f) {
        if (child->FieldType[f] >= Velocity1 && child->FieldType[f] <= Velocity3) {
          SecondOrderBFlag[f] = child->FieldType[f] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[f] = 0;
        }
      }
    }

    if (!ifv_subgrid_gpu_eligible(child->GridRank, child->NumberOfBaryonFields,
                                  child->ProcessorNumber, parent->ProcessorNumber,
                                  child->AccelerationHack, parent->AccelerationHack,
                                  child->FieldType, SecondOrderBFlag)) {
      if (child->InterpolateFieldValues(parent, OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
      continue;
    }

    child->Time = parent->Time;
    const int nbf = child->NumberOfBaryonFields;
    const int densfield = FindField(Density, child->FieldType, nbf);
    if (densfield < 0) {
      ENZO_FAIL("No density field!");
    }

    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, Refinement);

    int StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION], Offset[MAX_DIMENSION];
    int ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION];
    int GridSize = 1;
    for (int dim = 0; dim < child->GridRank; ++dim) {
      StartIndex[dim] = enzo::nint((child->CellLeftEdge[dim][0] - parent->CellLeftEdge[dim][0]) /
                                   child->CellWidth[dim][0]);
      EndIndex[dim] = enzo::nint((child->CellLeftEdge[dim][child->GridDimension[dim] - 1] +
                                  child->CellWidth[dim][child->GridDimension[dim] - 1] -
                                  parent->CellLeftEdge[dim][0]) /
                                 child->CellWidth[dim][0]) -
                      1;
      Offset[dim] = StartIndex[dim] - int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      StartIndex[dim] = int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (int(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;
      ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
      ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
      ParentStartIndex[dim] -= 1;
      ParentTempDim[dim] += 2;
      if (ParentStartIndex[dim] < 0 ||
          ParentStartIndex[dim] + ParentTempDim[dim] > parent->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}\nGridDimension[{}] = {}",
            dim, ParentStartIndex[dim], ParentTempDim[dim], dim, parent->GridDimension[dim])
      }
      GridSize *= child->GridDimension[dim];
    }

    parent->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    if (child->BaryonSlab_ == NULL) {
      child->AllocateBaryonSlab(nbf, GridSize, false);
    }
    child->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);

    IfvSubDesc sd{};
    sd.d_child = child->GetDeviceBaryonSlab();
    sd.d_parent = parent->GetDeviceBaryonSlab();
    sd.child_stride = static_cast<std::size_t>(child->GetBaryonFieldStride());
    sd.parent_stride = static_cast<std::size_t>(parent->GetBaryonFieldStride());
    if (sd.d_child == nullptr || sd.d_parent == nullptr) {
      if (child->InterpolateFieldValues(parent, OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
      continue;
    }

    sd.gd0 = child->GridDimension[0];
    sd.gd1 = child->GridDimension[1];
    sd.gd2 = child->GridDimension[2];
    sd.gplane = sd.gd0 * sd.gd1;
    sd.gsize = sd.gplane * sd.gd2;
    sd.pd0 = parent->GridDimension[0];
    sd.pd1 = parent->GridDimension[1];
    sd.ps0 = ParentStartIndex[0];
    sd.ps1 = ParentStartIndex[1];
    sd.ps2 = ParentStartIndex[2];
    sd.cdim0 = ParentTempDim[0] - 2;
    sd.cdim1 = ParentTempDim[1] - 2;
    sd.cdim2 = ParentTempDim[2] - 2;
    sd.cplane = sd.cdim0 * sd.cdim1;
    sd.ncoarse = sd.cplane * sd.cdim2;
    sd.r0 = Refinement[0];
    sd.r1 = Refinement[1];
    sd.r2 = Refinement[2];
    sd.off0 = Offset[0];
    sd.off1 = Offset[1];
    sd.off2 = Offset[2];
    sd.nbf = nbf;
    sd.meta_off = static_cast<int>(h_metas.size());
    sd.dens_f = densfield;
    sd.conservative_interp = (ConservativeInterpolation && densfield >= 0) ? 1 : 0;
    sd.dual_energy = DualEnergyFormalism ? 1 : 0;
    sd.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;

    if (sd.dual_energy) {
      int d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0, b1_n = 0, b2_n = 0, b3_n = 0;
      if (child->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n, b3_n) ==
          FAIL) {
        ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
      }
      sd.dens_f = d_n;
      sd.ge_f = ge_n;
      sd.te_f = te_n;
      sd.v1_f = v1_n;
      sd.v2_f = v2_n;
      sd.v3_f = v3_n;
      sd.b1_f = b1_n;
      sd.b2_f = b2_n;
      sd.b3_f = b3_n;
    }

    for (int f = 0; f < nbf; ++f) {
      const field_type ft = static_cast<field_type>(child->FieldType[f]);
      IfvFieldMeta fm{};
      fm.is_conservative = (sd.conservative_interp && MakeFieldConservative(ft)) ? 1 : 0;
      fm.posflag = static_cast<std::uint8_t>(SecondOrderBFlag[f]);
      if (ft == DebugField) {
        fm.method = kIfvDebugZero;
      } else if (FieldTypeNoInterpolate(ft) == TRUE) {
        fm.method = kIfvNGP;
      } else {
        interpolation_type lm = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro) {
          lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
        }
        if (lm == SecondOrderA || (lm == SecondOrderB && SecondOrderBFlag[f] == 2)) {
          fm.method = kIfvSecondOrderA;
        } else if (lm == SecondOrderC) {
          fm.method = kIfvCIC;
        } else {
          fm.method = kIfvNGP;
        }
      }
      h_metas.push_back(fm);
    }

    const int sub_idx = static_cast<int>(h_subs.size());
    h_subs.push_back(sd);
    batch_children.push_back(child);

    enzo::batch::append_batch_tiles(h_tiles1, static_cast<std::int32_t>(sub_idx),
                                    static_cast<std::int32_t>(nbf * sd.ncoarse));
    if (sd.conservative_interp || sd.dual_energy) {
      enzo::batch::append_batch_tiles(h_tiles2, static_cast<std::int32_t>(sub_idx),
                                      static_cast<std::int32_t>(sd.gsize));
    }
  }

  if (h_subs.empty()) {
    return SUCCESS;
  }

  enzo::staging::StagingPack pack;
  const auto s_subs = pack.reserve<IfvSubDesc>(h_subs);
  const auto s_metas = pack.reserve<IfvFieldMeta>(h_metas);
  const auto s_t1 =
      pack.reserve<enzo::batch::BatchTile>(h_tiles1.empty() ? std::size_t(1) : h_tiles1.size());
  const auto s_t2 =
      pack.reserve<enzo::batch::BatchTile>(h_tiles2.empty() ? std::size_t(1) : h_tiles2.size());
  const auto s_err = pack.reserve<std::int32_t>(1);
  pack.allocate();
  pack.copy_in(s_subs, h_subs);
  pack.copy_in(s_metas, h_metas);
  if (!h_tiles1.empty()) {
    pack.copy_in(s_t1, h_tiles1);
  } else {
    pack.zero_in(s_t1);
  }
  if (!h_tiles2.empty()) {
    pack.copy_in(s_t2, h_tiles2);
  } else {
    pack.zero_in(s_t2);
  }
  pack.zero_in(s_err);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_subs = pack.device_ptr(s_subs);
  const auto *d_metas = pack.device_ptr(s_metas);
  const auto *d_t1 = pack.device_ptr(s_t1);
  const auto *d_t2 = pack.device_ptr(s_t2);
  auto *d_err = pack.device_ptr(s_err);

  /* Kernel 1: fused zero-temp prolongation directly from Parent d_baryon -> Child d_baryon. */
  if (!h_tiles1.empty()) {
    const Real tiny_val = static_cast<Real>(tiny_number);
    const Real eps_denom = static_cast<Real>(1.0e-35);
    enzo::batch::for_each_tiled_batch<256>(
        d_t1, h_tiles1.size(), [=](std::int32_t sub_idx, std::int32_t local_i32) {
          const IfvSubDesc sd = d_subs[sub_idx];
          const int local = static_cast<int>(local_i32);
          if (local >= sd.nbf * sd.ncoarse) {
            return;
          }

          const int f = local / sd.ncoarse;
          const IfvFieldMeta fm = d_metas[sd.meta_off + f];
          const int idx = local - f * sd.ncoarse;
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(idx, sd.cdim0, sd.cplane, i, j, k);

          const int ci_lo = i * sd.r0 - sd.off0;
          const int cj_lo = j * sd.r1 - sd.off1;
          const int ck_lo = k * sd.r2 - sd.off2;
          if (ci_lo + sd.r0 - 1 < 0 || ci_lo >= sd.gd0 || cj_lo + sd.r1 - 1 < 0 ||
              cj_lo >= sd.gd1 || ck_lo + sd.r2 - 1 < 0 || ck_lo >= sd.gd2) {
            return;
          }

          Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * sd.child_stride;
          const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
          const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);

          if (fm.method == kIfvDebugZero) {
            for (int k1 = 0; k1 < sd.r2; ++k1) {
              const int ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              for (int j1 = 0; j1 < sd.r1; ++j1) {
                const int cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (int i1 = 0; i1 < sd.r0; ++i1) {
                  const int ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
                }
              }
            }
            return;
          }

          const Real *pf = sd.d_parent + static_cast<std::size_t>(f) * sd.parent_stride;
          const Real *prho =
              (fm.is_conservative && sd.dens_f >= 0)
                  ? (sd.d_parent + static_cast<std::size_t>(sd.dens_f) * sd.parent_stride)
                  : nullptr;
          const std::size_t p0 = static_cast<std::size_t>(sd.pd0);
          const std::size_t pplane = p0 * static_cast<std::size_t>(sd.pd1);
          auto load_p = [=](int px, int py, int pz) -> Real {
            const std::size_t pidx = static_cast<std::size_t>(pz) * pplane +
                                     static_cast<std::size_t>(py) * p0 +
                                     static_cast<std::size_t>(px);
            const Real v = pf[pidx];
            return (prho != nullptr) ? (v * prho[pidx]) : v;
          };

          const int pi = sd.ps0 + 1 + i;
          const int pj = sd.ps1 + 1 + j;
          const int pk = sd.ps2 + 1 + k;

          if (fm.method == kIfvSecondOrderA) {
            Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
            enzo::prolong::compute_second_order_a_slopes_3d(load_p, pi, pj, pk, tiny_val, eps_denom,
                                                            d_err, fbar, fx, fy, fz);
            const Real inv_r0 = Real(1.0) / static_cast<Real>(sd.r0);
            const Real inv_r1 = Real(1.0) / static_cast<Real>(sd.r1);
            const Real inv_r2 = Real(1.0) / static_cast<Real>(sd.r2);

            for (int k1 = 0; k1 < sd.r2; ++k1) {
              const int ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const Real wz =
                  (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) *
                  inv_r2 * fz;
              for (int j1 = 0; j1 < sd.r1; ++j1) {
                const int cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const Real wy =
                    (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) *
                    inv_r1 * fy;
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (int i1 = 0; i1 < sd.r0; ++i1) {
                  const int ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  const Real wx =
                      (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r0)) *
                      inv_r0 * fx;
                  dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
                }
              }
            }
          } else if (fm.method == kIfvCIC) {
            const Real xshift = (fm.posflag == 1) ? Real(1.0) : Real(0.5);
            const Real yshift = (fm.posflag == 2) ? Real(1.0) : Real(0.5);
            const Real zshift = (fm.posflag == 3) ? Real(1.0) : Real(0.5);
            for (int k1 = 0; k1 < sd.r2; ++k1) {
              const int ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const int kf = k * sd.r2 + k1;
              const Real zpos =
                  (static_cast<Real>(sd.r2 + 1 + kf) - zshift) / static_cast<Real>(sd.r2) +
                  Real(1.0);
              const int kp1 = static_cast<int>(zpos - (Real(1.0) - zshift));
              const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
              const int kp = sd.ps2 + kp1 - 1;
              for (int j1 = 0; j1 < sd.r1; ++j1) {
                const int cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const int jf = j * sd.r1 + j1;
                const Real ypos =
                    (static_cast<Real>(sd.r1 + 1 + jf) - yshift) / static_cast<Real>(sd.r1) +
                    Real(1.0);
                const int jp1 = static_cast<int>(ypos - (Real(1.0) - yshift));
                const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
                const int jp = sd.ps1 + jp1 - 1;
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (int i1 = 0; i1 < sd.r0; ++i1) {
                  const int ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  const int if_ = i * sd.r0 + i1;
                  const Real xpos =
                      (static_cast<Real>(sd.r0 + 1 + if_) - xshift) / static_cast<Real>(sd.r0) +
                      Real(1.0);
                  const int ip1 = static_cast<int>(xpos - (Real(1.0) - xshift));
                  const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
                  const int ip = sd.ps0 + ip1 - 1;
                  dst_f[row + static_cast<std::size_t>(ci)] =
                      enzo::prolong::eval_trilinear_3d(load_p, ip, jp, kp, dx, dy, dz);
                }
              }
            }
          } else {
            /* kIfvNGP (FirstOrderA) */
            const Real pval = load_p(pi, pj, pk);
            for (int k1 = 0; k1 < sd.r2; ++k1) {
              const int ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              for (int j1 = 0; j1 < sd.r1; ++j1) {
                const int cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (int i1 = 0; i1 < sd.r0; ++i1) {
                  const int ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  dst_f[row + static_cast<std::size_t>(ci)] = pval;
                }
              }
            }
          }
        });
  }

  /* Kernel 2: conservative /= rho and DualEnergyFormalism RestoreEnergyConsistency(ENTIRE_REGION). */
  if (!h_tiles2.empty()) {
    enzo::batch::for_each_tiled_batch<256>(
        d_t2, h_tiles2.size(), [=](std::int32_t sub_idx, std::int32_t cidx_i32) {
          const IfvSubDesc sd = d_subs[sub_idx];
          const int cidx = static_cast<int>(cidx_i32);
          if (cidx >= sd.gsize) {
            return;
          }
          const std::size_t cs = sd.child_stride;
          const std::size_t cu = static_cast<std::size_t>(cidx);
          if (sd.conservative_interp && sd.dens_f >= 0) {
            const Real rho_c = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cs + cu];
            for (int f = 0; f < sd.nbf; ++f) {
              if (d_metas[sd.meta_off + f].is_conservative) {
                sd.d_child[static_cast<std::size_t>(f) * cs + cu] /= rho_c;
              }
            }
          }
          if (sd.dual_energy) {
            enzo::prolong::restore_def_total_energy_cell(
                sd.d_child, cs, cu, sd.dens_f, sd.ge_f, sd.te_f, sd.v1_f, sd.v2_f, sd.v3_f, sd.b1_f,
                sd.b2_f, sd.b3_f, sd.use_mhd != 0);
          }
        });
  }

  const std::int32_t h_err = pack.download_scalar(s_err, 0, enzo::target::FieldGroupIndex::kCount);

  if (h_err != 0) {
    ENZO_VFAIL("P{}: Device error ({}) interpolating field values for Grid ID {}.\n",
               MyProcessorNumber, h_err, batch_children[0]->ID)
  }

  for (grid *child : batch_children) {
#ifdef TRANSFER
    child->MarkRTFieldsDirty();
    child->MarkKdissH2IDirty();
#endif
    child->DebugCheck("InterpolateFieldValues (after)");
  }
  return SUCCESS;
}

/* InterpolateBoundaryFromParent function */

int grid::InterpolateFieldValues(grid *ParentGrid, LevelHierarchyEntry *OldFineLevel,
                                 TopGridData *MetaData) {
  /* set grid time to the parent grid time */

  Time = ParentGrid->Time;

  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && ParentGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  int ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  int Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  int ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  int ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  int ParentDim[MAX_DIMENSION];
  int ParentTempSize, WorkSize, TempSize, GridSize, One = 1, Zero = 0;
  int dim, field, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    int densfield;
    if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("No density field!");
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    int SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];
    if (InterpolationMethod == SecondOrderB)
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] == TotalEnergy || FieldType[field] == Pressure ||
            FieldType[field] == InternalEnergy)
          SecondOrderBFlag[field] = 2;  // enforce monotonicity
        else
          SecondOrderBFlag[field] = 2;  // enforce only positivity
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3)
          SecondOrderBFlag[field] = 2;  //  no positivity for velocity
      }
    if (HydroMethod == Zeus_Hydro) {
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3) {
          SecondOrderBFlag[field] = FieldType[field] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[field] = 0;
        }
      }
    }

    /* Compute the start and end indicies (in this grid units) of this grid
       within it's parent */
    /* StartIndex = cells from left edge of parent active region
	                      to left edge of grid total region
		  + boundary cells of parent grid (current grid units). */
    /*   EndIndex = cells from left  edge of parent active region
	                      to right edge of grid total region
		  + boundary cells of parent grid (current grid units). */
    /* Ee adjust StartIndex and EndIndex to start and end at a parental
       cell edge - this means interpolating a larger region than is
       necessary. */

    ParentTempSize = TempSize = WorkSize = GridSize = 1;
    for (dim = 0; dim < GridRank; dim++) {
      StartIndex[dim] =
          enzo::nint((CellLeftEdge[dim][0] - ParentGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
      EndIndex[dim] =
          enzo::nint((CellLeftEdge[dim][GridDimension[dim] - 1] +
                      CellWidth[dim][GridDimension[dim] - 1] - ParentGrid->CellLeftEdge[dim][0]) /
                     CellWidth[dim][0]) -
          1;

      /* Record the offset between the real StartIndex and the one adjusted
	 to conform with the parent. */

      Offset[dim] = StartIndex[dim] - int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];

      /* Adjust Start/end index to conform with parental cell edges. */

      StartIndex[dim] = int(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (int(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;

      /* Compute values for the ParentTemp fields. */

      ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
      ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
      ParentDim[dim] = ParentGrid->GridDimension[dim];

      /* Set the start and and end indicies to pass to interpolate. */

      ParentTempStartIndex[dim] = Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (ParentTempDim[dim] + 1) - 1;

      /* Add padding cells to each side of ParentTemp (2 for 5-point HP prolongation when
         in bounds, else 1 with safe clamping inside prolong_field_hp). */

      const bool use_hp_prolong =
          (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ);
      const int n_coarse_dim = ParentTempDim[dim];
      const int want_pad = use_hp_prolong ? 2 : 1;
      const int pad_d =
          (ParentStartIndex[dim] >= want_pad &&
           ParentStartIndex[dim] + n_coarse_dim + want_pad <= ParentGrid->GridDimension[dim])
              ? want_pad
              : 1;
      ParentTempStartIndex[dim] = pad_d * Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (n_coarse_dim + pad_d) - 1;
      ParentStartIndex[dim] -= pad_d;
      ParentTempDim[dim] += 2 * pad_d;
      if (ParentStartIndex[dim] < 0 ||
          ParentStartIndex[dim] + ParentTempDim[dim] > ParentGrid->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}\nGridDimension[{}] = {}",
            dim, ParentStartIndex[dim], ParentTempDim[dim], dim, ParentGrid->GridDimension[dim])
      }

      /* Compute the dimensions of the current grid temporary field. */

      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

      /* Compute size of current grid (in floats) for the temp fields. */

      ParentTempSize *= ParentTempDim[dim];
      TempSize *= TempDim[dim];
      WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
      GridSize *= GridDimension[dim];
    }

    /* Fill out the rest if dim < MAX_DIMENSION. */

    for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
      ParentTempDim[dim] = 1;
      ParentStartIndex[dim] = 0;
      ParentTempEndIndex[dim] = 0;
      ParentDim[dim] = 1;
      TempDim[dim] = 1;
      Offset[dim] = 0;
    }

    /* Copy data from other processor if needed (modify ParentDim and
       ParentStartIndex to reflect the fact that we are only coping part of
       the grid. */

    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NEW_ONLY,
                                          ParentStartIndex, ParentTempDim);
      for (dim = 0; dim < GridRank; dim++) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    }

    /* Return if this is not our concern. */

    if (ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    if (ParentGrid->ProcessorNumber == MyProcessorNumber) {
      ParentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    if (BaryonSlab_ == NULL) {
      this->AllocateBaryonSlab(NumberOfBaryonFields, GridSize, false);
    }
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);

    /* Reusable thread-local scratch space (avoiding per-call heap allocations). */

    thread_local std::vector<Real> ifv_temp_field;
    thread_local std::vector<Real> ifv_temp_dens;
    thread_local std::vector<Real> ifv_work;
    thread_local std::vector<Real> ifv_parent_temp;
    const std::size_t u_temp = static_cast<std::size_t>(TempSize);
    const std::size_t u_work = static_cast<std::size_t>(WorkSize);
    const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
    const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(NumberOfBaryonFields);
    if (ifv_temp_field.size() < u_temp)
      ifv_temp_field.resize(u_temp);
    if (ifv_temp_dens.size() < u_temp)
      ifv_temp_dens.resize(u_temp);
    if (ifv_work.size() < u_work)
      ifv_work.resize(u_work);
    if (ifv_parent_temp.size() < u_all_ptemp)
      ifv_parent_temp.resize(u_all_ptemp);
    TemporaryField = ifv_temp_field.data();
    TemporaryDensityField = ifv_temp_dens.data();
    Work = ifv_work.data();
    bool any_null_baryon = false;
    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (BaryonField[field] == NULL) {
        any_null_baryon = true;
        break;
      }
    }
    if (any_null_baryon) {
      this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, GridSize, NumberOfBaryonFields);
    }
    for (field = 0; field < NumberOfBaryonFields; field++) {
      ParentTemp[field] = ifv_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;
      if (BaryonField[field] == NULL) {
        ENZO_FAIL("malloc error (out of memory?)\n");
      }
    }

    const int inner_nt = enzo_omp::inner_threads();
    const bool parallel_fields = (inner_nt > 1 && NumberOfBaryonFields > 1 && TempSize >= 32768);
    thread_local std::vector<Real> ifv_par_temp;
    thread_local std::vector<Real> ifv_par_work;
    Real *ifv_par_temp_ptr = nullptr;
    Real *ifv_par_work_ptr = nullptr;
    if (parallel_fields) {
      const std::size_t u_all_temp = static_cast<std::size_t>(inner_nt) * u_temp;
      const std::size_t u_all_work = static_cast<std::size_t>(inner_nt) * u_work;
      if (ifv_par_temp.size() < u_all_temp)
        ifv_par_temp.resize(u_all_temp);
      if (ifv_par_work.size() < u_all_work)
        ifv_par_work.resize(u_all_work);
      ifv_par_temp_ptr = ifv_par_temp.data();
      ifv_par_work_ptr = ifv_par_work.data();
    }
    int failed_field = -1;
    interpolation_type DensInterpolationMethod = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro)
      DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
    {
      /* Step 1: Copy required section from parent fields to temp space. */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int f = 0; f < NumberOfBaryonFields; f++)
        FORTRAN_NAME(copy3d)(ParentGrid->BaryonField[f], ParentTemp[f], ParentDim, ParentDim + 1,
                             ParentDim + 2, ParentTempDim, ParentTempDim + 1, ParentTempDim + 2,
                             &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1,
                             ParentStartIndex + 2);

      /* Step 2: Multiply ParentTemp fields by density for conservative interpolation. */
      if (ConservativeInterpolation) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int f = 0; f < NumberOfBaryonFields; f++) {
          if (MakeFieldConservative(FieldType[f])) {
            FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One, &One,
                                 &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                                 &Zero);
          }
        }
      }

      /* Step 3: Interpolate density field first (needed by div3d for other fields). */
      const bool use_hp_dens = (DensInterpolationMethod == FourthOrderPPM5 ||
                                DensInterpolationMethod == FifthOrderWENOZ);
#ifdef _OPENMP
#pragma omp single
#endif
      {
        if (use_hp_dens) {
          int p_sub[3] = {0, 0, 0};
          for (int d = 0; d < GridRank; ++d) {
            p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
          }
          enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[densfield], ParentTempDim, p_sub,
                                         Refinement, TemporaryDensityField, TempDim,
                                         DensInterpolationMethod, /*apply_floor=*/true,
                                         DensityFloor);
        } else {
          FORTRAN_NAME(interpolate)(
              &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
              ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
              &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
        }
      }

      /* Step 4: Interpolate remaining fields, convert back from conserved, and copy to grid. */
      if (!interp_error) {
        Real *LocalTempField = TemporaryField;
        Real *LocalWork = Work;
        if (parallel_fields) {
#ifdef _OPENMP
          const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
          const std::size_t tid = 0;
#endif
          LocalTempField = ifv_par_temp_ptr + tid * u_temp;
          LocalWork = ifv_par_work_ptr + tid * u_work;
        }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int f = 0; f < NumberOfBaryonFields; f++) {
          interpolation_type LocalInterpMethod = InterpolationMethod;
          if (HydroMethod == Zeus_Hydro) {
            LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
          }
          if (FieldTypeNoInterpolate(FieldType[f]) == TRUE)
            LocalInterpMethod = FirstOrderA;

          int local_err = FALSE;
          if (FieldType[f] == DebugField) {
            std::fill_n(LocalTempField, u_temp, Real(0));
          } else if (FieldType[f] != Density) {
            if (LocalInterpMethod == FourthOrderPPM5 || LocalInterpMethod == FifthOrderWENOZ) {
              int p_sub[3] = {0, 0, 0};
              for (int d = 0; d < GridRank; ++d) {
                p_sub[d] = (ParentTempDim[d] - TempDim[d] / Refinement[d]) / 2;
              }
              const bool pos_floor =
                  (FieldType[f] == InternalEnergy || FieldType[f] == TotalEnergy);
              enzo::rk::hp::prolong_field_hp(GridRank, ParentTemp[f], ParentTempDim, p_sub,
                                             Refinement, LocalTempField, TempDim, LocalInterpMethod,
                                             pos_floor, Real(tiny_number));
            } else {
              FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim,
                                        ParentTempStartIndex, ParentTempEndIndex, Refinement,
                                        LocalTempField, TempDim, ZeroVector, LocalWork,
                                        &LocalInterpMethod, &SecondOrderBFlag[f], &local_err);
            }
            if (local_err) {
#ifdef _OPENMP
#pragma omp critical(ifv_interp_err)
#endif
              {
                if (failed_field < 0 || f < failed_field)
                  failed_field = f;
              }
              continue;
            }
          }

          if (ConservativeInterpolation)
            if (MakeFieldConservative(FieldType[f])) {
              FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                                  &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                                  &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);
            }

          Real *LocalFieldPtr = (FieldType[f] == Density) ? TemporaryDensityField : LocalTempField;

          FORTRAN_NAME(copy3d)(LocalFieldPtr, BaryonField[f], TempDim, TempDim + 1, TempDim + 2,
                               GridDimension, GridDimension + 1, GridDimension + 2, &Zero, &Zero,
                               &Zero, Offset, Offset + 1, Offset + 2);
        }
      }
    }

    if (interp_error) {
      enzo::print(
          "P{}: Error interpolating density.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, ParentGrid->ID, ParentGrid->GridLeftEdge[0],
          ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0],
          ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2], this->ID,
          this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("interpolation error");
    }

    if (failed_field >= 0) {
      enzo::print(
          "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, failed_field, DataLabel[failed_field], ParentGrid->ID,
          ParentGrid->GridLeftEdge[0], ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2],
          ParentGrid->GridRightEdge[0], ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2],
          this->ID, this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("interpolation error");
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      int MHDParentTempDims[3][3], MHDChildTempDims[3][3];

      Real *MHDChildTemp[3] = {NULL, NULL, NULL};
      Real dummy_val = 1.0;

      int MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1}, One[3] = {1, 1, 1};
      int i;
      int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;

      ParentDx = (ParentGrid->CellWidth[0] != NULL)
                     ? ParentGrid->CellWidth[0][0]
                     : ((GridRank > 0 && CellWidth[0] != NULL) ? CellWidth[0][0] * Refinement[0]
                                                               : FLOAT(1.0));
      ParentDy = (ParentGrid->CellWidth[1] != NULL)
                     ? ParentGrid->CellWidth[1][0]
                     : ((GridRank > 1 && CellWidth[1] != NULL) ? CellWidth[1][0] * Refinement[1]
                                                               : FLOAT(1.0));
      ParentDz = (ParentGrid->CellWidth[2] != NULL)
                     ? ParentGrid->CellWidth[2][0]
                     : ((GridRank > 2 && CellWidth[2] != NULL) ? CellWidth[2][0] * Refinement[2]
                                                               : FLOAT(1.0));

      if (enzo::target::gpu_active()) {
        if (ParentGrid->ProcessorNumber == MyProcessorNumber) {
          ParentGrid->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
      }

      if (MagneticField[0] == NULL || MagneticField[1] == NULL || MagneticField[2] == NULL) {
        this->EnsureMHDSlabAdopted();
        if (MHDFieldSlab_ == NULL) {
          this->AllocateMHDSlab(false);
        }
      }

      for (field = 0; field < 3; field++) {
        //save these values for use in the prolongation,
        //called from Grid_CopyZonesFromGrid
        MHDParentTempPermanent[field] = ParentTempDim[field];
        MHDRefinementFactors[field] = Refinement[field];

        for (dim = 0; dim < 3; dim++) {
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];
          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }
        //	fprintf(stderr, "Parent Temp Size %" ISYM " \n ", MHDParentTempSize[field] );

        if (MHDParentTemp[field] != NULL)
          delete[] MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        if (MagneticField[field] == NULL) {
          this->EnsureMHDSlabAdopted();
          if (MHDFieldSlab_ == NULL) {
            this->AllocateMHDSlab(true);
          }
        }

        for (i = 0; i < MagneticSize[field]; i++)
          MagneticField[field][i] = 1.0;
        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = 1.0;
        for (i = 0; i < MHDChildTempSize[field]; i++)
          MHDChildTemp[field][i] = 1.0;

        FORTRAN_NAME(copy3d)(
            ParentGrid->MagneticField[field], MHDParentTemp[field], ParentGrid->MagneticDims[field],
            ParentGrid->MagneticDims[field] + 1, ParentGrid->MagneticDims[field] + 2,
            MHDParentTempDims[field], MHDParentTempDims[field] + 1, MHDParentTempDims[field] + 2,
            &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1, ParentStartIndex + 2);
      }  //field loop

      //Dimensions passed in refer to cell centered quantities.  This is done to
      //minimize variables called.

      //Allocates space for DxyBz, etc, derivatives.  The derivatives are currently not
      //used in this stage, but space should be allocated anyway.  They will be used in
      //the prolongation stuff later.

      MHD_ProlongAllocate(TempDim);
      MHD_DCheck(TempDim, "one");

      //mhd_interpolate used to take derivatives and do the rest of the interpolation
      //at the same time, right here.  I then realized that I needed all derivatives from all
      //old fine grids before the new fine grid is actually filled.
      //So now the code is called twice, with the flag "step" to split this one routine into two.

      //Allocate derivatives on the parent grid.
      int Step = 1;
      int mhd_interpolate_face = 0;
      FORTRAN_NAME(mhd_interpolate)(MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2],
                                    ParentTempDim, Refinement, MHDChildTemp[0], MHDChildTemp[1],
                                    MHDChildTemp[2], TempDim, ZeroVector, TempDim, &dummy_val,
                                    &dummy_val, &dummy_val, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy,
                                    DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &ParentDx,
                                    &ParentDy, &ParentDz, &mhd_interpolate_face, &Step, &Step);

      if (MHD_DCheck(TempDim, "1") == FAIL)
        ENZO_FAIL("Error:  fail at mhd_interpolate, MHD_DCheck");

      //calculate derivatives for the other, old fine grids.
      //This is equivalent to the Prolongation
      //described in Balsara, but here we simply calculate all
      //fine grid derivatives and do a single
      //interpolation.  This avoids any by-hand mucking about with grid
      //ownership of face centered
      //variables, one of the primary concerns of the MHD
      //implementor.

      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      if (MHD_CID(OldFineLevel, MetaData, Offset, TempDim, Refinement) == FAIL)
        ENZO_FAIL("Error: MHD_CID failed.");
      if (MHD_DCheck(TempDim, "2") == FAIL)
        ENZO_FAIL("Error: fail at second MHD_DCheck, after MHD_CID");

      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      //Now do the actual interpolation with all derivatives found from all old fine grids and
      //the parent grid.

      Step = 2;
      for (field = 0; field < 3; field++)
        for (i = 0; i < MHDParentTempSize[field]; i++) {
          if (MHDParentTemp[field][i] != MHDParentTemp[field][i]) {
            enzo::print(stderr, "MHDParentTemp nan \n");
          }
        }

      for (field = 0; field < 3; field++)
        for (i = 0; i < MHDChildTempSize[field]; i++)
          if (MHDChildTemp[field][i] != MHDChildTemp[field][i])
            enzo::print(stderr, "Error: nan. in MHDCHildTemp\n");

      mhd_interpolate_face = 0;
      FORTRAN_NAME(mhd_interpolate)(MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2],
                                    ParentTempDim, Refinement, MHDChildTemp[0], MHDChildTemp[1],
                                    MHDChildTemp[2], TempDim, ZeroVector, TempDim, &dummy_val,
                                    &dummy_val, &dummy_val, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy,
                                    DxzBy, DxBz, DyBz, DxyBz, DBxFlag, DByFlag, DBzFlag, &ParentDx,
                                    &ParentDy, &ParentDz, &mhd_interpolate_face, &Step, &Step);

      for (field = 0; field < 3; field++) {
        for (i = 0; i < MHDChildTempSize[field]; i++)
          if (MHDChildTemp[field][i] != MHDChildTemp[field][i])
            enzo::print(stderr, "Nan in MHDChildTemp\n");
      }  //field

      if (MHD_DCheck(TempDim, "I can't believe this thing doesnt work") == FAIL)
        ENZO_FAIL("Failure in MHD_DCheck");

      //free memory allocated for Interpolation Derivatives.
      MHD_ProlongFree();

      for (field = 0; field < 3; field++) {
        FORTRAN_NAME(copy3d)(MHDChildTemp[field], this->MagneticField[field],
                             MHDChildTempDims[field], MHDChildTempDims[field] + 1,
                             MHDChildTempDims[field] + 2, MagneticDims[field],
                             MagneticDims[field] + 1, MagneticDims[field] + 2, &Zero, &Zero, &Zero,
                             Offset, Offset + 1, Offset + 2);

        delete[] MHDParentTemp[field];
        MHDParentTemp[field] = NULL;
        delete[] MHDChildTemp[field];

      }  //field
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
          FAIL)
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");

      if (this->CenterMagneticField() == FAIL)
        ENZO_FAIL("error with CenterMagneticField");

    }  // UseMHDCT

    /* Temporary scratch buffers are thread_local and reused across calls. */

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields.
       This is necessary because the interpolation introduces small
       descrepancies between the two fields which are normally kept in sync. */

    if (DualEnergyFormalism)
      if (this->RestoreEnergyConsistency(ENTIRE_REGION) == FAIL) {
        ENZO_FAIL("Error in grid->RestoreEnergyConsistency.");
      }
    //      if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {

  }  // end: if (NumberOfBaryonFields > 0)

#ifdef TRANSFER
  this->MarkRTFieldsDirty();
  this->MarkKdissH2IDirty();
#endif

  this->DebugCheck("InterpolateFieldValues (after)");

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber)

    ParentGrid->DeleteAllFields();

  return SUCCESS;
}
