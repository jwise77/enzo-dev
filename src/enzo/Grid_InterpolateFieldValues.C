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
#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);
extern "C" void FORTRAN_NAME(interpolate)(Eint *rank, Real *pfield, Eint pdim[], Eint pis[],
                                          Eint pie[], Eint r[], Real *field, Eint dim[], Eint is[],
                                          Real *work, interpolation_type *imethod, Eint *posflag,
                                          Eint *ierror);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, Eint parentdim[], Eint refine[], Real *childx,
    Real *childy, Real *childz, Eint childdim[], Eint childstart[], Eint refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, Eint otherdim[], Eint otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    Eint *DBxFlag, Eint *DByFlag, Eint *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey,
    FLOAT *cellsizez, Eint *face, Eint *step, Eint *counter);

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dstart3);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                    Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                    Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                    Eint *dstart3, Eint *rstart1, Eint *rstart2, Eint *rstart3,
                                    Eint *rend1, Eint *rend2, Eint *rend3);
extern "C" void FORTRAN_NAME(combine3d)(Real *source1, Real *weight1, Real *source2, Real *weight2,
                                        Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                        Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                        Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                        Eint *dstart3, Eint *ivel_flag, Eint *irefine);

Eint MakeFieldConservative(field_type field);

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
  Eint gd0 = 1, gd1 = 1, gd2 = 1;
  Eint gplane = 1, gsize = 1;
  Eint pd0 = 1, pd1 = 1;
  Eint ps0 = 0, ps1 = 0, ps2 = 0;
  Eint cdim0 = 1, cdim1 = 1, cdim2 = 1;
  Eint cplane = 1, ncoarse = 1;
  Eint r0 = 1, r1 = 1, r2 = 1;
  Eint off0 = 0, off1 = 0, off2 = 0;
  Eint nbf = 0;
  Eint meta_off = 0;
  Eint dens_f = -1;
  Eint conservative_interp = 0;
  Eint dual_energy = 0;
  Eint use_mhd_rk = 0;
  Eint ge_f = -1, te_f = -1;
  Eint v1_f = -1, v2_f = -1, v3_f = -1;
  Eint b1_f = -1, b2_f = -1, b3_f = -1;
};

struct IfvBatchTile {
  Eint sub_idx;
  Eint start_idx;
};

inline std::size_t ifv_align128(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

bool ifv_subgrid_gpu_eligible(Eint rank, Eint nbf, Eint child_proc, Eint parent_proc,
                              Eint child_accel, Eint parent_accel, const Eint field_types[],
                              const Eint SecondOrderBFlag[]) {
  if (!enzo::target::gpu_active() || UseMHDCT || RandomForcing) {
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
  for (Eint f = 0; f < nbf; ++f) {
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

Eint grid::InterpolateFieldValuesBatch(HierarchyEntry *Subgrids[], const Eint *local_indices,
                                       Eint count, LevelHierarchyEntry *OldFineLevel,
                                       TopGridData *MetaData) {
  if (count <= 0 || Subgrids == NULL || local_indices == NULL) {
    return SUCCESS;
  }
  if (!enzo::target::gpu_active() || UseMHDCT || RandomForcing) {
    for (Eint idx = 0; idx < count; ++idx) {
      const Eint sg = local_indices[idx];
      if (Subgrids[sg]->GridData->InterpolateFieldValues(Subgrids[sg]->ParentGrid->GridData,
                                                         OldFineLevel, MetaData) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  constexpr Eint kTile = 256;
  std::vector<IfvSubDesc> h_subs;
  std::vector<IfvFieldMeta> h_metas;
  std::vector<IfvBatchTile> h_tiles1;
  std::vector<IfvBatchTile> h_tiles2;
  std::vector<grid *> batch_children;
  h_subs.reserve(static_cast<std::size_t>(count));
  batch_children.reserve(static_cast<std::size_t>(count));

  for (Eint idx = 0; idx < count; ++idx) {
    const Eint sg = local_indices[idx];
    grid *child = Subgrids[sg]->GridData;
    grid *parent = Subgrids[sg]->ParentGrid->GridData;

    Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    if (InterpolationMethod == SecondOrderB) {
      for (Eint f = 0; f < child->NumberOfBaryonFields; ++f) {
        SecondOrderBFlag[f] = 2;
      }
    }
    if (HydroMethod == Zeus_Hydro) {
      for (Eint f = 0; f < child->NumberOfBaryonFields; ++f) {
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
    const Eint nbf = child->NumberOfBaryonFields;
    const Eint densfield = FindField(Density, child->FieldType, nbf);
    if (densfield < 0) {
      ENZO_FAIL("No density field!");
    }

    Eint Refinement[MAX_DIMENSION] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, Refinement);

    Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION], Offset[MAX_DIMENSION];
    Eint ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION];
    Eint GridSize = 1;
    for (Eint dim = 0; dim < child->GridRank; ++dim) {
      StartIndex[dim] = enzo::nint((child->CellLeftEdge[dim][0] - parent->CellLeftEdge[dim][0]) /
                                   child->CellWidth[dim][0]);
      EndIndex[dim] = enzo::nint((child->CellLeftEdge[dim][child->GridDimension[dim] - 1] +
                                  child->CellWidth[dim][child->GridDimension[dim] - 1] -
                                  parent->CellLeftEdge[dim][0]) /
                                 child->CellWidth[dim][0]) -
                      1;
      Offset[dim] =
          StartIndex[dim] - Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      StartIndex[dim] = Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (Eint(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;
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
    sd.meta_off = static_cast<Eint>(h_metas.size());
    sd.dens_f = densfield;
    sd.conservative_interp = (ConservativeInterpolation && densfield >= 0) ? 1 : 0;
    sd.dual_energy = DualEnergyFormalism ? 1 : 0;
    sd.use_mhd_rk = (HydroMethod == MHD_RK) ? 1 : 0;

    if (sd.dual_energy) {
      Eint d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0, b1_n = 0, b2_n = 0, b3_n = 0;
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

    for (Eint f = 0; f < nbf; ++f) {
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

    const Eint sub_idx = static_cast<Eint>(h_subs.size());
    h_subs.push_back(sd);
    batch_children.push_back(child);

    const Eint total_k1 = nbf * sd.ncoarse;
    for (Eint s0 = 0; s0 < total_k1; s0 += kTile) {
      h_tiles1.push_back({sub_idx, s0});
    }
    if (sd.conservative_interp || sd.dual_energy) {
      for (Eint s0 = 0; s0 < sd.gsize; s0 += kTile) {
        h_tiles2.push_back({sub_idx, s0});
      }
    }
  }

  if (h_subs.empty()) {
    return SUCCESS;
  }

  const std::size_t b_subs = h_subs.size() * sizeof(IfvSubDesc);
  const std::size_t b_metas = h_metas.size() * sizeof(IfvFieldMeta);
  const std::size_t b_t1 =
      h_tiles1.empty() ? sizeof(IfvBatchTile) : (h_tiles1.size() * sizeof(IfvBatchTile));
  const std::size_t b_t2 =
      h_tiles2.empty() ? sizeof(IfvBatchTile) : (h_tiles2.size() * sizeof(IfvBatchTile));
  const std::size_t b_err = sizeof(std::int32_t);

  const std::size_t o_subs = 0;
  const std::size_t o_metas = ifv_align128(b_subs);
  const std::size_t o_t1 = ifv_align128(o_metas + b_metas);
  const std::size_t o_t2 = ifv_align128(o_t1 + b_t1);
  const std::size_t o_err = ifv_align128(o_t2 + b_t2);
  const std::size_t total_bytes = ifv_align128(o_err + b_err);

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  std::memcpy(h_pack.data() + o_subs, h_subs.data(), b_subs);
  std::memcpy(h_pack.data() + o_metas, h_metas.data(), b_metas);
  if (!h_tiles1.empty())
    std::memcpy(h_pack.data() + o_t1, h_tiles1.data(), b_t1);
  if (!h_tiles2.empty())
    std::memcpy(h_pack.data() + o_t2, h_tiles2.data(), b_t2);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_pack = h_pack.data();
  } else {
    d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
    enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const auto *d_subs = reinterpret_cast<const IfvSubDesc *>(d_pack + o_subs);
  const auto *d_metas = reinterpret_cast<const IfvFieldMeta *>(d_pack + o_metas);
  const auto *d_t1 = reinterpret_cast<const IfvBatchTile *>(d_pack + o_t1);
  const auto *d_t2 = reinterpret_cast<const IfvBatchTile *>(d_pack + o_t2);
  auto *d_err = reinterpret_cast<std::int32_t *>(d_pack + o_err);

  /* Kernel 1: fused zero-temp prolongation directly from Parent d_baryon -> Child d_baryon. */
  if (!h_tiles1.empty()) {
    const std::size_t nthr = h_tiles1.size() * static_cast<std::size_t>(kTile);
    const Real tiny_val = static_cast<Real>(tiny_number);
    const Real eps_denom = static_cast<Real>(1.0e-35);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_subs, d_metas, d_t1, d_err)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const IfvBatchTile tile = d_t1[bid];
      const IfvSubDesc sd = d_subs[tile.sub_idx];
      const Eint local = tile.start_idx + tid;
      if (local >= sd.nbf * sd.ncoarse) {
        continue;
      }

      const Eint f = local / sd.ncoarse;
      const IfvFieldMeta fm = d_metas[sd.meta_off + f];
      const Eint idx = local - f * sd.ncoarse;
      const Eint k = idx / sd.cplane;
      const Eint rem = idx - k * sd.cplane;
      const Eint j = rem / sd.cdim0;
      const Eint i = rem - j * sd.cdim0;

      const Eint ci_lo = i * sd.r0 - sd.off0;
      const Eint cj_lo = j * sd.r1 - sd.off1;
      const Eint ck_lo = k * sd.r2 - sd.off2;
      if (ci_lo + sd.r0 - 1 < 0 || ci_lo >= sd.gd0 || cj_lo + sd.r1 - 1 < 0 || cj_lo >= sd.gd1 ||
          ck_lo + sd.r2 - 1 < 0 || ck_lo >= sd.gd2) {
        continue;
      }

      Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * sd.child_stride;
      const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
      const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);

      if (fm.method == kIfvDebugZero) {
        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
            }
          }
        }
        continue;
      }

      const Real *pf = sd.d_parent + static_cast<std::size_t>(f) * sd.parent_stride;
      const Real *prho = (fm.is_conservative && sd.dens_f >= 0)
                             ? (sd.d_parent + static_cast<std::size_t>(sd.dens_f) * sd.parent_stride)
                             : nullptr;
      const std::size_t p0 = static_cast<std::size_t>(sd.pd0);
      const std::size_t pplane = p0 * static_cast<std::size_t>(sd.pd1);
      auto load_p = [=](Eint px, Eint py, Eint pz) -> Real {
        const std::size_t pidx = static_cast<std::size_t>(pz) * pplane +
                                 static_cast<std::size_t>(py) * p0 +
                                 static_cast<std::size_t>(px);
        const Real v = pf[pidx];
        return (prho != nullptr) ? (v * prho[pidx]) : v;
      };

      const Eint pi = sd.ps0 + 1 + i;
      const Eint pj = sd.ps1 + 1 + j;
      const Eint pk = sd.ps2 + 1 + k;

      if (fm.method == kIfvSecondOrderA) {
        /* Load 3x3x3 parent neighborhood once (coalesced in L1) and compute exact 8 corners. */
        const Real p000 = load_p(pi - 1, pj - 1, pk - 1);
        const Real p100 = load_p(pi, pj - 1, pk - 1);
        const Real p200 = load_p(pi + 1, pj - 1, pk - 1);
        const Real p010 = load_p(pi - 1, pj, pk - 1);
        const Real p110 = load_p(pi, pj, pk - 1);
        const Real p210 = load_p(pi + 1, pj, pk - 1);
        const Real p020 = load_p(pi - 1, pj + 1, pk - 1);
        const Real p120 = load_p(pi, pj + 1, pk - 1);
        const Real p220 = load_p(pi + 1, pj + 1, pk - 1);

        const Real p001 = load_p(pi - 1, pj - 1, pk);
        const Real p101 = load_p(pi, pj - 1, pk);
        const Real p201 = load_p(pi + 1, pj - 1, pk);
        const Real p011 = load_p(pi - 1, pj, pk);
        const Real fbar = load_p(pi, pj, pk);
        const Real p211 = load_p(pi + 1, pj, pk);
        const Real p021 = load_p(pi - 1, pj + 1, pk);
        const Real p121 = load_p(pi, pj + 1, pk);
        const Real p221 = load_p(pi + 1, pj + 1, pk);

        const Real p002 = load_p(pi - 1, pj - 1, pk + 1);
        const Real p102 = load_p(pi, pj - 1, pk + 1);
        const Real p202 = load_p(pi + 1, pj - 1, pk + 1);
        const Real p012 = load_p(pi - 1, pj, pk + 1);
        const Real p112 = load_p(pi, pj, pk + 1);
        const Real p212 = load_p(pi + 1, pj, pk + 1);
        const Real p022 = load_p(pi - 1, pj + 1, pk + 1);
        const Real p122 = load_p(pi, pj + 1, pk + 1);
        const Real p222 = load_p(pi + 1, pj + 1, pk + 1);

        if (fbar != fbar) {
          enzo::exec::latch_device_error(d_err, 1);
        }

        const Real w000 = Real(0.125) * (p000 + p001 + p010 + p011 + p100 + p101 + p110 + fbar);
        const Real w100 = Real(0.125) * (p100 + p101 + p110 + fbar + p200 + p201 + p210 + p211);
        const Real w010 = Real(0.125) * (p010 + p011 + p020 + p021 + p110 + fbar + p120 + p121);
        const Real w110 = Real(0.125) * (p110 + fbar + p120 + p121 + p210 + p211 + p220 + p221);
        const Real w001 = Real(0.125) * (p001 + p002 + p011 + p012 + p101 + p102 + fbar + p112);
        const Real w101 = Real(0.125) * (p101 + p102 + fbar + p112 + p201 + p202 + p211 + p212);
        const Real w011 = Real(0.125) * (p011 + p012 + p021 + p022 + fbar + p112 + p121 + p122);
        const Real w111 = Real(0.125) * (fbar + p112 + p121 + p122 + p211 + p212 + p221 + p222);

        Real delf0 = enzo::min(enzo::abs(fbar - w000), enzo::abs(fbar - w111)) *
                     ((fbar - w000 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
        if ((w111 - fbar) * (fbar - w000) <= Real(0.0))
          delf0 = Real(0.0);

        Real delf1 = enzo::min(enzo::abs(fbar - w100), enzo::abs(fbar - w011)) *
                     ((fbar - w100 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
        if ((w011 - fbar) * (fbar - w100) <= Real(0.0))
          delf1 = Real(0.0);

        Real delf2 = enzo::min(enzo::abs(fbar - w010), enzo::abs(fbar - w101)) *
                     ((fbar - w010 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
        if ((w101 - fbar) * (fbar - w010) <= Real(0.0))
          delf2 = Real(0.0);

        Real delf3 = enzo::min(enzo::abs(fbar - w001), enzo::abs(fbar - w110)) *
                     ((fbar - w001 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
        if ((w110 - fbar) * (fbar - w001) <= Real(0.0))
          delf3 = Real(0.0);

        Real sprime = Real(1.0);
        if (delf0 == Real(0.0)) {
          const Real dsum = delf1 + delf2 + delf3;
          delf0 = Real(1.0e-5) * ((dsum >= Real(0.0)) ? tiny_val : -tiny_val);
          sprime = Real(1.0);
        } else {
          const Real sr = (delf1 + delf2 + delf3) / delf0;
          sprime = enzo::min(enzo::max(sr, Real(0.0)), Real(1.0));
        }

        Real chi1 = (delf1 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
        Real chi2 = (delf2 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
        Real chi3 = (delf3 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);

        chi1 = (Real(1.0) - sprime) * chi1 + sprime * (Real(1.0) - chi1);
        chi2 = (Real(1.0) - sprime) * chi2 + sprime * (Real(1.0) - chi2);
        chi3 = (Real(1.0) - sprime) * chi3 + sprime * (Real(1.0) - chi3);

        if (sprime != Real(0.0) && sprime != Real(1.0)) {
          chi1 = Real(0.0);
          chi2 = Real(0.0);
          chi3 = Real(0.0);
        }

        Real frac = -((-delf0 * sprime) + (Real(1.0) - chi1) * delf1 + (Real(1.0) - chi2) * delf2 +
                      (Real(1.0) - chi3) * delf3) /
                    (chi1 * delf1 + chi2 * delf2 + chi3 * delf3 + eps_denom);
        frac = enzo::min(frac, Real(1.0));
        if (chi1 + chi2 + chi3 == Real(0.0))
          frac = Real(0.0);
        frac = enzo::max(frac, Real(0.0));

        const Real delf1new = frac * chi1 * delf1 + (Real(1.0) - chi1) * delf1;
        const Real delf2new = frac * chi2 * delf2 + (Real(1.0) - chi2) * delf2;
        const Real delf3new = frac * chi3 * delf3 + (Real(1.0) - chi3) * delf3;
        const Real sum_d = delf1new + delf2new + delf3new;
        if (sum_d != sum_d) {
          enzo::exec::latch_device_error(d_err, 2);
        }

        const Real fx = delf2new + delf3new;
        const Real fy = delf1new + delf3new;
        const Real fz = delf1new + delf2new;
        const Real inv_r0 = Real(1.0) / static_cast<Real>(sd.r0);
        const Real inv_r1 = Real(1.0) / static_cast<Real>(sd.r1);
        const Real inv_r2 = Real(1.0) / static_cast<Real>(sd.r2);

        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          const Real wz =
              (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) * inv_r2 *
              fz;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const Real wy =
                (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) *
                inv_r1 * fy;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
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
        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          const Eint kf = k * sd.r2 + k1;
          const Real zpos =
              (static_cast<Real>(sd.r2 + 1 + kf) - zshift) / static_cast<Real>(sd.r2) + Real(1.0);
          const Eint kp1 = static_cast<Eint>(zpos - (Real(1.0) - zshift));
          const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
          const Eint kp = sd.ps2 + kp1 - 1;
          const Real omz = Real(1.0) - dz;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const Eint jf = j * sd.r1 + j1;
            const Real ypos =
                (static_cast<Real>(sd.r1 + 1 + jf) - yshift) / static_cast<Real>(sd.r1) + Real(1.0);
            const Eint jp1 = static_cast<Eint>(ypos - (Real(1.0) - yshift));
            const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
            const Eint jp = sd.ps1 + jp1 - 1;
            const Real omy = Real(1.0) - dy;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              const Eint if_ = i * sd.r0 + i1;
              const Real xpos =
                  (static_cast<Real>(sd.r0 + 1 + if_) - xshift) / static_cast<Real>(sd.r0) +
                  Real(1.0);
              const Eint ip1 = static_cast<Eint>(xpos - (Real(1.0) - xshift));
              const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
              const Eint ip = sd.ps0 + ip1 - 1;
              const Real omx = Real(1.0) - dx;
              dst_f[row + static_cast<std::size_t>(ci)] =
                  dx * dy * dz * load_p(ip, jp, kp) + omx * dy * dz * load_p(ip + 1, jp, kp) +
                  dx * omy * dz * load_p(ip, jp + 1, kp) +
                  omx * omy * dz * load_p(ip + 1, jp + 1, kp) +
                  dx * dy * omz * load_p(ip, jp, kp + 1) +
                  omx * dy * omz * load_p(ip + 1, jp, kp + 1) +
                  dx * omy * omz * load_p(ip, jp + 1, kp + 1) +
                  omx * omy * omz * load_p(ip + 1, jp + 1, kp + 1);
            }
          }
        }
      } else {
        /* kIfvNGP (FirstOrderA) */
        const Real pval = load_p(pi, pj, pk);
        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              dst_f[row + static_cast<std::size_t>(ci)] = pval;
            }
          }
        }
      }
    }
  }

  /* Kernel 2: conservative /= rho and DualEnergyFormalism RestoreEnergyConsistency(ENTIRE_REGION). */
  if (!h_tiles2.empty()) {
    const std::size_t nthr = h_tiles2.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_subs, d_metas, d_t2)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const IfvBatchTile tile = d_t2[bid];
      const IfvSubDesc sd = d_subs[tile.sub_idx];
      const Eint cidx = tile.start_idx + tid;
      if (cidx >= sd.gsize) {
        continue;
      }
      const std::size_t cs = sd.child_stride;
      const std::size_t cu = static_cast<std::size_t>(cidx);
      if (sd.conservative_interp && sd.dens_f >= 0) {
        const Real rho_c = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cs + cu];
        for (Eint f = 0; f < sd.nbf; ++f) {
          if (d_metas[sd.meta_off + f].is_conservative) {
            sd.d_child[static_cast<std::size_t>(f) * cs + cu] /= rho_c;
          }
        }
      }
      if (sd.dual_energy) {
        const bool use_mhd_rk = (sd.use_mhd_rk != 0);
        const Real rho = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cs + cu];
        const Real ge = sd.d_child[static_cast<std::size_t>(sd.ge_f) * cs + cu];
        const Real vx = sd.d_child[static_cast<std::size_t>(sd.v1_f) * cs + cu];
        const Real vy = sd.d_child[static_cast<std::size_t>(sd.v2_f) * cs + cu];
        const Real vz = sd.d_child[static_cast<std::size_t>(sd.v3_f) * cs + cu];
        const Real bx =
            use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b1_f) * cs + cu] : Real(0.0);
        const Real by =
            use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b2_f) * cs + cu] : Real(0.0);
        const Real bz =
            use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b3_f) * cs + cu] : Real(0.0);
        sd.d_child[static_cast<std::size_t>(sd.te_f) * cs + cu] =
            enzo::eos::restore_total_energy(ge, rho, vx, vy, vz, bx, by, bz, 3, use_mhd_rk);
      }
    }
  }

  std::int32_t h_err = 0;
  if (enzo::target::unified_memory_compiled()) {
    h_err = *d_err;
  } else {
    enzo::device_pool::memcpy_d2h(&h_err, d_err, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    enzo::device_pool::free_device_slab(d_pack, total_bytes);
  }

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

Eint grid::InterpolateFieldValues(grid *ParentGrid, LevelHierarchyEntry *OldFineLevel,
                                  TopGridData *MetaData) {
  /* set grid time to the parent grid time */

  Time = ParentGrid->Time;

  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && ParentGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  Eint ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Eint ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  Eint ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  Eint ParentDim[MAX_DIMENSION];
  Eint ParentTempSize, WorkSize, TempSize, GridSize, One = 1, Zero = 0;
  Eint dim, field, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    Eint densfield;
    if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("No density field!");
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];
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

      Offset[dim] = StartIndex[dim] - Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];

      /* Adjust Start/end index to conform with parental cell edges. */

      StartIndex[dim] = Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
      EndIndex[dim] = (Eint(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;

      /* Compute values for the ParentTemp fields. */

      ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
      ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
      ParentDim[dim] = ParentGrid->GridDimension[dim];

      /* Set the start and and end indicies to pass to interpolate. */

      ParentTempStartIndex[dim] = Refinement[dim];
      ParentTempEndIndex[dim] = Refinement[dim] * (ParentTempDim[dim] + 1) - 1;

      /* Add an extra cell to each side of the ParentTemp field since the
         interpolator will require it (and error check). */

      ParentStartIndex[dim] -= 1;
      ParentTempDim[dim] += 2;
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
    for (field = 0; field < NumberOfBaryonFields; field++) {
      ParentTemp[field] = ifv_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;
      if (BaryonField[field] == NULL)
        BaryonField[field] = new Real[GridSize];
      if (BaryonField[field] == NULL) {
        ENZO_FAIL("malloc error (out of memory?)\n");
      }
    }

    const int inner_nt = enzo_omp::inner_threads();
    const bool parallel_fields = (inner_nt > 1 && NumberOfBaryonFields > 1 && TempSize >= 32768);
    Eint failed_field = -1;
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
      for (Eint f = 0; f < NumberOfBaryonFields; f++)
        FORTRAN_NAME(copy3d)(ParentGrid->BaryonField[f], ParentTemp[f], ParentDim, ParentDim + 1,
                             ParentDim + 2, ParentTempDim, ParentTempDim + 1, ParentTempDim + 2,
                             &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1,
                             ParentStartIndex + 2);

      /* Step 2: Multiply ParentTemp fields by density for conservative interpolation. */
      if (ConservativeInterpolation) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint f = 0; f < NumberOfBaryonFields; f++) {
          if (MakeFieldConservative(FieldType[f])) {
            FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One, &One,
                                 &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                                 &Zero);
          }
        }
      }

      /* Step 3: Interpolate density field first (needed by div3d for other fields). */
#ifdef _OPENMP
#pragma omp single
#endif
      {
        FORTRAN_NAME(interpolate)(
            &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
            ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
            &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
      }

      /* Step 4: Interpolate remaining fields, convert back from conserved, and copy to grid. */
      if (!interp_error) {
        thread_local std::vector<Real> loc_temp_vec;
        thread_local std::vector<Real> loc_work_vec;
        Real *LocalTempField = TemporaryField;
        Real *LocalWork = Work;
        if (parallel_fields) {
          if (loc_temp_vec.size() < u_temp)
            loc_temp_vec.resize(u_temp);
          if (loc_work_vec.size() < u_work)
            loc_work_vec.resize(u_work);
          LocalTempField = loc_temp_vec.data();
          LocalWork = loc_work_vec.data();
        }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (Eint f = 0; f < NumberOfBaryonFields; f++) {
          interpolation_type LocalInterpMethod = InterpolationMethod;
          if (HydroMethod == Zeus_Hydro) {
            LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
          }
          if (FieldTypeNoInterpolate(FieldType[f]) == TRUE)
            LocalInterpMethod = FirstOrderA;

          Eint local_err = FALSE;
          if (FieldType[f] == DebugField) {
            std::fill_n(LocalTempField, u_temp, Real(0));
          } else if (FieldType[f] != Density) {
            FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim, ParentTempStartIndex,
                                      ParentTempEndIndex, Refinement, LocalTempField, TempDim,
                                      ZeroVector, LocalWork, &LocalInterpMethod,
                                      &SecondOrderBFlag[f], &local_err);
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

    if (UseMHDCT) {
      Eint MHDParentTempDims[3][3], MHDChildTempDims[3][3];

      Real *MHDChildTemp[3], *dummy = new Real;

      Eint MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1}, One[3] = {1, 1, 1};
      Eint i;
      Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;

      *dummy = 1;
      for (field = 0; field < 3; field++) {
        //save these values for use in the prolongation,
        //called from Grid_CopyZonesFromGrid
        MHDParentTempPermanent[field] = ParentTempDim[field];
        MHDRefinementFactors[field] = Refinement[field];
        ParentDx = ParentGrid->CellWidth[0][0];
        ParentDy = ParentGrid->CellWidth[1][0];
        ParentDz = ParentGrid->CellWidth[2][0];

        for (dim = 0; dim < 3; dim++) {
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];
          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }
        //	fprintf(stderr, "Parent Temp Size %" ISYM " \n ", MHDParentTempSize[field] );

        if (MHDParentTemp[field] != NULL)
          delete MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        if (MagneticField[field] == NULL)
          MagneticField[field] = new Real[MagneticSize[field]];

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
      Eint Step = 1;
      Eint mhd_interpolate_face = 0;
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz, DxyBz, DBxFlag,
          DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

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
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz, DxyBz, DBxFlag,
          DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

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
