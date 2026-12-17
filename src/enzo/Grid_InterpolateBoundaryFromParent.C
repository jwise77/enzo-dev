/***********************************************************************
/
/  GRID CLASS (INTERPOLATE BOUNDARIES FROM PARENT GRID)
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

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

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
#include "communication.h"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, Eint parentdim[], Eint refine[], Real *childx,
    Real *childy, Real *childz, Eint childdim[], Eint childstart[], Eint refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, Eint otherdim[], Eint otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    Eint *DBxFlag, Eint *DByFlag, Eint *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey,
    FLOAT *cellsizez, Eint *face, Eint *step, Eint *counter);

extern "C" void FORTRAN_NAME(interpolate)(Eint *rank, Real *pfield, Eint pdim[], Eint pis[],
                                          Eint pie[], Eint r[], Real *field, Eint dim[], Eint is[],
                                          Real *work, interpolation_type *imethod, Eint *posflag,
                                          Eint *ierror);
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

/* InterpolateBoundaryFromParent function */
Eint MakeFieldConservative(field_type field);

namespace {

enum InterpMethodCode : std::uint8_t {
  kMethodSkip = 0,
  kMethodDebugZero = 1,
  kMethodSecondOrderA = 2,
  kMethodCIC = 3,
  kMethodNGP = 4,
};

struct InterpFieldMeta {
  std::uint8_t valid_ptr = 0;
  std::uint8_t is_conservative = 0;
  std::uint8_t method = 0;
  std::uint8_t posflag = 0;
};

struct InterpSubDesc {
  Real *d_child = nullptr;
  const Real *d_pnew = nullptr;
  const Real *d_pold = nullptr;
  Real *d_ptemp = nullptr;
  Real *d_work = nullptr;
  Eint child_stride = 0;
  Eint pnew_stride = 0;
  Eint pold_stride = 0;
  Eint gd0 = 1;
  Eint gd1 = 1;
  Eint gd2 = 1;
  Eint gplane = 1;
  Eint gs0 = 0;
  Eint gs1 = 0;
  Eint gs2 = 0;
  Eint ge0 = 0;
  Eint ge1 = 0;
  Eint ge2 = 0;
  Eint pd0 = 1;
  Eint pd1 = 1;
  Eint ps0 = 0;
  Eint ps1 = 0;
  Eint ps2 = 0;
  Eint ptd0 = 1;
  Eint ptd1 = 1;
  Eint ptd2 = 1;
  Eint ptplane = 1;
  Eint ptsz = 1;
  Eint cdim0 = 1;
  Eint cdim1 = 1;
  Eint cdim2 = 1;
  Eint cplane = 1;
  Eint ncoarse = 1;
  Eint w0 = 2;
  Eint w1 = 2;
  Eint w2 = 2;
  Eint wplane = 4;
  Eint ncorners = 8;
  Eint psc0 = 1;
  Eint psc1 = 1;
  Eint psc2 = 1;
  Eint pts_i0 = 1;
  Eint pts_i1 = 1;
  Eint pts_i2 = 1;
  Eint r0 = 1;
  Eint r1 = 1;
  Eint r2 = 1;
  Eint off0 = 0;
  Eint off1 = 0;
  Eint off2 = 0;
  Eint nbf = 0;
  Eint meta_off = 0;
  Eint dens_f = -1;
  Eint conservative_interp = 0;
  Eint dual_energy = 0;
  Eint use_mhd_rk = 0;
  Eint ge_f = -1;
  Eint te_f = -1;
  Eint v1_f = -1;
  Eint v2_f = -1;
  Eint v3_f = -1;
  Eint b1_f = -1;
  Eint b2_f = -1;
  Eint b3_f = -1;
  Eint n_shell = 0;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
};

struct InterpPrepInput {
  grid *child = nullptr;
  grid *parent = nullptr;
  Real *direct_recv_buf = nullptr;
  Eint ParentStartIndex[MAX_DIMENSION] = {0, 0, 0};
  Eint ParentTempStartIndex[MAX_DIMENSION] = {0, 0, 0};
  Eint ParentTempEndIndex[MAX_DIMENSION] = {0, 0, 0};
  Eint ParentTempDim[MAX_DIMENSION] = {1, 1, 1};
  Eint ParentDim[MAX_DIMENSION] = {1, 1, 1};
  Eint Refinement[MAX_DIMENSION] = {1, 1, 1};
  Eint Offset[MAX_DIMENSION] = {0, 0, 0};
  Eint ParentTempSize = 1;
  Eint WorkSize = 1;
  Eint densfield = -1;
  Eint nbf = 0;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
  Eint FieldTypes[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  std::uint8_t has_new[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  std::uint8_t has_old[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
};

bool check_subgrid_gpu_eligible(Eint grid_rank, Eint nbf, Eint child_accel_hack,
                                Eint parent_accel_hack, const Eint field_types[],
                                const Eint SecondOrderBFlag[]) {
  if (!enzo::target::gpu_active() || UseMHDCT || grid_rank != 3 || nbf <= 0) {
    return false;
  }
  if (child_accel_hack != parent_accel_hack) {
    return false;
  }
  for (Eint f = 0; f < nbf; ++f) {
    const field_type ft = static_cast<field_type>(field_types[f]);
    interpolation_type lm = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro) {
      lm = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
    }
    if (FieldTypeNoInterpolate(ft) == TRUE) {
      lm = FirstOrderA;
      if (ft == RaySegments) {
        continue;
      }
    }
    if (ft == DebugField) {
      continue;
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

Eint run_interp_boundary_batch_gpu(const InterpPrepInput *inputs, Eint nsub) {
  if (nsub <= 0) {
    return SUCCESS;
  }

  std::vector<InterpSubDesc> h_subs;
  std::vector<InterpFieldMeta> h_metas;
  std::vector<Real *> temp_recv_allocs;
  std::vector<std::size_t> temp_recv_bytes;
  h_subs.reserve(static_cast<std::size_t>(nsub));

  std::size_t total_ptemp_elems = 0;
  std::size_t total_work_elems = 0;
  Eint max_ptsz = 0;
  Eint max_nbf_ncorners = 0;
  Eint max_nbf_ncoarse = 0;
  Eint max_n_shell = 0;
  bool any_second_order_a = false;
  bool any_post_pass = false;
  bool any_conservative = false;

  std::vector<std::size_t> ptemp_offs(static_cast<std::size_t>(nsub), 0);
  std::vector<std::size_t> work_offs(static_cast<std::size_t>(nsub), 0);

  for (Eint s = 0; s < nsub; ++s) {
    const InterpPrepInput &in = inputs[s];
    grid *child = in.child;
    grid *parent = in.parent;
    const bool accel_mode = (child->AccelerationHack != FALSE);
    const bool same_time = (child->ReturnTime() == parent->ReturnTime());
    const Eint nbf = child->ReturnNumberOfBaryonFields();

    const std::uint32_t child_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;
    child->RequireOnDevice(child_mask, enzo::target::AccessMode::kReadWrite);
    Real *d_child_slab = accel_mode ? child->GetDeviceAccelSlab() : child->GetDeviceBaryonSlab();
    const Eint child_stride =
        accel_mode ? child->GetAccelFieldStride() : child->GetBaryonFieldStride();

    const Real *d_pnew = nullptr;
    const Real *d_pold = nullptr;
    Eint pnew_stride = 0;
    Eint pold_stride = 0;

    if (in.direct_recv_buf != NULL) {
      const std::size_t recv_fields =
          same_time ? static_cast<std::size_t>(nbf) : static_cast<std::size_t>(2 * nbf);
      const std::size_t rbytes =
          recv_fields * static_cast<std::size_t>(in.ParentTempSize) * sizeof(Real);
      Real *d_recv = nullptr;
      if (enzo::target::unified_memory_compiled()) {
        d_recv = in.direct_recv_buf;
      } else {
        d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(rbytes));
        enzo::device_pool::memcpy_h2d(d_recv, in.direct_recv_buf, rbytes, 0,
                                      accel_mode ? enzo::target::FieldGroupIndex::kAccel
                                                 : enzo::target::FieldGroupIndex::kBaryons);
        temp_recv_allocs.push_back(d_recv);
        temp_recv_bytes.push_back(rbytes);
      }
      d_pnew = d_recv;
      d_pold = same_time ? d_recv
                         : (d_recv + static_cast<std::size_t>(nbf) *
                                         static_cast<std::size_t>(in.ParentTempSize));
      pnew_stride = in.ParentTempSize;
      pold_stride = in.ParentTempSize;
    } else if (accel_mode) {
      const std::uint32_t pmask =
          same_time ? enzo::target::kAccel : (enzo::target::kAccel | enzo::target::kOldAccel);
      parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
      d_pnew = parent->GetDeviceAccelSlab();
      pnew_stride = parent->GetAccelFieldStride();
      d_pold = same_time ? d_pnew : parent->GetDeviceOldAccelSlab();
      pold_stride = same_time ? pnew_stride : parent->GetOldAccelFieldStride();
      if (d_pold == nullptr) {
        d_pold = d_pnew;
        pold_stride = pnew_stride;
      }
    } else {
      const std::uint32_t pmask =
          same_time ? enzo::target::kBaryons : (enzo::target::kBaryons | enzo::target::kOldBaryons);
      parent->RequireOnDevice(pmask, enzo::target::AccessMode::kReadOnly);
      d_pnew = parent->GetDeviceBaryonSlab();
      pnew_stride = parent->GetBaryonFieldStride();
      d_pold = same_time ? d_pnew : parent->GetDeviceOldBaryonSlab();
      pold_stride = same_time ? pnew_stride : parent->GetOldBaryonFieldStride();
      if (d_pold == nullptr) {
        d_pold = d_pnew;
        pold_stride = pnew_stride;
      }
    }

    InterpSubDesc sd{};
    sd.d_child = d_child_slab;
    sd.d_pnew = d_pnew;
    sd.d_pold = d_pold;
    sd.child_stride = child_stride;
    sd.pnew_stride = pnew_stride;
    sd.pold_stride = pold_stride;
    sd.gd0 = child->GetGridDimension(0);
    sd.gd1 = child->GetGridDimension(1);
    sd.gd2 = child->GetGridDimension(2);
    sd.gplane = sd.gd0 * sd.gd1;
    sd.gs0 = child->GetGridStartIndex(0);
    sd.gs1 = child->GetGridStartIndex(1);
    sd.gs2 = child->GetGridStartIndex(2);
    sd.ge0 = child->GetGridEndIndex(0);
    sd.ge1 = child->GetGridEndIndex(1);
    sd.ge2 = child->GetGridEndIndex(2);
    sd.pd0 = in.ParentDim[0];
    sd.pd1 = in.ParentDim[1];
    sd.ps0 = in.ParentStartIndex[0];
    sd.ps1 = in.ParentStartIndex[1];
    sd.ps2 = in.ParentStartIndex[2];
    sd.ptd0 = in.ParentTempDim[0];
    sd.ptd1 = in.ParentTempDim[1];
    sd.ptd2 = in.ParentTempDim[2];
    sd.ptplane = sd.ptd0 * sd.ptd1;
    sd.ptsz = in.ParentTempSize;
    sd.cdim0 = (in.ParentTempEndIndex[0] - in.ParentTempStartIndex[0] + 1) / in.Refinement[0];
    sd.cdim1 = (in.ParentTempEndIndex[1] - in.ParentTempStartIndex[1] + 1) / in.Refinement[1];
    sd.cdim2 = (in.ParentTempEndIndex[2] - in.ParentTempStartIndex[2] + 1) / in.Refinement[2];
    sd.cplane = sd.cdim0 * sd.cdim1;
    sd.ncoarse = sd.cplane * sd.cdim2;
    sd.w0 = sd.cdim0 + 1;
    sd.w1 = sd.cdim1 + 1;
    sd.w2 = sd.cdim2 + 1;
    sd.wplane = sd.w0 * sd.w1;
    sd.ncorners = sd.wplane * sd.w2;
    sd.psc0 = in.ParentTempStartIndex[0] / in.Refinement[0];
    sd.psc1 = in.ParentTempStartIndex[1] / in.Refinement[1];
    sd.psc2 = in.ParentTempStartIndex[2] / in.Refinement[2];
    sd.pts_i0 = in.ParentTempStartIndex[0];
    sd.pts_i1 = in.ParentTempStartIndex[1];
    sd.pts_i2 = in.ParentTempStartIndex[2];
    sd.r0 = in.Refinement[0];
    sd.r1 = in.Refinement[1];
    sd.r2 = in.Refinement[2];
    sd.off0 = in.Offset[0];
    sd.off1 = in.Offset[1];
    sd.off2 = in.Offset[2];
    sd.nbf = nbf;
    sd.meta_off = static_cast<Eint>(h_metas.size());
    sd.dens_f = in.densfield;
    sd.conservative_interp =
        (!accel_mode && ConservativeInterpolation && in.densfield >= 0) ? 1 : 0;
    sd.dual_energy = (!accel_mode && DualEnergyFormalism) ? 1 : 0;
    sd.use_mhd_rk = (HydroMethod == MHD_RK) ? 1 : 0;
    sd.coef1 = in.coef1;
    sd.coef2 = in.coef2;

    if (sd.dual_energy) {
      Eint d_n = 0, ge_n = 0, v1_n = 0, v2_n = 0, v3_n = 0, te_n = 0, b1_n = 0, b2_n = 0, b3_n = 0;
      if (child->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n, b1_n, b2_n, b3_n) ==
          FAIL) {
        for (std::size_t k = 0; k < temp_recv_allocs.size(); ++k) {
          enzo::device_pool::free_device_slab(temp_recv_allocs[k], temp_recv_bytes[k]);
        }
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

    const Eint nz_mid = sd.ge2 - sd.gs2 + 1;
    const Eint ny_mid = sd.ge1 - sd.gs1 + 1;
    const Eint n_z = (sd.gs2 + (sd.gd2 - 1 - sd.ge2)) * sd.gd0 * sd.gd1;
    const Eint n_y = (sd.gs1 + (sd.gd1 - 1 - sd.ge1)) * sd.gd0 * nz_mid;
    const Eint n_x = (sd.gs0 + (sd.gd0 - 1 - sd.ge0)) * ny_mid * nz_mid;
    sd.n_shell = n_z + n_y + n_x;

    bool sub_has_soa = false;
    for (Eint f = 0; f < nbf; ++f) {
      const field_type ft = static_cast<field_type>(in.FieldTypes[f]);
      InterpFieldMeta fm{};
      fm.valid_ptr = (in.has_new[f] && in.has_old[f]) ? 1 : 0;
      fm.is_conservative = (sd.conservative_interp && MakeFieldConservative(ft)) ? 1 : 0;
      fm.posflag = static_cast<std::uint8_t>(in.SecondOrderBFlag[f]);

      if (ft == DebugField) {
        fm.method = kMethodDebugZero;
      } else if (FieldTypeNoInterpolate(ft) == TRUE) {
        fm.method = (ft == RaySegments) ? kMethodSkip : kMethodNGP;
      } else {
        interpolation_type lm = InterpolationMethod;
        if (HydroMethod == Zeus_Hydro) {
          lm = (in.SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
        }
        if (lm == SecondOrderA || (lm == SecondOrderB && in.SecondOrderBFlag[f] == 2)) {
          fm.method = kMethodSecondOrderA;
          sub_has_soa = true;
        } else if (lm == SecondOrderC) {
          fm.method = kMethodCIC;
        } else {
          fm.method = kMethodNGP;
        }
      }
      h_metas.push_back(fm);
    }

    if (sub_has_soa) {
      any_second_order_a = true;
    }
    if (sd.conservative_interp) {
      any_conservative = true;
    }
    if (sd.conservative_interp || sd.dual_energy) {
      any_post_pass = true;
    }

    ptemp_offs[static_cast<std::size_t>(s)] = total_ptemp_elems;
    total_ptemp_elems += enzo::target::align_up_elements(
        static_cast<std::size_t>(nbf) * static_cast<std::size_t>(sd.ptsz), sizeof(Real));

    work_offs[static_cast<std::size_t>(s)] = total_work_elems;
    if (sub_has_soa) {
      total_work_elems += enzo::target::align_up_elements(
          static_cast<std::size_t>(nbf) * static_cast<std::size_t>(sd.ncorners), sizeof(Real));
    }

    if (sd.ptsz > max_ptsz)
      max_ptsz = sd.ptsz;
    if (sub_has_soa && nbf * sd.ncorners > max_nbf_ncorners)
      max_nbf_ncorners = nbf * sd.ncorners;
    if (nbf * sd.ncoarse > max_nbf_ncoarse)
      max_nbf_ncoarse = nbf * sd.ncoarse;
    if ((sd.conservative_interp || sd.dual_energy) && sd.n_shell > max_n_shell)
      max_n_shell = sd.n_shell;

    h_subs.push_back(sd);
  }

  const Eint nb = static_cast<Eint>(h_subs.size());
  std::int32_t h_err = 0;

  if (!any_conservative) {
    /* Fast zero-temp single-launch fused path: inline temporal blend + prolongation +
       DualEnergyFormalism restore on ghost shell (1 packed H2D, 1 GPU launch, 0 temp slabs). */
    struct InterpCoarseTile {
      Eint sub_idx;
      Eint start_idx;
    };
    constexpr Eint kTile = 256;
    std::vector<InterpCoarseTile> h_tiles;
    h_tiles.reserve(static_cast<std::size_t>(nb) * 4u);
    for (Eint s = 0; s < nb; ++s) {
      const Eint nc = h_subs[static_cast<std::size_t>(s)].ncoarse;
      for (Eint c0 = 0; c0 < nc; c0 += kTile) {
        h_tiles.push_back({s, c0});
      }
    }

    if (!h_tiles.empty()) {
      const std::size_t err_bytes = enzo::target::align_up_bytes(sizeof(std::int32_t));
      const std::size_t sub_bytes =
          enzo::target::align_up_bytes(h_subs.size() * sizeof(InterpSubDesc));
      const std::size_t meta_bytes =
          enzo::target::align_up_bytes(h_metas.size() * sizeof(InterpFieldMeta));
      const std::size_t tile_bytes =
          enzo::target::align_up_bytes(h_tiles.size() * sizeof(InterpCoarseTile));
      const std::size_t pack_bytes = err_bytes + sub_bytes + meta_bytes + tile_bytes;

      thread_local std::vector<std::uint8_t> h_pack;
      if (h_pack.size() < pack_bytes) {
        h_pack.resize(pack_bytes);
      }
      const std::int32_t zero_i32 = 0;
      std::memcpy(h_pack.data(), &zero_i32, sizeof(std::int32_t));
      std::memcpy(h_pack.data() + err_bytes, h_subs.data(), h_subs.size() * sizeof(InterpSubDesc));
      std::memcpy(h_pack.data() + err_bytes + sub_bytes, h_metas.data(),
                  h_metas.size() * sizeof(InterpFieldMeta));
      std::memcpy(h_pack.data() + err_bytes + sub_bytes + meta_bytes, h_tiles.data(),
                  h_tiles.size() * sizeof(InterpCoarseTile));

      std::uint8_t *d_pack = nullptr;
      if (enzo::target::unified_memory_compiled()) {
        d_pack = h_pack.data();
      } else {
        d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(pack_bytes));
        enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), pack_bytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }

      auto *d_err = reinterpret_cast<std::int32_t *>(d_pack);
      const auto *d_subs = reinterpret_cast<const InterpSubDesc *>(d_pack + err_bytes);
      const auto *d_metas =
          reinterpret_cast<const InterpFieldMeta *>(d_pack + err_bytes + sub_bytes);
      const auto *d_tiles =
          reinterpret_cast<const InterpCoarseTile *>(d_pack + err_bytes + sub_bytes + meta_bytes);
      const std::size_t nthr = h_tiles.size() * static_cast<std::size_t>(kTile);
      const Real tiny_val = static_cast<Real>(tiny_number);
      const Real eps_denom = static_cast<Real>(1.0e-35);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_subs, d_metas, d_tiles, d_err)
#endif
      for (std::size_t wi = 0; wi < nthr; ++wi) {
        const std::size_t bid = wi / static_cast<std::size_t>(kTile);
        const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
        const InterpCoarseTile tile = d_tiles[bid];
        const InterpSubDesc sd = d_subs[tile.sub_idx];
        const Eint idx = tile.start_idx + tid;
        if (idx >= sd.ncoarse) {
          continue;
        }

        const Eint k = idx / sd.cplane;
        const Eint rem = idx - k * sd.cplane;
        const Eint j = rem / sd.cdim0;
        const Eint i = rem - j * sd.cdim0;

        const Eint ci_lo = i * sd.r0 - sd.off0;
        const Eint ci_hi = ci_lo + sd.r0 - 1;
        const Eint cj_lo = j * sd.r1 - sd.off1;
        const Eint cj_hi = cj_lo + sd.r1 - 1;
        const Eint ck_lo = k * sd.r2 - sd.off2;
        const Eint ck_hi = ck_lo + sd.r2 - 1;

        if ((ci_lo >= sd.gs0 && ci_hi <= sd.ge0 && cj_lo >= sd.gs1 && cj_hi <= sd.ge1 &&
             ck_lo >= sd.gs2 && ck_hi <= sd.ge2) ||
            ci_hi < 0 || ci_lo >= sd.gd0 || cj_hi < 0 || cj_lo >= sd.gd1 || ck_hi < 0 ||
            ck_lo >= sd.gd2) {
          continue;
        }

        const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
        const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
        const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
        const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
        const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
        const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
        const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
        const Eint pi_c = sd.ps0 + sd.psc0 + i;
        const Eint pj_c = sd.ps1 + sd.psc1 + j;
        const Eint pk_c = sd.ps2 + sd.psc2 + k;
        const Real inv_r0 = Real(1.0) / static_cast<Real>(sd.r0);
        const Real inv_r1 = Real(1.0) / static_cast<Real>(sd.r1);
        const Real inv_r2 = Real(1.0) / static_cast<Real>(sd.r2);

        for (Eint f = 0; f < sd.nbf; ++f) {
          const InterpFieldMeta fm = d_metas[sd.meta_off + f];
          if (fm.method == kMethodSkip) {
            continue;
          }
          Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * cstr;

          if (fm.method == kMethodDebugZero || fm.valid_ptr == 0) {
            for (Eint k1 = 0; k1 < sd.r2; ++k1) {
              const Eint ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
              for (Eint j1 = 0; j1 < sd.r1; ++j1) {
                const Eint cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (Eint i1 = 0; i1 < sd.r0; ++i1) {
                  const Eint ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                    continue;
                  dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
                }
              }
            }
            continue;
          }

          const Real *pold_f = sd.d_pold + static_cast<std::size_t>(f) * pold_s;
          const Real *pnew_f = sd.d_pnew + static_cast<std::size_t>(f) * pnew_s;
          auto load_p = [=](Eint px, Eint py, Eint pz) -> Real {
            const std::size_t pidx = static_cast<std::size_t>(pz) * pplane_s +
                                     static_cast<std::size_t>(py) * pd0_s +
                                     static_cast<std::size_t>(px);
            return sd.coef1 * pold_f[pidx] + sd.coef2 * pnew_f[pidx];
          };

          if (fm.method == kMethodSecondOrderA) {
            const Real p000 = load_p(pi_c - 1, pj_c - 1, pk_c - 1);
            const Real p100 = load_p(pi_c, pj_c - 1, pk_c - 1);
            const Real p200 = load_p(pi_c + 1, pj_c - 1, pk_c - 1);
            const Real p010 = load_p(pi_c - 1, pj_c, pk_c - 1);
            const Real p110 = load_p(pi_c, pj_c, pk_c - 1);
            const Real p210 = load_p(pi_c + 1, pj_c, pk_c - 1);
            const Real p020 = load_p(pi_c - 1, pj_c + 1, pk_c - 1);
            const Real p120 = load_p(pi_c, pj_c + 1, pk_c - 1);
            const Real p220 = load_p(pi_c + 1, pj_c + 1, pk_c - 1);

            const Real p001 = load_p(pi_c - 1, pj_c - 1, pk_c);
            const Real p101 = load_p(pi_c, pj_c - 1, pk_c);
            const Real p201 = load_p(pi_c + 1, pj_c - 1, pk_c);
            const Real p011 = load_p(pi_c - 1, pj_c, pk_c);
            const Real fbar = load_p(pi_c, pj_c, pk_c);
            const Real p211 = load_p(pi_c + 1, pj_c, pk_c);
            const Real p021 = load_p(pi_c - 1, pj_c + 1, pk_c);
            const Real p121 = load_p(pi_c, pj_c + 1, pk_c);
            const Real p221 = load_p(pi_c + 1, pj_c + 1, pk_c);

            const Real p002 = load_p(pi_c - 1, pj_c - 1, pk_c + 1);
            const Real p102 = load_p(pi_c, pj_c - 1, pk_c + 1);
            const Real p202 = load_p(pi_c + 1, pj_c - 1, pk_c + 1);
            const Real p012 = load_p(pi_c - 1, pj_c, pk_c + 1);
            const Real p112 = load_p(pi_c, pj_c, pk_c + 1);
            const Real p212 = load_p(pi_c + 1, pj_c, pk_c + 1);
            const Real p022 = load_p(pi_c - 1, pj_c + 1, pk_c + 1);
            const Real p122 = load_p(pi_c, pj_c + 1, pk_c + 1);
            const Real p222 = load_p(pi_c + 1, pj_c + 1, pk_c + 1);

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

            Real frac =
                -((-delf0 * sprime) + (Real(1.0) - chi1) * delf1 + (Real(1.0) - chi2) * delf2 +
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

            for (Eint k1 = 0; k1 < sd.r2; ++k1) {
              const Eint ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
              const Real wz =
                  (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) *
                  inv_r2 * fz;
              for (Eint j1 = 0; j1 < sd.r1; ++j1) {
                const Eint cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                const Real wy =
                    (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) *
                    inv_r1 * fy;
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (Eint i1 = 0; i1 < sd.r0; ++i1) {
                  const Eint ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                    continue;
                  const Real wx =
                      (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r0)) *
                      inv_r0 * fx;
                  dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
                }
              }
            }
          } else if (fm.method == kMethodCIC) {
            const Real xshift = (fm.posflag == 1) ? Real(1.0) : Real(0.5);
            const Real yshift = (fm.posflag == 2) ? Real(1.0) : Real(0.5);
            const Real zshift = (fm.posflag == 3) ? Real(1.0) : Real(0.5);
            for (Eint k1 = 0; k1 < sd.r2; ++k1) {
              const Eint ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
              const Eint kf = k * sd.r2 + k1;
              const Real zpos =
                  (static_cast<Real>(sd.pts_i2 + 1 + kf) - zshift) * inv_r2 + Real(1.0);
              const Eint kp1 = static_cast<Eint>(zpos - (Real(1.0) - zshift));
              const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
              const Eint kp = sd.ps2 + kp1 - 1;
              const Real omz = Real(1.0) - dz;
              for (Eint j1 = 0; j1 < sd.r1; ++j1) {
                const Eint cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                const Eint jf = j * sd.r1 + j1;
                const Real ypos =
                    (static_cast<Real>(sd.pts_i1 + 1 + jf) - yshift) * inv_r1 + Real(1.0);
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
                  if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                    continue;
                  const Eint if_ = i * sd.r0 + i1;
                  const Real xpos =
                      (static_cast<Real>(sd.pts_i0 + 1 + if_) - xshift) * inv_r0 + Real(1.0);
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
            /* kMethodNGP (FirstOrderA) */
            for (Eint k1 = 0; k1 < sd.r2; ++k1) {
              const Eint ck = ck_lo + k1;
              if (ck < 0 || ck >= sd.gd2)
                continue;
              const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
              const Eint kp = sd.ps2 + (sd.pts_i2 + k * sd.r2 + k1) / sd.r2;
              for (Eint j1 = 0; j1 < sd.r1; ++j1) {
                const Eint cj = cj_lo + j1;
                if (cj < 0 || cj >= sd.gd1)
                  continue;
                const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
                const Eint jp = sd.ps1 + (sd.pts_i1 + j * sd.r1 + j1) / sd.r1;
                const std::size_t row =
                    static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
                for (Eint i1 = 0; i1 < sd.r0; ++i1) {
                  const Eint ci = ci_lo + i1;
                  if (ci < 0 || ci >= sd.gd0)
                    continue;
                  if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                    continue;
                  const Eint ip = sd.ps0 + (sd.pts_i0 + i * sd.r0 + i1) / sd.r0;
                  dst_f[row + static_cast<std::size_t>(ci)] = load_p(ip, jp, kp);
                }
              }
            }
          }
        }

        if (sd.dual_energy) {
          const bool use_mhd_rk = (sd.use_mhd_rk != 0);
          for (Eint k1 = 0; k1 < sd.r2; ++k1) {
            const Eint ck = ck_lo + k1;
            if (ck < 0 || ck >= sd.gd2)
              continue;
            const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
            for (Eint j1 = 0; j1 < sd.r1; ++j1) {
              const Eint cj = cj_lo + j1;
              if (cj < 0 || cj >= sd.gd1)
                continue;
              const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
              const std::size_t row =
                  static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
              for (Eint i1 = 0; i1 < sd.r0; ++i1) {
                const Eint ci = ci_lo + i1;
                if (ci < 0 || ci >= sd.gd0)
                  continue;
                if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                  continue;
                const std::size_t cidx = row + static_cast<std::size_t>(ci);
                const Real rho = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cstr + cidx];
                const Real ge = sd.d_child[static_cast<std::size_t>(sd.ge_f) * cstr + cidx];
                const Real vx = sd.d_child[static_cast<std::size_t>(sd.v1_f) * cstr + cidx];
                const Real vy = sd.d_child[static_cast<std::size_t>(sd.v2_f) * cstr + cidx];
                const Real vz = sd.d_child[static_cast<std::size_t>(sd.v3_f) * cstr + cidx];
                const Real bx =
                    use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b1_f) * cstr + cidx]
                               : Real(0.0);
                const Real by =
                    use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b2_f) * cstr + cidx]
                               : Real(0.0);
                const Real bz =
                    use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b3_f) * cstr + cidx]
                               : Real(0.0);
                sd.d_child[static_cast<std::size_t>(sd.te_f) * cstr + cidx] =
                    enzo::eos::restore_total_energy(ge, rho, vx, vy, vz, bx, by, bz, 3, use_mhd_rk);
              }
            }
          }
        }
      }

      if (enzo::target::unified_memory_compiled()) {
        h_err = *d_err;
      } else {
        enzo::device_pool::memcpy_d2h(&h_err, d_err, sizeof(std::int32_t), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::free_device_slab(d_pack, pack_bytes);
      }
    }
  } else {
  const std::size_t ptemp_bytes = enzo::target::align_up_bytes(total_ptemp_elems * sizeof(Real));
  const std::size_t work_bytes = enzo::target::align_up_bytes(total_work_elems * sizeof(Real));
  const std::size_t err_bytes = enzo::target::align_up_bytes(sizeof(std::int32_t));
  const std::size_t sub_bytes = enzo::target::align_up_bytes(h_subs.size() * sizeof(InterpSubDesc));
  const std::size_t meta_bytes =
      enzo::target::align_up_bytes(h_metas.size() * sizeof(InterpFieldMeta));
  const std::size_t scratch_bytes = ptemp_bytes + work_bytes + err_bytes + sub_bytes + meta_bytes;

  std::uint8_t *d_scratch =
      static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(scratch_bytes));
  Real *d_ptemp_base = reinterpret_cast<Real *>(d_scratch);
  Real *d_work_base = reinterpret_cast<Real *>(d_scratch + ptemp_bytes);
  std::int32_t *d_err = reinterpret_cast<std::int32_t *>(d_scratch + ptemp_bytes + work_bytes);
  enzo::device_pool::zero_device_slab(d_err, sizeof(std::int32_t));

  for (Eint s = 0; s < nb; ++s) {
    h_subs[static_cast<std::size_t>(s)].d_ptemp =
        d_ptemp_base + ptemp_offs[static_cast<std::size_t>(s)];
    h_subs[static_cast<std::size_t>(s)].d_work =
        d_work_base + work_offs[static_cast<std::size_t>(s)];
  }

  const InterpSubDesc *d_subs = nullptr;
  const InterpFieldMeta *d_metas = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_subs = h_subs.data();
    d_metas = h_metas.data();
  } else {
    auto *d_s = reinterpret_cast<InterpSubDesc *>(d_scratch + ptemp_bytes + work_bytes + err_bytes);
    auto *d_m = reinterpret_cast<InterpFieldMeta *>(d_scratch + ptemp_bytes + work_bytes +
                                                    err_bytes + sub_bytes);
    enzo::device_pool::memcpy_h2d(d_s, h_subs.data(), h_subs.size() * sizeof(InterpSubDesc), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    enzo::device_pool::memcpy_h2d(d_m, h_metas.data(), h_metas.size() * sizeof(InterpFieldMeta), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    d_subs = d_s;
    d_metas = d_m;
  }

  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = true;

  /* Launch 1: fused combine3d + conservative multiply-by-density across all subgrids & fields. */
  if (max_ptsz > 0) {
    enzo::exec::parallel_for_1d(nb * max_ptsz, pol, [=](Eint w) {
      const Eint s = w / max_ptsz;
      const InterpSubDesc &sd = d_subs[s];
      const Eint rem = w - s * max_ptsz;
      if (rem >= sd.ptsz) {
        return;
      }
      const Eint k = rem / sd.ptplane;
      const Eint rem2 = rem - k * sd.ptplane;
      const Eint j = rem2 / sd.ptd0;
      const Eint i = rem2 - j * sd.ptd0;
      const std::size_t pidx =
          (static_cast<std::size_t>(k + sd.ps2) * static_cast<std::size_t>(sd.pd1) +
           static_cast<std::size_t>(j + sd.ps1)) *
              static_cast<std::size_t>(sd.pd0) +
          static_cast<std::size_t>(i + sd.ps0);
      const std::size_t pold_s = static_cast<std::size_t>(sd.pold_stride);
      const std::size_t pnew_s = static_cast<std::size_t>(sd.pnew_stride);
      const std::size_t ptsz_s = static_cast<std::size_t>(sd.ptsz);
      Real rho_p = Real(1.0);
      if (sd.conservative_interp && sd.dens_f >= 0) {
        const InterpFieldMeta dfm = d_metas[sd.meta_off + sd.dens_f];
        if (dfm.valid_ptr) {
          const std::size_t df = static_cast<std::size_t>(sd.dens_f);
          rho_p =
              sd.coef1 * sd.d_pold[df * pold_s + pidx] + sd.coef2 * sd.d_pnew[df * pnew_s + pidx];
        } else {
          rho_p = Real(0.0);
        }
      }
      for (Eint f = 0; f < sd.nbf; ++f) {
        const InterpFieldMeta fm = d_metas[sd.meta_off + f];
        if (fm.method == kMethodSkip || fm.method == kMethodDebugZero) {
          continue;
        }
        Real val = Real(0.0);
        if (fm.valid_ptr) {
          const std::size_t ff = static_cast<std::size_t>(f);
          val = sd.coef1 * sd.d_pold[ff * pold_s + pidx] + sd.coef2 * sd.d_pnew[ff * pnew_s + pidx];
          if (fm.is_conservative) {
            val *= rho_p;
          }
        }
        sd.d_ptemp[static_cast<std::size_t>(f) * ptsz_s + static_cast<std::size_t>(rem)] = val;
      }
    });
  }

  /* Launch 2: SecondOrderA corner averages across all subgrids & fields (boundary corners only). */
  if (any_second_order_a && max_nbf_ncorners > 0) {
    enzo::exec::parallel_for_1d(nb * max_nbf_ncorners, pol, [=](Eint w) {
      const Eint s = w / max_nbf_ncorners;
      const InterpSubDesc &sd = d_subs[s];
      const Eint local = w - s * max_nbf_ncorners;
      if (local >= sd.nbf * sd.ncorners) {
        return;
      }
      const Eint f = local / sd.ncorners;
      const InterpFieldMeta fm = d_metas[sd.meta_off + f];
      if (fm.method != kMethodSecondOrderA) {
        return;
      }
      const Eint idx = local - f * sd.ncorners;
      const Eint k = idx / sd.wplane;
      const Eint rem = idx - k * sd.wplane;
      const Eint j = rem / sd.w0;
      const Eint i = rem - j * sd.w0;

      /* Skip deep-interior corners whose 8 adjacent coarse cells all lie strictly in interior. */
      if ((i - 1) * sd.r0 - sd.off0 >= sd.gs0 && i * sd.r0 + sd.r0 - 1 - sd.off0 <= sd.ge0 &&
          (j - 1) * sd.r1 - sd.off1 >= sd.gs1 && j * sd.r1 + sd.r1 - 1 - sd.off1 <= sd.ge1 &&
          (k - 1) * sd.r2 - sd.off2 >= sd.gs2 && k * sd.r2 + sd.r2 - 1 - sd.off2 <= sd.ge2) {
        return;
      }

      const Eint pi = sd.psc0 + i;
      const Eint pj = sd.psc1 + j;
      const Eint pk = sd.psc2 + k;
      const Real *parent =
          sd.d_ptemp + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ptsz);
      const std::size_t pplane = static_cast<std::size_t>(sd.ptplane);
      const std::size_t p0 = static_cast<std::size_t>(sd.ptd0);
      auto at_p = [=](Eint x, Eint y, Eint z) -> Real {
        return parent[static_cast<std::size_t>(z) * pplane + static_cast<std::size_t>(y) * p0 +
                      static_cast<std::size_t>(x)];
      };
      const Real p_ijk = at_p(pi, pj, pk);
      if (p_ijk != p_ijk) {
        enzo::exec::latch_device_error(d_err, 1);
      }
      sd.d_work[static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ncorners) +
                static_cast<std::size_t>(idx)] =
          Real(0.125) *
          (at_p(pi - 1, pj - 1, pk - 1) + at_p(pi - 1, pj - 1, pk) + at_p(pi - 1, pj, pk - 1) +
           at_p(pi - 1, pj, pk) + at_p(pi, pj - 1, pk - 1) + at_p(pi, pj - 1, pk) +
           at_p(pi, pj, pk - 1) + p_ijk);
    });
  }

  /* Launch 3: direct coarse-to-ghost-shell prolongation across all subgrids & fields. */
  if (max_nbf_ncoarse > 0) {
    const Real tiny_val = static_cast<Real>(tiny_number);
    const Real eps_denom = static_cast<Real>(1.0e-35);
    enzo::exec::parallel_for_1d(nb * max_nbf_ncoarse, pol, [=](Eint w) {
      const Eint s = w / max_nbf_ncoarse;
      const InterpSubDesc &sd = d_subs[s];
      const Eint local = w - s * max_nbf_ncoarse;
      if (local >= sd.nbf * sd.ncoarse) {
        return;
      }
      const Eint f = local / sd.ncoarse;
      const InterpFieldMeta fm = d_metas[sd.meta_off + f];
      if (fm.method == kMethodSkip) {
        return;
      }
      const Eint idx = local - f * sd.ncoarse;
      const Eint k = idx / sd.cplane;
      const Eint rem = idx - k * sd.cplane;
      const Eint j = rem / sd.cdim0;
      const Eint i = rem - j * sd.cdim0;

      const Eint ci_lo = i * sd.r0 - sd.off0;
      const Eint ci_hi = ci_lo + sd.r0 - 1;
      const Eint cj_lo = j * sd.r1 - sd.off1;
      const Eint cj_hi = cj_lo + sd.r1 - 1;
      const Eint ck_lo = k * sd.r2 - sd.off2;
      const Eint ck_hi = ck_lo + sd.r2 - 1;

      /* Skip coarse cells completely inside the active interior or outside the child grid. */
      if (ci_lo >= sd.gs0 && ci_hi <= sd.ge0 && cj_lo >= sd.gs1 && cj_hi <= sd.ge1 &&
          ck_lo >= sd.gs2 && ck_hi <= sd.ge2) {
        return;
      }
      if (ci_hi < 0 || ci_lo >= sd.gd0 || cj_hi < 0 || cj_lo >= sd.gd1 || ck_hi < 0 ||
          ck_lo >= sd.gd2) {
        return;
      }

      Real *dst_f =
          sd.d_child + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.child_stride);
      const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
      const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);

      if (fm.method == kMethodDebugZero) {
        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                continue;
              dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
            }
          }
        }
        return;
      }

      const Real *parent =
          sd.d_ptemp + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ptsz);
      const std::size_t pplane = static_cast<std::size_t>(sd.ptplane);
      const std::size_t p0 = static_cast<std::size_t>(sd.ptd0);

      if (fm.method == kMethodSecondOrderA) {
        const Real fbar = parent[static_cast<std::size_t>(sd.psc2 + k) * pplane +
                                 static_cast<std::size_t>(sd.psc1 + j) * p0 +
                                 static_cast<std::size_t>(sd.psc0 + i)];
        const Real *work =
            sd.d_work + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ncorners);
        const std::size_t wplane_s = static_cast<std::size_t>(sd.wplane);
        const std::size_t w0_s = static_cast<std::size_t>(sd.w0);
        auto at_w = [=](Eint x, Eint y, Eint z) -> Real {
          return work[static_cast<std::size_t>(z) * wplane_s + static_cast<std::size_t>(y) * w0_s +
                      static_cast<std::size_t>(x)];
        };
        const Real w000 = at_w(i, j, k);
        const Real w111 = at_w(i + 1, j + 1, k + 1);
        const Real w100 = at_w(i + 1, j, k);
        const Real w011 = at_w(i, j + 1, k + 1);
        const Real w010 = at_w(i, j + 1, k);
        const Real w101 = at_w(i + 1, j, k + 1);
        const Real w001 = at_w(i, j, k + 1);
        const Real w110 = at_w(i + 1, j + 1, k);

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
          const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
          const Real wz =
              (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) * inv_r2 *
              fz;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
            const Real wy =
                (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) *
                inv_r1 * fy;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                continue;
              const Real wx =
                  (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r0)) *
                  inv_r0 * fx;
              dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
            }
          }
        }
      } else if (fm.method == kMethodCIC) {
        const Real xshift = (fm.posflag == 1) ? Real(1.0) : Real(0.5);
        const Real yshift = (fm.posflag == 2) ? Real(1.0) : Real(0.5);
        const Real zshift = (fm.posflag == 3) ? Real(1.0) : Real(0.5);
        auto at_p = [=](Eint x, Eint y, Eint z) -> Real {
          return parent[static_cast<std::size_t>(z) * pplane + static_cast<std::size_t>(y) * p0 +
                        static_cast<std::size_t>(x)];
        };
        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
          const Eint kf = k * sd.r2 + k1;
          const Real zpos =
              (static_cast<Real>(sd.pts_i2 + 1 + kf) - zshift) / static_cast<Real>(sd.r2) +
              Real(1.0);
          const Eint kp1 = static_cast<Eint>(zpos - (Real(1.0) - zshift));
          const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
          const Eint kp = kp1 - 1;
          const Real omz = Real(1.0) - dz;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
            const Eint jf = j * sd.r1 + j1;
            const Real ypos =
                (static_cast<Real>(sd.pts_i1 + 1 + jf) - yshift) / static_cast<Real>(sd.r1) +
                Real(1.0);
            const Eint jp1 = static_cast<Eint>(ypos - (Real(1.0) - yshift));
            const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
            const Eint jp = jp1 - 1;
            const Real omy = Real(1.0) - dy;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                continue;
              const Eint if_ = i * sd.r0 + i1;
              const Real xpos =
                  (static_cast<Real>(sd.pts_i0 + 1 + if_) - xshift) / static_cast<Real>(sd.r0) +
                  Real(1.0);
              const Eint ip1 = static_cast<Eint>(xpos - (Real(1.0) - xshift));
              const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
              const Eint ip = ip1 - 1;
              const Real omx = Real(1.0) - dx;
              dst_f[row + static_cast<std::size_t>(ci)] =
                  dx * dy * dz * at_p(ip, jp, kp) + omx * dy * dz * at_p(ip + 1, jp, kp) +
                  dx * omy * dz * at_p(ip, jp + 1, kp) + omx * omy * dz * at_p(ip + 1, jp + 1, kp) +
                  dx * dy * omz * at_p(ip, jp, kp + 1) + omx * dy * omz * at_p(ip + 1, jp, kp + 1) +
                  dx * omy * omz * at_p(ip, jp + 1, kp + 1) +
                  omx * omy * omz * at_p(ip + 1, jp + 1, kp + 1);
            }
          }
        }
      } else {
        /* kMethodNGP (FirstOrderA) */
        for (Eint k1 = 0; k1 < sd.r2; ++k1) {
          const Eint ck = ck_lo + k1;
          if (ck < 0 || ck >= sd.gd2)
            continue;
          const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
          const Eint kp = (sd.pts_i2 + k * sd.r2 + k1) / sd.r2;
          for (Eint j1 = 0; j1 < sd.r1; ++j1) {
            const Eint cj = cj_lo + j1;
            if (cj < 0 || cj >= sd.gd1)
              continue;
            const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
            const Eint jp = (sd.pts_i1 + j * sd.r1 + j1) / sd.r1;
            const std::size_t row =
                static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
            for (Eint i1 = 0; i1 < sd.r0; ++i1) {
              const Eint ci = ci_lo + i1;
              if (ci < 0 || ci >= sd.gd0)
                continue;
              if (kj_in && ci >= sd.gs0 && ci <= sd.ge0)
                continue;
              const Eint ip = (sd.pts_i0 + i * sd.r0 + i1) / sd.r0;
              dst_f[row + static_cast<std::size_t>(ci)] =
                  parent[static_cast<std::size_t>(kp) * pplane + static_cast<std::size_t>(jp) * p0 +
                         static_cast<std::size_t>(ip)];
            }
          }
        }
      }
    });
  }

  /* Launch 4: fused conservative /= rho and DualEnergyFormalism restore on ghost shell only. */
  if (any_post_pass && max_n_shell > 0) {
    enzo::exec::parallel_for_1d(nb * max_n_shell, pol, [=](Eint w) {
      const Eint s = w / max_n_shell;
      const InterpSubDesc &sd = d_subs[s];
      if (!sd.conservative_interp && !sd.dual_energy) {
        return;
      }
      const Eint sh = w - s * max_n_shell;
      if (sh >= sd.n_shell) {
        return;
      }
      const Eint nz_lo = sd.gs2;
      const Eint nz_hi = sd.gd2 - 1 - sd.ge2;
      const Eint nz_mid = sd.ge2 - sd.gs2 + 1;
      const Eint ny_lo = sd.gs1;
      const Eint ny_hi = sd.gd1 - 1 - sd.ge1;
      const Eint ny_mid = sd.ge1 - sd.gs1 + 1;
      const Eint nx_lo = sd.gs0;
      const Eint n_z = (nz_lo + nz_hi) * sd.gplane;
      const Eint n_y = (ny_lo + ny_hi) * sd.gd0 * nz_mid;

      Eint ci = 0;
      Eint cj = 0;
      Eint ck = 0;
      if (sh < n_z) {
        const Eint kz = sh / sd.gplane;
        const Eint rem = sh - kz * sd.gplane;
        cj = rem / sd.gd0;
        ci = rem - cj * sd.gd0;
        ck = (kz < nz_lo) ? kz : (sd.ge2 + 1 + (kz - nz_lo));
      } else if (sh < n_z + n_y) {
        const Eint r = sh - n_z;
        const Eint slab_y = sd.gd0 * nz_mid;
        const Eint jy = r / slab_y;
        const Eint rem = r - jy * slab_y;
        const Eint kk = rem / sd.gd0;
        ci = rem - kk * sd.gd0;
        ck = sd.gs2 + kk;
        cj = (jy < ny_lo) ? jy : (sd.ge1 + 1 + (jy - ny_lo));
      } else {
        const Eint r = sh - n_z - n_y;
        const Eint slab_x = ny_mid * nz_mid;
        const Eint ix = r / slab_x;
        const Eint rem = r - ix * slab_x;
        const Eint kk = rem / ny_mid;
        const Eint jj = rem - kk * ny_mid;
        ck = sd.gs2 + kk;
        cj = sd.gs1 + jj;
        ci = (ix < nx_lo) ? ix : (sd.ge0 + 1 + (ix - nx_lo));
      }

      const std::size_t cidx = (static_cast<std::size_t>(ck) * static_cast<std::size_t>(sd.gd1) +
                                static_cast<std::size_t>(cj)) *
                                   static_cast<std::size_t>(sd.gd0) +
                               static_cast<std::size_t>(ci);
      const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);

      if (sd.conservative_interp && sd.dens_f >= 0) {
        const Real rho_g = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cstr + cidx];
        for (Eint f = 0; f < sd.nbf; ++f) {
          if (d_metas[sd.meta_off + f].is_conservative) {
            sd.d_child[static_cast<std::size_t>(f) * cstr + cidx] /= rho_g;
          }
        }
      }
      if (sd.dual_energy) {
        const bool use_mhd_rk = (sd.use_mhd_rk != 0);
        const Real rho = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cstr + cidx];
        const Real ge = sd.d_child[static_cast<std::size_t>(sd.ge_f) * cstr + cidx];
        const Real vx = sd.d_child[static_cast<std::size_t>(sd.v1_f) * cstr + cidx];
        const Real vy = sd.d_child[static_cast<std::size_t>(sd.v2_f) * cstr + cidx];
        const Real vz = sd.d_child[static_cast<std::size_t>(sd.v3_f) * cstr + cidx];
        const Real bx =
            use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b1_f) * cstr + cidx] : Real(0.0);
        const Real by =
            use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b2_f) * cstr + cidx] : Real(0.0);
        const Real bz =
            use_mhd_rk ? sd.d_child[static_cast<std::size_t>(sd.b3_f) * cstr + cidx] : Real(0.0);
        sd.d_child[static_cast<std::size_t>(sd.te_f) * cstr + cidx] =
            enzo::eos::restore_total_energy(ge, rho, vx, vy, vz, bx, by, bz, 3, use_mhd_rk);
      }
    });
  }

  if (enzo::target::unified_memory_compiled()) {
    h_err = *d_err;
  } else {
    enzo::device_pool::memcpy_d2h(&h_err, d_err, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  enzo::device_pool::free_device_slab(d_scratch, scratch_bytes);
  }
  for (std::size_t k = 0; k < temp_recv_allocs.size(); ++k) {
    enzo::device_pool::free_device_slab(temp_recv_allocs[k], temp_recv_bytes[k]);
  }

  if (h_err != 0) {
    ENZO_VFAIL("P{}: Device error ({}) interpolating boundary for Grid ID {}.\n", MyProcessorNumber,
               h_err, inputs[0].child->GetGridID())
  }

  for (Eint s = 0; s < nsub; ++s) {
    grid *child = inputs[s].child;
#ifdef TRANSFER
    grid *parent = inputs[s].parent;
    if (child->AccelerationHack == FALSE) {
      if (parent->ReturnRTFieldsDirty() || parent->RadiationPresent() ||
          MyProcessorNumber != parent->ReturnProcessorNumber())
        child->MarkRTFieldsDirty();
      if (parent->ReturnKdissH2IDirty() || MyProcessorNumber != parent->ReturnProcessorNumber())
        child->MarkKdissH2IDirty();
    }
#endif
    child->DebugCheck("InterpolateBoundaryFromParent (after)");
  }
  return SUCCESS;
}

}  // namespace

Eint grid::InterpolateBoundaryFromParentBatch(HierarchyEntry *Grids[], const Eint *local_indices,
                                              Eint count) {
  if (count <= 0 || Grids == NULL || local_indices == NULL) {
    return SUCCESS;
  }
  if (!enzo::target::gpu_active() || UseMHDCT) {
    for (Eint idx = 0; idx < count; ++idx) {
      const Eint g1 = local_indices[idx];
      if (Grids[g1]->GridData->InterpolateBoundaryFromParent(Grids[g1]->ParentGrid->GridData) ==
          FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  std::vector<InterpPrepInput> batch_inputs;
  batch_inputs.reserve(static_cast<std::size_t>(count));

  for (Eint idx = 0; idx < count; ++idx) {
    const Eint g1 = local_indices[idx];
    grid *child = Grids[g1]->GridData;
    grid *parent = Grids[g1]->ParentGrid->GridData;
    if (child->CommunicationMethodShouldExit(parent)) {
      continue;
    }
    if (child->NumberOfBaryonFields <= 0 || child->ProcessorNumber != MyProcessorNumber ||
        parent->ProcessorNumber != MyProcessorNumber) {
      if (child->InterpolateBoundaryFromParent(parent) == FAIL) {
        return FAIL;
      }
      continue;
    }

    InterpPrepInput prep{};
    prep.child = child;
    prep.parent = parent;
    prep.direct_recv_buf = NULL;
    parent->ComputeRefinementFactors(child, prep.Refinement);

    if (child->AccelerationHack != TRUE) {
      if ((prep.densfield = FindField(Density, child->FieldType, child->NumberOfBaryonFields)) <
          0) {
        ENZO_FAIL("No density field!\n");
      }
    }

    if (InterpolationMethod == SecondOrderB) {
      for (Eint f = 0; f < child->NumberOfBaryonFields; ++f) {
        prep.SecondOrderBFlag[f] = 2;
      }
    }
    if (HydroMethod == Zeus_Hydro) {
      for (Eint f = 0; f < child->NumberOfBaryonFields; ++f) {
        if ((child->FieldType[f] >= Velocity1 && child->FieldType[f] <= Velocity3) ||
            (child->FieldType[f] >= Acceleration0 && child->FieldType[f] <= Acceleration2)) {
          prep.SecondOrderBFlag[f] = child->FieldType[f] - Velocity1 + 1;
        } else {
          prep.SecondOrderBFlag[f] = 0;
        }
      }
    }

    if (!check_subgrid_gpu_eligible(child->GridRank, child->NumberOfBaryonFields,
                                    child->AccelerationHack, parent->AccelerationHack,
                                    child->FieldType, prep.SecondOrderBFlag)) {
      if (child->InterpolateBoundaryFromParent(parent) == FAIL) {
        return FAIL;
      }
      continue;
    }

    prep.nbf = child->NumberOfBaryonFields;
    const bool same_time = (child->Time == parent->Time);
    for (Eint f = 0; f < child->NumberOfBaryonFields; ++f) {
      prep.FieldTypes[f] = child->FieldType[f];
      const bool hn = (parent->BaryonField[f] != NULL);
      const bool ho = same_time ? hn : (parent->OldBaryonField[f] != NULL);
      prep.has_new[f] = hn ? 1 : 0;
      prep.has_old[f] = ho ? 1 : 0;
    }

    prep.coef1 = Real(0.0);
    prep.coef2 = Real(1.0);
    if (child->Time != parent->Time) {
      if (parent->Time <= parent->OldTime) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      prep.coef1 = enzo::max((parent->Time - child->Time) / (parent->Time - parent->OldTime), 0.0);
      prep.coef2 = (Real(1.0) - prep.coef1);
    }

    Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION], TempDim[MAX_DIMENSION];
    prep.ParentTempSize = 1;
    prep.WorkSize = 1;
    for (Eint dim = 0; dim < child->GridRank; ++dim) {
      StartIndex[dim] = enzo::nint((child->CellLeftEdge[dim][0] - parent->CellLeftEdge[dim][0]) /
                                   child->CellWidth[dim][0]);
      EndIndex[dim] = enzo::nint((child->CellLeftEdge[dim][child->GridDimension[dim] - 1] +
                                  child->CellWidth[dim][child->GridDimension[dim] - 1] -
                                  parent->CellLeftEdge[dim][0]) /
                                 child->CellWidth[dim][0]) -
                      1;
      prep.Offset[dim] =
          StartIndex[dim] - Eint(StartIndex[dim] / prep.Refinement[dim]) * prep.Refinement[dim];
      StartIndex[dim] = Eint(StartIndex[dim] / prep.Refinement[dim]) * prep.Refinement[dim];
      EndIndex[dim] = (Eint(EndIndex[dim] / prep.Refinement[dim]) + 1) * prep.Refinement[dim] - 1;
      prep.ParentStartIndex[dim] = StartIndex[dim] / prep.Refinement[dim];
      prep.ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / prep.Refinement[dim];
      prep.ParentDim[dim] = parent->GridDimension[dim];
      prep.ParentTempStartIndex[dim] = prep.Refinement[dim];
      prep.ParentTempEndIndex[dim] = prep.Refinement[dim] * (prep.ParentTempDim[dim] + 1) - 1;
      prep.ParentStartIndex[dim] -= 1;
      prep.ParentTempDim[dim] += 2;
      if (prep.ParentStartIndex[dim] < 0 ||
          prep.ParentStartIndex[dim] + prep.ParentTempDim[dim] > parent->GridDimension[dim]) {
        ENZO_VFAIL(
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, prep.ParentStartIndex[dim], prep.ParentTempDim[dim], parent->GridDimension[dim])
      }
      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;
      prep.ParentTempSize *= prep.ParentTempDim[dim];
      prep.WorkSize *= (TempDim[dim] / prep.Refinement[dim] + 1);
    }
    batch_inputs.push_back(prep);
  }

  if (!batch_inputs.empty()) {
    return run_interp_boundary_batch_gpu(batch_inputs.data(),
                                         static_cast<Eint>(batch_inputs.size()));
  }
  return SUCCESS;
}
Eint grid::InterpolateBoundaryFromParent(grid *ParentGrid) {
  /* Return if this doesn't involve us. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* declarations */

  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  Eint ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Eint ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  Eint ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  Eint ParentDim[MAX_DIMENSION];
  Eint ParentTempSize, WorkSize, TempSize, One = 1, Zero = 0;
  Eint i, j, k, dim, field, fieldindex, tempindex, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    Eint densfield = -1;

    if (AccelerationHack != TRUE) {  //this code is also used to set the acceleration field.
      if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
        ENZO_FAIL("No density field!\n");
      }
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    // Which interpolation method for AccelerationHack?

    Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];

    for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
      SecondOrderBFlag[i] = 0;
    }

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
        if ((FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3) ||
            (FieldType[field] >= Acceleration0 && FieldType[field] <= Acceleration2)) {
          SecondOrderBFlag[field] = FieldType[field] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[field] = 0;
        }
      }
    }

    /* Compute coefficient factors for linear interpolation in time.
       Note: interp = coef1*Old + coef2*New. */

    Real coef1 = 0, coef2 = 1;
    if (Time != ParentGrid->Time) {
      if (ParentGrid->Time <= ParentGrid->OldTime) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      coef1 = enzo::max((ParentGrid->Time - Time) / (ParentGrid->Time - ParentGrid->OldTime), 0.0);
      coef2 = (1.0 - coef1);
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

    ParentTempSize = 1;
    TempSize = 1;
    WorkSize = 1;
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
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, ParentStartIndex[dim], ParentTempDim[dim], ParentGrid->GridDimension[dim])
      }

      /* Compute the dimensions of the current grid temporary field. */

      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

      /* Compute size of current grid (in floats) for the temp fields. */

      ParentTempSize *= ParentTempDim[dim];
      TempSize *= TempDim[dim];
      WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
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

    /* If posting a receive, then record details of call. */

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ParentGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 1;
    }
#endif /* USE_MPI */

    /* Copy data from other processor if needed (modify ParentDim and
       ParentStartIndex to reflect the fact that we are only coping part of
       the grid. */

    Real *direct_recv_buf = NULL;
    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      Eint NewOrOld = (Time == ParentGrid->Time) ? NEW_ONLY : NEW_AND_OLD;
#ifdef USE_MPI
      if (!UseMHDCT && CommunicationDirection == COMMUNICATION_RECEIVE) {
        direct_recv_buf = CommunicationReceiveBuffer[CommunicationReceiveIndex];
        CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
      } else
#endif
      {
        ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NewOrOld,
                                            ParentStartIndex, ParentTempDim);
        if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
            CommunicationDirection == COMMUNICATION_SEND)
          return SUCCESS;
      }
      for (dim = 0; dim < GridRank; dim++) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    }

    /* Return if this is not our concern. */

    if (ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    if (check_subgrid_gpu_eligible(GridRank, NumberOfBaryonFields, AccelerationHack,
                                   ParentGrid->AccelerationHack, FieldType, SecondOrderBFlag)) {
      InterpPrepInput prep{};
      prep.child = this;
      prep.parent = ParentGrid;
      prep.direct_recv_buf = direct_recv_buf;
      for (dim = 0; dim < MAX_DIMENSION; ++dim) {
        prep.ParentStartIndex[dim] = ParentStartIndex[dim];
        prep.ParentTempStartIndex[dim] = ParentTempStartIndex[dim];
        prep.ParentTempEndIndex[dim] = ParentTempEndIndex[dim];
        prep.ParentTempDim[dim] = ParentTempDim[dim];
        prep.ParentDim[dim] = ParentDim[dim];
        prep.Refinement[dim] = Refinement[dim];
        prep.Offset[dim] = Offset[dim];
      }
      prep.ParentTempSize = ParentTempSize;
      prep.WorkSize = WorkSize;
      prep.densfield = densfield;
      prep.nbf = NumberOfBaryonFields;
      prep.coef1 = coef1;
      prep.coef2 = coef2;
      const bool same_time = (Time == ParentGrid->Time);
      for (Eint f = 0; f < NumberOfBaryonFields; ++f) {
        prep.FieldTypes[f] = FieldType[f];
        prep.SecondOrderBFlag[f] = SecondOrderBFlag[f];
        const bool hn = (direct_recv_buf != NULL) || (ParentGrid->BaryonField[f] != NULL);
        const bool ho =
            same_time ? hn : ((direct_recv_buf != NULL) || (ParentGrid->OldBaryonField[f] != NULL));
        prep.has_new[f] = hn ? 1 : 0;
        prep.has_old[f] = ho ? 1 : 0;
      }
      const Eint ret = run_interp_boundary_batch_gpu(&prep, 1);
      delete[] direct_recv_buf;
      return ret;
    }

    if (enzo::target::gpu_active()) {
      if (AccelerationHack == FALSE && ParentGrid->AccelerationHack == FALSE) {
        if (direct_recv_buf == NULL && ParentGrid->ProcessorNumber == MyProcessorNumber) {
          const std::uint32_t pmask = (Time == ParentGrid->Time)
                                          ? enzo::target::kBaryons
                                          : (enzo::target::kBaryons | enzo::target::kOldBaryons);
          ParentGrid->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      } else {
        if (direct_recv_buf == NULL && ParentGrid->ProcessorNumber == MyProcessorNumber) {
          const std::uint32_t pmask = (Time == ParentGrid->Time)
                                          ? enzo::target::kAccel
                                          : (enzo::target::kAccel | enzo::target::kOldAccel);
          ParentGrid->RequireOnHost(pmask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      }
    }

    /* Reusable thread-local scratch space (eliminating tens of thousands of
       per-call heap allocations and zero-fill memsets). */

    thread_local std::vector<Real> ibfp_temp_field;
    thread_local std::vector<Real> ibfp_temp_dens;
    thread_local std::vector<Real> ibfp_work;
    thread_local std::vector<Real> ibfp_parent_temp;
    const std::size_t u_temp = static_cast<std::size_t>(TempSize);
    const std::size_t u_work = static_cast<std::size_t>(WorkSize);
    const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
    const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(NumberOfBaryonFields);
    if (ibfp_temp_field.size() < u_temp)
      ibfp_temp_field.resize(u_temp);
    if (ibfp_temp_dens.size() < u_temp)
      ibfp_temp_dens.resize(u_temp);
    if (ibfp_work.size() < u_work)
      ibfp_work.resize(u_work);
    if (ibfp_parent_temp.size() < u_all_ptemp)
      ibfp_parent_temp.resize(u_all_ptemp);
    TemporaryField = ibfp_temp_field.data();
    TemporaryDensityField = ibfp_temp_dens.data();
    Work = ibfp_work.data();
    for (field = 0; field < NumberOfBaryonFields; field++)
      ParentTemp[field] = ibfp_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;

    /* Copy just the required section from the parent fields to the temp
       space, doing the linear interpolation in time as we do it. */

    const int inner_nt = enzo_omp::inner_threads();
    const bool parallel_fields = (inner_nt > 1 && NumberOfBaryonFields > 1 && TempSize >= 32768);
    Eint failed_field = -1;
    interpolation_type DensInterpolationMethod = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro && AccelerationHack != TRUE)
      DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
    {
      /* Step 1: combine3d for every field in parallel. */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (Eint f = 0; f < NumberOfBaryonFields; f++) {
        Eint VelocityShiftFlag = 0;
        Real *ParentNew = (direct_recv_buf != NULL) ? &direct_recv_buf[f * ParentTempSize]
                                                    : ParentGrid->BaryonField[f];
        Real *ParentOld =
            (direct_recv_buf != NULL)
                ? ((Time == ParentGrid->Time)
                       ? ParentNew
                       : &direct_recv_buf[(NumberOfBaryonFields + f) * ParentTempSize])
                : ((Time == ParentGrid->Time) ? ParentGrid->BaryonField[f]
                                              : ParentGrid->OldBaryonField[f]);

        if (ParentOld != NULL && ParentNew != NULL) {
          FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentNew, &coef2, ParentTemp[f], ParentDim,
                                  ParentDim + 1, ParentDim + 2, ParentTempDim, ParentTempDim + 1,
                                  ParentTempDim + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                  ParentStartIndex + 1, ParentStartIndex + 2, &VelocityShiftFlag,
                                  Refinement);
        } else {
          std::fill_n(ParentTemp[f], u_ptemp, Real(0));
        }
      }

      /* Step 2: multiply non-density ParentTemp fields by ParentTemp[densfield] in parallel. */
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

      /* Step 3: interpolate density field on one thread (must precede div3d on other fields). */
      if (AccelerationHack != TRUE) {
#ifdef _OPENMP
#pragma omp single
#endif
        {
          FORTRAN_NAME(interpolate)(
              &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
              ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
              &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
        }
      }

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
          if (HydroMethod == Zeus_Hydro)
            LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
          if (FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
            LocalInterpMethod = FirstOrderA;
            if (FieldType[f] == RaySegments)
              continue;
          }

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
#pragma omp critical(interp_boundary_err)
#endif
              {
                if (failed_field < 0 || f < failed_field)
                  failed_field = f;
              }
              continue;
            }
          }

          if (ConservativeInterpolation)
            if (MakeFieldConservative(FieldType[f]))
              FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                                  &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                                  &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);

          Real *LocalFieldPtr = (FieldType[f] == Density) ? TemporaryDensityField : LocalTempField;

          /* Copy needed portion of temp field to current grid. */

          /* a) j/k slices. */

          for (Eint kk = 0; kk < GridDimension[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridStartIndex[0]; ii++)
                BaryonField[f][fidx + ii] = LocalFieldPtr[tidx + ii];
              for (Eint ii = GridEndIndex[0] + 1; ii < GridDimension[0]; ii++)
                BaryonField[f][fidx + ii] = LocalFieldPtr[tidx + ii];
            }

          /* b) k/i slices. */

          for (Eint jj = 0; jj < GridStartIndex[1]; jj++)
            for (Eint kk = 0; kk < GridDimension[2]; kk++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
          for (Eint jj = GridEndIndex[1] + 1; jj < GridDimension[1]; jj++)
            for (Eint kk = 0; kk < GridDimension[2]; kk++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }

          /* c) i/j slices. */

          for (Eint kk = 0; kk < GridStartIndex[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
          for (Eint kk = GridEndIndex[2] + 1; kk < GridDimension[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
        }  // end loop over fields
      }
    }
    delete[] direct_recv_buf;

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
      ENZO_FAIL("");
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
      ENZO_FAIL("");
    }

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields.
       This is necessary because the interpolation introduces small
       descrepancies between the two fields which are normally kept in sync. */

#ifdef SAB
    if (AccelerationHack != TRUE)
#endif
      if (DualEnergyFormalism)
        if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
          ENZO_FAIL("Error in grid->RestoreEnergyConsisitency.\n");
        }

    if (UseMHDCT == TRUE) {
      Real *MHDChildTemp[3], *dummy = new Real;
      ;

      Eint MHDParentTempDims[3][3], MHDChildTempDims[3][3], MHDParentDims[3][3];

      Eint MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1};

      *dummy = 1;

      //These get saved for the call to CID
      ParentDx = ParentGrid->CellWidth[0][0];
      ParentDy = ParentGrid->CellWidth[1][0];
      ParentDz = ParentGrid->CellWidth[2][0];

      //
      // the field loop
      //

      for (field = 0; field < 3; field++) {
        for (dim = 0; dim < 3; dim++) {
          //Also saved for CID
          MHDParentTempPermanent[dim] = ParentTempDim[dim];
          MHDRefinementFactors[dim] = Refinement[dim];

          //Dimension of parent.  If it's off processor, it's only the dimension of the relevant
          //region.
          MHDParentDims[field][dim] = ParentDim[dim] + MHDAdd[field][dim];

          //Dimension of relevant region.
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];

          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }

        if (MHDParentTemp[field] != NULL)
          delete MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = -10000000.0;

        Real *ParentOld = ParentGrid->OldMagneticField[field];

        if (Time == ParentGrid->Time)
          ParentOld = ParentGrid->MagneticField[field];

        //Linear combination in time of the parent grid.

        FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentGrid->MagneticField[field], &coef2,
                                MHDParentTemp[field], MHDParentDims[field],
                                MHDParentDims[field] + 1, MHDParentDims[field] + 2,
                                MHDParentTempDims[field], MHDParentTempDims[field] + 1,
                                MHDParentTempDims[field] + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                ParentStartIndex + 1, ParentStartIndex + 2, &Zero, &Zero);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 0 == 1)
          enzo::print(stderr, "Parent StartIndex {} {} {} \n", ParentStartIndex[0],
                      ParentStartIndex[1], ParentStartIndex[2]);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 1 == 0)
          for (k = 0; k < MHDParentTempDims[field][2]; k++)
            for (j = 0; j < MHDParentTempDims[field][1]; j++)
              for (i = 0; i < MHDParentTempDims[field][0]; i++) {
                Eint index =
                    i + MHDParentTempDims[field][0] * (j + MHDParentTempDims[field][1] * k);
                enzo::print(stderr, "MHD: ({},{},{},{}) {:f}*{:f} + {:f}*{:f} = {:f}\n", field, i,
                            j, k, coef1, ParentOld[index], coef2,
                            ParentGrid->MagneticField[field][index], MHDParentTemp[field][index]);
              }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      MHD_ProlongAllocate(TempDim);
      Eint Step = 1;
      Eint mhd_interpolate_face = 0;

      //FILL
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz,
          DxyBz, DBxFlag, DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      Step = 2;

      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz,
          DxyBz, DBxFlag, DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      for (field = 0; field < 3; field++) {
        for (k = 0; k < MHDChildTempDims[field][2]; k++)
          for (j = 0; j < MHDChildTempDims[field][1]; j++)
            for (i = 0; i < MHDChildTempDims[field][0]; i++) {
              tempindex = ((i) + (j)*MHDChildTempDims[field][0] +
                           (k)*MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);

              //      if(  MHDChildTemp[field][tempindex] !=  MHDChildTemp[field][tempindex] ){
              //
              //	fprintf(stderr,"Error: Bad Child Temp. %" ISYM" (%" ISYM",%" ISYM",%" ISYM")\n",
              //		field,i,j,k);
              //      }

            }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      for (field = 0; field < 3; field++) {
        // i faces
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++) {
            tempindex = ((0 + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                         (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
            fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0];
            for (i = 0; i < MHDStartIndex[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }
            for (i = MHDEndIndex[field][0] + 1; i < MagneticDims[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }

          }  //i faces

        // Left j face

        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MHDStartIndex[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //left j face (i loop)

        // Right j face
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = MHDEndIndex[field][1] + 1; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //right j face (i loop)

        // Left k face

        for (k = 0; k < MHDStartIndex[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  // left k face ( i loop)

        // right k face

        for (k = MHDEndIndex[field][2] + 1; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;

              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];
              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }  // right k face ( i loop)
      }  //field

      for (field = 0; field < 3; field++) {
        delete MHDParentTemp[field];
        MHDParentTemp[field] = NULL;
        delete MHDChildTemp[field];

        if (ParentGrid->ProcessorNumber != MyProcessorNumber) {
          ParentGrid->FreeMagneticFieldSlot(field);
          ParentGrid->FreeOldMagneticFieldSlot(field);
          ParentGrid->FreeElectricFieldSlot(field);
        }  //ParentProc
      }  //field
      this->MHD_ProlongFree();
    }  //UseMHDCT
  }  // end: if (NumberOfBaryonFields > 0)

#ifdef TRANSFER
  if (ParentGrid->ReturnRTFieldsDirty() || ParentGrid->RadiationPresent() ||
      MyProcessorNumber != ParentGrid->ProcessorNumber)
    this->MarkRTFieldsDirty();
  if (ParentGrid->ReturnKdissH2IDirty() || MyProcessorNumber != ParentGrid->ProcessorNumber)
    this->MarkKdissH2IDirty();
#endif

  this->DebugCheck("InterpolateBoundaryFromParent (after)");

  /* Clean up if we have transfered data into ParentGrid. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && !UseMHDCT))
    ParentGrid->DeleteAllFields();

  return SUCCESS;
}
