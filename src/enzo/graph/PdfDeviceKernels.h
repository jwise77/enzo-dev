/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU GRAVITY MASS FIELD & ZERO-SLAB KERNELS
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device item helpers shared
/    verbatim between:
/      - `PrepareDensityFieldDevice.C` / `EnzoDevicePool.C` (OpenMP/CPU)
/      - `EnzoGraphKernels_SBC_Impl.h` (CUDA / HIP / Level Zero blobs)
/
************************************************************************/

#ifndef ENZO_GRAPH_PDF_DEVICE_KERNELS_H_
#define ENZO_GRAPH_PDF_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::pdf {

struct ZeroSlabDesc {
  void *ptr;
  std::size_t bytes;
  std::size_t word_offset;
  std::size_t n_words;
};

struct Pgm1Desc {
  Real *d_dst;
  const Real *d_src;
  int gdim0, gdim1, gdim2, gplane, total;
  int pdim0, pdim1;
  int ex0, ex1, ex2;
  int ex0_hi, ex1_hi, ex2_hi;
  int po0, po1, po2;
  int r0, r1, r2;
  Real comov_off;
  int copy_parent;
};

struct SubCoverBox {
  int lo0, hi0;
  int lo1, hi1;
  int lo2, hi2;
  int max_hi2_prefix;
};

struct BaryDepBaseGeom {
  const Real *d_rho;
  Real *d_gmf;
  int sdim0, sdim1;
  int ss0, ss1, ss2;
  int nx, ny, nz, aplane, nact;
  int gdim0, gdim1;
  int go0, go1, go2;
  int rdim0, rdim1, rdim2;
  Real start1, start2, start3;
  Real fact1, fact2, fact3;
  Real weight;
  int box_start, box_end;
};

struct BaryDepDesc {
  BaryDepBaseGeom g;
  const Real *d_rho_old;
  int is_self_simple;
  int use_old;
};

struct GravOverlapBoxDesc {
  Real *d_dst;
  const Real *d_src;
  int td0, td1;
  int od0, od1;
  int s0, s1, s2;
  int so0, so1, so2;
  int d0, d1, d2, plane, total;
};

struct ComovSubDesc {
  Real *d_gmf;
  int size;
};

struct PotProlongDesc {
  Real *d_dst;
  const Real *d_src;
  int ddim0, ddim1, dplane, size;
  int sdim0, sdim1, sdim2, sstride;
  int start0, start1, start2;
  Real fact0, fact1, fact2;
};

struct FluxAddDesc {
  Real *d_dst;
  const Real *d_src;
  int nelems;
};

struct D2DCopyDesc {
  Real *dst;
  const Real *src;
  std::size_t count;
};

struct ComovingFastGridDesc {
  Real *d_b;
  std::size_t fs;
  int ncells;
  Real efac;
  Real vfac;
  Real crfac;
  int rank;
  int te, ge, v1, v2, v3, cr;
};

ENZO_BEGIN_DECLARE_TARGET

ENZO_HD inline void pdf_atomic_add(Real *dst, Real val) noexcept {
#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
  if constexpr (sizeof(Real) == 4) {
    auto *ap = reinterpret_cast<volatile global atomic_uint *>(to_global(dst));
    std::uint32_t expected = atomic_load_explicit(ap, memory_order_relaxed);
    for (;;) {
      const float next_f = as_float(expected) + static_cast<float>(val);
      const std::uint32_t desired = as_uint(next_f);
      if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                                memory_order_relaxed)) {
        break;
      }
    }
  } else {
    auto *ap = reinterpret_cast<volatile global atomic_ulong *>(to_global(dst));
    std::uint64_t expected = atomic_load_explicit(ap, memory_order_relaxed);
    for (;;) {
      const double next_d = as_double(expected) + static_cast<double>(val);
      const std::uint64_t desired = as_ulong(next_d);
      if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                                memory_order_relaxed)) {
        break;
      }
    }
  }
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicAdd(dst, val);
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
  *dst += val;
#endif
}

ENZO_HD inline bool is_cell_covered_by_subbox(int ci, int cj, int ck, int box_start, int box_end,
                                              const SubCoverBox *d_bx) noexcept {
  const int n = box_end - box_start;
  if (n <= 0) {
    return false;
  }
  if (n <= 8) {
    for (int b = box_start; b < box_end; ++b) {
      const SubCoverBox sb = d_bx[b];
      if (ci >= sb.lo0 && ci <= sb.hi0 && cj >= sb.lo1 && cj <= sb.hi1 && ck >= sb.lo2 &&
          ck <= sb.hi2) {
        return true;
      }
    }
    return false;
  }
  int lo = box_start;
  int hi = box_end;
  while (lo < hi) {
    const int mid = lo + ((hi - lo) >> 1);
    if (d_bx[mid].lo2 <= ck) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  for (int b = lo - 1; b >= box_start; --b) {
    const SubCoverBox sb = d_bx[b];
    if (sb.max_hi2_prefix < ck) {
      break;
    }
    if (ck <= sb.hi2 && cj >= sb.lo1 && cj <= sb.hi1 && ci >= sb.lo0 && ci <= sb.hi0) {
      return true;
    }
  }
  return false;
}

ENZO_HD inline void zero_slabs_batch_item(const ZeroSlabDesc *d_descs, const std::size_t *d_offs,
                                          std::size_t n_slabs, std::size_t w) noexcept {
  std::size_t lo = 0;
  std::size_t hi = n_slabs;
  while (lo + 1 < hi) {
    const std::size_t mid = lo + ((hi - lo) >> 1);
    if (d_offs[mid] <= w) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  const ZeroSlabDesc sd = d_descs[lo];
  const std::size_t local = w - sd.word_offset;
  auto *raw = static_cast<unsigned char *>(sd.ptr);
  if (sd.n_words > 0) {
    if (local < sd.n_words) {
      reinterpret_cast<std::uint64_t *>(raw)[local] = 0ULL;
    } else {
      for (std::size_t b = sd.n_words * sizeof(std::uint64_t); b < sd.bytes; ++b) {
        raw[b] = 0U;
      }
    }
  } else if ((reinterpret_cast<std::uintptr_t>(raw) & 7u) == 0) {
    for (std::size_t b = 0; b < sd.bytes; ++b) {
      raw[b] = 0U;
    }
  } else {
    raw[local] = 0U;
  }
}

ENZO_HD inline void pgm1_item(const Pgm1Desc *d_descs, std::int32_t desc_idx,
                              std::int32_t idx_i32) noexcept {
  const Pgm1Desc d = d_descs[desc_idx];
  const int idx = static_cast<int>(idx_i32);
  if (idx >= d.total) {
    return;
  }
  if (!d.copy_parent) {
    d.d_dst[idx] = Real(0.0);
    return;
  }
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(idx, d.gdim0, d.gplane, i, j, k);
  if (k >= d.ex2 && k < d.ex2_hi && j >= d.ex1 && j < d.ex1_hi && i >= d.ex0 && i < d.ex0_hi) {
    d.d_dst[idx] = Real(0.0);
  } else {
    const int kp = (k + d.po2) / d.r2;
    const int jp = (j + d.po1) / d.r1;
    const int ip = (i + d.po0) / d.r0;
    const std::size_t pidx = enzo::geo::grid_offset_3d(ip, jp, kp, d.pdim0, d.pdim1);
    d.d_dst[idx] = d.d_src[pidx] + d.comov_off;
  }
}

ENZO_HD inline void pot_prolong_item(const PotProlongDesc *d_descs, std::int32_t desc_idx,
                                     std::int32_t idx_i32) noexcept {
  const PotProlongDesc pd = d_descs[desc_idx];
  const int idx = static_cast<int>(idx_i32);
  if (idx >= pd.size) {
    return;
  }
  int i0 = 0, j0 = 0, k0 = 0;
  enzo::geo::unflatten_3d_plane(idx, pd.ddim0, pd.dplane, i0, j0, k0);
  pd.d_dst[idx] = enzo::prolong::prolong_potential_cell_3d(
      pd.d_src, pd.sdim0, pd.sdim1, pd.sdim2, static_cast<std::size_t>(pd.sstride), pd.start0,
      pd.start1, pd.start2, pd.fact0, pd.fact1, pd.fact2, i0 + 1, j0 + 1, k0 + 1);
}

template <bool Overwrite>
ENZO_HD inline void overlap_box_item(const GravOverlapBoxDesc *d_ov, std::int32_t desc_idx,
                                     std::int32_t idx_i32) noexcept {
  const GravOverlapBoxDesc bd = d_ov[desc_idx];
  const int idx = static_cast<int>(idx_i32);
  if (idx >= bd.total) {
    return;
  }
  int ii = 0, jj = 0, kk = 0;
  enzo::geo::unflatten_3d_plane(idx, bd.d0, bd.plane, ii, jj, kk);
  const std::size_t tidx =
      enzo::geo::grid_offset_3d(ii + bd.s0, jj + bd.s1, kk + bd.s2, bd.td0, bd.td1);
  const std::size_t oidx =
      enzo::geo::grid_offset_3d(ii + bd.so0, jj + bd.so1, kk + bd.so2, bd.od0, bd.od1);
  if constexpr (Overwrite) {
    bd.d_dst[tidx] = bd.d_src[oidx];
  } else {
    const Real val = bd.d_src[oidx];
    if (val != Real(0.0)) {
      pdf_atomic_add(&bd.d_dst[tidx], val);
    }
  }
}

ENZO_HD inline void baryon_dep_item(const BaryDepDesc *d_bd, const SubCoverBox *d_bx,
                                    std::int32_t desc_idx, std::int32_t aidx_i32) noexcept {
  const BaryDepDesc bd = d_bd[desc_idx];
  const BaryDepBaseGeom bg = bd.g;
  const int aidx = static_cast<int>(aidx_i32);
  if (aidx >= bg.nact) {
    return;
  }
  int ii = 0, jj = 0, kk = 0;
  enzo::geo::unflatten_3d_plane(aidx, bg.nx, bg.aplane, ii, jj, kk);
  const int ci = bg.ss0 + ii;
  const int cj = bg.ss1 + jj;
  const int ck = bg.ss2 + kk;
  if (is_cell_covered_by_subbox(ci, cj, ck, bg.box_start, bg.box_end, d_bx)) {
    return;
  }
  const std::size_t sidx = enzo::geo::grid_offset_3d(ci, cj, ck, bg.sdim0, bg.sdim1);
  const Real rho_v =
      bd.use_old ? (Real(0.5) * (bg.d_rho[sidx] + bd.d_rho_old[sidx])) : bg.d_rho[sidx];
  if (bd.is_self_simple) {
    const std::size_t gidx =
        enzo::geo::grid_offset_3d(bg.go0 + ii, bg.go1 + jj, bg.go2 + kk, bg.gdim0, bg.gdim1);
    pdf_atomic_add(&bg.d_gmf[gidx], rho_v);
  } else {
    int i1 = static_cast<int>((bg.start1 + static_cast<Real>(ci + 1) - Real(0.5)) * bg.fact1);
    int j1 = static_cast<int>((bg.start2 + static_cast<Real>(cj + 1) - Real(0.5)) * bg.fact2);
    int k1 = static_cast<int>((bg.start3 + static_cast<Real>(ck + 1) - Real(0.5)) * bg.fact3);
    if (i1 < 0) i1 = 0;
    if (i1 >= bg.rdim0) i1 = bg.rdim0 - 1;
    if (j1 < 0) j1 = 0;
    if (j1 >= bg.rdim1) j1 = bg.rdim1 - 1;
    if (k1 < 0) k1 = 0;
    if (k1 >= bg.rdim2) k1 = bg.rdim2 - 1;
    const std::size_t gidx =
        enzo::geo::grid_offset_3d(bg.go0 + i1, bg.go1 + j1, bg.go2 + k1, bg.gdim0, bg.gdim1);
    pdf_atomic_add(&bg.d_gmf[gidx], bg.weight * rho_v);
  }
}

ENZO_HD inline void comov_sub_item(const ComovSubDesc *d_cm, std::int32_t desc_idx,
                                   std::int32_t idx_i32, Real avg_dens) noexcept {
  const ComovSubDesc cd = d_cm[desc_idx];
  const int idx = static_cast<int>(idx_i32);
  if (idx < cd.size) {
    cd.d_gmf[idx] -= avg_dens;
  }
}

ENZO_HD inline void flux_add_item(const FluxAddDesc *d_descs, std::int32_t seg,
                                  std::int32_t local) noexcept {
  const FluxAddDesc fd = d_descs[seg];
  if (local < fd.nelems) {
    fd.d_dst[local] += fd.d_src[local];
  }
}

ENZO_HD inline void d2d_copy_batch_item(const D2DCopyDesc *d_descs, std::int32_t desc_idx,
                                        std::int32_t tile_base, std::int32_t lid) noexcept {
  constexpr std::size_t kTileElems = 4096u;
  const D2DCopyDesc desc = d_descs[desc_idx];
  const std::size_t s0 = static_cast<std::size_t>(tile_base) * kTileElems;
  const std::size_t end = (desc.count < s0 + kTileElems) ? desc.count : (s0 + kTileElems);
  Real *dst = desc.dst;
  const Real *src = desc.src;
  for (std::size_t i = s0 + static_cast<std::size_t>(lid); i < end; i += 256u) {
    dst[i] = src[i];
  }
}

ENZO_HD inline void comoving_fast_item(const ComovingFastGridDesc *d_descs, std::int32_t seg,
                                       std::int32_t local_i32, int idual_l, int icr_l) noexcept {
  const ComovingFastGridDesc gd = d_descs[seg];
  if (local_i32 >= gd.ncells) {
    return;
  }
  const std::size_t idx = static_cast<std::size_t>(local_i32);
  const std::size_t fs = gd.fs;
  Real *d_b = gd.d_b;
  if (idual_l == 1) {
    d_b[static_cast<std::size_t>(gd.ge) * fs + idx] *= gd.efac;
  }
  if (icr_l > 0) {
    d_b[static_cast<std::size_t>(gd.cr) * fs + idx] *= gd.crfac;
  }
  d_b[static_cast<std::size_t>(gd.te) * fs + idx] *= gd.efac;
  d_b[static_cast<std::size_t>(gd.v1) * fs + idx] *= gd.vfac;
  if (gd.rank > 1) {
    d_b[static_cast<std::size_t>(gd.v2) * fs + idx] *= gd.vfac;
  }
  if (gd.rank > 2) {
    d_b[static_cast<std::size_t>(gd.v3) * fs + idx] *= gd.vfac;
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::pdf

#endif  // ENZO_GRAPH_PDF_DEVICE_KERNELS_H_
