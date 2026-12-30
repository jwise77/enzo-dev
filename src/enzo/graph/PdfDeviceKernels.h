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
#include "EnzoEOS.h"
#include "EnzoGravXrank.h"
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

struct ComovingGridDesc {
  Real *d_b;
  const Real *d_ob;
  Real *d_s0;
  Real *d_s1;
  std::size_t fs;
  std::size_t ofs;
  std::size_t ds_str;
  int ncells;
  Real coef;
  Real coef0;
  Real coef1;
  Real efac;
  Real vfac;
  Real crfac;
  int rank;
  int dens, te, ge, v1, v2, v3, cr;
  int b1, b2, b3;
  int de, hi, hii, hei, heii, heiii, h2i, h2ii;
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
#elif defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  if constexpr (sizeof(Real) == 4) {
    const float fv = static_cast<float>(val);
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
    asm volatile("red.relaxed.gpu.global.add.f32 [%0], %1;" : : "l"(dst), "f"(fv) : "memory");
#else
    asm volatile("red.global.add.f32 [%0], %1;" : : "l"(dst), "f"(fv) : "memory");
#endif
  } else {
    const double dv = static_cast<double>(val);
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
    asm volatile("red.relaxed.gpu.global.add.f64 [%0], %1;" : : "l"(dst), "d"(dv) : "memory");
#elif defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 600)
    asm volatile("red.global.add.f64 [%0], %1;" : : "l"(dst), "d"(dv) : "memory");
#else
    atomicAdd(dst, val);
#endif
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

ENZO_HD
#if defined(__clang__) || defined(__GNUC__)
__attribute__((always_inline))
#endif
inline Real comoving_midpoint_field(const Real *d_b, const Real *d_ob, std::size_t fs,
                                            std::size_t ofs, std::size_t idx, int field,
                                            Real c_new, Real c_old) noexcept {
  const Real v_new = d_b[static_cast<std::size_t>(field) * fs + idx];
  return c_new * v_new + ((d_ob != nullptr)
                              ? c_old * d_ob[static_cast<std::size_t>(field) * ofs + idx]
                              : Real(0.0));
}

ENZO_HD
#if defined(__clang__) || defined(__GNUC__)
__attribute__((always_inline))
#endif
inline Real eval_comoving_cell_pressure(const ComovingGridDesc &gd, std::size_t idx,
                                                const enzo::eos::EOSParams &ep, int idual_l,
                                                int icr_l, Real c_new, Real c_old) noexcept {
  const Real *d_b = gd.d_b;
  const Real *d_ob = gd.d_ob;
  const std::size_t fs = gd.fs;
  const std::size_t ofs = gd.ofs;
  const Real rho_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.dens, c_new, c_old);
  const Real te_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.te, c_new, c_old);
  const Real ge_m = (idual_l == 1)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.ge, c_new, c_old)
                        : Real(0.0);
  const Real vx_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v1, c_new, c_old);
  const Real vy_m = (gd.rank > 1)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v2, c_new, c_old)
                        : Real(0.0);
  const Real vz_m = (gd.rank > 2)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v3, c_new, c_old)
                        : Real(0.0);
  const Real cr_m = (icr_l > 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.cr, c_new, c_old)
                        : Real(0.0);
  Real nd = Real(0.0);
  Real nh2 = Real(0.0);
  if (ep.multi_species > 1 && gd.de >= 0 && gd.hi >= 0 && gd.hii >= 0 && gd.hei >= 0 &&
      gd.heii >= 0 && gd.heiii >= 0 && gd.h2i >= 0 && gd.h2ii >= 0) {
    const Real hei = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hei, c_new, c_old);
    const Real heii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heii, c_new, c_old);
    const Real heiii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heiii, c_new, c_old);
    const Real hi = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hi, c_new, c_old);
    const Real hii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hii, c_new, c_old);
    const Real de = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.de, c_new, c_old);
    const Real h2i = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2i, c_new, c_old);
    const Real h2ii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2ii, c_new, c_old);
    nd = Real(0.25) * (hei + heii + heiii) + hi + hii + de;
    nh2 = Real(0.5) * (h2i + h2ii);
  }
  const bool use_mhd_e =
      (ep.use_mhd != 0 || ep.hydro_method == enzo::eos::kHydroMethodMhdRk || ep.use_mhd_ct != 0);
  const Real bx_m = (use_mhd_e && gd.b1 >= 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b1, c_new, c_old)
                        : Real(0.0);
  const Real by_m = (use_mhd_e && gd.b2 >= 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b2, c_new, c_old)
                        : Real(0.0);
  const Real bz_m = (use_mhd_e && gd.b3 >= 0)
                        ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b3, c_new, c_old)
                        : Real(0.0);
  enzo::eos::EOSParams ep_g = ep;
  ep_g.rank = gd.rank;
  if (ep_g.use_mhd == 0 && ep_g.hydro_method != enzo::eos::kHydroMethodMhdRk &&
      ep_g.hydro_method != enzo::eos::kHydroMethodHdRk && ep_g.use_mhd_ct == 0) {
    ep_g.max_vel_index = (gd.rank > 1) ? gd.rank : 1;
  }
  return enzo::eos::compute_cell_pressure(rho_m, te_m, ge_m, vx_m, vy_m, vz_m, bx_m, by_m, bz_m,
                                          cr_m, nd, nh2, ep_g);
}

ENZO_HD
#if defined(__clang__) || defined(__GNUC__)
__attribute__((always_inline))
#endif
inline void apply_comoving_expansion_update(Real *e_arr, Real *ge_arr, Real *cr_arr,
                                                    Real *u_arr, Real *v_arr, Real *w_arr,
                                                    std::size_t idx, Real d_now, Real d_old,
                                                    Real p_mid, Real coef, Real efac, Real vfac,
                                                    Real crfac, Real gterm, bool need_p,
                                                    int idual_l, int imethod_l,
                                                    int icr_l) noexcept {
  if (idual_l == 1) {
    ge_arr[idx] *= efac;
  }
  if (icr_l > 0) {
    cr_arr[idx] *= crfac;
  }
  if (imethod_l == enzo::eos::kHydroMethodZeus) {
    if (icr_l > 0) {
      e_arr[idx] *= efac;
    } else {
      const Real e_cur = e_arr[idx];
      e_arr[idx] = enzo::max(e_cur - coef * Real(6.0) * p_mid / (d_now + d_old), Real(0.5) * e_cur);
    }
  } else {
    Real e_cur = e_arr[idx] * efac;
    if (need_p) {
      e_cur = enzo::max(e_cur - coef * gterm * p_mid / d_now, Real(0.5) * e_cur);
    }
    e_arr[idx] = e_cur;
  }
  u_arr[idx] *= vfac;
  if (v_arr != nullptr) {
    v_arr[idx] *= vfac;
  }
  if (w_arr != nullptr) {
    w_arr[idx] *= vfac;
  }
}

ENZO_HD
#if defined(__clang__) || defined(__GNUC__)
__attribute__((always_inline))
#endif
inline void apply_comoving_expansion_cell(const ComovingGridDesc &gd, std::size_t idx,
                                                  const enzo::eos::EOSParams &ep, Real gterm,
                                                  bool need_p, int idual_l, int imethod_l,
                                                  int icr_l) noexcept {
  Real *d_b = gd.d_b;
  const Real *d_ob = gd.d_ob;
  const std::size_t fs = gd.fs;
  const std::size_t ofs = gd.ofs;

  Real *d_arr = d_b + static_cast<std::size_t>(gd.dens) * fs;
  Real *e_arr = d_b + static_cast<std::size_t>(gd.te) * fs;
  Real *u_arr = d_b + static_cast<std::size_t>(gd.v1) * fs;
  Real *v_arr = (gd.rank > 1) ? (d_b + static_cast<std::size_t>(gd.v2) * fs) : nullptr;
  Real *w_arr = (gd.rank > 2) ? (d_b + static_cast<std::size_t>(gd.v3) * fs) : nullptr;
  Real *ge_arr = (idual_l == 1) ? (d_b + static_cast<std::size_t>(gd.ge) * fs) : nullptr;
  Real *cr_arr = (icr_l > 0) ? (d_b + static_cast<std::size_t>(gd.cr) * fs) : nullptr;

  const Real d_now = d_arr[idx];
  const Real d_old =
      (d_ob != nullptr) ? d_ob[static_cast<std::size_t>(gd.dens) * ofs + idx] : d_now;
  const bool update_dense = (gd.d_s0 != nullptr && gd.d_s1 != nullptr && gd.ds_str > 0 &&
                             d_ob != nullptr && imethod_l != enzo::eos::kHydroMethodZeus);
  Real p_mid = Real(0.0);
  Real p_old = Real(0.0);
  if (need_p) {
    const Real c_new = (d_ob != nullptr) ? Real(0.5) : Real(1.0);
    const Real c_old = (d_ob != nullptr) ? Real(0.5) : Real(0.0);
    p_mid = eval_comoving_cell_pressure(gd, idx, ep, idual_l, icr_l, c_new, c_old);
    if (update_dense) {
      p_old = eval_comoving_cell_pressure(gd, idx, ep, idual_l, icr_l, Real(0.0), Real(1.0));
    }
  }

  apply_comoving_expansion_update(e_arr, ge_arr, cr_arr, u_arr, v_arr, w_arr, idx, d_now, d_old,
                                  p_mid, gd.coef, gd.efac, gd.vfac, gd.crfac, gterm, need_p,
                                  idual_l, imethod_l, icr_l);

  if (update_dense) {
    const std::size_t ds = gd.ds_str;
    const Real c0 = gd.coef0;
    const Real c1 = gd.coef1;
    const Real p_new =
        need_p ? eval_comoving_cell_pressure(gd, idx, ep, idual_l, icr_l, Real(1.0), Real(0.0))
               : Real(0.0);
    const Real e_old = d_ob[static_cast<std::size_t>(gd.te) * ofs + idx];
    const Real e_new = e_arr[idx];
    const Real pwork0 = (need_p && d_old > Real(0.0)) ? (c0 * gterm * p_old / d_old) : Real(0.0);
    const Real pwork1 = (need_p && d_now > Real(0.0)) ? (c1 * gterm * p_new / d_now) : Real(0.0);
    gd.d_s0[static_cast<std::size_t>(gd.te) * ds + idx] += -Real(2.0) * c0 * e_old - pwork0;
    gd.d_s1[static_cast<std::size_t>(gd.te) * ds + idx] += -Real(2.0) * c1 * e_new - pwork1;
    if (idual_l == 1 && gd.ge >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.ge) * ds + idx] +=
          -Real(2.0) * c0 * d_ob[static_cast<std::size_t>(gd.ge) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.ge) * ds + idx] += -Real(2.0) * c1 * ge_arr[idx];
    }
    if (icr_l > 0 && gd.cr >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.cr) * ds + idx] +=
          -c0 * d_ob[static_cast<std::size_t>(gd.cr) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.cr) * ds + idx] += -c1 * cr_arr[idx];
    }
    gd.d_s0[static_cast<std::size_t>(gd.v1) * ds + idx] +=
        -c0 * d_ob[static_cast<std::size_t>(gd.v1) * ofs + idx];
    gd.d_s1[static_cast<std::size_t>(gd.v1) * ds + idx] += -c1 * u_arr[idx];
    if (gd.rank > 1 && gd.v2 >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.v2) * ds + idx] +=
          -c0 * d_ob[static_cast<std::size_t>(gd.v2) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.v2) * ds + idx] += -c1 * v_arr[idx];
    }
    if (gd.rank > 2 && gd.v3 >= 0) {
      gd.d_s0[static_cast<std::size_t>(gd.v3) * ds + idx] +=
          -c0 * d_ob[static_cast<std::size_t>(gd.v3) * ofs + idx];
      gd.d_s1[static_cast<std::size_t>(gd.v3) * ds + idx] += -c1 * w_arr[idx];
    }
  }
}

// Specialized zero-CALL ideal-gas DualEnergy comoving expansion cell kernel (no dense output,
// no MHD/CR/Zeus/EOSType>0). Avoids loading unused `te_old/v1_old/v2_old/v3_old` fields and
// eliminates 3x inlined `compute_cell_pressure`/`compute_rk_eos_mode2` register bloat.
template <bool HasH2>
ENZO_HD
#if defined(__clang__) || defined(__GNUC__)
__attribute__((always_inline))
#endif
inline void apply_comoving_ideal_de_cell(const ComovingGridDesc &gd, std::size_t idx, Real gamma,
                                         Real tiny_val, Real min_support_coeff, Real temp_units,
                                         Real gterm) noexcept {
  Real *const d_b = gd.d_b;
  const Real *const d_ob = gd.d_ob;
  const std::size_t fs = gd.fs;
  const std::size_t ofs = gd.ofs;

  Real *const d_arr = d_b + static_cast<std::size_t>(gd.dens) * fs;
  Real *const e_arr = d_b + static_cast<std::size_t>(gd.te) * fs;
  Real *const ge_arr = d_b + static_cast<std::size_t>(gd.ge) * fs;
  Real *const u_arr = d_b + static_cast<std::size_t>(gd.v1) * fs;

  const Real d_now = d_arr[idx];
  const Real ge_now = ge_arr[idx];
  const Real c_new = (d_ob != nullptr) ? Real(0.5) : Real(1.0);
  const Real c_old = (d_ob != nullptr) ? Real(0.5) : Real(0.0);
  const Real rho_m =
      c_new * d_now +
      ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.dens) * ofs + idx] : Real(0.0));
  const Real ge_m =
      c_new * ge_now +
      ((d_ob != nullptr) ? c_old * d_ob[static_cast<std::size_t>(gd.ge) * ofs + idx] : Real(0.0));

  const Real gm1 = gamma - Real(1.0);
  Real pres = enzo::eos::apply_floor(gm1 * rho_m * ge_m, tiny_val);
  const Real min_p = min_support_coeff * gm1 * rho_m * rho_m;
  if (pres < min_p) {
    pres = min_p;
  }

  if constexpr (HasH2) {
    Real nd = Real(0.0);
    Real nh2 = Real(0.0);
    if (gd.de >= 0 && gd.hi >= 0 && gd.hii >= 0 && gd.hei >= 0 && gd.heii >= 0 && gd.heiii >= 0 &&
        gd.h2i >= 0 && gd.h2ii >= 0) {
      const Real hei = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hei, c_new, c_old);
      const Real heii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heii, c_new, c_old);
      const Real heiii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heiii, c_new, c_old);
      const Real hi = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hi, c_new, c_old);
      const Real hii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hii, c_new, c_old);
      const Real de = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.de, c_new, c_old);
      const Real h2i = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2i, c_new, c_old);
      const Real h2ii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2ii, c_new, c_old);
      nd = Real(0.25) * (hei + heii + heiii) + hi + hii + de;
      nh2 = Real(0.5) * (h2i + h2ii);
    }
    if (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon) {
      const Real nd_eff = (nd == Real(0.0)) ? tiny_val : nd;
      const Real temp = enzo::max(temp_units * pres / (nd_eff + nh2), Real(1.0));
      const Real gamma1 = enzo::eos::compute_h2_gamma_eff(temp, nd_eff, nh2, gamma);
      pres *= (gamma1 - Real(1.0)) / gm1;
    }
  }

  ge_arr[idx] = ge_now * gd.efac;
  const Real e_cur = e_arr[idx] * gd.efac;
  e_arr[idx] = enzo::max(e_cur - gd.coef * gterm * pres / d_now, Real(0.5) * e_cur);
  u_arr[idx] *= gd.vfac;
  if (gd.rank > 1) {
    d_b[static_cast<std::size_t>(gd.v2) * fs + idx] *= gd.vfac;
  }
  if (gd.rank > 2) {
    d_b[static_cast<std::size_t>(gd.v3) * fs + idx] *= gd.vfac;
  }
}

struct SubBoxBatchTilePOD {
  std::int32_t item_idx = 0;
  std::int64_t elem_start = 0;
};

struct RadCountDescPOD {
  const Real *d_kph = nullptr;
  int size = 0;
};

ENZO_HD inline void pdf_pack_subbox_item(const enzo::grav_xrank::SubBoxPackDesc *d_p, Real *d_out,
                                         std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
  const enzo::grav_xrank::SubBoxPackDesc pd = d_p[desc_idx];
  const int idx = static_cast<int>(idx_i32);
  if (idx < 0 || idx >= pd.total || pd.d_src == nullptr) {
    return;
  }
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(idx, pd.d0, pd.plane, i, j, k);
  const std::size_t sidx =
      enzo::geo::grid_offset_3d(i + pd.so0, j + pd.so1, k + pd.so2, pd.odim0, pd.odim1);
  d_out[pd.buf_off + static_cast<std::size_t>(idx)] = pd.d_src[sidx];
}

template <bool Overwrite>
ENZO_HD inline void pdf_add_subbox_item(const enzo::grav_xrank::SubBoxAddDesc *d_a,
                                        const Real *d_in, std::int32_t desc_idx,
                                        std::int32_t idx_i32) noexcept {
  const enzo::grav_xrank::SubBoxAddDesc ad = d_a[desc_idx];
  const int idx = static_cast<int>(idx_i32);
  if (idx < 0 || idx >= ad.total || ad.d_dst == nullptr) {
    return;
  }
  const Real val = d_in[ad.buf_off + static_cast<std::size_t>(idx)];
  if constexpr (!Overwrite) {
    if (val == Real(0.0)) {
      return;
    }
  }
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(idx, ad.d0, ad.plane, i, j, k);
  const std::size_t tidx =
      enzo::geo::grid_offset_3d(i + ad.s0, j + ad.s1, k + ad.s2, ad.td0, ad.td1);
  if constexpr (Overwrite) {
    ad.d_dst[tidx] = val;
  } else {
    pdf_atomic_add(&ad.d_dst[tidx], val);
  }
}

ENZO_HD inline void rt_find_max_rad_item(const RadCountDescPOD *d_descs, std::int32_t *d_hit,
                                         std::int32_t gidx, std::int32_t cidx) noexcept {
  const RadCountDescPOD gd = d_descs[gidx];
  if (cidx >= 0 && cidx < gd.size && gd.d_kph[cidx] > Real(1.0) && d_hit[0] == 0) {
    d_hit[0] = 1;
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::pdf

#endif  // ENZO_GRAPH_PDF_DEVICE_KERNELS_H_
