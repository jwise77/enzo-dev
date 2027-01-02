/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU UPDATE-FROM-FINER-GRIDS (PROJ & FLUX) KERNELS
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device item helpers shared
/    verbatim between:
/      - `Grid_ProjectSolutionToParentGrid.C` &
/        `Grid_CorrectForRefinedFluxes.C` (OpenMP target / CPU)
/      - `EnzoGraphKernels_SBC_Impl.h` (CUDA / HIP / Level Zero blobs)
/
************************************************************************/

#ifndef ENZO_GRAPH_UFG_DEVICE_KERNELS_H_
#define ENZO_GRAPH_UFG_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

#ifndef __max_baryons
#define __max_baryons 30
#endif

namespace enzo::ufg {

inline constexpr int kMaxUfgBaryons = __max_baryons;

struct ProjFieldMeta {
  std::uint8_t no_interp = 0;
  std::uint8_t is_ray_seg = 0;
  std::uint8_t is_conservative = 0;
  std::uint8_t skip_x = 1;
  std::uint8_t skip_y = 1;
  std::uint8_t skip_z = 1;
  std::uint8_t pad0 = 0;
  std::uint8_t pad1 = 0;
};

struct ProjPairDesc {
  const Real *d_child = nullptr;
  Real *d_parent = nullptr;
  int c_stride = 0;
  int p_stride = 0;
  int gd0 = 1;
  int gd1 = 1;
  int gs0 = 0;
  int gs1 = 0;
  int gs2 = 0;
  int pd0 = 1;
  int pd1 = 1;
  int ps0 = 0;
  int ps1 = 0;
  int ps2 = 0;
  int pnx = 0;
  int pny = 0;
  int pnz = 0;
  int pplane = 0;
  int pbox = 0;
  int r0 = 1;
  int r1 = 1;
  int r2 = 1;
  int nbf = 0;
  int dens_f = -1;
  int ge_f = -1;
  int te_f = -1;
  int v1_f = -1;
  int v2_f = -1;
  int v3_f = -1;
  int b1_f = -1;
  int b2_f = -1;
  int b3_f = -1;
  int rank = 3;
  int dual_energy = 0;
  int use_mhd = 0;
  int meta_off = 0;
  Real rel_vol = Real(1.0);
};

struct FluxCorrectMeta {
  int nfields = 0;
  int nlist = 0;
  int list[kMaxUfgBaryons];
  int is_color_density[kMaxUfgBaryons];
  int is_pos_check[kMaxUfgBaryons];
  int is_cons_scale[kMaxUfgBaryons];
  int is_species_scale[kMaxUfgBaryons];
};

struct UfgBfTask {
  Real *d_bf;
  const Real *d_child_flux;
  std::size_t bf_dim_off;
  std::size_t bf_face;
  std::size_t src_dim_off;
  std::size_t src_face;
  int bf_nf;
  int src_nf;
  int d0;
  int d1;
  int rx;
  int ry;
  int rz;
  int nx;
  int ny;
  int nz;
  int s0;
  int s1;
  int s2;
  int gfs0;
  int gfs1;
  int gfs2;
  int gfd0;
  int gfd1;
  int side;
  Real dArea;
};

struct UfgCellTask {
  Real *d_slab;
  const Real *d_init;
  const Real *d_child_flux;
  const Real *d_pot;
  std::size_t fstride;
  std::size_t init_dim_off;
  std::size_t init_face;
  std::size_t src_dim_off;
  std::size_t src_face;
  int init_nf;
  int src_nf;
  int gd0;
  int gd1;
  int s0;
  int s1;
  int s2;
  int cell_offset;
  int nx;
  int ny;
  int nz;
  int dim0;
  int dim1;
  int ioff0;
  int ioff1;
  int ioff2;
  int roff0;
  int roff1;
  int roff2;
  int d0;
  int d1;
  int rx;
  int ry;
  int rz;
  int side;
  int is_subling;
  int dim;
  int off;
  int pdim0;
  int pdim1;
  int pdim2;
  int poff0;
  int poff1;
  int poff2;
  Real dArea;
};

struct UfgWaveScalarParams {
  int dual_e = 0;
  int use_mhd = 0;
  int rank = 3;
  int dens_f = -1;
  int ge_f = -1;
  int te_f = -1;
  int v1_f = -1;
  int v2_f = -1;
  int v3_f = -1;
  int b1_f = -1;
  int b2_f = -1;
  int b3_f = -1;
  Real tiny_v = Real(0.0);
  Real min_col = Real(0.0);
  Real de_eta1 = Real(0.0);
  enzo::eos::Params eos_p{};
};

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_UFG_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_UFG_ALWAYS_INLINE ENZO_HD inline
#endif

ENZO_UFG_ALWAYS_INLINE void ufg_proj_restrict_item(const ProjPairDesc *d_pairs,
                                                   const ProjFieldMeta *d_metas, std::int32_t p,
                                                   std::int32_t idx) noexcept {
  const ProjPairDesc pd = d_pairs[p];
  if (idx >= pd.nbf * pd.pbox) {
    return;
  }
  const int f = idx / pd.pbox;
  const ProjFieldMeta fm = d_metas[pd.meta_off + f];
  if (fm.no_interp && !fm.is_ray_seg) {
    return;
  }
  const int rem = idx - f * pd.pbox;
  const int pk = rem / pd.pplane;
  const int rem2 = rem - pk * pd.pplane;
  const int pj = rem2 / pd.pnx;
  const int p_i = rem2 - pj * pd.pnx;
  const std::size_t pidx =
      static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.p_stride) +
      (static_cast<std::size_t>(pk + pd.ps2) * static_cast<std::size_t>(pd.pd1) +
       static_cast<std::size_t>(pj + pd.ps1)) *
          static_cast<std::size_t>(pd.pd0) +
      static_cast<std::size_t>(p_i + pd.ps0);
  if (fm.is_ray_seg) {
    pd.d_parent[pidx] = Real(0.0);
    return;
  }
  const int sx = static_cast<int>(fm.skip_x);
  const int sy = static_cast<int>(fm.skip_y);
  const int sz = static_cast<int>(fm.skip_z);
  const Real wgt = pd.rel_vol * static_cast<Real>(sx * sy * sz);
  const bool is_cons = (fm.is_conservative != 0);
  const std::size_t cbase = static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.c_stride);
  const std::size_t rbase =
      static_cast<std::size_t>(pd.dens_f) * static_cast<std::size_t>(pd.c_stride);
  Real acc = Real(0.0);
  for (int kk = 0; kk < pd.r2; kk += sz) {
    const int ck = pd.gs2 + pk * pd.r2 + kk;
    for (int jj = 0; jj < pd.r1; jj += sy) {
      const int cj = pd.gs1 + pj * pd.r1 + jj;
      const std::size_t crow = (static_cast<std::size_t>(ck) * static_cast<std::size_t>(pd.gd1) +
                                static_cast<std::size_t>(cj)) *
                               static_cast<std::size_t>(pd.gd0);
      for (int ii = 0; ii < pd.r0; ii += sx) {
        const std::size_t ci = crow + static_cast<std::size_t>(pd.gs0 + p_i * pd.r0 + ii);
        const Real val = pd.d_child[cbase + ci];
        acc += is_cons ? (val * pd.d_child[rbase + ci] * wgt) : (val * wgt);
      }
    }
  }
  pd.d_parent[pidx] = acc;
}

ENZO_UFG_ALWAYS_INLINE void ufg_proj_post_item(const ProjPairDesc *d_pairs,
                                               const ProjFieldMeta *d_metas, std::int32_t p,
                                               std::int32_t rem) noexcept {
  const ProjPairDesc pd = d_pairs[p];
  if (rem >= pd.pbox) {
    return;
  }
  const int pk = rem / pd.pplane;
  const int rem2 = rem - pk * pd.pplane;
  const int pj = rem2 / pd.pnx;
  const int pi = rem2 - pj * pd.pnx;
  const std::size_t cell =
      (static_cast<std::size_t>(pk + pd.ps2) * static_cast<std::size_t>(pd.pd1) +
       static_cast<std::size_t>(pj + pd.ps1)) *
          static_cast<std::size_t>(pd.pd0) +
      static_cast<std::size_t>(pi + pd.ps0);
  const std::size_t p_stride = static_cast<std::size_t>(pd.p_stride);
  const Real rho_c = pd.d_parent[static_cast<std::size_t>(pd.dens_f) * p_stride + cell];
  for (int f = 0; f < pd.nbf; ++f) {
    if (d_metas[pd.meta_off + f].is_conservative) {
      pd.d_parent[static_cast<std::size_t>(f) * p_stride + cell] /= rho_c;
    }
  }
  if (pd.dual_energy) {
    const bool use_mhd = (pd.use_mhd != 0);
    const Real ge = pd.d_parent[static_cast<std::size_t>(pd.ge_f) * p_stride + cell];
    const Real vx = pd.d_parent[static_cast<std::size_t>(pd.v1_f) * p_stride + cell];
    const Real vy = (pd.rank > 1) ? pd.d_parent[static_cast<std::size_t>(pd.v2_f) * p_stride + cell]
                                  : Real(0.0);
    const Real vz = (pd.rank > 2) ? pd.d_parent[static_cast<std::size_t>(pd.v3_f) * p_stride + cell]
                                  : Real(0.0);
    const Real bx =
        use_mhd ? pd.d_parent[static_cast<std::size_t>(pd.b1_f) * p_stride + cell] : Real(0.0);
    const Real by =
        use_mhd ? pd.d_parent[static_cast<std::size_t>(pd.b2_f) * p_stride + cell] : Real(0.0);
    const Real bz =
        use_mhd ? pd.d_parent[static_cast<std::size_t>(pd.b3_f) * p_stride + cell] : Real(0.0);
    pd.d_parent[static_cast<std::size_t>(pd.te_f) * p_stride + cell] =
        enzo::eos::restore_total_energy(ge, rho_c, vx, vy, vz, bx, by, bz, pd.rank, use_mhd);
  }
}

ENZO_UFG_ALWAYS_INLINE Real ufg_project_flux(const Real *d_src, std::size_t src_dim_off,
                                             std::size_t src_face, int src_nf, int side, int fld,
                                             int pi, int pj, int pk, int d0, int d1, int rx, int ry,
                                             int rz, Real dArea) noexcept {
  const std::size_t sbase = src_dim_off + static_cast<std::size_t>(side * src_nf + fld) * src_face;
  Real sum = Real(0.0);
  for (int ok = 0; ok < rz; ++ok) {
    const int sk = pk * rz + ok;
    for (int oj = 0; oj < ry; ++oj) {
      const int sj = pj * ry + oj;
      const std::size_t row = static_cast<std::size_t>(sk * d1 + sj) * static_cast<std::size_t>(d0);
      for (int oi = 0; oi < rx; ++oi) {
        sum += d_src[sbase + row + static_cast<std::size_t>(pi * rx + oi)];
      }
    }
  }
  return sum * dArea;
}

ENZO_UFG_ALWAYS_INLINE Real eval_ufg_potential_work_delta(const Real *d_pot, int pdim0, int pdim1,
                                                          int pdim2, int poff0, int poff1,
                                                          int poff2, int ci, int cj, int ck,
                                                          int dim, int side, int is_subling,
                                                          Real d_dens) noexcept {
  auto load_p = [&](int x, int y, int z) noexcept -> Real {
    const int xi = x + poff0;
    const int yi = y + poff1;
    const int zi = z + poff2;
    const int px = (xi < 0) ? 0 : ((xi >= pdim0) ? (pdim0 - 1) : xi);
    const int py = (yi < 0) ? 0 : ((yi >= pdim1) ? (pdim1 - 1) : yi);
    const int pz = (zi < 0) ? 0 : ((zi >= pdim2) ? (pdim2 - 1) : zi);
    const std::size_t idx = (static_cast<std::size_t>(pz) * static_cast<std::size_t>(pdim1) +
                             static_cast<std::size_t>(py)) *
                                static_cast<std::size_t>(pdim0) +
                            static_cast<std::size_t>(px);
    return d_pot[idx];
  };
  const int dx = (dim == 0) ? 1 : 0;
  const int dy = (dim == 1) ? 1 : 0;
  const int dz = (dim == 2) ? 1 : 0;
  const bool face_on_right = ((side == 0) != (is_subling != 0));
  const Real phi_l = face_on_right ? load_p(ci, cj, ck) : load_p(ci - dx, cj - dy, ck - dz);
  const Real phi_r = face_on_right ? load_p(ci + dx, cj + dy, ck + dz) : load_p(ci, cj, ck);
  const Real sgn = face_on_right ? Real(0.5) : Real(-0.5);
  return sgn * (phi_r - phi_l) * d_dens;
}

ENZO_UFG_ALWAYS_INLINE void sync_ufg_dual_energy_cell(Real &te_inout, Real &ge_inout, Real rho1,
                                                      Real vx, Real vy, Real vz, Real bx, Real by,
                                                      Real bz, int rank, bool use_mhd,
                                                      bool has_grav_pot, Real tiny_v, Real de_eta1,
                                                      const enzo::eos::Params &eos_p) noexcept {
  const Real ge = (ge_inout < tiny_v) ? tiny_v : ge_inout;
  if (has_grav_pot) {
    Real v2 = vx * vx;
    if (rank > 1) {
      v2 += vy * vy;
    }
    if (rank > 2) {
      v2 += vz * vz;
    }
    const Real me = use_mhd ? enzo::eos::magnetic_specific(rho1, bx, by, bz, true) : Real(0.0);
    const Real ke_me = Real(0.5) * v2 + me;
    const Real b2_over_rho = Real(2.0) * me;
    const Real eint1 = te_inout - ke_me;
    Real cs_out = Real(0.0);
    if (eint1 > Real(0.0)) {
      Real p = Real(0.0), h = Real(0.0), dpdrho = Real(0.0), dpde = Real(0.0), e_tmp = eint1;
      enzo::eos::eval(p, rho1, e_tmp, h, cs_out, dpdrho, dpde,
                      enzo::eos::Mode::FromInternalEnergyRho, eos_p);
    }
    const Real cs2 = cs_out * cs_out;
    if (cs2 > de_eta1 * v2 && (!use_mhd || cs2 > de_eta1 * b2_over_rho) && eint1 > Real(0.5) * ge) {
      ge_inout = (eint1 < tiny_v) ? tiny_v : eint1;
      te_inout = ge_inout + ke_me;
      return;
    }
  }
  ge_inout = ge;
  te_inout = enzo::eos::restore_total_energy(ge, rho1, vx, vy, vz, bx, by, bz, rank, use_mhd);
}

ENZO_UFG_ALWAYS_INLINE void ufg_bf_pass_item(const FluxCorrectMeta *d_meta, const UfgBfTask *d_bft,
                                             std::int32_t ti, std::int32_t fpos) noexcept {
  const UfgBfTask t = d_bft[ti];
  const int nplane = t.nx * t.ny;
  if (fpos >= nplane * t.nz) {
    return;
  }
  const int kk = fpos / nplane;
  const int rem = fpos - kk * nplane;
  const int jj = rem / t.nx;
  const int ii = rem - jj * t.nx;
  const std::size_t gfidx =
      static_cast<std::size_t>((t.s0 + ii - t.gfs0) + (t.s1 + jj - t.gfs1) * t.gfd0 +
                               (t.s2 + kk - t.gfs2) * t.gfd1 * t.gfd0);
  const int nlist = d_meta->nlist;
  for (int fi = 0; fi < nlist; ++fi) {
    const int fld = d_meta->list[fi];
    const Real ref_val =
        ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, t.side, fld, ii, jj,
                         kk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
    const std::size_t dst_idx =
        t.bf_dim_off + static_cast<std::size_t>(t.side * t.bf_nf + fld) * t.bf_face + gfidx;
    t.d_bf[dst_idx] = ref_val;
  }
}

ENZO_UFG_ALWAYS_INLINE void ufg_cell_wave_item(const FluxCorrectMeta *d_meta,
                                               const UfgCellTask *d_ct_b, std::int32_t ti,
                                               std::int32_t fpos,
                                               const UfgWaveScalarParams &sp) noexcept {
  const UfgCellTask t = d_ct_b[ti];
  const int nplane = t.nx * t.ny;
  if (fpos >= nplane * t.nz) {
    return;
  }
  const int kk = fpos / nplane;
  const int rem = fpos - kk * nplane;
  const int jj = rem / t.nx;
  const int ii = rem - jj * t.nx;

  const std::size_t idx_l = (static_cast<std::size_t>(t.s2 + kk) * static_cast<std::size_t>(t.gd1) +
                             static_cast<std::size_t>(t.s1 + jj)) *
                                static_cast<std::size_t>(t.gd0) +
                            static_cast<std::size_t>(t.s0 + ii);
  const std::size_t cidx =
      (t.side == 0) ? idx_l : (idx_l + static_cast<std::size_t>(t.cell_offset));

  const std::size_t fidx = static_cast<std::size_t>(
      ((kk + t.ioff2) * t.dim1 + (jj + t.ioff1)) * t.dim0 + (ii + t.ioff0));
  const int pi = (t.is_subling != 0) ? (ii + t.roff0) : (ii + t.ioff0);
  const int pj = (t.is_subling != 0) ? (jj + t.roff1) : (jj + t.ioff1);
  const int pk = (t.is_subling != 0) ? (kk + t.roff2) : (kk + t.ioff2);
  const int init_side = t.side;
  const int ref_side = (t.is_subling != 0) ? (1 - t.side) : t.side;
  const Real sgn = ((t.side == 0) != (t.is_subling != 0)) ? Real(1.0) : Real(-1.0);

  Real *d_slab = t.d_slab;
  const std::size_t fstride = t.fstride;
  const int nf_tot = d_meta->nfields;
  const int nlist = d_meta->nlist;
  const Real rho0 = d_slab[static_cast<std::size_t>(sp.dens_f) * fstride + cidx];
  const Real inv_rho0 = Real(1.0) / rho0;

  for (int f = 0; f < nf_tot; ++f) {
    Real *fp = d_slab + static_cast<std::size_t>(f) * fstride;
    if (d_meta->is_cons_scale[f]) {
      fp[cidx] *= rho0;
    }
    if (d_meta->is_species_scale[f]) {
      fp[cidx] *= inv_rho0;
    }
  }

  const int ci = t.s0 + ii + ((t.side == 1 && t.dim == 0) ? t.off : 0);
  const int cj = t.s1 + jj + ((t.side == 1 && t.dim == 1) ? t.off : 0);
  const int ck = t.s2 + kk + ((t.side == 1 && t.dim == 2) ? t.off : 0);
  Real d_dens_w = Real(0.0);
  if (t.d_pot != nullptr) {
    const Real init_d =
        t.d_init[t.init_dim_off +
                 static_cast<std::size_t>(init_side * t.init_nf + sp.dens_f) * t.init_face + fidx];
    const Real ref_d =
        ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, ref_side, sp.dens_f,
                         pi, pj, pk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
    d_dens_w = sgn * (init_d - ref_d);
  }
  const Real wgrav = (t.d_pot != nullptr)
                         ? eval_ufg_potential_work_delta(t.d_pot, t.pdim0, t.pdim1, t.pdim2,
                                                         t.poff0, t.poff1, t.poff2, ci, cj, ck,
                                                         t.dim, t.side, t.is_subling, d_dens_w)
                         : Real(0.0);
  bool undo = false;
  for (int fi = 0; fi < nlist; ++fi) {
    if (undo) {
      break;
    }
    const int fld = d_meta->list[fi];
    Real *fp = d_slab + static_cast<std::size_t>(fld) * fstride;
    const Real init_v =
        t.d_init[t.init_dim_off +
                 static_cast<std::size_t>(init_side * t.init_nf + fld) * t.init_face + fidx];
    const Real ref_v =
        ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, ref_side, fld, pi, pj,
                         pk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
    fp[cidx] += sgn * (init_v - ref_v) + ((fld == sp.te_f) ? wgrav : Real(0.0));
    if (d_meta->is_color_density[fi] && fp[cidx] <= Real(0.0)) {
      fp[cidx] = sp.min_col;
    } else if (d_meta->is_pos_check[fi] && fp[cidx] <= Real(0.0)) {
      for (int u = 0; u <= fi; ++u) {
        const int ufld = d_meta->list[u];
        const Real u_init =
            t.d_init[t.init_dim_off +
                     static_cast<std::size_t>(init_side * t.init_nf + ufld) * t.init_face + fidx];
        const Real u_ref =
            ufg_project_flux(t.d_child_flux, t.src_dim_off, t.src_face, t.src_nf, ref_side, ufld,
                             pi, pj, pk, t.d0, t.d1, t.rx, t.ry, t.rz, t.dArea);
        d_slab[static_cast<std::size_t>(ufld) * fstride + cidx] -=
            sgn * (u_init - u_ref) + ((ufld == sp.te_f) ? wgrav : Real(0.0));
      }
      undo = true;
    }
  }

  const Real rho1 = d_slab[static_cast<std::size_t>(sp.dens_f) * fstride + cidx];
  const Real inv_rho1 = Real(1.0) / rho1;
  for (int f = 0; f < nf_tot; ++f) {
    if (d_meta->is_cons_scale[f]) {
      d_slab[static_cast<std::size_t>(f) * fstride + cidx] *= inv_rho1;
    }
  }

  if (sp.dual_e != 0) {
    const bool use_mhd = (sp.use_mhd != 0);
    const Real vx = d_slab[static_cast<std::size_t>(sp.v1_f) * fstride + cidx];
    const Real vy =
        (sp.rank > 1) ? d_slab[static_cast<std::size_t>(sp.v2_f) * fstride + cidx] : Real(0.0);
    const Real vz =
        (sp.rank > 2) ? d_slab[static_cast<std::size_t>(sp.v3_f) * fstride + cidx] : Real(0.0);
    const Real bx =
        use_mhd ? d_slab[static_cast<std::size_t>(sp.b1_f) * fstride + cidx] : Real(0.0);
    const Real by =
        use_mhd ? d_slab[static_cast<std::size_t>(sp.b2_f) * fstride + cidx] : Real(0.0);
    const Real bz =
        use_mhd ? d_slab[static_cast<std::size_t>(sp.b3_f) * fstride + cidx] : Real(0.0);
    sync_ufg_dual_energy_cell(d_slab[static_cast<std::size_t>(sp.te_f) * fstride + cidx],
                              d_slab[static_cast<std::size_t>(sp.ge_f) * fstride + cidx], rho1, vx,
                              vy, vz, bx, by, bz, sp.rank, use_mhd, t.d_pot != nullptr, sp.tiny_v,
                              sp.de_eta1, sp.eos_p);
  }

  for (int f = 0; f < nf_tot; ++f) {
    if (d_meta->is_species_scale[f]) {
      d_slab[static_cast<std::size_t>(f) * fstride + cidx] *= rho1;
    }
  }
}

struct UfgFluxPackTask {
  const Real *d_src;
  Real *d_dst;
  std::size_t src_dim_off;
  std::size_t src_face;
  std::size_t dst_off;
  std::size_t dst_face;
  int nbf;
  int d0;
  int d1;
  int p0;
  int p1;
  int p2;
  int rx;
  int ry;
  int rz;
  Real dArea;
};

ENZO_UFG_ALWAYS_INLINE void ufg_pack_flux_item(const UfgFluxPackTask *d_pt, std::int32_t tidx,
                                               std::int32_t lin) noexcept {
  const UfgFluxPackTask &pt = d_pt[tidx];
  const int pf = static_cast<int>(pt.dst_face);
  if (lin >= 2 * pt.nbf * pf) {
    return;
  }
  const int sf = lin / pf;
  const int pcell = lin - sf * pf;
  const int side = sf / pt.nbf;
  const int fld = sf - side * pt.nbf;
  const int pplane = pt.p0 * pt.p1;
  const int pk = pcell / pplane;
  const int rem = pcell - pk * pplane;
  const int pj = rem / pt.p0;
  const int pi = rem - pj * pt.p0;
  const Real val = (pt.d_src != nullptr)
                       ? ufg_project_flux(pt.d_src, pt.src_dim_off, pt.src_face, pt.nbf, side, fld,
                                          pi, pj, pk, pt.d0, pt.d1, pt.rx, pt.ry, pt.rz, pt.dArea)
                       : Real(0.0);
  pt.d_dst[pt.dst_off + static_cast<std::size_t>(lin)] = val;
}

struct ProjUnpackDesc {
  Real *d_parent = nullptr;
  const Real *d_src = nullptr;
  int p_stride = 0;
  int pd0 = 1;
  int pd1 = 1;
  int ps0 = 0;
  int ps1 = 0;
  int ps2 = 0;
  int pnx = 1;
  int pny = 1;
  int pnz = 1;
  int pplane = 1;
  int pbox = 1;
  int nbf = 0;
  int meta_off = 0;
};

ENZO_UFG_ALWAYS_INLINE void ufg_proj_unpack_item(const ProjUnpackDesc *d_u,
                                                 const ProjFieldMeta *d_m, std::int32_t idx_u,
                                                 std::int32_t lin) noexcept {
  const ProjUnpackDesc &ud = d_u[idx_u];
  if (lin >= ud.nbf * ud.pbox) {
    return;
  }
  const int f = lin / ud.pbox;
  const ProjFieldMeta fm = d_m[ud.meta_off + f];
  if (fm.no_interp && !fm.is_ray_seg) {
    return;
  }
  const int rem = lin - f * ud.pbox;
  const int pk = rem / ud.pplane;
  const int rem2 = rem - pk * ud.pplane;
  const int pj = rem2 / ud.pnx;
  const int pi = rem2 - pj * ud.pnx;
  const std::size_t pidx =
      static_cast<std::size_t>(f) * static_cast<std::size_t>(ud.p_stride) +
      (static_cast<std::size_t>(pk + ud.ps2) * static_cast<std::size_t>(ud.pd1) +
       static_cast<std::size_t>(pj + ud.ps1)) *
          static_cast<std::size_t>(ud.pd0) +
      static_cast<std::size_t>(pi + ud.ps0);
  ud.d_parent[pidx] =
      fm.is_ray_seg ? Real(0.0)
                    : ud.d_src[static_cast<std::size_t>(f) * static_cast<std::size_t>(ud.pbox) +
                               static_cast<std::size_t>(rem)];
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::ufg

#endif  // ENZO_GRAPH_UFG_DEVICE_KERNELS_H_
