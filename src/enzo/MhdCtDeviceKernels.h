/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU KERNELS FOR CONSTRAINED-TRANSPORT MHD GRID OPS
/
/  PURPOSE:
/    POD descriptors and ENZO_BEGIN_DECLARE_TARGET functors shared across
/    CPU and OpenMP target offload paths for staggered MHD-CT grid
/    operations: face-to-cell magnetic field centering, sibling face
/    copies, electric/magnetic subgrid-to-parent projections, curl
/    updates, axis-templated Balsara (2001) divergence-free boundary
/    prolongation, and external staggered-face boundary conditions.
/
************************************************************************/

#ifndef ENZO_MHD_CT_DEVICE_KERNELS_H_
#define ENZO_MHD_CT_DEVICE_KERNELS_H_

#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

namespace enzo::mhd_ct {

ENZO_BEGIN_DECLARE_TARGET

struct CenterMagDesc {
  Real *bslab;
  const Real *mhd;
  std::size_t bstride;
  std::size_t moff[3];
  std::size_t ntot;
  std::size_t plane;
  int nx;
  int gd[2];
  int gs[3];
  int ge[3];
  int lo[3];
  int g_lo[3];
  int g_hi[3];
  int c_lim[3];
  int mdim0[3];
  int mdim1[3];
  int off[3];
  int rank;
  int b_idx[3];
  int d_idx;
  int te_idx;
  int ghost_only;
  int use_4th;
  int shift_te;
};

struct CopyMagDesc {
  const Real *src_mhd;
  Real *dst_mhd;
  std::size_t soff[3];
  std::size_t doff[3];
  int n[3];
  int md0[3];
  int md1[3];
  int dd0[3];
  int dd1[3];
  int sd0[3];
  int sd1[3];
  int st[3];
  int so[3];
  int ntot;
};

struct ProjectMhdCtDesc {
  const Real *src[3];
  Real *dst[3];
  int pnx[3];
  int pny[3];
  int pnz[3];
  int n[3];
  int ps[3];
  int ss[3];
  int pd0[3];
  int pd1[3];
  int sd0[3];
  int sd1[3];
  int rf[3];
  Real w[3];
  int ntot;
};

struct CurlUpdateDesc {
  Real *mag[3];
  const Real *old_mag[3];
  const Real *elec[3];
  Real *avg_elec[3];
  Real dtdx[3];
  Real sq_an;
  Real inv_sq_anp1;
  int cs[3];
  int nx[3];
  int ny[3];
  int nz[3];
  int n[3];
  int md0[3];
  int md1[3];
  int ed0[3];
  int ed1[3];
  int esz[3];
  int db[3][2];
  int ok[3][2];
  int ntot;
  int etot;
};

struct BalsaraProlongDesc {
  const Real *pold[3];
  const Real *pnew[3];
  const Real *ms0[3];
  const Real *ms1[3];
  Real *c_dst[3];
  std::size_t n[3];
  std::size_t ntot;
  Real h[3];
  Real inv_h[3];
  Real coef1;
  Real coef2;
  Real h00;
  Real h01;
  Real h10;
  Real h11;
  int time_mode;
  int pd0[3];
  int pd1[3];
  int ps[3];
  int rf[3];
  int off[3];
  int o2[3];
  int pe[3];
  int cd0[3];
  int cd1[3];
  int cd2[3];
  int cs[3][3];
  int ce[3][3];
};

// Staggered external boundary condition codes matching typedefs.h boundary_type values
// for the standard device-offloaded faces (outflow, reflecting, inflow).
inline constexpr int kExtMagNone = 0;
inline constexpr int kExtMagReflecting = 1;
inline constexpr int kExtMagOutflow = 2;
inline constexpr int kExtMagInflow = 3;

struct ExtMagBCAxisDesc {
  Real *mag[3];
  int dim[3][3];   // [field][axis] padded magnetic dimensions (GridDim + Add)
  int nb;          // NumberOfGhostZones
  int axis;        // Sweep axis (0, 1, or 2)
  int side;        // 0 = left outer face, 1 = right outer face
  int btype[3];    // kExtMag{None, Reflecting, Outflow, Inflow} per component
  int slice_n[3];  // Transverse face-element count per component
  int ntot;        // Sum of slice_n[0..2]
};

inline Real balsara_minmod(Real a, Real b) noexcept {
  if (a * b <= Real(0.0)) {
    return Real(0.0);
  }
  return (enzo::abs(a) < enzo::abs(b)) ? a : b;
}

inline Real load_parent_mhd_face(const BalsaraProlongDesc &bd, int f, int pi, int pj,
                                 int pk) noexcept {
  const std::size_t idx = static_cast<std::size_t>(pi) +
                          static_cast<std::size_t>(bd.pd0[f]) *
                              (static_cast<std::size_t>(pj) +
                               static_cast<std::size_t>(bd.pd1[f]) * static_cast<std::size_t>(pk));
  if (bd.time_mode == 0) {
    return bd.pnew[f][idx];
  }
  if (bd.time_mode == 2) {
    return bd.h00 * bd.pold[f][idx] + bd.h01 * bd.pnew[f][idx] + bd.h10 * bd.ms0[f][idx] +
           bd.h11 * bd.ms1[f][idx];
  }
  return bd.coef1 * bd.pold[f][idx] + bd.coef2 * bd.pnew[f][idx];
}

template <int F, int T1, int T2>
inline Real load_parent_mhd_face_shift(const BalsaraProlongDesc &bd, int comp, int p0, int p1,
                                       int p2, int df, int dt1, int dt2) noexcept {
  int q[3] = {p0, p1, p2};
  q[F] += df;
  q[T1] += dt1;
  q[T2] += dt2;
  return load_parent_mhd_face(bd, comp, q[0], q[1], q[2]);
}

// Single-source axis-parameterized Balsara (2001) divergence-free face prolongation
// for component F in {0, 1, 2}. Transverse axes T1 < T2 preserve exact algebraic
// symmetry across Bx, By, and Bz without duplicating the polynomial reconstruction.
template <int F>
inline void eval_balsara_face_component(const BalsaraProlongDesc &bd,
                                        std::size_t local_idx) noexcept {
  constexpr int T1 = (F == 0) ? 1 : 0;
  constexpr int T2 = (F == 2) ? 1 : 2;
  const std::size_t pl = static_cast<std::size_t>(bd.cd0[F]) * static_cast<std::size_t>(bd.cd1[F]);
  const int ck = static_cast<int>(local_idx / pl);
  const std::size_t rem = local_idx - static_cast<std::size_t>(ck) * pl;
  const int cj = static_cast<int>(rem / static_cast<std::size_t>(bd.cd0[F]));
  const int ci =
      static_cast<int>(rem - static_cast<std::size_t>(cj) * static_cast<std::size_t>(bd.cd0[F]));
  if (ci >= bd.cs[F][0] && ci <= bd.ce[F][0] && cj >= bd.cs[F][1] && cj <= bd.ce[F][1] &&
      ck >= bd.cs[F][2] && ck <= bd.ce[F][2]) {
    return;
  }

  const int t[3] = {ci + bd.off[0], cj + bd.off[1], ck + bd.off[2]};
  int P[3] = {0, 0, 0};
  Real L[3] = {Real(0.0), Real(0.0), Real(0.0)};

  // Normal axis F: evaluate on face coordinates (clamping upper boundary face to pe[F]).
  P[F] = (t[F] + bd.o2[F]) / bd.rf[F];
  if (P[F] == bd.pe[F] + 1) {
    P[F] = bd.pe[F];
    L[F] = Real(0.5) * bd.h[F];
  } else {
    const int Lf = (t[F] + bd.o2[F]) - P[F] * bd.rf[F];
    L[F] = bd.h[F] * (Real(Lf) / Real(bd.rf[F]) - Real(0.5));
  }

  // Transverse axes T1, T2: evaluate at fine-face centroids inside parent cell P.
  P[T1] = (t[T1] + bd.o2[T1]) / bd.rf[T1];
  const int Lt1 = (t[T1] + bd.o2[T1]) - P[T1] * bd.rf[T1];
  L[T1] = bd.h[T1] * (Real(Lt1) / Real(bd.rf[T1]) - Real(0.5) + Real(0.5) / Real(bd.rf[T1]));

  P[T2] = (t[T2] + bd.o2[T2]) / bd.rf[T2];
  const int Lt2 = (t[T2] + bd.o2[T2]) - P[T2] * bd.rf[T2];
  L[T2] = bd.h[T2] * (Real(Lt2) / Real(bd.rf[T2]) - Real(0.5) + Real(0.5) / Real(bd.rf[T2]));

  const int p0 = bd.ps[0] + P[0] + 1;
  const int p1 = bd.ps[1] + P[1] + 1;
  const int p2 = bd.ps[2] + P[2] + 1;

  // Normal face pair and its minmod transverse slopes along T1 and T2.
  const Real bf_l = load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 0, 0, 0);
  const Real bf_r = load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 1, 0, 0);
  const Real dt1_bf_l =
      balsara_minmod(bf_l - load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 0, -1, 0),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 0, 1, 0) - bf_l) *
      bd.inv_h[T1];
  const Real dt1_bf_r =
      balsara_minmod(bf_r - load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 1, -1, 0),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 1, 1, 0) - bf_r) *
      bd.inv_h[T1];
  const Real dt2_bf_l =
      balsara_minmod(bf_l - load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 0, 0, -1),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 0, 0, 1) - bf_l) *
      bd.inv_h[T2];
  const Real dt2_bf_r =
      balsara_minmod(bf_r - load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 1, 0, -1),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, F, p0, p1, p2, 1, 0, 1) - bf_r) *
      bd.inv_h[T2];

  // Transverse component T1 normal-axis slopes for the divergence-free quadratic term.
  const Real bt1_l = load_parent_mhd_face_shift<F, T1, T2>(bd, T1, p0, p1, p2, 0, 0, 0);
  const Real bt1_r = load_parent_mhd_face_shift<F, T1, T2>(bd, T1, p0, p1, p2, 0, 1, 0);
  const Real df_bt1_l =
      balsara_minmod(bt1_l - load_parent_mhd_face_shift<F, T1, T2>(bd, T1, p0, p1, p2, -1, 0, 0),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, T1, p0, p1, p2, 1, 0, 0) - bt1_l) *
      bd.inv_h[F];
  const Real df_bt1_r =
      balsara_minmod(bt1_r - load_parent_mhd_face_shift<F, T1, T2>(bd, T1, p0, p1, p2, -1, 1, 0),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, T1, p0, p1, p2, 1, 1, 0) - bt1_r) *
      bd.inv_h[F];

  // Transverse component T2 normal-axis slopes for the divergence-free quadratic term.
  const Real bt2_l = load_parent_mhd_face_shift<F, T1, T2>(bd, T2, p0, p1, p2, 0, 0, 0);
  const Real bt2_r = load_parent_mhd_face_shift<F, T1, T2>(bd, T2, p0, p1, p2, 0, 0, 1);
  const Real df_bt2_l =
      balsara_minmod(bt2_l - load_parent_mhd_face_shift<F, T1, T2>(bd, T2, p0, p1, p2, -1, 0, 0),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, T2, p0, p1, p2, 1, 0, 0) - bt2_l) *
      bd.inv_h[F];
  const Real df_bt2_r =
      balsara_minmod(bt2_r - load_parent_mhd_face_shift<F, T1, T2>(bd, T2, p0, p1, p2, -1, 0, 1),
                     load_parent_mhd_face_shift<F, T1, T2>(bd, T2, p0, p1, p2, 1, 0, 1) - bt2_r) *
      bd.inv_h[F];

  const Real m1 = (df_bt1_r - df_bt1_l) * bd.inv_h[T1];
  const Real m2 = (df_bt2_r - df_bt2_l) * bd.inv_h[T2];
  const Real c_lin_f = (bf_r - bf_l) * bd.inv_h[F];
  const Real c_lin_t1 = Real(0.5) * (dt1_bf_r + dt1_bf_l);
  const Real c_lin_t2 = Real(0.5) * (dt2_bf_r + dt2_bf_l);
  const Real c_quad_f = Real(-0.5) * (m1 + m2);
  const Real c_mix_t1 = (dt1_bf_r - dt1_bf_l) * bd.inv_h[F];
  const Real c_mix_t2 = (dt2_bf_r - dt2_bf_l) * bd.inv_h[F];
  const Real c_const = Real(0.5) * (bf_r + bf_l) - c_quad_f * bd.h[F] * bd.h[F] * Real(0.25);

  bd.c_dst[F][local_idx] = c_const + c_lin_f * L[F] + c_lin_t1 * L[T1] + c_lin_t2 * L[T2] +
                           c_quad_f * L[F] * L[F] + c_mix_t1 * L[F] * L[T1] +
                           c_mix_t2 * L[F] * L[T2];
}

struct CenterMagFunctor {
  CenterMagDesc d;
  inline void operator()(std::int64_t idx_i64) const noexcept {
    const std::size_t idx = static_cast<std::size_t>(idx_i64);
    const int k = d.lo[2] + static_cast<int>(idx / d.plane);
    const std::size_t rem = idx - static_cast<std::size_t>(k - d.lo[2]) * d.plane;
    const int j = d.lo[1] + static_cast<int>(rem / static_cast<std::size_t>(d.nx));
    const int i = d.lo[0] + static_cast<int>(rem - static_cast<std::size_t>(j - d.lo[1]) *
                                                       static_cast<std::size_t>(d.nx));
    if (d.ghost_only && i >= d.gs[0] && i <= d.ge[0] && j >= d.gs[1] && j <= d.ge[1] &&
        k >= d.gs[2] && k <= d.ge[2]) {
      return;
    }
    const std::size_t indexC =
        static_cast<std::size_t>(i) +
        static_cast<std::size_t>(d.gd[0]) *
            (static_cast<std::size_t>(j) +
             static_cast<std::size_t>(d.gd[1]) * static_cast<std::size_t>(k));
    Real b2_old = Real(0.0);
    if (d.shift_te) {
      const Real bo0 = d.bslab[static_cast<std::size_t>(d.b_idx[0]) * d.bstride + indexC];
      const Real bo1 = d.bslab[static_cast<std::size_t>(d.b_idx[1]) * d.bstride + indexC];
      const Real bo2 = d.bslab[static_cast<std::size_t>(d.b_idx[2]) * d.bstride + indexC];
      b2_old = bo0 * bo0 + bo1 * bo1 + bo2 * bo2;
    }
    const int coord[3] = {i, j, k};
    Real b2_new = Real(0.0);
    for (int dim = 0; dim < 3; ++dim) {
      const Real *bf = d.mhd + d.moff[dim];
      const int ib1 = i + d.mdim0[dim] * (j + d.mdim1[dim] * k);
      const int ib2 = ib1 + d.off[dim];
      Real bv;
      if (d.use_4th && dim < d.rank && coord[dim] - 1 >= d.g_lo[dim] &&
          coord[dim] + 2 <= d.g_hi[dim] + 1 && coord[dim] + 2 <= d.c_lim[dim]) {
        bv = (-bf[ib1 - d.off[dim]] + Real(13.0) * (bf[ib1] + bf[ib2]) - bf[ib2 + d.off[dim]]) *
             Real(1.0 / 24.0);
      } else {
        bv = Real(0.5) * (bf[ib1] + bf[ib2]);
      }
      d.bslab[static_cast<std::size_t>(d.b_idx[dim]) * d.bstride + indexC] = bv;
      if (d.shift_te) {
        b2_new += bv * bv;
      }
    }
    if (d.shift_te) {
      const Real rho = d.bslab[static_cast<std::size_t>(d.d_idx) * d.bstride + indexC];
      if (rho > Real(0.0) && enzo::is_finite_bits(b2_old) && enzo::is_finite_bits(b2_new)) {
        d.bslab[static_cast<std::size_t>(d.te_idx) * d.bstride + indexC] +=
            Real(0.5) * (b2_new - b2_old) / rho;
      }
    }
  }
};

struct CopyMagFunctor {
  CopyMagDesc c;
  inline void operator()(int idx) const noexcept {
    int f = 0;
    int l = idx;
    if (l >= c.n[0]) {
      l -= c.n[0];
      f = 1;
      if (l >= c.n[1]) {
        l -= c.n[1];
        f = 2;
      }
    }
    const int pl = c.md0[f] * c.md1[f];
    const int k = l / pl;
    const int rem = l - k * pl;
    const int j = rem / c.md0[f];
    const int i = rem - j * c.md0[f];
    const Real *s = c.src_mhd + c.soff[f];
    Real *d = c.dst_mhd + c.doff[f];
    d[(i + c.st[0]) + c.dd0[f] * ((j + c.st[1]) + c.dd1[f] * (k + c.st[2]))] =
        s[(i + c.so[0]) + c.sd0[f] * ((j + c.so[1]) + c.sd1[f] * (k + c.so[2]))];
  }
};

struct ProjectElectricFunctor {
  ProjectMhdCtDesc pd;
  inline void operator()(int idx) const noexcept {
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
};

struct ProjectMagneticFunctor {
  ProjectMhdCtDesc pd;
  inline void operator()(int idx) const noexcept {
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
};

struct CurlUpdateFunctor {
  CurlUpdateDesc cd;
  inline void operator()(int idx) const noexcept {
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
};

struct AccumAvgElectricFunctor {
  CurlUpdateDesc cd;
  inline void operator()(int idx) const noexcept {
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
};

struct BalsaraProlongFunctor {
  BalsaraProlongDesc bd;
  inline void operator()(std::int64_t idx_i64) const noexcept {
    const std::size_t idx = static_cast<std::size_t>(idx_i64);
    if (idx < bd.n[0]) {
      eval_balsara_face_component<0>(bd, idx);
    } else if (idx < bd.n[0] + bd.n[1]) {
      eval_balsara_face_component<1>(bd, idx - bd.n[0]);
    } else {
      eval_balsara_face_component<2>(bd, idx - bd.n[0] - bd.n[1]);
    }
  }
};

inline int ext_mag_flat_index(const ExtMagBCAxisDesc &d, int f, int ax, int t1, int t2, int p_ax,
                              int c1, int c2) noexcept {
  int c[3] = {0, 0, 0};
  c[ax] = p_ax;
  c[t1] = c1;
  c[t2] = c2;
  return c[0] + d.dim[f][0] * (c[1] + d.dim[f][1] * c[2]);
}

struct ExtMagBCAxisFunctor {
  ExtMagBCAxisDesc d;
  inline void operator()(int idx) const noexcept {
    int f = 0;
    int l = idx;
    if (l >= d.slice_n[0]) {
      l -= d.slice_n[0];
      f = 1;
      if (l >= d.slice_n[1]) {
        l -= d.slice_n[1];
        f = 2;
      }
    }
    const int bt = d.btype[f];
    if (bt == kExtMagNone) {
      return;
    }
    const int ax = d.axis;
    const int t1 = (ax == 0) ? 1 : 0;
    const int t2 = (ax == 2) ? 1 : 2;
    const int nt1 = d.dim[f][t1];
    const int c2 = l / nt1;
    const int c1 = l - c2 * nt1;
    const int add = (f == ax) ? 1 : 0;
    const int dim_ax = d.dim[f][ax];
    const int nb = d.nb;
    const int nx_act = dim_ax - 2 * nb;

    Real *A = d.mag[f];
    if (d.side == 0) {
      if (bt == kExtMagInflow) {
        for (int p = 0; p < nb + add; ++p) {
          A[ext_mag_flat_index(d, f, ax, t1, t2, p, c1, c2)] = Real(0.0);
        }
      } else if (bt == kExtMagOutflow) {
        const Real v = A[ext_mag_flat_index(d, f, ax, t1, t2, nb, c1, c2)];
        for (int p = 0; p < nb; ++p) {
          A[ext_mag_flat_index(d, f, ax, t1, t2, p, c1, c2)] = v;
        }
      } else if (bt == kExtMagReflecting) {
        for (int p = 0; p < nb; ++p) {
          A[ext_mag_flat_index(d, f, ax, t1, t2, p, c1, c2)] =
              A[ext_mag_flat_index(d, f, ax, t1, t2, 2 * nb - p - 1 + add, c1, c2)];
        }
      }
    } else {
      if (bt == kExtMagInflow) {
        for (int p = 0; p < nb + add; ++p) {
          A[ext_mag_flat_index(d, f, ax, t1, t2, nb + nx_act + p - add, c1, c2)] = Real(0.0);
        }
      } else if (bt == kExtMagOutflow) {
        const Real v = A[ext_mag_flat_index(d, f, ax, t1, t2, nb + nx_act - 1, c1, c2)];
        for (int p = 0; p < nb; ++p) {
          A[ext_mag_flat_index(d, f, ax, t1, t2, nb + nx_act + p, c1, c2)] = v;
        }
      } else if (bt == kExtMagReflecting) {
        for (int p = 0; p < nb; ++p) {
          A[ext_mag_flat_index(d, f, ax, t1, t2, nb + nx_act + p, c1, c2)] =
              A[ext_mag_flat_index(d, f, ax, t1, t2, nb + nx_act - 1 - p - add, c1, c2)];
        }
      }
    }
  }
};

ENZO_END_DECLARE_TARGET

// Host/GPU dispatch entry points implemented in Grid_MhdCtDevice.C.
void launch_center_magnetic_field(const CenterMagDesc &desc, bool run_on_gpu);
void launch_copy_magnetic_field(const CopyMagDesc &desc, bool run_on_gpu);
void launch_project_electric_field(const ProjectMhdCtDesc &desc, bool run_on_gpu);
void launch_project_magnetic_field(const ProjectMhdCtDesc &desc, bool run_on_gpu);
void launch_curl_update_magnetic_field(const CurlUpdateDesc &desc, bool run_on_gpu);
void launch_accum_avg_electric_field(const CurlUpdateDesc &desc, bool run_on_gpu);
void launch_balsara_prolongation(const BalsaraProlongDesc &desc, bool run_on_gpu);
void launch_external_mag_bc_axis(const ExtMagBCAxisDesc &desc, bool run_on_gpu);

}  // namespace enzo::mhd_ct

#endif  // ENZO_MHD_CT_DEVICE_KERNELS_H_
