/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU CONSTRAINED TRANSPORT (UCT / 4TH-ORDER CT)
/
/  PURPOSE:
/    Pure POD, zero-global, zero-allocation target-offloadable kernels
/    for MHD_Li (HydroMethod = 6) with MHD_CT_Method in
/    {CT_UCT_HLL (6), CT_UCT_HLLD (7), CT_FourthOrder (8)}:
/      - 2nd-order and 4th-order face-to-cell magnetic field centering
/      - Continuous staggered face-normal B_n loading & 4th-order
/        transverse face de-averaging
/      - Upwind Constrained Transport (UCT) edge EMF reconstruction
/        from face Riemann induction fluxes (1D plane-wave exact)
/      - 4th-order transverse face-to-edge EMF interpolation and
/        longitudinal edge averaging (Felker & Stone 2018)
/      - Half-comoving (B_tilde = sqrt(a) * B) SSP-RK stage curl update
/
/  REFERENCES:
/    Londrillo & Del Zanna (2004), JCP 195, 17
/    Gardiner & Stone (2005), JCP 205, 509
/    Felker & Stone (2018), JCP 375, 1365
/    Mignone & Del Zanna (2021), JCP 424, 109748
/
/  INVARIANT:
/    Never include EnzoDeviceIntrinsics.h in this header. Only use
/    enzo::is_finite_bits from src/include/EnzoTypes.h.
/
************************************************************************/

#ifndef ENZO_RK_CT_KERNELS_H_
#define ENZO_RK_CT_KERNELS_H_

#include <cstddef>

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "rk/RkTypes.h"

namespace enzo::rk::ct {

ENZO_BEGIN_DECLARE_TARGET

// Computes the linear index into a staggered MagneticField[field] array of dimensions
// (mag_dims[field][0], mag_dims[field][1], mag_dims[field][2]) for padded indices (i, j, k).
// Callers must ensure indices lie within [0, mag_dims[field][d] - 1] along each axis.
inline std::size_t mag_index(const RkGridDesc &gd, int field, int i, int j, int k) noexcept {
  return static_cast<std::size_t>(i) +
         static_cast<std::size_t>(gd.mag_dims[field][0]) *
             (static_cast<std::size_t>(j) +
              static_cast<std::size_t>(gd.mag_dims[field][1]) * static_cast<std::size_t>(k));
}

// Computes the linear index into a staggered ElectricField[edim] array of dimensions
// (elec_dims[edim][0], elec_dims[edim][1], elec_dims[edim][2]) for padded indices (i, j, k).
// Callers must ensure indices lie within [0, elec_dims[edim][d] - 1] along each axis.
inline std::size_t elec_index(const RkGridDesc &gd, int edim, int i, int j, int k) noexcept {
  return static_cast<std::size_t>(i) +
         static_cast<std::size_t>(gd.elec_dims[edim][0]) *
             (static_cast<std::size_t>(j) +
              static_cast<std::size_t>(gd.elec_dims[edim][1]) * static_cast<std::size_t>(k));
}

// Computes the linear index into the cell-centered baryon slab for padded cell coordinates
// (i, j, k). Uses gd.dims[0..1] strides matching Grid_SolveRK2_Batch.C conventions.
inline std::size_t cell_index_ct(const RkGridDesc &gd, int i, int j, int k) noexcept {
  return static_cast<std::size_t>(i) +
         static_cast<std::size_t>(gd.dims[0]) *
             (static_cast<std::size_t>(j) +
              static_cast<std::size_t>(gd.dims[1]) * static_cast<std::size_t>(k));
}

// Computes the active-plus-transverse-halo index into a single axis face-EMF buffer.
// Normal face index f_a lies in [0, active[axis]]; active transverse coordinates (p_t1, p_t2)
// lie in [start[t] - ct_emf_pad, end[t] + ct_emf_pad] for active axes t < gd.rank.
inline std::size_t ct_face_emf_index(const RkGridDesc &gd, int axis, int f_a, int p_t1,
                                     int p_t2) noexcept {
  const int t1 = (axis + 1) % 3;
  const int t2 = (axis + 2) % 3;
  const int pad1 = (t1 < gd.rank) ? gd.ct_emf_pad : 0;
  const int pad2 = (t2 < gd.rank) ? gd.ct_emf_pad : 0;
  int lc[3] = {0, 0, 0};
  lc[axis] = f_a;
  lc[t1] = p_t1 - (gd.start[t1] - pad1);
  lc[t2] = p_t2 - (gd.start[t2] - pad2);
  return static_cast<std::size_t>(lc[0]) +
         static_cast<std::size_t>(gd.ct_emf_dims[axis][0]) *
             (static_cast<std::size_t>(lc[1]) +
              static_cast<std::size_t>(gd.ct_emf_dims[axis][1]) * static_cast<std::size_t>(lc[2]));
}

// Stores (F_D, E_t1 = +F_{B_t2}, E_t2 = -F_{B_t1}) at one face of the padded axis EMF buffer
// in SoA layout: [0] = mass flux (for upwind sign), [1] = E_{(axis+1)%3}, [2] = E_{(axis+2)%3}.
// Sign conventions match Faraday's law E = -v x B and Grid_MHD_Curl.C.
inline void store_ct_face_emf(const RkGridDesc &gd, int axis, int f_a, int p_t1, int p_t2, Real f_d,
                              Real f_bt1, Real f_bt2, Real *ct_emf_buf) noexcept {
  const std::size_t stride = static_cast<std::size_t>(gd.ct_emf_size[axis]);
  const std::size_t idx = ct_face_emf_index(gd, axis, f_a, p_t1, p_t2);
  Real *base = ct_emf_buf + gd.ct_emf_offset[axis];
  base[idx] = f_d;
  base[stride + idx] = f_bt2;
  base[std::size_t(2) * stride + idx] = -f_bt1;
}

// Reads one face-EMF slot (0 = F_D, 1 = E_{(axis+1)%3}, 2 = E_{(axis+2)%3}) from the padded
// axis EMF buffer using global padded coordinates (pi, pj, pk) where coord[axis] is a face index.
inline Real load_ct_face_emf_pad(const RkGridDesc &gd, int axis, int slot, int pi, int pj, int pk,
                                 const Real *ct_emf_buf) noexcept {
  const int p[3] = {pi, pj, pk};
  const int t1 = (axis + 1) % 3;
  const int t2 = (axis + 2) % 3;
  const int f_a = p[axis] - gd.start[axis];
  const std::size_t stride = static_cast<std::size_t>(gd.ct_emf_size[axis]);
  const std::size_t idx = ct_face_emf_index(gd, axis, f_a, p[t1], p[t2]);
  return ct_emf_buf[gd.ct_emf_offset[axis] + static_cast<std::size_t>(slot) * stride + idx];
}

// Computes the populated cell-index bounds [g_lo, g_hi] along `axis`, respecting
// trimmed HP effective ghost depth gd.eff_nghost when active.
inline void ct_populated_bounds(const RkGridDesc &gd, int axis, int &g_lo, int &g_hi) noexcept {
  const int eff_g = (gd.eff_nghost > 0) ? gd.eff_nghost : gd.start[axis];
  g_lo = (gd.start[axis] - eff_g > 0) ? (gd.start[axis] - eff_g) : 0;
  g_hi = (gd.end[axis] + eff_g < gd.dims[axis] - 1) ? (gd.end[axis] + eff_g) : (gd.dims[axis] - 1);
}

// Computes the cell-centered magnetic field vector (bx_out, by_out, bz_out) from staggered
// MagneticField[0..2] at active padded cell (i, j, k). For active axes (d < gd.rank):
//   - 2nd-order: 0.5 * (B_{i-1/2} + B_{i+1/2})
//   - 4th-order (Felker & Stone 2018 Eq. 26):
//       interior (start < c < end): (-B_{-1/2} + 13*B_{1/2} + 13*B_{3/2} - B_{5/2}) / 24
//       left boundary (c == start, active >= 3): (9*B_0 + 19*B_1 - 5*B_2 + B_3) / 24
//       right boundary (c == end, active >= 3): (B_{-2} - 5*B_{-1} + 19*B_0 + 9*B_1) / 24
//     reading strictly updated active faces [start, end + 1] without stale ghost faces.
// Flat axes (d >= gd.rank) copy B directly without stepping out of bounds.
inline void center_mag_field_ct_cell(const RkGridDesc &gd, int i, int j, int k, bool use_4th_order,
                                     Real &bx_out, Real &by_out, Real &bz_out) noexcept {
  const int c[3] = {i, j, k};
  Real b_out[3] = {Real(0.0), Real(0.0), Real(0.0)};
  for (int d = 0; d < 3; ++d) {
    const Real *bf = gd.mag_slab[d];
    if (bf == nullptr) {
      continue;
    }
    const std::size_t s_d = (d == 0) ? std::size_t(1)
                                     : ((d == 1) ? static_cast<std::size_t>(gd.mag_dims[d][0])
                                                 : static_cast<std::size_t>(gd.mag_dims[d][0]) *
                                                       static_cast<std::size_t>(gd.mag_dims[d][1]));
    const std::size_t idx0 = mag_index(gd, d, i, j, k);
    if (d >= gd.rank) {
      b_out[d] = bf[idx0];
    } else if (use_4th_order && c[d] > gd.start[d] && c[d] < gd.end[d]) {
      b_out[d] = (-bf[idx0 - s_d] + Real(13.0) * (bf[idx0] + bf[idx0 + s_d]) -
                  bf[idx0 + std::size_t(2) * s_d]) *
                 Real(1.0 / 24.0);
    } else if (use_4th_order && gd.active[d] >= 3 && c[d] == gd.start[d]) {
      b_out[d] = (Real(9.0) * bf[idx0] + Real(19.0) * bf[idx0 + s_d] -
                  Real(5.0) * bf[idx0 + std::size_t(2) * s_d] + bf[idx0 + std::size_t(3) * s_d]) *
                 Real(1.0 / 24.0);
    } else if (use_4th_order && gd.active[d] >= 3 && c[d] == gd.end[d]) {
      b_out[d] = (bf[idx0 - std::size_t(2) * s_d] - Real(5.0) * bf[idx0 - s_d] +
                  Real(19.0) * bf[idx0] + Real(9.0) * bf[idx0 + s_d]) *
                 Real(1.0 / 24.0);
    } else {
      b_out[d] = Real(0.5) * (bf[idx0] + bf[idx0 + s_d]);
    }
  }
  bx_out = b_out[0];
  by_out = b_out[1];
  bz_out = b_out[2];
}

// Evaluates continuous staggered face-normal magnetic field B_n on face f_idx along axis
// (padded index p_a = f_idx + gd.start[axis]) with transverse base coordinates
// (base_i, base_j, base_k). Both left and right Riemann states share this exact value.
// For CT_FourthOrder on rank >= 2, applies 4th-order transverse face de-averaging
//   B_n^pt = <B_n> - (1/24) sum_{t != axis} (<B_n>_{t-1} - 2<B_n>_t + <B_n>_{t+1})
// whenever transverse neighbors fit inside populated [g_lo, g_hi] ghost bounds.
inline Real load_staggered_face_bn(const RkGridDesc &gd, int axis, int base_i, int base_j,
                                   int base_k, int f_idx, bool use_4th_order) noexcept {
  const Real *bf = gd.mag_slab[axis];
  if (bf == nullptr) {
    return Real(0.0);
  }
  int p[3] = {base_i, base_j, base_k};
  p[axis] = f_idx + gd.start[axis];
  const int max_a = gd.mag_dims[axis][axis] - 1;
  if (p[axis] < 0) {
    p[axis] = 0;
  } else if (p[axis] > max_a) {
    p[axis] = max_a;
  }
  const std::size_t idx0 = mag_index(gd, axis, p[0], p[1], p[2]);
  Real bn = bf[idx0];
  if (!use_4th_order || gd.rank < 2) {
    return bn;
  }
  Real lap = Real(0.0);
  for (int m = 1; m <= 2; ++m) {
    const int t = (axis + m) % 3;
    if (t >= gd.rank) {
      continue;
    }
    int g_lo = 0, g_hi = gd.mag_dims[axis][t] - 1;
    ct_populated_bounds(gd, t, g_lo, g_hi);
    if (g_hi > gd.mag_dims[axis][t] - 1) {
      g_hi = gd.mag_dims[axis][t] - 1;
    }
    if (p[t] <= g_lo || p[t] >= g_hi) {
      continue;
    }
    const std::size_t st = (t == 0)
                               ? std::size_t(1)
                               : ((t == 1) ? static_cast<std::size_t>(gd.mag_dims[axis][0])
                                           : static_cast<std::size_t>(gd.mag_dims[axis][0]) *
                                                 static_cast<std::size_t>(gd.mag_dims[axis][1]));
    lap += (bf[idx0 - st] - Real(2.0) * bn + bf[idx0 + st]);
  }
  const Real bn_pt = bn - Real(1.0 / 24.0) * lap;
  return enzo::is_finite_bits(bn_pt) ? bn_pt : bn;
}

// Computes the cell-centered ideal-MHD electric field component E_{edim} = -(v x B)_{edim}
// = v_{a2} * B_{a1} - v_{a1} * B_{a2} at padded cell (pi, pj, pk), matching
// Grid_ComputeElectricField.C sign conventions exactly.
inline Real cell_centered_emf_comp(const RkGridDesc &gd, const RkStageParams &sp, int edim, int pi,
                                   int pj, int pk) noexcept {
  const auto &eq = sp.eq;
  const int a1 = (edim + 1) % 3;
  const int a2 = (edim + 2) % 3;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const std::size_t cidx = cell_index_ct(gd, pi, pj, pk);
  const int fv[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
  const int fb[3] = {gd.bf_map[eq.iBx], gd.bf_map[eq.iBy], gd.bf_map[eq.iBz]};
  const Real v1 = (fv[a1] >= 0) ? slab[static_cast<std::size_t>(fv[a1]) * fs + cidx] : Real(0.0);
  const Real v2 = (fv[a2] >= 0) ? slab[static_cast<std::size_t>(fv[a2]) * fs + cidx] : Real(0.0);
  const Real b1 = (fb[a1] >= 0) ? slab[static_cast<std::size_t>(fb[a1]) * fs + cidx] : Real(0.0);
  const Real b2 = (fb[a2] >= 0) ? slab[static_cast<std::size_t>(fb[a2]) * fs + cidx] : Real(0.0);
  return v2 * b1 - v1 * b2;
}

// Helper loading conserved (rho, rho*v1, rho*v2, B1, B2) at padded cell index `idx`
// without lambda captures (keeps NVPTX kernels free of __kmpc_alloc_shared heap calls).
inline void load_ct_cons_emf_cell(const Real *slab, std::size_t fs, int fd, int f_v1, int f_v2,
                                  int f_b1, int f_b2, std::size_t idx, Real &rho, Real &m1,
                                  Real &m2, Real &b1, Real &b2) noexcept {
  rho = slab[static_cast<std::size_t>(fd) * fs + idx];
  const Real v1 = (f_v1 >= 0) ? slab[static_cast<std::size_t>(f_v1) * fs + idx] : Real(0.0);
  const Real v2 = (f_v2 >= 0) ? slab[static_cast<std::size_t>(f_v2) * fs + idx] : Real(0.0);
  m1 = rho * v1;
  m2 = rho * v2;
  b1 = (f_b1 >= 0) ? slab[static_cast<std::size_t>(f_b1) * fs + idx] : Real(0.0);
  b2 = (f_b2 >= 0) ? slab[static_cast<std::size_t>(f_b2) * fs + idx] : Real(0.0);
}

// Computes the 4th-order pointwise cell-center ideal-MHD electric field E_{edim}^pt at padded
// cell (pi, pj, pk) by de-averaging conserved (rho, rho*v_{a1}, rho*v_{a2}, B_{a1}, B_{a2})
// across all active axes d < gd.rank via U^pt = <U> - (1/24) sum_d Delta_d^2 <U>, eliminating
// the O(h^2) Jensen commutator error (<v2><B1> - <v1><B2> vs. v2^pt*B1^pt - v1^pt*B2^pt).
// Falls back cleanly to cell_centered_emf_comp if rho_pt <= small_rho or non-finite.
inline Real cell_centered_emf_comp_pt(const RkGridDesc &gd, const RkStageParams &sp, int edim,
                                      int pi, int pj, int pk) noexcept {
  const auto &eq = sp.eq;
  const int a1 = (edim + 1) % 3;
  const int a2 = (edim + 2) % 3;
  const Real *slab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const int fd = gd.bf_map[eq.iden];
  const int fv[3] = {gd.bf_map[eq.ivx], gd.bf_map[eq.ivy], gd.bf_map[eq.ivz]};
  const int fb[3] = {gd.bf_map[eq.iBx], gd.bf_map[eq.iBy], gd.bf_map[eq.iBz]};
  const int f_v1 = fv[a1];
  const int f_v2 = fv[a2];
  const int f_b1 = fb[a1];
  const int f_b2 = fb[a2];
  const std::size_t strides[3] = {
      std::size_t(1), static_cast<std::size_t>(gd.dims[0]),
      static_cast<std::size_t>(gd.dims[0]) * static_cast<std::size_t>(gd.dims[1])};
  const int c[3] = {pi, pj, pk};
  const std::size_t cidx = cell_index_ct(gd, pi, pj, pk);

  // Compute discrete 2nd-order Laplacian of conserved (rho, rho*v, B) to deconvolve cell means.
  Real rho0 = Real(0.0), m1_0 = Real(0.0), m2_0 = Real(0.0), b1_0 = Real(0.0), b2_0 = Real(0.0);
  load_ct_cons_emf_cell(slab, fs, fd, f_v1, f_v2, f_b1, f_b2, cidx, rho0, m1_0, m2_0, b1_0, b2_0);
  Real l_rho = Real(0.0), l_m1 = Real(0.0), l_m2 = Real(0.0), l_b1 = Real(0.0), l_b2 = Real(0.0);
  for (int d = 0; d < gd.rank; ++d) {
    int g_lo = 0, g_hi = gd.dims[d] - 1;
    ct_populated_bounds(gd, d, g_lo, g_hi);
    if (c[d] <= g_lo || c[d] >= g_hi) {
      continue;
    }
    const std::size_t sd = strides[d];
    Real rm, m1m, m2m, b1m, b2m;
    Real rp, m1p, m2p, b1p, b2p;
    load_ct_cons_emf_cell(slab, fs, fd, f_v1, f_v2, f_b1, f_b2, cidx - sd, rm, m1m, m2m, b1m, b2m);
    load_ct_cons_emf_cell(slab, fs, fd, f_v1, f_v2, f_b1, f_b2, cidx + sd, rp, m1p, m2p, b1p, b2p);
    l_rho += (rm - Real(2.0) * rho0 + rp);
    l_m1 += (m1m - Real(2.0) * m1_0 + m1p);
    l_m2 += (m2m - Real(2.0) * m2_0 + m2p);
    l_b1 += (b1m - Real(2.0) * b1_0 + b1p);
    l_b2 += (b2m - Real(2.0) * b2_0 + b2p);
  }
  const Real c24 = Real(1.0 / 24.0);
  const Real rho_pt = rho0 - c24 * l_rho;
  if (!enzo::is_finite_bits(rho_pt) || !(rho_pt > sp.small_rho)) {
    return cell_centered_emf_comp(gd, sp, edim, pi, pj, pk);
  }
  const Real inv_rho = Real(1.0) / rho_pt;
  const Real v1_pt = (m1_0 - c24 * l_m1) * inv_rho;
  const Real v2_pt = (m2_0 - c24 * l_m2) * inv_rho;
  const Real b1_pt = b1_0 - c24 * l_b1;
  const Real b2_pt = b2_0 - c24 * l_b2;
  const Real e_pt = v2_pt * b1_pt - v1_pt * b2_pt;
  return enzo::is_finite_bits(e_pt) ? e_pt : cell_centered_emf_comp(gd, sp, edim, pi, pj, pk);
}

// Helper for 2nd-order upwind Gardiner & Stone (2005) / UCT edge EMF derivative term:
// selects left difference when face mass flux fd > 0, right difference when fd < 0,
// and symmetric average when fd == 0. Pure scalar helper with zero allocations.
inline Real upwind_emf_diff(Real fd, Real diff_pos, Real diff_neg) noexcept {
  if (fd > Real(0.0)) {
    return diff_pos;
  }
  if (fd < Real(0.0)) {
    return diff_neg;
  }
  return Real(0.5) * (diff_pos + diff_neg);
}

// Evaluates the 2nd-order upwind CT edge EMF E_{edim}^pt at padded edge (pi, pj, pk) using
// surrounding Riemann induction fluxes stored in ct_emf_buf and cell-centered EMFs.
// Handles 1D (gd.rank == 1), 2.5D (gd.rank == 2), and 3D (gd.rank == 3) flat axes cleanly;
// reduces identically to the 1D Riemann induction flux on any planar 1D wave.
inline Real compute_ct_edge_emf_2nd(const RkGridDesc &gd, const RkStageParams &sp, int edim, int pi,
                                    int pj, int pk, const Real *ct_emf_buf) noexcept {
  const int a1 = (edim + 1) % 3;
  const int a2 = (edim + 2) % 3;
  const bool act1 = (a1 < gd.rank);
  const bool act2 = (a2 < gd.rank);
  if (!act1 && !act2) {
    return Real(0.0);
  }
  const int p[3] = {pi, pj, pk};
  if (act1 && !act2) {
    // Only a1 is active: E_{edim} equals the a1-face EMF E_{edim} = -F_{B_a2}^{a1} (slot 2).
    return load_ct_face_emf_pad(gd, a1, 2, p[0], p[1], p[2], ct_emf_buf);
  }
  if (!act1 && act2) {
    // Only a2 is active: E_{edim} equals the a2-face EMF E_{edim} = +F_{B_a1}^{a2} (slot 1).
    return load_ct_face_emf_pad(gd, a2, 1, p[0], p[1], p[2], ct_emf_buf);
  }

  // Both a1 and a2 are active: gather 4 surrounding face EMFs, mass fluxes, and 4 cell EMFs.
  int q1m[3] = {p[0], p[1], p[2]};
  q1m[a2] -= 1;
  int q2m[3] = {p[0], p[1], p[2]};
  q2m[a1] -= 1;

  const Real e1_p = load_ct_face_emf_pad(gd, a1, 2, p[0], p[1], p[2], ct_emf_buf);
  const Real e1_m = load_ct_face_emf_pad(gd, a1, 2, q1m[0], q1m[1], q1m[2], ct_emf_buf);
  const Real fd1_p = load_ct_face_emf_pad(gd, a1, 0, p[0], p[1], p[2], ct_emf_buf);
  const Real fd1_m = load_ct_face_emf_pad(gd, a1, 0, q1m[0], q1m[1], q1m[2], ct_emf_buf);

  const Real e2_p = load_ct_face_emf_pad(gd, a2, 1, p[0], p[1], p[2], ct_emf_buf);
  const Real e2_m = load_ct_face_emf_pad(gd, a2, 1, q2m[0], q2m[1], q2m[2], ct_emf_buf);
  const Real fd2_p = load_ct_face_emf_pad(gd, a2, 0, p[0], p[1], p[2], ct_emf_buf);
  const Real fd2_m = load_ct_face_emf_pad(gd, a2, 0, q2m[0], q2m[1], q2m[2], ct_emf_buf);

  int cmm[3] = {p[0], p[1], p[2]};
  cmm[a1] -= 1;
  cmm[a2] -= 1;
  const Real ec_pp = cell_centered_emf_comp(gd, sp, edim, p[0], p[1], p[2]);
  const Real ec_mp = cell_centered_emf_comp(gd, sp, edim, q2m[0], q2m[1], q2m[2]);
  const Real ec_pm = cell_centered_emf_comp(gd, sp, edim, q1m[0], q1m[1], q1m[2]);
  const Real ec_mm = cell_centered_emf_comp(gd, sp, edim, cmm[0], cmm[1], cmm[2]);

  const Real de1_m = upwind_emf_diff(fd1_m, e2_m - ec_mm, e2_p - ec_pm);
  const Real de1_p = upwind_emf_diff(fd1_p, e2_m - ec_mp, e2_p - ec_pp);
  const Real de2_m = upwind_emf_diff(fd2_m, e1_m - ec_mm, e1_p - ec_mp);
  const Real de2_p = upwind_emf_diff(fd2_p, e1_m - ec_pm, e1_p - ec_pp);

  return Real(0.25) * (e1_m + e1_p + e2_m + e2_p + de1_m + de1_p + de2_m + de2_p);
}

// Evaluates the edge EMF E_{edim} at padded edge (pi, pj, pk) for both 2nd-order UCT
// (CT_UCT_HLL / CT_UCT_HLLD) and 4th-order CT (CT_FourthOrder).
// For CT_FourthOrder with both orthogonal axes active:
//   - When use_transverse_lap != 0 (deconv): ct_emf_buf holds transverse face averages, so
//     e1_e and e2_e use deconvolution weights (-1, 7, 7, -1)/12 (already line-averaged along
//     edim in 3D), while ec_e interpolates de-averaged pointwise cell EMFs via Lagrange
//     weights (-1, 9, 9, -1)/16 plus +(1/24) Delta_edim^2 in 3D to match line averages.
//   - When use_transverse_lap == 0: e1_e, e2_e, and ec_e all use Lagrange (-1, 9, 9, -1)/16
//     on pointwise fluxes/EMFs, and finalize_ct_edge_emf applies +(1/24) Delta_edim^2 in 3D.
// Respects populated effective ghost bounds [g_lo, g_hi] and falls back cleanly to 2nd-order
// UCT if stencils exit populated bounds or produce non-finite data.
inline Real compute_ct_edge_emf_pt(const RkGridDesc &gd, const RkStageParams &sp, int edim, int pi,
                                   int pj, int pk, const Real *ct_emf_buf) noexcept {
  const bool use_4th = (sp.ct_method == CT_FourthOrder && sp.fallback == 0);
  const int a1 = (edim + 1) % 3;
  const int a2 = (edim + 2) % 3;
  if (!use_4th || a1 >= gd.rank || a2 >= gd.rank || gd.ct_emf_pad < 2) {
    return compute_ct_edge_emf_2nd(gd, sp, edim, pi, pj, pk, ct_emf_buf);
  }
  const int p[3] = {pi, pj, pk};
  const int c1_lo = p[a1] - 2;
  const int c1_hi = p[a1] + 1;
  const int c2_lo = p[a2] - 2;
  const int c2_hi = p[a2] + 1;
  int g1_lo = 0, g1_hi = gd.dims[a1] - 1;
  int g2_lo = 0, g2_hi = gd.dims[a2] - 1;
  ct_populated_bounds(gd, a1, g1_lo, g1_hi);
  ct_populated_bounds(gd, a2, g2_lo, g2_hi);
  const bool deconv = (sp.use_transverse_lap != 0);
  const int need_pad = deconv ? 1 : 0;
  if (c1_lo - need_pad < g1_lo || c1_hi + need_pad > g1_hi || c2_lo - need_pad < g2_lo ||
      c2_hi + need_pad > g2_hi || c2_lo < gd.start[a2] - gd.ct_emf_pad ||
      c2_hi > gd.end[a2] + gd.ct_emf_pad || c1_lo < gd.start[a1] - gd.ct_emf_pad ||
      c1_hi > gd.end[a1] + gd.ct_emf_pad) {
    return compute_ct_edge_emf_2nd(gd, sp, edim, pi, pj, pk, ct_emf_buf);
  }
  int ge_lo = 0, ge_hi = gd.dims[edim] - 1;
  if (deconv && edim < gd.rank) {
    ct_populated_bounds(gd, edim, ge_lo, ge_hi);
    if (p[edim] - 1 < ge_lo || p[edim] + 1 > ge_hi) {
      return compute_ct_edge_emf_2nd(gd, sp, edim, pi, pj, pk, ct_emf_buf);
    }
  }

  // Evaluate 4th-order transverse-interpolated face EMFs and 4x4 cell-centered EMF at edge.
  const Real wf0 = deconv ? Real(-1.0 / 12.0) : Real(-1.0 / 16.0);
  const Real wf1 = deconv ? Real(7.0 / 12.0) : Real(9.0 / 16.0);
  const Real wf[4] = {wf0, wf1, wf1, wf0};
  const Real wl[4] = {Real(-1.0 / 16.0), Real(9.0 / 16.0), Real(9.0 / 16.0), Real(-1.0 / 16.0)};

  Real e1_e = Real(0.0);
  Real e2_e = Real(0.0);
  Real ec_e = Real(0.0);
  for (int m = 0; m < 4; ++m) {
    int q1[3] = {p[0], p[1], p[2]};
    q1[a2] = p[a2] + (m - 2);
    e1_e += wf[m] * load_ct_face_emf_pad(gd, a1, 2, q1[0], q1[1], q1[2], ct_emf_buf);

    int q2[3] = {p[0], p[1], p[2]};
    q2[a1] = p[a1] + (m - 2);
    e2_e += wf[m] * load_ct_face_emf_pad(gd, a2, 1, q2[0], q2[1], q2[2], ct_emf_buf);

    Real row_c = Real(0.0);
    for (int n = 0; n < 4; ++n) {
      int qc[3] = {p[0], p[1], p[2]};
      qc[a1] = p[a1] + (m - 2);
      qc[a2] = p[a2] + (n - 2);
      const Real ec_val = deconv ? cell_centered_emf_comp_pt(gd, sp, edim, qc[0], qc[1], qc[2])
                                 : cell_centered_emf_comp(gd, sp, edim, qc[0], qc[1], qc[2]);
      row_c += wl[n] * ec_val;
    }
    ec_e += wl[m] * row_c;
  }
  // In 3D with transverse-averaged face fluxes, e1_e and e2_e are already line-averaged along
  // edim; add +(1/24) Delta_edim^2 of the edge-centered 2x2 cell EMF to ec_e to match.
  if (deconv && edim < gd.rank) {
    Real ec_l[3] = {Real(0.0), Real(0.0), Real(0.0)};
    for (int dl = -1; dl <= 1; ++dl) {
      Real acc = Real(0.0);
      for (int m = -1; m <= 0; ++m) {
        for (int n = -1; n <= 0; ++n) {
          int qc[3] = {p[0], p[1], p[2]};
          qc[edim] = p[edim] + dl;
          qc[a1] = p[a1] + m;
          qc[a2] = p[a2] + n;
          acc += cell_centered_emf_comp(gd, sp, edim, qc[0], qc[1], qc[2]);
        }
      }
      ec_l[dl + 1] = Real(0.25) * acc;
    }
    ec_e += Real(1.0 / 24.0) * (ec_l[0] - Real(2.0) * ec_l[1] + ec_l[2]);
  }
  const Real e_val = e1_e + e2_e - ec_e;
  if (!enzo::is_finite_bits(e_val)) {
    return compute_ct_edge_emf_2nd(gd, sp, edim, pi, pj, pk, ct_emf_buf);
  }
  return e_val;
}

// Computes active edge loop bounds for ElectricField[edim], optionally expanded by longitudinal
// pad_long along active edim (for 4th-order edge-averaging stencil l-1, l, l+1).
// Guarantees identical sibling-seam edge coverage across MPI and AMR patches.
inline void ct_active_edge_bounds(const RkGridDesc &gd, int edim, int pad_long, int lo[3],
                                  int hi[3]) noexcept {
  for (int d = 0; d < 3; ++d) {
    if (d >= gd.rank) {
      lo[d] = gd.start[d];
      hi[d] = gd.end[d];
    } else if (d == edim) {
      lo[d] = gd.start[d] - pad_long;
      hi[d] = gd.end[d] + pad_long;
    } else {
      lo[d] = gd.start[d];
      hi[d] = gd.end[d] + 1;
    }
  }
}

// Computes the flat index into a per-edge-component scratch array spanning [lo[d], hi[d]].
// Used identically for both pointwise e_pt_buf and finalized e_stage_buf arrays.
inline std::size_t ct_edge_buf_index(const int lo[3], const int hi[3], int pi, int pj,
                                     int pk) noexcept {
  const int nx = hi[0] - lo[0] + 1;
  const int ny = hi[1] - lo[1] + 1;
  return static_cast<std::size_t>(pi - lo[0]) +
         static_cast<std::size_t>(nx) *
             (static_cast<std::size_t>(pj - lo[1]) +
              static_cast<std::size_t>(ny) * static_cast<std::size_t>(pk - lo[2]));
}

// Finalizes one active stage edge EMF at padded edge (pi, pj, pk) by optionally applying
// 4th-order longitudinal edge averaging <E> = E^pt + (1/24)*(E^pt(l-1) - 2*E^pt(l) + E^pt(l+1))
// for CT_FourthOrder (3D, when use_transverse_lap == 0 so face fluxes are not yet longitudinally
// averaged), scaling by dt / sqrt(a_stage) to match Grid_MHD_UpdateMagneticField.C half-comoving
// conventions, and storing the result in e_stage_buf without mutating ElectricField yet.
inline void finalize_ct_edge_emf(const RkGridDesc &gd, const RkStageParams &sp, int edim, int pi,
                                 int pj, int pk, int pt_pad_long, const Real *e_pt_buf,
                                 Real *e_stage_buf) noexcept {
  int pt_lo[3] = {}, pt_hi[3] = {};
  int st_lo[3] = {}, st_hi[3] = {};
  ct_active_edge_bounds(gd, edim, pt_pad_long, pt_lo, pt_hi);
  ct_active_edge_bounds(gd, edim, 0, st_lo, st_hi);

  const std::size_t c_idx = ct_edge_buf_index(pt_lo, pt_hi, pi, pj, pk);
  Real e_val = e_pt_buf[gd.ct_estage_offset[edim] + c_idx];
  const bool use_4th = (sp.ct_method == CT_FourthOrder && sp.fallback == 0);
  const int a1 = (edim + 1) % 3;
  const int a2 = (edim + 2) % 3;
  // Apply longitudinal edge averaging only in 3D when face fluxes are pointwise
  // (sp.use_transverse_lap == 0); transverse-averaged 3D fluxes are already line-averaged.
  if (use_4th && sp.use_transverse_lap == 0 && pt_pad_long >= 1 && edim < gd.rank && a1 < gd.rank &&
      a2 < gd.rank) {
    int pm[3] = {pi, pj, pk};
    int pp[3] = {pi, pj, pk};
    pm[edim] -= 1;
    pp[edim] += 1;
    const Real em =
        e_pt_buf[gd.ct_estage_offset[edim] + ct_edge_buf_index(pt_lo, pt_hi, pm[0], pm[1], pm[2])];
    const Real ep =
        e_pt_buf[gd.ct_estage_offset[edim] + ct_edge_buf_index(pt_lo, pt_hi, pp[0], pp[1], pp[2])];
    const Real e_avg = e_val + Real(1.0 / 24.0) * (em - Real(2.0) * e_val + ep);
    if (enzo::is_finite_bits(e_avg)) {
      e_val = e_avg;
    }
  }
  const Real inv_sqrt_a =
      (sp.comoving != 0) ? static_cast<Real>(FLOAT(1.0) / enzo::sqrt(gd.a_stage)) : Real(1.0);
  const Real e_stage = e_val * gd.dt * inv_sqrt_a;
  const std::size_t s_idx = ct_edge_buf_index(st_lo, st_hi, pi, pj, pk);
  e_stage_buf[gd.ct_estage_offset[edim] + s_idx] = e_stage;
}

// Accumulates sp.flux_coef * e_stage into ElectricField[edim] at active edge (pi, pj, pk).
// Invoked after FOFC completes so FOFC sees stage-input fields untouched.
inline void accum_ct_edge_emf_to_elec(const RkGridDesc &gd, const RkStageParams &sp, int edim,
                                      int pi, int pj, int pk, const Real *e_stage_buf) noexcept {
  if (gd.elec_slab[edim] == nullptr) {
    return;
  }
  int st_lo[3] = {}, st_hi[3] = {};
  ct_active_edge_bounds(gd, edim, 0, st_lo, st_hi);
  const std::size_t s_idx = ct_edge_buf_index(st_lo, st_hi, pi, pj, pk);
  gd.elec_slab[edim][elec_index(gd, edim, pi, pj, pk)] +=
      sp.flux_coef * e_stage_buf[gd.ct_estage_offset[edim] + s_idx];
}

// Advances one staggered MagneticField[dimX] face at padded index (pi, pj, pk) through the
// current SSP-RK stage using half-comoving variables B_tilde = sqrt(a) * B:
//   B_tilde^{next} = c1 * sqrt(a_n) * B_old + (1 - c1) * sqrt(a_cur) * B_cur - c2 * curl(e_stage)
//   B^{next}       = B_tilde^{next} / sqrt(a_next)
// Sign conventions match Grid_MHD_Curl.C exactly. Because curl is linear, the final stage
// equals (sqrt(a_n)*B_old - curl(ElectricField)) / sqrt(a_np1) to machine precision, matching
// Grid_MHD_UpdateMagneticField.C after UpdateFromFinerGrids. Returns 1 on non-finite B_new.
inline int update_staggered_mag_field_ct_cell(const RkGridDesc &gd, const RkStageParams &sp,
                                              int dimX, int pi, int pj, int pk,
                                              const Real *e_stage_buf) noexcept {
  if (gd.rank == 1 && dimX == 0) {
    return 0;
  }
  const int dimY = (dimX + 1) % 3;
  const int dimZ = (dimX + 2) % 3;
  const int p[3] = {pi, pj, pk};

  Real curl = Real(0.0);
  if (dimY < gd.rank) {
    int lo[3] = {}, hi[3] = {};
    ct_active_edge_bounds(gd, dimZ, 0, lo, hi);
    int p2[3] = {p[0], p[1], p[2]};
    p2[dimY] += 1;
    const Real e1 =
        e_stage_buf[gd.ct_estage_offset[dimZ] + ct_edge_buf_index(lo, hi, p[0], p[1], p[2])];
    const Real e2 =
        e_stage_buf[gd.ct_estage_offset[dimZ] + ct_edge_buf_index(lo, hi, p2[0], p2[1], p2[2])];
    curl += static_cast<Real>(FLOAT(1.0) / gd.cell_width[dimY]) * (e2 - e1);
  }
  if (dimZ < gd.rank) {
    int lo[3] = {}, hi[3] = {};
    ct_active_edge_bounds(gd, dimY, 0, lo, hi);
    int p2[3] = {p[0], p[1], p[2]};
    p2[dimZ] += 1;
    const Real e3 =
        e_stage_buf[gd.ct_estage_offset[dimY] + ct_edge_buf_index(lo, hi, p[0], p[1], p[2])];
    const Real e4 =
        e_stage_buf[gd.ct_estage_offset[dimY] + ct_edge_buf_index(lo, hi, p2[0], p2[1], p2[2])];
    curl -= static_cast<Real>(FLOAT(1.0) / gd.cell_width[dimZ]) * (e4 - e3);
  }

  // Combine half-comoving sqrt(a)*B with SSP-RK / RK4 accumulator weights and rescale by 1/sqrt(a).
  const std::size_t bidx = mag_index(gd, dimX, pi, pj, pk);
  const Real b_old = gd.old_mag_slab[dimX][bidx];
  const Real b_cur = gd.mag_slab[dimX][bidx];
  const Real sq_an = (sp.comoving != 0) ? static_cast<Real>(enzo::sqrt(gd.a_n)) : Real(1.0);
  const Real sq_ac = (sp.comoving != 0) ? static_cast<Real>(enzo::sqrt(gd.a_cur)) : Real(1.0);
  const Real inv_sq_anext =
      (sp.comoving != 0) ? static_cast<Real>(FLOAT(1.0) / enzo::sqrt(gd.a_next)) : Real(1.0);
  const Real b_tilde_cur = sq_ac * b_cur;
  Real *b_acc = gd.b_acc_slab[dimX];
  const bool use_acc = (sp.use_acc_as_base != 0 && b_acc != nullptr);
  const Real b_tilde_base = use_acc ? b_acc[bidx] : (sq_an * b_old);
  const Real b_tilde_new = sp.c1 * b_tilde_base + sp.u_cur_coef * b_tilde_cur - sp.c2 * curl;
  const Real b_new = b_tilde_new * inv_sq_anext;
  if (!enzo::is_finite_bits(b_new)) {
    return 1;
  }
  if (b_acc != nullptr) {
    if (sp.acc_init_u != Real(0.0)) {
      b_acc[bidx] = sp.acc_init_u * b_tilde_cur;
    } else if (sp.acc_add_u != Real(0.0) || sp.acc_add_du != Real(0.0)) {
      b_acc[bidx] += sp.acc_add_u * b_tilde_cur - sp.acc_add_du * curl;
    } else if (sp.acc_set_new != Real(0.0)) {
      b_acc[bidx] = sp.acc_set_new * b_tilde_new;
    }
  }
  // Accumulate divergence-free physical-unit CT stage slopes (including -0.5*dadt/a drag).
  if (sp.record_dense_output != 0 && gd.dense_mag_s0_slab[dimX] != nullptr &&
      gd.dense_mag_s1_slab[dimX] != nullptr) {
    const Real d0 = sp.dense_d0;
    const Real d1 = sp.dense_d1;
    if (d0 != Real(0.0) || d1 != Real(0.0)) {
      const Real inv_sq_ast =
          (sp.comoving != 0) ? static_cast<Real>(FLOAT(1.0) / enzo::sqrt(gd.a_stage)) : Real(1.0);
      const Real comov_drag =
          (sp.comoving != 0)
              ? static_cast<Real>(FLOAT(-0.5) * gd.dadt_stage * gd.dt / gd.a_stage) * b_cur
              : Real(0.0);
      const Real db_stage = -inv_sq_ast * curl + comov_drag;
      if (sp.stage == 0) {
        gd.dense_mag_s0_slab[dimX][bidx] = d0 * db_stage;
        gd.dense_mag_s1_slab[dimX][bidx] = d1 * db_stage;
      } else {
        if (d0 != Real(0.0)) {
          gd.dense_mag_s0_slab[dimX][bidx] += d0 * db_stage;
        }
        if (d1 != Real(0.0)) {
          gd.dense_mag_s1_slab[dimX][bidx] += d1 * db_stage;
        }
      }
    }
  }
  gd.mag_slab[dimX][bidx] = b_new;
  return 0;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::ct

#endif  // ENZO_RK_CT_KERNELS_H_
