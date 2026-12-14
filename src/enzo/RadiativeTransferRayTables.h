/***********************************************************************
/
/  RADIATIVE TRANSFER RAY TABLES & AMANATIDES-WOO DDA HELPERS
/
/  PURPOSE:
/    1. Precomputed multi-level HEALPix NESTED direction / inverse-direction
/       lookup table (levels 0..6 cached in L3, seamless pix2vec_nest64
/       fallback for levels 7..29) plus analytical per-level split factors.
/    2. Pointer-free flat SuperSourceTable indexed by LeafID for O(1)
/       source-clustering lookups without host pointers in ray SoA buffers.
/    3. Numerically stable optical-depth attenuation and Amanatides & Woo
/       (1987) 3D DDA stepping helpers shared by the transport kernel and
/       unit tests.
/
************************************************************************/
#ifndef __RADIATIVE_TRANSFER_RAY_TABLES_H
#define __RADIATIVE_TRANSFER_RAY_TABLES_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTypes.h"
#include "RadiativeTransferHealpixRoutines64.h"

struct SuperSourceEntry;

namespace enzo_rt {

inline constexpr std::int32_t kMaxHealpixLevel = 29;
inline constexpr std::int32_t kMaxCachedHealpixLevel = 6;
inline constexpr std::size_t kCachedHealpixEntries = 65532;  // sum_{l=0}^6 12*4^l

inline constexpr enzo::Coord DirZeroTol() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-6) : enzo::Coord(1.0e-14);
}

inline constexpr enzo::Coord RelTol() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-5) : enzo::Coord(1.0e-12);
}

inline constexpr enzo::Coord ProbeFrac() noexcept {
  return (sizeof(enzo::Coord) == 4) ? enzo::Coord(1.0e-4) : enzo::Coord(1.0e-6);
}

inline constexpr enzo::Coord HugeRayDist() noexcept {
  return enzo::Coord(1.0e30);
}

// Fast, cancellation-free attenuation fraction (1 - exp(-tau)).
// Uses a 7th-order Horner polynomial for tau <= 0.25 (max rel err 1.7e-9,
// >8.7 significant digits, zero libm calls, cancellation-free down to tau -> 0),
// and exact 1 - exp(-tau) only in the narrow 0.25 < tau < 20 I-front shell.
inline enzo::Real FastOneMinusExpNeg(enzo::Real tau) noexcept {
  if (tau <= enzo::Real(0.0))
    return enzo::Real(0.0);
  if (tau <= enzo::Real(0.25)) {
    using R = enzo::Real;
    return tau * (R(1.0) -
                  tau * (R(0.5) -
                         tau * (R(1.0 / 6.0) -
                                tau * (R(1.0 / 24.0) -
                                       tau * (R(1.0 / 120.0) -
                                              tau * (R(1.0 / 720.0) - tau * R(1.0 / 5040.0)))))));
  }
  if (tau >= enzo::Real(20.0))
    return enzo::Real(1.0);
  return enzo::Real(1.0) - std::exp(-tau);
}

struct RayDirData {
  double dir_vec[3];
  enzo::Coord u[3];
  enzo::Coord inv_u[3];
  enzo::Coord abs_inv_u[3];
  enzo::Int dir[3];
  double omega;
  double dtheta;
};

struct AmanatidesWooState {
  enzo::Int gidx[3];
  enzo::Int cindex;
  enzo::Coord s_curr;
  enzo::Coord cell_center[3];
  enzo::Coord t_max[3];
  enzo::Coord t_delta[3];
  enzo::Coord step_dx[3];
  enzo::Int step_cindex[3];
  enzo::Coord eps_tie;
};

inline void InitAmanatidesWooState(const enzo::Coord s0[3], const RayDirData &rd,
                                   const enzo::Coord s_entry, const enzo::Coord dx[3],
                                   const enzo::Coord dxhalf[3], const enzo::Int offset[3],
                                   const enzo::Int gidx_init[3],
                                   const enzo::Coord cell_left_init[3],
                                   AmanatidesWooState &st) noexcept {
  st.s_curr = s_entry;
  st.cindex = gidx_init[0] + gidx_init[1] * offset[1] + gidx_init[2] * offset[2];
  for (int d = 0; d < 3; d++) {
    st.gidx[d] = gidx_init[d];
    st.cell_center[d] = cell_left_init[d] + dxhalf[d];
    st.step_dx[d] = static_cast<enzo::Coord>(rd.dir[d]) * dx[d];
    st.step_cindex[d] = rd.dir[d] * offset[d];
    if (rd.dir[d] != 0) {
      const enzo::Coord next_face =
          cell_left_init[d] + ((rd.dir[d] > 0) ? dx[d] : enzo::Coord(0.0));
      const enzo::Coord t_raw = (next_face - s0[d]) * rd.inv_u[d];
      st.t_max[d] = (t_raw > s_entry) ? t_raw : s_entry;
      st.t_delta[d] = dx[d] * rd.abs_inv_u[d];
    } else {
      st.t_max[d] = HugeRayDist();
      st.t_delta[d] = HugeRayDist();
    }
  }
  const enzo::Coord dx_min =
      (dx[0] < dx[1]) ? ((dx[0] < dx[2]) ? dx[0] : dx[2]) : ((dx[1] < dx[2]) ? dx[1] : dx[2]);
  st.eps_tie = RelTol() * dx_min;
}

inline enzo::Coord NextAmanatidesWooFace(const AmanatidesWooState &st) noexcept {
  const enzo::Coord m01 = (st.t_max[0] < st.t_max[1]) ? st.t_max[0] : st.t_max[1];
  return (m01 < st.t_max[2]) ? m01 : st.t_max[2];
}

inline void AdvanceAmanatidesWooCell(AmanatidesWooState &st, const RayDirData &rd,
                                     const enzo::Coord s_face) noexcept {
  const enzo::Coord s_tie = s_face + st.eps_tie;
  const bool hit0 = (rd.dir[0] != 0) && (st.t_max[0] <= s_tie);
  const bool hit1 = (rd.dir[1] != 0) && (st.t_max[1] <= s_tie);
  const bool hit2 = (rd.dir[2] != 0) && (st.t_max[2] <= s_tie);
  if (hit0) {
    st.gidx[0] += rd.dir[0];
    st.cindex += st.step_cindex[0];
    st.cell_center[0] += st.step_dx[0];
    st.t_max[0] += st.t_delta[0];
  }
  if (hit1) {
    st.gidx[1] += rd.dir[1];
    st.cindex += st.step_cindex[1];
    st.cell_center[1] += st.step_dx[1];
    st.t_max[1] += st.t_delta[1];
  }
  if (hit2) {
    st.gidx[2] += rd.dir[2];
    st.cindex += st.step_cindex[2];
    st.cell_center[2] += st.step_dx[2];
    st.t_max[2] += st.t_delta[2];
  }
  if (!hit0 && !hit1 && !hit2) {
    int best_d = (st.t_max[1] < st.t_max[0]) ? 1 : 0;
    if (st.t_max[2] < st.t_max[best_d])
      best_d = 2;
    if (rd.dir[best_d] != 0) {
      st.gidx[best_d] += rd.dir[best_d];
      st.cindex += st.step_cindex[best_d];
      st.cell_center[best_d] += st.step_dx[best_d];
      st.t_max[best_d] += st.t_delta[best_d];
    }
  }
}

class HealpixRayTable {
 public:
  static HealpixRayTable &Instance();

  void EnsureBuilt(enzo::Real rays_per_cell);

  struct alignas(64) CachedRayDir {
    double dir_vec[3];
    enzo::Coord inv_u[3];
    std::int8_t dir[4];  // dir[0..2] in {-1, 0, +1}, dir[3] pad
  };

  inline void GetRayDir(std::int32_t lvl, std::int64_t ipix, RayDirData &out) const noexcept {
    out.omega = omega[lvl];
    out.dtheta = dtheta[lvl];
    if (lvl >= 0 && lvl <= kMaxCachedHealpixLevel) {
      const CachedRayDir &e = entries_[level_offset[lvl] + static_cast<std::size_t>(ipix)];
      const enzo::Coord huge = HugeRayDist();
      for (int d = 0; d < 3; d++) {
        out.dir_vec[d] = e.dir_vec[d];
        out.u[d] = static_cast<enzo::Coord>(e.dir_vec[d]);
        out.inv_u[d] = e.inv_u[d];
        out.dir[d] = static_cast<enzo::Int>(e.dir[d]);
        out.abs_inv_u[d] = (e.dir[d] > 0) ? e.inv_u[d] : ((e.dir[d] < 0) ? -e.inv_u[d] : huge);
      }
      return;
    }
    ComputeRayDirUncached(lvl, ipix, out);
  }

  static inline void ComputeRayDirFromVec(const double dir_vec[3], double omega_in,
                                          double dtheta_in, RayDirData &out) noexcept {
    const enzo::Coord dtol = DirZeroTol();
    out.omega = omega_in;
    out.dtheta = dtheta_in;
    for (int d = 0; d < 3; d++) {
      out.dir_vec[d] = dir_vec[d];
      const enzo::Coord ud = static_cast<enzo::Coord>(dir_vec[d]);
      out.u[d] = ud;
      if (ud > dtol) {
        out.dir[d] = 1;
        out.inv_u[d] = enzo::Coord(1.0) / ud;
        out.abs_inv_u[d] = out.inv_u[d];
      } else if (ud < -dtol) {
        out.dir[d] = -1;
        out.inv_u[d] = enzo::Coord(1.0) / ud;
        out.abs_inv_u[d] = -out.inv_u[d];
      } else {
        out.dir[d] = 0;
        out.inv_u[d] = enzo::Coord(0.0);
        out.abs_inv_u[d] = HugeRayDist();
      }
    }
  }

  static inline void ComputeRayDirUncached(std::int32_t lvl, std::int64_t ipix,
                                           RayDirData &out) noexcept {
    double vec[3];
    pix2vec_nest64(static_cast<int64_t>(1LL << lvl), static_cast<int64_t>(ipix), vec);
    const double n_on_lvl = static_cast<double>(12ULL << (2ULL * static_cast<unsigned>(lvl)));
    const double om = 4.0 * 3.14159265358979323846 / n_on_lvl;
    ComputeRayDirFromVec(vec, om, std::sqrt(om), out);
  }

  std::size_t level_offset[kMaxCachedHealpixLevel + 1] = {0};
  double omega[kMaxHealpixLevel + 1] = {0.0};
  double dtheta[kMaxHealpixLevel + 1] = {0.0};
  enzo::Coord split_unit_factor[kMaxHealpixLevel + 1] = {enzo::Coord(0.0)};

  std::vector<CachedRayDir> entries_;

 private:
  HealpixRayTable() = default;
  bool built_ = false;
  enzo::Real cached_rays_per_cell_ = enzo::Real(-1.0);
};

class SuperSourceTable {
 public:
  void Clear() noexcept {
    PosX.clear();
    PosY.clear();
    PosZ.clear();
    ClusteringRadius.clear();
    ParentID.clear();
    LeafPtr.clear();
  }

  void Build(SuperSourceEntry *root);

  inline bool Empty() const noexcept { return LeafPtr.empty(); }

  inline bool Valid(std::int32_t id) const noexcept {
    return id >= 0 && id < static_cast<std::int32_t>(LeafPtr.size()) && LeafPtr[id] != nullptr;
  }

  std::vector<enzo::Coord> PosX;
  std::vector<enzo::Coord> PosY;
  std::vector<enzo::Coord> PosZ;
  std::vector<enzo::Real> ClusteringRadius;
  std::vector<std::int32_t> ParentID;
  std::vector<SuperSourceEntry *> LeafPtr;
};

}  // namespace enzo_rt

#endif /* __RADIATIVE_TRANSFER_RAY_TABLES_H */
