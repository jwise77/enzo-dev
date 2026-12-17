/***********************************************************************
/
/  HYBRID STAR FORMATION & FEEDBACK GPU/CPU DRIVERS
/
/  PURPOSE:
/    Implements single-source pure-SPMD OpenMP GPU & CPU kernels for:
/      - FilterStarCandidatesDevice (4-byte zero-candidate fast path)
/      - CountActiveNormalStarsDevice (4-byte active-star check)
/      - RunNormalStarFeedbackDevice (conserved star_feedback2 with
/        DualEnergyFormalism & fixed-B^2 MHD total-energy conservation)
/      - ApplyFeedbackSphereDevice (SUPERNOVA, CONT_SUPERNOVA,
/        MBH_THERMAL, STROEMGREN, FORMATION, COLOR_FIELD with MHD B^2)
/
************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "star/StarFeedbackKernels.h"

namespace enzo::star {

namespace {

inline constexpr std::int32_t kMaxRedWorkers = 8192;

void zero_real_device(enzo::Real *d_ptr, std::size_t count, bool on_device) {
  if (count == 0 || d_ptr == nullptr)
    return;
  if (!on_device) {
    std::memset(d_ptr, 0, count * sizeof(enzo::Real));
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_ptr)
  for (std::size_t i = 0; i < count; i++) {
    d_ptr[i] = enzo::Real(0);
  }
#else
  std::memset(d_ptr, 0, count * sizeof(enzo::Real));
#endif
}

}  // namespace

std::int32_t FilterStarCandidatesDevice(const enzo::Real *bslab, std::size_t fstride,
                                        const StarCandidateFilterParams &prm,
                                        const std::vector<SubgridBox> &subgrids,
                                        std::vector<StarCandidateCell> &candidates_out,
                                        bool on_device) {
  candidates_out.clear();
  const std::int32_t nx = prm.ge0 - prm.gs0 + 1;
  const std::int32_t ny = prm.ge1 - prm.gs1 + 1;
  const std::int32_t nz = prm.ge2 - prm.gs2 + 1;
  const std::int32_t nact = nx * ny * nz;
  if (nact <= 0 || bslab == nullptr || prm.f_dens < 0)
    return 0;

  const std::int32_t nsub = static_cast<std::int32_t>(subgrids.size());
  const std::int32_t max_c = (prm.max_candidates > 0) ? prm.max_candidates : kMaxCompactCandidates;
  const std::int64_t fs = static_cast<std::int64_t>(fstride);

  if (!on_device) {
    std::int32_t total = 0;
    const enzo::Real *f_dens = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
    const enzo::Real *f_vx =
        (prm.f_vx >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_vx) * fs) : nullptr;
    const enzo::Real *f_vy =
        (prm.f_vy >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_vy) * fs) : nullptr;
    const enzo::Real *f_vz =
        (prm.f_vz >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_vz) * fs) : nullptr;
    const enzo::Real *f_te =
        (prm.f_te >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_te) * fs) : nullptr;
    const enzo::Real *f_ge =
        (prm.f_ge >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_ge) * fs) : nullptr;
    const enzo::Real *f_bx =
        (prm.f_bx >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_bx) * fs) : nullptr;
    const enzo::Real *f_by =
        (prm.f_by >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_by) * fs) : nullptr;
    const enzo::Real *f_bz =
        (prm.f_bz >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_bz) * fs) : nullptr;
    const enzo::Real *f_met =
        (prm.f_metal >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_metal) * fs) : nullptr;
    const enzo::Real *f_h2 =
        (prm.f_h2i >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_h2i) * fs) : nullptr;
    const std::int32_t off_y = prm.dim0;
    const std::int32_t off_z = prm.dim0 * prm.dim1;

    for (std::int32_t k = prm.gs2; k <= prm.ge2; k++) {
      for (std::int32_t j = prm.gs1; j <= prm.ge1; j++) {
        std::int32_t idx = (k * prm.dim1 + j) * prm.dim0 + prm.gs0;
        for (std::int32_t i = prm.gs0; i <= prm.ge0; i++, idx++) {
          bool refined = false;
          for (std::int32_t s = 0; s < nsub; s++) {
            const SubgridBox &b = subgrids[s];
            if (i >= b.is0 && i <= b.ie0 && j >= b.is1 && j <= b.ie1 && k >= b.is2 && k <= b.ie2) {
              refined = true;
              break;
            }
          }
          if (refined)
            continue;
          const enzo::Real rho = f_dens[idx];
          if (rho < prm.rho_thresh)
            continue;
          if (prm.check_div && f_vx != nullptr && f_vy != nullptr && f_vz != nullptr) {
            const enzo::Real div =
                prm.is_zeus
                    ? ((f_vx[idx + 1] - f_vx[idx]) + (f_vy[idx + off_y] - f_vy[idx]) +
                       (f_vz[idx + off_z] - f_vz[idx]))
                    : ((f_vx[idx + 1] - f_vx[idx - 1]) + (f_vy[idx + off_y] - f_vy[idx - off_y]) +
                       (f_vz[idx + off_z] - f_vz[idx - off_z]));
            if (div >= enzo::Real(0))
              continue;
          }
          const enzo::Real mf =
              (f_met != nullptr && rho > enzo::Real(0)) ? (f_met[idx] / rho) : enzo::Real(0);
          if (mf > prm.metal_max || mf < prm.metal_min)
            continue;
          const enzo::Real h2f =
              (f_h2 != nullptr && rho > enzo::Real(0)) ? (f_h2[idx] / rho) : enzo::Real(0);
          if (prm.h2_crit > enzo::Real(0) && h2f < prm.h2_crit)
            continue;

          if (total < max_c) {
            StarCandidateCell cell;
            cell.i = i;
            cell.j = j;
            cell.k = k;
            cell.rho = rho;
            cell.vx = (f_vx != nullptr) ? f_vx[idx] : enzo::Real(0);
            cell.vy = (f_vy != nullptr) ? f_vy[idx] : enzo::Real(0);
            cell.vz = (f_vz != nullptr) ? f_vz[idx] : enzo::Real(0);
            if (prm.dual_energy && f_ge != nullptr) {
              cell.ge = f_ge[idx];
            } else if (f_te != nullptr) {
              enzo::Real b2_term = enzo::Real(0);
              if (prm.use_mhd && f_bx != nullptr && f_by != nullptr && f_bz != nullptr &&
                  rho > enzo::Real(0)) {
                b2_term = enzo::eos::magnetic_energy_spec(rho, f_bx[idx], f_by[idx], f_bz[idx]);
              }
              cell.ge =
                  f_te[idx] -
                  enzo::Real(0.5) * (cell.vx * cell.vx + cell.vy * cell.vy + cell.vz * cell.vz) -
                  b2_term;
            }
            cell.metal_frac = mf;
            cell.h2_frac = h2f;
            candidates_out.push_back(cell);
          }
          total++;
        }
      }
    }
    return total;
  }

  // GPU path: 4-byte count D2H; compact candidate buffer D2H only when 0 < count <= max_c.
  const std::size_t cnt_bytes = sizeof(std::int32_t);
  const std::size_t cand_bytes = static_cast<std::size_t>(max_c) * sizeof(StarCandidateCell);
  const std::size_t sub_bytes =
      (nsub > 0) ? (static_cast<std::size_t>(nsub) * sizeof(SubgridBox)) : sizeof(SubgridBox);

  auto *d_count = static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(cnt_bytes));
  auto *d_cands =
      static_cast<StarCandidateCell *>(enzo::device_pool::alloc_device_slab(cand_bytes));
  auto *d_subs = static_cast<SubgridBox *>(enzo::device_pool::alloc_device_slab(sub_bytes));

  const std::int32_t h_zero = 0;
  enzo::device_pool::memcpy_h2d(d_count, &h_zero, cnt_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  if (nsub > 0) {
    enzo::device_pool::memcpy_h2d(d_subs, subgrids.data(), sub_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const std::int32_t nxy = nx * ny;
  const std::int32_t off_y = prm.dim0;
  const std::int32_t off_z = prm.dim0 * prm.dim1;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, d_subs, d_count, d_cands)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t c = 0; c < nact; c++) {
    const std::int32_t kk = c / nxy;
    const std::int32_t rem = c - kk * nxy;
    const std::int32_t jj = rem / nx;
    const std::int32_t ii = rem - jj * nx;
    const std::int32_t i = ii + prm.gs0;
    const std::int32_t j = jj + prm.gs1;
    const std::int32_t k = kk + prm.gs2;

    bool refined = false;
    for (std::int32_t s = 0; s < nsub; s++) {
      const SubgridBox b = d_subs[s];
      if (i >= b.is0 && i <= b.ie0 && j >= b.is1 && j <= b.ie1 && k >= b.is2 && k <= b.ie2) {
        refined = true;
        break;
      }
    }
    if (refined)
      continue;

    const std::int32_t idx = (k * prm.dim1 + j) * prm.dim0 + i;
    const enzo::Real rho = bslab[static_cast<std::int64_t>(prm.f_dens) * fs + idx];
    if (rho < prm.rho_thresh)
      continue;

    if (prm.check_div && prm.f_vx >= 0 && prm.f_vy >= 0 && prm.f_vz >= 0) {
      const enzo::Real *f_vx = bslab + static_cast<std::int64_t>(prm.f_vx) * fs;
      const enzo::Real *f_vy = bslab + static_cast<std::int64_t>(prm.f_vy) * fs;
      const enzo::Real *f_vz = bslab + static_cast<std::int64_t>(prm.f_vz) * fs;
      const enzo::Real div =
          prm.is_zeus ? ((f_vx[idx + 1] - f_vx[idx]) + (f_vy[idx + off_y] - f_vy[idx]) +
                         (f_vz[idx + off_z] - f_vz[idx]))
                      : ((f_vx[idx + 1] - f_vx[idx - 1]) + (f_vy[idx + off_y] - f_vy[idx - off_y]) +
                         (f_vz[idx + off_z] - f_vz[idx - off_z]));
      if (div >= enzo::Real(0))
        continue;
    }

    const enzo::Real mf = (prm.f_metal >= 0 && rho > enzo::Real(0))
                              ? (bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] / rho)
                              : enzo::Real(0);
    if (mf > prm.metal_max || mf < prm.metal_min)
      continue;

    const enzo::Real h2f = (prm.f_h2i >= 0 && rho > enzo::Real(0))
                               ? (bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] / rho)
                               : enzo::Real(0);
    if (prm.h2_crit > enzo::Real(0) && h2f < prm.h2_crit)
      continue;

    std::int32_t pos = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
    {
      pos = d_count[0];
      d_count[0] += 1;
    }
    if (pos < max_c) {
      StarCandidateCell cell;
      cell.i = i;
      cell.j = j;
      cell.k = k;
      cell.rho = rho;
      cell.vx =
          (prm.f_vx >= 0) ? bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx] : enzo::Real(0);
      cell.vy =
          (prm.f_vy >= 0) ? bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx] : enzo::Real(0);
      cell.vz =
          (prm.f_vz >= 0) ? bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx] : enzo::Real(0);
      if (prm.dual_energy && prm.f_ge >= 0) {
        cell.ge = bslab[static_cast<std::int64_t>(prm.f_ge) * fs + idx];
      } else if (prm.f_te >= 0) {
        enzo::Real b2_term = enzo::Real(0);
        if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 && rho > enzo::Real(0)) {
          const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
          const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
          const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
          b2_term = enzo::eos::magnetic_energy_spec(rho, bx, by, bz);
        }
        cell.ge = bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] -
                  enzo::Real(0.5) * (cell.vx * cell.vx + cell.vy * cell.vy + cell.vz * cell.vz) -
                  b2_term;
      }
      cell.metal_frac = mf;
      cell.h2_frac = h2f;
      d_cands[pos] = cell;
    }
  }

  std::int32_t h_count = 0;
  enzo::device_pool::memcpy_d2h(&h_count, d_count, cnt_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);

  if (h_count > 0 && h_count <= max_c) {
    candidates_out.resize(static_cast<std::size_t>(h_count));
    enzo::device_pool::memcpy_d2h(candidates_out.data(), d_cands,
                                  static_cast<std::size_t>(h_count) * sizeof(StarCandidateCell), 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  enzo::device_pool::free_device_slab(d_subs, sub_bytes);
  enzo::device_pool::free_device_slab(d_cands, cand_bytes);
  enzo::device_pool::free_device_slab(d_count, cnt_bytes);
  return h_count;
}

std::int32_t CountActiveNormalStarsDevice(const enzo::Real *d_pmass, const enzo::Int *d_ptype,
                                          const enzo::Real *d_pattr0, const enzo::Real *d_pattr1,
                                          std::int32_t npart, enzo::Coord time,
                                          std::int32_t star_type, bool on_device) {
  if (npart <= 0 || d_pmass == nullptr || d_ptype == nullptr || d_pattr0 == nullptr ||
      d_pattr1 == nullptr) {
    return 0;
  }

  if (!on_device) {
    std::int32_t cnt = 0;
    for (std::int32_t p = 0; p < npart; p++) {
      if (d_ptype[p] == star_type && d_pmass[p] > enzo::Real(0) && d_pattr0[p] > enzo::Real(0) &&
          (time - static_cast<enzo::Coord>(d_pattr0[p])) <=
              enzo::Coord(12.0) * static_cast<enzo::Coord>(d_pattr1[p])) {
        cnt++;
      }
    }
    return cnt;
  }

  const std::int32_t workers = (npart < kMaxRedWorkers) ? npart : kMaxRedWorkers;
  std::int32_t active_cnt = 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256) \
    is_device_ptr(d_pmass, d_ptype, d_pattr0, d_pattr1) reduction(+ : active_cnt)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : active_cnt)
#endif
  for (std::int32_t w = 0; w < workers; w++) {
    std::int32_t loc = 0;
    for (std::int32_t p = w; p < npart; p += workers) {
      if (d_ptype[p] == star_type && d_pmass[p] > enzo::Real(0) && d_pattr0[p] > enzo::Real(0) &&
          (time - static_cast<enzo::Coord>(d_pattr0[p])) <=
              enzo::Coord(12.0) * static_cast<enzo::Coord>(d_pattr1[p])) {
        loc++;
      }
    }
    active_cnt += loc;
  }
  return active_cnt;
}

enzo::Real RunNormalStarFeedbackDevice(enzo::Real *bslab, std::size_t fstride,
                                       const enzo::Coord *ppos0, const enzo::Coord *ppos1,
                                       const enzo::Coord *ppos2, const enzo::Real *pvel0,
                                       const enzo::Real *pvel1, const enzo::Real *pvel2,
                                       enzo::Real *pmass, const enzo::Int *ptype,
                                       const enzo::Real *pattr0, const enzo::Real *pattr1,
                                       const enzo::Real *pattr2, std::int32_t npart,
                                       const NormalStarFeedbackParams &prm, bool on_device) {
  const std::int32_t size = prm.dim0 * prm.dim1 * prm.dim2;
  if (npart <= 0 || size <= 0 || bslab == nullptr || pmass == nullptr || ptype == nullptr ||
      pattr0 == nullptr || pattr1 == nullptr) {
    return enzo::Real(0);
  }

  // Conserved 7-component delta slab: [0]=drho, [1]=deth, [2]=dpx, [3]=dpy, [4]=dpz, [5]=dz, [6]=dcr
  const std::size_t dstride = (static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u);
  const std::size_t ncomp = 7;
  const std::size_t delta_elems = ncomp * dstride;
  const std::size_t delta_bytes = delta_elems * sizeof(enzo::Real);
  const std::int64_t fs = static_cast<std::int64_t>(fstride);
  const std::int64_t ds = static_cast<std::int64_t>(dstride);

  std::vector<enzo::Real> h_delta_vec;
  enzo::Real *delta = nullptr;
  if (on_device) {
    delta = static_cast<enzo::Real *>(enzo::device_pool::alloc_device_slab(delta_bytes));
    zero_real_device(delta, delta_elems, true);
  } else {
    h_delta_vec.assign(delta_elems, enzo::Real(0));
    delta = h_delta_vec.data();
  }

  // Upload scale_fields array if needed (avoid dynamically-indexed by-value array in NVPTX!)
  const std::int32_t nsc = prm.n_scale_fields;
  const std::size_t sc_bytes = static_cast<std::size_t>((nsc > 0) ? nsc : 1) * sizeof(std::int16_t);
  std::int16_t *d_scale_fields = nullptr;
  if (on_device) {
    d_scale_fields = static_cast<std::int16_t *>(enzo::device_pool::alloc_device_slab(sc_bytes));
    if (nsc > 0) {
      enzo::device_pool::memcpy_h2d(d_scale_fields, prm.scale_fields, sc_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
  }

  const enzo::Real inv_distcells = enzo::Real(1.0) / static_cast<enzo::Real>(prm.distcells);
  const enzo::Real c_over_v1 = enzo::Real(clight) / prm.velocity_units;
  const enzo::Real energy_coeff = prm.sn_param * (c_over_v1 * c_over_v1) * inv_distcells;
  const enzo::Real dx3 = static_cast<enzo::Real>(prm.dx * prm.dx * prm.dx);
  const std::int32_t nx = prm.dim0;
  const std::int32_t ny = prm.dim1;
  const std::int32_t nz = prm.dim2;
  const std::int32_t ibuff = prm.ghost_zones;
  const std::int32_t drad = prm.distrad;
  const std::int32_t dstep = prm.diststep;

  // Pass 1: Particle -> conserved delta buffer (hardware atomicAdd on GPU, direct/atomic on CPU)
  double justburn_sum = 0.0;
  if (on_device) {
    const std::int32_t workers = (npart < kMaxRedWorkers) ? npart : kMaxRedWorkers;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256)                \
    is_device_ptr(bslab, delta, ppos0, ppos1, ppos2, pvel0, pvel1, pvel2, pmass, ptype, pattr0, \
                      pattr1, pattr2) reduction(+ : justburn_sum)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : justburn_sum)
#endif
    for (std::int32_t w = 0; w < workers; w++) {
      double jb_loc = 0.0;
      const enzo::Real *const f_dens = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
      for (std::int32_t p = w; p < npart; p += workers) {
        if (ptype[p] != prm.star_type || pmass[p] <= enzo::Real(0) || pattr0[p] <= enzo::Real(0))
          continue;
        const enzo::Real tcp = pattr0[p];
        const enzo::Real tdp = pattr1[p];
        const enzo::Real xv1 =
            static_cast<enzo::Real>(prm.time - static_cast<enzo::Coord>(tcp)) / tdp;
        if (xv1 > enzo::Real(12.0))
          continue;
        const enzo::Real xv2 = static_cast<enzo::Real>(prm.time + static_cast<enzo::Coord>(prm.dt) -
                                                       static_cast<enzo::Coord>(tcp)) /
                               tdp;
        const enzo::Real e1 = std::exp(-xv1);
        const enzo::Real e2 = std::exp(-xv2);
        const enzo::Real mp_val = pmass[p];
        const enzo::Real minitial =
            mp_val /
            (enzo::Real(1.0) - prm.m_eject * (enzo::Real(1.0) - (enzo::Real(1.0) + xv1) * e1));
        enzo::Real mform = minitial * ((enzo::Real(1.0) + xv1) * e1 - (enzo::Real(1.0) + xv2) * e2);
        mform = enzo::max(enzo::min(mform, mp_val), enzo::Real(0.0));

        std::int32_t i = static_cast<std::int32_t>((ppos0[p] - prm.xstart) / prm.dx);
        std::int32_t j = static_cast<std::int32_t>((ppos1[p] - prm.ystart) / prm.dx);
        std::int32_t k = static_cast<std::int32_t>((ppos2[p] - prm.zstart) / prm.dx);
        if (i < 0 || i >= nx || j < 0 || j >= ny || k < 0 || k >= nz)
          continue;

        const std::int32_t cidx = (k * ny + j) * nx + i;
        if (mform / f_dens[cidx] < enzo::Real(1.0e-10))
          continue;

        const enzo::Real distmass = (mform * prm.m_eject) * inv_distcells;
        if (drad > 0) {
          i = enzo::max(ibuff + drad, enzo::min(nx - 1 - ibuff - drad, i));
          j = enzo::max(ibuff + drad, enzo::min(ny - 1 - ibuff - drad, j));
          k = enzo::max(ibuff + drad, enzo::min(nz - 1 - ibuff - drad, k));
        }

        pmass[p] = mp_val - mform * prm.m_eject;
        jb_loc += static_cast<double>(mform * prm.dt * dx3);

        const enzo::Real energy = energy_coeff * mform;
        const enzo::Real e_th =
            (prm.crmodel > 0) ? (energy * (enzo::Real(1.0) - prm.cr_feedback)) : energy;
        const enzo::Real e_cr = (prm.crmodel > 0) ? (energy * prm.cr_feedback) : enzo::Real(0.0);
        const enzo::Real metalf_p = (pattr2 != nullptr) ? pattr2[p] : enzo::Real(0.0);
        const enzo::Real z_add =
            (prm.imetal == 1)
                ? ((mform * inv_distcells) *
                   (prm.yield * (enzo::Real(1.0) - metalf_p) + prm.m_eject * metalf_p))
                : enzo::Real(0.0);
        const enzo::Real px_add = distmass * pvel0[p];
        const enzo::Real py_add = distmass * pvel1[p];
        const enzo::Real pz_add = distmass * pvel2[p];

        for (std::int32_t kc = k - drad; kc <= k + drad; kc++) {
          const std::int32_t sk = (kc >= k) ? (kc - k) : (k - kc);
          for (std::int32_t jc = j - drad; jc <= j + drad; jc++) {
            const std::int32_t sj = sk + ((jc >= j) ? (jc - j) : (j - jc));
            for (std::int32_t ic = i - drad; ic <= i + drad; ic++) {
              const std::int32_t cs = sj + ((ic >= i) ? (ic - i) : (i - ic));
              if (cs <= dstep) {
                const std::int32_t idx = (kc * ny + jc) * nx + ic;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                delta[idx] += distmass;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                delta[ds + idx] += e_th;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                delta[2 * ds + idx] += px_add;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                delta[3 * ds + idx] += py_add;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                delta[4 * ds + idx] += pz_add;
                if (prm.imetal == 1) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
                  delta[5 * ds + idx] += z_add;
                }
                if (prm.crmodel > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
                  delta[6 * ds + idx] += e_cr;
                }
              }
            }
          }
        }
      }
      justburn_sum += jb_loc;
    }
  } else {
    const enzo::Real *const f_dens = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
    for (std::int32_t p = 0; p < npart; p++) {
      if (ptype[p] != prm.star_type || pmass[p] <= enzo::Real(0) || pattr0[p] <= enzo::Real(0))
        continue;
      const enzo::Real tcp = pattr0[p];
      const enzo::Real tdp = pattr1[p];
      const enzo::Real xv1 =
          static_cast<enzo::Real>(prm.time - static_cast<enzo::Coord>(tcp)) / tdp;
      if (xv1 > enzo::Real(12.0))
        continue;
      const enzo::Real xv2 = static_cast<enzo::Real>(prm.time + static_cast<enzo::Coord>(prm.dt) -
                                                     static_cast<enzo::Coord>(tcp)) /
                             tdp;
      const enzo::Real e1 = std::exp(-xv1);
      const enzo::Real e2 = std::exp(-xv2);
      const enzo::Real mp_val = pmass[p];
      const enzo::Real minitial =
          mp_val /
          (enzo::Real(1.0) - prm.m_eject * (enzo::Real(1.0) - (enzo::Real(1.0) + xv1) * e1));
      enzo::Real mform = minitial * ((enzo::Real(1.0) + xv1) * e1 - (enzo::Real(1.0) + xv2) * e2);
      mform = enzo::max(enzo::min(mform, mp_val), enzo::Real(0.0));

      std::int32_t i = static_cast<std::int32_t>((ppos0[p] - prm.xstart) / prm.dx);
      std::int32_t j = static_cast<std::int32_t>((ppos1[p] - prm.ystart) / prm.dx);
      std::int32_t k = static_cast<std::int32_t>((ppos2[p] - prm.zstart) / prm.dx);
      if (i < 0 || i >= nx || j < 0 || j >= ny || k < 0 || k >= nz)
        continue;
      const std::int32_t cidx = (k * ny + j) * nx + i;
      if (mform / f_dens[cidx] < enzo::Real(1.0e-10))
        continue;

      const enzo::Real distmass = (mform * prm.m_eject) * inv_distcells;
      if (drad > 0) {
        i = enzo::max(ibuff + drad, enzo::min(nx - 1 - ibuff - drad, i));
        j = enzo::max(ibuff + drad, enzo::min(ny - 1 - ibuff - drad, j));
        k = enzo::max(ibuff + drad, enzo::min(nz - 1 - ibuff - drad, k));
      }

      pmass[p] = mp_val - mform * prm.m_eject;
      justburn_sum += static_cast<double>(mform * prm.dt * dx3);

      const enzo::Real energy = energy_coeff * mform;
      const enzo::Real e_th =
          (prm.crmodel > 0) ? (energy * (enzo::Real(1.0) - prm.cr_feedback)) : energy;
      const enzo::Real e_cr = (prm.crmodel > 0) ? (energy * prm.cr_feedback) : enzo::Real(0.0);
      const enzo::Real metalf_p = (pattr2 != nullptr) ? pattr2[p] : enzo::Real(0.0);
      const enzo::Real z_add =
          (prm.imetal == 1) ? ((mform * inv_distcells) *
                               (prm.yield * (enzo::Real(1.0) - metalf_p) + prm.m_eject * metalf_p))
                            : enzo::Real(0.0);
      const enzo::Real px_add = distmass * pvel0[p];
      const enzo::Real py_add = distmass * pvel1[p];
      const enzo::Real pz_add = distmass * pvel2[p];

      for (std::int32_t kc = k - drad; kc <= k + drad; kc++) {
        const std::int32_t sk = (kc >= k) ? (kc - k) : (k - kc);
        for (std::int32_t jc = j - drad; jc <= j + drad; jc++) {
          const std::int32_t sj = sk + ((jc >= j) ? (jc - j) : (j - jc));
          for (std::int32_t ic = i - drad; ic <= i + drad; ic++) {
            const std::int32_t cs = sj + ((ic >= i) ? (ic - i) : (i - ic));
            if (cs <= dstep) {
              const std::int32_t idx = (kc * ny + jc) * nx + ic;
              delta[idx] += distmass;
              delta[ds + idx] += e_th;
              delta[2 * ds + idx] += px_add;
              delta[3 * ds + idx] += py_add;
              delta[4 * ds + idx] += pz_add;
              if (prm.imetal == 1)
                delta[5 * ds + idx] += z_add;
              if (prm.crmodel > 0)
                delta[6 * ds + idx] += e_cr;
            }
          }
        }
      }
    }
  }

  // Pass 2: Conserved apply from delta -> baryon slab (preserving DualEnergy & MHD 0.5*B^2)
  if (on_device) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, delta, d_scale_fields)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t idx = 0; idx < size; idx++) {
      const enzo::Real drho = delta[idx];
      if (drho <= enzo::Real(0))
        continue;
      enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
      enzo::Real *const f_te = bslab + static_cast<std::int64_t>(prm.f_te) * fs;
      enzo::Real *const f_vx = bslab + static_cast<std::int64_t>(prm.f_vx) * fs;
      enzo::Real *const f_vy = bslab + static_cast<std::int64_t>(prm.f_vy) * fs;
      enzo::Real *const f_vz = bslab + static_cast<std::int64_t>(prm.f_vz) * fs;

      const enzo::Real d0 = f_d[idx];
      const enzo::Real dnew = d0 + drho;
      const enzo::Real inv_dnew = enzo::Real(1.0) / dnew;
      const enzo::Real e_th = delta[ds + idx];

      enzo::Real b2_half = enzo::Real(0);
      if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0) {
        const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
        const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
        const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
        b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
      }
      const enzo::Real te_hydro_old = f_te[idx] - b2_half / d0;
      enzo::Real te_new = (te_hydro_old * d0 + e_th) * inv_dnew + b2_half * inv_dnew;

      enzo::Real ge_new = enzo::Real(0);
      if (prm.dual_energy == 1 && prm.f_ge >= 0) {
        enzo::Real *const f_ge = bslab + static_cast<std::int64_t>(prm.f_ge) * fs;
        ge_new = (f_ge[idx] * d0 + e_th) * inv_dnew;
        f_ge[idx] = ge_new;
      }

      const enzo::Real vx_new = (f_vx[idx] * d0 + delta[2 * ds + idx]) * inv_dnew;
      const enzo::Real vy_new = (f_vy[idx] * d0 + delta[3 * ds + idx]) * inv_dnew;
      const enzo::Real vz_new = (f_vz[idx] * d0 + delta[4 * ds + idx]) * inv_dnew;
      f_vx[idx] = vx_new;
      f_vy[idx] = vy_new;
      f_vz[idx] = vz_new;
      f_d[idx] = dnew;

      if (prm.hydro_method != Zeus_Hydro && prm.dual_energy == 1 && prm.f_ge >= 0) {
        te_new = enzo::Real(0.5) * (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new) + ge_new +
                 b2_half * inv_dnew;
      }
      f_te[idx] = te_new;

      if (prm.crmodel > 0 && prm.f_cr >= 0) {
        bslab[static_cast<std::int64_t>(prm.f_cr) * fs + idx] += delta[6 * ds + idx];
      }
      // Density-stored metal field: Z_new * dnew = Z_old * d0 + z_add = rhoZ_old + z_add
      if (prm.imetal == 1 && prm.f_metal >= 0) {
        bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] += delta[5 * ds + idx];
      }
      // Species/colour fields keep constant mass fraction: rho_s_new = rho_s_old * (dnew / d0)
      const enzo::Real rho_ratio = dnew / d0;
      for (std::int32_t s = 0; s < nsc; s++) {
        const std::int16_t sf = d_scale_fields[s];
        if (sf >= 0) {
          bslab[static_cast<std::int64_t>(sf) * fs + idx] *= rho_ratio;
        }
      }
    }
  } else {
    for (std::int32_t idx = 0; idx < size; idx++) {
      const enzo::Real drho = delta[idx];
      if (drho <= enzo::Real(0))
        continue;
      enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
      enzo::Real *const f_te = bslab + static_cast<std::int64_t>(prm.f_te) * fs;
      enzo::Real *const f_vx = bslab + static_cast<std::int64_t>(prm.f_vx) * fs;
      enzo::Real *const f_vy = bslab + static_cast<std::int64_t>(prm.f_vy) * fs;
      enzo::Real *const f_vz = bslab + static_cast<std::int64_t>(prm.f_vz) * fs;

      const enzo::Real d0 = f_d[idx];
      const enzo::Real dnew = d0 + drho;
      const enzo::Real inv_dnew = enzo::Real(1.0) / dnew;
      const enzo::Real e_th = delta[ds + idx];

      enzo::Real b2_half = enzo::Real(0);
      if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0) {
        const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
        const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
        const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
        b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
      }
      const enzo::Real te_hydro_old = f_te[idx] - b2_half / d0;
      enzo::Real te_new = (te_hydro_old * d0 + e_th) * inv_dnew + b2_half * inv_dnew;

      enzo::Real ge_new = enzo::Real(0);
      if (prm.dual_energy == 1 && prm.f_ge >= 0) {
        enzo::Real *const f_ge = bslab + static_cast<std::int64_t>(prm.f_ge) * fs;
        ge_new = (f_ge[idx] * d0 + e_th) * inv_dnew;
        f_ge[idx] = ge_new;
      }

      const enzo::Real vx_new = (f_vx[idx] * d0 + delta[2 * ds + idx]) * inv_dnew;
      const enzo::Real vy_new = (f_vy[idx] * d0 + delta[3 * ds + idx]) * inv_dnew;
      const enzo::Real vz_new = (f_vz[idx] * d0 + delta[4 * ds + idx]) * inv_dnew;
      f_vx[idx] = vx_new;
      f_vy[idx] = vy_new;
      f_vz[idx] = vz_new;
      f_d[idx] = dnew;

      if (prm.hydro_method != Zeus_Hydro && prm.dual_energy == 1 && prm.f_ge >= 0) {
        te_new = enzo::Real(0.5) * (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new) + ge_new +
                 b2_half * inv_dnew;
      }
      f_te[idx] = te_new;

      if (prm.crmodel > 0 && prm.f_cr >= 0) {
        bslab[static_cast<std::int64_t>(prm.f_cr) * fs + idx] += delta[6 * ds + idx];
      }
      if (prm.imetal == 1 && prm.f_metal >= 0) {
        bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] += delta[5 * ds + idx];
      }
      const enzo::Real rho_ratio = dnew / d0;
      for (std::int32_t s = 0; s < nsc; s++) {
        const std::int16_t sf = prm.scale_fields[s];
        if (sf >= 0) {
          bslab[static_cast<std::int64_t>(sf) * fs + idx] *= rho_ratio;
        }
      }
    }
  }

  if (on_device) {
    enzo::device_pool::free_device_slab(d_scale_fields, sc_bytes);
    enzo::device_pool::free_device_slab(delta, delta_bytes);
  }
  return static_cast<enzo::Real>(justburn_sum);
}

std::int32_t ApplyFeedbackSphereDevice(enzo::Real *bslab, std::size_t fstride,
                                       const FeedbackSphereParams &prm, bool on_device) {
  const std::int32_t size = prm.dim0 * prm.dim1 * prm.dim2;
  if (size <= 0 || bslab == nullptr)
    return 0;

  const std::int64_t fs = static_cast<std::int64_t>(fstride);
  const enzo::Real metal_r2 = prm.radius * prm.radius * prm.metal_radius * prm.metal_radius;
  const enzo::Real outer_r2 =
      (prm.mode == SphereFeedbackMode::kFormation || prm.mode == SphereFeedbackMode::kColorField)
          ? (prm.radius * prm.radius)
          : (enzo::Real(1.2 * 1.2) * prm.radius * prm.radius);
  const enzo::Real max_vel = enzo::Real(1.0e5) * prm.whalen_max_vel / prm.velocity_units;
  const enzo::Real stroem_coef = max_vel / enzo::Real(0.8 * 0.8 + 2.0 * 0.8);
  const std::int32_t dim01 = prm.dim0 * prm.dim1;

  // Upload 7-entry color_fields list when on device (zero dynamically-indexed local array!)
  std::int16_t *d_cfields = nullptr;
  const std::size_t cf_bytes = 7 * sizeof(std::int16_t);
  if (on_device) {
    d_cfields = static_cast<std::int16_t *>(enzo::device_pool::alloc_device_slab(cf_bytes));
    enzo::device_pool::memcpy_h2d(d_cfields, prm.color_fields, cf_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  std::int32_t cells_modified = 0;

  if (on_device) {
    const std::int32_t workers = (size < kMaxRedWorkers) ? size : kMaxRedWorkers;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256) \
    is_device_ptr(bslab, d_cfields) reduction(+ : cells_modified)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : cells_modified)
#endif
    for (std::int32_t w = 0; w < workers; w++) {
      std::int32_t loc_mod = 0;
      for (std::int32_t idx = w; idx < size; idx += workers) {
        const std::int32_t k = idx / dim01;
        const std::int32_t rem = idx - k * dim01;
        const std::int32_t j = rem / prm.dim0;
        const std::int32_t i = rem - j * prm.dim0;

        enzo::Coord delx =
            prm.grid_left[0] +
            (static_cast<enzo::Coord>(i - prm.gs[0]) + enzo::Coord(0.5)) * prm.dx[0] -
            prm.star_pos[0];
        enzo::Coord dely =
            prm.grid_left[1] +
            (static_cast<enzo::Coord>(j - prm.gs[1]) + enzo::Coord(0.5)) * prm.dx[1] -
            prm.star_pos[1];
        enzo::Coord delz =
            prm.grid_left[2] +
            (static_cast<enzo::Coord>(k - prm.gs[2]) + enzo::Coord(0.5)) * prm.dx[2] -
            prm.star_pos[2];
        const enzo::Real sx = (delx >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
        const enzo::Real sy = (dely >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
        const enzo::Real sz = (delz >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
        delx = std::fabs(delx);
        dely = std::fabs(dely);
        delz = std::fabs(delz);
        delx = enzo::min(delx, prm.domain_width[0] - delx);
        dely = enzo::min(dely, prm.domain_width[1] - dely);
        delz = enzo::min(delz, prm.domain_width[2] - delz);

        const enzo::Coord r2 = delx * delx + dely * dely + delz * delz;
        if (r2 > static_cast<enzo::Coord>(outer_r2))
          continue;

        enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;

        if (prm.mode == SphereFeedbackMode::kSupernova ||
            prm.mode == SphereFeedbackMode::kMbhThermal) {
          const enzo::Real r1 = static_cast<enzo::Real>(std::sqrt(r2)) / prm.radius;
          const enzo::Real ramp =
              enzo::Real(0.98) *
              (enzo::Real(0.5) -
               enzo::Real(0.5) * std::tanh(enzo::Real(10.0) * (r1 - enzo::Real(1.0))));
          const enzo::Real factor = enzo::Real(0.578704);

          const enzo::Real old_rho = f_d[idx];
          const enzo::Real new_rho = old_rho + factor * static_cast<enzo::Real>(prm.ejecta_density);
          f_d[idx] = new_rho;

          enzo::Real b2_half = enzo::Real(0);
          if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0) {
            const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
            const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
            const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
            b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
          }

          const enzo::Real dE_vol =
              (prm.mode == SphereFeedbackMode::kSupernova)
                  ? static_cast<enzo::Real>(ramp * factor * prm.ejecta_density *
                                            prm.ejecta_thermal_energy)
                  : static_cast<enzo::Real>(ramp * factor * prm.ejecta_thermal_energy);

          enzo::Real *const f_te = bslab + static_cast<std::int64_t>(prm.f_te) * fs;
          if (prm.f_ge >= 0 && prm.dual_energy) {
            enzo::Real *const f_ge = bslab + static_cast<std::int64_t>(prm.f_ge) * fs;
            enzo::Real new_ge = (old_rho * f_ge[idx] + dE_vol) / new_rho;
            new_ge = enzo::min(new_ge, prm.max_ge);
            f_ge[idx] = new_ge;
            const enzo::Real vx = bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx];
            const enzo::Real vy = bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx];
            const enzo::Real vz = bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx];
            f_te[idx] =
                new_ge + enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz) + b2_half / new_rho;
          } else {
            const enzo::Real te_hydro_old = f_te[idx] - b2_half / old_rho;
            enzo::Real new_te_hydro = (old_rho * te_hydro_old + dE_vol) / new_rho;
            new_te_hydro = enzo::min(new_te_hydro, prm.max_ge);
            f_te[idx] = new_te_hydro + b2_half / new_rho;
          }

          const enzo::Real delta_fz =
              (prm.metallicity_field && r2 <= static_cast<enzo::Coord>(metal_r2))
                  ? static_cast<enzo::Real>(prm.ejecta_metal_density / static_cast<double>(old_rho))
                  : enzo::Real(0);
          const double inc = static_cast<double>(new_rho) / static_cast<double>(old_rho) -
                             static_cast<double>(delta_fz);
          const enzo::Real inc_r = static_cast<enzo::Real>(inc);
          if (prm.multi_species > 0) {
            bslab[static_cast<std::int64_t>(prm.f_de) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_hi) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_hii) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_hei) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_heii) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_heiii) * fs + idx] *= inc_r;
          }
          if (prm.multi_species > 1) {
            bslab[static_cast<std::int64_t>(prm.f_hm) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_h2ii) * fs + idx] *= inc_r;
          }
          if (prm.multi_species > 2) {
            bslab[static_cast<std::int64_t>(prm.f_di) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_dii) * fs + idx] *= inc_r;
            bslab[static_cast<std::int64_t>(prm.f_hdi) * fs + idx] *= inc_r;
          }
          if (prm.metallicity_field && prm.f_metal >= 0) {
            bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] +=
                static_cast<enzo::Real>(prm.ejecta_metal_density);
          }
          if (prm.mode == SphereFeedbackMode::kMbhThermal && prm.f_mbh_col > 0) {
            bslab[static_cast<std::int64_t>(prm.f_mbh_col) * fs + idx] +=
                factor * static_cast<enzo::Real>(prm.ejecta_density);
          }
          loc_mod++;
        } else if (prm.mode == SphereFeedbackMode::kStroemgren) {
          const enzo::Coord R_rad = std::sqrt(r2);
          const enzo::Real r1 = static_cast<enzo::Real>(R_rad) / prm.radius;
          const enzo::Real ramp =
              enzo::min(enzo::max(enzo::Real(1.0) - (r1 - enzo::Real(0.8)) / enzo::Real(0.4),
                                  enzo::Real(0.01)),
                        enzo::Real(1.0));
          const enzo::Real new_rho = static_cast<enzo::Real>(prm.ejecta_density) * ramp;
          f_d[idx] = new_rho;

          const enzo::Real speed = stroem_coef * (r1 * r1 + enzo::Real(2.0) * r1) * ramp;
          enzo::Real vx = prm.star_vel[0];
          enzo::Real vy = prm.star_vel[1];
          enzo::Real vz = prm.star_vel[2];
          if (R_rad > enzo::Coord(1.0e-6)) {
            vx += sx * speed * static_cast<enzo::Real>(delx / R_rad);
            vy += sy * speed * static_cast<enzo::Real>(dely / R_rad);
            vz += sz * speed * static_cast<enzo::Real>(delz / R_rad);
          }
          bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx] = vx;
          bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx] = vy;
          bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx] = vz;

          const enzo::Real eth = static_cast<enzo::Real>(prm.ejecta_thermal_energy) * ramp;
          if (prm.f_ge >= 0 && prm.dual_energy)
            bslab[static_cast<std::int64_t>(prm.f_ge) * fs + idx] = eth;
          enzo::Real te_val = eth;
          if (prm.hydro_method != Zeus_Hydro) {
            te_val += enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz);
            if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 &&
                new_rho > enzo::Real(0)) {
              const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
              const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
              const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
              te_val += enzo::eos::magnetic_energy_spec(new_rho, bx, by, bz);
            }
          }
          bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] = te_val;
          loc_mod++;
        } else if (prm.mode == SphereFeedbackMode::kFormation) {
          const enzo::Real old_rho = f_d[idx];
          const enzo::Real new_rho = static_cast<enzo::Real>(prm.ejecta_density);
          const enzo::Real metallicity =
              (prm.metallicity_field && prm.f_metal >= 0)
                  ? (bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] / old_rho)
                  : enzo::Real(0);
          const enzo::Real fhz = prm.fh * (enzo::Real(1.0) - metallicity);
          const enzo::Real fhez = (enzo::Real(1.0) - prm.fh) * (enzo::Real(1.0) - metallicity);
          const enzo::Real rho_change = new_rho / old_rho;
          f_d[idx] = new_rho;

          const enzo::Real ion_frac = enzo::Real(0.999);
          if (prm.multi_species > 0) {
            bslab[static_cast<std::int64_t>(prm.f_de) * fs + idx] = new_rho * ion_frac;
            bslab[static_cast<std::int64_t>(prm.f_hi) * fs + idx] =
                new_rho * (enzo::Real(1.0) - ion_frac) * fhz;
            bslab[static_cast<std::int64_t>(prm.f_hii) * fs + idx] = new_rho * ion_frac * fhz;
            bslab[static_cast<std::int64_t>(prm.f_hei) * fs + idx] =
                new_rho * (enzo::Real(1.0) - ion_frac) * fhez;
            bslab[static_cast<std::int64_t>(prm.f_heii) * fs + idx] = new_rho * ion_frac * fhez;
            bslab[static_cast<std::int64_t>(prm.f_heiii) * fs + idx] =
                enzo::Real(1.0e-10) * new_rho;
          }
          if (prm.multi_species > 1) {
            bslab[static_cast<std::int64_t>(prm.f_hm) * fs + idx] = enzo::Real(1.0e-20);
            bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] = enzo::Real(1.0e-20);
            bslab[static_cast<std::int64_t>(prm.f_h2ii) * fs + idx] = enzo::Real(1.0e-20);
          }
          if (prm.multi_species > 2) {
            bslab[static_cast<std::int64_t>(prm.f_di) * fs + idx] =
                new_rho * prm.fh * prm.d_to_h * (enzo::Real(1.0) - ion_frac);
            bslab[static_cast<std::int64_t>(prm.f_dii) * fs + idx] =
                new_rho * prm.fh * prm.d_to_h * ion_frac;
            bslab[static_cast<std::int64_t>(prm.f_hdi) * fs + idx] = enzo::Real(1.0e-20) * new_rho;
          }
          for (std::int32_t nc = 0; nc < 7; nc++) {
            const std::int16_t cf = d_cfields[nc];
            if (cf > 0)
              bslab[static_cast<std::int64_t>(cf) * fs + idx] *= rho_change;
          }
          // Preserve fixed 0.5*B^2 in TENum if MHD is enabled
          if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 && prm.f_te >= 0) {
            const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
            const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
            const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
            const enzo::Real b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
            bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] +=
                b2_half * (enzo::Real(1.0) / new_rho - enzo::Real(1.0) / old_rho);
          }
          loc_mod++;
        } else if (prm.mode == SphereFeedbackMode::kColorField && prm.f_color_forbid >= 0) {
          bslab[static_cast<std::int64_t>(prm.f_color_forbid) * fs + idx] = f_d[idx];
          loc_mod++;
        }
      }
      cells_modified += loc_mod;
    }
  } else {
    // Host path sharing the exact same formulas (for unit parity & CPU fallback)
    for (std::int32_t idx = 0; idx < size; idx++) {
      const std::int32_t k = idx / dim01;
      const std::int32_t rem = idx - k * dim01;
      const std::int32_t j = rem / prm.dim0;
      const std::int32_t i = rem - j * prm.dim0;

      enzo::Coord delx = prm.grid_left[0] +
                         (static_cast<enzo::Coord>(i - prm.gs[0]) + enzo::Coord(0.5)) * prm.dx[0] -
                         prm.star_pos[0];
      enzo::Coord dely = prm.grid_left[1] +
                         (static_cast<enzo::Coord>(j - prm.gs[1]) + enzo::Coord(0.5)) * prm.dx[1] -
                         prm.star_pos[1];
      enzo::Coord delz = prm.grid_left[2] +
                         (static_cast<enzo::Coord>(k - prm.gs[2]) + enzo::Coord(0.5)) * prm.dx[2] -
                         prm.star_pos[2];
      const enzo::Real sx = (delx >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
      const enzo::Real sy = (dely >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
      const enzo::Real sz = (delz >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
      delx = std::fabs(delx);
      dely = std::fabs(dely);
      delz = std::fabs(delz);
      delx = enzo::min(delx, prm.domain_width[0] - delx);
      dely = enzo::min(dely, prm.domain_width[1] - dely);
      delz = enzo::min(delz, prm.domain_width[2] - delz);

      const enzo::Coord r2 = delx * delx + dely * dely + delz * delz;
      if (r2 > static_cast<enzo::Coord>(outer_r2))
        continue;

      enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
      if (prm.mode == SphereFeedbackMode::kSupernova ||
          prm.mode == SphereFeedbackMode::kMbhThermal) {
        const enzo::Real r1 = static_cast<enzo::Real>(std::sqrt(r2)) / prm.radius;
        const enzo::Real ramp =
            enzo::Real(0.98) *
            (enzo::Real(0.5) -
             enzo::Real(0.5) * std::tanh(enzo::Real(10.0) * (r1 - enzo::Real(1.0))));
        const enzo::Real factor = enzo::Real(0.578704);
        const enzo::Real old_rho = f_d[idx];
        const enzo::Real new_rho = old_rho + factor * static_cast<enzo::Real>(prm.ejecta_density);
        f_d[idx] = new_rho;

        enzo::Real b2_half = enzo::Real(0);
        if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0) {
          const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
          const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
          const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
          b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
        }
        const enzo::Real dE_vol =
            (prm.mode == SphereFeedbackMode::kSupernova)
                ? static_cast<enzo::Real>(ramp * factor * prm.ejecta_density *
                                          prm.ejecta_thermal_energy)
                : static_cast<enzo::Real>(ramp * factor * prm.ejecta_thermal_energy);
        enzo::Real *const f_te = bslab + static_cast<std::int64_t>(prm.f_te) * fs;
        if (prm.f_ge >= 0 && prm.dual_energy) {
          enzo::Real *const f_ge = bslab + static_cast<std::int64_t>(prm.f_ge) * fs;
          enzo::Real new_ge = enzo::min((old_rho * f_ge[idx] + dE_vol) / new_rho, prm.max_ge);
          f_ge[idx] = new_ge;
          const enzo::Real vx = bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx];
          const enzo::Real vy = bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx];
          const enzo::Real vz = bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx];
          f_te[idx] = new_ge + enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz) + b2_half / new_rho;
        } else {
          const enzo::Real te_hydro_old = f_te[idx] - b2_half / old_rho;
          f_te[idx] = enzo::min((old_rho * te_hydro_old + dE_vol) / new_rho, prm.max_ge) +
                      b2_half / new_rho;
        }
        const enzo::Real delta_fz =
            (prm.metallicity_field && r2 <= static_cast<enzo::Coord>(metal_r2))
                ? static_cast<enzo::Real>(prm.ejecta_metal_density / static_cast<double>(old_rho))
                : enzo::Real(0);
        const enzo::Real inc_r =
            static_cast<enzo::Real>(static_cast<double>(new_rho) / static_cast<double>(old_rho) -
                                    static_cast<double>(delta_fz));
        if (prm.multi_species > 0) {
          bslab[static_cast<std::int64_t>(prm.f_de) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_hi) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_hii) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_hei) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_heii) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_heiii) * fs + idx] *= inc_r;
        }
        if (prm.multi_species > 1) {
          bslab[static_cast<std::int64_t>(prm.f_hm) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_h2ii) * fs + idx] *= inc_r;
        }
        if (prm.multi_species > 2) {
          bslab[static_cast<std::int64_t>(prm.f_di) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_dii) * fs + idx] *= inc_r;
          bslab[static_cast<std::int64_t>(prm.f_hdi) * fs + idx] *= inc_r;
        }
        if (prm.metallicity_field && prm.f_metal >= 0) {
          bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] +=
              static_cast<enzo::Real>(prm.ejecta_metal_density);
        }
        if (prm.mode == SphereFeedbackMode::kMbhThermal && prm.f_mbh_col > 0) {
          bslab[static_cast<std::int64_t>(prm.f_mbh_col) * fs + idx] +=
              factor * static_cast<enzo::Real>(prm.ejecta_density);
        }
        cells_modified++;
      } else if (prm.mode == SphereFeedbackMode::kStroemgren) {
        const enzo::Coord R_rad = std::sqrt(r2);
        const enzo::Real r1 = static_cast<enzo::Real>(R_rad) / prm.radius;
        const enzo::Real ramp = enzo::min(
            enzo::max(enzo::Real(1.0) - (r1 - enzo::Real(0.8)) / enzo::Real(0.4), enzo::Real(0.01)),
            enzo::Real(1.0));
        const enzo::Real new_rho = static_cast<enzo::Real>(prm.ejecta_density) * ramp;
        f_d[idx] = new_rho;
        const enzo::Real speed = stroem_coef * (r1 * r1 + enzo::Real(2.0) * r1) * ramp;
        enzo::Real vx = prm.star_vel[0], vy = prm.star_vel[1], vz = prm.star_vel[2];
        if (R_rad > enzo::Coord(1.0e-6)) {
          vx += sx * speed * static_cast<enzo::Real>(delx / R_rad);
          vy += sy * speed * static_cast<enzo::Real>(dely / R_rad);
          vz += sz * speed * static_cast<enzo::Real>(delz / R_rad);
        }
        bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx] = vx;
        bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx] = vy;
        bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx] = vz;
        const enzo::Real eth = static_cast<enzo::Real>(prm.ejecta_thermal_energy) * ramp;
        if (prm.f_ge >= 0 && prm.dual_energy)
          bslab[static_cast<std::int64_t>(prm.f_ge) * fs + idx] = eth;
        enzo::Real te_val = eth;
        if (prm.hydro_method != Zeus_Hydro) {
          te_val += enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz);
          if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 &&
              new_rho > enzo::Real(0)) {
            const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
            const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
            const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
            te_val += enzo::eos::magnetic_energy_spec(new_rho, bx, by, bz);
          }
        }
        bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] = te_val;
        cells_modified++;
      } else if (prm.mode == SphereFeedbackMode::kFormation) {
        const enzo::Real old_rho = f_d[idx];
        const enzo::Real new_rho = static_cast<enzo::Real>(prm.ejecta_density);
        const enzo::Real metallicity =
            (prm.metallicity_field && prm.f_metal >= 0)
                ? (bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] / old_rho)
                : enzo::Real(0);
        const enzo::Real fhz = prm.fh * (enzo::Real(1.0) - metallicity);
        const enzo::Real fhez = (enzo::Real(1.0) - prm.fh) * (enzo::Real(1.0) - metallicity);
        const enzo::Real rho_change = new_rho / old_rho;
        f_d[idx] = new_rho;
        const enzo::Real ion_frac = enzo::Real(0.999);
        if (prm.multi_species > 0) {
          bslab[static_cast<std::int64_t>(prm.f_de) * fs + idx] = new_rho * ion_frac;
          bslab[static_cast<std::int64_t>(prm.f_hi) * fs + idx] =
              new_rho * (enzo::Real(1.0) - ion_frac) * fhz;
          bslab[static_cast<std::int64_t>(prm.f_hii) * fs + idx] = new_rho * ion_frac * fhz;
          bslab[static_cast<std::int64_t>(prm.f_hei) * fs + idx] =
              new_rho * (enzo::Real(1.0) - ion_frac) * fhez;
          bslab[static_cast<std::int64_t>(prm.f_heii) * fs + idx] = new_rho * ion_frac * fhez;
          bslab[static_cast<std::int64_t>(prm.f_heiii) * fs + idx] = enzo::Real(1.0e-10) * new_rho;
        }
        if (prm.multi_species > 1) {
          bslab[static_cast<std::int64_t>(prm.f_hm) * fs + idx] = enzo::Real(1.0e-20);
          bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] = enzo::Real(1.0e-20);
          bslab[static_cast<std::int64_t>(prm.f_h2ii) * fs + idx] = enzo::Real(1.0e-20);
        }
        if (prm.multi_species > 2) {
          bslab[static_cast<std::int64_t>(prm.f_di) * fs + idx] =
              new_rho * prm.fh * prm.d_to_h * (enzo::Real(1.0) - ion_frac);
          bslab[static_cast<std::int64_t>(prm.f_dii) * fs + idx] =
              new_rho * prm.fh * prm.d_to_h * ion_frac;
          bslab[static_cast<std::int64_t>(prm.f_hdi) * fs + idx] = enzo::Real(1.0e-20) * new_rho;
        }
        for (std::int32_t nc = 0; nc < 7; nc++) {
          const std::int16_t cf = prm.color_fields[nc];
          if (cf > 0)
            bslab[static_cast<std::int64_t>(cf) * fs + idx] *= rho_change;
        }
        if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 && prm.f_te >= 0) {
          const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
          const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
          const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
          const enzo::Real b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
          bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] +=
              b2_half * (enzo::Real(1.0) / new_rho - enzo::Real(1.0) / old_rho);
        }
        cells_modified++;
      } else if (prm.mode == SphereFeedbackMode::kColorField && prm.f_color_forbid >= 0) {
        bslab[static_cast<std::int64_t>(prm.f_color_forbid) * fs + idx] = f_d[idx];
        cells_modified++;
      }
    }
  }

  if (on_device) {
    enzo::device_pool::free_device_slab(d_cfields, cf_bytes);
  }
  return cells_modified;
}

namespace {

struct StarBatchTile {
  std::int32_t grid_idx;
  std::int32_t cell_start;
};

inline std::size_t star_align128(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

}  // namespace

void FilterStarCandidatesBatchDevice(const std::vector<StarCandidateBatchGrid> &grids,
                                     const std::vector<SubgridBox> &all_subgrids,
                                     std::vector<std::uint8_t> &has_candidate_out) {
  const std::size_t ng = grids.size();
  has_candidate_out.assign(ng, 0);
  if (ng == 0)
    return;

  constexpr std::int32_t kTile = 256;
  std::vector<StarBatchTile> h_tiles;
  for (std::size_t gi = 0; gi < ng; ++gi) {
    const StarCandidateBatchGrid &g = grids[gi];
    if (g.bslab == nullptr || g.f_dens < 0)
      continue;
    const std::int32_t nx = g.ge0 - g.gs0 + 1;
    const std::int32_t ny = g.ge1 - g.gs1 + 1;
    const std::int32_t nz = g.ge2 - g.gs2 + 1;
    const std::int32_t nact = nx * ny * nz;
    if (nact <= 0)
      continue;
    for (std::int32_t cs = 0; cs < nact; cs += kTile) {
      h_tiles.push_back({static_cast<std::int32_t>(gi), cs});
    }
  }
  if (h_tiles.empty())
    return;

  const std::size_t ntiles = h_tiles.size();
  const std::size_t grids_bytes = ng * sizeof(StarCandidateBatchGrid);
  const std::size_t tiles_bytes = ntiles * sizeof(StarBatchTile);
  const std::size_t subs_bytes = all_subgrids.empty()
                                     ? sizeof(SubgridBox)
                                     : (all_subgrids.size() * sizeof(SubgridBox));
  const std::size_t flags_bytes = ng * sizeof(std::uint8_t);

  const std::size_t off_grids = 0;
  const std::size_t off_tiles = star_align128(grids_bytes);
  const std::size_t off_subs = star_align128(off_tiles + tiles_bytes);
  const std::size_t off_flags = star_align128(off_subs + subs_bytes);
  const std::size_t total_bytes = star_align128(off_flags + flags_bytes);

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  std::memcpy(h_pack.data() + off_grids, grids.data(), grids_bytes);
  std::memcpy(h_pack.data() + off_tiles, h_tiles.data(), tiles_bytes);
  if (!all_subgrids.empty()) {
    std::memcpy(h_pack.data() + off_subs, all_subgrids.data(), subs_bytes);
  }

  auto *d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
  enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);

  const StarCandidateBatchGrid *d_grids =
      reinterpret_cast<const StarCandidateBatchGrid *>(d_pack + off_grids);
  const StarBatchTile *d_tiles = reinterpret_cast<const StarBatchTile *>(d_pack + off_tiles);
  const SubgridBox *d_subs = reinterpret_cast<const SubgridBox *>(d_pack + off_subs);
  std::uint8_t *d_flags = d_pack + off_flags;

  const std::size_t total_threads = ntiles * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_grids, d_tiles, d_subs, d_flags)
#endif
  for (std::size_t wi = 0; wi < total_threads; ++wi) {
    const std::size_t bid = wi / static_cast<std::size_t>(kTile);
    const std::int32_t tid = static_cast<std::int32_t>(wi - bid * static_cast<std::size_t>(kTile));
    const StarBatchTile tile = d_tiles[bid];
    const std::int32_t gi = tile.grid_idx;
    const StarCandidateBatchGrid gd = d_grids[gi];
    const std::int32_t nx = gd.ge0 - gd.gs0 + 1;
    const std::int32_t ny = gd.ge1 - gd.gs1 + 1;
    const std::int32_t nz = gd.ge2 - gd.gs2 + 1;
    const std::int32_t nact = nx * ny * nz;
    const std::int32_t c = tile.cell_start + tid;
    if (c < nact) {
      const std::int32_t nxy = nx * ny;
      const std::int32_t kk = c / nxy;
      const std::int32_t rem = c - kk * nxy;
      const std::int32_t jj = rem / nx;
      const std::int32_t ii = rem - jj * nx;
      const std::int32_t i = ii + gd.gs0;
      const std::int32_t j = jj + gd.gs1;
      const std::int32_t k = kk + gd.gs2;

      const std::int64_t fs = static_cast<std::int64_t>(gd.fstride);
      const std::int32_t idx = (k * gd.dim1 + j) * gd.dim0 + i;
      const enzo::Real rho = gd.bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
      if (rho >= gd.rho_thresh) {
        bool refined = false;
        const std::int32_t sub_end = gd.sub_start + gd.sub_count;
        for (std::int32_t s = gd.sub_start; s < sub_end; ++s) {
          const SubgridBox b = d_subs[s];
          if (i >= b.is0 && i <= b.ie0 && j >= b.is1 && j <= b.ie1 && k >= b.is2 && k <= b.ie2) {
            refined = true;
            break;
          }
        }
        if (!refined) {
          bool pass = true;
          if (gd.check_div && gd.f_vx >= 0 && gd.f_vy >= 0 && gd.f_vz >= 0) {
            const std::int32_t off_y = gd.dim0;
            const std::int32_t off_z = gd.dim0 * gd.dim1;
            const enzo::Real *f_vx = gd.bslab + static_cast<std::int64_t>(gd.f_vx) * fs;
            const enzo::Real *f_vy = gd.bslab + static_cast<std::int64_t>(gd.f_vy) * fs;
            const enzo::Real *f_vz = gd.bslab + static_cast<std::int64_t>(gd.f_vz) * fs;
            const enzo::Real div =
                gd.is_zeus
                    ? ((f_vx[idx + 1] - f_vx[idx]) + (f_vy[idx + off_y] - f_vy[idx]) +
                       (f_vz[idx + off_z] - f_vz[idx]))
                    : ((f_vx[idx + 1] - f_vx[idx - 1]) + (f_vy[idx + off_y] - f_vy[idx - off_y]) +
                       (f_vz[idx + off_z] - f_vz[idx - off_z]));
            if (div >= enzo::Real(0))
              pass = false;
          }
          if (pass) {
            d_flags[gi] = 1;
          }
        }
      }
    }
  }

  enzo::device_pool::memcpy_d2h(has_candidate_out.data(), d_flags, flags_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  enzo::device_pool::free_device_slab(d_pack, total_bytes);
}

}  // namespace enzo::star
