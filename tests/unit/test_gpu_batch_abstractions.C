/***********************************************************************
/
/  UNIT TEST: GPU/OPENMP BATCH ABSTRACTIONS & SINGLE-SOURCE LAYERS 1-4
/
/  PURPOSE:
/    Validates the layered GPU/OpenMP deduplication abstractions across
/    Serial, CPU OpenMP, HOST_FALLBACK, and GPU NVPTX target builds:
/      1. StagingPack (128B alignment, multi-slice upload/download,
/         download_scalar) & PersistentDeviceBuffer (grow, reuse, zero, release)
/      2. ParticleSlabLayout & target-safe copy_one_particle_3d
/      3. EnzoExec OffloadCallable (parallel_for_1d, min/max/sum)
/         & EnzoBatchExec (BatchTile, for_each_tiled_batch, upper_bound_segment,
/         for_each_segmented, atomic_claim_slot, bitmask ops, popcount32)
/      4. EnzoBoxGeometry (unflatten_3d, grid_offset_3d, 27-image
/         periodic enumeration) & EnzoProlongationKernels (SecondOrderA linear
/         exactness + extrema monotonicity, trilinear CIC, potential prolong,
/         DEF total-energy restoration)
/      5. Target-offloadable EnzoEOS.h (pressure, sound speed, DEF restore)
/      6. Multi-threaded thread_local EnzoScratchPool concurrent isolation
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceFFT.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoHollowShell3D.h"
#include "EnzoParticleSlabLayout.h"
#include "EnzoProlongationKernels.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "FindSubgridsDeviceInternal.h"

int SetDefaultGlobalValues(TopGridData &MetaData);

void my_exit(int status) {
  std::exit(static_cast<int>(status));
}

#define REQUIRE(cond)                                                       \
  do {                                                                      \
    if (!(cond)) {                                                          \
      std::fprintf(stderr, "FAIL: %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      return 1;                                                             \
    }                                                                       \
  } while (0)

namespace {

ENZO_BEGIN_DECLARE_TARGET
struct LinearFieldLoader {
  Real a0;
  Real ax;
  Real ay;
  Real az;
  inline Real operator()(int i, int j, int k) const noexcept {
    return a0 + ax * static_cast<Real>(i) + ay * static_cast<Real>(j) + az * static_cast<Real>(k);
  }
};

struct SpikeFieldLoader {
  int ci;
  int cj;
  int ck;
  Real base;
  Real peak;
  inline Real operator()(int i, int j, int k) const noexcept {
    return (i == ci && j == cj && k == ck) ? peak : base;
  }
};
ENZO_END_DECLARE_TARGET

int test_staging_and_persistent_buffer() {
  REQUIRE(enzo::staging::align128(0) == 0);
  REQUIRE(enzo::staging::align128(1) == 128);
  REQUIRE(enzo::staging::align128(128) == 128);
  REQUIRE(enzo::staging::align128(129) == 256);

  std::vector<std::int32_t> h_in = {3, 7, 11, 13, 17, 19, 23, 29};
  enzo::staging::StagingPack pack;
  const auto s_in = pack.reserve(h_in);
  const auto s_out = pack.reserve<std::int32_t>(h_in.size());
  const auto s_sum = pack.reserve<std::int32_t>(1);
  REQUIRE(s_in.offset == 0);
  REQUIRE(s_out.offset % 128 == 0);
  REQUIRE(s_sum.offset % 128 == 0);

  pack.allocate();
  pack.copy_in(s_in, h_in);
  pack.zero_in(s_out);
  pack.copy_in_scalar(s_sum, std::int32_t(0));
  pack.upload();

  const std::int32_t *d_in = pack.device_ptr(s_in);
  std::int32_t *d_out = pack.device_ptr(s_out);
  std::int32_t *d_sum = pack.device_ptr(s_sum);

  enzo::exec::parallel_for_1d(static_cast<int>(h_in.size()), enzo::exec::ExecPolicy{true, 1, 0},
                              [d_in, d_out, d_sum](int i) noexcept {
                                const std::int32_t v = d_in[i] * 2;
                                d_out[i] = v;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                                *d_sum += v;
                              });

  std::vector<std::int32_t> h_out(h_in.size(), 0);
  pack.download_into(s_out, h_out.data(), h_out.size());
  const std::int32_t h_sum = pack.download_scalar(s_sum);
  std::int32_t expected_sum = 0;
  for (std::size_t i = 0; i < h_in.size(); ++i) {
    REQUIRE(h_out[i] == h_in[i] * 2);
    expected_sum += h_in[i] * 2;
  }
  REQUIRE(h_sum == expected_sum);

  enzo::staging::PersistentDeviceBuffer pbuf;
  REQUIRE(pbuf.empty());
  void *p1 = pbuf.ensure_bytes(200);
  if (enzo::target::gpu_active()) {
    REQUIRE(p1 != nullptr);
    REQUIRE(pbuf.capacity() == 256);
    void *p2 = pbuf.ensure_bytes(128);
    REQUIRE(p2 == p1);
    REQUIRE(pbuf.capacity() == 256);
    pbuf.zero(1024);
    REQUIRE(pbuf.capacity() >= 1024);
    pbuf.release();
    REQUIRE(pbuf.empty());
  } else {
    REQUIRE(p1 == nullptr);
    pbuf.release();
    REQUIRE(pbuf.empty());
  }
  return 0;
}

int test_particle_slab_layout() {
  const auto lay = enzo::slab::ParticleSlabLayout::compute(4, 3, 2);
  REQUIRE(lay.total_bytes > 0);
  REQUIRE(lay.total_bytes % 128 == 0);
  REQUIRE(lay.pos_off[0] == 0);
  REQUIRE(lay.vel_off[0] > lay.pos_off[2]);
  REQUIRE(lay.mass_off > lay.vel_off[2]);
  REQUIRE(lay.num_off > lay.mass_off);
  REQUIRE(lay.type_off > lay.num_off);
  REQUIRE(lay.attr_off[0] > lay.type_off);

  enzo::staging::StagingPack pack;
  const auto s_src = pack.reserve_bytes(lay.total_bytes);
  const auto s_dst = pack.reserve_bytes(lay.total_bytes);
  pack.allocate();
  pack.zero_in(s_src);
  pack.zero_in(s_dst);

  auto *h_src = pack.host_ptr(s_src);
  for (int d = 0; d < 3; ++d) {
    reinterpret_cast<FLOAT *>(h_src + lay.pos_off[d])[2] = static_cast<FLOAT>(1.25 + 0.5 * d);
    reinterpret_cast<Real *>(h_src + lay.vel_off[d])[2] = static_cast<Real>(-2.0 + d);
  }
  reinterpret_cast<Real *>(h_src + lay.mass_off)[2] = Real(3.5);
  reinterpret_cast<PINT *>(h_src + lay.num_off)[2] = PINT(42);
  reinterpret_cast<int *>(h_src + lay.type_off)[2] = int(2);
  reinterpret_cast<Real *>(h_src + lay.attr_off[0])[2] = Real(7.25);
  reinterpret_cast<Real *>(h_src + lay.attr_off[1])[2] = Real(9.5);
  pack.upload();

  const std::uint8_t *d_src = pack.device_ptr(s_src);
  std::uint8_t *d_dst = pack.device_ptr(s_dst);
  enzo::exec::parallel_for_1d(1, enzo::exec::ExecPolicy{true, 1, 0}, [d_src, d_dst](int) noexcept {
    enzo::slab::copy_one_particle_3d(d_src, 4, 2, d_dst, 4, 1, 2, Real(2.0), true);
  });

  pack.download_slice(s_dst);
  const auto *h_dst = pack.host_ptr(s_dst);
  for (int d = 0; d < 3; ++d) {
    REQUIRE(reinterpret_cast<const FLOAT *>(h_dst + lay.pos_off[d])[1] ==
            static_cast<FLOAT>(1.25 + 0.5 * d));
    REQUIRE(reinterpret_cast<const Real *>(h_dst + lay.vel_off[d])[1] ==
            static_cast<Real>(-2.0 + d));
  }
  REQUIRE(reinterpret_cast<const Real *>(h_dst + lay.mass_off)[1] == Real(7.0));
  REQUIRE(reinterpret_cast<const PINT *>(h_dst + lay.num_off)[1] == PINT(42));
  REQUIRE(reinterpret_cast<const int *>(h_dst + lay.type_off)[1] == int(2));
  REQUIRE(reinterpret_cast<const Real *>(h_dst + lay.attr_off[0])[1] == Real(7.25));
  REQUIRE(reinterpret_cast<const Real *>(h_dst + lay.attr_off[1])[1] == Real(9.5));
  return 0;
}

int test_exec_and_batch_primitives() {
  // 1. Reductions (min, max, sum)
  const int n = 1024;
  const enzo::exec::ExecPolicy pol{true, 64, 0};
  const Real rmin = enzo::exec::parallel_reduce_min<Real>(
      n, Real(1.0e9), pol,
      [](int i) noexcept -> Real { return static_cast<Real>((i - 300) * (i - 300) + 5); });
  const Real rmax = enzo::exec::parallel_reduce_max<Real>(
      n, Real(-1.0e9), pol, [](int i) noexcept -> Real { return static_cast<Real>(i); });
  const std::int64_t rsum = enzo::exec::parallel_reduce_sum<std::int64_t>(
      n, std::int64_t(0), pol,
      [](int i) noexcept -> std::int64_t { return static_cast<std::int64_t>(i + 1); });
  REQUIRE(rmin == Real(5));
  REQUIRE(rmax == Real(n - 1));
  REQUIRE(rsum == static_cast<std::int64_t>(n) * (n + 1) / 2);

  // 2. Tiled batch + atomic compaction + bitmasks
  const std::vector<std::int32_t> item_sizes = {10, 300, 0, 513};
  const auto tiles = enzo::batch::build_batch_tiles(
      item_sizes.size(), [&](std::size_t i) { return item_sizes[i]; }, 256);
  REQUIRE(tiles.size() == 1 + 2 + 0 + 3);

  std::vector<std::size_t> prefix(item_sizes.size() + 1, 0);
  for (std::size_t i = 0; i < item_sizes.size(); ++i) {
    prefix[i + 1] = prefix[i] + static_cast<std::size_t>(item_sizes[i]);
  }
  const std::size_t total_elems = prefix.back();
  const std::size_t nwords = (total_elems + 31) / 32;

  enzo::staging::StagingPack pack;
  const auto s_tiles = pack.reserve(tiles);
  const auto s_sizes = pack.reserve(item_sizes);
  const auto s_pref = pack.reserve(prefix);
  const auto s_tiled_out = pack.reserve<std::int32_t>(total_elems);
  const auto s_seg_out = pack.reserve<std::int32_t>(total_elems);
  const auto s_bits = pack.reserve<std::uint32_t>(nwords);
  const auto s_cnt = pack.reserve<std::int32_t>(1);
  const auto s_compact = pack.reserve<std::int32_t>(total_elems);
  pack.allocate();
  pack.copy_in(s_tiles, tiles);
  pack.copy_in(s_sizes, item_sizes);
  pack.copy_in(s_pref, prefix);
  pack.zero_in(s_tiled_out);
  pack.zero_in(s_seg_out);
  pack.zero_in(s_bits);
  pack.copy_in_scalar(s_cnt, std::int32_t(0));
  pack.zero_in(s_compact);
  pack.upload();

  const auto *d_tiles = pack.device_ptr(s_tiles);
  const auto *d_sizes = pack.device_ptr(s_sizes);
  const auto *d_pref = pack.device_ptr(s_pref);
  auto *d_tiled_out = pack.device_ptr(s_tiled_out);
  auto *d_seg_out = pack.device_ptr(s_seg_out);
  auto *d_bits = pack.device_ptr(s_bits);
  auto *d_cnt = pack.device_ptr(s_cnt);
  auto *d_compact = pack.device_ptr(s_compact);

  enzo::batch::for_each_tiled_batch<256>(
      d_tiles, tiles.size(),
      [d_sizes, d_pref, d_tiled_out, d_bits, d_cnt, d_compact](std::int32_t item,
                                                               std::int32_t elem) noexcept {
        if (elem >= d_sizes[item]) {
          return;
        }
        const std::size_t gidx = d_pref[item] + static_cast<std::size_t>(elem);
        d_tiled_out[gidx] = item * 10000 + elem;
        if ((gidx % 7u) == 0u) {
          enzo::batch::bitmask_set_atomic(d_bits, gidx);
          const std::int32_t slot = enzo::batch::atomic_claim_slot(d_cnt);
          d_compact[slot] = static_cast<std::int32_t>(gidx);
        }
      });

  enzo::batch::for_each_segmented(d_pref, item_sizes.size(), total_elems,
                                  [d_pref, d_seg_out](std::size_t seg, std::size_t local) noexcept {
                                    const std::size_t gidx = d_pref[seg] + local;
                                    d_seg_out[gidx] = static_cast<std::int32_t>(seg) * 10000 +
                                                      static_cast<std::int32_t>(local);
                                  });

  std::vector<std::int32_t> h_tiled(total_elems, -1);
  std::vector<std::int32_t> h_seg(total_elems, -1);
  std::vector<std::uint32_t> h_bits(nwords, 0);
  pack.download_into(s_tiled_out, h_tiled.data(), total_elems);
  pack.download_into(s_seg_out, h_seg.data(), total_elems);
  pack.download_into(s_bits, h_bits.data(), nwords);
  const std::int32_t h_cnt = pack.download_scalar(s_cnt);

  std::uint32_t pop_total = 0;
  for (std::size_t w = 0; w < nwords; ++w) {
    pop_total += enzo::batch::popcount32(h_bits[w]);
  }
  const std::int32_t expected_hits = static_cast<std::int32_t>((total_elems + 6) / 7);
  REQUIRE(h_cnt == expected_hits);
  REQUIRE(static_cast<std::int32_t>(pop_total) == expected_hits);

  for (std::size_t i = 0; i < total_elems; ++i) {
    REQUIRE(h_tiled[i] == h_seg[i]);
    REQUIRE(enzo::batch::bitmask_test(h_bits.data(), i) == ((i % 7u) == 0u));
  }
  return 0;
}

int test_box_geometry_prolongation_and_eos() {
  // 1. 3D unflatten + grid_offset roundtrip
  const int nx = 5, ny = 7, nz = 4;
  for (int flat = 0; flat < nx * ny * nz; ++flat) {
    int i = -1, j = -1, k = -1;
    enzo::geo::unflatten_3d(flat, nx, ny, i, j, k);
    REQUIRE(enzo::geo::grid_offset_3d(i, j, k, nx, ny) == static_cast<std::size_t>(flat));
  }

  // 2. 27-image periodic enumeration
  const FLOAT dom_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT dom_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT dst_l[3] = {FLOAT(-0.1), FLOAT(-0.1), FLOAT(-0.1)};
  const FLOAT dst_r[3] = {FLOAT(1.1), FLOAT(1.1), FLOAT(1.1)};
  const boundary_type bc[3] = {periodic, periodic, periodic};
  int shift_count = 0;
  enzo::geo::enumerate_periodic_images_3d(3, dst_l, dst_r, bc, bc, dom_l, dom_r, true,
                                          [&](const FLOAT *) { ++shift_count; });
  REQUIRE(shift_count == 27);

  // 3. Target-executed SecondOrderA slopes, trilinear, DEF restore, and EnzoEOS
  enzo::staging::StagingPack pack;
  const auto s_res = pack.reserve<Real>(8);
  const auto s_err = pack.reserve<std::int32_t>(1);
  pack.allocate();
  pack.zero_in(s_res);
  pack.copy_in_scalar(s_err, std::int32_t(0));
  pack.upload();

  Real *d_res = pack.device_ptr(s_res);
  std::int32_t *d_err = pack.device_ptr(s_err);
  const Real tiny_v = static_cast<Real>(tiny_number);
  const Real eps_v = static_cast<Real>(1.0e-35);

  enzo::exec::parallel_for_1d(
      1, enzo::exec::ExecPolicy{true, 1, 0}, [d_res, d_err, tiny_v, eps_v](int) noexcept {
        // Exact linear field f = 2 + 3*i - 4*j + 5*k -> slopes must reproduce (3, -4, 5)
        LinearFieldLoader lin{Real(2.0), Real(3.0), Real(-4.0), Real(5.0)};
        Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
        enzo::prolong::compute_second_order_a_slopes_3d(lin, 2, 3, 4, tiny_v, eps_v, d_err, fbar,
                                                        fx, fy, fz);
        d_res[0] = fbar;
        d_res[1] = fx;
        d_res[2] = fy;
        d_res[3] = fz;

        // Local extremum spike -> SecondOrderA must clamp all slopes to zero
        SpikeFieldLoader spk{2, 2, 2, Real(1.0), Real(10.0)};
        Real sb = Real(0.0), sx = Real(0.0), sy = Real(0.0), sz = Real(0.0);
        enzo::prolong::compute_second_order_a_slopes_3d(spk, 2, 2, 2, tiny_v, eps_v, d_err, sb, sx,
                                                        sy, sz);
        d_res[4] = enzo::abs(sx) + enzo::abs(sy) + enzo::abs(sz);

        // Trilinear interpolation on linear field at midpoint (0.5, 0.5, 0.5)
        d_res[5] = enzo::prolong::eval_trilinear_3d(lin, 2, 3, 4, Real(0.5), Real(0.5), Real(0.5));

        // Target-offloadable EnzoEOS pressure + DEF total energy restore
        enzo::eos::EOSParams ep{};
        ep.gamma = Real(5.0 / 3.0);
        ep.dual_energy = 1;
        ep.rank = 3;
        ep.max_vel_index = 3;
        const Real rho = Real(2.0);
        const Real ge = Real(1.5);
        const Real te = enzo::eos::restore_total_energy(ge, rho, Real(1.0), Real(2.0), Real(2.0),
                                                        Real(0.0), Real(0.0), Real(0.0), 3, false);
        const Real p = enzo::eos::compute_cell_pressure(rho, te, ge, Real(1.0), Real(2.0),
                                                        Real(2.0), Real(0.0), Real(0.0), Real(0.0),
                                                        Real(0.0), Real(0.0), Real(0.0), ep);
        d_res[6] = te;
        d_res[7] = p;
      });

  std::vector<Real> h_res(8, Real(0.0));
  pack.download_into(s_res, h_res.data(), 8);
  const std::int32_t h_err = pack.download_scalar(s_err);
  const Real tol = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-12);
  REQUIRE(h_err == 0);
  REQUIRE(std::fabs(h_res[0] - Real(2.0 + 6.0 - 12.0 + 20.0)) < tol);
  REQUIRE(std::fabs(h_res[1] - Real(3.0)) < tol);
  REQUIRE(std::fabs(h_res[2] - Real(-4.0)) < tol);
  REQUIRE(std::fabs(h_res[3] - Real(5.0)) < tol);
  REQUIRE(h_res[4] == Real(0.0));
  // Midpoint of (2..3, 3..4, 4..5) -> 2 + 3*2.5 - 4*3.5 + 5*4.5 = 18.0
  REQUIRE(std::fabs(h_res[5] - Real(18.0)) < tol);
  // te = ge + 0.5*(1+4+4) = 1.5 + 4.5 = 6.0; p = (5/3 - 1) * 2.0 * 1.5 = 2.0
  REQUIRE(std::fabs(h_res[6] - Real(6.0)) < tol);
  REQUIRE(std::fabs(h_res[7] - Real(2.0)) < tol);
  return 0;
}

int test_thread_local_scratch_pool() {
  int bad = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(+ : bad)
#endif
  {
    const int tid =
#ifdef _OPENMP
        omp_get_thread_num();
#else
        0;
#endif
    for (int iter = 0; iter < 16; ++iter) {
      enzo::ScratchScope scope;
      Real *s1 = scope.alloc<Real>(512);
      Real *s2 = scope.alloc<Real>(256);
      if (s1 == nullptr || s2 == nullptr || s1 == s2) {
        ++bad;
        continue;
      }
      for (std::size_t i = 0; i < 512; ++i) {
        s1[i] = static_cast<Real>(tid * 1000 + static_cast<int>(i));
      }
      for (std::size_t i = 0; i < 256; ++i) {
        s2[i] = static_cast<Real>(-tid * 1000 - static_cast<int>(i));
      }
      for (std::size_t i = 0; i < 512; ++i) {
        if (s1[i] != static_cast<Real>(tid * 1000 + static_cast<int>(i))) {
          ++bad;
          break;
        }
      }
    }
  }
  REQUIRE(bad == 0);
  return 0;
}

struct MiniTileItem {
  int count;
  int offset;
};

struct MiniTileCount {
  ENZO_BEGIN_DECLARE_TARGET
  inline std::int32_t operator()(const MiniTileItem &it) const noexcept { return it.count; }
  ENZO_END_DECLARE_TARGET
};

int test_phase1_shell_intrinsics_and_tiled_launch() {
  // 1. HollowShell3D bijection: asymmetric and symmetric holes, plus empty hole degenerate case
  const enzo::shell3d::HollowShell3D shells[3] = {
      enzo::shell3d::HollowShell3D::make_symmetric(7, 8, 9, 1),
      enzo::shell3d::HollowShell3D::make_with_hole(8, 7, 6, 2, 5, 1, 4, 2, 3),
      enzo::shell3d::HollowShell3D::make_with_hole(4, 5, 3, 2, 1, 0, 4, 0, 2),
  };
  for (const auto &sh : shells) {
    const int tot = sh.dim0 * sh.dim1 * sh.dim2;
    std::vector<int> seen(static_cast<std::size_t>(tot), 0);
    const std::int32_t cnt = sh.count();
    for (std::int32_t idx = 0; idx < cnt; ++idx) {
      int i = -1, j = -1, k = -1;
      sh.decode(idx, i, j, k);
      REQUIRE(i >= 0 && i < sh.dim0 && j >= 0 && j < sh.dim1 && k >= 0 && k < sh.dim2);
      if (sh.has_hole()) {
        const bool in_hole = (i >= sh.hx0 && i <= sh.hx1 && j >= sh.hy0 && j <= sh.hy1 &&
                              k >= sh.hz0 && k <= sh.hz1);
        REQUIRE(!in_hole);
      }
      const std::size_t off = enzo::geo::grid_offset_3d(i, j, k, sh.dim0, sh.dim1);
      REQUIRE(seen[off] == 0);
      seen[off] = 1;
    }
    int covered = 0;
    for (int v : seen) {
      covered += v;
    }
    REQUIRE(covered == cnt);
  }

  // 2. FastDiv32 exactness across power-of-two and prime divisors
  const int divs[6] = {1, 2, 3, 7, 16, 37};
  for (int d : divs) {
    const auto fd = enzo::device::make_fast_div32(d);
    for (int x = 0; x < 1000; ++x) {
      REQUIRE(enzo::device::fast_div_q(x, fd) == x / d);
    }
  }

  // 3. launch_tiled_items & reduce_min_tiled_items
  std::vector<MiniTileItem> items;
  int running = 0;
  for (int cnt : {0, 1, 7, 256, 257, 513}) {
    items.push_back(MiniTileItem{cnt, running});
    running += cnt;
  }
  enzo::staging::StagingPack out_pack;
  const auto sl_out = out_pack.reserve<int>(static_cast<std::size_t>(running));
  out_pack.allocate();
  out_pack.zero_in(sl_out);
  out_pack.upload();
  int *d_out = out_pack.device_ptr(sl_out);
  enzo::batch::launch_tiled_items<64>(
      items, MiniTileCount{},
      [d_out](const MiniTileItem &it, std::int32_t item_idx, std::int32_t local) noexcept {
        d_out[it.offset + local] = item_idx * 10000 + local;
      });
  std::vector<int> h_out(static_cast<std::size_t>(running), -1);
  out_pack.download_into(sl_out, h_out.data(), static_cast<std::size_t>(running));
  for (std::size_t ii = 0; ii < items.size(); ++ii) {
    for (int l = 0; l < items[ii].count; ++l) {
      REQUIRE(h_out[static_cast<std::size_t>(items[ii].offset + l)] ==
              static_cast<int>(ii) * 10000 + l);
    }
  }
  const int min_val = enzo::batch::reduce_min_tiled_items<64, int>(
      items, MiniTileCount{}, 999999,
      [](const MiniTileItem &it, std::int32_t item_idx, std::int32_t local) noexcept -> int {
        return (item_idx == 4 && local == 123) ? -42 : (it.offset + local);
      });
  REQUIRE(min_val == -42);

  // 4. EnzoBoxGeometry wrap/unwrap/intersect helpers
  REQUIRE(enzo::geo::wrap_domain_coord(1.25, 0.0, 1.0, 1.0) == 0.25);
  REQUIRE(enzo::geo::wrap_domain_coord(-0.25, 0.0, 1.0, 1.0) == 0.75);
  REQUIRE(std::fabs(enzo::geo::unwrap_near_anchor(0.9, 0.1, 1.0) - (-0.1)) < 1.0e-12);
  const int a_lo[3] = {0, 2, 4}, a_hi[3] = {5, 6, 8};
  const int b_lo[3] = {3, 4, 1}, b_hi[3] = {9, 7, 5};
  int o_lo[3]{}, o_hi[3]{};
  REQUIRE(enzo::geo::intersect_boxes_3d(a_lo, a_hi, b_lo, b_hi, o_lo, o_hi));
  REQUIRE(o_lo[0] == 3 && o_hi[0] == 5 && o_lo[1] == 4 && o_hi[1] == 6 && o_lo[2] == 4 &&
          o_hi[2] == 5);
  const int c_lo[3] = {6, 0, 0}, c_hi[3] = {8, 8, 8};
  REQUIRE(!enzo::geo::intersect_boxes_3d(a_lo, a_hi, c_lo, c_hi, o_lo, o_hi));
  return 0;
}

int test_thread_capped_fft_512() {
  // Exercise the axis_n = 512 single-launch team-shared FFT path under strict thread caps
  // (`max_team_threads = 7` and `16`, both << `half_n = 256`) as well as full `256`,
  // verifying both forward DFT mode accuracy (including near-Nyquist 255/257 & Nyquist 256)
  // and forward+inverse roundtrip reconstruction.
  constexpr int n0 = 512;
  constexpr int n1 = 2;
  constexpr int n2 = 2;
  constexpr std::size_t n_tot = static_cast<std::size_t>(n0) * n1 * n2;
  constexpr double kTwoPi = 6.28318530717958647692;
  const Real tol = (sizeof(Real) == 4) ? Real(2.0e-4) : Real(1.0e-10);

  std::vector<Real> h_init(2u * n_tot, Real(0.0));
  for (int k = 0; k < n2; ++k) {
    for (int j = 0; j < n1; ++j) {
      const double phase_shift = 0.25 * static_cast<double>(2 * k + j);
      for (int i = 0; i < n0; ++i) {
        const double th = kTwoPi * static_cast<double>(i) / static_cast<double>(n0);
        // Real signal with modes m=3, m=37, m=255 (aliases to 255 & 257=N/2+1), and Nyquist m=256.
        const double re = 1.25 * std::cos(3.0 * th + phase_shift) - 0.6 * std::sin(37.0 * th) +
                          0.85 * std::cos(255.0 * th) + 0.35 * std::cos(256.0 * th);
        const double im = 0.4 * std::sin(11.0 * th - phase_shift);
        const std::size_t idx =
            (static_cast<std::size_t>(k) * n1 + static_cast<std::size_t>(j)) * n0 +
            static_cast<std::size_t>(i);
        h_init[2u * idx] = static_cast<Real>(re);
        h_init[2u * idx + 1u] = static_cast<Real>(im);
      }
    }
  }

  std::vector<Real> h_ref_fwd;
  const int dev = enzo::target::target_device();
  for (int cap_threads : {256, 16, 7}) {
    enzo::staging::StagingPack pack;
    const auto s_a = pack.reserve<Real>(2u * n_tot);
    const auto s_b = pack.reserve<Real>(2u * n_tot);
    pack.allocate();
    pack.copy_in(s_a, h_init);
    pack.zero_in(s_b);
    pack.upload();

    Real *d_cur = pack.device_ptr(s_a);
    Real *d_tmp = pack.device_ptr(s_b);

    // Forward 1D FFT along axis 0 (length 512) with capped team thread count.
    enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(-1.0), dev, cap_threads);
    REQUIRE(d_cur == pack.device_ptr(s_a));

    std::vector<Real> h_fwd(2u * n_tot, Real(0.0));
    pack.download_into(s_a, h_fwd.data(), 2u * n_tot);

    // Spot-check line (j=0, k=0) exact DFT bins for Nyquist (256) and N/2+1 (257).
    // For 0.85*cos(2*pi*255*i/512), bins 255 and 257 each have Re = 0.5 * 0.85 * 512 = 217.6.
    // For 0.35*cos(pi*i), bin 256 has Re = 0.35 * 512 = 179.2, Im = 0.
    REQUIRE(std::fabs(h_fwd[2u * 255] - Real(0.5 * 0.85 * n0)) < Real(n0) * tol);
    REQUIRE(std::fabs(h_fwd[2u * 257] - Real(0.5 * 0.85 * n0)) < Real(n0) * tol);
    REQUIRE(std::fabs(h_fwd[2u * 256] - Real(0.35 * n0)) < Real(n0) * tol);
    REQUIRE(std::fabs(h_fwd[2u * 256 + 1u]) < Real(n0) * tol);

    if (h_ref_fwd.empty()) {
      h_ref_fwd = h_fwd;
    } else {
      for (std::size_t idx = 0; idx < 2u * n_tot; ++idx) {
        REQUIRE(std::fabs(h_fwd[idx] - h_ref_fwd[idx]) <= Real(n0) * tol);
      }
    }

    // Inverse 1D FFT along axis 0 with capped team thread count -> exact N * input.
    enzo::fft::stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(1.0), dev, cap_threads);
    std::vector<Real> h_inv(2u * n_tot, Real(0.0));
    pack.download_into(s_a, h_inv.data(), 2u * n_tot);
    const Real inv_n = Real(1.0) / static_cast<Real>(n0);
    for (std::size_t idx = 0; idx < 2u * n_tot; ++idx) {
      REQUIRE(std::fabs(h_inv[idx] * inv_n - h_init[idx]) < tol);
    }
  }
  return 0;
}

int test_cooperative_barrier_state() {
  // 1. Exercise host `#else` __atomic sense-reversing barrier branch + CooperativeBarrierState
  // overload across multiple simulated 1-thread teams (`tid = 0`, `n_teams = actual_nt`).
  enzo::device::CooperativeBarrierState host_bar{};
  int host_bad = 0;
  int host_final_epoch = 0;
  std::vector<int> ring_vals(8, -1);
#ifdef _OPENMP
#pragma omp parallel num_threads(4) reduction(+ : host_bad)
#endif
  {
#ifdef _OPENMP
    const int team_id = omp_get_thread_num();
    const int n_teams = omp_get_num_threads();
#else
    const int team_id = 0;
    const int n_teams = 1;
#endif
    int epoch = 0;
    for (int round = 0; round < 4; ++round) {
      ring_vals[static_cast<std::size_t>(team_id)] = (round + 1) * 100 + team_id;
      enzo::device::grid_barrier(host_bar, n_teams, /*tid=*/0, epoch);
      const int nbr = (team_id + 1) % n_teams;
      if (ring_vals[static_cast<std::size_t>(nbr)] != (round + 1) * 100 + nbr) {
        ++host_bad;
      }
      enzo::device::grid_barrier(host_bar, n_teams, /*tid=*/0, epoch);
    }
    if (team_id == 0) {
      host_final_epoch = epoch;
    }
  }
  REQUIRE(host_bad == 0);
  REQUIRE(host_final_epoch == 8);
  REQUIRE(host_bar.bar_epoch == ((host_bar.bar_cnt > 0) ? 8 : 0));

  // 2. Exercise target-device CooperativeBarrierState + grid_barrier overload.
  enzo::staging::StagingPack pack;
  const auto s_bar = pack.reserve<enzo::device::CooperativeBarrierState>(1);
  const auto s_slot = pack.reserve<int>(4);
  const auto s_ok = pack.reserve<int>(1);
  pack.allocate();
  pack.copy_in_scalar(s_bar, enzo::device::CooperativeBarrierState{});
  pack.zero_in(s_slot);
  pack.copy_in_scalar(s_ok, 1);
  pack.upload();

  auto *d_bar = pack.device_ptr(s_bar);
  int *d_slot = pack.device_ptr(s_slot);
  int *d_ok = pack.device_ptr(s_ok);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  const int sm_cnt =
      enzo::target::gpu_active() ? enzo::device_pool::query_device_multiprocessor_count() : 0;
  if (enzo::target::gpu_active() && enzo::target::num_devices() > 0 && sm_cnt >= 1) {
    const int dev = enzo::target::target_device();
    const int launch_teams = (sm_cnt >= 2) ? 2 : 1;
    constexpr int kTPB = 32;
    const int total_threads = launch_teams * kTPB;
#pragma omp target teams distribute parallel for num_teams(launch_teams) num_threads(kTPB) \
    thread_limit(kTPB) dist_schedule(static, kTPB) schedule(static, 1) device(dev)         \
    is_device_ptr(d_bar, d_slot, d_ok)
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int team = omp_get_team_num();
      const int tid = omp_get_thread_num();
      const int n_teams = omp_get_num_teams();
      if (raw_id != team * kTPB + tid || team >= launch_teams) {
        continue;
      }
      int epoch = 0;
      for (int r = 0; r < 16; ++r) {
        if (tid == 0) {
          enzo::device::store_coherent(&d_slot[team], (r + 1) * 1000 + team);
        }
        enzo::device::grid_barrier(d_bar[0], n_teams, tid, epoch);
        if (n_teams == 2) {
          const int other = 1 - team;
          if (enzo::device::load_coherent(&d_slot[other]) != (r + 1) * 1000 + other) {
#pragma omp atomic write
            *d_ok = 0;
          }
        }
        enzo::device::grid_barrier(d_bar[0], n_teams, tid, epoch);
      }
      if (tid == 0 && team == 0 && epoch != 32) {
#pragma omp atomic write
        *d_ok = 0;
      }
    }
  } else
#endif
  {
    enzo::exec::parallel_for_1d(1, enzo::exec::ExecPolicy{false, 1, 1},
                                [d_bar, d_slot, d_ok](int) noexcept {
                                  int epoch = 0;
                                  d_slot[0] = 77;
                                  enzo::device::grid_barrier(d_bar[0], 1, 0, epoch);
                                  enzo::device::grid_barrier(d_bar[0], 1, 0, epoch);
                                  if (epoch != 2 || d_slot[0] != 77) {
                                    *d_ok = 0;
                                  }
                                });
  }

  const int h_ok = pack.download_scalar(s_ok);
  const auto h_bar_after = pack.download_scalar(s_bar);
  REQUIRE(h_ok == 1);
  REQUIRE(h_bar_after.bar_cnt == 2 * h_bar_after.bar_epoch);
  return 0;
}

// Verifies HollowShell3D::decode_with_face, atomic_fetch_add_i32, and
// Pascal-safe warp_match_any_i32 across CPU and GPU NVPTX target builds.
int test_shell_face_atomic_and_warp_match() {
  const auto sh = enzo::shell3d::HollowShell3D::make_symmetric(6, 7, 8, 1);
  const std::int32_t n_shell = sh.count();
  std::vector<int> h_face_ok(static_cast<std::size_t>(n_shell), 0);

  enzo::staging::StagingPack spack;
  const auto s_fok = spack.reserve<int>(static_cast<std::size_t>(n_shell));
  const auto s_cnt = spack.reserve<int>(1);
  const auto s_seen = spack.reserve<int>(64);
  const auto s_match_ok = spack.reserve<int>(1);
  spack.allocate();
  spack.zero_in(s_fok);
  spack.copy_in_scalar(s_cnt, 0);
  spack.zero_in(s_seen);
  spack.copy_in_scalar(s_match_ok, 1);
  spack.upload();

  int *d_fok = spack.device_ptr(s_fok);
  int *d_cnt = spack.device_ptr(s_cnt);
  int *d_seen = spack.device_ptr(s_seen);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  int *d_match_ok = spack.device_ptr(s_match_ok);
#endif

  enzo::exec::parallel_for_1d(static_cast<int>(n_shell), enzo::exec::ExecPolicy{true, 64, 0},
                              [sh, d_fok](int idx) noexcept {
                                int i = -1, j = -1, k = -1, fbit = 0;
                                sh.decode_with_face(idx, i, j, k, fbit);
                                int expected = 0;
                                if (k < sh.hz0) {
                                  expected = 1;
                                } else if (k > sh.hz1) {
                                  expected = 2;
                                } else if (j < sh.hy0) {
                                  expected = 4;
                                } else if (j > sh.hy1) {
                                  expected = 8;
                                } else if (i < sh.hx0) {
                                  expected = 16;
                                } else if (i > sh.hx1) {
                                  expected = 32;
                                }
                                const bool in_bounds = (i >= 0 && i < sh.dim0 && j >= 0 &&
                                                        j < sh.dim1 && k >= 0 && k < sh.dim2);
                                d_fok[idx] = (in_bounds && fbit == expected) ? 1 : 0;
                              });

  spack.download_into(s_fok, h_face_ok.data(), static_cast<std::size_t>(n_shell));
  for (std::int32_t idx = 0; idx < n_shell; ++idx) {
    REQUIRE(h_face_ok[static_cast<std::size_t>(idx)] == 1);
  }
  const auto full_sh = enzo::shell3d::HollowShell3D::make_with_hole(3, 3, 3, 2, 1, 2, 1, 2, 1);
  int fi = 0, fj = 0, fk = 0, ff = 0;
  full_sh.decode_with_face(5, fi, fj, fk, ff);
  REQUIRE(ff == 0x3F);

  // Verify atomic_fetch_add_i32 yields unique dense slots [0, 64) and exact sum.
  enzo::exec::parallel_for_1d(64, enzo::exec::ExecPolicy{true, 32, 0},
                              [d_cnt, d_seen](int) noexcept {
                                const int slot = enzo::device::atomic_fetch_add_i32(d_cnt, 1);
                                if (slot >= 0 && slot < 64) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
                                  d_seen[slot] += 1;
                                }
                              });
  std::vector<int> h_seen(64, 0);
  spack.download_into(s_seen, h_seen.data(), 64);
  REQUIRE(spack.download_scalar(s_cnt) == 64);
  for (int i = 0; i < 64; ++i) {
    REQUIRE(h_seen[static_cast<std::size_t>(i)] == 1);
  }

  // Verify warp_match_any_i32 for all-same, all-unique, and multi-group keys.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && enzo::target::num_devices() > 0) {
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for num_teams(1) num_threads(32) thread_limit(32) \
    device(dev) is_device_ptr(d_match_ok)
    for (int lane = 0; lane < 32; ++lane) {
      const std::uint32_t all_same = enzo::device::warp_match_any_i32(0xFFFFFFFFu, 7);
      const std::uint32_t all_uniq = enzo::device::warp_match_any_i32(0xFFFFFFFFu, lane);
      const int grp = lane & 3;
      const std::uint32_t multi = enzo::device::warp_match_any_i32(0xFFFFFFFFu, grp);
      const std::uint32_t exp_multi = 0x11111111u << grp;
      if (all_same != 0xFFFFFFFFu || all_uniq != (1u << lane) || multi != exp_multi) {
#pragma omp atomic write
        *d_match_ok = 0;
      }
    }
  } else
#endif
  {
    const std::uint32_t m = enzo::device::warp_match_any_i32(0xFFFFFFFFu, 7);
    REQUIRE(m == 1u);
  }
  REQUIRE(spack.download_scalar(s_match_ok) == 1);
  return 0;
}

int test_tiled_warp_grid_counting_and_flag_desc() {
  // Verify FlagGridDesc supports >127 baryon fields without int8_t truncation (I6).
  enzo::amr::subgrid_detail::FlagGridDesc fd{};
  fd.dens_f = 200;
  fd.metal_f = 300;
  REQUIRE(fd.dens_f == 200);
  REQUIRE(fd.metal_f == 300);

  // Verify tile-aligned `for_each_tile_offsets_batch<256>` + active-mask warp_match_any_i32
  // counting across 23 heterogeneous grids with non-warp/non-tile sizes (C2).
  const std::vector<int> nacts = {1,   7,   19,  31,  32,  33,  63,  64,  65, 127, 128, 129,
                                  255, 256, 257, 300, 511, 512, 513, 777, 17, 41,  99};
  const int ngrids = static_cast<int>(nacts.size());
  const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
      nacts.size(), [&](std::size_t i) -> std::int64_t { return nacts[i]; }, 256);

  enzo::staging::StagingPack pack;
  const auto s_nacts = pack.reserve(nacts);
  const auto s_toffs = pack.reserve(h_toffs);
  const auto s_counts = pack.reserve<int>(static_cast<std::size_t>(ngrids));
  pack.allocate();
  pack.copy_in(s_nacts, nacts);
  pack.copy_in(s_toffs, h_toffs);
  pack.zero_in(s_counts);
  pack.upload();

  const int *d_nacts = pack.device_ptr(s_nacts);
  const std::int32_t *d_toffs = pack.device_ptr(s_toffs);
  int *d_counts = pack.device_ptr(s_counts);

  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, static_cast<std::size_t>(ngrids), h_toffs.back(),
      [d_nacts, d_counts](std::int32_t grid_idx, std::int32_t aidx) noexcept {
        const int hit_val = (aidx < d_nacts[grid_idx] && ((aidx + grid_idx) % 3 == 0)) ? 1 : 0;
#if defined(__NVPTX__)
        const std::uint32_t active = enzo::device::warp_active_mask();
        const std::uint32_t hit_mask = enzo::device::warp_ballot_nz(active, hit_val != 0);
        if (hit_mask != 0u) {
          const std::uint32_t peer_mask =
              enzo::device::warp_match_any_i32(active, static_cast<std::int32_t>(grid_idx));
          const std::uint32_t same_hits = peer_mask & hit_mask;
          const std::uint32_t leader = peer_mask & (~peer_mask + 1u);
          if ((1u << enzo::device::warp_lane_id()) == leader && same_hits != 0u) {
            enzo::device::atomic_fetch_add_i32(&d_counts[grid_idx], __builtin_popcount(same_hits));
          }
        }
#else
        if (hit_val != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
          d_counts[grid_idx] += 1;
        }
#endif
      });

  std::vector<int> h_counts(static_cast<std::size_t>(ngrids), 0);
  pack.download_into(s_counts, h_counts.data(), static_cast<std::size_t>(ngrids));
  for (int g = 0; g < ngrids; ++g) {
    int expected = 0;
    for (int a = 0; a < nacts[static_cast<std::size_t>(g)]; ++a) {
      if ((a + g) % 3 == 0) {
        ++expected;
      }
    }
    REQUIRE(h_counts[static_cast<std::size_t>(g)] == expected);
  }
  return 0;
}

}  // namespace

int main() {
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  enzo::target::initialize_device_runtime(0);

  const char *mode = enzo::target::gpu_active() ? "gpu" : "cpu";
  int rc = 0;
  if ((rc = test_staging_and_persistent_buffer()) != 0) {
    return rc;
  }
  if ((rc = test_particle_slab_layout()) != 0) {
    return rc;
  }
  if ((rc = test_exec_and_batch_primitives()) != 0) {
    return rc;
  }
  if ((rc = test_box_geometry_prolongation_and_eos()) != 0) {
    return rc;
  }
  if ((rc = test_thread_local_scratch_pool()) != 0) {
    return rc;
  }
  if ((rc = test_phase1_shell_intrinsics_and_tiled_launch()) != 0) {
    return rc;
  }
  if ((rc = test_thread_capped_fft_512()) != 0) {
    return rc;
  }
  if ((rc = test_cooperative_barrier_state()) != 0) {
    return rc;
  }
  if ((rc = test_shell_face_atomic_and_warp_match()) != 0) {
    return rc;
  }
  if ((rc = test_tiled_warp_grid_counting_and_flag_desc()) != 0) {
    return rc;
  }

  std::printf("PASS: test_gpu_batch_abstractions (mode=%s, prec=%zu-bit)\n", mode,
              sizeof(Real) * 8);
  return 0;
}
