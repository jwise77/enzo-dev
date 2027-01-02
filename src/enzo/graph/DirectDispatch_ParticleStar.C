/***********************************************************************
/
/  DIRECT DISPATCHERS: CFL REDUCTION, PARTICLES, STARS, & DSE SOURCES
/
************************************************************************/

#include "graph/DirectBlobRegistry.h"
#include "graph/SbcGraphRuntime.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <mutex>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "graph/GraphCacheUtils.h"
#include "graph/GraphLaunchHelpers.h"

namespace enzo::sbc::runtime {

#if defined(ENZO_GPU_GRAPHS)
namespace {

void *g_cfl_reduce_buf = nullptr;
std::size_t g_cfl_reduce_bytes = 0;

struct AccGatherRingHolder {
  enzo::graph::AsyncStagingRing<4> ring{};
  std::atomic<bool> alive{true};

  AccGatherRingHolder() noexcept = default;
  ~AccGatherRingHolder() noexcept {
    alive.store(false, std::memory_order_release);
    ring.release_all();
  }
};

std::atomic<bool> g_acc_ring_created{false};

AccGatherRingHolder &acc_gather_ring_holder() noexcept {
  static AccGatherRingHolder holder;
  g_acc_ring_created.store(true, std::memory_order_release);
  return holder;
}

void release_particle_star_resources() noexcept {
  if (g_cfl_reduce_buf != nullptr) {
    enzo::device_pool::free_device_slab(g_cfl_reduce_buf, g_cfl_reduce_bytes);
    g_cfl_reduce_buf = nullptr;
    g_cfl_reduce_bytes = 0;
  }
  if (g_acc_ring_created.load(std::memory_order_acquire)) {
    auto &holder = acc_gather_ring_holder();
    if (holder.alive.load(std::memory_order_acquire)) {
      holder.ring.release_all();
    }
  }
}

void register_cleanup_once() noexcept {
  static std::once_flag once;
  std::call_once(once,
                 []() { detail::register_internal_cleanup(&release_particle_star_resources); });
}

Real *ensure_cfl_reduce_buf() noexcept {
  register_cleanup_once();
  if (g_cfl_reduce_buf == nullptr) {
    g_cfl_reduce_bytes = 64u;
    g_cfl_reduce_buf = enzo::device_pool::alloc_device_slab(g_cfl_reduce_bytes);
    if (g_cfl_reduce_buf == nullptr) {
      g_cfl_reduce_bytes = 0u;
      return nullptr;
    }
  }
  return static_cast<Real *>(g_cfl_reduce_buf);
}

}  // namespace
#endif  // ENZO_GPU_GRAPHS

bool try_launch_cfl_mesh_min_direct([[maybe_unused]] const enzo::cfl::CflGridDesc *d_descs,
                                    [[maybe_unused]] const std::int32_t *d_toffs,
                                    [[maybe_unused]] std::size_t n_descs,
                                    [[maybe_unused]] std::int32_t total_tiles,
                                    [[maybe_unused]] const enzo::cfl::CflScalarParams &sp,
                                    [[maybe_unused]] Real &out_dt, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  using detail::DirectStatId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_descs == 0 || total_tiles <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kern = detail::kernel(DirectKernelId::kCflMeshMin);
  if (!kern) {
    return false;
  }
  Real *d_out = ensure_cfl_reduce_buf();
  if (d_out == nullptr) {
    return false;
  }
  const Real init_val = sp.huge_v;
  if (enzo::target::unified_memory_compiled()) {
    *d_out = init_val;
  } else if (!be->memcpy_h2d_async(d_out, &init_val, sizeof(Real))) {
    return false;
  }
  const std::int32_t nd_i32 = static_cast<std::int32_t>(n_descs);
  const std::uint32_t gx = (total_tiles > 4096) ? 4096u : static_cast<std::uint32_t>(total_tiles);
  if (!enzo::graph::launch_typed(be, kern, enzo::graph::Dim3{gx, 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, d_out,
                                 nd_i32, total_tiles, sp)) {
    return false;
  }
  if (!do_sync) {
    out_dt = init_val;
    detail::record_stat(DirectStatId::kCflMeshDirect);
    return true;
  }
  Real h_out = init_val;
  if (!enzo::target::unified_memory_compiled()) {
    if (!be->memcpy_d2h_async(&h_out, d_out, sizeof(Real))) {
      be->sync();
      return false;
    }
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    h_out = *d_out;
  }
  out_dt = h_out;
  detail::record_stat(DirectStatId::kCflMeshDirect);
  return true;
#else
  return false;
#endif
}

bool finish_cfl_mesh_min_direct([[maybe_unused]] Real &out_dt) {
#if defined(ENZO_GPU_GRAPHS)
  auto *be = backend_if_ready();
  if (be == nullptr || g_cfl_reduce_buf == nullptr) {
    return false;
  }
  auto *d_out = static_cast<Real *>(g_cfl_reduce_buf);
  Real h_out = out_dt;
  if (!enzo::target::unified_memory_compiled()) {
    if (!be->memcpy_d2h_async(&h_out, d_out, sizeof(Real))) {
      be->sync();
      return false;
    }
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    h_out = *d_out;
  }
  out_dt = h_out;
  return true;
#else
  return false;
#endif
}

bool try_launch_cfl_part_uniform_min_direct(
    [[maybe_unused]] const Real *vx, [[maybe_unused]] const Real *vy,
    [[maybe_unused]] const Real *vz, [[maybe_unused]] const int *ptype,
    [[maybe_unused]] int lvl_begin, [[maybe_unused]] int n_lvl, [[maybe_unused]] int ndim,
    [[maybe_unused]] int deleted_type, [[maybe_unused]] Real dc0, [[maybe_unused]] Real dc1,
    [[maybe_unused]] Real dc2, [[maybe_unused]] Real tiny_v, [[maybe_unused]] Real huge_v,
    [[maybe_unused]] Real &out_dt, [[maybe_unused]] Real *out_merged_mesh_dt) {
#if defined(ENZO_GPU_GRAPHS)
  using detail::DirectKernelId;
  using detail::DirectStatId;
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (vx == nullptr || ptype == nullptr || n_lvl <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  const auto kern = detail::kernel(DirectKernelId::kCflPartUniformMin);
  if (!kern) {
    return false;
  }
  Real *d_base = ensure_cfl_reduce_buf();
  if (d_base == nullptr) {
    return false;
  }
  const bool merge_mesh = (out_merged_mesh_dt != nullptr);
  Real *d_out = merge_mesh ? (d_base + 1) : d_base;
  const Real init_val = huge_v;
  if (enzo::target::unified_memory_compiled()) {
    *d_out = init_val;
  } else if (!be->memcpy_h2d_async(d_out, &init_val, sizeof(Real))) {
    return false;
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::uint32_t blocks = enzo::graph::make_grid_1d(static_cast<std::size_t>(n_lvl), 256u).x;
  const std::uint32_t gx = (blocks > 4096u) ? 4096u : ((blocks == 0u) ? 1u : blocks);
  if (!enzo::graph::launch_typed(be, kern, enzo::graph::Dim3{gx, 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, vx, vy, vz, ptype, d_out,
                                 lb_i32, nl_i32, nd_i32, del_i32, dc0, dc1, dc2, tiny_v, huge_v)) {
    return false;
  }
  Real h_pair[2] = {init_val, init_val};
  if (!enzo::target::unified_memory_compiled()) {
    const std::size_t d2h_bytes = merge_mesh ? (2u * sizeof(Real)) : sizeof(Real);
    Real *h_dst = merge_mesh ? &h_pair[0] : &h_pair[1];
    if (!be->memcpy_d2h_async(h_dst, merge_mesh ? d_base : d_out, d2h_bytes)) {
      be->sync();
      return false;
    }
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    if (merge_mesh) {
      h_pair[0] = d_base[0];
    }
    h_pair[1] = *d_out;
  }
  if (merge_mesh) {
    *out_merged_mesh_dt = h_pair[0];
  }
  out_dt = h_pair[1];
  detail::record_stat(DirectStatId::kCflPartDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_adv_uniform_direct(
    [[maybe_unused]] Coord *px, [[maybe_unused]] Coord *py, [[maybe_unused]] Coord *pz,
    [[maybe_unused]] Real *vx, [[maybe_unused]] Real *vy, [[maybe_unused]] Real *vz,
    [[maybe_unused]] const Real *ax, [[maybe_unused]] const Real *ay,
    [[maybe_unused]] const Real *az, [[maybe_unused]] const int *ptype,
    [[maybe_unused]] int lvl_begin, [[maybe_unused]] int n_lvl, [[maybe_unused]] int ndim,
    [[maybe_unused]] int deleted_type, [[maybe_unused]] bool has_acc, [[maybe_unused]] bool comov,
    [[maybe_unused]] Real hdt, [[maybe_unused]] Real pcoef, [[maybe_unused]] Coord c1,
    [[maybe_unused]] Coord c2) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (px == nullptr || vx == nullptr || ptype == nullptr || n_lvl <= 0 ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  const std::int32_t ha_i32 = has_acc ? 1 : 0;
  const std::int32_t cm_i32 = comov ? 1 : 0;
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPartAdvUniform),
                                 enzo::graph::make_grid_1d(static_cast<std::size_t>(n_lvl), 256u),
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, px, py, pz, vx, vy, vz, ax,
                                 ay, az, ptype, lb_i32, nl_i32, nd_i32, del_i32, ha_i32, cm_i32,
                                 hdt, pcoef, c1, c2)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPartAdvDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_adv_hetero_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes, [[maybe_unused]] Coord *px, [[maybe_unused]] Coord *py,
    [[maybe_unused]] Coord *pz, [[maybe_unused]] Real *vx, [[maybe_unused]] Real *vy,
    [[maybe_unused]] Real *vz, [[maybe_unused]] const Real *ax, [[maybe_unused]] const Real *ay,
    [[maybe_unused]] const Real *az, [[maybe_unused]] const int *ptype,
    [[maybe_unused]] const int *pgidx, [[maybe_unused]] const enzo::part_dev::AdvGridParamPOD *d_gp,
    [[maybe_unused]] int lvl_begin, [[maybe_unused]] int n_lvl, [[maybe_unused]] int g_first,
    [[maybe_unused]] int num_lvl_grids, [[maybe_unused]] int ndim,
    [[maybe_unused]] int deleted_type) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (px == nullptr || vx == nullptr || ptype == nullptr || pgidx == nullptr || d_gp == nullptr ||
      n_lvl <= 0 || num_lvl_grids <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(num_lvl_grids);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPartAdvHetero),
                                 enzo::graph::make_grid_1d(static_cast<std::size_t>(n_lvl), 256u),
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, px, py, pz, vx, vy, vz, ax,
                                 ay, az, ptype, pgidx, d_gp, lb_i32, nl_i32, gf_i32, ng_i32, nd_i32,
                                 del_i32)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPartAdvDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_acc_gather_direct(
    [[maybe_unused]] const enzo::part_dev::AccGatherGridDescPOD *h_gd,
    [[maybe_unused]] int num_lvl_grids, [[maybe_unused]] const Coord *px,
    [[maybe_unused]] const Coord *py, [[maybe_unused]] const Coord *pz,
    [[maybe_unused]] const Real *vx, [[maybe_unused]] const Real *vy,
    [[maybe_unused]] const Real *vz, [[maybe_unused]] Real *pax, [[maybe_unused]] Real *pay,
    [[maybe_unused]] Real *paz, [[maybe_unused]] const int *ptype,
    [[maybe_unused]] const int *pgidx, [[maybe_unused]] int lvl_begin, [[maybe_unused]] int n_lvl,
    [[maybe_unused]] int g_first, [[maybe_unused]] int deleted_type,
    [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (h_gd == nullptr || num_lvl_grids <= 0 || px == nullptr || vx == nullptr || pax == nullptr ||
      ptype == nullptr || pgidx == nullptr || n_lvl <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  register_cleanup_once();
  const std::size_t gd_bytes =
      static_cast<std::size_t>(num_lvl_grids) * sizeof(enzo::part_dev::AccGatherGridDescPOD);
  auto *slot = acc_gather_ring_holder().ring.acquire(gd_bytes);
  if (slot == nullptr || slot->h_buf == nullptr || slot->device_or_host() == nullptr) {
    return false;
  }
  std::memcpy(slot->h_buf, h_gd, gd_bytes);
  if (!detail::stage_h2d(be, slot->device_or_host(), slot->h_buf, gd_bytes)) {
    return false;
  }
  const auto *d_gd =
      reinterpret_cast<const enzo::part_dev::AccGatherGridDescPOD *>(slot->device_or_host());
  const std::int32_t lb_i32 = static_cast<std::int32_t>(lvl_begin);
  const std::int32_t nl_i32 = static_cast<std::int32_t>(n_lvl);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(num_lvl_grids);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPartAccGather),
                                 enzo::graph::make_grid_1d(static_cast<std::size_t>(n_lvl), 256u),
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, px, py, pz, vx, vy, vz, pax,
                                 pay, paz, ptype, pgidx, d_gd, lb_i32, nl_i32, gf_i32, ng_i32,
                                 del_i32)) {
    enzo::graph::AsyncStagingRing<4>::mark_busy(slot);
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    enzo::graph::AsyncStagingRing<4>::mark_busy(slot);
    return false;
  }
  enzo::graph::AsyncStagingRing<4>::mark_busy(slot);
  detail::record_stat(detail::DirectStatId::kPartAccDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_zero_gmfp_direct([[maybe_unused]] const enzo::part_dev::ZeroGmfpDescPOD *d_zd,
                                      [[maybe_unused]] const std::int32_t *d_toffs,
                                      [[maybe_unused]] std::int32_t n_descs,
                                      [[maybe_unused]] std::int32_t total_tiles,
                                      [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (d_zd == nullptr || d_toffs == nullptr || n_descs <= 0 || total_tiles <= 0 ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPartZeroGmfp),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_zd, d_toffs, n_descs,
                                 total_tiles)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPartZeroDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_dep_rank_direct(
    [[maybe_unused]] void *d_sd_dst, [[maybe_unused]] const void *h_sd_src,
    [[maybe_unused]] std::size_t h2d_bytes, [[maybe_unused]] const Coord *px,
    [[maybe_unused]] const Coord *py, [[maybe_unused]] const Coord *pz,
    [[maybe_unused]] const Real *vx, [[maybe_unused]] const Real *vy,
    [[maybe_unused]] const Real *vz, [[maybe_unused]] const Real *pm,
    [[maybe_unused]] const int *ptype, [[maybe_unused]] const int *pgidx,
    [[maybe_unused]] const enzo::part_dev::DepSourceGridDescPOD *d_sd, [[maybe_unused]] int p_begin,
    [[maybe_unused]] int n_dep_particles, [[maybe_unused]] int g_first,
    [[maybe_unused]] int num_src_grids, [[maybe_unused]] int deleted_type,
    [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (px == nullptr || pm == nullptr || ptype == nullptr || pgidx == nullptr || d_sd == nullptr ||
      n_dep_particles <= 0 || num_src_grids <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_sd_dst, h_sd_src, h2d_bytes)) {
    return false;
  }
  const std::int32_t pb_i32 = static_cast<std::int32_t>(p_begin);
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_dep_particles);
  const std::int32_t gf_i32 = static_cast<std::int32_t>(g_first);
  const std::int32_t ns_i32 = static_cast<std::int32_t>(num_src_grids);
  const std::int32_t del_i32 = static_cast<std::int32_t>(deleted_type);
  if (!enzo::graph::launch_typed(
          be, detail::kernel(detail::DirectKernelId::kPartDepRank),
          enzo::graph::make_grid_1d(static_cast<std::size_t>(n_dep_particles), 256u),
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, px, py, pz, vx, vy, vz, pm, ptype, pgidx, d_sd,
          pb_i32, np_i32, gf_i32, ns_i32, del_i32)) {
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPartDepDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_star_filter_batch_direct(
    [[maybe_unused]] void *d_pack, [[maybe_unused]] const void *h_pack,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::part_dev::StarFilterTilePOD *d_tiles,
    [[maybe_unused]] std::size_t ntiles,
    [[maybe_unused]] const enzo::part_dev::StarCandidateBatchGridPOD *d_grids,
    [[maybe_unused]] const enzo::part_dev::SubgridBoxPOD *d_subs,
    [[maybe_unused]] std::uint8_t *d_flags, [[maybe_unused]] std::uint8_t *h_flags_out,
    [[maybe_unused]] std::size_t n_flags, [[maybe_unused]] bool zero_flags_async,
    [[maybe_unused]] Real rho_thresh_override, [[maybe_unused]] int check_div_override) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (d_tiles == nullptr || ntiles == 0 || d_grids == nullptr || d_subs == nullptr ||
      d_flags == nullptr || h_flags_out == nullptr || n_flags == 0 ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_pack, h_pack, h2d_bytes)) {
    return false;
  }
  if (zero_flags_async && !be->memset_d8_async(d_flags, 0u, n_flags)) {
    be->sync();
    return false;
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(ntiles);
  const std::int32_t chk_i32 = static_cast<std::int32_t>(check_div_override);
  if (!enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kStarFilterBatch),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(ntiles), 1u, 1u},
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_tiles, nt_i32, d_grids,
                                 d_subs, d_flags, rho_thresh_override, chk_i32)) {
    return false;
  }
  if (!detail::stage_d2h(be, h_flags_out, d_flags, n_flags)) {
    be->sync();
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kStarFltDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_star_gather_states_direct(
    [[maybe_unused]] void *d_slots_dst, [[maybe_unused]] const void *h_slots_src,
    [[maybe_unused]] std::size_t idx_bytes, [[maybe_unused]] int num_slots,
    [[maybe_unused]] int nattr, [[maybe_unused]] const Coord *px, [[maybe_unused]] const Coord *py,
    [[maybe_unused]] const Coord *pz, [[maybe_unused]] const Real *vx,
    [[maybe_unused]] const Real *vy, [[maybe_unused]] const Real *vz,
    [[maybe_unused]] const Real *d_mass, [[maybe_unused]] const Real *a0,
    [[maybe_unused]] const Real *a1, [[maybe_unused]] const Real *a2,
    [[maybe_unused]] enzo::part_dev::SpecialStarStatePOD *d_out,
    [[maybe_unused]] enzo::part_dev::SpecialStarStatePOD *h_out_stage,
    [[maybe_unused]] std::size_t out_bytes, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (d_slots_dst == nullptr || h_slots_src == nullptr || d_out == nullptr ||
      h_out_stage == nullptr || num_slots <= 0 || !detail::acquire_runtime(be)) {
    return false;
  }
  if (!detail::stage_h2d(be, d_slots_dst, h_slots_src, idx_bytes)) {
    return false;
  }
  const auto *d_slots = static_cast<const int *>(d_slots_dst);
  const std::int32_t ns_i32 = static_cast<std::int32_t>(num_slots);
  const std::int32_t na_i32 = static_cast<std::int32_t>(nattr);
  if (!enzo::graph::launch_typed(
          be, detail::kernel(detail::DirectKernelId::kStarGatherStates),
          enzo::graph::make_grid_1d(static_cast<std::size_t>(num_slots), 128u),
          enzo::graph::Dim3{128u, 1u, 1u}, 0u, d_slots, ns_i32, na_i32, px, py, pz, vx, vy, vz,
          d_mass, a0, a1, a2, d_out)) {
    return false;
  }
  if (!detail::stage_d2h(be, h_out_stage, d_out, out_bytes)) {
    be->sync();
    return false;
  }
  if (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/true)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kStarGthDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_dse_source_subbricks_direct(
    [[maybe_unused]] const enzo::particles::SourceSubBrickTilePOD *d_tiles,
    [[maybe_unused]] int num_tiles,
    [[maybe_unused]] const enzo::particles::SourceGridDescriptorPOD *d_grids,
    [[maybe_unused]] const std::int32_t *d_csr_indices,
    [[maybe_unused]] const enzo::particles::SphereSourceProxyPOD *d_proxies,
    [[maybe_unused]] const double *d_proxy_yields, [[maybe_unused]] std::int64_t total_cells,
    [[maybe_unused]] int ndim, [[maybe_unused]] Coord dw0, [[maybe_unused]] Coord dw1,
    [[maybe_unused]] Coord dw2, [[maybe_unused]] std::uint8_t p0, [[maybe_unused]] std::uint8_t p1,
    [[maybe_unused]] std::uint8_t p2, [[maybe_unused]] int overlap_mode) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (total_cells <= 0 || num_tiles <= 0 || d_tiles == nullptr || d_grids == nullptr ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(num_tiles);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t ov_i32 = static_cast<std::int32_t>(overlap_mode);
  if (!enzo::graph::launch_typed(
          be, detail::kernel(detail::DirectKernelId::kDseSourceSubbricks),
          enzo::graph::make_grid_1d(static_cast<std::size_t>(total_cells), 256u),
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_tiles, nt_i32, d_grids, d_csr_indices, d_proxies,
          d_proxy_yields, total_cells, nd_i32, dw0, dw1, dw2, p0, p1, p2, ov_i32)) {
    return false;
  }
  if (!enzo::graph::finish_direct_launch(be, false)) {
    return false;
  }
  detail::record_stat(detail::DirectStatId::kDseSrcDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_dse_radial_shell_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::particles::GpuRadialTaskPOD *d_tasks,
    [[maybe_unused]] const enzo::particles::RadialCoverBoxPOD *d_covers,
    [[maybe_unused]] const std::int32_t *d_toffs,
    [[maybe_unused]] enzo::particles::RadialShellHistogram *d_hists,
    [[maybe_unused]] void *h_hists_out, [[maybe_unused]] std::size_t hist_bytes,
    [[maybe_unused]] std::size_t n_tasks, [[maybe_unused]] std::int32_t total_tiles,
    [[maybe_unused]] int ndim, [[maybe_unused]] Coord dw0, [[maybe_unused]] Coord dw1,
    [[maybe_unused]] Coord dw2, [[maybe_unused]] int p0, [[maybe_unused]] int p1,
    [[maybe_unused]] int p2) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_tasks == 0u || total_tiles <= 0 || d_tasks == nullptr || d_toffs == nullptr ||
      d_hists == nullptr || h_hists_out == nullptr || hist_bytes == 0u ||
      !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t nt_i32 = static_cast<std::int32_t>(n_tasks);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t p0_i32 = static_cast<std::int32_t>(p0);
  const std::int32_t p1_i32 = static_cast<std::int32_t>(p1);
  const std::int32_t p2_i32 = static_cast<std::int32_t>(p2);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !be->memset_d8_async(d_hists, 0u, hist_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kDseRadialShell),
                                 enzo::graph::Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                                 enzo::graph::Dim3{128u, 1u, 1u}, 0u, d_tasks, d_covers, d_toffs,
                                 d_hists, nt_i32, total_tiles, nd_i32, dw0, dw1, dw2, p0_i32,
                                 p1_i32, p2_i32) ||
      !detail::stage_d2h(be, h_hists_out, d_hists, hist_bytes) ||
      !enzo::graph::finish_direct_launch(be, /*force_sync=*/true)) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kDseSrcDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_sparse_scatter_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::part_dev::SparseScatterEntryPOD *d_entries,
    [[maybe_unused]] int n_entries, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_entries <= 0 || d_entries == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t ne_i32 = static_cast<std::int32_t>(n_entries);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(be, detail::kernel(detail::DirectKernelId::kPartSparseScatter),
                                 enzo::graph::make_grid_1d(static_cast<std::size_t>(ne_i32), 256u),
                                 enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_entries, ne_i32) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/true))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPartDepDirect);
  return true;
#else
  return false;
#endif
}

bool try_launch_part_apply_mirror_patches_direct(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::part_dev::PendingMirrorPatchPOD *d_patches,
    [[maybe_unused]] int n_patches, [[maybe_unused]] int ndim, [[maybe_unused]] int nattr,
    [[maybe_unused]] Coord *d_px, [[maybe_unused]] Coord *d_py, [[maybe_unused]] Coord *d_pz,
    [[maybe_unused]] Real *d_vx, [[maybe_unused]] Real *d_vy, [[maybe_unused]] Real *d_vz,
    [[maybe_unused]] Real *d_mass, [[maybe_unused]] int *d_type, [[maybe_unused]] Real *d_a0,
    [[maybe_unused]] Real *d_a1, [[maybe_unused]] Real *d_a2, [[maybe_unused]] bool do_sync) {
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::GpuGraphBackend *be = nullptr;
  if (n_patches <= 0 || d_patches == nullptr || !detail::acquire_runtime(be)) {
    return false;
  }
  const std::int32_t np_i32 = static_cast<std::int32_t>(n_patches);
  const std::int32_t nd_i32 = static_cast<std::int32_t>(ndim);
  const std::int32_t na_i32 = static_cast<std::int32_t>(nattr);
  if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
      !enzo::graph::launch_typed(
          be, detail::kernel(detail::DirectKernelId::kPartApplyMirrorPatches),
          enzo::graph::make_grid_1d(static_cast<std::size_t>(np_i32), 256u),
          enzo::graph::Dim3{256u, 1u, 1u}, 0u, d_patches, np_i32, nd_i32, na_i32, d_px, d_py, d_pz,
          d_vx, d_vy, d_vz, d_mass, d_type, d_a0, d_a1, d_a2) ||
      (do_sync && !enzo::graph::finish_direct_launch(be, /*force_sync=*/true))) {
    (void)be->sync();
    return false;
  }
  detail::record_stat(detail::DirectStatId::kPartMirrorDirect);
  return true;
#else
  return false;
#endif
}

}  // namespace enzo::sbc::runtime
