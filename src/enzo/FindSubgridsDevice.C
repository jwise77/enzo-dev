/***********************************************************************
/
/  GPU LEVEL-PIPELINE SUBGRID FINDING (FindSubgridsLevelDevice)
/
/  PURPOSE:
/    Fused device-resident active-cell flagging (Methods 0/2/4/6/8),
/    cross-sibling flagging halo exchange, separable O(N) 3D buffer
/    dilation, RefineRegion clipping, StaticRefineRegion ORing,
/    proper-nesting forbidden-box clearing, and Berger-Rigoutsos
/    wave-BFS / 1-warp subtree subgrid construction.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "FindSubgridsDeviceInternal.h"
#include "ProperNesting.h"
#include "TopGridData.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "phys_constants.h"

int FindField(int f, int farray[], int n);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace {

using enzo::amr::subgrid_detail::FlagGridDesc;
using enzo::amr::subgrid_detail::GpuFlagForbBoxDesc;
using enzo::amr::subgrid_detail::GpuFlagHaloCopyDesc;
using enzo::amr::subgrid_detail::kMaxGpuStaticBoxes;
using enzo::amr::subgrid_detail::StaticBoxDesc;

ENZO_BEGIN_DECLARE_TARGET

// 1D sliding-window dilation along a strided line of length in_len with radius b,
// writing out_len = in_len - 2*b binary flags (window [i, i + 2*b] per output cell).
inline void dilate_strided_1d(const std::uint8_t *in, std::ptrdiff_t in_stride, int in_len,
                              std::uint8_t *out, std::ptrdiff_t out_stride, int b) noexcept {
  const int out_len = in_len - 2 * b;
  const int hi_init = (2 * b < in_len - 1) ? (2 * b) : (in_len - 1);
  int win_sum = 0;
  for (int j = 0; j <= hi_init; ++j) {
    win_sum += (in[static_cast<std::ptrdiff_t>(j) * in_stride] != 0) ? 1 : 0;
  }
  for (int i = 0; i < out_len; ++i) {
    out[static_cast<std::ptrdiff_t>(i) * out_stride] =
        (win_sum != 0) ? std::uint8_t(1) : std::uint8_t(0);
    win_sum -= (in[static_cast<std::ptrdiff_t>(i) * in_stride] != 0) ? 1 : 0;
    const int add = i + 2 * b + 1;
    if (add < in_len) {
      win_sum += (in[static_cast<std::ptrdiff_t>(add) * in_stride] != 0) ? 1 : 0;
    }
  }
}

ENZO_END_DECLARE_TARGET

// Builds device halo-copy descriptors from host FlagHaloCopyDesc list.
std::vector<GpuFlagHaloCopyDesc> build_gpu_halo_descs(
    const std::vector<enzo::amr::FlagHaloCopyDesc> &src_descs,
    const std::vector<FlagGridDesc> &h_grids, int b, bool is_send, bool is_local) {
  std::vector<GpuFlagHaloCopyDesc> out;
  out.reserve(src_descs.size());
  for (const auto &d : src_descs) {
    GpuFlagHaloCopyDesc gd{};
    if (is_local || is_send) {
      const FlagGridDesc &sg = h_grids[static_cast<std::size_t>(d.src_local_ord)];
      gd.src_off = sg.act_off;
      gd.src_nx = sg.nx;
      gd.src_ny = sg.ny;
    }
    if (is_local || !is_send) {
      const FlagGridDesc &dg = h_grids[static_cast<std::size_t>(d.dst_local_ord)];
      gd.dst_off = dg.pad_off;
      gd.dst_px = dg.nx + 2 * b;
      gd.dst_py = dg.ny + 2 * b;
    }
    for (int ax = 0; ax < 3; ++ax) {
      gd.src_lo[ax] = d.src_lo[ax];
      gd.dst_lo[ax] = d.dst_pad_lo[ax];
      gd.ext[ax] = d.ext[ax];
    }
    gd.buf_off = d.buf_offset;
    gd.count = d.count;
    out.push_back(gd);
  }
  return out;
}

// Runs separable X -> Y -> Z sliding-window dilation passes on GPU (O(N) for arbitrary b)
// from pre-populated padded buffer `d_pad` into `d_dilated`.
void run_gpu_separable_dilation_3d(const FlagGridDesc *d_gp, const std::int32_t *d_tx_off,
                                   const std::int32_t *d_ty_off, const std::int32_t *d_tz_off,
                                   int nloc, int b, std::int32_t n_tx_tiles,
                                   std::int32_t n_ty_tiles, std::int32_t n_tz_tiles,
                                   const std::uint8_t *d_pad, std::uint8_t *d_tx,
                                   std::uint8_t *d_ty, std::uint8_t *d_dilated) {
  enzo::batch::for_each_tile_offsets_batch<64>(
      d_tx_off, static_cast<std::size_t>(nloc), n_tx_tiles,
      [=](std::int32_t grid_idx, std::int32_t line_i32) noexcept {
        const FlagGridDesc &gd = d_gp[grid_idx];
        const int px = gd.nx + 2 * b;
        const int py = gd.ny + 2 * b;
        const int pz = gd.nz + 2 * b;
        const int nlines = py * pz;
        if (line_i32 >= nlines) {
          return;
        }
        const int k = static_cast<int>(line_i32) / py;
        const int j = static_cast<int>(line_i32) - k * py;
        const std::uint8_t *in_ptr =
            d_pad + gd.pad_off + static_cast<std::size_t>((k * py + j) * px);
        std::uint8_t *out_ptr = d_tx + gd.tx_off + static_cast<std::size_t>((k * py + j) * gd.nx);
        dilate_strided_1d(in_ptr, 1, px, out_ptr, 1, b);
      });

  enzo::batch::for_each_tile_offsets_batch<64>(
      d_ty_off, static_cast<std::size_t>(nloc), n_ty_tiles,
      [=](std::int32_t grid_idx, std::int32_t line_i32) noexcept {
        const FlagGridDesc &gd = d_gp[grid_idx];
        const int py = gd.ny + 2 * b;
        const int pz = gd.nz + 2 * b;
        const int nlines = gd.nx * pz;
        if (line_i32 >= nlines) {
          return;
        }
        const int k = static_cast<int>(line_i32) / gd.nx;
        const int i = static_cast<int>(line_i32) - k * gd.nx;
        const std::uint8_t *in_ptr =
            d_tx + gd.tx_off + static_cast<std::size_t>(k * py * gd.nx + i);
        std::uint8_t *out_ptr = d_ty + gd.ty_off + static_cast<std::size_t>(k * gd.ny * gd.nx + i);
        dilate_strided_1d(in_ptr, gd.nx, py, out_ptr, gd.nx, b);
      });

  enzo::batch::for_each_tile_offsets_batch<64>(
      d_tz_off, static_cast<std::size_t>(nloc), n_tz_tiles,
      [=](std::int32_t grid_idx, std::int32_t line_i32) noexcept {
        const FlagGridDesc &gd = d_gp[grid_idx];
        const int pz = gd.nz + 2 * b;
        if (line_i32 >= gd.aplane) {
          return;
        }
        const std::uint8_t *in_ptr = d_ty + gd.ty_off + static_cast<std::size_t>(line_i32);
        std::uint8_t *out_ptr = d_dilated + gd.act_off + static_cast<std::size_t>(line_i32);
        dilate_strided_1d(in_ptr, gd.aplane, pz, out_ptr, gd.aplane, b);
      });
}

// Runs cross-sibling halo scatter (local D2D + remote pack/MPI/unpack) and
// separable 3-axis O(N) sliding-window dilation on GPU.
void run_gpu_halo_exchange_and_dilation(const std::vector<FlagGridDesc> &h_grids,
                                        const enzo::amr::LevelFlaggingAndNestingPlan &plan,
                                        int nloc, int b, std::uint8_t *d_act_raw,
                                        std::uint8_t *d_dilated, std::size_t total_act_bytes,
                                        int level) {
  // Zero d_dilated up front so grids skipping dilation (including early exit when
  // h_tz.back() == 0 on static-region-only levels) never expose dirty pool bytes to Kernel 2.
  if (total_act_bytes > 0) {
    if (enzo::target::unified_memory_compiled()) {
      std::memset(d_dilated, 0, total_act_bytes);
    } else {
      enzo::device_pool::zero_device_slab(d_dilated, total_act_bytes);
    }
  }
  // Compute padded and separable-sweep workspace offsets per local grid.
  std::size_t total_pad = 0;
  std::size_t total_tx = 0;
  std::size_t total_ty = 0;
  std::vector<std::int32_t> h_tcopy;
  std::vector<std::int32_t> h_tx;
  std::vector<std::int32_t> h_ty;
  std::vector<std::int32_t> h_tz;
  h_tcopy.reserve(static_cast<std::size_t>(nloc) + 1u);
  h_tx.reserve(static_cast<std::size_t>(nloc) + 1u);
  h_ty.reserve(static_cast<std::size_t>(nloc) + 1u);
  h_tz.reserve(static_cast<std::size_t>(nloc) + 1u);
  h_tcopy.push_back(0);
  h_tx.push_back(0);
  h_ty.push_back(0);
  h_tz.push_back(0);

  // Append per-grid padded dimensions and 1D-sweep tile offsets.
  std::vector<FlagGridDesc> h_gpad = h_grids;
  for (int gi = 0; gi < nloc; ++gi) {
    FlagGridDesc &gd = h_gpad[static_cast<std::size_t>(gi)];
    const int px = gd.nx + 2 * b;
    const int py = gd.ny + 2 * b;
    const int pz = gd.nz + 2 * b;
    gd.pad_off = total_pad;
    gd.tx_off = total_tx;
    gd.ty_off = total_ty;
    total_pad +=
        static_cast<std::size_t>(px) * static_cast<std::size_t>(py) * static_cast<std::size_t>(pz);
    total_tx += static_cast<std::size_t>(gd.nx) * static_cast<std::size_t>(py) *
                static_cast<std::size_t>(pz);
    total_ty += static_cast<std::size_t>(gd.nx) * static_cast<std::size_t>(gd.ny) *
                static_cast<std::size_t>(pz);
    const bool active_dil = (!gd.skip_k1 || gd.has_inbound_halo != 0);
    enzo::batch::append_tile_offset(h_tcopy, active_dil ? gd.nact : 0, 256);
    enzo::batch::append_tile_offset(h_tx, active_dil ? static_cast<std::int64_t>(py) * pz : 0, 64);
    enzo::batch::append_tile_offset(h_ty, active_dil ? static_cast<std::int64_t>(gd.nx) * pz : 0,
                                    64);
    enzo::batch::append_tile_offset(h_tz, active_dil ? static_cast<std::int64_t>(gd.nx) * gd.ny : 0,
                                    64);
  }
  if (total_pad == 0 || h_tz.back() <= 0) {
    if (plan.has_any_remote_halos()) {
      std::vector<std::uint8_t> h_send(plan.total_send_bytes, 0);
      std::vector<std::uint8_t> h_recv(plan.total_recv_bytes, 0);
      enzo::amr::ExchangeLevelFlaggingHalos(plan, h_send.data(), h_recv.data());
    }
    return;
  }

  const std::size_t pad_al = enzo::staging::align128(std::max<std::size_t>(total_pad, 16));
  const std::size_t tx_al = enzo::staging::align128(std::max<std::size_t>(total_tx, 16));
  const std::size_t ty_al = enzo::staging::align128(std::max<std::size_t>(total_ty, 16));
  enzo::staging::ScopedDeviceSlab pad_slab(pad_al + tx_al + ty_al, /*zero_fill=*/false);
  auto *d_pad = pad_slab.as<std::uint8_t>();
  auto *d_tx = d_pad + pad_al;
  auto *d_ty = d_tx + tx_al;
  if (enzo::target::unified_memory_compiled()) {
    std::memset(d_pad, 0, total_pad);
  } else {
    enzo::device_pool::zero_device_slab(d_pad, total_pad);
  }

  // Stage updated descriptors and tile offsets for copy + 3-axis sweeps.
  enzo::staging::StagingPack dpack;
  const auto s_gp = dpack.reserve(h_gpad);
  const auto s_tc = dpack.reserve(h_tcopy);
  const auto s_tx = dpack.reserve(h_tx);
  const auto s_ty = dpack.reserve(h_ty);
  const auto s_tz = dpack.reserve(h_tz);
  dpack.allocate();
  dpack.copy_in(s_gp, h_gpad);
  dpack.copy_in(s_tc, h_tcopy);
  dpack.copy_in(s_tx, h_tx);
  dpack.copy_in(s_ty, h_ty);
  dpack.copy_in(s_tz, h_tz);
  dpack.upload(level, enzo::target::FieldGroupIndex::kCount);
  const auto *d_gp = dpack.device_ptr(s_gp);
  const auto *d_tc = dpack.device_ptr(s_tc);
  const auto *d_tx_off = dpack.device_ptr(s_tx);
  const auto *d_ty_off = dpack.device_ptr(s_ty);
  const auto *d_tz_off = dpack.device_ptr(s_tz);

  // Copy each grid's raw active mask into the interior of its padded buffer.
  enzo::batch::for_each_tile_offsets_batch<256>(
      d_tc, static_cast<std::size_t>(nloc), h_tcopy.back(),
      [=](std::int32_t grid_idx, std::int32_t aidx_i32) noexcept {
        const FlagGridDesc &gd = d_gp[grid_idx];
        const int aidx = static_cast<int>(aidx_i32);
        if (aidx >= gd.nact) {
          return;
        }
        const int kk = aidx / gd.aplane;
        const int rem = aidx - kk * gd.aplane;
        const int jj = rem / gd.nx;
        const int ii = rem - jj * gd.nx;
        const int px = gd.nx + 2 * b;
        const int py = gd.ny + 2 * b;
        const std::size_t dst_i =
            gd.pad_off + static_cast<std::size_t>(((kk + b) * py + (jj + b)) * px + (ii + b));
        d_pad[dst_i] = d_act_raw[gd.act_off + static_cast<std::size_t>(aidx)];
      });

  // Scatter same-rank sibling halo border strips directly on device.
  if (!plan.local_copies.empty()) {
    const auto h_loc = build_gpu_halo_descs(plan.local_copies, h_gpad, b, false, true);
    std::vector<std::int32_t> h_ltoffs;
    h_ltoffs.reserve(h_loc.size() + 1u);
    h_ltoffs.push_back(0);
    for (const auto &c : h_loc) {
      enzo::batch::append_tile_offset(h_ltoffs, static_cast<std::int64_t>(c.count), 64);
    }
    enzo::staging::StagingPack lpack;
    const auto s_ld = lpack.reserve(h_loc);
    const auto s_lo = lpack.reserve(h_ltoffs);
    lpack.allocate();
    lpack.copy_in(s_ld, h_loc);
    lpack.copy_in(s_lo, h_ltoffs);
    lpack.upload(level, enzo::target::FieldGroupIndex::kCount);
    const auto *d_ld = lpack.device_ptr(s_ld);
    const auto *d_lo = lpack.device_ptr(s_lo);
    enzo::batch::for_each_tile_offsets_batch<64>(
        d_lo, h_loc.size(), h_ltoffs.back(), [=](std::int32_t ci, std::int32_t lin_i32) noexcept {
          const GpuFlagHaloCopyDesc &c = d_ld[ci];
          const std::size_t lin = static_cast<std::size_t>(lin_i32);
          if (lin >= c.count) {
            return;
          }
          const int e01 = c.ext[0] * c.ext[1];
          const int kk = static_cast<int>(lin) / e01;
          const int rem = static_cast<int>(lin) - kk * e01;
          const int jj = rem / c.ext[0];
          const int ii = rem - jj * c.ext[0];
          const std::size_t si =
              c.src_off + static_cast<std::size_t>(
                              ((c.src_lo[2] + kk) * c.src_ny + (c.src_lo[1] + jj)) * c.src_nx +
                              (c.src_lo[0] + ii));
          const std::size_t di =
              c.dst_off + static_cast<std::size_t>(
                              ((c.dst_lo[2] + kk) * c.dst_py + (c.dst_lo[1] + jj)) * c.dst_px +
                              (c.dst_lo[0] + ii));
          d_pad[di] = d_act_raw[si];
        });
  }

  // Exchange remote MPI flagging halo border strips (thin D2H pack -> MPI -> H2D scatter).
  if (plan.has_any_remote_halos()) {
    std::vector<std::uint8_t> h_send(plan.total_send_bytes, 0);
    std::vector<std::uint8_t> h_recv(plan.total_recv_bytes, 0);
    if (!plan.remote_sends.empty()) {
      const auto h_sd = build_gpu_halo_descs(plan.remote_sends, h_gpad, b, true, false);
      std::vector<std::int32_t> h_stoffs;
      h_stoffs.reserve(h_sd.size() + 1u);
      h_stoffs.push_back(0);
      for (const auto &c : h_sd) {
        enzo::batch::append_tile_offset(h_stoffs, static_cast<std::int64_t>(c.count), 64);
      }
      enzo::staging::ScopedDeviceSlab send_slab(
          enzo::staging::align128(std::max<std::size_t>(plan.total_send_bytes, 16)), false);
      auto *d_send = send_slab.as<std::uint8_t>();
      enzo::staging::StagingPack spack;
      const auto s_sd = spack.reserve(h_sd);
      const auto s_so = spack.reserve(h_stoffs);
      spack.allocate();
      spack.copy_in(s_sd, h_sd);
      spack.copy_in(s_so, h_stoffs);
      spack.upload(level, enzo::target::FieldGroupIndex::kCount);
      const auto *d_sd = spack.device_ptr(s_sd);
      const auto *d_so = spack.device_ptr(s_so);
      // Pack outbound border strips on device and copy to host MPI send buffer.
      enzo::batch::for_each_tile_offsets_batch<64>(
          d_so, h_sd.size(), h_stoffs.back(), [=](std::int32_t ci, std::int32_t lin_i32) noexcept {
            const GpuFlagHaloCopyDesc &c = d_sd[ci];
            const std::size_t lin = static_cast<std::size_t>(lin_i32);
            if (lin >= c.count) {
              return;
            }
            const int e01 = c.ext[0] * c.ext[1];
            const int kk = static_cast<int>(lin) / e01;
            const int rem = static_cast<int>(lin) - kk * e01;
            const int jj = rem / c.ext[0];
            const int ii = rem - jj * c.ext[0];
            const std::size_t si =
                c.src_off + static_cast<std::size_t>(
                                ((c.src_lo[2] + kk) * c.src_ny + (c.src_lo[1] + jj)) * c.src_nx +
                                (c.src_lo[0] + ii));
            d_send[c.buf_off + lin] = d_act_raw[si];
          });
      if (enzo::target::unified_memory_compiled()) {
        std::memcpy(h_send.data(), d_send, plan.total_send_bytes);
      } else {
        enzo::device_pool::memcpy_d2h(h_send.data(), d_send, plan.total_send_bytes, level,
                                      enzo::target::FieldGroupIndex::kCount);
      }
    }

    // Perform rank-symmetric MPI P2P halo exchange on host buffers.
    enzo::amr::ExchangeLevelFlaggingHalos(plan, h_send.data(), h_recv.data());

    if (!plan.remote_recvs.empty()) {
      // Upload received halo strips and scatter into padded device buffers.
      const auto h_rd = build_gpu_halo_descs(plan.remote_recvs, h_gpad, b, false, false);
      std::vector<std::int32_t> h_rtoffs;
      h_rtoffs.reserve(h_rd.size() + 1u);
      h_rtoffs.push_back(0);
      for (const auto &c : h_rd) {
        enzo::batch::append_tile_offset(h_rtoffs, static_cast<std::int64_t>(c.count), 64);
      }
      enzo::staging::ScopedDeviceSlab recv_slab(
          enzo::staging::align128(std::max<std::size_t>(plan.total_recv_bytes, 16)), false);
      auto *d_recv = recv_slab.as<std::uint8_t>();
      if (enzo::target::unified_memory_compiled()) {
        std::memcpy(d_recv, h_recv.data(), plan.total_recv_bytes);
      } else {
        enzo::device_pool::memcpy_h2d(d_recv, h_recv.data(), plan.total_recv_bytes, level,
                                      enzo::target::FieldGroupIndex::kCount);
      }
      enzo::staging::StagingPack rpack;
      const auto s_rd = rpack.reserve(h_rd);
      const auto s_ro = rpack.reserve(h_rtoffs);
      rpack.allocate();
      rpack.copy_in(s_rd, h_rd);
      rpack.copy_in(s_ro, h_rtoffs);
      rpack.upload(level, enzo::target::FieldGroupIndex::kCount);
      const auto *d_rd = rpack.device_ptr(s_rd);
      const auto *d_ro = rpack.device_ptr(s_ro);
      // Scatter received remote strips into destination halo regions of d_pad.
      enzo::batch::for_each_tile_offsets_batch<64>(
          d_ro, h_rd.size(), h_rtoffs.back(), [=](std::int32_t ci, std::int32_t lin_i32) noexcept {
            const GpuFlagHaloCopyDesc &c = d_rd[ci];
            const std::size_t lin = static_cast<std::size_t>(lin_i32);
            if (lin >= c.count) {
              return;
            }
            const int e01 = c.ext[0] * c.ext[1];
            const int kk = static_cast<int>(lin) / e01;
            const int rem = static_cast<int>(lin) - kk * e01;
            const int jj = rem / c.ext[0];
            const int ii = rem - jj * c.ext[0];
            const std::size_t di =
                c.dst_off + static_cast<std::size_t>(
                                ((c.dst_lo[2] + kk) * c.dst_py + (c.dst_lo[1] + jj)) * c.dst_px +
                                (c.dst_lo[0] + ii));
            d_pad[di] = d_recv[c.buf_off + lin];
          });
    }
  }

  // Separable X -> Y -> Z sliding-window dilation passes on GPU (O(N) for arbitrary b).
  run_gpu_separable_dilation_3d(d_gp, d_tx_off, d_ty_off, d_tz_off, nloc, b, h_tx.back(),
                                h_ty.back(), h_tz.back(), d_pad, d_tx, d_ty, d_dilated);
}

}  // namespace

// Populate ProtoSubgrid metadata (rank, edges, active bounds) from grid g and widen the
// 1-byte active-zone mask into a newly allocated int GridFlaggingField owned by ps.
// Host-only; mask must contain prod(EndIndex[d] - StartIndex[d] + 1) entries.
void enzo::level::LevelPipeline::InitProtoSubgridFromMask(ProtoSubgrid *ps, const grid *g,
                                                          const std::uint8_t *mask) {
  ps->GridRank = g->GridRank;
  int size = 1;
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    ps->GridLeftEdge[dim] = g->GridLeftEdge[dim];
    ps->GridRightEdge[dim] = g->GridRightEdge[dim];
    ps->StartIndex[dim] = g->GridStartIndex[dim];
    ps->EndIndex[dim] = g->GridEndIndex[dim];
    ps->GridDimension[dim] = ps->EndIndex[dim] - ps->StartIndex[dim] + 1;
    size *= ps->GridDimension[dim];
  }
  ps->GridFlaggingField = new int[size];
  for (int i = 0; i < size; ++i) {
    ps->GridFlaggingField[i] = static_cast<int>(mask[i]);
  }
}

// Level-batched GPU replacement for CPU FindSubgridsLevel: evaluates Methods
// 0/2/4/6/8 strictly on active cells, exchanges cross-sibling flagging halos,
// performs separable O(N) 3-axis buffer dilation, applies RefineRegion,
// StaticRefineRegion, and proper-nesting forbidden-box masks, and invokes
// device-resident Berger-Rigoutsos splitting with post-BR notch clipping.
// Rank-symmetric under MPI via MPI_Allreduce(MPI_LAND) prior to mutating state.
bool enzo::level::LevelPipeline::FindSubgridsLevelDevice(
    HierarchyEntry *Grids[], int count, int level, [[maybe_unused]] const TopGridData *MetaData,
    const enzo::amr::LevelFlaggingAndNestingPlan &plan, std::int64_t &TotalFlaggedCells,
    int &FlaggedGrids) {
  if (!enzo::target::gpu_active() || count <= 0 || Grids == NULL) {
    return false;
  }
  if (level >= MaximumRefinementLevel) {
    for (int j = 0; j < count; ++j) {
      Grids[j]->NextGridNextLevel = NULL;
    }
    return true;
  }

  // Step 1: Screen runtime options/flagging methods globally (rank-symmetric).
  if (MultiRefineRegionGeometry[0] >= 0 || ProblemType == 60 || ProblemType == 61 ||
      ProblemType == 7 || ProblemType == 28 || ProblemType == 31 || EOSType != 0 ||
      (HydroMethod == MHD_Li && EOSType == 3) || GadgetEquilibriumCooling || CRModel ||
      HydroMethod == Zeus_Hydro || enzo::hydro::is_mhd(HydroMethod) || NumberOfBufferZones < 0) {
    return false;
  }

  int m2_idx = -1, m4_idx = -1;
  bool has_m6 = false, has_valid = false;
  bool ParticleRefinementOnly = true;
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    const int cm = CellFlaggingMethod[m];
    if (cm == INT_UNDEFINED) {
      continue;
    }
    ParticleRefinementOnly &= (cm == 4 || cm == 8);
    if (cm == 0) {
      has_valid = true;
    } else if (cm == 2) {
      m2_idx = m;
      has_valid = true;
    } else if (cm == 4) {
      m4_idx = m;
      has_valid = true;
    } else if (cm == 6) {
      has_m6 = true;
      has_valid = true;
    } else if (cm == 8) {
      has_valid = true;
    } else {
      return false;
    }
  }
  if (!has_valid) {
    return false;
  }

  const bool RestrictFlaggingToMustRefineParticles = (level == MustRefineParticlesRefineToLevel) &&
                                                     (MustRefineParticlesCreateParticles > 0) &&
                                                     (!ParticleRefinementOnly);
  const bool allow_non_m4 =
      (level >= MustRefineParticlesRefineToLevel || MustRefineParticlesCreateParticles == 0);
  const bool run_m2 = (m2_idx >= 0) && allow_non_m4;
  const bool run_m6 = has_m6 && allow_non_m4;
  const bool run_m4_or = (m4_idx >= 0) && !RestrictFlaggingToMustRefineParticles;
  const bool run_m4_and = (m4_idx >= 0) && RestrictFlaggingToMustRefineParticles;
  const bool need_pmff = run_m4_or || run_m4_and;
  const bool do_static =
      (MustRefineParticlesCreateParticles != 3 && MustRefineParticlesCreateParticles != 4);
  // In legacy mode (ProperNestingBufferZones == 0 && b_eff > 0), Kernel 1 evaluates
  // Methods 2/4/6 directly over the [gs - b .. ge + b] ghost-ring padded box (clamped to
  // [0 .. gd - 1]) into d_pad before separable 3D dilation, matching host FindSubgridsLevel
  // and legacy Grid::FlagBufferZones() bit-for-bit without host fallback or Baryons D2H.
  const bool legacy_ghost_dilate = (ProperNestingBufferZones == 0 && plan.b_eff > 0);

  // Gather local grids in exact plan.local_grid_indices order and validate eligibility
  // BEFORE consuming/deleting PMFF or mutating hierarchy pointers.
  const int nloc = static_cast<int>(plan.local_grid_indices.size());
  std::vector<HierarchyEntry *> local_entries(static_cast<std::size_t>(nloc), nullptr);
  std::vector<grid *> local_grid_ptrs(static_cast<std::size_t>(nloc), nullptr);
  int loc_eligible = 1;
  bool any_static_region_at_lvl = false;
  if (do_static) {
    for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
      if (StaticRefineRegionLevel[reg] >= level) {
        any_static_region_at_lvl = true;
        break;
      }
    }
  }

  for (int gi = 0; gi < nloc; ++gi) {
    HierarchyEntry *he = Grids[plan.local_grid_indices[static_cast<std::size_t>(gi)]];
    grid *g = he->GridData;
    local_entries[static_cast<std::size_t>(gi)] = he;
    local_grid_ptrs[static_cast<std::size_t>(gi)] = g;
    if (g->GridRank != 3 || g->NumberOfBaryonFields <= 0) {
      loc_eligible = 0;
      break;
    }
    if (any_static_region_at_lvl) {
      int st_cnt = 0;
      for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
        if (StaticRefineRegionLevel[reg] < level) {
          continue;
        }
        bool ov = true;
        for (int d = 0; d < 3; ++d) {
          const FLOAT l = enzo::max(StaticRefineRegionLeftEdge[reg][d], g->GridLeftEdge[d]);
          const FLOAT r = enzo::min(StaticRefineRegionRightEdge[reg][d], g->GridRightEdge[d]);
          if (l >= r) {
            ov = false;
            break;
          }
        }
        if (ov && ++st_cnt > kMaxGpuStaticBoxes) {
          loc_eligible = 0;
          break;
        }
      }
      if (!loc_eligible) {
        break;
      }
    }
  }

  // Acquire device-resident PMFF bitmask when available; verify host fallback otherwise.
  const std::uint32_t *d_pmff_bits_ext = nullptr;
  std::vector<std::int64_t> dev_pmff_word_offs(static_cast<std::size_t>(nloc), -1);
  const bool use_dev_pmff =
      loc_eligible && need_pmff && nloc > 0 &&
      enzo::level::LevelPipeline::TryConsumeDevicePMFFBitmask(
          level, local_grid_ptrs.data(), nloc, d_pmff_bits_ext, dev_pmff_word_offs.data());
  struct ScopedDevPmffGuard {
    ~ScopedDevPmffGuard() noexcept { enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask(); }
  } dev_pmff_guard;

  if (loc_eligible && need_pmff && !use_dev_pmff) {
    for (int gi = 0; gi < nloc; ++gi) {
      if (local_grid_ptrs[static_cast<std::size_t>(gi)]->ParticleMassFlaggingField == NULL) {
        loc_eligible = 0;
        break;
      }
    }
  }

  // Rank-symmetric collective gate: all ranks must agree before MPI halo exchange.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int glob_eligible = loc_eligible;
    MPI_Allreduce(&loc_eligible, &glob_eligible, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
    if (glob_eligible == 0) {
      return false;
    }
  } else
#endif
      if (loc_eligible == 0) {
    return false;
  }

  for (int j = 0; j < count; ++j) {
    Grids[j]->NextGridNextLevel = NULL;
  }
  if (nloc == 0) {
    if (plan.has_any_remote_halos()) {
      enzo::amr::ExchangeLevelFlaggingHalos(plan, nullptr, nullptr);
    }
    return true;
  }

  // Step 2: Compute thresholds, pack host PMFF bitmask if needed, and build descriptors.
  const Real thresh2 =
      run_m2 ? static_cast<Real>(
                   MinimumMassForRefinement[m2_idx] *
                   enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[m2_idx]))
             : Real(0.0);
  const Real thresh4 =
      need_pmff ? static_cast<Real>(
                      MinimumMassForRefinement[m4_idx] *
                      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[m4_idx]))
                : Real(0.0);

  std::vector<std::vector<std::uint32_t>> per_grid_bits(static_cast<std::size_t>(nloc));
  std::vector<std::uint8_t> per_grid_any_pmff(static_cast<std::size_t>(nloc), 0);
  if (need_pmff && !use_dev_pmff) {
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < nloc; ++gi) {
      grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
      const int gsize = g->GridDimension[0] * g->GridDimension[1] * g->GridDimension[2];
      const Real *pmff = g->ParticleMassFlaggingField;
      bool any_hit = false;
      for (int c = 0; c < gsize; ++c) {
        if (pmff[c] > thresh4) {
          any_hit = true;
          break;
        }
      }
      if (any_hit) {
        const std::size_t nwords = static_cast<std::size_t>((gsize + 31) >> 5);
        auto &bits = per_grid_bits[static_cast<std::size_t>(gi)];
        bits.assign(nwords, 0u);
        for (int c = 0; c < gsize; ++c) {
          if (pmff[c] > thresh4) {
            bits[static_cast<std::size_t>(c >> 5)] |= (1u << (c & 31));
          }
        }
        per_grid_any_pmff[static_cast<std::size_t>(gi)] = 1;
      }
      delete[] g->ParticleMassFlaggingField;
      g->ParticleMassFlaggingField = NULL;
    }
  }

  // Mark grids receiving sibling halo strips so Kernel 2 runs even if skip_k1 is set.
  std::vector<std::uint8_t> has_inbound(static_cast<std::size_t>(nloc), 0);
  for (const auto &c : plan.local_copies) {
    has_inbound[static_cast<std::size_t>(c.dst_local_ord)] = 1;
  }
  for (const auto &c : plan.remote_recvs) {
    has_inbound[static_cast<std::size_t>(c.dst_local_ord)] = 1;
  }

  const int nbuf = plan.b_eff;
  std::vector<FlagGridDesc> h_grids(static_cast<std::size_t>(nloc));
  std::vector<StaticBoxDesc> h_static_boxes;
  std::vector<GpuFlagForbBoxDesc> h_forb_boxes;
  std::vector<std::uint32_t> h_pmff_bits;
  std::vector<std::int32_t> h_toffs1;
  std::vector<std::int32_t> h_toffs2;
  std::vector<std::int32_t> h_leg_tx;
  std::vector<std::int32_t> h_leg_ty;
  std::vector<std::int32_t> h_leg_tz;
  h_toffs1.reserve(static_cast<std::size_t>(nloc) + 1u);
  h_toffs2.reserve(static_cast<std::size_t>(nloc) + 1u);
  h_toffs1.push_back(0);
  h_toffs2.push_back(0);
  if (legacy_ghost_dilate) {
    h_leg_tx.reserve(static_cast<std::size_t>(nloc) + 1u);
    h_leg_ty.reserve(static_cast<std::size_t>(nloc) + 1u);
    h_leg_tz.reserve(static_cast<std::size_t>(nloc) + 1u);
    h_leg_tx.push_back(0);
    h_leg_ty.push_back(0);
    h_leg_tz.push_back(0);
  }

  std::size_t total_act_bytes = 0;
  std::size_t total_leg_pad = 0;
  std::size_t total_leg_tx = 0;
  std::size_t total_leg_ty = 0;
  bool have_units = false;
  FLOAT cached_time = FLOAT(-1.0);
  Real cached_Tunits = Real(1.0);
  FLOAT cached_jlsq = FLOAT(0.0);
  const grid *schema_grid = nullptr;
  std::int16_t c_dens = -1, c_ge = -1, c_te = -1, c_v1 = -1, c_v2 = -1, c_v3 = -1;
  std::int16_t c_de = -1, c_hi = -1, c_hii = -1, c_hei = -1, c_heii = -1, c_heiii = -1;
  std::int16_t c_hm = -1, c_h2i = -1, c_h2ii = -1, c_metal = -1;

  for (int gi = 0; gi < nloc; ++gi) {
    grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
    FlagGridDesc &gd = h_grids[static_cast<std::size_t>(gi)];
    gd.gd0 = g->GridDimension[0];
    gd.gd1 = g->GridDimension[1];
    gd.gd2 = g->GridDimension[2];
    gd.gplane = gd.gd0 * gd.gd1;
    gd.gs0 = g->GridStartIndex[0];
    gd.gs1 = g->GridStartIndex[1];
    gd.gs2 = g->GridStartIndex[2];
    gd.nx = g->GridEndIndex[0] - gd.gs0 + 1;
    gd.ny = g->GridEndIndex[1] - gd.gs1 + 1;
    gd.nz = g->GridEndIndex[2] - gd.gs2 + 1;
    gd.aplane = gd.nx * gd.ny;
    gd.nact = gd.aplane * gd.nz;
    gd.has_inbound_halo = has_inbound[static_cast<std::size_t>(gi)];

    gd.cle0 = g->CellLeftEdge[0][0];
    gd.cle1 = g->CellLeftEdge[1][0];
    gd.cle2 = g->CellLeftEdge[2][0];
    gd.cw0 = g->CellWidth[0][0];
    gd.cw1 = g->CellWidth[1][0];
    gd.cw2 = g->CellWidth[2][0];
    gd.cell_vol = static_cast<Real>(gd.cw0) * static_cast<Real>(gd.cw1) * static_cast<Real>(gd.cw2);
    gd.dx2 = gd.cw0 * gd.cw0;

    gd.static_off = static_cast<int>(h_static_boxes.size());
    gd.n_static = 0;
    // Collect overlapping StaticRefineRegion boxes clipped to this grid.
    if (any_static_region_at_lvl) {
      for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
        if (StaticRefineRegionLevel[reg] < level) {
          continue;
        }
        FLOAT Left[3], Right[3];
        bool ov = true;
        for (int d = 0; d < 3; ++d) {
          Left[d] = enzo::max(StaticRefineRegionLeftEdge[reg][d], g->GridLeftEdge[d]);
          Right[d] = enzo::min(StaticRefineRegionRightEdge[reg][d], g->GridRightEdge[d]);
          if (Left[d] >= Right[d]) {
            ov = false;
            break;
          }
        }
        if (ov) {
          StaticBoxDesc sb{};
          for (int d = 0; d < 3; ++d) {
            sb.lo[d] = enzo::nint((Left[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]);
            sb.hi[d] = enzo::nint((Right[d] - g->CellLeftEdge[d][0]) / g->CellWidth[d][0]) - 1;
          }
          h_static_boxes.push_back(sb);
          gd.n_static++;
        }
      }
    }

    gd.forb_off = static_cast<int>(h_forb_boxes.size());
    const auto &forb = plan.local_forbidden[static_cast<std::size_t>(gi)];
    // Pack active-relative proper-nesting forbidden boxes for Kernel 2 clearing.
    gd.n_forb = static_cast<int>(forb.size());
    for (const auto &fb : forb) {
      GpuFlagForbBoxDesc gf{};
      for (int d = 0; d < 3; ++d) {
        gf.lo[d] = fb.lo[d];
        gf.hi[d] = fb.hi[d];
      }
      h_forb_boxes.push_back(gf);
    }

    if (need_pmff && use_dev_pmff) {
      gd.pmff_word_off = dev_pmff_word_offs[static_cast<std::size_t>(gi)];
    } else if (need_pmff && per_grid_any_pmff[static_cast<std::size_t>(gi)]) {
      gd.pmff_word_off = static_cast<std::int64_t>(h_pmff_bits.size());
      const auto &bits = per_grid_bits[static_cast<std::size_t>(gi)];
      h_pmff_bits.insert(h_pmff_bits.end(), bits.begin(), bits.end());
    } else {
      gd.pmff_word_off = -1;
    }

    const bool k1_all_zero =
        (run_m4_and && gd.pmff_word_off < 0) || (!run_m2 && !run_m6 && gd.pmff_word_off < 0);
    gd.skip_k1 = k1_all_zero ? 1 : 0;

    if (!k1_all_zero && (run_m2 || run_m6)) {
      // Ensure baryon slab is resident and reuse cached field indices across matching schemas.
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      gd.d_baryon = g->GetDeviceBaryonSlab();
      gd.bstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      if (gd.d_baryon == nullptr) {
        ENZO_FAIL("Missing device baryon slab in FindSubgridsLevelDevice.\n");
      }

      const bool same_schema =
          (schema_grid != nullptr && g->NumberOfBaryonFields == schema_grid->NumberOfBaryonFields &&
           std::memcmp(g->FieldType, schema_grid->FieldType,
                       static_cast<std::size_t>(g->NumberOfBaryonFields) * sizeof(int)) == 0);
      if (!same_schema) {
        if (run_m6) {
          int d_n = -1, ge_n = -1, v1_n = -1, v2_n = -1, v3_n = -1, te_n = -1;
          if (g->IdentifyPhysicalQuantities(d_n, ge_n, v1_n, v2_n, v3_n, te_n) == FAIL) {
            ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
          }
          c_dens = static_cast<std::int16_t>(d_n);
          c_ge = static_cast<std::int16_t>(ge_n);
          c_te = static_cast<std::int16_t>(te_n);
          c_v1 = static_cast<std::int16_t>(v1_n);
          c_v2 = static_cast<std::int16_t>(v2_n);
          c_v3 = static_cast<std::int16_t>(v3_n);
          if (JeansRefinementColdTemperature <= 0.0 && MultiSpecies > 0) {
            // Resolve chemistry species indices for mean-molecular-weight Jeans temperature.
            int de_n = -1, hi_n = -1, hii_n = -1, hei_n = -1, heii_n = -1, heiii_n = -1;
            int hm_n = -1, h2i_n = -1, h2ii_n = -1, di_n = -1, dii_n = -1, hdi_n = -1;
            g->IdentifySpeciesFields(de_n, hi_n, hii_n, hei_n, heii_n, heiii_n, hm_n, h2i_n, h2ii_n,
                                     di_n, dii_n, hdi_n);
            c_de = static_cast<std::int16_t>(de_n);
            c_hi = static_cast<std::int16_t>(hi_n);
            c_hii = static_cast<std::int16_t>(hii_n);
            c_hei = static_cast<std::int16_t>(hei_n);
            c_heii = static_cast<std::int16_t>(heii_n);
            c_heiii = static_cast<std::int16_t>(heiii_n);
            c_hm = static_cast<std::int16_t>(hm_n);
            c_h2i = static_cast<std::int16_t>(h2i_n);
            c_h2ii = static_cast<std::int16_t>(h2ii_n);
            int mf = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
            if (mf == -1) {
              mf = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
            }
            c_metal = static_cast<std::int16_t>(mf);
          }
        } else if (run_m2) {
          const int df = FindField(Density, g->FieldType, g->NumberOfBaryonFields);
          if (df < 0) {
            ENZO_FAIL("Cannot find density.\n");
          }
          c_dens = static_cast<std::int16_t>(df);
        }
        schema_grid = g;
      }

      gd.dens_f = c_dens;
      if (run_m6) {
        gd.ge_f = c_ge;
        gd.te_f = c_te;
        gd.v1_f = c_v1;
        gd.v2_f = c_v2;
        gd.v3_f = c_v3;
        gd.de_f = c_de;
        gd.hi_f = c_hi;
        gd.hii_f = c_hii;
        gd.hei_f = c_hei;
        gd.heii_f = c_heii;
        gd.heiii_f = c_heiii;
        gd.hm_f = c_hm;
        gd.h2i_f = c_h2i;
        gd.h2ii_f = c_h2ii;
        gd.metal_f = c_metal;
        // Cache cosmological units and Jeans length factor when grid Time advances.
        if (!have_units || g->Time != cached_time) {
          Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
          if (GetUnits(&du, &lu, &tu, &tiu, &vu, g->Time) == FAIL) {
            ENZO_FAIL("Error in GetUnits.\n");
          }
          FLOAT jlsq = static_cast<FLOAT>(
              (double(Gamma * pi * kboltz / GravConst) / (double(du) * double(Mu) * double(mh))) /
              (double(lu) * double(lu)));
          jlsq /= enzo::pow(RefineByJeansLengthSafetyFactor, 2);
          cached_time = g->Time;
          cached_Tunits = tu;
          cached_jlsq = jlsq;
          have_units = true;
        }
        gd.temp_units = cached_Tunits;
        gd.jl_sq = cached_jlsq;
      }
    }

    gd.act_off = total_act_bytes;
    total_act_bytes += static_cast<std::size_t>(gd.nact);
    if (legacy_ghost_dilate) {
      const int px = gd.nx + 2 * nbuf;
      const int py = gd.ny + 2 * nbuf;
      const int pz = gd.nz + 2 * nbuf;
      const std::int64_t npad =
          static_cast<std::int64_t>(px) * static_cast<std::int64_t>(py) * pz;
      gd.pad_off = total_leg_pad;
      gd.tx_off = total_leg_tx;
      gd.ty_off = total_leg_ty;
      total_leg_pad += static_cast<std::size_t>(npad);
      total_leg_tx += static_cast<std::size_t>(gd.nx) * static_cast<std::size_t>(py) *
                      static_cast<std::size_t>(pz);
      total_leg_ty += static_cast<std::size_t>(gd.nx) * static_cast<std::size_t>(gd.ny) *
                      static_cast<std::size_t>(pz);
      enzo::batch::append_tile_offset(h_toffs1, k1_all_zero ? 0 : npad, 256);
      enzo::batch::append_tile_offset(
          h_leg_tx, k1_all_zero ? 0 : static_cast<std::int64_t>(py) * pz, 64);
      enzo::batch::append_tile_offset(
          h_leg_ty, k1_all_zero ? 0 : static_cast<std::int64_t>(gd.nx) * pz, 64);
      enzo::batch::append_tile_offset(
          h_leg_tz, k1_all_zero ? 0 : static_cast<std::int64_t>(gd.nx) * gd.ny, 64);
    } else {
      enzo::batch::append_tile_offset(h_toffs1, k1_all_zero ? 0 : static_cast<std::int64_t>(gd.nact),
                                      256);
    }
    const bool need_k2 = (!k1_all_zero || gd.n_static > 0 || gd.has_inbound_halo != 0);
    enzo::batch::append_tile_offset(h_toffs2, need_k2 ? static_cast<std::int64_t>(gd.nact) : 0,
                                    256);
  }

  // Step 3: Stage descriptors, static/forbidden boxes, PMFF bitmasks, and tile offsets.
  enzo::staging::StagingPack h2d_pack;
  const auto s_grids = h2d_pack.reserve(h_grids);
  const auto s_stboxes =
      h2d_pack.reserve<StaticBoxDesc>(h_static_boxes.empty() ? 1 : h_static_boxes.size());
  const auto s_forb =
      h2d_pack.reserve<GpuFlagForbBoxDesc>(h_forb_boxes.empty() ? 1 : h_forb_boxes.size());
  const auto s_bits = h2d_pack.reserve<std::uint32_t>(h_pmff_bits.empty() ? 1 : h_pmff_bits.size());
  const auto s_t1 = h2d_pack.reserve(h_toffs1);
  const auto s_t2 = h2d_pack.reserve(h_toffs2);
  const auto s_ltx = h2d_pack.reserve<std::int32_t>(h_leg_tx.empty() ? 1 : h_leg_tx.size());
  const auto s_lty = h2d_pack.reserve<std::int32_t>(h_leg_ty.empty() ? 1 : h_leg_ty.size());
  const auto s_ltz = h2d_pack.reserve<std::int32_t>(h_leg_tz.empty() ? 1 : h_leg_tz.size());
  const auto s_counts = h2d_pack.reserve<int>(static_cast<std::size_t>(nloc));
  h2d_pack.allocate();
  h2d_pack.copy_in(s_grids, h_grids);
  if (!h_static_boxes.empty()) {
    h2d_pack.copy_in(s_stboxes, h_static_boxes);
  }
  if (!h_forb_boxes.empty()) {
    h2d_pack.copy_in(s_forb, h_forb_boxes);
  }
  h2d_pack.copy_in(s_bits, h_pmff_bits);
  h2d_pack.copy_in(s_t1, h_toffs1);
  h2d_pack.copy_in(s_t2, h_toffs2);
  if (legacy_ghost_dilate) {
    h2d_pack.copy_in(s_ltx, h_leg_tx);
    h2d_pack.copy_in(s_lty, h_leg_ty);
    h2d_pack.copy_in(s_ltz, h_leg_tz);
  }
  h2d_pack.zero_in(s_counts);
  h2d_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const std::size_t act_aligned =
      enzo::staging::align128(std::max<std::size_t>(total_act_bytes, 16));
  const bool need_dil_slab = (nbuf > 0 && !legacy_ghost_dilate);
  const std::size_t leg_pad_al =
      legacy_ghost_dilate ? enzo::staging::align128(std::max<std::size_t>(total_leg_pad, 16)) : 0u;
  const std::size_t leg_tx_al =
      legacy_ghost_dilate ? enzo::staging::align128(std::max<std::size_t>(total_leg_tx, 16)) : 0u;
  const std::size_t leg_ty_al =
      legacy_ghost_dilate ? enzo::staging::align128(std::max<std::size_t>(total_leg_ty, 16)) : 0u;
  enzo::staging::ScopedDeviceSlab raw_slab(
      legacy_ghost_dilate ? (act_aligned + leg_pad_al + leg_tx_al + leg_ty_al)
                          : (act_aligned * (need_dil_slab ? 2u : 1u)),
      /*zero_fill=*/false);
  auto *d_slab_base = raw_slab.as<std::uint8_t>();
  auto *d_act_raw = legacy_ghost_dilate ? (d_slab_base + act_aligned) : d_slab_base;
  auto *d_act = legacy_ghost_dilate ? d_slab_base
                                    : (need_dil_slab ? (d_slab_base + act_aligned) : d_slab_base);
  auto *d_leg_tx = legacy_ghost_dilate ? (d_act_raw + leg_pad_al) : nullptr;
  auto *d_leg_ty = legacy_ghost_dilate ? (d_leg_tx + leg_tx_al) : nullptr;
  if (enzo::target::unified_memory_compiled()) {
    std::memset(d_act, 0, total_act_bytes);
    if (!legacy_ghost_dilate && need_dil_slab) {
      std::memset(d_act_raw, 0, total_act_bytes);
    }
  } else {
    enzo::device_pool::zero_device_slab(d_act, total_act_bytes);
    if (!legacy_ghost_dilate && need_dil_slab) {
      enzo::device_pool::zero_device_slab(d_act_raw, total_act_bytes);
    }
  }

  const auto *d_grids = h2d_pack.device_ptr(s_grids);
  const auto *d_stboxes = h2d_pack.device_ptr(s_stboxes);
  const auto *d_forb = h2d_pack.device_ptr(s_forb);
  const auto *d_bits =
      (use_dev_pmff && d_pmff_bits_ext != nullptr) ? d_pmff_bits_ext : h2d_pack.device_ptr(s_bits);
  const auto *d_t1 = h2d_pack.device_ptr(s_t1);
  const auto *d_t2 = h2d_pack.device_ptr(s_t2);
  const auto *d_ltx = h2d_pack.device_ptr(s_ltx);
  const auto *d_lty = h2d_pack.device_ptr(s_lty);
  const auto *d_ltz = h2d_pack.device_ptr(s_ltz);
  auto *d_counts = h2d_pack.device_ptr(s_counts);

  // Step 4 (Kernel 1): Evaluate Methods 2, 4, 6, 8 into d_act_raw (active box for standard
  // proper nesting, or [gs - nbuf .. ge + nbuf] padded box for legacy PN=0 dilation).
  if (h_toffs1.back() > 0) {
    const Real gamma_v = static_cast<Real>(Gamma);
    const Real gamma_m1 = static_cast<Real>(Gamma - 1.0);
    const Real mu_val = static_cast<Real>(Mu);
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real cold_T = static_cast<Real>(JeansRefinementColdTemperature);
    const FLOAT min_jeans_T = static_cast<FLOAT>((cold_T > Real(0.0)) ? cold_T : Real(1.0));
    const int dual_e = DualEnergyFormalism;
    const int ms = MultiSpecies;
    const Real inv_metal_mol = Real(1.0) / Real(16.0);
    const int do_m2 = run_m2 ? 1 : 0;
    const int do_m6 = run_m6 ? 1 : 0;
    const int do_m4_or = run_m4_or ? 1 : 0;
    const int do_m4_and = run_m4_and ? 1 : 0;
    const int leg_ghost = legacy_ghost_dilate ? 1 : 0;

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t1, static_cast<std::size_t>(nloc), h_toffs1.back(),
        [=](std::int32_t grid_idx, std::int32_t aidx_i32) noexcept {
          const FlagGridDesc &gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          int gx = 0, gy = 0, gz = 0;
          std::uint8_t *dst_cell = nullptr;
          if (leg_ghost != 0) {
            const int px = gd.nx + 2 * nbuf;
            const int py = gd.ny + 2 * nbuf;
            const int pz = gd.nz + 2 * nbuf;
            const int pplane = px * py;
            const int npad = pplane * pz;
            if (aidx >= npad) {
              return;
            }
            const int pk = aidx / pplane;
            const int prem = aidx - pk * pplane;
            const int pj = prem / px;
            const int pi = prem - pj * px;
            dst_cell = d_act_raw + gd.pad_off + static_cast<std::size_t>(aidx);
            gx = gd.gs0 + (pi - nbuf);
            gy = gd.gs1 + (pj - nbuf);
            gz = gd.gs2 + (pk - nbuf);
            if (gx < 0 || gx >= gd.gd0 || gy < 0 || gy >= gd.gd1 || gz < 0 || gz >= gd.gd2) {
              *dst_cell = 0;
              return;
            }
          } else {
            if (aidx >= gd.nact) {
              return;
            }
            const int kk = aidx / gd.aplane;
            const int rem = aidx - kk * gd.aplane;
            const int jj = rem / gd.nx;
            const int ii = rem - jj * gd.nx;
            dst_cell = d_act_raw + gd.act_off + static_cast<std::size_t>(aidx);
            gx = gd.gs0 + ii;
            gy = gd.gs1 + jj;
            gz = gd.gs2 + kk;
          }
          const int idx = gz * gd.gplane + gy * gd.gd0 + gx;
          const std::size_t ui = static_cast<std::size_t>(idx);
          const std::size_t bs = gd.bstride;

          if (do_m4_and) {
            if (!enzo::batch::bitmask_test(d_bits + gd.pmff_word_off, ui)) {
              *dst_cell = 0;
              return;
            }
          }

          // Evaluate Method 2 (mass), Method 4 (PMFF), and Method 6 (Jeans length).
          bool flagged = false;
          Real rho = Real(0.0);
          if (do_m2 || do_m6) {
            rho = gd.d_baryon[static_cast<std::size_t>(gd.dens_f) * bs + ui];
          }
          if (do_m2 && (rho * gd.cell_vol > thresh2)) {
            flagged = true;
          }
          if (!flagged && do_m4_or && gd.pmff_word_off >= 0) {
            if (enzo::batch::bitmask_test(d_bits + gd.pmff_word_off, ui)) {
              flagged = true;
            }
          }
          if (!flagged && do_m6 && rho > Real(0.0) &&
              gd.dx2 > gd.jl_sq * min_jeans_T / static_cast<FLOAT>(rho)) {
            Real temp_val = cold_T;
            if (cold_T <= Real(0.0)) {
              Real ge = Real(0.0);
              if (dual_e) {
                ge = gd.d_baryon[static_cast<std::size_t>(gd.ge_f) * bs + ui];
              } else {
                const Real te = gd.d_baryon[static_cast<std::size_t>(gd.te_f) * bs + ui];
                const Real vx = gd.d_baryon[static_cast<std::size_t>(gd.v1_f) * bs + ui];
                const Real vy = gd.d_baryon[static_cast<std::size_t>(gd.v2_f) * bs + ui];
                const Real vz = gd.d_baryon[static_cast<std::size_t>(gd.v3_f) * bs + ui];
                ge = te - Real(0.5) * (vx * vx + vy * vy + vz * vz);
              }
              // Compute pressure and temperature for Jeans length refinement test.
              Real p = gamma_m1 * rho * ge;
              if (p < tiny_v) {
                p = tiny_v;
              }
              if (ms == 0) {
                temp_val =
                    enzo::max(gd.temp_units * p * mu_val / enzo::max(rho, tiny_v), Real(1.0));
              } else {
                const Real he_sum = gd.d_baryon[static_cast<std::size_t>(gd.hei_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.heii_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.heiii_f) * bs + ui];
                const Real hi_sum = gd.d_baryon[static_cast<std::size_t>(gd.hi_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.hii_f) * bs + ui] +
                                    gd.d_baryon[static_cast<std::size_t>(gd.de_f) * bs + ui];
                // MultiSpecies H2/He effective gamma and total number density.
                Real nd_base = Real(0.25) * he_sum + hi_sum;
                Real nH2 = Real(0.0);
                if (ms > 1) {
                  nH2 = Real(0.5) * (gd.d_baryon[static_cast<std::size_t>(gd.h2i_f) * bs + ui] +
                                     gd.d_baryon[static_cast<std::size_t>(gd.h2ii_f) * bs + ui]);
                  const Real nd_safe = (nd_base == Real(0.0)) ? tiny_v : nd_base;
                  const Real t_approx = enzo::max(gd.temp_units * p / (nd_safe + nH2), Real(1.0));
                  const Real gamma1 =
                      enzo::eos::compute_h2_gamma_eff(t_approx, nd_safe, nH2, gamma_v);
                  p *= (gamma1 - Real(1.0)) / gamma_m1;
                }
                Real nd_tot = nd_base;
                if (ms > 1) {
                  nd_tot += gd.d_baryon[static_cast<std::size_t>(gd.hm_f) * bs + ui] + nH2;
                }
                if (gd.metal_f >= 0) {
                  nd_tot +=
                      gd.d_baryon[static_cast<std::size_t>(gd.metal_f) * bs + ui] * inv_metal_mol;
                }
                temp_val = enzo::max(p * gd.temp_units / enzo::max(nd_tot, tiny_v), Real(1.0));
              }
              temp_val = enzo::max(cold_T, temp_val);
            }
            if (gd.dx2 > gd.jl_sq * temp_val / rho) {
              flagged = true;
            }
          }
          *dst_cell = flagged ? std::uint8_t(1) : std::uint8_t(0);
        });
  }

  // Step 5: Cross-sibling flagging halo exchange and separable O(N) 3-axis dilation.
  if (legacy_ghost_dilate) {
    if (h_leg_tz.back() > 0) {
      run_gpu_separable_dilation_3d(d_grids, d_ltx, d_lty, d_ltz, nloc, nbuf, h_leg_tx.back(),
                                    h_leg_ty.back(), h_leg_tz.back(), d_act_raw, d_leg_tx,
                                    d_leg_ty, d_act);
    }
  } else if (nbuf > 0) {
    run_gpu_halo_exchange_and_dilation(h_grids, plan, nloc, nbuf, d_act_raw, d_act, total_act_bytes,
                                       level);
  }

  // Step 6 (Kernel 2): RefineRegion mask, StaticRefineRegion OR, forbidden-box clear, count.
  if (h_toffs2.back() > 0) {
    const FLOAT rr_l0 = RefineRegionLeftEdge[0];
    const FLOAT rr_l1 = RefineRegionLeftEdge[1];
    const FLOAT rr_l2 = RefineRegionLeftEdge[2];
    const FLOAT rr_r0 = RefineRegionRightEdge[0];
    const FLOAT rr_r1 = RefineRegionRightEdge[1];
    const FLOAT rr_r2 = RefineRegionRightEdge[2];

    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t2, static_cast<std::size_t>(nloc), h_toffs2.back(),
        [=](std::int32_t grid_idx, std::int32_t aidx_i32) noexcept {
          const FlagGridDesc &gd = d_grids[grid_idx];
          const int aidx = static_cast<int>(aidx_i32);
          int hit_val = 0;
          if (aidx < gd.nact) {
            const int kk = aidx / gd.aplane;
            const int rem = aidx - kk * gd.aplane;
            const int jj = rem / gd.nx;
            const int ii = rem - jj * gd.nx;
            const int gi_x = gd.gs0 + ii;
            const int gi_y = gd.gs1 + jj;
            const int gi_z = gd.gs2 + kk;

            std::uint8_t out_f = d_act[gd.act_off + static_cast<std::size_t>(aidx)];
            if (out_f != 0) {
              const FLOAT cx = gd.cle0 + (static_cast<FLOAT>(gi_x) + FLOAT(0.5)) * gd.cw0;
              const FLOAT cy = gd.cle1 + (static_cast<FLOAT>(gi_y) + FLOAT(0.5)) * gd.cw1;
              const FLOAT cz = gd.cle2 + (static_cast<FLOAT>(gi_z) + FLOAT(0.5)) * gd.cw2;
              if (cx < rr_l0 || cx > rr_r0 || cy < rr_l1 || cy > rr_r1 || cz < rr_l2 ||
                  cz > rr_r2) {
                out_f = 0;
              }
            }

            if (!out_f && gd.n_static > 0) {
              const StaticBoxDesc *st = d_stboxes + gd.static_off;
              for (int sr = 0; sr < gd.n_static; ++sr) {
                if (gi_x >= st[sr].lo[0] && gi_x <= st[sr].hi[0] && gi_y >= st[sr].lo[1] &&
                    gi_y <= st[sr].hi[1] && gi_z >= st[sr].lo[2] && gi_z <= st[sr].hi[2]) {
                  out_f = 1;
                  break;
                }
              }
            }

            if (out_f != 0 && gd.n_forb > 0) {
              const GpuFlagForbBoxDesc *fb = d_forb + gd.forb_off;
              for (int fi = 0; fi < gd.n_forb; ++fi) {
                if (ii >= fb[fi].lo[0] && ii <= fb[fi].hi[0] && jj >= fb[fi].lo[1] &&
                    jj <= fb[fi].hi[1] && kk >= fb[fi].lo[2] && kk <= fb[fi].hi[2]) {
                  out_f = 0;
                  break;
                }
              }
            }

            d_act[gd.act_off + static_cast<std::size_t>(aidx)] = out_f;
            hit_val = (out_f != 0) ? 1 : 0;
          }
#if defined(__NVPTX__)
          const std::uint32_t active = enzo::device::warp_active_mask();
          const std::uint32_t hit_mask = enzo::device::warp_ballot_nz(active, hit_val != 0);
          if (hit_mask != 0u) {
            const std::uint32_t peer_mask =
                enzo::device::warp_match_any_i32(active, static_cast<std::int32_t>(grid_idx));
            const std::uint32_t same_hits = peer_mask & hit_mask;
            const std::uint32_t leader = peer_mask & (~peer_mask + 1u);
            if ((1u << enzo::device::warp_lane_id()) == leader && same_hits != 0u) {
              enzo::device::atomic_fetch_add_i32(&d_counts[grid_idx],
                                                 __builtin_popcount(same_hits));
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
  }

  // Step 7: Download per-grid flagged counts and run device wave-BFS + notch clip.
  std::vector<int> h_counts(static_cast<std::size_t>(nloc), 0);
  h2d_pack.download_into(s_counts, h_counts.data(), static_cast<std::size_t>(nloc), 0,
                         enzo::target::FieldGroupIndex::kCount);

  std::vector<int> flagged_idx;
  flagged_idx.reserve(static_cast<std::size_t>(nloc));
  for (int gi = 0; gi < nloc; ++gi) {
    const int fc = h_counts[static_cast<std::size_t>(gi)];
    TotalFlaggedCells += fc;
    if (fc > 0) {
      FlaggedGrids += 1;
      flagged_idx.push_back(gi);
    }
#ifdef MPI_INSTRUMENTATION
    const int nact = h_grids[static_cast<std::size_t>(gi)].nact;
    flagging_count += 1;
    if (nact > 0) {
      flagging_pct += Real(fc) / Real(nact);
    }
#endif
  }

  enzo::amr::subgrid_detail::run_wave_bfs_and_create_subgrids(d_act, h_grids, flagged_idx,
                                                              local_entries, plan, level);
  return true;
}
