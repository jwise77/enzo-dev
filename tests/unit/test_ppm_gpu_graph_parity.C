/***********************************************************************
/
/  UNIT TEST: 3D PPM_DE GPU COMMAND GRAPH PARITY & CACHE REPLAY (PHASE 1A)
/
/  PURPOSE:
/    Verifies end-to-end 3D PPM_DE hydrodynamics execution via
/    `enzo::graph::try_execute_ppm_graph` against the single-source CPU
/    reference (`ppm/PpmStageHelpers.h`):
/      1. Multi-grid 3D batch with DualEnergyFormalism, gravity source,
/         passive colours, and device-resident subgrid boundary fluxes
/         across all 3 cyclic Strang permutations (ixyz = 0, 1, 2).
/      2. Cached `GraphExecHandle` replay across timesteps with dynamic
/         16-byte `dt_override` (verifying cache hit & zero rebuild).
/      3. CW84 shock flattening + diffusion (`ppm_flattening = 3`,
/         `ppm_diffusion = 1`) and device-gated Stage 3b HLL fallback
/         (zero host sync).
/      4. Clean fallback (returns false) when `UseGpuGraphs` is disabled.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"
#include "graph/PpmLevelGraphCache.h"
#include "ppm/PpmStageHelpers.h"
#include "gpu_graph_test_stubs.h"

namespace {

int g_failures = 0;

void check_true(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void check_close(Real got, Real ref, Real atol, Real rtol, const char *label) {
  const Real diff = enzo::abs(got - ref);
  const Real scale = enzo::max(enzo::abs(ref), Real(1.0));
  if (!(diff <= atol + rtol * scale)) {
    std::fprintf(stderr, "FAIL: %s: got %.9g expected %.9g (diff=%.3e)\n", label,
                 static_cast<double>(got), static_cast<double>(ref), static_cast<double>(diff));
    ++g_failures;
  }
}

struct SynthGrid {
  int dims[3] = {12, 12, 12};
  int start[3] = {3, 3, 3};
  int end[3] = {8, 8, 8};
  std::size_t ncells = 0;
  std::size_t stride = 0;
  int nfields = 8;  // dens, te, ge, vx, vy, vz, col0, col1
  Real dx = Real(0.1);
  std::vector<Real> h_baryon;
  std::vector<Real> h_accel;
  Real *d_baryon = nullptr;
  Real *d_accel = nullptr;
  std::size_t baryon_bytes = 0;
  std::size_t accel_bytes = 0;
};

struct SynthSubface {
  int grid_idx = 0;
  int dim = 0;
  int fistart = 3;
  int fiend = 8;
  int fjstart = 3;
  int fjend = 8;
  int lface = 4;
  int rface = 7;
  int nfields = 8;
  std::size_t face_size = 0;
  std::vector<Real> h_flux;
  Real *d_flux = nullptr;
  std::size_t flux_bytes = 0;
};

struct SynthBatch {
  std::vector<SynthGrid> grids;
  std::vector<SynthSubface> subfaces[MAX_DIMENSION];
  enzo::ppm::PpmSweepParams base_sp{};
  std::vector<enzo::ppm::PpmGridDesc> descs;
  std::vector<std::size_t> cell_offsets;
  std::vector<Real> cw_all;
  std::vector<int> colnum_all;
  std::vector<enzo::ppm::PpmSubgridFaceDesc> sf_descs[MAX_DIMENSION];
  std::size_t total_cells = 0;
  bool gpu_allocated = false;

  void init_fields(bool trigger_fallback) {
    const Real gamma = base_sp.gamma;
    for (std::size_t g = 0; g < grids.size(); ++g) {
      SynthGrid &sg = grids[g];
      const int nx = sg.dims[0];
      const int ny = sg.dims[1];
      const int nz = sg.dims[2];
      sg.h_baryon.assign(static_cast<std::size_t>(sg.nfields) * sg.stride, Real(0.0));
      sg.h_accel.assign(3u * sg.stride, Real(0.0));
      for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            const std::size_t c = enzo::ppm::cell_index_3d(i, j, k, nx, ny);
            const bool hi_side = (i < nx / 2);
            Real rho = hi_side ? Real(2.0 + 0.1 * g) : Real(0.5 + 0.05 * g);
            Real pres = hi_side ? Real(1.8) : Real(0.3);
            Real vx = Real(0.25) + Real(0.05) * static_cast<Real>(j - ny / 2) / Real(ny);
            Real vy = Real(-0.15) + Real(0.04) * static_cast<Real>(k - nz / 2) / Real(nz);
            Real vz = Real(0.10) + Real(0.03) * static_cast<Real>(i - nx / 2) / Real(nx);
            if (trigger_fallback) {
              // Strong rarefaction + opposing supersonic outflow triggers Stage 3b HLL fallback.
              rho = (i == nx / 2) ? Real(0.02) : Real(2.0);
              pres = (i == nx / 2) ? Real(0.01) : Real(1.5);
              vx = (i < nx / 2) ? Real(-4.5) : ((i > nx / 2) ? Real(4.5) : Real(0.0));
              vy = Real(0.1);
              vz = Real(-0.1);
            }
            const Real ge = pres / ((gamma - Real(1.0)) * rho);
            const Real te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz);
            sg.h_baryon[0 * sg.stride + c] = rho;
            sg.h_baryon[1 * sg.stride + c] = te;
            sg.h_baryon[2 * sg.stride + c] = ge;
            sg.h_baryon[3 * sg.stride + c] = vx;
            sg.h_baryon[4 * sg.stride + c] = vy;
            sg.h_baryon[5 * sg.stride + c] = vz;
            sg.h_baryon[6 * sg.stride + c] = Real(0.75) * rho;
            sg.h_baryon[7 * sg.stride + c] = Real(0.25) * rho;
            sg.h_accel[0 * sg.stride + c] = Real(0.05);
            sg.h_accel[1 * sg.stride + c] = Real(-0.03);
            sg.h_accel[2 * sg.stride + c] = Real(0.02);
          }
        }
      }
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      for (auto &sf : subfaces[d]) {
        sf.h_flux.assign(2u * static_cast<std::size_t>(sf.nfields) * sf.face_size, Real(0.0));
      }
    }
  }

  void build(Real dt, bool trigger_fallback, int flat_param, int diff_param, int fallback_param,
             bool alloc_gpu) {
    using namespace enzo::ppm;
    base_sp = PpmSweepParams{};
    base_sp.gamma = Real(5.0 / 3.0);
    base_sp.dt = Real(0.0);
    base_sp.eta1 = Real(1.0e-3);
    base_sp.eta2 = Real(1.0e-1);
    base_sp.small_rho = Real(1.0e-20);
    base_sp.tiny_val = Real(1.0e-20);
    base_sp.min_pressure = Real(1.0e-20);
    base_sp.color_floor_val = Real(1.0e-35);
    base_sp.min_color_val = Real(1.0e-25);
    base_sp.twoshock_tol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-14);
    base_sp.rank = 3;
    base_sp.dual_energy = 1;
    base_sp.gravity_on = 1;
    base_sp.ppm_flattening = flat_param;
    base_sp.ppm_diffusion = diff_param;
    base_sp.ppm_steepening = 0;
    base_sp.cons_rec = 0;
    base_sp.riemann_solver = kPpmRiemannTwoShock;
    base_sp.riemann_fallback = fallback_param;

    grids.resize(2);
    grids[0].dims[0] = 12;
    grids[0].dims[1] = 12;
    grids[0].dims[2] = 12;
    grids[0].start[0] = 3;
    grids[0].start[1] = 3;
    grids[0].start[2] = 3;
    grids[0].end[0] = 8;
    grids[0].end[1] = 8;
    grids[0].end[2] = 8;
    grids[0].dx = Real(0.1);

    grids[1].dims[0] = 10;
    grids[1].dims[1] = 12;
    grids[1].dims[2] = 10;
    grids[1].start[0] = 3;
    grids[1].start[1] = 3;
    grids[1].start[2] = 3;
    grids[1].end[0] = 6;
    grids[1].end[1] = 8;
    grids[1].end[2] = 6;
    grids[1].dx = Real(0.1);

    for (auto &sg : grids) {
      sg.ncells = static_cast<std::size_t>(sg.dims[0] * sg.dims[1] * sg.dims[2]);
      sg.stride = enzo::target::align_up_elements(sg.ncells, sizeof(Real));
      sg.baryon_bytes = static_cast<std::size_t>(sg.nfields) * sg.stride * sizeof(Real);
      sg.accel_bytes = 3u * sg.stride * sizeof(Real);
    }

    for (int d = 0; d < MAX_DIMENSION; ++d) {
      subfaces[d].clear();
      SynthSubface sf{};
      sf.grid_idx = 0;
      sf.dim = d;
      sf.fistart = 4;
      sf.fiend = 7;
      sf.fjstart = 4;
      sf.fjend = 7;
      sf.lface = 4;
      sf.rface = 7;
      sf.nfields = 8;
      sf.face_size =
          static_cast<std::size_t>((sf.fiend - sf.fistart + 1) * (sf.fjend - sf.fjstart + 1));
      sf.flux_bytes = 2u * static_cast<std::size_t>(sf.nfields) * sf.face_size * sizeof(Real);
      subfaces[d].push_back(sf);
    }

    init_fields(trigger_fallback);

    gpu_allocated = alloc_gpu;
    if (alloc_gpu) {
      for (auto &sg : grids) {
        sg.d_baryon = static_cast<Real *>(enzo::device_pool::alloc_device_slab(sg.baryon_bytes));
        sg.d_accel = static_cast<Real *>(enzo::device_pool::alloc_device_slab(sg.accel_bytes));
        enzo::device_pool::memcpy_h2d(sg.d_baryon, sg.h_baryon.data(), sg.baryon_bytes, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        enzo::device_pool::memcpy_h2d(sg.d_accel, sg.h_accel.data(), sg.accel_bytes, 0,
                                      enzo::target::FieldGroupIndex::kAccel);
      }
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        for (auto &sf : subfaces[d]) {
          sf.d_flux = static_cast<Real *>(enzo::device_pool::alloc_device_slab(sf.flux_bytes));
          enzo::device_pool::memcpy_h2d(sf.d_flux, sf.h_flux.data(), sf.flux_bytes, 0,
                                        enzo::target::FieldGroupIndex::kFluxes);
        }
      }
    }

    descs.clear();
    cell_offsets.clear();
    cw_all.clear();
    colnum_all.clear();
    cell_offsets.push_back(0);
    total_cells = 0;

    for (std::size_t g = 0; g < grids.size(); ++g) {
      SynthGrid &sg = grids[g];
      PpmGridDesc gd{};
      gd.baryon_slab = alloc_gpu ? sg.d_baryon : sg.h_baryon.data();
      gd.accel_slab = alloc_gpu ? sg.d_accel : sg.h_accel.data();
      gd.baryon_stride = sg.stride;
      gd.accel_stride = sg.stride;
      gd.cell_offset = total_cells;
      gd.total_cells = sg.ncells;
      gd.rank = 3;
      gd.gravity_on = 1;
      gd.ncolors = 2;
      gd.color_offset = static_cast<int>(colnum_all.size());
      colnum_all.push_back(6);
      colnum_all.push_back(7);
      for (int d = 0; d < 3; ++d) {
        gd.dims[d] = sg.dims[d];
        gd.start[d] = sg.start[d];
        gd.end[d] = sg.end[d];
        gd.active[d] = sg.end[d] - sg.start[d] + 1;
        gd.uniform_dx[d] = 1;
        gd.cw_offset[d] = cw_all.size();
        for (int i = 0; i < sg.dims[d]; ++i) {
          cw_all.push_back(sg.dx);
        }
      }
      gd.fb.dens = 0;
      gd.fb.te = 1;
      gd.fb.ge = 2;
      gd.fb.vel1 = 3;
      gd.fb.vel2 = 4;
      gd.fb.vel3 = 5;
      gd.eos_p.rank = 3;
      gd.eos_p.max_vel_index = 3;
      gd.eos_p.dual_energy = 1;
      gd.eos_p.gamma = base_sp.gamma;
      gd.eos_p.tiny_val = base_sp.tiny_val;
      gd.dt = dt;
      descs.push_back(gd);
      total_cells += sg.ncells;
      cell_offsets.push_back(total_cells);
    }

    for (int d = 0; d < MAX_DIMENSION; ++d) {
      sf_descs[d].clear();
      for (auto &sf : subfaces[d]) {
        PpmSubgridFaceDesc fd{};
        fd.d_flux_slab = alloc_gpu ? sf.d_flux : sf.h_flux.data();
        fd.h_flux_slab = sf.h_flux.data();
        fd.dim_offset = 0;
        fd.face_size = sf.face_size;
        fd.nfields = sf.nfields;
        fd.fistart = sf.fistart;
        fd.fiend = sf.fiend;
        fd.fjstart = sf.fjstart;
        fd.fjend = sf.fjend;
        fd.lface = sf.lface;
        fd.rface = sf.rface;
        fd.grid_idx = sf.grid_idx;
        fd.dim = sf.dim;
        sf_descs[d].push_back(fd);
      }
    }
  }

  void download_gpu() {
    if (!gpu_allocated) {
      return;
    }
    for (auto &sg : grids) {
      enzo::device_pool::memcpy_d2h(sg.h_baryon.data(), sg.d_baryon, sg.baryon_bytes, 0,
                                    enzo::target::FieldGroupIndex::kBaryons);
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      for (auto &sf : subfaces[d]) {
        enzo::device_pool::memcpy_d2h(sf.h_flux.data(), sf.d_flux, sf.flux_bytes, 0,
                                      enzo::target::FieldGroupIndex::kFluxes);
      }
    }
  }

  void release_gpu() noexcept {
    if (!gpu_allocated) {
      return;
    }
    for (auto &sg : grids) {
      if (sg.d_baryon != nullptr) {
        enzo::device_pool::free_device_slab(sg.d_baryon, sg.baryon_bytes);
        sg.d_baryon = nullptr;
      }
      if (sg.d_accel != nullptr) {
        enzo::device_pool::free_device_slab(sg.d_accel, sg.accel_bytes);
        sg.d_accel = nullptr;
      }
    }
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      for (auto &sf : subfaces[d]) {
        if (sf.d_flux != nullptr) {
          enzo::device_pool::free_device_slab(sf.d_flux, sf.flux_bytes);
          sf.d_flux = nullptr;
        }
      }
    }
    gpu_allocated = false;
  }

  ~SynthBatch() { release_gpu(); }
};

// Reference CPU execution calling the exact same PpmStageHelpers.h stage bodies.
std::int32_t run_cpu_reference(SynthBatch &b, int ixyz, Real dt_override) {
  using namespace enzo::ppm;
  const int ng = static_cast<int>(b.descs.size());
  const std::size_t tc = b.total_cells;
  std::vector<Real> ws(kWsTotalFields * tc, Real(0.0));
  PpmStepControl ctrl{};
  ctrl.dt_override = dt_override;
  ctrl.use_dt_override = 1;

  for (std::size_t idx = 0; idx < tc; ++idx) {
    ppm_body_init_pressure(b.descs.data(), b.cell_offsets.data(), ng, tc, ws.data(),
                           b.base_sp.problem_type, b.base_sp.self_gravity, idx);
  }

  const bool can_prune = (b.base_sp.ppm_diffusion == 0 && ng > 1);
  for (int step = 0; step < 3; ++step) {
    const int dir = (ixyz + step) % 3;
    const int prune0 = (can_prune && step >= 1) ? ixyz : -1;
    const int prune1 = (can_prune && step >= 2) ? ((ixyz + 1) % 3) : -1;
    const bool is_last_pruned = (can_prune && step == 2);

    if (b.base_sp.ppm_flattening != 0 || b.base_sp.ppm_diffusion != 0) {
      if (b.base_sp.ppm_flattening != 0 || b.base_sp.ppm_diffusion == 2) {
        for (std::size_t idx = 0; idx < tc; ++idx) {
          ppm_body_stage1a(b.descs.data(), b.cell_offsets.data(), ng, tc, b.cw_all.data(),
                           ws.data(), b.base_sp, dir, idx);
        }
      }
      for (std::size_t idx = 0; idx < tc; ++idx) {
        ppm_body_stage1b(b.descs.data(), b.cell_offsets.data(), ng, tc, b.cw_all.data(), ws.data(),
                         b.base_sp, &ctrl, dir, idx);
      }
    }

    for (int g = 0; g < ng; ++g) {
      const PpmSubBox box = ppm_sweep_subbox(b.descs[g], dir, prune0, prune1, -1, 1);
      const std::int32_t tot = box.sz[0] * box.sz[1] * box.sz[2];
      for (std::int32_t elem = 0; elem < tot; ++elem) {
        if (b.base_sp.ppm_steepening == 0 && b.base_sp.ppm_flattening == 0) {
          ppm_body_stage2_unif_elem<true>(b.descs[g], b.base_sp, b.cw_all.data(), ws.data(), tc,
                                          dir, prune0, prune1, elem);
        } else {
          ppm_body_stage2_unif_elem<false>(b.descs[g], b.base_sp, b.cw_all.data(), ws.data(), tc,
                                           dir, prune0, prune1, elem);
        }
      }
    }

    ctrl.fb_flag = 0;
    const bool do_fb = (b.base_sp.riemann_fallback != 0);
    for (int g = 0; g < ng; ++g) {
      const PpmSubBox box = ppm_sweep_subbox(b.descs[g], dir, prune0, prune1, 0, 1);
      const std::int32_t tot = box.sz[0] * box.sz[1] * box.sz[2];
      for (std::int32_t elem = 0; elem < tot; ++elem) {
        ppm_body_stage3_elem<kPpmRiemannTwoShock>(b.descs[g], b.base_sp, b.cw_all.data(), ws.data(),
                                                  tc, dir, prune0, prune1, do_fb,
                                                  do_fb ? &ctrl.fb_flag : nullptr, &ctrl, elem);
      }
    }
    if (do_fb && ctrl.fb_flag != 0) {
      for (int g = 0; g < ng; ++g) {
        const PpmSubBox box = ppm_sweep_subbox(b.descs[g], dir, prune0, prune1, 0, 1);
        const std::int32_t tot = box.sz[0] * box.sz[1] * box.sz[2];
        for (std::int32_t elem = 0; elem < tot; ++elem) {
          ppm_body_stage3b_fallback_elem(b.descs[g], b.base_sp, b.cw_all.data(), ws.data(), tc, dir,
                                         prune0, prune1, &ctrl, elem);
        }
      }
    }

    Real *col_f = ws.data() + kWsP0 * tc;
    for (int g = 0; g < ng; ++g) {
      const PpmSubBox box = ppm_sweep_subbox(b.descs[g], dir, prune0, prune1, 0, 1);
      const std::int32_t tot = box.sz[0] * box.sz[1] * box.sz[2];
      for (std::int32_t elem = 0; elem < tot; ++elem) {
        ppm_body_stage4_unif_elem<false>(b.descs[g], b.base_sp, b.cw_all.data(),
                                         b.colnum_all.data(), ws.data(), col_f, tc, dir, prune0,
                                         prune1, 0, 2, &ctrl, elem);
      }
    }

    for (int g = 0; g < ng; ++g) {
      const int lo = is_last_pruned ? 0 : -3;
      const int hi = is_last_pruned ? 0 : 3;
      const PpmSubBox box = ppm_sweep_subbox(b.descs[g], dir, prune0, prune1, lo, hi);
      const std::int32_t tot = box.sz[0] * box.sz[1] * box.sz[2];
      for (std::int32_t elem = 0; elem < tot; ++elem) {
        ppm_body_stage5_elem(b.descs[g], b.base_sp, b.cw_all.data(), b.colnum_all.data(), ws.data(),
                             col_f, &ctrl.err_flag, &ctrl, tc, dir, prune0, prune1, is_last_pruned,
                             elem);
      }
    }

    for (int g = 0; g < ng; ++g) {
      const int lo = is_last_pruned ? 0 : -3;
      const int hi = is_last_pruned ? 0 : 3;
      const PpmSubBox box = ppm_sweep_subbox(b.descs[g], dir, prune0, prune1, lo, hi);
      const std::int32_t tot = box.sz[0] * box.sz[1] * box.sz[2];
      for (std::int32_t elem = 0; elem < tot; ++elem) {
        ppm_body_stage6_elem(b.descs[g], b.base_sp, ws.data(), tc, dir, prune0, prune1,
                             is_last_pruned, elem);
      }
    }

    std::vector<std::size_t> sfo(b.sf_descs[dir].size() + 1, 0);
    for (std::size_t s = 0; s < b.sf_descs[dir].size(); ++s) {
      const auto &sf = b.sf_descs[dir][s];
      sfo[s + 1] = sfo[s] + static_cast<std::size_t>((sf.fiend - sf.fistart + 1) *
                                                     (sf.fjend - sf.fjstart + 1));
    }
    const std::size_t n_fe = sfo.back();
    for (std::size_t eidx = 0; eidx < n_fe; ++eidx) {
      ppm_body_stage7_subface_elem(b.descs.data(), b.colnum_all.data(), ws.data(), col_f,
                                   b.sf_descs[dir].data(), sfo.data(), b.base_sp,
                                   static_cast<int>(b.sf_descs[dir].size()), tc, dir, eidx);
    }
  }
  return ctrl.err_flag;
}

enzo::graph::PpmGraphBatchRequest make_request(const SynthBatch &b, Real dt_override) {
  enzo::graph::PpmGraphBatchRequest req{};
  req.base_sp = &b.base_sp;
  req.h_descs = b.descs.data();
  req.ng = static_cast<int>(b.descs.size());
  req.h_cell_offsets = b.cell_offsets.data();
  req.h_cw_all = b.cw_all.data();
  req.cw_count = b.cw_all.size();
  req.h_colnum_all = b.colnum_all.data();
  req.colnum_count = b.colnum_all.size();
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    req.h_subfaces[d] = b.sf_descs[d].data();
    req.subface_counts[d] = b.sf_descs[d].size();
    req.any_active_dir[d] = true;
  }
  req.total_cells = b.total_cells;
  req.max_rank = 3;
  req.max_ncolors = 2;
  req.uniform_level_dt = true;
  req.dt_override = dt_override;
  return req;
}

void compare_batches(const SynthBatch &gpu_b, const SynthBatch &cpu_b, const char *tag) {
  const Real atol = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-12);
  const Real rtol = (sizeof(Real) == 4) ? Real(2.0e-5) : Real(1.0e-12);
  for (std::size_t g = 0; g < gpu_b.grids.size(); ++g) {
    const auto &gg = gpu_b.grids[g];
    const auto &cg = cpu_b.grids[g];
    for (int f = 0; f < gg.nfields; ++f) {
      for (int k = gg.start[2]; k <= gg.end[2]; ++k) {
        for (int j = gg.start[1]; j <= gg.end[1]; ++j) {
          for (int i = gg.start[0]; i <= gg.end[0]; ++i) {
            const std::size_t c = enzo::ppm::cell_index_3d(i, j, k, gg.dims[0], gg.dims[1]);
            const std::size_t off = static_cast<std::size_t>(f) * gg.stride + c;
            check_close(gg.h_baryon[off], cg.h_baryon[off], atol, rtol, tag);
            if (g_failures > 10) {
              return;
            }
          }
        }
      }
    }
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    for (std::size_t s = 0; s < gpu_b.subfaces[d].size(); ++s) {
      const auto &gsf = gpu_b.subfaces[d][s];
      const auto &csf = cpu_b.subfaces[d][s];
      for (std::size_t i = 0; i < gsf.h_flux.size(); ++i) {
        check_close(gsf.h_flux[i], csf.h_flux[i], atol, rtol, tag);
        if (g_failures > 10) {
          return;
        }
      }
    }
  }
}

void test_disabled_fallback() {
  enzo::graph::set_runtime_enabled(0);
  SynthBatch b;
  b.build(Real(0.01), false, 0, 0, 0, false);
  const auto req = make_request(b, Real(0.01));
  std::int32_t err = -1;
  check_true(!enzo::graph::try_execute_ppm_graph(req, 0, err),
             "try_execute_ppm_graph must return false when runtime disabled");
}

void test_live_gpu_ppm_parity() {
  enzo::graph::set_runtime_enabled(1);
  auto *be = enzo::graph::active_backend();
  if (be == nullptr || !be->is_available()) {
    std::printf("SKIP live GPU PPM graph tests (no active GPU graph backend in this run)\n");
    return;
  }
  std::printf("Running live 3D PPM_DE GPU graph parity tests on backend: %s\n", be->name());
  enzo::graph::invalidate_ppm_graph_cache();
  enzo::graph::get_ppm_graph_cache_stats(true);

  const Real dt0 = Real(0.012);
  const Real dt1 = Real(0.006);

  // Test 1: Multi-grid 3D clean sweep parity across all 3 cyclic permutations (ixyz = 0, 1, 2)
  //         plus Step 2 cached GraphExecHandle replay with dynamic dt_override = dt1.
  SynthBatch gpu_b;
  SynthBatch cpu_b;
  gpu_b.build(dt0, false, 0, 0, 0, true);
  cpu_b.build(dt0, false, 0, 0, 0, false);

  for (int ixyz = 0; ixyz < 3; ++ixyz) {
    const auto req = make_request(gpu_b, dt0);
    std::int32_t gpu_err = -1;
    check_true(enzo::graph::try_execute_ppm_graph(req, ixyz, gpu_err),
               "try_execute_ppm_graph succeeded for cyclic sweep");
    check_true(gpu_err == 0, "GPU PPM graph returned zero err_flag");
    const std::int32_t cpu_err = run_cpu_reference(cpu_b, ixyz, dt0);
    check_true(cpu_err == 0, "CPU PPM reference returned zero err_flag");
  }
  gpu_b.download_gpu();
  compare_batches(gpu_b, cpu_b, "PPM clean 3-cycle parity");

  auto st1 = enzo::graph::get_ppm_graph_cache_stats(false);
  check_true(st1.misses == 1 && st1.hits == 2 && st1.launches == 3,
             "3 cyclic sweeps on same topology hit cache (1 miss, 2 hits, 3 launches)");

  // Step 2: Replay cached exec[0] with changed dt1 (must hit cache with 0 new misses!).
  {
    const auto req = make_request(gpu_b, dt1);
    std::int32_t gpu_err = -1;
    check_true(enzo::graph::try_execute_ppm_graph(req, 0, gpu_err),
               "Cached replay with dynamic dt_override succeeded");
    check_true(gpu_err == 0, "Cached replay returned zero err_flag");
    check_true(run_cpu_reference(cpu_b, 0, dt1) == 0, "CPU ref step with dt1 succeeded");
    gpu_b.download_gpu();
    compare_batches(gpu_b, cpu_b, "PPM dynamic dt_override cached replay parity");

    auto st2 = enzo::graph::get_ppm_graph_cache_stats(false);
    check_true(st2.misses == 1 && st2.hits == 3 && st2.launches == 4,
               "Dynamic dt replay hit cached GraphExecHandle with zero rebuild");
  }

  // Test 2: CW84 flattening (3) + diffusion (1) + device-gated Stage 3b HLL fallback.
  {
    SynthBatch fb_gpu;
    SynthBatch fb_cpu;
    const Real dt_fb = Real(0.015);
    fb_gpu.build(dt_fb, true, 3, 1, 1, true);
    fb_cpu.build(dt_fb, true, 3, 1, 1, false);
    const auto req = make_request(fb_gpu, dt_fb);
    std::int32_t gpu_err = -1;
    check_true(enzo::graph::try_execute_ppm_graph(req, 0, gpu_err),
               "GPU PPM graph with CW84 flattening/diffusion + Stage 3b fallback succeeded");
    check_true(gpu_err == 0, "Fallback test GPU err_flag == 0");
    check_true(run_cpu_reference(fb_cpu, 0, dt_fb) == 0, "Fallback test CPU err_flag == 0");
    fb_gpu.download_gpu();
    compare_batches(fb_gpu, fb_cpu, "PPM CW84 + Stage 3b HLL fallback parity");
    auto st_fb = enzo::graph::get_ppm_graph_cache_stats(false);
    check_true(st_fb.fallback_triggers > 0, "Stage 3b device-gated HLL fallback triggered on GPU");
    std::printf("  Stage 3b fallback triggers observed on GPU: %llu\n",
                static_cast<unsigned long long>(st_fb.fallback_triggers));
  }

  enzo::graph::invalidate_ppm_graph_cache();
}

}  // namespace

int main() {
  enzo::target::initialize_device_runtime(0);
  test_disabled_fallback();
  test_live_gpu_ppm_parity();
  enzo::graph::shutdown_backend();
  if (g_failures > 0) {
    std::fprintf(stderr, "test_ppm_gpu_graph_parity: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("PASS: test_ppm_gpu_graph_parity\n");
  return 0;
}
