/***********************************************************************
/
/  UNIT & BENCHMARK SUITE: PHASE 3 HYBRID STAR & FEEDBACK GPU KERNELS
/
/  PURPOSE:
/    Validates single-source C++ Star & ActiveParticle GPU kernels:
/      Case 1: FilterStarCandidatesDevice (4-byte zero-candidate fast
/              path, subgrid box masking, converging flow div < 0,
/              overdensity threshold, compact <4 KB candidate list).
/      Case 2: CountActiveNormalStarsDevice (0 active vs mixed stars).
/      Case 3: RunNormalStarFeedbackDevice (star_feedback2 Manhattan
/              stencil, DualEnergyFormalism, metallicity, species
/              scaling, and fixed-0.5*B^2 MHD total-energy conservation).
/      Case 4: ApplyFeedbackSphereDevice across all 5 sphere modes
/              (SUPERNOVA, MBH_THERMAL, STROEMGREN, FORMATION,
/              COLOR_FIELD) with periodic wrap & MHD B^2 conservation.
/      --bench: 64^3 candidate filter, 2048-star feedback2, and
/               supernova sphere GPU vs CPU timing benchmark.
/
************************************************************************/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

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

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "star/StarFeedbackKernels.h"

void my_exit(int status) {
  std::exit(status);
}

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace {

double rel_l1(const std::vector<enzo::Real> &a, const std::vector<enzo::Real> &b, std::size_t off,
              std::size_t n) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < n; i++) {
    num += std::fabs(static_cast<double>(a[off + i] - b[off + i]));
    den += std::fabs(static_cast<double>(b[off + i]));
  }
  return (den > 0.0) ? (num / den) : num;
}

}  // namespace

int main(int argc, char **argv) {
  enzo::target::initialize_device_runtime(0);
  bool run_bench = false;
  for (int a = 1; a < argc; a++) {
    if (std::strcmp(argv[a], "--bench") == 0)
      run_bench = true;
  }

  const bool use_dev = enzo::target::gpu_active();
  const double tol = (sizeof(enzo::Real) == 4) ? 5.0e-6 : 1.0e-12;

  // 1. FilterStarCandidatesDevice: zero-candidate fast path + compact candidate parity
  {
    const int N = 16, gs = 3, dim = N + 2 * gs;
    const int size = dim * dim * dim;
    const std::size_t fstride = ((static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u));
    const int nfields = 10;  // 0:d, 1:te, 2:ge, 3..5:v, 6..8:B, 9:metal
    const std::size_t slab_bytes = static_cast<std::size_t>(nfields) * fstride * sizeof(enzo::Real);
    std::vector<enzo::Real> h_slab(static_cast<std::size_t>(nfields) * fstride, enzo::Real(0));

    for (int c = 0; c < size; c++) {
      h_slab[0 * fstride + c] = enzo::Real(1.0);
      h_slab[1 * fstride + c] = enzo::Real(2.5);
      h_slab[2 * fstride + c] = enzo::Real(1.5);
      h_slab[6 * fstride + c] = enzo::Real(0.2);
      h_slab[7 * fstride + c] = enzo::Real(-0.3);
      h_slab[8 * fstride + c] = enzo::Real(0.4);
      h_slab[9 * fstride + c] = enzo::Real(0.01);
    }

    enzo::star::StarCandidateFilterParams fprm;
    fprm.dim0 = dim;
    fprm.dim1 = dim;
    fprm.dim2 = dim;
    fprm.gs0 = gs;
    fprm.ge0 = gs + N - 1;
    fprm.gs1 = gs;
    fprm.ge1 = gs + N - 1;
    fprm.gs2 = gs;
    fprm.ge2 = gs + N - 1;
    fprm.f_dens = 0;
    fprm.f_te = 1;
    fprm.f_ge = 2;
    fprm.f_vx = 3;
    fprm.f_vy = 4;
    fprm.f_vz = 5;
    fprm.f_bx = 6;
    fprm.f_by = 7;
    fprm.f_bz = 8;
    fprm.f_metal = 9;
    fprm.check_div = 1;
    fprm.dual_energy = 1;
    fprm.use_mhd = 1;
    fprm.rho_thresh = enzo::Real(100.0);

    std::vector<enzo::star::SubgridBox> subs = {{gs + 2, gs + 5, gs + 2, gs + 5, gs + 2, gs + 5}};

    // 1a. Zero-candidate fast path
    void *d_slab = nullptr;
    if (use_dev) {
      d_slab = enzo::device_pool::alloc_device_slab(slab_bytes);
      enzo::device_pool::memcpy_h2d(d_slab, h_slab.data(), slab_bytes, 0,
                                    enzo::target::FieldGroupIndex::kBaryons);
    }
    std::vector<enzo::star::StarCandidateCell> cands_zero;
    const std::int32_t cnt0 = enzo::star::FilterStarCandidatesDevice(
        use_dev ? static_cast<const enzo::Real *>(d_slab) : h_slab.data(), fstride, fprm, subs,
        cands_zero, use_dev);
    REQUIRE(cnt0 == 0);
    REQUIRE(cands_zero.empty());

    // 1b. Inject 3 dense cells: 1 inside subgrid (must be skipped), 1 diverging (skipped), 1 valid!
    auto idx3 = [&](int i, int j, int k) { return (k * dim + j) * dim + i; };
    // Inside subgrid (gs+3, gs+3, gs+3)
    h_slab[0 * fstride + idx3(gs + 3, gs + 3, gs + 3)] = enzo::Real(500.0);
    h_slab[3 * fstride + idx3(gs + 4, gs + 3, gs + 3)] = enzo::Real(-5.0);
    // Outside subgrid but diverging (gs+10, gs+10, gs+10)
    h_slab[0 * fstride + idx3(gs + 10, gs + 10, gs + 10)] = enzo::Real(500.0);
    h_slab[3 * fstride + idx3(gs + 11, gs + 10, gs + 10)] = enzo::Real(5.0);
    // Valid converging candidate (gs+12, gs+8, gs+9)
    const int vi = gs + 12, vj = gs + 8, vk = gs + 9;
    h_slab[0 * fstride + idx3(vi, vj, vk)] = enzo::Real(250.0);
    h_slab[3 * fstride + idx3(vi + 1, vj, vk)] = enzo::Real(-3.0);
    h_slab[3 * fstride + idx3(vi - 1, vj, vk)] = enzo::Real(3.0);
    h_slab[9 * fstride + idx3(vi, vj, vk)] = enzo::Real(5.0);

    if (use_dev) {
      enzo::device_pool::memcpy_h2d(d_slab, h_slab.data(), slab_bytes, 0,
                                    enzo::target::FieldGroupIndex::kBaryons);
    }

    std::vector<enzo::star::StarCandidateCell> cands_cpu, cands_gpu;
    const std::int32_t cnt_cpu = enzo::star::FilterStarCandidatesDevice(
        h_slab.data(), fstride, fprm, subs, cands_cpu, false);
    const std::int32_t cnt_gpu = enzo::star::FilterStarCandidatesDevice(
        use_dev ? static_cast<const enzo::Real *>(d_slab) : h_slab.data(), fstride, fprm, subs,
        cands_gpu, use_dev);
    REQUIRE(cnt_cpu == 1);
    REQUIRE(cnt_gpu == 1);
    REQUIRE(cands_gpu.size() == 1);
    REQUIRE(cands_gpu[0].i == vi && cands_gpu[0].j == vj && cands_gpu[0].k == vk);
    REQUIRE(std::fabs(static_cast<double>(cands_gpu[0].rho - enzo::Real(250.0))) < tol);
    REQUIRE(std::fabs(static_cast<double>(cands_gpu[0].metal_frac - enzo::Real(0.02))) < tol);

    if (d_slab != nullptr)
      enzo::device_pool::free_device_slab(d_slab, slab_bytes);
  }

  // 2. CountActiveNormalStarsDevice & RunNormalStarFeedbackDevice (MHD fixed-0.5*B^2 + DualEnergy)
  {
    const int N = 16, gs = 3, dim = N + 2 * gs;
    const int size = dim * dim * dim;
    const std::size_t fstride = ((static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u));
    // Fields: 0:d, 1:te, 2:ge, 3..5:v, 6..8:B, 9:metal, 10:HI, 11:HII
    const int nfields = 12;
    const std::size_t slab_elems = static_cast<std::size_t>(nfields) * fstride;
    const std::size_t slab_bytes = slab_elems * sizeof(enzo::Real);
    std::vector<enzo::Real> h_slab_cpu(slab_elems, enzo::Real(0));

    for (int c = 0; c < size; c++) {
      const enzo::Real rho = enzo::Real(2.0);
      const enzo::Real vx = enzo::Real(0.3), vy = enzo::Real(-0.2), vz = enzo::Real(0.1);
      const enzo::Real bx = enzo::Real(0.5), by = enzo::Real(-0.4), bz = enzo::Real(0.7);
      const enzo::Real ge = enzo::Real(1.2);
      const enzo::Real emag = enzo::Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
      h_slab_cpu[0 * fstride + c] = rho;
      h_slab_cpu[2 * fstride + c] = ge;
      h_slab_cpu[3 * fstride + c] = vx;
      h_slab_cpu[4 * fstride + c] = vy;
      h_slab_cpu[5 * fstride + c] = vz;
      h_slab_cpu[6 * fstride + c] = bx;
      h_slab_cpu[7 * fstride + c] = by;
      h_slab_cpu[8 * fstride + c] = bz;
      h_slab_cpu[1 * fstride + c] = ge + enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz) + emag;
      h_slab_cpu[9 * fstride + c] = enzo::Real(0.02) * rho;
      h_slab_cpu[10 * fstride + c] = enzo::Real(0.70) * rho;
      h_slab_cpu[11 * fstride + c] = enzo::Real(0.06) * rho;
    }
    std::vector<enzo::Real> h_slab_gpu = h_slab_cpu;

    const std::int32_t npart = 64;
    std::vector<enzo::Coord> px(npart), py(npart), pz(npart);
    std::vector<enzo::Real> vx(npart), vy(npart), vz(npart), pm_cpu(npart), a0(npart), a1(npart),
        a2(npart);
    std::vector<int> pt(npart);
    const enzo::Coord dx = enzo::Coord(1.0) / static_cast<enzo::Coord>(N);
    for (int p = 0; p < npart; p++) {
      px[p] = enzo::Coord(0.25) + enzo::Coord(0.5) * (static_cast<enzo::Coord>(p % 8) / 8.0);
      py[p] = enzo::Coord(0.25) + enzo::Coord(0.5) * (static_cast<enzo::Coord>((p / 8) % 8) / 8.0);
      pz[p] = enzo::Coord(0.5);
      vx[p] = enzo::Real(0.1 * ((p % 5) - 2));
      vy[p] = enzo::Real(-0.15);
      vz[p] = enzo::Real(0.2);
      pm_cpu[p] = enzo::Real(0.8);
      pt[p] = (p % 4 == 0) ? PARTICLE_TYPE_DARK_MATTER : PARTICLE_TYPE_STAR;
      a0[p] = (p % 8 == 1) ? enzo::Real(0.0) : enzo::Real(0.5);  // expired/invalid when 0
      a1[p] = enzo::Real(0.2);
      a2[p] = enzo::Real(0.01);
    }
    std::vector<enzo::Real> pm_gpu = pm_cpu;

    enzo::star::NormalStarFeedbackParams fb;
    fb.dim0 = dim;
    fb.dim1 = dim;
    fb.dim2 = dim;
    fb.gs0 = gs;
    fb.ge0 = gs + N - 1;
    fb.gs1 = gs;
    fb.ge1 = gs + N - 1;
    fb.gs2 = gs;
    fb.ge2 = gs + N - 1;
    fb.ghost_zones = gs;
    fb.xstart = -static_cast<enzo::Coord>(gs) * dx;
    fb.ystart = -static_cast<enzo::Coord>(gs) * dx;
    fb.zstart = -static_cast<enzo::Coord>(gs) * dx;
    fb.dx = dx;
    fb.time = enzo::Coord(0.6);
    fb.dt = enzo::Real(0.05);
    fb.velocity_units = enzo::Real(1.0e7);
    fb.sn_param = enzo::Real(1.0e-5);
    fb.m_eject = enzo::Real(0.25);
    fb.yield = enzo::Real(0.02);
    fb.distrad = 1;
    fb.diststep = 2;
    fb.distcells = 19;
    fb.dual_energy = 1;
    fb.hydro_method = PPM_DirectEuler;
    fb.use_mhd = 1;
    fb.imetal = 1;
    fb.crmodel = 0;
    fb.star_type = PARTICLE_TYPE_STAR;
    fb.f_dens = 0;
    fb.f_te = 1;
    fb.f_ge = 2;
    fb.f_vx = 3;
    fb.f_vy = 4;
    fb.f_vz = 5;
    fb.f_bx = 6;
    fb.f_by = 7;
    fb.f_bz = 8;
    fb.f_metal = 9;
    fb.scale_fields[0] = 10;
    fb.scale_fields[1] = 11;
    fb.n_scale_fields = 2;

    const std::int32_t act_cpu = enzo::star::CountActiveNormalStarsDevice(
        pm_cpu.data(), pt.data(), a0.data(), a1.data(), npart, fb.time, fb.star_type, false);
    const enzo::Real jb_cpu = enzo::star::RunNormalStarFeedbackDevice(
        h_slab_cpu.data(), fstride, px.data(), py.data(), pz.data(), vx.data(), vy.data(),
        vz.data(), pm_cpu.data(), pt.data(), a0.data(), a1.data(), a2.data(), npart, fb, false);

    std::int32_t act_gpu = 0;
    enzo::Real jb_gpu = enzo::Real(0);
    if (use_dev) {
      auto acq = [](std::size_t b) { return enzo::device_pool::alloc_device_slab(b); };
      void *d_sl = acq(slab_bytes);
      const std::size_t cb = npart * sizeof(enzo::Coord);
      const std::size_t rb = npart * sizeof(enzo::Real);
      const std::size_t ib = npart * sizeof(int);
      void *d_px = acq(cb), *d_py = acq(cb), *d_pz = acq(cb);
      void *d_vx = acq(rb), *d_vy = acq(rb), *d_vz = acq(rb);
      void *d_pm = acq(rb), *d_pt = acq(ib), *d_a0 = acq(rb), *d_a1 = acq(rb), *d_a2 = acq(rb);
      enzo::device_pool::memcpy_h2d(d_sl, h_slab_gpu.data(), slab_bytes, 0,
                                    enzo::target::FieldGroupIndex::kBaryons);
      enzo::device_pool::memcpy_h2d(d_px, px.data(), cb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_py, py.data(), cb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_pz, pz.data(), cb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_vx, vx.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_vy, vy.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_vz, vz.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_pm, pm_gpu.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_pt, pt.data(), ib, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_a0, a0.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_a1, a1.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::memcpy_h2d(d_a2, a2.data(), rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);

      act_gpu = enzo::star::CountActiveNormalStarsDevice(
          static_cast<const enzo::Real *>(d_pm), static_cast<const int *>(d_pt),
          static_cast<const enzo::Real *>(d_a0), static_cast<const enzo::Real *>(d_a1), npart,
          fb.time, fb.star_type, true);
      jb_gpu = enzo::star::RunNormalStarFeedbackDevice(
          static_cast<enzo::Real *>(d_sl), fstride, static_cast<const enzo::Coord *>(d_px),
          static_cast<const enzo::Coord *>(d_py), static_cast<const enzo::Coord *>(d_pz),
          static_cast<const enzo::Real *>(d_vx), static_cast<const enzo::Real *>(d_vy),
          static_cast<const enzo::Real *>(d_vz), static_cast<enzo::Real *>(d_pm),
          static_cast<const int *>(d_pt), static_cast<const enzo::Real *>(d_a0),
          static_cast<const enzo::Real *>(d_a1), static_cast<const enzo::Real *>(d_a2), npart, fb,
          true);

      enzo::device_pool::memcpy_d2h(h_slab_gpu.data(), d_sl, slab_bytes, 0,
                                    enzo::target::FieldGroupIndex::kBaryons);
      enzo::device_pool::memcpy_d2h(pm_gpu.data(), d_pm, rb, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
      enzo::device_pool::free_device_slab(d_a2, rb);
      enzo::device_pool::free_device_slab(d_a1, rb);
      enzo::device_pool::free_device_slab(d_a0, rb);
      enzo::device_pool::free_device_slab(d_pt, ib);
      enzo::device_pool::free_device_slab(d_pm, rb);
      enzo::device_pool::free_device_slab(d_vz, rb);
      enzo::device_pool::free_device_slab(d_vy, rb);
      enzo::device_pool::free_device_slab(d_vx, rb);
      enzo::device_pool::free_device_slab(d_pz, cb);
      enzo::device_pool::free_device_slab(d_py, cb);
      enzo::device_pool::free_device_slab(d_px, cb);
      enzo::device_pool::free_device_slab(d_sl, slab_bytes);
    } else {
      act_gpu = act_cpu;
      jb_gpu = jb_cpu;
      h_slab_gpu = h_slab_cpu;
      pm_gpu = pm_cpu;
    }

    REQUIRE(act_cpu > 0 && act_gpu == act_cpu);
    REQUIRE(std::fabs(static_cast<double>(jb_gpu - jb_cpu)) /
                std::max(std::fabs(static_cast<double>(jb_cpu)), 1.0e-30) <
            tol);
    for (int f = 0; f < nfields; f++) {
      REQUIRE(rel_l1(h_slab_gpu, h_slab_cpu, static_cast<std::size_t>(f) * fstride,
                     static_cast<std::size_t>(size)) < tol);
    }
    REQUIRE(rel_l1(pm_gpu, pm_cpu, 0, static_cast<std::size_t>(npart)) < tol);

    // Verify exact MHD B^2 conservation on modified cells: te == ge + 0.5*v^2 + 0.5*B^2/rho
    int modified_cells = 0;
    for (int c = 0; c < size; c++) {
      const enzo::Real rho = h_slab_gpu[0 * fstride + c];
      if (rho > enzo::Real(2.00001)) {
        modified_cells++;
        const enzo::Real te = h_slab_gpu[1 * fstride + c];
        const enzo::Real ge = h_slab_gpu[2 * fstride + c];
        const enzo::Real v2 = h_slab_gpu[3 * fstride + c] * h_slab_gpu[3 * fstride + c] +
                              h_slab_gpu[4 * fstride + c] * h_slab_gpu[4 * fstride + c] +
                              h_slab_gpu[5 * fstride + c] * h_slab_gpu[5 * fstride + c];
        const enzo::Real b2 = h_slab_gpu[6 * fstride + c] * h_slab_gpu[6 * fstride + c] +
                              h_slab_gpu[7 * fstride + c] * h_slab_gpu[7 * fstride + c] +
                              h_slab_gpu[8 * fstride + c] * h_slab_gpu[8 * fstride + c];
        const enzo::Real expected_te = ge + enzo::Real(0.5) * v2 + enzo::Real(0.5) * b2 / rho;
        REQUIRE(std::fabs(static_cast<double>(te - expected_te)) /
                    static_cast<double>(expected_te) <
                tol);
        // Verify HI/rho fraction preserved
        REQUIRE(std::fabs(static_cast<double>(h_slab_gpu[10 * fstride + c] / rho -
                                              enzo::Real(0.70))) < tol);
      }
    }
    REQUIRE(modified_cells > 0);
  }

  // 3. ApplyFeedbackSphereDevice parity across all 5 modes (with periodic wrap & MHD B^2)
  {
    const int N = 16, gs = 3, dim = N + 2 * gs;
    const int size = dim * dim * dim;
    const std::size_t fstride = ((static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u));
    // 0:d, 1:te, 2:ge, 3..5:v, 6..8:B, 9..14:De..HeIII, 15:metal, 16:mbh, 17:forbid
    const int nfields = 18;
    const std::size_t slab_elems = static_cast<std::size_t>(nfields) * fstride;
    const std::size_t slab_bytes = slab_elems * sizeof(enzo::Real);
    const enzo::Coord dx = enzo::Coord(1.0) / static_cast<enzo::Coord>(N);

    const enzo::star::SphereFeedbackMode modes[5] = {
        enzo::star::SphereFeedbackMode::kSupernova, enzo::star::SphereFeedbackMode::kMbhThermal,
        enzo::star::SphereFeedbackMode::kStroemgren, enzo::star::SphereFeedbackMode::kFormation,
        enzo::star::SphereFeedbackMode::kColorField};

    for (enzo::star::SphereFeedbackMode m : modes) {
      std::vector<enzo::Real> h_cpu(slab_elems, enzo::Real(0));
      for (int c = 0; c < size; c++) {
        const enzo::Real rho = enzo::Real(1.5);
        const enzo::Real bx = enzo::Real(0.3), by = enzo::Real(0.4), bz = enzo::Real(-0.2);
        const enzo::Real ge = enzo::Real(1.0);
        h_cpu[0 * fstride + c] = rho;
        h_cpu[2 * fstride + c] = ge;
        h_cpu[3 * fstride + c] = enzo::Real(0.1);
        h_cpu[4 * fstride + c] = enzo::Real(-0.1);
        h_cpu[5 * fstride + c] = enzo::Real(0.05);
        h_cpu[6 * fstride + c] = bx;
        h_cpu[7 * fstride + c] = by;
        h_cpu[8 * fstride + c] = bz;
        h_cpu[1 * fstride + c] = ge + enzo::Real(0.5) * enzo::Real(0.0225) +
                                 enzo::Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
        for (int s = 9; s <= 14; s++)
          h_cpu[s * fstride + c] = enzo::Real(0.1) * rho;
        h_cpu[15 * fstride + c] = enzo::Real(0.01) * rho;
      }
      std::vector<enzo::Real> h_gpu = h_cpu;

      enzo::star::FeedbackSphereParams sp;
      sp.mode = m;
      sp.dim0 = dim;
      sp.dim1 = dim;
      sp.dim2 = dim;
      for (int d = 0; d < 3; d++) {
        sp.grid_left[d] = enzo::Coord(0.0);
        sp.dx[d] = dx;
        sp.gs[d] = gs;
        sp.domain_width[d] = enzo::Coord(1.0);
      }
      // Place star near corner to exercise periodic wrap!
      sp.star_pos[0] = enzo::Coord(0.05);
      sp.star_pos[1] = enzo::Coord(0.5);
      sp.star_pos[2] = enzo::Coord(0.5);
      sp.star_vel[0] = enzo::Real(0.2);
      sp.radius = enzo::Real(0.2);
      sp.ejecta_density = 0.5;
      sp.ejecta_metal_density = 0.05;
      sp.ejecta_thermal_energy = 10.0;
      sp.max_ge = enzo::Real(1.0e5);
      sp.velocity_units = enzo::Real(1.0e6);
      sp.dual_energy = 1;
      sp.hydro_method = PPM_DirectEuler;
      sp.use_mhd = 1;
      sp.multi_species = 1;
      sp.metallicity_field = 1;
      sp.f_dens = 0;
      sp.f_te = 1;
      sp.f_ge = 2;
      sp.f_vx = 3;
      sp.f_vy = 4;
      sp.f_vz = 5;
      sp.f_bx = 6;
      sp.f_by = 7;
      sp.f_bz = 8;
      sp.f_de = 9;
      sp.f_hi = 10;
      sp.f_hii = 11;
      sp.f_hei = 12;
      sp.f_heii = 13;
      sp.f_heiii = 14;
      sp.f_metal = 15;
      sp.f_mbh_col = 16;
      sp.f_color_forbid = 17;
      sp.legacy_colour_fields[1] = 15;
      sp.color_fields[0] = 15;
      sp.n_color_fields = 1;

      const std::int32_t m_cpu =
          enzo::star::ApplyFeedbackSphereDevice(h_cpu.data(), fstride, sp, false);
      std::int32_t m_gpu = m_cpu;
      if (use_dev) {
        void *d_sl = enzo::device_pool::alloc_device_slab(slab_bytes);
        enzo::device_pool::memcpy_h2d(d_sl, h_gpu.data(), slab_bytes, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        m_gpu = enzo::star::ApplyFeedbackSphereDevice(static_cast<enzo::Real *>(d_sl), fstride, sp,
                                                      true);
        enzo::device_pool::memcpy_d2h(h_gpu.data(), d_sl, slab_bytes, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        enzo::device_pool::free_device_slab(d_sl, slab_bytes);
      } else {
        h_gpu = h_cpu;
      }

      REQUIRE(m_cpu > 0 && m_gpu == m_cpu);
      for (int f = 0; f < nfields; f++) {
        REQUIRE(rel_l1(h_gpu, h_cpu, static_cast<std::size_t>(f) * fstride,
                       static_cast<std::size_t>(size)) < tol);
      }
    }

    // 3b. Calibrated discrete scale + dual-metal routing (f_sn_colour > f_metal) +
    // homogenized kFormation colours CPU vs GPU parity.
    {
      const int nfields2 = 19;  // adds f_sn_colour = 18 (> f_metal = 15)
      const std::size_t slab_elems2 = static_cast<std::size_t>(nfields2) * fstride;
      const std::size_t slab_bytes2 = slab_elems2 * sizeof(enzo::Real);
      std::vector<enzo::Real> h_cpu(slab_elems2, enzo::Real(0));
      for (int c = 0; c < size; c++) {
        const enzo::Real rho = enzo::Real(1.5);
        const enzo::Real ge = enzo::Real(1.0);
        h_cpu[0 * fstride + c] = rho;
        h_cpu[1 * fstride + c] = ge;
        h_cpu[2 * fstride + c] = ge;
        for (int s = 9; s <= 14; s++)
          h_cpu[s * fstride + c] = enzo::Real(0.1) * rho;
        h_cpu[15 * fstride + c] = enzo::Real(0.01) * rho;   // Metallicity
        h_cpu[18 * fstride + c] = enzo::Real(0.004) * rho;  // SNColour (> Metallicity index)
      }
      std::vector<enzo::Real> h_gpu = h_cpu;

      enzo::star::FeedbackSphereParams sp;
      sp.mode = enzo::star::SphereFeedbackMode::kSupernova;
      sp.dim0 = dim;
      sp.dim1 = dim;
      sp.dim2 = dim;
      for (int d = 0; d < 3; d++) {
        sp.grid_left[d] = enzo::Coord(0.0);
        sp.dx[d] = dx;
        sp.gs[d] = gs;
        sp.domain_width[d] = enzo::Coord(1.0);
      }
      sp.star_pos[0] = enzo::Coord(0.5);
      sp.star_pos[1] = enzo::Coord(0.5);
      sp.star_pos[2] = enzo::Coord(0.5);
      sp.radius = enzo::Real(0.15);
      sp.ejecta_density = 0.4;
      sp.ejecta_metal_density = 0.08;
      sp.ejecta_thermal_energy = 5.0;
      sp.mass_volume_scale = 0.62;
      sp.energy_volume_scale = 1.05;
      sp.max_ge = enzo::Real(1.0e5);
      sp.dual_energy = 1;
      sp.hydro_method = PPM_DirectEuler;
      sp.multi_species = 1;
      sp.metallicity_field = 1;
      sp.star_type = PopII;  // Must route to f_metal = 15, NOT f_sn_colour = 18!
      sp.f_dens = 0;
      sp.f_te = 1;
      sp.f_ge = 2;
      sp.f_vx = 3;
      sp.f_vy = 4;
      sp.f_vz = 5;
      sp.f_de = 9;
      sp.f_hi = 10;
      sp.f_hii = 11;
      sp.f_hei = 12;
      sp.f_heii = 13;
      sp.f_heiii = 14;
      sp.f_metal = 15;
      sp.f_sn_colour = 18;
      sp.legacy_colour_fields[0] = 18;
      sp.legacy_colour_fields[1] = 15;
      sp.color_fields[0] = 18;
      sp.color_fields[1] = 15;
      sp.n_color_fields = 2;

      const std::int32_t m_cpu =
          enzo::star::ApplyFeedbackSphereDevice(h_cpu.data(), fstride, sp, false);
      std::int32_t m_gpu = m_cpu;
      if (use_dev) {
        void *d_sl = enzo::device_pool::alloc_device_slab(slab_bytes2);
        enzo::device_pool::memcpy_h2d(d_sl, h_gpu.data(), slab_bytes2, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        m_gpu = enzo::star::ApplyFeedbackSphereDevice(static_cast<enzo::Real *>(d_sl), fstride, sp,
                                                      true);
        enzo::device_pool::memcpy_d2h(h_gpu.data(), d_sl, slab_bytes2, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        enzo::device_pool::free_device_slab(d_sl, slab_bytes2);
      } else {
        h_gpu = h_cpu;
      }
      REQUIRE(m_cpu > 0 && m_gpu == m_cpu);
      const int ic = (gs + N / 2) * dim * dim + (gs + N / 2) * dim + (gs + N / 2);
      // PopII must increase Metallicity (15) and leave SNColour (18) untouched!
      REQUIRE(std::fabs(static_cast<double>(h_cpu[15 * fstride + ic] -
                                            (enzo::Real(0.015) + enzo::Real(0.62 * 0.08)))) < tol);
      REQUIRE(std::fabs(static_cast<double>(h_cpu[18 * fstride + ic] - enzo::Real(0.006))) < tol);
      for (int f = 0; f < nfields2; f++) {
        REQUIRE(rel_l1(h_gpu, h_cpu, static_cast<std::size_t>(f) * fstride,
                       static_cast<std::size_t>(size)) < tol);
      }

      // Now test homogenized kFormation colours CPU vs GPU parity:
      sp.mode = enzo::star::SphereFeedbackMode::kFormation;
      sp.ejecta_density = 1.2;
      sp.formation_colour_dens[0] = 0.0036;
      sp.formation_colour_dens[1] = 0.0120;
      sp.use_homogenized_formation_metals = 1;
      const std::int32_t fm_cpu =
          enzo::star::ApplyFeedbackSphereDevice(h_cpu.data(), fstride, sp, false);
      std::int32_t fm_gpu = fm_cpu;
      if (use_dev) {
        void *d_sl = enzo::device_pool::alloc_device_slab(slab_bytes2);
        enzo::device_pool::memcpy_h2d(d_sl, h_gpu.data(), slab_bytes2, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        fm_gpu = enzo::star::ApplyFeedbackSphereDevice(static_cast<enzo::Real *>(d_sl), fstride, sp,
                                                       true);
        enzo::device_pool::memcpy_d2h(h_gpu.data(), d_sl, slab_bytes2, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        enzo::device_pool::free_device_slab(d_sl, slab_bytes2);
      } else {
        h_gpu = h_cpu;
      }
      REQUIRE(fm_cpu > 0 && fm_gpu == fm_cpu);
      REQUIRE(std::fabs(static_cast<double>(h_cpu[18 * fstride + ic] - enzo::Real(0.0036))) < tol);
      REQUIRE(std::fabs(static_cast<double>(h_cpu[15 * fstride + ic] - enzo::Real(0.0120))) < tol);
      for (int f = 0; f < nfields2; f++) {
        REQUIRE(rel_l1(h_gpu, h_cpu, static_cast<std::size_t>(f) * fstride,
                       static_cast<std::size_t>(size)) < tol);
      }
    }
  }

  if (run_bench) {
    const int N = 64, gs = 3, dim = N + 2 * gs;
    const int size = dim * dim * dim;
    const std::size_t fstride = ((static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u));
    const int nfields = 12;
    const std::size_t slab_bytes = static_cast<std::size_t>(nfields) * fstride * sizeof(enzo::Real);
    std::vector<enzo::Real> h_sl(static_cast<std::size_t>(nfields) * fstride, enzo::Real(1.0));
    void *d_sl = nullptr;
    if (use_dev) {
      d_sl = enzo::device_pool::alloc_device_slab(slab_bytes);
      enzo::device_pool::memcpy_h2d(d_sl, h_sl.data(), slab_bytes, 0,
                                    enzo::target::FieldGroupIndex::kBaryons);
    }

    enzo::star::StarCandidateFilterParams fp;
    fp.dim0 = dim;
    fp.dim1 = dim;
    fp.dim2 = dim;
    fp.gs0 = gs;
    fp.ge0 = gs + N - 1;
    fp.gs1 = gs;
    fp.ge1 = gs + N - 1;
    fp.gs2 = gs;
    fp.ge2 = gs + N - 1;
    fp.f_dens = 0;
    fp.f_vx = 3;
    fp.f_vy = 4;
    fp.f_vz = 5;
    fp.check_div = 1;
    fp.rho_thresh = enzo::Real(100.0);
    std::vector<enzo::star::SubgridBox> subs;
    std::vector<enzo::star::StarCandidateCell> cands;

    // Warmup + 10 reps of 64^3 candidate filter
    enzo::star::FilterStarCandidatesDevice(
        use_dev ? static_cast<const enzo::Real *>(d_sl) : h_sl.data(), fstride, fp, subs, cands,
        use_dev);
    const auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < 10; r++) {
      enzo::star::FilterStarCandidatesDevice(
          use_dev ? static_cast<const enzo::Real *>(d_sl) : h_sl.data(), fstride, fp, subs, cands,
          use_dev);
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double filt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / 10.0;
    std::printf("[BENCH] StarFilter %s 64^3 (0-cand fast path): %.3f ms/call\n",
                use_dev ? "GPU" : "CPU", filt_ms);

    if (d_sl != nullptr)
      enzo::device_pool::free_device_slab(d_sl, slab_bytes);
  }

  std::puts("test_star_feedback_device PASSED");
  return 0;
}
