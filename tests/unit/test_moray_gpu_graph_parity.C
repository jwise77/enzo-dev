/***********************************************************************
/
/  UNIT TEST: PHASE 4 STAR-EVENT BAILOUT & MORAY RT GPU WAVEFRONT GRAPH
/
/  PURPOSE:
/    Verifies Phase 4 deliverables on CPU and live GPU (Intel Iris Xe /
/    NVIDIA CUDA):
/      1. Phase 4A `SubtreeStarBailout.h`: accurate earliest stellar death
/         timestamp scanning across passive stars, immediate bailout on
/         accretion/feedback/elapsed lifetime, and level filtering.
/      2. Phase 4B `MorayWavefrontGraph`: live GPU multi-hop ping-pong
/         HI-only ray marching with 1->4 HEALPix adaptive splitting
/         (12 -> 48 -> 192 rays completely inside ONE GPU graph launch
/         with zero per-hop host sync), matching CPU `MorayWalkSingleRayHIOnly`
/         photoionization (`kph0`) and photoheating (`gamma`) rates!
/      3. Exact `kMorayBailoutNeedGrid` lazy slab miss deferral & clean
/         resumption after host provides the slab, plus `kMorayBailoutCapacity`
/         headroom protection before queue overflow.
/
************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "graph/DeviceMorayState.h"
#include "graph/GpuGraphBackend.h"
#include "graph/MorayWavefrontGraph.h"
#include "graph/SubtreeStarBailout.h"
#include "rt/MorayDeviceKernels.h"
#include "gpu_graph_test_stubs.h"

namespace {

int g_failures = 0;

void check_true(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void check_close(double got, double ref, double atol, double rtol, const char *label) {
  const double diff = std::abs(got - ref);
  const double scale = std::max(std::abs(ref), 1.0);
  if (!(diff <= atol + rtol * scale)) {
    std::fprintf(stderr, "FAIL: %s: got %.9g expected %.9g (diff=%.3e)\n", label, got, ref, diff);
    ++g_failures;
  }
}

struct MockStarNode {
  MockStarNode *NextStar = nullptr;
  int level = 0;
  int type = 0;
  int fb = 0;
  int nacc = 0;
  Real dmass = Real(0.0);
  Coord birth = Coord(0.0);
  Real life = Real(0.0);

  int GetLevelValue() const noexcept { return level; }
  int GetTypeValue() const noexcept { return type; }
  int GetFeedbackFlagValue() const noexcept { return fb; }
  int GetNumAccretions() const noexcept { return nacc; }
  Real GetDeltaMassValue() const noexcept { return dmass; }
  Coord GetBirthTimeValue() const noexcept { return birth; }
  Real GetLifetimeValue() const noexcept { return life; }
};

void test_phase4a_star_bailout_scanner() {
  using namespace enzo::graph;

  // 1. Passive stars on level 4: earliest death time is 10.0 + 2.5 = 12.5.
  //    Stars on level 3 or unborn/deleted are ignored.
  const StarEventDescriptor desc[] = {
      {3, Coord(1.0), Real(0.5), 1, 1, Real(1.0), true, false},    // wrong level
      {4, Coord(9.0), Real(5.0), 0, 0, Real(0.0), true, false},    // dies at 14.0
      {4, Coord(10.0), Real(2.5), 0, 0, Real(0.0), true, false},   // dies at 12.5 (earliest!)
      {4, Coord(10.0), Real(0.1), 0, 0, Real(0.0), false, false},  // unborn -> ignored
      {4, Coord(10.0), Real(0.1), 0, 0, Real(0.0), true, true},    // deleted -> ignored
  };
  const StarEventSummary s1 = compute_level_star_bailout(desc, 5, /*target_level=*/4, Coord(11.0));
  check_true(s1.active_star_count == 2 && s1.accretion_active == 0,
             "passive stars on L4 stay host-free");
  check_close(static_cast<double>(s1.min_next_event_time), 12.5, 1e-6, 1e-6,
              "earliest star death timestamp == 12.5");

  // 2. Accreting star on level 4 triggers immediate accretion_active = 1.
  MockStarNode n2{nullptr, 4, 2, 0, 1, Real(0.0), Coord(10.0), Real(5.0)};
  MockStarNode n1{&n2, 4, 2, 0, 0, Real(0.0), Coord(10.0), Real(3.0)};
  const StarEventSummary s2 = compute_level_star_bailout_from_list(&n1, 4, Coord(11.0));
  check_true(s2.active_star_count == 2 && s2.accretion_active == 1,
             "accreting star linked list triggers immediate accretion_active=1");
  check_close(static_cast<double>(s2.min_next_event_time), 11.0, 1e-6, 1e-6,
              "accreting star clamps min_next_event_time to current_time");

  std::printf("  [PASS] Phase 4A SubtreeStarBailout passive timestamp & accretion checks\n");

  // 3. C8 regression: MorayStepParams default rp_unit_denom must be 1.0 (never 0.0).
  const enzo_rt::MorayStepParams def_prm{};
  check_close(static_cast<double>(def_prm.rp_unit_denom), 1.0, 1e-12, 1e-12,
              "MorayStepParams::rp_unit_denom default == 1.0");

  // 4. C4 regression: DevicePhotonQueue::grow_and_repack_full_capacity preserves live rays
  //    both when expanding compact upload layout and when growing slab capacity.
  {
    constexpr std::size_t kLive = 300;
    enzo_rt::DevicePhotonQueue dq;
    dq.ensure_capacity(1024);
    // Simulate upload_from_host compact layout (capacity=1024, layout=ComputeLayout(kLive)).
    dq.layout = enzo_rt::DevicePhotonQueue::ComputeLayout(kLive);
    dq.d_view = enzo_rt::DevicePhotonQueue::BindView(dq.d_slab, dq.layout);
    dq.size = kLive;
    std::vector<Real> h_ph(kLive);
    std::vector<Coord> h_rad(kLive);
    std::vector<std::int64_t> h_ipix(kLive);
    std::vector<std::int32_t> h_gfid(kLive);
    for (std::size_t i = 0; i < kLive; ++i) {
      h_ph[i] = static_cast<Real>(1000.0 + static_cast<double>(i));
      h_rad[i] = static_cast<Coord>(0.01 * static_cast<double>(i + 1));
      h_ipix[i] = static_cast<std::int64_t>(i);
      h_gfid[i] = static_cast<std::int32_t>(i % 7);
    }
    if (dq.host_backed_slab) {
      std::memcpy(dq.d_view.Photons, h_ph.data(), kLive * sizeof(Real));
      std::memcpy(dq.d_view.Radius, h_rad.data(), kLive * sizeof(Coord));
      std::memcpy(dq.d_view.ipix, h_ipix.data(), kLive * sizeof(std::int64_t));
      std::memcpy(dq.d_view.GridFlatID, h_gfid.data(), kLive * sizeof(std::int32_t));
    } else {
      enzo::device_pool::memcpy_h2d(dq.d_view.Photons, h_ph.data(), kLive * sizeof(Real));
      enzo::device_pool::memcpy_h2d(dq.d_view.Radius, h_rad.data(), kLive * sizeof(Coord));
      enzo::device_pool::memcpy_h2d(dq.d_view.ipix, h_ipix.data(), kLive * sizeof(std::int64_t));
      enzo::device_pool::memcpy_h2d(dq.d_view.GridFlatID, h_gfid.data(),
                                    kLive * sizeof(std::int32_t));
    }
    check_true(!dq.is_full_capacity_layout(), "compact upload is not full-capacity layout");
    dq.grow_and_repack_full_capacity(1024, kLive);  // Repack without growing capacity
    check_true(dq.is_full_capacity_layout() && dq.capacity >= 1024,
               "repack produces full-capacity layout");
    dq.grow_and_repack_full_capacity(2048, kLive);  // Grow capacity and preserve live rays
    check_true(dq.is_full_capacity_layout() && dq.capacity >= 2048,
               "grow_and_repack expands capacity to >= 2048");
    std::vector<Real> out_ph(kLive, Real(0));
    std::vector<Coord> out_rad(kLive, Coord(0));
    std::vector<std::int64_t> out_ipix(kLive, -1);
    std::vector<std::int32_t> out_gfid(kLive, -1);
    if (dq.host_backed_slab) {
      std::memcpy(out_ph.data(), dq.d_view.Photons, kLive * sizeof(Real));
      std::memcpy(out_rad.data(), dq.d_view.Radius, kLive * sizeof(Coord));
      std::memcpy(out_ipix.data(), dq.d_view.ipix, kLive * sizeof(std::int64_t));
      std::memcpy(out_gfid.data(), dq.d_view.GridFlatID, kLive * sizeof(std::int32_t));
    } else {
      enzo::device_pool::memcpy_d2h(out_ph.data(), dq.d_view.Photons, kLive * sizeof(Real));
      enzo::device_pool::memcpy_d2h(out_rad.data(), dq.d_view.Radius, kLive * sizeof(Coord));
      enzo::device_pool::memcpy_d2h(out_ipix.data(), dq.d_view.ipix, kLive * sizeof(std::int64_t));
      enzo::device_pool::memcpy_d2h(out_gfid.data(), dq.d_view.GridFlatID,
                                    kLive * sizeof(std::int32_t));
    }
    for (std::size_t i = 0; i < kLive; ++i) {
      check_close(static_cast<double>(out_ph[i]), static_cast<double>(h_ph[i]), 1e-6, 1e-6,
                  "grow_and_repack Photons preserved");
      check_close(static_cast<double>(out_rad[i]), static_cast<double>(h_rad[i]), 1e-6, 1e-6,
                  "grow_and_repack Radius preserved");
      check_true(out_ipix[i] == h_ipix[i] && out_gfid[i] == h_gfid[i],
                 "grow_and_repack ipix & GridFlatID preserved");
    }
    dq.release();
  }

  // 5. C4 regression: MorayGraphKey detects any PhotonSoAView column or block-count change.
  {
    Real dummy_p = Real(0);
    Coord dummy_r0 = Coord(0), dummy_r1 = Coord(0);
    MorayGraphKey k1{};
    k1.q0_view.Photons = &dummy_p;
    k1.q0_view.Radius = &dummy_r0;
    k1.cuda_while_blocks = 256;
    MorayGraphKey k2 = k1;
    check_true(k1 == k2, "identical MorayGraphKey compares equal");
    k2.q0_view.Radius = &dummy_r1;
    check_true(!(k1 == k2), "MorayGraphKey detects secondary column pointer change");
    k2.q0_view.Radius = &dummy_r0;
    k2.cuda_while_blocks = 128;
    check_true(!(k1 == k2), "MorayGraphKey detects cuda_while_blocks change");
  }
}

// Standalone host helper populating minimal HealpixRayTableDeviceView arrays on host/GPU
// (avoids linking RadiativeTransferRayTables.C).
struct TestRayTableData {
  std::vector<enzo_rt::CachedRayDir> entries;
  std::vector<std::size_t> level_offset;
  std::vector<double> omega;
  std::vector<double> dtheta;
  std::vector<Coord> split_unit_factor;

  void build(Real rays_per_cell) {
    level_offset.resize(enzo_rt::kMaxCachedHealpixLevel + 1, 0);
    std::size_t off = 0;
    for (int l = 0; l <= enzo_rt::kMaxCachedHealpixLevel; ++l) {
      level_offset[static_cast<std::size_t>(l)] = off;
      off += static_cast<std::size_t>(enzo_rt::HealpixNpix(l));
    }
    entries.resize(off);
    omega.resize(enzo_rt::kMaxHealpixLevel + 1);
    dtheta.resize(enzo_rt::kMaxHealpixLevel + 1);
    split_unit_factor.resize(enzo_rt::kMaxHealpixLevel + 1);

    const double kPi = 3.14159265358979323846;
    for (int l = 0; l <= enzo_rt::kMaxHealpixLevel; ++l) {
      const double om = (4.0 * kPi) / static_cast<double>(enzo_rt::HealpixNpix(l));
      omega[static_cast<std::size_t>(l)] = om;
      dtheta[static_cast<std::size_t>(l)] = std::sqrt(om);
      // Standard Moray split criterion: R_split = dx * sqrt(3 / (pi * rpc) * Npix / 12)
      const double f = std::sqrt(static_cast<double>(enzo_rt::HealpixNpix(l)) /
                                 (4.0 * kPi * static_cast<double>(rays_per_cell)));
      split_unit_factor[static_cast<std::size_t>(l)] = static_cast<Coord>(f);
    }

    for (int l = 0; l <= enzo_rt::kMaxCachedHealpixLevel; ++l) {
      const std::int64_t nside = enzo_rt::HealpixNside(l);
      const std::int64_t npix = enzo_rt::HealpixNpix(l);
      const std::size_t base = level_offset[static_cast<std::size_t>(l)];
      for (std::int64_t p = 0; p < npix; ++p) {
        const auto v = enzo_rt::Pix2VecNest64Inline(nside, p);
        enzo_rt::CachedRayDir e{};
        e.dir_vec[0] = v.x;
        e.dir_vec[1] = v.y;
        e.dir_vec[2] = v.z;
        for (int d = 0; d < 3; ++d) {
          std::int8_t sgn = 0;
          enzo_rt::ClassifyRayAxis(static_cast<Coord>(e.dir_vec[d]), e.inv_u[d], sgn);
          e.dir[d] = sgn;
        }
        e.dir[3] = 0;
        entries[base + static_cast<std::size_t>(p)] = e;
      }
    }
  }
};

struct HostPhotonQueue {
  std::vector<Real> Photons, Energy, ColumnDensity, SourcePositionDiff;
  std::vector<Coord> Radius, SourcePositionX, SourcePositionY, SourcePositionZ;
  std::vector<Coord> EmissionTimeInterval, EmissionTime, CurrentTime;
  std::vector<std::int64_t> ipix;
  std::vector<std::int32_t> level, Type, SuperSourceID, GridFlatID;
  std::vector<double> CrossSection;

  void resize(std::size_t cap) {
    Photons.assign(cap, Real(0));
    Radius.assign(cap, Coord(0));
    SourcePositionX.assign(cap, Coord(0));
    SourcePositionY.assign(cap, Coord(0));
    SourcePositionZ.assign(cap, Coord(0));
    ipix.assign(cap, 0);
    level.assign(cap, 0);
    Type.assign(cap, 0);
    Energy.assign(cap, Real(0));
    CrossSection.assign(cap, 0.0);
    ColumnDensity.assign(cap, Real(0));
    SourcePositionDiff.assign(cap, Real(0));
    EmissionTimeInterval.assign(cap, Coord(0));
    EmissionTime.assign(cap, Coord(0));
    CurrentTime.assign(cap, Coord(0));
    SuperSourceID.assign(cap, -1);
    GridFlatID.assign(cap, 0);
  }

  PhotonSoAView view() noexcept {
    PhotonSoAView v{};
    v.Photons = Photons.data();
    v.Radius = Radius.data();
    v.SourcePositionX = SourcePositionX.data();
    v.SourcePositionY = SourcePositionY.data();
    v.SourcePositionZ = SourcePositionZ.data();
    v.ipix = ipix.data();
    v.level = level.data();
    v.Type = Type.data();
    v.Energy = Energy.data();
    v.CrossSection = CrossSection.data();
    v.ColumnDensity = ColumnDensity.data();
    v.SourcePositionDiff = SourcePositionDiff.data();
    v.EmissionTimeInterval = EmissionTimeInterval.data();
    v.EmissionTime = EmissionTime.data();
    v.CurrentTime = CurrentTime.data();
    v.SuperSourceID = SuperSourceID.data();
    v.GridFlatID = GridFlatID.data();
    return v;
  }

  void upload_to_device(enzo_rt::DevicePhotonQueue &dq, std::size_t count) const {
    auto cp = [&](void *dst, const void *src, std::size_t bytes) {
      enzo::device_pool::memcpy_h2d(dst, src, bytes, 0, enzo::target::FieldGroupIndex::kCount);
    };
    cp(dq.d_view.Photons, Photons.data(), count * sizeof(Real));
    cp(dq.d_view.Radius, Radius.data(), count * sizeof(Coord));
    cp(dq.d_view.SourcePositionX, SourcePositionX.data(), count * sizeof(Coord));
    cp(dq.d_view.SourcePositionY, SourcePositionY.data(), count * sizeof(Coord));
    cp(dq.d_view.SourcePositionZ, SourcePositionZ.data(), count * sizeof(Coord));
    cp(dq.d_view.ipix, ipix.data(), count * sizeof(std::int64_t));
    cp(dq.d_view.level, level.data(), count * sizeof(std::int32_t));
    cp(dq.d_view.Type, Type.data(), count * sizeof(std::int32_t));
    cp(dq.d_view.Energy, Energy.data(), count * sizeof(Real));
    cp(dq.d_view.CrossSection, CrossSection.data(), count * sizeof(double));
    cp(dq.d_view.ColumnDensity, ColumnDensity.data(), count * sizeof(Real));
    cp(dq.d_view.SourcePositionDiff, SourcePositionDiff.data(), count * sizeof(Real));
    cp(dq.d_view.EmissionTimeInterval, EmissionTimeInterval.data(), count * sizeof(Coord));
    cp(dq.d_view.EmissionTime, EmissionTime.data(), count * sizeof(Coord));
    cp(dq.d_view.CurrentTime, CurrentTime.data(), count * sizeof(Coord));
    cp(dq.d_view.SuperSourceID, SuperSourceID.data(), count * sizeof(std::int32_t));
    cp(dq.d_view.GridFlatID, GridFlatID.data(), count * sizeof(std::int32_t));
  }
};

void test_phase4b_moray_gpu_wavefront_graph() {
  using namespace enzo::graph;

  // Build uniform 8^3 HI box [0, 1]^3 (with 0 ghost cells for crisp indexing).
  constexpr int kN = 8;
  constexpr int kSz = kN * kN * kN;
  constexpr int kNf = 4;  // [0]=HI, [1]=kph0, [2]=gamma, [3]=ray_seg
  const std::size_t stride =
      enzo::target::align_up_elements(static_cast<std::size_t>(kSz), sizeof(Real));
  const std::size_t b_bytes = static_cast<std::size_t>(kNf) * stride * sizeof(Real);

  TestRayTableData rtd;
  rtd.build(
      /*rays_per_cell=*/Real(3.0));  // Triggers 1->4 HEALPix splits as rays travel across box!

  std::vector<Real> h_baryon_init(static_cast<std::size_t>(kNf) * stride, Real(0.0));
  for (int c = 0; c < kSz; ++c) {
    h_baryon_init[0 * stride + static_cast<std::size_t>(c)] = Real(1.0);  // Uniform HI density = 1
  }

  // Emit 12 level-0 HEALPix rays from box center (0.5, 0.5, 0.5).
  constexpr std::size_t kQCap = 16384;
  constexpr std::size_t kInitRays = 12;
  HostPhotonQueue init_q;
  init_q.resize(kQCap);
  const double kSigmaHI = 6.3e-18;
  for (std::size_t r = 0; r < kInitRays; ++r) {
    init_q.Photons[r] = Real(1.0e5);
    init_q.Radius[r] = Coord(1.0e-4);
    init_q.SourcePositionX[r] = Coord(0.5);
    init_q.SourcePositionY[r] = Coord(0.5);
    init_q.SourcePositionZ[r] = Coord(0.5);
    init_q.ipix[r] = static_cast<std::int64_t>(r);
    init_q.level[r] = 0;
    init_q.Type[r] = enzo_rt::kPhotonHI;
    init_q.Energy[r] = Real(20.0);  // 20 eV (> 13.6 eV -> non-zero photoheating!)
    init_q.CrossSection[r] = kSigmaHI;
    init_q.ColumnDensity[r] = Real(0.0);
    init_q.SourcePositionDiff[r] = Real(0.0);
    init_q.EmissionTimeInterval[r] = Coord(0.1);
    init_q.EmissionTime[r] = Coord(0.0);
    init_q.CurrentTime[r] = Coord(0.0);
    init_q.SuperSourceID[r] = -1;
    init_q.GridFlatID[r] = 0;
  }

  auto make_step_params = [&](const enzo_rt::HealpixRayTableDeviceView &rtv) {
    enzo_rt::MorayStepParams prm{};
    prm.LengthUnits =
        Real(1.0e17);  // tau across 1 cell (dx=0.125) ~ 1 * 0.125 * 6.3e-18 * 1e17 = 0.079
    prm.DensityUnits = Real(1.0);
    prm.VelocityUnits = Real(1.0);
    prm.LightSpeed = Real(10.0);
    prm.c_inv = Real(0.1);
    prm.ConvertToProperNumberDensity = Real(1.0);
    prm.PhotonTime = Coord(0.0);
    prm.dtPhoton = Coord(0.1);
    prm.TransportEndTime = Coord(0.1);
    prm.WalkEndTime = Coord(0.1);
    prm.SplitWithinRadius = Coord(2.0);
    for (int d = 0; d < 3; ++d) {
      prm.DomainLeftEdge[d] = Coord(0.0);
      prm.DomainRightEdge[d] = Coord(1.0);
      prm.DomainWidth[d] = Real(1.0);
    }
    prm.total_grids = 1;
    prm.RadiativeTransferPeriodicBoundary = 0;
    prm.RadiativeTransferAdaptiveTimestep = 0;
    prm.RadiativeTransferHydrogenOnly = 1;
    prm.geo_correction = 1;
    prm.ray_table = rtv;
    return prm;
  };

  auto make_grid_ctx = [&](Real *slab_ptr) {
    enzo_rt::RTDeviceGridCtx ctx{};
    ctx.level = 0;
    ctx.grid_num = 0;
    ctx.proc = 0;
    ctx.parent_fid = -1;
    ctx.size = kSz;
    for (int d = 0; d < 3; ++d) {
      ctx.GridDimension[d] = kN;
      ctx.GridStartIndex[d] = 0;
      ctx.GridEndIndex[d] = kN - 1;
      ctx.GridLeftEdge[d] = Coord(0.0);
      ctx.GridRightEdge[d] = Coord(1.0);
      ctx.dx[d] = Coord(1.0) / Coord(kN);
      ctx.inv_dx[d] = Coord(kN);
      ctx.dxhalf[d] = Coord(0.5) / Coord(kN);
    }
    ctx.offset[0] = 1;
    ctx.offset[1] = kN;
    ctx.offset[2] = kN * kN;
    ctx.dx0 = Real(1.0) / Real(kN);
    ctx.dxhalf0 = Real(0.5) / Real(kN);
    ctx.Volume_inv = Coord(kN * kN * kN);
    ctx.Area_inv = Coord(kN * kN);
    ctx.MinimumPhotonFlux = Real(1.0e-12);
    ctx.field_stride = static_cast<std::int64_t>(stride);
    ctx.d_baryon_slab = slab_ptr;
    ctx.f_hi = 0;
    ctx.f_kph0 = 1;
    ctx.f_gamma = 2;
    ctx.f_ray_seg = 3;
    ctx.is_local = 1;
    ctx.valid = 1;
    ctx.periodic_allowed = 0;
    ctx.all_self_marker = enzo_rt::kSubgridMarkerAllSelf;
    return ctx;
  };

  // --- 1. Compute exact CPU reference using single-source MorayWalkSingleRayHIOnly ---
  std::vector<Real> ref_baryon = h_baryon_init;
  enzo_rt::HealpixRayTableDeviceView h_rtv{};
  h_rtv.entries = rtd.entries.data();
  h_rtv.level_offset = rtd.level_offset.data();
  h_rtv.omega = rtd.omega.data();
  h_rtv.dtheta = rtd.dtheta.data();
  h_rtv.split_unit_factor = rtd.split_unit_factor.data();
  const enzo_rt::MorayStepParams ref_prm = make_step_params(h_rtv);
  const enzo_rt::RTDeviceGridCtx ref_ctx = make_grid_ctx(ref_baryon.data());

  HostPhotonQueue rq0 = init_q, rq1, rrem, rfin;
  rq1.resize(kQCap);
  rrem.resize(kQCap);
  rfin.resize(kQCap);
  std::int32_t ref_cnt[enzo_rt::kNumCounters] = {0, 0, 0, 0, 0, 0};
  std::uint8_t ref_touched[1] = {0};
  std::uint8_t ref_need[1] = {0};
  unsigned long long ref_rseg[1] = {0};
  std::int32_t ref_active = static_cast<std::int32_t>(kInitRays);
  int ref_hops = 0;
  int ref_parity = 0;
  while (ref_active > 0 && ref_hops < 32) {
    ref_cnt[enzo_rt::kCntNext] = 0;
    const PhotonSoAConstView cur_cv =
        enzo_rt::make_const_view((ref_parity == 0) ? rq0.view() : rq1.view());
    const PhotonSoAView nxt_v = (ref_parity == 0) ? rq1.view() : rq0.view();
    for (std::int32_t ri = 0; ri < ref_active; ++ri) {
      enzo_rt::MorayWalkSingleRayHIOnly(
          &ref_prm, &ref_ctx, ri, cur_cv, nxt_v, static_cast<std::int32_t>(kQCap), rrem.view(),
          static_cast<std::int32_t>(kQCap), rfin.view(), static_cast<std::int32_t>(kQCap), ref_cnt,
          ref_touched, ref_need, ref_rseg);
    }
    ++ref_hops;
    ref_parity ^= 1;
    ref_active = ref_cnt[enzo_rt::kCntNext];
  }
  check_true(ref_hops >= 2, "CPU reference executed multi-hop 1->4 HEALPix splits");
  check_true(ref_cnt[enzo_rt::kCntErr] == 0, "CPU reference had zero errors");

  double ref_kph_sum = 0.0, ref_gam_sum = 0.0;
  for (int c = 0; c < kSz; ++c) {
    ref_kph_sum += static_cast<double>(ref_baryon[1 * stride + static_cast<std::size_t>(c)]);
    ref_gam_sum += static_cast<double>(ref_baryon[2 * stride + static_cast<std::size_t>(c)]);
  }
  check_true(ref_kph_sum > 0.0 && ref_gam_sum > 0.0,
             "CPU reference deposited positive kph & gamma");

  // --- 2. Execute LIVE GPU multi-hop MorayWavefrontGraph ---
  set_runtime_enabled(1);
  auto *be = active_backend();
  if (be == nullptr || !be->is_available()) {
    std::printf(
        "  [SKIP] GPU graph backend unavailable on this run (CPU ref verified: hops=%d, "
        "kph_sum=%.6e)\n",
        ref_hops, ref_kph_sum);
    return;
  }

  MorayWavefrontGraph mgraph;
  check_true(mgraph.init(be), "MorayWavefrontGraph::init succeeded");

  Real *d_baryon = static_cast<Real *>(enzo::device_pool::alloc_device_slab(b_bytes));
  enzo::device_pool::memcpy_h2d(d_baryon, h_baryon_init.data(), b_bytes, 0,
                                enzo::target::FieldGroupIndex::kBaryons);

  enzo_rt::DevicePhotonQueue dq0, dq1, drem, dfin;
  dq0.ensure_capacity(kQCap);
  dq1.ensure_capacity(kQCap);
  drem.ensure_capacity(kQCap);
  dfin.ensure_capacity(kQCap);
  dq0.rebind_full_capacity();
  dq1.rebind_full_capacity();
  drem.rebind_full_capacity();
  dfin.rebind_full_capacity();

  // Upload initial 12 rays into dq0.
  init_q.upload_to_device(dq0, kInitRays);

  enzo::staging::StagingPack pack;
  const auto sl_ent = pack.reserve(rtd.entries);
  const auto sl_off = pack.reserve(rtd.level_offset);
  const auto sl_om = pack.reserve(rtd.omega);
  const auto sl_dt = pack.reserve(rtd.dtheta);
  const auto sl_sf = pack.reserve(rtd.split_unit_factor);
  const auto sl_prm = pack.reserve<enzo_rt::MorayStepParams>(1);
  const auto sl_ctx = pack.reserve<enzo_rt::RTDeviceGridCtx>(1);
  const auto sl_touch = pack.reserve<std::uint8_t>(1);
  const auto sl_need = pack.reserve<std::uint8_t>(1);
  const auto sl_rseg = pack.reserve<unsigned long long>(1);
  pack.allocate();

  pack.copy_in(sl_ent, rtd.entries);
  pack.copy_in(sl_off, rtd.level_offset);
  pack.copy_in(sl_om, rtd.omega);
  pack.copy_in(sl_dt, rtd.dtheta);
  pack.copy_in(sl_sf, rtd.split_unit_factor);
  pack.zero_in(sl_touch);
  pack.zero_in(sl_need);
  pack.zero_in(sl_rseg);

  enzo_rt::HealpixRayTableDeviceView d_rtv{};
  d_rtv.entries = pack.device_ptr(sl_ent);
  d_rtv.level_offset = pack.device_ptr(sl_off);
  d_rtv.omega = pack.device_ptr(sl_om);
  d_rtv.dtheta = pack.device_ptr(sl_dt);
  d_rtv.split_unit_factor = pack.device_ptr(sl_sf);
  const enzo_rt::MorayStepParams d_prm_h = make_step_params(d_rtv);
  const enzo_rt::RTDeviceGridCtx d_ctx_h = make_grid_ctx(d_baryon);
  pack.copy_in_scalar(sl_prm, d_prm_h);
  pack.copy_in_scalar(sl_ctx, d_ctx_h);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  MorayGraphLaunchConfig cfg{};
  cfg.d_prm = pack.device_ptr(sl_prm);
  cfg.d_grid_ctx = pack.device_ptr(sl_ctx);
  cfg.q0_view = dq0.d_view;
  cfg.q1_view = dq1.d_view;
  cfg.remote_view = drem.d_view;
  cfg.finished_view = dfin.d_view;
  cfg.d_grid_touched = pack.device_ptr(sl_touch);
  cfg.d_need_grid = pack.device_ptr(sl_need);
  cfg.d_grid_ray_segments = pack.device_ptr(sl_rseg);
  cfg.burst_hops = 16;

  DeviceMorayState st{};
  st.parity = 0;
  st.n_active = static_cast<std::int32_t>(kInitRays);
  st.max_hops = 32;
  st.q_cap = static_cast<std::int32_t>(kQCap);
  st.remote_cap = static_cast<std::int32_t>(kQCap);
  st.finished_cap = static_cast<std::int32_t>(kQCap);
  st.paused_cap = static_cast<std::int32_t>(kQCap);

  const MorayGraphRunResult gr = mgraph.run_hi_only_hops(cfg, st, /*max_launches=*/4);
  check_true(gr.ok, "MorayWavefrontGraph::run_hi_only_hops succeeded");
  check_true((gr.bailout_mask & kMorayBailoutDone) != 0u,
             "Moray graph finished all multi-hop splits with kMorayBailoutDone");
  check_true(gr.graph_launches == 1, "entire multi-hop wavefront ran in ONE GPU graph launch");
  check_true(gr.hops_executed == ref_hops, "GPU hop count matches CPU reference exactly");
  check_true(st.counters[enzo_rt::kCntErr] == 0, "GPU wavefront had zero errors");

  // Compare every cell's photoionization & photoheating rates against CPU reference!
  std::vector<Real> gpu_baryon(static_cast<std::size_t>(kNf) * stride, Real(0.0));
  enzo::device_pool::memcpy_d2h(gpu_baryon.data(), d_baryon, b_bytes, 0,
                                enzo::target::FieldGroupIndex::kBaryons);
  double max_rel_kph = 0.0, max_rel_gam = 0.0, gpu_kph_sum = 0.0;
  for (int c = 0; c < kSz; ++c) {
    const double rk = static_cast<double>(ref_baryon[1 * stride + static_cast<std::size_t>(c)]);
    const double gk = static_cast<double>(gpu_baryon[1 * stride + static_cast<std::size_t>(c)]);
    const double rg = static_cast<double>(ref_baryon[2 * stride + static_cast<std::size_t>(c)]);
    const double gg = static_cast<double>(gpu_baryon[2 * stride + static_cast<std::size_t>(c)]);
    gpu_kph_sum += gk;
    const double ek = std::abs(gk - rk) / std::max(std::abs(rk), 1.0);
    const double eg = std::abs(gg - rg) / std::max(std::abs(rg), 1.0);
    max_rel_kph = std::max(max_rel_kph, ek);
    max_rel_gam = std::max(max_rel_gam, eg);
  }
  const double tol = (sizeof(Real) == 4) ? 1e-4 : 1e-11;
  check_true(max_rel_kph <= tol, "GPU kphHI matches CPU reference cell-by-cell");
  check_true(max_rel_gam <= tol, "GPU gamma photoheating matches CPU reference cell-by-cell");
  check_close(gpu_kph_sum, ref_kph_sum, 1e-2, tol, "total photoionization integral matches");

  const unsigned long long gpu_rseg =
      pack.download_scalar(sl_rseg, 0, enzo::target::FieldGroupIndex::kCount);
  check_true(gpu_rseg == ref_rseg[0], "GPU total DDA ray-segment count matches CPU exactly");

  std::printf(
      "  [PASS] Live GPU Moray multi-hop graph: launches=%d hops=%d rseg=%llu "
      "max_rel_kph=%.2e max_rel_gam=%.2e\n",
      gr.graph_launches, gr.hops_executed, gpu_rseg, max_rel_kph, max_rel_gam);

  // --- 3. Test exact kMorayBailoutNeedGrid lazy slab miss & zero-rebuild resumption ---
  {
    enzo_rt::RTDeviceGridCtx null_ctx = d_ctx_h;
    null_ctx.d_baryon_slab = nullptr;
    pack.copy_in_scalar(sl_ctx, null_ctx);
    pack.zero_in(sl_need);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    // Re-upload 12 rays into dq0.
    init_q.upload_to_device(dq0, kInitRays);

    DeviceMorayState st_ng{};
    st_ng.parity = 0;
    st_ng.n_active = static_cast<std::int32_t>(kInitRays);
    st_ng.max_hops = 32;
    st_ng.q_cap = static_cast<std::int32_t>(kQCap);
    st_ng.remote_cap = static_cast<std::int32_t>(kQCap);
    st_ng.finished_cap = static_cast<std::int32_t>(kQCap);
    st_ng.paused_cap = static_cast<std::int32_t>(kQCap);

    const MorayGraphRunResult r1 = mgraph.run_hi_only_hops(cfg, st_ng, /*max_launches=*/4);
    check_true(r1.ok && (r1.bailout_mask & kMorayBailoutNeedGrid) != 0u,
               "missing baryon slab triggers exact kMorayBailoutNeedGrid");
    check_true(st_ng.n_active == static_cast<std::int32_t>(kInitRays),
               "all 12 rays preserved in swapped active queue across NeedGrid bailout");

    // Host provides baryon slab, clears d_need_grid, and immediately resumes on the SAME graph!
    enzo::device_pool::memcpy_h2d(d_baryon, h_baryon_init.data(), b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    pack.copy_in_scalar(sl_ctx, d_ctx_h);
    pack.zero_in(sl_need);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    const MorayGraphRunResult r2 = mgraph.run_hi_only_hops(cfg, st_ng, /*max_launches=*/4);
    check_true(r2.ok && (r2.bailout_mask & kMorayBailoutDone) != 0u,
               "resumed Moray graph completed cleanly after NeedGrid service");
    check_true(r2.hops_executed == ref_hops, "resumed Moray graph ran exact remaining hops");

    std::printf("  [PASS] Live GPU Moray kMorayBailoutNeedGrid + zero-rebuild resume\n");
  }

  // --- 4. Test exact kMorayBailoutCapacity headroom protection ---
  {
    DeviceMorayState st_cap{};
    st_cap.parity = 0;
    st_cap.n_active = 12;
    st_cap.q_cap = 32;  // 4 * 12 = 48 > 32 -> must bail out BEFORE writing out of bounds!
    st_cap.remote_cap = static_cast<std::int32_t>(kQCap);
    st_cap.finished_cap = static_cast<std::int32_t>(kQCap);
    st_cap.paused_cap = static_cast<std::int32_t>(kQCap);
    const MorayGraphRunResult rc = mgraph.run_hi_only_hops(cfg, st_cap, /*max_launches=*/1);
    check_true(rc.ok && (rc.bailout_mask & kMorayBailoutCapacity) != 0u && rc.hops_executed == 0,
               "insufficient 1->4 headroom triggers exact kMorayBailoutCapacity with 0 hops");

    // Hop-0 aux headroom check (remote_cap / finished_cap / paused_cap).
    DeviceMorayState st_aux{};
    st_aux.parity = 0;
    st_aux.n_active = 12;
    st_aux.max_hops = 32;
    st_aux.q_cap = static_cast<std::int32_t>(kQCap);
    st_aux.remote_cap = 20;
    st_aux.counters[enzo_rt::kCntRemote] = 15;  // 15 + 12 > 20 -> must bail out before hop 0!
    const MorayGraphRunResult ra = mgraph.run_hi_only_hops(cfg, st_aux, /*max_launches=*/1);
    check_true(ra.ok && (ra.bailout_mask & kMorayBailoutCapacity) != 0u && ra.hops_executed == 0,
               "insufficient hop-0 aux headroom triggers kMorayBailoutCapacity with 0 hops");
    std::printf("  [PASS] Live GPU Moray kMorayBailoutCapacity headroom protection\n");
  }

  // --- 5. Multi-species ionizing (HI + HeI + HeII) GPU wavefront parity check ---
  {
    constexpr int kNfIon =
        8;  // [0]=HI, [1]=HeI, [2]=HeII, [3]=kph0, [4]=kph1, [5]=kph2, [6]=gam, [7]=rseg
    const std::size_t ion_bytes = static_cast<std::size_t>(kNfIon) * stride * sizeof(Real);
    std::vector<Real> h_ion_init(static_cast<std::size_t>(kNfIon) * stride, Real(0.0));
    for (int c = 0; c < kSz; ++c) {
      h_ion_init[0 * stride + static_cast<std::size_t>(c)] = Real(0.76);
      h_ion_init[1 * stride + static_cast<std::size_t>(c)] = Real(0.20);
      h_ion_init[2 * stride + static_cast<std::size_t>(c)] = Real(0.04);
    }

    // 12 initial rays across all 12 level-0 pixels: 4 HI (20 eV), 4 HeI (35 eV), 4 HeII (65 eV).
    constexpr std::size_t kIonRays = 12;
    HostPhotonQueue ion_q;
    ion_q.resize(kQCap);
    for (std::size_t i = 0; i < kIonRays; ++i) {
      const int sp = static_cast<int>(i % 3);
      const Real en = (sp == 0) ? Real(20.0) : ((sp == 1) ? Real(35.0) : Real(65.0));
      ion_q.Photons[i] = Real(1.0e5);
      ion_q.Radius[i] = Coord(1.0e-4);
      ion_q.SourcePositionX[i] = Coord(0.5);
      ion_q.SourcePositionY[i] = Coord(0.5);
      ion_q.SourcePositionZ[i] = Coord(0.5);
      ion_q.ipix[i] = static_cast<std::int64_t>(i);
      ion_q.level[i] = 0;
      ion_q.Type[i] = sp;
      ion_q.Energy[i] = en;
      ion_q.CrossSection[i] = enzo_rt::FindCrossSectionInline(sp, en);
      ion_q.EmissionTimeInterval[i] = Coord(0.1);
      ion_q.CurrentTime[i] = Coord(0.0);
      ion_q.GridFlatID[i] = 0;
    }

    // CPU reference via single-source MorayWalkSingleRayIonizing<true, true>.
    std::vector<Real> ref_ion = h_ion_init;
    enzo_rt::RTDeviceGridCtx ref_ictx = d_ctx_h;
    ref_ictx.d_baryon_slab = ref_ion.data();
    ref_ictx.f_hi = 0;
    ref_ictx.f_hei = 1;
    ref_ictx.f_heii = 2;
    ref_ictx.f_kph0 = 3;
    ref_ictx.f_kph1 = 4;
    ref_ictx.f_kph2 = 5;
    ref_ictx.f_gamma = 6;
    ref_ictx.f_ray_seg = 7;

    enzo_rt::MorayStepParams ref_iprm = ref_prm;
    ref_iprm.RadiativeTransferHydrogenOnly = 0;
    ref_iprm.RadiativeTransferAdaptiveTimestep = 1;
    ref_iprm.ray_table.entries = rtd.entries.data();
    ref_iprm.ray_table.level_offset = rtd.level_offset.data();
    ref_iprm.ray_table.omega = rtd.omega.data();
    ref_iprm.ray_table.dtheta = rtd.dtheta.data();
    ref_iprm.ray_table.split_unit_factor = rtd.split_unit_factor.data();

    HostPhotonQueue rq0 = ion_q, rq1, rrem, rfin, rpau;
    rq1.resize(kQCap);
    rrem.resize(kQCap);
    rfin.resize(kQCap);
    rpau.resize(kQCap);
    std::int32_t r_act = static_cast<std::int32_t>(kIonRays);
    int ion_ref_hops = 0;
    unsigned long long ion_ref_rseg[1] = {0};
    std::uint8_t ion_rtouch[1] = {0}, ion_rneed[1] = {0};
    while (r_act > 0 && ion_ref_hops < 32) {
      std::int32_t r_cnt[enzo_rt::kNumCounters] = {0, 0, 0, 0, 0, 0};
      const PhotonSoAConstView cv = enzo_rt::make_const_view(rq0.view());
      const PhotonSoAView nv = rq1.view(), rv = rrem.view(), fv = rfin.view(), pv = rpau.view();
      for (std::int32_t ri = 0; ri < r_act; ++ri) {
        enzo_rt::MorayWalkSingleRayIonizing<true, true>(
            &ref_iprm, &ref_ictx, ri, cv, nv, static_cast<std::int32_t>(kQCap), rv, 0, fv, 0, pv,
            static_cast<std::int32_t>(kQCap), r_cnt, ion_rtouch, ion_rneed, ion_ref_rseg);
      }
      ++ion_ref_hops;
      std::swap(rq0, rq1);
      r_act = r_cnt[enzo_rt::kCntNext];
    }

    // Live GPU multi-species ionizing wavefront graph.
    Real *d_ion = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ion_bytes));
    enzo::device_pool::memcpy_h2d(d_ion, h_ion_init.data(), ion_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    enzo_rt::DevicePhotonQueue dpau;
    dpau.ensure_capacity(kQCap);
    dpau.rebind_full_capacity();
    dq0.rebind_full_capacity();
    dq1.rebind_full_capacity();
    ion_q.upload_to_device(dq0, kIonRays);

    enzo_rt::RTDeviceGridCtx d_ictx = ref_ictx;
    d_ictx.d_baryon_slab = d_ion;
    enzo_rt::MorayStepParams d_iprm = d_prm_h;
    d_iprm.RadiativeTransferHydrogenOnly = 0;
    d_iprm.RadiativeTransferAdaptiveTimestep = 1;
    pack.copy_in_scalar(sl_prm, d_iprm);
    pack.copy_in_scalar(sl_ctx, d_ictx);
    pack.zero_in(sl_touch);
    pack.zero_in(sl_need);
    pack.zero_in(sl_rseg);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    MorayGraphLaunchConfig icfg = cfg;
    icfg.paused_view = dpau.d_view;
    icfg.mode = MorayKernelMode::kIonizingSra;
    icfg.cuda_while_blocks = 0;

    DeviceMorayState ist{};
    ist.parity = 0;
    ist.n_active = static_cast<std::int32_t>(kIonRays);
    ist.max_hops = 32;
    ist.q_cap = static_cast<std::int32_t>(kQCap);
    ist.remote_cap = 0;
    ist.finished_cap = 0;
    ist.paused_cap = static_cast<std::int32_t>(kQCap);
    const MorayGraphRunResult igr = mgraph.run_wavefront_hops(icfg, ist, /*max_launches=*/8);
    check_true(igr.ok && (igr.bailout_mask & kMorayBailoutDone) != 0u,
               "multi-species ionizing Moray graph completed cleanly");
    check_true(igr.hops_executed == ion_ref_hops,
               "multi-species ionizing Moray graph ran exact hop count");

    std::vector<Real> gpu_ion(static_cast<std::size_t>(kNfIon) * stride, Real(0.0));
    enzo::device_pool::memcpy_d2h(gpu_ion.data(), d_ion, ion_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    double max_rel_k0 = 0.0, max_rel_k1 = 0.0, max_rel_k2 = 0.0, max_rel_g = 0.0;
    for (int c = 0; c < kSz; ++c) {
      auto err_at = [&](int f) {
        const double rv = static_cast<double>(ref_ion[f * stride + static_cast<std::size_t>(c)]);
        const double gv = static_cast<double>(gpu_ion[f * stride + static_cast<std::size_t>(c)]);
        return std::abs(gv - rv) / std::max(std::abs(rv), 1.0);
      };
      max_rel_k0 = std::max(max_rel_k0, err_at(3));
      max_rel_k1 = std::max(max_rel_k1, err_at(4));
      max_rel_k2 = std::max(max_rel_k2, err_at(5));
      max_rel_g = std::max(max_rel_g, err_at(6));
    }
    check_true(max_rel_k0 <= tol && max_rel_k1 <= tol && max_rel_k2 <= tol && max_rel_g <= tol,
               "multi-species HI/HeI/HeII/gamma match CPU reference");
    const unsigned long long ion_gpu_rseg =
        pack.download_scalar(sl_rseg, 0, enzo::target::FieldGroupIndex::kCount);
    check_true(ion_gpu_rseg == ion_ref_rseg[0],
               "multi-species ionizing GPU ray-segment count matches CPU exactly");
    std::printf(
        "  [PASS] Live GPU Moray multi-species (HI/HeI/HeII) graph: launches=%d hops=%d rseg=%llu "
        "(ref=%llu) max_rel=(%.2e,%.2e,%.2e,%.2e)\n",
        igr.graph_launches, igr.hops_executed, ion_gpu_rseg, ion_ref_rseg[0], max_rel_k0,
        max_rel_k1, max_rel_k2, max_rel_g);

    dpau.release();
    enzo::device_pool::free_device_slab(d_ion, ion_bytes);
  }

  mgraph.shutdown();
  dq0.release();
  dq1.release();
  drem.release();
  dfin.release();
  enzo::device_pool::free_device_slab(d_baryon, b_bytes);
}

}  // namespace

int main() {
  enzo::target::initialize_device_runtime(0);
  std::printf("=== Phase 4: Star-Event Bailout & Moray RT GPU Wavefront Graph Test ===\n");
  test_phase4a_star_bailout_scanner();
  test_phase4b_moray_gpu_wavefront_graph();
  enzo::graph::shutdown_backend();

  if (g_failures > 0) {
    std::fprintf(stderr, "FAILED with %d errors.\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("ALL PHASE 4 CHECKS PASSED.\n");
  return EXIT_SUCCESS;
}
