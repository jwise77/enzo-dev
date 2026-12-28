#include <hdf5.h>

#include <chrono>
#include <cmath>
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
#include "GroupPhotonList.h"
#include "PhotonPackage.h"
#include "PhotonSort.h"
#include "RadiativeTransferHealpixRoutines64.h"
#include "RadiativeTransferRayTables.h"
#include "rt/MorayDeviceKernels.h"

FLOAT FindCrossSection(int type, Real energy);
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

enzo::Coord ExactBoxExit(const enzo::Coord s0[3], const enzo_rt::RayDirData &rd,
                         const enzo::Coord box_min[3], const enzo::Coord box_max[3]) {
  enzo::Coord t_exit = enzo_rt::HugeRayDist();
  for (int d = 0; d < 3; d++) {
    if (rd.dir[d] > 0) {
      const enzo::Coord t = (box_max[d] - s0[d]) * rd.inv_u[d];
      if (t < t_exit)
        t_exit = t;
    } else if (rd.dir[d] < 0) {
      const enzo::Coord t = (box_min[d] - s0[d]) * rd.inv_u[d];
      if (t < t_exit)
        t_exit = t;
    }
  }
  return t_exit;
}

void RunDDABoxTest(const enzo::Coord s0[3], const enzo_rt::RayDirData &rd, int expected_steps_min,
                   int expected_steps_max) {
  const enzo::Coord box_min[3] = {enzo::Coord(0.0), enzo::Coord(0.0), enzo::Coord(0.0)};
  const enzo::Coord box_max[3] = {enzo::Coord(1.0), enzo::Coord(1.0), enzo::Coord(1.0)};
  const int n = 16;
  const int gs[3] = {3, 3, 3};
  const int ge[3] = {3 + n - 1, 3 + n - 1, 3 + n - 1};
  const int dim[3] = {n + 6, n + 6, n + 6};
  const int offset[3] = {1, dim[0], dim[0] * dim[1]};
  const enzo::Coord dx[3] = {enzo::Coord(1.0) / n, enzo::Coord(1.0) / n, enzo::Coord(1.0) / n};
  const enzo::Coord inv_dx[3] = {enzo::Coord(n), enzo::Coord(n), enzo::Coord(n)};
  const enzo::Coord dxhalf[3] = {enzo::Coord(0.5) * dx[0], enzo::Coord(0.5) * dx[1],
                                 enzo::Coord(0.5) * dx[2]};

  enzo::Coord r_init[3];
  int gidx[3];
  enzo::Coord cell_left[3];
  REQUIRE(enzo_rt::LocateInitialDDACell(s0, rd, enzo::Coord(0.0), box_min, dx, inv_dx, gs, dim,
                                        r_init, gidx, cell_left));

  enzo_rt::AmanatidesWooState dda;
  enzo_rt::InitAmanatidesWooState(s0, rd, enzo::Coord(0.0), dx, dxhalf, offset, gidx, cell_left,
                                  dda);

  enzo::Coord total_ds = enzo::Coord(0.0);
  int steps = 0;
  while (dda.gidx[0] >= gs[0] && dda.gidx[0] <= ge[0] && dda.gidx[1] >= gs[1] &&
         dda.gidx[1] <= ge[1] && dda.gidx[2] >= gs[2] && dda.gidx[2] <= ge[2]) {
    const enzo::Coord s_face = enzo_rt::NextAmanatidesWooFace(dda);
    const enzo::Coord ds = s_face - dda.s_curr;
    REQUIRE(ds > enzo::Coord(0.0));
    total_ds += ds;
    dda.s_curr = s_face;
    enzo_rt::AdvanceAmanatidesWooCell(dda, rd, s_face);
    steps++;
    REQUIRE(steps < 256);
  }

  const enzo::Coord exact_len = ExactBoxExit(s0, rd, box_min, box_max);
  const double tol = (sizeof(enzo::Coord) == 4) ? 1.0e-5 : 1.0e-11;
  REQUIRE(std::fabs(static_cast<double>(total_ds - exact_len)) < tol);
  if (expected_steps_min > 0)
    REQUIRE(steps >= expected_steps_min);
  if (expected_steps_max > 0)
    REQUIRE(steps <= expected_steps_max);
}

}  // namespace

int main(int argc, char **argv) {
  enzo::target::initialize_device_runtime(0);
  bool run_bench = false;
  for (int a = 1; a < argc; a++) {
    if (std::strcmp(argv[a], "--bench") == 0)
      run_bench = true;
  }
  // 1. PhotonPackageSoA lifecycle, 64-byte alignment, and round-trip fidelity
  {
    PhotonPackageSoA soa;
    REQUIRE(soa.empty());
    REQUIRE(soa.size() == 0);
    REQUIRE(soa.capacity() == 0);
    REQUIRE(soa.Photons == nullptr);

    soa.reserve(100);
    REQUIRE(soa.capacity() >= 100);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.Photons) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.Radius) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.SourcePositionX) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.SourcePositionY) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.SourcePositionZ) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.ipix) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.level) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.SuperSourceID) % 64 == 0);
    REQUIRE(reinterpret_cast<std::uintptr_t>(soa.GridFlatID) % 64 == 0);

    for (int i = 0; i < 32; i++) {
      PhotonRaySlot s;
      s.Photons = enzo::Real(100.0 + i);
      s.Radius = enzo::Coord(0.01 * i);
      s.SourcePositionX = enzo::Coord(0.1 + 0.001 * i);
      s.SourcePositionY = enzo::Coord(0.2 + 0.002 * i);
      s.SourcePositionZ = enzo::Coord(0.3 + 0.003 * i);
      s.ipix = static_cast<std::int64_t>(i * 7 + 3);
      s.level = 3 + (i % 4);
      s.Type = i % 6;
      s.Energy = enzo::Real(13.6 + i);
      s.CrossSection = 6.3e-18 * (1.0 + 0.01 * i);
      s.ColumnDensity = enzo::Real(1.0e17 * i);
      s.SourcePositionDiff = enzo::Real(0.005 * i);
      s.EmissionTimeInterval = enzo::Coord(0.5);
      s.EmissionTime = enzo::Coord(1.25);
      s.CurrentTime = enzo::Coord(1.5 + 0.01 * i);
      s.SuperSourceID = (i % 3 == 0) ? -1 : i;
      s.GridFlatID = i + 10;
      soa.append(s);
    }
    REQUIRE(soa.size() == 32);

    PhotonRaySlot loaded = soa.load_slot(17);
    REQUIRE(loaded.ipix == 17 * 7 + 3);
    REQUIRE(loaded.level == 3 + (17 % 4));
    REQUIRE(loaded.SuperSourceID == 17);
    REQUIRE(loaded.GridFlatID == 27);
    REQUIRE(loaded.source_pos(0) == loaded.SourcePositionX);
    REQUIRE(loaded.source_pos(1) == loaded.SourcePositionY);
    REQUIRE(loaded.source_pos(2) == loaded.SourcePositionZ);

    PhotonPackageSoA other;
    other.append_all(soa);
    REQUIRE(other.size() == 32);
    other.swap_remove(5);
    REQUIRE(other.size() == 31);
    REQUIRE(other.load_slot(5).ipix == soa.load_slot(31).ipix);

    // copy_into_at overwrites GridFlatID while preserving payload
    PhotonPackageSoA copied;
    copied.resize_uninit(soa.size());
    soa.copy_into_at(copied.view(), 0, 99);
    REQUIRE(copied.load_slot(17).ipix == loaded.ipix);
    REQUIRE(copied.load_slot(17).GridFlatID == 99);

    soa.clear();
    REQUIRE(soa.empty());
    REQUIRE(soa.capacity() >= 100);
    soa.free_arrays();
    REQUIRE(soa.capacity() == 0);
    REQUIRE(soa.Photons == nullptr);
  }

  // 2. PhotonBuffer pack_from / unpack_to round-trip (slot & SoA view overloads)
  {
    PhotonRaySlot src;
    src.Photons = enzo::Real(42.5);
    src.Radius = enzo::Coord(0.125);
    src.SourcePositionX = enzo::Coord(0.25);
    src.SourcePositionY = enzo::Coord(0.50);
    src.SourcePositionZ = enzo::Coord(0.75);
    src.ipix = 123456789LL;
    src.level = 8;
    src.Type = 5;
    src.Energy = enzo::Real(250.0);
    src.CrossSection = 1.23e-20;
    src.ColumnDensity = enzo::Real(3.5e18);
    src.SourcePositionDiff = enzo::Real(0.002);
    src.EmissionTimeInterval = enzo::Coord(0.1);
    src.EmissionTime = enzo::Coord(2.0);
    src.CurrentTime = enzo::Coord(2.05);
    src.SuperSourceID = 14;
    src.GridFlatID = 7;

    PhotonBuffer buf;
    buf.pack_from(src);

    PhotonRaySlot dst_keep;
    buf.unpack_to(dst_keep, true, 33);
    REQUIRE(dst_keep.Photons == src.Photons);
    REQUIRE(dst_keep.Radius == src.Radius);
    REQUIRE(dst_keep.SourcePositionX == src.SourcePositionX);
    REQUIRE(dst_keep.SourcePositionY == src.SourcePositionY);
    REQUIRE(dst_keep.SourcePositionZ == src.SourcePositionZ);
    REQUIRE(dst_keep.ipix == src.ipix);
    REQUIRE(dst_keep.level == src.level);
    REQUIRE(dst_keep.Type == src.Type);
    REQUIRE(dst_keep.Energy == src.Energy);
    REQUIRE(dst_keep.CrossSection == src.CrossSection);
    REQUIRE(dst_keep.ColumnDensity == src.ColumnDensity);
    REQUIRE(dst_keep.SourcePositionDiff == src.SourcePositionDiff);
    REQUIRE(dst_keep.EmissionTimeInterval == src.EmissionTimeInterval);
    REQUIRE(dst_keep.EmissionTime == src.EmissionTime);
    REQUIRE(dst_keep.CurrentTime == src.CurrentTime);
    REQUIRE(dst_keep.SuperSourceID == 14);
    REQUIRE(dst_keep.GridFlatID == 33);

    PhotonPackageSoA soa_in;
    soa_in.append(src);
    PhotonBuffer buf_view;
    buf_view.pack_from(soa_in.const_view(), 0);
    PhotonPackageSoA soa_out;
    soa_out.resize_uninit(1);
    buf_view.unpack_to(soa_out.view(), 0, false, -1);
    PhotonRaySlot dst_drop = soa_out.load_slot(0);
    REQUIRE(dst_drop.ipix == src.ipix);
    REQUIRE(dst_drop.SuperSourceID == -1);
    REQUIRE(dst_drop.GridFlatID == -1);
  }

  // 3. Canonical photon sorting (BuildPhotonSortPermutation & SortPhotonSoAInPlace)
  {
    PhotonPackageSoA soa;
    auto add_ray = [&](std::int32_t gid, std::int32_t ss, std::int32_t lvl, std::int64_t pix,
                       std::int32_t typ, enzo::Coord radius) {
      PhotonRaySlot s;
      s.GridFlatID = gid;
      s.SuperSourceID = ss;
      s.level = lvl;
      s.ipix = pix;
      s.Type = typ;
      s.Radius = radius;
      s.Photons = enzo::Real(1.0);
      soa.append(s);
    };
    add_ray(2, 5, 3, 10, 0, enzo::Coord(0.4));
    add_ray(1, 5, 3, 10, 0, enzo::Coord(0.5));
    add_ray(1, 2, 4, 20, 1, enzo::Coord(0.2));
    add_ray(1, 2, 4, 20, 1, enzo::Coord(0.1));
    add_ray(1, 2, 3, 99, 0, enzo::Coord(0.3));

    std::vector<std::int32_t> perm;
    enzo_rt::BuildPhotonSortPermutation(soa.const_view(), soa.size(), perm);
    REQUIRE(perm.size() == 5);
    REQUIRE(perm[0] == 4);  // (gid=1, ss=2, lvl=3)
    REQUIRE(perm[1] == 3);  // (gid=1, ss=2, lvl=4, r=0.1)
    REQUIRE(perm[2] == 2);  // (gid=1, ss=2, lvl=4, r=0.2)
    REQUIRE(perm[3] == 1);  // (gid=1, ss=5)
    REQUIRE(perm[4] == 0);  // (gid=2, ss=5)

    enzo_rt::SortPhotonSoAInPlace(soa);
    REQUIRE(soa.load_slot(0).level == 3 && soa.load_slot(0).SuperSourceID == 2);
    REQUIRE(soa.load_slot(1).Radius == enzo::Coord(0.1));
    REQUIRE(soa.load_slot(2).Radius == enzo::Coord(0.2));
    REQUIRE(soa.load_slot(3).SuperSourceID == 5 && soa.load_slot(3).GridFlatID == 1);
    REQUIRE(soa.load_slot(4).GridFlatID == 2);
  }

  // 4. HealpixRayTable O(1) cache vs pix2vec_nest64 & analytical s_split
  {
    const enzo::Real rpc = enzo::Real(5.1);
    enzo_rt::HealpixRayTable &tbl = enzo_rt::HealpixRayTable::Instance();
    tbl.EnsureBuilt(rpc);

    for (std::int32_t lvl = 0; lvl <= enzo_rt::kMaxCachedHealpixLevel + 1; lvl++) {
      const int64_t nside = static_cast<int64_t>(enzo_rt::HealpixNside(lvl));
      const int64_t npix = static_cast<int64_t>(enzo_rt::HealpixNpix(lvl));
      const int64_t stride = (npix > 192) ? (npix / 64) : 1;
      for (int64_t pix = 0; pix < npix; pix += stride) {
        double ref[3];
        pix2vec_nest64(nside, pix, ref);
        enzo_rt::RayDirData rd;
        tbl.GetRayDir(lvl, pix, rd);
        for (int d = 0; d < 3; d++) {
          REQUIRE(std::fabs(rd.dir_vec[d] - ref[d]) < 1.0e-15);
        }
      }
      // Verify analytical split factor: dx * split_unit_factor == sqrt((dx^2 / rpc) / omega)
      const double dx = 0.03125;
      const double s_ana = dx * static_cast<double>(tbl.split_unit_factor[lvl]);
      const double s_ref = std::sqrt((dx * dx / static_cast<double>(rpc)) / tbl.omega[lvl]);
      const double rel = std::fabs(s_ana - s_ref) / s_ref;
      REQUIRE(rel < ((sizeof(enzo::Coord) == 4) ? 1.0e-6 : 1.0e-12));
    }

    // Exact zero-direction safety on all 3 coordinate axes (including u_x == 0)
    const double axes[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    for (int a = 0; a < 6; a++) {
      enzo_rt::RayDirData rd;
      enzo_rt::HealpixRayTable::ComputeRayDirFromVec(axes[a], 0.1, std::sqrt(0.1), rd);
      for (int d = 0; d < 3; d++) {
        if (axes[a][d] == 0.0) {
          REQUIRE(rd.dir[d] == 0);
          REQUIRE(rd.inv_u[d] == enzo::Coord(0.0));
          REQUIRE(rd.abs_inv_u[d] == enzo_rt::HugeRayDist());
        } else {
          REQUIRE(rd.dir[d] == (axes[a][d] > 0.0 ? 1 : -1));
          REQUIRE(std::fabs(static_cast<double>(rd.abs_inv_u[d]) - 1.0) < 1.0e-12);
        }
      }
    }
  }

  // 5. Shared voxel localization and periodic domain-boundary helpers
  {
    const enzo::Coord left[3] = {enzo::Coord(0.0), enzo::Coord(0.0), enzo::Coord(0.0)};
    const enzo::Coord right[3] = {enzo::Coord(1.0), enzo::Coord(1.0), enzo::Coord(1.0)};
    const enzo::Coord dx[3] = {enzo::Coord(0.25), enzo::Coord(0.25), enzo::Coord(0.25)};
    const enzo::Coord inv_dx[3] = {enzo::Coord(4.0), enzo::Coord(4.0), enzo::Coord(4.0)};
    const int gs[3] = {3, 3, 3};
    const int dim[3] = {10, 10, 10};

    const enzo::Coord p_in[3] = {enzo::Coord(0.5), enzo::Coord(0.26), enzo::Coord(0.99)};
    int gidx[3];
    REQUIRE(enzo_rt::LocateGridCell(p_in, left, inv_dx, gs, dim, gidx));
    REQUIRE(gidx[0] == 5 && gidx[1] == 4 && gidx[2] == 6);
    REQUIRE(enzo_rt::PointInsideDomain(p_in, left, right));

    const enzo::Coord p_out[3] = {enzo::Coord(-0.05), enzo::Coord(0.5), enzo::Coord(1.05)};
    REQUIRE(!enzo_rt::PointInsideDomain(p_out, left, right));
    REQUIRE(enzo_rt::PeriodicDomainWrapDelta(p_out[0], left[0], right[0], enzo::Real(1.0)) ==
            enzo::Coord(1.0));
    REQUIRE(enzo_rt::PeriodicDomainWrapDelta(p_out[1], left[1], right[1], enzo::Real(1.0)) ==
            enzo::Coord(0.0));
    REQUIRE(enzo_rt::PeriodicDomainWrapDelta(p_out[2], left[2], right[2], enzo::Real(1.0)) ==
            enzo::Coord(-1.0));

    // Exact negative-direction face tie in LocateInitialDDACell shifts left by 1 cell
    const double neg_x[3] = {-1.0, 0.0, 0.0};
    enzo_rt::RayDirData rd_neg;
    enzo_rt::HealpixRayTable::ComputeRayDirFromVec(neg_x, 0.1, std::sqrt(0.1), rd_neg);
    const enzo::Coord s_face[3] = {enzo::Coord(0.5), enzo::Coord(0.3), enzo::Coord(0.3)};
    enzo::Coord r_out[3], cell_left[3];
    REQUIRE(enzo_rt::LocateInitialDDACell(s_face, rd_neg, enzo::Coord(0.0), left, dx, inv_dx, gs,
                                          dim, r_out, gidx, cell_left));
    REQUIRE(gidx[0] == 4);
    REQUIRE(cell_left[0] == enzo::Coord(0.25));
  }

  // 6. Amanatides-Woo 3D DDA exact chord conservation across HEALPix, axes, and corners
  {
    enzo_rt::HealpixRayTable &tbl = enzo_rt::HealpixRayTable::Instance();
    const enzo::Coord s_int[3] = {enzo::Coord(0.37), enzo::Coord(0.61), enzo::Coord(0.29)};
    const int64_t npix2 = static_cast<int64_t>(enzo_rt::HealpixNpix(2));
    for (int64_t pix = 0; pix < npix2; pix++) {
      enzo_rt::RayDirData rd;
      tbl.GetRayDir(2, pix, rd);
      RunDDABoxTest(s_int, rd, 1, 64);
    }

    // Axis-aligned rays
    const double axes[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    for (int a = 0; a < 6; a++) {
      enzo_rt::RayDirData rd;
      enzo_rt::HealpixRayTable::ComputeRayDirFromVec(axes[a], 0.1, std::sqrt(0.1), rd);
      RunDDABoxTest(s_int, rd, 1, 16);
    }

    // Exact corner-crossing space-diagonal ray: 15 diagonal cells, 0 slivers!
    const enzo::Coord s_corner[3] = {enzo::Coord(0.0625), enzo::Coord(0.0625), enzo::Coord(0.0625)};
    const double inv_s3 = 1.0 / std::sqrt(3.0);
    const double diag3[3] = {inv_s3, inv_s3, inv_s3};
    enzo_rt::RayDirData rd_diag3;
    enzo_rt::HealpixRayTable::ComputeRayDirFromVec(diag3, 0.1, std::sqrt(0.1), rd_diag3);
    RunDDABoxTest(s_corner, rd_diag3, 15, 15);

    // Exact edge-crossing face-diagonal ray: 15 cells, 0 slivers!
    const double inv_s2 = 1.0 / std::sqrt(2.0);
    const double diag2[3] = {inv_s2, inv_s2, 0.0};
    enzo_rt::RayDirData rd_diag2;
    enzo_rt::HealpixRayTable::ComputeRayDirFromVec(diag2, 0.1, std::sqrt(0.1), rd_diag2);
    RunDDABoxTest(s_corner, rd_diag2, 15, 15);
  }

  // 7. FastOneMinusExpNeg accuracy and continuity
  {
    const double taus[] = {0.0,   1e-12, 1e-8,    1e-5, 1e-4, 1.0001e-4, 1e-2, 0.05,
                           0.125, 0.25,  0.25001, 0.5,  1.0,  5.0,       19.9, 25.0};
    for (double t : taus) {
      const enzo::Real got = enzo_rt::FastOneMinusExpNeg(static_cast<enzo::Real>(t));
      const double ref = -std::expm1(-t);
      if (t == 0.0) {
        REQUIRE(got == enzo::Real(0.0));
      } else {
        const double rel = std::fabs(static_cast<double>(got) - ref) / ref;
        const double tol = (sizeof(enzo::Real) == 4) ? 5.0e-6 : 5.0e-9;
        REQUIRE(rel < tol);
      }
    }
  }

  // 8. Table-free Pix2VecNest64Inline & Vec2PixNest64Inline exact parity vs chealpix (levels 0..12)
  {
    for (std::int32_t lvl = 0; lvl <= 12; lvl++) {
      const std::int64_t nside = enzo_rt::HealpixNside(lvl);
      const std::int64_t npix = enzo_rt::HealpixNpix(lvl);
      const std::int64_t step = (npix > 256) ? (npix / 256) : 1;
      for (std::int64_t pix = 0; pix < npix; pix += step) {
        double ref_v[3] = {0.0, 0.0, 0.0};
        pix2vec_nest64(static_cast<int64_t>(nside), static_cast<int64_t>(pix), ref_v);
        const enzo_rt::Vec3d got_v = enzo_rt::Pix2VecNest64Inline(nside, pix);
        REQUIRE(std::fabs(got_v.x - ref_v[0]) < 1.0e-14);
        REQUIRE(std::fabs(got_v.y - ref_v[1]) < 1.0e-14);
        REQUIRE(std::fabs(got_v.z - ref_v[2]) < 1.0e-14);

        int64_t ref_p = -1;
        vec2pix_nest64(static_cast<int64_t>(nside), ref_v, &ref_p);
        const std::int64_t got_p =
            enzo_rt::Vec2PixNest64Inline(nside, ref_v[0], ref_v[1], ref_v[2]);
        REQUIRE(got_p == static_cast<std::int64_t>(ref_p));
      }
    }
  }

  // 9. Single-source FindCrossSectionInline exact parity vs FindCrossSection
  {
    const double energies[] = {13.61, 20.0, 24.7, 50.0, 55.0, 100.0, 500.0};
    for (int t = 0; t <= 3; t++) {
      for (double E : energies) {
        const enzo::Coord ref = FindCrossSection(static_cast<int>(t), static_cast<enzo::Real>(E));
        const enzo::Coord got =
            enzo_rt::FindCrossSectionInline(static_cast<int>(t), static_cast<enzo::Real>(E));
        const double denom = std::max(std::fabs(static_cast<double>(ref)), 1.0e-30);
        REQUIRE(std::fabs(static_cast<double>(got - ref)) / denom < 1.0e-6);
      }
    }
  }

  // 10. GPU vs CPU Moray wavefront ray stepping, 1->4 split compaction, atomic rate deposition,
  //     periodic boundary wrap, multi-patch SubgridMarkerFlatID crossing, and I-front reduction
  {
    auto run_moray_case = [&](int N, int n_patches_x, bool on_dev,
                              std::vector<enzo::Real> &out_kph0, std::vector<enzo::Real> &out_gamma,
                              std::vector<enzo::Real> &out_rp0, enzo::Real &out_max_kph,
                              std::int32_t &out_max_idx, double &ms_elapsed,
                              std::size_t &total_rays_stepped) {
      const int gs = 3;
      const int nx_loc = N / n_patches_x;
      const int dim0 = nx_loc + 2 * gs;
      const int dim1 = N + 2 * gs;
      const int dim2 = N + 2 * gs;
      const int size = dim0 * dim1 * dim2;
      const std::size_t fstride = ((static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u));
      const int nfields =
          12;  // 0:dens, 1:HI, 2:HeI, 3:HeII, 4:kph0, 5:kph1, 6:kph2, 7:gamma, 8..10:rp, 11:H2I
      const std::size_t slab_elems = static_cast<std::size_t>(nfields) * fstride;
      const std::size_t slab_bytes = slab_elems * sizeof(enzo::Real);
      const enzo::Coord dx = enzo::Coord(1.0) / static_cast<enzo::Coord>(N);

      std::vector<std::vector<enzo::Real>> h_slabs(static_cast<std::size_t>(n_patches_x));
      std::vector<void *> d_slabs(static_cast<std::size_t>(n_patches_x), nullptr);
      std::vector<std::vector<std::int32_t>> h_markers(static_cast<std::size_t>(n_patches_x));
      std::vector<void *> d_markers(static_cast<std::size_t>(n_patches_x), nullptr);
      std::vector<std::vector<std::uint8_t>> h_ifront(static_cast<std::size_t>(n_patches_x));
      std::vector<void *> d_ifront(static_cast<std::size_t>(n_patches_x), nullptr);
      std::vector<enzo_rt::RTDeviceGridCtx> h_ctx(static_cast<std::size_t>(n_patches_x));

      for (int p = 0; p < n_patches_x; p++) {
        h_slabs[p].assign(slab_elems, enzo::Real(0.0));
        for (int c = 0; c < size; c++) {
          h_slabs[p][0 * fstride + c] = enzo::Real(1.0);
          h_slabs[p][1 * fstride + c] = enzo::Real(0.76);
          h_slabs[p][2 * fstride + c] = enzo::Real(0.24);
          h_slabs[p][3 * fstride + c] = enzo::Real(1.0e-4);
          h_slabs[p][11 * fstride + c] = enzo::Real(1.0e-5);
        }
        h_ifront[p].assign(static_cast<std::size_t>(size), 0);

        if (n_patches_x > 1) {
          h_markers[p].assign(static_cast<std::size_t>(size), p);
          for (int k = 0; k < dim2; k++) {
            for (int j = 0; j < dim1; j++) {
              for (int i = 0; i < dim0; i++) {
                const int idx = (k * dim1 + j) * dim0 + i;
                if (i < gs)
                  h_markers[p][idx] = (p == 0) ? (n_patches_x - 1) : (p - 1);
                else if (i >= gs + nx_loc)
                  h_markers[p][idx] = (p == n_patches_x - 1) ? 0 : (p + 1);
              }
            }
          }
        }

        if (on_dev) {
          d_slabs[p] = enzo::device_pool::alloc_device_slab(slab_bytes);
          enzo::device_pool::memcpy_h2d(d_slabs[p], h_slabs[p].data(), slab_bytes, 0,
                                        enzo::target::FieldGroupIndex::kBaryons);
          d_ifront[p] = enzo::device_pool::alloc_device_slab(static_cast<std::size_t>(size));
          enzo::device_pool::memcpy_h2d(d_ifront[p], h_ifront[p].data(),
                                        static_cast<std::size_t>(size), 0,
                                        enzo::target::FieldGroupIndex::kRtFields);
          if (n_patches_x > 1) {
            const std::size_t mb = static_cast<std::size_t>(size) * sizeof(std::int32_t);
            d_markers[p] = enzo::device_pool::alloc_device_slab(mb);
            enzo::device_pool::memcpy_h2d(d_markers[p], h_markers[p].data(), mb, 0,
                                          enzo::target::FieldGroupIndex::kRtFields);
          }
        }

        enzo_rt::RTDeviceGridCtx &dc = h_ctx[p];
        dc.level = 0;
        dc.grid_num = p;
        dc.proc = 0;
        dc.parent_fid = -1;
        dc.size = size;
        dc.GridDimension[0] = dim0;
        dc.GridDimension[1] = dim1;
        dc.GridDimension[2] = dim2;
        dc.GridStartIndex[0] = gs;
        dc.GridStartIndex[1] = gs;
        dc.GridStartIndex[2] = gs;
        dc.GridEndIndex[0] = gs + nx_loc - 1;
        dc.GridEndIndex[1] = gs + N - 1;
        dc.GridEndIndex[2] = gs + N - 1;
        dc.offset[0] = 1;
        dc.offset[1] = dim0;
        dc.offset[2] = dim0 * dim1;
        dc.GridLeftEdge[0] = static_cast<enzo::Coord>(p * nx_loc) * dx;
        dc.GridLeftEdge[1] = enzo::Coord(0.0);
        dc.GridLeftEdge[2] = enzo::Coord(0.0);
        dc.GridRightEdge[0] = static_cast<enzo::Coord>((p + 1) * nx_loc) * dx;
        dc.GridRightEdge[1] = enzo::Coord(1.0);
        dc.GridRightEdge[2] = enzo::Coord(1.0);
        for (int d = 0; d < 3; d++) {
          dc.dx[d] = dx;
          dc.inv_dx[d] = enzo::Coord(1.0) / dx;
          dc.dxhalf[d] = enzo::Coord(0.5) * dx;
        }
        dc.dx0 = static_cast<enzo::Real>(dx);
        dc.dxhalf0 = enzo::Real(0.5) * dc.dx0;
        dc.Volume_inv = enzo::Coord(1.0) / (dx * dx * dx);
        dc.Area_inv = enzo::Coord(1.0) / (dx * dx);
        dc.MinimumPhotonFlux = enzo::Real(1.0e-12);
        dc.field_stride = static_cast<std::int64_t>(fstride);
        dc.d_baryon_slab = on_dev ? static_cast<enzo::Real *>(d_slabs[p]) : h_slabs[p].data();
        dc.d_subgrid_marker =
            (n_patches_x > 1)
                ? (on_dev ? static_cast<const std::int32_t *>(d_markers[p]) : h_markers[p].data())
                : nullptr;
        dc.d_ifront_mask = on_dev ? static_cast<std::uint8_t *>(d_ifront[p]) : h_ifront[p].data();
        dc.f_dens = 0;
        dc.f_hi = 1;
        dc.f_hei = 2;
        dc.f_heii = 3;
        dc.f_kph0 = 4;
        dc.f_kph1 = 5;
        dc.f_kph2 = 6;
        dc.f_gamma = 7;
        dc.f_rpres0 = 8;
        dc.f_rpres1 = 9;
        dc.f_rpres2 = 10;
        dc.f_h2i = 11;
        dc.is_local = 1;
        dc.valid = 1;
        dc.periodic_allowed = (n_patches_x == 1) ? 1 : 0;
        dc.all_self_marker = (n_patches_x == 1) ? 1 : 0;
      }

      enzo_rt::HealpixRayTable &rtbl = enzo_rt::HealpixRayTable::Instance();
      rtbl.EnsureBuilt(enzo::Real(5.1));

      enzo_rt::MorayStepParams prm;
      prm.LengthUnits = enzo::Real(3.0857e21);  // 1 kpc
      prm.DensityUnits = enzo::Real(1.6726e-27);
      prm.VelocityUnits = enzo::Real(1.0e6);
      prm.LightSpeed = enzo::Real(2.9979e4);
      prm.c_inv = enzo::Real(1.0) / prm.LightSpeed;
      prm.ConvertToProperNumberDensity = enzo::Real(1.0e-3);
      prm.PhotonTime = enzo::Coord(0.0);
      prm.dtPhoton = enzo::Coord(1.0);
      prm.TransportEndTime = enzo::Coord(1.5) / static_cast<enzo::Coord>(prm.LightSpeed);
      prm.WalkEndTime = prm.TransportEndTime;
      prm.SplitWithinRadius = enzo::Coord(2.0);
      for (int d = 0; d < 3; d++) {
        prm.DomainLeftEdge[d] = enzo::Coord(0.0);
        prm.DomainRightEdge[d] = enzo::Coord(1.0);
        prm.DomainWidth[d] = enzo::Real(1.0);
      }
      prm.rp_unit_denom = 1.0e-10;
      prm.RadiationPressureScale = enzo::Real(1.0);
      prm.total_grids = n_patches_x;
      prm.MultiSpecies = 2;
      prm.RadiativeTransferPeriodicBoundary = 1;
      prm.RadiativeTransferAdaptiveTimestep = 1;
      prm.RadiativeTransferHydrogenOnly = 0;
      prm.RadiativeTransferHIIRestrictedTimestep = 1;
      prm.RadiationPressure = 1;
      prm.geo_correction = 1;

      if (on_dev) {
        prm.ray_table =
            enzo_rt::HealpixRayTableDeviceCache::Instance().EnsureOnDevice(rtbl, enzo::Real(5.1));
      } else {
        prm.ray_table.entries = rtbl.entries_.data();
        prm.ray_table.level_offset = rtbl.level_offset;
        prm.ray_table.omega = rtbl.omega;
        prm.ray_table.dtheta = rtbl.dtheta;
        prm.ray_table.split_unit_factor = rtbl.split_unit_factor;
      }

      // Emit level-3 HEALPix rays (768 HI + 768 HeI rays) from near center-left
      PhotonPackageSoA q_init;
      const std::int32_t init_lvl = 3;
      const std::int64_t npix = enzo_rt::HealpixNpix(init_lvl);
      const enzo::Coord src_x = enzo::Coord(0.27);
      const enzo::Coord src_y = enzo::Coord(0.49);
      const enzo::Coord src_z = enzo::Coord(0.51);
      const double sig_hi =
          static_cast<double>(enzo_rt::FindCrossSectionInline(0, enzo::Real(20.0)));
      const double sig_hei =
          static_cast<double>(enzo_rt::FindCrossSectionInline(1, enzo::Real(30.0)));

      for (std::int64_t pix = 0; pix < npix; pix++) {
        PhotonRaySlot s;
        s.Photons = enzo::Real(1.0e5);
        s.Radius = enzo::Coord(0.0);
        s.SourcePositionX = src_x;
        s.SourcePositionY = src_y;
        s.SourcePositionZ = src_z;
        s.ipix = pix;
        s.level = init_lvl;
        s.Type = enzo_rt::kPhotonHI;
        s.Energy = enzo::Real(20.0);
        s.CrossSection = sig_hi;
        s.EmissionTimeInterval = enzo::Coord(1.0);
        s.EmissionTime = enzo::Coord(0.0);
        s.CurrentTime = enzo::Coord(0.0);
        s.GridFlatID = 0;
        q_init.append(s);

        s.Type = enzo_rt::kPhotonHeI;
        s.Energy = enzo::Real(30.0);
        s.CrossSection = sig_hei;
        q_init.append(s);
      }

      const auto t0 = std::chrono::steady_clock::now();
      total_rays_stepped = 0;

      if (on_dev) {
        const std::size_t ctx_b = h_ctx.size() * sizeof(enzo_rt::RTDeviceGridCtx);
        auto *d_ctx =
            static_cast<enzo_rt::RTDeviceGridCtx *>(enzo::device_pool::alloc_device_slab(ctx_b));
        enzo::device_pool::memcpy_h2d(d_ctx, h_ctx.data(), ctx_b, 0,
                                      enzo::target::FieldGroupIndex::kCount);
        auto *d_prm = static_cast<enzo_rt::MorayStepParams *>(
            enzo::device_pool::alloc_device_slab(sizeof(enzo_rt::MorayStepParams)));
        enzo::device_pool::memcpy_h2d(d_prm, &prm, sizeof(enzo_rt::MorayStepParams), 0,
                                      enzo::target::FieldGroupIndex::kCount);

        std::int32_t h_zero[enzo_rt::kNumCounters] = {};
        auto *d_cnt =
            static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(h_zero)));
        auto *d_gt = static_cast<std::uint8_t *>(
            enzo::device_pool::alloc_device_slab(static_cast<std::size_t>(n_patches_x)));
        auto *d_kt = static_cast<std::uint8_t *>(
            enzo::device_pool::alloc_device_slab(static_cast<std::size_t>(n_patches_x)));

        enzo_rt::DevicePhotonQueue dq_cur, dq_nxt;
        dq_cur.upload_from_host(q_init, 0, q_init.size());
        std::size_t n_act = q_init.size();

        while (n_act > 0) {
          total_rays_stepped += n_act;
          dq_nxt.ensure_capacity(std::max<std::size_t>(4 * n_act, 1024));
          dq_nxt.rebind_full_capacity();
          enzo::device_pool::memcpy_h2d(d_cnt, h_zero, sizeof(h_zero), 0,
                                        enzo::target::FieldGroupIndex::kCount);

          PhotonSoAConstView cv;
          cv.Photons = dq_cur.d_view.Photons;
          cv.Radius = dq_cur.d_view.Radius;
          cv.SourcePositionX = dq_cur.d_view.SourcePositionX;
          cv.SourcePositionY = dq_cur.d_view.SourcePositionY;
          cv.SourcePositionZ = dq_cur.d_view.SourcePositionZ;
          cv.ipix = dq_cur.d_view.ipix;
          cv.level = dq_cur.d_view.level;
          cv.Type = dq_cur.d_view.Type;
          cv.Energy = dq_cur.d_view.Energy;
          cv.CrossSection = dq_cur.d_view.CrossSection;
          cv.ColumnDensity = dq_cur.d_view.ColumnDensity;
          cv.SourcePositionDiff = dq_cur.d_view.SourcePositionDiff;
          cv.EmissionTimeInterval = dq_cur.d_view.EmissionTimeInterval;
          cv.EmissionTime = dq_cur.d_view.EmissionTime;
          cv.CurrentTime = dq_cur.d_view.CurrentTime;
          cv.SuperSourceID = dq_cur.d_view.SuperSourceID;
          cv.GridFlatID = dq_cur.d_view.GridFlatID;

          PhotonSoAView empty_v;
          enzo_rt::RunMorayWavefrontStepDevice(prm, d_prm, d_ctx, static_cast<std::int32_t>(n_act),
                                               cv, dq_nxt.d_view,
                                               static_cast<std::int32_t>(dq_nxt.capacity), empty_v,
                                               0, empty_v, 0, empty_v, 0, d_cnt, d_gt, d_kt, false);

          std::int32_t h_cnt[enzo_rt::kNumCounters] = {};
          enzo::device_pool::memcpy_d2h(h_cnt, d_cnt, sizeof(h_cnt), 0,
                                        enzo::target::FieldGroupIndex::kCount);
          REQUIRE(h_cnt[enzo_rt::kCntErr] == 0);
          dq_cur.swap_with(dq_nxt);
          n_act = static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]);
        }

        // Reduce I-front max on patch 0
        enzo_rt::IfrontReduceSlot sl;
        sl.d_kph0 = h_ctx[0].d_baryon_slab + static_cast<std::int64_t>(4) * h_ctx[0].field_stride;
        sl.d_mask = h_ctx[0].d_ifront_mask;
        sl.size = size;
        sl.fid = 0;
        auto *d_sl = static_cast<enzo_rt::IfrontReduceSlot *>(
            enzo::device_pool::alloc_device_slab(sizeof(sl)));
        enzo::device_pool::memcpy_h2d(d_sl, &sl, sizeof(sl), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        std::vector<enzo::Real> h_mv;
        std::vector<std::int32_t> h_mi;
        enzo_rt::ReduceMorayIfrontMaxDevice(d_sl, 1, h_mv, h_mi);
        out_max_kph = h_mv[0];
        out_max_idx = h_mi[0];
        enzo::device_pool::free_device_slab(d_sl, sizeof(sl));

        const auto t1 = std::chrono::steady_clock::now();
        ms_elapsed = std::chrono::duration<double, std::milli>(t1 - t0).count();

        for (int p = 0; p < n_patches_x; p++) {
          enzo::device_pool::memcpy_d2h(h_slabs[p].data(), d_slabs[p], slab_bytes, 0,
                                        enzo::target::FieldGroupIndex::kBaryons);
          enzo::device_pool::free_device_slab(d_slabs[p], slab_bytes);
          enzo::device_pool::free_device_slab(d_ifront[p], static_cast<std::size_t>(size));
          if (d_markers[p] != nullptr)
            enzo::device_pool::free_device_slab(
                d_markers[p], static_cast<std::size_t>(size) * sizeof(std::int32_t));
        }
        dq_cur.release();
        dq_nxt.release();
        enzo::device_pool::free_device_slab(d_kt, static_cast<std::size_t>(n_patches_x));
        enzo::device_pool::free_device_slab(d_gt, static_cast<std::size_t>(n_patches_x));
        enzo::device_pool::free_device_slab(d_cnt, sizeof(h_zero));
        enzo::device_pool::free_device_slab(d_prm, sizeof(enzo_rt::MorayStepParams));
        enzo::device_pool::free_device_slab(d_ctx, ctx_b);
      } else {
        // Host reference execution of the exact same wavefront stepping logic (serial/CPU)
        PhotonPackageSoA q_cur, q_nxt;
        q_cur.append_all(q_init);

        while (!q_cur.empty()) {
          const std::size_t n_act = q_cur.size();
          total_rays_stepped += n_act;
          q_nxt.clear();
          q_nxt.reserve(4 * n_act + 64);
          std::int32_t h_cnt[enzo_rt::kNumCounters] = {};
          const PhotonSoAConstView cv = q_cur.const_view();
          const PhotonSoAView nv = q_nxt.view();
          // Host execution of exact DDA walk (without omp target)
          for (std::size_t ri = 0; ri < n_act; ri++) {
            PhotonRaySlot cur_ray;
            cur_ray.load(cv, ri);
            if (cur_ray.CurrentTime >= prm.TransportEndTime || cur_ray.Photons <= enzo::Real(0))
              continue;
            const enzo_rt::RayDirData rd =
                enzo_rt::LookupRayDirDevice(prm.ray_table, cur_ray.level, cur_ray.ipix);
            enzo::Coord s0[3] = {cur_ray.SourcePositionX, cur_ray.SourcePositionY,
                                 cur_ray.SourcePositionZ};
            const enzo::Coord sig0 =
                (cur_ray.Type == 0)
                    ? static_cast<enzo::Coord>(cur_ray.CrossSection) * prm.LengthUnits
                    : enzo_rt::FindCrossSectionInline(0, cur_ray.Energy) * prm.LengthUnits;
            const enzo::Coord sig1 =
                (cur_ray.Type == 1)
                    ? static_cast<enzo::Coord>(cur_ray.CrossSection) * prm.LengthUnits
                    : enzo::Coord(0);
            const enzo::Real min_tau_if =
                (cur_ray.Type == 0)
                    ? static_cast<enzo::Real>(enzo_rt::kMinTauIfront / cur_ray.CrossSection)
                    : enzo::Real(1.0e30);
            const enzo::Real tau_del =
                static_cast<enzo::Real>(enzo_rt::kTauDeletePhoton / cur_ray.CrossSection);
            const enzo::Coord f1 = enzo::Coord(1.0) / cur_ray.EmissionTimeInterval;
            const enzo::Coord ex0 = f1 * (cur_ray.Energy - enzo_rt::kEnergyThresholds[0]);
            const enzo::Coord ex1 = f1 * (cur_ray.Energy - enzo_rt::kEnergyThresholds[1]);
            const enzo::Real half_dt = enzo::Real(0.5) * static_cast<enzo::Real>(rd.dtheta);

            std::int32_t cur_fid = cur_ray.GridFlatID;
            bool alive = true;
            int zhop = 0;
            while (alive) {
              const enzo_rt::RTDeviceGridCtx &ctx = h_ctx[cur_fid];
              enzo::Coord r[3], cl[3];
              int gidx[3];
              const int gstart[3] = {ctx.GridStartIndex[0], ctx.GridStartIndex[1],
                                     ctx.GridStartIndex[2]};
              const int gdim[3] = {ctx.GridDimension[0], ctx.GridDimension[1],
                                   ctx.GridDimension[2]};
              if (!enzo_rt::LocateInitialDDACell(s0, rd, cur_ray.Radius, ctx.GridLeftEdge, ctx.dx,
                                                 ctx.inv_dx, gstart, gdim, r, gidx, cl)) {
                alive = false;
                break;
              }
              const std::int32_t ic = gidx[0] + gidx[1] * ctx.offset[1] + gidx[2] * ctx.offset[2];
              const bool out0 = (gidx[0] < ctx.GridStartIndex[0] || gidx[0] > ctx.GridEndIndex[0] ||
                                 gidx[1] < ctx.GridStartIndex[1] || gidx[1] > ctx.GridEndIndex[1] ||
                                 gidx[2] < ctx.GridStartIndex[2] || gidx[2] > ctx.GridEndIndex[2]);
              const std::int32_t im = ctx.all_self_marker ? cur_fid : ctx.d_subgrid_marker[ic];
              if (out0 || im != cur_fid) {
                const auto rr = enzo_rt::DeviceRoutePatchVal(
                    ctx, prm, cur_fid, static_cast<std::int32_t>(gidx[0]),
                    static_cast<std::int32_t>(gidx[1]), static_cast<std::int32_t>(gidx[2]), rd.u[0],
                    rd.u[1], rd.u[2], s0[0], s0[1], s0[2], cur_ray.Radius,
                    (ctx.periodic_allowed && im == cur_fid), enzo::Coord(0));
                if (++zhop > 16 || !rr.alive) {
                  alive = false;
                  break;
                }
                cur_fid = rr.next_fid;
                cur_ray.Radius = rr.radius;
                s0[0] = rr.sx;
                s0[1] = rr.sy;
                s0[2] = rr.sz;
                cur_ray.SourcePositionX = s0[0];
                cur_ray.SourcePositionY = s0[1];
                cur_ray.SourcePositionZ = s0[2];
                continue;
              }
              const int off3[3] = {ctx.offset[0], ctx.offset[1], ctx.offset[2]};
              enzo_rt::AmanatidesWooState dda;
              enzo_rt::InitAmanatidesWooState(s0, rd, cur_ray.Radius, ctx.dx, ctx.dxhalf, off3,
                                              gidx, cl, dda);
              const enzo::Coord s_split = enzo::min(
                  prm.SplitWithinRadius, static_cast<enzo::Coord>(ctx.dx0) *
                                             prm.ray_table.split_unit_factor[cur_ray.level]);
              const double rp_sc = erg_eV * static_cast<double>(f1) *
                                   static_cast<double>(ctx.Volume_inv) *
                                   static_cast<double>(cur_ray.Energy) / prm.rp_unit_denom;
              enzo::Real *slb = ctx.d_baryon_slab;
              const std::int64_t fs = ctx.field_stride;
              for (;;) {
                const bool oa =
                    (dda.gidx[0] < ctx.GridStartIndex[0] || dda.gidx[0] > ctx.GridEndIndex[0] ||
                     dda.gidx[1] < ctx.GridStartIndex[1] || dda.gidx[1] > ctx.GridEndIndex[1] ||
                     dda.gidx[2] < ctx.GridStartIndex[2] || dda.gidx[2] > ctx.GridEndIndex[2]);
                const std::int32_t mf =
                    oa ? -1 : (ctx.all_self_marker ? cur_fid : ctx.d_subgrid_marker[dda.cindex]);
                if (oa || mf != cur_fid) {
                  cur_ray.Radius = dda.s_curr;
                  const auto rr = enzo_rt::DeviceRoutePatchVal(
                      ctx, prm, cur_fid, static_cast<std::int32_t>(dda.gidx[0]),
                      static_cast<std::int32_t>(dda.gidx[1]),
                      static_cast<std::int32_t>(dda.gidx[2]), rd.u[0], rd.u[1], rd.u[2], s0[0],
                      s0[1], s0[2], cur_ray.Radius, (oa && ctx.periodic_allowed),
                      enzo::coord_epsilon);
                  if (!rr.alive) {
                    alive = false;
                  } else {
                    cur_fid = rr.next_fid;
                    cur_ray.Radius = rr.radius;
                    s0[0] = rr.sx;
                    s0[1] = rr.sy;
                    s0[2] = rr.sz;
                    cur_ray.SourcePositionX = s0[0];
                    cur_ray.SourcePositionY = s0[1];
                    cur_ray.SourcePositionZ = s0[2];
                  }
                  break;
                }
                const enzo::Coord s_face = enzo_rt::NextAmanatidesWooFace(dda);
                if (cur_ray.level < enzo_rt::kMaxHealpixLevel && s_face > s_split &&
                    s_face < prm.SplitWithinRadius) {
                  cur_ray.Radius = dda.s_curr;
                  cur_ray.GridFlatID = cur_fid;
                  const std::int64_t nip = cur_ray.ipix * 4;
                  cur_ray.Photons *= enzo::Real(0.25);
                  cur_ray.level += 1;
                  const std::int32_t pos = h_cnt[enzo_rt::kCntNext];
                  h_cnt[enzo_rt::kCntNext] += 4;
                  for (int cr = 0; cr < 4; cr++) {
                    cur_ray.ipix = nip + cr;
                    cur_ray.store(nv, static_cast<std::size_t>(pos + cr));
                  }
                  alive = false;
                  break;
                }
                const enzo::Coord oldr = dda.s_curr;
                const enzo::Coord dr = s_face - oldr;
                if (dr <= enzo::Coord(0)) {
                  enzo_rt::AdvanceAmanatidesWooCell(dda, rd, s_face);
                  continue;
                }
                zhop = 0;
                const std::int32_t idx = static_cast<std::int32_t>(dda.cindex);
                const enzo::Coord ddr =
                    enzo::min(dr, prm.LightSpeed * (prm.WalkEndTime - cur_ray.CurrentTime));
                const enzo::Coord cdt = ddr * prm.c_inv;
                const enzo::Coord mid = oldr + enzo::Coord(0.5) * ddr;
                const enzo::Real m0 =
                    static_cast<enzo::Real>(std::fabs(s0[0] + mid * rd.u[0] - dda.cell_center[0]));
                const enzo::Real m1 =
                    static_cast<enzo::Real>(std::fabs(s0[1] + mid * rd.u[1] - dda.cell_center[1]));
                const enzo::Real m2 =
                    static_cast<enzo::Real>(std::fabs(s0[2] + mid * rd.u[2] - dda.cell_center[2]));
                const enzo::Real em = ctx.dxhalf0 - enzo::max(m0, enzo::max(m1, m2));
                const enzo::Real hc =
                    half_dt * static_cast<enzo::Real>(enzo::max(s_face, enzo::coord_epsilon));
                enzo::Real sf2 = enzo::Real(1.0);
                if (em < hc) {
                  const enzo::Real sf = enzo::Real(0.5) + enzo::Real(0.5) * (em / hc);
                  sf2 = sf * sf;
                }
                enzo::Coord dP = enzo::Coord(0);
                if (cur_ray.Type == 0) {
                  const enzo::Coord td = slb[1 * fs + idx] * prm.ConvertToProperNumberDensity;
                  const enzo::Real ta = static_cast<enzo::Real>(td * ddr * sig0);
                  const enzo::Coord dpi = cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(ta);
                  const enzo::Coord dp1 = dpi * sf2;
                  slb[4 * fs + idx] += static_cast<enzo::Real>(dp1 * f1);
                  slb[7 * fs + idx] += static_cast<enzo::Real>(dp1 * ex0);
                  dP = dpi;
                  cur_ray.ColumnDensity += static_cast<enzo::Real>(td * ddr * prm.LengthUnits);
                } else {
                  enzo::Coord ld = slb[1 * fs + idx] * prm.ConvertToProperNumberDensity;
                  const enzo::Real ta = static_cast<enzo::Real>(ld * ddr * sig0);
                  const enzo::Coord dpi = cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(ta);
                  const enzo::Coord dp1 = dpi * sf2;
                  slb[4 * fs + idx] += static_cast<enzo::Real>(dp1 * f1);
                  enzo::Real dgs = static_cast<enzo::Real>(dp1 * ex0);
                  dP += dpi;
                  if (ta <= enzo_rt::kTauThickLimit) {
                    ld = enzo::Real(0.25) * slb[2 * fs + idx] * prm.ConvertToProperNumberDensity;
                    const enzo::Real t1 = static_cast<enzo::Real>(ld * ddr * sig1);
                    const enzo::Coord dpi1 = cur_ray.Photons * enzo_rt::FastOneMinusExpNeg(t1);
                    const enzo::Coord dp11 = dpi1 * sf2;
                    slb[5 * fs + idx] += static_cast<enzo::Real>(dp11 * f1);
                    dgs += static_cast<enzo::Real>(dp11 * ex1);
                    dP += dpi1;
                  }
                  slb[7 * fs + idx] += dgs;
                  cur_ray.ColumnDensity += static_cast<enzo::Real>(ld * ddr * prm.LengthUnits);
                }
                if (cur_ray.Type == 0 && cur_ray.ColumnDensity > min_tau_if)
                  ctx.d_ifront_mask[idx] = 1;
                if (dP > enzo::Coord(0)) {
                  const double rpb =
                      (rp_sc * static_cast<double>(dP)) / static_cast<double>(slb[0 * fs + idx]);
                  slb[8 * fs + idx] += static_cast<enzo::Real>(rpb * rd.dir_vec[0]);
                  slb[9 * fs + idx] += static_cast<enzo::Real>(rpb * rd.dir_vec[1]);
                  slb[10 * fs + idx] += static_cast<enzo::Real>(rpb * rd.dir_vec[2]);
                }
                cur_ray.CurrentTime += cdt;
                cur_ray.Photons -= static_cast<enzo::Real>(dP);
                dda.s_curr = oldr + ddr;
                cur_ray.Radius = dda.s_curr;
                const enzo::Real sa = static_cast<enzo::Real>(s_face * s_face * rd.omega);
                if (cur_ray.Photons < ctx.MinimumPhotonFlux * (sa * ctx.Area_inv) ||
                    cur_ray.ColumnDensity > tau_del || cur_ray.CurrentTime >= prm.WalkEndTime) {
                  alive = false;
                  break;
                }
                enzo_rt::AdvanceAmanatidesWooCell(dda, rd, s_face);
              }
            }
          }
          q_nxt.set_size_unchecked(static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]));
          q_cur.swap(q_nxt);
        }
        out_max_kph = enzo::Real(0);
        out_max_idx = -1;
        for (int c = 0; c < size; c++) {
          if (h_ifront[0][c] != 0 && h_slabs[0][4 * fstride + c] > out_max_kph) {
            out_max_kph = h_slabs[0][4 * fstride + c];
            out_max_idx = c;
          }
        }
        const auto t1 = std::chrono::steady_clock::now();
        ms_elapsed = std::chrono::duration<double, std::milli>(t1 - t0).count();
      }

      // Extract active cells across patches
      out_kph0.clear();
      out_gamma.clear();
      out_rp0.clear();
      for (int p = 0; p < n_patches_x; p++) {
        for (int k = gs; k < gs + N; k++) {
          for (int j = gs; j < gs + N; j++) {
            for (int i = gs; i < gs + nx_loc; i++) {
              const int idx = (k * dim1 + j) * dim0 + i;
              out_kph0.push_back(h_slabs[p][4 * fstride + idx]);
              out_gamma.push_back(h_slabs[p][7 * fstride + idx]);
              out_rp0.push_back(h_slabs[p][8 * fstride + idx]);
            }
          }
        }
      }
    };

    const bool use_dev = enzo::target::gpu_active();
    const double rel_tol = (sizeof(enzo::Real) == 4) ? 5.0e-5 : 1.0e-11;

    // 10a: Single-grid periodic wrap + 1->4 split parity (16^3)
    for (int n_patches : {1, 2}) {
      std::vector<enzo::Real> ref_k, ref_g, ref_rp, got_k, got_g, got_rp;
      enzo::Real ref_mk = 0, got_mk = 0;
      std::int32_t ref_mi = -1, got_mi = -1;
      double ms_ref = 0, ms_got = 0;
      std::size_t rays_ref = 0, rays_got = 0;

      run_moray_case(16, n_patches, false, ref_k, ref_g, ref_rp, ref_mk, ref_mi, ms_ref, rays_ref);
      run_moray_case(16, n_patches, use_dev, got_k, got_g, got_rp, got_mk, got_mi, ms_got,
                     rays_got);

      REQUIRE(rays_ref == rays_got);
      REQUIRE(rays_ref > 1536);  // Confirmed 1->4 HEALPix splitting occurred!
      double l1_k = 0, den_k = 0, l1_g = 0, den_g = 0, l1_rp = 0, den_rp = 0;
      for (std::size_t c = 0; c < ref_k.size(); c++) {
        l1_k += std::fabs(static_cast<double>(got_k[c] - ref_k[c]));
        den_k += std::fabs(static_cast<double>(ref_k[c]));
        l1_g += std::fabs(static_cast<double>(got_g[c] - ref_g[c]));
        den_g += std::fabs(static_cast<double>(ref_g[c]));
        l1_rp += std::fabs(static_cast<double>(got_rp[c] - ref_rp[c]));
        den_rp += std::fabs(static_cast<double>(ref_rp[c]));
      }
      REQUIRE(den_k > 0.0);
      REQUIRE(l1_k / den_k < rel_tol);
      REQUIRE(l1_g / den_g < rel_tol);
      REQUIRE(l1_rp / den_rp < rel_tol);
      REQUIRE(got_mi == ref_mi);
      if (ref_mi >= 0) {
        REQUIRE(std::fabs(static_cast<double>(got_mk - ref_mk)) /
                    std::max(std::fabs(static_cast<double>(ref_mk)), 1.0e-30) <
                rel_tol);
      }
    }

    if (run_bench) {
      std::vector<enzo::Real> k, g, rp;
      enzo::Real mk = 0;
      std::int32_t mi = -1;
      double ms_b = 0;
      std::size_t rays_b = 0;
      // Warmup + timed 32^3 & 64^3 benchmarks
      for (int N : {32, 64}) {
        run_moray_case(N, 1, use_dev, k, g, rp, mk, mi, ms_b, rays_b);
        double best_ms = 1e30;
        for (int rep = 0; rep < 3; rep++) {
          run_moray_case(N, 1, use_dev, k, g, rp, mk, mi, ms_b, rays_b);
          if (ms_b < best_ms)
            best_ms = ms_b;
        }
        std::printf("[BENCH] Moray %s %d^3: %.3f ms/step (%zu rays stepped)\n",
                    use_dev ? "GPU" : "CPU", N, best_ms, rays_b);
      }
    }
  }

  // Verify lazy baryon-slab yield (kCntNeedGrid + d_need_grid) on both HI-only and general paths.
  {
    const bool use_dev = enzo::target::gpu_active();
    enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
    ray_table.EnsureBuilt(enzo::Real(4.0));
    for (int hi_only_mode : {1, 0}) {
      enzo_rt::MorayStepParams prm{};
      prm.LengthUnits = enzo::Coord(1.0e21);
      prm.DensityUnits = enzo::Coord(1.0e-24);
      prm.VelocityUnits = enzo::Coord(1.0e7);
      prm.LightSpeed = enzo::Coord(1.0e3);
      prm.c_inv = enzo::Coord(1.0e-3);
      prm.ConvertToProperNumberDensity = enzo::Coord(1.0);
      prm.PhotonTime = enzo::Coord(0.0);
      prm.dtPhoton = enzo::Coord(1.0e-3);
      prm.TransportEndTime = enzo::Coord(1.0e-3);
      prm.WalkEndTime = enzo::Coord(1.0e-3);
      prm.SplitWithinRadius = enzo::Coord(0.0);
      prm.DomainRightEdge[0] = prm.DomainRightEdge[1] = prm.DomainRightEdge[2] = enzo::Coord(1.0);
      prm.DomainWidth[0] = prm.DomainWidth[1] = prm.DomainWidth[2] = enzo::Coord(1.0);
      prm.total_grids = 1;
      prm.MultiSpecies = hi_only_mode ? 1 : 3;
      prm.RadiativeTransferHydrogenOnly = hi_only_mode;
      prm.RadiativeTransferAdaptiveTimestep = 1;
      if (use_dev) {
        prm.ray_table = enzo_rt::HealpixRayTableDeviceCache::Instance().EnsureOnDevice(
            ray_table, enzo::Real(4.0));
      } else {
        prm.ray_table.entries = ray_table.entries_.data();
        prm.ray_table.level_offset = ray_table.level_offset;
        prm.ray_table.omega = ray_table.omega;
        prm.ray_table.dtheta = ray_table.dtheta;
        prm.ray_table.split_unit_factor = ray_table.split_unit_factor;
      }

      enzo_rt::RTDeviceGridCtx h_ctx{};
      h_ctx.level = 0;
      h_ctx.grid_num = 0;
      h_ctx.proc = 0;
      h_ctx.parent_fid = -1;
      h_ctx.is_local = 1;
      h_ctx.valid = 1;
      h_ctx.size = 64;
      for (int d = 0; d < 3; d++) {
        h_ctx.GridDimension[d] = 4;
        h_ctx.GridStartIndex[d] = 0;
        h_ctx.GridEndIndex[d] = 3;
        h_ctx.GridLeftEdge[d] = enzo::Coord(0.0);
        h_ctx.GridRightEdge[d] = enzo::Coord(1.0);
        h_ctx.dx[d] = enzo::Coord(0.25);
        h_ctx.inv_dx[d] = enzo::Coord(4.0);
        h_ctx.dxhalf[d] = enzo::Coord(0.125);
      }
      h_ctx.offset[0] = 1;
      h_ctx.offset[1] = 4;
      h_ctx.offset[2] = 16;
      h_ctx.dx0 = enzo::Coord(0.25);
      h_ctx.dxhalf0 = enzo::Coord(0.125);
      h_ctx.all_self_marker = 1;
      h_ctx.d_baryon_slab = nullptr;  // Trigger lazy residency yield

      PhotonPackageSoA q_in;
      PhotonRaySlot ray{};
      ray.Photons = enzo::Real(1.0e50);
      ray.Radius = enzo::Coord(0.0);
      ray.SourcePositionX = enzo::Coord(0.5);
      ray.SourcePositionY = enzo::Coord(0.5);
      ray.SourcePositionZ = enzo::Coord(0.5);
      ray.ipix = 0;
      ray.level = 0;
      ray.Type = hi_only_mode ? enzo_rt::kPhotonHI : enzo_rt::kPhotonLW;
      ray.Energy = enzo::Real(13.6);
      ray.CrossSection = 6.3e-18;
      ray.EmissionTimeInterval = enzo::Coord(1.0e-3);
      ray.GridFlatID = 0;
      q_in.append(ray);

      std::int32_t h_cnt[enzo_rt::kNumCounters] = {};
      std::uint8_t h_gt[1] = {0}, h_kt[1] = {0}, h_need[1] = {0};
      PhotonPackageSoA q_nxt;
      q_nxt.clear();

      if (use_dev) {
        auto *d_prm = static_cast<enzo_rt::MorayStepParams *>(
            enzo::device_pool::alloc_device_slab(sizeof(prm)));
        auto *d_ctx = static_cast<enzo_rt::RTDeviceGridCtx *>(
            enzo::device_pool::alloc_device_slab(sizeof(h_ctx)));
        auto *d_cnt =
            static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(h_cnt)));
        auto *d_gt = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(1));
        auto *d_kt = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(1));
        auto *d_need = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(1));
        enzo::device_pool::memcpy_h2d(d_prm, &prm, sizeof(prm), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_ctx, &h_ctx, sizeof(h_ctx), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_cnt, h_cnt, sizeof(h_cnt), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_gt, h_gt, 1, 0, enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_kt, h_kt, 1, 0, enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_need, h_need, 1, 0, enzo::target::FieldGroupIndex::kCount);

        enzo_rt::DevicePhotonQueue dq_cur, dq_nxt;
        dq_cur.upload_from_host(q_in, 0, 1);
        dq_nxt.ensure_capacity(16);
        dq_nxt.rebind_full_capacity();
        PhotonSoAView empty_v;
        enzo_rt::RunMorayWavefrontStepDevice(
            prm, d_prm, d_ctx, 1, enzo_rt::make_const_view(dq_cur.d_view), dq_nxt.d_view,
            static_cast<std::int32_t>(dq_nxt.capacity), empty_v, 0, empty_v, 0, empty_v, 0, d_cnt,
            d_gt, d_kt, hi_only_mode != 0, d_need);
        enzo::device_pool::memcpy_d2h(h_cnt, d_cnt, sizeof(h_cnt), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_d2h(h_gt, d_gt, 1, 0, enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_d2h(h_need, d_need, 1, 0, enzo::target::FieldGroupIndex::kCount);
        dq_nxt.download_to_host(static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]), q_nxt);
        dq_cur.release();
        dq_nxt.release();
        enzo::device_pool::free_device_slab(d_need, 1);
        enzo::device_pool::free_device_slab(d_kt, 1);
        enzo::device_pool::free_device_slab(d_gt, 1);
        enzo::device_pool::free_device_slab(d_cnt, sizeof(h_cnt));
        enzo::device_pool::free_device_slab(d_ctx, sizeof(h_ctx));
        enzo::device_pool::free_device_slab(d_prm, sizeof(prm));
      } else {
        q_nxt.reserve(16);
        q_nxt.set_size_unchecked(16);
        PhotonSoAView empty_v;
        enzo_rt::RunMorayWavefrontStepDevice(prm, &prm, &h_ctx, 1, q_in.const_view(), q_nxt.view(),
                                             16, empty_v, 0, empty_v, 0, empty_v, 0, h_cnt, h_gt,
                                             h_kt, hi_only_mode != 0, h_need);
        q_nxt.set_size_unchecked(static_cast<std::size_t>(h_cnt[enzo_rt::kCntNext]));
      }
      REQUIRE(h_cnt[enzo_rt::kCntErr] == 0);
      REQUIRE(h_cnt[enzo_rt::kCntNeedGrid] == 1);
      REQUIRE(h_cnt[enzo_rt::kCntNext] == 1);
      REQUIRE(h_need[0] == 1);
      REQUIRE(h_gt[0] == 0);
      REQUIRE(q_nxt.GridFlatID[0] == 0);
      REQUIRE(q_nxt.Photons[0] == ray.Photons);
    }
  }

  // 9. Verify InitializeRadiativeTransferFieldsBatch(skip_kdiss_h2i=true) retains kdissH2I
  //    while zeroing ray-traced fields (kphHI, gamma) on both host and GPU paths.
  {
    const int saved_ms = MultiSpecies;
    const int saved_rt = RadiativeTransfer;
    const int saved_oth2 = RadiativeTransferOpticallyThinH2;
    const int saved_shield = RadiativeTransferH2ShieldType;
    const int saved_clust = RadiativeTransferOpticallyThinSourceClustering;
    const int saved_fld = RadiativeTransferFLD;
    const int saved_prob = ProblemType;
    const int saved_eap = EnabledActiveParticlesCount;
    const int saved_honly = RadiativeTransferHydrogenOnly;
    MultiSpecies = 2;
    RadiativeTransfer = TRUE;
    RadiativeTransferHydrogenOnly = FALSE;
    RadiativeTransferOpticallyThinH2 = TRUE;
    RadiativeTransferH2ShieldType = 1;
    RadiativeTransferOpticallyThinSourceClustering = TRUE;
    RadiativeTransferFLD = FALSE;
    ProblemType = 30;
    EnabledActiveParticlesCount = 0;

    grid g;
    const int dims[3] = {6, 6, 6};
    const FLOAT left[3] = {0.0, 0.0, 0.0};
    const FLOAT right[3] = {1.0, 1.0, 1.0};
    g.PrepareGrid(3, const_cast<int *>(dims), const_cast<FLOAT *>(left), const_cast<FLOAT *>(right),
                  0);
    int ftypes[10] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3,
                      kphHI,   PhotoGamma,  kphHeI,    kphHeII,   kdissH2I};
    g.AddFields(ftypes, 10);
    g.SetRadiation(TRUE);
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    int kph = 0, gam = 0, khei = 0, kheii = 0, kdh2 = 0, khm = 0, kdh2ii = 0;
    g.IdentifyRadiativeTransferFields(kph, gam, khei, kheii, kdh2, khm, kdh2ii);
    Real *slab = g.GetBaryonSlabHost();
    const std::size_t stride = g.GetBaryonFieldStride();
    for (std::size_t c = 0; c < 216; ++c) {
      slab[static_cast<std::size_t>(kph) * stride + c] = enzo::Real(2.5);
      slab[static_cast<std::size_t>(gam) * stride + c] = enzo::Real(3.5);
      slab[static_cast<std::size_t>(khei) * stride + c] = enzo::Real(4.5);
      slab[static_cast<std::size_t>(kheii) * stride + c] = enzo::Real(5.5);
      slab[static_cast<std::size_t>(kdh2) * stride + c] = enzo::Real(7.25);
    }
    grid *gp = &g;
    REQUIRE(grid::InitializeRadiativeTransferFieldsBatch(&gp, 1, /*skip_kdiss_h2i=*/true) ==
            SUCCESS);
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    REQUIRE(g.GetBaryonSlabHost()[static_cast<std::size_t>(kph) * stride + 0] == enzo::Real(0.0));
    REQUIRE(g.GetBaryonSlabHost()[static_cast<std::size_t>(gam) * stride + 0] == enzo::Real(0.0));
    REQUIRE(g.GetBaryonSlabHost()[static_cast<std::size_t>(khei) * stride + 0] == enzo::Real(0.0));
    REQUIRE(g.GetBaryonSlabHost()[static_cast<std::size_t>(kheii) * stride + 0] == enzo::Real(0.0));
    REQUIRE(g.GetBaryonSlabHost()[static_cast<std::size_t>(kdh2) * stride + 0] == enzo::Real(7.25));

    // When kdissH2I is marked dirty and skip_kdiss_h2i is false, kdissH2I must be zeroed.
    g.MarkKdissH2IDirty();
    REQUIRE(g.ReturnKdissH2IDirty() == TRUE);
    REQUIRE(grid::InitializeRadiativeTransferFieldsBatch(&gp, 1, /*skip_kdiss_h2i=*/false) ==
            SUCCESS);
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    REQUIRE(g.GetBaryonSlabHost()[static_cast<std::size_t>(kdh2) * stride + 0] == enzo::Real(0.0));

    MultiSpecies = saved_ms;
    RadiativeTransfer = saved_rt;
    RadiativeTransferHydrogenOnly = saved_honly;
    RadiativeTransferOpticallyThinH2 = saved_oth2;
    RadiativeTransferH2ShieldType = saved_shield;
    RadiativeTransferOpticallyThinSourceClustering = saved_clust;
    RadiativeTransferFLD = saved_fld;
    ProblemType = saved_prob;
    EnabledActiveParticlesCount = saved_eap;
  }

  // 10. Verify domain-width scaling of RadiativeTransferRayMaximumLength, per-band tau_delete
  //     (continuum tau=10 for HI/HeI/HeII/XRAYS/IR and unshielded LW, WG11 f_sh < 1e-6 for
  //     shielded LW), and MinimumPhotonFlux exemption for LW/IR on both CPU and GPU paths.
  {
    const enzo::Coord unit_w[3] = {enzo::Coord(1.0), enzo::Coord(1.0), enzo::Coord(1.0)};
    const enzo::Coord big_w[3] = {enzo::Coord(24.0), enzo::Coord(24.0), enzo::Coord(24.0)};
    const enzo::Coord rect_w[3] = {enzo::Coord(10.0), enzo::Coord(24.0), enzo::Coord(8.0)};
    const enzo::Coord zero_w[3] = {enzo::Coord(0.0), enzo::Coord(0.0), enzo::Coord(0.0)};
    const double rtol_len =
        (sizeof(enzo::Real) == 4 || sizeof(enzo::Coord) == 4) ? 1.0e-5 : 1.0e-12;
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeMaxRayLengthCode(enzo::Real(1.7320508), unit_w)) -
                      1.7320508) < rtol_len * 2.0);
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeMaxRayLengthCode(enzo::Real(1.7320508), big_w)) -
                      1.7320508 * 24.0) < rtol_len * 48.0);
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeMaxRayLengthCode(enzo::Real(1.7320508), rect_w)) -
                      1.7320508 * 24.0) < rtol_len * 48.0);
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeMaxRayLengthCode(enzo::Real(1.7320508), zero_w)) -
                      1.7320508) < rtol_len * 2.0);

    REQUIRE(enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonHI));
    REQUIRE(enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonHeI));
    REQUIRE(enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonHeII));
    REQUIRE(enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonXRay));
    REQUIRE(enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonFUV));
    REQUIRE(!enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonLW));
    REQUIRE(!enzo_rt::UsesMinimumPhotonFluxFloor(enzo_rt::kPhotonIR));

    const double sig_hi = 6.3e-18;
    const double sig_ir = static_cast<double>(enzo_rt::ComputeIRCrossSectionCGS(enzo::Real(2.0)));
    REQUIRE(sig_ir > 3.0e-17 && sig_ir < 4.0e-17);
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeTauDeleteColumn(enzo_rt::kPhotonHI, sig_hi, false)) -
                      10.0 / sig_hi) /
                (10.0 / sig_hi) <
            1.0e-5);
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeTauDeleteColumn(enzo_rt::kPhotonIR, sig_ir, false)) -
                      10.0 / sig_ir) /
                (10.0 / sig_ir) <
            1.0e-5);
    REQUIRE(enzo_rt::ComputeTauDeleteColumn(enzo_rt::kPhotonIR, 0.0, false) > enzo::Real(1.0e29));
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeTauDeleteColumn(enzo_rt::kPhotonLW, sigmaH2I_LW, false)) -
                      10.0 / sigmaH2I_LW) /
                (10.0 / sigmaH2I_LW) <
            1.0e-5);
    REQUIRE(enzo_rt::ComputeTauDeleteColumn(enzo_rt::kPhotonLW, sigmaH2I_LW, true) >
            enzo::Real(1.0e29));
    REQUIRE(std::fabs(static_cast<double>(
                          enzo_rt::ComputeTauDeleteColumn(enzo_rt::kPhotonFUV, 0.0, false)) -
                      20.0) < 1.0e-5);

    // Live CPU + GPU RunMorayWavefrontStepDevice verification of:
    //   (a) LW & IR exempt from MinimumPhotonFlux while HI still obeys it
    //   (b) Shielded WG11 LW survives past 2.7e18 cm^-2 and retires at f_sh < kMinH2ShieldDelete
    //   (c) IR accumulates N_H- and retires at tau_IR = 10
    const bool use_dev = enzo::target::gpu_active();
    enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
    ray_table.EnsureBuilt(enzo::Real(4.0));

    // Pick the level-3 HEALPix pixel most closely aligned with +x.
    std::int64_t best_ipix = 0;
    double best_ux = -2.0;
    for (std::int64_t p = 0; p < enzo_rt::HealpixNpix(3); ++p) {
      enzo_rt::RayDirData rd_tmp;
      ray_table.GetRayDir(3, p, rd_tmp);
      if (static_cast<double>(rd_tmp.dir_vec[0]) > best_ux) {
        best_ux = static_cast<double>(rd_tmp.dir_vec[0]);
        best_ipix = p;
      }
    }
    REQUIRE(best_ux > 0.99);

    auto run_single_ray_case = [&](std::int32_t ray_type, enzo::Real ray_energy, double ray_xsec,
                                   enzo::Real min_flux, enzo::Real hi_dens, enzo::Real h2i_dens,
                                   enzo::Real hm_dens, int use_h2_shield, int h2_shield_type,
                                   bool on_dev, int &out_max_i_hit, int &out_cells_hit) {
      const int nx = 16, ny = 8, nz = 8;
      const int ncells = nx * ny * nz;
      const int nfields = 10;  // 0:dens, 1:HI, 2:H2I, 3:HM, 4:kphHI, 5:gamma, 6:kdissH2I, 7:kphHM,
                               // 8:HeI, 9:HeII
      std::vector<enzo::Real> slab(static_cast<std::size_t>(nfields) * ncells, enzo::Real(0.0));
      std::vector<enzo::Real> temp_buf(static_cast<std::size_t>(ncells), enzo::Real(500.0));
      for (int c = 0; c < ncells; ++c) {
        slab[0 * ncells + c] = enzo::Real(1.0);
        slab[1 * ncells + c] = hi_dens;
        slab[2 * ncells + c] = h2i_dens;
        slab[3 * ncells + c] = hm_dens;
      }

      const enzo::Coord dx_val = enzo::Coord(1.0);
      enzo_rt::MorayStepParams prm{};
      prm.LengthUnits = enzo::Coord(1.0e18);  // 1e18 cm per code length
      prm.DensityUnits = enzo::Coord(mh);     // ConvertToProperNumberDensity = 1 cm^-3
      prm.VelocityUnits = enzo::Coord(1.0e5);
      prm.LightSpeed = enzo::Coord(1.0e6);
      prm.c_inv = enzo::Coord(1.0e-6);
      prm.ConvertToProperNumberDensity = enzo::Coord(1.0);
      prm.PhotonTime = enzo::Coord(0.0);
      prm.dtPhoton = enzo::Coord(1.0e-3);
      prm.TransportEndTime = enzo::Coord(1.0);
      prm.WalkEndTime = enzo::Coord(1.0);
      prm.SplitWithinRadius = enzo::Coord(0.0);  // disable splitting for single-ray test
      prm.DomainLeftEdge[0] = prm.DomainLeftEdge[1] = prm.DomainLeftEdge[2] = enzo::Coord(0.0);
      prm.DomainRightEdge[0] = enzo::Coord(nx);
      prm.DomainRightEdge[1] = enzo::Coord(ny);
      prm.DomainRightEdge[2] = enzo::Coord(nz);
      prm.DomainWidth[0] = enzo::Coord(nx);
      prm.DomainWidth[1] = enzo::Coord(ny);
      prm.DomainWidth[2] = enzo::Coord(nz);
      prm.total_grids = 1;
      prm.MultiSpecies = 2;
      prm.RadiativeTransferHydrogenOnly = 0;
      prm.RadiativeTransferAdaptiveTimestep = 1;
      prm.RadiativeTransferUseH2Shielding = use_h2_shield;
      prm.RadiativeTransferH2ShieldType = h2_shield_type;
      prm.RadiativeTransferH2IIDiss = 0;
      if (on_dev) {
        prm.ray_table = enzo_rt::HealpixRayTableDeviceCache::Instance().EnsureOnDevice(
            ray_table, enzo::Real(4.0));
      } else {
        prm.ray_table.entries = ray_table.entries_.data();
        prm.ray_table.level_offset = ray_table.level_offset;
        prm.ray_table.omega = ray_table.omega;
        prm.ray_table.dtheta = ray_table.dtheta;
        prm.ray_table.split_unit_factor = ray_table.split_unit_factor;
      }

      enzo_rt::RTDeviceGridCtx h_ctx{};
      h_ctx.level = 0;
      h_ctx.grid_num = 0;
      h_ctx.proc = 0;
      h_ctx.parent_fid = -1;
      h_ctx.is_local = 1;
      h_ctx.valid = 1;
      h_ctx.size = ncells;
      h_ctx.GridDimension[0] = nx;
      h_ctx.GridDimension[1] = ny;
      h_ctx.GridDimension[2] = nz;
      h_ctx.GridStartIndex[0] = h_ctx.GridStartIndex[1] = h_ctx.GridStartIndex[2] = 0;
      h_ctx.GridEndIndex[0] = nx - 1;
      h_ctx.GridEndIndex[1] = ny - 1;
      h_ctx.GridEndIndex[2] = nz - 1;
      h_ctx.GridLeftEdge[0] = h_ctx.GridLeftEdge[1] = h_ctx.GridLeftEdge[2] = enzo::Coord(0.0);
      h_ctx.GridRightEdge[0] = enzo::Coord(nx);
      h_ctx.GridRightEdge[1] = enzo::Coord(ny);
      h_ctx.GridRightEdge[2] = enzo::Coord(nz);
      for (int d = 0; d < 3; ++d) {
        h_ctx.dx[d] = dx_val;
        h_ctx.inv_dx[d] = enzo::Coord(1.0);
        h_ctx.dxhalf[d] = enzo::Coord(0.5);
      }
      h_ctx.offset[0] = 1;
      h_ctx.offset[1] = nx;
      h_ctx.offset[2] = nx * ny;
      h_ctx.dx0 = enzo::Real(1.0);
      h_ctx.dxhalf0 = enzo::Real(0.5);
      h_ctx.Volume_inv = enzo::Coord(1.0);
      h_ctx.Area_inv = enzo::Coord(1.0);
      h_ctx.MinimumPhotonFlux = min_flux;
      h_ctx.all_self_marker = 1;
      h_ctx.field_stride = ncells;
      h_ctx.f_dens = 0;
      h_ctx.f_hi = 1;
      h_ctx.f_h2i = 2;
      h_ctx.f_hm = 3;
      h_ctx.f_kph0 = 4;
      h_ctx.f_gamma = 5;
      h_ctx.f_kdissH2I = 6;
      h_ctx.f_kphHM = 7;
      h_ctx.f_hei = 8;
      h_ctx.f_heii = 9;

      PhotonPackageSoA q_in;
      PhotonRaySlot ray{};
      ray.Photons = enzo::Real(1.0e20);
      ray.Radius = enzo::Coord(0.0);
      ray.SourcePositionX = enzo::Coord(0.5);
      ray.SourcePositionY = enzo::Coord(ny * 0.5);
      ray.SourcePositionZ = enzo::Coord(nz * 0.5);
      ray.ipix = best_ipix;
      ray.level = 3;
      ray.Type = ray_type;
      ray.Energy = ray_energy;
      ray.CrossSection = ray_xsec;
      ray.ColumnDensity = enzo::Real(0.0);
      ray.EmissionTimeInterval = enzo::Coord(1.0e-3);
      ray.EmissionTime = enzo::Coord(0.0);
      ray.CurrentTime = enzo::Coord(0.0);
      ray.SuperSourceID = -1;
      ray.GridFlatID = 0;
      q_in.append(ray);

      std::int32_t h_cnt[enzo_rt::kNumCounters] = {};
      std::uint8_t h_gt[1] = {0}, h_kt[1] = {0};
      PhotonPackageSoA q_nxt;
      q_nxt.clear();

      if (on_dev) {
        const std::size_t slab_bytes = slab.size() * sizeof(enzo::Real);
        const std::size_t temp_bytes = temp_buf.size() * sizeof(enzo::Real);
        auto *d_slab = static_cast<enzo::Real *>(enzo::device_pool::alloc_device_slab(slab_bytes));
        auto *d_temp = static_cast<enzo::Real *>(enzo::device_pool::alloc_device_slab(temp_bytes));
        enzo::device_pool::memcpy_h2d(d_slab, slab.data(), slab_bytes, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        enzo::device_pool::memcpy_h2d(d_temp, temp_buf.data(), temp_bytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
        h_ctx.d_baryon_slab = d_slab;
        h_ctx.d_temp_h2_shield = d_temp;

        auto *d_prm = static_cast<enzo_rt::MorayStepParams *>(
            enzo::device_pool::alloc_device_slab(sizeof(prm)));
        auto *d_ctx = static_cast<enzo_rt::RTDeviceGridCtx *>(
            enzo::device_pool::alloc_device_slab(sizeof(h_ctx)));
        auto *d_cnt =
            static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(h_cnt)));
        auto *d_gt = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(1));
        auto *d_kt = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(1));
        enzo::device_pool::memcpy_h2d(d_prm, &prm, sizeof(prm), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_ctx, &h_ctx, sizeof(h_ctx), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_cnt, h_cnt, sizeof(h_cnt), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_gt, h_gt, 1, 0, enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_h2d(d_kt, h_kt, 1, 0, enzo::target::FieldGroupIndex::kCount);

        enzo_rt::DevicePhotonQueue dq_cur, dq_nxt;
        dq_cur.upload_from_host(q_in, 0, 1);
        dq_nxt.ensure_capacity(16);
        dq_nxt.rebind_full_capacity();
        PhotonSoAView empty_v;
        enzo_rt::RunMorayWavefrontStepDevice(
            prm, d_prm, d_ctx, 1, enzo_rt::make_const_view(dq_cur.d_view), dq_nxt.d_view,
            static_cast<std::int32_t>(dq_nxt.capacity), empty_v, 0, empty_v, 0, empty_v, 0, d_cnt,
            d_gt, d_kt, false, nullptr);
        enzo::device_pool::memcpy_d2h(h_cnt, d_cnt, sizeof(h_cnt), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        enzo::device_pool::memcpy_d2h(slab.data(), d_slab, slab_bytes, 0,
                                      enzo::target::FieldGroupIndex::kBaryons);
        dq_cur.release();
        dq_nxt.release();
        enzo::device_pool::free_device_slab(d_kt, 1);
        enzo::device_pool::free_device_slab(d_gt, 1);
        enzo::device_pool::free_device_slab(d_cnt, sizeof(h_cnt));
        enzo::device_pool::free_device_slab(d_ctx, sizeof(h_ctx));
        enzo::device_pool::free_device_slab(d_prm, sizeof(prm));
        enzo::device_pool::free_device_slab(d_temp, temp_bytes);
        enzo::device_pool::free_device_slab(d_slab, slab_bytes);
      } else {
        h_ctx.d_baryon_slab = slab.data();
        h_ctx.d_temp_h2_shield = temp_buf.data();
        q_nxt.reserve(16);
        q_nxt.set_size_unchecked(16);
        PhotonSoAView empty_v;
        enzo_rt::RunMorayWavefrontStepDevice(prm, &prm, &h_ctx, 1, q_in.const_view(), q_nxt.view(),
                                             16, empty_v, 0, empty_v, 0, empty_v, 0, h_cnt, h_gt,
                                             h_kt, false, nullptr);
      }
      REQUIRE(h_cnt[enzo_rt::kCntErr] == 0);

      const int out_field =
          (ray_type == enzo_rt::kPhotonHI) ? 4 : ((ray_type == enzo_rt::kPhotonLW) ? 6 : 7);
      out_max_i_hit = -1;
      out_cells_hit = 0;
      for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            const int idx = (k * ny + j) * nx + i;
            if (slab[static_cast<std::size_t>(out_field) * ncells + idx] > enzo::Real(0.0)) {
              out_cells_hit++;
              if (i > out_max_i_hit) {
                out_max_i_hit = i;
              }
            }
          }
        }
      }
    };

    {
      const bool on_dev = use_dev;
      int max_i = -1, n_hit = 0;

      // (a) Huge MinimumPhotonFlux deletes HI immediately, while LW and IR cross the full grid.
      run_single_ray_case(enzo_rt::kPhotonHI, enzo::Real(16.0), sig_hi, enzo::Real(1.0e30),
                          enzo::Real(1.0e-6), enzo::Real(1.0e-6), enzo::Real(1.0e-6), 1, 1, on_dev,
                          max_i, n_hit);
      REQUIRE(max_i == 0 && n_hit == 1);

      run_single_ray_case(enzo_rt::kPhotonLW, enzo::Real(12.8), sigmaH2I_LW, enzo::Real(1.0e30),
                          enzo::Real(1.0e-6), enzo::Real(1.0e-6), enzo::Real(1.0e-6), 1, 1, on_dev,
                          max_i, n_hit);
      REQUIRE(max_i == 15);

      run_single_ray_case(enzo_rt::kPhotonIR, enzo::Real(2.0), sig_ir, enzo::Real(1.0e30),
                          enzo::Real(1.0e-6), enzo::Real(1.0e-6), enzo::Real(1.0e-6), 1, 1, on_dev,
                          max_i, n_hit);
      REQUIRE(max_i == 15);

      // (b) WG11-shielded LW with dN_H2 = 1.5e21 cm^-2 per cell (>500x legacy 2.7e18 kill):
      //     must penetrate >= 3 cells (f_sh > 1e-6) and retire cleanly once f_sh < 1e-6.
      run_single_ray_case(enzo_rt::kPhotonLW, enzo::Real(12.8), sigmaH2I_LW, enzo::Real(0.0),
                          enzo::Real(1.0e-6), enzo::Real(1.5e3), enzo::Real(1.0e-6), 1, 1, on_dev,
                          max_i, n_hit);
      REQUIRE(max_i >= 2 && max_i <= 6);

      // (c) IR with tau_IR = 4.0 per cell: must penetrate 3 cells (tau = 12 > 10) and retire.
      const enzo::Real n_hm_tau4 = static_cast<enzo::Real>(4.0 / (sig_ir * 1.0e18));
      run_single_ray_case(enzo_rt::kPhotonIR, enzo::Real(2.0), sig_ir, enzo::Real(0.0),
                          enzo::Real(1.0e-6), enzo::Real(1.0e-6), n_hm_tau4, 1, 1, on_dev, max_i,
                          n_hit);
      REQUIRE(max_i >= 2 && max_i <= 4);
    }
  }

  std::puts("test_photon_soa_dda PASSED");
  return 0;
}
