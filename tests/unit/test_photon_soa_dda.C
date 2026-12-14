#if !defined(USE_HDF4) && !defined(ENZO_NO_HDF5)
#include <hdf5.h>
#endif

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "EnzoTypes.h"
#include "GroupPhotonList.h"
#include "PhotonPackage.h"
#include "RadiativeTransferHealpixRoutines64.h"
#include "RadiativeTransferRayTables.h"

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
  const enzo::Int n = 16;
  const enzo::Int gs[3] = {3, 3, 3};
  const enzo::Int ge[3] = {3 + n - 1, 3 + n - 1, 3 + n - 1};
  const enzo::Int dim[3] = {n + 6, n + 6, n + 6};
  const enzo::Int offset[3] = {1, dim[0], dim[0] * dim[1]};
  const enzo::Coord dx[3] = {enzo::Coord(1.0) / n, enzo::Coord(1.0) / n, enzo::Coord(1.0) / n};
  const enzo::Coord inv_dx[3] = {enzo::Coord(n), enzo::Coord(n), enzo::Coord(n)};
  const enzo::Coord dxhalf[3] = {enzo::Coord(0.5) * dx[0], enzo::Coord(0.5) * dx[1],
                                 enzo::Coord(0.5) * dx[2]};

  enzo::Coord r_init[3];
  enzo::Int gidx[3];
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

int main() {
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
    const enzo::Int gs[3] = {3, 3, 3};
    const enzo::Int dim[3] = {10, 10, 10};

    const enzo::Coord p_in[3] = {enzo::Coord(0.5), enzo::Coord(0.26), enzo::Coord(0.99)};
    enzo::Int gidx[3];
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

  std::puts("test_photon_soa_dda PASSED");
  return 0;
}
