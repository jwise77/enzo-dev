/***********************************************************************
/
/  OPENMP TARGET DEVICE KERNELS FOR RANKPARTICLESTORE
/
/  PURPOSE:
/    Applies queued PendingMirrorPatchPOD updates directly to device-
/    resident RankParticleStore SoA channels without bouncing full
/    particle slabs between device and host.
/
************************************************************************/

#include <cstddef>
#include <cstring>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "particles/RankParticleStore.h"

namespace enzo::particles {

ENZO_BEGIN_DECLARE_TARGET
namespace {

inline void apply_single_mirror_patch(const PendingMirrorPatchPOD &p, int ndim, int nattr,
                                      Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_vx, Real *d_vy,
                                      Real *d_vz, Real *d_mass, int *d_type, Real *d_a0, Real *d_a1,
                                      Real *d_a2) noexcept {
  const int s = p.slot;
  if (s < 0) {
    return;
  }
  if (d_px != nullptr && ndim > 0) {
    d_px[s] = p.pos[0];
  }
  if (d_py != nullptr && ndim > 1) {
    d_py[s] = p.pos[1];
  }
  if (d_pz != nullptr && ndim > 2) {
    d_pz[s] = p.pos[2];
  }
  if (d_vx != nullptr && ndim > 0) {
    d_vx[s] = p.vel[0];
  }
  if (d_vy != nullptr && ndim > 1) {
    d_vy[s] = p.vel[1];
  }
  if (d_vz != nullptr && ndim > 2) {
    d_vz[s] = p.vel[2];
  }
  if (d_mass != nullptr) {
    d_mass[s] = p.mass;
  }
  if (d_type != nullptr) {
    d_type[s] = p.type;
  }
  if (d_a0 != nullptr && nattr > 0) {
    d_a0[s] = p.attr[0];
  }
  if (d_a1 != nullptr && nattr > 1) {
    d_a1[s] = p.attr[1];
  }
  if (d_a2 != nullptr && nattr > 2) {
    d_a2[s] = p.attr[2];
  }
}

}  // namespace
ENZO_END_DECLARE_TARGET

void ApplyPendingMirrorPatchesDevice(const PendingMirrorPatchPOD *h_patches, int num_patches,
                                     int ndim, int nattr, Coord *d_px, Coord *d_py, Coord *d_pz,
                                     Real *d_vx, Real *d_vy, Real *d_vz, Real *d_mass, int *d_type,
                                     Real *d_a0, Real *d_a1, Real *d_a2) {
  if (h_patches == nullptr || num_patches <= 0) {
    return;
  }

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const std::size_t patch_bytes =
        static_cast<std::size_t>(num_patches) * sizeof(PendingMirrorPatchPOD);
    if (enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for
      for (int i = 0; i < num_patches; ++i) {
        apply_single_mirror_patch(h_patches[i], ndim, nattr, d_px, d_py, d_pz, d_vx, d_vy, d_vz,
                                  d_mass, d_type, d_a0, d_a1, d_a2);
      }
      return;
    }

    enzo::device_pool::ScopedStagingBuffer stage(patch_bytes);
    std::memcpy(stage.host(), h_patches, patch_bytes);
    stage.upload(patch_bytes, 0, enzo::target::FieldGroupIndex::kParticles);
    const auto *d_patches = reinterpret_cast<const PendingMirrorPatchPOD *>(stage.device());

#pragma omp target teams distribute parallel for is_device_ptr( \
        d_patches, d_px, d_py, d_pz, d_vx, d_vy, d_vz, d_mass, d_type, d_a0, d_a1, d_a2)
    for (int i = 0; i < num_patches; ++i) {
      apply_single_mirror_patch(d_patches[i], ndim, nattr, d_px, d_py, d_pz, d_vx, d_vy, d_vz,
                                d_mass, d_type, d_a0, d_a1, d_a2);
    }
    return;
  }
#endif

  // Host fallback when GPU target offload is inactive.
  for (int i = 0; i < num_patches; ++i) {
    apply_single_mirror_patch(h_patches[i], ndim, nattr, d_px, d_py, d_pz, d_vx, d_vy, d_vz, d_mass,
                              d_type, d_a0, d_a1, d_a2);
  }
}

void GatherSpecialStarStatesDevice(const int *h_slots, int num_slots, int level, int ndim,
                                   int nattr, const Coord *d_px, const Coord *d_py,
                                   const Coord *d_pz, const Real *d_vx, const Real *d_vy,
                                   const Real *d_vz, const Real *d_mass, const Real *d_a0,
                                   const Real *d_a1, const Real *d_a2,
                                   SpecialStarStatePOD *h_out) {
  if (h_slots == nullptr || h_out == nullptr || num_slots <= 0) {
    return;
  }
  const int na = (nattr < 3) ? nattr : 3;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    const std::size_t idx_bytes = static_cast<std::size_t>(num_slots) * sizeof(int);
    const std::size_t idx_aligned = (idx_bytes + 63u) & ~static_cast<std::size_t>(63u);
    const std::size_t out_bytes =
        static_cast<std::size_t>(num_slots) * sizeof(SpecialStarStatePOD);
    enzo::device_pool::ScopedStagingBuffer stg(idx_aligned + out_bytes);
    auto *h_s = reinterpret_cast<int *>(stg.host());
    auto *d_s = reinterpret_cast<int *>(stg.device());
    auto *h_o = reinterpret_cast<SpecialStarStatePOD *>(stg.host() + idx_aligned);
    auto *d_o = reinterpret_cast<SpecialStarStatePOD *>(stg.device() + idx_aligned);
    std::memcpy(h_s, h_slots, idx_bytes);
    stg.upload_slice(0, idx_bytes, level, grp);

    const Coord *px = (ndim > 0) ? d_px : nullptr;
    const Coord *py = (ndim > 1) ? d_py : nullptr;
    const Coord *pz = (ndim > 2) ? d_pz : nullptr;
    const Real *vx = (ndim > 0) ? d_vx : nullptr;
    const Real *vy = (ndim > 1) ? d_vy : nullptr;
    const Real *vz = (ndim > 2) ? d_vz : nullptr;
    const Real *a0 = (na > 0) ? d_a0 : nullptr;
    const Real *a1 = (na > 1) ? d_a1 : nullptr;
    const Real *a2 = (na > 2) ? d_a2 : nullptr;
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(128) device(dev) \
    is_device_ptr(d_s, d_o, px, py, pz, vx, vy, vz, d_mass, a0, a1, a2)
    for (int k = 0; k < num_slots; ++k) {
      const int s = d_s[k];
      SpecialStarStatePOD r{};
      r.pos[0] = (px != nullptr) ? px[s] : Coord(0);
      r.pos[1] = (py != nullptr) ? py[s] : Coord(0);
      r.pos[2] = (pz != nullptr) ? pz[s] : Coord(0);
      r.vel[0] = (vx != nullptr) ? vx[s] : Real(0);
      r.vel[1] = (vy != nullptr) ? vy[s] : Real(0);
      r.vel[2] = (vz != nullptr) ? vz[s] : Real(0);
      r.mass = (d_mass != nullptr) ? d_mass[s] : Real(0);
      r.attr[0] = (a0 != nullptr) ? a0[s] : Real(0);
      r.attr[1] = (a1 != nullptr) ? a1[s] : Real(0);
      r.attr[2] = (a2 != nullptr) ? a2[s] : Real(0);
      r.num_attrs = nattr;
      r.valid = 1;
      d_o[k] = r;
    }
    stg.download_slice(idx_aligned, out_bytes, level, grp);
    std::memcpy(h_out, h_o, out_bytes);
    return;
  }
#endif
  for (int k = 0; k < num_slots; ++k) {
    const int s = h_slots[k];
    SpecialStarStatePOD r{};
    r.pos[0] = (ndim > 0 && d_px != nullptr) ? d_px[s] : Coord(0);
    r.pos[1] = (ndim > 1 && d_py != nullptr) ? d_py[s] : Coord(0);
    r.pos[2] = (ndim > 2 && d_pz != nullptr) ? d_pz[s] : Coord(0);
    r.vel[0] = (ndim > 0 && d_vx != nullptr) ? d_vx[s] : Real(0);
    r.vel[1] = (ndim > 1 && d_vy != nullptr) ? d_vy[s] : Real(0);
    r.vel[2] = (ndim > 2 && d_vz != nullptr) ? d_vz[s] : Real(0);
    r.mass = (d_mass != nullptr) ? d_mass[s] : Real(0);
    r.attr[0] = (na > 0 && d_a0 != nullptr) ? d_a0[s] : Real(0);
    r.attr[1] = (na > 1 && d_a1 != nullptr) ? d_a1[s] : Real(0);
    r.attr[2] = (na > 2 && d_a2 != nullptr) ? d_a2[s] : Real(0);
    r.num_attrs = nattr;
    r.valid = 1;
    h_out[k] = r;
  }
}

namespace {

template <typename T>
void copy_old_grid_channel_slices_device(T *d_tmp, const T *d_src,
                                         [[maybe_unused]] const DeviceSpliceGridRangePOD *d_ranges,
                                         int num_ranges, int prefix_particles,
                                         int old_suffix_count) {
  if (d_tmp == nullptr || d_src == nullptr || old_suffix_count <= 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_src, d_ranges)
    for (int r = 0; r < num_ranges; ++r) {
      const DeviceSpliceGridRangePOD rg = d_ranges[r];
      const int dst0 = rg.new_begin - prefix_particles;
      for (int k = 0; k < rg.old_count; ++k) {
        d_tmp[dst0 + k] = d_src[rg.old_begin + k];
      }
    }
    return;
  }
#endif
  for (int r = 0; r < num_ranges; ++r) {
    const DeviceSpliceGridRangePOD rg = d_ranges[r];
    const int dst0 = rg.new_begin - prefix_particles;
    for (int k = 0; k < rg.old_count; ++k) {
      d_tmp[dst0 + k] = d_src[rg.old_begin + k];
    }
  }
}

ENZO_BEGIN_DECLARE_TARGET

struct ExtractAppendPos {
  int dim;
  Coord operator()(const DeviceAppendRecordPOD &rec) const noexcept { return rec.pos[dim]; }
};

struct ExtractAppendVel {
  int dim;
  Real operator()(const DeviceAppendRecordPOD &rec) const noexcept { return rec.vel[dim]; }
};

struct ExtractAppendMass {
  Real operator()(const DeviceAppendRecordPOD &rec) const noexcept { return rec.mass; }
};

struct ExtractAppendId {
  PINT operator()(const DeviceAppendRecordPOD &rec) const noexcept { return rec.id; }
};

struct ExtractAppendType {
  int operator()(const DeviceAppendRecordPOD &rec) const noexcept { return rec.type; }
};

struct ExtractAppendAttr {
  int attr;
  Real operator()(const DeviceAppendRecordPOD &rec) const noexcept { return rec.attr[attr]; }
};

ENZO_END_DECLARE_TARGET

template <typename ElemT, typename ExtractFn>
void splice_channel_device(ElemT *d_chan, void *d_tmp_raw, const DeviceSpliceGridRangePOD *h_ranges,
                           const DeviceSpliceGridRangePOD *d_ranges, int num_ranges,
                           const DeviceAppendRecordPOD *h_ordered_appends,
                           [[maybe_unused]] const DeviceAppendRecordPOD *d_apps, int num_appends,
                           int prefix_particles, int old_suffix_count, std::size_t n_new_sz,
                           ExtractFn extract) {
  if (d_chan == nullptr) {
    return;
  }
  auto *d_tmp = static_cast<ElemT *>(d_tmp_raw);
  copy_old_grid_channel_slices_device<ElemT>(d_tmp, d_chan, d_ranges, num_ranges, prefix_particles,
                                             old_suffix_count);
  if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
      for (int r = 0; r < num_ranges; ++r) {
        const DeviceSpliceGridRangePOD rg = d_ranges[r];
        const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
        for (int k = 0; k < rg.app_count; ++k) {
          d_tmp[dst0 + k] = extract(d_apps[rg.app_begin + k]);
        }
      }
    } else
#endif
    {
      for (int r = 0; r < num_ranges; ++r) {
        const DeviceSpliceGridRangePOD rg = h_ranges[r];
        const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
        for (int k = 0; k < rg.app_count; ++k) {
          d_tmp[dst0 + k] = extract(h_ordered_appends[rg.app_begin + k]);
        }
      }
    }
  }
  enzo::device_pool::memcpy_d2d(d_chan + prefix_particles, d_tmp, n_new_sz * sizeof(ElemT));
}

inline constexpr std::size_t align256_dev_ops(std::size_t off) noexcept {
  return (off + 255u) & ~std::size_t(255u);
}

}  // namespace

void SpliceAppendsIntoDeviceStore(int prefix_particles, int old_suffix_count, int new_suffix_count,
                                  int ndim, int nattr, const DeviceSpliceGridRangePOD *h_ranges,
                                  int num_ranges, const DeviceAppendRecordPOD *h_ordered_appends,
                                  int num_appends, Coord *d_px, Coord *d_py, Coord *d_pz,
                                  Real *d_vx, Real *d_vy, Real *d_vz, Real *d_mass, PINT *d_id,
                                  int *d_type, Real *const *d_attrs) {
  if (new_suffix_count <= 0 || num_ranges <= 0 || h_ranges == nullptr) {
    return;
  }

  const std::size_t n_new_sz = static_cast<std::size_t>(new_suffix_count);
  const std::size_t max_elem =
      (sizeof(Coord) > sizeof(Real) ? sizeof(Coord) : sizeof(Real)) > sizeof(PINT)
          ? (sizeof(Coord) > sizeof(Real) ? sizeof(Coord) : sizeof(Real))
          : sizeof(PINT);
  const std::size_t tmp_bytes = n_new_sz * max_elem;
  void *d_tmp_raw = enzo::device_pool::alloc_device_slab(tmp_bytes);

  const std::size_t rg_bytes =
      static_cast<std::size_t>(num_ranges) * sizeof(DeviceSpliceGridRangePOD);
  const std::size_t app_cnt_sz = static_cast<std::size_t>(num_appends > 0 ? num_appends : 1);
  const std::size_t off_rg = 0;
  const std::size_t off_ap = align256_dev_ops(rg_bytes);
  const std::size_t stage_bytes =
      align256_dev_ops(off_ap + app_cnt_sz * sizeof(DeviceAppendRecordPOD));

  enzo::device_pool::ScopedStagingBuffer stage(stage_bytes);
  auto *hp = static_cast<std::uint8_t *>(stage.host());
  std::memcpy(hp + off_rg, h_ranges, rg_bytes);
  if (num_appends > 0 && h_ordered_appends != nullptr) {
    std::memcpy(hp + off_ap, h_ordered_appends,
                static_cast<std::size_t>(num_appends) * sizeof(DeviceAppendRecordPOD));
  }
  stage.upload(stage_bytes, 0, enzo::target::FieldGroupIndex::kParticles);
  const auto *dp = static_cast<const std::uint8_t *>(stage.device());
  const auto *d_ranges = reinterpret_cast<const DeviceSpliceGridRangePOD *>(dp + off_rg);
  const auto *d_apps = reinterpret_cast<const DeviceAppendRecordPOD *>(dp + off_ap);

  Coord *pos_ch[3] = {d_px, d_py, d_pz};
  Real *vel_ch[3] = {d_vx, d_vy, d_vz};
  for (int dim = 0; dim < ndim && dim < 3; ++dim) {
    splice_channel_device(pos_ch[dim], d_tmp_raw, h_ranges, d_ranges, num_ranges, h_ordered_appends,
                          d_apps, num_appends, prefix_particles, old_suffix_count, n_new_sz,
                          ExtractAppendPos{dim});
    splice_channel_device(vel_ch[dim], d_tmp_raw, h_ranges, d_ranges, num_ranges, h_ordered_appends,
                          d_apps, num_appends, prefix_particles, old_suffix_count, n_new_sz,
                          ExtractAppendVel{dim});
  }

  splice_channel_device(d_mass, d_tmp_raw, h_ranges, d_ranges, num_ranges, h_ordered_appends,
                        d_apps, num_appends, prefix_particles, old_suffix_count, n_new_sz,
                        ExtractAppendMass{});
  splice_channel_device(d_id, d_tmp_raw, h_ranges, d_ranges, num_ranges, h_ordered_appends, d_apps,
                        num_appends, prefix_particles, old_suffix_count, n_new_sz,
                        ExtractAppendId{});
  splice_channel_device(d_type, d_tmp_raw, h_ranges, d_ranges, num_ranges, h_ordered_appends,
                        d_apps, num_appends, prefix_particles, old_suffix_count, n_new_sz,
                        ExtractAppendType{});

  if (d_attrs != nullptr) {
    const int na =
        (nattr < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) ? nattr : MAX_NUMBER_OF_PARTICLE_ATTRIBUTES;
    for (int a = 0; a < na; ++a) {
      splice_channel_device(d_attrs[a], d_tmp_raw, h_ranges, d_ranges, num_ranges,
                            h_ordered_appends, d_apps, num_appends, prefix_particles,
                            old_suffix_count, n_new_sz, ExtractAppendAttr{a});
    }
  }

  enzo::device_pool::free_device_slab(d_tmp_raw, tmp_bytes);
}

}  // namespace enzo::particles
