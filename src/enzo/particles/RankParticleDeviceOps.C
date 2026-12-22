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
  [[maybe_unused]] const auto *d_apps =
      reinterpret_cast<const DeviceAppendRecordPOD *>(dp + off_ap);

  auto splice_coord = [&](Coord *d_chan, int dim) {
    if (d_chan == nullptr || dim >= ndim) {
      return;
    }
    auto *d_tmp = static_cast<Coord *>(d_tmp_raw);
    copy_old_grid_channel_slices_device<Coord>(d_tmp, d_chan, d_ranges, num_ranges,
                                               prefix_particles, old_suffix_count);
    if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = d_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = d_apps[rg.app_begin + k].pos[dim];
          }
        }
      } else
#endif
      {
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = h_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = h_ordered_appends[rg.app_begin + k].pos[dim];
          }
        }
      }
    }
    enzo::device_pool::memcpy_d2d(d_chan + prefix_particles, d_tmp, n_new_sz * sizeof(Coord));
  };

  auto splice_vel = [&](Real *d_chan, int dim) {
    if (d_chan == nullptr || dim >= ndim) {
      return;
    }
    auto *d_tmp = static_cast<Real *>(d_tmp_raw);
    copy_old_grid_channel_slices_device<Real>(d_tmp, d_chan, d_ranges, num_ranges, prefix_particles,
                                              old_suffix_count);
    if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = d_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = d_apps[rg.app_begin + k].vel[dim];
          }
        }
      } else
#endif
      {
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = h_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = h_ordered_appends[rg.app_begin + k].vel[dim];
          }
        }
      }
    }
    enzo::device_pool::memcpy_d2d(d_chan + prefix_particles, d_tmp, n_new_sz * sizeof(Real));
  };

  splice_coord(d_px, 0);
  splice_coord(d_py, 1);
  splice_coord(d_pz, 2);
  splice_vel(d_vx, 0);
  splice_vel(d_vy, 1);
  splice_vel(d_vz, 2);

  if (d_mass != nullptr) {
    auto *d_tmp = static_cast<Real *>(d_tmp_raw);
    copy_old_grid_channel_slices_device<Real>(d_tmp, d_mass, d_ranges, num_ranges, prefix_particles,
                                              old_suffix_count);
    if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = d_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = d_apps[rg.app_begin + k].mass;
          }
        }
      } else
#endif
      {
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = h_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = h_ordered_appends[rg.app_begin + k].mass;
          }
        }
      }
    }
    enzo::device_pool::memcpy_d2d(d_mass + prefix_particles, d_tmp, n_new_sz * sizeof(Real));
  }

  if (d_id != nullptr) {
    auto *d_tmp = static_cast<PINT *>(d_tmp_raw);
    copy_old_grid_channel_slices_device<PINT>(d_tmp, d_id, d_ranges, num_ranges, prefix_particles,
                                              old_suffix_count);
    if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = d_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = d_apps[rg.app_begin + k].id;
          }
        }
      } else
#endif
      {
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = h_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = h_ordered_appends[rg.app_begin + k].id;
          }
        }
      }
    }
    enzo::device_pool::memcpy_d2d(d_id + prefix_particles, d_tmp, n_new_sz * sizeof(PINT));
  }

  if (d_type != nullptr) {
    auto *d_tmp = static_cast<int *>(d_tmp_raw);
    copy_old_grid_channel_slices_device<int>(d_tmp, d_type, d_ranges, num_ranges, prefix_particles,
                                             old_suffix_count);
    if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = d_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = d_apps[rg.app_begin + k].type;
          }
        }
      } else
#endif
      {
        for (int r = 0; r < num_ranges; ++r) {
          const DeviceSpliceGridRangePOD rg = h_ranges[r];
          const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
          for (int k = 0; k < rg.app_count; ++k) {
            d_tmp[dst0 + k] = h_ordered_appends[rg.app_begin + k].type;
          }
        }
      }
    }
    enzo::device_pool::memcpy_d2d(d_type + prefix_particles, d_tmp, n_new_sz * sizeof(int));
  }

  if (d_attrs != nullptr) {
    const int na =
        (nattr < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) ? nattr : MAX_NUMBER_OF_PARTICLE_ATTRIBUTES;
    for (int a = 0; a < na; ++a) {
      Real *d_chan = d_attrs[a];
      if (d_chan == nullptr) {
        continue;
      }
      auto *d_tmp = static_cast<Real *>(d_tmp_raw);
      copy_old_grid_channel_slices_device<Real>(d_tmp, d_chan, d_ranges, num_ranges,
                                                prefix_particles, old_suffix_count);
      if (num_appends > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
        if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for is_device_ptr(d_tmp, d_ranges, d_apps)
          for (int r = 0; r < num_ranges; ++r) {
            const DeviceSpliceGridRangePOD rg = d_ranges[r];
            const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
            for (int k = 0; k < rg.app_count; ++k) {
              d_tmp[dst0 + k] = d_apps[rg.app_begin + k].attr[a];
            }
          }
        } else
#endif
        {
          for (int r = 0; r < num_ranges; ++r) {
            const DeviceSpliceGridRangePOD rg = h_ranges[r];
            const int dst0 = (rg.new_begin - prefix_particles) + rg.old_count;
            for (int k = 0; k < rg.app_count; ++k) {
              d_tmp[dst0 + k] = h_ordered_appends[rg.app_begin + k].attr[a];
            }
          }
        }
      }
      enzo::device_pool::memcpy_d2d(d_chan + prefix_particles, d_tmp, n_new_sz * sizeof(Real));
    }
  }

  enzo::device_pool::free_device_slab(d_tmp_raw, tmp_bytes);
}

}  // namespace enzo::particles
