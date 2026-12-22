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
        const PendingMirrorPatchPOD p = h_patches[i];
        const int s = p.slot;
        if (s < 0) {
          continue;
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
      return;
    }

    enzo::device_pool::ScopedStagingBuffer stage(patch_bytes);
    std::memcpy(stage.host(), h_patches, patch_bytes);
    stage.upload(patch_bytes, 0, enzo::target::FieldGroupIndex::kParticles);
    const auto *d_patches = reinterpret_cast<const PendingMirrorPatchPOD *>(stage.device());

#pragma omp target teams distribute parallel for is_device_ptr( \
        d_patches, d_px, d_py, d_pz, d_vx, d_vy, d_vz, d_mass, d_type, d_a0, d_a1, d_a2)
    for (int i = 0; i < num_patches; ++i) {
      const PendingMirrorPatchPOD p = d_patches[i];
      const int s = p.slot;
      if (s < 0) {
        continue;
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
    return;
  }
#endif

  // Host fallback when GPU target offload is inactive.
  for (int i = 0; i < num_patches; ++i) {
    const PendingMirrorPatchPOD &p = h_patches[i];
    const int s = p.slot;
    if (s < 0) {
      continue;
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
}

}  // namespace enzo::particles
