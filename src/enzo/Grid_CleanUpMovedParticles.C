/***********************************************************************
/
/  GRID CLASS (CLEAN UP THE PARTICLE LIST AFTER A MOVE)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

//

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cstdint>
#include <stdio.h>
#include <string.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "particles/RankParticleStore.h"

int grid::CleanUpMovedParticles() {
  /* If there are no particles to clean up, we're done. */

  if (NumberOfParticles == 0)
    return SUCCESS;

  if (this->IsStoreBackedParticleSlice() && ProcessorNumber == MyProcessorNumber) {
    auto &store = enzo::particles::RankParticleStore::instance();
    const int lvl = this->GetStoreGridLevel();
#ifdef _OPENMP
    const bool in_omp = (omp_in_parallel() != 0);
#else
    const bool in_omp = false;
#endif
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() && !in_omp &&
        store.level_residency(lvl) == enzo::target::Residency::kDeviceValid) {
      store.flush_pending_device_mirrors();
      const Real *d_pm = this->GetDeviceParticleMass();
      const int *d_pt = this->GetDeviceParticleType();
      if (d_pm != nullptr && d_pt != nullptr) {
        const int npart = NumberOfParticles;
        const Real undef_v = static_cast<Real>(FLOAT_UNDEFINED);
        const int del_type = enzo::particles::kDeletedParticleType;
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        const int n_deleted =
            enzo::exec::parallel_reduce_sum<int>(npart, int(0), pol, [=](int idx) -> int {
              return (d_pt[idx] == del_type || d_pm[idx] == undef_v || d_pm[idx] < Real(0))
                         ? int(1)
                         : int(0);
            });
        if (n_deleted == 0) {
          return SUCCESS;
        }
      }
    }

    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    const int slice_begin = this->GetParticleSliceBegin();
    bool any_deleted = false;
    for (int i = 0; i < NumberOfParticles; i++) {
      if (ParticleType[i] == enzo::particles::kDeletedParticleType ||
          ParticleMass[i] == FLOAT_UNDEFINED || ParticleMass[i] < Real(0)) {
        any_deleted = true;
        break;
      }
    }
    if (!any_deleted) {
      return SUCCESS;
    }

    for (int i = 0; i < NumberOfParticles; i++) {
      if (ParticleType[i] == enzo::particles::kDeletedParticleType ||
          ParticleMass[i] == FLOAT_UNDEFINED || ParticleMass[i] < Real(0)) {
        store.mark_deleted_slot(slice_begin + i, nullptr, false);
      }
    }
    store.flush_mutations(lvl);
    return SUCCESS;
  }

#ifdef _OPENMP
  const bool in_host_omp = (omp_in_parallel() != 0);
#else
  const bool in_host_omp = false;
#endif
  const bool particles_only_on_device =
      (DeviceState_.residency(enzo::target::FieldGroupIndex::kParticles) ==
       enzo::target::Residency::kDeviceValid);

  if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber &&
      particles_only_on_device && !in_host_omp) {
    this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    const Real *d_pm = this->GetDeviceParticleMass();
    const int npart = NumberOfParticles;
    const Real undef_v = static_cast<Real>(FLOAT_UNDEFINED);
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    const int n_stay = enzo::exec::parallel_reduce_sum<int>(
        npart, int(0), pol,
        [=](int idx) -> int { return (d_pm[idx] != undef_v) ? int(1) : int(0); });

    if (n_stay == npart) {
      return SUCCESS;
    }
    if (n_stay == 0) {
      this->DeleteParticles();
      NumberOfParticles = 0;
      return SUCCESS;
    }

    constexpr int kBlock = 256;
    const int nblocks = (npart + kBlock - 1) / kBlock;
    const std::size_t blk_bytes = static_cast<std::size_t>(nblocks) * sizeof(int);
    std::vector<int> h_blk(static_cast<std::size_t>(nblocks), 0);
    int *d_blk = enzo::target::unified_memory_compiled()
                     ? h_blk.data()
                     : static_cast<int *>(enzo::device_pool::alloc_device_slab(blk_bytes));

    enzo::exec::parallel_for_1d(nblocks, pol, [=](int b) {
      const int s = b * kBlock;
      const int e = enzo::min(s + kBlock, npart);
      int c = 0;
      for (int idx = s; idx < e; ++idx) {
        if (d_pm[idx] != undef_v)
          c++;
      }
      d_blk[b] = c;
    });

    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_d2h(h_blk.data(), d_blk, blk_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    int off = 0;
    for (int b = 0; b < nblocks; ++b) {
      const int c = h_blk[static_cast<std::size_t>(b)];
      h_blk[static_cast<std::size_t>(b)] = off;
      off += c;
    }
    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_h2d(d_blk, h_blk.data(), blk_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    const int rank = GridRank;
    const int nattr = NumberOfParticleAttributes;
    const FLOAT *d_px = this->GetDeviceParticlePosition(0);
    const FLOAT *d_py = (rank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
    const FLOAT *d_pz = (rank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
    const Real *d_vx = this->GetDeviceParticleVelocity(0);
    const Real *d_vy = (rank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
    const Real *d_vz = (rank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
    const PINT *d_pn = this->GetDeviceParticleNumber();
    const int *d_pt = this->GetDeviceParticleType();
    struct ClnAttrPtrs {
      Real *p[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    };
    ClnAttrPtrs old_a{}, new_a{};
    for (int a = 0; a < nattr; ++a)
      old_a.p[a] = this->GetDeviceParticleAttribute(a);

    const std::size_t cap_bytes = ParticleSlabBytes_;
    std::uint8_t *d_new_slab =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(cap_bytes));
    FLOAT *npx = reinterpret_cast<FLOAT *>(d_new_slab + ParticlePosOffsetBytes_[0]);
    FLOAT *npy =
        (rank > 1) ? reinterpret_cast<FLOAT *>(d_new_slab + ParticlePosOffsetBytes_[1]) : nullptr;
    FLOAT *npz =
        (rank > 2) ? reinterpret_cast<FLOAT *>(d_new_slab + ParticlePosOffsetBytes_[2]) : nullptr;
    Real *nvx = reinterpret_cast<Real *>(d_new_slab + ParticleVelOffsetBytes_[0]);
    Real *nvy =
        (rank > 1) ? reinterpret_cast<Real *>(d_new_slab + ParticleVelOffsetBytes_[1]) : nullptr;
    Real *nvz =
        (rank > 2) ? reinterpret_cast<Real *>(d_new_slab + ParticleVelOffsetBytes_[2]) : nullptr;
    Real *npm = reinterpret_cast<Real *>(d_new_slab + ParticleMassOffsetBytes_);
    PINT *npn = reinterpret_cast<PINT *>(d_new_slab + ParticleNumberOffsetBytes_);
    int *npt = reinterpret_cast<int *>(d_new_slab + ParticleTypeOffsetBytes_);
    for (int a = 0; a < nattr; ++a)
      new_a.p[a] = reinterpret_cast<Real *>(d_new_slab + ParticleAttrOffsetBytes_[a]);

    enzo::exec::parallel_for_1d(nblocks, pol, [=](int b) {
      const int s = b * kBlock;
      const int e = enzo::min(s + kBlock, npart);
      int dst = d_blk[b];
      for (int idx = s; idx < e; ++idx) {
        if (d_pm[idx] != undef_v) {
          npx[dst] = d_px[idx];
          nvx[dst] = d_vx[idx];
          if (rank > 1) {
            npy[dst] = d_py[idx];
            nvy[dst] = d_vy[idx];
          }
          if (rank > 2) {
            npz[dst] = d_pz[idx];
            nvz[dst] = d_vz[idx];
          }
          npm[dst] = d_pm[idx];
          npn[dst] = d_pn[idx];
          npt[dst] = d_pt[idx];
          for (int a = 0; a < nattr; ++a) {
            if (new_a.p[a] != nullptr && old_a.p[a] != nullptr)
              new_a.p[a][dst] = old_a.p[a][idx];
          }
          dst++;
        }
      }
    });

    if (enzo::target::unified_memory_compiled()) {
      memcpy(ParticleSlab_, d_new_slab, cap_bytes);
      enzo::device_pool::free_device_slab(d_new_slab, cap_bytes);
    } else {
      DeviceState_.adopt_device_slab(enzo::target::FieldGroupIndex::kParticles, d_new_slab,
                                     cap_bytes, enzo::target::Residency::kDeviceValid);
    }
    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_blk, blk_bytes);
    }
    NumberOfParticles = n_stay;
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);

  int i, j, n, dim, NumberOfParticlesRemaining = NumberOfParticles, *Type;
  PINT *Number;
  FLOAT *Position[MAX_DIMENSION];
  Real *Velocity[MAX_DIMENSION], *Mass, *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  const int inner_nt = enzo_omp::inner_threads();
  const bool par_cleanup =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 4096);

  /* Count the number of unmoved particles. */

  if (!par_cleanup) {
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleMass[i] == FLOAT_UNDEFINED)
        NumberOfParticlesRemaining--;

    if (NumberOfParticlesRemaining == NumberOfParticles)
      return SUCCESS;

    if (NumberOfParticlesRemaining == 0) {
      this->DeleteParticles();
    } else if (NumberOfParticlesRemaining * 2 >= NumberOfParticles) {
      /* Compact in-place without reallocating 12 particle arrays. */
      j = 0;
      for (i = 0; i < NumberOfParticles; i++) {
        if (ParticleMass[i] != FLOAT_UNDEFINED) {
          if (j != i) {
            ParticleMass[j] = ParticleMass[i];
            ParticleNumber[j] = ParticleNumber[i];
            ParticleType[j] = ParticleType[i];
            for (dim = 0; dim < GridRank; dim++) {
              ParticlePosition[dim][j] = ParticlePosition[dim][i];
              ParticleVelocity[dim][j] = ParticleVelocity[dim][i];
            }
            for (n = 0; n < NumberOfParticleAttributes; n++)
              ParticleAttribute[n][j] = ParticleAttribute[n][i];
          }
          j++;
        }
      }
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kParticles);
    } else {
      Mass = new Real[NumberOfParticlesRemaining];
      Number = new PINT[NumberOfParticlesRemaining];
      Type = new int[NumberOfParticlesRemaining];
      for (dim = 0; dim < GridRank; dim++) {
        Position[dim] = new FLOAT[NumberOfParticlesRemaining];
        Velocity[dim] = new Real[NumberOfParticlesRemaining];
      }
      for (i = 0; i < NumberOfParticleAttributes; i++)
        Attribute[i] = new Real[NumberOfParticlesRemaining];

      j = 0;
      for (i = 0; i < NumberOfParticles; i++)
        if (ParticleMass[i] != FLOAT_UNDEFINED) {
          Mass[j] = ParticleMass[i];
          Number[j] = ParticleNumber[i];
          Type[j] = ParticleType[i];
          for (dim = 0; dim < GridRank; dim++) {
            Position[dim][j] = ParticlePosition[dim][i];
            Velocity[dim][j] = ParticleVelocity[dim][i];
          }
          for (n = 0; n < NumberOfParticleAttributes; n++)
            Attribute[n][j] = ParticleAttribute[n][i];
          j++;
        }

      this->DeleteParticles();
      this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);
    }
  } else {
    std::vector<int> chunk_keep(static_cast<std::size_t>(inner_nt) + 1, 0);
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
#else
      const int tid = 0;
      const int nt = 1;
#endif
      const int istart =
          static_cast<int>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
      const int iend =
          static_cast<int>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
      int keep = 0;
      for (int pi = istart; pi < iend; pi++)
        if (ParticleMass[pi] != FLOAT_UNDEFINED)
          keep++;
      chunk_keep[tid + 1] = keep;
    }
    for (int t = 0; t < inner_nt; t++)
      chunk_keep[t + 1] += chunk_keep[t];
    NumberOfParticlesRemaining = chunk_keep[inner_nt];

    if (NumberOfParticlesRemaining == NumberOfParticles)
      return SUCCESS;

    if (NumberOfParticlesRemaining == 0) {
      this->DeleteParticles();
    } else if (NumberOfParticlesRemaining * 2 >= NumberOfParticles) {
      /* Compact in-place without reallocating 12 particle arrays. */
      j = 0;
      for (i = 0; i < NumberOfParticles; i++) {
        if (ParticleMass[i] != FLOAT_UNDEFINED) {
          if (j != i) {
            ParticleMass[j] = ParticleMass[i];
            ParticleNumber[j] = ParticleNumber[i];
            ParticleType[j] = ParticleType[i];
            for (dim = 0; dim < GridRank; dim++) {
              ParticlePosition[dim][j] = ParticlePosition[dim][i];
              ParticleVelocity[dim][j] = ParticleVelocity[dim][i];
            }
            for (n = 0; n < NumberOfParticleAttributes; n++)
              ParticleAttribute[n][j] = ParticleAttribute[n][i];
          }
          j++;
        }
      }
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kParticles);
    } else {
      Mass = new Real[NumberOfParticlesRemaining];
      Number = new PINT[NumberOfParticlesRemaining];
      Type = new int[NumberOfParticlesRemaining];
      for (dim = 0; dim < GridRank; dim++) {
        Position[dim] = new FLOAT[NumberOfParticlesRemaining];
        Velocity[dim] = new Real[NumberOfParticlesRemaining];
      }
      for (i = 0; i < NumberOfParticleAttributes; i++)
        Attribute[i] = new Real[NumberOfParticlesRemaining];

#ifdef _OPENMP
#pragma omp parallel
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
#else
        const int tid = 0;
        const int nt = 1;
#endif
        const int istart =
            static_cast<int>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
        const int iend =
            static_cast<int>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
        int dst = chunk_keep[tid];
        for (int pi = istart; pi < iend; pi++) {
          if (ParticleMass[pi] != FLOAT_UNDEFINED) {
            Mass[dst] = ParticleMass[pi];
            Number[dst] = ParticleNumber[pi];
            Type[dst] = ParticleType[pi];
            for (int d = 0; d < GridRank; d++) {
              Position[d][dst] = ParticlePosition[d][pi];
              Velocity[d][dst] = ParticleVelocity[d][pi];
            }
            for (int a = 0; a < NumberOfParticleAttributes; a++)
              Attribute[a][dst] = ParticleAttribute[a][pi];
            dst++;
          }
        }
      }

      this->DeleteParticles();
      this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);
    }
  }

  /* Set the new number of particles. */

  NumberOfParticles = NumberOfParticlesRemaining;

  return SUCCESS;
}
