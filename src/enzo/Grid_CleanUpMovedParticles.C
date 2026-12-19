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

Eint grid::CleanUpMovedParticles() {
  /* If there are no particles to clean up, we're done. */

  if (NumberOfParticles == 0)
    return SUCCESS;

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
    const Eint npart = NumberOfParticles;
    const Real undef_v = static_cast<Real>(FLOAT_UNDEFINED);
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    const Eint n_stay = enzo::exec::parallel_reduce_sum<Eint>(
        npart, Eint(0), pol,
        [=](Eint idx) -> Eint { return (d_pm[idx] != undef_v) ? Eint(1) : Eint(0); });

    if (n_stay == npart) {
      return SUCCESS;
    }
    if (n_stay == 0) {
      this->DeleteParticles();
      NumberOfParticles = 0;
      return SUCCESS;
    }

    constexpr Eint kBlock = 256;
    const Eint nblocks = (npart + kBlock - 1) / kBlock;
    const std::size_t blk_bytes = static_cast<std::size_t>(nblocks) * sizeof(Eint);
    std::vector<Eint> h_blk(static_cast<std::size_t>(nblocks), 0);
    Eint *d_blk = enzo::target::unified_memory_compiled()
                      ? h_blk.data()
                      : static_cast<Eint *>(enzo::device_pool::alloc_device_slab(blk_bytes));

    enzo::exec::parallel_for_1d(nblocks, pol, [=](Eint b) {
      const Eint s = b * kBlock;
      const Eint e = enzo::min(s + kBlock, npart);
      Eint c = 0;
      for (Eint idx = s; idx < e; ++idx) {
        if (d_pm[idx] != undef_v)
          c++;
      }
      d_blk[b] = c;
    });

    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_d2h(h_blk.data(), d_blk, blk_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    Eint off = 0;
    for (Eint b = 0; b < nblocks; ++b) {
      const Eint c = h_blk[static_cast<std::size_t>(b)];
      h_blk[static_cast<std::size_t>(b)] = off;
      off += c;
    }
    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_h2d(d_blk, h_blk.data(), blk_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    const Eint rank = GridRank;
    const Eint nattr = NumberOfParticleAttributes;
    const FLOAT *d_px = this->GetDeviceParticlePosition(0);
    const FLOAT *d_py = (rank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
    const FLOAT *d_pz = (rank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
    const Real *d_vx = this->GetDeviceParticleVelocity(0);
    const Real *d_vy = (rank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
    const Real *d_vz = (rank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
    const PINT *d_pn = this->GetDeviceParticleNumber();
    const Eint *d_pt = this->GetDeviceParticleType();
    struct ClnAttrPtrs {
      Real *p[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    };
    ClnAttrPtrs old_a{}, new_a{};
    for (Eint a = 0; a < nattr; ++a)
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
    Eint *npt = reinterpret_cast<Eint *>(d_new_slab + ParticleTypeOffsetBytes_);
    for (Eint a = 0; a < nattr; ++a)
      new_a.p[a] = reinterpret_cast<Real *>(d_new_slab + ParticleAttrOffsetBytes_[a]);

    enzo::exec::parallel_for_1d(nblocks, pol, [=](Eint b) {
      const Eint s = b * kBlock;
      const Eint e = enzo::min(s + kBlock, npart);
      Eint dst = d_blk[b];
      for (Eint idx = s; idx < e; ++idx) {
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
          for (Eint a = 0; a < nattr; ++a) {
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

  Eint i, j, n, dim, NumberOfParticlesRemaining = NumberOfParticles, *Type;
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
      Type = new Eint[NumberOfParticlesRemaining];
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
    std::vector<Eint> chunk_keep(static_cast<std::size_t>(inner_nt) + 1, 0);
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
      const Eint istart =
          static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
      const Eint iend =
          static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
      Eint keep = 0;
      for (Eint pi = istart; pi < iend; pi++)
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
      Type = new Eint[NumberOfParticlesRemaining];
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
        const Eint istart =
            static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * tid) / nt);
        const Eint iend =
            static_cast<Eint>((static_cast<std::int64_t>(NumberOfParticles) * (tid + 1)) / nt);
        Eint dst = chunk_keep[tid];
        for (Eint pi = istart; pi < iend; pi++) {
          if (ParticleMass[pi] != FLOAT_UNDEFINED) {
            Mass[dst] = ParticleMass[pi];
            Number[dst] = ParticleNumber[pi];
            Type[dst] = ParticleType[pi];
            for (Eint d = 0; d < GridRank; d++) {
              Position[d][dst] = ParticlePosition[d][pi];
              Velocity[d][dst] = ParticleVelocity[d][pi];
            }
            for (Eint a = 0; a < NumberOfParticleAttributes; a++)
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
