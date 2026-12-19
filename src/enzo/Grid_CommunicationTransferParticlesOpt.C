/***********************************************************************
/
/  GRID CLASS (COPY PARTICLES INTO OR OUT OF GRID)
/
/  written by: Greg Bryan
/  date:       January, 1999
/  modified1:  Robert Harkness
/  date:       April, 2006
/  modified2:  May, 2009 by John Wise: optimized version to transfer
/                particles in one sweep with collective calls.
/
/  PURPOSE:
/
************************************************************************/
#ifdef USE_MPI
#include <mpi.h>
#endif
#include <stdio.h>
#include <string.h>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

Eint search_lower_bound(Eint *arr, Eint value, Eint low, Eint high, Eint total);

namespace {

ENZO_BEGIN_DECLARE_TARGET
inline Eint device_search_lower_bound(const Eint *arr, Eint value, Eint total) noexcept {
  if (total <= 1)
    return 0;
  Eint low = 0;
  Eint high = total - 1;
  while (low < high) {
    const Eint mid = (low + high + 1) / 2;
    if (arr[mid] <= value) {
      low = mid;
    } else {
      high = mid - 1;
    }
  }
  return low;
}
ENZO_END_DECLARE_TARGET

}  // namespace

Eint grid::CompactAndExtractMigratingParticles(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                               Eint TopGridDims[], Eint *&NumberToMove,
                                               particle_data *&List, Eint *Layout,
                                               Eint *GStartIndex[], Eint *GridMap) {
  if (NumberOfParticles == 0) {
    return SUCCESS;
  }

  Eint PreviousTotalToMove = 0;
  for (Eint p = 0; p < NumberOfProcessors; ++p) {
    PreviousTotalToMove += NumberToMove[p];
  }

  const Eint rank = GridRank;
  const Eint npart = NumberOfParticles;
  const Eint nattr = NumberOfParticleAttributes;
  const FLOAT dl0 = DomainLeftEdge[0], dr0 = DomainRightEdge[0];
  const FLOAT dl1 = (rank > 1) ? DomainLeftEdge[1] : FLOAT(0.0);
  const FLOAT dr1 = (rank > 1) ? DomainRightEdge[1] : FLOAT(1.0);
  const FLOAT dl2 = (rank > 2) ? DomainLeftEdge[2] : FLOAT(0.0);
  const FLOAT dr2 = (rank > 2) ? DomainRightEdge[2] : FLOAT(1.0);
  const FLOAT dw0 = dr0 - dl0, dw1 = dr1 - dl1, dw2 = dr2 - dl2;
  const FLOAT inv_dw0 = FLOAT(1.0) / dw0;
  const FLOAT inv_dw1 = (rank > 1) ? (FLOAT(1.0) / dw1) : FLOAT(0.0);
  const FLOAT inv_dw2 = (rank > 2) ? (FLOAT(1.0) / dw2) : FLOAT(0.0);
  const Eint lay0 = Layout[0];
  const Eint lay1 = (rank > 1) ? Layout[1] : 1;
  const Eint lay2 = (rank > 2) ? Layout[2] : 1;
  const Eint tg0 = TopGridDims[0];
  const Eint tg1 = (rank > 1) ? TopGridDims[1] : 1;
  const Eint tg2 = (rank > 2) ? TopGridDims[2] : 1;

  if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber) {
    this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    FLOAT *d_px = this->GetDeviceParticlePosition(0);
    FLOAT *d_py = (rank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
    FLOAT *d_pz = (rank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
    Real *d_vx = this->GetDeviceParticleVelocity(0);
    Real *d_vy = (rank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
    Real *d_vz = (rank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
    Real *d_pm = this->GetDeviceParticleMass();
    PINT *d_pn = this->GetDeviceParticleNumber();
    Eint *d_pt = this->GetDeviceParticleType();

    /* Pack compact layout metadata (GStartIndex + GridMap) into one tiny slab. */
    const Eint map_size = lay0 * lay1 * lay2;
    const Eint meta_ints = lay0 + lay1 + lay2 + map_size;
    std::vector<Eint> h_meta(static_cast<std::size_t>(meta_ints), 0);
    for (Eint i = 0; i < lay0; ++i)
      h_meta[static_cast<std::size_t>(i)] = (GStartIndex[0] != nullptr) ? GStartIndex[0][i] : 0;
    for (Eint i = 0; i < lay1; ++i)
      h_meta[static_cast<std::size_t>(lay0 + i)] =
          (rank > 1 && GStartIndex[1] != nullptr) ? GStartIndex[1][i] : 0;
    for (Eint i = 0; i < lay2; ++i)
      h_meta[static_cast<std::size_t>(lay0 + lay1 + i)] =
          (rank > 2 && GStartIndex[2] != nullptr) ? GStartIndex[2][i] : 0;
    for (Eint i = 0; i < map_size; ++i)
      h_meta[static_cast<std::size_t>(lay0 + lay1 + lay2 + i)] = GridMap[i];

    const std::size_t meta_bytes = static_cast<std::size_t>(meta_ints) * sizeof(Eint);
    const std::size_t to_grid_bytes = static_cast<std::size_t>(npart) * sizeof(Eint);
    const std::size_t cnt_bytes = sizeof(Eint);
    Eint *d_meta = nullptr;
    Eint *d_to_grid = static_cast<Eint *>(enzo::device_pool::alloc_device_slab(to_grid_bytes));
    Eint *d_mig_cnt = static_cast<Eint *>(enzo::device_pool::alloc_device_slab(cnt_bytes));
    enzo::device_pool::zero_device_slab(d_mig_cnt, cnt_bytes);
    if (enzo::target::unified_memory_compiled()) {
      d_meta = h_meta.data();
    } else {
      d_meta = static_cast<Eint *>(enzo::device_pool::alloc_device_slab(meta_bytes));
      enzo::device_pool::memcpy_h2d(d_meta, h_meta.data(), meta_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    const Eint *d_gs0 = d_meta;
    const Eint *d_gs1 = d_meta + lay0;
    const Eint *d_gs2 = d_meta + lay0 + lay1;
    const Eint *d_gmap = d_meta + lay0 + lay1 + lay2;

    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    /* Pass 1: periodic wrap + destination lookup + atomic count of migrating particles. */
    enzo::exec::parallel_for_1d(npart, pol, [=](Eint i) {
      FLOAT x = d_px[i];
      if (x > dr0)
        x -= dw0;
      else if (x < dl0)
        x += dw0;
      d_px[i] = x;

      Eint gp0 = 0;
      if (lay0 > 1) {
        const Eint c0 = static_cast<Eint>(static_cast<FLOAT>(tg0) * (x - dl0) * inv_dw0);
        gp0 = enzo::min(device_search_lower_bound(d_gs0, c0, lay0), lay0 - 1);
      }

      Eint gp1 = 0;
      if (rank > 1 && d_py != nullptr) {
        FLOAT y = d_py[i];
        if (y > dr1)
          y -= dw1;
        else if (y < dl1)
          y += dw1;
        d_py[i] = y;
        if (lay1 > 1) {
          const Eint c1 = static_cast<Eint>(static_cast<FLOAT>(tg1) * (y - dl1) * inv_dw1);
          gp1 = enzo::min(device_search_lower_bound(d_gs1, c1, lay1), lay1 - 1);
        }
      }

      Eint gp2 = 0;
      if (rank > 2 && d_pz != nullptr) {
        FLOAT z = d_pz[i];
        if (z > dr2)
          z -= dw2;
        else if (z < dl2)
          z += dw2;
        d_pz[i] = z;
        if (lay2 > 1) {
          const Eint c2 = static_cast<Eint>(static_cast<FLOAT>(tg2) * (z - dl2) * inv_dw2);
          gp2 = enzo::min(device_search_lower_bound(d_gs2, c2, lay2), lay2 - 1);
        }
      }

      const Eint gnum = gp0 + lay0 * (gp1 + lay1 * gp2);
      const Eint dst_g = d_gmap[gnum];
      d_to_grid[i] = dst_g;
      if (dst_g != ThisGridNum) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_mig_cnt[0] += 1;
      }
    });

    /* Read ONLY 4 bytes (migrating count) D2H! */
    Eint h_mig_cnt = 0;
    if (enzo::target::unified_memory_compiled()) {
      h_mig_cnt = d_mig_cnt[0];
    } else {
      enzo::device_pool::memcpy_d2h(&h_mig_cnt, d_mig_cnt, cnt_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_meta, meta_bytes);
    }
    enzo::device_pool::free_device_slab(d_mig_cnt, cnt_bytes);

    if (h_mig_cnt == 0) {
      enzo::device_pool::free_device_slab(d_to_grid, to_grid_bytes);
      return SUCCESS;
    }

    /* 2-pass block-prefix extraction (migrating) + compaction (staying) on device. */
    constexpr Eint kBlock = 256;
    const Eint nblocks = (npart + kBlock - 1) / kBlock;
    const std::size_t blk_bytes = static_cast<std::size_t>(2 * nblocks) * sizeof(Eint);
    std::vector<Eint> h_blk(static_cast<std::size_t>(2 * nblocks), 0);
    Eint *d_blk = enzo::target::unified_memory_compiled()
                      ? h_blk.data()
                      : static_cast<Eint *>(enzo::device_pool::alloc_device_slab(blk_bytes));

    enzo::exec::parallel_for_1d(nblocks, pol, [=](Eint b) {
      const Eint s = b * kBlock;
      const Eint e = enzo::min(s + kBlock, npart);
      Eint stay_c = 0;
      Eint mig_c = 0;
      for (Eint i = s; i < e; ++i) {
        if (d_to_grid[i] == ThisGridNum)
          stay_c++;
        else
          mig_c++;
      }
      d_blk[b] = stay_c;
      d_blk[nblocks + b] = mig_c;
    });

    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_d2h(h_blk.data(), d_blk, blk_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    Eint stay_off = 0;
    Eint mig_off = 0;
    for (Eint b = 0; b < nblocks; ++b) {
      const Eint sc = h_blk[static_cast<std::size_t>(b)];
      const Eint mc = h_blk[static_cast<std::size_t>(nblocks + b)];
      h_blk[static_cast<std::size_t>(b)] = stay_off;
      h_blk[static_cast<std::size_t>(nblocks + b)] = mig_off;
      stay_off += sc;
      mig_off += mc;
    }
    const Eint n_stay = stay_off;

    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_h2d(d_blk, h_blk.data(), blk_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }

    /* Extract ONLY migrating particles into compact device buffer -> D2H. */
    const std::size_t mig_bytes = static_cast<std::size_t>(h_mig_cnt) * sizeof(particle_data);
    particle_data *d_mig =
        static_cast<particle_data *>(enzo::device_pool::alloc_device_slab(mig_bytes));

    struct AttrPtrs {
      Real *p[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    };
    AttrPtrs d_attr{};
    for (Eint a = 0; a < nattr; ++a) {
      d_attr.p[a] = this->GetDeviceParticleAttribute(a);
    }
    const Eint my_proc = MyProcessorNumber;

    enzo::exec::parallel_for_1d(nblocks, pol, [=](Eint b) {
      const Eint s = b * kBlock;
      const Eint e = enzo::min(s + kBlock, npart);
      Eint dst = d_blk[nblocks + b];
      for (Eint i = s; i < e; ++i) {
        const Eint g = d_to_grid[i];
        if (g != ThisGridNum) {
          particle_data pd{};
          pd.pos[0] = d_px[i];
          pd.vel[0] = d_vx[i];
          if (rank > 1) {
            pd.pos[1] = d_py[i];
            pd.vel[1] = d_vy[i];
          }
          if (rank > 2) {
            pd.pos[2] = d_pz[i];
            pd.vel[2] = d_vz[i];
          }
          pd.mass = d_pm[i];
          pd.id = d_pn[i];
          pd.type = d_pt[i];
          for (Eint a = 0; a < nattr; ++a) {
            pd.attribute[a] = (d_attr.p[a] != nullptr) ? d_attr.p[a][i] : Real(0.0);
          }
          pd.grid = g;
          pd.proc = my_proc;
          d_mig[dst++] = pd;
        }
      }
    });

    /* Grow host List and copy ONLY migrating particles D2H. */
    const Eint TotalToMove = PreviousTotalToMove + h_mig_cnt;
    particle_data *NewList = new particle_data[TotalToMove];
    if (PreviousTotalToMove > 0 && List != NULL) {
      memcpy(NewList, List, static_cast<std::size_t>(PreviousTotalToMove) * sizeof(particle_data));
    }
    delete[] List;
    List = NewList;

    if (enzo::target::unified_memory_compiled()) {
      memcpy(List + PreviousTotalToMove, d_mig, mig_bytes);
    } else {
      enzo::device_pool::memcpy_d2h(List + PreviousTotalToMove, d_mig, mig_bytes, 0,
                                    enzo::target::FieldGroupIndex::kParticles);
    }
    enzo::device_pool::free_device_slab(d_mig, mig_bytes);

    for (Eint k = 0; k < h_mig_cnt; ++k) {
      const Eint dst_g = List[PreviousTotalToMove + k].grid;
      if (dst_g >= 0 && dst_g < NumberOfGrids && Grids[dst_g] != NULL) {
        const Eint proc = Grids[dst_g]->ReturnProcessorNumber();
        NumberToMove[proc]++;
      }
    }

    /* Compact staying particles in-place on device (0 B staying particle transfer!). */
    if (n_stay == 0) {
      if (!enzo::target::unified_memory_compiled()) {
        enzo::device_pool::free_device_slab(d_blk, blk_bytes);
      }
      enzo::device_pool::free_device_slab(d_to_grid, to_grid_bytes);
      this->DeleteParticles();
      NumberOfParticles = 0;
      return SUCCESS;
    }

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
    AttrPtrs n_attr{};
    for (Eint a = 0; a < nattr; ++a) {
      n_attr.p[a] = reinterpret_cast<Real *>(d_new_slab + ParticleAttrOffsetBytes_[a]);
    }

    enzo::exec::parallel_for_1d(nblocks, pol, [=](Eint b) {
      const Eint s = b * kBlock;
      const Eint e = enzo::min(s + kBlock, npart);
      Eint dst = d_blk[b];
      for (Eint i = s; i < e; ++i) {
        if (d_to_grid[i] == ThisGridNum) {
          npx[dst] = d_px[i];
          nvx[dst] = d_vx[i];
          if (rank > 1) {
            npy[dst] = d_py[i];
            nvy[dst] = d_vy[i];
          }
          if (rank > 2) {
            npz[dst] = d_pz[i];
            nvz[dst] = d_vz[i];
          }
          npm[dst] = d_pm[i];
          npn[dst] = d_pn[i];
          npt[dst] = d_pt[i];
          for (Eint a = 0; a < nattr; ++a) {
            if (n_attr.p[a] != nullptr && d_attr.p[a] != nullptr)
              n_attr.p[a][dst] = d_attr.p[a][i];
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
    enzo::device_pool::free_device_slab(d_to_grid, to_grid_bytes);
    NumberOfParticles = n_stay;
    return SUCCESS;
  }

  /* CPU path: periodic wrap, deterministic count/extract, and in-place compaction. */
  std::vector<Eint> to_grid(static_cast<std::size_t>(npart), ThisGridNum);
  Eint h_mig_cnt = 0;
  for (Eint i = 0; i < npart; ++i) {
    Eint gp[MAX_DIMENSION] = {0, 0, 0};
    for (Eint dim = 0; dim < rank; ++dim) {
      const FLOAT dw = DomainRightEdge[dim] - DomainLeftEdge[dim];
      if (ParticlePosition[dim][i] > DomainRightEdge[dim])
        ParticlePosition[dim][i] -= dw;
      else if (ParticlePosition[dim][i] < DomainLeftEdge[dim])
        ParticlePosition[dim][i] += dw;
      if (Layout[dim] > 1) {
        const Eint ci = static_cast<Eint>(TopGridDims[dim] *
                                          (ParticlePosition[dim][i] - DomainLeftEdge[dim]) / dw);
        gp[dim] = enzo::min(device_search_lower_bound(GStartIndex[dim], ci, Layout[dim]),
                            Layout[dim] - 1);
      }
    }
    const Eint gnum = gp[0] + Layout[0] * (gp[1] + Layout[1] * gp[2]);
    const Eint dst_g = GridMap[gnum];
    to_grid[static_cast<std::size_t>(i)] = dst_g;
    if (dst_g != ThisGridNum) {
      NumberToMove[Grids[dst_g]->ReturnProcessorNumber()]++;
      h_mig_cnt++;
    }
  }

  if (h_mig_cnt == 0) {
    return SUCCESS;
  }

  const Eint TotalToMove = PreviousTotalToMove + h_mig_cnt;
  particle_data *NewList = new particle_data[TotalToMove];
  if (PreviousTotalToMove > 0 && List != NULL) {
    memcpy(NewList, List, static_cast<std::size_t>(PreviousTotalToMove) * sizeof(particle_data));
  }
  delete[] List;
  List = NewList;

  Eint dst_mig = PreviousTotalToMove;
  Eint dst_stay = 0;
  for (Eint i = 0; i < npart; ++i) {
    const Eint g = to_grid[static_cast<std::size_t>(i)];
    if (g != ThisGridNum) {
      for (Eint dim = 0; dim < rank; ++dim) {
        List[dst_mig].pos[dim] = ParticlePosition[dim][i];
        List[dst_mig].vel[dim] = ParticleVelocity[dim][i];
      }
      List[dst_mig].mass = ParticleMass[i];
      List[dst_mig].id = ParticleNumber[i];
      List[dst_mig].type = ParticleType[i];
      for (Eint a = 0; a < nattr; ++a)
        List[dst_mig].attribute[a] = ParticleAttribute[a][i];
      List[dst_mig].grid = g;
      List[dst_mig].proc = MyProcessorNumber;
      dst_mig++;
    } else {
      if (dst_stay != i) {
        ParticleMass[dst_stay] = ParticleMass[i];
        ParticleNumber[dst_stay] = ParticleNumber[i];
        ParticleType[dst_stay] = ParticleType[i];
        for (Eint dim = 0; dim < rank; ++dim) {
          ParticlePosition[dim][dst_stay] = ParticlePosition[dim][i];
          ParticleVelocity[dim][dst_stay] = ParticleVelocity[dim][i];
        }
        for (Eint a = 0; a < nattr; ++a)
          ParticleAttribute[a][dst_stay] = ParticleAttribute[a][i];
      }
      dst_stay++;
    }
  }
  if (dst_stay == 0) {
    this->DeleteParticles();
  }
  NumberOfParticles = dst_stay;
  return SUCCESS;
}

Eint grid::CommunicationTransferParticles(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                          Eint TopGridDims[], Eint *&NumberToMove, Eint StartIndex,
                                          Eint EndIndex, particle_data *&List, Eint *Layout,
                                          Eint *GStartIndex[], Eint *GridMap, Eint CopyDirection) {
  /* Declarations. */

  Eint i, j, dim, grid, proc, grid_num, CenterIndex;
  Eint GridPosition[MAX_DIMENSION];
  Eint *ToGrid;

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    GridPosition[dim] = 0;

  /* ----------------------------------------------------------------- */
  /* Copy particle out of grid. */

  if (CopyDirection == COPY_OUT) {
    /* If there are no particles to move, we're done. */

    if (NumberOfParticles == 0)
      return SUCCESS;

    if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber) {
      return this->CompactAndExtractMigratingParticles(Grids, NumberOfGrids, ThisGridNum,
                                                       TopGridDims, NumberToMove, List, Layout,
                                                       GStartIndex, GridMap);
    }

    //    if (MyProcessorNumber != ProcessorNumber)
    //      return SUCCESS;

    /* Count the number of particles already moved */

    Eint PreviousTotalToMove = 0;
    for (i = 0; i < NumberOfProcessors; i++)
      PreviousTotalToMove += NumberToMove[i];

    /* Count particles to move.  Apply perioidic wrap to the
       particles. */

    ToGrid = new Eint[NumberOfParticles];

    Real DomainWidth[MAX_DIMENSION], DomainWidthInv[MAX_DIMENSION];
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
      DomainWidthInv[dim] = 1.0 / DomainWidth[dim];
    }

    // Periodic boundaries
    for (dim = 0; dim < GridRank; dim++)
      for (i = 0; i < NumberOfParticles; i++) {
        if (ParticlePosition[dim][i] > DomainRightEdge[dim])
          ParticlePosition[dim][i] -= DomainWidth[dim];
        else if (ParticlePosition[dim][i] < DomainLeftEdge[dim])
          ParticlePosition[dim][i] += DomainWidth[dim];
      }

    for (i = 0; i < NumberOfParticles; i++) {
      for (dim = 0; dim < GridRank; dim++) {
        if (Layout[dim] == 1) {
          GridPosition[dim] = 0;
        } else {
          CenterIndex = (Eint)(TopGridDims[dim] * (ParticlePosition[dim][i] - DomainLeftEdge[dim]) *
                               DomainWidthInv[dim]);

          GridPosition[dim] =
              search_lower_bound(GStartIndex[dim], CenterIndex, 0, Layout[dim], Layout[dim]);
          GridPosition[dim] = enzo::min(GridPosition[dim], Layout[dim] - 1);

        }  // ENDELSE

      }  // ENDFOR dim

      grid_num = GridPosition[0] + Layout[0] * (GridPosition[1] + Layout[1] * GridPosition[2]);

      grid = GridMap[grid_num];
      if (grid != ThisGridNum) {
        proc = Grids[grid]->ReturnProcessorNumber();
        NumberToMove[proc]++;
        //	printf("grid %" ISYM "->%" ISYM ": Pos = %f %f %f\n", ThisGridNum, grid,
        //	       ParticlePosition[0][i], ParticlePosition[1][i],
        //	       ParticlePosition[2][i]);
      }

      ToGrid[i] = grid;

    }  // ENDFOR particles

    /* Allocate space. */

    Eint TotalToMove = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++)
      TotalToMove += NumberToMove[proc];

    if (TotalToMove > PreviousTotalToMove) {
      // Increase the size of the list to include the particles from
      // this grid

      particle_data *NewList = new particle_data[TotalToMove];
      memcpy(NewList, List, PreviousTotalToMove * sizeof(particle_data));
      delete[] List;
      List = NewList;
      //      particle_data *TempList = List;
      //      List = new particle_data[TotalToMove];
      //      for (i = 0; i < PreviousTotalToMove; i++)
      //	List[i] = TempList[i];
      //      delete [] TempList;

      /* Move particles (mark those moved by setting mass = FLOAT_UNDEFINED). */

      Eint n1 = PreviousTotalToMove;

      for (i = 0; i < NumberOfParticles; i++) {
        grid = ToGrid[i];
        if (grid != ThisGridNum) {
          proc = Grids[grid]->ReturnProcessorNumber();
          for (dim = 0; dim < GridRank; dim++) {
            List[n1].pos[dim] = ParticlePosition[dim][i];
            List[n1].vel[dim] = ParticleVelocity[dim][i];
          }
          List[n1].mass = ParticleMass[i];
          List[n1].id = ParticleNumber[i];
          List[n1].type = ParticleType[i];
          for (j = 0; j < NumberOfParticleAttributes; j++)
            List[n1].attribute[j] = ParticleAttribute[j][i];
          List[n1].grid = grid;
          List[n1].proc = MyProcessorNumber;
          ParticleMass[i] = FLOAT_UNDEFINED;
          n1++;
        }  // ENDIF different grid
      }  // ENDFOR particles

    }  // ENDIF TotalToMove > PreviousTotalToMove

    delete[] ToGrid;

  }  // end: if (COPY_OUT)

  /* ----------------------------------------------------------------- */
  /* Copy particle back into grid. */

  else {
    /* Under KEEP_PARTICLES_LOCAL, COPY_IN can stash outbound migrating particles
       temporarily on remote proxy grids (ProcessorNumber != MyProcessorNumber)
       until CommunicationCollectParticles(SIBLINGS_ONLY) sends them via MPI.
       RequireOnDevice() is a no-op for remote grids, so keep remote proxy grids
       on the host path (avoiding NULL device pointers and pointless H2D/D2H). */
    if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber) {
      const Eint NumberOfNewParticles = EndIndex - StartIndex;
      const Eint n_stay =
          NumberOfParticles;  // COPY_OUT already compacted staying particles on device
      const Eint TotalNumberOfParticles = n_stay + NumberOfNewParticles;
      if (NumberOfNewParticles == 0) {
        if (TotalNumberOfParticles == 0) {
          this->DeleteParticles();
          NumberOfParticles = 0;
        }
        return SUCCESS;
      }

      if (TotalNumberOfParticles > 0) {
        this->EnsureParticleSlabCapacity(TotalNumberOfParticles, /*keep_on_device=*/(n_stay > 0));
        NumberOfParticles = TotalNumberOfParticles;
        if (n_stay > 0) {
          this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
        } else {
          this->RequireOnDevice(enzo::target::kParticles,
                                enzo::target::AccessMode::kWriteOverwrite);
        }

        const std::size_t in_bytes =
            static_cast<std::size_t>(NumberOfNewParticles) * sizeof(particle_data);
        const particle_data *d_in = nullptr;
        particle_data *d_tmp_in = nullptr;
        if (enzo::target::unified_memory_compiled()) {
          d_in = List + StartIndex;
        } else {
          d_tmp_in = static_cast<particle_data *>(enzo::device_pool::alloc_device_slab(in_bytes));
          enzo::device_pool::memcpy_h2d(d_tmp_in, List + StartIndex, in_bytes, 0,
                                        enzo::target::FieldGroupIndex::kParticles);
          d_in = d_tmp_in;
        }

        const Eint rank = GridRank;
        const Eint nattr = NumberOfParticleAttributes;
        FLOAT *d_px = this->GetDeviceParticlePosition(0);
        FLOAT *d_py = (rank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
        FLOAT *d_pz = (rank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
        Real *d_vx = this->GetDeviceParticleVelocity(0);
        Real *d_vy = (rank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
        Real *d_vz = (rank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
        Real *d_pm = this->GetDeviceParticleMass();
        PINT *d_pn = this->GetDeviceParticleNumber();
        Eint *d_pt = this->GetDeviceParticleType();
        struct InAttrPtrs {
          Real *p[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
        };
        InAttrPtrs d_attr{};
        for (Eint a = 0; a < nattr; ++a) {
          d_attr.p[a] = this->GetDeviceParticleAttribute(a);
        }

        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfNewParticles, pol, [=](Eint k) {
          const Eint dst = n_stay + k;
          const particle_data &pd = d_in[k];
          d_px[dst] = pd.pos[0];
          d_vx[dst] = pd.vel[0];
          if (rank > 1) {
            d_py[dst] = pd.pos[1];
            d_vy[dst] = pd.vel[1];
          }
          if (rank > 2) {
            d_pz[dst] = pd.pos[2];
            d_vz[dst] = pd.vel[2];
          }
          d_pm[dst] = pd.mass;
          d_pn[dst] = pd.id;
          d_pt[dst] = pd.type;
          for (Eint a = 0; a < nattr; ++a) {
            if (d_attr.p[a] != nullptr)
              d_attr.p[a][dst] = pd.attribute[a];
          }
        });

        if (d_tmp_in != nullptr) {
          enzo::device_pool::free_device_slab(d_tmp_in, in_bytes);
        }
      }
      NumberOfParticles = TotalNumberOfParticles;
      return SUCCESS;
    }
#ifdef USE_MPI
    MPI_Wtime();
#endif

    if (NumberOfParticles > 0) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    }

    /* Count up total number. */

    Eint TotalNumberOfParticles;
    Eint NumberOfNewParticles = EndIndex - StartIndex;

    TotalNumberOfParticles = NumberOfParticles + NumberOfNewParticles;
    for (i = 0; i < NumberOfParticles; i++)
      if (ParticleMass[i] == FLOAT_UNDEFINED)
        TotalNumberOfParticles--;

    /* Allocate space for the particles. */

#ifdef USE_MPI
    MPI_Wtime();
#endif

    FLOAT *Position[MAX_DIMENSION] = {NULL};
    Real *Velocity[MAX_DIMENSION] = {NULL}, *Mass = NULL,
         *Attribute[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};
    PINT *Number = NULL;
    Eint *Type = NULL;

    if (TotalNumberOfParticles > 0) {
      Mass = new Real[TotalNumberOfParticles];
      Number = new PINT[TotalNumberOfParticles];
      Type = new Eint[TotalNumberOfParticles];
      for (dim = 0; dim < GridRank; dim++) {
        Position[dim] = new FLOAT[TotalNumberOfParticles];
        Velocity[dim] = new Real[TotalNumberOfParticles];
      }
      for (i = 0; i < NumberOfParticleAttributes; i++)
        Attribute[i] = new Real[TotalNumberOfParticles];

      if (Velocity[GridRank - 1] == NULL && TotalNumberOfParticles != 0) {
        ENZO_FAIL("malloc error (out of memory?)\n");
      }

#ifdef USE_MPI
      MPI_Wtime();
#endif

      /* Copy this grid's particles to the new space. */

      Eint n = 0;

      for (i = 0; i < NumberOfParticles; i++)
        if (ParticleMass[i] >= 0) {
          Mass[n] = ParticleMass[i];
          Number[n] = ParticleNumber[i];
          Type[n] = ParticleType[i];
          n++;
        }

      for (dim = 0; dim < GridRank; dim++) {
        n = 0;
        for (i = 0; i < NumberOfParticles; i++)
          if (ParticleMass[i] >= 0) {
            Position[dim][n] = ParticlePosition[dim][i];
            Velocity[dim][n] = ParticleVelocity[dim][i];
            n++;
          }
      }

      for (j = 0; j < NumberOfParticleAttributes; j++) {
        n = 0;
        for (i = 0; i < NumberOfParticles; i++)
          if (ParticleMass[i] >= 0) {
            Attribute[j][n] = ParticleAttribute[j][i];
            n++;
          }
      }

#ifdef USE_MPI
      MPI_Wtime();
#endif

      /* Copy new particles. Periodic wrap is now done in the COPY_OUT. */

      for (i = StartIndex; i < EndIndex; i++) {
        for (dim = 0; dim < GridRank; dim++) {
          Position[dim][n] = List[i].pos[dim];
          Velocity[dim][n] = List[i].vel[dim];
        }  // ENDFOR dim

        Mass[n] = List[i].mass;
        Number[n] = List[i].id;
        Type[n] = List[i].type;
        for (j = 0; j < NumberOfParticleAttributes; j++)
          Attribute[j][n] = List[i].attribute[j];

        n++;

      }  // ENDFOR particles

#ifdef USE_MPI
      MPI_Wtime();
#endif

    }  // ENDIF TotalNumberOfParticles > 0

    /* Set new number of particles in this grid. */

    NumberOfParticles = TotalNumberOfParticles;

    /* Copy new ones into place. */

    this->DeleteParticles();
    if (NumberOfParticles > 0)
      this->SetParticlePointers(Mass, Number, Type, Position, Velocity, Attribute);

#ifdef USE_MPI
    MPI_Wtime();
#endif
    // fprintf(stderr, "COPY IN %" ISYM" : %16.6e : %16.6e %16.6e %16.6e %16.6e %16.6e\n", MyProcessorNumber, ttt,
    //         T1-t00, T2-T1, T3-T2, T4-T3, t01-T4);

  }  // end: if (COPY_IN)

  return SUCCESS;
}
