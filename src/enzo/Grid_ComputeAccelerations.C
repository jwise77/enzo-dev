/***********************************************************************
/
/  GRID CLASS (COMPUTE PARTICLE AND GRID ACCELERATIONS)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoCICPrimitives.h"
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
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

/* EvolveHierarchy function */

Eint grid::ComputeAccelerations(Eint level) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  Eint DiffType;
  bool accel_reusable = false;

  if (NumberOfParticles > 0 || NumberOfActiveParticles > 0) {
    /* Set differencing type to be used (normal, face-centered) or
       staggered (cell-centered).  Staggered will generate a self-force. */

    DiffType = DIFFERENCE_TYPE_NORMAL;
    //    DiffType = DIFFERENCE_TYPE_STAGGERED;

    /* Compute the acceleration field for particles from potential. */

    if (this->ComputeAccelerationField(DiffType, level) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeAccelerationField.\n");
    }

    /* Clear particle accelerations. */

    this->DeleteParticleAcceleration();

    const bool use_fused_cic =
        (NumberOfParticles > 0 && NumberOfActiveParticles == 0 && GridRank == 3 &&
         !ComputePotential && ProblemType != 29 && DiffType == DIFFERENCE_TYPE_NORMAL &&
         AccelerationField[0] != NULL && AccelerationField[1] != NULL &&
         AccelerationField[2] != NULL && GravitatingMassFieldCellSize > 0 &&
         ParticleVelocity[0] != NULL && ParticleVelocity[1] != NULL && ParticleVelocity[2] != NULL);

    if (use_fused_cic) {
      FLOAT a_exp = 1.0, dadt_exp;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(0.5 * dtFixed), &a_exp, &dadt_exp) ==
            FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
        }
      }
      const Real half_coef = (Real(0.5) * dtFixed) / a_exp;
      this->AllocateParticleAccelSlab(NumberOfParticles, 3, false);

      const FLOAT le0 = CellLeftEdge[0][0];
      const FLOAT le1 = CellLeftEdge[1][0];
      const FLOAT le2 = CellLeftEdge[2][0];
      const FLOAT fact = FLOAT(1.0) / GravitatingMassFieldCellSize;
      const Eint dim0 = GridDimension[0];
      const Eint dim1 = GridDimension[1];
      const Eint dim2 = GridDimension[2];

      if (enzo::target::gpu_active()) {
        this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        this->RequireOnDevice(enzo::target::kParticleAccel,
                              enzo::target::AccessMode::kWriteOverwrite);
        const FLOAT *px = this->GetDeviceParticlePosition(0);
        const FLOAT *py = this->GetDeviceParticlePosition(1);
        const FLOAT *pz = this->GetDeviceParticlePosition(2);
        const Real *vx = this->GetDeviceParticleVelocity(0);
        const Real *vy = this->GetDeviceParticleVelocity(1);
        const Real *vz = this->GetDeviceParticleVelocity(2);
        const Real *ax_f = this->GetDeviceAccelerationField(0);
        const Real *ay_f = this->GetDeviceAccelerationField(1);
        const Real *az_f = this->GetDeviceAccelerationField(2);
        Real *pax = this->GetDeviceParticleAcceleration(0);
        Real *pay = this->GetDeviceParticleAcceleration(1);
        Real *paz = this->GetDeviceParticleAcceleration(2);
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint p) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
        });
      } else {
        const FLOAT *px = ParticlePosition[0];
        const FLOAT *py = ParticlePosition[1];
        const FLOAT *pz = ParticlePosition[2];
        const Real *vx = ParticleVelocity[0];
        const Real *vy = ParticleVelocity[1];
        const Real *vz = ParticleVelocity[2];
        const Real *ax_f = AccelerationField[0];
        const Real *ay_f = AccelerationField[1];
        const Real *az_f = AccelerationField[2];
        Real *pax = ParticleAcceleration[0];
        Real *pay = ParticleAcceleration[1];
        Real *paz = ParticleAcceleration[2];

        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 2048) schedule(static)
#endif
        for (Eint p = 0; p < NumberOfParticles; p++) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
        }
      }
    } else {
      if (enzo::target::gpu_active()) {
        this->RequireOnHost(enzo::target::kAccel | enzo::target::kParticles,
                            enzo::target::AccessMode::kReadWrite);
      }
      this->ClearParticleAccelerations();

      /* Move particles 1/2 step forward in preparation for interpolation. */

      this->UpdateParticlePosition(0.5 * dtFixed);

      /* Interpolate the accelerations back to the grid and particles. */

      this->InterpolateParticlePositions(this, DiffType);

      /* Move particles 1/2 step backwards to return to original positions. */

      this->UpdateParticlePosition(-0.5 * dtFixed);
    }

    /* Reuse AccelerationField for baryon cells when DiffType matches (non-Zeus). */

    if (NumberOfBaryonFields > 0 && HydroMethod != Zeus_Hydro) {
      accel_reusable = true;
    } else {
      this->DeleteAccelerationField();
    }

  }  // end: if (NumberOfParticles > 0)

  /* Compute acceleration field for cells. */

  if (NumberOfBaryonFields > 0 && !accel_reusable) {
    /* Zeus hydro requires the acceleration field to be face-centered,
       while ppm assumed it is cell-centered. */

    DiffType = (HydroMethod == Zeus_Hydro) ? DIFFERENCE_TYPE_STAGGERED : DIFFERENCE_TYPE_NORMAL;

    if (this->ComputeAccelerationField(DiffType, level) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeAccelerationField.\n");
    }

  }  // end: if (NumberOfBaryonFields > 0)

  return SUCCESS;
}

namespace {

struct GravPotAccelGridDesc {
  const Real *d_pot;
  Real *d_acc;
  std::size_t astride;
  Eint ddim0, ddim1, ddim2;
  Eint sdim0, sdim1;
  Eint st0, st1, st2;
  Real dx, dy, dz;
};

struct GravPartGatherGridDesc {
  const FLOAT *px, *py, *pz;
  const Real *vx, *vy, *vz;
  const Real *ax_f, *ay_f, *az_f;
  Real *pax, *pay, *paz;
  FLOAT le0, le1, le2, fact;
  Real half_coef;
  Eint dim0, dim1, dim2;
  Eint npart;
};

struct GravRadPresGridDesc {
  Real *d_acc;
  const Real *d_baryon;
  std::size_t astride;
  std::size_t bstride;
  Eint dim0, dim1;
  Eint gs0, gs1, gs2;
  Eint nx, ny, nz;
  Eint rp0, rp1, rp2;
};

struct GravBatchTile {
  Eint grid_idx;
  Eint start_idx;
};

inline std::size_t grav_align128(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

}  // namespace

bool EnzoComputeLevelGravityAccelBatch(grid **Grids, Eint NumberOfGrids, Eint level) {
  if (!enzo::target::gpu_active() || !SelfGravity || NumberOfGrids <= 0 || Grids == NULL)
    return false;
  if (level > MaximumGravityRefinementLevel || HydroMethod == Zeus_Hydro || ComputePotential ||
      ProblemType == 29) {
    return false;
  }
#ifdef SMOOTH_ACCEL
  if (level > MaximumGravityRefinementLevel)
    return false;
#endif

  /* Validate all local grids are 3D and have no active particles. */
  for (Eint gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
      continue;
    if (g->GetGridRank() != 3 || g->ReturnNumberOfActiveParticles() > 0)
      return false;
    if ((g->ReturnNumberOfParticles() > 0 || g->ReturnNumberOfBaryonFields() > 0) &&
        g->ReturnGravitatingMassFieldCellSize() <= FLOAT(0.0)) {
      return false;
    }
  }

  constexpr Eint kTile = 256;
  std::vector<GravPotAccelGridDesc> h_pot_grids;
  std::vector<GravBatchTile> h_pot_tiles;
  std::vector<GravPartGatherGridDesc> h_part_grids;
  std::vector<GravBatchTile> h_part_tiles;
  std::vector<GravRadPresGridDesc> h_rp_grids;
  std::vector<GravBatchTile> h_rp_tiles;

  h_pot_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_part_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
#ifdef TRANSFER
  const bool do_rpres = (RadiativeTransfer && RadiationPressure);
  if (do_rpres)
    h_rp_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
#else
  const bool do_rpres = false;
#endif

  bool have_exp = false;
  FLOAT exp_time = FLOAT(0.0);
  Real exp_dt = Real(0.0);
  FLOAT a_full = 1.0, a_half = 1.0;

  for (Eint gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
      continue;

    const Eint npart = g->ReturnNumberOfParticles();
    const Eint nbary = g->ReturnNumberOfBaryonFields();
    if (npart == 0 && nbary == 0 && !do_rpres)
      continue;

    Eint rank = 0;
    Eint dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    const Eint gs0 = g->GetGridStartIndex(0);
    const Eint gs1 = g->GetGridStartIndex(1);
    const Eint gs2 = g->GetGridStartIndex(2);
    const Eint ge0 = g->GetGridEndIndex(0);
    const Eint ge1 = g->GetGridEndIndex(1);
    const Eint ge2 = g->GetGridEndIndex(2);
    const Eint nx = ge0 - gs0 + 1;
    const Eint ny = ge1 - gs1 + 1;
    const Eint nz = ge2 - gs2 + 1;
    const FLOAT cw0 = (right[0] - left[0]) / FLOAT(nx);
    const FLOAT cw1 = (right[1] - left[1]) / FLOAT(ny);
    const FLOAT cw2 = (right[2] - left[2]) / FLOAT(nz);
    const FLOAT cle0 = left[0] - FLOAT(gs0) * cw0;
    const FLOAT cle1 = left[1] - FLOAT(gs1) * cw1;
    const FLOAT cle2 = left[2] - FLOAT(gs2) * cw2;
    const Eint size = dims[0] * dims[1] * dims[2];

    const FLOAT gtime = g->ReturnTime();
    const Real gdt = g->ReturnTimeStep();
    if (!have_exp || gtime != exp_time || gdt != exp_dt) {
      FLOAT dadt = 0.0;
      a_full = 1.0;
      a_half = 1.0;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(gtime + 0.5 * gdt, &a_full, &dadt) == FAIL) {
          ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: CosmologyComputeExpansionFactor failed.");
        }
        if (CosmologyComputeExpansionFactor(gtime + 0.5 * fabs(0.5 * gdt), &a_half, &dadt) ==
            FAIL) {
          ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: CosmologyComputeExpansionFactor failed.");
        }
      }
      exp_time = gtime;
      exp_dt = gdt;
      have_exp = true;
    }

    if (npart > 0 || nbary > 0) {
      g->AllocateAccelSlab(size, false);
      g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
      const Real *d_pot = g->GetDevicePotentialField();
      Real *d_acc = g->GetDeviceAccelSlab();
      const std::size_t astride = static_cast<std::size_t>(g->GetAccelFieldStride());
      const FLOAT gmf_cs = g->ReturnGravitatingMassFieldCellSize();

      GravPotAccelGridDesc pd{};
      pd.d_pot = d_pot;
      pd.d_acc = d_acc;
      pd.astride = astride;
      pd.ddim0 = dims[0];
      pd.ddim1 = dims[1];
      pd.ddim2 = dims[2];
      pd.sdim0 = g->ReturnGravitatingMassFieldDimension(0);
      pd.sdim1 = g->ReturnGravitatingMassFieldDimension(1);
      pd.st0 = enzo::nint((cle0 - g->ReturnGravitatingMassFieldLeftEdge(0)) / cw0);
      pd.st1 = enzo::nint((cle1 - g->ReturnGravitatingMassFieldLeftEdge(1)) / cw1);
      pd.st2 = enzo::nint((cle2 - g->ReturnGravitatingMassFieldLeftEdge(2)) / cw2);
      pd.dx = static_cast<Real>(a_full * gmf_cs);
      pd.dy = pd.dx;
      pd.dz = pd.dx;

      const Eint pgi = static_cast<Eint>(h_pot_grids.size());
      h_pot_grids.push_back(pd);
      for (Eint cs = 0; cs < size; cs += kTile) {
        h_pot_tiles.push_back({pgi, cs});
      }

      if (npart > 0) {
        g->DeleteParticleAcceleration();
        g->AllocateParticleAccelSlab(npart, 3, false);
        g->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        g->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kWriteOverwrite);

        GravPartGatherGridDesc gd{};
        gd.px = g->GetDeviceParticlePosition(0);
        gd.py = g->GetDeviceParticlePosition(1);
        gd.pz = g->GetDeviceParticlePosition(2);
        gd.vx = g->GetDeviceParticleVelocity(0);
        gd.vy = g->GetDeviceParticleVelocity(1);
        gd.vz = g->GetDeviceParticleVelocity(2);
        gd.ax_f = d_acc;
        gd.ay_f = d_acc + astride;
        gd.az_f = d_acc + 2 * astride;
        gd.pax = g->GetDeviceParticleAcceleration(0);
        gd.pay = g->GetDeviceParticleAcceleration(1);
        gd.paz = g->GetDeviceParticleAcceleration(2);
        gd.le0 = cle0;
        gd.le1 = cle1;
        gd.le2 = cle2;
        gd.fact = FLOAT(1.0) / gmf_cs;
        gd.half_coef = static_cast<Real>((Real(0.5) * gdt) / a_half);
        gd.dim0 = dims[0];
        gd.dim1 = dims[1];
        gd.dim2 = dims[2];
        gd.npart = npart;

        const Eint kgi = static_cast<Eint>(h_part_grids.size());
        h_part_grids.push_back(gd);
        for (Eint ps = 0; ps < npart; ps += kTile) {
          h_part_tiles.push_back({kgi, ps});
        }
      }
    }

#ifdef TRANSFER
    if (do_rpres && nbary > 0) {
      Eint rp0 = -1, rp1 = -1, rp2 = -1;
      if (g->IdentifyRadiationPressureFields(rp0, rp1, rp2) == FAIL) {
        ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: IdentifyRadiationPressureFields failed.");
      }
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      GravRadPresGridDesc rpd{};
      rpd.d_acc = g->GetDeviceAccelSlab();
      rpd.d_baryon = g->GetDeviceBaryonSlab();
      rpd.astride = static_cast<std::size_t>(g->GetAccelFieldStride());
      rpd.bstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      rpd.dim0 = dims[0];
      rpd.dim1 = dims[1];
      rpd.gs0 = gs0;
      rpd.gs1 = gs1;
      rpd.gs2 = gs2;
      rpd.nx = nx;
      rpd.ny = ny;
      rpd.nz = nz;
      rpd.rp0 = rp0;
      rpd.rp1 = rp1;
      rpd.rp2 = rp2;
      const Eint nact = nx * ny * nz;
      if (rpd.d_acc != nullptr && rpd.d_baryon != nullptr && nact > 0) {
        const Eint rgi = static_cast<Eint>(h_rp_grids.size());
        h_rp_grids.push_back(rpd);
        for (Eint cs = 0; cs < nact; cs += kTile) {
          h_rp_tiles.push_back({rgi, cs});
        }
      }
    }
#endif
  }

  /* Pack all 3 descriptor+tile tables into ONE device buffer (1 H2D for entire level!). */
  const std::size_t b_pg =
      h_pot_grids.empty() ? sizeof(GravPotAccelGridDesc) : (h_pot_grids.size() * sizeof(GravPotAccelGridDesc));
  const std::size_t b_pt =
      h_pot_tiles.empty() ? sizeof(GravBatchTile) : (h_pot_tiles.size() * sizeof(GravBatchTile));
  const std::size_t b_kg = h_part_grids.empty()
                               ? sizeof(GravPartGatherGridDesc)
                               : (h_part_grids.size() * sizeof(GravPartGatherGridDesc));
  const std::size_t b_kt =
      h_part_tiles.empty() ? sizeof(GravBatchTile) : (h_part_tiles.size() * sizeof(GravBatchTile));
  const std::size_t b_rg =
      h_rp_grids.empty() ? sizeof(GravRadPresGridDesc) : (h_rp_grids.size() * sizeof(GravRadPresGridDesc));
  const std::size_t b_rt =
      h_rp_tiles.empty() ? sizeof(GravBatchTile) : (h_rp_tiles.size() * sizeof(GravBatchTile));

  const std::size_t o_pg = 0;
  const std::size_t o_pt = grav_align128(b_pg);
  const std::size_t o_kg = grav_align128(o_pt + b_pt);
  const std::size_t o_kt = grav_align128(o_kg + b_kg);
  const std::size_t o_rg = grav_align128(o_kt + b_kt);
  const std::size_t o_rt = grav_align128(o_rg + b_rg);
  const std::size_t total_bytes = grav_align128(o_rt + b_rt);

  if (h_pot_tiles.empty() && h_part_tiles.empty() && h_rp_tiles.empty())
    return true;

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  if (!h_pot_grids.empty())
    std::memcpy(h_pack.data() + o_pg, h_pot_grids.data(), b_pg);
  if (!h_pot_tiles.empty())
    std::memcpy(h_pack.data() + o_pt, h_pot_tiles.data(), b_pt);
  if (!h_part_grids.empty())
    std::memcpy(h_pack.data() + o_kg, h_part_grids.data(), b_kg);
  if (!h_part_tiles.empty())
    std::memcpy(h_pack.data() + o_kt, h_part_tiles.data(), b_kt);
  if (!h_rp_grids.empty())
    std::memcpy(h_pack.data() + o_rg, h_rp_grids.data(), b_rg);
  if (!h_rp_tiles.empty())
    std::memcpy(h_pack.data() + o_rt, h_rp_tiles.data(), b_rt);

  auto *d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
  enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);

  const auto *d_pg = reinterpret_cast<const GravPotAccelGridDesc *>(d_pack + o_pg);
  const auto *d_pt = reinterpret_cast<const GravBatchTile *>(d_pack + o_pt);
  const auto *d_kg = reinterpret_cast<const GravPartGatherGridDesc *>(d_pack + o_kg);
  const auto *d_kt = reinterpret_cast<const GravBatchTile *>(d_pack + o_kt);
  const auto *d_rg = reinterpret_cast<const GravRadPresGridDesc *>(d_pack + o_rg);
  const auto *d_rt = reinterpret_cast<const GravBatchTile *>(d_pack + o_rt);

  /* Kernel 1: Batched ComputeAccelerationField (Potential -> AccelerationField) */
  if (!h_pot_tiles.empty()) {
    const std::size_t nthr = h_pot_tiles.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_pg, d_pt)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const GravBatchTile tile = d_pt[bid];
      const GravPotAccelGridDesc pd = d_pg[tile.grid_idx];
      const Eint idx = tile.start_idx + tid;
      const Eint size = pd.ddim0 * pd.ddim1 * pd.ddim2;
      if (idx < size) {
        const Eint dplane = pd.ddim0 * pd.ddim1;
        const Eint k = idx / dplane;
        const Eint rem = idx - k * dplane;
        const Eint j = rem / pd.ddim0;
        const Eint i = rem - j * pd.ddim0;
        const std::size_t sy = static_cast<std::size_t>(pd.sdim0);
        const std::size_t sz = sy * static_cast<std::size_t>(pd.sdim1);
        const std::size_t sidx = static_cast<std::size_t>(k + pd.st2) * sz +
                                 static_cast<std::size_t>(j + pd.st1) * sy +
                                 static_cast<std::size_t>(i + pd.st0);
        const Real *d_pot = pd.d_pot;
        Real *d_acc = pd.d_acc;
        const std::size_t astride = pd.astride;
#if defined(GRAVITY_4S) && !defined(GRAVITY_6S)
        const Real f1 = Real(-1.0) / (pd.dx * Real(12.0));
        const Real f2 = Real(-1.0) / (pd.dy * Real(12.0));
        const Real f3 = Real(-1.0) / (pd.dz * Real(12.0));
        d_acc[idx] = f1 * (-d_pot[sidx + 2] + Real(8.0) * d_pot[sidx + 1] -
                           Real(8.0) * d_pot[sidx - 1] + d_pot[sidx - 2]);
        d_acc[astride + idx] = f2 * (-d_pot[sidx + 2 * sy] + Real(8.0) * d_pot[sidx + sy] -
                                     Real(8.0) * d_pot[sidx - sy] + d_pot[sidx - 2 * sy]);
        d_acc[2 * astride + idx] = f3 * (-d_pot[sidx + 2 * sz] + Real(8.0) * d_pot[sidx + sz] -
                                         Real(8.0) * d_pot[sidx - sz] + d_pot[sidx - 2 * sz]);
#elif defined(GRAVITY_6S)
        const Real f1 = Real(-1.0) / (pd.dx * Real(60.0));
        const Real f2 = Real(-1.0) / (pd.dy * Real(60.0));
        const Real f3 = Real(-1.0) / (pd.dz * Real(60.0));
        d_acc[idx] = f1 * (d_pot[sidx + 3] - Real(9.0) * d_pot[sidx + 2] +
                           Real(45.0) * d_pot[sidx + 1] - Real(45.0) * d_pot[sidx - 1] +
                           Real(9.0) * d_pot[sidx - 2] - d_pot[sidx - 3]);
        d_acc[astride + idx] = f2 * (d_pot[sidx + 3 * sy] - Real(9.0) * d_pot[sidx + 2 * sy] +
                                     Real(45.0) * d_pot[sidx + sy] - Real(45.0) * d_pot[sidx - sy] +
                                     Real(9.0) * d_pot[sidx - 2 * sy] - d_pot[sidx - 3 * sy]);
        d_acc[2 * astride + idx] =
            f3 * (d_pot[sidx + 3 * sz] - Real(9.0) * d_pot[sidx + 2 * sz] +
                  Real(45.0) * d_pot[sidx + sz] - Real(45.0) * d_pot[sidx - sz] +
                  Real(9.0) * d_pot[sidx - 2 * sz] - d_pot[sidx - 3 * sz]);
#else
        const Real f1 = Real(-0.5) / pd.dx;
        const Real f2 = Real(-0.5) / pd.dy;
        const Real f3 = Real(-0.5) / pd.dz;
        d_acc[idx] = f1 * (d_pot[sidx + 1] - d_pot[sidx - 1]);
        d_acc[astride + idx] = f2 * (d_pot[sidx + sy] - d_pot[sidx - sy]);
        d_acc[2 * astride + idx] = f3 * (d_pot[sidx + sz] - d_pot[sidx - sz]);
#endif
      }
    }
  }

  /* Kernel 2: Batched fused CIC particle acceleration gather */
  if (!h_part_tiles.empty()) {
    const std::size_t nthr = h_part_tiles.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_kg, d_kt)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const GravBatchTile tile = d_kt[bid];
      const GravPartGatherGridDesc gd = d_kg[tile.grid_idx];
      const Eint p = tile.start_idx + tid;
      if (p < gd.npart) {
        enzo::cic::gather_cic_3d_vec3(gd.px[p], gd.py[p], gd.pz[p], gd.vx[p], gd.vy[p], gd.vz[p],
                                      gd.half_coef, gd.le0, gd.le1, gd.le2, gd.fact, gd.dim0,
                                      gd.dim1, gd.dim2, gd.ax_f, gd.ay_f, gd.az_f, gd.pax[p],
                                      gd.pay[p], gd.paz[p]);
      }
    }
  }

  /* Kernel 3: Batched AddRadiationPressureAcceleration (gas AccelerationField) */
  if (!h_rp_tiles.empty()) {
    const std::size_t nthr = h_rp_tiles.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_rg, d_rt)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const GravBatchTile tile = d_rt[bid];
      const GravRadPresGridDesc rpd = d_rg[tile.grid_idx];
      const Eint c = tile.start_idx + tid;
      const Eint nact = rpd.nx * rpd.ny * rpd.nz;
      if (c < nact) {
        const Eint nxy = rpd.nx * rpd.ny;
        const Eint kk = c / nxy;
        const Eint rem = c - kk * nxy;
        const Eint jj = rem / rpd.nx;
        const Eint ii = rem - jj * rpd.nx;
        const std::size_t idx = static_cast<std::size_t>(((kk + rpd.gs2) * rpd.dim1 + (jj + rpd.gs1)) *
                                                             rpd.dim0 +
                                                         (ii + rpd.gs0));
        rpd.d_acc[idx] += rpd.d_baryon[static_cast<std::size_t>(rpd.rp0) * rpd.bstride + idx];
        rpd.d_acc[rpd.astride + idx] +=
            rpd.d_baryon[static_cast<std::size_t>(rpd.rp1) * rpd.bstride + idx];
        rpd.d_acc[2 * rpd.astride + idx] +=
            rpd.d_baryon[static_cast<std::size_t>(rpd.rp2) * rpd.bstride + idx];
      }
    }
  }

  enzo::device_pool::free_device_slab(d_pack, total_bytes);
  return true;
}
