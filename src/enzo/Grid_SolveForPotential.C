/***********************************************************************
/
/  GRID CLASS (SOLVE POISSON ON POTENTIAL FIELD)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include "preincludes.h"

#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "PotentialBatchTypes.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

int MultigridSolver(Real *RHS, Real *Solution, int Rank, int TopDims[], Real &norm, Real &mean,
                    int start_depth, Real tolerance, int max_iter);
int MultigridSolverBatch(int num_patches, Real *const RHS_in[], Real *const Sol_in[],
                         const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter);
int MultigridSolverBatchDevice(int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
                               const int TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                               int max_iter, Real *out_norms = nullptr, Real *out_means = nullptr);
extern "C" void FORTRAN_NAME(smooth2)(Real *source, Real *dest, int *ndim, int *sdim1, int *sdim2,
                                      int *sdim3);

#define TOLERANCE 2.0e-6
#define MAX_ITERATION 20

namespace {

// Computes time-centered expansion factor a(t), Poisson RHS scaling factor,
// cell count, and multigrid tolerance shared by SolveForPotential and
// PreparePotentialRHS.
void compute_potential_rhs_params(int grid_rank, const int gmf_dims[MAX_DIMENSION],
                                  FLOAT gmf_cell_size, FLOAT grid_time, Real grid_dt,
                                  FLOAT &potential_time, int &size_out, Real &constant_out,
                                  Real &tol_dim_out) {
  if (potential_time < 0) {
    potential_time = grid_time + 0.5 * grid_dt;
  }
  FLOAT a = 1;
  FLOAT dadt = 0;
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(potential_time, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
    }
  }
  int size = 1;
  Real inv_vol = 1;
  for (int dim = 0; dim < grid_rank; ++dim) {
    size *= gmf_dims[dim];
    inv_vol *= (gmf_dims[dim] - 1);
  }
  const Real base_tol = TOLERANCE * enzo::pow(0.1, 3 - grid_rank);
  tol_dim_out = enzo::max(sqrt(Real(size)) * Real(1e-6), base_tol);
  constant_out = GravitationalConstant * inv_vol * enzo::pow(gmf_cell_size, 2) / a;
  size_out = size;
}

}  // namespace

// Precomputes the scaled host Poisson RHS (GravitatingMassField * Constant) and
// multigrid convergence tolerance once per level across all PotentialIterations.
int grid::PreparePotentialRHS(FLOAT PotentialTime, Real *out_rhs, Real &out_tol) {
  if (MyProcessorNumber != ProcessorNumber || GravitatingMassField == NULL || out_rhs == NULL) {
    return SUCCESS;
  }
  int size = 1;
  Real Constant = 0;
  compute_potential_rhs_params(GridRank, GravitatingMassFieldDimension,
                               GravitatingMassFieldCellSize, Time, dtFixed, PotentialTime, size,
                               Constant, out_tol);
  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
    this->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
  }
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 8192) num_threads(inner_nt) schedule(static)
#endif
  for (int i = 0; i < size; ++i) {
    out_rhs[i] = GravitatingMassField[i] * Constant;
  }
  return SUCCESS;
}

// Solves host multigrid Poisson relaxation on PotentialField reusing a
// precomputed scaled RHS array and convergence tolerance.
int grid::SolveForPotentialWithRHS(int level, Real *rhs, Real tol_dim) {
  if (MyProcessorNumber != ProcessorNumber || GravitatingMassField == NULL || rhs == NULL) {
    return SUCCESS;
  }
  LCAPERF_START("grid_SolveForPotential");
  START_GRID_TIMER;
  const int GravitySmooth = 0;
  Real norm = huge_number;
  Real mean = norm;
  if (MultigridSolver(rhs, PotentialField, GridRank, GravitatingMassFieldDimension, norm, mean,
                      GravitySmooth, tol_dim, MAX_ITERATION) == FAIL) {
    ENZO_FAIL("Error in MultigridDriver.\n");
  }
  LCAPERF_STOP("grid_SolveForPotential");
  END_GRID_TIMER(0);
  return SUCCESS;
}

// Batched host multigrid Poisson solve reusing precomputed scaled RHS arrays
// and tolerances across up to kMaxBatch 3D grids on the owning rank.
int grid::SolveForPotentialBatchWithRHS(grid *Grids[], Real *const rhs_ptrs[], const Real tols[],
                                        int NumberOfGrids, int level) {
  static constexpr int kMaxBatch = 32;
  if (NumberOfGrids < 2 || NumberOfGrids > kMaxBatch) {
    for (int g = 0; g < NumberOfGrids; ++g) {
      if (Grids[g]->SolveForPotentialWithRHS(level, rhs_ptrs[g], tols[g]) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }
  int nb = 0;
  grid *active_grids[kMaxBatch];
  Real *act_rhs[kMaxBatch];
  Real *act_sol[kMaxBatch];
  Real act_tols[kMaxBatch];
  int dims[kMaxBatch][MAX_DIMENSION];
  for (int g = 0; g < NumberOfGrids; ++g) {
    grid *cur = Grids[g];
    if (MyProcessorNumber != cur->ProcessorNumber || cur->GravitatingMassField == NULL ||
        rhs_ptrs[g] == NULL) {
      continue;
    }
    if (cur->GridRank != 3) {
      for (int gg = 0; gg < NumberOfGrids; ++gg) {
        if (Grids[gg]->SolveForPotentialWithRHS(level, rhs_ptrs[gg], tols[gg]) == FAIL) {
          return FAIL;
        }
      }
      return SUCCESS;
    }
    for (int d = 0; d < 3; ++d) {
      dims[nb][d] = cur->GravitatingMassFieldDimension[d];
    }
    active_grids[nb] = cur;
    act_rhs[nb] = rhs_ptrs[g];
    act_sol[nb] = cur->PotentialField;
    act_tols[nb] = tols[g];
    ++nb;
  }
  // Collect locally owned 3D grids up to kMaxBatch and delegate to MultigridSolverBatch.
  if (nb == 0) {
    return SUCCESS;
  }
  if (nb == 1) {
    return active_grids[0]->SolveForPotentialWithRHS(level, act_rhs[0], act_tols[0]);
  }
  if (MultigridSolverBatch(nb, act_rhs, act_sol, dims, act_tols, MAX_ITERATION) == FAIL) {
    ENZO_FAIL("Error in MultigridSolverBatch.\n");
  }
  return SUCCESS;
}

/*
 * Purpose:
 *   Solves the discrete Poisson equation for the gravitational potential field on a single
 *   grid from its GravitatingMassField using multigrid relaxation on the host or GPU.
 *
 * Physics, Units, & Equations:
 *   Evaluates Poisson's equation with RHS = GravitationalConstant * InverseVolumeElement *
 *   (GravitatingMassFieldCellSize^2 / a) * GravitatingMassField, where GravitationalConstant
 *   includes 4*pi*G in Enzo code units and the expansion factor a(t) is centered at
 *   PotentialTime (defaulting to Time + 0.5*dtFixed when PotentialTime < 0). Convergence
 *   tolerance scales as max(sqrt(size)*1e-6, TOLERANCE * 0.1^(3 - GridRank)).
 *
 * Algorithm Steps:
 *   Step 1: Compute time-centered cosmology factor a(t), grid volume scaling, and tolerance.
 *   Step 2: When OpenMP GPU offload is active in 3D, allocate a device RHS slab and invoke
 *           either persistent teams multigrid (fused scaling) or MultigridSolverBatchDevice.
 *   Step 3: Otherwise ensure host residency and scale GravitatingMassField into a reusable
 *           thread-local RHS buffer in parallel.
 *   Step 4: Run host MultigridSolver up to MAX_ITERATION V-cycles into PotentialField.
 *
 * Residency & Invariants:
 *   Executes only on MyProcessorNumber == ProcessorNumber when GravitatingMassField != NULL.
 *   GPU path requires 3D grids without GRAVITY_4S/GRAVITY_6S stencils.
 */
int grid::SolveForPotential(int level, FLOAT PotentialTime) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (GravitatingMassField == NULL)  // if this is not set we have nothing to do.
    return SUCCESS;

  LCAPERF_START("grid_SolveForPotential");
  START_GRID_TIMER;

  // Step 1: Compute time-centered expansion factor a(t), RHS scaling, and tolerance.

  int size = 1;
  int i = 0;
  Real tol_dim = 0;
  Real Constant = 0;
  compute_potential_rhs_params(GridRank, GravitatingMassFieldDimension,
                               GravitatingMassFieldCellSize, Time, dtFixed, PotentialTime, size,
                               Constant, tol_dim);

  thread_local std::vector<Real> pot_rhs_buf;
  if (pot_rhs_buf.size() < static_cast<std::size_t>(size)) {
    pot_rhs_buf.resize(static_cast<std::size_t>(size));
  }
  Real *rhs = pot_rhs_buf.data();

  // Step 2: Dispatch 3D GPU multigrid solve using device-pool RHS slab when offload is active.

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::target::gpu_active() && GridRank == 3) {
    this->EnsurePotentialSlab(size, false);
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
    Real *d_gmf = this->GetDeviceGravitatingMassField();
    Real *d_pot = this->GetDevicePotentialField();
    const std::size_t rhs_bytes = static_cast<std::size_t>(size) * sizeof(Real);
    Real *d_rhs = static_cast<Real *>(enzo::device_pool::alloc_device_slab(rhs_bytes));

    int dims_arr[1][MAX_DIMENSION] = {{GravitatingMassFieldDimension[0],
                                       GravitatingMassFieldDimension[1],
                                       GravitatingMassFieldDimension[2]}};
    Real *rhs_arr[1] = {d_rhs};
    Real *sol_arr[1] = {d_pot};
    Real tol_arr[1] = {tol_dim};
    Real mg_norm = huge_number, mg_mean = huge_number;
    int ret = SUCCESS;
    // Persistent teams kernel fuses RHS scaling into multigrid; fallback scales via kernel.
    if (enzo::grav::QueryPersistentMultigridTeams() > 0) {
      const enzo::grav::MGRhsScaleDesc scale_desc = {d_gmf, d_rhs, Constant, size};
      ret = enzo::grav::MultigridSolverPersistentDevice(1, rhs_arr, sol_arr, dims_arr, tol_arr,
                                                        MAX_ITERATION, 1, &scale_desc, nullptr, 0,
                                                        nullptr, 0, 0, &mg_norm, &mg_mean);
    } else {
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(size, pol, [=](int idx) { d_rhs[idx] = d_gmf[idx] * Constant; });
      ret = MultigridSolverBatchDevice(1, rhs_arr, sol_arr, dims_arr, tol_arr, MAX_ITERATION,
                                       &mg_norm, &mg_mean);
    }
    enzo::device_pool::free_device_slab(d_rhs, rhs_bytes);
    if (ret == FAIL) {
      ENZO_FAIL("Error in MultigridSolverBatchDevice.\n");
    }
    LCAPERF_STOP("grid_SolveForPotential");
    END_GRID_TIMER(0);
    return SUCCESS;
  }
#endif

  // Step 3: Ensure host residency and compute scaled Poisson RHS in parallel.
  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
    this->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
  }

#define NO_SMOOTH_SOURCE
#ifdef SMOOTH_SOURCE

  FORTRAN_NAME(smooth2)(GravitatingMassField, rhs, &GridRank, GravitatingMassFieldDimension,
                        GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2);
  for (i = 0; i < size; i++)
    rhs[i] *= Constant;

#else /* SMOOTH_SOURCE */

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 8192) num_threads(inner_nt) schedule(static)
#endif
  for (i = 0; i < size; i++)
    rhs[i] = GravitatingMassField[i] * Constant;

#endif /* SMOOTH_SOURCE */

  // Step 4: Run host MultigridSolver on PotentialField (GravitySmooth forced to 0).

  int GravitySmooth = enzo::max(level - MaximumGravityRefinementLevel, 0);
  GravitySmooth = 0;

  Real norm = huge_number, mean = norm;

  if (MultigridSolver(rhs, PotentialField, GridRank, GravitatingMassFieldDimension, norm, mean,
                      GravitySmooth, tol_dim, MAX_ITERATION) == FAIL) {
    ENZO_FAIL("Error in MultigridDriver.\n");
  }

  /* rhs uses reusable thread_local buffer. */

#define NO_POTENTIALDEBUGOUTPUT
#ifdef POTENTIALDEBUGOUTPUT
  for (int i = 0; i < GridDimension[0]; i++) {
    int igrid = GRIDINDEX_NOGHOST(i, (GridEndIndex[0] + GridStartIndex[0]) / 2,
                                  (GridEndIndex[0] + GridStartIndex[0]) / 2);
    enzo::print("i: {} \t SolvedSub {:g}\n", i, PotentialField[igrid]);
  }
  Real maxPot = -1e30, minPot = 1e30;
  Real maxGM = -1e30, minGM = 1e30;
  for (int i = 0; i < size; i++) {
    maxPot = enzo::max(maxPot, PotentialField[i]);
    minPot = enzo::min(minPot, PotentialField[i]);
    maxGM = enzo::max(maxGM, GravitatingMassField[i]);
    minGM = enzo::min(minGM, GravitatingMassField[i]);
  }
  if (debug1)
    enzo::print("SolvedPotential: Potential minimum: {:g} \t maximum: {:g}\n", minPot, maxPot);
  if (debug1)
    enzo::print("SolvedPotential: GM minimum: {:g} \t maximum: {:g}\n", minGM, maxGM);

#endif

  LCAPERF_STOP("grid_SolveForPotential");
  END_GRID_TIMER(0);
  return SUCCESS;
}

/*
 * Purpose:
 *   Solves Poisson's equation across a batch of Grids[] on the GPU, optionally iterating
 *   boundary exchanges inside MultigridSolverPersistentDevice using pot_dests/pot_overlaps.
 *
 * Physics & Discretization:
 *   Computes the same time-centered comoving RHS scaling and sqrt(size)*1e-6 tolerance floor
 *   as grid::SolveForPotential for each local 3D grid with non-null GravitatingMassField.
 *
 * Algorithm Steps:
 *   Step 1: Collect local 3D grids, compute per-grid RHS constants, tolerances, and aligned
 *           device-slab offsets; fall back to SolveForPotential if any grid is non-3D.
 *   Step 2: Allocate one aligned device-pool slab for all RHS fields (and MGRhsScaleDesc
 *           slots when non-persistent) and ensure input/output GPU residency.
 *   Step 3: Execute MultigridSolverPersistentDevice (fused scaling + iterative boundary
 *           exchange) or launch a batched 1D scaling kernel + MultigridSolverBatchDevice.
 *   Step 4: Release the temporary device slab and fall back to SolveForPotentialBatch on CPU.
 *
 * Residency & Invariants:
 *   Uses thread_local host staging buffers and packed device slabs to avoid per-grid device
 *   allocations. Requires 3D grids and OpenMP GPU offload without GRAVITY_4S/GRAVITY_6S.
 */
namespace {

struct PreSolvedLevelPotRecord {
  bool valid = false;
  std::uint64_t cache_gen = 0;
  FLOAT eval_time = FLOAT(0.0);
  std::vector<std::pair<grid *, std::uint64_t>> sorted_grids;
};

PreSolvedLevelPotRecord g_presolved_pot[MAX_DEPTH_OF_HIERARCHY];

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
struct LevelRhsSlabCache {
  void *d_slab = nullptr;
  std::size_t bytes = 0;
  int dev = -1;
  bool in_use = false;
};

LevelRhsSlabCache g_level_rhs_cache[MAX_DEPTH_OF_HIERARCHY];
bool g_level_rhs_evictor_registered = false;

void evict_level_rhs_slab_cache_from_level(int min_level) noexcept {
  const int start_l = std::max(0, min_level);
  for (int l = start_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (g_level_rhs_cache[l].in_use) {
      continue;
    }
    if (g_level_rhs_cache[l].d_slab != nullptr) {
      enzo::device_pool::free_device_slab(g_level_rhs_cache[l].d_slab, g_level_rhs_cache[l].bytes);
      g_level_rhs_cache[l].d_slab = nullptr;
      g_level_rhs_cache[l].bytes = 0;
      g_level_rhs_cache[l].dev = -1;
    }
  }
}

void ensure_level_rhs_evictor_registered() {
  if (!g_level_rhs_evictor_registered) {
    g_level_rhs_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor(
        []() noexcept { evict_level_rhs_slab_cache_from_level(0); });
    enzo::device_pool::register_vram_cache_level_evictor(&evict_level_rhs_slab_cache_from_level);
  }
}
#endif

int SolveForPotentialIterativeBatchImpl(grid *Grids[], int NumberOfGrids, int level,
                                        FLOAT PotentialTime, [[maybe_unused]] int NumIterations,
                                        [[maybe_unused]] const void *pot_dests,
                                        [[maybe_unused]] int num_pot_dests,
                                        [[maybe_unused]] const void *pot_overlaps,
                                        [[maybe_unused]] int num_pot_overlaps,
                                        [[maybe_unused]] int max_pot_shell,
                                        [[maybe_unused]] bool skip_final_shell_copy) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  // Step 1: Collect local 3D grids and stage per-grid RHS constants and aligned offsets.
  if (enzo::target::gpu_active() && NumberOfGrids >= 1 && NumIterations >= 1) {
    thread_local std::vector<grid *> active_grids;
    thread_local std::vector<int> sizes;
    thread_local std::vector<Real> constants;
    thread_local std::vector<Real> tols;
    thread_local std::vector<std::array<int, MAX_DIMENSION>> dims_vec;
    active_grids.clear();
    sizes.clear();
    constants.clear();
    tols.clear();
    dims_vec.clear();
    active_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
    sizes.reserve(static_cast<std::size_t>(NumberOfGrids));
    constants.reserve(static_cast<std::size_t>(NumberOfGrids));
    tols.reserve(static_cast<std::size_t>(NumberOfGrids));
    dims_vec.reserve(static_cast<std::size_t>(NumberOfGrids));

    // Compute time-centered a(t) (cached per unique ptime) and Poisson RHS scaling.
    std::size_t total_rhs_elems = 0;
    bool have_a = false;
    FLOAT cached_ptime = FLOAT(0.0);
    FLOAT cached_a = FLOAT(1.0);
    for (int g = 0; g < NumberOfGrids; g++) {
      grid *cur = Grids[g];
      if (MyProcessorNumber != cur->ReturnProcessorNumber() ||
          cur->GetGravitatingMassFieldHost() == NULL)
        continue;
      if (cur->GetGridRank() != 3) {
        for (int gg = 0; gg < NumberOfGrids; gg++)
          if (Grids[gg]->SolveForPotential(level, PotentialTime) == FAIL)
            return FAIL;
        return SUCCESS;
      }
      FLOAT ptime =
          (PotentialTime < 0) ? (cur->ReturnTime() + 0.5 * cur->ReturnTimeStep()) : PotentialTime;
      FLOAT a = 1;
      if (ComovingCoordinates) {
        if (!have_a || ptime != cached_ptime) {
          FLOAT dadt;
          if (CosmologyComputeExpansionFactor(ptime, &cached_a, &dadt) == FAIL) {
            ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
          }
          cached_ptime = ptime;
          have_a = true;
        }
        a = cached_a;
      }
      int sz = 1;
      Real inv_vol = 1;
      std::array<int, MAX_DIMENSION> gd{};
      for (int d = 0; d < 3; d++) {
        gd[static_cast<std::size_t>(d)] = cur->ReturnGravitatingMassFieldDimension(d);
        sz *= gd[static_cast<std::size_t>(d)];
        inv_vol *= (gd[static_cast<std::size_t>(d)] - 1);
      }
      Real tol_dim = enzo::max(sqrt(Real(sz)) * Real(1e-6), Real(TOLERANCE));
      active_grids.push_back(cur);
      sizes.push_back(sz);
      constants.push_back(GravitationalConstant * inv_vol *
                          enzo::pow(cur->ReturnGravitatingMassFieldCellSize(), 2) / a);
      tols.push_back(tol_dim);
      dims_vec.push_back(gd);
      total_rhs_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(sz), sizeof(Real));
    }

    // Step 2: Acquire one aligned device slab for all RHS arrays and scale descriptors.
    // For persistent GPU multigrid, cache the RHS device slab per AMR level so repeated
    // substeps within the same RebuildHierarchy epoch reuse identical d_RHS_in[] addresses
    // and hit MultigridSolverPersistentDevice's VRAM descriptor/pyramid cache with 0 H2D.
    const int nb = static_cast<int>(active_grids.size());
    if (nb == 0)
      return SUCCESS;

    // Ensure all grid kGravMass and kPotential slabs are resident BEFORE acquiring
    // or pinning g_level_rhs_cache[level].d_slab so VRAM-pressure eviction inside
    // RequireOnDevice cannot invalidate or alias the active RHS device slab.
    for (int b = 0; b < nb; ++b) {
      grid *cur = active_grids[static_cast<std::size_t>(b)];
      const int sz = sizes[static_cast<std::size_t>(b)];
      cur->EnsurePotentialSlab(sz, false);
      cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      cur->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
    }

    const bool use_persistent = (enzo::grav::QueryPersistentMultigridTeams() > 0);
    const std::size_t rhs_data_bytes = enzo::target::align_up_bytes(total_rhs_elems * sizeof(Real));
    const std::size_t slot_raw_bytes =
        static_cast<std::size_t>(nb) * sizeof(enzo::grav::MGRhsScaleDesc);
    const std::size_t slot_bytes =
        use_persistent ? 0 : enzo::target::align_up_bytes(slot_raw_bytes);
    const std::size_t total_slab_bytes = rhs_data_bytes + slot_bytes;
    const std::size_t rhs_cache_budget =
        enzo::device_pool::vram_cache_budget_bytes(0.04, std::size_t(1024) * 1024u * 1024u);
    const bool use_cached_rhs_slab =
        (use_persistent && level >= 0 && level < MAX_DEPTH_OF_HIERARCHY && rhs_cache_budget > 0u &&
         total_slab_bytes <= rhs_cache_budget);
    std::uint8_t *d_slab_raw = nullptr;
    enzo::device_pool::ScopedCacheSlotPin rhs_cache_pin;
    if (use_cached_rhs_slab) {
      ensure_level_rhs_evictor_registered();
      const int dev = enzo::target::target_device();
      LevelRhsSlabCache &rc = g_level_rhs_cache[level];
      rhs_cache_pin.pin(rc.in_use);
      if (rc.d_slab != nullptr && (rc.bytes != total_slab_bytes || rc.dev != dev)) {
#if defined(ENZO_GPU_GRAPHS)
        enzo::graph::sync_active_backend_if_dirty();
#endif
        enzo::device_pool::free_device_slab(rc.d_slab, rc.bytes);
        rc.d_slab = nullptr;
        rc.bytes = 0;
        rc.dev = -1;
      }
      if (rc.d_slab == nullptr) {
        rc.d_slab = enzo::device_pool::alloc_device_slab(total_slab_bytes);
        rc.bytes = total_slab_bytes;
        rc.dev = dev;
      }
      d_slab_raw = static_cast<std::uint8_t *>(rc.d_slab);
    } else {
      d_slab_raw =
          static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_slab_bytes));
    }
    Real *d_rhs_all = reinterpret_cast<Real *>(d_slab_raw);

    thread_local std::vector<enzo::grav::MGRhsScaleDesc> scale_slots;
    thread_local std::vector<Real *> d_rhs_ptrs;
    thread_local std::vector<Real *> d_sol_ptrs;
    thread_local std::vector<int> raw_dims;
    scale_slots.resize(static_cast<std::size_t>(nb));
    d_rhs_ptrs.resize(static_cast<std::size_t>(nb));
    d_sol_ptrs.resize(static_cast<std::size_t>(nb));
    raw_dims.resize(static_cast<std::size_t>(nb) * MAX_DIMENSION);
    std::size_t off = 0;
    int max_sz = 0;

    // Populate per-grid RHS/solution pointers and descriptors.
    for (int b = 0; b < nb; ++b) {
      grid *cur = active_grids[static_cast<std::size_t>(b)];
      const int sz = sizes[static_cast<std::size_t>(b)];
      if (sz > max_sz)
        max_sz = sz;
      Real *d_rhs = d_rhs_all + off;
      scale_slots[static_cast<std::size_t>(b)] = {cur->GetDeviceGravitatingMassField(), d_rhs,
                                                  constants[static_cast<std::size_t>(b)], sz};
      d_rhs_ptrs[static_cast<std::size_t>(b)] = d_rhs;
      d_sol_ptrs[static_cast<std::size_t>(b)] = cur->GetDevicePotentialField();
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        raw_dims[static_cast<std::size_t>(b) * MAX_DIMENSION + d] =
            dims_vec[static_cast<std::size_t>(b)][static_cast<std::size_t>(d)];
      }
      off += enzo::target::align_up_elements(static_cast<std::size_t>(sz), sizeof(Real));
    }

    // Step 3: Run persistent multigrid with fused scaling or non-persistent batch solve.
    int ret = SUCCESS;
    if (use_persistent) {
      ret = enzo::grav::MultigridSolverPersistentDevice(
          nb, d_rhs_ptrs.data(), d_sol_ptrs.data(),
          reinterpret_cast<const int (*)[MAX_DIMENSION]>(raw_dims.data()), tols.data(),
          MAX_ITERATION, NumIterations, scale_slots.data(),
          static_cast<const enzo::grav::PotDestDesc *>(pot_dests), num_pot_dests,
          static_cast<const enzo::grav::PotOverlapDesc *>(pot_overlaps), num_pot_overlaps,
          max_pot_shell, nullptr, nullptr, nullptr, nullptr, nullptr, skip_final_shell_copy,
          use_cached_rhs_slab ? level : -1);
    } else {
      if (max_sz > 0) {
        auto *d_slots = reinterpret_cast<enzo::grav::MGRhsScaleDesc *>(d_slab_raw + rhs_data_bytes);
        if (enzo::target::unified_memory_compiled()) {
          std::memcpy(d_slots, scale_slots.data(), slot_raw_bytes);
        } else {
          enzo::device_pool::memcpy_h2d(d_slots, scale_slots.data(), slot_raw_bytes, 0,
                                        enzo::target::FieldGroupIndex::kCount);
        }
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        const std::int64_t stride_sz = static_cast<std::int64_t>(max_sz);
        enzo::exec::parallel_for_1d(
            static_cast<std::int64_t>(nb) * stride_sz, pol, [=](std::int64_t idx) {
              const int s = static_cast<int>(idx / stride_sz);
              const int cell = static_cast<int>(idx - static_cast<std::int64_t>(s) * stride_sz);
              const enzo::grav::MGRhsScaleDesc sl = d_slots[s];
              if (cell < sl.sz) {
                sl.rhs[cell] = sl.gmf[cell] * sl.c;
              }
            });
      }
      ret = MultigridSolverBatchDevice(
          nb, d_rhs_ptrs.data(), d_sol_ptrs.data(),
          reinterpret_cast<const int (*)[MAX_DIMENSION]>(raw_dims.data()), tols.data(),
          MAX_ITERATION);
    }
    // Step 4: Free temporary device RHS slab (unless cached per level) and verify status.
    if (!use_cached_rhs_slab) {
      enzo::device_pool::free_device_slab(d_slab_raw, total_slab_bytes);
    }
    if (ret == FAIL) {
      ENZO_FAIL("Error in MultigridSolverBatchDevice.\n");
    }
    return SUCCESS;
  }
#endif
  return grid::SolveForPotentialBatch(Grids, NumberOfGrids, level, PotentialTime);
}

}  // namespace

int grid::SolveForPotentialIterativeBatch(grid *Grids[], int NumberOfGrids, int level,
                                          FLOAT PotentialTime, int NumIterations,
                                          const void *pot_dests, int num_pot_dests,
                                          const void *pot_overlaps, int num_pot_overlaps,
                                          int max_pot_shell) {
  return SolveForPotentialIterativeBatchImpl(Grids, NumberOfGrids, level, PotentialTime,
                                             NumIterations, pot_dests, num_pot_dests, pot_overlaps,
                                             num_pot_overlaps, max_pot_shell,
                                             /*skip_final_shell_copy=*/false);
}

namespace enzo::grav {

int SolveForPotentialIterativeBatchFusedFinal(grid *Grids[], int NumberOfGrids, int level,
                                              FLOAT PotentialTime, int NumIterations,
                                              const PotDestDesc *pot_dests, int num_pot_dests,
                                              const PotOverlapDesc *pot_overlaps,
                                              int num_pot_overlaps, int max_pot_shell) {
  return SolveForPotentialIterativeBatchImpl(Grids, NumberOfGrids, level, PotentialTime,
                                             NumIterations, pot_dests, num_pot_dests, pot_overlaps,
                                             num_pot_overlaps, max_pot_shell,
                                             /*skip_final_shell_copy=*/true);
}

void RecordPreSolvedLevelPotential(int level, FLOAT eval_time, grid *const *grids, int num_grids) {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || grids == nullptr || num_grids <= 0) {
    return;
  }
  PreSolvedLevelPotRecord &rec = g_presolved_pot[level];
  rec.cache_gen = enzo::device_pool::level_epoch_cache_generation(level);
  rec.eval_time = eval_time;
  rec.sorted_grids.resize(static_cast<std::size_t>(num_grids));
  for (int i = 0; i < num_grids; ++i) {
    rec.sorted_grids[static_cast<std::size_t>(i)] = {
        grids[i], (grids[i] != nullptr) ? grids[i]->GetGridInstanceID() : 0u};
  }
  std::sort(rec.sorted_grids.begin(), rec.sorted_grids.end());
  rec.valid = true;
}

void ClearPreSolvedLevelPotential(int level) noexcept {
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    g_presolved_pot[level].valid = false;
  }
}

bool ConsumePreSolvedLevelPotential(int level, grid *const *grids, int num_grids) {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return false;
  }
  PreSolvedLevelPotRecord &rec = g_presolved_pot[level];
  const bool was_valid = rec.valid;
  rec.valid = false;
  if (!was_valid || rec.cache_gen != enzo::device_pool::level_epoch_cache_generation(level) ||
      grids == nullptr || num_grids <= 0 ||
      rec.sorted_grids.size() != static_cast<std::size_t>(num_grids)) {
    return false;
  }
  for (int i = 0; i < num_grids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnTime() + FLOAT(0.5) * g->ReturnTimeStep() != rec.eval_time) {
      return false;
    }
    if (g->GetGravitatingMassFieldHost() != NULL &&
        !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kPotential)) {
      return false;
    }
  }
  thread_local std::vector<std::pair<grid *, std::uint64_t>> probe;
  probe.resize(static_cast<std::size_t>(num_grids));
  for (int i = 0; i < num_grids; ++i) {
    probe[static_cast<std::size_t>(i)] = {grids[i], grids[i]->GetGridInstanceID()};
  }
  std::sort(probe.begin(), probe.end());
  return (probe == rec.sorted_grids);
}

/*
 * Purpose:
 *   Runs all NumIterations Schwarz multigrid iterations on the GPU via
 *   MultigridSolverPersistentDevice, invoking between_iters_cb between iterations
 *   to perform cross-rank and local potential boundary shell exchanges.
 *
 * Physics & Discretization:
 *   Computes time-centered comoving expansion factor a(t), Poisson RHS scaling
 *   GravitationalConstant * InverseVolumeElement * dx^2 / a, and per-patch
 *   tolerance max(sqrt(sz)*1e-6, TOLERANCE) across local 3D grids.
 *
 * Algorithm Steps:
 *   Step 1: Collect local 3D grids, compute RHS scaling/tolerances, and record
 *           per-patch overlap flags (h_patch_has_overlap) to skip redundant solves.
 *   Step 2: If this rank owns zero local patches, still invoke between_iters_cb
 *           for all NumIterations to preserve MPI collective symmetry.
 *   Step 3: Allocate one aligned device RHS slab, ensure kGravMass/kPotential
 *           GPU residency, and execute MultigridSolverPersistentDevice.
 *
 * MPI / GPU Residency:
 *   Requires OpenMP GPU offload with persistent teams enabled and 3D grids;
 *   returns FAIL to trigger caller fallback when preconditions are not met.
 */
int SolveForPotentialIterativeBatchWithExchange(grid *Grids[], int NumberOfGrids, int level,
                                                FLOAT PotentialTime, int NumIterations,
                                                int (*between_iters_cb)(void *, int),
                                                void *between_iters_ctx,
                                                const std::uint8_t *h_patch_has_overlap) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  // Step 1: Collect local 3D grids and compute per-patch RHS scaling and overlap masks.
  if (enzo::target::gpu_active() && NumberOfGrids >= 0 && NumIterations >= 1 &&
      QueryPersistentMultigridTeams() > 0) {
    std::vector<grid *> active_grids;
    std::vector<int> sizes;
    std::vector<Real> constants;
    std::vector<Real> tols;
    std::vector<std::array<int, MAX_DIMENSION>> dims_vec;
    std::vector<std::uint8_t> active_ov;
    active_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
    sizes.reserve(static_cast<std::size_t>(NumberOfGrids));
    constants.reserve(static_cast<std::size_t>(NumberOfGrids));
    tols.reserve(static_cast<std::size_t>(NumberOfGrids));
    dims_vec.reserve(static_cast<std::size_t>(NumberOfGrids));
    active_ov.reserve(static_cast<std::size_t>(NumberOfGrids));

    // Compute time-centered a(t), aligned RHS sizes, and per-patch overlap indicators.
    std::size_t total_rhs_elems = 0;
    for (int g = 0; g < NumberOfGrids; ++g) {
      grid *cur = Grids[g];
      if (MyProcessorNumber != cur->ReturnProcessorNumber() ||
          cur->GetGravitatingMassFieldHost() == NULL) {
        continue;
      }
      if (cur->GetGridRank() != 3) {
        return FAIL;
      }
      FLOAT ptime =
          (PotentialTime < 0) ? (cur->ReturnTime() + 0.5 * cur->ReturnTimeStep()) : PotentialTime;
      FLOAT a = 1, dadt;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(ptime, &a, &dadt) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
        }
      }
      int sz = 1;
      Real inv_vol = 1;
      std::array<int, MAX_DIMENSION> gd{};
      for (int d = 0; d < 3; ++d) {
        gd[static_cast<std::size_t>(d)] = cur->ReturnGravitatingMassFieldDimension(d);
        sz *= gd[static_cast<std::size_t>(d)];
        inv_vol *= (gd[static_cast<std::size_t>(d)] - 1);
      }
      Real tol_dim = enzo::max(sqrt(Real(sz)) * Real(1e-6), Real(TOLERANCE));
      active_grids.push_back(cur);
      sizes.push_back(sz);
      constants.push_back(GravitationalConstant * inv_vol *
                          enzo::pow(cur->ReturnGravitatingMassFieldCellSize(), 2) / a);
      tols.push_back(tol_dim);
      dims_vec.push_back(gd);
      active_ov.push_back((h_patch_has_overlap != nullptr) ? h_patch_has_overlap[g] : 1U);
      total_rhs_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(sz), sizeof(Real));
    }

    // Step 2: Preserve collective exchange symmetry even when this rank has zero local patches.
    const int nb = static_cast<int>(active_grids.size());
    // Collect locally owned 3D grids up to kMaxBatch and delegate to MultigridSolverBatch.
    if (nb == 0) {
      if (between_iters_cb != nullptr) {
        for (int it = 0; it < NumIterations; ++it) {
          if (between_iters_cb(between_iters_ctx, it) == FAIL) {
            return FAIL;
          }
        }
      }
      return SUCCESS;
    }

    // Step 3: Reuse per-level cached device RHS slab, ensure residency, and run persistent MG.
    const std::size_t rhs_data_bytes = enzo::target::align_up_bytes(total_rhs_elems * sizeof(Real));
    const std::size_t rhs_cache_budget =
        enzo::device_pool::vram_cache_budget_bytes(0.04, std::size_t(1024) * 1024u * 1024u);
    const bool use_cached_rhs_slab = (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY &&
                                      rhs_cache_budget > 0u && rhs_data_bytes <= rhs_cache_budget);
    std::uint8_t *d_slab_raw = nullptr;
    if (use_cached_rhs_slab) {
      ensure_level_rhs_evictor_registered();
      const int dev = enzo::target::target_device();
      LevelRhsSlabCache &rc = g_level_rhs_cache[level];
      if (rc.d_slab != nullptr && (rc.bytes != rhs_data_bytes || rc.dev != dev)) {
        enzo::device_pool::free_device_slab(rc.d_slab, rc.bytes);
        rc.d_slab = nullptr;
        rc.bytes = 0;
        rc.dev = -1;
      }
      if (rc.d_slab == nullptr) {
        rc.d_slab = enzo::device_pool::alloc_device_slab(rhs_data_bytes);
        rc.bytes = rhs_data_bytes;
        rc.dev = dev;
      }
      d_slab_raw = static_cast<std::uint8_t *>(rc.d_slab);
    } else {
      d_slab_raw =
          static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(rhs_data_bytes));
    }
    Real *d_rhs_all = reinterpret_cast<Real *>(d_slab_raw);

    std::vector<MGRhsScaleDesc> scale_slots(static_cast<std::size_t>(nb));
    std::vector<Real *> d_rhs_ptrs(static_cast<std::size_t>(nb));
    std::vector<Real *> d_sol_ptrs(static_cast<std::size_t>(nb));
    std::vector<int> raw_dims(static_cast<std::size_t>(nb) * MAX_DIMENSION);
    std::size_t off = 0;

    for (int b = 0; b < nb; ++b) {
      grid *cur = active_grids[static_cast<std::size_t>(b)];
      const int sz = sizes[static_cast<std::size_t>(b)];
      cur->EnsurePotentialSlab(sz, false);
      cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      cur->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
      Real *d_rhs = d_rhs_all + off;
      scale_slots[static_cast<std::size_t>(b)] = {cur->GetDeviceGravitatingMassField(), d_rhs,
                                                  constants[static_cast<std::size_t>(b)], sz};
      d_rhs_ptrs[static_cast<std::size_t>(b)] = d_rhs;
      d_sol_ptrs[static_cast<std::size_t>(b)] = cur->GetDevicePotentialField();
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        raw_dims[static_cast<std::size_t>(b) * MAX_DIMENSION + d] =
            dims_vec[static_cast<std::size_t>(b)][static_cast<std::size_t>(d)];
      }
      off += enzo::target::align_up_elements(static_cast<std::size_t>(sz), sizeof(Real));
    }

    int ret = SUCCESS;
#if defined(ENZO_GPU_GRAPHS)
    // When GPU graphs are active on small/medium levels (nb <= 512, e.g. L6+), drive each
    // outer Schwarz iteration through the cached single-iter SharedMgSingleGraph instead of
    // the uncached OpenMP offload callback path; larger levels (L1-L5) retain their single-launch
    // active_ov-pruned persistent multi-iter path.
    if (between_iters_cb != nullptr && enzo::graph::graphs_enabled() && nb <= 512) {
      for (int it = 0; it < NumIterations; ++it) {
        ret = MultigridSolverPersistentDevice(
            nb, d_rhs_ptrs.data(), d_sol_ptrs.data(),
            reinterpret_cast<const int (*)[MAX_DIMENSION]>(raw_dims.data()), tols.data(),
            MAX_ITERATION, /*num_pot_iters=*/1, scale_slots.data(), nullptr, 0, nullptr, 0, 0,
            nullptr, nullptr, nullptr, nullptr, nullptr, /*skip_final_shell_copy=*/true,
            use_cached_rhs_slab ? level : -1);
        if (ret == FAIL) {
          break;
        }
        enzo::graph::sync_active_backend_if_dirty();
        if (between_iters_cb(between_iters_ctx, it) == FAIL) {
          ret = FAIL;
          break;
        }
      }
    } else
#endif
    {
      ret = MultigridSolverPersistentDevice(
          nb, d_rhs_ptrs.data(), d_sol_ptrs.data(),
          reinterpret_cast<const int (*)[MAX_DIMENSION]>(raw_dims.data()), tols.data(),
          MAX_ITERATION, NumIterations, scale_slots.data(), nullptr, 0, nullptr, 0, 0, nullptr,
          nullptr, between_iters_cb, between_iters_ctx, active_ov.data());
    }
    if (!use_cached_rhs_slab) {
      enzo::device_pool::free_device_slab(d_slab_raw, rhs_data_bytes);
    }
    return ret;
  }
#endif
  return FAIL;
}

}  // namespace enzo::grav

/*
 * Purpose:
 *   Solves Poisson's equation for a batch of up to kMaxBatch (32) grids using
 *   MultigridSolverBatch on the host, or delegates to SolveForPotentialIterativeBatch on GPU.
 *
 * Physics & Discretization:
 *   Applies the same time-centered comoving factor a(t), Poisson RHS scaling, and
 *   max(sqrt(size)*1e-6, TOLERANCE) convergence tolerance per grid as SolveForPotential.
 *
 * Algorithm Steps:
 *   Step 1: Delegate to GPU iterative batch when active; otherwise fall back to per-grid
 *           SolveForPotential when NumberOfGrids is outside [2, kMaxBatch].
 *   Step 2: Filter local 3D grids, compute RHS constants/tolerances, and stage contiguous
 *           slices in static host buffer batch_rhs_buf.
 *   Step 3: Scale GravitatingMassField into rhs_ptrs in parallel across patches via OpenMP.
 *   Step 4: Solve all patches together with MultigridSolverBatch.
 *
 * Residency & Invariants:
 *   Syncs GravitatingMassField and PotentialField back to host via RequireOnHost when GPU
 *   target is compiled/active but bypassed (e.g., non-3D or unsupported stencil).
 */
int grid::SolveForPotentialBatch(grid *Grids[], int NumberOfGrids, int level, FLOAT PotentialTime) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::target::gpu_active() && NumberOfGrids >= 1) {
    return grid::SolveForPotentialIterativeBatch(Grids, NumberOfGrids, level, PotentialTime, 1,
                                                 nullptr, 0, nullptr, 0, 0);
  }
#endif

  // Step 1: Fall back to per-grid solve when batch size is outside [2, kMaxBatch].
  static constexpr int kMaxBatch = 32;
  if (NumberOfGrids < 2 || NumberOfGrids > kMaxBatch) {
    for (int g = 0; g < NumberOfGrids; g++) {
      if (Grids[g]->SolveForPotential(level, PotentialTime) == FAIL)
        return FAIL;
    }
    return SUCCESS;
  }

  int nb = 0;
  grid *active_grids[kMaxBatch];
  int sizes[kMaxBatch];
  Real constants[kMaxBatch];
  Real tols[kMaxBatch];
  int dims[kMaxBatch][MAX_DIMENSION];
  std::size_t total_rhs = 0;

  // Step 2: Gather local 3D grids and compute per-grid RHS constants and tolerances.
  for (int g = 0; g < NumberOfGrids; g++) {
    grid *cur = Grids[g];
    if (MyProcessorNumber != cur->ProcessorNumber || cur->GravitatingMassField == NULL)
      continue;
    if (cur->GridRank != 3) {
      for (int gg = 0; gg < NumberOfGrids; gg++)
        if (Grids[gg]->SolveForPotential(level, PotentialTime) == FAIL)
          return FAIL;
      return SUCCESS;
    }
    FLOAT ptime = (PotentialTime < 0) ? (cur->Time + 0.5 * cur->dtFixed) : PotentialTime;
    FLOAT a = 1, dadt;
    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionFactor(ptime, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
      }
    }
    int sz = 1;
    Real inv_vol = 1;
    for (int d = 0; d < 3; d++) {
      dims[nb][d] = cur->GravitatingMassFieldDimension[d];
      sz *= dims[nb][d];
      inv_vol *= (dims[nb][d] - 1);
    }
    Real tol_dim = enzo::max(sqrt(Real(sz)) * Real(1e-6), Real(TOLERANCE));
    active_grids[nb] = cur;
    sizes[nb] = sz;
    constants[nb] =
        GravitationalConstant * inv_vol * enzo::pow(cur->GravitatingMassFieldCellSize, 2) / a;
    tols[nb] = tol_dim;
    total_rhs += static_cast<std::size_t>(sz);
    nb++;
  }

  if (nb == 0)
    return SUCCESS;
  if (nb == 1)
    return active_grids[0]->SolveForPotential(level, PotentialTime);

  // Stage contiguous RHS buffer and ensure host residency for each active patch.
  static std::vector<Real> batch_rhs_buf;
  if (batch_rhs_buf.size() < total_rhs)
    batch_rhs_buf.resize(total_rhs);

  Real *rhs_ptrs[kMaxBatch];
  Real *sol_ptrs[kMaxBatch];
  std::size_t off = 0;
  for (int b = 0; b < nb; b++) {
    // Step 3: Ensure host residency and compute scaled Poisson RHS in parallel.
    if (enzo::target::gpu_active()) {
      active_grids[b]->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      active_grids[b]->RequireOnHost(enzo::target::kPotential,
                                     enzo::target::AccessMode::kReadWrite);
    }
    rhs_ptrs[b] = batch_rhs_buf.data() + off;
    sol_ptrs[b] = active_grids[b]->PotentialField;
    off += static_cast<std::size_t>(sizes[b]);
  }

  // Step 3: Scale GravitatingMassField into batched RHS buffers using OpenMP nowait loops.
  [[maybe_unused]] const int max_t = enzo_omp::max_threads();
#ifdef _OPENMP
#pragma omp parallel if (max_t > 1 && total_rhs >= 4096)
#endif
  {
    for (int b = 0; b < nb; b++) {
      const Real *gmf = active_grids[b]->GravitatingMassField;
      Real *rhs = rhs_ptrs[b];
      const Real c = constants[b];
      const int sz = sizes[b];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (int ii = 0; ii < sz; ii++)
        rhs[ii] = gmf[ii] * c;
    }
  }

  // Step 4: Solve all active patches simultaneously via MultigridSolverBatch.
  if (MultigridSolverBatch(nb, rhs_ptrs, sol_ptrs, dims, tols, MAX_ITERATION) == FAIL) {
    ENZO_FAIL("Error in MultigridSolverBatch.\n");
  }
  return SUCCESS;
}
