.. _gpu_optimization_and_graphs:

GPU Offload, Direct Dispatch, & Command-Graph Developer's Guide
===============================================================

Enzo 4.0 accelerates hydrodynamic, gravity, radiative-transfer, cooling,
particle, and AMR hierarchy kernels across NVIDIA (CUDA Driver API), Intel
(oneAPI Level Zero), and AMD (ROCm/HIP) GPUs while preserving clean, readable
high-level simulation drivers.

This guide documents the **four-layer GPU abstraction architecture**, explains
its memory residency and asynchronous stream-epoch invariants, and provides
step-by-step recipes for adding new direct GPU kernels, cached command graphs,
host-free evolution stages, and portable device intrinsics.

.. contents:: Contents
   :local:
   :depth: 2

Layered Architecture & File Map
-------------------------------

Low-level GPU mechanics are strictly isolated from high-level physics drivers
(``EvolveLevel.C``, ``Grid_*.C``, ``MultigridSolver.C``, ``EnzoDevicePool.C``).
Dependencies flow strictly **downward** through four layers:

.. code-block:: text

   +-----------------------------------------------------------------------+
   | Layer 4: High-Level Enzo Drivers & Pool Facades                       |
   |   EvolveLevel.C, Grid_*.C, MultigridSolver.C, BrickBatch.C            |
   |   EnzoBatchExec.h (dispatch_with_staging)                             |
   |   EnzoDevicePool.{h,C} (DeviceStreamOps hook table; zero graph deps)  |
   +-----------------------------------+-----------------------------------+
                                       |
                                       v
   +-----------------------------------------------------------------------+
   | Layer 3: Host-Free Evolution Engine (src/enzo/graph/HostFree*.C)      |
   |   HostFreeController.C   (adaptive cutoff, blockers, telemetry)       |
   |   HostFreeEpochBuilder.C (modular per-stage binders & snapshots)      |
   |   HostFreeGraphBuilder.C (single-source step/tail + shared PPM sweep) |
   |   HostFreeExecutor.C     (unified single-level & W-cycle executor)    |
   |   HostFreePhysicsMath.h  (single-source 1.05x snap, Pade, KDK math)   |
   +-----------------------------------+-----------------------------------+
                                       |
                                       v
   +-----------------------------------------------------------------------+
   | Layer 1: Core GPU Graph & Direct-Launch Infrastructure                |
   |   GpuGraphBackend.{h,C} + {Cuda,Hip,LevelZero}GraphBackend.C          |
   |   GraphLaunchHelpers.h   (launch_typed, GraphRecorder,                |
   |                           BlobModuleLoader, DirectStageTransfer)      |
   |   GraphCacheUtils.h      (GraphTuningConfig, AsyncStagingRing,        |
   |                           GraphCacheLifecycle, LevelEpochSlotCache)   |
   |   DirectBlobRegistry.{h,C} + DirectDispatch_{SbcGrav,PdfUfg,          |
   |                                              ParticleStar,RhRebin}.C  |
   |   PpmLevelGraphCache / GravityLevelGraphCache / MorayWavefrontGraph   |
   |   LevelStepGraphBuilder / HostFreeSubtreeEngine                       |
   +-----------------------------------+-----------------------------------+
                                       |
                                       v
   +-----------------------------------------------------------------------+
   | Layer 2: Portable Intrinsics, Kernel Utilities, & Offline Device Blobs|
   |   EnzoDeviceIntrinsics.h (all PTX/SFU/NR/red.global.add/warp/bit ops) |
   |   EnzoGraphKernelCompat.h (ENZO_GRAPH_GLOBAL, LAUNCH_BOUNDS, SHARED)  |
   |   GraphKernelUtils.h     (warp_find_tile_segment, tiled dispatchers)  |
   |   *DeviceKernels.h       (single-source OpenMP + Graph cell functors) |
   |   kernels/DirectKernels_*.h -> 7 compiled blobs (NO_RDC + RDC sched)  |
   +-----------------------------------------------------------------------+

Key architectural rules:

* **Zero low-level plumbing in main drivers**: Never embed raw
  ``#pragma omp target``, inline PTX, ``KernelArg[]`` arrays, ``active_backend()``,
  or ``GraphExecHandle`` lifecycle calls inside ``EvolveLevel.C``,
  ``Grid_*.C``, or ``EnzoDevicePool.C``.
* **No upward dependencies from the memory pool**: ``EnzoDevicePool.C`` and
  ``EnzoBatchExec.h`` never include ``graph/GpuGraphBackend.h``. Instead,
  ``GpuGraphBackend.C`` registers a ``DeviceStreamOps`` callback table once at
  initialization so pool allocations, staging buffers, and OpenMP offload
  regions stay stream-coherent without coupling standalone tests to graph blobs.
* **Single-source physics functors**: Every cell-, face-, particle-, or ray-level
  computation lives once inside an ``ENZO_BEGIN_DECLARE_TARGET`` header
  (``*DeviceKernels.h``) and is invoked by both the OpenMP offload fallback and
  the offline graph kernel wrapper.

Residency, Memory Pools, & Async Stream-Epoch Safety
----------------------------------------------------

Enzo runs direct CUDA/HIP/Level-Zero driver launches and command graphs on a
dedicated FIFO driver stream alongside OpenMP ``libomptarget`` offload regions
and host CPU fallbacks. Keeping all three coherent relies on four mechanisms:

1. **Grid Slab Residency (``RequireOnHost`` / ``RequireOnDevice``)**:
   Always place ``RequireOnHost(mask, kReadOnly/kReadWrite)`` strictly *after*
   early GPU dispatch returns. ``Grid_SlabManagement.C`` automatically calls
   ``enzo::device_pool::sync_async_stream_if_dirty()`` before any host D2H sync.
2. **Stream-Epoch Hazard Tracking (``busy_epoch``)**:
   When ``ENZO_GPU_GRAPH_ASYNC=1`` (the default), fire-and-forget direct launches
   leave the driver stream dirty on a monotonic ``current_sync_epoch()``.
   ``EnzoDevicePool`` tags recycled host/device slabs and staging slots with
   ``busy_epoch`` so reuse skips in-flight buffers without stalling. Before
   mutating a persistent host staging buffer in place, call
   ``enzo::graph::wait_if_host_epoch_busy(entry.host_dma_epoch)``.
3. **Zero-Stall Async Staging Rings (``AsyncStagingRing<kSlots>``)**:
   For small per-step descriptor uploads that vary every step (such as
   ``Grid_AddToBoundaryFluxes.C`` or ``Grid_ComovingExpansionTerms.C``), use
   ``enzo::graph::AsyncStagingRing<4>`` in ``src/enzo/graph/GraphCacheUtils.h``.
   It cycles across four 128-byte-aligned pinned host/device slots, syncing only
   if all slots are still in flight on the current epoch.
4. **Per-Level Persistent VRAM Caches (``LevelEpochSlotCache``)**:
   Fixed-capacity per-level descriptor caches (such as ``StarFilterLevelCache``
   in ``src/enzo/Grid_StarParticleHandler.C``) scale their active slot limit
   with GPU VRAM via ``vram_cache_max_slots()``, validate hits in O(1) using
   ``level_epoch_cache_generation(level)``, protect active slots against
   re-entrant eviction via ``in_use`` / ``ScopedCacheSlotPin``, advance the
   monotonic ``enzo::device_pool::vram_eviction_generation()`` counter on every
   eviction (checked across host-free epoch/graph builds), and register full and
   per-level evictors via ``GraphCacheLifecycle`` or
   ``LevelEpochSlotCache::register_evictors_once``.

Recipe 1: Adding a New Direct GPU Kernel
----------------------------------------

Direct driver launches bypass OpenMP ``libomptarget`` launch overhead while
reusing the existing ``enzo_sbc_blob`` module (zero extra ``CUmodule`` loads).
Adding a new direct kernel takes five small, localized steps:

Step 1: Write a Single-Source Device Functor
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Add your POD descriptor struct and inline cell/item functor to an appropriate
``*DeviceKernels.h`` header inside ``ENZO_BEGIN_DECLARE_TARGET`` ...
``ENZO_END_DECLARE_TARGET`` (declare any referenced ``inline constexpr``
constants inside the same block to avoid Clang ``-Wopenmp-target`` warnings):

.. code-block:: cpp

   namespace enzo::my_mod {
   ENZO_BEGIN_DECLARE_TARGET

   struct MyItemDesc {
     Real *d_field;
     std::int32_t n_elems;
   };

   ENZO_HD inline void my_item_body(const MyItemDesc &d, std::int32_t elem,
                                    Real scale) noexcept {
     if (elem < d.n_elems) {
       d.d_field[elem] *= scale;
     }
   }

   ENZO_END_DECLARE_TARGET
   }  // namespace enzo::my_mod

Step 2: Expose the ``extern "C"`` Kernel Entry Point
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Add a 6-line wrapper to the matching domain header under
``src/enzo/graph/kernels/DirectKernels_*.h`` using ``ENZO_GRAPH_LAUNCH_BOUNDS``
and ``enzo::graph_kern::dispatch_single_tile<256>`` (no manual binary-search
preamble):

.. code-block:: cpp

   ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
   ENZO_GRAPH_GLOBAL void enzo_my_kernel(
       ENZO_GRAPH_CPTR(enzo::my_mod::MyItemDesc) d_descs,
       ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
       std::int32_t n_items, std::int32_t total_tiles, Real scale) {
     enzo::graph_kern::dispatch_single_tile<256>(
         d_toffs, n_items, total_tiles,
         [&](std::int32_t item, std::int32_t elem) noexcept {
           enzo::my_mod::my_item_body(d_descs[item], elem, scale);
         });
   }

If you introduced a new header, add it to ``enzo_sbc_blob``'s ``DEPENDS`` list
in ``src/enzo/CMakeLists.txt``.

Step 3: Register the Kernel Symbol & Stat Counter
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

1. Add an enum entry to ``DirectKernelId`` (and optionally ``DirectStatId``) in
   ``src/enzo/graph/DirectBlobRegistry.h``.
2. Add one ``KernelBinding{"enzo_my_kernel", ...}`` entry (and stat label if
   added) to the declarative tables in ``src/enzo/graph/DirectBlobRegistry.C``.

Step 4: Add a Concise Typed Dispatcher
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Declare ``try_launch_my_kernel_direct(...)`` in
``src/enzo/graph/SbcGraphRuntime.h`` and implement it in the matching
``src/enzo/graph/DirectDispatch_*.C`` file using ``launch_typed`` and
``[[maybe_unused]]`` (zero ``#else (void)arg;`` boilerplate):

.. code-block:: cpp

   bool try_launch_my_kernel_direct(
       [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
       [[maybe_unused]] std::size_t h2d_bytes,
       [[maybe_unused]] const enzo::my_mod::MyItemDesc *d_descs,
       [[maybe_unused]] const std::int32_t *d_toffs,
       [[maybe_unused]] std::int32_t n_items,
       [[maybe_unused]] std::int32_t total_tiles,
       [[maybe_unused]] Real scale, [[maybe_unused]] bool do_sync) {
   #if !defined(ENZO_GPU_GRAPHS)
     return false;
   #else
     GpuGraphBackend *be = nullptr;
     if (!detail::acquire_runtime(be) || total_tiles <= 0) {
       return false;
     }
     const KernelHandle kern = detail::kernel(DirectKernelId::kMyKernel);
     if (!detail::stage_h2d(be, d_stage, h_stage, h2d_bytes) ||
         !launch_typed(be, kern, Dim3{static_cast<std::uint32_t>(total_tiles), 1u, 1u},
                       Dim3{256u, 1u, 1u}, 0u, d_descs, d_toffs, n_items, total_tiles, scale) ||
         (do_sync && !finish_direct_launch(be, /*force_sync=*/false))) {
       (void)be->sync();
       return false;
     }
     detail::record_stat(DirectStatId::kMyKernel);
     return true;
   #endif
   }

Step 5: Call from the Driver with ``dispatch_with_staging``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In ``Grid_*.C`` or ``*Device.C``, pack descriptors into ``StagingPack`` and
dispatch with automatic OpenMP fallback:

.. code-block:: cpp

   enzo::batch::dispatch_with_staging(
       pack,
       [&](void *d_base, const void *h_base, std::size_t bytes) {
         return enzo::sbc::runtime::try_launch_my_kernel_direct(
             d_base, h_base, bytes, d_descs, d_toffs, n_items, total_tiles, scale,
             /*do_sync=*/true);
       },
       [&]() {
         enzo::batch::for_each_tile_offsets_batch<256>(
             d_toffs, n_items, total_tiles,
             [=](std::int32_t item, std::int32_t elem) noexcept {
               enzo::my_mod::my_item_body(d_descs[item], elem, scale);
             });
       });

Recipe 2: Adding or Extending a Cached GPU Command Graph
--------------------------------------------------------

Subsystems that execute multi-kernel chains repeatedly (such as PPM, Multigrid,
Moray RT, or Host-Free subcycling) follow one uniform pattern built on
``GraphLaunchHelpers.h`` and ``GraphCacheUtils.h``:

1. **Module Loading (``BlobModuleLoader``)**:
   Declare a ``std::array<KernelBinding, N>`` mapping every kernel symbol to a
   ``KernelHandle *`` member. Call ``loader.load(be, primary_blob, primary_size,
   bindings.data(), bindings.size(), cond_blob, cond_size)`` and release all
   handles in one call via ``loader.unload(...)``.
2. **Whole-Program ``NO_RDC`` Blobs vs. Conditional Nodes**:
   Physics blobs (``enzo_ppm_blob``, ``enzo_mg_blob``, ``enzo_moray_blob``,
   ``enzo_sbc_blob``, ``enzo_cool_blob``, ``enzo_clock_blob``) are compiled with
   ``NO_RDC`` for zero ABI call overhead and maximum register efficiency.
   Because CUDA ``cudaGraphSetConditional`` requires ``-fgpu-rdc`` and
   ``libcudadevrt``, all ``*_cond`` conditional controller kernels live in the
   single RDC-linked ``enzo_sched_blob``. Mark conditional bindings with
   ``fallback_to_cond = true`` in ``KernelBinding`` so ``BlobModuleLoader``
   resolves them automatically from ``enzo_sched_blob`` under ``NO_RDC``.
3. **Graph Recording (``GraphRecorder``)**:
   Record linear chains and Tier A ``WHILE`` / ``IF`` subgraphs without manual
   ``KernelArg[]`` or ``NodeHandle`` dependency arrays:

   .. code-block:: cpp

      GraphRecorder rec(be, graph);
      rec.add_kernel(kt.prep, kOne, kOne, 0u, d_bind);
      GraphRecorder body = rec.add_while_node(while_cond);
      body.add_kernel(kt.step, grid, block, 0u, d_bind, iter_arg);
      body.add_kernel(kt.gate_cond, kOne, kOne, 0u, d_bind, while_cond.value);
      if (!body.ok()) {
        rec.fail();
      }

4. **Lifecycle, Eviction, & Fast Live Updates**:

   * Use ``GraphCacheLifecycle::register_once(...)`` to wire global invalidation,
     per-level invalidation (``invalidate_entries_from_level``), VRAM-pressure
     eviction (``evict_lru_for_vram_budget``), and ``[OMP_GPU_GRAPH]`` profiling
     exactly once per process with static-teardown protection.
   * Upload live per-step pointer/scalar bindings via ``upload_slice_async_fast``
     (which prefers the 4-quarter circular pinned H2D ring for zero-sync host
     mutation) and guard host buffer reuse with ``wait_if_host_epoch_busy``.
   * Hash structural topology keys with ``fnv1a_bytes`` / ``fnv1a_pod`` and
     query tuning knobs through ``GraphTuningConfig``.

Recipe 3: Adding a New Stage to the Host-Free Evolution Engine
--------------------------------------------------------------

The host-free engine is decomposed into four focused translation units under
``src/enzo/graph/`` so each new physics stage requires localized edits in four
clear places:

1. **Snapshot & Device Bindings (``HfLevelCacheSnapshots.h`` & ``HostFreeInternal.h``)**:

   * Add a lightweight non-owning ``*CacheSnap`` struct and ``get_cached_*_level(...)``
     exporter (note: include ``graph/HfLevelCacheSnapshots.h`` unconditionally so
     CPU-only builds compile with zero errors).
   * Add the snapshot field to ``HfSnapshotBundle`` in ``HostFreeInternal.h`` and
     any device-visible pointers to ``HfStepBind`` (or ``HfLeafLiveState`` if
     mutated per subcycle on device).
   * Register the new ``*_hf`` kernel(s) in ``DirectKernels_HostFree.h`` and in
     ``HfLeafKernelTable``'s declarative ``KernelBinding`` array.

2. **Epoch Binding (``HostFreeEpochBuilder.C``)**:

   * Populate the snapshot in ``collect_hf_level_snapshots(...)`` and verify its
     pointer validity in ``leaf_epoch_pointers_match(...)``.
   * Add a focused ``bind_hf_<stage>(...)`` helper called by
     ``build_full_physics_leaf_epoch(...)`` (keep every binder under ~150 lines).

3. **Single-Source Graph Wiring (``HostFreeGraphBuilder.C``)**:

   * Wire the new kernel node(s) once inside ``record_hf_step_body(...)`` or
     ``record_hf_tail_body(...)`` using ``GraphRecorder``. Both single-level
     (``SharedHfGraph``) and multi-level W-cycle (``SharedHfWCycleGraph``) graphs
     inherit the stage automatically.
   * Reuse ``emit_ppm_shared_indirect_sweep(...)`` from ``PpmGraphRecorder.h``
     for PPM sweeps and ``HostFreePhysicsMath.h`` for any clock/cosmology math
     shared with ``EnzoGraphKernels_Scheduler_Impl.h``.

4. **Execution & Bailouts (``HostFreeExecutor.C`` / ``HostFreeController.C``)**:

   * Ensure any required baryon/particle slabs are added to
     ``ensure_level_slabs_on_device(...)`` and any unsupported physics modes are
     recorded in ``detect_global_physics_blockers(...)``.

Recipe 4: Writing Portable Device Intrinsics & Fast-Math Primitives
-------------------------------------------------------------------

All vendor-specific GPU hardware primitives live exclusively in
``src/enzo/EnzoDeviceIntrinsics.h`` (and macro shims in
``src/enzo/graph/EnzoGraphKernelCompat.h``). Never add inline PTX ``asm``,
``__nvvm_*``, ``__shfl*``, ``__match_any_sync``, ``__syncthreads``, or raw
``__launch_bounds__`` inside physics headers or ``Grid_*.C``.

Available reusable primitives in ``namespace enzo::device``:

* **Atomics**: ``atomic_add_real`` (SM >= 7.0 ``red.relaxed.gpu.global.add``,
  SM < 7.0 ``red.global.add``, OpenCL CAS, OpenMP fallback),
  ``atomic_min_positive_real``, ``atomic_max_nonneg_real``,
  ``atomic_fetch_add_i32``, ``atomic_fetch_add_i32_relaxed``,
  ``atomic_store_i32_relaxed``, ``atomic_cas_i32``, ``atomic_load_i32``,
  ``atomic_add_u32``, ``atomic_add_u64``.
* **Inline Fast Math & SFU (zero libdevice ABI stack frames)**:
  ``fast_rcp_f64``, ``fast_div_f64``, ``fast_sqrt_f64``, ``fast_lg2_f32``,
  ``fast_ex2_f32``, ``fast_ln_f32``, ``fast_exp_f32``, ``fast_log10_f32``,
  ``fast_pow10_f32``, ``fast_rcp_f32``, ``batch_rcp_pair_f32``,
  ``batch_rcp_quad_f32``.
* **Warp, Bit, & Team Reductions**: ``popcount_u32``, ``ctz_u32``, ``ctz_u64``,
  ``warp_active_mask``, ``warp_lane_id``, ``warp_broadcast_i32``,
  ``warp_ballot_nz``, ``warp_match_any_i32`` (with automatic pre-Volta SM < 7.0
  shuffle+ballot emulation), ``warp_increment_bucket_if`` (SM 6.x + SM 7.0+
  safe), ``warp_reduce_sum_f32_full``, ``warp_reduce_sum_f64_full``,
  ``team_reduce_pair_sum`` (supports both FP32 and FP64 with 64-element shared
  scratch), ``block_reduce_min<kThreads>``, ``team_barrier``, ``grid_barrier``.
* **Read-Only Loads & Warp Allocators**: ``load_readonly<T>`` (emitting
  read-only texture-cache loads on CUDA targets and plain loads elsewhere),
  ``warp_alloc_contiguous_if_i32`` (single coalesced warp atomic reservation),
  and ``warp_alloc_bucket_slot_if_i32`` (SM 6.1-safe warp-aggregated per-bucket
  slot allocator).
* **Concurrent Pair Launch & Stream-Interop Hooks**:
  ``GpuGraphBackend::launch_kernel_pair_concurrent`` (wrapped by
  ``launch_pair_concurrent_typed`` in ``GraphLaunchHelpers.h``) overlaps two
  independent kernels on primary and auxiliary streams (used by cooperative MG
  plus shell work). ``EnzoDevicePool::DeviceStreamOps`` exposes optional
  ``native_cuda_stream`` and ``mark_stream_dirty`` callbacks so
  ``src/enzo/mpi/`` IPC routines share the backend FIFO stream without ever
  including ``graph/GpuGraphBackend.h``.
* **Kernel Dispatch & Geometry Utilities**:
  ``enzo::graph_kern::warp_find_tile_segment``, ``decode_tiled_work``,
  ``dispatch_single_tile``, ``for_each_grid_stride_tile``
  (``src/enzo/graph/GraphKernelUtils.h``), and ``enzo::geo::signed_min_image`` /
  ``unflatten_3d_plane`` (``src/enzo/EnzoBoxGeometry.h``).

Portability checklists when adding a new intrinsic:

* Guard Volta+ (SM >= 7.0) PTX instructions (``match.any.sync``, ``.relaxed.gpu``)
  with ``#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)`` and provide a
  Pascal (SM 6.x) fallback.
* Ensure every lane in a warp participates uniformly in ``warp_match_any_i32``
  and ``warp_increment_bucket_if`` (avoid early-returning inactive lanes before
  the warp collective).
* Provide clean OpenCL C++ (``ENZO_GRAPH_OPENCL_CPP``), HIP (``__HIP__``), and
  CPU/OpenMP fallbacks so every backend compiles with zero warnings.

Runtime Environment Variables & Profiling
-----------------------------------------

All command-graph and host-free runtime knobs are documented and read via
``GraphTuningConfig`` (``src/enzo/graph/GraphCacheUtils.h``) and
``GpuGraphBackend.C``:

.. list-table:: GPU Graph & Host-Free Environment Variables
   :header-rows: 1
   :widths: 32 14 54

   * - Variable
     - Default
     - Purpose
   * - ``ENZO_USE_GPU_GRAPHS``
     - ``1`` (auto)
     - Master toggle for command graphs and direct driver dispatch (``0`` disables).
   * - ``ENZO_GPU_GRAPH_ASYNC``
     - ``1``
     - Deferred-sync async FIFO stream pipelining for direct launches and graphs.
   * - ``ENZO_GRAPH_CACHE_MAX_MB``
     - dynamic
     - Optional explicit MiB ceiling for PPM/MG graph cache VRAM (unset/``<0`` = VRAM-scaled,
       ``0`` = 0 MiB budget).
   * - ``ENZO_GRAPH_PPM_MIN_USES``
     - ``6``
     - Minimum topology hits before compiling a per-topology PPM graph.
   * - ``ENZO_GRAPH_PPM_MAX_CELLS_PER_SM``
     - ``65536``
     - Active-cell-per-SM threshold separating persistent vs. transient PPM workspaces.
   * - ``ENZO_GRAPH_MG_MIN_USES``
     - ``1``
     - Minimum topology hits before building a cached MG Schwarz graph.
   * - ``ENZO_GRAPH_MG_MAX_PATCHES_PER_SM``
     - ``6`` (CUDA)
     - Patch-per-SM ceiling for standalone MG graphs before cooperative persistent Schwarz.
   * - ``ENZO_MG_COOP_K``
     - auto (``-1``)
     - Cooperative multi-SM block count per large straggler MG patch in single-rank graphs
       (``0``/``1`` = off, ``2``/``4``/``8``/``16``, auto = ``16`` for >=64 SMs else ``8``;
       disabled automatically when multiple MPI ranks share a GPU or occupancy < 1 block/SM).
   * - ``ENZO_MG_COOP_MIN_CELLS``
     - ``24576``
     - Minimum active cells in a light MG patch to qualify for single-rank cooperative multi-SM
       acceleration (``0`` disables).
   * - ``ENZO_MG_L15_COOP_K``
     - auto (``-1``)
     - Cooperative multi-SM block count per large straggler MG patch on L1-L5 hybrid/multi-rank
       solves (``0``/``1`` = off, ``2``/``4``/``8``/``16``, auto steps down from ``16`` to ``8``
       when giant patches span multiple waves).
   * - ``ENZO_MG_L15_COOP_MIN_CELLS``
     - ``49152``
     - Minimum patch cells to qualify for the first L1-L5 cooperative multi-SM wave.
   * - ``ENZO_MG_L15_COOP_MAX_WAVES``
     - ``16``
     - Maximum sequential cooperative waves (clamped to ``1..64``) per L1-L5 MG Schwarz iteration.
   * - ``ENZO_MG_L15_COOP_EXTRA_MIN_CELLS``
     - ``262144``
     - Minimum patch cells required for additional cooperative waves beyond the first wave.
   * - ``ENZO_GPU_COMM_MODE``
     - ``auto``
     - Multi-rank GPU exchange mode: ``auto``, ``ipc``, ``hybrid``, ``mpi_cuda`` (alias
       ``cuda_mpi``), or ``host`` (alias ``staged``). In ``auto`` mode, Enzo queries
       ``MPIX_Query_cuda_support()`` and selects ``hybrid`` (single-shot NVLink IPC for small
       peer spans, CUDA-aware MPI for bulk spans and opt-in potential exchange) when the MPI
       runtime reports CUDA support, or ``ipc`` otherwise. Legacy ``ENZO_GPU_IPC_P2P=0`` forces
       ``host`` when ``ENZO_GPU_COMM_MODE`` is unset.
   * - ``ENZO_GPU_IPC_P2P``
     - ``1``
     - Legacy boolean toggle for intra-node GPU IPC P2P when ``ENZO_GPU_COMM_MODE`` is unset
       (``0`` forces ``host`` staging).
   * - ``ENZO_POT_HYBRID_MPI_CUDA``
     - ``0``
     - Set to ``1`` in ``hybrid`` comm mode to route multi-rank potential boundary exchanges
       through CUDA-aware MPI instead of NVLink IPC slots.
   * - ``ENZO_RT_GPU_IPC``
     - ``1``
     - Enables direct intra-node GPU-to-GPU NVLink/NVSwitch IPC ray exchange in Moray RT.
   * - ``ENZO_RT_IPC_DIRECT_SLOT``
     - ``1``
     - Enables direct zero-copy GPU IPC slot unpack and pre-meta single-shot ray push in Moray.
   * - ``ENZO_RT_IPC_EARLY_FLUSH_RAYS``
     - ``256``
     - Outgoing remote-ray threshold triggering early idle-peer NVLink ray feed on ``P == 2``
       Moray wavefront loops (range ``0..10000000``).
   * - ``ENZO_RT_IPC_BACKOFF_CAP``
     - ``4096``
     - Maximum adaptive backoff increment (rays) for ``P == 2`` Moray IPC early-flush probing
       when the peer is still busy (range ``256..10000000``).
   * - ``ENZO_RT_MULTI_WAVE_HOPS``
     - ``1``
     - Maximum local Moray wavefront hops per bounded wave when peers were active on ``P > 2``
       NVSwitch IPC runs (``0`` disables hop cap; range ``0..256``).
   * - ``ENZO_RT_MULTI_FLUSH_RAYS``
     - ``128``
     - Remote-ray flush threshold per bounded wave on ``P > 2`` Moray NVSwitch IPC runs
       (range ``0..10000000``).
   * - ``ENZO_RT_OV_DIAG``
     - ``0``
     - Set to ``1`` to print diagnostic timing and replica statistics for the RT load-balance
       overlay.
   * - ``ENZO_LB5_GPU_CONSOLIDATE_CELLS``
     - ``65536``
     - Active-cell ceiling below which small deep AMR levels consolidate onto one GPU rank in
       ``LoadBalancing = 5`` (falls back to ``ENZO_LB_GPU_CONSOLIDATE_CELLS`` if unset; broadcast
       from rank 0).
   * - ``ENZO_LB_GPU_CONSOLIDATE_CELLS``
     - ``262144`` / ``65536``
     - Active-cell ceiling for single-GPU small-level consolidation in Hilbert-curve LB
       (``262144``) and fallback ceiling for ``LoadBalancing = 5`` (``65536``).
   * - ``ENZO_LB5_GPU_SINGLE_OWNER_DEEP``
     - ``1``
     - Forces small GPU-consolidated deep levels in ``LoadBalancing = 5`` onto a single owner
       rank (broadcast from rank 0).
   * - ``ENZO_LB5_GPU_PULL_DEEP_PARENTS``
     - ``1``
     - Pulls parent-level sibling islands of a GPU-consolidated deep level onto the same owner
       rank to enable host-free W-cycles (broadcast from rank 0).
   * - ``ENZO_LB5_GPU_PULL_MAX_FRAC``
     - auto
     - Optional override (``0 < f <= 1``) for the maximum fraction of parent-level active cells
       that ``ENZO_LB5_GPU_PULL_DEEP_PARENTS`` may pull (auto = ``0.70`` for small levels else
       ``0.35``; broadcast from rank 0).
   * - ``ENZO_LB5_GPU_SIB_ISLAND_SNAP``
     - ``1``
     - Enables snapping small rank-straddling periodic sibling-overlap islands onto a single rank
       on fine GPU levels (broadcast from rank 0).
   * - ``ENZO_LB5_GPU_SIB_ISLAND_MIN_LVL``
     - ``6``
     - Minimum fine AMR level eligible for ``ENZO_LB5_GPU_SIB_ISLAND_SNAP`` (broadcast from
       rank 0).
   * - ``ENZO_LB5_GPU_TRANSIT_HOLD``
     - ``0``
     - Set to ``1`` to keep LB=5 particle transit-hold active on discrete GPUs during rebuilds
       (default ``0`` keeps the pure-GPU rebin pipeline active; broadcast from rank 0).
   * - ``ENZO_LB5_RT_PARENT_CUT_BYTES``
     - ``4096.0``
     - Communication penalty weight (bytes per parent face cell) for cross-rank RT parent cuts in
       ``LoadBalancing = 5`` (broadcast from rank 0).
   * - ``ENZO_LB5_COOL_WARP_STATS``
     - ``0``
     - Set to ``1`` to force per-grid cooling warp-stiffness telemetry readback even when async
       GPU stream pipelining is enabled.
   * - ``ENZO_LB_DEEP_COARSE_SHARE``
     - auto
     - Optional override (``0.10..1.0``) for the coarse-grid work share reserved for the
       deep-core brick in ``InitialLoadBalanceHierarchy`` (broadcast from rank 0).
   * - ``ENZO_REBIN_GPU_DIRECT_WIRE``
     - ``1``
     - Enables direct GPU-to-GPU ``ParticleWirePOD`` exchange during multi-rank rebinning.
   * - ``ENZO_HOST_FREE_SUBTREE_MODE``
     - ``1``
     - Host-free AMR subtree controller mode (``0`` = off, ``1`` = adaptive).
   * - ``ENZO_HOST_FREE_FULL_PHYSICS``
     - ``1``
     - Enables full-physics Tier A host-free burst graphs (``SharedHfGraph``).
   * - ``ENZO_HOST_FREE_WCYCLE``
     - ``1``
     - Enables multi-level host-free W-cycle graphs (``SharedHfWCycleGraph``).
   * - ``ENZO_HOST_FREE_BURST_TICKS``
     - ``16`` / ``64``
     - Max GPU subcycles per burst launch (``16`` pure-PPM, ``64`` full-physics).
   * - ``ENZO_HOST_FREE_WCYCLE_TOP_STEPS``
     - ``4``
     - Max top-level W-cycle steps per multi-level host-free burst.
   * - ``ENZO_HOST_FREE_WCYCLE_MAX_TICKS``
     - ``256``
     - Max total GPU subcycles across all levels in one W-cycle burst.
   * - ``ENZO_OMP_PROFILE``
     - ``0``
     - Set to ``1`` to emit ``[OMP_GPU_GRAPH*]`` hit/miss/launch/eviction summaries.

Verification Checklist
----------------------

Before committing any GPU optimization or graph addition, verify all four gates
inside an isolated git worktree (``.worktrees/<slug>``):

1. **Zero-Warning Host CPU Builds** (default ``Release`` plus
   ``-DENZO_ENABLE_PCH=OFF -DENZO_USE_OPENMP=ON``):

   .. code-block:: bash

      cmake -S . -B build_cpu -G Ninja -DCMAKE_BUILD_TYPE=Release
      cmake --build build_cpu --parallel 12 > /tmp/cpu_build.log 2>&1
      grep -iE "warning:" /tmp/cpu_build.log   # Must be 0 matches
      ctest --test-dir build_cpu --output-on-failure -j 4

2. **Zero-Warning GPU Offload + GPU Graphs Build & Hardware Tests** (matching
   the host GPU architecture, e.g. ``sm_61`` in ``enzo-llvm23-cuda12:latest``):

   .. code-block:: bash

      cmake -S . -B build_gpu -G Ninja -DCMAKE_BUILD_TYPE=Release \
            -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=sm_61 -DENZO_GPU_GRAPHS=ON
      cmake --build build_gpu --parallel 12 > /tmp/gpu_build.log 2>&1
      grep -iE "warning:" /tmp/gpu_build.log   # Must be 0 matches
      OMP_TARGET_OFFLOAD=MANDATORY OMP_PROC_BIND=false OMP_NUM_THREADS=2 \
        ENZO_USE_GPU_GRAPHS=1 ctest --test-dir build_gpu --output-on-failure -j 1

3. **Formatting & Routine-Length Hygiene** (zero routines > 1,000 non-comment
   lines, 100-column Google C++ formatting):

   .. code-block:: bash

      ./scripts/enzo-lint.sh format-check --base origin/enzo4
      python3 scripts/audit_comments_and_lengths.py --base origin/enzo4

4. **Sphinx Documentation Warnings-as-Errors**:

   .. code-block:: bash

      python3 -m sphinx -M html doc/manual/source /tmp/enzo_doc_build -W
