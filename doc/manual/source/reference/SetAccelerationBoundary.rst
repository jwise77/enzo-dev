SetAccelerationBoundary
=======================

Why Subgrid Acceleration Ghost Zones Matter
-------------------------------------------

Enzo solves self-gravity in two stages: a Fast Fourier Transform (FFT) on the
root grid followed by multigrid relaxation on refined AMR subgrids. Because
each subgrid's Poisson problem is solved on its own patch with boundary values
prolongated from the parent potential, finite-differencing the potential on
each subgrid independently can leave small discrepancies between the
gravitational ``AccelerationField`` in a subgrid's ghost zones and the active
zones of adjacent sibling subgrids (or the time-interpolated parent grid).

In constrained-transport magnetohydrodynamics (``MHD_Li`` / MHD-CT), the
magnetic field lives on cell faces and is updated by edge-centered electric
fields. Whenever two sibling subgrids share a face, both patches must evaluate
every quantity entering the shared-face stencil identically; otherwise the two
grids compute slightly different electric fields on the shared face and inject
spurious :math:`\nabla \cdot \mathbf{B} \neq 0` errors. Synchronizing subgrid
``AccelerationField`` ghost zones also ensures consistent gravitational source
terms across hydro/MHD stencils and keeps ``AccelerationField`` resident for
the gravitational free-fall timestep limit ``dtAcceleration`` and optional
``WriteAcceleration`` outputs.

BoundaryFieldTarget::Acceleration Pipeline
------------------------------------------

Enzo synchronizes subgrid ``AccelerationField`` ghost zones unconditionally on
every refined level (``level > 0``) whenever gravity (``SelfGravity``,
``UniformGravity``, ``PointSourceGravity``, ``DiskGravity``, or
``ExternalGravity``) and baryon fields are active—no compile-time preprocessor
macro or CMake toggle is needed.

Immediately after ``ComputeLevelGravity`` computes ``AccelerationField`` on
``level > 0`` (including intermediate Runge-Kutta stages when self-gravity is
active), ``SetAccelerationBoundary`` invokes ``SetBoundaryConditions`` with
``enzo::amr::BoundaryFieldTarget::Acceleration``:

1. **Parent-to-child prolongation**: Linearly blends the parent grid's
   ``OldAccelerationField`` and ``AccelerationField`` to the subgrid's current
   subcycle time and prolongates onto the child's ghost shell without modifying
   ``BaryonField[]``, ``FieldType[]``, or ``ConservativeInterpolation`` (and
   without re-prolongating face-centered ``MagneticField`` in MHD-CT).
   ``OldAccelerationField`` is allocated and snapshotted only on parent levels
   (``level < MaximumRefinementLevel``), saving three full-grid fields across
   all finest-level leaf grids and unigrid runs.
2. **Sibling halo exchange**: Copies overlapping active ``AccelerationField``
   zones between abutting sibling subgrids (using coalesced MPI-3 / GPU
   ``SiblingHaloSession`` super-buffers on non-shearing levels, including
   MHD-CT runs, and direct linear interpolation across sheared seams).
3. **External reflecting boundaries**: Mirrors subgrid ``AccelerationField``
   ghost zones across reflecting domain boundaries on ``level > 0``, negating
   the normal acceleration component while preserving tangential components.
