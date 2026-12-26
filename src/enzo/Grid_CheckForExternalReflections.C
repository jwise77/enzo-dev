/***********************************************************************
/
/  GRID CLASS (COPY ZONES ALONG EXTERNAL BOUNDARY, IF REFLECTING BCs)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  Alexei Kritsuk, September 2005
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

// This routine checks whether this grid touches external boundary(ies)
// and copies zones (if boundary conditions are reflecting).

#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Purpose: Enforce reflecting external boundary conditions on a single grid for either baryon
// or gravitational acceleration fields (selected by target) during SetBoundaryConditions.
//
// Discretization: For each active axis dim < GridRank whose domain edge lies within
// NumberOfGhostZones cells of the grid face, mirrors interior zones across the active face
// (GridStartIndex[dim] on the left, GridEndIndex[dim] on the right) while negating the
// normal vector component (Velocity1+dim for baryons, Acceleration0+dim for acceleration)
// and leaving RaySegments fields unmodified.
//
// Algorithm steps:
//   Step 1: Verify grid ownership, target field count, and per-axis domain-face offsets.
//   Step 2: Select contiguous device/host boundary slab (nbf <= 128) or legacy host fallback.
//   Step 3: Launch parallel_for_1d reflection kernels on left and right boundary slabs.
//   Step 4: Fall back to per-field host loops when no contiguous target slab is used.
//
// Residency & invariants: Executes locally on MyProcessorNumber == ProcessorNumber with no
// MPI communication; ensures kBaryons or kAccel residency on device or host as needed.
int grid::CheckForExternalReflections(boundary_type LeftFaceBoundaryCondition[],
                                      boundary_type RightFaceBoundaryCondition[],
                                      enzo::amr::BoundaryFieldTarget target) {
  // Step 1: Exit early if not owned locally, target has no fields, or no reflecting edge.

  const bool accel_mode = enzo::amr::is_accel_target(target);
  const int nbf = this->GetBoundaryTargetNumFields(target);
  if (MyProcessorNumber != ProcessorNumber || nbf <= 0)
    return SUCCESS;

  const int GhostZones = NumberOfGhostZones;
  int GridLeftOffset[MAX_DIMENSION] = {0, 0, 0};
  int GridRightOffset[MAX_DIMENSION] = {0, 0, 0};
  bool any_reflect = false;
  for (int dim = 0; dim < GridRank; dim++) {
    GridLeftOffset[dim] = enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
    GridRightOffset[dim] =
        enzo::nint((DomainRightEdge[dim] - GridRightEdge[dim]) / CellWidth[dim][0]);
    if ((LeftFaceBoundaryCondition[dim] == reflecting && GridLeftOffset[dim] < GhostZones) ||
        (RightFaceBoundaryCondition[dim] == reflecting && GridRightOffset[dim] < GhostZones)) {
      any_reflect = true;
    }
  }
  if (!any_reflect)
    return SUCCESS;

  // Step 2: Acquire contiguous device/host slab for nbf <= 128, or ensure host residency.
  const bool use_gpu = enzo::target::gpu_active() && (nbf <= 128);
  const std::uint32_t fg_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;
  Real *slab = nullptr;
  int field_stride = 0;
  if (nbf <= 128) {
    if (use_gpu) {
      this->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadWrite);
      slab = this->GetDeviceBoundaryTargetSlab(target);
      field_stride = this->GetBoundaryTargetStride(target);
    } else {
      slab = this->GetBoundaryTargetSlabHost(target);
      field_stride = this->GetBoundaryTargetStride(target);
    }
  } else if (enzo::target::gpu_active()) {
    this->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadWrite);
  }

  const int d0 = GridDimension[0];
  const int d1 = GridDimension[1];
  const int d2 = GridDimension[2];
  const int s0 = GridStartIndex[0];
  const int s1 = GridStartIndex[1];
  const int s2 = GridStartIndex[2];
  const int e0 = GridEndIndex[0];
  const int e1 = GridEndIndex[1];
  const int e2 = GridEndIndex[2];

  // Step 3: Execute parallel_for_1d reflection sweeps over contiguous target slabs.
  if (slab != nullptr && field_stride > 0) {
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = use_gpu;

    for (int dim = 0; dim < GridRank; dim++) {
      // Encode RaySegments fields in a 128-bit mask and identify the normal-component index.
      int vel_idx = -1;
      std::uint64_t ray_mask0 = 0;
      std::uint64_t ray_mask1 = 0;
      const field_type normal_ft = enzo::amr::reflecting_normal_field_type(target, dim);
      for (int f = 0; f < nbf; f++) {
        const field_type ft = this->GetBoundaryTargetFieldType(target, f);
        if (!accel_mode && ft == RaySegments) {
          if (f < 64) {
            ray_mask0 |= (std::uint64_t(1) << f);
          } else {
            ray_mask1 |= (std::uint64_t(1) << (f - 64));
          }
        } else if (ft == normal_ft) {
          vel_idx = f;
        }
      }

      // Left face: mirror interior cells outward across s0/s1/s2 (ng ghost layers).
      if (LeftFaceBoundaryCondition[dim] == reflecting && GridLeftOffset[dim] < GhostZones) {
        const int ng = GridStartIndex[dim] - GridLeftOffset[dim];
        if (ng > 0) {
          const int nface =
              (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
          const int total = nface * nbf;
          enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
            const int f = idx / nface;
            const bool is_ray = (f < 64) ? (((ray_mask0 >> f) & std::uint64_t(1)) != 0)
                                         : (((ray_mask1 >> (f - 64)) & std::uint64_t(1)) != 0);
            if (is_ray)
              return;
            const Real sgn = (f == vel_idx) ? Real(-1.0) : Real(1.0);
            const int rem = idx - f * nface;
            const std::size_t fbase =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(field_stride);
            // Reflect across axis start index: src_idx = 2*s_dim - 1 - dst_idx.
            if (dim == 0) {
              const int k = rem / (ng * d1);
              const int rem2 = rem - k * ng * d1;
              const int j = rem2 / ng;
              const int i = rem2 - j * ng;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst + static_cast<std::size_t>(2 * s0 - 1 - 2 * i);
              slab[dst] = sgn * slab[src];
            } else if (dim == 1) {
              const int k = rem / (d0 * ng);
              const int rem2 = rem - k * d0 * ng;
              const int j = rem2 / d0;
              const int i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst + static_cast<std::size_t>(2 * s1 - 1 - 2 * j) * d0;
              slab[dst] = sgn * slab[src];
            } else {
              // Apply plane stride d0*d1 along the z-axis for left-face mirror indexing.
              const int k = rem / (d0 * d1);
              const int rem2 = rem - k * d0 * d1;
              const int j = rem2 / d0;
              const int i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst + static_cast<std::size_t>(2 * s2 - 1 - 2 * k) * d0 * d1;
              slab[dst] = sgn * slab[src];
            }
          });
        }
      }

      // Right face: mirror interior cells outward across e0/e1/e2 (ng ghost layers).
      if (RightFaceBoundaryCondition[dim] == reflecting && GridRightOffset[dim] < GhostZones) {
        const int ng = GridDimension[dim] - GridEndIndex[dim] - 1 - GridRightOffset[dim];
        if (ng > 0) {
          const int nface =
              (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
          const int total = nface * nbf;
          enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
            const int f = idx / nface;
            const bool is_ray = (f < 64) ? (((ray_mask0 >> f) & std::uint64_t(1)) != 0)
                                         : (((ray_mask1 >> (f - 64)) & std::uint64_t(1)) != 0);
            if (is_ray)
              return;
            const Real sgn = (f == vel_idx) ? Real(-1.0) : Real(1.0);
            const int rem = idx - f * nface;
            const std::size_t fbase =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(field_stride);
            // Reflect across axis end index using mirrored distance from GridDimension[dim] - 1.
            if (dim == 0) {
              const int k = rem / (ng * d1);
              const int rem2 = rem - k * ng * d1;
              const int j = rem2 / ng;
              const int i = rem2 - j * ng;
              const std::size_t dst = fbase + static_cast<std::size_t>(d0 - 1 - i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src = dst - static_cast<std::size_t>(2 * (d0 - 1 - e0 - i) - 1);
              slab[dst] = sgn * slab[src];
            } else if (dim == 1) {
              const int k = rem / (d0 * ng);
              const int rem2 = rem - k * d0 * ng;
              const int j = rem2 / d0;
              const int i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(d1 - 1 - j) * d0 +
                                      static_cast<std::size_t>(k) * d0 * d1;
              const std::size_t src =
                  dst - static_cast<std::size_t>(2 * (d1 - 1 - e1 - j) - 1) * d0;
              slab[dst] = sgn * slab[src];
            } else {
              // Apply plane stride d0*d1 along the z-axis for right-face mirror indexing.
              const int k = rem / (d0 * d1);
              const int rem2 = rem - k * d0 * d1;
              const int j = rem2 / d0;
              const int i = rem2 - j * d0;
              const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                      static_cast<std::size_t>(j) * d0 +
                                      static_cast<std::size_t>(d2 - 1 - k) * d0 * d1;
              const std::size_t src =
                  dst - static_cast<std::size_t>(2 * (d2 - 1 - e2 - k) - 1) * d0 * d1;
              slab[dst] = sgn * slab[src];
            }
          });
        }
      }
    }
    return SUCCESS;
  }

  // Step 4: Fallback per-field host loops when nbf > 128 or no contiguous slab exists.
  for (int dim = 0; dim < GridRank; dim++) {
    const field_type normal_ft = enzo::amr::reflecting_normal_field_type(target, dim);
    // Host fallback for left-face reflection across each non-ray target field.
    if (LeftFaceBoundaryCondition[dim] == reflecting && GridLeftOffset[dim] < GhostZones) {
      for (int field = 0; field < nbf; field++) {
        const field_type ft = this->GetBoundaryTargetFieldType(target, field);
        if (!accel_mode && ft == RaySegments)
          continue;
        Real *f_ptr = this->GetBoundaryTargetFieldHost(target, field);
        if (f_ptr == NULL)
          continue;
        const Real Sign = (ft == normal_ft) ? Real(-1.0) : Real(1.0);
        if (dim == 0) {
          for (int i = 0; i < s0 - GridLeftOffset[0]; i++)
            for (int j = 0; j < d1; j++)
              for (int k = 0; k < d2; k++) {
                Real *idx = f_ptr + i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx + (2 * s0 - 1 - 2 * i)));
              }
        } else if (dim == 1) {
          for (int j = 0; j < s1 - GridLeftOffset[1]; j++)
            for (int i = 0; i < d0; i++)
              for (int k = 0; k < d2; k++) {
                Real *idx = f_ptr + i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx + (2 * s1 - 1 - 2 * j) * d0));
              }
        } else {
          for (int k = 0; k < s2 - GridLeftOffset[2]; k++)
            for (int i = 0; i < d0; i++)
              for (int j = 0; j < d1; j++) {
                Real *idx = f_ptr + i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx + (2 * s2 - 1 - 2 * k) * d0 * d1));
              }
        }
      }
    }
    // Host fallback for right-face reflection across each non-ray target field.
    if (RightFaceBoundaryCondition[dim] == reflecting && GridRightOffset[dim] < GhostZones) {
      for (int field = 0; field < nbf; field++) {
        const field_type ft = this->GetBoundaryTargetFieldType(target, field);
        if (!accel_mode && ft == RaySegments)
          continue;
        Real *f_ptr = this->GetBoundaryTargetFieldHost(target, field);
        if (f_ptr == NULL)
          continue;
        const Real Sign = (ft == normal_ft) ? Real(-1.0) : Real(1.0);
        // Mirror right-face ghost cells across e0/e1/e2 along the active axis.
        if (dim == 0) {
          for (int i = 0; i < d0 - e0 - 1 - GridRightOffset[0]; i++)
            for (int j = 0; j < d1; j++)
              for (int k = 0; k < d2; k++) {
                Real *idx = f_ptr + d0 - 1 - i + j * d0 + k * d1 * d0;
                *idx = Sign * (*(idx - 2 * (d0 - 1 - e0 - i) + 1));
              }
        } else if (dim == 1) {
          for (int j = 0; j < d1 - e1 - 1 - GridRightOffset[1]; j++)
            for (int i = 0; i < d0; i++)
              for (int k = 0; k < d2; k++) {
                Real *idx = f_ptr + i + (d1 - 1 - j) * d0 + k * d1 * d0;
                *idx = Sign * (*(idx - (2 * (d1 - 1 - e1 - j) - 1) * d0));
              }
        } else {
          for (int k = 0; k < d2 - e2 - 1 - GridRightOffset[2]; k++)
            for (int i = 0; i < d0; i++)
              for (int j = 0; j < d1; j++) {
                Real *idx = f_ptr + i + j * d0 + (d2 - 1 - k) * d1 * d0;
                *idx = Sign * (*(idx - (2 * (d2 - 1 - e2 - k) - 1) * d0 * d1));
              }
        }
      }
    }
  }

  return SUCCESS;
}
