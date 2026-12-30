/***********************************************************************
/
/  GRID CLASS (SET EXTERNAL BOUNDARY VALUES)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Copy the current baryon fields to the old baryon fields/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "MhdCtDeviceKernels.h"

namespace {

struct ExtBCFaceTable {
  int btype[MAX_NUMBER_OF_BARYON_FIELDS];
  Real sign[MAX_NUMBER_OF_BARYON_FIELDS];
};

}  // namespace

// Apply exterior domain boundary conditions to baryon fields, MHDCT face-centered
// magnetic fields, and particles on this grid.
//
// Dispatches time-dependent inflow callbacks for WavePool (2), ShockPool (3),
// DoubleMach (4), Noh (9, right faces before reflecting left corners), GalaxySim (31),
// and isothermal WengenCollidingFlow (201). For uniform periodic/outflow/reflecting
// domain faces on non-MHDCT GPU builds, applies ghost-zone updates directly on device
// (flipping normal velocity sign under reflection); otherwise falls back to OpenMP-
// parallel Exterior->SetExternalBoundary on host. Face-centered MHDCT magnetic fields
// are set via SetMagneticBoundary as plain vectors, and periodic particles wrap
// directly on device along each periodic axis.
//
// Algorithm steps:
//   Step 1: Dispatch problem-specific exterior inflow callbacks and compute GridOffset.
//   Step 2: Check uniformity of BoundaryType across faces touched by this grid.
//   Step 3: Apply uniform outflow/reflecting ghost zones directly on GPU when eligible.
//   Step 4: Host fallback via SetExternalBoundary (OpenMP with ParallelExceptionGuard).
//   Step 5: Apply MHDCT magnetic boundaries and wrap/update particle boundaries.
//
// Residency & invariants: No-op on non-owning ranks. Device path keeps kBaryons and
// periodic kParticles resident on GPU; host fallback syncs via RequireOnHost and
// guards exceptions so none escape OpenMP regions. Disabled device baryon fast-path
// under OOC_BOUNDARY.
int grid::SetExternalBoundaryValues(ExternalBoundary *Exterior) {
  int dim, field;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* For Wave Pool problem, compute the new inflow boundary conditions. */

  if (ProblemType == 2)
    if (Exterior->SetWavePoolBoundary(Time) == FAIL) {
      ENZO_FAIL("Error in exterior->SetWavePoolBoundary.\n");
    }

  /* For Shock Pool problem, compute the new inflow boundary conditions. */

  if (ProblemType == 3)
    if (Exterior->SetShockPoolBoundary(Time) == FAIL) {
      ENZO_FAIL("Error in exterior->SetShockPoolBoundary.\n");
    }

  /* For Galaxy Sim w/ ICM Wind, compute the new inflow boundary conditions. */

  if (ProblemType == 31)
    if (Exterior->SetGalaxySimulationBoundary(Time) == FAIL) {
      ENZO_FAIL("Error in exterior->SetGalaxySimulationBoundary.\n");
    }

  /* For the DoubleMach problem, set the bew inflow boundary conditions. */

  if (ProblemType == 4)
    if (Exterior->SetDoubleMachBoundary(Time, CellLeftEdge[0], CellWidth[0]) == FAIL) {
      ENZO_FAIL("Error in exterior->SetDoubleMachBoundary.\n");
    }

  /* For 2D/3D Noh problem apply time-dependent boundary conditions on Right faces
     before applying reflecting BCs on the Left ones, thus, taking care of the
     (0,1) and (1,0) corners. */

  if (ProblemType == 9)
    if (this->ComputeExternalNohBoundary() == FAIL) {
      ENZO_FAIL("Error in grid->ComputeExternalNohBoundary.\n");
    }

  /* For the SetWengenCollidingFlowBoundary problem, set the inflow boundary conditions. */

  if (ProblemType == 201 && (IsothermalSoundSpeed > 0))
    if (Exterior->SetWengenCollidingFlowBoundary(Time, CellLeftEdge[0], CellWidth[0]) == FAIL) {
      ENZO_FAIL("Error in exterior->SetWengenCollidingFlowBoundary.\n");
    }

  /* Compute offset from corner of domain. */

  int GridOffset[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    if (dim < GridRank)
      GridOffset[dim] = enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
    else
      GridOffset[dim] = 0;

  /* loop through fields, setting each (parallel across fields on single-grid levels) */

  for (field = 0; field < NumberOfBaryonFields; field++) {
    if (BaryonField[field] == NULL) {
      ENZO_VFAIL("Baryon field missing. {} {}\n", field, NumberOfBaryonFields)
    }
  }

  bool handled_baryons_on_device = false;
#ifndef OOC_BOUNDARY
  if (enzo::target::gpu_active() && NumberOfBaryonFields > 0 && ProblemType != 2 &&
      ProblemType != 3 && ProblemType != 4 && ProblemType != 9 && ProblemType != 31 &&
      ProblemType != 201 && Exterior->BoundaryRank == GridRank) {
    bool can_run_gpu = true;
    bool any_non_periodic = false;
    ExtBCFaceTable face_tbl[MAX_DIMENSION][2];

    for (dim = 0; dim < GridRank && can_run_gpu; dim++) {
      const bool touch_left = (Exterior->BoundaryDimension[dim] > 1 && GridOffset[dim] == 0);
      const bool touch_right =
          (Exterior->BoundaryDimension[dim] > 1 &&
           Exterior->BoundaryDimension[dim] - GridDimension[dim] == GridOffset[dim]);
      const int vel_ft = (dim == 0) ? Velocity1 : ((dim == 1) ? Velocity2 : Velocity3);
      for (int face = 0; face < 2 && can_run_gpu; face++) {
        const bool touches = (face == 0) ? touch_left : touch_right;
        for (field = 0; field < NumberOfBaryonFields && can_run_gpu; field++) {
          face_tbl[dim][face].btype[field] = static_cast<int>(periodic);
          face_tbl[dim][face].sign[field] = (FieldType[field] == vel_ft) ? Real(-1.0) : Real(1.0);
          if (!touches)
            continue;
          const int bf = Exterior->ReturnFieldNum(FieldType[field]);
          if (bf < 0 || bf >= Exterior->NumberOfBaryonFields) {
            can_run_gpu = false;
            break;
          }
          if (SimpleConstantBoundary) {
            continue;  // periodic
          }
          const boundary_type *bt_arr = Exterior->BoundaryType[bf][dim][face];
          if (bt_arr == NULL) {
            can_run_gpu = false;
            break;
          }
          // Check uniformity on the slice covered by this grid.
          boundary_type first_bt = BoundaryUndefined;
          bool uniform = true;
          if (dim == 0) {
            for (int k = 0; k < GridDimension[2] && uniform; k++) {
              for (int j = 0; j < GridDimension[1] && uniform; j++) {
                const int bidx =
                    j + GridOffset[1] + (k + GridOffset[2]) * Exterior->BoundaryDimension[1];
                const boundary_type bt = bt_arr[bidx];
                if (first_bt == BoundaryUndefined)
                  first_bt = bt;
                else if (bt != first_bt)
                  uniform = false;
              }
            }
          } else if (dim == 1) {
            // Check uniformity on the y-face slice (dim == 1).
            for (int k = 0; k < GridDimension[2] && uniform; k++) {
              for (int i = 0; i < GridDimension[0] && uniform; i++) {
                const int bidx =
                    i + GridOffset[0] + (k + GridOffset[2]) * Exterior->BoundaryDimension[0];
                const boundary_type bt = bt_arr[bidx];
                if (first_bt == BoundaryUndefined)
                  first_bt = bt;
                else if (bt != first_bt)
                  uniform = false;
              }
            }
          } else {
            // Check uniformity on the z-face slice (dim == 2).
            for (int j = 0; j < GridDimension[1] && uniform; j++) {
              for (int i = 0; i < GridDimension[0] && uniform; i++) {
                const int bidx =
                    i + GridOffset[0] + (j + GridOffset[1]) * Exterior->BoundaryDimension[0];
                const boundary_type bt = bt_arr[bidx];
                if (first_bt == BoundaryUndefined)
                  first_bt = bt;
                else if (bt != first_bt)
                  uniform = false;
              }
            }
          }
          if (!uniform || (first_bt != periodic && first_bt != outflow && first_bt != reflecting &&
                           first_bt != BoundaryUndefined)) {
            can_run_gpu = false;
            break;
          }
          face_tbl[dim][face].btype[field] = static_cast<int>(first_bt);
          if (first_bt == outflow || first_bt == reflecting) {
            any_non_periodic = true;
          }
        }
      }
    }

    // Step 3: Apply uniform outflow/reflecting ghost zones directly on device.
    if (can_run_gpu) {
      if (any_non_periodic) {
        this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        Real *slab = this->GetDeviceBaryonSlab();
        const int fstride = this->GetBaryonFieldStride();
        const int d0 = GridDimension[0];
        const int d1 = GridDimension[1];
        const int d2 = GridDimension[2];
        const int s0 = GridStartIndex[0];
        const int s1 = GridStartIndex[1];
        const int s2 = GridStartIndex[2];
        const int e0 = GridEndIndex[0];
        const int e1 = GridEndIndex[1];
        const int e2 = GridEndIndex[2];
        const int nbf = NumberOfBaryonFields;
        const int bt_reflect = static_cast<int>(reflecting);
        const int bt_outflow = static_cast<int>(outflow);
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;

        // Launch per-face 1D kernels on each domain boundary touched by this grid.
        for (dim = 0; dim < GridRank; dim++) {
          const bool touch_left = (Exterior->BoundaryDimension[dim] > 1 && GridOffset[dim] == 0);
          const bool touch_right =
              (Exterior->BoundaryDimension[dim] > 1 &&
               Exterior->BoundaryDimension[dim] - GridDimension[dim] == GridOffset[dim]);

          if (touch_left) {
            const ExtBCFaceTable tbl = face_tbl[dim][0];
            const int ng = GridStartIndex[dim];
            if (ng > 0) {
              const int nface =
                  (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
              const int total = nface * nbf;
              enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
                const int f = idx / nface;
                const int bt = tbl.btype[f];
                if (bt != bt_reflect && bt != bt_outflow)
                  return;
                const Real sgn = (bt == bt_reflect) ? tbl.sign[f] : Real(1.0);
                const int rem = idx - f * nface;
                const std::size_t fbase =
                    static_cast<std::size_t>(f) * static_cast<std::size_t>(fstride);
                // Left x-face: mirror (2*s0 - 1 - i) for reflecting, else clamp to s0.
                if (dim == 0) {
                  const int k = rem / (ng * d1);
                  const int rem2 = rem - k * ng * d1;
                  const int j = rem2 / ng;
                  const int i = rem2 - j * ng;
                  const int si = (bt == bt_reflect) ? (2 * s0 - 1 - i) : s0;
                  const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  const std::size_t src = fbase + static_cast<std::size_t>(si) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  slab[dst] = sgn * slab[src];
                } else if (dim == 1) {
                  // Left y-face: mirror around s1 or clamp to s1.
                  const int k = rem / (d0 * ng);
                  const int rem2 = rem - k * d0 * ng;
                  const int j = rem2 / d0;
                  const int i = rem2 - j * d0;
                  const int sj = (bt == bt_reflect) ? (2 * s1 - 1 - j) : s1;
                  const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  const std::size_t src = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(sj) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  slab[dst] = sgn * slab[src];
                } else {
                  // Left z-face: mirror around s2 or clamp to s2.
                  const int k = rem / (d0 * d1);
                  const int rem2 = rem - k * d0 * d1;
                  const int j = rem2 / d0;
                  const int i = rem2 - j * d0;
                  const int sk = (bt == bt_reflect) ? (2 * s2 - 1 - k) : s2;
                  const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  const std::size_t src = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(sk) * d0 * d1;
                  slab[dst] = sgn * slab[src];
                }
              });
            }
          }

          // Populate right-edge ghost layers (e0..e2 + 1..ng).
          if (touch_right) {
            const ExtBCFaceTable tbl = face_tbl[dim][1];
            const int ng = GridDimension[dim] - GridEndIndex[dim] - 1;
            if (ng > 0) {
              const int nface =
                  (dim == 0) ? (ng * d1 * d2) : ((dim == 1) ? (d0 * ng * d2) : (d0 * d1 * ng));
              const int total = nface * nbf;
              enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
                const int f = idx / nface;
                const int bt = tbl.btype[f];
                if (bt != bt_reflect && bt != bt_outflow)
                  return;
                const Real sgn = (bt == bt_reflect) ? tbl.sign[f] : Real(1.0);
                const int rem = idx - f * nface;
                const std::size_t fbase =
                    static_cast<std::size_t>(f) * static_cast<std::size_t>(fstride);
                // Right x-face: mirror (e0 - ii) for reflecting, else clamp to e0.
                if (dim == 0) {
                  const int k = rem / (ng * d1);
                  const int rem2 = rem - k * ng * d1;
                  const int j = rem2 / ng;
                  const int ii = rem2 - j * ng;
                  const int c = e0 + 1 + ii;
                  const int si = (bt == bt_reflect) ? (e0 - ii) : e0;
                  const std::size_t dst = fbase + static_cast<std::size_t>(c) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  const std::size_t src = fbase + static_cast<std::size_t>(si) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  slab[dst] = sgn * slab[src];
                } else if (dim == 1) {
                  // Right y-face: mirror around e1 or clamp to e1.
                  const int k = rem / (d0 * ng);
                  const int rem2 = rem - k * d0 * ng;
                  const int jj = rem2 / d0;
                  const int i = rem2 - jj * d0;
                  const int c = e1 + 1 + jj;
                  const int sj = (bt == bt_reflect) ? (e1 - jj) : e1;
                  const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(c) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  const std::size_t src = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(sj) * d0 +
                                          static_cast<std::size_t>(k) * d0 * d1;
                  slab[dst] = sgn * slab[src];
                } else {
                  // Right z-face: mirror around e2 or clamp to e2.
                  const int k = rem / (d0 * d1);
                  const int rem2 = rem - k * d0 * d1;
                  const int j = rem2 / d0;
                  const int i = rem2 - j * d0;
                  const int c = e2 + 1 + k;
                  const int sk = (bt == bt_reflect) ? (e2 - k) : e2;
                  const std::size_t dst = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(c) * d0 * d1;
                  const std::size_t src = fbase + static_cast<std::size_t>(i) +
                                          static_cast<std::size_t>(j) * d0 +
                                          static_cast<std::size_t>(sk) * d0 * d1;
                  slab[dst] = sgn * slab[src];
                }
              });
            }
          }
        }
      }
      handled_baryons_on_device = true;
    }
  }
#endif

  // Step 4: Host fallback via SetExternalBoundary (OpenMP across baryon fields).
  if (!handled_baryons_on_device) {
    if (enzo::target::gpu_active() && NumberOfBaryonFields > 0) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }

    int ext_bc_failed = FALSE;
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifndef OOC_BOUNDARY
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfBaryonFields > 1) schedule(static)
#endif
#endif
    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (exc_guard.run([&]() -> int {
#ifdef OOC_BOUNDARY
            ExternalBoundaryField = field;
#endif
            return Exterior->SetExternalBoundary(GridRank, GridDimension, GridOffset,
                                                 GridStartIndex, GridEndIndex, BaryonField[field],
                                                 FieldType[field]);
          }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        ext_bc_failed = TRUE;
      }
    }
    // Rethrow any captured exception outside the OpenMP parallel region.
    if (exc_guard.check_or_rethrow() == FAIL || ext_bc_failed) {
      ENZO_FAIL("Error in Exterior->SetExternalBoundary.\n");
    }
  }

  /*If there's a magnetic field, set it as well.
    It is still unclear if this is a valid way to do things: 
    The Pseudo-Vector nature of B poses a problem that I haven't sorted out all the way.
    Currently, it's being set as if it were a Plain vector.*/

  if (enzo::hydro::is_mhd_ct(HydroMethod) && NumberOfBaryonFields > 0) {
    bool any_non_periodic_mag = false;
    bool all_gpu_supported_mag = true;
    auto map_ext_mag_bt = [](boundary_type bt) noexcept -> int {
      if (bt == reflecting) {
        return enzo::mhd_ct::kExtMagReflecting;
      }
      if (bt == outflow) {
        return enzo::mhd_ct::kExtMagOutflow;
      }
      if (bt == inflow) {
        return enzo::mhd_ct::kExtMagInflow;
      }
      if (bt == periodic || bt == BoundaryUndefined) {
        return enzo::mhd_ct::kExtMagNone;
      }
      return -1;
    };
    for (int md = 0; md < GridRank; ++md) {
      const bool touch_l = (Exterior->BoundaryDimension[md] > 1 && GridOffset[md] == 0);
      const bool touch_r = (Exterior->BoundaryDimension[md] > 1 &&
                            Exterior->BoundaryDimension[md] - GridDimension[md] == GridOffset[md]);
      for (int mf = 0; mf < 3; ++mf) {
        if (touch_l) {
          const int code = map_ext_mag_bt(Exterior->MagneticBoundaryType[mf][md][0]);
          if (code < 0) {
            all_gpu_supported_mag = false;
            any_non_periodic_mag = true;
          } else if (code != enzo::mhd_ct::kExtMagNone) {
            any_non_periodic_mag = true;
          }
        }
        if (touch_r) {
          const int code = map_ext_mag_bt(Exterior->MagneticBoundaryType[mf][md][1]);
          if (code < 0) {
            all_gpu_supported_mag = false;
            any_non_periodic_mag = true;
          } else if (code != enzo::mhd_ct::kExtMagNone) {
            any_non_periodic_mag = true;
          }
        }
      }
    }
    if (any_non_periodic_mag) {
      bool handled_mag_on_gpu = false;
      if (enzo::target::gpu_active() && all_gpu_supported_mag &&
          Exterior->BoundaryRank == GridRank) {
        this->EnsureMHDSlabAdopted();
        this->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
        Real *d_mhd = this->GetDeviceMHDSlab();
        if (d_mhd != nullptr) {
          // Sweep axes x -> y -> z (left then right) matching ExternalBoundary::SetMagneticBoundary
          // corner precedence while keeping kMhdCt 100% GPU-resident.
          for (int md = 0; md < GridRank; ++md) {
            const bool touch[2] = {
                (Exterior->BoundaryDimension[md] > 1 && GridOffset[md] == 0),
                (Exterior->BoundaryDimension[md] > 1 &&
                 Exterior->BoundaryDimension[md] - GridDimension[md] == GridOffset[md])};
            const int t1 = (md == 0) ? 1 : 0;
            const int t2 = (md == 2) ? 1 : 2;
            for (int side = 0; side < 2; ++side) {
              if (!touch[side]) {
                continue;
              }
              enzo::mhd_ct::ExtMagBCAxisDesc desc{};
              desc.nb = NumberOfGhostZones;
              desc.axis = md;
              desc.side = side;
              int ntot = 0;
              for (int mf = 0; mf < 3; ++mf) {
                desc.mag[mf] = d_mhd + this->GetMHDFieldOffset(mf);
                for (int d = 0; d < 3; ++d) {
                  desc.dim[mf][d] = MagneticDims[mf][d];
                }
                const int code = map_ext_mag_bt(Exterior->MagneticBoundaryType[mf][md][side]);
                desc.btype[mf] = (code > 0) ? code : enzo::mhd_ct::kExtMagNone;
                desc.slice_n[mf] = (desc.btype[mf] != enzo::mhd_ct::kExtMagNone)
                                       ? (desc.dim[mf][t1] * desc.dim[mf][t2])
                                       : 0;
                ntot += desc.slice_n[mf];
              }
              desc.ntot = ntot;
              if (ntot > 0) {
                enzo::mhd_ct::launch_external_mag_bc_axis(desc, /*run_on_gpu=*/true);
              }
            }
          }
          handled_mag_on_gpu = true;
        }
      }
      if (!handled_mag_on_gpu) {
        if (enzo::target::gpu_active()) {
          this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
        }
        if (Exterior->SetMagneticBoundary(GridRank, GridDimension, GridOffset, GridStartIndex,
                                          GridEndIndex, MagneticField[0], Bfield1) == FAIL)
          ENZO_FAIL("Error in Exterior->SetMagneticBoundary, B1.");

        if (Exterior->SetMagneticBoundary(GridRank, GridDimension, GridOffset, GridStartIndex,
                                          GridEndIndex, MagneticField[1], Bfield2) == FAIL)
          ENZO_FAIL("Error in Exterior->SetMagneticBoundary, B2.");

        if (Exterior->SetMagneticBoundary(GridRank, GridDimension, GridOffset, GridStartIndex,
                                          GridEndIndex, MagneticField[2], Bfield3) == FAIL)
          ENZO_FAIL("Error in Exterior->SetMagneticBoundary, B3.");
      }
    }
  }  // if(UseMHDCT)

  // Step 5: Handle particles (device wrap along periodic axes, else host fallback).
  /* Now we handle the particles (if any). */

  if (NumberOfParticles > 0) {
    if (enzo::target::gpu_active() && Exterior->BoundaryRank == GridRank &&
        Exterior->ParticleBoundaryType == periodic) {
      this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
      FLOAT *dx = this->GetDeviceParticlePosition(0);
      FLOAT *dy = (GridRank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
      FLOAT *dz = (GridRank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
      if (dx != nullptr) {
        const FLOAT dl0 = DomainLeftEdge[0];
        const FLOAT dr0 = DomainRightEdge[0];
        const FLOAT dl1 = DomainLeftEdge[1];
        const FLOAT dr1 = DomainRightEdge[1];
        const FLOAT dl2 = DomainLeftEdge[2];
        const FLOAT dr2 = DomainRightEdge[2];
        const bool per0 = IsDomainPeriodicAxis(0);
        const bool per1 = (GridRank > 1) && IsDomainPeriodicAxis(1);
        const bool per2 = (GridRank > 2) && IsDomainPeriodicAxis(2);
        // Wrap particle coordinates modulo domain width on each periodic axis.
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int p) {
          if (per0) {
            if (dx[p] < dl0)
              dx[p] += (dr0 - dl0);
            if (dx[p] >= dr0)
              dx[p] -= (dr0 - dl0);
          }
          if (per1 && dy != nullptr) {
            if (dy[p] < dl1)
              dy[p] += (dr1 - dl1);
            if (dy[p] >= dr1)
              dy[p] -= (dr1 - dl1);
          }
          if (per2 && dz != nullptr) {
            if (dz[p] < dl2)
              dz[p] += (dr2 - dl2);
            if (dz[p] >= dr2)
              dz[p] -= (dr2 - dl2);
          }
        });
      }
    } else {
      if (enzo::target::gpu_active()) {
        this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
      }
      if (Exterior->SetExternalBoundaryParticles(GridRank, NumberOfParticles, ParticlePosition,
                                                 ParticleVelocity) == FAIL) {
        ENZO_FAIL("Error in Exterior->SetExternalBoundaryParticles.\n");
      }
    }
  }

  return SUCCESS;
}
