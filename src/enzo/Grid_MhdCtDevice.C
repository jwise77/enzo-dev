/***********************************************************************
/
/  DEDICATED OPENMP TARGET / CPU DISPATCH FOR MHD-CT GRID OPERATIONS
/
/  PURPOSE:
/    Isolates all OpenMP target offload launches for staggered MHD-CT
/    centering, sibling face copies, parent projections, curl updates,
/    Balsara boundary prolongation, and external magnetic face BCs inside
/    a single offload translation unit backed by enzo::exec::parallel_for_1d.
/
************************************************************************/

#include "MhdCtDeviceKernels.h"

#include "EnzoExec.h"

namespace enzo::mhd_ct {

namespace {

inline enzo::exec::ExecPolicy make_mhd_ct_policy(bool run_on_gpu) noexcept {
  enzo::exec::ExecPolicy pol{};
  pol.allow_gpu = run_on_gpu;
  pol.min_parallel_work = 4096;
  return pol;
}

}  // namespace

// Averages face-centered staggered MagneticField[0..2] onto cell-centered B1..B3
// (2nd- or 4th-order) with optional TotalEnergy magnetic-energy shift.
void launch_center_magnetic_field(const CenterMagDesc &desc, bool run_on_gpu) {
  if (desc.ntot == 0) {
    return;
  }
  enzo::exec::parallel_for_1d(static_cast<std::int64_t>(desc.ntot), make_mhd_ct_policy(run_on_gpu),
                              CenterMagFunctor{desc});
}

// Copies overlapping staggered MagneticField[0..2] faces between local sibling grids.
void launch_copy_magnetic_field(const CopyMagDesc &desc, bool run_on_gpu) {
  if (desc.ntot <= 0) {
    return;
  }
  enzo::exec::parallel_for_1d(desc.ntot, make_mhd_ct_policy(run_on_gpu), CopyMagFunctor{desc});
}

// Restricts subgrid edge-centered AvgElectricField[0..2] onto parent ElectricField[0..2].
void launch_project_electric_field(const ProjectMhdCtDesc &desc, bool run_on_gpu) {
  if (desc.ntot <= 0) {
    return;
  }
  enzo::exec::parallel_for_1d(desc.ntot, make_mhd_ct_policy(run_on_gpu),
                              ProjectElectricFunctor{desc});
}

// Restricts subgrid face-centered MagneticField[0..2] onto parent MagneticField[0..2].
void launch_project_magnetic_field(const ProjectMhdCtDesc &desc, bool run_on_gpu) {
  if (desc.ntot <= 0) {
    return;
  }
  enzo::exec::parallel_for_1d(desc.ntot, make_mhd_ct_policy(run_on_gpu),
                              ProjectMagneticFunctor{desc});
}

// Advances staggered MagneticField[0..2] via half-comoving Faraday curl of ElectricField.
void launch_curl_update_magnetic_field(const CurlUpdateDesc &desc, bool run_on_gpu) {
  if (desc.ntot <= 0) {
    return;
  }
  enzo::exec::parallel_for_1d(desc.ntot, make_mhd_ct_policy(run_on_gpu), CurlUpdateFunctor{desc});
}

// Accumulates ElectricField[0..2] into AvgElectricField[0..2] for parent flux restriction.
void launch_accum_avg_electric_field(const CurlUpdateDesc &desc, bool run_on_gpu) {
  if (desc.etot <= 0) {
    return;
  }
  enzo::exec::parallel_for_1d(desc.etot, make_mhd_ct_policy(run_on_gpu),
                              AccumAvgElectricFunctor{desc});
}

// Executes Balsara (2001) divergence-free face prolongation onto child magnetic ghost shells.
void launch_balsara_prolongation(const BalsaraProlongDesc &desc, bool run_on_gpu) {
  if (desc.ntot == 0) {
    return;
  }
  enzo::exec::parallel_for_1d(static_cast<std::int64_t>(desc.ntot), make_mhd_ct_policy(run_on_gpu),
                              BalsaraProlongFunctor{desc});
}

// Applies reflecting, outflow, or inflow staggered-face BCs on one domain face axis/side.
void launch_external_mag_bc_axis(const ExtMagBCAxisDesc &desc, bool run_on_gpu) {
  if (desc.ntot <= 0) {
    return;
  }
  enzo::exec::parallel_for_1d(desc.ntot, make_mhd_ct_policy(run_on_gpu), ExtMagBCAxisFunctor{desc});
}

}  // namespace enzo::mhd_ct
