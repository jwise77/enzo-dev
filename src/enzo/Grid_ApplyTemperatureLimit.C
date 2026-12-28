/***********************************************************************
/
/  GRID CLASS (APPLY INDIVIDUAL-STAR DIFFUSE HOT-GAS TEMPERATURE LIMIT)
/
/  PURPOSE:
/    Caps extreme temperatures in low-density hot feedback bubbles
/    (1e-30 < rho_cgs < 1e-26 g/cm^3, T > IndividualStarTemperatureLimit)
/    by adding purely primordial gas mass up to factor
/    IndividualStarTemperatureLimitFactor while conserving cell momentum
/    (rho * v), thermal energy density (rho * e_int), magnetic field B,
/    and all metal/chemical yield densities.
/
/    Ported from AEOS/enzo-abyss Grid_ApplyTemperatureLimit.C with
/    MultiSpecies primordial H/He/De consistency so ComputeTemperatureField
/    and Grackle immediately reflect the capped temperature in one pass.
/
************************************************************************/

#include "preincludes.h"

#include <algorithm>
#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "star/IndividualStarParams.h"

// Caps extreme gas temperatures in low-density hot feedback bubbles via conservative
// primordial mass loading so sound-speed timesteps do not collapse after supernovae.
//
// Purpose & Pipeline Role:
//   Invoked from EvolveLevel (after radiative-transfer/feedback updates, post-hydro sync,
//   and checkpoint restarts) whenever IndividualStarTemperatureLimit > 0.
//
// Governing Physics & Conservation Equations:
//   For every cell with 1e-30 < rho_cgs < 1e-26 g cm^-3 and T > T_limit, sets
//     f = min(T / T_limit, IndividualStarTemperatureLimitFactor),
//     rho' = f * rho,   v' = v / f,   e_int' = e_int / f,
//   conserving momentum (rho * v), volumetric thermal energy (rho * e_int), magnetic
//   field B, and all metal densities. Under MultiSpecies > 0, adds the mass increment
//   drho = rho' - rho purely as primordial H (fraction fh) and He (1 - fh) while
//   recomputing electron density De from charge neutrality.
//
// Algorithm Steps:
//   Step 1: Skip non-local or inactive grids and compute the cell temperature field in
//           thread-local enzo::ScratchScope storage.
//   Step 2: Perform a read-only pre-scan for cells exceeding T_limit in the diffuse density
//           window so untouched grids avoid dirtying GPU residency.
//   Step 3: Acquire host read-write baryon access and apply mass-loading updates to density,
//           velocities, and internal/total energy via enzo::eos helpers.
//   Step 4: Scale primordial H/He MultiSpecies densities and restore charge-neutral De
//           without modifying metal or nucleosynthetic yield fields.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   Runs only on the owning rank (ProcessorNumber == MyProcessorNumber). Calls
//   RequireOnHost(kBaryons, kReadWrite) strictly after Step 2 detects at least one
//   over-limit cell. Metal densities and magnetic fields remain bit-identical.
int grid::ApplyTemperatureLimit() {
  // Step 1: Gate on local ownership and active parameters, then compute temperatures.
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  const auto &star_params = enzo::star::GlobalIndividualStarParams();
  if (!(star_params.temperature_limit > static_cast<Real>(0)) ||
      !(star_params.temperature_limit_factor > static_cast<Real>(1.0))) {
    return SUCCESS;
  }

  const int size = this->GetGridSize();
  if (size <= 0) {
    return SUCCESS;
  }

  enzo::ScratchScope scratch;
  Real *temperature = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
  if (this->ComputeTemperatureField(temperature) == FAIL) {
    return FAIL;
  }

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = true;
  opts.include_species = (MultiSpecies > 0);
  opts.require_species = (MultiSpecies > 0);
  opts.include_units = true;
  const auto ctx = this->BuildPhysicsContext(opts);

  const double t_limit = static_cast<double>(star_params.temperature_limit);
  const double max_factor = static_cast<double>(star_params.temperature_limit_factor);
  const double dens_units = static_cast<double>(ctx.units.DensityUnits);
  if (!(dens_units > 0.0)) {
    return SUCCESS;
  }

  const Real low_rho = static_cast<Real>(1.0e-30 / dens_units);
  const Real high_rho = static_cast<Real>(1.0e-26 / dens_units);
  const Real t_limit_r = static_cast<Real>(t_limit);

  // Step 2: Read-only pre-scan so grids without extreme hot diffuse cells keep GPU residency.
  const Real *rho_ro = BaryonField[ctx.hydro.Dens];
  bool any_over_limit = false;
  for (int i = 0; i < size; ++i) {
    if (temperature[i] > t_limit_r && rho_ro[i] > low_rho && rho_ro[i] < high_rho) {
      any_over_limit = true;
      break;
    }
  }
  if (!any_over_limit) {
    return SUCCESS;
  }

  // Step 3: Stage baryons read-write on host and bind hydro/MHD field pointers.
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  const bool use_dual = (DualEnergyFormalism != 0);
  const bool is_zeus = (HydroMethod == Zeus_Hydro);
  const bool is_mhd = ctx.mhd.active;
  const bool has_vy = (GridRank > 1 || is_mhd);
  const bool has_vz = (GridRank > 2 || is_mhd);

  Real *rho_f = BaryonField[ctx.hydro.Dens];
  Real *te_f = BaryonField[ctx.hydro.TE];
  Real *ge_f = use_dual ? BaryonField[ctx.hydro.GE] : nullptr;
  Real *vx_f = BaryonField[ctx.hydro.Vel1];
  Real *vy_f = has_vy ? BaryonField[ctx.hydro.Vel2] : nullptr;
  Real *vz_f = has_vz ? BaryonField[ctx.hydro.Vel3] : nullptr;
  const Real *bx_f = is_mhd ? BaryonField[ctx.mhd.B1] : nullptr;
  const Real *by_f = is_mhd ? BaryonField[ctx.mhd.B2] : nullptr;
  const Real *bz_f = is_mhd ? BaryonField[ctx.mhd.B3] : nullptr;

  const double fh = (CoolData.HydrogenFractionByMass > static_cast<Real>(0) &&
                     CoolData.HydrogenFractionByMass < static_cast<Real>(1))
                        ? static_cast<double>(CoolData.HydrogenFractionByMass)
                        : 0.76;

  // Apply mass loading to cells exceeding T_limit in the diffuse hot bubble density range.
  for (int i = 0; i < size; ++i) {
    const Real old_rho = rho_f[i];
    const Real temp_i = temperature[i];
    if (!(temp_i > t_limit_r && old_rho > low_rho && old_rho < high_rho)) {
      continue;
    }

    const double factor = std::min(static_cast<double>(temp_i) / t_limit, max_factor);
    if (!(factor > 1.0)) {
      continue;
    }

    const Real vx_old = vx_f[i];
    const Real vy_old = has_vy ? vy_f[i] : static_cast<Real>(0);
    const Real vz_old = has_vz ? vz_f[i] : static_cast<Real>(0);
    const Real bx = is_mhd ? bx_f[i] : static_cast<Real>(0);
    const Real by = is_mhd ? by_f[i] : static_cast<Real>(0);
    const Real bz = is_mhd ? bz_f[i] : static_cast<Real>(0);
    const Real ge_field = (use_dual && ge_f != nullptr) ? ge_f[i] : static_cast<Real>(0);

    const Real old_ge = enzo::eos::extract_internal_energy(
        te_f[i], ge_field, old_rho, vx_old, vy_old, vz_old, bx, by, bz, use_dual, is_mhd, is_zeus);
    if (!(old_ge > static_cast<Real>(0))) {
      continue;
    }

    // Scale density up by factor and velocity/specific internal energy down by 1/factor.
    const double new_rho_d = static_cast<double>(old_rho) * factor;
    const double drho = new_rho_d - static_cast<double>(old_rho);
    const double inv_factor = 1.0 / factor;

    const Real new_rho = static_cast<Real>(new_rho_d);
    const Real vx_new = static_cast<Real>(static_cast<double>(vx_old) * inv_factor);
    const Real vy_new =
        has_vy ? static_cast<Real>(static_cast<double>(vy_old) * inv_factor) : static_cast<Real>(0);
    const Real vz_new =
        has_vz ? static_cast<Real>(static_cast<double>(vz_old) * inv_factor) : static_cast<Real>(0);
    const Real new_ge = static_cast<Real>(static_cast<double>(old_ge) * inv_factor);

    rho_f[i] = new_rho;
    vx_f[i] = vx_new;
    if (has_vy) {
      vy_f[i] = vy_new;
    }
    if (has_vz) {
      vz_f[i] = vz_new;
    }

    Real *ge_cell_ptr = (use_dual && ge_f != nullptr) ? &ge_f[i] : nullptr;
    enzo::eos::update_mass_and_thermal_at_fixed_B(new_rho, vx_new, vy_new, vz_new, bx, by, bz,
                                                  new_ge, te_f[i], ge_cell_ptr, use_dual, is_mhd,
                                                  is_zeus);

    // Step 4: Add purely primordial H/He mass increment (zero metal creation) and restore charge
    // neutrality so MultiSpecies ComputeTemperatureField and Grackle match new_rho in one pass.
    if (MultiSpecies > 0 && drho > 0.0) {
      const double sum_dh = fh * drho;
      const double sum_dhe = (1.0 - fh) * drho;

      double rho_h_old = static_cast<double>(BaryonField[ctx.species.HI][i]) +
                         static_cast<double>(BaryonField[ctx.species.HII][i]);
      if (MultiSpecies > 1) {
        rho_h_old += static_cast<double>(BaryonField[ctx.species.HM][i]) +
                     static_cast<double>(BaryonField[ctx.species.H2I][i]) +
                     static_cast<double>(BaryonField[ctx.species.H2II][i]);
      }
      if (rho_h_old > 0.0) {
        const Real s_h = static_cast<Real>((rho_h_old + sum_dh) / rho_h_old);
        BaryonField[ctx.species.HI][i] *= s_h;
        BaryonField[ctx.species.HII][i] *= s_h;
        if (MultiSpecies > 1) {
          BaryonField[ctx.species.HM][i] *= s_h;
          BaryonField[ctx.species.H2I][i] *= s_h;
          BaryonField[ctx.species.H2II][i] *= s_h;
        }
      } else {
        BaryonField[ctx.species.HII][i] += static_cast<Real>(sum_dh);
      }

      // Scale primordial He species proportionally and recompute charge-neutral electron density.
      double rho_he_old = static_cast<double>(BaryonField[ctx.species.HeI][i]) +
                          static_cast<double>(BaryonField[ctx.species.HeII][i]) +
                          static_cast<double>(BaryonField[ctx.species.HeIII][i]);
      if (rho_he_old > 0.0) {
        const Real s_he = static_cast<Real>((rho_he_old + sum_dhe) / rho_he_old);
        BaryonField[ctx.species.HeI][i] *= s_he;
        BaryonField[ctx.species.HeII][i] *= s_he;
        BaryonField[ctx.species.HeIII][i] *= s_he;
      } else {
        BaryonField[ctx.species.HeIII][i] += static_cast<Real>(sum_dhe);
      }

      double de_new = static_cast<double>(BaryonField[ctx.species.HII][i]) +
                      0.25 * static_cast<double>(BaryonField[ctx.species.HeII][i]) +
                      0.5 * static_cast<double>(BaryonField[ctx.species.HeIII][i]);
      if (MultiSpecies > 1) {
        de_new += 0.5 * static_cast<double>(BaryonField[ctx.species.H2II][i]) -
                  static_cast<double>(BaryonField[ctx.species.HM][i]);
      }
      if (MultiSpecies > 2) {
        de_new += 0.5 * static_cast<double>(BaryonField[ctx.species.DII][i]);
      }
      BaryonField[ctx.species.De][i] =
          static_cast<Real>(std::max(static_cast<double>(tiny_number), de_new));
    }
  }

  return SUCCESS;
}
