/***********************************************************************
/
/  GRID CLASS (BUILD PRE-LOOP PHYSICS CONTEXTS & SHARED COOLING HELPERS)
/
/  PURPOSE:
/    Centralizes repeated grid size, field-index identification, unit &
/    expansion-factor evaluation, combined metal-field resolution, and
/    MHD magnetic-energy strip/restore around radiative cooling calls.
/
************************************************************************/

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "EnzoGridContext.h"
#include "EnzoScratchPool.h"

int grid::GetGridSize() const {
  int size = 1;
  for (int dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }
  return size;
}

// Evaluate unit and expansion epochs from policy (using dt_override if >= 0, else
// dtFixed), populate CGS unit conversions via GetUnits, and compute cosmological a,
// da/dt, and aUnits when ComovingCoordinates is active. Host-only metadata helper.
enzo::ctx::CosmoUnitContext grid::BuildUnitContext(enzo::ctx::TimeEvalPolicy unit_policy,
                                                   enzo::ctx::TimeEvalPolicy expansion_policy,
                                                   Real dt_override, FLOAT custom_time) const {
  enzo::ctx::CosmoUnitContext ctx;
  const Real dt_eval = (dt_override >= static_cast<Real>(0)) ? dt_override : dtFixed;
  ctx.unit_time = enzo::ctx::compute_eval_time(unit_policy, Time, dt_eval, custom_time);
  ctx.expansion_time = enzo::ctx::compute_eval_time(expansion_policy, Time, dt_eval, custom_time);

  if (GetUnits(&ctx.DensityUnits, &ctx.LengthUnits, &ctx.TemperatureUnits, &ctx.TimeUnits,
               &ctx.VelocityUnits, &ctx.MassUnits, ctx.unit_time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(ctx.expansion_time, &ctx.a, &ctx.dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
    }
    ctx.aUnits = static_cast<Real>(1.0) / (static_cast<Real>(1.0) + InitialRedshift);
  }

  return ctx;
}

// Assemble a pre-loop GridPhysicsContext POD bundle containing total cell count,
// resolved BaryonField indices (hydro/CR, MHD/Phi, MultiSpecies, colours, RT rates),
// and optional CosmoUnitContext per opts. Host-only setup helper; fails via ENZO_FAIL
// if any requested field or unit lookup fails.
enzo::ctx::GridPhysicsContext grid::BuildPhysicsContext(
    const enzo::ctx::PhysicsContextOptions &opts) {
  enzo::ctx::GridPhysicsContext ctx;
  ctx.size = this->GetGridSize();

  if (opts.include_hydro) {
    if (this->IdentifyPhysicalQuantities(ctx.hydro.Dens, ctx.hydro.GE, ctx.hydro.Vel1,
                                         ctx.hydro.Vel2, ctx.hydro.Vel3, ctx.hydro.TE) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
    }
    if (opts.include_cr && CRModel) {
      ctx.hydro.CR = FindField(CRDensity, FieldType, NumberOfBaryonFields);
      if (ctx.hydro.CR < 0) {
        ENZO_FAIL("Cannot Find Cosmic Rays.\n");
      }
    }
  }

  // Resolve magnetic field and optional Dedner divergence-cleaning Phi indices.
  if (opts.include_mhd) {
    if (opts.require_phi_for_mhd_rk) {
      if (this->IdentifyMHDQuantities(ctx.mhd.B1, ctx.mhd.B2, ctx.mhd.B3, ctx.mhd.Phi) == FAIL) {
        ENZO_FAIL("Error in IdentifyMHDQuantities.\n");
      }
    } else {
      if (this->IdentifyMHDQuantities(ctx.mhd.B1, ctx.mhd.B2, ctx.mhd.B3) == FAIL) {
        ENZO_FAIL("Error in IdentifyMHDQuantities.\n");
      }
    }
    ctx.mhd.active = enzo::eos::is_mhd_active();
  }

  if (opts.require_species || (opts.include_species && MultiSpecies)) {
    if (this->IdentifySpeciesFields(ctx.species.De, ctx.species.HI, ctx.species.HII,
                                    ctx.species.HeI, ctx.species.HeII, ctx.species.HeIII,
                                    ctx.species.HM, ctx.species.H2I, ctx.species.H2II,
                                    ctx.species.DI, ctx.species.DII, ctx.species.HDI) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
  }

  // Resolve colour/metal fields, radiative transfer rate fields, and CGS/cosmo units.
  if (opts.include_colours) {
    if (this->IdentifyColourFields(ctx.colours.SNColour, ctx.colours.Metal, ctx.colours.MetalIa,
                                   ctx.colours.MetalII, ctx.colours.MBHColour,
                                   ctx.colours.Galaxy1Colour, ctx.colours.Galaxy2Colour) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifyColourFields.\n");
    }
  }

  if (opts.include_rt) {
    this->IdentifyRadiativeTransferFields(ctx.rt.kphHI, ctx.rt.gamma, ctx.rt.kphHeI, ctx.rt.kphHeII,
                                          ctx.rt.kdissH2I, ctx.rt.kphHM, ctx.rt.kdissH2II);
    ctx.rt.fuvRate = FindField(FUVRate, FieldType, NumberOfBaryonFields);
    ctx.rt.peHeating = FindField(PeHeatingRate, FieldType, NumberOfBaryonFields);
  }

  if (opts.include_units) {
    ctx.units = this->BuildUnitContext(opts.unit_time_policy, opts.expansion_time_policy,
                                       opts.dt_override, opts.custom_time);
  }

  return ctx;
}

// Return the combined metal density field (code mass/volume) and set MetalFieldPresent
// (TRUE/FALSE). Sums Metal and SNColour into a ScratchScope buffer if both exist;
// otherwise aliases the active field directly or returns NULL. Host-only helper.
Real *grid::ResolveTotalMetalField(int size, const enzo::ctx::ColourFieldIndices &colours,
                                   enzo::ScratchScope &scratch, int &MetalFieldPresent) const {
  MetalFieldPresent = colours.has_metals() ? TRUE : FALSE;

  if (colours.Metal != -1 && colours.SNColour != -1) {
    Real *total_metals = scratch.alloc<Real>(static_cast<std::size_t>(size));
    const Real *metal = BaryonField[colours.Metal];
    const Real *sn_colour = BaryonField[colours.SNColour];
    for (int i = 0; i < size; i++) {
      total_metals[i] = metal[i] + sn_colour[i];
    }
    return total_metals;
  }
  if (colours.Metal != -1) {
    return BaryonField[colours.Metal];
  }
  if (colours.SNColour != -1) {
    return BaryonField[colours.SNColour];
  }
  return NULL;
}

// Strip magnetic specific energy B^2/(2*rho) from TotalEnergy into a ScratchScope
// buffer (code specific energy) before calling non-MHD cooling solvers. Returns
// BaryonField[h.TE] unchanged when MHD is inactive or HydroMethod is Zeus_Hydro.
Real *grid::PrepareMHDStrippedTotalEnergy(int size, const enzo::ctx::HydroFieldIndices &h,
                                          const enzo::ctx::MHDFieldIndices &m,
                                          enzo::ScratchScope &scratch) const {
  if (!m.active || enzo::eos::is_zeus_hydro()) {
    return BaryonField[h.TE];
  }
  Real *stripped_te = scratch.alloc<Real>(static_cast<std::size_t>(size));
  const Real *rho = BaryonField[h.Dens];
  const Real *te = BaryonField[h.TE];
  const Real *bx = BaryonField[m.B1];
  const Real *by = BaryonField[m.B2];
  const Real *bz = BaryonField[m.B3];
  for (int n = 0; n < size; n++) {
    stripped_te[n] = te[n] - enzo::eos::magnetic_specific(rho[n], bx[n], by[n], bz[n], true);
  }
  return stripped_te;
}

// Restore post-cooling BaryonField[h.TE] (code specific energy) with unchanged
// magnetic energy for active non-Zeus MHD, recomputing from GasEnergy under
// DualEnergyFormalism or adding B^2/(2*rho) to stripped_te. Enforces host read-only
// residency check via RequireOnHost on the owning rank.
void grid::RestoreMHDTotalEnergyAfterCooling(int size, const enzo::ctx::HydroFieldIndices &h,
                                             const enzo::ctx::MHDFieldIndices &m,
                                             const Real *stripped_te) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  if (!m.active || enzo::eos::is_zeus_hydro()) {
    return;
  }
  const Real *rho = BaryonField[h.Dens];
  const Real *bx = BaryonField[m.B1];
  const Real *by = BaryonField[m.B2];
  const Real *bz = BaryonField[m.B3];
  Real *te = BaryonField[h.TE];

  if (DualEnergyFormalism) {
    const Real *ge = BaryonField[h.GE];
    const Real *vx = BaryonField[h.Vel1];
    const Real *vy = BaryonField[h.Vel2];
    const Real *vz = BaryonField[h.Vel3];
    for (int n = 0; n < size; n++) {
      te[n] = enzo::eos::compose_total_energy(ge[n], rho[n], vx[n], vy[n], vz[n], bx[n], by[n],
                                              bz[n], true);
    }
  } else {
    for (int n = 0; n < size; n++) {
      te[n] = stripped_te[n] + enzo::eos::magnetic_specific(rho[n], bx[n], by[n], bz[n], true);
    }
  }
}
