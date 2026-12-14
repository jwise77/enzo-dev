/***********************************************************************
/
/  GRID CLASS (WRAP THE GRACKLE CHEMISTRY SOLVER)
/
/  written by: Britton Smith
/  date:       April, 2013
/  modified1:
/
/  PURPOSE: Solve chemistry and cooling with grackle.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"

/* function prototypes */

Eint grid::GrackleWrapper() {
#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == FALSE)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("grid_GrackleWrapper");

  double dt_cool = dtFixed;
#ifdef TRANSFER
  dt_cool = (grackle_data->radiative_transfer_intermediate_step == TRUE) ? dtPhoton : dtFixed;
#endif

  auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling(Real(dt_cool)));
  enzo::ScratchScope scratch;
  const Eint size = ctx.size;

  std::int32_t g_grid_dimension[MAX_DIMENSION], g_grid_start[MAX_DIMENSION],
      g_grid_end[MAX_DIMENSION];
  for (Eint i = 0; i < GridRank; i++) {
    g_grid_dimension[i] = (std::int32_t)GridDimension[i];
    g_grid_start[i] = (std::int32_t)GridStartIndex[i];
    g_grid_end[i] = (std::int32_t)GridEndIndex[i];
  }

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[ctx.hydro.Dens];
  Real *velocity1 = BaryonField[ctx.hydro.Vel1];
  Real *velocity2 = BaryonField[ctx.hydro.Vel2];
  Real *velocity3 = BaryonField[ctx.hydro.Vel3];

  Real *volumetric_heating_rate = NULL;
  Real *specific_heating_rate = NULL;

  /* Update units. */

  code_units grackle_units;
  grackle_units.comoving_coordinates = (std::int32_t)ComovingCoordinates;
  grackle_units.density_units = (double)ctx.units.DensityUnits;
  grackle_units.length_units = (double)ctx.units.LengthUnits;
  grackle_units.time_units = (double)ctx.units.TimeUnits;
  grackle_units.velocity_units = (double)ctx.units.VelocityUnits;
  grackle_units.a_units = (double)ctx.units.aUnits;
  grackle_units.a_value =
      ctx.units.grackle_a_value(ComovingCoordinates != 0, RadiationFieldRedshift);

  /* Metal cooling codes. */

  Eint MetalFieldPresent = FALSE;
  Real *MetalPointer = this->ResolveTotalMetalField(size, ctx.colours, scratch, MetalFieldPresent);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    ENZO_FAIL("Metal cooling is on, but no metal field present.");
  }

  /*
    Cap the metal density at 90% of the gas density.
    This was historically in Enzo, then Grackle and was removed in
    Grackle PR #121 (https://github.com/grackle-project/grackle/pull/121)
  */
  if (MetalPointer != NULL) {
    for (Eint i = 0; i < size; i++) {
      MetalPointer[i] = enzo::min(MetalPointer[i], Real(0.9) * BaryonField[ctx.hydro.Dens][i]);
    }
  }

  Real *thermal_energy = NULL;
  const bool is_mhd = ctx.mhd.active;
  if (HydroMethod == Zeus_Hydro) {
    thermal_energy = BaryonField[ctx.hydro.TE];
  } else if (DualEnergyFormalism) {
    thermal_energy = BaryonField[ctx.hydro.GE];
  } else {
    thermal_energy = scratch.alloc<Real>(static_cast<std::size_t>(size));
    for (Eint i = 0; i < size; i++) {
      const Real vy = (GridRank > 1) ? BaryonField[ctx.hydro.Vel2][i] : Real(0);
      const Real vz = (GridRank > 2) ? BaryonField[ctx.hydro.Vel3][i] : Real(0);
      const Real bx = is_mhd ? BaryonField[ctx.mhd.B1][i] : Real(0);
      const Real by = is_mhd ? BaryonField[ctx.mhd.B2][i] : Real(0);
      const Real bz = is_mhd ? BaryonField[ctx.mhd.B3][i] : Real(0);
      thermal_energy[i] = enzo::eos::extract_internal_energy(
          BaryonField[ctx.hydro.TE][i], Real(0), BaryonField[ctx.hydro.Dens][i],
          BaryonField[ctx.hydro.Vel1][i], vy, vz, bx, by, bz, false, false, is_mhd);
    }
  }

  //
  // Put code here to assign fields to volumetric or specific
  // heating rate pointers
  //

  /* set up grackle fields object */
  grackle_field_data my_fields;

  my_fields.grid_rank = (std::int32_t)GridRank;
  my_fields.grid_dimension = g_grid_dimension;
  my_fields.grid_start = g_grid_start;
  my_fields.grid_end = g_grid_end;
  my_fields.grid_dx = this->CellWidth[0][0];

  GrackleFieldBuffer buf_dens, buf_te, buf_v1, buf_v2, buf_v3;
  GrackleFieldBuffer buf_HI, buf_HII, buf_HeI, buf_HeII, buf_HeIII, buf_e;
  GrackleFieldBuffer buf_HM, buf_H2I, buf_H2II, buf_DI, buf_DII, buf_HDI;
  GrackleFieldBuffer buf_metal, buf_vol_heat, buf_spec_heat;
#ifdef TRANSFER
  GrackleFieldBuffer buf_rt_hi, buf_rt_hei, buf_rt_heii, buf_rt_h2, buf_rt_heat;
#endif

  /* now add in the baryon fields */
  my_fields.density = buf_dens.prepare(density, size);
  my_fields.internal_energy = buf_te.prepare(thermal_energy, size);
  my_fields.x_velocity = buf_v1.prepare(velocity1, size);
  my_fields.y_velocity = buf_v2.prepare(velocity2, size);
  my_fields.z_velocity = buf_v3.prepare(velocity3, size);
  my_fields.HI_density = buf_HI.prepare(BaryonField[ctx.species.HI], size);
  my_fields.HII_density = buf_HII.prepare(BaryonField[ctx.species.HII], size);
  my_fields.HeI_density = buf_HeI.prepare(BaryonField[ctx.species.HeI], size);
  my_fields.HeII_density = buf_HeII.prepare(BaryonField[ctx.species.HeII], size);
  my_fields.HeIII_density = buf_HeIII.prepare(BaryonField[ctx.species.HeIII], size);
  my_fields.e_density = buf_e.prepare(BaryonField[ctx.species.De], size);

  my_fields.HM_density = buf_HM.prepare(BaryonField[ctx.species.HM], size);
  my_fields.H2I_density = buf_H2I.prepare(BaryonField[ctx.species.H2I], size);
  my_fields.H2II_density = buf_H2II.prepare(BaryonField[ctx.species.H2II], size);

  my_fields.DI_density = buf_DI.prepare(BaryonField[ctx.species.DI], size);
  my_fields.DII_density = buf_DII.prepare(BaryonField[ctx.species.DII], size);
  my_fields.HDI_density = buf_HDI.prepare(BaryonField[ctx.species.HDI], size);

  my_fields.metal_density = buf_metal.prepare(MetalPointer, size);

  my_fields.volumetric_heating_rate = buf_vol_heat.prepare(volumetric_heating_rate, size);
  my_fields.specific_heating_rate = buf_spec_heat.prepare(specific_heating_rate, size);

#ifdef TRANSFER
  /* unit conversion from Enzo RT units to CGS */
  Real rtunits = erg_eV / ctx.units.TimeUnits;

  if (RadiativeTransfer) {
    my_fields.RT_HI_ionization_rate = buf_rt_hi.prepare(BaryonField[ctx.rt.kphHI], size);

    if (RadiativeTransferHydrogenOnly == FALSE) {
      my_fields.RT_HeI_ionization_rate = buf_rt_hei.prepare(BaryonField[ctx.rt.kphHeI], size);
      my_fields.RT_HeII_ionization_rate = buf_rt_heii.prepare(BaryonField[ctx.rt.kphHeII], size);
    }

    if (MultiSpecies > 1)
      my_fields.RT_H2_dissociation_rate = buf_rt_h2.prepare(BaryonField[ctx.rt.kdissH2I], size);

    /* need to convert to CGS units */
    for (Eint i = 0; i < size; i++)
      BaryonField[ctx.rt.gamma][i] *= rtunits;

    my_fields.RT_heating_rate = buf_rt_heat.prepare(BaryonField[ctx.rt.gamma], size);
  }
#endif  // TRANSFER

  /* Call the chemistry solver. */

  if (solve_chemistry(&grackle_units, &my_fields, (double)dt_cool) == FAIL) {
    enzo::print(stderr, "Error in Grackle solve_chemistry.\n");
    return FAIL;
  }

  buf_dens.copy_back();
  buf_te.copy_back();
  buf_v1.copy_back();
  buf_v2.copy_back();
  buf_v3.copy_back();
  buf_HI.copy_back();
  buf_HII.copy_back();
  buf_HeI.copy_back();
  buf_HeII.copy_back();
  buf_HeIII.copy_back();
  buf_e.copy_back();
  buf_HM.copy_back();
  buf_H2I.copy_back();
  buf_H2II.copy_back();
  buf_DI.copy_back();
  buf_DII.copy_back();
  buf_HDI.copy_back();
  buf_metal.copy_back();

  if (HydroMethod != Zeus_Hydro) {
    for (Eint i = 0; i < size; i++) {
      const Real vy = (GridRank > 1) ? BaryonField[ctx.hydro.Vel2][i] : Real(0);
      const Real vz = (GridRank > 2) ? BaryonField[ctx.hydro.Vel3][i] : Real(0);
      const Real bx = is_mhd ? BaryonField[ctx.mhd.B1][i] : Real(0);
      const Real by = is_mhd ? BaryonField[ctx.mhd.B2][i] : Real(0);
      const Real bz = is_mhd ? BaryonField[ctx.mhd.B3][i] : Real(0);
      BaryonField[ctx.hydro.TE][i] =
          enzo::eos::compose_total_energy(thermal_energy[i], BaryonField[ctx.hydro.Vel1][i], vy, vz,
                                          BaryonField[ctx.hydro.Dens][i], bx, by, bz, is_mhd);
    }
  }

#ifdef TRANSFER
  if (RadiativeTransfer) {
    /* convert the RT units back to Enzo */
    for (Eint i = 0; i < size; i++)
      BaryonField[ctx.rt.gamma][i] /= rtunits;
  }
#endif /* TRANSFER */

  LCAPERF_STOP("grid_GrackleWrapper");

#endif
  return SUCCESS;
}
