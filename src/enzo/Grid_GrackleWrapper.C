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
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);

#ifdef USE_GRACKLE
static thread_local Eint g_grackle_rt_intermediate_step = FALSE;
#endif

void EnzoSetGrackleRTIntermediateStep([[maybe_unused]] Eint step) {
#ifdef USE_GRACKLE
  g_grackle_rt_intermediate_step = step;
#endif
}

Eint grid::GrackleWrapper() {
#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == FALSE)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("grid_GrackleWrapper");
  enzo_omp::ScopedProfile prof_grackle(enzo_omp::PROF_GRACKLE, 0);

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum, DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;

  const Eint rt_intermediate = g_grackle_rt_intermediate_step;
  double dt_cool = dtFixed;
#ifdef TRANSFER
  dt_cool = (rt_intermediate == TRUE) ? dtPhoton : dtFixed;
#endif

  /* Compute the size of the fields. */

  Eint i;
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  std::int32_t *g_grid_dimension, *g_grid_start, *g_grid_end;
  g_grid_dimension = new std::int32_t[GridRank];
  g_grid_start = new std::int32_t[GridRank];
  g_grid_end = new std::int32_t[GridRank];
  for (i = 0; i < GridRank; i++) {
    g_grid_dimension[i] = (std::int32_t)GridDimension[i];
    g_grid_start[i] = (std::int32_t)GridStartIndex[i];
    g_grid_end[i] = (std::int32_t)GridEndIndex[i];
  }

  /* Find fields: density, total energy, velocity1-3. */

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Find Multi-species fields. */

  DeNum = HINum = HIINum = HeINum = HeIINum = HeIIINum = HMNum = H2INum = H2IINum = DINum = DIINum =
      HDINum = 0;

  if (MultiSpecies)
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[DensNum];
  Real *velocity1 = BaryonField[Vel1Num];
  Real *velocity2 = BaryonField[Vel2Num];
  Real *velocity3 = BaryonField[Vel3Num];

  Real *volumetric_heating_rate = NULL;
  Real *specific_heating_rate = NULL;

  /* Compute the cooling time. */

  FLOAT a = 1.0, dadt;
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time + 0.5 * dt_cool, &a, &dadt);

    aUnits = 1.0 / (1.0 + InitialRedshift);
  } else if (RadiationFieldRedshift > -1) {
    a = 1.0 / (1.0 + RadiationFieldRedshift);
    aUnits = 1.0;
  }

  /* Update units. */

  code_units grackle_units;
  grackle_units.comoving_coordinates = (std::int32_t)ComovingCoordinates;
  grackle_units.density_units = (double)DensityUnits;
  grackle_units.length_units = (double)LengthUnits;
  grackle_units.time_units = (double)TimeUnits;
  grackle_units.velocity_units = (double)VelocityUnits;
  grackle_units.a_units = (double)aUnits;
  grackle_units.a_value = (double)a;

  /* Metal cooling codes. */

  Eint MetalNum = 0, SNColourNum = 0;
  Eint MetalFieldPresent = FALSE;

  // First see if there's a metal field (so we can conserve species in
  // the solver)
  MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields);
  SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields);
  MetalFieldPresent = (MetalNum != -1 || SNColourNum != -1);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    ENZO_FAIL("Metal cooling is on, but no metal field present.");
  }

  /* If both metal fields (Pop I/II and III) exist, create a field
     that contains their sum */

  Real *MetalPointer = NULL;
  Real *TotalMetals = NULL;

  const int inner_nt = enzo_omp::inner_threads();
  const bool par_inner = (inner_nt > 1 && size >= 8192);

  if (MetalNum != -1 && SNColourNum != -1) {
    TotalMetals = new Real[size];
    Real *m1 = BaryonField[MetalNum];
    Real *m2 = BaryonField[SNColourNum];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
    for (Eint idx = 0; idx < size; idx++)
      TotalMetals[idx] = m1[idx] + m2[idx];
    MetalPointer = TotalMetals;
  }  // ENDIF both metal types
  else {
    if (MetalNum != -1)
      MetalPointer = BaryonField[MetalNum];
    else if (SNColourNum != -1)
      MetalPointer = BaryonField[SNColourNum];
  }  // ENDELSE both metal types

  /*
    Cap the metal density at 90% of the gas density.
    This was historically in Enzo, then Grackle and was removed in
    Grackle PR #121 (https://github.com/grackle-project/grackle/pull/121)
  */
  if (MetalPointer != NULL) {
    Eint bad_metal_cell = -1;
    Real *dens_ptr = BaryonField[DensNum];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
    for (Eint idx = 0; idx < size; idx++) {
      if (MetalPointer[idx] > dens_ptr[idx]) {
#ifdef _OPENMP
#pragma omp critical(grackle_metal_err)
#endif
        {
          if (bad_metal_cell < 0 || idx < bad_metal_cell)
            bad_metal_cell = idx;
        }
      } else {
        MetalPointer[idx] = enzo::min(MetalPointer[idx], Real(0.9) * dens_ptr[idx]);
      }
    }
    if (bad_metal_cell >= 0) {
      ENZO_VFAIL("Metal density ({:e}) exceeds total density ({:e}) at cell {}!\n",
                 MetalPointer[bad_metal_cell], dens_ptr[bad_metal_cell], bad_metal_cell)
    }
  }

  Eint temp_thermal = FALSE;
  Real *thermal_energy;
  if (UseMHD) {
    iBx = FindField(Bfield1, FieldType, NumberOfBaryonFields);
    iBy = FindField(Bfield2, FieldType, NumberOfBaryonFields);
    iBz = FindField(Bfield3, FieldType, NumberOfBaryonFields);
  }

  if (HydroMethod == Zeus_Hydro) {
    thermal_energy = BaryonField[TENum];
  } else if (DualEnergyFormalism) {
    thermal_energy = BaryonField[GENum];
  } else {
    temp_thermal = TRUE;
    thermal_energy = new Real[size];
    for (i = 0; i < size; i++) {
      thermal_energy[i] = BaryonField[TENum][i] - 0.5 * enzo::pow(BaryonField[Vel1Num][i], 2.0);
      if (GridRank > 1)
        thermal_energy[i] -= 0.5 * enzo::pow(BaryonField[Vel2Num][i], 2.0);
      if (GridRank > 2)
        thermal_energy[i] -= 0.5 * enzo::pow(BaryonField[Vel3Num][i], 2.0);

      if (UseMHD) {
        thermal_energy[i] -=
            0.5 *
            (enzo::pow(BaryonField[iBx][i], 2.0) + enzo::pow(BaryonField[iBy][i], 2.0) +
             enzo::pow(BaryonField[iBz][i], 2.0)) /
            BaryonField[DensNum][i];
      }
    }  // for (int i = 0; i < size; i++)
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
  my_fields.HI_density = buf_HI.prepare(BaryonField[HINum], size);
  my_fields.HII_density = buf_HII.prepare(BaryonField[HIINum], size);
  my_fields.HeI_density = buf_HeI.prepare(BaryonField[HeINum], size);
  my_fields.HeII_density = buf_HeII.prepare(BaryonField[HeIINum], size);
  my_fields.HeIII_density = buf_HeIII.prepare(BaryonField[HeIIINum], size);
  my_fields.e_density = buf_e.prepare(BaryonField[DeNum], size);

  my_fields.HM_density = buf_HM.prepare(BaryonField[HMNum], size);
  my_fields.H2I_density = buf_H2I.prepare(BaryonField[H2INum], size);
  my_fields.H2II_density = buf_H2II.prepare(BaryonField[H2IINum], size);

  my_fields.DI_density = buf_DI.prepare(BaryonField[DINum], size);
  my_fields.DII_density = buf_DII.prepare(BaryonField[DIINum], size);
  my_fields.HDI_density = buf_HDI.prepare(BaryonField[HDINum], size);

  my_fields.metal_density = buf_metal.prepare(MetalPointer, size);

  my_fields.volumetric_heating_rate = buf_vol_heat.prepare(volumetric_heating_rate, size);
  my_fields.specific_heating_rate = buf_spec_heat.prepare(specific_heating_rate, size);

#ifdef TRANSFER
  /* Find RT fields */
  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, gammaNum, kphHMNum, kdissH2IINum;

  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* unit conversion from Enzo RT units to CGS */
  Real rtunits = erg_eV / TimeUnits;

  if (RadiativeTransfer) {
    my_fields.RT_HI_ionization_rate = buf_rt_hi.prepare(BaryonField[kphHINum], size);

    if (RadiativeTransferHydrogenOnly == FALSE) {
      my_fields.RT_HeI_ionization_rate = buf_rt_hei.prepare(BaryonField[kphHeINum], size);
      my_fields.RT_HeII_ionization_rate = buf_rt_heii.prepare(BaryonField[kphHeIINum], size);
    }

    if (MultiSpecies > 1)
      my_fields.RT_H2_dissociation_rate = buf_rt_h2.prepare(BaryonField[kdissH2INum], size);

    /* need to convert to CGS units */
    Real *gamma_ptr = BaryonField[gammaNum];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
    for (Eint idx = 0; idx < size; idx++)
      gamma_ptr[idx] *= rtunits;

    my_fields.RT_heating_rate = buf_rt_heat.prepare(BaryonField[gammaNum], size);
  }
#endif  // TRANSFER

  /* Call the chemistry solver using thread-safe local_solve_chemistry (with
     z-slab OpenMP decomposition on large grids when outer threads are idle). */

  chemistry_data my_chem = *grackle_data;
#ifdef TRANSFER
  my_chem.radiative_transfer_intermediate_step = static_cast<std::int32_t>(rt_intermediate);
#endif

  const Eint active_k = (GridRank == 3) ? (GridEndIndex[2] - GridStartIndex[2] + 1) : 1;
  Eint grackle_rc = SUCCESS;
  if (par_inner && GridRank == 3 && active_k >= 2 * inner_nt) {
#ifdef _OPENMP
#pragma omp parallel num_threads(inner_nt)
#endif
    {
      int tid = 0;
      int nthr = 1;
#ifdef _OPENMP
      tid = omp_get_thread_num();
      nthr = omp_get_num_threads();
#endif
      const Eint ks = GridStartIndex[2] + (active_k * tid) / nthr;
      const Eint ke = GridStartIndex[2] + (active_k * (tid + 1)) / nthr - 1;
      if (ks <= ke) {
        std::int32_t sub_start[3] = {g_grid_start[0], g_grid_start[1],
                                     static_cast<std::int32_t>(ks)};
        std::int32_t sub_end[3] = {g_grid_end[0], g_grid_end[1], static_cast<std::int32_t>(ke)};
        grackle_field_data sub_fields = my_fields;
        sub_fields.grid_start = sub_start;
        sub_fields.grid_end = sub_end;
        chemistry_data thr_chem = my_chem;
        code_units thr_units = grackle_units;
        if (local_solve_chemistry(&thr_chem, &grackle_rates, &thr_units, &sub_fields,
                                  (double)dt_cool) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          grackle_rc = FAIL;
        }
      }
    }
  } else {
    if (local_solve_chemistry(&my_chem, &grackle_rates, &grackle_units, &my_fields,
                              (double)dt_cool) == FAIL) {
      grackle_rc = FAIL;
    }
  }

  if (grackle_rc == FAIL) {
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

  /* Check for NaN in fields returned by Grackle */
  Eint nan_found = FALSE;
  Real *dens_chk = BaryonField[DensNum];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static) reduction(| : nan_found)
#endif
  for (Eint idx = 0; idx < size; idx++) {
    if (std::isnan(dens_chk[idx]) || std::isnan(thermal_energy[idx])) {
      nan_found = TRUE;
    }
  }
  if (nan_found) {
    ENZO_FAIL("NaN detected in baryon fields (density or energy) after Grackle solve_chemistry!");
  }

  if (HydroMethod != Zeus_Hydro) {
    Real *te_ptr = BaryonField[TENum];
    Real *v1_ptr = BaryonField[Vel1Num];
    Real *v2_ptr = (GridRank > 1) ? BaryonField[Vel2Num] : NULL;
    Real *v3_ptr = (GridRank > 2) ? BaryonField[Vel3Num] : NULL;
    Real *bx_ptr = UseMHD ? BaryonField[iBx] : NULL;
    Real *by_ptr = UseMHD ? BaryonField[iBy] : NULL;
    Real *bz_ptr = UseMHD ? BaryonField[iBz] : NULL;
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
    for (Eint idx = 0; idx < size; idx++) {
      Real v2 = v1_ptr[idx] * v1_ptr[idx];
      if (v2_ptr != NULL)
        v2 += v2_ptr[idx] * v2_ptr[idx];
      if (v3_ptr != NULL)
        v2 += v3_ptr[idx] * v3_ptr[idx];
      Real te = thermal_energy[idx] + Real(0.5) * v2;
      if (UseMHD) {
        te += Real(0.5) *
              (bx_ptr[idx] * bx_ptr[idx] + by_ptr[idx] * by_ptr[idx] + bz_ptr[idx] * bz_ptr[idx]) /
              dens_chk[idx];
      }
      te_ptr[idx] = te;
    }
  }  // if (HydroMethod != Zeus_Hydro)

  if (temp_thermal == TRUE) {
    delete[] thermal_energy;
  }

#ifdef TRANSFER
  if (RadiativeTransfer) {
    /* convert the RT units back to Enzo */
    const Real inv_rtunits = Real(1.0) / rtunits;
    Real *gamma_ptr = BaryonField[gammaNum];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
    for (Eint idx = 0; idx < size; idx++)
      gamma_ptr[idx] *= inv_rtunits;
  }
#endif /* TRANSFER */

  delete[] TotalMetals;
  delete[] g_grid_dimension;
  delete[] g_grid_start;
  delete[] g_grid_end;

  LCAPERF_STOP("grid_GrackleWrapper");

#endif
  return SUCCESS;
}
