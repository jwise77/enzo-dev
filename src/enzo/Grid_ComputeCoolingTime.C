/***********************************************************************
/
/  GRID CLASS (COMPUTE THE COOLING TIME FIELD)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:  Elizabeth Harper-Clark, August 2009
/              added in CoolingModel parameter
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

// Compute the cooling time

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "EnzoEOS.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

extern Eint RadiationFieldRecomputeMetalRates;

/* function prototypes */

Eint RadiationFieldCalculateRates(FLOAT Time);
Eint GadgetCoolingTime(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *cooltime,
                       Eint *in, Eint *jn, Eint *kn, Eint *iexpand, hydro_method *imethod,
                       Eint *idual, Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je,
                       Eint *ke, Real *dt, Real *aye, Real *fh, Real *utem, Real *uxyz, Real *uaye,
                       Real *urho, Real *utim, Real *gamma);

extern "C" void FORTRAN_NAME(cool_multi_time)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, Real *cooltime, Eint *coolonly, Eint *in, Eint *jn, Eint *kn,
    Eint *nratec, Eint *iexpand, hydro_method *imethod, Eint *idual, Eint *ispecies, Eint *imetal,
    Eint *imcool, Eint *idust, Eint *idim, Eint *is, Eint *js, Eint *ks, Eint *ie, Eint *je,
    Eint *ke, Eint *ih2co, Eint *ipiht, Eint *igammah, Real *dt, Real *aye, Real *redshift,
    Real *temstart, Real *temend, Real *utem, Real *uxyz, Real *uaye, Real *urho, Real *utim,
    Real *eta1, Real *eta2, Real *gamma, Real *z_solar, Real *ceHIa, Real *ceHeIa, Real *ceHeIIa,
    Real *ciHIa, Real *ciHeIa, Real *ciHeISa, Real *ciHeIIa, Real *reHIIa, Real *reHeII1a,
    Real *reHeII2a, Real *reHeIIIa, Real *brema, Real *compa, Real *gammaha, Real *comp_xraya,
    Real *comp_temp, Real *piHI, Real *piHeI, Real *piHeII, Real *HM, Real *H2I, Real *H2II,
    Real *DI, Real *DII, Real *HDI, Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha,
    Real *rotha, Real *rotla, Real *gpldl, Real *gphdl, Real *HDltea, Real *HDlowa, Real *gaHIa,
    Real *gaH2a, Real *gaHea, Real *gaHpa, Real *gaela, Real *gasgra, Real *metala, Eint *n_xe,
    Real *xe_start, Real *xe_end, Real *inutot, Eint *iradfield, Eint *nfreq, Eint *imetalregen,
    Eint *iradshield, Real *avgsighp, Real *avgsighep, Real *avgsighe2p, Eint *iradtrans,
    Real *photogamma, Eint *ih2optical, Eint *iciecool, Real *ciecoa, Eint *icmbTfloor,
    Eint *iClHeat, Real *clEleFra, Eint *clGridRank, Eint *clGridDim, Real *clPar1, Real *clPar2,
    Real *clPar3, Real *clPar4, Real *clPar5, Eint *clDataSize, Real *clCooling, Real *clHeating);

extern "C" void FORTRAN_NAME(cool_time)(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w,
                                        Real *cooltime, Eint *in, Eint *jn, Eint *kn, Eint *nratec,
                                        Eint *iexpand, hydro_method *imethod, Eint *idual,
                                        Eint *idim, Eint *igammah, Eint *is, Eint *js, Eint *ks,
                                        Eint *ie, Eint *je, Eint *ke, Real *dt, Real *aye,
                                        Real *temstart, Real *temend, Real *fh, Real *utem,
                                        Real *urho, Real *eta1, Real *eta2, Real *gamma,
                                        Real *coola, Real *gammaha, Real *mu);

Eint grid::ComputeCoolingTime(Real *cooling_time, Eint CoolingTimeOnly) {
  /* Return if this doesn't concern us. */

  if (RadiativeCooling == 0)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum, DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;

  /* Compute the size of the fields. */

  Eint i;
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find fields: density, total energy, velocity1-3, magnetic fields. */

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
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

  /* Find photo-ionization fields */

  Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  Eint gammaNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[DensNum];
  Real *totalenergy = BaryonField[TENum];
  Real *gasenergy = BaryonField[GENum];
  Real *velocity1 = BaryonField[Vel1Num];
  Real *velocity2 = BaryonField[Vel2Num];
  Real *velocity3 = BaryonField[Vel3Num];

#ifdef USE_GRACKLE
  Real *volumetric_heating_rate = NULL;
  Real *specific_heating_rate = NULL;
#endif

  /* Compute the cooling time. */

  FLOAT a = 1.0, dadt;
  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
       aUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt);

    aUnits = 1.0 / (1.0 + InitialRedshift);
  }
  Real afloat = Real(a);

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
    if (debug)
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
    MetalCooling = FALSE;
    MetalNum = 0;
  }

  /* If both metal fields (Pop I/II and III) exist, create a field
     that contains their sum */

  Real *MetalPointer = NULL;
  Real *TotalMetals = NULL;

  if (MetalNum != -1 && SNColourNum != -1) {
    TotalMetals = new Real[size];
    for (i = 0; i < size; i++)
      TotalMetals[i] = BaryonField[MetalNum][i] + BaryonField[SNColourNum][i];
    MetalPointer = TotalMetals;
  }  // ENDIF both metal types
  else {
    if (MetalNum != -1)
      MetalPointer = BaryonField[MetalNum];
    else if (SNColourNum != -1)
      MetalPointer = BaryonField[SNColourNum];
  }  // ENDELSE both metal types

#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == TRUE) {
    std::int32_t *g_grid_dimension, *g_grid_start, *g_grid_end;
    g_grid_dimension = new std::int32_t[GridRank];
    g_grid_start = new std::int32_t[GridRank];
    g_grid_end = new std::int32_t[GridRank];
    for (i = 0; i < GridRank; i++) {
      g_grid_dimension[i] = (std::int32_t)GridDimension[i];
      g_grid_start[i] = 0;
      g_grid_end[i] = (std::int32_t)GridDimension[i] - 1;
    }

    /* Update units. */

    code_units grackle_units;
    grackle_units.comoving_coordinates = (std::int32_t)ComovingCoordinates;
    grackle_units.density_units = (double)DensityUnits;
    grackle_units.length_units = (double)LengthUnits;
    grackle_units.time_units = (double)TimeUnits;
    grackle_units.velocity_units = (double)VelocityUnits;
    grackle_units.a_units = (double)aUnits;
    grackle_units.a_value =
        ComovingCoordinates
            ? (double)a
            : ((RadiationFieldRedshift > -1) ? 1.0 / (1.0 + (double)RadiationFieldRedshift) : 1.0);

    Eint temp_thermal = FALSE;
    Real *thermal_energy;

    if (HydroMethod == Zeus_Hydro) {
      thermal_energy = BaryonField[TENum];
    } else if (DualEnergyFormalism) {
      thermal_energy = BaryonField[GENum];
    } else {
      temp_thermal = TRUE;
      thermal_energy = new Real[size];
      const bool is_mhd = enzo::eos::is_mhd_active();
      for (i = 0; i < size; i++) {
        thermal_energy[i] = BaryonField[TENum][i] - 0.5 * enzo::pow(BaryonField[Vel1Num][i], 2.0);
        if (GridRank > 1)
          thermal_energy[i] -= 0.5 * enzo::pow(BaryonField[Vel2Num][i], 2.0);
        if (GridRank > 2)
          thermal_energy[i] -= 0.5 * enzo::pow(BaryonField[Vel3Num][i], 2.0);

        if (is_mhd) {
          thermal_energy[i] -=
              enzo::eos::magnetic_specific(BaryonField[DensNum][i], BaryonField[B1Num][i],
                                           BaryonField[B2Num][i], BaryonField[B3Num][i], true);
        }
      }  // for (int i = 0; i < size; i++)
    }

    /* set up the my_fields */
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
    GrackleFieldBuffer buf_cool_time;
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
      for (i = 0; i < size; i++)
        BaryonField[gammaNum][i] *= rtunits;

      my_fields.RT_heating_rate = buf_rt_heat.prepare(BaryonField[gammaNum], size);
    }
#endif  // TRANSFER

    gr_float *cool_time_ptr = buf_cool_time.prepare(cooling_time, size, false);

    if (calculate_cooling_time(&grackle_units, &my_fields, cool_time_ptr) == FAIL) {
      ENZO_FAIL("Error in Grackle calculate_cooling_time.\n");
    }
    buf_cool_time.copy_back();

    for (i = 0; i < size; i++) {
      cooling_time[i] = fabs(cooling_time[i]);
    }

    if (temp_thermal == TRUE) {
      delete[] thermal_energy;
    }

#ifdef TRANSFER
    if (RadiativeTransfer) {
      /* convert the RT units back to Enzo */
      for (i = 0; i < size; i++)
        BaryonField[gammaNum][i] /= rtunits;
    }
#endif  // TRANSFER

    delete[] TotalMetals;
    delete[] g_grid_dimension;
    delete[] g_grid_start;
    delete[] g_grid_end;

    return SUCCESS;
  }
#endif  // USE_GRACKLE

  /* Strip magnetic energy from totalenergy for native MHD cooling time */

  Real *mhd_totalenergy = NULL;
  if (enzo::eos::is_mhd_active() && !enzo::eos::is_zeus_hydro()) {
    mhd_totalenergy = new Real[size];
    for (Eint n = 0; n < size; n++) {
      mhd_totalenergy[n] =
          BaryonField[TENum][n] -
          enzo::eos::magnetic_specific(BaryonField[DensNum][n], BaryonField[B1Num][n],
                                       BaryonField[B2Num][n], BaryonField[B3Num][n], true);
    }
    totalenergy = mhd_totalenergy;
  }

  /* Calculate the rates due to the radiation field. */

  if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
    ENZO_FAIL("Error in RadiationFieldCalculateRates.\n");
  }

  /* Set up information for rates which depend on the radiation field. 
     Precompute factors for self shielding (this is the cross section * dx). */

  Real HIShieldFactor =
      RadiationData.HIAveragePhotoHeatingCrossSection * double(LengthUnits) * CellWidth[0][0];
  Real HeIShieldFactor =
      RadiationData.HeIAveragePhotoHeatingCrossSection * double(LengthUnits) * CellWidth[0][0];
  Real HeIIShieldFactor =
      RadiationData.HeIIAveragePhotoHeatingCrossSection * double(LengthUnits) * CellWidth[0][0];

  /* Calculate start and end indices for cooling time calculations and feed 
     them into the appropriate routine(s).  Unlike many other quantities, we
     want to actually calculate the cooling time for the ghost zones.  This is 
     important for grid refinement when refining by local cooling time, because 
     Enzo flags a buffer region of grid cells around those cells that meet the
     various refinement criteria.  Ghost zones need to be examined for refinement
     criteria so this is done correctly, and thus cooling time needs to be calculated
     in the ghost zones.  Note that we calculate these numbers as unique variables 
     and feed them into the various routines for clarity!  */

  Eint GridStartIndexX, GridStartIndexY, GridStartIndexZ, GridEndIndexX, GridEndIndexY,
      GridEndIndexZ;

  GridStartIndexX = 0;
  GridStartIndexY = 0;
  GridStartIndexZ = 0;

  GridEndIndexX = GridDimension[0] - 1;
  GridEndIndexY = GridDimension[1] - 1;
  GridEndIndexZ = GridDimension[2] - 1;

  /* Call the appropriate FORTRAN routine to do the work. */

  if (MultiSpecies) {
    // printf("Grid_ComputeCoolingTime.C, integer arguments to cool_multi_time:\n");
    // printf("  in =%" ISYM"\n",GridDimension[0]);
    // printf("  jn =%" ISYM"\n",GridDimension[1]);
    // printf("  kn =%" ISYM"\n",GridDimension[2]);
    // printf("  nratec =%" ISYM"\n",CoolData.NumberOfTemperatureBins);
    // printf("  iexpand =%" ISYM"\n",ComovingCoordinates);
    // printf("  imethod =%" ISYM"\n",HydroMethod);
    // printf("  idual =%" ISYM"\n",DualEnergyFormalism);
    // printf("  ispecies =%" ISYM"\n",MultiSpecies);
    // printf("  imetal =%" ISYM"\n",MetalFieldPresent);
    // printf("  imcool =%" ISYM"\n",MetalCooling);
    // printf("  idust =%" ISYM"\n",H2FormationOnDust);
    // printf("  idim =%" ISYM"\n",GridRank);
    // printf("  is =%" ISYM"\n",GridStartIndex[0]);
    // printf("  js =%" ISYM"\n",GridStartIndex[1]);
    // printf("  ks =%" ISYM"\n",GridStartIndex[2]);
    // printf("  ie =%" ISYM"\n",GridEndIndex[0]);
    // printf("  je =%" ISYM"\n",GridEndIndex[1]);
    // printf("  ke =%" ISYM"\n",GridEndIndex[2]);
    // printf("  ih2co =%" ISYM"\n",CoolData.ih2co);
    // printf("  ipiht =%" ISYM"\n",CoolData.ipiht);
    // printf("  igammah =%" ISYM"\n",PhotoelectricHeating);
    // printf("  n_xe =%" ISYM"\n",CoolData.NumberOfElectronFracBins);
    // printf("  iradfield =%" ISYM"\n",RadiationFieldType);
    // printf("  nfreq =%" ISYM"\n",RadiationData.NumberOfFrequencyBins);
    // printf("  imetalregen =%" ISYM"\n",RadiationFieldRecomputeMetalRates);
    // printf("  iradshield =%" ISYM"\n",RadiationData.RadiationShield);
    // printf("  iradtrans =%" ISYM"\n",RadiativeTransfer);
    // printf("  ih2optical =%" ISYM"\n",H2OpticalDepthApproximation);
    // printf("  iciecool =%" ISYM"\n",CIECooling);
    // printf("  icmbTfloor =%" ISYM"\n",CloudyCoolingData.CMBTemperatureFloor);
    // printf("  iClHeat =%" ISYM"\n",CloudyCoolingData.IncludeCloudyHeating);
    // printf("  clGridRank =%" ISYM"\n",CloudyCoolingData.CloudyCoolingGridRank);
    // printf("  clGridDim =%" ISYM", %" ISYM", %" ISYM", %" ISYM", %" ISYM"\n",
    // 	   CloudyCoolingData.CloudyCoolingGridDimension[0],
    // 	   CloudyCoolingData.CloudyCoolingGridDimension[1],
    // 	   CloudyCoolingData.CloudyCoolingGridDimension[2],
    // 	   CloudyCoolingData.CloudyCoolingGridDimension[3],
    // 	   CloudyCoolingData.CloudyCoolingGridDimension[4]);
    // printf("  clDataSize =%" ISYM"\n\n",CloudyCoolingData.CloudyDataSize);

    FORTRAN_NAME(cool_multi_time)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, BaryonField[DeNum],
        BaryonField[HINum], BaryonField[HIINum], BaryonField[HeINum], BaryonField[HeIINum],
        BaryonField[HeIIINum], cooling_time, &CoolingTimeOnly, GridDimension, GridDimension + 1,
        GridDimension + 2, &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &MultiSpecies, &MetalFieldPresent, &MetalCooling, &H2FormationOnDust,
        &GridRank, &GridStartIndexX, &GridStartIndexY, &GridStartIndexZ, &GridEndIndexX,
        &GridEndIndexY, &GridEndIndexZ, &CoolData.ih2co, &CoolData.ipiht, &PhotoelectricHeating,
        &dtFixed, &afloat, &RadiationFieldRedshift, &CoolData.TemperatureStart,
        &CoolData.TemperatureEnd, &TemperatureUnits, &LengthUnits, &aUnits, &DensityUnits,
        &TimeUnits, &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma,
        &CoolData.SolarMetalFractionByMass, CoolData.ceHI, CoolData.ceHeI, CoolData.ceHeII,
        CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS, CoolData.ciHeII, CoolData.reHII,
        CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII, CoolData.brem, &CoolData.comp,
        &CoolData.gammah, &CoolData.comp_xray, &CoolData.temp_xray, &CoolData.piHI, &CoolData.piHeI,
        &CoolData.piHeII, BaryonField[HMNum], BaryonField[H2INum], BaryonField[H2IINum],
        BaryonField[DINum], BaryonField[DIINum], BaryonField[HDINum], MetalPointer, CoolData.hyd01k,
        CoolData.h2k01, CoolData.vibh, CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit,
        CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow, CoolData.GAHI, CoolData.GAH2,
        CoolData.GAHe, CoolData.GAHp, CoolData.GAel, CoolData.gas_grain, CoolData.metals,
        &CoolData.NumberOfElectronFracBins, &CoolData.ElectronFracStart, &CoolData.ElectronFracEnd,
        RadiationData.Spectrum[0], &RadiationFieldType, &RadiationData.NumberOfFrequencyBins,
        &RadiationFieldRecomputeMetalRates, &RadiationData.RadiationShield, &HIShieldFactor,
        &HeIShieldFactor, &HeIIShieldFactor, &RadiativeTransfer, BaryonField[gammaNum],
        &H2OpticalDepthApproximation, &CIECooling, CoolData.cieco,
        &CloudyCoolingData.CMBTemperatureFloor, &CloudyCoolingData.IncludeCloudyHeating,
        &CloudyCoolingData.CloudyElectronFractionFactor, &CloudyCoolingData.CloudyCoolingGridRank,
        CloudyCoolingData.CloudyCoolingGridDimension,
        CloudyCoolingData.CloudyCoolingGridParameters[0],
        CloudyCoolingData.CloudyCoolingGridParameters[1],
        CloudyCoolingData.CloudyCoolingGridParameters[2],
        CloudyCoolingData.CloudyCoolingGridParameters[3],
        CloudyCoolingData.CloudyCoolingGridParameters[4], &CloudyCoolingData.CloudyDataSize,
        CloudyCoolingData.CloudyCooling, CloudyCoolingData.CloudyHeating);
  } else if (GadgetEquilibriumCooling == 1) {
    Eint result = GadgetCoolingTime(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, cooling_time,
        GridDimension, GridDimension + 1, GridDimension + 2, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &GridRank, &GridStartIndexX, &GridStartIndexY, &GridStartIndexZ,
        &GridEndIndexX, &GridEndIndexY, &GridEndIndexZ, &dtFixed, &afloat,
        &CoolData.HydrogenFractionByMass, &TemperatureUnits, &LengthUnits, &aUnits, &DensityUnits,
        &TimeUnits, &Gamma);
    if (result == FAIL) {
      ENZO_FAIL("Error in GadgetCoolingTime.  Exiting.");
    }
  } else {  // if not multispecies or Gadget cooling, must be generic cooling.
    FORTRAN_NAME(cool_time)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, cooling_time,
        GridDimension, GridDimension + 1, GridDimension + 2, &CoolData.NumberOfTemperatureBins,
        &ComovingCoordinates, &HydroMethod, &DualEnergyFormalism, &GridRank, &PhotoelectricHeating,
        &GridStartIndexX, &GridStartIndexY, &GridStartIndexZ, &GridEndIndexX, &GridEndIndexY,
        &GridEndIndexZ, &dtFixed, &afloat, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
        &CoolData.HydrogenFractionByMass, &TemperatureUnits, &DensityUnits,
        &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma, CoolData.EquilibriumRate,
        &CoolData.gammah, &Mu);
  }

  delete[] mhd_totalenergy;
  delete[] TotalMetals;

  return SUCCESS;
}
