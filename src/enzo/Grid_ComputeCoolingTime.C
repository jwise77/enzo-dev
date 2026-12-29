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
#include "EnzoHydroConfig.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "cooling/PhotoelectricHeating.h"
#include "cooling/RateCoolTypes.h"
#include "star/IndividualStarParams.h"

/* This parameter controls whether the cooling function recomputes
   the metal cooling rates.  It is reset by RadiationFieldUpdate. */

extern int RadiationFieldRecomputeMetalRates;

/* function prototypes */

int RadiationFieldCalculateRates(FLOAT Time);
int GadgetCoolingTime(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *cooltime,
                      int *in, int *jn, int *kn, int *iexpand, hydro_method *imethod, int *idual,
                      int *idim, int *is, int *js, int *ks, int *ie, int *je, int *ke, Real *dt,
                      Real *aye, Real *fh, Real *utem, Real *uxyz, Real *uaye, Real *urho,
                      Real *utim, Real *gamma);

extern "C" void FORTRAN_NAME(cool_multi_time)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, Real *cooltime, int *coolonly, int *in, int *jn, int *kn, int *nratec,
    int *iexpand, hydro_method *imethod, int *idual, int *ispecies, int *imetal, int *imcool,
    int *idust, int *idim, int *is, int *js, int *ks, int *ie, int *je, int *ke, int *ih2co,
    int *ipiht, int *igammah, Real *dt, Real *aye, Real *redshift, Real *temstart, Real *temend,
    Real *utem, Real *uxyz, Real *uaye, Real *urho, Real *utim, Real *eta1, Real *eta2, Real *gamma,
    Real *z_solar, Real *ceHIa, Real *ceHeIa, Real *ceHeIIa, Real *ciHIa, Real *ciHeIa,
    Real *ciHeISa, Real *ciHeIIa, Real *reHIIa, Real *reHeII1a, Real *reHeII2a, Real *reHeIIIa,
    Real *brema, Real *compa, Real *gammaha, Real *comp_xraya, Real *comp_temp, Real *piHI,
    Real *piHeI, Real *piHeII, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI,
    Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla, Real *gpldl,
    Real *gphdl, Real *HDltea, Real *HDlowa, Real *gaHIa, Real *gaH2a, Real *gaHea, Real *gaHpa,
    Real *gaela, Real *gasgra, Real *metala, int *n_xe, Real *xe_start, Real *xe_end, Real *inutot,
    int *iradfield, int *nfreq, int *imetalregen, int *iradshield, Real *avgsighp, Real *avgsighep,
    Real *avgsighe2p, int *iradtrans, Real *photogamma, int *ih2optical, int *iciecool,
    Real *ciecoa, int *icmbTfloor, int *iClHeat, Real *clEleFra, int *clGridRank, int *clGridDim,
    Real *clPar1, Real *clPar2, Real *clPar3, Real *clPar4, Real *clPar5, int *clDataSize,
    Real *clCooling, Real *clHeating);

extern "C" void FORTRAN_NAME(cool_time)(Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w,
                                        Real *cooltime, int *in, int *jn, int *kn, int *nratec,
                                        int *iexpand, hydro_method *imethod, int *idual, int *idim,
                                        int *igammah, int *is, int *js, int *ks, int *ie, int *je,
                                        int *ke, Real *dt, Real *aye, Real *temstart, Real *temend,
                                        Real *fh, Real *utem, Real *urho, Real *eta1, Real *eta2,
                                        Real *gamma, Real *coola, Real *gammaha, Real *mu);

// Purpose:
//   Computes per-cell radiative cooling time t_cool = e / |de/dt| [code time] across the
//   entire GridDimension (including ghost zones) so AMR refinement flagging can inspect
//   buffer regions surrounding rapidly cooling cells.
//
// Physics & Discretization:
//   Supports single-source C++/GPU MultiSpecies (run_cool_multi_time), Grackle
//   (local_calculate_cooling_time), Gadget equilibrium cooling, and legacy Fortran
//   cool_multi_time / cool_time. When CoolingTimeOnly == TRUE, net-heating cells on the
//   Grackle path are mapped to huge_number rather than |t_cool|. Radiation rates and
//   self-shielding factors (sigma * dx_cgs) are evaluated at Time + 0.5 * dtFixed.
//
// Algorithm Steps:
//   Step 1: Build cooling PhysicsContext and dispatch single-source MultiSpecies before any
//           host residency request to keep device-resident baryon slabs on GPU.
//   Step 2: Acquire host kReadOnly residency and combine Metallicity + SNColour via scratch.
//   Step 3: Under Grackle, extract thermal energy, convert volumetric PE and RT heating
//           rates to CGS scratch buffers, and call local_calculate_cooling_time.
//   Step 4: For legacy native cooling, strip magnetic energy from TotalEnergy and update
//           radiation-field rates plus H/He self-shielding column factors.
//   Step 5: Call cool_multi_time, GadgetCoolingTime, or cool_time over all cells.
//
// Residency & Invariants:
//   Preserves kBaryons kReadOnly via ScratchScope buffers for derived thermal energy,
//   total metallicity, volumetric PE heating, and CGS RT heating. Grackle sets
//   cooling_time = 0 for non-positive density cells.
int grid::ComputeCoolingTime(Real *cooling_time, int CoolingTimeOnly) {
  /* Return if this doesn't concern us. */

  if (RadiativeCooling == 0)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Step 1: Build cooling context and check single-source path prior to host guards.
  auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling());
  enzo::ScratchScope scratch;
  const int size = ctx.size;

  /* Check GPU/CPU single-source MultiSpecies path BEFORE touching host residency
     so device-resident baryon slabs never trigger a spurious D2H bounce. */
  const bool want_ss_cool = (MultiSpecies != 0) &&
#ifdef USE_GRACKLE
                            (grackle_data == NULL || grackle_data->use_grackle != TRUE) &&
#endif
                            !enzo::cooling::ForceLegacyFortranCooling() &&
                            (MetalCooling != CEN_METAL_COOLING);
  const bool on_dev = enzo::target::gpu_active();
  if (want_ss_cool && BaryonSlab_ != NULL && BaryonFieldStride_ > 0) {
    if (on_dev) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    } else {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    int MetalFieldPresent = ctx.colours.has_metals() ? TRUE : FALSE;
    int eff_mcool = MetalCooling;
    if (eff_mcool && MetalFieldPresent == FALSE) {
      if (debug)
        enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
      eff_mcool = FALSE;
    }
    if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
      ENZO_FAIL("Error in RadiationFieldCalculateRates.\n");
    }
    // Precompute cell H/He self-shielding column factors (sigma * dx_cgs).
    Real HIShieldFactor = RadiationData.HIAveragePhotoHeatingCrossSection *
                          double(ctx.units.LengthUnits) * CellWidth[0][0];
    Real HeIShieldFactor = RadiationData.HeIAveragePhotoHeatingCrossSection *
                           double(ctx.units.LengthUnits) * CellWidth[0][0];
    Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoHeatingCrossSection *
                            double(ctx.units.LengthUnits) * CellWidth[0][0];
    // Pack hydro, MHD, species, colour, RT, and PE heating slots for RateCoolKernels.
    const int addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = ctx.hydro.Dens;
    fidx.te = ctx.hydro.TE;
    fidx.ge = DualEnergyFormalism ? ctx.hydro.GE : -1;
    fidx.vel1 = ctx.hydro.Vel1;
    fidx.vel2 = (GridRank > 1) ? ctx.hydro.Vel2 : -1;
    fidx.vel3 = (GridRank > 2) ? ctx.hydro.Vel3 : -1;
    fidx.b1 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B1 : -1;
    fidx.b2 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B2 : -1;
    fidx.b3 = enzo::hydro::is_mhd(HydroMethod) ? ctx.mhd.B3 : -1;
    fidx.de = ctx.species.De;
    fidx.hi = ctx.species.HI;
    fidx.hii = ctx.species.HII;
    fidx.hei = ctx.species.HeI;
    fidx.heii = ctx.species.HeII;
    fidx.heiii = ctx.species.HeIII;
    fidx.hm = (MultiSpecies > 1) ? ctx.species.HM : -1;
    fidx.h2i = (MultiSpecies > 1) ? ctx.species.H2I : -1;
    fidx.h2ii = (MultiSpecies > 1) ? ctx.species.H2II : -1;
    fidx.di = (MultiSpecies > 2) ? ctx.species.DI : -1;
    fidx.dii = (MultiSpecies > 2) ? ctx.species.DII : -1;
    fidx.hdi = (MultiSpecies > 2) ? ctx.species.HDI : -1;
    fidx.metal = (ctx.colours.Metal != -1) ? ctx.colours.Metal : -1;
    fidx.sn_colour = (ctx.colours.SNColour != -1) ? ctx.colours.SNColour : -1;
    fidx.photogamma = addRT ? ctx.rt.gamma : -1;
    fidx.pe_heating =
        (enzo::star::GlobalIndividualStarParams().fuv_heating != 0) ? ctx.rt.peHeating : -1;
    enzo::cooling::populate_coupled_dust_field_idx(FieldType, NumberOfBaryonFields, fidx);

    // Cover full GridDimension including ghost zones so refinement flagging sees buffers.
    const int ct_start[3] = {0, 0, 0};
    const int ct_end[3] = {GridDimension[0] - 1, GridDimension[1] - 1, GridDimension[2] - 1};
    const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
        GridDimension, ct_start, ct_end, GridRank, dtFixed, static_cast<Real>(CellWidth[0][0]),
        ctx.units.afloat(), ctx.units.aUnits, ctx.units.DensityUnits, ctx.units.LengthUnits,
        ctx.units.TemperatureUnits, ctx.units.TimeUnits, MultiSpecies, MetalFieldPresent, eff_mcool,
        H2FormationOnDust, DualEnergyFormalism, static_cast<int>(HydroMethod),
        enzo::hydro::is_mhd(HydroMethod), addRT, 0, 0, HIShieldFactor, HeIShieldFactor,
        HeIIShieldFactor, RadiativeCoolingModel);

    const Real *slab = on_dev ? this->GetDeviceBaryonSlab() : BaryonSlab_;
    return enzo::cooling::run_cool_multi_time(slab, static_cast<std::size_t>(BaryonFieldStride_),
                                              cooling_time, fidx, rcp, CoolingTimeOnly, on_dev);
  }

  // Step 2: Acquire host read-only residency and assemble combined metallicity field.
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[ctx.hydro.Dens];
  Real *totalenergy = BaryonField[ctx.hydro.TE];
  Real *gasenergy = BaryonField[ctx.hydro.GE];
  Real *velocity1 = BaryonField[ctx.hydro.Vel1];
  Real *velocity2 = BaryonField[ctx.hydro.Vel2];
  Real *velocity3 = BaryonField[ctx.hydro.Vel3];

#ifdef USE_GRACKLE
  Real *volumetric_heating_rate = NULL;
  Real *specific_heating_rate = NULL;
#endif

  Real afloat = ctx.units.afloat();

  /* Metal cooling codes. */

  int MetalFieldPresent = FALSE;
  Real *MetalPointer = this->ResolveTotalMetalField(size, ctx.colours, scratch, MetalFieldPresent);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    if (debug)
      enzo::print(stderr, "Warning: No metal field found.  Turning OFF MetalCooling.\n");
    MetalCooling = FALSE;
  }

#ifdef USE_GRACKLE
  // Step 3: Grackle cooling-time path with CGS scratch buffers for heating rates.
  if (grackle_data != NULL && grackle_data->use_grackle == TRUE) {
    bool has_zero_density_cell = false;
    for (int i = 0; i < size; i++) {
      if (!(density[i] > Real(0.0))) {
        has_zero_density_cell = true;
        break;
      }
    }
    int g_grid_start[MAX_DIMENSION] = {0, 0, 0};
    int g_grid_end[MAX_DIMENSION] = {0, 0, 0};
    for (int i = 0; i < GridRank; i++) {
      g_grid_start[i] = has_zero_density_cell ? GridStartIndex[i] : 0;
      g_grid_end[i] = has_zero_density_cell ? GridEndIndex[i] : (GridDimension[i] - 1);
    }
    if (has_zero_density_cell) {
      for (int i = 0; i < size; i++) {
        cooling_time[i] = Real(0.0);
      }
    }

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

    Real *thermal_energy = NULL;

    if (HydroMethod == Zeus_Hydro) {
      thermal_energy = BaryonField[ctx.hydro.TE];
    } else if (DualEnergyFormalism) {
      thermal_energy = BaryonField[ctx.hydro.GE];
    } else {
      thermal_energy = scratch.alloc<Real>(static_cast<std::size_t>(size));
      const bool is_mhd = ctx.mhd.active;
      for (int i = 0; i < size; i++) {
        const Real vy = (GridRank > 1) ? BaryonField[ctx.hydro.Vel2][i] : Real(0);
        const Real vz = (GridRank > 2) ? BaryonField[ctx.hydro.Vel3][i] : Real(0);
        const Real bx = is_mhd ? BaryonField[ctx.mhd.B1][i] : Real(0);
        const Real by = is_mhd ? BaryonField[ctx.mhd.B2][i] : Real(0);
        const Real bz = is_mhd ? BaryonField[ctx.mhd.B3][i] : Real(0);
        thermal_energy[i] = enzo::eos::extract_internal_energy(
            BaryonField[ctx.hydro.TE][i], Real(0), BaryonField[ctx.hydro.Dens][i],
            BaryonField[ctx.hydro.Vel1][i], vy, vz, bx, by, bz, false, is_mhd, false);
      }
    }

    /* set up the my_fields */
    grackle_field_data my_fields;

    my_fields.grid_rank = GridRank;
    my_fields.grid_dimension = GridDimension;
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

    my_fields.HI_density =
        buf_HI.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HI] : NULL, size);
    my_fields.HII_density =
        buf_HII.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HII] : NULL, size);
    my_fields.HeI_density =
        buf_HeI.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HeI] : NULL, size);
    my_fields.HeII_density =
        buf_HeII.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HeII] : NULL, size);
    my_fields.HeIII_density =
        buf_HeIII.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HeIII] : NULL, size);
    my_fields.e_density =
        buf_e.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.De] : NULL, size);

    my_fields.HM_density =
        buf_HM.prepare((MultiSpecies > 1) ? BaryonField[ctx.species.HM] : NULL, size);
    my_fields.H2I_density =
        buf_H2I.prepare((MultiSpecies > 1) ? BaryonField[ctx.species.H2I] : NULL, size);
    my_fields.H2II_density =
        buf_H2II.prepare((MultiSpecies > 1) ? BaryonField[ctx.species.H2II] : NULL, size);

    my_fields.DI_density =
        buf_DI.prepare((MultiSpecies > 2) ? BaryonField[ctx.species.DI] : NULL, size);
    my_fields.DII_density =
        buf_DII.prepare((MultiSpecies > 2) ? BaryonField[ctx.species.DII] : NULL, size);
    my_fields.HDI_density =
        buf_HDI.prepare((MultiSpecies > 2) ? BaryonField[ctx.species.HDI] : NULL, size);

    my_fields.metal_density = buf_metal.prepare(MetalPointer, size);

    // Convert code volumetric PE heating rate into CGS [erg s^-1 cm^-3] via scratch buffer.
    const bool want_pe_vheat =
        (enzo::star::GlobalIndividualStarParams().fuv_heating != 0 && ctx.rt.peHeating >= 0);
    if (want_pe_vheat) {
      const Real pe_conv = static_cast<Real>(enzo::pe::VolumetricHeatingCodeToCgs(
          static_cast<double>(ctx.units.DensityUnits), static_cast<double>(ctx.units.VelocityUnits),
          static_cast<double>(ctx.units.TimeUnits)));
      volumetric_heating_rate = scratch.alloc<Real>(static_cast<std::size_t>(size));
      const Real *pe_src = BaryonField[ctx.rt.peHeating];
      for (int i = 0; i < size; ++i) {
        volumetric_heating_rate[i] = pe_src[i] * pe_conv;
      }
    }

    my_fields.volumetric_heating_rate = buf_vol_heat.prepare(volumetric_heating_rate, size);
    my_fields.specific_heating_rate = buf_spec_heat.prepare(specific_heating_rate, size);

#ifdef TRANSFER

    /* unit conversion from Enzo RT units to CGS */
    Real rtunits = erg_eV / ctx.units.TimeUnits;

    const bool add_rt = (RadiativeTransfer != 0) || (RadiativeTransferFLD != 0);
    if (add_rt) {
      my_fields.RT_HI_ionization_rate =
          buf_rt_hi.prepare((ctx.rt.kphHI >= 0) ? BaryonField[ctx.rt.kphHI] : NULL, size);

      if (RadiativeTransferHydrogenOnly == FALSE) {
        my_fields.RT_HeI_ionization_rate =
            buf_rt_hei.prepare((ctx.rt.kphHeI >= 0) ? BaryonField[ctx.rt.kphHeI] : NULL, size);
        my_fields.RT_HeII_ionization_rate =
            buf_rt_heii.prepare((ctx.rt.kphHeII >= 0) ? BaryonField[ctx.rt.kphHeII] : NULL, size);
      }

      if (MultiSpecies > 1)
        my_fields.RT_H2_dissociation_rate =
            buf_rt_h2.prepare((ctx.rt.kdissH2I >= 0) ? BaryonField[ctx.rt.kdissH2I] : NULL, size);

      /* Convert RT heating rate to CGS in a scratch buffer (preserving kReadOnly residency). */
      if (ctx.rt.gamma >= 0) {
        Real *rt_heat_cgs = scratch.alloc<Real>(static_cast<std::size_t>(size));
        for (int i = 0; i < size; i++)
          rt_heat_cgs[i] = BaryonField[ctx.rt.gamma][i] * rtunits;

        my_fields.RT_heating_rate = buf_rt_heat.prepare(rt_heat_cgs, size);
      }
    }
#endif  // TRANSFER

    gr_float *cool_time_ptr = buf_cool_time.prepare(cooling_time, size, false);

    chemistry_data my_chem = *grackle_data;
    if (want_pe_vheat) {
      my_chem.use_volumetric_heating_rate = 1;
      my_chem.photoelectric_heating = 0;
    }
    if (local_calculate_cooling_time(&my_chem, &grackle_rates, &grackle_units, &my_fields,
                                     cool_time_ptr) == FAIL) {
      ENZO_FAIL("Error in Grackle local_calculate_cooling_time.\n");
    }
    buf_cool_time.copy_back();

    for (int i = 0; i < size; i++) {
      if (!(density[i] > Real(0.0))) {
        cooling_time[i] = Real(0.0);
      } else if (CoolingTimeOnly == TRUE) {
        cooling_time[i] = (cooling_time[i] < Real(0)) ? -cooling_time[i] : huge_number;
      } else {
        cooling_time[i] = enzo::abs(cooling_time[i]);
      }
    }

    return SUCCESS;
  }
#endif  // USE_GRACKLE

  // Step 4: Strip magnetic energy for legacy native cooling and update radiation rates.
  totalenergy = this->PrepareMHDStrippedTotalEnergy(size, ctx.hydro, ctx.mhd, scratch);

  /* Calculate the rates due to the radiation field. */

  if (RadiationFieldCalculateRates(Time + 0.5 * dtFixed) == FAIL) {
    ENZO_FAIL("Error in RadiationFieldCalculateRates.\n");
  }

  /* Set up information for rates which depend on the radiation field.
     Precompute factors for self shielding (this is the cross section * dx). */

  Real HIShieldFactor = RadiationData.HIAveragePhotoHeatingCrossSection *
                        double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIShieldFactor = RadiationData.HeIAveragePhotoHeatingCrossSection *
                         double(ctx.units.LengthUnits) * CellWidth[0][0];
  Real HeIIShieldFactor = RadiationData.HeIIAveragePhotoHeatingCrossSection *
                          double(ctx.units.LengthUnits) * CellWidth[0][0];

  /* Calculate start and end indices for cooling time calculations and feed 
     them into the appropriate routine(s).  Unlike many other quantities, we
     want to actually calculate the cooling time for the ghost zones.  This is 
     important for grid refinement when refining by local cooling time, because 
     Enzo flags a buffer region of grid cells around those cells that meet the
     various refinement criteria.  Ghost zones need to be examined for refinement
     criteria so this is done correctly, and thus cooling time needs to be calculated
     in the ghost zones.  Note that we calculate these numbers as unique variables 
     and feed them into the various routines for clarity!  */

  int GridStartIndexX, GridStartIndexY, GridStartIndexZ, GridEndIndexX, GridEndIndexY,
      GridEndIndexZ;

  GridStartIndexX = 0;
  GridStartIndexY = 0;
  GridStartIndexZ = 0;

  GridEndIndexX = GridDimension[0] - 1;
  GridEndIndexY = GridDimension[1] - 1;
  GridEndIndexZ = GridDimension[2] - 1;

  // Step 5: Invoke legacy MultiSpecies, Gadget equilibrium, or generic cool_time kernel.
  if (MultiSpecies) {
    int addRT = (RadiativeTransfer) || (RadiativeTransferFLD);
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

    // Pass full GridDimension bounds, expansion factor afloat, shield factors, and tables.
    FORTRAN_NAME(cool_multi_time)(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3,
        BaryonField[ctx.species.De], BaryonField[ctx.species.HI], BaryonField[ctx.species.HII],
        BaryonField[ctx.species.HeI], BaryonField[ctx.species.HeII], BaryonField[ctx.species.HeIII],
        cooling_time, &CoolingTimeOnly, GridDimension, GridDimension + 1, GridDimension + 2,
        &CoolData.NumberOfTemperatureBins, &ComovingCoordinates, &HydroMethod, &DualEnergyFormalism,
        &MultiSpecies, &MetalFieldPresent, &MetalCooling, &H2FormationOnDust, &GridRank,
        &GridStartIndexX, &GridStartIndexY, &GridStartIndexZ, &GridEndIndexX, &GridEndIndexY,
        &GridEndIndexZ, &CoolData.ih2co, &CoolData.ipiht, &PhotoelectricHeating, &dtFixed, &afloat,
        &RadiationFieldRedshift, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
        &ctx.units.TemperatureUnits, &ctx.units.LengthUnits, &ctx.units.aUnits,
        &ctx.units.DensityUnits, &ctx.units.TimeUnits, &DualEnergyFormalismEta1,
        &DualEnergyFormalismEta2, &Gamma, &CoolData.SolarMetalFractionByMass, CoolData.ceHI,
        CoolData.ceHeI, CoolData.ceHeII, CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS,
        CoolData.ciHeII, CoolData.reHII, CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII,
        CoolData.brem, &CoolData.comp, &CoolData.gammah, &CoolData.comp_xray, &CoolData.temp_xray,
        &CoolData.piHI, &CoolData.piHeI, &CoolData.piHeII, BaryonField[ctx.species.HM],
        BaryonField[ctx.species.H2I], BaryonField[ctx.species.H2II], BaryonField[ctx.species.DI],
        BaryonField[ctx.species.DII], BaryonField[ctx.species.HDI], MetalPointer, CoolData.hyd01k,
        CoolData.h2k01, CoolData.vibh, CoolData.roth, CoolData.rotl, CoolData.GP99LowDensityLimit,
        CoolData.GP99HighDensityLimit, CoolData.HDlte, CoolData.HDlow, CoolData.GAHI, CoolData.GAH2,
        CoolData.GAHe, CoolData.GAHp, CoolData.GAel, CoolData.gas_grain, CoolData.metals,
        &CoolData.NumberOfElectronFracBins, &CoolData.ElectronFracStart, &CoolData.ElectronFracEnd,
        RadiationData.Spectrum[0], &RadiationFieldType, &RadiationData.NumberOfFrequencyBins,
        &RadiationFieldRecomputeMetalRates, &RadiationData.RadiationShield, &HIShieldFactor,
        &HeIShieldFactor, &HeIIShieldFactor, &addRT, BaryonField[ctx.rt.gamma],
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
    // Dispatch Gadget equilibrium cooling time when MultiSpecies is disabled.
    int result = GadgetCoolingTime(
        density, totalenergy, gasenergy, velocity1, velocity2, velocity3, cooling_time,
        GridDimension, GridDimension + 1, GridDimension + 2, &ComovingCoordinates, &HydroMethod,
        &DualEnergyFormalism, &GridRank, &GridStartIndexX, &GridStartIndexY, &GridStartIndexZ,
        &GridEndIndexX, &GridEndIndexY, &GridEndIndexZ, &dtFixed, &afloat,
        &CoolData.HydrogenFractionByMass, &ctx.units.TemperatureUnits, &ctx.units.LengthUnits,
        &ctx.units.aUnits, &ctx.units.DensityUnits, &ctx.units.TimeUnits, &Gamma);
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
        &CoolData.HydrogenFractionByMass, &ctx.units.TemperatureUnits, &ctx.units.DensityUnits,
        &DualEnergyFormalismEta1, &DualEnergyFormalismEta2, &Gamma, CoolData.EquilibriumRate,
        &CoolData.gammah, &Mu);
  }

  return SUCCESS;
}
