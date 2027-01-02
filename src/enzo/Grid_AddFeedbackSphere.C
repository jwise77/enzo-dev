/***********************************************************************
/
/  GRID: ADD SPHERICAL STAR PARTICLE FEEDBACK TO CELLS
/
/  written by: John Wise
/  date:       September, 2005
/  modified1: Ji-hoon Kim to include MBH_THERMAL feedback
/             July, 2009
/  modified2: Ji-hoon Kim to include MBH_JETS feedback
/             November, 2009
/
/  PURPOSE:
/
************************************************************************/

#include <algorithm>
#include <cmath>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "star/StarFeedbackKernels.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "list.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"
#include "Star.h"
#include "StarTypeDescriptors.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

#ifdef CONFIG_BFLOAT_4
#define TOLERANCE 1e-06
#endif
#ifdef CONFIG_BFLOAT_8
#define TOLERANCE 1e-12
#endif
#ifdef CONFIG_BFLOAT_16
#define TOLERANCE 1e-15
#endif

#define MAX_TEMPERATURE 1e8

// Deposits stellar or massive black hole (MBH) feedback from cstar onto this
// grid, incrementing CellsModified for every updated cell (active or ghost).
//
// Inputs and units: radius is in code length; DensityUnits, LengthUnits,
// VelocityUnits, TemperatureUnits, and TimeUnits convert code quantities to
// CGS; EjectaDensity and EjectaMetalDensity are code densities;
// EjectaThermalEnergy is code specific energy for SUPERNOVA/CONT_SUPERNOVA/
// STROEMGREN or total thermal energy (with optional 1/r^2 or constant-specific
// compile-time variants) for MBH_THERMAL; Q_HI and deltaE are unused legacy
// parameters; sigma_HI [cm^2] is rescaled in place to code cross-section
// units divided by 4*pi in FORMATION mode.
//
// Physics and discretization modes (selected by cstar->FeedbackFlag):
//   - SUPERNOVA, CONT_SUPERNOVA, MBH_THERMAL: applies SphericalTanhRamp out to
//     1.2*radius with single-grid volume normalization (v0_code / leaf or ramp
//     weighted discrete volume when contained), caps thermal energy at
//     MAX_TEMPERATURE = 1e8 K (assuming mu = 0.6), dilutes primordial species
//     by max(rho_new/rho_old - delta_fz, 0), and preserves 0.5*B^2 under MHD.
//   - MBH_JETS: accumulates NotEjectedMass [Msun] until
//     MBHFeedbackJetsThresholdMass, then injects mass-weighted bipolar jets
//     onto outer edges of a 5^3 supercell (SUPERCELL=2) along accreted angular
//     momentum n_L (z-axis for MBHFeedback=3; deterministic 64-bit
//     (Identifier, LevelCycleCount[0]) jitter for MBHFeedback=4,5), with speed
//     v_jet = c * sqrt(2 * eps_E * eps_r / f_ej) / VelocityUnits.
//   - STROEMGREN: Whalen et al. (2004) radial ramp to 1.2*radius with outflow
//     velocity peaking at WhalenMaxVelocity = 35 km/s.
//   - FORMATION: evacuates cells within radius to EjectaDensity, sets ionized
//     fraction 0.999, scales passive colours by EjectaDensity/OldDensity to
//     keep metallicity fixed, and preserves 0.5*B^2 for non-Zeus MHD.
//   - COLOR_FIELD: sets ForbiddenRefinement equal to density inside radius.
//
// Algorithm steps (matching inline markers):
//   Step 1: Check ownership, radius >= dx, and periodic grid overlap.
//   Step 2: Resolve field indices, fixed-B lambdas, and volume-norm scales.
//   Step 3: Dispatch GPU-resident 3D kernel when eligible (0 B baryon D2H).
//   Step 4: Host deposition for SUPERNOVA, CONT_SUPERNOVA, and MBH_THERMAL.
//   Step 5: Host deposition for MBH_JETS (supercell bipolar jets).
//   Step 6: Host deposition for STROEMGREN (Whalen et al. 2004 profile).
//   Step 7: Host deposition for FORMATION (evacuation and pre-ionization).
//   Step 8: Host deposition for COLOR_FIELD (ForbiddenRefinement marker).
//
// MPI and GPU residency invariants: returns immediately if MyProcessorNumber
// != ProcessorNumber. The GPU path invokes RequireOnDevice(kBaryons,
// kReadWrite) and leaves baryons device-resident; host branches call
// RequireOnHost(kBaryons, kReadWrite). Under MHD (except Zeus), energy writes
// go through update_mass_and_thermal_at_fixed_B so 0.5*B^2 stays invariant.
int grid::AddFeedbackSphere(Star *cstar, int level, Real radius, Real DensityUnits,
                            Real LengthUnits, Real VelocityUnits, Real TemperatureUnits,
                            Real TimeUnits, double EjectaDensity, double EjectaMetalDensity,
                            double EjectaThermalEnergy, double Q_HI, double sigma_HI, Real deltaE,
                            int &CellsModified) {
  const Real WhalenMaxVelocity = 35;  // km/s

  int dim, i, j, k, index;
  FLOAT delx, dely, delz, radius2, Radius, DomainWidth[MAX_DIMENSION];
  Real coef, speed, maxVelocity;
  Real OldDensity;
  Real r1, ramp, newGE, fh;
  double increase;

  // Step 1: Return early on non-owning ranks or sub-cell radii, then test
  // periodic-aware overlap with this grid including ghost zones.
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* If the radius is less than the cell width, return */

  if (radius < CellWidth[0][0])
    return SUCCESS;

  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  const bool periodic_axis[3] = {
      IsDomainPeriodicAxis(0),
      GridRank > 1 && IsDomainPeriodicAxis(1),
      GridRank > 2 && IsDomainPeriodicAxis(2),
  };

  /* Check if sphere overlaps with this grid (periodic-aware on periodic axes, including ghosts) */

  for (dim = 0; dim < GridRank; dim++) {
    bool overlap_dim = false;
    const FLOAT reach = FLOAT(1.2) * radius + NumberOfGhostZones * CellWidth[dim][0];
    const int max_shift = periodic_axis[dim] ? 1 : 0;
    for (int shift = -max_shift; shift <= max_shift; shift++) {
      const FLOAT p = cstar->pos[dim] + shift * DomainWidth[dim];
      if (p - reach <= GridRightEdge[dim] && p + reach >= GridLeftEdge[dim]) {
        overlap_dim = true;
        break;
      }
    }
    if (!overlap_dim)
      return SUCCESS;
  }

  // Step 2: Find baryon, velocity, MHD, species, and colour fields; build
  // fixed-B energy helpers; compute SN/MBH volume-normalization scales.

  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool use_dual = (GENum >= 0 && DualEnergyFormalism != 0);
  auto cell_old_ge = [&](int idx, Real rho_old) -> Real {
    const Real vx = BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][idx] : Real(0);
    const Real bx = is_mhd ? BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? BaryonField[B3Num][idx] : Real(0);
    const Real ge_field = use_dual ? BaryonField[GENum][idx] : Real(0);
    return enzo::eos::extract_internal_energy(BaryonField[TENum][idx], ge_field, rho_old, vx, vy,
                                              vz, bx, by, bz, use_dual, is_mhd, is_zeus);
  };
  auto cell_write_energy = [&](int idx, Real rho_new, Real ge_val) {
    const Real vx = BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][idx] : Real(0);
    const Real bx = is_mhd ? BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? BaryonField[B3Num][idx] : Real(0);
    Real *ge_ptr = use_dual ? &BaryonField[GENum][idx] : nullptr;
    enzo::eos::update_mass_and_thermal_at_fixed_B(rho_new, vx, vy, vz, bx, by, bz, ge_val,
                                                  BaryonField[TENum][idx], ge_ptr, use_dual, is_mhd,
                                                  is_zeus);
  };

  /* Find Multi-species fields. */

  enzo::subgrid::SpeciesIndices sp;
  int &DeNum = sp.de, &HINum = sp.hi, &HIINum = sp.hii, &HeINum = sp.hei, &HeIINum = sp.heii,
      &HeIIINum = sp.heiii, &HMNum = sp.hm, &H2INum = sp.h2i, &H2IINum = sp.h2ii, &DINum = sp.di,
      &DIINum = sp.dii, &HDINum = sp.hdi;
  if (MultiSpecies)
    if (this->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                    H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }

  fh = CoolData.HydrogenFractionByMass;

  /* Find Metallicity or SNColour field and set flag. */

  int SNColourNum, MetalNum, Metal2Num, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum,
      MetalIaNum, MetalIINum;
  int MetallicityField = FALSE;

  if (this->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  MetalNum = enzo::subgrid::ResolveStarMetalField(Metal2Num, SNColourNum, cstar->type);
  MetallicityField = (MetalNum >= 0) ? TRUE : FALSE;

  // Gather all passive non-primordial mass-scalar fields so FORMATION and the
  // device kernel preserve metallicity across every active colour channel.
  const int LegacyColourFields[enzo::subgrid::kNumColourChannels] = {
      SNColourNum,  Metal2Num,        MetalIaNum,      MetalIINum,
      MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum};
  int ncolor = 0;
  int MetalNumArray[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < NumberOfBaryonFields; ++f) {
    const field_type ft = FieldType[f];
    if (enzo::chem::is_passive_mass_scalar(ft) && !enzo::chem::is_primordial_species_density(ft)) {
      MetalNumArray[ncolor++] = f;
    }
  }

  Real BubbleVolume = (4.0 * pi / 3.0) * radius * radius * radius;

  // When the full 1.2*radius sphere lies inside this grid (or fits inside a
  // full periodic domain), normalize mass and ramp-weighted energy by exact
  // discrete-to-analytic volume ratios for conservative deposition.
  double sphere_mass_scale = enzo::subgrid::kFeedbackSphereDilution;
  double sphere_energy_scale = enzo::subgrid::kFeedbackSphereDilution;
  if (cstar->FeedbackFlag == SUPERNOVA || cstar->FeedbackFlag == CONT_SUPERNOVA ||
      cstar->FeedbackFlag == MBH_THERMAL) {
    bool sphere_contained_in_grid = true;
    const FLOAT outer_reach = FLOAT(1.2) * static_cast<FLOAT>(radius);
    for (dim = 0; dim < GridRank; dim++) {
      const bool full_domain_periodic = periodic_axis[dim] &&
                                        (GridLeftEdge[dim] <= DomainLeftEdge[dim]) &&
                                        (GridRightEdge[dim] >= DomainRightEdge[dim]) &&
                                        (outer_reach <= FLOAT(0.5) * DomainWidth[dim]);
      if (!full_domain_periodic && (cstar->pos[dim] - outer_reach < GridLeftEdge[dim] ||
                                    cstar->pos[dim] + outer_reach > GridRightEdge[dim])) {
        sphere_contained_in_grid = false;
        break;
      }
    }
    if (sphere_contained_in_grid) {
      const auto vstats = enzo::subgrid::AccumulateSingleGridFeedbackSphereVolume(
          GridRank, GridStartIndex, GridEndIndex, CellLeftEdge, CellWidth, DomainWidth,
          periodic_axis, cstar->pos, radius, static_cast<Real>(1.2));
      const double v0_code = (4.0 * pi / 3.0) * std::pow(static_cast<double>(radius), 3.0);
      if (vstats.leaf_cells > 0 && vstats.leaf_volume_code > 0.0) {
        sphere_mass_scale = v0_code / vstats.leaf_volume_code;
      }
      if (vstats.leaf_cells > 0) {
#ifdef USE_ONE_OVER_RSQUARED
        if (cstar->FeedbackFlag == MBH_THERMAL && vstats.ramp_inv_r2_volume_code > 0.0) {
          sphere_energy_scale = v0_code / vstats.ramp_inv_r2_volume_code;
        } else
#endif
            if (vstats.ramp_volume_code > 0.0) {
          sphere_energy_scale = v0_code / vstats.ramp_volume_code;
        }
      }
    }
  }

  // Step 3: GPU-resident 3D spherical feedback deposition (0 B baryon D2H;
  // preserves fixed 0.5*B^2 under MHD). Excludes MBH_JETS and compile-time
  // USE_ONE_OVER_RSQUARED / CONSTANT_SPECIFIC MBH thermal variants.
  bool use_gpu_sphere =
      enzo::target::gpu_active() && (GridRank == 3) &&
      (cstar->FeedbackFlag == SUPERNOVA || cstar->FeedbackFlag == CONT_SUPERNOVA ||
       cstar->FeedbackFlag == MBH_THERMAL || cstar->FeedbackFlag == STROEMGREN ||
       cstar->FeedbackFlag == FORMATION || cstar->FeedbackFlag == COLOR_FIELD);
#if defined(USE_ONE_OVER_RSQUARED) || defined(CONSTANT_SPECIFIC)
  if (cstar->FeedbackFlag == MBH_THERMAL)
    use_gpu_sphere = false;
#endif
  if (use_gpu_sphere) {
    enzo::star::FeedbackSphereParams sprm;
    const Real MetalRadius_gpu = Real(1.0);
    if (cstar->FeedbackFlag == SUPERNOVA || cstar->FeedbackFlag == CONT_SUPERNOVA) {
      sprm.mode = enzo::star::SphereFeedbackMode::kSupernova;
      EjectaMetalDensity *= pow(MetalRadius_gpu, -3.0);
      sprm.max_ge = MAX_TEMPERATURE / (TemperatureUnits * (Gamma - Real(1.0)) * Real(0.6));
    } else if (cstar->FeedbackFlag == MBH_THERMAL) {
      sprm.mode = enzo::star::SphereFeedbackMode::kMbhThermal;
      EjectaMetalDensity *= pow(MetalRadius_gpu, -3.0);
      sprm.max_ge = MAX_TEMPERATURE / (TemperatureUnits * (Gamma - Real(1.0)) * Real(0.6));
    } else if (cstar->FeedbackFlag == STROEMGREN) {
      sprm.mode = enzo::star::SphereFeedbackMode::kStroemgren;
    } else if (cstar->FeedbackFlag == FORMATION) {
      sprm.mode = enzo::star::SphereFeedbackMode::kFormation;
    } else {
      sprm.mode = enzo::star::SphereFeedbackMode::kColorField;
      const int cf = FindField(ForbiddenRefinement, FieldType, NumberOfBaryonFields);
      if (cf < 0)
        ENZO_FAIL("Couldn't Find Color Field!");
      sprm.f_color_forbid = static_cast<std::int16_t>(cf);
    }

    // Pack grid extents, periodic flags, star state, and normalization scales
    // into the POD descriptor passed to the device kernel.
    sprm.dim0 = static_cast<std::int32_t>(GridDimension[0]);
    sprm.dim1 = static_cast<std::int32_t>(GridDimension[1]);
    sprm.dim2 = static_cast<std::int32_t>(GridDimension[2]);
    for (int d = 0; d < 3; d++) {
      sprm.grid_left[d] = GridLeftEdge[d];
      sprm.dx[d] = CellWidth[d][0];
      sprm.gs[d] = static_cast<std::int32_t>(GridStartIndex[d]);
      sprm.domain_width[d] = DomainWidth[d];
      sprm.star_pos[d] = cstar->pos[d];
      sprm.star_vel[d] = cstar->vel[d];
    }
    sprm.radius = radius;
    sprm.metal_radius = MetalRadius_gpu;
    sprm.ejecta_density = EjectaDensity;
    sprm.ejecta_metal_density = EjectaMetalDensity;
    sprm.ejecta_thermal_energy = EjectaThermalEnergy;
    sprm.mass_volume_scale = sphere_mass_scale;
    sprm.energy_volume_scale = sphere_energy_scale;
    sprm.fh = fh;
    sprm.d_to_h = CoolData.DeuteriumToHydrogenRatio;
    sprm.velocity_units = VelocityUnits;
    sprm.whalen_max_vel = WhalenMaxVelocity;
    sprm.dual_energy = static_cast<std::int32_t>(DualEnergyFormalism);
    sprm.hydro_method = static_cast<std::int32_t>(HydroMethod);
    sprm.use_mhd = enzo::hydro::is_mhd(HydroMethod) ? 1 : 0;
    sprm.multi_species = static_cast<std::int32_t>(MultiSpecies);
    sprm.metallicity_field = static_cast<std::int32_t>(MetallicityField);
    sprm.star_type = static_cast<std::int32_t>(cstar->type);
    for (int d = 0; d < 3; d++) {
      sprm.periodic_axis[d] = periodic_axis[d] ? 1 : 0;
    }
    // Bind baryon, optional MHD magnetic, primordial species, and colour
    // field slot indices for device-side access.
    sprm.f_dens = static_cast<std::int16_t>(DensNum);
    sprm.f_te = static_cast<std::int16_t>(TENum);
    sprm.f_ge = static_cast<std::int16_t>(GENum);
    sprm.f_vx = static_cast<std::int16_t>(Vel1Num);
    sprm.f_vy = static_cast<std::int16_t>(Vel2Num);
    sprm.f_vz = static_cast<std::int16_t>(Vel3Num);
    if (enzo::hydro::is_mhd(HydroMethod)) {
      int B1Num = 0, B2Num = 0, B3Num = 0;
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num) == SUCCESS) {
        sprm.f_bx = static_cast<std::int16_t>(B1Num);
        sprm.f_by = static_cast<std::int16_t>(B2Num);
        sprm.f_bz = static_cast<std::int16_t>(B3Num);
      }
    }
    sprm.f_de = static_cast<std::int16_t>(DeNum);
    sprm.f_hi = static_cast<std::int16_t>(HINum);
    sprm.f_hii = static_cast<std::int16_t>(HIINum);
    sprm.f_hei = static_cast<std::int16_t>(HeINum);
    sprm.f_heii = static_cast<std::int16_t>(HeIINum);
    sprm.f_heiii = static_cast<std::int16_t>(HeIIINum);
    sprm.f_hm = static_cast<std::int16_t>(HMNum);
    sprm.f_h2i = static_cast<std::int16_t>(H2INum);
    sprm.f_h2ii = static_cast<std::int16_t>(H2IINum);
    sprm.f_di = static_cast<std::int16_t>(DINum);
    sprm.f_dii = static_cast<std::int16_t>(DIINum);
    sprm.f_hdi = static_cast<std::int16_t>(HDINum);
    sprm.f_metal = static_cast<std::int16_t>(
        enzo::subgrid::ResolveStarMetalField(Metal2Num, SNColourNum, NormalStar));
    sprm.f_sn_colour = static_cast<std::int16_t>(SNColourNum);
    sprm.f_mbh_col = static_cast<std::int16_t>(MBHColourNum);
    for (int lc = 0; lc < enzo::subgrid::kNumColourChannels; ++lc) {
      sprm.legacy_colour_fields[lc] = static_cast<std::int16_t>(LegacyColourFields[lc]);
    }
    for (int nc = 0; nc < ncolor; nc++)
      sprm.color_fields[nc] = static_cast<std::int16_t>(MetalNumArray[nc]);
    sprm.n_color_fields = static_cast<std::int32_t>(ncolor);

    // Execute kernel directly on the resident device baryon slab (0 B D2H).
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const std::int32_t mod_cnt = enzo::star::ApplyFeedbackSphereDevice(
        this->GetDeviceBaryonSlab(), this->GetBaryonFieldStride(), sprm, true);
    CellsModified += static_cast<int>(mod_cnt);
    if (cstar->FeedbackFlag == COLOR_FIELD)
      enzo::print(stderr, "CellsModified: {}\n", mod_cnt);
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /***********************************************************************
                        Step 4: SUPERNOVAE / MBH_THERMAL
  ************************************************************************/

  // Assume that the remnant is still in the free expansion stage and
  // hasn't had any radiative losses.  In this case, the ejecta will
  // be at 3/4 the radius of the shock front (see Ostriker & McKee
  // 1988 or Tenorio-Tagle 1996).

  //const float MetalRadius = 0.75;
  const Real MetalRadius = 1.0;
  Real ionizedFraction = 0.999;  // Assume supernova is ionized
  Real maxGE = 0.0;
  Real metallicity = 0.0, fhz = 0.0, fhez = 0.0;
  Real outerRadius2 = 1.2 * 1.2 * radius * radius, delta_fz = 0.0;

  if (cstar->FeedbackFlag == SUPERNOVA || cstar->FeedbackFlag == CONT_SUPERNOVA ||
      cstar->FeedbackFlag == MBH_THERMAL) {
    const bool is_mbh_thermal = (cstar->FeedbackFlag == MBH_THERMAL);

    // Correct for smaller enrichment radius
    EjectaMetalDensity *= pow(MetalRadius, -3.0);
    outerRadius2 = 1.2 * 1.2 * radius * radius;

    maxGE = MAX_TEMPERATURE / (TemperatureUnits * (Gamma - 1.0) * 0.6);

    for (k = 0; k < GridDimension[2]; k++) {
      delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2])
                            : FLOAT(0.0);
      if (periodic_axis[2])
        delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = (GridRank > 1)
                   ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1])
                   : FLOAT(0.0);
        if (periodic_axis[1])
          dely = enzo::min(dely, DomainWidth[1] - dely);

        index = (k * GridDimension[1] + j) * GridDimension[0];
        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0]);
          if (periodic_axis[0])
            delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= outerRadius2) {
            r1 = sqrt(radius2) / radius;
            ramp = enzo::subgrid::SphericalTanhRamp(r1);

            OldDensity = BaryonField[DensNum][index];
            const Real oldGE = cell_old_ge(index, OldDensity);
            const Real drho = static_cast<Real>(sphere_mass_scale * EjectaDensity);
            BaryonField[DensNum][index] += drho;

            // Mass-weighted thermal update capped at maxGE (1e8 K). MBH_THERMAL
            // treats EjectaThermalEnergy as volumetric energy (with optional
            // 1/r^2 clamped at (2*dx)^-2 or constant-specific-energy modes).
            if (!is_mbh_thermal) {
              newGE =
                  static_cast<Real>((static_cast<double>(OldDensity) * static_cast<double>(oldGE) +
                                     static_cast<double>(ramp) * sphere_energy_scale *
                                         EjectaDensity * EjectaThermalEnergy) /
                                    static_cast<double>(BaryonField[DensNum][index]));
            } else {
              newGE = static_cast<Real>(
                  (static_cast<double>(OldDensity) * static_cast<double>(oldGE) +
                   static_cast<double>(ramp) * sphere_energy_scale * EjectaThermalEnergy) /
                  static_cast<double>(BaryonField[DensNum][index]));
#ifdef USE_ONE_OVER_RSQUARED
              newGE = static_cast<Real>(
                  (static_cast<double>(OldDensity) * static_cast<double>(oldGE) +
                   static_cast<double>(ramp) * sphere_energy_scale * EjectaThermalEnergy *
                       enzo::min(1.0 / static_cast<double>(radius2),
                                 1.0 / (4.0 * static_cast<double>(CellWidth[0][0]) *
                                        static_cast<double>(CellWidth[0][0])))) /
                  static_cast<double>(BaryonField[DensNum][index]));
#endif
#ifdef CONSTANT_SPECIFIC
              newGE = (oldGE + EjectaThermalEnergy) * OldDensity / BaryonField[DensNum][index];
#endif
            }

            newGE = enzo::min(newGE, maxGE);
            cell_write_energy(index, BaryonField[DensNum][index], newGE);

            /* Update species and colour fields */
            const Real added_metals =
                (MetallicityField == TRUE)
                    ? static_cast<Real>(sphere_mass_scale * EjectaMetalDensity)
                    : Real(0);
            delta_fz = added_metals / OldDensity;
            increase = enzo::max(
                static_cast<double>(BaryonField[DensNum][index]) / static_cast<double>(OldDensity) -
                    static_cast<double>(delta_fz),
                0.0);

            enzo::subgrid::ScaleMultiSpeciesAtCell(BaryonField, index, MultiSpecies, sp, increase);

            if (MetallicityField == TRUE)
              BaryonField[MetalNum][index] += added_metals;

            if (is_mbh_thermal && MBHColourNum >= 0 && MBHColourNum != DensNum)
              BaryonField[MBHColourNum][index] += drho;

            CellsModified++;
          }  // END if inside radius
        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
  }  // END Supernova / MBH_THERMAL

  /***********************************************************************
                            Step 5: MBH_JETS
  ************************************************************************/

  // Inject bipolar jets along the direction of the angular momentum
  // vector L of the MBH particle (angular momentum accreted thus far)
  // or along the z-axis  - Ji-hoon Kim, Nov.2009

  constexpr int MAX_SUPERCELL_NUMBER = 1000;
  int SUPERCELL = 2;  //2 for supercell of 5 cells wide = 5^3
  enzo::subgrid::SupercellJetEdge jet_edges[MAX_SUPERCELL_NUMBER];
  int n_cell_edge = 0, ibuff = NumberOfGhostZones;
  int ic, sign;
  Real m_cell_edge = 0.0, metal_cell_edge = 0.0, colour_cell_edge = 0.0, rho_jet, rho_metal_jet,
       rho_colour_jet;
  Real L_x, L_y, L_z, L_s, nx_L = 0.0, ny_L = 0.0, nz_L = 0.0, costheta = cos(pi / 3.9);
  Real EjectaMass, EjectaMetalMass, MBHJetsVelocity;

  if (cstar->FeedbackFlag == MBH_JETS) {
    /* Calculate star indicies */

    Real CellWidthTemp = Real(CellWidth[0][0]);
    i = (int)((cstar->pos[0] - CellLeftEdge[0][0]) / CellWidthTemp);
    j = (GridRank > 1) ? (int)((cstar->pos[1] - CellLeftEdge[1][0]) / CellWidthTemp) : 0;
    k = (GridRank > 2) ? (int)((cstar->pos[2] - CellLeftEdge[2][0]) / CellWidthTemp) : 0;

    /* Note that we need to inject feedback only for the finest grid the MBH belongs to */

    if (i < ibuff || i > GridDimension[0] - ibuff - 1 || j < ibuff ||
        j > GridDimension[1] - ibuff - 1 || k < ibuff || k > GridDimension[2] - ibuff - 1 ||
        cstar->ReturnCurrentGrid() == NULL || cstar->level != level) {
      //    fprintf(stdout, "grid::AddFS: MBH_JETS - MBH doesn't belong to this grid.\n");
      return SUCCESS;
    }

    /* Calculate mass that has accumulated thus far; since EjectaDensity is calculated 
       for isotropic MBH_THERMAL, we use it only to compute EjectaMass, not apply it directly. */

    cstar->NotEjectedMass +=
        EjectaDensity * DensityUnits * BubbleVolume * pow(LengthUnits, 3.0) / SolarMass;

    //    fprintf(stdout, "d1, d2, d3, i, j, k = %" ISYM " %" ISYM " %" ISYM " / %" ISYM " %" ISYM " %" ISYM "\n",
    //	    GridDimension[0], GridDimension[1], GridDimension[2], i,j,k);

    /* If NotEjectedMass is still smaller than the threshold, return */

    if (cstar->NotEjectedMass <= MBHFeedbackJetsThresholdMass) {
      enzo::print(stdout,
                  "grid::AddFS: MBH_JETS - accumulated mass ({:g} Ms) not passed threshold.\n",
                  cstar->NotEjectedMass);
      return SUCCESS;
    }

    /* If the current grid cannot contain the whole supercell, return */

    if (i < ibuff + SUPERCELL || i > GridDimension[0] - ibuff - SUPERCELL - 1 ||
        j < ibuff + SUPERCELL || j > GridDimension[1] - ibuff - SUPERCELL - 1 ||
        k < ibuff + SUPERCELL || k > GridDimension[2] - ibuff - SUPERCELL - 1) {
      enzo::print(stdout,
                  "grid::AddFS: MBH_JETS - supercell not contained; accumulated mass ({:g} Ms).\n",
                  cstar->NotEjectedMass);

      // if the supercell issue hasn't allowed the jet injection for too long,
      // issue an warning signal and output the current hierarchy at CheckForOutput
      if (cstar->NotEjectedMass > 2.0 * MBHFeedbackJetsThresholdMass) {
        enzo::print(stdout, "grid::AddFS: MBH_JETS - jets haven't been ejected for too long!\n");
        OutputWhenJetsHaveNotEjected = TRUE;
      }

      // otherwise, just proceed and do it later
      return SUCCESS;
    }

    /* Find ejecta mass */

    EjectaMass = cstar->NotEjectedMass * SolarMass / DensityUnits / pow(LengthUnits, 3.0);
    EjectaMetalMass = EjectaMass * MBHFeedbackMetalYield;
    OutputWhenJetsHaveNotEjected = FALSE;

    /* Find the directional vector n_L of angular momentum accreted thus far */

    L_x = cstar->accreted_angmom[0];
    L_y = cstar->accreted_angmom[1];
    L_z = cstar->accreted_angmom[2];
    L_s = sqrt(pow(L_x, 2) + pow(L_y, 2) + pow(L_z, 2));
    if (L_s > tiny_number) {
      nx_L = L_x / L_s;  // normalized directional vector
      ny_L = L_y / L_s;
      nz_L = L_z / L_s;
    } else {
      nx_L = 0.0;
      ny_L = 0.0;
      nz_L = 1.0;
    }

    // if MBHFeedback = 3, direct the jets always along the z-axis
    if (MBHFeedback == 3) {
      nx_L = 0.0;
      ny_L = 0.0;
      nz_L = 1.0;
    }

    // if MBHFeedback = 4 or 5, provide the jet direction with a random noise
    if (MBHFeedback == 4 || MBHFeedback == 5) {
      Real theta, phi, MaximumNoiseAngle;
      if (MBHFeedback == 4)
        MaximumNoiseAngle = 10.0;
      if (MBHFeedback == 5)
        MaximumNoiseAngle = 90.0;  //launching in random direction

      //find angles in spherical coordinate; n_L's are already normalized
      theta = atan2(ny_L, nx_L);
      phi = acos(nz_L);
      enzo::print("before: n_L = ({:g}, {:g}, {:g}) with theta,phi = ({:g}, {:g})\n", nx_L, ny_L,
                  nz_L, theta, phi);

      // Add deterministic stateless 64-bit (PINT, CycleNumber) jitter to theta and phi
      const std::int64_t jet_cycle = static_cast<std::int64_t>(LevelCycleCount[0]);
      const Real noise_theta =
          enzo::star::DeterministicJetNoiseUniform(cstar->Identifier, jet_cycle, 0U);
      const Real noise_phi =
          enzo::star::DeterministicJetNoiseUniform(cstar->Identifier, jet_cycle, 1U);
      const Real noise_diag =
          enzo::star::DeterministicJetNoiseUniform(cstar->Identifier, jet_cycle, 2U);
      theta += MaximumNoiseAngle * pi / 180.0 * noise_theta;
      phi += MaximumNoiseAngle * pi / 180.0 * noise_phi;

      //get back to Cartesian coordinate; some tricks needed to preserve the signs of nx_L and ny_L
      nx_L = enzo::sign(nx_L) * fabs(cos(theta)) * sin(phi);
      ny_L = enzo::sign(ny_L) * fabs(sin(theta)) * sin(phi);
      nz_L = cos(phi);
      enzo::print(
          "after : n_L = ({:g}, {:g}, {:g}) with theta,phi = ({:g}, {:g}) and random angle example "
          "= {:g} deg\n",
          nx_L, ny_L, nz_L, theta, phi, MaximumNoiseAngle * noise_diag);
    }

    /* Loop over the supercell around the MBH particle (5 * 5 * 5 = 125 cells,
       but only the edges), and record the cells eligible for jet injection */

    n_cell_edge = enzo::subgrid::CollectSupercellJetEdges(
        i, j, k, GridDimension[0], GridDimension[1], SUPERCELL, nx_L, ny_L, nz_L, costheta,
        MAX_SUPERCELL_NUMBER, jet_edges);
    const Real cell_vol = static_cast<Real>(pow(CellWidth[0][0], 3));
    for (ic = 0; ic < n_cell_edge; ic++) {
      const int edge_idx = jet_edges[ic].index;
      m_cell_edge += BaryonField[DensNum][edge_idx] * cell_vol;
      if (MetallicityField == TRUE)
        metal_cell_edge += BaryonField[MetalNum][edge_idx] * cell_vol;
      if (MBHColourNum > 0)
        colour_cell_edge += BaryonField[MBHColourNum][edge_idx] * cell_vol;
    }

    //    printf("EjectaM in SolarMass = %g, EjectaM = %g, EjectaMetalM = %g, m_cell_edge = %g, n_cell_edge = %" ISYM "\n",
    //	   cstar->NotEjectedMass, EjectaMass, EjectaMetalMass, m_cell_edge, n_cell_edge);

    /* Calculate the jet density */

    rho_jet = (m_cell_edge + EjectaMass) / (n_cell_edge * pow(CellWidth[0][0], 3));

    if (MetallicityField == TRUE) {
      rho_metal_jet = (metal_cell_edge + EjectaMetalMass) / (n_cell_edge * pow(CellWidth[0][0], 3));
    } else
      ;

    if (MBHColourNum > 0) {
      rho_colour_jet = (colour_cell_edge + EjectaMass) / (n_cell_edge * pow(CellWidth[0][0], 3));
    } else
      ;

    //    printf("rho_jet_prev = %g\n", m_cell_edge / (n_cell_edge * pow(CellWidth[0][0], 3)));
    //    printf("rho_jet =%g, rho_metal_jet = %g, rho_colour_jet = %g, metallicity_edge = %g\n",
    //	   rho_jet, rho_metal_jet, rho_colour_jet, metallicity_edge);

    /* Calculate MBHJetsVelocity using energy conservation below:

       MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency * Mdot * c^2 
       = 0.5 * MBHFeedbackMassEjectionFraction * Mdot * (MBHJetsVelocity)^2                
       
       Note that EjectaThermalEnergy is never used; MBHFeedbackEnergyCoupling 
       should now be calculated considering gravitational redshift (Kim et al. 2010) */

    MBHJetsVelocity = clight *
                      sqrt(2 * MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency /
                           MBHFeedbackMassEjectionFraction) /
                      VelocityUnits;

    if (MBHJetsVelocity * VelocityUnits > 0.99 * clight) {
      ENZO_VFAIL("grid::AddFS: MBHJetsVelocity is ultra-relativistic! ({:g}/ {:g}/ {:g}/ {:g} c)\n",
                 MBHFeedbackEnergyCoupling, MBHFeedbackRadiativeEfficiency,
                 MBHFeedbackMassEjectionFraction, MBHJetsVelocity * VelocityUnits / clight);
    }

    /* Finally, add the jet feedback at the edges (outer part of the supercell) */

    for (ic = 0; ic < n_cell_edge; ic++) {
      index = jet_edges[ic].index;

      /* Extract pre-jet thermal energy, update velocities & density, and
         reconstruct TotalEnergy at fixed B so jet kinetic energy and magnetic
         energy are consistent for both DualEnergyFormalism == 0 and 1. */

      sign =
          enzo::sign(jet_edges[ic].nx * nx_L + jet_edges[ic].ny * ny_L + jet_edges[ic].nz * nz_L);

      OldDensity = BaryonField[DensNum][index];
      const Real oldGE = cell_old_ge(index, OldDensity);

      /* Calculate grid velocity: the actual velocity injected in supercell edges.
	 This is different from MBHJetsVelocity because it is the mass-weighted average
	 between MBHJetsVelocity and the original velocity in grid */

      BaryonField[Vel1Num][index] =
          (OldDensity * BaryonField[Vel1Num][index] +
           EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)) * sign * nx_L * MBHJetsVelocity) /
          (OldDensity + EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)));
      BaryonField[Vel2Num][index] =
          (OldDensity * BaryonField[Vel2Num][index] +
           EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)) * sign * ny_L * MBHJetsVelocity) /
          (OldDensity + EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)));
      BaryonField[Vel3Num][index] =
          (OldDensity * BaryonField[Vel3Num][index] +
           EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)) * sign * nz_L * MBHJetsVelocity) /
          (OldDensity + EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)));

      /* Update density, energy, species and colour fields */

      BaryonField[DensNum][index] = rho_jet;
      cell_write_energy(index, rho_jet, oldGE);
      increase = rho_jet / OldDensity;

      enzo::subgrid::ScaleMultiSpeciesAtCell(BaryonField, index, MultiSpecies, sp, increase);

      if (MetallicityField == TRUE)
        BaryonField[MetalNum][index] = rho_metal_jet;

      if (MBHColourNum > 0)
        BaryonField[MBHColourNum][index] = rho_colour_jet;

      CellsModified++;

    }  // END ic in n_cell_edge

    /* Remove ejected mass from star without unphysical velocity boost (bipolar jets). */

    const double old_mass = static_cast<double>(cstar->Mass);
    const double dm_ej = enzo::min(static_cast<double>(cstar->NotEjectedMass), 0.99 * old_mass);
    cstar->Mass = static_cast<Real>(enzo::max(0.0, old_mass - dm_ej));
    cstar->NotEjectedMass = static_cast<Real>(0.0);

    const Real diag_v3 = (n_cell_edge > 0) ? BaryonField[Vel3Num][jet_edges[n_cell_edge - 1].index]
                                           : static_cast<Real>(0.0);
    enzo::print(stdout,
                "grid::AddFS: jets injected (EjectaM = {:g} Ms, JetsVelocity = {:g}, grid v = "
                "{:g}, rho_jet = {:g}) along n_L = ({:g}, {:g}, {:g})\n",
                EjectaMass * DensityUnits * pow(LengthUnits, 3.0) / SolarMass, MBHJetsVelocity,
                diag_v3, rho_jet, nx_L, ny_L, nz_L);

  }  // END MBH_JETS

  /***********************************************************************
    Step 6: STROEMGREN SPHERE FROM A POP III STAR (WHALEN ET AL. 2004)
  ************************************************************************/

  if (cstar->FeedbackFlag == STROEMGREN) {
    maxVelocity = 1e5 * WhalenMaxVelocity / VelocityUnits;
    coef = maxVelocity / (0.8 * 0.8 + 2 * 0.8);
    index = 0;

    for (k = 0; k < GridDimension[2]; k++) {
      delz = (GridRank > 2) ? (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2])
                            : FLOAT(0.0);
      int sz = enzo::sign(delz);
      delz = std::fabs(delz);
      if (periodic_axis[2] && DomainWidth[2] - delz < delz) {
        delz = DomainWidth[2] - delz;
        sz = -sz;
      }

      for (j = 0; j < GridDimension[1]; j++) {
        dely = (GridRank > 1) ? (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1])
                              : FLOAT(0.0);
        int sy = enzo::sign(dely);
        dely = std::fabs(dely);
        if (periodic_axis[1] && DomainWidth[1] - dely < dely) {
          dely = DomainWidth[1] - dely;
          sy = -sy;
        }

        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
          int sx = enzo::sign(delx);
          delx = std::fabs(delx);
          if (periodic_axis[0] && DomainWidth[0] - delx < delx) {
            delx = DomainWidth[0] - delx;
            sx = -sx;
          }

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= 1.2 * 1.2 * radius * radius) {
            Real r1 = sqrt(radius2) / radius;
            Real ramp = enzo::min(enzo::max(1.0 - (r1 - 0.8) / 0.4, 0.01), 1.0);

            BaryonField[DensNum][index] = EjectaDensity * ramp;

            // Estimate of velocity profile
            speed = coef * (r1 * r1 + 2 * r1) * ramp;
            Radius = sqrt(radius2);

            if (Radius > TOLERANCE) {
              BaryonField[Vel1Num][index] = sx * speed * delx / Radius + cstar->vel[0];
              BaryonField[Vel2Num][index] = sy * speed * dely / Radius + cstar->vel[1];
              BaryonField[Vel3Num][index] = sz * speed * delz / Radius + cstar->vel[2];
            } else {
              BaryonField[Vel1Num][index] = cstar->vel[0];
              BaryonField[Vel2Num][index] = cstar->vel[1];
              BaryonField[Vel3Num][index] = cstar->vel[2];
            }

            cell_write_energy(index, BaryonField[DensNum][index], EjectaThermalEnergy * ramp);

            CellsModified++;

          }  // END if inside radius

        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
  }  // END Pop III sphere

  /***********************************************************************
      Step 7: BARYON REMOVAL AFTER ACCRETION OR STAR PARTICLE CREATION
         -- Enforce a minimum temperature for cold gas accretion --
  ************************************************************************/

  int nc;
  Real rho_change;
  ionizedFraction = 0.999;  // Assume an initial HII region

  if (cstar->FeedbackFlag == FORMATION) {
    index = 0;
    //if (cstar->type == PopII)
    //MinimumTemperature = (MultiSpecies > 1) ? 1e3 : 1e4;

    /* For the initial Stroemgren sphere, pre-calculate the numerator
       of the photo-ionization and photo-heating terms and also absorb
       the unit conversions and (1/4pi) into the cross-section. */

    sigma_HI *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits) / (4.0 * pi);

    /* Get photo-ionization fields */

    int kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
    int gammaNum;
    IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                    kphHMNum, kdissH2IINum);

    for (k = 0; k < GridDimension[2]; k++) {
      delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2])
                            : FLOAT(0.0);
      if (periodic_axis[2])
        delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = (GridRank > 1)
                   ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1])
                   : FLOAT(0.0);
        if (periodic_axis[1])
          dely = enzo::min(dely, DomainWidth[1] - dely);

        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0]);
          if (periodic_axis[0])
            delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 < radius * radius) {
            radius2 =
                enzo::max(radius2, 0.0625 * CellWidth[0][i] * CellWidth[0][i]);  // (0.25*dx)^2

            if (MetallicityField == TRUE && BaryonField[DensNum][index] > Real(0)) {
              double z_dens_sum = 0.0;
              if (SNColourNum >= 0 && SNColourNum != DensNum) {
                z_dens_sum += static_cast<double>(BaryonField[SNColourNum][index]);
              }
              if (Metal2Num >= 0 && Metal2Num != DensNum && Metal2Num != SNColourNum) {
                z_dens_sum += static_cast<double>(BaryonField[Metal2Num][index]);
              }
              metallicity = static_cast<Real>(std::clamp(
                  z_dens_sum / static_cast<double>(BaryonField[DensNum][index]), 0.0, 1.0));
            } else {
              metallicity = 0;
            }

            fhz = fh * (1 - metallicity);
            fhez = (1 - fh) * (1 - metallicity);

            // Save ratio to adjust metal densities accordingly to keep the
            // metallicities unchanged, preserving volumetric 0.5*B^2 under MHD.
            OldDensity = BaryonField[DensNum][index];
            const Real oldGE = cell_old_ge(index, OldDensity);
            rho_change = EjectaDensity / OldDensity;
            BaryonField[DensNum][index] = EjectaDensity;
            if (is_mhd && !is_zeus) {
              cell_write_energy(index, EjectaDensity, oldGE);
            }

            if (MultiSpecies) {
              BaryonField[HINum][index] = BaryonField[DensNum][index] * (1 - ionizedFraction) * fhz;
              BaryonField[HIINum][index] = BaryonField[DensNum][index] * ionizedFraction * fhz;
              BaryonField[HeINum][index] =
                  BaryonField[DensNum][index] * (1 - ionizedFraction) * fhez;
              BaryonField[HeIINum][index] = BaryonField[DensNum][index] * (ionizedFraction)*fhez;
              BaryonField[HeIIINum][index] = 1e-10 * BaryonField[DensNum][index];
              BaryonField[DeNum][index] = BaryonField[HIINum][index] +
                                          Real(0.25) * BaryonField[HeIINum][index] +
                                          Real(0.5) * BaryonField[HeIIINum][index];
            }
            if (MultiSpecies > 1) {
              BaryonField[HMNum][index] = tiny_number;
              BaryonField[H2INum][index] = tiny_number;
              BaryonField[H2IINum][index] = tiny_number;
            }
            if (MultiSpecies > 2) {
              BaryonField[DINum][index] = BaryonField[DensNum][index] * fh *
                                          CoolData.DeuteriumToHydrogenRatio * (1 - ionizedFraction);
              BaryonField[DIINum][index] = BaryonField[DensNum][index] * fh *
                                           CoolData.DeuteriumToHydrogenRatio * ionizedFraction;
              BaryonField[HDINum][index] = tiny_number * BaryonField[DensNum][index];
            }

            for (nc = 0; nc < ncolor; nc++) {
              if (MetalNumArray[nc] >= 0 && MetalNumArray[nc] != DensNum) {
                BaryonField[MetalNumArray[nc]][index] *= rho_change;
              }
            }

            CellsModified++;

          }  // END if inside radius

        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
  }  // END star birth

  /***********************************************************************
                      Step 8: POPIII - Color field
  ************************************************************************/

  if (cstar->FeedbackFlag == COLOR_FIELD) {
    int CellsModified2 = 0;

    int ColorField = FindField(ForbiddenRefinement, FieldType, NumberOfBaryonFields);
    if (ColorField < 0)
      ENZO_FAIL("Couldn't Find Color Field!");
    index = 0;

    for (k = 0; k < GridDimension[2]; k++) {
      delz = (GridRank > 2) ? std::fabs(CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2])
                            : FLOAT(0.0);
      if (periodic_axis[2]) {
        delz = enzo::min(delz, DomainWidth[2] - delz);
      }

      for (j = 0; j < GridDimension[1]; j++) {
        dely = (GridRank > 1)
                   ? std::fabs(CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1])
                   : FLOAT(0.0);
        if (periodic_axis[1]) {
          dely = enzo::min(dely, DomainWidth[1] - dely);
        }

        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = std::fabs(CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0]);
          if (periodic_axis[0]) {
            delx = enzo::min(delx, DomainWidth[0] - delx);
          }

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 < radius * radius) {
            BaryonField[ColorField][index] = BaryonField[DensNum][index];

            CellsModified++;
            CellsModified2++;

          }  // END if inside radius

        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
    enzo::print(stderr, "CellsModified: {}\n", CellsModified2);
  }

  /* Now it's done, unmark. */

  //cstar->FeedbackFlag = NO_FEEDBACK;

  return SUCCESS;
}
