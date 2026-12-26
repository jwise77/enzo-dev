/***********************************************************************
/
/  Apply feedback to the temporary grid for the Smart Star Particles
/  The feedback methods dealt with here are:
/   i) protostellar and supernova feedback,
/   ii) black hole thermal feedback, and
/   iii) black hole bipolar jet feedback.
/
/  Radiative feedback is handled in ActiveParticle_SmartStar::BeforeEvolveLevel.
/
/  written by: John Regan
/  date:       December, 2017
/
/  note: Based on methods originally implemented by Stephen Skory
************************************************************************/

#include "preincludes.h"

#include <cmath>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "Fluxes.h"
#include "GridList.h"
#include "phys_constants.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"
#include "EnzoSubgridKernels.h"
#include "StarTypeDescriptors.h"
#include "Hierarchy.h"
#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"

#define SSDEBUG 0
#define SSFEED_DEBUG 0
#define MAX_TEMPERATURE 1e8
#define RAMPTIME 100000.0  // yrs
#define DENSITY_WEIGHTED 1
#define SINE_WAVE 0
#define IMPOSETHRESHOLD 1
#define THRESHOLDFRACTION 1       // Solar masses ejected per jet event
#define OPENING_ANGLE pi / 360.0  // pi/3.9

Real GetStellarRadius(Real cmass, Real accrate);
int search_lower_bound(Real *arr, Real value, int low, int high, int total);

// Purpose: Applies local SmartStar feedback onto this grid for one particle during
// feedback evaluation on the owning rank (radiative feedback runs in BeforeEvolveLevel).
//
// Governing Physics & References:
//   - Protostellar phase (Age < 1e4 yr): accretion luminosity L_acc = G * M * Mdot / R_*
//     using Hosokawa+ (2011) SMS radii or Smith+ (2011) protostellar radii.
//   - SMS end of life: direct collapse into a black hole (DCBH).
//   - Pop III end of life: PISN disruption, Nomoto et al. (2006) Type II / hypernova
//     interpolation (25% remnant, 75% ejecta), direct collapse, or 3e4 K HII floor when RT
//     is disabled for stars above 500 Msun.
//   - Pop II clusters: continuous SNe from kStarClusterSNeStartMyr to kStarClusterSNeEndMyr.
//   - Black holes: thermal feedback (5% disk coupling, optional MadauFit super-Eddington
//     efficiency, 100 kyr linear ramp) and bipolar supercell jets (pi/360 half-opening).
//
// Algorithm Steps:
//   Step 1: Verify grid ownership, bounding-box overlap, and convert units/field indices.
//   Step 2: Define B-field-preserving internal-energy extract/write helpers.
//   Step 3: Apply protostellar accretion heating or SMS direct-collapse transition.
//   Step 4: Apply Pop III SNe / PISN / HII fallback or Pop II continuous cluster SNe.
//   Step 5: Apply BH thermal feedback (with optional MadauFit super-Eddington scaling).
//   Step 6: Inject BH bipolar jet mass/momentum across supercell edges at fixed B.
//
// Residency & Conservation Invariants:
//   - Host-only read-write access on baryon fields; exits immediately on non-owning ranks.
//   - Jet mass injection preserves magnetic energy and specific internal energy while
//     scaling MultiSpecies proportionally; reserve mass keeps >= THRESHOLDFRACTION Msun.
int grid::ApplySmartStarParticleFeedback(ActiveParticleType **ThisParticle) {
  /* Return if this doesn't involve us */
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (SmartStarFeedback == FALSE)
    return SUCCESS;

  ActiveParticleType_SmartStar *SS = static_cast<ActiveParticleType_SmartStar *>(*ThisParticle);

  // From Nomoto et al. (2006)
  static constexpr Real HypernovaMetals[5] = {3.36, 3.53, 5.48, 7.03, 8.59};      // Msun
  static constexpr Real HypernovaEnergy[5] = {10, 10, 20, 25, 30};                // 1e51 erg
  static constexpr Real CoreCollapseMetals[5] = {3.63, 4.41, 6.71, 8.95, 11.19};  // Msun
  static constexpr Real CoreCollapseEnergy[5] = {1, 1, 1, 1, 1};                  // 1e51 erg
  static Real SNExplosionMass[5] = {19.99, 25.0, 30.0, 35.0, 40.01};              // Msun
  const Real *SNExplosionMetals =
      (PopIIIUseHypernova == TRUE) ? HypernovaMetals : CoreCollapseMetals;
  const Real *SNExplosionEnergy =
      (PopIIIUseHypernova == TRUE) ? HypernovaEnergy : CoreCollapseEnergy;

  /* Set the units before computing the required feedback radius. */
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               this->ReturnTime()) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  /* Check whether the cube that circumscribes the feedback zone intersects with this grid */
  FLOAT *pos = SS->ReturnPosition();
  const FLOAT fb_radius =
      SS->ComputeFeedbackRadius(this->ReturnTime(), this->CellWidth[0][0], LengthUnits, TimeUnits);
  const FLOAT rad = enzo::max(FLOAT(1.2) * fb_radius, SS->AccretionRadius);
  if ((GridLeftEdge[0] > pos[0] + rad) || (GridRightEdge[0] < pos[0] - rad) ||
      (GridLeftEdge[1] > pos[1] + rad) || (GridRightEdge[1] < pos[1] - rad) ||
      (GridLeftEdge[2] > pos[2] + rad) || (GridRightEdge[2] < pos[2] - rad))
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  const Real dx = static_cast<Real>(this->CellWidth[0][0]);
  const Real dt = static_cast<Real>(this->ReturnTimeStep());

  const double MassUnits = DensityUnits * enzo::pow(LengthUnits, 3);
  const double MassConversion = static_cast<double>(dx * dx * dx) * MassUnits;  // g per code dens

  // Step 1: Resolve code-to-CGS mass factor and baryon field indices on the owning grid.
  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  // Step 2: Shared cell-level EOS helpers keep magnetic energy fixed during jet mass
  // addition and co-update GasEnergy and TotalEnergy under DualEnergyFormalism.
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool use_dual = (GENum >= 0 && DualEnergyFormalism != 0);
  auto cell_old_ge = [&](int idx, Real rho_old) -> Real {
    const Real vx = this->BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? this->BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? this->BaryonField[Vel3Num][idx] : Real(0);
    const Real bx = is_mhd ? this->BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? this->BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? this->BaryonField[B3Num][idx] : Real(0);
    const Real ge_field = use_dual ? this->BaryonField[GENum][idx] : Real(0);
    return enzo::eos::extract_internal_energy(this->BaryonField[TENum][idx], ge_field, rho_old, vx,
                                              vy, vz, bx, by, bz, use_dual, is_mhd, is_zeus);
  };
  auto cell_write_energy = [&](int idx, Real rho_new, Real ge_val) {
    const Real vx = this->BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? this->BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? this->BaryonField[Vel3Num][idx] : Real(0);
    const Real bx = is_mhd ? this->BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? this->BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? this->BaryonField[B3Num][idx] : Real(0);
    Real *ge_ptr = use_dual ? &this->BaryonField[GENum][idx] : nullptr;
    enzo::eos::update_mass_and_thermal_at_fixed_B(rho_new, vx, vy, vz, bx, by, bz, ge_val,
                                                  this->BaryonField[TENum][idx], ge_ptr, use_dual,
                                                  is_mhd, is_zeus);
  };

  // Optional chemical species indices scaled proportionally when jet mass is added.
  enzo::subgrid::SpeciesIndices sp;
  if (MultiSpecies) {
    if (this->IdentifySpeciesFields(sp.de, sp.hi, sp.hii, sp.hei, sp.heii, sp.heiii, sp.hm, sp.h2i,
                                    sp.h2ii, sp.di, sp.dii, sp.hdi) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }
  }

  /***********************************************************************
                STELLAR THERMAL FEEDBACK & SUPERNOVAE
  ************************************************************************/

  const FLOAT Time = this->ReturnTime();
  const Real Age = static_cast<Real>(Time - SS->BirthTime);

  // Step 3: Protostellar accretion luminosity heating for young Pop III and SMS sources.
  /* Protostellar feedback from accretion luminosity for Pop III and SMS */
  constexpr Real ProtostellarLifetime = 1e4;  // yr
  if ((SS->ParticleClass == SMS || SS->ParticleClass == POPIII) &&
      (Age < ProtostellarLifetime * yr_s / TimeUnits)) {
    const double StellarMass = SS->Mass * MassConversion / SolarMass;  // Msun
    if (fb_radius <= FLOAT(0.0) || StellarMass <= 0.0) {
      return SUCCESS;
    }
    Real AccretionRate = SS->CurrentAccretionRate() * MassUnits / (SolarMass * TimeUnits);
    AccretionRate = enzo::max(AccretionRate, tiny_number);
    Real StarRadius = 0.0;
    if (SS->ParticleClass == SMS) {
      // Hosokawa+ (2011) in Rsun for SMSs
      StarRadius = static_cast<Real>(2600.0 * std::sqrt(StellarMass / 100.0));
    } else {
      // Smith+ (2011) in Rsun for normal protostars (expects Msun/yr)
      StarRadius =
          GetStellarRadius(static_cast<Real>(StellarMass), AccretionRate * static_cast<Real>(yr_s));
    }
    StarRadius = enzo::max(StarRadius, Real(1e-3));
    /* Volumetric code energy density: u_ej = (L_acc * dt_cgs / V_fb_cgs) / (rho_u * v_u^2). */
    const double L_acc_cgs = GravConst * (StellarMass * SolarMass) *
                             (static_cast<double>(AccretionRate) * SolarMass) /
                             (static_cast<double>(StarRadius) * SolarRadius);
    const double E_tot_cgs = L_acc_cgs * static_cast<double>(dt) * TimeUnits;
    const double V_fb_cgs =
        (4.0 / 3.0) * pi * std::pow(static_cast<double>(fb_radius * LengthUnits), 3);
    const Real EjectaDensity = 0.0;
    const Real EjectaMetalDensity = 0.0;
    const Real EjectaThermalEnergy =
        static_cast<Real>((E_tot_cgs / V_fb_cgs) / (DensityUnits * VelocityUnits * VelocityUnits));
    return this->ApplySphericalFeedbackToGrid(ThisParticle, EjectaDensity, EjectaThermalEnergy,
                                              EjectaMetalDensity, fb_radius);
  }

  /* SMS directly collapses into a DCBH at end of life */
  if (SS->ParticleClass == SMS) {
    if (Age > SS->RadiationLifetime && Age * TimeUnits / Myr_s > 1e-3) {
      SS->ParticleClass = BH;
      SS->StellarAge = SS->RadiationLifetime;
      SS->RadiationLifetime = 1e20;
      if (debug) {
        enzo::print("{}: DCBH Created: ParticleClass={} StellarAge={:f} Myr Lifetime={:f} Myr\n",
                    __FUNCTION__, SS->ParticleClass, SS->StellarAge * TimeUnits / Myr_s,
                    SS->RadiationLifetime * TimeUnits / Myr_s);
      }
    }
    return SUCCESS;
  }

  // Step 4: Pop III end-of-life supernova / direct collapse or non-RT HII thermal floor.
  /* Pop III end-of-life supernova / direct collapse or non-RT >500 Msun thermal HII fallback */
  if (SS->ParticleClass == POPIII) {
    const double StellarMass = SS->Mass * MassConversion / SolarMass;
    if (Age > SS->RadiationLifetime && Age * TimeUnits / Myr_s > 1e-3) {
      FLOAT Radius = PopIIISupernovaRadius * pc_cm / LengthUnits;
      const FLOAT StarLevelCellWidth = this->CellWidth[0][0];
      Radius = enzo::max(Radius, FLOAT(3.5) * StarLevelCellWidth);
      const double EjectaVolume =
          (4.0 / 3.0) * pi * std::pow(static_cast<double>(Radius * LengthUnits), 3);
      Real EjectaMetalDensity = 0.0;
      Real EjectaThermalEnergy = 0.0;

      if (enzo::star::IsPISNMass(StellarMass)) {
        const Real EjectaDensity =
            static_cast<Real>(StellarMass * SolarMass / EjectaVolume / DensityUnits);
        const double HeliumCoreMass = enzo::star::ComputePISNHeliumCoreMass(StellarMass);
        const double SNEnergy = enzo::star::ComputePISNEnergyErgs(StellarMass);
        EjectaMetalDensity =
            static_cast<Real>(HeliumCoreMass * SolarMass / EjectaVolume / DensityUnits);
        EjectaThermalEnergy =
            static_cast<Real>(SNEnergy / (StellarMass * SolarMass) / VelocityUnits / VelocityUnits);
        SS->WillDelete = TRUE;
        this->ApplySphericalFeedbackToGrid(ThisParticle, EjectaDensity, EjectaThermalEnergy,
                                           EjectaMetalDensity, Radius);
      } else if (enzo::star::IsTypeIIMass(StellarMass)) {
        double SNEnergy = 1e51;
        double MetalMass = 0.0;
        if (StellarMass < 20.0) {
          SNEnergy = 1e51;
          MetalMass = 0.1077 + 0.3383 * (StellarMass - 11.0);  // Fit to Nomoto+06
        } else {
          int bin = search_lower_bound(SNExplosionMass, static_cast<Real>(StellarMass), 0, 5, 5);
          bin = enzo::min(enzo::max(bin, int(0)), int(3));
          const Real frac = (static_cast<Real>(StellarMass) - SNExplosionMass[bin]) /
                            (SNExplosionMass[bin + 1] - SNExplosionMass[bin]);
          SNEnergy = 1e51 * (SNExplosionEnergy[bin] +
                             frac * (SNExplosionEnergy[bin + 1] - SNExplosionEnergy[bin]));
          MetalMass =
              SNExplosionMetals[bin] + frac * (SNExplosionMetals[bin + 1] - SNExplosionMetals[bin]);
        }
        /* Split progenitor into compact remnant (25%) and SN ejecta (75%) to conserve mass. */
        const double RemnantMass = 0.25 * StellarMass;
        const double EjectaMass = StellarMass - RemnantMass;
        MetalMass = enzo::min(MetalMass, EjectaMass);
        SS->Mass = static_cast<Real>(RemnantMass * SolarMass / MassConversion);
        SS->oldmass = SS->Mass;
        SS->StellarAge = SS->RadiationLifetime;
        SS->RadiationLifetime = 1e20;
        const Real EjectaDensity =
            static_cast<Real>(EjectaMass * SolarMass / EjectaVolume / DensityUnits);
        EjectaMetalDensity = static_cast<Real>(MetalMass * SolarMass / EjectaVolume / DensityUnits);
        EjectaThermalEnergy =
            static_cast<Real>(SNEnergy / (EjectaMass * SolarMass) / VelocityUnits / VelocityUnits);
        this->ApplySphericalFeedbackToGrid(ThisParticle, EjectaDensity, EjectaThermalEnergy,
                                           EjectaMetalDensity, Radius);
        SS->ParticleClass = BH;
      } else {
        /* Direct collapse to BH */
        SS->ParticleClass = BH;
        SS->StellarAge = SS->RadiationLifetime;
        SS->RadiationLifetime = 1e20;
      }
    } else if (StellarMass > 500.0 &&
               (!RadiativeTransfer || SmartStarStellarRadiativeFeedback == FALSE)) {
      /* Thermal HII region fallback only when radiative transfer / stellar RT feedback is off */
      const Real hii_region_temp = 3e4;
      Real EjectaThermalEnergy = kboltz * hii_region_temp / ((Gamma - Real(1.0)) * Real(0.6) * mh);
      EjectaThermalEnergy /= (VelocityUnits * VelocityUnits);
      EjectaThermalEnergy = -EjectaThermalEnergy;  // negative => set internal energy floor
      this->ApplySphericalFeedbackToGrid(ThisParticle, Real(0.0), EjectaThermalEnergy, Real(0.0),
                                         fb_radius);
    }
    return SUCCESS;
  }

  /* Pop II star cluster continuous supernova feedback (4 Myr to 20 Myr) */
  if (SS->ParticleClass == POPII) {
    const double AgeInMyr = static_cast<double>(Age) * TimeUnits / Myr_s;
    if (AgeInMyr > enzo::star::kStarClusterSNeStartMyr &&
        AgeInMyr < enzo::star::kStarClusterSNeEndMyr) {
      const FLOAT StarLevelCellWidth = this->CellWidth[0][0];
      FLOAT PopIIRadius =
          enzo::max(static_cast<FLOAT>(SS->InfluenceRadius), FLOAT(2.0) * StarLevelCellWidth);
      const Real dtForThisStar = this->ReturnTimeStep();
      const double StellarMass = SS->Mass * MassConversion / SolarMass;
      const double sn_window_s =
          (enzo::star::kStarClusterSNeEndMyr - enzo::star::kStarClusterSNeStartMyr) * Myr_s;
      double Delta_SF =
          StarMassEjectionFraction * StellarMass * dtForThisStar * TimeUnits / sn_window_s;
      Delta_SF = enzo::min(Delta_SF, 0.5 * StellarMass);
      if (Delta_SF > 0.0) {
        const double EjectaVolume =
            (4.0 / 3.0) * pi * std::pow(static_cast<double>(PopIIRadius * LengthUnits), 3);
        const Real EjectaDensity =
            static_cast<Real>(Delta_SF * SolarMass / EjectaVolume / DensityUnits);
        const Real EjectaMetalDensity = EjectaDensity * StarMetalYield;
        const Real EjectaThermalEnergy =
            static_cast<Real>(StarClusterSNEnergy / SolarMass / (VelocityUnits * VelocityUnits));
        this->ApplySphericalFeedbackToGrid(ThisParticle, EjectaDensity, EjectaThermalEnergy,
                                           EjectaMetalDensity, PopIIRadius);

        /* Isotropic mass loss carries away Delta_M * v_star, leaving cluster velocity unchanged. */
        SS->Mass -= Delta_SF * SolarMass / MassConversion;
        SS->oldmass = SS->Mass;
      }
    }
    return SUCCESS;
  }

  /* Black Hole thermal and bipolar jet feedback */
  if (SS->ParticleClass == BH) {
    if (SmartStarBHFeedback == FALSE)
      return SUCCESS;

    // Step 5: Thermal BH feedback with 5% disk coupling and optional super-Eddington cap.
    /***********************************************************************
                                MBH_THERMAL
    ************************************************************************/
    if (SmartStarBHThermalFeedback == TRUE) {
      const Real mdot = SS->CurrentAccretionRate();  // CodeMass/CodeTime
      if (mdot > Real(0.0)) {
        // Compute radiative efficiency eta/(1-eta), spherical volume, and Eddington rate.
        Real epsilon = SS->eta_disk / (Real(1.0) - SS->eta_disk);
        const double accrate = mdot * MassUnits / (SolarMass * TimeUnits) * yr_s;  // Msun/yr
        const double mdot_cgs = mdot * MassUnits / TimeUnits;                      // g/s
        const FLOAT MBHRadius =
            enzo::max(static_cast<FLOAT>(SS->InfluenceRadius), SS->AccretionRadius);
        const FLOAT EjectaVolume = (4.0 / 3.0) * PI * enzo::pow(MBHRadius, 3);
        const double BHMass = SS->ReturnMass() * MassConversion / SolarMass;
        const double eddrate =
            enzo::subgrid::ComputeEddingtonAccretionRateCGS(BHMass * SolarMass, SS->eta_disk) *
            yr_s / SolarMass;  // Msun/yr

        // Replace thin-disk efficiency with MadauFit luminosity above Eddington rate.
        if (SmartStarSuperEddingtonAdjustment == TRUE && accrate > eddrate) {
          const Real mue = 1.22, a = 0.7;
          const double Ledd =
              4.0 * M_PI * GravConst * BHMass * SolarMass * mh * mue * clight / sigma_thompson;
          const double medddot = 16.0 * Ledd / (clight * clight);
          const double LSuperEdd = Ledd * MadauFit(a, accrate * SolarMass / yr_s, medddot);
          epsilon = static_cast<Real>(LSuperEdd / (mdot_cgs * clight * clight));
        }

        // Spread coupled disk energy across sphere cells; rho_ej = -1 marks thermal-only.
        const Real SmartStarDiskEnergyCoupling = 0.05;
        const Real NumCells = static_cast<Real>(EjectaVolume / (dx * dx * dx));
        Real EjectaThermalEnergy =
            static_cast<Real>(SmartStarDiskEnergyCoupling * epsilon * dt * mdot * clight * clight /
                              (VelocityUnits * VelocityUnits * NumCells));

        const Real BH_Age = static_cast<Real>((Age - SS->StellarAge) * TimeUnits / yr_s);
        if (BH_Age < RAMPTIME) {
          EjectaThermalEnergy *= enzo::max(BH_Age / static_cast<Real>(RAMPTIME), Real(0.0));
        }

        this->ApplySphericalFeedbackToGrid(ThisParticle, Real(-1.0), EjectaThermalEnergy, Real(0.0),
                                           MBHRadius);
      }
    }

    // Step 6: Bipolar jet feedback across supercell edges aligned with accreted spin.
    /***********************************************************************
                                MBH_JETS
    ************************************************************************/
    if (SmartStarBHJetFeedback == TRUE) {
      constexpr int MAX_SUPERCELL_NUMBER = 1000;
      constexpr int SUPERCELL = 1;
      enzo::subgrid::SupercellJetEdge jet_edges[MAX_SUPERCELL_NUMBER];
      int n_cell_inside = 0, n_cell_edge = 0;
      const int ibuff = NumberOfGhostZones;
      const Real costheta = std::cos(OPENING_ANGLE);

      if ((SS->NotEjectedMass + SS->MassToBeEjected) * MassUnits / SolarMass < 1e-10) {
        return SUCCESS;
      }

      // Map particle position to grid indices and require containment inside active zone.
      const int i = static_cast<int>((pos[0] - this->CellLeftEdge[0][0]) / dx);
      const int j = static_cast<int>((pos[1] - this->CellLeftEdge[1][0]) / dx);
      const int k = static_cast<int>((pos[2] - this->CellLeftEdge[2][0]) / dx);

      if (i < ibuff || i > this->GridDimension[0] - ibuff - 1 || j < ibuff ||
          j > this->GridDimension[1] - ibuff - 1 || k < ibuff ||
          k > this->GridDimension[2] - ibuff - 1 || SS->level < MaximumRefinementLevel) {
        return SUCCESS;
      }

      // Fold newly queued jet mass into NotEjectedMass and check Eddington threshold.
      const Real mdot = SS->CurrentAccretionRate();
      const double BHMass = SS->ReturnMass() * MassConversion / SolarMass;
      const double eddrate =
          enzo::subgrid::ComputeEddingtonAccretionRateCGS(BHMass * SolarMass, SS->eta_disk) * yr_s /
          SolarMass;                                                            // Msun/yr
      const double AccretionRate = mdot * MassUnits / (SolarMass * TimeUnits);  // Msun/s
      Real MassEjected = SS->NotEjectedMass + SS->MassToBeEjected;              // code mass
      SS->NotEjectedMass = MassEjected;
      SS->MassToBeEjected = Real(0.0);

#if IMPOSETHRESHOLD
      if (SS->NotEjectedMass * MassUnits / SolarMass <= SS->EjectedMassThreshold) {
        return SUCCESS;
      }
#endif

      const double edd_ratio = (eddrate > 0.0) ? (AccretionRate * yr_s / eddrate) : 0.0;
      if (AccretionRate <= 0.0 || edd_ratio <= 1.0) {
        return SUCCESS;
      }

      // Require a 1-cell interior margin so the 3x3x3 supercell never touches ghosts.
      if (i < ibuff + SUPERCELL || i > this->GridDimension[0] - ibuff - SUPERCELL - 1 ||
          j < ibuff + SUPERCELL || j > this->GridDimension[1] - ibuff - SUPERCELL - 1 ||
          k < ibuff + SUPERCELL || k > this->GridDimension[2] - ibuff - SUPERCELL - 1) {
        return SUCCESS;
      }

      // Retain THRESHOLDFRACTION Msun in reserve and orient jets along accreted L (+z if 0).
#if IMPOSETHRESHOLD
      const Real MassKeptInReserve = enzo::max(
          MassEjected - static_cast<Real>(THRESHOLDFRACTION * SolarMass / MassUnits), Real(0.0));
      MassEjected -= MassKeptInReserve;
#endif

      if (SS->CalculateAccretedAngularMomentum() == FAIL) {
        return FAIL;
      }
      const Real L_x = SS->Accreted_angmom[0];
      const Real L_y = SS->Accreted_angmom[1];
      const Real L_z = SS->Accreted_angmom[2];
      const Real L_s = std::sqrt(L_x * L_x + L_y * L_y + L_z * L_z);
      Real nx_L = 0.0, ny_L = 0.0, nz_L = 1.0;
      if (L_s > tiny_number) {
        nx_L = L_x / L_s;
        ny_L = L_y / L_s;
        nz_L = L_z / L_s;
      }

      // Gather opposing supercell edge cells within half-opening angle pi/360 around L.
      n_cell_edge = enzo::subgrid::CollectSupercellJetEdges(
          i, j, k, this->GetGridDimension(0), this->GetGridDimension(1), SUPERCELL, nx_L, ny_L,
          nz_L, costheta, MAX_SUPERCELL_NUMBER, jet_edges, &n_cell_inside);
      if (n_cell_edge <= 0) {
        return SUCCESS;
      }

      const Real cell_vol = dx * dx * dx;
      const Real rho_jet = MassEjected / (static_cast<Real>(n_cell_edge) * cell_vol);
      const Real MBHJetsVelocity = clight * SmartStarJetVelocity / VelocityUnits;

      const Real BH_Age_yr = static_cast<Real>((Age - SS->StellarAge) * TimeUnits / yr_s);
      if (BH_Age_yr < RAMPTIME) {
        return SUCCESS;
      }

      // Guard against ultra-relativistic speeds before modifying grid baryon fields.
      if (MBHJetsVelocity * VelocityUnits > 0.99 * clight) {
        ENZO_VFAIL(
            "grid::AddFS: MBHJetsVelocity is ultra-relativistic! ({:g}/ {:g}/ {:g}/ {:g} c)\n",
            MBHFeedbackEnergyCoupling, MBHFeedbackRadiativeEfficiency,
            MBHFeedbackMassEjectionFraction, MBHJetsVelocity * VelocityUnits / clight);
      }

      // Inject bipolar mass and momentum at fixed B and specific internal energy oldGE,
      // then scale MultiSpecies fractions proportionally to post/pre density ratio.
      for (int ic = 0; ic < n_cell_edge; ic++) {
        const int index = jet_edges[ic].index;
        const int dir_sign =
            enzo::sign(jet_edges[ic].nx * nx_L + jet_edges[ic].ny * ny_L + jet_edges[ic].nz * nz_L);

        const Real pre_jet_density = this->BaryonField[DensNum][index];
        const Real oldGE = cell_old_ge(index, pre_jet_density);
        const Real post_jet_density = pre_jet_density + rho_jet;

        this->BaryonField[Vel1Num][index] = (pre_jet_density * this->BaryonField[Vel1Num][index] +
                                             rho_jet * dir_sign * nx_L * MBHJetsVelocity) /
                                            post_jet_density;
        this->BaryonField[Vel2Num][index] = (pre_jet_density * this->BaryonField[Vel2Num][index] +
                                             rho_jet * dir_sign * ny_L * MBHJetsVelocity) /
                                            post_jet_density;
        this->BaryonField[Vel3Num][index] = (pre_jet_density * this->BaryonField[Vel3Num][index] +
                                             rho_jet * dir_sign * nz_L * MBHJetsVelocity) /
                                            post_jet_density;

        this->BaryonField[DensNum][index] = post_jet_density;
        cell_write_energy(index, post_jet_density, oldGE);

        const double increase = (pre_jet_density > tiny_number)
                                    ? static_cast<double>(post_jet_density / pre_jet_density)
                                    : 1.0;
        enzo::subgrid::ScaleMultiSpeciesAtCell(this->BaryonField, index, MultiSpecies, sp,
                                               increase);
      }

      // Persist un-ejected reserve mass and floor the next jet ejection threshold.
#if IMPOSETHRESHOLD
      SS->NotEjectedMass = MassKeptInReserve;
      SS->EjectedMassThreshold = enzo::max(static_cast<Real>(THRESHOLDFRACTION), Real(1e-3));
#else
      SS->NotEjectedMass = 0.0;
#endif
    }
  }

  return SUCCESS;
}
