/***********************************************************************
/
/  CALCULATE FEEDBACK SPHERE PARAMETERS
/
/  written by: John Wise
/  date:       March, 2009
/  modified1: Ji-hoon Kim
/             July, 2009
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"
#include "StarTypeDescriptors.h"
#include "star/PopIIINSMPhysics.h"

/* Purpose & Pipeline Role:
   Computes spherical feedback parameters (Radius, EjectaDensity, EjectaThermalEnergy,
   EjectaMetalDensity, and SphereCheck) for a Star particle according to FeedbackFlag
   immediately prior to grid deposition in the star-feedback pipeline.

   Governing Physics & Discretization:
   - SUPERNOVA: Analytic Pop III CCSN/hypernova/PISN yield & energy via
     ComputeClassicPopIIISNAnalytic inside uniform sphere R = max(PopIIISupernovaRadius,
     3.5*dx), preserving full stellar Mass in EjectaDensity.
   - STROEMGREN: Whalen et al. (2004) ionized birth H II region (R = max(50 pc, 1.5*dx),
     n = 1 cm^-3, T = 20000 K, mu = 0.6).
   - CONT_SUPERNOVA: Pop II cluster SNe over 16 Myr (or gamma-like (t/t_dyn)*exp(-t/t_dyn)
     over 5*t_dyn when StarClusterUnresolvedModel is active) within R = max(StarClusterSNRadius,
     2*dx); sets SphereCheck = false when clamped to 2*dx.
   - MBH_THERMAL / MBH_JETS: Continuous AGN feedback from last_accretion_rate [Msun/s]
     with radiative efficiency and coupling factors inside R = max(MBHFeedbackThermalRadius,
     2*dx). Note: MBH_THERMAL outputs energy density (code units, recalibrated later)
     unless CONSTANT_SPECIFIC is defined, whereas MBH_JETS outputs specific energy.

   Algorithm Steps:
   - Step 1: Initialize output parameters and compute StarLevelCellWidth [code length].
   - Step 2: Dispatch on FeedbackFlag to compute physical ejecta volume V = (4/3)*pi*R^3,
     code ejecta/metal densities, and code thermal energy (or energy density).
   - Step 3: Guard MBH thermal energy against NaN when accretion rate or density vanishes.

   Residency & Invariants:
   Host-only scalar calculation; inputs RootCellWidth, SNe_dt, dtForThisStar, Time, and
   unit factors are in code/CGS units without mutating grid baryon fields. */
void Star::CalculateFeedbackParameters(Real &Radius, Real RootCellWidth, Real SNe_dt,
                                       double &EjectaDensity, double &EjectaThermalEnergy,
                                       double &EjectaMetalDensity, Real DensityUnits,
                                       Real LengthUnits, Real TemperatureUnits, Real TimeUnits,
                                       Real VelocityUnits, Real dtForThisStar, FLOAT Time,
                                       bool &SphereCheck) {
  // Parameters for the Stroemgren sphere in Whalen et al. (2004)
  const Real BirthRadius = 50;           // pc
  const Real WhalenTemperature = 20000;  // K
  const Real WhalenDensity = 1;          // cm^-3

  Real StarLevelCellWidth, tdyn, frac;
  double EjectaVolume = 0.0, SNEnergy = 0.0, Delta_SF = 0.0, MetalMass = 0.0;
  Real mdot;

  // Step 1: Initialize outputs and evaluate local grid cell width at star AMR level.
  SphereCheck = true;
  Radius = 0.0;
  EjectaDensity = 0.0;
  EjectaThermalEnergy = 0.0;
  EjectaMetalDensity = 0.0;
  StarLevelCellWidth = RootCellWidth / powf(Real(RefineBy), Real(this->level));

  // Step 2: Dispatch on FeedbackFlag to compute sphere radius and ejecta quantities.
  switch (this->FeedbackFlag) {
    case SUPERNOVA:  // Single thermal bubble of SN feedback
      Radius = PopIIISupernovaRadius * pc_cm / LengthUnits;
      Radius = enzo::max(Radius, 3.5 * StarLevelCellWidth);
      EjectaVolume = 4.0 / 3.0 * pi * pow(Radius * LengthUnits, 3);
      EjectaDensity = Mass * SolarMass / EjectaVolume / DensityUnits;

      {
        double ejecta_msun_unused = 0.0;
        double remnant_msun_unused = 0.0;
        auto rem_kind_unused = enzo::star::PopIIIRemnantKind::kNone;
        bool is_pisn_unused = false;
        enzo::star::ComputeClassicPopIIISNAnalytic(
            static_cast<double>(this->Mass), PopIIIUseHypernova == TRUE,
            /*subtract_remnant_mass=*/false, SNEnergy, MetalMass, ejecta_msun_unused,
            remnant_msun_unused, rem_kind_unused, is_pisn_unused,
            enzo::star::GlobalPopIIINSMParams());
        EjectaMetalDensity = MetalMass * SolarMass / EjectaVolume / DensityUnits;
      }
      EjectaThermalEnergy = SNEnergy / (Mass * SolarMass) / VelocityUnits / VelocityUnits;

      // Exaggerate influence radius because the blastwave will enter
      // into some of the surrounding parent grids within the next
      // timestep if we inject the energy into a small radius.
      Radius *= 1.0;

#define DEBUG
#ifdef DEBUG
      if (MyProcessorNumber == ROOT_PROCESSOR)
        if (Radius > 10 * PopIIISupernovaRadius * pc_cm / LengthUnits) {
          enzo::print("WARNING: Inserting PISN into a large radius!  {:g} pc\n",
                      Radius * LengthUnits / pc_cm);
        }
#endif

      break;

    case STROEMGREN:
      Radius = BirthRadius * pc_cm / LengthUnits;
      Radius = enzo::max(Radius, 1.5 * StarLevelCellWidth);
      EjectaDensity = WhalenDensity * mh / DensityUnits;
      EjectaThermalEnergy = WhalenTemperature / (TemperatureUnits * (Gamma - 1.0) * 0.6);
      break;

    case FORMATION:
      Radius = 0;
      break;

    case CONT_SUPERNOVA:
      // Inject energy into a sphere
      Radius = StarClusterSNRadius * pc_cm / LengthUnits;
      if (Radius < 2 * StarLevelCellWidth) {
        Radius = 2 * StarLevelCellWidth;
        SphereCheck = false;
      }

      // Release SNe energy constantly over 16 Myr (t = 4-20 Myr), which is defined in Star_SetFeedbackFlag.C.
      //Delta_SF = StarMassEjectionFraction * Mass * SNe_dt * TimeUnits / (16.0*Myr);
      if (StarClusterUnresolvedModel) {
        // lifetime = 5*tdyn
        tdyn = 0.2 * LifeTime;
        frac = (Time - BirthTime) / tdyn;
        Delta_SF = dtForThisStar * StarMassEjectionFraction * (Mass / tdyn) * frac * exp(-frac);
        //      if (debug)
        //	printf("Star %" ISYM ": Delta_SF = %g, Mass = %g, frac = %g (%f %f)\n",
        //	       Identifier, Delta_SF, Mass, frac, Time, BirthTime);
      } else {
        Delta_SF = StarMassEjectionFraction * Mass * dtForThisStar * TimeUnits / (16.0 * Myr_s);
      }
      EjectaVolume = 4.0 / 3.0 * pi * pow(Radius * LengthUnits, 3);
      EjectaDensity = Delta_SF * SolarMass / EjectaVolume / DensityUnits;
      EjectaMetalDensity = EjectaDensity * StarMetalYield;
      EjectaThermalEnergy = StarClusterSNEnergy / SolarMass / (VelocityUnits * VelocityUnits);
      break;

    case MBH_THERMAL:
      if (this->type != MBH)
        ENZO_FAIL("Applying MBH_THERMAL feedback to non-MBH particle!");

      /* find mdot */
      mdot = isnan(this->last_accretion_rate) ? 0.0 : this->last_accretion_rate;

      /* Inject energy into a sphere */
      Radius = MBHFeedbackThermalRadius * pc_cm / LengthUnits;
      Radius = enzo::max(Radius, 2 * StarLevelCellWidth);

      /* Only EjectaVolume is in physical units; all others are in code units. */
      EjectaVolume = 4.0 / 3.0 * PI * pow(Radius * LengthUnits, 3);
      EjectaDensity = mdot * SolarMass * dtForThisStar * TimeUnits *
                      MBHFeedbackMassEjectionFraction / EjectaVolume / DensityUnits;
      EjectaMetalDensity = EjectaDensity * MBHFeedbackMetalYield;

      /* When injected energy is uniform throughout the volume;
       The unit of EjectaThermalEnergy is ergs/cm3 = (cm^2/s^2) * (g/cm3).
       This value will be recalibrated in RecalibrateMFTR */
      EjectaThermalEnergy = MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency * mdot *
                            SolarMass * clight * clight * dtForThisStar * TimeUnits / EjectaVolume /
                            DensityUnits / (VelocityUnits * VelocityUnits);

#ifdef CONSTANT_SPECIFIC
      /* When injected energy is proportional to the cell mass;
       The unit of EjectaThermalEnergy is ergs/g = cm^2/s^2. */
      EjectaThermalEnergy = MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency * mdot *
                            SolarMass * clight * clight * dtForThisStar * TimeUnits /
                            (4.0 / 3.0 * PI * pow(-MBHFeedbackThermalRadius, 3) * SolarMass) /
                            (VelocityUnits * VelocityUnits);
#endif

#ifdef SEDOV_TEST
      // For Sedov test, here the unit of EjectaThermalEnergy is ergs/cm^3.
      //    EjectaDensity = 0.0;
      //    EjectaThermalEnergy = 1.0e50 /
      //      EjectaVolume / DensityUnits / (VelocityUnits * VelocityUnits);

      // For Ostriker & McKee test (the continuous energy injection case, variation of Sedov test)
      EjectaDensity = 0.0;
      EjectaThermalEnergy = 1.0e40 * dtForThisStar * TimeUnits / EjectaVolume / DensityUnits /
                            (VelocityUnits * VelocityUnits);
#endif

      // Step 3: Guard against NaN energy when accretion rate vanishes.
      if (isnan(EjectaThermalEnergy))
        EjectaThermalEnergy = 0.0;

      break;

    case MBH_JETS:
      if (this->type != MBH)
        ENZO_FAIL("Applying MBH_JETS feedback to non-MBH particle!");

      /* find mdot */
      mdot = isnan(this->last_accretion_rate) ? 0.0 : this->last_accretion_rate;

      /* Inject energy into a sphere */
      Radius = MBHFeedbackThermalRadius * pc_cm / LengthUnits;
      Radius = enzo::max(Radius, 2 * StarLevelCellWidth);

      /* Release MBH-AGN thermal energy constantly. 
       Only EjectaVolume is in physical units; all others are in code units. */
      EjectaVolume = 4.0 / 3.0 * PI * pow(Radius * LengthUnits, 3);
      EjectaDensity = mdot * SolarMass * dtForThisStar * TimeUnits *
                      MBHFeedbackMassEjectionFraction / EjectaVolume / DensityUnits;
      EjectaMetalDensity = EjectaDensity * MBHFeedbackMetalYield;

      /* Now calculate the feedback parameter based on mdot estimated above.  
       The unit of EjectaThermalEnergy is ergs/g = cm^2/s^2. */
      EjectaThermalEnergy = MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency * mdot *
                            SolarMass * clight * clight * dtForThisStar * TimeUnits /
                            (EjectaDensity * DensityUnits) / EjectaVolume /
                            (VelocityUnits * VelocityUnits);
      // Step 3: Guard against NaN specific energy when mdot or EjectaDensity vanishes.
      if (isnan(EjectaThermalEnergy))
        EjectaThermalEnergy = 0.0;

      break;

  }  // ENDSWITCH FeedbackFlag

  //    fprintf(stdout, "star::CFP:  EjectaThermalEnergy = %g, EjectaDensity = %g,
  //                Radius = %g, mdot = %g, dtForThisStar = %g\n",
  //    	    EjectaThermalEnergy, EjectaDensity, Radius, mdot, dtForThisStar);

  return;
}
