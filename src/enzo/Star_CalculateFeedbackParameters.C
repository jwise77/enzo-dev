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

Eint search_lower_bound(Real *arr, Real value, Eint low, Eint high, Eint total);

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

  // From Nomoto et al. (2006)
  const Real HypernovaMetals[] = {3.36, 3.53, 5.48, 7.03, 8.59};      // SolarMass
  const Real HypernovaEnergy[] = {10, 10, 20, 25, 30};                // 1e51 erg
  const Real CoreCollapseMetals[] = {3.63, 4.41, 6.71, 8.95, 11.19};  // SolarMass
  const Real CoreCollapseEnergy[] = {1, 1, 1, 1, 1};                  // 1e51 erg

  const Real SNExplosionMass[] = {19.99, 25, 30, 35, 40.01};  // SolarMass
  const Real *SNExplosionMetals =
      (PopIIIUseHypernova == TRUE) ? HypernovaMetals : CoreCollapseMetals;
  const Real *SNExplosionEnergy =
      (PopIIIUseHypernova == TRUE) ? HypernovaEnergy : CoreCollapseEnergy;

  Real StarLevelCellWidth, tdyn, frac;
  double EjectaVolume = 0.0, SNEnergy = 0.0, HeliumCoreMass = 0.0, Delta_SF = 0.0, MetalMass = 0.0;

  Eint bin;
  Real mdot;

  SphereCheck = true;
  Radius = 0.0;
  EjectaDensity = 0.0;
  EjectaThermalEnergy = 0.0;
  EjectaMetalDensity = 0.0;
  StarLevelCellWidth = RootCellWidth / powf(Real(RefineBy), Real(this->level));

  switch (this->FeedbackFlag) {
    case SUPERNOVA:  // Single thermal bubble of SN feedback
      Radius = PopIIISupernovaRadius * pc_cm / LengthUnits;
      Radius = enzo::max(Radius, 3.5 * StarLevelCellWidth);
      EjectaVolume = 4.0 / 3.0 * pi * pow(Radius * LengthUnits, 3);
      EjectaDensity = Mass * SolarMass / EjectaVolume / DensityUnits;

      // pair-instability SNe
      if (enzo::star::IsPISNMass(this->Mass)) {
        HeliumCoreMass = enzo::star::ComputePISNHeliumCoreMass(Mass);
        SNEnergy = enzo::star::ComputePISNEnergyErgs(Mass);
        EjectaMetalDensity = HeliumCoreMass * SolarMass / EjectaVolume / DensityUnits;
      }

      // Type II SNe
      else if (enzo::star::IsTypeIIMass(this->Mass)) {
        if (this->Mass < 20.0) {  // Normal Type II
          SNEnergy = 1e51;
          MetalMass = 0.1077 + 0.3383 * (this->Mass - 11.0);  // Fit to Nomoto+06
        } else {  // Hypernova (should we add the "failed" SNe?)
          bin = search_lower_bound((Real *)SNExplosionMass, this->Mass, 0, 5, 5);
          bin = enzo::min(enzo::max(bin, Eint(0)), Eint(3));
          frac = enzo::min(enzo::max((this->Mass - SNExplosionMass[bin]) /
                                         (SNExplosionMass[bin + 1] - SNExplosionMass[bin]),
                                     Real(0)),
                           Real(1));
          SNEnergy = 1e51 * (SNExplosionEnergy[bin] +
                             frac * (SNExplosionEnergy[bin + 1] - SNExplosionEnergy[bin]));
          MetalMass = (SNExplosionMetals[bin] +
                       frac * (SNExplosionMetals[bin + 1] - SNExplosionMetals[bin]));
        }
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
      if (isnan(EjectaThermalEnergy))
        EjectaThermalEnergy = 0.0;

      break;

  }  // ENDSWITCH FeedbackFlag

  //    fprintf(stdout, "star::CFP:  EjectaThermalEnergy = %g, EjectaDensity = %g,
  //                Radius = %g, mdot = %g, dtForThisStar = %g\n",
  //    	    EjectaThermalEnergy, EjectaDensity, Radius, mdot, dtForThisStar);

  return;
}
