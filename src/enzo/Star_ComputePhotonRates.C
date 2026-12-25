/***********************************************************************
/
/  COMPUTE STELLAR PHOTON EMISSION RATES
/
/  written by: John Wise
/  date:       November, 2005
/  modified1:
/
/  ---------- SPECIES --------
/  0 : HI
/  1 : HeI
/  2 : HeII
/  3 : Lyman-Werner (H2)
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
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"

Real ReturnValuesFromSpectrumTable(Real ColumnDensity, Real dColumnDensity, int mode);
Real CalculateRotationalPhotonRates(Real Mass, Real age, int species);
Real CalculateNonRotationalPhotonRates(Real Mass, Real age, int species);

int Star::ComputePhotonRates(const Real TimeUnits, int &nbins, Real E[], double Q[]) {
  int i;
  double _mass, _age;
  Real x, x2, EnergyFractionLW, MeanEnergy, XrayLuminosityFraction;
  Real EnergyFractionHeI, EnergyFractionHeII;
#ifdef TRANSFER
  double L_UV, cgs_convert;
  Real Mform;
#endif
  for (int b = 0; b < 4; ++b) {
    E[b] = Real(0.0);
    Q[b] = 0.0;
  }

  const int abs_type = enzo::abs(this->type);
  if (abs_type == IndividualStar || abs_type == IndividualStarPopIII) {
    _mass = (this->BirthMass > Real(0.0))
                ? static_cast<double>(this->BirthMass)
                : static_cast<double>((this->Mass < Real(0.1)) ? this->FinalMass : this->Mass);
  } else if (this->Mass < 0.1) {  // Not "born" yet
    _mass = this->FinalMass;
  } else {
    _mass = this->Mass;
  }

  _age = (this->LifeTime > Real(0.0)) ? (this->ReturnAge() / this->LifeTime) : 0.0;

  x = log10(enzo::max((Real)(_mass), Real(1.0e-10)));
  x2 = x * x;

  const auto &indiv_params = enzo::star::GlobalIndividualStarParams();
#ifdef TRANSFER
  const bool rt_raytraced_h2 = !RadiativeTransferOpticallyThinH2;
#else
  const bool rt_raytraced_h2 = false;
#endif

  switch (abs_type) {
      /* Individual Pop III star: Schaerer (2002) or Heger & Woosley (2010) */

    case IndividualStarPopIII: {
      const bool want_ot =
          (indiv_params.fuv_heating != 0 || indiv_params.lw_radiation != 0 ||
           indiv_params.ir_radiation != 0 || rt_raytraced_h2 ||
           !indiv_params.rt_optically_thin_fuv || !indiv_params.rt_optically_thin_ir) &&
          (_mass >= static_cast<double>(indiv_params.ot_radiation_mass));
      if (indiv_params.pop3_radiation_model == 1) {
        const double life_s =
            std::max(static_cast<double>(this->LifeTime) * static_cast<double>(TimeUnits), 1.0);
        const auto hw = enzo::star::ComputePopIIIHegerWoosley2010Rates(_mass, life_s);
        nbins = want_ot ? 8 : 3;
        E[0] = static_cast<Real>(hw.e_hi_ev);
        E[1] = static_cast<Real>(hw.e_hei_ev);
        E[2] = static_cast<Real>(hw.e_heii_ev);
        Q[0] = hw.q_hi_photons_s;
        Q[1] =
            (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? hw.q_hei_photons_s : 0.0;
        Q[2] =
            (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? hw.q_heii_photons_s : 0.0;
        if (want_ot) {
          for (int b = 4; b < 8; ++b) {
            E[b] = Real(0.0);
            Q[b] = 0.0;
          }
          E[3] = static_cast<Real>(LW_photon_energy_eV);
          E[4] = static_cast<Real>(IR_photon_energy_eV);
          E[7] = static_cast<Real>(FUV_photon_energy_eV);
          if (indiv_params.lw_radiation != 0 || rt_raytraced_h2) {
            Q[3] = hw.q_lw_photons_s;
          }
          if (indiv_params.ir_radiation != 0 || !indiv_params.rt_optically_thin_ir) {
            Q[4] = hw.q_ir_photons_s;
          }
          if (indiv_params.fuv_heating != 0) {
            Q[7] = hw.q_fuv_photons_s;
          }
        }
      } else {
        nbins = (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? 3 : 1;
#ifdef TRANSFER
        if (!RadiativeTransferOpticallyThinH2)
          nbins++;
#endif
        E[0] = 28.0;
        E[1] = 30.0;
        E[2] = 58.0;
        E[3] = static_cast<Real>(LW_photon_energy_eV);
        const Real clamped_m = enzo::max(enzo::min(static_cast<Real>(_mass), Real(500)), Real(5));
        const Real xm = log10(clamped_m);
        enzo::star::ComputePopIIISchaererRates(clamped_m, xm, xm * xm, Q);
        if (nbins == 2) {
          E[1] = E[3];
          Q[1] = Q[3];
        }
        if (indiv_params.fuv_heating != 0 &&
            _mass >= static_cast<double>(indiv_params.ot_radiation_mass)) {
          const double life_s =
              std::max(static_cast<double>(this->LifeTime) * static_cast<double>(TimeUnits), 1.0);
          const auto hw = enzo::star::ComputePopIIIHegerWoosley2010Rates(_mass, life_s);
          for (int b = 4; b < 8; ++b) {
            E[b] = Real(0.0);
            Q[b] = 0.0;
          }
          nbins = 8;
          if (!(PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly)) {
            Q[1] = 0.0;
            Q[2] = 0.0;
          }
          E[7] = static_cast<Real>(FUV_photon_energy_eV);
          Q[7] = hw.q_fuv_photons_s;
        }
      }
      break;
    }

      /* Individual metal-enriched star: OSTAR2002 + bounded Planck blackbody fallback */

    case IndividualStar: {
      this->EnsureIndividualStarProperties();
      auto &ostar = enzo::star::Ostar2002Table::instance();
      if (indiv_params.blackbody_only == 0 && !ostar.is_loaded()) {
        ENZO_FAIL(
            "Ostar2002Table not loaded; EnsureIndividualStarTablesInitialized(true) must run "
            "collectively in StarParticleInitialize.\n");
      }
      const double teff_k = this->GetTeffKValue();
      const double rad_cm = this->GetRadiusCmValue();
      const double grav_cgs = this->GetSurfaceGravityCgsValue();
      const double z_met = static_cast<double>(this->Metallicity);
      const auto rates = ostar.evaluate_bands(teff_k, rad_cm, grav_cgs, z_met, indiv_params);

      nbins = 3;
      if (_mass >= static_cast<double>(indiv_params.ionizing_radiation_min_mass)) {
        E[0] = static_cast<Real>(rates.e_hi_ev);
        E[1] = static_cast<Real>(rates.e_hei_ev);
        E[2] = static_cast<Real>(rates.e_heii_ev);
        Q[0] = rates.q_hi_photons_s;
        Q[1] = RadiativeTransferHydrogenOnly ? 0.0 : rates.q_hei_photons_s;
        Q[2] = RadiativeTransferHydrogenOnly ? 0.0 : rates.q_heii_photons_s;
      }

      const bool want_ot =
          (indiv_params.fuv_heating != 0 || indiv_params.lw_radiation != 0 ||
           indiv_params.ir_radiation != 0 || rt_raytraced_h2 ||
           !indiv_params.rt_optically_thin_fuv || !indiv_params.rt_optically_thin_ir) &&
          (_mass >= static_cast<double>(indiv_params.ot_radiation_mass));
      if (want_ot) {
        for (int b = 4; b < 8; ++b) {
          E[b] = Real(0.0);
          Q[b] = 0.0;
        }
        nbins = 8;
        E[3] = static_cast<Real>(LW_photon_energy_eV);
        E[4] = static_cast<Real>(IR_photon_energy_eV);
        E[7] = static_cast<Real>(FUV_photon_energy_eV);
        if (indiv_params.lw_radiation != 0 || rt_raytraced_h2) {
          Q[3] = rates.q_lw_photons_s;
        }
        if (indiv_params.ir_radiation != 0 || !indiv_params.rt_optically_thin_ir) {
          Q[4] = rates.q_ir_photons_s;
        }
        if (indiv_params.fuv_heating != 0) {
          Q[7] = rates.q_fuv_photons_s;
        }
      }
      break;
    }

    case IndividualStarWD:
    case IndividualStarRemnant:
    case IndividualStarUnresolved:
      nbins = 0;
      break;

      /* Luminosities from Schaerer (2002) */

    case PopIII:
      nbins = (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? 3 : 1;
#ifdef TRANSFER
      if (!RadiativeTransferOpticallyThinH2)
        nbins++;
#endif
      E[0] = 28.0;
      E[1] = 30.0;
      E[2] = 58.0;
      E[3] = 12.8;
      _mass = enzo::max(enzo::min((Real)(_mass), 500), 5);

      if (PopIIIRotating == 0) {
        enzo::star::ComputePopIIISchaererRates(_mass, x, x2, Q);
      }

      else if (PopIIIRotating == 1 || PopIIIRotating == 2) {
        if (_mass > 5 && _mass < 9) {
          enzo::star::ComputePopIIISchaererRates(_mass, x, x2, Q);
        } else if (_mass >= 9 && _mass <= 120) {
          if (PopIIIRotating == 1) {
            if (_age <= 0.8) {
              Q[0] = pow(10.0, CalculateRotationalPhotonRates(_mass, _age, 0));
              Q[1] = pow(10.0, CalculateRotationalPhotonRates(_mass, _age, 1));
              Q[2] = pow(10.0, CalculateRotationalPhotonRates(_mass, _age, 2));
            } else {
              Q[0] = pow(10.0, CalculateRotationalPhotonRates(_mass, 0.8, 0));
              Q[1] = pow(10.0, CalculateRotationalPhotonRates(_mass, 0.8, 1));
              Q[2] = pow(10.0, CalculateRotationalPhotonRates(_mass, 0.8, 2));
            }
          } else if (PopIIIRotating == 2) {
            if (_age <= 0.8) {
              Q[0] = pow(10.0, CalculateNonRotationalPhotonRates(_mass, _age, 0));
              Q[1] = pow(10.0, CalculateNonRotationalPhotonRates(_mass, _age, 1));
              Q[2] = pow(10.0, CalculateNonRotationalPhotonRates(_mass, _age, 2));
            } else {
              Q[0] = pow(10.0, CalculateNonRotationalPhotonRates(_mass, 0.8, 0));
              Q[1] = pow(10.0, CalculateNonRotationalPhotonRates(_mass, 0.8, 1));
              Q[2] = pow(10.0, CalculateNonRotationalPhotonRates(_mass, 0.8, 2));
            }
          }
          Q[3] = pow(10.0, 44.03 + 4.59 * x - 0.77 * x2);
        }
      } else {
        for (i = 0; i < 4; i++)
          Q[i] = 0.0;
      }
      if (nbins == 2) {
        // Helium ionization off and !RadiativeTransferOpticallyThinH2: pack LW into slot 1
        // while keeping slot 3 populated for legacy index-[3] callers.
        E[1] = E[3];
        Q[1] = Q[3];
      }
      break;

      /* Average energy from Schaerer (2003) */

    case PopII:
      nbins = (StarClusterHeliumIonization && !RadiativeTransferHydrogenOnly) ? 3 : 1;
#ifdef TRANSFER
      if (!RadiativeTransferOpticallyThinH2 && MultiSpecies > 1)
        nbins++;
#endif
      EnergyFractionLW = 1.288;
      EnergyFractionHeI = 0.2951;
      EnergyFractionHeII = 2.818e-4;
      E[0] = 21.62;  // eV (good for a standard, low-Z IMF)
      E[1] = 30.0;
      E[2] = 60.0;
      E[3] = 12.8;
      Q[0] = StarClusterIonizingLuminosity * _mass;
      if (StarClusterHeliumIonization) {
        Q[1] = EnergyFractionHeI * Q[0];
        Q[2] = EnergyFractionHeII * Q[0];
        Q[0] *= 1.0 - EnergyFractionHeI - EnergyFractionHeII;
      } else {
        Q[1] = 0.0;
        Q[2] = 0.0;
      }
      Q[3] = EnergyFractionLW * Q[0];
      if (nbins == 2) {
        // Helium ionization off and !RadiativeTransferOpticallyThinH2: pack LW into slot 1
        // while keeping slot 3 populated for legacy index-[3] callers.
        E[1] = E[3];
        Q[1] = Q[3];
      }
      if (indiv_params.fuv_heating != 0) {
        // IMF-averaged FUV (5.6 - 11.2 eV) to ionizing photon ratio (~3.4 FUV photons at 8.4 eV
        // per ionizing photon for a continuous/ZAMS Pop II stellar population).
        const double q_ion_tot = StarClusterIonizingLuminosity * _mass;
        for (int b = 4; b < 8; ++b) {
          E[b] = Real(0.0);
          Q[b] = 0.0;
        }
        if (nbins < 8) {
          if (nbins == 2) {
            E[1] = 30.0;
            Q[1] = 0.0;
          }
          nbins = 8;
        }
        E[7] = static_cast<Real>(FUV_photon_energy_eV);
        Q[7] = PopII_FUV_to_ionizing_photon_ratio * q_ion_tot;
      }
      break;

      /* Approximation to the multi-color disk and power law of an
       accreting BH (Kuhlen & Madau 2004; Alvarez et al. 2009) */

    case BlackHole:
      nbins = 1;
      XrayLuminosityFraction = 0.43;
      EnergyFractionLW = 1.51e-3;
      MeanEnergy = 93.0;  // eV
      E[0] = 460.0;
      E[1] = 0.0;
      E[2] = 0.0;
      E[3] = 12.8;
      Q[0] = 1.12e66 * PopIIIBHLuminosityEfficiency * XrayLuminosityFraction *
             this->last_accretion_rate / E[0];
      //    Below is wrong!
      //    Q[0] = 3.54e58 * PopIIIBHLuminosityEfficiency * XrayLuminosityFraction *
      //      this->DeltaMass / E[0];
      Q[1] = 0.0;
      Q[2] = 0.0;
      Q[3] = EnergyFractionLW * (E[0] / MeanEnergy) * Q[0];
      break;

      /* Average quasar SED by Sazonov et al.(2004), where associated 
       spectral temperature is 2 keV, for accreting massive BH */

    case MBH:
      nbins = 1;
      XrayLuminosityFraction = 1.0;
      E[0] = 2000.0;  //2keV
      E[1] = 0.0;
      E[2] = 0.0;
      E[3] = 0.0;
      // 1.99e33g/Ms * (3e10cm/s)^2 * 6.24e11eV/ergs = 1.12e66 eV/Ms
      Q[0] = 1.12e66 * MBHFeedbackRadiativeEfficiency * XrayLuminosityFraction *
             this->last_accretion_rate / E[0];
      Q[1] = 0.0;
      Q[2] = 0.0;
      Q[3] = 0.0;

#define NOT_HII_REGION_TEST
#ifdef HII_REGION_TEST
      Q[0] = 1.0e45 * MBHFeedbackRadiativeEfficiency * XrayLuminosityFraction / E[0];
#endif

      //    fprintf(stdout, "star::ComputePhotonRates: this->last_accretion_rate = %g, Q[0]=%g\n",
      //    	    this->last_accretion_rate, Q[0]);

#ifdef TRANSFER

      if (RadiativeTransferTraceSpectrum == TRUE) {
        nbins = 1;
        E[0] = ReturnValuesFromSpectrumTable(0.0, 0.0, 3);  //##### mean energy if column density=0
        E[1] = 0.0;
        E[2] = 0.0;
        E[3] = 0.0;

        Q[0] = 1.12e66 * MBHFeedbackRadiativeEfficiency * this->last_accretion_rate / E[0];
        Q[1] = 0.0;
        Q[2] = 0.0;
        Q[3] = 0.0;

        //better check the initial mean energy when tracing spectrum
        if (MyProcessorNumber == ROOT_PROCESSOR)
          enzo::print(stdout, "star::CPP: check initial mean E of photon SED: E[0] = {:g}\n", E[0]);
      }

#endif

      break;

    case SimpleSource:
      nbins = 1;
      // radiating particle that ramps with time, independant of mass
      E[0] = 20.0;
      Q[0] = SimpleQ;  // ramping done in StarParticleRadTransfer.C
      break;

    case NormalStar:
      nbins = 1;
      E[0] = 21.0;  // Good for [Z/H] > -1.3  (Schaerer 2003)
                    // Calculate Delta(M_SF) for Cen & Ostriker star particles
#ifdef TRANSFER
      Mform = this->CalculateMassLoss(dtPhoton) / StarMassEjectionFraction;
      // units of Msun/(time in code units)
      L_UV = 4 * pi * StarEnergyToStellarUV * Mform * clight * clight / dtPhoton;
      cgs_convert = SolarMass / TimeUnits;
      Q[0] = cgs_convert * L_UV * eV_erg / E[0];  // ph/s
#else
      Q[0] = 0.0;
#endif
      if (indiv_params.fuv_heating != 0) {
        // Allow NormalStar populations to emit FUV in both RT and standalone non-RT modes.
        double q_uv_base = Q[0];
        if (!(q_uv_base > 0.0)) {
          const Real eval_dt =
              (this->CurrentGrid != NULL && this->CurrentGrid->ReturnTimeStep() > Real(0.0))
                  ? this->CurrentGrid->ReturnTimeStep()
                  : Real(1.0e-3);
          const double mform_ot = static_cast<double>(this->CalculateMassLoss(eval_dt)) /
                                  std::max(static_cast<double>(StarMassEjectionFraction), 1.0e-10);
          const double l_uv_ot = 4.0 * pi * static_cast<double>(StarEnergyToStellarUV) * mform_ot *
                                 static_cast<double>(clight) * static_cast<double>(clight) /
                                 std::max(static_cast<double>(eval_dt), 1.0e-30);
          q_uv_base = (SolarMass / static_cast<double>(TimeUnits)) * l_uv_ot * eV_erg /
                      static_cast<double>(E[0]);
        }
        for (int b = 4; b < 8; ++b) {
          E[b] = Real(0.0);
          Q[b] = 0.0;
        }
        nbins = 8;
        E[7] = static_cast<Real>(FUV_photon_energy_eV);
        Q[7] = PopII_FUV_to_ionizing_photon_ratio * q_uv_base;
      }
      break;

    default:
      ENZO_VFAIL("Star type = {} not understood.\n", this->type)

  }  // ENDSWITCH

  return SUCCESS;
}
