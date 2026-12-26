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
#include "star/PopIIINSMPhysics.h"

Real ReturnValuesFromSpectrumTable(Real ColumnDensity, Real dColumnDensity, int mode);
Real CalculateRotationalPhotonRates(Real Mass, Real age, int species);
Real CalculateNonRotationalPhotonRates(Real Mass, Real age, int species);

namespace {

// Evaluates a single IndividualStarPopIII component into canonical unpacked 8-bin arrays
// ([0]=HI, [1]=HeI, [2]=HeII, [3]=LW, [4]=IR, [7]=FUV) without nbins==2 LW slot packing.
void EvalIndividualPopIIIComponentUnpacked(double mass_msun, double comp_life_s,
                                           const enzo::star::IndividualStarParams &indiv_params,
                                           bool rt_raytraced_h2, int &nbins_unpacked, Real e_out[8],
                                           double q_out[8]) {
  for (int b = 0; b < 8; ++b) {
    e_out[b] = Real(0.0);
    q_out[b] = 0.0;
  }
  const double safe_life_s = std::max(comp_life_s, 1.0);
  const bool want_ot =
      (indiv_params.fuv_heating != 0 || indiv_params.lw_radiation != 0 ||
       indiv_params.ir_radiation != 0 || rt_raytraced_h2 || !indiv_params.rt_optically_thin_fuv ||
       !indiv_params.rt_optically_thin_ir) &&
      (mass_msun >= static_cast<double>(indiv_params.ot_radiation_mass));
  // Heger & Woosley (2010) 8-bin spectrum: [0..2]=ionizing, [3]=LW, [4]=IR, [7]=FUV.
  if (indiv_params.pop3_radiation_model == 1) {
    const auto hw = enzo::star::ComputePopIIIHegerWoosley2010Rates(mass_msun, safe_life_s);
    nbins_unpacked = want_ot ? 8 : 3;
    e_out[0] = static_cast<Real>(hw.e_hi_ev);
    e_out[1] = static_cast<Real>(hw.e_hei_ev);
    e_out[2] = static_cast<Real>(hw.e_heii_ev);
    q_out[0] = hw.q_hi_photons_s;
    q_out[1] =
        (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? hw.q_hei_photons_s : 0.0;
    q_out[2] =
        (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? hw.q_heii_photons_s : 0.0;
    if (want_ot) {
      e_out[3] = static_cast<Real>(LW_photon_energy_eV);
      e_out[4] = static_cast<Real>(IR_photon_energy_eV);
      e_out[7] = static_cast<Real>(FUV_photon_energy_eV);
      if (indiv_params.lw_radiation != 0 || rt_raytraced_h2) {
        q_out[3] = hw.q_lw_photons_s;
      }
      if (indiv_params.ir_radiation != 0 || !indiv_params.rt_optically_thin_ir) {
        q_out[4] = hw.q_ir_photons_s;
      }
      if (indiv_params.fuv_heating != 0) {
        q_out[7] = hw.q_fuv_photons_s;
      }
    }
  } else {
    // Schaerer (2002) ionizing fits over 5-500 Msun, with optional HW2010 FUV in slot 7.
    nbins_unpacked = (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? 3 : 1;
    if (rt_raytraced_h2) {
      nbins_unpacked++;
    }
    e_out[0] = Real(28.0);
    e_out[1] = Real(30.0);
    e_out[2] = Real(58.0);
    e_out[3] = static_cast<Real>(LW_photon_energy_eV);
    const Real clamped_m = enzo::max(enzo::min(static_cast<Real>(mass_msun), Real(500)), Real(5));
    const Real xm = log10(clamped_m);
    enzo::star::ComputePopIIISchaererRates(clamped_m, xm, xm * xm, q_out);
    if (!(PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly)) {
      q_out[1] = 0.0;
      q_out[2] = 0.0;
    }
    if (indiv_params.fuv_heating != 0 &&
        mass_msun >= static_cast<double>(indiv_params.ot_radiation_mass)) {
      const auto hw = enzo::star::ComputePopIIIHegerWoosley2010Rates(mass_msun, safe_life_s);
      nbins_unpacked = 8;
      e_out[7] = static_cast<Real>(FUV_photon_energy_eV);
      q_out[7] = hw.q_fuv_photons_s;
    }
  }
}

// Evaluates a single classic PopIII component into canonical unpacked 4-bin arrays.
void EvalClassicPopIIIComponentUnpacked(double mass_msun, double comp_life_s, double age_s,
                                        Real e_out[4], double q_out[4]) {
  e_out[0] = Real(28.0);
  e_out[1] = Real(30.0);
  e_out[2] = Real(58.0);
  e_out[3] = Real(12.8);
  for (int b = 0; b < 4; ++b) {
    q_out[b] = 0.0;
  }
  const double clamped_m =
      static_cast<double>(enzo::max(enzo::min(static_cast<Real>(mass_msun), Real(500)), Real(5)));
  const Real xm = log10(static_cast<Real>(clamped_m));
  const Real xm2 = xm * xm;
  const double age_frac = (comp_life_s > 0.0) ? (age_s / comp_life_s) : 0.0;

  if (PopIIIRotating == 0) {
    enzo::star::ComputePopIIISchaererRates(clamped_m, xm, xm2, q_out);
  } else if (PopIIIRotating == 1 || PopIIIRotating == 2) {
    if (clamped_m > 5.0 && clamped_m < 9.0) {
      enzo::star::ComputePopIIISchaererRates(clamped_m, xm, xm2, q_out);
    } else if (clamped_m >= 9.0 && clamped_m <= 120.0) {
      const Real eval_age = (age_frac <= 0.8) ? static_cast<Real>(age_frac) : Real(0.8);
      if (PopIIIRotating == 1) {
        q_out[0] = pow(10.0, CalculateRotationalPhotonRates(clamped_m, eval_age, 0));
        q_out[1] = pow(10.0, CalculateRotationalPhotonRates(clamped_m, eval_age, 1));
        q_out[2] = pow(10.0, CalculateRotationalPhotonRates(clamped_m, eval_age, 2));
      } else {
        q_out[0] = pow(10.0, CalculateNonRotationalPhotonRates(clamped_m, eval_age, 0));
        q_out[1] = pow(10.0, CalculateNonRotationalPhotonRates(clamped_m, eval_age, 1));
        q_out[2] = pow(10.0, CalculateNonRotationalPhotonRates(clamped_m, eval_age, 2));
      }
      q_out[3] = pow(10.0, 44.03 + 4.59 * xm - 0.77 * xm2);
    }
  }
}

// Sums photon emission rates `q1 + q2` [photons/s] across `nslots` unpacked bins and sets
// `e_out` [eV] to the photon-rate-weighted mean energy (or the nonzero input when `q_sum == 0`).
void CombineUnpackedRates(const Real e1[], const double q1[], const Real e2[], const double q2[],
                          int nslots, Real e_out[], double q_out[]) {
  for (int b = 0; b < nslots; ++b) {
    const double q_sum = q1[b] + q2[b];
    q_out[b] = q_sum;
    if (q_sum > 0.0) {
      e_out[b] = static_cast<Real>(
          (q1[b] * static_cast<double>(e1[b]) + q2[b] * static_cast<double>(e2[b])) / q_sum);
    } else {
      e_out[b] = (e1[b] > Real(0.0)) ? e1[b] : e2[b];
    }
  }
}

}  // namespace

// Computes spectral photon emission rates `Q[]` [photons/s], mean photon energies `E[]` [eV],
// and active bin count `nbins` for all star, black-hole, and radiative test particle types.
//
// Governing Spectra & References:
// - `IndividualStarPopIII` & `PopIII` (single/binary): Heger & Woosley (2010) or Schaerer (2002)
//   fits, plus rotating/non-rotating 9-120 Msun fits clamped at age fraction 0.8.
// - `IndividualStar`: `Ostar2002Table` lookup with bounded Planck blackbody fallback.
// - `PopII`: Schaerer (2003) IMF-averaged ionizing/LW fractions plus FUV-to-ionizing ratio.
// - `BlackHole`: Kuhlen & Madau (2004) / Alvarez et al. (2009) 460 eV multi-color disk SED.
// - `MBH`: Sazonov et al. (2004) 2 keV average quasar SED or traced-spectrum mean energy.
// - `NormalStar`: Cen & Ostriker UV conversion from `CalculateMassLoss(dtPhoton)`.
//
// Algorithm Steps:
//   Step 1: Zero base bins, choose effective mass (`BirthMass`/`FinalMass`/`Mass`), read flags.
//   Step 2: Dispatch individual-star models (`IndividualStarPopIII`, `IndividualStar`).
//   Step 3: Dispatch classic `PopIII` and `PopII` populations with binary sum & LW packing.
//   Step 4: Dispatch `BlackHole`, `MBH`, `SimpleSource`, and `NormalStar` SEDs.
//
// Units, Ownership & Invariants:
// - `TimeUnits` converts code lifetimes/ages to seconds; callers must size `E`/`Q` to >= 8 slots
//   whenever `fuv_heating` or optically thin/ray-traced LW/IR bands set `nbins = 8`.
// - Host-only, collective-free evaluation; `Ostar2002Table` must be initialized collectively.
int Star::ComputePhotonRates(const Real TimeUnits, int &nbins, Real E[], double Q[]) {
  int i;
  double _mass;
  Real EnergyFractionLW, MeanEnergy, XrayLuminosityFraction;
  Real EnergyFractionHeI, EnergyFractionHeII;
#ifdef TRANSFER
  double L_UV, cgs_convert;
  Real Mform;
#endif
  // Step 1: Zero base 4 bins, choose effective stellar mass, and query binary/RT flags.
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

  const auto bstage = static_cast<enzo::star::PopIIIBinaryStage>(this->BinaryStage);
  const auto &indiv_params = enzo::star::GlobalIndividualStarParams();
#ifdef TRANSFER
  const bool rt_raytraced_h2 = !RadiativeTransferOpticallyThinH2;
#else
  const bool rt_raytraced_h2 = false;
#endif

  // Step 2: Individual-star spectral models (`IndividualStarPopIII` and `IndividualStar`).
  switch (abs_type) {
      /* Individual Pop III star (single or binary): Schaerer (2002) or Heger & Woosley (2010) */

    case IndividualStarPopIII: {
      if (bstage == enzo::star::PopIIIBinaryStage::kNSBinary ||
          bstage == enzo::star::PopIIIBinaryStage::kMergedOrDead) {
        nbins = 0;
        break;
      }
      Real e_tot[8] = {};
      double q_tot[8] = {};
      int nbins_tot = 0;
      const double cur_life_s =
          static_cast<double>(this->LifeTime) * static_cast<double>(TimeUnits);

      // Combine primary and secondary unpacked 8-bin rates when both binary members are alive.
      if (bstage == enzo::star::PopIIIBinaryStage::kBothAlive &&
          this->SecondaryBirthMass > Real(0.0)) {
        Real e1[8] = {}, e2[8] = {};
        double q1[8] = {}, q2[8] = {};
        int n1 = 0, n2 = 0;
        const double m1 =
            (this->BirthMass > Real(0.0)) ? static_cast<double>(this->BirthMass) : _mass;
        const double m2 = static_cast<double>(this->SecondaryBirthMass);
        const double life2_s = enzo::star::ComputePopIIILifetimeSeconds(m2);
        EvalIndividualPopIIIComponentUnpacked(m1, cur_life_s, indiv_params, rt_raytraced_h2, n1, e1,
                                              q1);
        EvalIndividualPopIIIComponentUnpacked(m2, life2_s, indiv_params, rt_raytraced_h2, n2, e2,
                                              q2);
        nbins_tot = std::max(n1, n2);
        CombineUnpackedRates(e1, q1, e2, q2, 8, e_tot, q_tot);
      } else if (bstage == enzo::star::PopIIIBinaryStage::kSecondaryAlive &&
                 this->SecondaryBirthMass > Real(0.0)) {
        EvalIndividualPopIIIComponentUnpacked(static_cast<double>(this->SecondaryBirthMass),
                                              cur_life_s, indiv_params, rt_raytraced_h2, nbins_tot,
                                              e_tot, q_tot);
      } else {
        EvalIndividualPopIIIComponentUnpacked(_mass, cur_life_s, indiv_params, rt_raytraced_h2,
                                              nbins_tot, e_tot, q_tot);
      }

      // Write active unpacked bins (4 or 8); mirror LW into slot 1 for Schaerer `nbins == 2`.
      nbins = nbins_tot;
      const int write_n = (nbins > 4) ? 8 : 4;
      for (int b = 0; b < write_n; ++b) {
        E[b] = e_tot[b];
        Q[b] = q_tot[b];
      }
      if (indiv_params.pop3_radiation_model == 0 && nbins == 2) {
        E[1] = E[3];
        Q[1] = Q[3];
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

      // Populate ionizing bins [0..2] only above `ionizing_radiation_min_mass`.
      nbins = 3;
      if (_mass >= static_cast<double>(indiv_params.ionizing_radiation_min_mass)) {
        E[0] = static_cast<Real>(rates.e_hi_ev);
        E[1] = static_cast<Real>(rates.e_hei_ev);
        E[2] = static_cast<Real>(rates.e_heii_ev);
        Q[0] = rates.q_hi_photons_s;
        Q[1] = RadiativeTransferHydrogenOnly ? 0.0 : rates.q_hei_photons_s;
        Q[2] = RadiativeTransferHydrogenOnly ? 0.0 : rates.q_heii_photons_s;
      }

      // Append LW ([3]), IR ([4]), and FUV ([7]) bands when enabled above `ot_radiation_mass`.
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
    case NSBinary:
      nbins = 0;
      break;

      // Step 3: Luminosities from Schaerer (2002) (single or binary classic Pop III).

    case PopIII: {
      if (bstage == enzo::star::PopIIIBinaryStage::kNSBinary ||
          bstage == enzo::star::PopIIIBinaryStage::kMergedOrDead) {
        nbins = 0;
        break;
      }
      nbins = (PopIIIHeliumIonization && !RadiativeTransferHydrogenOnly) ? 3 : 1;
#ifdef TRANSFER
      if (!RadiativeTransferOpticallyThinH2)
        nbins++;
#endif
      const double age_s = static_cast<double>(this->ReturnAge()) * static_cast<double>(TimeUnits);
      const double cur_life_s =
          static_cast<double>(this->LifeTime) * static_cast<double>(TimeUnits);
      Real e_tot[4] = {};
      double q_tot[4] = {};

      // Sum primary and secondary 4-bin rates if both survive; else evaluate the live star.
      if (bstage == enzo::star::PopIIIBinaryStage::kBothAlive &&
          this->SecondaryBirthMass > Real(0.0)) {
        Real e1[4] = {}, e2[4] = {};
        double q1[4] = {}, q2[4] = {};
        const double m1 =
            (this->BirthMass > Real(0.0)) ? static_cast<double>(this->BirthMass) : _mass;
        const double m2 = static_cast<double>(this->SecondaryBirthMass);
        const double life2_s = enzo::star::ComputePopIIILifetimeSeconds(m2);
        EvalClassicPopIIIComponentUnpacked(m1, cur_life_s, age_s, e1, q1);
        EvalClassicPopIIIComponentUnpacked(m2, life2_s, age_s, e2, q2);
        CombineUnpackedRates(e1, q1, e2, q2, 4, e_tot, q_tot);
      } else if (bstage == enzo::star::PopIIIBinaryStage::kSecondaryAlive &&
                 this->SecondaryBirthMass > Real(0.0)) {
        EvalClassicPopIIIComponentUnpacked(static_cast<double>(this->SecondaryBirthMass),
                                           cur_life_s, age_s, e_tot, q_tot);
      } else {
        EvalClassicPopIIIComponentUnpacked(_mass, cur_life_s, age_s, e_tot, q_tot);
      }

      for (i = 0; i < 4; ++i) {
        E[i] = e_tot[i];
        Q[i] = q_tot[i];
      }
      if (nbins == 2) {
        // Helium ionization off and !RadiativeTransferOpticallyThinH2: pack LW into slot 1
        // while keeping slot 3 populated for legacy index-[3] callers.
        E[1] = E[3];
        Q[1] = Q[3];
      }
      break;
    }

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

      // Step 4: Approximation to the multi-color disk and power law of an accreting BH
      // (Kuhlen & Madau 2004; Alvarez et al. 2009).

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
