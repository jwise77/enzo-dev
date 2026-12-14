#ifndef ENZO_HYDRO_RK_EOS_H_
#define ENZO_HYDRO_RK_EOS_H_

#include <cmath>

#include "EnzoPhysConstants.h"
#include "units.h"

void my_exit(Eint status);
inline void EOS(Real &p, Real &rho, Real &e, Real &h, Real &cs, Real &dpdrho, Real &dpde,
                Eint eostype, Eint mode, FLOAT eos_time = 1)
/*
     eostype:
       0: ideal gas
       1: polytropic EOS
       2: another polytropic EOS
       3: isothermal
       4: pseudocooling for Wengen 2 test
       5: Wengen 2 the original
       6: minimum pressure similar (but not equal to)
          http://adsabs.harvard.edu/abs/2004ApJ...606...32R
          equation 4
       7: Burkert & Bodenheimer Test. Fedderath et al. (2010) Eqn 30-31
          https://ui.adsabs.harvard.edu/abs/2010ApJ...713..269F

     mode:
       0: barotropic p(rho) for eostype 1..5,7; for two-parameter EOS (0,6), computes p from (rho,e).
       1: given p and rho, calculate others.
       2: given rho and e, calculate others.
  */
{
  auto load_eos_units = [&](double &denu_out, double &velu_out) {
    if (ComovingCoordinates) {
      Real lenu = 1.0, denu = 1.0, tu = 1.0, velu = 1.0, tempu = 1.0;
      GetUnits(&denu, &lenu, &tempu, &tu, &velu, eos_time);
      denu_out = static_cast<double>(denu);
      velu_out = static_cast<double>(velu);
    } else {
      denu_out = static_cast<double>(GlobalDensityUnits);
      velu_out = static_cast<double>(GlobalLengthUnits) / static_cast<double>(GlobalTimeUnits);
    }
  };
  auto safe_eint_from_poverrho = [](Real poverrho_val, Real gamma_eff) -> Real {
    const Real gm1 = gamma_eff - static_cast<Real>(1.0);
    return (enzo::abs(gm1) > static_cast<Real>(10.0) * enzo::real_epsilon) ? (poverrho_val / gm1)
                                                                           : poverrho_val;
  };

  Real poverrho = 0.0;

  if (eostype == 0) {
    if (mode == 1) {
      poverrho = p / rho;
      e = safe_eint_from_poverrho(poverrho, Gamma);
    } else {
      p = (Gamma - static_cast<Real>(1.0)) * rho * e;
      poverrho = p / rho;
    }

    dpdrho = poverrho;
    dpde = (Gamma - static_cast<Real>(1.0)) * rho;
    h = e + poverrho;
    cs = std::sqrt(Gamma * poverrho);
  }

  if (eostype == 1) {
    double denu = 1.0, velu = 1.0;
    load_eos_units(denu, velu);
    double c_s = EOSSoundSpeed;
    double rho_cr = EOSCriticalDensity / denu;

    cs = static_cast<Real>(
        c_s *
        std::sqrt(1.0 + EOSGamma * std::pow(static_cast<double>(rho) / rho_cr, EOSGamma - 1.0)));
    p = static_cast<Real>(static_cast<double>(rho) * c_s * c_s *
                          (1.0 + std::pow(static_cast<double>(rho) / rho_cr, EOSGamma - 1.0)));

    poverrho = p / rho;
    e = safe_eint_from_poverrho(poverrho, Gamma);
    dpdrho = 1;
    dpde = 1;
    h = e + poverrho;
  }

  if (eostype == 2) {
    double denu = 1.0, velu = 1.0;
    load_eos_units(denu, velu);
    double c_s = EOSSoundSpeed;
    double rho_cr = EOSCriticalDensity / denu;

    if (static_cast<double>(rho) <= rho_cr) {
      cs = static_cast<Real>(c_s * std::pow(static_cast<double>(rho) / rho_cr, -0.125));
      p = rho * cs * cs;
    } else {
      cs = static_cast<Real>(c_s * std::pow(static_cast<double>(rho) / rho_cr, 0.05));
      p = rho * cs * cs;
    }

    poverrho = p / rho;
    e = safe_eint_from_poverrho(poverrho, Gamma);
    dpdrho = 1;
    dpde = 1;
    h = e + poverrho;
  }

  if (eostype == 3) {  // straight isothermal
    cs = EOSSoundSpeed;
    p = rho * cs * cs;
    poverrho = p / rho;
    e = safe_eint_from_poverrho(poverrho, Gamma);
    dpdrho = 1;
    dpde = 1;
    h = e + poverrho;
  }

  if (eostype == 4) {  // Wengen 2 test wants pseudocooling
    cs = EOSSoundSpeed;
    cs *= static_cast<Real>(
        std::sqrt(static_cast<double>(EOSCriticalDensity) +
                  1.0 / (1.0 + static_cast<double>(rho) * std::sqrt(static_cast<double>(rho)))));
    p = rho * cs * cs;
    poverrho = p / rho;
    e = safe_eint_from_poverrho(poverrho, Gamma);
    dpdrho = 1;
    dpde = 1;
    h = e + poverrho;
  }

  if (eostype == 5) {  // Wengen 2 test wants pseudocooling
    cs = EOSSoundSpeed;
    cs = (rho > static_cast<Real>(1.0))
             ? static_cast<Real>(static_cast<double>(cs) *
                                 std::sqrt(enzo::max(1.0 / (static_cast<double>(rho) *
                                                            std::sqrt(static_cast<double>(rho))),
                                                     1.0e-3)))
             : cs;
    p = rho * cs * cs;
    poverrho = p / rho;
    e = safe_eint_from_poverrho(poverrho, Gamma);
    dpdrho = 1;
    dpde = 1;
    h = e + poverrho;
  }

  if (eostype == 6) {
    double denu = 1.0, velu = 1.0;
    load_eos_units(denu, velu);
    double rho_cr = EOSCriticalDensity / denu;
    double Pmin = 1.e4 * rho_cr / enzo::phys::mh * enzo::phys::kboltz / (velu * velu);
    const double r_ratio = static_cast<double>(rho) / rho_cr;
    Pmin *= r_ratio * r_ratio;  // effective gamma = 2 at high density
    if (mode == 1) {
      poverrho = p / rho;
      e = safe_eint_from_poverrho(poverrho, Gamma);
    } else {
      p = (Gamma - static_cast<Real>(1.0)) * rho * e + static_cast<Real>(Pmin);
      poverrho = p / rho;
    }
    dpdrho = poverrho;
    dpde = (Gamma - static_cast<Real>(1.0)) * rho;
    h = e + poverrho;
    // this is somewhat inconsistent as we are using the gamma = 5/3 everywhere
    cs = std::sqrt(Gamma * poverrho);
  }

  if (eostype == 7) {
    double denu = 1.0, velu = 1.0;
    load_eos_units(denu, velu);
    double rho_cr = 1.0e-15 / denu;
    double new_gamma = 0.0;
    double c_s = EOSSoundSpeed;
    const double ratio = static_cast<double>(rho) / rho_cr;

    if (ratio <= 0.25) {
      new_gamma = static_cast<double>(Gamma);
    } else if (ratio <= 5.0) {
      new_gamma = 1.1;
    } else {
      new_gamma = 4.0 / 3.0;
    }
    cs = static_cast<Real>(c_s * std::pow(ratio, new_gamma));

    p = rho * cs * cs;
    poverrho = p / rho;
    e = safe_eint_from_poverrho(poverrho, static_cast<Real>(new_gamma));
    dpdrho = 1;
    dpde = 1;
    h = e + poverrho;
  }
}

#endif  // ENZO_HYDRO_RK_EOS_H_
