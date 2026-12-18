#define ENZO_EOS_PURE_CORE

#include "EnzoEOS.h"
#include "EnzoPhysConstants.h"
#include "EnzoTestHelpers.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

#include <cmath>
#include <cstdio>
#include <limits>

int main() {
  using enzo::Coord;
  using enzo::Real;
  using namespace enzo::eos;

  // 1. EOSType == 0 (ideal gas): round-trip parity across all 3 modes
  {
    Params p0{};
    p0.eos_type = 0;
    p0.gamma = static_cast<Real>(5.0 / 3.0);

    const Real rho = static_cast<Real>(2.5);
    const Real e_in = static_cast<Real>(3.2);
    Real p = static_cast<Real>(0.0), e = e_in, h = static_cast<Real>(0.0),
         cs = static_cast<Real>(0.0), dpdrho = static_cast<Real>(0.0),
         dpde = static_cast<Real>(0.0);

    eval(p, rho, e, h, cs, dpdrho, dpde, Mode::FromInternalEnergyRho, p0);
    const Real p_expected = (p0.gamma - static_cast<Real>(1.0)) * rho * e_in;
    ENZO_TEST_NEAR(p, p_expected, static_cast<Real>(10));
    ENZO_TEST_NEAR(h, e_in + p_expected / rho, static_cast<Real>(10));
    ENZO_TEST_NEAR(cs, std::sqrt(p0.gamma * p_expected / rho), static_cast<Real>(10));
    ENZO_TEST_NEAR(dpdrho, p_expected / rho, static_cast<Real>(10));
    ENZO_TEST_NEAR(dpde, (p0.gamma - static_cast<Real>(1.0)) * rho, static_cast<Real>(10));

    // Mode::FromPressureRho recovers e_in
    Real e_back = static_cast<Real>(0.0);
    eval(p, rho, e_back, h, cs, dpdrho, dpde, Mode::FromPressureRho, p0);
    ENZO_TEST_NEAR(e_back, e_in, static_cast<Real>(10));

    // Mode::Barotropic fallback on two-parameter EOS computes p from (rho, e) instead of garbage
    Real p_baro = static_cast<Real>(0.0);
    Real e_baro = e_in;
    eval(p_baro, rho, e_baro, h, cs, dpdrho, dpde, Mode::Barotropic, p0);
    ENZO_TEST_NEAR(p_baro, p_expected, static_cast<Real>(10));
  }

  // 2. Barotropic EOS types 1..5 and 7 (including Gamma == 1.0 safety & EOSType == 7 cs*cs fix)
  {
    static_assert(is_barotropic(1));
    static_assert(is_barotropic(2));
    static_assert(is_barotropic(3));
    static_assert(is_barotropic(4));
    static_assert(is_barotropic(5));
    static_assert(!is_barotropic(0));
    static_assert(!is_barotropic(6));
    static_assert(is_barotropic(7));

    // EOSType 1 (polytropic)
    {
      Params p1{};
      p1.eos_type = 1;
      p1.gamma = static_cast<Real>(5.0 / 3.0);
      p1.eos_gamma = 1.4;
      p1.eos_cs = 0.2;
      p1.eos_critical_density = 2.0e-20;
      p1.units = UnitScale{1.0e-20, 1.0e5};  // rho_cr = 2.0 in code units
      const Real rho = static_cast<Real>(4.0);
      Real p = 0, e = 0, h = 0, cs = 0, dpdrho = 0, dpde = 0;
      eval(p, rho, e, h, cs, dpdrho, dpde, Mode::Barotropic, p1);
      const Real expected_p = static_cast<Real>(4.0 * 0.04 * (1.0 + std::pow(2.0, 0.4)));
      const Real expected_cs = static_cast<Real>(0.2 * std::sqrt(1.0 + 1.4 * std::pow(2.0, 0.4)));
      ENZO_TEST_NEAR(p, expected_p, static_cast<Real>(20));
      ENZO_TEST_NEAR(cs, expected_cs, static_cast<Real>(20));
    }

    // EOSType 2 (piecewise polytropic below & above rho_cr)
    {
      Params p2{};
      p2.eos_type = 2;
      p2.gamma = static_cast<Real>(5.0 / 3.0);
      p2.eos_cs = 0.5;
      p2.eos_critical_density = 4.0e-20;
      p2.units = UnitScale{2.0e-20, 1.0e5};  // rho_cr = 2.0
      Real p = 0, e = 0, h = 0, cs = 0, dpdrho = 0, dpde = 0;
      eval(p, static_cast<Real>(1.0), e, h, cs, dpdrho, dpde, Mode::Barotropic, p2);
      ENZO_TEST_NEAR(cs, static_cast<Real>(0.5 * std::pow(0.5, -0.125)), static_cast<Real>(20));
      ENZO_TEST_NEAR(p, static_cast<Real>(1.0) * cs * cs, static_cast<Real>(20));

      eval(p, static_cast<Real>(8.0), e, h, cs, dpdrho, dpde, Mode::Barotropic, p2);
      ENZO_TEST_NEAR(cs, static_cast<Real>(0.5 * std::pow(4.0, 0.05)), static_cast<Real>(20));
      ENZO_TEST_NEAR(p, static_cast<Real>(8.0) * cs * cs, static_cast<Real>(20));
    }

    // EOSType 3 (isothermal) with exact Gamma == 1.0 (must produce finite e, h, no div-by-zero)
    {
      Params p3{};
      p3.eos_type = 3;
      p3.gamma = static_cast<Real>(1.0);
      p3.eos_cs = 0.25;
      Real p = 0, e = 0, h = 0, cs = 0, dpdrho = 0, dpde = 0;
      eval(p, static_cast<Real>(3.0), e, h, cs, dpdrho, dpde, Mode::Barotropic, p3);
      ENZO_TEST_NEAR(cs, static_cast<Real>(0.25), static_cast<Real>(10));
      ENZO_TEST_NEAR(p, static_cast<Real>(3.0 * 0.0625), static_cast<Real>(10));
      ENZO_TEST_REQUIRE(std::isfinite(e));
      ENZO_TEST_REQUIRE(std::isfinite(h));
      ENZO_TEST_NEAR(e, static_cast<Real>(0.0625), static_cast<Real>(10));
    }

    // EOSType 4 & 5 (Wengen 2 smooth and discontinuous pseudocooling) + Gamma == 1.0 safety
    {
      Params p4{};
      p4.eos_type = 4;
      p4.gamma = static_cast<Real>(1.0);
      p4.eos_cs = 0.1;
      p4.eos_critical_density = 1.0e-3;
      Real p = 0, e = 0, h = 0, cs = 0, dpdrho = 0, dpde = 0;
      eval(p, static_cast<Real>(4.0), e, h, cs, dpdrho, dpde, Mode::Barotropic, p4);
      const Real cs4_exp = static_cast<Real>(0.1 * std::sqrt(1.0e-3 + 1.0 / (1.0 + 8.0)));
      ENZO_TEST_NEAR(cs, cs4_exp, static_cast<Real>(20));
      ENZO_TEST_NEAR(p, static_cast<Real>(4.0) * cs * cs, static_cast<Real>(20));
      ENZO_TEST_REQUIRE(std::isfinite(e) && std::isfinite(h));

      Params p5 = p4;
      p5.eos_type = 5;
      eval(p, static_cast<Real>(0.5), e, h, cs, dpdrho, dpde, Mode::Barotropic, p5);
      ENZO_TEST_NEAR(cs, static_cast<Real>(0.1), static_cast<Real>(10));
      eval(p, static_cast<Real>(4.0), e, h, cs, dpdrho, dpde, Mode::Barotropic, p5);
      ENZO_TEST_NEAR(cs, static_cast<Real>(0.1 * std::sqrt(1.0 / 8.0)), static_cast<Real>(20));
      ENZO_TEST_REQUIRE(std::isfinite(e) && std::isfinite(h));
    }

    // EOSType 6 (ideal gas + Jeans pressure floor Pmin)
    {
      Params p6{};
      p6.eos_type = 6;
      p6.gamma = static_cast<Real>(5.0 / 3.0);
      p6.eos_critical_density = 1.0e-22;
      p6.units = UnitScale{1.0e-24, 1.0e5};  // rho_cr = 100.0
      const Real rho = static_cast<Real>(200.0);
      Real p = 0, e = static_cast<Real>(0.5), h = 0, cs = 0, dpdrho = 0, dpde = 0;
      eval(p, rho, e, h, cs, dpdrho, dpde, Mode::FromInternalEnergyRho, p6);
      const double rho_cr = 100.0;
      const double pmin =
          (1.0e4 * rho_cr / enzo::phys::mh * enzo::phys::kboltz / (1.0e5 * 1.0e5)) * 4.0;
      const Real p_exp = (p6.gamma - static_cast<Real>(1.0)) * rho * e + static_cast<Real>(pmin);
      ENZO_TEST_NEAR(p, p_exp, static_cast<Real>(30));

      // Mode::Barotropic on EOSType 6 must match Mode::FromInternalEnergyRho (not leave p unset!)
      Real p_m0 = static_cast<Real>(-999.0);
      eval(p_m0, rho, e, h, cs, dpdrho, dpde, Mode::Barotropic, p6);
      ENZO_TEST_NEAR(p_m0, p_exp, static_cast<Real>(30));
    }

    // EOSType 7 (Federrath et al. 2010): all 3 density regimes, Gamma == 1 safe, Mode 2 works,
    // and p == rho * cs * cs (fixing old rho * c_s * cs typo).
    {
      Params p7{};
      p7.eos_type = 7;
      p7.gamma = static_cast<Real>(1.0);
      p7.eos_cs = 0.2;
      p7.units = UnitScale{1.0e-15, 1.0e5};  // rho_cr = 1.0
      const Real test_rhos[3] = {static_cast<Real>(0.2), static_cast<Real>(2.0),
                                 static_cast<Real>(10.0)};
      const double exp_gammas[3] = {1.0, 1.1, 4.0 / 3.0};
      for (int idx = 0; idx < 3; ++idx) {
        Real p = 0, e = 0, h = 0, cs = 0, dpdrho = 0, dpde = 0;
        eval(p, test_rhos[idx], e, h, cs, dpdrho, dpde, Mode::FromInternalEnergyRho, p7);
        const Real cs_exp =
            static_cast<Real>(0.2 * std::pow(static_cast<double>(test_rhos[idx]), exp_gammas[idx]));
        ENZO_TEST_NEAR(cs, cs_exp, static_cast<Real>(30));
        ENZO_TEST_NEAR(p, test_rhos[idx] * cs_exp * cs_exp, static_cast<Real>(30));
        ENZO_TEST_REQUIRE(std::isfinite(e) && std::isfinite(h));
      }
    }
  }

  // 3. NaN-safe floor
  {
    const Real floor_v = static_cast<Real>(1.0e-10);
    ENZO_TEST_NEAR(apply_floor(static_cast<Real>(2.0), floor_v), static_cast<Real>(2.0),
                   static_cast<Real>(1));
    ENZO_TEST_NEAR(apply_floor(static_cast<Real>(-5.0), floor_v), floor_v, static_cast<Real>(1));
    ENZO_TEST_NEAR(apply_floor(-std::numeric_limits<Real>::infinity(), floor_v), floor_v,
                   static_cast<Real>(1));
    ENZO_TEST_NEAR(apply_floor(std::numeric_limits<Real>::quiet_NaN(), floor_v), floor_v,
                   static_cast<Real>(1));
  }

  // 4. Internal/total energy extraction & composition across Hydro, DualEnergy, MHD, ZEUS
  {
    const Real rho = static_cast<Real>(2.0);
    const Real vx = static_cast<Real>(1.0), vy = static_cast<Real>(-2.0),
               vz = static_cast<Real>(3.0);
    const Real bx = static_cast<Real>(0.5), by = static_cast<Real>(-1.5),
               bz = static_cast<Real>(2.0);
    const Real ge_true = static_cast<Real>(4.5);
    const Real ke_true = static_cast<Real>(0.5 * (1.0 + 4.0 + 9.0));
    const Real b2_half = static_cast<Real>(0.5 * (0.25 + 2.25 + 4.0));
    const Real te_mhd = compose_total_energy(ge_true, rho, vx, vy, vz, bx, by, bz, true, false);
    ENZO_TEST_NEAR(te_mhd, ge_true + ke_true + b2_half / rho, static_cast<Real>(10));

    const Real ge_ext_mhd = extract_internal_energy(te_mhd, static_cast<Real>(999.0), rho, vx, vy,
                                                    vz, bx, by, bz, false, true, false);
    ENZO_TEST_NEAR(ge_ext_mhd, ge_true, static_cast<Real>(10));

    const Real ge_ext_dual = extract_internal_energy(static_cast<Real>(999.0), ge_true, rho, vx, vy,
                                                     vz, bx, by, bz, true, true, false);
    ENZO_TEST_NEAR(ge_ext_dual, ge_true, static_cast<Real>(1));

    const Real te_zeus = compose_total_energy(ge_true, rho, vx, vy, vz, bx, by, bz, true, true);
    ENZO_TEST_NEAR(te_zeus, ge_true, static_cast<Real>(1));
    const Real ge_ext_zeus = extract_internal_energy(te_zeus, static_cast<Real>(0.0), rho, vx, vy,
                                                     vz, bx, by, bz, false, true, true);
    ENZO_TEST_NEAR(ge_ext_zeus, ge_true, static_cast<Real>(1));
  }

  // 5. Fixed-B mass injection & draining: volumetric 0.5*B^2 must remain invariant
  {
    const Real bx = static_cast<Real>(1.2), by = static_cast<Real>(-0.8),
               bz = static_cast<Real>(0.6);
    const Real b2_half_expected = static_cast<Real>(0.5) * (bx * bx + by * by + bz * bz);
    const Real vx_new = static_cast<Real>(0.5), vy_new = static_cast<Real>(0.25),
               vz_new = static_cast<Real>(-0.75);
    const Real ge_new = static_cast<Real>(3.0);

    // Mass injection (rho_old = 1.0 -> rho_new = 3.0) with DualEnergyFormalism = true
    Real te = static_cast<Real>(0.0);
    Real ge_slot = static_cast<Real>(0.0);
    const Real rho_inj = static_cast<Real>(3.0);
    update_mass_and_thermal_at_fixed_B(rho_inj, vx_new, vy_new, vz_new, bx, by, bz, ge_new, te,
                                       &ge_slot, true, true, false);
    ENZO_TEST_NEAR(ge_slot, ge_new, static_cast<Real>(1));
    const Real mag_vol_inj = rho_inj * (te - ge_new - kinetic_specific(vx_new, vy_new, vz_new));
    ENZO_TEST_NEAR(mag_vol_inj, b2_half_expected, static_cast<Real>(20));

    // Mass draining (rho_old = 1.0 -> rho_new = 0.2) with DualEnergyFormalism = false
    Real ge_untouched = static_cast<Real>(-42.0);
    const Real rho_drain = static_cast<Real>(0.2);
    update_mass_and_thermal_at_fixed_B(rho_drain, vx_new, vy_new, vz_new, bx, by, bz, ge_new, te,
                                       &ge_untouched, false, true, false);
    ENZO_TEST_NEAR(ge_untouched, static_cast<Real>(-42.0), static_cast<Real>(1));
    const Real mag_vol_drain = rho_drain * (te - ge_new - kinetic_specific(vx_new, vy_new, vz_new));
    ENZO_TEST_NEAR(mag_vol_drain, b2_half_expected, static_cast<Real>(20));
  }

  // 6. Minimum support energy coefficient (including Gamma == 1 guard)
  {
    const Real coeff = minimum_support_energy_coeff(
        static_cast<Real>(4.0 * enzo::phys::pi), static_cast<Real>(5.0 / 3.0),
        static_cast<Real>(0.5), static_cast<Real>(16.0), static_cast<Coord>(0.25));
    const Real expected = static_cast<Real>((1.0 / (enzo::phys::pi * (5.0 / 3.0) * (2.0 / 3.0))) *
                                            2.0 * 16.0 * 0.0625);
    ENZO_TEST_NEAR(coeff, expected, static_cast<Real>(20));
    const Real coeff_iso = minimum_support_energy_coeff(
        static_cast<Real>(1.0), static_cast<Real>(1.0), static_cast<Real>(1.0),
        static_cast<Real>(16.0), static_cast<Coord>(0.25));
    ENZO_TEST_NEAR(coeff_iso, static_cast<Real>(0.0), static_cast<Real>(1));
  }

  std::puts("test_enzo_eos PASSED");
  return 0;
}
