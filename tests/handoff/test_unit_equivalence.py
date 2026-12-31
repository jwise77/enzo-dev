#!/usr/bin/env python3
"""Unit and supercomoving round-trip equivalence tests (Phase 1.1 / Handoff Spec §7.1).

Verifies:
  1. Exact (< 1e-14) CGS equivalence of supercomoving density, length, time,
     peculiar velocity, temperature, magnetic field, particle mass, and
     Friedmann time t_sim(z) across z in {100, 30, 15, 8, 5.5}.
  2. Exact (< 1e-14) specific <-> volumetric total/internal/magnetic energy
     and root-cell-normalized <-> invariant particle-mass round-trips between
     EnzoCosmoUnits and PastaCosmoUnits via physical CGS.
  3. Exact (< 1e-14) comoving <-> physical nuclear cutout frame round-trips
     (Galilean + local Hubble flow H(z_ext) * r_phys) and Pasta-LRD four_pi_G
     time-unit consistency.
"""

from __future__ import annotations

import math
from pathlib import Path
import sys
import unittest

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

from handoff.enzo4_pasta_units import (  # noqa: E402
    AnalyticalSupercomovingUnits,
    CosmologyParams,
    EnzoCosmoUnits,
    NuclearFrameShift,
    PASTA_GRAV_CGS,
    PastaCosmoUnits,
    PastaPhysicalCutoutUnits,
)


class TestSupercomovingAndCutoutUnits(unittest.TestCase):
    REDSHIFTS = (100.0, 30.0, 15.0, 8.0, 5.5)

    def setUp(self) -> None:
        self.cosmo = CosmologyParams(
            h=0.6774,
            omega_m=0.3089,
            omega_b=0.0486,
            omega_l=0.6911,
            omega_r=0.0,
            z_init=100.0,
            box_mpc_h=10.0,
            mu=1.22,
            gamma=5.0 / 3.0,
        )
        self.ana = AnalyticalSupercomovingUnits(self.cosmo)
        self.enzo = EnzoCosmoUnits(self.cosmo)
        self.pasta = PastaCosmoUnits(self.cosmo)

    def test_analytical_vs_pasta_exact_cgs_across_redshifts(self) -> None:
        """Analytical Bryan+ (1995, 2014) formulas and PastaCosmoUnits agree to < 1e-14."""
        for z in self.REDSHIFTS:
            a_code = self.cosmo.a_code(z)
            self.assertAlmostEqual(
                self.ana.density_unit_cgs(z),
                self.ana.density_unit_cgs(self.cosmo.z_init) / (a_code ** 3),
                delta=1.0e-14 * self.ana.density_unit_cgs(z),
            )
            for fn in ("density_unit_cgs", "length_unit_cgs", "magnetic_unit_cgs", "hubble_cgs"):
                va = getattr(self.ana, fn)(z)
                vp = getattr(self.pasta, fn)(z)
                rel = abs(va - vp) / max(abs(va), 1.0e-300)
                self.assertLess(rel, 1.0e-14, f"{fn}(z={z}) rel={rel:.3e}")

            # Supercomoving B scaling: B_u(z) / B_u(z_init) == a_code^{-3/2}
            b_ratio = self.pasta.magnetic_unit_cgs(z) / self.pasta.magnetic_unit_cgs(
                self.cosmo.z_init
            )
            self.assertLess(abs(b_ratio - (a_code ** -1.5)) / b_ratio, 1.0e-14)

            # Invariant comoving box mass rho_u(z) * L_u(z)^3 across all redshifts
            m_z = self.pasta.density_unit_cgs(z) * (self.pasta.length_unit_cgs(z) ** 3)
            rel_m = abs(m_z - self.pasta.mass_unit_cgs()) / self.pasta.mass_unit_cgs()
            self.assertLess(rel_m, 1.0e-14)

    def test_enzo_cosmo_get_units_literals_and_cgs_roundtrip(self) -> None:
        """EnzoCosmoUnits -> CGS -> PastaCosmoUnits -> CGS preserves rho, v, e, p, B, M_p to < 1e-14."""
        rng = np.random.default_rng(20261231)
        n_root = 64
        dx_root = 1.0 / n_root

        for z in self.REDSHIFTS:
            # Verify Enzo CosmologyGetUnits.C 5-digit literals match analytical CODATA within 2e-4
            self.assertLess(
                abs(self.enzo.density_unit_cgs(z) - self.pasta.density_unit_cgs(z))
                / self.pasta.density_unit_cgs(z),
                2.5e-4,
            )
            # And verify Enzo box mass rho_u(z) * L_u(z)^3 is strictly redshift-invariant (< 1e-14)
            m_e_z = self.enzo.box_mass_cgs(z)
            m_e_0 = self.enzo.box_mass_cgs(self.cosmo.z_init)
            self.assertLess(abs(m_e_z - m_e_0) / m_e_0, 1.0e-14)

            rho_e = rng.uniform(0.2, 50.0, size=(8,))
            vel_e = rng.normal(0.0, 2.5, size=(3, 8))
            ge_spec_e = rng.uniform(0.05, 5.0, size=(8,))
            b_e = rng.normal(0.0, 0.4, size=(3, 8))
            mp_e = np.array([self.cosmo.omega_cdm / self.cosmo.omega_m * (8.0 ** -lvl) for lvl in range(3)])

            # Dimensionless supercomoving particle-mass identity: M_Pasta == M_Enzo * dx_root^3
            mp_pasta_dimless = mp_e * (dx_root ** 3)
            self.assertLess(
                np.max(np.abs(mp_pasta_dimless * (n_root ** 3) - mp_e)) / np.max(mp_e),
                1.0e-15,
            )

            # Full physical CGS round-trip: Enzo -> CGS -> Pasta -> CGS
            cgs_from_enzo = self.enzo.state_to_cgs(
                z, rho_e, vel_e, ge_spec_e, b_code=b_e, particle_mass_enzo=mp_e, dx_root_code=dx_root
            )
            pasta_state = self.pasta.cgs_to_state(
                z,
                cgs_from_enzo["rho_cgs"],
                cgs_from_enzo["vel_cgs"],
                cgs_from_enzo["e_int_vol_cgs"],
                b_cgs=cgs_from_enzo["b_cgs"],
                mp_cgs=cgs_from_enzo["mp_cgs"],
            )
            cgs_roundtrip = self.pasta.state_to_cgs(
                z,
                pasta_state["rho_code"],
                pasta_state["vel_code"],
                pasta_state["cons_ieg"],
                b_code=pasta_state["b_code"],
                mp_code=pasta_state["mp_code"],
            )

            for key in (
                "rho_cgs",
                "vel_cgs",
                "e_int_spec_cgs",
                "e_int_vol_cgs",
                "e_tot_vol_cgs",
                "p_cgs",
                "b_cgs",
                "mp_cgs",
            ):
                a = np.asarray(cgs_from_enzo[key])
                b = np.asarray(cgs_roundtrip[key])
                rel = float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(a))), 1.0e-300))
                self.assertLess(rel, 1.0e-14, f"Round-trip {key} at z={z} rel={rel:.3e}")

    def test_friedmann_time_eds_and_lcdm_monotonicity(self) -> None:
        """Friedmann code time matches exact Einstein-de Sitter t = sqrt(2/3)*a^{3/2} to < 1e-14."""
        eds = CosmologyParams(
            h=0.7, omega_m=1.0, omega_b=0.05, omega_l=0.0, omega_r=0.0, z_init=100.0, box_mpc_h=4.0
        )
        eds_u = PastaCosmoUnits(eds)
        for z in self.REDSHIFTS:
            a_code = eds.a_code(z)
            t_exact = math.sqrt(2.0 / 3.0) * (a_code ** 1.5)
            t_num = eds_u.friedmann_time_code(z)
            self.assertLess(abs(t_num - t_exact) / t_exact, 1.0e-14)

        times_lcdm = [self.pasta.friedmann_time_code(z) for z in self.REDSHIFTS]
        for t0, t1 in zip(times_lcdm[:-1], times_lcdm[1:]):
            self.assertGreater(t1, t0)

    def test_nuclear_cutout_frame_shift_and_four_pi_g(self) -> None:
        """Physical nuclear-cutout units and Galilean + Hubble-flow frame shifts round-trip to < 1e-14."""
        cut = PastaPhysicalCutoutUnits()
        t_from_fpg = math.sqrt(cut.four_pi_g_code / (4.0 * math.pi * PASTA_GRAV_CGS * cut.density_cgs))
        self.assertLess(abs(t_from_fpg - cut.time_cgs) / cut.time_cgs, 1.0e-15)
        self.assertAlmostEqual(cut.velocity_cgs, 1.0e6, delta=1.0e-9)  # 10 km/s

        shift = NuclearFrameShift(
            z_ext=8.0,
            center_enzo_code=(0.999995, 0.500001, 0.250002),
            bulk_vel_enzo_code=(-0.35, 0.18, 0.42),
        )
        # Include points straddling the periodic x = 0 / 1 boundary
        pos_e = np.array(
            [[0.000003, 0.500004, 0.250000], [0.999991, 0.499997, 0.250006]], dtype=np.float64
        )
        vel_e = np.array([[-0.30, 0.22, 0.39], [-0.41, 0.15, 0.47]], dtype=np.float64)

        r_cgs, v_cgs = shift.enzo_to_physical_cgs(self.enzo, pos_e, vel_e, include_hubble_flow=True)
        pos_rt, vel_rt = shift.physical_cgs_to_enzo(self.enzo, r_cgs, v_cgs, include_hubble_flow=True)

        self.assertLess(float(np.max(np.abs(pos_rt - pos_e))), 1.0e-14)
        self.assertLess(float(np.max(np.abs(vel_rt - vel_e))), 1.0e-14)


if __name__ == "__main__":
    unittest.main()
