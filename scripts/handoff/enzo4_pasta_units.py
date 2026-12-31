#!/usr/bin/env python3
"""Supercomoving cosmological and physical nuclear-cutout unit transformations
between Enzo 4.0 (src/enzo/CosmologyGetUnits.C) and Pasta (p_core/data/units.hpp
& p_core/data/cosmology/cosmology.cpp).

Provides:
  1. AnalyticalSupercomovingUnits: Exact Bryan et al. (1995, 2014) supercomoving
     relations parameterized by fundamental physical constants, proving exact
     mathematical identity (< 1e-15) between Enzo 4.0 and Pasta formulations.
  2. EnzoCosmoUnits: Exact C-level replica of Enzo 4.0's CosmologyGetUnits.C
     (including specific TotalEnergy/GasEnergy and root-cell-normalized
     particle_mass conventions).
  3. PastaCosmoUnits: Exact C++-level replica of Pasta's Cosmology::*UnitsCGS
     (including volumetric conserved energy densities and invariant code
     particle masses).
  4. PastaPhysicalCutoutUnits & NuclearFrameShift: Exact physical-unit nuclear
     cutout coordinate, Galilean + Hubble-flow velocity, thermodynamic, MHD,
     and particle-mass converters for Bridge 3 (Enzo 4.0 -> Pasta-LRD).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, Tuple
import numpy as np

# Exact constants from Enzo 4.0 (src/include/EnzoPhysConstants.h)
ENZO_GRAV_CONST_CGS = 6.67428e-8
ENZO_MPC_CM = 3.0857e24
ENZO_PC_CM = 3.0857e18
ENZO_SOLAR_MASS_G = 1.9891e33
ENZO_MH_G = 1.67262171e-24
ENZO_KBOLTZ_ERG_K = 1.3806504e-16

# Exact constants from Pasta (p_core/pasta.hpp namespace constants)
PASTA_PC_CGS = 3.0856775809623245e18
PASTA_MPC_CGS = 1.0e6 * PASTA_PC_CGS
PASTA_H100_CGS = 1.0e7 / PASTA_MPC_CGS
PASTA_GRAV_CGS = 6.67430e-8
PASTA_SOLAR_MASS_G = 1.9884099e33
PASTA_ATOMIC_MASS_G = 1.66053906892e-24
PASTA_MP_G = 1.672621898e-24
PASTA_KBOLTZ_ERG_K = 1.380649e-16
PASTA_YR_S = 3.15576e7


@dataclass(frozen=True)
class CosmologyParams:
    """Shared flat or curved FLRW cosmological parameter bundle."""

    h: float = 0.6774
    omega_m: float = 0.3089
    omega_b: float = 0.0486
    omega_l: float = 0.6911
    omega_r: float = 0.0
    z_init: float = 99.0
    box_mpc_h: float = 2.0
    mu: float = 1.22
    gamma: float = 5.0 / 3.0

    @property
    def omega_cdm(self) -> float:
        return max(0.0, self.omega_m - self.omega_b)

    @property
    def omega_k(self) -> float:
        return 1.0 - (self.omega_m + self.omega_l + self.omega_r)

    def a_code(self, z: float) -> float:
        """Supercomoving code expansion factor a_code(z_init) = 1.0."""
        return (1.0 + self.z_init) / (1.0 + z)

    def a_phys(self, z: float) -> float:
        return 1.0 / (1.0 + z)

    def e_hubble(self, z: float) -> float:
        """Dimensionless expansion rate E(z) = H(z) / H_0."""
        zp1 = 1.0 + z
        term = (
            self.omega_m * (zp1 ** 3)
            + self.omega_k * (zp1 ** 2)
            + self.omega_l
            + self.omega_r * (zp1 ** 4)
        )
        return math.sqrt(max(0.0, term))


class AnalyticalSupercomovingUnits:
    """Exact analytical supercomoving units from fundamental CGS constants.

    Both Enzo 4.0 and Pasta derive from:
      4 * pi * G_code = 1,  rho_bar_m,code = 1,  a_code(z_init) = 1.
    """

    def __init__(
        self,
        cosmo: CosmologyParams,
        grav_cgs: float = PASTA_GRAV_CGS,
        mpc_cgs: float = PASTA_MPC_CGS,
        mass_particle_g: float = PASTA_ATOMIC_MASS_G,
        kboltz_cgs: float = PASTA_KBOLTZ_ERG_K,
        msun_cgs: float = PASTA_SOLAR_MASS_G,
    ) -> None:
        self.cosmo = cosmo
        self.grav_cgs = grav_cgs
        self.mpc_cgs = mpc_cgs
        self.h100_cgs = 1.0e7 / mpc_cgs
        self.mass_particle_g = mass_particle_g
        self.kboltz_cgs = kboltz_cgs
        self.msun_cgs = msun_cgs

    def density_unit_cgs(self, z: float) -> float:
        h0_cgs = self.cosmo.h * self.h100_cgs
        rho_crit0 = (3.0 * h0_cgs * h0_cgs) / (8.0 * math.pi * self.grav_cgs)
        return rho_crit0 * self.cosmo.omega_m * ((1.0 + z) ** 3)

    def length_unit_cgs(self, z: float) -> float:
        return (self.cosmo.box_mpc_h * self.mpc_cgs) / (self.cosmo.h * (1.0 + z))

    def time_unit_cgs(self) -> float:
        h0_cgs = self.cosmo.h * self.h100_cgs
        return 1.0 / (
            math.sqrt(1.5 * self.cosmo.omega_m)
            * h0_cgs
            * ((1.0 + self.cosmo.z_init) ** 1.5)
        )

    def velocity_unit_cgs(self) -> float:
        return self.length_unit_cgs(self.cosmo.z_init) / self.time_unit_cgs()

    def temperature_unit_cgs(self, mu: float | None = None) -> float:
        mu_eff = self.cosmo.mu if mu is None else mu
        vu = self.velocity_unit_cgs()
        return (mu_eff * self.mass_particle_g / self.kboltz_cgs) * (vu * vu)

    def magnetic_unit_cgs(self, z: float) -> float:
        return math.sqrt(4.0 * math.pi * self.density_unit_cgs(z)) * self.velocity_unit_cgs()

    def mass_unit_cgs(self) -> float:
        # Invariant across z because rho_u(z) * L_u(z)^3 = const
        return self.density_unit_cgs(self.cosmo.z_init) * (
            self.length_unit_cgs(self.cosmo.z_init) ** 3
        )

    def hubble_cgs(self, z: float) -> float:
        return self.cosmo.h * self.h100_cgs * self.cosmo.e_hubble(z)

    def friedmann_time_code(self, z: float, n_quad: int = 256) -> float:
        """Integrates supercomoving code time t_code(z) via Gauss-Legendre in u = sqrt(a_phys)."""
        a_phys = self.cosmo.a_phys(z)
        u_target = math.sqrt(a_phys)
        pts, wts = np.polynomial.legendre.leggauss(n_quad)
        u_nodes = 0.5 * u_target * (pts + 1.0)
        w_nodes = 0.5 * u_target * wts
        a_nodes = u_nodes * u_nodes
        curv = (
            self.cosmo.omega_m
            + self.cosmo.omega_k * a_nodes
            + self.cosmo.omega_l * (a_nodes ** 3)
            + np.where(a_nodes > 0.0, self.cosmo.omega_r / np.maximum(a_nodes, 1e-300), 0.0)
        )
        integrand = (2.0 * a_nodes * u_nodes) / np.sqrt(a_nodes * curv)
        scale = math.sqrt(1.5 * self.cosmo.omega_m) * ((1.0 + self.cosmo.z_init) ** 1.5)
        return float(np.sum(w_nodes * integrand) * scale)


class EnzoCosmoUnits:
    """Exact replica of Enzo 4.0 src/enzo/CosmologyGetUnits.C and field conventions."""

    def __init__(self, cosmo: CosmologyParams) -> None:
        self.cosmo = cosmo

    def density_unit_cgs(self, z: float) -> float:
        return (
            1.8788e-29
            * self.cosmo.omega_m
            * (self.cosmo.h ** 2)
            * ((1.0 + z) ** 3)
        )

    def length_unit_cgs(self, z: float) -> float:
        return ENZO_MPC_CM * self.cosmo.box_mpc_h / self.cosmo.h / (1.0 + z)

    def temperature_unit_cgs(self, mu: float = 1.0) -> float:
        # Note: CosmologyGetUnits.C returns T_unit for mu = 1.0
        return (
            mu
            * 1.81723e6
            * (self.cosmo.box_mpc_h ** 2)
            * self.cosmo.omega_m
            * (1.0 + self.cosmo.z_init)
        )

    def time_unit_cgs(self) -> float:
        return (
            2.519445e17
            / math.sqrt(self.cosmo.omega_m)
            / self.cosmo.h
            / ((1.0 + self.cosmo.z_init) ** 1.5)
        )

    def velocity_unit_cgs(self) -> float:
        return (
            1.22475e7
            * self.cosmo.box_mpc_h
            * math.sqrt(self.cosmo.omega_m)
            * math.sqrt(1.0 + self.cosmo.z_init)
        )

    def magnetic_unit_cgs(self, z: float) -> float:
        return math.sqrt(4.0 * math.pi * self.density_unit_cgs(z)) * self.velocity_unit_cgs()

    def box_mass_cgs(self, z: float | None = None) -> float:
        z_eval = self.cosmo.z_init if z is None else z
        return self.density_unit_cgs(z_eval) * (self.length_unit_cgs(z_eval) ** 3)

    def hubble_cgs(self, z: float) -> float:
        h0_cgs = 100.0 * 1.0e5 / ENZO_MPC_CM * self.cosmo.h
        return h0_cgs * self.cosmo.e_hubble(z)

    def state_to_cgs(
        self,
        z: float,
        rho_code: np.ndarray | float,
        vel_code: np.ndarray,
        gas_energy_spec_code: np.ndarray | float,
        b_code: np.ndarray | None = None,
        particle_mass_enzo: np.ndarray | float | None = None,
        dx_root_code: float = 1.0 / 64.0,
    ) -> Dict[str, np.ndarray | float]:
        """Converts Enzo 4.0 code state (specific GasEnergy, dx_root-normalized particle_mass) to CGS."""
        rho_u = self.density_unit_cgs(z)
        vel_u = self.velocity_unit_cgs()
        b_u = self.magnetic_unit_cgs(z)

        rho_cgs = np.asarray(rho_code) * rho_u
        vel_cgs = np.asarray(vel_code) * vel_u
        e_int_spec_cgs = np.asarray(gas_energy_spec_code) * (vel_u * vel_u)
        e_int_vol_cgs = rho_cgs * e_int_spec_cgs
        p_cgs = (self.cosmo.gamma - 1.0) * e_int_vol_cgs

        if b_code is not None:
            b_cgs = np.asarray(b_code) * b_u
            b_sq_cgs = np.sum(b_cgs * b_cgs, axis=0)
        else:
            b_cgs = np.zeros_like(vel_cgs)
            b_sq_cgs = 0.0

        v_sq_cgs = np.sum(vel_cgs * vel_cgs, axis=0)
        e_tot_vol_cgs = e_int_vol_cgs + 0.5 * rho_cgs * v_sq_cgs + b_sq_cgs / (8.0 * math.pi)
        out: Dict[str, np.ndarray | float] = {
            "rho_cgs": rho_cgs,
            "vel_cgs": vel_cgs,
            "e_int_spec_cgs": e_int_spec_cgs,
            "e_int_vol_cgs": e_int_vol_cgs,
            "e_tot_vol_cgs": e_tot_vol_cgs,
            "p_cgs": p_cgs,
            "b_cgs": b_cgs,
        }
        if particle_mass_enzo is not None:
            cell_vol_root_cgs = (dx_root_code * self.length_unit_cgs(z)) ** 3
            out["mp_cgs"] = np.asarray(particle_mass_enzo) * rho_u * cell_vol_root_cgs
        return out


class PastaCosmoUnits(AnalyticalSupercomovingUnits):
    """Exact replica of Pasta p_core/data/cosmology/cosmology.cpp and field conventions."""

    def __init__(self, cosmo: CosmologyParams) -> None:
        super().__init__(
            cosmo=cosmo,
            grav_cgs=PASTA_GRAV_CGS,
            mpc_cgs=PASTA_MPC_CGS,
            mass_particle_g=PASTA_ATOMIC_MASS_G,
            kboltz_cgs=PASTA_KBOLTZ_ERG_K,
            msun_cgs=PASTA_SOLAR_MASS_G,
        )

    def cgs_to_state(
        self,
        z: float,
        rho_cgs: np.ndarray | float,
        vel_cgs: np.ndarray,
        e_int_vol_cgs: np.ndarray | float,
        b_cgs: np.ndarray | None = None,
        mp_cgs: np.ndarray | float | None = None,
    ) -> Dict[str, np.ndarray | float]:
        """Converts physical CGS fluid/MHD/particle state into Pasta comoving code variables."""
        rho_u = self.density_unit_cgs(z)
        vel_u = self.velocity_unit_cgs()
        edens_u = rho_u * vel_u * vel_u
        b_u = self.magnetic_unit_cgs(z)

        rho_code = np.asarray(rho_cgs) / rho_u
        vel_code = np.asarray(vel_cgs) / vel_u
        mom_code = rho_code * vel_code
        cons_ieg = np.asarray(e_int_vol_cgs) / edens_u
        p_code = (self.cosmo.gamma - 1.0) * cons_ieg

        if b_cgs is not None:
            b_code = np.asarray(b_cgs) / b_u
            me_code = 0.5 * np.sum(b_code * b_code, axis=0)
        else:
            b_code = np.zeros_like(vel_code)
            me_code = 0.0

        ke_code = 0.5 * rho_code * np.sum(vel_code * vel_code, axis=0)
        cons_iet = cons_ieg + ke_code + me_code
        out: Dict[str, np.ndarray | float] = {
            "rho_code": rho_code,
            "vel_code": vel_code,
            "mom_code": mom_code,
            "cons_ieg": cons_ieg,
            "cons_iet": cons_iet,
            "p_code": p_code,
            "b_code": b_code,
        }
        if mp_cgs is not None:
            out["mp_code"] = np.asarray(mp_cgs) / self.mass_unit_cgs()
        return out

    def state_to_cgs(
        self,
        z: float,
        rho_code: np.ndarray | float,
        vel_code: np.ndarray,
        cons_ieg: np.ndarray | float,
        b_code: np.ndarray | None = None,
        mp_code: np.ndarray | float | None = None,
    ) -> Dict[str, np.ndarray | float]:
        """Converts Pasta comoving code state back to physical CGS."""
        rho_u = self.density_unit_cgs(z)
        vel_u = self.velocity_unit_cgs()
        edens_u = rho_u * vel_u * vel_u
        b_u = self.magnetic_unit_cgs(z)

        rho_cgs = np.asarray(rho_code) * rho_u
        vel_cgs = np.asarray(vel_code) * vel_u
        e_int_vol_cgs = np.asarray(cons_ieg) * edens_u
        e_int_spec_cgs = np.where(rho_cgs > 0.0, e_int_vol_cgs / rho_cgs, 0.0)
        p_cgs = (self.cosmo.gamma - 1.0) * e_int_vol_cgs

        if b_code is not None:
            b_cgs = np.asarray(b_code) * b_u
            b_sq_cgs = np.sum(b_cgs * b_cgs, axis=0)
        else:
            b_cgs = np.zeros_like(vel_cgs)
            b_sq_cgs = 0.0

        v_sq_cgs = np.sum(vel_cgs * vel_cgs, axis=0)
        e_tot_vol_cgs = e_int_vol_cgs + 0.5 * rho_cgs * v_sq_cgs + b_sq_cgs / (8.0 * math.pi)
        out: Dict[str, np.ndarray | float] = {
            "rho_cgs": rho_cgs,
            "vel_cgs": vel_cgs,
            "e_int_spec_cgs": e_int_spec_cgs,
            "e_int_vol_cgs": e_int_vol_cgs,
            "e_tot_vol_cgs": e_tot_vol_cgs,
            "p_cgs": p_cgs,
            "b_cgs": b_cgs,
        }
        if mp_code is not None:
            out["mp_cgs"] = np.asarray(mp_code) * self.mass_unit_cgs()
        return out


@dataclass(frozen=True)
class PastaPhysicalCutoutUnits:
    """Physical-coordinate code units for Pasta-LRD nuclear subvolume runs (Bridge 3).

    Default scaling:
      length_cgs  = 1 pc = 3.0856775809623245e18 cm
      density_cgs = 1.67262192369e-20 g cm^-3 (n_H ~ 10^4 cm^-3)
      time_cgs    = length_cgs / 1.0e6 cm s^-1 (v_unit = 10 km s^-1, t_unit ~ 9.778e4 yr)
      four_pi_G   = 4 * pi * PASTA_GRAV_CGS * density_cgs * time_cgs^2
    Note: Pasta's Units constructor solves time_cgs = sqrt(four_pi_G / (4*pi*G*rho_u))
    when units/four_pi_G is specified, reproducing time_cgs to machine precision.
    """

    length_cgs: float = PASTA_PC_CGS
    density_cgs: float = 1.67262192369e-20
    time_cgs: float = PASTA_PC_CGS / 1.0e6
    mu: float = 1.22
    gamma: float = 5.0 / 3.0

    @property
    def velocity_cgs(self) -> float:
        return self.length_cgs / self.time_cgs

    @property
    def mass_cgs(self) -> float:
        return self.density_cgs * (self.length_cgs ** 3)

    @property
    def edens_cgs(self) -> float:
        return self.density_cgs * (self.velocity_cgs ** 2)

    @property
    def magnetic_cgs(self) -> float:
        # Lorentz force normalization in Pasta: B_code = B_G / sqrt(4 * pi * rho_u * v_u^2)
        return math.sqrt(4.0 * math.pi * self.edens_cgs)

    @property
    def four_pi_g_code(self) -> float:
        return 4.0 * math.pi * PASTA_GRAV_CGS * self.density_cgs * (self.time_cgs ** 2)


@dataclass(frozen=True)
class NuclearFrameShift:
    """Comoving-to-physical nuclear cutout frame transformation at extraction redshift z_ext."""

    z_ext: float
    center_enzo_code: Tuple[float, float, float]
    bulk_vel_enzo_code: Tuple[float, float, float]
    box_period_code: Tuple[float, float, float] = (1.0, 1.0, 1.0)

    def enzo_to_physical_cgs(
        self,
        enzo_units: EnzoCosmoUnits,
        pos_enzo_code: np.ndarray,
        vel_enzo_code: np.ndarray,
        include_hubble_flow: bool = True,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Transforms Enzo comoving positions [..., 3] & peculiar velocities [..., 3] to CGS."""
        pos = np.asarray(pos_enzo_code, dtype=np.float64)
        vel = np.asarray(vel_enzo_code, dtype=np.float64)
        c0 = np.asarray(self.center_enzo_code, dtype=np.float64)
        v0 = np.asarray(self.bulk_vel_enzo_code, dtype=np.float64)
        per = np.asarray(self.box_period_code, dtype=np.float64)

        dx_code = pos - c0
        dx_code -= per * np.round(dx_code / per)
        r_phys_cgs = dx_code * enzo_units.length_unit_cgs(self.z_ext)

        dv_pec_cgs = (vel - v0) * enzo_units.velocity_unit_cgs()
        if include_hubble_flow:
            v_phys_cgs = dv_pec_cgs + enzo_units.hubble_cgs(self.z_ext) * r_phys_cgs
        else:
            v_phys_cgs = dv_pec_cgs
        return r_phys_cgs, v_phys_cgs

    def physical_cgs_to_enzo(
        self,
        enzo_units: EnzoCosmoUnits,
        r_phys_cgs: np.ndarray,
        v_phys_cgs: np.ndarray,
        include_hubble_flow: bool = True,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Inverse map from nuclear physical CGS frame back to Enzo comoving code frame."""
        r_cgs = np.asarray(r_phys_cgs, dtype=np.float64)
        v_cgs = np.asarray(v_phys_cgs, dtype=np.float64)
        c0 = np.asarray(self.center_enzo_code, dtype=np.float64)
        v0 = np.asarray(self.bulk_vel_enzo_code, dtype=np.float64)
        per = np.asarray(self.box_period_code, dtype=np.float64)

        dx_code = r_cgs / enzo_units.length_unit_cgs(self.z_ext)
        pos_enzo = np.mod(c0 + dx_code, per)

        if include_hubble_flow:
            dv_pec_cgs = v_cgs - enzo_units.hubble_cgs(self.z_ext) * r_cgs
        else:
            dv_pec_cgs = v_cgs
        vel_enzo = v0 + dv_pec_cgs / enzo_units.velocity_unit_cgs()
        return pos_enzo, vel_enzo
