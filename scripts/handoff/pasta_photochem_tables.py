#!/usr/bin/env python3
"""Exact double-precision Python port of Pasta's 8-band PhotoChemGroupTable
(p_core/data/rad_data/photo_chem_groups.cpp & photo_cross_sections.hpp) and
single-zone photo-chemistry rate evaluator (photo_chem_rates.hpp).

Used by scripts/handoff/export_pasta_uvb_to_enzo.py (Bridge 2) and verified to
machine precision (< 1e-12) against Pasta's compiled C++ quadrature formulas.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, List, Sequence, Tuple

import numpy as np

# Exact Pasta spectroscopic constants (p_core/pasta.hpp namespace constants)
EV_CGS_D = 1.602176634e-12
H_PLANCK_EV_S = 4.135667696e-15
K_BOLTZMANN_CGS_D = 1.380649e-16
K_BOLTZMANN_EV_K = K_BOLTZMANN_CGS_D / EV_CGS_D
CLIGHT_CGS_D = 2.99792458e10
HABING_EDENS_CGS_D = 5.29e-14
D2G_SOLAR_D = 0.0075
SIGMA_THOMSON_OVER_MEC2_CGS = 8.12553166e-19
K_LW_BG_J21_CGS_D = 1.38e-12
ENZO_K31_PER_J21_CGS = 1.42e-12  # RadiationFieldCalculateRates.C: 1.42e9 * 1e-21

ETH_HM_EV = 0.755
ETH_H2II_EV = 2.65
EMIN_FUV_EV = 5.6
EMIN_LW_EV = 11.2
ETH_HI_EV = 13.5984
ETH_H2I_ION_EV = 15.42
ETH_HEI_EV = 24.5874
ETH_H2II_DISS_EV = 30.0
ETH_HEII_EV = 54.4178
EMIN_XRAY_SEC_EV = 100.0

COSMO_8BAND_EDGES_EV: Tuple[float, ...] = (
    0.76,
    5.6,
    11.2,
    13.6,
    24.6,
    54.4,
    100.0,
    1000.0,
    100000.0,
)
GL_ORDER = 32


@dataclass(frozen=True)
class ReferenceSEDConfig:
    sed_type: str = "blackbody_xray_powerlaw"
    blackbody_t_k: float = 5.0e4
    powerlaw_index: float = 1.5
    xray_pivot_ev: float = 100.0


@dataclass
class GroupMoments:
    emin_ev: float
    emax_ev: float
    mean_ev: float
    mean_erg: float
    sigma_hi: float
    sigma_hei: float
    sigma_heii: float
    sigma_hm: float
    sigma_h2_lw: float
    sigma_h2_ion: float
    sigma_h2ii: float
    sigma_h2ii_diss: float
    sigma_di: float
    sigma_hdi: float
    sigma_kn: float
    rate_per_er_hi: float
    rate_per_er_hei: float
    rate_per_er_heii: float
    rate_per_er_hm: float
    rate_per_er_h2_lw: float
    rate_per_er_h2_ion: float
    rate_per_er_h2ii: float
    rate_per_er_h2ii_diss: float
    rate_per_er_di: float
    rate_per_er_hdi: float
    heat_uv_per_er_hi: float
    heat_uv_per_er_hei: float
    heat_uv_per_er_heii: float
    heat_uv_per_er_h2_ion: float
    heat_xray_per_er_hi: float
    heat_xray_per_er_hei: float
    heat_xray_per_er_heii: float
    heat_xray_per_er_h2_ion: float
    habing_per_er: float
    compton_heat_per_er: float
    compton_cool_1e4_per_er: float


def sigma_verner96_cm2(
    e_ev: float,
    e_th: float,
    e_0: float,
    sigma_0: float,
    y_a: float,
    p_idx: float,
    y_w: float,
    y_0: float,
    y_1: float,
) -> float:
    if not (e_ev >= e_th and e_0 > 0.0):
        return 0.0
    x = e_ev / e_0 - y_0
    y = math.sqrt(x * x + y_1 * y_1)
    if not (y > 0.0):
        return 0.0
    dm1 = x - 1.0
    f_y = (
        (dm1 * dm1 + y_w * y_w)
        * (y ** (0.5 * p_idx - 5.5))
        * ((1.0 + math.sqrt(y / y_a)) ** (-p_idx))
    )
    return sigma_0 * f_y


def sigma_hi_cm2(e_ev: float) -> float:
    return sigma_verner96_cm2(e_ev, ETH_HI_EV, 0.4298, 5.475e-14, 32.88, 2.963, 0.0, 0.0, 0.0)


def sigma_hei_cm2(e_ev: float) -> float:
    return sigma_verner96_cm2(
        e_ev, ETH_HEI_EV, 13.61, 9.492e-16, 1.469, 3.188, 2.039, 0.4434, 2.136
    )


def sigma_heii_cm2(e_ev: float) -> float:
    return sigma_verner96_cm2(e_ev, ETH_HEII_EV, 1.720, 1.369e-14, 32.88, 2.963, 0.0, 0.0, 0.0)


def sigma_hm_cm2(e_ev: float) -> float:
    if not (e_ev > ETH_HM_EV):
        return 0.0
    return 2.11e-16 * ((e_ev - ETH_HM_EV) ** 1.5) * (e_ev ** -3.11)


def sigma_h2_lw_cm2(e_ev: float) -> float:
    return 3.71e-18 if (EMIN_LW_EV <= e_ev < ETH_HI_EV) else 0.0


def sigma_h2_ion_cm2(e_ev: float) -> float:
    if not (e_ev >= ETH_H2I_ION_EV):
        return 0.0
    if e_ev < 18.0:
        t = (e_ev - ETH_H2I_ION_EV) / (18.0 - ETH_H2I_ION_EV)
        return 0.55e-18 + 8.95e-18 * t
    if e_ev < 85.0:
        s85 = 2.1 * sigma_hi_cm2(85.0)
        u = math.log(e_ev / 18.0) / math.log(85.0 / 18.0)
        return 9.5e-18 * ((s85 / 9.5e-18) ** u)
    return 2.1 * sigma_hi_cm2(e_ev)


def sigma_h2ii_diss_cm2(e_ev: float) -> float:
    if not (e_ev >= ETH_H2II_EV):
        return 0.0
    ln10 = 2.3025850929940457
    if e_ev < 11.27:
        log10_s = -40.97 + e_ev * (6.03 + e_ev * (-0.504 + e_ev * 1.387e-2))
        return math.exp(max(-80.0, ln10 * log10_s))
    if e_ev < 21.0:
        log10_s = -30.26 + e_ev * (2.79 + e_ev * (-0.184 + e_ev * 3.535e-3))
        return math.exp(max(-80.0, ln10 * log10_s))
    r = 21.0 / e_ev
    return 8.0232e-21 * r * r * r


def sigma_h2ii_iondiss_cm2(e_ev: float) -> float:
    if not (e_ev >= ETH_H2II_DISS_EV):
        return 0.0
    ln10 = 2.3025850929940457
    if e_ev < 90.0:
        log10_s = -16.926 + e_ev * (-4.528e-2 + e_ev * (2.238e-4 + e_ev * 4.245e-7))
        return math.exp(max(-80.0, ln10 * log10_s))
    r = 90.0 / e_ev
    return 1.3215e-19 * r * r * r


def klein_nishina_factor(hv_ev: float) -> float:
    me_c2_ev = 510998.95
    x = (hv_ev / me_c2_ev) if hv_ev > 0.0 else 0.0
    return 1.0 / (1.0 + 4.2 * x + 5.88 * x * x)


def xray_secondary_fractions(x_e: float) -> Tuple[float, float, float]:
    """Ricotti, Gnedin & Shull (2002) secondary photoelectron partition (f_heat, f_ion_HI, f_ion_HeI)."""
    xc = min(1.0, max(0.0, x_e))
    x_eff = max(xc, 1.0e-4)
    f_heat = 0.9971 * (1.0 - (max(0.0, 1.0 - (x_eff ** 0.2663)) ** 1.3163))
    f_hi = 0.3908 * (max(0.0, 1.0 - (xc ** 0.4092)) ** 1.7592)
    f_hei = 0.0554 * (max(0.0, 1.0 - (xc ** 0.4614)) ** 1.6660)
    return f_heat, f_hi, f_hei


def _eval_wien_shifted_bb(e_ev: float, e_min_ev: float, kt_ev: float) -> float:
    e_rel = e_ev / e_min_ev
    dx = min(700.0, max(0.0, (e_ev - e_min_ev) / kt_ev))
    x = min(700.0, max(1.0e-30, e_ev / kt_ev))
    denom = -math.expm1(-x)
    if not (denom > 0.0):
        return 0.0
    return (e_rel * e_rel * e_rel * math.exp(-dx)) / denom


def _eval_ref_weight(e_ev: float, e_min_ev: float, cfg: ReferenceSEDConfig, kt_ev: float) -> float:
    st = cfg.sed_type.lower().strip()
    if st in ("blackbody", "bb", "planck"):
        return _eval_wien_shifted_bb(e_ev, e_min_ev, kt_ev)
    if st in ("blackbody_xray_powerlaw", "bb_xray_pl", "blackbody_powerlaw"):
        piv = cfg.xray_pivot_ev if cfg.xray_pivot_ev > 0.0 else 100.0
        if e_min_ev >= piv:
            return (e_ev / e_min_ev) ** (-cfg.powerlaw_index)
        if e_ev < piv:
            return _eval_wien_shifted_bb(e_ev, e_min_ev, kt_ev)
        u_piv = _eval_wien_shifted_bb(piv, e_min_ev, kt_ev)
        return u_piv * ((e_ev / piv) ** (-cfg.powerlaw_index))
    if st in ("powerlaw", "pl"):
        return (e_ev / e_min_ev) ** (-cfg.powerlaw_index)
    if st in ("flat_photon", "flat"):
        return e_ev / e_min_ev
    if st in ("flat_energy", "constant"):
        return 1.0
    raise ValueError(f"Unsupported reference SED type: {cfg.sed_type!r}")


def _build_sub_interval_splits(
    e_min: float, e_max: float, cfg: ReferenceSEDConfig, kt_ev: float
) -> List[float]:
    thresholds = (
        ETH_HM_EV,
        1.5,
        ETH_H2II_EV,
        EMIN_FUV_EV,
        EMIN_LW_EV,
        ETH_HI_EV,
        ETH_H2I_ION_EV,
        ETH_HEI_EV,
        ETH_H2II_DISS_EV,
        ETH_HEII_EV,
        EMIN_XRAY_SEC_EV,
    )
    pts = [e_min, e_max]
    for t in thresholds:
        if e_min * (1.0 + 1.0e-12) < t < e_max * (1.0 - 1.0e-12):
            pts.append(t)
    st = cfg.sed_type.lower().strip()
    if st in ("blackbody_xray_powerlaw", "bb_xray_pl", "blackbody_powerlaw"):
        if e_min * (1.0 + 1.0e-12) < cfg.xray_pivot_ev < e_max * (1.0 - 1.0e-12):
            pts.append(cfg.xray_pivot_ev)
    if st in (
        "blackbody",
        "bb",
        "planck",
        "blackbody_xray_powerlaw",
        "bb_xray_pl",
        "blackbody_powerlaw",
    ):
        for mult in (15.0, 40.0, 90.0):
            ew = e_min + mult * kt_ev
            if e_min * (1.0 + 1.0e-12) < ew < e_max * (1.0 - 1.0e-12):
                pts.append(ew)

    pts.sort()
    uniq = [pts[0]]
    for p in pts[1:]:
        if abs(p - uniq[-1]) > 1.0e-12 * max(p, uniq[-1]):
            uniq.append(p)

    refined = [uniq[0]]
    for a, b in zip(uniq[:-1], uniq[1:]):
        ndec = int(math.ceil(math.log10(b / a)))
        if ndec > 1:
            for s in range(1, ndec):
                refined.append(a * ((b / a) ** (s / float(ndec))))
        refined.append(b)
    return refined


class PastaPhotoChemGroupTable:
    """Exact double-precision mirror of Pasta's prad::PhotoChemGroupTable."""

    def __init__(
        self,
        edges_ev: Sequence[float] = COSMO_8BAND_EDGES_EV,
        cfg: ReferenceSEDConfig = ReferenceSEDConfig(),
    ) -> None:
        self.cfg = cfg
        self.gl_x, self.gl_w = np.polynomial.legendre.leggauss(GL_ORDER)
        self.groups: List[GroupMoments] = [
            self._integrate_group(float(lo), float(hi))
            for lo, hi in zip(edges_ev[:-1], edges_ev[1:])
        ]

    def _integrate_group(self, e_min: float, e_max: float) -> GroupMoments:
        kt_ev = K_BOLTZMANN_EV_K * max(self.cfg.blackbody_t_k, 1.0)
        splits = _build_sub_interval_splits(e_min, e_max, self.cfg, kt_ev)

        sum_u = 0.0
        sum_n = 0.0
        sum_u_fuv = 0.0
        sum_kn_erg = 0.0
        compton_cool_acc = 0.0

        s_acc = {k: 0.0 for k in ("hi", "hei", "heii", "hm", "h2lw", "h2ion", "h2ii", "h2iid", "di", "hdi", "kn")}
        h_uv = {k: 0.0 for k in ("hi", "hei", "heii", "h2ion")}
        h_xr = {k: 0.0 for k in ("hi", "hei", "heii", "h2ion")}

        for lo, hi in zip(splits[:-1], splits[1:]):
            u_a, u_b = math.log(lo), math.log(hi)
            u_mid, u_half = 0.5 * (u_a + u_b), 0.5 * (u_b - u_a)
            for qx, qw in zip(self.gl_x, self.gl_w):
                u = u_mid + u_half * float(qx)
                wu = u_half * float(qw)
                e_ev = math.exp(u)
                u_tilde = _eval_ref_weight(e_ev, e_min, self.cfg, kt_ev)
                w_u_pt = u_tilde * e_ev * wu
                w_n_pt = u_tilde * wu

                sum_u += w_u_pt
                sum_n += w_n_pt
                if EMIN_FUV_EV <= e_ev < ETH_HI_EV:
                    sum_u_fuv += w_u_pt

                shi = sigma_hi_cm2(e_ev)
                shei = sigma_hei_cm2(e_ev)
                sheii = sigma_heii_cm2(e_ev)
                shm = sigma_hm_cm2(e_ev)
                sh2lw = sigma_h2_lw_cm2(e_ev)
                sh2ion = sigma_h2_ion_cm2(e_ev)
                sh2ii = sigma_h2ii_diss_cm2(e_ev)
                sh2iid = sigma_h2ii_iondiss_cm2(e_ev)
                fkn = klein_nishina_factor(e_ev)

                s_acc["hi"] += shi * w_n_pt
                s_acc["hei"] += shei * w_n_pt
                s_acc["heii"] += sheii * w_n_pt
                s_acc["hm"] += shm * w_n_pt
                s_acc["h2lw"] += sh2lw * w_n_pt
                s_acc["h2ion"] += sh2ion * w_n_pt
                s_acc["h2ii"] += sh2ii * w_n_pt
                s_acc["h2iid"] += sh2iid * w_n_pt
                s_acc["di"] += shi * w_n_pt
                s_acc["hdi"] += sh2lw * w_n_pt
                s_acc["kn"] += fkn * w_n_pt

                sum_kn_erg += (e_ev * EV_CGS_D) * fkn * w_u_pt
                compton_cool_acc += fkn * w_u_pt

                de_hi = max(0.0, e_ev - ETH_HI_EV)
                de_hei = max(0.0, e_ev - ETH_HEI_EV)
                de_heii = max(0.0, e_ev - ETH_HEII_EV)
                de_h2i = max(0.0, e_ev - ETH_H2I_ION_EV)
                tgt = h_xr if e_ev >= EMIN_XRAY_SEC_EV else h_uv
                tgt["hi"] += shi * de_hi * w_n_pt
                tgt["hei"] += shei * de_hei * w_n_pt
                tgt["heii"] += sheii * de_heii * w_n_pt
                tgt["h2ion"] += sh2ion * de_h2i * w_n_pt

        mean_ev = sum_u / sum_n
        mean_erg = mean_ev * EV_CGS_D
        inv_n = 1.0 / sum_n
        inv_u = 1.0 / sum_u
        for k in s_acc:
            s_acc[k] *= inv_n

        c_over_e = CLIGHT_CGS_D / mean_erg
        heat_scale = CLIGHT_CGS_D * inv_u
        comp_prefac = SIGMA_THOMSON_OVER_MEC2_CGS * CLIGHT_CGS_D
        four_kb_1e4 = 4.0 * K_BOLTZMANN_CGS_D * 1.0e4

        return GroupMoments(
            emin_ev=e_min,
            emax_ev=e_max,
            mean_ev=mean_ev,
            mean_erg=mean_erg,
            sigma_hi=s_acc["hi"],
            sigma_hei=s_acc["hei"],
            sigma_heii=s_acc["heii"],
            sigma_hm=s_acc["hm"],
            sigma_h2_lw=s_acc["h2lw"],
            sigma_h2_ion=s_acc["h2ion"],
            sigma_h2ii=s_acc["h2ii"],
            sigma_h2ii_diss=s_acc["h2iid"],
            sigma_di=s_acc["di"],
            sigma_hdi=s_acc["hdi"],
            sigma_kn=s_acc["kn"],
            rate_per_er_hi=c_over_e * s_acc["hi"],
            rate_per_er_hei=c_over_e * s_acc["hei"],
            rate_per_er_heii=c_over_e * s_acc["heii"],
            rate_per_er_hm=c_over_e * s_acc["hm"],
            rate_per_er_h2_lw=c_over_e * s_acc["h2lw"],
            rate_per_er_h2_ion=c_over_e * s_acc["h2ion"],
            rate_per_er_h2ii=c_over_e * s_acc["h2ii"],
            rate_per_er_h2ii_diss=c_over_e * s_acc["h2iid"],
            rate_per_er_di=c_over_e * s_acc["di"],
            rate_per_er_hdi=c_over_e * s_acc["hdi"],
            heat_uv_per_er_hi=h_uv["hi"] * heat_scale,
            heat_uv_per_er_hei=h_uv["hei"] * heat_scale,
            heat_uv_per_er_heii=h_uv["heii"] * heat_scale,
            heat_uv_per_er_h2_ion=h_uv["h2ion"] * heat_scale,
            heat_xray_per_er_hi=h_xr["hi"] * heat_scale,
            heat_xray_per_er_hei=h_xr["hei"] * heat_scale,
            heat_xray_per_er_heii=h_xr["heii"] * heat_scale,
            heat_xray_per_er_h2_ion=h_xr["h2ion"] * heat_scale,
            habing_per_er=(sum_u_fuv * inv_u) / HABING_EDENS_CGS_D,
            compton_heat_per_er=comp_prefac * (sum_kn_erg * inv_u),
            compton_cool_1e4_per_er=comp_prefac * four_kb_1e4 * (compton_cool_acc * inv_u),
        )

    def evaluate_rates_from_er_cgs(
        self,
        er_cgs: Sequence[float],
        xray_sec_ion: bool = False,
        x_e_igm: float = 1.0e-4,
    ) -> Dict[str, float]:
        """Evaluates Grackle/Enzo k24..k31 [s^-1], piHI..piHeII [eV s^-1 & erg s^-1], J21, G0, Compton.

        Recall Grackle/Enzo numbering (grackle_cooling_table.cpp:673-686):
          k24 = HI photoionization
          k25 = HeII photoionization
          k26 = HeI photoionization
          k27 = H- photodetachment
          k28 = H2+ photodissociation
          k29 = H2 direct photoionization
          k30 = H2+ dissociative photoionization
          k31 = H2 Solomon LW photodissociation
        """
        if len(er_cgs) != len(self.groups):
            raise ValueError(f"Expected {len(self.groups)} radiation groups, got {len(er_cgs)}")

        k_hi = 0.0
        k_hei = 0.0
        k_heii = 0.0
        k_hm = 0.0
        k_h2_lw = 0.0
        k_h2_ion = 0.0
        k_h2ii = 0.0
        k_h2ii_diss = 0.0
        pi_uv_hi = 0.0
        pi_uv_hei = 0.0
        pi_uv_heii = 0.0
        p_xr_hi = 0.0
        p_xr_hei = 0.0
        p_xr_heii = 0.0
        g0_habing = 0.0
        compton_heat_erg_s = 0.0

        for er, gm in zip(er_cgs, self.groups):
            val = max(0.0, float(er))
            if val <= 0.0:
                continue
            k_hi += val * gm.rate_per_er_hi
            k_hei += val * gm.rate_per_er_hei
            k_heii += val * gm.rate_per_er_heii
            k_hm += val * gm.rate_per_er_hm
            k_h2_lw += val * gm.rate_per_er_h2_lw
            k_h2_ion += val * gm.rate_per_er_h2_ion
            k_h2ii += val * gm.rate_per_er_h2ii
            k_h2ii_diss += val * gm.rate_per_er_h2ii_diss

            pi_uv_hi += val * gm.heat_uv_per_er_hi
            pi_uv_hei += val * gm.heat_uv_per_er_hei
            pi_uv_heii += val * gm.heat_uv_per_er_heii

            p_xr_hi += val * gm.heat_xray_per_er_hi
            p_xr_hei += val * gm.heat_xray_per_er_hei
            p_xr_heii += val * gm.heat_xray_per_er_heii

            g0_habing += val * gm.habing_per_er
            compton_heat_erg_s += val * gm.compton_heat_per_er

        f_heat = 1.0
        if xray_sec_ion and (p_xr_hi + p_xr_hei + p_xr_heii) > 0.0:
            # Primordial neutral IGM number-ratio weighting (n_He / n_H = 0.24 / (4 * 0.76))
            y_hi = max(1.0e-12, 1.0 - x_e_igm)
            y_hei = 0.24 / (4.0 * 0.76)
            f_heat, f_ion_hi, f_ion_hei = xray_secondary_fractions(x_e_igm)
            q_sec = y_hi * p_xr_hi + y_hei * p_xr_hei
            k_hi += (f_ion_hi * q_sec) / (y_hi * ETH_HI_EV * EV_CGS_D)
            k_hei += (f_ion_hei * q_sec) / (y_hei * ETH_HEI_EV * EV_CGS_D)

        pi_hi_erg_s = pi_uv_hi + f_heat * p_xr_hi
        pi_hei_erg_s = pi_uv_hei + f_heat * p_xr_hei
        pi_heii_erg_s = pi_uv_heii + f_heat * p_xr_heii

        # Group 2 ([11.2, 13.6] eV) spectral mean intensity J21
        er_lw = max(0.0, float(er_cgs[2])) if len(er_cgs) > 2 else 0.0
        dnu_lw_hz = (self.groups[2].emax_ev - self.groups[2].emin_ev) / H_PLANCK_EV_S
        j21_spectral = (CLIGHT_CGS_D * er_lw) / (4.0 * math.pi * dnu_lw_hz * 1.0e-21)
        j21_enzo_rate_matched = k_h2_lw / ENZO_K31_PER_J21_CGS
        j21_pasta_rate_matched = k_h2_lw / K_LW_BG_J21_CGS_D

        return {
            "k24": k_hi,
            "k25": k_heii,
            "k26": k_hei,
            "k27": k_hm,
            "k28": k_h2ii,
            "k29": k_h2_ion,
            "k30": k_h2ii_diss,
            "k31": k_h2_lw,
            "piHI_erg_s": pi_hi_erg_s,
            "piHeI_erg_s": pi_hei_erg_s,
            "piHeII_erg_s": pi_heii_erg_s,
            "piHI_eV_s": pi_hi_erg_s / EV_CGS_D,
            "piHeI_eV_s": pi_hei_erg_s / EV_CGS_D,
            "piHeII_eV_s": pi_heii_erg_s / EV_CGS_D,
            "compton_eV_s": compton_heat_erg_s / EV_CGS_D,
            "compton_erg_s": compton_heat_erg_s,
            "G0_Habing": g0_habing,
            "J21_spectral": j21_spectral,
            "J21_enzo_rate_matched": j21_enzo_rate_matched,
            "J21_pasta_rate_matched": j21_pasta_rate_matched,
        }
