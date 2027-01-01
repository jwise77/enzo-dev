#!/usr/bin/env python3
"""End-to-end Phase 1.5 Enzo 4.0 -> Pasta-LRD nuclear cutout conservation & relay test.

Synthesizes a 2-level magnetized Enzo 4.0 snapshot pair (`DD0000`, `DD0001`) containing:
  - 12 primordial species (H, He, H-, H2, H2+, D, D+, HD, e-)
  - 10 AEOS metals (primary + Pop III `*_Density_2` channels)
  - 6 coupled two-size dust species (C, MgSil, FeSil small/large)
  - Divergence-free non-uniform magnetic field (B_x, B_y, B_z)
  - Dark-matter particle, dual-channel `.star_abundances`-tagged Pop II+III star,
    accreting SmartStar SMS, and spinning SmartStar BH (real Enzo attribute names)
Converts the pair via `scripts/handoff/enzo4_to_pasta_cutout.py` onto a 2:1-balanced
octree (`root_nx=16, block_nx=8, max_pasta_level=1`, finest effective 32^3) and asserts:
  1. < 1e-11 relative conservation of gas mass, 3D linear momentum, thermal energy,
     per-species H/He/D/metal/dust masses, and stellar/BH masses at t = 0.
  2. Machine-zero magnetic divergence max |div B| dx / B_rms < 1e-14 inside every block
     AND exact shared-edge consistency (zero flux jump) across every 2:1 octree seam.
  3. Exact discrete tangential curl parity of `/BoundaryFrames/shell_mag_A` against Pasta's
     `CurlShellMagAToB` across all 6 faces (`fi = 0..5`) for non-uniform 3D fields (`C5`).
  4. Accurate dual-channel `.star_abundances`, real Enzo SmartStar attributes (`identifier`,
     `creation_time`, `metallicity`, `WillDelete`, `TimeIndex`, `SmartStarSpin`),
     `/RankParticles` (`ParticleIOFormat=1`), and 64-bit `PINT` ID handling (`C4`).
  5. Exact comoving `CosmologyGetUnits` velocity/thermal/magnetic unit conversion (`C3`),
     conservative 3D Barth-Jespersen PLM positivity (`I1`), and Galilean drift tracking (`I2`).
  6. When `PASTA_CUTOUT_EXE` (or `/tmp/pasta_build_p1_5_mpi/Pasta`) is available, runs Pasta
     across 1, 2, and 4 MPI ranks sequentially (scrubbed OpenMP affinity), verifying MPI
     parity and shock-free radiative spin-up gate unlock after `2 R_cut / c`.
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np

# Ensure scripts/handoff is importable when run directly.
_REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(_REPO_ROOT, "scripts", "handoff"))
import enzo4_to_pasta_cutout as e2p  # noqa: E402


def _mpirun_prefix(nr: int) -> list[str]:
    """Build mpirun command prefix, probing `--bind-to` support before passing `--bind-to none`."""
    cmd = ["mpirun"]
    try:
        hp = subprocess.run(["mpirun", "--help"], capture_output=True, text=True, check=False)
        help_txt = (hp.stdout or "") + " " + (hp.stderr or "")
        if "--bind-to" in help_txt:
            cmd.extend(["--bind-to", "none"])
    except OSError:
        pass
    cmd.extend(["-np", str(nr)])
    return cmd


def _pasta_curl_shell_mag_a_to_b(
    shell_mag_a: np.ndarray, slab_bounds: np.ndarray,
) -> np.ndarray:
    """Exact Python mirror of Pasta 45f41002fe `CurlShellMagAToB` across all 6 faces."""
    _, _, ns_p1, nx_p1, _ = shell_mag_a.shape
    ns = ns_p1 - 1
    nx = nx_p1 - 1
    b_out = np.zeros((6, 3, ns, nx, nx), dtype=np.float64)
    for fi in range(6):
        tan_axis = 1 if fi < 2 else 0
        dx_s = (slab_bounds[fi, 3 + tan_axis] - slab_bounds[fi, tan_axis]) / float(nx)
        inv_dx = 1.0 / dx_s
        a = shell_mag_a[fi]
        bx_l = (a[2, :-1, 1:, :-1] - a[2, :-1, :-1, :-1]) * inv_dx - (a[1, 1:, :-1, :-1] - a[1, :-1, :-1, :-1]) * inv_dx
        bx_r = (a[2, :-1, 1:, 1:] - a[2, :-1, :-1, 1:]) * inv_dx - (a[1, 1:, :-1, 1:] - a[1, :-1, :-1, 1:]) * inv_dx
        by_l = (a[0, 1:, :-1, :-1] - a[0, :-1, :-1, :-1]) * inv_dx - (a[2, :-1, :-1, 1:] - a[2, :-1, :-1, :-1]) * inv_dx
        by_r = (a[0, 1:, 1:, :-1] - a[0, :-1, 1:, :-1]) * inv_dx - (a[2, :-1, 1:, 1:] - a[2, :-1, 1:, :-1]) * inv_dx
        bz_l = (a[1, :-1, :-1, 1:] - a[1, :-1, :-1, :-1]) * inv_dx - (a[0, :-1, 1:, :-1] - a[0, :-1, :-1, :-1]) * inv_dx
        bz_r = (a[1, 1:, :-1, 1:] - a[1, 1:, :-1, :-1]) * inv_dx - (a[0, 1:, 1:, :-1] - a[0, 1:, :-1, :-1]) * inv_dx
        b_out[fi, 0] = 0.5 * (bx_l + bx_r)
        b_out[fi, 1] = 0.5 * (by_l + by_r)
        b_out[fi, 2] = 0.5 * (bz_l + bz_r)
    return b_out


def _write_synthetic_enzo_snapshot(
    snap_base: str,
    time_code: float,
    inflow_scale: float,
) -> dict[str, object]:
    """Write a 2-level magnetized Enzo 4.0 snapshot covering [-64, +64] pc (code [0, 1])."""
    dom_pc = 128.0
    len_u = dom_pc * e2p.PC_CM
    rho_u = e2p.NUC_DENSITY_CGS
    time_u = e2p.NUC_TIME_CGS
    vel_u = len_u / time_u
    gamma = 5.0 / 3.0
    dx0_code = 1.0 / 32.0  # 4 pc -> matches Pasta root_nx=16 over [-32, +32] pc
    spin_param = 0.674351

    with open(snap_base, "w", encoding="utf-8") as f:
        f.write(
            f"ComovingCoordinates = 0\n"
            f"InitialTime = {time_code:.17g}\n"
            f"DensityUnits = {rho_u:.17e}\n"
            f"LengthUnits = {len_u:.17e}\n"
            f"TimeUnits = {time_u:.17e}\n"
            f"Gamma = {gamma:.17g}\n"
            f"DomainLeftEdge = 0.0 0.0 0.0\n"
            f"DomainRightEdge = 1.0 1.0 1.0\n"
            f"LeftFaceBoundaryCondition = 3 3 3\n"
            f"RightFaceBoundaryCondition = 3 3 3\n"
            f"PopIIIMetalCriticalFraction = 1.0e-6\n"
            f"SmartStarSpin = {spin_param:.6f}\n"
        )

    h5_name = os.path.basename(snap_base) + ".cpu0000"
    h5_path = snap_base + ".cpu0000"

    # Grid 1 = level 0 [0,1]^3 (32^3); Grid 2 = level 1 [0.375,0.625]^3 (16^3).
    with open(snap_base + ".hierarchy", "w", encoding="utf-8") as f:
        f.write(
            f"Grid = 1\n"
            f"GridDimension = 38 38 38\n"
            f"GridStartIndex = 3 3 3\n"
            f"GridEndIndex = 34 34 34\n"
            f"GridLeftEdge = 0.0 0.0 0.0\n"
            f"GridRightEdge = 1.0 1.0 1.0\n"
            f"BaryonFileName = {h5_name}\n"
            f"ParticleFileName = {h5_name}\n\n"
            f"Grid = 2\n"
            f"GridDimension = 22 22 22\n"
            f"GridStartIndex = 3 3 3\n"
            f"GridEndIndex = 18 18 18\n"
            f"GridLeftEdge = 0.375 0.375 0.375\n"
            f"GridRightEdge = 0.625 0.625 0.625\n"
            f"BaryonFileName = {h5_name}\n"
            f"ParticleFileName = {h5_name}\n"
        )

    def make_fields(left_c: np.ndarray, dx_c: float, n: int) -> dict[str, np.ndarray]:
        xc = (left_c[0] + (np.arange(n) + 0.5) * dx_c - 0.5) * dom_pc
        yc = (left_c[1] + (np.arange(n) + 0.5) * dx_c - 0.5) * dom_pc
        zc = (left_c[2] + (np.arange(n) + 0.5) * dx_c - 0.5) * dom_pc
        zz, yy, xx = np.meshgrid(zc, yc, xc, indexing="ij")
        r2 = xx * xx + yy * yy + zz * zz
        rho = inflow_scale * (1.0 + 0.4 * np.exp(-r2 / 200.0))
        vx_cgs = (0.4e5 - 2.0e5 * (xx / 32.0) - 0.5e5 * (yy / 32.0)) * inflow_scale
        vy_cgs = (-0.25e5 - 2.0e5 * (yy / 32.0) + 0.5e5 * (xx / 32.0)) * inflow_scale
        vz_cgs = (0.15e5 - 1.5e5 * (zz / 32.0)) * inflow_scale
        vx = vx_cgs / vel_u
        vy = vy_cgs / vel_u
        vz = vz_cgs / vel_u
        eint_p = 1.5 * inflow_scale * (1.0 + 0.2 * np.exp(-r2 / 150.0))
        ge = (eint_p / rho) * ((e2p.NUC_VEL_CGS / vel_u) ** 2)
        k0 = 2.0 * np.pi / 64.0
        b_amp = 0.05 * (e2p.NUC_VEL_CGS / vel_u)
        bx = b_amp * (1.0 + 0.3 * np.sin(k0 * yy) + 0.2 * np.cos(k0 * zz))
        by = b_amp * (0.4 + 0.3 * np.cos(k0 * zz) + 0.15 * np.sin(k0 * xx))
        bz = b_amp * (-0.2 + 0.25 * np.sin(k0 * xx) + 0.2 * np.cos(k0 * yy))
        te = ge + 0.5 * (vx * vx + vy * vy + vz * vz) + 0.5 * (bx * bx + by * by + bz * bz) / rho

        fields = {
            "Density": rho,
            "x-velocity": vx,
            "y-velocity": vy,
            "z-velocity": vz,
            "GasEnergy": ge,
            "TotalEnergy": te,
            "Bx": bx,
            "By": by,
            "Bz": bz,
            "HI_Density": 0.60 * rho,
            "HII_Density": 0.14 * rho,
            "HeI_Density": 0.20 * rho,
            "HeII_Density": 0.03 * rho,
            "HeIII_Density": 0.01 * rho,
            "HM_Density": 1.0e-6 * rho,
            "H2I_Density": 0.018 * rho,
            "H2II_Density": 1.0e-5 * rho,
            "DI_Density": 1.5e-5 * rho,
            "DII_Density": 2.0e-6 * rho,
            "HDI_Density": 1.0e-6 * rho,
            "Metal_Density": 0.0012 * rho,
            "SN_Colour": 0.0005 * rho,
        }
        for idx, sym in enumerate(e2p.AEOS_SYMBOLS):
            base = e2p.AEOS_SOLAR_REL[idx] * 0.0012 * rho
            p3 = e2p.AEOS_SOLAR_REL[idx] * 0.0005 * rho
            fields[f"{sym}_Density"] = base
            fields[f"{sym}_Density_2"] = p3
        for idx, dname in enumerate(e2p.DUST_LABELS):
            fields[dname] = (1.0e-4 * (idx + 1)) * rho
        return fields

    g1_fields = make_fields(np.array([0.0, 0.0, 0.0]), dx0_code, 32)
    g2_fields = make_fields(np.array([0.375, 0.375, 0.375]), 0.5 * dx0_code, 16)

    m_dm_code = 100.0 / (dx0_code ** 3)
    m_star_code = 250.0 / ((0.5 * dx0_code) ** 3)
    m_sms_code = 1200.0 / ((0.5 * dx0_code) ** 3)
    m_bh_code = 5000.0 / ((0.5 * dx0_code) ** 3)
    sms_ej_msun = 120.0
    bh_ang = np.array([1.0, 2.0, 2.0], dtype=np.float64)

    # Dual Pop II + Pop III `.star_abundances` channels for star particle id=102.
    star_elems_ii = {sym: 0.0002 * (i + 1) for i, sym in enumerate(e2p.AEOS_SYMBOLS)}
    star_elems_iii = {sym: 0.00005 * (i + 1) for i, sym in enumerate(e2p.AEOS_SYMBOLS)}
    star_elems_tot = {sym: star_elems_ii[sym] + star_elems_iii[sym] for sym in e2p.AEOS_SYMBOLS}

    with h5py.File(h5_path, "w") as hf:
        gg1 = hf.create_group("Grid00000001")
        for k, v in g1_fields.items():
            gg1.create_dataset(k, data=v)
        gg1.create_dataset("particle_mass", data=np.array([m_dm_code]))
        gg1.create_dataset("particle_position_x", data=np.array([0.42]))
        gg1.create_dataset("particle_position_y", data=np.array([0.55]))
        gg1.create_dataset("particle_position_z", data=np.array([0.48]))
        gg1.create_dataset("particle_velocity_x", data=np.array([0.0]))
        gg1.create_dataset("particle_velocity_y", data=np.array([0.0]))
        gg1.create_dataset("particle_velocity_z", data=np.array([0.0]))
        gg1.create_dataset("particle_type", data=np.array([e2p.ENZO_PT_DM], dtype=np.int32))
        gg1.create_dataset("particle_index", data=np.array([101], dtype=np.int64))

        gg2 = hf.create_group("Grid00000002")
        for k, v in g2_fields.items():
            gg2.create_dataset(k, data=v)
        gg2.create_dataset("particle_mass", data=np.array([m_star_code]))
        gg2.create_dataset("particle_position_x", data=np.array([0.49]))
        gg2.create_dataset("particle_position_y", data=np.array([0.51]))
        gg2.create_dataset("particle_position_z", data=np.array([0.50]))
        gg2.create_dataset("particle_velocity_x", data=np.array([0.0]))
        gg2.create_dataset("particle_velocity_y", data=np.array([0.0]))
        gg2.create_dataset("particle_velocity_z", data=np.array([0.0]))
        gg2.create_dataset("particle_type", data=np.array([e2p.ENZO_PT_STAR], dtype=np.int32))
        gg2.create_dataset("particle_index", data=np.array([102], dtype=np.int64))
        gg2.create_dataset("creation_time", data=np.array([0.0]))
        gg2.create_dataset("metallicity_fraction", data=np.array([0.002]))

        # Real Enzo SmartStar HDF5 dataset names (`identifier`, `creation_time`, `metallicity`,
        # `WillDelete`, `TimeIndex`) plus one deleted ghost entry that must be filtered out.
        ss = gg2.create_group("Particles/SmartStar")
        ss.create_dataset("particle_mass", data=np.array([m_sms_code, m_bh_code, m_sms_code]))
        ss.create_dataset("particle_position_x", data=np.array([0.505, 0.500, 0.502]))
        ss.create_dataset("particle_position_y", data=np.array([0.500, 0.500, 0.502]))
        ss.create_dataset("particle_position_z", data=np.array([0.500, 0.500, 0.502]))
        ss.create_dataset("particle_velocity_x", data=np.array([0.0, 0.0, 0.0]))
        ss.create_dataset("particle_velocity_y", data=np.array([0.0, 0.0, 0.0]))
        ss.create_dataset("particle_velocity_z", data=np.array([0.0, 0.0, 0.0]))
        ss.create_dataset("ParticleClass", data=np.array([e2p.ENZO_SS_SMS, e2p.ENZO_SS_BH, e2p.ENZO_SS_SMS], dtype=np.int32))
        ss.create_dataset("identifier", data=np.array([201, 202, 203], dtype=np.int64))
        ss.create_dataset("creation_time", data=np.array([-0.002, -0.005, 0.0]))
        ss.create_dataset("metallicity", data=np.array([1.0e-8, 0.003, 0.0]))
        ss.create_dataset("WillDelete", data=np.array([0, 0, 1], dtype=np.int32))
        ss.create_dataset("TimeIndex", data=np.array([1, 0, 0], dtype=np.int32))
        ss.create_dataset("Accreted_angmom", data=np.stack([np.zeros(3), bh_ang, np.zeros(3)], axis=0))
        ss.create_dataset("AccretionRate", data=np.array([[0.005, 0.02, 99.0], [0.05, 99.0, 99.0], [0.0, 0.0, 0.0]]))
        ss.create_dataset("SMSEjectedMass", data=np.array([sms_ej_msun, 0.0, 0.0]))

    with h5py.File(snap_base + ".star_abundances", "w") as hf:
        hf.create_dataset("particle_index", data=np.array([102], dtype=np.int64))
        hf.create_dataset("metallicity_fraction", data=np.array([0.002]))
        hf.create_dataset("popIII_metal_fraction", data=np.array([0.0007]))
        hf.create_dataset("pop3_flag", data=np.array([0], dtype=np.uint8))
        for sym in e2p.AEOS_SYMBOLS:
            hf.create_dataset(f"{sym}_fraction", data=np.array([star_elems_ii[sym]]))
            hf.create_dataset(f"PopIII_{sym}_fraction", data=np.array([star_elems_iii[sym]]))

    uncov = np.ones((32, 32, 32), dtype=bool)
    uncov[12:20, 12:20, 12:20] = False
    cut_mask = np.zeros((32, 32, 32), dtype=bool)
    cut_mask[8:24, 8:24, 8:24] = True
    g1_m = uncov & cut_mask
    vol1_pc3 = 4.0 ** 3
    vol2_pc3 = 2.0 ** 3

    def ref_sum(key: str) -> float:
        return float(np.sum(g1_fields[key][g1_m]) * vol1_pc3 + np.sum(g2_fields[key]) * vol2_pc3)

    vscale = vel_u / e2p.NUC_VEL_CGS
    ref_eth = float(
        np.sum(g1_fields["Density"][g1_m] * g1_fields["GasEnergy"][g1_m]) * (vscale ** 2) * vol1_pc3
        + np.sum(g2_fields["Density"] * g2_fields["GasEnergy"]) * (vscale ** 2) * vol2_pc3
    )
    ref_mom = [
        float(
            np.sum(g1_fields["Density"][g1_m] * g1_fields[vk][g1_m]) * vscale * vol1_pc3
            + np.sum(g2_fields["Density"] * g2_fields[vk]) * vscale * vol2_pc3
        )
        for vk in ("x-velocity", "y-velocity", "z-velocity")
    ]
    return {
        "mass": ref_sum("Density"),
        "mom": ref_mom,
        "eth": ref_eth,
        "primordial": {
            "HI": ref_sum("HI_Density"),
            "HII": ref_sum("HII_Density"),
            "HeI": ref_sum("HeI_Density"),
            "HeII": ref_sum("HeII_Density"),
            "HeIII": ref_sum("HeIII_Density"),
            "HM": ref_sum("HM_Density"),
            "H2I": ref_sum("H2I_Density"),
            "H2II": ref_sum("H2II_Density"),
            "DI": ref_sum("DI_Density"),
            "DII": ref_sum("DII_Density"),
            "HDI": ref_sum("HDI_Density"),
        },
        "metals": {sym: ref_sum(f"{sym}_Density") + ref_sum(f"{sym}_Density_2") for sym in e2p.AEOS_SYMBOLS},
        "dust": {dname: ref_sum(dname) for dname in e2p.DUST_LABELS},
        "star_mass_pasta": (100.0 + 250.0 + 1200.0 + 5000.0) * (dom_pc ** 3),
        "sms_ej_pasta": sms_ej_msun * (e2p.SOLAR_MASS_G / e2p.NUC_MASS_CGS),
        "bh_spin_dir": bh_ang / np.linalg.norm(bh_ang),
        "bh_spin_mag": spin_param,
        "star_elems": star_elems_tot,
    }


def _discrete_curl_div_check(mag_edge_a: np.ndarray, bounds: np.ndarray, levels: np.ndarray, bx: int) -> tuple[float, float]:
    """Compute interior max |div B| dx / B_rms and max coarse-fine shared-face flux mismatch."""
    nblk = mag_edge_a.shape[0]
    b1_all = np.zeros((nblk, bx, bx, bx + 1), dtype=np.float64)
    b2_all = np.zeros((nblk, bx, bx + 1, bx), dtype=np.float64)
    b3_all = np.zeros((nblk, bx + 1, bx, bx), dtype=np.float64)
    max_div_dx = 0.0
    b2_sum = 0.0
    b_cnt = 0

    for m in range(nblk):
        dx = (bounds[m, 3] - bounds[m, 0]) / bx
        a1, a2, a3 = mag_edge_a[m, 0], mag_edge_a[m, 1], mag_edge_a[m, 2]
        b1 = (a3[:-1, 1:, :] - a3[:-1, :-1, :]) / dx - (a2[1:, :-1, :] - a2[:-1, :-1, :]) / dx
        b2 = (a1[1:, :, :-1] - a1[:-1, :, :-1]) / dx - (a3[:-1, :, 1:] - a3[:-1, :, :-1]) / dx
        b3 = (a2[:, :-1, 1:] - a2[:, :-1, :-1]) / dx - (a1[:, 1:, :-1] - a1[:, :-1, :-1]) / dx
        b1_all[m], b2_all[m], b3_all[m] = b1, b2, b3
        div_dx = (b1[:, :, 1:] - b1[:, :, :-1]) + (b2[:, 1:, :] - b2[:, :-1, :]) + (b3[1:, :, :] - b3[:-1, :, :])
        max_div_dx = max(max_div_dx, float(np.max(np.abs(div_dx))))
        b2_sum += float(np.sum(b1[:, :, :-1] ** 2 + b2[:, :-1, :] ** 2 + b3[:-1, :, :] ** 2))
        b_cnt += 3 * (bx ** 3)

    b_rms = max(np.sqrt(b2_sum / max(b_cnt, 1)), 1.0e-30)

    max_seam_rel = 0.0
    tol = 1.0e-8
    for c in range(nblk):
        dx_c = (bounds[c, 3] - bounds[c, 0]) / bx
        for f in range(nblk):
            if int(levels[f]) != int(levels[c]) + 1:
                continue
            dx_f = 0.5 * dx_c
            for (c_at_hi, f_at_hi) in ((True, False), (False, True)):
                cx = bounds[c, 3] if c_at_hi else bounds[c, 0]
                fx = bounds[f, 3] if f_at_hi else bounds[f, 0]
                if abs(cx - fx) > tol:
                    continue
                if bounds[f, 1] < bounds[c, 1] - tol or bounds[f, 4] > bounds[c, 4] + tol:
                    continue
                if bounds[f, 2] < bounds[c, 2] - tol or bounds[f, 5] > bounds[c, 5] + tol:
                    continue
                ci = bx if c_at_hi else 0
                fi = bx if f_at_hi else 0
                j0 = int(round((bounds[f, 1] - bounds[c, 1]) / dx_c))
                k0 = int(round((bounds[f, 2] - bounds[c, 2]) / dx_c))
                for kc in range(bx // 2):
                    for jc in range(bx // 2):
                        flux_c = b1_all[c, k0 + kc, j0 + jc, ci] * dx_c * dx_c
                        flux_f = float(np.sum(b1_all[f, 2 * kc:2 * kc + 2, 2 * jc:2 * jc + 2, fi])) * dx_f * dx_f
                        max_seam_rel = max(max_seam_rel, abs(flux_c - flux_f) / (b_rms * dx_c * dx_c))
            for (c_at_hi, f_at_hi) in ((True, False), (False, True)):
                cy = bounds[c, 4] if c_at_hi else bounds[c, 1]
                fy = bounds[f, 4] if f_at_hi else bounds[f, 1]
                if abs(cy - fy) > tol:
                    continue
                if bounds[f, 0] < bounds[c, 0] - tol or bounds[f, 3] > bounds[c, 3] + tol:
                    continue
                if bounds[f, 2] < bounds[c, 2] - tol or bounds[f, 5] > bounds[c, 5] + tol:
                    continue
                cj = bx if c_at_hi else 0
                fj = bx if f_at_hi else 0
                i0 = int(round((bounds[f, 0] - bounds[c, 0]) / dx_c))
                k0 = int(round((bounds[f, 2] - bounds[c, 2]) / dx_c))
                for kc in range(bx // 2):
                    for ic in range(bx // 2):
                        flux_c = b2_all[c, k0 + kc, cj, i0 + ic] * dx_c * dx_c
                        flux_f = float(np.sum(b2_all[f, 2 * kc:2 * kc + 2, fj, 2 * ic:2 * ic + 2])) * dx_f * dx_f
                        max_seam_rel = max(max_seam_rel, abs(flux_c - flux_f) / (b_rms * dx_c * dx_c))
            for (c_at_hi, f_at_hi) in ((True, False), (False, True)):
                cz = bounds[c, 5] if c_at_hi else bounds[c, 2]
                fz = bounds[f, 5] if f_at_hi else bounds[f, 2]
                if abs(cz - fz) > tol:
                    continue
                if bounds[f, 0] < bounds[c, 0] - tol or bounds[f, 3] > bounds[c, 3] + tol:
                    continue
                if bounds[f, 1] < bounds[c, 1] - tol or bounds[f, 4] > bounds[c, 4] + tol:
                    continue
                ck = bx if c_at_hi else 0
                fk = bx if f_at_hi else 0
                i0 = int(round((bounds[f, 0] - bounds[c, 0]) / dx_c))
                j0 = int(round((bounds[f, 1] - bounds[c, 1]) / dx_c))
                for jc in range(bx // 2):
                    for ic in range(bx // 2):
                        flux_c = b3_all[c, ck, j0 + jc, i0 + ic] * dx_c * dx_c
                        flux_f = float(np.sum(b3_all[f, fk, 2 * jc:2 * jc + 2, 2 * ic:2 * ic + 2])) * dx_f * dx_f
                        max_seam_rel = max(max_seam_rel, abs(flux_c - flux_f) / (b_rms * dx_c * dx_c))
    return max_div_dx / b_rms, max_seam_rel


def _read_pasta_history(path: str) -> dict[str, np.ndarray]:
    with open(path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    header = None
    data = []
    for ln in lines:
        if ln.startswith("#"):
            if "time" in ln:
                header = ln.lstrip("#").split()
                header = [tok.split("=")[-1] for tok in header]
            continue
        data.append([float(x) for x in ln.split()])
    arr = np.asarray(data, dtype=np.float64)
    return {name: arr[:, i] for i, name in enumerate(header)}


class CutoutConservationTest(unittest.TestCase):
    def test_comoving_cosmology_units_c3(self) -> None:
        """Verify _compute_enzo_units matches CosmologyGetUnits.C (uvel independent of z_cur)."""
        params = {
            "ComovingCoordinates": "1",
            "CosmologyInitialRedshift": "99.0",
            "CosmologyCurrentRedshift": "14.0",
            "CosmologyOmegaMatterNow": "0.315",
            "CosmologyOmegaLambdaNow": "0.684",
            "CosmologyOmegaRadiationNow": "9.0e-5",
            "CosmologyHubbleConstantNow": "0.674",
            "CosmologyComovingBoxSize": "2.0",
        }
        rho_u, len_u, t_u, vel_u, h_z, z_cur = e2p._compute_enzo_units(params)
        self.assertEqual(z_cur, 14.0)
        a_code = (1.0 + 99.0) / (1.0 + 14.0)
        # CosmologyGetUnits.C: VelocityUnits = (LengthUnits / TimeUnits) / a_code.
        expected_vel_u = (len_u / t_u) / a_code
        self.assertAlmostEqual(vel_u, expected_vel_u, delta=1.0e-13 * expected_vel_u)
        # Changing z_cur must keep vel_u identical while scaling rho_u and len_u.
        params_z10 = dict(params, CosmologyCurrentRedshift="10.0")
        _, _, _, vel_u_z10, _, _ = e2p._compute_enzo_units(params_z10)
        self.assertAlmostEqual(vel_u_z10, vel_u, delta=1.0e-14 * vel_u)
        # Hubble rate includes radiation + curvature terms.
        ok = 1.0 - 0.315 - 0.684 - 9.0e-5
        h0_cgs = 1.0e7 * 0.674 / e2p.MPC_CM
        expected_hz = h0_cgs * math.sqrt(0.315 * (15.0 ** 3) + ok * (15.0 ** 2) + 0.684 + 9.0e-5 * (15.0 ** 4))
        self.assertAlmostEqual(h_z, expected_hz, delta=1.0e-14 * expected_hz)

    def test_rank_particles_and_64bit_pint_c4(self) -> None:
        """Verify /RankParticles (ParticleIOFormat=1) & >INT32_MAX 64-bit PINT IDs."""
        with tempfile.TemporaryDirectory(prefix="enzo_rp_test_") as tmp:
            sb = os.path.join(tmp, "DD0000")
            dom_pc = 64.0
            len_u = dom_pc * e2p.PC_CM
            with open(sb, "w", encoding="utf-8") as f:
                f.write(
                    f"ComovingCoordinates = 0\nInitialTime = 0.0\n"
                    f"DensityUnits = {e2p.NUC_DENSITY_CGS:.17e}\n"
                    f"LengthUnits = {len_u:.17e}\nTimeUnits = {e2p.NUC_TIME_CGS:.17e}\n"
                    f"DomainLeftEdge = 0 0 0\nDomainRightEdge = 1 1 1\n"
                    f"LeftFaceBoundaryCondition = 3 3 3\n"
                )
            h5_name = "DD0000.cpu0000"
            with open(sb + ".hierarchy", "w", encoding="utf-8") as f:
                f.write(
                    f"Grid = 1\nGridDimension = 10 10 10\nGridStartIndex = 3 3 3\n"
                    f"GridEndIndex = 6 6 6\nGridLeftEdge = 0 0 0\nGridRightEdge = 1 1 1\n"
                    f"BaryonFileName = {h5_name}\nParticleFileName = {h5_name}\n"
                )
            big_pid = (1 << 35) + 42
            with h5py.File(sb + ".cpu0000", "w") as hf:
                g1 = hf.create_group("Grid00000001")
                g1.create_dataset("Density", data=np.ones((4, 4, 4)))
                rp = hf.create_group("RankParticles")
                rp.create_dataset("grid_global_id", data=np.array([1], dtype=np.int32))
                rp.create_dataset("grid_particle_offsets", data=np.array([0, 2], dtype=np.int32))
                rp.create_dataset("particle_mass", data=np.array([10.0, 20.0]))
                rp.create_dataset("particle_position_x", data=np.array([0.45, 0.55]))
                rp.create_dataset("particle_position_y", data=np.array([0.50, 0.50]))
                rp.create_dataset("particle_position_z", data=np.array([0.50, 0.50]))
                rp.create_dataset("particle_velocity_x", data=np.array([0.0, 0.0]))
                rp.create_dataset("particle_velocity_y", data=np.array([0.0, 0.0]))
                rp.create_dataset("particle_velocity_z", data=np.array([0.0, 0.0]))
                rp.create_dataset("particle_type", data=np.array([e2p.ENZO_PT_DM, e2p.ENZO_PT_STAR], dtype=np.int32))
                rp.create_dataset("particle_index", data=np.array([7, big_pid], dtype=np.int64))
                rp.create_dataset("creation_time", data=np.array([0.0, 0.0]))
                rp.create_dataset("metallicity_fraction", data=np.array([0.0, 0.001]))

            snap = e2p.load_enzo_snapshot(sb)
            ids, phy = e2p._extract_particles(snap, np.array([0.5, 0.5, 0.5]), np.zeros(3), 32.0)
            self.assertEqual(ids.shape, (2, 7))
            self.assertEqual(ids.dtype, np.int32)
            self.assertEqual(int(ids[0, 0]), 7)
            self.assertNotEqual(int(ids[1, 0]), 7)
            self.assertEqual(int(ids[1, 4]), e2p.PTYPE_STAR)
            self.assertGreater(phy[1, 6], phy[0, 6])

    def test_plm_positivity_and_conservation_i1(self) -> None:
        """Verify 3D Barth-Jespersen PLM prolongation preserves positivity & exact zero-sum mass."""
        # 4^3 coarse source cell with steep gradient in all 3 axes near zero -> 8^3 fine dest.
        src = np.zeros((31, 4, 4, 4), dtype=np.float64)
        for v in range(31):
            src[v] = 1.0e-6
            src[v, 1, 1, 1] = 1.0e-5
            src[v, 2, 1, 1] = 1.0e2
            src[v, 1, 2, 1] = 1.0e2
            src[v, 1, 1, 2] = 1.0e2
        dst = np.zeros((31, 8, 8, 8), dtype=np.float64)
        wgt = np.zeros((8, 8, 8), dtype=np.float64)
        uncov = np.ones((4, 4, 4), dtype=bool)
        e2p._accumulate_box_overlap(
            dst, np.array([0.0, 0.0, 0.0]), np.array([4.0, 4.0, 4.0]), wgt,
            src, np.array([0.0, 0.0, 0.0]), np.array([1.0, 1.0, 1.0]), uncov,
            positive_slots=tuple(range(31)), enforce_hydro_eint=False,
        )
        self.assertTrue(np.all(dst >= 0.0), "negative scalar produced by 3D PLM prolongation")
        for v in range(31):
            ref = float(np.sum(src[v])) * 1.0
            got = float(np.sum(dst[v])) * (0.5 ** 3)
            self.assertLess(abs(got - ref) / ref, 1.0e-13, f"slot {v} lost conservation")

    def test_galilean_center_drift_i2(self) -> None:
        """Verify multi-snapshot boundary-frame center tracks Galilean drift when --center omitted."""
        with tempfile.TemporaryDirectory(prefix="enzo_drift_test_") as tmp:
            dd0 = os.path.join(tmp, "DD0000")
            dd1 = os.path.join(tmp, "DD0001")
            _write_synthetic_enzo_snapshot(dd0, time_code=0.0, inflow_scale=1.0)
            _write_synthetic_enzo_snapshot(dd1, time_code=1.0, inflow_scale=1.0)
            s0 = e2p.load_enzo_snapshot(dd0)
            s1 = e2p.load_enzo_snapshot(dd1)
            c0 = np.array([0.5, 0.5, 0.5])
            vbulk = np.array([1.0e7, -5.0e6, 0.0])  # 100 km/s, -50 km/s
            c1, _ = e2p._resolve_snapshot_center_and_vbulk(s1, s0, c0, vbulk, None, None, None)
            expected = c0 + (vbulk * (1.0 * s1.time_units)) / s1.length_units
            np.testing.assert_allclose(c1, expected, atol=1.0e-14)

    def test_multilevel_conservation_divb_particles_and_pasta_relay(self) -> None:
        with tempfile.TemporaryDirectory(prefix="enzo_cutout_test_") as tmp:
            dd0 = os.path.join(tmp, "DD0000")
            dd1 = os.path.join(tmp, "DD0001")
            ref0 = _write_synthetic_enzo_snapshot(dd0, time_code=0.0, inflow_scale=1.0)
            _write_synthetic_enzo_snapshot(dd1, time_code=1.0e-3, inflow_scale=1.05)

            out_h5 = os.path.join(tmp, "nuclear_cutout_DD0000.h5")
            out_deck = os.path.join(tmp, "PastaLRD_DD0000.txt")
            conv_py = os.path.join(_REPO_ROOT, "scripts", "handoff", "enzo4_to_pasta_cutout.py")
            cmd = [
                sys.executable, conv_py,
                "--snapshots", dd0, dd1,
                "--center", "0.5", "0.5", "0.5",
                "--r-cut-pc", "32.0",
                "--root-nx", "16",
                "--block-nx", "8",
                "--max-pasta-level", "1",
                "--out", out_h5,
                "--deck-out", out_deck,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True, check=False)
            self.assertEqual(res.returncode, 0, msg=f"converter failed:\n{res.stdout}\n{res.stderr}")
            self.assertTrue(os.path.isfile(out_h5))
            self.assertTrue(os.path.isfile(out_deck))
            with open(out_deck, "r", encoding="utf-8") as df:
                deck_txt = df.read()
            self.assertIn("# black_hole/enabled = true", deck_txt)
            self.assertIn("# black_hole/must_refine = false", deck_txt)

            with h5py.File(out_h5, "r") as hf:
                hdr = hf["Header"]
                self.assertEqual(int(hdr.attrs["n_primordial"]), 12)
                self.assertEqual(int(hdr.attrs["n_scalars"]), 31)
                self.assertEqual(int(hdr.attrs["has_mhd"]), 1)
                self.assertEqual(int(hdr.attrs["has_metals"]), 1)
                self.assertEqual(int(hdr.attrs["has_dust"]), 1)
                levels = np.asarray(hf["Mesh/block_levels"][...], dtype=np.int32)
                bounds = np.asarray(hf["Mesh/block_bounds_phys"][...], dtype=np.float64)
                fluid = np.asarray(hf["Fields/fluid_cons"][...], dtype=np.float64)
                scalar = np.asarray(hf["Fields/scalar_cons"][...], dtype=np.float64)
                mag_a = np.asarray(hf["Fields/mag_edge_A"][...], dtype=np.float64)
                par_ids = np.asarray(hf["Particles/par_ids"][...], dtype=np.int32)
                par_phy = np.asarray(hf["Particles/par_phy"][...], dtype=np.float64)
                bf_times = np.asarray(hf["BoundaryFrames/times_code"][...], dtype=np.float64)
                bf_bounds = np.asarray(hf["BoundaryFrames/slab_bounds_phys"][...], dtype=np.float64)
                bf_fluid = np.asarray(hf["BoundaryFrames/shell_fluid_prim"][...], dtype=np.float64)
                bf_mag_a = np.asarray(hf["BoundaryFrames/shell_mag_A"][...], dtype=np.float64)

            self.assertEqual(bf_times.size, 2)
            self.assertEqual(bf_fluid.shape[0], 2)
            self.assertGreater(int(np.max(levels)), 0, "expected 2-level octree AMR jump")

            # C5 verification: Pasta CurlShellMagAToB on frame 0 must match remapped tangential B
            # to machine precision (< 1e-13) across ALL 6 faces fi = 0..5.
            snap0 = e2p.load_enzo_snapshot(dd0)
            b_curled = _pasta_curl_shell_mag_a_to_b(bf_mag_a[0], bf_bounds)
            for fi in range(6):
                lo, hi = bf_bounds[fi, :3], bf_bounds[fi, 3:]
                ns_f, nx_f = bf_fluid.shape[3], bf_fluid.shape[4]
                if fi in (0, 1):
                    shp = (nx_f, nx_f, ns_f)
                elif fi in (2, 3):
                    shp = (nx_f, ns_f, nx_f)
                else:
                    shp = (ns_f, nx_f, nx_f)
                _, _, bcc_ref = e2p._remap_snapshot_onto_box(
                    snap0, np.array([0.5, 0.5, 0.5]), np.zeros(3), lo, hi, shp, 12, 31, True
                )
                if fi in (0, 1):
                    bcc_ref = np.transpose(bcc_ref, (0, 3, 1, 2))
                elif fi in (2, 3):
                    bcc_ref = np.transpose(bcc_ref, (0, 2, 1, 3))
                axis = fi // 2
                for comp in range(3):
                    if comp == axis:
                        continue
                    err = float(np.max(np.abs(b_curled[fi, comp] - bcc_ref[comp])))
                    scale = max(float(np.max(np.abs(bcc_ref[comp]))), 1.0e-30)
                    self.assertLess(err / scale, 1.0e-13, f"shell_mag_A curl mismatch face={fi} comp={comp}")

            bx = 8
            vols = np.array([((bounds[m, 3] - bounds[m, 0]) / bx) ** 3 for m in range(bounds.shape[0])])
            got_mass = float(np.sum(np.sum(fluid[:, 0], axis=(1, 2, 3)) * vols))
            got_mom = [float(np.sum(np.sum(fluid[:, 1 + d], axis=(1, 2, 3)) * vols)) for d in range(3)]
            got_eth = float(np.sum(np.sum(fluid[:, 5], axis=(1, 2, 3)) * vols))

            self.assertLess(abs(got_mass - ref0["mass"]) / ref0["mass"], 1.0e-11)
            self.assertLess(abs(got_eth - ref0["eth"]) / ref0["eth"], 1.0e-11)
            for d in range(3):
                scale = max(abs(ref0["mom"][d]), 1.0e-30)
                self.assertLess(abs(got_mom[d] - ref0["mom"][d]) / scale, 1.0e-11)

            prim_order = ["HI", "HII", "HeI", "HeII", "HeIII", None, "HM", "H2I", "H2II", "DI", "DII", "HDI"]
            for s_idx, pname in enumerate(prim_order):
                if pname is None:
                    continue
                got_s = float(np.sum(np.sum(scalar[:, s_idx], axis=(1, 2, 3)) * vols))
                ref_s = ref0["primordial"][pname]
                self.assertLess(abs(got_s - ref_s) / ref_s, 1.0e-11, f"species {pname} mismatch")
            for idx_m, sym in enumerate(e2p.AEOS_SYMBOLS):
                got_m = float(np.sum(np.sum(scalar[:, 12 + idx_m], axis=(1, 2, 3)) * vols))
                ref_m = ref0["metals"][sym]
                self.assertLess(abs(got_m - ref_m) / ref_m, 1.0e-11, f"metal {sym} mismatch")
            for idx_d, dname in enumerate(e2p.DUST_LABELS):
                got_d = float(np.sum(np.sum(scalar[:, 25 + idx_d], axis=(1, 2, 3)) * vols))
                ref_d = ref0["dust"][dname]
                self.assertLess(abs(got_d - ref_d) / ref_d, 1.0e-11, f"dust {dname} mismatch")

            div_rel, seam_rel = _discrete_curl_div_check(mag_a, bounds, levels, bx)
            self.assertLess(div_rel, 1.0e-14, f"interior div B too large: {div_rel:.3e}")
            self.assertLess(seam_rel, 1.0e-14, f"coarse-fine seam flux mismatch: {seam_rel:.3e}")

            # Check particle translation (WillDelete filtered, dual .star_abundances, real SmartStar keys).
            self.assertEqual(par_ids.shape[0], 4)
            got_ptot = float(np.sum(par_phy[:, 6]))
            self.assertLess(abs(got_ptot - ref0["star_mass_pasta"]) / ref0["star_mass_pasta"], 1.0e-12)
            row_star = int(np.where(par_ids[:, 0] == 102)[0][0])
            for im, sym in enumerate(e2p.AEOS_SYMBOLS):
                self.assertAlmostEqual(par_phy[row_star, 13 + im], ref0["star_elems"][sym], places=14)
            self.assertAlmostEqual(par_phy[row_star, 10], 0.0007, places=14)
            self.assertAlmostEqual(par_phy[row_star, 11], 0.002, places=14)
            self.assertAlmostEqual(par_phy[row_star, 9], 0.0027, places=14)

            row_sms = int(np.where(par_ids[:, 0] == 201)[0][0])
            self.assertEqual(int(par_ids[row_sms, 3]), e2p.PSTATE_SMARTSTAR_SMS)
            self.assertAlmostEqual(par_phy[row_sms, 7], -0.002, places=12)  # tform from creation_time
            self.assertAlmostEqual(par_phy[row_sms, 24], 0.002, places=12)  # sms_age from creation_time
            # TimeIndex=1 selects AccretionRate[0, 1] = 0.02 (not 99.0).
            expected_mdot_p = 0.02 * (snap0.mass_units / snap0.time_units) / (e2p.NUC_MASS_CGS / e2p.NUC_TIME_CGS)
            self.assertAlmostEqual(par_phy[row_sms, 12], expected_mdot_p, delta=1.0e-12 * expected_mdot_p)
            self.assertAlmostEqual(
                par_phy[row_sms, 8],
                par_phy[row_sms, 6] + ref0["sms_ej_pasta"],
                delta=1.0e-14 * abs(par_phy[row_sms, 8]),
            )

            row_bh = int(np.where(par_ids[:, 0] == 202)[0][0])
            self.assertEqual(int(par_ids[row_bh, 3]), e2p.PSTATE_DIRECT_COLLAPSE_BH)
            self.assertEqual(int(par_ids[row_bh, 4]), e2p.PTYPE_BLACK_HOLE)
            self.assertAlmostEqual(par_phy[row_bh, 9], 0.003, places=14)  # metallicity from `metallicity`
            spin = par_phy[row_bh, 28:31]
            self.assertAlmostEqual(float(np.linalg.norm(spin)), ref0["bh_spin_mag"], places=12)
            np.testing.assert_allclose(spin / np.linalg.norm(spin), ref0["bh_spin_dir"], atol=1.0e-14)

            pasta_exe = os.environ.get("PASTA_CUTOUT_EXE", "/tmp/pasta_build_p1_5_mpi/Pasta")
            if os.path.isfile(pasta_exe) and shutil.which("mpirun"):
                env = os.environ.copy()
                env.pop("OMP_PLACES", None)
                env["OMP_PROC_BIND"] = "false"
                env["OMP_NUM_THREADS"] = "2"
                hists = {}
                for nr in (1, 2, 4):
                    lbl = f"cutout_p1_5_np{nr}"
                    p_cmd = _mpirun_prefix(nr) + [
                        pasta_exe, "-i", out_deck,
                        "time/stop_cycle=12",
                        "time/stop_time=4.5e-3",
                        "time/dt_init=5.0e-4",
                        "output1/dt=5.0e-4",
                        f"output1/label={lbl}",
                    ]
                    pr = subprocess.run(p_cmd, cwd=tmp, env=env, capture_output=True, text=True, check=False)
                    self.assertEqual(pr.returncode, 0, msg=f"Pasta np={nr} failed:\n{pr.stdout[-2000:]}\n{pr.stderr[-2000:]}")
                    hists[nr] = _read_pasta_history(os.path.join(tmp, f"{lbl}.hst"))
                h1 = hists[1]
                self.assertEqual(float(h1["cutout_spinup_active"][0]), 1.0)
                self.assertEqual(
                    float(h1["cutout_spinup_active"][-1]),
                    0.0,
                    msg=f"t_final={h1['time'][-1]:.6e} n={len(h1['time'])} spin={h1['cutout_spinup_active']}",
                )
                self.assertTrue(np.all(np.isfinite(h1["cutout_gas_mass"])))
                self.assertTrue(np.all(np.isfinite(h1["cutout_eth"])))
                self.assertTrue(np.all(np.isfinite(h1["cutout_emag"])))
                for nr in (2, 4):
                    hn = hists[nr]
                    for col in ("cutout_gas_mass", "cutout_mom1", "cutout_mom2", "cutout_mom3", "cutout_eth", "cutout_emag"):
                        diff = float(np.max(np.abs(hn[col] - h1[col])))
                        scale = max(1.0e-30, float(np.max(np.abs(h1[col]))))
                        self.assertLess(diff / scale, 1.0e-12, f"MPI parity mismatch {col} np={nr}")


if __name__ == "__main__":
    unittest.main()
