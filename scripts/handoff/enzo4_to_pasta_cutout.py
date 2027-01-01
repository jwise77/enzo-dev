#!/usr/bin/env python3
"""Convert Enzo 4.0 AMR HDF5 snapshot(s) into a physical-unit Pasta-LRD nuclear cutout.

Produces:
  1. An HDF5 cutout bundle (`/Header`, `/Units`, `/Mesh`, `/Fields`, `/Particles`,
     and `/BoundaryFrames`) with:
       - 2:1-balanced physical-unit Cartesian octree ordered along Pasta's exact 3D
         Hilbert space-filling curve.
       - Exact uncovered-leaf conservative remapping (with zero-sum Barth-Jespersen
         positivity-preserving piecewise-linear prolongation when Enzo leaves are
         coarser than target cells) for hydro-only conserved fluid
         `(rho, mom1, mom2, mom3, E_hydro, rho_eint)`, 28 (`nprim=9`) or 31
         (`nprim=12`) chemical/metal/dust scalars, and divergence-free edge vector
         potential `mag_edge_A` whose discrete face curl satisfies
         `max |div B| dx / B_rms < 1e-14` across all coarse-fine jumps.
       - Full particle translation including `/RankParticles` (`ParticleIOFormat=1`),
         dual-channel `.star_abundances` sidecar (`C..Ba` + `PopIII_*`),
         `ActiveParticle_SmartStar` (`SMS` & `BH`), and Phase 9 `BHColMap` columns.
       - Six widened outer-shell boundary frames across all supplied snapshots with
         Galilean center tracking and exact discrete tangential curl `shell_mag_A`.
  2. A matched `PastaLRD_<snap>.txt` input deck configuring `user/problem_name =
     cosmological_cutout`, physical units, user BCs, vacuum RT, and radiative spin-up.
"""

from __future__ import annotations

import argparse
import json
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np

# Exact physical constants (CGS) matching Enzo phys_constants.h & Pasta constants.hpp.
PC_CM = 3.0856775814913673e18
SOLAR_MASS_G = 1.988409870698051e33
GRAV_CONST_CGS = 6.67430e-8
MH_G = 1.67262192369e-24
KBOLTZ_CGS = 1.380649e-16
CLIGHT_CGS = 2.99792458e10
YR_S = 3.15576e7
MYR_S = 1.0e6 * YR_S
MPC_CM = 1.0e6 * PC_CM

# Canonical Pasta-LRD nuclear physical unit system.
NUC_LENGTH_CGS = PC_CM                  # 1 pc
NUC_DENSITY_CGS = MH_G * 1.0e4          # 1.67262192369e-20 g cm^-3 (n_H = 1e4 cm^-3)
NUC_TIME_CGS = 3.0856775814913673e12    # -> v_unit = 10 km s^-1
NUC_VEL_CGS = NUC_LENGTH_CGS / NUC_TIME_CGS
NUC_MASS_CGS = NUC_DENSITY_CGS * (NUC_LENGTH_CGS ** 3)
NUC_ENERGY_CGS = NUC_MASS_CGS * (NUC_VEL_CGS ** 2)
NUC_FOUR_PI_G = 4.0 * math.pi * GRAV_CONST_CGS * NUC_DENSITY_CGS * (NUC_TIME_CGS ** 2)

# Asplund et al. (2009) AEOS 10-element mass fractions relative to total Z (matches Pasta).
AEOS_SYMBOLS = ["C", "N", "O", "Na", "Mg", "Ca", "Mn", "Fe", "Sr", "Ba"]
AEOS_SOLAR_REL = np.array(
    [0.176, 0.052, 0.428, 0.0025, 0.053, 0.0048, 0.0008, 0.096, 3.5e-6, 2.5e-6],
    dtype=np.float64,
)
DUST_LABELS = [
    "Dust_Carbon_Small_Density",
    "Dust_Carbon_Large_Density",
    "Dust_MgSil_Small_Density",
    "Dust_MgSil_Large_Density",
    "Dust_FeSil_Small_Density",
    "Dust_FeSil_Large_Density",
]
Z_SOLAR_ASPLUND09 = 0.0134
MD_OVER_MH = 2.01410177812 / 1.00782503223
MHD_OVER_MH = (2.01410177812 + 1.00782503223) / 1.00782503223

# Pasta ParticleData enum values (p_core/data/particle_data/particle.hpp).
PSTATE_DARK_MATTER = 0
PSTATE_ACCRETING_SINK = 1
PSTATE_ACTIVE_STAR_POPIII = 2
PSTATE_ACTIVE_STAR_POPII = 3
PSTATE_ACTIVE_STAR_POPII_INDIV = 5
PSTATE_SMARTSTAR_SMS = 6
PSTATE_DIRECT_COLLAPSE_BH = 7
PSTATE_STELLAR_BH = 9

PTYPE_DARK_MATTER = 0
PTYPE_SINK = 1
PTYPE_STAR = 2
PTYPE_BLACK_HOLE = 5

BHDISC_THIN = 1

# Enzo ParticleType values (src/enzo/typedefs.h).
ENZO_PT_DM = 1
ENZO_PT_STAR = 2
ENZO_PT_MUST_REFINE = 4
ENZO_PT_SINGLE_STAR = 5
ENZO_PT_CLUSTER = 7
ENZO_PT_MBH = 8
ENZO_PT_COLOR_STAR = 9
ENZO_PT_INDIV_STAR = 12
ENZO_PT_INDIV_WD = 13
ENZO_PT_INDIV_POPIII = 14
ENZO_PT_INDIV_UNRES = 15

# Enzo SmartStar ParticleClass values.
ENZO_SS_POPIII = 0
ENZO_SS_SMS = 1
ENZO_SS_BH = 2
ENZO_SS_POPII = 3

INT32_MIN = -(1 << 31)
INT32_MAX = (1 << 31) - 1


# =====================================================================
# 3D Hilbert Space-Filling Curve (matches Pasta hilbert.cpp)
# =====================================================================
class _Pt:
    __slots__ = ("z", "y", "x")

    def __init__(self, z: int = 0, y: int = 0, x: int = 0):
        self.z, self.y, self.x = int(z), int(y), int(x)

    def __add__(self, o: "_Pt") -> "_Pt":
        return _Pt(self.z + o.z, self.y + o.y, self.x + o.x)

    def __sub__(self, o: "_Pt") -> "_Pt":
        return _Pt(self.z - o.z, self.y - o.y, self.x - o.x)

    def __mul__(self, s):
        if isinstance(s, _Pt):
            return self.x * s.x + self.y * s.y + self.z * s.z
        return _Pt(self.z * s, self.y * s, self.x * s)

    def __rshift__(self, s: int) -> "_Pt":
        return _Pt(self.z >> s, self.y >> s, self.x >> s)

    def length(self) -> int:
        return self.x + self.y + self.z


def _sgn(v: int) -> int:
    return 1 if v > 0 else (-1 if v < 0 else 0)


def _in_box(p_need: _Pt, p_cur: _Pt, step: _Pt) -> bool:
    for a, c, s in ((p_need.x, p_cur.x, step.x), (p_need.y, p_cur.y, step.y), (p_need.z, p_cur.z, step.z)):
        if s < 0:
            if a > c or a <= c + s:
                return False
        else:
            if a < c or a >= c + s:
                return False
    return True


def hilbert_3d_index(z: int, y: int, x: int, nside: int) -> int:
    def loop(h_idx: int, pn: _Pt, pc: _Pt, pr: _Pt, pl: _Pt, pu: _Pt) -> int:
        w, h, d = abs(pr.length()), abs(pl.length()), abs(pu.length())
        dr = _Pt(_sgn(pr.z), _sgn(pr.y), _sgn(pr.x))
        dl = _Pt(_sgn(pl.z), _sgn(pl.y), _sgn(pl.x))
        du = _Pt(_sgn(pu.z), _sgn(pu.y), _sgn(pu.x))
        if h == 1 and d == 1:
            return h_idx + dr * (pn - pc)
        if w == 1 and d == 1:
            return h_idx + dl * (pn - pc)
        if w == 1 and h == 1:
            return h_idx + du * (pn - pc)
        prh, plh, puh = pr >> 1, pl >> 1, pu >> 1
        if (abs(prh.length()) & 1) and w > 2:
            prh = prh + dr
        if (abs(plh.length()) & 1) and h > 2:
            plh = plh + dl
        if (abs(puh.length()) & 1) and d > 2:
            puh = puh + du
        if (2 * w > 3 * h) and (2 * w > 3 * d):
            if _in_box(pn, pc, prh + pl + pu):
                return loop(h_idx, pn, pc, prh, pl, pu)
            h_idx += abs(prh.length() * pl.length() * pu.length())
            return loop(h_idx, pn, pc + prh, pr - prh, pl, pu)
        if 3 * h > 4 * d:
            if _in_box(pn, pc, plh + pu + prh):
                return loop(h_idx, pn, pc, plh, pu, prh)
            h_idx += abs(plh.length() * pu.length() * prh.length())
            if _in_box(pn, pc + plh, pr + pu + pl - plh):
                return loop(h_idx, pn, pc + plh, pr, pl - plh, pu)
            h_idx += abs(pr.length() * (pl - plh).length() * pu.length())
            return loop(h_idx, pn, pc + (pr - dr) + (plh - dl), plh * -1, pu, (pr - prh) * -1)
        if 3 * d > 4 * h:
            if _in_box(pn, pc, puh + prh + pl):
                return loop(h_idx, pn, pc, puh, prh, pl)
            h_idx += abs(puh.length() * prh.length() * pl.length())
            if _in_box(pn, pc + puh, pr + pl + pu - puh):
                return loop(h_idx, pn, pc + puh, pr, pl, pu - puh)
            h_idx += abs(pr.length() * pl.length() * (pu - puh).length())
            return loop(h_idx, pn, pc + (pr - dr) + (puh - du), puh * -1, (pr - prh) * -1, pl)
        if _in_box(pn, pc, prh + plh + puh):
            return loop(h_idx, pn, pc, plh, puh, prh)
        h_idx += abs(plh.length() * puh.length() * prh.length())
        if _in_box(pn, pc + plh, pu + prh + pl - plh):
            return loop(h_idx, pn, pc + plh, pu, prh, pl - plh)
        h_idx += abs(pu.length() * prh.length() * (pl - plh).length())
        if _in_box(pn, pc + (pr - dr) + (plh - dl), (pu - puh) + (prh - pr) + plh):
            return loop(h_idx, pn, pc + (pr - dr) + (plh - dl), prh * -1, plh * -1, pu - puh)
        h_idx += abs(prh.length() * plh.length() * (pu - puh).length())
        if _in_box(pn, pc + (pl - dl) + (puh - du), pr + plh + (pu - puh)):
            return loop(h_idx, pn, pc + (pl - dl) + (puh - du), pr, plh * -1, (pu - puh) * -1)
        h_idx += abs(pr.length() * plh.length() * (pu - puh).length())
        return loop(h_idx, pn, pc + (pr - dr) + (pl - dl) + (pu - du), (pr - prh) * -1, puh * -1, (pl - plh) * -1)

    return loop(0, _Pt(z, y, x), _Pt(0, 0, 0), _Pt(0, 0, nside), _Pt(0, nside, 0), _Pt(nside, 0, 0))


# =====================================================================
# Enzo Snapshot Reader (.enzo parameter file + .hierarchy + .cpuXXXX)
# =====================================================================
@dataclass
class EnzoGrid:
    gid: int
    level: int
    dims: np.ndarray        # (3,) total dims [nx, ny, nz]
    start: np.ndarray       # (3,) active start index
    end: np.ndarray         # (3,) active end index (inclusive)
    left: np.ndarray        # (3,) code left edge
    right: np.ndarray       # (3,) code right edge
    filename: str
    dx: np.ndarray          # (3,) code cell width

    @property
    def active_shape(self) -> Tuple[int, int, int]:
        # Returns (nz, ny, nx) matching HDF5 C-order datasets.
        return (
            int(self.end[2] - self.start[2] + 1),
            int(self.end[1] - self.start[1] + 1),
            int(self.end[0] - self.start[0] + 1),
        )


@dataclass
class EnzoSnapshot:
    basename: str
    params: Dict[str, str]
    grids: List[EnzoGrid]
    left_edge: np.ndarray
    right_edge: np.ndarray
    periodic: np.ndarray
    comoving: bool
    time_code: float
    redshift: float
    density_units: float
    length_units: float
    time_units: float
    vel_units: float
    hubble_cgs: float
    gamma: float
    z_crit: float

    @property
    def mass_units(self) -> float:
        return self.density_units * (self.length_units ** 3)


@dataclass
class _PreparedGridImage:
    src_lo_pc: np.ndarray
    src_dx_pc: np.ndarray
    uncov: np.ndarray
    fluid: np.ndarray
    scalars: np.ndarray
    bcc: Optional[np.ndarray]


def _parse_enzo_params(path: str) -> Dict[str, str]:
    params: Dict[str, str] = {}
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.split("#", 1)[0].split("//", 1)[0].strip()
            if "=" not in s:
                continue
            k, v = s.split("=", 1)
            params[k.strip()] = v.strip().strip('"')
    return params


def _floats(s: str) -> np.ndarray:
    return np.array([float(x) for x in s.split()], dtype=np.float64)


def _ints(s: str) -> np.ndarray:
    return np.array([int(x) for x in s.split()], dtype=np.int64)


def _compute_enzo_units(params: Dict[str, str]) -> Tuple[float, float, float, float, float, float]:
    comoving = int(params.get("ComovingCoordinates", "0")) != 0
    z_cur = float(params.get("CosmologyCurrentRedshift", "0.0"))
    z_init = float(params.get("CosmologyInitialRedshift", str(z_cur)))
    a_now = 1.0 / (1.0 + z_cur) if comoving else 1.0
    if comoving:
        om = float(params.get("CosmologyOmegaMatterNow", "0.3"))
        ol = float(params.get("CosmologyOmegaLambdaNow", "0.7"))
        orad = float(params.get("CosmologyOmegaRadiationNow", "0.0"))
        ok = 1.0 - om - ol - orad
        h = float(params.get("CosmologyHubbleConstantNow", "0.7"))
        box_mpc_h = float(params.get("CosmologyComovingBoxSize", "1.0"))
        rho_crit0 = 1.8788e-29 * h * h
        rho_u = rho_crit0 * om * ((1.0 + z_cur) ** 3)
        len_u = box_mpc_h * MPC_CM * a_now / h
        t_u = 1.0 / math.sqrt(4.0 * math.pi * GRAV_CONST_CGS * rho_crit0 * om * ((1.0 + z_init) ** 3))
        # CosmologyGetUnits.C: uvel = uaye * (box * Mpc / h) / utim with uaye = 1 / (1 + z_init).
        vel_u = (box_mpc_h * MPC_CM / (h * (1.0 + z_init))) / t_u
        h0_cgs = 1.0e7 * h / MPC_CM
        ez2 = max(
            0.0,
            om * ((1.0 + z_cur) ** 3)
            + ok * ((1.0 + z_cur) ** 2)
            + ol
            + orad * ((1.0 + z_cur) ** 4),
        )
        h_z = h0_cgs * math.sqrt(ez2)
    else:
        rho_u = float(params.get("DensityUnits", str(NUC_DENSITY_CGS)))
        len_u = float(params.get("LengthUnits", str(NUC_LENGTH_CGS)))
        t_u = float(params.get("TimeUnits", str(NUC_TIME_CGS)))
        vel_u = len_u / t_u
        h_z = 0.0
    return rho_u, len_u, t_u, vel_u, h_z, z_cur


def _parse_hierarchy(snap_base: str) -> List[EnzoGrid]:
    hier_path = snap_base + ".hierarchy"
    snap_dir = os.path.dirname(os.path.abspath(snap_base))
    grids: List[EnzoGrid] = []
    cur: Dict[str, str] = {}

    def flush() -> None:
        if "Grid" not in cur:
            return
        gid = int(cur["Grid"])
        dims = _ints(cur["GridDimension"])
        start = _ints(cur["GridStartIndex"])
        end = _ints(cur["GridEndIndex"])
        left = _floats(cur["GridLeftEdge"])
        right = _floats(cur["GridRightEdge"])
        nact = (end - start + 1).astype(np.float64)
        dx = (right - left) / nact
        fn = cur.get("BaryonFileName", cur.get("ParticleFileName", ""))
        if fn and not os.path.isabs(fn):
            cand = os.path.join(snap_dir, os.path.basename(fn))
            fn = cand if os.path.exists(cand) else os.path.join(snap_dir, fn)
        grids.append(EnzoGrid(gid, 0, dims, start, end, left, right, fn, dx))

    with open(hier_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s:
                flush()
                cur = {}
                continue
            if "=" not in s:
                continue
            k, v = s.split("=", 1)
            k = k.strip()
            v = v.strip()
            if k == "Grid" and "Grid" in cur:
                flush()
                cur = {}
            cur[k] = v
    flush()

    if grids:
        dx0 = grids[0].dx[0]
        for g in grids:
            ratio = dx0 / max(g.dx[0], 1.0e-30)
            g.level = max(0, int(round(math.log2(max(ratio, 1.0)))))
    return grids


def load_enzo_snapshot(snap_base: str) -> EnzoSnapshot:
    params = _parse_enzo_params(snap_base)
    grids = _parse_hierarchy(snap_base)
    left = _floats(params.get("DomainLeftEdge", "0 0 0"))
    right = _floats(params.get("DomainRightEdge", "1 1 1"))
    lbc = _ints(params.get("LeftFaceBoundaryCondition", "3 3 3"))
    periodic = (lbc == 3)
    comoving = int(params.get("ComovingCoordinates", "0")) != 0
    time_code = float(params.get("InitialTime", params.get("Time", "0.0")))
    rho_u, len_u, t_u, vel_u, h_z, z_cur = _compute_enzo_units(params)
    gamma = float(params.get("Gamma", "1.6666666666666667"))
    z_crit = float(params.get("PopIIIMetalCriticalFraction", "1.0e-6"))
    return EnzoSnapshot(
        basename=snap_base,
        params=params,
        grids=grids,
        left_edge=left,
        right_edge=right,
        periodic=periodic,
        comoving=comoving,
        time_code=time_code,
        redshift=z_cur,
        density_units=rho_u,
        length_units=len_u,
        time_units=t_u,
        vel_units=vel_u,
        hubble_cgs=h_z,
        gamma=gamma,
        z_crit=z_crit,
    )


def _min_image_delta(a: np.ndarray, b: float, width: float, is_periodic: bool) -> np.ndarray:
    d = a - b
    if is_periodic and width > 0.0:
        d = np.where(d > 0.5 * width, d - width, d)
        d = np.where(d < -0.5 * width, d + width, d)
    return d


def _wrap_code_pos(pos: np.ndarray, snap: EnzoSnapshot) -> np.ndarray:
    out = np.asarray(pos, dtype=np.float64).copy()
    dom_w = snap.right_edge - snap.left_edge
    for d in range(3):
        if snap.periodic[d] and dom_w[d] > 0.0:
            out[d] = snap.left_edge[d] + ((out[d] - snap.left_edge[d]) % dom_w[d])
    return out


def _read_active_field(h5g: h5py.Group, name: str, g: EnzoGrid) -> Optional[np.ndarray]:
    if name not in h5g:
        return None
    arr = np.asarray(h5g[name][...], dtype=np.float64)
    nz, ny, nx = g.active_shape
    if arr.shape == (nz, ny, nx):
        return arr
    # Fallback slice if ghost zones are present.
    s0, s1, s2 = int(g.start[0]), int(g.start[1]), int(g.start[2])
    return arr[s2:s2 + nz, s1:s1 + ny, s0:s0 + nx]


def _minmod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    same = (a * b) > 0.0
    return np.where(same, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


def _grid_covered_mask(g: EnzoGrid, grids: List[EnzoGrid], snap: EnzoSnapshot) -> np.ndarray:
    """Boolean mask (nz, ny, nx): True where cell is uncovered by any strictly finer Enzo grid."""
    nz, ny, nx = g.active_shape
    uncov = np.ones((nz, ny, nx), dtype=bool)
    dom_w = snap.right_edge - snap.left_edge
    for child in grids:
        if child.level <= g.level:
            continue
        cl = child.left.copy()
        cr = child.right.copy()
        for d in range(3):
            if snap.periodic[d]:
                mid = 0.5 * (cl[d] + cr[d])
                gmid = 0.5 * (g.left[d] + g.right[d])
                if mid - gmid > 0.5 * dom_w[d]:
                    cl[d] -= dom_w[d]
                    cr[d] -= dom_w[d]
                elif mid - gmid < -0.5 * dom_w[d]:
                    cl[d] += dom_w[d]
                    cr[d] += dom_w[d]
        lo = np.floor((cl - g.left) / g.dx + 1.0e-9).astype(np.int64)
        hi = np.ceil((cr - g.left) / g.dx - 1.0e-9).astype(np.int64)
        i0, i1 = max(0, int(lo[0])), min(nx, int(hi[0]))
        j0, j1 = max(0, int(lo[1])), min(ny, int(hi[1]))
        k0, k1 = max(0, int(lo[2])), min(nz, int(hi[2]))
        if i0 < i1 and j0 < j1 and k0 < k1:
            uncov[k0:k1, j0:j1, i0:i1] = False
    return uncov


def _read_smartstar_ids_and_validity(
    ss: h5py.Group, n: int, fallback_base: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read real Enzo SmartStar identifier, creation_time, and active validity mask."""
    if "identifier" in ss:
        pids = np.asarray(ss["identifier"][...], dtype=np.int64)
    elif "particle_index" in ss:
        pids = np.asarray(ss["particle_index"][...], dtype=np.int64)
    else:
        pids = np.arange(n, dtype=np.int64) + fallback_base
    if "creation_time" in ss:
        bt = np.asarray(ss["creation_time"][...], dtype=np.float64)
    elif "BirthTime" in ss:
        bt = np.asarray(ss["BirthTime"][...], dtype=np.float64)
    else:
        bt = np.zeros(n, dtype=np.float64)
    if "WillDelete" in ss:
        wd = np.asarray(ss["WillDelete"][...], dtype=np.int64)
    else:
        wd = np.zeros(n, dtype=np.int64)
    valid = (wd == 0) & (bt > -99999.0)
    return pids, bt, valid


def _find_smartstar_in_snapshot(snap: EnzoSnapshot, target_id: int) -> Optional[np.ndarray]:
    """Locate a specific active SmartStar particle ID in `snap` and return its code position."""
    for g in snap.grids:
        if not os.path.isfile(g.filename):
            continue
        with h5py.File(g.filename, "r") as hf:
            key = f"Grid{g.gid:08d}"
            if key not in hf or "Particles/SmartStar/particle_mass" not in hf[key]:
                continue
            ss = hf[key]["Particles/SmartStar"]
            n = int(ss["particle_mass"].shape[0])
            if n <= 0:
                continue
            pids, _, valid = _read_smartstar_ids_and_validity(ss, n, 1000000)
            matches = np.where(valid & (pids == target_id))[0]
            if matches.size > 0:
                idx = int(matches[0])
                return np.array([
                    float(ss["particle_position_x"][idx]),
                    float(ss["particle_position_y"][idx]),
                    float(ss["particle_position_z"][idx]),
                ], dtype=np.float64)
    return None


def _lookup_manifest_record(manifest_path: Optional[str], snap_base: str) -> Optional[Dict[str, object]]:
    if not manifest_path or not os.path.isfile(manifest_path):
        return None
    target_name = os.path.basename(snap_base)
    matched = None
    with open(manifest_path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            rec = json.loads(s)
            if os.path.basename(rec.get("output_name", "")) == target_name:
                matched = rec
    return matched


def _detect_center_and_vbulk(
    snap: EnzoSnapshot, manifest_path: Optional[str], center_override: Optional[np.ndarray],
    r_cut_pc: float,
) -> Tuple[np.ndarray, np.ndarray, Optional[int]]:
    if center_override is not None:
        center = np.asarray(center_override, dtype=np.float64)
        vbulk = np.zeros(3, dtype=np.float64)
        return center, vbulk, None

    if manifest_path and os.path.isfile(manifest_path):
        matched = _lookup_manifest_record(manifest_path, snap.basename)
        chosen = matched
        if chosen is None:
            with open(manifest_path, "r", encoding="utf-8") as f:
                for line in f:
                    s = line.strip()
                    if s:
                        chosen = json.loads(s)
        if chosen is not None:
            tid = chosen.get("target_id", None)
            return (
                np.asarray(chosen["center_code"], dtype=np.float64),
                np.asarray(chosen.get("bulk_vel_cgs", [0.0, 0.0, 0.0]), dtype=np.float64),
                int(tid) if tid is not None and int(tid) >= 0 else None,
            )

    # Fallback: most-massive active SmartStar, else peak gas density cell.
    best_ss_m = -1.0
    best_ss_pos = None
    best_ss_vel = np.zeros(3, dtype=np.float64)
    best_ss_id: Optional[int] = None
    best_rho = -1.0
    best_pos = 0.5 * (snap.left_edge + snap.right_edge)
    best_vel = np.zeros(3, dtype=np.float64)
    next_fallback_id = 1000000
    for g in snap.grids:
        if not os.path.isfile(g.filename):
            continue
        with h5py.File(g.filename, "r") as hf:
            key = f"Grid{g.gid:08d}"
            if key not in hf:
                continue
            h5g = hf[key]
            if "Particles/SmartStar/particle_mass" in h5g:
                ss = h5g["Particles/SmartStar"]
                m = np.asarray(ss["particle_mass"][...], dtype=np.float64) * np.prod(g.dx)
                pids, _, valid = _read_smartstar_ids_and_validity(ss, m.size, next_fallback_id)
                next_fallback_id += int(m.size)
                m_eff = np.where(valid, m, -1.0)
                if m_eff.size > 0 and float(np.max(m_eff)) > best_ss_m:
                    idx = int(np.argmax(m_eff))
                    best_ss_m = float(m_eff[idx])
                    best_ss_id = int(pids[idx])
                    best_ss_pos = np.array([
                        float(ss["particle_position_x"][idx]),
                        float(ss["particle_position_y"][idx]),
                        float(ss["particle_position_z"][idx]),
                    ])
                    best_ss_vel = np.array([
                        float(ss["particle_velocity_x"][idx]),
                        float(ss["particle_velocity_y"][idx]),
                        float(ss["particle_velocity_z"][idx]),
                    ]) * snap.vel_units
            rho = _read_active_field(h5g, "Density", g)
            if rho is not None and float(np.max(rho)) > best_rho:
                k, j, i = np.unravel_index(int(np.argmax(rho)), rho.shape)
                best_rho = float(rho[k, j, i])
                best_pos = g.left + (np.array([i, j, k], dtype=np.float64) + 0.5) * g.dx
                vx = _read_active_field(h5g, "x-velocity", g)
                vy = _read_active_field(h5g, "y-velocity", g)
                vz = _read_active_field(h5g, "z-velocity", g)
                if vx is not None and vy is not None and vz is not None:
                    best_vel = np.array([vx[k, j, i], vy[k, j, i], vz[k, j, i]]) * snap.vel_units

    if best_ss_pos is not None:
        return best_ss_pos, best_ss_vel, best_ss_id
    del r_cut_pc
    return best_pos, best_vel, None


def _resolve_snapshot_center_and_vbulk(
    snap: EnzoSnapshot, snap0: EnzoSnapshot, center0: np.ndarray, vbulk0: np.ndarray,
    target_ss_id: Optional[int], manifest_path: Optional[str],
    center_override: Optional[np.ndarray],
) -> Tuple[np.ndarray, np.ndarray]:
    """Resolve co-centered nuclear coordinates for snapshot `snap` across multi-dump relays."""
    if snap is snap0:
        return center0, vbulk0
    if center_override is not None:
        return np.asarray(center_override, dtype=np.float64), vbulk0
    rec = _lookup_manifest_record(manifest_path, snap.basename)
    if rec is not None:
        return (
            np.asarray(rec["center_code"], dtype=np.float64),
            np.asarray(rec.get("bulk_vel_cgs", vbulk0), dtype=np.float64),
        )
    if target_ss_id is not None:
        ss_pos = _find_smartstar_in_snapshot(snap, target_ss_id)
        if ss_pos is not None:
            return ss_pos, vbulk0
    # Galilean center drift in physical coordinates mapped back into snapshot code coordinates.
    dt_phys = (snap.time_code - snap0.time_code) * snap.time_units
    dr_code = (vbulk0 * dt_phys) / snap.length_units
    return _wrap_code_pos(center0 + dr_code, snap), vbulk0


# =====================================================================
# 2:1-Balanced Physical Octree Construction
# =====================================================================
def build_octree_blocks(
    snap: EnzoSnapshot, center_code: np.ndarray, r_cut_pc: float,
    root_blocks_per_dim: int, block_nx: int, max_level: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build 2:1-balanced octree ordered by 3D Hilbert curve over [-r_cut_pc, +r_cut_pc]^3."""
    l_cut_pc = 2.0 * r_cut_pc
    dom_w = snap.right_edge - snap.left_edge
    active = {
        (0, ix, iy, iz)
        for iz in range(root_blocks_per_dim)
        for iy in range(root_blocks_per_dim)
        for ix in range(root_blocks_per_dim)
    }

    def block_bounds_pc(node: Tuple[int, int, int, int]) -> Tuple[np.ndarray, np.ndarray]:
        lvl, ix, iy, iz = node
        nb = root_blocks_per_dim * (1 << lvl)
        bw = l_cut_pc / nb
        lo = -r_cut_pc + np.array([ix, iy, iz], dtype=np.float64) * bw
        return lo, lo + bw

    # Refine blocks overlapping Enzo leaves finer than target block cell width.
    for lvl in range(max_level):
        to_split = []
        for node in sorted(active):
            if node[0] != lvl:
                continue
            lo_pc, hi_pc = block_bounds_pc(node)
            dx_blk_pc = (hi_pc[0] - lo_pc[0]) / block_nx
            for g in snap.grids:
                g_dx_pc = float(g.dx[0]) * snap.length_units / PC_CM
                if g_dx_pc >= 0.99 * dx_blk_pc:
                    continue
                g_mid = 0.5 * (g.left + g.right)
                g_half = 0.5 * (g.right - g.left)
                rel_mid = np.array([
                    float(_min_image_delta(np.array([g_mid[d]]), center_code[d], dom_w[d], bool(snap.periodic[d]))[0])
                    for d in range(3)
                ]) * (snap.length_units / PC_CM)
                g_half_pc = g_half * (snap.length_units / PC_CM)
                if np.all(rel_mid + g_half_pc > lo_pc + 1.0e-12) and np.all(rel_mid - g_half_pc < hi_pc - 1.0e-12):
                    to_split.append(node)
                    break
        if not to_split:
            break
        for node in to_split:
            active.remove(node)
            l0, ix, iy, iz = node
            for dz in (0, 1):
                for dy in (0, 1):
                    for dx in (0, 1):
                        active.add((l0 + 1, 2 * ix + dx, 2 * iy + dy, 2 * iz + dz))

    # Enforce 2:1 proper nesting across face/edge/corner neighbors.
    changed = True
    while changed:
        changed = False
        split_set = set()
        for nd in active:
            lvl, ix, iy, iz = nd
            if lvl < 2:
                continue
            p_ix, p_iy, p_iz = ix >> 1, iy >> 1, iz >> 1
            for dl in range(lvl - 1):
                shift = (lvl - 1) - dl
                for dz in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dx in (-1, 0, 1):
                            nb = (dl, (p_ix + dx) >> shift, (p_iy + dy) >> shift, (p_iz + dz) >> shift)
                            if nb in active and nb[0] < lvl - 1:
                                split_set.add(nb)
        if split_set:
            changed = True
            for nb in split_set:
                active.remove(nb)
                l0, ix, iy, iz = nb
                for dz in (0, 1):
                    for dy in (0, 1):
                        for dx in (0, 1):
                            active.add((l0 + 1, 2 * ix + dx, 2 * iy + dy, 2 * iz + dz))

    # Order leaves along Pasta's 3D Hilbert curve at finest level.
    cur_max_lvl = max(nd[0] for nd in active)
    nside = root_blocks_per_dim * (1 << cur_max_lvl)
    ordered = sorted(
        active,
        key=lambda nd: (
            hilbert_3d_index(
                nd[3] << (cur_max_lvl - nd[0]),
                nd[2] << (cur_max_lvl - nd[0]),
                nd[1] << (cur_max_lvl - nd[0]),
                nside,
            ),
            nd[0], nd[3], nd[2], nd[1],
        ),
    )
    nblk = len(ordered)
    levels = np.array([nd[0] for nd in ordered], dtype=np.int32)
    ijk = np.array([[nd[1], nd[2], nd[3]] for nd in ordered], dtype=np.int32)
    bounds = np.zeros((nblk, 6), dtype=np.float64)
    for b, nd in enumerate(ordered):
        lo, hi = block_bounds_pc(nd)
        bounds[b, :3] = lo
        bounds[b, 3:] = hi
    return levels, ijk, bounds


# =====================================================================
# Conservative Box Remapping & Curl-of-A Magnetic Vector Potential
# =====================================================================
def _detect_enzo_scalar_schema(snap: EnzoSnapshot) -> Tuple[int, bool, bool, List[str]]:
    """Determine (nprim, has_metals, has_dust, field_names) from grid 0."""
    g0 = snap.grids[0]
    with h5py.File(g0.filename, "r") as hf:
        keys = set(hf[f"Grid{g0.gid:08d}"].keys())
    nprim = 12 if ("DI_Density" in keys and "HDI_Density" in keys) else 9
    has_metals = any((f"{sym}_Density" in keys) or (f"{sym}_Density_2" in keys) for sym in AEOS_SYMBOLS)
    has_metals = has_metals or ("Metal_Density" in keys) or ("SN_Colour" in keys)
    has_dust = any(d in keys for d in DUST_LABELS)
    return nprim, has_metals, has_dust, sorted(keys)


def _extract_grid_fields_in_pasta_units(
    snap: EnzoSnapshot, g: EnzoGrid, center_code: np.ndarray, bulk_vel_cgs: np.ndarray,
    nprim: int, n_scalars: int, has_mhd: bool,
) -> Optional[Tuple[np.ndarray, np.ndarray, Optional[np.ndarray]]]:
    """Return (fluid_cons[6,nz,ny,nx], scalar_cons[Ns,nz,ny,nx], b_cc_pasta[3,nz,ny,nx]) in Pasta units."""
    if not os.path.isfile(g.filename):
        return None
    with h5py.File(g.filename, "r") as hf:
        key = f"Grid{g.gid:08d}"
        if key not in hf:
            return None
        h5g = hf[key]
        rho_e = _read_active_field(h5g, "Density", g)
        vx_e = _read_active_field(h5g, "x-velocity", g)
        vy_e = _read_active_field(h5g, "y-velocity", g)
        vz_e = _read_active_field(h5g, "z-velocity", g)
        te_e = _read_active_field(h5g, "TotalEnergy", g)
        ge_e = _read_active_field(h5g, "GasEnergy", g)
        if ge_e is None:
            ge_e = _read_active_field(h5g, "InternalEnergy", g)
        if rho_e is None or vx_e is None or vy_e is None or vz_e is None:
            return None

        nz, ny, nx = g.active_shape
        dom_w = snap.right_edge - snap.left_edge
        xc = _min_image_delta(g.left[0] + (np.arange(nx) + 0.5) * g.dx[0], center_code[0], dom_w[0], bool(snap.periodic[0])) * snap.length_units
        yc = _min_image_delta(g.left[1] + (np.arange(ny) + 0.5) * g.dx[1], center_code[1], dom_w[1], bool(snap.periodic[1])) * snap.length_units
        zc = _min_image_delta(g.left[2] + (np.arange(nz) + 0.5) * g.dx[2], center_code[2], dom_w[2], bool(snap.periodic[2])) * snap.length_units
        zz, yy, xx = np.meshgrid(zc, yc, xc, indexing="ij")

        # Galilean + Hubble-flow velocity shift into nuclear physical frame.
        vx_cgs = vx_e * snap.vel_units - bulk_vel_cgs[0] + snap.hubble_cgs * xx
        vy_cgs = vy_e * snap.vel_units - bulk_vel_cgs[1] + snap.hubble_cgs * yy
        vz_cgs = vz_e * snap.vel_units - bulk_vel_cgs[2] + snap.hubble_cgs * zz

        b_cc_pasta = None
        b_mag_e2 = np.zeros_like(rho_e)
        if has_mhd:
            bx_e = _read_active_field(h5g, "Bx", g)
            by_e = _read_active_field(h5g, "By", g)
            bz_e = _read_active_field(h5g, "Bz", g)
            if bx_e is not None and by_e is not None and bz_e is not None:
                b_mag_e2 = 0.5 * (bx_e * bx_e + by_e * by_e + bz_e * bz_e)
                # Enzo & Pasta both store B in Heaviside-Lorentz code units (E_mag = 0.5 * B^2).
                b_scale = math.sqrt((snap.density_units * snap.vel_units ** 2) / (NUC_DENSITY_CGS * NUC_VEL_CGS ** 2))
                b_cc_pasta = np.stack([bx_e * b_scale, by_e * b_scale, bz_e * b_scale], axis=0)

        if ge_e is not None:
            eint_spec_e = np.maximum(ge_e, 1.0e-30)
        elif te_e is not None:
            ke_e = 0.5 * (vx_e * vx_e + vy_e * vy_e + vz_e * vz_e)
            eint_spec_e = np.maximum(te_e - ke_e - b_mag_e2 / np.maximum(rho_e, 1.0e-30), 1.0e-30)
        else:
            eint_spec_e = np.full_like(rho_e, 1.0e-10)

        rho_p = np.maximum(rho_e * (snap.density_units / NUC_DENSITY_CGS), 1.0e-30)
        v1_p = vx_cgs / NUC_VEL_CGS
        v2_p = vy_cgs / NUC_VEL_CGS
        v3_p = vz_cgs / NUC_VEL_CGS
        eint_p = rho_p * eint_spec_e * ((snap.vel_units / NUC_VEL_CGS) ** 2)
        e_hyd_p = eint_p + 0.5 * rho_p * (v1_p * v1_p + v2_p * v2_p + v3_p * v3_p)
        fluid = np.stack([rho_p, rho_p * v1_p, rho_p * v2_p, rho_p * v3_p, e_hyd_p, eint_p], axis=0)

        # Build scalar_cons [Ns, nz, ny, nx] matching pscalar::ScalarIndexer exactly.
        rho_scale = snap.density_units / NUC_DENSITY_CGS
        sc = np.zeros((n_scalars, nz, ny, nx), dtype=np.float64)

        def rd_s(nm: str) -> np.ndarray:
            arr = _read_active_field(h5g, nm, g)
            return np.zeros((nz, ny, nx), dtype=np.float64) if arr is None else np.maximum(arr * rho_scale, 0.0)

        hi = rd_s("HI_Density")
        hii = rd_s("HII_Density")
        hei = rd_s("HeI_Density")
        heii = rd_s("HeII_Density")
        heiii = rd_s("HeIII_Density")
        hm = rd_s("HM_Density")
        h2i = rd_s("H2I_Density")
        h2ii = rd_s("H2II_Density")
        if "HI_Density" not in h5g:
            hi = 0.75 * rho_p
            hei = 0.25 * rho_p
        sc[0] = hi
        sc[1] = hii
        sc[2] = hei
        sc[3] = heii
        sc[4] = heiii
        rho_e_ion = hii + 0.25 * heii + 0.5 * heiii
        if nprim >= 9:
            sc[6] = hm
            sc[7] = h2i
            sc[8] = h2ii
            rho_e_ion = rho_e_ion + 0.5 * h2ii - hm
        if nprim >= 12:
            di = rd_s("DI_Density")
            dii = rd_s("DII_Density")
            hdi = rd_s("HDI_Density")
            sc[9] = di
            sc[10] = dii
            sc[11] = hdi
            rho_e_ion = rho_e_ion + (1.0 / MD_OVER_MH) * dii
        # Enforce exact charge neutrality using Pasta proton-mass-weighted electron convention.
        sc[5] = np.maximum(rho_e_ion, 1.0e-30 * rho_p)

        # Metals (10 AEOS elements), 3 markers, and 6 coupled dust species.
        z_ii = rd_s("Metal_Density")
        z_iii = rd_s("SN_Colour")
        z_tot = z_ii + z_iii
        if n_scalars >= nprim + 13:
            metal_off = nprim
            mk_off = nprim + 10
            has_any_elem = False
            for idx_m, sym in enumerate(AEOS_SYMBOLS):
                p1 = rd_s(f"{sym}_Density")
                p2 = rd_s(f"{sym}_Density_2")
                if f"{sym}_Density" in h5g or f"{sym}_Density_2" in h5g:
                    has_any_elem = True
                    sc[metal_off + idx_m] = p1 + p2
            if not has_any_elem:
                for idx_m in range(10):
                    sc[metal_off + idx_m] = AEOS_SOLAR_REL[idx_m] * z_tot
            sc[mk_off + 0] = z_tot
            sc[mk_off + 1] = z_iii
            sc[mk_off + 2] = z_ii
            dust_off = mk_off + 3
            if n_scalars >= dust_off + 6:
                for di, dname in enumerate(DUST_LABELS):
                    sc[dust_off + di] = rd_s(dname)
        elif n_scalars == nprim + 1:
            sc[nprim] = z_tot

        return fluid, sc, b_cc_pasta


def _compute_positivity_limited_slopes(
    src_data: np.ndarray,
    positive_slots: Tuple[int, ...],
    enforce_hydro_eint: bool,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute zero-sum minmod PLM slopes with 3D Barth-Jespersen positivity limiting."""
    _, nz_s, ny_s, nx_s = src_data.shape
    sx = np.zeros_like(src_data)
    sy = np.zeros_like(src_data)
    sz = np.zeros_like(src_data)
    if nx_s >= 3:
        sx[:, :, :, 1:-1] = _minmod(
            src_data[:, :, :, 1:-1] - src_data[:, :, :, :-2],
            src_data[:, :, :, 2:] - src_data[:, :, :, 1:-1],
        )
    if ny_s >= 3:
        sy[:, :, 1:-1, :] = _minmod(
            src_data[:, :, 1:-1, :] - src_data[:, :, :-2, :],
            src_data[:, :, 2:, :] - src_data[:, :, 1:-1, :],
        )
    if nz_s >= 3:
        sz[:, 1:-1, :, :] = _minmod(
            src_data[:, 1:-1, :, :] - src_data[:, :-2, :, :],
            src_data[:, 2:, :, :] - src_data[:, 1:-1, :, :],
        )

    # Guarantee val_c +/- 0.5*(|sx| + |sy| + |sz|) >= 0.01 * val_c on all non-negative slots.
    for v in positive_slots:
        vc = src_data[v]
        half_sum = 0.5 * (np.abs(sx[v]) + np.abs(sy[v]) + np.abs(sz[v]))
        theta = np.where(
            vc > 0.0,
            np.where(
                half_sum > 0.0,
                np.minimum(1.0, 0.99 * vc / np.maximum(half_sum, 1.0e-300)),
                1.0,
            ),
            0.0,
        )
        sx[v] *= theta
        sy[v] *= theta
        sz[v] *= theta

    # For fluid conserved vectors (rho, mom1, mom2, mom3, E_hydro, rho_eint), also ensure
    # E_hydro - 0.5*|mom|^2/rho > 0 at all 8 subcell corners by scaling all 6 slopes jointly.
    if enforce_hydro_eint and src_data.shape[0] >= 6:
        rho_c = src_data[0]
        m1_c, m2_c, m3_c = src_data[1], src_data[2], src_data[3]
        eh_c = src_data[4]
        eint_c = eh_c - 0.5 * (m1_c * m1_c + m2_c * m2_c + m3_c * m3_c) / np.maximum(rho_c, 1.0e-300)
        floor_e = 0.01 * np.maximum(eint_c, 0.0)
        scale = np.ones_like(rho_c)
        corners = (
            (-0.5, -0.5, -0.5), (-0.5, -0.5, 0.5), (-0.5, 0.5, -0.5), (-0.5, 0.5, 0.5),
            (0.5, -0.5, -0.5), (0.5, -0.5, 0.5), (0.5, 0.5, -0.5), (0.5, 0.5, 0.5),
        )
        for _ in range(12):
            bad = np.zeros_like(rho_c, dtype=bool)
            for cx, cy, cz in corners:
                rho_v = rho_c + scale * (cx * sx[0] + cy * sy[0] + cz * sz[0])
                m1_v = m1_c + scale * (cx * sx[1] + cy * sy[1] + cz * sz[1])
                m2_v = m2_c + scale * (cx * sx[2] + cy * sy[2] + cz * sz[2])
                m3_v = m3_c + scale * (cx * sx[3] + cy * sy[3] + cz * sz[3])
                eh_v = eh_c + scale * (cx * sx[4] + cy * sy[4] + cz * sz[4])
                eint_v = eh_v - 0.5 * (m1_v * m1_v + m2_v * m2_v + m3_v * m3_v) / np.maximum(rho_v, 1.0e-300)
                bad |= (eint_c > 0.0) & (eint_v < floor_e)
            if not np.any(bad):
                break
            scale = np.where(bad, 0.5 * scale, scale)
        # Zero out slopes on any cell that still fails after bisection.
        still_bad = np.zeros_like(rho_c, dtype=bool)
        for cx, cy, cz in corners:
            rho_v = rho_c + scale * (cx * sx[0] + cy * sy[0] + cz * sz[0])
            m1_v = m1_c + scale * (cx * sx[1] + cy * sy[1] + cz * sz[1])
            m2_v = m2_c + scale * (cx * sx[2] + cy * sy[2] + cz * sz[2])
            m3_v = m3_c + scale * (cx * sx[3] + cy * sy[3] + cz * sz[3])
            eh_v = eh_c + scale * (cx * sx[4] + cy * sy[4] + cz * sz[4])
            eint_v = eh_v - 0.5 * (m1_v * m1_v + m2_v * m2_v + m3_v * m3_v) / np.maximum(rho_v, 1.0e-300)
            still_bad |= (eint_c > 0.0) & (eint_v < floor_e)
        scale = np.where(still_bad | (eint_c <= 0.0), 0.0, scale)
        sx[:6] *= scale[None, :, :, :]
        sy[:6] *= scale[None, :, :, :]
        sz[:6] *= scale[None, :, :, :]
    return sx, sy, sz


def _accumulate_box_overlap(
    dst_data: np.ndarray, dst_lo: np.ndarray, dst_hi: np.ndarray, dst_wgt: Optional[np.ndarray],
    src_data: np.ndarray, src_lo: np.ndarray, src_dx: np.ndarray,
    uncov_mask: np.ndarray,
    positive_slots: Tuple[int, ...] = (),
    enforce_hydro_eint: bool = False,
) -> None:
    """Conservatively accumulate volume-weighted overlaps of uncovered src cells onto dst cells."""
    _, nz_d, ny_d, nx_d = dst_data.shape
    _, nz_s, ny_s, nx_s = src_data.shape
    dst_dx = (dst_hi - dst_lo) / np.array([nx_d, ny_d, nz_d], dtype=np.float64)
    src_hi = src_lo + src_dx * np.array([nx_s, ny_s, nz_s], dtype=np.float64)

    # Quick reject.
    if np.any(src_hi <= dst_lo) or np.any(src_lo >= dst_hi):
        return

    k_s0 = max(0, int(math.floor((dst_lo[2] - src_lo[2]) / src_dx[2])))
    k_s1 = min(nz_s, int(math.ceil((dst_hi[2] - src_lo[2]) / src_dx[2])))
    j_s0 = max(0, int(math.floor((dst_lo[1] - src_lo[1]) / src_dx[1])))
    j_s1 = min(ny_s, int(math.ceil((dst_hi[1] - src_lo[1]) / src_dx[1])))
    i_s0 = max(0, int(math.floor((dst_lo[0] - src_lo[0]) / src_dx[0])))
    i_s1 = min(nx_s, int(math.ceil((dst_hi[0] - src_lo[0]) / src_dx[0])))
    if k_s0 >= k_s1 or j_s0 >= j_s1 or i_s0 >= i_s1:
        return

    use_plm = bool(np.any(src_dx > 1.05 * dst_dx))
    sx = sy = sz = None
    if use_plm:
        sx, sy, sz = _compute_positivity_limited_slopes(src_data, positive_slots, enforce_hydro_eint)

    cell_vol_d = float(dst_dx[0] * dst_dx[1] * dst_dx[2])
    x0d_all = dst_lo[0] + np.arange(nx_d, dtype=np.float64) * dst_dx[0]
    x1d_all = x0d_all + dst_dx[0]
    y0d_all = dst_lo[1] + np.arange(ny_d, dtype=np.float64) * dst_dx[1]
    y1d_all = y0d_all + dst_dx[1]
    z0d_all = dst_lo[2] + np.arange(nz_d, dtype=np.float64) * dst_dx[2]
    z1d_all = z0d_all + dst_dx[2]

    for ks in range(k_s0, k_s1):
        z0s = src_lo[2] + ks * src_dx[2]
        z1s = z0s + src_dx[2]
        zc_s = 0.5 * (z0s + z1s)
        kd0 = max(0, int(math.floor((z0s - dst_lo[2]) / dst_dx[2])))
        kd1 = min(nz_d, int(math.ceil((z1s - dst_lo[2]) / dst_dx[2])))
        if kd0 >= kd1:
            continue
        z_lo = np.maximum(z0s, z0d_all[kd0:kd1])
        z_hi = np.minimum(z1s, z1d_all[kd0:kd1])
        oz = np.maximum(z_hi - z_lo, 0.0)
        if not np.any(oz > 0.0):
            continue
        dz_f = (0.5 * (z_lo + z_hi) - zc_s) / src_dx[2] if use_plm else None

        for js in range(j_s0, j_s1):
            y0s = src_lo[1] + js * src_dx[1]
            y1s = y0s + src_dx[1]
            yc_s = 0.5 * (y0s + y1s)
            jd0 = max(0, int(math.floor((y0s - dst_lo[1]) / dst_dx[1])))
            jd1 = min(ny_d, int(math.ceil((y1s - dst_lo[1]) / dst_dx[1])))
            if jd0 >= jd1:
                continue
            y_lo = np.maximum(y0s, y0d_all[jd0:jd1])
            y_hi = np.minimum(y1s, y1d_all[jd0:jd1])
            oy = np.maximum(y_hi - y_lo, 0.0)
            if not np.any(oy > 0.0):
                continue
            dy_f = (0.5 * (y_lo + y_hi) - yc_s) / src_dx[1] if use_plm else None
            ozy = (oz[:, None] * oy[None, :]) / cell_vol_d

            for is_ in range(i_s0, i_s1):
                if not uncov_mask[ks, js, is_]:
                    continue
                x0s = src_lo[0] + is_ * src_dx[0]
                x1s = x0s + src_dx[0]
                xc_s = 0.5 * (x0s + x1s)
                id0 = max(0, int(math.floor((x0s - dst_lo[0]) / dst_dx[0])))
                id1 = min(nx_d, int(math.ceil((x1s - dst_lo[0]) / dst_dx[0])))
                if id0 >= id1:
                    continue
                x_lo = np.maximum(x0s, x0d_all[id0:id1])
                x_hi = np.minimum(x1s, x1d_all[id0:id1])
                ox = np.maximum(x_hi - x_lo, 0.0)
                if not np.any(ox > 0.0):
                    continue
                w3 = ozy[:, :, None] * ox[None, None, :]
                val_c = src_data[:, ks, js, is_]
                if use_plm:
                    dx_f = (0.5 * (x_lo + x_hi) - xc_s) / src_dx[0]
                    v3 = (
                        val_c[:, None, None, None]
                        + sx[:, ks, js, is_, None, None, None] * dx_f[None, None, None, :]
                        + sy[:, ks, js, is_, None, None, None] * dy_f[None, None, :, None]
                        + sz[:, ks, js, is_, None, None, None] * dz_f[None, :, None, None]
                    )
                    dst_data[:, kd0:kd1, jd0:jd1, id0:id1] += v3 * w3[None, :, :, :]
                else:
                    dst_data[:, kd0:kd1, jd0:jd1, id0:id1] += val_c[:, None, None, None] * w3[None, :, :, :]
                if dst_wgt is not None:
                    dst_wgt[kd0:kd1, jd0:jd1, id0:id1] += w3


def _prepare_snapshot_cache(
    snap: EnzoSnapshot, center_code: np.ndarray, bulk_vel_cgs: np.ndarray,
    roi_lo_pc: np.ndarray, roi_hi_pc: np.ndarray,
    nprim: int, n_scalars: int, has_mhd: bool,
) -> List[_PreparedGridImage]:
    """Pre-filter Enzo grids overlapping [roi_lo_pc, roi_hi_pc] and cache fields once per snapshot."""
    dom_w = snap.right_edge - snap.left_edge
    len_to_pc = snap.length_units / PC_CM
    prepared: List[_PreparedGridImage] = []

    for g in snap.grids:
        src_dx_pc = g.dx * len_to_pc
        g_half_pc = 0.5 * (g.right - g.left) * len_to_pc
        g_mid = 0.5 * (g.left + g.right)
        rel_mid_pc = np.array([
            float(_min_image_delta(np.array([g_mid[d]]), center_code[d], dom_w[d], bool(snap.periodic[d]))[0])
            for d in range(3)
        ]) * len_to_pc

        shifts_per_dim: List[List[float]] = []
        for d in range(3):
            if snap.periodic[d]:
                dw_pc = dom_w[d] * len_to_pc
                opts = [0.0]
                if rel_mid_pc[d] - g_half_pc[d] + dw_pc < roi_hi_pc[d]:
                    opts.append(dw_pc)
                if rel_mid_pc[d] + g_half_pc[d] - dw_pc > roi_lo_pc[d]:
                    opts.append(-dw_pc)
                shifts_per_dim.append(opts)
            else:
                shifts_per_dim.append([0.0])

        overlapping_los: List[np.ndarray] = []
        g_span_pc = 2.0 * g_half_pc
        for sx_sh in shifts_per_dim[0]:
            for sy_sh in shifts_per_dim[1]:
                for sz_sh in shifts_per_dim[2]:
                    lo_img = rel_mid_pc - g_half_pc + np.array([sx_sh, sy_sh, sz_sh])
                    hi_img = lo_img + g_span_pc
                    if np.all(hi_img > roi_lo_pc) and np.all(lo_img < roi_hi_pc):
                        overlapping_los.append(lo_img)
        if not overlapping_los:
            continue

        uncov = _grid_covered_mask(g, snap.grids, snap)
        if not np.any(uncov):
            continue
        res = _extract_grid_fields_in_pasta_units(snap, g, center_code, bulk_vel_cgs, nprim, n_scalars, has_mhd)
        if res is None:
            continue
        gf, gs, gb = res
        for lo_img in overlapping_los:
            prepared.append(_PreparedGridImage(lo_img, src_dx_pc, uncov, gf, gs, gb))
    return prepared


def _remap_snapshot_onto_box(
    snap: EnzoSnapshot, center_code: np.ndarray, bulk_vel_cgs: np.ndarray,
    box_lo_pc: np.ndarray, box_hi_pc: np.ndarray, shape_zyx: Tuple[int, int, int],
    nprim: int, n_scalars: int, has_mhd: bool,
    prepared_cache: Optional[List[_PreparedGridImage]] = None,
) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray]]:
    nz, ny, nx = shape_zyx
    fluid_dst = np.zeros((6, nz, ny, nx), dtype=np.float64)
    scalar_dst = np.zeros((n_scalars, nz, ny, nx), dtype=np.float64)
    bcc_dst = np.zeros((3, nz, ny, nx), dtype=np.float64) if has_mhd else None
    wgt = np.zeros((nz, ny, nx), dtype=np.float64)

    items = (
        prepared_cache
        if prepared_cache is not None
        else _prepare_snapshot_cache(
            snap, center_code, bulk_vel_cgs, box_lo_pc, box_hi_pc, nprim, n_scalars, has_mhd
        )
    )
    fluid_pos_slots = (0, 4, 5)
    scalar_pos_slots = tuple(range(n_scalars))
    for item in items:
        _accumulate_box_overlap(
            fluid_dst, box_lo_pc, box_hi_pc, wgt, item.fluid, item.src_lo_pc, item.src_dx_pc,
            item.uncov, positive_slots=fluid_pos_slots, enforce_hydro_eint=True,
        )
        _accumulate_box_overlap(
            scalar_dst, box_lo_pc, box_hi_pc, None, item.scalars, item.src_lo_pc, item.src_dx_pc,
            item.uncov, positive_slots=scalar_pos_slots, enforce_hydro_eint=False,
        )
        if has_mhd and item.bcc is not None and bcc_dst is not None:
            _accumulate_box_overlap(
                bcc_dst, box_lo_pc, box_hi_pc, None, item.bcc, item.src_lo_pc, item.src_dx_pc,
                item.uncov, positive_slots=(), enforce_hydro_eint=False,
            )

    inv_w = np.where(wgt > 0.0, 1.0 / np.maximum(wgt, 1.0e-30), 0.0)
    fluid_dst *= inv_w[None, :, :, :]
    scalar_dst *= inv_w[None, :, :, :]
    if bcc_dst is not None:
        bcc_dst *= inv_w[None, :, :, :]
    return fluid_dst, scalar_dst, bcc_dst


def _solve_vector_potential_spectral(
    b_cc: np.ndarray, dx_pc: float, lo_pc: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve div(A)=0, curl(A)=B_cc on covering grid -> edge-centered (A1, A2, A3)."""
    _, nz, ny, nx = b_cc.shape
    b0 = np.mean(b_cc, axis=(1, 2, 3))
    b_fluc = b_cc - b0[:, None, None, None]

    # Periodic FFT Coulomb-gauge solve A_hat = i (k x B_hat) / |k|^2.
    kx = 2.0 * math.pi * np.fft.fftfreq(nx, d=dx_pc)
    ky = 2.0 * math.pi * np.fft.fftfreq(ny, d=dx_pc)
    kz = 2.0 * math.pi * np.fft.fftfreq(nz, d=dx_pc)
    kzz, kyy, kxx = np.meshgrid(kz, ky, kx, indexing="ij")
    k2 = kxx * kxx + kyy * kyy + kzz * kzz
    inv_k2 = np.where(k2 > 0.0, 1.0 / np.maximum(k2, 1.0e-30), 0.0)

    bx_k = np.fft.fftn(b_fluc[0])
    by_k = np.fft.fftn(b_fluc[1])
    bz_k = np.fft.fftn(b_fluc[2])

    ax_k = 1j * (kyy * bz_k - kzz * by_k) * inv_k2
    ay_k = 1j * (kzz * bx_k - kxx * bz_k) * inv_k2
    az_k = 1j * (kxx * by_k - kyy * bx_k) * inv_k2

    ax_p = np.real(np.fft.ifftn(ax_k * np.exp(-0.5j * dx_pc * (kyy + kzz))))
    ay_p = np.real(np.fft.ifftn(ay_k * np.exp(-0.5j * dx_pc * (kxx + kzz))))
    az_p = np.real(np.fft.ifftn(az_k * np.exp(-0.5j * dx_pc * (kxx + kyy))))

    def tile_pad(arr: np.ndarray) -> np.ndarray:
        out = np.zeros((nz + 1, ny + 1, nx + 1), dtype=np.float64)
        out[:nz, :ny, :nx] = arr
        out[nz, :ny, :nx] = arr[0, :ny, :nx]
        out[:nz, ny, :nx] = arr[:nz, 0, :nx]
        out[:nz, :ny, nx] = arr[:nz, :ny, 0]
        out[nz, ny, :nx] = arr[0, 0, :nx]
        out[nz, :ny, nx] = arr[0, :ny, 0]
        out[:nz, ny, nx] = arr[:nz, 0, 0]
        out[nz, ny, nx] = arr[0, 0, 0]
        return out

    a1 = tile_pad(ax_p)
    a2 = tile_pad(ay_p)
    a3 = tile_pad(az_p)

    # Add symmetric-gauge analytic potential for uniform B0 at exact edge midpoints.
    x_n = lo_pc[0] + np.arange(nx + 1, dtype=np.float64) * dx_pc
    y_n = lo_pc[1] + np.arange(ny + 1, dtype=np.float64) * dx_pc
    z_n = lo_pc[2] + np.arange(nz + 1, dtype=np.float64) * dx_pc
    x_c = lo_pc[0] + (np.arange(nx + 1, dtype=np.float64) + 0.5) * dx_pc
    y_c = lo_pc[1] + (np.arange(ny + 1, dtype=np.float64) + 0.5) * dx_pc
    z_c = lo_pc[2] + (np.arange(nz + 1, dtype=np.float64) + 0.5) * dx_pc

    zz1, yy1, xx1 = np.meshgrid(z_n, y_n, x_c, indexing="ij")
    a1 += 0.5 * (b0[1] * zz1 - b0[2] * yy1)
    zz2, yy2, xx2 = np.meshgrid(z_n, y_c, x_n, indexing="ij")
    a2 += 0.5 * (b0[2] * xx2 - b0[0] * zz2)
    zz3, yy3, xx3 = np.meshgrid(z_c, y_n, x_n, indexing="ij")
    a3 += 0.5 * (b0[0] * yy3 - b0[1] * xx3)
    return a1, a2, a3


def _sample_edge_A_for_blocks(
    a_global: Tuple[np.ndarray, np.ndarray, np.ndarray],
    cov_lo: np.ndarray, cov_dx: float,
    bounds: np.ndarray, levels: np.ndarray, block_nx: int,
) -> np.ndarray:
    """Line-average global fine edge vector potential A onto every octree block's edges.

    Because every coarse edge equals the exact arithmetic mean of the collinear fine edges
    along it, discrete face fluxes across all 2:1 AMR jumps match identically (div B == 0)!
    """
    a1g, a2g, a3g = a_global
    nblk = bounds.shape[0]
    out = np.zeros((nblk, 3, block_nx + 1, block_nx + 1, block_nx + 1), dtype=np.float64)
    max_lvl = int(np.max(levels))
    for b in range(nblk):
        lo = bounds[b, :3]
        lvl = int(levels[b])
        stride = 1 << (max_lvl - lvl)
        i0 = int(round((lo[0] - cov_lo[0]) / cov_dx))
        j0 = int(round((lo[1] - cov_lo[1]) / cov_dx))
        k0 = int(round((lo[2] - cov_lo[2]) / cov_dx))
        for kb in range(block_nx + 1):
            kf = k0 + kb * stride
            for jb in range(block_nx + 1):
                jf = j0 + jb * stride
                for ib in range(block_nx):
                    if_ = i0 + ib * stride
                    out[b, 0, kb, jb, ib] = np.mean(a1g[kf, jf, if_:if_ + stride])
            for jb in range(block_nx):
                jf = j0 + jb * stride
                for ib in range(block_nx + 1):
                    if_ = i0 + ib * stride
                    out[b, 1, kb, jb, ib] = np.mean(a2g[kf, jf:jf + stride, if_])
        for kb in range(block_nx):
            kf = k0 + kb * stride
            for jb in range(block_nx + 1):
                jf = j0 + jb * stride
                for ib in range(block_nx + 1):
                    if_ = i0 + ib * stride
                    out[b, 2, kb, jb, ib] = np.mean(a3g[kf:kf + stride, jf, if_])
    return out


# =====================================================================
# Particle, .star_abundances, /RankParticles, & SmartStar Translation
# =====================================================================
def _load_star_abundances(snap_base: str) -> Dict[int, Dict[str, float]]:
    path = snap_base + ".star_abundances"
    table: Dict[int, Dict[str, float]] = {}
    if not os.path.isfile(path):
        return table
    with h5py.File(path, "r") as hf:
        if "particle_index" not in hf:
            return table
        pids = np.asarray(hf["particle_index"][...], dtype=np.int64)
        elem_cols: Dict[str, np.ndarray] = {}
        for sym in AEOS_SYMBOLS:
            k1 = f"{sym}_fraction"
            k2 = f"PopIII_{sym}_fraction"
            if k1 in hf and k2 in hf:
                elem_cols[sym] = (
                    np.asarray(hf[k1][...], dtype=np.float64)
                    + np.asarray(hf[k2][...], dtype=np.float64)
                )
            elif k1 in hf:
                elem_cols[sym] = np.asarray(hf[k1][...], dtype=np.float64)
            elif k2 in hf:
                elem_cols[sym] = np.asarray(hf[k2][...], dtype=np.float64)
        met = np.asarray(hf["metallicity_fraction"][...], dtype=np.float64) if "metallicity_fraction" in hf else None
        p3_met = np.asarray(hf["popIII_metal_fraction"][...], dtype=np.float64) if "popIII_metal_fraction" in hf else None
        p3f = np.asarray(hf["pop3_flag"][...], dtype=np.uint8) if "pop3_flag" in hf else None
        for idx in range(pids.size):
            rec = {sym: float(arr[idx]) for sym, arr in elem_cols.items()}
            if met is not None:
                rec["Z"] = float(met[idx])
            if p3_met is not None:
                rec["Z_iii"] = float(p3_met[idx])
            if p3f is not None:
                rec["pop3"] = float(p3f[idx])
            table[int(pids[idx])] = rec
    return table


def _read_standard_particles_for_grid(
    hf: h5py.File, h5g: h5py.Group, gid: int,
) -> Optional[Dict[str, np.ndarray]]:
    """Read standard Enzo particle arrays from GridXXXXXXXX or /RankParticles (ParticleIOFormat=1)."""
    if "particle_mass" in h5g and "particle_position_x" in h5g:
        pm = np.asarray(h5g["particle_mass"][...], dtype=np.float64)
        n = pm.size
        return {
            "pm": pm,
            "px": np.asarray(h5g["particle_position_x"][...], dtype=np.float64),
            "py": np.asarray(h5g["particle_position_y"][...], dtype=np.float64),
            "pz": np.asarray(h5g["particle_position_z"][...], dtype=np.float64),
            "vx": np.asarray(h5g["particle_velocity_x"][...], dtype=np.float64),
            "vy": np.asarray(h5g["particle_velocity_y"][...], dtype=np.float64),
            "vz": np.asarray(h5g["particle_velocity_z"][...], dtype=np.float64),
            "ptype": np.asarray(h5g["particle_type"][...], dtype=np.int32) if "particle_type" in h5g else np.full(n, ENZO_PT_DM, dtype=np.int32),
            "pidx": np.asarray(h5g["particle_index"][...], dtype=np.int64) if "particle_index" in h5g else np.arange(n, dtype=np.int64),
            "ct": np.asarray(h5g["creation_time"][...], dtype=np.float64) if "creation_time" in h5g else np.zeros(n),
            "mf": np.asarray(h5g["metallicity_fraction"][...], dtype=np.float64) if "metallicity_fraction" in h5g else np.zeros(n),
        }

    if "RankParticles" in hf:
        rp = hf["RankParticles"]
        if "grid_global_id" not in rp or "grid_particle_offsets" not in rp or "particle_mass" not in rp:
            return None
        gids = np.asarray(rp["grid_global_id"][...], dtype=np.int64)
        matches = np.where(gids == gid)[0]
        if matches.size == 0:
            return None
        gi = int(matches[0])
        offs = np.asarray(rp["grid_particle_offsets"][...], dtype=np.int64)
        s0, s1 = int(offs[gi]), int(offs[gi + 1])
        if s1 <= s0:
            return None
        n = s1 - s0
        return {
            "pm": np.asarray(rp["particle_mass"][s0:s1], dtype=np.float64),
            "px": np.asarray(rp["particle_position_x"][s0:s1], dtype=np.float64),
            "py": np.asarray(rp["particle_position_y"][s0:s1], dtype=np.float64),
            "pz": np.asarray(rp["particle_position_z"][s0:s1], dtype=np.float64),
            "vx": np.asarray(rp["particle_velocity_x"][s0:s1], dtype=np.float64),
            "vy": np.asarray(rp["particle_velocity_y"][s0:s1], dtype=np.float64),
            "vz": np.asarray(rp["particle_velocity_z"][s0:s1], dtype=np.float64),
            "ptype": np.asarray(rp["particle_type"][s0:s1], dtype=np.int32) if "particle_type" in rp else np.full(n, ENZO_PT_DM, dtype=np.int32),
            "pidx": np.asarray(rp["particle_index"][s0:s1], dtype=np.int64) if "particle_index" in rp else np.arange(s0, s1, dtype=np.int64),
            "ct": np.asarray(rp["creation_time"][s0:s1], dtype=np.float64) if "creation_time" in rp else np.zeros(n),
            "mf": np.asarray(rp["metallicity_fraction"][s0:s1], dtype=np.float64) if "metallicity_fraction" in rp else np.zeros(n),
        }
    return None


def _extract_particles(
    snap: EnzoSnapshot, center_code: np.ndarray, bulk_vel_cgs: np.ndarray, r_cut_pc: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return (ids[N, 7] int32, phy[N, 37] float64) matching Pasta Phase 9 ParticleData."""
    abund = _load_star_abundances(snap.basename)
    dom_w = snap.right_edge - snap.left_edge
    len_to_pc = snap.length_units / PC_CM
    mass_to_pasta = snap.mass_units / NUC_MASS_CGS
    t_to_pasta = snap.time_units / NUC_TIME_CGS
    bh_spin_mag = min(0.998, abs(float(snap.params.get("SmartStarSpin", "0.01"))))

    rows_i: List[List[int]] = []
    rows_r: List[List[float]] = []
    next_ss_fallback_id = 1000000

    def add_row(pid_orig: int, pstate: int, ptype: int, pis_bin: int, disc_state: int, must_ref: int,
                pos_pc: np.ndarray, vel_p: np.ndarray, mass_p: float,
                tform_p: float, mtarget_p: float, z_tot: float, z_iii: float, z_ii: float,
                mdot_p: float, elems: np.ndarray, mcomp: float, sms_age_p: float, lum_p: float,
                bh_real11: List[float]) -> None:
        if np.any(pos_pc < -r_cut_pc) or np.any(pos_pc >= r_cut_pc):
            return
        rows_i.append([int(pid_orig), 0, must_ref, pstate, ptype, pis_bin, disc_state])
        rvec = [
            float(pos_pc[0]), float(pos_pc[1]), float(pos_pc[2]),
            float(vel_p[0]), float(vel_p[1]), float(vel_p[2]),
            float(mass_p), float(tform_p), float(mtarget_p),
            float(z_tot), float(z_iii), float(z_ii), float(mdot_p),
        ] + [float(x) for x in elems] + [float(mcomp), float(sms_age_p), float(lum_p)] + [float(x) for x in bh_real11]
        assert len(rvec) == 37
        rows_r.append(rvec)

    for g in snap.grids:
        if not os.path.isfile(g.filename):
            continue
        cell_vol = float(np.prod(g.dx))
        with h5py.File(g.filename, "r") as hf:
            key = f"Grid{g.gid:08d}"
            if key not in hf:
                continue
            h5g = hf[key]
            # 1. Standard Enzo particles (GridXXXXXXXX or /RankParticles).
            std_p = _read_standard_particles_for_grid(hf, h5g, g.gid)
            if std_p is not None:
                pm = std_p["pm"] * cell_vol * mass_to_pasta
                px, py, pz = std_p["px"], std_p["py"], std_p["pz"]
                vx, vy, vz = std_p["vx"], std_p["vy"], std_p["vz"]
                ptype_arr = std_p["ptype"]
                pidx_arr = std_p["pidx"]
                ct_arr = std_p["ct"]
                mf_arr = std_p["mf"]

                for q in range(pm.size):
                    if pm[q] <= 0.0:
                        continue
                    rel_c = np.array([
                        float(_min_image_delta(np.array([px[q]]), center_code[0], dom_w[0], bool(snap.periodic[0]))[0]),
                        float(_min_image_delta(np.array([py[q]]), center_code[1], dom_w[1], bool(snap.periodic[1]))[0]),
                        float(_min_image_delta(np.array([pz[q]]), center_code[2], dom_w[2], bool(snap.periodic[2]))[0]),
                    ])
                    pos_pc = rel_c * len_to_pc
                    r_cgs = rel_c * snap.length_units
                    v_cgs = np.array([vx[q], vy[q], vz[q]]) * snap.vel_units - bulk_vel_cgs + snap.hubble_cgs * r_cgs
                    v_p = v_cgs / NUC_VEL_CGS
                    pt_e = int(ptype_arr[q])
                    pid_e = int(pidx_arr[q])
                    elems = np.zeros(10, dtype=np.float64)
                    z_tot = float(max(0.0, mf_arr[q]))
                    z_iii = 0.0
                    z_ii = z_tot
                    is_star = pt_e in (
                        ENZO_PT_STAR, ENZO_PT_SINGLE_STAR, ENZO_PT_CLUSTER, ENZO_PT_COLOR_STAR,
                        ENZO_PT_INDIV_STAR, ENZO_PT_INDIV_WD, ENZO_PT_INDIV_POPIII, ENZO_PT_INDIV_UNRES,
                    )
                    is_mbh = (pt_e == ENZO_PT_MBH)
                    bh_real = [0.0] * 10 + [-1.0]
                    disc_st = 0
                    must_ref = 0
                    tform_p = 0.0
                    if is_star or is_mbh:
                        age_code = max(0.0, snap.time_code - float(ct_arr[q]))
                        tform_p = -age_code * t_to_pasta
                    if pid_e in abund:
                        rec = abund[pid_e]
                        for im, sym in enumerate(AEOS_SYMBOLS):
                            elems[im] = rec.get(sym, 0.0)
                        if "Z_iii" in rec:
                            z_iii = max(0.0, rec["Z_iii"])
                            z_ii = max(0.0, rec.get("Z", z_tot))
                            z_tot = z_ii + z_iii
                        else:
                            z_tot = max(0.0, rec.get("Z", z_tot))
                            if rec.get("pop3", 0.0) > 0.5:
                                z_iii, z_ii = z_tot, 0.0
                            else:
                                z_iii, z_ii = 0.0, z_tot
                    elif z_tot > 0.0 and is_star:
                        elems = AEOS_SOLAR_REL * z_tot

                    if is_mbh:
                        pst, pty = PSTATE_DIRECT_COLLAPSE_BH, PTYPE_BLACK_HOLE
                        bh_real[0] = pm[q]
                        disc_st = BHDISC_THIN
                        must_ref = 1
                    elif pt_e in (ENZO_PT_SINGLE_STAR, ENZO_PT_INDIV_POPIII):
                        pst, pty = PSTATE_ACTIVE_STAR_POPIII, PTYPE_STAR
                    elif pt_e == ENZO_PT_INDIV_STAR:
                        pst, pty = PSTATE_ACTIVE_STAR_POPII_INDIV, PTYPE_STAR
                    elif is_star:
                        pst, pty = PSTATE_ACTIVE_STAR_POPII, PTYPE_STAR
                    else:
                        pst, pty = PSTATE_DARK_MATTER, PTYPE_DARK_MATTER
                    add_row(pid_e, pst, pty, 0, disc_st, must_ref, pos_pc, v_p, pm[q],
                            tform_p, pm[q], z_tot, z_iii, z_ii, 0.0, elems, 0.0, 0.0, 0.0, bh_real)

            # 2. SmartStar active particles (/Particles/SmartStar/).
            if "Particles/SmartStar/particle_mass" in h5g:
                ss = h5g["Particles/SmartStar"]
                pm = np.asarray(ss["particle_mass"][...], dtype=np.float64) * cell_vol * mass_to_pasta
                px = np.asarray(ss["particle_position_x"][...], dtype=np.float64)
                py = np.asarray(ss["particle_position_y"][...], dtype=np.float64)
                pz = np.asarray(ss["particle_position_z"][...], dtype=np.float64)
                vx = np.asarray(ss["particle_velocity_x"][...], dtype=np.float64)
                vy = np.asarray(ss["particle_velocity_y"][...], dtype=np.float64)
                vz = np.asarray(ss["particle_velocity_z"][...], dtype=np.float64)
                pcls = np.asarray(ss["ParticleClass"][...], dtype=np.int32)
                pidx, bt, valid_ss = _read_smartstar_ids_and_validity(ss, pm.size, next_ss_fallback_id)
                next_ss_fallback_id += int(pm.size)
                if "metallicity" in ss:
                    mf = np.asarray(ss["metallicity"][...], dtype=np.float64)
                elif "Metallicity" in ss:
                    mf = np.asarray(ss["Metallicity"][...], dtype=np.float64)
                else:
                    mf = np.zeros(pm.size, dtype=np.float64)
                ang = np.asarray(ss["Accreted_angmom"][...], dtype=np.float64) if "Accreted_angmom" in ss else np.zeros((pm.size, 3))
                if ang.ndim == 1 and pm.size > 0:
                    ang = ang.reshape((pm.size, 3))
                accr = np.asarray(ss["AccretionRate"][...], dtype=np.float64) if "AccretionRate" in ss else np.zeros((pm.size, 1))
                if accr.ndim == 1 and pm.size > 0:
                    accr = accr.reshape((pm.size, -1))
                tidx_arr = np.asarray(ss["TimeIndex"][...], dtype=np.int64) if "TimeIndex" in ss else None
                sms_ej = np.asarray(ss["SMSEjectedMass"][...], dtype=np.float64) if "SMSEjectedMass" in ss else np.zeros(pm.size)

                for q in range(pm.size):
                    if pm[q] <= 0.0 or not valid_ss[q]:
                        continue
                    rel_c = np.array([
                        float(_min_image_delta(np.array([px[q]]), center_code[0], dom_w[0], bool(snap.periodic[0]))[0]),
                        float(_min_image_delta(np.array([py[q]]), center_code[1], dom_w[1], bool(snap.periodic[1]))[0]),
                        float(_min_image_delta(np.array([pz[q]]), center_code[2], dom_w[2], bool(snap.periodic[2]))[0]),
                    ])
                    pos_pc = rel_c * len_to_pc
                    r_cgs = rel_c * snap.length_units
                    v_cgs = np.array([vx[q], vy[q], vz[q]]) * snap.vel_units - bulk_vel_cgs + snap.hubble_cgs * r_cgs
                    v_p = v_cgs / NUC_VEL_CGS
                    age_code = max(0.0, snap.time_code - float(bt[q]))
                    tform_p = -age_code * t_to_pasta
                    mdot_e = 0.0
                    if tidx_arr is not None and 0 <= int(tidx_arr[q]) < accr.shape[1]:
                        val_ti = float(accr[q, int(tidx_arr[q])])
                        if val_ti > -2.0e5:
                            mdot_e = val_ti
                    else:
                        valid_acc = accr[q][accr[q] > -2.0e5]
                        mdot_e = float(valid_acc[-1]) if valid_acc.size > 0 else 0.0
                    mdot_p = max(0.0, mdot_e) * (snap.mass_units / snap.time_units) / (NUC_MASS_CGS / NUC_TIME_CGS)
                    z_tot = max(0.0, float(mf[q]))
                    z_iii = z_tot if z_tot <= snap.z_crit else 0.0
                    z_ii = 0.0 if z_tot <= snap.z_crit else z_tot
                    elems = AEOS_SOLAR_REL * z_tot if z_tot > 0.0 else np.zeros(10, dtype=np.float64)
                    c_cls = int(pcls[q])
                    bh_real = [0.0] * 10 + [-1.0]
                    disc_st = 0
                    must_ref = 0
                    mtarget_p = pm[q]
                    sms_age_p = 0.0
                    if c_cls == ENZO_SS_BH:
                        pst, pty = PSTATE_DIRECT_COLLAPSE_BH, PTYPE_BLACK_HOLE
                        disc_st = BHDISC_THIN
                        must_ref = 1
                        lvec = ang[q] if q < ang.shape[0] else np.array([0.0, 0.0, 1.0])
                        lnorm = float(np.linalg.norm(lvec))
                        spin_dir = (lvec / lnorm) if lnorm > 0.0 else np.array([0.0, 0.0, 1.0])
                        bh_real = [
                            pm[q], 0.0,
                            bh_spin_mag * float(spin_dir[0]),
                            bh_spin_mag * float(spin_dir[1]),
                            bh_spin_mag * float(spin_dir[2]),
                            0.0, 0.0, 0.0,
                            0.0, 0.0,
                            -1.0,
                        ]
                    elif c_cls == ENZO_SS_SMS:
                        pst, pty = PSTATE_SMARTSTAR_SMS, PTYPE_STAR
                        mtarget_p = pm[q] + max(0.0, float(sms_ej[q])) * (SOLAR_MASS_G / NUC_MASS_CGS)
                        sms_age_p = age_code * t_to_pasta
                    elif c_cls == ENZO_SS_POPIII:
                        pst, pty = PSTATE_ACTIVE_STAR_POPIII, PTYPE_STAR
                    else:
                        pst, pty = PSTATE_ACTIVE_STAR_POPII, PTYPE_STAR
                    add_row(int(pidx[q]), pst, pty, 0, disc_st, must_ref, pos_pc, v_p, pm[q],
                            tform_p, mtarget_p, z_tot, z_iii, z_ii, mdot_p, elems, 0.0, sms_age_p, 0.0, bh_real)

    if not rows_i:
        return np.zeros((0, 7), dtype=np.int32), np.zeros((0, 37), dtype=np.float64)

    # Sort deterministically by full 64-bit Python int ID before safe int32 ID mapping.
    order = sorted(range(len(rows_i)), key=lambda k: (rows_i[k][0], k))
    used_i32 = {rows_i[k][0] for k in order if INT32_MIN <= rows_i[k][0] <= INT32_MAX}
    next_id = 1
    mapped_i: List[List[int]] = []
    for k in order:
        row = list(rows_i[k])
        pid64 = row[0]
        if pid64 < INT32_MIN or pid64 > INT32_MAX:
            while next_id in used_i32:
                next_id += 1
            row[0] = next_id
            used_i32.add(next_id)
            next_id += 1
        mapped_i.append(row)
    ids = np.array(mapped_i, dtype=np.int32)
    phy = np.array([rows_r[k] for k in order], dtype=np.float64)
    return ids, phy


# =====================================================================
# Boundary Frame Slab Extraction & Pasta-LRD Input Deck Generator
# =====================================================================
def _invert_slab_tangential_curl_to_edge_A(
    bcc_slab: np.ndarray, fi: int, dx_s: float,
) -> np.ndarray:
    """Construct edge potential A[3, ns+1, nx+1, nx+1] whose discrete slab curl in Pasta's
    CurlShellMagAToB (step dx_s) reproduces exact tangential B (d != fi // 2) at every cell.
    """
    _, ns, nx, _ = bcc_slab.shape
    a = np.zeros((3, ns + 1, nx + 1, nx + 1), dtype=np.float64)
    axis = fi // 2
    if axis == 2:
        # Need b_at(0)=Bx and b_at(1)=By with A2 = 0.
        for k in range(ns):
            d1 = np.zeros((nx + 1, nx + 1), dtype=np.float64)
            d1[:nx, 0] = bcc_slab[0, k, :, 0]
            for i in range(nx):
                d1[:nx, i + 1] = 2.0 * bcc_slab[0, k, :, i] - d1[:nx, i]
            a[1, k + 1] = a[1, k] - dx_s * d1
            d0 = np.zeros((nx + 1, nx + 1), dtype=np.float64)
            d0[0, :nx] = bcc_slab[1, k, 0, :]
            for j in range(nx):
                d0[j + 1, :nx] = 2.0 * bcc_slab[1, k, j, :] - d0[j, :nx]
            a[0, k + 1] = a[0, k] + dx_s * d0
    elif axis == 0:
        # Need b_at(1)=By and b_at(2)=Bz with A2 = 0.
        for k in range(ns):
            d0 = np.zeros((nx + 1, nx + 1), dtype=np.float64)
            d0[0, :nx] = bcc_slab[1, k, 0, :]
            for j in range(nx):
                d0[j + 1, :nx] = 2.0 * bcc_slab[1, k, j, :] - d0[j, :nx]
            a[0, k + 1] = a[0, k] + dx_s * d0
        da0_dj = 0.5 * (
            (a[0, :-1, 1:, :nx] - a[0, :-1, :-1, :nx])
            + (a[0, 1:, 1:, :nx] - a[0, 1:, :-1, :nx])
        ) / dx_s
        rhs_z = bcc_slab[2] + da0_dj
        g1 = np.zeros((ns + 1, nx + 1, nx), dtype=np.float64)
        g1[0, :nx, :] = rhs_z[0]
        for k in range(ns):
            g1[k + 1, :nx, :] = 2.0 * rhs_z[k] - g1[k, :nx, :]
        for i in range(nx):
            a[1, :, :, i + 1] = a[1, :, :, i] + dx_s * g1[:, :, i]
    else:
        # axis == 1: need b_at(0)=Bx and b_at(2)=Bz with A0 = 0.
        g1 = np.zeros((ns + 1, nx + 1, nx), dtype=np.float64)
        g1[0, :nx, :] = bcc_slab[2, 0]
        for k in range(ns):
            g1[k + 1, :nx, :] = 2.0 * bcc_slab[2, k] - g1[k, :nx, :]
        for i in range(nx):
            a[1, :, :, i + 1] = a[1, :, :, i] + dx_s * g1[:, :, i]
        da1_dk = 0.5 * (
            (a[1, 1:, :nx, :-1] - a[1, :-1, :nx, :-1])
            + (a[1, 1:, :nx, 1:] - a[1, :-1, :nx, 1:])
        ) / dx_s
        rhs_x = bcc_slab[0] + da1_dk
        h2 = np.zeros((ns + 1, nx, nx + 1), dtype=np.float64)
        h2[:ns, :, 0] = rhs_x[:, :, 0]
        for i in range(nx):
            h2[:ns, :, i + 1] = 2.0 * rhs_x[:, :, i] - h2[:ns, :, i]
        for j in range(nx):
            a[2, :, j + 1, :] = a[2, :, j, :] + dx_s * h2[:, j, :]
    return a


def _extract_boundary_slabs_for_snap(
    snap: EnzoSnapshot, center_code: np.ndarray, bulk_vel_cgs: np.ndarray,
    r_cut_pc: float, pad_pc: float, slab_nx: int, slab_ng: int,
    nprim: int, n_scalars: int, has_mhd: bool,
    prepared_cache: Optional[List[_PreparedGridImage]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]:
    """Extract 6 widened Cartesian face slabs covering ghost-inclusive edges and corners."""
    ext = r_cut_pc + pad_pc
    dx_s = (2.0 * ext) / slab_nx
    ns = max(4, 2 * slab_ng)
    # Six faces: 0=-x, 1=+x, 2=-y, 3=+y, 4=-z, 5=+z
    face_boxes = [
        (np.array([-ext, -ext, -ext]), np.array([-r_cut_pc + slab_ng * dx_s, ext, ext]), (slab_nx, slab_nx, ns)),
        (np.array([r_cut_pc - slab_ng * dx_s, -ext, -ext]), np.array([ext, ext, ext]), (slab_nx, slab_nx, ns)),
        (np.array([-ext, -ext, -ext]), np.array([ext, -r_cut_pc + slab_ng * dx_s, ext]), (slab_nx, ns, slab_nx)),
        (np.array([-ext, r_cut_pc - slab_ng * dx_s, -ext]), np.array([ext, ext, ext]), (slab_nx, ns, slab_nx)),
        (np.array([-ext, -ext, -ext]), np.array([ext, ext, -r_cut_pc + slab_ng * dx_s]), (ns, slab_nx, slab_nx)),
        (np.array([-ext, -ext, r_cut_pc - slab_ng * dx_s]), np.array([ext, ext, ext]), (ns, slab_nx, slab_nx)),
    ]
    f_prim = np.zeros((6, 5, ns, slab_nx, slab_nx), dtype=np.float64)
    s_prim = np.zeros((6, n_scalars, ns, slab_nx, slab_nx), dtype=np.float64)
    mag_a = np.zeros((6, 3, ns + 1, slab_nx + 1, slab_nx + 1), dtype=np.float64) if has_mhd else None
    slab_bounds = np.zeros((6, 6), dtype=np.float64)

    cache = (
        prepared_cache
        if prepared_cache is not None
        else _prepare_snapshot_cache(
            snap, center_code, bulk_vel_cgs,
            np.array([-ext, -ext, -ext], dtype=np.float64),
            np.array([ext, ext, ext], dtype=np.float64),
            nprim, n_scalars, has_mhd,
        )
    )

    for fi, (lo, hi, shp) in enumerate(face_boxes):
        slab_bounds[fi, :3] = lo
        slab_bounds[fi, 3:] = hi
        fl, sc, bcc = _remap_snapshot_onto_box(
            snap, center_code, bulk_vel_cgs, lo, hi, shp, nprim, n_scalars, has_mhd,
            prepared_cache=cache,
        )
        # Reorient so axis 0 is always the normal thickness `ns`, axes 1,2 are tangential `(slab_nx, slab_nx)`.
        if fi in (0, 1):
            fl = np.transpose(fl, (0, 3, 1, 2))
            sc = np.transpose(sc, (0, 3, 1, 2))
            if bcc is not None:
                bcc = np.transpose(bcc, (0, 3, 1, 2))
        elif fi in (2, 3):
            fl = np.transpose(fl, (0, 2, 1, 3))
            sc = np.transpose(sc, (0, 2, 1, 3))
            if bcc is not None:
                bcc = np.transpose(bcc, (0, 2, 1, 3))
        rho = np.maximum(fl[0], 1.0e-30)
        v1, v2, v3 = fl[1] / rho, fl[2] / rho, fl[3] / rho
        press = np.maximum((snap.gamma - 1.0) * fl[5], 1.0e-30)
        f_prim[fi] = np.stack([rho, v1, v2, v3, press], axis=0)
        s_prim[fi] = sc / rho[None, :, :, :]
        if has_mhd and bcc is not None and mag_a is not None:
            mag_a[fi] = _invert_slab_tangential_curl_to_edge_A(bcc, fi, dx_s)
    return slab_bounds, f_prim, s_prim, mag_a


def _write_pasta_deck(
    deck_path: str, cutout_h5: str, r_cut_pc: float, root_nx: int, block_nx: int,
    max_level: int, nprim: int, n_scalars: int, has_mhd: bool, has_metals: bool, has_dust: bool,
    gamma: float, spinup_crossings: float, t_stop_code: float,
) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(deck_path)), exist_ok=True)
    mhd_line = "mesh/field_data = true" if has_mhd else "mesh/field_data = false"
    mhd_int_line = "mesh/field_integrator = true" if has_mhd else "mesh/field_integrator = false"
    text = f"""# Auto-generated Pasta-LRD nuclear cutout deck (Enzo 4.0 -> Pasta Phase 1.5)
[time]
time/stop_time = {t_stop_code:.6e}
time/stop_cycle = 100
time/cfl_num = 0.3
time/explicit_type = rk2

[user]
user/problem_name = cosmological_cutout

[cutout]
cutout/file = {os.path.abspath(cutout_h5)}
cutout/rad_spinup_crossings = {spinup_crossings:.4f}
cutout/spinup_freeze_thermochem = true
cutout/enable_dynamic_amr = false
cutout/jeans_cells = 8.0
cutout/bh_refine_radius_pc = 4.0

[units]
units/length = {NUC_LENGTH_CGS:.17e}
units/density = {NUC_DENSITY_CGS:.17e}
units/velocity = {NUC_VEL_CGS:.17e}

[cosmology]
cosmology/comoving_coordinates = false

[eos]
eos/gamma = {gamma:.17g}

[mesh]
mesh/nbd = 3
mesh/nx1 = {root_nx}
mesh/nx2 = {root_nx}
mesh/nx3 = {root_nx}
mesh/x1min = {-r_cut_pc:.17g}
mesh/x1max = {r_cut_pc:.17g}
mesh/x2min = {-r_cut_pc:.17g}
mesh/x2max = {r_cut_pc:.17g}
mesh/x3min = {-r_cut_pc:.17g}
mesh/x3max = {r_cut_pc:.17g}
block/nx1 = {block_nx}
block/nx2 = {block_nx}
block/nx3 = {block_nx}
mesh/amr = {"true" if max_level > 0 else "false"}
mesh/amr_max_level = {max_level}
mesh/amr_interval = 1
mesh/fluid_data = true
{mhd_line}
mesh/scalar_data = true
mesh/particle_data = true
mesh/radiation_data = false
mesh/gravity_data = false
mesh/fluid_integrator = true
{mhd_int_line}
mesh/scalar_integrator = true
mesh/particle_integrator = true
mesh/star_integrator = false
mesh/radiation_integrator = false
mesh/gravity_integrator = false

[fluid]
fluid/eos = adiabatic
fluid/solver = hllc
fluid/order = plm
fluid/dual_energy = true
fluid/left_x1_bd = user
fluid/right_x1_bd = user
fluid/left_x2_bd = user
fluid/right_x2_bd = user
fluid/left_x3_bd = user
fluid/right_x3_bd = user

[field]
field/left_x1_bd = user
field/right_x1_bd = user
field/left_x2_bd = user
field/right_x2_bd = user
field/left_x3_bd = user
field/right_x3_bd = user

[scalar]
scalar/number = {n_scalars}
scalar/target = density
scalar/left_x1_bd = user
scalar/right_x1_bd = user
scalar/left_x2_bd = user
scalar/right_x2_bd = user
scalar/left_x3_bd = user
scalar/right_x3_bd = user

[particle]
particle/type = star
particle/self_gravity = false
particle/left_x1_bd = copy
particle/right_x1_bd = copy
particle/left_x2_bd = copy
particle/right_x2_bd = copy
particle/left_x3_bd = copy
particle/right_x3_bd = copy

# [black_hole]
# Enable Phase 9 black-hole physics to populate BHColMap columns from /Particles.
# Keep black_hole/must_refine = false during init_amr so leaf counts match n_blocks.
# black_hole/enabled = true
# black_hole/must_refine = false

[output1]
output1/type = hst
output1/dt = 1.0e-4
output1/path = ./
output1/label = cutout_relay
"""
    with open(deck_path, "w", encoding="utf-8") as f:
        f.write(text)


def convert_cutout(args: argparse.Namespace) -> None:
    snaps = [load_enzo_snapshot(s) for s in args.snapshots]
    snap0 = snaps[0]
    center_override = np.array(args.center, dtype=np.float64) if args.center is not None else None
    center_code, bulk_vel_cgs, target_ss_id = _detect_center_and_vbulk(
        snap0, args.manifest, center_override, args.r_cut_pc
    )

    nprim, has_metals, has_dust, g0_keys = _detect_enzo_scalar_schema(snap0)
    has_mhd = all(k in g0_keys for k in ("Bx", "By", "Bz"))
    if has_metals:
        n_scalars = nprim + 10 + 3 + (6 if has_dust else 0)
    else:
        n_scalars = nprim + 1

    root_nx = args.root_nx if args.root_nx is not None else (2 * args.block_nx)
    assert root_nx % args.block_nx == 0, "--root-nx must be a multiple of --block-nx"
    root_blocks_per_dim = root_nx // args.block_nx

    levels, ijk, bounds = build_octree_blocks(
        snap0, center_code, args.r_cut_pc, root_blocks_per_dim, args.block_nx, args.max_pasta_level
    )
    nblk = bounds.shape[0]
    bx = args.block_nx

    # Pre-filter & cache overlapping Enzo grids once for snap0 covering both cutout + widened slabs.
    pad_pc = (2.0 * args.r_cut_pc) / root_nx * 1.5
    ext0 = args.r_cut_pc + pad_pc
    roi_lo0 = np.array([-ext0, -ext0, -ext0], dtype=np.float64)
    roi_hi0 = np.array([ext0, ext0, ext0], dtype=np.float64)
    snap0_cache = _prepare_snapshot_cache(
        snap0, center_code, bulk_vel_cgs, roi_lo0, roi_hi0, nprim, n_scalars, has_mhd
    )

    fluid_blocks = np.zeros((nblk, 6, bx, bx, bx), dtype=np.float64)
    scalar_blocks = np.zeros((nblk, n_scalars, bx, bx, bx), dtype=np.float64)
    for b in range(nblk):
        fl, sc, _ = _remap_snapshot_onto_box(
            snap0, center_code, bulk_vel_cgs, bounds[b, :3], bounds[b, 3:], (bx, bx, bx),
            nprim, n_scalars, has_mhd=False, prepared_cache=snap0_cache,
        )
        fluid_blocks[b] = fl
        scalar_blocks[b] = sc

    mag_edge_a = None
    if has_mhd:
        # Uniform covering grid at the finest octree resolution guarantees exact coarse-fine A consistency.
        max_lvl = int(np.max(levels))
        n_cov = root_nx * (1 << max_lvl)
        cov_lo = np.array([-args.r_cut_pc, -args.r_cut_pc, -args.r_cut_pc], dtype=np.float64)
        cov_hi = -cov_lo
        cov_dx = (2.0 * args.r_cut_pc) / n_cov
        _, _, bcc_cov = _remap_snapshot_onto_box(
            snap0, center_code, bulk_vel_cgs, cov_lo, cov_hi, (n_cov, n_cov, n_cov),
            nprim, n_scalars, has_mhd=True, prepared_cache=snap0_cache,
        )
        a_glob = _solve_vector_potential_spectral(bcc_cov, cov_dx, cov_lo)
        mag_edge_a = _sample_edge_A_for_blocks(a_glob, cov_lo, cov_dx, bounds, levels, bx)

    par_ids, par_phy = _extract_particles(snap0, center_code, bulk_vel_cgs, args.r_cut_pc)

    # Extract 6 widened outer-shell boundary frames across all supplied snapshots.
    slab_nx = min(16, root_nx)
    slab_ng = 3
    times_code = np.array([(s.time_code - snap0.time_code) * (s.time_units / NUC_TIME_CGS) for s in snaps], dtype=np.float64)
    if times_code.size == 1:
        times_code = np.array([0.0], dtype=np.float64)
    frame_fluid = []
    frame_scalar = []
    frame_mag = []
    slab_bounds = None
    for s in snaps:
        center_s, vbulk_s = _resolve_snapshot_center_and_vbulk(
            s, snap0, center_code, bulk_vel_cgs, target_ss_id, args.manifest, center_override
        )
        s_cache = snap0_cache if s is snap0 else None
        sb, fp, sp, ma = _extract_boundary_slabs_for_snap(
            s, center_s, vbulk_s, args.r_cut_pc, pad_pc, slab_nx, slab_ng,
            nprim, n_scalars, has_mhd, prepared_cache=s_cache,
        )
        slab_bounds = sb
        frame_fluid.append(fp)
        frame_scalar.append(sp)
        if has_mhd and ma is not None:
            frame_mag.append(ma)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with h5py.File(args.out, "w") as hf:
        gh = hf.create_group("Header")
        gh.attrs["schema_version"] = 1
        gh.attrs["source_snapshot"] = os.path.abspath(snap0.basename)
        gh.attrs["r_cut_pc"] = float(args.r_cut_pc)
        gh.attrs["root_nx"] = int(root_nx)
        gh.attrs["block_nx"] = int(bx)
        gh.attrs["max_level"] = int(np.max(levels))
        gh.attrs["n_blocks"] = int(nblk)
        gh.attrs["n_primordial"] = int(nprim)
        gh.attrs["n_scalars"] = int(n_scalars)
        gh.attrs["has_mhd"] = int(has_mhd)
        gh.attrs["has_metals"] = int(has_metals)
        gh.attrs["has_dust"] = int(has_dust)
        gh.attrs["gamma"] = float(snap0.gamma)
        gh.attrs["redshift"] = float(snap0.redshift)
        gh.attrs["center_code"] = center_code
        gh.attrs["bulk_vel_cgs"] = bulk_vel_cgs
        gh.attrs["rad_spinup_crossings"] = float(args.rad_spinup_crossings)

        gu = hf.create_group("Units")
        gu.attrs["length_cgs"] = NUC_LENGTH_CGS
        gu.attrs["density_cgs"] = NUC_DENSITY_CGS
        gu.attrs["time_cgs"] = NUC_TIME_CGS
        gu.attrs["velocity_cgs"] = NUC_VEL_CGS
        gu.attrs["four_pi_G"] = NUC_FOUR_PI_G

        gm = hf.create_group("Mesh")
        gm.create_dataset("block_levels", data=levels)
        gm.create_dataset("block_logical_ijk", data=ijk)
        gm.create_dataset("block_bounds_phys", data=bounds)

        gf = hf.create_group("Fields")
        gf.create_dataset("fluid_cons", data=fluid_blocks)
        gf.create_dataset("scalar_cons", data=scalar_blocks)
        if mag_edge_a is not None:
            gf.create_dataset("mag_edge_A", data=mag_edge_a)

        gp = hf.create_group("Particles")
        gp.attrs["n_particles"] = int(par_ids.shape[0])
        gp.create_dataset("par_ids", data=par_ids)
        gp.create_dataset("par_phy", data=par_phy)

        gb = hf.create_group("BoundaryFrames")
        gb.attrs["n_frames"] = int(times_code.size)
        gb.attrs["slab_nx"] = int(slab_nx)
        gb.attrs["slab_ng"] = int(slab_ng)
        gb.create_dataset("times_code", data=times_code)
        gb.create_dataset("slab_bounds_phys", data=slab_bounds)
        gb.create_dataset("shell_fluid_prim", data=np.stack(frame_fluid, axis=0))
        gb.create_dataset("shell_scalar_prim", data=np.stack(frame_scalar, axis=0))
        if has_mhd and frame_mag:
            gb.create_dataset("shell_mag_A", data=np.stack(frame_mag, axis=0))

    if args.deck_out:
        c_code = CLIGHT_CGS / NUC_VEL_CGS
        t_spinup = args.rad_spinup_crossings * args.r_cut_pc / c_code
        _write_pasta_deck(
            args.deck_out, args.out, args.r_cut_pc, root_nx, bx, int(np.max(levels)),
            nprim, n_scalars, has_mhd, has_metals, has_dust, snap0.gamma,
            args.rad_spinup_crossings, max(2.0 * t_spinup, 1.0e-3),
        )


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--snapshots", nargs="+", required=True, help="Ordered Enzo snapshot basenames")
    p.add_argument("--manifest", default=None, help="Optional nuclear_cutout_triggers.jsonl manifest")
    p.add_argument("--center", nargs=3, type=float, default=None, help="Cutout center in Enzo code units")
    p.add_argument("--r-cut-pc", type=float, default=32.0, help="Cutout half-width in pc")
    p.add_argument("--root-nx", type=int, default=None, help="Root grid cells per axis (default: 2*block-nx)")
    p.add_argument("--block-nx", type=int, default=16, help="Pasta block cells per axis")
    p.add_argument("--max-pasta-level", type=int, default=2, help="Maximum octree refinement level")
    p.add_argument("--rad-spinup-crossings", type=float, default=2.0, help="Radiative spin-up light crossings")
    p.add_argument("--out", required=True, help="Output nuclear_cutout HDF5 path")
    p.add_argument("--deck-out", default=None, help="Optional matched Pasta-LRD input deck path")
    return p.parse_args()


if __name__ == "__main__":
    convert_cutout(parse_args())
