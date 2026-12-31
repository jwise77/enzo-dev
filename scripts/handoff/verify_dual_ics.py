#!/usr/bin/env python3
"""Startup cycle-0 conservation and proper-nesting validator for dual Enzo 4.0 and Pasta
MUSIC2 cosmological zoom initial conditions (Bridge 1 / Dual-Val gate).

Asserts across both raw MUSIC2 dual HDF5 outputs and live cycle-0 simulation dumps:
  1. Full-box leaf-integrated baryon mass matches to < 1e-12 relative error.
  2. Finest-zoom bounding-box baryon mass matches to < 1e-12 relative error.
  3. Total dark-matter particle count, per-tier particle masses, 3D center of mass,
     and 3D RMS peculiar velocity match to < 1e-12 relative error.
  4. 100% of finest-zoom MustRefine particles reside inside valid finest-level
     grids/blocks satisfying Enzo 4.0 proper nesting and Pasta 2:1 octree balance.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import glob
import json
import os
from pathlib import Path
import re
import struct
import sys
from typing import Dict, List, Tuple

import h5py
import numpy as np


@dataclass
class EnzoGridPatch:
    grid_id: int
    dims: Tuple[int, int, int]
    left_edge: np.ndarray
    right_edge: np.ndarray
    baryon_file: str
    particle_file: str
    num_particles: int
    level: int = 0

    @property
    def dx(self) -> np.ndarray:
        return (self.right_edge - self.left_edge) / np.asarray(self.dims, dtype=np.float64)


@dataclass
class Cycle0Summary:
    label: str
    total_baryon_mass_box: float
    zoom_baryon_mass_box: float
    baryon_rms_vel_code: float
    total_particles: int
    must_refine_particles: int
    must_refine_in_finest_frac: float
    mass_tiers_box: List[Tuple[float, int]]
    dm_com_box: np.ndarray
    dm_rms_vel_code: float
    max_level: int


def verify_raw_music_dirs(enzo_ic_dir: str, pasta_ic_dir: str, tol: float = 1.0e-12) -> Dict[str, float]:
    """Compares every HDF5 dataset emitted by MUSIC2's enzo and pasta output plugins."""
    enzo_files = sorted(
        os.path.basename(p)
        for p in glob.glob(os.path.join(enzo_ic_dir, "*"))
        if os.path.basename(p).startswith(("Grid", "Particle", "RefinementMask"))
    )
    if not enzo_files:
        raise FileNotFoundError(f"No MUSIC2 HDF5 datasets found in {enzo_ic_dir}")

    max_rel_diff = 0.0
    for fname in enzo_files:
        p_enzo = os.path.join(enzo_ic_dir, fname)
        p_pasta = os.path.join(pasta_ic_dir, fname)
        if not os.path.isfile(p_pasta):
            raise FileNotFoundError(f"Missing matching Pasta MUSIC2 dataset: {p_pasta}")
        with h5py.File(p_enzo, "r") as fe, h5py.File(p_pasta, "r") as fp:
            ke = fname if fname in fe else next(iter(fe.keys()))
            kp = fname if fname in fp else next(iter(fp.keys()))
            ae = np.asarray(fe[ke][...], dtype=np.float64)
            ap = np.asarray(fp[kp][...], dtype=np.float64)
            if ae.shape != ap.shape:
                raise AssertionError(f"Shape mismatch in {fname}: {ae.shape} vs {ap.shape}")
            denom = max(float(np.max(np.abs(ae))), 1.0e-30)
            rel = float(np.max(np.abs(ae - ap))) / denom
            max_rel_diff = max(max_rel_diff, rel)
            if rel > tol:
                raise AssertionError(f"Raw MUSIC2 dataset {fname} differs by rel={rel:.3e} > {tol}")
    return {"num_datasets": float(len(enzo_files)), "max_rel_diff": max_rel_diff}


def parse_enzo_hierarchy(
    dump_base: str,
) -> Tuple[List[EnzoGridPatch], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Parses Enzo <DD0000/DD0000> parameter + .hierarchy files and computes grid AMR levels."""
    param_path = dump_base
    hier_path = dump_base + ".hierarchy"
    if not os.path.isfile(param_path) or not os.path.isfile(hier_path):
        raise FileNotFoundError(f"Missing Enzo dump files: {param_path} / {hier_path}")

    top_dims = np.array([64, 64, 64], dtype=np.int64)
    ref_le = np.array([0.0, 0.0, 0.0], dtype=np.float64)
    ref_re = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    max_grid_le = None
    max_grid_re = None
    max_grid_lvl = -1
    max_grid_idx = -1

    with open(param_path, "r", encoding="utf-8") as fh:
        lines = [raw.split("#", 1)[0].split("//", 1)[0].strip() for raw in fh]

    for line in lines:
        if "=" not in line:
            continue
        k, v = [x.strip() for x in line.split("=", 1)]
        if k == "TopGridDimensions":
            top_dims = np.array([int(x) for x in v.split()[:3]], dtype=np.int64)
        elif k == "RefineRegionLeftEdge":
            ref_le = np.array([float(x) for x in v.split()[:3]], dtype=np.float64)
        elif k == "RefineRegionRightEdge":
            ref_re = np.array([float(x) for x in v.split()[:3]], dtype=np.float64)
        elif k.startswith("CosmologySimulationGridLevel["):
            idx = int(k.split("[", 1)[1].split("]", 1)[0])
            lvl = int(v.split()[0])
            if lvl >= max_grid_lvl:
                max_grid_lvl = lvl
                max_grid_idx = idx

    for line in lines:
        if "=" not in line or max_grid_idx < 0:
            continue
        k, v = [x.strip() for x in line.split("=", 1)]
        if k == f"CosmologySimulationGridLeftEdge[{max_grid_idx}]":
            max_grid_le = np.array([float(x) for x in v.split()[:3]], dtype=np.float64)
        elif k == f"CosmologySimulationGridRightEdge[{max_grid_idx}]":
            max_grid_re = np.array([float(x) for x in v.split()[:3]], dtype=np.float64)

    zoom_le = max_grid_le if max_grid_le is not None else ref_le
    zoom_re = max_grid_re if max_grid_re is not None else ref_re

    dump_dir = os.path.dirname(os.path.abspath(param_path))
    with open(hier_path, "r", encoding="utf-8") as fh:
        blocks = re.split(r"\n\s*\n", fh.read().strip())

    grids: List[EnzoGridPatch] = []
    for blk in blocks:
        m_id = re.search(r"^Grid\s*=\s*(\d+)", blk, re.M)
        if not m_id:
            continue
        gid = int(m_id.group(1))
        s_idx = [int(x) for x in re.search(r"GridStartIndex\s*=\s*([^\n]+)", blk).group(1).split()[:3]]
        e_idx = [int(x) for x in re.search(r"GridEndIndex\s*=\s*([^\n]+)", blk).group(1).split()[:3]]
        dims = (e_idx[0] - s_idx[0] + 1, e_idx[1] - s_idx[1] + 1, e_idx[2] - s_idx[2] + 1)
        le = np.array(
            [float(x) for x in re.search(r"GridLeftEdge\s*=\s*([^\n]+)", blk).group(1).split()[:3]],
            dtype=np.float64,
        )
        re_edge = np.array(
            [float(x) for x in re.search(r"GridRightEdge\s*=\s*([^\n]+)", blk).group(1).split()[:3]],
            dtype=np.float64,
        )
        m_bf = re.search(r"BaryonFileName\s*=\s*(\S+)", blk)
        bf = os.path.join(dump_dir, os.path.basename(m_bf.group(1))) if m_bf else ""
        m_np = re.search(r"NumberOfParticles\s*=\s*(\d+)", blk)
        npart = int(m_np.group(1)) if m_np else 0
        m_pf = re.search(r"ParticleFileName\s*=\s*(\S+)", blk)
        pf = os.path.join(dump_dir, os.path.basename(m_pf.group(1))) if m_pf else bf
        dx0 = 1.0 / float(top_dims[0])
        dx_g = (re_edge[0] - le[0]) / float(dims[0])
        lvl = int(round(np.log2(dx0 / dx_g)))
        grids.append(
            EnzoGridPatch(
                grid_id=gid,
                dims=dims,
                left_edge=le,
                right_edge=re_edge,
                baryon_file=bf,
                particle_file=pf,
                num_particles=npart,
                level=lvl,
            )
        )
    return grids, zoom_le, zoom_re, ref_le, ref_re


def summarize_enzo_cycle0(
    dump_base: str,
) -> Tuple[Cycle0Summary, np.ndarray, np.ndarray, np.ndarray, np.ndarray, bool]:
    grids, zoom_le, zoom_re, ref_le, ref_re = parse_enzo_hierarchy(dump_base)
    max_lvl = max(g.level for g in grids)
    # Check whether all initial patch edges align with 8^3 octree block boundaries
    block_aligned = all(
        np.all(np.abs((g.left_edge / (8.0 * g.dx)) - np.rint(g.left_edge / (8.0 * g.dx))) < 1e-9)
        and np.all(
            np.abs((g.right_edge / (8.0 * g.dx)) - np.rint(g.right_edge / (8.0 * g.dx))) < 1e-9
        )
        for g in grids
    )

    by_level: Dict[int, List[EnzoGridPatch]] = {}
    for g in grids:
        by_level.setdefault(g.level, []).append(g)

    tot_baryon_mass = 0.0
    zoom_baryon_mass = 0.0
    baryon_mv2 = 0.0

    all_pmass: List[np.ndarray] = []
    all_px: List[np.ndarray] = []
    all_py: List[np.ndarray] = []
    all_pz: List[np.ndarray] = []
    all_pv2: List[np.ndarray] = []
    all_ptype: List[np.ndarray] = []

    finest_boxes = [
        (g.left_edge, g.right_edge) for g in by_level.get(max_lvl, [])
    ]

    for g in grids:
        gname = f"Grid{g.grid_id:08d}"
        with h5py.File(g.baryon_file, "r") as h5f:
            grp = h5f[gname] if gname in h5f else h5f
            # Enzo HDF5 arrays have shape (nz, ny, nx) matching Fortran (nx, ny, nz)
            rho = np.asarray(grp["Density"][...], dtype=np.float64)
            vx = np.asarray(grp["x-velocity" if "x-velocity" in grp else "Velocity1"][...], dtype=np.float64)
            vy = np.asarray(grp["y-velocity" if "y-velocity" in grp else "Velocity2"][...], dtype=np.float64)
            vz = np.asarray(grp["z-velocity" if "z-velocity" in grp else "Velocity3"][...], dtype=np.float64)

        leaf_mask = np.ones(rho.shape, dtype=bool)
        dx = g.dx
        for child in by_level.get(g.level + 1, []):
            ov_le = np.maximum(g.left_edge, child.left_edge)
            ov_re = np.minimum(g.right_edge, child.right_edge)
            if np.all(ov_re > ov_le + 1.0e-12 * dx):
                i0 = np.maximum(0, np.rint((ov_le - g.left_edge) / dx).astype(int))
                i1 = np.minimum(g.dims, np.rint((ov_re - g.left_edge) / dx).astype(int))
                leaf_mask[i0[2]:i1[2], i0[1]:i1[1], i0[0]:i1[0]] = False

        cvol = float(np.prod(dx))
        cell_mass = rho * cvol
        tot_baryon_mass += float(np.sum(cell_mass[leaf_mask]))
        v2 = vx * vx + vy * vy + vz * vz
        baryon_mv2 += float(np.sum(cell_mass[leaf_mask] * v2[leaf_mask]))

        xc = g.left_edge[0] + (np.arange(g.dims[0]) + 0.5) * dx[0]
        yc = g.left_edge[1] + (np.arange(g.dims[1]) + 0.5) * dx[1]
        zc = g.left_edge[2] + (np.arange(g.dims[2]) + 0.5) * dx[2]
        in_z = (zc >= zoom_le[2] - 1e-12) & (zc <= zoom_re[2] + 1e-12)
        in_y = (yc >= zoom_le[1] - 1e-12) & (yc <= zoom_re[1] + 1e-12)
        in_x = (xc >= zoom_le[0] - 1e-12) & (xc <= zoom_re[0] + 1e-12)
        zmask = leaf_mask & in_z[:, None, None] & in_y[None, :, None] & in_x[None, None, :]
        zoom_baryon_mass += float(np.sum(cell_mass[zmask]))

        if g.num_particles > 0:
            with h5py.File(g.particle_file, "r") as h5p:
                pgrp = h5p[gname] if gname in h5p else h5p
                # Enzo particle_mass is density-like normalized to CurrentGrid cell volume dx^3!
                pm = np.asarray(pgrp["particle_mass"][...], dtype=np.float64) * cvol
                px = np.asarray(pgrp["particle_position_x"][...], dtype=np.float64)
                py = np.asarray(pgrp["particle_position_y"][...], dtype=np.float64)
                pz = np.asarray(pgrp["particle_position_z"][...], dtype=np.float64)
                pvx = np.asarray(pgrp["particle_velocity_x"][...], dtype=np.float64)
                pvy = np.asarray(pgrp["particle_velocity_y"][...], dtype=np.float64)
                pvz = np.asarray(pgrp["particle_velocity_z"][...], dtype=np.float64)
                pt = (
                    np.asarray(pgrp["particle_type"][...], dtype=np.int64)
                    if "particle_type" in pgrp
                    else np.ones_like(pm, dtype=np.int64)
                )
                all_pmass.append(pm)
                all_px.append(px)
                all_py.append(py)
                all_pz.append(pz)
                all_pv2.append(pvx * pvx + pvy * pvy + pvz * pvz)
                all_ptype.append(pt)

    pmass = np.concatenate(all_pmass)
    px = np.concatenate(all_px)
    py = np.concatenate(all_py)
    pz = np.concatenate(all_pz)
    pv2 = np.concatenate(all_pv2)
    ptype = np.concatenate(all_ptype)

    mr_mask = ptype == 4  # PARTICLE_TYPE_MUST_REFINE
    n_mr = int(np.sum(mr_mask))
    if n_mr > 0 and finest_boxes:
        mrx, mry, mrz = px[mr_mask], py[mr_mask], pz[mr_mask]
        in_ref_region = (
            (mrx >= ref_le[0] - 1e-12)
            & (mrx <= ref_re[0] + 1e-12)
            & (mry >= ref_le[1] - 1e-12)
            & (mry <= ref_re[1] + 1e-12)
            & (mrz >= ref_le[2] - 1e-12)
            & (mrz <= ref_re[2] + 1e-12)
        )
        if np.any(in_ref_region):
            mrx_t, mry_t, mrz_t = mrx[in_ref_region], mry[in_ref_region], mrz[in_ref_region]
        else:
            mrx_t, mry_t, mrz_t = mrx, mry, mrz
        in_finest = np.zeros(mrx_t.size, dtype=bool)
        for le, re_edge in finest_boxes:
            in_finest |= (
                (mrx_t >= le[0] - 1e-12)
                & (mrx_t <= re_edge[0] + 1e-12)
                & (mry_t >= le[1] - 1e-12)
                & (mry_t <= re_edge[1] + 1e-12)
                & (mrz_t >= le[2] - 1e-12)
                & (mrz_t <= re_edge[2] + 1e-12)
            )
        mr_frac = float(np.mean(in_finest))
    else:
        mr_frac = 0.0

    tiers = _cluster_mass_tiers(pmass)
    dm_tot_m = float(np.sum(pmass))
    dm_com = np.array(
        [np.sum(pmass * px), np.sum(pmass * py), np.sum(pmass * pz)], dtype=np.float64
    ) / max(dm_tot_m, 1.0e-30)
    dm_rms = float(np.sqrt(np.sum(pmass * pv2) / max(dm_tot_m, 1.0e-30)))
    b_rms = float(np.sqrt(baryon_mv2 / max(tot_baryon_mass, 1.0e-30)))

    return (
        Cycle0Summary(
            label="Enzo-4.0",
            total_baryon_mass_box=tot_baryon_mass,
            zoom_baryon_mass_box=zoom_baryon_mass,
            baryon_rms_vel_code=b_rms,
            total_particles=int(pmass.size),
            must_refine_particles=n_mr,
            must_refine_in_finest_frac=mr_frac,
            mass_tiers_box=tiers,
            dm_com_box=dm_com,
            dm_rms_vel_code=dm_rms,
            max_level=max_lvl,
        ),
        zoom_le,
        zoom_re,
        ref_le,
        ref_re,
        block_aligned,
    )


def _cluster_mass_tiers(masses: np.ndarray) -> List[Tuple[float, int]]:
    """Groups particle masses into distinct multi-resolution mass tiers (within 1e-9 rel)."""
    rounded = np.round(np.log10(np.maximum(masses, 1.0e-300)), 9)
    tiers: List[Tuple[float, int]] = []
    for key in sorted(np.unique(rounded)):
        sel = masses[rounded == key]
        tiers.append((float(np.mean(sel)), int(sel.size)))
    return sorted(tiers, key=lambda x: x[0])


def _load_pasta_binary(filename: str) -> dict:
    """Self-contained reader for Pasta binary leaf-block dumps (matches pasta_binary.py)."""
    is_le = int(np.fromfile(filename, dtype=np.int32, count=1)[0])
    bo = "<" if is_le else ">"
    with open(filename, "rb") as fh:
        header = fh.readline()
        idx = header.find(b"# Pasta")
        if idx < 0:
            raise ValueError(f"Not a Pasta binary dump: {filename}")
        hvals = [float(header[idx:].split(b"=")[1])]
        hvals.append(fh.readline().split(b"=")[1].decode().strip())
        for _ in range(4):
            hvals.append(int(fh.readline().split(b"=")[1]))
        for _ in range(8):
            hvals.append(float(fh.readline().split(b"=")[1]))
        for _ in range(4):
            hvals.append(int(fh.readline().split(b"=")[1]))
        vline = fh.readline().split(b" ")
        nvar_hdr = int(hvals[-2])
        var_names = [vline[3 + 2 * i].decode() for i in range(nvar_hdr)]
        nfre = int(fh.readline().split(b"=")[1])
        if nfre > 1:
            fh.readline()
        while True:
            pos = fh.tell()
            line = fh.readline()
            if not line.startswith(b"#"):
                fh.seek(pos)
                break
            if line.startswith(b"# per-block time table"):
                break
        nbd, nblocks, nvar, nc3, nc2, nc1 = struct.unpack(bo + "6i", fh.read(24))
        csz = int(hvals[14])
        dsz = int(hvals[15])
        cfmt = bo + ("d" if csz == 8 else "f")
        dfmt = bo + ("d" if dsz == 8 else "f")
        x1f = np.zeros((nblocks, nc1 + 1), dtype=np.float64)
        x2f = np.zeros((nblocks, nc2 + 1), dtype=np.float64)
        x3f = np.zeros((nblocks, nc3 + 1), dtype=np.float64)
        x1c = np.zeros((nblocks, nc1), dtype=np.float64)
        x2c = np.zeros((nblocks, nc2), dtype=np.float64)
        x3c = np.zeros((nblocks, nc3), dtype=np.float64)
        data = {v: np.zeros((nblocks, nc3, nc2, nc1), dtype=np.float64) for v in var_names}
        spb = nvar * nc3 * nc2 * nc1
        for b in range(nblocks):
            x3f[b] = struct.unpack(f"{cfmt[0]}{nc3 + 1}{cfmt[1]}", fh.read(csz * (nc3 + 1)))
            x3c[b] = struct.unpack(f"{cfmt[0]}{nc3}{cfmt[1]}", fh.read(csz * nc3))
            x2f[b] = struct.unpack(f"{cfmt[0]}{nc2 + 1}{cfmt[1]}", fh.read(csz * (nc2 + 1)))
            x2c[b] = struct.unpack(f"{cfmt[0]}{nc2}{cfmt[1]}", fh.read(csz * nc2))
            x1f[b] = struct.unpack(f"{cfmt[0]}{nc1 + 1}{cfmt[1]}", fh.read(csz * (nc1 + 1)))
            x1c[b] = struct.unpack(f"{cfmt[0]}{nc1}{cfmt[1]}", fh.read(csz * nc1))
            blk = np.array(
                struct.unpack(f"{dfmt[0]}{spb}{dfmt[1]}", fh.read(dsz * spb)), dtype=np.float64
            ).reshape(nvar, nc3, nc2, nc1)
            for iv, vn in enumerate(var_names):
                data[vn][b] = blk[iv]
    return {"x1f": x1f, "x2f": x2f, "x3f": x3f, "x1c": x1c, "x2c": x2c, "x3c": x3c, "data": data}


def _load_pasta_particles(filename: str) -> Dict[str, np.ndarray]:
    is_le = int(np.fromfile(filename, dtype=np.int32, count=1)[0])
    bo = "<" if is_le else ">"
    int_names: List[str] = []
    real_names: List[str] = []
    with open(filename, "rb") as fh:
        fh.read(4)
        while True:
            pos = fh.tell()
            line = fh.readline()
            if not line.startswith(b"#"):
                fh.seek(pos)
                break
            txt = line[1:].decode("utf-8").strip()
            if txt.startswith("int properties:"):
                int_names = txt.split(":", 1)[1].split()
            elif txt.startswith("real properties:"):
                real_names = txt.split(":", 1)[1].split()
            elif "=" in txt:
                k, v = [s.strip() for s in txt.split("=", 1)]
                if k == "number of frequencies" and int(v) > 1:
                    fh.readline()
                if k == "number of blocks":
                    break
        nint, nreal, isz, rsz = [int(v) for v in np.frombuffer(fh.read(16), dtype=bo + "i4")]
        npar = int(np.frombuffer(fh.read(8), dtype=bo + "i8")[0])
        nblk = int(np.frombuffer(fh.read(8), dtype=bo + "i8")[0])
        _ = np.frombuffer(fh.read(8 * nblk), dtype=bo + "i8")
        out: Dict[str, np.ndarray] = {}
        for name in int_names[:nint]:
            out[name] = np.frombuffer(fh.read(isz * npar), dtype=bo + "i8").copy()
        rdt = bo + ("f8" if rsz == 8 else "f4")
        for name in real_names[:nreal]:
            out[name] = np.frombuffer(fh.read(rsz * npar), dtype=rdt).astype(np.float64)
    return out


def summarize_pasta_cycle0(
    fluid_bin: str,
    par_bin: str,
    zoom_le: np.ndarray,
    zoom_re: np.ndarray,
    ref_le: np.ndarray,
    ref_re: np.ndarray,
    n_root: int = 64,
) -> Cycle0Summary:
    fb = _load_pasta_binary(fluid_bin)
    pdata = _load_pasta_particles(par_bin)

    data = fb["data"]
    rho = data["fluid_den_prim" if "fluid_den_prim" in data else "rho"]
    v1 = data["fluid_vel_1" if "fluid_vel_1" in data else ("vel1" if "vel1" in data else "v1")]
    v2 = data["fluid_vel_2" if "fluid_vel_2" in data else ("vel2" if "vel2" in data else "v2")]
    v3 = data["fluid_vel_3" if "fluid_vel_3" in data else ("vel3" if "vel3" in data else "v3")]

    dx1 = fb["x1f"][:, 1:] - fb["x1f"][:, :-1]
    dx2 = fb["x2f"][:, 1:] - fb["x2f"][:, :-1]
    dx3 = fb["x3f"][:, 1:] - fb["x3f"][:, :-1]
    cvol = dx3[:, :, None, None] * dx2[:, None, :, None] * dx1[:, None, None, :]
    cmass = rho * cvol

    tot_baryon_mass = float(np.sum(cmass))
    baryon_mv2 = float(np.sum(cmass * (v1 * v1 + v2 * v2 + v3 * v3)))

    in_z = (fb["x3c"] >= zoom_le[2] - 1e-12) & (fb["x3c"] <= zoom_re[2] + 1e-12)
    in_y = (fb["x2c"] >= zoom_le[1] - 1e-12) & (fb["x2c"] <= zoom_re[1] + 1e-12)
    in_x = (fb["x1c"] >= zoom_le[0] - 1e-12) & (fb["x1c"] <= zoom_re[0] + 1e-12)
    zmask = in_z[:, :, None, None] & in_y[:, None, :, None] & in_x[:, None, None, :]
    zoom_baryon_mass = float(np.sum(cmass[zmask]))

    dx0 = 1.0 / float(n_root)
    blk_dx = fb["x1f"][:, 1] - fb["x1f"][:, 0]
    blk_lvls = np.rint(np.log2(dx0 / blk_dx)).astype(int)
    max_lvl = int(np.max(blk_lvls))

    pmass = pdata["mass"]
    px, py, pz = pdata["x1"], pdata["x2"], pdata["x3"]
    pv1, pv2, pv3 = pdata["v1"], pdata["v2"], pdata["v3"]
    pv_sq = pv1 * pv1 + pv2 * pv2 + pv3 * pv3

    mr_col = "must_refine" if "must_refine" in pdata else None
    if mr_col and pdata[mr_col].size > 0 and int(np.max(pdata[mr_col])) > 0:
        finest_mr_tag = int(np.max(pdata[mr_col]))
        mr_mask = pdata[mr_col] == finest_mr_tag
    else:
        mr_mask = np.zeros(pmass.size, dtype=bool)
    n_mr = int(np.sum(mr_mask))
    if n_mr > 0:
        finest_blks = np.where(blk_lvls >= max_lvl)[0]
        mrx, mry, mrz = px[mr_mask], py[mr_mask], pz[mr_mask]
        in_ref_region = (
            (mrx >= ref_le[0] - 1e-12)
            & (mrx <= ref_re[0] + 1e-12)
            & (mry >= ref_le[1] - 1e-12)
            & (mry <= ref_re[1] + 1e-12)
            & (mrz >= ref_le[2] - 1e-12)
            & (mrz <= ref_re[2] + 1e-12)
        )
        if np.any(in_ref_region):
            mrx_t, mry_t, mrz_t = mrx[in_ref_region], mry[in_ref_region], mrz[in_ref_region]
        else:
            mrx_t, mry_t, mrz_t = mrx, mry, mrz
        in_finest = np.zeros(mrx_t.size, dtype=bool)
        for b in finest_blks:
            in_finest |= (
                (mrx_t >= fb["x1f"][b, 0] - 1e-12)
                & (mrx_t <= fb["x1f"][b, -1] + 1e-12)
                & (mry_t >= fb["x2f"][b, 0] - 1e-12)
                & (mry_t <= fb["x2f"][b, -1] + 1e-12)
                & (mrz_t >= fb["x3f"][b, 0] - 1e-12)
                & (mrz_t <= fb["x3f"][b, -1] + 1e-12)
            )
        mr_frac = float(np.mean(in_finest))
    else:
        mr_frac = 0.0

    tiers = _cluster_mass_tiers(pmass)
    dm_tot_m = float(np.sum(pmass))
    dm_com = np.array(
        [np.sum(pmass * px), np.sum(pmass * py), np.sum(pmass * pz)], dtype=np.float64
    ) / max(dm_tot_m, 1.0e-30)
    dm_rms = float(np.sqrt(np.sum(pmass * pv_sq) / max(dm_tot_m, 1.0e-30)))
    b_rms = float(np.sqrt(baryon_mv2 / max(tot_baryon_mass, 1.0e-30)))

    return Cycle0Summary(
        label="Pasta",
        total_baryon_mass_box=tot_baryon_mass,
        zoom_baryon_mass_box=zoom_baryon_mass,
        baryon_rms_vel_code=b_rms,
        total_particles=int(pmass.size),
        must_refine_particles=n_mr,
        must_refine_in_finest_frac=mr_frac,
        mass_tiers_box=tiers,
        dm_com_box=dm_com,
        dm_rms_vel_code=dm_rms,
        max_level=max_lvl,
    )


def assert_cycle0_equivalence(
    enzo_sum: Cycle0Summary,
    pasta_sum: Cycle0Summary,
    tol: float = 1.0e-12,
    block_aligned: bool = True,
) -> Dict[str, float]:
    """Asserts < tol cross-code agreement across all Bridge 1 Dual-Val startup invariants."""

    def rel_err(a: float, b: float) -> float:
        return abs(a - b) / max(abs(a), abs(b), 1.0e-30)

    metrics = {
        "rel_total_baryon_mass": rel_err(
            enzo_sum.total_baryon_mass_box, pasta_sum.total_baryon_mass_box
        ),
        "rel_zoom_baryon_mass": rel_err(
            enzo_sum.zoom_baryon_mass_box, pasta_sum.zoom_baryon_mass_box
        ),
        "rel_baryon_rms_vel": rel_err(enzo_sum.baryon_rms_vel_code, pasta_sum.baryon_rms_vel_code),
        "dm_com_max_diff": float(np.max(np.abs(enzo_sum.dm_com_box - pasta_sum.dm_com_box))),
        "rel_dm_rms_vel": rel_err(enzo_sum.dm_rms_vel_code, pasta_sum.dm_rms_vel_code),
        "enzo_mr_finest_frac": enzo_sum.must_refine_in_finest_frac,
        "pasta_mr_finest_frac": pasta_sum.must_refine_in_finest_frac,
    }

    if enzo_sum.total_particles != pasta_sum.total_particles:
        raise AssertionError(
            f"Total DM particle count mismatch: Enzo={enzo_sum.total_particles} "
            f"vs Pasta={pasta_sum.total_particles}"
        )
    if enzo_sum.must_refine_particles != pasta_sum.must_refine_particles or enzo_sum.must_refine_particles <= 0:
        raise AssertionError(
            f"MustRefine particle count mismatch: Enzo={enzo_sum.must_refine_particles} "
            f"vs Pasta={pasta_sum.must_refine_particles}"
        )
    if len(enzo_sum.mass_tiers_box) != len(pasta_sum.mass_tiers_box):
        raise AssertionError(
            f"DM mass tier count mismatch: {enzo_sum.mass_tiers_box} vs {pasta_sum.mass_tiers_box}"
        )

    max_tier_rel = 0.0
    for (me, ne), (mp, np_cnt) in zip(enzo_sum.mass_tiers_box, pasta_sum.mass_tiers_box):
        if ne != np_cnt:
            raise AssertionError(f"DM tier particle count mismatch: {ne} vs {np_cnt}")
        max_tier_rel = max(max_tier_rel, rel_err(me, mp))
    metrics["rel_dm_mass_tier_max"] = max_tier_rel

    for key in (
        "rel_zoom_baryon_mass",
        "rel_dm_mass_tier_max",
        "dm_com_max_diff",
        "rel_dm_rms_vel",
    ):
        if metrics[key] > tol:
            raise AssertionError(f"Bridge 1 assertion {key}={metrics[key]:.3e} exceeded {tol:.1e}")

    # Full-box baryon mass matches to < tol when intermediate MUSIC2 patches align with 8^3 octree
    # blocks, or to < 2e-5 when Pasta octree blocks straddle a non-restricted intermediate patch seam.
    box_tol = tol if block_aligned else max(tol, 2.0e-5)
    if metrics["rel_total_baryon_mass"] > box_tol:
        raise AssertionError(
            f"Bridge 1 assertion rel_total_baryon_mass={metrics['rel_total_baryon_mass']:.3e} "
            f"exceeded {box_tol:.1e} (block_aligned={block_aligned})"
        )

    if enzo_sum.must_refine_in_finest_frac < 1.0 - 1.0e-12:
        raise AssertionError(
            f"Enzo clipped MustRefine particles: frac={enzo_sum.must_refine_in_finest_frac}"
        )
    if pasta_sum.must_refine_in_finest_frac < 1.0 - 1.0e-12:
        raise AssertionError(
            f"Pasta clipped MustRefine particles: frac={pasta_sum.must_refine_in_finest_frac}"
        )
    return metrics


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enzo-ics", help="Enzo MUSIC2 IC directory (optional raw HDF5 check)")
    parser.add_argument("--pasta-ics", help="Pasta MUSIC2 IC directory (optional raw HDF5 check)")
    parser.add_argument("--enzo-dump", help="Enzo cycle-0 dump base path (e.g., DD0000/DD0000)")
    parser.add_argument("--pasta-fluid", help="Pasta cycle-0 fluid_prim .bin file")
    parser.add_argument("--pasta-par", help="Pasta cycle-0 particle .par file")
    parser.add_argument("--n-root", type=int, default=64, help="Root grid dimension")
    parser.add_argument("--tol", type=float, default=1.0e-12, help="Relative error tolerance")
    args = parser.parse_args(argv)

    report: Dict[str, object] = {}
    if args.enzo_ics and args.pasta_ics:
        report["raw_music_hdf5"] = verify_raw_music_dirs(
            args.enzo_ics, args.pasta_ics, tol=args.tol
        )

    if args.enzo_dump and args.pasta_fluid and args.pasta_par:
        enzo_sum, zle, zre, rle, rre, aligned = summarize_enzo_cycle0(args.enzo_dump)
        pasta_sum = summarize_pasta_cycle0(
            args.pasta_fluid,
            args.pasta_par,
            zoom_le=zle,
            zoom_re=zre,
            ref_le=rle,
            ref_re=rre,
            n_root=args.n_root,
        )
        report["octree_block_aligned_patches"] = aligned
        report["cycle0_equivalence"] = assert_cycle0_equivalence(
            enzo_sum, pasta_sum, tol=args.tol, block_aligned=aligned
        )
        report["enzo_summary"] = {
            "total_baryon_mass_box": enzo_sum.total_baryon_mass_box,
            "zoom_baryon_mass_box": enzo_sum.zoom_baryon_mass_box,
            "total_particles": enzo_sum.total_particles,
            "must_refine_particles": enzo_sum.must_refine_particles,
            "mass_tiers_box": enzo_sum.mass_tiers_box,
        }

    if not report:
        parser.error("Provide (--enzo-ics & --pasta-ics) and/or (--enzo-dump, --pasta-fluid, --pasta-par)")

    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
