#!/usr/bin/env python3
"""Verify ChemicalEvolutionTest conservation, multi-element yields, FUV fields, and MPI parity."""

import argparse
import glob
import os
import re
import sys
import h5py
import numpy as np


def parse_hierarchy_grids(hpath):
    """Parse leaf-aware grid geometry and HDF5 filenames from an Enzo .hierarchy file."""
    with open(hpath, "r", encoding="utf-8") as fh:
        text = fh.read()
    blocks = re.split(r"\n(?=Grid\s*=\s*\d+)", text.strip())
    grids = []
    for blk in blocks:
        m_id = re.search(r"Grid\s*=\s*(\d+)", blk)
        if not m_id:
            continue
        gid = int(m_id.group(1))
        dims = [int(x) for x in re.search(r"GridDimension\s*=\s*([\d\s]+)", blk).group(1).split()]
        si = [int(x) for x in re.search(r"GridStartIndex\s*=\s*([\d\s]+)", blk).group(1).split()]
        ei = [int(x) for x in re.search(r"GridEndIndex\s*=\s*([\d\s]+)", blk).group(1).split()]
        le = [float(x) for x in re.search(r"GridLeftEdge\s*=\s*([\d\.\-\+eE\s]+)", blk).group(1).split()]
        re_e = [float(x) for x in re.search(r"GridRightEdge\s*=\s*([\d\.\-\+eE\s]+)", blk).group(1).split()]
        m_bf = re.search(r"BaryonFileName\s*=\s*(\S+)", blk)
        bf = m_bf.group(1) if m_bf else None
        np_m = re.search(r"NumberOfParticles\s*=\s*(\d+)", blk)
        npart = int(np_m.group(1)) if np_m else 0
        m_pf = re.search(r"ParticleFileName\s*=\s*(\S+)", blk)
        pf = m_pf.group(1) if m_pf else bf
        act = [ei[d] - si[d] + 1 for d in range(3)]
        dx = [(re_e[d] - le[d]) / act[d] for d in range(3)]
        grids.append({
            "id": gid,
            "dims": dims,
            "si": si,
            "ei": ei,
            "le": le,
            "re": re_e,
            "act": act,
            "dx": dx,
            "bfile": bf,
            "npart": npart,
            "pfile": pf,
        })
    return grids


def compute_leaf_integrals(dd_dir, prefix):
    """Integrate unrefined leaf-cell baryon & element masses plus total particle mass."""
    base = os.path.join(dd_dir, prefix)
    grids = parse_hierarchy_grids(base + ".hierarchy")
    distinct_dx_levels = len({round(g["dx"][0], 12) for g in grids})
    # Sort finest-last by cell width
    grids.sort(key=lambda g: -g["dx"][0])

    totals = {}
    part_mass_total = 0.0
    part_types = []
    fuv_max = 0.0
    pe_max = 0.0

    for gi, g in enumerate(grids):
        nx, ny, nz = g["act"]
        dx, dy, dz = g["dx"]
        dvol = dx * dy * dz

        # Build child refinement mask for cells covered by finer grids
        covered = np.zeros((nz, ny, nx), dtype=bool)
        xs = g["le"][0] + (np.arange(nx) + 0.5) * dx
        ys = g["le"][1] + (np.arange(ny) + 0.5) * dy
        zs = g["le"][2] + (np.arange(nz) + 0.5) * dz
        for fg in grids[gi + 1:]:
            if fg["dx"][0] >= dx * 0.99:
                continue
            mx = (xs > fg["le"][0]) & (xs < fg["re"][0])
            my = (ys > fg["le"][1]) & (ys < fg["re"][1])
            mz = (zs > fg["le"][2]) & (zs < fg["re"][2])
            if np.any(mx) and np.any(my) and np.any(mz):
                covered[np.ix_(mz, my, mx)] = True

        leaf_mask = ~covered
        bpath = os.path.join(dd_dir, os.path.basename(g["bfile"]))
        gname = f"Grid{g['id']:08d}"
        with h5py.File(bpath, "r") as h5:
            grp = h5[gname] if gname in h5 else h5
            for fname, dset in grp.items():
                if not isinstance(dset, h5py.Dataset) or dset.ndim != 3:
                    continue
                arr = np.asarray(dset, dtype=np.float64)
                if arr.shape == (nz, ny, nx):
                    interior = arr
                else:
                    s0, s1, s2 = g["si"]
                    e0, e1, e2 = g["ei"]
                    interior = arr[s2 : e2 + 1, s1 : e1 + 1, s0 : e0 + 1]
                if fname == "FUV_FluxDensity":
                    fuv_max = max(fuv_max, float(np.max(interior[leaf_mask])) if np.any(leaf_mask) else 0.0)
                elif fname == "Pe_heating_rate":
                    pe_max = max(pe_max, float(np.max(interior[leaf_mask])) if np.any(leaf_mask) else 0.0)
                totals[fname] = totals.get(fname, 0.0) + float(np.sum(interior[leaf_mask]) * dvol)

        if g["npart"] > 0 and g["pfile"]:
            ppath = os.path.join(dd_dir, os.path.basename(g["pfile"]))
            with h5py.File(ppath, "r") as h5:
                grp = h5[gname] if gname in h5 else h5
                pm = np.asarray(grp["particle_mass"], dtype=np.float64)
                pt = np.asarray(grp["particle_type"], dtype=np.int64)
                part_mass_total += float(np.sum(pm) * dvol)
                part_types.extend(int(t) for t in pt)

    sa_path = base + ".star_abundances"
    has_sa = os.path.exists(sa_path)
    sa_count = 0
    if has_sa:
        with h5py.File(sa_path, "r") as h5:
            if "particle_index" in h5:
                sa_count = int(h5["particle_index"].shape[0])

    return {
        "totals": totals,
        "num_grids": len(grids),
        "distinct_dx_levels": distinct_dx_levels,
        "part_mass": part_mass_total,
        "part_types": sorted(part_types),
        "fuv_max": fuv_max,
        "pe_max": pe_max,
        "has_star_abundances": has_sa,
        "star_abundances_count": sa_count,
    }


def verify_run(run_dir):
    dd0 = compute_leaf_integrals(os.path.join(run_dir, "DD0000"), "DD0000")
    dd1 = compute_leaf_integrals(os.path.join(run_dir, "DD0001"), "DD0001")
    dd2 = compute_leaf_integrals(os.path.join(run_dir, "DD0002"), "DD0002")

    if max(dd0["distinct_dx_levels"], dd1["distinct_dx_levels"]) < 2:
        raise AssertionError(
            f"Expected >= 2 AMR grid resolution levels (level 0 + level 1), "
            f"got DD0000={dd0['distinct_dx_levels']}, DD0001={dd1['distinct_dx_levels']}"
        )

    m_tot_0 = dd0["totals"]["Density"] + dd0["part_mass"]
    m_tot_2 = dd2["totals"]["Density"] + dd2["part_mass"]
    rel_mass_err = abs(m_tot_2 - m_tot_0) / m_tot_0
    if rel_mass_err > 1.0e-10:
        raise AssertionError(f"Total gas + star mass drift {rel_mass_err:.3e} > 1e-10")

    # Star starts as active IndividualStar (12), emits FUV during DD0001, and explodes into remnant (14) by DD0002
    if dd0["part_types"] != [12]:
        raise AssertionError(f"Expected initial particle_type [12], got {dd0['part_types']}")
    if dd2["part_types"] != [14]:
        raise AssertionError(f"Expected post-CCSN remnant particle_type [14], got {dd2['part_types']}")
    if not (dd1["fuv_max"] > 0.0 and dd1["pe_max"] > 0.0):
        raise AssertionError(f"Expected positive FUV & PE heating on DD0001, got {dd1['fuv_max']}, {dd1['pe_max']}")
    if not (dd0["has_star_abundances"] and dd0["star_abundances_count"] == 1):
        raise AssertionError("Missing or empty DD0000.star_abundances sidecar output")

    for elem in ["C_Density", "N_Density", "O_Density", "Mg_Density", "Si_Density", "Fe_Density",
                 "Sr_Density", "Ba_Density", "SNII_Metal_Density", "Intermediate_Wind_Metal_Density"]:
        if elem not in dd2["totals"]:
            raise AssertionError(f"Missing expected chemical field {elem}")
        if not (dd2["totals"][elem] > dd0["totals"][elem]):
            raise AssertionError(f"Expected positive yield enrichment in {elem}")

    return dd0, dd1, dd2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", help="Primary run directory containing DD0000..DD0002")
    ap.add_argument("--compare", help="Optional second run directory for MPI/restart parity check")
    ap.add_argument("--rtol", type=float, default=1.0e-10, help="Relative tolerance for conserved parity check")
    ap.add_argument("--atol", type=float, default=1.0e-14, help="Absolute tolerance for zero-mean/floor fields")
    ap.add_argument(
        "--restart",
        action="store_true",
        help="Allow CFL step-reinit tolerance (1e-2) on stiff non-conserved cooling/species states "
        "while enforcing strict --rtol on particle mass, total gas mass, FUV, and all element/channel yields",
    )
    args = ap.parse_args()

    a0, a1, a2 = verify_run(args.run_dir)
    print(f"PASS: verified conservation, yields, FUV/PE heating, and .star_abundances in {args.run_dir}")

    if args.compare:
        _, b1, b2 = verify_run(args.compare)
        non_conserved_restart_fields = {
            "Electron_Density",
            "HI_Density",
            "HII_Density",
            "HeI_Density",
            "HeII_Density",
            "HeIII_Density",
            "HM_Density",
            "H2I_Density",
            "H2II_Density",
            "GasEnergy",
            "TotalEnergy",
            "Pe_heating_rate",
        }
        for tag, da, db in [("DD0001", a1, b1), ("DD0002", a2, b2)]:
            if da["part_types"] != db["part_types"]:
                raise AssertionError(f"{tag} particle_types mismatch: {da['part_types']} vs {db['part_types']}")
            diff_pm = abs(da["part_mass"] - db["part_mass"])
            if diff_pm > args.atol + args.rtol * abs(da["part_mass"]):
                rel_pm = diff_pm / max(abs(da["part_mass"]), 1.0e-30)
                raise AssertionError(f"{tag} particle_mass parity drift {rel_pm:.3e} > {args.rtol}")
            for k, va in da["totals"].items():
                vb = db["totals"][k]
                tol = 1.0e-2 if (args.restart and k in non_conserved_restart_fields) else args.rtol
                diff = abs(va - vb)
                if diff > args.atol + tol * abs(va):
                    rel = diff / max(abs(va), 1.0e-30)
                    raise AssertionError(f"{tag} field {k} parity drift {rel:.3e} > {tol} ({va} vs {vb})")
        mode = "checkpoint-restart" if args.restart else "MPI"
        print(f"PASS: verified {mode} parity between {args.run_dir} and {args.compare} (conserved rtol={args.rtol:.1e})")


if __name__ == "__main__":
    main()
