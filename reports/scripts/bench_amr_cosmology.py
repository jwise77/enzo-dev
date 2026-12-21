#!/usr/bin/env python3
"""Benchmark amr_cosmology (native Enzo cooling/chemistry) Before vs After Intel oneAPI changes.

Matrix:
  - CPU-only FP64 (Before vs After): 1, 2, 6, 12 cores
  - CPU-only FP32 (Before vs After): 1, 2, 6, 12 cores
  - Intel GPU-offloaded FP32 (After): 1, 2 CPU cores
"""

import argparse
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import h5py
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
SCR = os.environ.get("ENZO_BENCH_SCRATCH", str(REPO_ROOT / "scratch"))
IC_DIR = os.environ.get(
    "ENZO_AMR_COSMO_ICS", str(REPO_ROOT / "run" / "CosmologySimulation" / "amr_cosmology")
)
INPUT_DIR = str(REPO_ROOT / "input")
BASE_PARAM = str(
    REPO_ROOT / "run" / "CosmologySimulation" / "amr_cosmology" / "amr_cosmology.enzo"
)
ONEAPI_VARS = os.environ.get("ONEAPI_VARS", "/opt/intel/oneapi/compiler/latest/env/vars.sh")

BINS = {
    "before-cpu-fp64": os.path.join(SCR, "build-before-cpu-fp64/bin/enzo"),
    "after-cpu-fp64":  os.path.join(SCR, "build-after-cpu-fp64/bin/enzo"),
    "before-cpu-fp32": os.path.join(SCR, "build-before-cpu-fp32/bin/enzo"),
    "after-cpu-fp32":  os.path.join(SCR, "build-after-cpu-fp32/bin/enzo"),
    "after-intel-gpu": str(REPO_ROOT / "build-intel-fp32" / "bin" / "enzo"),
}

CORE_PINS = {
    1: "0",
    2: "0,2",
    6: "0,2,4,5,6,7",
    12: None,  # all 12 logical CPUs
}


def make_native_param_text(final_redshift=None):
    with open(BASE_PARAM, "r") as f:
        lines = f.readlines()
    out = []
    for line in lines:
        s = line.strip()
        if s.startswith("use_grackle"):
            out.append("use_grackle             = 0\n")
        elif s.startswith("MultiSpecies"):
            out.append("MultiSpecies            = 0 // equilibrium cooling (cool_rates.in)\n")
        elif s.startswith("MetalCooling"):
            out.append("MetalCooling            = 0 // required for native equilibrium cooling (MultiSpecies=0)\n")
        elif s.startswith("grackle_data_file"):
            continue
        elif s.startswith("UVbackground"):
            continue
        elif final_redshift is not None and s.startswith("CosmologyFinalRedshift"):
            out.append(f"CosmologyFinalRedshift     = {final_redshift}\n")
        else:
            out.append(line)
    return "".join(out)


def make_env(is_intel_gpu, threads):
    env = os.environ.copy()
    env.pop("OMP_PLACES", None)
    env["OMP_PROC_BIND"] = "false"
    env["OMP_NUM_THREADS"] = str(threads)
    if is_intel_gpu:
        env["ENZO_DEVICE_MODE"] = "gpu"
        env["ONEAPI_DEVICE_SELECTOR"] = "level_zero:gpu"
        env["LIBOMPTARGET_PLUGIN"] = "LEVEL0"
        env["IGC_EnableDPEmulation"] = "1"
        env["OverrideDefaultFP64Settings"] = "1"
        env["NEO_CACHE_PERSISTENT"] = "1"
        env["SYCL_CACHE_PERSISTENT"] = "1"
    else:
        env.pop("ENZO_DEVICE_MODE", None)
    return env


def summarize_final_dump(workdir):
    """Read final RD* or DD* hierarchy & HDF5 stats (num grids, total particles, max density, mean T)."""
    dumps = sorted(glob.glob(os.path.join(workdir, "RD*"))) + sorted(glob.glob(os.path.join(workdir, "DD*")))
    if not dumps:
        return {}
    # Pick dump with largest Time from parameter file
    best_d = None
    best_t = -1.0
    for d in dumps:
        base = os.path.basename(d)
        pf = os.path.join(d, base)
        if not os.path.isfile(pf):
            continue
        with open(pf, "r") as f:
            txt = f.read()
        m = re.search(r"InitialTime\s*=\s*([0-9.eE+-]+)", txt)
        if m:
            tv = float(m.group(1))
            if tv > best_t:
                best_t = tv
                best_d = d
    if not best_d:
        return {}
    base = os.path.basename(best_d)
    pf = os.path.join(best_d, base)
    hf_path = os.path.join(best_d, base + ".hierarchy")
    h5_path = os.path.join(best_d, base + ".cpu0000")
    info = {"dump": base, "time": best_t}
    with open(pf, "r") as f:
        txt = f.read()
    mz = re.search(r"CosmologyCurrentRedshift\s*=\s*([0-9.eE+-]+)", txt)
    if mz:
        info["z"] = float(mz.group(1))
    mp = re.search(r"NumberOfParticles\s*=\s*(\d+)", txt)
    if mp:
        info["npart"] = int(mp.group(1))
    if os.path.isfile(hf_path):
        with open(hf_path, "r") as f:
            htxt = f.read()
        info["ngrids"] = len(re.findall(r"^Grid\s*=", htxt, flags=re.M))
    if os.path.isfile(h5_path):
        max_rho = 0.0
        sum_rho = 0.0
        n_root = 0
        n_stars = 0
        with h5py.File(h5_path, "r") as h5:
            for gname in h5.keys():
                if not gname.startswith("Grid"):
                    continue
                grp = h5[gname]
                if "Density" in grp:
                    arr = np.array(grp["Density"], dtype=np.float64)
                    mr = float(np.max(arr))
                    if mr > max_rho:
                        max_rho = mr
                    if gname == "Grid00000001":
                        sum_rho = float(np.mean(arr))
                        n_root = arr.size
                if "particle_type" in grp:
                    pt = np.array(grp["particle_type"])
                    n_stars += int(np.sum(pt == 2))
        info["max_rho"] = max_rho
        info["root_mean_rho"] = sum_rho
        info["nstars"] = n_stars
    return info


def parse_perf_totals(workdir):
    """Sum per-phase times across all cycles from performance.out."""
    pfile = os.path.join(workdir, "performance.out")
    totals = {"Hydro": 0.0, "Potential": 0.0, "Rebuild": 0.0, "BC": 0.0}
    if not os.path.isfile(pfile):
        return totals
    keymap = {
        "SolveHydroEquations": "Hydro",
        "SolveForPotential": "Potential",
        "RebuildHierarchy": "Rebuild",
        "SetBoundaryConditions": "BC",
    }
    with open(pfile, "r") as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2 and parts[0] in keymap:
                try:
                    totals[keymap[parts[0]]] += float(parts[1])
                except ValueError:
                    pass
    return totals


def run_case(label, bin_key, threads, is_intel_gpu=False, final_redshift=None, timeout_s=2400):
    workdir = tempfile.mkdtemp(prefix=f"amr_cosmo_{label}_")
    try:
        # Symlink ICs and native cooling tables
        for fn in os.listdir(IC_DIR):
            if fn.startswith("CloudyData"):
                continue
            os.symlink(os.path.join(IC_DIR, fn), os.path.join(workdir, fn))
        for tbl in ["metal_cool.dat", "hm12_photorates.dat", "cool_rates.in"]:
            src = os.path.join(INPUT_DIR, tbl)
            if os.path.isfile(src):
                os.symlink(src, os.path.join(workdir, tbl))

        pfile = os.path.join(workdir, "amr_cosmology.enzo")
        with open(pfile, "w") as f:
            f.write(make_native_param_text(final_redshift=final_redshift))

        pin = CORE_PINS.get(threads)
        prefix = f"taskset -c {pin} " if pin else ""
        exe = BINS[bin_key]
        if is_intel_gpu:
            cmd = f"source {ONEAPI_VARS} >/dev/null 2>&1; {prefix}{exe} amr_cosmology.enzo"
        else:
            cmd = f"{prefix}{exe} amr_cosmology.enzo"

        t0 = time.perf_counter()
        proc = subprocess.run(
            ["bash", "-c", cmd],
            cwd=workdir,
            env=make_env(is_intel_gpu, threads),
            capture_output=True,
            text=True,
            timeout=timeout_s,
        )
        t_wall = time.perf_counter() - t0
        out = proc.stdout + "\n" + proc.stderr
        if proc.returncode != 0:
            return {"label": label, "bin": bin_key, "threads": threads, "ok": False,
                    "rc": proc.returncode, "wall_total": t_wall, "err": out[-1500:]}

        m_wall = re.findall(
            r"Time\s*=\s*([0-9.eE+-]+)\s+CycleNumber\s*=\s*(\d+)\s+Wallclock\s*=\s*([0-9.eE+-]+)",
            out,
        )
        cycles = int(m_wall[-1][1]) if m_wall else 0
        sim_wall = float(m_wall[-1][2]) if m_wall else t_wall
        dump_info = summarize_final_dump(workdir)
        perf_totals = parse_perf_totals(workdir)
        return {
            "label": label,
            "bin": bin_key,
            "threads": threads,
            "ok": True,
            "cycles": cycles,
            "wall": sim_wall,
            "wall_total": t_wall,
            "perf": perf_totals,
            **dump_info,
        }
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def print_row(r):
    if not r["ok"]:
        print(f"{r['label']:<26} {r['threads']:>2d}T  FAILED (rc={r['rc']}, {r['wall_total']:.1f}s)\n  {r.get('err','')[-300:]}")
        return
    pf = r.get("perf", {})
    print(
        f"{r['label']:<22} {r['threads']:>2d}T  cyc={r['cycles']:>4d}  wall={r['wall']:>7.2f}s  "
        f"Hydro={pf.get('Hydro',0):>6.1f}s  Pot={pf.get('Potential',0):>6.1f}s  "
        f"Reb={pf.get('Rebuild',0):>6.1f}s  BC={pf.get('BC',0):>5.1f}s  "
        f"grids={r.get('ngrids', 0):>3d}  stars={r.get('nstars', 0):>6d}  "
        f"max_rho={r.get('max_rho', math.nan):>9.2e}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Run 1-core after-cpu-fp64 and 1-core Intel GPU smoke test")
    ap.add_argument("--full", action="store_true", help="Run full 18-case matrix")
    ap.add_argument("--skip-gpu-1t", action="store_true", help="Skip 1T GPU (already completed)")
    ap.add_argument("--resume", action="store_true", help="Resume from existing --out-json checkpoint")
    ap.add_argument("--final-z", type=float, default=None, help="Optional override CosmologyFinalRedshift")
    ap.add_argument("--scratch-dir", type=str, default=None, help="Override scratch build directory")
    ap.add_argument("--ic-dir", type=str, default=None, help="Override amr_cosmology IC directory")
    ap.add_argument("--out-json", type=str, default=None)
    args = ap.parse_args()
    if args.scratch_dir:
        global SCR, BINS
        SCR = args.scratch_dir
        for k in ["before-cpu-fp64", "after-cpu-fp64", "before-cpu-fp32", "after-cpu-fp32"]:
            BINS[k] = os.path.join(SCR, f"build-{k}/bin/enzo")
    if args.ic_dir:
        global IC_DIR
        IC_DIR = args.ic_dir
    if args.out_json is None:
        args.out_json = os.path.join(SCR, "amr_cosmology_results.json")
    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)

    results = []
    done_keys = set()
    if args.resume and os.path.isfile(args.out_json):
        with open(args.out_json, "r") as f:
            results = json.load(f)
        for r in results:
            if r.get("ok"):
                done_keys.add((r["label"], int(r["threads"])))
    if args.smoke:
        plan = [
            ("after-cpu-fp64", "after-cpu-fp64", 1, False),
            ("after-intel-gpu-fp32", "after-intel-gpu", 1, True),
        ]
    else:
        plan = []
        for prec in ["fp64", "fp32"]:
            for nt in [1, 2, 6, 12]:
                plan.append((f"before-cpu-{prec}", f"before-cpu-{prec}", nt, False))
                plan.append((f"after-cpu-{prec}", f"after-cpu-{prec}", nt, False))
        gpu_threads = [2] if args.skip_gpu_1t else [1, 2]
        for nt in gpu_threads:
            plan.append(("after-intel-gpu-fp32", "after-intel-gpu", nt, True))

    print("=" * 115)
    print(f"amr_cosmology (Native Enzo Equilibrium Cooling: use_grackle=0, MultiSpecies=0, cool_rates.in, z=50 -> {args.final_z if args.final_z is not None else 0})")
    print("=" * 115)
    for r in results:
        print_row(r)
    for label, bk, nt, is_gpu in plan:
        if (label, nt) in done_keys:
            continue
        r = run_case(label, bk, nt, is_intel_gpu=is_gpu, final_redshift=args.final_z)
        print_row(r)
        results.append(r)
        with open(args.out_json, "w") as f:
            json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
