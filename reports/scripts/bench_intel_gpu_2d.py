#!/usr/bin/env python3
"""Benchmark 2D Hydro and 2D MHD on Intel Iris Xe GPU vs CPU (FP32, icpx)."""

import argparse
import glob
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
ENZO_BIN = os.environ.get("ENZO_BIN", str(REPO_ROOT / "build-intel-fp32" / "bin" / "enzo"))
ONEAPI_VARS = os.environ.get("ONEAPI_VARS", "/opt/intel/oneapi/compiler/latest/env/vars.sh")


def make_env(mode, threads=1):
    env = os.environ.copy()
    env.pop("OMP_PLACES", None)
    env["OMP_PROC_BIND"] = "false"
    env["OMP_NUM_THREADS"] = str(threads)
    env["ENZO_DEVICE_MODE"] = mode
    env["ONEAPI_DEVICE_SELECTOR"] = "level_zero:gpu"
    env["LIBOMPTARGET_PLUGIN"] = "LEVEL0"
    env["IGC_EnableDPEmulation"] = "1"
    env["OverrideDefaultFP64Settings"] = "1"
    env["NEO_CACHE_PERSISTENT"] = "1"
    env["SYCL_CACHE_PERSISTENT"] = "1"
    return env


def read_level0_2d(dd_dir, field_names, nx, ny):
    """Stitch level-0 2D root grids accurately using GridLeftEdge from .hierarchy."""
    hfiles = sorted(glob.glob(os.path.join(dd_dir, "*.hierarchy")))
    h5s = sorted(glob.glob(os.path.join(dd_dir, "*.cpu0000")))
    if not hfiles or not h5s:
        return {}
    with open(hfiles[0], "r") as f:
        htxt = f.read()

    grids_meta = []
    cur = {}
    for line in htxt.splitlines():
        line = line.strip()
        if line.startswith("Grid ="):
            if cur:
                grids_meta.append(cur)
            cur = {"id": int(line.split("=")[1].strip())}
        elif line.startswith("GridStartIndex"):
            cur["start"] = [int(x) for x in line.split("=")[1].split()]
        elif line.startswith("GridEndIndex"):
            cur["end"] = [int(x) for x in line.split("=")[1].split()]
        elif line.startswith("GridLeftEdge"):
            cur["left"] = [float(x) for x in line.split("=")[1].split()]
        elif line.startswith("GridRightEdge"):
            cur["right"] = [float(x) for x in line.split("=")[1].split()]
        elif line.startswith("BaryonFileName"):
            cur["file"] = line.split("=")[1].strip()
    if cur:
        grids_meta.append(cur)

    # Filter level-0 grids (cell width == 1/nx)
    dx0 = 1.0 / nx
    out = {fn: np.zeros((ny, nx), dtype=np.float64) for fn in field_names}
    with h5py.File(h5s[0], "r") as hf:
        for gm in grids_meta:
            sx = gm["end"][0] - gm["start"][0] + 1
            sy = gm["end"][1] - gm["start"][1] + 1
            dx = (gm["right"][0] - gm["left"][0]) / sx
            if abs(dx - dx0) > 1e-4 * dx0:
                continue  # skip AMR child grids for root-level field stitching
            ix0 = int(round(gm["left"][0] / dx0))
            iy0 = int(round(gm["left"][1] / (1.0 / ny)))
            gkey = f"Grid{gm['id']:08d}"
            if gkey not in hf:
                continue
            grp = hf[gkey]
            for fn in field_names:
                if fn in grp:
                    arr = np.array(grp[fn], dtype=np.float64).reshape((sy, sx))
                    out[fn][iy0 : iy0 + sy, ix0 : ix0 + sx] = arr
    return out


def run_enzo(param_text, mode="gpu", threads=1, pin_cores=None, read_fields=None, nx=0, ny=0):
    workdir = tempfile.mkdtemp(prefix="enzo_gpu2d_")
    try:
        pfile = os.path.join(workdir, "sim.enzo")
        with open(pfile, "w") as f:
            f.write(param_text)
        prefix = f"taskset -c {pin_cores} " if pin_cores else ""
        if os.path.isfile(ONEAPI_VARS):
            cmd = f"source {ONEAPI_VARS} >/dev/null 2>&1; {prefix}{ENZO_BIN} sim.enzo"
        else:
            cmd = f"{prefix}{ENZO_BIN} sim.enzo"
        t0 = time.perf_counter()
        proc = subprocess.run(
            ["bash", "-c", cmd],
            cwd=workdir,
            env=make_env(mode, threads),
            capture_output=True,
            text=True,
            timeout=300,
        )
        t_total = time.perf_counter() - t0
        out = proc.stdout + "\n" + proc.stderr
        if proc.returncode != 0:
            return {"ok": False, "rc": proc.returncode, "err": out[-1200:]}

        m_wall = re.findall(
            r"Time\s*=\s*([0-9.eE+-]+)\s+CycleNumber\s*=\s*(\d+)\s+Wallclock\s*=\s*([0-9.eE+-]+)",
            out,
        )
        sim_time = float(m_wall[-1][0]) if m_wall else math.nan
        cycles = int(m_wall[-1][1]) if m_wall else 0
        wall = float(m_wall[-1][2]) if m_wall else t_total
        fallbacks = len(re.findall(r"fallback|Fallback|FALLBACK", out))

        fields = {}
        if read_fields and nx > 0 and ny > 0:
            dds = sorted(glob.glob(os.path.join(workdir, "DD*")))
            if dds:
                fields = read_level0_2d(dds[-1], read_fields, nx, ny)
        return {
            "ok": True,
            "time": sim_time,
            "cycles": cycles,
            "wall": wall,
            "total": t_total,
            "fallbacks": fallbacks,
            "fields": fields,
        }
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def noh2d_l1(rho, t, nx, ny):
    dx = 1.0 / nx
    dy = 1.0 / ny
    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dy
    X, Y = np.meshgrid(x, y)
    r = np.sqrt(X * X + Y * Y)
    rs = t / 3.0
    exact = np.where(r < rs, 16.0, 1.0 + t / r)
    return float(np.mean(np.abs(rho - exact)))


def max_rel_diff(a, b):
    denom = np.maximum(np.maximum(np.abs(a), np.abs(b)), 1.0)
    return float(np.max(np.abs(a - b) / denom))


def divb_l1_max(bx, by, dx):
    dbx = (np.roll(bx, -1, axis=1) - np.roll(bx, 1, axis=1)) / (2.0 * dx)
    dby = (np.roll(by, -1, axis=0) - np.roll(by, 1, axis=0)) / (2.0 * dx)
    divb = np.abs(dbx + dby)
    return float(np.mean(divb)), float(np.max(divb))


def make_noh2d_params(n, hydro, recon, riemann, stop_time=0.6, cfl=0.4):
    extra = ""
    if hydro == 3:
        extra += f"RiemannSolver = {riemann}\nReconstructionMethod = {recon}\n"
    elif hydro == 0:
        extra += "PPMDiffusionParameter = 1\nPPMFlatteningParameter = 3\nPPMSteepeningParameter = 0\n"
    return f"""ProblemType = 9
TopGridRank = 2
TopGridDimensions = {n} {n}
SelfGravity = 0
TopGridGravityBoundary = 0
LeftFaceBoundaryCondition = 1 1
RightFaceBoundaryCondition = 0 0
StopTime = {stop_time}
CycleSkipDataDump = 100000
HydroMethod = {hydro}
CourantSafetyNumber = {cfl}
Gamma = 1.6666667
DualEnergyFormalism = 0
NohProblemFullBox = 0
{extra}
"""


def make_sedov2d_params(n, hydro, recon, riemann, stop_time=0.05, cfl=0.4):
    extra = ""
    if hydro == 3:
        extra += f"RiemannSolver = {riemann}\nReconstructionMethod = {recon}\n"
    elif hydro == 0:
        extra += "PPMDiffusionParameter = 1\nPPMFlatteningParameter = 3\nPPMSteepeningParameter = 1\n"
    return f"""ProblemType = 7
Gamma = 1.4
TopGridRank = 2
TopGridDimensions = {n} {n}
SedovBlastEnergy = 1.0
StopTime = {stop_time}
StopCycle = 100000
CycleSkipDataDump = 100000
HydroMethod = {hydro}
CourantSafetyNumber = {cfl}
StaticHierarchy = 0
MaximumRefinementLevel = 0
tiny_number = 1.0e-7
{extra}
"""


def make_implosion2d_params(n, hydro, recon, riemann, stop_time=0.25, cfl=0.4):
    extra = ""
    if hydro == 3:
        extra += f"RiemannSolver = {riemann}\nReconstructionMethod = {recon}\n"
    elif hydro == 0:
        extra += "PPMDiffusionParameter = 1\nPPMFlatteningParameter = 3\nPPMSteepeningParameter = 0\n"
    return f"""ProblemType = 6
TopGridRank = 2
TopGridDimensions = {n} {n}
SelfGravity = 0
TopGridGravityBoundary = 0
LeftFaceBoundaryCondition = 0 0
RightFaceBoundaryCondition = 0 0
StopTime = {stop_time}
CycleSkipDataDump = 100000
HydroMethod = {hydro}
CourantSafetyNumber = {cfl}
Gamma = 1.4
DualEnergyFormalism = 0
{extra}
"""


def make_ot2d_params(n, recon, riemann, stop_time=0.48, cfl=0.4, char_proj=0, fofc=0):
    return f"""ProblemType = 103
WriteBoundary = 0
StopCycle = 20000
RiemannSolver = {riemann}
ReconstructionMethod = {recon}
HPCharacteristicProjection = {char_proj}
HPUseFOFC = {fofc}
HydroMethod = 4
CourantSafetyNumber = {cfl}
Gamma = 1.6666667
StopTime = {stop_time}
CycleSkipDataDump = 100000
TopGridRank = 2
TopGridDimensions = {n} {n}
RightFaceBoundaryCondition = 3 3 3
LeftFaceBoundaryCondition = 3 3 3
"""


def make_rotor2d_params(n, recon, riemann, stop_time=0.15, max_level=1):
    return f"""ProblemType = 201
MHD2DProblemType = 1
TopGridRank = 2
TopGridDimensions = {n} {n}
SelfGravity = 0
TopGridGravityBoundary = 0
LeftFaceBoundaryCondition = 3 3 3
RightFaceBoundaryCondition = 3 3 3
StopTime = {stop_time}
CycleSkipDataDump = 100000
StaticHierarchy = 0
FluxCorrection = 1
MaximumRefinementLevel = {max_level}
RefineBy = 2
CellFlaggingMethod = 1
MinimumOverDensityForRefinement = 5.
MinimumSlopeForRefinement = 3.
MinimumEfficiency = 0.8
InterpolationMethod = 1
ConservativeInterpolation = 1
NumberOfBufferZones = 1
Gamma = 1.4
Mu = 1
HydroMethod = 4
CourantSafetyNumber = 0.3
Theta_Limiter = 1.5
RiemannSolver = {riemann}
ReconstructionMethod = {recon}
DualEnergyFormalism = 0
SmallRho = 1e-4
SmallP = 1e-10
SmallT = 5
EOSType = 0
UsePhysicalUnit = 0
RefineAtStart = {1 if max_level > 0 else 0}
"""


def bench_hydro():
    print("=" * 108)
    print("2D HYDRO BENCHMARKS — Intel Iris Xe GPU vs CPU (FP32, icpx 2026.0, Optimized GPU Kernels)")
    print("=" * 108)
    # Exact enum IDs from typedefs.h: PLM=0, PPM=1, WENO3=3, WENO5=4, PPM5=8; HLLC=4
    methods = [
        ("PPM_DE",   0, 0, 0),
        ("RK_PLM",   3, 0, 4),
        ("RK_PPM",   3, 1, 4),
        ("RK_WENO3", 3, 3, 4),
        ("RK_WENO5", 3, 4, 4),
        ("RK_PPM5",  3, 8, 4),
    ]

    for n, stop_t in [(100, 0.6), (200, 0.6), (512, 0.1)]:
        print(f"\n--- NohProblem2D {n}x{n} (StopTime={stop_t}) ---")
        print(f"{'Method':<10} {'Cyc':>5} {'CPU1T(s)':>9} {'CPU2T(s)':>9} {'GPU(s)':>9} "
              f"{'GPU/1T':>7} {'GPU/2T':>7} {'GPU Mcel/s':>11} {'L1(CPU)':>9} {'L1(GPU)':>9} {'CPU-GPU':>9}")
        for name, hydro, recon, riem in methods:
            p = make_noh2d_params(n, hydro, recon, riem, stop_time=stop_t)
            r1 = run_enzo(p, mode="cpu", threads=1, pin_cores="0", read_fields=["Density"], nx=n, ny=n)
            r2 = run_enzo(p, mode="cpu", threads=2, pin_cores="0,2")
            rg = run_enzo(p, mode="gpu", threads=2, read_fields=["Density"], nx=n, ny=n)
            if not (r1["ok"] and r2["ok"] and rg["ok"]):
                print(f"{name:<10} FAILED: r1={r1['ok']} r2={r2['ok']} rg={rg['ok']}")
                continue
            rho_c = r1["fields"].get("Density")
            rho_g = rg["fields"].get("Density")
            l1_c = noh2d_l1(rho_c, r1["time"], n, n) if rho_c is not None else math.nan
            l1_g = noh2d_l1(rho_g, rg["time"], n, n) if rho_g is not None else math.nan
            diff = max_rel_diff(rho_c, rho_g) if (rho_c is not None and rho_g is not None) else math.nan
            mcells = (n * n * rg["cycles"]) / max(rg["wall"], 1e-9) / 1e6
            print(f"{name:<10} {rg['cycles']:>5d} {r1['wall']:>9.3f} {r2['wall']:>9.3f} {rg['wall']:>9.3f} "
                  f"{r1['wall']/rg['wall']:>6.2f}x {r2['wall']/rg['wall']:>6.2f}x {mcells:>11.2f} "
                  f"{l1_c:>9.4f} {l1_g:>9.4f} {diff:>9.2e}")

    for prob_name, maker, n, st in [
        ("Sedov2D", make_sedov2d_params, 256, 0.05),
        ("Implosion2D", make_implosion2d_params, 256, 0.25),
    ]:
        print(f"\n--- {prob_name} {n}x{n} (StopTime={st}) ---")
        print(f"{'Method':<10} {'Cyc':>5} {'CPU1T(s)':>9} {'CPU2T(s)':>9} {'GPU(s)':>9} "
              f"{'GPU/1T':>7} {'GPU/2T':>7} {'GPU Mcel/s':>11} {'CPU-GPU':>9}")
        for name, hydro, recon, riem in methods:
            p = maker(n, hydro, recon, riem, stop_time=st)
            r1 = run_enzo(p, mode="cpu", threads=1, pin_cores="0", read_fields=["Density"], nx=n, ny=n)
            r2 = run_enzo(p, mode="cpu", threads=2, pin_cores="0,2")
            rg = run_enzo(p, mode="gpu", threads=2, read_fields=["Density"], nx=n, ny=n)
            if not (r1["ok"] and r2["ok"] and rg["ok"]):
                print(f"{name:<10} FAILED: r1={r1['ok']} r2={r2['ok']} rg={rg['ok']}")
                continue
            diff = max_rel_diff(r1["fields"]["Density"], rg["fields"]["Density"])
            mcells = (n * n * rg["cycles"]) / max(rg["wall"], 1e-9) / 1e6
            print(f"{name:<10} {rg['cycles']:>5d} {r1['wall']:>9.3f} {r2['wall']:>9.3f} {rg['wall']:>9.3f} "
                  f"{r1['wall']/rg['wall']:>6.2f}x {r2['wall']/rg['wall']:>6.2f}x {mcells:>11.2f} {diff:>9.2e}")


def bench_mhd():
    print("=" * 118)
    print("2D MHD BENCHMARKS — Intel Iris Xe GPU vs CPU (FP32, icpx 2026.0, Register-Optimized GPU MHD Kernels)")
    print("=" * 118)
    ot_cases_256 = [
        ("PLM+HLL",      0, 1, 0, 0, 0.4),
        ("PPM+HLL",      1, 1, 0, 0, 0.4),
        ("WENO3+HLL",    3, 1, 0, 0, 0.4),
        ("WENO5+HLL",    4, 1, 0, 0, 0.4),
        ("PPM5+HLL",     8, 1, 0, 0, 0.4),
        ("PLM+HLLD",     0, 6, 0, 0, 0.4),
        ("PPM+HLLD",     1, 6, 0, 0, 0.4),
        ("WENO5+HLLD",   4, 6, 0, 0, 0.4),
    ]
    ot_cases_512 = [
        ("PLM+HLL",      0, 1, 0, 0, 0.4),
        ("PLM+HLLD",     0, 6, 0, 0, 0.4),
        ("PPM+HLLD",     1, 6, 0, 0, 0.4),
        ("WENO3+HLLD",   3, 6, 0, 0, 0.4),
        ("WENO5+HLLD",   4, 6, 0, 0, 0.4),
        ("PPM5+HLLD",    8, 6, 0, 0, 0.4),
    ]
    for n, stop_t, cases in [(256, 0.48, ot_cases_256), (512, 0.15, ot_cases_512)]:
        print(f"\n--- MHDDednerOrszagTang {n}x{n} (StopTime={stop_t}) ---")
        print(f"{'Method':<12} {'Cyc':>5} {'CPU1T(s)':>9} {'CPU2T(s)':>9} {'GPU(s)':>9} "
              f"{'GPU/1T':>7} {'GPU/2T':>7} {'GPU Mcel/s':>11} {'rho diff':>9} {'B diff':>9} {'<|divB|>':>9}")
        for name, recon, riem, cp, fofc, cfl in cases:
            p = make_ot2d_params(n, recon, riem, stop_time=stop_t, cfl=cfl, char_proj=cp, fofc=fofc)
            flds = ["Density", "Bx", "By"]
            r1 = run_enzo(p, mode="cpu", threads=1, pin_cores="0", read_fields=flds, nx=n, ny=n)
            r2 = run_enzo(p, mode="cpu", threads=2, pin_cores="0,2")
            rg = run_enzo(p, mode="gpu", threads=2, read_fields=flds, nx=n, ny=n)
            if not (r1["ok"] and r2["ok"] and rg["ok"]):
                print(f"{name:<12} FAILED: r1={r1['ok']} r2={r2['ok']} rg={rg['ok']}")
                continue
            d_rho = max_rel_diff(r1["fields"]["Density"], rg["fields"]["Density"])
            d_bx = max_rel_diff(r1["fields"]["Bx"], rg["fields"]["Bx"])
            d_by = max_rel_diff(r1["fields"]["By"], rg["fields"]["By"])
            div_l1, _ = divb_l1_max(rg["fields"]["Bx"], rg["fields"]["By"], 1.0 / n)
            mcells = (n * n * rg["cycles"]) / max(rg["wall"], 1e-9) / 1e6
            print(f"{name:<12} {rg['cycles']:>5d} {r1['wall']:>9.3f} {r2['wall']:>9.3f} {rg['wall']:>9.3f} "
                  f"{r1['wall']/rg['wall']:>6.2f}x {r2['wall']/rg['wall']:>6.2f}x {mcells:>11.2f} "
                  f"{d_rho:>9.2e} {max(d_bx, d_by):>9.2e} {div_l1:>9.2e}")

    print(f"\n--- MHD2DRotorTest 256x256 Unigrid (StopTime=0.15) ---")
    print(f"{'Method':<12} {'Cyc':>5} {'CPU1T(s)':>9} {'CPU2T(s)':>9} {'GPU(s)':>9} "
          f"{'GPU/1T':>7} {'GPU/2T':>7} {'GPU Mcel/s':>11} {'rho diff':>9} {'B diff':>9}")
    for name, recon, riem in [("PLM+HLL", 0, 1), ("PLM+HLLD", 0, 6), ("PPM+HLLD", 1, 6), ("WENO5+HLLD", 4, 6)]:
        p = make_rotor2d_params(256, recon, riem, stop_time=0.15, max_level=0)
        flds = ["Density", "Bx", "By"]
        r1 = run_enzo(p, mode="cpu", threads=1, pin_cores="0", read_fields=flds, nx=256, ny=256)
        r2 = run_enzo(p, mode="cpu", threads=2, pin_cores="0,2")
        rg = run_enzo(p, mode="gpu", threads=2, read_fields=flds, nx=256, ny=256)
        if not (r1["ok"] and r2["ok"] and rg["ok"]):
            print(f"{name:<12} FAILED: r1={r1['ok']} r2={r2['ok']} rg={rg['ok']}")
            continue
        d_rho = max_rel_diff(r1["fields"]["Density"], rg["fields"]["Density"])
        d_b = max(max_rel_diff(r1["fields"]["Bx"], rg["fields"]["Bx"]),
                  max_rel_diff(r1["fields"]["By"], rg["fields"]["By"]))
        mcells = (256 * 256 * rg["cycles"]) / max(rg["wall"], 1e-9) / 1e6
        print(f"{name:<12} {rg['cycles']:>5d} {r1['wall']:>9.3f} {r2['wall']:>9.3f} {rg['wall']:>9.3f} "
              f"{r1['wall']/rg['wall']:>6.2f}x {r2['wall']/rg['wall']:>6.2f}x {mcells:>11.2f} {d_rho:>9.2e} {d_b:>9.2e}")

    print(f"\n--- MHD2DRotorTest 100x100 AMR L1 (StopTime=0.15) ---")
    print(f"{'Method':<12} {'Cyc':>5} {'CPU1T(s)':>9} {'CPU2T(s)':>9} {'GPU(s)':>9} "
          f"{'GPU/1T':>7} {'GPU/2T':>7} {'rho diff':>9} {'B diff':>9}")
    for name, recon, riem in [("PLM+HLL", 0, 1), ("PLM+HLLD", 0, 6), ("PPM+HLLD", 1, 6)]:
        p = make_rotor2d_params(100, recon, riem, stop_time=0.15, max_level=1)
        flds = ["Density", "Bx", "By"]
        r1 = run_enzo(p, mode="cpu", threads=1, pin_cores="0", read_fields=flds, nx=100, ny=100)
        r2 = run_enzo(p, mode="cpu", threads=2, pin_cores="0,2")
        rg = run_enzo(p, mode="gpu", threads=2, read_fields=flds, nx=100, ny=100)
        if not (r1["ok"] and r2["ok"] and rg["ok"]):
            print(f"{name:<12} FAILED: r1={r1['ok']} r2={r2['ok']} rg={rg['ok']}")
            continue
        d_rho = max_rel_diff(r1["fields"]["Density"], rg["fields"]["Density"])
        d_b = max(max_rel_diff(r1["fields"]["Bx"], rg["fields"]["Bx"]),
                  max_rel_diff(r1["fields"]["By"], rg["fields"]["By"]))
        print(f"{name:<12} {rg['cycles']:>5d} {r1['wall']:>9.3f} {r2['wall']:>9.3f} {rg['wall']:>9.3f} "
              f"{r1['wall']/rg['wall']:>6.2f}x {r2['wall']/rg['wall']:>6.2f}x {d_rho:>9.2e} {d_b:>9.2e}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--hydro", action="store_true")
    ap.add_argument("--mhd", action="store_true")
    ap.add_argument("--enzo-bin", type=str, default=None, help="Override path to enzo executable")
    ap.add_argument("--oneapi-vars", type=str, default=None, help="Override oneAPI vars.sh path")
    args = ap.parse_args()
    if args.enzo_bin:
        ENZO_BIN = args.enzo_bin
    if args.oneapi_vars:
        ONEAPI_VARS = args.oneapi_vars
    if args.hydro or (not args.hydro and not args.mhd):
        bench_hydro()
    if args.mhd or (not args.hydro and not args.mhd):
        bench_mhd()
