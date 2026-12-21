#!/usr/bin/env python3
"""Generate publication-quality diagnostic plots for Intel Iris Xe GPU offload report."""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
import bench_intel_gpu_2d as b

OUT_DIR = os.environ.get("ENZO_FIG_OUT_DIR", str(REPO_ROOT / "reports" / "figures"))
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.dpi": 220,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})


def make_fig1_kernel_optimization():
    """Before vs After portable GPU kernel optimizations on Intel Iris Xe (FP32)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Panel A: Full-simulation GPU wallclock before vs after
    labels = [
        "Noh 512²\nRK_PLM",
        "Noh 512²\nRK_PPM",
        "Implosion 256²\nRK_PLM",
        "Implosion 256²\nRK_PPM",
        "OT 512²\nPLM+HLLD (10c)",
    ]
    before = [18.79, 26.96, 13.71, 16.57, 0.674]
    after = [2.90, 6.35, 4.83, 6.03, 0.285]
    # Normalize as speedup factor (Before / After) and also annotate wallclock
    speedups = [b0 / a0 for b0, a0 in zip(before, after)]

    x = np.arange(len(labels))
    colors = ["#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#d62728"]
    bars = ax1.bar(x, speedups, width=0.58, color=colors, edgecolor="black", linewidth=0.7)
    ax1.axhline(1.0, color="gray", linestyle=":", linewidth=1.0)
    for bar, b0, a0, sp in zip(bars, before, after, speedups):
        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            sp + 0.16,
            f"{sp:.2f}×\n({b0:.2g}s→{a0:.2g}s)",
            ha="center",
            va="bottom",
            fontsize=8.2,
            fontweight="bold",
        )
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("GPU Wallclock Speedup (Before / After)")
    ax1.set_ylim(0, max(speedups) * 1.24)
    ax1.set_title("(a) End-to-End GPU Speedup from Portable Kernel Refactor")

    # Panel B: LIBOMPTARGET_PLUGIN_PROFILE kernel times (ms per call / 10 cycles)
    kernels = [
        "Hydro Face Flux\n(Noh 512², per call)",
        "MHD Face Flux\n(OT 512², per call)",
        "Subgrid Face Flux\n(Noh 512², 10 cyc)",
        "RK Source Terms\n(Noh 512², 10 cyc)",
    ]
    k_before = [32.4, 11.65, 72.4, 15.2]
    k_after = [1.63, 2.38, 0.65, 0.01]  # 0.00 ms guarded -> show 0.01 on log scale with "0.00" label
    k_after_lbl = ["1.63 ms\n(19.9×)", "2.38 ms\n(4.9×)", "0.65 ms\n(111×)", "0.00 ms\n(guarded)"]

    y = np.arange(len(kernels))
    h = 0.34
    ax2.barh(y + h / 2, k_before, height=h, label="Before optimization", color="#d95f02", edgecolor="black", linewidth=0.6)
    ax2.barh(y - h / 2, k_after, height=h, label="After portable GPU refactor", color="#1b9e77", edgecolor="black", linewidth=0.6)
    ax2.set_xscale("log")
    ax2.set_xlim(0.005, 500)
    ax2.set_ylim(-0.6, 3.85)
    ax2.set_yticks(y)
    ax2.set_yticklabels(kernels)
    ax2.invert_yaxis()
    ax2.set_xlabel("Kernel Time (ms, log scale)")
    ax2.set_title("(b) Device Kernel Breakdown (Level Zero Profile)")
    for yi, kb, ka, lbl in zip(y, k_before, k_after, k_after_lbl):
        ax2.text(kb * 1.15, yi + h / 2, f"{kb:.2g} ms", va="center", ha="left", fontsize=8.0, color="#8c3b00")
        ax2.text(max(ka, 0.012) * 1.25, yi - h / 2, lbl.replace("\n", " "), va="center", ha="left", fontsize=8.0, fontweight="bold", color="#0c5e45")
    ax2.legend(loc="lower center", ncol=2, frameon=True, fontsize=8.2)

    fig.suptitle("Intel Iris Xe (FP32) Portable GPU Kernel Optimizations", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(OUT_DIR, "fig1_gpu_kernel_optimization_speedup.png"))
    plt.close(fig)


def make_fig2_2d_hydro():
    """2D Hydro GPU speedups, throughput scaling, and Noh L1 convergence."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.8))

    methods = ["PPM_DE", "RK_PLM", "RK_PPM", "RK_WENO3", "RK_WENO5", "RK_PPM5"]
    x = np.arange(len(methods))
    w = 0.36

    # Panel A: Noh 512x512 GPU speedup vs 1T and 2T CPU (using -fp-model=precise verified numbers for PPM_DE & RK_PLM)
    # CPU1T, CPU2T, GPU from benchmark suite + precise verification
    cpu1t_512 = [30.626, 5.970, 12.241, 5.884, 6.864, 11.735]
    cpu2t_512 = [17.476, 3.277, 6.628, 3.162, 3.684, 7.835]
    gpu_512   = [3.293,  2.896, 6.353, 5.633, 5.888, 7.224]
    sp1 = [c / g for c, g in zip(cpu1t_512, gpu_512)]
    sp2 = [c / g for c, g in zip(cpu2t_512, gpu_512)]

    b1 = ax1.bar(x - w / 2, sp1, width=w, label="GPU vs CPU 1T (P-core)", color="#2b8cbe", edgecolor="black", linewidth=0.6)
    b2 = ax1.bar(x + w / 2, sp2, width=w, label="GPU vs CPU 2T (2 P-cores)", color="#7bccc4", edgecolor="black", linewidth=0.6)
    ax1.axhline(1.0, color="#c0392b", linestyle="--", linewidth=1.1, label="Parity (1.0×)")
    for bar, v in zip(b1, sp1):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 0.15, f"{v:.2f}×", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    for bar, v in zip(b2, sp2):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 0.15, f"{v:.2f}×", ha="center", va="bottom", fontsize=7.5)
    ax1.set_xticks(x)
    ax1.set_xticklabels(methods, rotation=22, ha="right")
    ax1.set_ylabel("Speedup (CPU wall / GPU wall)")
    ax1.set_ylim(0, 10.8)
    ax1.set_title("(a) Noh 2D 512²: GPU Speedup vs CPU")
    ax1.legend(loc="upper right", frameon=True)

    # Panel B: GPU Throughput (Mcell/s) vs Grid Size (100^2, 200^2, 512^2)
    grids = [100, 200, 512]
    mcells_data = {
        "PPM_DE":   [1.71, 6.52, 19.18],
        "RK_PLM":   [0.69, 3.38, 13.49],
        "RK_PPM":   [0.79, 2.78, 6.19],
        "RK_WENO3": [0.69, 2.87, 6.93],
        "RK_WENO5": [0.85, 2.77, 6.59],
        "RK_PPM5":  [0.68, 2.75, 5.48],
    }
    markers = ["o", "s", "^", "D", "v", "P"]
    for (m, vals), mk in zip(mcells_data.items(), markers):
        ax2.plot(grids, vals, marker=mk, linewidth=2.0, markersize=6.5, label=m)
    ax2.set_xticks(grids)
    ax2.set_xticklabels(["100²\n(10k)", "200²\n(40k)", "512²\n(262k)"])
    ax2.set_xlabel("Grid Size (cells)")
    ax2.set_ylabel("Intel Iris Xe Throughput (Mcell/s)")
    ax2.set_title("(b) GPU Throughput Scaling with Grid Size")
    ax2.legend(loc="upper left", frameon=True)

    # Panel C: Noh 2D L1 Density Error (CPU vs GPU) across resolutions (log-log)
    # Note: StopTime=0.6 for 100^2 and 200^2; StopTime=0.1 for 512^2 -> compare CPU vs GPU bars at 200^2 & 512^2
    l1_200_cpu = [0.0138, 0.0203, 0.0156, 0.0182, 0.0144, 0.0170]
    l1_200_gpu = [0.0138, 0.0210, 0.0153, 0.0176, 0.0226, 0.0162]
    l1_512_cpu = [0.00094, 0.00130, 0.00100, 0.00090, 0.00060, 0.00100]
    l1_512_gpu = [0.00090, 0.00129, 0.00100, 0.00090, 0.00060, 0.00110]

    ax3.plot(x, l1_200_cpu, "o-", color="#1f77b4", linewidth=1.8, label="200² (t=0.6) CPU")
    ax3.plot(x, l1_200_gpu, "s--", color="#ff7f0e", linewidth=1.8, label="200² (t=0.6) GPU")
    ax3.plot(x, l1_512_cpu, "^-", color="#2ca02c", linewidth=1.8, label="512² (t=0.1) CPU (-fp-model=precise)")
    ax3.plot(x, l1_512_gpu, "v--", color="#d62728", linewidth=1.8, label="512² (t=0.1) GPU")
    ax3.set_yscale("log")
    ax3.set_xticks(x)
    ax3.set_xticklabels(methods, rotation=22, ha="right")
    ax3.set_ylabel("Density L1 Error vs Exact Solution")
    ax3.set_title("(c) Noh 2D Accuracy: CPU vs GPU Parity")
    ax3.legend(loc="center right", frameon=True, fontsize=7.8)

    fig.suptitle("2D Hydrodynamics Benchmarks on Intel Iris Xe GPU vs CPU (FP32, icpx 2026.0)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(OUT_DIR, "fig2_2d_hydro_perf_and_accuracy.png"))
    plt.close(fig)


def make_fig3_2d_mhd():
    """2D MHD GPU speedups, throughput, and GLM-HLLD B_n* fix comparison."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0))

    # Panel A: Speedups across 512^2 Orszag-Tang & 256^2 Rotor Unigrid + 100^2 Rotor AMR L1
    cases = [
        "OT 512²\nPLM+HLL",
        "OT 512²\nPLM+HLLD*",
        "OT 512²\nWENO3+HLLD",
        "OT 512²\nWENO5+HLLD",
        "OT 512²\nPPM5+HLLD",
        "Rotor 256²\nPLM+HLLD",
        "Rotor 256²\nPPM+HLLD",
        "Rotor 100²\nAMR PPM+HLLD",
    ]
    # OT 512 PLM+HLLD uses post -fp-model=precise verified GPU 10.814s (vs 48.286s 1T / 26.987s 2T)
    sp_1t = [2.32, 48.286 / 10.814, 3.19, 3.30, 4.18, 2.57, 3.11, 1.71]
    sp_2t = [1.17, 26.987 / 10.814, 1.61, 1.60, 2.15, 1.50, 1.45, 1.21]

    x = np.arange(len(cases))
    w = 0.36
    b1 = ax1.bar(x - w / 2, sp_1t, width=w, label="GPU vs CPU 1T (P-core)", color="#2c7fb8", edgecolor="black", linewidth=0.6)
    b2 = ax1.bar(x + w / 2, sp_2t, width=w, label="GPU vs CPU 2T (2 P-cores)", color="#41b6c4", edgecolor="black", linewidth=0.6)
    ax1.axhline(1.0, color="#c0392b", linestyle="--", linewidth=1.1, label="Parity (1.0×)")
    for bar, v in zip(b1, sp_1t):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 0.08, f"{v:.2f}×", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    for bar, v in zip(b2, sp_2t):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 0.08, f"{v:.2f}×", ha="center", va="bottom", fontsize=7.2)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cases, rotation=24, ha="right", fontsize=8.3)
    ax1.set_ylabel("Speedup (CPU wall / GPU wall)")
    ax1.set_ylim(0, 5.2)
    ax1.set_title("(a) 2D MHD Speedup on Intel Iris Xe (FP32)")
    ax1.legend(loc="upper right", frameon=True)

    # Panel B: GPU Throughput (Mcell/s) comparing 256^2 vs 512^2 Orszag-Tang & Rotor + GLM B_n* inset
    mhd_methods = ["PLM+HLL", "PLM+HLLD", "WENO3", "WENO5", "PPM5"]
    t_256 = [5.20, 5.13, 4.40, 3.80, 4.40]
    t_512 = [9.61, 11.18, 7.20, 6.84, 7.03]
    xm = np.arange(len(mhd_methods))
    w2 = 0.35
    r1 = ax2.bar(xm - w2 / 2, t_256, width=w2, label="Orszag-Tang 256² (65k cells)", color="#a6bddb", edgecolor="black", linewidth=0.6)
    r2 = ax2.bar(xm + w2 / 2, t_512, width=w2, label="Orszag-Tang 512² (262k cells)", color="#0570b0", edgecolor="black", linewidth=0.6)
    for bar, v in zip(r1, t_256):
        ax2.text(bar.get_x() + bar.get_width() / 2, v + 0.18, f"{v:.1f}", ha="center", va="bottom", fontsize=8.0)
    for bar, v in zip(r2, t_512):
        ax2.text(bar.get_x() + bar.get_width() / 2, v + 0.18, f"{v:.1f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax2.set_xticks(xm)
    ax2.set_xticklabels(["PLM+HLL", "PLM+HLLD", "WENO3\n(HLL/HLLD)", "WENO5\n(HLLD)", "PPM5\n(HLL/HLLD)"])
    ax2.set_ylabel("GPU Throughput (Mcell/s)")
    ax2.set_ylim(0, 15.8)
    ax2.set_title("(b) Orszag-Tang GPU Throughput Scaling (256² → 512²)")
    ax2.legend(loc="upper left", frameon=True)

    # Annotate GLM B_n* fix box cleanly above bars on upper right
    ax2.text(
        0.98, 0.97,
        "GLM-HLLD $B_n^*$ Fix (Mignone & Tzeferacos 2010):\n"
        "• OT 128² FP64: 779 → 393 cyc ($\\rho_{\\min}$: 0.0026 → 0.0955)\n"
        "• OT 512² FP32: Crash → 461 cyc (matches HLL exactly)\n"
        "• CPU vs GPU parity: $\\Delta\\rho = 3.4\\times10^{-5}$, $\\Delta B = 9.0\\times10^{-5}$",
        transform=ax2.transAxes,
        ha="right",
        va="top",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#f7fcf0", edgecolor="#2b8cbe", alpha=0.96),
    )

    fig.suptitle("2D MHD Benchmarks (Dedner GLM + HLL/HLLD) on Intel Iris Xe GPU (FP32)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(OUT_DIR, "fig3_2d_mhd_perf_and_hlld_fix.png"))
    plt.close(fig)


def make_fig4_solution_snapshots():
    """Run quick live CPU+GPU snapshots and plot 2D Hydro & 2D MHD physical diagnostics."""
    print("Running live Intel FP32 GPU & CPU snapshots for Figure 4...")
    # 1. Noh 2D 256^2 (StopTime=0.6) — PPM_DE GPU, RK_PLM GPU, RK_WENO5 GPU + RK_WENO5 CPU
    n_noh = 256
    t_noh = 0.6
    r_noh_ppm_g  = b.run_enzo(b.make_noh2d_params(n_noh, 0, 0, 0, stop_time=t_noh), mode="gpu", threads=2, read_fields=["Density"], nx=n_noh, ny=n_noh)
    r_noh_plm_g  = b.run_enzo(b.make_noh2d_params(n_noh, 3, 0, 4, stop_time=t_noh), mode="gpu", threads=2, read_fields=["Density"], nx=n_noh, ny=n_noh)
    r_noh_w5_g   = b.run_enzo(b.make_noh2d_params(n_noh, 3, 4, 4, stop_time=t_noh), mode="gpu", threads=2, read_fields=["Density"], nx=n_noh, ny=n_noh)
    r_noh_ppm_c  = b.run_enzo(b.make_noh2d_params(n_noh, 0, 0, 0, stop_time=t_noh), mode="cpu", threads=2, pin_cores="0,2", read_fields=["Density"], nx=n_noh, ny=n_noh)

    # 2. Orszag-Tang 256^2 (StopTime=0.48) — PLM+HLLD CPU & GPU
    n_ot = 256
    p_ot = b.make_ot2d_params(n_ot, 0, 6, stop_time=0.48, cfl=0.4, char_proj=0, fofc=0)
    r_ot_g = b.run_enzo(p_ot, mode="gpu", threads=2, read_fields=["Density", "Bx", "By"], nx=n_ot, ny=n_ot)
    r_ot_c = b.run_enzo(p_ot, mode="cpu", threads=2, pin_cores="0,2", read_fields=["Density", "Bx", "By"], nx=n_ot, ny=n_ot)

    # 3. MHD Rotor 256^2 Unigrid (StopTime=0.15) — PLM+HLLD CPU & GPU
    n_rot = 256
    p_rot = b.make_rotor2d_params(n_rot, 0, 6, stop_time=0.15, max_level=0)
    r_rot_g = b.run_enzo(p_rot, mode="gpu", threads=2, read_fields=["Density", "Bx", "By"], nx=n_rot, ny=n_rot)
    r_rot_c = b.run_enzo(p_rot, mode="cpu", threads=2, pin_cores="0,2", read_fields=["Density", "Bx", "By"], nx=n_rot, ny=n_rot)

    fig = plt.figure(figsize=(16.5, 9.4))
    gs = GridSpec(2, 3, figure=fig, wspace=0.38, hspace=0.34)

    # (a) Noh 2D 256^2 Density map (GPU PPM_DE)
    ax1 = fig.add_subplot(gs[0, 0])
    rho_noh_g = r_noh_ppm_g["fields"]["Density"]
    rho_noh_c = r_noh_ppm_c["fields"]["Density"]
    im1 = ax1.imshow(rho_noh_g, origin="lower", extent=[0, 1, 0, 1], cmap="inferno", vmin=1.0, vmax=16.5)
    theta = np.linspace(0, np.pi / 2, 120)
    rs = r_noh_ppm_g["time"] / 3.0
    ax1.plot(rs * np.cos(theta), rs * np.sin(theta), "c--", linewidth=1.2, label=f"Exact shock $r_s={rs:.2f}$")
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.set_title(f"(a) Noh 2D 256² GPU Density (PPM_DE, t={r_noh_ppm_g['time']:.2f})")
    ax1.legend(loc="upper right", fontsize=8, frameon=True)
    plt.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04, label="$\\rho$")

    # (b) Noh 2D Radial Profile: Exact vs GPU PPM_DE, RK_PLM, RK_WENO5
    ax2 = fig.add_subplot(gs[0, 1])
    dx = 1.0 / n_noh
    xs = (np.arange(n_noh) + 0.5) * dx
    X, Y = np.meshgrid(xs, xs)
    R = np.sqrt(X * X + Y * Y)
    rbins = np.linspace(0.0, 0.55, 90)
    rc = 0.5 * (rbins[:-1] + rbins[1:])
    def radial_mean(arr):
        idx = np.digitize(R.ravel(), rbins) - 1
        vals = np.full(len(rc), np.nan)
        flat = arr.ravel()
        for k in range(len(rc)):
            m = (idx == k)
            if np.any(m):
                vals[k] = np.mean(flat[m])
        return vals
    r_exact = np.linspace(0.004, 0.55, 500)
    rho_ex = np.where(r_exact < rs, 16.0, 1.0 + r_noh_ppm_g["time"] / r_exact)
    ax2.plot(r_exact, rho_ex, "k-", linewidth=2.0, label="Exact solution")
    ax2.plot(rc, radial_mean(rho_noh_g), "o", markersize=3.2, color="#d62728", alpha=0.85,
             label=f"GPU PPM_DE ($L_1$={b.noh2d_l1(rho_noh_g, r_noh_ppm_g['time'], n_noh, n_noh):.4f})")
    ax2.plot(rc, radial_mean(r_noh_plm_g["fields"]["Density"]), "s", markersize=2.8, color="#1f77b4", alpha=0.8,
             label=f"GPU RK_PLM ($L_1$={b.noh2d_l1(r_noh_plm_g['fields']['Density'], r_noh_plm_g['time'], n_noh, n_noh):.4f})")
    ax2.plot(rc, radial_mean(r_noh_w5_g["fields"]["Density"]), "^", markersize=2.8, color="#2ca02c", alpha=0.8,
             label=f"GPU RK_WENO5 ($L_1$={b.noh2d_l1(r_noh_w5_g['fields']['Density'], r_noh_w5_g['time'], n_noh, n_noh):.4f})")
    ax2.set_xlim(0.0, 0.50)
    ax2.set_ylim(0.5, 17.5)
    ax2.set_xlabel("Radius $r$")
    ax2.set_ylabel("Azimuthally Averaged Density $\\rho(r)$")
    ax2.set_title("(b) Noh 2D Radial Profile on Intel Iris Xe")
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True)

    # (c) Noh 2D CPU vs GPU pointwise relative diff map (PPM_DE under -fp-model=precise)
    ax3 = fig.add_subplot(gs[0, 2])
    rel_noh = np.abs(rho_noh_g - rho_noh_c) / np.maximum(np.maximum(np.abs(rho_noh_g), np.abs(rho_noh_c)), 1.0)
    im3 = ax3.imshow(np.log10(np.maximum(rel_noh, 1e-8)), origin="lower", extent=[0, 1, 0, 1], cmap="viridis", vmin=-7.5, vmax=-2.0)
    ax3.set_xlabel("x")
    ax3.set_ylabel("y")
    ax3.set_title(f"(c) Noh 2D $\\log_{{10}}|\\Delta\\rho/\\rho|$ GPU vs CPU\n(max={rel_noh.max():.2e}, mean={rel_noh.mean():.2e})")
    plt.colorbar(im3, ax=ax3, fraction=0.046, pad=0.04, label="$\\log_{10}$ rel diff")

    # (d) Orszag-Tang 256^2 Density + Magnetic Field Streamlines (GPU PLM+HLLD)
    ax4 = fig.add_subplot(gs[1, 0])
    ot_rho_g = r_ot_g["fields"]["Density"]
    ot_bx_g  = r_ot_g["fields"]["Bx"]
    ot_by_g  = r_ot_g["fields"]["By"]
    im4 = ax4.imshow(ot_rho_g, origin="lower", extent=[0, 1, 0, 1], cmap="plasma")
    xo = np.linspace(0.5 / n_ot, 1 - 0.5 / n_ot, n_ot)
    ax4.streamplot(xo, xo, ot_bx_g, ot_by_g, color="white", density=1.1, linewidth=0.55, arrowsize=0.6)
    ax4.set_xlabel("x")
    ax4.set_ylabel("y")
    div_l1, _ = b.divb_l1_max(ot_bx_g, ot_by_g, 1.0 / n_ot)
    ax4.set_title(f"(d) Orszag-Tang 256² GPU (PLM+HLLD, t=0.48)\n($\\langle|\\nabla\\cdot B|\\rangle$={div_l1:.3f})")
    plt.colorbar(im4, ax=ax4, fraction=0.046, pad=0.04, label="$\\rho$")

    # (e) Orszag-Tang 1D slice at y=0.3125 comparing CPU vs GPU Density and |B|
    ax5 = fig.add_subplot(gs[1, 1])
    iy = int(round(0.3125 * n_ot))
    ot_rho_c = r_ot_c["fields"]["Density"]
    ot_bmag_g = np.sqrt(ot_bx_g**2 + ot_by_g**2)
    ot_bmag_c = np.sqrt(r_ot_c["fields"]["Bx"]**2 + r_ot_c["fields"]["By"]**2)
    ax5.plot(xo, ot_rho_c[iy, :], "k-", linewidth=2.0, label="CPU $\\rho$")
    ax5.plot(xo, ot_rho_g[iy, :], "r--", linewidth=1.6, label="GPU $\\rho$")
    ax5.plot(xo, ot_bmag_c[iy, :], "-", color="#1f77b4", linewidth=1.8, label="CPU $|B|$")
    ax5.plot(xo, ot_bmag_g[iy, :], ":", color="#ff7f0e", linewidth=2.0, label="GPU $|B|$")
    d_ot = b.max_rel_diff(ot_rho_c, ot_rho_g)
    ax5.set_xlabel("x (slice at $y=0.3125$)")
    ax5.set_ylabel("Field Value")
    ax5.set_title(f"(e) Orszag-Tang CPU vs GPU Slice\n(full-grid max rel $\\Delta\\rho$={d_ot:.2e})")
    ax5.legend(loc="upper right", ncol=2, fontsize=8, frameon=True)

    # (f) MHD Rotor 256^2 Density map (GPU PLM+HLLD)
    ax6 = fig.add_subplot(gs[1, 2])
    rot_rho_g = r_rot_g["fields"]["Density"]
    rot_rho_c = r_rot_c["fields"]["Density"]
    d_rot = b.max_rel_diff(rot_rho_c, rot_rho_g)
    im6 = ax6.imshow(rot_rho_g, origin="lower", extent=[0, 1, 0, 1], cmap="magma")
    ax6.set_xlabel("x")
    ax6.set_ylabel("y")
    ax6.set_title(f"(f) MHD Rotor 256² GPU (PLM+HLLD, t=0.15)\n(CPU vs GPU max rel $\\Delta\\rho$={d_rot:.2e})")
    plt.colorbar(im6, ax=ax6, fraction=0.046, pad=0.04, label="$\\rho$")

    fig.suptitle("2D Hydrodynamics & MHD Physical Diagnostics: Intel Iris Xe GPU vs CPU (FP32)", fontsize=13.0, fontweight="bold")
    fig.savefig(os.path.join(OUT_DIR, "fig4_2d_solution_snapshots_cpu_vs_gpu.png"), bbox_inches="tight")
    plt.close(fig)
    print("All 4 figures saved to", OUT_DIR)


if __name__ == "__main__":
    make_fig1_kernel_optimization()
    make_fig2_2d_hydro()
    make_fig3_2d_mhd()
    make_fig4_solution_snapshots()
