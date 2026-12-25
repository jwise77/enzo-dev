#!/usr/bin/env python3
"""Build, append, cross-validate, and export Enzo 4.0 LoadBalancing=5 Kalman warm-start database.

Usage examples:
  # Bootstrap from the 2026-12-24 Granite Rapids telemetry bundle + emit C++ built-in table + CV:
  python3 scripts/build_kalman_warmstart_db.py \
      --bootstrap-20261224 \
      --output input/lb5_kalman_warmstart_db.csv \
      --emit-cpp-inc src/enzo/lb/EnzoKalmanWarmStartBuiltin.inc \
      --validate

  # Append a new run's ENZO_LB5_DIAG_DIR telemetry directory to an existing database:
  python3 scripts/build_kalman_warmstart_db.py \
      --db input/lb5_kalman_warmstart_db.csv \
      --ingest /path/to/lb5_data \
      --run-id rd0041_h200_8x4 \
      --sim RD0041 --arch nvidia_h200 \
      --P 8 --T 4 --ranks-per-numa 4 --gpu 1 \
      --hydro-method 0 --baryon-fields 25 --precision 32 \
      --output input/lb5_kalman_warmstart_db.csv \
      --emit-cpp-inc src/enzo/lb/EnzoKalmanWarmStartBuiltin.inc \
      --validate
"""

import argparse
import glob
import json
import math
import os
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

SCHEMA_COLUMNS = [
    "run_id",
    "sim_name",
    "arch",
    "source",
    "level",
    "updates",
    "gpu_active",
    "num_ranks",
    "threads_per_rank",
    "ranks_per_numa",
    "hydro_method",
    "dual_energy",
    "self_gravity",
    "radiative_cooling",
    "multispecies",
    "metal_cooling",
    "radiative_transfer",
    "num_baryon_fields",
    "precision_bits",
    "num_grids",
    "grids_per_active_rank",
    "mean_pad_cells",
    "mean_act_cells",
    "pad_act_ratio",
    "particles_per_grid",
    "stars_per_grid",
    "theta_0_sec",
    "theta_cell_sec",
    "theta_part_sec",
    "theta_ap_sec",
    "f_cool",
    "theta_bar_sec",
]


def effective_thread_speedup(threads: float, gpr_active: float, mean_pad_cells: float,
                             gpu_active: int) -> float:
    """Smooth effective intra-rank concurrency T_eff matching Enzo's outer/inner OpenMP loops."""
    if gpu_active != 0:
        return 1.0
    t_val = max(1.0, float(threads))
    g_val = max(1.0, float(gpr_active))
    if mean_pad_cells >= 16384.0:
        g_val = max(g_val, 0.65 * t_val)
    if g_val <= 1.05 and mean_pad_cells < 16384.0:
        return 1.0
    sched = (g_val * t_val) / (g_val + 0.85 * max(0.0, t_val - 1.0))
    bw_eff = 1.0 / (1.0 + 0.045 * max(0.0, t_val - 1.0))
    return max(1.0, sched * bw_eff)


def active_work_factor(pad_act_ratio: float) -> float:
    """Accounts for active-cell-scaled phases (cooling/chemistry) vs padded-cell stencils."""
    act_frac = max(0.10, min(1.0, 1.0 / max(1.0, float(pad_act_ratio))))
    return 0.55 + 0.45 * act_frac


def extract_run_records(diag_dir: str, meta: Dict) -> List[Dict]:
    """Extract calibrated and coarse wall-clock level profiles from an ENZO_LB5_DIAG_DIR."""
    kf_path = os.path.join(diag_dir, "kalman_filter_trace.csv")
    rb_path = os.path.join(diag_dir, "lb_rebalance_events.csv")
    if not os.path.isfile(kf_path) or not os.path.isfile(rb_path):
        raise FileNotFoundError(f"Missing kalman_filter_trace.csv or lb_rebalance_events.csv in {diag_dir}")

    kf = pd.read_csv(kf_path)
    rb = pd.read_csv(rb_path)
    gt_files = sorted(glob.glob(os.path.join(diag_dir, "grid_timings_rank*.csv")))
    rc_files = sorted(glob.glob(os.path.join(diag_dir, "rank_comm_rank*.csv")))
    if not gt_files or not rc_files:
        raise FileNotFoundError(f"Missing grid_timings_rank*.csv or rank_comm_rank*.csv in {diag_dir}")

    gt = pd.concat([pd.read_csv(f) for f in gt_files], ignore_index=True)
    rc = pd.concat([pd.read_csv(f) for f in rc_files], ignore_index=True)
    gt["padded_cells"] = gt["active_cells"] + gt["ghost_cells"]
    rc_piv = rc.pivot_table(index="level", columns="category", values="total_sec",
                            aggfunc="sum", fill_value=0.0)

    P = int(meta["num_ranks"])
    T = int(meta["threads_per_rank"])
    gpu_active = int(meta["gpu_active"])

    rows = []
    for lvl in sorted(kf["level"].unique()):
        g_kf = kf[kf["level"] == lvl].sort_values("update_idx")
        g_gt = gt[gt["level"] == lvl]
        g_rb = rb[rb["level"] == lvl]
        if len(g_gt) == 0:
            continue

        act_mean = float(g_gt["active_cells"].mean())
        pad_mean = float(g_gt["padded_cells"].mean())
        part_pg = float(g_gt["num_particles"].mean())
        star_pg = float(g_gt["num_stars"].mean())
        th_sum = float(g_gt["actual_hydro_s"].sum())
        tc_sum = float(g_gt["actual_cool_s"].sum())
        tp_sum = float(g_gt["actual_pot_s"].sum())
        f_cool = float(np.clip(tc_sum / max(1e-9, th_sum + tc_sum + tp_sum), 0.05, 0.85))

        calibrated = (int(g_kf["calibrated"].max()) > 0) and (len(g_kf) >= 2)
        if calibrated:
            tail = g_kf.iloc[len(g_kf) // 2:]
            n_grids = float(tail["tot_grids"].median())
            n_bar = float(tail["n_bar"].median())
            th0 = float(tail["theta_0_after"].median())
            thc = float(tail["theta_cell_after"].median())
            thp = float(tail["theta_part_after"].median())
            thap = float(tail["theta_ap_after"].median())
            th_bar = th0 + n_bar * thc
            source = "kalman_converged"
            n_upd = int(len(g_kf))
        else:
            if len(g_rb) == 0:
                continue
            n_grids = float(g_rb["num_grids"].mean())
            n_bar = pad_mean
            tot_pad = float(g_gt["padded_cells"].sum())
            wall_h = float(rc_piv.loc[lvl, "EL_Hydro"]) if (
                lvl in rc_piv.index and "EL_Hydro" in rc_piv.columns) else 0.0
            wall_p = float(rc_piv.loc[lvl, "PDF_Pot_local"]) if (
                lvl in rc_piv.index and "PDF_Pot_local" in rc_piv.columns) else 0.0
            gpr_raw = max(1.0, n_grids / max(1.0, float(P)))
            cool_wall = tc_sum if gpu_active else (tc_sum / min(float(T), gpr_raw))
            tot_wall = wall_h + wall_p + cool_wall
            if tot_wall <= 0.0 or tot_pad <= 0.0:
                continue
            eff_c = tot_wall / tot_pad
            th0 = 0.0
            thc = eff_c
            th_bar = n_bar * eff_c
            thp = 0.5 * eff_c
            thap = 64.0 * eff_c
            source = "wallclock_coarse"
            n_upd = 1

        active_ranks = min(float(P), max(1.0, n_grids))
        gpr_active = max(1.0, n_grids / active_ranks)
        pad_act = max(1.0, pad_mean / max(1.0, act_mean))

        row = {
            "run_id": str(meta["run_id"]),
            "sim_name": str(meta["sim_name"]),
            "arch": str(meta["arch"]),
            "source": source,
            "level": int(lvl),
            "updates": n_upd,
            "gpu_active": gpu_active,
            "num_ranks": P,
            "threads_per_rank": T,
            "ranks_per_numa": int(meta["ranks_per_numa"]),
            "hydro_method": int(meta["hydro_method"]),
            "dual_energy": int(meta["dual_energy"]),
            "self_gravity": int(meta["self_gravity"]),
            "radiative_cooling": int(meta["radiative_cooling"]),
            "multispecies": int(meta["multispecies"]),
            "metal_cooling": int(meta["metal_cooling"]),
            "radiative_transfer": int(meta["radiative_transfer"]),
            "num_baryon_fields": int(meta["num_baryon_fields"]),
            "precision_bits": int(meta["precision_bits"]),
            "num_grids": round(n_grids, 2),
            "grids_per_active_rank": round(gpr_active, 4),
            "mean_pad_cells": round(n_bar, 2),
            "mean_act_cells": round(act_mean, 2),
            "pad_act_ratio": round(pad_act, 4),
            "particles_per_grid": round(part_pg, 3),
            "stars_per_grid": round(star_pg, 4),
            "theta_0_sec": th0,
            "theta_cell_sec": thc,
            "theta_part_sec": thp,
            "theta_ap_sec": thap,
            "f_cool": round(f_cool, 4),
            "theta_bar_sec": th_bar,
        }
        rows.append(row)
    return rows


def interpolate_warmstart(db: pd.DataFrame, query: Dict, k: int = 5) -> Optional[Dict]:
    """Physics-normalized log-space k-NN IDW warm-start interpolation (mirrors C++ implementation)."""
    gpu_q = int(query["gpu_active"])
    sub = db[db["gpu_active"] == gpu_q]
    if len(sub) == 0:
        return None

    q_npad = max(1.0, float(query["mean_pad_cells"]))
    q_pa = max(1.0, float(query["pad_act_ratio"]))
    q_gpr = max(1.0, float(query["grids_per_active_rank"]))
    q_T = max(1.0, float(query["threads_per_rank"]))
    q_part = max(0.0, float(query["particles_per_grid"]))
    q_nbf = max(1.0, float(query["num_baryon_fields"]))
    q_prec = max(32.0, float(query["precision_bits"]))

    q_teff = effective_thread_speedup(q_T, q_gpr, q_npad, gpu_q)
    q_af = active_work_factor(q_pa)

    dists: List[Tuple[float, int]] = []
    for idx, r in sub.iterrows():
        d_npad = (math.log(q_npad) - math.log(max(1.0, float(r["mean_pad_cells"])))) / 0.80
        d_pa = (math.log(q_pa) - math.log(max(1.0, float(r["pad_act_ratio"])))) / 0.40
        d_gpr = (math.log(q_gpr) - math.log(max(1.0, float(r["grids_per_active_rank"])))) / 1.00
        d_T = (math.log(q_T) - math.log(max(1.0, float(r["threads_per_rank"])))) / 1.50
        d_part = (math.log1p(q_part) - math.log1p(max(0.0, float(r["particles_per_grid"])))) / 3.00
        d_phys = 0.0
        if int(query["hydro_method"]) != int(r["hydro_method"]):
            d_phys += 2.0
        if int(query["radiative_cooling"]) != int(r["radiative_cooling"]):
            d_phys += 1.5
        if int(query["self_gravity"]) != int(r["self_gravity"]):
            d_phys += 1.5
        if int(query["radiative_transfer"]) != int(r["radiative_transfer"]):
            d_phys += 0.5
        d2 = d_npad**2 + d_pa**2 + d_gpr**2 + d_T**2 + d_part**2 + d_phys**2
        dists.append((d2, idx))

    dists.sort(key=lambda x: x[0])
    top = dists[:min(k, len(dists))]
    raw_w = [1.0 / (d2 + 0.20) for d2, _ in top]
    w_sum = sum(raw_w)
    ws = [w / w_sum for w in raw_w]

    log_base_core = 0.0
    alpha0_w = 0.0
    log_pw = 0.0
    log_apw = 0.0
    fc_w = 0.0

    for w, (_, idx) in zip(ws, top):
        r = sub.loc[idx]
        r_npad = max(1.0, float(r["mean_pad_cells"]))
        r_teff = effective_thread_speedup(r["threads_per_rank"], r["grids_per_active_rank"],
                                          r_npad, gpu_q)
        r_af = active_work_factor(r["pad_act_ratio"])
        r_nbf = max(1.0, float(r["num_baryon_fields"]))
        r_prec = max(32.0, float(r["precision_bits"]))
        field_scale = (q_nbf / r_nbf) ** 0.45 * (q_prec / r_prec) ** 0.35

        th_bar_r = max(1e-18, float(r["theta_bar_sec"]))
        thc_r = max(1e-15, float(r["theta_cell_sec"]))
        base_core = (th_bar_r / r_npad) * r_teff / r_af * field_scale
        alpha0 = max(0.0, min(0.50, float(r["theta_0_sec"]) / th_bar_r))
        pw_r = max(0.1, min(15.0, float(r["theta_part_sec"]) / thc_r))
        apw_r = max(1.0, min(200.0, float(r["theta_ap_sec"]) / thc_r))

        log_base_core += w * math.log(max(1e-15, base_core))
        alpha0_w += w * alpha0
        log_pw += w * math.log(pw_r)
        log_apw += w * math.log(apw_r)
        fc_w += w * float(r["f_cool"])

    pred_eff_cell = math.exp(log_base_core) * q_af / q_teff
    pred_th_bar = pred_eff_cell * q_npad
    max_alpha0 = (2048.0 / (q_npad + 2048.0)) if gpu_q else (1024.0 / (q_npad + 1024.0))
    alpha0_c = max(0.0, min(alpha0_w, max_alpha0))
    pred_th0 = alpha0_c * pred_th_bar
    pred_thc = max(1e-11, (1.0 - alpha0_c) * pred_eff_cell)
    pred_thp = max(1e-11, min(15.0 * pred_thc, pred_thc * math.exp(log_pw)))
    pred_thap = max(pred_thp, min(200.0 * pred_thc, pred_thc * math.exp(log_apw)))
    fc_c = max(0.05, min(0.85, fc_w))

    return {
        "theta_0_sec": pred_th0,
        "theta_cell_sec": pred_thc,
        "theta_part_sec": pred_thp,
        "theta_ap_sec": pred_thap,
        "theta_bar_sec": pred_th0 + q_npad * pred_thc,
        "f_cool": fc_c,
        "min_dist": math.sqrt(top[0][0]),
    }


def emit_cpp_builtin_inc(db: pd.DataFrame, out_path: str) -> None:
    """Generate C++ constexpr table include file matching EnzoKalmanWarmStartEntry."""
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    lines = [
        "// AUTO-GENERATED by scripts/build_kalman_warmstart_db.py from",
        "// input/lb5_kalman_warmstart_db.csv -- DO NOT EDIT BY HAND.",
        "// Regenerate whenever new telemetry profiles are ingested into the database.",
        "",
    ]
    for _, r in db.iterrows():
        lines.append(
            f'    {{{int(r["gpu_active"])}, {int(r["num_ranks"])}, {int(r["threads_per_rank"])}, '
            f'{int(r["hydro_method"])}, {int(r["radiative_cooling"])}, {int(r["self_gravity"])}, '
            f'{int(r["radiative_transfer"])}, {int(r["num_baryon_fields"])}, '
            f'{int(r["precision_bits"])}, '
            f'{float(r["grids_per_active_rank"]):.4f}, {float(r["mean_pad_cells"]):.2f}, '
            f'{float(r["pad_act_ratio"]):.4f}, {float(r["particles_per_grid"]):.3f}, '
            f'{float(r["theta_0_sec"]):.6e}, {float(r["theta_cell_sec"]):.6e}, '
            f'{float(r["theta_part_sec"]):.6e}, {float(r["theta_ap_sec"]):.6e}, '
            f'{float(r["f_cool"]):.4f}}},  // {r["run_id"]} L{int(r["level"])} ({r["source"]})'
        )
    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Wrote {len(db)} C++ built-in entries to {out_path}")


def run_cross_validation(db: pd.DataFrame, save_json: Optional[str] = None) -> Dict:
    """Run LOLO, LORO, and LOSO cross-validation and compare against flat cold priors."""
    results = {}
    for subset_key, mask in [
        ("all_32", db.index == db.index),
        ("kalman_25", db["source"] == "kalman_converged"),
    ]:
        results[subset_key] = {}
        print(f"\n=== Cross-Validation ({subset_key}, N={int(mask.sum())}) ===")
        for cv_key, holdout in [
            ("LOLO", lambda d, i: d.index != i),
            ("LORO", lambda d, i: d["run_id"] != d.loc[i, "run_id"]),
            ("LOSO", lambda d, i: d["sim_name"] != d.loc[i, "sim_name"]),
        ]:
            e_ws, e_cur, e_old, fc_ws, fc_cur = [], [], [], [], []
            per_level = []
            for i in db[mask].index:
                q = db.loc[i].to_dict()
                tr = db[holdout(db, i)]
                pred = interpolate_warmstart(tr, q, k=5)
                if pred is None:
                    continue
                tb = float(q["theta_bar_sec"])
                n_pad = float(q["mean_pad_cells"])
                err_ws = abs(pred["theta_bar_sec"] - tb) / tb * 100.0
                err_cur = abs((64.0 + n_pad) * 0.60e-6 - tb) / tb * 100.0
                err_old = abs((64.0 + n_pad) * 0.10e-6 - tb) / tb * 100.0
                e_ws.append(err_ws)
                e_cur.append(err_cur)
                e_old.append(err_old)
                fc_ws.append(abs(pred["f_cool"] - float(q["f_cool"])))
                fc_cur.append(abs(0.20 - float(q["f_cool"])))
                per_level.append({
                    "run_id": q["run_id"],
                    "sim_name": q["sim_name"],
                    "level": int(q["level"]),
                    "source": q["source"],
                    "true_eff_us": tb / n_pad * 1e6,
                    "ws_eff_us": pred["theta_bar_sec"] / n_pad * 1e6,
                    "cur_eff_us": (64.0 + n_pad) * 0.60 / n_pad,
                    "err_ws_pct": err_ws,
                    "err_cur_pct": err_cur,
                    "err_old_pct": err_old,
                    "true_fc": float(q["f_cool"]),
                    "ws_fc": pred["f_cool"],
                })
            stat = {
                "n": len(e_ws),
                "old_med": float(np.median(e_old)),
                "old_mean": float(np.mean(e_old)),
                "cur_med": float(np.median(e_cur)),
                "cur_mean": float(np.mean(e_cur)),
                "cur_max": float(np.max(e_cur)),
                "ws_med": float(np.median(e_ws)),
                "ws_mean": float(np.mean(e_ws)),
                "ws_p90": float(np.quantile(e_ws, 0.90)),
                "ws_max": float(np.max(e_ws)),
                "fc_cur_mae": float(np.mean(fc_cur)),
                "fc_ws_mae": float(np.mean(fc_ws)),
                "per_level": per_level,
            }
            results[subset_key][cv_key] = stat
            print(
                f"  {cv_key:4s}: Old(0.10us) med={stat['old_med']:5.1f}% | "
                f"Curr(0.60us) med={stat['cur_med']:5.1f}% mean={stat['cur_mean']:5.1f}% max={stat['cur_max']:5.1f}% | "
                f"WarmStart med={stat['ws_med']:5.1f}% mean={stat['ws_mean']:5.1f}% p90={stat['ws_p90']:5.1f}% max={stat['ws_max']:5.1f}% | "
                f"f_cool MAE {stat['fc_cur_mae']:.3f}->{stat['fc_ws_mae']:.3f}"
            )
    if save_json:
        with open(save_json, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Saved cross-validation metrics to {save_json}")
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Build/update Enzo LB5 Kalman warm-start database.")
    ap.add_argument("--bootstrap-20261224", action="store_true",
                    help="Bootstrap from reports/kalman-data-20261224 telemetry bundle.")
    ap.add_argument("--db", default=None, help="Existing database CSV to load and extend.")
    ap.add_argument("--ingest", default=None, help="Path to an ENZO_LB5_DIAG_DIR directory to ingest.")
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--sim", default="UNKNOWN")
    ap.add_argument("--arch", default="x86_64_generic")
    ap.add_argument("--P", type=int, default=1)
    ap.add_argument("--T", type=int, default=1)
    ap.add_argument("--ranks-per-numa", type=int, default=1)
    ap.add_argument("--gpu", type=int, default=0)
    ap.add_argument("--hydro-method", type=int, default=0)
    ap.add_argument("--dual-energy", type=int, default=1)
    ap.add_argument("--self-gravity", type=int, default=1)
    ap.add_argument("--radiative-cooling", type=int, default=1)
    ap.add_argument("--multispecies", type=int, default=2)
    ap.add_argument("--metal-cooling", type=int, default=3)
    ap.add_argument("--radiative-transfer", type=int, default=1)
    ap.add_argument("--baryon-fields", type=int, default=23)
    ap.add_argument("--precision", type=int, default=32)
    ap.add_argument("--output", default="input/lb5_kalman_warmstart_db.csv")
    ap.add_argument("--emit-cpp-inc", default=None)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--cv-json", default=None)
    args = ap.parse_args()

    frames = []
    if args.db and os.path.isfile(args.db):
        frames.append(pd.read_csv(args.db))

    if args.bootstrap_20261224:
        base = "reports/kalman-data-20261224"
        bootstrap_runs = [
            (
                os.path.join(base, "dd1029_gnr192_24x8_telemetry_17608275", "lb5_data"),
                {
                    "run_id": "dd1029_gnr192_24x8", "sim_name": "DD1029", "arch": "x86_64_gnr192",
                    "gpu_active": 0, "num_ranks": 24, "threads_per_rank": 8, "ranks_per_numa": 4,
                    "hydro_method": 0, "dual_energy": 1, "self_gravity": 1,
                    "radiative_cooling": 1, "multispecies": 2, "metal_cooling": 3,
                    "radiative_transfer": 1, "num_baryon_fields": 23, "precision_bits": 32,
                },
            ),
            (
                os.path.join("reports/kalman-data-20261224-r2", "dd1029_gnr192_24x8_telemetry_17610530", "lb5_data"),
                {
                    "run_id": "dd1029_gnr192_24x8_adap", "sim_name": "DD1029", "arch": "x86_64_gnr192",
                    "gpu_active": 0, "num_ranks": 24, "threads_per_rank": 8, "ranks_per_numa": 4,
                    "hydro_method": 0, "dual_energy": 1, "self_gravity": 1,
                    "radiative_cooling": 1, "multispecies": 2, "metal_cooling": 3,
                    "radiative_transfer": 1, "num_baryon_fields": 23, "precision_bits": 32,
                },
            ),
            (
                os.path.join(base, "zoom_dd0124_gnr192_telemetry_17610528", "lb5_data_4x8"),
                {
                    "run_id": "dd0124_gnr192_4x8", "sim_name": "DD0124", "arch": "x86_64_gnr192",
                    "gpu_active": 0, "num_ranks": 4, "threads_per_rank": 8, "ranks_per_numa": 4,
                    "hydro_method": 0, "dual_energy": 1, "self_gravity": 1,
                    "radiative_cooling": 1, "multispecies": 2, "metal_cooling": 3,
                    "radiative_transfer": 1, "num_baryon_fields": 23, "precision_bits": 32,
                },
            ),
            (
                os.path.join(base, "zoom_dd0124_gnr192_telemetry_17610528", "lb5_data_8x4"),
                {
                    "run_id": "dd0124_gnr192_8x4", "sim_name": "DD0124", "arch": "x86_64_gnr192",
                    "gpu_active": 0, "num_ranks": 8, "threads_per_rank": 4, "ranks_per_numa": 8,
                    "hydro_method": 0, "dual_energy": 1, "self_gravity": 1,
                    "radiative_cooling": 1, "multispecies": 2, "metal_cooling": 3,
                    "radiative_transfer": 1, "num_baryon_fields": 23, "precision_bits": 32,
                },
            ),
        ]
        for d, m in bootstrap_runs:
            frames.append(pd.DataFrame(extract_run_records(d, m)))

    if args.ingest:
        if not args.run_id:
            raise ValueError("--run-id is required with --ingest")
        m = {
            "run_id": args.run_id, "sim_name": args.sim, "arch": args.arch,
            "gpu_active": args.gpu, "num_ranks": args.P, "threads_per_rank": args.T,
            "ranks_per_numa": args.ranks_per_numa, "hydro_method": args.hydro_method,
            "dual_energy": args.dual_energy, "self_gravity": args.self_gravity,
            "radiative_cooling": args.radiative_cooling, "multispecies": args.multispecies,
            "metal_cooling": args.metal_cooling, "radiative_transfer": args.radiative_transfer,
            "num_baryon_fields": args.baryon_fields, "precision_bits": args.precision,
        }
        frames.append(pd.DataFrame(extract_run_records(args.ingest, m)))

    if not frames:
        print("No input data specified. Pass --bootstrap-20261224, --db, or --ingest.", file=sys.stderr)
        return 1

    db = pd.concat(frames, ignore_index=True)[SCHEMA_COLUMNS]
    db = db.drop_duplicates(subset=["run_id", "level"], keep="last")
    db = db.sort_values(["gpu_active", "sim_name", "run_id", "level"]).reset_index(drop=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    db.to_csv(args.output, index=False)
    print(f"Wrote {len(db)} warm-start records to {args.output}")

    if args.emit_cpp_inc:
        emit_cpp_builtin_inc(db, args.emit_cpp_inc)

    if args.validate:
        run_cross_validation(db, save_json=args.cv_json)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
