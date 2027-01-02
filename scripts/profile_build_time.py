#!/usr/bin/env python3
"""Profile Enzo Ninja build times from .ninja_log and optional Clang -ftime-trace.

Usage examples:
  # Profile a completed Ninja build directory:
  python3 scripts/profile_build_time.py /tmp/enzo_pr0_builds/base_pch_on \
      --label base_pch_on --json-out /tmp/enzo_pr0_builds/profiles/base_pch_on.json

  # Aggregate Clang -ftime-trace JSON files:
  python3 scripts/profile_build_time.py /tmp/enzo_pr0_builds/clang_trace \
      --time-trace-dir /tmp/enzo_pr0_builds/clang_trace --top 25

  # Compare before and after JSON profiles as Markdown:
  python3 scripts/profile_build_time.py --compare \
      /tmp/enzo_pr0_builds/profiles/base_pch_on.json \
      /tmp/enzo_pr0_builds/profiles/after_pch_on.json
"""

from __future__ import annotations

import argparse
import collections
from datetime import datetime, timezone
import json
import os
import pathlib
import sys
from typing import Dict, List, Tuple


def classify_target(target: str) -> str:
    """Classify a Ninja output target into a build phase bucket."""
    t = target.replace("\\", "/")
    base = os.path.basename(t)

    if "cmake_pch" in base or base.endswith((".gch", ".pch", ".hxx.gch", ".hxx.pch")):
        return "pch"
    if "/enzo_core.dir/" in t or base == "libenzo_core.a":
        if base.endswith(".a"):
            return "link"
        return "enzo_core"
    if ("/enzo_omp_offload_objs.dir/" in t or "/enzo_omp_offload_lib.dir/" in t
            or "/enzo_graph_offload_objs.dir/" in t):
        return "offload_cxx"
    if base.endswith((".a", ".so")) or (
        base in {"enzo", "inits", "enzohop", "ring", "anyl", "P-GroupFinder"}
        or "/tests/" in t and not t.endswith((".o", ".obj"))
    ):
        return "link"
    if t.endswith((".F.o", ".f.o", ".F90.o", ".f90.o", ".mod.stamp", ".dd")):
        return "fortran"
    if any(f"/{tool}.dir/" in t or f"/src/{tool}/" in t for tool in (
        "inits", "enzohop", "ring", "anyl", "P-GroupFinder", "lcaperf_base", "jb-"
    )):
        return "tools"
    if "/tests/" in t or "/CMakeFiles/test_" in t:
        return "tests"
    if "/enzo_lib.dir/" in t or "/CMakeFiles/enzo.dir/" in t:
        if t.endswith((".F.o", ".f.o", ".F90.o", ".f90.o")):
            return "fortran"
        return "host_cxx"
    if base.startswith("auto_show_"):
        return "host_cxx"
    if t.endswith((".o", ".obj")):
        return "host_cxx"
    return "other"


def parse_ninja_log(build_dir: pathlib.Path) -> Dict:
    log_path = build_dir / ".ninja_log"
    if not log_path.is_file():
        raise FileNotFoundError(f"Missing .ninja_log at {log_path}")

    entries: Dict[str, Tuple[int, int, str]] = {}
    with log_path.open("r", encoding="utf-8", errors="replace") as f:
        header = f.readline().strip()
        if not header.startswith("# ninja log"):
            raise ValueError(f"Unexpected .ninja_log header: {header!r}")
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            try:
                start_ms = int(parts[0])
                end_ms = int(parts[1])
            except ValueError:
                continue
            target = parts[3]
            cmd_hash = parts[4]
            entries[target] = (start_ms, end_ms, cmd_hash)

    if not entries:
        return {
            "build_dir": str(build_dir),
            "steps": 0,
            "wall_s": 0.0,
            "cpu_s": 0.0,
            "parallelism": 0.0,
            "phases": {},
            "top_targets": [],
        }

    # Deduplicate commands that produced multiple outputs (keep once per cmd_hash
    # for CPU-time sum, tracking the longest interval if they differ slightly).
    min_start = min(s for s, _, _ in entries.values())
    max_end = max(e for _, e, _ in entries.values())
    wall_ms = max(1, max_end - min_start)

    by_cmd: Dict[str, Tuple[int, str]] = {}
    for target, (start_ms, end_ms, cmd_hash) in entries.items():
        dur_ms = max(0, end_ms - start_ms)
        prev = by_cmd.get(cmd_hash)
        if prev is None or dur_ms > prev[0]:
            by_cmd[cmd_hash] = (dur_ms, target)

    cpu_ms = sum(dur for dur, _ in by_cmd.values())

    phase_ms: Dict[str, int] = collections.defaultdict(int)
    phase_cnt: Dict[str, int] = collections.defaultdict(int)
    target_rows: List[Tuple[int, str, str]] = []
    for dur_ms, target in by_cmd.values():
        phase = classify_target(target)
        phase_ms[phase] += dur_ms
        phase_cnt[phase] += 1
        target_rows.append((dur_ms, phase, target))

    target_rows.sort(key=lambda r: r[0], reverse=True)

    phases = {
        p: {"count": phase_cnt[p], "cpu_s": round(ms / 1000.0, 3)}
        for p, ms in sorted(phase_ms.items(), key=lambda kv: kv[1], reverse=True)
    }

    return {
        "build_dir": str(build_dir),
        "steps": len(by_cmd),
        "wall_s": round(wall_ms / 1000.0, 3),
        "cpu_s": round(cpu_ms / 1000.0, 3),
        "parallelism": round(cpu_ms / wall_ms, 2),
        "phases": phases,
        "top_targets": [
            {"target": t, "phase": p, "duration_s": round(d / 1000.0, 3)}
            for d, p, t in target_rows
        ],
    }


def parse_time_traces(trace_dir: pathlib.Path, top_n: int) -> Dict:
    """Aggregate Clang -ftime-trace JSON events across all *.json files in trace_dir."""
    header_us: Dict[str, float] = collections.defaultdict(float)
    header_cnt: Dict[str, int] = collections.defaultdict(int)
    category_us: Dict[str, float] = collections.defaultdict(float)
    n_files = 0

    for path in sorted(trace_dir.rglob("*.json")):
        if not path.is_file():
            continue
        try:
            with path.open("r", encoding="utf-8", errors="replace") as f:
                data = json.load(f)
        except (OSError, ValueError):
            continue
        events = data.get("traceEvents")
        if not isinstance(events, list):
            continue
        n_files += 1
        for ev in events:
            if not isinstance(ev, dict):
                continue
            name = ev.get("name", "")
            dur = float(ev.get("dur", 0.0))
            if name.startswith("Total "):
                category_us[name] += dur
            elif name == "Source":
                args = ev.get("args") or {}
                detail = args.get("detail", "")
                if detail:
                    header_us[detail] += dur
                    header_cnt[detail] += 1

    top_headers = sorted(header_us.items(), key=lambda kv: kv[1], reverse=True)[:top_n]
    totals = sorted(category_us.items(), key=lambda kv: kv[1], reverse=True)[:top_n]
    return {
        "trace_dir": str(trace_dir),
        "files_parsed": n_files,
        "top_totals": [{"name": k, "total_s": round(v / 1e6, 3)} for k, v in totals],
        "top_headers": [
            {"header": h, "total_s": round(us / 1e6, 3), "count": header_cnt[h]}
            for h, us in top_headers
        ],
    }


def print_report(profile: Dict, top_n: int) -> None:
    label = profile.get("label", profile["build_dir"])
    print(f"=== Build Profile: {label} ===")
    print(
        f"Steps: {profile['steps']} | Wall: {profile['wall_s']:.2f}s | "
        f"CPU sum: {profile['cpu_s']:.2f}s | Eff. parallelism: {profile['parallelism']:.2f}x"
    )
    if profile.get("incremental_s") is not None:
        print(f"Incremental 1-file rebuild: {profile['incremental_s']:.2f}s")
    print("\nPhase breakdown:")
    print(f"  {'Phase':<14} {'Count':>6} {'CPU (s)':>10} {'Share':>8}")
    total_cpu = max(profile["cpu_s"], 1e-9)
    for phase, info in profile["phases"].items():
        share = 100.0 * info["cpu_s"] / total_cpu
        print(f"  {phase:<14} {info['count']:>6} {info['cpu_s']:>10.2f} {share:>7.1f}%")

    print(f"\nTop {min(top_n, len(profile['top_targets']))} slowest targets:")
    for row in profile["top_targets"][:top_n]:
        print(f"  {row['duration_s']:>7.2f}s  [{row['phase']:<11}]  {row['target']}")

    tt = profile.get("time_trace")
    if tt and tt.get("files_parsed", 0) > 0:
        print(f"\nClang -ftime-trace ({tt['files_parsed']} files):")
        for item in tt["top_totals"][:10]:
            print(f"  {item['total_s']:>8.2f}s  {item['name']}")
        print(f"\nTop {min(top_n, len(tt['top_headers']))} parsed headers (cumulative):")
        for item in tt["top_headers"][:top_n]:
            print(f"  {item['total_s']:>8.2f}s ({item['count']:>4}x)  {item['header']}")


def print_compare(base_path: pathlib.Path, after_path: pathlib.Path) -> None:
    base = json.loads(base_path.read_text(encoding="utf-8"))
    after = json.loads(after_path.read_text(encoding="utf-8"))
    b_lbl = base.get("label", base_path.stem)
    a_lbl = after.get("label", after_path.stem)

    def fmt_speedup(b: float, a: float) -> str:
        if a <= 0:
            return "n/a"
        return f"{b / a:.2f}x"

    print(f"| Metric | {b_lbl} | {a_lbl} | Speedup |")
    print("| :--- | ---: | ---: | ---: |")
    print(f"| Steps | {base['steps']} | {after['steps']} | {base['steps'] - after['steps']:+d} |")
    print(f"| Clean wall (s) | {base['wall_s']:.2f} | {after['wall_s']:.2f} | {fmt_speedup(base['wall_s'], after['wall_s'])} |")
    print(f"| CPU sum (s) | {base['cpu_s']:.2f} | {after['cpu_s']:.2f} | {fmt_speedup(base['cpu_s'], after['cpu_s'])} |")
    print(f"| Eff. parallelism | {base['parallelism']:.2f}x | {after['parallelism']:.2f}x | — |")
    if base.get("incremental_s") is not None and after.get("incremental_s") is not None:
        print(
            f"| 1-file rebuild (s) | {base['incremental_s']:.2f} | {after['incremental_s']:.2f} | "
            f"{fmt_speedup(base['incremental_s'], after['incremental_s'])} |"
        )
    all_phases = sorted(set(base["phases"]) | set(after["phases"]))
    for p in all_phases:
        bc = base["phases"].get(p, {}).get("cpu_s", 0.0)
        ac = after["phases"].get(p, {}).get("cpu_s", 0.0)
        bn = base["phases"].get(p, {}).get("count", 0)
        an = after["phases"].get(p, {}).get("count", 0)
        print(f"| Phase `{p}` CPU (s) | {bc:.2f} ({bn}) | {ac:.2f} ({an}) | {fmt_speedup(bc, ac) if bc > 0 and ac > 0 else '—'} |")


def main() -> int:
    ap = argparse.ArgumentParser(description="Profile Enzo Ninja build times.")
    ap.add_argument("build_dir", nargs="?", help="Path to Ninja build directory")
    ap.add_argument("--label", help="Friendly label for this profile")
    ap.add_argument("--top", type=int, default=25, help="Number of slowest targets to show")
    ap.add_argument("--json-out", help="Write full JSON profile to this path")
    ap.add_argument("--incremental-s", type=float, default=None, help="Measured 1-file rebuild wall time (s)")
    ap.add_argument("--wall-override-s", type=float, default=None, help="Override wall time from external timer (s)")
    ap.add_argument("--time-trace-dir", help="Directory containing Clang -ftime-trace JSON files")
    ap.add_argument("--compare", nargs=2, metavar=("BASE_JSON", "AFTER_JSON"), help="Compare two saved JSON profiles")
    ap.add_argument("--all-targets", action="store_true", help="Keep all targets in --json-out instead of top 50")
    ap.add_argument("--git-sha", help="Git commit SHA recorded in profile metadata")
    ap.add_argument("--git-branch", help="Git branch name recorded in profile metadata")
    ap.add_argument("--runner-cpu", help="Normalized CPU model string recorded in profile metadata")
    ap.add_argument("--compiler", help="Compiler version string recorded in profile metadata")
    ap.add_argument("--cores", type=int, default=None, help="Parallel build core count recorded in profile metadata")
    ap.add_argument("--timestamp-utc", help="ISO-8601 UTC timestamp recorded in profile metadata")
    args = ap.parse_args()

    if args.compare:
        print_compare(pathlib.Path(args.compare[0]), pathlib.Path(args.compare[1]))
        return 0

    if not args.build_dir:
        ap.error("build_dir is required unless --compare is specified")

    profile = parse_ninja_log(pathlib.Path(args.build_dir))
    if args.label:
        profile["label"] = args.label
    if args.wall_override_s is not None:
        profile["wall_s"] = round(args.wall_override_s, 3)
        if profile["wall_s"] > 0:
            profile["parallelism"] = round(profile["cpu_s"] / profile["wall_s"], 2)
    if args.incremental_s is not None:
        profile["incremental_s"] = round(args.incremental_s, 3)
    if args.time_trace_dir:
        profile["time_trace"] = parse_time_traces(pathlib.Path(args.time_trace_dir), args.top)

    has_meta_flag = any(
        val is not None
        for val in (
            args.git_sha,
            args.git_branch,
            args.runner_cpu,
            args.compiler,
            args.cores,
            args.timestamp_utc,
        )
    )
    if has_meta_flag or args.all_targets:
        meta: Dict[str, object] = {}
        if args.git_sha is not None:
            meta["git_sha"] = args.git_sha
        if args.git_branch is not None:
            meta["git_branch"] = args.git_branch
        if args.runner_cpu is not None:
            meta["cpu_model"] = " ".join(args.runner_cpu.split())
        if args.compiler is not None:
            meta["compiler"] = " ".join(args.compiler.split())
        if args.cores is not None:
            meta["cores"] = args.cores
        meta["timestamp_utc"] = (
            args.timestamp_utc
            if args.timestamp_utc is not None
            else datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        )
        profile["meta"] = meta

    if args.json_out:
        out_path = pathlib.Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        # Keep top 50 targets by default; --all-targets retains every step for TU diffing.
        saved = dict(profile)
        if not args.all_targets:
            saved["top_targets"] = profile["top_targets"][:50]
        out_path.write_text(json.dumps(saved, indent=2) + "\n", encoding="utf-8")

    print_report(profile, args.top)
    return 0


if __name__ == "__main__":
    sys.exit(main())
