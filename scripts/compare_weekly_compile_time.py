#!/usr/bin/env python3
"""Fetch weekly Enzo compile-time baselines and evaluate week-over-week regressions.

Subcommands:
  fetch-baseline  Download the latest non-expired baseline artifact from GitHub Actions.
  evaluate        Compare current vs. previous profiles, stage next artifact, and emit GFM reports.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import io
import json
import os
import pathlib
import re
import shutil
import sys
import time
from typing import Dict, List, Optional, Tuple
import urllib.error
import urllib.parse
import urllib.request
import zipfile


GITHUB_API_VERSION = "2022-11-28"
MIN_API_INTERVAL_S = 1.0
MAX_RETRIES = 3
KNOWN_PHASES = (
    "host_cxx",
    "tests",
    "fortran",
    "tools",
    "pch",
    "enzo_core",
    "offload_cxx",
    "link",
    "other",
)


class _CrossHostStripAuthRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Strip Authorization when GitHub redirects artifact downloads to Azure/CDN hosts."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        new_req = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new_req is None:
            return None
        old_host = (urllib.parse.urlsplit(req.full_url).hostname or "").lower()
        new_host = (urllib.parse.urlsplit(newurl).hostname or "").lower()
        if old_host != new_host:
            for hdr_name in list(new_req.headers.keys()):
                if hdr_name.lower() == "authorization":
                    del new_req.headers[hdr_name]
            for hdr_name in list(new_req.unredirected_hdrs.keys()):
                if hdr_name.lower() == "authorization":
                    del new_req.unredirected_hdrs[hdr_name]
        return new_req


class _RateLimitedGitHubClient:
    """Minimal GitHub REST client with monotonic spacing and 5xx backoff."""

    def __init__(self, token: str, min_interval_s: float = MIN_API_INTERVAL_S) -> None:
        self._token = token
        self._min_interval_s = min_interval_s
        self._last_req_mono = 0.0
        self._opener = urllib.request.build_opener(_CrossHostStripAuthRedirectHandler)

    def _wait_slot(self) -> None:
        now = time.monotonic()
        elapsed = now - self._last_req_mono
        if self._last_req_mono > 0.0 and elapsed < self._min_interval_s:
            time.sleep(self._min_interval_s - elapsed)
        self._last_req_mono = time.monotonic()

    def request_bytes(self, url: str, accept: str = "application/vnd.github+json") -> bytes:
        last_err: Optional[Exception] = None
        for attempt in range(MAX_RETRIES):
            self._wait_slot()
            req = urllib.request.Request(
                url,
                headers={
                    "Accept": accept,
                    "Authorization": f"Bearer {self._token}",
                    "X-GitHub-Api-Version": GITHUB_API_VERSION,
                    "User-Agent": "enzo4-compile-time-monitor",
                },
                method="GET",
            )
            try:
                with self._opener.open(req, timeout=60) as resp:
                    return resp.read()
            except urllib.error.HTTPError as exc:
                body = ""
                try:
                    body = exc.read().decode("utf-8", errors="replace").strip()
                except Exception:
                    body = ""
                if exc.code == 429:
                    raise RuntimeError(
                        f"GitHub API rate limit (HTTP 429) for {url} "
                        f"(spacing {self._min_interval_s:.1f}s/req): {body[:500]}"
                    ) from exc
                if 500 <= exc.code < 600 and attempt < MAX_RETRIES - 1:
                    delay = 2.0 ** (attempt + 1)
                    sys.stderr.write(
                        f"Transient HTTP {exc.code} for {url}; retrying in {delay:.0f}s...\n"
                    )
                    time.sleep(delay)
                    last_err = exc
                    continue
                raise RuntimeError(
                    f"GitHub API HTTP {exc.code} for {url}: {body[:1000]}"
                ) from exc
            except urllib.error.URLError as exc:
                if attempt < MAX_RETRIES - 1:
                    delay = 2.0 ** (attempt + 1)
                    sys.stderr.write(
                        f"Network error ({exc.reason}) for {url}; retrying in {delay:.0f}s...\n"
                    )
                    time.sleep(delay)
                    last_err = exc
                    continue
                raise RuntimeError(f"Network error for {url}: {exc}") from exc
        raise RuntimeError(f"Failed request to {url}: {last_err}")

    def get_json(self, url: str) -> Dict:
        return json.loads(self.request_bytes(url).decode("utf-8"))


def normalize_cpu_model(raw: Optional[str]) -> str:
    if not raw:
        return ""
    return " ".join(str(raw).split())


def normalize_target_key(target: str) -> str:
    """Normalize a Ninja output path by stripping build-dir prefixes."""
    t = target.replace("\\", "/").strip()
    if t.startswith("./"):
        t = t[2:]
    for marker in ("src/", "tests/", "CMakeFiles/"):
        idx = t.find(marker)
        if idx > 0 and t[idx - 1] == "/":
            return t[idx:]
        if idx == 0:
            return t
    return t


def sanitize_gfm_text(text: str) -> str:
    """Enforce GFM safety: no LaTeX '$' delimiters and no non-issue '#<digit>' auto-links."""
    cleaned = text.replace("$", "")
    # Remove literal '#' before digits so GitHub never auto-links unrelated issues/PRs.
    cleaned = re.sub(r"(?<!&)#(\d+)", r"ref \1", cleaned)
    return cleaned


def _format_commit_log(commit_log_path: Optional[pathlib.Path], limit: int = 30) -> List[str]:
    if not commit_log_path or not commit_log_path.is_file():
        return []
    lines: List[str] = []
    for raw in commit_log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        raw = raw.strip()
        if not raw:
            continue
        parts = raw.split(None, 1)
        if len(parts) == 2 and re.fullmatch(r"[0-9a-fA-F]{7,40}", parts[0]):
            sha9 = parts[0][:9]
            subj = sanitize_gfm_text(parts[1].replace("`", "'"))
            lines.append(f"- {sha9} {subj}")
        else:
            lines.append(f"- {sanitize_gfm_text(raw.replace('`', chr(39)))}")
    if len(lines) > limit:
        extra = len(lines) - limit
        lines = lines[:limit] + [f"- ... and {extra} earlier commits"]
    return lines


def _extract_meta(profile: Dict) -> Dict:
    meta = profile.get("meta")
    return meta if isinstance(meta, dict) else {}


def _safe_sha9(profile: Optional[Dict]) -> str:
    if not profile:
        return "unknown"
    sha = str(_extract_meta(profile).get("git_sha") or "").strip()
    if re.fullmatch(r"[0-9a-fA-F]{7,40}", sha):
        return sha[:9]
    lbl = str(profile.get("label") or "").strip()
    m = re.search(r"([0-9a-fA-F]{7,40})", lbl)
    return m.group(1)[:9] if m else "unknown"


def _fmt_signed_pct(val: float) -> str:
    sign = "+" if val >= 0.0 else "−"
    return f"{sign}{abs(val):.1f}%"


def _fmt_signed_s(val: float) -> str:
    sign = "+" if val >= 0.0 else "−"
    return f"{sign}{abs(val):.2f} s"


def _select_artifact(
    artifacts: List[Dict], branch: str, current_run_id: Optional[int]
) -> Optional[Dict]:
    candidates: List[Dict] = []
    for art in artifacts:
        if not isinstance(art, dict):
            continue
        if art.get("expired"):
            continue
        wr = art.get("workflow_run") or {}
        if current_run_id is not None and wr.get("id") == current_run_id:
            continue
        head_branch = wr.get("head_branch")
        if branch and head_branch and head_branch != branch:
            continue
        candidates.append(art)
    if not candidates:
        return None
    candidates.sort(
        key=lambda a: (str(a.get("created_at") or ""), int(a.get("id") or 0)),
        reverse=True,
    )
    return candidates[0]


def cmd_fetch_baseline(args: argparse.Namespace) -> int:
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN") or ""
    if not token:
        sys.stderr.write("Error: GITHUB_TOKEN or GH_TOKEN is required for fetch-baseline.\n")
        return 1

    out_dir = pathlib.Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    status_out = pathlib.Path(args.status_out)
    status_out.parent.mkdir(parents=True, exist_ok=True)

    client = _RateLimitedGitHubClient(token)
    q_name = urllib.parse.quote(args.artifact_name, safe="")
    list_url = (
        f"https://api.github.com/repos/{args.repo}/actions/artifacts"
        f"?name={q_name}&per_page=30"
    )
    payload = client.get_json(list_url)
    artifacts = payload.get("artifacts") or []
    chosen = _select_artifact(artifacts, args.branch, args.current_run_id)

    if chosen is None:
        status = {
            "found": False,
            "artifact_id": None,
            "source_run_id": None,
            "created_at": None,
        }
        status_out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
        print(f"No prior artifact '{args.artifact_name}' found on branch '{args.branch}'.")
        return 0

    dl_url = str(chosen.get("archive_download_url") or "")
    if not dl_url:
        raise RuntimeError(f"Selected artifact {chosen.get('id')} has no archive_download_url")
    zip_bytes = client.request_bytes(dl_url)

    extracted_files: List[str] = []
    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        names = zf.namelist()
        by_base = {pathlib.PurePosixPath(n).name: n for n in names if not n.endswith("/")}

        baseline_member = None
        for candidate in (
            "weekly_baseline_profile.json",
            "latest_profile.json",
            "current_profile.json",
        ):
            if candidate in by_base:
                baseline_member = by_base[candidate]
                break

        if baseline_member is not None:
            dest = out_dir / "weekly_baseline_profile.json"
            dest.write_bytes(zf.read(baseline_member))
            extracted_files.append(dest.name)

        if "history.jsonl" in by_base:
            dest = out_dir / "history.jsonl"
            dest.write_bytes(zf.read(by_base["history.jsonl"]))
            extracted_files.append(dest.name)

    wr = chosen.get("workflow_run") or {}
    status = {
        "found": "weekly_baseline_profile.json" in extracted_files,
        "artifact_id": chosen.get("id"),
        "source_run_id": wr.get("id"),
        "created_at": chosen.get("created_at"),
        "extracted_files": extracted_files,
    }
    status_out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(
        f"Fetched artifact {status['artifact_id']} (run {status['source_run_id']}) -> {out_dir}"
    )
    return 0


def _compute_phase_rows(prev: Optional[Dict], curr: Dict) -> List[Dict]:
    prev_phases = (prev or {}).get("phases") or {}
    curr_phases = curr.get("phases") or {}
    phase_names = sorted(
        set(prev_phases) | set(curr_phases),
        key=lambda p: (KNOWN_PHASES.index(p) if p in KNOWN_PHASES else 999, p),
    )
    rows: List[Dict] = []
    for p in phase_names:
        pc = float(prev_phases.get(p, {}).get("cpu_s", 0.0))
        pn = int(prev_phases.get(p, {}).get("count", 0))
        cc = float(curr_phases.get(p, {}).get("cpu_s", 0.0))
        cn = int(curr_phases.get(p, {}).get("count", 0))
        delta_s = cc - pc
        delta_pct = (100.0 * delta_s / pc) if pc > 0.0 else None
        rows.append(
            {
                "phase": p,
                "prev_cpu_s": pc,
                "prev_count": pn,
                "curr_cpu_s": cc,
                "curr_count": cn,
                "delta_s": delta_s,
                "delta_pct": delta_pct,
            }
        )
    return rows


def _compute_target_diffs(
    prev: Optional[Dict], curr: Dict, top_n: int = 15
) -> Tuple[List[Dict], List[Dict]]:
    prev_map: Dict[str, Tuple[float, str]] = {}
    if prev:
        for row in prev.get("top_targets") or []:
            key = normalize_target_key(str(row.get("target") or ""))
            dur = float(row.get("duration_s", 0.0))
            if key not in prev_map or dur > prev_map[key][0]:
                prev_map[key] = (dur, str(row.get("phase") or "other"))

    curr_rows: List[Tuple[str, float, str]] = []
    curr_map: Dict[str, Tuple[float, str]] = {}
    for row in curr.get("top_targets") or []:
        key = normalize_target_key(str(row.get("target") or ""))
        dur = float(row.get("duration_s", 0.0))
        phase = str(row.get("phase") or "other")
        curr_rows.append((key, dur, phase))
        if key not in curr_map or dur > curr_map[key][0]:
            curr_map[key] = (dur, phase)

    regressed: List[Dict] = []
    if prev:
        for key, (curr_dur, phase) in curr_map.items():
            is_new = key not in prev_map
            prev_dur = 0.0 if is_new else prev_map[key][0]
            delta_s = curr_dur - prev_dur
            if delta_s > 0.05:
                regressed.append(
                    {
                        "target": key,
                        "phase": phase,
                        "prev_s": round(prev_dur, 3),
                        "curr_s": round(curr_dur, 3),
                        "delta_s": round(delta_s, 3),
                        "is_new": is_new,
                    }
                )
        regressed.sort(key=lambda r: r["delta_s"], reverse=True)
        regressed = regressed[:top_n]

    slowest = sorted(
        (
            {"target": k, "phase": p, "curr_s": round(d, 3)}
            for k, (d, p) in curr_map.items()
        ),
        key=lambda r: r["curr_s"],
        reverse=True,
    )[:top_n]
    return regressed, slowest


def _load_history(history_in: Optional[pathlib.Path]) -> List[Dict]:
    if not history_in or not history_in.is_file():
        return []
    records: List[Dict] = []
    for line in history_in.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            obj = json.loads(line)
        except ValueError:
            continue
        if isinstance(obj, dict):
            records.append(obj)
    return records


def _build_markdown(
    *,
    is_issue: bool,
    status: str,
    dry_run: bool,
    threshold_pct: float,
    prev: Optional[Dict],
    curr: Dict,
    cpu_delta_s: Optional[float],
    cpu_delta_pct: Optional[float],
    wall_delta_s: Optional[float],
    wall_delta_pct: Optional[float],
    hardware_matched: bool,
    triggered_metrics: List[str],
    phase_rows: List[Dict],
    regressed_targets: List[Dict],
    slowest_targets: List[Dict],
    commit_lines: List[str],
    warning_count: int,
    run_url: str,
    assignee: str,
    baseline_updated: bool,
) -> str:
    curr_meta = _extract_meta(curr)
    prev_meta = _extract_meta(prev) if prev else {}
    curr_sha = _safe_sha9(curr)
    prev_sha = _safe_sha9(prev)
    curr_cpu = normalize_cpu_model(curr_meta.get("cpu_model")) or "unknown CPU"
    prev_cpu = normalize_cpu_model(prev_meta.get("cpu_model")) or "unknown CPU"
    curr_cores = curr_meta.get("cores", "?")
    prev_cores = prev_meta.get("cores", "?")
    curr_compiler = str(curr_meta.get("compiler") or "unknown compiler")

    lines: List[str] = []
    if status == "bootstrap":
        lines.append("## Weekly Enzo 4.0 Compile-Time Baseline Initialized")
        lines.append("")
        lines.append(
            f"Recorded initial cold Release baseline at {curr_sha} "
            f"({curr['cpu_s']:.2f} s total compiler CPU time, {curr['wall_s']:.2f} s wall time, "
            f"{curr['steps']:,} Ninja steps, {warning_count} compiler warnings)."
        )
    elif status == "regressed":
        trig = ", ".join(triggered_metrics)
        lines.append(f"## Compile-Time Regression Alert (>= {threshold_pct:.1f}% threshold)")
        lines.append("")
        if is_issue and assignee:
            lines.append(
                f"@{assignee} Cold Release compile time increased beyond the "
                f"{threshold_pct:.1f}% weekly threshold between {prev_sha} and {curr_sha} "
                f"(triggered metrics: {trig})."
            )
        else:
            lines.append(
                f"Cold Release compile time increased beyond the {threshold_pct:.1f}% weekly "
                f"threshold between {prev_sha} and {curr_sha} (triggered metrics: {trig})."
            )
    else:
        prefix = "Dry-run compile-time report" if dry_run else "Weekly compile-time check passed"
        lines.append(f"## {prefix}")
        lines.append("")
        lines.append(
            f"Cold Release compile time at {curr_sha} stayed below the "
            f"{threshold_pct:.1f}% weekly regression threshold relative to {prev_sha}."
        )

    lines.append("")
    lines.append(f"- Runner hardware: {curr_cpu} ({curr_cores} vCPU), {curr_compiler}")
    if prev:
        hw_note = "matched" if hardware_matched else f"changed from {prev_cpu} ({prev_cores} vCPU)"
        lines.append(f"- Hardware comparison: {hw_note}")
    lines.append(
        f"- Baseline artifact updated: {'yes' if baseline_updated else 'no (previous baseline kept)'}"
    )
    lines.append(f"- Compiler warnings: {warning_count}")
    if run_url:
        lines.append(f"- Workflow run: {run_url}")

    lines.append("")
    lines.append("### Summary Metrics")
    lines.append("")
    if prev and cpu_delta_s is not None and cpu_delta_pct is not None and wall_delta_s is not None and wall_delta_pct is not None:
        lines.append(f"| Metric | Previous ({prev_sha}) | Current ({curr_sha}) | Delta | Percent |")
        lines.append("| :--- | ---: | ---: | ---: | ---: |")
        lines.append(
            f"| Total compiler CPU sum | {prev['cpu_s']:.2f} s | {curr['cpu_s']:.2f} s | "
            f"{_fmt_signed_s(cpu_delta_s)} | {_fmt_signed_pct(cpu_delta_pct)} |"
        )
        lines.append(
            f"| Cold wall time | {prev['wall_s']:.2f} s | {curr['wall_s']:.2f} s | "
            f"{_fmt_signed_s(wall_delta_s)} | {_fmt_signed_pct(wall_delta_pct)} |"
        )
        step_delta = int(curr["steps"]) - int(prev["steps"])
        lines.append(
            f"| Ninja steps | {prev['steps']:,} | {curr['steps']:,} | "
            f"{step_delta:+d} | — |"
        )
        lines.append(
            f"| Effective parallelism | {prev['parallelism']:.2f}× | {curr['parallelism']:.2f}× | — | — |"
        )
    else:
        lines.append("| Metric | Current |")
        lines.append("| :--- | ---: |")
        lines.append(f"| Total compiler CPU sum | {curr['cpu_s']:.2f} s |")
        lines.append(f"| Cold wall time | {curr['wall_s']:.2f} s |")
        lines.append(f"| Ninja steps | {curr['steps']:,} |")
        lines.append(f"| Effective parallelism | {curr['parallelism']:.2f}× |")

    lines.append("")
    lines.append("### Phase Breakdown")
    lines.append("")
    if prev:
        lines.append("| Phase | Previous CPU (steps) | Current CPU (steps) | Delta | Percent |")
        lines.append("| :--- | ---: | ---: | ---: | ---: |")
        for row in phase_rows:
            pct_str = _fmt_signed_pct(row["delta_pct"]) if row["delta_pct"] is not None else "new"
            lines.append(
                f"| `{row['phase']}` | {row['prev_cpu_s']:.2f} s ({row['prev_count']}) | "
                f"{row['curr_cpu_s']:.2f} s ({row['curr_count']}) | "
                f"{_fmt_signed_s(row['delta_s'])} | {pct_str} |"
            )
    else:
        lines.append("| Phase | Current CPU (steps) |")
        lines.append("| :--- | ---: |")
        for row in phase_rows:
            lines.append(f"| `{row['phase']}` | {row['curr_cpu_s']:.2f} s ({row['curr_count']}) |")

    if prev and regressed_targets:
        lines.append("")
        lines.append("### Top 15 Most-Regressed Targets")
        lines.append("")
        lines.append("| Rank | Phase | Previous | Current | Delta | Target |")
        lines.append("| ---: | :--- | ---: | ---: | ---: | :--- |")
        for idx, row in enumerate(regressed_targets, 1):
            prev_label = "new" if row["is_new"] else f"{row['prev_s']:.2f} s"
            lines.append(
                f"| {idx} | `{row['phase']}` | {prev_label} | {row['curr_s']:.2f} s | "
                f"{_fmt_signed_s(row['delta_s'])} | `{row['target']}` |"
            )

    if slowest_targets:
        lines.append("")
        lines.append("### Top 15 Slowest Targets Overall")
        lines.append("")
        lines.append("| Rank | Phase | Duration | Target |")
        lines.append("| ---: | :--- | ---: | :--- |")
        for idx, row in enumerate(slowest_targets, 1):
            lines.append(
                f"| {idx} | `{row['phase']}` | {row['curr_s']:.2f} s | `{row['target']}` |"
            )

    if prev and commit_lines:
        lines.append("")
        lines.append(f"### Commits Between {prev_sha} and {curr_sha}")
        lines.append("")
        lines.extend(commit_lines)

    if is_issue:
        lines.append("")
        lines.append("### Suggested Agent Task")
        lines.append("")
        lines.append("```text")
        lines.append(
            "Use the enzo-compile-optimizer skill (.agents/skills/enzo-compile-optimizer/SKILL.md) "
            f"to diagnose and eliminate the compile-time regression between {prev_sha} and "
            f"{curr_sha}, targeting at least the pre-regression baseline while passing the full "
            "CPU + sm_61 GPU zero-warning verification matrix."
        )
        lines.append("```")

    return sanitize_gfm_text("\n".join(lines).rstrip() + "\n")


def cmd_evaluate(args: argparse.Namespace) -> int:
    curr_path = pathlib.Path(args.current)
    curr = json.loads(curr_path.read_text(encoding="utf-8"))

    prev_path = pathlib.Path(args.previous) if args.previous else None
    prev: Optional[Dict] = None
    if prev_path and prev_path.is_file():
        prev = json.loads(prev_path.read_text(encoding="utf-8"))

    curr_meta = _extract_meta(curr)
    prev_meta = _extract_meta(prev) if prev else {}
    curr_cpu = normalize_cpu_model(curr_meta.get("cpu_model"))
    prev_cpu = normalize_cpu_model(prev_meta.get("cpu_model"))
    curr_cores = curr_meta.get("cores")
    prev_cores = prev_meta.get("cores")

    hardware_matched = bool(
        prev is not None
        and curr_cpu
        and prev_cpu
        and curr_cpu == prev_cpu
        and curr_cores is not None
        and prev_cores is not None
        and int(curr_cores) == int(prev_cores)
    )

    triggered_metrics: List[str] = []
    cpu_delta_s: Optional[float] = None
    cpu_delta_pct: Optional[float] = None
    wall_delta_s: Optional[float] = None
    wall_delta_pct: Optional[float] = None

    if prev is None:
        status = "bootstrap"
    else:
        cpu_delta_s = float(curr["cpu_s"]) - float(prev["cpu_s"])
        cpu_delta_pct = 100.0 * cpu_delta_s / max(float(prev["cpu_s"]), 1e-9)
        wall_delta_s = float(curr["wall_s"]) - float(prev["wall_s"])
        wall_delta_pct = 100.0 * wall_delta_s / max(float(prev["wall_s"]), 1e-9)

        if cpu_delta_pct >= args.threshold_pct:
            triggered_metrics.append("cpu_s")
        if hardware_matched and wall_delta_pct >= args.threshold_pct:
            triggered_metrics.append("wall_s")
        status = "regressed" if triggered_metrics else "ok"

    dry_run = bool(args.force_issue and status != "regressed")
    should_notify = (status == "regressed") or bool(args.force_issue)

    if args.update_baseline == "true":
        update_baseline = True
    elif args.update_baseline == "false":
        update_baseline = False
    else:
        update_baseline = (prev is None) or (args.event_name == "schedule")

    phase_rows = _compute_phase_rows(prev, curr)
    regressed_targets, slowest_targets = _compute_target_diffs(prev, curr, top_n=15)
    commit_lines = _format_commit_log(
        pathlib.Path(args.commit_log_file) if args.commit_log_file else None
    )

    summary_md = _build_markdown(
        is_issue=False,
        status=status,
        dry_run=dry_run,
        threshold_pct=args.threshold_pct,
        prev=prev,
        curr=curr,
        cpu_delta_s=cpu_delta_s,
        cpu_delta_pct=cpu_delta_pct,
        wall_delta_s=wall_delta_s,
        wall_delta_pct=wall_delta_pct,
        hardware_matched=hardware_matched,
        triggered_metrics=triggered_metrics,
        phase_rows=phase_rows,
        regressed_targets=regressed_targets,
        slowest_targets=slowest_targets,
        commit_lines=commit_lines,
        warning_count=args.warning_count,
        run_url=args.run_url or "",
        assignee=args.assignee,
        baseline_updated=update_baseline,
    )
    issue_md = _build_markdown(
        is_issue=True,
        status=status,
        dry_run=dry_run,
        threshold_pct=args.threshold_pct,
        prev=prev,
        curr=curr,
        cpu_delta_s=cpu_delta_s,
        cpu_delta_pct=cpu_delta_pct,
        wall_delta_s=wall_delta_s,
        wall_delta_pct=wall_delta_pct,
        hardware_matched=hardware_matched,
        triggered_metrics=triggered_metrics,
        phase_rows=phase_rows,
        regressed_targets=regressed_targets,
        slowest_targets=slowest_targets,
        commit_lines=commit_lines,
        warning_count=args.warning_count,
        run_url=args.run_url or "",
        assignee=args.assignee,
        baseline_updated=update_baseline,
    )

    summary_out = pathlib.Path(args.summary_out)
    summary_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.write_text(summary_md, encoding="utf-8")

    issue_out = pathlib.Path(args.issue_body_out)
    issue_out.parent.mkdir(parents=True, exist_ok=True)
    issue_out.write_text(issue_md, encoding="utf-8")

    # Stage artifact directory containing latest profile, rolling baseline, history, and summary.
    artifact_dir = pathlib.Path(args.artifact_dir)
    artifact_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(curr_path, artifact_dir / "latest_profile.json")
    if update_baseline or prev is None:
        shutil.copy2(curr_path, artifact_dir / "weekly_baseline_profile.json")
    elif prev_path is not None:
        shutil.copy2(prev_path, artifact_dir / "weekly_baseline_profile.json")
    (artifact_dir / "step_summary.md").write_text(summary_md, encoding="utf-8")

    history = _load_history(pathlib.Path(args.history_in) if args.history_in else None)
    history.append(
        {
            "timestamp_utc": curr_meta.get("timestamp_utc")
            or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "git_sha": curr_meta.get("git_sha") or _safe_sha9(curr),
            "event_name": args.event_name,
            "status": status,
            "baseline_updated": update_baseline,
            "hardware_matched": hardware_matched,
            "cpu_model": curr_cpu,
            "cores": curr_cores,
            "steps": curr["steps"],
            "cpu_s": curr["cpu_s"],
            "wall_s": curr["wall_s"],
            "cpu_delta_pct": round(cpu_delta_pct, 2) if cpu_delta_pct is not None else None,
            "wall_delta_pct": round(wall_delta_pct, 2) if wall_delta_pct is not None else None,
            "warning_count": args.warning_count,
        }
    )
    history_text = "".join(json.dumps(rec) + "\n" for rec in history[-104:])
    (artifact_dir / "history.jsonl").write_text(history_text, encoding="utf-8")

    curr_sha = _safe_sha9(curr)
    if status == "regressed" and cpu_delta_pct is not None:
        primary_pct = cpu_delta_pct if "cpu_s" in triggered_metrics else (wall_delta_pct or 0.0)
        issue_title = (
            f"Compile-time regression: {_fmt_signed_pct(primary_pct)} "
            f"on enzo4 ({curr_sha})"
        )
    elif dry_run:
        issue_title = f"[Dry Run] Weekly compile-time report on enzo4 ({curr_sha})"
    else:
        issue_title = f"Weekly compile-time check on enzo4 ({curr_sha})"

    decision = {
        "status": status,
        "should_notify": should_notify,
        "dry_run": dry_run,
        "baseline_updated": update_baseline,
        "hardware_matched": hardware_matched,
        "triggered_metrics": triggered_metrics,
        "threshold_pct": args.threshold_pct,
        "cpu_delta_s": round(cpu_delta_s, 3) if cpu_delta_s is not None else None,
        "cpu_delta_pct": round(cpu_delta_pct, 2) if cpu_delta_pct is not None else None,
        "wall_delta_s": round(wall_delta_s, 3) if wall_delta_s is not None else None,
        "wall_delta_pct": round(wall_delta_pct, 2) if wall_delta_pct is not None else None,
        "issue_title": issue_title,
        "prev_sha": _safe_sha9(prev) if prev else None,
        "curr_sha": curr_sha,
    }
    decision_out = pathlib.Path(args.decision_out)
    decision_out.parent.mkdir(parents=True, exist_ok=True)
    decision_out.write_text(json.dumps(decision, indent=2) + "\n", encoding="utf-8")

    print(
        f"Evaluated status={status} should_notify={should_notify} "
        f"baseline_updated={update_baseline} -> {decision_out}"
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Weekly Enzo compile-time baseline & regression tool.")
    sub = ap.add_subparsers(dest="subcommand", required=True)

    p_fetch = sub.add_parser(
        "fetch-baseline", help="Download latest non-expired baseline artifact from GitHub Actions."
    )
    p_fetch.add_argument("--repo", required=True, help="GitHub repository slug (owner/repo)")
    p_fetch.add_argument(
        "--artifact-name", default="compile-time-profile", help="Workflow artifact name"
    )
    p_fetch.add_argument("--branch", default="enzo4", help="Target branch name")
    p_fetch.add_argument(
        "--current-run-id", type=int, default=None, help="Skip artifacts from this workflow run ID"
    )
    p_fetch.add_argument("--out-dir", required=True, help="Directory for extracted baseline files")
    p_fetch.add_argument("--status-out", required=True, help="Output JSON status path")
    p_fetch.set_defaults(func=cmd_fetch_baseline)

    p_eval = sub.add_parser(
        "evaluate", help="Compare current and previous profiles and stage next artifact."
    )
    p_eval.add_argument("--current", required=True, help="Current profile JSON path")
    p_eval.add_argument("--previous", default="", help="Previous baseline profile JSON path")
    p_eval.add_argument("--history-in", default="", help="Existing history.jsonl path")
    p_eval.add_argument("--artifact-dir", required=True, help="Directory to stage next artifact")
    p_eval.add_argument("--threshold-pct", type=float, default=10.0, help="Regression threshold %%")
    p_eval.add_argument(
        "--update-baseline",
        choices=("auto", "true", "false"),
        default="auto",
        help="Whether to advance weekly_baseline_profile.json to current",
    )
    p_eval.add_argument("--event-name", default="schedule", help="Triggering GitHub event name")
    p_eval.add_argument(
        "--force-issue", action="store_true", help="Set should_notify=true even below threshold"
    )
    p_eval.add_argument("--commit-log-file", default="", help="Path to git log --oneline output")
    p_eval.add_argument("--warning-count", type=int, default=0, help="Compiler warning count")
    p_eval.add_argument("--run-url", default="", help="GitHub Actions workflow run URL")
    p_eval.add_argument("--assignee", default="jwise77", help="GitHub handle to mention on alerts")
    p_eval.add_argument("--summary-out", required=True, help="Output Markdown step summary path")
    p_eval.add_argument("--issue-body-out", required=True, help="Output Markdown issue body path")
    p_eval.add_argument("--decision-out", required=True, help="Output decision JSON path")
    p_eval.set_defaults(func=cmd_evaluate)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
