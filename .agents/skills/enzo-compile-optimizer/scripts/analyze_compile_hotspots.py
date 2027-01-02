#!/usr/bin/env python3
"""Static and profile-guided compile-time hotspot analyzer for Enzo 4.0.

Subcommands:
  scan-headers      Compute direct & transitive TU fan-out and heavy includes.
  audit-targets     Audit CMake duplicate compiles, PCH test reuse, offload lists,
                    recursive always_inline helpers, and unity skip candidates.
  check-contention  Compare untouched Fortran phase CPU time between two profiles.
"""

from __future__ import annotations

import argparse
import collections
import json
import os
import pathlib
import re
import sys
from typing import Dict, List, Optional, Set, Tuple


HEAVY_SYSTEM_HEADERS = {
    "algorithm",
    "vector",
    "format",
    "map",
    "unordered_map",
    "set",
    "unordered_set",
    "regex",
    "sstream",
    "iostream",
    "fstream",
    "functional",
    "memory",
    "thread",
    "mutex",
}
HEAVY_LOCAL_HEADERS = {
    "EnzoDevicePool.h",
    "EnzoParamIO.h",
    "EnzoDeviceStaging.h",
}
OFFLOAD_MARKERS = (
    "#pragma omp target",
    "#pragma omp interop",
    "ENZO_BEGIN_DECLARE_TARGET",
    "ENZO_TARGET",
    "enzo::exec",
    "device_unpack_subbox_3d",
    "device_pack_subbox_3d",
    "device_add_subbox_3d",
    "device_or_subbox_3d",
    "enzo::batch",
    "omp_target_",
)

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]', re.MULTILINE)
ALWAYS_INLINE_SIG_RE = re.compile(
    r"(?:ENZO_ALWAYS_INLINE|__attribute__\s*\(\s*\(\s*always_inline\s*\)\s*\)|__forceinline)"
    r"[\s\S]{0,240}?\b([A-Za-z_][A-Za-z0-9_]*)\s*\([^;{}]*\)\s*(?:const\s*)?(?:noexcept\s*)?\{"
)


def _strip_comments(text: str) -> str:
    text = re.sub(r"/\*[\s\S]*?\*/", " ", text)
    text = re.sub(r"//[^\n]*", "", text)
    return text


def _extract_brace_body(text: str, open_brace_idx: int) -> str:
    depth = 0
    for i in range(open_brace_idx, len(text)):
        ch = text[i]
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return text[open_brace_idx + 1 : i]
    return text[open_brace_idx + 1 :]


def _parse_cmake_list(text: str, var_name: str) -> List[str]:
    """Extract literal entries from set(<var> ...) and list(APPEND <var> ...)."""
    items: List[str] = []
    set_pat = re.compile(
        rf"\bset\s*\(\s*{re.escape(var_name)}\b([\s\S]*?)\)", re.MULTILINE
    )
    app_pat = re.compile(
        rf"\blist\s*\(\s*APPEND\s+{re.escape(var_name)}\b([\s\S]*?)\)", re.MULTILINE
    )
    for pat in (set_pat, app_pat):
        for m in pat.finditer(text):
            body = re.sub(r"#[^\n]*", "", m.group(1))
            for tok in body.split():
                tok = tok.strip().strip('"')
                if not tok or tok.startswith("${") or tok.startswith("$<"):
                    continue
                items.append(tok)
    return items


def _resolve_local_include(
    inc_name: str,
    including_file: pathlib.Path,
    header_by_rel: Dict[str, pathlib.Path],
    headers_by_base: Dict[str, List[pathlib.Path]],
    repo_root: pathlib.Path,
) -> Optional[pathlib.Path]:
    cand = (including_file.parent / inc_name).resolve()
    try:
        rel = cand.relative_to(repo_root).as_posix()
        if rel in header_by_rel:
            return header_by_rel[rel]
    except ValueError:
        pass
    norm = inc_name.replace("\\", "/")
    if norm in header_by_rel:
        return header_by_rel[norm]
    base = os.path.basename(norm)
    matches = headers_by_base.get(base)
    if matches:
        # Prefer same top-level directory under src/ or tests/.
        inc_parts = including_file.relative_to(repo_root).parts
        for mp in matches:
            mp_parts = mp.relative_to(repo_root).parts
            if len(inc_parts) >= 2 and len(mp_parts) >= 2 and inc_parts[:2] == mp_parts[:2]:
                return mp
        return matches[0]
    return None


def _is_heavy_include(delim: str, inc_name: str) -> bool:
    base = os.path.basename(inc_name.replace("\\", "/"))
    if delim == "<" and (inc_name in HEAVY_SYSTEM_HEADERS or base in HEAVY_SYSTEM_HEADERS):
        return True
    if base in HEAVY_LOCAL_HEADERS or base.endswith("Kernels.h"):
        return True
    return False


def _write_output(path: pathlib.Path, content: str, summary: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    print(summary)


def cmd_scan_headers(args: argparse.Namespace) -> int:
    repo_root = pathlib.Path(args.repo_root).resolve()
    src_roots = [repo_root / "src", repo_root / "tests"]

    header_exts = {".h", ".hpp", ".hxx", ".def"}
    tu_exts = {".C", ".cpp", ".cc", ".cxx", ".cu"}

    headers: List[pathlib.Path] = []
    tus: List[pathlib.Path] = []
    for root in src_roots:
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("*")):
            if not p.is_file():
                continue
            rel_parts = p.relative_to(repo_root).parts
            if any(skip in rel_parts for skip in (".worktrees", "uuid", "nrsrc", "mpgrafic")):
                continue
            if p.suffix in header_exts:
                headers.append(p)
            elif p.suffix in tu_exts:
                tus.append(p)

    header_by_rel: Dict[str, pathlib.Path] = {}
    headers_by_base: Dict[str, List[pathlib.Path]] = collections.defaultdict(list)
    for hp in headers:
        rel = hp.relative_to(repo_root).as_posix()
        header_by_rel[rel] = hp
        headers_by_base[hp.name].append(hp)

    direct_hdr_deps: Dict[pathlib.Path, Set[pathlib.Path]] = {}
    direct_heavy: Dict[pathlib.Path, Set[str]] = {}
    for hp in headers:
        txt = _strip_comments(hp.read_text(encoding="utf-8", errors="replace"))
        deps: Set[pathlib.Path] = set()
        heavy: Set[str] = set()
        for delim, inc in INCLUDE_RE.findall(txt):
            if _is_heavy_include(delim, inc):
                heavy.add(f"<{inc}>" if delim == "<" else f'"{inc}"')
            target = _resolve_local_include(inc, hp, header_by_rel, headers_by_base, repo_root)
            if target is not None and target != hp:
                deps.add(target)
        direct_hdr_deps[hp] = deps
        direct_heavy[hp] = heavy

    direct_tu_fanout: Dict[pathlib.Path, int] = collections.defaultdict(int)
    trans_tu_fanout: Dict[pathlib.Path, int] = collections.defaultdict(int)

    for tu in tus:
        txt = _strip_comments(tu.read_text(encoding="utf-8", errors="replace"))
        tu_direct: Set[pathlib.Path] = set()
        for _delim, inc in INCLUDE_RE.findall(txt):
            target = _resolve_local_include(inc, tu, header_by_rel, headers_by_base, repo_root)
            if target is not None:
                tu_direct.add(target)
        for hp in tu_direct:
            direct_tu_fanout[hp] += 1
        visited: Set[pathlib.Path] = set()
        stack = list(tu_direct)
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            for nxt in direct_hdr_deps.get(cur, ()):
                if nxt not in visited:
                    stack.append(nxt)
        for hp in visited:
            trans_tu_fanout[hp] += 1

    rows: List[Dict] = []
    for hp in headers:
        fanout = trans_tu_fanout.get(hp, 0)
        if fanout < args.min_fanout:
            continue
        rel = hp.relative_to(repo_root).as_posix()
        heavy_list = sorted(direct_heavy.get(hp, set()))
        rows.append(
            {
                "header": rel,
                "transitive_tu_fanout": fanout,
                "direct_tu_fanout": direct_tu_fanout.get(hp, 0),
                "direct_heavy_includes": heavy_list,
                "heavy_count": len(heavy_list),
            }
        )

    rows.sort(
        key=lambda r: (r["transitive_tu_fanout"], r["heavy_count"], r["direct_tu_fanout"]),
        reverse=True,
    )
    top_rows = rows[: args.top]
    payload = {
        "repo_root": str(repo_root),
        "total_headers_scanned": len(headers),
        "total_tus_scanned": len(tus),
        "min_fanout": args.min_fanout,
        "matching_headers": len(rows),
        "top_headers": top_rows,
    }

    out_path = pathlib.Path(args.output)
    if out_path.suffix.lower() == ".md":
        lines = [
            "# Enzo Header Fan-Out & Heavy Include Report",
            "",
            f"- Headers scanned: {len(headers)}",
            f"- Translation units scanned: {len(tus)}",
            f"- Minimum transitive fan-out: {args.min_fanout}",
            "",
            "| Rank | Transitive TUs | Direct TUs | Header | Direct Heavy Includes |",
            "| ---: | ---: | ---: | :--- | :--- |",
        ]
        for idx, r in enumerate(top_rows, 1):
            heavy_str = ", ".join(f"`{h}`" for h in r["direct_heavy_includes"]) or "none"
            lines.append(
                f"| {idx} | {r['transitive_tu_fanout']} | {r['direct_tu_fanout']} | "
                f"`{r['header']}` | {heavy_str} |"
            )
        _write_output(
            out_path,
            "\n".join(lines) + "\n",
            f"Wrote header fan-out Markdown ({len(top_rows)} headers) to {out_path}",
        )
    else:
        _write_output(
            out_path,
            json.dumps(payload, indent=2) + "\n",
            f"Wrote header fan-out JSON ({len(top_rows)}/{len(rows)} headers) to {out_path}",
        )
    return 0


def _find_duplicate_test_compiles(
    enzo_lib_srcs: Set[str], tests_cmake_text: str
) -> List[Dict]:
    dups: List[Dict] = []
    # Match add_executable(...) and enzo_add_unit_test(...) referencing src/enzo/<file>.
    pat = re.compile(
        r"\b(?:add_executable|enzo_add_unit_test)\s*\(\s*([A-Za-z0-9_]+)\b([\s\S]*?)\)",
        re.MULTILINE,
    )
    ref_pat = re.compile(r'src/enzo/([A-Za-z0-9_./-]+\.(?:C|cpp|cc|F|F90))')
    for m in pat.finditer(tests_cmake_text):
        tgt = m.group(1)
        body = re.sub(r"#[^\n]*", "", m.group(2))
        for src_rel in sorted(set(ref_pat.findall(body))):
            if src_rel in enzo_lib_srcs:
                dups.append({"test_target": tgt, "source": f"src/enzo/{src_rel}"})
    return dups


def _find_tests_missing_pch_reuse(tests_cmake_text: str) -> List[str]:
    linked_tests = set(
        re.findall(
            r"\btarget_link_libraries\s*\(\s*([A-Za-z0-9_]+)\s+(?:PRIVATE|PUBLIC|INTERFACE)\s+[^)]*\benzo_lib\b",
            tests_cmake_text,
            re.MULTILINE,
        )
    )
    pch_list = set(_parse_cmake_list(tests_cmake_text, "_enzo_lib_unit_tests"))
    return sorted(linked_tests - pch_list)


def _find_offload_without_markers(
    repo_root: pathlib.Path, offload_srcs: List[str]
) -> List[str]:
    flagged: List[str] = []
    for rel in sorted(set(offload_srcs)):
        fp = repo_root / "src" / "enzo" / rel
        if not fp.is_file():
            continue
        txt = _strip_comments(fp.read_text(encoding="utf-8", errors="replace"))
        if not any(marker in txt for marker in OFFLOAD_MARKERS):
            flagged.append(f"src/enzo/{rel}")
    return flagged


def _find_recursive_always_inline(repo_root: pathlib.Path) -> List[Dict]:
    findings: List[Dict] = []
    src_dir = repo_root / "src"
    if not src_dir.is_dir():
        return findings
    for hp in sorted(src_dir.rglob("*.h")):
        rel_parts = hp.relative_to(repo_root).parts
        if any(skip in rel_parts for skip in (".worktrees", "uuid", "nrsrc", "mpgrafic")):
            continue
        txt = _strip_comments(hp.read_text(encoding="utf-8", errors="replace"))
        for m in ALWAYS_INLINE_SIG_RE.finditer(txt):
            fn_name = m.group(1)
            if fn_name in {"if", "for", "while", "switch", "return"}:
                continue
            body = _extract_brace_body(txt, m.end() - 1)
            self_calls = len(re.findall(rf"\b{re.escape(fn_name)}\s*\(", body))
            if self_calls >= 3:
                line_no = txt[: m.start()].count("\n") + 1
                findings.append(
                    {
                        "header": hp.relative_to(repo_root).as_posix(),
                        "line": line_no,
                        "function": fn_name,
                        "self_calls": self_calls,
                    }
                )
    return findings


def _find_slow_unity_candidates(
    profile_path: Optional[pathlib.Path],
    unity_skips: Set[str],
    threshold_s: float,
) -> List[Dict]:
    if not profile_path or not profile_path.is_file():
        return []
    profile = json.loads(profile_path.read_text(encoding="utf-8"))
    skip_bases = {os.path.basename(s) for s in unity_skips}
    candidates: List[Dict] = []
    for row in profile.get("top_targets") or []:
        if row.get("phase") != "host_cxx":
            continue
        dur = float(row.get("duration_s", 0.0))
        if dur < threshold_s:
            continue
        tgt = str(row.get("target") or "").replace("\\", "/")
        base = os.path.basename(tgt)
        if base.endswith(".o"):
            base = base[:-2]
        if base not in skip_bases and not base.startswith("unity_"):
            candidates.append({"target": tgt, "source_name": base, "duration_s": round(dur, 3)})
    return candidates


def cmd_audit_targets(args: argparse.Namespace) -> int:
    repo_root = pathlib.Path(args.repo_root).resolve()
    enzo_cmake = repo_root / "src" / "enzo" / "CMakeLists.txt"
    sources_cmake = repo_root / "src" / "enzo" / "sources.cmake"
    tests_cmake = repo_root / "tests" / "CMakeLists.txt"

    enzo_cmake_txt = enzo_cmake.read_text(encoding="utf-8", errors="replace") if enzo_cmake.is_file() else ""
    sources_txt = sources_cmake.read_text(encoding="utf-8", errors="replace") if sources_cmake.is_file() else ""
    tests_txt = tests_cmake.read_text(encoding="utf-8", errors="replace") if tests_cmake.is_file() else ""

    enzo_lib_srcs = set(_parse_cmake_list(sources_txt, "ENZO_CORE_SOURCES"))
    enzo_lib_srcs.update(_parse_cmake_list(sources_txt, "ENZO_TRANSFER_SOURCES"))
    enzo_lib_srcs.update(_parse_cmake_list(sources_txt, "ENZO_UUID_SOURCES"))

    offload_srcs = _parse_cmake_list(sources_txt, "ENZO_OMP_OFFLOAD_SOURCES")
    unity_skips = set(_parse_cmake_list(enzo_cmake_txt, "_enzo_unity_skip_sources"))

    profile_path = pathlib.Path(args.profile) if args.profile else None

    result = {
        "repo_root": str(repo_root),
        "duplicate_test_compiles": _find_duplicate_test_compiles(enzo_lib_srcs, tests_txt),
        "tests_missing_pch_reuse": _find_tests_missing_pch_reuse(tests_txt),
        "offload_sources_without_markers": _find_offload_without_markers(repo_root, offload_srcs),
        "recursive_always_inline_hazards": _find_recursive_always_inline(repo_root),
        "slow_unity_skip_candidates": _find_slow_unity_candidates(
            profile_path, unity_skips, args.slow_tu_threshold_s
        ),
    }

    out_path = pathlib.Path(args.output)
    _write_output(
        out_path,
        json.dumps(result, indent=2) + "\n",
        (
            f"Wrote target audit to {out_path} "
            f"(dups={len(result['duplicate_test_compiles'])}, "
            f"missing_pch={len(result['tests_missing_pch_reuse'])}, "
            f"offload_suspects={len(result['offload_sources_without_markers'])}, "
            f"inline_hazards={len(result['recursive_always_inline_hazards'])}, "
            f"unity_candidates={len(result['slow_unity_skip_candidates'])})"
        ),
    )
    return 0


def cmd_check_contention(args: argparse.Namespace) -> int:
    base = json.loads(pathlib.Path(args.base).read_text(encoding="utf-8"))
    cand = json.loads(pathlib.Path(args.cand).read_text(encoding="utf-8"))

    bf = (base.get("phases") or {}).get("fortran") or {}
    cf = (cand.get("phases") or {}).get("fortran") or {}
    base_fs = float(bf.get("cpu_s", 0.0))
    cand_fs = float(cf.get("cpu_s", 0.0))
    base_fc = int(bf.get("count", 0))
    cand_fc = int(cf.get("count", 0))

    fortran_count_changed = base_fc != cand_fc
    if base_fs > 0.0:
        drift_pct = 100.0 * (cand_fs - base_fs) / base_fs
    else:
        drift_pct = 0.0

    contended = (not fortran_count_changed) and (base_fs > 0.0) and (
        abs(drift_pct) > args.max_fortran_drift_pct
    )

    base_cpu = float(base.get("cpu_s", 0.0))
    cand_cpu = float(cand.get("cpu_s", 0.0))
    base_wall = float(base.get("wall_s", 0.0))
    cand_wall = float(cand.get("wall_s", 0.0))

    verdict = {
        "contended": contended,
        "fortran_count_changed": fortran_count_changed,
        "max_fortran_drift_pct": args.max_fortran_drift_pct,
        "base_fortran_cpu_s": round(base_fs, 3),
        "cand_fortran_cpu_s": round(cand_fs, 3),
        "base_fortran_count": base_fc,
        "cand_fortran_count": cand_fc,
        "fortran_drift_pct": round(drift_pct, 2),
        "base_total_cpu_s": round(base_cpu, 3),
        "cand_total_cpu_s": round(cand_cpu, 3),
        "cpu_speedup": round(base_cpu / cand_cpu, 3) if cand_cpu > 0.0 else None,
        "base_wall_s": round(base_wall, 3),
        "cand_wall_s": round(cand_wall, 3),
        "wall_speedup": round(base_wall / cand_wall, 3) if cand_wall > 0.0 else None,
    }

    out_path = pathlib.Path(args.output)
    _write_output(
        out_path,
        json.dumps(verdict, indent=2) + "\n",
        (
            f"Contention check contended={contended} "
            f"(fortran drift {drift_pct:+.2f}%, limit ±{args.max_fortran_drift_pct:.1f}%) -> {out_path}"
        ),
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Analyze Enzo compile-time hotspots.")
    sub = ap.add_subparsers(dest="subcommand", required=True)

    p_hdr = sub.add_parser("scan-headers", help="Rank internal headers by TU fan-out and heavy includes.")
    p_hdr.add_argument("--repo-root", default=".", help="Path to Enzo repository or worktree")
    p_hdr.add_argument("--min-fanout", type=int, default=50, help="Minimum transitive TU fan-out")
    p_hdr.add_argument("--top", type=int, default=40, help="Maximum headers to write")
    p_hdr.add_argument("--output", required=True, help="Output JSON or Markdown file path")
    p_hdr.set_defaults(func=cmd_scan_headers)

    p_tgt = sub.add_parser("audit-targets", help="Audit CMake targets, offload lists, and inline hazards.")
    p_tgt.add_argument("--repo-root", default=".", help="Path to Enzo repository or worktree")
    p_tgt.add_argument("--profile", default="", help="Optional profile_build_time.py JSON path")
    p_tgt.add_argument(
        "--slow-tu-threshold-s",
        type=float,
        default=25.0,
        help="Threshold (s) for flagging host TUs missing from _enzo_unity_skip_sources",
    )
    p_tgt.add_argument("--output", required=True, help="Output JSON file path")
    p_tgt.set_defaults(func=cmd_audit_targets)

    p_cnt = sub.add_parser("check-contention", help="Detect CPU contention via untouched Fortran drift.")
    p_cnt.add_argument("--base", required=True, help="Baseline profile JSON path")
    p_cnt.add_argument("--cand", required=True, help="Candidate profile JSON path")
    p_cnt.add_argument(
        "--max-fortran-drift-pct",
        type=float,
        default=3.5,
        help="Maximum allowed untouched Fortran CPU drift percentage",
    )
    p_cnt.add_argument("--output", required=True, help="Output JSON verdict path")
    p_cnt.set_defaults(func=cmd_check_contention)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
