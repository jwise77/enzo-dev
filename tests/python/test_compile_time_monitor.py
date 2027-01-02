#!/usr/bin/env python3
"""Unit tests for Enzo weekly compile-time monitoring and optimizer hotspot scripts."""

from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
PROFILE_SCRIPT = REPO_ROOT / "scripts" / "profile_build_time.py"
COMPARE_SCRIPT = REPO_ROOT / "scripts" / "compare_weekly_compile_time.py"
HOTSPOT_SCRIPT = (
    REPO_ROOT
    / ".agents"
    / "skills"
    / "enzo-compile-optimizer"
    / "scripts"
    / "analyze_compile_hotspots.py"
)


def _write_synthetic_ninja_log(build_dir: pathlib.Path, count: int = 65) -> None:
    build_dir.mkdir(parents=True, exist_ok=True)
    lines = ["# ninja log v5"]
    t = 0
    # Add diverse phase targets so phase classification is exercised.
    specials = [
        ("src/enzo/CMakeFiles/enzo_lib.dir/cmake_pch.hxx.gch", 500, "pch_h"),
        ("src/include/CMakeFiles/enzo_core.dir/EnzoFormat.C.o", 1200, "core_h"),
        ("src/enzo/CMakeFiles/enzo_omp_offload_objs.dir/Cool.C.o", 2000, "off_h"),
        ("src/enzo/CMakeFiles/enzo_lib.dir/gFLDProblem_LocalJac.F90.o", 3000, "fort_h"),
        ("src/inits/CMakeFiles/inits.dir/inits.C.o", 800, "tool_h"),
        ("tests/CMakeFiles/test_foo.dir/unit/test_foo.C.o", 1500, "test_h"),
        ("src/enzo/enzo", 400, "link_h"),
    ]
    for tgt, dur, h in specials:
        lines.append(f"{t}\t{t + dur}\t0\t{tgt}\t{h}")
        t += 100
    for i in range(count - len(specials)):
        dur = 100 + i * 10
        lines.append(
            f"{t}\t{t + dur}\t0\tsrc/enzo/CMakeFiles/enzo_lib.dir/File{i:03d}.C.o\th_{i:03d}"
        )
        t += 10
    (build_dir / ".ninja_log").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _make_profile(
    *,
    cpu_s: float,
    wall_s: float,
    sha: str,
    cpu_model: str = "AMD EPYC 7763 64-Core Processor",
    cores: int = 4,
    fortran_s: float = 100.0,
    extra_target: tuple[str, float] | None = None,
) -> dict:
    targets = [
        {
            "target": "build/src/enzo/CMakeFiles/enzo_lib.dir/Grid_WalkPhotonPackage.C.o",
            "phase": "host_cxx",
            "duration_s": 10.0,
        },
        {
            "target": "build/src/enzo/CMakeFiles/enzo_lib.dir/gFLDProblem_LocalJac.F90.o",
            "phase": "fortran",
            "duration_s": 5.0,
        },
    ]
    if extra_target is not None:
        targets.append(
            {"target": extra_target[0], "phase": "host_cxx", "duration_s": extra_target[1]}
        )
    return {
        "build_dir": "/tmp/build",
        "label": f"enzo4-{sha[:9]}",
        "steps": 1567,
        "wall_s": wall_s,
        "cpu_s": cpu_s,
        "parallelism": round(cpu_s / wall_s, 2),
        "phases": {
            "host_cxx": {"count": 1100, "cpu_s": round(cpu_s - fortran_s, 3)},
            "fortran": {"count": 120, "cpu_s": fortran_s},
        },
        "top_targets": targets,
        "meta": {
            "git_sha": sha,
            "git_branch": "enzo4",
            "cpu_model": cpu_model,
            "compiler": "g++ (Ubuntu 13.3.0) 13.3.0",
            "cores": cores,
            "timestamp_utc": "2027-01-01T07:00:00Z",
        },
    }


def _assert_gfm_clean(tc: unittest.TestCase, text: str) -> None:
    tc.assertNotIn("$", text, "GFM output must not contain '$' LaTeX delimiters")
    tc.assertIsNone(
        re.search(r"(?<!&)#\d+", text),
        f"GFM output must not contain '#<digit>' auto-links: {text}",
    )
    tc.assertIsNone(
        re.search(r"`[0-9a-fA-F]{7,40}`", text),
        f"Commit hashes must not be wrapped in backticks: {text}",
    )


class TestProfileBuildTime(unittest.TestCase):
    def test_default_cap_and_all_targets_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            bdir = tmp / "build"
            _write_synthetic_ninja_log(bdir, count=65)

            default_json = tmp / "default.json"
            subprocess.run(
                [sys.executable, str(PROFILE_SCRIPT), str(bdir), "--json-out", str(default_json)],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            default_data = json.loads(default_json.read_text(encoding="utf-8"))
            self.assertEqual(default_data["steps"], 65)
            self.assertEqual(len(default_data["top_targets"]), 50)
            self.assertNotIn("meta", default_data)
            for phase in ("pch", "enzo_core", "offload_cxx", "fortran", "tools", "tests", "host_cxx", "link"):
                self.assertIn(phase, default_data["phases"])

            full_json = tmp / "full.json"
            subprocess.run(
                [
                    sys.executable,
                    str(PROFILE_SCRIPT),
                    str(bdir),
                    "--all-targets",
                    "--git-sha",
                    "abcdef1234567890",
                    "--git-branch",
                    "enzo4",
                    "--runner-cpu",
                    "  AMD   EPYC 7763  ",
                    "--compiler",
                    "g++ 13.3.0",
                    "--cores",
                    "4",
                    "--json-out",
                    str(full_json),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            full_data = json.loads(full_json.read_text(encoding="utf-8"))
            self.assertEqual(len(full_data["top_targets"]), 65)
            self.assertEqual(full_data["meta"]["git_sha"], "abcdef1234567890")
            self.assertEqual(full_data["meta"]["cpu_model"], "AMD EPYC 7763")
            self.assertEqual(full_data["meta"]["cores"], 4)
            self.assertTrue(full_data["meta"]["timestamp_utc"].endswith("Z"))


class TestCompareWeeklyCompileTime(unittest.TestCase):
    def _run_eval(
        self,
        tmp: pathlib.Path,
        curr: dict,
        prev: dict | None = None,
        *,
        event_name: str = "schedule",
        update_baseline: str = "auto",
        force_issue: bool = False,
        commit_log: str = "",
    ) -> tuple[dict, str, str, pathlib.Path]:
        curr_path = tmp / "curr.json"
        curr_path.write_text(json.dumps(curr), encoding="utf-8")
        cmd = [
            sys.executable,
            str(COMPARE_SCRIPT),
            "evaluate",
            "--current",
            str(curr_path),
            "--artifact-dir",
            str(tmp / "artifact"),
            "--threshold-pct",
            "10.0",
            "--update-baseline",
            update_baseline,
            "--event-name",
            event_name,
            "--summary-out",
            str(tmp / "summary.md"),
            "--issue-body-out",
            str(tmp / "issue.md"),
            "--decision-out",
            str(tmp / "decision.json"),
        ]
        if prev is not None:
            prev_path = tmp / "prev.json"
            prev_path.write_text(json.dumps(prev), encoding="utf-8")
            cmd.extend(["--previous", str(prev_path)])
        if force_issue:
            cmd.append("--force-issue")
        if commit_log:
            log_path = tmp / "commits.txt"
            log_path.write_text(commit_log, encoding="utf-8")
            cmd.extend(["--commit-log-file", str(log_path)])

        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        decision = json.loads((tmp / "decision.json").read_text(encoding="utf-8"))
        summary_md = (tmp / "summary.md").read_text(encoding="utf-8")
        issue_md = (tmp / "issue.md").read_text(encoding="utf-8")
        _assert_gfm_clean(self, summary_md)
        _assert_gfm_clean(self, issue_md)
        return decision, summary_md, issue_md, tmp / "artifact"

    def test_bootstrap(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            curr = _make_profile(cpu_s=2000.0, wall_s=520.0, sha="111111111aaaa")
            dec, _sum_md, _iss_md, art = self._run_eval(tmp, curr, None)
            self.assertEqual(dec["status"], "bootstrap")
            self.assertFalse(dec["should_notify"])
            self.assertTrue(dec["baseline_updated"])
            self.assertTrue((art / "weekly_baseline_profile.json").is_file())
            self.assertTrue((art / "history.jsonl").is_file())

    def test_normal_week_quiet(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            prev = _make_profile(cpu_s=2000.0, wall_s=520.0, sha="111111111aaaa")
            curr = _make_profile(cpu_s=2084.0, wall_s=546.5, sha="222222222bbbb")
            dec, _sum_md, _iss_md, _art = self._run_eval(tmp, curr, prev)
            self.assertEqual(dec["status"], "ok")
            self.assertFalse(dec["should_notify"])
            self.assertTrue(dec["hardware_matched"])
            self.assertTrue(dec["baseline_updated"])

    def test_cpu_regression_triggers(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            prev = _make_profile(cpu_s=2000.0, wall_s=520.0, sha="111111111aaaa")
            curr = _make_profile(
                cpu_s=2230.0,
                wall_s=551.2,
                sha="333333333cccc",
                extra_target=("build/src/enzo/CMakeFiles/enzo_lib.dir/HeavyNew.C.o", 42.5),
            )
            dec, _sum_md, issue_md, _art = self._run_eval(
                tmp,
                curr,
                prev,
                commit_log="333333333 Merge pull request #49: add HeavyNew.C ($x_1$)\n",
            )
            self.assertEqual(dec["status"], "regressed")
            self.assertIn("cpu_s", dec["triggered_metrics"])
            self.assertTrue(dec["should_notify"])
            self.assertIn("HeavyNew.C.o", issue_md)
            self.assertIn("enzo-compile-optimizer", issue_md)

    def test_wall_regression_matched_hardware(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            prev = _make_profile(cpu_s=2000.0, wall_s=500.0, sha="111111111aaaa")
            curr = _make_profile(cpu_s=2100.0, wall_s=560.0, sha="444444444dddd")
            dec, _sum_md, _iss_md, _art = self._run_eval(tmp, curr, prev)
            self.assertEqual(dec["status"], "regressed")
            self.assertEqual(dec["triggered_metrics"], ["wall_s"])
            self.assertTrue(dec["hardware_matched"])
            self.assertTrue(dec["should_notify"])

    def test_wall_regression_ignored_on_mismatched_hardware(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            prev = _make_profile(
                cpu_s=2000.0,
                wall_s=500.0,
                sha="111111111aaaa",
                cpu_model="Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz",
            )
            curr = _make_profile(
                cpu_s=2060.0,
                wall_s=560.0,
                sha="555555555eeee",
                cpu_model="AMD EPYC 7763 64-Core Processor",
            )
            dec, _sum_md, _iss_md, _art = self._run_eval(tmp, curr, prev)
            self.assertFalse(dec["hardware_matched"])
            self.assertEqual(dec["status"], "ok")
            self.assertFalse(dec["should_notify"])

    def test_workflow_dispatch_auto_preserves_baseline(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            prev = _make_profile(cpu_s=2000.0, wall_s=500.0, sha="111111111aaaa")
            curr = _make_profile(cpu_s=2050.0, wall_s=510.0, sha="666666666ffff")
            dec, _sum_md, _iss_md, art = self._run_eval(
                tmp, curr, prev, event_name="workflow_dispatch", update_baseline="auto"
            )
            self.assertFalse(dec["baseline_updated"])
            stored = json.loads((art / "weekly_baseline_profile.json").read_text(encoding="utf-8"))
            self.assertEqual(stored["meta"]["git_sha"], "111111111aaaa")


class TestAnalyzeCompileHotspots(unittest.TestCase):
    def test_scan_headers_and_audit_targets_on_repo(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            hdr_out = tmp / "headers.json"
            subprocess.run(
                [
                    sys.executable,
                    str(HOTSPOT_SCRIPT),
                    "scan-headers",
                    "--repo-root",
                    str(REPO_ROOT),
                    "--min-fanout",
                    "100",
                    "--top",
                    "30",
                    "--output",
                    str(hdr_out),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            hdr_data = json.loads(hdr_out.read_text(encoding="utf-8"))
            top_names = {r["header"] for r in hdr_data["top_headers"]}
            self.assertTrue(
                any("macros_and_parameters.h" in h or "Grid.h" in h for h in top_names),
                f"Expected core headers in top fan-out list, got: {sorted(top_names)}",
            )

            audit_out = tmp / "audit.json"
            subprocess.run(
                [
                    sys.executable,
                    str(HOTSPOT_SCRIPT),
                    "audit-targets",
                    "--repo-root",
                    str(REPO_ROOT),
                    "--output",
                    str(audit_out),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            audit_data = json.loads(audit_out.read_text(encoding="utf-8"))
            for key in (
                "duplicate_test_compiles",
                "tests_missing_pch_reuse",
                "offload_sources_without_markers",
                "recursive_always_inline_hazards",
                "slow_unity_skip_candidates",
            ):
                self.assertIn(key, audit_data)

    def test_check_contention(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            base_p = tmp / "base.json"
            clean_p = tmp / "clean.json"
            noisy_p = tmp / "noisy.json"
            base_p.write_text(
                json.dumps(_make_profile(cpu_s=1000.0, wall_s=100.0, sha="aaaa1111", fortran_s=100.0)),
                encoding="utf-8",
            )
            clean_p.write_text(
                json.dumps(_make_profile(cpu_s=900.0, wall_s=90.0, sha="bbbb2222", fortran_s=101.0)),
                encoding="utf-8",
            )
            noisy_p.write_text(
                json.dumps(_make_profile(cpu_s=1100.0, wall_s=120.0, sha="cccc3333", fortran_s=112.0)),
                encoding="utf-8",
            )

            clean_out = tmp / "clean_verdict.json"
            subprocess.run(
                [
                    sys.executable,
                    str(HOTSPOT_SCRIPT),
                    "check-contention",
                    "--base",
                    str(base_p),
                    "--cand",
                    str(clean_p),
                    "--output",
                    str(clean_out),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            self.assertFalse(json.loads(clean_out.read_text(encoding="utf-8"))["contended"])

            noisy_out = tmp / "noisy_verdict.json"
            subprocess.run(
                [
                    sys.executable,
                    str(HOTSPOT_SCRIPT),
                    "check-contention",
                    "--base",
                    str(base_p),
                    "--cand",
                    str(noisy_p),
                    "--output",
                    str(noisy_out),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            self.assertTrue(json.loads(noisy_out.read_text(encoding="utf-8"))["contended"])


if __name__ == "__main__":
    unittest.main()
