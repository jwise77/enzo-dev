#!/usr/bin/env python3
"""
Core Enzo (src/enzo/) User-Facing Parameter Audit Tool.

Extracts all user-facing parameters parsed and written in core Enzo (src/enzo/),
analyzes their actual usage across compiled C/C++/Fortran/CUDA sources and active
CMake #ifdef flags, cross-references them against doc/manual/source/ (the User's
Guide) and run/**/*.enzo test parameter decks, and emits structured audit reports
(Markdown, JSON, CSV).

Out of scope by design:
  - Auxiliary tools (src/inits/, src/anyl/, src/enzohop/, src/ring/, src/P-GroupFinder/)
  - Runtime environment variables (std::getenv("ENZO_*"))
  - Internal checkpoint/hierarchy/grid/boundary file formats
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple


# Internal file-format parsers in src/enzo/ that use EnzoParamIO but do NOT
# read user simulation parameter files.
INTERNAL_FORMAT_FILES: Set[str] = {
    "src/enzo/InitialLoadBalanceRootGrids.C",
    "src/enzo/InitialLoadBalanceHierarchy.C",
    "src/enzo/ExternalBoundary_ReadExternalBoundary.C",
    "src/enzo/ExternalBoundary_SetGalaxySimulationBoundary.C",
    "src/enzo/Grid_Group_ReadGrid.C",
    "src/enzo/Group_ReadDataHierarchy.C",
    "src/enzo/Continue.C",
    "src/enzo/ReadRadiationData.C",
    "src/enzo/ReadStarParticleData.C",
    "src/enzo/Grid_ReadRandomForcingFields.C",
    "src/enzo/EnzoTableBroadcast.h",
}

# Core / subsystem parameter readers (not problem-type initializers).
CORE_READER_FILES: Set[str] = {
    "src/enzo/ReadParameterFile.C",
    "src/enzo/CosmologyReadParameters.C",
    "src/enzo/RadiativeTransferReadParameters.C",
    "src/enzo/GrackleReadParameters.C",
    "src/enzo/ReadUnits.C",
    "src/enzo/HPRefinementParameters.C",
    "src/enzo/EnzoHydroConfig.h",
    "src/enzo/lb/EnzoLoadBalanceConfig.C",
    "src/enzo/EnzoChemicalRegistry.C",
    "src/enzo/star/IndividualStarParams.C",
    "src/enzo/star/PopIIINSMPhysics.C",
    "src/enzo/TracerParticleCreation.C",
    "src/enzo/DebugTools.C",
    "src/enzo/ReadPhotonSources.C",
    "src/enzo/FSProb_Initialize.C",
    "src/enzo/gFLDProblem_Initialize.C",
    "src/enzo/gFLDSplit_Initialize.C",
    "src/enzo/ProjectToPlane.C",
}

# Core / subsystem parameter writers (output checkpoint parameter files).
CORE_WRITER_FILES: Set[str] = {
    "src/enzo/WriteParameterFile.C",
    "src/enzo/CosmologyWriteParameters.C",
    "src/enzo/RadiativeTransferWriteParameters.C",
    "src/enzo/GrackleWriteParameters.C",
    "src/enzo/WriteUnits.C",
    "src/enzo/HPRefinementParameters.C",
    "src/enzo/EnzoHydroConfig.h",
    "src/enzo/lb/EnzoLoadBalanceConfig.C",
    "src/enzo/EnzoChemicalRegistry.C",
    "src/enzo/star/IndividualStarParams.C",
    "src/enzo/star/PopIIINSMPhysics.C",
    "src/enzo/StochasticForcing_ReadAndWrite.C",
}

# Parameter-IO and declaration boilerplate files excluded from "active use" counts.
BOILERPLATE_FILES: Set[str] = {
    "src/enzo/SetDefaultGlobalValues.C",
    "src/enzo/WriteParameterFile.C",
    "src/enzo/CosmologyWriteParameters.C",
    "src/enzo/RadiativeTransferWriteParameters.C",
    "src/enzo/GrackleWriteParameters.C",
    "src/enzo/WriteUnits.C",
    "src/enzo/StochasticForcing_ReadAndWrite.C",
    "src/enzo/global_data.h",
    "src/enzo/CosmologyParameters.h",
    "src/enzo/typedefs.h",
    "src/enzo/TopGridData.h",
    "src/enzo/Fluxes.h",
    "src/enzo/Grid.h",
    "src/enzo/ExternalBoundary.h",
    "src/enzo/StarParticleData.h",
    "src/enzo/RadiativeTransferParameters.h",
    "src/enzo/HPRefinementParameters.h",
    "src/enzo/lb/EnzoLoadBalanceConfig.h",
    "src/enzo/EnzoChemicalRegistry.h",
    "src/enzo/star/IndividualStarParams.h",
    "src/enzo/star/PopIIINSMPhysics.h",
    "src/enzo/mctp/MonteCarloTracerTypes.h",
    "src/enzo/EnzoHydroConfig.h",
    "src/enzo/Riemann2DParameters.h",
}

# Built-in / always-valid C++ / platform / precision macros (not retired features).
ALWAYS_VALID_MACROS: Set[str] = {
    "_OPENMP",
    "__cplusplus",
    "LINUX",
    "CONFIG_BFLOAT_4",
    "CONFIG_BFLOAT_8",
    "CONFIG_PFLOAT_4",
    "CONFIG_PFLOAT_8",
    "CONFIG_PFLOAT_16",
    "IO_32",
    "IO_64",
    "DEBUG",
    "DEBUG_READ_PARAM",
    "ENZO_USE_OPENMP",
    "BITWISE_IDENTICALITY",
    "USE_MPI",
    "USE_HDF5",
    "ENZO_NO_HDF5",
    "H5_USE_16_API",
    "HAVE_UNISTD_H",
    "HAVE_SYS_TIME_H",
    "HAVE_STDLIB_H",
}

# Known output/yt/restart metadata parameters written for external tools or bookkeeping.
KNOWN_METADATA_PARAMS: Set[str] = {
    "VersionNumber",
    "InitialCycleNumber",
    "InitialTime",
    "InitialCPUTime",
    "CheckpointRestart",
    "CurrentTimeIdentifier",
    "MetaDataIdentifier",
    "MetaDataSimulationUUID",
    "MetaDataDatasetUUID",
    "MetaDataRestartDatasetUUID",
    "MetaDataInitialConditionsUUID",
    "CosmologyCurrentRedshift",
    "NumberOfParticles",
    "DataDumpNumber",
    "TimeDumpNumber",
    "RestartDumpNumber",
    "MovieDumpNumber",
    "TracerParticleDumpNumber",
    "StellarYieldsNumberOfSpecies",
    "TimeLastDataDump",
    "TimeLastRestartDump",
    "TimeLastTracerParticleDump",
    "TimeLastInterpolatedDataDump",
    "CycleLastDataDump",
    "CycleLastRestartDump",
    "SubcycleLastDataDump",
    "SubcycleNumber",
    "dtDataDump",
    "dtRestartDump",
    "dtTracerParticleDump",
    "dtInterpolatedDataDump",
}

# Known legacy parameter aliases that intentionally parse into a canonical parameter
# and are written out only under their canonical name.
KNOWN_LEGACY_ALIASES: Dict[str, str] = {
    "UseDivergenceCleaning": "UsePoissonDivergenceCleaning",
    "DivergenceCleaningBoundaryBuffer": "PoissonDivergenceCleaningBoundaryBuffer",
    "DivergenceCleaningThreshold": "PoissonDivergenceCleaningThreshold",
    "TestProblemInitialHeIIIIFraction": "TestProblemInitialHeIIIFraction",
    "ChemicalTracerElements": "StellarYieldsElements",
    "StellarYieldsResetElements": "StellarYieldsResetAtomicNumbers",
    "PopIII_NeutronStarMergers": "PopIIINeutronStarMergers",
    "PopIII_NSMDelayTime": "PopIIINSMDelayTime",
    "PopIII_NSMExplosionEnergy": "PopIIINSMExplosionEnergy",
    "PopIII_NSMMetalMass": "PopIIINSMMetalMass",
}

READ_PARAM_FUNCS = (
    "read_param_indexed_array",
    "read_param_indexed_scalar",
    "read_param_indexed_str",
    "read_param_indexed",
    "read_param_array",
    "read_param_multi",
    "read_param_str",
    "read_param",
    "match_indexed_param",
    "ParseElementListParam",
    "ParseFractionListParam",
)

WRITE_PARAM_FUNCS = (
    "write_param_indexed_array",
    "write_param_indexed_full",
    "write_param_indexed",
    "write_param_array",
    "write_param_multi",
    "write_param_full",
    "write_param_if_set",
    "write_param",
)


@dataclass
class Site:
    file: str
    line: int
    func: str
    target: str = ""
    ifdefs: List[str] = field(default_factory=list)
    snippet: str = ""
    is_deprecated_discard: bool = False
    is_error_stub: bool = False


@dataclass
class DocEntry:
    name: str
    raw_name: str
    file: str
    line: int
    section: str
    subsection: str
    tag: str  # external, internal, obsolete, reserved, typed, untagged
    default_doc: str
    has_legacy_make_flag: List[str] = field(default_factory=list)
    description_preview: str = ""


def strip_cpp_comments_preserve_lines(text: str) -> str:
    """Strip C/C++ // and /* */ comments while preserving newline count."""
    out: List[str] = []
    i = 0
    n = len(text)
    in_str = False
    str_ch = ""
    while i < n:
        ch = text[i]
        if in_str:
            out.append(ch)
            if ch == "\\" and i + 1 < n:
                out.append(text[i + 1])
                i += 2
                continue
            if ch == str_ch:
                in_str = False
            i += 1
            continue
        if ch in ('"', "'"):
            in_str = True
            str_ch = ch
            out.append(ch)
            i += 1
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "/":
            while i < n and text[i] != "\n":
                i += 1
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "*":
            i += 2
            while i + 1 < n and not (text[i] == "*" and text[i + 1] == "/"):
                if text[i] == "\n":
                    out.append("\n")
                i += 1
            i += 2
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def strip_cpp_comments_and_strings(text: str) -> str:
    """Strip C/C++ comments and string/char literals while preserving newlines."""
    out: List[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch == "/" and i + 1 < n and text[i + 1] == "/":
            while i < n and text[i] != "\n":
                i += 1
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "*":
            i += 2
            while i + 1 < n and not (text[i] == "*" and text[i + 1] == "/"):
                if text[i] == "\n":
                    out.append("\n")
                i += 1
            i += 2
            continue
        if ch in ('"', "'"):
            q = ch
            out.append(" ")
            i += 1
            while i < n:
                if text[i] == "\\" and i + 1 < n:
                    if text[i + 1] == "\n":
                        out.append("\n")
                    i += 2
                    continue
                if text[i] == "\n":
                    out.append("\n")
                if text[i] == q:
                    i += 1
                    break
                i += 1
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def compute_ifdef_stacks(lines: List[str]) -> List[List[str]]:
    """Return enclosing preprocessor guard expressions for each 1-indexed line (0-based list)."""
    stacks: List[List[str]] = []
    cur: List[str] = []
    re_if = re.compile(r"^\s*#\s*(ifdef|ifndef|if)\s+(.*)$")
    re_elif = re.compile(r"^\s*#\s*elif\s+(.*)$")
    re_else = re.compile(r"^\s*#\s*else\b")
    re_endif = re.compile(r"^\s*#\s*endif\b")
    for line in lines:
        stacks.append(list(cur))
        m = re_if.match(line)
        if m:
            kind, expr = m.group(1), m.group(2).strip()
            expr = re.sub(r"//.*|/\*.*?\*/", "", expr).strip()
            if kind == "ifdef":
                cur.append(expr)
            elif kind == "ifndef":
                cur.append(f"!{expr}")
            else:
                cur.append(expr)
            continue
        m = re_elif.match(line)
        if m and cur:
            expr = re.sub(r"//.*|/\*.*?\*/", "", m.group(1)).strip()
            cur[-1] = expr
            continue
        if re_else.match(line) and cur:
            prev = cur[-1]
            cur[-1] = prev[1:] if prev.startswith("!") else f"!({prev})"
            continue
        if re_endif.match(line) and cur:
            cur.pop()
            continue
    return stacks


def extract_balanced_args(text: str, open_paren_idx: int) -> Tuple[str, int]:
    """Given index of '(', return (inside_text, close_paren_idx)."""
    depth = 0
    i = open_paren_idx
    n = len(text)
    in_str = False
    str_ch = ""
    while i < n:
        ch = text[i]
        if in_str:
            if ch == "\\" and i + 1 < n:
                i += 2
                continue
            if ch == str_ch:
                in_str = False
            i += 1
            continue
        if ch in ('"', "'"):
            in_str = True
            str_ch = ch
            i += 1
            continue
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                return text[open_paren_idx + 1 : i], i
        i += 1
    return text[open_paren_idx + 1 :], n - 1


def split_top_level_args(arg_str: str) -> List[str]:
    """Split comma-separated C++ function arguments respecting parens/brackets/strings."""
    args: List[str] = []
    buf: List[str] = []
    depth = 0
    in_str = False
    str_ch = ""
    i = 0
    n = len(arg_str)
    while i < n:
        ch = arg_str[i]
        if in_str:
            buf.append(ch)
            if ch == "\\" and i + 1 < n:
                buf.append(arg_str[i + 1])
                i += 2
                continue
            if ch == str_ch:
                in_str = False
            i += 1
            continue
        if ch in ('"', "'"):
            in_str = True
            str_ch = ch
            buf.append(ch)
        elif ch in "([{":
            depth += 1
            buf.append(ch)
        elif ch in ")]}":
            depth -= 1
            buf.append(ch)
        elif ch == "," and depth == 0:
            args.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
        i += 1
    tail = "".join(buf).strip()
    if tail:
        args.append(tail)
    return args


def unquote_c_literal(s: str) -> Optional[str]:
    s = s.strip()
    if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
        return s[1:-1]
    return None


def parse_active_cmake_macros(repo: Path) -> Set[str]:
    macros = set(ALWAYS_VALID_MACROS)
    for rel in ("CMakeLists.txt", "cmake/EnzoOptions.cmake", "cmake/EnzoOpenMPOffload.cmake"):
        p = repo / rel
        if not p.exists():
            continue
        txt = p.read_text(errors="replace")
        for m in re.finditer(r"ENZO_COMPILE_DEFINITIONS\s+([A-Z0-9_ \n]+)\)", txt):
            for tok in m.group(1).split():
                if re.match(r"^[A-Z][A-Z0-9_]+$", tok):
                    macros.add(tok)
        for m in re.finditer(r"-D([A-Z][A-Z0-9_]+)", txt):
            macros.add(m.group(1))
        for m in re.finditer(r"target_compile_definitions\([^)]*\)", txt, re.S):
            for tok in re.findall(r"\b([A-Z][A-Z0-9_]{2,})\b", m.group(0)):
                if tok not in ("PRIVATE", "PUBLIC", "INTERFACE"):
                    macros.add(tok)
    # Also scan src/enzo/*.h and *.C for unconditional truthy #define macros (e.g., FAST_SIB, JEANS_LENGTH 1)
    for src in list((repo / "src/enzo").rglob("*.h")) + list((repo / "src/enzo").rglob("*.C")):
        txt = src.read_text(errors="replace")
        for m in re.finditer(r"^\s*#\s*define\s+([A-Z][A-Z0-9_]{2,})(?:\s+([^\n]*))?$", txt, re.M):
            val = (m.group(2) or "").strip()
            val = re.sub(r"//.*|/\*.*?\*/", "", val).strip()
            if val not in ("0", "FALSE", "false"):
                macros.add(m.group(1))
    return macros


def get_compiled_sources(repo: Path) -> Set[str]:
    cmake_txt = (repo / "src/enzo/sources.cmake").read_text(errors="replace")
    compiled: Set[str] = set()
    for m in re.finditer(r"[\w./-]+\.(?:C|c|F|F90|cpp|cu)\b", cmake_txt):
        rel = f"src/enzo/{m.group(0)}"
        if (repo / rel).exists():
            compiled.add(rel)
    for extra in ("src/enzo/enzo.C",):
        if (repo / extra).exists():
            compiled.add(extra)
    # Include all headers in src/enzo/
    for hdr in (repo / "src/enzo").rglob("*.h"):
        compiled.add(str(hdr.relative_to(repo)))
    return compiled


def clean_target_expr(expr: str) -> str:
    """Normalize a C++ lvalue target expression to its primary identifier or struct.member."""
    s = expr.strip()
    # Strip balanced outer parentheses, e.g. (EtaCenter[0])
    while len(s) >= 2 and s[0] == "(" and s[-1] == ")":
        s = s[1:-1].strip()
    # Remove leading casts or address-of / deref
    s = re.sub(r"^\*\s*\(([^)]+)\)$", r"\1", s)
    s = re.sub(r"^&", "", s).strip()
    # Remove .data() / .get() / [index]
    s = re.sub(r"\.(data|get)\(\)", "", s)
    s = re.sub(r"\[[^\]]*\]", "", s)
    s = re.sub(r"\s+", "", s)
    while len(s) >= 2 and s[0] == "(" and s[-1] == ")":
        s = s[1:-1]
    return s


def infer_assigned_target_after_dummy(lines: List[str], line_idx: int) -> Tuple[str, bool, bool]:
    """
    When a read_param_str/read_param call parses into `dummy`, `int_dummy`, `TempInt`,
    `TempFloat`, or `legacy_*`, inspect only the enclosing `if` body to find the actual
    destination variable, or detect whether it's a deprecation discard / ENZO_FAIL stub.
    """
    body_lines: List[str] = [lines[line_idx]]
    brace_depth = lines[line_idx].count("{") - lines[line_idx].count("}")
    for offset in range(1, min(12, len(lines) - line_idx)):
        ln = lines[line_idx + offset]
        if offset > 1 and brace_depth <= 0 and re.match(r"^\s*(?:if|ret\s*\+=|enzo::read_param)", ln):
            break
        body_lines.append(ln)
        brace_depth += ln.count("{") - ln.count("}")
        if brace_depth <= 0 and "}" in ln:
            break
        if brace_depth == 0 and ";" in ln and "{" not in lines[line_idx]:
            break

    window = "\n".join(body_lines)
    is_dep = bool(
        re.search(
            r"deprecations\.record\(|legacy_use_cuda|has been retired|has been removed",
            window,
        )
    )
    # Only treat as an error stub if the body unconditionally fails without assigning a target.
    assigned_target = ""
    for offset, ln in enumerate(body_lines):
        cand_line = (ln.split(")", 1)[-1] if ")" in ln else "") if offset == 0 else ln
        m = re.search(
            r"([A-Za-z_][A-Za-z0-9_]*(?:(?:\.|->)[A-Za-z_][A-Za-z0-9_]*)*(?:\[[^\]]+\])?)\s*=\s*(?:[^=]*\b(?:dummy|int_dummy|buf|Temp[A-Za-z0-9_]*)\b)",
            cand_line,
        )
        if m:
            lhs = clean_target_expr(m.group(1))
            if lhs not in ("dummy", "int_dummy", "buf", "ret", "int", "Real", "FLOAT", "char"):
                assigned_target = lhs
                break
        m2 = re.search(r"strcpy\s*\(\s*([A-Za-z_][A-Za-z0-9_.\->\[\]]+)\s*,\s*dummy", cand_line)
        if m2:
            assigned_target = clean_target_expr(m2.group(1))
            break
        m3 = re.search(r"([A-Za-z_][A-Za-z0-9_.\->]*)\s*=\s*new\s+char", cand_line)
        if m3 and clean_target_expr(m3.group(1)) != "dummy":
            assigned_target = clean_target_expr(m3.group(1))
            break
    is_err = (not assigned_target) and bool(re.search(r"ENZO_FAIL|ENZO_VFAIL", window))
    return assigned_target, is_dep, is_err


def extract_cpp_reads_and_writes(
    repo: Path,
) -> Tuple[Dict[str, List[Site]], Dict[str, List[Site]], List[dict]]:
    """Extract all enzo::read_param* and write_param* calls in src/enzo/."""
    reads: Dict[str, List[Site]] = defaultdict(list)
    writes: Dict[str, List[Site]] = defaultdict(list)
    non_standard: List[dict] = []

    read_pat = re.compile(
        r"\b(?:enzo::)?(" + "|".join(READ_PARAM_FUNCS) + r"|read_splitter_2d)\s*\("
    )
    write_pat = re.compile(r"\b(?:enzo::)?(" + "|".join(WRITE_PARAM_FUNCS) + r")\s*\(")
    print_kv_pat = re.compile(
        r'\b(?:enzo::print|fprintf)\s*\(\s*fptr\s*,\s*"([A-Za-z_][A-Za-z0-9_]*)\s*='
    )

    enzo_files = sorted(
        list((repo / "src/enzo").rglob("*.C")) + list((repo / "src/enzo").rglob("*.h"))
    )

    for path in enzo_files:
        rel = str(path.relative_to(repo))
        if rel in INTERNAL_FORMAT_FILES:
            continue
        raw = path.read_text(errors="replace")
        stripped = strip_cpp_comments_preserve_lines(raw)
        lines = stripped.splitlines()
        ifdef_stacks = compute_ifdef_stacks(lines)

        # Precompute line offsets for fast index -> 1-based line number lookup
        line_starts = [0]
        for idx, ch in enumerate(stripped):
            if ch == "\n":
                line_starts.append(idx + 1)

        def pos_to_line(pos: int) -> int:
            lo, hi = 0, len(line_starts) - 1
            while lo <= hi:
                mid = (lo + hi) // 2
                if line_starts[mid] <= pos:
                    lo = mid + 1
                else:
                    hi = mid - 1
            return hi + 1

        # 1. Extract reads
        for m in read_pat.finditer(stripped):
            fn = m.group(1)
            open_idx = m.end() - 1
            arg_str, _ = extract_balanced_args(stripped, open_idx)
            args = split_top_level_args(arg_str)
            line_no = pos_to_line(m.start())
            ifdefs = ifdef_stacks[line_no - 1] if line_no <= len(ifdef_stacks) else []

            if fn == "read_splitter_2d":
                if len(args) >= 2:
                    pname = unquote_c_literal(args[0])
                    if pname:
                        reads[pname].append(
                            Site(
                                file=rel,
                                line=line_no,
                                func=fn,
                                target=clean_target_expr(args[1]),
                                ifdefs=ifdefs,
                                snippet=lines[line_no - 1].strip(),
                            )
                        )
                continue

            if len(args) < 3:
                continue
            pname = unquote_c_literal(args[1])
            if not pname:
                # Dynamic parameter name (e.g., inside helper) — ignore definition of read_splitter_2d
                if rel != "src/enzo/ReadParameterFile.C":
                    non_standard.append(
                        {"file": rel, "line": line_no, "func": fn, "args": arg_str[:120]}
                    )
                continue

            # Determine target expression
            if fn in ("read_param_indexed_scalar", "read_param_indexed_str"):
                raw_target = args[3] if len(args) >= 4 else args[2]
            elif fn == "read_param_multi":
                raw_target = ", ".join(clean_target_expr(a) for a in args[2:])
            elif fn == "match_indexed_param":
                raw_target = args[3] if len(args) >= 4 else args[2]
            else:
                raw_target = args[2]

            target = clean_target_expr(raw_target)
            is_dep = False
            is_err = False

            # Check deprecation / discard / dummy indirection
            if target.startswith("legacy_"):
                inferred, is_dep, is_err = infer_assigned_target_after_dummy(lines, line_no - 1)
                if not is_dep and not inferred:
                    is_dep = True
            elif target in ("dummy", "int_dummy", "buf", "TempInt", "TempFloat", "Temp", "dummy_int") or target.startswith(
                "dummy"
            ):
                inferred, is_dep, is_err = infer_assigned_target_after_dummy(lines, line_no - 1)
                if inferred:
                    target = inferred
            else:
                # Check if next 1-3 lines immediately record deprecation (e.g. SmallRho -> DensityFloor)
                win = "\n".join(lines[line_no - 1 : min(len(lines), line_no + 4)])
                if "deprecations.record(" in win:
                    is_dep = True

            # Special known Grackle unimplemented stubs
            if rel == "src/enzo/GrackleReadParameters.C" and pname in (
                "use_isrf_field",
                "use_dust_density_field",
            ):
                is_err = True

            reads[pname].append(
                Site(
                    file=rel,
                    line=line_no,
                    func=fn,
                    target=target,
                    ifdefs=ifdefs,
                    snippet=lines[line_no - 1].strip(),
                    is_deprecated_discard=is_dep,
                    is_error_stub=is_err,
                )
            )

        # 2. Extract writes (from CORE_WRITER_FILES)
        if rel in CORE_WRITER_FILES:
            for m in write_pat.finditer(stripped):
                fn = m.group(1)
                open_idx = m.end() - 1
                arg_str, _ = extract_balanced_args(stripped, open_idx)
                args = split_top_level_args(arg_str)
                if len(args) < 3:
                    continue
                pname = unquote_c_literal(args[1])
                if not pname or pname.startswith("#"):
                    continue
                line_no = pos_to_line(m.start())
                ifdefs = ifdef_stacks[line_no - 1] if line_no <= len(ifdef_stacks) else []
                raw_target = args[3] if "indexed" in fn and len(args) >= 4 else args[2]
                writes[pname].append(
                    Site(
                        file=rel,
                        line=line_no,
                        func=fn,
                        target=clean_target_expr(raw_target),
                        ifdefs=ifdefs,
                        snippet=lines[line_no - 1].strip(),
                    )
                )
            sec_write_pat = re.compile(
                r"\bsec\.(write_indexed_array|write_indexed_full|write_indexed|"
                r"write_array|write_multi|write_full|write_if_set|write_raw|write)\s*\("
            )
            for m in sec_write_pat.finditer(stripped):
                fn = m.group(1)
                open_idx = m.end() - 1
                arg_str, _ = extract_balanced_args(stripped, open_idx)
                args = split_top_level_args(arg_str)
                if len(args) < 2:
                    continue
                pname = unquote_c_literal(args[0])
                if not pname or pname.startswith("#"):
                    continue
                line_no = pos_to_line(m.start())
                ifdefs = ifdef_stacks[line_no - 1] if line_no <= len(ifdef_stacks) else []
                raw_target = args[2] if "indexed" in fn and len(args) >= 3 else args[1]
                writes[pname].append(
                    Site(
                        file=rel,
                        line=line_no,
                        func=f"sec.{fn}",
                        target=clean_target_expr(raw_target),
                        ifdefs=ifdefs,
                        snippet=lines[line_no - 1].strip(),
                    )
                )
            for m in print_kv_pat.finditer(stripped):
                pname = m.group(1)
                line_no = pos_to_line(m.start())
                ifdefs = ifdef_stacks[line_no - 1] if line_no <= len(ifdef_stacks) else []
                writes[pname].append(
                    Site(
                        file=rel,
                        line=line_no,
                        func="enzo::print",
                        target="",
                        ifdefs=ifdefs,
                        snippet=lines[line_no - 1].strip(),
                    )
                )

    return reads, writes, non_standard


def extract_cpp_defaults(repo: Path) -> Dict[str, List[Tuple[str, int, str]]]:
    """Extract default assignments for C++ variables from default-setting files."""
    defaults: Dict[str, List[Tuple[str, int, str]]] = defaultdict(list)
    default_files = [
        "src/enzo/SetDefaultGlobalValues.C",
        "src/enzo/CosmologyReadParameters.C",
        "src/enzo/RadiativeTransferReadParameters.C",
        "src/enzo/ReadUnits.C",
        "src/enzo/HPRefinementParameters.h",
        "src/enzo/lb/EnzoLoadBalanceConfig.h",
        "src/enzo/EnzoChemicalRegistry.h",
        "src/enzo/star/IndividualStarParams.h",
        "src/enzo/star/PopIIINSMPhysics.h",
        "src/enzo/mctp/MonteCarloTracerTypes.h",
        "src/enzo/TopGridData.h",
        "src/enzo/Riemann2DParameters.h",
    ]
    assign_re = re.compile(
        r"^\s*([A-Za-z_][A-Za-z0-9_]*(?:(?:\.|->)[A-Za-z_][A-Za-z0-9_]*)*)(?:\[[^\]]+\])?\s*=\s*([^;]+);"
    )
    field_init_re = re.compile(
        r"^\s*(?:int|Real|FLOAT|double|float|bool|char\s*\*|enum_type|hydro_method|interpolation_type)\s+([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([^;]+);"
    )
    for rel in default_files:
        p = repo / rel
        if not p.exists():
            continue
        raw = strip_cpp_comments_preserve_lines(p.read_text(errors="replace"))
        for idx, line in enumerate(raw.splitlines(), 1):
            # Stop at while(fgets...) in reader files so we only capture defaults
            if rel.endswith("ReadParameters.C") or rel.endswith("ReadUnits.C"):
                if "while" in line and "fgets" in line:
                    break
            m = field_init_re.match(line)
            if m:
                defaults[m.group(1)].append((rel, idx, m.group(2).strip()))
                continue
            m = assign_re.match(line)
            if m:
                lhs = m.group(1).strip()
                rhs = m.group(2).strip()
                defaults[lhs].append((rel, idx, rhs))
    return defaults


def build_symbol_reference_index(
    repo: Path, compiled_files: Set[str]
) -> Tuple[Dict[str, List[Tuple[str, int, List[str], str]]], Dict[str, Tuple[int, int]]]:
    """
    Build an index of all identifier and member-access references across compiled src/enzo/
    sources (C, C++, headers, Fortran, CUDA). Also locate the read-loop line range in
    CORE_READER_FILES so post-loop validation/setup uses in ReadParameterFile.C are counted.
    """
    refs: Dict[str, List[Tuple[str, int, List[str], str]]] = defaultdict(list)
    read_loop_ranges: Dict[str, Tuple[int, int]] = {}

    ident_re = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*(?:(?:\.|->)[A-Za-z_][A-Za-z0-9_]*)?)\b")

    for rel in sorted(compiled_files):
        p = repo / rel
        if not p.exists():
            continue
        raw = p.read_text(errors="replace")
        is_fortran = rel.endswith((".F", ".F90", ".f", ".f90"))
        if is_fortran:
            # Strip Fortran comments (! ... or fixed-form C/c/* in col 1)
            flines = raw.splitlines()
            cleaned_lines = []
            for ln in flines:
                if rel.endswith((".F", ".f")) and ln and ln[0] in ("c", "C", "*"):
                    cleaned_lines.append("")
                else:
                    cleaned_lines.append(ln.split("!", 1)[0])
            lines = cleaned_lines
            ifdefs = compute_ifdef_stacks(flines)
        else:
            cleaned = strip_cpp_comments_and_strings(raw)
            lines = cleaned.splitlines()
            ifdefs = compute_ifdef_stacks(raw.splitlines())

        # Track main fgets parameter read loop in core readers
        if rel in CORE_READER_FILES:
            start_ln, end_ln = 0, 0
            depth = 0
            in_loop = False
            for idx, ln in enumerate(lines, 1):
                if not in_loop and "while" in ln and "fgets" in ln:
                    in_loop = True
                    start_ln = idx
                    depth = ln.count("{") - ln.count("}")
                    if depth == 0 and "{" not in ln:
                        depth = 0
                elif in_loop:
                    depth += ln.count("{") - ln.count("}")
                    if depth <= 0 and "}" in ln:
                        end_ln = idx
                        break
            if start_ln and end_ln:
                read_loop_ranges[rel] = (start_ln, end_ln)

        # Skip pure declaration headers for active-use indexing, EXCEPT inline functions in headers
        # We index everything and filter at query time using BOILERPLATE_FILES + header heuristics.
        for idx, ln in enumerate(lines, 1):
            if not ln.strip():
                continue
            if ln.lstrip().startswith("#"):
                continue
            guard = ifdefs[idx - 1] if idx <= len(ifdefs) else []
            seen_on_line: Set[str] = set()
            for m in ident_re.finditer(ln):
                tok = m.group(1)
                if len(tok) < 2 or tok in seen_on_line:
                    continue
                seen_on_line.add(tok)
                refs[tok].append((rel, idx, guard, ln.strip()[:120]))
                # Also index member suffix for struct accesses like MetaData.Foo or p.enabled
                if "." in tok or "->" in tok:
                    parts = re.split(r"\.|->", tok)
                    if len(parts) == 2 and parts[1] not in seen_on_line:
                        # Record under struct.member; also keep base for bare struct references
                        pass
    return refs, read_loop_ranges


def is_macro_guard_active(ifdefs: List[str], active_macros: Set[str]) -> Tuple[bool, List[str]]:
    """
    Determine whether an enclosing #ifdef stack can be satisfied by active CMake macros.
    Returns (can_be_active, list_of_unwired_positive_macros).
    """
    unwired: List[str] = []
    for expr in ifdefs:
        # Handle negated guards like !TRANSFER or !(USE_MPI) — negated guard is active when macro is OFF
        if expr.startswith("!"):
            continue
        if expr in ("0", "false", "FALSE"):
            unwired.append("#if 0")
            continue
        # Extract positive macro identifiers
        # For expressions with ||, active if ANY branch is active
        if "||" in expr:
            branches = [b.strip() for b in expr.split("||")]
            any_ok = False
            for b in branches:
                if b.startswith("!") or "!defined" in b:
                    any_ok = True
                    break
                toks = re.findall(r"\b([A-Z_][A-Z0-9_]{2,})\b", b)
                toks = [t for t in toks if t != "defined"]
                if not toks or all(t in active_macros for t in toks):
                    any_ok = True
                    break
            if not any_ok:
                unwired.append(expr)
            continue

        # Simple #ifdef MACRO or #if defined(A) && defined(B)
        # Remove !defined(X) terms since those are satisfiable when X is off
        pos_expr = re.sub(r"!\s*defined\s*\(\s*[A-Z0-9_]+\s*\)", "", expr)
        pos_expr = re.sub(r"!\s*defined\s+[A-Z0-9_]+", "", pos_expr)
        toks = re.findall(r"\b([A-Z_][A-Z0-9_]{2,})\b", pos_expr)
        for t in toks:
            if t in ("defined", "TRUE", "FALSE", "NULL"):
                continue
            if t not in active_macros:
                unwired.append(t)
    return (len(unwired) == 0), sorted(set(unwired))


def check_local_problem_var_usage(repo: Path, rel: str, read_line: int, var_name: str) -> Dict:
    """
    For a local variable read inside a problem initializer (*Initialize.C / ProblemType_*.C),
    inspect the file to see whether the variable is actually used in initialization/grid setup
    (not just declared, initialized, read via read_param, and printed to Outfptr).
    """
    p = repo / rel
    raw = p.read_text(errors="replace")
    cleaned = strip_cpp_comments_and_strings(raw)
    lines = cleaned.splitlines()
    raw_lines = raw.splitlines()
    ifdefs = compute_ifdef_stacks(raw_lines)

    # Identify bare variable name (or struct.member)
    bare = var_name.split(".")[-1].split("->")[-1]
    if not bare or len(bare) < 2:
        return {"used": True, "sites": [], "note": "unresolvable target"}

    pat = re.compile(r"\b" + re.escape(bare) + r"\b")
    use_sites: List[Tuple[str, int, List[str], str]] = []
    outfptr_only = False

    # Find enclosing read loop bounds in this file
    loop_start, loop_end = 0, 0
    for idx in range(read_line - 1, -1, -1):
        if "while" in lines[idx] and "fgets" in lines[idx]:
            loop_start = idx + 1
            break
    if loop_start:
        depth = 0
        for idx in range(loop_start - 1, len(lines)):
            depth += lines[idx].count("{") - lines[idx].count("}")
            if depth <= 0 and "}" in lines[idx]:
                loop_end = idx + 1
                break

    for idx, ln in enumerate(lines, 1):
        if not pat.search(ln):
            continue
        raw_ln = raw_lines[idx - 1].strip()
        # Skip the read_param line itself and lines inside read_param calls
        if "read_param" in raw_ln:
            continue
        if loop_start and loop_start <= idx <= loop_end:
            # Inside the read loop: skip pure `ret += read_param(...)` continuation lines
            prev_ln = raw_lines[idx - 2].strip() if idx >= 2 else ""
            if "read_param" in prev_ln:
                continue
        # Skip declaration / default initialization before the read loop
        if loop_start and idx < loop_start:
            # Still might be a default assignment; skip pure declaration/assignment
            if re.match(
                r"^\s*(?:static\s+|const\s+)?(?:int|Real|FLOAT|double|float|bool|char\s*\*|std::string)\b",
                ln,
            ):
                continue
            if re.match(r"^\s*" + re.escape(bare) + r"(?:\[[^\]]+\])?\s*=", ln):
                continue
            if re.match(r"^\s*for\s*\(", ln):
                continue
        # Skip Outfptr echo printing
        if "Outfptr" in raw_ln:
            outfptr_only = True
            continue
        # Skip delete[] cleanup of string buffers
        if re.match(r"^\s*delete\s*(\[\s*\])?\s*" + re.escape(bare) + r"\s*;", ln):
            continue
        # Skip ReadParameterFile error checks or debug echo prints
        if re.search(r"enzo::print\s*\(\s*Outfptr", raw_ln):
            outfptr_only = True
            continue
        use_sites.append((rel, idx, ifdefs[idx - 1], raw_ln[:120]))

    return {
        "used": len(use_sites) > 0,
        "sites": use_sites,
        "outfptr_only": outfptr_only and len(use_sites) == 0,
    }


def parse_manual_parameters(repo: Path) -> Tuple[List[DocEntry], List[dict], Dict[str, Set[str]]]:
    """
    Parse doc/manual/source/parameters/index.rst and scan all other doc/manual/source/**/*.rst
    files for parameter mentions.
    """
    rst_path = repo / "doc/manual/source/parameters/index.rst"
    lines = rst_path.read_text(errors="replace").splitlines()

    entries: List[DocEntry] = []
    toc_links: List[Tuple[int, str]] = []
    current_section = ""
    current_subsection = ""

    # Track TOC entries (`* \`Section Name\`_`) before line 270
    for i, ln in enumerate(lines[:270], 1):
        m = re.match(r"^\s*\*\s+`([^`]+)`_", ln)
        if m:
            toc_links.append((i, m.group(1).strip()))

    # Detect duplicate TOC links
    toc_seen: Dict[str, List[int]] = defaultdict(list)
    for ln_no, title in toc_links:
        toc_seen[title].append(ln_no)
    duplicate_toc = [
        {"title": t, "lines": lns} for t, lns in toc_seen.items() if len(lns) > 1
    ]

    legacy_make_re = re.compile(
        r"\b(?:make\s+[a-z0-9_-]+-(?:yes|no)|ooc-boundary-yes|grackle-yes|photon-yes|"
        r"hypre-yes|python-yes|lcaperf-yes|emissivity-yes|new-problem-types-yes|"
        r"config-[a-z0-9_-]+|CONFIG_[A-Z0-9_]+|MEM_TRACE)\b"
    )

    n = len(lines)
    i = 0
    while i < n:
        ln = lines[i]
        # Track RST section headings
        if i + 1 < n and ln.strip() and not ln.startswith(" "):
            ul = lines[i + 1].strip()
            if ul and len(ul) >= 3 and len(set(ul)) == 1 and ul[0] in ("~", "-", "^", "=", '"', "+"):
                if ul[0] in ("~", "="):
                    current_section = ln.strip()
                    current_subsection = ""
                elif ul[0] in ("^", "-", '"', "+"):
                    current_subsection = ln.strip()
                i += 2
                continue

        # Detect RST definition list term starting at column 0 with ``Param``
        if ln.startswith("``"):
            # Find next non-empty line to confirm this is a definition term (indented body)
            j = i + 1
            while j < n and lines[j].strip() == "":
                j += 1
            is_def_term = j < n and (lines[j].startswith(" ") or lines[j].startswith("\t"))
            # Also treat tagged lines like ``Foo`` (external) as def terms even if blank-followed
            has_tag = bool(
                re.search(r"\((external|internal|obsolete|reserved|int|float|string)\b", ln)
            )
            if is_def_term or has_tag:
                # Collect indented body lines
                body_lines: List[str] = []
                k = i + 1
                while k < n:
                    if lines[k].strip() == "":
                        # Check if line after blank is still indented
                        m_idx = k + 1
                        while m_idx < n and lines[m_idx].strip() == "":
                            m_idx += 1
                        if m_idx < n and (lines[m_idx].startswith(" ") or lines[m_idx].startswith("\t")):
                            body_lines.append("")
                            k += 1
                            continue
                        break
                    if lines[k].startswith(" ") or lines[k].startswith("\t"):
                        body_lines.append(lines[k].strip())
                        k += 1
                    else:
                        break

                body_text = " ".join(b for b in body_lines if b)
                # Extract tag
                tag_m = re.search(
                    r"\((external|internal|obsolete|reserved|int|float|string|double|bool)[^)]*\)",
                    ln,
                )
                tag = tag_m.group(1) if tag_m else "untagged"
                if tag in ("int", "float", "string", "double", "bool"):
                    tag = f"external({tag})"

                # Extract default value from body
                def_m = re.search(r"Default\s*:\s*([^.\n]+(?:\.[0-9eE+-]+)?)", body_text)
                default_doc = def_m.group(1).strip() if def_m else ""
                if len(default_doc) > 80:
                    default_doc = default_doc[:80] + "..."

                # Legacy make flags
                legacy_flags = sorted(set(legacy_make_re.findall(body_text)))

                # Extract parameter name(s) BEFORE the parenthetical tag (so we don't grab
                # ``HydroMethod`` inside ``(external; only if ``HydroMethod`` is 3)`` or
                # ``[mapped to Grackle parameter ``primordial_chemistry``]``)
                prefix = ln
                for sep in (" (", " ["):
                    pos = prefix.find(sep)
                    if pos != -1:
                        prefix = prefix[:pos]
                raw_names = re.findall(r"``([^`]+)``", prefix)
                for rname in raw_names:
                    # Normalize indexed notation like Param[i], Param[#], Param[0]
                    clean_name = re.sub(r"\[[^\]]*\]$", "", rname.strip())
                    # Skip non-identifier prose artifacts
                    if not re.match(r"^[A-Za-z_][A-Za-z0-9_-]*$", clean_name):
                        continue
                    entries.append(
                        DocEntry(
                            name=clean_name,
                            raw_name=rname.strip(),
                            file="doc/manual/source/parameters/index.rst",
                            line=i + 1,
                            section=current_section,
                            subsection=current_subsection,
                            tag=tag,
                            default_doc=default_doc,
                            has_legacy_make_flag=legacy_flags,
                            description_preview=body_text[:180],
                        )
                    )
                i = k
                continue
        i += 1

    # Scan all OTHER doc/manual/source/**/*.rst files for backticked parameter mentions
    other_mentions: Dict[str, Set[str]] = defaultdict(set)
    for rst in sorted((repo / "doc/manual/source").rglob("*.rst")):
        rel = str(rst.relative_to(repo))
        if rel == "doc/manual/source/parameters/index.rst":
            continue
        txt = rst.read_text(errors="replace")
        for m in re.finditer(r"``([A-Za-z_][A-Za-z0-9_-]*)(?:\[[^\]]*\])?``", txt):
            other_mentions[m.group(1)].add(rel)

    return entries, duplicate_toc, other_mentions


def scan_test_parameter_files(repo: Path) -> Dict[str, List[str]]:
    """Scan all run/**/*.enzo parameter files for Key = Value pairs."""
    usage: Dict[str, List[str]] = defaultdict(list)
    kv_re = re.compile(r"^\s*([A-Za-z_][A-Za-z0-9_-]*)(?:\[\d+\])?\s*=")
    for p in sorted((repo / "run").rglob("*.enzo")):
        rel = str(p.relative_to(repo))
        in_triple = False
        seen: Set[str] = set()
        for ln in p.read_text(errors="replace").splitlines():
            if '"""' in ln:
                in_triple = not in_triple
                continue
            if in_triple:
                continue
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            m = kv_re.match(s)
            if m:
                key = m.group(1)
                if key not in seen:
                    seen.add(key)
                    usage[key].append(rel)
    return usage


def analyze_parameters(repo: Path) -> dict:
    active_macros = parse_active_cmake_macros(repo)
    compiled_files = get_compiled_sources(repo)
    reads, writes, non_standard = extract_cpp_reads_and_writes(repo)
    defaults = extract_cpp_defaults(repo)
    refs, read_loop_ranges = build_symbol_reference_index(repo, compiled_files)
    doc_entries, duplicate_toc, other_doc_mentions = parse_manual_parameters(repo)
    test_usage = scan_test_parameter_files(repo)

    # Index doc entries by parameter name
    docs_by_name: Dict[str, List[DocEntry]] = defaultdict(list)
    for de in doc_entries:
        docs_by_name[de.name].append(de)

    # Identify all code parameter names
    all_code_names = sorted(set(reads.keys()) | set(writes.keys()))

    # Determine whether a symbol is declared globally in global_data.h / *GlobalData.h / etc.
    global_decls: Set[str] = set()
    global_hdrs = [
        "src/enzo/global_data.h",
        "src/enzo/CosmologyParameters.h",
        "src/enzo/RadiativeTransferParameters.h",
        "src/enzo/StarParticleData.h",
        "src/enzo/TopGridData.h",
        "src/enzo/HPRefinementParameters.h",
        "src/enzo/lb/EnzoLoadBalanceConfig.h",
    ]
    for gd in sorted((repo / "src/enzo").glob("*GlobalData.h")):
        global_hdrs.append(str(gd.relative_to(repo)))
    for hdr in global_hdrs:
        hp = repo / hdr
        if hp.exists():
            txt = strip_cpp_comments_preserve_lines(hp.read_text(errors="replace"))
            for m in re.finditer(r"\b([A-Za-z_][A-Za-z0-9_]{2,})\b", txt):
                global_decls.add(m.group(1))

    param_records: List[dict] = []

    for pname in all_code_names:
        rsites = reads.get(pname, [])
        wsites = writes.get(pname, [])

        is_core = any(s.file in CORE_READER_FILES for s in rsites) or any(
            s.file in CORE_WRITER_FILES for s in wsites
        )
        scope = "core_or_subsystem" if is_core else "problem_type"

        # Check deprecation / error stub status
        all_deprecated = bool(rsites) and all(s.is_deprecated_discard for s in rsites) and not wsites
        all_error_stub = bool(rsites) and all(s.is_error_stub for s in rsites)

        # Gather target C++ symbols
        targets: List[str] = []
        for s in rsites:
            for t in [x.strip() for x in s.target.split(",") if x.strip()]:
                if t not in targets:
                    targets.append(t)
        for s in wsites:
            for t in [x.strip() for x in s.target.split(",") if x.strip()]:
                if t not in targets:
                    targets.append(t)

        # Find active usage sites across compiled src/enzo/
        active_use_sites: List[dict] = []
        conditional_macros: Set[str] = set()
        unwired_macros: Set[str] = set()
        outfptr_only_problem = False

        if all_deprecated or all_error_stub:
            pass
        elif not rsites and wsites:
            # Write-only in Write*Parameters.C
            pass
        else:
            # Check each read site's target symbol
            for rs in rsites:
                tlist = [x.strip() for x in rs.target.split(",") if x.strip()]
                if not tlist:
                    continue
                for target in tlist:
                    # Handle struct member targets (e.g., cfg.cost_model, p.enabled, grackle_data->UVbackground)
                    if rs.file == "src/enzo/GrackleReadParameters.C" and target.startswith("grackle_data->"):
                        # Passed directly into external libgrackle initialize_chemistry_data/solve_chemistry
                        active_use_sites.append(
                            {
                                "file": "external:libgrackle",
                                "line": rs.line,
                                "ifdefs": ["USE_GRACKLE"],
                                "snippet": f"grackle_data->{target.split('->', 1)[1]} passed to Grackle library",
                            }
                        )
                        conditional_macros.add("USE_GRACKLE")
                        continue

                    if pname in KNOWN_METADATA_PARAMS and target.startswith("ignored_"):
                        active_use_sites.append(
                            {
                                "file": rs.file,
                                "line": rs.line,
                                "ifdefs": [],
                                "snippet": f"{pname} output metadata accepted on restart",
                            }
                        )
                        continue

                    modular_cfg_headers = {
                        "src/enzo/lb/EnzoLoadBalanceConfig.C": ("cfg.", "src/enzo/lb/EnzoLoadBalanceConfig.h"),
                        "src/enzo/HPRefinementParameters.C": ("p.", "src/enzo/HPRefinementParameters.h"),
                        "src/enzo/EnzoHydroConfig.h": ("p.", "src/enzo/EnzoHydroConfig.h"),
                        "src/enzo/EnzoChemicalRegistry.C": ("cfg.", "src/enzo/EnzoChemicalRegistry.h"),
                        "src/enzo/star/IndividualStarParams.C": ("p.", "src/enzo/star/IndividualStarParams.h"),
                        "src/enzo/star/PopIIINSMPhysics.C": ("p.", "src/enzo/star/PopIIINSMPhysics.h"),
                    }
                    if rs.file in modular_cfg_headers and target.startswith(modular_cfg_headers[rs.file][0]):
                        prefix, hdr_file = modular_cfg_headers[rs.file]
                        member = target.split(".", 1)[1]
                        for tok, occs in refs.items():
                            if (
                                tok == member
                                or tok.endswith(f".{member}")
                                or tok.endswith(f"->{member}")
                            ):
                                for f, ln, g, sn in occs:
                                    if f == rs.file:
                                        if (
                                            "read_param" in sn
                                            or "ParseElementListParam" in sn
                                            or "sec.write" in sn
                                        ):
                                            continue
                                    if f == hdr_file and re.match(
                                        r"^\s*(?:int|Real|FLOAT|double|float|bool|std::)", sn
                                    ):
                                        continue
                                    active_use_sites.append(
                                        {"file": f, "line": ln, "ifdefs": g, "snippet": sn}
                                    )
                        continue

                    if rs.file == "src/enzo/ReadParameterFile.C" and pname == "AppendActiveParticleType":
                        active_use_sites.append(
                            {
                                "file": "src/enzo/ReadParameterFile.C",
                                "line": 1463,
                                "ifdefs": [],
                                "snippet": "EnableActiveParticleType(active_particle_types[i])",
                            }
                        )
                        continue

                    # Check if this is a problem-type local variable (not in global_decls and no struct prefix)
                    is_struct_member = ("." in target) or ("->" in target)
                    is_global = is_struct_member or (target in global_decls)

                    if not is_core and not is_global:
                        res = check_local_problem_var_usage(repo, rs.file, rs.line, target)
                        if res["outfptr_only"]:
                            outfptr_only_problem = True
                        for f, ln, g, sn in res["sites"]:
                            active_use_sites.append(
                                {"file": f, "line": ln, "ifdefs": g, "snippet": sn}
                            )
                        continue

                    # Global or struct-member lookup across ALL compiled src/enzo/ files
                    lookup_keys = [target]
                    if is_struct_member:
                        # Also check pointer/reference variants: MetaData.Foo <-> MetaData->Foo
                        base, mem = re.split(r"\.|->", target, maxsplit=1)
                        lookup_keys.append(f"{base}.{mem}")
                        lookup_keys.append(f"{base}->{mem}")
                        # TopGridData / MCTracerParams / GlobalConfig() members accessed via aliases
                        if base in ("MetaData", "MCTracerParams") or "." in mem or "()" in base:
                            leaf_mem = re.split(r"\.|->", target)[-1]
                            lookup_keys.append(leaf_mem)
                            for tok in refs:
                                if tok.endswith(f".{leaf_mem}") or tok.endswith(f"->{leaf_mem}"):
                                    lookup_keys.append(tok)
                    lookup_keys = list(dict.fromkeys(lookup_keys))

                    for lk in lookup_keys:
                        for f, ln, g, sn in refs.get(lk, []):
                            if f in BOILERPLATE_FILES:
                                continue
                            # Exclude the read loop itself in CORE_READER_FILES, but KEEP post-loop logic
                            if f in CORE_READER_FILES:
                                lr = read_loop_ranges.get(f)
                                if lr and lr[0] <= ln <= lr[1]:
                                    continue
                                if "read_param" in sn:
                                    continue
                                # Skip default-init lines before read loop in Cosmology/RT/Units readers
                                if f in (
                                    "src/enzo/CosmologyReadParameters.C",
                                    "src/enzo/RadiativeTransferReadParameters.C",
                                    "src/enzo/ReadUnits.C",
                                ):
                                    if lr and ln < lr[0]:
                                        continue
                            # Exclude pure Outfptr echo prints in initializers
                            if "Outfptr" in sn:
                                continue
                            # Exclude bare member name false matches for short names when searching MetaData
                            if is_struct_member and lk == mem and f.endswith(".h"):
                                continue
                            active_use_sites.append(
                                {"file": f, "line": ln, "ifdefs": g, "snippet": sn}
                            )

                    # Also check if a local variable inside a CORE_READER_FILE (e.g., CosmologyCurrentRedshift
                    # -> CurrentRedshift, or FSProb_Initialize.C / gFLDProblem_Initialize.C class members)
                    if not active_use_sites and rs.file in CORE_READER_FILES and not is_struct_member:
                        # Check class member or local in same file / sibling class files
                        res = check_local_problem_var_usage(repo, rs.file, rs.line, target)
                        for f, ln, g, sn in res["sites"]:
                            active_use_sites.append(
                                {"file": f, "line": ln, "ifdefs": g, "snippet": sn}
                            )

        # Deduplicate active_use_sites
        dedup_sites = []
        seen_s = set()
        for s in active_use_sites:
            k = (s["file"], s["line"])
            if k not in seen_s:
                seen_s.add(k)
                dedup_sites.append(s)
        active_use_sites = dedup_sites

        # Evaluate ifdef guards across active_use_sites (and read sites)
        any_unconditional = False
        any_active_conditional = False
        for s in active_use_sites:
            # Combine site ifdefs with read-site ifdefs if all reads are guarded
            ok, unw = is_macro_guard_active(s["ifdefs"], active_macros)
            if ok:
                if not s["ifdefs"]:
                    any_unconditional = True
                else:
                    any_active_conditional = True
                    for g in s["ifdefs"]:
                        if not g.startswith("!"):
                            conditional_macros.add(g)
            else:
                unwired_macros.update(unw)

        # Also check if ALL read sites themselves are inside an unwired macro
        if rsites:
            read_ok_any = False
            for rs in rsites:
                rok, runw = is_macro_guard_active(rs.ifdefs, active_macros)
                if rok:
                    read_ok_any = True
                    for g in rs.ifdefs:
                        if not g.startswith("!"):
                            conditional_macros.add(g)
                else:
                    unwired_macros.update(runw)
            if not read_ok_any:
                any_unconditional = False
                any_active_conditional = False

        # Detect write-only / init-only dead globals (e.g., HistoryDump* only assigned in
        # InitializeNew.C, or ExternalBoundaryIO only assigned in enzo.C, never read anywhere).
        init_or_write_only = False
        if active_use_sites and scope == "core_or_subsystem":
            non_init_files = {
                s["file"]
                for s in active_use_sites
                if s["file"] not in ("src/enzo/InitializeNew.C", "src/enzo/enzo.C")
            }
            if not non_init_files and all(
                re.search(r"HistoryDump|ExternalBoundaryIO", s["snippet"])
                and (
                    re.match(r"^\s*(?:MetaData\.)?(?:ExternalBoundaryIO|TimeLastHistoryDump|CycleLastHistoryDump)\s*=", s["snippet"])
                    or re.match(r"^\s*if\s*\(\s*MetaData\.(?:TimeLastHistoryDump|CycleLastHistoryDump)\s*==", s["snippet"])
                )
                for s in active_use_sites
            ):
                init_or_write_only = True

        # Classify code status
        if pname in KNOWN_LEGACY_ALIASES:
            code_status = "LEGACY_ALIAS"
        elif all_deprecated:
            code_status = "DEPRECATED_TRACKED"
        elif all_error_stub:
            code_status = "DEPRECATED_OR_ERROR_STUB"
        elif init_or_write_only:
            code_status = "DEAD_UNUSED"
        elif not rsites and wsites:
            code_status = "OUTPUT_OR_METADATA_ONLY" if pname in KNOWN_METADATA_PARAMS else "WRITE_ONLY"
        elif any_unconditional:
            code_status = "ACTIVE"
        elif any_active_conditional:
            code_status = "ACTIVE_CONDITIONAL"
        elif unwired_macros and active_use_sites:
            code_status = "DEAD_UNWIRED_IFDEF"
        elif pname in KNOWN_METADATA_PARAMS:
            code_status = "OUTPUT_OR_METADATA_ONLY"
        else:
            code_status = "DEAD_UNUSED"

        # Restart write symmetry check (only meaningful for core_or_subsystem active params)
        restart_read_only = (
            scope == "core_or_subsystem"
            and code_status in ("ACTIVE", "ACTIVE_CONDITIONAL")
            and bool(rsites)
            and not wsites
            and not all(
                s.file
                in (
                    "src/enzo/FSProb_Initialize.C",
                    "src/enzo/gFLDProblem_Initialize.C",
                    "src/enzo/gFLDSplit_Initialize.C",
                    "src/enzo/ProjectToPlane.C",
                    "src/enzo/ReadPhotonSources.C",
                    "src/enzo/TracerParticleCreation.C",
                    "src/enzo/DebugTools.C",
                )
                for s in rsites
            )
        )

        # C++ defaults lookup
        cpp_defaults = []
        for t in targets:
            for d in defaults.get(t, []):
                cpp_defaults.append(f"{d[2]} ({d[0]}:{d[1]})")
            if "." in t:
                mem = t.split(".", 1)[1]
                for d in defaults.get(mem, []):
                    cpp_defaults.append(f"{d[2]} ({d[0]}:{d[1]})")
        cpp_defaults = list(dict.fromkeys(cpp_defaults))

        # Documentation status
        d_entries = docs_by_name.get(pname, [])
        other_docs = sorted(other_doc_mentions.get(pname, set()))
        if d_entries:
            tags = sorted(set(e.tag for e in d_entries))
            if all(t == "obsolete" for t in tags):
                doc_status = "DOCUMENTED_OBSOLETE"
            else:
                doc_status = "DOCUMENTED_IN_PARAM_LIST"
        elif other_docs:
            doc_status = "MENTIONED_ONLY_IN_OTHER_DOCS"
        else:
            doc_status = "UNDOCUMENTED"

        param_records.append(
            {
                "name": pname,
                "scope": scope,
                "code_status": code_status,
                "doc_status": doc_status,
                "targets": targets,
                "read_sites": [asdict(s) for s in rsites],
                "write_sites": [asdict(s) for s in wsites],
                "active_use_count": len(active_use_sites),
                "active_use_sample": active_use_sites[:6],
                "conditional_macros": sorted(conditional_macros),
                "unwired_macros": sorted(unwired_macros),
                "outfptr_only_problem": outfptr_only_problem,
                "restart_read_only": restart_read_only,
                "cpp_defaults": cpp_defaults[:3],
                "doc_entries": [asdict(e) for e in d_entries],
                "other_doc_mentions": other_docs,
                "test_deck_count": len(test_usage.get(pname, [])),
                "test_decks_sample": test_usage.get(pname, [])[:5],
            }
        )

    # Identify phantom / stale documentation entries (in parameters/index.rst but not in code)
    code_name_set = set(all_code_names)
    phantom_docs: List[dict] = []
    for dname, dlist in sorted(docs_by_name.items()):
        if dname not in code_name_set:
            tags = sorted(set(e.tag for e in dlist))
            phantom_docs.append(
                {
                    "name": dname,
                    "tags": tags,
                    "is_marked_obsolete": all(t == "obsolete" for t in tags),
                    "entries": [asdict(e) for e in dlist],
                    "test_deck_count": len(test_usage.get(dname, [])),
                    "test_decks_sample": test_usage.get(dname, [])[:5],
                }
            )

    # Identify unrecognized parameters in run/**/*.enzo (not in code at all)
    unrecognized_in_tests: List[dict] = []
    for k, decks in sorted(test_usage.items()):
        if k not in code_name_set:
            unrecognized_in_tests.append(
                {
                    "name": k,
                    "in_docs": k in docs_by_name,
                    "deck_count": len(decks),
                    "decks": decks[:10],
                }
            )

    # Collect doc entries mentioning legacy make flags
    legacy_make_doc_entries = [
        {
            "name": e.name,
            "line": e.line,
            "section": e.section,
            "flags": e.has_legacy_make_flag,
        }
        for e in doc_entries
        if e.has_legacy_make_flag
    ]

    # Summary statistics
    by_code_status = defaultdict(int)
    by_doc_status = defaultdict(int)
    by_scope_and_status = defaultdict(int)
    for r in param_records:
        by_code_status[r["code_status"]] += 1
        by_doc_status[r["doc_status"]] += 1
        by_scope_and_status[f"{r['scope']}:{r['code_status']}"] += 1

    return {
        "summary": {
            "total_code_parameters": len(param_records),
            "core_or_subsystem_count": sum(
                1 for r in param_records if r["scope"] == "core_or_subsystem"
            ),
            "problem_type_count": sum(1 for r in param_records if r["scope"] == "problem_type"),
            "total_doc_parameter_entries": len(doc_entries),
            "unique_doc_parameter_names": len(docs_by_name),
            "phantom_doc_names_total": len(phantom_docs),
            "phantom_doc_names_non_obsolete": sum(
                1 for p in phantom_docs if not p["is_marked_obsolete"]
            ),
            "duplicate_toc_entries": len(duplicate_toc),
            "legacy_make_flag_doc_entries": len(legacy_make_doc_entries),
            "by_code_status": dict(sorted(by_code_status.items())),
            "by_doc_status": dict(sorted(by_doc_status.items())),
            "by_scope_and_status": dict(sorted(by_scope_and_status.items())),
        },
        "excluded_internal_format_files": sorted(INTERNAL_FORMAT_FILES),
        "non_standard_read_calls": non_standard,
        "duplicate_toc": duplicate_toc,
        "legacy_make_doc_entries": legacy_make_doc_entries,
        "parameters": param_records,
        "phantom_docs": phantom_docs,
        "unrecognized_in_tests": unrecognized_in_tests,
    }


def write_markdown_report(data: dict, out_path: Path) -> None:
    s = data["summary"]
    params = data["parameters"]
    phantoms = data["phantom_docs"]

    lines: List[str] = []
    lines.append("# Core Enzo (`src/enzo/`) Parameter Audit Report (Automated Baseline)")
    lines.append("")
    lines.append("## Executive Summary")
    lines.append("")
    lines.append("| Metric | Count |")
    lines.append("| :--- | ---: |")
    lines.append(f"| Total unique code parameters (`src/enzo/`) | {s['total_code_parameters']} |")
    lines.append(f"| — Core / subsystem parameters | {s['core_or_subsystem_count']} |")
    lines.append(f"| — Problem-type initializer parameters | {s['problem_type_count']} |")
    lines.append(
        f"| Unique parameter names in `parameters/index.rst` | {s['unique_doc_parameter_names']} |"
    )
    lines.append(
        f"| Phantom doc names (non-obsolete, absent from code) | {s['phantom_doc_names_non_obsolete']} |"
    )
    lines.append(
        f"| Phantom doc names (already marked obsolete) | {s['phantom_doc_names_total'] - s['phantom_doc_names_non_obsolete']} |"
    )
    lines.append(f"| Duplicate TOC entries in `parameters/index.rst` | {s['duplicate_toc_entries']} |")
    lines.append(
        f"| Doc entries referencing legacy `make` flags | {s['legacy_make_flag_doc_entries']} |"
    )
    lines.append("")
    lines.append("### Breakdown by Code Status")
    lines.append("")
    lines.append("| Scope : Status | Count |")
    lines.append("| :--- | ---: |")
    for k, v in s["by_scope_and_status"].items():
        lines.append(f"| `{k}` | {v} |")
    lines.append("")

    # Section 1: Dead / Unused Core & Subsystem Parameters
    dead_core = [
        r
        for r in params
        if r["scope"] == "core_or_subsystem"
        and r["code_status"] in ("DEAD_UNUSED", "DEAD_UNWIRED_IFDEF", "WRITE_ONLY")
    ]
    lines.append(f"## 1. Suspected Dead / Unused / Write-Only Core Parameters ({len(dead_core)})")
    lines.append("")
    lines.append("| Parameter | Status | Target(s) | Read Site(s) | Write Site(s) | In Docs | In `run/*.enzo` |")
    lines.append("| :--- | :--- | :--- | :--- | :--- | :--- | ---: |")
    for r in dead_core:
        rs = ", ".join(f"`{x['file'].replace('src/enzo/','')}:{x['line']}`" for x in r["read_sites"][:2]) or "—"
        ws = ", ".join(f"`{x['file'].replace('src/enzo/','')}:{x['line']}`" for x in r["write_sites"][:2]) or "—"
        tg = ", ".join(f"`{t}`" for t in r["targets"][:2]) or "—"
        lines.append(
            f"| `{r['name']}` | `{r['code_status']}` | {tg} | {rs} | {ws} | `{r['doc_status']}` | {r['test_deck_count']} |"
        )
    lines.append("")

    # Section 2: Dead / Unused Problem-Type Parameters
    dead_prob = [
        r
        for r in params
        if r["scope"] == "problem_type"
        and r["code_status"] in ("DEAD_UNUSED", "DEAD_UNWIRED_IFDEF")
    ]
    lines.append(f"## 2. Suspected Dead / Unused Problem-Type Parameters ({len(dead_prob)})")
    lines.append("")
    lines.append("| Parameter | Status | Target(s) | Read Site(s) | Outfptr Only | In Docs | In `run/*.enzo` |")
    lines.append("| :--- | :--- | :--- | :--- | :--- | :--- | ---: |")
    for r in dead_prob:
        rs = ", ".join(f"`{x['file'].replace('src/enzo/','')}:{x['line']}`" for x in r["read_sites"][:2]) or "—"
        tg = ", ".join(f"`{t}`" for t in r["targets"][:2]) or "—"
        lines.append(
            f"| `{r['name']}` | `{r['code_status']}` | {tg} | {rs} | `{r['outfptr_only_problem']}` | `{r['doc_status']}` | {r['test_deck_count']} |"
        )
    lines.append("")

    # Section 3: Restart Read-Only Core Parameters
    ro_core = [r for r in params if r["restart_read_only"]]
    lines.append(f"## 3. Core Parameters Read but Not Written in `Write*Parameters.C` ({len(ro_core)})")
    lines.append("")
    lines.append("| Parameter | Status | Target(s) | Read Site | Active Uses | In Docs |")
    lines.append("| :--- | :--- | :--- | :--- | ---: | :--- |")
    for r in ro_core:
        rs = f"`{r['read_sites'][0]['file'].replace('src/enzo/','')}:{r['read_sites'][0]['line']}`"
        tg = ", ".join(f"`{t}`" for t in r["targets"][:2]) or "—"
        lines.append(
            f"| `{r['name']}` | `{r['code_status']}` | {tg} | {rs} | {r['active_use_count']} | `{r['doc_status']}` |"
        )
    lines.append("")

    # Section 4: Undocumented Active Core/Subsystem Parameters
    undoc_core = [
        r
        for r in params
        if r["scope"] == "core_or_subsystem"
        and r["code_status"] in ("ACTIVE", "ACTIVE_CONDITIONAL")
        and r["doc_status"] != "DOCUMENTED_IN_PARAM_LIST"
    ]
    lines.append(f"## 4. Undocumented Active Core / Subsystem Parameters ({len(undoc_core)})")
    lines.append("")
    lines.append("| Parameter | Code Status | Doc Status | Read Site | Default | Guard(s) |")
    lines.append("| :--- | :--- | :--- | :--- | :--- | :--- |")
    for r in undoc_core:
        rs = f"`{r['read_sites'][0]['file'].replace('src/enzo/','')}:{r['read_sites'][0]['line']}`" if r["read_sites"] else "—"
        df = r["cpp_defaults"][0].split(" (")[0] if r["cpp_defaults"] else "—"
        gr = ", ".join(r["conditional_macros"][:2]) or "—"
        lines.append(
            f"| `{r['name']}` | `{r['code_status']}` | `{r['doc_status']}` | {rs} | `{df}` | `{gr}` |"
        )
    lines.append("")

    # Section 5: Undocumented Active Problem-Type Parameters
    undoc_prob = [
        r
        for r in params
        if r["scope"] == "problem_type"
        and r["code_status"] in ("ACTIVE", "ACTIVE_CONDITIONAL")
        and r["doc_status"] != "DOCUMENTED_IN_PARAM_LIST"
    ]
    lines.append(f"## 5. Undocumented Active Problem-Type Parameters ({len(undoc_prob)})")
    lines.append("")
    by_file: Dict[str, List[dict]] = defaultdict(list)
    for r in undoc_prob:
        fn = r["read_sites"][0]["file"].replace("src/enzo/", "") if r["read_sites"] else "unknown"
        by_file[fn].append(r)
    for fn, items in sorted(by_file.items()):
        pnames = ", ".join(f"`{x['name']}`" for x in items)
        lines.append(f"- **`{fn}`** ({len(items)}): {pnames}")
    lines.append("")

    # Section 6: Phantom Non-Obsolete Parameters in parameters/index.rst
    phantom_active = [p for p in phantoms if not p["is_marked_obsolete"]]
    lines.append(
        f"## 6. Phantom Non-Obsolete Entries in `parameters/index.rst` ({len(phantom_active)})"
    )
    lines.append("")
    lines.append("| Parameter | Tag(s) | Line(s) | Section | In `run/*.enzo` |")
    lines.append("| :--- | :--- | :--- | :--- | ---: |")
    for p in phantom_active:
        lns = ", ".join(str(e["line"]) for e in p["entries"][:3])
        sec = p["entries"][0]["subsection"] or p["entries"][0]["section"]
        tags = ", ".join(p["tags"])
        lines.append(f"| `{p['name']}` | `{tags}` | {lns} | {sec} | {p['test_deck_count']} |")
    lines.append("")

    # Section 7: Structural & Legacy Issues in parameters/index.rst
    lines.append("## 7. Documentation Hygiene Issues")
    lines.append("")
    lines.append(f"- **Duplicate TOC entries ({len(data['duplicate_toc'])})**:")
    for d in data["duplicate_toc"]:
        lines.append(f"  - `{d['title']}` at lines {d['lines']}")
    lines.append(
        f"- **Entries mentioning legacy `make` flags ({len(data['legacy_make_doc_entries'])})**:"
    )
    for m in data["legacy_make_doc_entries"][:40]:
        lines.append(f"  - `{m['name']}` (L{m['line']}, {m['section']}): {', '.join(m['flags'])}")
    lines.append("")

    # Section 8: Unrecognized keys in run/**/*.enzo
    unrec = data["unrecognized_in_tests"]
    lines.append(f"## 8. Unrecognized Parameter Keys in `run/**/*.enzo` ({len(unrec)})")
    lines.append("")
    for u in unrec:
        lines.append(
            f"- `{u['name']}` (in docs: `{u['in_docs']}`, {u['deck_count']} decks): "
            + ", ".join(f"`{d}`" for d in u["decks"][:4])
        )
    lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines))


def write_csv_report(data: dict, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "name",
        "scope",
        "code_status",
        "doc_status",
        "targets",
        "read_sites",
        "write_sites",
        "active_use_count",
        "conditional_macros",
        "unwired_macros",
        "restart_read_only",
        "cpp_defaults",
        "doc_lines",
        "doc_tags",
        "test_deck_count",
    ]
    with out_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in data["parameters"]:
            w.writerow(
                {
                    "name": r["name"],
                    "scope": r["scope"],
                    "code_status": r["code_status"],
                    "doc_status": r["doc_status"],
                    "targets": "; ".join(r["targets"]),
                    "read_sites": "; ".join(f"{x['file']}:{x['line']}" for x in r["read_sites"]),
                    "write_sites": "; ".join(f"{x['file']}:{x['line']}" for x in r["write_sites"]),
                    "active_use_count": r["active_use_count"],
                    "conditional_macros": "; ".join(r["conditional_macros"]),
                    "unwired_macros": "; ".join(r["unwired_macros"]),
                    "restart_read_only": r["restart_read_only"],
                    "cpp_defaults": "; ".join(r["cpp_defaults"]),
                    "doc_lines": "; ".join(str(e["line"]) for e in r["doc_entries"]),
                    "doc_tags": "; ".join(sorted(set(e["tag"] for e in r["doc_entries"]))),
                    "test_deck_count": r["test_deck_count"],
                }
            )


def main() -> int:
    ap = argparse.ArgumentParser(description="Audit core Enzo (src/enzo/) user-facing parameters.")
    ap.add_argument("--repo", default=".", help="Path to Enzo repository root.")
    ap.add_argument("--report-md", default="reports/parameter_audit.md", help="Markdown report path.")
    ap.add_argument("--json", default="reports/parameter_audit.json", help="JSON output path.")
    ap.add_argument("--csv", default="reports/parameter_audit.csv", help="CSV output path.")
    ap.add_argument(
        "--strict",
        action="store_true",
        help="Exit non-zero if dead/unused core params, undocumented active core params, or phantom non-obsolete doc entries remain.",
    )
    args = ap.parse_args()

    repo = Path(args.repo).resolve()
    data = analyze_parameters(repo)

    if args.json:
        jp = repo / args.json
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(data, indent=2))
    if args.csv:
        write_csv_report(data, repo / args.csv)
    if args.report_md:
        write_markdown_report(data, repo / args.report_md)

    s = data["summary"]
    print(json.dumps(s, indent=2))

    if args.strict:
        failures = []
        dead_core = [
            r["name"]
            for r in data["parameters"]
            if r["scope"] == "core_or_subsystem"
            and r["code_status"] in ("DEAD_UNUSED", "DEAD_UNWIRED_IFDEF")
        ]
        undoc_core = [
            r["name"]
            for r in data["parameters"]
            if r["scope"] == "core_or_subsystem"
            and r["code_status"] in ("ACTIVE", "ACTIVE_CONDITIONAL")
            and r["doc_status"] != "DOCUMENTED_IN_PARAM_LIST"
        ]
        phantom_non_obs = [
            p["name"] for p in data["phantom_docs"] if not p["is_marked_obsolete"]
        ]
        if dead_core:
            failures.append(f"{len(dead_core)} dead/unused core parameters")
        if undoc_core:
            failures.append(f"{len(undoc_core)} undocumented active core parameters")
        if phantom_non_obs:
            failures.append(f"{len(phantom_non_obs)} phantom non-obsolete doc entries")
        if data["duplicate_toc"]:
            failures.append(f"{len(data['duplicate_toc'])} duplicate TOC entries")
        if failures:
            print("STRICT AUDIT FAILED: " + "; ".join(failures), file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
