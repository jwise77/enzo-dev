#!/usr/bin/env bash
# Unified formatting and linting entrypoint for Enzo C/C++/CUDA sources.
# Usage:
#   scripts/enzo-lint.sh format       [--all | --base <ref>] [--optional]
#   scripts/enzo-lint.sh format-check [--all | --base <ref>] [--optional]
#   scripts/enzo-lint.sh lint         [--tool auto|clang-tidy|cpplint]
#                                     [--build-dir <dir>] [--all | --base <ref>]
#                                     [--optional] [-j <jobs>]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

usage() {
    cat <<'EOF'
Usage:
  scripts/enzo-lint.sh format       [--all | --base <ref>] [--optional]
  scripts/enzo-lint.sh format-check [--all | --base <ref>] [--optional]
  scripts/enzo-lint.sh lint         [--tool auto|clang-tidy|cpplint]
                                    [--build-dir <dir>] [--all | --base <ref>]
                                    [--optional] [-j <jobs>]

Subcommands:
  format        Format C/C++/CUDA files in-place with clang-format.
  format-check  Verify C/C++/CUDA formatting without modifying files.
  lint          Run clang-tidy (preferred when compile_commands.json exists)
                or cpplint (fallback).

Options:
  --all                 Operate on all tracked/non-ignored files in src/ and tests/ (default).
  --base <ref>          Operate only on C/C++/CUDA files modified relative to <ref>.
  --tool <name>         For lint: auto (default), clang-tidy, or cpplint.
  --build-dir <dir>     CMake build directory containing compile_commands.json (default: build).
  --optional            Exit 0 with a status note if the required tool is not installed.
  -j, --jobs <N>        Maximum parallel clang-tidy jobs (default: min(nproc, 8), max: 12).
  -h, --help            Show this help message.
EOF
}

if [ $# -lt 1 ]; then
    usage
    exit 1
fi

SUBCMD="$1"
shift

if [ "${SUBCMD}" = "-h" ] || [ "${SUBCMD}" = "--help" ]; then
    usage
    exit 0
fi

MODE="all"
BASE_REF=""
TOOL="auto"
BUILD_DIR="build"
OPTIONAL=0
JOBS=""

while [ $# -gt 0 ]; do
    case "$1" in
        --all)
            MODE="all"
            shift
            ;;
        --base)
            [ $# -ge 2 ] || { echo "Error: --base requires a git ref" >&2; exit 2; }
            MODE="base"
            BASE_REF="$2"
            shift 2
            ;;
        --tool)
            [ $# -ge 2 ] || { echo "Error: --tool requires an argument" >&2; exit 2; }
            TOOL="$2"
            shift 2
            ;;
        --build-dir)
            [ $# -ge 2 ] || { echo "Error: --build-dir requires a directory" >&2; exit 2; }
            BUILD_DIR="$2"
            shift 2
            ;;
        --optional)
            OPTIONAL=1
            shift
            ;;
        -j|--jobs)
            [ $# -ge 2 ] || { echo "Error: $1 requires an integer" >&2; exit 2; }
            JOBS="$2"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Error: Unknown option '$1'" >&2
            usage >&2
            exit 2
            ;;
    esac
done

case "${SUBCMD}" in
    format|format-check|lint) ;;
    *)
        echo "Error: Unknown subcommand '${SUBCMD}'" >&2
        usage >&2
        exit 2
        ;;
esac

case "${TOOL}" in
    auto|clang-tidy|cpplint) ;;
    *)
        echo "Error: Invalid --tool '${TOOL}' (expected auto, clang-tidy, or cpplint)" >&2
        exit 2
        ;;
esac

find_clang_format() {
    local cand
    for cand in clang-format clang-format-23 clang-format-20 clang-format-19 \
                clang-format-18 clang-format-17 clang-format-16 clang-format-15 clang-format-14; do
        if command -v "${cand}" >/dev/null 2>&1; then
            command -v "${cand}"
            return 0
        fi
    done
    return 1
}

find_clang_tidy() {
    local cand
    for cand in clang-tidy clang-tidy-23 clang-tidy-20 clang-tidy-19 \
                clang-tidy-18 clang-tidy-17 clang-tidy-16 clang-tidy-15 clang-tidy-14; do
        if command -v "${cand}" >/dev/null 2>&1; then
            command -v "${cand}"
            return 0
        fi
    done
    return 1
}

find_cpplint() {
    if command -v cpplint >/dev/null 2>&1; then
        echo "cpplint"
        return 0
    fi
    if command -v python3 >/dev/null 2>&1 && python3 -m cpplint --version >/dev/null 2>&1; then
        echo "python3 -m cpplint"
        return 0
    fi
    return 1
}

# Collect candidate C/C++/CUDA files under src/ and tests/, filtering out .clang-format-ignore.
collect_files() {
    local raw_list
    if [ "${MODE}" = "all" ]; then
        raw_list="$(git --no-optional-locks ls-files --cached --others --exclude-standard -- src tests)"
    else
        local merge_base
        merge_base="$(git --no-optional-locks merge-base "${BASE_REF}" HEAD 2>/dev/null || echo "${BASE_REF}")"
        raw_list="$(git --no-optional-locks diff --name-only --diff-filter=ACMR "${merge_base}" -- src tests)"
    fi

    printf '%s\n' "${raw_list}" | python3 -c '
import fnmatch
import os
import sys

ignore_file = sys.argv[1]
patterns = []
if os.path.isfile(ignore_file):
    with open(ignore_file, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            patterns.append(line.rstrip("/"))

exts = (".c", ".C", ".cc", ".cpp", ".cxx", ".cu", ".cuh", ".h", ".hpp")

def is_ignored(path):
    base = os.path.basename(path)
    for pat in patterns:
        if fnmatch.fnmatch(path, pat) or fnmatch.fnmatch(base, pat):
            return True
        if pat.endswith("/*") and path.startswith(pat[:-1]):
            return True
    return False

for raw in sys.stdin:
    path = raw.strip()
    if not path:
        continue
    if not path.endswith(exts):
        continue
    if not os.path.isfile(path):
        continue
    if is_ignored(path):
        continue
    print(path)
' "${REPO_ROOT}/.clang-format-ignore"
}

mapfile -t FILES < <(collect_files)

if [ ${#FILES[@]} -eq 0 ]; then
    echo "No matching C/C++/CUDA files to process."
    exit 0
fi

if [ "${SUBCMD}" = "format" ] || [ "${SUBCMD}" = "format-check" ]; then
    CF_BIN="$(find_clang_format || true)"
    if [ -z "${CF_BIN}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "clang-format not found; skipping ${SUBCMD}."
            exit 0
        fi
        echo "Error: clang-format not found on PATH." >&2
        exit 1
    fi

    CF_FLAGS=("-style=file")
    if [ "${SUBCMD}" = "format" ]; then
        CF_FLAGS+=("-i")
        echo "Formatting ${#FILES[@]} files using ${CF_BIN}..."
    else
        CF_FLAGS+=("--dry-run" "--Werror")
        echo "Checking formatting of ${#FILES[@]} files using ${CF_BIN}..."
    fi

    printf '%s\0' "${FILES[@]}" | xargs -0 -n 200 "${CF_BIN}" "${CF_FLAGS[@]}"
    echo "Done (${SUBCMD}: ${#FILES[@]} files clean)."
    exit 0
fi

# SUBCMD == lint
resolve_jobs() {
    local requested="${JOBS}"
    if [ -z "${requested}" ]; then
        local cpus=4
        if command -v nproc >/dev/null 2>&1; then
            cpus="$(nproc)"
        fi
        if [ "${cpus}" -gt 8 ]; then
            requested=8
        else
            requested="${cpus}"
        fi
    fi
    if [ "${requested}" -gt 12 ]; then
        requested=12
    fi
    if [ "${requested}" -lt 1 ]; then
        requested=1
    fi
    echo "${requested}"
}

CT_BIN="$(find_clang_tidy || true)"
CPPLINT_CMD="$(find_cpplint || true)"

if [ "${BUILD_DIR#/}" = "${BUILD_DIR}" ]; then
    BUILD_DIR="${REPO_ROOT}/${BUILD_DIR}"
fi
COMPILE_DB="${BUILD_DIR}/compile_commands.json"

SELECTED_TOOL=""
if [ "${TOOL}" = "clang-tidy" ]; then
    if [ -z "${CT_BIN}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "clang-tidy not found; skipping lint."
            exit 0
        fi
        echo "Error: clang-tidy requested but not found on PATH." >&2
        exit 1
    fi
    if [ ! -f "${COMPILE_DB}" ]; then
        echo "Error: ${COMPILE_DB} not found. Configure CMake with clang-tidy enabled first." >&2
        exit 1
    fi
    SELECTED_TOOL="clang-tidy"
elif [ "${TOOL}" = "cpplint" ]; then
    if [ -z "${CPPLINT_CMD}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "cpplint not found; skipping lint."
            exit 0
        fi
        echo "Error: cpplint requested but not found." >&2
        exit 1
    fi
    SELECTED_TOOL="cpplint"
else
    if [ -n "${CT_BIN}" ] && [ -f "${COMPILE_DB}" ]; then
        SELECTED_TOOL="clang-tidy"
    elif [ -n "${CPPLINT_CMD}" ]; then
        if [ -n "${CT_BIN}" ] && [ ! -f "${COMPILE_DB}" ]; then
            echo "Note: clang-tidy found, but ${COMPILE_DB} missing; falling back to cpplint."
        fi
        SELECTED_TOOL="cpplint"
    elif [ -n "${CT_BIN}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "clang-tidy requires ${COMPILE_DB} and cpplint is absent; skipping lint."
            exit 0
        fi
        echo "Error: ${COMPILE_DB} missing for clang-tidy and cpplint fallback unavailable." >&2
        exit 1
    else
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "Neither clang-tidy nor cpplint found; skipping lint."
            exit 0
        fi
        echo "Error: Neither clang-tidy nor cpplint found." >&2
        exit 1
    fi
fi

if [ "${SELECTED_TOOL}" = "cpplint" ]; then
    echo "Linting ${#FILES[@]} files with ${CPPLINT_CMD}..."
    read -r -a CPPLINT_ARR <<< "${CPPLINT_CMD}"
    printf '%s\0' "${FILES[@]}" | xargs -0 -n 200 "${CPPLINT_ARR[@]}" --quiet
    echo "Done (cpplint: ${#FILES[@]} files clean)."
    exit 0
fi

# clang-tidy: filter candidate files to translation units present in compile_commands.json
NJOBS="$(resolve_jobs)"
echo "Linting compiled translation units with ${CT_BIN} (build-dir: ${BUILD_DIR}, jobs: ${NJOBS})..."

python3 - "${CT_BIN}" "${BUILD_DIR}" "${COMPILE_DB}" "${NJOBS}" "${REPO_ROOT}" "${FILES[@]}" <<'PY'
import concurrent.futures
import json
import os
import subprocess
import sys

ct_bin = sys.argv[1]
build_dir = sys.argv[2]
compile_db_path = sys.argv[3]
njobs = int(sys.argv[4])
repo_root = os.path.realpath(sys.argv[5])
candidates = {os.path.realpath(os.path.join(repo_root, p)) for p in sys.argv[6:]}

with open(compile_db_path, "r", encoding="utf-8") as fh:
    entries = json.load(fh)

tu_files = []
seen = set()
for entry in entries:
    f = os.path.realpath(entry["file"])
    if f in candidates and f not in seen:
        seen.add(f)
        tu_files.append(f)

if not tu_files:
    print("No compiled translation units matched the selected files in compile_commands.json.")
    sys.exit(0)

print(f"Running {ct_bin} on {len(tu_files)} translation unit(s)...")

def run_one(src):
    res = subprocess.run(
        [ct_bin, "-p", build_dir, "--quiet", src],
        cwd=repo_root,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    return src, res.returncode, res.stdout

failures = 0
with concurrent.futures.ThreadPoolExecutor(max_workers=njobs) as pool:
    for src, rc, out in pool.map(run_one, tu_files):
        if out.strip():
            print(out.rstrip())
        if rc != 0:
            failures += 1

if failures:
    print(f"clang-tidy reported errors in {failures} translation unit(s).", file=sys.stderr)
    sys.exit(1)

print(f"Done (clang-tidy: {len(tu_files)} translation unit(s) checked).")
PY
