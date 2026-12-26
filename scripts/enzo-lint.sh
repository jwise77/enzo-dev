#!/usr/bin/env bash
# Unified formatting and linting entrypoint for Enzo C/C++/CUDA and Fortran sources.
# Usage:
#   scripts/enzo-lint.sh format       [--lang all|cpp|fortran] [--all | --base <ref>] [--optional] [-j <jobs>]
#   scripts/enzo-lint.sh format-check [--lang all|cpp|fortran] [--all | --base <ref>] [--optional] [-j <jobs>]
#   scripts/enzo-lint.sh lint         [--lang all|cpp|fortran] [--tool auto|clang-tidy|cpplint|fortitude]
#                                     [--build-dir <dir>] [--all | --base <ref>] [--optional] [-j <jobs>]
#   scripts/enzo-lint.sh fortran-abi  [--optional] [-j <jobs>]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

usage() {
    cat <<'EOF'
Usage:
  scripts/enzo-lint.sh format       [--lang all|cpp|fortran] [--all | --base <ref>] [--optional] [-j <jobs>]
  scripts/enzo-lint.sh format-check [--lang all|cpp|fortran] [--all | --base <ref>] [--optional] [-j <jobs>]
  scripts/enzo-lint.sh lint         [--lang all|cpp|fortran] [--tool auto|clang-tidy|cpplint|fortitude]
                                    [--build-dir <dir>] [--all | --base <ref>] [--optional] [-j <jobs>]
  scripts/enzo-lint.sh fortran-abi  [--optional] [-j <jobs>]

Subcommands:
  format        Format matching sources in-place (clang-format, fprettify, findent).
  format-check  Verify formatting without modifying files.
  lint          Run C/C++ linters (clang-tidy preferred, cpplint fallback) and/or
                Fortran linter (fortitude on free-form .F90/.f90) + Fortran ABI check.
  fortran-abi   Verify C++ FORTRAN_NAME(...) declarations against gfortran -fc-prototypes-external.

Options:
  --lang <name>         Target language scope: all (default), cpp, or fortran.
  --all                 Operate on all tracked/non-ignored files in src/ and tests/ (default).
  --base <ref>          Operate only on files modified relative to <ref>.
  --tool <name>         For lint: auto (default), clang-tidy, cpplint, or fortitude.
  --build-dir <dir>     CMake build directory containing compile_commands.json (default: build).
  --optional            Exit 0 (or skip missing tool) with a status note if a tool is absent.
  -j, --jobs <N>        Maximum parallel worker jobs (default: min(nproc, 8), max: 12).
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

LANG_SCOPE="all"
MODE="all"
BASE_REF=""
TOOL="auto"
BUILD_DIR="build"
OPTIONAL=0
JOBS=""

while [ $# -gt 0 ]; do
    case "$1" in
        --lang)
            [ $# -ge 2 ] || { echo "Error: --lang requires an argument" >&2; exit 2; }
            LANG_SCOPE="$2"
            shift 2
            ;;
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
    format|format-check|lint|fortran-abi) ;;
    *)
        echo "Error: Unknown subcommand '${SUBCMD}'" >&2
        usage >&2
        exit 2
        ;;
esac

case "${LANG_SCOPE}" in
    all|cpp|fortran) ;;
    *)
        echo "Error: Invalid --lang '${LANG_SCOPE}' (expected all, cpp, or fortran)" >&2
        exit 2
        ;;
esac

case "${TOOL}" in
    auto|clang-tidy|cpplint|fortitude) ;;
    *)
        echo "Error: Invalid --tool '${TOOL}' (expected auto, clang-tidy, cpplint, or fortitude)" >&2
        exit 2
        ;;
esac

if [ "${LANG_SCOPE}" = "cpp" ] && [ "${TOOL}" = "fortitude" ]; then
    echo "Error: --tool fortitude cannot be combined with --lang cpp" >&2
    exit 2
fi
if [ "${LANG_SCOPE}" = "fortran" ] && { [ "${TOOL}" = "clang-tidy" ] || [ "${TOOL}" = "cpplint" ]; }; then
    echo "Error: --tool ${TOOL} cannot be combined with --lang fortran" >&2
    exit 2
fi

resolve_jobs() {
    local requested="${JOBS}"
    if [ -z "${requested}" ]; then
        local cpus=4
        if command -v nproc >/dev/null 2>&1; then
            cpus="$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc)"
        fi
        local cg_quota="" cg_period="" cg_cores=""
        if [ -r /sys/fs/cgroup/cpu.max ]; then
            read -r cg_quota cg_period < /sys/fs/cgroup/cpu.max || true
            if [ "${cg_quota:-max}" != "max" ] && [ "${cg_period:-0}" -gt 0 ] 2>/dev/null; then
                cg_cores=$(( (cg_quota + cg_period - 1) / cg_period ))
            fi
        elif [ -r /sys/fs/cgroup/cpu/cpu.cfs_quota_us ] && [ -r /sys/fs/cgroup/cpu/cpu.cfs_period_us ]; then
            cg_quota="$(cat /sys/fs/cgroup/cpu/cpu.cfs_quota_us 2>/dev/null || echo -1)"
            cg_period="$(cat /sys/fs/cgroup/cpu/cpu.cfs_period_us 2>/dev/null || echo 0)"
            if [ "${cg_quota:--1}" -gt 0 ] && [ "${cg_period:-0}" -gt 0 ] 2>/dev/null; then
                cg_cores=$(( (cg_quota + cg_period - 1) / cg_period ))
            fi
        fi
        if [ -n "${cg_cores}" ] && [ "${cg_cores}" -ge 1 ] && [ "${cg_cores}" -lt "${cpus}" ]; then
            cpus="${cg_cores}"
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

find_fprettify() {
    if command -v fprettify >/dev/null 2>&1; then
        command -v fprettify
        return 0
    fi
    if command -v python3 >/dev/null 2>&1 && python3 -m fprettify --version >/dev/null 2>&1; then
        echo "python3 -m fprettify"
        return 0
    fi
    return 1
}

find_findent() {
    if command -v findent >/dev/null 2>&1; then
        command -v findent
        return 0
    fi
    return 1
}

find_fortitude() {
    if command -v fortitude >/dev/null 2>&1; then
        command -v fortitude
        return 0
    fi
    if command -v python3 >/dev/null 2>&1 && python3 -m fortitude --version >/dev/null 2>&1; then
        echo "python3 -m fortitude"
        return 0
    fi
    return 1
}

get_raw_file_list() {
    if [ "${MODE}" = "all" ]; then
        git --no-optional-locks ls-files --cached --others --exclude-standard -- src tests
    else
        local merge_base
        merge_base="$(git --no-optional-locks merge-base "${BASE_REF}" HEAD 2>/dev/null || echo "${BASE_REF}")"
        git --no-optional-locks diff --name-only --diff-filter=ACMR "${merge_base}" -- src tests
    fi
}

filter_files_by_ignore() {
    local raw_list="$1"
    local ignore_file="$2"
    local exts_csv="$3"

    printf '%s\n' "${raw_list}" | python3 -c '
import fnmatch
import os
import sys

ignore_file = sys.argv[1]
exts = tuple(sys.argv[2].split(","))
patterns = []
if os.path.isfile(ignore_file):
    with open(ignore_file, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            patterns.append(line.rstrip("/"))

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
    if not path or not path.endswith(exts):
        continue
    if not os.path.isfile(path):
        continue
    if is_ignored(path):
        continue
    print(path)
' "${ignore_file}" "${exts_csv}"
}

RAW_LIST="$(get_raw_file_list)"

CPP_FILES=()
F90_FILES=()
F77_FILES=()

if [ "${LANG_SCOPE}" = "all" ] || [ "${LANG_SCOPE}" = "cpp" ]; then
    mapfile -t CPP_FILES < <(filter_files_by_ignore "${RAW_LIST}" "${REPO_ROOT}/.clang-format-ignore" ".c,.C,.cc,.cpp,.cxx,.cu,.cuh,.h,.hpp")
fi
if [ "${LANG_SCOPE}" = "all" ] || [ "${LANG_SCOPE}" = "fortran" ]; then
    mapfile -t F90_FILES < <(filter_files_by_ignore "${RAW_LIST}" "${REPO_ROOT}/.fortran-format-ignore" ".F90,.f90")
    mapfile -t F77_FILES < <(filter_files_by_ignore "${RAW_LIST}" "${REPO_ROOT}/.fortran-format-ignore" ".F,.f")
fi

if [ "${SUBCMD}" != "fortran-abi" ] && [ ${#CPP_FILES[@]} -eq 0 ] && [ ${#F90_FILES[@]} -eq 0 ] && [ ${#F77_FILES[@]} -eq 0 ]; then
    echo "No matching source files to process."
    exit 0
fi

NJOBS="$(resolve_jobs)"
OVERALL_RC=0

run_cpp_format() {
    [ ${#CPP_FILES[@]} -gt 0 ] || return 0
    local cf_bin
    cf_bin="$(find_clang_format || true)"
    if [ -z "${cf_bin}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "clang-format not found; skipping C/C++/CUDA ${SUBCMD} (${#CPP_FILES[@]} files)."
            return 0
        fi
        echo "Error: clang-format not found on PATH." >&2
        return 1
    fi

    local cf_flags=("-style=file")
    if [ "${SUBCMD}" = "format" ]; then
        cf_flags+=("-i")
        echo "Formatting ${#CPP_FILES[@]} C/C++/CUDA files using ${cf_bin}..."
    else
        cf_flags+=("--dry-run" "--Werror")
        echo "Checking formatting of ${#CPP_FILES[@]} C/C++/CUDA files using ${cf_bin}..."
    fi

    printf '%s\0' "${CPP_FILES[@]}" | xargs -0 -n 200 "${cf_bin}" "${cf_flags[@]}" || return 1
    echo "Done (${SUBCMD} C/C++/CUDA: ${#CPP_FILES[@]} files clean)."
}

run_fortran_format() {
    local has_f90=0
    local has_f77=0
    [ ${#F90_FILES[@]} -gt 0 ] && has_f90=1
    [ ${#F77_FILES[@]} -gt 0 ] && has_f77=1
    if [ "${has_f90}" -eq 0 ] && [ "${has_f77}" -eq 0 ]; then
        return 0
    fi

    local fprettify_cmd=""
    local findent_bin=""
    local run_f90=0
    local run_f77=0

    if [ "${has_f90}" -eq 1 ]; then
        fprettify_cmd="$(find_fprettify || true)"
        if [ -z "${fprettify_cmd}" ]; then
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "fprettify not found; skipping free-form Fortran ${SUBCMD} (${#F90_FILES[@]} files)."
            else
                echo "Error: fprettify not found on PATH." >&2
                return 1
            fi
        else
            run_f90=1
        fi
    fi

    if [ "${has_f77}" -eq 1 ]; then
        findent_bin="$(find_findent || true)"
        if [ -z "${findent_bin}" ]; then
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "findent not found; skipping fixed-form Fortran ${SUBCMD} (${#F77_FILES[@]} files)."
            else
                echo "Error: findent not found on PATH." >&2
                return 1
            fi
        else
            run_f77=1
        fi
    fi

    if [ "${run_f90}" -eq 0 ] && [ "${run_f77}" -eq 0 ]; then
        return 0
    fi

    local arg_f90=()
    local arg_f77=()
    if [ "${run_f90}" -eq 1 ]; then
        arg_f90=("${F90_FILES[@]}")
        if [ "${SUBCMD}" = "format" ]; then
            echo "Formatting ${#F90_FILES[@]} free-form Fortran files using ${fprettify_cmd} (jobs: ${NJOBS})..."
        else
            echo "Checking formatting of ${#F90_FILES[@]} free-form Fortran files using ${fprettify_cmd} (jobs: ${NJOBS})..."
        fi
    fi
    if [ "${run_f77}" -eq 1 ]; then
        arg_f77=("${F77_FILES[@]}")
        if [ "${SUBCMD}" = "format" ]; then
            echo "Formatting ${#F77_FILES[@]} fixed-form Fortran files using ${findent_bin} (jobs: ${NJOBS})..."
        else
            echo "Checking formatting of ${#F77_FILES[@]} fixed-form Fortran files using ${findent_bin} (jobs: ${NJOBS})..."
        fi
    fi

    python3 - "${SUBCMD}" "${REPO_ROOT}" "${fprettify_cmd}" "${findent_bin}" "${NJOBS}" \
        "${#arg_f90[@]}" "${arg_f90[@]}" "${arg_f77[@]}" <<'PY'
import concurrent.futures
import difflib
import os
import shlex
import subprocess
import sys

subcmd = sys.argv[1]
repo_root = sys.argv[2]
fprettify_cmd = sys.argv[3]
findent_bin = sys.argv[4]
njobs = int(sys.argv[5])
nf90 = int(sys.argv[6])
f90_files = sys.argv[7:7 + nf90]
f77_files = sys.argv[7 + nf90:]

def parse_fprettify_rc(rc_path):
    flags = []
    if not os.path.isfile(rc_path):
        return ["-i", "2", "-l", "100", "-w", "2", "--enable-decl", "--case", "1", "1", "1", "0", "-S", "-s"]
    cfg = {}
    with open(rc_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.split("#", 1)[0].strip()
            if not line or "=" not in line:
                continue
            k, v = [x.strip() for x in line.split("=", 1)]
            cfg[k] = v
    if "indent" in cfg:
        flags.extend(["-i", cfg["indent"]])
    if "line-length" in cfg:
        flags.extend(["-l", cfg["line-length"]])
    if "whitespace" in cfg:
        flags.extend(["-w", cfg["whitespace"]])
    if cfg.get("enable-decl", "").lower() in ("1", "true", "yes"):
        flags.append("--enable-decl")
    if cfg.get("enable-replacements", "").lower() in ("1", "true", "yes"):
        flags.append("--enable-replacements")
    if "case" in cfg:
        case_vals = cfg["case"].replace("[", "").replace("]", "").replace(",", " ").split()
        if len(case_vals) == 4:
            flags.extend(["--case", *case_vals])
    flags.extend(["-S", "-s"])
    return flags

def strip_inline_bang_comment(line):
    in_single = False
    in_double = False
    i = 0
    n = len(line)
    while i < n:
        ch = line[i]
        if ch == "'" and not in_double:
            if in_single and i + 1 < n and line[i + 1] == "'":
                i += 2
                continue
            in_single = not in_single
        elif ch == '"' and not in_single:
            if in_double and i + 1 < n and line[i + 1] == '"':
                i += 2
                continue
            in_double = not in_double
        elif ch == "!" and not in_single and not in_double:
            return line[:i].rstrip()
        i += 1
    return line.rstrip()

def check_fixed_col132(text):
    overflows = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        if not raw:
            continue
        if raw[0] in ("c", "C", "*", "!", "#") or raw.lstrip().startswith("!"):
            continue
        code = strip_inline_bang_comment(raw)
        if len(code) > 132:
            overflows.append((lineno, len(code), code[:100]))
    return overflows

fprettify_args = shlex.split(fprettify_cmd) + parse_fprettify_rc(os.path.join(repo_root, ".fprettify.rc")) if fprettify_cmd else []
clean_env = os.environ.copy()
clean_env.pop("FINDENT_FLAGS", None)

def process_f90(path):
    full = os.path.join(repo_root, path)
    with open(full, "rb") as fh:
        orig = fh.read()
    res = subprocess.run(fprettify_args, input=orig, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if res.returncode != 0:
        return ("f90", path, "error", f"fprettify exited {res.returncode}: {res.stderr.decode(errors='replace').strip()}", None)
    if res.stdout == orig:
        return ("f90", path, "clean", "", None)
    if subcmd == "format":
        with open(full, "wb") as fh:
            fh.write(res.stdout)
        return ("f90", path, "formatted", "", None)
    diff = list(difflib.unified_diff(
        orig.decode(errors="replace").splitlines(True),
        res.stdout.decode(errors="replace").splitlines(True),
        fromfile=f"a/{path}",
        tofile=f"b/{path}",
    ))
    return ("f90", path, "dirty", "", diff[:30])

def process_f77(path):
    full = os.path.join(repo_root, path)
    with open(full, "rb") as fh:
        orig = fh.read()
    res = subprocess.run(
        [findent_bin, "-ifixed", "-ofixed", "-L132g", "-i2"],
        input=orig,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=clean_env,
    )
    if res.returncode != 0:
        return ("f77", path, "error", f"findent exited {res.returncode}: {res.stderr.decode(errors='replace').strip()}", None)
    overflows = check_fixed_col132(res.stdout.decode(errors="replace"))
    if overflows:
        sample = "; ".join(f"L{ln}:{w}cols" for ln, w, _ in overflows[:5])
        return ("f77", path, "error", f"fixed-form line exceeds 132 columns ({sample})", None)
    if res.stdout == orig:
        return ("f77", path, "clean", "", None)
    if subcmd == "format":
        with open(full, "wb") as fh:
            fh.write(res.stdout)
        return ("f77", path, "formatted", "", None)
    diff = list(difflib.unified_diff(
        orig.decode(errors="replace").splitlines(True),
        res.stdout.decode(errors="replace").splitlines(True),
        fromfile=f"a/{path}",
        tofile=f"b/{path}",
    ))
    return ("f77", path, "dirty", "", diff[:30])

errors = []
dirty = []
formatted_count = 0

with concurrent.futures.ThreadPoolExecutor(max_workers=njobs) as pool:
    futs = [pool.submit(process_f90, p) for p in f90_files] + [pool.submit(process_f77, p) for p in f77_files]
    for fut in futs:
        kind, path, status, msg, diff = fut.result()
        if status == "error":
            errors.append((path, msg))
        elif status == "dirty":
            dirty.append((path, diff))
        elif status == "formatted":
            formatted_count += 1

for path, msg in errors:
    print(f"Error: {path}: {msg}", file=sys.stderr)

if dirty:
    print(f"Formatting check failed in {len(dirty)} Fortran file(s):", file=sys.stderr)
    for path, diff in dirty[:10]:
        print(f"  needs format: {path}", file=sys.stderr)
        for line in diff:
            sys.stderr.write(f"    {line}")
        if diff and not diff[-1].endswith("\n"):
            sys.stderr.write("\n")
    if len(dirty) > 10:
        print(f"  ... and {len(dirty) - 10} more file(s).", file=sys.stderr)

if errors or dirty:
    sys.exit(1)

if f90_files:
    print(f"Done ({subcmd} free-form Fortran: {len(f90_files)} files clean).")
if f77_files:
    print(f"Done ({subcmd} fixed-form Fortran: {len(f77_files)} files clean).")
PY
}

if [ "${SUBCMD}" = "format" ] || [ "${SUBCMD}" = "format-check" ]; then
    if ! run_cpp_format; then
        OVERALL_RC=1
    fi
    if ! run_fortran_format; then
        OVERALL_RC=1
    fi
    exit "${OVERALL_RC}"
fi

# SUBCMD == lint
run_cpp_lint() {
    [ ${#CPP_FILES[@]} -gt 0 ] || return 0
    if [ "${TOOL}" = "fortitude" ]; then
        return 0
    fi

    local ct_bin cpplint_cmd
    ct_bin="$(find_clang_tidy || true)"
    cpplint_cmd="$(find_cpplint || true)"

    if [ "${BUILD_DIR#/}" = "${BUILD_DIR}" ]; then
        BUILD_DIR="${REPO_ROOT}/${BUILD_DIR}"
    fi
    local compile_db="${BUILD_DIR}/compile_commands.json"

    local selected_tool=""
    if [ "${TOOL}" = "clang-tidy" ]; then
        if [ -z "${ct_bin}" ]; then
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "clang-tidy not found; skipping C/C++/CUDA lint."
                return 0
            fi
            echo "Error: clang-tidy requested but not found on PATH." >&2
            return 1
        fi
        if [ ! -f "${compile_db}" ]; then
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "${compile_db} not found; skipping clang-tidy lint."
                return 0
            fi
            echo "Error: ${compile_db} not found. Configure CMake with clang-tidy enabled first." >&2
            return 1
        fi
        selected_tool="clang-tidy"
    elif [ "${TOOL}" = "cpplint" ]; then
        if [ -z "${cpplint_cmd}" ]; then
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "cpplint not found; skipping C/C++/CUDA lint."
                return 0
            fi
            echo "Error: cpplint requested but not found." >&2
            return 1
        fi
        selected_tool="cpplint"
    else
        if [ -n "${ct_bin}" ] && [ -f "${compile_db}" ]; then
            selected_tool="clang-tidy"
        elif [ -n "${cpplint_cmd}" ]; then
            if [ -n "${ct_bin}" ] && [ ! -f "${compile_db}" ]; then
                echo "Note: clang-tidy found, but ${compile_db} missing; falling back to cpplint."
            fi
            selected_tool="cpplint"
        elif [ -n "${ct_bin}" ]; then
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "clang-tidy requires ${compile_db} and cpplint is absent; skipping C/C++/CUDA lint."
                return 0
            fi
            echo "Error: ${compile_db} missing for clang-tidy and cpplint fallback unavailable." >&2
            return 1
        else
            if [ "${OPTIONAL}" -eq 1 ]; then
                echo "Neither clang-tidy nor cpplint found; skipping C/C++/CUDA lint."
                return 0
            fi
            echo "Error: Neither clang-tidy nor cpplint found." >&2
            return 1
        fi
    fi

    if [ "${selected_tool}" = "cpplint" ]; then
        echo "Linting ${#CPP_FILES[@]} C/C++/CUDA files with ${cpplint_cmd}..."
        local cpplint_arr
        read -r -a cpplint_arr <<< "${cpplint_cmd}"
        printf '%s\0' "${CPP_FILES[@]}" | xargs -0 -n 200 "${cpplint_arr[@]}" --quiet || return 1
        echo "Done (cpplint: ${#CPP_FILES[@]} files clean)."
        return 0
    fi

    echo "Linting compiled translation units with ${ct_bin} (build-dir: ${BUILD_DIR}, jobs: ${NJOBS})..."
    python3 - "${ct_bin}" "${BUILD_DIR}" "${compile_db}" "${NJOBS}" "${REPO_ROOT}" "${cpplint_cmd}" "${CPP_FILES[@]}" <<'PY'
import concurrent.futures
import json
import os
import re
import shlex
import subprocess
import sys

ct_bin = sys.argv[1]
build_dir = sys.argv[2]
compile_db_path = sys.argv[3]
njobs = int(sys.argv[4])
repo_root = os.path.realpath(sys.argv[5])
cpplint_cmd = sys.argv[6].strip()
raw_paths = sys.argv[7:]

header_exts = {".h", ".hh", ".hpp", ".hxx", ".inc", ".def"}
candidates = []
header_candidates = []
for p in raw_paths:
    rp = os.path.realpath(os.path.join(repo_root, p))
    candidates.append(rp)
    if os.path.splitext(rp)[1].lower() in header_exts:
        header_candidates.append(rp)

candidate_set = set(candidates)

with open(compile_db_path, "r", encoding="utf-8") as fh:
    entries = json.load(fh)

db_tus = []
db_seen = set()
for entry in entries:
    f = os.path.realpath(entry["file"])
    if f not in db_seen:
        db_seen.add(f)
        db_tus.append(f)

tu_files = []
tu_seen = set()
for f in db_tus:
    if f in candidate_set and f not in tu_seen:
        tu_seen.add(f)
        tu_files.append(f)

unmapped_headers = []
if header_candidates:
    max_consumers_per_header = 8
    header_consumers = {h: [] for h in header_candidates}
    basename_to_headers = {}
    for h in header_candidates:
        basename_to_headers.setdefault(os.path.basename(h), []).append(h)

    inc_re = re.compile(r'^\s*#\s*include\s*[<"]([^">]+)[>"]', re.MULTILINE)
    include_cache = {}

    def direct_includes(path):
        cached = include_cache.get(path)
        if cached is not None:
            return cached
        try:
            with open(path, "r", encoding="utf-8", errors="ignore") as sf:
                text = sf.read()
        except OSError:
            include_cache[path] = ()
            return ()
        incs = tuple(os.path.basename(p) for p in inc_re.findall(text))
        include_cache[path] = incs
        return incs

    # Index repo headers by basename for transitive header -> consumer TU resolution.
    repo_header_by_base = {}
    for root_dir in (os.path.join(repo_root, "src"), os.path.join(repo_root, "tests")):
        if not os.path.isdir(root_dir):
            continue
        for cur_root, _, fnames in os.walk(root_dir):
            for fn in fnames:
                if os.path.splitext(fn)[1].lower() in header_exts:
                    repo_header_by_base.setdefault(fn, os.path.realpath(os.path.join(cur_root, fn)))

    for src in db_tus:
        if not os.path.isfile(src):
            continue
        matched_headers = set()
        visited_bases = set()
        queue = list(direct_includes(src))
        while queue:
            inc_base = queue.pop()
            if inc_base in visited_bases:
                continue
            visited_bases.add(inc_base)
            for h in basename_to_headers.get(inc_base, ()):
                matched_headers.add(h)
            nested_hdr = repo_header_by_base.get(inc_base)
            if nested_hdr is not None:
                queue.extend(direct_includes(nested_hdr))
        for h in matched_headers:
            consumers = header_consumers[h]
            if len(consumers) < max_consumers_per_header:
                consumers.append(src)
                if src not in tu_seen:
                    tu_seen.add(src)
                    tu_files.append(src)

    for h, consumers in header_consumers.items():
        if not consumers:
            unmapped_headers.append(h)

    mapped_count = len(header_candidates) - len(unmapped_headers)
    if mapped_count:
        print(f"Mapped {mapped_count} modified header(s) to {len(tu_files)} translation unit(s) in compile_commands.json.")

if unmapped_headers:
    if cpplint_cmd:
        rel_headers = [os.path.relpath(h, repo_root) for h in unmapped_headers]
        print(f"Falling back to {cpplint_cmd} for {len(rel_headers)} unmapped header(s)...")
        cpplint_res = subprocess.run(
            shlex.split(cpplint_cmd) + ["--quiet"] + rel_headers,
            cwd=repo_root,
        )
        if cpplint_res.returncode != 0:
            sys.exit(cpplint_res.returncode)
    else:
        print(f"Warning: {len(unmapped_headers)} modified header(s) have no consumer TU and cpplint is unavailable.", file=sys.stderr)

if not tu_files:
    if not unmapped_headers:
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
}

run_fortran_lint() {
    if [ "${TOOL}" = "clang-tidy" ] || [ "${TOOL}" = "cpplint" ]; then
        return 0
    fi
    if [ ${#F77_FILES[@]} -gt 0 ]; then
        echo "Note: fortitude lints free-form Fortran (.F90/.f90) only; fixed-form .F files (${#F77_FILES[@]}) are checked by gfortran -Wall."
    fi
    if [ ${#F90_FILES[@]} -eq 0 ]; then
        return 0
    fi

    local fortitude_cmd
    fortitude_cmd="$(find_fortitude || true)"
    if [ -z "${fortitude_cmd}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "fortitude not found; skipping free-form Fortran lint (${#F90_FILES[@]} files)."
            return 0
        fi
        echo "Error: fortitude not found on PATH." >&2
        return 1
    fi

    local gfortran_bin=""
    if command -v gfortran >/dev/null 2>&1; then
        gfortran_bin="$(command -v gfortran)"
    fi

    echo "Linting ${#F90_FILES[@]} free-form Fortran files with ${fortitude_cmd} (jobs: ${NJOBS})..."
    python3 - "${fortitude_cmd}" "${gfortran_bin}" "${REPO_ROOT}" "${NJOBS}" "${F90_FILES[@]}" <<'PY'
import concurrent.futures
import os
import shlex
import subprocess
import sys

fortitude_arr = shlex.split(sys.argv[1])
gfortran_bin = sys.argv[2]
repo_root = sys.argv[3]
njobs = int(sys.argv[4])
f90_files = sys.argv[5:]
cfg_path = os.path.join(repo_root, "fortitude.toml")

if not gfortran_bin:
    print("Note: gfortran not found; running fortitude without CPP macro preprocessing.", file=sys.stderr)

def check_one(path):
    if gfortran_bin:
        pp = subprocess.run(
            [
                gfortran_bin, "-E", "-cpp", "-P",
                "-DCONFIG_BFLOAT_8", "-DCONFIG_PFLOAT_8",
                f'-DENZO_FORTRAN_FILE="{os.path.basename(path)}"',
                "-Isrc/enzo", "-Isrc/inits", path,
            ],
            cwd=repo_root,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if pp.returncode != 0:
            return path, pp.returncode, f"gfortran -E failed: {pp.stderr.strip()}"
        src_text = pp.stdout
    else:
        with open(os.path.join(repo_root, path), "r", encoding="utf-8", errors="replace") as fh:
            src_text = fh.read()

    res = subprocess.run(
        [*fortitude_arr, "--config", cfg_path, "check", "--quiet",
         "--output-format", "concise", "--stdin-filename", path, "-"],
        cwd=repo_root,
        input=src_text,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    out = res.stdout.strip()
    if res.stderr.strip():
        out = (out + "\n" + res.stderr.strip()).strip()
    return path, res.returncode, out

failures = 0
with concurrent.futures.ThreadPoolExecutor(max_workers=njobs) as pool:
    for path, rc, out in pool.map(check_one, f90_files):
        if out:
            print(out)
        if rc != 0:
            failures += 1

if failures:
    print(f"fortitude reported diagnostics in {failures} free-form Fortran file(s).", file=sys.stderr)
    sys.exit(1)

print(f"Done (fortitude: {len(f90_files)} free-form Fortran files clean).")
PY
}

run_fortran_abi() {
    local gfortran_bin=""
    if command -v gfortran >/dev/null 2>&1; then
        gfortran_bin="$(command -v gfortran)"
    fi
    if [ -z "${gfortran_bin}" ]; then
        if [ "${OPTIONAL}" -eq 1 ]; then
            echo "gfortran not found; skipping fortran-abi check."
            return 0
        fi
        echo "Error: gfortran not found on PATH." >&2
        return 1
    fi

    echo "Checking C++ <-> Fortran ABI prototypes via gfortran -fc-prototypes-external (jobs: ${NJOBS})..."
    python3 - "${gfortran_bin}" "${REPO_ROOT}" "${NJOBS}" <<'PY'
import concurrent.futures
import fnmatch
import os
import re
import shutil
import subprocess
import sys
import tempfile

gfortran_bin = sys.argv[1]
repo_root = sys.argv[2]
njobs = int(sys.argv[3])

ignore_file = os.path.join(repo_root, ".fortran-format-ignore")
ignore_pats = []
if os.path.isfile(ignore_file):
    with open(ignore_file, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                ignore_pats.append(line.rstrip("/"))

def is_ignored(relpath):
    base = os.path.basename(relpath)
    for pat in ignore_pats:
        if fnmatch.fnmatch(relpath, pat) or fnmatch.fnmatch(base, pat):
            return True
        if pat.endswith("/*") and relpath.startswith(pat[:-1]):
            return True
    return False

fort_exts = (".F", ".F90", ".f", ".f90")
cpp_exts = (".C", ".c", ".cc", ".cpp", ".cxx", ".h", ".hpp")

fort_files = []
cpp_files = []
for root_dir in ("src/enzo", "src/inits", "tests/unit"):
    abs_root = os.path.join(repo_root, root_dir)
    if not os.path.isdir(abs_root):
        continue
    for cur, _, fnames in os.walk(abs_root):
        for fn in fnames:
            rel = os.path.relpath(os.path.join(cur, fn), repo_root).replace(os.sep, "/")
            if fn.endswith(fort_exts):
                if not is_ignored(rel):
                    fort_files.append(rel)
            elif fn.endswith(cpp_exts):
                cpp_files.append(rel)

fort_files.sort()
cpp_files.sort()

# Extract external procedure definitions defined inside each Fortran file
def_re = re.compile(r"^\s*(?:subroutine|function|(?:integer|real|logical|complex|double\s+precision|character|R_PREC|P_PREC|PINT_PREC)[^!\n]*\bfunction)\s+([a-zA-Z_][a-zA-Z0-9_]*)\b", re.IGNORECASE | re.MULTILINE)
proto_re = re.compile(r"^([a-zA-Z_][a-zA-Z0-9_\s\*]*?)\s+([a-zA-Z_][a-zA-Z0-9_]*)_\s*\(([^;\n]*)\)\s*;", re.MULTILINE)

def norm_type(tok):
    s = tok.strip()
    # Remove parameter name and array dimensions
    s = re.sub(r"\s+", " ", s)
    # Strip trailing identifier or array declarator
    is_ptr = False
    if "[" in s:
        is_ptr = True
        s = re.sub(r"\[[^\]]*\]", "", s).strip()
    # Strip trailing parameter name (not a type keyword)
    type_keywords = {
        "void", "int", "unsigned", "signed", "short", "long", "char", "float", "double",
        "bool", "const", "volatile", "restrict", "size_t", "std::size_t", "std::int32_t",
        "std::int64_t", "std::uint32_t", "std::uint64_t", "int32_t", "int64_t", "uint32_t",
        "uint64_t", "Real", "Coord", "FLOAT", "FortranCoord", "PINT", "enzo::Real",
        "enzo::Coord", "enzo::ParticleID", "CFI_cdesc_t", "__GFORTRAN_FLOAT_COMPLEX",
        "__GFORTRAN_DOUBLE_COMPLEX", "__GFORTRAN_LONG_DOUBLE_COMPLEX", "complex",
        "std::complex<float>", "std::complex<double>", "std::complex<long double>",
        "float _Complex", "double _Complex", "long double _Complex", "ftnlen", "char*",
        "Eint", "Euint", "enzo::Int", "enzo::UInt", "int*", "double*", "float*",
    }
    if "*" in s:
        is_ptr = True
    # Split off trailing name if present
    s_no_ptr = s.replace("*", " * ")
    parts = [p for p in s_no_ptr.split() if p]
    if parts and parts[-1] not in ("*", "const", "volatile", "restrict") and parts[-1] not in type_keywords:
        if len(parts) >= 2:
            parts = parts[:-1]
    s = " ".join(parts)
    if "*" in s:
        is_ptr = True
    # Remove qualifiers and pointer stars
    s = re.sub(r"\b(const|volatile|restrict)\b", "", s)
    s = s.replace("*", " ")
    s = re.sub(r"\s+", " ", s).strip()

    # Canonicalize scalar type
    mapping = {
        "void": "void",
        "int": "int32",
        "signed int": "int32",
        "unsigned": "uint32",
        "unsigned int": "uint32",
        "std::int32_t": "int32",
        "int32_t": "int32",
        "std::uint32_t": "uint32",
        "uint32_t": "uint32",
        "std::int64_t": "int64",
        "int64_t": "int64",
        "std::uint64_t": "uint64",
        "uint64_t": "uint64",
        "long": "int64",
        "long int": "int64",
        "long long": "int64",
        "long long int": "int64",
        "unsigned long": "uint64",
        "unsigned long long": "uint64",
        "size_t": "size_t",
        "std::size_t": "size_t",
        "ftnlen": "size_t",
        "char": "char",
        "bool": "bool",
        "float": "float32",
        "double": "float64",
        "long double": "float128",
        "Real": "float64",
        "enzo::Real": "float64",
        "Coord": "float64",
        "FLOAT": "float64",
        "FortranCoord": "float64",
        "enzo::Coord": "float64",
        "PINT": "int64",
        "enzo::ParticleID": "int64",
        "CFI_cdesc_t": "char_desc",
        "__GFORTRAN_FLOAT_COMPLEX": "complex64",
        "std::complex<float>": "complex64",
        "float _Complex": "complex64",
        "__GFORTRAN_DOUBLE_COMPLEX": "complex128",
        "std::complex<double>": "complex128",
        "double _Complex": "complex128",
        "__GFORTRAN_LONG_DOUBLE_COMPLEX": "complex256",
        "std::complex<long double>": "complex256",
        "long double _Complex": "complex256",
    }
    base = mapping.get(s, f"raw:{s}")
    if base == "void" and is_ptr:
        return "void*"
    if base == "char" and is_ptr:
        return "char*"
    if base == "char_desc":
        return "char*"
    return f"{base}*" if is_ptr else base

def split_args(arg_str):
    s = arg_str.strip()
    if not s or s == "void":
        return []
    args = []
    cur = []
    depth = 0
    for ch in s:
        if ch in "(<[":
            depth += 1
        elif ch in ")>]":
            depth -= 1
        if ch == "," and depth == 0:
            args.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    if cur:
        args.append("".join(cur).strip())
    return args

def detect_mpi_inc_flags():
    flags = []
    seen = set()
    def add_flag(fl):
        if fl not in seen:
            seen.add(fl)
            flags.append(fl)
    for cmd, mode in (
        (["mpifort", "--showme:incdirs"], "dirs"),
        (["mpifort", "-show"], "flags"),
        (["mpif90", "-show"], "flags"),
        (["mpicc", "--showme:incdirs"], "dirs"),
        (["pkg-config", "--cflags-only-I", "ompi-fort"], "flags"),
        (["pkg-config", "--cflags-only-I", "mpi-fort"], "flags"),
    ):
        if not shutil.which(cmd[0]):
            continue
        try:
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        except OSError:
            continue
        if r.returncode != 0 or not r.stdout.strip():
            continue
        if mode == "dirs":
            for p in r.stdout.split():
                if p:
                    add_flag(f"-I{p}")
        else:
            toks = r.stdout.split()
            for idx, tok in enumerate(toks):
                if tok.startswith("-I") and len(tok) > 2:
                    add_flag(tok)
                elif tok == "-I" and idx + 1 < len(toks):
                    add_flag(f"-I{toks[idx + 1]}")
    return flags

mpi_inc_flags = detect_mpi_inc_flags()
mod_def_re = re.compile(r"^\s*module\s+(?!procedure\b)[a-zA-Z_]\w*", re.IGNORECASE | re.MULTILINE)
gcc13_unknown_err_re = re.compile(r"^Error:\s+Cannot convert ['\u2018]UNKNOWN['\u2019] to interoperable type\b")
gcc13_stub_re = re.compile(r"[^\n;]*?/\*\s*Cannot convert ['\u2018]UNKNOWN['\u2019] to interoperable type\s*\*/\s*")

fort_protos_by_dir = {"src/enzo": {}, "src/inits": {}, "tests/unit": {}}
fort_protos = {}
fort_errors = []

with tempfile.TemporaryDirectory(prefix="enzo_fortran_abi_") as mod_tmp:
    mod_dirs = {}
    for top in ("src/enzo", "src/inits", "tests/unit"):
        d = os.path.join(mod_tmp, top.replace("/", "_"))
        os.makedirs(d, exist_ok=True)
        mod_dirs[top] = d

    def inspect_fortran(relpath):
        top = "/".join(relpath.split("/")[:2])
        mod_dir = mod_dirs.setdefault(top, mod_tmp)
        base_cmd = [
            gfortran_bin, "-cpp", "-fsyntax-only",
            "-fno-second-underscore", "-ffixed-line-length-none", "-ffree-line-length-none",
            "-std=legacy", "-DCONFIG_BFLOAT_8", "-DCONFIG_PFLOAT_8",
            "-DUSE_MPI", "-DTRANSFER",
            f"-J{mod_dir}",
            "-Isrc/enzo", "-Isrc/inits", "-I/usr/include",
            *mpi_inc_flags,
            relpath,
        ]
        res = subprocess.run(
            [*base_cmd[:3], "-fc-prototypes-external", *base_cmd[3:]],
            cwd=repo_root,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        stdout_text = res.stdout
        if res.returncode != 0:
            err_lines = [
                ln.strip() for ln in res.stderr.splitlines()
                if re.match(r"^\s*(?:Fatal\s+)?Error:", ln)
            ]
            # GCC <= 13 -fc-prototypes-external bug (PR fortran/110626): dummy
            # subroutine arguments fail with "Cannot convert 'UNKNOWN' to
            # interoperable type". Verify syntax cleanly without the dump flag
            # and keep any valid sibling prototypes emitted in the same file.
            if err_lines and all(gcc13_unknown_err_re.match(ln) for ln in err_lines):
                syn = subprocess.run(
                    base_cmd,
                    cwd=repo_root,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                if syn.returncode != 0:
                    return relpath, {}, f"gfortran -fsyntax-only failed: {syn.stderr.strip()}"
                stdout_text = gcc13_stub_re.sub("\n", stdout_text)
            else:
                return relpath, {}, f"gfortran -fc-prototypes-external failed: {res.stderr.strip()}"
        protos = {}
        for m in proto_re.finditer(stdout_text):
            ret_raw, sym, args_raw = m.group(1), m.group(2).lower(), m.group(3)
            ret = norm_type(ret_raw)
            args = [norm_type(a) for a in split_args(args_raw)]
            protos[sym] = (ret, args, relpath)
        return relpath, protos, ""

    mod_providers = []
    mod_consumers = []
    for rel in fort_files:
        try:
            with open(os.path.join(repo_root, rel), "r", encoding="utf-8", errors="replace") as fh:
                fsrc = fh.read()
        except OSError:
            fsrc = ""
        if mod_def_re.search(fsrc):
            mod_providers.append(rel)
        else:
            mod_consumers.append(rel)

    with concurrent.futures.ThreadPoolExecutor(max_workers=njobs) as pool:
        for phase_files in (mod_providers, mod_consumers):
            for relpath, protos, err in pool.map(inspect_fortran, phase_files):
                if err:
                    fort_errors.append((relpath, err))
                top = "/".join(relpath.split("/")[:2])
                bucket = fort_protos_by_dir.setdefault(top, {})
                for sym, info in protos.items():
                    # Keep first definition; skip external helper duplicates like f_error
                    if sym not in bucket:
                        bucket[sym] = info
                    if sym not in fort_protos:
                        fort_protos[sym] = info

if fort_errors:
    print(f"Fortran ABI check failed to parse {len(fort_errors)} Fortran file(s):", file=sys.stderr)
    for rel, err in fort_errors[:10]:
        print(f"  {rel}: {err}", file=sys.stderr)
    sys.exit(1)

# Collect C++ extern "C" FORTRAN_NAME(...) declarations
cpp_decl_re = re.compile(
    r'(?:^|\n)\s*(?:extern\s+"C"\s+|extern\s+)?(void|int|unsigned\s+int|long|long\s+long|float|double|long\s+double|Real|Coord|FLOAT|FortranCoord|PINT|std::int32_t|std::int64_t|enzo::Real|enzo::Coord|enzo::ParticleID)\s+FORTRAN_NAME\s*\(\s*([a-zA-Z_][a-zA-Z0-9_]*)\s*\)\s*\(([^;{}]*)\)\s*;',
    re.MULTILINE,
)

mismatches = []
checked = 0
for rel in cpp_files:
    full = os.path.join(repo_root, rel)
    try:
        with open(full, "r", encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    except OSError:
        continue
    if "FORTRAN_NAME" not in text:
        continue
    # Strip C/C++ comments and preprocessor directives to avoid matching calls or macros
    text = re.sub(r"//[^\n]*", "", text)
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    text = re.sub(r"^[ \t]*#[^\n]*", "", text, flags=re.MULTILINE)
    top = "/".join(rel.split("/")[:2])
    bucket = fort_protos_by_dir.get(top, {})
    for m in cpp_decl_re.finditer(text):
        ret_raw, sym_raw, args_raw = m.group(1), m.group(2), m.group(3)
        sym = sym_raw.lower()
        info = bucket.get(sym) or fort_protos.get(sym)
        if info is None:
            continue
        checked += 1
        cpp_ret = norm_type(ret_raw)
        cpp_args = [norm_type(a) for a in split_args(args_raw)]
        fort_ret, fort_args, fort_file = info
        # Ignore benign trailing hidden char length args on Fortran side if C++ omits or passes int/size_t
        c_cmp = list(cpp_args)
        f_cmp = list(fort_args)
        while f_cmp and f_cmp[-1] == "size_t" and (len(f_cmp) > len(c_cmp)):
            f_cmp.pop()
        # Normalize char_desc/int64 hidden lengths
        if cpp_ret != fort_ret:
            mismatches.append(f"{rel}: {sym} return mismatch: C++={cpp_ret} vs Fortran({fort_file})={fort_ret}")
            continue
        if len(c_cmp) != len(f_cmp):
            mismatches.append(f"{rel}: {sym} arg count mismatch: C++={len(c_cmp)} ({c_cmp}) vs Fortran({fort_file})={len(f_cmp)} ({f_cmp})")
            continue
        for idx, (ca, fa) in enumerate(zip(c_cmp, f_cmp), 1):
            if ca == fa:
                continue
            # Allow void* wildcard
            if ca == "void*" or fa == "void*":
                continue
            # Allow size_t / int32 / int64 for trailing hidden char len
            if fa == "size_t" and ca in ("int32", "int64", "size_t") and idx > f_cmp.count("char*"):
                continue
            # Skip unknown raw types unless both sides are known
            if ca.startswith("raw:") or fa.startswith("raw:"):
                continue
            mismatches.append(f"{rel}: {sym} arg #{idx} mismatch: C++={ca} vs Fortran({fort_file})={fa}")

if mismatches:
    print(f"Fortran ABI check found {len(mismatches)} mismatch(es) across {checked} declaration(s):", file=sys.stderr)
    for msg in mismatches[:50]:
        print(f"  {msg}", file=sys.stderr)
    if len(mismatches) > 50:
        print(f"  ... and {len(mismatches) - 50} more.", file=sys.stderr)
    sys.exit(1)

print(f"Done (fortran-abi: {checked} C++ FORTRAN_NAME declaration(s) checked against {len(fort_protos)} Fortran prototype(s), 0 mismatches).")
PY
}

if [ "${SUBCMD}" = "fortran-abi" ]; then
    run_fortran_abi
    exit $?
fi

if ! run_cpp_lint; then
    OVERALL_RC=1
fi
if ! run_fortran_lint; then
    OVERALL_RC=1
fi
if [ "${LANG_SCOPE}" = "all" ] || [ "${LANG_SCOPE}" = "fortran" ]; then
    if [ "${TOOL}" = "auto" ]; then
        if ! run_fortran_abi; then
            OVERALL_RC=1
        fi
    fi
fi
exit "${OVERALL_RC}"
