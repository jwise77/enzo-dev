#!/usr/bin/env python3
"""
Static analyzer for Enzo C/C++/CUDA and Fortran routine lengths, routine header
documentation, contiguous uncommented code runs, and retired preprocessor guards.

Supports full-tree baseline audits and targeted per-wave / per-PR gating:
  - Maximum non-comment, non-blank code lines per routine (--max-routine-code-lines)
  - Routine header comment requirement above signatures (--require-headers-min-lines)
  - Maximum contiguous uncommented code run inside routines (--max-uncommented-run)
  - Approved #ifdef UNUSED allowlist enforcement (--check-unused-blocks)
  - Retired macro/header guard checks (--check-retired-macros)
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Set, Tuple

CPP_EXTS: Set[str] = {
    ".c",
    ".C",
    ".cc",
    ".cpp",
    ".cxx",
    ".cu",
    ".h",
    ".H",
    ".hpp",
    ".inl",
}
FIXED_FORTRAN_EXTS: Set[str] = {".F", ".f"}
FREE_FORTRAN_EXTS: Set[str] = {".F90", ".f90"}
ALL_SOURCE_EXTS: Set[str] = CPP_EXTS | FIXED_FORTRAN_EXTS | FREE_FORTRAN_EXTS

EXCLUDED_PREFIXES: Tuple[str, ...] = (
    "src/enzo/uuid/",
    "src/P-GroupFinder/nrsrc/",
    "src/mpgrafic/",
    "src/performance_tools/",
    "src/enzo/auto_show_",
)

EXCLUDED_EXACT: Set[str] = {
    "src/inits/cosmo.h",
    "src/enzo/f2c.h",
    "src/enzo/ffte4X.F90",
    "src/inits/ffte4X.F",
}

APPROVED_UNUSED_BLOCKS: Dict[str, int] = {
    "src/enzo/CheckEnergyConservation.C": 1,
    "src/enzo/Grid_TestGravityInitializeGrid.C": 1,
    "src/enzo/Grid_TestGravitySphereInitializeGrid.C": 1,
    "src/enzo/flux_twoshock.F": 1,
    "src/enzo/inteuler.F": 1,
    "src/enzo/twoshock.F": 1,
}

CONTROL_KEYWORDS: Set[str] = {
    "if",
    "for",
    "while",
    "switch",
    "catch",
    "sizeof",
    "alignas",
    "alignof",
    "decltype",
    "static_assert",
    "return",
}

CPP_PPNUM_RE = re.compile(
    r"(?:\.[0-9]|[0-9])(?:[eEpP][+\-]|[0-9A-Za-z_.]|'[0-9A-Za-z_])*"
)
CPP_RAW_STR_RE = re.compile(r'(?:u8|u|U|L)?R"([^ ()\\\t\r\n]{0,16})\(')


@dataclass
class RoutineReport:
  file: str
  name: str
  start_line: int
  end_line: int
  code_lines: int
  comment_lines: int
  inline_comment_lines: int
  has_header: bool
  max_uncommented_run: int
  max_run_start_line: int
  max_run_end_line: int


@dataclass
class FileSummary:
  file: str
  code_lines: int
  standalone_comment_lines: int
  inline_comment_lines: int
  blank_lines: int
  routines: List[RoutineReport]


def is_first_party_source(rel_path: str) -> bool:
  rel_norm = rel_path.replace("\\", "/")
  if not rel_norm.startswith("src/"):
    return False
  if rel_norm in EXCLUDED_EXACT:
    return False
  for prefix in EXCLUDED_PREFIXES:
    if rel_norm.startswith(prefix):
      return False
  ext = Path(rel_norm).suffix
  return ext in ALL_SOURCE_EXTS


def is_substantive_comment_text(text: str, routine_name: str = "") -> bool:
  words = re.findall(r"[A-Za-z_][A-Za-z0-9_]*", text)
  if not words:
    return False
  bare_name = routine_name.split("::")[-1].lstrip("~").lower()
  excluded = {"subroutine", "function", "program", bare_name}
  if bare_name:
    for tok in re.findall(r"[a-z]{2,}", bare_name):
      excluded.add(tok)
  filtered = [
      w
      for w in words
      if len(w) >= 2 and w.lower() not in excluded and re.search(r"[A-Za-z]", w)
  ]
  return sum(len(w) for w in filtered) >= 8


def analyze_cpp_lines_and_mask(
    source: str,
) -> Tuple[str, List[bool], List[bool], List[str]]:
  """Classify C/C++/CUDA lines and return a comment/string-masked copy."""
  n = len(source)
  masked = list(source)
  line_idx = 0
  num_lines = source.count("\n") + 1
  has_code = [False] * num_lines
  has_comment = [False] * num_lines
  comment_texts: List[List[str]] = [[] for _ in range(num_lines)]

  i = 0
  while i < n:
    ch = source[i]
    if ch == "\n":
      line_idx += 1
      i += 1
      continue

    if ch in (" ", "\t", "\r", "\f", "\v"):
      i += 1
      continue

    # Line comment //
    if ch == "/" and i + 1 < n and source[i + 1] == "/":
      start = i + 2
      masked[i] = " "
      masked[i + 1] = " "
      i += 2
      while i < n and source[i] != "\n":
        masked[i] = " "
        i += 1
      txt = source[start:i]
      comment_texts[line_idx].append(txt)
      if re.search(r"[A-Za-z0-9]", txt):
        has_comment[line_idx] = True
      continue

    # Block comment /* ... */
    if ch == "/" and i + 1 < n and source[i + 1] == "*":
      masked[i] = " "
      masked[i + 1] = " "
      i += 2
      seg_start = i
      while i < n:
        if source[i] == "*" and i + 1 < n and source[i + 1] == "/":
          txt = source[seg_start:i]
          comment_texts[line_idx].append(txt)
          if re.search(r"[A-Za-z0-9]", txt):
            has_comment[line_idx] = True
          masked[i] = " "
          masked[i + 1] = " "
          i += 2
          break
        if source[i] == "\n":
          txt = source[seg_start:i]
          comment_texts[line_idx].append(txt)
          if re.search(r"[A-Za-z0-9]", txt):
            has_comment[line_idx] = True
          line_idx += 1
          i += 1
          seg_start = i
        else:
          masked[i] = " "
          i += 1
      continue

    # Raw string literal R"delim(...)delim" (with optional encoding prefix)
    if ch in ("R", "u", "U", "L") and (
        i == 0 or not (source[i - 1].isalnum() or source[i - 1] == "_")
    ):
      m = CPP_RAW_STR_RE.match(source, i)
      if m is not None:
        delim = ")" + m.group(1) + '"'
        has_code[line_idx] = True
        i += len(m.group(0))
        while i < n:
          if source.startswith(delim, i):
            for k in range(len(delim) - 1):
              masked[i + k] = " "
            has_code[line_idx] = True
            i += len(delim)
            break
          if source[i] == "\n":
            line_idx += 1
          else:
            masked[i] = " "
            has_code[line_idx] = True
          i += 1
        continue

    # Preprocessing number (consumes C++14 digit separators like 1'000'000 safely)
    if ch.isdigit() or (ch == "." and i + 1 < n and source[i + 1].isdigit()):
      m_num = CPP_PPNUM_RE.match(source, i)
      if m_num is not None:
        has_code[line_idx] = True
        i = m_num.end()
        continue

    # Standard string or char literal
    if ch in ('"', "'"):
      quote = ch
      has_code[line_idx] = True
      i += 1
      while i < n:
        c2 = source[i]
        if c2 == "\\":
          masked[i] = " "
          if i + 1 < n:
            if source[i + 1] == "\n":
              line_idx += 1
            else:
              masked[i + 1] = " "
            i += 2
          else:
            i += 1
          continue
        if c2 == quote:
          has_code[line_idx] = True
          i += 1
          break
        if c2 == "\n":
          line_idx += 1
          i += 1
          break
        masked[i] = " "
        has_code[line_idx] = True
        i += 1
      continue

    has_code[line_idx] = True
    i += 1

  joined_comments = [" ".join(parts) for parts in comment_texts]
  return "".join(masked), has_code, has_comment, joined_comments


def check_cpp_header_above(
    sig_line_idx: int,
    raw_lines: Sequence[str],
    has_code: Sequence[bool],
    comment_texts: Sequence[str],
    routine_name: str,
    open_brace_idx: Optional[int] = None,
) -> bool:
  """Check lines immediately above a C/C++ routine signature (and pre-'{' comments) for prose docs."""
  collected: List[str] = []
  idx = sig_line_idx - 1
  while idx >= 0:
    stripped = raw_lines[idx].strip()
    if not stripped:
      if collected:
        # Allow a single blank line inside or between comment blocks, stop if no more comments.
        if idx > 0 and not has_code[idx - 1] and comment_texts[idx - 1].strip():
          idx -= 1
          continue
        break
      idx -= 1
      continue

    if not has_code[idx]:
      if comment_texts[idx].strip():
        collected.append(comment_texts[idx])
      idx -= 1
      continue

    # Allow preprocessor guard lines (#ifdef / #if / #else / #endif) directly wrapping signature
    if re.match(r"^#\s*(if|ifdef|ifndef|elif|else|endif)\b", stripped):
      if comment_texts[idx].strip():
        collected.append(comment_texts[idx])
      idx -= 1
      continue

    # Hit an executable/declaration/include line before finding comments (or above comments)
    break

  if is_substantive_comment_text(" ".join(reversed(collected)), routine_name):
    return True

  # Also allow K&R-style documentation blocks placed strictly between the
  # closing ')' of the parameter list and an opening '{' on its own line.
  if open_brace_idx is not None and open_brace_idx > sig_line_idx:
    brace_prefix = raw_lines[open_brace_idx].split("{", 1)[0].strip()
    if not brace_prefix:
      pre_brace: List[str] = []
      k = open_brace_idx - 1
      while k > sig_line_idx and not has_code[k]:
        if comment_texts[k].strip():
          pre_brace.append(comment_texts[k])
        k -= 1
      if pre_brace and has_code[k] and ")" in raw_lines[k]:
        if is_substantive_comment_text(" ".join(reversed(pre_brace)), routine_name):
          return True

  return False


def strip_leading_cpp_templates_and_target_macros(text: str) -> str:
  """Strip ENZO_*_DECLARE_TARGET, access labels, and leading template <...> clauses."""
  s = re.sub(r"\bENZO_(?:BEGIN|END)_DECLARE_TARGET\b", " ", text).strip()
  while True:
    m_acc = re.match(r"^(public|private|protected)\s*:\s*(.*)$", s)
    if m_acc:
      s = m_acc.group(2).strip()
      continue
    m_tpl = re.match(r"^template\s*<", s)
    if m_tpl:
      depth = 0
      pdepth = 0
      i = m_tpl.end() - 1
      n = len(s)
      while i < n:
        ch = s[i]
        if ch == "(":
          pdepth += 1
        elif ch == ")" and pdepth > 0:
          pdepth -= 1
        elif pdepth == 0:
          if ch == "<":
            depth += 1
          elif ch == ">":
            depth -= 1
            if depth == 0:
              i += 1
              break
        i += 1
      s = s[i:].strip()
      continue
    break
  return s


def classify_cpp_open_brace(
    header_lines_with_idx: Sequence[Tuple[int, str]],
) -> Tuple[str, Optional[str], int]:
  """
  Classify an outer-scope '{' given the masked non-preprocessor lines preceding it.
  Returns (kind, routine_name, sig_start_line_0based) where kind is one of:
    'NAMESPACE', 'EXTERN_C', 'TYPE', 'OTHER', 'FUNCTION'
  """
  filtered = [(ln, txt) for ln, txt in header_lines_with_idx if txt.strip()]
  if not filtered:
    return ("OTHER", None, 0)

  combined = " ".join(txt.strip() for _, txt in filtered).strip()
  sig_start = filtered[0][0]

  # Recompute accurate sig_start skipping access specifiers and declare-target macros
  for ln, txt in filtered:
    st = re.sub(r"\bENZO_(?:BEGIN|END)_DECLARE_TARGET\b", " ", txt).strip()
    if not st or re.match(r"^(public|private|protected)\s*:$", st):
      continue
    sig_start = ln
    break

  combined = strip_leading_cpp_templates_and_target_macros(combined)
  if not combined:
    return ("OTHER", None, sig_start)

  if re.match(r"^(inline\s+)?namespace\b", combined):
    return ("NAMESPACE", None, sig_start)
  if re.match(r'^extern\s+"\s*"\s*$', combined):
    return ("EXTERN_C", None, sig_start)
  if re.match(r"^(typedef\s+)?(enum|union)\b", combined):
    return ("OTHER", None, sig_start)

  no_attr = re.sub(
      r"\b(?:alignas|__attribute__)\s*\((?:[^()]*|\([^()]*\))*\)", " ", combined
  )
  before_colon = re.split(r"(?<!:):(?!:)", no_attr, maxsplit=1)[0]
  if (
      "(" not in before_colon
      and "=" not in before_colon
      and re.search(r"\b(class|struct)\b", before_colon)
  ):
    return ("TYPE", None, sig_start)

  # Check assignment initializer before '(' (excluding operator= / operator==)
  no_ops = re.sub(r"\boperator\s*(?:<<=|>>=|->\*|[+\-*/%^&|~!=<>]=?)", "operator_eq", combined)
  paren_pos = no_ops.find("(")
  eq_pos = no_ops.find("=")
  if eq_pos != -1 and (paren_pos == -1 or eq_pos < paren_pos):
    return ("OTHER", None, sig_start)

  if paren_pos == -1:
    if re.search(r"\b(class|struct)\b", combined):
      return ("TYPE", None, sig_start)
    return ("OTHER", None, sig_start)

  # Find the last top-level (...) group before trailing qualifiers / ctor init list.
  # Walk parentheses across no_ops to locate parameter lists.
  groups: List[Tuple[int, int]] = []
  depth = 0
  g_start = -1
  for idx, ch in enumerate(no_ops):
    if ch == "(":
      if depth == 0:
        g_start = idx
      depth += 1
    elif ch == ")":
      if depth > 0:
        depth -= 1
        if depth == 0 and g_start != -1:
          groups.append((g_start, idx))
          g_start = -1

  if not groups:
    return ("OTHER", None, sig_start)

  # Choose the parameter-list (...) group: if there's a ctor initializer ':' outside parens,
  # the parameter list is the last group before that single ':'.
  colon_pos = -1
  p_depth = 0
  a_depth = 0
  k = 0
  while k < len(no_ops):
    ch = no_ops[k]
    if ch == "(":
      p_depth += 1
    elif ch == ")" and p_depth > 0:
      p_depth -= 1
    elif ch == "<" and p_depth == 0:
      a_depth += 1
    elif ch == ">" and p_depth == 0 and a_depth > 0:
      a_depth -= 1
    elif ch == ":" and p_depth == 0 and a_depth == 0:
      if k + 1 < len(no_ops) and no_ops[k + 1] == ":":
        k += 2
        continue
      if k > 0 and no_ops[k - 1] == ":":
        k += 1
        continue
      # Single colon after at least one (...) group -> ctor initializer list
      if any(g[1] < k for g in groups):
        colon_pos = k
        break
    k += 1

  candidate_groups = [g for g in groups if colon_pos == -1 or g[1] < colon_pos]
  if not candidate_groups:
    return ("OTHER", None, sig_start)

  # If trailing __attribute__((...)) or noexcept(...) follows, step back to the actual param list
  param_group = candidate_groups[-1]
  while len(candidate_groups) >= 2:
    before_g = no_ops[: param_group[0]].rstrip()
    if re.search(r"\b(__attribute__|noexcept|alignas|requires)\s*$", before_g):
      candidate_groups.pop()
      param_group = candidate_groups[-1]
    else:
      break

  prefix = combined[: param_group[0]].rstrip()
  if not prefix:
    return ("OTHER", None, sig_start)

  # Extract routine name from end of prefix
  m_op = re.search(
      r"((?:[A-Za-z_]\w*\s*::\s*)*operator\s*(?:\(\)|\[\]|new(?:\[\])?|delete(?:\[\])?|[+\-*/%^&|~!=<>]+|[A-Za-z_]\w*))\s*$",
      prefix,
  )
  if m_op:
    r_name = re.sub(r"\s+", "", m_op.group(1))
  else:
    # Strip trailing template specialization args <...> on function name if present
    prefix_clean = prefix
    if prefix_clean.endswith(">"):
      ad = 0
      pos = len(prefix_clean) - 1
      while pos >= 0:
        if prefix_clean[pos] == ">":
          ad += 1
        elif prefix_clean[pos] == "<":
          ad -= 1
          if ad == 0:
            prefix_clean = prefix_clean[:pos].rstrip()
            break
        pos -= 1
    m_name = re.search(r"((?:[A-Za-z_]\w*\s*::\s*)*~?[A-Za-z_]\w*)\s*$", prefix_clean)
    if m_name:
      r_name = re.sub(r"\s+", "", m_name.group(1))
    else:
      m_macro_fn = re.search(r"\bFORTRAN_NAME\s*\(\s*([A-Za-z_]\w*)\s*\)\s*$", prefix_clean)
      if not m_macro_fn:
        return ("OTHER", None, sig_start)
      r_name = m_macro_fn.group(1)

  bare = r_name.split("::")[-1].lstrip("~")
  if bare in CONTROL_KEYWORDS:
    return ("OTHER", None, sig_start)

  return ("FUNCTION", r_name, sig_start)


def compute_routine_metrics(
    rel_file: str,
    name: str,
    start_idx: int,
    end_idx: int,
    has_header: bool,
    has_code: Sequence[bool],
    has_comment: Sequence[bool],
    comment_texts: Sequence[str],
) -> RoutineReport:
  code_cnt = 0
  comm_cnt = 0
  inline_cnt = 0
  cur_run = 0
  cur_run_start = start_idx + 1
  max_run = 0
  max_run_start = start_idx + 1
  max_run_end = start_idx + 1

  for idx in range(start_idx, end_idx + 1):
    c_code = has_code[idx]
    c_comm = has_comment[idx] and is_substantive_comment_text(comment_texts[idx])
    if c_code:
      code_cnt += 1
      if has_comment[idx]:
        inline_cnt += 1
      if c_comm:
        cur_run = 0
      else:
        if cur_run == 0:
          cur_run_start = idx + 1
        cur_run += 1
        if cur_run > max_run:
          max_run = cur_run
          max_run_start = cur_run_start
          max_run_end = idx + 1
    else:
      if has_comment[idx]:
        comm_cnt += 1
      if c_comm:
        cur_run = 0

  return RoutineReport(
      file=rel_file,
      name=name,
      start_line=start_idx + 1,
      end_line=end_idx + 1,
      code_lines=code_cnt,
      comment_lines=comm_cnt,
      inline_comment_lines=inline_cnt,
      has_header=has_header,
      max_uncommented_run=max_run,
      max_run_start_line=max_run_start,
      max_run_end_line=max_run_end,
  )


def analyze_cpp_file(rel_file: str, source: str) -> FileSummary:
  raw_lines = source.splitlines()
  if not raw_lines:
    return FileSummary(rel_file, 0, 0, 0, 0, [])

  masked, has_code, has_comment, comment_texts = analyze_cpp_lines_and_mask(source)
  masked_lines = masked.splitlines()
  # Pad if trailing newline stripped by splitlines
  num_lines = len(raw_lines)
  has_code = has_code[:num_lines]
  has_comment = has_comment[:num_lines]
  comment_texts = comment_texts[:num_lines]

  total_code = sum(1 for i in range(num_lines) if has_code[i])
  total_standalone_comm = sum(
      1 for i in range(num_lines) if not has_code[i] and has_comment[i]
  )
  total_inline_comm = sum(
      1 for i in range(num_lines) if has_code[i] and has_comment[i]
  )
  total_blank = sum(
      1 for i in range(num_lines) if not has_code[i] and not has_comment[i]
  )

  routines: List[RoutineReport] = []
  # Scope stack entries: (kind, routine_name, sig_start_idx, open_brace_idx)
  scope_stack: List[Tuple[str, Optional[str], int, int]] = []
  # Preprocessor conditional stack to prevent unbalanced #if / #else '{' or '(' drift:
  # entries are snapshots (len(scope_stack), outer_paren_depth) at #if
  pp_stack: List[Tuple[int, int]] = []
  header_buf: List[Tuple[int, str]] = []
  outer_paren_depth = 0
  in_pp_continuation = False

  for line_idx, m_line in enumerate(masked_lines):
    stripped = m_line.strip()
    if in_pp_continuation:
      in_pp_continuation = raw_lines[line_idx].rstrip().endswith("\\")
      continue
    if stripped.startswith("#"):
      in_pp_continuation = raw_lines[line_idx].rstrip().endswith("\\")
      m_pp = re.match(r"^#\s*(if|ifdef|ifndef|elif|else|endif)\b", stripped)
      if m_pp:
        kw = m_pp.group(1)
        if kw in ("if", "ifdef", "ifndef"):
          pp_stack.append((len(scope_stack), outer_paren_depth))
        elif kw in ("else", "elif") and pp_stack:
          # Restore brace and paren depth to pre-#if state if #if branch left unclosed delimiters
          target_depth, target_paren = pp_stack[-1]
          while len(scope_stack) > target_depth:
            scope_stack.pop()
          outer_paren_depth = target_paren
        elif kw == "endif" and pp_stack:
          pp_stack.pop()
      continue

    in_func = any(s[0] == "FUNCTION" for s in scope_stack)
    seg_start = 0
    for col, ch in enumerate(m_line):
      if not in_func:
        if ch == "(":
          outer_paren_depth += 1
          continue
        if ch == ")":
          if outer_paren_depth > 0:
            outer_paren_depth -= 1
          continue
        if outer_paren_depth > 0:
          continue

      if ch == ";" and not in_func:
        header_buf.clear()
        outer_paren_depth = 0
        seg_start = col + 1
      elif ch == "{":
        if not in_func:
          chunk = m_line[seg_start:col]
          if chunk.strip():
            header_buf.append((line_idx, chunk))
          outer_ok = all(
              s[0] in ("NAMESPACE", "EXTERN_C", "TYPE") for s in scope_stack
          )
          if outer_ok:
            kind, r_name, sig_start = classify_cpp_open_brace(header_buf)
          else:
            kind, r_name, sig_start = ("OTHER", None, line_idx)
          header_buf.clear()
          outer_paren_depth = 0
          scope_stack.append((kind, r_name, sig_start, line_idx))
          in_func = any(s[0] == "FUNCTION" for s in scope_stack)
        else:
          scope_stack.append(("INNER", None, line_idx, line_idx))
        seg_start = col + 1
      elif ch == "}":
        if not in_func:
          header_buf.clear()
          outer_paren_depth = 0
        if scope_stack:
          kind, r_name, sig_start, open_brace_idx = scope_stack.pop()
          if kind == "FUNCTION" and r_name is not None:
            has_hdr = check_cpp_header_above(
                sig_start,
                raw_lines,
                has_code,
                comment_texts,
                r_name,
                open_brace_idx=open_brace_idx,
            )
            routines.append(
                compute_routine_metrics(
                    rel_file,
                    r_name,
                    sig_start,
                    line_idx,
                    has_hdr,
                    has_code,
                    has_comment,
                    comment_texts,
                )
            )
        in_func = any(s[0] == "FUNCTION" for s in scope_stack)
        seg_start = col + 1

    if not in_func and seg_start < len(m_line):
      rem = m_line[seg_start:]
      if rem.strip():
        header_buf.append((line_idx, rem))

  return FileSummary(
      file=rel_file,
      code_lines=total_code,
      standalone_comment_lines=total_standalone_comm,
      inline_comment_lines=total_inline_comm,
      blank_lines=total_blank,
      routines=routines,
  )


def strip_fortran_line_comment(code_part: str) -> Tuple[str, str]:
  """Split a Fortran line into (code_without_comment, comment_text), respecting strings."""
  in_quote: Optional[str] = None
  i = 0
  n = len(code_part)
  while i < n:
    ch = code_part[i]
    if in_quote is not None:
      if ch == in_quote:
        if i + 1 < n and code_part[i + 1] == in_quote:
          i += 2
          continue
        in_quote = None
      i += 1
      continue
    if ch in ("'", '"'):
      in_quote = ch
      i += 1
      continue
    if ch == "!":
      # Check if !$omp / !$ sentinel at start of trimmed text
      prefix = code_part[:i].strip()
      if not prefix and re.match(r"^!\$(?:omp\b|\s)", code_part[i:], re.IGNORECASE):
        return (code_part, "")
      return (code_part[:i], code_part[i + 1 :])
    i += 1
  return (code_part, "")


def analyze_fortran_file(rel_file: str, source: str, fixed_form: bool) -> FileSummary:
  raw_lines = source.splitlines()
  num_lines = len(raw_lines)
  if num_lines == 0:
    return FileSummary(rel_file, 0, 0, 0, 0, [])

  has_code = [False] * num_lines
  has_comment = [False] * num_lines
  comment_texts = [""] * num_lines
  code_only_lines = [""] * num_lines
  is_pp = [False] * num_lines

  for idx, line in enumerate(raw_lines):
    stripped = line.strip()
    if not stripped:
      continue
    if stripped.startswith("#"):
      is_pp[idx] = True
      has_code[idx] = True
      continue

    if fixed_form:
      c0 = line[0]
      if c0 in ("c", "C", "*", "!"):
        # Check fixed-form OpenMP sentinel c$omp / !$omp / c$
        if re.match(r"^[cC*!]\$(?:omp\b|\s)", line, re.IGNORECASE):
          c_part, comm_part = strip_fortran_line_comment(line[2:])
          has_code[idx] = True
          code_only_lines[idx] = line[:2] + c_part
          if comm_part.strip():
            has_comment[idx] = True
            comment_texts[idx] = comm_part
        else:
          txt = line[1:]
          comment_texts[idx] = txt
          if re.search(r"[A-Za-z0-9]", txt):
            has_comment[idx] = True
        continue

    c_part, comm_part = strip_fortran_line_comment(line)
    if c_part.strip():
      has_code[idx] = True
      code_only_lines[idx] = c_part
    if comm_part.strip():
      comment_texts[idx] = comm_part
      if re.search(r"[A-Za-z0-9]", comm_part):
        has_comment[idx] = True

  total_code = sum(1 for i in range(num_lines) if has_code[i])
  total_standalone_comm = sum(
      1 for i in range(num_lines) if not has_code[i] and has_comment[i]
  )
  total_inline_comm = sum(
      1 for i in range(num_lines) if has_code[i] and has_comment[i]
  )
  total_blank = sum(
      1 for i in range(num_lines) if not has_code[i] and not has_comment[i]
  )

  routines: List[RoutineReport] = []
  in_interface = False
  active_stack: List[Tuple[str, str, int]] = []  # (kind, name, start_idx)

  start_re = re.compile(
      r"^(?:(?:pure|elemental|recursive|impure|module|"
      r"integer(?:\s*\([^)]*\)|\*\d+)?|real(?:\s*\([^)]*\)|\*\d+)?|"
      r"double\s+precision|complex(?:\s*\([^)]*\)|\*\d+)?|"
      r"logical(?:\s*\([^)]*\)|\*\d+)?|character(?:\s*\([^)]*\)|\*\d+)?|"
      r"R_PREC|P_PREC|PINT_PREC|CMPLX_PREC)\s+)*"
      r"(subroutine|function|program)\s+([A-Za-z_]\w*)\b",
      re.IGNORECASE,
  )

  for idx in range(num_lines):
    if not has_code[idx] or is_pp[idx]:
      continue
    stmt = code_only_lines[idx]
    if fixed_form:
      # Skip fixed-form continuation lines when matching statement keywords
      if len(stmt) >= 6 and stmt[5] not in (" ", "0") and stmt[:5].strip() == "":
        continue
      stmt_trim = (stmt[6:] if len(stmt) > 6 else "").strip()
    else:
      stmt_trim = stmt.strip()

    if not stmt_trim:
      continue

    if re.match(r"^interface\b", stmt_trim, re.IGNORECASE):
      in_interface = True
      continue
    if re.match(r"^end\s*interface\b", stmt_trim, re.IGNORECASE):
      in_interface = False
      continue
    if in_interface:
      continue

    # Check end of subroutine/function/program
    m_end = re.match(
        r"^end(?:\s+(subroutine|function|program)(?:\s+([A-Za-z_]\w*))?)?\s*$",
        stmt_trim,
        re.IGNORECASE,
    )
    if m_end and active_stack:
      kind, r_name, s_idx = active_stack.pop()
      has_hdr = check_cpp_header_above(
          s_idx, raw_lines, has_code, comment_texts, r_name
      )
      if not has_hdr:
        # Inspect preamble documentation inside subroutine/function before implicit none
        # or first executable/declaration statement (legacy KRONOS/Enzo Fortran headers).
        preamble_comments: List[str] = []
        in_sig_cont = True
        prev_continued = (not fixed_form) and code_only_lines[s_idx].rstrip().endswith("&")
        for k in range(s_idx + 1, idx):
          if not has_code[k]:
            if comment_texts[k].strip():
              preamble_comments.append(comment_texts[k])
            continue
          if is_pp[k]:
            continue
          c_line = code_only_lines[k]
          if fixed_form:
            is_cont = (
                len(c_line) >= 6
                and c_line[5] not in (" ", "0")
                and c_line[:5].strip() == ""
            )
            c_trim = (c_line[6:] if len(c_line) > 6 else "").strip()
          else:
            is_cont = prev_continued
            prev_continued = c_line.rstrip().endswith("&")
            c_trim = c_line.strip()
          if in_sig_cont and is_cont:
            continue
          in_sig_cont = False
          if re.match(r"^implicit\s+none\b", c_trim, re.IGNORECASE):
            break
          break
        has_hdr = is_substantive_comment_text(" ".join(preamble_comments), r_name)
      routines.append(
          compute_routine_metrics(
              rel_file,
              r_name,
              s_idx,
              idx,
              has_hdr,
              has_code,
              has_comment,
              comment_texts,
          )
      )
      continue

    m_start = start_re.match(stmt_trim)
    if m_start:
      kind = m_start.group(1).lower()
      r_name = m_start.group(2)
      active_stack.append((kind, r_name, idx))

  return FileSummary(
      file=rel_file,
      code_lines=total_code,
      standalone_comment_lines=total_standalone_comm,
      inline_comment_lines=total_inline_comm,
      blank_lines=total_blank,
      routines=routines,
  )


def git_tracked_files(repo_root: Path, paths: Sequence[str]) -> List[str]:
  res = subprocess.run(
      ["git", "--no-optional-locks", "ls-files", "--", *paths],
      cwd=repo_root,
      capture_output=True,
      text=True,
      check=True,
  )
  return [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]


def collect_target_files(
    repo_root: Path,
    check_modified: bool,
    base_ref: str,
    explicit_paths: Optional[Sequence[str]],
) -> List[str]:
  if explicit_paths:
    found: List[str] = []
    for p_str in explicit_paths:
      p = (repo_root / p_str).resolve() if not Path(p_str).is_absolute() else Path(p_str)
      if p.is_file():
        rel = p.relative_to(repo_root).as_posix()
        if is_first_party_source(rel):
          found.append(rel)
      elif p.is_dir():
        rel_dir = p.relative_to(repo_root).as_posix()
        for rel in git_tracked_files(repo_root, [rel_dir]):
          if is_first_party_source(rel) and (repo_root / rel).is_file():
            found.append(rel)
    return sorted(set(found))

  if check_modified:
    cmd = [
        "git",
        "--no-optional-locks",
        "diff",
        "--name-only",
        "--diff-filter=ACMR",
        base_ref,
        "--",
        "src/",
    ]
    res = subprocess.run(
        cmd, cwd=repo_root, capture_output=True, text=True, check=True
    )
    rels = [
        ln.strip()
        for ln in res.stdout.splitlines()
        if ln.strip() and is_first_party_source(ln.strip())
    ]
    return sorted(set(rels))

  return [
      rel
      for rel in git_tracked_files(repo_root, ["src/"])
      if is_first_party_source(rel) and (repo_root / rel).is_file()
  ]


def check_unused_blocks(repo_root: Path) -> List[str]:
  errors: List[str] = []
  unused_re = re.compile(r"^\s*#\s*(?:ifn?def\s+UNUSED\b|if\b.*\bUNUSED\b)")
  counts: Dict[str, List[int]] = {}
  for rel in git_tracked_files(repo_root, ["src/"]):
    child = repo_root / rel
    if not child.is_file() or child.suffix not in ALL_SOURCE_EXTS:
      continue
    text = child.read_text(encoding="utf-8", errors="replace")
    for idx, line in enumerate(text.splitlines(), start=1):
      if unused_re.match(line):
        counts.setdefault(rel, []).append(idx)

  for rel, lines in sorted(counts.items()):
    allowed = APPROVED_UNUSED_BLOCKS.get(rel, 0)
    if len(lines) != allowed:
      errors.append(
          f"Unapproved #ifdef UNUSED in {rel} at lines {lines} "
          f"(found {len(lines)}, allowed {allowed})"
      )
  return errors


def check_retired_macros(repo_root: Path) -> List[str]:
  errors: List[str] = []
  retired_re = re.compile(
      r"\b(NEW_GRID_IO|USE_HDF5_GROUPS|USE_HDF4|ENZO_NO_HDF5)\b|sse2neon\.h"
  )
  src_only_re = re.compile(r"\bENZO_USE_HDF4\b")
  for rel in git_tracked_files(repo_root, ["src/", "cmake/", "CMakeLists.txt"]):
    child = repo_root / rel
    if not child.is_file():
      continue
    text = child.read_text(encoding="utf-8", errors="replace")
    for idx, line in enumerate(text.splitlines(), start=1):
      if retired_re.search(line) or (rel.startswith("src/") and src_only_re.search(line)):
        errors.append(f"Retired macro/header reference in {rel}:{idx}: {line.strip()}")
  return errors


def run_self_test() -> int:
  sample_cpp = """
#include <cmath>
// Compute kinetic energy density 0.5 * rho * v^2 in code units.
Real ComputeKinetic(Real rho, Real vx) {
  Real v2 = vx * vx;
  return 0.5 * rho * v2;
}

int MissingHeaderFunc(int n) {
  int acc = 0;
  for (int i = 0; i < n; ++i) {
    acc += i;
  }
  return acc;
}

template <bool IsMHD, int ReconMode = 1, bool CharProj = false>
// Misplaced comment below template header must not count as above signature.
void MisplacedTemplateHeader(int n) {
  int acc = n;
  (void)acc;
}

// Compute flux with default template args and brace-initialized default parameter.
template <bool IsMHD = false>
int BraceDefaultTemplate(int n, const Opts &o = Opts{}) {
  return n + o.x;
}

template <typename HeaderPOD, typename SlabElemT = Real>
class IdKeyedStore {
 public:
  // Retain matching entries in place using swap-and-pop.
  int RetainItems(int n) {
    return n;
  }
  int UndocMethod(int n) {
    return n + 1;
  }
};

ENZO_BEGIN_DECLARE_TARGET
namespace {
// Scale scalar value on target device.
int DeviceScaled(int x) {
  return 2 * x;
}
}
ENZO_END_DECLARE_TARGET

struct alignas(64) CacheAlignedBox {
  // Read aligned counter value.
  int ReadValue() const {
    return val;
  }
  int val;
};
"""
  summary = analyze_cpp_file("src/enzo/sample.C", sample_cpp)
  by_name = {r.name: r for r in summary.routines}
  expected_names = {
      "ComputeKinetic",
      "MissingHeaderFunc",
      "MisplacedTemplateHeader",
      "BraceDefaultTemplate",
      "RetainItems",
      "UndocMethod",
      "DeviceScaled",
      "ReadValue",
  }
  assert set(by_name.keys()) == expected_names, (
      f"Expected routines {sorted(expected_names)}, got {sorted(by_name.keys())}"
  )
  assert by_name["ComputeKinetic"].has_header is True
  assert by_name["MissingHeaderFunc"].has_header is False
  assert by_name["MisplacedTemplateHeader"].has_header is False
  assert by_name["BraceDefaultTemplate"].has_header is True
  assert by_name["RetainItems"].has_header is True
  assert by_name["UndocMethod"].has_header is False
  assert by_name["DeviceScaled"].has_header is True
  assert by_name["ReadValue"].has_header is True

  sample_f = """c//// SUBROUTINE BANNER_ONLY \\\\\\\\
      subroutine banner_only(x, n)
      implicit none
      integer(kind=4) n, i
      real(kind=8) x(n)
      do i = 1, n
        x(i) = 0.d0
      enddo
      return
      end

c     Advance species mass fractions over one implicit substep dt.
      subroutine documented_sub(x, n)
      implicit none
      integer(kind=4) n
      real(kind=8) x(n)
      x(1) = 1.d0
      return
      end

      subroutine preamble_doc_sub(x,
     &                            n)
c ------------------------------------------------------------------
c     Compute radiative cooling rate in CGS units from table lookup.
c ------------------------------------------------------------------
      implicit none
      integer(kind=4) n
      real(kind=8) x(n)
      x(1) = 2.d0
      return
      end
"""
  f_sum = analyze_fortran_file("src/enzo/sample.F", sample_f, fixed_form=True)
  assert len(f_sum.routines) == 3, f"Expected 3 Fortran routines, got {len(f_sum.routines)}"
  assert f_sum.routines[0].has_header is False
  assert f_sum.routines[1].has_header is True
  assert f_sum.routines[2].has_header is True
  print("SELF-TEST PASSED: audit_comments_and_lengths.py")
  return 0


def main() -> int:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
      "--repo-root",
      default=str(Path(__file__).resolve().parents[1]),
      help="Repository root directory",
  )
  parser.add_argument(
      "--check-modified",
      action="store_true",
      help="Audit only modified/added first-party src/ files relative to --base",
  )
  parser.add_argument(
      "--base",
      default="HEAD",
      help="Git base ref for --check-modified (default: HEAD)",
  )
  parser.add_argument(
      "--paths",
      nargs="*",
      help="Explicit files or directories under src/ to audit",
  )
  parser.add_argument(
      "--max-routine-code-lines",
      type=int,
      default=None,
      help="Fail if any routine exceeds this number of non-comment code lines",
  )
  parser.add_argument(
      "--require-headers-min-lines",
      type=int,
      default=None,
      help="Fail if any routine with >= N code lines is missing a header comment",
  )
  parser.add_argument(
      "--max-uncommented-run",
      type=int,
      default=None,
      help="Fail if any routine has > N contiguous uncommented non-blank code lines",
  )
  parser.add_argument(
      "--check-unused-blocks",
      action="store_true",
      help="Fail if any unapproved #ifdef UNUSED block exists in src/",
  )
  parser.add_argument(
      "--check-retired-macros",
      action="store_true",
      help="Fail if NEW_GRID_IO, USE_HDF5_GROUPS, USE_HDF4, ENZO_USE_HDF4 (src/), ENZO_NO_HDF5, or sse2neon.h exists",
  )
  parser.add_argument(
      "--top",
      type=int,
      default=12,
      help="Number of top routines to display in summary output",
  )
  parser.add_argument(
      "--json",
      default=None,
      help="Optional path to write full JSON audit report",
  )
  parser.add_argument(
      "--self-test",
      action="store_true",
      help="Run built-in analyzer self-tests and exit",
  )
  args = parser.parse_args()

  if args.self_test:
    return run_self_test()

  repo_root = Path(args.repo_root).resolve()
  files = collect_target_files(
      repo_root, args.check_modified, args.base, args.paths
  )

  summaries: List[FileSummary] = []
  all_routines: List[RoutineReport] = []

  for rel in files:
    abs_path = repo_root / rel
    if not abs_path.is_file():
      continue
    source = abs_path.read_text(encoding="utf-8", errors="replace")
    ext = abs_path.suffix
    if ext in CPP_EXTS:
      fsum = analyze_cpp_file(rel, source)
    elif ext in FIXED_FORTRAN_EXTS:
      fsum = analyze_fortran_file(rel, source, fixed_form=True)
    else:
      fsum = analyze_fortran_file(rel, source, fixed_form=False)
    summaries.append(fsum)
    all_routines.extend(fsum.routines)

  total_code = sum(s.code_lines for s in summaries)
  total_comm = sum(s.standalone_comment_lines for s in summaries)
  total_inline = sum(s.inline_comment_lines for s in summaries)
  routines_ge20 = [r for r in all_routines if r.code_lines >= 20]
  missing_hdr_ge20 = [r for r in routines_ge20 if not r.has_header]
  over_1000 = [r for r in all_routines if r.code_lines > 1000]

  print(
      f"Audited {len(summaries)} first-party files | "
      f"{total_code:,} code lines | {total_comm:,} standalone comment lines | "
      f"{total_inline:,} inline comment lines | {len(all_routines):,} routines"
  )
  print(
      f"Routines > 1000 code lines: {len(over_1000)} | "
      f"Routines >= 20 code lines missing header: {len(missing_hdr_ge20)} / {len(routines_ge20)}"
  )

  if args.top > 0 and all_routines:
    by_len = sorted(all_routines, key=lambda r: r.code_lines, reverse=True)[: args.top]
    print(f"\nTop {len(by_len)} Longest Routines (non-comment code lines):")
    for r in by_len:
      hdr_flag = "HDR" if r.has_header else "NO-HDR"
      print(
          f"  {r.code_lines:5d}L  max_run={r.max_uncommented_run:3d}L  [{hdr_flag:6s}]  "
          f"{r.file}:{r.start_line}-{r.end_line}  ({r.name})"
      )

  failures: List[str] = []

  if args.max_routine_code_lines is not None:
    for r in all_routines:
      if r.code_lines > args.max_routine_code_lines:
        failures.append(
            f"[MAX-LINES] {r.file}:{r.start_line}-{r.end_line} ({r.name}): "
            f"{r.code_lines} code lines > {args.max_routine_code_lines}"
        )

  if args.require_headers_min_lines is not None:
    for r in all_routines:
      if r.code_lines >= args.require_headers_min_lines and not r.has_header:
        failures.append(
            f"[MISSING-HEADER] {r.file}:{r.start_line} ({r.name}, {r.code_lines}L): "
            f"missing routine header comment above signature"
        )

  if args.max_uncommented_run is not None:
    for r in all_routines:
      if r.max_uncommented_run > args.max_uncommented_run:
        failures.append(
            f"[UNCOMMENTED-RUN] {r.file}:{r.max_run_start_line}-{r.max_run_end_line} "
            f"({r.name}): {r.max_uncommented_run} contiguous uncommented code lines "
            f"> {args.max_uncommented_run}"
        )

  if args.check_unused_blocks:
    failures.extend(check_unused_blocks(repo_root))

  if args.check_retired_macros:
    failures.extend(check_retired_macros(repo_root))

  if args.json:
    payload = {
        "files_audited": len(summaries),
        "total_code_lines": total_code,
        "total_standalone_comment_lines": total_comm,
        "total_inline_comment_lines": total_inline,
        "total_routines": len(all_routines),
        "routines_over_1000": [asdict(r) for r in over_1000],
        "failures": failures,
    }
    Path(args.json).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

  if failures:
    print(f"\nAUDIT FAILED ({len(failures)} violation(s)):")
    for msg in failures[:80]:
      print(f"  - {msg}")
    if len(failures) > 80:
      print(f"  ... and {len(failures) - 80} more violations.")
    return 1

  print("\nAUDIT PASSED.")
  return 0


if __name__ == "__main__":
  sys.exit(main())
