#!/usr/bin/env python3
"""
Mathematical executable-token equivalence verifier for comment-only diffs in Enzo.

Lexes before/after C/C++/CUDA and fixed/free-form Fortran sources into exact
non-comment, non-whitespace executable token streams (preserving string/character
literals, preprocessor directives, statement boundaries, and OpenMP sentinels) to
prove that a comment-only commit or working-tree diff alters ZERO executable tokens.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import subprocess
import sys
from typing import List, Optional, Sequence, Set, Tuple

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

CPP_PUNCT_RE = re.compile(
    r"(?:<<=|>>=|->\*|\.\.\.|<<|>>|<=|>=|==|!=|&&|\|\||\+\+|--|"
    r"\+=|-=|\*=|/=|%=|&=|\|=|\^=|::|->|\.\*|##|[{}()\[\];,~!%^&*+\-=/<>?:.|#])"
)
CPP_IDENT_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# C++14/17 pp-number (includes digit separators like 1'000'000 and exponent signs)
CPP_PPNUM_RE = re.compile(
    r"(?:\.[0-9]|[0-9])(?:[eEpP][+\-]|[0-9A-Za-z_.]|'[0-9A-Za-z_])*"
)
PP_INCLUDE_RE = re.compile(r"[ \t]*(include|include_next)\b")
RAW_STR_RE = re.compile(r'(?:u8|u|U|L)?R"([^ ()\\\t\r\n]{0,16})\(')
STR_PREF_RE = re.compile(r"(?:u8|u|U|L)(?=[\"'])")

FORTRAN_TOKEN_RE = re.compile(
    r"(?:\.[A-Za-z_]+\.|[0-9]+\.[0-9]*(?:[dDeEqQ][+\-]?[0-9]+)?(?:_[A-Za-z0-9_]+)?|"
    r"\.[0-9]+(?:[dDeEqQ][+\-]?[0-9]+)?(?:_[A-Za-z0-9_]+)?|"
    r"[0-9]+(?:[dDeEqQ][+\-]?[0-9]+)?(?:_[A-Za-z0-9_]+)?|"
    r"[A-Za-z_][A-Za-z0-9_]*|==|/=|<=|>=|=>|::|\*\*|//|[()\[\],=+\-*/:;%&<>])"
)


class LexError(Exception):
  """Raised when a source file contains malformed comments or literals."""


def lex_cpp_tokens(source: str, filename: str = "<cpp>") -> List[Tuple[str, int]]:
  """
  Return list of (token_text, 1_based_line) for all non-comment C/C++/CUDA tokens.
  Flags trailing '\\' on '//' comments and unclosed '/*' or string literals.
  """
  tokens: List[Tuple[str, int]] = []
  n = len(source)
  i = 0
  line = 1
  at_line_start = True
  in_pp_directive = False
  expect_include_header = False

  while i < n:
    ch = source[i]

    # Backslash-newline splice outside comments/strings
    if ch == "\\":
      if i + 1 < n and source[i + 1] == "\n":
        line += 1
        i += 2
        continue
      if i + 2 < n and source[i + 1] == "\r" and source[i + 2] == "\n":
        line += 1
        i += 3
        continue

    if ch == "\n":
      if in_pp_directive:
        tokens.append(("<PP_END>", line))
        in_pp_directive = False
        expect_include_header = False
      line += 1
      at_line_start = True
      i += 1
      continue

    if ch in (" ", "\t", "\r", "\f", "\v"):
      i += 1
      continue

    # Single-line comment //
    if ch == "/" and i + 1 < n and source[i + 1] == "/":
      i += 2
      start = i
      while i < n and source[i] != "\n":
        i += 1
      comment_body = source[start:i].rstrip(" \t\r")
      if comment_body.endswith("\\"):
        raise LexError(
            f"{filename}:{line}: single-line '//' comment ends with '\\' "
            "(swallows subsequent line)!"
        )
      continue

    # Block comment /* ... */
    if ch == "/" and i + 1 < n and source[i + 1] == "*":
      start_line = line
      i += 2
      closed = False
      while i < n:
        if source[i] == "*" and i + 1 < n and source[i + 1] == "/":
          i += 2
          closed = True
          break
        if source[i] == "\n":
          line += 1
        i += 1
      if not closed:
        raise LexError(f"{filename}:{start_line}: unclosed '/*' block comment")
      continue

    # Preprocessor directive start
    if at_line_start and ch == "#":
      in_pp_directive = True
      at_line_start = False
      tokens.append(("<PP_START>", line))
      tokens.append(("#", line))
      i += 1
      # Peek directive name to detect #include <...>
      m_dir = PP_INCLUDE_RE.match(source, i)
      if m_dir:
        expect_include_header = True
      continue

    at_line_start = False

    # Angle-bracket header name after #include
    if expect_include_header and ch == "<":
      end_angle = source.find(">", i + 1)
      nl_pos = source.find("\n", i + 1)
      if end_angle == -1 or (nl_pos != -1 and end_angle > nl_pos):
        raise LexError(f"{filename}:{line}: unclosed #include <...> header")
      tokens.append((source[i : end_angle + 1], line))
      expect_include_header = False
      i = end_angle + 1
      continue

    # Raw string literal R"delim(...)delim" (with optional encoding prefix)
    m_raw = RAW_STR_RE.match(source, i)
    if m_raw:
      start_line = line
      delim = ")" + m_raw.group(1) + '"'
      end_pos = source.find(delim, i + len(m_raw.group(0)))
      if end_pos == -1:
        raise LexError(f"{filename}:{start_line}: unclosed raw string literal")
      lit = source[i : end_pos + len(delim)]
      tokens.append((lit, start_line))
      line += lit.count("\n")
      i = end_pos + len(delim)
      expect_include_header = False
      continue

    # Prefixed string/char literal (u8"...", L"...", u'...', U'...')
    m_pref = STR_PREF_RE.match(source, i)
    prefix = ""
    if m_pref:
      prefix = m_pref.group(0)
      i += len(prefix)
      ch = source[i]

    if ch in ('"', "'"):
      quote = ch
      start_line = line
      buf = [prefix, quote]
      i += 1
      closed = False
      while i < n:
        c2 = source[i]
        if c2 == "\\":
          if i + 1 < n and source[i + 1] == "\n":
            line += 1
            i += 2
            continue
          if i + 2 < n and source[i + 1] == "\r" and source[i + 2] == "\n":
            line += 1
            i += 3
            continue
          buf.append(c2)
          if i + 1 < n:
            buf.append(source[i + 1])
            i += 2
          else:
            i += 1
          continue
        if c2 == quote:
          buf.append(quote)
          i += 1
          closed = True
          # User-defined literal suffix if present
          m_udl = CPP_IDENT_RE.match(source, i)
          if m_udl:
            buf.append(m_udl.group(0))
            i = m_udl.end()
          break
        if c2 == "\n":
          break
        buf.append(c2)
        i += 1
      if not closed:
        raise LexError(f"{filename}:{start_line}: unclosed {quote} literal")
      tokens.append(("".join(buf), start_line))
      expect_include_header = False
      continue

    # Preprocessing number (handles 1'000'000 digit separators before '\'' is seen)
    m_num = CPP_PPNUM_RE.match(source, i)
    if m_num:
      tokens.append((m_num.group(0), line))
      i = m_num.end()
      continue

    # Identifier / keyword
    m_id = CPP_IDENT_RE.match(source, i)
    if m_id:
      tokens.append((m_id.group(0), line))
      i = m_id.end()
      continue

    # Punctuator / operator
    m_p = CPP_PUNCT_RE.match(source, i)
    if m_p:
      tokens.append((m_p.group(0), line))
      i = m_p.end()
      continue

    # Fallback single non-whitespace character
    tokens.append((ch, line))
    i += 1

  if in_pp_directive:
    tokens.append(("<PP_END>", line))
  return tokens


def tokenize_fortran_statement(
    stmt: str, line_no: int, filename: str
) -> List[Tuple[str, int]]:
  """Tokenize a single comment-stripped logical Fortran statement."""
  out: List[Tuple[str, int]] = []
  i = 0
  n = len(stmt)
  while i < n:
    ch = stmt[i]
    if ch in (" ", "\t", "\r", "\n"):
      i += 1
      continue
    if ch == ";":
      out.append(("<STMT_END>", line_no))
      i += 1
      continue
    if ch in ("'", '"'):
      quote = ch
      buf = [quote]
      i += 1
      closed = False
      while i < n:
        c2 = stmt[i]
        if c2 == quote:
          buf.append(quote)
          if i + 1 < n and stmt[i + 1] == quote:
            buf.append(quote)
            i += 2
            continue
          i += 1
          closed = True
          break
        buf.append(c2)
        i += 1
      if not closed:
        raise LexError(f"{filename}:{line_no}: unclosed Fortran string literal")
      out.append(("".join(buf), line_no))
      continue

    m = FORTRAN_TOKEN_RE.match(stmt, i)
    if m:
      out.append((m.group(0), line_no))
      i = m.end()
      continue

    out.append((ch, line_no))
    i += 1
  return out


def strip_fortran_inline_comment_preserving_quote(
    text: str, in_quote: Optional[str]
) -> Tuple[str, Optional[str]]:
  """Strip trailing Fortran '!' comment while tracking multi-line string state."""
  i = 0
  n = len(text)
  while i < n:
    ch = text[i]
    if in_quote is not None:
      if ch == in_quote:
        if i + 1 < n and text[i + 1] == in_quote:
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
      return (text[:i], None)
    i += 1
  return (text, in_quote)


def lex_fixed_fortran_tokens(
    source: str, filename: str = "<fixed-fortran>"
) -> List[Tuple[str, int]]:
  """Lex fixed-form Fortran (.F/.f) preserving preprocessor, labels, continuations, and OpenMP."""
  tokens: List[Tuple[str, int]] = []
  raw_lines = source.splitlines()

  cur_stmt_parts: List[str] = []
  cur_stmt_line = 1
  cur_stmt_label = ""
  cur_in_quote: Optional[str] = None
  cur_is_omp = False
  has_open_stmt = False
  pp_open_stack: List[Tuple[bool, Optional[str], bool]] = []

  def flush_partial_before_pp() -> None:
    nonlocal cur_stmt_parts, cur_stmt_label, has_open_stmt
    if not cur_stmt_parts and not cur_stmt_label:
      return
    joined = "".join(cur_stmt_parts)
    if joined.strip() or cur_stmt_label:
      if not has_open_stmt and cur_is_omp:
        tokens.append(("<OMP_START>", cur_stmt_line))
      if cur_stmt_label:
        tokens.append((f"<LABEL:{cur_stmt_label}>", cur_stmt_line))
      tokens.extend(tokenize_fortran_statement(joined, cur_stmt_line, filename))
      has_open_stmt = True
    cur_stmt_parts = []
    cur_stmt_label = ""

  def flush_stmt() -> None:
    nonlocal cur_in_quote, cur_is_omp, has_open_stmt
    flush_partial_before_pp()
    if has_open_stmt:
      tokens.append(("<OMP_END>" if cur_is_omp else "<STMT_END>", cur_stmt_line))
    cur_in_quote = None
    cur_is_omp = False
    has_open_stmt = False

  i = 0
  num_lines = len(raw_lines)
  while i < num_lines:
    line_no = i + 1
    line = raw_lines[i].rstrip("\r")
    stripped = line.strip()

    if not stripped:
      i += 1
      continue

    # C preprocessor line (handled via C/C++ lexer; join '\' continuations)
    if stripped.startswith("#"):
      flush_partial_before_pp()
      m_pp = re.match(r"^#\s*(if|ifdef|ifndef|elif|else|endif)\b", stripped)
      if m_pp:
        kw = m_pp.group(1)
        if kw in ("if", "ifdef", "ifndef"):
          pp_open_stack.append((has_open_stmt, cur_in_quote, cur_is_omp))
        elif kw in ("else", "elif") and pp_open_stack:
          has_open_stmt, cur_in_quote, cur_is_omp = pp_open_stack[-1]
        elif kw == "endif" and pp_open_stack:
          pp_open_stack.pop()
      pp_lines = [line]
      while pp_lines[-1].rstrip().endswith("\\") and i + 1 < num_lines:
        i += 1
        pp_lines.append(raw_lines[i].rstrip("\r"))
      tokens.extend(lex_cpp_tokens("\n".join(pp_lines) + "\n", filename))
      i += 1
      continue

    c0 = line[0]
    if c0 in ("c", "C", "*", "!"):
      # Fixed-form OpenMP directive: c$omp / !$omp / *$omp (cols 1-5) or conditional c$ / !$
      m_omp = re.match(r"^[cC*!]\$(omp)?", line, re.IGNORECASE)
      if m_omp and (
          m_omp.group(1) is not None or (len(line) >= 6 and line[2:5].strip() == "")
      ):
        cont_char = line[5] if len(line) > 5 else " "
        body_raw = line[6:] if len(line) > 6 else ""
        is_cont = cont_char not in (" ", "0")
        if is_cont and cur_is_omp:
          body, cur_in_quote = strip_fortran_inline_comment_preserving_quote(
              body_raw, cur_in_quote
          )
          cur_stmt_parts.append(" " + body)
        else:
          flush_stmt()
          cur_is_omp = True
          cur_stmt_line = line_no
          tag = "OMP" if m_omp.group(1) is not None else "OMP_COND"
          body, cur_in_quote = strip_fortran_inline_comment_preserving_quote(
              body_raw, None
          )
          cur_stmt_parts = [f"{tag} {body}"]
        i += 1
        continue
      # Pure full-line comment
      i += 1
      continue

    # Inline-only comment starting before column 7 (excluding column 6 continuation '!')
    before_excl = line.find("!")
    if before_excl != -1 and before_excl != 5 and line[:before_excl].strip() == "":
      i += 1
      continue

    if "\t" in line[:6]:
      raise LexError(
          f"{filename}:{line_no}: tab character in columns 1-6 of fixed-form Fortran"
      )

    label_field = line[:5].strip()
    if label_field and not label_field.isdigit():
      raise LexError(
          f"{filename}:{line_no}: invalid non-numeric label '{label_field}' in cols 1-5"
      )

    cont_char = line[5] if len(line) > 5 else " "
    code_raw = line[6:] if len(line) > 6 else ""
    is_cont = cont_char not in (" ", "0")

    if is_cont:
      if cur_is_omp:
        flush_stmt()
      if not cur_stmt_parts and not cur_stmt_label and not has_open_stmt:
        raise LexError(
            f"{filename}:{line_no}: fixed-form continuation line without preceding statement"
        )
      code_clean, cur_in_quote = strip_fortran_inline_comment_preserving_quote(
          code_raw, cur_in_quote
      )
      cur_stmt_parts.append(code_clean)
    else:
      code_clean, next_quote = strip_fortran_inline_comment_preserving_quote(
          code_raw, None
      )
      if not code_clean.strip() and not label_field:
        i += 1
        continue
      flush_stmt()
      cur_stmt_line = line_no
      cur_stmt_label = label_field
      cur_in_quote = next_quote
      cur_stmt_parts = [code_clean]

    i += 1

  flush_stmt()
  return tokens


def lex_free_fortran_tokens(
    source: str, filename: str = "<free-fortran>"
) -> List[Tuple[str, int]]:
  """Lex free-form Fortran (.F90/.f90) preserving preprocessor, '&' continuations, and OpenMP."""
  tokens: List[Tuple[str, int]] = []
  raw_lines = source.splitlines()

  cur_parts: List[str] = []
  cur_line = 1
  cur_in_quote: Optional[str] = None
  cur_is_omp = False
  expect_cont = False
  stmt_started = False
  pp_cont_stack: List[Tuple[bool, Optional[str], bool, bool]] = []

  def flush_partial_before_pp() -> None:
    nonlocal cur_parts, stmt_started
    if not cur_parts:
      return
    joined = "".join(cur_parts)
    if joined.strip():
      if not stmt_started:
        tokens.append(("<OMP_START>" if cur_is_omp else "<STMT_START>", cur_line))
        stmt_started = True
      tokens.extend(tokenize_fortran_statement(joined, cur_line, filename))
    cur_parts = []

  def flush() -> None:
    nonlocal cur_in_quote, cur_is_omp, expect_cont, stmt_started
    flush_partial_before_pp()
    if stmt_started:
      tokens.append(("<OMP_END>" if cur_is_omp else "<STMT_END>", cur_line))
    cur_in_quote = None
    cur_is_omp = False
    expect_cont = False
    stmt_started = False

  i = 0
  num_lines = len(raw_lines)
  while i < num_lines:
    line_no = i + 1
    line = raw_lines[i].rstrip("\r")
    stripped = line.strip()

    if not stripped:
      i += 1
      continue

    if stripped.startswith("#"):
      if expect_cont:
        flush_partial_before_pp()
      else:
        flush()
      m_pp = re.match(r"^#\s*(if|ifdef|ifndef|elif|else|endif)\b", stripped)
      if m_pp:
        kw = m_pp.group(1)
        if kw in ("if", "ifdef", "ifndef"):
          pp_cont_stack.append((expect_cont, cur_in_quote, cur_is_omp, stmt_started))
        elif kw in ("else", "elif") and pp_cont_stack:
          expect_cont, cur_in_quote, cur_is_omp, stmt_started = pp_cont_stack[-1]
        elif kw == "endif" and pp_cont_stack:
          pp_cont_stack.pop()
      pp_lines = [line]
      while pp_lines[-1].rstrip().endswith("\\") and i + 1 < num_lines:
        i += 1
        pp_lines.append(raw_lines[i].rstrip("\r"))
      tokens.extend(lex_cpp_tokens("\n".join(pp_lines) + "\n", filename))
      i += 1
      continue

    m_omp = re.match(r"^\s*!\$(omp\b)?(.*)$", line, re.IGNORECASE)
    if m_omp and (m_omp.group(1) is not None or m_omp.group(2).startswith(" ")):
      body_raw = m_omp.group(2)
      body_clean, next_q = strip_fortran_inline_comment_preserving_quote(
          body_raw, cur_in_quote if (expect_cont and cur_is_omp) else None
      )
      b_strip = body_clean.strip()
      if expect_cont and cur_is_omp:
        if b_strip.startswith("&"):
          body_clean = body_clean[body_clean.find("&") + 1 :]
      else:
        flush()
        cur_is_omp = True
        cur_line = line_no
        tag = "OMP " if m_omp.group(1) is not None else "OMP_COND "
        cur_parts.append(tag)

      r_trim = body_clean.rstrip()
      if r_trim.endswith("&"):
        cur_parts.append(r_trim[:-1] + " ")
        expect_cont = True
      else:
        cur_parts.append(body_clean)
        expect_cont = False
        flush()
      cur_in_quote = next_q
      i += 1
      continue

    if stripped.startswith("!"):
      i += 1
      continue

    code_clean, next_q = strip_fortran_inline_comment_preserving_quote(
        line, cur_in_quote if (expect_cont and not cur_is_omp) else None
    )
    if not code_clean.strip():
      i += 1
      continue

    if expect_cont and not cur_is_omp:
      l_trim = code_clean.lstrip()
      if l_trim.startswith("&"):
        amp_idx = code_clean.find("&")
        code_clean = code_clean[amp_idx + 1 :]
    else:
      flush()
      cur_line = line_no

    r_trim = code_clean.rstrip()
    if r_trim.endswith("&"):
      cur_parts.append(r_trim[:-1] if next_q is not None else r_trim[:-1] + " ")
      expect_cont = True
      cur_in_quote = next_q
    else:
      cur_parts.append(code_clean)
      cur_in_quote = next_q
      expect_cont = False
      flush()

    i += 1

  flush()
  return tokens


def lex_source_by_ext(source: str, rel_path: str) -> List[Tuple[str, int]]:
  ext = Path(rel_path).suffix
  if ext in CPP_EXTS:
    return lex_cpp_tokens(source, rel_path)
  if ext in FIXED_FORTRAN_EXTS:
    return lex_fixed_fortran_tokens(source, rel_path)
  if ext in FREE_FORTRAN_EXTS:
    return lex_free_fortran_tokens(source, rel_path)
  raise LexError(f"Unsupported file extension for comment-only verification: {rel_path}")


def compare_sources(
    before_text: str, after_text: str, rel_path: str
) -> Optional[str]:
  try:
    before_toks = lex_source_by_ext(before_text, rel_path)
    after_toks = lex_source_by_ext(after_text, rel_path)
  except LexError as exc:
    return f"LEX-ERROR: {exc}"

  n_min = min(len(before_toks), len(after_toks))
  for idx in range(n_min):
    if before_toks[idx][0] != after_toks[idx][0]:
      b_tok, b_ln = before_toks[idx]
      a_tok, a_ln = after_toks[idx]
      ctx_b = " ".join(t[0] for t in before_toks[max(0, idx - 3) : idx + 4])
      ctx_a = " ".join(t[0] for t in after_toks[max(0, idx - 3) : idx + 4])
      return (
          f"{rel_path}: token mismatch at token #{idx} "
          f"(before L{b_ln} '{b_tok}' vs after L{a_ln} '{a_tok}')\n"
          f"    before: {ctx_b}\n"
          f"    after : {ctx_a}"
      )

  if len(before_toks) != len(after_toks):
    extra_side = "after" if len(after_toks) > len(before_toks) else "before"
    tok, ln = (
        after_toks[n_min] if len(after_toks) > len(before_toks) else before_toks[n_min]
    )
    return (
        f"{rel_path}: token count mismatch (before={len(before_toks)}, "
        f"after={len(after_toks)}); first extra token in {extra_side} at L{ln}: '{tok}'"
    )
  return None


def git_read_blob(repo_root: Path, rev: str, rel_path: str) -> str:
  res = subprocess.run(
      ["git", "--no-optional-locks", "show", f"{rev}:{rel_path}"],
      cwd=repo_root,
      capture_output=True,
      text=True,
      check=True,
  )
  return res.stdout


def run_self_test() -> int:
  cpp_before = """#include <cmath>
#pragma omp parallel for schedule(static)
int Foo(int n) {
  int total = 1'000'000;
  const char *msg = "hello // not a comment /* neither */";
  for (int i = 0; i < n; ++i) {
    total += i;
  }
  return total;
}
"""
  cpp_after = """// File-level explanation
#include <cmath>
/* Multi-line routine documentation:
   Preserves OpenMP pragma and C++14 digit separators. */
#pragma omp parallel for schedule(static)
int Foo(int n) {
  int total = 1'000'000;  // C++14 digit separator literal
  const char *msg = "hello // not a comment /* neither */";
  // Step 1: accumulate arithmetic series
  for (int i = 0; i < n; ++i) {
    total += i; /* inline block comment */
  }
  return total;
}
"""
  assert compare_sources(cpp_before, cpp_after, "test.C") is None
  assert compare_sources(cpp_before, cpp_after.replace("+= i", "+= 2*i"), "test.C") is not None
  # Trailing backslash on '//' comment must fail (including with trailing whitespace)
  bad_slash = cpp_before.replace("int total", "// dangerous comment \\\n  int total")
  err = compare_sources(cpp_before, bad_slash, "test.C")
  assert err is not None and "LEX-ERROR" in err
  bad_slash_ws = cpp_before.replace("int total", "// dangerous comment \\   \t\n  int total")
  err_ws = compare_sources(cpp_before, bad_slash_ws, "test.C")
  assert err_ws is not None and "LEX-ERROR" in err_ws

  f77_before = """#include "fortran.def"
      subroutine step(a, n)
      implicit none
      integer(kind=4) n, i
      real(kind=8) a(n)
      character*16 s
      s = 'can''t ! strip'
!$omp parallel do private(i)
      do 10 i = 1, n
        a(i) = a(i)
     $       + 1.0d0
   10 continue
      return
      end
"""
  f77_after = """#include "fortran.def"
c     Routine header comment explaining step()
      subroutine step(a, n)
      implicit none
      integer(kind=4) n, i
      real(kind=8) a(n)  ! array in code units
      character*16 s
c     Verify embedded exclamation inside quoted Fortran string
      s = 'can''t ! strip'
!$omp parallel do private(i)
      do 10 i = 1, n
        a(i) = a(i)  ! first line before col-6 continuation
c       Comment line inserted directly between fixed-form continuation lines!
     $       + 1.0d0 ! inline comment on continuation
   10 continue
      return
      end
"""
  assert compare_sources(f77_before, f77_after, "step.F") is None
  # Altering OpenMP pragma must fail!
  assert (
      compare_sources(
          f77_before,
          f77_after.replace("!$omp parallel do private(i)", "!$omp parallel do"),
          "step.F",
      )
      is not None
  )

  f90_before = """subroutine adv(x, n)
  implicit none
  integer, intent(in) :: n
  real(8), intent(inout) :: x(n)
  !$omp parallel do &
  !$omp schedule(static)
  do concurrent (integer :: i = 1:n)
    x(i) = x(i) + &
           2.0d0
  end do
end subroutine adv
"""
  f90_after = """! Free-form routine header
subroutine adv(x, n)
  implicit none
  integer, intent(in) :: n
  real(8), intent(inout) :: x(n)
  ! Keep OpenMP continuation intact
  !$omp parallel do &
  !$omp schedule(static)
  do concurrent (integer :: i = 1:n)
    x(i) = x(i) + & ! comment after continuation ampersand
           ! comment line between free-form continued lines
           2.0d0
  end do
end subroutine adv
"""
  assert compare_sources(f90_before, f90_after, "adv.F90") is None

  # Verify scientific-notation pp-numbers lex as a single token (e.g. 1e-5)
  sci_toks = [t[0] for t in lex_cpp_tokens("double x = 1e-5 + 0x1p+4;", "sci.C")]
  assert "1e-5" in sci_toks and "0x1p+4" in sci_toks

  # Verify #ifdef inside continued fixed-form (.F) and free-form (.F90) statements
  # plus 2-char fixed-form conditional OpenMP sentinels (!$, c$) with col-6 continuation
  f77_pp_cont = """      subroutine pp_cont(a, b)
      real a, b
      a = b
#ifdef EXTRA_TERM
     &  + 2.0
#endif
!$    b = a
!$   &  + 1.0
      end
"""
  f77_pp_cont_commented = """      subroutine pp_cont(a, b)
      real a, b
c     Comment before pp-wrapped continuation
      a = b
#ifdef EXTRA_TERM
     &  + 2.0 ! inline comment
#endif
!$    b = a ! conditional OpenMP line
!$   &  + 1.0 ! conditional OpenMP continuation
      end
"""
  assert compare_sources(f77_pp_cont, f77_pp_cont_commented, "pp_cont.F") is None

  f90_pp_cont = """subroutine pp_free(a, b)
  real :: a, b
  a = b + &
#ifdef EXTRA_TERM
    & 2.0
#else
    & 3.0
#endif
end subroutine pp_free
"""
  f90_pp_cont_toks = [t[0] for t in lex_free_fortran_tokens(f90_pp_cont, "pp_free.F90")]
  assert "&" not in f90_pp_cont_toks
  print("SELF-TEST PASSED: verify_comment_only_diff.py")
  return 0


def main() -> int:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
      "--repo-root",
      default=str(Path(__file__).resolve().parents[1]),
      help="Repository root directory",
  )
  parser.add_argument(
      "--base",
      default="HEAD",
      help="Git base ref to compare against working tree (default: HEAD)",
  )
  parser.add_argument(
      "--head",
      default=None,
      help="Optional target git ref (compares --base..<head> instead of working tree)",
  )
  parser.add_argument(
      "--paths",
      nargs="*",
      help="Optional subset of relative paths to verify",
  )
  parser.add_argument(
      "--self-test",
      action="store_true",
      help="Run built-in lexer equivalence unit tests and exit",
  )
  args = parser.parse_args()

  if args.self_test:
    return run_self_test()

  repo_root = Path(args.repo_root).resolve()
  diff_cmd = ["git", "--no-optional-locks", "diff", "--name-status", args.base]
  if args.head:
    diff_cmd.append(args.head)
  if args.paths:
    diff_cmd.append("--")
    diff_cmd.extend(args.paths)

  res = subprocess.run(
      diff_cmd, cwd=repo_root, capture_output=True, text=True, check=True
  )

  entries = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
  if not entries:
    print("COMMENT-ONLY VERIFICATION PASSED (0 modified files).")
    return 0

  failures: List[str] = []
  checked = 0

  for entry in entries:
    parts = entry.split("\t")
    status = parts[0]
    rel_path = parts[-1]
    if status != "M":
      failures.append(
          f"{rel_path}: non-modification git status '{status}' is disallowed in comment-only diff"
      )
      continue
    if Path(rel_path).suffix not in ALL_SOURCE_EXTS:
      failures.append(
          f"{rel_path}: non-source file modified in comment-only diff"
      )
      continue

    before_src = git_read_blob(repo_root, args.base, rel_path)
    if args.head:
      after_src = git_read_blob(repo_root, args.head, rel_path)
    else:
      after_src = (repo_root / rel_path).read_text(encoding="utf-8", errors="replace")

    mismatch = compare_sources(before_src, after_src, rel_path)
    checked += 1
    if mismatch is not None:
      failures.append(mismatch)

  if failures:
    print(f"COMMENT-ONLY VERIFICATION FAILED ({len(failures)} error(s) across {checked} file(s)):")
    for msg in failures:
      print(f"  - {msg}")
    return 1

  print(
      f"COMMENT-ONLY VERIFICATION PASSED: {checked} modified file(s) have "
      "100% identical executable token streams."
  )
  return 0


if __name__ == "__main__":
  sys.exit(main())
