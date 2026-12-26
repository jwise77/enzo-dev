#!/usr/bin/env python3
"""PreToolUse hook enforcing isolated git worktree usage in primary checkouts."""

import json
import os
from pathlib import Path
import shlex
import sys
from typing import List, Optional, Tuple


DEFAULT_BRANCHES = {"enzo4", "main", "master"}
ALLOWED_MAIN_REL_DIRS = {"reports", ".agents"}
DENIED_MAIN_GIT_SUBCMDS = {"commit", "rebase", "cherry-pick", "am", "apply", "stash"}
BUILD_TOOL_NAMES = {"cmake", "make", "ninja", "ctest"}


def emit(decision: str, reason: Optional[str] = None) -> None:
  """Writes a protojson PreToolUse decision to stdout and exits 0."""
  out = {"decision": decision}
  if reason:
    out["reason"] = reason
  sys.stdout.write(json.dumps(out) + "\n")
  sys.stdout.flush()


def find_git_root(raw_path: str) -> Tuple[Optional[Path], Optional[str]]:
  """Walks upward from raw_path to detect a main repo (.git dir) or worktree (.git file)."""
  if not raw_path:
    return None, None
  cur = Path(os.path.abspath(os.path.expanduser(raw_path)))
  for anc in (cur, *cur.parents):
    marker = anc / ".git"
    if marker.is_file():
      return anc, "worktree"
    if marker.is_dir():
      return anc, "main"
  return None, None


def is_protected_main_repo(git_root: Optional[Path]) -> bool:
  """Returns True if git_root is configured for .worktrees/ isolation."""
  if git_root is None:
    return False
  if (git_root / ".worktrees").is_dir():
    return True
  if (git_root / ".agents" / "hooks" / "enforce_worktree.py").is_file():
    return True
  gitignore = git_root / ".gitignore"
  if gitignore.is_file():
    try:
      return ".worktrees" in gitignore.read_text(encoding="utf-8", errors="ignore")
    except OSError:
      return False
  return False


def is_tmp_path(abs_path: str) -> bool:
  """Returns True if abs_path is /tmp or strictly inside /tmp/."""
  return abs_path == "/tmp" or abs_path.startswith("/tmp/")


def resolve_against(base: str, path_arg: str) -> str:
  """Resolves path_arg relative to base without requiring existence."""
  return os.path.abspath(os.path.join(base, os.path.expanduser(path_arg)))


def split_shell_segments(cmd: str) -> List[str]:
  """Splits a shell command line on ;, &&, ||, and newlines while respecting quotes."""
  segments: List[str] = []
  buf: List[str] = []
  quote: Optional[str] = None
  i = 0
  n = len(cmd)
  while i < n:
    ch = cmd[i]
    if quote == "'":
      buf.append(ch)
      if ch == "'":
        quote = None
      i += 1
      continue
    if quote == '"':
      buf.append(ch)
      if ch == "\\" and i + 1 < n:
        buf.append(cmd[i + 1])
        i += 2
        continue
      if ch == '"':
        quote = None
      i += 1
      continue
    if ch == "\\" and i + 1 < n:
      buf.append(ch)
      buf.append(cmd[i + 1])
      i += 2
      continue
    if ch in ("'", '"'):
      quote = ch
      buf.append(ch)
      i += 1
      continue
    if ch in (";", "\n"):
      seg = "".join(buf).strip()
      if seg:
        segments.append(seg)
      buf = []
      i += 1
      continue
    if cmd[i : i + 2] in ("&&", "||"):
      seg = "".join(buf).strip()
      if seg:
        segments.append(seg)
      buf = []
      i += 2
      continue
    buf.append(ch)
    i += 1
  tail = "".join(buf).strip()
  if tail:
    segments.append(tail)
  return segments


def strip_env_prefix(tokens: List[str]) -> List[str]:
  """Strips leading VAR=VAL assignments and `env` wrappers from a command token list."""
  idx = 0
  n = len(tokens)
  while idx < n:
    tok = tokens[idx]
    if tok == "env":
      idx += 1
      while idx < n:
        et = tokens[idx]
        if et in ("-u", "-C", "-S"):
          idx += 2
          continue
        if et.startswith("-") or ("=" in et and not et.startswith("=")):
          idx += 1
          continue
        break
      continue
    if "=" in tok and not tok.startswith("=") and "/" not in tok.split("=", 1)[0]:
      idx += 1
      continue
    break
  return tokens[idx:]


def check_file_tool(tool_name: str, args: dict) -> Optional[str]:
  """Returns a denial reason for edit_file/write_file on a protected main checkout."""
  raw_path = args.get("Path") or ""
  if not raw_path:
    return None
  target = Path(os.path.abspath(os.path.expanduser(raw_path)))
  git_root, kind = find_git_root(str(target))
  if kind != "main" or not is_protected_main_repo(git_root):
    return None
  try:
    rel = target.relative_to(git_root)
  except ValueError:
    return None
  if not rel.parts:
    return None
  if rel.parts[0] in ALLOWED_MAIN_REL_DIRS:
    return None
  if rel.parts[0] == ".worktrees":
    return (
        f"Blocked {tool_name} on '{target}': worktree directory does not exist yet "
        "(no .git file found). Run 'git worktree add -b <branch> .worktrees/<slug> "
        "origin/<default>' (or check out an existing branch into it) first."
    )
  return (
      f"Blocked {tool_name} on primary checkout file '{target}'. Create or reuse an "
      f"isolated git worktree under '{git_root}/.worktrees/<branch-slug>' and edit "
      f"'{git_root}/.worktrees/<branch-slug>/{rel}' instead. "
      "(Set AGY_ALLOW_MAIN_WORKTREE=1 only if the user explicitly asked to edit the main checkout.)"
  )


def check_git_segment(tokens: List[str], effective_cwd: str, git_root: Path) -> Optional[str]:
  """Validates a git command executed when cwd resolves inside a protected main checkout."""
  idx = 1
  n = len(tokens)
  target_cwd = effective_cwd
  while idx < n:
    tok = tokens[idx]
    if tok == "--no-optional-locks":
      idx += 1
      continue
    if tok == "-C" and idx + 1 < n:
      target_cwd = resolve_against(effective_cwd, tokens[idx + 1])
      idx += 2
      continue
    if tok.startswith("-C") and len(tok) > 2:
      target_cwd = resolve_against(effective_cwd, tok[2:])
      idx += 1
      continue
    if tok in ("-c", "--git-dir", "--work-tree", "--namespace") and idx + 1 < n:
      idx += 2
      continue
    if tok.startswith("-"):
      idx += 1
      continue
    break

  target_root, target_kind = find_git_root(target_cwd)
  if target_kind == "worktree" or not is_protected_main_repo(target_root):
    return None
  if idx >= n:
    return None

  subcmd = tokens[idx]
  rest = tokens[idx + 1 :]

  if subcmd in DENIED_MAIN_GIT_SUBCMDS:
    return (
        f"Blocked 'git {subcmd}' in primary checkout '{target_root}'. "
        "Run commits, rebases, cherry-picks, patches, and stashes inside an isolated "
        f"worktree under '{target_root}/.worktrees/<branch-slug>'."
    )

  if subcmd == "merge":
    if "--ff-only" in rest or "--abort" in rest:
      return None
    return (
        f"Blocked 'git merge' in primary checkout '{target_root}'. Only '--ff-only' or "
        "'--abort' is permitted in the primary checkout; perform merges inside "
        f"'{target_root}/.worktrees/<branch-slug>'."
    )

  if subcmd == "restore":
    has_source = any(
        t in ("--source", "-s") or t.startswith("--source=") or (t.startswith("-s") and len(t) > 2)
        for t in rest
    )
    if has_source:
      return (
          f"Blocked 'git restore --source' in primary checkout '{target_root}'. "
          "Cross-branch file restores belong in an isolated worktree under "
          f"'{target_root}/.worktrees/<branch-slug>'."
      )
    return None

  if subcmd in ("switch", "checkout"):
    if "--" in rest:
      dd = rest.index("--")
      before_dd = rest[:dd]
      has_dd = True
    else:
      before_dd = rest
      has_dd = False

    create_flags = {"-b", "-B", "-c", "-C", "--orphan", "--create", "--force-create"}
    if any(
        t in create_flags
        or t.startswith("--create=")
        or t.startswith("--force-create=")
        for t in before_dd
    ):
      return (
          f"Blocked 'git {subcmd}' creating a branch in primary checkout '{target_root}'. "
          "Use 'git worktree add -b <branch> .worktrees/<slug> origin/<default>' instead."
      )

    value_opts = {"-t", "--track", "-m", "--conflict", "--recurse-submodules", "--orphan"}
    positional: List[str] = []
    j = 0
    while j < len(before_dd):
      t = before_dd[j]
      if t in value_opts:
        j += 2
        continue
      if t.startswith("-"):
        j += 1
        continue
      positional.append(t)
      j += 1

    if has_dd and not positional:
      return None
    if not positional:
      return None
    if positional[0] in DEFAULT_BRANCHES:
      return None
    return (
        f"Blocked 'git {subcmd} {positional[0]}' in primary checkout '{target_root}'. "
        "Keep the primary checkout parked on its default branch (enzo4/main/master) and use "
        f"'git worktree add .worktrees/<slug> {positional[0]}' instead."
    )

  return None


def check_cmake_segment(tokens: List[str], effective_cwd: str, git_root: Path) -> Optional[str]:
  """Blocks cmake configure/build targeting a protected primary checkout."""
  build_dir: Optional[str] = None
  i = 1
  n = len(tokens)
  while i < n:
    t = tokens[i]
    if t in ("-B", "--build") and i + 1 < n:
      build_dir = tokens[i + 1]
      i += 2
      continue
    if t.startswith("-B") and len(t) > 2:
      build_dir = t[2:]
      i += 1
      continue
    if t.startswith("--build="):
      build_dir = t.split("=", 1)[1]
      i += 1
      continue
    i += 1

  if build_dir is None:
    return None
  bdir_abs = resolve_against(effective_cwd, build_dir)
  if is_tmp_path(bdir_abs):
    return None
  if find_git_root(bdir_abs)[1] == "worktree":
    return None
  return (
      f"Blocked 'cmake' targeting primary checkout build directory '{bdir_abs}'. "
      f"Run builds inside an isolated worktree under '{git_root}/.worktrees/<branch-slug>' "
      "or in '/tmp/'."
  )


def check_make_ninja_segment(
    cmd_name: str, tokens: List[str], effective_cwd: str, git_root: Path
) -> Optional[str]:
  """Blocks make/ninja builds targeting a protected primary checkout."""
  rest = tokens[1:]
  if any(t in ("--version", "-v", "--help", "-h") for t in rest):
    return None
  mdir: Optional[str] = None
  i = 0
  n = len(rest)
  while i < n:
    t = rest[i]
    if t == "-C" and i + 1 < n:
      mdir = rest[i + 1]
      i += 2
      continue
    if t.startswith("-C") and len(t) > 2:
      mdir = t[2:]
      i += 1
      continue
    i += 1
  if mdir is not None:
    mdir_abs = resolve_against(effective_cwd, mdir)
    if is_tmp_path(mdir_abs) or find_git_root(mdir_abs)[1] == "worktree":
      return None
  return (
      f"Blocked '{cmd_name}' in primary checkout '{git_root}'. "
      f"Run builds inside an isolated worktree under '{git_root}/.worktrees/<branch-slug>'."
  )


def check_docker_segment(tokens: List[str], effective_cwd: str) -> Optional[str]:
  """Blocks docker run builds whose -w/--workdir points at a protected main checkout."""
  if len(tokens) < 2 or tokens[1] != "run":
    return None
  rest = tokens[2:]
  workdir: Optional[str] = None
  i = 0
  n = len(rest)
  while i < n:
    t = rest[i]
    if t in ("-w", "--workdir") and i + 1 < n:
      workdir = rest[i + 1]
      i += 2
      continue
    if t.startswith("--workdir="):
      workdir = t.split("=", 1)[1]
      i += 1
      continue
    if t.startswith("-w") and len(t) > 2:
      workdir = t[2:]
      i += 1
      continue
    i += 1
  if workdir is None:
    return None
  wdir_abs = resolve_against(effective_cwd, workdir)
  wroot, wkind = find_git_root(wdir_abs)
  if wkind != "main" or not is_protected_main_repo(wroot):
    return None
  if any(os.path.basename(t) in BUILD_TOOL_NAMES for t in rest):
    return (
        f"Blocked 'docker run' build/test targeting primary checkout '{wroot}'. "
        f"Pass '-w {wroot}/.worktrees/<branch-slug>' instead."
    )
  return None


def check_inplace_edit_segment(
    cmd_name: str, tokens: List[str], git_root: Path
) -> Optional[str]:
  """Blocks in-place sed/perl edits that do not target .worktrees/, reports/, or /tmp/."""
  rest = tokens[1:]
  if cmd_name == "sed":
    is_inplace = any(
        t == "--in-place"
        or t.startswith("--in-place=")
        or (t.startswith("-") and not t.startswith("--") and "i" in t[1:])
        for t in rest
    )
  else:
    is_inplace = any(
        t.startswith("-") and not t.startswith("--") and "i" in t[1:]
        for t in rest
    )
  if not is_inplace:
    return None
  if any(
      ".worktrees/" in t or t.startswith("reports/") or "/reports/" in t or t.startswith("/tmp/")
      for t in rest
  ):
    return None
  return (
      f"Blocked in-place '{cmd_name} -i' in primary checkout '{git_root}'. "
      f"Apply edits inside an isolated worktree under '{git_root}/.worktrees/<branch-slug>'."
  )


def check_run_command(args: dict, payload_cwd: str) -> Optional[str]:
  """Checks each segment of a shell command line for main-checkout violations."""
  cmd = args.get("CommandLine") or ""
  if not cmd:
    return None
  effective_cwd = payload_cwd or os.getcwd()
  for seg in split_shell_segments(cmd):
    try:
      raw_tokens = shlex.split(seg)
    except ValueError:
      raw_tokens = seg.split()
    tokens = strip_env_prefix(raw_tokens)
    if not tokens:
      continue
    cmd_name = os.path.basename(tokens[0])
    if cmd_name == "cd":
      if len(tokens) > 1:
        effective_cwd = resolve_against(effective_cwd, tokens[1])
      continue

    git_root, kind = find_git_root(effective_cwd)
    if kind != "main" or not is_protected_main_repo(git_root):
      continue

    reason: Optional[str] = None
    if cmd_name == "git":
      reason = check_git_segment(tokens, effective_cwd, git_root)
    elif cmd_name == "cmake":
      reason = check_cmake_segment(tokens, effective_cwd, git_root)
    elif cmd_name in ("make", "ninja"):
      reason = check_make_ninja_segment(cmd_name, tokens, effective_cwd, git_root)
    elif cmd_name == "docker":
      reason = check_docker_segment(tokens, effective_cwd)
    elif cmd_name in ("sed", "perl"):
      reason = check_inplace_edit_segment(cmd_name, tokens, git_root)

    if reason:
      return reason
  return None


def main() -> None:
  """Reads PreToolUse JSON payload from stdin and writes allow/deny JSON to stdout."""
  try:
    if os.environ.get("AGY_ALLOW_MAIN_WORKTREE") == "1":
      emit("allow")
      return
    raw = sys.stdin.read()
    if not raw.strip():
      emit("allow")
      return
    payload = json.loads(raw)
    tool_call = payload.get("toolCall") or {}
    tool_name = tool_call.get("name") or ""
    args = tool_call.get("args") or {}
    payload_cwd = payload.get("cwd") or ""

    reason: Optional[str] = None
    if tool_name in ("edit_file", "write_file"):
      reason = check_file_tool(tool_name, args)
    elif tool_name == "run_command":
      reason = check_run_command(args, payload_cwd)

    if reason:
      emit("deny", reason)
    else:
      emit("allow")
  except Exception:
    emit("allow")


if __name__ == "__main__":
  main()
