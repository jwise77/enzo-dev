#ifndef ENZO_DUMP_PATH_HELPERS_H_
#define ENZO_DUMP_PATH_HELPERS_H_

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "TopGridData.h"

int SysMkdir(const char *startdir, const char *directory);

#ifndef ENZO_DUMP_PATH_PURE_ONLY
class ExternalBoundary;
struct HierarchyEntry;
#ifdef TRANSFER
class ImplicitProblemABC;
#endif

int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime, int CheckpointDump, const char *dumpdir_override);

int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime = -1, int CheckpointDump = FALSE);
#endif  // ENZO_DUMP_PATH_PURE_ONLY

namespace enzo::io {

enum class DumpKind {
  kUnknown = 0,
  kExtra,
  kData,
  kTime,
  kRedshift,
  kRestart,
};

struct ResolvedDumpTarget {
  DumpKind kind = DumpKind::kUnknown;
  const char *dump_dir = NULL;
  const char *label = "DATA";
  bool always_log_mkdir = false;
};

inline bool SameOptionalStr(const char *a, const char *b) noexcept {
  if (a == NULL || b == NULL) {
    return a == b;
  }
  return std::strcmp(a, b) == 0;
}

inline char *EffectiveTimeDumpName(const TopGridData &meta) noexcept {
  return (meta.TimeDumpName != NULL) ? meta.TimeDumpName : meta.DataDumpName;
}

inline char *EffectiveTimeDumpDir(const TopGridData &meta) noexcept {
  return (meta.TimeDumpDir != NULL) ? meta.TimeDumpDir : meta.DataDumpDir;
}

inline bool HasDistinctTimeDump(const TopGridData &meta) noexcept {
  return !(SameOptionalStr(EffectiveTimeDumpName(meta), meta.DataDumpName) &&
           SameOptionalStr(EffectiveTimeDumpDir(meta), meta.DataDumpDir));
}

inline int NextTimeDumpNumber(TopGridData &meta) noexcept {
  return HasDistinctTimeDump(meta) ? meta.TimeDumpNumber++ : meta.DataDumpNumber++;
}

inline int CurrentTimeDumpNumber(const TopGridData &meta) noexcept {
  return HasDistinctTimeDump(meta) ? meta.TimeDumpNumber : meta.DataDumpNumber;
}

// Classifies a dump `basename` (or `dump_dir_override`) into a `DumpKind` and
// returns its target directory prefix, log label, and mkdir-logging policy.
// Prefers exact `basename` matches before falling back to longest substring.
inline ResolvedDumpTarget ResolveDumpTarget(const TopGridData &meta, const char *basename,
                                            const char *dump_dir_override = NULL) noexcept {
  if (dump_dir_override != NULL) {
    const bool is_time =
        HasDistinctTimeDump(meta) && SameOptionalStr(dump_dir_override, EffectiveTimeDumpDir(meta));
    return ResolvedDumpTarget{is_time ? DumpKind::kTime : DumpKind::kData, dump_dir_override,
                              is_time ? "TIME" : "DATA", false};
  }
  if (basename == NULL) {
    return ResolvedDumpTarget{};
  }

  struct Candidate {
    const char *name;
    ResolvedDumpTarget target;
  };
  const Candidate candidates[] = {
      {meta.ExtraDumpName, {DumpKind::kExtra, meta.ExtraDumpDir, "Extra", false}},
      {meta.TimeDumpName, {DumpKind::kTime, EffectiveTimeDumpDir(meta), "TIME", false}},
      {meta.DataDumpName, {DumpKind::kData, meta.DataDumpDir, "DATA", false}},
      {meta.RedshiftDumpName, {DumpKind::kRedshift, meta.RedshiftDumpDir, "REDSHIFT", true}},
      {meta.RestartDumpName, {DumpKind::kRestart, meta.RestartDumpDir, "RESTART", true}},
  };

  // Prefer exact basename match first so prefixes (e.g. "data" vs "data_time") never collide.
  for (const Candidate &cand : candidates) {
    if (cand.name != NULL && cand.name[0] != '\0' && std::strcmp(basename, cand.name) == 0) {
      return cand.target;
    }
  }

  // Fallback to longest substring match for legacy callers passing composite basenames.
  ResolvedDumpTarget best{};
  std::size_t best_len = 0;
  for (const Candidate &cand : candidates) {
    if (cand.name != NULL && cand.name[0] != '\0' && std::strstr(basename, cand.name) != NULL) {
      const std::size_t len = std::strlen(cand.name);
      if (len > best_len) {
        best = cand.target;
        best_len = len;
      }
    }
  }
  return best;
}

// Formats the output subdirectory `dumpdirname` and full dump file path `name`
// (applying `LocalDir`/`GlobalDir`, optional per-rank `/mpi<pid>`, and zero-
// padded dump `id`) from `meta` and `ResolveDumpTarget`.
inline ResolvedDumpTarget FormatDumpPaths(const TopGridData &meta, const char *basename,
                                          int filenumber, const char *id, const char *pid,
                                          bool use_node_local, const char *dump_dir_override,
                                          char (&dumpdirname)[MAX_LINE_LENGTH],
                                          char (&name)[MAX_LINE_LENGTH], std::FILE *log_stream,
                                          bool debug_enabled) {
  dumpdirname[0] = '\0';
  name[0] = '\0';

  const ResolvedDumpTarget target = ResolveDumpTarget(meta, basename, dump_dir_override);
  if (target.kind != DumpKind::kUnknown && basename != NULL) {
    // Build directory and file paths via LocalDir (with optional /mpi<pid>) or GlobalDir.
    if (target.dump_dir != NULL) {
      if (meta.LocalDir != NULL) {
        enzo::copy_str(dumpdirname, meta.LocalDir);
        enzo::append_str(dumpdirname, "/");
        enzo::append_str(dumpdirname, target.dump_dir);
        enzo::append_str(dumpdirname, id);
        if (use_node_local && pid != NULL && pid[0] != '\0') {
          enzo::append_str(dumpdirname, "/mpi");
          enzo::append_str(dumpdirname, pid);
        }
        enzo::copy_str(name, dumpdirname);
        enzo::append_str(name, "/");
        enzo::append_str(name, basename);
      } else if (meta.GlobalDir != NULL) {
        enzo::copy_str(dumpdirname, meta.GlobalDir);
        enzo::append_str(dumpdirname, "/");
        enzo::append_str(dumpdirname, target.dump_dir);
        enzo::append_str(dumpdirname, id);
        enzo::copy_str(name, dumpdirname);
        enzo::append_str(name, "/");
        enzo::append_str(name, basename);
      } else {
        enzo::copy_str(name, basename);
      }
    } else {
      enzo::copy_str(name, basename);
    }

    // Log resolved output path if debugging or always_log_mkdir is enabled.
    if (log_stream != NULL && (debug_enabled || target.always_log_mkdir)) {
      if (debug_enabled || log_stream == stderr) {
        enzo::print(log_stream, "{} dump: {}\n", target.label, name);
      }
    }
  } else if (basename != NULL) {
    enzo::copy_str(name, basename);
  }

  if (filenumber >= 0) {
    enzo::append_str(name, id);
  }
  return target;
}

// Creates `dumpdirname` on disk when `target` specifies a subdirectory, using
// `SysMkdir` (`use_syscall == true`) or `mkdir -p`, and logs on debug/mkdir flags.
inline void CreateDumpDirectory(const ResolvedDumpTarget &target, const char *dumpdirname,
                                bool use_syscall, std::FILE *log_stream, bool debug_enabled) {
  if (target.kind == DumpKind::kUnknown || target.dump_dir == NULL || dumpdirname == NULL ||
      dumpdirname[0] == '\0') {
    return;
  }
  const bool should_log = (log_stream != NULL) && (debug_enabled || target.always_log_mkdir);
  if (use_syscall) {
    const int unixresult = SysMkdir("", dumpdirname);
    if (should_log) {
      enzo::print(log_stream, "{} dump: dumpdirname=({}) == unixresult={}\n", target.label,
                  dumpdirname, unixresult);
    }
  } else {
    char unixcommand[MAX_LINE_LENGTH];
    enzo::format_to_buf(unixcommand, "mkdir -p {}", dumpdirname);
    const int unixresult = std::system(unixcommand);
    if (should_log) {
      enzo::print(log_stream, "{} dump: {} == {}\n", target.label, unixcommand, unixresult);
    }
  }
}

// Returns true if `s` is non-null and begins with at least `min_digits` ASCII digits.
inline bool StartsWithDigits(const char *s, int min_digits = 1) noexcept {
  if (s == NULL) {
    return false;
  }
  int count = 0;
  while (s[count] != '\0' && std::isdigit(static_cast<unsigned char>(s[count]))) {
    ++count;
  }
  return count >= min_digits;
}

// Parse an existing parameter-file path (e.g., "DD0005/data0005", "TT0005/time0005",
// "TT0005/data0005", or "data0005") for CLI post-processing options (-c, -d, -p, -m, -a).
inline bool ParseExistingDumpParameterPath(const char *parameter_file, const TopGridData &meta,
                                           char (&dump_name_out)[MAX_LINE_LENGTH],
                                           int &dump_number_out,
                                           const char *&dump_dir_out) noexcept {
  dump_name_out[0] = '\0';
  dump_number_out = 0;
  dump_dir_out = NULL;
  if (parameter_file == NULL || parameter_file[0] == '\0') {
    return false;
  }

  // Split parameter_file into parent_dir (immediate parent) and file_part.
  const char *slash = std::strrchr(parameter_file, '/');
  const char *file_part = (slash != NULL) ? (slash + 1) : parameter_file;

  char parent_dir[MAX_LINE_LENGTH] = "";
  if (slash != NULL && slash > parameter_file) {
    const char *dir_start = slash;
    while (dir_start > parameter_file && *(dir_start - 1) != '/') {
      --dir_start;
    }
    const std::size_t dir_len = static_cast<std::size_t>(slash - dir_start);
    if (dir_len < MAX_LINE_LENGTH) {
      std::memcpy(parent_dir, dir_start, dir_len);
      parent_dir[dir_len] = '\0';
    }
  }

  // Match file_part (and parent_dir when present) against dump prefixes, longest first.
  struct PrefixEntry {
    const char *name;
    const char *dir;
  };
  const PrefixEntry entries[] = {
      {meta.TimeDumpName, EffectiveTimeDumpDir(meta)},
      {EffectiveTimeDumpName(meta), meta.TimeDumpDir},
      {meta.DataDumpName, meta.DataDumpDir},
      {meta.RestartDumpName, meta.RestartDumpDir},
      {meta.RedshiftDumpName, meta.RedshiftDumpDir},
      {meta.ExtraDumpName, meta.ExtraDumpDir},
  };

  const PrefixEntry *matched = NULL;
  std::size_t matched_name_len = 0;
  bool matched_dir_too = false;

  for (const PrefixEntry &e : entries) {
    if (e.name == NULL || e.name[0] == '\0') {
      continue;
    }
    const std::size_t nlen = std::strlen(e.name);
    if (std::strncmp(file_part, e.name, nlen) != 0) {
      continue;
    }
    bool dir_ok = false;
    if (parent_dir[0] != '\0' && e.dir != NULL && e.dir[0] != '\0') {
      const std::size_t dlen = std::strlen(e.dir);
      dir_ok = (std::strncmp(parent_dir, e.dir, dlen) == 0 && StartsWithDigits(parent_dir + dlen));
    }
    if (matched == NULL || (dir_ok && !matched_dir_too) ||
        (dir_ok == matched_dir_too && nlen > matched_name_len)) {
      matched = &e;
      matched_name_len = nlen;
      matched_dir_too = dir_ok;
    }
  }

  // Fallback to substring search for unusual paths.
  if (matched == NULL) {
    for (const PrefixEntry &e : entries) {
      if (e.name != NULL && e.name[0] != '\0' && std::strstr(parameter_file, e.name) != NULL) {
        const std::size_t nlen = std::strlen(e.name);
        if (nlen > matched_name_len) {
          matched = &e;
          matched_name_len = nlen;
        }
      }
    }
  }

  if (matched == NULL) {
    return false;
  }

  enzo::copy_str(dump_name_out, matched->name);
  dump_dir_out = matched->dir;

  // Extract the numeric dump index following the matched file or parent prefix.
  const char *num_ptr = NULL;
  if (std::strncmp(file_part, matched->name, matched_name_len) == 0 &&
      StartsWithDigits(file_part + matched_name_len)) {
    num_ptr = file_part + matched_name_len;
  } else if (parent_dir[0] != '\0' && matched->dir != NULL &&
             std::strncmp(parent_dir, matched->dir, std::strlen(matched->dir)) == 0 &&
             StartsWithDigits(parent_dir + std::strlen(matched->dir))) {
    num_ptr = parent_dir + std::strlen(matched->dir);
  } else if (std::strlen(parameter_file) >= 6) {
    num_ptr = parameter_file + 2;
  }

  if (num_ptr != NULL) {
    char num_buf[16] = "";
    std::size_t k = 0;
    while (k + 1 < sizeof(num_buf) && std::isdigit(static_cast<unsigned char>(num_ptr[k]))) {
      num_buf[k] = num_ptr[k];
      ++k;
    }
    num_buf[k] = '\0';
    dump_number_out = (k > 0) ? std::atoi(num_buf) : 0;
  }
  return true;
}

inline bool HasSavedDatasetBoundaryFile(const TopGridData &meta) noexcept {
  return meta.BoundaryConditionName != NULL && meta.BoundaryConditionName[0] != '\0';
}

inline const char *SavedDatasetRequiredMessage() noexcept {
  return "BoundaryConditionName is unset: input is an initial parameter file rather than a "
         "saved Enzo output/restart dataset (e.g., DD0000/data0000). Options such as -r, -i, "
         "-g, -C, -D, -M, -F, -p, -P, -x, and -o require an existing output dataset.";
}

}  // namespace enzo::io

#endif  // ENZO_DUMP_PATH_HELPERS_H_
