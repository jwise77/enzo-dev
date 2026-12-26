/***********************************************************************
/
/  RANK-0 EXTERNAL TABLE READER & MPI BROADCAST UTILITIES
/
/  PURPOSE:
/    Eliminates N-rank parallel filesystem storms by reading external
/    ASCII/HDF5 lookup tables on rank 0 only and broadcasting metadata,
/    status codes, contiguous arrays, or full text buffers via MPI_Bcast
/    using enzo::mpi_type<T>(). Compiles cleanly with USE_MPI on or off.
/
************************************************************************/

#ifndef ENZO_ENZO_TABLE_BROADCAST_H_
#define ENZO_ENZO_TABLE_BROADCAST_H_

#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "EnzoTraits.h"

#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

namespace enzo {

// Returns true if USE_MPI is enabled and MPI_COMM_WORLD is initialized and
// not yet finalized; safe to call before MPI_Init or after MPI_Finalize.
inline bool mpi_active() noexcept {
#ifdef USE_MPI
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  return (initialized != 0) && (finalized == 0);
#else
  return false;
#endif
}

// Returns the caller's rank in MPI_COMM_WORLD, or 0 when MPI is inactive or
// disabled.
inline int mpi_rank() noexcept {
#ifdef USE_MPI
  if (mpi_active()) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
  }
#endif
  return 0;
}

// Returns the communicator size of MPI_COMM_WORLD, or 1 when MPI is inactive
// or disabled.
inline int mpi_size() noexcept {
#ifdef USE_MPI
  if (mpi_active()) {
    int size = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    return size;
  }
#endif
  return 1;
}

inline bool is_mpi_root(int root = 0) noexcept {
  return mpi_rank() == root;
}

#ifdef USE_MPI
// Collective broadcast of count elements of T from root over MPI_COMM_WORLD.
// Chunks transfers at INT_MAX / 2 elements to avoid 32-bit MPI_Bcast count
// overflow; no-op when mpi_size() <= 1.
template <typename T>
inline void bcast_array(T *ptr, std::size_t count, int root = 0) {
  if (count == 0 || mpi_size() <= 1) {
    return;
  }
  constexpr std::size_t kMaxChunk = static_cast<std::size_t>(std::numeric_limits<int>::max() / 2);
  MPI_Datatype dtype = enzo::mpi_type<T>();
  std::size_t offset = 0;
  while (offset < count) {
    const std::size_t remain = count - offset;
    const std::size_t chunk = (remain < kMaxChunk) ? remain : kMaxChunk;
    MPI_Bcast(static_cast<void *>(ptr + offset), static_cast<int>(chunk), dtype, root,
              MPI_COMM_WORLD);
    offset += chunk;
  }
}
#else
template <typename T>
inline void bcast_array(T *, std::size_t, int = 0) noexcept {}
#endif

// Collective broadcast of a scalar T from root over MPI_COMM_WORLD. Marshals
// bool through a 1-byte unsigned char because MPI_CXX_BOOL is not guaranteed
// portable across enzo::mpi_type<T>().
template <typename T>
inline void bcast_value(T &val, int root = 0) {
  if constexpr (std::is_same_v<std::remove_cv_t<T>, bool>) {
    unsigned char flag = val ? 1 : 0;
    bcast_array(&flag, 1, root);
    val = (flag != 0);
  } else {
    bcast_array(&val, 1, root);
  }
}

// Collective broadcast of a heap-allocated T[count] buffer from root. Non-root
// ranks allocate new T[count] (or nullptr when count == 0); callers own ptr
// and must free with delete[].
template <typename T>
inline void bcast_alloc_array(T *&ptr, std::size_t count, int root = 0) {
  if (!is_mpi_root(root)) {
    ptr = (count > 0) ? new T[count] : nullptr;
  }
  if (count > 0) {
    bcast_array(ptr, count, root);
  }
}

// Collective broadcast of std::vector<T> from root; transfers the 64-bit
// element count first, resizes non-root vectors, and broadcasts contiguous data.
template <typename T>
inline void bcast_vector(std::vector<T> &vec, int root = 0) {
  std::uint64_t sz = static_cast<std::uint64_t>(vec.size());
  bcast_value(sz, root);
  if (!is_mpi_root(root)) {
    vec.resize(static_cast<std::size_t>(sz));
  }
  if (sz > 0) {
    bcast_array(vec.data(), static_cast<std::size_t>(sz), root);
  }
}

// Collective broadcast of std::string from root; transfers the 64-bit byte
// count first, resizes non-root strings, and broadcasts character storage.
inline void bcast_string(std::string &str, int root = 0) {
  std::uint64_t sz = static_cast<std::uint64_t>(str.size());
  bcast_value(sz, root);
  if (!is_mpi_root(root)) {
    str.resize(static_cast<std::size_t>(sz));
  }
  if (sz > 0) {
    bcast_array(str.data(), static_cast<std::size_t>(sz), root);
  }
}

// Checks whether path is readable on root only and broadcasts the boolean
// result to all MPI_COMM_WORLD ranks so non-root ranks avoid stat/open calls.
inline bool file_exists_rank0_bcast(const char *path, int root = 0) {
  bool exists = false;
  if (is_mpi_root(root) && path != nullptr) {
    std::FILE *fp = std::fopen(path, "r");
    if (fp != nullptr) {
      exists = true;
      std::fclose(fp);
    }
  }
  bcast_value(exists, root);
  return exists;
}

// Reads an entire local text file at path into contents in 64 KiB chunks
// without MPI communication. Clears contents and returns false on null path,
// open failure, or stream read error.
inline bool read_text_file_local(const char *path, std::string &contents) {
  contents.clear();
  if (path == nullptr) {
    return false;
  }
  std::FILE *fp = std::fopen(path, "r");
  if (fp == nullptr) {
    return false;
  }
  char chunk[65536];
  for (;;) {
    const std::size_t nread = std::fread(chunk, 1, sizeof(chunk), fp);
    if (nread > 0) {
      contents.append(chunk, nread);
    }
    if (nread < sizeof(chunk)) {
      break;
    }
  }
  const bool had_error = (std::ferror(fp) != 0);
  std::fclose(fp);
  if (had_error) {
    contents.clear();
    return false;
  }
  return true;
}

// Collective text-file loader: reads path on root via read_text_file_local,
// broadcasts the success flag, and broadcasts contents to all MPI_COMM_WORLD
// ranks (clearing contents on all ranks if root fails to read).
inline bool read_text_file_rank0_bcast(const char *path, std::string &contents, int root = 0) {
  contents.clear();
  std::int32_t ok = 0;
  if (is_mpi_root(root)) {
    ok = read_text_file_local(path, contents) ? 1 : 0;
  }
  bcast_value(ok, root);
  if (ok == 0) {
    contents.clear();
    return false;
  }
  bcast_string(contents, root);
  return true;
}

// In-memory line and whitespace-token cursor mirroring fgets / fscan_values /
// fscan_param_line so ASCII table parsers operate on broadcast buffers with
// zero non-root filesystem calls.
class MemoryLineReader {
 public:
  explicit MemoryLineReader(std::string_view text) noexcept : text_(text) {}

  void rewind() noexcept { pos_ = 0; }
  bool eof() const noexcept { return pos_ >= text_.size(); }

  // Copies the next line (up to buf_size - 1 chars, retaining any trailing
  // '\n') from text_ into NUL-terminated buf and advances pos_. Returns false
  // when buf is null/empty or the cursor is already at EOF.
  bool getline(char *buf, std::size_t buf_size) noexcept {
    if (buf == nullptr || buf_size == 0) {
      return false;
    }
    if (pos_ >= text_.size()) {
      buf[0] = '\0';
      return false;
    }
    std::size_t written = 0;
    const std::size_t limit = buf_size - 1;
    while (pos_ < text_.size() && written < limit) {
      const char c = text_[pos_++];
      buf[written++] = c;
      if (c == '\n') {
        break;
      }
    }
    buf[written] = '\0';
    return true;
  }

  // Advances pos_ past consecutive lines whose first character matches
  // comment_char (default '#').
  void skip_comment_lines(char comment_char = '#') noexcept {
    while (pos_ < text_.size() && text_[pos_] == comment_char) {
      const std::size_t nl = text_.find('\n', pos_);
      if (nl == std::string_view::npos) {
        pos_ = text_.size();
        break;
      }
      pos_ = nl + 1;
    }
  }

  // Parses whitespace-delimited tokens sequentially into args... via
  // enzo::detail::parse_one_arg, mirroring fscanf. Returns the count of parsed
  // fields and stops at the first malformed or missing token.
  template <typename... Args>
  int scan_tokens(Args &...args) {
    int parsed = 0;
    bool ok = true;
    std::string tok;
    auto parse_next = [&](auto &out) -> bool {
      if (!read_token(tok)) {
        return false;
      }
      const char *p = tok.c_str();
      return enzo::detail::parse_one_arg(p, out);
    };
    ((ok = ok && parse_next(args), parsed += ok ? 1 : 0), ...);
    return parsed;
  }

  // Scans non-blank lines from pos_ for "<name> = <args...>" via
  // enzo::read_param_multi. Advances pos_ past the matched line on success, or
  // rewinds pos_ to its entry position if the parameter is not found.
  template <typename... Args>
  int scan_param_line(std::string_view name, Args &...args) {
    const std::size_t saved_pos = pos_;
    char line[4096];
    while (getline(line, sizeof(line))) {
      const char *p = enzo::detail::skip_ws(line);
      if (*p == '\n' || *p == '\r' || *p == '\0') {
        continue;
      }
      const int res = enzo::read_param_multi(line, name, args...);
      if (res == 0) {
        pos_ = saved_pos;
      }
      return res;
    }
    pos_ = saved_pos;
    return 0;
  }

 private:
  // Extracts the next whitespace-delimited token from text_ into tok and
  // advances pos_; returns false if only trailing whitespace remains before EOF.
  bool read_token(std::string &tok) {
    tok.clear();
    while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_])) != 0) {
      ++pos_;
    }
    if (pos_ >= text_.size()) {
      return false;
    }
    const std::size_t start = pos_;
    while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_])) == 0) {
      ++pos_;
    }
    tok.assign(text_.data() + start, pos_ - start);
    return !tok.empty();
  }

  std::string_view text_;
  std::size_t pos_ = 0;
};

}  // namespace enzo

#endif  // ENZO_ENZO_TABLE_BROADCAST_H_
