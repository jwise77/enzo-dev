#ifndef ENZO_INCLUDE_ENZO_PARAM_IO_H_
#define ENZO_INCLUDE_ENZO_PARAM_IO_H_

#include "EnzoFormat.h"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace enzo {

namespace detail {

// Non-template helpers compiled once in EnzoParamIO.C.
const char *skip_ws(const char *p) noexcept;
bool match_param_name(const char *line, std::string_view name, const char *&value_out) noexcept;
bool match_indexed_param_name(const char *line, std::string_view name, std::ptrdiff_t &idx_out,
                              const char *&value_out) noexcept;
void warn_indexed_oob(std::string_view name, std::ptrdiff_t idx, std::size_t max_count);

bool parse_bool_token(const char *p, bool &out, const char *&next_out) noexcept;
bool parse_i64_token(const char *p, std::int64_t &out, const char *&next_out) noexcept;
bool parse_u64_token(const char *p, std::uint64_t &out, const char *&next_out) noexcept;
bool parse_f32_token(const char *p, float &out, const char *&next_out) noexcept;
bool parse_f64_token(const char *p, double &out, const char *&next_out) noexcept;
bool parse_f128_token(const char *p, long double &out, const char *&next_out) noexcept;

bool parse_string_token(const char *p, std::string &out, const char *&next_out);
bool parse_cstr_token(const char *p, char *buf, std::size_t buf_size,
                      const char *&next_out) noexcept;
bool read_file_token(std::FILE *fp, std::string &tok);

// Dispatches scalar token parsing by type T with range-checked narrowing for signed/unsigned
// integer types narrower than 64 bits and underlying-type recursion for enums. Returns false on
// parse failure or integer overflow; advances next_out past the consumed token on success.
template <typename T>
inline bool parse_scalar_token(const char *p, T &out, const char *&next_out) noexcept {
  if constexpr (std::is_same_v<T, bool>) {
    return parse_bool_token(p, out, next_out);
  } else if constexpr (std::is_integral_v<T> && std::is_signed_v<T>) {
    std::int64_t tmp = 0;
    if (!parse_i64_token(p, tmp, next_out)) {
      return false;
    }
    const T narrowed = static_cast<T>(tmp);
    if (static_cast<std::int64_t>(narrowed) != tmp) {
      return false;
    }
    out = narrowed;
    return true;
    // Unsigned integers use u64 parsing followed by round-trip cast to reject narrowing overflow.
  } else if constexpr (std::is_integral_v<T> && std::is_unsigned_v<T>) {
    std::uint64_t tmp = 0;
    if (!parse_u64_token(p, tmp, next_out)) {
      return false;
    }
    const T narrowed = static_cast<T>(tmp);
    if (static_cast<std::uint64_t>(narrowed) != tmp) {
      return false;
    }
    out = narrowed;
    return true;
    // Floating-point and enum branches preserve finite checks and enum underlying integer range.
  } else if constexpr (std::is_same_v<T, float>) {
    return parse_f32_token(p, out, next_out);
  } else if constexpr (std::is_same_v<T, double>) {
    return parse_f64_token(p, out, next_out);
  } else if constexpr (std::is_same_v<T, long double>) {
    return parse_f128_token(p, out, next_out);
  } else if constexpr (std::is_enum_v<T>) {
    std::underlying_type_t<T> tmp{};
    if (!parse_scalar_token(p, tmp, next_out)) {
      return false;
    }
    out = static_cast<T>(tmp);
    return true;
  } else {
    static_assert(!std::is_same_v<T, T>, "Unsupported scalar type for parse_scalar_token");
  }
}

// Parses one token (std::string or scalar T) at p and advances p only on success.
template <typename T>
inline bool parse_one_arg(const char *&p, T &out) {
  const char *next = nullptr;
  bool ok = false;
  if constexpr (std::is_same_v<T, std::string>) {
    ok = parse_string_token(p, out, next);
  } else {
    ok = parse_scalar_token(p, out, next);
  }
  if (ok) {
    p = next;
  }
  return ok;
}

}  // namespace detail

// --- Scalar Parameter Reader ---
template <typename T>
inline int read_param(const char *line, std::string_view name, T &out) {
  const char *val = nullptr;
  if (!detail::match_param_name(line, name, val)) {
    return 0;
  }
  const char *next = nullptr;
  if constexpr (std::is_same_v<T, std::string>) {
    return detail::parse_string_token(val, out, next) ? 1 : 0;
  } else {
    return detail::parse_scalar_token(val, out, next) ? 1 : 0;
  }
}

int read_param_str(const char *line, std::string_view name, char *buf,
                   std::size_t buf_size) noexcept;

// Fixed-size char buffer overload (bounds-safe replacement for `sscanf(line, "Name = %s", buf)`)
template <std::size_t N>
inline int read_param(const char *line, std::string_view name, char (&buf)[N]) noexcept {
  return read_param_str(line, name, buf, N);
}

// --- Array / Vector Parameter Reader ---
// Returns the number of elements successfully parsed (matching legacy sscanf return convention).
template <typename T>
inline int read_param_array(const char *line, std::string_view name, T *arr, std::size_t count) {
  if (arr == nullptr || count == 0) {
    return 0;
  }
  const char *p = nullptr;
  if (!detail::match_param_name(line, name, p)) {
    return 0;
  }
  int parsed = 0;
  for (std::size_t i = 0; i < count; ++i) {
    const char *next = nullptr;
    if (!detail::parse_scalar_token(p, arr[i], next)) {
      break;
    }
    ++parsed;
    p = next;
  }
  return parsed;
}

template <typename T, std::size_t N>
inline int read_param_array(const char *line, std::string_view name, T (&arr)[N]) {
  return read_param_array(line, name, arr, N);
}

// --- Bracket-Indexed Parameter Readers (`Name[idx] = val`) ---
template <typename T>
inline int read_param_indexed(const char *line, std::string_view name, T *arr,
                              std::size_t max_count) {
  if (arr == nullptr || max_count == 0) {
    return 0;
  }
  std::ptrdiff_t idx = -1;
  const char *val = nullptr;
  if (!detail::match_indexed_param_name(line, name, idx, val)) {
    return 0;
  }
  if (idx < 0 || static_cast<std::size_t>(idx) >= max_count) {
    detail::warn_indexed_oob(name, idx, max_count);
    return 0;
  }
  const char *next = nullptr;
  if constexpr (std::is_same_v<T, std::string>) {
    return detail::parse_string_token(val, arr[idx], next) ? 1 : 0;
  } else {
    return detail::parse_scalar_token(val, arr[idx], next) ? 1 : 0;
  }
}

template <typename T, std::size_t N>
inline int read_param_indexed(const char *line, std::string_view name, T (&arr)[N]) {
  return read_param_indexed(line, name, arr, N);
}

// Indexed vector parameter reader: `Name[idx] = v0 v1 ...`
template <typename T, std::size_t M>
inline int read_param_indexed_array(const char *line, std::string_view name, T (*arr)[M],
                                    std::size_t max_count) {
  if (arr == nullptr || max_count == 0) {
    return 0;
  }
  std::ptrdiff_t idx = -1;
  const char *p = nullptr;
  if (!detail::match_indexed_param_name(line, name, idx, p)) {
    return 0;
  }
  if (idx < 0 || static_cast<std::size_t>(idx) >= max_count) {
    detail::warn_indexed_oob(name, idx, max_count);
    return 0;
  }
  int parsed = 0;
  for (std::size_t j = 0; j < M; ++j) {
    const char *next = nullptr;
    if (!detail::parse_scalar_token(p, arr[idx][j], next)) {
      break;
    }
    ++parsed;
    p = next;
  }
  return parsed;
}

template <typename T, std::size_t N, std::size_t M>
inline int read_param_indexed_array(const char *line, std::string_view name, T (&arr)[N][M]) {
  return read_param_indexed_array(line, name, arr, N);
}

// Expose bracket-indexed matcher for custom value tokenizers (`Name[idx] = ...`).
template <typename IdxT>
inline bool match_indexed_param(const char *line, std::string_view name, IdxT &idx_out,
                                const char *&value_out) noexcept {
  std::ptrdiff_t idx = -1;
  if (!detail::match_indexed_param_name(line, name, idx, value_out)) {
    return false;
  }
  idx_out = static_cast<IdxT>(idx);
  return true;
}

// Indexed scalar parameter reader returning parsed index and value for custom bounds checks.
template <typename IdxT, typename T>
inline int read_param_indexed_scalar(const char *line, std::string_view name, IdxT &idx_out,
                                     T &val_out) {
  std::ptrdiff_t idx = -1;
  const char *p = nullptr;
  if (!detail::match_indexed_param_name(line, name, idx, p)) {
    return 0;
  }
  if (!detail::parse_one_arg(p, val_out)) {
    return 0;
  }
  idx_out = static_cast<IdxT>(idx);
  return 1;
}

// Indexed string parameter reader (`Name[idx] = token`).
template <typename IdxT>
inline int read_param_indexed_str(const char *line, std::string_view name, IdxT &idx_out, char *buf,
                                  std::size_t buf_size) noexcept {
  if (buf == nullptr || buf_size == 0) {
    return 0;
  }
  std::ptrdiff_t idx = -1;
  const char *val = nullptr;
  if (!detail::match_indexed_param_name(line, name, idx, val)) {
    return 0;
  }
  const char *next = nullptr;
  if (!detail::parse_cstr_token(val, buf, buf_size, next)) {
    return 0;
  }
  idx_out = static_cast<IdxT>(idx);
  return 1;
}

// Multi-variable parameter reader (`Name = val1 val2 ...`).
template <typename... Args>
inline int read_param_multi(const char *line, std::string_view name, Args &...args) {
  const char *p = nullptr;
  if (!detail::match_param_name(line, name, p)) {
    return 0;
  }
  int parsed = 0;
  bool ok = true;
  ((ok = ok && detail::parse_one_arg(p, args), parsed += ok ? 1 : 0), ...);
  return parsed;
}

// Free-form whitespace-separated token parser (replaces non-`Name = val` sscanf calls).
template <typename... Args>
inline int scan_values(const char *str, Args &...args) {
  if (str == nullptr) {
    return 0;
  }
  const char *p = str;
  int parsed = 0;
  bool ok = true;
  ((ok = ok && detail::parse_one_arg(p, args), parsed += ok ? 1 : 0), ...);
  return parsed;
}

// Stream token parser (replaces numeric-table and mid-line fscanf calls without over-reading).
template <typename... Args>
inline int fscan_values(std::FILE *fp, Args &...args) {
  if (fp == nullptr) {
    return 0;
  }
  int parsed = 0;
  bool ok = true;
  std::string tok;
  auto parse_next = [&](auto &out) -> bool {
    if (!detail::read_file_token(fp, tok)) {
      return false;
    }
    const char *p = tok.c_str();
    return detail::parse_one_arg(p, out);
  };
  ((ok = ok && parse_next(args), parsed += ok ? 1 : 0), ...);
  return parsed;
}

// Reads lines from fp (skipping leading whitespace-only lines) and parses `Name = val1 val2 ...`.
// Restores stream position on mismatch, matching fscanf failure semantics.
template <typename... Args>
inline int fscan_param_line(std::FILE *fp, std::string_view name, Args &...args) {
  if (fp == nullptr) {
    return 0;
  }
  std::fpos_t pos{};
  const bool have_pos = (std::fgetpos(fp, &pos) == 0);
  char buf[4096];
  while (std::fgets(buf, sizeof(buf), fp) != nullptr) {
    const char *p = detail::skip_ws(buf);
    if (*p == '\n' || *p == '\r' || *p == '\0') {
      continue;
    }
    const int res = read_param_multi(buf, name, args...);
    if (res == 0 && have_pos) {
      std::fsetpos(fp, &pos);
    }
    return res;
  }
  if (have_pos) {
    std::fsetpos(fp, &pos);
  }
  return 0;
}

// Reads lines from fp (skipping leading whitespace-only lines) and parses `Name = token` into buf.
// Restores stream position on mismatch.
int fscan_param_str(std::FILE *fp, std::string_view name, char *buf, std::size_t buf_size) noexcept;

// --- Parameter Writers ---
namespace detail {

// Non-template writers compiled once in EnzoParamIO.C.
void write_param_prefix(std::FILE *fp, std::string_view name);
void write_param_indexed_prefix(std::FILE *fp, std::string_view name, std::int64_t idx);
void print_param_value(std::FILE *fp, bool val);
void print_param_value(std::FILE *fp, int val);
void print_param_value(std::FILE *fp, unsigned int val);
void print_param_value(std::FILE *fp, long val);
void print_param_value(std::FILE *fp, unsigned long val);
void print_param_value(std::FILE *fp, long long val);
void print_param_value(std::FILE *fp, unsigned long long val);
void print_param_value(std::FILE *fp, float val);
void print_param_value(std::FILE *fp, double val);
void print_param_value(std::FILE *fp, long double val);
void print_param_value(std::FILE *fp, const char *val);
void print_param_value(std::FILE *fp, char *val);
void print_param_value(std::FILE *fp, const std::string &val);

std::string format_param_value(bool val);
std::string format_param_value(int val);
std::string format_param_value(unsigned int val);
std::string format_param_value(long val);
std::string format_param_value(unsigned long val);
std::string format_param_value(long long val);
std::string format_param_value(unsigned long long val);
std::string format_param_value(float val);
std::string format_param_value(double val);
std::string format_param_value(long double val);
std::string format_param_value(const char *val);
std::string format_param_value(char *val);
std::string format_param_value(const std::string &val);

template <typename T>
inline void print_param_value(std::FILE *fp, const T &val) {
  enzo::print(fp, "{}", val);
}

template <typename T>
inline std::string format_param_value(const T &val) {
  return enzo::format("{}", val);
}

}  // namespace detail

template <typename T>
inline void write_param(std::FILE *fp, std::string_view name, const T &val) {
  detail::write_param_prefix(fp, name);
  std::fputc(' ', fp);
  detail::print_param_value(fp, val);
  std::fputc('\n', fp);
}

void write_param(std::FILE *fp, std::string_view name, const char *val);
void write_param_if_set(std::FILE *fp, std::string_view name, const char *val);

template <typename T>
inline void write_param_full(std::FILE *fp, std::string_view name, const T &val) {
  enzo::print(fp, "{} = {}\n", name, enzo::full_prec(val));
}

// Writes `name = arr[0] ... arr[count-1]` to fp (emits empty RHS when arr is null).
template <typename T>
inline void write_param_array(std::FILE *fp, std::string_view name, const T *arr,
                              std::size_t count) {
  detail::write_param_prefix(fp, name);
  if (arr != nullptr) {
    for (std::size_t i = 0; i < count; ++i) {
      std::fputc(' ', fp);
      detail::print_param_value(fp, arr[i]);
    }
  }
  std::fputc('\n', fp);
}

template <typename T, std::size_t N>
inline void write_param_array(std::FILE *fp, std::string_view name, const T (&arr)[N]) {
  write_param_array(fp, name, arr, N);
}

template <typename... Args>
inline void write_param_multi(std::FILE *fp, std::string_view name, const Args &...args) {
  detail::write_param_prefix(fp, name);
  ((std::fputc(' ', fp), detail::print_param_value(fp, args)), ...);
  std::fputc('\n', fp);
}

template <typename IdxT, typename T>
inline void write_param_indexed(std::FILE *fp, std::string_view name, IdxT idx, const T &val) {
  detail::write_param_indexed_prefix(fp, name, static_cast<std::int64_t>(idx));
  std::fputc(' ', fp);
  detail::print_param_value(fp, val);
  std::fputc('\n', fp);
}

template <typename IdxT>
inline void write_param_indexed(std::FILE *fp, std::string_view name, IdxT idx, const char *val) {
  detail::write_param_indexed_prefix(fp, name, static_cast<std::int64_t>(idx));
  std::fputc(' ', fp);
  detail::print_param_value(fp, val);
  std::fputc('\n', fp);
}

template <typename IdxT, typename T>
inline void write_param_indexed_full(std::FILE *fp, std::string_view name, IdxT idx, const T &val) {
  enzo::print(fp, "{}[{}] = {}\n", name, idx, enzo::full_prec(val));
}

// Writes `name[idx] = arr[0] ... arr[count-1]` to fp (emits empty RHS when arr is null).
template <typename IdxT, typename T>
inline void write_param_indexed_array(std::FILE *fp, std::string_view name, IdxT idx, const T *arr,
                                      std::size_t count) {
  detail::write_param_indexed_prefix(fp, name, static_cast<std::int64_t>(idx));
  if (arr != nullptr) {
    for (std::size_t i = 0; i < count; ++i) {
      std::fputc(' ', fp);
      detail::print_param_value(fp, arr[i]);
    }
  }
  std::fputc('\n', fp);
}

template <typename IdxT, typename T, std::size_t N>
inline void write_param_indexed_array(std::FILE *fp, std::string_view name, IdxT idx,
                                      const T (&arr)[N]) {
  write_param_indexed_array(fp, name, idx, arr, N);
}

// --- Section-Grouped, Equal-Sign-Aligned Parameter Writer ---
// Buffers emitted entries for a functional section, computes the maximum LHS key width
// across the entries actually emitted, and writes a `# ===...===` header banner followed
// by aligned `Key   = value` lines on flush() or destruction. Empty sections emit nothing.
class ParamSection {
 public:
  ParamSection(std::FILE *fp, std::string_view title);
  ~ParamSection();

  ParamSection(const ParamSection &) = delete;
  ParamSection &operator=(const ParamSection &) = delete;

  bool empty() const noexcept { return entries_.empty(); }
  void flush();

  void write_raw(std::string_view lhs, std::string_view rhs);

  template <typename T>
  void write(std::string_view name, const T &val) {
    entries_.emplace_back(std::string(name), detail::format_param_value(val));
  }

  void write(std::string_view name, const char *val);
  void write_if_set(std::string_view name, const char *val);

  template <typename T>
  void write_full(std::string_view name, const T &val) {
    entries_.emplace_back(std::string(name), enzo::format("{}", enzo::full_prec(val)));
  }

  // Buffers `name = arr[0] ... arr[count-1]` for aligned emission on flush (empty RHS if null).
  template <typename T>
  void write_array(std::string_view name, const T *arr, std::size_t count) {
    std::string rhs;
    if (arr != nullptr) {
      for (std::size_t i = 0; i < count; ++i) {
        if (i > 0) {
          rhs.push_back(' ');
        }
        rhs += detail::format_param_value(arr[i]);
      }
    }
    entries_.emplace_back(std::string(name), std::move(rhs));
  }

  template <typename T, std::size_t N>
  void write_array(std::string_view name, const T (&arr)[N]) {
    write_array(name, arr, N);
  }

  // Buffers space-separated multi-argument values under key name for aligned emission on flush.
  template <typename... Args>
  void write_multi(std::string_view name, const Args &...args) {
    std::string rhs;
    bool first = true;
    auto append_one = [&](const auto &v) {
      if (!first) {
        rhs.push_back(' ');
      }
      first = false;
      rhs += detail::format_param_value(v);
    };
    (append_one(args), ...);
    entries_.emplace_back(std::string(name), std::move(rhs));
  }

  template <typename IdxT, typename T>
  void write_indexed(std::string_view name, IdxT idx, const T &val) {
    entries_.emplace_back(enzo::format("{}[{}]", name, static_cast<std::int64_t>(idx)),
                          detail::format_param_value(val));
  }

  template <typename IdxT>
  void write_indexed(std::string_view name, IdxT idx, const char *val) {
    entries_.emplace_back(enzo::format("{}[{}]", name, static_cast<std::int64_t>(idx)),
                          detail::format_param_value(val));
  }

  template <typename IdxT, typename T>
  void write_indexed_full(std::string_view name, IdxT idx, const T &val) {
    entries_.emplace_back(enzo::format("{}[{}]", name, static_cast<std::int64_t>(idx)),
                          enzo::format("{}", enzo::full_prec(val)));
  }

  // Buffers `name[idx] = arr[0] ... arr[count-1]` for aligned flush emission (empty if null).
  template <typename IdxT, typename T>
  void write_indexed_array(std::string_view name, IdxT idx, const T *arr, std::size_t count) {
    std::string rhs;
    if (arr != nullptr) {
      for (std::size_t i = 0; i < count; ++i) {
        if (i > 0) {
          rhs.push_back(' ');
        }
        rhs += detail::format_param_value(arr[i]);
      }
    }
    entries_.emplace_back(enzo::format("{}[{}]", name, static_cast<std::int64_t>(idx)),
                          std::move(rhs));
  }

  template <typename IdxT, typename T, std::size_t N>
  void write_indexed_array(std::string_view name, IdxT idx, const T (&arr)[N]) {
    write_indexed_array(name, idx, arr, N);
  }

 private:
  std::FILE *fp_ = nullptr;
  std::string title_;
  std::vector<std::pair<std::string, std::string>> entries_;
  bool flushed_ = false;
};

}  // namespace enzo

#endif  // ENZO_INCLUDE_ENZO_PARAM_IO_H_
