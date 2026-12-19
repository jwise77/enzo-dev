#ifndef ENZO_INCLUDE_ENZO_PARAM_IO_H_
#define ENZO_INCLUDE_ENZO_PARAM_IO_H_

#include "EnzoFormat.h"

#include <array>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <string_view>
#include <type_traits>

namespace enzo {

namespace detail {

inline const char *skip_ws(const char *p) noexcept {
  while (p != nullptr && (*p == ' ' || *p == '\t')) {
    ++p;
  }
  return p;
}

// Exact parameter name match: `<ws><name><ws>=<ws><value>`
// Ensures "Gamma" never matches "GammaDust" or "Gamma[0]".
inline bool match_param_name(const char *line, std::string_view name,
                             const char *&value_out) noexcept {
  if (line == nullptr) {
    return false;
  }
  const char *p = skip_ws(line);
  if (std::strncmp(p, name.data(), name.size()) != 0) {
    return false;
  }
  p += name.size();
  // Require whitespace or '=' immediately after the parameter name
  if (*p != ' ' && *p != '\t' && *p != '=') {
    return false;
  }
  p = skip_ws(p);
  if (*p != '=') {
    return false;
  }
  value_out = skip_ws(p + 1);
  return true;
}

// Indexed parameter match: `<ws><name>[<idx>]<ws>=<ws><value>`
inline bool match_indexed_param_name(const char *line, std::string_view name,
                                     std::ptrdiff_t &idx_out, const char *&value_out) noexcept {
  if (line == nullptr) {
    return false;
  }
  const char *p = skip_ws(line);
  if (std::strncmp(p, name.data(), name.size()) != 0) {
    return false;
  }
  p += name.size();
  if (*p != '[') {
    return false;
  }
  ++p;
  p = skip_ws(p);
  char *endptr = nullptr;
  errno = 0;
  long long idx = std::strtoll(p, &endptr, 10);
  if (endptr == p || errno == ERANGE) {
    return false;
  }
  p = skip_ws(endptr);
  if (*p != ']') {
    return false;
  }
  p = skip_ws(p + 1);
  if (*p != '=') {
    return false;
  }
  idx_out = static_cast<std::ptrdiff_t>(idx);
  value_out = skip_ws(p + 1);
  return true;
}

template <typename T>
inline bool parse_scalar_token(const char *p, T &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }

  if constexpr (std::is_same_v<T, bool>) {
    long long v = 0;
    const char *start = p;
    // Match numeric 0/1 or true/false
    if (std::strncmp(p, "true", 4) == 0 &&
        (p[4] == '\0' || std::isspace(static_cast<unsigned char>(p[4])))) {
      out = true;
      next_out = p + 4;
      return true;
    }
    if (std::strncmp(p, "false", 5) == 0 &&
        (p[5] == '\0' || std::isspace(static_cast<unsigned char>(p[5])))) {
      out = false;
      next_out = p + 5;
      return true;
    }
    char *endptr = nullptr;
    v = std::strtoll(start, &endptr, 10);
    if (endptr == start) {
      return false;
    }
    out = (v != 0);
    next_out = endptr;
    return true;
  } else if constexpr (std::is_integral_v<T>) {
    // Use std::from_chars for fast, locale-independent integer parsing (strip leading '+' if any)
    if (*p == '+') {
      ++p;
    }
    const char *end = p;
    while (*end != '\0' && !std::isspace(static_cast<unsigned char>(*end))) {
      ++end;
    }
    T tmp{};
    auto [ptr, ec] = std::from_chars(p, end, tmp);
    if (ec != std::errc() || ptr == p) {
      return false;
    }
    out = tmp;
    next_out = ptr;
    return true;
  } else if constexpr (std::is_floating_point_v<T>) {
    char *endptr = nullptr;
    errno = 0;
    if constexpr (std::is_same_v<T, float>) {
      float tmp = std::strtof(p, &endptr);
      if (endptr == p || !std::isfinite(tmp) || (errno == ERANGE && tmp != 0.0f))
        return false;
      out = tmp;
    } else if constexpr (std::is_same_v<T, double>) {
      double tmp = std::strtod(p, &endptr);
      if (endptr == p || !std::isfinite(tmp) || (errno == ERANGE && tmp != 0.0))
        return false;
      out = tmp;
    } else {
      long double tmp = std::strtold(p, &endptr);
      if (endptr == p || !std::isfinite(tmp) || (errno == ERANGE && tmp != 0.0L))
        return false;
      out = tmp;
    }
    next_out = endptr;
    return true;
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

inline bool parse_string_token(const char *p, std::string &out, const char *&next_out) {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  const char *end = p;
  while (*end != '\0' && !std::isspace(static_cast<unsigned char>(*end))) {
    ++end;
  }
  if (end == p) {
    return false;
  }
  out.assign(p, static_cast<std::size_t>(end - p));
  next_out = end;
  return true;
}

inline bool parse_cstr_token(const char *p, char *buf, std::size_t buf_size,
                             const char *&next_out) noexcept {
  if (buf == nullptr || buf_size == 0) {
    return false;
  }
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  const char *end = p;
  while (*end != '\0' && !std::isspace(static_cast<unsigned char>(*end))) {
    ++end;
  }
  if (end == p) {
    return false;
  }
  const std::size_t len = static_cast<std::size_t>(end - p);
  if (len >= buf_size) {
    return false;
  }
  std::memcpy(buf, p, len);
  buf[len] = '\0';
  next_out = end;
  return true;
}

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

inline bool read_file_token(std::FILE *fp, std::string &tok) {
  tok.clear();
  if (fp == nullptr) {
    return false;
  }
  int c = std::fgetc(fp);
  while (c != EOF && std::isspace(static_cast<unsigned char>(c))) {
    c = std::fgetc(fp);
  }
  if (c == EOF) {
    return false;
  }
  while (c != EOF && !std::isspace(static_cast<unsigned char>(c))) {
    tok.push_back(static_cast<char>(c));
    c = std::fgetc(fp);
  }
  if (c != EOF) {
    std::ungetc(c, fp);
  }
  return !tok.empty();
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

// Fixed-size char buffer overload (bounds-safe replacement for `sscanf(line, "Name = %s", buf)`)
template <std::size_t N>
inline int read_param(const char *line, std::string_view name, char (&buf)[N]) noexcept {
  const char *val = nullptr;
  if (!detail::match_param_name(line, name, val)) {
    return 0;
  }
  const char *next = nullptr;
  return detail::parse_cstr_token(val, buf, N, next) ? 1 : 0;
}

inline int read_param_str(const char *line, std::string_view name, char *buf,
                          std::size_t buf_size) noexcept {
  const char *val = nullptr;
  if (!detail::match_param_name(line, name, val)) {
    return 0;
  }
  const char *next = nullptr;
  return detail::parse_cstr_token(val, buf, buf_size, next) ? 1 : 0;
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
    enzo::print(stderr, "Warning: Parameter '{}[{}]' index out of bounds (valid range: 0..{}).\n",
                name, idx, max_count - 1);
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
    enzo::print(stderr, "Warning: Parameter '{}[{}]' index out of bounds (valid range: 0..{}).\n",
                name, idx, max_count - 1);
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
inline int fscan_param_str(std::FILE *fp, std::string_view name, char *buf,
                           std::size_t buf_size) noexcept {
  if (fp == nullptr || buf == nullptr || buf_size == 0) {
    return 0;
  }
  std::fpos_t pos{};
  const bool have_pos = (std::fgetpos(fp, &pos) == 0);
  char line[4096];
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    const char *p = detail::skip_ws(line);
    if (*p == '\n' || *p == '\r' || *p == '\0') {
      continue;
    }
    const int res = read_param_str(line, name, buf, buf_size);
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

// --- Parameter Writers ---
namespace detail {

template <typename T>
inline void print_param_value(std::FILE *fp, const T &val) {
  using U = std::remove_cv_t<T>;
  if constexpr (std::is_same_v<U, bool>) {
    enzo::print(fp, "{}", val ? 1 : 0);
  } else if constexpr (std::is_same_v<U, float>) {
    enzo::print(fp, "{:.7g}", val);
  } else if constexpr (std::is_same_v<U, double>) {
    enzo::print(fp, "{:.14g}", val);
  } else if constexpr (std::is_floating_point_v<U>) {
    enzo::print(fp, "{:.21g}", val);
  } else if constexpr (std::is_same_v<U, char *> || std::is_same_v<U, const char *>) {
    enzo::print(fp, "{}", static_cast<const char *>(val));
  } else {
    enzo::print(fp, "{}", val);
  }
}

inline void print_param_value(std::FILE *fp, const char *val) {
  enzo::print(fp, "{}", val);
}

}  // namespace detail

template <typename T>
inline void write_param(std::FILE *fp, std::string_view name, const T &val) {
  enzo::print(fp, "{} = ", name);
  detail::print_param_value(fp, val);
  std::fputc('\n', fp);
}

inline void write_param(std::FILE *fp, std::string_view name, const char *val) {
  enzo::print(fp, "{} = {}\n", name, val);
}

inline void write_param_if_set(std::FILE *fp, std::string_view name, const char *val) {
  if (val != nullptr) {
    write_param(fp, name, val);
  }
}

template <typename T>
inline void write_param_full(std::FILE *fp, std::string_view name, const T &val) {
  enzo::print(fp, "{} = {}\n", name, enzo::full_prec(val));
}

template <typename T>
inline void write_param_array(std::FILE *fp, std::string_view name, const T *arr,
                              std::size_t count) {
  enzo::print(fp, "{} =", name);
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
  enzo::print(fp, "{} =", name);
  ((std::fputc(' ', fp), detail::print_param_value(fp, args)), ...);
  std::fputc('\n', fp);
}

template <typename IdxT, typename T>
inline void write_param_indexed(std::FILE *fp, std::string_view name, IdxT idx, const T &val) {
  enzo::print(fp, "{}[{}] = ", name, idx);
  detail::print_param_value(fp, val);
  std::fputc('\n', fp);
}

template <typename IdxT>
inline void write_param_indexed(std::FILE *fp, std::string_view name, IdxT idx, const char *val) {
  enzo::print(fp, "{}[{}] = {}\n", name, idx, val);
}

template <typename IdxT, typename T>
inline void write_param_indexed_full(std::FILE *fp, std::string_view name, IdxT idx, const T &val) {
  enzo::print(fp, "{}[{}] = {}\n", name, idx, enzo::full_prec(val));
}

template <typename IdxT, typename T>
inline void write_param_indexed_array(std::FILE *fp, std::string_view name, IdxT idx, const T *arr,
                                      std::size_t count) {
  enzo::print(fp, "{}[{}] =", name, idx);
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

}  // namespace enzo

#endif  // ENZO_INCLUDE_ENZO_PARAM_IO_H_
