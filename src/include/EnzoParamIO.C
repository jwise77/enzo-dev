#include "EnzoParamIO.h"

#include <cctype>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <cstring>

namespace enzo {
namespace detail {

const char *skip_ws(const char *p) noexcept {
  while (p != nullptr && (*p == ' ' || *p == '\t')) {
    ++p;
  }
  return p;
}

// Matches leading whitespace, exact parameter name, optional whitespace, and '='. On success,
// sets value_out to the first non-whitespace byte after '=' and returns true.
bool match_param_name(const char *line, std::string_view name, const char *&value_out) noexcept {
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

// Matches `name[idx] = value` with signed base-10 integer index parsing and ERANGE checking.
// On success, stores idx_out and points value_out to the first non-whitespace byte after '='.
// Rejects malformed brackets, missing '=', or out-of-range long long indices without logging.
bool match_indexed_param_name(const char *line, std::string_view name, std::ptrdiff_t &idx_out,
                              const char *&value_out) noexcept {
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

void warn_indexed_oob(std::string_view name, std::ptrdiff_t idx, std::size_t max_count) {
  enzo::print(stderr, "Warning: Parameter '{}[{}]' index out of bounds (valid range: 0..{}).\n",
              name, idx, max_count - 1);
}

// Parses a boolean token ("true", "false", or base-10 integer where nonzero is true) after
// leading whitespace. Advances next_out past the consumed token and returns false on failure.
bool parse_bool_token(const char *p, bool &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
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
  long long v = std::strtoll(p, &endptr, 10);
  if (endptr == p) {
    return false;
  }
  out = (v != 0);
  next_out = endptr;
  return true;
}

// Parses a signed 64-bit decimal integer (optional leading '+') via std::from_chars.
// Returns false on empty input, overflow, or invalid digits; advances next_out on success.
bool parse_i64_token(const char *p, std::int64_t &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  if (*p == '+') {
    ++p;
  }
  const char *end = p;
  while (*end != '\0' && !std::isspace(static_cast<unsigned char>(*end))) {
    ++end;
  }
  std::int64_t tmp = 0;
  auto [ptr, ec] = std::from_chars(p, end, tmp);
  if (ec != std::errc() || ptr == p) {
    return false;
  }
  out = tmp;
  next_out = ptr;
  return true;
}

// Parses an unsigned 64-bit decimal integer (allowing an optional leading '+') via from_chars.
// Returns false on empty input, overflow, or invalid digits; advances next_out on success.
bool parse_u64_token(const char *p, std::uint64_t &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  if (*p == '+') {
    ++p;
  }
  const char *end = p;
  while (*end != '\0' && !std::isspace(static_cast<unsigned char>(*end))) {
    ++end;
  }
  std::uint64_t tmp = 0;
  auto [ptr, ec] = std::from_chars(p, end, tmp);
  if (ec != std::errc() || ptr == p) {
    return false;
  }
  out = tmp;
  next_out = ptr;
  return true;
}

// Parses a finite 32-bit float via strtof, rejecting NaN/Inf and nonzero ERANGE overflows while
// permitting exact underflow to 0.0f. Advances next_out past the parsed token on success.
bool parse_f32_token(const char *p, float &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  char *endptr = nullptr;
  errno = 0;
  float tmp = std::strtof(p, &endptr);
  if (endptr == p || !std::isfinite(tmp) || (errno == ERANGE && tmp != 0.0f)) {
    return false;
  }
  out = tmp;
  next_out = endptr;
  return true;
}

// Parses a finite 64-bit double via strtod, rejecting NaN/Inf and nonzero ERANGE overflow while
// permitting exact underflow to 0.0. Advances next_out past the parsed token on success.
bool parse_f64_token(const char *p, double &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  char *endptr = nullptr;
  errno = 0;
  double tmp = std::strtod(p, &endptr);
  if (endptr == p || !std::isfinite(tmp) || (errno == ERANGE && tmp != 0.0)) {
    return false;
  }
  out = tmp;
  next_out = endptr;
  return true;
}

// Parses a finite long double via strtold, rejecting NaN/Inf and nonzero ERANGE overflows while
// permitting exact underflow to 0.0L. Advances next_out past the parsed token on success.
bool parse_f128_token(const char *p, long double &out, const char *&next_out) noexcept {
  p = skip_ws(p);
  if (p == nullptr || *p == '\0' || *p == '\n' || *p == '\r') {
    return false;
  }
  char *endptr = nullptr;
  errno = 0;
  long double tmp = std::strtold(p, &endptr);
  if (endptr == p || !std::isfinite(tmp) || (errno == ERANGE && tmp != 0.0L)) {
    return false;
  }
  out = tmp;
  next_out = endptr;
  return true;
}

// Reads the next whitespace-delimited token from p into std::string out, returning false on
// empty input or trailing newline. Advances next_out to the delimiter following the token.
bool parse_string_token(const char *p, std::string &out, const char *&next_out) {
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

// Copies the next whitespace-delimited token from p into buf[0..buf_size-1] with NUL
// termination. Returns false if buf is null/empty, no token exists, or len >= buf_size.
// Advances next_out past the consumed token on success.
bool parse_cstr_token(const char *p, char *buf, std::size_t buf_size,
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

// Reads one whitespace-delimited token from stream fp into tok, pushing back the terminating
// whitespace byte via ungetc so callers can continue mid-line without over-reading.
// Returns false on null fp or EOF before any non-whitespace byte.
bool read_file_token(std::FILE *fp, std::string &tok) {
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

void write_param_prefix(std::FILE *fp, std::string_view name) {
  enzo::print(fp, "{} =", name);
}

void write_param_indexed_prefix(std::FILE *fp, std::string_view name, std::int64_t idx) {
  enzo::print(fp, "{}[{}] =", name, idx);
}

void print_param_value(std::FILE *fp, bool val) {
  std::fputc(val ? '1' : '0', fp);
}

void print_param_value(std::FILE *fp, int val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, unsigned int val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, long val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, unsigned long val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, long long val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, unsigned long long val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, float val) {
  enzo::print(fp, "{:.7g}", val);
}

void print_param_value(std::FILE *fp, double val) {
  enzo::print(fp, "{:.14g}", val);
}

void print_param_value(std::FILE *fp, long double val) {
  enzo::print(fp, "{:.21g}", val);
}

void print_param_value(std::FILE *fp, const char *val) {
  enzo::print(fp, "{}", val);
}

void print_param_value(std::FILE *fp, char *val) {
  enzo::print(fp, "{}", static_cast<const char *>(val));
}

void print_param_value(std::FILE *fp, const std::string &val) {
  enzo::print(fp, "{}", val);
}

std::string format_param_value(bool val) {
  return val ? "1" : "0";
}

std::string format_param_value(int val) {
  return enzo::format("{}", val);
}

std::string format_param_value(unsigned int val) {
  return enzo::format("{}", val);
}

std::string format_param_value(long val) {
  return enzo::format("{}", val);
}

std::string format_param_value(unsigned long val) {
  return enzo::format("{}", val);
}

std::string format_param_value(long long val) {
  return enzo::format("{}", val);
}

std::string format_param_value(unsigned long long val) {
  return enzo::format("{}", val);
}

std::string format_param_value(float val) {
  return enzo::format("{:.7g}", val);
}

std::string format_param_value(double val) {
  return enzo::format("{:.14g}", val);
}

std::string format_param_value(long double val) {
  return enzo::format("{:.21g}", val);
}

std::string format_param_value(const char *val) {
  return (val != nullptr) ? std::string(val) : std::string();
}

std::string format_param_value(char *val) {
  return (val != nullptr) ? std::string(val) : std::string();
}

std::string format_param_value(const std::string &val) {
  return val;
}

}  // namespace detail

// Matches `name = token` on line and copies the token into buf[0..buf_size-1].
// Returns 1 on success and 0 on mismatch or insufficient buffer capacity.
int read_param_str(const char *line, std::string_view name, char *buf,
                   std::size_t buf_size) noexcept {
  const char *val = nullptr;
  if (!detail::match_param_name(line, name, val)) {
    return 0;
  }
  const char *next = nullptr;
  return detail::parse_cstr_token(val, buf, buf_size, next) ? 1 : 0;
}

// Reads lines up to 4095 bytes from fp (skipping blanks) and parses `name = token` into buf.
// Restores stream position via fsetpos on mismatch or EOF to match fscanf failure semantics.
// Returns 1 on success and 0 otherwise.
int fscan_param_str(std::FILE *fp, std::string_view name, char *buf,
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

void write_param(std::FILE *fp, std::string_view name, const char *val) {
  enzo::print(fp, "{} = {}\n", name, val);
}

void write_param_if_set(std::FILE *fp, std::string_view name, const char *val) {
  if (val != nullptr) {
    write_param(fp, name, val);
  }
}

ParamSection::ParamSection(std::FILE *fp, std::string_view title) : fp_(fp), title_(title) {}

ParamSection::~ParamSection() {
  flush();
}

void ParamSection::write_raw(std::string_view lhs, std::string_view rhs) {
  entries_.emplace_back(std::string(lhs), std::string(rhs));
}

void ParamSection::write(std::string_view name, const char *val) {
  entries_.emplace_back(std::string(name), detail::format_param_value(val));
}

void ParamSection::write_if_set(std::string_view name, const char *val) {
  if (val != nullptr) {
    entries_.emplace_back(std::string(name), std::string(val));
  }
}

// Emits buffered section banner (if title_ is non-empty) and all recorded entries aligned on
// '=' to fp_. Marks flushed_ unconditionally and emits nothing if already flushed, fp_ is null,
// or no entries were written.
void ParamSection::flush() {
  if (flushed_ || fp_ == nullptr || entries_.empty()) {
    flushed_ = true;
    return;
  }
  flushed_ = true;

  std::size_t max_lhs = 0;
  for (const auto &kv : entries_) {
    if (kv.first.size() > max_lhs) {
      max_lhs = kv.first.size();
    }
  }

  static constexpr const char kRule[] =
      "# ==============================================================================\n";
  if (!title_.empty()) {
    std::fputs(kRule, fp_);
    enzo::print(fp_, "# {}\n", title_);
    std::fputs(kRule, fp_);
  }

  for (const auto &kv : entries_) {
    const std::size_t pad = (max_lhs > kv.first.size()) ? (max_lhs - kv.first.size()) : 0;
    std::fwrite(kv.first.data(), 1, kv.first.size(), fp_);
    for (std::size_t i = 0; i <= pad; ++i) {
      std::fputc(' ', fp_);
    }
    std::fputc('=', fp_);
    if (!kv.second.empty()) {
      std::fputc(' ', fp_);
      std::fwrite(kv.second.data(), 1, kv.second.size(), fp_);
    }
    std::fputc('\n', fp_);
  }
  std::fputc('\n', fp_);
}

}  // namespace enzo
