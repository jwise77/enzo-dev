#include "EnzoFormat.h"

#if defined(ENZO_USE_FMTLIB) && !defined(FMT_HEADER_ONLY)
#include <fmt/format.h>
#endif

#include <cstring>
#include <iterator>

#if defined(ENZO_USE_STD_FORMAT)
#define ENZO_FMT_NS std
#else
#define ENZO_FMT_NS fmt
#endif

namespace enzo {
namespace detail {

std::string vformat_impl(std::string_view fmt, ENZO_FMT_NS::format_args args) {
#if defined(ENZO_USE_STD_FORMAT)
  return std::vformat(fmt, args);
#else
  return fmt::vformat(fmt::string_view(fmt.data(), fmt.size()), args);
#endif
}

// Formats type-erased args and writes the non-empty result to fp (no-op if fp is null).
void vprint_impl(std::FILE *fp, std::string_view fmt, ENZO_FMT_NS::format_args args) {
  if (fp == nullptr) {
    return;
  }
  const std::string s = vformat_impl(fmt, args);
  if (!s.empty()) {
    std::fwrite(s.data(), 1, s.size(), fp);
  }
}

struct BoundedBufState {
  char *out = nullptr;
  std::size_t rem = 0;
  std::size_t written = 0;
};

struct BoundedCharIter {
  using iterator_category = std::output_iterator_tag;
  using value_type = void;
  using difference_type = std::ptrdiff_t;
  using pointer = void;
  using reference = void;

  BoundedBufState *state = nullptr;

  BoundedCharIter &operator*() noexcept { return *this; }
  BoundedCharIter &operator++() noexcept { return *this; }
  BoundedCharIter operator++(int) noexcept { return *this; }
  // Appends one character if buffer space remains, silently truncating beyond capacity.
  BoundedCharIter &operator=(char c) noexcept {
    if (state->rem > 0) {
      *state->out++ = c;
      --state->rem;
      ++state->written;
    }
    return *this;
  }
};

// Formats type-erased args into buf[0..size-1], reserving one byte for NUL termination.
// Returns the number of characters written excluding the trailing NUL (0 if buf is null/empty).
std::size_t vformat_to_buf_impl(char *buf, std::size_t size, std::string_view fmt,
                                ENZO_FMT_NS::format_args args) {
  if (buf == nullptr || size == 0) {
    return 0;
  }
  BoundedBufState state{buf, size - 1, 0};
#if defined(ENZO_USE_STD_FORMAT)
  std::vformat_to(BoundedCharIter{&state}, fmt, args);
#else
  fmt::vformat_to(BoundedCharIter{&state}, fmt::string_view(fmt.data(), fmt.size()), args);
#endif
  buf[state.written] = '\0';
  return state.written;
}

template <typename T>
std::size_t format_full_prec_impl(char *buf, std::size_t cap, T val, int digits) noexcept {
  return vformat_to_buf_impl(buf, cap, "{:.{}g}", ENZO_FMT_NS::make_format_args(val, digits));
}

std::size_t format_full_prec_value(char *buf, std::size_t cap, float val, int digits) noexcept {
  return format_full_prec_impl(buf, cap, val, digits);
}

std::size_t format_full_prec_value(char *buf, std::size_t cap, double val, int digits) noexcept {
  return format_full_prec_impl(buf, cap, val, digits);
}

std::size_t format_full_prec_value(char *buf, std::size_t cap, long double val,
                                   int digits) noexcept {
  return format_full_prec_impl(buf, cap, val, digits);
}

}  // namespace detail

// Overlap-safe bounded copy from src into dst[0..cap-1] via memmove, always NUL-terminating
// when cap > 0. Treats null src as empty string and returns copied byte count excluding NUL.
std::size_t copy_str(char *dst, std::size_t cap, const char *src) {
  if (dst == nullptr || cap == 0) {
    return 0;
  }
  if (src == nullptr) {
    dst[0] = '\0';
    return 0;
  }
  const std::size_t len = std::strlen(src);
  const std::size_t n = (len < cap - 1) ? len : (cap - 1);
  if (n > 0) {
    std::memmove(dst, src, n);
  }
  dst[n] = '\0';
  return n;
}

// Overlap-safe bounded append of src onto dst[0..cap-1] via memmove. Repairs unterminated dst
// by writing NUL at cap-1 and returns the resulting string length excluding the trailing NUL.
// Null src leaves dst unchanged and returns the current length.
std::size_t append_str(char *dst, std::size_t cap, const char *src) {
  if (dst == nullptr || cap == 0) {
    return 0;
  }
  const void *nul = std::memchr(dst, '\0', cap);
  const std::size_t cur =
      (nul != nullptr) ? static_cast<std::size_t>(static_cast<const char *>(nul) - dst) : cap;
  if (cur >= cap) {
    dst[cap - 1] = '\0';
    return cap - 1;
  }
  if (src == nullptr) {
    return cur;
  }
  const std::size_t avail = (cap - 1) - cur;
  const std::size_t slen = std::strlen(src);
  const std::size_t n = (slen < avail) ? slen : avail;
  if (n > 0) {
    std::memmove(dst + cur, src, n);
  }
  dst[cur + n] = '\0';
  return cur + n;
}

}  // namespace enzo

#undef ENZO_FMT_NS
