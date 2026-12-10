#ifndef ENZO_INCLUDE_ENZO_FORMAT_H_
#define ENZO_INCLUDE_ENZO_FORMAT_H_

// Must be included BEFORE any legacy `#define int` / `#define float` macros.

#if defined(ENZO_USE_STD_FORMAT)
#  include <format>
#  define ENZO_FMT_NS std
#elif defined(ENZO_USE_FMTLIB)
#  ifndef FMT_HEADER_ONLY
#    define FMT_HEADER_ONLY
#  endif
#  include <fmt/core.h>
#  include <fmt/format.h>
#  define ENZO_FMT_NS fmt
#else
#  if defined(__has_include) && __has_include(<format>) && (__cplusplus >= 202002L)
#    include <format>
#    define ENZO_USE_STD_FORMAT 1
#    define ENZO_FMT_NS std
#  else
#    ifndef FMT_HEADER_ONLY
#      define FMT_HEADER_ONLY
#    endif
#    include <fmt/core.h>
#    include <fmt/format.h>
#    define ENZO_USE_FMTLIB 1
#    define ENZO_FMT_NS fmt
#  endif
#endif

#include <cstddef>
#include <cstdio>
#include <cstring>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace enzo {

namespace detail {
#if defined(CONFIG_PFLOAT_4)
inline constexpr int coord_print_digits = 8;
#elif defined(CONFIG_PFLOAT_16)
inline constexpr int coord_print_digits = 21;
#else
inline constexpr int coord_print_digits = 14;
#endif
} // namespace detail

inline constexpr int pfloat_digits = detail::coord_print_digits;

// Type-agnostic full-precision wrapper replacing GOUTSYM and (FLOAT) casts.
template <typename T>
struct FullPrec {
  static_assert(std::is_floating_point_v<T>,
                "enzo::full_prec requires a floating-point argument");
  T value;
};

template <typename T>
constexpr FullPrec<std::remove_cv_t<T>> full_prec(T v) noexcept {
  return {v};
}

template <typename... Args>
inline std::string format(ENZO_FMT_NS::format_string<Args...> fmt, Args&&... args) {
  return ENZO_FMT_NS::format(fmt, std::forward<Args>(args)...);
}

template <typename... Args>
inline void print(std::FILE *fp, ENZO_FMT_NS::format_string<Args...> fmt, Args&&... args) {
  const std::string s = ENZO_FMT_NS::format(fmt, std::forward<Args>(args)...);
  if (!s.empty()) {
    std::fwrite(s.data(), 1, s.size(), fp);
  }
}

template <typename... Args>
inline void print(ENZO_FMT_NS::format_string<Args...> fmt, Args&&... args) {
  print(stdout, fmt, std::forward<Args>(args)...);
}

template <std::size_t N, typename... Args>
inline std::size_t format_to_buf(char (&buf)[N],
                                 ENZO_FMT_NS::format_string<Args...> fmt,
                                 Args&&... args) {
  static_assert(N > 0, "Buffer size must be > 0");
  auto res = ENZO_FMT_NS::format_to_n(buf, N - 1, fmt, std::forward<Args>(args)...);
  *res.out = '\0';
  return static_cast<std::size_t>(res.out - buf);
}

template <typename... Args>
inline std::size_t format_to_buf(char *buf, std::size_t size,
                                 ENZO_FMT_NS::format_string<Args...> fmt,
                                 Args&&... args) {
  if (buf == nullptr || size == 0) {
    return 0;
  }
  auto res = ENZO_FMT_NS::format_to_n(buf, size - 1, fmt, std::forward<Args>(args)...);
  *res.out = '\0';
  return static_cast<std::size_t>(res.out - buf);
}

template <typename... Args>
inline std::string format_error_msg(ENZO_FMT_NS::format_string<Args...> fmt, Args&&... args) {
  return ENZO_FMT_NS::format(fmt, std::forward<Args>(args)...);
}

} // namespace enzo

// Formatter specialization for enzo::FullPrec<T>
namespace ENZO_FMT_NS {
template <typename T>
struct formatter<enzo::FullPrec<T>, char> {
  constexpr auto parse(format_parse_context &ctx) {
    auto it = ctx.begin();
    if (it != ctx.end() && *it != '}') {
      // Only default `{}` is expected for FullPrec; reject unknown format specs cleanly.
      return it;
    }
    return it;
  }

  template <typename FormatContext>
  auto format(const enzo::FullPrec<T> &v, FormatContext &ctx) const {
    return format_to(ctx.out(), "{:.{}g}", v.value, enzo::pfloat_digits);
  }
};
} // namespace ENZO_FMT_NS

#undef ENZO_FMT_NS

#endif // ENZO_INCLUDE_ENZO_FORMAT_H_
