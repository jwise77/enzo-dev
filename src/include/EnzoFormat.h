#ifndef ENZO_INCLUDE_ENZO_FORMAT_H_
#define ENZO_INCLUDE_ENZO_FORMAT_H_

// Type-safe string formatting and stdio output built on std::format / {fmt}.
// Format string validation stays compile-time in this header; formatting
// execution is type-erased and compiled once inside enzo_core (EnzoFormat.C).

#if defined(ENZO_USE_STD_FORMAT)
#include <format>
#define ENZO_FMT_NS std
#elif defined(ENZO_USE_FMTLIB)
#include <fmt/core.h>
#ifdef FMT_HEADER_ONLY
#include <fmt/format.h>
#endif
#define ENZO_FMT_NS fmt
#else
#if defined(__has_include) && __has_include(<format>) && (__cplusplus >= 202002L)
#include <format>
#define ENZO_USE_STD_FORMAT 1
#define ENZO_FMT_NS std
#else
#ifndef FMT_HEADER_ONLY
#define FMT_HEADER_ONLY
#endif
#include <fmt/core.h>
#include <fmt/format.h>
#define ENZO_USE_FMTLIB 1
#define ENZO_FMT_NS fmt
#endif
#endif

#include <cstddef>
#include <cstdio>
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
}  // namespace detail

inline constexpr int pfloat_digits = detail::coord_print_digits;

namespace detail {

// Out-of-line type-erased formatting entrypoints implemented in EnzoFormat.C.
std::string vformat_impl(std::string_view fmt, ENZO_FMT_NS::format_args args);
void vprint_impl(std::FILE *fp, std::string_view fmt, ENZO_FMT_NS::format_args args);
std::size_t vformat_to_buf_impl(char *buf, std::size_t size, std::string_view fmt,
                                ENZO_FMT_NS::format_args args);
std::size_t format_full_prec_value(char *buf, std::size_t cap, float val, int digits) noexcept;
std::size_t format_full_prec_value(char *buf, std::size_t cap, double val, int digits) noexcept;
std::size_t format_full_prec_value(char *buf, std::size_t cap, long double val,
                                   int digits) noexcept;

template <typename T>
using remove_cvref_t = std::remove_cv_t<std::remove_reference_t<T>>;

template <typename T, bool IsEnum = std::is_enum_v<remove_cvref_t<T>>>
struct adapted_type_impl {
  using U = remove_cvref_t<T>;
  using type = std::conditional_t<std::is_same_v<U, char *> || std::is_same_v<U, const char *> ||
                                      std::is_same_v<U, char[]> || std::is_same_v<U, const char[]>,
                                  const char *, T>;
};

template <typename T>
struct adapted_type_impl<T, true> {
  using type = std::underlying_type_t<remove_cvref_t<T>>;
};

template <typename T>
using adapted_t = typename adapted_type_impl<T>::type;

// Adapts enum values to their underlying integer type, null C strings to "(null)", and char
// arrays to const char * pointers before passing arguments to std::format / {fmt}.
template <typename T>
inline decltype(auto) adapt_arg(T &&v) noexcept {
  using U = remove_cvref_t<T>;
  if constexpr (std::is_enum_v<U>) {
    return static_cast<std::underlying_type_t<U>>(v);
  } else if constexpr (std::is_same_v<U, char *> || std::is_same_v<U, const char *>) {
    return (v != nullptr) ? static_cast<const char *>(v) : "(null)";
  } else if constexpr (std::is_same_v<U, char[]> || std::is_same_v<U, const char[]>) {
    return static_cast<const char *>(v);
  } else {
    return std::forward<T>(v);
  }
}

// Extracts a std::string_view from std::format or {fmt} (v9 and v10+) format-string wrappers.
template <typename FmtStr>
inline std::string_view format_string_view(const FmtStr &fmt) noexcept {
#if defined(ENZO_USE_STD_FORMAT)
  const auto sv = fmt.get();
#elif defined(FMT_VERSION) && FMT_VERSION >= 100000
  const auto sv = fmt.get();
#else
  const fmt::string_view sv = fmt;
#endif
  return std::string_view(sv.data(), sv.size());
}

// Trampolines materialize adapted arguments as named lvalues so
// std::make_format_args (DR P2905) binds cleanly for both lvalues and rvalues.
template <typename... Ts>
inline std::string call_vformat(std::string_view fmt, const Ts &...args) {
  return vformat_impl(fmt, ENZO_FMT_NS::make_format_args(args...));
}

template <typename... Ts>
inline void call_vprint(std::FILE *fp, std::string_view fmt, const Ts &...args) {
  vprint_impl(fp, fmt, ENZO_FMT_NS::make_format_args(args...));
}

template <typename... Ts>
inline std::size_t call_vformat_to_buf(char *buf, std::size_t size, std::string_view fmt,
                                       const Ts &...args) {
  return vformat_to_buf_impl(buf, size, fmt, ENZO_FMT_NS::make_format_args(args...));
}

}  // namespace detail

// Type-agnostic full-precision wrapper replacing GOUTSYM and (FLOAT) casts.
template <typename T>
struct FullPrec {
  static_assert(std::is_floating_point_v<T>, "enzo::full_prec requires a floating-point argument");
  T value;
};

template <typename T>
constexpr FullPrec<std::remove_cv_t<T>> full_prec(T v) noexcept {
  return {v};
}

template <typename... Args>
inline std::string format(ENZO_FMT_NS::format_string<detail::adapted_t<Args>...> fmt,
                          Args &&...args) {
  return detail::call_vformat(detail::format_string_view(fmt),
                              detail::adapt_arg(std::forward<Args>(args))...);
}

template <typename... Args>
inline void print(std::FILE *fp, ENZO_FMT_NS::format_string<detail::adapted_t<Args>...> fmt,
                  Args &&...args) {
  detail::call_vprint(fp, detail::format_string_view(fmt),
                      detail::adapt_arg(std::forward<Args>(args))...);
}

template <typename... Args>
inline void print(ENZO_FMT_NS::format_string<detail::adapted_t<Args>...> fmt, Args &&...args) {
  enzo::print(stdout, fmt, std::forward<Args>(args)...);
}

// Fixed-size array overload forwarding buffer length N to bounded type-erased formatting.
template <std::size_t N, typename... Args>
inline std::size_t format_to_buf(char (&buf)[N],
                                 ENZO_FMT_NS::format_string<detail::adapted_t<Args>...> fmt,
                                 Args &&...args) {
  static_assert(N > 0, "Buffer size must be > 0");
  return detail::call_vformat_to_buf(buf, N, detail::format_string_view(fmt),
                                     detail::adapt_arg(std::forward<Args>(args))...);
}

template <typename... Args>
inline std::size_t format_to_buf(char *buf, std::size_t size,
                                 ENZO_FMT_NS::format_string<detail::adapted_t<Args>...> fmt,
                                 Args &&...args) {
  return detail::call_vformat_to_buf(buf, size, detail::format_string_view(fmt),
                                     detail::adapt_arg(std::forward<Args>(args))...);
}

template <typename... Args>
inline std::string format_error_msg(ENZO_FMT_NS::format_string<detail::adapted_t<Args>...> fmt,
                                    Args &&...args) {
  return detail::call_vformat(detail::format_string_view(fmt),
                              detail::adapt_arg(std::forward<Args>(args))...);
}

// Bounded, overlap-safe string copy and concatenation helpers (compiled in EnzoFormat.C).
// Passing a raw `char *` without an explicit capacity fails to compile.
std::size_t copy_str(char *dst, std::size_t cap, const char *src);

template <std::size_t N>
inline std::size_t copy_str(char (&dst)[N], const char *src) {
  return copy_str(dst, N, src);
}

std::size_t append_str(char *dst, std::size_t cap, const char *src);

template <std::size_t N>
inline std::size_t append_str(char (&dst)[N], const char *src) {
  return append_str(dst, N, src);
}

}  // namespace enzo

// Formatter specialization for enzo::FullPrec<T>
namespace ENZO_FMT_NS {
template <typename T>
struct formatter<enzo::FullPrec<T>, char> {
  int width = 0;
  char align = '>';

  // Parses optional alignment ('<', '>', '^') and decimal field width for FullPrec<T>.
  constexpr auto parse(format_parse_context &ctx) {
    auto it = ctx.begin();
    if (it != ctx.end() && (*it == '<' || *it == '>' || *it == '^')) {
      align = *it++;
    }
    while (it != ctx.end() && *it >= '0' && *it <= '9') {
      width = width * 10 + (*it - '0');
      ++it;
    }
    return it;
  }

  // Formats v.value with enzo::pfloat_digits significant digits and the parsed alignment/width.
  template <typename FormatContext>
  auto format(const enzo::FullPrec<T> &v, FormatContext &ctx) const {
    char buf[64];
    const std::size_t n =
        enzo::detail::format_full_prec_value(buf, sizeof(buf), v.value, enzo::pfloat_digits);
    const std::size_t pad = (width > 0 && static_cast<std::size_t>(width) > n)
                                ? (static_cast<std::size_t>(width) - n)
                                : 0;
    const std::size_t left_pad = (align == '<') ? 0 : ((align == '^') ? (pad / 2) : pad);
    const std::size_t right_pad = pad - left_pad;
    auto out = ctx.out();
    for (std::size_t i = 0; i < left_pad; ++i) {
      *out++ = ' ';
    }
    for (std::size_t i = 0; i < n; ++i) {
      *out++ = buf[i];
    }
    for (std::size_t i = 0; i < right_pad; ++i) {
      *out++ = ' ';
    }
    return out;
  }
};
}  // namespace ENZO_FMT_NS

#undef ENZO_FMT_NS

#endif  // ENZO_INCLUDE_ENZO_FORMAT_H_
