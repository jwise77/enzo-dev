#include "EnzoFormat.h"

#include <cstring>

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

void vprint_impl(std::FILE *fp, std::string_view fmt, ENZO_FMT_NS::format_args args) {
  if (fp == nullptr) {
    return;
  }
  const std::string s = vformat_impl(fmt, args);
  if (!s.empty()) {
    std::fwrite(s.data(), 1, s.size(), fp);
  }
}

std::size_t vformat_to_buf_impl(char *buf, std::size_t size, std::string_view fmt,
                                ENZO_FMT_NS::format_args args) {
  if (buf == nullptr || size == 0) {
    return 0;
  }
  const std::string s = vformat_impl(fmt, args);
  const std::size_t max_len = size - 1;
  const std::size_t n = (s.size() < max_len) ? s.size() : max_len;
  if (n > 0) {
    std::memcpy(buf, s.data(), n);
  }
  buf[n] = '\0';
  return n;
}

}  // namespace detail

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
