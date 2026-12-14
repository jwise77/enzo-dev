#ifndef ENZO_TESTS_UNIT_ENZO_TEST_HELPERS_H_
#define ENZO_TESTS_UNIT_ENZO_TEST_HELPERS_H_

#include "EnzoTypes.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <type_traits>

#define ENZO_TEST_REQUIRE(cond)                                                 \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace enzo::test {

template <typename A, typename B>
inline bool nearly_equal(A a, B b, std::common_type_t<A, B> scale = 1) noexcept {
  using T = std::common_type_t<A, B>;
  const T diff = std::abs(static_cast<T>(a) - static_cast<T>(b));
  const T ref = std::max({std::abs(static_cast<T>(a)), std::abs(static_cast<T>(b)), T(1)});
  return diff <= static_cast<T>(scale) * enzo::tolerance<T> * ref;
}

}  // namespace enzo::test

#define ENZO_TEST_NEAR(actual, expected, scale) \
  ENZO_TEST_REQUIRE(::enzo::test::nearly_equal((actual), (expected), (scale)))

#endif  // ENZO_TESTS_UNIT_ENZO_TEST_HELPERS_H_
