#if !defined(USE_HDF4) && !defined(ENZO_NO_HDF5)
#include <hdf5.h>
#endif

#include "EnzoTypes.h"
#include "EnzoTraits.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <type_traits>

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

int main() {
  // 1. Verify precision sizes and bit constants match CMake options
#if defined(CONFIG_BFLOAT_4)
  static_assert(std::is_same_v<enzo::Real, float>);
  static_assert(enzo::real_bits == 32);
  REQUIRE(enzo::real_epsilon == 1e-6f);
#elif defined(CONFIG_BFLOAT_8)
  static_assert(std::is_same_v<enzo::Real, double>);
  static_assert(enzo::real_bits == 64);
  REQUIRE(enzo::real_epsilon == 1e-12);
#endif

#if defined(CONFIG_PFLOAT_4)
  static_assert(std::is_same_v<enzo::Coord, float>);
  static_assert(enzo::coord_bits == 32);
  static_assert(enzo::coord_print_digits == 8);
  REQUIRE(enzo::coord_epsilon == 1e-6f);
#elif defined(CONFIG_PFLOAT_8)
  static_assert(std::is_same_v<enzo::Coord, double>);
  static_assert(enzo::coord_bits == 64);
  static_assert(enzo::coord_print_digits == 14);
  REQUIRE(enzo::coord_epsilon == 1e-12);
#elif defined(CONFIG_PFLOAT_16)
  static_assert(std::is_same_v<enzo::Coord, long double>);
  static_assert(enzo::coord_bits == 128);
  static_assert(enzo::coord_print_digits == 21);
  REQUIRE(enzo::coord_epsilon == 1e-16L);
#endif

#if defined(SMALL_INTS)
  static_assert(std::is_same_v<enzo::Int, std::int32_t>);
  static_assert(std::is_same_v<enzo::UInt, std::uint32_t>);
  static_assert(enzo::int_bits == 32);
#elif defined(LARGE_INTS)
  static_assert(sizeof(enzo::Int) == 8);
  static_assert(sizeof(enzo::UInt) == 8);
  static_assert(enzo::int_bits == 64);
#endif

#if defined(CONFIG_PINT_4)
  static_assert(std::is_same_v<enzo::ParticleID, std::int32_t>);
  static_assert(enzo::pint_bits == 32);
#elif defined(CONFIG_PINT_8)
  static_assert(sizeof(enzo::ParticleID) == 8);
  static_assert(enzo::pint_bits == 64);
#endif

  // 2. Verify math helpers and 80/128-bit precision preservation
  REQUIRE(enzo::min(3, 5.5) == 3.0);
  REQUIRE(enzo::max(3, 5.5) == 5.5);
  REQUIRE(enzo::sign(2.5) == 1);
  REQUIRE(enzo::sign(-2.5) == -1);
  REQUIRE(enzo::nint(3.6) == 4);
  REQUIRE(enzo::nint(-3.6) == -4);
  REQUIRE(enzo::abs(-7.25) == 7.25);

  long double intpart = 0.0L;
  long double frac = enzo::modf(1.0L + 1e-17L, &intpart);
  REQUIRE(intpart == 1.0L);
  REQUIRE(std::fabs(frac - 1e-17L) < 1e-18L);

  long double base = 1.0L + 1e-17L;
  long double p = enzo::pow(base, 2);
  REQUIRE(p > 1.0L + 1.5e-17L);

  static_assert(std::is_same_v<decltype(enzo::pow(2.0f, 3.0f)), float>);
  static_assert(std::is_same_v<decltype(enzo::pow(2, 3)), double>);
  static_assert(std::is_same_v<decltype(enzo::sqrt(9.0f)), float>);
  static_assert(std::is_same_v<decltype(enzo::sqrt(9)), double>);
  REQUIRE(enzo::pow(2.0f, 3.0f) == 8.0f);
  REQUIRE(enzo::sqrt(9.0f) == 3.0f);

  // 3. Verify MPI datatype traits
#ifdef USE_MPI
  REQUIRE(enzo::mpi_type<float>() == MPI_FLOAT);
  REQUIRE(enzo::mpi_type<double>() == MPI_DOUBLE);
  REQUIRE(enzo::mpi_type<long double>() == MPI_LONG_DOUBLE);
  REQUIRE(enzo::mpi_type<std::int32_t>() == MPI_INT32_T);
  REQUIRE(enzo::mpi_type<std::int64_t>() == MPI_INT64_T);
  REQUIRE(enzo::mpi_type<long long>() == MPI_LONG_LONG_INT);
  REQUIRE(enzo::mpi_type<enzo::Real>() != MPI_DATATYPE_NULL);
  REQUIRE(enzo::mpi_type<enzo::Coord>() != MPI_DATATYPE_NULL);
  REQUIRE(enzo::mpi_type<enzo::Int>() != MPI_DATATYPE_NULL);
  REQUIRE(enzo::mpi_type<enzo::ParticleID>() != MPI_DATATYPE_NULL);
  REQUIRE(enzo::mpi_count(42) == 42);
#endif

  // 4. Verify HDF5 datatype traits
#if !defined(USE_HDF4) && !defined(ENZO_NO_HDF5)
  REQUIRE(enzo::hdf5_mem_type<float>() == H5T_NATIVE_FLOAT);
  REQUIRE(enzo::hdf5_mem_type<double>() == H5T_NATIVE_DOUBLE);
  REQUIRE(enzo::hdf5_mem_type<long double>() == H5T_NATIVE_LDOUBLE);
  REQUIRE(enzo::hdf5_file_type<float>() == H5T_IEEE_F32BE);
  REQUIRE(enzo::hdf5_file_type<double>() == H5T_IEEE_F64BE);
  REQUIRE(enzo::hdf5_mem_type<enzo::Real>() >= 0);
  REQUIRE(enzo::hdf5_mem_type<enzo::Coord>() >= 0);
  REQUIRE(enzo::hdf5_mem_type<enzo::Int>() >= 0);
  REQUIRE(enzo::hdf5_mem_type<enzo::ParticleID>() >= 0);
#if defined(CONFIG_BFLOAT_4) && !defined(COMPACT_IO)
  REQUIRE(enzo::hdf5_file_real_type() == H5T_IEEE_F64BE);
#else
  REQUIRE(enzo::hdf5_file_real_type() == enzo::hdf5_file_type<enzo::Real>());
#endif
#endif

  std::puts("test_enzo_types PASSED");
  return 0;
}
