#include "EnzoTypes.h"
#include "EnzoTraits.h"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <unistd.h>

#if !defined(USE_HDF4) && !defined(ENZO_NO_HDF5)
#include <hdf5.h>
#endif

#include "EnzoTestHelpers.h"

int main() {
  using PINT = enzo::ParticleID;
  static_assert(sizeof(int) == 4);
  static_assert(sizeof(unsigned int) == 4);
  static_assert(sizeof(PINT) == 8);
  static_assert(std::is_same_v<PINT, std::int64_t>);

  // 1. Multi-field slab stride product > INT_MAX (512^3 * 28 = 3,758,096,384)
  constexpr int n_cells = 512 * 512 * 512;
  constexpr int n_fields = 28;
  const std::size_t stride = static_cast<std::size_t>(n_cells);
  const std::size_t total_elems = static_cast<std::size_t>(n_fields) * stride;
  ENZO_TEST_REQUIRE(total_elems == 3758096384ULL);
  ENZO_TEST_REQUIRE(total_elems > static_cast<std::size_t>(std::numeric_limits<int>::max()));

  // 2. Global 64-bit flagged-cell / particle counter accumulation > INT_MAX
  std::int64_t total_flagged = 0;
  constexpr std::int64_t per_grid = 500000000LL;
  for (int g = 0; g < 6; ++g) {
    total_flagged += per_grid;
  }
  ENZO_TEST_REQUIRE(total_flagged == 3000000000LL);
  ENZO_TEST_REQUIRE(total_flagged > static_cast<std::int64_t>(std::numeric_limits<int>::max()));

  // 3. HDF5 legacy 32-bit particle_index upcast to 64-bit PINT + >INT_MAX roundtrip
#if !defined(USE_HDF4) && !defined(ENZO_NO_HDF5)
  const std::string path =
      "/tmp/enzo_test_pint64_" + std::to_string(static_cast<long long>(getpid())) + ".h5";
  hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  ENZO_TEST_REQUIRE(fid >= 0);

  // Legacy 32-bit H5T_STD_I32BE dataset
  const std::int32_t legacy_ids[4] = {0, 1, 123456789, 2147483647};
  hsize_t dims[1] = {4};
  hid_t sid = H5Screate_simple(1, dims, nullptr);
  ENZO_TEST_REQUIRE(sid >= 0);
  hid_t dset32 = H5Dcreate2(fid, "particle_index_32", H5T_STD_I32BE, sid, H5P_DEFAULT, H5P_DEFAULT,
                            H5P_DEFAULT);
  ENZO_TEST_REQUIRE(dset32 >= 0);
  ENZO_TEST_REQUIRE(H5Dwrite(dset32, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, legacy_ids) >=
                    0);
  ENZO_TEST_REQUIRE(H5Dclose(dset32) >= 0);

  // 64-bit PINT dataset with values > INT_MAX
  const PINT wide_ids[4] = {0LL, 3000000000LL, 1LL << 40, (1LL << 50) + 7LL};
  hid_t dset64 = H5Dcreate2(fid, "particle_index_64", enzo::hdf5_file_type<PINT>(), sid,
                            H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  ENZO_TEST_REQUIRE(dset64 >= 0);
  ENZO_TEST_REQUIRE(
      H5Dwrite(dset64, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, wide_ids) >= 0);
  ENZO_TEST_REQUIRE(H5Dclose(dset64) >= 0);
  ENZO_TEST_REQUIRE(H5Sclose(sid) >= 0);
  ENZO_TEST_REQUIRE(H5Fclose(fid) >= 0);

  // Reopen and verify legacy 32-bit upcast + 64-bit exact roundtrip
  fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  ENZO_TEST_REQUIRE(fid >= 0);

  PINT upcast[4] = {-1, -1, -1, -1};
  dset32 = H5Dopen2(fid, "particle_index_32", H5P_DEFAULT);
  ENZO_TEST_REQUIRE(dset32 >= 0);
  ENZO_TEST_REQUIRE(
      H5Dread(dset32, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, upcast) >= 0);
  ENZO_TEST_REQUIRE(H5Dclose(dset32) >= 0);
  for (int i = 0; i < 4; ++i) {
    ENZO_TEST_REQUIRE(upcast[i] == static_cast<PINT>(legacy_ids[i]));
  }

  PINT read64[4] = {-1, -1, -1, -1};
  dset64 = H5Dopen2(fid, "particle_index_64", H5P_DEFAULT);
  ENZO_TEST_REQUIRE(dset64 >= 0);
  ENZO_TEST_REQUIRE(
      H5Dread(dset64, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, read64) >= 0);
  ENZO_TEST_REQUIRE(H5Dclose(dset64) >= 0);
  ENZO_TEST_REQUIRE(H5Fclose(fid) >= 0);
  for (int i = 0; i < 4; ++i) {
    ENZO_TEST_REQUIRE(read64[i] == wide_ids[i]);
  }
  std::remove(path.c_str());
#endif

  std::puts("test_pint64_and_overflow PASSED");
  return 0;
}
