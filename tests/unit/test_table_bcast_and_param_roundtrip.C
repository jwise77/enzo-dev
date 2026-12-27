#include "EnzoFormat.h"
#include "EnzoHydroConfig.h"
#include "EnzoParamIO.h"
#include "EnzoTableBroadcast.h"
#include "EnzoTypes.h"

#include "macros_and_parameters.h"
#include "EnzoTraits.h"
#include "ParticleAttributeHandler.h"

class ActiveParticleType {
 public:
  virtual ~ActiveParticleType() = default;
};

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <unistd.h>

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "EnzoParamIO.h"
#include "EnzoTestHelpers.h"

namespace {

void test_typed_broadcasts() {
  const bool root = enzo::is_mpi_root();

  bool bval = root ? true : false;
  enzo::bcast_value(bval);
  ENZO_TEST_REQUIRE(bval == true);

  std::int32_t i32 = root ? -7654321 : 0;
  enzo::bcast_value(i32);
  ENZO_TEST_REQUIRE(i32 == -7654321);

  std::int64_t i64 = root ? 9876543210123LL : 0;
  enzo::bcast_value(i64);
  ENZO_TEST_REQUIRE(i64 == 9876543210123LL);

  decltype(0L) lval = root ? 1234567L : 0L;
  enzo::bcast_value(lval);
  ENZO_TEST_REQUIRE(lval == 1234567L);

  enzo::Real rval = root ? static_cast<enzo::Real>(3.25) : static_cast<enzo::Real>(0.0);
  enzo::bcast_value(rval);
  ENZO_TEST_NEAR(rval, static_cast<enzo::Real>(3.25), static_cast<enzo::Real>(1.0));

  enzo::Coord cval = root ? static_cast<enzo::Coord>(0.875) : static_cast<enzo::Coord>(0.0);
  enzo::bcast_value(cval);
  ENZO_TEST_NEAR(cval, static_cast<enzo::Coord>(0.875), static_cast<enzo::Coord>(1.0));

  // Fixed array broadcast
  enzo::Real arr[4] = {0, 0, 0, 0};
  if (root) {
    arr[0] = static_cast<enzo::Real>(1.5);
    arr[1] = static_cast<enzo::Real>(-2.5);
    arr[2] = static_cast<enzo::Real>(4.25);
    arr[3] = static_cast<enzo::Real>(8.75);
  }
  enzo::bcast_array(arr, 4);
  ENZO_TEST_NEAR(arr[0], static_cast<enzo::Real>(1.5), static_cast<enzo::Real>(1.0));
  ENZO_TEST_NEAR(arr[3], static_cast<enzo::Real>(8.75), static_cast<enzo::Real>(1.0));

  // Allocated array broadcast (non-zero and zero counts)
  int *dyn = nullptr;
  if (root) {
    dyn = new int[3];
    dyn[0] = 11;
    dyn[1] = 22;
    dyn[2] = 33;
  }
  enzo::bcast_alloc_array(dyn, 3);
  ENZO_TEST_REQUIRE(dyn != nullptr);
  ENZO_TEST_REQUIRE(dyn[0] == 11 && dyn[1] == 22 && dyn[2] == 33);
  delete[] dyn;

  int *empty_dyn = nullptr;
  enzo::bcast_alloc_array(empty_dyn, 0);
  ENZO_TEST_REQUIRE(empty_dyn == nullptr);

  // Vector & string broadcasts
  std::vector<double> vec;
  if (root) {
    vec = {1.25, 2.5, 5.0, 10.0};
  }
  enzo::bcast_vector(vec);
  ENZO_TEST_REQUIRE(vec.size() == 4);
  ENZO_TEST_NEAR(vec[2], 5.0, 1.0);

  std::string msg = root ? "EnzoRank0Payload" : "";
  enzo::bcast_string(msg);
  ENZO_TEST_REQUIRE(msg == "EnzoRank0Payload");
}

void test_rank0_text_file_and_reader() {
  const bool root = enzo::is_mpi_root();
  std::string path;
  if (root) {
    char buf[128] = {0};
    enzo::format_to_buf(buf, "/tmp/enzo_unit_table_bcast_{}_{}.dat", enzo::mpi_size(),
                        static_cast<long>(getpid()));
    path = buf;
    std::FILE *fp = std::fopen(path.c_str(), "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    std::fputs("# Header comment line 1\n", fp);
    std::fputs("# 3 2\n", fp);
    std::fputs("# extra comment\n", fp);
    std::fputs("NumberOfDensityPoints = 2\n", fp);
    std::fputs("1.5  2.5\n3.5  4.5\n", fp);
    std::fclose(fp);
  }
  enzo::bcast_string(path);

  // Existence check (rank 0 only opens file)
  ENZO_TEST_REQUIRE(enzo::file_exists_rank0_bcast(path.c_str()) == true);
  ENZO_TEST_REQUIRE(enzo::file_exists_rank0_bcast("/tmp/enzo_unit_nonexistent_file_99999.dat") ==
                    false);

  // Rank-0 read & broadcast
  std::string contents;
  ENZO_TEST_REQUIRE(enzo::read_text_file_rank0_bcast(path.c_str(), contents) == true);
  if (root) {
    std::remove(path.c_str());
  }

  // Synchronous missing-file failure without MPI deadlock
  std::string missing_contents = "stale";
  ENZO_TEST_REQUIRE(enzo::read_text_file_rank0_bcast("/tmp/enzo_unit_nonexistent_file_99999.dat",
                                                     missing_contents) == false);
  ENZO_TEST_REQUIRE(missing_contents.empty());

  // MemoryLineReader operations on the broadcast buffer
  enzo::MemoryLineReader reader(contents);
  char line[256] = {0};
  ENZO_TEST_REQUIRE(reader.getline(line, sizeof(line)));
  ENZO_TEST_REQUIRE(std::strncmp(line, "# Header comment", 16) == 0);
  ENZO_TEST_REQUIRE(reader.getline(line, sizeof(line)));
  int n1 = 0, n2 = 0;
  ENZO_TEST_REQUIRE(line[0] == '#' && enzo::scan_values(line + 1, n1, n2) == 2);
  ENZO_TEST_REQUIRE(n1 == 3 && n2 == 2);

  reader.skip_comment_lines('#');

  // scan_param_line rollback on mismatch, then match
  int ndens = 0;
  ENZO_TEST_REQUIRE(reader.scan_param_line("WrongKey", ndens) == 0);
  ENZO_TEST_REQUIRE(ndens == 0);
  ENZO_TEST_REQUIRE(reader.scan_param_line("NumberOfDensityPoints", ndens) == 1);
  ENZO_TEST_REQUIRE(ndens == 2);

  // Multi-line whitespace-delimited token scanning
  enzo::Real a = 0, b = 0, c = 0, d = 0;
  ENZO_TEST_REQUIRE(reader.scan_tokens(a, b, c, d) == 4);
  ENZO_TEST_NEAR(a, static_cast<enzo::Real>(1.5), static_cast<enzo::Real>(1.0));
  ENZO_TEST_NEAR(b, static_cast<enzo::Real>(2.5), static_cast<enzo::Real>(1.0));
  ENZO_TEST_NEAR(c, static_cast<enzo::Real>(3.5), static_cast<enzo::Real>(1.0));
  ENZO_TEST_NEAR(d, static_cast<enzo::Real>(4.5), static_cast<enzo::Real>(1.0));
  ENZO_TEST_REQUIRE(reader.scan_tokens(a) == 0);

  // Rewind verification
  reader.rewind();
  ENZO_TEST_REQUIRE(reader.getline(line, sizeof(line)));
  ENZO_TEST_REQUIRE(std::strncmp(line, "# Header comment", 16) == 0);
}

void test_param_writer_reader_roundtrip() {
  std::FILE *fp = std::tmpfile();
  ENZO_TEST_REQUIRE(fp != nullptr);

  const enzo::Real gamma_in = static_cast<enzo::Real>(5.0 / 3.0);
  const enzo::Coord time_in = static_cast<enzo::Coord>(0.123456789012345);
  const int dims_in[3] = {16, 32, 64};
  const enzo::Coord edges_in[3] = {static_cast<enzo::Coord>(0.0), static_cast<enzo::Coord>(0.5),
                                   static_cast<enzo::Coord>(1.0)};
  const enzo::Real mass_lo = static_cast<enzo::Real>(10.5);
  const enzo::Real mass_hi = static_cast<enzo::Real>(300.25);
  char uuid_buf[64] = {};
  enzo::copy_str(uuid_buf, "test-uuid-01234");
  const char *null_str = nullptr;

  enzo::write_param(fp, "Gamma", gamma_in);
  enzo::write_param_full(fp, "InitialTime", time_in);
  enzo::write_param(fp, "MetaDataSimulationUUID", uuid_buf);
  enzo::write_param_if_set(fp, "OptionalMissingDir", null_str);
  enzo::write_param_if_set(fp, "OptionalPresentDir", "DD0001");
  enzo::write_param_array(fp, "TopGridDimensions", dims_in);
  enzo::write_param_array(fp, "DomainRightEdge", edges_in, 3);
  enzo::write_param_multi(fp, "PopIIIMassRange", mass_lo, mass_hi);
  enzo::write_param_indexed(fp, "DataLabel", static_cast<int>(2), "TotalEnergy");
  enzo::write_param_indexed_full(fp, "TimeActionTime", static_cast<int>(1), time_in);
  enzo::write_param_indexed_array(fp, "StaticRefineRegionLeftEdge", static_cast<int>(0), edges_in);

  ENZO_TEST_REQUIRE(std::fseek(fp, 0, SEEK_SET) == 0);

  enzo::Real gamma_out = 0;
  enzo::Coord time_out = 0;
  char uuid_out[64] = {0};
  char opt_missing[64] = {0};
  char opt_present[64] = {0};
  int dims_out[3] = {0, 0, 0};
  enzo::Coord edges_out[3] = {0, 0, 0};
  enzo::Real mass_lo_out = 0, mass_hi_out = 0;
  int label_idx = -1;
  char label_out[64] = {0};
  enzo::Coord action_times[4] = {0, 0, 0, 0};
  enzo::Coord static_left[2][3] = {};

  char line[512] = {0};
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    enzo::read_param(line, "Gamma", gamma_out);
    enzo::read_param(line, "InitialTime", time_out);
    enzo::read_param(line, "MetaDataSimulationUUID", uuid_out);
    enzo::read_param(line, "OptionalMissingDir", opt_missing);
    enzo::read_param(line, "OptionalPresentDir", opt_present);
    enzo::read_param_array(line, "TopGridDimensions", dims_out);
    enzo::read_param_array(line, "DomainRightEdge", edges_out);
    enzo::read_param_multi(line, "PopIIIMassRange", mass_lo_out, mass_hi_out);
    enzo::read_param_indexed_str(line, "DataLabel", label_idx, label_out, sizeof(label_out));
    enzo::read_param_indexed(line, "TimeActionTime", action_times);
    enzo::read_param_indexed_array(line, "StaticRefineRegionLeftEdge", static_left);
  }
  std::fclose(fp);

  ENZO_TEST_NEAR(gamma_out, gamma_in, static_cast<enzo::Real>(1.0));
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(time_out - time_in)) < 1e-6);
  ENZO_TEST_REQUIRE(std::strcmp(uuid_out, "test-uuid-01234") == 0);
  ENZO_TEST_REQUIRE(opt_missing[0] == '\0');
  ENZO_TEST_REQUIRE(std::strcmp(opt_present, "DD0001") == 0);
  ENZO_TEST_REQUIRE(dims_out[0] == 16 && dims_out[1] == 32 && dims_out[2] == 64);
  ENZO_TEST_NEAR(edges_out[1], static_cast<enzo::Coord>(0.5), static_cast<enzo::Coord>(1.0));
  ENZO_TEST_NEAR(mass_lo_out, mass_lo, static_cast<enzo::Real>(10.0));
  ENZO_TEST_NEAR(mass_hi_out, mass_hi, static_cast<enzo::Real>(300.0));
  ENZO_TEST_REQUIRE(label_idx == 2 && std::strcmp(label_out, "TotalEnergy") == 0);
  ENZO_TEST_REQUIRE(std::fabs(static_cast<double>(action_times[1] - time_in)) < 1e-6);
  ENZO_TEST_NEAR(static_left[0][2], static_cast<enzo::Coord>(1.0), static_cast<enzo::Coord>(1.0));
}

void test_particle_splitter_per_axis_params() {
  // Verify legacy 1D cubic parsing and per-axis 2D parsing/serialization round-trip.
  constexpr int kMaxDim = 3;
  constexpr int kMaxIter = 4;

  enzo::Real frac[kMaxDim][kMaxIter];
  enzo::Real region[kMaxDim][kMaxIter];
  for (int d = 0; d < kMaxDim; ++d) {
    for (int i = 0; i < kMaxIter; ++i) {
      frac[d][i] = static_cast<enzo::Real>(1.0);
      region[d][i] = static_cast<enzo::Real>(-1.0);
    }
  }

  // Legacy unindexed lines populate all axes equally.
  const char *legacy_frac = "ParticleSplitterFraction = 0.8 0.5 0.25 0.125\n";
  const char *legacy_reg = "ParticleSplitterCenterRegion = 0.4 0.2 0.1 0.05\n";
  enzo::Real legacy_vals[kMaxIter] = {0, 0, 0, 0};
  ENZO_TEST_REQUIRE(enzo::read_param_array(legacy_frac, "ParticleSplitterFraction", legacy_vals));
  for (int d = 0; d < kMaxDim; ++d) {
    for (int i = 0; i < kMaxIter; ++i) {
      frac[d][i] = legacy_vals[i];
    }
  }
  ENZO_TEST_REQUIRE(
      enzo::read_param_array(legacy_reg, "ParticleSplitterCenterRegion", legacy_vals));
  for (int d = 0; d < kMaxDim; ++d) {
    for (int i = 0; i < kMaxIter; ++i) {
      region[d][i] = legacy_vals[i];
    }
  }
  for (int d = 0; d < kMaxDim; ++d) {
    ENZO_TEST_NEAR(frac[d][1], static_cast<enzo::Real>(0.5), static_cast<enzo::Real>(1.0));
    ENZO_TEST_NEAR(region[d][2], static_cast<enzo::Real>(0.1), static_cast<enzo::Real>(1.0));
  }

  // Per-axis write + read round-trip with distinct rectangular extents.
  const enzo::Real rect_frac[kMaxDim][kMaxIter] = {
      {static_cast<enzo::Real>(0.9), static_cast<enzo::Real>(0.7), static_cast<enzo::Real>(0.5),
       static_cast<enzo::Real>(0.3)},
      {static_cast<enzo::Real>(0.6), static_cast<enzo::Real>(0.4), static_cast<enzo::Real>(0.2),
       static_cast<enzo::Real>(0.1)},
      {static_cast<enzo::Real>(0.8), static_cast<enzo::Real>(0.5), static_cast<enzo::Real>(0.25),
       static_cast<enzo::Real>(0.125)},
  };
  const enzo::Real rect_reg[kMaxDim][kMaxIter] = {
      {static_cast<enzo::Real>(0.3), static_cast<enzo::Real>(0.2), static_cast<enzo::Real>(0.1),
       static_cast<enzo::Real>(-1.0)},
      {static_cast<enzo::Real>(0.5), static_cast<enzo::Real>(0.25), static_cast<enzo::Real>(-1.0),
       static_cast<enzo::Real>(-1.0)},
      {static_cast<enzo::Real>(0.15), static_cast<enzo::Real>(0.08), static_cast<enzo::Real>(0.04),
       static_cast<enzo::Real>(0.02)},
  };

  std::FILE *fp = std::tmpfile();
  ENZO_TEST_REQUIRE(fp != nullptr);
  for (int d = 0; d < kMaxDim; ++d) {
    enzo::write_param_indexed_array(fp, "ParticleSplitterFraction", static_cast<int>(d),
                                    rect_frac[d]);
    enzo::write_param_indexed_array(fp, "ParticleSplitterCenterRegion", static_cast<int>(d),
                                    rect_reg[d]);
  }
  ENZO_TEST_REQUIRE(std::fseek(fp, 0, SEEK_SET) == 0);

  enzo::Real frac_out[kMaxDim][kMaxIter] = {};
  enzo::Real reg_out[kMaxDim][kMaxIter] = {};
  char line[512] = {0};
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    enzo::read_param_indexed_array(line, "ParticleSplitterFraction", frac_out);
    enzo::read_param_indexed_array(line, "ParticleSplitterCenterRegion", reg_out);
  }
  std::fclose(fp);

  for (int d = 0; d < kMaxDim; ++d) {
    for (int i = 0; i < kMaxIter; ++i) {
      ENZO_TEST_NEAR(frac_out[d][i], rect_frac[d][i], static_cast<enzo::Real>(1.0));
      ENZO_TEST_NEAR(reg_out[d][i], rect_reg[d][i], static_cast<enzo::Real>(1.0));
    }
  }
}

struct MockVectorParticle : public ActiveParticleType {
  std::vector<enzo::Real> history;
};

void test_vector_attribute_handler() {
  VectorHandler<MockVectorParticle, enzo::Real, &MockVectorParticle::history> handler("history");
  ENZO_TEST_REQUIRE(handler.IsVectorAttribute());

  MockVectorParticle src[3];
  src[0].history = {};
  src[1].history = {static_cast<enzo::Real>(1.5), static_cast<enzo::Real>(2.25)};
  src[2].history = {static_cast<enzo::Real>(10.0), static_cast<enzo::Real>(20.0),
                    static_cast<enzo::Real>(30.0), static_cast<enzo::Real>(40.0)};

  int total_bytes = 0;
  int max_len = 0;
  for (int i = 0; i < 3; ++i) {
    ActiveParticleType *ap = &src[i];
    total_bytes += handler.GetInstanceSize(ap);
    const int vlen = handler.GetVectorLength(ap);
    if (vlen > max_len) {
      max_len = vlen;
    }
  }
  ENZO_TEST_REQUIRE(max_len == 4);

  // 1. Dynamic MPI buffer pack/unpack round-trip.
  std::vector<char> dyn_buf(static_cast<std::size_t>(total_bytes), 0);
  char *wptr = dyn_buf.data();
  int written = 0;
  for (int i = 0; i < 3; ++i) {
    written += handler.GetAttribute(&wptr, &src[i]);
  }
  ENZO_TEST_REQUIRE(written == total_bytes);
  ENZO_TEST_REQUIRE(wptr == dyn_buf.data() + total_bytes);

  MockVectorParticle dst[3];
  char *rptr = dyn_buf.data();
  for (int i = 0; i < 3; ++i) {
    handler.SetAttribute(&rptr, &dst[i]);
    ENZO_TEST_REQUIRE(dst[i].history.size() == src[i].history.size());
    for (std::size_t j = 0; j < src[i].history.size(); ++j) {
      ENZO_TEST_NEAR(dst[i].history[j], src[i].history[j], static_cast<enzo::Real>(1.0));
    }
  }
  ENZO_TEST_REQUIRE(rptr == dyn_buf.data() + total_bytes);

  // 2. Padded 2D HDF5 buffer pack/unpack with sentinel stripping.
  const int padded_len = max_len;
  std::vector<char> pad_buf(static_cast<std::size_t>(3 * padded_len) * sizeof(enzo::Real), 0);
  char *pw = pad_buf.data();
  for (int i = 0; i < 3; ++i) {
    handler.PackPaddedVector(&pw, &src[i], padded_len, -1.0);
  }
  ENZO_TEST_REQUIRE(pw == pad_buf.data() + pad_buf.size());

  MockVectorParticle h5_dst[3];
  char *pr = pad_buf.data();
  for (int i = 0; i < 3; ++i) {
    handler.UnpackPaddedVector(&pr, &h5_dst[i], padded_len, -1.0);
    ENZO_TEST_REQUIRE(h5_dst[i].history.size() == src[i].history.size());
    for (std::size_t j = 0; j < src[i].history.size(); ++j) {
      ENZO_TEST_NEAR(h5_dst[i].history[j], src[i].history[j], static_cast<enzo::Real>(1.0));
    }
  }
  ENZO_TEST_REQUIRE(pr == pad_buf.data() + pad_buf.size());
}

void test_param_io_error_checks() {
  double dval = 42.5;
  ENZO_TEST_REQUIRE(enzo::read_param("TestDouble = NaN\n", "TestDouble", dval) == 0);
  ENZO_TEST_REQUIRE(dval == 42.5);
  ENZO_TEST_REQUIRE(enzo::read_param("TestDouble = inf\n", "TestDouble", dval) == 0);
  ENZO_TEST_REQUIRE(dval == 42.5);
  ENZO_TEST_REQUIRE(enzo::read_param("TestDouble = 1e4000\n", "TestDouble", dval) == 0);
  ENZO_TEST_REQUIRE(dval == 42.5);
  ENZO_TEST_REQUIRE(enzo::read_param("TestDouble = 1e-4000\n", "TestDouble", dval) == 1);
  ENZO_TEST_REQUIRE(dval == 0.0);
  dval = 42.5;

  float fval = 1.5f;
  ENZO_TEST_REQUIRE(enzo::read_param("TestFloat = 1e50\n", "TestFloat", fval) == 0);
  ENZO_TEST_REQUIRE(fval == 1.5f);

  std::int32_t ival32 = 7;
  ENZO_TEST_REQUIRE(enzo::read_param("TestInt = 99999999999999999999\n", "TestInt", ival32) == 0);
  ENZO_TEST_REQUIRE(ival32 == 7);

  char buf[6] = "init";
  ENZO_TEST_REQUIRE(enzo::read_param_str("StrKey = too_long_value\n", "StrKey", buf, sizeof(buf)) ==
                    0);
  ENZO_TEST_REQUIRE(std::strcmp(buf, "init") == 0);
  ENZO_TEST_REQUIRE(enzo::read_param_str("StrKey = exact\n", "StrKey", buf, sizeof(buf)) == 1);
  ENZO_TEST_REQUIRE(std::strcmp(buf, "exact") == 0);

  if (enzo::is_mpi_root()) {
    enzo::print("  [PASS] test_param_io_error_checks\n");
  }
}

void test_param_section_alignment_and_roundtrip() {
  std::FILE *fp = std::tmpfile();
  ENZO_TEST_REQUIRE(fp != nullptr);

  // Empty section must emit nothing.
  {
    enzo::ParamSection empty_sec(fp, "Should Not Appear");
    empty_sec.write_if_set("UnsetKey", nullptr);
  }

  // Non-empty section must emit banner, aligned '=' signs, and round-trip cleanly.
  const double vec[3] = {1.25, -2.5, 3.75};
  const double expected_stop_time = (enzo::pfloat_digits >= 14) ? 12.345678901234 : 12.34567;
  {
    enzo::ParamSection sec(fp, "Mesh Refinement");
    sec.write("RefineBy", 2);
    sec.write_full("StopTime", expected_stop_time);
    sec.write_array("DomainRightEdge", vec, 3);
    sec.write_indexed("DataLabel", 0, "Density");
    sec.write_multi("PopIIIMassRange", 1.0, 300.0);
    sec.write_raw("NumberOfParticles", "42 (do not modify)");
  }

  std::fflush(fp);
  std::rewind(fp);

  std::vector<std::string> lines;
  char line[1024];
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    lines.emplace_back(line);
  }
  std::fclose(fp);

  // Confirm empty section was omitted and header was written.
  for (const auto &l : lines) {
    ENZO_TEST_REQUIRE(l.find("Should Not Appear") == std::string::npos);
  }
  ENZO_TEST_REQUIRE(lines.size() >= 9);
  ENZO_TEST_REQUIRE(lines[0].rfind("# ===", 0) == 0);
  ENZO_TEST_REQUIRE(lines[1] == "# Mesh Refinement\n");
  ENZO_TEST_REQUIRE(lines[2].rfind("# ===", 0) == 0);

  // Confirm every parameter line in the section aligns '=' at the exact same column.
  std::size_t eq_col = std::string::npos;
  int refine_by = 0;
  double stop_time = 0.0;
  double dre[3] = {0.0, 0.0, 0.0};
  int label_idx = -1;
  char label_buf[64] = {};
  double m_lo = 0.0, m_hi = 0.0;
  int npart = 0;

  for (std::size_t i = 3; i < lines.size(); ++i) {
    const std::string &l = lines[i];
    if (l == "\n" || l.empty() || l[0] == '#') {
      continue;
    }
    const std::size_t pos = l.find('=');
    ENZO_TEST_REQUIRE(pos != std::string::npos);
    if (eq_col == std::string::npos) {
      eq_col = pos;
    } else {
      ENZO_TEST_REQUIRE(pos == eq_col);
    }
    enzo::read_param(l.c_str(), "RefineBy", refine_by);
    enzo::read_param(l.c_str(), "StopTime", stop_time);
    enzo::read_param_array(l.c_str(), "DomainRightEdge", dre, 3);
    enzo::read_param_indexed_str(l.c_str(), "DataLabel", label_idx, label_buf, sizeof(label_buf));
    enzo::read_param_multi(l.c_str(), "PopIIIMassRange", m_lo, m_hi);
    enzo::read_param(l.c_str(), "NumberOfParticles", npart);
  }

  ENZO_TEST_REQUIRE(eq_col == std::strlen("NumberOfParticles") + 1);
  ENZO_TEST_REQUIRE(refine_by == 2);
  const double stop_tol = (enzo::pfloat_digits >= 14) ? 1e-11 : 1e-5;
  ENZO_TEST_REQUIRE(std::abs(stop_time - expected_stop_time) <= stop_tol);
  ENZO_TEST_NEAR(dre[0], 1.25, 1.0);
  ENZO_TEST_NEAR(dre[1], -2.5, 1.0);
  ENZO_TEST_NEAR(dre[2], 3.75, 1.0);
  ENZO_TEST_REQUIRE(label_idx == 0);
  ENZO_TEST_REQUIRE(std::strcmp(label_buf, "Density") == 0);
  ENZO_TEST_NEAR(m_lo, 1.0, 1.0);
  ENZO_TEST_NEAR(m_hi, 300.0, 1.0);
  ENZO_TEST_REQUIRE(npart == 42);

  if (enzo::is_mpi_root()) {
    enzo::print("  [PASS] test_param_section_alignment_and_roundtrip\n");
  }
}

void test_high_order_solver_params_roundtrip() {
  enzo::hydro::HighOrderSolverParams def{};
  ENZO_TEST_REQUIRE(!enzo::hydro::HasNonDefaultHighOrderParams(def));
  enzo::hydro::ValidateHighOrderSolverParams(def);

  std::FILE *fp_def = std::tmpfile();
  ENZO_TEST_REQUIRE(fp_def != nullptr);
  enzo::hydro::WriteHighOrderSolverParams(fp_def, def);
  ENZO_TEST_REQUIRE(std::ftell(fp_def) == 0);
  std::fclose(fp_def);

  enzo::hydro::HighOrderSolverParams in{};
  in.riemann_low_mach_fix = 1;
  in.riemann_low_mach_ceiling = static_cast<enzo::Real>(0.2);
  in.riemann_carbuncle_fix = 1;
  in.conservative_grav_energy = 1;
  in.well_balanced_gravity = 1;
  in.rk4_gravity_per_stage = 1;
  in.amr_high_order_time_interp = 1;
  ENZO_TEST_REQUIRE(enzo::hydro::HasNonDefaultHighOrderParams(in));
  enzo::hydro::ValidateHighOrderSolverParams(in, HD_RK, HLLC);
  enzo::hydro::ValidateHighOrderSolverParams(in, MHD_RK, HLLD);

  std::FILE *fp = std::tmpfile();
  ENZO_TEST_REQUIRE(fp != nullptr);
  enzo::hydro::WriteHighOrderSolverParams(fp, in);
  ENZO_TEST_REQUIRE(std::fseek(fp, 0, SEEK_SET) == 0);

  enzo::hydro::HighOrderSolverParams out{};
  char line[256] = {0};
  int matched = 0;
  while (std::fgets(line, sizeof(line), fp) != nullptr) {
    if (enzo::hydro::ReadHighOrderSolverParamLine(line, out)) {
      ++matched;
    }
  }
  std::fclose(fp);
  ENZO_TEST_REQUIRE(matched == 7);
  ENZO_TEST_REQUIRE(out.riemann_low_mach_fix == 1);
  ENZO_TEST_NEAR(out.riemann_low_mach_ceiling, static_cast<enzo::Real>(0.2),
                 static_cast<enzo::Real>(1.0));
  ENZO_TEST_REQUIRE(out.riemann_carbuncle_fix == 1);
  ENZO_TEST_REQUIRE(out.conservative_grav_energy == 1);
  ENZO_TEST_REQUIRE(out.well_balanced_gravity == 1);
  ENZO_TEST_REQUIRE(out.rk4_gravity_per_stage == 1);
  ENZO_TEST_REQUIRE(out.amr_high_order_time_interp == 1);

  // Verify validation rejects invalid ranges and incompatible solvers.
  auto expect_invalid = [](const enzo::hydro::HighOrderSolverParams &bad, int hm = -1, int rs = -1,
                           int ct = CT_None) {
    bool threw = false;
    try {
      enzo::hydro::ValidateHighOrderSolverParams(bad, hm, rs, ct);
    } catch (...) {
      threw = true;
    }
    ENZO_TEST_REQUIRE(threw);
  };
  {
    auto bad = def;
    bad.riemann_low_mach_fix = 3;
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.riemann_low_mach_ceiling = static_cast<enzo::Real>(0.0);
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.riemann_low_mach_ceiling = static_cast<enzo::Real>(1.5);
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.riemann_carbuncle_fix = 2;
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.conservative_grav_energy = 2;
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.well_balanced_gravity = -1;
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.rk4_gravity_per_stage = 2;
    expect_invalid(bad);
  }
  {
    auto bad = def;
    bad.amr_high_order_time_interp = -1;
    expect_invalid(bad);
  }
  {
    auto rk4g = def;
    rk4g.rk4_gravity_per_stage = 1;
    ENZO_TEST_REQUIRE(enzo::hydro::HasNonDefaultHighOrderParams(rk4g));
    enzo::hydro::ValidateHighOrderSolverParams(rk4g, HD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(rk4g, MHD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(rk4g, MHD_Li, HLL, CT_UCT_HLL);
    enzo::hydro::ValidateHighOrderSolverParams(rk4g, MHD_Li, HLLD, CT_UCT_HLLD);
    enzo::hydro::ValidateHighOrderSolverParams(rk4g, MHD_Li, HLLD, CT_FourthOrder);
    expect_invalid(rk4g, PPM_DirectEuler);
    expect_invalid(rk4g, Zeus_Hydro);
    expect_invalid(rk4g, MHD_Li, HLLD, CT_BalsaraSpicer);
  }
  {
    auto amrti = def;
    amrti.amr_high_order_time_interp = 1;
    ENZO_TEST_REQUIRE(enzo::hydro::HasNonDefaultHighOrderParams(amrti));
    enzo::hydro::ValidateHighOrderSolverParams(amrti, HD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(amrti, MHD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(amrti, MHD_Li, HLL, CT_UCT_HLL);
    enzo::hydro::ValidateHighOrderSolverParams(amrti, MHD_Li, HLLD, CT_UCT_HLLD);
    enzo::hydro::ValidateHighOrderSolverParams(amrti, MHD_Li, HLLD, CT_FourthOrder);
    expect_invalid(amrti, PPM_DirectEuler);
    expect_invalid(amrti, Zeus_Hydro);
    expect_invalid(amrti, MHD_Li, HLLD, CT_BalsaraSpicer);
  }
  {
    auto grav_only = def;
    grav_only.conservative_grav_energy = 1;
    ENZO_TEST_REQUIRE(enzo::hydro::HasNonDefaultHighOrderParams(grav_only));
    enzo::hydro::ValidateHighOrderSolverParams(grav_only, HD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(grav_only, MHD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(grav_only, MHD_Li, HLL, CT_UCT_HLL);
    enzo::hydro::ValidateHighOrderSolverParams(grav_only, MHD_Li, HLLD, CT_UCT_HLLD);
    enzo::hydro::ValidateHighOrderSolverParams(grav_only, MHD_Li, HLLD, CT_FourthOrder);
    expect_invalid(grav_only, PPM_DirectEuler);
    expect_invalid(grav_only, Zeus_Hydro);
    expect_invalid(grav_only, MHD_Li, HLLD, CT_BalsaraSpicer);
  }
  {
    auto wb_only = def;
    wb_only.well_balanced_gravity = 1;
    ENZO_TEST_REQUIRE(enzo::hydro::HasNonDefaultHighOrderParams(wb_only));
    enzo::hydro::ValidateHighOrderSolverParams(wb_only, HD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(wb_only, MHD_RK, HLL);
    enzo::hydro::ValidateHighOrderSolverParams(wb_only, MHD_Li, HLL, CT_UCT_HLL);
    enzo::hydro::ValidateHighOrderSolverParams(wb_only, MHD_Li, HLLD, CT_UCT_HLLD);
    enzo::hydro::ValidateHighOrderSolverParams(wb_only, MHD_Li, HLLD, CT_FourthOrder);
    expect_invalid(wb_only, PPM_DirectEuler);
    expect_invalid(wb_only, MHD_Li);
    expect_invalid(wb_only, MHD_Li, HLLD, CT_BalsaraSpicer);
  }
  enzo::hydro::ValidateHighOrderSolverParams(in, MHD_Li, HLLD, CT_UCT_HLLD);
  enzo::hydro::ValidateHighOrderSolverParams(in, MHD_Li, HLLD, CT_FourthOrder);
  expect_invalid(in, MHD_Li, HLL, CT_UCT_HLL);
  expect_invalid(in, MHD_Li, HLLD, CT_BalsaraSpicer);
  expect_invalid(in, HD_RK, HLL);
  expect_invalid(in, MHD_RK, HLL);
  expect_invalid(in, PPM_DirectEuler, HLLC);

  if (enzo::is_mpi_root()) {
    enzo::print("  [PASS] test_high_order_solver_params_roundtrip\n");
  }
}

}  // namespace

#ifdef USE_MPI
int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
#else
int main() {
#endif

  test_typed_broadcasts();
  test_rank0_text_file_and_reader();
  test_param_writer_reader_roundtrip();
  test_particle_splitter_per_axis_params();
  test_param_io_error_checks();
  test_param_section_alignment_and_roundtrip();
  test_high_order_solver_params_roundtrip();
  test_vector_attribute_handler();

  if (enzo::is_mpi_root()) {
    enzo::print("test_table_bcast_and_param_roundtrip PASSED (ranks={})\n", enzo::mpi_size());
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
