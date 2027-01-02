#include "EnzoTypes.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#include "EnzoTestHelpers.h"

int main() {
  // 1. Type-deduced formatting across 32/64/128-bit floats and 32/64-bit ints
  std::int32_t i32 = -12345;
  std::int64_t i64 = 9876543210123LL;
  long long lli = 12345678901234LL;
  enzo::Real rval = static_cast<enzo::Real>(2.5);
  enzo::Coord cval = static_cast<enzo::Coord>(0.125);

  std::string s = enzo::format("i32={} i64={} lli={} r={:g} c={:g}", i32, i64, lli, rval, cval);
  ENZO_TEST_REQUIRE(s == "i32=-12345 i64=9876543210123 lli=12345678901234 r=2.5 c=0.125");

  // 2. Bounds-safe buffer formatting
  struct {
    char buf[8];
    char guard[4];
  } padded = {{0}, {'X', 'Y', 'Z', '\0'}};

  std::size_t n = enzo::format_to_buf(padded.buf, "hello_{}", 12345);
  ENZO_TEST_REQUIRE(n == 7);
  ENZO_TEST_REQUIRE(std::strcmp(padded.buf, "hello_1") == 0);
  ENZO_TEST_REQUIRE(padded.guard[0] == 'X' && padded.guard[1] == 'Y' && padded.guard[2] == 'Z');

  // 3. Full precision wrapper (8 / 14 / 21 digits depending on ENZO_PARTICLES)
  float f_pi = 3.1415927f;
  long double ld_pi = 3.1415926535897932384626433L;
  std::string fp_f = enzo::format("{}", enzo::full_prec(f_pi));
  std::string fp_ld = enzo::format("{}", enzo::full_prec(ld_pi));
  ENZO_TEST_REQUIRE(!fp_f.empty() && !fp_ld.empty());
  char ref[64] = {0};
#if defined(CONFIG_PFLOAT_4)
  std::snprintf(ref, sizeof(ref), "%.8g", static_cast<double>(ld_pi));
#elif defined(CONFIG_PFLOAT_8)
  std::snprintf(ref, sizeof(ref), "%.14g", static_cast<double>(ld_pi));
#elif defined(CONFIG_PFLOAT_16)
  std::snprintf(ref, sizeof(ref), "%.21Lg", ld_pi);
#endif
  ENZO_TEST_REQUIRE(fp_ld == ref);
  float f_short = 1.5f;
  double d_fp = 1.25;
  ENZO_TEST_REQUIRE(enzo::format("{:<8}", enzo::full_prec(f_short)) == "1.5     ");
  ENZO_TEST_REQUIRE(enzo::format("{:<24}", enzo::full_prec(f_pi)).size() == 24);
  ENZO_TEST_REQUIRE(enzo::format("{:>8}", enzo::full_prec(d_fp)) == "    1.25");
  ENZO_TEST_REQUIRE(enzo::format("{:^8}", enzo::full_prec(d_fp)) == "  1.25  ");
  ENZO_TEST_REQUIRE(enzo::format("{:<8}", enzo::full_prec(d_fp)) == "1.25    ");
  ENZO_TEST_REQUIRE(enzo::format("{:>25}", enzo::full_prec(ld_pi)).size() == 25);
  ENZO_TEST_REQUIRE(enzo::format("{:>140}", enzo::full_prec(d_fp)).size() == 140);

  // 4. print(FILE*, ...) and write_param*
  std::FILE *tmp = std::tmpfile();
  ENZO_TEST_REQUIRE(tmp != nullptr);
  enzo::write_param(tmp, "CycleNumber", int(42));
  enzo::write_param_full(tmp, "DensityUnits", 1.5e-24);
  std::rewind(tmp);
  char line1[128] = {0};
  char line2[128] = {0};
  ENZO_TEST_REQUIRE(std::fgets(line1, sizeof(line1), tmp) != nullptr);
  ENZO_TEST_REQUIRE(std::fgets(line2, sizeof(line2), tmp) != nullptr);
  std::fclose(tmp);
  ENZO_TEST_REQUIRE(std::strcmp(line1, "CycleNumber = 42\n") == 0);
  char expected_line2[128] = {0};
  std::snprintf(expected_line2, sizeof(expected_line2), "DensityUnits = %.*g\n",
                enzo::pfloat_digits, 1.5e-24);
  ENZO_TEST_REQUIRE(std::strcmp(line2, expected_line2) == 0);

  // 5. read_param exact token boundary (must not partially match GammaDust)
  double gamma = 0.0;
  ENZO_TEST_REQUIRE(enzo::read_param("GammaDust = 1.4\n", "Gamma", gamma) == 0);
  ENZO_TEST_REQUIRE(gamma == 0.0);
  ENZO_TEST_REQUIRE(enzo::read_param("  Gamma   =   1.6666667\n", "Gamma", gamma) == 1);
  ENZO_TEST_REQUIRE(std::fabs(gamma - 1.6666667) < 1e-7);

  // 6. Integer, ParticleID, bool, string, and char[] parsing
  int ncycles = 0;
  enzo::ParticleID pid = 0;
  bool flag = false;
  std::string label;
  char cname[16] = {0};
  ENZO_TEST_REQUIRE(enzo::read_param("StopCycle = 500\n", "StopCycle", ncycles) == 1);
  ENZO_TEST_REQUIRE(ncycles == 500);
  ENZO_TEST_REQUIRE(
      enzo::read_param("NumberOfParticles = 5000000000\n", "NumberOfParticles", pid) == 1);
  ENZO_TEST_REQUIRE(pid == 5000000000LL);
  ENZO_TEST_REQUIRE(enzo::read_param("UseCooling = 1\n", "UseCooling", flag) == 1);
  ENZO_TEST_REQUIRE(flag == true);
  ENZO_TEST_REQUIRE(enzo::read_param("DataDumpName = DD\n", "DataDumpName", label) == 1);
  ENZO_TEST_REQUIRE(label == "DD");
  ENZO_TEST_REQUIRE(enzo::read_param("DataDumpName = FifteenCharName\n", "DataDumpName", cname) ==
                    1);
  ENZO_TEST_REQUIRE(std::strlen(cname) == 15);
  ENZO_TEST_REQUIRE(
      enzo::read_param("DataDumpName = TooLongDumpNameForBuffer\n", "DataDumpName", cname) == 0);
  ENZO_TEST_REQUIRE(std::strcmp(cname, "FifteenCharName") == 0);

  // 7. Array parameter parsing
  enzo::Coord edge[3] = {0, 0, 0};
  ENZO_TEST_REQUIRE(
      enzo::read_param_array("DomainRightEdge = 1.5 2.5 3.5\n", "DomainRightEdge", edge) == 3);
  ENZO_TEST_REQUIRE(edge[0] == enzo::Coord(1.5) && edge[1] == enzo::Coord(2.5) &&
                    edge[2] == enzo::Coord(3.5));

  // 8. Bracket-indexed scalar and array parsing + out-of-bounds protection
  double radii[4] = {-1.0, -1.0, -1.0, -1.0};
  ENZO_TEST_REQUIRE(enzo::read_param_indexed("SphereRadius[2] = 0.25\n", "SphereRadius", radii) ==
                    1);
  ENZO_TEST_REQUIRE(radii[2] == 0.25);
  ENZO_TEST_REQUIRE(enzo::read_param_indexed("SphereRadius[-1] = 9.0\n", "SphereRadius", radii) ==
                    0);
  ENZO_TEST_REQUIRE(enzo::read_param_indexed("SphereRadius[4] = 9.0\n", "SphereRadius", radii) ==
                    0);

  double pos[4][3] = {};
  ENZO_TEST_REQUIRE(enzo::read_param_indexed_array("SpherePosition[1] = 0.1 0.2 0.3\n",
                                                   "SpherePosition", pos) == 3);
  using HeapRow3 = double[3];
  HeapRow3 *heap_pos = new HeapRow3[4]{};
  ENZO_TEST_REQUIRE(enzo::read_param_indexed_array("SpherePosition[3] = 0.4 0.5 0.6\n",
                                                   "SpherePosition", heap_pos, 4) == 3);
  ENZO_TEST_REQUIRE(std::fabs(heap_pos[3][0] - 0.4) < 1e-12 &&
                    std::fabs(heap_pos[3][2] - 0.6) < 1e-12);
  ENZO_TEST_REQUIRE(enzo::read_param_indexed_array("SpherePosition[4] = 1.0 2.0 3.0\n",
                                                   "SpherePosition", heap_pos, 4) == 0);
  delete[] heap_pos;
  ENZO_TEST_REQUIRE(std::fabs(pos[1][0] - 0.1) < 1e-12 && std::fabs(pos[1][1] - 0.2) < 1e-12 &&
                    std::fabs(pos[1][2] - 0.3) < 1e-12);
  ENZO_TEST_REQUIRE(enzo::read_param_indexed_array("SpherePosition[4] = 1.0 2.0 3.0\n",
                                                   "SpherePosition", pos) == 0);

  // 9. Enum formatting/parsing & nullable char* adaptation
  enum LegacyEnum { OPT_ZERO = 0, OPT_TWO = 2 };
  LegacyEnum ev = OPT_TWO;
  ENZO_TEST_REQUIRE(enzo::format("enum={} ptr1={} ptr2={}", ev, static_cast<const char *>(nullptr),
                                 static_cast<char *>(nullptr)) == "enum=2 ptr1=(null) ptr2=(null)");
  LegacyEnum ev_parsed = OPT_ZERO;
  ENZO_TEST_REQUIRE(enzo::read_param("HydroMethod = 2\n", "HydroMethod", ev_parsed) == 1);
  ENZO_TEST_REQUIRE(ev_parsed == OPT_TWO);

  // 10. Indexed scalar/str returning index, multi, scan_values, fscan_values, fscan_param_line
  int idx_out = -1;
  double val_out = 0.0;
  ENZO_TEST_REQUIRE(enzo::read_param_indexed_scalar("TimeActionTime[5] = 12.5\n", "TimeActionTime",
                                                    idx_out, val_out) == 1);
  ENZO_TEST_REQUIRE(idx_out == 5 && std::fabs(val_out - 12.5) < 1e-12);

  char str_out[16] = {0};
  ENZO_TEST_REQUIRE(enzo::read_param_indexed_str("DataLabel[3] = Density\n", "DataLabel", idx_out,
                                                 str_out, sizeof(str_out)) == 1);
  ENZO_TEST_REQUIRE(idx_out == 3 && std::strcmp(str_out, "Density") == 0);

  double m1 = 0.0, m2 = 0.0;
  ENZO_TEST_REQUIRE(
      enzo::read_param_multi("PopIIIMassRange = 10.0 300.0\n", "PopIIIMassRange", m1, m2) == 2);
  ENZO_TEST_REQUIRE(std::fabs(m1 - 10.0) < 1e-12 && std::fabs(m2 - 300.0) < 1e-12);

  int sv_i = 0;
  double sv_d = 0.0;
  ENZO_TEST_REQUIRE(enzo::scan_values("  42   3.5  ", sv_i, sv_d) == 2);
  ENZO_TEST_REQUIRE(sv_i == 42 && std::fabs(sv_d - 3.5) < 1e-12);

  std::FILE *ft = std::tmpfile();
  ENZO_TEST_REQUIRE(ft != nullptr);
  std::fputs("10 20 30\nBoundaryRank = 3\n", ft);
  std::rewind(ft);
  int a = 0, b = 0, c = 0;
  ENZO_TEST_REQUIRE(enzo::fscan_values(ft, a, b) == 2);
  ENZO_TEST_REQUIRE(a == 10 && b == 20);
  // Stream should still be on the first line before " 30\n"
  ENZO_TEST_REQUIRE(enzo::fscan_values(ft, c) == 1 && c == 30);
  int next_ch = std::fgetc(ft);
  ENZO_TEST_REQUIRE(next_ch == '\n');
  int brank = 0;
  ENZO_TEST_REQUIRE(enzo::fscan_param_line(ft, "BoundaryRank", brank) == 1 && brank == 3);
  std::fclose(ft);

  // 11. fscan_param_line & fscan_param_str blank-line skipping + rollback on mismatch
  std::FILE *fp2 = std::tmpfile();
  ENZO_TEST_REQUIRE(fp2 != nullptr);
  std::fputs("\n   \nGridRank = 3\nBaryonFileName = grid0001.cpu0000\n", fp2);
  std::rewind(fp2);
  int grank = 0;
  ENZO_TEST_REQUIRE(enzo::fscan_param_line(fp2, "WrongParam", grank) == 0);
  ENZO_TEST_REQUIRE(grank == 0);
  ENZO_TEST_REQUIRE(enzo::fscan_param_line(fp2, "GridRank", grank) == 1 && grank == 3);
  char bname[64] = {0};
  ENZO_TEST_REQUIRE(enzo::fscan_param_str(fp2, "WrongFile", bname, sizeof(bname)) == 0);
  ENZO_TEST_REQUIRE(enzo::fscan_param_str(fp2, "BaryonFileName", bname, sizeof(bname)) == 1);
  ENZO_TEST_REQUIRE(std::strcmp(bname, "grid0001.cpu0000") == 0);
  std::fclose(fp2);

  // 12. format_to_buf edge cases (nullptr, size == 0, size == 1, exact fit)
  ENZO_TEST_REQUIRE(enzo::format_to_buf(nullptr, 16, "abc") == 0);
  char edge_buf[4] = {'A', 'B', 'C', 'D'};
  ENZO_TEST_REQUIRE(enzo::format_to_buf(edge_buf, 0, "abc") == 0);
  ENZO_TEST_REQUIRE(edge_buf[0] == 'A');
  ENZO_TEST_REQUIRE(enzo::format_to_buf(edge_buf, 1, "abc") == 0);
  ENZO_TEST_REQUIRE(edge_buf[0] == '\0');
  ENZO_TEST_REQUIRE(enzo::format_to_buf(edge_buf, 4, "xyz") == 3);
  ENZO_TEST_REQUIRE(std::strcmp(edge_buf, "xyz") == 0);
  ENZO_TEST_REQUIRE(enzo::format_to_buf(edge_buf, 4, "wxyz9") == 3);
  ENZO_TEST_REQUIRE(std::strcmp(edge_buf, "wxy") == 0);

  std::puts("test_enzo_format PASSED");
  return 0;
}
