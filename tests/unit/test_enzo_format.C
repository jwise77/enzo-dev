#include "EnzoTypes.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

int main() {
  // 1. Type-deduced formatting across 32/64/128-bit floats and 32/64-bit ints
  std::int32_t i32 = -12345;
  std::int64_t i64 = 9876543210123LL;
  long long lli = 12345678901234LL;
  enzo::Real rval = static_cast<enzo::Real>(2.5);
  enzo::Coord cval = static_cast<enzo::Coord>(0.125);

  std::string s = enzo::format("i32={} i64={} lli={} r={:g} c={:g}", i32, i64, lli, rval, cval);
  REQUIRE(s == "i32=-12345 i64=9876543210123 lli=12345678901234 r=2.5 c=0.125");

  // 2. Bounds-safe buffer formatting
  struct {
    char buf[8];
    char guard[4];
  } padded = {{0}, {'X', 'Y', 'Z', '\0'}};

  std::size_t n = enzo::format_to_buf(padded.buf, "hello_{}", 12345);
  REQUIRE(n == 7);
  REQUIRE(std::strcmp(padded.buf, "hello_1") == 0);
  REQUIRE(padded.guard[0] == 'X' && padded.guard[1] == 'Y' && padded.guard[2] == 'Z');

  // 3. Full precision wrapper (8 / 14 / 21 digits depending on ENZO_PARTICLES)
  float f_pi = 3.1415927f;
  long double ld_pi = 3.1415926535897932384626433L;
  std::string fp_f = enzo::format("{}", enzo::full_prec(f_pi));
  std::string fp_ld = enzo::format("{}", enzo::full_prec(ld_pi));
  REQUIRE(!fp_f.empty() && !fp_ld.empty());
  char ref[64] = {0};
#if defined(CONFIG_PFLOAT_4)
  std::snprintf(ref, sizeof(ref), "%.8g", static_cast<double>(ld_pi));
#elif defined(CONFIG_PFLOAT_8)
  std::snprintf(ref, sizeof(ref), "%.14g", static_cast<double>(ld_pi));
#elif defined(CONFIG_PFLOAT_16)
  std::snprintf(ref, sizeof(ref), "%.21Lg", ld_pi);
#endif
  REQUIRE(fp_ld == ref);

  // 4. print(FILE*, ...) and write_param*
  std::FILE *tmp = std::tmpfile();
  REQUIRE(tmp != nullptr);
  enzo::write_param(tmp, "CycleNumber", enzo::Int(42));
  enzo::write_param_full(tmp, "DensityUnits", 1.5e-24);
  std::rewind(tmp);
  char line1[128] = {0};
  char line2[128] = {0};
  REQUIRE(std::fgets(line1, sizeof(line1), tmp) != nullptr);
  REQUIRE(std::fgets(line2, sizeof(line2), tmp) != nullptr);
  std::fclose(tmp);
  REQUIRE(std::strcmp(line1, "CycleNumber = 42\n") == 0);
  char expected_line2[128] = {0};
  std::snprintf(expected_line2, sizeof(expected_line2), "DensityUnits = %.*g\n",
                enzo::pfloat_digits, 1.5e-24);
  REQUIRE(std::strcmp(line2, expected_line2) == 0);

  // 5. read_param exact token boundary (must not partially match GammaDust)
  double gamma = 0.0;
  REQUIRE(enzo::read_param("GammaDust = 1.4\n", "Gamma", gamma) == 0);
  REQUIRE(gamma == 0.0);
  REQUIRE(enzo::read_param("  Gamma   =   1.6666667\n", "Gamma", gamma) == 1);
  REQUIRE(std::fabs(gamma - 1.6666667) < 1e-7);

  // 6. Integer, ParticleID, bool, string, and char[] parsing
  enzo::Int ncycles = 0;
  enzo::ParticleID pid = 0;
  bool flag = false;
  std::string label;
  char cname[16] = {0};
  REQUIRE(enzo::read_param("StopCycle = 500\n", "StopCycle", ncycles) == 1);
  REQUIRE(ncycles == 500);
#if defined(CONFIG_PINT_8)
  REQUIRE(enzo::read_param("NumberOfParticles = 5000000000\n", "NumberOfParticles", pid) == 1);
  REQUIRE(pid == 5000000000LL);
#else
  REQUIRE(enzo::read_param("NumberOfParticles = 123456\n", "NumberOfParticles", pid) == 1);
  REQUIRE(pid == 123456);
#endif
  REQUIRE(enzo::read_param("UseCooling = 1\n", "UseCooling", flag) == 1);
  REQUIRE(flag == true);
  REQUIRE(enzo::read_param("DataDumpName = DD\n", "DataDumpName", label) == 1);
  REQUIRE(label == "DD");
  REQUIRE(enzo::read_param("DataDumpName = TooLongDumpNameForBuffer\n", "DataDumpName", cname) ==
          1);
  REQUIRE(std::strlen(cname) == 15);

  // 7. Array parameter parsing
  enzo::Coord edge[3] = {0, 0, 0};
  REQUIRE(enzo::read_param_array("DomainRightEdge = 1.5 2.5 3.5\n", "DomainRightEdge", edge) == 3);
  REQUIRE(edge[0] == enzo::Coord(1.5) && edge[1] == enzo::Coord(2.5) &&
          edge[2] == enzo::Coord(3.5));

  // 8. Bracket-indexed scalar and array parsing + out-of-bounds protection
  double radii[4] = {-1.0, -1.0, -1.0, -1.0};
  REQUIRE(enzo::read_param_indexed("SphereRadius[2] = 0.25\n", "SphereRadius", radii) == 1);
  REQUIRE(radii[2] == 0.25);
  REQUIRE(enzo::read_param_indexed("SphereRadius[-1] = 9.0\n", "SphereRadius", radii) == 0);
  REQUIRE(enzo::read_param_indexed("SphereRadius[4] = 9.0\n", "SphereRadius", radii) == 0);

  double pos[4][3] = {};
  REQUIRE(enzo::read_param_indexed_array("SpherePosition[1] = 0.1 0.2 0.3\n", "SpherePosition",
                                         pos) == 3);
  using HeapRow3 = double[3];
  HeapRow3 *heap_pos = new HeapRow3[4]{};
  REQUIRE(enzo::read_param_indexed_array("SpherePosition[3] = 0.4 0.5 0.6\n", "SpherePosition",
                                         heap_pos, 4) == 3);
  REQUIRE(std::fabs(heap_pos[3][0] - 0.4) < 1e-12 && std::fabs(heap_pos[3][2] - 0.6) < 1e-12);
  REQUIRE(enzo::read_param_indexed_array("SpherePosition[4] = 1.0 2.0 3.0\n", "SpherePosition",
                                         heap_pos, 4) == 0);
  delete[] heap_pos;
  REQUIRE(std::fabs(pos[1][0] - 0.1) < 1e-12 && std::fabs(pos[1][1] - 0.2) < 1e-12 &&
          std::fabs(pos[1][2] - 0.3) < 1e-12);
  REQUIRE(enzo::read_param_indexed_array("SpherePosition[4] = 1.0 2.0 3.0\n", "SpherePosition",
                                         pos) == 0);

  // 9. Enum formatting/parsing & nullable char* adaptation
  enum LegacyEnum { OPT_ZERO = 0, OPT_TWO = 2 };
  LegacyEnum ev = OPT_TWO;
  REQUIRE(enzo::format("enum={} ptr1={} ptr2={}", ev, static_cast<const char *>(nullptr),
                       static_cast<char *>(nullptr)) == "enum=2 ptr1=(null) ptr2=(null)");
  LegacyEnum ev_parsed = OPT_ZERO;
  REQUIRE(enzo::read_param("HydroMethod = 2\n", "HydroMethod", ev_parsed) == 1);
  REQUIRE(ev_parsed == OPT_TWO);

  // 10. Indexed scalar/str returning index, multi, scan_values, fscan_values, fscan_param_line
  enzo::Int idx_out = -1;
  double val_out = 0.0;
  REQUIRE(enzo::read_param_indexed_scalar("TimeActionTime[5] = 12.5\n", "TimeActionTime", idx_out,
                                          val_out) == 1);
  REQUIRE(idx_out == 5 && std::fabs(val_out - 12.5) < 1e-12);

  char str_out[16] = {0};
  REQUIRE(enzo::read_param_indexed_str("DataLabel[3] = Density\n", "DataLabel", idx_out, str_out,
                                       sizeof(str_out)) == 1);
  REQUIRE(idx_out == 3 && std::strcmp(str_out, "Density") == 0);

  double m1 = 0.0, m2 = 0.0;
  REQUIRE(enzo::read_param_multi("PopIIIMassRange = 10.0 300.0\n", "PopIIIMassRange", m1, m2) == 2);
  REQUIRE(std::fabs(m1 - 10.0) < 1e-12 && std::fabs(m2 - 300.0) < 1e-12);

  enzo::Int sv_i = 0;
  double sv_d = 0.0;
  REQUIRE(enzo::scan_values("  42   3.5  ", sv_i, sv_d) == 2);
  REQUIRE(sv_i == 42 && std::fabs(sv_d - 3.5) < 1e-12);

  std::FILE *ft = std::tmpfile();
  REQUIRE(ft != nullptr);
  std::fputs("10 20 30\nBoundaryRank = 3\n", ft);
  std::rewind(ft);
  enzo::Int a = 0, b = 0, c = 0;
  REQUIRE(enzo::fscan_values(ft, a, b) == 2);
  REQUIRE(a == 10 && b == 20);
  // Stream should still be on the first line before " 30\n"
  REQUIRE(enzo::fscan_values(ft, c) == 1 && c == 30);
  int next_ch = std::fgetc(ft);
  REQUIRE(next_ch == '\n');
  enzo::Int brank = 0;
  REQUIRE(enzo::fscan_param_line(ft, "BoundaryRank", brank) == 1 && brank == 3);
  std::fclose(ft);

  // 11. fscan_param_line & fscan_param_str blank-line skipping + rollback on mismatch
  std::FILE *fp2 = std::tmpfile();
  REQUIRE(fp2 != nullptr);
  std::fputs("\n   \nGridRank = 3\nBaryonFileName = grid0001.cpu0000\n", fp2);
  std::rewind(fp2);
  enzo::Int grank = 0;
  REQUIRE(enzo::fscan_param_line(fp2, "WrongParam", grank) == 0);
  REQUIRE(grank == 0);
  REQUIRE(enzo::fscan_param_line(fp2, "GridRank", grank) == 1 && grank == 3);
  char bname[64] = {0};
  REQUIRE(enzo::fscan_param_str(fp2, "WrongFile", bname, sizeof(bname)) == 0);
  REQUIRE(enzo::fscan_param_str(fp2, "BaryonFileName", bname, sizeof(bname)) == 1);
  REQUIRE(std::strcmp(bname, "grid0001.cpu0000") == 0);
  std::fclose(fp2);

  std::puts("test_enzo_format PASSED");
  return 0;
}
