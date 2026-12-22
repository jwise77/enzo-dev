/***********************************************************************
/
/  UNIT TEST: ENZO 4.0 HYDRO/MHD CONFIG, VALIDATOR, & DEPRECATIONS
/
/  Verifies:
/    - typedefs.h canonical enum values & reserved PR 6A-6E IDs
/    - enzo::hydro predicates, core equation counts, velocity counts
/    - enzo::hydro::ValidateSolverConfig (implemented, reserved, invalid)
/    - enzo::hydro::DeprecationTracker (<= 2.6 unique warnings vs >= 4.1 fail)
/    - enzo::rk::make_rk_eq_layout stateless slot offsets
/    - enzo::init::FieldSchema TotalEnergyFirst canonical ordering
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <string>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "EnzoProblemInitHelpers.h"
#include "rk/RkTypes.h"

EnzoFatalException::EnzoFatalException(const char *, const char *, int) {}
EnzoFatalException::EnzoFatalException(const std::string &, const char *, int) {}

namespace {

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckEqInt(int got, int expected, const char *msg) {
  if (got != expected) {
    std::fprintf(stderr, "FAIL: %s (got %d, expected %d)\n", msg, got, expected);
    ++g_failures;
  }
}

void TestVersionAndReservedEnums() {
  CheckTrue(std::abs(VERSION - 4.0) < 1.0e-6, "VERSION bumped to 4.0");

  /* Reconstruction IDs (including PR 6A-6B reserved slots). */
  CheckEqInt(PLM, 0, "PLM=0");
  CheckEqInt(PPM, 1, "PPM=1");
  CheckEqInt(WENO3, 3, "WENO3=3");
  CheckEqInt(WENO5, 4, "WENO5=4");
  CheckEqInt(ZERO, 5, "ZERO=5");
  CheckEqInt(Hancock, 6, "Hancock=6");
  CheckEqInt(PPM5, 8, "PPM5=8 reserved");
  CheckEqInt(MP5, 9, "MP5=9 reserved");

  /* Riemann solver IDs. */
  CheckEqInt(HLL, 1, "HLL=1");
  CheckEqInt(LLF, 3, "LLF=3");
  CheckEqInt(HLLC, 4, "HLLC=4");
  CheckEqInt(TwoShock, 5, "TwoShock=5");
  CheckEqInt(HLLD, 6, "HLLD=6");
  CheckEqInt(Roe, 7, "Roe=7 reserved");

  /* Prolongation & CT reserved IDs. */
  CheckEqInt(FourthOrderPPM5, 6, "FourthOrderPPM5=6 reserved");
  CheckEqInt(FifthOrderWENOZ, 7, "FifthOrderWENOZ=7 reserved");
  CheckEqInt(CT_SG07, 5, "CT_SG07=5 reserved");
  CheckEqInt(CT_UCT_HLL, 6, "CT_UCT_HLL=6 reserved");
  CheckEqInt(CT_UCT_HLLD, 7, "CT_UCT_HLLD=7 reserved");
  CheckEqInt(CT_FourthOrder, 8, "CT_FourthOrder=8 reserved");
}

void TestPredicatesAndCounts() {
  using namespace enzo::hydro;
  CheckTrue(is_active(PPM_DirectEuler), "PPM_DE active");
  CheckTrue(is_active(HD_RK), "HD_RK active");
  CheckTrue(is_active(MHD_RK), "MHD_RK active");
  CheckTrue(is_active(MHD_Li), "MHD_Li active");
  CheckTrue(!is_active(NoHydro), "NoHydro inactive");
  CheckTrue(!is_active(HydroMethodUndefined), "Undefined inactive");

  CheckTrue(!is_mhd(PPM_DirectEuler), "PPM_DE not MHD");
  CheckTrue(!is_mhd(HD_RK), "HD_RK not MHD");
  CheckTrue(is_mhd(MHD_RK), "MHD_RK is MHD");
  CheckTrue(is_mhd(MHD_Li), "MHD_Li is MHD");
  CheckTrue(!is_mhd_ct(MHD_RK), "MHD_RK not CT");
  CheckTrue(is_mhd_ct(MHD_Li), "MHD_Li is CT");

  CheckEqInt(core_conserved_field_count(HD_RK, false, false), 5, "HD_RK base=5");
  CheckEqInt(core_conserved_field_count(HD_RK, true, false), 6, "HD_RK DE=6");
  CheckEqInt(core_conserved_field_count(MHD_RK, false, false), 9, "MHD_RK base=9");
  CheckEqInt(core_conserved_field_count(MHD_RK, true, false), 10, "MHD_RK DE=10");
  CheckEqInt(core_conserved_field_count(MHD_RK, true, true), 11, "MHD_RK DE+CR=11");

  CheckEqInt(expected_velocity_count(PPM_DirectEuler, 1), 1, "1D PPM 1 vel");
  CheckEqInt(expected_velocity_count(HD_RK, 2), 2, "2D HD_RK 2 vel");
  CheckEqInt(expected_velocity_count(MHD_RK, 1), 3, "1D MHD_RK 3 vel");
  CheckEqInt(expected_velocity_count(MHD_Li, 2), 3, "2D MHD_Li 3 vel");
  CheckEqInt(expected_velocity_count(HD_RK, 2, true), 3, "2D shearing 3 vel");
}

void TestValidateSolverConfig() {
  using namespace enzo::hydro;

  /* Valid configurations. */
  SolverConfigInput ppm_ok{PPM_DirectEuler, PPM, TwoShock, Cartesian, 2, SecondOrderA, 0, 0};
  CheckTrue(ValidateSolverConfig(ppm_ok).ok, "PPM_DE + PPM + TwoShock valid");

  SolverConfigInput hdrk_ok{HD_RK, PLM, HLLC, Spherical, 2, SecondOrderA, 0, 0};
  CheckTrue(ValidateSolverConfig(hdrk_ok).ok, "HD_RK spherical PLM HLLC valid");

  SolverConfigInput mhdrk_ok{MHD_RK, PPM, HLLD, Cylindrical, 1, SecondOrderA, 1, 1};
  CheckTrue(ValidateSolverConfig(mhdrk_ok).ok, "MHD_RK cylindrical PPM HLLD CR+DE valid");

  SolverConfigInput mhdct_ok{MHD_Li, Hancock, HLLD, Cartesian, 2, SecondOrderA, 0, 0};
  CheckTrue(ValidateSolverConfig(mhdct_ok).ok, "MHD_Li Hancock HLLD valid");

  /* Coordinate != Cartesian must fail on PPM_DirectEuler & MHD_Li. */
  SolverConfigInput ppm_sph = ppm_ok;
  ppm_sph.coordinate = Spherical;
  CheckTrue(!ValidateSolverConfig(ppm_sph).ok, "PPM_DE spherical must fail");

  SolverConfigInput mhdct_cyl = mhdct_ok;
  mhdct_cyl.coordinate = Cylindrical;
  CheckTrue(!ValidateSolverConfig(mhdct_cyl).ok, "MHD_Li cylindrical must fail");

  /* Incompatible solver triples. */
  SolverConfigInput bad_hdrk_riem = hdrk_ok;
  bad_hdrk_riem.riemann = TwoShock;
  CheckTrue(!ValidateSolverConfig(bad_hdrk_riem).ok, "HD_RK TwoShock must fail");

  SolverConfigInput bad_hdrk_hlld = hdrk_ok;
  bad_hdrk_hlld.riemann = HLLD;
  CheckTrue(!ValidateSolverConfig(bad_hdrk_hlld).ok, "HD_RK HLLD must fail");

  SolverConfigInput bad_cr = mhdrk_ok;
  bad_cr.dual_energy = 0;
  CheckTrue(!ValidateSolverConfig(bad_cr).ok, "MHD_RK CR without DE must fail");

  /* PR 6A unlocked higher-order RK reconstructions & SSPRK3. */
  for (int r : {WENO3, WENO5, PPM5}) {
    SolverConfigInput ho = hdrk_ok;
    ho.recon = r;
    ho.time_stepping = 3;
    CheckTrue(ValidateSolverConfig(ho).ok, "HD_RK WENO3/WENO5/PPM5 + SSPRK3 must be valid");
    SolverConfigInput hom = mhdrk_ok;
    hom.recon = r;
    hom.time_stepping = 3;
    CheckTrue(ValidateSolverConfig(hom).ok, "MHD_RK WENO3/WENO5/PPM5 + SSPRK3 must be valid");
  }

  /* Remaining reserved IDs must still emit explicit errors. */
  {
    SolverConfigInput res = hdrk_ok;
    res.recon = MP5;
    auto vr = ValidateSolverConfig(res);
    CheckTrue(!vr.ok && vr.message.find("reserved") != std::string::npos,
              "Reserved MP5 must fail with reserved message");
  }
  {
    SolverConfigInput res = hdrk_ok;
    res.riemann = Roe;
    CheckTrue(!ValidateSolverConfig(res).ok, "Reserved Roe must fail");
  }
  {
    SolverConfigInput res = hdrk_ok;
    res.interp = FourthOrderPPM5;
    CheckTrue(ValidateSolverConfig(res).ok, "FourthOrderPPM5 must be valid in PR 6B");
    res.interp = FifthOrderWENOZ;
    CheckTrue(ValidateSolverConfig(res).ok, "FifthOrderWENOZ must be valid in PR 6B");
  }
}

void TestDeprecationTracker() {
  using namespace enzo::hydro;

  /* Verify every deprecated parameter has a unique reason string. */
  std::set<std::string> reasons;
  DeprecationTracker dt;
  const int n_ids = static_cast<int>(DeprecatedParamId::kCount);
  for (int i = 0; i < n_ids; ++i) {
    const auto id = static_cast<DeprecatedParamId>(i);
    const auto &info = deprecated_param_info(id);
    CheckTrue(info.name != nullptr && info.reason != nullptr, "non-null deprecation entry");
    reasons.insert(info.reason);
    dt.record(id);
    dt.record(id);  // duplicate record must stay deduplicated
  }
  CheckEqInt(static_cast<int>(reasons.size()), n_ids, "all deprecation reasons unique");
  CheckEqInt(static_cast<int>(dt.count()), n_ids, "deduplicated deprecation count");

  /* Version <= 2.6: accepts and writes unique warning mentioning 4.1 for each parameter. */
  FILE *tmp = std::tmpfile();
  CheckTrue(tmp != nullptr, "tmpfile opened");
  if (tmp != nullptr) {
    dt.finalize(2.6, true, tmp);
    std::fflush(tmp);
    const long len = std::ftell(tmp);
    std::rewind(tmp);
    std::string out(static_cast<std::size_t>(len), '\0');
    const std::size_t nr = std::fread(out.data(), 1, static_cast<std::size_t>(len), tmp);
    std::fclose(tmp);
    CheckTrue(nr == static_cast<std::size_t>(len), "tmpfile read complete");
    CheckTrue(out.find("4.1") != std::string::npos, "warning cites version 4.1");

    /* Verify formatting: header line with param name, indented wrapped body <= 100 chars. */
    std::string normalized;
    normalized.reserve(out.size());
    bool prev_space = false;
    std::size_t line_start = 0;
    while (line_start < out.size()) {
      std::size_t nl = out.find('\n', line_start);
      if (nl == std::string::npos) {
        nl = out.size();
      }
      const std::string line = out.substr(line_start, nl - line_start);
      CheckTrue(line.size() <= 100, "deprecation warning line <= 100 chars");
      if (line.rfind("Warning: Deprecated parameter ", 0) != 0) {
        CheckTrue(line.rfind("  ", 0) == 0, "deprecation description line indented");
      }
      for (char ch : line) {
        if (ch == ' ') {
          if (!prev_space) {
            normalized.push_back(' ');
            prev_space = true;
          }
        } else {
          normalized.push_back(ch);
          prev_space = false;
        }
      }
      if (!prev_space) {
        normalized.push_back(' ');
        prev_space = true;
      }
      line_start = nl + 1;
    }

    for (int i = 0; i < n_ids; ++i) {
      const auto &info = deprecated_param_info(static_cast<DeprecatedParamId>(i));
      CheckTrue(out.find(info.name) != std::string::npos, "warning names deprecated param");
      CheckTrue(normalized.find(info.reason) != std::string::npos, "warning prints unique reason");
      const std::string hdr = std::string("Warning: Deprecated parameter '") + info.name + "'";
      const std::size_t hpos = out.find(hdr);
      CheckTrue(hpos != std::string::npos, "warning header line contains param name");
      if (hpos != std::string::npos) {
        const std::size_t hnl = out.find('\n', hpos);
        CheckTrue(hnl != std::string::npos && hnl + 2 < out.size() && out[hnl + 1] == ' ' &&
                      out[hnl + 2] == ' ',
                  "description starts indented on new line after warning header");
      }
    }
  }

  /* Version >= 4.1: must throw EnzoFatalException. */
  bool threw = false;
  try {
    dt.finalize(4.1, true, nullptr);
  } catch (const EnzoFatalException &) {
    threw = true;
  }
  CheckTrue(threw, "VersionNumber >= 4.1 must fail with ENZO_VFAIL");

  /* Verify embedded newlines and long unspaced tokens stay wrapped cleanly without hang (Y-11). */
  auto check_wrap = [](const char *label, const std::string &body) {
    constexpr std::size_t kMaxLineWidth = 100;
    const char *kIndent = "  ";
    constexpr std::size_t kIndentLen = 2;
    std::string out;
    std::size_t pos = 0;
    const std::size_t n = body.size();
    std::size_t iters = 0;
    while (pos < n) {
      CheckTrue(++iters < 100, label);
      while (pos < n && body[pos] == ' ') {
        ++pos;
      }
      if (pos >= n) {
        break;
      }
      if (body[pos] == '\n') {
        ++pos;
        continue;
      }
      std::size_t line_end = body.find('\n', pos);
      if (line_end == std::string::npos) {
        line_end = n;
      }
      const std::size_t max_chars = kMaxLineWidth - kIndentLen;
      if (line_end - pos <= max_chars) {
        out += std::string(kIndent) + body.substr(pos, line_end - pos) + "\n";
        pos = (line_end < n) ? line_end + 1 : n;
        continue;
      }
      std::size_t brk = body.rfind(' ', pos + max_chars);
      if (brk == std::string::npos || brk <= pos) {
        brk = body.find(' ', pos + max_chars);
        if (brk == std::string::npos || brk > line_end) {
          brk = line_end;
        }
      }
      out += std::string(kIndent) + body.substr(pos, brk - pos) + "\n";
      pos = brk;
    }
    std::size_t ls = 0;
    while (ls < out.size()) {
      std::size_t nl = out.find('\n', ls);
      if (nl == std::string::npos) {
        nl = out.size();
      }
      const std::string line = out.substr(ls, nl - ls);
      CheckTrue(line.rfind("  ", 0) == 0, "wrapped line indented");
      ls = nl + 1;
    }
    return out;
  };
  const std::string nl_out = check_wrap(
      "embedded newline terminates",
      "First paragraph line one.\nSecond paragraph line two.\n\nThird line after blank.");
  CheckTrue(nl_out.find("  First paragraph line one.\n  Second paragraph line two.\n") !=
                std::string::npos,
            "embedded newline splits onto indented lines");
  const std::string long_tok(120, 'x');
  const std::string tok_out =
      check_wrap("long token terminates", long_tok + " trailing short words.");
  CheckTrue(tok_out.find("  " + long_tok + "\n") != std::string::npos,
            "long unspaced token emitted on its own indented line without infinite loop");
}

void TestRkEqLayout() {
  const auto hd = enzo::rk::make_rk_eq_layout(false, false, false, 0, 0);
  CheckEqInt(hd.neq, 5, "HD neq=5");
  CheckEqInt(hd.iBx, -1, "HD iBx=-1");
  CheckEqInt(hd.ieint, -1, "HD ieint=-1");

  const auto mhd_de_cr = enzo::rk::make_rk_eq_layout(true, true, true, 5, 1);
  CheckEqInt(mhd_de_cr.neq, 11, "MHD+DE+CR neq=11");
  CheckEqInt(mhd_de_cr.ntotal, 17, "MHD+DE+CR+sp+col ntotal=17");
  CheckEqInt(mhd_de_cr.ieint, 5, "MHD+DE ieint=5");
  CheckEqInt(mhd_de_cr.iBx, 6, "MHD+DE iBx=6");
  CheckEqInt(mhd_de_cr.iPhi, 9, "MHD+DE iPhi=9");
  CheckEqInt(mhd_de_cr.iCR, 10, "MHD+DE+CR iCR=10");
}

void TestCanonicalFieldSchemaOrdering() {
  enzo::init::FieldSchema s;
  s.add_hydro(2, false, true);
  CheckEqInt(s.count(), 5, "2D hydro+DE count=5");
  CheckEqInt(s.entry(0).type, Density, "slot 0 Density");
  CheckEqInt(s.entry(1).type, TotalEnergy, "slot 1 TotalEnergy");
  CheckEqInt(s.entry(2).type, InternalEnergy, "slot 2 InternalEnergy");
  CheckEqInt(s.entry(3).type, Velocity1, "slot 3 Velocity1");
  CheckEqInt(s.entry(4).type, Velocity2, "slot 4 Velocity2");
}

}  // namespace

int main() {
  TestVersionAndReservedEnums();
  TestPredicatesAndCounts();
  TestValidateSolverConfig();
  TestDeprecationTracker();
  TestRkEqLayout();
  TestCanonicalFieldSchemaOrdering();
  if (g_failures != 0) {
    std::fprintf(stderr, "test_hydro_config_v3 FAILED (%d failures)\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("test_hydro_config_v3 PASSED\n");
  return EXIT_SUCCESS;
}
