#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "preincludes.h"
#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#define ENZO_DUMP_PATH_PURE_ONLY
#include "DumpPathHelpers.h"
#include "EnzoProlongationKernels.h"

void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckEqInt(int actual, int expected, const char *msg) {
  if (actual != expected) {
    std::fprintf(stderr, "FAIL: %s (actual=%d expected=%d)\n", msg, actual, expected);
    ++g_failures;
  }
}

void CheckEqStr(const char *actual, const char *expected, const char *msg) {
  const bool ok = (actual == NULL && expected == NULL) ||
                  (actual != NULL && expected != NULL && std::strcmp(actual, expected) == 0);
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s (actual=%s expected=%s)\n", msg, actual ? actual : "<null>",
                 expected ? expected : "<null>");
    ++g_failures;
  }
}

TopGridData MakeBaseMeta() {
  TopGridData meta{};
  static char data_name[] = "data";
  static char data_dir[] = "DD";
  static char restart_name[] = "restart";
  static char restart_dir[] = "RS";
  static char redshift_name[] = "RedshiftOutput";
  static char redshift_dir[] = "RD";
  static char extra_name[] = "ExtraDumpXX";
  static char extra_dir[] = "ED00";
  static char global_dir[] = ".";

  meta.DataDumpNumber = 0;
  meta.DataDumpName = data_name;
  meta.DataDumpDir = data_dir;
  meta.TimeDumpNumber = 0;
  meta.TimeDumpName = NULL;
  meta.TimeDumpDir = NULL;
  meta.RestartDumpNumber = 0;
  meta.RestartDumpName = restart_name;
  meta.RestartDumpDir = restart_dir;
  meta.RedshiftDumpName = redshift_name;
  meta.RedshiftDumpDir = redshift_dir;
  meta.ExtraDumpName = extra_name;
  meta.ExtraDumpDir = extra_dir;
  meta.GlobalDir = global_dir;
  meta.LocalDir = NULL;
  return meta;
}

void TestFallbackToDataDump() {
  TopGridData meta = MakeBaseMeta();

  CheckTrue(!enzo::io::HasDistinctTimeDump(meta),
            "unset TimeDump falls back without distinct flag");
  CheckEqStr(enzo::io::EffectiveTimeDumpName(meta), "data", "fallback TimeDumpName");
  CheckEqStr(enzo::io::EffectiveTimeDumpDir(meta), "DD", "fallback TimeDumpDir");

  // Time and cycle dumps share DataDumpNumber when falling back to identical dir+name.
  CheckEqInt(enzo::io::NextTimeDumpNumber(meta), 0, "first fallback time dump number");
  CheckEqInt(meta.DataDumpNumber, 1, "DataDumpNumber incremented on fallback");
  CheckEqInt(meta.TimeDumpNumber, 0, "TimeDumpNumber untouched on fallback");

  char dumpdir[MAX_LINE_LENGTH];
  char name[MAX_LINE_LENGTH];
  const auto target = enzo::io::FormatDumpPaths(
      meta, enzo::io::EffectiveTimeDumpName(meta), 1, "0001", "0000", false,
      enzo::io::EffectiveTimeDumpDir(meta), dumpdir, name, NULL, false);
  CheckTrue(target.kind == enzo::io::DumpKind::kData, "fallback resolves as DATA target");
  CheckEqStr(dumpdir, "./DD0001", "fallback dumpdir");
  CheckEqStr(name, "./DD0001/data0001", "fallback output path");
}

void TestDistinctTimeDumpBothAndPartial() {
  static char time_name[] = "time";
  static char time_dir[] = "TT";
  char dumpdir[MAX_LINE_LENGTH];
  char name[MAX_LINE_LENGTH];

  // Both TimeDumpName and TimeDumpDir provided.
  {
    TopGridData meta = MakeBaseMeta();
    meta.TimeDumpName = time_name;
    meta.TimeDumpDir = time_dir;

    CheckTrue(enzo::io::HasDistinctTimeDump(meta), "distinct when both TimeDumpName/Dir set");
    CheckEqInt(enzo::io::NextTimeDumpNumber(meta), 0, "first distinct time dump number");
    CheckEqInt(meta.TimeDumpNumber, 1, "TimeDumpNumber incremented");
    CheckEqInt(meta.DataDumpNumber, 0, "DataDumpNumber independent");

    const auto t = enzo::io::FormatDumpPaths(meta, enzo::io::EffectiveTimeDumpName(meta), 0, "0000",
                                             "0000", false, enzo::io::EffectiveTimeDumpDir(meta),
                                             dumpdir, name, NULL, false);
    CheckTrue(t.kind == enzo::io::DumpKind::kTime, "both-set resolves as TIME target");
    CheckEqStr(dumpdir, "./TT0000", "both-set dumpdir");
    CheckEqStr(name, "./TT0000/time0000", "both-set output path");
  }

  // Only TimeDumpName provided -> TimeDumpDir falls back to DataDumpDir ("DD").
  {
    TopGridData meta = MakeBaseMeta();
    meta.TimeDumpName = time_name;

    CheckTrue(enzo::io::HasDistinctTimeDump(meta), "distinct when only TimeDumpName set");
    CheckEqStr(enzo::io::EffectiveTimeDumpDir(meta), "DD", "TimeDumpDir falls back to DD");
    enzo::io::FormatDumpPaths(meta, enzo::io::EffectiveTimeDumpName(meta), 2, "0002", "0000", false,
                              enzo::io::EffectiveTimeDumpDir(meta), dumpdir, name, NULL, false);
    CheckEqStr(dumpdir, "./DD0002", "name-only dumpdir");
    CheckEqStr(name, "./DD0002/time0002", "name-only output path");
  }

  // Only TimeDumpDir provided -> TimeDumpName falls back to DataDumpName ("data").
  {
    TopGridData meta = MakeBaseMeta();
    meta.TimeDumpDir = time_dir;

    CheckTrue(enzo::io::HasDistinctTimeDump(meta), "distinct when only TimeDumpDir set");
    CheckEqStr(enzo::io::EffectiveTimeDumpName(meta), "data", "TimeDumpName falls back to data");
    enzo::io::FormatDumpPaths(meta, enzo::io::EffectiveTimeDumpName(meta), 3, "0003", "0000", false,
                              enzo::io::EffectiveTimeDumpDir(meta), dumpdir, name, NULL, false);
    CheckEqStr(dumpdir, "./TT0003", "dir-only dumpdir uses TT even with fallback basename");
    CheckEqStr(name, "./TT0003/data0003", "dir-only output path");

    // Verify cycle dump on the same MetaData still goes to DD!
    enzo::io::FormatDumpPaths(meta, meta.DataDumpName, 3, "0003", "0000", false, NULL, dumpdir,
                              name, NULL, false);
    CheckEqStr(dumpdir, "./DD0003", "cycle dump still uses DD when TimeDumpDir=TT");
    CheckEqStr(name, "./DD0003/data0003", "cycle dump path");
  }
}

void TestSubstringPrefixNoCollision() {
  static char prefix_time_name[] = "data_time";
  static char short_time_name[] = "da";
  static char time_dir[] = "TT";
  char dumpdir[MAX_LINE_LENGTH];
  char name[MAX_LINE_LENGTH];

  // TimeDumpName ("data_time") contains DataDumpName ("data") as prefix.
  {
    TopGridData meta = MakeBaseMeta();
    meta.TimeDumpName = prefix_time_name;
    meta.TimeDumpDir = time_dir;

    enzo::io::FormatDumpPaths(meta, "data_time", 4, "0004", "0000", false, NULL, dumpdir, name,
                              NULL, false);
    CheckEqStr(dumpdir, "./TT0004", "data_time does not collide with data");
    CheckEqStr(name, "./TT0004/data_time0004", "data_time path");
  }

  // TimeDumpName ("da") is a prefix of DataDumpName ("data").
  {
    TopGridData meta = MakeBaseMeta();
    meta.TimeDumpName = short_time_name;
    meta.TimeDumpDir = time_dir;

    enzo::io::FormatDumpPaths(meta, "data", 4, "0004", "0000", false, NULL, dumpdir, name, NULL,
                              false);
    CheckEqStr(dumpdir, "./DD0004", "exact match 'data' beats substring 'da'");
    CheckEqStr(name, "./DD0004/data0004", "exact match 'data' path");
  }
}

void TestCliPostProcessorParsing() {
  static char time_name[] = "time";
  static char time_dir[] = "TT";

  TopGridData meta = MakeBaseMeta();
  meta.TimeDumpName = time_name;
  meta.TimeDumpDir = time_dir;

  char dump_name[MAX_LINE_LENGTH];
  int dump_num = -1;
  const char *dump_dir = NULL;

  CheckTrue(enzo::io::ParseExistingDumpParameterPath("DD0005/data0005", meta, dump_name, dump_num,
                                                     dump_dir),
            "parse DD0005/data0005");
  CheckEqStr(dump_name, "data", "DD0005 name");
  CheckEqInt(dump_num, 5, "DD0005 num");
  CheckEqStr(dump_dir, "DD", "DD0005 dir");

  CheckTrue(enzo::io::ParseExistingDumpParameterPath("TT0012/time0012", meta, dump_name, dump_num,
                                                     dump_dir),
            "parse TT0012/time0012");
  CheckEqStr(dump_name, "time", "TT0012 name");
  CheckEqInt(dump_num, 12, "TT0012 num");
  CheckEqStr(dump_dir, "TT", "TT0012 dir");

  // Dir-only TimeDumpDir ("TT0007/data0007") where TimeDumpName fell back to "data".
  TopGridData meta_dir_only = MakeBaseMeta();
  meta_dir_only.TimeDumpDir = time_dir;
  CheckTrue(enzo::io::ParseExistingDumpParameterPath("TT0007/data0007", meta_dir_only, dump_name,
                                                     dump_num, dump_dir),
            "parse TT0007/data0007");
  CheckEqStr(dump_name, "data", "TT0007 dir-only name");
  CheckEqInt(dump_num, 7, "TT0007 dir-only num");
  CheckEqStr(dump_dir, "TT", "TT0007 dir-only dir");

  // Flat filename without directory ("data0009").
  CheckTrue(
      enzo::io::ParseExistingDumpParameterPath("data0009", meta, dump_name, dump_num, dump_dir),
      "parse flat data0009");
  CheckEqStr(dump_name, "data", "flat data0009 name");
  CheckEqInt(dump_num, 9, "flat data0009 num");
}

void TestConservativeProlongationIssue259() {
  // Reconstruct the 3x3x3 stationary density-minimum vortex stencil from Issue #259:
  // center rho = 0.01, v = (0, 0, 0); surrounding neighbors rho ~ 0.85, |v| <= 0.761518.
  Real rho_p[27] = {};
  Real vx_p[27] = {};
  Real px_p[27] = {};
  auto idx3 = [](int i, int j, int k) { return (k * 3 + j) * 3 + i; };
  for (int k = 0; k < 3; ++k) {
    for (int j = 0; j < 3; ++j) {
      for (int i = 0; i < 3; ++i) {
        const int idx = idx3(i, j, k);
        const bool is_center = (i == 1 && j == 1 && k == 1);
        rho_p[idx] = is_center ? Real(0.01) : Real(0.75314131);
        vx_p[idx] = (j == 0) ? Real(0.761518) : ((j == 2) ? Real(-0.761518) : Real(0.0));
        px_p[idx] = rho_p[idx] * vx_p[idx];
      }
    }
  }

  auto load_rho = [&](int x, int y, int z) { return rho_p[idx3(x, y, z)]; };
  auto load_px = [&](int x, int y, int z) { return px_p[idx3(x, y, z)]; };
  auto load_vx = [&](int x, int y, int z) { return vx_p[idx3(x, y, z)]; };

  std::int32_t err = 0;
  Real rho_bar = 0, rhox = 0, rhoy = 0, rhoz = 0;
  Real px_bar = 0, pxx = 0, pxy = 0, pxz = 0;
  enzo::prolong::compute_second_order_a_slopes_3d(load_rho, 1, 1, 1, Real(1e-20), Real(1e-35), &err,
                                                  rho_bar, rhox, rhoy, rhoz);
  enzo::prolong::compute_second_order_a_slopes_3d(load_px, 1, 1, 1, Real(1e-20), Real(1e-35), &err,
                                                  px_bar, pxx, pxy, pxz);

  Real q_bar = 0, q_min = 0, q_max = 0;
  enzo::prolong::compute_specific_stencil_bounds_3d(load_vx, 1, 1, 1, 3, q_bar, q_min, q_max);
  enzo::prolong::limit_conservative_second_order_a_slopes_3d(rho_bar, rhox, rhoy, rhoz, q_bar,
                                                             q_min, q_max, 2, 2, 2, pxx, pxy, pxz);

  // Evaluate 2x2x2 children via slope path and compare with post-div3d block path.
  Real child_rho[8] = {};
  Real child_vx_slope[8] = {};
  Real child_vx_block[8] = {};
  Real sum_rho = 0;
  Real sum_mom = 0;
  const Real tol_bound =
      (sizeof(Real) == 4) ? static_cast<Real>(50.0) * enzo::real_epsilon : Real(1e-12);
  const Real tol_cons =
      (sizeof(Real) == 4) ? static_cast<Real>(20.0) * enzo::real_epsilon : Real(1e-14);
  const Real tol_match =
      (sizeof(Real) == 4) ? static_cast<Real>(50.0) * enzo::real_epsilon : Real(1e-13);
  for (int k1 = 0; k1 < 2; ++k1) {
    const Real oz = (k1 == 0) ? Real(-0.25) : Real(0.25);
    for (int j1 = 0; j1 < 2; ++j1) {
      const Real oy = (j1 == 0) ? Real(-0.25) : Real(0.25);
      for (int i1 = 0; i1 < 2; ++i1) {
        const Real ox = (i1 == 0) ? Real(-0.25) : Real(0.25);
        const int c = (k1 * 2 + j1) * 2 + i1;
        child_rho[c] = rho_bar + ox * rhox + oy * rhoy + oz * rhoz;
        const Real pc = px_bar + ox * pxx + oy * pxy + oz * pxz;
        child_vx_slope[c] = pc / child_rho[c];
        // Unclamped child velocity (~ +-14.18) fed into host block limiter:
        Real pxx_raw = 0, pxy_raw = 0, pxz_raw = 0, pbar_raw = 0;
        enzo::prolong::compute_second_order_a_slopes_3d(load_px, 1, 1, 1, Real(1e-20), Real(1e-35),
                                                        &err, pbar_raw, pxx_raw, pxy_raw, pxz_raw);
        child_vx_block[c] = (pbar_raw + ox * pxx_raw + oy * pxy_raw + oz * pxz_raw) / child_rho[c];
        sum_rho += child_rho[c];
        sum_mom += pc;
        CheckTrue(std::fabs(child_vx_slope[c]) <= Real(0.761518) + tol_bound,
                  "child velocity bounded by parent stencil max");
      }
    }
  }
  CheckTrue(std::fabs(sum_rho / Real(8.0) - rho_bar) < tol_cons * enzo::max(Real(1.0), rho_bar),
            "exact mass conservation");
  CheckTrue(
      std::fabs(sum_mom / Real(8.0) - px_bar) < tol_cons * enzo::max(Real(1.0), std::fabs(px_bar)),
      "exact momentum conservation");

  const int pdim[3] = {3, 3, 3};
  const int pts[3] = {2, 2, 2};
  const int ref[3] = {2, 2, 2};
  const int tdim[3] = {2, 2, 2};
  enzo::prolong::limit_conservative_prolonged_specific_grid(3, px_p, rho_p, pdim, pts, ref,
                                                            child_vx_block, tdim);
  for (int c = 0; c < 8; ++c) {
    CheckTrue(std::fabs(child_vx_slope[c] - child_vx_block[c]) < tol_match,
              "GPU slope limiter matches host block limiter");
  }

  // Supersonic cold void under DualEnergyFormalism == 0: verify positive internal energy
  // and exact conservation under non_def_child_energy_positivity_gamma.
  const Real E_bar = Real(1.0e-3);
  const Real gamma = enzo::prolong::non_def_child_energy_positivity_gamma(
      E_bar, Real(0.0), Real(0.0), Real(0.0), E_bar, Real(0.76), Real(0.76), Real(0.0), Real(0.0),
      Real(1.0e-4));
  const Real vx_lim = gamma * Real(0.76);
  const Real vy_lim = gamma * Real(0.76);
  const Real eint_lim = E_bar - Real(0.5) * (vx_lim * vx_lim + vy_lim * vy_lim);
  CheckTrue(gamma > Real(0.0) && gamma < Real(1.0), "gamma in (0, 1) for supersonic non-DEF void");
  CheckTrue(eint_lim >= Real(1.0e-4) - tol_cons, "non-DEF child internal energy >= floor");
}

}  // namespace

int main() {
  TestFallbackToDataDump();
  TestDistinctTimeDumpBothAndPartial();
  TestSubstringPrefixNoCollision();
  TestCliPostProcessorParsing();
  TestConservativeProlongationIssue259();
  if (g_failures == 0) {
    std::printf("PASS: test_time_dump_paths\n");
    return 0;
  }
  return 1;
}
