/***********************************************************************
/
/  OPENMP ADAPTIVE PARALLELISM STATE AND FORTRAN BRIDGE
/
************************************************************************/

#include <cstdlib>
#include <cstdio>
#include "macros_and_parameters.h"
#include "fortran.def"
#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "lb/EnzoLB5Diag.h"

double ReturnWallTime(void);

namespace enzo_omp {
int g_inner_threads = 1;

static constexpr int kProfMaxLevels = 12;
static double g_prof_time[PROF_COUNT][kProfMaxLevels];
static long long g_prof_calls[PROF_COUNT][kProfMaxLevels];
static unsigned long long g_prof_bytes[PROF_COUNT];
static int g_prof_enabled = -1;

static const char *kProfNames[PROF_COUNT] = {
    "PDF_DepPart", "PDF_PGMF1",  "PDF_PGMF2a", "PDF_PGMF2b", "PDF_COMF",     "PDF_L0Pot",
    "PDF_Pot",     "EL_Grav",    "EL_SAB",     "EL_Hydro",   "EL_Cool",      "EL_PartPush",
    "EL_Star",     "EL_PhysOth", "SBC_Parent", "SBC_Sib",    "UFG_Flux",     "UFG_Proj",
    "EL_Other",    "RH_MoveUp",  "RH_Collect", "RH_FlagDep", "RH_FindSub",   "RH_Interp",
    "RH_CopyOld",  "RH_Other",   "INIT_TOTAL", "IO_DUMP",    "EL_Dt",        "EL_Sib",
    "EL_StarIF",   "EL_Flux",    "RT_Restart", "RT_Total",   "RT_Transport", "RT_LW",
    "RT_Coupled",  "Grackle",    "DEV_H2D",    "DEV_D2H",    "DEV_Alloc"};

bool profile_enabled() {
  if (g_prof_enabled < 0) {
    const char *v = std::getenv("ENZO_OMP_PROFILE");
    g_prof_enabled = (v != NULL && v[0] != '\0' && v[0] != '0') ? 1 : 0;
  }
  return g_prof_enabled == 1;
}

double profile_wtime() {
#ifdef _OPENMP
  return omp_get_wtime();
#else
  return ReturnWallTime();
#endif
}

// Atomically accumulates elapsed wall seconds dt and call count for profiling section sec at
// level (clamped to [0, kProfMaxLevels - 1]), and forwards selected communication/solver
// buckets to enzo::lb5diag when load-balance diagnostics are enabled.
void profile_add(ProfSection sec, int level, double dt) {
  int lv =
      (level < 0) ? 0 : (level >= kProfMaxLevels ? kProfMaxLevels - 1 : static_cast<int>(level));
#ifdef _OPENMP
#pragma omp atomic
#endif
  g_prof_time[sec][lv] += dt;
#ifdef _OPENMP
#pragma omp atomic
#endif
  g_prof_calls[sec][lv] += 1;
  // Mirror selected sections into LB5 communication/solver diagnostics when active.
  if (enzo::lb5diag::enabled()) {
    switch (sec) {
      case PROF_EL_SBC_PARENT:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_SBC_PARENT, lv, dt);
        break;
      case PROF_EL_SBC_SIB:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_SBC_SIB, lv, dt);
        break;
      case PROF_PDF_POT:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_PDF_POT_LOCAL, lv, dt);
        break;
      case PROF_RH_COLLECT:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_RH_COLLECT, lv, dt);
        break;
      case PROF_RH_COPYOLD:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_RH_COPYOLD, lv, dt);
        break;
      case PROF_EL_HYDRO:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_EL_HYDRO, lv, dt);
        break;
      case PROF_RT_TOTAL:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_RT_TOTAL, lv, dt);
        break;
      case PROF_RT_TRANSPORT:
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_RT_TRANSPORT, lv, dt);
        break;
      default:
        break;
    }
  }
}

// Atomically adds transferred or allocated byte count bytes to section sec (no-op if invalid).
void profile_add_bytes(ProfSection sec, std::size_t bytes) {
  if (sec < 0 || sec >= PROF_COUNT) {
    return;
  }
#ifdef _OPENMP
#pragma omp atomic
#endif
  g_prof_bytes[sec] += static_cast<unsigned long long>(bytes);
}

std::size_t profile_bytes(ProfSection sec) {
  if (sec < 0 || sec >= PROF_COUNT) {
    return 0;
  }
  return static_cast<std::size_t>(g_prof_bytes[sec]);
}

// Prints per-section, per-level (L0..L5 and L6+) wall-time summaries, optional device transfer
// byte totals, and device_pool::print_transfer_report to stdout when ENZO_OMP_PROFILE is set.
void profile_report() {
  if (!profile_enabled()) {
    return;
  }
  std::printf("[OMP_PROF] %-14s %8s %8s %8s %8s %8s %8s %8s %8s %9s\n", "Section", "Total", "L0",
              "L1", "L2", "L3", "L4", "L5", "L6+", "Calls");
  double grand_tot = 0.0;
  double lvl_tot[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  // Aggregate time and calls per section, folding levels >= 6 into the L6+ column.
  for (int s = 0; s < PROF_COUNT; s++) {
    double tot = 0.0;
    double l6plus = 0.0;
    long long calls = 0;
    for (int lv = 0; lv < kProfMaxLevels; lv++) {
      tot += g_prof_time[s][lv];
      if (lv >= 6) {
        l6plus += g_prof_time[s][lv];
      }
      calls += g_prof_calls[s][lv];
    }
    if (calls == 0) {
      continue;
    }
    grand_tot += tot;
    for (int lv = 0; lv < 6; lv++) {
      lvl_tot[lv] += g_prof_time[s][lv];
    }
    lvl_tot[6] += l6plus;
    std::printf("[OMP_PROF] %-14s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %9lld\n",
                kProfNames[s], tot, g_prof_time[s][0], g_prof_time[s][1], g_prof_time[s][2],
                g_prof_time[s][3], g_prof_time[s][4], g_prof_time[s][5], l6plus, calls);
  }
  std::printf("[OMP_PROF] %-14s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f\n", "SUM_SECTIONS",
              grand_tot, lvl_tot[0], lvl_tot[1], lvl_tot[2], lvl_tot[3], lvl_tot[4], lvl_tot[5],
              lvl_tot[6]);
  // Emit device H2D/D2H/allocation byte totals only if at least one transfer call ran.
  long long h2d_calls = 0, d2h_calls = 0, alloc_calls = 0;
  for (int lv = 0; lv < kProfMaxLevels; lv++) {
    h2d_calls += g_prof_calls[PROF_DEV_H2D][lv];
    d2h_calls += g_prof_calls[PROF_DEV_D2H][lv];
    alloc_calls += g_prof_calls[PROF_DEV_ALLOC][lv];
  }
  if (h2d_calls > 0 || d2h_calls > 0 || alloc_calls > 0) {
    constexpr double kInvMiB = 1.0 / (1024.0 * 1024.0);
    std::printf(
        "[OMP_PROF_XFER] H2D: %.3f MiB (%lld calls), D2H: %.3f MiB (%lld calls), "
        "DevAlloc: %.3f MiB (%lld calls)\n",
        static_cast<double>(g_prof_bytes[PROF_DEV_H2D]) * kInvMiB, h2d_calls,
        static_cast<double>(g_prof_bytes[PROF_DEV_D2H]) * kInvMiB, d2h_calls,
        static_cast<double>(g_prof_bytes[PROF_DEV_ALLOC]) * kInvMiB, alloc_calls);
  }
  enzo::device_pool::print_transfer_report(grand_tot);
  std::fflush(stdout);
}
}  // namespace enzo_omp

extern "C" int FORTRAN_NAME(enzo_omp_inner_threads)(void) {
  return static_cast<int>(enzo_omp::inner_threads());
}
