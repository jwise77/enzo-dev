/***********************************************************************
/
/  OPENMP ADAPTIVE PARALLELISM STATE AND FORTRAN BRIDGE
/
************************************************************************/

#include <cstdlib>
#include <cstdio>
#include "macros_and_parameters.h"
#include "fortran.def"
#include "EnzoOpenMP.h"

double ReturnWallTime(void);

namespace enzo_omp {
int g_inner_threads = 1;

static constexpr int kProfMaxLevels = 12;
static double g_prof_time[PROF_COUNT][kProfMaxLevels];
static long long g_prof_calls[PROF_COUNT][kProfMaxLevels];
static int g_prof_enabled = -1;

static const char *kProfNames[PROF_COUNT] = {
    "PDF_DepPart", "PDF_PGMF1",  "PDF_PGMF2a", "PDF_PGMF2b", "PDF_COMF",     "PDF_L0Pot",
    "PDF_Pot",     "EL_Grav",    "EL_SAB",     "EL_Hydro",   "EL_Cool",      "EL_PartPush",
    "EL_Star",     "EL_PhysOth", "SBC_Parent", "SBC_Sib",    "UFG_Flux",     "UFG_Proj",
    "EL_Other",    "RH_MoveUp",  "RH_Collect", "RH_FlagDep", "RH_FindSub",   "RH_Interp",
    "RH_CopyOld",  "RH_Other",   "INIT_TOTAL", "IO_DUMP",    "EL_Dt",        "EL_Sib",
    "EL_StarIF",   "EL_Flux",    "RT_Restart", "RT_Total",   "RT_Transport", "RT_LW",
    "RT_Coupled",  "Grackle"};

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

void profile_add(ProfSection sec, Eint level, double dt) {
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
}

void profile_report() {
  if (!profile_enabled()) {
    return;
  }
  std::printf("[OMP_PROF] %-14s %8s %8s %8s %8s %8s %8s %8s %8s %9s\n", "Section", "Total", "L0",
              "L1", "L2", "L3", "L4", "L5", "L6+", "Calls");
  double grand_tot = 0.0;
  double lvl_tot[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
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
  std::fflush(stdout);
}
}  // namespace enzo_omp

extern "C" Eint FORTRAN_NAME(enzo_omp_inner_threads)(void) {
  return static_cast<Eint>(enzo_omp::inner_threads());
}
