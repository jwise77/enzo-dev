/***********************************************************************
/
/  OPENMP ADAPTIVE PARALLELISM STATE AND FORTRAN BRIDGE
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif
#include <cstdlib>
#include <cstdio>
#include "macros_and_parameters.h"
#include "fortran.def"
#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GravityLevelGraphCache.h"
#include "graph/MorayWavefrontGraph.h"
#include "graph/PpmLevelGraphCache.h"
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
    "PDF_DepPart", "PDF_PGMF1",   "PDF_PGMF2a",  "PDF_PGMF2b",  "PDF_COMF",     "PDF_L0Pot",
    "PDF_Pot",     "EL_Grav",     "EL_SAB",      "EL_Hydro",    "EL_Cool",      "EL_PartPush",
    "EL_Star",     "EL_PhysOth",  "SBC_Parent",  "SBC_Sib",     "UFG_Flux",     "UFG_Proj",
    "EL_Other",    "RH_MoveUp",   "RH_Collect",  "RH_FlagDep",  "RH_FindSub",   "RH_Interp",
    "RH_CopyOld",  "RH_Other",    "INIT_TOTAL",  "IO_DUMP",     "EL_Dt",        "EL_Sib",
    "EL_StarIF",   "EL_Flux",     "RT_Restart",  "RT_Total",    "RT_Transport", "RT_LW",
    "RT_Coupled",  "RT_SubgridM", "RT_OvSetup",  "RT_OvPlan",   "RT_OvT1",      "RT_OvT2",
    "RT_OvTear",   "RT_OvBcast",  "RT_TrWalk",   "RT_TrAsync",  "RT_TrMerge",   "RT_TrT2Red",
    "RT_TrRed",    "RT_InitFin",  "RT_TempFlds", "RT_SuperSrc", "RH_Share",     "RH_LB",
    "Grackle",     "DEV_H2D",     "DEV_D2H",     "DEV_Alloc"};

// Evaluates ENZO_OMP_PROFILE purely locally (zero MPI so lazy calls inside
// ScopedProfile constructors or OpenMP regions can never deadlock).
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

// Prints per-section, per-level (L0..L5 and L6+) wall-time summaries, optional
// multi-rank [OMP_PROF_ALL] min/mean/max tables via MPI_Reduce, device transfer
// byte totals, and device_pool::print_transfer_report to stdout. Must be called
// on all ranks when MPI > 1 (rank 0 prints).
void profile_report() {
  int my_rank = 0;
  int nranks = 1;
  int loc_enabled = profile_enabled() ? 1 : 0;
  int any_enabled = loc_enabled;
#ifdef USE_MPI
  int mpi_init = 0;
  int mpi_fin = 0;
  MPI_Initialized(&mpi_init);
  MPI_Finalized(&mpi_fin);
  if (mpi_init && !mpi_fin) {
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    if (nranks > 1) {
      MPI_Allreduce(&loc_enabled, &any_enabled, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
  }
#endif
  if (any_enabled == 0) {
    return;
  }

  double loc_tot[PROF_COUNT];
  long long loc_calls[PROF_COUNT];
  for (int s = 0; s < PROF_COUNT; ++s) {
    double tot = 0.0;
    long long calls = 0;
    for (int lv = 0; lv < kProfMaxLevels; ++lv) {
      tot += g_prof_time[s][lv];
      calls += g_prof_calls[s][lv];
    }
    loc_tot[s] = tot;
    loc_calls[s] = calls;
  }

  // Reduce per-section totals (sum/min/max) onto rank 0 for the summary tables.
  double sum_tot[PROF_COUNT];
  double min_tot[PROF_COUNT];
  double max_tot[PROF_COUNT];
  long long max_calls[PROF_COUNT];
  for (int s = 0; s < PROF_COUNT; ++s) {
    sum_tot[s] = loc_tot[s];
    min_tot[s] = loc_tot[s];
    max_tot[s] = loc_tot[s];
    max_calls[s] = loc_calls[s];
  }
#ifdef USE_MPI
  if (nranks > 1) {
    MPI_Reduce(loc_tot, sum_tot, PROF_COUNT, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(loc_tot, min_tot, PROF_COUNT, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
    MPI_Reduce(loc_tot, max_tot, PROF_COUNT, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(loc_calls, max_calls, PROF_COUNT, MPI_LONG_LONG, MPI_MAX, 0, MPI_COMM_WORLD);
  }
#endif

  if (my_rank != 0) {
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
  if (nranks > 1) {
    std::printf("[OMP_PROF_ALL] %-14s %8s %8s %8s %7s %9s\n", "Section", "Mean", "Min", "Max",
                "Max/Mn", "MaxCalls");
    for (int s = 0; s < PROF_COUNT; ++s) {
      if (max_calls[s] == 0) {
        continue;
      }
      const double mean = sum_tot[s] / static_cast<double>(nranks);
      const double ratio = (mean > 1.0e-6) ? (max_tot[s] / mean) : 1.0;
      std::printf("[OMP_PROF_ALL] %-14s %8.3f %8.3f %8.3f %7.2f %9lld\n", kProfNames[s], mean,
                  min_tot[s], max_tot[s], ratio, max_calls[s]);
    }
  }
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
  {
    const auto ppm_st = enzo::graph::get_ppm_graph_cache_stats(false);
    const auto mg_st = enzo::graph::get_mg_graph_cache_stats(false);
    const auto rt_st = enzo::graph::get_moray_graph_stats(false);
    const bool any_graph_activity =
        enzo::graph::graphs_enabled() || ppm_st.launches > 0 || ppm_st.misses > 0 ||
        mg_st.launches > 0 || mg_st.misses > 0 || mg_st.heavy_rejects > 0 ||
        rt_st.launches > 0 || rt_st.misses > 0 || rt_st.non_hi_skips > 0;
    if (any_graph_activity) {
      auto *gbe = enzo::graph::active_backend();
      const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
      const int cond = (gbe != nullptr && gbe->supports_conditional_nodes()) ? 1 : 0;
      std::printf(
          "[OMP_GPU_GRAPH] Backend=%s cond=%d | PPM: hits=%llu misses=%llu launches=%llu "
          "fb=%llu evict=%llu | MG: hits=%llu misses=%llu launches=%llu heavy_rej=%llu "
          "evict=%llu | Moray: hits=%llu misses=%llu launches=%llu hops=%llu non_hi_skip=%llu "
          "evict=%llu\n",
          bname, cond, static_cast<unsigned long long>(ppm_st.hits),
          static_cast<unsigned long long>(ppm_st.misses),
          static_cast<unsigned long long>(ppm_st.launches),
          static_cast<unsigned long long>(ppm_st.fallback_triggers),
          static_cast<unsigned long long>(ppm_st.vram_evictions),
          static_cast<unsigned long long>(mg_st.hits),
          static_cast<unsigned long long>(mg_st.misses),
          static_cast<unsigned long long>(mg_st.launches),
          static_cast<unsigned long long>(mg_st.heavy_rejects),
          static_cast<unsigned long long>(mg_st.vram_evictions),
          static_cast<unsigned long long>(rt_st.hits),
          static_cast<unsigned long long>(rt_st.misses),
          static_cast<unsigned long long>(rt_st.launches),
          static_cast<unsigned long long>(rt_st.hops),
          static_cast<unsigned long long>(rt_st.non_hi_skips),
          static_cast<unsigned long long>(rt_st.vram_evictions));
    }
  }
  std::fflush(stdout);
}
}  // namespace enzo_omp

extern "C" int FORTRAN_NAME(enzo_omp_inner_threads)(void) {
  return static_cast<int>(enzo_omp::inner_threads());
}
