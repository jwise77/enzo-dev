/***********************************************************************
/
/  KALMAN FILTER WARM-START DATABASE & INTERPOLATION (LoadBalancing = 5)
/
/  PURPOSE:
/    Eliminates cold-start prior error on simulation restart and for
/    coarse AMR levels that do not complete a Kalman update on Cycle 1.
/    Interpolates converged Scale-1 LevelCostKalman parameters
/    (theta_0, theta_cell, theta_part, theta_ap, f_cool) from a built-in
/    + optionally user-extended CSV database using physics-normalized
/    log-space inverse-distance-weighted k-NN interpolation.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_LB_KALMAN_WARMSTART_H_
#define ENZO_LB_KALMAN_WARMSTART_H_

#include <cstddef>
#include <string>
#include <vector>

struct LevelHierarchyEntry;

namespace enzo::lb {

struct KalmanWarmStartEntry {
  int gpu_active = 0;
  int num_ranks = 1;
  int threads_per_rank = 1;
  int hydro_method = 0;
  int radiative_cooling = 1;
  int self_gravity = 1;
  int radiative_transfer = 0;
  int num_baryon_fields = 5;
  int precision_bits = 32;
  double grids_per_active_rank = 1.0;
  double mean_pad_cells = 4096.0;
  double pad_act_ratio = 2.5;
  double particles_per_grid = 0.0;
  double theta_0_sec = 0.0;
  double theta_cell_sec = 6.0e-7;
  double theta_part_sec = 1.2e-6;
  double theta_ap_sec = 3.84e-5;
  double f_cool = 0.20;
};

struct KalmanWarmStartQuery {
  int gpu_active = 0;
  int num_ranks = 1;
  int threads_per_rank = 1;
  int hydro_method = 0;
  int radiative_cooling = 1;
  int self_gravity = 1;
  int radiative_transfer = 0;
  int num_baryon_fields = 5;
  int precision_bits = 32;
  double num_grids = 1.0;
  double mean_pad_cells = 4096.0;
  double mean_act_cells = 1024.0;
  double particles_per_grid = 0.0;
};

struct KalmanWarmStartPrediction {
  bool matched = false;
  double theta_0_sec = 0.0;
  double theta_cell_sec = 0.0;
  double theta_part_sec = 0.0;
  double theta_ap_sec = 0.0;
  double f_cool = 0.20;
  double mean_pad_cells = 4096.0;
  double min_distance = 0.0;
};

// Physics-based effective intra-rank concurrency and active-cell work factor
// shared between offline validation and online C++ interpolation.
double WarmStartEffectiveThreadSpeedup(double threads, double gpr_active, double mean_pad_cells,
                                       bool gpu_active) noexcept;
double WarmStartActiveWorkFactor(double pad_act_ratio) noexcept;

class KalmanWarmStartDatabase {
 public:
  static KalmanWarmStartDatabase &instance() noexcept;

  // Loads optional external CSV entries on ROOT_PROCESSOR and broadcasts to all ranks via MPI.
  // Returns number of external entries loaded (0 on missing/empty file; never fatal).
  int LoadExternalCsvOnRootAndBroadcast(const char *csv_path, bool append = true);

  // Direct local CSV loader (primarily for unit tests).
  int LoadFromCsvFile(const char *csv_path, bool append = true);

  // Restores the database strictly to the compiled-in baseline table.
  void ResetToBuiltin() noexcept;

  // Interpolates Scale-1 warm-start parameters for a level's simulation & layout query.
  KalmanWarmStartPrediction Interpolate(const KalmanWarmStartQuery &query,
                                        int k_neighbors = 5) const noexcept;

  std::size_t size() const noexcept { return entries_.size(); }
  std::size_t builtin_size() const noexcept;
  const std::string &loaded_external_path() const noexcept { return external_path_; }

 private:
  KalmanWarmStartDatabase() noexcept;
  std::vector<KalmanWarmStartEntry> entries_;
  std::string external_path_;
};

// Returns false when disabled via ENZO_LB5_WARMSTART=0/false/off.
bool KalmanWarmStartEnabled() noexcept;

// Builds a KalmanWarmStartQuery from current Enzo global physics state + level geometry.
KalmanWarmStartQuery BuildWarmStartQueryFromGlobals(int num_ranks, int threads_per_rank,
                                                    bool gpu_active, int num_baryon_fields,
                                                    double num_grids, double mean_pad_cells,
                                                    double mean_act_cells,
                                                    double particles_per_grid) noexcept;

// Warm-starts all populated levels in LevelArray on startup/restart (loads ENZO_LB5_WARMSTART_DB
// if set). Returns the number of levels warm-started.
int WarmStartAllLevelCostModelsFromHierarchy(LevelHierarchyEntry *LevelArray[], int max_level,
                                             int num_ranks, int threads_per_rank, bool gpu_active);

}  // namespace enzo::lb

#endif  // ENZO_LB_KALMAN_WARMSTART_H_
