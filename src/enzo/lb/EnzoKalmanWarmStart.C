/***********************************************************************
/
/  KALMAN FILTER WARM-START DATABASE & INTERPOLATION (LoadBalancing = 5)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include "lb/EnzoKalmanWarmStart.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "lb/EnzoCostModel.h"

namespace enzo::lb {

namespace {

constexpr KalmanWarmStartEntry kBuiltinEntries[] = {
#include "lb/EnzoKalmanWarmStartBuiltin.inc"
};

constexpr std::size_t kNumBuiltinEntries = sizeof(kBuiltinEntries) / sizeof(kBuiltinEntries[0]);

bool parse_csv_line(const std::string &line, std::vector<std::string> &cols) {
  cols.clear();
  std::stringstream ss(line);
  std::string item;
  while (std::getline(ss, item, ',')) {
    if (!item.empty() && item.back() == '\r') {
      item.pop_back();
    }
    cols.push_back(item);
  }
  return !cols.empty();
}

bool parse_double_strict(const std::string &s, double &out) noexcept {
  if (s.empty()) {
    return false;
  }
  char *endp = nullptr;
  const double v = std::strtod(s.c_str(), &endp);
  if (endp == s.c_str() || !std::isfinite(v)) {
    return false;
  }
  out = v;
  return true;
}

bool parse_int_strict(const std::string &s, int &out) noexcept {
  double v = 0.0;
  if (!parse_double_strict(s, v)) {
    return false;
  }
  out = static_cast<int>(std::llround(v));
  return true;
}

bool read_csv_entries_local(const char *csv_path, std::vector<KalmanWarmStartEntry> &out) {
  out.clear();
  if (csv_path == nullptr || csv_path[0] == '\0') {
    return false;
  }
  std::ifstream fin(csv_path);
  if (!fin.is_open()) {
    return false;
  }
  std::string header;
  if (!std::getline(fin, header)) {
    return false;
  }
  std::vector<std::string> hcols;
  if (!parse_csv_line(header, hcols)) {
    return false;
  }
  std::unordered_map<std::string, std::size_t> idx;
  for (std::size_t i = 0; i < hcols.size(); ++i) {
    idx[hcols[i]] = i;
  }
  const char *req_cols[] = {
      "gpu_active",         "num_ranks",
      "threads_per_rank",   "hydro_method",
      "radiative_cooling",  "self_gravity",
      "radiative_transfer", "num_baryon_fields",
      "precision_bits",     "grids_per_active_rank",
      "mean_pad_cells",     "pad_act_ratio",
      "particles_per_grid", "theta_0_sec",
      "theta_cell_sec",     "theta_part_sec",
      "theta_ap_sec",       "f_cool",
  };
  for (const char *col : req_cols) {
    if (idx.find(col) == idx.end()) {
      return false;
    }
  }

  std::string line;
  std::vector<std::string> cols;
  while (std::getline(fin, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    if (!parse_csv_line(line, cols) || cols.size() < hcols.size()) {
      continue;
    }
    KalmanWarmStartEntry e{};
    bool ok = true;
    ok = ok && parse_int_strict(cols[idx["gpu_active"]], e.gpu_active);
    ok = ok && parse_int_strict(cols[idx["num_ranks"]], e.num_ranks);
    ok = ok && parse_int_strict(cols[idx["threads_per_rank"]], e.threads_per_rank);
    ok = ok && parse_int_strict(cols[idx["hydro_method"]], e.hydro_method);
    ok = ok && parse_int_strict(cols[idx["radiative_cooling"]], e.radiative_cooling);
    ok = ok && parse_int_strict(cols[idx["self_gravity"]], e.self_gravity);
    ok = ok && parse_int_strict(cols[idx["radiative_transfer"]], e.radiative_transfer);
    ok = ok && parse_int_strict(cols[idx["num_baryon_fields"]], e.num_baryon_fields);
    ok = ok && parse_int_strict(cols[idx["precision_bits"]], e.precision_bits);
    ok = ok && parse_double_strict(cols[idx["grids_per_active_rank"]], e.grids_per_active_rank);
    ok = ok && parse_double_strict(cols[idx["mean_pad_cells"]], e.mean_pad_cells);
    ok = ok && parse_double_strict(cols[idx["pad_act_ratio"]], e.pad_act_ratio);
    ok = ok && parse_double_strict(cols[idx["particles_per_grid"]], e.particles_per_grid);
    ok = ok && parse_double_strict(cols[idx["theta_0_sec"]], e.theta_0_sec);
    ok = ok && parse_double_strict(cols[idx["theta_cell_sec"]], e.theta_cell_sec);
    ok = ok && parse_double_strict(cols[idx["theta_part_sec"]], e.theta_part_sec);
    ok = ok && parse_double_strict(cols[idx["theta_ap_sec"]], e.theta_ap_sec);
    ok = ok && parse_double_strict(cols[idx["f_cool"]], e.f_cool);
    if (!ok || !(e.mean_pad_cells > 0.0) || !(e.theta_cell_sec > 0.0) || !(e.theta_0_sec >= 0.0)) {
      continue;
    }
    e.num_ranks = std::max(1, e.num_ranks);
    e.threads_per_rank = std::max(1, e.threads_per_rank);
    e.num_baryon_fields = std::max(1, e.num_baryon_fields);
    e.precision_bits = std::max(32, e.precision_bits);
    e.grids_per_active_rank = std::max(1.0, e.grids_per_active_rank);
    e.pad_act_ratio = std::max(1.0, e.pad_act_ratio);
    e.particles_per_grid = std::max(0.0, e.particles_per_grid);
    e.f_cool = std::clamp(e.f_cool, 0.05, 0.85);
    out.push_back(e);
  }
  return !out.empty();
}

}  // namespace

double WarmStartEffectiveThreadSpeedup(double threads, double gpr_active, double mean_pad_cells,
                                       bool gpu_active) noexcept {
  if (gpu_active) {
    return 1.0;
  }
  const double t_val = std::max(1.0, threads);
  double g_val = std::max(1.0, gpr_active);
  if (mean_pad_cells >= 16384.0) {
    g_val = std::max(g_val, 0.65 * t_val);
  }
  if (g_val <= 1.05 && mean_pad_cells < 16384.0) {
    return 1.0;
  }
  const double sched = (g_val * t_val) / (g_val + 0.85 * std::max(0.0, t_val - 1.0));
  const double bw_eff = 1.0 / (1.0 + 0.045 * std::max(0.0, t_val - 1.0));
  return std::max(1.0, sched * bw_eff);
}

double WarmStartActiveWorkFactor(double pad_act_ratio) noexcept {
  const double act_frac = std::clamp(1.0 / std::max(1.0, pad_act_ratio), 0.10, 1.0);
  return 0.55 + 0.45 * act_frac;
}

KalmanWarmStartDatabase::KalmanWarmStartDatabase() noexcept {
  ResetToBuiltin();
}

KalmanWarmStartDatabase &KalmanWarmStartDatabase::instance() noexcept {
  static KalmanWarmStartDatabase db;
  return db;
}

std::size_t KalmanWarmStartDatabase::builtin_size() const noexcept {
  return kNumBuiltinEntries;
}

void KalmanWarmStartDatabase::ResetToBuiltin() noexcept {
  entries_.assign(kBuiltinEntries, kBuiltinEntries + kNumBuiltinEntries);
  external_path_.clear();
}

int KalmanWarmStartDatabase::LoadExternalCsvOnRootAndBroadcast(const char *csv_path, bool append) {
  std::vector<KalmanWarmStartEntry> loaded;
  int count = 0;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (read_csv_entries_local(csv_path, loaded)) {
      count = static_cast<int>(loaded.size());
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&count, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (count > 0) {
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        loaded.resize(static_cast<std::size_t>(count));
      }
      MPI_Bcast(loaded.data(), count * static_cast<int>(sizeof(KalmanWarmStartEntry)), MPI_BYTE,
                ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
  }
#endif
  if (count > 0) {
    if (!append) {
      entries_.clear();
    }
    entries_.insert(entries_.end(), loaded.begin(), loaded.end());
    external_path_ = (csv_path != nullptr) ? csv_path : "";
  }
  return count;
}

KalmanWarmStartPrediction KalmanWarmStartDatabase::Interpolate(const KalmanWarmStartQuery &query,
                                                               int k_neighbors) const noexcept {
  KalmanWarmStartPrediction out{};
  if (entries_.empty() || k_neighbors <= 0) {
    return out;
  }

  const bool gpu_q = (query.gpu_active != 0);
  const double q_npad = std::max(1.0, query.mean_pad_cells);
  const double q_nact = std::max(1.0, query.mean_act_cells);
  const double q_pa = std::max(1.0, q_npad / q_nact);
  const double q_P = static_cast<double>(std::max(1, query.num_ranks));
  const double q_ng = std::max(1.0, query.num_grids);
  const double q_active_ranks = std::min(q_P, q_ng);
  const double q_gpr = std::max(1.0, q_ng / std::max(1.0, q_active_ranks));
  const double q_T = static_cast<double>(std::max(1, query.threads_per_rank));
  const double q_part = std::max(0.0, query.particles_per_grid);
  const double q_nbf = static_cast<double>(std::max(1, query.num_baryon_fields));
  const double q_prec = static_cast<double>(std::max(32, query.precision_bits));

  const double q_teff = WarmStartEffectiveThreadSpeedup(q_T, q_gpr, q_npad, gpu_q);
  const double q_af = WarmStartActiveWorkFactor(q_pa);

  std::vector<std::pair<double, std::size_t>> dists;
  dists.reserve(entries_.size());

  const double ln_q_npad = std::log(q_npad);
  const double ln_q_pa = std::log(q_pa);
  const double ln_q_gpr = std::log(q_gpr);
  const double ln_q_T = std::log(q_T);
  const double ln_q_part = std::log1p(q_part);

  for (std::size_t i = 0; i < entries_.size(); ++i) {
    const KalmanWarmStartEntry &r = entries_[i];
    if ((r.gpu_active != 0) != gpu_q) {
      continue;
    }
    const double d_npad = (ln_q_npad - std::log(std::max(1.0, r.mean_pad_cells))) / 0.80;
    const double d_pa = (ln_q_pa - std::log(std::max(1.0, r.pad_act_ratio))) / 0.40;
    const double d_gpr = (ln_q_gpr - std::log(std::max(1.0, r.grids_per_active_rank))) / 1.00;
    const double d_T =
        (ln_q_T - std::log(static_cast<double>(std::max(1, r.threads_per_rank)))) / 1.50;
    const double d_part = (ln_q_part - std::log1p(std::max(0.0, r.particles_per_grid))) / 3.00;
    double d_phys = 0.0;
    if (query.hydro_method != r.hydro_method) {
      d_phys += 2.0;
    }
    if (query.radiative_cooling != r.radiative_cooling) {
      d_phys += 1.5;
    }
    if (query.self_gravity != r.self_gravity) {
      d_phys += 1.5;
    }
    if (query.radiative_transfer != r.radiative_transfer) {
      d_phys += 0.5;
    }
    const double d2 = d_npad * d_npad + d_pa * d_pa + d_gpr * d_gpr + d_T * d_T + d_part * d_part +
                      d_phys * d_phys;
    dists.emplace_back(d2, i);
  }

  if (dists.empty()) {
    return out;
  }

  const std::size_t k_use = std::min(static_cast<std::size_t>(k_neighbors), dists.size());
  std::partial_sort(dists.begin(), dists.begin() + static_cast<std::ptrdiff_t>(k_use), dists.end(),
                    [](const auto &a, const auto &b) { return a.first < b.first; });

  double w_sum = 0.0;
  for (std::size_t j = 0; j < k_use; ++j) {
    w_sum += 1.0 / (dists[j].first + 0.20);
  }
  if (!(w_sum > 0.0)) {
    return out;
  }

  double log_base_core = 0.0;
  double alpha0_w = 0.0;
  double log_pw = 0.0;
  double log_apw = 0.0;
  double fc_w = 0.0;

  for (std::size_t j = 0; j < k_use; ++j) {
    const double w = (1.0 / (dists[j].first + 0.20)) / w_sum;
    const KalmanWarmStartEntry &r = entries_[dists[j].second];
    const double r_npad = std::max(1.0, r.mean_pad_cells);
    const double r_teff =
        WarmStartEffectiveThreadSpeedup(static_cast<double>(std::max(1, r.threads_per_rank)),
                                        r.grids_per_active_rank, r_npad, gpu_q);
    const double r_af = WarmStartActiveWorkFactor(r.pad_act_ratio);
    const double r_nbf = static_cast<double>(std::max(1, r.num_baryon_fields));
    const double r_prec = static_cast<double>(std::max(32, r.precision_bits));
    const double field_scale = std::pow(q_nbf / r_nbf, 0.45) * std::pow(q_prec / r_prec, 0.35);

    const double th_bar_r = std::max(1.0e-18, r.theta_0_sec + r_npad * r.theta_cell_sec);
    const double thc_r = std::max(1.0e-15, r.theta_cell_sec);
    const double base_core = (th_bar_r / r_npad) * r_teff / r_af * field_scale;
    const double alpha0 = std::clamp(r.theta_0_sec / th_bar_r, 0.0, 0.50);
    const double pw_r = std::clamp(r.theta_part_sec / thc_r, 0.1, 15.0);
    const double apw_r = std::clamp(r.theta_ap_sec / thc_r, 1.0, 200.0);

    log_base_core += w * std::log(std::max(1.0e-15, base_core));
    alpha0_w += w * alpha0;
    log_pw += w * std::log(pw_r);
    log_apw += w * std::log(apw_r);
    fc_w += w * r.f_cool;
  }

  const double pred_eff_cell = std::exp(log_base_core) * q_af / q_teff;
  const double pred_th_bar = pred_eff_cell * q_npad;
  const double max_alpha0 = gpu_q ? (2048.0 / (q_npad + 2048.0)) : (1024.0 / (q_npad + 1024.0));
  const double alpha0_c = std::clamp(alpha0_w, 0.0, max_alpha0);

  out.matched = true;
  out.theta_0_sec = alpha0_c * pred_th_bar;
  out.theta_cell_sec = std::max(kMinThetaCellSec, (1.0 - alpha0_c) * pred_eff_cell);
  out.theta_part_sec = std::clamp(out.theta_cell_sec * std::exp(log_pw), kMinThetaCellSec,
                                  15.0 * out.theta_cell_sec);
  out.theta_ap_sec = std::clamp(out.theta_cell_sec * std::exp(log_apw), out.theta_part_sec,
                                200.0 * out.theta_cell_sec);
  out.f_cool = std::clamp(fc_w, 0.05, 0.85);
  out.mean_pad_cells = q_npad;
  out.min_distance = std::sqrt(dists[0].first);
  return out;
}

bool KalmanWarmStartEnabled() noexcept {
  const char *env = std::getenv("ENZO_LB5_WARMSTART");
  if (env == nullptr || env[0] == '\0') {
    return true;
  }
  return (std::strcmp(env, "0") != 0 && std::strcmp(env, "false") != 0 &&
          std::strcmp(env, "FALSE") != 0 && std::strcmp(env, "off") != 0 &&
          std::strcmp(env, "OFF") != 0);
}

KalmanWarmStartQuery BuildWarmStartQueryFromGlobals(int num_ranks, int threads_per_rank,
                                                    bool gpu_active, int num_baryon_fields,
                                                    double num_grids, double mean_pad_cells,
                                                    double mean_act_cells,
                                                    double particles_per_grid) noexcept {
  KalmanWarmStartQuery q{};
  q.gpu_active = gpu_active ? 1 : 0;
  q.num_ranks = std::max(1, num_ranks);
  q.threads_per_rank = std::max(1, threads_per_rank);
  q.hydro_method = static_cast<int>(HydroMethod);
  q.radiative_cooling = (RadiativeCooling != 0) ? 1 : 0;
  q.self_gravity = (SelfGravity != 0) ? 1 : 0;
#ifdef TRANSFER
  q.radiative_transfer = (RadiativeTransfer != 0) ? 1 : 0;
#else
  q.radiative_transfer = 0;
#endif
  q.num_baryon_fields = (num_baryon_fields > 0) ? num_baryon_fields : 5;
  q.precision_bits = static_cast<int>(sizeof(Real) * 8u);
  q.num_grids = std::max(1.0, num_grids);
  q.mean_pad_cells = std::max(1.0, mean_pad_cells);
  q.mean_act_cells = std::max(1.0, mean_act_cells);
  q.particles_per_grid = std::max(0.0, particles_per_grid);
  return q;
}

int WarmStartAllLevelCostModelsFromHierarchy(LevelHierarchyEntry *LevelArray[], int max_level,
                                             int num_ranks, int threads_per_rank, bool gpu_active) {
  if (LevelArray == nullptr) {
    return 0;
  }
  auto &db = KalmanWarmStartDatabase::instance();
  int hdr[2] = {0, 0};  // [0] = warm-start enabled on root, [1] = root external CSV path length
  std::string root_ext_path;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    hdr[0] = KalmanWarmStartEnabled() ? 1 : 0;
    if (hdr[0] != 0) {
      const char *ext_path = std::getenv("ENZO_LB5_WARMSTART_DB");
      if (ext_path != nullptr && ext_path[0] != '\0' && db.loaded_external_path() != ext_path) {
        root_ext_path = ext_path;
        hdr[1] = static_cast<int>(root_ext_path.size());
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(hdr, 2, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
    if (hdr[1] > 0) {
      if (MyProcessorNumber != ROOT_PROCESSOR) {
        root_ext_path.resize(static_cast<std::size_t>(hdr[1]));
      }
      MPI_Bcast(root_ext_path.data(), hdr[1], MPI_CHAR, ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
  }
#endif
  if (hdr[0] == 0) {
    return 0;
  }
  if (hdr[1] > 0) {
    db.LoadExternalCsvOnRootAndBroadcast(root_ext_path.c_str(), /*append=*/true);
  }

  const int lim = std::min(std::max(0, max_level), MAX_DEPTH_OF_HIERARCHY - 1);
  int warmed = 0;
  for (int l = 0; l <= lim; ++l) {
    int ng = 0;
    int nbf = 0;
    double sum_pad = 0.0;
    double sum_act = 0.0;
    double sum_part = 0.0;
    for (LevelHierarchyEntry *tmp = LevelArray[l]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      ++ng;
      if (nbf <= 0) {
        nbf = std::max<int>(0, g->ReturnNumberOfBaryonFields());
      }
      sum_pad += ComputeGridPaddedCells(g);
      sum_act += std::max(1.0, static_cast<double>(g->GetActiveSize()));
      sum_part += static_cast<double>(std::max<int>(0, g->ReturnNumberOfParticles()));
    }
    if (ng <= 0) {
      continue;
    }
    const double inv_ng = 1.0 / static_cast<double>(ng);
    const KalmanWarmStartQuery q = BuildWarmStartQueryFromGlobals(
        num_ranks, threads_per_rank, gpu_active, nbf, static_cast<double>(ng), sum_pad * inv_ng,
        sum_act * inv_ng, sum_part * inv_ng);
    const KalmanWarmStartPrediction pred = db.Interpolate(q);
    if (pred.matched) {
      GetLevelCostKalman(l).WarmStart(pred.theta_0_sec, pred.theta_cell_sec, pred.theta_part_sec,
                                      pred.theta_ap_sec, pred.f_cool, pred.mean_pad_cells);
      ++warmed;
    }
  }
  return warmed;
}

}  // namespace enzo::lb
