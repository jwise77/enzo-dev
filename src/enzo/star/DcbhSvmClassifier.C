/***********************************************************************
/
/  PRIES & WISE (2026) SVM DCBH HEAVY-SEED CLASSIFIER IMPLEMENTATION
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include <hdf5.h>

#include "star/DcbhSvmClassifier.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "macros_and_parameters.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "typedefs.h"
#include "global_data.h"

namespace enzo::star {

namespace {

bool ReadDoubleAttr(hid_t grp, const char *name, double &out, std::string &err_out) {
  const hid_t attr = H5Aopen(grp, name, H5P_DEFAULT);
  if (attr < 0) {
    err_out = std::string("Missing HDF5 double attribute '") + name + "'";
    return false;
  }
  const herr_t rc = H5Aread(attr, H5T_NATIVE_DOUBLE, &out);
  H5Aclose(attr);
  if (rc < 0) {
    err_out = std::string("Failed to read HDF5 double attribute '") + name + "'";
    return false;
  }
  return true;
}

bool ReadIntAttr(hid_t grp, const char *name, int &out, std::string &err_out) {
  const hid_t attr = H5Aopen(grp, name, H5P_DEFAULT);
  if (attr < 0) {
    err_out = std::string("Missing HDF5 int attribute '") + name + "'";
    return false;
  }
  const herr_t rc = H5Aread(attr, H5T_NATIVE_INT, &out);
  H5Aclose(attr);
  if (rc < 0) {
    err_out = std::string("Failed to read HDF5 int attribute '") + name + "'";
    return false;
  }
  return true;
}

// Reads a 1D/ND HDF5 double dataset of exact element count expected_count from group grp
// into out (using H5T_NATIVE_DOUBLE). Closes all HDF5 handles on all paths; returns false
// with an error description in err_out on missing dataset, size mismatch, or read failure.
bool ReadDoubleDataset(hid_t grp, const char *name, std::size_t expected_count,
                       std::vector<double> &out, std::string &err_out) {
  const hid_t dset = H5Dopen2(grp, name, H5P_DEFAULT);
  if (dset < 0) {
    err_out = std::string("Missing HDF5 dataset '") + name + "'";
    return false;
  }
  const hid_t space = H5Dget_space(dset);
  const hssize_t npts = (space >= 0) ? H5Sget_simple_extent_npoints(space) : -1;
  if (space >= 0) {
    H5Sclose(space);
  }
  if (npts <= 0 || static_cast<std::size_t>(npts) != expected_count) {
    H5Dclose(dset);
    err_out = std::string("Unexpected element count in dataset '") + name + "'";
    return false;
  }
  out.resize(expected_count);
  const herr_t rc = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
  H5Dclose(dset);
  if (rc < 0) {
    err_out = std::string("Failed reading dataset '") + name + "'";
    return false;
  }
  return true;
}

// Reads a 1D/ND HDF5 32-bit int dataset of exact element count expected_count from group grp
// into out (using H5T_NATIVE_INT). Closes all HDF5 handles on all paths; returns false with
// an error description in err_out on missing dataset, size mismatch, or read failure.
bool ReadIntDataset(hid_t grp, const char *name, std::size_t expected_count, std::vector<int> &out,
                    std::string &err_out) {
  const hid_t dset = H5Dopen2(grp, name, H5P_DEFAULT);
  if (dset < 0) {
    err_out = std::string("Missing HDF5 dataset '") + name + "'";
    return false;
  }
  const hid_t space = H5Dget_space(dset);
  const hssize_t npts = (space >= 0) ? H5Sget_simple_extent_npoints(space) : -1;
  if (space >= 0) {
    H5Sclose(space);
  }
  if (npts <= 0 || static_cast<std::size_t>(npts) != expected_count) {
    H5Dclose(dset);
    err_out = std::string("Unexpected element count in dataset '") + name + "'";
    return false;
  }
  out.resize(expected_count);
  const herr_t rc = H5Dread(dset, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
  H5Dclose(dset);
  if (rc < 0) {
    err_out = std::string("Failed reading dataset '") + name + "'";
    return false;
  }
  return true;
}

// Opens HDF5 bundle filename on ROOT_PROCESSOR, validates `/Models/<subset_name>` metadata
// (kernel type, degree, bounded feature/SV counts preventing 32-bit MPI count overflow, and
// finite scalar weights), and loads all support-vector and transform datasets into out.
// Host-only, called exclusively on ROOT_PROCESSOR prior to MPI_Bcast.
bool LoadModelOnRoot(const std::string &filename, const std::string &subset_name, DcbhSvmModel &out,
                     std::string &err_out) {
  out.clear();
  // Step 1: Open the HDF5 archive and locate `/Models/<subset_name>`.
  const hid_t file_id = H5Fopen(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file_id < 0) {
    err_out = "Failed to open DCBH SVM HDF5 bundle: " + filename;
    return false;
  }
  const std::string grp_path = "/Models/" + subset_name;
  const htri_t exists = H5Lexists(file_id, grp_path.c_str(), H5P_DEFAULT);
  if (exists <= 0) {
    H5Fclose(file_id);
    err_out = "Missing HDF5 group '" + grp_path + "' in " + filename;
    return false;
  }
  const hid_t grp = H5Gopen2(file_id, grp_path.c_str(), H5P_DEFAULT);
  if (grp < 0) {
    H5Fclose(file_id);
    err_out = "Failed to open HDF5 group '" + grp_path + "' in " + filename;
    return false;
  }

  // Step 2: Read scalar kernel/Platt attributes and bound counts for 32-bit MPI_Bcast safety.
  int has_platt_int = 0;
  const bool ok_attrs = ReadIntAttr(grp, "kernel_type", out.kernel_type, err_out) &&
                        ReadIntAttr(grp, "degree", out.degree, err_out) &&
                        ReadIntAttr(grp, "has_platt", has_platt_int, err_out) &&
                        ReadIntAttr(grp, "n_sv", out.n_sv, err_out) &&
                        ReadIntAttr(grp, "n_features", out.n_features, err_out) &&
                        ReadDoubleAttr(grp, "gamma", out.gamma, err_out) &&
                        ReadDoubleAttr(grp, "coef0", out.coef0, err_out) &&
                        ReadDoubleAttr(grp, "intercept", out.intercept, err_out) &&
                        ReadDoubleAttr(grp, "probA", out.prob_a, err_out) &&
                        ReadDoubleAttr(grp, "probB", out.prob_b, err_out);
  constexpr int kMaxSvmFeatures = 1024;
  const bool valid_dims = (out.n_sv > 0) && (out.n_features > 0) &&
                          (out.n_features <= kMaxSvmFeatures) &&
                          (out.n_sv <= std::numeric_limits<int>::max() / out.n_features);
  const bool valid_meta = (out.kernel_type >= 0) && (out.kernel_type <= 2) && (out.degree >= 1) &&
                          std::isfinite(out.gamma) && std::isfinite(out.coef0) &&
                          std::isfinite(out.intercept) && std::isfinite(out.prob_a) &&
                          std::isfinite(out.prob_b);
  if (!ok_attrs || !valid_dims || !valid_meta) {
    if (ok_attrs) {
      err_out = "Invalid SVM metadata dimensions/kernel in " + grp_path;
    }
    H5Gclose(grp);
    H5Fclose(file_id);
    out.clear();
    return false;
  }
  out.has_platt = (has_platt_int != 0);
  out.subset_name = subset_name;

  // Step 3: Load row-major support vectors, dual coefficients, and feature transform metadata.
  const std::size_t n_sv = static_cast<std::size_t>(out.n_sv);
  const std::size_t n_feat = static_cast<std::size_t>(out.n_features);
  const bool ok_data =
      ReadDoubleDataset(grp, "support_vectors", n_sv * n_feat, out.support_vectors, err_out) &&
      ReadDoubleDataset(grp, "dual_coef", n_sv, out.dual_coef, err_out) &&
      ReadIntDataset(grp, "feature_ids", n_feat, out.feature_ids, err_out) &&
      ReadIntDataset(grp, "transform_ids", n_feat, out.transform_ids, err_out) &&
      ReadDoubleDataset(grp, "feature_min_clamp", n_feat, out.feature_min_clamp, err_out);

  H5Gclose(grp);
  H5Fclose(file_id);
  if (!ok_data) {
    out.clear();
    return false;
  }
  return true;
}

}  // namespace

// Maps canonical Pries & Wise (2026) feature IDs [0..15] to the corresponding raw CGS /
// solar-unit field in DcbhHaloFeatureInputs (sign and magnitude IDs share the underlying
// signed quantity; unknown IDs return 0.0).
double DcbhHaloFeatureInputs::raw_feature_by_id(int feature_id) const noexcept {
  switch (feature_id) {
    case 0:
      return mass_msun;
    case 1:
      return density_cgs;
    case 2:
      return temp_k;
    case 3:
      return metallicity;
    case 4:
      return h2_fraction;
    case 5:
    case 6:
      return rad_vel_cms;
    case 7:
      return j_lw_cgs;
    case 8:
      return sp_gas;
    case 9:
      return sp_dm;
    case 10:
      return rms_vel_kms;
    case 11:
    case 12:
      return radial_mass_flux_gs;
    case 13:
    case 14:
      return av_dmdz;
    case 15:
      return stellar_mass_msun;
    default:
      return 0.0;
  }
}

void DcbhSvmModel::clear() noexcept {
  subset_name.clear();
  kernel_type = static_cast<int>(DcbhSvmKernel::kRbf);
  degree = 1;
  gamma = 0.0;
  coef0 = 0.0;
  intercept = 0.0;
  has_platt = false;
  prob_a = 0.0;
  prob_b = 0.0;
  n_sv = 0;
  n_features = 0;
  support_vectors.clear();
  dual_coef.clear();
  feature_ids.clear();
  transform_ids.clear();
  feature_min_clamp.clear();
}

// Applies nonlinear preprocessing transform_id (log10, log10(1+|x|), log10(1+max(x,0)),
// sign, or log10(max(|1+x|, min_clamp))) to raw_val in FP64. Non-finite inputs (NaN and
// +/-inf) are sanitized to 0.0 prior to transformation so kernel sums stay finite.
double DcbhSvmModel::transform_feature(double raw_val, int transform_id,
                                       double min_clamp) noexcept {
  const double safe_val = std::isfinite(raw_val) ? raw_val : 0.0;
  const double floor_val = (min_clamp > 0.0) ? min_clamp : 1.0e-40;
  switch (static_cast<DcbhSvmTransform>(transform_id)) {
    case DcbhSvmTransform::kLog10:
      return std::log10((safe_val > floor_val) ? safe_val : floor_val);
    case DcbhSvmTransform::kLog10OnePlusAbs:
      return std::log10(1.0 + std::abs(safe_val));
    case DcbhSvmTransform::kLog10OnePlus:
      return std::log10(1.0 + ((safe_val > 0.0) ? safe_val : 0.0));
    case DcbhSvmTransform::kSign:
      if (safe_val > 0.0) {
        return 1.0;
      }
      if (safe_val < 0.0) {
        return -1.0;
      }
      return 0.0;
    case DcbhSvmTransform::kLog10AbsOnePlus: {
      const double a = std::abs(1.0 + safe_val);
      return std::log10((a > floor_val) ? a : floor_val);
    }
    default:
      return safe_val;
  }
}

double DcbhSvmModel::int_pow(double base, int exp) noexcept {
  double result = 1.0;
  double cur = base;
  int p = exp;
  while (p > 0) {
    if ((p & 1) != 0) {
      result *= cur;
    }
    p >>= 1;
    if (p > 0) {
      cur *= cur;
    }
  }
  return result;
}

// Evaluates the loaded linear, polynomial, or RBF SVM decision function f(x), gross-sum
// cancellation scale sum_i |alpha_i K(s_i, x)| + |b|, and Platt probability P(DCBH | f) =
// [1 + exp(probA * f + probB)]^-1 unconditionally in IEEE FP64. Read-only and thread-safe.
DcbhSvmEvalResult DcbhSvmModel::evaluate_transformed(const double *x_transformed) const noexcept {
  DcbhSvmEvalResult res;
  if (!loaded() || x_transformed == nullptr) {
    return res;
  }

  // Accumulate support-vector kernel expansion and gross term magnitude in FP64.
  double sum = intercept;
  double gross = std::abs(intercept);
  for (int i = 0; i < n_sv; ++i) {
    const double *sv_row = support_vectors.data() + static_cast<std::size_t>(i) * n_features;
    double k_val = 0.0;
    if (kernel_type == static_cast<int>(DcbhSvmKernel::kLinear)) {
      double dot = 0.0;
      for (int j = 0; j < n_features; ++j) {
        dot += sv_row[j] * x_transformed[j];
      }
      k_val = dot;
    } else if (kernel_type == static_cast<int>(DcbhSvmKernel::kPoly)) {
      double dot = 0.0;
      for (int j = 0; j < n_features; ++j) {
        dot += sv_row[j] * x_transformed[j];
      }
      k_val = int_pow(gamma * dot + coef0, degree);
    } else {
      double dist_sq = 0.0;
      for (int j = 0; j < n_features; ++j) {
        const double d = sv_row[j] - x_transformed[j];
        dist_sq += d * d;
      }
      k_val = std::exp(-gamma * dist_sq);
    }
    const double term = dual_coef[static_cast<std::size_t>(i)] * k_val;
    sum += term;
    gross += std::abs(term);
  }

  // Map decision score to calibrated Platt probability with exponent clamping at +/-700.
  res.decision_score = sum;
  res.gross_scale = (gross > 1.0) ? gross : 1.0;
  if (has_platt) {
    const double z = std::max(-700.0, std::min(700.0, prob_a * sum + prob_b));
    res.probability = 1.0 / (1.0 + std::exp(z));
  } else {
    res.probability = (sum > 0.0) ? 1.0 : 0.0;
  }
  return res;
}

DcbhSvmEvalResult DcbhSvmModel::evaluate(const DcbhHaloFeatureInputs &inputs) const noexcept {
  if (!loaded()) {
    return DcbhSvmEvalResult{};
  }
  // Max feature count across all Pries & Wise (2026) models is 16.
  constexpr int kStackMax = 32;
  double x_stack[kStackMax];
  std::vector<double> x_heap;
  double *x_ptr = x_stack;
  if (n_features > kStackMax) {
    x_heap.resize(static_cast<std::size_t>(n_features));
    x_ptr = x_heap.data();
  }
  for (int j = 0; j < n_features; ++j) {
    const std::size_t idx = static_cast<std::size_t>(j);
    const double raw = inputs.raw_feature_by_id(feature_ids[idx]);
    x_ptr[j] = transform_feature(raw, transform_ids[idx], feature_min_clamp[idx]);
  }
  return evaluate_transformed(x_ptr);
}

double DcbhSvmModel::deterministic_uniform(std::uint64_t key) noexcept {
  std::uint64_t z = key + UINT64_C(0x9e3779b97f4a7c15);
  z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
  z = z ^ (z >> 31);
  // Map top 53 bits to uniform [0, 1).
  return static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0);
}

std::uint64_t DcbhSvmModel::make_seed_key(int grid_id, int cell_idx, int cycle) noexcept {
  const std::uint64_t g = static_cast<std::uint64_t>(static_cast<std::uint32_t>(grid_id));
  const std::uint64_t c = static_cast<std::uint64_t>(static_cast<std::uint32_t>(cell_idx));
  const std::uint64_t cyc = static_cast<std::uint64_t>(static_cast<std::uint32_t>(cycle));
  return (g * UINT64_C(0x9e3779b97f4a7c15)) ^ (c * UINT64_C(0xbf58476d1ce4e5b9)) ^
         (cyc * UINT64_C(0x94d049bb133111eb));
}

// Builds a decomposition-invariant 64-bit SplitMix64 seed key from global integer cell
// coordinates at AMR level and a 64-bit simulation-time key (free of GridID, patch-local
// index, and 32-bit cycle overflow dependencies).
std::uint64_t DcbhSvmModel::make_spatial_seed_key(std::int64_t ix_glb, std::int64_t iy_glb,
                                                  std::int64_t iz_glb, int level,
                                                  std::uint64_t time_key) noexcept {
  auto mix64 = [](std::uint64_t x) noexcept -> std::uint64_t {
    x += UINT64_C(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
  };
  std::uint64_t h = mix64(static_cast<std::uint64_t>(ix_glb));
  h = mix64(h ^ static_cast<std::uint64_t>(iy_glb));
  h = mix64(h ^ static_cast<std::uint64_t>(iz_glb));
  h = mix64(h ^ static_cast<std::uint64_t>(static_cast<std::uint32_t>(level)));
  return mix64(h ^ time_key);
}

bool DcbhSvmModel::passes_gate(const DcbhHaloFeatureInputs &inputs, int mode, double threshold,
                               std::uint64_t seed_key) const noexcept {
  if (!loaded() || mode <= 0) {
    return false;
  }
  const DcbhSvmEvalResult res = evaluate(inputs);
  if (mode == 1) {
    return (res.decision_score > threshold);
  }
  if (mode == 2) {
    if (!has_platt) {
      return (res.decision_score > threshold);
    }
    const double u = deterministic_uniform(seed_key);
    return (res.probability > threshold) && (u < res.probability);
  }
  return false;
}

DcbhSvmModelSet &DcbhSvmModelSet::instance() {
  static DcbhSvmModelSet inst;
  return inst;
}

void DcbhSvmModelSet::reset() noexcept {
  loaded_filename_.clear();
  loaded_subset_.clear();
  model_.clear();
}

const DcbhSvmModel *DcbhSvmModelSet::find_loaded(std::string_view filename,
                                                 std::string_view subset_name) const noexcept {
  if (model_.loaded() && loaded_filename_ == filename && loaded_subset_ == subset_name) {
    return &model_;
  }
  return nullptr;
}

// Collectively ensures `/Models/<subset_name>` from filename is loaded on every MPI rank.
// Reads HDF5 on ROOT_PROCESSOR only, broadcasts load status plus metadata and payload arrays
// via MPI_COMM_WORLD, and aborts via ENZO_VFAIL symmetrically on all ranks if loading fails.
// Precondition: must be called collectively outside any OpenMP parallel region.
const DcbhSvmModel &DcbhSvmModelSet::ensure_loaded(const std::string &filename,
                                                   const std::string &subset_name) {
#ifdef _OPENMP
  if (omp_in_parallel() != 0) {
    std::fprintf(
        stderr, "FATAL: DcbhSvmModelSet::ensure_loaded called inside an OpenMP parallel region.\n");
    std::abort();
  }
#endif
  if (model_.loaded() && loaded_filename_ == filename && loaded_subset_ == subset_name) {
    return model_;
  }

  // Step 1: Load and validate HDF5 model on ROOT_PROCESSOR and pack broadcast metadata.
  int ok = 0;
  std::string err_msg;
  int meta_i[5] = {0, 0, 0, 0, 0};               // kernel, degree, has_platt, n_sv, n_features
  double meta_d[5] = {0.0, 0.0, 0.0, 0.0, 0.0};  // gamma, coef0, intercept, probA, probB
  DcbhSvmModel candidate;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (LoadModelOnRoot(filename, subset_name, candidate, err_msg)) {
      ok = 1;
      meta_i[0] = candidate.kernel_type;
      meta_i[1] = candidate.degree;
      meta_i[2] = candidate.has_platt ? 1 : 0;
      meta_i[3] = candidate.n_sv;
      meta_i[4] = candidate.n_features;
      meta_d[0] = candidate.gamma;
      meta_d[1] = candidate.coef0;
      meta_d[2] = candidate.intercept;
      meta_d[3] = candidate.prob_a;
      meta_d[4] = candidate.prob_b;
    }
  }

  // Step 2: Broadcast load status so all ranks fail symmetrically if the bundle is missing.
#ifdef USE_MPI
  MPI_Bcast(&ok, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif
  if (ok == 0) {
    ENZO_VFAIL("DcbhSvmModelSet failed to load '{}' subset '{}': {}", filename, subset_name,
               err_msg.empty() ? "root processor load error" : err_msg);
  }

  // Step 3: Broadcast model dimensions/weights and size destination buffers on non-root ranks.
#ifdef USE_MPI
  MPI_Bcast(meta_i, 5, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(meta_d, 5, enzo::mpi_type<double>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif

  if (MyProcessorNumber != ROOT_PROCESSOR) {
    candidate.clear();
    candidate.subset_name = subset_name;
    candidate.kernel_type = meta_i[0];
    candidate.degree = meta_i[1];
    candidate.has_platt = (meta_i[2] != 0);
    candidate.n_sv = meta_i[3];
    candidate.n_features = meta_i[4];
    candidate.gamma = meta_d[0];
    candidate.coef0 = meta_d[1];
    candidate.intercept = meta_d[2];
    candidate.prob_a = meta_d[3];
    candidate.prob_b = meta_d[4];
    const std::size_t n_sv = static_cast<std::size_t>(candidate.n_sv);
    const std::size_t n_feat = static_cast<std::size_t>(candidate.n_features);
    candidate.support_vectors.resize(n_sv * n_feat);
    candidate.dual_coef.resize(n_sv);
    candidate.feature_ids.resize(n_feat);
    candidate.transform_ids.resize(n_feat);
    candidate.feature_min_clamp.resize(n_feat);
  }

  // Step 4: Broadcast contiguous FP64/int32 payload arrays and commit to process-wide cache.
#ifdef USE_MPI
  const int n_sv_x_feat = candidate.n_sv * candidate.n_features;
  MPI_Bcast(candidate.support_vectors.data(), n_sv_x_feat, enzo::mpi_type<double>(), ROOT_PROCESSOR,
            MPI_COMM_WORLD);
  MPI_Bcast(candidate.dual_coef.data(), candidate.n_sv, enzo::mpi_type<double>(), ROOT_PROCESSOR,
            MPI_COMM_WORLD);
  MPI_Bcast(candidate.feature_ids.data(), candidate.n_features, enzo::mpi_type<int>(),
            ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(candidate.transform_ids.data(), candidate.n_features, enzo::mpi_type<int>(),
            ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(candidate.feature_min_clamp.data(), candidate.n_features, enzo::mpi_type<double>(),
            ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif

  model_ = std::move(candidate);
  loaded_filename_ = filename;
  loaded_subset_ = subset_name;
  return model_;
}

}  // namespace enzo::star
