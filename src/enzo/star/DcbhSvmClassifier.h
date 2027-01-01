#ifndef ENZO_STAR_DCBH_SVM_CLASSIFIER_H_
#define ENZO_STAR_DCBH_SVM_CLASSIFIER_H_

/***********************************************************************
/
/  PRIES & WISE (2026) SVM DCBH HEAVY-SEED CLASSIFIER
/
/  PURPOSE:
/    Rank-0 HDF5 loader, flat MPI_Bcast distributor, and unconditional
/    FP64 evaluator for all 12 trained Support Vector Machine models from
/    Pries & Wise (2026, arXiv:2511.08706; github.com/bpries17/DCBH_SVM).
/
/  NUMERICAL NOTE:
/    Support-vector sums across polynomial (degree 2..5) and RBF kernels
/    can exhibit gross-term cancellations up to ~3e9 relative to the O(1)
/    decision score. All model weights, feature transforms, kernel dot
/    products, and accumulations are therefore stored and evaluated
/    unconditionally in IEEE FP64 (`double`), even under ENZO_PRECISION=32.
/
************************************************************************/

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace enzo::star {

enum class DcbhSvmKernel : int {
  kLinear = 0,
  kPoly = 1,
  kRbf = 2,
};

enum class DcbhSvmTransform : int {
  kLog10 = 0,
  kLog10OnePlusAbs = 1,
  kLog10OnePlus = 2,
  kSign = 3,
  kLog10AbsOnePlus = 4,
};

// Raw physical halo features in fixed CGS / solar units matching
// bpries17/DCBH_SVM/grid_search/svm_grid_search_subset.py.
struct DcbhHaloFeatureInputs {
  double mass_msun = 0.0;
  double density_cgs = 0.0;
  double temp_k = 0.0;
  double metallicity = 0.0;
  double h2_fraction = 0.0;
  double rad_vel_cms = 0.0;
  double j_lw_cgs = 0.0;
  double sp_gas = 0.0;
  double sp_dm = 0.0;
  double rms_vel_kms = 0.0;
  double radial_mass_flux_gs = 0.0;
  double av_dmdz = 0.0;
  double stellar_mass_msun = 0.0;

  double raw_feature_by_id(int feature_id) const noexcept;
};

struct DcbhSvmEvalResult {
  double decision_score = 0.0;
  double gross_scale = 1.0;
  double probability = 0.0;
};

// Single loaded SVM classifier stored unconditionally in FP64.
struct DcbhSvmModel {
  std::string subset_name;
  int kernel_type = static_cast<int>(DcbhSvmKernel::kRbf);
  int degree = 1;
  double gamma = 0.0;
  double coef0 = 0.0;
  double intercept = 0.0;
  bool has_platt = false;
  double prob_a = 0.0;
  double prob_b = 0.0;
  int n_sv = 0;
  int n_features = 0;

  // Row-major [n_sv * n_features] support vectors in transformed space.
  std::vector<double> support_vectors;
  std::vector<double> dual_coef;
  std::vector<int> feature_ids;
  std::vector<int> transform_ids;
  std::vector<double> feature_min_clamp;

  bool loaded() const noexcept { return n_sv > 0 && n_features > 0; }
  void clear() noexcept;

  static double transform_feature(double raw_val, int transform_id, double min_clamp) noexcept;
  static double int_pow(double base, int exp) noexcept;

  DcbhSvmEvalResult evaluate_transformed(const double *x_transformed) const noexcept;
  DcbhSvmEvalResult evaluate(const DcbhHaloFeatureInputs &inputs) const noexcept;
  bool passes_gate(const DcbhHaloFeatureInputs &inputs, int mode, double threshold,
                   std::uint64_t seed_key) const noexcept;

  // Deterministic SplitMix64 uniform draw in [0, 1) keyed by legacy (grid_id, cell_idx, cycle)
  // or decomposition-invariant global cell indices (ix_glb, iy_glb, iz_glb, level, time_key).
  static double deterministic_uniform(std::uint64_t key) noexcept;
  static std::uint64_t make_seed_key(int grid_id, int cell_idx, int cycle) noexcept;
  static std::uint64_t make_spatial_seed_key(std::int64_t ix_glb, std::int64_t iy_glb,
                                             std::int64_t iz_glb, int level,
                                             std::uint64_t time_key) noexcept;
};

// Process-wide singleton managing rank-0 HDF5 load + MPI_Bcast for one or more subsets.
class DcbhSvmModelSet {
 public:
  static DcbhSvmModelSet &instance();

  // Loads `/Models/<subset_name>` on ROOT_PROCESSOR and broadcasts via MPI_Bcast.
  // Collective across MPI_COMM_WORLD; must be called outside OpenMP parallel regions.
  // Fails via ENZO_VFAIL if the file or requested subset is missing/corrupt.
  const DcbhSvmModel &ensure_loaded(const std::string &filename, const std::string &subset_name);

  // Lock-free read-only lookup for a previously loaded model; returns nullptr on cache miss.
  // Safe to call concurrently inside OpenMP parallel regions on grid-owning ranks.
  const DcbhSvmModel *find_loaded(std::string_view filename,
                                  std::string_view subset_name) const noexcept;

  void reset() noexcept;

 private:
  DcbhSvmModelSet() = default;
  std::string loaded_filename_;
  std::string loaded_subset_;
  DcbhSvmModel model_;
};

}  // namespace enzo::star

#endif  // ENZO_STAR_DCBH_SVM_CLASSIFIER_H_
