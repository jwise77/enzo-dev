/***********************************************************************
/
/  HDF5 STELLAR YIELD TABLES (RANK-0 LOAD + FLAT MPI_Bcast)
/
/  PURPOSE:
/    Loads Limongi & Chieffi (2018) CCSN & massive-star winds (`/SN`,
/    `/Wind`), Cristallo et al. FRUITY AGB (`/AGB`), and Heger & Woosley
/    (2002, 2010) Pop III (`/PopIII`) yields from `IndividualStarYields.h5`
/    on ROOT_PROCESSOR only and broadcasts flat contiguous double arrays.
/
/    Key HDF5 & interpolation invariants:
/      1. Uses native HDF5 memory types (`H5T_NATIVE_INT`, `H5T_NATIVE_DOUBLE`)
/         so 32-bit float/int on-disk datasets never overflow or corrupt memory.
/      2. Indexes elements via direct O(1) `col_for_atomic_number[Z]` rather
/         than assuming `StellarYieldsAtomicNumbers` is sorted ascending.
/      3. Clamps metallicity Z to `[Z_min, Z_max]` at BOTH low and high ends
/         so supersolar stars (Z > 0.01345) never crash `/SN` or `/Wind`.
/
************************************************************************/

#ifndef ENZO_STAR_STELLAR_YIELD_TABLES_H_
#define ENZO_STAR_STELLAR_YIELD_TABLES_H_

#include <array>
#include <string>
#include <vector>

#include "EnzoChemicalRegistry.h"
#include "macros_and_parameters.h"

namespace enzo::star {

enum class YieldTableKind : int {
  kCoreCollapseSN = 0,
  kStellarWindOrAGB = 1,
  kPopIIISN = 2,
};

enum class SmsMassLossMode : int {
  kTenPercent = 0,
  kFiftyPercent = 1,
  kAboveCOCore = 2,
};

struct YieldGrid2D {
  bool present = false;
  int nm = 0;
  int nz = 0;
  int num_elem_cols = 0;
  std::vector<double> m_grid;       // [nm]
  std::vector<double> z_grid;       // [nz]
  std::vector<double> mtot;         // [nm * nz] (im * nz + iz)
  std::vector<double> metal_mtot;   // [nm * nz]
  std::vector<double> elem_yields;  // [num_elem_cols * nm * nz] ((col * nm + im) * nz + iz)
  std::array<int, enzo::chem::kMaxAtomicNumber + 1> col_for_z{};

  YieldGrid2D() { col_for_z.fill(-1); }

  // Resets presence flag, grid dimensions, axis/yield vectors, and col_for_z entries to -1.
  void clear() noexcept {
    present = false;
    nm = 0;
    nz = 0;
    num_elem_cols = 0;
    m_grid.clear();
    z_grid.clear();
    mtot.clear();
    metal_mtot.clear();
    elem_yields.clear();
    col_for_z.fill(-1);
  }

  // Bilinearly interpolates yield [Msun] for (mass_msun, metallicity):
  //   atomic_number < 0  -> total ejected mass Mtot [Msun]
  //   atomic_number == 0 -> total metal mass Metal_Mtot [Msun]
  //   atomic_number >= 1 -> synthesized + table-ejected mass of element Z [Msun] (0 if unmodeled)
  double interpolate(double mass_msun, double metallicity, int atomic_number,
                     bool allow_mass_extrapolation) const;
};

class StellarYieldTableSet {
 public:
  static StellarYieldTableSet &instance() noexcept;

  bool is_loaded() const noexcept { return loaded_; }
  bool sms_loaded() const noexcept { return sms_loaded_; }
  void clear() noexcept;

  // Loads `IndividualStarYields.h5` on ROOT_PROCESSOR and broadcasts across MPI_COMM_WORLD.
  int ensure_loaded(const std::string &filename = "", const std::string &preferred_dir = "");

  // Loads Nandal et al. (2025b, arXiv:2502.04435) SMS CNO wind/envelope yields
  // (`/SMS_10pct`, `/SMS_50pct`, `/SMS_COcore`) on ROOT_PROCESSOR and broadcasts collectively.
  int ensure_sms_loaded(const std::string &filename = "", const std::string &preferred_dir = "");

  const YieldGrid2D &sn_table() const noexcept { return sn_; }
  const YieldGrid2D &wind_table() const noexcept { return wind_; }
  const YieldGrid2D &agb_table() const noexcept { return agb_; }
  const YieldGrid2D &pop3_table() const noexcept { return pop3_; }
  const YieldGrid2D &sms_table(SmsMassLossMode mode) const noexcept {
    const int idx = static_cast<int>(mode);
    return sms_[(idx >= 0 && idx < 3) ? idx : 0];
  }

  // Evaluates yield [Msun] selecting AGB (M <= agb_threshold) vs massive Wind (M > agb_threshold),
  // CCSN, or Pop III automatically.
  double interpolate_yield_msun(YieldTableKind kind, double birth_mass_msun, double metallicity,
                                int atomic_number, double agb_threshold_msun,
                                bool allow_mass_extrapolation) const;

  // Evaluates SMS yield [Msun] for Nandal et al. (2025b) mass-loss mode (linear extrapolation).
  double interpolate_sms_yield_msun(SmsMassLossMode mode, double mass_msun, double metallicity,
                                    int atomic_number) const;

 private:
  bool loaded_ = false;
  bool sms_loaded_ = false;
  std::string sms_loaded_filename_;
  YieldGrid2D sn_;
  YieldGrid2D wind_;
  YieldGrid2D agb_;
  YieldGrid2D pop3_;
  YieldGrid2D sms_[3];
};

}  // namespace enzo::star

#endif  // ENZO_STAR_STELLAR_YIELD_TABLES_H_
