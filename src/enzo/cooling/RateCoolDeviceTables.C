/***********************************************************************
/
/  PERSISTENT DEVICE RATE/COOLING TABLES & TWO-REGIME GPU/CPU DRIVERS
/
/  PURPOSE:
/    - Packs RateData, CoolData, and CloudyCoolingData static tables into
/      a single 128B-aligned persistent device slab with pointer/sample
/      fingerprinting (0 B steady-state table H2D per timestep).
/    - Executes solve_rate_cool, multi_cool, solve_cool, and solve_rate
/      using the pure-value kernels in RateCoolKernels.h:
/        * GPU: Two-Regime pure-SPMD (Regime 1 <= 16 iters with atomic
/          compaction into pooled StiffCellWorkItem queue -> Regime 2
/          over [0, n_stiff) only when n_stiff > 0).
/        * CPU: OpenMP schedule(dynamic, 1) over 64-cell active segments.
/
************************************************************************/

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "cooling/CoupledDust.h"
#include "cooling/PhotoelectricHeating.h"
#include "cooling/RateCoolKernels.h"
#include "cooling/RosenbrockSolver.h"
#include "global_data.h"
#include "macros_and_parameters.h"
#include "star/IndividualStarParams.h"
#include "typedefs.h"

namespace enzo::cooling {

namespace {

bool &legacy_cool_flag() noexcept {
  static bool flag = []() {
    const char *env = std::getenv("ENZO_COOL_LEGACY_FORTRAN");
    return (env != nullptr && env[0] != '\0' && env[0] != '0');
  }();
  return flag;
}

struct TableFingerprint {
  int nratec = 0;
  int ndratec = 0;
  int n_xe = 0;
  int cl_rank = 0;
  int cl_size = 0;
  const Real *p_k1 = nullptr;
  const Real *p_k7 = nullptr;
  const Real *p_k50 = nullptr;
  const Real *p_ceHI = nullptr;
  const Real *p_gaHI = nullptr;
  const Real *p_eq = nullptr;
  const Real *p_metals = nullptr;
  const Real *p_h2dust = nullptr;
  const Real *p_clcool = nullptr;
  Real s_k1 = Real(0.0);
  Real s_ceHI = Real(0.0);
  Real s_eq = Real(0.0);
  Real s_metals = Real(0.0);
  Real s_cl = Real(0.0);

  bool operator==(const TableFingerprint &o) const noexcept {
    return nratec == o.nratec && ndratec == o.ndratec && n_xe == o.n_xe && cl_rank == o.cl_rank &&
           cl_size == o.cl_size && p_k1 == o.p_k1 && p_k7 == o.p_k7 && p_k50 == o.p_k50 &&
           p_ceHI == o.p_ceHI && p_gaHI == o.p_gaHI && p_eq == o.p_eq && p_metals == o.p_metals &&
           p_h2dust == o.p_h2dust && p_clcool == o.p_clcool && s_k1 == o.s_k1 &&
           s_ceHI == o.s_ceHI && s_eq == o.s_eq && s_metals == o.s_metals && s_cl == o.s_cl;
  }
};

// Snapshots table dimensions, base pointers, and midpoint sentinel values from
// global RateData, CoolData, and CloudyCoolingData so get_table_view() can
// detect host reallocations or updates without hashing full tables.
// Host-only; reads global cooling structs under caller synchronization.
TableFingerprint capture_fingerprint() noexcept {
  TableFingerprint fp{};
  const int nr = (CoolData.NumberOfTemperatureBins > 0) ? CoolData.NumberOfTemperatureBins
                                                        : RateData.NumberOfTemperatureBins;
  fp.nratec = nr;
  fp.ndratec = RateData.NumberOfDustTemperatureBins;
  fp.n_xe = CoolData.NumberOfElectronFracBins;
  fp.cl_rank = CloudyCoolingData.CloudyCoolingGridRank;
  fp.cl_size = CloudyCoolingData.CloudyDataSize;
  fp.p_k1 = RateData.k1;
  fp.p_k7 = RateData.k7;
  fp.p_k50 = RateData.k50;
  fp.p_ceHI = CoolData.ceHI;
  fp.p_gaHI = CoolData.GAHI;
  fp.p_eq = CoolData.EquilibriumRate;
  fp.p_metals = CoolData.metals;
  fp.p_h2dust = RateData.h2dust;
  fp.p_clcool = CloudyCoolingData.CloudyCooling;
  if (nr > 0) {
    if (RateData.k1 != nullptr)
      fp.s_k1 = RateData.k1[nr / 2];
    if (CoolData.ceHI != nullptr)
      fp.s_ceHI = CoolData.ceHI[nr / 2];
    if (CoolData.EquilibriumRate != nullptr)
      fp.s_eq = CoolData.EquilibriumRate[nr / 2];
    if (CoolData.metals != nullptr)
      fp.s_metals = CoolData.metals[0];
  }
  if (CloudyCoolingData.CloudyCooling != nullptr && fp.cl_size > 0) {
    fp.s_cl = CloudyCoolingData.CloudyCooling[fp.cl_size / 2];
  }
  return fp;
}

struct DeviceTableCache {
  std::mutex mtx;
  TableFingerprint fp{};
  bool valid = false;
  Real *d_slab = nullptr;
  std::size_t d_slab_bytes = 0;
  RateCoolTableView *d_tv_dev = nullptr;
  RateCoolTableView d_view{};
  std::atomic<std::uint64_t> uploads{0};
};

DeviceTableCache &table_cache() noexcept {
  static DeviceTableCache c;
  return c;
}

struct HostPacked9SpCache {
  std::mutex mtx;
  TableFingerprint fp{};
  bool valid = false;
  int nratec = 0;
  std::vector<Real> cool_9sp;
  std::vector<Real> chem_9sp;
};

HostPacked9SpCache &host_packed_cache() noexcept {
  static HostPacked9SpCache c;
  return c;
}

// Populates or reuses the thread-safe AoS 9-species cooling (`cool_9sp`) and chemistry
// (`chem_9sp`) host lookup tables indexed by temperature bin, attaching read-only
// pointers onto `hv` when all required RateData/CoolData tables are non-null.
void attach_host_packed_9sp(RateCoolTableView &hv) {
  const TableFingerprint cur_fp = capture_fingerprint();
  const int nr = cur_fp.nratec;
  if (nr < 2 || hv.ceHI == nullptr || hv.ceHeI == nullptr || hv.ceHeII == nullptr ||
      hv.ciHI == nullptr || hv.ciHeI == nullptr || hv.ciHeII == nullptr || hv.ciHeIS == nullptr ||
      hv.reHII == nullptr || hv.reHeII1 == nullptr || hv.reHeII2 == nullptr ||
      hv.reHeIII == nullptr || hv.brem == nullptr || hv.gaHI == nullptr || hv.gaH2 == nullptr ||
      hv.gaHe == nullptr || hv.gaHp == nullptr || hv.gael == nullptr || hv.gphdl == nullptr ||
      hv.k1 == nullptr || hv.k2 == nullptr || hv.k3 == nullptr || hv.k4 == nullptr ||
      hv.k5 == nullptr || hv.k6 == nullptr || hv.k7 == nullptr || hv.k8 == nullptr ||
      hv.k9 == nullptr || hv.k10 == nullptr || hv.k11 == nullptr || hv.k12 == nullptr ||
      hv.k14 == nullptr || hv.k15 == nullptr || hv.k16 == nullptr || hv.k17 == nullptr ||
      hv.k18 == nullptr || hv.k19 == nullptr || hv.k22 == nullptr || hv.ncrn == nullptr ||
      hv.ncrd1 == nullptr || hv.ncrd2 == nullptr || hv.k13dd == nullptr) {
    return;
  }
  HostPacked9SpCache &hc = host_packed_cache();
  std::lock_guard<std::mutex> lk(hc.mtx);
  if (!hc.valid || !(hc.fp == cur_fp) || hc.nratec != nr) {
    const std::size_t un = static_cast<std::size_t>(nr);
    hc.cool_9sp.assign(un * static_cast<std::size_t>(kPackedCool9SpStride), Real(0.0));
    hc.chem_9sp.assign(un * static_cast<std::size_t>(kPackedChem9SpStride), Real(0.0));
    for (int i = 0; i < nr; ++i) {
      // Pack 18 primordial cooling/photoelectric entries into AoS cool_9sp[i].
      Real *co = hc.cool_9sp.data() +
                 static_cast<std::size_t>(i) * static_cast<std::size_t>(kPackedCool9SpStride);
      co[0] = hv.ceHI[i];
      co[1] = hv.ceHeI[i];
      co[2] = hv.ceHeII[i];
      co[3] = hv.ciHI[i];
      co[4] = hv.ciHeI[i];
      co[5] = hv.ciHeII[i];
      co[6] = hv.ciHeIS[i];
      co[7] = hv.reHII[i];
      co[8] = hv.reHeII1[i];
      co[9] = hv.reHeII2[i];
      co[10] = hv.reHeIII[i];
      co[11] = hv.brem[i];
      co[12] = hv.gaHI[i];
      co[13] = hv.gaH2[i];
      co[14] = hv.gaHe[i];
      co[15] = hv.gaHp[i];
      co[16] = hv.gael[i];
      co[17] = hv.gphdl[i];

      // Pack 29 9-species chemistry rate entries (k1..k22, ncr*, k13dd[0..6]) into AoS chem_9sp[i].
      Real *ch = hc.chem_9sp.data() +
                 static_cast<std::size_t>(i) * static_cast<std::size_t>(kPackedChem9SpStride);
      ch[0] = hv.k1[i];
      ch[1] = hv.k2[i];
      ch[2] = hv.k3[i];
      ch[3] = hv.k4[i];
      ch[4] = hv.k5[i];
      ch[5] = hv.k6[i];
      ch[6] = hv.k7[i];
      ch[7] = hv.k8[i];
      ch[8] = hv.k9[i];
      ch[9] = hv.k10[i];
      ch[10] = hv.k11[i];
      ch[11] = hv.k12[i];
      ch[12] = hv.k14[i];
      ch[13] = hv.k15[i];
      ch[14] = hv.k16[i];
      ch[15] = hv.k17[i];
      ch[16] = hv.k18[i];
      ch[17] = hv.k19[i];
      ch[18] = hv.k22[i];
      ch[19] = hv.ncrn[i];
      ch[20] = hv.ncrd1[i];
      ch[21] = hv.ncrd2[i];
      for (int c = 0; c < 7; ++c) {
        ch[22 + c] = hv.k13dd[static_cast<std::size_t>(c) * un + static_cast<std::size_t>(i)];
      }
    }
    hc.fp = cur_fp;
    hc.nratec = nr;
    hc.valid = true;
  }
  hv.packed_cool_9sp = hc.cool_9sp.data();
  hv.packed_chem_9sp = hc.chem_9sp.data();
  hv.packed_nratec = hc.nratec;
}

// Builds a non-owning host RateCoolTableView aliasing global RateData,
// CoolData, and CloudyCoolingData arrays and precomputing uniform grid
// spacings (cl_dpar) for 1D-5D Cloudy lookup axes.
// Host-only; returned pointers stay valid only while global tables persist.
RateCoolTableView build_host_view() noexcept {
  RateCoolTableView tv{};
  tv.k1 = RateData.k1;
  tv.k2 = RateData.k2;
  tv.k3 = RateData.k3;
  tv.k4 = RateData.k4;
  tv.k5 = RateData.k5;
  tv.k6 = RateData.k6;
  tv.k7 = RateData.k7;
  tv.k8 = RateData.k8;
  tv.k9 = RateData.k9;
  tv.k10 = RateData.k10;
  tv.k11 = RateData.k11;
  tv.k12 = RateData.k12;
  tv.k13 = RateData.k13;
  tv.k14 = RateData.k14;
  tv.k15 = RateData.k15;
  tv.k16 = RateData.k16;
  tv.k17 = RateData.k17;
  tv.k18 = RateData.k18;
  tv.k19 = RateData.k19;
  tv.k22 = RateData.k22;
  tv.k13dd = RateData.k13dd;
  tv.ncrn = RateData.n_cr_n;
  tv.ncrd1 = RateData.n_cr_d1;
  tv.ncrd2 = RateData.n_cr_d2;
  // 12-species deuterium reaction rates and dust-catalyzed H2 formation.
  tv.k50 = RateData.k50;
  tv.k51 = RateData.k51;
  tv.k52 = RateData.k52;
  tv.k53 = RateData.k53;
  tv.k54 = RateData.k54;
  tv.k55 = RateData.k55;
  tv.k56 = RateData.k56;
  tv.h2dust = RateData.h2dust;

  // Radiative cooling, photo-heating, H2/CIE/HD, dust, and metal tables.
  tv.ceHI = CoolData.ceHI;
  tv.ceHeI = CoolData.ceHeI;
  tv.ceHeII = CoolData.ceHeII;
  tv.ciHI = CoolData.ciHI;
  tv.ciHeI = CoolData.ciHeI;
  tv.ciHeIS = CoolData.ciHeIS;
  tv.ciHeII = CoolData.ciHeII;
  tv.reHII = CoolData.reHII;
  tv.reHeII1 = CoolData.reHeII1;
  tv.reHeII2 = CoolData.reHeII2;
  tv.reHeIII = CoolData.reHeIII;
  tv.brem = CoolData.brem;
  tv.gaHI = CoolData.GAHI;
  tv.gaH2 = CoolData.GAH2;
  tv.gaHe = CoolData.GAHe;
  tv.gaHp = CoolData.GAHp;
  tv.gael = CoolData.GAel;
  tv.gphdl = CoolData.GP99HighDensityLimit;
  tv.cieco = CoolData.cieco;
  tv.hdlte = CoolData.HDlte;
  tv.hdlow = CoolData.HDlow;
  tv.gasgr = CoolData.gas_grain;
  tv.eq_cool = CoolData.EquilibriumRate;
  tv.metals = CoolData.metals;

  // Unified N-D Cloudy tables (up to 5 axes); cl_dpar is uniform axis spacing.
  tv.cl_rank = CloudyCoolingData.CloudyCoolingGridRank;
  tv.cl_data_size = CloudyCoolingData.CloudyDataSize;
  tv.cl_cooling = CloudyCoolingData.CloudyCooling;
  tv.cl_heating = CloudyCoolingData.CloudyHeating;
  if (tv.cl_rank > 0 && CloudyCoolingData.CloudyCoolingGridDimension != nullptr &&
      CloudyCoolingData.CloudyCoolingGridParameters != nullptr) {
    for (int d = 0; d < tv.cl_rank && d < 5; ++d) {
      tv.cl_dim[d] = CloudyCoolingData.CloudyCoolingGridDimension[d];
      tv.cl_par[d] = CloudyCoolingData.CloudyCoolingGridParameters[d];
      if (tv.cl_par[d] != nullptr && tv.cl_dim[d] > 1) {
        tv.cl_dpar[d] = (tv.cl_par[d][tv.cl_dim[d] - 1] - tv.cl_par[d][0]) /
                        static_cast<Real>(tv.cl_dim[d] - 1);
      }
    }
  }
  return tv;
}

ENZO_BEGIN_DECLARE_TARGET

struct RateCoolDeviceArgs {
  RateCoolTableView tv;
  RateCoolParams params;
  RateCoolFieldIdx fidx;
};

inline Real rc_load_field(const Real *bslab, std::size_t fstride, int fidx,
                          std::size_t cell) noexcept {
  return (fidx >= 0) ? bslab[static_cast<std::size_t>(fidx) * fstride + cell] : Real(0.0);
}

// Computes specific kinetic energy 0.5 * |v|^2 in code units along the
// active problem rank, treating missing velocity indices as zero.
// Device/host pure read of the SoA baryon slab bslab (stride fstride).
inline Real rc_compute_ke_spec(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                               int rank, std::size_t cell) noexcept {
  const Real vx = rc_load_field(bslab, fstride, fidx.vel1, cell);
  Real v2 = vx * vx;
  if (rank > 1 && fidx.vel2 >= 0) {
    const Real vy = rc_load_field(bslab, fstride, fidx.vel2, cell);
    v2 += vy * vy;
  }
  if (rank > 2 && fidx.vel3 >= 0) {
    const Real vz = rc_load_field(bslab, fstride, fidx.vel3, cell);
    v2 += vz * vz;
  }
  return Real(0.5) * v2;
}

// Computes specific magnetic energy 0.5 * |B|^2 / d_raw in code units when
// MHD is enabled and density is positive; returns 0 otherwise.
// Device/host pure read of the SoA baryon slab bslab (stride fstride).
inline Real rc_compute_mag_spec(const Real *bslab, std::size_t fstride,
                                const RateCoolFieldIdx &fidx, int use_mhd, Real d_raw,
                                std::size_t cell) noexcept {
  if (use_mhd == 0 || fidx.b1 < 0 || fidx.b2 < 0 || fidx.b3 < 0 || !(d_raw > Real(0.0))) {
    return Real(0.0);
  }
  const Real bx = bslab[static_cast<std::size_t>(fidx.b1) * fstride + cell];
  const Real by = bslab[static_cast<std::size_t>(fidx.b2) * fstride + cell];
  const Real bz = bslab[static_cast<std::size_t>(fidx.b3) * fstride + cell];
  return Real(0.5) * (bx * bx + by * by + bz * bz) / d_raw;
}

// Loads one cell's state from the SoA baryon slab bslab (stride fstride) into
// StiffCellWorkItem for device/host kernels. Scales density, metals, and
// species by inv_a3 (aye^-3) and strips specific magnetic energy from total
// energy te so kernels evolve hydrodynamic energy only. Sums metal and
// sn_colour when imetal == 1; when apply_ceiling is true, floors species at
// tiny_val (HeIII at 1e-5 * tiny_val) and caps metal at 0.9 * d.
inline void rc_load_cell_state(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                               const RateCoolParams &p, std::size_t cell, int ix, int iy, int iz,
                               bool apply_ceiling, StiffCellWorkItem &st) noexcept {
  st = StiffCellWorkItem{};
  st.cell = cell;
  st.ix = ix;
  st.iy = iy;
  st.iz = iz;
  const Real d_raw = bslab[static_cast<std::size_t>(fidx.dens) * fstride + cell];
  st.d = d_raw * p.inv_a3;
  const Real mag_e = rc_compute_mag_spec(bslab, fstride, fidx, p.use_mhd, d_raw, cell);
  st.e = (fidx.te >= 0) ? (bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] - mag_e)
                        : Real(0.0);
  st.ge = (p.idual == 1 && fidx.ge >= 0) ? bslab[static_cast<std::size_t>(fidx.ge) * fstride + cell]
                                         : Real(0.0);
  if (p.imetal == 1) {
    Real m_raw = Real(0.0);
    if (fidx.metal >= 0)
      m_raw += bslab[static_cast<std::size_t>(fidx.metal) * fstride + cell];
    if (fidx.sn_colour >= 0) {
      m_raw += bslab[static_cast<std::size_t>(fidx.sn_colour) * fstride + cell];
    }
    st.metal = m_raw * p.inv_a3;
    if (apply_ceiling) {
      st.metal = enzo::min(enzo::max(st.metal, p.tiny_val), Real(0.9) * st.d);
    }
  }
  // Six-species H/He densities scaled by inv_a3 with optional tiny_val floor.
  if (p.ispecies >= 1) {
    st.de = rc_load_field(bslab, fstride, fidx.de, cell) * p.inv_a3;
    st.HI = rc_load_field(bslab, fstride, fidx.hi, cell) * p.inv_a3;
    st.HII = rc_load_field(bslab, fstride, fidx.hii, cell) * p.inv_a3;
    st.HeI = rc_load_field(bslab, fstride, fidx.hei, cell) * p.inv_a3;
    st.HeII = rc_load_field(bslab, fstride, fidx.heii, cell) * p.inv_a3;
    st.HeIII = rc_load_field(bslab, fstride, fidx.heiii, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.de = enzo::max(st.de, p.tiny_val);
      st.HI = enzo::max(st.HI, p.tiny_val);
      st.HII = enzo::max(st.HII, p.tiny_val);
      st.HeI = enzo::max(st.HeI, p.tiny_val);
      st.HeII = enzo::max(st.HeII, p.tiny_val);
      st.HeIII = enzo::max(st.HeIII, Real(1.0e-5) * p.tiny_val);
    }
  }
  // Optional 9-species (H2/HM) and 12-species (D/HD) densities.
  if (p.ispecies > 1) {
    st.HM = rc_load_field(bslab, fstride, fidx.hm, cell) * p.inv_a3;
    st.H2I = rc_load_field(bslab, fstride, fidx.h2i, cell) * p.inv_a3;
    st.H2II = rc_load_field(bslab, fstride, fidx.h2ii, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.HM = enzo::max(st.HM, p.tiny_val);
      st.H2I = enzo::max(st.H2I, p.tiny_val);
      st.H2II = enzo::max(st.H2II, p.tiny_val);
    }
  }
  if (p.ispecies > 2) {
    st.DI = rc_load_field(bslab, fstride, fidx.di, cell) * p.inv_a3;
    st.DII = rc_load_field(bslab, fstride, fidx.dii, cell) * p.inv_a3;
    st.HDI = rc_load_field(bslab, fstride, fidx.hdi, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.DI = enzo::max(st.DI, p.tiny_val);
      st.DII = enzo::max(st.DII, p.tiny_val);
      st.HDI = enzo::max(st.HDI, p.tiny_val);
    }
  }
}

// Writes evolved species densities from StiffCellWorkItem back to the SoA
// baryon slab bslab (stride fstride). Multiplies by a3 (aye^3) when
// scale_by_a3 is true (solve_rate_cool path); writes unscaled values when
// false (solve_rate pre-scales in rc_finalize_solve_rate_cell).
// Device/host callable; requires valid indices for the active ispecies tier.
inline void rc_store_species_fields(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                    const RateCoolParams &p, const StiffCellWorkItem &st,
                                    bool scale_by_a3) noexcept {
  const std::size_t cell = st.cell;
  const Real s = scale_by_a3 ? p.a3 : Real(1.0);
  bslab[static_cast<std::size_t>(fidx.de) * fstride + cell] = scale_by_a3 ? (st.de * s) : st.de;
  bslab[static_cast<std::size_t>(fidx.hi) * fstride + cell] = scale_by_a3 ? (st.HI * s) : st.HI;
  bslab[static_cast<std::size_t>(fidx.hii) * fstride + cell] = scale_by_a3 ? (st.HII * s) : st.HII;
  bslab[static_cast<std::size_t>(fidx.hei) * fstride + cell] = scale_by_a3 ? (st.HeI * s) : st.HeI;
  bslab[static_cast<std::size_t>(fidx.heii) * fstride + cell] =
      scale_by_a3 ? (st.HeII * s) : st.HeII;
  bslab[static_cast<std::size_t>(fidx.heiii) * fstride + cell] =
      scale_by_a3 ? (st.HeIII * s) : st.HeIII;
  // Optional 9-species (H2/HM) and 12-species (D/HD) densities.
  if (p.ispecies > 1) {
    bslab[static_cast<std::size_t>(fidx.hm) * fstride + cell] = scale_by_a3 ? (st.HM * s) : st.HM;
    bslab[static_cast<std::size_t>(fidx.h2i) * fstride + cell] =
        scale_by_a3 ? (st.H2I * s) : st.H2I;
    bslab[static_cast<std::size_t>(fidx.h2ii) * fstride + cell] =
        scale_by_a3 ? (st.H2II * s) : st.H2II;
  }
  if (p.ispecies > 2) {
    bslab[static_cast<std::size_t>(fidx.di) * fstride + cell] = scale_by_a3 ? (st.DI * s) : st.DI;
    bslab[static_cast<std::size_t>(fidx.dii) * fstride + cell] =
        scale_by_a3 ? (st.DII * s) : st.DII;
    bslab[static_cast<std::size_t>(fidx.hdi) * fstride + cell] =
        scale_by_a3 ? (st.HDI * s) : st.HDI;
  }
}

// Writes updated energy back to bslab (stride fstride), re-adding specific
// magnetic energy to te. Under MHD with dual-energy (idual == 1), rebuilds
// te from ge + ke_spec + mag_e; writes ge when idual == 1 and ge >= 0.
inline void rc_store_energy_only(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                 const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  const std::size_t cell = st.cell;
  const Real d_raw = bslab[static_cast<std::size_t>(fidx.dens) * fstride + cell];
  const Real mag_e = rc_compute_mag_spec(bslab, fstride, fidx, p.use_mhd, d_raw, cell);
  if (p.use_mhd != 0 && p.idual == 1) {
    const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, cell);
    bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] = st.ge + ke_spec + mag_e;
  } else {
    bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] = st.e + mag_e;
  }
  if (p.idual == 1 && fidx.ge >= 0) {
    bslab[static_cast<std::size_t>(fidx.ge) * fstride + cell] = st.ge;
  }
}

inline void rc_store_rate_cool_state(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                     const RateCoolParams &p,
                                     const StiffCellWorkItem &st) noexcept {
  rc_store_energy_only(bslab, fstride, fidx, p, st);
  rc_store_species_fields(bslab, fstride, fidx, p, st, true);
}

inline void rc_store_species_only(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                  const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  rc_store_species_fields(bslab, fstride, fidx, p, st, false);
}

// Computes inclusive active grid extents (ax, ay, az) from params.start/end
// and returns total active cell count, or 0 if any extent is non-positive.
inline std::size_t rc_active_dims(const RateCoolParams &p, int &ax, int &ay, int &az) noexcept {
  ax = p.end[0] - p.start[0] + 1;
  ay = p.end[1] - p.start[1] + 1;
  az = p.end[2] - p.start[2] + 1;
  if (ax <= 0 || ay <= 0 || az <= 0) {
    return 0;
  }
  return static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
}

// Maps linear active-region index aidx into full-grid coordinates (ix, iy, iz)
// using active extents (ax, ay) and returns the flattened SoA cell offset
// within params.dims. Device/host pure integer arithmetic.
inline std::size_t rc_active_cell_coords(std::size_t aidx, const RateCoolParams &p, int ax, int ay,
                                         int &ix, int &iy, int &iz) noexcept {
  const std::size_t uax = static_cast<std::size_t>(ax);
  const std::size_t uay = static_cast<std::size_t>(ay);
  const std::size_t rem_y = aidx / uax;
  ix = p.start[0] + static_cast<int>(aidx - rem_y * uax);
  const std::size_t uiz = rem_y / uay;
  iy = p.start[1] + static_cast<int>(rem_y - uiz * uay);
  iz = p.start[2] + static_cast<int>(uiz);
  return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(p.dims[1]) +
          static_cast<std::size_t>(iy)) *
             static_cast<std::size_t>(p.dims[0]) +
         static_cast<std::size_t>(ix);
}

struct RcCellRTInput {
  Real kphHI = Real(0.0);
  Real kphHeI = Real(0.0);
  Real kphHeII = Real(0.0);
  Real kdissH2I = Real(0.0);
  Real photogamma_hi = Real(0.0);
  double edot_he = 0.0;
  bool skip = false;
};

// Loads positive photoelectric heating rate from bslab (stride fstride) and
// scales by inv_a3 into double precision; returns 0 when absent or <= 0.
inline double rc_load_pe_edot(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                              const RateCoolParams &p, std::size_t cell) noexcept {
  if (fidx.pe_heating < 0 || (p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)) {
    return 0.0;
  }
  const Real pe_raw = rc_load_field(bslab, fstride, fidx.pe_heating, cell);
  return (pe_raw > Real(0.0)) ? (static_cast<double>(pe_raw) * static_cast<double>(p.inv_a3)) : 0.0;
}

// Evaluates cell gas temperature [K] and proper H nucleon density n_H [cm^-3] matching
// rc_eval_cool_multi_cell conventions (including H2 gamma_eff and depleted metal mu).
inline void rc_compute_cell_temp_nh(const RateCoolParams &p, const StiffCellWorkItem &st,
                                    Real ke_spec, Real dust_d_to_g, Real &tgas_out,
                                    Real &nh_out) noexcept {
  if (!(st.d > Real(0.0))) {
    tgas_out = p.temstart;
    nh_out = Real(0.0);
    return;
  }
  const Real p2d = rc_compute_gas_pressure(p, st.d, st.e, st.ge, ke_spec);
  const Real metal_cool = (p.dust_params.enabled != 0 && p.dust_params.couple_depletion != 0)
                              ? enzo::max(Real(0.0), st.metal - st.d * dust_d_to_g)
                              : st.metal;
  Real n_tot = Real(0.25) * (st.HeI + st.HeII + st.HeIII) + st.HI + st.HII + st.de;
  Real rhoH = st.HI + st.HII;
  if (p.ispecies > 1) {
    n_tot += st.HM + Real(0.5) * (st.H2I + st.H2II);
    rhoH += st.H2I + st.H2II;
  }
  if (p.imetal == 1) {
    n_tot += metal_cool / Real(16.0);
  }
  Real tgas = (n_tot > Real(0.0)) ? enzo::max(p2d * p.utem / n_tot, p.temstart) : p.temstart;
  if (p.ispecies > 1) {
    const Real nH2 = Real(0.5) * (st.H2I + st.H2II);
    const Real nother = Real(0.25) * (st.HeI + st.HeII + st.HeIII) + st.HI + st.HII + st.de;
    const Real gamma2 = enzo::eos::compute_h2_gamma_eff(tgas, nother, nH2, p.gamma);
    const Real gm1 = p.gamma - Real(1.0);
    if (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon) {
      tgas = tgas * (gamma2 - Real(1.0)) / gm1;
    }
  }
  tgas_out = tgas;
  nh_out = rhoH * p.dom;
}

// Evaluates the local Habing FUV intensity G0 [1.6e-3 erg cm^-2 s^-1] for cell from bslab.
// Converts code FUVRate via FP64 fuv_flux_to_g0 and applies optically thin proper-cell dust
// attenuation exp(-Q_abs,FUV * (n_d*sigma_d) * dx_proper_cgs) when dust_ot_fuv_shield != 0;
// falls back to p.dust_g0_bg when FUVRate is absent. Device/host callable; pure read.
inline Real rc_compute_dust_g0_cell(const Real *bslab, std::size_t fstride,
                                    const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                    std::size_t cell, Real dust_nd_sigma_d) noexcept {
  if (fidx.fuv_rate >= 0) {
    Real g0 =
        static_cast<Real>(static_cast<double>(enzo::max(
                              Real(0.0), rc_load_field(bslab, fstride, fidx.fuv_rate, cell))) *
                          p.fuv_flux_to_g0);
    if (p.dust_ot_fuv_shield != 0 && dust_nd_sigma_d > Real(0.0) && p.dx_proper_cgs > Real(0.0)) {
      g0 *= enzo::dust::SafeExpDust(-static_cast<Real>(enzo::dust::kQAbsFUV) * dust_nd_sigma_d *
                                    p.dx_proper_cgs);
    }
    return g0;
  }
  return p.dust_g0_bg;
}

// Evaluates live dust cross-section per volume out_nd_sigma_d [cm^-1] and total dust-to-gas mass
// ratio out_d_to_g from the 6 coupled dust fields in bslab (stride fstride) at cell without
// advancing dust kinetics. Outputs zero when CoupledDust is disabled or any dust field is absent.
// Device/host callable; pure read.
inline void rc_eval_dust_diagnostics_cell(const Real *bslab, std::size_t fstride,
                                          const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                          std::size_t cell, Real &out_nd_sigma_d,
                                          Real &out_d_to_g) noexcept {
  out_nd_sigma_d = Real(0.0);
  out_d_to_g = Real(0.0);
  if (p.dust_params.enabled == 0 || fidx.dust_c_s < 0 || fidx.dust_c_l < 0 ||
      fidx.dust_mgsil_s < 0 || fidx.dust_mgsil_l < 0 || fidx.dust_fesil_s < 0 ||
      fidx.dust_fesil_l < 0) {
    return;
  }
  const Real d_raw = rc_load_field(bslab, fstride, fidx.dens, cell);
  if (!(d_raw > Real(0.0))) {
    return;
  }
  const Real d_c_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_s, cell));
  const Real d_c_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_l, cell));
  const Real d_mg_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_s, cell));
  const Real d_mg_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_l, cell));
  const Real d_fe_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_s, cell));
  const Real d_fe_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_l, cell));
  Real m_raw = Real(0.0);
  if (fidx.metal >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.metal, cell);
  }
  if (fidx.sn_colour >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.sn_colour, cell);
  }
  const Real z_tot = enzo::max(Real(0.0), m_raw) / d_raw;
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, d_raw, p.dens_units_cgs, p.dust_derived);
  out_nd_sigma_d = diag.n_d_sigma_d;
  out_d_to_g = diag.d_to_g;
}

// Advances the 6 coupled dust species and gas-phase C/O/Mg/(Si)/Fe densities in bslab (stride
// fstride) at st.cell over half-step dt_half_phys [s] via enzo::dust::StepCell, then returns
// post-step out_nd_sigma_d [cm^-1] and out_d_to_g. Uses implicit-Si budget from Metallicity +
// SNColour minus tracked gas metals and dust when Si_Density is absent. Device/host callable;
// mutates dust and element slots in-place at st.cell only.
inline void rc_step_coupled_dust_cell(Real *bslab, std::size_t fstride,
                                      const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                      const StiffCellWorkItem &st, Real ke_spec, Real dt_half_phys,
                                      Real &out_nd_sigma_d, Real &out_d_to_g) noexcept {
  out_nd_sigma_d = Real(0.0);
  out_d_to_g = Real(0.0);
  if (p.dust_params.enabled == 0 || fidx.dust_c_s < 0 || fidx.dust_c_l < 0 ||
      fidx.dust_mgsil_s < 0 || fidx.dust_mgsil_l < 0 || fidx.dust_fesil_s < 0 ||
      fidx.dust_fesil_l < 0) {
    return;
  }
  const std::size_t cell = st.cell;
  const Real d_raw = rc_load_field(bslab, fstride, fidx.dens, cell);
  if (!(d_raw > Real(0.0))) {
    return;
  }
  Real d_c_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_s, cell));
  Real d_c_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_l, cell));
  Real d_mg_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_s, cell));
  Real d_mg_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_l, cell));
  Real d_fe_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_s, cell));
  Real d_fe_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_l, cell));

  Real m_raw = Real(0.0);
  if (fidx.metal >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.metal, cell);
  }
  if (fidx.sn_colour >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.sn_colour, cell);
  }
  const Real d_tot_pre = d_c_s + d_c_l + d_mg_s + d_mg_l + d_fe_s + d_fe_l;
  const Real pre_d_to_g = d_tot_pre / d_raw;

  if (dt_half_phys > Real(0.0) && fidx.elem_c >= 0 && fidx.elem_o >= 0 && fidx.elem_mg >= 0 &&
      fidx.elem_fe >= 0) {
    Real tgas = p.temstart;
    Real nh = Real(0.0);
    rc_compute_cell_temp_nh(p, st, ke_spec, pre_d_to_g, tgas, nh);

    Real rho_c = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_c, cell));
    Real rho_o = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_o, cell));
    Real rho_mg = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_mg, cell));
    Real rho_fe = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_fe, cell));
    const bool explicit_si = (fidx.elem_si >= 0);
    Real rho_si = explicit_si
                      ? enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_si, cell))
                      : Real(0.0);
    Real rho_si_implicit = Real(0.0);
    if (!explicit_si) {
      Real sum_gas = rho_c + rho_o + rho_mg + rho_fe;
      for (int em = 0; em < fidx.extra_metal_count; ++em) {
        sum_gas +=
            enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.extra_metal_idx[em], cell));
      }
      rho_si_implicit = enzo::max(Real(0.0), m_raw - sum_gas - d_tot_pre);
    }

    enzo::dust::StepCell(d_raw, nh, tgas, dt_half_phys, p.dust_params, p.dust_derived, d_c_s, d_c_l,
                         d_mg_s, d_mg_l, d_fe_s, d_fe_l, rho_c, rho_o, rho_mg, rho_si, rho_fe,
                         explicit_si, rho_si_implicit);

    bslab[static_cast<std::size_t>(fidx.dust_c_s) * fstride + cell] = d_c_s;
    bslab[static_cast<std::size_t>(fidx.dust_c_l) * fstride + cell] = d_c_l;
    bslab[static_cast<std::size_t>(fidx.dust_mgsil_s) * fstride + cell] = d_mg_s;
    bslab[static_cast<std::size_t>(fidx.dust_mgsil_l) * fstride + cell] = d_mg_l;
    bslab[static_cast<std::size_t>(fidx.dust_fesil_s) * fstride + cell] = d_fe_s;
    bslab[static_cast<std::size_t>(fidx.dust_fesil_l) * fstride + cell] = d_fe_l;
    bslab[static_cast<std::size_t>(fidx.elem_c) * fstride + cell] = rho_c;
    bslab[static_cast<std::size_t>(fidx.elem_o) * fstride + cell] = rho_o;
    bslab[static_cast<std::size_t>(fidx.elem_mg) * fstride + cell] = rho_mg;
    bslab[static_cast<std::size_t>(fidx.elem_fe) * fstride + cell] = rho_fe;
    if (explicit_si) {
      bslab[static_cast<std::size_t>(fidx.elem_si) * fstride + cell] = rho_si;
    }
  }

  const Real z_tot = enzo::max(Real(0.0), m_raw) / d_raw;
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, d_raw, p.dens_units_cgs, p.dust_derived);
  out_nd_sigma_d = diag.n_d_sigma_d;
  out_d_to_g = diag.d_to_g;
}

// Loads per-cell radiative-transfer photo-ionization, H2 dissociation, and
// optional heating rates from bslab (stride fstride). When iradtrans != 1,
// reads only kdissH2I and photoelectric heating. Under coupled RT
// (iradcoupled == 1) with heating, sets rt.skip so iradstep == 1 runs only
// illuminated cells (kphHI > 0) and iradstep == 0 runs only dark cells.
// When ipiht != 0, delegates photogamma partitioning to
// rc_split_rt_photoheating using inv_a3-scaled HI/HeI/HeII densities.
// Device/host callable; pure read with zero heap allocation.
inline RcCellRTInput rc_load_rt_rates(const Real *bslab, std::size_t fstride,
                                      const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                      std::size_t cell, bool with_heating) noexcept {
  RcCellRTInput rt{};
  if (p.iradtrans != 1) {
    if (p.ispecies > 1 && fidx.kdissH2I >= 0) {
      rt.kdissH2I = rc_load_field(bslab, fstride, fidx.kdissH2I, cell);
    }
    if (with_heating) {
      rt.edot_he = rc_load_pe_edot(bslab, fstride, fidx, p, cell);
    }
    return rt;
  }
  rt.kphHI = (fidx.kphHI >= 0) ? rc_load_field(bslab, fstride, fidx.kphHI, cell) : Real(0.0);
  if (with_heating && p.iradcoupled == 1) {
    if ((p.iradstep == 1 && !(rt.kphHI > Real(0.0))) ||
        (p.iradstep == 0 && (rt.kphHI > Real(0.0)))) {
      rt.skip = true;
      return rt;
    }
  }
  // He photo-ionization, H2 dissociation, and photogamma/PE heating split.
  if (p.irt_honly == 0) {
    rt.kphHeI = (fidx.kphHeI >= 0) ? rc_load_field(bslab, fstride, fidx.kphHeI, cell) : Real(0.0);
    rt.kphHeII =
        (fidx.kphHeII >= 0) ? rc_load_field(bslab, fstride, fidx.kphHeII, cell) : Real(0.0);
  }
  if (p.ispecies > 1 && fidx.kdissH2I >= 0) {
    rt.kdissH2I = rc_load_field(bslab, fstride, fidx.kdissH2I, cell);
  }
  if (with_heating) {
    if (p.ipiht != 0) {
      const Real photogamma_raw =
          (fidx.photogamma >= 0) ? rc_load_field(bslab, fstride, fidx.photogamma, cell) : Real(0.0);
      const Real hi_0 =
          (p.ispecies >= 1) ? (rc_load_field(bslab, fstride, fidx.hi, cell) * p.inv_a3) : Real(0.0);
      const Real hei_0 = (p.irt_honly == 0 && p.ispecies >= 1)
                             ? (rc_load_field(bslab, fstride, fidx.hei, cell) * p.inv_a3)
                             : Real(0.0);
      const Real heii_0 = (p.irt_honly == 0 && p.ispecies >= 1)
                              ? (rc_load_field(bslab, fstride, fidx.heii, cell) * p.inv_a3)
                              : Real(0.0);
      const RTPhotoHeatSplit split = rc_split_rt_photoheating(p, photogamma_raw, hi_0, rt.kphHI,
                                                              hei_0, rt.kphHeI, heii_0, rt.kphHeII);
      rt.photogamma_hi = split.photogamma_hi;
      rt.edot_he = split.edot_he;
    }
    rt.edot_he += rc_load_pe_edot(bslab, fstride, fidx, p, cell);
  }
  return rt;
}

// Finalizes one cell of the rate-only solver: multiplies evolved species
// densities in st by a3 (aye^3), enforces species consistency via
// rc_make_consistent_rate, and stores species fields back into bslab
// (stride fstride) without rescaling a second time. Device/host callable.
inline void rc_finalize_solve_rate_cell(Real *bslab, std::size_t fstride,
                                        const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                        StiffCellWorkItem &st) noexcept {
  st.de *= p.a3;
  st.HI *= p.a3;
  st.HII *= p.a3;
  st.HeI *= p.a3;
  st.HeII *= p.a3;
  st.HeIII *= p.a3;
  // Optional 9-species (H2/HM) and 12-species (D/HD) densities.
  if (p.ispecies > 1) {
    st.HM *= p.a3;
    st.H2I *= p.a3;
    st.H2II *= p.a3;
  }
  if (p.ispecies > 2) {
    st.DI *= p.a3;
    st.DII *= p.a3;
    st.HDI *= p.a3;
  }
  rc_make_consistent_rate(p, st);
  rc_store_species_only(bslab, fstride, fidx, p, st);
}

struct RosCellRef {
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
};

struct RosBatchCellRef {
  std::int32_t item_idx = 0;
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
};

/* Per-cell iteration breakdown returned by value from Rosenbrock cell runners so
   LoadBalancing == 5 telemetry weights ROS2 substeps separately from BDF fallback tail
   iterations without pointer escapes on NVPTX. */
struct RosCellRunResult {
  bool converged = false;
  int ros_iters = 0;
  int bdf_iters = 0;
};

// Returns true iff all active species densities in st (for p.ispecies in 1..3)
// are finite and non-negative, guarding partial Rosenbrock -> BDF handoffs.
inline bool rc_species_state_finite(const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  const auto ok_species = [](Real v) noexcept {
    const double dv = static_cast<double>(v);
    return std::isfinite(dv) && dv >= 0.0;
  };
  bool ok = ok_species(st.de) && ok_species(st.HI) && ok_species(st.HII) && ok_species(st.HeI) &&
            ok_species(st.HeII) && ok_species(st.HeIII);
  if (p.ispecies > 1) {
    ok = ok && ok_species(st.HM) && ok_species(st.H2I) && ok_species(st.H2II);
  }
  if (p.ispecies > 2) {
    ok = ok && ok_species(st.DI) && ok_species(st.DII) && ok_species(st.HDI);
  }
  return ok;
}

// Scales Rosenbrock substeps by per-substep RHS evaluation cost (kM + 2 = 3*ispecies + 6)
// while adding any unweighted BDF fallback tail iterations for LoadBalancing == 5 telemetry.
inline std::uint32_t rc_ros_weighted_substeps(const RateCoolParams &p,
                                              const RosCellRunResult &res) noexcept {
  const std::uint32_t ros_weight = static_cast<std::uint32_t>(3 * p.ispecies + 6);
  const std::uint32_t weighted =
      static_cast<std::uint32_t>((res.ros_iters > 0) ? res.ros_iters : 0) * ros_weight +
      static_cast<std::uint32_t>((res.bdf_iters > 0) ? res.bdf_iters : 0);
  return (weighted > 0u) ? weighted : 1u;
}

// Advances one cell of solve_rate_cool across subcycles [iter_start, iter_end].
// Specializes kSpecCloudyRank in {0, 3, 4, 5}: nonzero ranks enable the
// Cloudy 9-species path (Sobolev divrho enabled, ke_spec skipped under idual).
// Loads initial state from bslab only when load_initial is true (Regime 1 /
// CPU); writes consistent energy and species back on convergence or final cap
// (unless store_on_fail is false, keeping bslab pristine for Rosenbrock rollback).
template <int kSpecCloudyRank = 0>
ENZO_RC_ALWAYS_INLINE bool rc_run_rate_cool_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, StiffCellWorkItem &st, bool load_initial, int iter_start, int iter_end,
    const CloudyGridCache *gc = nullptr, bool store_on_fail = true) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, true);
  if (rt.skip) {
    return true;
  }
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
  }
  const Real ke_spec =
      kCloudy9Species ? Real(0.0) : rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0 && load_initial) {
      rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                Real(0.5) * p.dt * p.time_units_s, st.dust_nd_sigma_d,
                                st.dust_d_to_g);
    }
  }
  const Real dust_g0_cell =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)
          ? rc_compute_dust_g0_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d)
          : Real(0.0);
  const Real *d_arr = bslab + static_cast<std::size_t>(fidx.dens) * fstride;
  const Real k31_raw = (p.iradtrans == 0) ? p.k31 : (p.k31 + rt.kdissH2I);
  const Real divrho =
      (k31_raw > Real(0.0) &&
       (kCloudy9Species || (p.ispecies > 1 && (p.iradshield == 2 || p.iradshield == 3))))
          ? rc_sobolev_divrho(d_arr, p, st.ix, st.iy, st.iz, st.d)
          : p.tiny_val;
  const bool conv = rc_advance_rate_cool_cell<kSpecCloudyRank>(
      tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I, rt.photogamma_hi,
      rt.edot_he, divrho, iter_start, iter_end, gc, dust_g0_cell);
  if (conv || (store_on_fail && iter_end >= kMaxSubcycleIters)) {
    rc_make_consistent(p, st);
    rc_store_rate_cool_state(bslab, fstride, fidx, p, st);
    if constexpr (!kCloudy9Species) {
      if (p.dust_params.enabled != 0) {
        Real post_nd = Real(0.0);
        Real post_dg = Real(0.0);
        rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                  Real(0.5) * p.dt * p.time_units_s, post_nd, post_dg);
      }
    }
  }
  return conv;
}

// Solves one cell of solve_rate_cool from its clean initial bslab state using the
// Jacobian-based L-stable Rosenbrock-23 (ROS2) solver over full p.dt, falling back
// cleanly to BDF if ROS2 exhausts rosenbrock_max_subcycles or produces invalid state.
// Marked ENZO_NOINLINE so hybrid CPU fast paths keep minimal register pressure.
template <int kSpecCloudyRank = 0>
ENZO_NOINLINE inline RosCellRunResult rc_run_rate_cool_rosenbrock_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, StiffCellWorkItem &st, const CloudyGridCache *gc = nullptr,
    bool dust_pre_stepped = false) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, true);
  if (rt.skip) {
    return RosCellRunResult{true, 0, 0};
  }
  rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
  const Real ke_spec =
      kCloudy9Species ? Real(0.0) : rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0) {
      if (dust_pre_stepped) {
        rc_eval_dust_diagnostics_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d,
                                      st.dust_d_to_g);
      } else {
        rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                  Real(0.5) * p.dt * p.time_units_s, st.dust_nd_sigma_d,
                                  st.dust_d_to_g);
      }
    }
  }
  const Real dust_g0_cell =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)
          ? rc_compute_dust_g0_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d)
          : Real(0.0);
  const Real *d_arr = bslab + static_cast<std::size_t>(fidx.dens) * fstride;
  const Real k31_raw = (p.iradtrans == 0) ? p.k31 : (p.k31 + rt.kdissH2I);
  const Real divrho =
      (k31_raw > Real(0.0) &&
       (kCloudy9Species || (p.ispecies > 1 && (p.iradshield == 2 || p.iradshield == 3))))
          ? rc_sobolev_divrho(d_arr, p, st.ix, st.iy, st.iz, st.d)
          : p.tiny_val;

  const Real saved_nd_sigma_d = st.dust_nd_sigma_d;
  const Real saved_d_to_g = st.dust_d_to_g;
  const bool conv = rc_dispatch_rosenbrock_rate_cool<kSpecCloudyRank>(
      tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I, rt.photogamma_hi,
      rt.edot_he, divrho, gc, dust_g0_cell);
  const int ros_iters = st.iter;
  int bdf_iters = 0;
  if (!conv) {
    const bool partial_ok =
        (st.ttot > Real(0.0)) && (st.ttot < p.dt) && std::isfinite(static_cast<double>(st.e)) &&
        std::isfinite(static_cast<double>(st.ge)) && rc_species_state_finite(p, st);
    if (!partial_ok) {
      rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
      st.dust_nd_sigma_d = saved_nd_sigma_d;
      st.dust_d_to_g = saved_d_to_g;
    }
    rc_advance_rate_cool_cell<kSpecCloudyRank>(tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII,
                                               rt.kdissH2I, rt.photogamma_hi, rt.edot_he, divrho, 1,
                                               kMaxSubcycleIters, gc, dust_g0_cell);
    bdf_iters = st.iter;
    st.iter = ros_iters + bdf_iters;
  }
  rc_make_consistent(p, st);
  rc_store_rate_cool_state(bslab, fstride, fidx, p, st);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0) {
      Real post_nd = Real(0.0);
      Real post_dg = Real(0.0);
      rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                Real(0.5) * p.dt * p.time_units_s, post_nd, post_dg);
    }
  }
  return RosCellRunResult{conv, ros_iters, bdf_iters};
}

// Advances one cell of multi_cool (fixed species, energy-only update) over
// subcycles [iter_start, iter_end], loading optional RT photogamma and PE
// heating from bslab (stride fstride). Stores energy only on convergence or
// when iter_end reaches kMaxSubcycleIters. Device/host callable.
inline bool rc_run_multi_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   StiffCellWorkItem &st, bool load_initial, int iter_start,
                                   int iter_end) noexcept {
  const Real photogamma_v = (p.iradtrans == 1 && fidx.photogamma >= 0)
                                ? rc_load_field(bslab, fstride, fidx.photogamma, st.cell)
                                : Real(0.0);
  const double edot_pe = rc_load_pe_edot(bslab, fstride, fidx, p, st.cell);
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  const bool conv =
      rc_advance_multi_cool_cell(tv, p, st, ke_spec, photogamma_v, edot_pe, iter_start, iter_end);
  if (conv || iter_end >= kMaxSubcycleIters) {
    rc_store_energy_only(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Advances one cell of equilibrium solve_cool over subcycles
// [iter_start, iter_end] using photoelectric heating from bslab (stride
// fstride). Stores energy only on convergence or at kMaxSubcycleIters.
inline bool rc_run_solve_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   StiffCellWorkItem &st, bool load_initial, int iter_start,
                                   int iter_end) noexcept {
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  const Real edot_pe = static_cast<Real>(rc_load_pe_edot(bslab, fstride, fidx, p, st.cell));
  const bool conv = rc_advance_solve_cool_cell(tv, p, st, ke_spec, edot_pe, iter_start, iter_end);
  if (conv || iter_end >= kMaxSubcycleIters) {
    rc_store_energy_only(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Advances one cell of fixed-temperature solve_rate over subcycles
// [iter_start, iter_end] using host/device tgas_field and RT photo-rates
// (no heating). Finalizes and writes species at convergence or cap (unless
// store_on_fail is false to keep bslab pristine for Rosenbrock rollback).
inline bool rc_run_solve_rate_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   const Real *tgas_field, StiffCellWorkItem &st, bool load_initial,
                                   int iter_start, int iter_end,
                                   bool store_on_fail = true) noexcept {
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, false);
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const bool conv = rc_advance_solve_rate_cell(tv, p, st, tgas_field[st.cell], rt.kphHI, rt.kphHeI,
                                               rt.kphHeII, rt.kdissH2I, iter_start, iter_end);
  if (conv || (store_on_fail && iter_end >= kMaxSubcycleIters)) {
    rc_finalize_solve_rate_cell(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Solves one cell of fixed-temperature solve_rate from its clean initial bslab state
// using the Jacobian-based L-stable Rosenbrock-23 (ROS2) solver over full p.dt, with
// defensive BDF fallback if ROS2 exhausts rosenbrock_max_subcycles.
ENZO_NOINLINE inline RosCellRunResult rc_run_solve_rate_rosenbrock_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, const Real *tgas_field, StiffCellWorkItem &st) noexcept {
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, false);
  rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  const Real tgas_fixed = tgas_field[st.cell];
  const bool conv = rc_dispatch_rosenbrock_solve_rate(tv, p, st, tgas_fixed, rt.kphHI, rt.kphHeI,
                                                      rt.kphHeII, rt.kdissH2I);
  const int ros_iters = st.iter;
  int bdf_iters = 0;
  if (!conv) {
    const bool partial_ok =
        (st.ttot > Real(0.0)) && (st.ttot < p.dt) && rc_species_state_finite(p, st);
    if (!partial_ok) {
      rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
    }
    rc_advance_solve_rate_cell(tv, p, st, tgas_fixed, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I,
                               1, kMaxSubcycleIters);
    bdf_iters = st.iter;
    st.iter = ros_iters + bdf_iters;
  }
  rc_finalize_solve_rate_cell(bslab, fstride, fidx, p, st);
  return RosCellRunResult{conv, ros_iters, bdf_iters};
}

// Single-source BDF cell dispatcher shared by single-grid GPU solve_rate_cool and solve_rate.
template <bool kSolveRateOnly, int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE bool rc_run_single_grid_bdf_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, [[maybe_unused]] const Real *tgas_field, StiffCellWorkItem &st,
    bool load_initial, int iter_start, int iter_end, bool store_on_fail) noexcept {
  if constexpr (kSolveRateOnly) {
    return rc_run_solve_rate_cell(tv, p, fidx, bslab, fstride, tgas_field, st, load_initial,
                                  iter_start, iter_end, store_on_fail);
  } else {
    return rc_run_rate_cool_cell<kSpecCloudyRank>(tv, p, fidx, bslab, fstride, st, load_initial,
                                                  iter_start, iter_end, nullptr, store_on_fail);
  }
}

// Single-source Rosenbrock-23 cell dispatcher shared by single-grid GPU solve_rate_cool and
// solve_rate so both paths share one queue-compaction implementation.
template <bool kSolveRateOnly, int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE RosCellRunResult rc_run_single_grid_ros_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, [[maybe_unused]] const Real *tgas_field, StiffCellWorkItem &st,
    bool dust_pre_stepped = false) noexcept {
  if constexpr (kSolveRateOnly) {
    return rc_run_solve_rate_rosenbrock_cell(tv, p, fidx, bslab, fstride, tgas_field, st);
  } else {
    return rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, p, fidx, bslab, fstride, st,
                                                             nullptr, dust_pre_stepped);
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace

bool ForceLegacyFortranCooling() noexcept {
  return legacy_cool_flag();
}

void SetForceLegacyFortranCooling(bool force) noexcept {
  legacy_cool_flag() = force;
}

std::uint64_t table_upload_count() noexcept {
  return table_cache().uploads.load(std::memory_order_relaxed);
}

// Scans field_types[0..nbf) on the host and populates the FUVRate, 6 coupled-dust, C/O/Mg/Si/Fe
// primary element, and up to 16 extra Z>=3 metal slot indices in fidx. Resets all dust-related
// slots to -1 (and extra_metal_count to 0) when CoupledDust is disabled or inputs are empty.
void populate_coupled_dust_field_idx(const int *field_types, int nbf,
                                     RateCoolFieldIdx &fidx) noexcept {
  fidx.fuv_rate = -1;
  fidx.dust_c_s = -1;
  fidx.dust_c_l = -1;
  fidx.dust_mgsil_s = -1;
  fidx.dust_mgsil_l = -1;
  fidx.dust_fesil_s = -1;
  fidx.dust_fesil_l = -1;
  fidx.elem_c = -1;
  fidx.elem_o = -1;
  fidx.elem_mg = -1;
  fidx.elem_si = -1;
  fidx.elem_fe = -1;
  fidx.extra_metal_count = 0;
  if (field_types == nullptr || nbf <= 0 || !enzo::dust::IsCoupledDustEnabled()) {
    return;
  }
  for (int f = 0; f < nbf; ++f) {
    const field_type ft = field_types[f];
    switch (ft) {
      case FUVRate:
        fidx.fuv_rate = f;
        break;
      case DustCarbonSmall:
        fidx.dust_c_s = f;
        break;
      case DustCarbonLarge:
        fidx.dust_c_l = f;
        break;
      case DustMgSilSmall:
        fidx.dust_mgsil_s = f;
        break;
      case DustMgSilLarge:
        fidx.dust_mgsil_l = f;
        break;
      case DustFeSilSmall:
        fidx.dust_fesil_s = f;
        break;
      case DustFeSilLarge:
        fidx.dust_fesil_l = f;
        break;
      default:
        if (enzo::chem::is_primary_element_density(ft)) {
          const int z = enzo::chem::element_atomic_number(ft);
          if (z == 6) {
            fidx.elem_c = f;
          } else if (z == 8) {
            fidx.elem_o = f;
          } else if (z == 12) {
            fidx.elem_mg = f;
          } else if (z == 14) {
            fidx.elem_si = f;
          } else if (z == 26) {
            fidx.elem_fe = f;
          } else if (z >= 3 && fidx.extra_metal_count < 16) {
            fidx.extra_metal_idx[fidx.extra_metal_count++] = f;
          }
        }
        break;
    }
  }
}

// Releases the cached persistent device table slab and resets cache validity
// under DeviceTableCache::mtx. Host-only; caller ensures no device kernel is
// still reading pointers returned by prior get_table_view(true) calls.
void free_device_tables() noexcept {
  DeviceTableCache &c = table_cache();
  std::lock_guard<std::mutex> lk(c.mtx);
  if (c.d_slab != nullptr) {
    enzo::device_pool::free_device_slab(c.d_slab, c.d_slab_bytes);
    c.d_slab = nullptr;
    c.d_slab_bytes = 0;
  }
  if (c.d_tv_dev != nullptr) {
    enzo::device_pool::free_device_slab(c.d_tv_dev, sizeof(RateCoolTableView));
    c.d_tv_dev = nullptr;
  }
  c.valid = false;
  c.d_view = RateCoolTableView{};
}

// Returns a RateCoolTableView pointing to host global tables when for_device
// is false, or to a cached persistent 128B-aligned device slab when true.
//
// Packing preserves column-major table layouts: k13dd has (nratec, 7) entries,
// h2dust has (nratec, ndratec), metals has (nratec, n_xe), and each Cloudy axis
// parameter array has cl_dim[d] entries alongside cl_data_size cooling/heating
// values. Every segment is padded with align_up_elements for 128B alignment so
// steady-state timesteps incur 0 B of table H2D traffic when fingerprints match.
//
// Algorithm steps:
//   Step 1: Build host view; return immediately if !for_device, or lock cache
//           and return cached view when TableFingerprint matches.
//   Step 2: Register all non-null rate, cooling, and Cloudy segments with
//           128B-aligned element offsets.
//   Step 3: Pack segments into one host buffer, reallocate the persistent
//           device slab, upload via memcpy_h2d, and increment upload counter.
//   Step 4: Bind device pointers for 6/9/12-species rate tables.
//   Step 5: Bind cooling and Cloudy device pointers, copy Cloudy axis metadata,
//           and publish the updated DeviceTableCache entry.
//
// Thread-safety / residency: serializes cache rebuilds with c.mtx; returned
// device pointers remain valid until free_device_tables() or a fingerprint
// change replaces c.d_slab.
RateCoolTableView get_table_view(bool for_device) {
  // Step 1: Build host view or return cached device view when fingerprint matches.
  RateCoolTableView hv = build_host_view();
  if (!for_device) {
    attach_host_packed_9sp(hv);
    return hv;
  }

  DeviceTableCache &c = table_cache();
  std::lock_guard<std::mutex> lk(c.mtx);
  const TableFingerprint cur_fp = capture_fingerprint();
  if (c.valid && c.d_slab != nullptr && c.fp == cur_fp) {
    return c.d_view;
  }

  /* Pack all active non-null static tables into ONE 128B-aligned contiguous host buffer */
  struct CopySeg {
    const Real *src;
    std::size_t elems;
    std::size_t offset_elems;
  };
  std::vector<CopySeg> segs;
  segs.reserve(64);
  std::size_t total_elems = 0;

  auto register_table = [&](const Real *ptr, std::size_t elems) -> std::size_t {
    if (ptr == nullptr || elems == 0) {
      return static_cast<std::size_t>(-1);
    }
    const std::size_t aligned = enzo::target::align_up_elements(total_elems, sizeof(Real));
    segs.push_back(CopySeg{ptr, elems, aligned});
    total_elems = aligned + elems;
    return aligned;
  };

  // Step 2: Register rate-table segments (k13dd is nratec x 7, h2dust x ndr).
  const std::size_t nr = static_cast<std::size_t>(cur_fp.nratec);
  const std::size_t ndr = static_cast<std::size_t>(cur_fp.ndratec);
  const std::size_t nxe = static_cast<std::size_t>(cur_fp.n_xe);

  const std::size_t o_k1 = register_table(hv.k1, nr);
  const std::size_t o_k2 = register_table(hv.k2, nr);
  const std::size_t o_k3 = register_table(hv.k3, nr);
  const std::size_t o_k4 = register_table(hv.k4, nr);
  const std::size_t o_k5 = register_table(hv.k5, nr);
  const std::size_t o_k6 = register_table(hv.k6, nr);
  const std::size_t o_k7 = register_table(hv.k7, nr);
  const std::size_t o_k8 = register_table(hv.k8, nr);
  const std::size_t o_k9 = register_table(hv.k9, nr);
  const std::size_t o_k10 = register_table(hv.k10, nr);
  const std::size_t o_k11 = register_table(hv.k11, nr);
  const std::size_t o_k12 = register_table(hv.k12, nr);
  const std::size_t o_k13 = register_table(hv.k13, nr);
  const std::size_t o_k14 = register_table(hv.k14, nr);
  const std::size_t o_k15 = register_table(hv.k15, nr);
  const std::size_t o_k16 = register_table(hv.k16, nr);
  const std::size_t o_k17 = register_table(hv.k17, nr);
  const std::size_t o_k18 = register_table(hv.k18, nr);
  const std::size_t o_k19 = register_table(hv.k19, nr);
  const std::size_t o_k22 = register_table(hv.k22, nr);
  const std::size_t o_k13dd = register_table(hv.k13dd, nr * 7);
  const std::size_t o_ncrn = register_table(hv.ncrn, nr);
  const std::size_t o_ncrd1 = register_table(hv.ncrd1, nr);
  const std::size_t o_ncrd2 = register_table(hv.ncrd2, nr);
  const std::size_t o_k50 = register_table(hv.k50, nr);
  const std::size_t o_k51 = register_table(hv.k51, nr);
  const std::size_t o_k52 = register_table(hv.k52, nr);
  const std::size_t o_k53 = register_table(hv.k53, nr);
  const std::size_t o_k54 = register_table(hv.k54, nr);
  const std::size_t o_k55 = register_table(hv.k55, nr);
  const std::size_t o_k56 = register_table(hv.k56, nr);
  const std::size_t o_h2dust = register_table(hv.h2dust, nr * ndr);

  // Register cooling, H2/CIE/HD, dust, equilibrium, and 2D metal tables.
  const std::size_t o_ceHI = register_table(hv.ceHI, nr);
  const std::size_t o_ceHeI = register_table(hv.ceHeI, nr);
  const std::size_t o_ceHeII = register_table(hv.ceHeII, nr);
  const std::size_t o_ciHI = register_table(hv.ciHI, nr);
  const std::size_t o_ciHeI = register_table(hv.ciHeI, nr);
  const std::size_t o_ciHeIS = register_table(hv.ciHeIS, nr);
  const std::size_t o_ciHeII = register_table(hv.ciHeII, nr);
  const std::size_t o_reHII = register_table(hv.reHII, nr);
  const std::size_t o_reHeII1 = register_table(hv.reHeII1, nr);
  const std::size_t o_reHeII2 = register_table(hv.reHeII2, nr);
  const std::size_t o_reHeIII = register_table(hv.reHeIII, nr);
  const std::size_t o_brem = register_table(hv.brem, nr);
  const std::size_t o_gaHI = register_table(hv.gaHI, nr);
  const std::size_t o_gaH2 = register_table(hv.gaH2, nr);
  const std::size_t o_gaHe = register_table(hv.gaHe, nr);
  const std::size_t o_gaHp = register_table(hv.gaHp, nr);
  const std::size_t o_gael = register_table(hv.gael, nr);
  const std::size_t o_gphdl = register_table(hv.gphdl, nr);
  const std::size_t o_cieco = register_table(hv.cieco, nr);
  const std::size_t o_hdlte = register_table(hv.hdlte, nr);
  const std::size_t o_hdlow = register_table(hv.hdlow, nr);
  const std::size_t o_gasgr = register_table(hv.gasgr, nr);
  const std::size_t o_eq = register_table(hv.eq_cool, nr);
  const std::size_t o_metals = register_table(hv.metals, nr * nxe);

  // Register Cloudy axis coordinates and N-D cooling/heating tables.
  std::size_t o_clpar[5] = {static_cast<std::size_t>(-1), static_cast<std::size_t>(-1),
                            static_cast<std::size_t>(-1), static_cast<std::size_t>(-1),
                            static_cast<std::size_t>(-1)};
  for (int d = 0; d < hv.cl_rank && d < 5; ++d) {
    o_clpar[d] = register_table(hv.cl_par[d], static_cast<std::size_t>(hv.cl_dim[d]));
  }
  const std::size_t o_clcool =
      register_table(hv.cl_cooling, static_cast<std::size_t>(hv.cl_data_size));
  const std::size_t o_clheat =
      register_table(hv.cl_heating, static_cast<std::size_t>(hv.cl_data_size));

  // Step 3: Pack host segments, replace persistent device slab, and upload H2D.
  const std::size_t bytes = enzo::max<std::size_t>(total_elems, 1) * sizeof(Real);
  std::vector<Real> h_packed(enzo::max<std::size_t>(total_elems, 1), Real(0.0));
  for (const CopySeg &sg : segs) {
    std::memcpy(h_packed.data() + sg.offset_elems, sg.src, sg.elems * sizeof(Real));
  }

  if (c.d_slab != nullptr) {
    enzo::device_pool::free_device_slab(c.d_slab, c.d_slab_bytes);
    c.d_slab = nullptr;
    c.d_slab_bytes = 0;
  }
  c.d_slab = static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes));
  c.d_slab_bytes = bytes;
  enzo::device_pool::memcpy_h2d(c.d_slab, h_packed.data(), bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  c.uploads.fetch_add(1, std::memory_order_relaxed);

  auto ptr_at = [&](std::size_t off) -> const Real * {
    return (off == static_cast<std::size_t>(-1)) ? nullptr : (c.d_slab + off);
  };

  // Step 4: Bind device pointers for 6/9/12-species rate and dust tables.
  RateCoolTableView dv{};
  dv.k1 = ptr_at(o_k1);
  dv.k2 = ptr_at(o_k2);
  dv.k3 = ptr_at(o_k3);
  dv.k4 = ptr_at(o_k4);
  dv.k5 = ptr_at(o_k5);
  dv.k6 = ptr_at(o_k6);
  dv.k7 = ptr_at(o_k7);
  dv.k8 = ptr_at(o_k8);
  dv.k9 = ptr_at(o_k9);
  dv.k10 = ptr_at(o_k10);
  dv.k11 = ptr_at(o_k11);
  dv.k12 = ptr_at(o_k12);
  dv.k13 = ptr_at(o_k13);
  dv.k14 = ptr_at(o_k14);
  dv.k15 = ptr_at(o_k15);
  dv.k16 = ptr_at(o_k16);
  dv.k17 = ptr_at(o_k17);
  dv.k18 = ptr_at(o_k18);
  dv.k19 = ptr_at(o_k19);
  dv.k22 = ptr_at(o_k22);
  dv.k13dd = ptr_at(o_k13dd);
  dv.ncrn = ptr_at(o_ncrn);
  dv.ncrd1 = ptr_at(o_ncrd1);
  dv.ncrd2 = ptr_at(o_ncrd2);
  dv.k50 = ptr_at(o_k50);
  dv.k51 = ptr_at(o_k51);
  dv.k52 = ptr_at(o_k52);
  dv.k53 = ptr_at(o_k53);
  dv.k54 = ptr_at(o_k54);
  dv.k55 = ptr_at(o_k55);
  dv.k56 = ptr_at(o_k56);
  dv.h2dust = ptr_at(o_h2dust);
  // Step 5: Bind device pointers for radiative cooling and metal tables.
  dv.ceHI = ptr_at(o_ceHI);
  dv.ceHeI = ptr_at(o_ceHeI);
  dv.ceHeII = ptr_at(o_ceHeII);
  dv.ciHI = ptr_at(o_ciHI);
  dv.ciHeI = ptr_at(o_ciHeI);
  dv.ciHeIS = ptr_at(o_ciHeIS);
  dv.ciHeII = ptr_at(o_ciHeII);
  dv.reHII = ptr_at(o_reHII);
  dv.reHeII1 = ptr_at(o_reHeII1);
  dv.reHeII2 = ptr_at(o_reHeII2);
  dv.reHeIII = ptr_at(o_reHeIII);
  dv.brem = ptr_at(o_brem);
  dv.gaHI = ptr_at(o_gaHI);
  dv.gaH2 = ptr_at(o_gaH2);
  dv.gaHe = ptr_at(o_gaHe);
  dv.gaHp = ptr_at(o_gaHp);
  dv.gael = ptr_at(o_gael);
  dv.gphdl = ptr_at(o_gphdl);
  dv.cieco = ptr_at(o_cieco);
  dv.hdlte = ptr_at(o_hdlte);
  dv.hdlow = ptr_at(o_hdlow);
  dv.gasgr = ptr_at(o_gasgr);
  dv.eq_cool = ptr_at(o_eq);
  dv.metals = ptr_at(o_metals);
  // Copy Cloudy axis metadata, bind device pointers, and publish cache entry.
  dv.cl_rank = hv.cl_rank;
  dv.cl_data_size = hv.cl_data_size;
  dv.cl_cooling = ptr_at(o_clcool);
  dv.cl_heating = ptr_at(o_clheat);
  for (int d = 0; d < 5; ++d) {
    dv.cl_dim[d] = hv.cl_dim[d];
    dv.cl_dpar[d] = hv.cl_dpar[d];
    dv.cl_par[d] = ptr_at(o_clpar[d]);
  }

  if (c.d_tv_dev == nullptr) {
    c.d_tv_dev = static_cast<RateCoolTableView *>(
        enzo::device_pool::alloc_device_slab(sizeof(RateCoolTableView)));
  }
  if (enzo::target::unified_memory_compiled()) {
    std::memcpy(c.d_tv_dev, &dv, sizeof(RateCoolTableView));
  } else {
    enzo::device_pool::memcpy_h2d(c.d_tv_dev, &dv, sizeof(RateCoolTableView), 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }
  c.fp = cur_fp;
  c.d_view = dv;
  c.valid = true;
  return dv;
}

namespace {

struct TwoRegimeDeviceBuffers {
  RateCoolDeviceArgs *d_args = nullptr;
  StiffCellWorkItem *d_queue = nullptr;
  std::int32_t *d_stiff_cnt = nullptr;
  std::size_t q_bytes = 0;

  // Allocates pooled device slabs for args, stiff-cell queue (n_active slots),
  // and zero-initialized atomic counter; uploads h_args and counter via H2D.
  void alloc(const RateCoolTableView &tv, const RateCoolParams &params,
             const RateCoolFieldIdx &fidx, std::size_t n_active) {
    const RateCoolDeviceArgs h_args{tv, params, fidx};
    d_args = static_cast<RateCoolDeviceArgs *>(
        enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
    enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    q_bytes = n_active * sizeof(StiffCellWorkItem);
    d_queue = static_cast<StiffCellWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes));
    d_stiff_cnt =
        static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
    const std::int32_t zero_i32 = 0;
    enzo::device_pool::memcpy_h2d(d_stiff_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  // Downloads the Regime 1 stiff-cell count from device into host memory and
  // optionally stores it in *stiff_count_out.
  std::int32_t download_stiff_count(int *stiff_count_out) const {
    std::int32_t n_stiff = 0;
    enzo::device_pool::memcpy_d2h(&n_stiff, d_stiff_cnt, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    if (stiff_count_out != nullptr) {
      *stiff_count_out = static_cast<int>(n_stiff);
    }
    return n_stiff;
  }

  void free() noexcept {
    enzo::device_pool::free_device_slab(d_stiff_cnt, sizeof(std::int32_t));
    enzo::device_pool::free_device_slab(d_queue, q_bytes);
    enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
  }
};

inline bool is_cloudy_9species_eligible_params(const RateCoolParams &cp) noexcept {
  const bool rt_ok = (cp.iradtrans == 0) || (cp.iradtrans == 1 && cp.irt_honly == 0);
  return (cp.dust_params.enabled == 0 && cp.ispecies == 2 && cp.imcool == 3 && cp.imetal == 1 &&
          cp.idust == 0 && cp.idual == 1 && cp.imethod != static_cast<int>(Zeus_Hydro) &&
          cp.use_mhd == 0 && cp.iradtype != 8 && cp.iradshield == 2 && rt_ok && cp.ithreebody == 0);
}

inline int select_cloudy_9species_rank(const RateCoolTableView &tv,
                                       const RateCoolParams &cp) noexcept {
  if (tv.cl_cooling == nullptr || tv.cl_rank < 3 || tv.cl_rank > 5) {
    return 0;
  }
  return is_cloudy_9species_eligible_params(cp) ? tv.cl_rank : 0;
}

// Returns Cloudy rank (3, 4, or 5) only when the table is valid and every
// item in the batch satisfies is_cloudy_9species_eligible_params; else 0.
inline int select_cloudy_9species_rank_batch(const RateCoolTableView &tv,
                                             const RateCoolBatchItem *items,
                                             std::size_t n_items) noexcept {
  if (tv.cl_cooling == nullptr || tv.cl_rank < 3 || tv.cl_rank > 5 || n_items == 0) {
    return 0;
  }
  for (std::size_t li = 0; li < n_items; ++li) {
    if (!is_cloudy_9species_eligible_params(items[li].params)) {
      return 0;
    }
  }
  return tv.cl_rank;
}

// Executes solve_rate_cool on CPU across all active cells partitioned into
// 64-cell segments with OpenMP dynamic(1) scheduling when not nested inside an
// outer parallel region. Specializes kSpecCloudyRank in {0, 3, 4, 5}, runs up
// to kMaxSubcycleIters per cell, and returns the count of cells exceeding
// kFastMaxIters (reduced cleanly across threads).
template <int kSpecCloudyRank>
int run_solve_rate_cool_cpu_ranked(const RateCoolTableView &tv, Real *bslab, std::size_t fstride,
                                   const RateCoolFieldIdx &fidx, const RateCoolParams &params,
                                   std::size_t n_active, int ax, int ay) {
#ifdef _OPENMP
  const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
  constexpr std::size_t kSeg = 64;
  const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
  const CloudyGridCache grid_cloudy_cache = rc_init_cloudy_grid_cache(tv, params);
  const int chem_solver = params.chem_solver;
  const int n_sw =
      (params.rosenbrock_switch_iters > 0) ? params.rosenbrock_switch_iters : kFastMaxIters;
  int stiff_total = 0;
  // Dispatch 64-cell segments dynamically across OpenMP threads for selected solver mode.
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
  for (std::size_t seg = 0; seg < nsegs; ++seg) {
    const std::size_t lo = seg * kSeg;
    const std::size_t hi = enzo::min(lo + kSeg, n_active);
    for (std::size_t aidx = lo; aidx < hi; ++aidx) {
      StiffCellWorkItem st{};
      st.cell = rc_active_cell_coords(aidx, params, ax, ay, st.ix, st.iy, st.iz);
      if (chem_solver == kChemSolverRosenbrock) {
        rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, params, fidx, bslab, fstride, st,
                                                          &grid_cloudy_cache);
        if (st.iter > kFastMaxIters) {
          stiff_total += 1;
        }
      } else if (chem_solver == kChemSolverHybrid) {
        const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
            tv, params, fidx, bslab, fstride, st, true, 1, n_sw, &grid_cloudy_cache, false);
        if (!conv) {
          rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, params, fidx, bslab, fstride, st,
                                                            &grid_cloudy_cache, true);
          stiff_total += 1;
        }
      } else {
        rc_run_rate_cool_cell<kSpecCloudyRank>(tv, params, fidx, bslab, fstride, st, true, 1,
                                               kMaxSubcycleIters, &grid_cloudy_cache);
        if (st.iter > kFastMaxIters) {
          stiff_total += 1;
        }
      }
    }
  }
  return stiff_total;
}

// Executes solve_rate_cool on CPU across a multi-grid batch partitioned into
// 32-cell segments with ONE OpenMP dynamic(1) parallel region so stiff I-front
// or cooling-core grids never starve peer threads and CloudyGridCache / table
// setup is amortized across the entire batch.
template <int kSpecCloudyRank>
void run_solve_rate_cool_batch_cpu_ranked(const RateCoolTableView &tv,
                                          const RateCoolBatchItem *items, std::size_t n_items) {
  constexpr std::size_t kSeg = 32;
  std::vector<std::size_t> seg_offsets(n_items + 1, 0);
  std::vector<std::size_t> item_nact(n_items, 0);
  std::vector<int> item_ax(n_items, 0);
  std::vector<int> item_ay(n_items, 0);
  std::vector<CloudyGridCache> item_gc(n_items);

  bool have_gc = false;
  for (std::size_t i = 0; i < n_items; ++i) {
    int ax = 0, ay = 0, az = 0;
    const std::size_t na = rc_active_dims(items[i].params, ax, ay, az);
    item_nact[i] = na;
    item_ax[i] = ax;
    item_ay[i] = ay;
    seg_offsets[i + 1] = seg_offsets[i] + ((na + kSeg - 1) / kSeg);
    if (na > 0) {
      if (have_gc && items[i].params.imcool == items[i - 1].params.imcool &&
          items[i].params.comp2 == items[i - 1].params.comp2 &&
          items[i].params.zr == items[i - 1].params.zr) {
        item_gc[i] = item_gc[i - 1];
      } else {
        item_gc[i] = rc_init_cloudy_grid_cache(tv, items[i].params);
        have_gc = true;
      }
    } else {
      have_gc = false;
    }
  }
  // Dispatch 32-cell segments dynamically across OpenMP threads to balance stiff cells.
  const std::size_t total_segs = seg_offsets[n_items];
  if (total_segs == 0) {
    return;
  }
#ifdef _OPENMP
  const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::max_threads();
#pragma omp parallel for if (nt > 1 && total_segs >= 4) num_threads(nt) schedule(dynamic, 1)
#endif
  for (std::size_t seg = 0; seg < total_segs; ++seg) {
    const auto it_ub = std::upper_bound(seg_offsets.begin() + 1, seg_offsets.end(), seg);
    const std::size_t gi = static_cast<std::size_t>(it_ub - seg_offsets.begin() - 1);
    const std::size_t lseg = seg - seg_offsets[gi];
    const std::size_t lo = lseg * kSeg;
    const std::size_t hi = enzo::min(lo + kSeg, item_nact[gi]);
    const RateCoolBatchItem &item = items[gi];
    const int ax = item_ax[gi];
    const int ay = item_ay[gi];
    const CloudyGridCache *gc_ptr = &item_gc[gi];
    const int chem_solver = item.params.chem_solver;
    const int n_sw = (item.params.rosenbrock_switch_iters > 0) ? item.params.rosenbrock_switch_iters
                                                               : kFastMaxIters;
    for (std::size_t aidx = lo; aidx < hi; ++aidx) {
      StiffCellWorkItem st{};
      st.cell = rc_active_cell_coords(aidx, item.params, ax, ay, st.ix, st.iy, st.iz);
      if (chem_solver == kChemSolverRosenbrock) {
        rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, item.params, item.fidx, item.bslab,
                                                          item.fstride, st, gc_ptr);
      } else if (chem_solver == kChemSolverHybrid) {
        const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
            tv, item.params, item.fidx, item.bslab, item.fstride, st, true, 1, n_sw, gc_ptr, false);
        if (!conv) {
          rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, item.params, item.fidx, item.bslab,
                                                            item.fstride, st, gc_ptr, true);
        }
      } else {
        rc_run_rate_cool_cell<kSpecCloudyRank>(tv, item.params, item.fidx, item.bslab, item.fstride,
                                               st, true, 1, kMaxSubcycleIters, gc_ptr);
      }
    }
  }
}

// Shared single-grid GPU 3-regime BDF / Hybrid / Pure-Rosenbrock orchestrator for both
// solve_rate_cool (kSolveRateOnly == false, specialized on kSpecCloudyRank) and
// fixed-temperature solve_rate (kSolveRateOnly == true, using device tgas_field).
// Keeps Rosenbrock-23 register pressure isolated into dedicated compacted launches.
template <bool kSolveRateOnly, int kSpecCloudyRank = 0>
void run_single_grid_gpu_chem_regimes(const RateCoolTableView &tv, Real *bslab, std::size_t fstride,
                                      const RateCoolFieldIdx &fidx, const RateCoolParams &params,
                                      const Real *tgas_field, std::size_t n_active, int ax, int ay,
                                      int *stiff_count_out) {
  // Pure-Rosenbrock path: direct single-pass launch without allocating BDF Regime 1 queue.
  if (params.chem_solver == kChemSolverRosenbrock) {
    const RateCoolDeviceArgs h_args{tv, params, fidx};
    RateCoolDeviceArgs *d_args = static_cast<RateCoolDeviceArgs *>(
        enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
    enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    std::int32_t *d_stiff_cnt =
        static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
    const std::int32_t zero_i32 = 0;
    enzo::device_pool::memcpy_h2d(d_stiff_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                  enzo::target::FieldGroupIndex::kCount);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, tgas_field, d_args, d_stiff_cnt)
#endif
    for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
      StiffCellWorkItem st{};
      st.cell = rc_active_cell_coords(aidx, d_args->params, ax, ay, st.ix, st.iy, st.iz);
      rc_run_single_grid_ros_cell<kSolveRateOnly, kSpecCloudyRank>(
          d_args->tv, d_args->params, d_args->fidx, bslab, fstride, tgas_field, st);
      if (st.iter > kFastMaxIters) {
        enzo::batch::atomic_claim_slot(d_stiff_cnt);
      }
    }
    if (stiff_count_out != nullptr) {
      std::int32_t n_stiff = 0;
      enzo::device_pool::memcpy_d2h(&n_stiff, d_stiff_cnt, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
      *stiff_count_out = static_cast<int>(n_stiff);
    }
    enzo::device_pool::free_device_slab(d_stiff_cnt, sizeof(std::int32_t));
    enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
    return;
  }

  // Allocate Regime 1/2 device buffers and determine Hybrid switch iteration cap.
  TwoRegimeDeviceBuffers dev;
  dev.alloc(tv, params, fidx, n_active);
  RateCoolDeviceArgs *d_args = dev.d_args;
  StiffCellWorkItem *d_queue = dev.d_queue;
  std::int32_t *d_stiff_cnt = dev.d_stiff_cnt;

  const bool hybrid_mode = (params.chem_solver == kChemSolverHybrid);
  const int n_sw =
      (params.rosenbrock_switch_iters > 0) ? params.rosenbrock_switch_iters : kFastMaxIters;
  const int r1_end = hybrid_mode ? enzo::min(kFastMaxIters, n_sw) : kFastMaxIters;

  // Regime 1: fast BDF subcycles over all active cells with atomic stiff-cell compaction.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) is_device_ptr( \
        bslab, tgas_field, d_args, d_queue, d_stiff_cnt) firstprivate(r1_end, hybrid_mode)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    StiffCellWorkItem st{};
    st.cell = rc_active_cell_coords(aidx, dp, ax, ay, st.ix, st.iy, st.iz);
    if (!rc_run_single_grid_bdf_cell<kSolveRateOnly, kSpecCloudyRank>(
            dtv, dp, df, bslab, fstride, tgas_field, st, true, 1, r1_end, !hybrid_mode)) {
      const std::int32_t slot = enzo::batch::atomic_claim_slot(d_stiff_cnt);
      d_queue[slot] = st;
    }
  }

  const std::int32_t n_stiff =
      dev.download_stiff_count((hybrid_mode && n_sw > r1_end) ? nullptr : stiff_count_out);

  // Regime 2: finish compacted stiff cells via BDF tail or isolated Rosenbrock-23 launches.
  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
    if (!hybrid_mode) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, tgas_field, d_args, d_queue)
#endif
      for (std::size_t sidx = 0; sidx < ns; ++sidx) {
        rc_run_single_grid_bdf_cell<kSolveRateOnly, kSpecCloudyRank>(
            d_args->tv, d_args->params, d_args->fidx, bslab, fstride, tgas_field, d_queue[sidx],
            false, kFastMaxIters + 1, kMaxSubcycleIters, true);
      }
    } else if (n_sw <= r1_end) {
      // Regime 1 already reached n_sw: launch Rosenbrock directly on d_queue[0..ns).
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, tgas_field, d_args, d_queue)
#endif
      for (std::size_t sidx = 0; sidx < ns; ++sidx) {
        StiffCellWorkItem st{};
        st.cell = d_queue[sidx].cell;
        st.ix = d_queue[sidx].ix;
        st.iy = d_queue[sidx].iy;
        st.iz = d_queue[sidx].iz;
        rc_run_single_grid_ros_cell<kSolveRateOnly, kSpecCloudyRank>(
            d_args->tv, d_args->params, d_args->fidx, bslab, fstride, tgas_field, st, true);
      }
    } else {
      // Regime 2a: finish BDF tail (r1_end+1..n_sw) and compact unconverged cells into d_ros_q.
      const std::size_t rq_bytes = ns * sizeof(RosCellRef);
      RosCellRef *d_ros_q =
          static_cast<RosCellRef *>(enzo::device_pool::alloc_device_slab(rq_bytes));
      std::int32_t *d_ros_cnt =
          static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
      const std::int32_t zero_i32 = 0;
      enzo::device_pool::memcpy_h2d(d_ros_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) is_device_ptr( \
        bslab, tgas_field, d_args, d_queue, d_ros_q, d_ros_cnt) firstprivate(r1_end, n_sw)
#endif
      for (std::size_t sidx = 0; sidx < ns; ++sidx) {
        StiffCellWorkItem st = d_queue[sidx];
        if (!rc_run_single_grid_bdf_cell<kSolveRateOnly, kSpecCloudyRank>(
                d_args->tv, d_args->params, d_args->fidx, bslab, fstride, tgas_field, st, false,
                r1_end + 1, n_sw, false)) {
          const std::int32_t slot = enzo::batch::atomic_claim_slot(d_ros_cnt);
          d_ros_q[slot] = RosCellRef{st.cell, st.ix, st.iy, st.iz};
        }
      }
      // Download Regime 2b count and launch isolated Rosenbrock kernel when n_ros > 0.
      std::int32_t n_ros = 0;
      enzo::device_pool::memcpy_d2h(&n_ros, d_ros_cnt, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
      if (stiff_count_out != nullptr) {
        *stiff_count_out = static_cast<int>(n_ros);
      }
      if (n_ros > 0) {
        const std::size_t nr = static_cast<std::size_t>(n_ros);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, tgas_field, d_args, d_ros_q)
#endif
        for (std::size_t ridx = 0; ridx < nr; ++ridx) {
          StiffCellWorkItem st{};
          st.cell = d_ros_q[ridx].cell;
          st.ix = d_ros_q[ridx].ix;
          st.iy = d_ros_q[ridx].iy;
          st.iz = d_ros_q[ridx].iz;
          rc_run_single_grid_ros_cell<kSolveRateOnly, kSpecCloudyRank>(
              d_args->tv, d_args->params, d_args->fidx, bslab, fstride, tgas_field, st, true);
        }
      }
      enzo::device_pool::free_device_slab(d_ros_cnt, sizeof(std::int32_t));
      enzo::device_pool::free_device_slab(d_ros_q, rq_bytes);
    }
  } else if (hybrid_mode && n_sw > r1_end && stiff_count_out != nullptr) {
    *stiff_count_out = 0;
  }

  dev.free();
}

}  // namespace

// Drives non-equilibrium chemistry and radiative cooling (solve_rate_cool)
// over params.start..end in the SoA baryon slab bslab (stride fstride).
// Forwards device calls without stiff_count_out to the batched launcher so
// tile-offset kernels handle single grids too; otherwise executes either the
// Cloudy-rank-specialized CPU OpenMP path or the two-regime GPU SPMD path
// (Regime 1 up to kFastMaxIters = 16 with atomic queue compaction, followed by
// Regime 2 over [0, n_stiff) only when n_stiff > 0). Writes stiff cell count
// to *stiff_count_out if non-null. Returns SUCCESS.
int run_solve_rate_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx,
                        RateCoolParams params, bool on_device, int *stiff_count_out) {
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_active = rc_active_dims(params, ax, ay, az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  if (on_device && stiff_count_out == nullptr) {
    const RateCoolBatchItem item{bslab, fstride, fidx, params};
    return run_solve_rate_cool_batch(&item, 1, true, nullptr);
  }

  const RateCoolTableView tv = get_table_view(on_device);

  // CPU path: dispatch specialized Cloudy 9-species rank (3/4/5) or general 0.
  if (!on_device) {
    const int cloudy_9species_rank = select_cloudy_9species_rank(tv, params);
    int stiff_total = 0;
    switch (cloudy_9species_rank) {
      case 3:
        stiff_total =
            run_solve_rate_cool_cpu_ranked<3>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
        break;
      case 4:
        stiff_total =
            run_solve_rate_cool_cpu_ranked<4>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
        break;
      case 5:
        stiff_total =
            run_solve_rate_cool_cpu_ranked<5>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
        break;
      default:
        stiff_total =
            run_solve_rate_cool_cpu_ranked<0>(tv, bslab, fstride, fidx, params, n_active, ax, ay);
        break;
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  /* ==================== GPU Pure-Rosenbrock / Two-Regime Path ==================== */
  const int cloudy_9species_rank = select_cloudy_9species_rank(tv, params);
  switch (cloudy_9species_rank) {
    case 3:
      run_single_grid_gpu_chem_regimes<false, 3>(tv, bslab, fstride, fidx, params, nullptr,
                                                 n_active, ax, ay, stiff_count_out);
      break;
    case 4:
      run_single_grid_gpu_chem_regimes<false, 4>(tv, bslab, fstride, fidx, params, nullptr,
                                                 n_active, ax, ay, stiff_count_out);
      break;
    case 5:
      run_single_grid_gpu_chem_regimes<false, 5>(tv, bslab, fstride, fidx, params, nullptr,
                                                 n_active, ax, ay, stiff_count_out);
      break;
    default:
      run_single_grid_gpu_chem_regimes<false, 0>(tv, bslab, fstride, fidx, params, nullptr,
                                                 n_active, ax, ay, stiff_count_out);
      break;
  }
  return SUCCESS;
}

// Drives fixed-species cooling (multi_cool) over params.start..end in the SoA
// baryon slab bslab (stride fstride), updating energy fields only. On CPU,
// uses OpenMP dynamic(1) over 64-cell segments up to kMaxSubcycleIters; on
// GPU, executes Regime 1 (<= kFastMaxIters = 16) with atomic compaction into
// TwoRegimeDeviceBuffers and Regime 2 over [0, n_stiff) when needed. Writes
// stiff cell count to *stiff_count_out if non-null. Returns SUCCESS.
int run_multi_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                   bool on_device, int *stiff_count_out) {
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_active = rc_active_dims(params, ax, ay, az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  // CPU path: dynamic(1) OpenMP over 64-cell segments with stiff reduction.
  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    int stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        StiffCellWorkItem st{};
        st.cell = rc_active_cell_coords(aidx, params, ax, ay, st.ix, st.iy, st.iz);
        rc_run_multi_cool_cell(tv, params, fidx, bslab, fstride, st, true, 1, kMaxSubcycleIters);
        if (st.iter > kFastMaxIters)
          stiff_total += 1;
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  // GPU Regime 1: run up to kFastMaxIters = 16 and compact unconverged cells.
  TwoRegimeDeviceBuffers dev;
  dev.alloc(tv, params, fidx, n_active);
  RateCoolDeviceArgs *d_args = dev.d_args;
  StiffCellWorkItem *d_queue = dev.d_queue;
  std::int32_t *d_stiff_cnt = dev.d_stiff_cnt;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue, d_stiff_cnt)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    StiffCellWorkItem st{};
    st.cell = rc_active_cell_coords(aidx, dp, ax, ay, st.ix, st.iy, st.iz);
    if (!rc_run_multi_cool_cell(dtv, dp, df, bslab, fstride, st, true, 1, kFastMaxIters)) {
      const std::int32_t slot = enzo::batch::atomic_claim_slot(d_stiff_cnt);
      d_queue[slot] = st;
    }
  }

  const std::int32_t n_stiff = dev.download_stiff_count(stiff_count_out);

  // GPU Regime 2: finish only stiff cells queued in [0, n_stiff).
  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue)
#endif
    for (std::size_t sidx = 0; sidx < ns; ++sidx) {
      rc_run_multi_cool_cell(d_args->tv, d_args->params, d_args->fidx, bslab, fstride,
                             d_queue[sidx], false, kFastMaxIters + 1, kMaxSubcycleIters);
    }
  }

  dev.free();
  return SUCCESS;
}

// Begin target-offload region for the per-cell multi_cool cooling-time kernel.
ENZO_BEGIN_DECLARE_TARGET
// Evaluates cooling time for one linear active cell index aidx into out_ct
// (code time units) using rc_eval_cool_multi_cell and internal energy
// max(p2d / (gamma - 1), tiny_val). Outputs 0 for non-positive density; when
// cool_only == 1 returns -energy / edot for net cooling (edot < 0) or huge_val
// otherwise, else |energy / edot| with tiny_val zero-denominator guard.
// Device/host callable; pure read of bslab with disjoint write to out_ct[cell].
inline void rc_eval_cool_multi_time_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                         const RateCoolFieldIdx &fidx, const Real *bslab,
                                         std::size_t fstride, Real *out_ct, int ax, int ay,
                                         int cool_only, Real huge_val, std::size_t aidx) noexcept {
  int ix = 0, iy = 0, iz = 0;
  const std::size_t cell = rc_active_cell_coords(aidx, p, ax, ay, ix, iy, iz);
  StiffCellWorkItem st{};
  rc_load_cell_state(bslab, fstride, fidx, p, cell, ix, iy, iz, false, st);
  if (!(st.d > Real(0.0))) {
    out_ct[cell] = Real(0.0);
    return;
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, cell);
  const Real photogamma_v = (p.iradtrans == 1 && fidx.photogamma >= 0)
                                ? rc_load_field(bslab, fstride, fidx.photogamma, cell)
                                : Real(0.0);
  const double edot_pe = rc_load_pe_edot(bslab, fstride, fidx, p, cell);
  Real dust_nd = Real(0.0);
  Real dust_dg = Real(0.0);
  Real dust_g0 = Real(0.0);
  if (p.dust_params.enabled != 0) {
    rc_eval_dust_diagnostics_cell(bslab, fstride, fidx, p, cell, dust_nd, dust_dg);
    if (p.dust_params.couple_pe_heat != 0) {
      dust_g0 = rc_compute_dust_g0_cell(bslab, fstride, fidx, p, cell, dust_nd);
    }
  }
  const CoolStepOut co = rc_eval_cool_multi_cell(tv, p, st.d, st.e, st.ge, ke_spec, st.de, st.HI,
                                                 st.HII, st.HeI, st.HeII, st.HeIII, st.HM, st.H2I,
                                                 st.H2II, st.HDI, st.metal, photogamma_v, edot_pe,
                                                 Real(0.0), 1, nullptr, dust_nd, dust_dg, dust_g0);
  const Real energy = enzo::max(co.p2d / (p.gamma - Real(1.0)), p.tiny_val);
  if (cool_only == 1) {
    out_ct[cell] =
        (co.edot < 0.0) ? static_cast<Real>(-static_cast<double>(energy) / co.edot) : huge_val;
  } else {
    const double denom = (co.edot != 0.0) ? co.edot : static_cast<double>(p.tiny_val);
    out_ct[cell] = static_cast<Real>(enzo::abs(static_cast<double>(energy) / denom));
  }
}
// End target-offload region for the per-cell multi_cool cooling-time kernel.
ENZO_END_DECLARE_TARGET

// Computes multi-species cooling time over params.start..end from device or
// host SoA baryon slab bslab (stride fstride) into host array
// cooling_time_host (code time units, full grid dims[0]*dims[1]*dims[2]).
// On CPU, runs OpenMP static schedule when n_active >= 256. On GPU, allocates
// pooled device output and args buffers via RAII guard, runs offload kernel
// with thread_limit(128), and copies cooling_time_host back via D2H.
// Returns SUCCESS (no-op when active count is 0 or pointers are null).
int run_cool_multi_time(const Real *bslab, std::size_t fstride, Real *cooling_time_host,
                        RateCoolFieldIdx fidx, RateCoolParams params, int cool_only,
                        bool on_device) {
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_active = rc_active_dims(params, ax, ay, az);
  if (n_active == 0 || bslab == nullptr || cooling_time_host == nullptr) {
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);
  const Real huge_val = static_cast<Real>(huge_number);

  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#pragma omp parallel for if (nt > 1 && n_active >= 256) num_threads(nt) schedule(static)
#endif
    for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
      rc_eval_cool_multi_time_cell(tv, params, fidx, bslab, fstride, cooling_time_host, ax, ay,
                                   cool_only, huge_val, aidx);
    }
    return SUCCESS;
  }

  // GPU path: RAII guard ensures pooled device slabs are freed on exit.
  struct CoolTimeDevGuard {
    Real *d_ct = nullptr;
    RateCoolDeviceArgs *d_args = nullptr;
    std::size_t ct_bytes = 0;
    ~CoolTimeDevGuard() noexcept {
      if (d_args != nullptr) {
        enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
      }
      if (d_ct != nullptr) {
        enzo::device_pool::free_device_slab(d_ct, ct_bytes);
      }
    }
  } guard;

  const std::size_t n_total = static_cast<std::size_t>(params.dims[0]) *
                              static_cast<std::size_t>(params.dims[1]) *
                              static_cast<std::size_t>(params.dims[2]);
  guard.ct_bytes = n_total * sizeof(Real);
  guard.d_ct = static_cast<Real *>(enzo::device_pool::alloc_device_slab(guard.ct_bytes));
  guard.d_args = static_cast<RateCoolDeviceArgs *>(
      enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
  RateCoolDeviceArgs h_args{};
  h_args.tv = tv;
  h_args.params = params;
  h_args.fidx = fidx;
  enzo::device_pool::memcpy_h2d(guard.d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                enzo::target::FieldGroupIndex::kCount);

  // Launch cooling-time kernel over active cells and copy full grid back D2H.
  Real *d_ct = guard.d_ct;
  RateCoolDeviceArgs *d_args = guard.d_args;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_ct)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    rc_eval_cool_multi_time_cell(d_args->tv, d_args->params, d_args->fidx, bslab, fstride, d_ct, ax,
                                 ay, cool_only, huge_val, aidx);
  }

  enzo::device_pool::memcpy_d2h(cooling_time_host, d_ct, guard.ct_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  return SUCCESS;
}

// Drives equilibrium radiative cooling (solve_cool) over params.start..end
// in the SoA baryon slab bslab (stride fstride), updating energy fields only.
// On CPU, uses OpenMP dynamic(1) over 64-cell segments up to kMaxSubcycleIters;
// on GPU, runs Regime 1 (<= kFastMaxIters = 16) with atomic stiff compaction
// followed by Regime 2 over [0, n_stiff) when needed. Writes stiff count to
// *stiff_count_out if non-null. Returns SUCCESS.
int run_solve_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                   bool on_device, int *stiff_count_out) {
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_active = rc_active_dims(params, ax, ay, az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  // CPU path: dynamic(1) OpenMP over 64-cell segments with stiff reduction.
  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    int stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        StiffCellWorkItem st{};
        st.cell = rc_active_cell_coords(aidx, params, ax, ay, st.ix, st.iy, st.iz);
        rc_run_solve_cool_cell(tv, params, fidx, bslab, fstride, st, true, 1, kMaxSubcycleIters);
        if (st.iter > kFastMaxIters)
          stiff_total += 1;
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  // GPU Regime 1: run up to kFastMaxIters = 16 and compact unconverged cells.
  TwoRegimeDeviceBuffers dev;
  dev.alloc(tv, params, fidx, n_active);
  RateCoolDeviceArgs *d_args = dev.d_args;
  StiffCellWorkItem *d_queue = dev.d_queue;
  std::int32_t *d_stiff_cnt = dev.d_stiff_cnt;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue, d_stiff_cnt)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    StiffCellWorkItem st{};
    st.cell = rc_active_cell_coords(aidx, dp, ax, ay, st.ix, st.iy, st.iz);
    if (!rc_run_solve_cool_cell(dtv, dp, df, bslab, fstride, st, true, 1, kFastMaxIters)) {
      const std::int32_t slot = enzo::batch::atomic_claim_slot(d_stiff_cnt);
      d_queue[slot] = st;
    }
  }

  const std::int32_t n_stiff = dev.download_stiff_count(stiff_count_out);

  // GPU Regime 2: finish only stiff cells queued in [0, n_stiff).
  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue)
#endif
    for (std::size_t sidx = 0; sidx < ns; ++sidx) {
      rc_run_solve_cool_cell(d_args->tv, d_args->params, d_args->fidx, bslab, fstride,
                             d_queue[sidx], false, kFastMaxIters + 1, kMaxSubcycleIters);
    }
  }

  dev.free();
  return SUCCESS;
}

// Drives fixed-temperature chemistry rate integration (solve_rate) over
// params.start..end using tgas_field (K) and SoA baryon slab bslab (stride
// fstride), updating species densities only. On CPU, uses OpenMP dynamic(1)
// over 64-cell segments up to kMaxSubcycleIters; on GPU, runs Regime 1
// (<= kFastMaxIters = 16) with atomic compaction and Regime 2 over
// [0, n_stiff) when needed. Writes stiff count to *stiff_count_out if
// non-null. Returns SUCCESS.
int run_solve_rate(Real *bslab, std::size_t fstride, const Real *tgas_field, RateCoolFieldIdx fidx,
                   RateCoolParams params, bool on_device, int *stiff_count_out) {
  int ax = 0, ay = 0, az = 0;
  const std::size_t n_active = rc_active_dims(params, ax, ay, az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  // CPU path: dynamic(1) OpenMP over 64-cell segments with stiff reduction.
  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    const int chem_solver = params.chem_solver;
    const int n_sw =
        (params.rosenbrock_switch_iters > 0) ? params.rosenbrock_switch_iters : kFastMaxIters;
    int stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        StiffCellWorkItem st{};
        st.cell = rc_active_cell_coords(aidx, params, ax, ay, st.ix, st.iy, st.iz);
        if (chem_solver == kChemSolverRosenbrock) {
          rc_run_solve_rate_rosenbrock_cell(tv, params, fidx, bslab, fstride, tgas_field, st);
          if (st.iter > kFastMaxIters) {
            stiff_total += 1;
          }
        } else if (chem_solver == kChemSolverHybrid) {
          const bool conv = rc_run_solve_rate_cell(tv, params, fidx, bslab, fstride, tgas_field, st,
                                                   true, 1, n_sw, false);
          if (!conv) {
            rc_run_solve_rate_rosenbrock_cell(tv, params, fidx, bslab, fstride, tgas_field, st);
            stiff_total += 1;
          }
        } else {
          rc_run_solve_rate_cell(tv, params, fidx, bslab, fstride, tgas_field, st, true, 1,
                                 kMaxSubcycleIters);
          if (st.iter > kFastMaxIters) {
            stiff_total += 1;
          }
        }
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  // GPU path: delegate to shared single-grid 3-regime BDF / Hybrid / Rosenbrock launcher.
  run_single_grid_gpu_chem_regimes<true, 0>(tv, bslab, fstride, fidx, params, tgas_field, n_active,
                                            ax, ay, stiff_count_out);
  return SUCCESS;
}

// Assembles the POD RateCoolParams bundle consumed by CPU and GPU cooling and
// chemistry kernels from grid geometry, CGS/code unit factors at the current
// epoch, and global CoolData/RateData/CloudyCoolingData settings.
//
// Double-precision unit math prevents FP32 underflow of mh^2 (~2.8e-48 g^2):
//   a = aye * a_units,  zr = 1 / a - 1,  a3 = aye^3
//   dom = dens_units * a3 / mh  [cm^-3 per aye^-3-scaled code density]
//   xbase1 = len_units / a [cm],  dbase1 = dens_units * a^3 [g cm^-3]
//   coolunit = (a_units^5 * xbase1^2 * mh^2) / (time_units^3 * dbase1)
//   chunit = erg_eV / (2 * uvel^2 * mh),  rtunits = erg_eV / (time_units *
//            coolunit * dom)
//   comp1 = CoolData.comp * (1 + z)^4,  comp2 = 2.73 * (1 + z) [K]
//
// Algorithm steps:
//   Step 1: Populate grid geometry, solver mode flags, abundances, and
//           precision-dependent convergence tolerance (1e-5 FP32, 1e-10 FP64).
//   Step 2: Compute CGS/code unit ratios in double precision and assign Real
//           fields including Koyama and ionization-energy scaling factors.
//   Step 3: Configure Compton cooling coefficient and CMB temperature floor
//           from ComovingCoordinates or RadiationFieldRedshift.
//   Step 4: Precompute log-space grid spacings for temperature, dust-T, and
//           electron-fraction lookups plus clamped CMB interpolation bin.
//   Step 5: Snapshot dynamic UV, X-ray Compton, and self-shielding scalars.
//
// Host-only; snapshots globals once per call so kernels remain pure POD reads.
RateCoolParams build_rate_cool_params(const int dims[3], const int start[3], const int end[3],
                                      int rank, Real dt, Real dx_code, Real aye, Real a_units,
                                      Real dens_units, Real len_units, Real temp_units,
                                      Real time_units, int ispecies, int imetal, int imcool,
                                      int idust, int idual, int imethod, int use_mhd, int add_rt,
                                      int rt_coupled, int rt_step, Real hi_shield, Real hei_shield,
                                      Real heii_shield, int cool_method) {
  // Step 1: Copy active geometry and solver/radiation mode flags.
  // Disables legacy PhotoelectricHeating when individual-star FUV is active.
  RateCoolParams p{};
  for (int d = 0; d < 3; ++d) {
    p.dims[d] = (d < rank) ? dims[d] : 1;
    p.start[d] = (d < rank) ? start[d] : 0;
    p.end[d] = (d < rank) ? end[d] : 0;
  }
  p.rank = rank;
  p.ispecies = ispecies;
  p.imetal = imetal;
  p.imcool = imcool;
  p.idust = idust;
  p.idual = idual;
  p.imethod = imethod;
  p.use_mhd = use_mhd;
  p.ih2co = CoolData.ih2co;
  p.ipiht = CoolData.ipiht;
  p.igammah = (enzo::star::GlobalIndividualStarParams().fuv_heating != 0 ||
               (enzo::dust::IsCoupledDustEnabled() &&
                enzo::dust::GlobalCoupledDustParams().couple_pe_heat != 0))
                  ? 0
                  : PhotoelectricHeating;
  p.iradtype = RadiationFieldType;
  p.iradshield = RadiationData.RadiationShield;
  p.iradtrans = add_rt;
  p.iradcoupled = rt_coupled;
  p.iradstep = rt_step;
  p.irt_honly = RadiativeTransferHydrogenOnly;
  p.ih2optical = H2OpticalDepthApproximation;
  p.ih2limiter = H2ChemistryTimestepLimiter;
  p.iciecool = CIECooling;
  p.ithreebody = ThreeBodyRate;
  p.icmbTfloor = CloudyCoolingData.CMBTemperatureFloor;
  p.iClHeat = CloudyCoolingData.IncludeCloudyHeating;
  p.cool_method = cool_method;
  p.nratec = (CoolData.NumberOfTemperatureBins > 0) ? CoolData.NumberOfTemperatureBins
                                                    : RateData.NumberOfTemperatureBins;
  p.ndratec = RateData.NumberOfDustTemperatureBins;
  p.n_xe = CoolData.NumberOfElectronFracBins;
  p.chem_solver = ChemistrySolver;
  p.rosenbrock_switch_iters =
      (ChemistryRosenbrockSwitchIters > 0) ? ChemistryRosenbrockSwitchIters : kFastMaxIters;
  p.rosenbrock_max_subcycles =
      (ChemistryRosenbrockMaxSubcycles > 0) ? ChemistryRosenbrockMaxSubcycles : 1000;
  p.rosenbrock_rtol =
      (ChemistryRosenbrockRTol > Real(0.0)) ? ChemistryRosenbrockRTol : Real(1.0e-3);
  const Real raw_atol =
      (ChemistryRosenbrockATol > Real(0.0)) ? ChemistryRosenbrockATol : Real(1.0e-10);
  p.rosenbrock_atol = (sizeof(Real) == 4) ? enzo::max(raw_atol, Real(1.0e-6)) : raw_atol;

  // Step 1b: Copy timestep, abundances, table bounds, and FP32/FP64 tol.
  p.dt = dt;
  p.gamma = Gamma;
  p.fh = CoolData.HydrogenFractionByMass;
  p.dtoh = CoolData.DeuteriumToHydrogenRatio;
  p.z_solar = CoolData.SolarMetalFractionByMass;
  p.utem = temp_units;
  p.mu = Mu;
  p.temstart = CoolData.TemperatureStart;
  p.temend = CoolData.TemperatureEnd;
  p.dtemstart = RateData.DustTemperatureStart;
  p.dtemend = RateData.DustTemperatureEnd;
  p.clEleFra = CloudyCoolingData.CloudyElectronFractionFactor;
  p.tiny_val = tiny_number;
  p.tolerance = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-10);

  // Step 2: Compute CGS unit ratios in double precision on host to avoid FP32 mh^2 underflow.
  const double d_aye = static_cast<double>(aye);
  const double d_uaye = static_cast<double>(a_units);
  const double d_urho = static_cast<double>(dens_units);
  const double d_uxyz = static_cast<double>(len_units);
  const double d_utim = static_cast<double>(time_units);
  const double d_utem = static_cast<double>(temp_units);
  const double d_a3 = d_aye * d_aye * d_aye;
  const double d_dom = d_urho * d_a3 / static_cast<double>(mh);
  const double d_xbase1 = d_uxyz / (d_aye * d_uaye);
  const double d_dbase1 = d_urho * std::pow(d_aye * d_uaye, 3.0);
  const double d_coolunit = (std::pow(d_uaye, 5.0) * d_xbase1 * d_xbase1 * static_cast<double>(mh) *
                             static_cast<double>(mh)) /
                            (d_utim * d_utim * d_utim * d_dbase1);
  const double d_uvel = d_uxyz / d_utim;
  const double d_chunit =
      static_cast<double>(erg_eV) / (2.0 * d_uvel * d_uvel * static_cast<double>(mh));
  const double d_rtunits = static_cast<double>(erg_eV) / d_utim / d_coolunit / d_dom;
  const double d_zr = 1.0 / (d_aye * d_uaye) - 1.0;

  // Store aye, dom, cooling/heating/RT conversions, and Koyama scale factors.
  p.aye = aye;
  p.a3 = static_cast<Real>(d_a3);
  p.inv_a3 = static_cast<Real>(1.0 / d_a3);
  p.zr = static_cast<Real>(d_zr);
  p.dom = static_cast<Real>(d_dom);
  p.dom_inv = static_cast<Real>(1.0 / d_dom);
  p.coolunit = static_cast<Real>(d_coolunit);
  p.chunit = static_cast<Real>(d_chunit);
  p.rtunits = static_cast<Real>(d_rtunits);
  p.gasgr_tdust_fac = static_cast<Real>(d_coolunit / static_cast<double>(mh));
  p.dx_cgs = static_cast<Real>(static_cast<double>(dx_code) * d_xbase1);
  p.xbase1 = static_cast<Real>(d_xbase1);
  p.k24_sec_fac = static_cast<Real>(d_coolunit * d_utim / (13.6 * static_cast<double>(erg_eV)));
  p.k26_sec_fac = static_cast<Real>(d_coolunit * d_utim / (24.6 * static_cast<double>(erg_eV)));
  p.koyama_fac = static_cast<Real>(d_urho / (static_cast<double>(mh) * static_cast<double>(mh)));
  p.koyama_scale =
      static_cast<Real>(d_utim / (d_utem * static_cast<double>(kboltz)) * static_cast<double>(mh));

  // Step 3: Set Compton cooling rate and CMB temperature floor (K).
  if (ComovingCoordinates == 1) {
    p.comp1 = static_cast<Real>(static_cast<double>(CoolData.comp) * std::pow(1.0 + d_zr, 4.0));
    p.comp2 = static_cast<Real>(2.73 * (1.0 + d_zr));
  } else if (RadiationFieldRedshift >= Real(0.0)) {
    const double rz = static_cast<double>(RadiationFieldRedshift);
    p.comp1 = static_cast<Real>(static_cast<double>(CoolData.comp) * std::pow(1.0 + rz, 4.0));
    p.comp2 = static_cast<Real>(2.73 * (1.0 + rz));
  } else {
    p.comp1 = Real(1.0e-35);
    p.comp2 = tiny_number;
  }

  // Step 4: Precompute log-grid bounds, bin widths, and CMB lookup bin.
  p.logtem0 = enzo::log(p.temstart);
  p.logtem9 = enzo::log(p.temend);
  p.dlogtem =
      (p.nratec > 1) ? ((p.logtem9 - p.logtem0) / static_cast<Real>(p.nratec - 1)) : Real(1.0);
  if (p.ndratec > 1 && p.dtemstart > Real(0.0) && p.dtemend > p.dtemstart) {
    p.d_logtem0 = enzo::log(p.dtemstart);
    p.d_logtem9 = enzo::log(p.dtemend);
    p.d_dlogtem = (p.d_logtem9 - p.d_logtem0) / static_cast<Real>(p.ndratec - 1);
  }
  if (p.n_xe > 1 && CoolData.ElectronFracStart > Real(0.0) &&
      CoolData.ElectronFracEnd > CoolData.ElectronFracStart) {
    p.logxe0 = enzo::log(CoolData.ElectronFracStart);
    p.logxe1 = enzo::log(CoolData.ElectronFracEnd);
    p.dlogxea = (p.logxe1 - p.logxe0) / static_cast<Real>(p.n_xe - 1);
    p.logtcmb =
        enzo::min(enzo::max(enzo::log(enzo::max(p.comp2, tiny_number)), p.logtem0), p.logtem9);
    int tidx = static_cast<int>((p.logtcmb - p.logtem0) / p.dlogtem);
    if (tidx < 0)
      tidx = 0;
    if (tidx > p.nratec - 2)
      tidx = p.nratec - 2;
    p.tcmb_idx = tidx;
    p.dlogTcmb = (p.logtcmb - (p.logtem0 + static_cast<Real>(tidx) * p.dlogtem)) / p.dlogtem;
  }

  // Step 5: Snapshot dynamic UV/X-ray radiation and shielding scalars.
  p.k24 = RateData.k24;
  p.k25 = RateData.k25;
  p.k26 = RateData.k26;
  p.k27 = RateData.k27;
  p.k28 = RateData.k28;
  p.k29 = RateData.k29;
  p.k30 = RateData.k30;
  p.k31 = RateData.k31;
  p.piHI = CoolData.piHI;
  p.piHeI = CoolData.piHeI;
  p.piHeII = CoolData.piHeII;
  p.gammah = CoolData.gammah;
  p.comp_xray = CoolData.comp_xray;
  p.temp_xray = CoolData.temp_xray;
  p.avgsighp = hi_shield;
  p.avgsighep = hei_shield;
  p.avgsighe2p = heii_shield;

  // Step 6: Snapshot CoupledDust configuration & CGS unit conversion factors.
  p.dust_params = enzo::dust::GlobalCoupledDustParams();
  p.dust_derived = enzo::dust::MakeCoupledDustDerived(p.dust_params);
  p.dens_units_cgs = static_cast<Real>(d_urho);
  p.time_units_s = static_cast<Real>(d_utim);
  p.dx_proper_cgs = static_cast<Real>(static_cast<double>(dx_code) * d_uxyz);
  const double d_vel_units =
      (ComovingCoordinates == 1 && d_aye > 0.0) ? (d_uxyz / (d_aye * d_utim)) : d_uvel;
  const double d_pe_conv = enzo::pe::VolumetricHeatingCodeToCgs(d_urho, d_vel_units, d_utim);
  p.inv_pe_conv_a3 = (d_pe_conv > 0.0) ? ((1.0 / d_a3) / d_pe_conv) : 0.0;
  const double d_flux_conv = d_pe_conv * d_uxyz;
  p.fuv_flux_to_g0 = d_flux_conv / enzo::pe::kHabingFluxCgs;
  const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
  p.dust_ot_fuv_shield =
      (indiv_p.fuv_heating != 0 && (indiv_p.rt_optically_thin_fuv != 0 || add_rt == 0)) ? 1 : 0;
  p.fuv_temp_cutoff = (indiv_p.fuv_heating != 0) ? indiv_p.fuv_temperature_cutoff : Real(0.0);
  if (p.dust_params.habing_g0 >= Real(0.0)) {
    p.dust_g0_bg = p.dust_params.habing_g0;
  } else {
    const double eff_z =
        (ComovingCoordinates == 1)
            ? d_zr
            : ((RadiationFieldRedshift >= Real(0.0)) ? static_cast<double>(RadiationFieldRedshift)
                                                     : 0.0);
    p.dust_g0_bg = static_cast<Real>(enzo::pe::EvaluateHM2012FUVBackgroundCgs(eff_z, true) /
                                     enzo::pe::kHabingFluxCgs);
  }
  return p;
}

// Computes gas temperature (K) directly on the GPU over the entire grid
// p.dims[0]*p.dims[1]*p.dims[2] from device-resident SoA baryon slab bslab
// (stride fstride) into device buffer d_tgas. Strips specific magnetic energy
// before pressure evaluation (and skips ke_spec for Zeus_Hydro or idual).
// For ispecies >= 1, constructs species number density proxy nd (weights 0.25
// He, 0.5 H2, 1/16 metals+sn_colour) and rescales pressure by H2 effective
// gamma_eff when ispecies > 1; for ispecies == 0 uses mean molecular weight
// mu. Floors output temperature at 1.0 K. Device-only; frees temp args slab.
void run_compute_temperature_device(const Real *bslab, std::size_t fstride, Real *d_tgas,
                                    RateCoolFieldIdx fidx, RateCoolParams p) {
  const std::size_t total = static_cast<std::size_t>(p.dims[0]) *
                            static_cast<std::size_t>(p.dims[1]) *
                            static_cast<std::size_t>(p.dims[2]);
  const RateCoolDeviceArgs h_args{RateCoolTableView{}, p, fidx};
  RateCoolDeviceArgs *d_args = static_cast<RateCoolDeviceArgs *>(
      enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
  enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                enzo::target::FieldGroupIndex::kCount);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_tgas, d_args)
#endif
  for (std::size_t cell = 0; cell < total; ++cell) {
    // Extract MHD-adjusted internal/total energy and gas pressure (code units).
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    const Real d_raw = bslab[static_cast<std::size_t>(df.dens) * fstride + cell];
    const Real mag_e = rc_compute_mag_spec(bslab, fstride, df, dp.use_mhd, d_raw, cell);
    const Real e_val = bslab[static_cast<std::size_t>(df.te) * fstride + cell] - mag_e;
    const Real ge_val = (dp.idual == 1 && df.ge >= 0)
                            ? bslab[static_cast<std::size_t>(df.ge) * fstride + cell]
                            : Real(0.0);
    const Real ke_spec = (dp.imethod == static_cast<int>(Zeus_Hydro) || dp.idual == 1)
                             ? Real(0.0)
                             : rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
    Real pres = rc_compute_gas_pressure(dp, d_raw, e_val, ge_val, ke_spec);
    // Convert pressure to K using species proxy nd and H2 gamma_eff if active.
    if (dp.ispecies >= 1) {
      const Real nother = Real(0.25) * (rc_load_field(bslab, fstride, df.hei, cell) +
                                        rc_load_field(bslab, fstride, df.heii, cell) +
                                        rc_load_field(bslab, fstride, df.heiii, cell)) +
                          rc_load_field(bslab, fstride, df.hi, cell) +
                          rc_load_field(bslab, fstride, df.hii, cell) +
                          rc_load_field(bslab, fstride, df.de, cell);
      Real nd = nother;
      if (dp.ispecies > 1) {
        const Real nH2 = Real(0.5) * (rc_load_field(bslab, fstride, df.h2i, cell) +
                                      rc_load_field(bslab, fstride, df.h2ii, cell));
        const Real nd_h = (nother == Real(0.0)) ? dp.tiny_val : nother;
        const Real temp_h2 = enzo::max(dp.utem * pres / (nd_h + nH2), Real(1.0));
        const Real gamma1 = enzo::eos::compute_h2_gamma_eff(temp_h2, nd_h, nH2, dp.gamma);
        const Real gm1 = dp.gamma - Real(1.0);
        if (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon) {
          pres *= (gamma1 - Real(1.0)) / gm1;
        }
        nd += rc_load_field(bslab, fstride, df.hm, cell) + nH2;
      }
      // Add metal proxy (mean mass ~16 mH) and clamp gas temperature >= 1 K.
      if (dp.imetal == 1) {
        Real m_raw = Real(0.0);
        if (df.metal >= 0)
          m_raw += bslab[static_cast<std::size_t>(df.metal) * fstride + cell];
        if (df.sn_colour >= 0) {
          m_raw += bslab[static_cast<std::size_t>(df.sn_colour) * fstride + cell];
        }
        nd += m_raw / Real(16.0);
      }
      d_tgas[cell] = enzo::max(pres * dp.utem / enzo::max(nd, dp.tiny_val), Real(1.0));
    } else {
      d_tgas[cell] = enzo::max(pres * dp.utem * dp.mu / enzo::max(d_raw, dp.tiny_val), Real(1.0));
    }
  }
  enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
}

namespace {

struct StiffBatchWorkItem {
  std::int32_t item_idx;
  StiffCellWorkItem st;
};

// Launches the batched two-regime GPU solve_rate_cool kernels for one VRAM
// chunk of grids using 128-cell tiles (kTile = 128) and Cloudy specialization
// kSpecCloudyRank in {0, 3, 4, 5}. Regime 1 runs up to kFastMaxIters = 16
// subcycles across all tiled active cells, atomically compacts unconverged
// items into d_queue, and records warp-max Regime 1 iterations in d_wsub.
// After downloading n_stiff, Regime 2 launches only when n_stiff > 0 with
// 32-thread warp padding (ns_padded) to finish subcycles [17, kMaxSubcycleIters]
// and accumulate warp-max excess iterations into d_wsub.
template <int kSpecCloudyRank>
[[gnu::noinline]] void dispatch_rate_cool_batch_regimes(
    const RateCoolTableView *d_tv, const RateCoolBatchItem *d_items, const CloudyGridCache *d_gc,
    bool gc_uniform, const std::int32_t *d_toffs, std::size_t chunk_n, std::int32_t ntiles,
    StiffBatchWorkItem *d_queue, std::int32_t *d_stiff_cnt, std::uint32_t *d_wsub,
    enzo::staging::StagingPack &meta_pack, const enzo::staging::Slice<std::int32_t> &sl_cnt,
    int chem_solver, int n_sw, [[maybe_unused]] int launch_nth_stiff = 128) {
  constexpr std::int32_t kTile = 128;

  /* Pure Rosenbrock mode: skip BDF Regime 1 & stiff queue completely. */
  if (chem_solver == kChemSolverRosenbrock) {
    enzo::batch::for_each_tile_offsets_batch<kTile, kTile, 128>(
        d_toffs, chunk_n, ntiles,
        [d_tv, d_items, d_gc, gc_uniform, d_wsub](std::int32_t li, std::int32_t aidx_i32)
#if defined(__clang__)
            __attribute__((always_inline)) noexcept
#elif defined(__GNUC__)
            noexcept __attribute__((always_inline))
#else
            noexcept
#endif
        {
          const RateCoolBatchItem &it = d_items[li];
          const RateCoolParams &dp = it.params;
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          int ax = 0, ay = 0, az = 0;
          const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
          std::uint32_t lane_iters = 0u;
          if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
            StiffCellWorkItem st{};
            st.cell = rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix,
                                            st.iy, st.iz);
            const RosCellRunResult res = rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(
                *d_tv, dp, it.fidx, it.bslab, it.fstride, st, gc_ptr);
            lane_iters = rc_ros_weighted_substeps(dp, res);
          }
          if (d_wsub != nullptr) {
            rc_accumulate_tile_warp_max_iters(d_wsub, li, lane_iters);
          }
        });
    return;
  }

  // Compact stiff cells after 4 subcycles instead of 16 so 31 converged threads in a warp
  // do not stall for 12 idle Cloudy/BDF iterations waiting on 1 moderately stiff cell;
  // unconverged cells resume bit-identically in compacted Regime 2.
  constexpr int kBatchFastMaxIters = 4;
  const bool hybrid_mode = (chem_solver == kChemSolverHybrid);
  const int r1_end = hybrid_mode ? enzo::min(kBatchFastMaxIters, n_sw) : kBatchFastMaxIters;
  /* Regime 1: fast BDF subcycles over all tiled active cells;
     thread_limit(384) caps REG <= 168 for 3 blocks/SM (+50% occupancy on Hopper). */
  enzo::batch::for_each_tile_offsets_batch<kTile, kTile, 384>(
      d_toffs, chunk_n, ntiles,
      [d_tv, d_items, d_gc, gc_uniform, d_queue, d_stiff_cnt, d_wsub, r1_end, hybrid_mode](
          std::int32_t li, std::int32_t aidx_i32)
#if defined(__clang__)
          __attribute__((always_inline)) noexcept
#elif defined(__GNUC__)
          noexcept __attribute__((always_inline))
#else
          noexcept
#endif
      {
        const RateCoolBatchItem &it = d_items[li];
        const RateCoolParams &dp = it.params;
        const CloudyGridCache *gc_ptr =
            (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
        int ax = 0, ay = 0, az = 0;
        const std::size_t n_act = rc_active_dims(dp, ax, ay, az);
        std::uint32_t lane_iters = 0u;
        if (aidx_i32 >= 0 && static_cast<std::size_t>(aidx_i32) < n_act) {
          StiffCellWorkItem st{};
          st.cell = rc_active_cell_coords(static_cast<std::size_t>(aidx_i32), dp, ax, ay, st.ix,
                                          st.iy, st.iz);
          const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(
              *d_tv, dp, it.fidx, it.bslab, it.fstride, st, true, 1, r1_end, gc_ptr, !hybrid_mode);
          lane_iters = static_cast<std::uint32_t>((st.iter > 0) ? st.iter : 1);
          if (!conv) {
            const std::int32_t slot = enzo::batch::atomic_claim_slot(d_stiff_cnt);
            d_queue[slot].item_idx = li;
            d_queue[slot].st = st;
          }
        }
        if (d_wsub != nullptr) {
          rc_accumulate_tile_warp_max_iters(d_wsub, li, lane_iters);
        }
      });

  const std::int32_t n_stiff =
      meta_pack.download_scalar(sl_cnt, 0, enzo::target::FieldGroupIndex::kCount);

  /* Regime 2: compacted pure-SPMD over ONLY stiff cells across all batched grids */
  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
    const std::size_t ns_padded = ((ns + 31u) / 32u) * 32u;
    [[maybe_unused]] const int n_teams_stiff = static_cast<int>((ns_padded + 127u) / 128u);
    if (!hybrid_mode) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_stiff) \
    num_threads(launch_nth_stiff) thread_limit(384)                       \
    is_device_ptr(d_tv, d_items, d_gc, d_queue, d_wsub) firstprivate(gc_uniform, r1_end)
#endif
      for (std::size_t sidx = 0; sidx < ns_padded; ++sidx) {
        std::int32_t li = -1;
        std::uint32_t extra_iters = 0u;
        if (sidx < ns) {
          li = d_queue[sidx].item_idx;
          const RateCoolBatchItem &it = d_items[li];
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          StiffCellWorkItem st = d_queue[sidx].st;
          rc_run_rate_cool_cell<kSpecCloudyRank>(*d_tv, it.params, it.fidx, it.bslab, it.fstride,
                                                 st, false, r1_end + 1, kMaxSubcycleIters, gc_ptr);
          if (st.iter > r1_end) {
            extra_iters = static_cast<std::uint32_t>(st.iter - r1_end);
          }
        }
        if (d_wsub != nullptr) {
          rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
        }
      }
    } else if (n_sw <= r1_end) {
      /* Regime 1 already reached n_sw: launch dedicated Rosenbrock kernel over d_queue[0..ns). */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_stiff) \
    num_threads(launch_nth_stiff) thread_limit(128)                       \
    is_device_ptr(d_tv, d_items, d_gc, d_queue, d_wsub) firstprivate(gc_uniform)
#endif
      for (std::size_t sidx = 0; sidx < ns_padded; ++sidx) {
        std::int32_t li = -1;
        std::uint32_t extra_iters = 0u;
        if (sidx < ns) {
          li = d_queue[sidx].item_idx;
          const RateCoolBatchItem &it = d_items[li];
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          StiffCellWorkItem st{};
          st.cell = d_queue[sidx].st.cell;
          st.ix = d_queue[sidx].st.ix;
          st.iy = d_queue[sidx].st.iy;
          st.iz = d_queue[sidx].st.iz;
          const RosCellRunResult res = rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(
              *d_tv, it.params, it.fidx, it.bslab, it.fstride, st, gc_ptr, true);
          extra_iters = rc_ros_weighted_substeps(it.params, res);
        }
        if (d_wsub != nullptr) {
          rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
        }
      }
    } else {
      /* Regime 2a: BDF tail (r1_end+1..n_sw) without Rosenbrock local arrays, compacting
         only truly stiff cells (> n_sw) into lightweight d_ros_q[0..n_ros). */
      const std::size_t rq_bytes = ns * sizeof(RosBatchCellRef);
      RosBatchCellRef *d_ros_q =
          static_cast<RosBatchCellRef *>(enzo::device_pool::alloc_device_slab(rq_bytes));
      std::int32_t *d_ros_cnt =
          static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
      const std::int32_t zero_i32 = 0;
      enzo::device_pool::memcpy_h2d(d_ros_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_stiff)   \
    num_threads(launch_nth_stiff) thread_limit(384)                         \
    is_device_ptr(d_tv, d_items, d_gc, d_queue, d_ros_q, d_ros_cnt, d_wsub) \
    firstprivate(gc_uniform, r1_end, n_sw)
#endif
      for (std::size_t sidx = 0; sidx < ns_padded; ++sidx) {
        std::int32_t li = -1;
        std::uint32_t extra_iters = 0u;
        if (sidx < ns) {
          li = d_queue[sidx].item_idx;
          const RateCoolBatchItem &it = d_items[li];
          const CloudyGridCache *gc_ptr =
              (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
          StiffCellWorkItem st = d_queue[sidx].st;
          const bool conv = rc_run_rate_cool_cell<kSpecCloudyRank>(*d_tv, it.params, it.fidx,
                                                                   it.bslab, it.fstride, st, false,
                                                                   r1_end + 1, n_sw, gc_ptr, false);
          if (st.iter > r1_end) {
            extra_iters = static_cast<std::uint32_t>(st.iter - r1_end);
          }
          if (!conv) {
            const std::int32_t slot = enzo::batch::atomic_claim_slot(d_ros_cnt);
            d_ros_q[slot] = RosBatchCellRef{li, st.cell, st.ix, st.iy, st.iz};
          }
        }
        if (d_wsub != nullptr) {
          rc_accumulate_stiff_warp_max_iters(d_wsub, li, extra_iters);
        }
      }

      /* Regime 2b: download compacted count and launch 32-lane warp-padded Rosenbrock kernel
         over d_ros_q[0..nr), accumulating RHS-weighted ROS2 cost into d_wsub. */
      std::int32_t n_ros = 0;
      enzo::device_pool::memcpy_d2h(&n_ros, d_ros_cnt, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
      if (n_ros > 0) {
        const std::size_t nr = static_cast<std::size_t>(n_ros);
        const std::size_t nr_padded = ((nr + 31u) / 32u) * 32u;
        [[maybe_unused]] const int n_teams_ros = static_cast<int>((nr_padded + 127u) / 128u);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(n_teams_ros) \
    num_threads(launch_nth_stiff) thread_limit(128)                     \
    is_device_ptr(d_tv, d_items, d_gc, d_ros_q, d_wsub) firstprivate(gc_uniform)
#endif
        for (std::size_t ridx = 0; ridx < nr_padded; ++ridx) {
          std::int32_t li = -1;
          std::uint32_t ros_iters = 0u;
          if (ridx < nr) {
            li = d_ros_q[ridx].item_idx;
            const RateCoolBatchItem &it = d_items[li];
            const CloudyGridCache *gc_ptr =
                (d_gc != nullptr) ? (gc_uniform ? &d_gc[0] : &d_gc[li]) : nullptr;
            StiffCellWorkItem st{};
            st.cell = d_ros_q[ridx].cell;
            st.ix = d_ros_q[ridx].ix;
            st.iy = d_ros_q[ridx].iy;
            st.iz = d_ros_q[ridx].iz;
            const RosCellRunResult res = rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(
                *d_tv, it.params, it.fidx, it.bslab, it.fstride, st, gc_ptr, true);
            ros_iters = rc_ros_weighted_substeps(it.params, res);
          }
          if (d_wsub != nullptr) {
            rc_accumulate_stiff_warp_max_iters(d_wsub, li, ros_iters);
          }
        }
      }
      enzo::device_pool::free_device_slab(d_ros_cnt, sizeof(std::int32_t));
      enzo::device_pool::free_device_slab(d_ros_q, rq_bytes);
    }
  }
}

}  // namespace

// Batches solve_rate_cool across n_items grids for CPU or GPU execution.
// On CPU, loops sequentially over run_solve_rate_cool(on_device = false); on
// GPU, processes grids in VRAM-bounded chunks so each chunk's pooled
// StiffBatchWorkItem queue stays within 1/8 of free VRAM (or 1/10 of total
// VRAM when free_vram == 0), clamped to [65536, 4194304] active cells.
//
// Algorithm steps:
//   Step 1: Compute VRAM-bounded max_chunk_active and greedily pack grids
//           into the current chunk [start_item, end_item).
//   Step 2: Build 128-cell tile-offset table (h_toffs) over chunk grids.
//   Step 3: Stage view, batch descriptors, tile offsets, atomic counter, and
//           warp substep array in one StagingPack H2D upload; allocate d_queue.
//   Step 4: Select shared Cloudy 9-species rank (0 if heterogeneous) and
//           invoke dispatch_rate_cool_batch_regimes<rank>.
//   Step 5: Download optional warp_substeps_out slice and free d_queue.
//
// Residency / invariants: all item bslab pointers must be device-resident
// when on_device is true. Optionally populates warp_substeps_out (zeroed on
// entry) with per-grid warp-max substep telemetry. Returns SUCCESS on GPU or
// propagates FAIL from CPU fallback.
int run_solve_rate_cool_batch(const RateCoolBatchItem *items, std::size_t n_items, bool on_device,
                              std::uint32_t *warp_substeps_out) {
  if (n_items == 0 || items == nullptr)
    return SUCCESS;

  if (warp_substeps_out != nullptr) {
    std::fill_n(warp_substeps_out, n_items, 0u);
  }

  if (!on_device) {
    const RateCoolTableView tv = get_table_view(false);
    const int cloudy_9species_rank = select_cloudy_9species_rank_batch(tv, items, n_items);
    switch (cloudy_9species_rank) {
      case 3:
        run_solve_rate_cool_batch_cpu_ranked<3>(tv, items, n_items);
        break;
      case 4:
        run_solve_rate_cool_batch_cpu_ranked<4>(tv, items, n_items);
        break;
      case 5:
        run_solve_rate_cool_batch_cpu_ranked<5>(tv, items, n_items);
        break;
      default:
        run_solve_rate_cool_batch_cpu_ranked<0>(tv, items, n_items);
        break;
    }
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(true);
  const RateCoolTableView tv_host = get_table_view(false);
  static thread_local std::vector<CloudyGridCache> h_gc;

  // Step 1: Bound chunk active-cell budget from VRAM (at most 1/8 free or 1/10
  // total when free_vram == 0, clamped to [65536, 33554432] cells) so the pooled
  // stiff-cell queue stays safe on small-VRAM GPUs while minimizing chunk launches
  // and D2H stiff-count stalls on high-VRAM GPUs (e.g., H200 141 GiB).
  constexpr std::size_t kMinChunkActive = 65536;
  constexpr std::size_t kMaxChunkActiveCap = 33554432;
  std::size_t max_chunk_active = kMaxChunkActiveCap;
  std::size_t free_vram = 0;
  std::size_t total_vram = 0;
  if (enzo::device_pool::query_vram_info_cached(0, &free_vram, &total_vram) &&
      (free_vram > 0 || total_vram > 0)) {
    const std::size_t budget_bytes = (free_vram > 0) ? (free_vram / 8u) : (total_vram / 10u);
    const std::size_t by_vram = budget_bytes / sizeof(StiffBatchWorkItem);
    max_chunk_active = enzo::min(kMaxChunkActiveCap, enzo::max(kMinChunkActive, by_vram));
  }
  constexpr std::int32_t kTile = 128;

  // Greedily pack consecutive grids until adding one exceeds max_chunk_active.
  std::size_t start_item = 0;
  while (start_item < n_items) {
    std::size_t end_item = start_item;
    std::size_t chunk_active = 0;
    while (end_item < n_items) {
      const RateCoolParams &p = items[end_item].params;
      const int ax = p.end[0] - p.start[0] + 1;
      const int ay = p.end[1] - p.start[1] + 1;
      const int az = p.end[2] - p.start[2] + 1;
      const std::size_t na = (ax > 0 && ay > 0 && az > 0)
                                 ? (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) *
                                    static_cast<std::size_t>(az))
                                 : 0;
      if (end_item > start_item &&
          (chunk_active + na > max_chunk_active ||
           p.chem_solver != items[start_item].params.chem_solver ||
           p.rosenbrock_switch_iters != items[start_item].params.rosenbrock_switch_iters))
        break;
      chunk_active += na;
      end_item++;
    }

    const std::size_t chunk_n = end_item - start_item;
    if (chunk_active == 0) {
      start_item = end_item;
      continue;
    }

    // Step 2: Build 128-cell tile-offset map for uniform GPU tile dispatch.
    const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
        chunk_n,
        [&](std::size_t li) -> std::int32_t {
          const RateCoolParams &p = items[start_item + li].params;
          const int ax = p.end[0] - p.start[0] + 1;
          const int ay = p.end[1] - p.start[1] + 1;
          const int az = p.end[2] - p.start[2] + 1;
          if (ax <= 0 || ay <= 0 || az <= 0) {
            return 0;
          }
          return static_cast<std::int32_t>(ax) * static_cast<std::int32_t>(ay) *
                 static_cast<std::int32_t>(az);
        },
        kTile);
    const std::int32_t ntiles = h_toffs.back();
    if (ntiles <= 0) {
      start_item = end_item;
      continue;
    }

    // Precompute grid-constant Cloudy table quantities once per unique (imcool, comp2, tiny_val,
    // zr); when all grids in the chunk share one CloudyGridCache (standard on AMR levels & RT),
    // stage only 1 scalar entry instead of chunk_n copies.
    bool gc_uniform = true;
    const RateCoolParams &p0 = items[start_item].params;
    const CloudyGridCache gc0 = rc_init_cloudy_grid_cache(tv_host, p0);
    for (std::size_t li = 1; li < chunk_n; ++li) {
      const RateCoolParams &p = items[start_item + li].params;
      if (p.imcool != p0.imcool || p.comp2 != p0.comp2 || p.tiny_val != p0.tiny_val ||
          p.zr != p0.zr) {
        gc_uniform = false;
        break;
      }
    }
    if (!gc_uniform) {
      h_gc.resize(chunk_n);
      h_gc[0] = gc0;
      int prev_imcool = p0.imcool;
      Real prev_comp2 = p0.comp2;
      Real prev_tiny = p0.tiny_val;
      Real prev_zr = p0.zr;
      CloudyGridCache prev_gc = gc0;
      for (std::size_t li = 1; li < chunk_n; ++li) {
        const RateCoolParams &p = items[start_item + li].params;
        if (p.imcool == prev_imcool && p.comp2 == prev_comp2 && p.tiny_val == prev_tiny &&
            p.zr == prev_zr) {
          h_gc[li] = prev_gc;
        } else {
          prev_gc = rc_init_cloudy_grid_cache(tv_host, p);
          prev_imcool = p.imcool;
          prev_comp2 = p.comp2;
          prev_tiny = p.tiny_val;
          prev_zr = p.zr;
          h_gc[li] = prev_gc;
        }
      }
    }

    // Step 3: Upload chunk metadata via one StagingPack (reusing persistent cached d_tv_dev
    // and skipping sl_wsub allocation/H2D when warp_substeps_out is null).
    const RateCoolTableView *d_tv_cached = table_cache().d_tv_dev;
    enzo::staging::StagingPack meta_pack;
    enzo::staging::Slice<RateCoolTableView> sl_tv{};
    if (d_tv_cached == nullptr) {
      sl_tv = meta_pack.reserve<RateCoolTableView>(1);
    }
    const auto sl_items = meta_pack.reserve<RateCoolBatchItem>(chunk_n);
    const auto sl_gc = meta_pack.reserve<CloudyGridCache>(gc_uniform ? std::size_t(1) : chunk_n);
    const auto sl_toffs = meta_pack.reserve(h_toffs);
    const auto sl_cnt = meta_pack.reserve<std::int32_t>(1);
    enzo::staging::Slice<std::uint32_t> sl_wsub{};
    if (warp_substeps_out != nullptr) {
      sl_wsub = meta_pack.reserve<std::uint32_t>(chunk_n);
    }
    meta_pack.allocate();
    if (d_tv_cached == nullptr) {
      meta_pack.copy_in_scalar(sl_tv, tv);
    }
    meta_pack.copy_in(sl_items, items + start_item, chunk_n);
    if (gc_uniform) {
      meta_pack.copy_in_scalar(sl_gc, gc0);
    } else {
      meta_pack.copy_in(sl_gc, h_gc);
    }
    meta_pack.copy_in(sl_toffs, h_toffs);
    meta_pack.zero_in(sl_cnt);
    if (warp_substeps_out != nullptr) {
      meta_pack.zero_in(sl_wsub);
    }
    meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    // Bind staged device pointers and allocate stiff queue only when BDF/Hybrid is active.
    const RateCoolTableView *d_tv =
        (d_tv_cached != nullptr) ? d_tv_cached : meta_pack.device_ptr(sl_tv);
    const RateCoolBatchItem *d_items = meta_pack.device_ptr(sl_items);
    const CloudyGridCache *d_gc = meta_pack.device_ptr(sl_gc);
    const std::int32_t *d_toffs = meta_pack.device_ptr(sl_toffs);
    std::int32_t *d_stiff_cnt = meta_pack.device_ptr(sl_cnt);
    std::uint32_t *d_wsub =
        (warp_substeps_out != nullptr) ? meta_pack.device_ptr(sl_wsub) : nullptr;

    const int chunk_chem_solver = p0.chem_solver;
    const int chunk_n_sw =
        (p0.rosenbrock_switch_iters > 0) ? p0.rosenbrock_switch_iters : kFastMaxIters;
    const std::size_t q_bytes = (chunk_chem_solver == kChemSolverRosenbrock)
                                    ? std::size_t(0)
                                    : (chunk_active * sizeof(StiffBatchWorkItem));
    StiffBatchWorkItem *d_queue =
        (q_bytes > 0)
            ? static_cast<StiffBatchWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes))
            : nullptr;

    // Step 4: Specialize Cloudy 9-species rank only when all chunk items match.
    const int cloudy_9species_rank =
        select_cloudy_9species_rank_batch(tv, items + start_item, chunk_n);

    switch (cloudy_9species_rank) {
      case 3:
        dispatch_rate_cool_batch_regimes<3>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
      case 4:
        dispatch_rate_cool_batch_regimes<4>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
      case 5:
        dispatch_rate_cool_batch_regimes<5>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
      default:
        dispatch_rate_cool_batch_regimes<0>(d_tv, d_items, d_gc, gc_uniform, d_toffs, chunk_n,
                                            ntiles, d_queue, d_stiff_cnt, d_wsub, meta_pack, sl_cnt,
                                            chunk_chem_solver, chunk_n_sw);
        break;
    }

    // Step 5: Download optional per-grid warp-max substeps and free queue.
    if (warp_substeps_out != nullptr) {
      meta_pack.download_into(sl_wsub, warp_substeps_out + start_item, chunk_n, 0,
                              enzo::target::FieldGroupIndex::kCount);
    }

    if (d_queue != nullptr) {
      enzo::device_pool::free_device_slab(d_queue, q_bytes);
    }
    start_item = end_item;
  }

  return SUCCESS;
}

}  // namespace enzo::cooling
