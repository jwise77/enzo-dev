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

#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "cooling/RateCoolKernels.h"
#include "global_data.h"
#include "macros_and_parameters.h"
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
  Eint nratec = 0;
  Eint ndratec = 0;
  Eint n_xe = 0;
  Eint cl_rank = 0;
  Eint cl_size = 0;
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

TableFingerprint capture_fingerprint() noexcept {
  TableFingerprint fp{};
  const Eint nr = (CoolData.NumberOfTemperatureBins > 0) ? CoolData.NumberOfTemperatureBins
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
  RateCoolTableView d_view{};
  std::atomic<std::uint64_t> uploads{0};
};

DeviceTableCache &table_cache() noexcept {
  static DeviceTableCache c;
  return c;
}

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
  tv.k50 = RateData.k50;
  tv.k51 = RateData.k51;
  tv.k52 = RateData.k52;
  tv.k53 = RateData.k53;
  tv.k54 = RateData.k54;
  tv.k55 = RateData.k55;
  tv.k56 = RateData.k56;
  tv.h2dust = RateData.h2dust;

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

  tv.cl_rank = CloudyCoolingData.CloudyCoolingGridRank;
  tv.cl_data_size = CloudyCoolingData.CloudyDataSize;
  tv.cl_cooling = CloudyCoolingData.CloudyCooling;
  tv.cl_heating = CloudyCoolingData.CloudyHeating;
  if (tv.cl_rank > 0 && CloudyCoolingData.CloudyCoolingGridDimension != nullptr &&
      CloudyCoolingData.CloudyCoolingGridParameters != nullptr) {
    for (Eint d = 0; d < tv.cl_rank && d < 5; ++d) {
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

inline Real rc_load_field(const Real *bslab, std::size_t fstride, Eint fidx,
                          std::size_t cell) noexcept {
  return (fidx >= 0) ? bslab[static_cast<std::size_t>(fidx) * fstride + cell] : Real(0.0);
}

inline Real rc_compute_ke_spec(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                               Eint rank, std::size_t cell) noexcept {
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

inline Real rc_compute_mag_spec(const Real *bslab, std::size_t fstride,
                                const RateCoolFieldIdx &fidx, Eint use_mhd, Real d_raw,
                                std::size_t cell) noexcept {
  if (use_mhd == 0 || fidx.b1 < 0 || fidx.b2 < 0 || fidx.b3 < 0) {
    return Real(0.0);
  }
  const Real bx = bslab[static_cast<std::size_t>(fidx.b1) * fstride + cell];
  const Real by = bslab[static_cast<std::size_t>(fidx.b2) * fstride + cell];
  const Real bz = bslab[static_cast<std::size_t>(fidx.b3) * fstride + cell];
  return Real(0.5) * (bx * bx + by * by + bz * bz) / d_raw;
}

inline void rc_load_cell_state(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                               const RateCoolParams &p, std::size_t cell, Eint ix, Eint iy, Eint iz,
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

inline void rc_store_rate_cool_state(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                     const RateCoolParams &p,
                                     const StiffCellWorkItem &st) noexcept {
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
  bslab[static_cast<std::size_t>(fidx.de) * fstride + cell] = st.de * p.a3;
  bslab[static_cast<std::size_t>(fidx.hi) * fstride + cell] = st.HI * p.a3;
  bslab[static_cast<std::size_t>(fidx.hii) * fstride + cell] = st.HII * p.a3;
  bslab[static_cast<std::size_t>(fidx.hei) * fstride + cell] = st.HeI * p.a3;
  bslab[static_cast<std::size_t>(fidx.heii) * fstride + cell] = st.HeII * p.a3;
  bslab[static_cast<std::size_t>(fidx.heiii) * fstride + cell] = st.HeIII * p.a3;
  if (p.ispecies > 1) {
    bslab[static_cast<std::size_t>(fidx.hm) * fstride + cell] = st.HM * p.a3;
    bslab[static_cast<std::size_t>(fidx.h2i) * fstride + cell] = st.H2I * p.a3;
    bslab[static_cast<std::size_t>(fidx.h2ii) * fstride + cell] = st.H2II * p.a3;
  }
  if (p.ispecies > 2) {
    bslab[static_cast<std::size_t>(fidx.di) * fstride + cell] = st.DI * p.a3;
    bslab[static_cast<std::size_t>(fidx.dii) * fstride + cell] = st.DII * p.a3;
    bslab[static_cast<std::size_t>(fidx.hdi) * fstride + cell] = st.HDI * p.a3;
  }
}

inline void rc_store_species_only(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                  const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  const std::size_t cell = st.cell;
  bslab[static_cast<std::size_t>(fidx.de) * fstride + cell] = st.de;
  bslab[static_cast<std::size_t>(fidx.hi) * fstride + cell] = st.HI;
  bslab[static_cast<std::size_t>(fidx.hii) * fstride + cell] = st.HII;
  bslab[static_cast<std::size_t>(fidx.hei) * fstride + cell] = st.HeI;
  bslab[static_cast<std::size_t>(fidx.heii) * fstride + cell] = st.HeII;
  bslab[static_cast<std::size_t>(fidx.heiii) * fstride + cell] = st.HeIII;
  if (p.ispecies > 1) {
    bslab[static_cast<std::size_t>(fidx.hm) * fstride + cell] = st.HM;
    bslab[static_cast<std::size_t>(fidx.h2i) * fstride + cell] = st.H2I;
    bslab[static_cast<std::size_t>(fidx.h2ii) * fstride + cell] = st.H2II;
  }
  if (p.ispecies > 2) {
    bslab[static_cast<std::size_t>(fidx.di) * fstride + cell] = st.DI;
    bslab[static_cast<std::size_t>(fidx.dii) * fstride + cell] = st.DII;
    bslab[static_cast<std::size_t>(fidx.hdi) * fstride + cell] = st.HDI;
  }
}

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

void free_device_tables() noexcept {
  DeviceTableCache &c = table_cache();
  std::lock_guard<std::mutex> lk(c.mtx);
  if (c.d_slab != nullptr) {
    enzo::device_pool::free_device_slab(c.d_slab, c.d_slab_bytes);
    c.d_slab = nullptr;
    c.d_slab_bytes = 0;
  }
  c.valid = false;
  c.d_view = RateCoolTableView{};
}

RateCoolTableView get_table_view(bool for_device) {
  const RateCoolTableView hv = build_host_view();
  if (!for_device) {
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

  std::size_t o_clpar[5] = {static_cast<std::size_t>(-1), static_cast<std::size_t>(-1),
                            static_cast<std::size_t>(-1), static_cast<std::size_t>(-1),
                            static_cast<std::size_t>(-1)};
  for (Eint d = 0; d < hv.cl_rank && d < 5; ++d) {
    o_clpar[d] = register_table(hv.cl_par[d], static_cast<std::size_t>(hv.cl_dim[d]));
  }
  const std::size_t o_clcool =
      register_table(hv.cl_cooling, static_cast<std::size_t>(hv.cl_data_size));
  const std::size_t o_clheat =
      register_table(hv.cl_heating, static_cast<std::size_t>(hv.cl_data_size));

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
  dv.cl_rank = hv.cl_rank;
  dv.cl_data_size = hv.cl_data_size;
  dv.cl_cooling = ptr_at(o_clcool);
  dv.cl_heating = ptr_at(o_clheat);
  for (Eint d = 0; d < 5; ++d) {
    dv.cl_dim[d] = hv.cl_dim[d];
    dv.cl_dpar[d] = hv.cl_dpar[d];
    dv.cl_par[d] = ptr_at(o_clpar[d]);
  }

  c.fp = cur_fp;
  c.d_view = dv;
  c.valid = true;
  return dv;
}

Eint run_solve_rate_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx,
                         RateCoolParams params, bool on_device, Eint *stiff_count_out) {
  const Eint ax = params.end[0] - params.start[0] + 1;
  const Eint ay = params.end[1] - params.start[1] + 1;
  const Eint az = params.end[2] - params.start[2] + 1;
  const std::size_t n_active =
      static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    const Real *d_arr = bslab + static_cast<std::size_t>(fidx.dens) * fstride;
    Eint stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        const Eint ix = params.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
        const Eint iy = params.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                            static_cast<std::size_t>(ay));
        const Eint iz =
            params.start[2] +
            static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
        const std::size_t cell =
            (static_cast<std::size_t>(iz) * static_cast<std::size_t>(params.dims[1]) +
             static_cast<std::size_t>(iy)) *
                static_cast<std::size_t>(params.dims[0]) +
            static_cast<std::size_t>(ix);

        const Real kphHI_v = (params.iradtrans == 1 && fidx.kphHI >= 0)
                                 ? rc_load_field(bslab, fstride, fidx.kphHI, cell)
                                 : Real(0.0);
        if (params.iradtrans == 1 && params.iradcoupled == 1) {
          if (params.iradstep == 1 && !(kphHI_v > Real(0.0)))
            continue;
          if (params.iradstep == 0 && (kphHI_v > Real(0.0)))
            continue;
        }
        const Real kphHeI_v = (params.iradtrans == 1 && params.irt_honly == 0 && fidx.kphHeI >= 0)
                                  ? rc_load_field(bslab, fstride, fidx.kphHeI, cell)
                                  : Real(0.0);
        const Real kphHeII_v = (params.iradtrans == 1 && params.irt_honly == 0 && fidx.kphHeII >= 0)
                                   ? rc_load_field(bslab, fstride, fidx.kphHeII, cell)
                                   : Real(0.0);
        const Real kdissH2I_v = (params.iradtrans == 1 && params.ispecies > 1 && fidx.kdissH2I >= 0)
                                    ? rc_load_field(bslab, fstride, fidx.kdissH2I, cell)
                                    : Real(0.0);
        const Real photogamma_raw = (params.iradtrans == 1 && fidx.photogamma >= 0)
                                        ? rc_load_field(bslab, fstride, fidx.photogamma, cell)
                                        : Real(0.0);
        const Real hi_0 =
            (params.iradtrans == 1 && params.ispecies >= 1)
                ? (rc_load_field(bslab, fstride, fidx.hi, cell) * params.inv_a3)
                : Real(0.0);
        const Real hei_0 =
            (params.iradtrans == 1 && params.irt_honly == 0 && params.ispecies >= 1)
                ? (rc_load_field(bslab, fstride, fidx.hei, cell) * params.inv_a3)
                : Real(0.0);
        const Real heii_0 =
            (params.iradtrans == 1 && params.irt_honly == 0 && params.ispecies >= 1)
                ? (rc_load_field(bslab, fstride, fidx.heii, cell) * params.inv_a3)
                : Real(0.0);
        const RTPhotoHeatSplit rt_heat = rc_split_rt_photoheating(
            params, photogamma_raw, hi_0, kphHI_v, hei_0, kphHeI_v, heii_0, kphHeII_v);

        StiffCellWorkItem st{};
        rc_load_cell_state(bslab, fstride, fidx, params, cell, ix, iy, iz, true, st);
        const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, params.rank, cell);
        const Real divrho =
            (params.ispecies > 1 && (params.iradshield == 2 || params.iradshield == 3))
                ? rc_sobolev_divrho(d_arr, params, ix, iy, iz, st.d)
                : params.tiny_val;

        rc_advance_rate_cool_cell(tv, params, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v,
                                  rt_heat.photogamma_hi, rt_heat.edot_he, divrho, 1,
                                  kMaxSubcycleIters);
        if (st.iter > kFastMaxIters) {
          stiff_total += 1;
        }
        rc_make_consistent(params, st);
        rc_store_rate_cool_state(bslab, fstride, fidx, params, st);
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  /* ==================== GPU Two-Regime Pure-SPMD Path ==================== */
  const RateCoolDeviceArgs h_args{tv, params, fidx};
  RateCoolDeviceArgs *d_args = static_cast<RateCoolDeviceArgs *>(
      enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
  enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                enzo::target::FieldGroupIndex::kCount);
  const std::size_t q_bytes = n_active * sizeof(StiffCellWorkItem);
  StiffCellWorkItem *d_queue =
      static_cast<StiffCellWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes));
  std::int32_t *d_stiff_cnt =
      static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
  const std::int32_t zero_i32 = 0;
  enzo::device_pool::memcpy_h2d(d_stiff_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);

  /* Regime 1: up to kFastMaxIters = 16 subcycles over all active cells */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue, d_stiff_cnt)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    const Eint ix = dp.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
    const Eint iy = dp.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                    static_cast<std::size_t>(ay));
    const Eint iz =
        dp.start[2] +
        static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
    const std::size_t cell = (static_cast<std::size_t>(iz) * static_cast<std::size_t>(dp.dims[1]) +
                              static_cast<std::size_t>(iy)) *
                                 static_cast<std::size_t>(dp.dims[0]) +
                             static_cast<std::size_t>(ix);

    const Real kphHI_v = (dp.iradtrans == 1 && df.kphHI >= 0)
                             ? rc_load_field(bslab, fstride, df.kphHI, cell)
                             : Real(0.0);
    if (dp.iradtrans == 1 && dp.iradcoupled == 1) {
      if (dp.iradstep == 1 && !(kphHI_v > Real(0.0)))
        continue;
      if (dp.iradstep == 0 && (kphHI_v > Real(0.0)))
        continue;
    }
    const Real kphHeI_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeI >= 0)
                              ? rc_load_field(bslab, fstride, df.kphHeI, cell)
                              : Real(0.0);
    const Real kphHeII_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeII >= 0)
                               ? rc_load_field(bslab, fstride, df.kphHeII, cell)
                               : Real(0.0);
    const Real kdissH2I_v = (dp.iradtrans == 1 && dp.ispecies > 1 && df.kdissH2I >= 0)
                                ? rc_load_field(bslab, fstride, df.kdissH2I, cell)
                                : Real(0.0);
    const Real photogamma_raw = (dp.iradtrans == 1 && df.photogamma >= 0)
                                    ? rc_load_field(bslab, fstride, df.photogamma, cell)
                                    : Real(0.0);
    const Real hi_0 = (dp.iradtrans == 1 && dp.ispecies >= 1)
                          ? (rc_load_field(bslab, fstride, df.hi, cell) * dp.inv_a3)
                          : Real(0.0);
    const Real hei_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                           ? (rc_load_field(bslab, fstride, df.hei, cell) * dp.inv_a3)
                           : Real(0.0);
    const Real heii_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                            ? (rc_load_field(bslab, fstride, df.heii, cell) * dp.inv_a3)
                            : Real(0.0);
    const RTPhotoHeatSplit rt_heat = rc_split_rt_photoheating(
        dp, photogamma_raw, hi_0, kphHI_v, hei_0, kphHeI_v, heii_0, kphHeII_v);

    StiffCellWorkItem st{};
    rc_load_cell_state(bslab, fstride, df, dp, cell, ix, iy, iz, true, st);
    const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
    const Real *d_arr = bslab + static_cast<std::size_t>(df.dens) * fstride;
    const Real divrho = (dp.ispecies > 1 && (dp.iradshield == 2 || dp.iradshield == 3))
                            ? rc_sobolev_divrho(d_arr, dp, ix, iy, iz, st.d)
                            : dp.tiny_val;

    const bool conv = rc_advance_rate_cool_cell(
        dtv, dp, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v, rt_heat.photogamma_hi,
        rt_heat.edot_he, divrho, 1, kFastMaxIters);
    if (conv) {
      rc_make_consistent(dp, st);
      rc_store_rate_cool_state(bslab, fstride, df, dp, st);
    } else {
      std::int32_t slot = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
      {
        slot = d_stiff_cnt[0];
        d_stiff_cnt[0] += 1;
      }
      d_queue[slot] = st;
    }
  }

  std::int32_t n_stiff = 0;
  enzo::device_pool::memcpy_d2h(&n_stiff, d_stiff_cnt, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);
  if (stiff_count_out != nullptr)
    *stiff_count_out = static_cast<Eint>(n_stiff);

  /* Regime 2: compacted pure-SPMD over ONLY stiff cells [0, n_stiff) */
  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue)
#endif
    for (std::size_t sidx = 0; sidx < ns; ++sidx) {
      const RateCoolTableView &dtv = d_args->tv;
      const RateCoolParams &dp = d_args->params;
      const RateCoolFieldIdx &df = d_args->fidx;
      StiffCellWorkItem &st = d_queue[sidx];
      const std::size_t cell = st.cell;
      const Real kphHI_v = (dp.iradtrans == 1 && df.kphHI >= 0)
                               ? rc_load_field(bslab, fstride, df.kphHI, cell)
                               : Real(0.0);
      const Real kphHeI_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeI >= 0)
                                ? rc_load_field(bslab, fstride, df.kphHeI, cell)
                                : Real(0.0);
      const Real kphHeII_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeII >= 0)
                                 ? rc_load_field(bslab, fstride, df.kphHeII, cell)
                                 : Real(0.0);
      const Real kdissH2I_v = (dp.iradtrans == 1 && dp.ispecies > 1 && df.kdissH2I >= 0)
                                  ? rc_load_field(bslab, fstride, df.kdissH2I, cell)
                                  : Real(0.0);
      const Real photogamma_raw = (dp.iradtrans == 1 && df.photogamma >= 0)
                                      ? rc_load_field(bslab, fstride, df.photogamma, cell)
                                      : Real(0.0);
      const Real hi_0 = (dp.iradtrans == 1 && dp.ispecies >= 1)
                            ? (rc_load_field(bslab, fstride, df.hi, cell) * dp.inv_a3)
                            : Real(0.0);
      const Real hei_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                             ? (rc_load_field(bslab, fstride, df.hei, cell) * dp.inv_a3)
                             : Real(0.0);
      const Real heii_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                              ? (rc_load_field(bslab, fstride, df.heii, cell) * dp.inv_a3)
                              : Real(0.0);
      const RTPhotoHeatSplit rt_heat = rc_split_rt_photoheating(
          dp, photogamma_raw, hi_0, kphHI_v, hei_0, kphHeI_v, heii_0, kphHeII_v);
      const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
      const Real *d_arr = bslab + static_cast<std::size_t>(df.dens) * fstride;
      const Real divrho = (dp.ispecies > 1 && (dp.iradshield == 2 || dp.iradshield == 3))
                              ? rc_sobolev_divrho(d_arr, dp, st.ix, st.iy, st.iz, st.d)
                              : dp.tiny_val;
      rc_advance_rate_cool_cell(dtv, dp, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v,
                                rt_heat.photogamma_hi, rt_heat.edot_he, divrho, kFastMaxIters + 1,
                                kMaxSubcycleIters);
      rc_make_consistent(dp, st);
      rc_store_rate_cool_state(bslab, fstride, df, dp, st);
    }
  }

  enzo::device_pool::free_device_slab(d_stiff_cnt, sizeof(std::int32_t));
  enzo::device_pool::free_device_slab(d_queue, q_bytes);
  enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
  return SUCCESS;
}

Eint run_multi_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                    bool on_device, Eint *stiff_count_out) {
  const Eint ax = params.end[0] - params.start[0] + 1;
  const Eint ay = params.end[1] - params.start[1] + 1;
  const Eint az = params.end[2] - params.start[2] + 1;
  const std::size_t n_active =
      static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    Eint stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        const Eint ix = params.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
        const Eint iy = params.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                            static_cast<std::size_t>(ay));
        const Eint iz =
            params.start[2] +
            static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
        const std::size_t cell =
            (static_cast<std::size_t>(iz) * static_cast<std::size_t>(params.dims[1]) +
             static_cast<std::size_t>(iy)) *
                static_cast<std::size_t>(params.dims[0]) +
            static_cast<std::size_t>(ix);
        const Real photogamma_v = (params.iradtrans == 1 && fidx.photogamma >= 0)
                                      ? rc_load_field(bslab, fstride, fidx.photogamma, cell)
                                      : Real(0.0);
        StiffCellWorkItem st{};
        rc_load_cell_state(bslab, fstride, fidx, params, cell, ix, iy, iz, false, st);
        const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, params.rank, cell);
        rc_advance_multi_cool_cell(tv, params, st, ke_spec, photogamma_v, 1, kMaxSubcycleIters);
        if (st.iter > kFastMaxIters)
          stiff_total += 1;
        rc_store_energy_only(bslab, fstride, fidx, params, st);
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  const RateCoolDeviceArgs h_args{tv, params, fidx};
  RateCoolDeviceArgs *d_args = static_cast<RateCoolDeviceArgs *>(
      enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
  enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                enzo::target::FieldGroupIndex::kCount);
  const std::size_t q_bytes = n_active * sizeof(StiffCellWorkItem);
  StiffCellWorkItem *d_queue =
      static_cast<StiffCellWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes));
  std::int32_t *d_stiff_cnt =
      static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
  const std::int32_t zero_i32 = 0;
  enzo::device_pool::memcpy_h2d(d_stiff_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue, d_stiff_cnt)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    const Eint ix = dp.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
    const Eint iy = dp.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                    static_cast<std::size_t>(ay));
    const Eint iz =
        dp.start[2] +
        static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
    const std::size_t cell = (static_cast<std::size_t>(iz) * static_cast<std::size_t>(dp.dims[1]) +
                              static_cast<std::size_t>(iy)) *
                                 static_cast<std::size_t>(dp.dims[0]) +
                             static_cast<std::size_t>(ix);
    const Real photogamma_v = (dp.iradtrans == 1 && df.photogamma >= 0)
                                  ? rc_load_field(bslab, fstride, df.photogamma, cell)
                                  : Real(0.0);
    StiffCellWorkItem st{};
    rc_load_cell_state(bslab, fstride, df, dp, cell, ix, iy, iz, false, st);
    const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
    const bool conv =
        rc_advance_multi_cool_cell(dtv, dp, st, ke_spec, photogamma_v, 1, kFastMaxIters);
    if (conv) {
      rc_store_energy_only(bslab, fstride, df, dp, st);
    } else {
      std::int32_t slot = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
      {
        slot = d_stiff_cnt[0];
        d_stiff_cnt[0] += 1;
      }
      d_queue[slot] = st;
    }
  }

  std::int32_t n_stiff = 0;
  enzo::device_pool::memcpy_d2h(&n_stiff, d_stiff_cnt, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);
  if (stiff_count_out != nullptr)
    *stiff_count_out = static_cast<Eint>(n_stiff);

  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue)
#endif
    for (std::size_t sidx = 0; sidx < ns; ++sidx) {
      const RateCoolTableView &dtv = d_args->tv;
      const RateCoolParams &dp = d_args->params;
      const RateCoolFieldIdx &df = d_args->fidx;
      StiffCellWorkItem &st = d_queue[sidx];
      const std::size_t cell = st.cell;
      const Real photogamma_v = (dp.iradtrans == 1 && df.photogamma >= 0)
                                    ? rc_load_field(bslab, fstride, df.photogamma, cell)
                                    : Real(0.0);
      const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
      rc_advance_multi_cool_cell(dtv, dp, st, ke_spec, photogamma_v, kFastMaxIters + 1,
                                 kMaxSubcycleIters);
      rc_store_energy_only(bslab, fstride, df, dp, st);
    }
  }

  enzo::device_pool::free_device_slab(d_stiff_cnt, sizeof(std::int32_t));
  enzo::device_pool::free_device_slab(d_queue, q_bytes);
  enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
  return SUCCESS;
}

Eint run_solve_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                    bool on_device, Eint *stiff_count_out) {
  const Eint ax = params.end[0] - params.start[0] + 1;
  const Eint ay = params.end[1] - params.start[1] + 1;
  const Eint az = params.end[2] - params.start[2] + 1;
  const std::size_t n_active =
      static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    Eint stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        const Eint ix = params.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
        const Eint iy = params.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                            static_cast<std::size_t>(ay));
        const Eint iz =
            params.start[2] +
            static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
        const std::size_t cell =
            (static_cast<std::size_t>(iz) * static_cast<std::size_t>(params.dims[1]) +
             static_cast<std::size_t>(iy)) *
                static_cast<std::size_t>(params.dims[0]) +
            static_cast<std::size_t>(ix);
        StiffCellWorkItem st{};
        rc_load_cell_state(bslab, fstride, fidx, params, cell, ix, iy, iz, false, st);
        const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, params.rank, cell);
        rc_advance_solve_cool_cell(tv, params, st, ke_spec, 1, kMaxSubcycleIters);
        if (st.iter > kFastMaxIters)
          stiff_total += 1;
        rc_store_energy_only(bslab, fstride, fidx, params, st);
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  const RateCoolDeviceArgs h_args{tv, params, fidx};
  RateCoolDeviceArgs *d_args = static_cast<RateCoolDeviceArgs *>(
      enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
  enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                enzo::target::FieldGroupIndex::kCount);
  const std::size_t q_bytes = n_active * sizeof(StiffCellWorkItem);
  StiffCellWorkItem *d_queue =
      static_cast<StiffCellWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes));
  std::int32_t *d_stiff_cnt =
      static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
  const std::int32_t zero_i32 = 0;
  enzo::device_pool::memcpy_h2d(d_stiff_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue, d_stiff_cnt)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    const Eint ix = dp.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
    const Eint iy = dp.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                    static_cast<std::size_t>(ay));
    const Eint iz =
        dp.start[2] +
        static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
    const std::size_t cell = (static_cast<std::size_t>(iz) * static_cast<std::size_t>(dp.dims[1]) +
                              static_cast<std::size_t>(iy)) *
                                 static_cast<std::size_t>(dp.dims[0]) +
                             static_cast<std::size_t>(ix);
    StiffCellWorkItem st{};
    rc_load_cell_state(bslab, fstride, df, dp, cell, ix, iy, iz, false, st);
    const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
    const bool conv = rc_advance_solve_cool_cell(dtv, dp, st, ke_spec, 1, kFastMaxIters);
    if (conv) {
      rc_store_energy_only(bslab, fstride, df, dp, st);
    } else {
      std::int32_t slot = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
      {
        slot = d_stiff_cnt[0];
        d_stiff_cnt[0] += 1;
      }
      d_queue[slot] = st;
    }
  }

  std::int32_t n_stiff = 0;
  enzo::device_pool::memcpy_d2h(&n_stiff, d_stiff_cnt, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);
  if (stiff_count_out != nullptr)
    *stiff_count_out = static_cast<Eint>(n_stiff);

  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, d_args, d_queue)
#endif
    for (std::size_t sidx = 0; sidx < ns; ++sidx) {
      const RateCoolTableView &dtv = d_args->tv;
      const RateCoolParams &dp = d_args->params;
      const RateCoolFieldIdx &df = d_args->fidx;
      StiffCellWorkItem &st = d_queue[sidx];
      const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, st.cell);
      rc_advance_solve_cool_cell(dtv, dp, st, ke_spec, kFastMaxIters + 1, kMaxSubcycleIters);
      rc_store_energy_only(bslab, fstride, df, dp, st);
    }
  }

  enzo::device_pool::free_device_slab(d_stiff_cnt, sizeof(std::int32_t));
  enzo::device_pool::free_device_slab(d_queue, q_bytes);
  enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
  return SUCCESS;
}

Eint run_solve_rate(Real *bslab, std::size_t fstride, const Real *tgas_field, RateCoolFieldIdx fidx,
                    RateCoolParams params, bool on_device, Eint *stiff_count_out) {
  const Eint ax = params.end[0] - params.start[0] + 1;
  const Eint ay = params.end[1] - params.start[1] + 1;
  const Eint az = params.end[2] - params.start[2] + 1;
  const std::size_t n_active =
      static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
  if (n_active == 0) {
    if (stiff_count_out != nullptr)
      *stiff_count_out = 0;
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(on_device);

  if (!on_device) {
#ifdef _OPENMP
    const int nt = enzo_omp::in_parallel() ? 1 : enzo_omp::inner_threads();
#endif
    constexpr std::size_t kSeg = 64;
    const std::size_t nsegs = (n_active + kSeg - 1) / kSeg;
    Eint stiff_total = 0;
#ifdef _OPENMP
#pragma omp parallel for if (nt > 1 && nsegs >= 4) num_threads(nt) schedule(dynamic, 1) \
    reduction(+ : stiff_total)
#endif
    for (std::size_t seg = 0; seg < nsegs; ++seg) {
      const std::size_t lo = seg * kSeg;
      const std::size_t hi = enzo::min(lo + kSeg, n_active);
      for (std::size_t aidx = lo; aidx < hi; ++aidx) {
        const Eint ix = params.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
        const Eint iy = params.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                            static_cast<std::size_t>(ay));
        const Eint iz =
            params.start[2] +
            static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
        const std::size_t cell =
            (static_cast<std::size_t>(iz) * static_cast<std::size_t>(params.dims[1]) +
             static_cast<std::size_t>(iy)) *
                static_cast<std::size_t>(params.dims[0]) +
            static_cast<std::size_t>(ix);
        const Real kphHI_v = (params.iradtrans == 1 && fidx.kphHI >= 0)
                                 ? rc_load_field(bslab, fstride, fidx.kphHI, cell)
                                 : Real(0.0);
        const Real kphHeI_v = (params.iradtrans == 1 && params.irt_honly == 0 && fidx.kphHeI >= 0)
                                  ? rc_load_field(bslab, fstride, fidx.kphHeI, cell)
                                  : Real(0.0);
        const Real kphHeII_v = (params.iradtrans == 1 && params.irt_honly == 0 && fidx.kphHeII >= 0)
                                   ? rc_load_field(bslab, fstride, fidx.kphHeII, cell)
                                   : Real(0.0);
        const Real kdissH2I_v = (params.iradtrans == 1 && params.ispecies > 1 && fidx.kdissH2I >= 0)
                                    ? rc_load_field(bslab, fstride, fidx.kdissH2I, cell)
                                    : Real(0.0);
        StiffCellWorkItem st{};
        rc_load_cell_state(bslab, fstride, fidx, params, cell, ix, iy, iz, false, st);
        rc_advance_solve_rate_cell(tv, params, st, tgas_field[cell], kphHI_v, kphHeI_v, kphHeII_v,
                                   kdissH2I_v, 1, kMaxSubcycleIters);
        if (st.iter > kFastMaxIters)
          stiff_total += 1;
        st.de *= params.a3;
        st.HI *= params.a3;
        st.HII *= params.a3;
        st.HeI *= params.a3;
        st.HeII *= params.a3;
        st.HeIII *= params.a3;
        if (params.ispecies > 1) {
          st.HM *= params.a3;
          st.H2I *= params.a3;
          st.H2II *= params.a3;
        }
        if (params.ispecies > 2) {
          st.DI *= params.a3;
          st.DII *= params.a3;
          st.HDI *= params.a3;
        }
        rc_make_consistent_rate(params, st);
        rc_store_species_only(bslab, fstride, fidx, params, st);
      }
    }
    if (stiff_count_out != nullptr)
      *stiff_count_out = stiff_total;
    return SUCCESS;
  }

  const RateCoolDeviceArgs h_args{tv, params, fidx};
  RateCoolDeviceArgs *d_args = static_cast<RateCoolDeviceArgs *>(
      enzo::device_pool::alloc_device_slab(sizeof(RateCoolDeviceArgs)));
  enzo::device_pool::memcpy_h2d(d_args, &h_args, sizeof(RateCoolDeviceArgs), 0,
                                enzo::target::FieldGroupIndex::kCount);
  const std::size_t q_bytes = n_active * sizeof(StiffCellWorkItem);
  StiffCellWorkItem *d_queue =
      static_cast<StiffCellWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes));
  std::int32_t *d_stiff_cnt =
      static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
  const std::int32_t zero_i32 = 0;
  enzo::device_pool::memcpy_h2d(d_stiff_cnt, &zero_i32, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, tgas_field, d_args, d_queue, d_stiff_cnt)
#endif
  for (std::size_t aidx = 0; aidx < n_active; ++aidx) {
    const RateCoolTableView &dtv = d_args->tv;
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    const Eint ix = dp.start[0] + static_cast<Eint>(aidx % static_cast<std::size_t>(ax));
    const Eint iy = dp.start[1] + static_cast<Eint>((aidx / static_cast<std::size_t>(ax)) %
                                                    static_cast<std::size_t>(ay));
    const Eint iz =
        dp.start[2] +
        static_cast<Eint>(aidx / (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay)));
    const std::size_t cell = (static_cast<std::size_t>(iz) * static_cast<std::size_t>(dp.dims[1]) +
                              static_cast<std::size_t>(iy)) *
                                 static_cast<std::size_t>(dp.dims[0]) +
                             static_cast<std::size_t>(ix);
    const Real kphHI_v = (dp.iradtrans == 1 && df.kphHI >= 0)
                             ? rc_load_field(bslab, fstride, df.kphHI, cell)
                             : Real(0.0);
    const Real kphHeI_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeI >= 0)
                              ? rc_load_field(bslab, fstride, df.kphHeI, cell)
                              : Real(0.0);
    const Real kphHeII_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeII >= 0)
                               ? rc_load_field(bslab, fstride, df.kphHeII, cell)
                               : Real(0.0);
    const Real kdissH2I_v = (dp.iradtrans == 1 && dp.ispecies > 1 && df.kdissH2I >= 0)
                                ? rc_load_field(bslab, fstride, df.kdissH2I, cell)
                                : Real(0.0);
    StiffCellWorkItem st{};
    rc_load_cell_state(bslab, fstride, df, dp, cell, ix, iy, iz, false, st);
    const bool conv = rc_advance_solve_rate_cell(dtv, dp, st, tgas_field[cell], kphHI_v, kphHeI_v,
                                                 kphHeII_v, kdissH2I_v, 1, kFastMaxIters);
    if (conv) {
      st.de *= dp.a3;
      st.HI *= dp.a3;
      st.HII *= dp.a3;
      st.HeI *= dp.a3;
      st.HeII *= dp.a3;
      st.HeIII *= dp.a3;
      if (dp.ispecies > 1) {
        st.HM *= dp.a3;
        st.H2I *= dp.a3;
        st.H2II *= dp.a3;
      }
      if (dp.ispecies > 2) {
        st.DI *= dp.a3;
        st.DII *= dp.a3;
        st.HDI *= dp.a3;
      }
      rc_make_consistent_rate(dp, st);
      rc_store_species_only(bslab, fstride, df, dp, st);
    } else {
      std::int32_t slot = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
      {
        slot = d_stiff_cnt[0];
        d_stiff_cnt[0] += 1;
      }
      d_queue[slot] = st;
    }
  }

  std::int32_t n_stiff = 0;
  enzo::device_pool::memcpy_d2h(&n_stiff, d_stiff_cnt, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);
  if (stiff_count_out != nullptr)
    *stiff_count_out = static_cast<Eint>(n_stiff);

  if (n_stiff > 0) {
    const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(bslab, tgas_field, d_args, d_queue)
#endif
    for (std::size_t sidx = 0; sidx < ns; ++sidx) {
      const RateCoolTableView &dtv = d_args->tv;
      const RateCoolParams &dp = d_args->params;
      const RateCoolFieldIdx &df = d_args->fidx;
      StiffCellWorkItem &st = d_queue[sidx];
      const std::size_t cell = st.cell;
      const Real kphHI_v = (dp.iradtrans == 1 && df.kphHI >= 0)
                               ? rc_load_field(bslab, fstride, df.kphHI, cell)
                               : Real(0.0);
      const Real kphHeI_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeI >= 0)
                                ? rc_load_field(bslab, fstride, df.kphHeI, cell)
                                : Real(0.0);
      const Real kphHeII_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeII >= 0)
                                 ? rc_load_field(bslab, fstride, df.kphHeII, cell)
                                 : Real(0.0);
      const Real kdissH2I_v = (dp.iradtrans == 1 && dp.ispecies > 1 && df.kdissH2I >= 0)
                                  ? rc_load_field(bslab, fstride, df.kdissH2I, cell)
                                  : Real(0.0);
      rc_advance_solve_rate_cell(dtv, dp, st, tgas_field[cell], kphHI_v, kphHeI_v, kphHeII_v,
                                 kdissH2I_v, kFastMaxIters + 1, kMaxSubcycleIters);
      st.de *= dp.a3;
      st.HI *= dp.a3;
      st.HII *= dp.a3;
      st.HeI *= dp.a3;
      st.HeII *= dp.a3;
      st.HeIII *= dp.a3;
      if (dp.ispecies > 1) {
        st.HM *= dp.a3;
        st.H2I *= dp.a3;
        st.H2II *= dp.a3;
      }
      if (dp.ispecies > 2) {
        st.DI *= dp.a3;
        st.DII *= dp.a3;
        st.HDI *= dp.a3;
      }
      rc_make_consistent_rate(dp, st);
      rc_store_species_only(bslab, fstride, df, dp, st);
    }
  }

  enzo::device_pool::free_device_slab(d_stiff_cnt, sizeof(std::int32_t));
  enzo::device_pool::free_device_slab(d_queue, q_bytes);
  enzo::device_pool::free_device_slab(d_args, sizeof(RateCoolDeviceArgs));
  return SUCCESS;
}

RateCoolParams build_rate_cool_params(const Eint dims[3], const Eint start[3], const Eint end[3],
                                      Eint rank, Real dt, Real dx_code, Real aye, Real a_units,
                                      Real dens_units, Real len_units, Real temp_units,
                                      Real time_units, Eint ispecies, Eint imetal, Eint imcool,
                                      Eint idust, Eint idual, Eint imethod, Eint use_mhd,
                                      Eint add_rt, Eint rt_coupled, Eint rt_step, Real hi_shield,
                                      Real hei_shield, Real heii_shield, Eint cool_method) {
  RateCoolParams p{};
  for (Eint d = 0; d < 3; ++d) {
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
  p.igammah = PhotoelectricHeating;
  p.iradtype = RadiationFieldType;
  p.iradshield = RadiationData.RadiationShield;
  p.iradtrans = add_rt;
  p.iradcoupled = rt_coupled;
  p.iradstep = rt_step;
  p.irt_honly = RadiativeTransferHydrogenOnly;
  p.ih2optical = H2OpticalDepthApproximation;
  p.iciecool = CIECooling;
  p.ithreebody = ThreeBodyRate;
  p.icmbTfloor = CloudyCoolingData.CMBTemperatureFloor;
  p.iClHeat = CloudyCoolingData.IncludeCloudyHeating;
  p.cool_method = cool_method;
  p.nratec = (CoolData.NumberOfTemperatureBins > 0) ? CoolData.NumberOfTemperatureBins
                                                    : RateData.NumberOfTemperatureBins;
  p.ndratec = RateData.NumberOfDustTemperatureBins;
  p.n_xe = CoolData.NumberOfElectronFracBins;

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

  /* Compute all CGS unit ratios in double precision on host to avoid FP32 mh^2 underflow. */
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
    p.logtcmb = enzo::log(enzo::max(p.comp2, tiny_number));
    Eint tidx = static_cast<Eint>((p.logtcmb - p.logtem0) / p.dlogtem);
    if (tidx < 0)
      tidx = 0;
    if (tidx > p.nratec - 2)
      tidx = p.nratec - 2;
    p.tcmb_idx = tidx;
    p.dlogTcmb = (p.logtcmb - (p.logtem0 + static_cast<Real>(tidx) * p.dlogtem)) / p.dlogtem;
  }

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
  return p;
}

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
    const RateCoolParams &dp = d_args->params;
    const RateCoolFieldIdx &df = d_args->fidx;
    const Real d_raw = bslab[static_cast<std::size_t>(df.dens) * fstride + cell];
    const Real mag_e = rc_compute_mag_spec(bslab, fstride, df, dp.use_mhd, d_raw, cell);
    const Real e_val = bslab[static_cast<std::size_t>(df.te) * fstride + cell] - mag_e;
    const Real ge_val = (dp.idual == 1 && df.ge >= 0)
                            ? bslab[static_cast<std::size_t>(df.ge) * fstride + cell]
                            : Real(0.0);
    Real pres = dp.tiny_val;
    if (dp.imethod == static_cast<Eint>(Zeus_Hydro)) {
      pres = (dp.gamma - Real(1.0)) * d_raw * e_val;
    } else if (dp.idual == 1) {
      pres = (dp.gamma - Real(1.0)) * d_raw * ge_val;
    } else {
      const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
      pres = enzo::max((dp.gamma - Real(1.0)) * d_raw * (e_val - ke_spec), dp.tiny_val);
    }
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
        Real gamma2 = Real(2.5);
        if (nH2 / nd_h > Real(1.0e-3)) {
          const Real x = Real(6100.0) / temp_h2;
          if (x < Real(10.0)) {
            const Real ex = enzo::exp(x);
            const Real exm1 = ex - Real(1.0);
            gamma2 = Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
          }
        }
        const Real gamma_inv = Real(1.0) / (dp.gamma - Real(1.0));
        const Real gamma1 = Real(1.0) + (nH2 + nd_h) / (nH2 * gamma2 + nd_h * gamma_inv);
        pres *= (gamma1 - Real(1.0)) / (dp.gamma - Real(1.0));
        nd += rc_load_field(bslab, fstride, df.hm, cell) + nH2;
      }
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

struct RateCoolTileDesc {
  std::int32_t item_idx;
  std::size_t cell_start;
};

struct StiffBatchWorkItem {
  std::int32_t item_idx;
  StiffCellWorkItem st;
};

inline std::size_t rc_align128(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

}  // namespace

Eint run_solve_rate_cool_batch(const RateCoolBatchItem *items, std::size_t n_items,
                               bool on_device) {
  if (n_items == 0 || items == nullptr)
    return SUCCESS;

  if (!on_device || n_items == 1) {
    for (std::size_t i = 0; i < n_items; ++i) {
      if (run_solve_rate_cool(items[i].bslab, items[i].fstride, items[i].fidx, items[i].params,
                              on_device) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  const RateCoolTableView tv = get_table_view(true);

  /* Process in chunks capped at kMaxChunkActive active cells so the pooled
     stiff-cell queue stays bounded (~280 MB max) while batching hundreds of
     AMR grids into a single Regime-1 + Regime-2 GPU launch pair. */
  constexpr std::size_t kMaxChunkActive = 2097152;
  constexpr std::size_t kTile = 128;

  std::size_t start_item = 0;
  while (start_item < n_items) {
    std::size_t end_item = start_item;
    std::size_t chunk_active = 0;
    while (end_item < n_items) {
      const RateCoolParams &p = items[end_item].params;
      const Eint ax = p.end[0] - p.start[0] + 1;
      const Eint ay = p.end[1] - p.start[1] + 1;
      const Eint az = p.end[2] - p.start[2] + 1;
      const std::size_t na =
          (ax > 0 && ay > 0 && az > 0)
              ? (static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) *
                 static_cast<std::size_t>(az))
              : 0;
      if (end_item > start_item && chunk_active + na > kMaxChunkActive)
        break;
      chunk_active += na;
      end_item++;
    }

    const std::size_t chunk_n = end_item - start_item;
    if (chunk_active == 0) {
      start_item = end_item;
      continue;
    }

    std::vector<RateCoolTileDesc> h_tiles;
    h_tiles.reserve((chunk_active + kTile - 1) / kTile + chunk_n);
    for (std::size_t li = 0; li < chunk_n; ++li) {
      const RateCoolParams &p = items[start_item + li].params;
      const Eint ax = p.end[0] - p.start[0] + 1;
      const Eint ay = p.end[1] - p.start[1] + 1;
      const Eint az = p.end[2] - p.start[2] + 1;
      if (ax <= 0 || ay <= 0 || az <= 0)
        continue;
      const std::size_t na = static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) *
                             static_cast<std::size_t>(az);
      for (std::size_t cs = 0; cs < na; cs += kTile) {
        h_tiles.push_back({static_cast<std::int32_t>(li), cs});
      }
    }
    if (h_tiles.empty()) {
      start_item = end_item;
      continue;
    }

    const std::size_t ntiles = h_tiles.size();
    const std::size_t tv_bytes = sizeof(RateCoolTableView);
    const std::size_t items_bytes = chunk_n * sizeof(RateCoolBatchItem);
    const std::size_t tiles_bytes = ntiles * sizeof(RateCoolTileDesc);
    const std::size_t cnt_bytes = sizeof(std::int32_t);

    const std::size_t off_tv = 0;
    const std::size_t off_items = rc_align128(tv_bytes);
    const std::size_t off_tiles = rc_align128(off_items + items_bytes);
    const std::size_t off_cnt = rc_align128(off_tiles + tiles_bytes);
    const std::size_t meta_bytes = rc_align128(off_cnt + cnt_bytes);

    enzo::device_pool::ScopedStagingBuffer meta_stage(meta_bytes);
    std::memset(meta_stage.host() + off_cnt, 0, cnt_bytes);
    std::memcpy(meta_stage.host() + off_tv, &tv, tv_bytes);
    std::memcpy(meta_stage.host() + off_items, items + start_item, items_bytes);
    std::memcpy(meta_stage.host() + off_tiles, h_tiles.data(), tiles_bytes);
    meta_stage.upload(meta_bytes, 0, enzo::target::FieldGroupIndex::kCount);

    std::uint8_t *d_meta = meta_stage.device();
    const RateCoolTableView *d_tv = reinterpret_cast<const RateCoolTableView *>(d_meta + off_tv);
    const RateCoolBatchItem *d_items =
        reinterpret_cast<const RateCoolBatchItem *>(d_meta + off_items);
    const RateCoolTileDesc *d_tiles =
        reinterpret_cast<const RateCoolTileDesc *>(d_meta + off_tiles);
    std::int32_t *d_stiff_cnt = reinterpret_cast<std::int32_t *>(d_meta + off_cnt);

    const std::size_t q_bytes = chunk_active * sizeof(StiffBatchWorkItem);
    StiffBatchWorkItem *d_queue =
        static_cast<StiffBatchWorkItem *>(enzo::device_pool::alloc_device_slab(q_bytes));

    const std::uint32_t total_threads = static_cast<std::uint32_t>(ntiles * kTile);

    /* Regime 1: up to kFastMaxIters = 16 subcycles over all tiled active cells */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_tv, d_items, d_tiles, d_queue, d_stiff_cnt)
#endif
    for (std::uint32_t wi = 0; wi < total_threads; ++wi) {
      const std::uint32_t bid = wi / static_cast<std::uint32_t>(kTile);
      const std::uint32_t tid = wi - bid * static_cast<std::uint32_t>(kTile);
      const RateCoolTileDesc tile = d_tiles[bid];
      const std::int32_t li = tile.item_idx;
      const RateCoolBatchItem &it = d_items[li];
      const RateCoolParams &dp = it.params;
      const Eint ax = dp.end[0] - dp.start[0] + 1;
      const Eint ay = dp.end[1] - dp.start[1] + 1;
      const Eint az = dp.end[2] - dp.start[2] + 1;
      const std::uint32_t n_active =
          static_cast<std::uint32_t>(ax) * static_cast<std::uint32_t>(ay) *
          static_cast<std::uint32_t>(az);
      const std::uint32_t aidx = static_cast<std::uint32_t>(tile.cell_start) + tid;
      if (aidx >= n_active)
        continue;

      const RateCoolTableView &dtv = *d_tv;
      const RateCoolFieldIdx &df = it.fidx;
      Real *bslab = it.bslab;
      const std::size_t fstride = it.fstride;

      const std::uint32_t uax = static_cast<std::uint32_t>(ax);
      const std::uint32_t uay = static_cast<std::uint32_t>(ay);
      const std::uint32_t uix = aidx % uax;
      const std::uint32_t rem_y = aidx / uax;
      const std::uint32_t uiy = rem_y % uay;
      const std::uint32_t uiz = rem_y / uay;
      const Eint ix = dp.start[0] + static_cast<Eint>(uix);
      const Eint iy = dp.start[1] + static_cast<Eint>(uiy);
      const Eint iz = dp.start[2] + static_cast<Eint>(uiz);
      const std::size_t cell = (static_cast<std::size_t>(iz) * static_cast<std::size_t>(dp.dims[1]) +
                                static_cast<std::size_t>(iy)) *
                                   static_cast<std::size_t>(dp.dims[0]) +
                               static_cast<std::size_t>(ix);

      const Real kphHI_v = (dp.iradtrans == 1 && df.kphHI >= 0)
                               ? rc_load_field(bslab, fstride, df.kphHI, cell)
                               : Real(0.0);
      if (dp.iradtrans == 1 && dp.iradcoupled == 1) {
        if (dp.iradstep == 1 && !(kphHI_v > Real(0.0)))
          continue;
        if (dp.iradstep == 0 && (kphHI_v > Real(0.0)))
          continue;
      }
      const Real kphHeI_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeI >= 0)
                                ? rc_load_field(bslab, fstride, df.kphHeI, cell)
                                : Real(0.0);
      const Real kphHeII_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeII >= 0)
                                 ? rc_load_field(bslab, fstride, df.kphHeII, cell)
                                 : Real(0.0);
      const Real kdissH2I_v = (dp.iradtrans == 1 && dp.ispecies > 1 && df.kdissH2I >= 0)
                                  ? rc_load_field(bslab, fstride, df.kdissH2I, cell)
                                  : Real(0.0);
      const Real photogamma_raw = (dp.iradtrans == 1 && df.photogamma >= 0)
                                      ? rc_load_field(bslab, fstride, df.photogamma, cell)
                                      : Real(0.0);
      const Real hi_0 = (dp.iradtrans == 1 && dp.ispecies >= 1)
                            ? (rc_load_field(bslab, fstride, df.hi, cell) * dp.inv_a3)
                            : Real(0.0);
      const Real hei_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                             ? (rc_load_field(bslab, fstride, df.hei, cell) * dp.inv_a3)
                             : Real(0.0);
      const Real heii_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                              ? (rc_load_field(bslab, fstride, df.heii, cell) * dp.inv_a3)
                              : Real(0.0);
      const RTPhotoHeatSplit rt_heat = rc_split_rt_photoheating(
          dp, photogamma_raw, hi_0, kphHI_v, hei_0, kphHeI_v, heii_0, kphHeII_v);

      StiffCellWorkItem st{};
      rc_load_cell_state(bslab, fstride, df, dp, cell, ix, iy, iz, true, st);
      const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
      const Real *d_arr = bslab + static_cast<std::size_t>(df.dens) * fstride;
      const Real divrho = (dp.ispecies > 1 && (dp.iradshield == 2 || dp.iradshield == 3))
                              ? rc_sobolev_divrho(d_arr, dp, ix, iy, iz, st.d)
                              : dp.tiny_val;

      const bool conv = rc_advance_rate_cool_cell(
          dtv, dp, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v, rt_heat.photogamma_hi,
          rt_heat.edot_he, divrho, 1, kFastMaxIters);
      if (conv) {
        rc_make_consistent(dp, st);
        rc_store_rate_cool_state(bslab, fstride, df, dp, st);
      } else {
        std::int32_t slot = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
        {
          slot = d_stiff_cnt[0];
          d_stiff_cnt[0] += 1;
        }
        d_queue[slot].item_idx = li;
        d_queue[slot].st = st;
      }
    }

    meta_stage.download_slice(off_cnt, cnt_bytes, 0, enzo::target::FieldGroupIndex::kCount);
    const std::int32_t n_stiff =
        *reinterpret_cast<const std::int32_t *>(meta_stage.host() + off_cnt);

    /* Regime 2: compacted pure-SPMD over ONLY stiff cells across all batched grids */
    if (n_stiff > 0) {
      const std::size_t ns = static_cast<std::size_t>(n_stiff);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_tv, d_items, d_queue)
#endif
      for (std::size_t sidx = 0; sidx < ns; ++sidx) {
        const RateCoolTableView &dtv = *d_tv;
        const std::int32_t li = d_queue[sidx].item_idx;
        const RateCoolBatchItem &it = d_items[li];
        const RateCoolParams &dp = it.params;
        const RateCoolFieldIdx &df = it.fidx;
        Real *bslab = it.bslab;
        const std::size_t fstride = it.fstride;
        StiffCellWorkItem st = d_queue[sidx].st;
        const std::size_t cell = st.cell;

        const Real kphHI_v = (dp.iradtrans == 1 && df.kphHI >= 0)
                                 ? rc_load_field(bslab, fstride, df.kphHI, cell)
                                 : Real(0.0);
        const Real kphHeI_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeI >= 0)
                                  ? rc_load_field(bslab, fstride, df.kphHeI, cell)
                                  : Real(0.0);
        const Real kphHeII_v = (dp.iradtrans == 1 && dp.irt_honly == 0 && df.kphHeII >= 0)
                                   ? rc_load_field(bslab, fstride, df.kphHeII, cell)
                                   : Real(0.0);
        const Real kdissH2I_v = (dp.iradtrans == 1 && dp.ispecies > 1 && df.kdissH2I >= 0)
                                    ? rc_load_field(bslab, fstride, df.kdissH2I, cell)
                                    : Real(0.0);
        const Real photogamma_raw = (dp.iradtrans == 1 && df.photogamma >= 0)
                                        ? rc_load_field(bslab, fstride, df.photogamma, cell)
                                        : Real(0.0);
        const Real hi_0 = (dp.iradtrans == 1 && dp.ispecies >= 1)
                              ? (rc_load_field(bslab, fstride, df.hi, cell) * dp.inv_a3)
                              : Real(0.0);
        const Real hei_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                               ? (rc_load_field(bslab, fstride, df.hei, cell) * dp.inv_a3)
                               : Real(0.0);
        const Real heii_0 = (dp.iradtrans == 1 && dp.irt_honly == 0 && dp.ispecies >= 1)
                                ? (rc_load_field(bslab, fstride, df.heii, cell) * dp.inv_a3)
                                : Real(0.0);
        const RTPhotoHeatSplit rt_heat = rc_split_rt_photoheating(
            dp, photogamma_raw, hi_0, kphHI_v, hei_0, kphHeI_v, heii_0, kphHeII_v);
        const Real ke_spec = rc_compute_ke_spec(bslab, fstride, df, dp.rank, cell);
        const Real *d_arr = bslab + static_cast<std::size_t>(df.dens) * fstride;
        const Real divrho = (dp.ispecies > 1 && (dp.iradshield == 2 || dp.iradshield == 3))
                                ? rc_sobolev_divrho(d_arr, dp, st.ix, st.iy, st.iz, st.d)
                                : dp.tiny_val;
        rc_advance_rate_cool_cell(dtv, dp, st, ke_spec, kphHI_v, kphHeI_v, kphHeII_v, kdissH2I_v,
                                  rt_heat.photogamma_hi, rt_heat.edot_he, divrho, kFastMaxIters + 1,
                                  kMaxSubcycleIters);
        rc_make_consistent(dp, st);
        rc_store_rate_cool_state(bslab, fstride, df, dp, st);
      }
    }

    enzo::device_pool::free_device_slab(d_queue, q_bytes);
    start_item = end_item;
  }

  return SUCCESS;
}

}  // namespace enzo::cooling
