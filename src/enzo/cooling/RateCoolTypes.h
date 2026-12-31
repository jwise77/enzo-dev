/***********************************************************************
/
/  LIGHTWEIGHT RATE & COOLING POD TYPES & HOST API DECLARATIONS
/
/  PURPOSE: Avoid pulling the full 1,800+ line RateCoolKernels.h device
/           kernel header into host dispatchers that only construct
/           RateCoolFieldIdx / RateCoolParams / RateCoolBatchItem and
/           call run_*() entrypoints.
/
************************************************************************/

#ifndef ENZO_RATE_COOL_TYPES_H_
#define ENZO_RATE_COOL_TYPES_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "cooling/CoupledDust.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#endif

namespace enzo::cooling {

ENZO_BEGIN_DECLARE_TARGET
constexpr int kFastMaxIters = 16;
constexpr int kMaxSubcycleIters = 10000;
constexpr int kPackedCool9SpStride = 18;
constexpr int kPackedChem9SpStride = 32;

enum ChemistrySolverMode : int {
  kChemSolverBDF = 0,
  kChemSolverHybrid = 1,
  kChemSolverRosenbrock = 2,
};
ENZO_END_DECLARE_TARGET

struct RateCoolTableView {
  /* Host-only packed AoS 9-species rate tables (nullptr on device). */
  const Real *packed_cool_9sp = nullptr;
  const Real *packed_chem_9sp = nullptr;
  int packed_nratec = 0;
  /* 6-species rates (nratec) */
  const Real *k1 = nullptr;
  const Real *k2 = nullptr;
  const Real *k3 = nullptr;
  const Real *k4 = nullptr;
  const Real *k5 = nullptr;
  const Real *k6 = nullptr;
  /* 9-species rates (nratec) */
  const Real *k7 = nullptr;
  const Real *k8 = nullptr;
  const Real *k9 = nullptr;
  const Real *k10 = nullptr;
  const Real *k11 = nullptr;
  const Real *k12 = nullptr;
  const Real *k13 = nullptr;
  const Real *k14 = nullptr;
  const Real *k15 = nullptr;
  const Real *k16 = nullptr;
  const Real *k17 = nullptr;
  const Real *k18 = nullptr;
  const Real *k19 = nullptr;
  const Real *k22 = nullptr;
  const Real *k13dd = nullptr; /* (nratec, 7) column-major */
  const Real *ncrn = nullptr;
  const Real *ncrd1 = nullptr;
  const Real *ncrd2 = nullptr;
  /* 12-species rates (nratec) */
  const Real *k50 = nullptr;
  const Real *k51 = nullptr;
  const Real *k52 = nullptr;
  const Real *k53 = nullptr;
  const Real *k54 = nullptr;
  const Real *k55 = nullptr;
  const Real *k56 = nullptr;
  /* H2 on dust (nratec, ndratec) column-major */
  const Real *h2dust = nullptr;
  /* 6-species cooling tables (nratec) */
  const Real *ceHI = nullptr;
  const Real *ceHeI = nullptr;
  const Real *ceHeII = nullptr;
  const Real *ciHI = nullptr;
  const Real *ciHeI = nullptr;
  const Real *ciHeIS = nullptr;
  const Real *ciHeII = nullptr;
  const Real *reHII = nullptr;
  const Real *reHeII1 = nullptr;
  const Real *reHeII2 = nullptr;
  const Real *reHeIII = nullptr;
  const Real *brem = nullptr;
  /* H2 / CIE / HD / Dust cooling tables (nratec) */
  const Real *gaHI = nullptr;
  const Real *gaH2 = nullptr;
  const Real *gaHe = nullptr;
  const Real *gaHp = nullptr;
  const Real *gael = nullptr;
  const Real *gphdl = nullptr;
  const Real *cieco = nullptr;
  const Real *hdlte = nullptr;
  const Real *hdlow = nullptr;
  const Real *gasgr = nullptr;
  /* Equilibrium cooling table (nratec) */
  const Real *eq_cool = nullptr;
  /* JHW 2D metal cooling table (nratec, n_xe) column-major */
  const Real *metals = nullptr;
  /* Cloudy N-D tables */
  const Real *cl_par[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
  const Real *cl_cooling = nullptr;
  const Real *cl_heating = nullptr;
  int cl_dim[5] = {1, 1, 1, 1, 1};
  Real cl_dpar[5] = {Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0)};
  int cl_rank = 0;
  int cl_data_size = 0;
};

struct RateCoolFieldIdx {
  int dens = -1;
  int te = -1;
  int ge = -1;
  int vel1 = -1;
  int vel2 = -1;
  int vel3 = -1;
  int b1 = -1;
  int b2 = -1;
  int b3 = -1;
  int de = -1;
  int hi = -1;
  int hii = -1;
  int hei = -1;
  int heii = -1;
  int heiii = -1;
  int hm = -1;
  int h2i = -1;
  int h2ii = -1;
  int di = -1;
  int dii = -1;
  int hdi = -1;
  int metal = -1;
  int sn_colour = -1;
  int kphHI = -1;
  int kphHeI = -1;
  int kphHeII = -1;
  int kdissH2I = -1;
  int photogamma = -1;
  int pe_heating = -1;
  int fuv_rate = -1;
  /* Coupled two-size ISM dust & element reservoirs (-1 when absent) */
  int dust_c_s = -1;
  int dust_c_l = -1;
  int dust_mgsil_s = -1;
  int dust_mgsil_l = -1;
  int dust_fesil_s = -1;
  int dust_fesil_l = -1;
  int elem_c = -1;
  int elem_o = -1;
  int elem_mg = -1;
  int elem_si = -1;
  int elem_fe = -1;
  /* Extra primary element fields summed only for implicit-Si fallback (elem_si < 0) */
  int extra_metal_count = 0;
  int extra_metal_idx[16] = {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1};
};

struct RateCoolParams {
  /* Grid geometry */
  int dims[3] = {1, 1, 1};
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int rank = 3;

  /* Solver mode flags */
  int ispecies = 0;
  int imetal = 0;
  int imcool = 0;
  int idust = 0;
  int idual = 0;
  int imethod = 0;
  int use_mhd = 0;
  int ih2co = 1;
  int ipiht = 1;
  int igammah = 0;
  int iradtype = 0;
  int iradshield = 0;
  int iradtrans = 0;
  int iradcoupled = 0;
  int iradstep = 0;
  int irt_honly = 0;
  int ih2optical = 1;
  int ih2limiter = 0;
  int iciecool = 0;
  int ithreebody = 0;
  int icmbTfloor = 0;
  int iClHeat = 0;
  int cool_method = 1;
  int nratec = 0;
  int ndratec = 0;
  int n_xe = 0;

  /* Rosenbrock-23 stiff chemistry solver settings */
  int chem_solver = kChemSolverBDF;
  int rosenbrock_switch_iters = kFastMaxIters;
  int rosenbrock_max_subcycles = 1000;
  Real rosenbrock_rtol = Real(1.0e-3);
  Real rosenbrock_atol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-10);

  /* Precomputed host double-precision unit conversions (prevents FP32 underflow) */
  Real dt = Real(0.0);
  Real gamma = Real(5.0 / 3.0);
  Real fh = Real(0.76);
  Real dtoh = Real(2.0e-5);
  Real z_solar = Real(0.02041);
  Real utem = Real(1.0);
  Real mu = Real(0.6);
  Real temstart = Real(1.0);
  Real temend = Real(1.0e8);
  Real dtemstart = Real(1.0);
  Real dtemend = Real(1.5e3);
  Real logtem0 = Real(0.0);
  Real logtem9 = Real(18.42068);
  Real dlogtem = Real(0.03);
  Real d_logtem0 = Real(0.0);
  Real d_logtem9 = Real(7.31322);
  Real d_dlogtem = Real(0.03);
  Real logxe0 = Real(-13.8155);
  Real logxe1 = Real(0.0);
  Real dlogxea = Real(0.1);
  Real logtcmb = Real(1.0);
  int tcmb_idx = 0;
  Real dlogTcmb = Real(0.0);
  Real aye = Real(1.0);
  Real inv_a3 = Real(1.0);
  Real a3 = Real(1.0);
  Real zr = Real(0.0);
  Real dom = Real(1.0);
  Real dom_inv = Real(1.0);
  Real coolunit = Real(1.0);
  Real chunit = Real(0.0);
  Real rtunits = Real(0.0);
  Real comp1 = Real(1.0e-35);
  Real comp2 = Real(2.73);
  Real gasgr_tdust_fac = Real(0.0);
  Real dx_cgs = Real(1.0);
  Real xbase1 = Real(1.0);
  Real k24_sec_fac = Real(0.0);
  Real k26_sec_fac = Real(0.0);
  Real koyama_fac = Real(0.0);
  Real koyama_scale = Real(0.0);
  Real clEleFra = Real(0.0);
  Real tiny_val = Real(1.0e-20);
  Real tolerance = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-10);

  /* Dynamic radiation/UV scalars */
  Real k24 = Real(0.0);
  Real k25 = Real(0.0);
  Real k26 = Real(0.0);
  Real k27 = Real(0.0);
  Real k28 = Real(0.0);
  Real k29 = Real(0.0);
  Real k30 = Real(0.0);
  Real k31 = Real(0.0);
  Real piHI = Real(0.0);
  Real piHeI = Real(0.0);
  Real piHeII = Real(0.0);
  Real gammah = Real(0.0);
  Real comp_xray = Real(0.0);
  Real temp_xray = Real(0.0);
  Real avgsighp = Real(0.0);
  Real avgsighep = Real(0.0);
  Real avgsighe2p = Real(0.0);

  /* Coupled two-size ISM dust configuration & precomputed CGS unit factors */
  enzo::dust::CoupledDustParams dust_params{};
  enzo::dust::CoupledDustDerived dust_derived{};
  double inv_pe_conv_a3 = 0.0;
  double fuv_flux_to_g0 = 0.0;
  Real dens_units_cgs = Real(1.0);
  Real time_units_s = Real(1.0);
  Real dx_proper_cgs = Real(0.0);
  Real box_proper_cgs = Real(1.0);
  Real dust_g0_bg = Real(0.0);
  Real fuv_temp_cutoff = Real(0.0);
  int dust_ot_fuv_shield = 0;
};

struct RateCoolBatchItem {
  Real *bslab = nullptr;
  std::size_t fstride = 0;
  RateCoolFieldIdx fidx{};
  RateCoolParams params{};
};

struct RcActiveCell {
  std::int32_t item_idx = 0;
  std::int32_t aidx = 0;
};

// Fixed-address device binding for topology-independent host-free cooling graph replay.
struct CloudyGridCache;
struct StiffBatchWorkItem;
struct HfCoolBind {
  const RateCoolTableView *d_tv = nullptr;
  const RateCoolBatchItem *d_items = nullptr;
  const CloudyGridCache *d_gc = nullptr;
  const std::int32_t *d_toffs = nullptr;
  StiffBatchWorkItem *d_queue = nullptr;
  std::int32_t *d_stiff_cnt = nullptr;
  std::int32_t n_items = 0;
  std::int32_t ntiles = 0;
};

#if !defined(ENZO_GPU_GRAPH_DEVICE)
/* Host-side API implemented in src/enzo/cooling/RateCoolDeviceTables.C */
bool ForceLegacyFortranCooling() noexcept;
void SetForceLegacyFortranCooling(bool force) noexcept;

void free_device_tables() noexcept;
std::uint64_t table_upload_count() noexcept;

void populate_coupled_dust_field_idx(const int *field_types, int nbf,
                                     RateCoolFieldIdx &fidx) noexcept;

// Copies all coupled-dust, FUV, element-density, and extra-metal slot indices from src to dst.
inline void copy_coupled_dust_field_idx(const RateCoolFieldIdx &src,
                                        RateCoolFieldIdx &dst) noexcept {
  dst.fuv_rate = src.fuv_rate;
  dst.dust_c_s = src.dust_c_s;
  dst.dust_c_l = src.dust_c_l;
  dst.dust_mgsil_s = src.dust_mgsil_s;
  dst.dust_mgsil_l = src.dust_mgsil_l;
  dst.dust_fesil_s = src.dust_fesil_s;
  dst.dust_fesil_l = src.dust_fesil_l;
  dst.elem_c = src.elem_c;
  dst.elem_o = src.elem_o;
  dst.elem_mg = src.elem_mg;
  dst.elem_si = src.elem_si;
  dst.elem_fe = src.elem_fe;
  dst.extra_metal_count = src.extra_metal_count;
  for (int em = 0; em < src.extra_metal_count; ++em) {
    dst.extra_metal_idx[em] = src.extra_metal_idx[em];
  }
}

RateCoolTableView get_table_view(bool for_device);

RateCoolParams build_rate_cool_params(const int dims[3], const int start[3], const int end[3],
                                      int rank, Real dt, Real dx_code, Real aye, Real a_units,
                                      Real dens_units, Real len_units, Real temp_units,
                                      Real time_units, int ispecies, int imetal, int imcool,
                                      int idust, int idual, int imethod, int use_mhd, int add_rt,
                                      int rt_coupled, int rt_step, Real hi_shield, Real hei_shield,
                                      Real heii_shield, int cool_method);

int run_solve_rate_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx,
                        RateCoolParams params, bool on_device, int *stiff_count_out = nullptr);

int run_solve_rate_cool_batch(const RateCoolBatchItem *items, std::size_t n_items, bool on_device,
                              std::uint32_t *warp_substeps_out = nullptr);
int run_multi_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                   bool on_device, int *stiff_count_out = nullptr);
int run_cool_multi_time(const Real *bslab, std::size_t fstride, Real *cooling_time_host,
                        RateCoolFieldIdx fidx, RateCoolParams params, int cool_only,
                        bool on_device);
int run_solve_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                   bool on_device, int *stiff_count_out = nullptr);
int run_solve_rate(Real *bslab, std::size_t fstride, const Real *tgas_field, RateCoolFieldIdx fidx,
                   RateCoolParams params, bool on_device, int *stiff_count_out = nullptr);
void run_compute_temperature_device(const Real *bslab, std::size_t fstride, Real *d_tgas,
                                    RateCoolFieldIdx fidx, RateCoolParams params);
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo::cooling

#endif  // ENZO_RATE_COOL_TYPES_H_
