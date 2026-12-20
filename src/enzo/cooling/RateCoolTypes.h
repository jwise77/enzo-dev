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

#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::cooling {

ENZO_BEGIN_DECLARE_TARGET
constexpr Eint kFastMaxIters = 16;
constexpr Eint kMaxSubcycleIters = 10000;
ENZO_END_DECLARE_TARGET

struct RateCoolTableView {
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
  Eint cl_dim[5] = {1, 1, 1, 1, 1};
  Real cl_dpar[5] = {Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0)};
  Eint cl_rank = 0;
  Eint cl_data_size = 0;
};

struct RateCoolFieldIdx {
  Eint dens = -1;
  Eint te = -1;
  Eint ge = -1;
  Eint vel1 = -1;
  Eint vel2 = -1;
  Eint vel3 = -1;
  Eint b1 = -1;
  Eint b2 = -1;
  Eint b3 = -1;
  Eint de = -1;
  Eint hi = -1;
  Eint hii = -1;
  Eint hei = -1;
  Eint heii = -1;
  Eint heiii = -1;
  Eint hm = -1;
  Eint h2i = -1;
  Eint h2ii = -1;
  Eint di = -1;
  Eint dii = -1;
  Eint hdi = -1;
  Eint metal = -1;
  Eint sn_colour = -1;
  Eint kphHI = -1;
  Eint kphHeI = -1;
  Eint kphHeII = -1;
  Eint kdissH2I = -1;
  Eint photogamma = -1;
};

struct RateCoolParams {
  /* Grid geometry */
  Eint dims[3] = {1, 1, 1};
  Eint start[3] = {0, 0, 0};
  Eint end[3] = {0, 0, 0};
  Eint rank = 3;

  /* Solver mode flags */
  Eint ispecies = 0;
  Eint imetal = 0;
  Eint imcool = 0;
  Eint idust = 0;
  Eint idual = 0;
  Eint imethod = 0;
  Eint use_mhd = 0;
  Eint ih2co = 1;
  Eint ipiht = 1;
  Eint igammah = 0;
  Eint iradtype = 0;
  Eint iradshield = 0;
  Eint iradtrans = 0;
  Eint iradcoupled = 0;
  Eint iradstep = 0;
  Eint irt_honly = 0;
  Eint ih2optical = 1;
  Eint iciecool = 0;
  Eint ithreebody = 0;
  Eint icmbTfloor = 0;
  Eint iClHeat = 0;
  Eint cool_method = 1;
  Eint nratec = 0;
  Eint ndratec = 0;
  Eint n_xe = 0;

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
  Eint tcmb_idx = 0;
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
};

/* Host-side API implemented in src/enzo/cooling/RateCoolDeviceTables.C */
bool ForceLegacyFortranCooling() noexcept;
void SetForceLegacyFortranCooling(bool force) noexcept;

void free_device_tables() noexcept;
std::uint64_t table_upload_count() noexcept;

RateCoolTableView get_table_view(bool for_device);

RateCoolParams build_rate_cool_params(const Eint dims[3], const Eint start[3], const Eint end[3],
                                      Eint rank, Real dt, Real dx_code, Real aye, Real a_units,
                                      Real dens_units, Real len_units, Real temp_units,
                                      Real time_units, Eint ispecies, Eint imetal, Eint imcool,
                                      Eint idust, Eint idual, Eint imethod, Eint use_mhd,
                                      Eint add_rt, Eint rt_coupled, Eint rt_step, Real hi_shield,
                                      Real hei_shield, Real heii_shield, Eint cool_method);

Eint run_solve_rate_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx,
                         RateCoolParams params, bool on_device, Eint *stiff_count_out = nullptr);

struct RateCoolBatchItem {
  Real *bslab = nullptr;
  std::size_t fstride = 0;
  RateCoolFieldIdx fidx{};
  RateCoolParams params{};
};

Eint run_solve_rate_cool_batch(const RateCoolBatchItem *items, std::size_t n_items, bool on_device);
Eint run_multi_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                    bool on_device, Eint *stiff_count_out = nullptr);
Eint run_solve_cool(Real *bslab, std::size_t fstride, RateCoolFieldIdx fidx, RateCoolParams params,
                    bool on_device, Eint *stiff_count_out = nullptr);
Eint run_solve_rate(Real *bslab, std::size_t fstride, const Real *tgas_field, RateCoolFieldIdx fidx,
                    RateCoolParams params, bool on_device, Eint *stiff_count_out = nullptr);
void run_compute_temperature_device(const Real *bslab, std::size_t fstride, Real *d_tgas,
                                    RateCoolFieldIdx fidx, RateCoolParams params);

}  // namespace enzo::cooling

#endif  // ENZO_RATE_COOL_TYPES_H_
