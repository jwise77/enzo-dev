/***********************************************************************
/
/  GRID CLASS (ADD THE COMOVING EXPANSION TERMS TO VELOCITY AND ENERGY)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE: 
/
************************************************************************/

#include <stdio.h>
#include <cstring>
#include <vector>
#include "performance.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "Hierarchy.h"

#define USE_FORTRAN
#include "EnzoScratchPool.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(expand_terms)(int *rank, int *isize, int *idual, Real *coef,
                                           int *imethod, Real *gamma, Real *p, Real *d, Real *e,
                                           Real *ge, Real *u, Real *v, Real *w, Real *dold,
                                           Real *eold, Real *geold, Real *uold, Real *vold,
                                           Real *wold, int *icr, Real *ecr, Real *ecrold);

namespace {

struct ComovingGridDesc {
  Real *d_b;
  const Real *d_ob;
  std::size_t fs;
  std::size_t ofs;
  int ncells;
  Real coef;
  Real efac;
  Real vfac;
  Real crfac;
  int rank;
  int dens, te, ge, v1, v2, v3, cr;
  int b1, b2, b3;
  int de, hi, hii, hei, heii, heiii, h2i, h2ii;
};

ENZO_BEGIN_DECLARE_TARGET

inline Real comoving_midpoint_field(const Real *d_b, const Real *d_ob, std::size_t fs,
                                    std::size_t ofs, std::size_t idx, int field, Real c_new,
                                    Real c_old) noexcept {
  const Real v_new = d_b[static_cast<std::size_t>(field) * fs + idx];
  return c_new * v_new + ((d_ob != nullptr)
                              ? c_old * d_ob[static_cast<std::size_t>(field) * ofs + idx]
                              : Real(0.0));
}

inline void apply_comoving_expansion_update(Real *e_arr, Real *ge_arr, Real *cr_arr, Real *u_arr,
                                            Real *v_arr, Real *w_arr, std::size_t idx, Real d_now,
                                            Real d_old, Real p_mid, Real coef, Real efac, Real vfac,
                                            Real crfac, Real gterm, bool need_p, int idual_l,
                                            int imethod_l, int icr_l) noexcept {
  if (idual_l == 1) {
    ge_arr[idx] *= efac;
  }
  if (icr_l > 0) {
    cr_arr[idx] *= crfac;
  }
  if (imethod_l == static_cast<int>(Zeus_Hydro)) {
    if (icr_l > 0) {
      e_arr[idx] *= efac;
    } else {
      const Real e_cur = e_arr[idx];
      e_arr[idx] = enzo::max(e_cur - coef * Real(6.0) * p_mid / (d_now + d_old), Real(0.5) * e_cur);
    }
  } else {
    Real e_cur = e_arr[idx] * efac;
    if (need_p) {
      e_cur = enzo::max(e_cur - coef * gterm * p_mid / d_now, Real(0.5) * e_cur);
    }
    e_arr[idx] = e_cur;
  }
  u_arr[idx] *= vfac;
  if (v_arr != nullptr) {
    v_arr[idx] *= vfac;
  }
  if (w_arr != nullptr) {
    w_arr[idx] *= vfac;
  }
}

inline void apply_comoving_expansion_cell(const ComovingGridDesc &gd, std::size_t idx,
                                          const enzo::eos::EOSParams &ep, Real gterm, bool need_p,
                                          int idual_l, int imethod_l, int icr_l) noexcept {
  Real *d_b = gd.d_b;
  const Real *d_ob = gd.d_ob;
  const std::size_t fs = gd.fs;
  const std::size_t ofs = gd.ofs;

  Real *d_arr = d_b + static_cast<std::size_t>(gd.dens) * fs;
  Real *e_arr = d_b + static_cast<std::size_t>(gd.te) * fs;
  Real *u_arr = d_b + static_cast<std::size_t>(gd.v1) * fs;
  Real *v_arr = (gd.rank > 1) ? (d_b + static_cast<std::size_t>(gd.v2) * fs) : nullptr;
  Real *w_arr = (gd.rank > 2) ? (d_b + static_cast<std::size_t>(gd.v3) * fs) : nullptr;
  Real *ge_arr = (idual_l == 1) ? (d_b + static_cast<std::size_t>(gd.ge) * fs) : nullptr;
  Real *cr_arr = (icr_l > 0) ? (d_b + static_cast<std::size_t>(gd.cr) * fs) : nullptr;

  const Real d_now = d_arr[idx];
  const Real d_old =
      (d_ob != nullptr) ? d_ob[static_cast<std::size_t>(gd.dens) * ofs + idx] : d_now;
  Real p_mid = Real(0.0);
  if (need_p) {
    const Real c_new = (d_ob != nullptr) ? Real(0.5) : Real(1.0);
    const Real c_old = (d_ob != nullptr) ? Real(0.5) : Real(0.0);
    const Real rho_m = c_new * d_now + c_old * d_old;
    const Real te_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.te, c_new, c_old);
    const Real ge_m = (idual_l == 1)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.ge, c_new, c_old)
                          : Real(0.0);
    const Real vx_m = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v1, c_new, c_old);
    const Real vy_m = (gd.rank > 1)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v2, c_new, c_old)
                          : Real(0.0);
    const Real vz_m = (gd.rank > 2)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.v3, c_new, c_old)
                          : Real(0.0);
    const Real cr_m = (icr_l > 0)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.cr, c_new, c_old)
                          : Real(0.0);
    Real nd = Real(0.0);
    Real nh2 = Real(0.0);
    if (ep.multi_species > 1 && gd.de >= 0 && gd.hi >= 0 && gd.hii >= 0 && gd.hei >= 0 &&
        gd.heii >= 0 && gd.heiii >= 0 && gd.h2i >= 0 && gd.h2ii >= 0) {
      const Real hei = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hei, c_new, c_old);
      const Real heii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heii, c_new, c_old);
      const Real heiii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.heiii, c_new, c_old);
      const Real hi = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hi, c_new, c_old);
      const Real hii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.hii, c_new, c_old);
      const Real de = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.de, c_new, c_old);
      const Real h2i = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2i, c_new, c_old);
      const Real h2ii = comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.h2ii, c_new, c_old);
      nd = Real(0.25) * (hei + heii + heiii) + hi + hii + de;
      nh2 = Real(0.5) * (h2i + h2ii);
    }
    const bool use_mhd_e =
        (ep.use_mhd != 0 || ep.hydro_method == static_cast<int>(MHD_RK) || ep.use_mhd_ct != 0);
    const Real bx_m = (use_mhd_e && gd.b1 >= 0)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b1, c_new, c_old)
                          : Real(0.0);
    const Real by_m = (use_mhd_e && gd.b2 >= 0)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b2, c_new, c_old)
                          : Real(0.0);
    const Real bz_m = (use_mhd_e && gd.b3 >= 0)
                          ? comoving_midpoint_field(d_b, d_ob, fs, ofs, idx, gd.b3, c_new, c_old)
                          : Real(0.0);
    enzo::eos::EOSParams ep_g = ep;
    ep_g.rank = gd.rank;
    if (ep_g.use_mhd == 0 && ep_g.hydro_method != static_cast<int>(MHD_RK) &&
        ep_g.hydro_method != static_cast<int>(HD_RK) && ep_g.use_mhd_ct == 0) {
      ep_g.max_vel_index = (gd.rank > 1) ? gd.rank : 1;
    }
    p_mid = enzo::eos::compute_cell_pressure(rho_m, te_m, ge_m, vx_m, vy_m, vz_m, bx_m, by_m, bz_m,
                                             cr_m, nd, nh2, ep_g);
  }

  apply_comoving_expansion_update(e_arr, ge_arr, cr_arr, u_arr, v_arr, w_arr, idx, d_now, d_old,
                                  p_mid, gd.coef, gd.efac, gd.vfac, gd.crfac, gterm, need_p,
                                  idual_l, imethod_l, icr_l);
}

ENZO_END_DECLARE_TARGET

}  // namespace

int grid::ComovingExpansionTerms() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("ComovingExpansionTerms");
  this->DebugCheck("ComovingExpansionTerms");

  if (NumberOfBaryonFields > 0) {
    /* Compute adot/a at time = t-1/2dt (time-centered). */

    enzo::ctx::PhysicsContextOptions opts;
    opts.include_hydro = true;
    opts.include_mhd = true;
    opts.require_phi_for_mhd_rk = true;
    opts.include_cr = true;
    opts.include_units = true;
    opts.unit_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
    opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
    opts.custom_time = 0.5 * (Time + OldTime);
    const auto ctx = this->BuildPhysicsContext(opts);

    Real Coefficient = dtFixed * ctx.units.dadt / ctx.units.a;
    int size = ctx.size;
    const int DensNum = ctx.hydro.Dens;
    const int GENum = ctx.hydro.GE;
    const int Vel1Num = ctx.hydro.Vel1;
    const int Vel2Num = ctx.hydro.Vel2;
    const int Vel3Num = ctx.hydro.Vel3;
    const int TENum = ctx.hydro.TE;
    const int CRNum = ctx.hydro.CR;

    if (enzo::target::gpu_active() && EOSType == 0) {
      const bool has_old = (OldBaryonField[0] != NULL && OldBaryonSlab_ != NULL);
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (has_old) {
        this->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
      }

      int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
      int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
      Real TempUnits = 1;
      if (MultiSpecies > 1) {
        if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                  H2IINum, DINum, DIINum, HDINum) == FAIL) {
          ENZO_FAIL("Error in IdentifySpeciesFields.");
        }
        Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
        if (GetUnits(&DU, &LU, &TU, &TimeU, &VU, Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        TempUnits = TU;
      }

      const enzo::eos::EOSParams ep =
          enzo::eos::make_cell_eos_params(GridRank, TempUnits, Real(0.0), -1, Time);
      const bool use_mhd_cells = enzo::eos::is_mhd_active();

      ComovingGridDesc gd{};
      gd.d_b = this->GetDeviceBaryonSlab();
      gd.d_ob = has_old ? this->GetDeviceOldBaryonSlab() : nullptr;
      gd.fs = static_cast<std::size_t>(this->GetBaryonFieldStride());
      gd.ofs = has_old ? static_cast<std::size_t>(this->GetOldBaryonFieldStride()) : 0;
      gd.coef = Coefficient;
      gd.efac = (Real(1.0) - Coefficient) / (Real(1.0) + Coefficient);
      gd.vfac = (Real(1.0) - Real(0.5) * Coefficient) / (Real(1.0) + Real(0.5) * Coefficient);
      gd.crfac = (Real(2.0) - Coefficient) / (Real(2.0) + Coefficient);
      gd.rank = GridRank;
      gd.dens = DensNum;
      gd.te = TENum;
      gd.ge = GENum;
      gd.v1 = Vel1Num;
      gd.v2 = Vel2Num;
      gd.v3 = Vel3Num;
      gd.cr = CRNum;
      gd.b1 = use_mhd_cells ? ctx.mhd.B1 : -1;
      gd.b2 = use_mhd_cells ? ctx.mhd.B2 : -1;
      gd.b3 = use_mhd_cells ? ctx.mhd.B3 : -1;
      gd.de = DeNum;
      gd.hi = HINum;
      gd.hii = HIINum;
      gd.hei = HeINum;
      gd.heii = HeIINum;
      gd.heiii = HeIIINum;
      gd.h2i = H2INum;
      gd.h2ii = H2IINum;

      const Real gm1 = Gamma - Real(1.0);
      const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
      const Real gterm =
          (HydroMethod != Zeus_Hydro && gamma_gt_one) ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
      const bool need_p =
          (HydroMethod == Zeus_Hydro && CRModel == 0) ||
          (HydroMethod != Zeus_Hydro && gamma_gt_one && enzo::abs(gterm) > Real(0.0));
      const int idual_l = DualEnergyFormalism;
      const int imethod_l = static_cast<int>(HydroMethod);
      const int icr_l = CRModel;

      enzo::exec::ExecPolicy pol{};
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(size, pol, [=](int i_cell) noexcept {
        apply_comoving_expansion_cell(gd, static_cast<std::size_t>(i_cell), ep, gterm, need_p,
                                      idual_l, imethod_l, icr_l);
      });

      LCAPERF_STOP("ComovingExpansionTerms");
      return SUCCESS;
    }

    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons,
                        enzo::target::AccessMode::kReadWrite);

    enzo::ScratchScope scratch;
    Real *Pressure = scratch.alloc<Real>(static_cast<std::size_t>(size));

    /* If we can, compute the pressure at the mid-point. */

    FLOAT PressureTime = Time;
    if (OldBaryonField[0] != NULL)
      PressureTime = 0.5 * (Time + OldTime);

#ifdef USE_FORTRAN

    /* Compute the time-centered pressure for this grid. */

    this->ComputePressure(PressureTime, Pressure);

    /* Call fortran routine to do the real work. */
    FORTRAN_NAME(expand_terms)(
        &GridRank, &size, &DualEnergyFormalism, &Coefficient, (int *)&HydroMethod, &Gamma, Pressure,
        BaryonField[DensNum], BaryonField[TENum], BaryonField[GENum], BaryonField[Vel1Num],
        BaryonField[Vel2Num], BaryonField[Vel3Num], OldBaryonField[DensNum], OldBaryonField[TENum],
        OldBaryonField[GENum], OldBaryonField[Vel1Num], OldBaryonField[Vel2Num],
        OldBaryonField[Vel3Num], &CRModel, BaryonField[CRNum], OldBaryonField[CRNum]);

#else /* USE_FORTRAN */

    /* Compute the time-centered pressure for this grid. */

    this->ComputePressure(PressureTime, Pressure);

    const Real coef = Coefficient;
    const Real efac = (Real(1.0) - coef) / (Real(1.0) + coef);
    const Real vfac = (Real(1.0) - Real(0.5) * coef) / (Real(1.0) + Real(0.5) * coef);
    const Real crfac = (Real(2.0) - coef) / (Real(2.0) + coef);
    const Real gm1 = Gamma - Real(1.0);
    const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
    const Real gterm =
        (HydroMethod != Zeus_Hydro && gamma_gt_one) ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
    const bool need_p = (HydroMethod == Zeus_Hydro && CRModel == 0) ||
                        (HydroMethod != Zeus_Hydro && gamma_gt_one && enzo::abs(gterm) > Real(0.0));
    const int idual_l = DualEnergyFormalism;
    const int imethod_l = static_cast<int>(HydroMethod);
    const int icr_l = CRModel;
    Real *d_arr = BaryonField[DensNum];
    const Real *d_old_arr = (OldBaryonField[0] != NULL) ? OldBaryonField[DensNum] : nullptr;
    Real *e_arr = BaryonField[TENum];
    Real *u_arr = BaryonField[Vel1Num];
    Real *v_arr = (GridRank > 1) ? BaryonField[Vel2Num] : nullptr;
    Real *w_arr = (GridRank > 2) ? BaryonField[Vel3Num] : nullptr;
    Real *ge_arr = (idual_l == 1) ? BaryonField[GENum] : nullptr;
    Real *cr_arr = (icr_l > 0) ? BaryonField[CRNum] : nullptr;

    for (int i_cell = 0; i_cell < size; ++i_cell) {
      const std::size_t idx = static_cast<std::size_t>(i_cell);
      const Real d_now = d_arr[idx];
      const Real d_old = (d_old_arr != nullptr) ? d_old_arr[idx] : d_now;
      apply_comoving_expansion_update(e_arr, ge_arr, cr_arr, u_arr, v_arr, w_arr, idx, d_now, d_old,
                                      Pressure[idx], coef, efac, vfac, crfac, gterm, need_p,
                                      idual_l, imethod_l, icr_l);
    }

#endif /* USE_FORTRAN */
  }

  LCAPERF_STOP("ComovingExpansionTerms");
  return SUCCESS;
}

bool enzo::level::LevelPipeline::ComovingExpansionTermsLevelDevice(
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] int NumberOfGrids) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!ComovingCoordinates || !enzo::target::gpu_active() || EOSType != 0 || NumberOfGrids <= 0) {
    return false;
  }

  thread_local std::vector<ComovingGridDesc> h_descs;
  thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1u);
  h_toffs.push_back(0);

  Real temp_units = Real(1.0);
  bool have_units = false;
  FLOAT last_tmid = FLOAT(-1.0);
  FLOAT last_a = FLOAT(1.0);
  FLOAT last_dadt = FLOAT(0.0);
  int max_rank = 1;

  bool have_cached_fields = false;
  int cached_nbf = -1;
  int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int c_DensNum = -1, c_GENum = -1, c_Vel1Num = -1, c_Vel2Num = -1, c_Vel3Num = -1, c_TENum = -1;
  int c_B1Num = -1, c_B2Num = -1, c_B3Num = -1, c_PhiNum = -1, c_CRNum = -1;
  int c_DeNum = -1, c_HINum = -1, c_HIINum = -1, c_HeINum = -1, c_HeIINum = -1, c_HeIIINum = -1;
  int c_HMNum = -1, c_H2INum = -1, c_H2IINum = -1, c_DINum = -1, c_DIINum = -1, c_HDINum = -1;

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    if (Grids[g1] == NULL || Grids[g1]->GridData == NULL) {
      continue;
    }
    grid *g = Grids[g1]->GridData;
    if (g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields <= 0) {
      continue;
    }
    const FLOAT tmid = FLOAT(0.5) * (g->Time + g->OldTime);
    if (!have_units || tmid != last_tmid) {
      if (CosmologyComputeExpansionFactor(tmid, &last_a, &last_dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactor.");
      }
      last_tmid = tmid;
      if (MultiSpecies > 1 && !have_units) {
        Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
        if (GetUnits(&DU, &LU, &TU, &TimeU, &VU, g->Time) == FAIL) {
          ENZO_FAIL("Error in GetUnits.");
        }
        temp_units = TU;
      }
      have_units = true;
    }

    const Real coef = static_cast<Real>(g->dtFixed * last_dadt / last_a);
    std::size_t sz = 1;
    for (int d = 0; d < g->GridRank; ++d) {
      sz *= static_cast<std::size_t>(g->GridDimension[d]);
    }
    if (sz == 0) {
      continue;
    }
    if (g->GridRank > max_rank) {
      max_rank = g->GridRank;
    }

    const bool fields_match =
        have_cached_fields && g->NumberOfBaryonFields == cached_nbf &&
        std::memcmp(g->FieldType, cached_ft,
                    static_cast<std::size_t>(cached_nbf) * sizeof(int)) == 0;
    if (!fields_match) {
      if (g->IdentifyPhysicalQuantities(c_DensNum, c_GENum, c_Vel1Num, c_Vel2Num, c_Vel3Num,
                                        c_TENum, c_B1Num, c_B2Num, c_B3Num, c_PhiNum,
                                        c_CRNum) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
      c_DeNum = c_HINum = c_HIINum = c_HeINum = c_HeIINum = c_HeIIINum = -1;
      c_HMNum = c_H2INum = c_H2IINum = c_DINum = c_DIINum = c_HDINum = -1;
      if (MultiSpecies > 1) {
        if (g->IdentifySpeciesFields(c_DeNum, c_HINum, c_HIINum, c_HeINum, c_HeIINum, c_HeIIINum,
                                     c_HMNum, c_H2INum, c_H2IINum, c_DINum, c_DIINum,
                                     c_HDINum) == FAIL) {
          ENZO_FAIL("Error in IdentifySpeciesFields.");
        }
      }
      cached_nbf = g->NumberOfBaryonFields;
      std::memcpy(cached_ft, g->FieldType, static_cast<std::size_t>(cached_nbf) * sizeof(int));
      have_cached_fields = true;
    }
    const int DensNum = c_DensNum, GENum = c_GENum, Vel1Num = c_Vel1Num, Vel2Num = c_Vel2Num,
              Vel3Num = c_Vel3Num, TENum = c_TENum, B1Num = c_B1Num, B2Num = c_B2Num,
              B3Num = c_B3Num, CRNum = c_CRNum;
    const int DeNum = c_DeNum, HINum = c_HINum, HIINum = c_HIINum, HeINum = c_HeINum,
              HeIINum = c_HeIINum, HeIIINum = c_HeIIINum, H2INum = c_H2INum, H2IINum = c_H2IINum;

    const bool has_old = (g->OldBaryonField[0] != NULL && g->OldBaryonSlab_ != NULL);
    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (has_old) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    }

    const bool use_mhd_cells = enzo::eos::is_mhd_active();
    ComovingGridDesc gd{};
    gd.d_b = g->GetDeviceBaryonSlab();
    gd.d_ob = has_old ? g->GetDeviceOldBaryonSlab() : nullptr;
    gd.fs = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.ofs = has_old ? static_cast<std::size_t>(g->GetOldBaryonFieldStride()) : 0;
    gd.ncells = static_cast<int>(sz);
    gd.coef = coef;
    gd.efac = (Real(1.0) - coef) / (Real(1.0) + coef);
    gd.vfac = (Real(1.0) - Real(0.5) * coef) / (Real(1.0) + Real(0.5) * coef);
    gd.crfac = (Real(2.0) - coef) / (Real(2.0) + coef);
    gd.rank = g->GridRank;
    gd.dens = DensNum;
    gd.te = TENum;
    gd.ge = GENum;
    gd.v1 = Vel1Num;
    gd.v2 = Vel2Num;
    gd.v3 = Vel3Num;
    gd.cr = CRNum;
    gd.b1 = use_mhd_cells ? B1Num : -1;
    gd.b2 = use_mhd_cells ? B2Num : -1;
    gd.b3 = use_mhd_cells ? B3Num : -1;
    gd.de = DeNum;
    gd.hi = HINum;
    gd.hii = HIINum;
    gd.hei = HeINum;
    gd.heii = HeIINum;
    gd.heiii = HeIIINum;
    gd.h2i = H2INum;
    gd.h2ii = H2IINum;
    h_descs.push_back(gd);
    enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(sz), 256);
  }

  const std::size_t ng = h_descs.size();
  const std::int32_t total_tiles = h_toffs.back();
  if (ng == 0 || total_tiles <= 0) {
    return true;
  }

  const enzo::eos::EOSParams ep =
      enzo::eos::make_cell_eos_params(max_rank, temp_units, Real(0.0), -1, last_tmid);

  const Real gm1 = Gamma - Real(1.0);
  const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
  const Real gterm =
      (HydroMethod != Zeus_Hydro && gamma_gt_one) ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
  const bool need_p = (HydroMethod == Zeus_Hydro && CRModel == 0) ||
                      (HydroMethod != Zeus_Hydro && gamma_gt_one && enzo::abs(gterm) > Real(0.0));
  const int idual_l = DualEnergyFormalism;
  const int imethod_l = static_cast<int>(HydroMethod);
  const int icr_l = CRModel;

  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve<ComovingGridDesc>(h_descs);
  const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_toffs, h_toffs);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_toffs = pack.device_ptr(s_toffs);

  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, ng, total_tiles, [=](std::int32_t seg, std::int32_t local_i32) {
        const ComovingGridDesc &gd = d_descs[seg];
        if (local_i32 >= gd.ncells) {
          return;
        }
        apply_comoving_expansion_cell(gd, static_cast<std::size_t>(local_i32), ep, gterm, need_p,
                                      idual_l, imethod_l, icr_l);
      });
  return true;
#else
  return false;
#endif
}
