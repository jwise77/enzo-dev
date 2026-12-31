/***********************************************************************
/
/  GRID CLASS (WRAP THE GRACKLE CHEMISTRY SOLVER)
/
/  written by: Britton Smith
/  date:       April, 2013
/  modified1:
/
/  PURPOSE: Solve chemistry and cooling with grackle.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "EnzoEOS.h"
#include "EnzoScratchPool.h"
#include "cooling/PhotoelectricHeating.h"
#include "star/IndividualStarParams.h"

/* function prototypes */

#ifdef USE_GRACKLE
static thread_local int g_grackle_rt_intermediate_step = FALSE;

#ifdef TRANSFER
namespace {

inline double rt_depletion_avg(double x) noexcept {
  if (x <= 1.0e-5)
    return 1.0 - 0.5 * x;
  if (x > 50.0)
    return 1.0 / x;
  return -std::expm1(-x) / x;
}

/* Split Moray RT PhotoGamma into HI photoheating (scaled by evolving HI(t) in
   Grackle's RT_heating_rate) and HeI/HeII photoheating (routed through
   Grackle's volumetric_heating_rate so HI recombination after hydro/AMR floors
   cannot spuriously amplify HeI/HeII photoheating by HI(t)/HI_0). */
bool prepare_rt_heating_for_grackle(int size, double dt_cool, Real rtunits, double n_hi_scale,
                                    const Real *gamma_ptr, const Real *hi_ptr,
                                    const Real *kph_hi_ptr, const Real *hei_ptr,
                                    const Real *kph_hei_ptr, const Real *heii_ptr,
                                    const Real *kph_heii_ptr, const Real *base_vheat_ptr,
                                    bool base_vheat_active, bool split_he,
                                    std::vector<gr_float> &rt_heat_out,
                                    std::vector<gr_float> &vheat_out) {
  rt_heat_out.resize(static_cast<std::size_t>(size));
  const double rtunits_d = static_cast<double>(rtunits);
  bool has_he_vheat = false;

  // Convert Moray RT PhotoGamma from code units to erg s^-1 per HI nucleus.
  for (int idx = 0; idx < size; ++idx) {
    const double g_code = static_cast<double>(gamma_ptr[idx]);
    const double g_cgs = g_code * rtunits_d;
    if (!(g_cgs > 0.0)) {
      rt_heat_out[idx] = static_cast<gr_float>(0.0);
      continue;
    }

    // Clamp species densities and photoionization rates non-negative before weighting.
    if (split_he && hi_ptr != nullptr && kph_hi_ptr != nullptr) {
      const double hi = std::max(static_cast<double>(hi_ptr[idx]), 0.0);
      const double k_hi = std::max(static_cast<double>(kph_hi_ptr[idx]), 0.0);
      const double hei = (hei_ptr != nullptr && kph_hei_ptr != nullptr)
                             ? std::max(static_cast<double>(hei_ptr[idx]), 0.0)
                             : 0.0;
      const double k_hei = (hei_ptr != nullptr && kph_hei_ptr != nullptr)
                               ? std::max(static_cast<double>(kph_hei_ptr[idx]), 0.0)
                               : 0.0;
      const double heii = (heii_ptr != nullptr && kph_heii_ptr != nullptr)
                              ? std::max(static_cast<double>(heii_ptr[idx]), 0.0)
                              : 0.0;
      const double k_heii = (heii_ptr != nullptr && kph_heii_ptr != nullptr)
                                ? std::max(static_cast<double>(kph_heii_ptr[idx]), 0.0)
                                : 0.0;

      // Factor 0.25 converts He mass density to number density relative to HI (m_He/m_H = 4).
      const double r_hi = hi * k_hi;
      const double r_hei = 0.25 * hei * k_hei;
      const double r_heii = 0.25 * heii * k_heii;
      const double r_he = r_hei + r_heii;
      const double r_tot = r_hi + r_he;

      if (r_he > 0.0 && r_tot > 0.0) {
        const double f_hi = r_hi / r_tot;
        const double f_he = r_he / r_tot;
        rt_heat_out[idx] = static_cast<gr_float>(f_hi * g_cgs);

        // Step-averaged depletion factor (1 - exp(-k*dt)) / (k*dt) weights HeI/HeII heating.
        const double w_he = (r_hei * rt_depletion_avg(k_hei * dt_cool) +
                             r_heii * rt_depletion_avg(k_heii * dt_cool)) /
                            r_he;
        const double q_he_cgs = f_he * w_he * g_cgs * hi * n_hi_scale;
        // Lazily allocate vheat_out (erg s^-1 cm^-3) only if a cell has positive He heating.
        if (q_he_cgs > 0.0 && std::isfinite(q_he_cgs)) {
          if (!has_he_vheat) {
            vheat_out.resize(static_cast<std::size_t>(size));
            if (base_vheat_active && base_vheat_ptr != nullptr) {
              for (int j = 0; j < size; ++j)
                vheat_out[j] = static_cast<gr_float>(base_vheat_ptr[j]);
            } else {
              std::fill(vheat_out.begin(), vheat_out.end(), static_cast<gr_float>(0.0));
            }
            has_he_vheat = true;
          }
          vheat_out[idx] = static_cast<gr_float>(static_cast<double>(vheat_out[idx]) + q_he_cgs);
        }
        continue;
      }
    }

    rt_heat_out[idx] = static_cast<gr_float>(g_cgs);
  }
  return has_he_vheat;
}

}  // namespace
#endif  // TRANSFER
#endif  // USE_GRACKLE

void EnzoSetGrackleRTIntermediateStep([[maybe_unused]] int step) {
#ifdef USE_GRACKLE
  g_grackle_rt_intermediate_step = step;
#endif
}
// Solve primordial/molecular chemistry and radiative cooling for this grid via Grackle.
//
// Purpose & Pipeline Role:
//   Single-grid entry point wrapping Grackle's local_solve_chemistry for either the full hydro
//   timestep (dtFixed) or the coupled radiative-transfer chemistry sub-step (dtPhoton when
//   thread-local g_grackle_rt_intermediate_step == TRUE).
//
// Governing Physics & Equations:
//   Advances species mass densities and specific internal energy (code units, converted using
//   code_units and a_value) with optional metal cooling (capped at 0.9 * rho), FUV photoelectric
//   volumetric heating (erg s^-1 cm^-3), and Moray RT photoionization, H2 dissociation, and
//   split HI vs. HeI/HeII photoheating. See Bryan et al. (2014) and Smith et al. (2017).
//
// Algorithm Steps:
//   Step 1: Check guard conditions, select dt_cool, build physics context, and stage only
//           Grackle-consumed baryon fields from device to host.
//   Step 2: Populate Grackle code_units, resolve/cap total metals, extract specific internal
//           energy (stripping kinetic and MHD magnetic energy if needed), and convert FUV
//           photoelectric heating to CGS.
//   Step 3: Bind grackle_field_data buffers and, under TRANSFER, attach RT rates and split
//           HI vs. HeI/HeII photoheating without mutating PhotoGamma.
//   Step 4: Call local_solve_chemistry, decomposing 3D grids into OpenMP z-slabs when inner
//           threads are available and active_k >= 2 * inner_nt.
//   Step 5: Copy back precision buffers, scan for NaNs in density/energy, reconstruct
//           TotalEnergy (preserving MHD magnetic energy or dual-energy delta), and commit
//           modified baryon fields back to the device.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   Runs only on the owning rank (ProcessorNumber == MyProcessorNumber). Dirty-subset staging
//   and commit keep device slabs coherent without moving untouched fields. Thread-local
//   chemistry_data, code_units, and grackle_field_data copies plus atomic error capture keep
//   z-slab OpenMP execution thread-safe with no exceptions escaping parallel regions.
//   BaryonField[ctx.rt.gamma] is never mutated; scratch buffers live in enzo::ScratchScope.
int grid::GrackleWrapper([[maybe_unused]] Real dt_factor, [[maybe_unused]] Real time_offset_frac) {
#ifdef USE_GRACKLE
  // Step 1: Skip inactive/non-local grids, select dt_cool, and stage consumed fields.
  if (grackle_data->use_grackle == FALSE)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (BaryonSlab_ == NULL || !enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  LCAPERF_START("grid_GrackleWrapper");
  enzo_omp::ScopedProfile prof_grackle(enzo_omp::PROF_GRACKLE, 0);

  [[maybe_unused]] const int rt_intermediate = g_grackle_rt_intermediate_step;
  double dt_cool = static_cast<double>(dt_factor) * static_cast<double>(dtFixed);
  Real eval_offset = time_offset_frac * dtFixed;
#ifdef TRANSFER
  if (rt_intermediate == TRUE) {
    dt_cool = dtPhoton;
    eval_offset = Real(0.5) * dtPhoton;
  }
#endif

  auto ctx_opts = enzo::ctx::PhysicsContextOptions::Cooling(Real(dt_cool));
  ctx_opts.expansion_time_policy = enzo::ctx::TimeEvalPolicy::AtCustomTime;
  ctx_opts.custom_time = Time + eval_offset;
  auto ctx = this->BuildPhysicsContext(ctx_opts);
  enzo::ScratchScope scratch;
  const int size = ctx.size;

  /* Dirty-subset staging: transfer ONLY Grackle-consumed fields from device to host. */
  int grackle_stage_fields[MAX_NUMBER_OF_BARYON_FIELDS];
  int grackle_commit_fields[MAX_NUMBER_OF_BARYON_FIELDS];
  int n_stage = 0;
  int n_commit = 0;
  grackle_stage_fields[n_stage++] = ctx.hydro.Dens;
  grackle_stage_fields[n_stage++] = ctx.hydro.TE;
  grackle_commit_fields[n_commit++] = ctx.hydro.TE;
  if (DualEnergyFormalism) {
    grackle_stage_fields[n_stage++] = ctx.hydro.GE;
    grackle_commit_fields[n_commit++] = ctx.hydro.GE;
  }
  grackle_stage_fields[n_stage++] = ctx.hydro.Vel1;
  if (GridRank > 1)
    grackle_stage_fields[n_stage++] = ctx.hydro.Vel2;
  if (GridRank > 2)
    grackle_stage_fields[n_stage++] = ctx.hydro.Vel3;
  if (ctx.mhd.active) {
    grackle_stage_fields[n_stage++] = ctx.mhd.B1;
    grackle_stage_fields[n_stage++] = ctx.mhd.B2;
    grackle_stage_fields[n_stage++] = ctx.mhd.B3;
  }
  // Queue active species subsets (6-, 9-, and 12-species networks) for staging and commit.
  if (MultiSpecies >= 1) {
    const int sp6[6] = {ctx.species.De,  ctx.species.HI,   ctx.species.HII,
                        ctx.species.HeI, ctx.species.HeII, ctx.species.HeIII};
    for (int sf : sp6) {
      grackle_stage_fields[n_stage++] = sf;
      grackle_commit_fields[n_commit++] = sf;
    }
  }
  if (MultiSpecies >= 2) {
    const int sp9[3] = {ctx.species.HM, ctx.species.H2I, ctx.species.H2II};
    for (int sf : sp9) {
      grackle_stage_fields[n_stage++] = sf;
      grackle_commit_fields[n_commit++] = sf;
    }
  }
  if (MultiSpecies >= 3) {
    const int sp12[3] = {ctx.species.DI, ctx.species.DII, ctx.species.HDI};
    for (int sf : sp12) {
      grackle_stage_fields[n_stage++] = sf;
      grackle_commit_fields[n_commit++] = sf;
    }
  }
  // Commit a single metal field directly only when ResolveTotalMetalField does not merge two.
  if (ctx.colours.Metal != -1) {
    grackle_stage_fields[n_stage++] = ctx.colours.Metal;
    if (ctx.colours.SNColour == -1)
      grackle_commit_fields[n_commit++] = ctx.colours.Metal;
  }
  if (ctx.colours.SNColour != -1) {
    grackle_stage_fields[n_stage++] = ctx.colours.SNColour;
    if (ctx.colours.Metal == -1)
      grackle_commit_fields[n_commit++] = ctx.colours.SNColour;
  }
  const bool want_pe_vheat =
      (enzo::star::GlobalIndividualStarParams().fuv_heating != 0 && ctx.rt.peHeating >= 0);
  if (want_pe_vheat) {
    grackle_stage_fields[n_stage++] = ctx.rt.peHeating;
  }
  const bool want_isrf = (grackle_data->use_isrf_field != 0);
  if (want_isrf) {
    if (ctx.rt.fuvRate < 0 || ctx.colours.Metal < 0) {
      ENZO_FAIL("AEOS Grackle ISRF requires FUVRate and Metallicity fields.\n");
    }
    grackle_stage_fields[n_stage++] = ctx.rt.fuvRate;
  }
#ifdef TRANSFER
  // Stage read-only RT ionization, photoheating, and H2 dissociation rate fields.
  if (RadiativeTransfer) {
    if (ctx.rt.kphHI >= 0)
      grackle_stage_fields[n_stage++] = ctx.rt.kphHI;
    if (ctx.rt.gamma >= 0)
      grackle_stage_fields[n_stage++] = ctx.rt.gamma;
    if (RadiativeTransferHydrogenOnly == FALSE) {
      if (ctx.rt.kphHeI >= 0)
        grackle_stage_fields[n_stage++] = ctx.rt.kphHeI;
      if (ctx.rt.kphHeII >= 0)
        grackle_stage_fields[n_stage++] = ctx.rt.kphHeII;
    }
    if (MultiSpecies > 1 && ctx.rt.kdissH2I >= 0)
      grackle_stage_fields[n_stage++] = ctx.rt.kdissH2I;
  }
#endif
  this->StageBaryonSubsetToHost(grackle_stage_fields, n_stage);
  /* Get easy to handle pointers for each variable. */

  Real *density = BaryonField[ctx.hydro.Dens];
  Real *velocity1 = BaryonField[ctx.hydro.Vel1];
  Real *velocity2 = BaryonField[ctx.hydro.Vel2];
  Real *velocity3 = BaryonField[ctx.hydro.Vel3];

  Real *volumetric_heating_rate = NULL;
  Real *specific_heating_rate = NULL;

  // Step 2: Populate Grackle code_units (a_value from expansion factor or UV redshift).
  /* Update units. */

  code_units grackle_units;
  grackle_units.comoving_coordinates = (std::int32_t)ComovingCoordinates;
  grackle_units.density_units = (double)ctx.units.DensityUnits;
  grackle_units.length_units = (double)ctx.units.LengthUnits;
  grackle_units.time_units = (double)ctx.units.TimeUnits;
  grackle_units.velocity_units = (double)ctx.units.VelocityUnits;
  grackle_units.a_units = (double)ctx.units.aUnits;
  grackle_units.a_value =
      ctx.units.grackle_a_value(ComovingCoordinates != 0, RadiationFieldRedshift);

  /* Metal cooling codes. */

  int MetalFieldPresent = FALSE;
  Real *MetalPointer = this->ResolveTotalMetalField(size, ctx.colours, scratch, MetalFieldPresent);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    ENZO_FAIL("Metal cooling is on, but no metal field present.");
  }

  const int inner_nt = enzo_omp::inner_threads();
  const bool par_inner = (inner_nt > 1 && size >= 8192);
  /*
    Cap the metal density at 90% of the gas density.
    This was historically in Enzo, then Grackle and was removed in
    Grackle PR #121 (https://github.com/grackle-project/grackle/pull/121)
  */
  if (MetalPointer != NULL) {
    // Record lowest offending cell index inside critical section; report after parallel loop.
    int bad_metal_cell = -1;
    Real *dens_ptr = BaryonField[ctx.hydro.Dens];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
    for (int idx = 0; idx < size; idx++) {
      if (MetalPointer[idx] > dens_ptr[idx]) {
#ifdef _OPENMP
#pragma omp critical(grackle_metal_err)
#endif
        {
          if (bad_metal_cell < 0 || idx < bad_metal_cell)
            bad_metal_cell = idx;
        }
      } else {
        MetalPointer[idx] = enzo::min(MetalPointer[idx], Real(0.9) * dens_ptr[idx]);
      }
    }
    if (bad_metal_cell >= 0) {
      ENZO_VFAIL("Metal density ({:e}) exceeds total density ({:e}) at cell {}!\n",
                 MetalPointer[bad_metal_cell], dens_ptr[bad_metal_cell], bad_metal_cell)
    }
  }

  // Select specific internal energy source; snapshot pre-cool GasEnergy for non-MHD DE delta.
  Real *thermal_energy = NULL;
  Real *ge_pre_cool = NULL;
  const bool is_mhd = ctx.mhd.active;
  if (HydroMethod == Zeus_Hydro) {
    thermal_energy = BaryonField[ctx.hydro.TE];
  } else if (DualEnergyFormalism) {
    thermal_energy = BaryonField[ctx.hydro.GE];
    if (!is_mhd) {
      ge_pre_cool = scratch.alloc<Real>(static_cast<std::size_t>(size));
      std::memcpy(ge_pre_cool, thermal_energy, static_cast<std::size_t>(size) * sizeof(Real));
    }
  } else {
    thermal_energy = scratch.alloc<Real>(static_cast<std::size_t>(size));
    for (int i = 0; i < size; i++) {
      const Real vy = (GridRank > 1) ? BaryonField[ctx.hydro.Vel2][i] : Real(0);
      const Real vz = (GridRank > 2) ? BaryonField[ctx.hydro.Vel3][i] : Real(0);
      const Real bx = is_mhd ? BaryonField[ctx.mhd.B1][i] : Real(0);
      const Real by = is_mhd ? BaryonField[ctx.mhd.B2][i] : Real(0);
      const Real bz = is_mhd ? BaryonField[ctx.mhd.B3][i] : Real(0);
      thermal_energy[i] = enzo::eos::extract_internal_energy(
          BaryonField[ctx.hydro.TE][i], Real(0), BaryonField[ctx.hydro.Dens][i],
          BaryonField[ctx.hydro.Vel1][i], vy, vz, bx, by, bz, false, is_mhd, false);
    }
  }

  //
  // Put code here to assign fields to volumetric or specific
  // heating rate pointers
  //
  if (want_pe_vheat) {
    const Real pe_conv = static_cast<Real>(enzo::pe::VolumetricHeatingCodeToCgs(
        static_cast<double>(ctx.units.DensityUnits), static_cast<double>(ctx.units.VelocityUnits),
        static_cast<double>(ctx.units.TimeUnits)));
    volumetric_heating_rate = scratch.alloc<Real>(static_cast<std::size_t>(size));
    const Real *pe_src = BaryonField[ctx.rt.peHeating];
    for (int i = 0; i < size; ++i) {
      volumetric_heating_rate[i] = pe_src[i] * pe_conv;
    }
  }

  // Compute local attenuated Habing ISRF (G_0) for Grackle dust charging and grain cooling.
  Real *isrf_habing = NULL;
  if (want_isrf) {
    const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
    const bool ot_fuv = (RadiativeTransfer == 0 || indiv_p.rt_optically_thin_fuv != 0);
    const double dx_shield_cm = ot_fuv ? (static_cast<double>(this->CellWidth[0][0]) *
                                          static_cast<double>(ctx.units.LengthUnits))
                                       : 0.0;
    const double h_frac = (CoolData.HydrogenFractionByMass > Real(0.0))
                              ? static_cast<double>(CoolData.HydrogenFractionByMass)
                              : 0.76;
    const Real *fuv_src = BaryonField[ctx.rt.fuvRate];
    const Real *met_src = BaryonField[ctx.colours.Metal];
    const Real *hi_src = (MultiSpecies >= 1) ? BaryonField[ctx.species.HI] : NULL;
    const Real *hii_src = (MultiSpecies >= 1) ? BaryonField[ctx.species.HII] : NULL;
    const Real *hm_src = (MultiSpecies > 1) ? BaryonField[ctx.species.HM] : NULL;
    const Real *h2i_src = (MultiSpecies > 1) ? BaryonField[ctx.species.H2I] : NULL;
    const Real *h2ii_src = (MultiSpecies > 1) ? BaryonField[ctx.species.H2II] : NULL;
    isrf_habing = scratch.alloc<Real>(static_cast<std::size_t>(size));
    // Convert FUVRate to Habing units per cell, applying cell-scale dust shielding when OT.
    int bad_fuv = 0;
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static) reduction(| : bad_fuv)
#endif
    for (int i = 0; i < size; ++i) {
      const double fuv_d = static_cast<double>(fuv_src[i]);
      if (!std::isfinite(fuv_d) || fuv_d < 0.0) {
        bad_fuv = 1;
        isrf_habing[i] = Real(0.0);
        continue;
      }
      isrf_habing[i] = enzo::pe::ComputeCellGrackleISRFHabing(
          fuv_src[i], density[i], met_src[i], (hi_src != NULL) ? hi_src[i] : Real(0.0),
          (hii_src != NULL) ? hii_src[i] : Real(0.0), (hm_src != NULL) ? hm_src[i] : Real(0.0),
          (h2i_src != NULL) ? h2i_src[i] : Real(0.0), (h2ii_src != NULL) ? h2ii_src[i] : Real(0.0),
          MultiSpecies, h_frac, static_cast<int>(indiv_p.pe_dust_model),
          static_cast<double>(ctx.units.DensityUnits), static_cast<double>(ctx.units.VelocityUnits),
          static_cast<double>(ctx.units.LengthUnits), static_cast<double>(ctx.units.TimeUnits),
          dx_shield_cm);
    }
    if (bad_fuv != 0) {
      ENZO_FAIL("AEOS FUVRate must be finite and nonnegative for Grackle ISRF.\n");
    }
  }

  // Step 3: Populate grackle_field_data descriptors and precision-converting buffers.
  /* set up grackle fields object */
  grackle_field_data my_fields{};

  my_fields.grid_rank = GridRank;
  my_fields.grid_dimension = GridDimension;
  my_fields.grid_start = GridStartIndex;
  my_fields.grid_end = GridEndIndex;
  my_fields.grid_dx = this->CellWidth[0][0];

  GrackleFieldBuffer buf_dens, buf_te, buf_v1, buf_v2, buf_v3;
  GrackleFieldBuffer buf_HI, buf_HII, buf_HeI, buf_HeII, buf_HeIII, buf_e;
  GrackleFieldBuffer buf_HM, buf_H2I, buf_H2II, buf_DI, buf_DII, buf_HDI;
  GrackleFieldBuffer buf_metal, buf_vol_heat, buf_spec_heat, buf_isrf;
#ifdef TRANSFER
  GrackleFieldBuffer buf_rt_hi, buf_rt_hei, buf_rt_heii, buf_rt_h2;
  std::vector<gr_float> rt_heat_split, vheat_split;
  bool use_rt_vheat = false;
#endif

  /* now add in the baryon fields */
  my_fields.density = buf_dens.prepare(density, size);
  my_fields.internal_energy = buf_te.prepare(thermal_energy, size);
  my_fields.x_velocity = buf_v1.prepare(velocity1, size);
  my_fields.y_velocity = buf_v2.prepare(velocity2, size);
  my_fields.z_velocity = buf_v3.prepare(velocity3, size);
  my_fields.HI_density =
      buf_HI.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HI] : NULL, size);
  my_fields.HII_density =
      buf_HII.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HII] : NULL, size);
  my_fields.HeI_density =
      buf_HeI.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HeI] : NULL, size);
  my_fields.HeII_density =
      buf_HeII.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HeII] : NULL, size);
  my_fields.HeIII_density =
      buf_HeIII.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.HeIII] : NULL, size);
  my_fields.e_density =
      buf_e.prepare((MultiSpecies > 0) ? BaryonField[ctx.species.De] : NULL, size);

  my_fields.HM_density =
      buf_HM.prepare((MultiSpecies > 1) ? BaryonField[ctx.species.HM] : NULL, size);
  my_fields.H2I_density =
      buf_H2I.prepare((MultiSpecies > 1) ? BaryonField[ctx.species.H2I] : NULL, size);
  my_fields.H2II_density =
      buf_H2II.prepare((MultiSpecies > 1) ? BaryonField[ctx.species.H2II] : NULL, size);

  my_fields.DI_density =
      buf_DI.prepare((MultiSpecies > 2) ? BaryonField[ctx.species.DI] : NULL, size);
  my_fields.DII_density =
      buf_DII.prepare((MultiSpecies > 2) ? BaryonField[ctx.species.DII] : NULL, size);
  my_fields.HDI_density =
      buf_HDI.prepare((MultiSpecies > 2) ? BaryonField[ctx.species.HDI] : NULL, size);

  my_fields.metal_density = buf_metal.prepare(MetalPointer, size);

  my_fields.volumetric_heating_rate = buf_vol_heat.prepare(volumetric_heating_rate, size);
  my_fields.specific_heating_rate = buf_spec_heat.prepare(specific_heating_rate, size);
  my_fields.isrf_habing = buf_isrf.prepare(isrf_habing, size);

#ifdef TRANSFER
  /* unit conversion from Enzo RT units to CGS */
  Real rtunits = erg_eV / ctx.units.TimeUnits;

  if (RadiativeTransfer) {
    my_fields.RT_HI_ionization_rate = buf_rt_hi.prepare(BaryonField[ctx.rt.kphHI], size);

    if (RadiativeTransferHydrogenOnly == FALSE) {
      my_fields.RT_HeI_ionization_rate = buf_rt_hei.prepare(BaryonField[ctx.rt.kphHeI], size);
      my_fields.RT_HeII_ionization_rate = buf_rt_heii.prepare(BaryonField[ctx.rt.kphHeII], size);
    }

    if (MultiSpecies > 1)
      my_fields.RT_H2_dissociation_rate = buf_rt_h2.prepare(BaryonField[ctx.rt.kdissH2I], size);

    /* Split HI vs HeI/HeII photoheating without mutating BaryonField[ctx.rt.gamma].
       During the non-RT MultiSpeciesHandler step of a coupled RT solve
       (radiative_transfer_coupled_rate_solver == TRUE && rt_intermediate == FALSE),
       Grackle only evolves cells with kphHI == 0; stale PhotoGamma normalized by
       pre-hydro HI (e.g. when kphHeI/kphHeII > 0 but kphHI == 0) must not be
       applied over the full hydro timestep dtFixed after hydro advects HI. */
    const bool gamma_nonzero =
        (HasRadiation == TRUE || RTFieldsDirty == TRUE) &&
        !(grackle_data->radiative_transfer_coupled_rate_solver == TRUE && rt_intermediate == FALSE);
    if (gamma_nonzero) {
      const double a_d = static_cast<double>(ctx.units.a);
      const double n_hi_scale =
          ComovingCoordinates
              ? (static_cast<double>(ctx.units.DensityUnits) / static_cast<double>(mh))
              : (static_cast<double>(ctx.units.DensityUnits) * a_d * a_d * a_d /
                 static_cast<double>(mh));
      const bool split_he = (RadiativeTransferHydrogenOnly == FALSE && MultiSpecies >= 1);
      use_rt_vheat = prepare_rt_heating_for_grackle(
          size, dt_cool, rtunits, n_hi_scale, BaryonField[ctx.rt.gamma],
          (MultiSpecies >= 1) ? BaryonField[ctx.species.HI] : nullptr, BaryonField[ctx.rt.kphHI],
          split_he ? BaryonField[ctx.species.HeI] : nullptr,
          split_he ? BaryonField[ctx.rt.kphHeI] : nullptr,
          split_he ? BaryonField[ctx.species.HeII] : nullptr,
          split_he ? BaryonField[ctx.rt.kphHeII] : nullptr, volumetric_heating_rate,
          want_pe_vheat || (grackle_data->use_volumetric_heating_rate == 1), split_he,
          rt_heat_split, vheat_split);
      my_fields.RT_heating_rate = rt_heat_split.data();
      if (use_rt_vheat) {
        my_fields.volumetric_heating_rate = vheat_split.data();
      }
    } else {
      rt_heat_split.assign(static_cast<std::size_t>(size), static_cast<gr_float>(0.0));
      my_fields.RT_heating_rate = rt_heat_split.data();
    }
  }
#endif  // TRANSFER

  // Step 4: Configure per-call chemistry flags and call thread-safe local_solve_chemistry
  // (using z-slab OpenMP decomposition on large 3D grids when outer threads are idle).

  chemistry_data my_chem = *grackle_data;
  if (want_pe_vheat) {
    my_chem.use_volumetric_heating_rate = 1;
    my_chem.photoelectric_heating = 0;
  }
#ifdef TRANSFER
  my_chem.radiative_transfer_intermediate_step = static_cast<std::int32_t>(rt_intermediate);
  if (use_rt_vheat) {
    my_chem.use_volumetric_heating_rate = 1;
  }
#endif

  // Partition 3D z-planes across inner_nt threads with private copies of mutable structs.
  const int active_k = (GridRank == 3) ? (GridEndIndex[2] - GridStartIndex[2] + 1) : 1;
  int grackle_rc = SUCCESS;
  if (par_inner && GridRank == 3 && active_k >= 2 * inner_nt) {
#ifdef _OPENMP
#pragma omp parallel num_threads(inner_nt)
#endif
    {
      int tid = 0;
      int nthr = 1;
#ifdef _OPENMP
      tid = omp_get_thread_num();
      nthr = omp_get_num_threads();
#endif
      const int ks =
          GridStartIndex[2] + static_cast<int>((static_cast<std::int64_t>(active_k) * tid) / nthr);
      const int ke = GridStartIndex[2] +
                     static_cast<int>((static_cast<std::int64_t>(active_k) * (tid + 1)) / nthr) - 1;
      if (ks <= ke) {
        // Assign private [ks, ke] z-slab bounds and copied structs for thread-safe Grackle call.
        int sub_start[3] = {GridStartIndex[0], GridStartIndex[1], ks};
        int sub_end[3] = {GridEndIndex[0], GridEndIndex[1], ke};
        grackle_field_data sub_fields = my_fields;
        sub_fields.grid_start = sub_start;
        sub_fields.grid_end = sub_end;
        chemistry_data thr_chem = my_chem;
        code_units thr_units = grackle_units;
        if (local_solve_chemistry(&thr_chem, &grackle_rates, &thr_units, &sub_fields,
                                  (double)dt_cool) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          grackle_rc = FAIL;
        }
      }
    }
  } else {
    // Fallback for small grids, non-3D grids, or when outer OpenMP threads are already active.
    if (local_solve_chemistry(&my_chem, &grackle_rates, &grackle_units, &my_fields,
                              (double)dt_cool) == FAIL) {
      grackle_rc = FAIL;
    }
  }

  if (grackle_rc == FAIL) {
    enzo::print(stderr, "Error in Grackle solve_chemistry.\n");
    return FAIL;
  }

  // Step 5: Write precision-converted Grackle output buffers back into BaryonField arrays.
  buf_dens.copy_back();
  buf_te.copy_back();
  buf_v1.copy_back();
  buf_v2.copy_back();
  buf_v3.copy_back();
  buf_HI.copy_back();
  buf_HII.copy_back();
  buf_HeI.copy_back();
  buf_HeII.copy_back();
  buf_HeIII.copy_back();
  buf_e.copy_back();
  buf_HM.copy_back();
  buf_H2I.copy_back();
  buf_H2II.copy_back();
  buf_DI.copy_back();
  buf_DII.copy_back();
  buf_HDI.copy_back();
  buf_metal.copy_back();

  /* Check for NaN in fields returned by Grackle */
  int nan_found = FALSE;
  Real *dens_chk = BaryonField[ctx.hydro.Dens];
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static) reduction(| : nan_found)
#endif
  for (int idx = 0; idx < size; idx++) {
    if (std::isnan(dens_chk[idx]) || std::isnan(thermal_energy[idx])) {
      nan_found = TRUE;
    }
  }
  if (nan_found) {
    ENZO_FAIL("NaN detected in baryon fields (density or energy) after Grackle solve_chemistry!");
  }

  // Reconstruct TotalEnergy from cooled internal energy (ZEUS evolves e_int directly).
  if (HydroMethod != Zeus_Hydro) {
    Real *te_ptr = BaryonField[ctx.hydro.TE];
    if (ge_pre_cool != NULL) {
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
      for (int idx = 0; idx < size; idx++) {
        te_ptr[idx] = enzo::eos::apply_dual_energy_cooling_delta(te_ptr[idx], ge_pre_cool[idx],
                                                                 thermal_energy[idx]);
      }
    } else {
      // Re-add kinetic and MHD magnetic specific energies onto cooled thermal energy.
      Real *v1_ptr = BaryonField[ctx.hydro.Vel1];
      Real *v2_ptr = (GridRank > 1) ? BaryonField[ctx.hydro.Vel2] : NULL;
      Real *v3_ptr = (GridRank > 2) ? BaryonField[ctx.hydro.Vel3] : NULL;
      Real *bx_ptr = is_mhd ? BaryonField[ctx.mhd.B1] : NULL;
      Real *by_ptr = is_mhd ? BaryonField[ctx.mhd.B2] : NULL;
      Real *bz_ptr = is_mhd ? BaryonField[ctx.mhd.B3] : NULL;
#ifdef _OPENMP
#pragma omp parallel for if (par_inner) schedule(static)
#endif
      for (int idx = 0; idx < size; idx++) {
        const Real vy = (v2_ptr != NULL) ? v2_ptr[idx] : Real(0);
        const Real vz = (v3_ptr != NULL) ? v3_ptr[idx] : Real(0);
        const Real bx = (bx_ptr != NULL) ? bx_ptr[idx] : Real(0);
        const Real by = (by_ptr != NULL) ? by_ptr[idx] : Real(0);
        const Real bz = (bz_ptr != NULL) ? bz_ptr[idx] : Real(0);
        te_ptr[idx] = enzo::eos::compose_total_energy(thermal_energy[idx], dens_chk[idx],
                                                      v1_ptr[idx], vy, vz, bx, by, bz, is_mhd);
      }
    }
  }  // if (HydroMethod != Zeus_Hydro)

  this->CommitBaryonSubsetFromHost(grackle_commit_fields, n_commit);

  LCAPERF_STOP("grid_GrackleWrapper");

#endif
  return SUCCESS;
}

// Run the coupled-RT Grackle chemistry step across a batch of radiated grids in parallel.
//
// Purpose & Pipeline Role:
//   Batched counterpart to GrackleWrapper invoked during the coupled RT intermediate chemistry
//   step (dt_cool = dtPhoton, radiative_transfer_intermediate_step = TRUE). Flattens owned 3D
//   grids into z-plane tasks so stiff ionization-front planes load-balance across OpenMP.
//
// Governing Physics & Equations:
//   Performs the same primordial/molecular chemistry, metal cooling (capped at 0.9 * rho), FUV
//   photoelectric volumetric heating (erg s^-1 cm^-3), and split HI vs. HeI/HeII photoheating
//   as GrackleWrapper, evaluating comoving expansion factor a at g->Time + 0.5 * dtPhoton.
//   See Bryan et al. (2014) and Smith et al. (2017).
//
// Algorithm Steps:
//   Step 1: Compute total photoelectric-heating cell count across owned grids, allocate one
//           contiguous scratch slab (batch_pe_vheat), and allocate per-grid CoupledGridCtx.
//   Step 2: In parallel over grids, identify fields, stage Grackle-consumed subsets to host,
//           compute midpoint units, merge/cap metals, extract specific internal energy, bind
//           grackle_field_data, convert photoelectric heating to CGS, and split RT heating.
//   Step 3: Report and abort on any recorded prep_error after the parallel region exits.
//   Step 4: Flatten owned 3D grids into (gi, k, plane_cells) tasks sorted descending by area
//           (LPT order) and invoke local_solve_chemistry dynamically across OpenMP threads.
//   Step 5: In parallel over grids, copy back buffers, scan for NaNs, reconstruct TotalEnergy
//           (dual-energy delta or e_int + 0.5*v^2 + 0.5*B^2/rho), commit subsets, free ctxs,
//           and fail if any NaN was detected.
//
// MPI / OpenMP / GPU Residency & Conservation Invariants:
//   Skips non-local grids (ProcessorNumber != MyProcessorNumber). No exceptions escape OpenMP
//   regions; failures are stored per grid or via atomic flags. Disjoint (gi, k) z-planes write
//   non-overlapping regions of each grid's arrays. Dirty-subset staging/commit keeps device
//   slabs coherent, and PhotoGamma is never mutated.
int grid::GrackleWrapperCoupledBatch([[maybe_unused]] grid *const *grids,
                                     [[maybe_unused]] int ngrids) {
#if defined(USE_GRACKLE) && defined(TRANSFER)
  if (grackle_data->use_grackle == FALSE || ngrids <= 0)
    return SUCCESS;

  // Per-grid workspace holding Grackle descriptors, precision buffers, and deferred error state.
  struct CoupledGridCtx {
    grid *g = NULL;
    int size = 0;
    int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
    int iBx = -1, iBy = -1, iBz = -1;
    int gammaNum = 0;
    Real rtunits = Real(1.0);
    double dt_cool = 0.0;
    int temp_thermal = FALSE;
    Real *thermal_energy = NULL;
    Real *TotalMetals = NULL;
    std::int32_t g_dim[MAX_DIMENSION] = {1, 1, 1};
    std::int32_t g_start[MAX_DIMENSION] = {0, 0, 0};
    std::int32_t g_end[MAX_DIMENSION] = {0, 0, 0};
    code_units grackle_units = {};
    grackle_field_data my_fields = {};
    GrackleFieldBuffer buf_dens, buf_te, buf_v1, buf_v2, buf_v3;
    GrackleFieldBuffer buf_HI, buf_HII, buf_HeI, buf_HeII, buf_HeIII, buf_e;
    GrackleFieldBuffer buf_HM, buf_H2I, buf_H2II, buf_DI, buf_DII, buf_HDI;
    GrackleFieldBuffer buf_metal, buf_vol_heat, buf_spec_heat, buf_isrf;
    GrackleFieldBuffer buf_rt_hi, buf_rt_hei, buf_rt_heii, buf_rt_h2;
    std::vector<gr_float> rt_heat_split, vheat_split;
    Real *pe_vheat_cgs = NULL;
    Real *isrf_habing = NULL;
    bool use_rt_vheat = false;
    bool use_pe_vheat = false;
    int prep_error = 0;
    Real bad_metal_val = Real(0.0);
    Real bad_dens_val = Real(0.0);
    int bad_metal_cell = -1;
    // Per-grid commit list and pre-cool GasEnergy snapshot; destructor frees owned heap arrays.
    int commit_fields[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
    int n_commit = 0;
    Real *ge_pre_cool = NULL;
    ~CoupledGridCtx() {
      if (temp_thermal == TRUE)
        delete[] thermal_energy;
      delete[] ge_pre_cool;
      delete[] TotalMetals;
    }
  };

  // Step 1: Size and allocate a single contiguous scratch slab for CGS photoelectric heating.
  enzo::ScratchScope batch_scratch;
  std::size_t total_pe_cells = 0;
  std::vector<std::size_t> pe_cell_offsets(static_cast<std::size_t>(ngrids), 0);
  if (enzo::star::GlobalIndividualStarParams().fuv_heating != 0) {
    for (int gi = 0; gi < ngrids; gi++) {
      grid *g = grids[gi];
      if (g == NULL || g->ProcessorNumber != MyProcessorNumber) {
        continue;
      }
      const int pe_f = FindField(PeHeatingRate, g->FieldType, g->NumberOfBaryonFields);
      if (pe_f >= 0 && g->BaryonField[pe_f] != NULL) {
        std::size_t gsz = 1;
        for (int d = 0; d < g->GridRank; d++) {
          gsz *= static_cast<std::size_t>(g->GridDimension[d]);
        }
        pe_cell_offsets[static_cast<std::size_t>(gi)] = total_pe_cells;
        total_pe_cells += gsz;
      }
    }
  }
  Real *batch_pe_vheat = (total_pe_cells > 0) ? batch_scratch.alloc<Real>(total_pe_cells) : nullptr;
  const bool batch_want_isrf = (grackle_data->use_isrf_field != 0);
  std::size_t total_isrf_cells = 0;
  std::vector<std::size_t> isrf_cell_offsets(static_cast<std::size_t>(ngrids), 0);
  if (batch_want_isrf) {
    for (int gi = 0; gi < ngrids; gi++) {
      grid *g = grids[gi];
      if (g == NULL || g->ProcessorNumber != MyProcessorNumber) {
        continue;
      }
      const int fuv_f = FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields);
      if (fuv_f >= 0 && g->BaryonField[fuv_f] != NULL) {
        std::size_t gsz = 1;
        for (int d = 0; d < g->GridRank; d++) {
          gsz *= static_cast<std::size_t>(g->GridDimension[d]);
        }
        isrf_cell_offsets[static_cast<std::size_t>(gi)] = total_isrf_cells;
        total_isrf_cells += gsz;
      }
    }
  }
  Real *batch_isrf = (total_isrf_cells > 0) ? batch_scratch.alloc<Real>(total_isrf_cells) : nullptr;

  // Step 2: Prepare all local grids in parallel; record errors without throwing inside OpenMP.
  CoupledGridCtx *ctxs = new CoupledGridCtx[ngrids];
  int any_prep_err = 0;

#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1)
#endif
  for (int gi = 0; gi < ngrids; gi++) {
    CoupledGridCtx &c = ctxs[gi];
    grid *g = grids[gi];
    if (g->ProcessorNumber != MyProcessorNumber)
      continue;
    c.g = g;
    c.dt_cool = dtPhoton;
    int sz = 1;
    for (int d = 0; d < g->GridRank; d++) {
      sz *= g->GridDimension[d];
      c.g_dim[d] = static_cast<std::int32_t>(g->GridDimension[d]);
      c.g_start[d] = static_cast<std::int32_t>(g->GridStartIndex[d]);
      c.g_end[d] = static_cast<std::int32_t>(g->GridEndIndex[d]);
    }
    c.size = sz;

    // Flag missing hydro or species fields atomically so OpenMP exits cleanly before aborting.
    if (g->IdentifyPhysicalQuantities(c.DensNum, c.GENum, c.Vel1Num, c.Vel2Num, c.Vel3Num,
                                      c.TENum) == FAIL) {
      c.prep_error = 1;
#ifdef _OPENMP
#pragma omp atomic write
#endif
      any_prep_err = 1;
      continue;
    }

    int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
        H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
    if (MultiSpecies) {
      if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                   H2IINum, DINum, DIINum, HDINum) == FAIL) {
        c.prep_error = 2;
#ifdef _OPENMP
#pragma omp atomic write
#endif
        any_prep_err = 1;
        continue;
      }
    }

    /* Dirty-subset staging for coupled Grackle batch */
    int st_fields[MAX_NUMBER_OF_BARYON_FIELDS];
    int n_st = 0;
    st_fields[n_st++] = c.DensNum;
    st_fields[n_st++] = c.TENum;
    c.commit_fields[c.n_commit++] = c.TENum;
    if (DualEnergyFormalism) {
      st_fields[n_st++] = c.GENum;
      c.commit_fields[c.n_commit++] = c.GENum;
    }
    st_fields[n_st++] = c.Vel1Num;
    if (g->GridRank > 1)
      st_fields[n_st++] = c.Vel2Num;
    if (g->GridRank > 2)
      st_fields[n_st++] = c.Vel3Num;
    // Stage cell-centered MHD magnetic fields when running an MHD solver.
    if (enzo::hydro::is_mhd(HydroMethod)) {
      const int mbx = FindField(Bfield1, g->FieldType, g->NumberOfBaryonFields);
      const int mby = FindField(Bfield2, g->FieldType, g->NumberOfBaryonFields);
      const int mbz = FindField(Bfield3, g->FieldType, g->NumberOfBaryonFields);
      if (mbx >= 0)
        st_fields[n_st++] = mbx;
      if (mby >= 0)
        st_fields[n_st++] = mby;
      if (mbz >= 0)
        st_fields[n_st++] = mbz;
    }
    // Queue active species networks (6-, 9-, 12-species) and single metal field for commit.
    if (MultiSpecies >= 1) {
      const int sp6[6] = {DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum};
      for (int sf : sp6) {
        st_fields[n_st++] = sf;
        c.commit_fields[c.n_commit++] = sf;
      }
    }
    if (MultiSpecies >= 2) {
      const int sp9[3] = {HMNum, H2INum, H2IINum};
      for (int sf : sp9) {
        st_fields[n_st++] = sf;
        c.commit_fields[c.n_commit++] = sf;
      }
    }
    if (MultiSpecies >= 3) {
      const int sp12[3] = {DINum, DIINum, HDINum};
      for (int sf : sp12) {
        st_fields[n_st++] = sf;
        c.commit_fields[c.n_commit++] = sf;
      }
    }
    // Commit a single metal field directly only when Metallicity and SNColour do not merge.
    {
      const int mf = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
      const int snf = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
      if (mf != -1) {
        st_fields[n_st++] = mf;
        if (snf == -1)
          c.commit_fields[c.n_commit++] = mf;
      }
      if (snf != -1) {
        st_fields[n_st++] = snf;
        if (mf == -1)
          c.commit_fields[c.n_commit++] = snf;
      }
    }
    const int pe_num = (enzo::star::GlobalIndividualStarParams().fuv_heating != 0)
                           ? FindField(PeHeatingRate, g->FieldType, g->NumberOfBaryonFields)
                           : -1;
    if (pe_num >= 0) {
      st_fields[n_st++] = pe_num;
    }
    const int fuv_num =
        batch_want_isrf ? FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields) : -1;
    if (fuv_num >= 0) {
      st_fields[n_st++] = fuv_num;
    }
    // Stage read-only RT rate fields and copy only the dirty baryon subset to host.
    if (RadiativeTransfer) {
      int r_hi, r_g, r_hei, r_heii, r_h2, r_hm, r_h2ii;
      g->IdentifyRadiativeTransferFields(r_hi, r_g, r_hei, r_heii, r_h2, r_hm, r_h2ii);
      if (r_hi >= 0)
        st_fields[n_st++] = r_hi;
      if (r_g >= 0)
        st_fields[n_st++] = r_g;
      if (RadiativeTransferHydrogenOnly == FALSE) {
        if (r_hei >= 0)
          st_fields[n_st++] = r_hei;
        if (r_heii >= 0)
          st_fields[n_st++] = r_heii;
      }
      if (MultiSpecies > 1 && r_h2 >= 0)
        st_fields[n_st++] = r_h2;
    }
    g->StageBaryonSubsetToHost(st_fields, n_st);

    // Evaluate unit conversions at g->Time and comoving scale factor at step midpoint.
    FLOAT a = 1.0, dadt;
    Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
         aUnits = 1;
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, g->Time);
    if (ComovingCoordinates) {
      CosmologyComputeExpansionFactor(g->Time + 0.5 * c.dt_cool, &a, &dadt);
      aUnits = 1.0 / (1.0 + InitialRedshift);
    } else if (RadiationFieldRedshift > -1) {
      a = 1.0 / (1.0 + RadiationFieldRedshift);
      aUnits = 1.0;
    }

    c.grackle_units.comoving_coordinates = static_cast<std::int32_t>(ComovingCoordinates);
    c.grackle_units.density_units = static_cast<double>(DensityUnits);
    c.grackle_units.length_units = static_cast<double>(LengthUnits);
    c.grackle_units.time_units = static_cast<double>(TimeUnits);
    c.grackle_units.velocity_units = static_cast<double>(VelocityUnits);
    c.grackle_units.a_units = static_cast<double>(aUnits);
    c.grackle_units.a_value = static_cast<double>(a);

    // Resolve Metallicity and SNColour, summing both into TotalMetals when both exist.
    const int MetalNum = FindField(Metallicity, g->FieldType, g->NumberOfBaryonFields);
    const int SNColourNum = FindField(SNColour, g->FieldType, g->NumberOfBaryonFields);
    if (MetalCooling && MetalNum == -1 && SNColourNum == -1) {
      c.prep_error = 3;
#ifdef _OPENMP
#pragma omp atomic write
#endif
      any_prep_err = 1;
      continue;
    }

    Real *MetalPointer = NULL;
    if (MetalNum != -1 && SNColourNum != -1) {
      c.TotalMetals = new Real[sz];
      Real *m1 = g->BaryonField[MetalNum];
      Real *m2 = g->BaryonField[SNColourNum];
      for (int idx = 0; idx < sz; idx++)
        c.TotalMetals[idx] = m1[idx] + m2[idx];
      MetalPointer = c.TotalMetals;
    } else if (MetalNum != -1) {
      MetalPointer = g->BaryonField[MetalNum];
    } else if (SNColourNum != -1) {
      MetalPointer = g->BaryonField[SNColourNum];
    }

    // Cap metal density at 0.9 * rho; store first cell exceeding rho for post-loop ENZO_VFAIL.
    if (MetalPointer != NULL) {
      Real *dens_ptr = g->BaryonField[c.DensNum];
      for (int idx = 0; idx < sz; idx++) {
        if (MetalPointer[idx] > dens_ptr[idx]) {
          c.prep_error = 4;
          c.bad_metal_val = MetalPointer[idx];
          c.bad_dens_val = dens_ptr[idx];
          c.bad_metal_cell = idx;
#ifdef _OPENMP
#pragma omp atomic write
#endif
          any_prep_err = 1;
          break;
        }
        MetalPointer[idx] = enzo::min(MetalPointer[idx], Real(0.9) * dens_ptr[idx]);
      }
      if (c.prep_error != 0)
        continue;
    }

    // Select internal energy source and strip kinetic/MHD energy when not using ZEUS or DE.
    if (enzo::hydro::is_mhd(HydroMethod)) {
      c.iBx = FindField(Bfield1, g->FieldType, g->NumberOfBaryonFields);
      c.iBy = FindField(Bfield2, g->FieldType, g->NumberOfBaryonFields);
      if (g->GridRank == 3)
        c.iBz = FindField(Bfield3, g->FieldType, g->NumberOfBaryonFields);
    }

    if (HydroMethod == Zeus_Hydro) {
      c.thermal_energy = g->BaryonField[c.TENum];
    } else if (DualEnergyFormalism) {
      c.thermal_energy = g->BaryonField[c.GENum];
      if (!enzo::hydro::is_mhd(HydroMethod)) {
        c.ge_pre_cool = new Real[sz];
        std::memcpy(c.ge_pre_cool, c.thermal_energy, static_cast<std::size_t>(sz) * sizeof(Real));
      }
    } else {
      c.temp_thermal = TRUE;
      c.thermal_energy = new Real[sz];
      Real *te = g->BaryonField[c.TENum];
      Real *v1 = g->BaryonField[c.Vel1Num];
      Real *v2 = (g->GridRank > 1) ? g->BaryonField[c.Vel2Num] : NULL;
      Real *v3 = (g->GridRank > 2) ? g->BaryonField[c.Vel3Num] : NULL;
      for (int idx = 0; idx < sz; idx++) {
        Real e = te[idx] - Real(0.5) * v1[idx] * v1[idx];
        if (v2 != NULL)
          e -= Real(0.5) * v2[idx] * v2[idx];
        if (v3 != NULL)
          e -= Real(0.5) * v3[idx] * v3[idx];
        // Subtract magnetic energy density (0.5 * B^2 / rho) for non-dual-energy MHD solves.
        if (enzo::hydro::is_mhd(HydroMethod)) {
          const Real bx = (c.iBx >= 0) ? g->BaryonField[c.iBx][idx] : Real(0);
          const Real by = (c.iBy >= 0) ? g->BaryonField[c.iBy][idx] : Real(0);
          const Real bz = (c.iBz >= 0) ? g->BaryonField[c.iBz][idx] : Real(0);
          const Real b2 = bx * bx + by * by + bz * bz;
          const Real dens_val = g->BaryonField[c.DensNum][idx];
          if (dens_val > Real(0))
            e -= Real(0.5) * b2 / dens_val;
        }
        c.thermal_energy[idx] = e;
      }
    }

    // Bind grackle_field_data pointers through precision-converting GrackleFieldBuffer wrappers.
    c.my_fields.grid_rank = static_cast<std::int32_t>(g->GridRank);
    c.my_fields.grid_dimension = c.g_dim;
    c.my_fields.grid_start = c.g_start;
    c.my_fields.grid_end = c.g_end;
    c.my_fields.grid_dx = g->CellWidth[0][0];

    c.my_fields.density = c.buf_dens.prepare(g->BaryonField[c.DensNum], sz);
    c.my_fields.internal_energy = c.buf_te.prepare(c.thermal_energy, sz);
    c.my_fields.x_velocity = c.buf_v1.prepare(g->BaryonField[c.Vel1Num], sz);
    c.my_fields.y_velocity = c.buf_v2.prepare(g->BaryonField[c.Vel2Num], sz);
    c.my_fields.z_velocity = c.buf_v3.prepare(g->BaryonField[c.Vel3Num], sz);
    c.my_fields.HI_density =
        c.buf_HI.prepare((MultiSpecies > 0) ? g->BaryonField[HINum] : NULL, sz);
    c.my_fields.HII_density =
        c.buf_HII.prepare((MultiSpecies > 0) ? g->BaryonField[HIINum] : NULL, sz);
    c.my_fields.HeI_density =
        c.buf_HeI.prepare((MultiSpecies > 0) ? g->BaryonField[HeINum] : NULL, sz);
    c.my_fields.HeII_density =
        c.buf_HeII.prepare((MultiSpecies > 0) ? g->BaryonField[HeIINum] : NULL, sz);
    c.my_fields.HeIII_density =
        c.buf_HeIII.prepare((MultiSpecies > 0) ? g->BaryonField[HeIIINum] : NULL, sz);
    c.my_fields.e_density = c.buf_e.prepare((MultiSpecies > 0) ? g->BaryonField[DeNum] : NULL, sz);
    c.my_fields.HM_density =
        c.buf_HM.prepare((MultiSpecies > 1) ? g->BaryonField[HMNum] : NULL, sz);
    c.my_fields.H2I_density =
        c.buf_H2I.prepare((MultiSpecies > 1) ? g->BaryonField[H2INum] : NULL, sz);
    c.my_fields.H2II_density =
        c.buf_H2II.prepare((MultiSpecies > 1) ? g->BaryonField[H2IINum] : NULL, sz);
    c.my_fields.DI_density =
        c.buf_DI.prepare((MultiSpecies > 2) ? g->BaryonField[DINum] : NULL, sz);
    c.my_fields.DII_density =
        c.buf_DII.prepare((MultiSpecies > 2) ? g->BaryonField[DIINum] : NULL, sz);
    c.my_fields.HDI_density =
        c.buf_HDI.prepare((MultiSpecies > 2) ? g->BaryonField[HDINum] : NULL, sz);
    c.my_fields.metal_density = c.buf_metal.prepare(MetalPointer, sz);
    // Convert optional FUV photoelectric heating from code units to erg s^-1 cm^-3 in slab.
    Real *null_heat = NULL;
    Real *base_vheat = NULL;
    if (pe_num >= 0 && g->BaryonField[pe_num] != NULL && batch_pe_vheat != nullptr) {
      c.use_pe_vheat = true;
      c.pe_vheat_cgs = batch_pe_vheat + pe_cell_offsets[static_cast<std::size_t>(gi)];
      const Real pe_conv = static_cast<Real>(enzo::pe::VolumetricHeatingCodeToCgs(
          static_cast<double>(DensityUnits), static_cast<double>(VelocityUnits),
          static_cast<double>(TimeUnits)));
      const Real *pe_src = g->BaryonField[pe_num];
      for (int idx = 0; idx < sz; ++idx) {
        c.pe_vheat_cgs[idx] = pe_src[idx] * pe_conv;
      }
      base_vheat = c.pe_vheat_cgs;
    }
    c.my_fields.volumetric_heating_rate = c.buf_vol_heat.prepare(base_vheat, sz);
    c.my_fields.specific_heating_rate = c.buf_spec_heat.prepare(null_heat, sz);

    // Compute local attenuated Habing ISRF (G_0) into the shared batch slab when enabled.
    if (batch_want_isrf) {
      if (fuv_num < 0 || MetalNum < 0 || g->BaryonField[fuv_num] == NULL || batch_isrf == nullptr) {
        c.prep_error = 5;
#ifdef _OPENMP
#pragma omp atomic write
#endif
        any_prep_err = 1;
        continue;
      }
      const auto &indiv_p = enzo::star::GlobalIndividualStarParams();
      const bool ot_fuv = (RadiativeTransfer == 0 || indiv_p.rt_optically_thin_fuv != 0);
      const double dx_shield_cm =
          ot_fuv ? (static_cast<double>(g->CellWidth[0][0]) * static_cast<double>(LengthUnits))
                 : 0.0;
      const double h_frac = (CoolData.HydrogenFractionByMass > Real(0.0))
                                ? static_cast<double>(CoolData.HydrogenFractionByMass)
                                : 0.76;
      const Real *fuv_src = g->BaryonField[fuv_num];
      const Real *dens_src = g->BaryonField[c.DensNum];
      const Real *met_src = g->BaryonField[MetalNum];
      const Real *hi_src = (MultiSpecies >= 1) ? g->BaryonField[HINum] : NULL;
      const Real *hii_src = (MultiSpecies >= 1) ? g->BaryonField[HIINum] : NULL;
      const Real *hm_src = (MultiSpecies > 1) ? g->BaryonField[HMNum] : NULL;
      const Real *h2i_src = (MultiSpecies > 1) ? g->BaryonField[H2INum] : NULL;
      const Real *h2ii_src = (MultiSpecies > 1) ? g->BaryonField[H2IINum] : NULL;
      c.isrf_habing = batch_isrf + isrf_cell_offsets[static_cast<std::size_t>(gi)];
      // Convert FUVRate to Habing units per cell and flag invalid entries atomically.
      for (int idx = 0; idx < sz; ++idx) {
        const double fuv_d = static_cast<double>(fuv_src[idx]);
        if (!std::isfinite(fuv_d) || fuv_d < 0.0) {
          c.prep_error = 6;
#ifdef _OPENMP
#pragma omp atomic write
#endif
          any_prep_err = 1;
          break;
        }
        c.isrf_habing[idx] = enzo::pe::ComputeCellGrackleISRFHabing(
            fuv_src[idx], dens_src[idx], met_src[idx], (hi_src != NULL) ? hi_src[idx] : Real(0.0),
            (hii_src != NULL) ? hii_src[idx] : Real(0.0),
            (hm_src != NULL) ? hm_src[idx] : Real(0.0),
            (h2i_src != NULL) ? h2i_src[idx] : Real(0.0),
            (h2ii_src != NULL) ? h2ii_src[idx] : Real(0.0), MultiSpecies, h_frac,
            static_cast<int>(indiv_p.pe_dust_model), static_cast<double>(DensityUnits),
            static_cast<double>(VelocityUnits), static_cast<double>(LengthUnits),
            static_cast<double>(TimeUnits), dx_shield_cm);
      }
      if (c.prep_error != 0) {
        continue;
      }
      c.my_fields.isrf_habing = c.buf_isrf.prepare(c.isrf_habing, sz);
    }

    // Attach RT ionization/dissociation rates and split HI vs. HeI/HeII photoheating.
    int kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
    g->IdentifyRadiativeTransferFields(kphHINum, c.gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                       kphHMNum, kdissH2IINum);
    c.rtunits = erg_eV / TimeUnits;
    if (RadiativeTransfer) {
      c.my_fields.RT_HI_ionization_rate = c.buf_rt_hi.prepare(g->BaryonField[kphHINum], sz);
      if (RadiativeTransferHydrogenOnly == FALSE) {
        c.my_fields.RT_HeI_ionization_rate = c.buf_rt_hei.prepare(g->BaryonField[kphHeINum], sz);
        c.my_fields.RT_HeII_ionization_rate = c.buf_rt_heii.prepare(g->BaryonField[kphHeIINum], sz);
      }
      if (MultiSpecies > 1)
        c.my_fields.RT_H2_dissociation_rate = c.buf_rt_h2.prepare(g->BaryonField[kdissH2INum], sz);

      const double a_d = static_cast<double>(a);
      const double n_hi_scale =
          ComovingCoordinates
              ? (static_cast<double>(DensityUnits) / static_cast<double>(mh))
              : (static_cast<double>(DensityUnits) * a_d * a_d * a_d / static_cast<double>(mh));
      const bool split_he = (RadiativeTransferHydrogenOnly == FALSE && MultiSpecies >= 1);
      c.use_rt_vheat = prepare_rt_heating_for_grackle(
          sz, c.dt_cool, c.rtunits, n_hi_scale, g->BaryonField[c.gammaNum],
          (MultiSpecies >= 1) ? g->BaryonField[HINum] : nullptr, g->BaryonField[kphHINum],
          split_he ? g->BaryonField[HeINum] : nullptr,
          split_he ? g->BaryonField[kphHeINum] : nullptr,
          split_he ? g->BaryonField[HeIINum] : nullptr,
          split_he ? g->BaryonField[kphHeIINum] : nullptr, base_vheat, c.use_pe_vheat, split_he,
          c.rt_heat_split, c.vheat_split);
      c.my_fields.RT_heating_rate = c.rt_heat_split.data();
      if (c.use_rt_vheat) {
        c.my_fields.volumetric_heating_rate = c.vheat_split.data();
      }
    }
  }

  // Step 3: Abort outside OpenMP if any grid failed preparation (first failing grid wins).
  if (any_prep_err) {
    int err_code = 0;
    Real bad_m = 0, bad_d = 0;
    int bad_cell = -1;
    for (int gi = 0; gi < ngrids; gi++) {
      if (ctxs[gi].prep_error != 0) {
        err_code = ctxs[gi].prep_error;
        bad_m = ctxs[gi].bad_metal_val;
        bad_d = ctxs[gi].bad_dens_val;
        bad_cell = ctxs[gi].bad_metal_cell;
        break;
      }
    }
    delete[] ctxs;
    if (err_code == 4) {
      ENZO_VFAIL("Metal density ({:e}) exceeds total density ({:e}) at cell {}!\n", bad_m, bad_d,
                 bad_cell)
    }
    if (err_code == 5) {
      ENZO_FAIL("AEOS Grackle ISRF requires FUVRate and Metallicity fields.\n");
    }
    if (err_code == 6) {
      ENZO_FAIL("AEOS FUVRate must be finite and nonnegative for Grackle ISRF.\n");
    }
    ENZO_FAIL("Error preparing GrackleWrapperCoupledBatch.\n");
  }

  // Step 4: Build flat list of (grid_idx, z_plane) tasks so stiff I-front z-planes across
  // all radiated grids load-balance dynamically across all OpenMP threads.
  struct PlaneTask {
    int gi;
    int k;
    int plane_cells;
  };
  std::vector<PlaneTask> planes;
  planes.reserve(static_cast<std::size_t>(ngrids) * 16);
  for (int gi = 0; gi < ngrids; gi++) {
    grid *g = ctxs[gi].g;
    if (g == NULL)
      continue;
    if (g->GridRank == 3) {
      const int pcells = (g->GridEndIndex[0] - g->GridStartIndex[0] + 1) *
                         (g->GridEndIndex[1] - g->GridStartIndex[1] + 1);
      for (int k = g->GridStartIndex[2]; k <= g->GridEndIndex[2]; k++) {
        planes.push_back({gi, k, pcells});
      }
    } else {
      planes.push_back({gi, -1, g->GetActiveSize()});
    }
  }
  // Sort largest plane_cells first (LPT order) to minimize straggler tail imbalance.
  const int nplanes = static_cast<int>(planes.size());
  if (nplanes > 1) {
    std::sort(planes.begin(), planes.end(), [](const PlaneTask &a, const PlaneTask &b) {
      if (a.plane_cells != b.plane_cells)
        return a.plane_cells > b.plane_cells;
      return a.gi < b.gi;
    });
  }

  // Each (gi, k) z-plane is disjoint; copy mutable Grackle structs per thread for safety.
  chemistry_data base_chem = *grackle_data;
  base_chem.radiative_transfer_intermediate_step = static_cast<std::int32_t>(TRUE);
  int grackle_rc = SUCCESS;

  {
    enzo_omp::ScopedProfile prof_grackle(enzo_omp::PROF_GRACKLE, 0);
#ifdef _OPENMP
#pragma omp parallel for if (nplanes > 1) schedule(dynamic, 1)
#endif
    for (int pidx = 0; pidx < nplanes; pidx++) {
      const int gi = planes[pidx].gi;
      const int k = planes[pidx].k;
      CoupledGridCtx &c = ctxs[gi];
      chemistry_data thr_chem = base_chem;
      if (c.use_pe_vheat) {
        thr_chem.use_volumetric_heating_rate = 1;
        thr_chem.photoelectric_heating = 0;
      }
      if (c.use_rt_vheat) {
        thr_chem.use_volumetric_heating_rate = 1;
      }
      code_units thr_units = c.grackle_units;
      grackle_field_data sub_fields = c.my_fields;
      std::int32_t sub_start[3] = {c.g_start[0], c.g_start[1], c.g_start[2]};
      std::int32_t sub_end[3] = {c.g_end[0], c.g_end[1], c.g_end[2]};
      // Restrict 3D descriptor bounds to this single z-plane (k >= 0).
      if (k >= 0) {
        sub_start[2] = static_cast<std::int32_t>(k);
        sub_end[2] = static_cast<std::int32_t>(k);
        sub_fields.grid_start = sub_start;
        sub_fields.grid_end = sub_end;
      }
      if (local_solve_chemistry(&thr_chem, &grackle_rates, &thr_units, &sub_fields, c.dt_cool) ==
          FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        grackle_rc = FAIL;
      }
    }
  }

  // Step 5: Abort on solver error, then copy back, validate, reconstruct TE, and commit.
  if (grackle_rc == FAIL) {
    delete[] ctxs;
    enzo::print(stderr, "Error in Grackle solve_chemistry.\n");
    return FAIL;
  }

  int nan_found = FALSE;
#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1) reduction(| : nan_found)
#endif
  for (int gi = 0; gi < ngrids; gi++) {
    CoupledGridCtx &c = ctxs[gi];
    grid *g = c.g;
    if (g == NULL)
      continue;
    // Copy precision-converted output arrays back into g->BaryonField.
    c.buf_dens.copy_back();
    c.buf_te.copy_back();
    c.buf_v1.copy_back();
    c.buf_v2.copy_back();
    c.buf_v3.copy_back();
    c.buf_HI.copy_back();
    c.buf_HII.copy_back();
    c.buf_HeI.copy_back();
    c.buf_HeII.copy_back();
    c.buf_HeIII.copy_back();
    c.buf_e.copy_back();
    c.buf_HM.copy_back();
    c.buf_H2I.copy_back();
    c.buf_H2II.copy_back();
    c.buf_DI.copy_back();
    c.buf_DII.copy_back();
    c.buf_HDI.copy_back();
    c.buf_metal.copy_back();

    // Abort batch (after loop) if density or internal energy turned NaN in any cell.
    Real *dens_chk = g->BaryonField[c.DensNum];
    const int sz = c.size;
    for (int idx = 0; idx < sz; idx++) {
      if (std::isnan(dens_chk[idx]) || std::isnan(c.thermal_energy[idx])) {
        nan_found = TRUE;
        break;
      }
    }

    // Reconstruct TotalEnergy preserving MHD magnetic energy or non-MHD dual-energy delta.
    if (HydroMethod != Zeus_Hydro) {
      Real *te_ptr = g->BaryonField[c.TENum];
      if (c.ge_pre_cool != NULL) {
        for (int idx = 0; idx < sz; idx++) {
          te_ptr[idx] = enzo::eos::apply_dual_energy_cooling_delta(te_ptr[idx], c.ge_pre_cool[idx],
                                                                   c.thermal_energy[idx]);
        }
      } else {
        Real *v1_ptr = g->BaryonField[c.Vel1Num];
        Real *v2_ptr = (g->GridRank > 1) ? g->BaryonField[c.Vel2Num] : NULL;
        Real *v3_ptr = (g->GridRank > 2) ? g->BaryonField[c.Vel3Num] : NULL;
        Real *bx_ptr =
            (enzo::hydro::is_mhd(HydroMethod) && c.iBx >= 0) ? g->BaryonField[c.iBx] : NULL;
        Real *by_ptr =
            (enzo::hydro::is_mhd(HydroMethod) && c.iBy >= 0) ? g->BaryonField[c.iBy] : NULL;
        Real *bz_ptr =
            (enzo::hydro::is_mhd(HydroMethod) && c.iBz >= 0) ? g->BaryonField[c.iBz] : NULL;
        for (int idx = 0; idx < sz; idx++) {
          Real v2 = v1_ptr[idx] * v1_ptr[idx];
          if (v2_ptr != NULL)
            v2 += v2_ptr[idx] * v2_ptr[idx];
          if (v3_ptr != NULL)
            v2 += v3_ptr[idx] * v3_ptr[idx];
          Real te = c.thermal_energy[idx] + Real(0.5) * v2;
          // Re-add magnetic energy density (0.5 * B^2 / rho) onto total specific energy.
          if (enzo::hydro::is_mhd(HydroMethod)) {
            const Real bx = (bx_ptr != NULL) ? bx_ptr[idx] : Real(0);
            const Real by = (by_ptr != NULL) ? by_ptr[idx] : Real(0);
            const Real bz = (bz_ptr != NULL) ? bz_ptr[idx] : Real(0);
            if (dens_chk[idx] > Real(0))
              te += Real(0.5) * (bx * bx + by * by + bz * bz) / dens_chk[idx];
          }
          te_ptr[idx] = te;
        }
      }
    }

    // Push modified Grackle outputs back to device memory for this grid.
    g->CommitBaryonSubsetFromHost(c.commit_fields, c.n_commit);
  }

  delete[] ctxs;

  if (nan_found) {
    ENZO_FAIL("NaN detected in baryon fields (density or energy) after Grackle solve_chemistry!");
  }
#endif
  return SUCCESS;
}
