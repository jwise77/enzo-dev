/***********************************************************************
/
/  GRID CLASS (COMPUTE THE PRESSURE FIELD AT THE GIVEN TIME)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

// Compute the pressure at the requested time.  The pressure here is
//   just the ideal-gas equation-of-state.

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoEOS.h"

namespace {

#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
void compute_pressure_dual_h2_chunk(
    int n, enzo::RestrictPtr<Real> pressure, enzo::RestrictPtr<const Real> dens,
    enzo::RestrictPtr<const Real> ge, enzo::RestrictPtr<const Real> de,
    enzo::RestrictPtr<const Real> hi, enzo::RestrictPtr<const Real> hii,
    enzo::RestrictPtr<const Real> he1, enzo::RestrictPtr<const Real> he2,
    enzo::RestrictPtr<const Real> he3, enzo::RestrictPtr<const Real> h2i,
    enzo::RestrictPtr<const Real> h2ii, Real gm1, Real inv_gm1, Real tiny_v, Real min_sup_gm1,
    Real temp_units) noexcept {
  int any_vib = 0;
  for (int i = 0; i < n; ++i) {
    const Real d = dens[i];
    Real p = gm1 * d * ge[i];
    if (!(p >= tiny_v)) {
      p = tiny_v;
    }
    const Real min_p = min_sup_gm1 * d * d;
    if (!(p >= min_p)) {
      p = min_p;
    }
    const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
    const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
    const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
    if (nh2 > Real(1.0e-3) * nd) {
      any_vib = 1;
    }
    const Real gamma1_m1 = (nh2 + nd) / (nh2 * Real(2.5) + nd * inv_gm1);
    pressure[i] = p * (gamma1_m1 * inv_gm1);
  }
  if (any_vib) {
    for (int i = 0; i < n; ++i) {
      const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
      const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
      const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
      if (nh2 > Real(1.0e-3) * nd) {
        const Real d = dens[i];
        Real p = gm1 * d * ge[i];
        if (!(p >= tiny_v)) {
          p = tiny_v;
        }
        const Real min_p = min_sup_gm1 * d * d;
        if (!(p >= min_p)) {
          p = min_p;
        }
        const Real temp = enzo::max(temp_units * p / (nd + nh2), Real(1.0));
        const Real x = Real(6100.0) / temp;
        if (x < Real(10.0)) {
          const Real ex = enzo::exp(x);
          const Real exm1 = ex - Real(1.0);
          const Real gh2_inv = Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
          const Real gamma1_m1 = (nh2 + nd) / (nh2 * gh2_inv + nd * inv_gm1);
          pressure[i] = p * (gamma1_m1 * inv_gm1);
        }
      }
    }
  }
}

}  // namespace

/* function prototypes */

int grid::ComputePressure(FLOAT time, Real *pressure, Real MinimumSupportEnergyCoefficient,
                          int IncludeCRs) {
  /* declarations */

  int i, size = 1;

  /* Error Check */

  if (time < OldTime || time > Time) {
    if (enzo_omp::in_parallel()) {
      enzo::print(stderr, "requested time is outside available range.\n");
      return FAIL;
    }
    ENZO_FAIL("requested time is outside available range.\n");
  }

  /* Compute interpolation coefficients. */

  Real coef, coefold;
  if (Time - OldTime > 0)
    coef = (time - OldTime) / (Time - OldTime);
  else
    coef = 1;

  coefold = 1 - coef;

  /* Compute the size of the grid. */

  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find fields: density, total energy, velocity1-3, magnetic fields, cosmic rays. */
  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  int B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0, CRNum = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num, PhiNum, CRNum) == FAIL) {
    if (enzo_omp::in_parallel()) {
      enzo::print(stderr, "Error in IdentifyPhysicalQuantities.\n");
      return FAIL;
    }
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  const bool is_mhd = enzo::eos::is_mhd_active();
  const bool is_zeus = enzo::eos::is_zeus_hydro();
  const bool is_barotropic_eos = enzo::eos::is_barotropic(EOSType);
  const bool no_interp = (time == Time);
  const bool use_dual = (DualEnergyFormalism != 0);
  const enzo::eos::Params eos_params = enzo::eos::make_params_at_time(EOSType, time);

  auto load_field = [&](int field_idx, int cell_idx) -> Real {
    if (no_interp) {
      return BaryonField[field_idx][cell_idx];
    }
    return coef * BaryonField[field_idx][cell_idx] + coefold * OldBaryonField[field_idx][cell_idx];
  };
  auto load_bfield = [&](int field_idx, int cell_idx) -> Real {
    if (no_interp || OldBaryonField[field_idx] == NULL) {
      return BaryonField[field_idx][cell_idx];
    }
    return coef * BaryonField[field_idx][cell_idx] + coefold * OldBaryonField[field_idx][cell_idx];
  };

  /* Loop over the grid, compute thermal energy and pressure. */

  this->RequireOnHost(
      no_interp ? enzo::target::kBaryons : (enzo::target::kBaryons | enzo::target::kOldBaryons),
      enzo::target::AccessMode::kReadOnly);
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

  // Fused single-pass OpenMP + AVX-512 fast path for DualEnergy ideal gas with MultiSpecies > 1
  // (avoids loading unused TotalEnergy/Velocities and eliminates the serial 2nd H2 pass).
  if (use_dual && no_interp && EOSType == 0 && !is_mhd && !is_zeus && MultiSpecies > 1 &&
      !((ProblemType == 60 || ProblemType == 61) && SelfGravity == 1) && !(CRModel && IncludeCRs)) {
    int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0;
    int HMNum = 0, H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->IdentifySpeciesFields.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
    Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in GetUnits.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in GetUnits.\n");
    }
    const Real gm1 = Gamma - Real(1.0);
    const Real inv_gm1 = Real(1.0) / gm1;
    const Real tiny_v = static_cast<Real>(tiny_number);
    const Real min_sup_gm1 = MinimumSupportEnergyCoefficient * gm1;
    const Real *dens_p = BaryonField[DensNum];
    const Real *ge_p = BaryonField[GENum];
    const Real *de_p = BaryonField[DeNum];
    const Real *hi_p = BaryonField[HINum];
    const Real *hii_p = BaryonField[HIINum];
    const Real *he1_p = BaryonField[HeINum];
    const Real *he2_p = BaryonField[HeIINum];
    const Real *he3_p = BaryonField[HeIIINum];
    const Real *h2i_p = BaryonField[H2INum];
    const Real *h2ii_p = BaryonField[H2IINum];
    constexpr int kChunk = 256;
    const int nchunks = (size + kChunk - 1) / kChunk;
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 4096) num_threads(inner_nt) schedule(static)
#endif
    for (int ch = 0; ch < nchunks; ++ch) {
      const int c0 = ch * kChunk;
      const int n = enzo::min(kChunk, size - c0);
      compute_pressure_dual_h2_chunk(n, pressure + c0, dens_p + c0, ge_p + c0, de_p + c0, hi_p + c0,
                                     hii_p + c0, he1_p + c0, he2_p + c0, he3_p + c0, h2i_p + c0,
                                     h2ii_p + c0, gm1, inv_gm1, tiny_v, min_sup_gm1,
                                     TemperatureUnits);
    }
    return SUCCESS;
  }

#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 4096) num_threads(inner_nt) schedule(static)
#endif
  for (int ci = 0; ci < size; ci++) {
    const Real l_density = load_field(DensNum, ci);
    if ((HydroMethod == MHD_Li && EOSType == 3)) {
      pressure[ci] = IsothermalSoundSpeed * IsothermalSoundSpeed * l_density;
      continue;
    }

    if (is_barotropic_eos) {
      /* Barotropic/polytropic EOS: calculate pressure directly from density. */
      Real e = Real(0), h = Real(0), cs = Real(0), dpdrho = Real(0), dpde = Real(0);
      enzo::eos::eval(pressure[ci], l_density, e, h, cs, dpdrho, dpde, enzo::eos::Mode::Barotropic,
                      eos_params);
      continue;
    }

    const Real l_total_energy =
        (!(HydroMethod == MHD_Li && EOSType == 3) || !no_interp) ? load_field(TENum, ci) : Real(0);
    const Real l_v1 = load_field(Vel1Num, ci);
    const Real l_v2 = (MaxVelocityIndex > 1) ? load_field(Vel2Num, ci) : Real(0);
    const Real l_v3 = (MaxVelocityIndex > 2) ? load_field(Vel3Num, ci) : Real(0);
    const Real bx = is_mhd ? load_bfield(B1Num, ci) : Real(0);
    const Real by = is_mhd ? load_bfield(B2Num, ci) : Real(0);
    const Real bz = is_mhd ? load_bfield(B3Num, ci) : Real(0);
    const Real ge_field = use_dual ? load_field(GENum, ci) : Real(0);

    Real l_gas_energy =
        enzo::eos::extract_internal_energy(l_total_energy, ge_field, l_density, l_v1, l_v2, l_v3,
                                           bx, by, bz, use_dual, is_mhd, is_zeus);

    if (EOSType == 6) {
      Real h = Real(0), cs = Real(0), dpdrho = Real(0), dpde = Real(0);
      enzo::eos::eval(pressure[ci], l_density, l_gas_energy, h, cs, dpdrho, dpde,
                      enzo::eos::Mode::FromInternalEnergyRho, eos_params);
    } else {
      pressure[ci] = (Gamma - Real(1.0)) * l_density * l_gas_energy;
    }

    pressure[ci] = enzo::eos::apply_floor(pressure[ci], tiny_number);
    const Real l_min_p =
        MinimumSupportEnergyCoefficient * (Gamma - Real(1.0)) * l_density * l_density;
    pressure[ci] = enzo::eos::apply_floor(pressure[ci], l_min_p);
  } /* end of loop over cells */

  /* Correct for Gamma from H2. */

  if (MultiSpecies > 1) {
    Real TemperatureUnits = 1, number_density, nH2, GammaH2Inverse,
         GammaInverse = 1.0 / (Gamma - 1.0), x, Gamma1, temp;
    Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

    /* Find Multi-species fields. */

    int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
        HDINum;
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->IdentifySpeciesFields.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

    /* Find the temperature units. */

    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in GetUnits.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in GetUnits.\n");
    }

    for (i = 0; i < size; i++) {
      number_density =
          0.25 * (BaryonField[HeINum][i] + BaryonField[HeIINum][i] + BaryonField[HeIIINum][i]) +
          BaryonField[HINum][i] + BaryonField[HIINum][i] + BaryonField[DeNum][i];

      nH2 = 0.5 * (BaryonField[H2INum][i] + BaryonField[H2IINum][i]);

      /* First, approximate temperature. */

      if (number_density == 0)
        number_density = tiny_number;
      temp = enzo::max(TemperatureUnits * pressure[i] / (number_density + nH2), 1);

      /* Only do full computation if there is a reasonable amount of H2.
	 The second term in GammaH2Inverse accounts for the vibrational
	 degrees of freedom. */

      GammaH2Inverse = 0.5 * 5.0;
      if (nH2 / number_density > 1e-3) {
        x = 6100.0 / temp;
        if (x < 10.0)
          GammaH2Inverse = 0.5 * (5 + 2.0 * x * x * exp(x) / enzo::pow(exp(x) - 1.0, 2));
      }

      Gamma1 =
          1.0 + (nH2 + number_density) / (nH2 * GammaH2Inverse + number_density * GammaInverse);

      /* Correct pressure with improved Gamma. */

      pressure[i] *= (Gamma1 - 1.0) / (Gamma - 1.0);

    }  // end: loop over i

  }  // end: if (MultiSpecies > 1)

  /* To emulate the opacity limit in turbulent star formation 
     simulations */

  Real Gamma1 = Gamma;
  if ((ProblemType == 60 || ProblemType == 61) && SelfGravity == 1)

    for (i = 0; i < size; i++) {
      Gamma1 = enzo::min(Gamma + (log10(BaryonField[DensNum][i]) - 8.0) * 0.3999 / 2.5, 1.4);
      pressure[i] *= (Gamma1 - 1.0) / (Gamma - 1.0);
    }

  /* If cosmic rays present, add pressure contribution */
  if (CRModel && IncludeCRs) {
    Real crDensity;
    for (i = 0; i < size; i++) {
      crDensity = BaryonField[CRNum][i];
      pressure[i] += enzo::max((CRgamma - 1.0) * crDensity, 0.0);
    }  // end for
  }  // end CRModel if

  return SUCCESS;
}
