#ifndef ENZO_ENZO_FLD_COMMON_H_
#define ENZO_ENZO_FLD_COMMON_H_

#include <cmath>
#include <cstddef>
#include <vector>

#include "EnzoTypes.h"
#include "phys_constants.h"

#if !defined(ENZO_FLD_COMMON_PURE_CORE) && defined(TRANSFER)
#ifdef USE_MPI
#include "mpi.h"
#endif
#include "ErrorExceptions.h"
#include "EnzoTraits.h"
#include "EnzoVector.h"
#include "mpi/EnzoMpiCollectives.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#endif

namespace enzo {
namespace fld {

struct IonizationThresholds {
  Real hnu0_HI = static_cast<Real>(13.6);    // HI ionization threshold [eV]
  Real hnu0_HeI = static_cast<Real>(24.6);   // HeI ionization threshold [eV]
  Real hnu0_HeII = static_cast<Real>(54.4);  // HeII ionization threshold [eV]
};

struct RadiationIntegrals {
  Real intSigE = static_cast<Real>(0.0);
  Real intSigESigHI = static_cast<Real>(0.0);
  Real intSigESigHInu = static_cast<Real>(0.0);
  Real intSigESigHeI = static_cast<Real>(0.0);
  Real intSigESigHeInu = static_cast<Real>(0.0);
  Real intSigESigHeII = static_cast<Real>(0.0);
  Real intSigESigHeIInu = static_cast<Real>(0.0);
};

inline Real IonizationThresholdHz(
    int species, const IonizationThresholds &thr = IonizationThresholds{}) noexcept {
  switch (species) {
    case 0:
      return static_cast<Real>(thr.hnu0_HI * erg_eV / h_planck);
    case 1:
      return static_cast<Real>(thr.hnu0_HeI * erg_eV / h_planck);
    case 2:
      return static_cast<Real>(thr.hnu0_HeII * erg_eV / h_planck);
    default:
      return static_cast<Real>(-1.0);
  }
}

// Photoionization cross section sigma(nu) [cm^2] for species 0 (HI), 1 (HeI), 2 (HeII).
// Returns -1.0 if species is invalid or nu is below the ionization threshold.
inline Real EvalCrossSection(Real nu, int species,
                             const IonizationThresholds &thr = IonizationThresholds{}) noexcept {
  const Real nu0 = IonizationThresholdHz(species, thr);
  if (nu0 <= static_cast<Real>(0.0) || nu < nu0) {
    return static_cast<Real>(-1.0);
  }

  switch (species) {
    case 0: {  // HI
      if (nu == nu0) {
        return static_cast<Real>(6.30e-18);
      }
      const Real nuscaled = nu / nu0;
      const Real eps = std::sqrt(nuscaled - static_cast<Real>(1.0));
      return static_cast<Real>(6.30e-18) * std::pow(nuscaled, static_cast<Real>(-4.0)) *
             std::exp(static_cast<Real>(4.0) - static_cast<Real>(4.0) * std::atan(eps) / eps) /
             (static_cast<Real>(1.0) -
              std::exp(static_cast<Real>(-2.0) * static_cast<Real>(pi) / eps));
    }
    case 1: {  // HeI
      if (nu == nu0) {
        return static_cast<Real>(7.42e-18);
      }
      const Real nuscaled = nu / nu0;
      return static_cast<Real>(7.42e-18) *
             (static_cast<Real>(1.66) * std::pow(nuscaled, static_cast<Real>(-2.05)) -
              static_cast<Real>(0.66) * std::pow(nuscaled, static_cast<Real>(-3.05)));
    }
    case 2: {  // HeII
      if (nu == nu0) {
        return static_cast<Real>(1.575e-18);
      }
      const Real nuscaled = nu / nu0;
      const Real eps = std::sqrt(nuscaled - static_cast<Real>(1.0));
      return static_cast<Real>(1.575e-18) * std::pow(nuscaled, static_cast<Real>(-4.0)) *
             std::exp(static_cast<Real>(4.0) - static_cast<Real>(4.0) * std::atan(eps) / eps) /
             (static_cast<Real>(1.0) -
              std::exp(static_cast<Real>(-2.0) * static_cast<Real>(pi) / eps));
    }
    default:
      return static_cast<Real>(-1.0);
  }
}

// Grey FLD assumed radiation energy spectrum sigma_E(nu).
// Returns -1.0 if nu < nu0_HI.
inline Real EvalRadiationSpectrum(
    Real nu, int ESpectrum, bool support_truncated_ricotti = false,
    const IonizationThresholds &thr = IonizationThresholds{}) noexcept {
  const Real nu0 = IonizationThresholdHz(0, thr);
  if (nu < nu0) {
    return static_cast<Real>(-1.0);
  }

  if (ESpectrum == 1) {
    // T = 1e5 K blackbody spectrum
    return static_cast<Real>(8.0) * static_cast<Real>(pi) * static_cast<Real>(h_planck) *
           std::pow(nu / static_cast<Real>(clight), static_cast<Real>(3.0)) /
           (std::exp(static_cast<Real>(h_planck) * nu / static_cast<Real>(kboltz) /
                     static_cast<Real>(1e5)) -
            static_cast<Real>(1.0));
  }

  if (support_truncated_ricotti && ESpectrum == 2) {
    // Ricotti (2002) fig. 4 fit truncated above 4 Ryd
    const Real nu1 = static_cast<Real>(2.5) * nu0;
    const Real nu2 = static_cast<Real>(4.0) * nu0;
    const Real GBbrk = static_cast<Real>(2.5);
    if (nu < nu1) {
      return static_cast<Real>(1.0) / nu0 / std::pow(nu / nu0, static_cast<Real>(1.8));
    }
    if (nu < nu2) {
      return static_cast<Real>(1.0) / nu0 / GBbrk / std::pow(nu / nu0, static_cast<Real>(1.8));
    }
    return static_cast<Real>(0.0);
  }

  // Default: power-law spectrum with slope -1.5
  return std::pow(nu / nu0, static_cast<Real>(-1.5));
}

// Computes the 7 grey FLD photoionization/photoheating integrals using composite Simpson's rule
// on the remapped interval x = nu0 / nu in [Llimit, Ulimit].
// Returns true on success, false if spectrum or cross-section evaluation fails.
template <typename SpectrumFn, typename CrossSectionFn>
inline bool ComputeRadiationIntegrals(int ESpectrum, bool support_extra_monochromatic,
                                      SpectrumFn spectrum_fn, CrossSectionFn cross_section_fn,
                                      RadiationIntegrals &out,
                                      const IonizationThresholds &thr = IonizationThresholds{}) {
  out = RadiationIntegrals{};

  const Real nu0_HI = IonizationThresholdHz(0, thr);
  const Real nu0_HeI = IonizationThresholdHz(1, thr);
  const Real nu0_HeII = IonizationThresholdHz(2, thr);
  const Real nuMoray = static_cast<Real>(5.0777776e+15);  // 21 eV photon frequency (Hz)

  Real epsilon = static_cast<Real>(1.0);
  while ((static_cast<Real>(1.0) + epsilon) > static_cast<Real>(1.0)) {
    epsilon *= static_cast<Real>(0.5);
  }

  // Monochromatic delta-function spectra
  if (ESpectrum == -1) {
    const Real nu_m = nu0_HI * (static_cast<Real>(1.0) + static_cast<Real>(2.0) * epsilon);
    out.intSigE = static_cast<Real>(1.0);
    out.intSigESigHI = cross_section_fn(nu_m, 0);
    out.intSigESigHInu = out.intSigESigHI / nu_m;
    return true;
  }

  if (support_extra_monochromatic) {
    if (ESpectrum == -2) {
      const Real nu_m = nu0_HeI * (static_cast<Real>(1.0) + static_cast<Real>(2.0) * epsilon);
      out.intSigE = static_cast<Real>(1.0);
      out.intSigESigHI = cross_section_fn(nu_m, 0);
      out.intSigESigHInu = out.intSigESigHI / nu_m;
      out.intSigESigHeI = cross_section_fn(nu_m, 1);
      out.intSigESigHeInu = out.intSigESigHeI / nu_m;
      return true;
    }
    if (ESpectrum == -3) {
      const Real nu_m = nu0_HeII * (static_cast<Real>(1.0) + static_cast<Real>(2.0) * epsilon);
      out.intSigE = static_cast<Real>(1.0);
      out.intSigESigHI = cross_section_fn(nu_m, 0);
      out.intSigESigHInu = out.intSigESigHI / nu_m;
      out.intSigESigHeI = cross_section_fn(nu_m, 1);
      out.intSigESigHeInu = out.intSigESigHeI / nu_m;
      out.intSigESigHeII = cross_section_fn(nu_m, 2);
      out.intSigESigHeIInu = out.intSigESigHeII / nu_m;
      return true;
    }
    if (ESpectrum == -10) {
      const Real nu_m = nuMoray * (static_cast<Real>(1.0) + static_cast<Real>(2.0) * epsilon);
      out.intSigE = static_cast<Real>(1.0);
      out.intSigESigHI = cross_section_fn(nu_m, 0);
      out.intSigESigHInu = out.intSigESigHI / nu_m;
      return true;
    }
  }

  // Remap [nu0, inf) -> x = nu0/nu in [Llimit, Ulimit] with step FreqH = 1e-4 for Simpson's rule.
  const Real FreqH = static_cast<Real>(1e-4);
  const Real Llimit = std::pow(epsilon, static_cast<Real>(0.35));
  const Real Ulimit = static_cast<Real>(1.0) - std::pow(epsilon, static_cast<Real>(0.47));

  auto integrate_band = [&](Real nu0, int species, Real *sigE_acc, Real &sig_acc,
                            Real &signu_acc) -> bool {
    Real xr = Llimit;
    Real nu_r = nu0 / xr;
    Real fr_E = spectrum_fn(nu_r);
    Real fr_ni = cross_section_fn(nu_r, species);
    Real fr_nu = static_cast<Real>(1.0) / nu_r;
    if (fr_E == static_cast<Real>(-1.0) || fr_ni == static_cast<Real>(-1.0)) {
      return false;
    }

    for (int i = 1; i < 1000000000; ++i) {
      const Real xl = xr;
      xr = (xl + FreqH < Ulimit) ? (xl + FreqH) : Ulimit;
      const Real xm = static_cast<Real>(0.5) * (xl + xr);

      const Real fl_E = fr_E;
      const Real fl_ni = fr_ni;
      const Real fl_nu = fr_nu;

      const Real nu_m = nu0 / xm;
      const Real fm_E = spectrum_fn(nu_m);
      const Real fm_ni = cross_section_fn(nu_m, species);
      const Real fm_nu = static_cast<Real>(1.0) / nu_m;
      if (fm_E == static_cast<Real>(-1.0) || fm_ni == static_cast<Real>(-1.0)) {
        return false;
      }

      nu_r = nu0 / xr;
      fr_E = spectrum_fn(nu_r);
      fr_ni = cross_section_fn(nu_r, species);
      fr_nu = static_cast<Real>(1.0) / nu_r;
      if (fr_E == static_cast<Real>(-1.0) || fr_ni == static_cast<Real>(-1.0)) {
        return false;
      }

      // Accumulate composite Simpson weights with Jacobian d(nu) = (nu0 / x^2) dx.
      const Real weight = nu0 * (xr - xl) / static_cast<Real>(6.0);
      if (sigE_acc != nullptr) {
        const Real fl = fl_E / xl / xl;
        const Real fm = fm_E / xm / xm;
        const Real fr = fr_E / xr / xr;
        *sigE_acc += weight * (fl + static_cast<Real>(4.0) * fm + fr);
      }

      {
        const Real fl = fl_E * fl_ni / xl / xl;
        const Real fm = fm_E * fm_ni / xm / xm;
        const Real fr = fr_E * fr_ni / xr / xr;
        sig_acc += weight * (fl + static_cast<Real>(4.0) * fm + fr);
      }

      {
        const Real fl = fl_E * fl_ni * fl_nu / xl / xl;
        const Real fm = fm_E * fm_ni * fm_nu / xm / xm;
        const Real fr = fr_E * fr_ni * fr_nu / xr / xr;
        signu_acc += weight * (fl + static_cast<Real>(4.0) * fm + fr);
      }

      if (xr >= (Ulimit - static_cast<Real>(10.0) * epsilon)) {
        break;
      }
    }
    return true;
  };

  // Integrate each photoionization band starting from its respective threshold frequency nu0.
  if (!integrate_band(nu0_HI, 0, &out.intSigE, out.intSigESigHI, out.intSigESigHInu)) {
    return false;
  }
  if (!integrate_band(nu0_HeI, 1, nullptr, out.intSigESigHeI, out.intSigESigHeInu)) {
    return false;
  }
  if (!integrate_band(nu0_HeII, 2, nullptr, out.intSigESigHeII, out.intSigESigHeIInu)) {
    return false;
  }

  return true;
}

#if !defined(ENZO_FLD_COMMON_PURE_CORE) && defined(TRANSFER)

// Validates (Dim, Face) against rank and allocates/populates the face boundary buffer
// BdryVals[Dim][Face] (size = prod(LocDims[0..rank-1]) / LocDims[Dim]) for gFLDProblem and
// gFLDSplit SetupBoundary callers. Frees any prior allocation at BdryVals[Dim][Face], fills
// uniformly with *BdryData when BdryConst != 0 or copies elementwise otherwise, and calls
// ENZO_VFAIL attributing caller on invalid Dim/Face. Host-side setup; caller owns the
// allocated buffer in the solver's scaled boundary units.
inline int SetupBoundaryFace(int rank, const int LocDims[], Real *BdryVals[3][2], int Dim, int Face,
                             int BdryConst, const Real *BdryData, const char *caller) {
  if ((Dim < 0) || (Dim >= rank)) {
    enzo::print(stderr, "SetupBoundary: Dim {} out of bounds.\n", Dim);
    ENZO_VFAIL("Error in {}", caller);
  }
  if ((Face != 0) && (Face != 1)) {
    enzo::print(stderr, "SetupBoundary: Face {} != {{0,1}}.\n", Face);
    ENZO_VFAIL("Error in {}", caller);
  }

  int size = 1;
  for (int i = 0; i < rank; ++i) {
    size *= LocDims[i];
  }
  const int facesize = size / LocDims[Dim];

  if (BdryVals[Dim][Face] != NULL) {
    delete[] BdryVals[Dim][Face];
  }
  BdryVals[Dim][Face] = new Real[facesize];

  if (BdryConst) {
    for (int index = 0; index < facesize; ++index) {
      BdryVals[Dim][Face][index] = *BdryData;
    }
  } else {
    for (int index = 0; index < facesize; ++index) {
      BdryVals[Dim][Face][index] = BdryData[index];
    }
  }
  return SUCCESS;
}

// Queries unew for active local dimensions (Nx, Ny, Nz), component count (Nvar), and ghost
// widths (ghXl..ghZr), then verifies exact matches against LocDims, the expected 2 + Nchem
// variable layout (radiation energy, gas energy correction, Nchem species), and ArrDims.
// Aborts via ENZO_FAIL on any mismatch before time-step norm loops index into uold/unew.
inline void ValidateTimeStepVectorDims(EnzoVector *unew, const int LocDims[3], const int ArrDims[3],
                                       int Nchem, int &Nx, int &Ny, int &Nz, int &Nvar, int &ghXl,
                                       int &ghXr, int &ghYl, int &ghYr, int &ghZl, int &ghZr) {
  unew->size(&Nx, &Ny, &Nz, &Nvar, &ghXl, &ghXr, &ghYl, &ghYr, &ghZl, &ghZr);
  if (Nx != LocDims[0]) {
    ENZO_FAIL("ComputeTimeStep error: x0 vector dims do not match");
  }
  if (Ny != LocDims[1]) {
    ENZO_FAIL("ComputeTimeStep error: x1 vector dims do not match");
  }
  if (Nz != LocDims[2]) {
    ENZO_FAIL("ComputeTimeStep error: x2 vector dims do not match");
  }
  if (Nvar != (2 + Nchem)) {
    ENZO_FAIL("ComputeTimeStep error: nspecies dims do not match");
  }
  if ((Nx + ghXl + ghXr) != ArrDims[0]) {
    ENZO_FAIL("ComputeTimeStep error: x0 vector sizes do not match");
  }
  if ((Ny + ghYl + ghYr) != ArrDims[1]) {
    ENZO_FAIL("ComputeTimeStep error: x1 vector sizes do not match");
  }
  if ((Nz + ghZl + ghZr) != ArrDims[2]) {
    ENZO_FAIL("ComputeTimeStep error: x2 vector sizes do not match");
  }
}

// Starts global normalized relative-change error norms glob_est[0..Nvar-1] for radiation
// energy (0), gas energy correction (1), and chemistry species (2..Nchem+1). Each component
// is weighted by dtfactor[c] (huge_number disables component c) and floor atol; dtnorm > 0
// accumulates an Lp sum (normalized in FinishComponentNormEstimatesAsync), while
// dtnorm <= 0 computes an Linf max. Decomposed domains (GlobDims product > local active
// cell count) launch a non-blocking MPI_Iallreduce on red_handle.
inline void StartComponentNormEstimatesAsync(
    EnzoVector *uold, EnzoVector *unew, const Real *eh, Real ecScale, const Real *dtfactor,
    Real atol, Real dtnorm, int Nx, int Ny, int Nz, int Nvar, int ghXl, int ghXr, int ghYl,
    int ghYr, int ghZl, const int GlobDims[3], std::vector<Real> &glob_est,
    [[maybe_unused]] enzo::mpi::AsyncReduction<Real> &red_handle) {
  const int x0len = Nx + ghXl + ghXr;
  const int x1len = Ny + ghYl + ghYr;
  std::vector<Real> loc_est(static_cast<std::size_t>(Nvar), static_cast<Real>(0.0));

  // Accumulate per-component error weighted by dtf * (sqrt(|new * old|) + atol); a
  // dtf == huge_number sentinel disables that component's timestep constraint.
  auto accum_rel_pair = [&](int comp, Real dtf) {
    if (dtf == huge_number) {
      return;
    }
    const Real *old_data = uold->GetData(comp);
    const Real *new_data = unew->GetData(comp);
    Real acc = static_cast<Real>(0.0);
    for (int k = ghZl; k < Nz + ghZl; ++k) {
      for (int j = ghYl; j < Ny + ghYl; ++j) {
        for (int i = ghXl; i < Nx + ghXl; ++i) {
          const int idx = (k * x1len + j) * x0len + i;
          const Real w = dtf * (std::sqrt(std::fabs(new_data[idx] * old_data[idx])) + atol);
          const Real tmp = std::fabs((new_data[idx] - old_data[idx]) / w);
          if (dtnorm > static_cast<Real>(0.0)) {
            acc += enzo::pow(tmp, dtnorm);
          } else if (tmp > acc) {
            acc = tmp;
          }
        }
      }
    }
    loc_est[static_cast<std::size_t>(comp)] = acc;
  };

  // Radiation energy (0) and species (2..Nvar-1) compare unew against uold; the gas energy
  // correction ec (1) scales fluid energy eh (total or internal per DualEnergyFormalism)
  // by 1/ecScale so both denominator terms share ec's scaled units.
  accum_rel_pair(0, dtfactor[0]);
  if (dtfactor[1] != huge_number) {
    const Real *ec = unew->GetData(1);
    Real acc = static_cast<Real>(0.0);
    for (int k = ghZl; k < Nz + ghZl; ++k) {
      for (int j = ghYl; j < Ny + ghYl; ++j) {
        for (int i = ghXl; i < Nx + ghXl; ++i) {
          const int idx = (k * x1len + j) * x0len + i;
          const Real w = dtfactor[1] * (std::fabs(ec[idx] + eh[idx] / ecScale) + atol);
          const Real tmp = std::fabs(ec[idx] / w);
          if (dtnorm > static_cast<Real>(0.0)) {
            acc += enzo::pow(tmp, dtnorm);
          } else if (tmp > acc) {
            acc = tmp;
          }
        }
      }
    }
    loc_est[1] = acc;
  }
  for (int l = 2; l < Nvar; ++l) {
    accum_rel_pair(l, dtfactor[l]);
  }

  // Single-grid domains copy loc_est directly without MPI; multi-rank domains start a
  // non-blocking MPI_Iallreduce (SUM for Lp, MAX for Linf) finished by the caller.
  glob_est.assign(static_cast<std::size_t>(Nvar), static_cast<Real>(0.0));
#ifdef USE_MPI
  const int Nglobal = GlobDims[0] * GlobDims[1] * GlobDims[2];
  if (Nglobal == Nx * Ny * Nz) {
    glob_est = loc_est;
  } else {
    red_handle.start_allreduce(loc_est.data(), glob_est.data(), enzo::mpi_count(Nvar),
                               (dtnorm > static_cast<Real>(0.0)) ? MPI_SUM : MPI_MAX,
                               MPI_COMM_WORLD);
  }
#else
  glob_est = loc_est;
#endif
}

// Waits for the MPI_Iallreduce launched on red_handle. For Lp norms (dtnorm > 0), divides
// each component sum by the global active cell count (product of GlobDims) and takes the
// (1/dtnorm) root; Linf max norms (dtnorm <= 0) require no rescaling.
inline void FinishComponentNormEstimatesAsync(std::vector<Real> &glob_est, int Nvar, Real dtnorm,
                                              const int GlobDims[3],
                                              enzo::mpi::AsyncReduction<Real> &red_handle) {
  red_handle.wait();
  const int Nglobal = GlobDims[0] * GlobDims[1] * GlobDims[2];
  if (dtnorm > static_cast<Real>(0.0)) {
    for (int l = 0; l < Nvar; ++l) {
      glob_est[static_cast<std::size_t>(l)] /= Nglobal;
      glob_est[static_cast<std::size_t>(l)] =
          enzo::pow(glob_est[static_cast<std::size_t>(l)], static_cast<Real>(1.0) / dtnorm);
    }
  }
}

// Synchronous convenience wrapper around StartComponentNormEstimatesAsync and
// FinishComponentNormEstimatesAsync using a local AsyncReduction<Real> handle.
// Populates glob_est[0..Nvar-1] in place before returning.
inline void ComputeComponentNormEstimates(EnzoVector *uold, EnzoVector *unew, const Real *eh,
                                          Real ecScale, const Real *dtfactor, Real atol,
                                          Real dtnorm, int Nx, int Ny, int Nz, int Nvar, int ghXl,
                                          int ghXr, int ghYl, int ghYr, int ghZl,
                                          const int GlobDims[3], std::vector<Real> &glob_est) {
  enzo::mpi::AsyncReduction<Real> red_handle;
  StartComponentNormEstimatesAsync(uold, unew, eh, ecScale, dtfactor, atol, dtnorm, Nx, Ny, Nz,
                                   Nvar, ghXl, ghXr, ghYl, ghYr, ghZl, GlobDims, glob_est,
                                   red_handle);
  FinishComponentNormEstimatesAsync(glob_est, Nvar, dtnorm, GlobDims, red_handle);
}

#endif  // !ENZO_FLD_COMMON_PURE_CORE && TRANSFER

}  // namespace fld
}  // namespace enzo

#endif  // ENZO_ENZO_FLD_COMMON_H_
