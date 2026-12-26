/***********************************************************************
/
/  INITIALIZE THE MULTI-SPECIES RATES
/
/  written by: Daniel R. Reynolds
/  date:       January 2011
/  modified1:
/
/  PURPOSE:
/    For isothermal runs, this routine freezes all cooling/chemistry
/    rates to the current temperature, through modifying the CoolData
/    and RateData rate tables to hold a constant value.  This routine
/    assumes that the user has a homogeneous temperature field, given
/    using the first active grid cell in the first local grid on this
/    MPI process.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "phys_constants.h"

/* function prototypes */
int InitializeRateData(FLOAT Time);

// Freezes every populated CoolData and RateData lookup table to a single temperature-
// interpolated constant so isothermal or fixed-rate simulations use uniform rates across
// [TemperatureStart, TemperatureEnd]. Temperature is sampled from the first active cell of
// the first rank-local level-0 grid, assuming a spatially homogeneous initial state.
//
// Governing physics and units:
//   - Specific internal energy eint (erg g^-1) is converted by vUnit^2 (subtracting bulk
//     kinetic energy when DualEnergyFormalism is off).
//   - Species densities (HI, HeI, HeII, plus residual HII and HeIII scaled by
//     CoolData.HydrogenFractionByMass) remain in code density units; rho / num_density cancels
//     density units when forming mean molecular weight mu, giving
//     T = max((Gamma - 1) * mu * mh * eint / kboltz, 1 K).
//   - Each table is linearly interpolated in ln(T) across nbins uniformly spaced log bins.
//
// Algorithm steps:
//   Step 1: Ensure CoolData tables are initialized, obtain units at Time, and locate a
//           rank-local level-0 grid with host-resident baryon data.
//   Step 2: Locate the first active cell index idx and evaluate eint, mu, and Temp (K).
//   Step 3: Compute the bracketing log-temperature indices [idx0, idx1] and weight Tfac.
//   Step 4: Overwrite every non-null single- and multi-column table in CoolData and RateData
//           (5 columns for HDcool; 7 columns for k13dd) with its interpolated constant.
//
// MPI / OpenMP / GPU invariants:
//   - Host-only routine requiring RequireOnHost(kBaryons, kReadOnly) on the sampled grid.
//   - Mutates global CoolData and RateData tables independently per MPI rank with no
//     collective communication or internal OpenMP loops.
int FreezeRateData(FLOAT Time, HierarchyEntry &TopGrid) {
  // Step 1: Ensure rate tables exist, compute unit factors at Time, and find a local grid.
  // ensure that CoolData object has been set up
  if (CoolData.ceHI == NULL)
    if (InitializeRateData(Time) == FAIL)
      ENZO_FAIL("Error in InitializeRateData.");

  // get current units
  double mUnit = 1;
  Real dUnit = 1, lUnit = 1, TUnit = 1, tUnit = 1, vUnit = 1;
  if (GetUnits(&dUnit, &lUnit, &TUnit, &tUnit, &vUnit, &mUnit, Time) == FAIL)
    ENZO_FAIL("Error in GetUnits.\n");

  // Find a TopLevel grid owned by this processor, to compute temperature
  HierarchyEntry *ThisGrid = &TopGrid;
  int i, foundgrid = 0;
  for (; ThisGrid != NULL; ThisGrid = ThisGrid->NextGridThisLevel) {
    if (MyProcessorNumber == ThisGrid->GridData->ReturnProcessorNumber()) {
      foundgrid = 1;
      break;
    }
  }
  if (foundgrid == 0)
    ENZO_FAIL("FreezeRateData could not find a level 0 grid!");

  ThisGrid->GridData->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  // Step 2: Locate the first active cell (idx) on this grid and compute specific
  // internal energy, mean molecular weight, and gas temperature (K).
  int rank = ThisGrid->GridData->GetGridRank();
  int ghZl = (rank > 2) ? NumberOfGhostZones : 0;
  int ghYl = (rank > 1) ? NumberOfGhostZones : 0;
  int ghXl = NumberOfGhostZones;
  int n3[] = {1, 1, 1};
  for (int dim = 0; dim < rank; dim++)
    n3[dim] =
        ThisGrid->GridData->GetGridEndIndex(dim) - ThisGrid->GridData->GetGridStartIndex(dim) + 1;
  int idx = (ghZl * (n3[1] + 2 * ghYl) + ghYl) * (n3[0] + 2 * ghXl) + ghXl;

  //    compute the internal energy
  Real eint;
  if (DualEnergyFormalism) {  // get internal energy
    Real *eint_ = ThisGrid->GridData->AccessGasEnergy();
    if (eint_ == NULL)
      ENZO_FAIL("Could not access internal energy field!");
    eint = eint_[idx] * vUnit * vUnit;
  } else {  // must compute internal energy from total energy
    Real *etot_ = ThisGrid->GridData->AccessTotalEnergy();
    if (etot_ == NULL)
      ENZO_FAIL("Could not access total energy field!");
    Real *vx_ = ThisGrid->GridData->AccessVelocity1();
    Real *vy_ = ThisGrid->GridData->AccessVelocity2();
    Real *vz_ = ThisGrid->GridData->AccessVelocity3();
    eint = vUnit * vUnit *
           (etot_[idx] - 0.5 * (vx_[idx] * vx_[idx] + vy_[idx] * vy_[idx] + vz_[idx] * vz_[idx]));
  }

  //    compute the number density
  Real *rho_ = ThisGrid->GridData->AccessDensity();
  if (rho_ == NULL)
    ENZO_FAIL("Could not access Density field!");
  Real rho = rho_[idx];
  Real *HI_ = ThisGrid->GridData->AccessHIDensity();
  if (HI_ == NULL)
    ENZO_FAIL("Could not access Density field!");
  Real HI = HI_[idx];
  Real *HeI_ = ThisGrid->GridData->AccessHeIDensity();
  Real HeI = (HeI_ == NULL) ? 0.0 : HeI_[idx];
  Real *HeII_ = ThisGrid->GridData->AccessHeIIDensity();
  Real HeII = (HeII_ == NULL) ? 0.0 : HeII_[idx];
  Real nHI = HI;
  Real nHII = (rho * CoolData.HydrogenFractionByMass - nHI);
  Real nHeI = HeI;
  Real nHeII = HeII;
  Real nHeIII = (rho * (1.0 - CoolData.HydrogenFractionByMass) - nHeI - nHeII);
  Real ne = nHII + nHeII / 4.0 + nHeIII / 2.0;
  Real num_density = 0.25 * (nHeI + nHeII + nHeIII) + nHI + nHII + ne;

  //    put the temperature together
  Real mu = rho / num_density;
  Real Temp = enzo::max((Gamma - 1.0) * mu * mh * eint / kboltz, 1.0);

  // Step 3: Bracket ln(Temp) inside [lTempS, lTempE] and compute linear interpolation weight.
  // find 0-based temperature bin [idx0, idx1] in [0, nbins - 1]
  const int nbins = CoolData.NumberOfTemperatureBins;
  if (nbins < 2) {
    ENZO_FAIL("FreezeRateData requires CoolData.NumberOfTemperatureBins >= 2.");
  }
  const Real lTempS = enzo::log(CoolData.TemperatureStart);
  const Real lTempE = enzo::log(CoolData.TemperatureEnd);
  const Real dlTemp = (lTempE - lTempS) / static_cast<Real>(nbins - 1);
  const Real lTemp = enzo::min(enzo::max(enzo::log(Temp), lTempS), lTempE);
  const int idx0 = enzo::min(nbins - 2, enzo::max(0, static_cast<int>((lTemp - lTempS) / dlTemp)));
  const int idx1 = idx0 + 1;
  const Real Tl = lTempS + static_cast<Real>(idx0) * dlTemp;
  const Real Tr = lTempS + static_cast<Real>(idx1) * dlTemp;
  const Real Tfac = enzo::min(Real(1.0), enzo::max(Real(0.0), (lTemp - Tl) / (Tr - Tl)));

  auto freeze_table = [&](Real *tab, int ncols = 1) {
    if (tab == NULL) {
      return;
    }
    for (int col = 0; col < ncols; ++col) {
      Real *col_ptr = tab + col * nbins;
      const Real rate = col_ptr[idx0] + (col_ptr[idx1] - col_ptr[idx0]) * Tfac;
      for (i = 0; i < nbins; ++i) {
        col_ptr[i] = rate;
      }
    }
  };

  // Step 4: Replace all cooling and chemistry table entries with the interpolated constant.
  // update all rate tables to use fixed values for this temperature
  freeze_table(CoolData.ceHI);
  freeze_table(CoolData.ceHeI);
  freeze_table(CoolData.ceHeII);
  freeze_table(CoolData.ciHI);
  freeze_table(CoolData.ciHeI);
  freeze_table(CoolData.ciHeIS);
  freeze_table(CoolData.ciHeII);
  freeze_table(CoolData.reHII);
  freeze_table(CoolData.reHeII1);
  freeze_table(CoolData.reHeII2);
  freeze_table(CoolData.reHeIII);
  freeze_table(CoolData.brem);
  freeze_table(CoolData.hyd01k);
  freeze_table(CoolData.h2k01);
  freeze_table(CoolData.vibh);
  freeze_table(CoolData.roth);
  freeze_table(CoolData.rotl);
  freeze_table(CoolData.GP99LowDensityLimit);
  freeze_table(CoolData.GP99HighDensityLimit);
  freeze_table(CoolData.HDlte);
  freeze_table(CoolData.HDlow);
  // HDcool stores 5 density-dependent columns contiguous in blocks of nbins entries.
  freeze_table(CoolData.HDcool, 5);
  freeze_table(CoolData.cieco);
  freeze_table(CoolData.GAHI);
  freeze_table(CoolData.GAH2);
  freeze_table(CoolData.GAHe);
  freeze_table(CoolData.GAHp);
  freeze_table(CoolData.GAel);

  // Freeze RateData chemistry coefficients (k1..k56); k13dd holds 7 density-dependent
  // columns for H2 collisional dissociation.
  freeze_table(RateData.k1);
  freeze_table(RateData.k2);
  freeze_table(RateData.k3);
  freeze_table(RateData.k4);
  freeze_table(RateData.k5);
  freeze_table(RateData.k6);
  freeze_table(RateData.k7);
  freeze_table(RateData.k8);
  freeze_table(RateData.k9);
  freeze_table(RateData.k10);
  freeze_table(RateData.k11);
  freeze_table(RateData.k12);
  freeze_table(RateData.k13);
  freeze_table(RateData.k13dd, 7);
  freeze_table(RateData.k14);
  freeze_table(RateData.k15);
  freeze_table(RateData.k16);
  freeze_table(RateData.k17);
  freeze_table(RateData.k18);
  freeze_table(RateData.k19);
  freeze_table(RateData.k20);
  freeze_table(RateData.k21);
  freeze_table(RateData.k22);
  freeze_table(RateData.k23);
  freeze_table(RateData.k50);
  freeze_table(RateData.k51);
  freeze_table(RateData.k52);
  freeze_table(RateData.k53);
  freeze_table(RateData.k54);
  freeze_table(RateData.k55);
  freeze_table(RateData.k56);

  return SUCCESS;
}
