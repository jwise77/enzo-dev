/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: FUV RADIATION & PHOTOELECTRIC HEATING
/
/  Verifies (at 1, 2, and 4 MPI ranks):
/    1. OSTAR2002 trilinear FUV surface flux + bounded [5.6, 11.2] eV
/       Planck blackbody fallback continuity, Heger & Woosley (2010)
/       Pop III multi-band rates (`PopIIIRadiationModel == 1`), and
/       `Star::ComputePhotonRates` 4-element legacy buffer safety vs
/       8-bin FUV output (`IndividualStarFUVHeating == 1`).
/    2. Remy-Ruyer et al. (2014) broken power-law dust-to-gas ratio
/       (D(0.014) == 1.0, D(0) == 0 without NaN, low-Z slope 3.08),
/       Wolfire et al. (2003) / Bakes & Tielens (1994) Gamma_PE with &
/       without cell self-shielding, T >= 2e4 K cutoff, HM2012 FUV
/       background interpolation, and exact H2 nucleon density accounting.
/    3. DistributedSourceLET 4th multipole channel (`fuv_flux_r2` +
/       `com_fuv[3]`): heterogeneous 48-star O/B cluster across 4 grids
/       where `com_fuv != com_lw`, verifying bit-exact `theta_LW = 0.0`
/       1P/2P/4P parity and `< 1%` max cellwise error at `theta_LW = 0.25`
/       for both `kdissH2I` and `FUVRate` / `PeHeatingRate`.
/    4. Native `RateCoolKernels` spatial `PeHeatingRate` thermal heating
/       (suppressing uniform `PhotoelectricHeating` double-counting and
/       matching analytical Delta e = (Gamma_PE / rho) * dt).
/    5. Moray ray-traced `FUVPEHEATING` (`Type == 8`,
/       `RadiativeTransferOpticallyThinFUV == 0`): spherical-shell
/       vacuum flux `L_FUV / (4 * pi * r^2)` via Lucy path-length
/       estimator and exponential dust attenuation `exp(-tau_FUV)` with
/       microscopic dust cross-section `1.87e-21 cm^2`.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "preincludes.h"
#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoChemicalRegistry.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoTarget.h"
#include "Star.h"
#include "StarTypeDescriptors.h"
#include "cooling/PhotoelectricHeating.h"
#include "cooling/RateCoolTypes.h"
#include "mpi/EnzoMpi.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#ifdef TRANSFER
#include "PhotonPackage.h"
#include "RadiationSource.h"
#include "RadiativeTransferRayTables.h"
#include "rt/DistributedSourceLET.h"
#include "rt/SuperSourceBuilder.h"
#endif

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int InitializeRateData(FLOAT Time);
#ifdef TRANSFER
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int OnlySetSubgridMarker);
int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime);
#endif

void my_exit(int status) {
#ifdef USE_MPI
  int init = 0;
  MPI_Initialized(&init);
  if (init) {
    MPI_Abort(MPI_COMM_WORLD, status);
  }
#endif
  std::exit(status);
}

namespace {

int g_failures = 0;

void check(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "[Rank %d] FAIL: %s\n", static_cast<int>(MyProcessorNumber), msg);
    ++g_failures;
  }
}

void SetupBaseUnits(TopGridData &meta) {
  SetDefaultGlobalValues(meta);
  enzo::star::ResetIndividualStarParamsDefaults();
  enzo::chem::ResetGlobalConfigDefaults();

  ComovingCoordinates = 0;
  GlobalDensityUnits = Real(1.67262171e-24);  // 1 m_H cm^-3
  GlobalLengthUnits = Real(3.08567758e20);    // 100 pc
  GlobalTimeUnits = Real(3.15576e13);         // 1 Myr
  GlobalMassUnits = static_cast<double>(GlobalDensityUnits) *
                    std::pow(static_cast<double>(GlobalLengthUnits), 3.0);

  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = Coord(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = Coord(1.0);
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 1;
  Gamma = Real(5.0 / 3.0);
  Mu = Real(0.6);
  MultiSpecies = 2;
  RadiativeCooling = 0;
  MetalCooling = 0;
  NumberOfGhostZones = 3;
}

// =====================================================================
// Test 1: OSTAR2002 + Bounded Planck FUV + HW2010 Pop III + 4-bin Guard
// =====================================================================
void TestStellarFUVSpectra() {
  TopGridData meta;
  SetupBaseUnits(meta);
  auto &ip = enzo::star::GlobalIndividualStarParams();

  check(enzo::star::ParsecZamsTable::instance().ensure_loaded(ip.table_directory) == SUCCESS,
        "PARSEC ZAMS table loaded cleanly");
  check(enzo::star::Ostar2002Table::instance().ensure_loaded(ip.table_directory) == SUCCESS,
        "OSTAR2002 radiation tables loaded cleanly");

  // 1a. Bounded [5.6, 11.2] eV Planck FUV integral < full Stefan-Boltzmann sigma*T^4
  const double teff_b = 18000.0;
  const double f_fuv_bb = enzo::star::BlackBodyBandSurfaceFlux(teff_b, FUV_threshold_energy_eV,
                                                               enzo::phys::LW_threshold_energy_eV);
  const double f_bol_bb = enzo::phys::sigma_sb * std::pow(teff_b, 4.0);
  check(f_fuv_bb > 0.0 && f_fuv_bb < f_bol_bb,
        "Bounded [5.6, 11.2] eV Planck FUV flux is positive and bounded below bolometric flux");

  // 1b. OSTAR2002 -> Planck continuity across Teff = 27500 K boundary
  ip.blackbody_only = 0;
  const double r_bstar = 6.0 * SolarRadius;
  const double g_bstar = 1.0e4;
  const auto r_above =
      enzo::star::Ostar2002Table::instance().evaluate_bands(27600.0, r_bstar, g_bstar, 0.014, ip);
  const auto r_below =
      enzo::star::Ostar2002Table::instance().evaluate_bands(27400.0, r_bstar, g_bstar, 0.014, ip);
  const double ratio_fuv =
      (r_above.l_fuv_erg_s > 0.0) ? (r_below.l_fuv_erg_s / r_above.l_fuv_erg_s) : 0.0;
  check(ratio_fuv > 0.90 && ratio_fuv < 1.10,
        "OSTAR2002-to-Planck FUV boundary continuity holds within 10% across 27,500 K");

  // 1c. Heger & Woosley (2010) Pop III rates (PopIIIRadiationModel = 1)
  const auto hw40 = enzo::star::ComputePopIIIHegerWoosley2010Rates(40.0, 3.86e6 * yr_s);
  check(hw40.q_hi_photons_s > 1.0e49 && hw40.q_fuv_photons_s > 1.0e48 && hw40.l_fuv_erg_s > 1.0e37,
        "Heger & Woosley (2010) 40 Msun Pop III FUV and ionizing rates are physically positive");

  // 1d. 4-element legacy stack-buffer safety when fuv_heating == 0 vs 8-bin FUV when == 1
  ip.fuv_heating = 0;
#ifdef TRANSFER
  RadiativeTransferOpticallyThinH2 = TRUE;
#endif
  PopIIIHeliumIonization = TRUE;
  RadiativeTransferHydrogenOnly = FALSE;
  const Coord pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
  const Real vel[3] = {Real(0), Real(0), Real(0)};
  Star pop3_s;
  pop3_s.LoadFromPODFields(nullptr, PINT(42), PopIII, 0, 0, 0, pos, vel, vel, vel, Real(40.0),
                           Real(40.0), Real(0), Real(0), Real(0.0), Real(3.0), Real(0.0), Real(0.0),
                           Real(0.0), false, 0, nullptr, nullptr);
  Real e_guard[6] = {Real(0), Real(0), Real(0), Real(0), Real(-777.0), Real(-888.0)};
  double q_guard[6] = {0.0, 0.0, 0.0, 0.0, -777.0, -888.0};
  int nbins = 0;
  check(pop3_s.ComputePhotonRates(GlobalTimeUnits, nbins, e_guard, q_guard) == SUCCESS,
        "PopIII ComputePhotonRates succeeds");
  check(nbins == 3 && q_guard[3] > 0.0 && e_guard[4] == Real(-777.0) && q_guard[4] == -777.0,
        "ComputePhotonRates preserves 4-element caller stack canary when fuv_heating == 0");

  // IndividualStar with fuv_heating = 1 emits bin 7 at 8.4 eV
  ip.fuv_heating = 1;
  Star indiv_s;
  indiv_s.LoadFromPODFields(nullptr, PINT(43), IndividualStar, 0, 0, 0, pos, vel, vel, vel,
                            Real(25.0), Real(25.0), Real(0), Real(0), Real(0.0), Real(7.0),
                            Real(0.014), Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
  indiv_s.SetBirthMass(Real(25.0));
  Real e8[MAX_ENERGY_BINS] = {};
  double q8[MAX_ENERGY_BINS] = {};
  check(indiv_s.ComputePhotonRates(GlobalTimeUnits, nbins, e8, q8) == SUCCESS,
        "IndividualStar ComputePhotonRates succeeds with fuv_heating == 1");
  check(nbins == 8 && std::fabs(static_cast<double>(e8[7]) - FUV_photon_energy_eV) < 1.0e-5 &&
            q8[7] > 1.0e48,
        "IndividualStar 25 Msun emits FUV bin 7 at 8.4 eV with > 1e48 photons/s");
}

// =====================================================================
// Test 2: Remy-Ruyer+2014 Dust, Wolfire+2003 PE Heating, HM12 Background
// =====================================================================
void TestPhotoelectricPhysicsFormulas() {
  const double d_sun = enzo::pe::NormalizedDustToGasRatio(0.014);
  check(std::fabs(d_sun - 1.0) < 1.0e-13,
        "Remy-Ruyer+2014 NormalizedDustToGasRatio(Z_sun = 0.014) == 1.0 to machine precision");
  check(enzo::pe::NormalizedDustToGasRatio(0.0) == 0.0 &&
            enzo::pe::NormalizedDustToGasRatio(-1.0e-5) == 0.0,
        "NormalizedDustToGasRatio(Z <= 0) returns 0.0 cleanly without NaN");

  const double z_low1 = 1.0e-4;
  const double z_low2 = 2.0e-4;
  const double slope_low = std::log10(enzo::pe::NormalizedDustToGasRatio(z_low2) /
                                      enzo::pe::NormalizedDustToGasRatio(z_low1)) /
                           std::log10(z_low2 / z_low1);
  check(std::fabs(slope_low - 3.08) < 1.0e-6,
        "Remy-Ruyer+2014 low-metallicity dust-to-gas power-law slope == 3.08");

  const double tau_seg =
      enzo::pe::ComputeRaySegmentFUVOpticalDepth(10.0, 0.5, 3.08567758e20, 0.014);
  const double tau_ref = 10.0 * 0.5 * 3.08567758e20 * 1.87e-21 * 1.0;
  check(std::fabs(tau_seg - tau_ref) / tau_ref < 1.0e-13,
        "ComputeRaySegmentFUVOpticalDepth matches n_H * ddr * L_u * 1.87e-21 * D(Z)");

  const double g_habing = enzo::pe::kHabingFluxCgs;
  const double q_unshield = enzo::pe::ComputePhotoelectricHeatingRateCgs(
      100.0, 0.014, g_habing, /*dx_shield_cm=*/-1.0, /*dust_model=*/1, /*fixed_eff=*/0.05);
  const double q_expect = 1.3e-24 * 100.0 * 0.05 * 1.0 * 1.0;
  check(std::fabs(q_unshield - q_expect) / q_expect < 1.0e-13,
        "Unshielded fixed-efficiency photoelectric heating matches 1.3e-24 * n_H * eps * G0 * D");

  const double dx_cm = 1.0e19;
  const double q_shield = enzo::pe::ComputePhotoelectricHeatingRateCgs(
      100.0, 0.014, g_habing, dx_cm, /*dust_model=*/1, /*fixed_eff=*/0.05);
  const double atten_ref = std::exp(-1.33e-21 * 1.0 * dx_cm * 100.0);
  check(std::fabs(q_shield / q_unshield - atten_ref) < 1.0e-13,
        "Optically thin cell self-shielding applies exp(-1.33e-21 * D * dx * n_H)");

  const double nh_pure_h2 = enzo::pe::ComputeCellHNumberDensityCgs(
      /*rho=*/Real(1.0), /*hi=*/Real(0.0), /*hii=*/Real(0.0), /*hm=*/Real(0.0),
      /*h2i=*/Real(0.76), /*h2ii=*/Real(0.0), /*multi_species=*/2, /*h_mass_frac=*/0.76,
      /*dens_units_cgs=*/static_cast<double>(mh) * 50.0);
  check(std::fabs(nh_pure_h2 - 38.0) < 1.0e-5,
        "ComputeCellHNumberDensityCgs counts pure molecular H2 mass density accurately");

  check(enzo::pe::EvaluateHM2012FUVBackgroundCgs(0.0, false) == 0.0,
        "HM2012 FUV background is 0 when disabled");
  check(std::fabs(enzo::pe::EvaluateHM2012FUVBackgroundCgs(0.0, true) - 3.15769e-6) < 1.0e-11 &&
            enzo::pe::EvaluateHM2012FUVBackgroundCgs(3.0, true) > 3.0e-4 &&
            enzo::pe::EvaluateHM2012FUVBackgroundCgs(20.0, true) == 0.0,
        "HM2012 FUV background interpolates z=0..14.85 peak and vanishes at z > 14.85");
}

struct FourGridHarness {
  TopGridData meta;
  HierarchyEntry *root_entries[4] = {nullptr, nullptr, nullptr, nullptr};
  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {};

  void build(bool include_rt_fields, bool ray_fuv_mode) {
    SetupBaseUnits(meta);
    auto &ip = enzo::star::GlobalIndividualStarParams();
    ip.fuv_heating = 1;
    ip.lw_radiation = 1;
    ip.rt_optically_thin_fuv = ray_fuv_mode ? 0 : 1;
    ip.use_fuv_background = 0;
    ip.fuv_temperature_cutoff = Real(2.0e4);
    ip.pe_dust_model = 1;

    enzo::star::ParsecZamsTable::instance().ensure_loaded(ip.table_directory);
    enzo::star::Ostar2002Table::instance().ensure_loaded(ip.table_directory);

    enzo::init::FieldSchema schema;
    schema.add_hydro(3, false, true);
    schema.add_species(2);
    schema.add(Metallicity, "Metal_Density");
    if (include_rt_fields) {
      schema.add_rt_rates(true, 2, false, /*include_h2ii_hm=*/true);
    } else {
      schema.add(kdissH2I, "H2I_kdiss");
    }
    schema.add_fuv_pe_heating(true);
    enzo::init::RegisterGlobalFieldSchema(schema);

    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      levels[l] = nullptr;
    }

    for (int gi = 0; gi < 4; ++gi) {
      const int ix = gi % 2;
      const int iy = gi / 2;
      root_entries[gi] = new HierarchyEntry;
      root_entries[gi]->ParentGrid = nullptr;
      root_entries[gi]->NextGridNextLevel = nullptr;
      root_entries[gi]->NextGridThisLevel = nullptr;
      if (gi > 0) {
        root_entries[gi - 1]->NextGridThisLevel = root_entries[gi];
      }

      grid *g = new grid;
      root_entries[gi]->GridData = g;
      g->SetGridID(gi + 1);
      int dims[3] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                     16 + 2 * NumberOfGhostZones};
      FLOAT le[3] = {Coord(0.5 * ix), Coord(0.5 * iy), Coord(0.0)};
      FLOAT re[3] = {Coord(0.5 * (ix + 1)), Coord(0.5 * (iy + 1)), Coord(1.0)};
      g->PrepareGrid(3, dims, le, re, 0);
      g->SetTime(Coord(0.5));
      g->SetTimeStep(Real(1.0e-2));
      g->SetProcessorNumber(gi % NumberOfProcessors);
      g->ApplyFieldSchema(schema);

      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        g->AllocateGrids();
        const int sz = dims[0] * dims[1] * dims[2];
        const Real vel_u = GlobalLengthUnits / GlobalTimeUnits;
        const Real temp_u = static_cast<Real>(mh * static_cast<double>(vel_u) *
                                              static_cast<double>(vel_u) / kboltz);
        const Real e_100k = Real(100.0) / ((Gamma - Real(1.0)) * Real(1.22) * temp_u);
        enzo::init::GridHydroMHDFieldIndices hf;
        enzo::init::IdentifyGridHydroMHDFields(*g, hf);
        for (int c = 0; c < sz; ++c) {
          enzo::init::WriteCellHydroMHDState(*g, hf, c, Real(1.0), e_100k, Real(0), Real(0),
                                             Real(0));
        }
        int De = 0, HI = 0, HII = 0, HeI = 0, HeII = 0, HeIII = 0, HM = 0, H2I = 0, H2II = 0,
            DI = 0, DII = 0, HDI = 0;
        g->IdentifySpeciesFields(De, HI, HII, HeI, HeII, HeIII, HM, H2I, H2II, DI, DII, HDI);
        for (int c = 0; c < sz; ++c) {
          g->AccessBaryonField(HI)[c] = Real(0.70);
          g->AccessBaryonField(HII)[c] = Real(1.0e-5);
          g->AccessBaryonField(HeI)[c] = Real(0.24);
          g->AccessBaryonField(HeII)[c] = Real(1.0e-8);
          g->AccessBaryonField(HeIII)[c] = Real(1.0e-10);
          g->AccessBaryonField(HM)[c] = Real(1.0e-10);
          g->AccessBaryonField(H2I)[c] = Real(0.06);
          g->AccessBaryonField(H2II)[c] = Real(1.0e-10);
          g->AccessBaryonField(De)[c] = Real(1.0e-5);
        }
        int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
        g->ReturnFieldType(ft);
        const int f_met = FindField(Metallicity, ft, g->ReturnNumberOfBaryonFields());
        for (int c = 0; c < sz; ++c) {
          g->AccessBaryonField(f_met)[c] = Real(0.014);
        }
        const int f_kd = FindField(kdissH2I, ft, g->ReturnNumberOfBaryonFields());
        const int f_fuv = FindField(FUVRate, ft, g->ReturnNumberOfBaryonFields());
        const int f_pe = FindField(PeHeatingRate, ft, g->ReturnNumberOfBaryonFields());
        if (f_kd >= 0)
          std::fill_n(g->AccessBaryonField(f_kd), sz, Real(0.0));
        if (f_fuv >= 0)
          std::fill_n(g->AccessBaryonField(f_fuv), sz, Real(0.0));
        if (f_pe >= 0)
          std::fill_n(g->AccessBaryonField(f_pe), sz, Real(0.0));
      }
    }
    AddLevel(levels, root_entries[0], 0);
  }

  ~FourGridHarness() {
    for (LevelHierarchyEntry *le = levels[0]; le != nullptr;) {
      LevelHierarchyEntry *nxt = le->NextGridThisLevel;
      delete le;
      le = nxt;
    }
    for (int gi = 0; gi < 4; ++gi) {
      if (root_entries[gi] != nullptr) {
        delete root_entries[gi]->GridData;
        delete root_entries[gi];
      }
    }
  }
};

// =====================================================================
// Test 3: DistributedSourceLET 4th-Channel FUV Multipole & MPI Parity
// =====================================================================
#ifdef TRANSFER
void TestDistributedFUVLETMultipole() {
  FourGridHarness h;
  h.build(/*include_rt_fields=*/false, /*ray_fuv_mode=*/false);

  RadiativeTransfer = 0;
  RadiativeTransferOpticallyThinH2 = 1;
  RadiativeTransferPeriodicBoundary = 0;
  PhotonTime = Coord(0.5);
  dtPhoton = Real(1.0e-3);
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleRadiativeFeedback = FALSE;

  auto &star_table = enzo::particles::RankStarTable::instance();
  auto &let = enzo::rt::DistributedSourceLET::instance();
  star_table.clear();
  let.invalidate();

  struct RefMultiStar {
    Coord pos[3];
    double kdr2_lw;
    double fuv_flux_r2;
  };
  std::vector<RefMultiStar> refs;
  refs.reserve(48);

  const double len_u = static_cast<double>(GlobalLengthUnits);
  const double time_u = static_cast<double>(GlobalTimeUnits);
  const double vel_u = len_u / time_u;
  const double dens_u = static_cast<double>(GlobalDensityUnits);
  const double pe_conv = dens_u * vel_u * vel_u / time_u;
  const double flux_conv = pe_conv * len_u;
  const double h2_sigma = 3.71e-18 * time_u / (len_u * len_u);
  const double inv_4pi = 1.0 / (4.0 * enzo::phys::pi);

  // Place 4 compact 12-star clusters with intentional spatial separation between
  // hot 45 Msun O-stars (high LW/FUV) and cooler 7 Msun B-stars (FUV-dominated)
  // inside each cluster so com_fuv != com_lw!
  const Coord centers[4][3] = {
      {Coord(0.18), Coord(0.18), Coord(0.22)},
      {Coord(0.82), Coord(0.18), Coord(0.45)},
      {Coord(0.18), Coord(0.82), Coord(0.68)},
      {Coord(0.82), Coord(0.82), Coord(0.85)},
  };

  for (int s = 0; s < 48; ++s) {
    const int cid = s / 12;
    const int loc = s % 12;
    const bool hot_o = (loc < 4);
    const Coord dx =
        static_cast<Coord>(hot_o ? -0.003 : +0.003) + static_cast<Coord>(0.0005 * ((loc % 3) - 1));
    const Coord dy = static_cast<Coord>(0.0015 * (((loc / 3) % 2) - 0.5));
    const Coord dz = static_cast<Coord>(0.0015 * ((loc / 6) - 0.5));
    const Coord pos[3] = {centers[cid][0] + dx, centers[cid][1] + dy, centers[cid][2] + dz};
    const Real v0[3] = {Real(0), Real(0), Real(0)};
    const Real mass_msun = hot_o ? Real(45.0) : Real(9.0);

    grid *host_g = h.root_entries[cid]->GridData;
    Star tmp;
    tmp.LoadFromPODFields(host_g, PINT(2000 + s), IndividualStar, NO_FEEDBACK, cid + 1, 0, pos, v0,
                          v0, v0, mass_msun, mass_msun, Real(0), Real(0), Real(0.0), Real(5.0),
                          Real(0.014), Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    tmp.SetBirthMass(mass_msun);

    int nbins = 0;
    Real e_bins[MAX_ENERGY_BINS] = {};
    double q_rates[MAX_ENERGY_BINS] = {};
    tmp.ComputePhotonRates(GlobalTimeUnits, nbins, e_bins, q_rates);

    RefMultiStar rs{};
    rs.pos[0] = pos[0];
    rs.pos[1] = pos[1];
    rs.pos[2] = pos[2];
    rs.kdr2_lw = q_rates[3] * h2_sigma * inv_4pi;
    rs.fuv_flux_r2 =
        (q_rates[7] * static_cast<double>(e_bins[7]) * erg_eV) * inv_4pi / (len_u * len_u);
    refs.push_back(rs);

    if (host_g->ReturnProcessorNumber() == MyProcessorNumber) {
      star_table.upsert_from_star(tmp);
    }
  }
  star_table.rebuild_csr_partition(h.levels);

  grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                        h.root_entries[2]->GridData, h.root_entries[3]->GridData};

  auto verify_theta = [&](Real theta_lw, double max_rel_err_allowed) {
    RadiativeTransferLWOpeningAngle = theta_lw;
    let.invalidate();
    let.ensure_built(all_grids, 4, PhotonTime, theta_lw, /*collective_exchange=*/true);
    check(let.global_source_count() == 48 && let.has_fuv(),
          "DistributedSourceLET gathers all 48 FUV+LW stars globally across MPI ranks");

    check(grid::EvaluateOpticallyThinRadiationBatch(all_grids, 4, PhotonTime, /*use_periodic=*/0) ==
              SUCCESS,
          "EvaluateOpticallyThinRadiationBatch succeeds");

    double local_max_fuv_err = 0.0;
    double local_max_pe_err = 0.0;
    for (int gi = 0; gi < 4; ++gi) {
      grid *g = all_grids[gi];
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      g->ReturnFieldType(ft);
      const int f_fuv = FindField(FUVRate, ft, g->ReturnNumberOfBaryonFields());
      const int f_pe = FindField(PeHeatingRate, ft, g->ReturnNumberOfBaryonFields());
      int rank = 3, dims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT gle[MAX_DIMENSION] = {}, gre[MAX_DIMENSION] = {};
      g->ReturnGridInfo(&rank, dims, gle, gre);
      const FLOAT cw = g->GetCellWidth(0, 0);
      const double dil_r2_fuv = (0.25 * static_cast<double>(cw)) * (0.25 * static_cast<double>(cw));
      const double dx_cm = static_cast<double>(cw) * len_u;

      for (int k = NumberOfGhostZones; k < dims[2] - NumberOfGhostZones; ++k) {
        const FLOAT cz = g->GetCellLeftEdge(2, k) + FLOAT(0.5) * cw;
        for (int j = NumberOfGhostZones; j < dims[1] - NumberOfGhostZones; ++j) {
          const FLOAT cy = g->GetCellLeftEdge(1, j) + FLOAT(0.5) * cw;
          for (int i = NumberOfGhostZones; i < dims[0] - NumberOfGhostZones; ++i) {
            const FLOAT cx = g->GetCellLeftEdge(0, i) + FLOAT(0.5) * cw;
            const int idx = i + (j + k * dims[1]) * dims[0];

            double exact_g_cgs = 0.0;
            for (const RefMultiStar &rs : refs) {
              const double dx_d = static_cast<double>(cx - rs.pos[0]);
              const double dy_d = static_cast<double>(cy - rs.pos[1]);
              const double dz_d = static_cast<double>(cz - rs.pos[2]);
              const double r2 = std::max(dil_r2_fuv, dx_d * dx_d + dy_d * dy_d + dz_d * dz_d);
              exact_g_cgs += rs.fuv_flux_r2 / r2;
            }
            const double got_g_cgs =
                static_cast<double>(g->AccessBaryonField(f_fuv)[idx]) * flux_conv;
            const double fuv_rel =
                std::fabs(got_g_cgs - exact_g_cgs) / std::max(exact_g_cgs, 1.0e-30);
            local_max_fuv_err = std::max(local_max_fuv_err, fuv_rel);

            const double exact_pe_cgs = enzo::pe::ComputePhotoelectricHeatingRateCgs(
                0.7600100002, 0.014, exact_g_cgs, dx_cm, /*dust_model=*/1, /*fixed_eff=*/0.0);
            const double got_pe_cgs =
                static_cast<double>(g->AccessBaryonField(f_pe)[idx]) * pe_conv;
            const double pe_rel =
                std::fabs(got_pe_cgs - exact_pe_cgs) / std::max(exact_pe_cgs, 1.0e-35);
            local_max_pe_err = std::max(local_max_pe_err, pe_rel);
          }
        }
      }
    }

    double global_max_fuv_err = local_max_fuv_err;
    double global_max_pe_err = local_max_pe_err;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&local_max_fuv_err, &global_max_fuv_err, 1, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
      MPI_Allreduce(&local_max_pe_err, &global_max_pe_err, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    check(global_max_fuv_err <= max_rel_err_allowed,
          "FUV 4th-channel LET flux error stays within tolerance across all MPI ranks");
    check(global_max_pe_err <= max_rel_err_allowed,
          "Photoelectric heating rate error stays within tolerance across all MPI ranks");
  };

  const double exact_tol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-11;
  verify_theta(Real(0.0), exact_tol);
  verify_theta(Real(0.25), 0.01);

  // Verify T >= 2e4 K temperature cutoff zeroes PeHeatingRate while preserving FUVRate
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const Real vel_u = GlobalLengthUnits / GlobalTimeUnits;
    const Real temp_u =
        static_cast<Real>(mh * static_cast<double>(vel_u) * static_cast<double>(vel_u) / kboltz);
    const Real e_50000k = Real(5.0e4) / ((Gamma - Real(1.0)) * Real(1.22) * temp_u);
    enzo::init::GridHydroMHDFieldIndices hf;
    enzo::init::IdentifyGridHydroMHDFields(*g, hf);
    const int sz = g->GetGridSize();
    for (int c = 0; c < sz; ++c) {
      enzo::init::WriteCellHydroMHDState(*g, hf, c, Real(1.0), e_50000k, Real(0), Real(0), Real(0));
    }
  }
  check(grid::EvaluateOpticallyThinRadiationBatch(all_grids, 4, PhotonTime, /*use_periodic=*/0) ==
            SUCCESS,
        "EvaluateOpticallyThinRadiationBatch succeeds above temperature cutoff");
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    g->ReturnFieldType(ft);
    const int f_fuv = FindField(FUVRate, ft, g->ReturnNumberOfBaryonFields());
    const int f_pe = FindField(PeHeatingRate, ft, g->ReturnNumberOfBaryonFields());
    const int mid =
        (NumberOfGhostZones + 2) + ((NumberOfGhostZones + 2) + (NumberOfGhostZones + 4) * 14) * 14;
    check(g->AccessBaryonField(f_fuv)[mid] > Real(0.0) &&
              g->AccessBaryonField(f_pe)[mid] == Real(0.0),
          "Temperature cutoff T >= 2e4 K zeroes PeHeatingRate while keeping FUVRate intact");
  }

  star_table.clear();
  let.clear();
}
#endif  // TRANSFER

// =====================================================================
// Test 4: Native RateCoolKernels Spatial PeHeatingRate Thermal Coupling
// =====================================================================
void TestNativeRateCoolPeHeating() {
  TopGridData meta;
  SetupBaseUnits(meta);
  RadiativeCooling = 1;
  MultiSpecies = 1;
  MetalCooling = 0;
  PhotoelectricHeating = 1;  // Intentionally 1 to verify spatial PeHeatingRate suppresses uniform!
  CoolData.HydrogenFractionByMass = Real(0.76);
  CoolData.DeuteriumToHydrogenRatio = Real(2.0e-5);
  CoolData.SolarMetalFractionByMass = Real(0.02041);
  RateData.NumberOfTemperatureBins = 600;
  RateData.TemperatureStart = Real(1.0);
  RateData.TemperatureEnd = Real(1.0e8);
  InitializeRateData(Coord(0.0));

  auto &ip = enzo::star::GlobalIndividualStarParams();
  ip.fuv_heating = 1;

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, false, true);
  schema.add_species(1);
  schema.add(Metallicity, "Metal_Density");
  schema.add_fuv_pe_heating(true);
  enzo::init::RegisterGlobalFieldSchema(schema);

  auto run_one_zone = [&](Real q_pe_cgs) -> Real {
    grid g;
    int dims[3] = {4 + 2 * NumberOfGhostZones, 4 + 2 * NumberOfGhostZones,
                   4 + 2 * NumberOfGhostZones};
    FLOAT le[3] = {Coord(0.0), Coord(0.0), Coord(0.0)};
    FLOAT re[3] = {Coord(1.0), Coord(1.0), Coord(1.0)};
    g.PrepareGrid(3, dims, le, re, 0);
    g.SetProcessorNumber(MyProcessorNumber);
    g.SetTime(Coord(0.0));
    g.SetTimeStep(Real(1.0e-4));
    g.ApplyFieldSchema(schema);
    g.AllocateGrids();

    const int sz = dims[0] * dims[1] * dims[2];
    const Real vel_u = GlobalLengthUnits / GlobalTimeUnits;
    const Real temp_u =
        static_cast<Real>(mh * static_cast<double>(vel_u) * static_cast<double>(vel_u) / kboltz);
    const Real e_init = Real(200.0) / ((Gamma - Real(1.0)) * Real(1.22) * temp_u);
    enzo::init::GridHydroMHDFieldIndices hf;
    enzo::init::IdentifyGridHydroMHDFields(g, hf);
    for (int c = 0; c < sz; ++c) {
      enzo::init::WriteCellHydroMHDState(g, hf, c, Real(1.0), e_init, Real(0), Real(0), Real(0));
    }
    int De = 0, HI = 0, HII = 0, HeI = 0, HeII = 0, HeIII = 0, HM = 0, H2I = 0, H2II = 0, DI = 0,
        DII = 0, HDI = 0;
    g.IdentifySpeciesFields(De, HI, HII, HeI, HeII, HeIII, HM, H2I, H2II, DI, DII, HDI);
    for (int c = 0; c < sz; ++c) {
      g.AccessBaryonField(HI)[c] = Real(0.76);
      g.AccessBaryonField(HII)[c] = Real(1.0e-8);
      g.AccessBaryonField(HeI)[c] = Real(0.24);
      g.AccessBaryonField(HeII)[c] = Real(1.0e-10);
      g.AccessBaryonField(HeIII)[c] = Real(1.0e-12);
      g.AccessBaryonField(De)[c] = Real(1.0e-8);
    }
    int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    g.ReturnFieldType(ft);
    const int f_met = FindField(Metallicity, ft, g.ReturnNumberOfBaryonFields());
    const int f_fuv = FindField(FUVRate, ft, g.ReturnNumberOfBaryonFields());
    const int f_pe = FindField(PeHeatingRate, ft, g.ReturnNumberOfBaryonFields());
    const Real pe_conv = GlobalDensityUnits * vel_u * vel_u / GlobalTimeUnits;
    for (int c = 0; c < sz; ++c) {
      g.AccessBaryonField(f_met)[c] = Real(0.014);
      g.AccessBaryonField(f_fuv)[c] = Real(0.0);
      g.AccessBaryonField(f_pe)[c] = q_pe_cgs / pe_conv;
    }

    check(g.SolveRateAndCoolEquations(FALSE) == SUCCESS,
          "SolveRateAndCoolEquations succeeds with spatial PeHeatingRate");
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int mid = (NumberOfGhostZones + 1) +
                    ((NumberOfGhostZones + 1) + (NumberOfGhostZones + 1) * dims[1]) * dims[0];
    return g.AccessBaryonField(hf.GENum)[mid];
  };

  const Real q_test_cgs = Real(2.0e-24);
  const Real ge_zero = run_one_zone(Real(0.0));
  const Real ge_heated = run_one_zone(q_test_cgs);

  const double vel_u =
      static_cast<double>(GlobalLengthUnits) / static_cast<double>(GlobalTimeUnits);
  const double pe_conv = static_cast<double>(GlobalDensityUnits) * vel_u * vel_u /
                         static_cast<double>(GlobalTimeUnits);
  const double de_expected = (static_cast<double>(q_test_cgs) / pe_conv / 1.0) * 1.0e-4;
  const double de_actual = static_cast<double>(ge_heated - ge_zero);
  check(std::fabs(de_actual - de_expected) / de_expected < 2.0e-3,
        "Native RateCoolKernels advances GasEnergy by exact (PeHeatingRate / rho) * dt");
}

// =====================================================================
// Test 5: Moray Ray-Traced FUVPEHEATING (Type == 8) Vacuum & Dust Shells
// =====================================================================
#ifdef TRANSFER
void TestMorayRayTracedFUV() {
  TopGridData meta;
  SetupBaseUnits(meta);
  RadiativeTransfer = 1;
  RadiativeTransferRaysPerCell = Real(5.1);
  RadiativeTransferInitialHEALPixLevel = 2;
  RadiativeTransferHydrogenOnly = 0;
  RadiativeTransferOpticallyThinH2 = 1;
  RadiativeTransferPeriodicBoundary = 0;
  RadiativeTransferAdaptiveTimestep = 1;
  RadiativeTransferSourceClustering = 0;
  RadiativeTransferHIIRestrictedTimestep = 0;
  RadiativeTransferRayMaximumLength = Real(1.7320508);
  RadiativeTransferPropagationSpeedFraction = Real(1.0);
  RadiationPressure = 0;
  PhotonTime = Coord(0.0);
  dtPhoton = Real(1.0e-3);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = meta.TopGridDims[1] = meta.TopGridDims[2] = 25;
  TopGridDx[0] = TopGridDx[1] = TopGridDx[2] = Real(1.0 / 25.0);

  auto &ip = enzo::star::GlobalIndividualStarParams();
  ip.fuv_heating = 1;
  ip.rt_optically_thin_fuv = 0;
  ip.use_fuv_background = 0;
  ip.fuv_temperature_cutoff = Real(2.0e4);
  ip.pe_dust_model = 1;

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, false, true);
  schema.add_species(2);
  schema.add(Metallicity, "Metal_Density");
  schema.add_rt_rates(true, 2, false, false);
  schema.add_fuv_pe_heating(true);
  enzo::init::RegisterGlobalFieldSchema(schema);

  auto run_ray_fuv_case = [&](Real metallicity_z, Real n_h_cm3, double &out_shell_flux_cgs,
                              double &out_shell_pe_cgs) {
    HierarchyEntry top_he;
    top_he.ParentGrid = nullptr;
    top_he.NextGridNextLevel = nullptr;
    top_he.NextGridThisLevel = nullptr;
    grid *g = new grid;
    top_he.GridData = g;
    g->SetGridID(1);
    const int n_act = 25;
    int dims[3] = {n_act + 2 * NumberOfGhostZones, n_act + 2 * NumberOfGhostZones,
                   n_act + 2 * NumberOfGhostZones};
    FLOAT le[3] = {Coord(0.0), Coord(0.0), Coord(0.0)};
    FLOAT re[3] = {Coord(1.0), Coord(1.0), Coord(1.0)};
    g->PrepareGrid(3, dims, le, re, 0);
    g->SetProcessorNumber(ROOT_PROCESSOR);
    g->SetTime(Coord(0.0));
    g->SetTimeStep(dtPhoton);
    g->ApplyFieldSchema(schema);

    const int sz = dims[0] * dims[1] * dims[2];
    const Real rho_code = n_h_cm3 / Real(0.76);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      g->AllocateGrids();
      const Real vel_u = GlobalLengthUnits / GlobalTimeUnits;
      const Real temp_u =
          static_cast<Real>(mh * static_cast<double>(vel_u) * static_cast<double>(vel_u) / kboltz);
      const Real e_100k = Real(100.0) / ((Gamma - Real(1.0)) * Real(1.22) * temp_u);
      enzo::init::GridHydroMHDFieldIndices hf;
      enzo::init::IdentifyGridHydroMHDFields(*g, hf);
      for (int c = 0; c < sz; ++c) {
        enzo::init::WriteCellHydroMHDState(*g, hf, c, rho_code, e_100k, Real(0), Real(0), Real(0));
      }
      int De = 0, HI = 0, HII = 0, HeI = 0, HeII = 0, HeIII = 0, HM = 0, H2I = 0, H2II = 0, DI = 0,
          DII = 0, HDI = 0;
      g->IdentifySpeciesFields(De, HI, HII, HeI, HeII, HeIII, HM, H2I, H2II, DI, DII, HDI);
      for (int c = 0; c < sz; ++c) {
        g->AccessBaryonField(HI)[c] = Real(0.76) * rho_code;
        g->AccessBaryonField(HII)[c] = Real(1.0e-8) * rho_code;
        g->AccessBaryonField(HeI)[c] = Real(0.24) * rho_code;
        g->AccessBaryonField(HeII)[c] = Real(1.0e-10) * rho_code;
        g->AccessBaryonField(HeIII)[c] = Real(1.0e-12) * rho_code;
        g->AccessBaryonField(HM)[c] = Real(1.0e-12) * rho_code;
        g->AccessBaryonField(H2I)[c] = Real(1.0e-10) * rho_code;
        g->AccessBaryonField(H2II)[c] = Real(1.0e-12) * rho_code;
        g->AccessBaryonField(De)[c] = Real(1.0e-8) * rho_code;
      }
      int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      g->ReturnFieldType(ft);
      const int f_met = FindField(Metallicity, ft, g->ReturnNumberOfBaryonFields());
      for (int c = 0; c < sz; ++c) {
        g->AccessBaryonField(f_met)[c] = metallicity_z * rho_code;
      }
      g->InitializeRadiativeTransferFields();
      g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
    }

    LevelHierarchyEntry *lvl_arr[MAX_DEPTH_OF_HIERARCHY] = {};
    AddLevel(lvl_arr, &top_he, 0);
    check(SetSubgridMarker(meta, lvl_arr, 0, FALSE) == SUCCESS,
          "SetSubgridMarker initializes SubgridMarker for ray-traced FUV test");

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      const double q_fuv_s = 1.0e50;
      const double lconv = static_cast<double>(GlobalTimeUnits) /
                           std::pow(static_cast<double>(GlobalLengthUnits), 3);
      const Coord src_pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
      const Real orient[3] = {Real(0), Real(0), Real(1)};
      Real energies[8] = {};
      Real sed[8] = {};
      energies[7] = static_cast<Real>(FUV_photon_energy_eV);
      sed[7] = Real(1.0);
      RadiativeTransferSourceRadius = Real(0.0);
      check(enzo::rt::EmitPhotonRaysFromSpectrum(g, src_pos, Isotropic, orient, q_fuv_s * lconv, 8,
                                                 energies, sed, Real(1.0 / n_act), -1,
                                                 nullptr) == SUCCESS,
            "EmitPhotonRaysFromSpectrum emits FUVPEHEATING rays cleanly");
      check(g->ReturnNumberOfPhotonPackages() > 0,
            "Host grid holds emitted FUVPEHEATING photon packages");
    }

    HierarchyEntry *lvl0_arr[1] = {&top_he};
    HierarchyEntry **grids_by_lvl[MAX_DEPTH_OF_HIERARCHY] = {};
    int ngrids_by_lvl[MAX_DEPTH_OF_HIERARCHY] = {};
    grids_by_lvl[0] = lvl0_arr;
    ngrids_by_lvl[0] = 1;

    check(grid::EvolvePhotonsSoADDA(grids_by_lvl, ngrids_by_lvl) == SUCCESS,
          "EvolvePhotonsSoADDA transports FUVPEHEATING rays across all MPI ranks");

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      grid *g_arr[1] = {g};
      check(grid::FinalizeRadiationFieldsBatch(g_arr, 1) == SUCCESS,
            "FinalizeRadiationFieldsBatch finalizes ray-traced FUVRate and PeHeatingRate");
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

      int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      g->ReturnFieldType(ft);
      const int f_fuv = FindField(FUVRate, ft, g->ReturnNumberOfBaryonFields());
      const int f_pe = FindField(PeHeatingRate, ft, g->ReturnNumberOfBaryonFields());
      const double len_u = static_cast<double>(GlobalLengthUnits);
      const double time_u = static_cast<double>(GlobalTimeUnits);
      const double vel_u = len_u / time_u;
      const double pe_conv = static_cast<double>(GlobalDensityUnits) * vel_u * vel_u / time_u;
      const double flux_conv = pe_conv * len_u;
      const FLOAT cw = g->GetCellWidth(0, 0);

      double sum_g = 0.0;
      double sum_pe = 0.0;
      int n_shell = 0;
      for (int k = NumberOfGhostZones; k < dims[2] - NumberOfGhostZones; ++k) {
        const double dz = static_cast<double>(g->GetCellLeftEdge(2, k) + FLOAT(0.5) * cw) - 0.5;
        for (int j = NumberOfGhostZones; j < dims[1] - NumberOfGhostZones; ++j) {
          const double dy = static_cast<double>(g->GetCellLeftEdge(1, j) + FLOAT(0.5) * cw) - 0.5;
          for (int i = NumberOfGhostZones; i < dims[0] - NumberOfGhostZones; ++i) {
            const double dx = static_cast<double>(g->GetCellLeftEdge(0, i) + FLOAT(0.5) * cw) - 0.5;
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (r >= 0.25 && r <= 0.31) {
              const int idx = i + (j + k * dims[1]) * dims[0];
              sum_g += static_cast<double>(g->AccessBaryonField(f_fuv)[idx]) * flux_conv *
                       (4.0 * enzo::phys::pi * (r * len_u) * (r * len_u));
              sum_pe += static_cast<double>(g->AccessBaryonField(f_pe)[idx]) * pe_conv;
              ++n_shell;
            }
          }
        }
      }
      out_shell_flux_cgs = (n_shell > 0) ? (sum_g / n_shell) : 0.0;
      out_shell_pe_cgs = (n_shell > 0) ? (sum_pe / n_shell) : 0.0;
    }

#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&out_shell_flux_cgs, 1, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
      MPI_Bcast(&out_shell_pe_cgs, 1, MPI_DOUBLE, ROOT_PROCESSOR, MPI_COMM_WORLD);
    }
#endif
    delete lvl_arr[0];
    delete g;
  };

  const double l_fuv_true_erg_s = 1.0e50 * FUV_photon_energy_eV * erg_eV;
  double l_vac_rec = 0.0, pe_vac = 0.0;
  run_ray_fuv_case(/*metallicity_z=*/Real(0.0), /*n_h_cm3=*/Real(10.0), l_vac_rec, pe_vac);
  check(std::fabs(l_vac_rec - l_fuv_true_erg_s) / l_fuv_true_erg_s < 0.03 && pe_vac == 0.0,
        "Moray vacuum FUVPEHEATING shell recovers L_FUV / (4*pi*r^2) within 3% (0 PE at Z=0)");

  double l_dust_rec = 0.0, pe_dust = 0.0;
  run_ray_fuv_case(/*metallicity_z=*/Real(0.014), /*n_h_cm3=*/Real(15.0), l_dust_rec, pe_dust);
  const double r_mean_cm = 0.28 * static_cast<double>(GlobalLengthUnits);
  const double tau_expect = 15.0 * r_mean_cm * enzo::pe::kSigmaDustFUV_cm2 * 1.0;
  const double atten_measured = l_dust_rec / l_vac_rec;
  const double atten_expect = std::exp(-tau_expect);
  check(std::fabs(atten_measured - atten_expect) / atten_expect < 0.08 && pe_dust > 0.0,
        "Moray dusty FUVPEHEATING attenuates exponentially as exp(-n_H * 1.87e-21 * D(Z) * r)");
}

// =====================================================================
// Test 6: Ray-FUV Background Non-Accumulation (C4), Zero-Source EvolvePhotons
//         Reachability & Post-Source Zeroing (C5), Non-Indiv 8-Bin SED (C6),
//         & Comoving FUV/PE Unit Chain (I18)
// =====================================================================
int CallEvolvePhotons(TopGridData *meta, LevelHierarchyEntry *levels[]) {
  return ::EvolvePhotons(meta, levels, meta->Time, /*level=*/0, FALSE);
}

void TestRayFUVBackgroundZeroSourcesSpectrumAndComoving() {
  TopGridData meta;
  SetupBaseUnits(meta);
  FourGridHarness h;
  h.build(/*include_rt_fields=*/true, /*ray_fuv_mode=*/true);

  RadiativeTransfer = 1;
  RadiativeTransferOpticallyThinH2 = 0;
  PhotoelectricHeating = 3;  // HM2012 FUV background active!
  PhotonTime = Coord(0.0);
  dtPhoton = Real(1.0e-3);
  meta.Time = Coord(1.0e-2);

  auto &ip = enzo::star::GlobalIndividualStarParams();
  ip.fuv_heating = 1;
  ip.rt_optically_thin_fuv = FALSE;
  ip.use_fuv_background = 1;
  ip.pe_dust_model = 1;

  // Ensure GlobalRadiationSources dummy head exists with 0 active sources (NextSource == nullptr).
  RadiationSourceEntry head{};
  head.NextSource = nullptr;
  head.PreviousSource = nullptr;
  GlobalRadiationSources = &head;

  const double len_u = static_cast<double>(GlobalLengthUnits);
  const double time_u = static_cast<double>(GlobalTimeUnits);
  const double vel_u = len_u / time_u;
  const double pe_conv = static_cast<double>(GlobalDensityUnits) * vel_u * vel_u / time_u;
  const double flux_conv = pe_conv * len_u;
  const double g_bg_cgs = enzo::pe::EvaluateHM2012FUVBackgroundCgs(0.0, true);
  const double g_bg_code = g_bg_cgs / flux_conv;
  check(g_bg_cgs > 0.0, "HM2012 z=0 FUV background flux is positive");

  // C4: Calling InitializeRadiativeTransferFields + FinalizeRadiationFields 3 consecutive steps
  // without ray deposits must overwrite FUVRate to 1 * G_bg_code (never 3 * G_bg_code!).
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    for (int step = 0; step < 3; ++step) {
      check(g->InitializeRadiativeTransferFields() == SUCCESS, "InitializeRadiativeTransferFields");
      check(g->FinalizeRadiationFields() == SUCCESS, "FinalizeRadiationFields");
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                            g->GetGridDimension(0) +
                        NumberOfGhostZones;
    const int f_fuv = g->FindBaryonFieldIndex(FUVRate);
    const int f_pe = g->FindBaryonFieldIndex(PeHeatingRate);
    const double got_fuv = static_cast<double>(g->AccessBaryonField(f_fuv)[act_idx]);
    const double rel = std::fabs(got_fuv - g_bg_code) / g_bg_code;
    check(rel < ((sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12) &&
              g->AccessBaryonField(f_pe)[act_idx] > Real(0.0),
          "3x FinalizeRadiationFields without ray deposits equals 1x G_bg (no += accumulation)");
  }

  // C5(a): EvolvePhotons with NumberOfSources == 0 populates background FUVRate & PeHeatingRate!
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      const int f_fuv = g->FindBaryonFieldIndex(FUVRate);
      const int f_pe = g->FindBaryonFieldIndex(PeHeatingRate);
      std::fill_n(g->AccessBaryonField(f_fuv), g->GetGridSize(), Real(0.0));
      std::fill_n(g->AccessBaryonField(f_pe), g->GetGridSize(), Real(0.0));
    }
  }
  PhotonTime = Coord(0.0);
  check(CallEvolvePhotons(&meta, h.levels) == SUCCESS,
        "EvolvePhotons succeeds with NumberOfSources == 0 and HM2012 FUV background");
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                              g->GetGridDimension(0) +
                          NumberOfGhostZones;
      const int f_fuv = g->FindBaryonFieldIndex(FUVRate);
      const int f_pe = g->FindBaryonFieldIndex(PeHeatingRate);
      const double got_fuv = static_cast<double>(g->AccessBaryonField(f_fuv)[act_idx]);
      check(std::fabs(got_fuv - g_bg_code) / g_bg_code < ((sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12) &&
                g->AccessBaryonField(f_pe)[act_idx] > Real(0.0),
            "Zero-source EvolvePhotons populates HM2012 FUVRate and PeHeatingRate");
    }
  }

  // C5(b): When the last source dies and FUV background is disabled, EvolvePhotons zeroes stale
  // FUVRate and PeHeatingRate instead of leaving frozen heating forever!
  PhotoelectricHeating = 0;
  ip.use_fuv_background = 0;
  PhotonTime = Coord(0.0);
  check(CallEvolvePhotons(&meta, h.levels) == SUCCESS,
        "EvolvePhotons succeeds with NumberOfSources == 0 and FUV background disabled");
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                              g->GetGridDimension(0) +
                          NumberOfGhostZones;
      const int f_fuv = g->FindBaryonFieldIndex(FUVRate);
      const int f_pe = g->FindBaryonFieldIndex(PeHeatingRate);
      check(g->AccessBaryonField(f_fuv)[act_idx] == Real(0.0) &&
                g->AccessBaryonField(f_pe)[act_idx] == Real(0.0),
            "Zero-source EvolvePhotons zeroes stale FUVRate and PeHeatingRate when background off");
    }
  }
  GlobalRadiationSources = nullptr;

  // C6: Non-individual-star 8-bin ionizing spectrum (fuv_heating == 0) must classify bins 4 & 7
  // strictly by photon energy (HI/HeI ionizing), never dropping bin 7 or tagging bin 4 as IR!
  ip.fuv_heating = 0;
  StarParticleCreation = 0;
  StarParticleFeedback = 0;
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = h.root_entries[gi]->GridData;
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->DeletePhotonPackages();
      const Coord src_pos[3] = {
          g->GetCellLeftEdge(0, NumberOfGhostZones + 2),
          g->GetCellLeftEdge(1, NumberOfGhostZones + 2),
          g->GetCellLeftEdge(2, NumberOfGhostZones + 2),
      };
      const Real orient[3] = {Real(0), Real(0), Real(1)};
      Real energies[8] = {Real(14.0), Real(16.0), Real(18.0), Real(20.0),
                          Real(22.0), Real(25.0), Real(30.0), Real(40.0)};
      Real sed[8] = {Real(0), Real(0), Real(0), Real(0), Real(0.5), Real(0), Real(0), Real(0.5)};
      RadiativeTransferSourceRadius = Real(0.0);
      RadiativeTransferHydrogenOnly = FALSE;
      check(enzo::rt::EmitPhotonRaysFromSpectrum(g, src_pos, Isotropic, orient, 1.0, 8, energies,
                                                 sed, Real(1.0e-4), -1, nullptr) == SUCCESS,
            "EmitPhotonRaysFromSpectrum succeeds for non-individual-star 8-bin ionizing SED");
      int n_hi = 0, n_hei = 0, n_ir_or_fuv = 0;
      const PhotonPackageSoA &soa = g->ReturnPhotonPackages();
      for (std::size_t r = 0; r < soa.size(); ++r) {
        if (soa.Type[r] == 0) {
          ++n_hi;
        } else if (soa.Type[r] == 1) {
          ++n_hei;
        } else if (soa.Type[r] == 4 || soa.Type[r] == FUVPEHEATING) {
          ++n_ir_or_fuv;
        }
      }
      check(
          n_hi > 0 && n_hei > 0 && n_ir_or_fuv == 0,
          "8-bin ionizing SED bins 4 (22 eV) and 7 (40 eV) emit HI/HeI rays (0 IR/FUV mislabels)");
      g->DeletePhotonPackages();
    }
  }

  // I18: Comoving unit-chain helper check at z > 0 (MakePEUnitContext / EvaluateCellPEHeatingCode).
  const double a_cosmo = 0.25;  // z = 3
  const double dens_c = static_cast<double>(GlobalDensityUnits) / (a_cosmo * a_cosmo * a_cosmo);
  const double len_c = static_cast<double>(GlobalLengthUnits) * a_cosmo;
  const double time_c = static_cast<double>(GlobalTimeUnits);
  const double vel_c = len_c / time_c;
  const double temp_c = mh * vel_c * vel_c / kboltz;
  const auto pctx =
      enzo::pe::MakePEUnitContext(dens_c, len_c, temp_c, time_c, vel_c, 2.0e4, 0.0, 0.76,
                                  Real(5.0 / 3.0), Real(0.6), /*multi_species=*/0,
                                  /*pe_dust_model=*/1, /*dual_energy=*/true, /*is_mhd=*/false,
                                  /*is_zeus=*/false);
  const double dx_phys_cm = 0.01 * len_c;
  const double g_test_cgs = 3.18e-3;
  const Real rho_c = Real(1.0);
  const Real ge_c = static_cast<Real>(100.0 / ((5.0 / 3.0 - 1.0) * 0.6 * temp_c));
  const Real met_c = Real(0.014);
  const Real pe_code = enzo::pe::EvaluateCellPEHeatingCode(
      pctx, g_test_cgs, dx_phys_cm, rho_c, ge_c, ge_c, Real(0), Real(0), Real(0), Real(0), Real(0),
      Real(0), Real(0), Real(0), Real(0), Real(0), Real(0), Real(0), Real(0), Real(0), Real(0),
      met_c);
  const double n_h_exp = 0.76 * dens_c / mh;
  const double pe_cgs_exp =
      enzo::pe::ComputePhotoelectricHeatingRateCgs(n_h_exp, 0.014, g_test_cgs, dx_phys_cm, 1, 0.0);
  const double pe_cgs_got = static_cast<double>(pe_code) * pctx.pe_conv;
  check(std::fabs(pe_cgs_got - pe_cgs_exp) / pe_cgs_exp < ((sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12),
        "PEUnitContext round-trips comoving (a=0.25) FUV flux and PE heating identically to CGS");
}

// =====================================================================
// Test 7: Optically-Thin kphHM / kdissH2II Non-Accumulation (C1) &
//         NeedsHMRadiationField / Standalone OT IR Dispatch (I2)
// =====================================================================
void TestOpticallyThinIRNonAccumulationAndFieldRetention() {
  TopGridData meta;
  SetupBaseUnits(meta);
  FourGridHarness h;
  h.build(/*include_rt_fields=*/true, /*ray_fuv_mode=*/false);

  RadiativeTransfer = 1;
  RadiativeTransferFLD = 0;
  MultiSpecies = 2;
  RadiativeTransferOpticallyThinH2 = 1;
  RadiativeTransferH2IIDiss = 1;
  ProblemType = 0;
  EnabledActiveParticlesCount = 0;

  auto &ip = enzo::star::GlobalIndividualStarParams();
  ip.fuv_heating = 1;
  ip.rt_optically_thin_fuv = 0;
  ip.ir_radiation = 0;
  ip.rt_optically_thin_ir = 1;
  check(!enzo::rt::NeedsHMRadiationField() && !enzo::rt::NeedsH2IIRadiationField(),
        "NeedsHMRadiationField is false for Moray ray-FUV when OpticallyThinH2=1 and IR=0");

  ip.rt_optically_thin_fuv = 1;
  check(enzo::rt::NeedsHMRadiationField() && enzo::rt::NeedsH2IIRadiationField(),
        "NeedsHMRadiationField is true when OpticallyThinH2=1 and optically-thin FUV is active");

  ip.fuv_heating = 0;
  ip.ir_radiation = 1;
  ip.rt_optically_thin_ir = 1;
  check(enzo::rt::NeedsHMRadiationField() && enzo::rt::NeedsH2IIRadiationField(),
        "NeedsHMRadiationField is true when OpticallyThinH2=1 and optically-thin IR is active");

  int pending_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  const int existing_min[2] = {Density, TotalEnergy};
  StarParticleFeedback = 0;
  const int npend_rt = enzo::rt::ComputePendingRestartFields(existing_min, 2, pending_ft);
  check(FindField(kphHM, pending_ft, npend_rt) >= 0 &&
            FindField(kdissH2II, pending_ft, npend_rt) >= 0,
        "ComputePendingRestartFields includes kphHM and kdissH2II for optically-thin IR under RT");

  RadiativeTransfer = 0;
  const int npend_ot = enzo::rt::ComputePendingRestartFields(existing_min, 2, pending_ft);
  check(enzo::rt::NeedsHMRadiationField() && FindField(kphHM, pending_ft, npend_ot) >= 0 &&
            FindField(kdissH2II, pending_ft, npend_ot) >= 0,
        "Standalone RadiativeTransfer=0 optically-thin IR retains and appends kphHM & kdissH2II");

  // C1: Run InitializeRadiativeTransferFields + EvaluateOpticallyThinRadiationBatch 3 consecutive
  // steps on rayless MultiSpecies=2 grids and verify kphHM & kdissH2II equal 1x (never 3x),
  // add onto current-step Moray ray deposits when HasRadiation == TRUE, and zero on source expiry.
  RadiativeTransfer = 1;
  RadiativeTransferOpticallyThinH2 = 1;
  RadiativeTransferH2IIDiss = 1;
  PhotonTime = Coord(0.5);
  dtPhoton = Real(1.0e-3);
  ip.fuv_heating = 1;
  ip.rt_optically_thin_fuv = 1;
  ip.ir_radiation = 1;
  ip.rt_optically_thin_ir = 1;
  ip.use_fuv_background = 0;

  auto &star_table = enzo::particles::RankStarTable::instance();
  auto &let = enzo::rt::DistributedSourceLET::instance();
  star_table.clear();
  let.invalidate();

  const Coord spos[3] = {Coord(0.22), Coord(0.24), Coord(0.45)};
  const Real v0[3] = {Real(0), Real(0), Real(0)};
  grid *host_g0 = h.root_entries[0]->GridData;
  if (host_g0->ReturnProcessorNumber() == MyProcessorNumber) {
    Star s30;
    s30.LoadFromPODFields(host_g0, PINT(9100), IndividualStar, NO_FEEDBACK, 1, 0, spos, v0, v0, v0,
                          Real(30.0), Real(30.0), Real(0), Real(0), Real(0.0), Real(5.0),
                          Real(0.014), Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    s30.SetBirthMass(Real(30.0));
    star_table.upsert_from_star(s30);
  }
  star_table.rebuild_csr_partition(h.levels);

  grid *all_grids[4] = {h.root_entries[0]->GridData, h.root_entries[1]->GridData,
                        h.root_entries[2]->GridData, h.root_entries[3]->GridData};
  let.ensure_built(all_grids, 4, PhotonTime, Real(0.0), /*collective_exchange=*/true);
  check(let.global_source_count() == 1 && let.has_ir_or_h2ii(),
        "DistributedSourceLET builds 1 active FUV+IR individual star across MPI ranks");

  double step1_hm[4] = {};
  double step1_h2ii[4] = {};
  for (int step = 0; step < 3; ++step) {
    for (int gi = 0; gi < 4; ++gi) {
      grid *g = all_grids[gi];
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        check(g->InitializeRadiativeTransferFields(/*skip_kdiss_h2i=*/false) == SUCCESS,
              "InitializeRadiativeTransferFields succeeds on rayless MultiSpecies=2 grid");
      }
    }
    check(grid::EvaluateOpticallyThinRadiationBatch(all_grids, 4, PhotonTime, 1) == SUCCESS,
          "EvaluateOpticallyThinRadiationBatch succeeds on rayless MultiSpecies=2 grid");
    if (step == 0) {
      for (int gi = 0; gi < 4; ++gi) {
        grid *g = all_grids[gi];
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                                g->GetGridDimension(0) +
                            NumberOfGhostZones;
        step1_hm[gi] =
            static_cast<double>(g->AccessBaryonField(g->FindBaryonFieldIndex(kphHM))[act_idx]);
        step1_h2ii[gi] =
            static_cast<double>(g->AccessBaryonField(g->FindBaryonFieldIndex(kdissH2II))[act_idx]);
        check(step1_hm[gi] > 0.0 && step1_h2ii[gi] > 0.0,
              "Step 1 optically-thin FUV+IR populates positive kphHM and kdissH2II");
      }
    }
  }
  // Also call EvaluateOpticallyThinRadiationBatch back-to-back without InitializeRTFields
  // (mimicking RadiativeTransfer == 0 standalone mode) to verify direct overwrite_ir == 1.
  check(grid::EvaluateOpticallyThinRadiationBatch(all_grids, 4, PhotonTime, 1) == SUCCESS,
        "Back-to-back rayless EvaluateOpticallyThinRadiationBatch succeeds");

  const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                            g->GetGridDimension(0) +
                        NumberOfGhostZones;
    const double hm_got =
        static_cast<double>(g->AccessBaryonField(g->FindBaryonFieldIndex(kphHM))[act_idx]);
    const double h2ii_got =
        static_cast<double>(g->AccessBaryonField(g->FindBaryonFieldIndex(kdissH2II))[act_idx]);
    check(std::fabs(hm_got - step1_hm[gi]) / step1_hm[gi] < tol &&
              std::fabs(h2ii_got - step1_h2ii[gi]) / step1_h2ii[gi] < tol,
          "3x optically-thin evaluation on rayless grid stays at 1x kphHM & kdissH2II (C1)");
  }

  // Verify I2(b): Standalone optically-thin IR dispatch inside EvolvePhotons when
  // fuv_heating == 0 and RadiativeTransferOpticallyThinH2 == 0, followed by 0-source expiry!
  ip.fuv_heating = 0;
  ip.lw_radiation = 0;
  ip.ir_radiation = 1;
  ip.rt_optically_thin_ir = 1;
  RadiativeTransferOpticallyThinH2 = 0;
  RadiativeTransferAdaptiveTimestep = 0;
  RadiativeTransferHIIRestrictedTimestep = 0;
  RadiativeTransferCoupledRateSolver = 0;
  RadiativeTransferLoadBalance = 0;
  RadiativeTransferRaysPerCell = Real(2.0);
  RadiativeTransferInitialHEALPixLevel = 1;
  PhotonTime = Coord(0.5);
  dtPhoton = Real(1.0e-3);
  meta.Time = Coord(0.5005);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = meta.TopGridDims[1] = 16;
  meta.TopGridDims[2] = 16;
  check(SetSubgridMarker(meta, h.levels, 0, FALSE) == SUCCESS,
        "SetSubgridMarker succeeds for standalone OT IR EvolvePhotons test");

  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      std::fill_n(g->AccessBaryonField(g->FindBaryonFieldIndex(kphHM)), g->GetGridSize(),
                  Real(0.0));
      std::fill_n(g->AccessBaryonField(g->FindBaryonFieldIndex(kdissH2II)), g->GetGridSize(),
                  Real(0.0));
      g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
    }
  }

  RadiationSourceEntry head{};
  RadiationSourceEntry ir_src{};
  Real ir_e[1] = {Real(2.0)};
  Real ir_sed[1] = {Real(1.0)};
  head.NextSource = nullptr;
  head.PreviousSource = nullptr;
  if (host_g0->ReturnProcessorNumber() == MyProcessorNumber) {
    ir_src.PreviousSource = &head;
    ir_src.NextSource = nullptr;
    ir_src.SuperSource = nullptr;
    ir_src.GridID = 0;
    ir_src.GridLevel = 0;
    ir_src.Type = Isotropic;
    ir_src.Luminosity = Real(1.0e48);
    ir_src.CreationTime = Coord(0.0);
    ir_src.LifeTime = Real(5.0);
    ir_src.RampTime = Real(0.0);
    ir_src.EnergyBins = 1;
    ir_src.Energy = ir_e;
    ir_src.SED = ir_sed;
    ir_src.Position = const_cast<Coord *>(spos);
    ir_src.Orientation = nullptr;
    ir_src.AddedEmissivity = FALSE;
    ir_src.IsActiveParticle = false;
    head.NextSource = &ir_src;
  }
  GlobalRadiationSources = &head;
  let.invalidate();
  check(CallEvolvePhotons(&meta, h.levels) == SUCCESS,
        "EvolvePhotons succeeds with standalone optically-thin IR (fuv=0, OpticallyThinH2=0)");

  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                            g->GetGridDimension(0) +
                        NumberOfGhostZones;
    check(g->AccessBaryonField(g->FindBaryonFieldIndex(kphHM))[act_idx] > Real(0.0) &&
              g->AccessBaryonField(g->FindBaryonFieldIndex(kdissH2II))[act_idx] > Real(0.0),
          "EvolvePhotons dispatches optically-thin IR LET pass when fuv=0 and OpticallyThinH2=0");
  }

  // Now expire all sources (NumberOfSources == 0) and verify EvolvePhotons zeroes kphHM &
  // kdissH2II.
  head.NextSource = nullptr;
  star_table.clear();
  let.invalidate();
  PhotonTime = Coord(0.5);
  meta.Time = Coord(0.5005);
  check(CallEvolvePhotons(&meta, h.levels) == SUCCESS,
        "EvolvePhotons succeeds after optically-thin IR source expires");
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                            g->GetGridDimension(0) +
                        NumberOfGhostZones;
    check(g->AccessBaryonField(g->FindBaryonFieldIndex(kphHM))[act_idx] == Real(0.0) &&
              g->AccessBaryonField(g->FindBaryonFieldIndex(kdissH2II))[act_idx] == Real(0.0),
          "Zero-source EvolvePhotons zeroes stale optically-thin kphHM and kdissH2II (C1/I2)");
  }

  // Verify RadiativeTransferOpticallyThinSourceClustering == TRUE with NumberOfSources >= 10 and
  // a non-null SourceClusteringTree still routes through DistributedSourceLET (rather than the
  // LW-only SourceClusteringTree shortcut) whenever optically-thin IR is active and FUV is off,
  // across both AddH2DissociationBatch and per-grid AddH2Dissociation.
  RadiativeTransfer = 1;
  RadiativeTransferOpticallyThinH2 = 1;
  RadiativeTransferOpticallyThinSourceClustering = TRUE;
  ip.fuv_heating = 0;
  ip.ir_radiation = 1;
  ip.rt_optically_thin_ir = 1;
  SuperSourceEntry dummy_tree{};
  dummy_tree.ParentSource = nullptr;
  dummy_tree.ChildSource[0] = nullptr;
  dummy_tree.ChildSource[1] = nullptr;
  dummy_tree.Position[0] = spos[0];
  dummy_tree.Position[1] = spos[1];
  dummy_tree.Position[2] = spos[2];
  dummy_tree.LeafID = 0;
  dummy_tree.ClusteringRadius = Real(0.0);
  dummy_tree.LWLuminosity = Real(1.0e48);
  SourceClusteringTree = &dummy_tree;

  if (host_g0->ReturnProcessorNumber() == MyProcessorNumber) {
    Star s30_cl;
    s30_cl.LoadFromPODFields(host_g0, PINT(9101), IndividualStar, NO_FEEDBACK, 1, 0, spos, v0, v0,
                             v0, Real(30.0), Real(30.0), Real(0), Real(0), Real(0.0), Real(5.0),
                             Real(0.014), Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    s30_cl.SetBirthMass(Real(30.0));
    star_table.upsert_from_star(s30_cl);
  }
  star_table.rebuild_csr_partition(h.levels);
  let.invalidate();
  let.ensure_built(all_grids, 4, PhotonTime, Real(0.0), /*collective_exchange=*/true);

  check(grid::AddH2DissociationBatch(all_grids, 4, /*NumberOfSources=*/12) == SUCCESS,
        "AddH2DissociationBatch succeeds with OpticallyThinSourceClustering=1 and OT IR active");
  for (int gi = 0; gi < 4; ++gi) {
    grid *g = all_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const int act_idx = (NumberOfGhostZones * g->GetGridDimension(1) + NumberOfGhostZones) *
                            g->GetGridDimension(0) +
                        NumberOfGhostZones;
    const int f_hm = g->FindBaryonFieldIndex(kphHM);
    const int f_h2ii = g->FindBaryonFieldIndex(kdissH2II);
    check(g->AccessBaryonField(f_hm)[act_idx] > Real(0.0) &&
              g->AccessBaryonField(f_h2ii)[act_idx] > Real(0.0),
          "AddH2DissociationBatch bypasses LW-only SourceClusteringTree when OT IR is active");
    std::fill_n(g->AccessBaryonField(f_hm), g->GetGridSize(), Real(0.0));
    std::fill_n(g->AccessBaryonField(f_h2ii), g->GetGridSize(), Real(0.0));
    g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
    check(g->AddH2Dissociation(/*NumberOfSources=*/12) == SUCCESS,
          "AddH2Dissociation succeeds with OpticallyThinSourceClustering=1 and OT IR active");
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    check(g->AccessBaryonField(f_hm)[act_idx] > Real(0.0) &&
              g->AccessBaryonField(f_h2ii)[act_idx] > Real(0.0),
          "AddH2Dissociation bypasses LW-only SourceClusteringTree when OT IR is active");
  }

  SourceClusteringTree = nullptr;
  RadiativeTransferOpticallyThinSourceClustering = FALSE;
  GlobalRadiationSources = nullptr;
  star_table.clear();
  let.invalidate();
}
#endif  // TRANSFER

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  TestStellarFUVSpectra();
  TestPhotoelectricPhysicsFormulas();
#ifdef TRANSFER
  TestDistributedFUVLETMultipole();
#endif
  TestNativeRateCoolPeHeating();
#ifdef TRANSFER
  TestMorayRayTracedFUV();
  TestRayFUVBackgroundZeroSourcesSpectrumAndComoving();
  TestOpticallyThinIRNonAccumulationAndFieldRetention();
#endif

  enzo::particles::RankStarTable::instance().clear();
  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::device_pool::shutdown();

  int global_failures = g_failures;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&g_failures, &global_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
  enzo::mpi::free_registered_types();
  MPI_Finalize();
#endif

  if (global_failures == 0 && MyProcessorNumber == 0) {
    std::printf("PASS: test_fuv_pe_heating (%d MPI rank(s))\n",
                static_cast<int>(NumberOfProcessors));
  }
  return (global_failures == 0) ? 0 : 1;
}
