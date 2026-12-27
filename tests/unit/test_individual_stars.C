/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: INDIVIDUAL STARS CORE
/
/  Verifies (at 1, 2, and 4 MPI ranks):
/    1. Rank-0 + MPI_Bcast loading of PARSEC ZAMS (`parsec_zams.in`),
/       OSTAR2002 (`*_rates.in`, including April-2020 zero-corner &
/       bounded [5.6, 11.2] eV Planck FUV fallback), and HDF5 yields
/       (`IndividualStarYields.h5`: /SN, /Wind, /AGB, /PopIII + supersolar
/       clamping).
/    2. Analytical moments & high-mass slopes of bug-fixed Salpeter,
/       Chabrier (2003), and Kroupa (2001) IMFs.
/    3. Chiaki et al. (2017) Pop III C/Fe threshold, Cummings et al.
/       (2019) MIST WD IFMR (including M == 3.60 Msun boundary), and
/       Ruiter et al. (2011) 4-channel SNIa DTD (2.0 Gyr deduplication &
/       conditioned explosion delay).
/    4. Zero-bloat `StarRecordPOD` / `RankParticleStore` assertions,
/       `IndividualStarMaker` bug fixes & unresolved-star passive pooling,
/       WD passive demotion vs SNIa/PISN true deletion, and M -> N rank
/       `<output>.star_abundances` HDF5 round-trip (with `/DeletedStarAbundances`).
/    5. Machine-precision multi-grid 2-level AMR + multi-rank MPI
/       conservation of mass, momentum, total energy, fixed-B^2 magnetic
/       energy, H/He/De charge neutrality, and 14 individual element &
/       channel yields in `DistributedSphereEngine` (both thermal mode 0
/       and Galilean-invariant radial kinetic mode 2).
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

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
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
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
#include "EnzoTraits.h"
#include "StarTypeDescriptors.h"
#include "mpi/EnzoMpi.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/IndividualStarFeedback.h"
#include "star/IndividualStarMaker.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/StellarYieldTables.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out);
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                      std::vector<std::uint8_t> &local_added_feedback);
int DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], int level, bool AllLocal);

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

constexpr double kRelTol = (sizeof(Real) == 4) ? 5.0e-4 : 1.0e-11;

void test_tables_and_physics_models() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);

  auto &parsec = enzo::star::ParsecZamsTable::instance();
  auto &ostar = enzo::star::Ostar2002Table::instance();
  auto &yields = enzo::star::StellarYieldTableSet::instance();
  parsec.clear();
  ostar.clear();
  yields.clear();

  check(parsec.ensure_loaded() == SUCCESS && parsec.is_loaded(), "PARSEC ZAMS table loaded");
  check(parsec.num_mass_bins() == 26 && parsec.num_z_bins() == 11, "PARSEC 26x11 grid dimensions");

  const auto pt_sun = parsec.interpolate(1.0, 0.014, true);
  check(pt_sun.teff_k > 5000.0 && pt_sun.teff_k < 6500.0, "1 Msun ZAMS Teff ~ 5770 K");
  check(pt_sun.lifetime_s > 5.0e9 * yr_s && pt_sun.lifetime_s < 1.5e10 * yr_s,
        "1 Msun ZAMS lifetime ~ 10 Gyr");
  // Supersolar Z clamping (fixes donor crash for Z > 0.017)
  const auto pt_superz = parsec.interpolate(20.0, 0.05, true);
  check(std::isfinite(pt_superz.luminosity_lsun) && pt_superz.luminosity_lsun > 1.0e4,
        "PARSEC supersolar Z=0.05 clamps cleanly without failing");

  check(ostar.ensure_loaded() == SUCCESS && ostar.is_loaded(), "OSTAR2002 rate tables loaded");
  check(ostar.num_teff_bins() == 12 && ostar.num_g_bins() == 8 && ostar.num_z_bins() == 10,
        "OSTAR2002 12x8x10 dimensions");

  // Verify April-2020 zero-corner Eddington limit falls back cleanly to Planck blackbody
  // and bounded [5.6, 11.2] eV FUV fallback does not include LW (> 11.2 eV).
  double corner_flux = -1.0;
  const bool ok_corner = ostar.try_interpolate_surface_flux(enzo::star::OstarBand::kQ0HI, 54000.0,
                                                            1.0e3, 0.017, corner_flux);
  check(!ok_corner, "Unpopulated high-Teff low-g Eddington corner returns false for BB fallback");

  const double f_fuv_band = enzo::star::BlackBodyBandSurfaceFlux(35000.0, 5.6, 11.2);
  const double f_lw_band = enzo::star::BlackBodyBandSurfaceFlux(35000.0, 11.2, 13.6);
  const double f_fuv_plus_lw = enzo::star::BlackBodyBandSurfaceFlux(35000.0, 5.6, 13.6);
  check(f_fuv_band > 0.0 && f_lw_band > 0.0 &&
            std::fabs((f_fuv_band + f_lw_band) - f_fuv_plus_lw) / f_fuv_plus_lw < 1.0e-12,
        "Planck FUV [5.6,11.2] eV and LW [11.2,13.6] eV bands partition [5.6,13.6] eV without "
        "overlap");

  auto &params = enzo::star::GlobalIndividualStarParams();
  const auto o_rates = ostar.evaluate_bands(40000.0, 10.0 * 6.957e10, 1.0e4, 0.017, params);
  check(o_rates.q_hi_photons_s > 1.0e48 && o_rates.l_fuv_erg_s > 1.0e37 &&
            o_rates.l_lw_erg_s > 1.0e37,
        "40,000 K O-star multi-band OSTAR2002 rates physical");

  check(yields.ensure_loaded() == SUCCESS && yields.is_loaded(), "IndividualStarYields.h5 loaded");
  check(yields.sn_table().present && yields.wind_table().present && yields.agb_table().present &&
            yields.pop3_table().present,
        "All 4 yield subgroups (/SN, /Wind, /AGB, /PopIII) present");

  const double agb_c = yields.interpolate_yield_msun(enzo::star::YieldTableKind::kStellarWindOrAGB,
                                                     3.0, 0.006, 6, 8.0, true);
  const double sn_o = yields.interpolate_yield_msun(enzo::star::YieldTableKind::kCoreCollapseSN,
                                                    18.0, 0.01345, 8, 8.0, true);
  const double sn_superz = yields.interpolate_yield_msun(
      enzo::star::YieldTableKind::kCoreCollapseSN, 18.0, 0.04, 26, 8.0, true);
  const double p3_pisn = yields.interpolate_yield_msun(enzo::star::YieldTableKind::kPopIIISN, 200.0,
                                                       0.0, -1, 8.0, true);
  const double p3_pisn_220 = yields.interpolate_yield_msun(enzo::star::YieldTableKind::kPopIIISN,
                                                           220.0, 0.0, -1, 8.0, true);
  check(agb_c > 1.0e-4, "FRUITY 3 Msun AGB carbon yield > 0");
  check(sn_o > 0.1, "LC18 18 Msun CCSN oxygen yield > 0.1 Msun");
  check(std::isfinite(sn_superz) && sn_superz > 1.0e-3,
        "LC18 supersolar Z=0.04 CCSN Fe yield clamps cleanly");
  check(std::fabs(p3_pisn - 97.4838475) < 0.05 && p3_pisn_220 > 105.0,
        "Heger & Woosley Pop III PISN He-core total ejecta (97.48 Msun at 200 Msun, >105 Msun at "
        "220 Msun)");

  // IMF analytical moment & slope checks
  enzo::star::ImfLookupTable salp_imf;
  salp_imf.initialize(0, 1.0, 100.0, params);
  // Exact analytical mean of dN/dM ~ M^-2.35 on [1, 100]:
  //   (1.35 / 0.35) * (1 - 100^-0.35) / (1 - 100^-1.35)
  const double salp_exact_mean =
      (1.35 / 0.35) * (1.0 - std::pow(100.0, -0.35)) / (1.0 - std::pow(100.0, -1.35));
  double salp_emp_mean = 0.0;
  constexpr int kSamples = 40000;
  for (int s = 0; s < kSamples; ++s) {
    const double u = (static_cast<double>(s) + 0.5) / static_cast<double>(kSamples);
    salp_emp_mean += salp_imf.sample_mass_msun(u);
  }
  salp_emp_mean /= static_cast<double>(kSamples);
  check(std::fabs(salp_emp_mean - salp_exact_mean) / salp_exact_mean < 5.0e-3,
        "Salpeter IMF mean mass matches analytical integral to < 0.5%");

  enzo::star::ImfLookupTable kroupa_imf;
  kroupa_imf.initialize(2, 0.08, 100.0, params);
  // Check continuity at M = 0.5 Msun and exact high-mass ratio N([10,100]) / N([1,10]) = 10^-1.3
  const double w_05_lo = enzo::star::ImfLookupTable::evaluate_dn_dlog10m(2, 0.499999, params);
  const double w_05_hi = enzo::star::ImfLookupTable::evaluate_dn_dlog10m(2, 0.500001, params);
  check(std::fabs(w_05_lo - w_05_hi) / w_05_hi < 1.0e-5,
        "Kroupa 2001 IMF continuous across 0.5 Msun break");
  int n_1_10 = 0, n_10_100 = 0;
  for (int s = 0; s < kSamples; ++s) {
    const double u = (static_cast<double>(s) + 0.5) / static_cast<double>(kSamples);
    const double m = kroupa_imf.sample_mass_msun(u);
    if (m >= 1.0 && m < 10.0) {
      ++n_1_10;
    } else if (m >= 10.0 && m <= 100.0) {
      ++n_10_100;
    }
  }
  const double kroupa_ratio =
      static_cast<double>(n_10_100) / static_cast<double>(std::max(1, n_1_10));
  const double kroupa_exact_ratio = std::pow(10.0, -1.3);
  check(std::fabs(kroupa_ratio - kroupa_exact_ratio) / kroupa_exact_ratio < 1.5e-2,
        "Kroupa 2001 high-mass dN/dM ~ M^-2.3 (M*ln10 Jacobian fixed)");

  enzo::star::ImfLookupTable chab_imf;
  chab_imf.initialize(1, 0.08, 100.0, params);
  const double ch_1_lo = enzo::star::ImfLookupTable::evaluate_dn_dlog10m(1, 0.999999, params);
  const double ch_1_hi = enzo::star::ImfLookupTable::evaluate_dn_dlog10m(1, 1.000001, params);
  check(std::fabs(ch_1_lo - ch_1_hi) / ch_1_hi < 1.0e-5,
        "Chabrier 2003 IMF continuous across 1 Msun log-normal to power-law join");

  // Chiaki et al. (2017) Pop III C/Fe boundary, Cummings+2019 IFMR at M==3.60,
  // and Ruiter+2011 2.0 Gyr knot
  check(!enzo::star::IsAbovePopIIIChiakiThreshold(0.0, 0.0, 0.75), "Zero-metal gas is Pop III");
  const double fe_solar = enzo::chem::ScaledSolarMassFraction(0.0134, 26, 0);
  check(!enzo::star::IsAbovePopIIIChiakiThreshold(0.0, fe_solar * 1.0e-6, 0.7381),
        "[Fe/H] = -6 with C=0 is below Chiaki+2017 threshold (Pop III)");
  check(enzo::star::IsAbovePopIIIChiakiThreshold(0.0, fe_solar * 1.0e-4, 0.7381),
        "[Fe/H] = -4 is above Chiaki+2017 threshold (Pop II)");

  const double wd_360 = enzo::star::ComputeCummings2019WDMassMsun(3.60);
  check(std::fabs(wd_360 - (0.187 * 3.60 + 0.184)) < 1.0e-12,
        "Cummings+2019 WD IFMR closed at M == 3.60 Msun");

  const double r_2gyr = enzo::star::Ruiter2011SNIaDTD(2.0e9, 0);
  const double r_2p1gyr = enzo::star::Ruiter2011SNIaDTD(2.1e9, 0);
  check(std::isfinite(r_2gyr) && r_2gyr > 0.0 && std::isfinite(r_2p1gyr) && r_2p1gyr > 0.0,
        "Ruiter+2011 DTD finite and positive across 2.0 Gyr deduplicated knot");

  // Verify SampleWhiteDwarfSNIaFate conditioned delay > current_age_code
  // and no BirthTime double-add
  int exploded_cnt = 0;
  int ch_seen[4] = {0, 0, 0, 0};
  for (PINT sid = 1; sid <= 2500; ++sid) {
    const auto d =
        enzo::star::SampleWhiteDwarfSNIaFate(sid, 5.0, 0.05, 0.001, 3.15576e15, 2, params);
    if (d.will_explode) {
      ++exploded_cnt;
      check(d.total_lifetime_code > 0.05, "WD SNIa explosion lifetime strictly > current WD age");
      check(d.snia_channel >= 0 && d.snia_channel < 4, "Ruiter 4-channel index in [0, 3]");
      if (d.snia_channel >= 0 && d.snia_channel < 4) {
        ch_seen[d.snia_channel]++;
      }
    }
  }
  check(exploded_cnt > 40 && exploded_cnt < 220, "Ruiter Hubble-time SNIa fraction ~ 4.3%");
  check(ch_seen[0] > 0 && ch_seen[1] > 0, "Multiple Ruiter SNIa channels sampled");

  // Verify Star::IsARadiationSource lowers min_m to ot_radiation_mass consistently for both
  // optically-thin and ray-traced sub-ionizing (LW/IR) radiation configurations.
  {
    const auto saved_p = params;
    const int saved_rt = RadiativeTransfer;
#ifdef TRANSFER
    const int saved_ot_h2 = RadiativeTransferOpticallyThinH2;
#endif
    params.radiation_min_mass = Real(8.0);
    params.ot_radiation_mass = Real(5.0);
    params.fuv_heating = 0;
    params.lw_radiation = 0;
    params.ir_radiation = 0;
    params.rt_optically_thin_ir = 1;

    const Coord p0[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
    const Real v0[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Star s6;
    s6.LoadFromPODFields(nullptr, PINT(4242), IndividualStar, NO_FEEDBACK, 0, 0, p0, v0, v0, v0,
                         Real(6.0), Real(6.0), Real(0.0), Real(0.0), Real(0.0), Real(10.0),
                         Real(0.014), Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    s6.SetBirthMass(Real(6.0));

    RadiativeTransfer = FALSE;
    params.rt_optically_thin_ir = 0;
    check(!s6.IsARadiationSource(Coord(1.0)),
          "6 Msun star is not a radiation source when RadiativeTransfer=0 and OT flags are off");

    params.rt_optically_thin_ir = 1;
    params.fuv_heating = 1;
    check(s6.IsARadiationSource(Coord(1.0)),
          "6 Msun star is a radiation source when fuv_heating=1 lowers min_m to ot_radiation_mass");
    params.fuv_heating = 0;

#ifdef TRANSFER
    RadiativeTransfer = TRUE;
    RadiativeTransferOpticallyThinH2 = TRUE;
    params.rt_optically_thin_ir = 1;
    check(!s6.IsARadiationSource(Coord(1.0)),
          "6 Msun star is inactive under RT when LW & IR are OT and sub-ionizing flags are off");

    RadiativeTransferOpticallyThinH2 = FALSE;
    check(s6.IsARadiationSource(Coord(1.0)),
          "6 Msun star is a radiation source when ray-traced LW (OpticallyThinH2=0) is active");

    RadiativeTransferOpticallyThinH2 = TRUE;
    params.rt_optically_thin_ir = 0;
    check(
        s6.IsARadiationSource(Coord(1.0)),
        "6 Msun star is a radiation source when ray-traced IR (rt_optically_thin_ir=0) is active");
    RadiativeTransferOpticallyThinH2 = saved_ot_h2;
#endif
    RadiativeTransfer = saved_rt;
    params = saved_p;
  }
}

void test_sidecars_hdf5_io_and_lifecycle() {
  static_assert(MAX_NUMBER_OF_PARTICLE_ATTRIBUTES == 4,
                "RankParticleStore must remain at 4 attributes (0 B overhead on DM particles)");
  static_assert(
      sizeof(enzo::particles::StarRecordPOD) == sizeof(enzo::particles::StarRecordPODSizeCheckRef),
      "StarRecordPOD must incur 0 B size increase");

  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(0.25);
  ComovingCoordinates = FALSE;
  GlobalDensityUnits = 1.0e-24;
  GlobalLengthUnits = 3.08567758e21;
  GlobalTimeUnits = 3.15576e14;
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
  NumberOfParticleAttributes = 4;
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);
  StarParticleTrueDeletion = TRUE;
  MultiMetals = 2;

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.clear();
  chem_cfg.follow_stellar_yields = 1;
  chem_cfg.atomic_numbers = {1, 2, 6, 8, 26, 56, 63};
  chem_cfg.track_agb_metal_density = 1;
  chem_cfg.track_sn_metal_density = 1;
  chem_cfg.snia_model = 2;

  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.clear();
  chem_tbl.ensure_schema(chem_cfg);
  const int ntags = chem_tbl.num_tags();
  check(ntags == 7 + 1 + 5, "RankStarChemicalTable schema covers 7 elements + AGB + 5 SN tracers");

  // Build 1 grid per rank on [0, 1]^3 so every rank participates in RankParticleStore & HDF5 I/O.
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    meta.TopGridDims[d] = 8 * NumberOfProcessors;
  }
  std::vector<HierarchyEntry *> entries(static_cast<std::size_t>(NumberOfProcessors), nullptr);
  for (int r = 0; r < NumberOfProcessors; ++r) {
    entries[static_cast<std::size_t>(r)] = new HierarchyEntry{};
    if (r > 0) {
      entries[static_cast<std::size_t>(r - 1)]->NextGridThisLevel =
          entries[static_cast<std::size_t>(r)];
    }
    int dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                               8 + 2 * NumberOfGhostZones};
    Coord le[MAX_DIMENSION] = {
        Coord(static_cast<double>(r) / static_cast<double>(NumberOfProcessors)), Coord(0.0),
        Coord(0.0)};
    Coord re[MAX_DIMENSION] = {
        Coord(static_cast<double>(r + 1) / static_cast<double>(NumberOfProcessors)), Coord(1.0),
        Coord(1.0)};
    grid *gd = new grid;
    gd->SetProcessorNumber(r);
    gd->SetGridID(r + 1);
    gd->PrepareGrid(3, dims, le, re, 0);
    gd->SetTime(meta.Time);
    gd->SetTimeStep(Real(0.01));
    if (r == MyProcessorNumber) {
      int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
      gd->AddFields(ftypes, 5);
      // Add 3 local stars:
      //   slot 0: active 15 Msun IndividualStar (PINT = 100 + 10*r + 1)
      //   slot 1: passive non-SNIa WD (type = 13, lifetime < age -> never enrolled on restart!)
      //   slot 2: passive unresolved < M_floor pool (type = 16 -> never enrolled!)
      gd->AllocateNewParticles(3);
      gd->SetNumberOfParticles(3);
      const double x_mid = (static_cast<double>(r) + 0.5) / static_cast<double>(NumberOfProcessors);
      const double dx = gd->GetCellWidthSafe(0);
      const double dy = gd->GetCellWidthSafe(1);
      const double dz = gd->GetCellWidthSafe(2);
      const double msun_to_dens = (SolarMass / GlobalMassUnits) / (dx * dy * dz);

      const PINT id_act = static_cast<PINT>(100 + 10 * r + 1);
      const PINT id_wd_passive = static_cast<PINT>(100 + 10 * r + 2);
      const PINT id_unres = static_cast<PINT>(100 + 10 * r + 3);
      const PINT id_deleted_ia = static_cast<PINT>(900 + 10 * r + 1);

      const FLOAT p0[3] = {Coord(x_mid), Coord(0.3), Coord(0.3)};
      const FLOAT p1[3] = {Coord(x_mid), Coord(0.5), Coord(0.5)};
      const FLOAT p2[3] = {Coord(x_mid), Coord(0.7), Coord(0.7)};
      const Real v0[3] = {Real(0), Real(0), Real(0)};
      const Real a_act[4] = {Real(0.10), Real(0.50), Real(0.014), Real(15.0)};
      const Real a_wd[4] = {Real(0.05), Real(0.10), Real(0.014), Real(4.0)};  // 0.05+0.10 < 0.25!
      const Real a_unr[4] = {Real(0.10), Real(1.0e10), Real(0.014), Real(1.4)};

      gd->SetParticleAt(0, static_cast<Real>(15.0 * msun_to_dens), id_act,
                        PARTICLE_TYPE_INDIVIDUAL_STAR, p0, v0, a_act, 4);
      gd->SetParticleAt(1, static_cast<Real>(0.87 * msun_to_dens), id_wd_passive,
                        PARTICLE_TYPE_INDIVIDUAL_STAR_WD, p1, v0, a_wd, 4);
      gd->SetParticleAt(2, static_cast<Real>(1.4 * msun_to_dens), id_unres,
                        PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED, p2, v0, a_unr, 4);

      std::vector<Real> fracs(static_cast<std::size_t>(ntags));
      auto seed_chem = [&](PINT pid, int ptype, Real bmass, std::int8_t snia_ch) {
        for (int t = 0; t < ntags; ++t) {
          fracs[static_cast<std::size_t>(t)] = static_cast<Real>(
              1.0e-4 * static_cast<double>(t + 1) + 1.0e-6 * static_cast<double>(pid));
        }
        enzo::particles::StarChemicalEntryHeaderPOD h{};
        h.id = pid;
        h.birth_time = Coord(0.10);
        h.birth_mass_msun = bmass;
        h.metallicity = Real(0.014);
        h.particle_type = ptype;
        h.snia_channel = snia_ch;
        h.pop3_flag = 0U;
        chem_tbl.upsert_entry(h, fracs.data(), ntags);
      };
      seed_chem(id_act, PARTICLE_TYPE_INDIVIDUAL_STAR, Real(15.0), -1);
      seed_chem(id_wd_passive, PARTICLE_TYPE_INDIVIDUAL_STAR_WD, Real(4.0), -1);
      seed_chem(id_unres, PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED, Real(1.4), -1);
      seed_chem(id_deleted_ia, PARTICLE_TYPE_INDIVIDUAL_STAR_WD, Real(6.0), 1);
      chem_tbl.retire_to_deleted_ledger(id_deleted_ia, Coord(0.24));
    }
    entries[static_cast<std::size_t>(r)]->GridData = gd;
  }

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, entries[0], 0);

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, 4);
  store.ingest_hierarchy(levels, 0);

  auto &star_tbl = enzo::particles::RankStarTable::instance();
  star_tbl.clear();
  check(star_tbl.rebuild_from_restart(levels) == SUCCESS, "RankStarTable::rebuild_from_restart");
  // ONLY the 15 Msun active IndividualStar (1 per rank) must be enrolled; passive WD & unresolved
  // stars must NOT enter RankStarTable!
  check(star_tbl.num_local_stars() == 1,
        "Only active IndividualStar enrolled; non-SNIa WD and unresolved stars stay passive");
  if (star_tbl.num_local_stars() == 1) {
    const auto *sc = star_tbl.indiv_sidecar_for_record(0);
    check(sc != nullptr && std::fabs(static_cast<double>(sc->birth_mass_msun) - 15.0) < 1.0e-5,
          "RankStarTable IndividualStarSidecarPOD populated with BirthMass = 15 Msun");
  }

  // Broadcast rank-0 PID so all ranks share one deterministic temp HDF5 basename.
  int root_pid = static_cast<int>(getpid());
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_pid, 1, MPI_INT, 0, MPI_COMM_WORLD);
  }
#endif
  char base_buf[256];
  std::snprintf(base_buf, sizeof(base_buf), "/tmp/enzo_test_indiv_stars_%d_np%d", root_pid,
                static_cast<int>(NumberOfProcessors));

  check(chem_tbl.write_hdf5(base_buf, meta) == SUCCESS, "Write <output>.star_abundances HDF5");
  check(chem_tbl.num_deleted_entries() == 0, "Deleted-star abundance ledger flushed on HDF5 write");

  // Clear local table and reload from HDF5, verifying local PINT filtering and abundance values!
  chem_tbl.clear();
  check(chem_tbl.read_hdf5_for_restart(base_buf) == SUCCESS,
        "Reload <output>.star_abundances HDF5 for local rank particles");
  check(chem_tbl.num_local_entries() == 3,
        "Reloaded exact 3 living star abundance entries owned by this rank");

  const PINT my_act_id = static_cast<PINT>(100 + 10 * MyProcessorNumber + 1);
  const auto *hdr = chem_tbl.find_header(my_act_id);
  const Real *reloaded_f = chem_tbl.find_fractions(my_act_id);
  check(hdr != nullptr && reloaded_f != nullptr, "Reloaded header and fractions found by PINT");
  if (hdr != nullptr && reloaded_f != nullptr) {
    const double exp_f0 = 1.0e-4 * 1.0 + 1.0e-6 * static_cast<double>(my_act_id);
    check(std::fabs(static_cast<double>(reloaded_f[0]) - exp_f0) < 1.0e-6,
          "Reloaded birth chemical fraction bit-accurate");
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::string h5_path = std::string(base_buf) + ".star_abundances";
    hid_t fid = H5Fopen(h5_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    check(fid >= 0, "Opened written .star_abundances HDF5 on root");
    if (fid >= 0) {
      htri_t has_del = H5Lexists(fid, "/DeletedStarAbundances", H5P_DEFAULT);
      check(has_del > 0, "/DeletedStarAbundances subgroup written for truly deleted SNIa stars");
      H5Fclose(fid);
    }
    std::remove(h5_path.c_str());
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif

  star_tbl.clear();
  chem_tbl.clear();
  store.unbind_to_standalone_slabs(levels, 0);
  store.shutdown();
  for (LevelHierarchyEntry *le = levels[0]; le != nullptr;) {
    LevelHierarchyEntry *nxt = le->NextGridThisLevel;
    delete le;
    le = nxt;
  }
  for (HierarchyEntry *he : entries) {
    delete he->GridData;
    delete he;
  }
}

void run_multigrid_amr_conservation_case(int feedback_mode, Real kinetic_frac) {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(0.5);
  ComovingCoordinates = FALSE;
  GlobalDensityUnits = 1.6726219e-24;  // ~1 H/cm^3
  GlobalLengthUnits = 100.0 * pc_cm;   // 100 pc box
  GlobalTimeUnits = Myr_s;             // 1 Myr
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
  const double vel_units = GlobalLengthUnits / GlobalTimeUnits;

  Gamma = static_cast<Real>(5.0 / 3.0);
  DualEnergyFormalism = TRUE;
  HydroMethod = MHD_RK;
  MultiSpecies = 1;
  MultiMetals = 2;
  NumberOfGhostZones = 3;
  RefineBy = 2;
  MaximumRefinementLevel = 1;
  NumberOfParticleAttributes = 4;
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);
  StarParticleTrueDeletion = TRUE;
  PopIIISupernovaExplosions = TRUE;

  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    meta.TopGridDims[d] = 16;
  }

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.clear();
  chem_cfg.follow_stellar_yields = 1;
  chem_cfg.atomic_numbers = {1, 2, 6, 7, 8, 12, 14, 26, 38, 56, 63};
  chem_cfg.track_agb_metal_density = 1;
  chem_cfg.track_sn_metal_density = 1;
  chem_cfg.snia_model = 2;
  chem_cfg.rprocess_model = 1;

  auto &params = enzo::star::GlobalIndividualStarParams();
  params.reset_defaults();
  params.feedback_radius_pc =
      static_cast<Real>(14.0);  // Spans multiple grids + AMR coarse-fine seam!
  params.feedback_overlap_sample = 16;
  params.feedback_mode = feedback_mode;
  params.feedback_kinetic_fraction = kinetic_frac;
  params.rprocess_min_mass = static_cast<Real>(14.0);
  params.rprocess_max_mass = static_cast<Real>(16.0);
  params.rprocess_mass = static_cast<Real>(0.25);

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, true, true);
  schema.add_mhd(true, false, false);
  schema.add_species(1);
  schema.add_metals(true);
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, chem_cfg);

  // 4 root grids (2x2x1) + 1 refined level-1 subgrid distributed round-robin across MPI ranks.
  HierarchyEntry *roots[4] = {nullptr, nullptr, nullptr, nullptr};
  auto init_mhd_chem_grid = [&](grid &gd) {
    gd.ApplyFieldSchema(schema);
    gd.AllocateGrids();
    const int nx = gd.GetGridDimension(0);
    const int ny = gd.GetGridDimension(1);
    const int nz = gd.GetGridDimension(2);
    const int sz = nx * ny * nz;
    Real *rho = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density));
    Real *te = gd.AccessBaryonField(gd.FindBaryonFieldIndex(TotalEnergy));
    Real *ge = gd.AccessBaryonField(gd.FindBaryonFieldIndex(InternalEnergy));
    Real *vx = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity1));
    Real *vy = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity2));
    Real *vz = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity3));
    Real *bx = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Bfield1));
    Real *by = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Bfield2));
    Real *bz = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Bfield3));
    Real *hi = gd.AccessBaryonField(gd.FindBaryonFieldIndex(HIDensity));
    Real *hii = gd.AccessBaryonField(gd.FindBaryonFieldIndex(HIIDensity));
    Real *hei = gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIDensity));
    Real *heii = gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIIDensity));
    Real *heiii = gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIIIDensity));
    Real *de = gd.AccessBaryonField(gd.FindBaryonFieldIndex(ElectronDensity));
    Real *met = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity));

    for (int idx = 0; idx < sz; ++idx) {
      const Real d0 = Real(1.8);
      const Real u0 = Real(0.12), v0 = Real(-0.07), w0 = Real(0.05);
      const Real b0 = Real(0.35), b1 = Real(-0.25), b2 = Real(0.15);
      const Real ge0 = Real(1.25);
      rho[idx] = d0;
      vx[idx] = u0;
      vy[idx] = v0;
      vz[idx] = w0;
      bx[idx] = b0;
      by[idx] = b1;
      bz[idx] = b2;
      ge[idx] = ge0;
      te[idx] = ge0 + Real(0.5) * (u0 * u0 + v0 * v0 + w0 * w0) +
                Real(0.5) * (b0 * b0 + b1 * b1 + b2 * b2) / d0;
      met[idx] = Real(0.01) * d0;
      const Real h_tot = Real(0.75) * Real(0.99) * d0;
      const Real he_tot = Real(0.25) * Real(0.99) * d0;
      hi[idx] = Real(0.7) * h_tot;
      hii[idx] = Real(0.3) * h_tot;
      hei[idx] = Real(0.8) * he_tot;
      heii[idx] = Real(0.15) * he_tot;
      heiii[idx] = Real(0.05) * he_tot;
      de[idx] = hii[idx] + Real(0.25) * heii[idx] + Real(0.5) * heiii[idx];
    }
    enzo::chem::InitializeGridChemicalTracerFields(gd, nullptr, chem_cfg);
  };

  for (int g = 0; g < 4; ++g) {
    roots[g] = new HierarchyEntry{};
    if (g > 0) {
      roots[g - 1]->NextGridThisLevel = roots[g];
    }
    const int ix = g % 2;
    const int iy = g / 2;
    int dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                               16 + 2 * NumberOfGhostZones};
    Coord le[MAX_DIMENSION] = {Coord(0.5 * ix), Coord(0.5 * iy), Coord(0.0)};
    Coord re[MAX_DIMENSION] = {Coord(0.5 * (ix + 1)), Coord(0.5 * (iy + 1)), Coord(1.0)};
    grid *gd = new grid;
    const int owner = g % NumberOfProcessors;
    gd->SetProcessorNumber(owner);
    gd->SetGridID(g + 1);
    gd->PrepareGrid(3, dims, le, re, 0);
    gd->SetTime(meta.Time);
    gd->SetTimeStep(Real(0.01));
    if (owner == MyProcessorNumber) {
      init_mhd_chem_grid(*gd);
    }
    roots[g]->GridData = gd;
  }

  HierarchyEntry *sub = new HierarchyEntry{};
  sub->ParentGrid = roots[0];
  roots[0]->NextGridNextLevel = sub;
  {
    int sdims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                                8 + 2 * NumberOfGhostZones};
    Coord sle[MAX_DIMENSION] = {Coord(0.25), Coord(0.25), Coord(0.25)};
    Coord sre[MAX_DIMENSION] = {Coord(0.50), Coord(0.50), Coord(0.50)};
    grid *sgd = new grid;
    const int sowner = (NumberOfProcessors > 1) ? 1 : 0;
    sgd->SetProcessorNumber(sowner);
    sgd->SetGridID(100);
    sgd->PrepareGrid(3, sdims, sle, sre, 0);
    sgd->SetTime(meta.Time);
    sgd->SetTimeStep(Real(0.005));
    if (sowner == MyProcessorNumber) {
      init_mhd_chem_grid(*sgd);
    }
    sub->GridData = sgd;
  }

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, roots[0], 0);
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.invalidate_all();
  aabb.ensure_built(levels, 0, 1);

  const auto yield_channels = enzo::star::BuildIndividualStarYieldChannels();
  const int n_ych = static_cast<int>(yield_channels.size());

  // Snapshot per-leaf-cell conserved densities before injection and integrate cell-by-cell
  // differences (after_cell - before_cell) * V_cell so untouched background gas (~5,100x larger
  // than the injected ejecta) never causes floating-point cancellation across rank partitions.
  struct LeafCellSnapshot {
    double vc = 0.0;
    double d = 0.0;
    double px = 0.0, py = 0.0, pz = 0.0;
    double et = 0.0;
    double emag = 0.0;
    double h = 0.0;
    double he = 0.0;
    std::vector<double> yields;
  };

  struct ConservedDelta {
    double d_mass = 0.0;
    double d_mom[3] = {0.0, 0.0, 0.0};
    double d_e_tot = 0.0;
    double d_e_mag = 0.0;
    double before_e_mag = 0.0;
    double d_h_mass = 0.0;
    double d_he_mass = 0.0;
    double max_charge_err = 0.0;
    std::vector<double> d_yields;
  };

  auto collect_leaf_snapshots = [&]() -> std::vector<LeafCellSnapshot> {
    std::vector<LeafCellSnapshot> snaps;
    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int nx = g->GetGridDimension(0);
        const int ny = g->GetGridDimension(1);
        const int gs0 = g->GetGridStartIndex(0), ge0 = g->GetGridEndIndex(0);
        const int gs1 = g->GetGridStartIndex(1), ge1 = g->GetGridEndIndex(1);
        const int gs2 = g->GetGridStartIndex(2), ge2 = g->GetGridEndIndex(2);
        const Coord dx0 = g->GetCellWidthSafe(0);
        const Coord dx1 = g->GetCellWidthSafe(1);
        const Coord dx2 = g->GetCellWidthSafe(2);
        const double vc =
            static_cast<double>(dx0) * static_cast<double>(dx1) * static_cast<double>(dx2);

        const Real *rho = g->AccessBaryonField(g->FindBaryonFieldIndex(Density));
        const Real *te = g->AccessBaryonField(g->FindBaryonFieldIndex(TotalEnergy));
        const Real *vx = g->AccessBaryonField(g->FindBaryonFieldIndex(Velocity1));
        const Real *vy = g->AccessBaryonField(g->FindBaryonFieldIndex(Velocity2));
        const Real *vz = g->AccessBaryonField(g->FindBaryonFieldIndex(Velocity3));
        const Real *bx = g->AccessBaryonField(g->FindBaryonFieldIndex(Bfield1));
        const Real *by = g->AccessBaryonField(g->FindBaryonFieldIndex(Bfield2));
        const Real *bz = g->AccessBaryonField(g->FindBaryonFieldIndex(Bfield3));
        const Real *hi = g->AccessBaryonField(g->FindBaryonFieldIndex(HIDensity));
        const Real *hii = g->AccessBaryonField(g->FindBaryonFieldIndex(HIIDensity));
        const Real *hei = g->AccessBaryonField(g->FindBaryonFieldIndex(HeIDensity));
        const Real *heii = g->AccessBaryonField(g->FindBaryonFieldIndex(HeIIDensity));
        const Real *heiii = g->AccessBaryonField(g->FindBaryonFieldIndex(HeIIIDensity));

        std::vector<const Real *> y_ptrs(static_cast<std::size_t>(n_ych), nullptr);
        for (int c = 0; c < n_ych; ++c) {
          const int fi = g->FindBaryonFieldIndex(yield_channels[static_cast<std::size_t>(c)]);
          if (fi >= 0) {
            y_ptrs[static_cast<std::size_t>(c)] = g->AccessBaryonField(fi);
          }
        }

        for (int k = gs2; k <= ge2; ++k) {
          const Coord cz = g->GetCellLeftEdge(2, k) + Coord(0.5) * dx2;
          for (int j = gs1; j <= ge1; ++j) {
            const Coord cy = g->GetCellLeftEdge(1, j) + Coord(0.5) * dx1;
            for (int i = gs0; i <= ge0; ++i) {
              const Coord cx = g->GetCellLeftEdge(0, i) + Coord(0.5) * dx0;
              const Coord pt[3] = {cx, cy, cz};
              if (l == 0 && aabb.point_in_any_grid(1, pt)) {
                continue;  // Skip coarse cells covered by level 1
              }
              const int idx = (k * ny + j) * nx + i;
              const double d = static_cast<double>(rho[idx]);
              const double b2 = static_cast<double>(bx[idx]) * static_cast<double>(bx[idx]) +
                                static_cast<double>(by[idx]) * static_cast<double>(by[idx]) +
                                static_cast<double>(bz[idx]) * static_cast<double>(bz[idx]);
              LeafCellSnapshot cs{};
              cs.vc = vc;
              cs.d = d;
              cs.px = d * static_cast<double>(vx[idx]);
              cs.py = d * static_cast<double>(vy[idx]);
              cs.pz = d * static_cast<double>(vz[idx]);
              cs.et = d * static_cast<double>(te[idx]);
              cs.emag = 0.5 * b2;
              cs.h = static_cast<double>(hi[idx]) + static_cast<double>(hii[idx]);
              cs.he = static_cast<double>(hei[idx]) + static_cast<double>(heii[idx]) +
                      static_cast<double>(heiii[idx]);
              cs.yields.assign(static_cast<std::size_t>(n_ych), 0.0);
              for (int c = 0; c < n_ych; ++c) {
                if (y_ptrs[static_cast<std::size_t>(c)] != nullptr) {
                  cs.yields[static_cast<std::size_t>(c)] =
                      static_cast<double>(y_ptrs[static_cast<std::size_t>(c)][idx]);
                }
              }
              snaps.push_back(std::move(cs));
            }
          }
        }
      }
    }
    return snaps;
  };

  auto measure_delta = [&](const std::vector<LeafCellSnapshot> &before_snaps) -> ConservedDelta {
    ConservedDelta loc{};
    loc.d_yields.assign(static_cast<std::size_t>(n_ych), 0.0);
    std::size_t cursor = 0;
    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int nx = g->GetGridDimension(0);
        const int ny = g->GetGridDimension(1);
        const int gs0 = g->GetGridStartIndex(0), ge0 = g->GetGridEndIndex(0);
        const int gs1 = g->GetGridStartIndex(1), ge1 = g->GetGridEndIndex(1);
        const int gs2 = g->GetGridStartIndex(2), ge2 = g->GetGridEndIndex(2);
        const Coord dx0 = g->GetCellWidthSafe(0);
        const Coord dx1 = g->GetCellWidthSafe(1);
        const Coord dx2 = g->GetCellWidthSafe(2);

        const Real *rho = g->AccessBaryonField(g->FindBaryonFieldIndex(Density));
        const Real *te = g->AccessBaryonField(g->FindBaryonFieldIndex(TotalEnergy));
        const Real *vx = g->AccessBaryonField(g->FindBaryonFieldIndex(Velocity1));
        const Real *vy = g->AccessBaryonField(g->FindBaryonFieldIndex(Velocity2));
        const Real *vz = g->AccessBaryonField(g->FindBaryonFieldIndex(Velocity3));
        const Real *bx = g->AccessBaryonField(g->FindBaryonFieldIndex(Bfield1));
        const Real *by = g->AccessBaryonField(g->FindBaryonFieldIndex(Bfield2));
        const Real *bz = g->AccessBaryonField(g->FindBaryonFieldIndex(Bfield3));
        const Real *hi = g->AccessBaryonField(g->FindBaryonFieldIndex(HIDensity));
        const Real *hii = g->AccessBaryonField(g->FindBaryonFieldIndex(HIIDensity));
        const Real *hei = g->AccessBaryonField(g->FindBaryonFieldIndex(HeIDensity));
        const Real *heii = g->AccessBaryonField(g->FindBaryonFieldIndex(HeIIDensity));
        const Real *heiii = g->AccessBaryonField(g->FindBaryonFieldIndex(HeIIIDensity));
        const Real *de = g->AccessBaryonField(g->FindBaryonFieldIndex(ElectronDensity));

        std::vector<const Real *> y_ptrs(static_cast<std::size_t>(n_ych), nullptr);
        for (int c = 0; c < n_ych; ++c) {
          const int fi = g->FindBaryonFieldIndex(yield_channels[static_cast<std::size_t>(c)]);
          if (fi >= 0) {
            y_ptrs[static_cast<std::size_t>(c)] = g->AccessBaryonField(fi);
          }
        }

        for (int k = gs2; k <= ge2; ++k) {
          const Coord cz = g->GetCellLeftEdge(2, k) + Coord(0.5) * dx2;
          for (int j = gs1; j <= ge1; ++j) {
            const Coord cy = g->GetCellLeftEdge(1, j) + Coord(0.5) * dx1;
            for (int i = gs0; i <= ge0; ++i) {
              const Coord cx = g->GetCellLeftEdge(0, i) + Coord(0.5) * dx0;
              const Coord pt[3] = {cx, cy, cz};
              if (l == 0 && aabb.point_in_any_grid(1, pt)) {
                continue;
              }
              const LeafCellSnapshot &bs = before_snaps[cursor++];
              const int idx = (k * ny + j) * nx + i;
              const double d = static_cast<double>(rho[idx]);
              const double b2 = static_cast<double>(bx[idx]) * static_cast<double>(bx[idx]) +
                                static_cast<double>(by[idx]) * static_cast<double>(by[idx]) +
                                static_cast<double>(bz[idx]) * static_cast<double>(bz[idx]);
              const double px = d * static_cast<double>(vx[idx]);
              const double py = d * static_cast<double>(vy[idx]);
              const double pz = d * static_cast<double>(vz[idx]);
              const double et = d * static_cast<double>(te[idx]);
              const double emag = 0.5 * b2;
              const double h = static_cast<double>(hi[idx]) + static_cast<double>(hii[idx]);
              const double he = static_cast<double>(hei[idx]) + static_cast<double>(heii[idx]) +
                                static_cast<double>(heiii[idx]);

              loc.d_mass += bs.vc * (d - bs.d);
              loc.d_mom[0] += bs.vc * (px - bs.px);
              loc.d_mom[1] += bs.vc * (py - bs.py);
              loc.d_mom[2] += bs.vc * (pz - bs.pz);
              loc.d_e_tot += bs.vc * (et - bs.et);
              loc.d_e_mag += bs.vc * (emag - bs.emag);
              loc.before_e_mag += bs.vc * bs.emag;
              loc.d_h_mass += bs.vc * (h - bs.h);
              loc.d_he_mass += bs.vc * (he - bs.he);

              const double exp_de = static_cast<double>(hii[idx]) +
                                    0.25 * static_cast<double>(heii[idx]) +
                                    0.5 * static_cast<double>(heiii[idx]);
              loc.max_charge_err =
                  std::max(loc.max_charge_err, std::fabs(static_cast<double>(de[idx]) - exp_de));
              for (int c = 0; c < n_ych; ++c) {
                if (y_ptrs[static_cast<std::size_t>(c)] != nullptr) {
                  const double yc = static_cast<double>(y_ptrs[static_cast<std::size_t>(c)][idx]);
                  loc.d_yields[static_cast<std::size_t>(c)] +=
                      bs.vc * (yc - bs.yields[static_cast<std::size_t>(c)]);
                }
              }
            }
          }
        }
      }
    }

    ConservedDelta glb = loc;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      double s_in[9] = {loc.d_mass,  loc.d_mom[0],     loc.d_mom[1], loc.d_mom[2], loc.d_e_tot,
                        loc.d_e_mag, loc.before_e_mag, loc.d_h_mass, loc.d_he_mass};
      double s_out[9] = {};
      MPI_Allreduce(s_in, s_out, 9, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      glb.d_mass = s_out[0];
      glb.d_mom[0] = s_out[1];
      glb.d_mom[1] = s_out[2];
      glb.d_mom[2] = s_out[3];
      glb.d_e_tot = s_out[4];
      glb.d_e_mag = s_out[5];
      glb.before_e_mag = s_out[6];
      glb.d_h_mass = s_out[7];
      glb.d_he_mass = s_out[8];
      MPI_Allreduce(&loc.max_charge_err, &glb.max_charge_err, 1, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
      MPI_Allreduce(loc.d_yields.data(), glb.d_yields.data(), n_ych, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif
    return glb;
  };

  const std::vector<LeafCellSnapshot> before_snaps = collect_leaf_snapshots();

  // Construct two overlapping stars straddling the 4-grid / AMR / MPI seam at (0.49, 0.49, 0.48):
  //   Star A (owned by rank 0): 15 Msun CCSN + r-process progenitor at v_A = (0.30, -0.20, 0.10)
  //   Star B (owned by rank (1 % np)): sCh-channel Type Ia WD moving at v_B = (-0.15, 0.25, -0.12)
  const double msun_to_code_mass = SolarMass / GlobalMassUnits;
  const double erg_to_code_energy = 1.0 / (GlobalMassUnits * vel_units * vel_units);
  const Real root_dx = static_cast<Real>(1.0 / 16.0);

  Star star_a;
  const FLOAT pos_a[3] = {Coord(0.49), Coord(0.49), Coord(0.48)};
  const Real vel_a[3] = {Real(0.30), Real(-0.20), Real(0.10)};
  const Real z3[3] = {Real(0), Real(0), Real(0)};
  star_a.LoadFromPODFields(nullptr, 5001, IndividualStar, INDIVIDUAL_STAR_SNII, 0, 1, pos_a, vel_a,
                           z3, z3, Real(14.5), Real(15.0), Real(0), Real(0), Coord(0.0), Real(0.4),
                           Real(0.01345), Real(0), Real(0), false, 0, nullptr, nullptr);
  star_a.LoadIndividualSidecarFields(Real(15.0), Real(0.5), Real(0.0), 30000.0, 5.0e11, 1.0e4,
                                     2.0e4, 0.0, -1, 0U, 1U);

  Star star_b;
  const FLOAT pos_b[3] = {Coord(0.51), Coord(0.50), Coord(0.50)};
  const Real vel_b[3] = {Real(-0.15), Real(0.25), Real(-0.12)};
  star_b.LoadFromPODFields(nullptr, 5002, IndividualStarWD, INDIVIDUAL_STAR_SNIA, 0, 2, pos_b,
                           vel_b, z3, z3, Real(0.95), Real(0.95), Real(0), Real(0), Coord(0.0),
                           Real(0.45), Real(0.014), Real(0), Real(0), false, 0, nullptr, nullptr);
  star_b.LoadIndividualSidecarFields(Real(5.5), Real(4.5), Real(0.0), 0.0, 0.0, 0.0, 0.0, 0.0,
                                     /*snia_ch=sCh*/ 1, 0U, 0U);

  // Evaluate exact expected table events on every rank for global conservation comparison,
  // while emitting each proxy ONLY from its owning MPI rank!
  Star star_a_ref = star_a;
  Star star_b_ref = star_b;
  enzo::star::IndividualStarFeedbackEvent ev_a{}, ev_b{};
  check(enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
            star_a_ref, meta.Time, Real(0.01), root_dx, static_cast<Real>(GlobalDensityUnits),
            static_cast<Real>(GlobalLengthUnits), static_cast<Real>(GlobalTimeUnits),
            static_cast<Real>(vel_units), yield_channels, ev_a),
        "15 Msun CCSN event evaluated");
  check(enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
            star_b_ref, meta.Time, Real(0.01), root_dx, static_cast<Real>(GlobalDensityUnits),
            static_cast<Real>(GlobalLengthUnits), static_cast<Real>(GlobalTimeUnits),
            static_cast<Real>(vel_units), yield_channels, ev_b),
        "sCh Type Ia SN event evaluated");

  std::vector<enzo::particles::SphereSourceProxyPOD> local_proxies;
  std::vector<double> local_yields;
  auto emit_proxy = [&](const Star &s, const enzo::star::IndividualStarFeedbackEvent &ev) {
    enzo::particles::SphereSourceProxyPOD prx{};
    for (int d = 0; d < 3; ++d) {
      prx.pos[d] = s.GetPositionPtr()[d];
      prx.vel[d] = s.GetVelocityPtr()[d];
    }
    prx.ejecta_density = ev.ejecta_mass_msun * msun_to_code_mass;
    prx.ejecta_metal_density = ev.ejecta_metal_msun * msun_to_code_mass;
    prx.ejecta_h_mass = ev.ejecta_h_msun * msun_to_code_mass;
    prx.ejecta_he_mass = ev.ejecta_he_msun * msun_to_code_mass;
    prx.radius = ev.radius_code;
    prx.source_id = s.GetIDValue();
    prx.star_type = static_cast<std::int32_t>(s.GetTypeValue());
    prx.mode =
        static_cast<std::int32_t>(enzo::particles::DistributedSourceMode::kIndividualStarFeedback);
    prx.min_level = 0;
    prx.max_level = MAX_DEPTH_OF_HIERARCHY - 1;
    prx.overlap_nsample = 16;
    prx.yield_offset = static_cast<std::int32_t>(local_yields.size());
    for (double ym : ev.channel_yields_msun) {
      local_yields.push_back(ym * msun_to_code_mass);
    }
    const bool norm_ok = enzo::particles::NormalizeIndividualStarSourceProxy(
        levels, prx, ev.total_energy_erg * erg_to_code_energy, ev.kinetic_fraction);
    check(norm_ok, "NormalizeIndividualStarSourceProxy found positive AMR leaf volume");
    local_proxies.push_back(prx);
  };

  if (MyProcessorNumber == 0) {
    emit_proxy(star_a, ev_a);
  }
  if (MyProcessorNumber == (1 % NumberOfProcessors)) {
    emit_proxy(star_b, ev_b);
  }

  check(enzo::particles::ExecuteMultiGridSources(levels, 0, local_proxies, 0, &yield_channels,
                                                 &local_yields) == SUCCESS,
        "ExecuteMultiGridSources kIndividualStarFeedback succeeded");

  const ConservedDelta delta = measure_delta(before_snaps);

  const double m_a = ev_a.ejecta_mass_msun * msun_to_code_mass;
  const double m_b = ev_b.ejecta_mass_msun * msun_to_code_mass;
  const double exp_dm = m_a + m_b;
  const double exp_dpx = m_a * static_cast<double>(vel_a[0]) + m_b * static_cast<double>(vel_b[0]);
  const double exp_dpy = m_a * static_cast<double>(vel_a[1]) + m_b * static_cast<double>(vel_b[1]);
  const double exp_dpz = m_a * static_cast<double>(vel_a[2]) + m_b * static_cast<double>(vel_b[2]);
  const double v2_a = static_cast<double>(vel_a[0]) * static_cast<double>(vel_a[0]) +
                      static_cast<double>(vel_a[1]) * static_cast<double>(vel_a[1]) +
                      static_cast<double>(vel_a[2]) * static_cast<double>(vel_a[2]);
  const double v2_b = static_cast<double>(vel_b[0]) * static_cast<double>(vel_b[0]) +
                      static_cast<double>(vel_b[1]) * static_cast<double>(vel_b[1]) +
                      static_cast<double>(vel_b[2]) * static_cast<double>(vel_b[2]);
  const double exp_dE = (ev_a.total_energy_erg + ev_b.total_energy_erg) * erg_to_code_energy +
                        0.5 * m_a * v2_a + 0.5 * m_b * v2_b;
  const double exp_dh = (ev_a.ejecta_h_msun + ev_b.ejecta_h_msun) * msun_to_code_mass;
  const double exp_dhe = (ev_a.ejecta_he_msun + ev_b.ejecta_he_msun) * msun_to_code_mass;

  check(std::fabs(delta.d_mass - exp_dm) / std::max(exp_dm, 1.0e-30) < kRelTol,
        "Exact total ejecta mass conservation across 2-level AMR & MPI seams");
  const double p_scale =
      std::max({std::fabs(exp_dpx), std::fabs(exp_dpy), std::fabs(exp_dpz), 1.0e-12});
  check(std::fabs(delta.d_mom[0] - exp_dpx) / p_scale < kRelTol &&
            std::fabs(delta.d_mom[1] - exp_dpy) / p_scale < kRelTol &&
            std::fabs(delta.d_mom[2] - exp_dpz) / p_scale < kRelTol,
        "Exact Galilean-invariant linear momentum conservation (0 spurious radial momentum)");
  check(std::fabs(delta.d_e_tot - exp_dE) / std::max(exp_dE, 1.0e-30) < kRelTol,
        "Exact total (thermal + kinetic + magnetic) energy conservation");
  check(std::fabs(delta.d_e_mag) / std::max(delta.before_e_mag, 1.0e-30) < kRelTol,
        "Volumetric magnetic energy 0.5*B^2 strictly invariant");
  check(std::fabs(delta.d_h_mass - exp_dh) / std::max(exp_dh, 1.0e-30) < kRelTol,
        "Exact Hydrogen yield conservation across HI + HII");
  check(std::fabs(delta.d_he_mass - exp_dhe) / std::max(exp_dhe, 1.0e-30) < kRelTol,
        "Exact Helium yield conservation across HeI + HeII + HeIII");
  check(delta.max_charge_err < ((sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12),
        "ElectronDensity charge neutrality preserved in every leaf cell");

  int checked_nonzero_channels = 0;
  for (int c = 0; c < n_ych; ++c) {
    const double exp_yc = (ev_a.channel_yields_msun[static_cast<std::size_t>(c)] +
                           ev_b.channel_yields_msun[static_cast<std::size_t>(c)]) *
                          msun_to_code_mass;
    const double got_yc = delta.d_yields[static_cast<std::size_t>(c)];
    if (exp_yc > 0.0) {
      ++checked_nonzero_channels;
      check(std::fabs(got_yc - exp_yc) / exp_yc < kRelTol,
            "Exact individual element / nucleosynthetic channel yield conservation");
    } else {
      check(std::fabs(got_yc) < ((sizeof(Real) == 4) ? 1.0e-6 : 1.0e-13),
            "Uninjected nucleosynthetic channel (e.g. AGB / non-sCh SNIa) received 0 mass");
    }
  }
  check(checked_nonzero_channels >= 12,
        "Verified >= 12 active element & channel yields (C,N,O,Mg,Si,Fe,Sr,Ba,Eu + SNII + SNIa_sCh "
        "+ RProcess)");

  for (int l = 0; l <= 1; ++l) {
    for (LevelHierarchyEntry *le = levels[l]; le != nullptr;) {
      LevelHierarchyEntry *nxt = le->NextGridThisLevel;
      delete le;
      le = nxt;
    }
  }
  delete sub->GridData;
  delete sub;
  for (int g = 0; g < 4; ++g) {
    delete roots[g]->GridData;
    delete roots[g];
  }
}

void test_individual_star_maker_on_grid() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(0.1);
  ComovingCoordinates = FALSE;
  GlobalDensityUnits = 1.6726219e-21;  // ~1000 H/cm^3 dense GMC core
  GlobalLengthUnits = 20.0 * pc_cm;    // 20 pc grid -> dx = 2.5 pc
  GlobalTimeUnits = Myr_s;
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);

  Gamma = static_cast<Real>(5.0 / 3.0);
  DualEnergyFormalism = TRUE;
  HydroMethod = PPM_DirectEuler;
  MultiSpecies = 0;
  MultiMetals = 2;
  NumberOfGhostZones = 3;
  NumberOfParticleAttributes = 4;
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);
  StarMakerOverDensityThreshold = static_cast<Real>(100.0);
  StarMakerMassEfficiency = static_cast<Real>(1.0);
  StarMakerUseJeansMass = TRUE;

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.clear();
  chem_cfg.follow_stellar_yields = 1;
  chem_cfg.atomic_numbers = {6, 8, 26};

  auto &params = enzo::star::GlobalIndividualStarParams();
  params.reset_defaults();
  params.imf_type = 2;  // Kroupa
  params.imf_lower_mass_cutoff = static_cast<Real>(0.2);
  params.imf_upper_mass_cutoff = static_cast<Real>(40.0);
  params.imf_mass_floor = static_cast<Real>(2.0);
  params.sf_gas_mass_threshold = static_cast<Real>(80.0);
  params.imf_seed = 424242;
  params.check_velocity_div = 1;
  enzo::star::PrimaryImfTable().clear();
  enzo::star::PrimaryImfTable().initialize(
      params.imf_type, static_cast<double>(params.imf_lower_mass_cutoff),
      static_cast<double>(params.imf_upper_mass_cutoff), params);
  check(enzo::star::PrimaryImfTable().is_initialized(),
        "PrimaryImfTable initialized cleanly before per-grid maker execution");

  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.clear();
  chem_tbl.ensure_schema(chem_cfg);

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, true, true);
  schema.add_metals(true);
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, chem_cfg);

  int dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                             8 + 2 * NumberOfGhostZones};
  Coord le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  grid gd;
  gd.SetProcessorNumber(MyProcessorNumber);
  gd.SetGridID(77);
  gd.PrepareGrid(3, dims, le, re, 0);
  gd.SetTime(meta.Time);
  gd.SetTimeStep(Real(0.2));
  gd.ApplyFieldSchema(schema);
  gd.AllocateGrids();

  const int nx = gd.GetGridDimension(0);
  const int ny = gd.GetGridDimension(1);
  const int nz = gd.GetGridDimension(2);
  const int sz = nx * ny * nz;
  Real *rho = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density));
  Real *te = gd.AccessBaryonField(gd.FindBaryonFieldIndex(TotalEnergy));
  Real *ge = gd.AccessBaryonField(gd.FindBaryonFieldIndex(InternalEnergy));
  Real *vx = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity1));
  Real *vy = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity2));
  Real *vz = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity3));
  Real *met = gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity));
  std::vector<Real> temp(static_cast<std::size_t>(sz), Real(50.0));
  std::vector<Real> dm(static_cast<std::size_t>(sz), Real(0.0));

  const double cell_vol = std::pow(static_cast<double>(gd.GetCellWidthSafe(0)), 3.0);
  const double code_dens_to_msun = (cell_vol * GlobalMassUnits) / SolarMass;
  double gas_mass_before_msun = 0.0;

  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const int idx = (k * ny + j) * nx + i;
        // Put a sub-threshold dense clump earlier in the same x-row (i=4) and a super-threshold
        // converging clump later in the SAME x-row (i=8) to verify donor Bug #2 (continue vs break)
        Real d_val = Real(0.01);
        if (j >= 5 && j <= 7 && k >= 5 && k <= 7) {
          if (i == 4) {
            d_val = Real(0.30);  // dense enough to trigger stencil check, too small for upper IMF!
            temp[static_cast<std::size_t>(idx)] = Real(30.0);
          } else if (i >= 7 && i <= 9) {
            d_val = Real(4.0);  // cold converging Jeans-unstable GMC core
            temp[static_cast<std::size_t>(idx)] = Real(30.0);
          }
        }
        rho[idx] = d_val;
        vx[idx] = static_cast<Real>(-0.05 * (i - 8));
        vy[idx] = static_cast<Real>(-0.05 * (j - 6));
        vz[idx] = static_cast<Real>(-0.05 * (k - 6));
        ge[idx] = Real(0.1);
        te[idx] = ge[idx] + Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
        met[idx] = Real(0.014) * d_val;
        if (i >= gd.GetGridStartIndex(0) && i <= gd.GetGridEndIndex(0) &&
            j >= gd.GetGridStartIndex(1) && j <= gd.GetGridEndIndex(1) &&
            k >= gd.GetGridStartIndex(2) && k <= gd.GetGridEndIndex(2)) {
          gas_mass_before_msun += static_cast<double>(d_val) * code_dens_to_msun;
        }
      }
    }
  }
  enzo::chem::InitializeGridChemicalTracerFields(gd, nullptr, chem_cfg);

  grid tg;
  tg.AllocateNewParticles(512);
  int n_created = 0;
  check(enzo::star::RunIndividualStarMakerOnGrid(gd, dm.data(), temp.data(), Real(0.5), 512,
                                                 n_created, tg,
                                                 /*color_fields_are_fractions=*/false) == SUCCESS,
        "RunIndividualStarMakerOnGrid succeeded");
  check(
      n_created >= 2,
      "Stars formed past earlier sub-threshold clump in same x-row (break->continue fix verified)");

  double gas_mass_after_msun = 0.0;
  for (int k = gd.GetGridStartIndex(2); k <= gd.GetGridEndIndex(2); ++k) {
    for (int j = gd.GetGridStartIndex(1); j <= gd.GetGridEndIndex(1); ++j) {
      for (int i = gd.GetGridStartIndex(0); i <= gd.GetGridEndIndex(0); ++i) {
        const int idx = (k * ny + j) * nx + i;
        gas_mass_after_msun += static_cast<double>(rho[idx]) * code_dens_to_msun;
      }
    }
  }

  double star_mass_sum_msun = 0.0;
  int n_resolved = 0, n_unres_positive = 0;
  for (int p = 0; p < n_created; ++p) {
    const int pt = tg.GetParticleTypeAt(p);
    const double pm_msun = static_cast<double>(tg.GetParticleAttributeAt(3, p));
    star_mass_sum_msun += pm_msun;
    if (pt == -PARTICLE_TYPE_INDIVIDUAL_STAR) {
      ++n_resolved;
      check(pm_msun >= 2.0, "Resolved IndividualStar has BirthMass >= M_floor");
    } else if (pt == PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED) {
      ++n_unres_positive;
    }
    check(chem_tbl.claim_next_pending_grid_birth(&gd, static_cast<PINT>(1000 + p)),
          "FIFO pre-ID birth chemical record claimed cleanly");
  }
  check(n_resolved >= 1 && n_unres_positive >= 1,
        "Created both resolved (-12) and passive positive (+16) unresolved pooled star particles");
  check(!chem_tbl.has_pending_grid_births(&gd), "Zero unclaimed pending chemical birth records");
  check(std::fabs((gas_mass_before_msun - gas_mass_after_msun) - star_mass_sum_msun) /
                star_mass_sum_msun <
            ((sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11),
        "Exact gas-to-star mass conservation in IndividualStarMaker");
  chem_tbl.clear();
}

// C1: Collective safety of Star::ComputePhotonRates when Ostar2002Table is NOT yet loaded
// (must run in main() BEFORE test_tables_and_physics_models loads Ostar2002Table::instance()).
void test_blackbody_only_collective_safety_before_ostar_load() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  auto &params = enzo::star::GlobalIndividualStarParams();
  params.reset_defaults();
  check(enzo::star::ParsecZamsTable::instance().ensure_loaded(params.table_directory) == SUCCESS,
        "ParsecZamsTable loaded for pre-OSTAR2002 collective safety test");
  check(!enzo::star::Ostar2002Table::instance().is_loaded(),
        "Ostar2002Table starts unloaded before explicit initialization");

  const Coord pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
  const Real vel[3] = {Real(0), Real(0), Real(0)};
  Star s;
  s.LoadFromPODFields(nullptr, PINT(77), IndividualStar, NO_FEEDBACK, 1, 0, pos, vel, vel, vel,
                      Real(25.0), Real(25.0), Real(0), Real(0), Real(0.0), Real(5.0), Real(0.014),
                      Real(0), Real(0), false, 0, nullptr, nullptr);
  s.SetBirthMass(Real(25.0));

  // 1) With IndividualStarBlackBodyOnly = 1, calling ComputePhotonRates asymmetrically on rank 0
  //    only (while ranks >= 1 do NOT call it) must succeed without triggering any MPI_Bcast hang!
  params.blackbody_only = 1;
  params.fuv_heating = 1;
  if (MyProcessorNumber == 0) {
    int nbins = 0;
    Real e[MAX_ENERGY_BINS] = {};
    double q[MAX_ENERGY_BINS] = {};
    check(s.ComputePhotonRates(Real(3.15576e13), nbins, e, q) == SUCCESS && q[0] > 0.0,
          "BlackBodyOnly=1 ComputePhotonRates succeeds on single rank without Ostar2002 loaded");
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif

  // 2) With IndividualStarBlackBodyOnly = 0 and Ostar2002 unloaded, ComputePhotonRates fails fast
  //    with EnzoFatalException rather than entering a rank-asymmetric MPI_Bcast.
  params.blackbody_only = 0;
  bool threw_unloaded = false;
  try {
    int nbins = 0;
    Real e[MAX_ENERGY_BINS] = {};
    double q[MAX_ENERGY_BINS] = {};
    s.ComputePhotonRates(Real(3.15576e13), nbins, e, q);
  } catch (const EnzoFatalException &) {
    threw_unloaded = true;
  }
  check(threw_unloaded,
        "ComputePhotonRates with BlackBodyOnly=0 fails fast when Ostar2002Table is unloaded");
}

// C9 & C10: White-dwarf transition exact mass conservation (FollowStellarYields = 0 & 1,
// StellarWinds = 0 & 1) and IndividualStarMaker RNG decorrelation across AMR levels/cycles.
void test_wd_mass_conservation_and_maker_rng_decorrelation() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(1.0);
  ComovingCoordinates = FALSE;
  GlobalDensityUnits = Real(1.67262171e-24);
  GlobalLengthUnits = Real(3.08567758e20);  // 100 pc
  GlobalTimeUnits = Real(3.15576e14);       // 10 Myr
  GlobalMassUnits =
      static_cast<double>(GlobalDensityUnits) * std::pow(static_cast<double>(GlobalLengthUnits), 3);
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 1;
  MultiSpecies = 1;
  NumberOfGhostZones = 3;
  NumberOfParticleAttributes = 4;
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);

  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
  }

  auto run_wd_case = [&](int follow_yields, int enable_winds) {
    MultiMetals = (follow_yields != 0) ? 2 : 0;
    auto &chem_cfg = enzo::chem::GlobalConfig();
    chem_cfg.clear();
    chem_cfg.follow_stellar_yields = follow_yields;
    chem_cfg.snia_model = 0;  // Keep WD passive for clean WD-transition mass conservation check
    if (follow_yields != 0) {
      chem_cfg.atomic_numbers = {1, 2, 6, 7, 8, 26};
    }

    auto &params = enzo::star::GlobalIndividualStarParams();
    params.reset_defaults();
    params.stellar_winds = enable_winds;
    params.feedback_radius_pc = Real(15.0);

    enzo::init::FieldSchema schema;
    schema.add_hydro(3, true, true);
    schema.add_species(1);
    schema.add_metals(true);
    if (follow_yields != 0) {
      enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, chem_cfg);
    }

    HierarchyEntry he{};
    grid *gd = new grid;
    int dims[MAX_DIMENSION] = {12 + 2 * NumberOfGhostZones, 12 + 2 * NumberOfGhostZones,
                               12 + 2 * NumberOfGhostZones};
    Coord le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
    Coord re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
    gd->SetProcessorNumber(0);
    gd->SetGridID(1);
    gd->PrepareGrid(3, dims, le, re, 0);
    gd->SetTime(meta.Time);
    gd->SetTimeStep(Real(0.1));
    if (MyProcessorNumber == 0) {
      gd->ApplyFieldSchema(schema);
      gd->AllocateGrids();
      const int sz = gd->GetGridSize();
      for (int c = 0; c < sz; ++c) {
        const Real d0 = Real(1.0);
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density))[c] = d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy))[c] = Real(1.0);
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy))[c] = Real(1.0);
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1))[c] = Real(0.0);
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2))[c] = Real(0.0);
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3))[c] = Real(0.0);
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIDensity))[c] = Real(0.75) * d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIIDensity))[c] = Real(1.0e-5) * d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIDensity))[c] = Real(0.24) * d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIDensity))[c] = Real(1.0e-6) * d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIIDensity))[c] = Real(1.0e-7) * d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(ElectronDensity))[c] = Real(1.0e-5) * d0;
        gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity))[c] = Real(0.01) * d0;
      }
      if (follow_yields != 0) {
        enzo::chem::InitializeGridChemicalTracerFields(*gd, nullptr, chem_cfg);
      }
    }
    he.GridData = gd;
    LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    AddLevel(levels, &he, 0);
    auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
    aabb.invalidate_all();
    aabb.ensure_built(levels, 0, 0);

    const double cell_vol = std::pow(static_cast<double>(gd->GetCellWidthSafe(0)), 3.0);
    const double dens_to_msun = (cell_vol * GlobalMassUnits) / SolarMass;
    auto total_gas_msun = [&]() -> double {
      double local_m = 0.0;
      if (MyProcessorNumber == 0) {
        gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        const int nx = gd->GetGridDimension(0), ny = gd->GetGridDimension(1);
        for (int k = gd->GetGridStartIndex(2); k <= gd->GetGridEndIndex(2); ++k) {
          for (int j = gd->GetGridStartIndex(1); j <= gd->GetGridEndIndex(1); ++j) {
            for (int i = gd->GetGridStartIndex(0); i <= gd->GetGridEndIndex(0); ++i) {
              local_m += static_cast<double>(rho[(k * ny + j) * nx + i]) * dens_to_msun;
            }
          }
        }
      }
#ifdef USE_MPI
      if (NumberOfProcessors > 1) {
        MPI_Bcast(&local_m, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      }
#endif
      return local_m;
    };

    const double gas_before = total_gas_msun();
    const double m_init_msun = 5.0;
    const Coord pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
    const Real v0[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Star wd_star;
    // BirthTime = 0.0, LifeTime = 0.95 <= meta.Time = 1.0 -> crosses WD endpoint on this step!
    wd_star.LoadFromPODFields(gd, PINT(501), IndividualStar, NO_FEEDBACK, 1, 0, pos, v0, v0, v0,
                              Real(m_init_msun), Real(m_init_msun), Real(0), Real(0), Real(0.0),
                              Real(0.95), Real(0.01), Real(0.0), Real(0.0), false, 0, nullptr,
                              nullptr);
    wd_star.SetBirthMass(Real(m_init_msun));
    wd_star.SetFeedbackFlag(meta.Time);

    const auto ych = enzo::star::BuildIndividualStarYieldChannels();
    const double msun_to_code_mass = SolarMass / GlobalMassUnits;
    const Real vel_units = static_cast<Real>(GlobalLengthUnits / GlobalTimeUnits);
    const double erg_to_code_energy =
        1.0 / (GlobalMassUnits * static_cast<double>(vel_units) * static_cast<double>(vel_units));
    std::vector<enzo::particles::SphereSourceProxyPOD> proxies;
    std::vector<double> proxy_yields;
    if (MyProcessorNumber == 0 && wd_star.ReturnFeedbackFlag() == INDIVIDUAL_STAR_STELLAR_WIND) {
      enzo::star::IndividualStarFeedbackEvent ev{};
      if (enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
              wd_star, meta.Time, Real(0.1), gd->GetCellWidthSafe(0),
              static_cast<Real>(GlobalDensityUnits), static_cast<Real>(GlobalLengthUnits),
              static_cast<Real>(GlobalTimeUnits), vel_units, ych, ev)) {
        enzo::particles::SphereSourceProxyPOD prx{};
        for (int d = 0; d < 3; ++d) {
          prx.pos[d] = wd_star.GetPositionPtr()[d];
          prx.vel[d] = wd_star.GetVelocityPtr()[d];
        }
        prx.ejecta_density = ev.ejecta_mass_msun * msun_to_code_mass;
        prx.ejecta_metal_density = ev.ejecta_metal_msun * msun_to_code_mass;
        prx.ejecta_h_mass = ev.ejecta_h_msun * msun_to_code_mass;
        prx.ejecta_he_mass = ev.ejecta_he_msun * msun_to_code_mass;
        prx.radius = ev.radius_code;
        prx.source_id = wd_star.GetIDValue();
        prx.star_type = static_cast<std::int32_t>(wd_star.GetTypeValue());
        prx.mode = static_cast<std::int32_t>(
            enzo::particles::DistributedSourceMode::kIndividualStarFeedback);
        prx.min_level = 0;
        prx.max_level = MAX_DEPTH_OF_HIERARCHY - 1;
        prx.overlap_nsample = 16;
        prx.yield_offset = static_cast<std::int32_t>(proxy_yields.size());
        for (double ym : ev.channel_yields_msun) {
          proxy_yields.push_back(ym * msun_to_code_mass);
        }
        check(enzo::particles::NormalizeIndividualStarSourceProxy(
                  levels, prx, ev.total_energy_erg * erg_to_code_energy, ev.kinetic_fraction),
              "NormalizeIndividualStarSourceProxy succeeded for WD transition ejecta");
        proxies.push_back(prx);
      }
    }
    check(enzo::particles::ExecuteMultiGridSources(levels, 0, proxies, 0, &ych, &proxy_yields) ==
              SUCCESS,
          "ExecuteMultiGridSources executes WD transition feedback cleanly");
    if (MyProcessorNumber == 0) {
      wd_star.HitEndpoint(meta.Time);
    }

    double star_after = wd_star.ReturnMass();
    int type_after = wd_star.ReturnType();
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&star_after, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      MPI_Bcast(&type_after, 1, MPI_INT, 0, MPI_COMM_WORLD);
    }
#endif
    const double gas_after = total_gas_msun();
    const double tot_before = gas_before + m_init_msun;
    const double tot_after = gas_after + star_after;
    const double rel_err = std::fabs(tot_after - tot_before) / m_init_msun;
    check(type_after == PARTICLE_TYPE_INDIVIDUAL_STAR_WD,
          "5 Msun star transitions cleanly to PARTICLE_TYPE_INDIVIDUAL_STAR_WD");
    check(rel_err < ((sizeof(Real) == 4) ? 2.0e-4 : 1.0e-11),
          "Exact M_gas + M_star conservation across WD formation endpoint");
    if (follow_yields == 0) {
      const double m_wd_exp = enzo::star::ComputeCummings2019WDMassMsun(m_init_msun);
      check(std::fabs(star_after - m_wd_exp) < 1.0e-5,
            "FollowStellarYields=0 WD remnant matches Cummings+2019 IFMR after envelope ejection");
    }

    delete levels[0];
    delete gd;
  };

  run_wd_case(/*follow_yields=*/0, /*enable_winds=*/0);
  run_wd_case(/*follow_yields=*/0, /*enable_winds=*/1);
  run_wd_case(/*follow_yields=*/1, /*enable_winds=*/1);

  // C10: Verify IndividualStarMaker RNG decorrelation across AMR levels & LevelCycleCount[level].
  auto sample_first_star_mass = [&](int lvl, int lvl_cycle) -> double {
    MultiSpecies = 0;
    MultiMetals = 2;
    auto &chem_cfg = enzo::chem::GlobalConfig();
    chem_cfg.clear();
    chem_cfg.follow_stellar_yields = 1;
    chem_cfg.atomic_numbers = {6, 8, 26};
    auto &params = enzo::star::GlobalIndividualStarParams();
    params.reset_defaults();
    params.imf_type = 2;
    params.imf_lower_mass_cutoff = Real(0.5);
    params.imf_upper_mass_cutoff = Real(40.0);
    params.imf_mass_floor = Real(2.0);
    params.sf_gas_mass_threshold = Real(50.0);
    params.imf_seed = 98765;
    params.check_velocity_div = 0;
    StarMakerOverDensityThreshold = Real(1.0);
    StarMakerMassEfficiency = Real(1.0);
    StarMakerUseJeansMass = FALSE;
    enzo::star::PrimaryImfTable().clear();
    enzo::star::PrimaryImfTable().initialize(
        params.imf_type, static_cast<double>(params.imf_lower_mass_cutoff),
        static_cast<double>(params.imf_upper_mass_cutoff), params);
    auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
    chem_tbl.clear();
    chem_tbl.ensure_schema(chem_cfg);

    enzo::init::FieldSchema schema;
    schema.add_hydro(3, true, true);
    schema.add_metals(true);
    enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, chem_cfg);

    int dims[MAX_DIMENSION] = {6 + 2 * NumberOfGhostZones, 6 + 2 * NumberOfGhostZones,
                               6 + 2 * NumberOfGhostZones};
    Coord le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
    Coord re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
    grid gd;
    gd.SetProcessorNumber(MyProcessorNumber);
    gd.SetGridID(42);
    gd.PrepareGrid(3, dims, le, re, 0);
    gd.SetTime(Coord(0.1));
    gd.SetTimeStep(Real(0.5));
    gd.ApplyFieldSchema(schema);
    gd.AllocateGrids();
    const int sz = gd.GetGridSize();
    for (int c = 0; c < sz; ++c) {
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density))[c] = Real(0.01);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(TotalEnergy))[c] = Real(0.1);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(InternalEnergy))[c] = Real(0.1);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity1))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity2))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity3))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity))[c] = Real(0.014) * Real(0.01);
    }
    const int center = (5 * dims[1] + 5) * dims[0] + 5;
    gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density))[center] = Real(400.0);
    gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity))[center] = Real(0.014) * Real(400.0);
    enzo::chem::InitializeGridChemicalTracerFields(gd, nullptr, chem_cfg);

    std::vector<Real> temp(static_cast<std::size_t>(sz), Real(20.0));
    std::vector<Real> dm(static_cast<std::size_t>(sz), Real(0.0));
    LevelCycleCount[0] = 3;
    LevelCycleCount[lvl] = lvl_cycle;

    grid tg;
    tg.AllocateNewParticles(256);
    int n_created = 0;
    check(enzo::star::RunIndividualStarMakerOnGrid(gd, dm.data(), temp.data(), Real(0.5), 256,
                                                   n_created, tg, false, lvl) == SUCCESS &&
              n_created >= 1,
          "RunIndividualStarMakerOnGrid creates stars for RNG decorrelation test");
    const double m0 = (n_created >= 1) ? static_cast<double>(tg.GetParticleAttributeAt(3, 0)) : 0.0;
    chem_tbl.clear();
    return m0;
  };

  const double m_l0_c5 = sample_first_star_mass(0, 5);
  const double m_l0_c5_repeat = sample_first_star_mass(0, 5);
  const double m_l1_c5 = sample_first_star_mass(1, 5);
  const double m_l1_c6 = sample_first_star_mass(1, 6);
  check(m_l0_c5 == m_l0_c5_repeat, "Maker RNG is bit-reproducible at identical (level, cycle)");
  check(m_l0_c5 != m_l1_c5, "Maker RNG decorrelates GridID across different AMR levels (C10)");
  check(m_l1_c5 != m_l1_c6,
        "Maker RNG advances across subcycled LevelCycleCount[level] at fixed root cycle (C10)");
}

// ============================================================================
// 8. Round 2 C2 & I3: 35 Msun Direct-Collapse Subgrid Deferral + Zombie-Loop
//    Prevention at HitEndpoint, & Multi-Level Pre-RankStarTable Must-Refine
// ============================================================================
void test_direct_collapse_endpoint_and_multilevel_pre_table_must_refine() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(1.0);
  ComovingCoordinates = FALSE;
  GlobalDensityUnits = Real(1.67262171e-24);
  GlobalLengthUnits = Real(6.17135516e20);  // 200 pc
  GlobalTimeUnits = Real(3.15576e14);       // 10 Myr
  GlobalMassUnits =
      static_cast<double>(GlobalDensityUnits) * std::pow(static_cast<double>(GlobalLengthUnits), 3);
  NumberOfGhostZones = 3;

  ComovingCoordinates = 0;
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 1;
  MultiSpecies = 1;
  MultiMetals = 2;
  NumberOfParticleAttributes = 4;
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);
  StarParticleTrueDeletion = TRUE;
  RefineBy = 2;

  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    meta.TopGridDims[d] = 16;
  }

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.clear();
  chem_cfg.follow_stellar_yields = 1;
  chem_cfg.atomic_numbers = {1, 2, 6, 8, 26};

  auto &params = enzo::star::GlobalIndividualStarParams();
  params.reset_defaults();
  params.stellar_winds = 1;
  // L = 200 pc -> feedback_radius_pc = 40 pc => r_code = 0.20 > half-width of level-1 subgrid
  // [0.375, 0.625]^3 (0.125), so StarParticleAddFeedback(1) defers injection to level 0!
  params.feedback_radius_pc = Real(40.0);
  params.feedback_overlap_sample = 16;

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, true, true);
  schema.add_species(1);
  schema.add_metals(true);
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, chem_cfg);

  auto init_baryons = [&](grid &gd) {
    gd.ApplyFieldSchema(schema);
    gd.AllocateGrids();
    const int sz = gd.GetGridSize();
    for (int c = 0; c < sz; ++c) {
      const Real d0 = Real(1.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density))[c] = d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(TotalEnergy))[c] = Real(1.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(InternalEnergy))[c] = Real(1.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity1))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity2))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity3))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HIDensity))[c] = Real(0.75) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HIIDensity))[c] = Real(1.0e-5) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIDensity))[c] = Real(0.24) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIIDensity))[c] = Real(1.0e-6) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIIIDensity))[c] = Real(1.0e-7) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(ElectronDensity))[c] = Real(1.0e-5) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity))[c] = Real(0.014) * d0;
    }
    enzo::chem::InitializeGridChemicalTracerFields(gd, nullptr, chem_cfg);
  };

  HierarchyEntry root_he{};
  HierarchyEntry sub_he{};
  root_he.NextGridNextLevel = &sub_he;
  sub_he.ParentGrid = &root_he;

  grid *g_root = new grid;
  int root_dims[MAX_DIMENSION] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                                  16 + 2 * NumberOfGhostZones};
  Coord root_le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord root_re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  g_root->SetProcessorNumber(0);
  g_root->SetGridID(1);
  g_root->PrepareGrid(3, root_dims, root_le, root_re, 0);
  g_root->SetTime(Coord(1.0));
  g_root->SetTimeStep(Real(0.20));
  if (MyProcessorNumber == 0) {
    init_baryons(*g_root);
  }
  root_he.GridData = g_root;

  const int sub_owner = (1 % NumberOfProcessors);
  grid *g_sub = new grid;
  int sub_dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                                 8 + 2 * NumberOfGhostZones};
  Coord sub_le[MAX_DIMENSION] = {Coord(0.375), Coord(0.375), Coord(0.375)};
  Coord sub_re[MAX_DIMENSION] = {Coord(0.625), Coord(0.625), Coord(0.625)};
  g_sub->SetProcessorNumber(sub_owner);
  g_sub->SetGridID(1);
  g_sub->PrepareGrid(3, sub_dims, sub_le, sub_re, 0);
  g_sub->SetTime(Coord(1.10));  // Subgrid crossed LifeTime = 1.05 ahead of root!
  g_sub->SetTimeStep(Real(0.10));
  if (MyProcessorNumber == sub_owner) {
    init_baryons(*g_sub);
    g_sub->AllocateNewParticles(1);
    g_sub->SetNumberOfParticles(1);
    const double dx_sub = static_cast<double>(g_sub->GetCellWidthSafe(0));
    const double msun_to_dens = (SolarMass / GlobalMassUnits) / (dx_sub * dx_sub * dx_sub);
    const Coord p_pos[3] = {Coord(0.50), Coord(0.50), Coord(0.50)};
    const Real p_vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    // BirthTime = 0.0, LifeTime = 1.05, Z = 0.014, BirthMass = 35 Msun
    const Real p_attr[4] = {Real(0.0), Real(1.05), Real(0.014), Real(35.0)};
    g_sub->SetParticleAt(0, static_cast<Real>(35.0 * msun_to_dens), PINT(8001),
                         PARTICLE_TYPE_INDIVIDUAL_STAR, p_pos, p_vel, p_attr, 4);
  }
  sub_he.GridData = g_sub;

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, &root_he, 0);

  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.invalidate_all();
  aabb.ensure_built(levels, 0, 1);

  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();
  store.initialize(3, 4);
  store.ingest_hierarchy(levels, 0);

  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.clear();
  chem_tbl.ensure_schema(chem_cfg);

  // --- I3: Before RankStarTable::initial_discovery_done(), DepositParticleMassFlaggingField on
  // level 0 must scan level >= 1 child grids so level-1 star PINT=8001 keeps level 0 flagged! ---
  auto &star_tbl = enzo::particles::RankStarTable::instance();
  star_tbl.clear();
  check(!star_tbl.initial_discovery_done(), "RankStarTable starts pre-discovery for I3 test");
  MaximumRefinementLevel = 2;
  CellFlaggingMethod[0] = 4;
  CellFlaggingMethod[1] = 8;
  CellFlaggingMethod[2] = INT_UNDEFINED;
  MinimumMassForRefinement[0] = Real(1.0e-3);
  MustRefineParticlesMinimumMass = Real(0.0);
  params.refine_to_level = 2;
  params.refine_for_radiation = 1;
  params.radiation_min_mass = Real(8.0);
  params.refine_buffer_size = 1;
  check(DepositParticleMassFlaggingField(levels, /*level=*/0, /*AllLocal=*/true) == SUCCESS,
        "DepositParticleMassFlaggingField(level=0) succeeds before RankStarTable discovery");
  int root_flagged_cells = 0;
  if (MyProcessorNumber == 0) {
    const Real *pmff = g_root->GetParticleMassFlaggingFieldHost();
    if (pmff != nullptr) {
      for (int c = 0; c < g_root->GetGridSize(); ++c) {
        if (pmff[c] > Real(0.0)) {
          ++root_flagged_cells;
        }
      }
    }
    g_root->DeleteParticleMassFlaggingField();
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_flagged_cells, 1, MPI_INT, 0, MPI_COMM_WORLD);
  }
#endif
  check(root_flagged_cells > 0,
        "Pre-RankStarTable must-refine scan on level 0 finds level-1 child-grid individual star");

  // --- C2(a): 35 Msun star on fine level 1 whose feedback sphere defers to coarse level 0 ---
  check(star_tbl.rebuild_from_restart(levels) == SUCCESS,
        "RankStarTable::rebuild_from_restart enrolls 35 Msun level-1 star");

  // Verify unified DepositParticleMassFlaggingField + ExchangeAndDepositRefinementZones on
  // level 1 (> MustRefineParticlesRefineToLevel = 0) with zero force_host fallback:
  // at t = 0.50 <= LifeTime (1.05), the single 35 Msun star's Method-4 mass is clamped below
  // thresh4, so ONLY its individual-star must-refine zone flags cells above thresh4 — testing
  // direct StampRefinementZonesIntoDevicePMFFBitmask on discrete GPUs and host PMFF on CPU!
  {
    MaximumRefinementLevel = 3;
    params.refine_to_level = 3;
    MustRefineParticlesRefineToLevel = 0;
    g_sub->SetTime(Coord(0.50));
    check(DepositParticleMassFlaggingField(levels, /*level=*/1, /*AllLocal=*/true) == SUCCESS,
          "DepositParticleMassFlaggingField(level=1) succeeds via unified CPU/GPU zone stamping");
    const Real thresh4_lvl1 =
        static_cast<Real>(MinimumMassForRefinement[0] *
                          enzo::pow(RefineBy, 1 * MinimumMassForRefinementLevelExponent[0]));
    int lvl1_flagged_cells = 0;
    const int sub_owner = (NumberOfProcessors > 1) ? 1 : 0;
    if (MyProcessorNumber == sub_owner) {
      grid *sub_arr[1] = {g_sub};
      const std::uint32_t *d_bits = nullptr;
      std::int64_t woff = -1;
      if (enzo::particles::TryConsumeRankPMFFBitmask(/*level=*/1, sub_arr, 1, d_bits, &woff)) {
        if (d_bits != nullptr && woff >= 0) {
          const int nwords = (g_sub->GetGridSize() + 31) >> 5;
          std::vector<std::uint32_t> h_bits(static_cast<std::size_t>(nwords), 0u);
          enzo::device_pool::memcpy_d2h(h_bits.data(), d_bits + woff,
                                        static_cast<std::size_t>(nwords) * sizeof(std::uint32_t));
          for (std::uint32_t w : h_bits) {
            lvl1_flagged_cells += __builtin_popcount(w);
          }
        }
        enzo::particles::ReleaseRankPMFFBitmask();
      } else {
        const Real *pmff = g_sub->GetParticleMassFlaggingFieldHost();
        if (pmff != nullptr) {
          for (int c = 0; c < g_sub->GetGridSize(); ++c) {
            if (pmff[c] > thresh4_lvl1) {
              ++lvl1_flagged_cells;
            }
          }
        }
        g_sub->DeleteParticleMassFlaggingField();
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&lvl1_flagged_cells, 1, MPI_INT, sub_owner, MPI_COMM_WORLD);
    }
#endif
    check(lvl1_flagged_cells > 0,
          "Unified ExchangeAndDepositRefinementZones flags level-1 cells on both CPU and GPU "
          "bitmask");
    g_sub->SetTime(Coord(1.10));
    MaximumRefinementLevel = 2;
    params.refine_to_level = 2;
  }

  G_TotalNumberOfStars = 1;
  meta.Time = Coord(1.10);
  g_root->SetTime(Coord(1.10));

  auto snapshot_leaf_dens = [&]() -> std::vector<double> {
    std::vector<double> snap;
    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *rho = g->AccessBaryonField(g->FindBaryonFieldIndex(Density));
        const int nx = g->GetGridDimension(0), ny = g->GetGridDimension(1);
        const Coord dx = g->GetCellWidthSafe(0);
        for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
          const Coord cz = g->GetCellLeftEdge(2, k) + Coord(0.5) * dx;
          for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
            const Coord cy = g->GetCellLeftEdge(1, j) + Coord(0.5) * dx;
            for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
              const Coord cx = g->GetCellLeftEdge(0, i) + Coord(0.5) * dx;
              const Coord pt[3] = {cx, cy, cz};
              if (l == 0 && aabb.point_in_any_grid(1, pt)) {
                continue;
              }
              snap.push_back(static_cast<double>(rho[(k * ny + j) * nx + i]));
            }
          }
        }
      }
    }
    return snap;
  };

  auto compute_delta_leaf_gas_msun = [&](const std::vector<double> &before_snap) -> double {
    double loc_dm = 0.0;
    std::size_t cur = 0;
    for (int l = 0; l <= 1; ++l) {
      for (LevelHierarchyEntry *le = levels[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *rho = g->AccessBaryonField(g->FindBaryonFieldIndex(Density));
        const int nx = g->GetGridDimension(0), ny = g->GetGridDimension(1);
        const Coord dx = g->GetCellWidthSafe(0);
        const double cell_to_msun =
            (std::pow(static_cast<double>(dx), 3.0) * GlobalMassUnits) / SolarMass;
        for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
          const Coord cz = g->GetCellLeftEdge(2, k) + Coord(0.5) * dx;
          for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
            const Coord cy = g->GetCellLeftEdge(1, j) + Coord(0.5) * dx;
            for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
              const Coord cx = g->GetCellLeftEdge(0, i) + Coord(0.5) * dx;
              const Coord pt[3] = {cx, cy, cz};
              if (l == 0 && aabb.point_in_any_grid(1, pt)) {
                continue;
              }
              const double d_rho =
                  static_cast<double>(rho[(k * ny + j) * nx + i]) - before_snap[cur++];
              loc_dm += d_rho * cell_to_msun;
            }
          }
        }
      }
    }
    double glb_dm = loc_dm;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_dm, &glb_dm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    return glb_dm;
  };

  // Simulate prior wind ejection (WindMassEjected = 2.0 Msun, remaining Mass = 33.0 Msun) before
  // crossing LifeTime = 1.05 on level 1!
  if (MyProcessorNumber == sub_owner && star_tbl.num_local_stars() == 1) {
    Star s;
    star_tbl.record_to_star(0, s);
    s.SetMass(Real(33.0));
    s.AddWindMassEjected(Real(2.0));
    s.SetFeedbackFlag(Coord(1.10));
    check(s.ReturnFeedbackFlag() == INDIVIDUAL_STAR_STELLAR_WIND,
          "SetFeedbackFlag sets INDIVIDUAL_STAR_STELLAR_WIND for 35 Msun star at age > LifeTime");
    star_tbl.star_to_record(s, 0, /*mark_dirty=*/true);
    star_tbl.mirror_dirty_to_particle_store();
  }

  const std::vector<double> snap_before_c2a = snapshot_leaf_dens();
  std::vector<std::uint8_t> fb_flags;

  // Step 1 on fine level 1: sphere extends outside level-1 patch -> deferred!
  check(StarParticleAddFeedback(&meta, levels, /*level=*/1, fb_flags) == SUCCESS,
        "StarParticleAddFeedback(level=1) succeeds and defers wide 35 Msun wind sphere");
  const double dgas_after_l1 = compute_delta_leaf_gas_msun(snap_before_c2a);
  check(std::fabs(dgas_after_l1) < 1.0e-12,
        "Wide level-1 sphere defers wind injection to coarse level 0");

  // StarParticleDeath(level=1) MUST NOT prematurely retire the 35 Msun star before level 0 runs!
  check(StarParticleDeath(levels, &meta, /*level=*/1, fb_flags) == SUCCESS,
        "StarParticleDeath(level=1) succeeds");
  int alive_after_l1_death = star_tbl.num_local_stars();
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_alive = alive_after_l1_death;
    MPI_Allreduce(&loc_alive, &alive_after_l1_death, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(alive_after_l1_death == 1,
        "35 Msun direct-collapse star survives StarParticleDeath(level=1) while wind is deferred");

  // Step 2 on coarse level 0: deposits deferred final wind dump and sets SN_COMPLETE!
  check(StarParticleAddFeedback(&meta, levels, /*level=*/0, fb_flags) == SUCCESS,
        "StarParticleAddFeedback(level=0) deposits deferred 35 Msun final wind dump");
  const double dgas_after_l0 = compute_delta_leaf_gas_msun(snap_before_c2a);
  check(dgas_after_l0 > 0.1,
        "Coarse level-0 feedback deposits positive residual wind mass for 35 Msun star");

  double rem_mass_c2a = 0.0;
  if (MyProcessorNumber == sub_owner && star_tbl.num_local_stars() == 1) {
    Star s;
    star_tbl.record_to_star(0, s);
    rem_mass_c2a = static_cast<double>(s.ReturnMass());
    check(s.ReturnFeedbackFlag() == INDIVIDUAL_STAR_SN_COMPLETE,
          "Final wind dump sets INDIVIDUAL_STAR_SN_COMPLETE for 35 Msun direct-collapse star");
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&rem_mass_c2a, 1, MPI_DOUBLE, sub_owner, MPI_COMM_WORLD);
  }
#endif
  const double rel_cons_c2a = std::fabs(dgas_after_l0 + (rem_mass_c2a - 33.0)) / 33.0;
  check(rel_cons_c2a < ((sizeof(Real) == 4) ? 2.0e-4 : 1.0e-12),
        "Exact M_gas + M_star conservation across deferred 35 Msun direct-collapse endpoint");

  check(StarParticleDeath(levels, &meta, /*level=*/0, fb_flags) == SUCCESS,
        "StarParticleDeath(level=0) demotes completed 35 Msun star cleanly");
  int alive_after_l0_death = star_tbl.num_local_stars();
  int ptype_after_c2a = 0;
  if (MyProcessorNumber == sub_owner) {
    store.require_level_on_host(1, enzo::target::AccessMode::kReadOnly);
    ptype_after_c2a = g_sub->GetParticleTypeHost()[0];
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_alive = alive_after_l0_death;
    MPI_Allreduce(&loc_alive, &alive_after_l0_death, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Bcast(&ptype_after_c2a, 1, MPI_INT, sub_owner, MPI_COMM_WORLD);
  }
#endif
  check(alive_after_l0_death == 0 && ptype_after_c2a == PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
        "35 Msun star demotes to PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT after level-0 wind dump");

  // --- C2(b): 35 Msun star reaching age > LifeTime with WindMassEjected == 0 and NO_FEEDBACK
  //            must NOT enter an infinite undying zombie loop across SetFeedbackFlag + Death! ---
  star_tbl.clear();
  store.shutdown();
  if (MyProcessorNumber == sub_owner) {
    g_sub->DeleteParticles();
    g_sub->AllocateNewParticles(1);
    g_sub->SetNumberOfParticles(1);
    const double dx_sub = static_cast<double>(g_sub->GetCellWidthSafe(0));
    const double msun_to_dens = (SolarMass / GlobalMassUnits) / (dx_sub * dx_sub * dx_sub);
    const Coord p_pos[3] = {Coord(0.50), Coord(0.50), Coord(0.50)};
    const Real p_vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    const Real p_attr[4] = {Real(0.0), Real(0.50), Real(0.014), Real(35.0)};
    g_sub->SetParticleAt(0, static_cast<Real>(35.0 * msun_to_dens), PINT(8002),
                         PARTICLE_TYPE_INDIVIDUAL_STAR, p_pos, p_vel, p_attr, 4);
  }
  store.initialize(3, 4);
  store.ingest_hierarchy(levels, 0);
  check(star_tbl.rebuild_from_restart(levels) == SUCCESS,
        "RankStarTable::rebuild_from_restart enrolls C2(b) 35 Msun star at age > LifeTime");
  G_TotalNumberOfStars = 1;

  // First, StarParticleDeath at Time = 1.10 > LifeTime = 0.50 with NO_FEEDBACK & WindMassEjected=0
  // defers death once (NO_DEATH).
  check(StarParticleDeath(levels, &meta, /*level=*/0, fb_flags) == SUCCESS,
        "StarParticleDeath defers 35 Msun star with WindMassEjected == 0");
  // Next step's StarParticleInitialize calls SetFeedbackFlag(TimeNow = 1.10): must keep
  // INDIVIDUAL_STAR_STELLAR_WIND instead of resetting to NO_FEEDBACK!
  if (MyProcessorNumber == sub_owner && star_tbl.num_local_stars() == 1) {
    Star s;
    star_tbl.record_to_star(0, s);
    s.SetFeedbackFlag(Coord(1.10));
    check(s.ReturnFeedbackFlag() == INDIVIDUAL_STAR_STELLAR_WIND,
          "SetFeedbackFlag at age > LifeTime preserves INDIVIDUAL_STAR_STELLAR_WIND (no zombie)");
    star_tbl.star_to_record(s, 0, /*mark_dirty=*/true);
  }
  const std::vector<double> snap_before_c2b = snapshot_leaf_dens();
  check(StarParticleAddFeedback(&meta, levels, /*level=*/0, fb_flags) == SUCCESS,
        "StarParticleAddFeedback(level=0) injects final wind for C2(b) 35 Msun star");
  check(StarParticleDeath(levels, &meta, /*level=*/0, fb_flags) == SUCCESS,
        "StarParticleDeath(level=0) retires C2(b) 35 Msun star on the very same step");
  const double dgas_c2b = compute_delta_leaf_gas_msun(snap_before_c2b);
  int alive_after_c2b = star_tbl.num_local_stars();
  int ptype_after_c2b = 0;
  if (MyProcessorNumber == sub_owner) {
    store.require_level_on_host(1, enzo::target::AccessMode::kReadOnly);
    ptype_after_c2b = g_sub->GetParticleTypeHost()[0];
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_alive = alive_after_c2b;
    MPI_Allreduce(&loc_alive, &alive_after_c2b, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Bcast(&ptype_after_c2b, 1, MPI_INT, sub_owner, MPI_COMM_WORLD);
  }
#endif
  check(dgas_c2b > 0.1 && alive_after_c2b == 0 &&
            ptype_after_c2b == PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
        "C2(b) 35 Msun star ejects final wind once and demotes to IndividualStarRemnant");

  star_tbl.clear();
  chem_tbl.clear();
  store.shutdown();
  aabb.invalidate_all();
  delete levels[1];
  delete levels[0];
  delete g_sub;
  delete g_root;
}

// ============================================================================
// 9. Post-Death Live-Particle Remnant Must-Refine Hold Across Drift & Restart
// ============================================================================
void test_post_death_remnant_must_refine_drift_and_restart() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(1.05);
  ComovingCoordinates = FALSE;
  GlobalDensityUnits = Real(1.67262171e-24);
  GlobalLengthUnits = Real(6.17135516e20);  // 200 pc
  GlobalTimeUnits = Real(3.15576e13);       // 1.0 Myr -> 0.1 Myr = 0.1 code time
  GlobalMassUnits =
      static_cast<double>(GlobalDensityUnits) * std::pow(static_cast<double>(GlobalLengthUnits), 3);
  NumberOfGhostZones = 3;

  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 1;
  MultiSpecies = 1;
  MultiMetals = 0;
  NumberOfParticleAttributes = 4;
  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);
  StarParticleTrueDeletion = TRUE;
  PopIIISupernovaExplosions = TRUE;
  RefineBy = 2;
  MaximumRefinementLevel = 2;
  MustRefineParticlesCreateParticles = 0;
  MustRefineParticlesRefineToLevel = 0;
  CellFlaggingMethod[0] = 8;
  CellFlaggingMethod[1] = INT_UNDEFINED;

  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    meta.TopGridDims[d] = 16;
  }

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.clear();
  chem_cfg.pop3_formation = 1;

  auto &params = enzo::star::GlobalIndividualStarParams();
  params.reset_defaults();
  params.type2_lower_mass = Real(10.0);
  params.type2_upper_mass = Real(100.0);
  params.pisn_lower_mass = Real(500.0);
  params.pisn_upper_mass = Real(500.0);
  params.feedback_radius_pc = Real(5.0);
  params.feedback_overlap_sample = 8;
  params.refine_to_level = 2;
  params.refine_buffer_size = 1;
  params.refine_time_myr = Real(0.1);
  params.refine_for_radiation = 0;

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, true, true);
  schema.add_species(1);
  schema.add_metals(true);

  auto init_baryons = [&](grid &gd) {
    gd.ApplyFieldSchema(schema);
    gd.AllocateGrids();
    const int sz = gd.GetGridSize();
    for (int c = 0; c < sz; ++c) {
      const Real d0 = Real(1.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Density))[c] = d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(TotalEnergy))[c] = Real(1.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(InternalEnergy))[c] = Real(1.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity1))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity2))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Velocity3))[c] = Real(0.0);
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HIDensity))[c] = Real(0.75) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HIIDensity))[c] = Real(1.0e-5) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIDensity))[c] = Real(0.24) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIIDensity))[c] = Real(1.0e-6) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(HeIIIDensity))[c] = Real(1.0e-7) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(ElectronDensity))[c] = Real(1.0e-5) * d0;
      gd.AccessBaryonField(gd.FindBaryonFieldIndex(Metallicity))[c] = Real(1.0e-12) * d0;
    }
  };

  HierarchyEntry root_he{};
  HierarchyEntry sub_he{};
  root_he.NextGridNextLevel = &sub_he;
  sub_he.ParentGrid = &root_he;

  grid *g_root = new grid;
  int root_dims[MAX_DIMENSION] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                                  16 + 2 * NumberOfGhostZones};
  Coord root_le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord root_re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  g_root->SetProcessorNumber(0);
  g_root->SetGridID(1);
  g_root->PrepareGrid(3, root_dims, root_le, root_re, 0);
  g_root->SetTime(Coord(1.05));
  g_root->SetTimeStep(Real(0.02));
  if (MyProcessorNumber == 0) {
    init_baryons(*g_root);
  }
  root_he.GridData = g_root;

  const int sub_owner = (1 % NumberOfProcessors);
  grid *g_sub = new grid;
  int sub_dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                                 8 + 2 * NumberOfGhostZones};
  Coord sub_le[MAX_DIMENSION] = {Coord(0.375), Coord(0.375), Coord(0.375)};
  Coord sub_re[MAX_DIMENSION] = {Coord(0.625), Coord(0.625), Coord(0.625)};
  g_sub->SetProcessorNumber(sub_owner);
  g_sub->SetGridID(1);
  g_sub->PrepareGrid(3, sub_dims, sub_le, sub_re, 0);
  g_sub->SetTime(Coord(1.05));
  g_sub->SetTimeStep(Real(0.01));
  if (MyProcessorNumber == sub_owner) {
    init_baryons(*g_sub);
    g_sub->AllocateNewParticles(1);
    g_sub->SetNumberOfParticles(1);
    const double dx_sub = static_cast<double>(g_sub->GetCellWidthSafe(0));
    const double msun_to_dens = (SolarMass / GlobalMassUnits) / (dx_sub * dx_sub * dx_sub);
    // Initial death position at root active cell (6,6,6) center (0.40625)^3.
    const Coord p_pos[3] = {Coord(0.40625), Coord(0.40625), Coord(0.40625)};
    const Real p_vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    const Real p_attr[4] = {Real(0.50), Real(0.50), Real(1.0e-12), Real(20.0)};
    g_sub->SetParticleAt(0, static_cast<Real>(20.0 * msun_to_dens), PINT(9001),
                         PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII, p_pos, p_vel, p_attr, 4);
  }
  sub_he.GridData = g_sub;

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, &root_he, 0);

  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.invalidate_all();
  aabb.ensure_built(levels, 0, 1);

  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();
  store.initialize(3, 4);
  store.ingest_hierarchy(levels, 0);

  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.clear();
  chem_tbl.ensure_schema(chem_cfg);
  if (MyProcessorNumber == sub_owner) {
    enzo::particles::StarChemicalEntryHeaderPOD hdr{};
    hdr.id = PINT(9001);
    hdr.birth_time = Coord(0.50);
    hdr.birth_mass_msun = Real(20.0);
    hdr.metallicity = Real(1.0e-12);
    hdr.particle_type = PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII;
    hdr.snia_channel = -1;
    hdr.pop3_flag = 1U;
    chem_tbl.upsert_entry(hdr, nullptr, 0);
  }

  auto &star_tbl = enzo::particles::RankStarTable::instance();
  star_tbl.clear();
  check(star_tbl.rebuild_from_restart(levels) == SUCCESS,
        "RankStarTable enrolls 20 Msun Pop III star for post-death refinement test");
  G_TotalNumberOfStars = 1;

  std::vector<std::uint8_t> fb_flags;
  check(StarParticleDeath(levels, &meta, /*level=*/1, fb_flags) == SUCCESS,
        "First StarParticleDeath arms 20 Msun Pop III SN");
  check(StarParticleAddFeedback(&meta, levels, /*level=*/1, fb_flags) == SUCCESS,
        "StarParticleAddFeedback injects 20 Msun Pop III SN on enclosing level 1");
  check(StarParticleDeath(levels, &meta, /*level=*/1, fb_flags) == SUCCESS,
        "Second StarParticleDeath demotes 20 Msun Pop III SN to IndividualStarRemnant");

  int alive_after_sn = star_tbl.num_local_stars();
  int ptype_after_sn = 0;
  double t_death_stamped = 0.0;
  if (MyProcessorNumber == sub_owner) {
    store.require_level_on_host(1, enzo::target::AccessMode::kReadOnly);
    ptype_after_sn = g_sub->GetParticleTypeHost()[0];
    t_death_stamped = static_cast<double>(g_sub->GetParticleAttributeHost(0)[0]) +
                      static_cast<double>(g_sub->GetParticleAttributeHost(1)[0]);
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_alive = alive_after_sn;
    MPI_Allreduce(&loc_alive, &alive_after_sn, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Bcast(&ptype_after_sn, 1, MPI_INT, sub_owner, MPI_COMM_WORLD);
    MPI_Bcast(&t_death_stamped, 1, MPI_DOUBLE, sub_owner, MPI_COMM_WORLD);
  }
#endif
  check(alive_after_sn == 0 && ptype_after_sn == PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT,
        "20 Msun Pop III SN retires out of RankStarTable as PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT");
  check(std::fabs(t_death_stamped - 1.05) < 1.0e-5,
        "Remnant stamps birth_time + lifetime == t_death (1.05)");

  // Drift remnant to root active cell (9,9,9) center (0.59375)^3, advance 0.05 Myr (< 0.1 Myr),
  // and simulate a full checkpoint-restart of RankStarTable.
  if (MyProcessorNumber == sub_owner) {
    store.require_level_on_host(1, enzo::target::AccessMode::kReadWrite);
    g_sub->GetParticlePositionHost(0)[0] = Coord(0.59375);
    g_sub->GetParticlePositionHost(1)[0] = Coord(0.59375);
    g_sub->GetParticlePositionHost(2)[0] = Coord(0.59375);
    store.mark_level_host_dirty(1);
  }
  meta.Time = Coord(1.10);
  g_root->SetTime(Coord(1.10));
  g_sub->SetTime(Coord(1.10));
  star_tbl.clear();
  check(star_tbl.rebuild_from_restart(levels) == SUCCESS,
        "Simulated restart succeeds with passive remnant inside 0.1 Myr window");
  int alive_post_restart = star_tbl.num_local_stars();
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_alive = alive_post_restart;
    MPI_Allreduce(&loc_alive, &alive_post_restart, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  check(alive_post_restart == 0, "Restart keeps passive remnant excluded from RankStarTable");

  check(DepositParticleMassFlaggingField(levels, /*level=*/0, /*AllLocal=*/false) == SUCCESS,
        "DepositParticleMassFlaggingField succeeds for drifted remnant inside 0.1 Myr window");
  int old_cell_flagged = 0;
  int new_cell_flagged = 0;
  if (MyProcessorNumber == 0) {
    const int nx = g_root->GetGridDimension(0);
    const int ny = g_root->GetGridDimension(1);
    const int gs0 = g_root->GetGridStartIndex(0);
    const int gs1 = g_root->GetGridStartIndex(1);
    const int gs2 = g_root->GetGridStartIndex(2);
    const int old_idx = ((gs2 + 6) * ny + (gs1 + 6)) * nx + (gs0 + 6);
    const int new_idx = ((gs2 + 9) * ny + (gs1 + 9)) * nx + (gs0 + 9);
    const Real *pmff = g_root->GetParticleMassFlaggingFieldHost();
    if (pmff != nullptr) {
      old_cell_flagged = (pmff[old_idx] > Real(0.0)) ? 1 : 0;
      new_cell_flagged = (pmff[new_idx] > Real(0.0)) ? 1 : 0;
    }
    g_root->DeleteParticleMassFlaggingField();
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&old_cell_flagged, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&new_cell_flagged, 1, MPI_INT, 0, MPI_COMM_WORLD);
  }
#endif
  check(new_cell_flagged == 1 && old_cell_flagged == 0,
        "Post-death remnant flags drifted live position after restart while inside 0.1 Myr window");

  // Advance past 0.1 Myr hold (t = 1.30 -> age since death = 0.25 Myr > 0.1 Myr): must flag 0.
  meta.Time = Coord(1.30);
  g_root->SetTime(Coord(1.30));
  g_sub->SetTime(Coord(1.30));
  check(DepositParticleMassFlaggingField(levels, /*level=*/0, /*AllLocal=*/false) == SUCCESS,
        "DepositParticleMassFlaggingField succeeds after 0.1 Myr remnant window expires");
  int any_flagged_after_expiry = 0;
  if (MyProcessorNumber == 0) {
    const Real *pmff = g_root->GetParticleMassFlaggingFieldHost();
    if (pmff != nullptr) {
      for (int c = 0; c < g_root->GetGridSize(); ++c) {
        if (pmff[c] > Real(0.0)) {
          any_flagged_after_expiry = 1;
          break;
        }
      }
    }
    g_root->DeleteParticleMassFlaggingField();
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&any_flagged_after_expiry, 1, MPI_INT, 0, MPI_COMM_WORLD);
  }
#endif
  check(any_flagged_after_expiry == 0,
        "Post-death remnant stops flagging once Time - t_death > 0.1 Myr");

  star_tbl.clear();
  chem_tbl.clear();
  store.shutdown();
  aabb.invalidate_all();
  delete levels[1];
  delete levels[0];
  delete g_sub;
  delete g_root;
  SetDefaultGlobalValues(meta);
  params.reset_defaults();
  chem_cfg.clear();
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MyProcessorNumber = rank;
  NumberOfProcessors = nprocs;
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_blackbody_only_collective_safety_before_ostar_load();
  test_tables_and_physics_models();
  test_sidecars_hdf5_io_and_lifecycle();
  run_multigrid_amr_conservation_case(/*feedback_mode=*/0, static_cast<Real>(0.0));
  run_multigrid_amr_conservation_case(/*feedback_mode=*/2, static_cast<Real>(0.40));
  test_individual_star_maker_on_grid();
  test_wd_mass_conservation_and_maker_rng_decorrelation();
  test_direct_collapse_endpoint_and_multilevel_pre_table_must_refine();
  test_post_death_remnant_must_refine_drift_and_restart();

  int global_failures = g_failures;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&g_failures, &global_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
  MPI_Finalize();
#endif

  if (MyProcessorNumber == 0 && global_failures == 0) {
    std::printf("test_individual_stars: ALL CHECKS PASSED (ranks=%d)\n",
                static_cast<int>(NumberOfProcessors));
  }
  return (global_failures == 0) ? 0 : 1;
}
