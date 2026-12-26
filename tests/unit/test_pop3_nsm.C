/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: POP III BINARIES & NEUTRON STAR MERGERS
/
/  Verifies (at 1 and 2 MPI ranks):
/    1. Binary mass-ratio & NSM delay-time distribution (DTD) sampling,
/       SplitMix64 determinism, legacy parameter aliases, and chemical
/       registry auto-promotion of MetalRProcessDensity.
/    2. Normalized solar r-process abundance pattern (Z = 38..92).
/    3. Pop III binary radiation rates across kBothAlive, kSecondaryAlive,
/       and NSBinary stages (including C-5 Heger & Woosley 2010 asymmetric
/       component lifetime & nbins==2 LW packing regression checks).
/    4. Full IndividualStarPopIII two-stage binary lifecycle & machine-
/       precision mass/energy/r-process element conservation (Sr/Ba/Eu/Au),
/       plus non-NSB outcomes: BH+NS, BH+PISN (C-6 regression), PISN+NS,
/       double PISN true deletion, and equal-mass consecutive CCSN.
/    5. Standalone classic PopIII (POP3_STAR, follow_stellar_yields = 0)
/       binary formation via StarParticleMergeNew, activation, CCSN+CCSN ->
/       NSBinary -> NSM enrichment, remnant demotion, and disabled-feedback
/       non-livelock check.
/    6. Multi-rank MPI migration with asymmetric empty RankStarChemicalTable
/       on Rank 1 (C-1 regression) and HDF5 `.star_abundances` checkpoint/
/       restart round-trip including expired-lifetime kSecondaryAlive
/       classic PopIII binary preservation (C-4 regression).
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
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/IndividualStarFeedback.h"
#include "star/IndividualStarMaker.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
int StarParticleMergeNew(LevelHierarchyEntry *LevelArray[]);
int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out);
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                      std::vector<std::uint8_t> &local_added_feedback);
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                      std::vector<std::uint8_t> &local_added_feedback, int *output_now);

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

constexpr double kRelTol = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-10;

void reset_test_environment(TopGridData &meta) {
  enzo::particles::RankStarTable::instance().clear();
  enzo::particles::RankStarChemicalTable::instance().clear();
  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();

  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 16;
  meta.TopGridDims[1] = 16;
  meta.TopGridDims[2] = 16;
  meta.Time = Coord(0.0);
  TopGridDx[0] = TopGridDx[1] = TopGridDx[2] = Real(1.0 / 16.0);
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
  }
  ComovingCoordinates = FALSE;
  UsePhysicalUnit = TRUE;
  GlobalLengthUnits = 1.6e20;  // ~51.8 pc box (dx ~ 3.2 pc)
  GlobalDensityUnits = 1.673e-24;
  GlobalTimeUnits = 1.0e14;  // ~3.17 Myr
  GlobalMassUnits = GlobalDensityUnits * GlobalLengthUnits * GlobalLengthUnits * GlobalLengthUnits;
  NumberOfGhostZones = 3;
  NumberOfParticleAttributes = 4;
  MaximumRefinementLevel = 0;
  HydroMethod = Zeus_Hydro;
  DualEnergyFormalism = 0;
  MultiSpecies = 1;
  Gamma = Real(5.0 / 3.0);
  StarParticleTrueDeletion = TRUE;
  PopIIISupernovaExplosions = TRUE;
  PopIIIOutputOnFeedback = FALSE;
  LastSupernovaTime = Coord(-1.0);
}

void cleanup_hierarchy(LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY],
                       std::vector<HierarchyEntry *> &entries) {
  enzo::particles::RankStarTable::instance().clear();
  enzo::particles::RankStarChemicalTable::instance().clear();
  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    LevelHierarchyEntry *cur = levels[l];
    while (cur != nullptr) {
      LevelHierarchyEntry *nxt = cur->NextGridThisLevel;
      delete cur;
      cur = nxt;
    }
    levels[l] = nullptr;
  }
  for (HierarchyEntry *e : entries) {
    if (e != nullptr) {
      delete e->GridData;
      delete e;
    }
  }
  entries.clear();
}

// =========================================================================
// 1. Binary mass-ratio, DTD, parameter I/O, and chemical registry tests
// =========================================================================
void test_binary_sampling_and_dtd() {
  TopGridData meta{};
  reset_test_environment(meta);

  auto p = enzo::star::PopIIINSMParams{};
  p.enabled = 1;
  p.mass_ratio_min = Real(0.2);

  // Flat mass ratio (gamma_q = 0): exact mean = (1 + q_min) / 2 = 0.60
  p.mass_ratio_slope = Real(0.0);
  constexpr int kN = 20000;
  double sum_flat = 0.0;
  for (int i = 0; i < kN; ++i) {
    const double u = (static_cast<double>(i) + 0.5) / static_cast<double>(kN);
    const double q = enzo::star::SamplePopIIIBinaryMassRatio(u, 20.0, 1.0, p);
    check(q >= 0.2 - 1e-12 && q <= 1.0 + 1e-12, "Flat q lies in [q_min, 1]");
    sum_flat += q;
  }
  check(std::fabs(sum_flat / kN - 0.60) < 1.0e-3, "Flat q mean matches 0.60");

  // Log-uniform mass ratio (gamma_q = -1): exact mean = (1 - q_min) / ln(1 / q_min)
  p.mass_ratio_slope = Real(-1.0);
  double sum_log = 0.0;
  for (int i = 0; i < kN; ++i) {
    const double u = (static_cast<double>(i) + 0.5) / static_cast<double>(kN);
    sum_log += enzo::star::SamplePopIIIBinaryMassRatio(u, 20.0, 1.0, p);
  }
  const double exact_log_mean = (1.0 - 0.2) / std::log(1.0 / 0.2);
  check(std::fabs(sum_log / kN - exact_log_mean) < 1.0e-3, "gamma_q=-1 q mean matches exact");

  // Top-heavy mass ratio (gamma_q = 0.5): mean > flat mean
  p.mass_ratio_slope = Real(0.5);
  double sum_top = 0.0;
  for (int i = 0; i < kN; ++i) {
    const double u = (static_cast<double>(i) + 0.5) / static_cast<double>(kN);
    sum_top += enzo::star::SamplePopIIIBinaryMassRatio(u, 20.0, 1.0, p);
  }
  check(sum_top / kN > sum_flat / kN + 0.03, "Top-heavy gamma_q=+0.5 shifts mean upward");

  // Equal-mass mode (q_min = 1.0)
  p.mass_ratio_min = Real(1.0);
  check(std::fabs(enzo::star::SamplePopIIIBinaryMassRatio(0.37, 15.0, 1.0, p) - 1.0) < 1e-12,
        "q_min=1.0 produces exact equal-mass binary");

  // Fixed delay override
  p.delay_time_myr = Real(100.0);
  check(std::fabs(enzo::star::SampleNSMDelayTimeMyr(42, p) - 100.0) < 1e-12,
        "Fixed delay_time_myr override returns exact value");

  // Power-law DTD: beta = 1.0
  p.delay_time_myr = Real(-1.0);
  p.delay_min_myr = Real(10.0);
  p.delay_max_myr = Real(1000.0);
  p.dtd_slope = Real(1.0);
  p.rng_seed = 12345;
  double sum_dtd1 = 0.0;
  for (PINT id = 1; id <= kN; ++id) {
    const double t = enzo::star::SampleNSMDelayTimeMyr(id, p);
    check(t >= 10.0 - 1e-9 && t <= 1000.0 + 1e-9, "beta=1 DTD sample in [t_min, t_max]");
    sum_dtd1 += t;
  }
  const double exact_dtd1 = (1000.0 - 10.0) / std::log(1000.0 / 10.0);
  check(std::fabs(sum_dtd1 / kN - exact_dtd1) / exact_dtd1 < 0.03,
        "beta=1.0 DTD sample mean matches analytic expectation");
  check(enzo::star::SampleNSMDelayTimeMyr(777, p) == enzo::star::SampleNSMDelayTimeMyr(777, p),
        "SplitMix64 DTD sampling is strictly deterministic");

  // Power-law DTD: beta = 1.2
  p.dtd_slope = Real(1.2);
  double sum_dtd12 = 0.0;
  for (PINT id = 1; id <= kN; ++id) {
    const double t = enzo::star::SampleNSMDelayTimeMyr(id, p);
    check(t >= 10.0 - 1e-9 && t <= 1000.0 + 1e-9, "beta=1.2 DTD sample in [t_min, t_max]");
    sum_dtd12 += t;
  }
  const double a1 = 1.0 - 1.2;
  const double a2 = 2.0 - 1.2;
  const double exact_dtd12 = (a1 / a2) * (std::pow(1000.0, a2) - std::pow(10.0, a2)) /
                             (std::pow(1000.0, a1) - std::pow(10.0, a1));
  check(std::fabs(sum_dtd12 / kN - exact_dtd12) / exact_dtd12 < 0.03,
        "beta=1.2 DTD sample mean matches analytic expectation");

  // Legacy parameter alias parsing & canonical-only serialization
  enzo::star::PopIIINSMParams alias_p{};
  check(enzo::star::ReadPopIIINSMParam("PopIII_NeutronStarMergers = 1\n", alias_p) == 1,
        "Reads legacy alias PopIII_NeutronStarMergers");
  check(enzo::star::ReadPopIIINSMParam("PopIII_NSMDelayTime = 42.5\n", alias_p) == 1,
        "Reads legacy alias PopIII_NSMDelayTime");
  check(enzo::star::ReadPopIIINSMParam("PopIII_NSMExplosionEnergy = 2.5e50\n", alias_p) == 1,
        "Reads legacy alias PopIII_NSMExplosionEnergy");
  check(enzo::star::ReadPopIIINSMParam("PopIII_NSMMetalMass = 0.03\n", alias_p) == 1,
        "Reads legacy alias PopIII_NSMMetalMass");
  check(
      alias_p.enabled == 1 && std::fabs(static_cast<double>(alias_p.delay_time_myr) - 42.5) < 1e-5,
      "Legacy alias values stored properly");

  char write_buf[4096] = {};
  std::FILE *mem_fp = fmemopen(write_buf, sizeof(write_buf) - 1, "w");
  if (mem_fp != nullptr) {
    enzo::star::WritePopIIINSMParams(mem_fp, alias_p);
    std::fclose(mem_fp);
    check(std::strstr(write_buf, "PopIIINeutronStarMergers") != nullptr,
          "Canonical parameter name written");
    check(std::strstr(write_buf, "PopIII_NeutronStarMergers") == nullptr,
          "Legacy alias not emitted in WritePopIIINSMParams");
  }

  // Chemical registry auto-promotion when PopIIINeutronStarMergers == 1
  enzo::star::GlobalPopIIINSMParams().enabled = 1;
  int mm_flag = 0;
  enzo::chem::FinalizeChemicalRegistryConfig(mm_flag);
  check(mm_flag == 2, "PopIIINeutronStarMergers=1 promotes MultiMetals 0 -> 2");
  check(enzo::chem::GlobalConfig().has_any_baryon_chemical_fields(0),
        "has_any_baryon_chemical_fields returns true when NSM enabled");
  enzo::init::FieldSchema schema;
  enzo::chem::AppendChemicalTracersToSchema(schema, mm_flag);
  check(schema.find(Metallicity) >= 0 && schema.find(MetalRProcessDensity) >= 0,
        "Schema registers Metallicity and MetalRProcessDensity when NSM enabled");
}

// =========================================================================
// 2. Solar r-process abundance pattern normalization & physical yields
// =========================================================================
void test_rprocess_abundance_pattern() {
  double total_frac = 0.0;
  for (int z = 1; z <= enzo::chem::kMaxAtomicNumber; ++z) {
    const double f = enzo::star::NSMRProcessYieldFraction(z);
    if (z < 38) {
      check(f == 0.0, "r-process fraction is zero for Z < 38");
    } else if (!enzo::chem::HasSolarAbundance(z, 0)) {
      check(f == 0.0, "r-process fraction is zero for short-lived radioactive elements");
    }
    total_frac += f;
  }
  check(std::fabs(total_frac - 1.0) < 1.0e-12, "Sum of solar r-process fractions Z=38..92 == 1.0");

  const double m_ej = 0.025;
  const double m_sr = m_ej * enzo::star::NSMRProcessYieldFraction(38);
  const double m_ba = m_ej * enzo::star::NSMRProcessYieldFraction(56);
  const double m_eu = m_ej * enzo::star::NSMRProcessYieldFraction(63);
  const double m_pt = m_ej * enzo::star::NSMRProcessYieldFraction(78);
  const double m_au = m_ej * enzo::star::NSMRProcessYieldFraction(79);
  const double m_th = m_ej * enzo::star::NSMRProcessYieldFraction(90);
  const double m_u = m_ej * enzo::star::NSMRProcessYieldFraction(92);
  check(m_sr > 1.0e-3 && m_sr < 4.0e-3, "Sr yield ~ 2.1e-3 Msun for 0.025 Msun NSM");
  check(m_ba > 3.0e-4 && m_ba < 1.2e-3, "Ba yield ~ 6.7e-4 Msun for 0.025 Msun NSM");
  check(m_eu > 5.0e-5 && m_eu < 2.0e-4, "Eu yield ~ 1.0e-4 Msun for 0.025 Msun NSM");
  check(m_pt > 5.0e-4 && m_au > 1.5e-4, "3rd-peak Pt & Au yields physical");
  check(m_th > 1.0e-5 && m_u > 1.0e-6, "Actinide Th & U yields positive");
}

// =========================================================================
// 3. Binary radiation rates (including C-5 Heger+10 & nbins==2 regressions)
// =========================================================================
void test_binary_radiation_rates() {
  TopGridData meta{};
  reset_test_environment(meta);
  const Real time_u = static_cast<Real>(GlobalTimeUnits);
  const Coord pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
  const Real z3[3] = {Real(0), Real(0), Real(0)};

  const Real tau30 = static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(30.0) /
                                       static_cast<double>(time_u));
  const Real tau12 = static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(12.0) /
                                       static_cast<double>(time_u));

  // Regression C-5a: Asymmetric (30, 12) Msun IndividualStarPopIII under Heger & Woosley (2010)
  auto &ip = enzo::star::GlobalIndividualStarParams();
  ip.pop3_radiation_model = 1;
  ip.fuv_heating = 1;
  ip.lw_radiation = 1;
  PopIIIHeliumIonization = TRUE;
  RadiativeTransferHydrogenOnly = FALSE;

  Star s1, s2, sbin;
  s1.LoadFromPODFields(nullptr, 1, IndividualStarPopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3,
                       Real(30.0), Real(30.0), Real(0), Real(0), Coord(0.0), tau30, Real(0),
                       Real(0), Real(0), false, 0, nullptr, nullptr);
  s1.LoadIndividualSidecarFields(Real(30.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U);

  s2.LoadFromPODFields(nullptr, 2, IndividualStarPopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3,
                       Real(12.0), Real(12.0), Real(0), Real(0), Coord(0.0), tau12, Real(0),
                       Real(0), Real(0), false, 0, nullptr, nullptr);
  s2.LoadIndividualSidecarFields(Real(12.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U);

  sbin.LoadFromPODFields(nullptr, 3, IndividualStarPopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3,
                         Real(42.0), Real(42.0), Real(0), Real(0), Coord(0.0), tau30, Real(0),
                         Real(0), Real(0), false, 0, nullptr, nullptr);
  sbin.LoadIndividualSidecarFields(
      Real(30.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(12.0), Real(0), Real(0),
      static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive), 0U, 0U, 1U);

  int nb1 = 0, nb2 = 0, nbb = 0;
  Real e1[8] = {}, e2[8] = {}, eb[8] = {};
  double q1[8] = {}, q2[8] = {}, qb[8] = {};
  s1.ComputePhotonRates(time_u, nb1, e1, q1);
  s2.ComputePhotonRates(time_u, nb2, e2, q2);
  sbin.ComputePhotonRates(time_u, nbb, eb, qb);
  check(nbb == 8 && nb1 == 8 && nb2 == 8, "Heger+10 Pop III binary returns 8-bin spectrum");
  for (int b : {0, 1, 2, 3, 7}) {
    const double q_ref = q1[b] + q2[b];
    check(q_ref > 0.0 && std::fabs(qb[b] - q_ref) / q_ref < 1.0e-6,
          "C-5a: Heger+10 kBothAlive Q[b] == Q(30, tau30) + Q(12, tau12)");
  }

  // kSecondaryAlive radiates strictly as M2 = 12 Msun with tau12
  sbin.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive));
  sbin.SetLifetime(tau12);
  sbin.SetMass(Real(15.0));
  sbin.ComputePhotonRates(time_u, nbb, eb, qb);
  for (int b : {0, 1, 2, 3, 7}) {
    check(std::fabs(qb[b] - q2[b]) / q2[b] < 1.0e-6, "kSecondaryAlive Q[b] == Q(M2, tau12)");
  }

  // Regression C-5b: nbins == 2 LW packing (!He && !OpticallyThinH2) without HeI aliasing
  ip.pop3_radiation_model = 0;
  ip.fuv_heating = 0;
  ip.lw_radiation = 0;
  PopIIIHeliumIonization = FALSE;
  RadiativeTransferHydrogenOnly = TRUE;
#ifdef TRANSFER
  RadiativeTransferOpticallyThinH2 = FALSE;
#endif
  sbin.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive));
  sbin.SetLifetime(tau30);
  s1.ComputePhotonRates(time_u, nb1, e1, q1);
  s2.ComputePhotonRates(time_u, nb2, e2, q2);
  sbin.ComputePhotonRates(time_u, nbb, eb, qb);
#ifdef TRANSFER
  check(nbb == 2, "C-5b: !He && !OpticallyThinH2 yields nbins == 2");
  check(std::fabs(qb[1] - (q1[3] + q2[3])) / (q1[3] + q2[3]) < 1.0e-6,
        "C-5b: nbins==2 slot 1 equals pure LW sum Q1[3] + Q2[3] without HeI aliasing");
#endif

  // Classic PopIII binary radiation check
  Star c1, c2, cbin;
  c1.LoadFromPODFields(nullptr, 10, PopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3, Real(30.0),
                       Real(30.0), Real(0), Real(0), Coord(0.0), tau30, Real(0), Real(0), Real(0),
                       false, 0, nullptr, nullptr);
  c2.LoadFromPODFields(nullptr, 11, PopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3, Real(12.0),
                       Real(12.0), Real(0), Real(0), Coord(0.0), tau12, Real(0), Real(0), Real(0),
                       false, 0, nullptr, nullptr);
  cbin.LoadFromPODFields(nullptr, 12, PopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3, Real(42.0),
                         Real(42.0), Real(0), Real(0), Coord(0.0), tau30, Real(0), Real(0), Real(0),
                         false, 0, nullptr, nullptr);
  cbin.LoadIndividualSidecarFields(
      Real(30.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(12.0), Real(0), Real(0),
      static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive), 0U, 0U, 0U);
  c1.ComputePhotonRates(time_u, nb1, e1, q1);
  c2.ComputePhotonRates(time_u, nb2, e2, q2);
  cbin.ComputePhotonRates(time_u, nbb, eb, qb);
  check(std::fabs(qb[0] - (q1[0] + q2[0])) / (q1[0] + q2[0]) < 1.0e-6 &&
            std::fabs(qb[3] - (q1[3] + q2[3])) / (q1[3] + q2[3]) < 1.0e-6,
        "Classic PopIII kBothAlive combines Q1 + Q2 cleanly");

  // NSBinary is strictly dark
  Star nsb;
  nsb.LoadFromPODFields(nullptr, 13, NSBinary, NO_FEEDBACK, 0, 1, pos, z3, z3, z3, Real(2.8),
                        Real(2.8), Real(0), Real(0), Coord(0.0), Real(10.0), Real(0), Real(0),
                        Real(0), false, 0, nullptr, nullptr);
  nsb.LoadIndividualSidecarFields(
      Real(15.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(12.0), Real(1.5), Real(1.3),
      static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary), 1U, 1U, 1U);
  check(!nsb.IsARadiationSource(Coord(1.0)), "NSBinary IsARadiationSource == false");
  nsb.ComputePhotonRates(time_u, nbb, eb, qb);
  check(nbb == 0 && qb[0] == 0.0 && qb[3] == 0.0, "NSBinary ComputePhotonRates returns nbins == 0");
}

// =========================================================================
// 4. Full IndividualStarPopIII two-stage binary lifecycle & conservation
// =========================================================================
void test_individual_pop3_binary_lifecycle_and_conservation() {
  TopGridData meta{};
  reset_test_environment(meta);

  StarParticleCreation = (1 << INDIVIDUAL_STAR);
  StarParticleFeedback = (1 << INDIVIDUAL_STAR);
  MultiMetals = 2;

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.atomic_numbers = {6, 8, 26, 38, 56, 63, 79};  // C, O, Fe, Sr, Ba, Eu, Au
  chem_cfg.follow_stellar_yields = 1;
  chem_cfg.pop3_formation = 1;
  chem_cfg.pop3_separate_yields = 1;

  auto &ip = enzo::star::GlobalIndividualStarParams();
  ip.feedback_stencil_size = Real(3.0);
  ip.feedback_radius_pc = Real(-1.0);
  ip.feedback_mode = 0;

  auto &nsm = enzo::star::GlobalPopIIINSMParams();
  nsm.enabled = 1;
  nsm.delay_time_myr = Real(5.0);  // 5 Myr fixed delay for deterministic check
  nsm.binary_survival_fraction = Real(1.0);
  nsm.ejecta_mass_msun = Real(0.025);
  nsm.explosion_energy_erg = 1.0e50;
  enzo::star::FinalizePopIIINSMParams();

  check(enzo::star::EnsureIndividualStarTablesInitialized(false) == SUCCESS,
        "Individual star tables loaded");
  check(enzo::star::StellarYieldTableSet::instance().ensure_loaded() == SUCCESS,
        "IndividualStarYields.h5 loaded");

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, false, false);
  schema.add_species(1);
  schema.add(Metallicity, "Metal_Density");
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);

  std::vector<HierarchyEntry *> entries;
  HierarchyEntry *root = new HierarchyEntry{};
  entries.push_back(root);
  int dims[MAX_DIMENSION] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                             16 + 2 * NumberOfGhostZones};
  Coord le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  grid *gd = new grid;
  gd->SetProcessorNumber(0);
  gd->SetGridID(1);
  gd->PrepareGrid(3, dims, le, re, 0);
  gd->SetTime(meta.Time);
  gd->SetTimeStep(Real(0.01));
  if (MyProcessorNumber == 0) {
    gd->ApplyFieldSchema(schema);
    gd->AllocateGrids();
    const int ncells = gd->GetGridSize();
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density)), ncells, Real(1.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy)), ncells, Real(1.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIDensity)), ncells, Real(0.76));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIIDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIDensity)), ncells, Real(0.24));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIIDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(ElectronDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity)), ncells, Real(0.0));
    enzo::chem::InitializeGridChemicalTracerFields(*gd, nullptr, chem_cfg);
  }
  root->GridData = gd;

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, root, 0);
  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  enzo::particles::HierarchyAABBIndex::instance().ensure_built(levels, 0, 0);

  auto integrate_field_msun = [&](field_type ft) -> double {
    double loc = 0.0;
    if (MyProcessorNumber == 0) {
      gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int fi = gd->FindBaryonFieldIndex(ft);
      if (fi >= 0) {
        const Real *f = gd->AccessBaryonField(fi);
        const int nx = gd->GetGridDimension(0);
        const int ny = gd->GetGridDimension(1);
        const int gs0 = gd->GetGridStartIndex(0), ge0 = gd->GetGridEndIndex(0);
        const int gs1 = gd->GetGridStartIndex(1), ge1 = gd->GetGridEndIndex(1);
        const int gs2 = gd->GetGridStartIndex(2), ge2 = gd->GetGridEndIndex(2);
        const double vc = std::pow(1.0 / 16.0, 3.0);
        for (int k = gs2; k <= ge2; ++k) {
          for (int j = gs1; j <= ge1; ++j) {
            for (int i = gs0; i <= ge0; ++i) {
              loc += vc * static_cast<double>(f[(k * ny + j) * nx + i]);
            }
          }
        }
      }
    }
    double glb = loc;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc, &glb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    return glb * (GlobalMassUnits / SolarMass);
  };

  auto integrate_energy_erg = [&]() -> double {
    double loc = 0.0;
    if (MyProcessorNumber == 0) {
      gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      const Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
      const int nx = gd->GetGridDimension(0);
      const int ny = gd->GetGridDimension(1);
      const int gs0 = gd->GetGridStartIndex(0), ge0 = gd->GetGridEndIndex(0);
      const int gs1 = gd->GetGridStartIndex(1), ge1 = gd->GetGridEndIndex(1);
      const int gs2 = gd->GetGridStartIndex(2), ge2 = gd->GetGridEndIndex(2);
      const double vc = std::pow(1.0 / 16.0, 3.0);
      for (int k = gs2; k <= ge2; ++k) {
        for (int j = gs1; j <= ge1; ++j) {
          for (int i = gs0; i <= ge0; ++i) {
            const int idx = (k * ny + j) * nx + i;
            loc += vc * static_cast<double>(rho[idx]) * static_cast<double>(te[idx]);
          }
        }
      }
    }
    double glb = loc;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc, &glb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    const double vel_u = GlobalLengthUnits / GlobalTimeUnits;
    return glb * GlobalMassUnits * vel_u * vel_u;
  };

  // Place asymmetric (15, 12) Msun IndividualStarPopIII binary at grid center on rank 0
  auto &table = enzo::particles::RankStarTable::instance();
  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.ensure_schema();
  const Real tau15 =
      static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(15.0) / GlobalTimeUnits);
  const Real tau12 =
      static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(12.0) / GlobalTimeUnits);
  const Coord pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
  const Real z3[3] = {Real(0), Real(0), Real(0)};

  if (MyProcessorNumber == 0) {
    gd->AllocateNewParticles(1);
    gd->SetNumberOfParticles(1);
    const Real p_attr[4] = {Real(0.0), tau15, Real(0.0), Real(15.0)};
    const Real pmass_code =
        static_cast<Real>((27.0 * SolarMass) / (GlobalMassUnits * std::pow(1.0 / 16.0, 3.0)));
    gd->SetParticleAt(0, pmass_code, 1001, PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII, pos, z3, p_attr,
                      4);

    Star s;
    s.LoadFromPODFields(gd, 1001, IndividualStarPopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3,
                        Real(27.0), Real(27.0), Real(0), Real(0), Coord(0.0), tau15, Real(0),
                        Real(0), Real(0), false, 0, nullptr, nullptr);
    s.LoadIndividualSidecarFields(
        Real(15.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(12.0), Real(0), Real(0),
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive), 0U, 0U, 1U);
    table.rebuild_csr_partition(levels);
    table.upsert_from_star(s, 0);
    table.rebuild_csr_partition(levels);
  } else {
    table.rebuild_csr_partition(levels);
  }
  G_TotalNumberOfStars = 1;

  auto advance_epoch = [&](Coord t_now) {
    gd->SetTime(t_now);
    meta.Time = t_now;
    const int nloc = table.num_local_stars();
    for (int i = 0; i < nloc; ++i) {
      Star s;
      table.record_to_star(i, s);
      s.SetFeedbackFlag(t_now);
      table.star_to_record(s, i, true);
    }
    std::vector<std::uint8_t> fb_flags;
    check(StarParticleAddFeedback(&meta, levels, 0, fb_flags) == SUCCESS,
          "StarParticleAddFeedback succeeded");
    check(StarParticleDeath(levels, &meta, 0, fb_flags) == SUCCESS, "StarParticleDeath succeeded");
  };

  // --- Epoch 1: Primary (15 Msun) CCSN ---
  const double m_gas_0 = integrate_field_msun(Density);
  const double m_rproc_0 = integrate_field_msun(MetalRProcessDensity);
  advance_epoch(Coord(tau15) + Coord(0.05));

  const double m_gas_1 = integrate_field_msun(Density);
  const double m_rproc_1 = integrate_field_msun(MetalRProcessDensity);
  const double m_c_1 = integrate_field_msun(enzo::chem::primary_element_field(6));
  const double m_o_1 = integrate_field_msun(enzo::chem::primary_element_field(8));
  check(m_gas_1 - m_gas_0 > 12.0 && m_gas_1 - m_gas_0 < 14.5,
        "Primary 15 Msun CCSN injects ~13.35 Msun gas");
  check(m_c_1 > 0.1 && m_o_1 > 0.5, "Primary 15 Msun CCSN enriches C and O");
  check(std::fabs(m_rproc_1 - m_rproc_0) < 1.0e-12, "Primary CCSN injects zero NSM r-process");

  double m_rem1_obs = 0.0;
  if (MyProcessorNumber == 0) {
    const int idx = table.find_index_by_id(1001);
    check(idx >= 0, "Binary remains active in RankStarTable after primary CCSN");
    Star s;
    table.record_to_star(idx, s);
    check(s.ReturnType() == IndividualStarPopIII, "Binary stays IndividualStarPopIII after M1 SN");
    check(s.GetBinaryStageValue() ==
              static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive),
          "Binary transitioned to kSecondaryAlive");
    check(s.GetPrimaryRemnantKindValue() ==
              static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS),
          "Primary 15 Msun left NS remnant");
    m_rem1_obs = static_cast<double>(s.GetRemnantMass1Value());
    check(m_rem1_obs > 1.1 && m_rem1_obs < 2.2, "Primary NS remnant mass in [1.1, 2.2] Msun");
    check(std::fabs(static_cast<double>(s.ReturnMass()) - (m_rem1_obs + 12.0)) < 1.0e-4,
          "Star mass after primary CCSN == M_rem1 + M2");
    check(std::fabs(static_cast<double>(s.ReturnLifetime() - tau12)) < 1.0e-5,
          "Binary LifeTime updated to tau(M2)");
  }

  // --- Epoch 2: Secondary (12 Msun) CCSN -> NSBinary ---
  const Coord t_ep2 = Coord(tau12) + Coord(0.05);
  advance_epoch(t_ep2);

  const double m_gas_2 = integrate_field_msun(Density);
  const double m_fe_2 = integrate_field_msun(enzo::chem::primary_element_field(26));
  check(m_gas_2 - m_gas_1 > 9.5 && m_gas_2 - m_gas_1 < 11.2,
        "Secondary 12 Msun CCSN injects ~10.69 Msun gas");
  check(m_fe_2 > 0.03, "Secondary 12 Msun CCSN enriches Fe");

  double m_nsb_before = 0.0;
  Coord t_nsb_end = Coord(0.0);
  if (MyProcessorNumber == 0) {
    const int idx = table.find_index_by_id(1001);
    check(idx >= 0, "NSBinary remains active in RankStarTable after secondary CCSN");
    Star s;
    table.record_to_star(idx, s);
    check(s.ReturnType() == NSBinary, "Binary transitioned to NSBinary (type 17)");
    check(s.GetBinaryStageValue() ==
              static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary),
          "BinaryStage == kNSBinary");
    check(s.GetSecondaryRemnantKindValue() ==
              static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS),
          "Secondary 12 Msun left NS remnant");
    m_nsb_before = static_cast<double>(s.ReturnMass());
    const double m_rem2_obs = static_cast<double>(s.GetRemnantMass2Value());
    check(std::fabs(m_nsb_before - (m_rem1_obs + m_rem2_obs)) < 1.0e-4,
          "NSBinary mass == M_rem1 + M_rem2");
    const Real exp_delay = static_cast<Real>(5.0 * 1.0e6 * yr_s / GlobalTimeUnits);
    check(std::fabs(static_cast<double>(s.ReturnLifetime() - exp_delay)) /
                  static_cast<double>(exp_delay) <
              1.0e-5,
          "NSBinary LifeTime matches fixed 5 Myr delay");
    t_nsb_end = s.ReturnBirthTime() + Coord(s.ReturnLifetime());
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    double tmp_t = static_cast<double>(t_nsb_end);
    MPI_Bcast(&tmp_t, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    t_nsb_end = static_cast<Coord>(tmp_t);
  }
#endif

  // --- Epoch 3: NSM merger & exact r-process element conservation ---
  const double e_before_nsm = integrate_energy_erg();
  const double m_sr_before = integrate_field_msun(enzo::chem::primary_element_field(38));
  const double m_ba_before = integrate_field_msun(enzo::chem::primary_element_field(56));
  const double m_eu_before = integrate_field_msun(enzo::chem::primary_element_field(63));
  const double m_au_before = integrate_field_msun(enzo::chem::primary_element_field(79));
  const double m_eu_p3_before = integrate_field_msun(enzo::chem::pop3_element_field(63));
  const double m_met_before = integrate_field_msun(Metallicity);
  const double m_p3met_before = integrate_field_msun(MetalPopIIIDensity);

  advance_epoch(t_nsb_end + Coord(0.05));

  const double m_gas_3 = integrate_field_msun(Density);
  const double e_after_nsm = integrate_energy_erg();
  const double m_rproc_3 = integrate_field_msun(MetalRProcessDensity);
  const double m_met_3 = integrate_field_msun(Metallicity);
  const double m_p3met_3 = integrate_field_msun(MetalPopIIIDensity);
  const double dm_sr = integrate_field_msun(enzo::chem::primary_element_field(38)) - m_sr_before;
  const double dm_ba = integrate_field_msun(enzo::chem::primary_element_field(56)) - m_ba_before;
  const double dm_eu = integrate_field_msun(enzo::chem::primary_element_field(63)) - m_eu_before;
  const double dm_au = integrate_field_msun(enzo::chem::primary_element_field(79)) - m_au_before;
  const double dm_eu_p3 = integrate_field_msun(enzo::chem::pop3_element_field(63)) - m_eu_p3_before;

  check(std::fabs((m_gas_3 - m_gas_2) - 0.025) < 1.0e-5,
        "NSM injects exact ejecta_mass_msun = 0.025 Msun into gas");
  check(std::fabs((e_after_nsm - e_before_nsm) - 1.0e50) / 1.0e50 < kRelTol,
        "NSM injects exact explosion_energy_erg = 1e50 erg");
  check(std::fabs((m_rproc_3 - m_rproc_1) - 0.025) / 0.025 < kRelTol,
        "NSM injects exact 0.025 Msun into RProcess_Metal_Density");
  check(std::fabs((m_met_3 - m_met_before) - 0.025) / 0.025 < kRelTol,
        "NSM injects exact 0.025 Msun into Metallicity");
  check(std::fabs((m_p3met_3 - m_p3met_before) - 0.025) / 0.025 < kRelTol,
        "NSM injects exact 0.025 Msun into PopIII_Metal_Density");
  check(std::fabs(dm_sr - 0.025 * enzo::star::NSMRProcessYieldFraction(38)) /
                (0.025 * enzo::star::NSMRProcessYieldFraction(38)) <
            kRelTol,
        "NSM Sr_Density matches M_ej * f_r(Sr)");
  check(std::fabs(dm_ba - 0.025 * enzo::star::NSMRProcessYieldFraction(56)) /
                (0.025 * enzo::star::NSMRProcessYieldFraction(56)) <
            kRelTol,
        "NSM Ba_Density matches M_ej * f_r(Ba)");
  check(std::fabs(dm_eu - 0.025 * enzo::star::NSMRProcessYieldFraction(63)) /
                (0.025 * enzo::star::NSMRProcessYieldFraction(63)) <
            kRelTol,
        "NSM Eu_Density matches M_ej * f_r(Eu)");
  check(std::fabs(dm_au - 0.025 * enzo::star::NSMRProcessYieldFraction(79)) /
                (0.025 * enzo::star::NSMRProcessYieldFraction(79)) <
            kRelTol,
        "NSM Au_Density matches M_ej * f_r(Au)");
  check(std::fabs(dm_eu_p3 - dm_eu) / dm_eu < kRelTol,
        "NSM PopIII separate Eu_Density_2 matches primary Eu_Density");

  if (MyProcessorNumber == 0) {
    check(table.find_index_by_id(1001) < 0,
          "Merged NSBinary passively demoted out of RankStarTable");
    const auto *ch = chem_tbl.find_header(1001);
    check(ch != nullptr && ch->particle_type == PARTICLE_TYPE_INDIVIDUAL_STAR_REMNANT &&
              ch->binary_stage ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kMergedOrDead),
          "Merged NSBinary chemical header updated to IndividualStarRemnant + kMergedOrDead");
  }

  // --- Non-NSB outcomes & C-6 regression checks ---
  auto run_binary_outcome = [&](PINT pid, double m1, double m2, int &out_final_death,
                                Star &out_final_star) {
    const Real t1 =
        static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(m1) / GlobalTimeUnits);
    const auto yield_ch = enzo::star::BuildIndividualStarYieldChannels();
    Star s;
    s.LoadFromPODFields(gd, pid, IndividualStarPopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3,
                        Real(m1 + m2), Real(m1 + m2), Real(0), Real(0), Coord(0.0), t1, Real(0),
                        Real(0), Real(0), false, 0, nullptr, nullptr);
    s.LoadIndividualSidecarFields(
        Real(m1), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(m2), Real(0), Real(0),
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive), 0U, 0U, 1U);
    out_final_death = 0;
    for (int step = 0; step < 6; ++step) {
      const Coord t_step = s.ReturnBirthTime() + Coord(s.ReturnLifetime()) + Coord(0.05);
      s.SetFeedbackFlag(t_step);
      if (enzo::star::IsMultiElementStarFeedbackFlag(s.ReturnFeedbackFlag())) {
        enzo::star::IndividualStarFeedbackEvent ev{};
        enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
            s, t_step, Real(0.01), Real(1.0 / 16.0), static_cast<Real>(GlobalDensityUnits),
            static_cast<Real>(GlobalLengthUnits), static_cast<Real>(GlobalTimeUnits),
            static_cast<Real>(GlobalLengthUnits / GlobalTimeUnits), yield_ch, ev);
      }
      const int d = s.HitEndpoint(t_step);
      if (d != 0 || s.ReturnType() == NSBinary) {
        out_final_death = d;
        break;
      }
    }
    out_final_star = s;
  };

  if (MyProcessorNumber == 0) {
    int death = 0;
    Star sf;

    // 1. (30, 15) Msun: BH + NS -> IndividualStarRemnant, NOT NSBinary
    run_binary_outcome(2001, 30.0, 15.0, death, sf);
    check(death == 1 && sf.ReturnType() == IndividualStarRemnant &&
              sf.GetPrimaryRemnantKindValue() ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kBH) &&
              sf.GetSecondaryRemnantKindValue() ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS),
          "(30, 15) Msun BH+NS demotes to IndividualStarRemnant without forming NSBinary");

    // 2. Regression C-6: (280, 180) Msun: Primary BH (280 Msun) + Secondary PISN (180 Msun)
    //    must preserve exact 280 Msun primary BH mass and NOT delete the particle!
    run_binary_outcome(2002, 280.0, 180.0, death, sf);
    check(death == 1 && sf.ReturnType() == IndividualStarRemnant &&
              std::fabs(static_cast<double>(sf.ReturnMass()) - 280.0) < 1.0e-3,
          "C-6: (280, 180) Msun primary BH + secondary PISN preserves 280 Msun BH remnant");

    // 3. (180, 12) Msun: Primary PISN + Secondary NS -> survives to secondary CCSN -> remnant
    run_binary_outcome(2003, 180.0, 12.0, death, sf);
    check(death == 1 && sf.ReturnType() == IndividualStarRemnant &&
              sf.GetPrimaryRemnantKindValue() ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNone) &&
              sf.GetSecondaryRemnantKindValue() ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS) &&
              sf.ReturnMass() > Real(1.1) && sf.ReturnMass() < Real(2.1),
          "(180, 12) Msun primary PISN + secondary NS retains exact secondary NS mass");

    // 4. (180, 160) Msun: Double PISN -> KILL_ALL true deletion
    run_binary_outcome(2004, 180.0, 160.0, death, sf);
    check(death == 2, "(180, 160) Msun double PISN triggers KILL_ALL true deletion");

    // 5. Equal-mass (14, 14) Msun: both CCSN fire on consecutive steps -> NSBinary
    run_binary_outcome(2005, 14.0, 14.0, death, sf);
    check(death == 0 && sf.ReturnType() == NSBinary && sf.ReturnMass() > Real(2.2),
          "Equal-mass (14, 14) Msun binary fires both CCSNe cleanly and forms NSBinary");
  }

  cleanup_hierarchy(levels, entries);
}

// =========================================================================
// 5. Standalone classic PopIII (POP3_STAR) binary & NSM lifecycle
// =========================================================================
void test_classic_pop3_binary_lifecycle() {
  TopGridData meta{};
  reset_test_environment(meta);

  // Classic POP3_STAR ONLY: INDIVIDUAL_STAR OFF, follow_stellar_yields = 0!
  StarParticleCreation = (1 << POP3_STAR);
  StarParticleFeedback = (1 << POP3_STAR);
  PopIIIInitialMassFunction = FALSE;
  PopIIIStarMass = Real(14.0);
  PopIIILowerMassCutoff = Real(10.0);
  PopIIISupernovaUseColour = TRUE;
  PopIIISupernovaRadius = Real(10.0);
  PopIIIBlackHoles = TRUE;

  auto &chem_cfg = enzo::chem::GlobalConfig();
  chem_cfg.follow_stellar_yields = 0;
  chem_cfg.atomic_numbers = {26, 63};  // Fe, Eu
  auto &nsm = enzo::star::GlobalPopIIINSMParams();
  nsm.enabled = 1;
  nsm.binary_fraction = Real(1.0);
  nsm.mass_ratio_min = Real(1.0);  // Exact (14, 14) Msun equal-mass binary
  nsm.delay_time_myr = Real(4.0);
  nsm.binary_survival_fraction = Real(1.0);
  nsm.ejecta_mass_msun = Real(0.025);
  nsm.explosion_energy_erg = 1.0e50;
  enzo::star::FinalizePopIIINSMParams();
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals);

  // Clear yield tables explicitly to prove standalone classic PopIII + NSM does NOT need
  // IndividualStarYields.h5 on disk!
  enzo::star::StellarYieldTableSet::instance().clear();

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, false, false);
  schema.add_species(1);
  schema.add(Metallicity, "Metal_Density");
  schema.add(SNColour, "SN_Colour");
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);

  std::vector<HierarchyEntry *> entries;
  HierarchyEntry *root = new HierarchyEntry{};
  entries.push_back(root);
  int dims[MAX_DIMENSION] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                             16 + 2 * NumberOfGhostZones};
  Coord le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  grid *gd = new grid;
  gd->SetProcessorNumber(0);
  gd->SetGridID(1);
  gd->PrepareGrid(3, dims, le, re, 0);
  gd->SetTime(meta.Time);
  gd->SetTimeStep(Real(0.01));
  if (MyProcessorNumber == 0) {
    gd->ApplyFieldSchema(schema);
    gd->AllocateGrids();
    const int ncells = gd->GetGridSize();
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density)), ncells, Real(1.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy)), ncells, Real(1.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIDensity)), ncells, Real(0.76));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIIDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIDensity)), ncells, Real(0.24));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIIDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(ElectronDensity)), ncells,
                Real(tiny_number));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(SNColour)), ncells, Real(0.0));
    enzo::chem::InitializeGridChemicalTracerFields(*gd, nullptr, chem_cfg);
  }
  root->GridData = gd;

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, root, 0);
  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  enzo::particles::HierarchyAABBIndex::instance().ensure_built(levels, 0, 0);

  auto &table = enzo::particles::RankStarTable::instance();
  const Coord pos[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
  const Real z3[3] = {Real(0), Real(0), Real(0)};
  if (MyProcessorNumber == 0) {
    gd->AllocateNewParticles(1);
    gd->SetNumberOfParticles(1);
    const Real p_attr[4] = {Real(0.0), Real(1.0), Real(0.0), Real(14.0)};
    const Real pmass_code =
        static_cast<Real>((28.0 * SolarMass) / (GlobalMassUnits * std::pow(1.0 / 16.0, 3.0)));
    gd->SetParticleAt(0, pmass_code, 3001, -PARTICLE_TYPE_SINGLE_STAR, pos, z3, p_attr, 4);

    Star unborn;
    unborn.LoadFromPODFields(gd, 3001, -PopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3, Real(28.0),
                             Real(14.0), Real(0), Real(0), Coord(0.0), Real(1.0), Real(0), Real(0),
                             Real(0), false, 0, nullptr, nullptr);
    table.rebuild_csr_partition(levels);
    table.upsert_from_star(unborn, 0);
    table.rebuild_csr_partition(levels);
  } else {
    table.rebuild_csr_partition(levels);
  }
  G_TotalNumberOfStars = 1;

  // Step 1: StarParticleMergeNew draws binary companion & is idempotent on repeat call
  check(StarParticleMergeNew(levels) == SUCCESS, "StarParticleMergeNew succeeded (pass 1)");
  check(StarParticleMergeNew(levels) == SUCCESS, "StarParticleMergeNew succeeded (pass 2)");
  if (MyProcessorNumber == 0) {
    const int idx = table.find_index_by_id(3001);
    Star s;
    table.record_to_star(idx, s);
    check(std::fabs(static_cast<double>(s.ReturnFinalMass()) - 28.0) < 1.0e-5,
          "Classic -PopIII binary FinalMass == M1 + M2 == 28 Msun (idempotent)");
    check(std::fabs(static_cast<double>(s.GetBirthMassValue()) - 14.0) < 1.0e-5 &&
              std::fabs(static_cast<double>(s.GetSecondaryBirthMassValue()) - 14.0) < 1.0e-5,
          "Classic -PopIII stores distinct BirthMass=14 and SecondaryBirthMass=14");
    check(s.GetOriginIndividualStarValue() == 0U, "Classic PopIII sets OriginIndividualStar == 0");
    // Activate star after FORMATION
    s.ActivateNewStar(Coord(0.0), Real(0.01));
    check(s.ReturnType() == PopIII, "Classic PopIII binary activated cleanly");
    table.star_to_record(s, idx, true);
  }

  auto integrate_msun = [&](field_type ft) -> double {
    double loc = 0.0;
    if (MyProcessorNumber == 0) {
      gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const int fi = gd->FindBaryonFieldIndex(ft);
      if (fi >= 0) {
        const Real *f = gd->AccessBaryonField(fi);
        const int nx = gd->GetGridDimension(0);
        const int ny = gd->GetGridDimension(1);
        const int gs0 = gd->GetGridStartIndex(0), ge0 = gd->GetGridEndIndex(0);
        const int gs1 = gd->GetGridStartIndex(1), ge1 = gd->GetGridEndIndex(1);
        const int gs2 = gd->GetGridStartIndex(2), ge2 = gd->GetGridEndIndex(2);
        const double vc = std::pow(1.0 / 16.0, 3.0);
        for (int k = gs2; k <= ge2; ++k) {
          for (int j = gs1; j <= ge1; ++j) {
            for (int i = gs0; i <= ge0; ++i) {
              loc += vc * static_cast<double>(f[(k * ny + j) * nx + i]);
            }
          }
        }
      }
    }
    double glb = loc;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc, &glb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    return glb * (GlobalMassUnits / SolarMass);
  };

  auto step_once = [&](Coord t_now) {
    gd->SetTime(t_now);
    meta.Time = t_now;
    for (int i = 0; i < table.num_local_stars(); ++i) {
      Star s;
      table.record_to_star(i, s);
      s.SetFeedbackFlag(t_now);
      table.star_to_record(s, i, true);
    }
    std::vector<std::uint8_t> fb;
    check(StarParticleAddFeedback(&meta, levels, 0, fb) == SUCCESS,
          "Classic PopIII AddFeedback succeeded");
    check(StarParticleDeath(levels, &meta, 0, fb) == SUCCESS, "Classic PopIII Death succeeded");
  };

  const Real tau14 =
      static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(14.0) / GlobalTimeUnits);
  step_once(Coord(tau14) + Coord(0.05));  // Primary CCSN
  const double sn_col_1 = integrate_msun(SNColour);
  check(sn_col_1 > 0.5, "Classic PopIII primary CCSN populates SN_Colour");

  step_once(Coord(tau14) + Coord(0.10));  // Secondary CCSN -> NSBinary
  const double sn_col_2 = integrate_msun(SNColour);
  check(sn_col_2 > sn_col_1 + 0.5, "Classic PopIII secondary CCSN populates SN_Colour");

  Coord t_merge = Coord(0.0);
  if (MyProcessorNumber == 0) {
    const int idx = table.find_index_by_id(3001);
    check(idx >= 0, "Classic PopIII NSBinary active");
    Star s;
    table.record_to_star(idx, s);
    check(s.ReturnType() == NSBinary, "Classic PopIII transitioned to NSBinary");
    t_merge = s.ReturnBirthTime() + Coord(s.ReturnLifetime()) + Coord(0.05);
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    double tm = static_cast<double>(t_merge);
    MPI_Bcast(&tm, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    t_merge = static_cast<Coord>(tm);
  }
#endif

  const double rproc_pre = integrate_msun(MetalRProcessDensity);
  const double eu_pre = integrate_msun(enzo::chem::primary_element_field(63));
  step_once(t_merge);  // NSM merger -> BlackHole (PopIIIBlackHoles == TRUE)
  const double sn_col_3 = integrate_msun(SNColour);
  const double rproc_post = integrate_msun(MetalRProcessDensity);
  const double eu_post = integrate_msun(enzo::chem::primary_element_field(63));

  check(std::fabs((rproc_post - rproc_pre) - 0.025) / 0.025 < kRelTol,
        "Standalone classic PopIII NSM injects exact 0.025 Msun into RProcess_Metal_Density");
  check(std::fabs((eu_post - eu_pre) - 0.025 * enzo::star::NSMRProcessYieldFraction(63)) /
                (0.025 * enzo::star::NSMRProcessYieldFraction(63)) <
            kRelTol,
        "Standalone classic PopIII NSM injects exact Eu without IndividualStarYields.h5");
  check(std::fabs(sn_col_3 - sn_col_2) < 1.0e-10, "NSM does not pollute SN_Colour");
  check(!enzo::star::StellarYieldTableSet::instance().is_loaded(),
        "Q-3: Standalone classic PopIII + NSM never required IndividualStarYields.h5");

  if (MyProcessorNumber == 0) {
    const int idx = table.find_index_by_id(3001);
    check(idx >= 0, "PopIIIBlackHoles=1 retains merged remnant as BlackHole");
    Star s;
    table.record_to_star(idx, s);
    check(s.ReturnType() == BlackHole &&
              s.GetBinaryStageValue() ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kMergedOrDead),
          "Classic PopIII NSM demoted to BlackHole with kMergedOrDead");
  }

  // Disabled-feedback non-livelock check
  StarParticleFeedback = 0;
  PopIIIBlackHoles = FALSE;
  Star no_fb_bin;
  no_fb_bin.LoadFromPODFields(gd, 3002, PopIII, NO_FEEDBACK, 0, 1, pos, z3, z3, z3, Real(28.0),
                              Real(28.0), Real(0), Real(0), Coord(0.0), tau14, Real(0), Real(0),
                              Real(0), false, 0, nullptr, nullptr);
  no_fb_bin.LoadIndividualSidecarFields(
      Real(14.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(14.0), Real(0), Real(0),
      static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive), 0U, 0U, 0U);
  const int d1 = no_fb_bin.HitEndpoint(Coord(tau14) + Coord(0.05));
  check(d1 == 0 && no_fb_bin.GetBinaryStageValue() ==
                       static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive),
        "Disabled-feedback binary advances kBothAlive -> kSecondaryAlive without livelock");
  const int d2 = no_fb_bin.HitEndpoint(Coord(tau14) + Coord(0.10));
  check(d2 == 1 && no_fb_bin.ReturnType() == PARTICLE_TYPE_DARK_MATTER,
        "Disabled-feedback binary demotes cleanly to DM when PopIIIBlackHoles=0");

  cleanup_hierarchy(levels, entries);
}

// =========================================================================
// 6. MPI migration (C-1 regression) & HDF5 checkpoint restart (C-4 regression)
// =========================================================================
void test_mpi_migration_and_hdf5_restart() {
  TopGridData meta{};
  reset_test_environment(meta);

  // Classic POP3_STAR + NSM ONLY (INDIVIDUAL_STAR OFF) to exercise C-1!
  StarParticleCreation = (1 << POP3_STAR);
  StarParticleFeedback = (1 << POP3_STAR);
  enzo::chem::GlobalConfig().atomic_numbers = {63};  // Eu
  enzo::star::GlobalPopIIINSMParams().enabled = 1;
  enzo::star::FinalizePopIIINSMParams();
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals);

  std::vector<HierarchyEntry *> entries;
  const int ngrids = (NumberOfProcessors > 1) ? 2 : 1;
  for (int g = 0; g < ngrids; ++g) {
    HierarchyEntry *e = new HierarchyEntry{};
    if (g > 0) {
      entries[static_cast<std::size_t>(g - 1)]->NextGridThisLevel = e;
    }
    entries.push_back(e);
    int dims[MAX_DIMENSION] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                               8 + 2 * NumberOfGhostZones};
    Coord le[MAX_DIMENSION] = {(ngrids == 2 && g == 1) ? Coord(0.5) : Coord(0.0), Coord(0.0),
                               Coord(0.0)};
    Coord re[MAX_DIMENSION] = {(ngrids == 2 && g == 0) ? Coord(0.5) : Coord(1.0), Coord(1.0),
                               Coord(1.0)};
    grid *gd = new grid;
    gd->SetProcessorNumber(g % NumberOfProcessors);
    gd->SetGridID(g + 1);
    gd->PrepareGrid(3, dims, le, re, 0);
    gd->SetTime(Coord(5.0));
    gd->SetTimeStep(Real(0.01));
    e->GridData = gd;
  }

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, entries[0], 0);

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &table = enzo::particles::RankStarTable::instance();
  auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
  chem_tbl.ensure_schema();

  const int target_rank = (NumberOfProcessors > 1) ? 1 : 0;
  grid *dest_grid = entries[static_cast<std::size_t>(target_rank)]->GridData;

  // Place backing particles on destination rank so store.find_special_slot succeeds after migrate!
  const Coord pos_dst[3] = {(ngrids == 2) ? Coord(0.75) : Coord(0.25), Coord(0.5), Coord(0.5)};
  const Real z3[3] = {Real(0), Real(0), Real(0)};
  if (MyProcessorNumber == target_rank) {
    dest_grid->AllocateNewParticles(2);
    dest_grid->SetNumberOfParticles(2);
    // Particle 9001: equal-mass classic PopIII binary in kSecondaryAlive with expired attr_life
    // (birth_time=0.0, life=1.0, now=5.0 -> C-4 restart regression test!).
    const Real attr1[4] = {Real(0.0), Real(1.0), Real(0.0), Real(14.0)};
    dest_grid->SetParticleAt(0, Real(1.0), 9001, PARTICLE_TYPE_SINGLE_STAR, pos_dst, z3, attr1, 4);
    // Particle 9002: active NSBinary in inspiral.
    const Real attr2[4] = {Real(2.0), Real(10.0), Real(0.0), Real(15.0)};
    dest_grid->SetParticleAt(1, Real(0.5), 9002, PARTICLE_TYPE_NEUTRON_STAR_BINARY, pos_dst, z3,
                             attr2, 4);
  }
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(levels, 0);

  // Initially put both stars in RankStarTable & RankStarChemicalTable ONLY on Rank 0!
  // On 2 ranks, Rank 1 has headers_.empty() == true -> directly tests C-1 deadlock fix!
  table.rebuild_csr_partition(levels);
  if (MyProcessorNumber == 0) {
    Star s1;
    s1.LoadFromPODFields(entries[0]->GridData, 9001, PopIII, NO_FEEDBACK, 0, 1, pos_dst, z3, z3, z3,
                         Real(15.57), Real(28.0), Real(0), Real(0), Coord(0.0), Real(1.0), Real(0),
                         Real(0), Real(0), false, 0, nullptr, nullptr);
    s1.LoadIndividualSidecarFields(
        Real(14.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(14.0), Real(1.57), Real(0.0),
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive),
        static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS), 0U, 0U);
    table.upsert_from_star(s1, 0);
    chem_tbl.update_binary_state(
        9001, PARTICLE_TYPE_SINGLE_STAR, Real(14.0), Coord(0.0), Real(0),
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive), Real(14.0),
        Real(1.57), Real(0.0), static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS), 0U,
        0U, 1U);

    Star s2;
    s2.LoadFromPODFields(entries[0]->GridData, 9002, NSBinary, NO_FEEDBACK, 0, 1, pos_dst, z3, z3,
                         z3, Real(2.98), Real(27.0), Real(0), Real(0), Coord(2.0), Real(10.0),
                         Real(0), Real(0), Real(0), false, 0, nullptr, nullptr);
    s2.LoadIndividualSidecarFields(
        Real(15.0), Real(0), Real(0), 0, 0, 0, 0, 0, -1, 1U, 0U, Real(12.0), Real(1.65), Real(1.33),
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary),
        static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS),
        static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS), 1U);
    table.upsert_from_star(s2, 0);
    chem_tbl.update_binary_state(
        9002, PARTICLE_TYPE_NEUTRON_STAR_BINARY, Real(15.0), Coord(2.0), Real(0),
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary), Real(12.0), Real(1.65),
        Real(1.33), static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS),
        static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS), 1U, 1U);
    table.rebuild_csr_partition(levels);
  }

  std::vector<std::pair<PINT, int>> outgoing;
  if (NumberOfProcessors > 1 && MyProcessorNumber == 0) {
    outgoing.emplace_back(9001, 1);
    outgoing.emplace_back(9002, 1);
  }
  table.migrate_with_particles(levels, 0, outgoing, /*do_mpi_exchange=*/true);
  chem_tbl.migrate_with_particles(outgoing, /*do_mpi_exchange=*/true);

  if (MyProcessorNumber == target_rank) {
    check(table.find_index_by_id(9001) >= 0 && table.find_index_by_id(9002) >= 0,
          "C-1: Migrated binary & NSBinary arrived in RankStarTable on target rank");
    const auto *h1 = chem_tbl.find_header(9001);
    const auto *h2 = chem_tbl.find_header(9002);
    check(h1 != nullptr &&
              h1->binary_stage ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive) &&
              std::fabs(static_cast<double>(h1->remnant_mass1_msun) - 1.57) < 1.0e-5,
          "C-1: Migrated classic PopIII binary chemical header preserved on target rank");
    check(h2 != nullptr &&
              h2->binary_stage ==
                  static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary) &&
              std::fabs(static_cast<double>(h2->remnant_mass2_msun) - 1.33) < 1.0e-5 &&
              h2->origin_individual_star == 1U,
          "C-1: Migrated NSBinary chemical header preserved on target rank");
  }

  // HDF5 checkpoint/restart round-trip using PID-unique basename broadcast from rank 0
  int root_pid = static_cast<int>(getpid());
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_pid, 1, MPI_INT, 0, MPI_COMM_WORLD);
  }
#endif
  const std::string base = "/tmp/enzo_pop3_nsm_test_" + std::to_string(root_pid) + "_np" +
                           std::to_string(NumberOfProcessors);
  meta.Time = Coord(5.0);
  check(chem_tbl.write_hdf5(base.c_str(), meta) == SUCCESS,
        "write_hdf5 wrote binary/NSM .star_abundances cleanly");

  // Clear tables, reload from HDF5, and rebuild_from_restart at t = 5.0 > birth(0)+life(1)!
  table.clear();
  chem_tbl.clear();
  check(chem_tbl.read_hdf5_for_restart(base.c_str()) == SUCCESS,
        "read_hdf5_for_restart reloaded binary/NSM .star_abundances cleanly");
  check(table.rebuild_from_restart(levels) == SUCCESS, "rebuild_from_restart succeeded");

  if (MyProcessorNumber == target_rank) {
    // Regression C-4: classic PopIII binary in kSecondaryAlive with now > birth+life survives!
    const int i1 = table.find_index_by_id(9001);
    const int i2 = table.find_index_by_id(9002);
    check(i1 >= 0, "C-4: kSecondaryAlive classic PopIII binary with expired attr_life restored");
    check(i2 >= 0, "NSBinary restored on checkpoint restart");
    if (i1 >= 0) {
      Star r1;
      table.record_to_star(i1, r1);
      check(std::fabs(static_cast<double>(r1.GetBirthMassValue()) - 14.0) < 1.0e-5 &&
                std::fabs(static_cast<double>(r1.GetSecondaryBirthMassValue()) - 14.0) < 1.0e-5 &&
                std::fabs(static_cast<double>(r1.GetRemnantMass1Value()) - 1.57) < 1.0e-5 &&
                r1.GetBinaryStageValue() ==
                    static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive) &&
                r1.GetPrimaryRemnantKindValue() ==
                    static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS) &&
                r1.GetOriginIndividualStarValue() == 0U,
            "Restored classic PopIII binary sidecar fields match bit-for-bit");
    }
    if (i2 >= 0) {
      Star r2;
      table.record_to_star(i2, r2);
      check(r2.ReturnType() == NSBinary &&
                std::fabs(static_cast<double>(r2.GetBirthMassValue()) - 15.0) < 1.0e-5 &&
                std::fabs(static_cast<double>(r2.GetSecondaryBirthMassValue()) - 12.0) < 1.0e-5 &&
                std::fabs(static_cast<double>(r2.GetRemnantMass1Value()) - 1.65) < 1.0e-5 &&
                std::fabs(static_cast<double>(r2.GetRemnantMass2Value()) - 1.33) < 1.0e-5 &&
                r2.GetBinaryStageValue() ==
                    static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary) &&
                r2.GetPrimaryRemnantKindValue() ==
                    static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS) &&
                r2.GetSecondaryRemnantKindValue() ==
                    static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS) &&
                r2.GetOriginIndividualStarValue() == 1U,
            "Restored NSBinary sidecar fields match bit-for-bit");
    }
  }

  if (MyProcessorNumber == 0) {
    const std::string fname = base + ".star_abundances";
    std::remove(fname.c_str());
  }
  cleanup_hierarchy(levels, entries);
}

// =========================================================================
// Test 7: Code-review regressions (C-1..C-5, kick-unbound, legacy HDF5,
//         IndividualStarMaker Pop III binary formation)
// =========================================================================
grid *create_uniform_test_grid(TopGridData &meta, const enzo::init::FieldSchema &schema, int ngrid,
                               LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY],
                               std::vector<HierarchyEntry *> &entries, bool dual_energy = false) {
  meta.TopGridDims[0] = meta.TopGridDims[1] = meta.TopGridDims[2] = ngrid;
  TopGridDx[0] = TopGridDx[1] = TopGridDx[2] = Real(1.0) / static_cast<Real>(ngrid);
  HierarchyEntry *root = new HierarchyEntry{};
  entries.push_back(root);
  int dims[MAX_DIMENSION] = {ngrid + 2 * NumberOfGhostZones, ngrid + 2 * NumberOfGhostZones,
                             ngrid + 2 * NumberOfGhostZones};
  Coord le[MAX_DIMENSION] = {Coord(0.0), Coord(0.0), Coord(0.0)};
  Coord re[MAX_DIMENSION] = {Coord(1.0), Coord(1.0), Coord(1.0)};
  grid *gd = new grid;
  gd->SetProcessorNumber(0);
  gd->SetGridID(1);
  gd->PrepareGrid(3, dims, le, re, 0);
  gd->SetTime(meta.Time);
  gd->SetTimeStep(Real(0.01));
  if (MyProcessorNumber == 0) {
    gd->ApplyFieldSchema(schema);
    gd->AllocateGrids();
    const int ncells = gd->GetGridSize();
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density)), ncells, Real(1.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy)), ncells, Real(1.0));
    if (dual_energy && gd->FindBaryonFieldIndex(InternalEnergy) >= 0) {
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy)), ncells,
                  Real(1.0));
    }
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2)), ncells, Real(0.0));
    std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3)), ncells, Real(0.0));
    if (gd->FindBaryonFieldIndex(HIDensity) >= 0) {
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIDensity)), ncells, Real(0.76));
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HIIDensity)), ncells,
                  Real(tiny_number));
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIDensity)), ncells, Real(0.24));
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIDensity)), ncells,
                  Real(tiny_number));
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(HeIIIDensity)), ncells,
                  Real(tiny_number));
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(ElectronDensity)), ncells,
                  Real(tiny_number));
    }
    if (gd->FindBaryonFieldIndex(Metallicity) >= 0) {
      std::fill_n(gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity)), ncells, Real(0.0));
    }
    enzo::chem::InitializeGridChemicalTracerFields(*gd, nullptr, enzo::chem::GlobalConfig());
  }
  root->GridData = gd;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    levels[l] = nullptr;
  }
  AddLevel(levels, root, 0);
  enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  enzo::particles::HierarchyAABBIndex::instance().ensure_built(levels, 0, 0);
  return gd;
}

void test_review_regressions_and_maker() {
  // --- C-1: 32-bit safe double explosion_energy_erg = 1e50 ---
  {
    enzo::star::PopIIINSMParams p{};
    check(std::isfinite(p.explosion_energy_erg) &&
              std::fabs(p.explosion_energy_erg - 1.0e50) / 1.0e50 < 1.0e-12,
          "C-1: default PopIIINSMParams::explosion_energy_erg is finite 1e50 in 32/64-bit");
    check(enzo::star::ReadPopIIINSMParam("PopIIINSMExplosionEnergy = 2.5e50\n", p) == 1 &&
              std::fabs(p.explosion_energy_erg - 2.5e50) / 2.5e50 < 1.0e-12,
          "C-1: ReadPopIIINSMParam parses 2.5e50 double without 32-bit Real overflow");
    enzo::star::FinalizePopIIINSMParams(p);
  }

  // --- C-5: Asymmetric IndividualStarPopIII binary He I/II zeroing ---
  {
    TopGridData meta{};
    reset_test_environment(meta);
    auto &ip = enzo::star::GlobalIndividualStarParams();
    ip.pop3_radiation_model = 0;
    ip.fuv_heating = 1;
    ip.ot_radiation_mass = Real(8.0);
    PopIIIHeliumIonization = FALSE;
    RadiativeTransferHydrogenOnly = TRUE;
#ifdef TRANSFER
    RadiativeTransferUseH2Shielding = FALSE;
#endif

    Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
    GetUnits(&du, &lu, &tu, &time_u, &vu, meta.Time);

    Star s_asym;
    s_asym.SetType(IndividualStarPopIII);
    s_asym.SetID(7051);
    s_asym.SetMass(Real(26.0));
    s_asym.SetBirthMass(Real(20.0));
    s_asym.SetSecondaryBirthMass(Real(6.0));
    s_asym.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive));
    s_asym.SetOriginIndividualStar(1U);
    s_asym.SetPopIIIFlag(1U);
    s_asym.SetBirthTime(Coord(0.0));
    s_asym.SetLifetime(
        Real(enzo::star::ComputePopIIILifetimeSeconds(20.0) / static_cast<double>(time_u)));

    int nbins = 0;
    Real E[MAX_ENERGY_BINS]{};
    double Q[MAX_ENERGY_BINS]{};
    check(s_asym.ComputePhotonRates(time_u, nbins, E, Q) == SUCCESS,
          "C-5: asymmetric IndividualStarPopIII binary ComputePhotonRates succeeded");
    check(nbins == 8 && Q[0] > 0.0 && Q[7] > 0.0,
          "C-5: asymmetric binary outputs 8 bins with HI and FUV photons");
    check(Q[1] == 0.0 && Q[2] == 0.0,
          "C-5: He I / He II photon rates stay strictly 0 when helium ionization is disabled");
  }

  // --- C-2: Single classic PopIII PISN true deletion & CCSN remnant under MultiMetals == 2 ---
  {
    TopGridData meta{};
    reset_test_environment(meta);
    StarParticleCreation = (1 << POP3_STAR);
    StarParticleFeedback = (1 << POP3_STAR);
    StarParticleTrueDeletion = TRUE;
    PopIIISupernovaExplosions = TRUE;
    PopIIIBlackHoles = TRUE;
    MultiMetals = 2;

    auto &chem_cfg = enzo::chem::GlobalConfig();
    chem_cfg.follow_stellar_yields = 0;
    auto &nsm = enzo::star::GlobalPopIIINSMParams();
    nsm.enabled = 1;
    nsm.explosion_energy_erg = 1.0e50;
    enzo::star::FinalizePopIIINSMParams();

    enzo::init::FieldSchema schema;
    schema.add_hydro(3, false, false);
    schema.add_species(1);
    schema.add(Metallicity, "Metal_Density");
    enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);

    LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    std::vector<HierarchyEntry *> entries;
    grid *gd = create_uniform_test_grid(meta, schema, 12, levels, entries);
    Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
    GetUnits(&du, &lu, &tu, &time_u, &vu, meta.Time);
    const double mass_u = static_cast<double>(du) * std::pow(static_cast<double>(lu), 3.0);
    const double cell_vol = std::pow(static_cast<double>(gd->GetCellWidthSafe(0)), 3.0);
    const double msun_to_dens = SolarMass / (mass_u * cell_vol);

    if (MyProcessorNumber == 0) {
      gd->AllocateNewParticles(2);
      const FLOAT pos1[3] = {Coord(0.4), Coord(0.5), Coord(0.5)};
      const FLOAT pos2[3] = {Coord(0.6), Coord(0.5), Coord(0.5)};
      const Real vel0[3] = {Real(0.0), Real(0.0), Real(0.0)};
      const Real attr1[4] = {Real(0.0), Real(1.0), Real(0.0), Real(200.0)};
      const Real attr2[4] = {Real(0.0), Real(1.0), Real(0.0), Real(15.0)};
      gd->SetParticleAt(0, static_cast<Real>(200.0 * msun_to_dens), 7201, PARTICLE_TYPE_SINGLE_STAR,
                        pos1, vel0, attr1, 4);
      gd->SetParticleAt(1, static_cast<Real>(15.0 * msun_to_dens), 7202, PARTICLE_TYPE_SINGLE_STAR,
                        pos2, vel0, attr2, 4);
      gd->SetNumberOfParticles(2);
    }

    auto &store = enzo::particles::RankParticleStore::instance();
    store.initialize(3, NumberOfParticleAttributes);
    store.ingest_hierarchy(levels, 0);
    auto &table = enzo::particles::RankStarTable::instance();
    table.rebuild_from_restart(levels);

    meta.Time = Coord(2.0);
    gd->SetTime(meta.Time);
    for (int i = 0; i < table.num_local_stars(); ++i) {
      Star s;
      table.record_to_star(i, s);
      s.SetFeedbackFlag(meta.Time);
      table.star_to_record(s, i, /*mark_dirty=*/true);
    }
    std::vector<std::uint8_t> added_fb;
    check(StarParticleAddFeedback(&meta, levels, 0, added_fb) == SUCCESS,
          "C-2: StarParticleAddFeedback succeeded for single classic PopIII PISN + CCSN");
    check(StarParticleDeath(levels, &meta, 0, added_fb) == SUCCESS,
          "C-2: StarParticleDeath succeeded for single classic PopIII PISN + CCSN");

    if (MyProcessorNumber == 0) {
      check(table.find_index_by_id(7201) < 0 && store.find_special_slot(7201) < 0,
            "C-2: single classic PopIII 200 Msun PISN truly deleted (no 0-mass zombie)");
      const int ccsn_idx = table.find_index_by_id(7202);
      check(ccsn_idx >= 0, "C-2: single classic PopIII 15 Msun CCSN remnant retained");
      if (ccsn_idx >= 0) {
        Star rem;
        table.record_to_star(ccsn_idx, rem);
        check(rem.ReturnType() == BlackHole && rem.ReturnMass() > Real(1.0) &&
                  rem.ReturnMass() < Real(15.0),
              "C-2: single classic PopIII CCSN transitions to BlackHole with intact remnant mass");
      }
    }
    cleanup_hierarchy(levels, entries);
  }

  // --- C-3: PopIIIOutputOnFeedback fires on KILL_STAR NSBinary mergers ---
  {
    for (int mode = 0; mode < 2; ++mode) {
      TopGridData meta{};
      reset_test_environment(meta);
      const bool indiv_origin = (mode == 0);
      StarParticleCreation = indiv_origin ? (1 << INDIVIDUAL_STAR) : (1 << POP3_STAR);
      StarParticleFeedback = indiv_origin ? (1 << INDIVIDUAL_STAR) : (1 << POP3_STAR);
      PopIIIBlackHoles = FALSE;
      PopIIIOutputOnFeedback = indiv_origin ? 2 : TRUE;
      int output_now = FALSE;
      MultiMetals = 2;

      auto &chem_cfg = enzo::chem::GlobalConfig();
      chem_cfg.follow_stellar_yields = 0;
      auto &nsm = enzo::star::GlobalPopIIINSMParams();
      nsm.enabled = 1;
      nsm.explosion_energy_erg = 1.0e50;
      enzo::star::FinalizePopIIINSMParams();

      enzo::init::FieldSchema schema;
      schema.add_hydro(3, false, false);
      schema.add_species(1);
      schema.add(Metallicity, "Metal_Density");
      enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);

      LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
      std::vector<HierarchyEntry *> entries;
      grid *gd = create_uniform_test_grid(meta, schema, 12, levels, entries);
      Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
      GetUnits(&du, &lu, &tu, &time_u, &vu, meta.Time);
      const double mass_u = static_cast<double>(du) * std::pow(static_cast<double>(lu), 3.0);
      const double cell_vol = std::pow(static_cast<double>(gd->GetCellWidthSafe(0)), 3.0);
      const double msun_to_dens = SolarMass / (mass_u * cell_vol);

      auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
      if (MyProcessorNumber == 0) {
        gd->AllocateNewParticles(1);
        const FLOAT pos0[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
        const Real vel0[3] = {Real(0.0), Real(0.0), Real(0.0)};
        const Real attr0[4] = {Real(0.0), Real(1.0), Real(0.0), Real(15.0)};
        gd->SetParticleAt(0, static_cast<Real>(3.0 * msun_to_dens), 7301 + mode,
                          PARTICLE_TYPE_NEUTRON_STAR_BINARY, pos0, vel0, attr0, 4);
        gd->SetNumberOfParticles(1);
        enzo::particles::StarChemicalEntryHeaderPOD hdr{};
        hdr.id = 7301 + mode;
        hdr.birth_time = Coord(0.0);
        hdr.birth_mass_msun = Real(15.0);
        hdr.secondary_birth_mass_msun = Real(12.0);
        hdr.remnant_mass1_msun = Real(1.6);
        hdr.remnant_mass2_msun = Real(1.4);
        hdr.particle_type = PARTICLE_TYPE_NEUTRON_STAR_BINARY;
        hdr.binary_stage = static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kNSBinary);
        hdr.primary_remnant_kind = static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS);
        hdr.secondary_remnant_kind = static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS);
        hdr.origin_individual_star = indiv_origin ? 1U : 0U;
        hdr.pop3_flag = 1U;
        chem_tbl.upsert_entry(hdr, nullptr, 0);
      }
      auto &store = enzo::particles::RankParticleStore::instance();
      store.initialize(3, NumberOfParticleAttributes);
      store.ingest_hierarchy(levels, 0);
      auto &table = enzo::particles::RankStarTable::instance();
      table.rebuild_from_restart(levels);

      meta.Time = Coord(2.0);
      gd->SetTime(meta.Time);
      for (int i = 0; i < table.num_local_stars(); ++i) {
        Star s;
        table.record_to_star(i, s);
        s.SetFeedbackFlag(meta.Time);
        table.star_to_record(s, i, /*mark_dirty=*/true);
      }
      std::vector<std::uint8_t> added_fb;
      check(StarParticleAddFeedback(&meta, levels, 0, added_fb) == SUCCESS,
            "C-3: NSBinary merger feedback succeeded");
      check(StarParticleDeath(levels, &meta, 0, added_fb, &output_now) == SUCCESS,
            "C-3: NSBinary KILL_STAR demotion succeeded");
      output_now = CommunicationMaxValue(output_now);
      check(output_now == TRUE,
            "C-3: PopIIIOutputOnFeedback fires OutputNow on KILL_STAR NSBinary merger");
      cleanup_hierarchy(levels, entries);
    }
  }

  // --- C-4: Unborn classic -PopIII binary restart preserves FinalMass & LifeTime ---
  {
    for (int use_imf = 0; use_imf <= 1; ++use_imf) {
      TopGridData meta{};
      reset_test_environment(meta);
      StarParticleCreation = (1 << POP3_STAR);
      StarParticleFeedback = (1 << POP3_STAR);
      PopIIIInitialMassFunction = use_imf;
      PopIIIStarMass = Real(15.0);
      PopIIILowerMassCutoff = Real(1.0);
      PopIIIUpperMassCutoff = Real(100.0);
      PopIIIMetalCriticalFraction = Real(1.0e-4);
      MultiMetals = 2;

      auto &chem_cfg = enzo::chem::GlobalConfig();
      chem_cfg.follow_stellar_yields = 0;
      auto &nsm = enzo::star::GlobalPopIIINSMParams();
      nsm.enabled = 1;
      nsm.binary_fraction = Real(1.0);
      nsm.mass_ratio_min = Real(0.5);
      nsm.mass_ratio_slope = Real(0.0);
      nsm.rng_seed = 4242;
      enzo::star::FinalizePopIIINSMParams();

      enzo::init::FieldSchema schema;
      schema.add_hydro(3, false, false);
      schema.add_species(1);
      schema.add(Metallicity, "Metal_Density");
      enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals);

      LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
      std::vector<HierarchyEntry *> entries;
      grid *gd = create_uniform_test_grid(meta, schema, 12, levels, entries);
      Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
      GetUnits(&du, &lu, &tu, &time_u, &vu, meta.Time);
      const double mass_u = static_cast<double>(du) * std::pow(static_cast<double>(lu), 3.0);
      const double cell_vol = std::pow(static_cast<double>(gd->GetCellWidthSafe(0)), 3.0);
      const double msun_to_dens = SolarMass / (mass_u * cell_vol);

      const Real m1_init = Real(16.0);
      const Real m2_init = Real(12.0);
      const Real life_init =
          Real(enzo::star::ComputePopIIILifetimeSeconds(16.0) / static_cast<double>(time_u));
      auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
      if (MyProcessorNumber == 0) {
        gd->AllocateNewParticles(1);
        const FLOAT pos0[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
        const Real vel0[3] = {Real(0.0), Real(0.0), Real(0.0)};
        const Real attr0[4] = {Real(0.0), life_init, Real(0.0), m1_init};
        // Seed protostar mass = 1 Msun < FinalMass = 28 Msun (unborn -PopIII)
        gd->SetParticleAt(0, static_cast<Real>(1.0 * msun_to_dens), 7401 + use_imf,
                          -PARTICLE_TYPE_SINGLE_STAR, pos0, vel0, attr0, 4);
        gd->SetNumberOfParticles(1);
        enzo::particles::StarChemicalEntryHeaderPOD hdr{};
        hdr.id = 7401 + use_imf;
        hdr.birth_time = Coord(0.0);
        hdr.birth_mass_msun = m1_init;
        hdr.secondary_birth_mass_msun = m2_init;
        hdr.particle_type = -PARTICLE_TYPE_SINGLE_STAR;
        hdr.binary_stage = static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive);
        hdr.origin_individual_star = 0U;
        hdr.pop3_flag = 1U;
        chem_tbl.upsert_entry(hdr, nullptr, 0);
      }

      auto &store = enzo::particles::RankParticleStore::instance();
      store.initialize(3, NumberOfParticleAttributes);
      store.ingest_hierarchy(levels, 0);
      auto &table = enzo::particles::RankStarTable::instance();
      table.rebuild_from_restart(levels);

      if (MyProcessorNumber == 0) {
        table.enroll_grid_new_stars(gd, 0);
      }
      check(StarParticleMergeNew(levels) == SUCCESS,
            "C-4: StarParticleMergeNew succeeded after unborn -PopIII restart");

      if (MyProcessorNumber == 0) {
        const int idx = table.find_index_by_id(7401 + use_imf);
        check(idx >= 0, "C-4: unborn -PopIII binary present after restart");
        if (idx >= 0) {
          Star s;
          table.record_to_star(idx, s);
          check(std::fabs(static_cast<double>(s.ReturnFinalMass()) - 28.0) < 1.0e-5,
                "C-4: unborn -PopIII binary preserves FinalMass = M1 + M2 on restart");
          check(
              std::fabs(static_cast<double>(s.ReturnLifetime()) - static_cast<double>(life_init)) /
                      std::max(1.0e-30, static_cast<double>(life_init)) <
                  1.0e-5,
              "C-4: unborn -PopIII binary preserves primary LifeTime on restart");
        }
      }
      cleanup_hierarchy(levels, entries);
    }
  }

  // --- Kick-unbound survival (binary_survival_fraction = 0) ---
  {
    TopGridData meta{};
    reset_test_environment(meta);
    auto &nsm = enzo::star::GlobalPopIIINSMParams();
    nsm.enabled = 1;
    nsm.binary_survival_fraction = Real(0.0);
    enzo::star::FinalizePopIIINSMParams();

    Star s_kick;
    s_kick.SetType(IndividualStarPopIII);
    s_kick.SetID(7501);
    s_kick.SetMass(Real(2.9));
    s_kick.SetBirthMass(Real(15.0));
    s_kick.SetSecondaryBirthMass(Real(12.0));
    s_kick.SetRemnantMass1(Real(1.6));
    s_kick.SetRemnantMass2(Real(1.3));
    s_kick.SetBinaryStage(
        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kSecondaryAlive));
    s_kick.SetPrimaryRemnantKind(static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS));
    s_kick.SetSecondaryRemnantKind(static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNS));
    s_kick.SetOriginIndividualStar(1U);
    s_kick.SetPopIIIFlag(1U);
    s_kick.SetBirthTime(Coord(0.0));
    s_kick.SetLifetime(Real(1.0));
    s_kick.SetFeedbackFlag(INDIVIDUAL_STAR_SN_COMPLETE);

    const int death = s_kick.HitEndpoint(Coord(2.0));
    check(death == 1 && s_kick.ReturnType() == IndividualStarRemnant,
          "Kick-unbound NS+NS binary with survival_fraction=0 demotes to IndividualStarRemnant");
  }

  // --- Legacy .star_abundances HDF5 read (missing 7 binary datasets) ---
  {
    TopGridData meta{};
    reset_test_environment(meta);
    auto &chem_cfg = enzo::chem::GlobalConfig();
    chem_cfg.atomic_numbers = {6, 8, 26};
    chem_cfg.follow_stellar_yields = 1;
    MultiMetals = 2;

    enzo::init::FieldSchema schema;
    schema.add_hydro(3, false, false);
    LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    std::vector<HierarchyEntry *> entries;
    grid *gd = create_uniform_test_grid(meta, schema, 8, levels, entries);

    auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
    chem_tbl.ensure_schema();
    if (MyProcessorNumber == 0) {
      gd->AllocateNewParticles(1);
      const FLOAT pos0[3] = {Coord(0.5), Coord(0.5), Coord(0.5)};
      const Real vel0[3] = {Real(0.0), Real(0.0), Real(0.0)};
      const Real attr0[4] = {Real(0.5), Real(1.0), Real(0.0), Real(15.0)};
      gd->SetParticleAt(0, Real(1.0), 7601, PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII, pos0, vel0, attr0,
                        4);
      gd->SetNumberOfParticles(1);

      enzo::particles::StarChemicalEntryHeaderPOD hdr{};
      hdr.id = 7601;
      hdr.birth_time = Coord(0.5);
      hdr.birth_mass_msun = Real(15.0);
      hdr.metallicity = Real(0.0);
      hdr.particle_type = PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII;
      hdr.pop3_flag = 1U;
      hdr.secondary_birth_mass_msun = Real(12.0);
      hdr.binary_stage = static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive);
      chem_tbl.upsert_entry(hdr, nullptr, 0);
    }
    auto &store = enzo::particles::RankParticleStore::instance();
    store.initialize(3, NumberOfParticleAttributes);
    store.ingest_hierarchy(levels, 0);

    int root_pid = static_cast<int>(getpid());
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Bcast(&root_pid, 1, MPI_INT, 0, MPI_COMM_WORLD);
    }
#endif
    const std::string base = "/tmp/enzo_pop3_nsm_legacy_" + std::to_string(root_pid) + "_np" +
                             std::to_string(NumberOfProcessors);
    meta.Time = Coord(1.0);
    check(chem_tbl.write_hdf5(base.c_str(), meta) == SUCCESS,
          "Legacy compat test: wrote .star_abundances");

    // Strip the 7 binary datasets on Rank 0 to synthesize a pre-NSM checkpoint file
    if (MyProcessorNumber == 0) {
      const std::string fname = base + ".star_abundances";
      const hid_t fid = H5Fopen(fname.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
      check(fid >= 0, "Legacy compat test: reopened HDF5 file");
      if (fid >= 0) {
        const char *bin_dsets[7] = {"secondary_birth_mass_msun", "remnant_mass1_msun",
                                    "remnant_mass2_msun",        "binary_stage",
                                    "primary_remnant_kind",      "secondary_remnant_kind",
                                    "origin_individual_star"};
        for (const char *ds : bin_dsets) {
          check(H5Ldelete(fid, ds, H5P_DEFAULT) >= 0, "Legacy compat test: unlinked binary dset");
        }
        H5Fclose(fid);
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Barrier(MPI_COMM_WORLD);
    }
#endif

    chem_tbl.clear();
    check(chem_tbl.read_hdf5_for_restart(base.c_str()) == SUCCESS,
          "Legacy compat test: read_hdf5_for_restart succeeds without binary datasets");
    if (MyProcessorNumber == 0) {
      const auto *h = chem_tbl.find_header(7601);
      check(h != nullptr && h->binary_stage == 0U && h->secondary_birth_mass_msun == Real(0.0) &&
                h->remnant_mass1_msun == Real(0.0) && h->remnant_mass2_msun == Real(0.0) &&
                h->primary_remnant_kind == 0U && h->secondary_remnant_kind == 0U &&
                h->origin_individual_star == 0U,
            "Legacy compat test: missing binary datasets default cleanly to 0");
      const std::string fname = base + ".star_abundances";
      std::remove(fname.c_str());
    }
    cleanup_hierarchy(levels, entries);
  }

  // --- IndividualStarMaker Pop III binary formation & M1+M2 gas conservation ---
  {
    TopGridData meta{};
    reset_test_environment(meta);
    GlobalDensityUnits = 1.6726219e-21;
    GlobalLengthUnits = 20.0 * pc_cm;
    GlobalTimeUnits = Myr_s;
    GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
    HydroMethod = PPM_DirectEuler;
    DualEnergyFormalism = 1;
    MultiSpecies = 0;
    MultiMetals = 2;
    StarParticleCreation = (1 << INDIVIDUAL_STAR);
    StarParticleFeedback = (1 << INDIVIDUAL_STAR);
    StarMakerOverDensityThreshold = Real(100.0);
    StarMakerMassEfficiency = Real(1.0);
    StarMakerUseJeansMass = FALSE;
    PopIIIMetalCriticalFraction = Real(1.0e-4);
    PopIIIInitialMassFunction = FALSE;
    PopIIIStarMass = Real(20.0);
    PopIIILowerMassCutoff = Real(1.0);

    auto &chem_cfg = enzo::chem::GlobalConfig();
    chem_cfg.atomic_numbers = {6, 8, 26, 63};
    chem_cfg.follow_stellar_yields = 1;
    chem_cfg.pop3_formation = 1;
    chem_cfg.pop3_separate_yields = 1;

    auto &ip = enzo::star::GlobalIndividualStarParams();
    ip.reset_defaults();
    ip.imf_lower_mass_cutoff = Real(0.2);
    ip.imf_upper_mass_cutoff = Real(40.0);
    ip.imf_mass_floor = Real(2.0);
    ip.sf_gas_mass_threshold = Real(80.0);
    ip.imf_seed = 424242;
    ip.check_velocity_div = 1;

    auto &nsm = enzo::star::GlobalPopIIINSMParams();
    nsm.enabled = 1;
    nsm.binary_fraction = Real(1.0);
    nsm.mass_ratio_min = Real(0.5);
    nsm.mass_ratio_slope = Real(0.0);
    nsm.rng_seed = 7777;
    enzo::star::FinalizePopIIINSMParams();
    check(enzo::star::EnsureIndividualStarTablesInitialized(false) == SUCCESS,
          "Maker binary test: individual star tables loaded");

    enzo::init::FieldSchema schema;
    schema.add_hydro(3, true, true);
    schema.add_metals(true);
    enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, chem_cfg);

    LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    std::vector<HierarchyEntry *> entries;
    grid *gd = create_uniform_test_grid(meta, schema, 12, levels, entries, /*dual_energy=*/true);

    Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
    GetUnits(&du, &lu, &tu, &time_u, &vu, meta.Time);
    const double mass_u = static_cast<double>(du) * std::pow(static_cast<double>(lu), 3.0);
    const double cell_vol = std::pow(static_cast<double>(gd->GetCellWidthSafe(0)), 3.0);
    const double code_dens_to_msun = (cell_vol * mass_u) / SolarMass;

    if (MyProcessorNumber == 0) {
      const int nx = gd->GetGridDimension(0);
      const int ny = gd->GetGridDimension(1);
      const int nz = gd->GetGridDimension(2);
      const int sz = nx * ny * nz;
      Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
      Real *ge = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
      Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
      Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
      Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
      Real *met = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Metallicity));
      std::vector<Real> temp(static_cast<std::size_t>(sz), Real(50.0));
      std::vector<Real> dm(static_cast<std::size_t>(sz), Real(0.0));

      double gas_before_msun = 0.0;
      for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            const int idx = (k * ny + j) * nx + i;
            const bool in_core = (i >= 7 && i <= 9 && j >= 7 && j <= 9 && k >= 7 && k <= 9);
            const Real d_val = in_core ? Real(10.0) : Real(0.01);
            rho[idx] = d_val;
            vx[idx] = static_cast<Real>(-0.05 * (i - 8));
            vy[idx] = static_cast<Real>(-0.05 * (j - 8));
            vz[idx] = static_cast<Real>(-0.05 * (k - 8));
            ge[idx] = Real(0.1);
            te[idx] =
                ge[idx] + Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx] + vz[idx] * vz[idx]);
            met[idx] = Real(0.0);
            if (in_core) {
              temp[static_cast<std::size_t>(idx)] = Real(20.0);
            }
            if (i >= gd->GetGridStartIndex(0) && i <= gd->GetGridEndIndex(0) &&
                j >= gd->GetGridStartIndex(1) && j <= gd->GetGridEndIndex(1) &&
                k >= gd->GetGridStartIndex(2) && k <= gd->GetGridEndIndex(2)) {
              gas_before_msun += static_cast<double>(d_val) * code_dens_to_msun;
            }
          }
        }
      }

      grid tg;
      tg.AllocateNewParticles(64);
      int n_created = 0;
      check(enzo::star::RunIndividualStarMakerOnGrid(
                *gd, dm.data(), temp.data(), Real(0.5), 64, n_created, tg,
                /*color_fields_are_fractions=*/false) == SUCCESS,
            "Maker binary test: RunIndividualStarMakerOnGrid succeeded");
      check(n_created >= 1, "Maker binary test: formed at least one Pop III binary particle");

      gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
      double gas_after_msun = 0.0;
      for (int k = gd->GetGridStartIndex(2); k <= gd->GetGridEndIndex(2); ++k) {
        for (int j = gd->GetGridStartIndex(1); j <= gd->GetGridEndIndex(1); ++j) {
          for (int i = gd->GetGridStartIndex(0); i <= gd->GetGridEndIndex(0); ++i) {
            const int idx = (k * ny + j) * nx + i;
            gas_after_msun += static_cast<double>(rho[idx]) * code_dens_to_msun;
          }
        }
      }

      auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
      const Real *tg_mass = tg.GetParticleMassHost();
      double star_mass_sum_msun = 0.0;
      int n_pop3_binaries = 0;
      for (int p = 0; p < n_created; ++p) {
        const PINT pid = static_cast<PINT>(7700 + p);
        check(chem_tbl.claim_next_pending_grid_birth(gd, pid),
              "Maker binary test: claimed staged chemical birth record");
        const double pm_msun = static_cast<double>(tg_mass[p]) * code_dens_to_msun;
        star_mass_sum_msun += pm_msun;
        if (tg.GetParticleTypeAt(p) == -PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII) {
          const auto *hdr = chem_tbl.find_header(pid);
          check(hdr != nullptr &&
                    hdr->binary_stage ==
                        static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive) &&
                    hdr->secondary_birth_mass_msun > Real(0.0) &&
                    hdr->secondary_birth_mass_msun <= hdr->birth_mass_msun,
                "Maker binary test: Pop III star carries staged kBothAlive M1 >= M2 > 0");
          if (hdr != nullptr) {
            const double sum_m12 = static_cast<double>(hdr->birth_mass_msun) +
                                   static_cast<double>(hdr->secondary_birth_mass_msun);
            check(std::fabs(pm_msun - sum_m12) / sum_m12 < kRelTol,
                  "Maker binary test: particle mass equals M1 + M2");
            ++n_pop3_binaries;
          }
        }
      }
      check(n_pop3_binaries >= 1, "Maker binary test: verified Pop III binary formation");
      check(std::fabs((gas_before_msun - gas_after_msun) - star_mass_sum_msun) /
                    std::max(1.0, star_mass_sum_msun) <
                ((sizeof(Real) == 4) ? 1.0e-4 : 1.0e-10),
            "Maker binary test: exact M1+M2 gas-to-star mass conservation");
    }
    cleanup_hierarchy(levels, entries);
  }
}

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

  enzo::target::initialize_device_runtime(MyProcessorNumber);

  test_binary_sampling_and_dtd();
  test_rprocess_abundance_pattern();
  test_binary_radiation_rates();
  test_individual_pop3_binary_lifecycle_and_conservation();
  test_classic_pop3_binary_lifecycle();
  test_mpi_migration_and_hdf5_restart();
  test_review_regressions_and_maker();

  enzo::device_pool::shutdown();

  int total_failures = g_failures;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&g_failures, &total_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
  MPI_Finalize();
#endif

  if (MyProcessorNumber == 0) {
    if (total_failures == 0) {
      std::printf("test_pop3_nsm PASSED (%d MPI rank%s)\n", static_cast<int>(NumberOfProcessors),
                  NumberOfProcessors == 1 ? "" : "s");
    } else {
      std::fprintf(stderr, "test_pop3_nsm FAILED with %d failure(s)\n", total_failures);
    }
  }
  return (total_failures == 0) ? 0 : 1;
}
