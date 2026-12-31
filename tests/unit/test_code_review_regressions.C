/***********************************************************************
/
/  UNIT TEST: CODE REVIEW REGRESSIONS (PHASE 1)
/
/  PURPOSE:
/    Regression tests covering critical fixes from the whole-codebase
/    review:
/      - C1/C2: MHD compose_total_energy / extract_internal_energy parity
/               and grid::RestoreMHDTotalEnergyAfterCooling (vx == 0)
/      - C3:    3D right-face reflecting BC mirror symmetry on dim=0,1,2
/      - C5:    5D Cloudy non-uniform axis-4 bisection interpolation
/      - C7/26: CosmologyTable bin-0 log10 monotonicity & concurrent lookup
/      - C24:   EnzoDevicePool concurrent host slab alloc/pin/free safety
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unistd.h>
#include <sys/stat.h>

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoHydroConfig.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "CosmologySimulationHelpers.h"
#include "EnzoDeviceStaging.h"
#include "EvolveLevelHelpers.h"
#include "RadiativeTransferRayTables.h"
#include "lb/EnzoLBTimer.h"
#include "EnzoCFLHost.h"
#include "FastSiblingLocator.h"
#include "EnzoCICPrimitives.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTestHelpers.h"
#include "FOF_allvars.h"
#include "FOF_forcetree.h"
#include "FOF_proto.h"
#include "RadiationSource.h"
#include "Star.h"
#include "cooling/RateCoolKernels.h"
#include "CloudyInterpTestRef.h"
#include "rk/RkKernels.h"
#include "ppm/PpmKernels.h"
#include "star/StarFeedbackKernels.h"
#include "EnzoMpiTags.h"
#ifdef TRANSFER
#include "rt/EnzoLWPhysics.h"
#endif

int InitializeHM12Photorates();
#ifdef TRANSFER
int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime = TRUE);
int FindSuperSourceByPosition(FLOAT *pos, SuperSourceEntry **result, int DEBUG);
int FindSuperSourceByPosition(const FLOAT SourcePosition[MAX_DIMENSION], FLOAT Radius,
                              std::int32_t &OutLeafID);
#endif
extern "C" void FORTRAN_NAME(prolong_tsc)(Real *source, Real *dest, int *ndim, int *sdim1,
                                          int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                          int *ddim3, int *start1, int *start2, int *start3,
                                          int *refine1, int *refine2, int *refine3);
extern "C" void FORTRAN_NAME(smooth)(Real *source1, Real *source2, Real *source3, int *ndim,
                                     int *sdim1, int *sdim2, int *sdim3, int *nsmooth);
extern "C" int FORTRAN_NAME(power_of_2)(int *in);

int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);

int SetDefaultGlobalValues(TopGridData &MetaData);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
Real GetStellarRadius(Real cmass, Real accrate);
field_type get_field_id(const char *field_name);
int WriteDataCubes(HierarchyEntry *Grid, int TGdims[], char *base_name, int &GridID,
                   FLOAT WriteTime);

extern "C" void FORTRAN_NAME(cool1d_multi)(
    Real *d, Real *e, Real *ge, Real *u, Real *v, Real *w, Real *de, Real *HI, Real *HII, Real *HeI,
    Real *HeII, Real *HeIII, int *in, int *jn, int *kn, int *nratec, int *idual,
    hydro_method *imethod, int *iexpand, int *ispecies, int *imetal, int *imcool, int *idust,
    int *idim, int *is, int *ie, int *j, int *k, int *ih2co, int *ipiht, int *iter, int *igammah,
    Real *aye, Real *redshift, Real *temstart, Real *temend, Real *z_solar, Real *utem, Real *uxyz,
    Real *uaye, Real *urho, Real *utim, Real *eta1, Real *eta2, Real *gamma, Real *ceHIa,
    Real *ceHeIa, Real *ceHeIIa, Real *ciHIa, Real *ciHeIa, Real *ciHeISa, Real *ciHeIIa,
    Real *reHIIa, Real *reHeII1a, Real *reHeII2a, Real *reHeIIIa, Real *brema, Real *compa,
    Real *gammaha, Real *comp_xraya, Real *comp_temp, Real *piHI, Real *piHeI, Real *piHeII,
    Real *comp1, Real *comp2, Real *HM, Real *H2I, Real *H2II, Real *DI, Real *DII, Real *HDI,
    Real *metal, Real *hyd01ka, Real *h2k01a, Real *vibha, Real *rotha, Real *rotla, Real *hyd01k,
    Real *h2k01, Real *vibh, Real *roth, Real *rotl, Real *gpldla, Real *gphdla, Real *gpldl,
    Real *gphdl, Real *hdltea, Real *hdlowa, Real *hdlte, Real *hdlow, Real *gaHIa, Real *gaH2a,
    Real *gaHea, Real *gaHpa, Real *gaela, Real *gasgra, Real *metala, int *n_xe, Real *xe_start,
    Real *xe_end, double *ceHI, double *ceHeI, double *ceHeII, double *ciHI, double *ciHeI,
    double *ciHeIS, double *ciHeII, double *reHII, double *reHeII1, double *reHeII2,
    double *reHeIII, double *brem, int *indixe, Real *t1, Real *t2, Real *logtem, Real *tdef,
    double *edot, Real *tgas, Real *tgasold, Real *p2d, Real *tdust, Real *metallicity, Real *rhoH,
    Real *inutot, int *iradtype, int *nfreq, int *imetalregen, int *iradshield, Real *avgsighp,
    Real *avgsighep, Real *avgsighe2p, int *iradtrans, Real *photogamma, int *ih2optical,
    int *iciecool, Real *ciecoa, double *cieco, int *icmbTfloor, int *iClHeat, Real *clEleFra,
    int *clGridRank, int *clGridDim, Real *clPar1, Real *clPar2, Real *clPar3, Real *clPar4,
    Real *clPar5, int *clDataSize, Real *clCooling, Real *clHeating, void *itmask);
int InitializeCosmologyTable();
int CosmologyTableComputeTimeFromRedshift(FLOAT z, FLOAT *time);
int CosmologyTableComputeExpansionFactor(FLOAT time, FLOAT *a);

void my_exit(int status) {
  std::exit(static_cast<int>(status));
}

namespace {

void test_c1_c2_mhd_eos_parity() {
  /* C1: Verify RestoreMHDTotalEnergyAfterCooling does not rotate (rho, vx, vy, vz).
     Choosing vx = 0.0 triggers division-by-zero / Inf under the old rotated call. */
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  HydroMethod = MHD_RK;
  DualEnergyFormalism = 1;
  HydroMethod = MHD_RK;
  Gamma = Real(5.0) / Real(3.0);

  grid g;
  int dims[MAX_DIMENSION] = {4, 4, 4};
  FLOAT left[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  FLOAT right[MAX_DIMENSION] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(0);

  int init_types[9] = {Density,   TotalEnergy, InternalEnergy, Velocity1, Velocity2,
                       Velocity3, Bfield1,     Bfield2,        Bfield3};
  ENZO_TEST_REQUIRE(g.AddFields(init_types, 9) == SUCCESS);

  const int size = dims[0] * dims[1] * dims[2];
  const int stride = g.GetBaryonFieldStride();
  Real *slab = g.GetBaryonSlabHost();
  ENZO_TEST_REQUIRE(slab != nullptr);
  const Real rho = Real(2.5);
  const Real ge = Real(3.0);
  const Real vx = Real(0.0);
  const Real vy = Real(1.5);
  const Real vz = Real(-0.5);
  const Real bx = Real(1.0);
  const Real by = Real(2.0);
  const Real bz = Real(-1.0);

  for (int n = 0; n < size; ++n) {
    slab[0 * stride + n] = rho;
    slab[1 * stride + n] = Real(0.0);
    slab[2 * stride + n] = ge;
    slab[3 * stride + n] = vx;
    slab[4 * stride + n] = vy;
    slab[5 * stride + n] = vz;
    slab[6 * stride + n] = bx;
    slab[7 * stride + n] = by;
    slab[8 * stride + n] = bz;
  }

  enzo::ctx::HydroFieldIndices h{};
  h.Dens = 0;
  h.TE = 1;
  h.GE = 2;
  h.Vel1 = 3;
  h.Vel2 = 4;
  h.Vel3 = 5;
  enzo::ctx::MHDFieldIndices m{};
  m.B1 = 6;
  m.B2 = 7;
  m.B3 = 8;
  m.active = true;

  g.RestoreMHDTotalEnergyAfterCooling(size, h, m, nullptr);

  const Real expected_te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz) +
                           Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
  for (int n = 0; n < size; ++n) {
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(slab[1 * stride + n])));
    ENZO_TEST_NEAR(slab[1 * stride + n], expected_te, Real(16.0));
  }

  /* C2: extract_internal_energy with dual_energy=false, is_mhd=true, is_zeus=false */
  const Real extracted = enzo::eos::extract_internal_energy(expected_te, Real(0.0), rho, vx, vy, vz,
                                                            bx, by, bz, false, true, false);
  ENZO_TEST_NEAR(extracted, ge, Real(16.0));
  std::printf("  [PASS] C1/C2 MHD EOS compose/extract parity\n");
}

void test_c3_reflecting_bc_symmetry() {
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  NumberOfGhostZones = 3;
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);

  grid g;
  int dims[MAX_DIMENSION] = {10, 10, 10};  // active [3..6], 3 ghosts per side
  FLOAT left[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  FLOAT right[MAX_DIMENSION] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(0);

  int init_types[4] = {Density, Velocity1, Velocity2, Velocity3};
  ENZO_TEST_REQUIRE(g.AddFields(init_types, 4) == SUCCESS);

  const int stride = g.GetBaryonFieldStride();
  Real *slab = g.GetBaryonSlabHost();
  ENZO_TEST_REQUIRE(slab != nullptr);
  const int d0 = dims[0], d1 = dims[1], d2 = dims[2];
  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const int idx = i + (j + k * d1) * d0;
        const Real base = Real(100 * k + 10 * j + i + 1);
        slab[0 * stride + idx] = base;
        slab[1 * stride + idx] = base + Real(0.1);
        slab[2 * stride + idx] = base + Real(0.2);
        slab[3 * stride + idx] = base + Real(0.3);
      }
    }
  }

  boundary_type lbc[MAX_DIMENSION] = {reflecting, reflecting, reflecting};
  boundary_type rbc[MAX_DIMENSION] = {reflecting, reflecting, reflecting};
  ENZO_TEST_REQUIRE(g.CheckForExternalReflections(lbc, rbc) == SUCCESS);
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  slab = g.GetBaryonSlabHost();

  /* Right face mirrors: ghost (e+1, e+2, e+3) must mirror interior (e, e-1, e-2). */
  const int e0 = 6, e1 = 6, e2 = 6;
  const int ic = 4, jc = 4, kc = 4;
  for (int off = 0; off < 3; ++off) {
    /* dim = 0 */
    const int gx = (e0 + 1 + off) + (jc + kc * d1) * d0;
    const int ix = (e0 - off) + (jc + kc * d1) * d0;
    ENZO_TEST_NEAR(slab[0 * stride + gx], slab[0 * stride + ix], Real(8.0));
    ENZO_TEST_NEAR(slab[1 * stride + gx], -slab[1 * stride + ix], Real(8.0));

    /* dim = 1 (previously off by 2 cells!) */
    const int gy = ic + ((e1 + 1 + off) + kc * d1) * d0;
    const int iy = ic + ((e1 - off) + kc * d1) * d0;
    ENZO_TEST_NEAR(slab[0 * stride + gy], slab[0 * stride + iy], Real(8.0));
    ENZO_TEST_NEAR(slab[2 * stride + gy], -slab[2 * stride + iy], Real(8.0));

    /* dim = 2 (previously off by 2 cells!) */
    const int gz = ic + (jc + (e2 + 1 + off) * d1) * d0;
    const int iz = ic + (jc + (e2 - off) * d1) * d0;
    ENZO_TEST_NEAR(slab[0 * stride + gz], slab[0 * stride + iz], Real(8.0));
    ENZO_TEST_NEAR(slab[3 * stride + gz], -slab[3 * stride + iz], Real(8.0));
  }
  std::printf("  [PASS] C3 3D right-face reflecting BC symmetry (dim=0,1,2)\n");
}

void test_c5_cloudy_5d_axis4_bisection() {
  /* Build a 5D table with non-uniform axis 3 (1-based axis 4: redshift) */
  const Real p0[2] = {Real(0.0), Real(1.0)};
  const Real p1[2] = {Real(0.0), Real(1.0)};
  const Real p2[2] = {Real(0.0), Real(1.0)};
  const Real p3[5] = {Real(0.0), Real(0.1), Real(0.5), Real(2.0), Real(10.0)};
  const Real p4[2] = {Real(0.0), Real(1.0)};

  /* Linear function f = 1 + 2*x0 + 3*x1 + 5*x2 + 7*x3 + 11*x4 */
  std::vector<Real> data(2 * 2 * 2 * 5 * 2, Real(0.0));
  std::size_t idx = 0;
  for (int i0 = 0; i0 < 2; ++i0)
    for (int i1 = 0; i1 < 2; ++i1)
      for (int i2 = 0; i2 < 2; ++i2)
        for (int i3 = 0; i3 < 5; ++i3)
          for (int i4 = 0; i4 < 2; ++i4) {
            data[idx++] = Real(1.0) + Real(2.0) * p0[i0] + Real(3.0) * p1[i1] + Real(5.0) * p2[i2] +
                          Real(7.0) * p3[i3] + Real(11.0) * p4[i4];
          }

  enzo::cooling::RateCoolTableView tv{};
  tv.cl_rank = 5;
  tv.cl_par[0] = p0;
  tv.cl_par[1] = p1;
  tv.cl_par[2] = p2;
  tv.cl_par[3] = p3;
  tv.cl_par[4] = p4;
  tv.cl_dim[0] = 2;
  tv.cl_dim[1] = 2;
  tv.cl_dim[2] = 2;
  tv.cl_dim[3] = 5;
  tv.cl_dim[4] = 2;
  tv.cl_dpar[0] = Real(1.0);
  tv.cl_dpar[1] = Real(1.0);
  tv.cl_dpar[2] = Real(1.0);
  tv.cl_dpar[3] = Real(0.1);  // non-uniform spacing!
  tv.cl_dpar[4] = Real(1.0);

  const Real test_x3[3] = {Real(0.05), Real(1.25), Real(6.0)};
  for (Real x3 : test_x3) {
    const Real x0 = Real(0.25), x1 = Real(0.5), x2 = Real(0.75), x4 = Real(0.4);
    const Real expected = Real(1.0) + Real(2.0) * x0 + Real(3.0) * x1 + Real(5.0) * x2 +
                          Real(7.0) * x3 + Real(11.0) * x4;
    const Real actual = enzo::cooling::rc_cloudy_interp_nd(tv, data.data(), x0, x1, x2, x3, x4);
    ENZO_TEST_NEAR(actual, expected, Real(32.0));
  }
  std::printf("  [PASS] C5 5D Cloudy non-uniform axis-4 bisection\n");
}

void test_c7_c26_cosmology_table() {
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  ComovingCoordinates = 1;
  OmegaMatterNow = 0.3;
  OmegaLambdaNow = 0.7;
  OmegaRadiationNow = 0.0;
  CosmologyTableNumberOfBins = 200;
  CosmologyTableLogaInitial = -3.0;
  CosmologyTableLogaFinal = 0.0;
  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;

  ENZO_TEST_REQUIRE(InitializeCosmologyTable() == SUCCESS);
  /* C7: Bin 0 must be in log10(t) and strictly less than bin 1 */
  ENZO_TEST_REQUIRE(CosmologyTableLogt[0] < CosmologyTableLogt[1]);
  for (int i = 1; i < CosmologyTableNumberOfBins; ++i) {
    ENZO_TEST_REQUIRE(CosmologyTableLogt[i - 1] < CosmologyTableLogt[i]);
  }

  /* C26: Concurrent OpenMP expansion factor lookups without data race */
  int any_bad = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(| : any_bad)
#endif
  for (int k = 0; k < 64; ++k) {
    const FLOAT z = FLOAT(0.1) + FLOAT(k) * FLOAT(0.5);
    FLOAT t = FLOAT(0.0);
    FLOAT a_out = FLOAT(0.0);
    CosmologyTableComputeTimeFromRedshift(z, &t);
    CosmologyTableComputeExpansionFactor(t, &a_out);
    const FLOAT a_ref = FLOAT(1.0) / (FLOAT(1.0) + z);
    if (std::fabs(static_cast<double>(a_out - a_ref)) > 1.0e-3 * static_cast<double>(a_ref)) {
      any_bad = 1;
    }
  }
  ENZO_TEST_REQUIRE(any_bad == 0);

  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  std::printf("  [PASS] C7/C26 CosmologyTable bin-0 log10 & concurrent lookup\n");
}

void test_c24_device_pool_concurrent_pin_free() {
  /* Stress concurrent alloc/pin/free of host slabs across threads. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < 64; ++i) {
    const std::size_t sz = static_cast<std::size_t>(4096 * ((i % 4) + 1));
    void *p = enzo::device_pool::alloc_host_slab(sz);
    ENZO_TEST_REQUIRE(p != nullptr);
    enzo::device_pool::pin_host_slab(p);
    enzo::device_pool::free_host_slab(p, sz);
  }
  std::printf("  [PASS] C24 EnzoDevicePool concurrent host slab alloc/pin/free\n");
}

void test_param_file_roundtrip() {
  TopGridData meta_out;
  SetDefaultGlobalValues(meta_out);
  meta_out.TopGridRank = 3;
  meta_out.TopGridDims[0] = 8;
  meta_out.TopGridDims[1] = 8;
  meta_out.TopGridDims[2] = 8;
  meta_out.ResubmitCommand = NULL;
  meta_out.SimulationUUID = NULL;
#ifdef NEW_PROBLEM_TYPES
  ProblemTypeName = NULL;
#endif
  ParticleSplitterMustRefineIDFile = NULL;
  HydroMethod = MHD_RK;
  WriteAcceleration = 1;
  RandomForcingMachNumber = Real(2.5);
  SGScoeffSSu = Real(0.125);
  SGScoeffSSb = Real(0.25);
  SGScoeffSSemf = Real(0.375);
  RateData.CaseBRecombination = 1;
  StringKick = Real(1.5);
  StringKickDimension = 2;
  ExtraOutputs[0] = 3;
  ExtraOutputs[1] = 7;
  MHDLabel[0] = const_cast<char *>("Bx_test");

  CellFlaggingMethod[8] = 4;
  MinimumOverDensityForRefinement[8] = Real(12.5);
  MinimumMassForRefinement[8] = FLOAT_UNDEFINED;
  UsePhysicalUnit = 1;
  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0);
  GlobalTimeUnits = Real(1.0);

  char path[128] = {0};
  std::snprintf(path, sizeof(path), "/tmp/enzo_param_roundtrip_%ld.enzo",
                static_cast<long>(getpid()));
  FILE *wfp = std::fopen(path, "w");
  ENZO_TEST_REQUIRE(wfp != nullptr);
  ENZO_TEST_REQUIRE(WriteParameterFile(wfp, meta_out) != FAIL);
  std::fclose(wfp);

  FILE *cfp = std::fopen(path, "r");
  ENZO_TEST_REQUIRE(cfp != nullptr);
  std::fseek(cfp, 0, SEEK_END);
  const long sz = std::ftell(cfp);
  std::fseek(cfp, 0, SEEK_SET);
  std::string dumped(static_cast<std::size_t>(sz > 0 ? sz : 0), '\0');
  if (sz > 0) {
    const std::size_t nread = std::fread(&dumped[0], 1, dumped.size(), cfp);
    ENZO_TEST_REQUIRE(nread == dumped.size());
  }
  std::fclose(cfp);
  ENZO_TEST_REQUIRE(dumped.find("(null)") == std::string::npos);

  TopGridData meta_in;
  SetDefaultGlobalValues(meta_in);
  UsePhysicalUnit = 1;
  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0);
  GlobalTimeUnits = Real(1.0);
  Real init_dt = Real(0.0);
  FILE *rfp = std::fopen(path, "r");
  ENZO_TEST_REQUIRE(rfp != nullptr);
  ENZO_TEST_REQUIRE(ReadParameterFile(rfp, meta_in, &init_dt) != FAIL);
  std::fclose(rfp);
  std::remove(path);

  ENZO_TEST_REQUIRE(WriteAcceleration == 1);
  ENZO_TEST_NEAR(RandomForcingMachNumber, Real(2.5), 10);
  ENZO_TEST_NEAR(SGScoeffSSu, Real(0.125), 10);
  ENZO_TEST_NEAR(SGScoeffSSb, Real(0.25), 10);
  ENZO_TEST_NEAR(SGScoeffSSemf, Real(0.375), 10);
  ENZO_TEST_REQUIRE(RateData.CaseBRecombination == 1);
  ENZO_TEST_NEAR(StringKick, Real(1.5), 10);
  ENZO_TEST_REQUIRE(StringKickDimension == 2);
  ENZO_TEST_REQUIRE(ExtraOutputs[0] == 3);
  ENZO_TEST_REQUIRE(ExtraOutputs[1] == 7);
  ENZO_TEST_REQUIRE(MHDLabel[0] != nullptr && std::strcmp(MHDLabel[0], "Bx_test") == 0);
  ENZO_TEST_REQUIRE(CellFlaggingMethod[8] == 4);
  ENZO_TEST_NEAR(MinimumOverDensityForRefinement[8], Real(12.5), 10);
  ENZO_TEST_REQUIRE(MinimumMassForRefinement[8] == FLOAT_UNDEFINED);

  delete[] MHDLabel[0];
  MHDLabel[0] = NULL;
  SetDefaultGlobalValues(meta_in);
  std::printf("  [PASS] test_param_file_roundtrip\n");
}

void test_cic_primitives() {
  int idx = 0;
  Real w = Real(0.0);
  // refine > 1 (cloudsize < cellsize): w must stay clamped to [0, 1].
  enzo::cic::cic_index_and_weight(FLOAT(1.1), FLOAT(0.25), FLOAT(2.0), 4, idx, w);
  ENZO_TEST_REQUIRE(w >= Real(0.0) && w <= Real(1.0));
  enzo::cic::cic_index_and_weight(FLOAT(1.99), FLOAT(0.25), FLOAT(2.0), 4, idx, w);
  ENZO_TEST_REQUIRE(w >= Real(0.0) && w <= Real(1.0));

  const int dims[3] = {4, 4, 4};
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT dx = FLOAT(0.25);
  FLOAT px_arr[1] = {FLOAT(0.30)};
  FLOAT py_arr[1] = {FLOAT(0.30)};
  FLOAT pz_arr[1] = {FLOAT(0.30)};
  const FLOAT *pos[3] = {px_arr, py_arr, pz_arr};
  Real mass[1] = {Real(2.0)};

  std::vector<Real> ngp_field(64, Real(0.0));
  enzo::cic::ngp_deposit_nd(pos, 3, 1, mass, ngp_field.data(), left, dims, dx);
  Real ngp_sum = Real(0.0);
  for (Real v : ngp_field) {
    ENZO_TEST_REQUIRE(v >= Real(0.0));
    ngp_sum += v;
  }
  ENZO_TEST_NEAR(ngp_sum, Real(2.0), 10);

  std::vector<Real> smooth_field(64, Real(0.0));
  ENZO_TEST_REQUIRE(enzo::cic::smooth_deposit_3d(pos, 3, 1, mass, smooth_field.data(), left, dims,
                                                 dx, Real(0.5)) == SUCCESS);
  Real smooth_sum = Real(0.0);
  for (Real v : smooth_field) {
    ENZO_TEST_REQUIRE(v >= Real(0.0));
    smooth_sum += v;
  }
  ENZO_TEST_REQUIRE(smooth_sum > Real(0.0));

  int irefflag[1] = {1};
  std::vector<int> ffield(64, 0);
  enzo::cic::cic_flag_nd(irefflag, pos, 3, 1, ffield.data(), left, dims, dx, 1);
  int flagged = 0;
  for (int f : ffield) {
    flagged += (f != 0) ? 1 : 0;
  }
  ENZO_TEST_REQUIRE(flagged > 0);

  std::vector<Real> interp_field(64, Real(3.5));
  Real out_sum[1] = {Real(0.0)};
  enzo::cic::cic_interp_nd(pos, 3, 1, out_sum, interp_field.data(), left, dims, dx);
  ENZO_TEST_NEAR(out_sum[0], Real(3.5), 10);
  std::printf("  [PASS] test_cic_primitives\n");
}

void test_eos_riemann_and_ppm_idiff() {
  // EnzoEOS::magnetic_specific with bz == 0
  const Real rho = Real(2.0);
  const Real bx = Real(3.0);
  const Real by = Real(4.0);
  const Real emag = enzo::eos::magnetic_specific(rho, bx, by, Real(0.0), true);
  ENZO_TEST_NEAR(emag, Real(6.25), 10);
  ENZO_TEST_REQUIRE(enzo::eos::magnetic_specific(rho, bx, by, Real(0.0), false) == Real(0.0));

  // RkKernels with EOSType > 0 (isothermal EOS)
  TopGridData meta;
  SetDefaultGlobalValues(meta);
  EOSType = 3;
  IsothermalSoundSpeed = Real(1.5);
  DualEnergyFormalism = 0;
  enzo::rk::RkStageParams sp{};
  sp.eq.is_mhd = 0;
  sp.eq.dual_energy = 0;
  sp.eq.neq = 5;
  sp.gamma = Gamma;
  sp.eos_p = enzo::eos::make_params_at_time(3, FLOAT(1.0));
  Real prim[enzo::rk::kMaxRkCoreEq] = {Real(2.0), Real(999.0), Real(0.5), Real(0.0), Real(0.0)};
  Real U[enzo::rk::kMaxRkCoreEq] = {};
  Real F[enzo::rk::kMaxRkCoreEq] = {};
  const enzo::rk::HydroSideState hs = enzo::rk::build_hydro_side_state(prim, U, F, sp);
  ENZO_TEST_NEAR(hs.cs, Real(1.5), 10);
  ENZO_TEST_NEAR(hs.p, Real(2.0) * Real(1.5) * Real(1.5), 10);
  EOSType = 0;

  // PPM_DE idiff == 2: s = -fortran_sign(1.0, dp1) == -1.0 when dp1 > 0.
  const Real p_m2 = Real(1.0), p_m1 = Real(1.0), p_p1 = Real(3.0), p_p2 = Real(3.0);
  const Real d_m2 = Real(1.0), d_p2 = Real(1.0), d_ism = Real(1.0), d_isp = Real(1.0);
  const Real p_is = Real(1.0), p_isp = Real(3.0);
  const Real e_m2 = Real(1.5), e_m1 = Real(1.5), e_p1 = Real(4.5), e_p2 = Real(4.5);
  const Real u_m1 = Real(0.0), u_p1 = Real(0.0), u_ism = Real(0.0), u_isp = Real(0.0);
  const Real gamma = Real(5.0 / 3.0);
  const Real tiny_v = Real(1.0e-20);
  const auto ft = enzo::ppm::ppm_calcdiss_flattemp_cell(
      d_m2, d_p2, d_ism, d_isp, p_m2, p_m1, p_p1, p_p2, p_is, p_isp, e_m2, e_m1, e_p1, e_p2, u_m1,
      u_p1, u_ism, u_isp, gamma, tiny_v, 0, 2);

  const Real Z =
      std::sqrt((std::max(p_p2, p_m2) + Real(0.5) * (p_p2 + p_m2) * (gamma - Real(1.0))) /
                std::max(Real(1.0) / d_p2, Real(1.0) / d_m2));
  const Real s_expected = Real(-1.0);
  const Real ZE_neg = s_expected * Z / d_ism + u_ism + tiny_v;
  const Real cj2s = std::sqrt(gamma * p_isp / d_isp);
  const Real kt_neg = std::abs((ZE_neg - u_isp + s_expected * cj2s) / ZE_neg);
  const Real kap_neg = std::max(Real(0.0), (kt_neg - Real(2.0)) / (kt_neg + Real(0.01)));
  ENZO_TEST_NEAR(ft.kappa, kap_neg, 20);
  std::printf("  [PASS] test_eos_riemann_and_ppm_idiff\n");
}

void test_jhw_metal_cooling_parity_and_edge_cases() {
  TopGridData meta;
  SetDefaultGlobalValues(meta);
  ComovingCoordinates = 0;
  RadiationFieldRedshift = Real(-1.0);

  const int nratec = 5;
  const int n_xe = 4;
  CoolData.NumberOfTemperatureBins = nratec;
  CoolData.TemperatureStart = Real(10.0);
  CoolData.TemperatureEnd = Real(1.0e6);
  CoolData.NumberOfElectronFracBins = n_xe;
  CoolData.ElectronFracStart = Real(1.0e-4);
  CoolData.ElectronFracEnd = Real(1.0e-1);
  CoolData.HydrogenFractionByMass = Real(0.76);
  CoolData.SolarMetalFractionByMass = Real(0.02041);
  CoolData.comp = Real(0.0);
  CoolData.comp_xray = Real(0.0);
  CoolData.temp_xray = Real(0.0);
  CoolData.gammah = Real(0.0);
  CoolData.piHI = Real(0.0);
  CoolData.piHeI = Real(0.0);
  CoolData.piHeII = Real(0.0);

  RateData.NumberOfTemperatureBins = nratec;
  RateData.TemperatureStart = Real(10.0);
  RateData.TemperatureEnd = Real(1.0e6);
  RateData.NumberOfDustTemperatureBins = 2;
  RateData.DustTemperatureStart = Real(1.0);
  RateData.DustTemperatureEnd = Real(1500.0);
  RateData.k24 = Real(0.0);
  RateData.k25 = Real(0.0);
  RateData.k26 = Real(0.0);

  std::vector<Real> zeros(nratec, Real(0.0));
  std::vector<Real> metal_tab(nratec * n_xe, Real(0.0));
  for (int jx = 0; jx < n_xe; ++jx) {
    for (int it = 0; it < nratec; ++it) {
      metal_tab[jx * nratec + it] = Real(1.0) + Real(0.35) * static_cast<Real>(it) +
                                    Real(2.9) * static_cast<Real>(jx) +
                                    Real(0.17) * static_cast<Real>(it * jx);
    }
  }
  CoolData.ceHI = zeros.data();
  CoolData.ceHeI = zeros.data();
  CoolData.ceHeII = zeros.data();
  CoolData.ciHI = zeros.data();
  CoolData.ciHeI = zeros.data();
  CoolData.ciHeIS = zeros.data();
  CoolData.ciHeII = zeros.data();
  CoolData.reHII = zeros.data();
  CoolData.reHeII1 = zeros.data();
  CoolData.reHeII2 = zeros.data();
  CoolData.reHeIII = zeros.data();
  CoolData.brem = zeros.data();
  CoolData.metals = metal_tab.data();

  const int dims[3] = {1, 1, 1};
  const int start[3] = {0, 0, 0};
  const int end[3] = {0, 0, 0};
  const enzo::cooling::RateCoolParams p = enzo::cooling::build_rate_cool_params(
      dims, start, end, 3, Real(0.01), Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0),
      Real(1.0), Real(1.0), 1, 1, 1, 0, 1, 0, 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);

  // comp2 < temstart -> clamped logtcmb (tcmb_idx == 0, dlogTcmb == 0)
  ENZO_TEST_REQUIRE(p.comp2 < p.temstart);
  ENZO_TEST_REQUIRE(p.tcmb_idx == 0);
  ENZO_TEST_NEAR(p.dlogTcmb, Real(0.0), 10);

  enzo::cooling::RateCoolTableView tv{};
  tv.ceHI = zeros.data();
  tv.ceHeI = zeros.data();
  tv.ceHeII = zeros.data();
  tv.ciHI = zeros.data();
  tv.ciHeI = zeros.data();
  tv.ciHeIS = zeros.data();
  tv.ciHeII = zeros.data();
  tv.reHII = zeros.data();
  tv.reHeII1 = zeros.data();
  tv.reHeII2 = zeros.data();
  tv.reHeIII = zeros.data();
  tv.brem = zeros.data();
  tv.metals = metal_tab.data();

  // Pick tgas so (ln(tgas)-logtem0)/dlogtem = 2.7 (idx=2, tdef=0.7) and logtem > 9.7859,
  // and xe = de/d so (ln(xe)-logxe0)/dlogxea = 1.3 (xe_idx=1, dlogxe=0.3).
  const Real d_val = Real(1.0);
  const Real xe_target = CoolData.ElectronFracStart * std::exp(Real(1.3) * p.dlogxea);
  const Real de_val = d_val * xe_target;
  const Real hi_val = Real(0.76) * d_val - de_val;
  const Real hii_val = de_val;
  const Real hei_val = Real(0.24) * d_val;
  const Real heii_val = Real(0.0);
  const Real heiii_val = Real(0.0);
  const Real metal_val = Real(0.02) * d_val;
  const Real n_tot = Real(0.25) * hei_val + hi_val + hii_val + de_val + metal_val / Real(16.0);
  const Real tgas_target = p.temstart * std::exp(Real(2.7) * p.dlogtem);
  const Real ge_val = (n_tot * tgas_target) / (p.utem * (p.gamma - Real(1.0)) * d_val);
  const Real e_val = ge_val;

  const auto cpp_out = enzo::cooling::rc_eval_cool_multi_cell(
      tv, p, d_val, e_val, ge_val, Real(0.0), de_val, hi_val, hii_val, hei_val, heii_val, heiii_val,
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), metal_val, Real(0.0), 0.0, Real(0.0), 1);

  Real f_d = d_val, f_e = e_val, f_ge = ge_val, f_u = Real(0.0), f_v = Real(0.0), f_w = Real(0.0);
  Real f_de = de_val, f_hi = hi_val, f_hii = hii_val, f_hei = hei_val, f_heii = heii_val;
  Real f_heiii = heiii_val, f_hm = Real(0.0), f_h2i = Real(0.0), f_h2ii = Real(0.0);
  Real f_di = Real(0.0), f_dii = Real(0.0), f_hdi = Real(0.0), f_metal = metal_val;
  int in = 1, jn = 1, kn = 1, f_nratec = nratec, idual = 1, iexpand = 0, ispecies = 1;
  int imetal = 1, imcool = 1, idust = 0, idim = 3, is = 0, ie = 0, jj = 1, kk = 1;
  int ih2co = 0, ipiht = 0, iter = 1, igammah = 0, n_xe_f = n_xe, iradtype = 0, nfreq = 1;
  int imetalregen = 0, iradshield = 0, iradtrans = 0, ih2optical = 0, iciecool = 0;
  int icmbTfloor = 0, iClHeat = 0, clGridRank = 0, clDataSize = 1;
  int clGridDim[5] = {1, 1, 1, 1, 1};
  hydro_method imethod = PPM_DirectEuler;
  Real aye = Real(1.0), redshift = Real(0.0), temstart = p.temstart, temend = p.temend;
  Real z_solar = p.z_solar, utem = p.utem, uxyz = Real(1.0), uaye = Real(1.0), urho = Real(1.0);
  Real utim = Real(1.0), eta1 = Real(0.0), eta2 = Real(0.0), gamma = p.gamma;
  Real compa = Real(0.0), gammaha = Real(0.0), comp_xraya = Real(0.0), comp_temp = Real(0.0);
  Real piHI = Real(0.0), piHeI = Real(0.0), piHeII = Real(0.0), comp1 = p.comp1, comp2 = p.comp2;
  Real xe_start = CoolData.ElectronFracStart, xe_end = CoolData.ElectronFracEnd;
  Real avgsighp = Real(0.0), avgsighep = Real(0.0), avgsighe2p = Real(0.0), photogamma = Real(0.0);
  Real inutot = Real(0.0), clEleFra = Real(0.0), clP1 = Real(0.0), clP2 = Real(0.0);
  Real clP3 = Real(0.0), clP4 = Real(0.0), clP5 = Real(0.0), clCool = Real(0.0), clHeat = Real(0.0);
  Real s1[1] = {Real(0.0)};
  double ce8[1] = {0.0};
  double f_edot[1] = {0.0}, f_cieco[1] = {0.0};
  int indixe[1] = {0}, itmask[1] = {TRUE};
  Real t1[1] = {}, t2[1] = {}, logtem[1] = {}, tdef[1] = {}, tgas[1] = {}, tgasold[1] = {};
  Real p2d[1] = {}, tdust[1] = {}, met_arr[1] = {}, rhoH[1] = {};

  FORTRAN_NAME(cool1d_multi)(
      &f_d, &f_e, &f_ge, &f_u, &f_v, &f_w, &f_de, &f_hi, &f_hii, &f_hei, &f_heii, &f_heiii, &in,
      &jn, &kn, &f_nratec, &idual, &imethod, &iexpand, &ispecies, &imetal, &imcool, &idust, &idim,
      &is, &ie, &jj, &kk, &ih2co, &ipiht, &iter, &igammah, &aye, &redshift, &temstart, &temend,
      &z_solar, &utem, &uxyz, &uaye, &urho, &utim, &eta1, &eta2, &gamma, zeros.data(), zeros.data(),
      zeros.data(), zeros.data(), zeros.data(), zeros.data(), zeros.data(), zeros.data(),
      zeros.data(), zeros.data(), zeros.data(), zeros.data(), &compa, &gammaha, &comp_xraya,
      &comp_temp, &piHI, &piHeI, &piHeII, &comp1, &comp2, &f_hm, &f_h2i, &f_h2ii, &f_di, &f_dii,
      &f_hdi, &f_metal, zeros.data(), zeros.data(), zeros.data(), zeros.data(), zeros.data(), s1,
      s1, s1, s1, s1, zeros.data(), zeros.data(), s1, s1, zeros.data(), zeros.data(), s1, s1,
      zeros.data(), zeros.data(), zeros.data(), zeros.data(), zeros.data(), zeros.data(),
      metal_tab.data(), &n_xe_f, &xe_start, &xe_end, ce8, ce8, ce8, ce8, ce8, ce8, ce8, ce8, ce8,
      ce8, ce8, ce8, indixe, t1, t2, logtem, tdef, f_edot, tgas, tgasold, p2d, tdust, met_arr, rhoH,
      &inutot, &iradtype, &nfreq, &imetalregen, &iradshield, &avgsighp, &avgsighep, &avgsighe2p,
      &iradtrans, &photogamma, &ih2optical, &iciecool, zeros.data(), f_cieco, &icmbTfloor, &iClHeat,
      &clEleFra, &clGridRank, clGridDim, &clP1, &clP2, &clP3, &clP4, &clP5, &clDataSize, &clCool,
      &clHeat, itmask);

  ENZO_TEST_REQUIRE(cpp_out.edot != 0.0 && std::isfinite(cpp_out.edot));
  ENZO_TEST_NEAR(static_cast<Real>(cpp_out.edot), static_cast<Real>(f_edot[0]), Real(50));

  // RateCoolKernels edge cases: (a) dt == 0, (b) tgas > temend 3-body H2, (c) Z == 0 Cloudy.
  CoolData.ceHI = CoolData.ceHeI = CoolData.ceHeII = CoolData.ciHI = CoolData.ciHeI = NULL;
  CoolData.ciHeIS = CoolData.ciHeII = CoolData.reHII = CoolData.reHeII1 = NULL;
  CoolData.reHeII2 = CoolData.reHeIII = CoolData.brem = CoolData.metals = NULL;

  std::vector<Real> ones(nratec, Real(1.0e-12));
  enzo::cooling::RateCoolTableView tv2 = tv;
  tv2.k1 = ones.data();
  tv2.k2 = ones.data();
  tv2.k3 = ones.data();
  tv2.k4 = ones.data();
  tv2.k5 = ones.data();
  tv2.k6 = ones.data();
  tv2.k7 = ones.data();
  tv2.k8 = ones.data();
  tv2.k9 = ones.data();
  tv2.k10 = ones.data();
  tv2.k11 = ones.data();
  tv2.k12 = ones.data();
  tv2.k13 = ones.data();
  tv2.k14 = ones.data();
  tv2.k15 = ones.data();
  tv2.k16 = ones.data();
  tv2.k17 = ones.data();
  tv2.k18 = ones.data();
  tv2.k19 = ones.data();
  tv2.k22 = ones.data();
  std::vector<Real> k13dd_buf(nratec * 7, Real(1.0e-12));
  tv2.k13dd = k13dd_buf.data();
  tv2.ncrn = ones.data();
  tv2.ncrd1 = ones.data();
  tv2.ncrd2 = ones.data();
  tv2.gaHI = ones.data();
  tv2.gaH2 = ones.data();
  tv2.gaHe = ones.data();
  tv2.gaHp = ones.data();
  tv2.gael = ones.data();
  tv2.gphdl = ones.data();
  tv2.cieco = ones.data();
  tv2.hdlte = ones.data();
  tv2.hdlow = ones.data();
  tv2.gasgr = ones.data();

  enzo::cooling::RateCoolParams p_zero_dt = p;
  p_zero_dt.dt = Real(0.0);
  p_zero_dt.imcool = 0;
  p_zero_dt.imetal = 0;
  enzo::cooling::StiffCellWorkItem st{};
  st.d = Real(1.0);
  st.ge = Real(1.0);
  st.e = Real(1.0);
  st.de = Real(0.1);
  st.HI = Real(0.66);
  st.HII = Real(0.1);
  st.HeI = Real(0.24);
  st.HeII = Real(1.0e-6);
  st.HeIII = Real(1.0e-8);
  ENZO_TEST_REQUIRE(enzo::cooling::rc_advance_rate_cool_cell(
                        tv2, p_zero_dt, st, Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                        Real(0.0), 0.0, Real(0.0), 1, 10) == true);
  ENZO_TEST_REQUIRE(std::isfinite(st.e) && std::isfinite(st.HI) && std::isfinite(st.de));

  enzo::cooling::RateCoolParams p_3b = p;
  p_3b.dt = Real(1.0e-4);
  p_3b.ispecies = 2;
  p_3b.ithreebody = 0;
  p_3b.imcool = 0;
  p_3b.imetal = 0;
  p_3b.dom = Real(2.0e8);
  p_3b.ipiht = 1;
  p_3b.piHI = Real(1.0e-8);
  p_3b.coolunit = Real(1.0);
  enzo::cooling::StiffCellWorkItem st3b{};
  st3b.d = Real(1.0);
  st3b.HI = Real(0.6);
  st3b.HII = Real(0.05);
  st3b.de = Real(0.05);
  st3b.HeI = Real(0.24);
  st3b.HeII = Real(1.0e-6);
  st3b.HeIII = Real(1.0e-8);
  st3b.HM = Real(1.0e-6);
  st3b.H2I = Real(0.11);
  st3b.H2II = Real(1.0e-6);
  st3b.ge = (Real(2.0) * p_3b.temend) / (p_3b.utem * (p_3b.gamma - Real(1.0)));
  st3b.e = st3b.ge;
  enzo::cooling::rc_advance_rate_cool_cell(tv2, p_3b, st3b, Real(0.0), Real(0.0), Real(0.0),
                                           Real(0.0), Real(0.0), Real(0.0), 0.0, Real(0.0), 1, 10);
  ENZO_TEST_REQUIRE(std::isfinite(st3b.e) && std::isfinite(st3b.dtit) && std::isfinite(st3b.HI) &&
                    std::isfinite(st3b.H2I));

  // Cloudy Z == 0 safety
  Real cl_p0[2] = {Real(1.0), Real(8.0)};
  Real cl_p1[2] = {Real(-4.0), Real(4.0)};
  Real cl_p2[2] = {Real(-4.0), Real(0.0)};
  Real cl_cool[8] = {Real(-22.0), Real(-21.5), Real(-22.0), Real(-21.5),
                     Real(-21.0), Real(-20.5), Real(-21.0), Real(-20.5)};
  enzo::cooling::RateCoolTableView tv_cl{};
  tv_cl.cl_rank = 3;
  tv_cl.cl_dim[0] = 2;
  tv_cl.cl_dim[1] = 2;
  tv_cl.cl_dim[2] = 2;
  tv_cl.cl_dpar[0] = Real(7.0);
  tv_cl.cl_dpar[1] = Real(8.0);
  tv_cl.cl_dpar[2] = Real(4.0);
  tv_cl.cl_par[0] = cl_p0;
  tv_cl.cl_par[1] = cl_p1;
  tv_cl.cl_par[2] = cl_p2;
  tv_cl.cl_cooling = cl_cool;
  tv_cl.cl_data_size = 8;
  const Real edot_z0 = enzo::cooling::rc_cloudy_edot(tv_cl, p, Real(1.0), Real(0.1), Real(0.76),
                                                     Real(0.0), Real(10.0));
  ENZO_TEST_REQUIRE(std::isfinite(edot_z0));
  SetDefaultGlobalValues(meta);
  std::printf("  [PASS] test_jhw_metal_cooling_parity_and_edge_cases\n");
}

void test_omp_parallel_exception_guard() {
  enzo_omp::ParallelExceptionGuard guard;
#ifdef _OPENMP
#pragma omp parallel num_threads(2)
#endif
  {
    guard.run([&]() -> int {
      ENZO_FAIL("simulated failure inside parallel region");
      return SUCCESS;
    });
  }
  ENZO_TEST_REQUIRE(guard.failed());
  bool caught = false;
  try {
    guard.check_or_rethrow();
  } catch (const EnzoFatalException &) {
    caught = true;
  }
  ENZO_TEST_REQUIRE(caught);
  std::printf("  [PASS] test_omp_parallel_exception_guard\n");
}

void test_round3_sphere_feedback_and_cfl() {
  // Metal dilution factor=1/1.2^3, inc_r >= 0 clamp, kFormation De neutrality, and periodic
  // gating.
  const std::int32_t nx = 8, ny = 8, nz = 8;
  const std::size_t fstride = static_cast<std::size_t>(nx * ny * nz);
  const std::int16_t nfields = 12;
  std::vector<Real> bslab(static_cast<std::size_t>(nfields) * fstride, Real(0.0));

  auto set_field = [&](std::int16_t f, Real val) {
    for (std::size_t c = 0; c < fstride; ++c) {
      bslab[static_cast<std::size_t>(f) * fstride + c] = val;
    }
  };
  set_field(0, Real(0.1));   // Dens
  set_field(1, Real(1.0));   // TE
  set_field(2, Real(1.0));   // GE
  set_field(6, Real(0.01));  // De
  set_field(7, Real(0.07));  // HI
  set_field(8, Real(0.01));  // HII
  set_field(9, Real(0.02));  // HeI
  set_field(10, Real(0.0));  // HeII
  set_field(11, Real(0.0));  // HeIII
  std::vector<Real> bslab_metal_check(static_cast<std::size_t>(nfields + 1) * fstride, Real(0.0));
  for (std::size_t c = 0; c < fstride; ++c) {
    bslab_metal_check[c] = Real(0.1);
    bslab_metal_check[1 * fstride + c] = Real(1.0);
    bslab_metal_check[2 * fstride + c] = Real(1.0);
    bslab_metal_check[7 * fstride + c] = Real(0.05);  // HI
    bslab_metal_check[12 * fstride + c] = Real(0.0);  // Metal
  }

  enzo::star::FeedbackSphereParams prm;
  prm.mode = enzo::star::SphereFeedbackMode::kSupernova;
  prm.dim0 = nx;
  prm.dim1 = ny;
  prm.dim2 = nz;
  prm.dx[0] = prm.dx[1] = prm.dx[2] = Coord(1.0 / nx);
  prm.domain_width[0] = prm.domain_width[1] = prm.domain_width[2] = Coord(1.0);
  prm.star_pos[0] = Coord(0.0625);
  prm.star_pos[1] = Coord(0.5);
  prm.star_pos[2] = Coord(0.5);
  prm.radius = Real(0.2);
  prm.metal_radius = Real(0.2);
  prm.ejecta_density = 0.05;
  prm.ejecta_metal_density = 0.5;
  prm.ejecta_thermal_energy = 1.0;
  prm.dual_energy = 1;
  prm.multi_species = 1;
  prm.metallicity_field = 1;
  prm.f_dens = 0;
  prm.f_te = 1;
  prm.f_ge = 2;
  prm.f_vx = 3;
  prm.f_vy = 4;
  prm.f_vz = 5;
  prm.f_de = 6;
  prm.f_hi = 7;
  prm.f_hii = 8;
  prm.f_hei = 9;
  prm.f_heii = 10;
  prm.f_heiii = 11;
  prm.f_metal = 12;

  // Non-periodic x-axis must NOT wrap to x=0.9375 (cell i=7).
  prm.periodic_axis[0] = 0;
  prm.periodic_axis[1] = 1;
  prm.periodic_axis[2] = 1;
  enzo::star::ApplyFeedbackSphereDevice(bslab_metal_check.data(), fstride, prm, false);
  const std::size_t idx_center = static_cast<std::size_t>((4 * ny + 4) * nx + 0);
  const std::size_t idx_wrap_x = static_cast<std::size_t>((4 * ny + 4) * nx + 7);
  ENZO_TEST_NEAR(bslab_metal_check[12 * fstride + idx_center], Real(0.578704) * Real(0.5), 10);
  ENZO_TEST_REQUIRE(bslab_metal_check[7 * fstride + idx_center] >= Real(0.0));
  ENZO_TEST_REQUIRE(bslab_metal_check[12 * fstride + idx_wrap_x] == Real(0.0));

  // Enabling x periodicity must reach cell i=7.
  prm.periodic_axis[0] = 1;
  enzo::star::ApplyFeedbackSphereDevice(bslab_metal_check.data(), fstride, prm, false);
  ENZO_TEST_REQUIRE(bslab_metal_check[12 * fstride + idx_wrap_x] > Real(0.0));

  // kFormation charge neutrality: De == HII + 0.25 * HeII + 0.5 * HeIII.
  prm.mode = enzo::star::SphereFeedbackMode::kFormation;
  prm.star_pos[0] = Coord(0.5);
  prm.ejecta_density = 2.0;
  prm.metallicity_field = 0;
  enzo::star::ApplyFeedbackSphereDevice(bslab.data(), fstride, prm, false);
  const std::size_t idx_mid = static_cast<std::size_t>((4 * ny + 4) * nx + 4);
  const Real de = bslab[6 * fstride + idx_mid];
  const Real hii = bslab[8 * fstride + idx_mid];
  const Real heii = bslab[10 * fstride + idx_mid];
  const Real heiii = bslab[11 * fstride + idx_mid];
  ENZO_TEST_NEAR(de, hii + Real(0.25) * heii + Real(0.5) * heiii, 100);

  // Y-R3-5: calc_dt_host dtviscous initialization and rank==2 nullptr guard.
  Coord dx[4] = {Coord(0.25), Coord(0.25), Coord(0.25), Coord(0.25)};
  Real d1[4] = {Real(1), Real(1), Real(1), Real(1)};
  Real p1[4] = {Real(1), Real(1), Real(1), Real(1)};
  Real u1[4] = {Real(0), Real(0), Real(0), Real(0)};
  Real dt = Real(0), dtviscous = Real(-999.0);
  enzo::hydro::calc_dt_host(1, 4, 1, 1, 0, 3, 0, 0, 0, 0, 0, Real(0.1), dx, nullptr, nullptr,
                            Real(0), Real(0), Real(0), Real(5.0 / 3.0), 0, Real(1), d1, p1, u1,
                            nullptr, nullptr, dt, dtviscous);
  ENZO_TEST_REQUIRE(dt > Real(0) && dtviscous == static_cast<Real>(huge_number));
  enzo::hydro::calc_dt_host(2, 4, 4, 1, 0, 3, 0, 3, 0, 0, 0, Real(0.1), dx, dx, nullptr, Real(0),
                            Real(0), Real(0), Real(5.0 / 3.0), 0, Real(1), d1, p1, u1, nullptr,
                            nullptr, dt, dtviscous);
  std::printf("  [PASS] test_round3_sphere_feedback_and_cfl\n");
}

void test_round3_must_refine_sibling_uuid_and_cr_fail() {
  // C-R3-12: InitializeMustRefineParticlesFlaggingList + safe binary_search at <min/match/>max.
  char cwd_buf[512] = {0};
  ENZO_TEST_REQUIRE(getcwd(cwd_buf, sizeof(cwd_buf)) != nullptr);
  char tmp_dir[128] = {0};
  std::snprintf(tmp_dir, sizeof(tmp_dir), "/tmp/enzo_mr_r3_%ld", static_cast<long>(getpid()));
  ENZO_TEST_REQUIRE(mkdir(tmp_dir, 0755) == 0);
  ENZO_TEST_REQUIRE(chdir(tmp_dir) == 0);

  {
    FILE *fp = std::fopen("MustRefineParticlesFlaggingList.in", "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    std::fprintf(fp, "# header\n30\n10\n20\n20\n");
    std::fclose(fp);
  }
  ENZO_TEST_REQUIRE(InitializeMustRefineParticlesFlaggingList() == SUCCESS);

  grid g;
  int dims[3] = {4, 4, 4};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(MyProcessorNumber);
  g.AllocateNewParticles(3);
  g.SetNumberOfParticles(3);
  g.GetParticleNumberHost()[0] = PINT(5);   // < min (10)
  g.GetParticleNumberHost()[1] = PINT(20);  // exact match
  g.GetParticleNumberHost()[2] = PINT(99);  // > max (30)
  g.GetParticleTypeHost()[0] = PARTICLE_TYPE_DARK_MATTER;
  g.GetParticleTypeHost()[1] = PARTICLE_TYPE_DARK_MATTER;
  g.GetParticleTypeHost()[2] = PARTICLE_TYPE_DARK_MATTER;
  ENZO_TEST_REQUIRE(g.MustRefineParticlesFlagFromList() == SUCCESS);
  ENZO_TEST_REQUIRE(g.GetParticleTypeHost()[0] == PARTICLE_TYPE_DARK_MATTER);
  ENZO_TEST_REQUIRE(g.GetParticleTypeHost()[1] == PARTICLE_TYPE_MUST_REFINE);
  ENZO_TEST_REQUIRE(g.GetParticleTypeHost()[2] == PARTICLE_TYPE_DARK_MATTER);

  std::remove("MustRefineParticlesFlaggingList.in");
  ENZO_TEST_REQUIRE(chdir(cwd_buf) == 0);
  rmdir(tmp_dir);

  // C-R3-13: CreateSiblingList(NumberOfGrids == 1) allocates array-new compatible with delete[].
  TopGridData meta;
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = meta.TopGridDims[1] = meta.TopGridDims[2] = 4;
  HierarchyEntry he;
  he.GridData = &g;
  he.NextGridThisLevel = nullptr;
  he.NextGridNextLevel = nullptr;
  he.ParentGrid = nullptr;
  HierarchyEntry *he_ptr = &he;
  SiblingGridList sib{};
  ENZO_TEST_REQUIRE(CreateSiblingList(&he_ptr, 1, &sib, 0, &meta, 0) == SUCCESS);
  ENZO_TEST_REQUIRE(sib.NumberOfSiblings == 1 && sib.GridList[0] == &g);
  delete[] sib.GridList;
  g.DeleteParticles();

  // Y-R3-4: MetaDataRestartDatasetUUID round-trip without MetaDataDatasetUUID.
  char uuid_path[128] = {0};
  std::snprintf(uuid_path, sizeof(uuid_path), "/tmp/enzo_r3_uuid_%ld.enzo",
                static_cast<long>(getpid()));
  {
    FILE *fp = std::fopen(uuid_path, "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    std::fprintf(fp, "MetaDataRestartDatasetUUID = r3-parent-uuid-1234\n");
    std::fclose(fp);
  }
  SetDefaultGlobalValues(meta);
  Real init_dt = Real(0);
  {
    FILE *fp = std::fopen(uuid_path, "r");
    ENZO_TEST_REQUIRE(fp != nullptr);
    ENZO_TEST_REQUIRE(ReadParameterFile(fp, meta, &init_dt) != FAIL);
    std::fclose(fp);
  }
  ENZO_TEST_REQUIRE(meta.RestartDatasetUUID != nullptr &&
                    std::strcmp(meta.RestartDatasetUUID, "r3-parent-uuid-1234") == 0);
  delete[] meta.RestartDatasetUUID;
  meta.RestartDatasetUUID = nullptr;
  std::remove(uuid_path);

  // C-R3-5 (Decision 3): HD_RK + CRModel != 0 fails fast in ReadParameterFile.
  char cr_path[128] = {0};
  std::snprintf(cr_path, sizeof(cr_path), "/tmp/enzo_r3_hdrk_cr_%ld.enzo",
                static_cast<long>(getpid()));
  {
    FILE *fp = std::fopen(cr_path, "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    std::fprintf(fp, "HydroMethod = %d\nCRModel = 1\n", static_cast<int>(HD_RK));
    std::fclose(fp);
  }
  SetDefaultGlobalValues(meta);
  bool hdrk_cr_failed = false;
  FILE *cr_fp = std::fopen(cr_path, "r");
  ENZO_TEST_REQUIRE(cr_fp != nullptr);
  try {
    ReadParameterFile(cr_fp, meta, &init_dt);
  } catch (const EnzoFatalException &) {
    hdrk_cr_failed = true;
  }
  std::fclose(cr_fp);
  std::remove(cr_path);
  SetDefaultGlobalValues(meta);
  ENZO_TEST_REQUIRE(hdrk_cr_failed);

  // Removed LoadBalancing = 2 and 3 must fail fast in ReadParameterFile; 0, 1, 4, 5 succeed.
  for (const int bad_lb : {2, 3, -1, 6}) {
    char lb_path[128] = {0};
    std::snprintf(lb_path, sizeof(lb_path), "/tmp/enzo_bad_lb_%d_%ld.enzo", bad_lb,
                  static_cast<long>(getpid()));
    {
      FILE *fp = std::fopen(lb_path, "w");
      ENZO_TEST_REQUIRE(fp != nullptr);
      std::fprintf(fp, "LoadBalancing = %d\n", bad_lb);
      std::fclose(fp);
    }
    SetDefaultGlobalValues(meta);
    bool lb_failed = false;
    FILE *lb_fp = std::fopen(lb_path, "r");
    ENZO_TEST_REQUIRE(lb_fp != nullptr);
    try {
      ReadParameterFile(lb_fp, meta, &init_dt);
    } catch (const EnzoFatalException &) {
      lb_failed = true;
    }
    std::fclose(lb_fp);
    std::remove(lb_path);
    ENZO_TEST_REQUIRE(lb_failed);
  }
  SetDefaultGlobalValues(meta);
  std::printf("  [PASS] test_round3_must_refine_sibling_uuid_and_cr_fail\n");
}

void test_round4_regressions() {
  // 1. interp_log_temp_rate upper-bound clamping safety (C-R4-9).
  {
    constexpr int nbins = 8;
    const Real logtem0 = std::log(Real(1.0));
    const Real logtem9 = std::log(Real(1.0e7));
    const Real dlogtem = (logtem9 - logtem0) / static_cast<Real>(nbins - 1);
    std::vector<Real> buf(nbins + 1, Real(0.0));
    for (int k = 0; k < nbins; ++k) {
      buf[k] = Real(10.0) + static_cast<Real>(k);
    }
    buf[nbins] = Real(1.0e30);  // Poison sentinel strictly past [0, nbins).

    const Real v_end = enzo::cooling::interp_log_temp_rate(buf.data(), std::exp(logtem9), logtem0,
                                                           logtem9, dlogtem, nbins);
    const Real v_above = enzo::cooling::interp_log_temp_rate(
        buf.data(), std::exp(logtem9) * Real(100.0), logtem0, logtem9, dlogtem, nbins);
    ENZO_TEST_NEAR(v_end, buf[nbins - 1], Real(1e3));
    ENZO_TEST_NEAR(v_above, buf[nbins - 1], Real(1e3));
  }

  // 2. ac_h2 H-mass conservation with iradtrans == 1 and self-shielded k31s < p.k31 (C-R4-8).
  {
    constexpr int nratec = 8;
    std::vector<Real> zeros(nratec, Real(0.0));
    enzo::cooling::RateCoolTableView tv{};
    tv.k1 = zeros.data();
    tv.k2 = zeros.data();
    tv.k3 = zeros.data();
    tv.k4 = zeros.data();
    tv.k5 = zeros.data();
    tv.k6 = zeros.data();
    tv.k7 = zeros.data();
    tv.k8 = zeros.data();
    tv.k9 = zeros.data();
    tv.k10 = zeros.data();
    tv.k11 = zeros.data();
    tv.k12 = zeros.data();
    tv.k13 = zeros.data();
    tv.k14 = zeros.data();
    tv.k15 = zeros.data();
    tv.k16 = zeros.data();
    tv.k17 = zeros.data();
    tv.k18 = zeros.data();
    tv.k19 = zeros.data();
    tv.k22 = zeros.data();
    tv.ncrn = zeros.data();
    tv.ncrd1 = zeros.data();
    tv.ncrd2 = zeros.data();
    tv.ceHI = zeros.data();
    tv.ceHeI = zeros.data();
    tv.ceHeII = zeros.data();
    tv.ciHI = zeros.data();
    tv.ciHeI = zeros.data();
    tv.ciHeIS = zeros.data();
    tv.ciHeII = zeros.data();
    tv.reHII = zeros.data();
    tv.reHeII1 = zeros.data();
    tv.reHeII2 = zeros.data();
    tv.reHeIII = zeros.data();
    tv.brem = zeros.data();
    tv.gaHI = zeros.data();
    tv.gaH2 = zeros.data();
    tv.gaHe = zeros.data();
    tv.gaHp = zeros.data();
    tv.gael = zeros.data();
    tv.gphdl = zeros.data();
    tv.cieco = zeros.data();
    tv.hdlte = zeros.data();
    tv.hdlow = zeros.data();
    tv.gasgr = zeros.data();

    enzo::cooling::RateCoolParams p{};
    p.nratec = nratec;
    p.ispecies = 2;
    p.ithreebody = 1;
    p.iradtrans = 1;
    p.irt_honly = 1;
    p.iradshield = 2;
    p.imcool = 0;
    p.imetal = 0;
    p.ih2co = 0;
    p.ipiht = 0;
    p.idust = 0;
    p.dt = Real(1.0);
    p.dom = Real(1.0e8);
    p.dx_cgs = Real(1.0e18);
    p.xbase1 = Real(1.0e18);
    p.dx_proper_cgs = Real(1.0e18);
    p.box_proper_cgs = Real(1.0e18);
    p.utem = Real(1.0);
    p.gamma = Real(5.0 / 3.0);
    p.temstart = Real(1.0);
    p.temend = Real(1.0e7);
    p.logtem0 = std::log(p.temstart);
    p.logtem9 = std::log(p.temend);
    p.dlogtem = (p.logtem9 - p.logtem0) / static_cast<Real>(nratec - 1);
    p.k31 = Real(1.0e-2);
    p.tiny_val = Real(1.0e-20);

    enzo::cooling::StiffCellWorkItem st{};
    st.d = Real(1.0);
    st.HI = Real(0.26);
    st.HII = Real(1.0e-6);
    st.HM = Real(1.0e-10);
    st.H2I = Real(0.50);
    st.H2II = Real(1.0e-10);
    st.HeI = Real(0.24);
    st.de = Real(1.0e-6);
    st.ge = Real(1.0e4);
    st.e = st.ge;

    const Real h_before = st.HI + st.HII + st.HM + st.H2I + st.H2II;
    const bool converged = enzo::cooling::rc_advance_rate_cool_cell(
        tv, p, st, Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(2.0e-2), Real(0.0), 0.0,
        Real(1.0), 1, 200);
    ENZO_TEST_REQUIRE(converged);
    const Real h_after = st.HI + st.HII + st.HM + st.H2I + st.H2II;
    const Real rel_err = std::fabs(h_after - h_before) / h_before;
    const Real tol = (sizeof(Real) == 4) ? Real(1.0e-4) : Real(1.0e-8);
    ENZO_TEST_REQUIRE(rel_err < tol);
  }

  // 3. GetStellarRadius continuity across p1 and p2 (C-R4-16).
  {
    const Real accrate = Real(4.0e-3);
    const Real mdot_norm = accrate / Real(1.0e-3);
    const Real p1 = Real(5.0) * enzo::pow(mdot_norm, Real(0.27));
    const Real p2 = Real(7.0) * enzo::pow(mdot_norm, Real(0.27));
    const Real r1_lo = GetStellarRadius(p1 * Real(0.9999), accrate);
    const Real r1_hi = GetStellarRadius(p1 * Real(1.0001), accrate);
    const Real r2_lo = GetStellarRadius(p2 * Real(0.9999), accrate);
    const Real r2_hi = GetStellarRadius(p2 * Real(1.0001), accrate);
    ENZO_TEST_REQUIRE(std::fabs(r1_hi - r1_lo) / r1_lo < Real(1.0e-3));
    ENZO_TEST_REQUIRE(std::fabs(r2_hi - r2_lo) / r2_lo < Real(1.0e-3));
  }

  // 4. get_field_id bounds & null safety (C-R4-5).
  {
    ENZO_TEST_REQUIRE(get_field_id("NonExistentField") == -1);
    ENZO_TEST_REQUIRE(get_field_id(nullptr) == -1);
    ENZO_TEST_REQUIRE(get_field_id("Velocity") == gVelocity);
  }

  // 5. Multi-grid WriteDataCubes / WriteCube 1D particle hyperslab offsets (C-R4-1).
  {
    TopGridData meta{};
    SetDefaultGlobalValues(meta);
    NumberOfParticleAttributes = 0;
    ComovingCoordinates = 0;
    for (int ci = 0; ci < MAX_CUBE_DUMPS; ++ci) {
      CubeDumps[ci] = nullptr;
    }
    CubeDumps[0] = const_cast<char *>("particle_position_x");

    int dims[3] = {4, 4, 4};
    FLOAT left0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    FLOAT left1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

    grid g0, g1;
    g0.SetProcessorNumber(MyProcessorNumber);
    g1.SetProcessorNumber(MyProcessorNumber);
    g0.SetGridID(0);
    g1.SetGridID(1);
    g0.PrepareGrid(3, dims, left0, right0, 0);
    g1.PrepareGrid(3, dims, left1, right1, 0);
    DataLabel[0] = const_cast<char *>("Density");
    DataUnits[0] = nullptr;
    g0.AllocateNewParticles(3);
    g1.AllocateNewParticles(2);
    g0.SetNumberOfParticles(3);
    g1.SetNumberOfParticles(2);

    const FLOAT x0_vals[3] = {FLOAT(0.1), FLOAT(0.2), FLOAT(0.3)};
    for (int i = 0; i < 3; ++i) {
      g0.GetParticlePositionHost(0)[i] = x0_vals[i];
      g0.GetParticlePositionHost(1)[i] = FLOAT(0.5);
      g0.GetParticlePositionHost(2)[i] = FLOAT(0.5);
      g0.GetParticleNumberHost()[i] = i;
    }
    const FLOAT x1_vals[2] = {FLOAT(0.6), FLOAT(0.8)};
    for (int i = 0; i < 2; ++i) {
      g1.GetParticlePositionHost(0)[i] = x1_vals[i];
      g1.GetParticlePositionHost(1)[i] = FLOAT(0.5);
      g1.GetParticlePositionHost(2)[i] = FLOAT(0.5);
      g1.GetParticleNumberHost()[i] = 3 + i;
    }

    HierarchyEntry h0{}, h1{};
    h0.GridData = &g0;
    h1.GridData = &g1;
    h0.NextGridThisLevel = &h1;

    char base_path[128] = {0};
    std::snprintf(base_path, sizeof(base_path), "/tmp/enzo_r4_cube_%ld",
                  static_cast<long>(getpid()));
    char h5_path[160] = {0};
    std::snprintf(h5_path, sizeof(h5_path), "%s.particle_position_x", base_path);
    std::remove(h5_path);

    int tg_dims[3] = {4, 4, 4};
    int grid_id = 0;
    ENZO_TEST_REQUIRE(WriteDataCubes(&h0, tg_dims, base_path, grid_id, FLOAT(-1.0)) == SUCCESS);

    hid_t fid = H5Fopen(h5_path, H5F_ACC_RDONLY, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(fid >= 0);
    hid_t did = H5Dopen2(fid, "particle_position_x", H5P_DEFAULT);
    ENZO_TEST_REQUIRE(did >= 0);
    hid_t sid = H5Dget_space(did);
    ENZO_TEST_REQUIRE(sid >= 0);
    hsize_t dset_dims[1] = {0};
    ENZO_TEST_REQUIRE(H5Sget_simple_extent_dims(sid, dset_dims, nullptr) == 1);
    ENZO_TEST_REQUIRE(dset_dims[0] == 5);
    double out_x[5] = {0.0};
    ENZO_TEST_REQUIRE(H5Dread(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out_x) >= 0);
    H5Sclose(sid);
    H5Dclose(did);
    H5Fclose(fid);
    std::remove(h5_path);
    CubeDumps[0] = nullptr;

    const double expected_x[5] = {0.1, 0.2, 0.3, 0.6, 0.8};
    const double pos_tol = (sizeof(FLOAT) == 4) ? 1.0e-5 : 1.0e-12;
    for (int idx = 0; idx < 5; ++idx) {
      ENZO_TEST_REQUIRE(std::fabs(out_x[idx] - expected_x[idx]) < pos_tol);
    }
    g0.DeleteParticles();
    g1.DeleteParticles();
  }

  std::printf("  [PASS] test_round4_regressions\n");
}

void test_round5_regressions() {
  // 1. C-R5-5: get_properties handles cavity/hollow halo without ninside underflow or NaN.
  {
    FOFData D{};
    D.BoxSize = 100.0;
    D.Time = 1.0;
    D.Omega = 0.3;
    D.OmegaLambda = 0.7;
    D.H0 = 0.07;
    D.RhoCritical0 = 1.0;
    D.G = 4.3e-6;
    D.GroupMinLen = 2;
    D.DesLinkNgb = 2;
    constexpr int len = 6;
    std::vector<FOF_particle_data> pts(len);
    for (int i = 0; i < len; ++i) {
      const double ang = (2.0 * enzo::phys::pi * static_cast<double>(i)) / len;
      pts[i].Pos[0] = 50.0 + 10.0 * std::cos(ang);
      pts[i].Pos[1] = 50.0 + 10.0 * std::sin(ang);
      pts[i].Pos[2] = 50.0;
      pts[i].Vel[0] = pts[i].Vel[1] = pts[i].Vel[2] = Real(0.0);
      pts[i].Mass = Real(1.0);
      pts[i].Type = PARTICLE_TYPE_DARK_MATTER;
    }
    Real pcm[3] = {0}, pcmv[3] = {0}, mtot = 0, mstars = 0, mvir = 0, rvir = 0, pL[3] = {0};
    Real vrms = 0, spin = 0;
    get_properties(D, pts.data(), len, true, pcm, pcmv, &mtot, &mstars, &mvir, &rvir, pL, &vrms,
                   &spin);
    ENZO_TEST_REQUIRE(std::isfinite(pcm[0]) && std::isfinite(pcm[1]) && std::isfinite(pcm[2]));
    ENZO_TEST_REQUIRE(std::isfinite(mtot) && mtot >= Real(0.0));
  }

  // 2. C-R5-6: force_treebuild + force_treeevaluate_potential with close pair & u -> 1.0.
  {
    FOFData D{};
    D.MaxNodes = 64;
    std::vector<FOF_particle_data> pts(4);  // 1-indexed
    std::vector<int> next_idx(4, 0);
    pts[1].Pos[0] = 50.0;
    pts[1].Pos[1] = 50.0;
    pts[1].Pos[2] = 50.0;
    pts[1].Mass = Real(1.0);
    pts[2].Pos[0] = 50.0 + 1.0e-9;  // < 1 float ULP relative to 50.0
    pts[2].Pos[1] = 50.0;
    pts[2].Pos[2] = 50.0;
    pts[2].Mass = Real(1.0);
    pts[3].Pos[0] = 50.0 + 2.7999999;  // u -> 1.0 for epsilon = 1.0
    pts[3].Pos[1] = 50.0;
    pts[3].Pos[2] = 50.0;
    pts[3].Mass = Real(1.0);
    next_idx[1] = 2;
    next_idx[2] = 3;
    next_idx[3] = 0;
    D.P = pts.data();
    D.Index = next_idx.data();
    force_setkernel();
    force_treeallocate(D, D.MaxNodes);
    const int nnodes = force_treebuild(D, 1, 3, Real(0.7));
    ENZO_TEST_REQUIRE(nnodes > 0 && nnodes < D.MaxNodes);
    Real pot = Real(0.0);
    force_treeevaluate_potential(pts[1].Pos, &pot, Real(1.0));
    ENZO_TEST_REQUIRE(std::isfinite(pot));
    force_treefree();
  }

  // 3. Y-R5-2: compute_h2_gamma_eff extreme temperatures & zero density.
  {
    const Real g_hot =
        enzo::eos::compute_h2_gamma_eff(Real(1.0e9), Real(1.0), Real(0.5), Real(5.0 / 3.0));
    const Real expected_hot = Real(1.0) + Real(1.5) / (Real(0.5) * Real(3.5) + Real(1.5));
    ENZO_TEST_REQUIRE(std::isfinite(g_hot));
    ENZO_TEST_NEAR(g_hot, expected_hot, Real(1e3));
    const Real g_zero_t =
        enzo::eos::compute_h2_gamma_eff(Real(0.0), Real(1.0), Real(0.5), Real(5.0 / 3.0));
    const Real g_zero_n =
        enzo::eos::compute_h2_gamma_eff(Real(100.0), Real(0.0), Real(0.0), Real(5.0 / 3.0));
    ENZO_TEST_REQUIRE(std::isfinite(g_zero_t));
    ENZO_TEST_REQUIRE(std::isfinite(g_zero_n));
  }

  // 4. C-R5-8: Legacy MHDCT raw-array adoption into MHDFieldSlab_ / OldMHDFieldSlab_.
  {
    const hydro_method saved_hm_ct = HydroMethod;
    HydroMethod = MHD_Li;
    grid g;
    int dims[3] = {8, 8, 8};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    for (int f = 0; f < 3; ++f) {
      g.MagneticField[f] = new Real[g.MagneticSize[f]];
      g.OldMagneticField[f] = new Real[g.MagneticSize[f]];
      g.ElectricField[f] = new Real[g.ElectricSize[f]];
      std::fill_n(g.MagneticField[f], g.MagneticSize[f], Real(1.0 + f));
      std::fill_n(g.OldMagneticField[f], g.MagneticSize[f], Real(10.0 + f));
      std::fill_n(g.ElectricField[f], g.ElectricSize[f], Real(20.0 + f));
    }
    ENZO_TEST_REQUIRE(g.GetMHDSlabHost() == nullptr);
    g.RequireOnDevice(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                      enzo::target::AccessMode::kReadOnly);
    g.RequireOnHost(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                    enzo::target::AccessMode::kReadOnly);
    ENZO_TEST_REQUIRE(g.GetMHDSlabHost() != nullptr);
    ENZO_TEST_REQUIRE(g.IsSlabOwnedMHDPtr(g.MagneticField[0]));
    ENZO_TEST_REQUIRE(g.IsSlabOwnedMHDPtr(g.ElectricField[2]));
    ENZO_TEST_REQUIRE(g.IsSlabOwnedOldMHDPtr(g.OldMagneticField[1]));
    ENZO_TEST_NEAR(g.MagneticField[2][0], Real(3.0), Real(10));
    ENZO_TEST_NEAR(g.OldMagneticField[1][0], Real(11.0), Real(10));
    ENZO_TEST_NEAR(g.ElectricField[0][0], Real(20.0), Real(10));
    HydroMethod = saved_hm_ct;
  }

#ifdef TRANSFER
  // 5. C-R5-9: DeleteEmissivity repacks BaryonSlab_ preserving contiguity and values.
  {
    const int saved_rt = RadiativeTransfer;
    const int saved_fld = RadiativeTransferFLD;
    RadiativeTransfer = TRUE;
    RadiativeTransferFLD = TRUE;
    grid g;
    int dims[3] = {8, 8, 8};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    int ftypes[3] = {Density, Emissivity0, TotalEnergy};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 3) != FAIL);
    const int gsize = dims[0] * dims[1] * dims[2];
    std::fill_n(g.AccessBaryonField(0), gsize, Real(2.0));
    std::fill_n(g.AccessBaryonField(1), gsize, Real(9.0));
    std::fill_n(g.AccessBaryonField(2), gsize, Real(5.0));
    ENZO_TEST_REQUIRE(g.DeleteEmissivity() == SUCCESS);
    ENZO_TEST_REQUIRE(g.ReturnNumberOfBaryonFields() == 2);
    const int stride = g.GetBaryonFieldStride();
    ENZO_TEST_REQUIRE(g.AccessBaryonField(0) == g.GetBaryonSlabHost());
    ENZO_TEST_REQUIRE(g.AccessBaryonField(1) == g.GetBaryonSlabHost() + stride);
    ENZO_TEST_NEAR(g.AccessBaryonField(0)[0], Real(2.0), Real(10));
    ENZO_TEST_NEAR(g.AccessBaryonField(1)[0], Real(5.0), Real(10));
    RadiativeTransfer = saved_rt;
    RadiativeTransferFLD = saved_fld;
  }

  // 6. C-R5-19: FindSuperSourceByPosition fails cleanly on NULL tree without SIGSEGV.
  {
    SuperSourceEntry *saved_tree = SourceClusteringTree;
    SourceClusteringTree = nullptr;
    FLOAT pos[MAX_DIMENSION] = {0.5, 0.5, 0.5};
    SuperSourceEntry *out = nullptr;
    bool caught = false;
    try {
      FindSuperSourceByPosition(pos, &out, 0);
    } catch (const EnzoFatalException &) {
      caught = true;
    }
    SourceClusteringTree = saved_tree;
    ENZO_TEST_REQUIRE(caught);
  }
#endif

  // 7. C-R5-13: ComputeCRStreaming leaves ghost zones untouched and active cells finite.
  {
    const hydro_method saved_hm_mhd = HydroMethod;
    const int saved_cr = CRModel;
    const int saved_hydro = HydroMethod;
    const Real saved_sf = CRStreamStabilityFactor;
    const Real saved_vf = CRStreamVelocityFactor;
    HydroMethod = MHD_RK;
    CRModel = 1;
    HydroMethod = MHD_RK;
    CRStreamStabilityFactor = Real(10.0);
    CRStreamVelocityFactor = Real(0.1);
    grid g;
    int dims[3] = {10, 10, 10};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    g.SetTimeStep(Real(1.0e-3));
    int ftypes[10] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3,
                      Bfield1, Bfield2,     Bfield3,   PhiField,  CRDensity};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 10) != FAIL);
    const int gsize = dims[0] * dims[1] * dims[2];
    std::fill_n(g.AccessBaryonField(0), gsize, Real(1.0));
    std::fill_n(g.AccessBaryonField(1), gsize, Real(1.0));
    std::fill_n(g.AccessBaryonField(5), gsize, Real(1.0));
    Real *cr = g.AccessBaryonField(9);
    std::fill_n(cr, gsize, Real(1.0));
    // Put distinct sentinel in ghost cell just below GridStartIndex (i=2,j=3,k=3).
    const int ghost_idx = 2 + (3 + 3 * dims[1]) * dims[0];
    cr[ghost_idx] = Real(42.0);
    ENZO_TEST_REQUIRE(g.ComputeCRStreaming() == SUCCESS);
    ENZO_TEST_NEAR(cr[ghost_idx], Real(42.0), Real(10));
    for (int i = 0; i < gsize; ++i) {
      ENZO_TEST_REQUIRE(std::isfinite(cr[i]));
    }
    HydroMethod = saved_hm_mhd;
    CRModel = saved_cr;
    HydroMethod = saved_hydro;
    CRStreamStabilityFactor = saved_sf;
    CRStreamVelocityFactor = saved_vf;
  }

  // 8. C-R5-15: FlagCellsToBeRefinedByShear (OldShearMethod=0) on pure solid-body rotation
  //    and 2D FlagCellsToBeRefinedByResistiveLength.
  {
    const int saved_old_shear = OldShearMethod;
    const Real saved_min_shear = MinimumShearForRefinement;
    const int saved_eos = EOSType;
    const Real saved_gamma = Gamma;
    const int saved_hydro = HydroMethod;
    OldShearMethod = 0;
    MinimumShearForRefinement = Real(0.1);
    EOSType = 0;
    Gamma = Real(5.0 / 3.0);
    HydroMethod = PPM_DirectEuler;
    grid g;
    int dims[3] = {12, 12, 12};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 5) != FAIL);
    Real *rho = g.AccessBaryonField(0);
    Real *te = g.AccessBaryonField(1);
    Real *vx = g.AccessBaryonField(2);
    Real *vy = g.AccessBaryonField(3);
    Real *vz = g.AccessBaryonField(4);
    for (int k = 0; k < dims[2]; ++k) {
      for (int j = 0; j < dims[1]; ++j) {
        const Real y = static_cast<Real>(j) / Real(dims[1]);
        for (int i = 0; i < dims[0]; ++i) {
          const Real x = static_cast<Real>(i) / Real(dims[0]);
          const int idx = i + (j + k * dims[1]) * dims[0];
          rho[idx] = Real(1.0);
          vx[idx] = -y;
          vy[idx] = x;
          vz[idx] = Real(0.0);
          te[idx] = Real(10.0) + Real(0.5) * (vx[idx] * vx[idx] + vy[idx] * vy[idx]);
        }
      }
    }
    g.ClearFlaggingField();
    ENZO_TEST_REQUIRE(g.FlagCellsToBeRefinedByShear() == 0);
    OldShearMethod = saved_old_shear;
    MinimumShearForRefinement = saved_min_shear;
    EOSType = saved_eos;
    Gamma = saved_gamma;
    HydroMethod = saved_hydro;
  }
  {
    const hydro_method saved_hm_mhd = HydroMethod;
    const int saved_hydro = HydroMethod;
    const Real saved_rfac = RefineByResistiveLengthSafetyFactor;
    HydroMethod = MHD_RK;
    HydroMethod = MHD_RK;
    RefineByResistiveLengthSafetyFactor = Real(10.0);
    grid g;
    int dims[3] = {12, 12, 1};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(2, dims, left, right, 0);
    int ftypes[9] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3,
                     Bfield1, Bfield2,     Bfield3,   PhiField};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 9) != FAIL);
    const int gsize = dims[0] * dims[1];
    std::fill_n(g.AccessBaryonField(0), gsize, Real(1.0));
    std::fill_n(g.AccessBaryonField(1), gsize, Real(1.0));
    Real *by = g.AccessBaryonField(6);
    for (int j = 0; j < dims[1]; ++j) {
      for (int i = 0; i < dims[0]; ++i) {
        by[i + j * dims[0]] = (i >= 6) ? Real(1.0) : Real(-1.0);
      }
    }
    g.ClearFlaggingField();
    ENZO_TEST_REQUIRE(g.FlagCellsToBeRefinedByResistiveLength() > 0);
    HydroMethod = saved_hm_mhd;
    HydroMethod = saved_hydro;
    RefineByResistiveLengthSafetyFactor = saved_rfac;
  }

  // 9. C-R5-20: InitializeHM12Photorates handles trailing blank/comment lines & rejects empty file.
  {
    char cwd_buf[512] = {0};
    ENZO_TEST_REQUIRE(getcwd(cwd_buf, sizeof(cwd_buf)) != nullptr);
    char tmp_dir[128] = {0};
    std::snprintf(tmp_dir, sizeof(tmp_dir), "/tmp/enzo_hm12_r5_%ld", static_cast<long>(getpid()));
    ENZO_TEST_REQUIRE(mkdir(tmp_dir, 0755) == 0);
    ENZO_TEST_REQUIRE(chdir(tmp_dir) == 0);
    {
      FILE *fp = std::fopen("hm12_photorates.dat", "w");
      ENZO_TEST_REQUIRE(fp != nullptr);
      std::fprintf(fp, "# header comment\n");
      std::fprintf(fp, "0.0 1e-12 1e-12 1e-12 1e-12 1e-14 1e-14 1e-14\n");
      std::fprintf(fp, "1.5 2e-12 2e-12 2e-12 2e-12 2e-14 2e-14 2e-14\n");
      std::fprintf(fp, "\n# trailing comment\n   \n");
      std::fclose(fp);
    }
    ENZO_TEST_REQUIRE(InitializeHM12Photorates() == SUCCESS);
    ENZO_TEST_REQUIRE(RateData.HM12NumberOfRedshiftBins == 2);
    ENZO_TEST_NEAR(RateData.HM12RedshiftLo, Real(0.0), Real(10));
    ENZO_TEST_NEAR(RateData.HM12RedshiftHi, Real(1.5), Real(10));
    {
      FILE *fp = std::fopen("hm12_photorates.dat", "w");
      ENZO_TEST_REQUIRE(fp != nullptr);
      std::fprintf(fp, "# only comments\n\n");
      std::fclose(fp);
    }
    bool caught_empty = false;
    try {
      InitializeHM12Photorates();
    } catch (const EnzoFatalException &) {
      caught_empty = true;
    }
    ENZO_TEST_REQUIRE(caught_empty);
    std::remove("hm12_photorates.dat");
    ENZO_TEST_REQUIRE(chdir(cwd_buf) == 0);
    rmdir(tmp_dir);
  }

  // 10. C-R5-14: SGS_AddEMF_scale_similarity Galilean invariance when SGScoeffSSemf != 1.0.
  {
    const int saved_sgs = UseSGSModel;
    const Real saved_coeff = SGScoeffSSemf;
    const int saved_mixed = SGSNeedMixedFilteredQuantities;
    const hydro_method saved_hm_mhd = HydroMethod;
    const int saved_hydro = HydroMethod;
    const Real saved_fw = SGSFilterWidth;
    const int saved_fstencil = SGSFilterStencil;
    const Real saved_fweights[4] = {SGSFilterWeights[0], SGSFilterWeights[1], SGSFilterWeights[2],
                                    SGSFilterWeights[3]};
    UseSGSModel = 1;
    SGScoeffSSemf = Real(0.5);
    SGSNeedMixedFilteredQuantities = 1;
    HydroMethod = MHD_RK;
    HydroMethod = MHD_RK;
    SGSFilterWidth = Real(2.0);
    SGSFilterStencil = 3;
    SGSFilterWeights[0] = Real(0.5);
    SGSFilterWeights[1] = Real(0.25);
    SGSFilterWeights[2] = Real(0.0);
    SGSFilterWeights[3] = Real(0.0);
    grid g;
    int dims[3] = {10, 10, 10};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    int ftypes[9] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3,
                     Bfield1, Bfield2,     Bfield3,   PhiField};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 9) != FAIL);
    const int gsize = dims[0] * dims[1] * dims[2];
    std::fill_n(g.AccessBaryonField(0), gsize, Real(1.0));
    std::fill_n(g.AccessBaryonField(1), gsize, Real(10.0));
    std::fill_n(g.AccessBaryonField(2), gsize, Real(1.0));
    std::fill_n(g.AccessBaryonField(3), gsize, Real(2.0));
    std::fill_n(g.AccessBaryonField(4), gsize, Real(3.0));
    std::fill_n(g.AccessBaryonField(5), gsize, Real(0.5));
    std::fill_n(g.AccessBaryonField(6), gsize, Real(-0.25));
    std::fill_n(g.AccessBaryonField(7), gsize, Real(0.75));
    ENZO_TEST_REQUIRE(g.SGSUtil_FilterFields() == SUCCESS);
    ENZO_TEST_REQUIRE(g.SGSUtil_ComputeMixedFilteredQuantities() == SUCCESS);
    std::vector<Real> emf0(gsize, Real(0.0)), emf1(gsize, Real(0.0)), emf2(gsize, Real(0.0));
    Real *emf[3] = {emf0.data(), emf1.data(), emf2.data()};
    g.SGS_AddEMF_scale_similarity(emf);
    const Real sgs_tol = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-12);
    for (int k = 3; k <= 6; ++k) {
      for (int j = 3; j <= 6; ++j) {
        for (int i = 3; i <= 6; ++i) {
          const int idx = i + (j + k * dims[1]) * dims[0];
          ENZO_TEST_REQUIRE(std::fabs(emf0[idx]) < sgs_tol);
          ENZO_TEST_REQUIRE(std::fabs(emf1[idx]) < sgs_tol);
          ENZO_TEST_REQUIRE(std::fabs(emf2[idx]) < sgs_tol);
        }
      }
    }
    UseSGSModel = saved_sgs;
    SGScoeffSSemf = saved_coeff;
    SGSNeedMixedFilteredQuantities = saved_mixed;
    HydroMethod = saved_hm_mhd;
    HydroMethod = saved_hydro;
    SGSFilterWidth = saved_fw;
    SGSFilterStencil = saved_fstencil;
    for (int wi = 0; wi < 4; ++wi) {
      SGSFilterWeights[wi] = saved_fweights[wi];
    }
  }

  std::printf("  [PASS] test_round5_regressions\n");
}

void test_round6_regressions() {
#ifdef TRANSFER
  // 1. C-R6-1: DeleteEmissivity with sparse NULL slot after Emissivity0 must not crash.
  {
    const int saved_rt = RadiativeTransfer;
    const int saved_fld = RadiativeTransferFLD;
    RadiativeTransfer = TRUE;
    RadiativeTransferFLD = TRUE;
    grid g;
    int dims[3] = {6, 6, 6};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    int ftypes[4] = {Density, Emissivity0, TotalEnergy, Velocity1};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 4) != FAIL);
    const int gsize = dims[0] * dims[1] * dims[2];
    std::fill_n(g.AccessBaryonField(0), gsize, Real(2.0));
    std::fill_n(g.AccessBaryonField(1), gsize, Real(9.0));
    std::fill_n(g.AccessBaryonField(3), gsize, Real(7.0));
    // Simulate sparse NULL slot in between Emissivity0 and Velocity1.
    g.FreeBaryonFieldSlot(2);
    ENZO_TEST_REQUIRE(g.DeleteEmissivity() == SUCCESS);
    ENZO_TEST_REQUIRE(g.ReturnNumberOfBaryonFields() == 3);
    ENZO_TEST_NEAR(g.AccessBaryonField(0)[0], Real(2.0), Real(10));
    ENZO_TEST_NEAR(g.AccessBaryonField(2)[0], Real(7.0), Real(10));
    RadiativeTransfer = saved_rt;
    RadiativeTransferFLD = saved_fld;
  }

  // 2. C-R6-3: FindSuperSourceByPosition overload 1 uses live SourceClusteringTree
  //    and never returns negative INT_UNDEFINED for terminal leaves when Radius == 0.
  {
    SuperSourceEntry *saved_new = SourceClusteringTree;
    SuperSourceEntry *saved_old = OldSourceClusteringTree;
    const Real saved_merge = RadiativeTransferPhotonMergeRadius;
    RadiativeTransferPhotonMergeRadius = Real(1.0);
    SuperSourceEntry root{};
    SuperSourceEntry leaf0{};
    SuperSourceEntry leaf1{};
    root.LeafID = 0;
    root.Position[0] = FLOAT(0.5);
    root.ClusteringRadius = Real(0.5);
    root.ParentSource = NULL;
    root.ChildSource[0] = &leaf0;
    root.ChildSource[1] = &leaf1;
    leaf0.LeafID = INT_UNDEFINED;
    leaf0.ClusteringRadius = Real(0.0);
    leaf0.ParentSource = &root;
    leaf1.LeafID = INT_UNDEFINED;
    leaf1.ClusteringRadius = Real(0.0);
    leaf1.ParentSource = &root;
    SourceClusteringTree = &root;
    OldSourceClusteringTree = NULL;
    FLOAT spos[MAX_DIMENSION] = {FLOAT(0.2), FLOAT(0.5), FLOAT(0.5)};
    std::int32_t out_id = -999;
    ENZO_TEST_REQUIRE(FindSuperSourceByPosition(spos, FLOAT(0.0), out_id) == SUCCESS);
    ENZO_TEST_REQUIRE(out_id == 0);
    SourceClusteringTree = saved_new;
    OldSourceClusteringTree = saved_old;
    RadiativeTransferPhotonMergeRadius = saved_merge;
  }

  // 3. C-R6-19: Star::ComputePhotonRates packs LW into slot 1 when Helium ionization is off
  //    and !RadiativeTransferOpticallyThinH2 while preserving slot 3.
  {
    const int saved_opt_thin = RadiativeTransferOpticallyThinH2;
    const int saved_h_only = RadiativeTransferHydrogenOnly;
    const int saved_he_pop2 = StarClusterHeliumIonization;
    const int saved_ms = MultiSpecies;
    const double saved_lum = StarClusterIonizingLuminosity;
    RadiativeTransferOpticallyThinH2 = FALSE;
    RadiativeTransferHydrogenOnly = TRUE;
    StarClusterHeliumIonization = FALSE;
    MultiSpecies = 2;
    StarClusterIonizingLuminosity = 1.0e46;
    const FLOAT p0[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
    const Real z3[3] = {Real(0.0), Real(0.0), Real(0.0)};
    Star s;
    s.LoadFromPODFields(nullptr, /*id=*/1, PopII, /*fb_flag=*/0, /*lvl=*/0, /*gid=*/0, p0, z3, z3,
                        z3, Real(100.0), Real(100.0), Real(0.0), Real(0.0), Real(0.0), Real(1.0),
                        Real(0.0), Real(0.0), Real(0.0), /*added_emis=*/true, 0, nullptr, nullptr);
    ENZO_TEST_REQUIRE(s.ReturnEmissivityFlag() == true);  // Y-R6-4
    int nbins = 0;
    Real E[MAX_ENERGY_BINS] = {0};
    double Q[MAX_ENERGY_BINS] = {0};
    ENZO_TEST_REQUIRE(s.ComputePhotonRates(Real(1.0), nbins, E, Q) == SUCCESS);
    ENZO_TEST_REQUIRE(nbins == 2);
    ENZO_TEST_NEAR(E[1], Real(12.8), Real(10));
    ENZO_TEST_REQUIRE(Q[1] > 0.0);
    ENZO_TEST_NEAR(Q[1], Q[3], 10.0);
    RadiativeTransferOpticallyThinH2 = saved_opt_thin;
    RadiativeTransferHydrogenOnly = saved_h_only;
    StarClusterHeliumIonization = saved_he_pop2;
    MultiSpecies = saved_ms;
    StarClusterIonizingLuminosity = saved_lum;
  }
#endif

  // 4. C-R6-4: EnsureBaryonSlabCapacity preserves slab ownership on dynamic field append.
  {
    grid g;
    int dims[3] = {4, 4, 4};
    FLOAT left[3] = {0.0, 0.0, 0.0};
    FLOAT right[3] = {1.0, 1.0, 1.0};
    g.SetProcessorNumber(MyProcessorNumber);
    g.PrepareGrid(3, dims, left, right, 0);
    int ftypes[1] = {Density};
    ENZO_TEST_REQUIRE(g.AddFields(ftypes, 1) != FAIL);
    const int gsize = dims[0] * dims[1] * dims[2];
    std::fill_n(g.AccessBaryonField(0), gsize, Real(3.0));
    g.EnsureBaryonSlabCapacity(2, gsize, 1);
    ENZO_TEST_REQUIRE(g.IsSlabOwnedBaryonPtr(g.AccessBaryonField(0)));
    ENZO_TEST_REQUIRE(g.IsSlabOwnedBaryonPtr(g.AccessBaryonField(1)));
    ENZO_TEST_NEAR(g.AccessBaryonField(0)[0], Real(3.0), Real(10));
  }

  // 5. C-R6-7: compute_h2_gamma_eff safe at ultra-high T (FP32 x -> 0), num_dens == 0, Gamma == 1.
  {
    const Real g_hi =
        enzo::eos::compute_h2_gamma_eff(Real(1.0e11), Real(1.0), Real(1.0), Real(5.0 / 3.0));
    ENZO_TEST_REQUIRE(std::isfinite(g_hi));
    ENZO_TEST_REQUIRE(g_hi > Real(1.0) && g_hi < Real(2.0));
    const Real g_z =
        enzo::eos::compute_h2_gamma_eff(Real(1000.0), Real(0.0), Real(1.0), Real(5.0 / 3.0));
    ENZO_TEST_NEAR(g_z, Real(5.0 / 3.0), Real(10));
    const Real g_iso =
        enzo::eos::compute_h2_gamma_eff(Real(1000.0), Real(1.0), Real(1.0), Real(1.0));
    ENZO_TEST_NEAR(g_iso, Real(1.0), Real(10));
  }

  // 6. C-R6-12: power_of_2 ABI matches int under both Int32 and Int64.
  {
    int v1 = 1, v8 = 8, v6 = 6, v0 = 0;
    ENZO_TEST_REQUIRE(FORTRAN_NAME(power_of_2)(&v1) == 0);
    ENZO_TEST_REQUIRE(FORTRAN_NAME(power_of_2)(&v8) == 0);
    ENZO_TEST_REQUIRE(FORTRAN_NAME(power_of_2)(&v6) == 1);
    ENZO_TEST_REQUIRE(FORTRAN_NAME(power_of_2)(&v0) == -1);
  }

  // 7. C-R6-14: prolong_tsc 1D/2D partition of unity and smooth nsmooth=3 constant preservation.
  {
    std::vector<Real> src1d(8, Real(3.5));
    std::vector<Real> dst1d(8, Real(0.0));
    int ndim = 1, s1 = 8, s2 = 1, s3 = 1, d1 = 8, d2 = 1, d3 = 1;
    int st1 = 2, st2 = 0, st3 = 0, r1 = 2, r2 = 1, r3 = 1;
    FORTRAN_NAME(prolong_tsc)(src1d.data(), dst1d.data(), &ndim, &s1, &s2, &s3, &d1, &d2, &d3, &st1,
                              &st2, &st3, &r1, &r2, &r3);
    for (int i = 0; i < d1; ++i) {
      ENZO_TEST_NEAR(dst1d[i], Real(3.5), Real(100));
    }

    std::vector<Real> src2d(8 * 8, Real(2.25));
    std::vector<Real> dst2d(8 * 8, Real(0.0));
    ndim = 2;
    s2 = 8;
    d2 = 8;
    st2 = 2;
    r2 = 2;
    FORTRAN_NAME(prolong_tsc)(src2d.data(), dst2d.data(), &ndim, &s1, &s2, &s3, &d1, &d2, &d3, &st1,
                              &st2, &st3, &r1, &r2, &r3);
    for (int i = 0; i < d1 * d2; ++i) {
      ENZO_TEST_NEAR(dst2d[i], Real(2.25), Real(100));
    }

    std::vector<Real> sm(12, Real(4.0));
    int ns = 3, sm_dim = 12, one = 1, sm_ndim = 1;
    FORTRAN_NAME(smooth)(sm.data(), sm.data(), sm.data(), &sm_ndim, &sm_dim, &one, &one, &ns);
    for (int i = 1; i < sm_dim; ++i) {
      ENZO_TEST_NEAR(sm[i], Real(4.0), Real(100));
    }
  }

  std::printf("  [PASS] test_round6_regressions\n");
}

void test_rt_hm_h2ii_field_gating() {
  const int saved_ms = MultiSpecies;
  const int saved_rt = RadiativeTransfer;
  const int saved_fld = RadiativeTransferFLD;
  const int saved_pt = ProblemType;
  const int saved_ap = EnabledActiveParticlesCount;
  const int saved_honly = RadiativeTransferHydrogenOnly;
#ifdef TRANSFER
  const int saved_ot = RadiativeTransferOpticallyThinH2;
  const int saved_h2ii = RadiativeTransferH2IIDiss;
#endif

  // 1. Predicate matrix across RT modes and source configurations.
  MultiSpecies = 3;
  RadiativeTransfer = TRUE;
  RadiativeTransferFLD = FALSE;
  RadiativeTransferHydrogenOnly = FALSE;
  ProblemType = 30;
  EnabledActiveParticlesCount = 0;
#ifdef TRANSFER
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferH2IIDiss = TRUE;
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsH2IIRadiationField());

  // Ray-traced LW/IR: both fields needed when H2IIDiss=1; only HM when H2IIDiss=0.
  RadiativeTransferOpticallyThinH2 = FALSE;
  ENZO_TEST_REQUIRE(enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(enzo::rt::NeedsH2IIRadiationField());
  RadiativeTransferH2IIDiss = FALSE;
  ENZO_TEST_REQUIRE(enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsH2IIRadiationField());

  // ProblemType == 50 (PhotonTestMultiFrequency/OT) and active particles still need them.
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferH2IIDiss = TRUE;
  ProblemType = 50;
  ENZO_TEST_REQUIRE(enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(enzo::rt::NeedsH2IIRadiationField());
  ProblemType = 30;
  EnabledActiveParticlesCount = 1;
  ENZO_TEST_REQUIRE(enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(enzo::rt::NeedsH2IIRadiationField());
  EnabledActiveParticlesCount = 0;

  // FLD-only or MultiSpecies <= 1 never need kphHM / kdissH2II.
  RadiativeTransferOpticallyThinH2 = FALSE;
  RadiativeTransfer = FALSE;
  RadiativeTransferFLD = 2;
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsH2IIRadiationField());
  RadiativeTransfer = TRUE;
  RadiativeTransferFLD = FALSE;
  MultiSpecies = 1;
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsH2IIRadiationField());

  // 2. Grid lookup, zeroing, and finalization safely tolerate absent HM_kph / H2II_kdiss.
  MultiSpecies = 2;
  RadiativeTransfer = TRUE;
  RadiativeTransferFLD = FALSE;
  RadiativeTransferHydrogenOnly = FALSE;
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferH2IIDiss = TRUE;
  ProblemType = 30;
  EnabledActiveParticlesCount = 0;

  grid g;
  int dims[3] = {4, 4, 4};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(3, dims, left, right, 0);
  int types_to_add[15] = {Density,     ElectronDensity, HIDensity, HIIDensity, HeIDensity,
                          HeIIDensity, HeIIIDensity,    HMDensity, H2IDensity, H2IIDensity,
                          kphHI,       PhotoGamma,      kphHeI,    kphHeII,    kdissH2I};
  ENZO_TEST_REQUIRE(g.AddFields(types_to_add, 15) == SUCCESS);

  int kphHI_n = 0, gamma_n = 0, kphHeI_n = 0, kphHeII_n = 0, kdissH2I_n = 0, kphHM_n = 0,
      kdissH2II_n = 0;
  ENZO_TEST_REQUIRE(g.IdentifyRadiativeTransferFields(kphHI_n, gamma_n, kphHeI_n, kphHeII_n,
                                                      kdissH2I_n, kphHM_n, kdissH2II_n) == SUCCESS);
  ENZO_TEST_REQUIRE(kphHI_n == 10 && gamma_n == 11 && kphHeI_n == 12 && kphHeII_n == 13 &&
                    kdissH2I_n == 14);
  ENZO_TEST_REQUIRE(kphHM_n == -1 && kdissH2II_n == -1);

  // InitializeRadiativeTransferFields and FinalizeRadiationFields must not access BaryonField[-1].
  const int gsize = dims[0] * dims[1] * dims[2];
  std::fill_n(g.AccessBaryonField(0), gsize, Real(1.0));
  std::fill_n(g.AccessBaryonField(2), gsize, Real(0.76));
  std::fill_n(g.AccessBaryonField(4), gsize, Real(0.24));
  std::fill_n(g.AccessBaryonField(5), gsize, Real(1.0e-4));
  std::fill_n(g.AccessBaryonField(8), gsize, Real(1.0e-5));
  std::fill_n(g.AccessBaryonField(kphHI_n), gsize, Real(42.0));
  ENZO_TEST_REQUIRE(g.InitializeRadiativeTransferFields() == SUCCESS);
  ENZO_TEST_NEAR(g.AccessBaryonField(kphHI_n)[0], Real(0.0), Real(10));
  ENZO_TEST_REQUIRE(g.FinalizeRadiationFields() == SUCCESS);

  // When ray-traced LW/IR is required, missing HM_kph/H2II_kdiss must still fail loudly.
  RadiativeTransferOpticallyThinH2 = FALSE;
  bool threw = false;
  try {
    g.IdentifyRadiativeTransferFields(kphHI_n, gamma_n, kphHeI_n, kphHeII_n, kdissH2I_n, kphHM_n,
                                      kdissH2II_n);
  } catch (const EnzoFatalException &) {
    threw = true;
  }
  ENZO_TEST_REQUIRE(threw);
#else
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsHMRadiationField());
  ENZO_TEST_REQUIRE(!enzo::rt::NeedsH2IIRadiationField());
#endif

  MultiSpecies = saved_ms;
  RadiativeTransfer = saved_rt;
  RadiativeTransferFLD = saved_fld;
  ProblemType = saved_pt;
  EnabledActiveParticlesCount = saved_ap;
  RadiativeTransferHydrogenOnly = saved_honly;
#ifdef TRANSFER
  RadiativeTransferOpticallyThinH2 = saved_ot;
  RadiativeTransferH2IIDiss = saved_h2ii;
#endif
  std::printf("  [PASS] test_rt_hm_h2ii_field_gating\n");
}

void test_hd_rk_radiation_pressure_cfl_batched() {
#ifdef TRANSFER
  const int saved_hydro = HydroMethod;
  const int saved_de = DualEnergyFormalism;
  const int saved_rt = RadiativeTransfer;
  const int saved_rp = RadiationPressure;
  const int saved_ms = MultiSpecies;
  const int saved_sg = SelfGravity;
  const int saved_cc = ComovingCoordinates;
  const int saved_eos_type = EOSType;
  const int saved_cr = CRModel;
  const int saved_pf = PressureFree;
  const int saved_gz = NumberOfGhostZones;
  const FLOAT saved_dle[3] = {DomainLeftEdge[0], DomainLeftEdge[1], DomainLeftEdge[2]};
  const FLOAT saved_dre[3] = {DomainRightEdge[0], DomainRightEdge[1], DomainRightEdge[2]};
  const auto saved_mode = enzo::target::device_mode();

  HydroMethod = HD_RK;
  DualEnergyFormalism = 1;
  RadiativeTransfer = TRUE;
  RadiationPressure = TRUE;
  MultiSpecies = 0;
  SelfGravity = 0;
  ComovingCoordinates = 0;
  EOSType = 0;
  CRModel = 0;
  PressureFree = 0;
  NumberOfGhostZones = 3;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }

  grid g;
  g.SetProcessorNumber(MyProcessorNumber);
  int dims[3] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                 8 + 2 * NumberOfGhostZones};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);

  int ftypes[9] = {Density,   TotalEnergy,  InternalEnergy, Velocity1,   Velocity2,
                   Velocity3, RadPressure0, RadPressure1,   RadPressure2};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 9) == SUCCESS);

  const int gsize = dims[0] * dims[1] * dims[2];
  std::fill_n(g.AccessBaryonField(0), gsize, Real(1.0));
  std::fill_n(g.AccessBaryonField(1), gsize, Real(1.0));
  std::fill_n(g.AccessBaryonField(2), gsize, Real(1.0));
  for (int f = 3; f < 9; ++f) {
    std::fill_n(g.AccessBaryonField(f), gsize, Real(0.0));
  }

  // Active cell radiation-pressure acceleration (dominates hydro CFL dt ~ 0.038).
  const Real a_rad_active = Real(400.0);
  const int act_idx = (4 * dims[1] + 5) * dims[0] + 6;
  g.AccessBaryonField(7)[act_idx] = a_rad_active;
  // Huge ghost-zone value must be ignored even though HD_RK sweeps full_grid for hydro CFL.
  g.AccessBaryonField(6)[0] = Real(1.0e8);
  g.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);

  const Real dx = Real(1.0 / 8.0);
  const Real expected_rpres_dt = Real(0.5) * enzo::sqrt(dx / (a_rad_active + tiny_number));
  const Real dt_single = g.ComputeTimeStep();
  ENZO_TEST_NEAR(dt_single, expected_rpres_dt, Real(32.0));

  HierarchyEntry he{};
  he.GridData = &g;
  HierarchyEntry *grids[1] = {&he};

  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  const Real dt_batch_cpu = grid::ComputeTimeStepBatched(grids, 1, 0);
  ENZO_TEST_NEAR(dt_batch_cpu, expected_rpres_dt, Real(32.0));

  enzo::target::initialize_device_runtime(MyProcessorNumber);
  const Real dt_batch_auto = grid::ComputeTimeStepBatched(grids, 1, 0);
  ENZO_TEST_NEAR(dt_batch_auto, expected_rpres_dt, Real(32.0));

  enzo::target::set_device_mode(saved_mode);
  HydroMethod = saved_hydro;
  DualEnergyFormalism = saved_de;
  RadiativeTransfer = saved_rt;
  RadiationPressure = saved_rp;
  MultiSpecies = saved_ms;
  SelfGravity = saved_sg;
  ComovingCoordinates = saved_cc;
  EOSType = saved_eos_type;
  CRModel = saved_cr;
  PressureFree = saved_pf;
  NumberOfGhostZones = saved_gz;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = saved_dle[d];
    DomainRightEdge[d] = saved_dre[d];
  }
#endif
  std::printf("  [PASS] test_hd_rk_radiation_pressure_cfl_batched\n");
}

void test_zeus_s2b_tag_and_lw_step_state() {
  // 1. kParentBoundary lives in EnzoMpiTags.h strictly below kSendPartFieldBase.
  static_assert(enzo::mpi::Tag::kParentBoundary < enzo::mpi::Tag::kSendPartFieldBase,
                "kParentBoundary must precede kSendPartFieldBase in EnzoMpiTags.h");

  // 2. Zeus_Hydro + SecondOrderB prolongation must honor Zeus face-stagger shifts
  //    (0 for cell-centered Density/TotalEnergy, 1/2/3 for X/Y/Z Velocity1..3) rather than
  //    applying SecondOrderB's Y-face shift (posflag = 2) to all fields.
  {
    const hydro_method saved_hm = HydroMethod;
    const interpolation_type saved_im = InterpolationMethod;
    const int saved_gz = NumberOfGhostZones;
    const int saved_rb = RefineBy;
    const auto saved_mode = enzo::target::device_mode();

    NumberOfGhostZones = 3;
    RefineBy = 2;
    HydroMethod = Zeus_Hydro;

    auto run_prolong = [&](interpolation_type im, bool use_batch, bool cpu_only,
                           std::vector<Real> out_fields[5]) {
      InterpolationMethod = im;
      if (cpu_only) {
        enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
      } else {
        enzo::target::initialize_device_runtime(MyProcessorNumber);
      }

      grid parent, child;
      parent.SetProcessorNumber(MyProcessorNumber);
      child.SetProcessorNumber(MyProcessorNumber);
      int pdims[3] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                      16 + 2 * NumberOfGhostZones};
      int cdims[3] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                      8 + 2 * NumberOfGhostZones};
      FLOAT ple[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
      FLOAT pre[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
      FLOAT cle[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
      FLOAT cre[3] = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
      parent.PrepareGrid(3, pdims, ple, pre, 0);
      child.PrepareGrid(3, cdims, cle, cre, 0);
      parent.SetTime(FLOAT(0.5));
      child.SetTime(FLOAT(0.5));

      int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
      ENZO_TEST_REQUIRE(parent.AddFields(ftypes, 5) == SUCCESS);
      ENZO_TEST_REQUIRE(child.AddFields(ftypes, 5) == SUCCESS);

      // Strictly positive linear gradients across all 3 axes (large Y gradient catches any
      // spurious Y-face SecondOrderB shift on cell-centered or X/Z-staggered fields).
      for (int k = 0; k < pdims[2]; ++k) {
        const Real z = static_cast<Real>(parent.GetCellLeftEdge(2, k) +
                                         FLOAT(0.5) * parent.GetCellWidth(2, k));
        const Real zf = static_cast<Real>(parent.GetCellLeftEdge(2, k));
        for (int j = 0; j < pdims[1]; ++j) {
          const Real y = static_cast<Real>(parent.GetCellLeftEdge(1, j) +
                                           FLOAT(0.5) * parent.GetCellWidth(1, j));
          const Real yf = static_cast<Real>(parent.GetCellLeftEdge(1, j));
          for (int i = 0; i < pdims[0]; ++i) {
            const Real x = static_cast<Real>(parent.GetCellLeftEdge(0, i) +
                                             FLOAT(0.5) * parent.GetCellWidth(0, i));
            const Real xf = static_cast<Real>(parent.GetCellLeftEdge(0, i));
            const int idx = (k * pdims[1] + j) * pdims[0] + i;
            parent.AccessBaryonField(0)[idx] = Real(10.0) + Real(2.0) * x + Real(8.0) * y + z;
            parent.AccessBaryonField(1)[idx] = Real(20.0) + Real(3.0) * x + Real(9.0) * y + z;
            parent.AccessBaryonField(2)[idx] = Real(5.0) + Real(4.0) * xf + Real(7.0) * y + z;
            parent.AccessBaryonField(3)[idx] = Real(6.0) + Real(2.0) * x + Real(6.0) * yf + z;
            parent.AccessBaryonField(4)[idx] = Real(7.0) + Real(2.0) * x + Real(5.0) * y + zf;
          }
        }
      }
      const int csize = child.GetGridSize();
      for (int f = 0; f < 5; ++f) {
        std::fill_n(child.AccessBaryonField(f), csize, Real(-1.0));
      }
      parent.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
      child.MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);

      if (use_batch) {
        HierarchyEntry hp{}, hc{};
        hp.GridData = &parent;
        hc.GridData = &child;
        hc.ParentGrid = &hp;
        HierarchyEntry *grids[1] = {&hc};
        int local_idx[1] = {0};
        ENZO_TEST_REQUIRE(grid::InterpolateBoundaryFromParentBatch(grids, local_idx, 1) == SUCCESS);
      } else {
        ENZO_TEST_REQUIRE(child.InterpolateBoundaryFromParent(&parent) == SUCCESS);
      }
      child.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      for (int f = 0; f < 5; ++f) {
        out_fields[f].assign(child.AccessBaryonField(f), child.AccessBaryonField(f) + csize);
      }
    };

    std::vector<Real> ref_s2a[5], got_s2b_single[5], got_s2b_batch_cpu[5], got_s2b_batch_auto[5];
    run_prolong(SecondOrderA, /*use_batch=*/false, /*cpu_only=*/true, ref_s2a);
    run_prolong(SecondOrderB, /*use_batch=*/false, /*cpu_only=*/true, got_s2b_single);
    run_prolong(SecondOrderB, /*use_batch=*/true, /*cpu_only=*/true, got_s2b_batch_cpu);
    run_prolong(SecondOrderB, /*use_batch=*/true, /*cpu_only=*/false, got_s2b_batch_auto);

    for (int f = 0; f < 5; ++f) {
      ENZO_TEST_REQUIRE(ref_s2a[f].size() == got_s2b_single[f].size());
      for (std::size_t idx = 0; idx < ref_s2a[f].size(); ++idx) {
        if (ref_s2a[f][idx] > Real(0.0)) {
          ENZO_TEST_NEAR(got_s2b_single[f][idx], ref_s2a[f][idx], Real(32.0));
          ENZO_TEST_NEAR(got_s2b_batch_cpu[f][idx], ref_s2a[f][idx], Real(32.0));
          ENZO_TEST_NEAR(got_s2b_batch_auto[f][idx], ref_s2a[f][idx], Real(32.0));
        }
      }
    }

    enzo::target::set_device_mode(saved_mode);
    HydroMethod = saved_hm;
    InterpolationMethod = saved_im;
    NumberOfGhostZones = saved_gz;
    RefineBy = saved_rb;
  }

  // 3. Early no-op returns in EvolvePhotons (such as the terminal GridTime == PhotonTime
  //    iteration in RestartPhotons) must NOT reset the LW completion skip flag.
#ifdef TRANSFER
  {
    const int saved_rt = RadiativeTransfer;
    const int saved_ot = RadiativeTransferOpticallyThinH2;
    const FLOAT saved_pt = PhotonTime;
    const Real saved_dtp = dtPhoton;

    TopGridData md{};
    SetDefaultGlobalValues(md);
    md.Time = FLOAT(1.25);
    RadiativeTransfer = TRUE;
    RadiativeTransferOpticallyThinH2 = TRUE;
    PhotonTime = md.Time;
    dtPhoton = Real(0.1);

    LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    LevelHierarchyEntry l1_dummy{};
    enzo::rt::notify_evolve_photons_lw_completed(/*lw_populated_this_call=*/true,
                                                 /*problem_type=*/30,
                                                 /*has_max_depth_grids=*/false);
    ENZO_TEST_REQUIRE(!enzo::rt::should_run_restart_optically_thin_lw_fallback(
        RadiativeTransferOpticallyThinH2, PhotonTime, md.Time));

    // Guard 4: GridTime <= PhotonTime (terminal RestartPhotons loop check)
    ENZO_TEST_REQUIRE(EvolvePhotons(&md, larr, md.Time, 0, FALSE) == SUCCESS);
    ENZO_TEST_REQUIRE(!enzo::rt::should_run_restart_optically_thin_lw_fallback(
        RadiativeTransferOpticallyThinH2, PhotonTime, md.Time));

    // Guard 3: dtPhoton < 0
    dtPhoton = Real(-1.0);
    ENZO_TEST_REQUIRE(EvolvePhotons(&md, larr, md.Time + FLOAT(1.0), 0, FALSE) == SUCCESS);
    ENZO_TEST_REQUIRE(!enzo::rt::should_run_restart_optically_thin_lw_fallback(
        RadiativeTransferOpticallyThinH2, PhotonTime, md.Time));
    dtPhoton = Real(0.1);

    // Guard 2: LevelArray[level + 1] != NULL && LoopTime
    larr[1] = &l1_dummy;
    ENZO_TEST_REQUIRE(EvolvePhotons(&md, larr, md.Time + FLOAT(1.0), 0, TRUE) == SUCCESS);
    ENZO_TEST_REQUIRE(!enzo::rt::should_run_restart_optically_thin_lw_fallback(
        RadiativeTransferOpticallyThinH2, PhotonTime, md.Time));
    larr[1] = nullptr;

    // Guard 1: !RadiativeTransfer
    RadiativeTransfer = FALSE;
    ENZO_TEST_REQUIRE(EvolvePhotons(&md, larr, md.Time + FLOAT(1.0), 0, FALSE) == SUCCESS);
    ENZO_TEST_REQUIRE(!enzo::rt::should_run_restart_optically_thin_lw_fallback(
        RadiativeTransferOpticallyThinH2, PhotonTime, md.Time));

    enzo::rt::reset_evolve_photons_lw_step_state();
    RadiativeTransfer = saved_rt;
    RadiativeTransferOpticallyThinH2 = saved_ot;
    PhotonTime = saved_pt;
    dtPhoton = saved_dtp;
  }
#endif

  std::printf("  [PASS] test_zeus_s2b_tag_and_lw_step_state\n");
}

ENZO_NOINLINE void restrict_axpy_helper(enzo::RestrictPtr<Real> dst,
                                        enzo::RestrictPtr<const Real> src, Real alpha,
                                        int n) noexcept {
  for (int i = 0; i < n; ++i) {
    dst[i] += alpha * src[i];
  }
}

void test_compiler_timer_staging_and_evolve_helpers() {
  // 1. Compiler attribute & cache-line alignment abstractions (EnzoCompilerAttributes.h).
  static_assert(alignof(enzo::CacheAligned<double>) == enzo::kCacheLineBytes,
                "CacheAligned must enforce 64-byte cache-line alignment");
  struct ENZO_CACHELINE_ALIGNED AlignedTestBlock {
    Real vals[4];
  };
  static_assert(alignof(AlignedTestBlock) == enzo::kCacheLineBytes,
                "ENZO_CACHELINE_ALIGNED must enforce 64-byte alignment");
  Real a[4] = {Real(1.0), Real(2.0), Real(3.0), Real(4.0)};
  const Real b[4] = {Real(0.5), Real(1.0), Real(1.5), Real(2.0)};
  restrict_axpy_helper(a, b, Real(2.0), 4);
  ENZO_TEST_NEAR(a[0], Real(2.0), 4);
  ENZO_TEST_NEAR(a[3], Real(8.0), 4);

  // 2. EvolveLevelHelpers.h Runge-Kutta dispatch predicate & single-source RT cross-sections.
  ENZO_TEST_REQUIRE(IsRungeKuttaHydro(HD_RK, CT_None));
  ENZO_TEST_REQUIRE(IsRungeKuttaHydro(MHD_RK, CT_None));
  ENZO_TEST_REQUIRE(IsRungeKuttaHydro(MHD_Li, CT_UCT_HLL));
  ENZO_TEST_REQUIRE(IsRungeKuttaHydro(MHD_Li, CT_UCT_HLLD));
  ENZO_TEST_REQUIRE(IsRungeKuttaHydro(MHD_Li, CT_FourthOrder));
  ENZO_TEST_REQUIRE(!IsRungeKuttaHydro(MHD_Li, CT_BalsaraSpicer));
  ENZO_TEST_REQUIRE(!IsRungeKuttaHydro(PPM_DirectEuler, CT_None));
  ENZO_TEST_REQUIRE(!IsRungeKuttaHydro(Zeus_Hydro, CT_None));
  ENZO_TEST_NEAR(static_cast<double>(enzo_rt::ComputeH2IICrossSectionCGS(Real(8.0))),
                 3.35485518e-18, 6);
  ENZO_TEST_REQUIRE(static_cast<double>(enzo_rt::ComputeIRCrossSectionCGS(Real(0.5))) == 0.0);
  ENZO_TEST_REQUIRE(static_cast<double>(enzo_rt::ComputeIRCrossSectionCGS(Real(2.0))) > 0.0);

  // 3. EnzoLBTimer.h WallTimer, ScopedAccumTimer, ScopedCallbackTimer, & ScopedCommTimer.
  {
    const enzo::lb::WallTimer inactive_timer(false);
    ENZO_TEST_REQUIRE(!inactive_timer.active());
    ENZO_TEST_REQUIRE(inactive_timer.elapsed() == 0.0);

    const enzo::lb::WallTimer active_timer(true);
    ENZO_TEST_REQUIRE(active_timer.active());
    ENZO_TEST_REQUIRE(active_timer.elapsed() >= 0.0);

    double accum = 1.25;
    {
      enzo::lb::ScopedAccumTimer off_acc(false, accum, 4.0);
    }
    ENZO_TEST_REQUIRE(accum == 1.25);
    {
      enzo::lb::ScopedAccumTimer on_acc(true, accum, 2.0);
    }
    ENZO_TEST_REQUIRE(accum >= 1.25);

    int cb_calls = 0;
    {
      enzo::lb::ScopedCallbackTimer cb_on(true, [&](double dt) {
        ENZO_TEST_REQUIRE(dt >= 0.0);
        ++cb_calls;
      });
    }
    ENZO_TEST_REQUIRE(cb_calls == 1);
    {
      enzo::lb::ScopedCallbackTimer cb_cancelled(true, [&](double) { ++cb_calls; });
      cb_cancelled.cancel();
    }
    ENZO_TEST_REQUIRE(cb_calls == 1);

    enzo::lb5diag::ScopedCommTimer comm_timer(enzo::lb5diag::COMM_EL_STARIF_LOCAL, 0);
  }

  // 4. EnzoDeviceStaging.h upload_all, ScopedDeviceSlab, ScopedTypedStage, POD wire & 3D subbox.
  {
    std::vector<int> v_ints = {3, 6, 9};
    std::vector<Real> v_reals = {Real(1.5), Real(2.5)};
    enzo::staging::StagingPack pack;
    auto [s_i, s_r] = pack.upload_all(0, enzo::target::FieldGroupIndex::kCount, v_ints, v_reals);
    ENZO_TEST_REQUIRE(s_i.count == 3 && s_r.count == 2);
    int out_ints[3] = {0, 0, 0};
    pack.download_into(s_i, out_ints, 3);
    ENZO_TEST_REQUIRE(out_ints[0] == 3 && out_ints[1] == 6 && out_ints[2] == 9);

    const Real h_in[3] = {Real(4.0), Real(-1.0), Real(7.5)};
    auto typed_stg = enzo::staging::ScopedTypedStage<Real>::upload_from(h_in, 3);
    Real h_out[3] = {Real(0.0), Real(0.0), Real(0.0)};
    typed_stg.download_to(h_out, 3);
    ENZO_TEST_NEAR(h_out[0], Real(4.0), 4);
    ENZO_TEST_NEAR(h_out[1], Real(-1.0), 4);
    ENZO_TEST_NEAR(h_out[2], Real(7.5), 4);

    if (enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
      enzo::staging::ScopedDeviceSlab dslab(3 * sizeof(Real), /*zero_fill=*/true);
      ENZO_TEST_REQUIRE(!dslab.empty());
      dslab.upload_from(h_in, 3 * sizeof(Real));
      if (enzo::target::unified_memory_compiled()) {
        dslab.upload_from(dslab.raw(), 3 * sizeof(Real));
        dslab.download_to(dslab.raw(), 3 * sizeof(Real));
      }
      Real slab_out[3] = {};
      dslab.download_to(slab_out, 3 * sizeof(Real));
      ENZO_TEST_NEAR(slab_out[2], Real(7.5), 4);
    }

    enzo::staging::PersistentDeviceBuffer pbuf;
    if (enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
      pbuf.upload(h_in, 3 * sizeof(Real));
      if (enzo::target::unified_memory_compiled()) {
        pbuf.upload(pbuf.raw(), 3 * sizeof(Real));
      }
      ENZO_TEST_REQUIRE(!pbuf.empty());
      pbuf.release();
    }

    std::vector<std::uint8_t> wire;
    enzo::staging::append_pod_bytes<std::int32_t>(wire, 42);
    enzo::staging::append_pod_bytes<double>(wire, 3.125);
    std::size_t cur = 0;
    ENZO_TEST_REQUIRE(enzo::staging::read_pod_bytes<std::int32_t>(wire.data(), cur, wire.size()) ==
                      42);
    ENZO_TEST_REQUIRE(enzo::staging::read_pod_bytes<double>(wire.data(), cur, wire.size()) ==
                      3.125);

    const int dims[3] = {4, 4, 4};
    const int sidx[3] = {1, 1, 1};
    const int adims[3] = {2, 2, 2};
    std::vector<Real> padded(64, Real(0.0));
    for (int k = 0; k < 2; ++k) {
      for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 2; ++i) {
          padded[((1 + k) * 4 + (1 + j)) * 4 + (1 + i)] = Real(10 * k + 3 * j + i + 1);
        }
      }
    }
    Real tight[8] = {};
    enzo::staging::pack_subbox_3d(padded.data(), dims, sidx, adims, tight);
    std::vector<Real> unpacked(64, Real(0.0));
    enzo::staging::unpack_subbox_3d_bytes(reinterpret_cast<const std::uint8_t *>(tight), dims, sidx,
                                          adims, unpacked.data());
    enzo::staging::add_subbox_3d(tight, dims, sidx, adims, unpacked.data());
    for (int idx = 0; idx < 64; ++idx) {
      ENZO_TEST_NEAR(unpacked[idx], Real(2.0) * padded[idx], 4);
    }
    std::uint8_t mask_pad[64] = {};
    const std::uint8_t mask_tight[8] = {1, 0, 2, 4, 0, 8, 1, 3};
    enzo::staging::or_subbox_3d(mask_tight, dims, sidx, adims, mask_pad);
    ENZO_TEST_REQUIRE(mask_pad[(1 * 4 + 1) * 4 + 1] == 1);
    ENZO_TEST_REQUIRE(mask_pad[(2 * 4 + 2) * 4 + 2] == 3);

    // Empty-dimension and null-pointer early-return safety on host and device 3D sub-box helpers.
    const int zero_dims[3] = {0, 2, 2};
    enzo::staging::pack_subbox_3d<Real>(nullptr, dims, sidx, adims, tight);
    enzo::staging::pack_subbox_3d(padded.data(), dims, sidx, zero_dims, tight);
    enzo::staging::unpack_subbox_3d_bytes<Real>(nullptr, dims, sidx, adims, unpacked.data());
    enzo::staging::unpack_subbox_3d_bytes(reinterpret_cast<const std::uint8_t *>(tight), dims, sidx,
                                          zero_dims, unpacked.data());
    enzo::staging::add_subbox_3d<Real>(nullptr, dims, sidx, adims, unpacked.data());
    enzo::staging::add_subbox_3d(tight, dims, sidx, zero_dims, unpacked.data());
    enzo::staging::or_subbox_3d<std::uint8_t>(nullptr, dims, sidx, adims, mask_pad);
    enzo::staging::or_subbox_3d(mask_tight, dims, sidx, zero_dims, mask_pad);

    // Device 3D sub-box helpers (pack, unpack, add, or) across active mode and CPU fallback mode.
    const auto saved_dev_mode = enzo::target::device_mode();
    for (int mode_pass = 0; mode_pass < 2; ++mode_pass) {
      if (mode_pass == 0) {
        enzo::target::initialize_device_runtime(MyProcessorNumber);
      } else {
        enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
      }

      auto stg_pad_src = enzo::staging::ScopedTypedStage<Real>::upload_from(padded.data(), 64);
      enzo::staging::ScopedTypedStage<Real> stg_tight(8);
      enzo::staging::device_pack_subbox_3d<Real>(nullptr, stg_tight.device_ptr(), 4, 4, 1, 1, 1, 2,
                                                 2, 2);
      enzo::staging::device_pack_subbox_3d(stg_pad_src.device_ptr(), stg_tight.device_ptr(), 4, 4,
                                           1, 1, 1, 0, 2, 2);
      enzo::staging::device_pack_subbox_3d(stg_pad_src.device_ptr(), stg_tight.device_ptr(), 4, 4,
                                           1, 1, 1, 2, 2, 2);
      Real dev_tight_out[8] = {};
      stg_tight.download_to(dev_tight_out, 8);
      for (int idx = 0; idx < 8; ++idx) {
        ENZO_TEST_NEAR(dev_tight_out[idx], tight[idx], 4);
      }

      const std::vector<Real> zero_pad(64, Real(0.0));
      auto stg_pad_dst = enzo::staging::ScopedTypedStage<Real>::upload_from(zero_pad.data(), 64);
      enzo::staging::device_unpack_subbox_3d(stg_pad_dst.device_ptr(), stg_tight.device_ptr(), 4, 4,
                                             1, 1, 1, 2, 2, 2);
      enzo::staging::device_add_subbox_3d(stg_pad_dst.device_ptr(), stg_tight.device_ptr(), 4, 4, 1,
                                          1, 1, 2, 2, 2);
      std::vector<Real> dev_pad_out(64, Real(-1.0));
      stg_pad_dst.download_to(dev_pad_out.data(), 64);
      for (int idx = 0; idx < 64; ++idx) {
        ENZO_TEST_NEAR(dev_pad_out[idx], Real(2.0) * padded[idx], 4);
      }

      const std::uint8_t init_mask_pad[64] = {};
      auto stg_mask_pad =
          enzo::staging::ScopedTypedStage<std::uint8_t>::upload_from(init_mask_pad, 64);
      const std::uint8_t mask_tight_b[8] = {2, 1, 0, 4, 1, 0, 2, 5};
      auto stg_mask_a = enzo::staging::ScopedTypedStage<std::uint8_t>::upload_from(mask_tight, 8);
      auto stg_mask_b = enzo::staging::ScopedTypedStage<std::uint8_t>::upload_from(mask_tight_b, 8);
      enzo::staging::device_or_subbox_3d(stg_mask_pad.device_ptr(), stg_mask_a.device_ptr(), 4, 4,
                                         1, 1, 1, 2, 2, 2);
      enzo::staging::device_or_subbox_3d(stg_mask_pad.device_ptr(), stg_mask_b.device_ptr(), 4, 4,
                                         1, 1, 1, 2, 2, 2);
      std::uint8_t dev_mask_out[64] = {};
      stg_mask_pad.download_to(dev_mask_out, 64);
      ENZO_TEST_REQUIRE(dev_mask_out[(1 * 4 + 1) * 4 + 1] == (1 | 2));
      ENZO_TEST_REQUIRE(dev_mask_out[(1 * 4 + 1) * 4 + 2] == (0 | 1));
      ENZO_TEST_REQUIRE(dev_mask_out[(2 * 4 + 2) * 4 + 2] == (3 | 5));
      ENZO_TEST_REQUIRE(dev_mask_out[0] == 0);
    }

    // Verify InterpolateBoundaryFromParentBatch kErrParentTooSmall diagnostic reports actual
    // non-default ParentStartIndex / ParentTempDim values when GPU batch prep runs.
    enzo::target::initialize_device_runtime(MyProcessorNumber);
    if (enzo::target::gpu_active()) {
      const hydro_method saved_hm = HydroMethod;
      const interpolation_type saved_im = InterpolationMethod;
      const int saved_gz = NumberOfGhostZones;
      const int saved_rb = RefineBy;
      NumberOfGhostZones = 3;
      RefineBy = 2;
      HydroMethod = PPM_DirectEuler;
      InterpolationMethod = ThirdOrderA;

      grid small_parent, misaligned_child;
      small_parent.SetProcessorNumber(MyProcessorNumber);
      misaligned_child.SetProcessorNumber(MyProcessorNumber);
      int spdims[3] = {4 + 2 * NumberOfGhostZones, 4 + 2 * NumberOfGhostZones,
                       4 + 2 * NumberOfGhostZones};
      int mcdims[3] = {4 + 2 * NumberOfGhostZones, 4 + 2 * NumberOfGhostZones,
                       4 + 2 * NumberOfGhostZones};
      FLOAT sple[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
      FLOAT spre[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
      FLOAT mcle[3] = {FLOAT(0.75), FLOAT(0.25), FLOAT(0.25)};
      FLOAT mcre[3] = {FLOAT(1.25), FLOAT(0.75), FLOAT(0.75)};
      small_parent.PrepareGrid(3, spdims, sple, spre, 0);
      misaligned_child.PrepareGrid(3, mcdims, mcle, mcre, 0);
      small_parent.SetTime(FLOAT(0.5));
      misaligned_child.SetTime(FLOAT(0.5));
      int ftypes[2] = {Density, TotalEnergy};
      ENZO_TEST_REQUIRE(small_parent.AddFields(ftypes, 2) == SUCCESS);
      ENZO_TEST_REQUIRE(misaligned_child.AddFields(ftypes, 2) == SUCCESS);

      HierarchyEntry hp{}, hc{};
      hp.GridData = &small_parent;
      hc.GridData = &misaligned_child;
      hc.ParentGrid = &hp;
      HierarchyEntry *grids[1] = {&hc};
      int local_idx[1] = {0};
      bool caught_too_small = false;
      std::string err_msg;
      std::FILE *err_tmp = std::tmpfile();
      int saved_stderr_fd = -1;
      if (err_tmp != nullptr) {
        std::fflush(stderr);
        saved_stderr_fd = ::dup(STDERR_FILENO);
        if (saved_stderr_fd >= 0) {
          ::dup2(::fileno(err_tmp), STDERR_FILENO);
        }
      }
      try {
        grid::InterpolateBoundaryFromParentBatch(grids, local_idx, 1);
      } catch (const EnzoFatalException &) {
        caught_too_small = true;
      }
      if (err_tmp != nullptr) {
        std::fflush(stderr);
        if (saved_stderr_fd >= 0) {
          ::dup2(saved_stderr_fd, STDERR_FILENO);
          ::close(saved_stderr_fd);
        }
        std::rewind(err_tmp);
        char buf[256];
        while (const std::size_t nread = std::fread(buf, 1, sizeof(buf), err_tmp)) {
          err_msg.append(buf, nread);
        }
        std::fclose(err_tmp);
      }
      HydroMethod = saved_hm;
      InterpolationMethod = saved_im;
      NumberOfGhostZones = saved_gz;
      RefineBy = saved_rb;
      ENZO_TEST_REQUIRE(caught_too_small);
      ENZO_TEST_REQUIRE(err_msg.find("Parent grid not big enough for interpolation!") !=
                        std::string::npos);
      ENZO_TEST_REQUIRE(err_msg.find("ParentStartIndex[0] = 0  ParentTempDim = 1") ==
                        std::string::npos);
    }
    enzo::target::set_device_mode(saved_dev_mode);
  }

  std::printf("  [PASS] test_compiler_timer_staging_and_evolve_helpers\n");
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MyProcessorNumber = static_cast<int>(rank);
  NumberOfProcessors = static_cast<int>(nprocs);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  std::printf("Running test_code_review_regressions...\n");
  test_c1_c2_mhd_eos_parity();
  test_c3_reflecting_bc_symmetry();
  test_c5_cloudy_5d_axis4_bisection();
  test_c7_c26_cosmology_table();
  test_c24_device_pool_concurrent_pin_free();
  test_param_file_roundtrip();
  test_cic_primitives();
  test_eos_riemann_and_ppm_idiff();
  test_jhw_metal_cooling_parity_and_edge_cases();
  test_omp_parallel_exception_guard();
  test_round3_sphere_feedback_and_cfl();
  test_round3_must_refine_sibling_uuid_and_cr_fail();
  test_round4_regressions();
  test_round5_regressions();
  test_round6_regressions();
  test_rt_hm_h2ii_field_gating();
  test_hd_rk_radiation_pressure_cfl_batched();
  test_zeus_s2b_tag_and_lw_step_state();
  test_compiler_timer_staging_and_evolve_helpers();
  std::printf("ALL test_code_review_regressions PASSED!\n");
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
