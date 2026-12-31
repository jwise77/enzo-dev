/***********************************************************************
/
/  UNIT & MULTI-RANK MPI/GPU TEST SUITE: PR 10C.1 ACCELERATION BOUNDARY
/
/  Covers (serial 1-rank, 2-rank MPI, CPU, and OpenMP GPU offload):
/    1. Parent-to-child time/space prolongation via SetAccelerationBoundary
/       with ConservativeInterpolation = TRUE (zero BaryonField mutation,
/       non-density-weighted linear blend, local & cross-rank MPI)
/    2. Coalesced SiblingHaloSession & CopyAccelerationZonesFromGrid under
/       MHD_Li (MHD-CT) without touching face-centered MagneticField
/    3. Zeus_Hydro (SecondOrderC) face-staggered acceleration prolongation
/       (ishift = 1, 2, 3 via zeus_stagger_shift_flag)
/    4. Reflecting external domain boundaries on level > 0
/       (normal acceleration component negated, tangential preserved)
/    5. Shearing-box sibling acceleration copy across sheared seam without
/       requiring TotalEnergy or applying velocity shear offset delta
/    6. Leaf-level OldAccelerationField (OldAccelSlab_) elision on
/       level >= MaximumRefinementLevel vs. parent-level allocation
/    7. Companion cleanups:
/       - FlagCellsToBeRefinedByTotalJeansLength reading PotentialField
/         directly with WritePotential = 0
/       - InterpolateParticlePositions(..., allow_replicated_source = true)
/         preserving FromGrid->ProcessorNumber
/       - ReadParameterFile remapping legacy MHD-CT ProblemType = 100 -> 500
/         via DeprecationTracker (v2.6 accepted, v4.1 rejected)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <unistd.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "BrickBatch.h"
#include "EnzoBoundaryTarget.h"
#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "FastSiblingLocator.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "phys_constants.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level);
void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

void my_exit(int status) {
  std::exit(status);
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "[rank %d] CHECK FAILED at %s:%d: %s\n",                 \
                   static_cast<int>(MyProcessorNumber), __FILE__, __LINE__, #cond); \
      std::abort();                                                                 \
    }                                                                               \
  } while (0)

namespace {

constexpr Real kTol = (sizeof(Real) == 4) ? Real(5.0e-5) : Real(1.0e-11);

void setup_cartesian_grid(grid &g, int owner_proc, int level, const int active_dims[3],
                          const FLOAT left[3], const FLOAT right[3]) {
  int full_dims[3] = {
      active_dims[0] + 2 * NumberOfGhostZones,
      active_dims[1] + 2 * NumberOfGhostZones,
      active_dims[2] + 2 * NumberOfGhostZones,
  };
  g.SetProcessorNumber(owner_proc);
  g.SetLevel(level);
  g.PrepareGrid(3, full_dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
}

// ============================================================================
// 1. Parent-to-child time/space prolongation via SetAccelerationBoundary
// ============================================================================
void test_parent_to_child_prolongation(TopGridData &meta) {
  const int saved_grav = SelfGravity;
  const int saved_cons = ConservativeInterpolation;
  const int saved_de = DualEnergyFormalism;
  const interpolation_type saved_im = InterpolationMethod;

  SelfGravity = 1;
  ConservativeInterpolation = TRUE;
  DualEnergyFormalism = TRUE;
  InterpolationMethod = SecondOrderA;

  const int parent_proc = 0;
  const int child_proc = (NumberOfProcessors > 1) ? 1 : 0;

  const int p_act[3] = {8, 8, 8};
  const FLOAT p_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT p_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid parent;
  setup_cartesian_grid(parent, parent_proc, 0, p_act, p_le, p_re);

  const int c_act[3] = {8, 8, 8};
  const FLOAT c_le[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT c_re[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
  grid child;
  setup_cartesian_grid(child, child_proc, 1, c_act, c_le, c_re);

  int nbf6 = 6;
  int ftypes[6] = {Density, TotalEnergy, InternalEnergy, Velocity1, Velocity2, Velocity3};
  if (MyProcessorNumber == parent_proc) {
    CHECK(parent.AddFields(ftypes, 6) != FAIL);
  } else {
    parent.SetNumberOfBaryonFields(nbf6);
  }
  if (MyProcessorNumber == child_proc) {
    CHECK(child.AddFields(ftypes, 6) != FAIL);
  } else {
    child.SetNumberOfBaryonFields(nbf6);
  }

  // Linear acceleration fields on parent: OldTime = 0.0, Time = 1.0; child at Time = 0.4.
  auto eval_old_acc = [](int d, FLOAT x, FLOAT y, FLOAT z) -> Real {
    return static_cast<Real>(Real(1.0 + d) + Real(2.0) * x - Real(1.5) * y + Real(0.5) * z);
  };
  auto eval_new_acc = [](int d, FLOAT x, FLOAT y, FLOAT z) -> Real {
    return static_cast<Real>(Real(3.0 + 2 * d) + Real(4.0) * x + Real(2.5) * y - Real(1.5) * z);
  };

  parent.SetTime(FLOAT(0.0));
  if (MyProcessorNumber == parent_proc) {
    const int pd0 = parent.GetGridDimension(0);
    const int pd1 = parent.GetGridDimension(1);
    const int pd2 = parent.GetGridDimension(2);
    const int psize = pd0 * pd1 * pd2;
    parent.AllocateAccelSlab(psize, true);
    for (int k = 0; k < pd2; ++k) {
      const FLOAT z = parent.GetCellLeftEdge(2, k) + FLOAT(0.5) * parent.GetCellWidth(2, k);
      for (int j = 0; j < pd1; ++j) {
        const FLOAT y = parent.GetCellLeftEdge(1, j) + FLOAT(0.5) * parent.GetCellWidth(1, j);
        for (int i = 0; i < pd0; ++i) {
          const FLOAT x = parent.GetCellLeftEdge(0, i) + FLOAT(0.5) * parent.GetCellWidth(0, i);
          const int idx = (k * pd1 + j) * pd0 + i;
          // Strongly varying density: if ConservativeInterpolation leaked into Acceleration,
          // linear prolongation of (rho * g) / prolong(rho) would deviate systematically.
          parent.AccessBaryonField(0)[idx] = static_cast<Real>(Real(1.0) + Real(10.0) * x * x +
                                                               Real(20.0) * y * y + Real(5.0) * z);
          parent.AccessBaryonField(1)[idx] = Real(2.5);
          parent.AccessBaryonField(2)[idx] = Real(2.5);
          for (int d = 0; d < 3; ++d) {
            parent.AccessBaryonField(3 + d)[idx] = Real(0.0);
            parent.GetAccelerationFieldHost(d)[idx] = eval_old_acc(d, x, y, z);
          }
        }
      }
    }
    MaximumRefinementLevel = 2;
    CHECK(parent.CopyBaryonFieldToOldBaryonField(/*copy_old_accel=*/true) == SUCCESS);
    CHECK(parent.GetOldAccelSlabHost() != nullptr);
  } else {
    // Set OldTime on remote parent proxy too!
    MaximumRefinementLevel = 2;
    CHECK(parent.CopyBaryonFieldToOldBaryonField(/*copy_old_accel=*/true) == SUCCESS);
  }

  parent.SetTime(FLOAT(1.0));
  if (MyProcessorNumber == parent_proc) {
    parent.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
    const int pd0 = parent.GetGridDimension(0);
    const int pd1 = parent.GetGridDimension(1);
    const int pd2 = parent.GetGridDimension(2);
    for (int k = 0; k < pd2; ++k) {
      const FLOAT z = parent.GetCellLeftEdge(2, k) + FLOAT(0.5) * parent.GetCellWidth(2, k);
      for (int j = 0; j < pd1; ++j) {
        const FLOAT y = parent.GetCellLeftEdge(1, j) + FLOAT(0.5) * parent.GetCellWidth(1, j);
        for (int i = 0; i < pd0; ++i) {
          const FLOAT x = parent.GetCellLeftEdge(0, i) + FLOAT(0.5) * parent.GetCellWidth(0, i);
          const int idx = (k * pd1 + j) * pd0 + i;
          for (int d = 0; d < 3; ++d) {
            parent.GetAccelerationFieldHost(d)[idx] = eval_new_acc(d, x, y, z);
          }
        }
      }
    }
  }

  child.SetTime(FLOAT(0.4));
  Real *saved_child_bf[6] = {};
  if (MyProcessorNumber == child_proc) {
    const int csize =
        child.GetGridDimension(0) * child.GetGridDimension(1) * child.GetGridDimension(2);
    child.AllocateAccelSlab(csize, false);
    for (int f = 0; f < 6; ++f) {
      saved_child_bf[f] = child.AccessBaryonField(f);
      std::fill_n(saved_child_bf[f], csize, Real(42.0 + f));
    }
    for (int d = 0; d < 3; ++d) {
      std::fill_n(child.GetAccelerationFieldHost(d), csize, Real(-999.0));
    }
  }

  HierarchyEntry he_parent{};
  he_parent.GridData = &parent;
  HierarchyEntry he_child{};
  he_child.GridData = &child;
  he_child.ParentGrid = &he_parent;
  he_parent.NextGridNextLevel = &he_child;

  HierarchyEntry *grids_l1[1] = {&he_child};
  SiblingGridList sib_l1[1];
  sib_l1[0].NumberOfSiblings = 0;
  sib_l1[0].GridList = nullptr;
  LevelHierarchyEntry lhe_child{};
  lhe_child.GridData = &child;
  lhe_child.GridHierarchyEntry = &he_child;

  CHECK(SetAccelerationBoundary(grids_l1, 1, sib_l1, /*level=*/1, &meta, nullptr, &lhe_child, 0) ==
        SUCCESS);

  // Global ConservativeInterpolation and BaryonField[] pointers/values must never be touched.
  CHECK(ConservativeInterpolation == TRUE);
  if (MyProcessorNumber == child_proc) {
    child.RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel,
                        enzo::target::AccessMode::kReadOnly);
    CHECK(child.ReturnNumberOfBaryonFields() == 6);
    const int cd0 = child.GetGridDimension(0);
    const int cd1 = child.GetGridDimension(1);
    const int cd2 = child.GetGridDimension(2);
    const int csize = cd0 * cd1 * cd2;
    for (int f = 0; f < 6; ++f) {
      CHECK(child.AccessBaryonField(f) == saved_child_bf[f]);
      CHECK(std::abs(child.AccessBaryonField(f)[0] - Real(42.0 + f)) < kTol);
      CHECK(std::abs(child.AccessBaryonField(f)[csize - 1] - Real(42.0 + f)) < kTol);
    }

    const int gs0 = child.GetGridStartIndex(0);
    const int ge0 = child.GetGridEndIndex(0);
    const int gs1 = child.GetGridStartIndex(1);
    const int ge1 = child.GetGridEndIndex(1);
    const int gs2 = child.GetGridStartIndex(2);
    const int ge2 = child.GetGridEndIndex(2);

    for (int k = 0; k < cd2; ++k) {
      const FLOAT z = child.GetCellLeftEdge(2, k) + FLOAT(0.5) * child.GetCellWidth(2, k);
      for (int j = 0; j < cd1; ++j) {
        const FLOAT y = child.GetCellLeftEdge(1, j) + FLOAT(0.5) * child.GetCellWidth(1, j);
        for (int i = 0; i < cd0; ++i) {
          const bool is_interior =
              (i >= gs0 && i <= ge0 && j >= gs1 && j <= ge1 && k >= gs2 && k <= ge2);
          const FLOAT x = child.GetCellLeftEdge(0, i) + FLOAT(0.5) * child.GetCellWidth(0, i);
          const int idx = (k * cd1 + j) * cd0 + i;
          for (int d = 0; d < 3; ++d) {
            const Real got = child.GetAccelerationFieldHost(d)[idx];
            if (is_interior) {
              CHECK(std::abs(got - Real(-999.0)) < kTol);
            } else {
              const Real expected =
                  Real(0.6) * eval_old_acc(d, x, y, z) + Real(0.4) * eval_new_acc(d, x, y, z);
              CHECK(std::abs(got - expected) < Real(50.0) * kTol);
            }
          }
        }
      }
    }
  }

  SelfGravity = saved_grav;
  ConservativeInterpolation = saved_cons;
  DualEnergyFormalism = saved_de;
  InterpolationMethod = saved_im;
}

// ============================================================================
// 2. Sibling acceleration halo sync under MHD_Li (MHD-CT)
// ============================================================================
void test_mhd_ct_sibling_accel_halo(TopGridData &meta) {
  const hydro_method saved_hm = HydroMethod;
  const mhd_ct_method saved_ct = MHD_CT_Method;
  const int saved_grav = UniformGravity;

  HydroMethod = MHD_Li;
  MHD_CT_Method = CT_BalsaraSpicer;
  UniformGravity = 1;

  const int p0 = 0;
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  const int p_act[3] = {16, 8, 8};
  const FLOAT p_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT p_re[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
  grid parent;
  setup_cartesian_grid(parent, 0, 0, p_act, p_le, p_re);
  parent.SetTime(FLOAT(0.5));

  const int s_act[3] = {8, 8, 8};
  const FLOAT s0_le[3] = {FLOAT(0.125), FLOAT(0.125), FLOAT(0.125)};
  const FLOAT s0_re[3] = {FLOAT(0.375), FLOAT(0.375), FLOAT(0.375)};
  const FLOAT s1_le[3] = {FLOAT(0.375), FLOAT(0.125), FLOAT(0.125)};
  const FLOAT s1_re[3] = {FLOAT(0.625), FLOAT(0.375), FLOAT(0.375)};

  grid sib0, sib1;
  setup_cartesian_grid(sib0, p0, 1, s_act, s0_le, s0_re);
  setup_cartesian_grid(sib1, p1, 1, s_act, s1_le, s1_re);
  sib0.SetTime(FLOAT(0.5));
  sib1.SetTime(FLOAT(0.5));

  int ftypes[8] = {Density,   TotalEnergy, Velocity1, Velocity2,
                   Velocity3, Bfield1,     Bfield2,   Bfield3};
  auto init_mhd_grid = [&](grid &g, int owner, Real tag_base) {
    if (MyProcessorNumber == owner) {
      CHECK(g.AddFields(ftypes, 8) != FAIL);
      g.MHD_SetupDims();
      g.AllocateMHDSlab(false);
      for (int f = 0; f < 3; ++f) {
        std::fill_n(g.MagneticField[f], g.MagneticSize[f], Real(-777.0 - f));
      }
      const int gsz = g.GetGridDimension(0) * g.GetGridDimension(1) * g.GetGridDimension(2);
      for (int f = 0; f < 8; ++f) {
        std::fill_n(g.AccessBaryonField(f), gsz, Real(1.0 + f));
      }
      g.AllocateAccelSlab(gsz, false);
      const int d0 = g.GetGridDimension(0);
      const int d1 = g.GetGridDimension(1);
      const int d2 = g.GetGridDimension(2);
      for (int k = 0; k < d2; ++k) {
        for (int j = 0; j < d1; ++j) {
          for (int i = 0; i < d0; ++i) {
            const FLOAT x = g.GetCellLeftEdge(0, i) + FLOAT(0.5) * g.GetCellWidth(0, i);
            const int idx = (k * d1 + j) * d0 + i;
            for (int d = 0; d < 3; ++d) {
              g.GetAccelerationFieldHost(d)[idx] =
                  tag_base + static_cast<Real>(Real(100.0 * (d + 1)) * x);
            }
          }
        }
      }
    } else {
      int nbf8 = 8;
      g.SetNumberOfBaryonFields(nbf8);
    }
  };

  init_mhd_grid(parent, 0, Real(0.0));
  init_mhd_grid(sib0, p0, Real(10.0));
  init_mhd_grid(sib1, p1, Real(50.0));

  HierarchyEntry he_p{}, he_s0{}, he_s1{};
  he_p.GridData = &parent;
  he_s0.GridData = &sib0;
  he_s0.ParentGrid = &he_p;
  he_s1.GridData = &sib1;
  he_s1.ParentGrid = &he_p;
  he_s0.NextGridThisLevel = &he_s1;
  he_p.NextGridNextLevel = &he_s0;

  HierarchyEntry *grids[2] = {&he_s0, &he_s1};
  grid *sib0_list[1] = {&sib1};
  grid *sib1_list[1] = {&sib0};
  SiblingGridList sib_lists[2];
  sib_lists[0].NumberOfSiblings = 1;
  sib_lists[0].GridList = sib0_list;
  sib_lists[1].NumberOfSiblings = 1;
  sib_lists[1].GridList = sib1_list;

  // Verify TryExchangeSiblingHalos succeeds directly for Acceleration even under MHD_Li!
#ifndef BITWISE_IDENTICALITY
  CHECK(enzo::level::LevelPipeline::TryExchangeSiblingHalos(
      grids, 0, 2, sib_lists, &meta, /*level=*/1, enzo::amr::BoundaryFieldTarget::Acceleration));
#else
  CHECK(SetAccelerationBoundary(grids, 2, sib_lists, /*level=*/1, &meta, nullptr, nullptr, 0) ==
        SUCCESS);
#endif

  // Right x-ghosts of sib0 must now contain sib1's active values (tag_base = 50), while
  // face-centered MagneticField sentinel values (-777 - f) remain 100% untouched!
  if (MyProcessorNumber == p0) {
    sib0.RequireOnHost(enzo::target::kAccel | enzo::target::kMhdCt,
                       enzo::target::AccessMode::kReadOnly);
    const int d0 = sib0.GetGridDimension(0);
    const int d1 = sib0.GetGridDimension(1);
    const int gs1 = sib0.GetGridStartIndex(1);
    const int gs2 = sib0.GetGridStartIndex(2);
    const int ge0 = sib0.GetGridEndIndex(0);
    for (int i = ge0 + 1; i < d0; ++i) {
      const FLOAT x = sib0.GetCellLeftEdge(0, i) + FLOAT(0.5) * sib0.GetCellWidth(0, i);
      const int idx = (gs2 * d1 + gs1) * d0 + i;
      for (int d = 0; d < 3; ++d) {
        const Real expected = Real(50.0) + static_cast<Real>(Real(100.0 * (d + 1)) * x);
        CHECK(std::abs(sib0.GetAccelerationFieldHost(d)[idx] - expected) < kTol);
      }
    }
    for (int f = 0; f < 3; ++f) {
      for (int m = 0; m < sib0.MagneticSize[f]; ++m) {
        CHECK(std::abs(sib0.MagneticField[f][m] - Real(-777.0 - f)) < kTol);
      }
    }
  }

  HydroMethod = saved_hm;
  MHD_CT_Method = saved_ct;
  UniformGravity = saved_grav;
}

// ============================================================================
// 3. Zeus_Hydro staggered acceleration prolongation (ishift = 1, 2, 3)
// ============================================================================
void test_zeus_staggered_acceleration_prolongation() {
  static_assert(enzo::amr::zeus_stagger_shift_flag(Velocity1) == 1);
  static_assert(enzo::amr::zeus_stagger_shift_flag(Velocity2) == 2);
  static_assert(enzo::amr::zeus_stagger_shift_flag(Velocity3) == 3);
  static_assert(enzo::amr::zeus_stagger_shift_flag(Acceleration0) == 1);
  static_assert(enzo::amr::zeus_stagger_shift_flag(Acceleration1) == 2);
  static_assert(enzo::amr::zeus_stagger_shift_flag(Acceleration2) == 3);
  static_assert(enzo::amr::zeus_stagger_shift_flag(Density) == 0);

  if (MyProcessorNumber != 0) {
    return;
  }

  const hydro_method saved_hm = HydroMethod;
  const int saved_cons = ConservativeInterpolation;
  HydroMethod = Zeus_Hydro;
  ConservativeInterpolation = FALSE;

  const int p_act[3] = {8, 8, 8};
  const FLOAT p_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT p_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid parent;
  setup_cartesian_grid(parent, 0, 0, p_act, p_le, p_re);
  parent.SetTime(FLOAT(1.0));

  const int c_act[3] = {8, 8, 8};
  const FLOAT c_le[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT c_re[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
  grid child;
  setup_cartesian_grid(child, 0, 1, c_act, c_le, c_re);
  child.SetTime(FLOAT(1.0));

  int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  CHECK(parent.AddFields(ftypes, 5) != FAIL);
  CHECK(child.AddFields(ftypes, 5) != FAIL);

  // Face-staggered linear acceleration: component d lives on the left cell face along axis d
  // and cell centers on transverse axes!
  const int pd0 = parent.GetGridDimension(0);
  const int pd1 = parent.GetGridDimension(1);
  const int pd2 = parent.GetGridDimension(2);
  parent.AllocateAccelSlab(pd0 * pd1 * pd2, true);
  child.AllocateAccelSlab(
      child.GetGridDimension(0) * child.GetGridDimension(1) * child.GetGridDimension(2), true);

  auto eval_face_acc = [](int d, FLOAT xf, FLOAT yf, FLOAT zf) -> Real {
    if (d == 0)
      return static_cast<Real>(Real(2.0) + Real(6.0) * xf);
    if (d == 1)
      return static_cast<Real>(Real(-1.0) + Real(4.0) * yf);
    return static_cast<Real>(Real(0.5) - Real(8.0) * zf);
  };

  for (int k = 0; k < pd2; ++k) {
    for (int j = 0; j < pd1; ++j) {
      for (int i = 0; i < pd0; ++i) {
        const int idx = (k * pd1 + j) * pd0 + i;
        parent.AccessBaryonField(0)[idx] = Real(1.0);
        parent.GetAccelerationFieldHost(0)[idx] =
            eval_face_acc(0, parent.GetCellLeftEdge(0, i), FLOAT(0), FLOAT(0));
        parent.GetAccelerationFieldHost(1)[idx] =
            eval_face_acc(1, FLOAT(0), parent.GetCellLeftEdge(1, j), FLOAT(0));
        parent.GetAccelerationFieldHost(2)[idx] =
            eval_face_acc(2, FLOAT(0), FLOAT(0), parent.GetCellLeftEdge(2, k));
      }
    }
  }

  CHECK(child.InterpolateBoundaryFromParent(
            &parent, enzo::amr::BoundaryFieldTarget::Acceleration) == SUCCESS);
  child.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);

  const int cd0 = child.GetGridDimension(0);
  const int cd1 = child.GetGridDimension(1);
  const int gs0 = child.GetGridStartIndex(0);
  const int gs1 = child.GetGridStartIndex(1);
  const int gs2 = child.GetGridStartIndex(2);
  // Check ghost zone i = 1 (in the left ghost layer, away from outer staggered edge) for all 3 axes.
  {
    const int idx_x = (gs2 * cd1 + gs1) * cd0 + 1;
    const Real exp_x = eval_face_acc(0, child.GetCellLeftEdge(0, 1), FLOAT(0), FLOAT(0));
    CHECK(std::abs(child.GetAccelerationFieldHost(0)[idx_x] - exp_x) < Real(50.0) * kTol);

    const int idx_y = (gs2 * cd1 + 1) * cd0 + gs0;
    const Real exp_y = eval_face_acc(1, FLOAT(0), child.GetCellLeftEdge(1, 1), FLOAT(0));
    CHECK(std::abs(child.GetAccelerationFieldHost(1)[idx_y] - exp_y) < Real(50.0) * kTol);

    const int idx_z = (1 * cd1 + gs1) * cd0 + gs0;
    const Real exp_z = eval_face_acc(2, FLOAT(0), FLOAT(0), child.GetCellLeftEdge(2, 1));
    CHECK(std::abs(child.GetAccelerationFieldHost(2)[idx_z] - exp_z) < Real(50.0) * kTol);
  }

  HydroMethod = saved_hm;
  ConservativeInterpolation = saved_cons;
}

// ============================================================================
// 4. Reflecting external domain boundaries on level > 0
// ============================================================================
void test_reflecting_external_acceleration_boundary() {
  if (MyProcessorNumber != 0) {
    return;
  }

  const int act[3] = {6, 6, 6};
  // Touches left x-boundary (0.0) and right y-boundary (1.0).
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.75), FLOAT(0.25)};
  const FLOAT re[3] = {FLOAT(0.25), FLOAT(1.0), FLOAT(0.50)};
  grid g;
  setup_cartesian_grid(g, 0, 1, act, le, re);

  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  g.AllocateAccelSlab(d0 * d1 * d2, false);

  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const int idx = (k * d1 + j) * d0 + i;
        g.GetAccelerationFieldHost(0)[idx] = static_cast<Real>(100 + i);
        g.GetAccelerationFieldHost(1)[idx] = static_cast<Real>(200 + j);
        g.GetAccelerationFieldHost(2)[idx] = static_cast<Real>(300 + k);
      }
    }
  }

  boundary_type lbc[3] = {reflecting, periodic, periodic};
  boundary_type rbc[3] = {periodic, reflecting, periodic};
  CHECK(g.CheckForExternalReflections(lbc, rbc, enzo::amr::BoundaryFieldTarget::Acceleration) ==
        SUCCESS);
  g.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);

  const int s0 = g.GetGridStartIndex(0);
  const int e1 = g.GetGridEndIndex(1);
  const int s2 = g.GetGridStartIndex(2);

  // Left x-ghost i = s0 - 1 mirrors active i = s0: ax negated, ay & az preserved!
  {
    const int j = s0;
    const int k = s2;
    const int idx_gh = (k * d1 + j) * d0 + (s0 - 1);
    const int idx_in = (k * d1 + j) * d0 + s0;
    CHECK(std::abs(g.GetAccelerationFieldHost(0)[idx_gh] + g.GetAccelerationFieldHost(0)[idx_in]) <
          kTol);
    CHECK(std::abs(g.GetAccelerationFieldHost(1)[idx_gh] - g.GetAccelerationFieldHost(1)[idx_in]) <
          kTol);
    CHECK(std::abs(g.GetAccelerationFieldHost(2)[idx_gh] - g.GetAccelerationFieldHost(2)[idx_in]) <
          kTol);
  }

  // Right y-ghost j = e1 + 1 mirrors active j = e1: ay negated, ax & az preserved!
  {
    const int i = s0 + 1;
    const int k = s2;
    const int idx_gh = (k * d1 + (e1 + 1)) * d0 + i;
    const int idx_in = (k * d1 + e1) * d0 + i;
    CHECK(std::abs(g.GetAccelerationFieldHost(0)[idx_gh] - g.GetAccelerationFieldHost(0)[idx_in]) <
          kTol);
    CHECK(std::abs(g.GetAccelerationFieldHost(1)[idx_gh] + g.GetAccelerationFieldHost(1)[idx_in]) <
          kTol);
    CHECK(std::abs(g.GetAccelerationFieldHost(2)[idx_gh] - g.GetAccelerationFieldHost(2)[idx_in]) <
          kTol);
  }
}

// ============================================================================
// 5. Shearing-box sibling acceleration copy without Density/TotalEnergy
// ============================================================================
void test_shearing_box_acceleration_copy() {
  if (MyProcessorNumber != 0) {
    return;
  }

  const int saved_sbd = ShearingBoundaryDirection;
  const int saved_svd = ShearingVelocityDirection;
  const Real saved_om = AngularVelocity;
  const Real saved_vg = VelocityGradient;

  ShearingBoundaryDirection = 0;
  ShearingVelocityDirection = 1;
  AngularVelocity = Real(2.0);
  VelocityGradient = Real(1.5);

  const int act[3] = {8, 8, 4};
  const FLOAT le0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(0.5)};
  const FLOAT le1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(0.5)};

  // Note: NumberOfBaryonFields == 0 (no Density or TotalEnergy in FieldType[]!).
  grid g_left, g_right;
  setup_cartesian_grid(g_left, 0, 1, act, le0, re0);
  setup_cartesian_grid(g_right, 0, 1, act, le1, re1);

  const int d0 = g_left.GetGridDimension(0);
  const int d1 = g_left.GetGridDimension(1);
  const int d2 = g_left.GetGridDimension(2);
  g_left.AllocateAccelSlab(d0 * d1 * d2, true);
  g_right.AllocateAccelSlab(d0 * d1 * d2, true);

  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      const FLOAT y = g_right.GetCellLeftEdge(1, j) + FLOAT(0.5) * g_right.GetCellWidth(1, j);
      for (int i = 0; i < d0; ++i) {
        const int idx = (k * d1 + j) * d0 + i;
        g_right.GetAccelerationFieldHost(0)[idx] = static_cast<Real>(Real(10.0) + Real(4.0) * y);
        g_right.GetAccelerationFieldHost(1)[idx] = static_cast<Real>(Real(-5.0) + Real(8.0) * y);
        g_right.GetAccelerationFieldHost(2)[idx] = Real(3.25);
      }
    }
  }

  // Shift by +1.0 in x (ShearingBoundaryDirection: maps g_left's left x-ghosts [-3*dx, 0]
  // onto g_right's right active zones [1 - 3*dx, 1]) and +0.35 * dy in y (sheared seam!).
  const FLOAT dy = g_left.GetCellWidth(1, 0);
  FLOAT offset[3] = {FLOAT(1.0), FLOAT(0.35) * dy, FLOAT(0.0)};
  CHECK(g_left.CopyAccelerationZonesFromGrid(&g_right, offset) == SUCCESS);

  const int gs0 = g_left.GetGridStartIndex(0);
  const int gs1 = g_left.GetGridStartIndex(1);
  const int gs2 = g_left.GetGridStartIndex(2);
  // Left x-ghost i = gs0 - 1 of g_left overlaps g_right's right active edge shifted by offset!
  const int i_gh = gs0 - 1;
  const int j_in = gs1 + 2;
  const FLOAT y_eval = g_left.GetCellLeftEdge(1, j_in) + FLOAT(0.5) * dy + offset[1];
  const int idx_gh = (gs2 * d1 + j_in) * d0 + i_gh;
  CHECK(std::abs(g_left.GetAccelerationFieldHost(0)[idx_gh] -
                 static_cast<Real>(Real(10.0) + Real(4.0) * y_eval)) < Real(50.0) * kTol);
  // Crucially, component 1 (ShearingVelocityDirection) must NOT receive velocity shear delta!
  CHECK(std::abs(g_left.GetAccelerationFieldHost(1)[idx_gh] -
                 static_cast<Real>(Real(-5.0) + Real(8.0) * y_eval)) < Real(50.0) * kTol);
  CHECK(std::abs(g_left.GetAccelerationFieldHost(2)[idx_gh] - Real(3.25)) < kTol);

  ShearingBoundaryDirection = saved_sbd;
  ShearingVelocityDirection = saved_svd;
  AngularVelocity = saved_om;
  VelocityGradient = saved_vg;
}

// ============================================================================
// 6. Leaf-level OldAccelerationField elision
// ============================================================================
void test_leaf_level_old_accel_elision() {
  if (MyProcessorNumber != 0) {
    return;
  }

  const int saved_grav = SelfGravity;
  const int saved_max_lvl = MaximumRefinementLevel;
  SelfGravity = 1;
  MaximumRefinementLevel = 2;

  const int act[3] = {4, 4, 4};
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  int ftypes[1] = {Density};

  grid g_parent, g_leaf;
  setup_cartesian_grid(g_parent, 0, /*level=*/1, act, le, re);
  setup_cartesian_grid(g_leaf, 0, /*level=*/2, act, le, re);
  CHECK(g_parent.AddFields(ftypes, 1) != FAIL);
  CHECK(g_leaf.AddFields(ftypes, 1) != FAIL);

  const int sz =
      g_parent.GetGridDimension(0) * g_parent.GetGridDimension(1) * g_parent.GetGridDimension(2);
  g_parent.AllocateAccelSlab(sz, false);
  g_leaf.AllocateAccelSlab(sz, false);
  for (int d = 0; d < 3; ++d) {
    std::fill_n(g_parent.GetAccelerationFieldHost(d), sz, Real(7.0 + d));
    std::fill_n(g_leaf.GetAccelerationFieldHost(d), sz, Real(9.0 + d));
  }

  // Test both explicit and no-arg CopyBaryonFieldToOldBaryonField + Batch on leaf vs parent.
  grid *leaf_arr[1] = {&g_leaf};
  CHECK(grid::CopyBaryonFieldToOldBaryonFieldBatch(leaf_arr, 1, /*copy_old_accel=*/false) ==
        SUCCESS);
  CHECK(g_leaf.GetOldAccelSlabHost() == nullptr);
  CHECK(g_leaf.GetOldAccelerationFieldHost(0) == nullptr);
  CHECK(g_leaf.CopyBaryonFieldToOldBaryonField() == SUCCESS);
  CHECK(g_leaf.GetOldAccelSlabHost() == nullptr);

  grid *parent_arr[1] = {&g_parent};
  CHECK(grid::CopyBaryonFieldToOldBaryonFieldBatch(parent_arr, 1, /*copy_old_accel=*/true) ==
        SUCCESS);
  g_parent.RequireOnHost(enzo::target::kOldAccel, enzo::target::AccessMode::kReadOnly);
  CHECK(g_parent.GetOldAccelSlabHost() != nullptr);
  for (int d = 0; d < 3; ++d) {
    CHECK(g_parent.GetOldAccelerationFieldHost(d) != nullptr);
    CHECK(std::abs(g_parent.GetOldAccelerationFieldHost(d)[0] - Real(7.0 + d)) < kTol);
  }

  SelfGravity = saved_grav;
  MaximumRefinementLevel = saved_max_lvl;
}

// ============================================================================
// 7. Companion cleanups (C4 TotalJeansLength, C5 allow_replicated_source, C2 ProblemType 100)
// ============================================================================
void test_companion_cleanups() {
  if (MyProcessorNumber != 0) {
    return;
  }

  // 7a. FlagCellsToBeRefinedByTotalJeansLength reads PotentialField directly with WritePotential=0.
  {
    const int saved_wp = WritePotential;
    const int saved_pt = ProblemType;
    WritePotential = 0;
    ProblemType = 60;  // dimensionless JLSquared = 4*pi^2 / (GravitationalConstant * safety^2)

    const int act[3] = {8, 8, 8};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g;
    setup_cartesian_grid(g, 0, 0, act, le, re);
    int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    CHECK(g.AddFields(ftypes, 5) != FAIL);
    const int d0 = g.GetGridDimension(0);
    const int d1 = g.GetGridDimension(1);
    const int d2 = g.GetGridDimension(2);
    const int sz = d0 * d1 * d2;
    // Baryon density 1.0 is well below the Jeans threshold (~158), so flat Phi flags 0 cells.
    std::fill_n(g.AccessBaryonField(0), sz, Real(1.0));
    std::fill_n(g.AccessBaryonField(1), sz, Real(1.0));
    for (int f = 2; f < 5; ++f) {
      std::fill_n(g.AccessBaryonField(f), sz, Real(0.0));
    }

    g.SetGravityParameters(TopGridPeriodic);
    CHECK(g.InitializeGravitatingMassField(RefineBy) != FAIL);
    const int gd0 = g.ReturnGravitatingMassFieldDimension(0);
    const int gd1 = g.ReturnGravitatingMassFieldDimension(1);
    const int gd2 = g.ReturnGravitatingMassFieldDimension(2);
    g.AllocatePotentialSlab(gd0 * gd1 * gd2, true);
    g.ClearFlaggingField();
    CHECK(g.FlagCellsToBeRefinedByTotalJeansLength() == 0);
    g.DeleteFlaggingField();

    // Quadratic potential well Phi = 100 * (x^2 + y^2 + z^2) -> Hessian MaxDensity ~ 12,800 > 158!
    for (int k = 0; k < gd2; ++k) {
      for (int j = 0; j < gd1; ++j) {
        for (int i = 0; i < gd0; ++i) {
          const Real rx = static_cast<Real>(i);
          const Real ry = static_cast<Real>(j);
          const Real rz = static_cast<Real>(k);
          g.GetPotentialFieldHost()[(k * gd1 + j) * gd0 + i] =
              Real(100.0) * (rx * rx + ry * ry + rz * rz);
        }
      }
    }
    g.ClearFlaggingField();
    const int nflagged = g.FlagCellsToBeRefinedByTotalJeansLength();
    CHECK(nflagged == 512);
    g.DeleteFlaggingField();

    WritePotential = saved_wp;
    ProblemType = saved_pt;
  }

  // 7b. InterpolateParticlePositions(..., allow_replicated_source=true) preserves ProcessorNumber.
  {
    const int act[3] = {4, 4, 4};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid from_g, dst_g;
    setup_cartesian_grid(from_g, /*owner_proc=*/99, 0, act, le, re);
    setup_cartesian_grid(dst_g, /*owner_proc=*/0, 0, act, le, re);
    from_g.SetGravityParameters(TopGridPeriodic);
    CHECK(from_g.InitializeGravitatingMassField(RefineBy) != FAIL);
    const int fsz =
        from_g.GetGridDimension(0) * from_g.GetGridDimension(1) * from_g.GetGridDimension(2);
    from_g.AllocateAccelSlab(fsz, false);
    for (int d = 0; d < 3; ++d) {
      std::fill_n(from_g.GetAccelerationFieldHost(d), fsz, Real(11.0 + d));
    }

    dst_g.AllocateNewParticles(1);
    dst_g.SetNumberOfParticles(1);
    dst_g.GetParticlePositionHost(0)[0] = FLOAT(0.5);
    dst_g.GetParticlePositionHost(1)[0] = FLOAT(0.5);
    dst_g.GetParticlePositionHost(2)[0] = FLOAT(0.5);
    dst_g.GetParticleVelocityHost(0)[0] = Real(0.0);
    dst_g.GetParticleVelocityHost(1)[0] = Real(0.0);
    dst_g.GetParticleVelocityHost(2)[0] = Real(0.0);
    dst_g.GetParticleMassHost()[0] = Real(1.0);
    dst_g.GetParticleNumberHost()[0] = 1;
    dst_g.GetParticleTypeHost()[0] = PARTICLE_TYPE_DARK_MATTER;
    dst_g.ClearParticleAccelerations();

    // Default allow_replicated_source = false must skip remote-owned from_g.
    CHECK(dst_g.InterpolateParticlePositions(&from_g, DIFFERENCE_TYPE_NORMAL,
                                             /*allow_replicated_source=*/false) == SUCCESS);
    CHECK(std::abs(dst_g.GetParticleAccelerationHost(0)[0]) < kTol);

    // allow_replicated_source = true must interpolate cleanly without mutating ProcessorNumber.
    CHECK(dst_g.InterpolateParticlePositions(&from_g, DIFFERENCE_TYPE_NORMAL,
                                             /*allow_replicated_source=*/true) == SUCCESS);
    CHECK(from_g.ReturnProcessorNumber() == 99);
    for (int d = 0; d < 3; ++d) {
      CHECK(std::abs(dst_g.GetParticleAccelerationHost(d)[0] - Real(11.0 + d)) < kTol);
    }
  }

  // 7c. ReadParameterFile remaps legacy MHD-CT ProblemType = 100 -> 500 via DeprecationTracker.
  {
    const int saved_pt = ProblemType;
    const hydro_method saved_hm = HydroMethod;

    char path_v26[256];
    std::snprintf(path_v26, sizeof(path_v26), "/tmp/enzo_test_mhd100_v26_%d.enzo",
                  static_cast<int>(getpid()));
    {
      FILE *fp = std::fopen(path_v26, "w");
      CHECK(fp != nullptr);
      std::fprintf(fp,
                   "VersionNumber = 2.6\n"
                   "ProblemType = 100\n"
                   "HydroMethod = 6\n"
                   "TopGridRank = 3\n"
                   "TopGridDimensions = 8 8 8\n"
                   "StopCycle = 1\n");
      std::fclose(fp);
    }
    {
      TopGridData m26{};
      SetDefaultGlobalValues(m26);
      Real init_dt = Real(0.0);
      FILE *fp = std::fopen(path_v26, "r");
      CHECK(fp != nullptr);
      CHECK(ReadParameterFile(fp, m26, &init_dt) == SUCCESS);
      std::fclose(fp);
      CHECK(ProblemType == 500);
    }
    std::remove(path_v26);

    char path_v41[256];
    std::snprintf(path_v41, sizeof(path_v41), "/tmp/enzo_test_mhd100_v41_%d.enzo",
                  static_cast<int>(getpid()));
    {
      FILE *fp = std::fopen(path_v41, "w");
      CHECK(fp != nullptr);
      std::fprintf(fp,
                   "VersionNumber = 4.1\n"
                   "ProblemType = 100\n"
                   "HydroMethod = 6\n"
                   "TopGridRank = 3\n"
                   "TopGridDimensions = 8 8 8\n"
                   "StopCycle = 1\n");
      std::fclose(fp);
    }
    {
      TopGridData m41{};
      SetDefaultGlobalValues(m41);
      Real init_dt = Real(0.0);
      FILE *fp = std::fopen(path_v41, "r");
      CHECK(fp != nullptr);
      bool threw = false;
      try {
        (void)ReadParameterFile(fp, m41, &init_dt);
      } catch (const EnzoFatalException &) {
        threw = true;
      }
      std::fclose(fp);
      CHECK(threw);
    }
    std::remove(path_v41);

    TopGridData mreset{};
    SetDefaultGlobalValues(mreset);
    ProblemType = saved_pt;
    HydroMethod = saved_hm;
  }
}

// ============================================================================
// 8. Critique regressions: C-1 (cross-rank SEND_RECEIVE on CPU/GPU), C-2
//    (checkpoint /Acceleration HDF5 roundtrip & OldAccelerationField==NULL
//    fallback), C-3 (multi-step remote proxy OldTime sync in LevelPipeline),
//    S-1/S-4 (ExternalGravity + AddLevel GridLevel), and 2D (GridRank == 2)
// ============================================================================
void test_critique_c1_c2_c3_and_2d(TopGridData &meta) {
  const int saved_grav = SelfGravity;
  const int saved_ext_grav = ExternalGravity;
  const int saved_max_lvl = MaximumRefinementLevel;
  const hydro_method saved_hm = HydroMethod;
  const int saved_ts = TimeStepping;
  const interpolation_type saved_im = InterpolationMethod;

  // 8a. C-1 & C-2: Direct cross-rank COMMUNICATION_SEND_RECEIVE prolongation
  // (with OldAccelerationField == NULL fallback!) and sibling acceleration copy.
  {
    SelfGravity = 1;
    MaximumRefinementLevel = 2;
    InterpolationMethod = SecondOrderA;
    const int p0 = 0;
    const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

    const int p_act[3] = {8, 8, 8};
    const FLOAT p_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT p_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid parent;
    setup_cartesian_grid(parent, p0, 0, p_act, p_le, p_re);

    const int c_act[3] = {8, 4, 8};
    const FLOAT c0_le[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT c0_re[3] = {FLOAT(0.75), FLOAT(0.50), FLOAT(0.75)};
    const FLOAT c1_le[3] = {FLOAT(0.25), FLOAT(0.50), FLOAT(0.25)};
    const FLOAT c1_re[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
    grid child0, child1;
    setup_cartesian_grid(child0, p1, 1, c_act, c0_le, c0_re);
    setup_cartesian_grid(child1, p0, 1, c_act, c1_le, c1_re);

    int nbf5 = 5;
    int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    auto add_or_count = [&](grid &g, int owner) {
      if (MyProcessorNumber == owner) {
        CHECK(g.AddFields(ftypes, 5) != FAIL);
      } else {
        g.SetNumberOfBaryonFields(nbf5);
      }
    };
    add_or_count(parent, p0);
    add_or_count(child0, p1);
    add_or_count(child1, p0);

    // Mid-subcycle post-checkpoint state: OldTime = 1.0, Time = 2.0, child Time = 1.5,
    // and OldAccelerationField is NULL on parent (never saved in checkpoint!).
    parent.CopyBaryonFieldToOldBaryonField(false);  // stamps OldTime = 0 on all ranks
    parent.SetTime(FLOAT(1.0));
    parent.CopyBaryonFieldToOldBaryonField(false);  // stamps OldTime = 1.0, no OldAccel!
    parent.SetTime(FLOAT(2.0));
    child0.SetTime(FLOAT(1.5));
    child1.SetTime(FLOAT(1.5));

    auto eval_ckpt_acc = [](int d, FLOAT x, FLOAT y, FLOAT z) -> Real {
      return static_cast<Real>(Real(5.0 + 3 * d) + Real(2.0) * x - Real(1.0) * y + Real(0.5) * z);
    };

    if (MyProcessorNumber == p0) {
      const int pd0 = parent.GetGridDimension(0);
      const int pd1 = parent.GetGridDimension(1);
      const int pd2 = parent.GetGridDimension(2);
      parent.AllocateAccelSlab(pd0 * pd1 * pd2, false);
      CHECK(parent.GetOldAccelerationFieldHost(0) == nullptr);
      for (int k = 0; k < pd2; ++k) {
        const FLOAT z = parent.GetCellLeftEdge(2, k) + FLOAT(0.5) * parent.GetCellWidth(2, k);
        for (int j = 0; j < pd1; ++j) {
          const FLOAT y = parent.GetCellLeftEdge(1, j) + FLOAT(0.5) * parent.GetCellWidth(1, j);
          for (int i = 0; i < pd0; ++i) {
            const FLOAT x = parent.GetCellLeftEdge(0, i) + FLOAT(0.5) * parent.GetCellWidth(0, i);
            const int idx = (k * pd1 + j) * pd0 + i;
            for (int d = 0; d < 3; ++d) {
              parent.GetAccelerationFieldHost(d)[idx] = eval_ckpt_acc(d, x, y, z);
            }
          }
        }
      }
      const int cd0 = child1.GetGridDimension(0);
      const int cd1 = child1.GetGridDimension(1);
      const int cd2 = child1.GetGridDimension(2);
      child1.AllocateAccelSlab(cd0 * cd1 * cd2, false);
      for (int d = 0; d < 3; ++d) {
        std::fill_n(child1.GetAccelerationFieldHost(d), cd0 * cd1 * cd2, Real(77.0 + d));
      }
    }
    if (MyProcessorNumber == p1) {
      const int cd0 = child0.GetGridDimension(0);
      const int cd1 = child0.GetGridDimension(1);
      const int cd2 = child0.GetGridDimension(2);
      child0.AllocateAccelSlab(cd0 * cd1 * cd2, true);
    }

    // First verify same-rank local COMMUNICATION_SEND_RECEIVE vs cross-rank fail-fast
    // retirement + 3-phase non-blocking prolongation & sibling copy (C-1 + C-2 + PR 10F):
    FLOAT zero_off[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    if (p0 == p1) {
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      CHECK(child0.InterpolateBoundaryFromParent(
                &parent, enzo::amr::BoundaryFieldTarget::Acceleration) == SUCCESS);
      CHECK(child0.CopyAccelerationZonesFromGrid(&child1, zero_off) == SUCCESS);
    } else {
      if (MyProcessorNumber == p0 || MyProcessorNumber == p1) {
        CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
        bool threw = false;
        try {
          (void)child0.InterpolateBoundaryFromParent(&parent,
                                                     enzo::amr::BoundaryFieldTarget::Acceleration);
        } catch (const EnzoFatalException &) {
          threw = true;
        }
        CHECK(threw);
      }
      // Phase 1: 3-phase non-blocking parent prolongation (must drain before
      // sibling overlap copy so sibling ghosts overwrite prolonged parent ghosts,
      // matching SetBoundaryConditions Step 1 -> Step 2).
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CHECK(child0.InterpolateBoundaryFromParent(
                &parent, enzo::amr::BoundaryFieldTarget::Acceleration) == SUCCESS);
      CommunicationDirection = COMMUNICATION_SEND;
      CHECK(child0.InterpolateBoundaryFromParent(
                &parent, enzo::amr::BoundaryFieldTarget::Acceleration) == SUCCESS);
      CHECK(CommunicationReceiveHandler() == SUCCESS);

      // Phase 2: 3-phase non-blocking sibling acceleration copy.
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      CHECK(child0.CopyAccelerationZonesFromGrid(&child1, zero_off) == SUCCESS);
      CommunicationDirection = COMMUNICATION_SEND;
      CHECK(child0.CopyAccelerationZonesFromGrid(&child1, zero_off) == SUCCESS);
      CHECK(CommunicationReceiveHandler() == SUCCESS);
    }

    if (MyProcessorNumber == p1) {
      child0.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      if (p0 != p1) {
        // Remote proxy temporary sub-region buffers must be freed after SEND_RECEIVE!
        CHECK(parent.GetAccelerationFieldHost(0) == nullptr);
        CHECK(parent.GetOldAccelerationFieldHost(0) == nullptr);
        CHECK(child1.GetAccelerationFieldHost(0) == nullptr);
      }
      const int cd0 = child0.GetGridDimension(0);
      const int cd1 = child0.GetGridDimension(1);
      const int gs0 = child0.GetGridStartIndex(0);
      const int gs1 = child0.GetGridStartIndex(1);
      const int ge1 = child0.GetGridEndIndex(1);
      const int gs2 = child0.GetGridStartIndex(2);
      // Left x-ghost i = gs0 - 1 came from parent fallback to ParentNew:
      const FLOAT x_gh =
          child0.GetCellLeftEdge(0, gs0 - 1) + FLOAT(0.5) * child0.GetCellWidth(0, gs0 - 1);
      const FLOAT y_gh = child0.GetCellLeftEdge(1, gs1) + FLOAT(0.5) * child0.GetCellWidth(1, gs1);
      const FLOAT z_gh = child0.GetCellLeftEdge(2, gs2) + FLOAT(0.5) * child0.GetCellWidth(2, gs2);
      const int idx_p = (gs2 * cd1 + gs1) * cd0 + (gs0 - 1);
      for (int d = 0; d < 3; ++d) {
        CHECK(std::abs(child0.GetAccelerationFieldHost(d)[idx_p] -
                       eval_ckpt_acc(d, x_gh, y_gh, z_gh)) < Real(50.0) * kTol);
      }
      // Right y-ghost j = ge1 + 1 came from sibling child1 via SEND_RECEIVE:
      const int idx_s = (gs2 * cd1 + (ge1 + 1)) * cd0 + gs0;
      for (int d = 0; d < 3; ++d) {
        CHECK(std::abs(child0.GetAccelerationFieldHost(d)[idx_s] - Real(77.0 + d)) < kTol);
      }
    }

    // Also test full SetAccelerationBoundary (staged ExchangeContext / GPU batch) with
    // OldAccelerationField == NULL (C-2):
    enzo::mpi::invalidate_level_neighborhood_plans();
    HierarchyEntry he_p{}, he_c0{};
    he_p.GridData = &parent;
    he_p.NextGridNextLevel = &he_c0;
    he_c0.GridData = &child0;
    he_c0.ParentGrid = &he_p;
    HierarchyEntry *grids_l1[1] = {&he_c0};
    SiblingGridList sib_l1[1]{};
    LevelHierarchyEntry lhe_c0{};
    lhe_c0.GridData = &child0;
    lhe_c0.GridHierarchyEntry = &he_c0;
    if (MyProcessorNumber == p1) {
      child0.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
      const int csz =
          child0.GetGridDimension(0) * child0.GetGridDimension(1) * child0.GetGridDimension(2);
      for (int d = 0; d < 3; ++d) {
        std::fill_n(child0.GetAccelerationFieldHost(d), csz, Real(-123.0));
      }
    }
    CHECK(SetAccelerationBoundary(grids_l1, 1, sib_l1, 1, &meta, nullptr, &lhe_c0, 0) == SUCCESS);
    if (MyProcessorNumber == p1) {
      child0.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      const int cd0 = child0.GetGridDimension(0);
      const int cd1 = child0.GetGridDimension(1);
      const int gs0 = child0.GetGridStartIndex(0);
      const int gs1 = child0.GetGridStartIndex(1);
      const int gs2 = child0.GetGridStartIndex(2);
      const FLOAT x_gh =
          child0.GetCellLeftEdge(0, gs0 - 1) + FLOAT(0.5) * child0.GetCellWidth(0, gs0 - 1);
      const FLOAT y_gh = child0.GetCellLeftEdge(1, gs1) + FLOAT(0.5) * child0.GetCellWidth(1, gs1);
      const FLOAT z_gh = child0.GetCellLeftEdge(2, gs2) + FLOAT(0.5) * child0.GetCellWidth(2, gs2);
      const int idx_p = (gs2 * cd1 + gs1) * cd0 + (gs0 - 1);
      for (int d = 0; d < 3; ++d) {
        CHECK(std::abs(child0.GetAccelerationFieldHost(d)[idx_p] -
                       eval_ckpt_acc(d, x_gh, y_gh, z_gh)) < Real(50.0) * kTol);
      }
    }
    enzo::mpi::invalidate_level_neighborhood_plans();
  }

  // 8b. C-2 HDF5 checkpoint roundtrip: Group_WriteGrid(WriteEverything=TRUE) ->
  // Group_ReadGrid(ReadEverything=TRUE) restores /Acceleration/AccelerationField{0..2}!
  if (MyProcessorNumber == 0) {
    char h_path[300];
    char h5_path[300];
    char base_path[256];
    std::snprintf(base_path, sizeof(base_path), "/tmp/enzo_sab_ckpt_%d",
                  static_cast<int>(getpid()));
    std::snprintf(h_path, sizeof(h_path), "%s.hierarchy", base_path);
    std::snprintf(h5_path, sizeof(h5_path), "%s.cpu0000", base_path);

    const int act[3] = {4, 4, 4};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid gw;
    setup_cartesian_grid(gw, 0, 0, act, le, re);
    int ftypes[1] = {Density};
    CHECK(gw.AddFields(ftypes, 1) != FAIL);
    DataLabel[0] = "Density";
    const int sz = gw.GetGridDimension(0) * gw.GetGridDimension(1) * gw.GetGridDimension(2);
    std::fill_n(gw.AccessBaryonField(0), sz, Real(2.0));
    gw.SetTime(FLOAT(0.5));
    CHECK(gw.CopyBaryonFieldToOldBaryonField(false) == SUCCESS);
    gw.SetTime(FLOAT(1.0));
    gw.AllocateAccelSlab(sz, false);
    for (int d = 0; d < 3; ++d) {
      for (int idx = 0; idx < sz; ++idx) {
        gw.GetAccelerationFieldHost(d)[idx] = static_cast<Real>(Real(10.0 * (d + 1)) + Real(idx));
      }
    }

    FILE *hfp_w = std::fopen(h_path, "w");
    CHECK(hfp_w != nullptr);
    hid_t fid_w = H5Fcreate(h5_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    CHECK(fid_w >= 0);
    CHECK(gw.Group_WriteGrid(hfp_w, base_path, /*GridID=*/1, fid_w, /*WriteEverything=*/TRUE) ==
          SUCCESS);
    H5Fclose(fid_w);
    std::fclose(hfp_w);

    grid gr;
    gr.SetProcessorNumber(0);
    FILE *hfp_r = std::fopen(h_path, "r");
    CHECK(hfp_r != nullptr);
    // Advance past "Task = 0" line written at top of Group_WriteGrid.
    char hdr_line[256];
    CHECK(std::fgets(hdr_line, sizeof(hdr_line), hfp_r) != nullptr);
    CHECK(gr.Group_ReadGrid(hfp_r, /*GridID=*/1, /*file_id=*/-1, h5_path, /*ReadText=*/TRUE,
                            /*ReadData=*/TRUE, /*ReadParticlesOnly=*/false,
                            /*ReadEverything=*/TRUE) == SUCCESS);
    std::fclose(hfp_r);

    CHECK(gr.GetAccelerationFieldHost(0) != nullptr);
    CHECK(gr.GetOldAccelerationFieldHost(0) == nullptr);
    for (int d = 0; d < 3; ++d) {
      for (int idx = 0; idx < sz; ++idx) {
        const Real expected = static_cast<Real>(Real(10.0 * (d + 1)) + Real(idx));
        CHECK(std::abs(gr.GetAccelerationFieldHost(d)[idx] - expected) < Real(1.0e-5));
      }
    }
    std::remove(h_path);
    std::remove(h5_path);
  }

  // 8c. C-3: Multi-step cross-rank LevelPipeline::AdvanceLevelRK2Stage(stage=0) must
  // update OldTime on remote parent proxy grids without manual non-owner calls!
  {
    const int saved_nsp = NSpecies;
    const int saved_ncol = NColor;
    const int saved_rm = ReconstructionMethod;
    const int saved_rs = RiemannSolver;
    const Real saved_theta = Theta_Limiter;
    const Real saved_dfloor = DensityFloor;
    const Real saved_tfloor = TemperatureFloor;
    NSpecies = 0;
    NColor = 0;
    ReconstructionMethod = PLM;
    RiemannSolver = HLLC;
    Theta_Limiter = Real(1.5);
    DensityFloor = Real(1.0e-20);
    TemperatureFloor = Real(1.0e-10);
    SelfGravity = 1;
    HydroMethod = HD_RK;
    TimeStepping = 2;
    MaximumRefinementLevel = 2;
    const int p0 = 0;
    const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

    const int p_act[3] = {8, 8, 8};
    const FLOAT p_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT p_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid parent;
    setup_cartesian_grid(parent, p0, 0, p_act, p_le, p_re);

    const int c_act[3] = {8, 8, 8};
    const FLOAT c_le[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT c_re[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
    grid child;
    setup_cartesian_grid(child, p1, 1, c_act, c_le, c_re);

    int nbf5 = 5;
    int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    if (MyProcessorNumber == p0) {
      CHECK(parent.AddFields(ftypes, 5) != FAIL);
      const int psz =
          parent.GetGridDimension(0) * parent.GetGridDimension(1) * parent.GetGridDimension(2);
      std::fill_n(parent.AccessBaryonField(0), psz, Real(1.0));
      std::fill_n(parent.AccessBaryonField(1), psz, Real(2.0));
      for (int f = 2; f < 5; ++f) {
        std::fill_n(parent.AccessBaryonField(f), psz, Real(0.0));
      }
      parent.AllocateAccelSlab(psz, false);
    } else {
      parent.SetNumberOfBaryonFields(nbf5);
    }
    if (MyProcessorNumber == p1) {
      CHECK(child.AddFields(ftypes, 5) != FAIL);
      const int csz =
          child.GetGridDimension(0) * child.GetGridDimension(1) * child.GetGridDimension(2);
      child.AllocateAccelSlab(csz, true);
    } else {
      child.SetNumberOfBaryonFields(nbf5);
    }

    HierarchyEntry he_p{}, he_c{};
    he_p.GridData = &parent;
    he_p.NextGridNextLevel = &he_c;
    he_c.GridData = &child;
    he_c.ParentGrid = &he_p;
    HierarchyEntry *grids_l0[1] = {&he_p};
    HierarchyEntry *grids_l1[1] = {&he_c};
    std::vector<int> order_l0 = {0};
    int nsub_l0[1] = {0};
    fluxes **sflux_l0[1] = {nullptr};
    int lcycle[MAX_DEPTH_OF_HIERARCHY] = {0};
    SiblingGridList sib_l0[1]{};
    SiblingGridList sib_l1[1]{};
    LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    AddLevel(larr, &he_p, 0);
    // S-4: AddLevel must stamp GridLevel on every registered grid!
    CHECK(parent.GetLevel() == 0);
    CHECK(child.GetLevel() == 1);

    parent.SetTime(FLOAT(0.0));
    parent.SetTimeStep(Real(0.01));
    const int loc_l0 = (MyProcessorNumber == p0) ? 1 : 0;

    // Coarse step 0: t = 0 -> 0.01
    if (MyProcessorNumber == p0) {
      parent.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
      const int psz =
          parent.GetGridDimension(0) * parent.GetGridDimension(1) * parent.GetGridDimension(2);
      for (int d = 0; d < 3; ++d) {
        std::fill_n(parent.GetAccelerationFieldHost(d), psz, Real(0.1));
      }
    }
    Real norm = Real(0.0);
    CHECK(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
              /*stage=*/0, grids_l0, order_l0, 1, loc_l0, /*level=*/0, lcycle, nsub_l0, sflux_l0,
              &meta, nullptr, sib_l0, larr[0], larr, nullptr, &norm, Real(0.01), false) == SUCCESS);
    parent.SetTimeNextTimestep();  // Time = 0.01 on ALL ranks!

    // Coarse step 1: t = 0.01 -> 0.02 (AdvanceLevelRK2Stage advances OldTime -> 0.01 on ALL ranks)
    if (MyProcessorNumber == p0) {
      parent.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
      const int psz =
          parent.GetGridDimension(0) * parent.GetGridDimension(1) * parent.GetGridDimension(2);
      for (int d = 0; d < 3; ++d) {
        std::fill_n(parent.GetAccelerationFieldHost(d), psz, Real(0.2));
      }
    }
    CHECK(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
              /*stage=*/0, grids_l0, order_l0, 1, loc_l0, /*level=*/0, lcycle, nsub_l0, sflux_l0,
              &meta, nullptr, sib_l0, larr[0], larr, nullptr, &norm, Real(0.01), false) == SUCCESS);
    CHECK(std::abs(static_cast<double>(parent.ReturnOldTime() - FLOAT(0.01))) < 1.0e-7);
    parent.SetTimeNextTimestep();  // Time = 0.02 on ALL ranks!
    if (MyProcessorNumber == p0) {
      parent.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
      const int psz =
          parent.GetGridDimension(0) * parent.GetGridDimension(1) * parent.GetGridDimension(2);
      for (int d = 0; d < 3; ++d) {
        std::fill_n(parent.GetAccelerationFieldHost(d), psz, Real(0.4));
      }
    }

    // Child at Time = 0.014: coef1 = 0.6 * 0.2 + coef2 = 0.4 * 0.4 = 0.28!
    // (Under C-3 bug, remote parent had OldTime = 0.0 -> coef1 = 0.3 -> 0.2*0.3 + 0.4*0.7 = 0.34!)
    child.SetTime(FLOAT(0.014));
    enzo::mpi::invalidate_level_neighborhood_plans();
    CHECK(SetAccelerationBoundary(grids_l1, 1, sib_l1, 1, &meta, nullptr, larr[1], 0) == SUCCESS);
    if (MyProcessorNumber == p1) {
      child.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      const int cd0 = child.GetGridDimension(0);
      const int cd1 = child.GetGridDimension(1);
      const int gs0 = child.GetGridStartIndex(0);
      const int gs1 = child.GetGridStartIndex(1);
      const int gs2 = child.GetGridStartIndex(2);
      const int idx_gh = (gs2 * cd1 + gs1) * cd0 + (gs0 - 1);
      for (int d = 0; d < 3; ++d) {
        CHECK(std::abs(child.GetAccelerationFieldHost(d)[idx_gh] - Real(0.28)) < Real(50.0) * kTol);
      }
    }
    delete larr[0];
    delete larr[1];
    NSpecies = saved_nsp;
    NColor = saved_ncol;
    ReconstructionMethod = saved_rm;
    RiemannSolver = saved_rs;
    Theta_Limiter = saved_theta;
    DensityFloor = saved_dfloor;
    TemperatureFloor = saved_tfloor;
    enzo::mpi::invalidate_level_neighborhood_plans();
  }

  // 8d. 2D (GridRank == 2) + ExternalGravity (S-1) prolongation & reflecting boundary check!
  {
    TopGridData meta2d{};
    SetDefaultGlobalValues(meta2d);
    SelfGravity = 0;
    ExternalGravity = 1;
    HydroMethod = PPM_DirectEuler;
    InterpolationMethod = SecondOrderA;
    MaximumRefinementLevel = 2;
    RefineBy = 2;
    meta2d.TopGridRank = 2;
    meta2d.TopGridDims[0] = 16;
    meta2d.TopGridDims[1] = 16;
    meta2d.TopGridDims[2] = 1;
    meta2d.LeftFaceBoundaryCondition[0] = reflecting;
    meta2d.RightFaceBoundaryCondition[0] = periodic;
    meta2d.LeftFaceBoundaryCondition[1] = periodic;
    meta2d.RightFaceBoundaryCondition[1] = periodic;

    int p_dims[3] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones, 1};
    FLOAT p_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT p_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid p2d;
    p2d.SetProcessorNumber(0);
    p2d.PrepareGrid(2, p_dims, p_le, p_re, 0);

    int c_dims[3] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones, 1};
    FLOAT c_le[3] = {FLOAT(0.0), FLOAT(0.25), FLOAT(0.0)};
    FLOAT c_re[3] = {FLOAT(0.25), FLOAT(0.50), FLOAT(1.0)};
    grid c2d;
    c2d.SetProcessorNumber(0);
    c2d.PrepareGrid(2, c_dims, c_le, c_re, 0);

    int nbf4 = 4;
    int ftypes[4] = {Density, TotalEnergy, Velocity1, Velocity2};
    if (MyProcessorNumber == 0) {
      CHECK(p2d.AddFields(ftypes, 4) != FAIL);
      CHECK(c2d.AddFields(ftypes, 4) != FAIL);
      const int psz = p2d.GetGridDimension(0) * p2d.GetGridDimension(1);
      const int csz = c2d.GetGridDimension(0) * c2d.GetGridDimension(1);
      for (int f = 0; f < 4; ++f) {
        std::fill_n(p2d.AccessBaryonField(f), psz, Real(1.0));
        std::fill_n(c2d.AccessBaryonField(f), csz, Real(1.0));
      }
      p2d.AllocateAccelSlab(psz, false);
      c2d.AllocateAccelSlab(csz, false);
      std::fill_n(p2d.GetAccelerationFieldHost(0), psz, Real(6.0));
      std::fill_n(p2d.GetAccelerationFieldHost(1), psz, Real(-4.0));
      std::fill_n(c2d.GetAccelerationFieldHost(0), csz, Real(9.0));
      std::fill_n(c2d.GetAccelerationFieldHost(1), csz, Real(-3.0));
    } else {
      p2d.SetNumberOfBaryonFields(nbf4);
      c2d.SetNumberOfBaryonFields(nbf4);
    }

    p2d.SetTime(FLOAT(0.0));
    // ExternalGravity = 1 must snapshot OldAccelerationField when copy_old_accel = true!
    CHECK(p2d.CopyBaryonFieldToOldBaryonField(/*copy_old_accel=*/true) == SUCCESS);
    if (MyProcessorNumber == 0) {
      CHECK(p2d.GetOldAccelerationFieldHost(0) != nullptr);
    }
    p2d.SetTime(FLOAT(1.0));
    c2d.SetTime(FLOAT(0.5));

    HierarchyEntry he_p2{}, he_c2{};
    he_p2.GridData = &p2d;
    he_p2.NextGridNextLevel = &he_c2;
    he_c2.GridData = &c2d;
    he_c2.ParentGrid = &he_p2;
    HierarchyEntry *grids2[1] = {&he_c2};
    SiblingGridList sib2[1]{};
    LevelHierarchyEntry lhe2{};
    lhe2.GridData = &c2d;
    lhe2.GridHierarchyEntry = &he_c2;

    enzo::mpi::invalidate_level_neighborhood_plans();
    CHECK(SetAccelerationBoundary(grids2, 1, sib2, 1, &meta2d, nullptr, &lhe2, 0) == SUCCESS);
    enzo::mpi::invalidate_level_neighborhood_plans();
    if (MyProcessorNumber == 0) {
      c2d.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      const int cd0 = c2d.GetGridDimension(0);
      const int gs0 = c2d.GetGridStartIndex(0);
      const int ge0 = c2d.GetGridEndIndex(0);
      const int gs1 = c2d.GetGridStartIndex(1);
      // Right interior x-ghost ge0 + 1 was prolonged from parent (6.0, -4.0):
      const int idx_r = gs1 * cd0 + (ge0 + 1);
      CHECK(std::abs(c2d.GetAccelerationFieldHost(0)[idx_r] - Real(6.0)) < kTol);
      CHECK(std::abs(c2d.GetAccelerationFieldHost(1)[idx_r] - Real(-4.0)) < kTol);
      // Left external reflecting x-ghost gs0 - 1 negated active c2d ax (+9 -> -9) & preserved ay:
      const int idx_l = gs1 * cd0 + (gs0 - 1);
      CHECK(std::abs(c2d.GetAccelerationFieldHost(0)[idx_l] - Real(-9.0)) < kTol);
      CHECK(std::abs(c2d.GetAccelerationFieldHost(1)[idx_l] - Real(-3.0)) < kTol);
    }
  }

  SelfGravity = saved_grav;
  ExternalGravity = saved_ext_grav;
  MaximumRefinementLevel = saved_max_lvl;
  HydroMethod = saved_hm;
  TimeStepping = saved_ts;
  InterpolationMethod = saved_im;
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

  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 16;
  meta.TopGridDims[1] = 16;
  meta.TopGridDims[2] = 16;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
  }
  RefineBy = 2;

  enzo::target::initialize_device_runtime(MyProcessorNumber);
#ifdef USE_MPI
  if (enzo::target::gpu_active() && NumberOfProcessors > 1) {
    enzo::mpi::NodeGpuIpcP2P::init_all_channels_collective();
  }
#endif

  enzo::mpi::invalidate_level_neighborhood_plans();
  test_parent_to_child_prolongation(meta);
  enzo::mpi::invalidate_level_neighborhood_plans();
  test_mhd_ct_sibling_accel_halo(meta);
  enzo::mpi::invalidate_level_neighborhood_plans();
  test_zeus_staggered_acceleration_prolongation();
  test_reflecting_external_acceleration_boundary();
  test_shearing_box_acceleration_copy();
  test_leaf_level_old_accel_elision();
  test_companion_cleanups();
  test_critique_c1_c2_c3_and_2d(meta);

  if (MyProcessorNumber == 0) {
    std::printf("test_acceleration_boundary: ALL TESTS PASSED (ranks=%d, gpu_active=%d)\n",
                static_cast<int>(NumberOfProcessors), enzo::target::gpu_active() ? 1 : 0);
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  enzo::mpi::free_registered_types();
  MPI_Finalize();
#endif
  return 0;
}
