// Unit tests for EnzoScratchPool.h (per-rank segmented-slab RAII pool)
// and EnzoGridContext.h (pure-core field-index bundles & time policies).

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <stdexcept>

#include "EnzoGridContext.h"
#include "EnzoScratchPool.h"
#include "EnzoTestHelpers.h"

namespace {

int g_failures = 0;

void test_scratch_pointer_stability_and_reuse() {
  enzo::ScratchScope::reset_pool();
  ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 0);
  ENZO_TEST_REQUIRE(enzo::ScratchScope::total_slabs() == 0);
  ENZO_TEST_REQUIRE(enzo::ScratchScope::grow_events() == 0);

  enzo::Real *first_p1 = nullptr;
  enzo::Real *first_p2 = nullptr;

  {
    enzo::ScratchScope scope;
    enzo::Real *p1 = scope.alloc<enzo::Real>(32);
    for (std::size_t i = 0; i < 32; ++i) {
      p1[i] = static_cast<enzo::Real>(i + 1);
    }

    // Allocating a much larger second slab must never invalidate p1.
    enzo::Real *p2 = scope.alloc<enzo::Real>(8192);
    ENZO_TEST_REQUIRE(p1 != p2);
    for (std::size_t i = 0; i < 32; ++i) {
      ENZO_TEST_REQUIRE(p1[i] == static_cast<enzo::Real>(i + 1));
    }

    first_p1 = p1;
    first_p2 = p2;
    ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 2);
  }

  ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 0);
  const std::size_t grows_after_warm = enzo::ScratchScope::grow_events();
  ENZO_TEST_REQUIRE(grows_after_warm == 2);

  // Subsequent steps with <= high-water sizes must reuse the exact same slabs
  // with zero additional heap growth events.
  for (int step = 0; step < 5; ++step) {
    enzo::ScratchScope scope;
    enzo::Real *p1 = scope.alloc<enzo::Real>(32);
    enzo::Real *p2 = scope.alloc<enzo::Real>(4096);
    ENZO_TEST_REQUIRE(p1 == first_p1);
    ENZO_TEST_REQUIRE(p2 == first_p2);
  }
  ENZO_TEST_REQUIRE(enzo::ScratchScope::grow_events() == grows_after_warm);
}

void test_scratch_nesting_and_zero_init() {
  enzo::ScratchScope::reset_pool();

  {
    enzo::ScratchScope outer;
    enzo::Real *outer_buf = outer.alloc<enzo::Real>(64);
    for (std::size_t i = 0; i < 64; ++i) {
      outer_buf[i] = static_cast<enzo::Real>(100 + i);
    }
    ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 1);

    enzo::Real *inner_a_ptr = nullptr;
    {
      // Simulates nested Grid method call (e.g. FindShocks -> ComputeTemperatureField).
      enzo::ScratchScope inner;
      inner_a_ptr = inner.alloc<enzo::Real>(128);
      ENZO_TEST_REQUIRE(inner_a_ptr != outer_buf);
      for (std::size_t i = 0; i < 128; ++i) {
        inner_a_ptr[i] = static_cast<enzo::Real>(-7.5);
      }
      ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 2);
    }

    ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 1);
    const std::size_t grows_before_sibling = enzo::ScratchScope::grow_events();

    {
      // Sibling inner scope must reuse the dirty slab and zero it via alloc_zeroed.
      enzo::ScratchScope inner_sibling;
      enzo::Real *zeroed = inner_sibling.alloc_zeroed<enzo::Real>(128);
      ENZO_TEST_REQUIRE(zeroed == inner_a_ptr);
      ENZO_TEST_REQUIRE(enzo::ScratchScope::grow_events() == grows_before_sibling);
      for (std::size_t i = 0; i < 128; ++i) {
        ENZO_TEST_REQUIRE(zeroed[i] == static_cast<enzo::Real>(0));
      }
    }

    // Outer buffer must remain completely untouched across inner scopes.
    for (std::size_t i = 0; i < 64; ++i) {
      ENZO_TEST_REQUIRE(outer_buf[i] == static_cast<enzo::Real>(100 + i));
    }
  }

  ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 0);
}

void test_scratch_alignment_zero_count_and_exceptions() {
  enzo::ScratchScope::reset_pool();

  {
    enzo::ScratchScope scope;
    char *c_ptr = scope.alloc<char>(1);
    std::int32_t *i_ptr = scope.alloc_zeroed<std::int32_t>(17);
    double *d_ptr = scope.alloc<double>(0);
    enzo::Coord *coord_ptr = scope.alloc<enzo::Coord>(4);

    ENZO_TEST_REQUIRE(c_ptr != nullptr);
    ENZO_TEST_REQUIRE(i_ptr != nullptr);
    ENZO_TEST_REQUIRE(d_ptr != nullptr);
    ENZO_TEST_REQUIRE(coord_ptr != nullptr);

    const std::size_t align = alignof(std::max_align_t);
    ENZO_TEST_REQUIRE((reinterpret_cast<std::uintptr_t>(c_ptr) % align) == 0);
    ENZO_TEST_REQUIRE((reinterpret_cast<std::uintptr_t>(i_ptr) % align) == 0);
    ENZO_TEST_REQUIRE((reinterpret_cast<std::uintptr_t>(d_ptr) % align) == 0);
    ENZO_TEST_REQUIRE((reinterpret_cast<std::uintptr_t>(coord_ptr) % align) == 0);

    for (int i = 0; i < 17; ++i) {
      ENZO_TEST_REQUIRE(i_ptr[i] == 0);
    }

    const std::size_t outer_active = enzo::ScratchScope::active_slabs();
    bool caught = false;
    try {
      enzo::ScratchScope inner;
      double *tmp = inner.alloc<double>(64);
      tmp[0] = 42.0;
      ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == outer_active + 1);
      throw std::runtime_error("test unwind");
    } catch (const std::runtime_error &) {
      caught = true;
    }
    ENZO_TEST_REQUIRE(caught);
    ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == outer_active);
  }

  ENZO_TEST_REQUIRE(enzo::ScratchScope::active_slabs() == 0);
  enzo::ScratchScope::reset_pool();
}

void test_grid_context_policies_and_bundles() {
  using enzo::Coord;
  using enzo::Real;
  using enzo::ctx::ColourFieldIndices;
  using enzo::ctx::CosmoUnitContext;
  using enzo::ctx::GridPhysicsContext;
  using enzo::ctx::PhysicsContextOptions;
  using enzo::ctx::TimeEvalPolicy;

  const auto t0 = static_cast<Coord>(10.0);
  const auto dt = static_cast<Real>(0.5);
  const auto t_custom = static_cast<Coord>(7.25);

  ENZO_TEST_NEAR(enzo::ctx::compute_eval_time(TimeEvalPolicy::AtGridTime, t0, dt, t_custom), t0,
                 static_cast<Coord>(10.0));
  ENZO_TEST_NEAR(enzo::ctx::compute_eval_time(TimeEvalPolicy::AtHalfStep, t0, dt, t_custom),
                 static_cast<Coord>(10.25), static_cast<Coord>(10.0));
  ENZO_TEST_NEAR(enzo::ctx::compute_eval_time(TimeEvalPolicy::AtCustomTime, t0, dt, t_custom),
                 t_custom, static_cast<Coord>(10.0));

  // Verify Grackle vs native Enzo expansion-factor policy:
  // native a stays 1.0 when non-comoving, while grackle_a_value applies
  // 1 / (1 + RadiationFieldRedshift) only when RadiationFieldRedshift > -1.
  CosmoUnitContext units;
  units.a = static_cast<Coord>(0.25);
  ENZO_TEST_NEAR(units.afloat(), static_cast<Real>(0.25), static_cast<Real>(1.0));
  ENZO_TEST_NEAR(units.grackle_a_value(true, static_cast<Real>(3.0)), 0.25, 1.0);
  ENZO_TEST_NEAR(units.grackle_a_value(false, static_cast<Real>(3.0)), 0.25, 1.0);
  ENZO_TEST_NEAR(units.grackle_a_value(false, static_cast<Real>(-1.0)), 1.0, 1.0);
  ENZO_TEST_NEAR(units.grackle_a_value(false, static_cast<Real>(-99999.0)), 1.0, 1.0);

  // Verify default POD initialization and ColourFieldIndices helpers.
  GridPhysicsContext ctx;
  ENZO_TEST_REQUIRE(ctx.size == 1);
  ENZO_TEST_REQUIRE(ctx.hydro.Dens == 0 && ctx.hydro.TE == 0 && ctx.hydro.CR == 0);
  ENZO_TEST_REQUIRE(ctx.mhd.B1 == 0 && ctx.mhd.Phi == 0 && !ctx.mhd.active);
  ENZO_TEST_REQUIRE(ctx.species.De == 0 && ctx.species.HDI == 0);
  ENZO_TEST_REQUIRE(ctx.rt.kphHI == 0 && ctx.rt.kdissH2II == 0);
  ENZO_TEST_REQUIRE(!ctx.colours.has_metals());
  ENZO_TEST_REQUIRE(ctx.colours.primary_metal() == -1);

  ColourFieldIndices c1;
  c1.SNColour = 7;
  ENZO_TEST_REQUIRE(c1.has_metals());
  ENZO_TEST_REQUIRE(c1.primary_metal() == 7);

  c1.Metal = 5;
  ENZO_TEST_REQUIRE(c1.has_metals());
  ENZO_TEST_REQUIRE(c1.primary_metal() == 5);

  const auto cool_opts = PhysicsContextOptions::Cooling();
  ENZO_TEST_REQUIRE(cool_opts.include_hydro && cool_opts.include_mhd && cool_opts.include_species &&
                    cool_opts.include_colours && cool_opts.include_rt && cool_opts.include_units);
  ENZO_TEST_REQUIRE(cool_opts.unit_time_policy == TimeEvalPolicy::AtGridTime);
  ENZO_TEST_REQUIRE(cool_opts.expansion_time_policy == TimeEvalPolicy::AtHalfStep);
}

}  // namespace

int main() {
  test_scratch_pointer_stability_and_reuse();
  test_scratch_nesting_and_zero_init();
  test_scratch_alignment_zero_count_and_exceptions();
  test_grid_context_policies_and_bundles();

  if (g_failures != 0) {
    std::fprintf(stderr, "test_grid_context_and_scratch: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("test_grid_context_and_scratch: all checks passed\n");
  return 0;
}
