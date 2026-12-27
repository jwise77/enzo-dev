/***********************************************************************
/
/  MONTE CARLO TRACER PARTICLE TYPES, PARAMETERS & COUNTER-BASED PRNG
/
/  PURPOSE:
/    Single-source POD configuration, wire transport structs, and
/    stateless deterministic counter-based uniform random generator
/    shared across host OpenMP and OpenMP target device execution for
/    Monte Carlo tracer particles (Genel et al. 2013, arXiv:1305.2195).
/
************************************************************************/

#ifndef ENZO_MCTP_MONTE_CARLO_TRACER_TYPES_H_
#define ENZO_MCTP_MONTE_CARLO_TRACER_TYPES_H_

#include <cstddef>
#include <cstdint>
#include <type_traits>

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::mctp {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kMaxMCTracerAttrs = 8;

enum class MCTracerCarrierType : std::uint8_t {
  kGasCell = 0,
  kStarParticle = 1,
  kActiveParticle = 2,
};

enum MCTracerFlagBits : std::uint8_t {
  kMCFlagNone = 0u,
  kMCFlagExchangedThisStep = 1u << 0,
  kMCFlagStagedFromFiner = 1u << 1,
  kMCFlagNeedsProlong = 1u << 2,
};

enum MCTracerHistoryAttrIndex : int {
  kMCAttrMaxTemperature = 0,
  kMCAttrMaxDensity = 1,
  kMCAttrMaxMach = 2,
  kMCAttrLastMaxTempTime = 3,
};

enum MCTracerStreamTag : std::uint32_t {
  kMCStreamSeed = 0x0010u,
  kMCStreamAdvect = 0x0020u,
  kMCStreamCoarseInflow = 0x0030u,
  kMCStreamProlong = 0x0040u,
  kMCStreamBaryonSink = 0x0050u,
  kMCStreamBaryonSource = 0x0060u,
};

struct MonteCarloTracerParameters {
  int Enabled = FALSE;
  int ParticlesPerCell = 0;
  Real TargetPacketMass = static_cast<Real>(0);
  PINT TargetTotalCount = 0;
  Coord CreationLeftEdge[MAX_DIMENSION] = {FLOAT_UNDEFINED, FLOAT_UNDEFINED, FLOAT_UNDEFINED};
  Coord CreationRightEdge[MAX_DIMENSION] = {FLOAT_UNDEFINED, FLOAT_UNDEFINED, FLOAT_UNDEFINED};
  int RecordHistory = 1;
  int NumAttributes = -1;
  int AddToRestart = FALSE;
  int IOFormat = 0;
  std::int64_t RandomSeed = 13052195LL;

  constexpr int history_num_attributes() const noexcept {
    return (RecordHistory >= 2) ? 4 : ((RecordHistory == 1) ? 2 : 0);
  }

  constexpr int effective_num_attributes() const noexcept {
    const int hist_n = history_num_attributes();
    const int req_n =
        (NumAttributes >= 0) ? ((NumAttributes > hist_n) ? NumAttributes : hist_n) : hist_n;
    return (req_n < 0) ? 0 : ((req_n > kMaxMCTracerAttrs) ? kMaxMCTracerAttrs : req_n);
  }
};

struct MCTracerWirePOD {
  PINT unique_id;
  PINT group_id;
  PINT carrier_id;
  Coord pos[3];
  Coord initial_pos[3];
  Coord creation_time;
  Real mass;
  Real attr[kMaxMCTracerAttrs];
  std::int32_t exchange_count;
  std::int32_t dst_grid_order_idx;
  std::int32_t dst_level;
  std::int32_t dst_cell_idx;
  std::int16_t old_level;
  std::uint8_t carrier_type;
  std::uint8_t flags;
};

static_assert(std::is_trivially_copyable_v<MCTracerWirePOD>,
              "MCTracerWirePOD must remain trivially copyable for SparseExchangeNBX");

struct CoarseInflowRequestPOD {
  std::int32_t coarse_grid_order_idx;
  std::int32_t coarse_cell_idx;
  std::int32_t fine_rank;
  std::int32_t fine_grid_order_idx;
  std::int32_t fine_cell_idx;
  std::int32_t fine_level;
  Coord fine_cell_center[3];
  Real delta_mass;
};

static_assert(std::is_trivially_copyable_v<CoarseInflowRequestPOD>,
              "CoarseInflowRequestPOD must remain trivially copyable for SparseExchangeNBX");

inline std::uint64_t mctp_mix64(std::uint64_t z) noexcept {
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Stateless 64-bit SplitMix-style counter hash mixing `seed`, tracer `uid`, packed
// `(cycle, level, stream)` step key, and optional `draw` index. Host/device pure helper.
inline std::uint64_t mctp_hash_counter(std::uint64_t seed, PINT uid, int cycle, int level,
                                       std::uint32_t stream, std::uint32_t draw = 0u) noexcept {
  std::uint64_t h = seed ^ 0x9e3779b97f4a7c15ULL;
  h = mctp_mix64(h ^ static_cast<std::uint64_t>(uid));
  const std::uint64_t step_key =
      (static_cast<std::uint64_t>(static_cast<std::uint32_t>(cycle)) << 32) |
      (static_cast<std::uint64_t>(static_cast<std::uint16_t>(level)) << 16) |
      static_cast<std::uint64_t>(stream & 0xFFFFu);
  h = mctp_mix64(h ^ step_key);
  if (draw != 0u) {
    h = mctp_mix64(h ^ (static_cast<std::uint64_t>(draw) * 0x517cc1b727220a95ULL));
  }
  return h;
}

// Maps `mctp_hash_counter` bits to a uniform variate in `[0, 1)` using full 53-bit FP64 or
// 24-bit FP32 mantissa precision. Host/device pure helper inside target declare region.
inline Real mctp_uniform01(std::uint64_t seed, PINT uid, int cycle, int level, std::uint32_t stream,
                           std::uint32_t draw = 0u) noexcept {
  const std::uint64_t bits = mctp_hash_counter(seed, uid, cycle, level, stream, draw);
  if constexpr (sizeof(Real) == 8) {
    constexpr double kInv2Pow53 = 1.0 / 9007199254740992.0;
    return static_cast<Real>(static_cast<double>(bits >> 11) * kInv2Pow53);
  } else {
    constexpr float kInv2Pow24 = 1.0f / 16777216.0f;
    return static_cast<Real>(static_cast<float>(bits >> 40) * kInv2Pow24);
  }
}

// End OpenMP target device-resident declaration region for MC tracer types and PRNG.
ENZO_END_DECLARE_TARGET

// Maps zero-based tracer attribute slot `attr_idx` to its canonical HDF5 dataset name
// (`MonteCarloTracer*`), falling back to `MonteCarloTracerAttributeExtra` outside `0..7`.
// Host-only helper returning a static string literal pointer.
inline const char *attribute_dataset_name(int attr_idx) noexcept {
  switch (attr_idx) {
    case kMCAttrMaxTemperature:
      return "MonteCarloTracerMaxTemperature";
    case kMCAttrMaxDensity:
      return "MonteCarloTracerMaxDensity";
    case kMCAttrMaxMach:
      return "MonteCarloTracerMaxMach";
    case kMCAttrLastMaxTempTime:
      return "MonteCarloTracerLastMaxTempTime";
    case 4:
      return "MonteCarloTracerAttribute4";
    case 5:
      return "MonteCarloTracerAttribute5";
    case 6:
      return "MonteCarloTracerAttribute6";
    case 7:
      return "MonteCarloTracerAttribute7";
    default:
      return "MonteCarloTracerAttributeExtra";
  }
}

}  // namespace enzo::mctp

inline enzo::mctp::MonteCarloTracerParameters MCTracerParams;

#endif  // ENZO_MCTP_MONTE_CARLO_TRACER_TYPES_H_
