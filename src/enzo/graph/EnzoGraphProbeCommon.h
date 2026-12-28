/***********************************************************************
/
/  SINGLE-SOURCE PROBE MATH & STATE FOR GPU GRAPH RUNTIME TESTS
/
/  PURPOSE:
/    Shared across host CPU, OpenMP target offload, Intel CLC++2021
/    SPIR-V, NVIDIA CUDA (`-x cuda`), and AMD HIP (`-x hip`) to validate
/    single-source ENZO_HD compilation and exact device/host parity.
/
************************************************************************/

#ifndef ENZO_GRAPH_PROBE_COMMON_H_
#define ENZO_GRAPH_PROBE_COMMON_H_

#if defined(__CUDACC__) || defined(__HIP__)
#define ENZO_PROBE_HD __host__ __device__
#else
#define ENZO_PROBE_HD
#endif

namespace enzo::graph::probe {

// Device-resident control block shared across Tier A (WHILE/IF) and
// Tier B/B+ (predicated / hardware-indirect burst) loop tests.
struct ProbeLoopState {
  int iter;
  int max_iters;
  int bailout_at;
  int bailed_out;
  int executed_steps;
  int active_branch;
};

struct ProbeGroupCount {
  unsigned int gx;
  unsigned int gy;
  unsigned int gz;
};

ENZO_PROBE_HD inline float probe_step_formula(float x, float scale, float bias) {
  return x * scale + bias;
}

}  // namespace enzo::graph::probe

#endif  // ENZO_GRAPH_PROBE_COMMON_H_
