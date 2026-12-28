/***********************************************************************
/
/  NVIDIA CUDA / AMD HIP GPU GRAPH PROBE KERNELS
/
************************************************************************/

#include "graph/EnzoGraphKernelCompat.h"
#include "graph/EnzoGraphProbeCommon.h"

#if defined(__CUDACC__) && defined(CUDART_VERSION) && (CUDART_VERSION >= 12040)
#include <cuda_device_runtime_api.h>
#define ENZO_HAVE_CUDA_GRAPH_COND_DEVICE 1
#else
#define ENZO_HAVE_CUDA_GRAPH_COND_DEVICE 0
#endif

using enzo::graph::probe::probe_step_formula;
using enzo::graph::probe::ProbeLoopState;

ENZO_GRAPH_GLOBAL void enzo_probe_scale_add(ENZO_GRAPH_PTR(float) data, float scale, float bias,
                                            int n) {
  const int i = ENZO_GRAPH_GID_X();
  if (i < n) {
    data[i] = probe_step_formula(data[i], scale, bias);
  }
}

ENZO_GRAPH_GLOBAL void enzo_probe_schedule_predicated(ENZO_GRAPH_PTR(ProbeLoopState) st) {
  if (ENZO_GRAPH_GID_X() == 0) {
    const int cur = st->iter;
    if (st->bailed_out == 0 && cur < st->max_iters && cur < st->bailout_at) {
      st->iter = cur + 1;
      st->active_branch = 1;
    } else {
      if (cur >= st->bailout_at && cur < st->max_iters) {
        st->bailed_out = 1;
      }
      st->active_branch = 0;
    }
  }
}

ENZO_GRAPH_GLOBAL void enzo_probe_predicated_step(ENZO_GRAPH_PTR(float) data,
                                                  ENZO_GRAPH_PTR(ProbeLoopState) st, float scale,
                                                  float bias, int n) {
  if (st->active_branch == 0) {
    return;
  }
  const int i = ENZO_GRAPH_GID_X();
  if (i < n) {
    data[i] = probe_step_formula(data[i], scale, bias);
  }
  if (i == 0) {
    st->executed_steps += 1;
  }
}

#if ENZO_HAVE_CUDA_GRAPH_COND_DEVICE
ENZO_GRAPH_GLOBAL void enzo_probe_schedule_while(ENZO_GRAPH_PTR(ProbeLoopState) st,
                                                 cudaGraphConditionalHandle while_handle,
                                                 cudaGraphConditionalHandle if_handle) {
  if (ENZO_GRAPH_GID_X() == 0) {
    const int cur = st->iter;
    if (st->bailed_out == 0 && cur < st->max_iters && cur < st->bailout_at) {
      st->iter = cur + 1;
      st->active_branch = 1;
      cudaGraphSetConditional(if_handle, 1u);
      cudaGraphSetConditional(while_handle, 1u);
    } else {
      if (cur >= st->bailout_at && cur < st->max_iters) {
        st->bailed_out = 1;
      }
      st->active_branch = 0;
      cudaGraphSetConditional(if_handle, 0u);
      cudaGraphSetConditional(while_handle, 0u);
    }
  }
}
#endif
