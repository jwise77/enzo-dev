/***********************************************************************
/
/  MORAY RT GPU GRAPH KERNELS — NVIDIA CUDA / AMD HIP WRAPPER
/
************************************************************************/

#define ENZO_GPU_GRAPH_DEVICE 1
#if defined(__HIPCC__)
#define ENZO_GPU_GRAPH_HIP 1
#else
#define ENZO_GPU_GRAPH_CUDA 1
#endif

#include "graph/EnzoGraphKernels_Moray_Impl.h"
