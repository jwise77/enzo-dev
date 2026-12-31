/***********************************************************************
/
/  SHARED GPU GRAPH KERNEL UMBRELLA FOR `enzo_sbc_blob`
/
/  PURPOSE:
/    Single umbrella header assembling all domain-specific direct and
/    host-free GPU graph kernel entry points for:
/      - `EnzoGraphKernels_SBC.clcpp` (Intel Level Zero SPIR-V)
/      - `EnzoGraphKernels_SBC.cu`    (NVIDIA CUDA / AMD HIP)
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_SBC_IMPL_H_
#define ENZO_GRAPH_KERNELS_SBC_IMPL_H_

#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "graph/kernels/DirectKernels_HostFree.h"
#include "graph/kernels/DirectKernels_ParticleStar.h"
#include "graph/kernels/DirectKernels_PdfUfg.h"
#include "graph/kernels/DirectKernels_RhRebin.h"
#include "graph/kernels/DirectKernels_SbcGrav.h"

#endif  // ENZO_GRAPH_KERNELS_SBC_IMPL_H_
