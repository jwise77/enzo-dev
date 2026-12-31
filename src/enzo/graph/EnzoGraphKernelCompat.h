/***********************************************************************
/
/  PORTABLE DEVICE KERNEL COMPATIBILITY MACROS (CUDA / HIP / CLC++2021)
/
/  PURPOSE:
/    Allows thin GPU graph kernel wrappers and single-source physics
/    headers to compile cleanly across NVIDIA CUDA (`-x cuda`), AMD HIP
/    (`-x hip`), and Intel Level Zero SPIR-V (`-x cl -cl-std=CLC++2021`).
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNEL_COMPAT_H_
#define ENZO_GRAPH_KERNEL_COMPAT_H_

#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
#define ENZO_GRAPH_GLOBAL extern "C" kernel
#define ENZO_GRAPH_PTR(T) global T *
#define ENZO_GRAPH_CPTR(T) const global T *
#define ENZO_GRAPH_SHARED local
#define ENZO_GRAPH_LAUNCH_BOUNDS(max_t, min_b)
#define ENZO_GRAPH_GID_X() static_cast<int>(get_global_id(0))
#define ENZO_GRAPH_LID_X() static_cast<int>(get_local_id(0))
#define ENZO_GRAPH_BID_X() static_cast<int>(get_group_id(0))
#define ENZO_GRAPH_BDIM_X() static_cast<int>(get_local_size(0))
#define ENZO_GRAPH_GDIM_X() static_cast<int>(get_num_groups(0))
#elif defined(__CUDACC__) || defined(__HIP__)
#define ENZO_GRAPH_GLOBAL extern "C" __global__
#define ENZO_GRAPH_PTR(T) T *
#define ENZO_GRAPH_CPTR(T) const T *
#define ENZO_GRAPH_SHARED __shared__
#define ENZO_GRAPH_LAUNCH_BOUNDS(max_t, min_b) __launch_bounds__(max_t, min_b)
#define ENZO_GRAPH_GID_X() static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x)
#define ENZO_GRAPH_LID_X() static_cast<int>(threadIdx.x)
#define ENZO_GRAPH_BID_X() static_cast<int>(blockIdx.x)
#define ENZO_GRAPH_BDIM_X() static_cast<int>(blockDim.x)
#define ENZO_GRAPH_GDIM_X() static_cast<int>(gridDim.x)
#else
#define ENZO_GRAPH_GLOBAL
#define ENZO_GRAPH_PTR(T) T *
#define ENZO_GRAPH_CPTR(T) const T *
#define ENZO_GRAPH_SHARED
#define ENZO_GRAPH_LAUNCH_BOUNDS(max_t, min_b)
#define ENZO_GRAPH_GID_X() 0
#define ENZO_GRAPH_LID_X() 0
#define ENZO_GRAPH_BID_X() 0
#define ENZO_GRAPH_BDIM_X() 1
#define ENZO_GRAPH_GDIM_X() 1
#endif

#endif  // ENZO_GRAPH_KERNEL_COMPAT_H_
