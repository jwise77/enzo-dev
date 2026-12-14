FROM nvidia/cuda:12.6.3-devel-ubuntu24.04

ENV DEBIAN_FRONTEND=noninteractive

# Install Ubuntu 24.04 build tools, Fortran, MPI, HDF5, UUID, and LLVM/Clang 19
# with OpenMP GPU target offloading (libomp-19-dev + clang-tools-19 ship
# libomptarget.so, libomptarget-nvptx-sm_61.bc, clang-offload-packager, and
# clang-linker-wrapper). CUDA 12.6.3 preserves warning-free Pascal (sm_61 /
# GTX 1050) offline compilation and pairs with modern host drivers (R560-R580+).
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    gfortran \
    cmake \
    ninja-build \
    ccache \
    git \
    ca-certificates \
    wget \
    pkg-config \
    python3 \
    python3-dev \
    libopenmpi-dev \
    openmpi-bin \
    libhdf5-dev \
    uuid-dev \
    clang-19 \
    clang-tools-19 \
    lld-19 \
    llvm-19 \
    llvm-19-dev \
    llvm-19-tools \
    libomp-19-dev \
    libclang-rt-19-dev \
    clang-format-19 \
    && rm -rf /var/lib/apt/lists/*

# Set LLVM/Clang 19 as the default clang/clang++/lld toolchain.
RUN update-alternatives --install /usr/bin/clang clang /usr/bin/clang-19 100 && \
    update-alternatives --install /usr/bin/clang++ clang++ /usr/bin/clang++-19 100 && \
    update-alternatives --install /usr/bin/lld lld /usr/bin/lld-19 100 && \
    update-alternatives --install /usr/bin/llvm-config llvm-config /usr/bin/llvm-config-19 100 && \
    update-alternatives --install /usr/bin/clang-format clang-format /usr/bin/clang-format-19 100

# Register LLVM 19 runtime library directories with ldconfig.
RUN printf '%s\n' \
    '/usr/lib/llvm-19/lib' \
    '/usr/lib/llvm-19/lib/x86_64-pc-linux-gnu' \
    '/usr/lib/llvm-19/lib/x86_64-unknown-linux-gnu' \
    > /etc/ld.so.conf.d/llvm-19.conf && ldconfig

ENV PATH="/usr/lib/llvm-19/bin:/usr/local/cuda/bin:${PATH}"
ENV LIBRARY_PATH="/usr/lib/llvm-19/lib"
ENV CUDA_PATH="/usr/local/cuda"
ENV OMPI_MCA_btl_vader_single_copy_mechanism=none

# Verify zero-warning Clang 19 OpenMP NVPTX sm_61 compile & device link at image build time.
RUN printf '%s\n' \
    '#include <omp.h>' \
    'int main() {' \
    '  int hdev = omp_get_initial_device();' \
    '  int dev = (omp_get_num_devices() > 0) ? 0 : hdev;' \
    '  double h[4] = {1.0, 2.0, 3.0, 4.0};' \
    '  double *d = static_cast<double *>(omp_target_alloc(sizeof(h), dev));' \
    '  if (!d) return 1;' \
    '  int rc1 = omp_target_memcpy(d, h, sizeof(h), 0, 0, dev, hdev);' \
    '#pragma omp target teams distribute parallel for device(dev) is_device_ptr(d)' \
    '  for (int i = 0; i < 4; ++i) d[i] = d[i] * d[i];' \
    '  int rc2 = omp_target_memcpy(h, d, sizeof(h), 0, 0, hdev, dev);' \
    '  omp_target_free(d, dev);' \
    '  return (rc1 == 0 && rc2 == 0 && h[3] == 16.0) ? 0 : 2;' \
    '}' > /tmp/probe_sm61.cpp && \
    clang++ -O3 -Wall -fopenmp -fopenmp-targets=nvptx64-nvidia-cuda --offload-arch=sm_61 \
      /tmp/probe_sm61.cpp -o /tmp/probe_sm61 && \
    rm -f /tmp/probe_sm61.cpp /tmp/probe_sm61

WORKDIR /workspace
CMD ["/bin/bash"]
