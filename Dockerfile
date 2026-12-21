FROM nvidia/cuda:12.6.3-devel-ubuntu24.04

ENV DEBIAN_FRONTEND=noninteractive

# Install Ubuntu 24.04 build tools, Fortran, MPI, HDF5, UUID, and LLVM/Clang 23
# (from apt.llvm.org) with OpenMP GPU target offloading (libomp-23-dev,
# clang-tools-23, and liboffload-23-dev when packaged separately). CUDA 12.6.3
# preserves warning-free Pascal (sm_61 / GTX 1050) offline compilation and pairs
# with modern host drivers (R560-R580+).
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    gfortran \
    cmake \
    ninja-build \
    ccache \
    git \
    ca-certificates \
    gnupg \
    wget \
    pkg-config \
    python3 \
    python3-dev \
    libopenmpi-dev \
    openmpi-bin \
    libhdf5-dev \
    uuid-dev \
    && install -d -m 0755 /usr/share/keyrings \
    && wget -qO- https://apt.llvm.org/llvm-snapshot.gpg.key \
       | gpg --dearmor -o /usr/share/keyrings/llvm-snapshot.gpg \
    && echo "deb [signed-by=/usr/share/keyrings/llvm-snapshot.gpg] http://apt.llvm.org/noble/ llvm-toolchain-noble-23 main" \
       > /etc/apt/sources.list.d/llvm-23.list \
    && apt-get update \
    && apt-get install -y --no-install-recommends \
       clang-23 \
       clang-tools-23 \
       lld-23 \
       llvm-23 \
       llvm-23-dev \
       llvm-23-tools \
       libomp-23-dev \
       libclang-rt-23-dev \
       clang-format-23 \
    && (apt-cache show liboffload-23-dev >/dev/null 2>&1 \
        && apt-get install -y --no-install-recommends liboffload-23-dev \
        || true) \
    && rm -rf /var/lib/apt/lists/*

# Set LLVM/Clang 23 as the default clang/clang++/lld toolchain.
RUN update-alternatives --install /usr/bin/clang clang /usr/bin/clang-23 100 && \
    update-alternatives --install /usr/bin/clang++ clang++ /usr/bin/clang++-23 100 && \
    update-alternatives --install /usr/bin/lld lld /usr/bin/lld-23 100 && \
    update-alternatives --install /usr/bin/llvm-config llvm-config /usr/bin/llvm-config-23 100 && \
    update-alternatives --install /usr/bin/clang-format clang-format /usr/bin/clang-format-23 100

# Register LLVM 23 runtime library directories with ldconfig.
RUN printf '%s\n' \
    '/usr/lib/llvm-23/lib' \
    '/usr/lib/llvm-23/lib/x86_64-pc-linux-gnu' \
    '/usr/lib/llvm-23/lib/x86_64-unknown-linux-gnu' \
    > /etc/ld.so.conf.d/llvm-23.conf && ldconfig

ENV PATH="/usr/lib/llvm-23/bin:/usr/local/cuda/bin:${PATH}"
ENV LIBRARY_PATH="/usr/lib/llvm-23/lib"
ENV CUDA_PATH="/usr/local/cuda"
ENV OMPI_MCA_btl_vader_single_copy_mechanism=none

# apt.llvm.org's liboffload-23-dev/libomp-23-dev omits the NVPTX DeviceRTL
# bitcode (libomptarget-nvptx.bc / libompdevice.a). Compile the 14 DeviceRTL
# sources from llvm-project release/23.x directly with the installed Clang 23.
RUN git clone --depth 1 --filter=blob:none --sparse --branch release/23.x \
        https://github.com/llvm/llvm-project.git /tmp/llvm-devrtl && \
    git -C /tmp/llvm-devrtl sparse-checkout set openmp/device offload/include libc && \
    mkdir -p /tmp/devrtl-build /usr/lib/llvm-23/lib/nvptx64-nvidia-cuda && \
    for f in /tmp/llvm-devrtl/openmp/device/src/*.cpp; do \
        base="$(basename "${f}" .cpp)"; \
        clang++-23 -O3 -flto -fvisibility=hidden -nogpulib -nostdlibinc \
            -fno-rtti -fno-exceptions -fconvergent-functions -Wno-unknown-cuda-version \
            --target=nvptx64-nvidia-cuda --cuda-feature=+ptx63 \
            -mllvm -vectorize-slp=false \
            -DSHARED_SCRATCHPAD_SIZE=512 \
            -I/tmp/llvm-devrtl/openmp/device/include \
            -I/tmp/llvm-devrtl/libc \
            -I/tmp/llvm-devrtl/offload/include \
            -c "${f}" -o "/tmp/devrtl-build/${base}.bc" || exit 1; \
    done && \
    llvm-link-23 /tmp/devrtl-build/*.bc -o /usr/lib/llvm-23/lib/nvptx64-nvidia-cuda/libomptarget-nvptx.bc && \
    ln -sf /usr/lib/llvm-23/lib/nvptx64-nvidia-cuda/libomptarget-nvptx.bc /usr/lib/llvm-23/lib/libomptarget-nvptx.bc && \
    llvm-ar-23 rcs /usr/lib/llvm-23/lib/nvptx64-nvidia-cuda/libompdevice.a \
        /usr/lib/llvm-23/lib/nvptx64-nvidia-cuda/libomptarget-nvptx.bc && \
    rm -rf /tmp/llvm-devrtl /tmp/devrtl-build

# Verify zero-warning Clang 23 OpenMP NVPTX sm_61 compile & device link at image build time.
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
