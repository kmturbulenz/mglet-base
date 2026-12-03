#pragma once

#include <cstddef>

#include "gpu_check.h"

namespace mglet::gpu {

inline std::size_t max_lds_size_per_block() {
    int device;
    int bytes;
#if defined(_MGLET_HIP_)
    GPU_CHECK(hipGetDevice(&device));
    GPU_CHECK(hipDeviceGetAttribute(
        &bytes, hipDeviceAttributeMaxSharedMemoryPerBlock, device));
#elif defined(_MGLET_CUDA_)
    GPU_CHECK(cudaGetDevice(&device));
    GPU_CHECK(cudaDeviceGetAttribute(
        &bytes, cudaDevAttrMaxSharedMemoryPerBlock, device));
#endif
    if (bytes <= 0) MGLET_ERRR();
    return static_cast<std::size_t>(bytes);
}

} // namespace mglet::gpu
