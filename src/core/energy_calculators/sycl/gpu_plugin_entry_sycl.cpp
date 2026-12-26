/*
 * < SYCL GPU backend plugin - C entry points >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): C ABI of libcurcuma_sycl.so (gpu_plugin.h), the twin of cuda/gpu_plugin_entry_cuda.cpp.
 * gfnff, gfn1 and gfn2.
 */
#include "gfnff_sycl_method.h"
#include "xtb_sycl_names.h"
#include "src/core/energy_calculators/qm_methods/xtb_gpu_method.h"

#include "src/core/curcuma_logger.h"
#include "src/core/energy_calculators/gpu_plugin_abi.h"

#include "json.hpp"

#include <cuda_runtime.h>   // compat/, SYCL implementation

#include <algorithm>
#include <cstring>
#include <string>

extern "C" {

int curcuma_sycl_eigen_align() { return EIGEN_MAX_ALIGN_BYTES; }

CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION(sycl)

int curcuma_sycl_device_count() { return GFNFFSyclBackend::deviceCount(); }

int curcuma_sycl_device_info(int index, char* buf, int len)
{
    cudaDeviceProp prop {};
    if (cudaGetDeviceProperties(&prop, index) != cudaSuccess)
        return -1;
    json j;
    j["index"] = index;
    j["name"] = std::string(prop.name);
    j["memory_total_bytes"] = static_cast<std::uint64_t>(prop.totalGlobalMem);
    j["compute_capability"] = "";
    const std::string s = j.dump();
    if (buf && len > 0) {
        const size_t n = std::min(s.size(), static_cast<size_t>(len - 1));
        std::memcpy(buf, s.data(), n);
        buf[n] = '\0';
    }
    return static_cast<int>(s.size());
}

ComputationalMethod* curcuma_sycl_create_native_xtb(int method_type, const char* config_json)
{
    if (GFNFFSyclBackend::deviceCount() <= 0) {
        CurcumaLogger::warn("SYCL plugin: no Intel GPU with FP64, 64-bit atomics and sub-group size 32 found (Level Zero)");
        return nullptr;
    }
    try {
        return new XtbGpuComputationalMethod(static_cast<curcuma::xtb::MethodType>(method_type), json::parse(config_json ? config_json : "{}"));
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("SYCL plugin: native xTB construction failed: ") + e.what());
        return nullptr;
    }
}

ComputationalMethod* curcuma_sycl_create_gfnff(const char* config_json)
{
    if (GFNFFSyclBackend::deviceCount() <= 0) {
        CurcumaLogger::warn("SYCL plugin: no Intel GPU with FP64, 64-bit atomics and sub-group size 32 found (Level Zero)");
        return nullptr;
    }
    try {
        return new GFNFFSyclComputationalMethod("gfnff", json::parse(config_json ? config_json : "{}"));
    } catch (const std::exception& e) {
        CurcumaLogger::error(std::string("SYCL plugin: GFN-FF construction failed: ") + e.what());
        return nullptr;
    }
}

} // extern "C"
