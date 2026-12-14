/*
 * <GPU Memory Utilities>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Claude Generated (Sep 2026): SHARED by the CUDA and the ROCm backend - the interface
 * has no runtime-API types at all, so there is only ONE declaration of GPUUtils; the
 * implementation is cuda/gpu_utils.cpp (nvcc) resp. the GPUUtils block at the end of
 * rocm/gfnff_rocm.hip (hipcc). rocm/gpu_utils_hip.h is a one-line include shim.
 */

#pragma once

#if defined(USE_CUDA) || defined(USE_ROCM)

#include <cstddef>
#include <string>

namespace GPUUtils {

/**
 * @brief Get available GPU memory information.
 * @param free  Output: free memory in bytes
 * @param total Output: total memory in bytes
 * @return true if successful, false on a GPU runtime error
 *
 * Claude Generated (March 2026): GPU memory management for Phase 2.
 */
bool getGPUMemoryInfo(size_t& free, size_t& total);

/**
 * @brief Estimate required GPU memory for a GFN-FF calculation.
 * @param natoms Number of atoms
 * @return Estimated memory in bytes
 *
 * CUDA (Dec 2026): calibrated peak model (D4 pair list, its rebuild transient, dense EEQ matrix, cuBLAS symv stack,
 * per-atom lists), see gfnffMemoryModel() in cuda/gpu_utils.cpp. The ROCm implementation (rocm/gfnff_rocm.hip) keeps
 * the former estimate (N * N doubles + per-atom buffers + 20 %).
 */
size_t estimateGFNFFGPUMemory(int natoms);

/**
 * @brief Check if molecule fits in GPU memory.
 * @param natoms Number of atoms
 * @param threshold Fraction of free memory to use (default 0.8); CUDA (Dec 2026): refusal only when the steady part
 *        exceeds the free memory, `threshold` sets the warning level for the D4 rebuild peak
 * @return true if sufficient memory, false if insufficient or on a GPU error
 *
 * Claude Generated (March 2026): Pre-allocation check to avoid OOM.
 */
bool checkGPUMemoryAvailable(int natoms, double threshold = 0.8);

/**
 * @brief Get human-readable memory size string.
 * @param bytes Memory in bytes
 * @return Formatted string (e.g., "4.2 GB", "256 MB")
 */
std::string formatMemorySize(size_t bytes);

/**
 * @brief Log GPU memory status via CurcumaLogger.
 * @param verbosity Minimum verbosity level to log at
 *
 * Logs free/total GPU memory at verbosity >= 2.
 */
void logGPUMemoryStatus(int verbosity = 2);

} // namespace GPUUtils

#endif // USE_CUDA || USE_ROCM