/*
 * <GPU Memory Utilities Implementation>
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
 */

#ifdef USE_CUDA

#include "gpu_utils.h"
#include "src/core/curcuma_logger.h"

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <iomanip>

namespace GPUUtils {

bool getGPUMemoryInfo(size_t& free, size_t& total) {
    cudaError_t err = cudaMemGetInfo(&free, &total);
    if (err != cudaSuccess) {
        CurcumaLogger::warn(std::string("cudaMemGetInfo failed: ") + cudaGetErrorString(err));
        return false;
    }
    return true;
}

namespace {

/**
 * @brief Device memory model of the single-GPU GFN-FF path (CUDA), split into the part that stays allocated and the
 * transient of a D4 pair-list rebuild. Claude Generated (Dec 2026).
 *
 * Calibrated with the VRAM report (CURCUMA_GFNFF_VRAM=1) on one RTX 5080, PEO bulk without a cell, default
 * settings (ppcg + localinv, device D4 build), n = 1 per size:
 *   N = 12690: D4 list 38.75 M pairs (2365 MiB), d_A 1229 MiB, d_A_blocks 137 MiB, cuBLAS symv stack 1738 MiB,
 *              used after set-up 5838 MiB above the context; D4 sort temporaries 739 MiB + thrust scratch 457 MiB.
 *   N = 25380: D4 list 107.9 M pairs (6587 MiB), d_A 4914 MiB, d_A_blocks 273 MiB, cuBLAS symv stack 1754 MiB,
 *              used 14090 MiB above the context (nvidia-smi peak 14650 MiB incl. other processes); the D4 rebuild
 *              during MD (step 97 at 300 K) needs 2058 + ~1272 MiB more and fails with out of memory.
 * Terms:
 *  - D4 pairs per atom 7000 N / (N + 16400), at most (N-1)/2 (fit to PEO bulk: 1111/1988/3054/4252 pairs per atom at
 *    2820/5640/12690/25380 atoms; build radius 60 Bohr). Dilute systems have fewer pairs: the model is high there.
 *  - 64 B per D4 pair (idx_i, idx_j int; C6, r4r2ij, r0_sq, zetac6, r_cut, dc6dcn_ij, dc6dcn_ji double).
 *  - rebuild transient 33 B per pair (key 8 + permutation 4 + gather buffer 8 + thrust sort scratch ~12.4).
 *  - dense EEQ matrix 8 N^2 (both triangles, column-major, lda = N).
 *  - cuBLAS dsymv (ppcg matvec) raises the per-thread stack to 14624 B once 8 N^2 > 1 GiB: local memory for every
 *    resident thread (RTX 5080: 84 SM x 1536 threads, measured +1738..1754 MiB, independent of N).
 *  - 14 kB per atom for the other lists (repulsion, H bonds, bonded terms, per-atom vectors), 200 MiB for library
 *    handles, kernel images and thrust.
 * Not modelled: the per-fragment blocks d_A_blocks (sum of N_f^2 doubles, nfrag > 1; 5.6 % of d_A for PEO), a periodic
 * cell (Ewald tables), the multi-GPU split, solve methods other than ppcg (Cholesky/LU workspaces).
 */
struct GfnffMemoryModel {
    size_t steady = 0;      ///< allocated after the set-up and during the steps
    size_t transient = 0;   ///< extra during a D4 pair-list rebuild (set-up and MD)
};

GfnffMemoryModel gfnffMemoryModel(int natoms)
{
    GfnffMemoryModel m;
    if (natoms <= 0) return m;
    const double N = static_cast<double>(natoms);
    const double pairs_per_atom = std::min(0.5 * (N - 1.0), 7000.0 * N / (N + 16400.0));
    const double npairs = N * pairs_per_atom;
    const double dense = 8.0 * N * N;
    double symv_stack = 0.0;
    if (dense > 1073741824.0) {
        int dev = 0, sms = 0, thr = 0;
        if (cudaGetDevice(&dev) == cudaSuccess
            && cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, dev) == cudaSuccess
            && cudaDeviceGetAttribute(&thr, cudaDevAttrMaxThreadsPerMultiProcessor, dev) == cudaSuccess)
            symv_stack = 14624.0 * sms * thr;
        else
            symv_stack = 1800.0 * 1048576.0;
    }
    m.steady = static_cast<size_t>(64.0 * npairs + dense + symv_stack + 14336.0 * N + 200.0 * 1048576.0);
    m.transient = static_cast<size_t>(33.0 * npairs);
    return m;
}

} // namespace

size_t estimateGFNFFGPUMemory(int natoms) {
    // Claude Generated (Dec 2026): peak = steady part + D4 rebuild transient (model above). The former estimate
    // (N*N + 100 ints + 59 doubles per atom, +20 %) formed natoms * natoms in int: negative above 46340 atoms.
    const GfnffMemoryModel m = gfnffMemoryModel(natoms);
    return m.steady + m.transient;
}

bool checkGPUMemoryAvailable(int natoms, double threshold) {
    size_t free, total;
    if (!getGPUMemoryInfo(free, total)) {
        return false;  // CUDA not available or error
    }

    // Claude Generated (Dec 2026): the estimate is calibrated (no blanket margin any more), so it is compared with the
    // free memory itself. Refused when the steady part does not fit (the set-up or the first steps would fail);
    // a warning when the peak of a D4 pair-list rebuild exceeds `threshold` of the free memory (above 100 % the run
    // fails at the first rebuild during MD with a cudaMalloc out-of-memory error).
    const GfnffMemoryModel m = gfnffMemoryModel(natoms);
    const size_t required = m.steady + m.transient;

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("=== GPU Memory Check ===");
        CurcumaLogger::param("Required (steady)", formatMemorySize(m.steady));
        CurcumaLogger::param("Required (D4 rebuild peak)", formatMemorySize(required));
        CurcumaLogger::param("Free", formatMemorySize(free));
        CurcumaLogger::param("Total", formatMemorySize(total));
    }

    if (m.steady > free) {
        CurcumaLogger::warn("GFN-FF GPU: estimated device memory " + formatMemorySize(m.steady) + " (plus "
                            + formatMemorySize(m.transient) + " during a D4 pair-list rebuild) exceeds the free "
                            + formatMemorySize(free) + "; missing " + formatMemorySize(m.steady - free));
        return false;
    }
    if (static_cast<double>(required) > threshold * static_cast<double>(free)) {
        CurcumaLogger::warn("GFN-FF GPU: a D4 pair-list rebuild needs an estimated " + formatMemorySize(required)
                            + " of the free " + formatMemorySize(free)
                            + (required > free ? "; the run will likely stop with out of memory at the first rebuild"
                                                 " during MD (about every 100 fs at 300 K)"
                                               : "; little headroom left"));
    }
    return true;
}

std::string formatMemorySize(size_t bytes) {
    const char* units[] = {"B", "KB", "MB", "GB", "TB"};
    int unit_idx = 0;
    double size = static_cast<double>(bytes);

    while (size >= 1024.0 && unit_idx < 4) {
        size /= 1024.0;
        unit_idx++;
    }

    std::ostringstream oss;
    oss << std::fixed << std::setprecision(1) << size << " " << units[unit_idx];
    return oss.str();
}

void logGPUMemoryStatus(int verbosity) {
    if (CurcumaLogger::get_verbosity() < verbosity) {
        return;
    }

    size_t free, total;
    if (!getGPUMemoryInfo(free, total)) {
        CurcumaLogger::warn("GPU not available for memory status query");
        return;
    }

    size_t used = total - free;

    CurcumaLogger::info("=== GPU Memory Status ===");
    CurcumaLogger::param("Total", formatMemorySize(total));
    CurcumaLogger::param("Used", formatMemorySize(used));
    CurcumaLogger::param("Free", formatMemorySize(free));

    std::ostringstream oss;
    oss << std::fixed << std::setprecision(1) << (100.0 * used / total) << "%";
    CurcumaLogger::param("Utilization", oss.str());
}

} // namespace GPUUtils

#endif // USE_CUDA