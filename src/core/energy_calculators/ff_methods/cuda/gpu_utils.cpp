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

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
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
 * transient of a D4 pair-list rebuild. Claude Generated (Dec 2026), recalibrated after GA1/GA2 (Dec 15, 2026).
 *
 * Calibrated with the VRAM report (-gfnff.dev_vram=1) on one RTX 5080, PEO bulk without a cell, default
 * settings (ppcg + localinv, device D4 build, compact D4 list), n = 1 per size (docs/GFNFF_GPU_VRAM_2026-12-14.md):
 *   N = 12690: D4 list 38.75 M pairs (296 MiB), d_A 1229 MiB, d_A_blocks 137 MiB, cuBLAS symv stack ~1740 MiB,
 *              used after call 2: 3762 MiB above the context.
 *   N = 25380: D4 list 107.9 M pairs (823 MiB), d_A 4914 MiB, d_A_blocks 273 MiB, used 8312 MiB above the context.
 *   Checked at 19740-38070 atoms (other PEO inputs, 19-25 % fewer D4 pairs): model within 0.6 % of the measured total;
 *   38070 atoms run MD on the RTX 5080 (peak 15600 MiB), 39480 atoms are refused.
 * Terms:
 *  - D4 pairs per atom 7000 N / (N + 16400), at most (N-1)/2 (fit to PEO bulk: 1111/1988/3054/4252 pairs per atom at
 *    2820/5640/12690/25380 atoms; build radius 60 Bohr). Dilute systems have fewer pairs: the model is high there.
 *  - 8 B per D4 pair: the compact list (idx_i, idx_j) of GA2. A periodic cell, a multi-GPU split, frozen CN or the
 *    opt-outs keep the full 64 B list (not modelled: the estimate is low there).
 *  - no rebuild transient: since GA1 the list is built in order (no sort buffers) and each column is freed before
 *    the new one is allocated.
 *  - dense EEQ matrix 8 N^2 (both triangles, column-major, lda = N).
 *  - cuBLAS dsymv (ppcg matvec) raises the per-thread stack to 14624 B once 8 N^2 > 1 GiB: local memory for every
 *    resident thread (RTX 5080: 84 SM x 1536 threads, measured +1738..1754 MiB, independent of N).
 *  - 14 kB per atom for the other lists (repulsion, H bonds, bonded terms, per-atom vectors), 200 MiB for library
 *    handles, kernel images and thrust.
 * Not modelled: the per-fragment blocks d_A_blocks (sum of N_f^2 doubles, nfrag > 1; 5.6 % of d_A for PEO), a periodic
 * cell (Ewald tables, full D4 list), the multi-GPU split, solve methods other than ppcg (Cholesky/LU workspaces).
 */
struct GfnffMemoryModel {
    size_t steady = 0;      ///< allocated after the set-up and during the steps
    size_t transient = 0;   ///< extra during a D4 pair-list rebuild (set-up and MD); 0 since GA1
};

GfnffMemoryModel gfnffMemoryModel(int natoms, bool fp32_eeq = false)
{
    GfnffMemoryModel m;
    if (natoms <= 0) return m;
    const double N = static_cast<double>(natoms);
    const double pairs_per_atom = std::min(0.5 * (N - 1.0), 7000.0 * N / (N + 16400.0));
    const double npairs = N * pairs_per_atom;
    if (fp32_eeq) {
        // G3 (Dec 2026, Claude Generated): -gfnff.cuda_eeq_fp32: d_Af 4 N^2 (both triangles), the tile partials of the
        // matrix-free FP64 matvec 8 N ceil(N/128), no cuBLAS symv stack (own matvec kernel); other terms as below.
        // B1 (Dec 2026): -gfnff.dev_eeq_fp32_packed=1 stores the lower triangle in 128 x 128 tiles
        const char* e_packed = curcuma::gfnff::devopt("dev_eeq_fp32_packed");
        const double nT = std::ceil(N / 128.0);
        double matrix32 = (e_packed && std::atoi(e_packed) != 0) ? 4.0 * 16384.0 * 0.5 * nT * (nT + 1.0) : 4.0 * N * N;
        // B6 (Dec 2026): -gfnff.dev_eeq_gpu_free=1|2 stores no matrix
        const char* e_free = curcuma::gfnff::devopt("dev_eeq_gpu_free");
        if (e_free && (std::atoi(e_free) == 1 || std::atoi(e_free) == 2)) matrix32 = 0.0;
#ifdef USE_SYCL
        // Dec 2026: the default there; one molecule split over several GPUs still stores its tiles (allocation is checked)
        if (!(e_free && *e_free)) matrix32 = 0.0;
#endif
        const double dense32 = matrix32 + 8.0 * N * nT;
        m.steady = static_cast<size_t>(8.0 * npairs + dense32 + 14336.0 * N + 200.0 * 1048576.0);
        m.transient = 0;
        return m;
    }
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
    m.steady = static_cast<size_t>(8.0 * npairs + dense + symv_stack + 14336.0 * N + 200.0 * 1048576.0);
    m.transient = 0;
    return m;
}

} // namespace

size_t estimateGFNFFGPUMemory(int natoms) {
    // Claude Generated (Dec 2026): peak = steady part + D4 rebuild transient (model above; transient 0 since GA1). The former estimate
    // (N*N + 100 ints + 59 doubles per atom, +20 %) formed natoms * natoms in int: negative above 46340 atoms.
    const GfnffMemoryModel m = gfnffMemoryModel(natoms);
    return m.steady + m.transient;
}

size_t estimateGFNFFGPUMemoryFP32Eeq(int natoms) {
    // G3 (Dec 2026, Claude Generated): the model of estimateGFNFFGPUMemory with the FP32 EEQ matrix.
    const GfnffMemoryModel m = gfnffMemoryModel(natoms, true);
    return m.steady + m.transient;
}

bool checkGPUMemoryAvailable(int natoms, double threshold) {
    return checkGPUMemoryAvailableModel(natoms, threshold, false);
}

bool checkGPUMemoryAvailableFP32Eeq(int natoms, double threshold) {
    return checkGPUMemoryAvailableModel(natoms, threshold, true);
}

// Claude Generated (Dec 17, 2026): no N^2 term. 8 B per D4 pair (compact list; with a virial the list is full and this is low),
// 38 kB per atom (the 14 kB of the model above plus the device Ewald pair list), 500 MiB fixed. Checked against two water
// boxes on one RTX 5090 (24000 atoms: peak 3.1 GiB, 98304 atoms: 9.8 GiB, context included); not a fit.
bool checkGPUMemoryAvailablePeriodicHybrid(int natoms, double threshold) {
    size_t free, total;
    if (!getGPUMemoryInfo(free, total)) return false;
    const double N = static_cast<double>(natoms);
    const double npairs = N * std::min(0.5 * (N - 1.0), 7000.0 * N / (N + 16400.0));
    const size_t required = static_cast<size_t>(8.0 * npairs + 38912.0 * N + 500.0 * 1048576.0);
    if (required > free) {
        CurcumaLogger::warn("GFN-FF GPU (periodic): estimated device memory " + formatMemorySize(required)
                            + " exceeds the free " + formatMemorySize(free));
        return false;
    }
    if (static_cast<double>(required) > threshold * static_cast<double>(free))
        CurcumaLogger::warn("GFN-FF GPU (periodic): an estimated " + formatMemorySize(required) + " of the free "
                            + formatMemorySize(free) + " device memory is needed; little headroom left");
    return true;
}

bool checkGPUMemoryAvailableModel(int natoms, double threshold, bool fp32_eeq) {
    size_t free, total;
    if (!getGPUMemoryInfo(free, total)) {
        return false;  // CUDA not available or error
    }

    // Claude Generated (Dec 2026): the estimate is calibrated (no blanket margin any more), so it is compared with the
    // free memory itself. Refused when the steady part does not fit (the set-up or the first steps would fail);
    // a warning when the peak exceeds `threshold` of the free memory (GA4, Dec 15 2026: the D4 rebuild adds no
    // transient any more, so the peak is the steady part).
    const GfnffMemoryModel m = gfnffMemoryModel(natoms, fp32_eeq);
    const size_t required = m.steady + m.transient;

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info("=== GPU Memory Check ===");
        CurcumaLogger::param("Required (steady)", formatMemorySize(m.steady));
        CurcumaLogger::param("Required (D4 rebuild peak)", formatMemorySize(required));
        CurcumaLogger::param("Free", formatMemorySize(free));
        CurcumaLogger::param("Total", formatMemorySize(total));
    }

    if (m.steady > free) {
        CurcumaLogger::warn("GFN-FF GPU: estimated device memory " + formatMemorySize(m.steady) + " exceeds the free "
                            + formatMemorySize(free) + "; missing " + formatMemorySize(m.steady - free));
        return false;
    }
    if (static_cast<double>(required) > threshold * static_cast<double>(free)) {
        CurcumaLogger::warn("GFN-FF GPU: an estimated " + formatMemorySize(required) + " of the free "
                            + formatMemorySize(free) + " device memory is needed; little headroom left (the estimate"
                            " assumes the compact D4 list: no cell, one GPU)");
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