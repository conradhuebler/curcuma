/*
 * < ROCm: synchronisation after rocSOLVER calls and an optional process-wide solver lock >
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
 */

// Claude Generated (Dec 2, 2026, ROCm P3 S6/S7, docs/ROCM_STREAM_SYNC_2026-12-02.md).
//
// Shared by the ROCm xTB context (xtb_hip_context.hip) and the GFN-FF EEQ solver (eeq_solver_hip.hiph); both are
// linked into libcurcuma_rocm.so, so the inline function-local mutex below is one object per process.
//
// rocmSolverSync(stream): the wait after a rocSOLVER eigensolve/factorisation before the host reads `info`.
//   CURCUMA_ROCM_STREAM_SYNC=1 waits for the calling context's stream only (hipStreamSynchronize), =0 for the
//   whole device (hipDeviceSynchronize, the former behaviour). Every rocSOLVER/rocBLAS call of an xTB context runs
//   on that context's stream (rocblas_set_stream), so the stream wait covers everything the host then reads; the
//   device-wide wait additionally waits for the streams of other workers in the same process. Bit-identical either
//   way; no wall-time effect measured with one or four workers, hence off by default.
//
// RocmSolverLock(stream): CURCUMA_ROCM_SOLVER_LOCK=1 makes the rocSOLVER calls of all workers of the process
//   mutually exclusive. The lock is taken before the first call of a factorisation/eigensolve and released after
//   hipStreamSynchronize(stream), so the kernels of one locked region have finished before another worker's
//   rocSOLVER call starts. Kernels outside the locked regions (integrals, Fock build, GFN-FF terms) still overlap.
//   Recursive: a locked eigensolve may call the locked Cholesky/trtri helpers of the same thread.
//   Measured limit: the lock removes the wrong results between rocSOLVER calls, not those caused by other kernels
//   (rocBLAS GEMMs on another stream suffice), so it does not make several workers per device safe.

#pragma once

#include <hip/hip_runtime.h>

#include <cstdlib>
#include <cstring>
#include <mutex>

namespace curcuma_rocm {

/// true: hipStreamSynchronize after rocSOLVER calls; false: hipDeviceSynchronize. Read once per process.
inline bool rocmStreamSyncEnabled()
{
    static const bool on = [] {
        const char* e = std::getenv("CURCUMA_ROCM_STREAM_SYNC");
        return e ? std::strcmp(e, "0") != 0 : false;   // default: device wait (former behaviour)
    }();
    return on;
}

/// Wait for the rocSOLVER work of one context before the host reads its results.
inline hipError_t rocmSolverSync(hipStream_t stream)
{
    return rocmStreamSyncEnabled() ? hipStreamSynchronize(stream) : hipDeviceSynchronize();
}

/// true: rocSOLVER regions of all threads of the process are serialised (CURCUMA_ROCM_SOLVER_LOCK=1).
inline bool rocmSolverLockEnabled()
{
    static const bool on = [] {
        const char* e = std::getenv("CURCUMA_ROCM_SOLVER_LOCK");
        return e && std::strcmp(e, "1") == 0;
    }();
    return on;
}

inline std::recursive_mutex& rocmSolverMutex()
{
    static std::recursive_mutex m;
    return m;
}

/// Scoped lock around a rocSOLVER region; no-op unless CURCUMA_ROCM_SOLVER_LOCK=1.
class RocmSolverLock {
public:
    explicit RocmSolverLock(hipStream_t stream)
        : m_stream(stream)
        , m_on(rocmSolverLockEnabled())
    {
        if (m_on) rocmSolverMutex().lock();
    }
    ~RocmSolverLock()
    {
        if (m_on) {
            (void)hipStreamSynchronize(m_stream);   // the region's kernels finish before the next locked region
            rocmSolverMutex().unlock();
        }
    }
    RocmSolverLock(const RocmSolverLock&) = delete;
    RocmSolverLock& operator=(const RocmSolverLock&) = delete;

private:
    hipStream_t m_stream;
    bool m_on;
};

} // namespace curcuma_rocm
