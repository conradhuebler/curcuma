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
// Switches (Dec 3, 2026, Claude Generated: PARAMs instead of the environment variables CURCUMA_ROCM_STREAM_SYNC and
// CURCUMA_ROCM_SOLVER_LOCK): -xtb.rocm_stream_sync (only the xTB context waits through rocmSolverSync) and
// -xtb.rocm_solver_lock / -gfnff.rocm_solver_lock (xTB context and GFN-FF EEQ). Both are process-wide: an xTB context
// (setRocmSwitches) and a GFN-FF workspace or EEQ solver (constructor) pass their value to rocmRequestStreamSync /
// rocmRequestSolverLock, and a true from any of them switches the behaviour on for the rest of the process (OR across
// methods; a false never switches it off again).
//
// rocmSolverSync(stream): the wait after a rocSOLVER eigensolve/factorisation before the host reads `info`.
//   rocm_stream_sync true waits for the calling context's stream only (hipStreamSynchronize), false for the
//   whole device (hipDeviceSynchronize, the former behaviour). Every rocSOLVER/rocBLAS call of an xTB context runs
//   on that context's stream (rocblas_set_stream), so the stream wait covers everything the host then reads; the
//   device-wide wait additionally waits for the streams of other workers in the same process. Bit-identical either
//   way; no wall-time effect measured with one or four workers, hence off by default.
//
// RocmSolverLock(stream): rocm_solver_lock true makes the rocSOLVER calls of all workers of the process
//   mutually exclusive. The lock is taken before the first call of a factorisation/eigensolve and released after
//   hipStreamSynchronize(stream), so the kernels of one locked region have finished before another worker's
//   rocSOLVER call starts. Kernels outside the locked regions (integrals, Fock build, GFN-FF terms) still overlap.
//   Recursive: a locked eigensolve may call the locked Cholesky/trtri helpers of the same thread.
//   Measured limit: the lock removes the wrong results between rocSOLVER calls, not those caused by other kernels
//   (rocBLAS GEMMs on another stream suffice), so it does not make several workers per device safe.

#pragma once

#include <hip/hip_runtime.h>

#include <atomic>
#include <mutex>

namespace curcuma_rocm {

/// Process-wide flag of rocm_stream_sync (default false: device wait, the former behaviour). Claude Generated (Dec 3, 2026).
inline std::atomic<bool>& rocmStreamSyncFlag()
{
    static std::atomic<bool> on{ false };
    return on;
}
/// OR the value of one method's rocm_stream_sync into the process-wide flag. Claude Generated (Dec 3, 2026).
inline void rocmRequestStreamSync(bool on)
{
    if (on) rocmStreamSyncFlag().store(true);
}
/// true: hipStreamSynchronize after rocSOLVER calls; false: hipDeviceSynchronize.
inline bool rocmStreamSyncEnabled()
{
    return rocmStreamSyncFlag().load(std::memory_order_relaxed);
}

/// Wait for the rocSOLVER work of one context before the host reads its results.
inline hipError_t rocmSolverSync(hipStream_t stream)
{
    return rocmStreamSyncEnabled() ? hipStreamSynchronize(stream) : hipDeviceSynchronize();
}

/// Process-wide flag of rocm_solver_lock (default false). Claude Generated (Dec 3, 2026).
inline std::atomic<bool>& rocmSolverLockFlag()
{
    static std::atomic<bool> on{ false };
    return on;
}
/// OR the value of one method's rocm_solver_lock into the process-wide flag. Claude Generated (Dec 3, 2026).
inline void rocmRequestSolverLock(bool on)
{
    if (on) rocmSolverLockFlag().store(true);
}
/// true: rocSOLVER regions of all threads of the process are serialised (rocm_solver_lock).
inline bool rocmSolverLockEnabled()
{
    return rocmSolverLockFlag().load(std::memory_order_relaxed);
}

inline std::recursive_mutex& rocmSolverMutex()
{
    static std::recursive_mutex m;
    return m;
}

/// Scoped lock around a rocSOLVER region; no-op unless rocm_solver_lock is on.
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
