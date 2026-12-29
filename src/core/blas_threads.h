/*
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Scoped BLAS/LAPACK thread control (Claude Generated, Jun 2026; OpenBLAS pthread builds and Windows
 * Dec 2026). qurcuma's src/blasthreads.{h,cpp} does the same lookups; keep the two consistent.
 */

#pragma once

#include <algorithm>
#include <thread>

#ifdef _OPENMP
#include <omp.h>
#endif

// Claude Generated 2026 - MKL/OpenBLAS's thread-count setters are looked up at
// runtime instead of declared as weak externs: __attribute__((weak)) means
// "tolerate ODR/multiple definitions" on ELF (Linux), where an undefined weak
// symbol simply resolves to null -- it does NOT mean "may be entirely absent
// from the link". That made the weak declarations link fine on Linux but fail
// on Mach-O (macOS, "symbol(s) not found"); __attribute__((weak_import)),
// Apple's documented equivalent, still failed to link the same way against a
// static archive with the Xcode 26 toolchain. dlsym(RTLD_DEFAULT, ...) is the
// portable, linker-independent way to call a symbol "if it happens to be
// loaded" and behaves identically on Linux and macOS.
//
// Windows (both MSVC and MinGW/GCC) ships no <dlfcn.h>, so the guard is _WIN32 rather than
// _MSC_VER — MinGW defines __GNUC__ but not _MSC_VER. Windows has no global symbol namespace
// either: there the symbol is asked from the loaded OpenBLAS DLL by name (GetProcAddress in
// blas_threads.cpp, kept out of this header so <windows.h> does not leak into its includers).
//
// OpenBLAS (Dec 2026, the Windows and macOS CI builds link it): a pthread build (the Windows
// release zip, typically Homebrew) keeps one process-wide thread pool that only
// openblas_set_num_threads resizes; OpenMP settings do not reach it. An OpenMP build follows
// omp_set_num_threads of the calling thread, and its openblas_set_num_threads ALSO calls
// omp_set_num_threads on the calling thread. So the OpenBLAS setter is only called when
// openblas_get_parallel() reports pthreads (1).
#ifndef _WIN32
#include <dlfcn.h>
#endif

namespace curcuma {
namespace detail {
#ifdef _WIN32
    /// GetProcAddress on the loaded OpenBLAS DLL (libopenblas.dll, openblas.dll); nullptr if absent.
    void* findWindowsBlasSymbol(const char* symbol);
#endif
    /// Address of @p symbol in a BLAS library loaded into the process, nullptr if there is none.
    inline void* findBlasSymbol(const char* symbol)
    {
#ifdef _WIN32
        return findWindowsBlasSymbol(symbol);
#else
        return dlsym(RTLD_DEFAULT, symbol);
#endif
    }
    using BlasSetThreadsFn = void (*)(int);
    using BlasGetIntFn = int (*)();
    inline BlasSetThreadsFn resolveBlasSetThreads(const char* symbol)
    {
        return reinterpret_cast<BlasSetThreadsFn>(findBlasSymbol(symbol));
    }
}

namespace blas {
/// Pool size of a pthread OpenBLAS in this process; 0 when there is none (no OpenBLAS, or an
/// OpenMP or sequential build, which need no separate knob).
inline int openblasPoolThreads()
{
    static auto parallel = reinterpret_cast<detail::BlasGetIntFn>(detail::findBlasSymbol("openblas_get_parallel"));
    static auto get = reinterpret_cast<detail::BlasGetIntFn>(detail::findBlasSymbol("openblas_get_num_threads"));
    if (!parallel || !get || parallel() != 1)
        return 0;
    return get();
}

/// Resize the pool of a pthread OpenBLAS (process-wide); a no-op for every other build.
inline void setOpenblasPoolThreads(int n)
{
    static auto set = detail::resolveBlasSetThreads("openblas_set_num_threads");
    if (set && openblasPoolThreads() > 0)
        set(n < 1 ? 1 : n);
}
} // namespace blas

/// std::thread that runs f(args...) with one OpenMP (and so BLAS) thread. A plain std::thread starts with the OpenMP default, all
/// cores, and an OpenMP OpenBLAS crashes when threads with different counts call it at once. The workers of CxxThreadPool set it themselves.
/// Claude Generated (Dec 2026).
template <typename F, typename... Args>
std::thread serialThread(F f, Args... args)
{
    return std::thread([f, args...]() mutable {
#ifdef _OPENMP
        omp_set_num_threads(1);
#endif
        f(args...);
    });
}

/**
 * @brief RAII override of the BLAS/LAPACK thread count for a heavy dense-linear-algebra region.
 *
 * curcuma pins OMP/MKL to 1 thread globally (CxxThreadPool sets omp_set_num_threads(1);
 * main.cpp sets MKL_Set_Num_Threads(1)) to avoid oversubscription when it parallelizes across
 * molecules with its own thread pool. That is correct for molecule-parallel batch work, but it
 * starves a single large dense solve (dpotrf/dpotrs/dsyevd) on an otherwise-idle multicore
 * machine — measured ~4-5x on the GFN-FF EEQ Schur solve.
 *
 * An OpenMP-threaded BLAS (MKL gnu_thread, OpenBLAS built with OpenMP) follows omp_set_num_threads();
 * MKL's global counter and a pthread OpenBLAS pool are set as well (see the note above).
 *
 * Pass the EnergyCalculator's intra-molecule thread budget. Inside a molecule-parallel pool the
 * caller's budget is 1 (the pool already saturates the cores), so this guard is a no-op there.
 *
 * Claude Generated (Jun 2026).
 */
class ScopedBlasThreads {
public:
    explicit ScopedBlasThreads(int n)
    {
        if (n < 1) n = 1;
        // Claude Generated (Dec 2026): every counter is saved and gets its own value back. Before, MKL was left at the OpenMP maximum
        // (all cores) after the first guard, and small products inside a parallel region of one thread then started new threads in
        // every call (libgomp keeps no pool for nested teams): 1.9 million threads for the Hessian of one water molecule.
#ifdef _OPENMP
        m_saved_omp = omp_get_max_threads();
        if (n != m_saved_omp) omp_set_num_threads(n);
#endif
        if (const auto local = mklLocal()) m_saved_mkl_local = local(0);   // the value of this thread hides the global one
        if (const auto get = mklGet()) m_saved_mkl = get();
        setMkl(n);
        m_saved_pool = blas::openblasPoolThreads();
        blas::setOpenblasPoolThreads(n);
    }

    ~ScopedBlasThreads()
    {
#ifdef _OPENMP
        if (omp_get_max_threads() != m_saved_omp) omp_set_num_threads(m_saved_omp);
#endif
        if (m_saved_mkl > 0) setMkl(m_saved_mkl);
        if (m_saved_mkl_local > 0) mklLocal()(m_saved_mkl_local);
        if (m_saved_pool > 0) blas::setOpenblasPoolThreads(m_saved_pool);
    }

    ScopedBlasThreads(const ScopedBlasThreads&) = delete;
    ScopedBlasThreads& operator=(const ScopedBlasThreads&) = delete;

private:
    using LocalFn = int (*)(int);
    static LocalFn mklLocal()
    {
        static const auto f = reinterpret_cast<LocalFn>(detail::findBlasSymbol("MKL_Set_Num_Threads_Local"));
        return f;
    }
    static detail::BlasGetIntFn mklGet()
    {
        static const auto f = reinterpret_cast<detail::BlasGetIntFn>(detail::findBlasSymbol("MKL_Get_Max_Threads"));
        return f;
    }
    static void setMkl(int n)
    {
        // Claude Generated (Jul 2026) - calling-convention fix. Prefer the canonical
        // C by-value MKL interface MKL_Set_Num_Threads. The lowercase mkl_set_num_threads
        // is ambiguous across MKL builds: in this oneAPI install it is an ALIAS of the
        // Fortran by-reference symbol mkl_set_num_threads_ (disasm: `mov (%rdi),%edi`),
        // so calling it with the C by-value signature void(*)(int) passes n=1 in rdi and
        // the prologue dereferences 0x1 -> SIGSEGV (the GFN-FF EEQ-thread crash). The
        // mixed-case symbol is a distinct C wrapper (jmp mkl_serv_set_num_threads@plt)
        // in every MKL build, so it is the safe one to call by value. Keep lowercase as a
        // last-resort fallback only (correct on builds where it is the proper C symbol).
        static auto mkl_set_upper = detail::resolveBlasSetThreads("MKL_Set_Num_Threads");
        static auto mkl_set_lower = detail::resolveBlasSetThreads("mkl_set_num_threads");
        if (mkl_set_upper) mkl_set_upper(n);
        else if (mkl_set_lower) mkl_set_lower(n);
    }

    int m_saved_omp = 1, m_saved_mkl = 0, m_saved_mkl_local = 0, m_saved_pool = 0;
};

} // namespace curcuma
