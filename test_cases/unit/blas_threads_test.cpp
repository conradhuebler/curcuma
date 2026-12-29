/*
 * <ScopedBlasThreads gives every thread counter its own value back>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026). A guard that left MKL at the OpenMP maximum made MKL start a nested team of new threads in every
 * small product inside a parallel region of one thread (docs/SQM_THREADING.md, "Native QM: thread count of BLAS").
 */
#include "src/core/blas_threads.h"

#include <cstdio>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef USE_MKL
extern "C" {
void MKL_Set_Num_Threads(int);
int MKL_Get_Max_Threads();
int MKL_Set_Num_Threads_Local(int);
}
#endif

int main()
{
    bool ok = true;
    const auto expect = [&](const char* what, int is, int should) {
        std::printf("%-52s %d (expected %d) %s\n", what, is, should, is == should ? "ok" : "FAIL");
        ok = ok && is == should;
    };
#ifdef _OPENMP
    omp_set_num_threads(6);
#endif
#ifdef USE_MKL
    MKL_Set_Num_Threads(1);
#endif
    for (int n : { 3, 6, 1 }) {
        {
            curcuma::ScopedBlasThreads outer(n);
#ifdef USE_MKL
            expect("MKL inside", MKL_Get_Max_Threads(), n);
#endif
            {
                curcuma::ScopedBlasThreads inner(2);
#ifdef _OPENMP
                expect("OpenMP inside two guards", omp_get_max_threads(), 2);
#endif
            }
#ifdef USE_MKL
            expect("MKL after the inner guard", MKL_Get_Max_Threads(), n);
#endif
        }
#ifdef _OPENMP
        expect("OpenMP afterwards", omp_get_max_threads(), 6);
#endif
#ifdef USE_MKL
        expect("MKL afterwards", MKL_Get_Max_Threads(), 1);
#endif
    }
#ifdef USE_MKL
    MKL_Set_Num_Threads_Local(4);
    {
        curcuma::ScopedBlasThreads guard(2);
        expect("MKL inside, with a value of this thread", MKL_Get_Max_Threads(), 2);
    }
    expect("value of this thread afterwards", MKL_Get_Max_Threads(), 4);
    MKL_Set_Num_Threads_Local(0);
    expect("global value afterwards", MKL_Get_Max_Threads(), 1);
#endif
    std::printf("%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
