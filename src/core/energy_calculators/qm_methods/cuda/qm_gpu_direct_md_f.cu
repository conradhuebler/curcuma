/*
 * < CUDA-source integral-direct J/K: thread-per-quartet kernels for the classes with one f shell (SYCL; CUDA opt-in CURCUMA_CUDA_MD_F) >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Dec 2026). The templates of qm_gpu_direct_md_impl.cuh instantiated for the 54 classes (LA LB | LC LD)
// with exactly one f shell and no g shell; the generic kernel (qm_gpu_eri_generic.cu) keeps the rest. Built by the SYCL
// plugin (7 parts, balanced by class size) and, opt-in, by the CUDA build (CMake CURCUMA_CUDA_MD_F, Jan 2027: caffeine pbe/def2-TZVP
// on an RTX 5090 230.7 -> 164.8 s; run switch CURCUMA_QM_GPU_DIRECT_MD_F=1).

#include "qm_gpu_direct_md_impl.cuh"

#ifndef QM_MD_PARTS
#define QM_MD_PARTS 1
#define QM_MD_PART 0
#endif
static_assert(QM_MD_PARTS == 7, "the class lists below are split into seven parts");

namespace qmgpu {

#define QG3F_CASE(a, b, c, e) \
    case (((a) * 4 + (b)) * 4 + (c)) * 4 + (e): return mdLaunchT<double, a, b, c, e>(d, m, src, nq, st);

#if QM_MD_PART == 0
bool mdLaunchF_p0(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 1, 3, 2) QG3F_CASE(0, 2, 3, 0) QG3F_CASE(1, 0, 1, 3) QG3F_CASE(1, 0, 3, 0)
        QG3F_CASE(1, 2, 3, 0) QG3F_CASE(1, 3, 2, 1) QG3F_CASE(2, 2, 2, 3)
    default: return false;
    }
}
#endif

#if QM_MD_PART == 1
bool mdLaunchF_p1(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 0, 0, 3) QG3F_CASE(0, 2, 1, 3) QG3F_CASE(0, 3, 2, 0) QG3F_CASE(1, 0, 3, 1)
        QG3F_CASE(1, 3, 2, 0) QG3F_CASE(2, 1, 3, 1) QG3F_CASE(2, 2, 3, 2)
    default: return false;
    }
}
#endif

#if QM_MD_PART == 2
bool mdLaunchF_p2(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 0, 3, 0) QG3F_CASE(0, 0, 3, 1) QG3F_CASE(0, 0, 3, 2) QG3F_CASE(0, 1, 3, 1)
        QG3F_CASE(1, 0, 2, 3) QG3F_CASE(1, 2, 2, 3) QG3F_CASE(2, 0, 3, 2) QG3F_CASE(2, 2, 3, 1)
    default: return false;
    }
}
#endif

#if QM_MD_PART == 3
bool mdLaunchF_p3(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 1, 3, 0) QG3F_CASE(0, 2, 0, 3) QG3F_CASE(0, 2, 2, 3) QG3F_CASE(0, 3, 1, 1)
        QG3F_CASE(1, 0, 3, 2) QG3F_CASE(1, 1, 2, 3) QG3F_CASE(1, 2, 3, 2) QG3F_CASE(2, 2, 3, 0)
    default: return false;
    }
}
#endif

#if QM_MD_PART == 4
bool mdLaunchF_p4(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 2, 3, 2) QG3F_CASE(0, 3, 1, 2) QG3F_CASE(1, 1, 1, 3) QG3F_CASE(1, 1, 3, 2)
        QG3F_CASE(1, 3, 2, 2) QG3F_CASE(2, 0, 3, 0) QG3F_CASE(2, 1, 3, 0)
    default: return false;
    }
}
#endif

#if QM_MD_PART == 5
bool mdLaunchF_p5(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 0, 1, 3) QG3F_CASE(0, 0, 2, 3) QG3F_CASE(0, 1, 1, 3) QG3F_CASE(0, 3, 1, 0)
        QG3F_CASE(0, 3, 2, 1) QG3F_CASE(0, 3, 2, 2) QG3F_CASE(1, 1, 3, 1) QG3F_CASE(1, 2, 1, 3)
        QG3F_CASE(2, 1, 2, 3)
    default: return false;
    }
}
#endif

#if QM_MD_PART == 6
bool mdLaunchF_p6(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, cudaStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 1, 0, 3) QG3F_CASE(0, 1, 2, 3) QG3F_CASE(0, 2, 3, 1) QG3F_CASE(1, 1, 3, 0)
        QG3F_CASE(1, 2, 3, 1) QG3F_CASE(2, 0, 2, 3) QG3F_CASE(2, 0, 3, 1) QG3F_CASE(2, 1, 3, 2)
    default: return false;
    }
}
#endif

#undef QG3F_CASE

#if QM_MD_PART == 0
bool mdLaunchF_p0(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);
bool mdLaunchF_p1(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);
bool mdLaunchF_p2(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);
bool mdLaunchF_p3(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);
bool mdLaunchF_p4(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);
bool mdLaunchF_p5(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);
bool mdLaunchF_p6(int, const DevTables&, const MdTables&, const QSrc&, long long, cudaStream_t);

bool mdLaunchF(int LA, int LB, int LC, int LD, const DevTables& d, const MdTables& m, const QSrc& src, long long nq,
               cudaStream_t st)
{
    if (LA > 3 || LB > 3 || LC > 3 || LD > 3) return false;
    const int key = ((LA * 4 + LB) * 4 + LC) * 4 + LD;
    return mdLaunchF_p0(key, d, m, src, nq, st) || mdLaunchF_p1(key, d, m, src, nq, st) || mdLaunchF_p2(key, d, m, src, nq, st)
        || mdLaunchF_p3(key, d, m, src, nq, st) || mdLaunchF_p4(key, d, m, src, nq, st) || mdLaunchF_p5(key, d, m, src, nq, st)
        || mdLaunchF_p6(key, d, m, src, nq, st);
}
#endif

} // namespace qmgpu
