/*
 * < Integral-direct Coulomb matrix without exchange (J engine), device >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */
// Claude Generated (Dec 2026). Seam between qm_gpu_direct.cu (builder) and qm_gpu_direct_j.cu (algorithm in its header).
#pragma once

#include "qm_gpu_direct_md.cuh"

#include <string>
#include <vector>

namespace qmgpu {

constexpr int kJClasses = 9;   ///< Hermite classes La + Lb = 0 .. 8 (s to g shells)
constexpr int kJFast = 7;      ///< classes 0 .. 6 can have compile-time kernels
constexpr int kJFastSum = 8;   ///< pairs of classes with LP + LQ up to 8 have one, the others kernels with loops (compile time)
constexpr bool jFast(int LP, int LQ) { return LP < kJFast && LQ < kJFast && LP + LQ <= kJFastSum; }
constexpr int kJMaxL = 2 * (kJClasses - 1);
constexpr int jPart(int LP, int LQ, int parts) { return (jFast(LP, LQ) ? LP + 2 * LQ : LP + LQ) % parts; }   ///< spreads the pairs of equal cost

/// Device arrays of the J engine. A primitive pair is an entry of two lists: as bra (fixed order: Schwarz factor, largest first)
/// and as ket (order of the build: Schwarz factor times largest density element of its shell pair).
struct JArgs {
    long long bfirst[kJClasses], vfirst[kJClasses];   ///< first bra of a class; first entry of its potential in V
    long long kfirst[kJClasses], dfirst[kJClasses], ffirst[kJClasses];   ///< first ket; first value of its records in kd, kf
    int nk[kJClasses];                                ///< kets of this build
    const double* bs;     ///< bra Schwarz factors
    const int* bk;        ///< bra -> primitive pair
    const long long* voff;   ///< primitive pair -> its entries in V
    double* V;            ///< Hermite potential of every primitive pair
    const double* kw;     ///< ket weights, descending inside a class
    const double* kd;     ///< ket records: Q, q, D(h)          (4 + nSim(L) values)
    const double* F;      ///< Hermite expansion per primitive pair: that of MdTables, or an own one with f/g shells
    const long long* F_off;
    bool F_has_p;         ///< 1/p is part of F
    const int* sh_w;      ///< basis functions per shell
    const int* pr_L;      ///< class of a shell pair
    const unsigned short* ops;   ///< steps of the R recursion of jLoopKernel
    const int *op_start, *rows;
    int op_first[kJMaxL + 1];
    int maxab;            ///< largest number of functions of a shell pair
    const float* kf;      ///< FP32 records: Q high, Q low, q, D(h)   (7 + nSim(L) values)
};

struct JEngine {
    bool ok = false;
    JArgs a{};
    std::vector<double> bs, ps;          // bra factors (sorted); factor per primitive pair
    std::vector<int> sh_pair;            // primitive pair -> shell pair
    std::vector<int> cls;                // primitive pair -> class La + Lb
    std::vector<int> prA, prB;           // shells of a shell pair
    std::vector<int> sh_L, sh_w;         // angular momentum and number of basis functions of a shell
    long long bfirst[kJClasses + 1] = {};
    long long nV = 0;
    int *dev_kk = nullptr, *dev_cls = nullptr;
    double *dev_kw = nullptr, *dev_kd = nullptr;
    float* dev_kf = nullptr;
    size_t bytes = 0;
    long long interactions = 0, interactions64 = 0;   // of the last build
    bool profile = false;
    double prof_ms[2][kJClasses][kJClasses] = {}, prof_n[2][kJClasses][kJClasses] = {};
    std::vector<double> pmax, kw;        // host scratch
    std::vector<int> kk;
};

/// Host copy of the pair lists of t (whose arrays belong to the caller).
void jLists(const qmint::QMGpuEriTables* t, JEngine& e);

/// Device lists and buffers; needs jLists. m_ok: the Hermite tables of mdInit are usable and shared; otherwise (f or g shells,
/// cartesian d) an own table is built. false + reason: J is formed together with K as before.
bool jInit(const DevTables& d, const MdTables& m, bool m_ok, JEngine& e, std::vector<void*>& owned, std::string& why);

/// J[P] into d.J (complete and symmetric) for d.P, d.Pmax. Primitive interactions with a bound (Schwarz factors times density) below
/// thr are left out, those below fp32_bound are computed in FP32 (needs m.boys_f32), the others in FP64. Synchronous.
bool jBuild(const DevTables& d, const MdTables& m, JEngine& e, double thr, double fp32_bound, const cudaStream_t* streams, int nstreams);

} // namespace qmgpu
