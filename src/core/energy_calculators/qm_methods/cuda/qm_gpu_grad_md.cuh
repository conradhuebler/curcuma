/*
 * < Seam between the two-electron gradient builder and its lane-per-quartet kernels >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */
// Claude Generated (Dec 2026). GradArgs is the argument block of every kernel of qm_gpu_grad.cu (moved here unchanged);
// the rest belongs to sycl/qm_gpu_grad_md_sycl.cu, which only the SYCL build compiles.
#pragma once

#include "qm_gpu_eri_kernels.cuh"

#include <string>
#include <vector>

namespace qmgpu {

struct GradArgs {
    const int* sh_atom;
    const double *pp_ea, *pp_eb;  // primitive exponents of the two shells of a primitive pair
    const double* P;              // cartesian density, n x n
    const double* Pmax;           // nshell x nshell
    double thr;                   // density-weighted screening threshold (0 = none)
    double kx;                    // exchange weight (1 = RHF, 0 = pure DFT, 0.2 = B3LYP; Oct 2026)
    const double *Pa, *Pb;        // stage 6a (UHF): spin densities, nullptr = closed shell; P then holds Pa + Pb
    const double* Smax;           // stage 6a: max(|Pa|, |Pb|) per shell block
    int natoms;
    double* grad;                 // natoms x 3
    unsigned long long* counter;
    const int *rb, *rk;           // pair lists of the two classes
    long long nk, nq;             // rectangle: nq = |rb| * nk
    int LA, LB, LC, LD, L;        // L = LA+LB+LC+LD+1
    int NS, ndq, ndket, per_warp; // simplex(L), D block, Dket, doubles per warp
    bool prim1, prim2;            // orientation (AB|CD) / (CD|AB) in primitive mode
    bool shared_grad;
};

/// Hermite expansion of every cartesian component pair ab of every primitive pair k, contraction coefficients and 1/p
/// folded in: F[F_off[k] + (4 ab + x) nh + h] with x = 0: E^x_t E^y_u E^z_v; x = 1..3: its derivative with respect to
/// (A - B)_x at a fixed product centre. fa = a / p, the share of centre A in the product centre.
struct GradMdTables {
    const double* F = nullptr;
    const long long* F_off = nullptr;
    const double* fa = nullptr;
    double* rep = nullptr;        ///< nrep copies of the gradient, summed at the end (fewer lanes per address)
    int nrep = 0;
    bool f_ok = false;            ///< tables of the pairs with one f shell present
};

bool gradMdInit(const qmint::QMGpuEriTables* t, const DevTables& d, const double* pp_ea, int natoms, GradMdTables& m,
                std::vector<void*>& owned, std::string& why, size_t& bytes);
/// True if the class (bra X = LA LB, ket Y = LC LD) has a kernel; each unordered pair of classes has one orientation.
bool gradMdHas(int LA, int LB, int LC, int LD);
bool gradMdLaunch(int LA, int LB, int LC, int LD, const DevTables& d, const GradArgs& g, const GradMdTables& m, const QSrc& src,
                  long long nq, cudaStream_t st);
void gradMdClear(const GradArgs& g, const GradMdTables& m, cudaStream_t st);
void gradMdSum(const GradArgs& g, const GradMdTables& m, cudaStream_t st);   ///< adds the copies to g.grad

} // namespace qmgpu
