/*
 * <Native xTB GPU Context — implementation>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (2026-06): cuSOLVER/cuBLAS handle + stream lifecycle. Kept
 * free of CurcumaLogger so nvcc never sees host-only logging headers; the host
 * wrapper does all user-facing logging based on ok()/deviceName().
 */

#ifdef USE_CUDA

#include "src/core/energy_calculators/qm_methods/cuda/xtb_gpu_context.h"
#include "src/core/units.h"

#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cusolverDn.h>

#include <algorithm>
#include <numeric>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <thread>
#include <vector>
#include <thrust/execution_policy.h>
#include <thrust/scan.h>

// CudaBuffer<T> (RAII cudaMalloc/cudaFree) — the project's established device
// allocation helper; routing every allocation through it is the mitigation for
// the GFN-FF GPU heap-corruption class of bug.
#include "src/core/energy_calculators/ff_methods/cuda/gfnff_soa.h"

// Stage 3 device integral functions (CN counting; later overlap/multipole) and
// the host element-parameter tables that seed __constant__ memory.
#include "xtb_gpu_integrals_device.cuh"
#include "src/core/energy_calculators/qm_methods/parameters/xtb_params_extra.hpp"
#include "src/core/energy_calculators/qm_methods/cuda/xtb_distributed_eigensolver.h"
// Claude Generated (Dec 2026): the SCF steps written for Intel GPUs on CUDA (C4 of docs/SQM_PLATFORM_TASKS_2026-12.md). The
// SYCL runtime's triangle products become full GEMMs, and there are no 16-bit product parts (plain FP32).
#define XTB_CARD_STEPS 1
#ifndef USE_SYCL
namespace {
struct SyclrtParts { explicit SyclrtParts(int) {} void set(int) {} };
enum Product { P_FC, P_ROTATE, P_ANGLES, P_BLOCKS, P_OVERLAP, P_SERIES, P_DENSITY, P_DENSITY_REST, P_FC_OCC64, P_CORRECT64, P_EXACT_REST, P_W, P_COUNT };
inline int productParts(Product, int) { return 0; }
inline cublasStatus_t syclrtDgemmtUpper(cublasHandle_t h, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc)
{ const double one = 1.0, zero = 0.0; return cublasDgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, n, n, k, &one, A, lda, B, ldb, &zero, C, ldc); }
inline cublasStatus_t syclrtDgemmtLowerNT(cublasHandle_t h, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc)
{ const double one = 1.0, zero = 0.0; return cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, n, n, k, &one, A, lda, B, ldb, &zero, C, ldc); }
inline cublasStatus_t syclrtSsyr2kLower(cublasHandle_t h, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc)
{ const float one = 1.0f, zero = 0.0f; return cublasSsyr2k(h, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, k, &one, A, lda, B, ldb, &zero, C, ldc); }
inline cublasStatus_t syclrtSgemmtLowerNT(cublasHandle_t h, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc)
{ const float one = 1.0f, zero = 0.0f; return cublasSgemm(h, CUBLAS_OP_N, CUBLAS_OP_T, n, n, k, &one, A, lda, B, ldb, &zero, C, ldc); }
inline cublasStatus_t syclrtSgemmtUpperTN(cublasHandle_t h, int n, int k, const float* A, int lda, const float* B, int ldb, float* C, int ldc)
{ const float one = 1.0f, zero = 0.0f; return cublasSgemm(h, CUBLAS_OP_T, CUBLAS_OP_N, n, n, k, &one, A, lda, B, ldb, &zero, C, ldc); }
inline cublasStatus_t syclrtDotF(cublasHandle_t h, size_t n, const float* x, const float* y, double* r)
{ float f = 0.0f; const cublasStatus_t s = cublasSdot(h, static_cast<int>(n), x, 1, y, 1, &f); *r = f; return s; }
inline cudaError_t syclrtPeerCopy(void*, cudaStream_t, const void*, cudaStream_t, size_t, bool) { return cudaErrorNotSupported; }
} // namespace
#else
#include "src/core/energy_calculators/qm_methods/host_lapack.h"
#include "../../sycl/xtb_split.h"
#include "src/core/energy_calculators/qm_methods/xtb_pieces.h"
#include <atomic>
#endif

namespace curcuma {
namespace xtb {
namespace gpu {

// Claude Generated (Sep 2026): used by Impl::distSolve below, defined with the other kernels.
__global__ void k_probe_fill(float* v, int n, unsigned seed);
__global__ void k_scale_by(float* x, const float* s, int n);
__global__ void k_probe_filld(double* v, int n, unsigned seed);
__global__ void k_scale_byd(double* x, const double* s, int n);

struct XtbGpuContext::Impl {
    cudaStream_t       stream   = nullptr;
    cublasHandle_t     cublas   = nullptr;
    cusolverDnHandle_t cusolver = nullptr;
    int                device   = -1;
    std::string        name;
    bool               ok       = false;

    // Device-resident GFN1 SCF state (Stage 2). Allocated once per geometry in
    // residentBegin and reused across SCF iterations: H0/S/L are uploaded once,
    // C/P are produced on the device and never leave until residentFinalize.
    int                resident_n = 0;
    CudaBuffer<double> dH0, dS, dL;      // geometry-constant (uploaded once)
    CudaBuffer<double> dC, dP, dCw;      // eigenvectors / density / scaled cols
    CudaBuffer<double> dCs;              // sqrt(occ)-scaled columns of the opt-in syrk density (CURCUMA_GPU_DENSITY_SYRK)
    CudaBuffer<double> dEps, dVao, dOcc, dPop;  // length-n working vectors
    // Spin polarisation (Claude Generated, Nov 2026): alpha eigenvectors (dC then holds beta), the
    // spin density Pm = Pa - Pb, its AO populations, and the one-shot flag that makes the next
    // computeGradient use the W already built by spinWeightedDensity.
    CudaBuffer<double> dCa, dPm, dPopM;
    bool               w_spin_override = false;
    CudaBuffer<double> dWork;            // cuSOLVER dsyevd workspace
    CudaBuffer<int>    dInfo;            // cuSOLVER devInfo
    int                lwork = 0;

    // Mixed-precision (FP32) eigensolve buffers — far-from-convergence SCF
    // iterations solve in FP32 (≫ faster on consumer FP64-limited GPUs), the
    // FP64 path takes over near convergence so the converged energy is FP64.
    CudaBuffer<float>  dCf, dLf, dWorkf; // F/eigenvectors, lower L, ssyevd workspace
    CudaBuffer<float>  dEpsf;            // FP32 eigenvalues
    int                lwork_f32 = 0;

    // GFN2 multipole (Stage 2b). dDpInt holds the 3 dipole AO-integral matrices
    // contiguously (3·n·n), dQpInt the 6 quadrupole matrices (6·n·n); both
    // geometry-constant. dVdp/dVqp are the per-iteration multipole potentials
    // (3·nat / 6·nat), dDpAt/dQpAt the per-iteration atomic moments.
    int                resident_nat = 0;
    CudaBuffer<double> dDpInt, dQpInt;   // 3·nn / 6·nn (uploaded once)
    CudaBuffer<int>    dAo2at;           // AO→atom map, length n (uploaded once)
    CudaBuffer<double> dVdp, dVqp;       // 3·nat / 6·nat (per iteration)
    CudaBuffer<double> dDpAt, dQpAt;     // 3·nat / 6·nat (per iteration)

    // Stage 3: device-side integral build. The flattened basis is molecule-
    // constant (uploaded once in beginBasis); only dXyz changes per geometry.
    int                basis_nat = 0;    // atoms in the uploaded basis
    int                basis_nsh = 0;    // shells in the uploaded basis
    int                basis_nao = 0;    // AOs in the uploaded basis
    int                basis_is_gfn2 = 0;
    CudaBuffer<int>    dZ;               // atomic numbers, length nat
    CudaBuffer<int>    dSh2at;           // shell → atom map, length nsh
    CudaBuffer<int>    dAng;             // angular momentum per shell, length nsh
    CudaBuffer<int>    dIaoSh;           // first-AO offset per shell, length nsh
    CudaBuffer<int>    dNaoSh;           // AOs per shell, length nsh
    CudaBuffer<int>    dShNprim;         // primitives per shell, length nsh
    CudaBuffer<int>    dShPrimOff;       // prim offset per shell, length nsh
    CudaBuffer<int>    dAo2sh;           // AO → shell map, length nao (GFN2 multipole)
    CudaBuffer<int>    dValence;         // GFN1 valence flags per shell, length nsh
    CudaBuffer<double> dPrimAlpha;       // flattened primitive exponents
    CudaBuffer<double> dPrimCoeff;       // flattened primitive coefficients
    CudaBuffer<double> dShZeta;          // slater_exp per shell, length nsh
    CudaBuffer<double> dSelfE0;          // raw shell self-energies, length nsh
    CudaBuffer<double> dKcn;             // CN coefficients, length nsh
    CudaBuffer<double> dShpoly;          // distance-polynomial coeff, length nsh
    CudaBuffer<double> dHardness;        // Coulomb per-shell hardness, length nsh
    CudaBuffer<double> dXyz;             // geometry in bohr, length 3·nat (per geometry)
    CudaBuffer<double> dCN;              // coordination numbers, length nat (resident)
    CudaBuffer<double> dSE;              // CN-shifted self-energies, length nsh (resident)
    CudaBuffer<double> dGamma;           // Coulomb γ matrix, nsh² col-major (resident)
    CudaBuffer<double> dSdR;             // overlap derivative dS/dR_A, 3·nn (Stage 4)
    CudaBuffer<double> dPotrfWork;       // cuSOLVER potrf workspace (device chol)
    int                potrf_lwork = 0;

    // Stage 4 gradient: per-atom repulsion params (molecule-constant) + the
    // gradient work buffers. dGrad layout [3*i+k] Eh/Bohr.
    CudaBuffer<double> dRepAlpha, dRepZeff;  // per-atom, length nat
    CudaBuffer<double> dW;                    // energy-weighted density, nao²
    CudaBuffer<double> dQsh;                  // shell charges, length nsh
    CudaBuffer<double> dGrad;                 // gradient, 3·nat
    CudaBuffer<double> dEdcn;                 // CN coupling, length nat

    // Stage 5 (Part A): single-shot D4 EEQ charge model. Self-contained — does
    // NOT depend on beginBasis; eeqCharges allocates/uploads its own length-N
    // params + (N+1)×(N+1) augmented matrix and keeps the LU factor + CN resident
    // so eeqChargeResponseGradient reuses them for the adjoint solve. Claude Generated.
    int                eeq_n = 0;             // N for which the LU factor is valid
    CudaBuffer<double> dEeqXyz;               // 3·N geometry (Bohr)
    CudaBuffer<double> dEeqChi, dEeqGam;      // per-atom χ, γ (length N)
    CudaBuffer<double> dEeqAlp, dEeqCnf;      // per-atom α² , κ (length N)
    CudaBuffer<double> dEeqRcov;              // per-atom 4/3·rcov·Å→Bohr (length N)
    CudaBuffer<double> dEeqCn, dEeqCnRaw;     // log-compressed CN + raw CN (length N)
    CudaBuffer<double> dEeqM;                 // augmented matrix / LU factor, (N+1)²
    CudaBuffer<double> dEeqRhs;               // RHS [b;Q] → [q;λ], length N+1
    CudaBuffer<double> dEeqQ;                 // atomic charges q (length N, resident)
    CudaBuffer<double> dEeqAdjRhs;            // adjoint RHS [dEdq;0] → [z;…], length N+1
    CudaBuffer<double> dEeqDedq;              // uploaded dE_D4/dq (length N)
    CudaBuffer<double> dEeqU;                 // per-atom CN-response weight (length N)
    CudaBuffer<double> dEeqGrad;              // response gradient [3·N], [3a+k]
    CudaBuffer<double> dEeqWork;              // cuSOLVER getrf workspace
    CudaBuffer<int>    dEeqIpiv;              // LU pivots, length N+1
    int                eeq_lwork = 0;

    // Stage 5 (Part B1): device atomic Mulliken charges from the resident density.
    // dQat(A) = n0_at(A) − Σ_{μ∈A} pop_ao(μ); reduced from the resident dPop via
    // the resident dAo2at map, kept resident for the in-SCF D4 potential (B2).
    CudaBuffer<double> dN0at;                 // reference atom occupations (nat)
    CudaBuffer<double> dQat;                  // atomic charges q_at (nat, resident)
    // Stage 6 (S6.2): reference shell occupations for the resident q_sh reduction
    // (q_sh = n0_sh − Σ_{μ∈s} pop_ao(μ), scattered via dAo2sh into the resident
    // dQsh). Mirrors dN0at/dQat for shells. Claude Generated.
    CudaBuffer<double> dN0sh;                 // reference shell occupations (nsh)

    // Stage 5 (Part B2): in-SCF GFN2 D4 atom-potential dE_D4/dq on the device.
    // The CN-Gaussian + zeta weights are built on the host (buildRefWFlat) and
    // uploaded per iteration as W/dWq (nat·MAX_REF); the device runs the O(N²)
    // 7×7 reference contraction × BJ disp_sum → dEdq(A). Reference data
    // (c6_flat, sqrtZr4r2, refn, Z) + geometry + BJ params upload once/geometry.
    static constexpr int D4_MAX_REF = 7;      // mirrors D4ParameterGenerator::MAX_REF
    int                d4_nat = 0;
    double             d4_s6 = 0, d4_s8 = 0, d4_a1 = 0, d4_a2 = 0, d4_cut = 0;
    bool               d4_c6_uploaded = false;  // c6_flat is element data → upload once/process
    CudaBuffer<int>    dD4Z;                   // atomic numbers (nat)
    CudaBuffer<int>    dD4Nref;                // reference count per atom (nat)
    CudaBuffer<double> dD4Sqrt;                // sqrtZr4r2 per atom (nat)
    CudaBuffer<double> dD4Xyz;                 // geometry, Bohr (3·nat)
    CudaBuffer<double> dD4C6Flat;              // reference C6 block (MAX_ELEM²·MAX_REF²)
    CudaBuffer<double> dD4W, dD4dWq;           // per-iter weights (nat·MAX_REF)
    CudaBuffer<double> dD4Dedq;                // output dE_D4/dq (nat)
    // Claude Generated (Sep 2026): post-SCF 2-body gradient + ATM on the device.
    CudaBuffer<double> dD4dWc, dD4Eat, dD4Grad, dD4Dcn;   // nat*7 / nat / 3 nat / nat
    CudaBuffer<double> dD4AtmC6, dD4AtmDc6;               // nat^2 each (q=0 reference)
    CudaBuffer<int>    dD4NbPtr, dD4Nb;                   // ATM neighbour list
    // Nov 2026 (WP-PERIODIC-XTB G4a): periodic ATM image neighbour list and outputs
    CudaBuffer<double> dPbcXyz, dPbcTrans, dPbcR4r2, dPbcSr4r2, dPbcNbV, dPbcEat, dPbcGrad, dPbcDcn, dPbcVir, dPbcAtmRatio, dPbcAtmRatioT;
    CudaBuffer<int>    dPbcNbCnt, dPbcNbPtr, dPbcNbIdx, dPbcNbSlice;
    CudaBuffer<double> dPbcEwTrans;   // translations of the direct Ewald sums
    // Nov 2026 (G3): periodic multipole interaction matrices
    CudaBuffer<double> dPbcMrad, dPbcDtrans, dPbcRtrans, dPbcKexp, dPbcPhase, dPbcAmat, dPbcMpSf, dPbcMpKv;
    // Nov 2026 (G5a): periodic multipole gradient (moments, fixed-point accumulators)
    CudaBuffer<double> dPbcQ, dPbcDp, dPbcQp, dPbcGfix;
    // Nov 2026 (G4b): image-summed D4 BJ factor D(i, j) of the periodic in-SCF dE/dq
    CudaBuffer<double> dPbcD4D;
    // Nov 2026 (G2): periodic Ewald gamma (atom matrix A, phase block M, shell gamma, shell -> atom, hardness)
    CudaBuffer<double> dPbcEwA, dPbcEwM, dPbcGamma, dPbcShG, dPbcKtab, dPbcKoTrans;
    CudaBuffer<int>    dPbcShAt;
    // Nov 2026 (G5b): energy-weighted density of the periodic gradient
    CudaBuffer<double> dPbcWocc, dPbcCw, dPbcWmat;
    // Nov 2026 (G5c): periodic CN chain rule
    CudaBuffer<double> dPbcCnRcov, dPbcCnDedcn, dPbcCnTrans, dPbcCnFix, dPbcCnEn;
    // Nov 2026 (G5d): periodic repulsion
    CudaBuffer<double> dPbcRepAlp, dPbcRepZeff, dPbcRepTrans, dPbcRepE, dPbcRepFix;
    CudaBuffer<int>    dPbcRepLight;
    // Nov 2026 (H1): periodic H0/Pulay gradient (self-energies, AO/moment potentials, images, fixed-point sums)
    CudaBuffer<double> dPbcH0Se, dPbcH0Vao, dPbcH0Vdp, dPbcH0Vqp, dPbcH0Trans, dPbcH0Fix;
    // Nov 2026 (H2): periodic point-charge Ewald and Klopman-Ohno gradient (charges, k table, structure factors)
    CudaBuffer<double> dPbcEgQ, dPbcEgKtab, dPbcEgSf, dPbcEgFix, dPbcKoQsh, dPbcKoG, dPbcKoTr, dPbcKoFix;
    CudaBuffer<int>    dPbcKoShAt;
    // Nov 2026 (H3): periodic coordination number
    CudaBuffer<double> dPbcCnOut;
    // Nov 2026 (H4): periodic GFN1 D3 (images of the CN and of the pair sum, fixed-point sums)
    CudaBuffer<double> dPbcD3CnTr, dPbcD3PairTr, dPbcD3Fix, dPbcD3Fix2;
    // Nov 2026 (H5): periodic D4 pair term (weights, images, fixed-point sums)
    CudaBuffer<double> dPbcD4pW, dPbcD4pWq, dPbcD4pWc, dPbcD4pSq, dPbcD4pTr, dPbcD4pFix;
    CudaBuffer<int>    dPbcD4pZ, dPbcD4pNref;
    // Nov 2026 (G1b): lattice translations of the periodic S/H0 and multipole integral image sums
    CudaBuffer<double> dPbcIntTrans;
    bool               d4_pbc_ready = false;
    // Oct 2026: whole post-SCF D4 on the device (d4PostScfDevice)
    CudaBuffer<double> dD4Rad, dD4En;                     // covalent-CN tables (119)
    CudaBuffer<double> dD4Q, dD4QZero, dD4W0, dD4dWq0, dD4dWc0;
    CudaBuffer<double> dAtmEat, dAtmGrad, dAtmDcn, dD4Dtot, dD4Gtot;
    CudaBuffer<int>    dD4NbCnt;
    CudaBuffer<int>    dD4CnZ;                    // d4CovalentCnDevice
    CudaBuffer<double> dD4CnXyz, dD4CnOut;
    // Oct 2026: GFN1 D3(BJ) dispersion on the device (d3DispersionDevice)
    CudaBuffer<int>    dD3Z, dD3Type, dD3Nref;
    CudaBuffer<int>    dRepEz;                    // repulsion energy (repulsionEnergyDevice)
    CudaBuffer<double> dTlXyz, dTlDcn, dTlRcov, dTlGrad, dTlQ, dTlDp, dTlQp, dTlMrad, dTlCn, dTlRad, dTlVcn, dTlDer, dTlGmp;   // gradientTailDevice
    CudaBuffer<double> dRepEXyz, dRepEAlpha, dRepEZeff, dRepEAt;
    CudaBuffer<double> dD3Xyz, dD3Cn, dD3Gw, dD3Dgw, dD3Eat, dD3Grad, dD3Dcn, dD3C6, dD3R6, dD3Refcn, dD3Rcov;
    std::vector<double> h_d4_xyz;                         // host copy of the D4 geometry

    // Stage 6 (S6.2b): q-independent per-atom reference data so the device rebuilds
    // W/dWq from the resident SCF charges (k_d4_build_refw), removing the host
    // buildRefWFlat + W/dWq upload from the loop. Uploaded once per geometry by
    // beginDispersionWeights. Claude Generated.
    CudaBuffer<double> dD4Cn;                  // geometry-fixed CN per atom (nat)
    CudaBuffer<double> dD4Gi;                  // eta·gc per atom (nat)
    CudaBuffer<double> dD4Zeff;                // effective nuclear charge per atom (nat)
    CudaBuffer<double> dD4Refcn;              // ngw-bucketing reference CN (nat·MAX_REF)
    CudaBuffer<double> dD4Refcovcn;          // CN-Gaussian reference covCN (nat·MAX_REF)
    CudaBuffer<double> dD4Refq;              // reference charges (nat·MAX_REF)

    // Stage 5 (Part B3/B4): full device GFN2 potential build. The geometry-fixed
    // multipole interaction matrices (amat_*, nat²) + the per-shell third-order
    // hardness gamma3 upload once per geometry (beginPotential); residentSolvePotential
    // then builds v_sh (γ·q_sh + third-order) + the multipole v_dp/v_qp/v_at scalar
    // shift + the resident D4 dEdq, expands v_ao, and folds into the Fock+eigensolve —
    // so the host uploads only q_sh/dp_at/qp_at (+ the host-built D4 W/dWq) per iter.
    int                pot_nsh = 0;
    CudaBuffer<double> dMpAmatSD;   // charge-dipole, 3·nat² (col-major blocks [k])
    CudaBuffer<double> dMpAmatDD;   // dipole-dipole, 9·nat² (block [a*3+b])
    CudaBuffer<double> dMpAmatSQ;   // charge-quadrupole, 6·nat²
    // Claude Generated (Sep 2026): on-the-fly interaction (no stored nat² matrices).
    bool               mp_otf = false;
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB R2): periodic device potential. gamma_pbc_resident / mp_pbc_resident:
    // ewaldGammaPeriodic / multipoleMatricesPeriodic left the periodic gamma in dGamma and the 18 periodic multipole
    // blocks in dMpAmat* for this geometry; pot_pbc (set only by beginPotentialPeriodic, cleared by every other
    // beginPotential*) makes buildDevicePotentialOnly take the periodic D4 dE/dq gather.
    bool               gamma_pbc_resident = false;
    bool               mp_pbc_resident = false;
    int                mp_pbc_nat = 0;
    bool               pot_pbc = false;
    double             mp_dmp3 = 3.0, mp_dmp5 = 4.0;
    /// Claude Generated (Dec 2026): integrals and gradient by shell pairs, atom-pair kernels with fewer operations (k_*_short), D4
    /// three-body term in FP32, pair list kept over geometries (setPairKernels, -gpu_pair_kernels). Off: the former kernels.
    bool pair_kernels = true;   // CUDA since Dec 27, 2026 (measured on RTX A4500)
    /// Claude Generated (Dec 2026): D4 three-body term with FP32 triples into dAtmEat, dAtmGrad, dAtmDcn (see k_atm32_triples).
    CudaBuffer<float> dAtmV, dAtmC, dAtmSc6;
    CudaBuffer<double> dAtmPart;
    bool atmFP32(int nat, int total, double s9, double a1, double a2, double cut2);
    bool atmFP32Periodic(int nat, int total, double s9, double a1, double a2, double cut2, bool virial);
    /// k_*_short, CURCUMA_GPU_PAIR_SHORT=0: off.
    bool pairShort() const { return pair_kernels && pairShortWanted(); }
    static bool pairShortWanted() { static const bool on = [] { const char* e = std::getenv("CURCUMA_GPU_PAIR_SHORT"); return !(e && *e == '0'); }(); return on; }
    bool mpShort() const { return pairShort() && mp_otf && mp_dmp3 == 3.0 && mp_dmp5 == 4.0; }
    int                d4_nslot = 0;           ///< elements present (0: more than D4_SLOTS or without references)
    CudaBuffer<int>    dD4Slot, dD4SlotZ;
    CudaBuffer<double> dD4SlotR;
    CudaBuffer<float>  dD4Tab;                 ///< tables of k_d4_dedq_tables
    CudaBuffer<double> dMpXyz;      // geometry (Bohr), 3·nat
    CudaBuffer<double> dMpRad;      // CN-dependent damping radii, nat
    CudaBuffer<double> dMpDkernel;  // on-site dipole XC kernel, nat
    CudaBuffer<double> dMpQkernel;  // on-site quadrupole XC kernel, nat
    CudaBuffer<double> dGamma3;     // per-shell third-order hardness Γ_s, nsh
    CudaBuffer<double> dGamma3At;   // Oct 2026: per-atom third-order hardness Γ_A (GFN1 resident loop), nat
    CudaBuffer<double> dPotQsh;     // uploaded shell charges q_sh, nsh
    CudaBuffer<double> dInDpAt;     // uploaded atomic dipoles dp_at, 3·nat
    CudaBuffer<double> dInQpAt;     // uploaded atomic quadrupoles qp_at, 6·nat
    CudaBuffer<double> dVsh;        // shell potential v_sh, nsh
    CudaBuffer<double> dVat;        // atom potential v_at, nat

    // WP4b (Claude Generated June 2026): in-SCF implicit-solvation reaction field.
    // dSolvB is the nat×nat Born interaction matrix B (keps-scaled, incl. self-energy
    // + HB diagonal; symmetric, column-major). When solv_active, the device potential
    // build adds v_at += B·q_at (GFN2 Mulliken charges) so the SCF feels the solvent.
    CudaBuffer<double> dSolvB;      // Born matrix B, nat·nat
    CudaBuffer<double> dSolvShift;  // GFN1: B cm5, nat
    bool               solv_shift = false;
    bool               solv_active = false;

    // Stage 6 (S6.1): device occupation. k_occupations fills the resident dOcc
    // from the resident dEps (no host round-trip in the loop); dOccMu/dOccNcol
    // carry the converged chemical potential + the occupied-column count for the
    // component test. Claude Generated.
    CudaBuffer<double> dOccMu;      // chemical potential µ (1 double)
    // Open shell on the resident loop (Oct 2026): the two spin channels, summed into dOcc.
    CudaBuffer<double> dOccA, dOccB;
    bool   loop_open = false;
    bool   potentials_resident = false;   // Oct 2026: dVao/dVdp/dVqp hold the converged potentials (convergedPotentials)
    bool   loop_gfn1 = false;        // Oct 2026: the resident loop runs GFN1 (shell charges only, atom-resolved third order)
    double loop_nalpha = 0.0, loop_nbeta = 0.0;
    CudaBuffer<int>    dOccNcol;    // last column with occ>1e-12 (1 int)

    // Stage 6 (S6.3): device SCC energy. dEScratch holds γ·q_sh (nsh) for the
    // Coulomb dot; dESca accumulates the third-order + multipole scalars (2 doubles,
    // atomicAdd targets). Claude Generated.
    CudaBuffer<double> dEScratch;   // γ·q_sh, nsh
    CudaBuffer<double> dESca;       // [E_third, E_multipole]
    // Oct 2026: deterministic charges / moments. CSR offsets of the AO -> shell, AO -> atom and shell -> atom maps
    // (valid when the maps are sorted, which they are for every basis curcuma builds): the per-shell / per-atom sums
    // run in a fixed order in one thread instead of atomicAdd in arrival order. csr_ok false = the atomic kernels.
    CudaBuffer<int>    dShAoOff, dAtAoOff, dAtShOff;
    CudaBuffer<double> dMomPart;           // per-AO moment partials [nao * 9]
    bool               csr_ok = false;
    void launchQshFromPop(cudaStream_t s);
    void launchQatFromPop(cudaStream_t s);
    void launchQatFromQsh(const double* qsh, double* qat, cudaStream_t s);
    CudaBuffer<double> dEPart3, dEPartM;   // Oct 2026: per-block partials of the energy kernels (fixed-order sum)

    // Stage 6 (S6.4): device Broyden mixer state. The packed SCC vector has length
    // broyden_N (= nsh + 9·nat for GFN2). The history dF/u live as the first M
    // columns of N×max_hist column-major matrices (a ring buffer over the slots —
    // vnext is invariant to the column order, so dropping the oldest slot matches
    // the host FIFO); vin_last/F_last + the M×M Gram solve scratch stay resident
    // across SCF iterations. Claude Generated.
    int    broyden_N = 0, broyden_iter = 0, broyden_push = 0, broyden_maxhist = 20;
    double broyden_alpha = 0.25, broyden_w0 = 0.01;
    CudaBuffer<double> dBroyVin, dBroyVout, dBroyVnext;          // scratch (test upload)
    CudaBuffer<double> dBroyF, dBroyFLast, dBroyVinLast, dBroyDFtmp;  // length N
    CudaBuffer<double> dBroyDFmat, dBroyUmat;                    // N × max_hist (col-major)
    CudaBuffer<double> dBroyGram, dBroyC, dBroyGamma;            // M×M / M / M
    // Broyden seed preconditioner M (Claude Generated, Oct 2026; broydenSetPreconditioner).
    // The blocks stay resident under pc_tag; pc_active / the guard are per SCF (broydenBegin).
    int    broyden_step = 0;                 // updates since broydenBegin (guard index n)
    bool   pc_active = false, pc_keep = false, pc_best = false;
    int    pc_N = 0, pc_nblocks = 0, pc_maxdim = 0, pc_fired_at = -1;
    unsigned long long pc_tag = 0;
    BroydenGuard pc_guard;
    CudaBuffer<double> dPcB, dPcFb;          // concatenated row-major blocks / C (length N)
    CudaBuffer<int>    dPcIdx, dPcIoff, dPcBoff;
    CudaBuffer<double> dPcTmp, dPcXbest, dPcFbest;  // length N

    // Stage 6 (S6.5): fused device-driven loop. The geometry-fixed scalars + the
    // convergence dq scratch; everything else reuses the resident Stage 2-5/6
    // buffers. The host polls only dq + the 4 energy scalars (O(1)) per step.
    int    loop_nsh = 0, loop_nat = 0, loop_nao = 0, loop_nocc_pairs = 0;
    double loop_Tele = 0.0, loop_nelec = 0.0;
    CudaBuffer<double> dDq;         // max|q_sh_out − q_sh_in| (1 double)
    CudaBuffer<double> dDqSq;       // sum (x_out − x_in)^2 over the SCC vector (1 double), scf_criterion xtb
    double last_dq_sumsq = -1.0;    // host copy of dDqSq after the last resident step

    // Claude Generated (Sep 2026): pre-allocation memory check (beginBasis).
    bool        memory_check = true;
    std::string last_error;

    // Claude Generated (Sep 2026): phase profiler for the device path, enabled by the
    // environment variable CURCUMA_GPU_PROFILE. Each mark synchronises the stream (kernels are
    // asynchronous, so host clocks are meaningless without it) and accumulates the wall time
    // since the previous mark under a phase name. Disabled = no synchronisation, no cost.
    bool prof = std::getenv("CURCUMA_GPU_PROFILE") != nullptr;
    // Claude Generated (Sep 29, 2026): the thread-per-atom originals of the warp-per-atom pair kernels.
    bool thread_per_atom = std::getenv("CURCUMA_GPU_THREAD_PER_ATOM") != nullptr;
    std::vector<std::string> prof_names;
    std::vector<double>      prof_ms;
    std::vector<int>         prof_calls;
    std::vector<double>      prof_mem_mib;   // largest device memory in use at a mark of that phase
    std::chrono::steady_clock::time_point prof_t;
    void profStart()
    {
        if (!prof) return;
        cudaStreamSynchronize(stream);
        prof_t = std::chrono::steady_clock::now();
    }
    void profMark(const char* name)
    {
        if (!prof) return;
        cudaStreamSynchronize(stream);
        const auto t = std::chrono::steady_clock::now();
        const double ms = std::chrono::duration<double, std::milli>(t - prof_t).count();
        prof_t = t;
        profAdd(name, ms);
    }
    /// Add a timing without moving the mark (sub-phases measured elsewhere, e.g. inside the
    /// multi-GPU eigensolver). Also records the device memory in use on this context's device.
    void profAdd(const char* name, double ms)
    {
        if (!prof) return;
        size_t free_b = 0, total_b = 0;
        double used = 0.0;
        if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess)
            used = static_cast<double>(total_b - free_b) / (1024.0 * 1024.0);
        for (size_t i = 0; i < prof_names.size(); ++i) {
            if (prof_names[i] == name) {
                prof_ms[i] += ms; ++prof_calls[i];
                prof_mem_mib[i] = std::max(prof_mem_mib[i], used);
                return;
            }
        }
        prof_names.emplace_back(name);
        prof_ms.push_back(ms);
        prof_calls.push_back(1);
        prof_mem_mib.push_back(used);
    }

    // Claude Generated (Sep 2026): screened (sparse) AO-pair storage for S, H0, dp_int, qp_int.
    // See the "Screened (sparse) AO-pair storage" kernel block for the layout.
    // Claude Generated (Sep 2026, multi-GPU): the pattern density P(r,c) = sum_k Cw(r,k) C(c,k)
    // is a sum over the occupied columns, so it splits over GPUs without any approximation: every
    // device evaluates the SAME pattern over its own slice of k and the partial results are added.
    // Only a column slice of C (n x kn) travels per step, not the whole matrix.
    struct DensityHelper {
        int          device = -1;
        cudaStream_t stream = nullptr;
        cudaEvent_t  done   = nullptr;
        double*      dC     = nullptr;   // n x kn slice of the eigenvectors
        double*      dCw    = nullptr;   // the same slice scaled by the occupations
        double*      dOcc   = nullptr;   // kn occupations
        double*      dPsp   = nullptr;   // partial density on the pattern (nnz)
        int*         dRow   = nullptr;   // pattern (geometry-constant)
        int*         dCol   = nullptr;
        int*         dUp    = nullptr;   // entries with row <= col
        int*         dPerm  = nullptr;   // transposed entry
        int          cap_cols = 0;
        int          cap_nnz  = 0;
        long         pattern_gen = -1;
        double*      stage  = nullptr;   // nnz staging buffer on the PRIMARY device
    };
    std::vector<int>           dens_devices;    // helper devices (never the context's own)
    std::vector<DensityHelper> dens_helpers;
    bool                       dens_failed = false;
    int                        dens_min_nao = 4000;
    std::string                dens_error;
    std::string                dens_skip_reason;   ///< G2-6: why the split did not run (last cause)
    int                        dens_steps = 0;
    long                       pattern_generation = 0;   // bumped when the screened pattern changes

    void releaseDensityHelpers()
    {
        for (DensityHelper& h : dens_helpers) {
            cudaSetDevice(h.device);
            for (void** p : { reinterpret_cast<void**>(&h.dC), reinterpret_cast<void**>(&h.dCw),
                              reinterpret_cast<void**>(&h.dOcc), reinterpret_cast<void**>(&h.dPsp),
                              reinterpret_cast<void**>(&h.dRow), reinterpret_cast<void**>(&h.dCol),
                              reinterpret_cast<void**>(&h.dUp), reinterpret_cast<void**>(&h.dPerm) })
                if (*p) { cudaFree(*p); *p = nullptr; }
            if (h.done) { cudaEventDestroy(h.done); h.done = nullptr; }
            if (h.stream) { cudaStreamDestroy(h.stream); h.stream = nullptr; }
            cudaSetDevice(device);
            if (h.stage) { cudaFree(h.stage); h.stage = nullptr; }
            h.cap_cols = h.cap_nnz = 0;
            h.pattern_gen = -1;
        }
        dens_helpers.clear();
        cudaSetDevice(device);
    }

    // Claude Generated (Sep 2026, multi-GPU step 3): optional multi-GPU eigensolve, created on
    // first use. dist_failed latches after a failure so the SCF does not retry every iteration.
    std::vector<int> dist_devices;
    std::string      dist_backend = "auto";
    int              dist_block = 128;
    int              dist_min_nao = 4000;
    int              dist_potrf = 0;          // Cholesky factorisations done on the devices
    void*            dist_backup = nullptr;   // FP64 verification copy of F on a helper device
    int              dist_backup_dev = -1;
    size_t           dist_backup_bytes = 0;
    std::string      dist_potrf_status;       // why one was not (empty: never refused)
    bool             dist_fp32 = true;
    bool             dist_failed = false;
    // Claude Generated (Sep 2026): -1 = this backend's FP32 solve was verified WRONG on this
    // machine, 1 = verified correct, 0 = not tested yet. cusolverMg FP32 failed here (4x A4500,
    // CUDA 13.3, n = 15444: the SCF diverged from the first iteration while the eigenvalue sum
    // still matched, so a trace check does not catch it) - but that is one library version on one
    // machine, so it is measured per run instead of hard-coded.
    int              dist_fp32_state = 0;
    int              dist_fp64_state = 0;   // same, for the FP64 solves (see verifyDistributed)
    bool             dist_verify = true;    // -gpu_eigensolver_verify
    CudaBuffer<float>  dProbeV, dProbeY, dProbeT, dProbeA;   // FP32 probe vectors + copy of A
    CudaBuffer<float>  dProbeU;                               // scratch for the back-transformed check
    CudaBuffer<double> dProbeVd, dProbeYd, dProbeTd, dProbeAd, dProbeSd;
    int              dist_solves = 0;
    long             l_generation = 0;   // bumped whenever dL (Cholesky factor of S) is rewritten
    std::string      dist_status;
    std::string      dist_degrade;   ///< G2-7: part of the solve stays on this device (see accessor)
    std::unique_ptr<DistributedEigensolver> dist;

    /// 1 = solved on several GPUs, 0 = not used (input intact, run the single-GPU solver),
    /// -1 = failed after the input was overwritten.
    /// With back_L != nullptr (FP32 only) the backend also back-transforms the eigenvectors,
    /// C = L^-T Q, on the devices when it can; *back_done then tells whether it did.
    int distSolve(int n, void* A, void* eig, bool fp32, const void* back_L = nullptr,
                  bool* back_done = nullptr)
    {
        if (back_done) *back_done = false;
        if (!distReady(n, fp32)) return 0;
        if (cudaStreamSynchronize(stream) != cudaSuccess) return 0;
        // First FP32 solve on this machine: keep a copy of the input so the returned eigenpairs
        // can be checked against it, and so this call can be redone on this device if they are
        // wrong. One n x n FP32 copy, once per run; if it does not fit, FP32 is not distributed
        // (an unverified FP32 backend could return silently wrong eigenvectors).
        // CURCUMA_GPU_EIG_VERIFY_ALWAYS=1 verifies EVERY distributed FP32 solve, not just the
        // first. Diagnostic: cusolverMg passed the first check here and still made the SCF
        // diverge, i.e. a later call went wrong. Claude Generated (Sep 2026).
        // EVERY distributed solve is verified, not just the first: cusolverMg passed the first
        // check here and degraded later (solve 1 residual 1.4e-6, solve 2 8.7e-2), which a one-shot
        // gate cannot catch - the run then converged to an energy 1.65 kcal/mol off. The check is
        // three matrix-vector products plus one n x n copy, i.e. well under a percent of a solve.
        bool verify = fp32 && dist_verify && dist_fp32_state >= 0;
        bool verify64 = !fp32 && dist_verify && dist_fp64_state >= 0;
        if (verify64) {
            try {
                dProbeAd.ensure(static_cast<int>(static_cast<size_t>(n) * n));
                dProbeVd.ensure(n); dProbeYd.ensure(n); dProbeTd.ensure(n);
            } catch (...) {
                dProbeAd.free(); dProbeVd.free(); dProbeYd.free(); dProbeTd.free();
                dist_fp64_state = -1;
                dist_status = std::string(dist->name()) + ": FP64 verification needs one more n x n "
                    "buffer than fits on device " + std::to_string(device)
                    + "; the eigensolve stays on that device";
                return 0;
            }
            const int b = 256;
            k_probe_filld<<<(n + b - 1) / b, b, 0, stream>>>(dProbeVd.ptr, n, 0x85EBCA6Bu);
            if (cudaGetLastError() != cudaSuccess
                || cudaMemcpyAsync(dProbeAd.ptr, A, sizeof(double) * static_cast<size_t>(n) * n,
                                   cudaMemcpyDeviceToDevice, stream) != cudaSuccess
                || cudaStreamSynchronize(stream) != cudaSuccess)
                verify64 = false;
        }
        if (verify) {
            try {
                dProbeA.ensure(static_cast<int>(static_cast<size_t>(n) * n));
                dProbeV.ensure(n); dProbeY.ensure(n); dProbeT.ensure(n);
            } catch (...) {
                dProbeA.free(); dProbeV.free(); dProbeY.free(); dProbeT.free();
                dist_fp32_state = -1;
                dist_status = std::string(dist->name()) + ": FP32 verification needs one more "
                    "n x n buffer than fits on device " + std::to_string(device)
                    + "; only FP64 is distributed";
                return 0;
            }
            const int b = 256;
            k_probe_fill<<<(n + b - 1) / b, b, 0, stream>>>(dProbeV.ptr, n, 0x9E3779B9u);
            if (cudaGetLastError() != cudaSuccess
                || cudaMemcpyAsync(dProbeA.ptr, A, sizeof(float) * static_cast<size_t>(n) * n,
                                   cudaMemcpyDeviceToDevice, stream) != cudaSuccess
                || cudaStreamSynchronize(stream) != cudaSuccess)
                verify = false;
        }
        // Claude Generated (Sep 29, 2026): FP32 back-transform on the devices (column split)
        // instead of one n x n strsm on this device. CURCUMA_GPU_EIG_LOCAL_BACKXF=1 keeps it here.
        const bool back_on_devices = fp32 && back_L && dist->supportsBackTransform()
                                     && !std::getenv("CURCUMA_GPU_EIG_LOCAL_BACKXF");
        bool solved = back_on_devices
            ? dist->solveBackTransformed(n, A, back_L, l_generation, eig, fp32, device)
            : dist->solve(n, A, eig, fp32, device);
        // Claude Generated (Sep 2026): CURCUMA_GPU_EIG_CORRUPT=1 deliberately damages the returned
        // eigenvectors, to check that verifyDistributedFp32() actually notices. A detector that is
        // never tested against a known-bad input is not a detector.
        if (solved && verify && std::getenv("CURCUMA_GPU_EIG_CORRUPT")) {
            const size_t ncorrupt = static_cast<size_t>(n) * std::max(1, n / 20);
            cudaMemsetAsync(A, 0, sizeof(float) * ncorrupt, stream);
            cudaStreamSynchronize(stream);
        }
        cudaSetDevice(device);
        if (prof) {
            double sc = 0.0, so = 0.0, ga = 0.0;
            dist->lastTimings(sc, so, ga);
            profAdd(fp32 ? "  multi-GPU FP32: scatter" : "  multi-GPU FP64: scatter", sc);
            profAdd(fp32 ? "  multi-GPU FP32: solve" : "  multi-GPU FP64: solve", so);
            profAdd(fp32 ? "  multi-GPU FP32: gather" : "  multi-GPU FP64: gather", ga);
            if (back_on_devices) {
                double re = 0.0, ba = 0.0;
                dist->lastGeneralizedTimings(re, ba);
                profAdd("  multi-GPU FP32: back-transform (in solve)", ba);
            }
        }
        if (solved) {
            ++dist_solves;
            bool rejected = false;
            if (verify && verifyDistributedFp32(n, static_cast<const float*>(A),
                                                static_cast<const float*>(eig),
                                                back_on_devices ? static_cast<const float*>(back_L) : nullptr)
                && dist_fp32_state < 0) {
                // Wrong eigenpairs: put the input back and let the caller solve on this device.
                rejected = (cudaMemcpyAsync(A, dProbeA.ptr, sizeof(float) * static_cast<size_t>(n) * n,
                                            cudaMemcpyDeviceToDevice, stream) == cudaSuccess
                            && cudaStreamSynchronize(stream) == cudaSuccess);
                --dist_solves;
            }
            if (verify64 && verifyDistributedFp64(n, static_cast<const double*>(A),
                                                  static_cast<const double*>(eig), false)
                && dist_fp64_state < 0) {
                rejected = (cudaMemcpyAsync(A, dProbeAd.ptr, sizeof(double) * static_cast<size_t>(n) * n,
                                            cudaMemcpyDeviceToDevice, stream) == cudaSuccess
                            && cudaStreamSynchronize(stream) == cudaSuccess);
                --dist_solves;
            }
            // The probe buffers stay allocated: re-allocating ~1 GB per solve cost 38 s of the
            // 222 s polymer_2x run (measured), while keeping them costs one n x n buffer.
            // releaseEigenWorkspaces() frees them when the SCF is over.
            if (rejected) return 0;            // input restored -> single-GPU path
            if (back_done) *back_done = back_on_devices;
            // Only THIS call's precision decides: an earlier FP32 rejection must not fail a
            // perfectly good FP64 solve (it did, and aborted the SCF at the first FP64 iteration).
            if ((fp32 && dist_fp32_state < 0) || (!fp32 && dist_fp64_state < 0)) return -1;
            return 1;
        }
        dist_failed = true;
        dist_status = std::string(dist->name()) + " failed (n = " + std::to_string(n)
            + (fp32 ? ", FP32" : ", FP64") + "); single-GPU solver from here on";
        return dist->inputIntact() ? 0 : -1;
    }

    /// Claude Generated (Sep 2026): drop every eigensolver workspace and FP32 copy on this device
    /// and the multi-GPU solver's per-device buffers. Called once the SCF has converged: the
    /// post-SCF phase (dense P rebuild, D4, gradient W) otherwise stacks on top of them (polymer_2x:
    /// the device peak sat between SCF end and gradient start while ~3.5 GB per GPU were idle).
    // Stage 2 pseudo-diagonalisation state (Claude Generated, Sep 29, 2026).
    bool   pseudo_enabled = false;
    double pseudo_max_dq = 0.05;
    int    pseudo_max_steps = 8;
    int    pseudo_consecutive = 0;   // pseudo steps since the last full solve
    int    pseudo_taken = 0, pseudo_rejected = 0;
    double last_dq = 1e300;          // max|dq| of the previous resident step
    bool   host_pseudo = false;      // Nov 2026 (G1c): pseudo steps also in the host-driven loop (periodic cell)
    int    host_pseudo_n = 0;
    bool   in_resident_step = false; // pseudo steps only inside residentScfStep
    bool   cprev_valid = false;      // dCprev32 holds the previous step's eigenvectors (AO basis)
    CudaBuffer<float>  dCprev32, dPsT, dPsGov, dPsWork;
    CudaBuffer<double> dPsG, dPsStats;
    CudaBuffer<unsigned int> dPsMax;
    // FP64 pseudo steps (-scf_pseudo_diag_fp64): the same step in FP64 (stage 3 of the cost plan,
    // and the whole SCF on GPUs whose FP64 is not throttled).
    bool   pseudo_fp64 = false;
    static int pseudoEarlyMinNao() { static const int v = [] { const char* e = std::getenv("CURCUMA_GPU_EARLY_MIN"); return e && *e ? std::atoi(e) : 250; }(); return v; }   // measured from about 300 basis functions on (docs/SQM_SYCL.md)
    double pseudo_early_max_dq = 0.0;  // FP32 pseudo steps up to this max|dq| under stricter gates (setPseudoEarlyMaxDq), 0 = off
    int    pseudo_fp64_min_nao = 0;   // FP64 pseudo steps from this many basis functions on (setPseudoFp64MinNao)
    bool   cprev64_valid = false;
    int    pseudo_consecutive64 = 0;
    float  pseudo_last_max_theta = 0.0f;
    bool   c_exact_eigenvectors = true;   // dC/dEps come from a full eigensolve (false after a pseudo step)
    CudaBuffer<double> dCprev64, dPsT64, dPsGov64, dPsWork64;
    void releasePseudoDiag()
    {
#if XTB_CARD_STEPS
        if (cprev_valid && dCprev32.ptr && carry_max > 0 && !loop_open && loop_nao >= pseudoEarlyMinNao()) {
            dCarry = std::move(dCprev32);
            carry_n = loop_nao;
            carry_no = loop_nocc_pairs;
        }
#endif
        dCprev32.free(); dPsT.free(); dPsGov.free(); dPsWork.free(); dPsG.free(); dPsStats.free(); dPsMax.free();
#if XTB_CARD_STEPS
        if (fc_valid && dPsT64.ptr) dFcT = std::move(dPsT64);   // the gradient still needs it
#endif
        dCprev64.free(); dPsT64.free(); dPsGov64.free(); dPsWork64.free();
#ifdef USE_SYCL
        dDbTf.free(); dDbCwf.free(); dDbCf.free(); dPsB64.free(); dDensBase.free(); dOccCg.free();
        dens_base_ncol = 0;
        dEdge.free();
        ps_gv_valid = ps_orth_valid = ps_gvv_valid = false;
        ps_orth_rest = 0.0f;
        cprev64_occ_only = false;
#endif
        cprev_valid = cprev64_valid = false;
        pseudo_consecutive = pseudo_consecutive64 = 0;
    }
    bool pseudoDiagStep(int n);
    /// Claude Generated (Oct 2026, CUDA/ROCm parity item 1): probe of the new Cholesky factor in dL against dS,
    /// | L (L^T v) - S v |_2 <= 1e-10 | S v |_2 for a fixed vector v. 1 = ok, 0 = failed, -1 = device error.
    int  probeCholeskyFactor(int n);
    int  factorOverlap(int nao);   ///< L = chol(S) in dL (sparse storage: dL holds S before). 1 = done, 0 = not positive definite, -1 = error
    bool ensureFactor(int n);
    /// Claude Generated (Oct 2026, parity item C2): dense density P = Cs Cs^T with Cs(:,k) = sqrt(occ_k) C(:,k) by dsyrk on the
    /// occupied columns (half the flops of the GEMM), lower triangle mirrored. Opt-in: CURCUMA_GPU_DENSITY_SYRK=1.
    bool densitySyrk(int n, int ncol);
#if XTB_CARD_STEPS
    /// Claude Generated (Dec 2026): pattern density as block matrix products, see the definition.
    bool densityPatternBlocks(int n, int ncol, double* Psp, bool fp32, bool converted = false);   ///< converted: dDbCwf, dDbCf are set
    bool exactOverlapTimesC(int n, int no, const double* C, const float* Cf, float* O, float* G, float* W, double* X, double* dS_diag);
    bool exactGram(int n, int no, const double* C, const float* Cf, const double* X, float* L, float* R, double* M);
    CudaBuffer<double> dGridH;   ///< grids of exactOverlapTimesC / exactGram: n rows of S, no columns of C, no columns of X
    bool splitProduct(int n, int no, const float* O, const double* d, const double* C, const float* Cf, float* W, double* T);
    bool weightedDensityF(int n, int no, const double* C, const double* T, double s, bool pattern);
    /// Claude Generated (Dec 2026): products of a matrix with the screened pair pattern (F, S) and a dense one, see patternTimes.
    static constexpr int PT_ROWS = 512;   ///< rows per block
    static constexpr int PT_PIECE = 4096; ///< columns of C at a time
    struct PtSpan { int row, first, count, packed; };   ///< block of rows, columns first .. first + count - 1, position in the packed matrix
    std::vector<PtSpan> pt_span;
    int                 pt_packed = 0;                  ///< columns of the packed matrix
    long                pt_generation = -1;             ///< pattern_generation the spans belong to
    CudaBuffer<int>     dPtPerm, dPtCol, dPtRow;        ///< functions in spatial order; column and first row per packed column
    void buildPatternBlocks(const std::vector<std::vector<int>>& nb, const double* xyz_bohr);
    bool patternTimes(int n, int nc, const float* A, const float* C, float* T);
    std::vector<PtSpan> pt_low;                         ///< pt_span from the block's own first row on
    int                 pt_low_packed = 0;
    CudaBuffer<int>     dPtPos, dPtLow;                 ///< spatial position of a function; per block and function: column in the packed lower part
    bool patternWanted(int n, int nc, int packed, double most) const;
    int  patternOuter(int n, int ncol, float scale, float* A, float* B, bool add, double* Psp);
    std::vector<int> h_pt_perm, h_pt_pos, h_pt_lut, h_pt_low;     ///< host copies for the second card; lut: column in the packed matrix per block and function

    /// Claude Generated (Dec 2026): second card for F C_o and G_ov of the FP32 rotation steps (twoStart). It holds the orbitals too and
    /// repeats rotation and norms, so only F (its stored entries), half of G_ov and the angles cross the bus.
    struct SecondCard {
        int              device = -1;
        cudaStream_t     stream = nullptr;
        cublasHandle_t   cublas = nullptr;
        CudaBuffer<float> C, T, G, P, X, Y, F, t;
        CudaBuffer<double> g;
        CudaBuffer<unsigned int> max;
        CudaBuffer<int>  perm, pos, lut, row, col, low, up;
        int              used = 0;        ///< steps and densities so far
        long             pattern = -1;    ///< pattern_generation of the tables
        long             valid = -1;      ///< solve_count of the step whose orbitals C are
        const float*     of = nullptr;    ///< the orbitals on the first card that C copies
    } second;
    /// Orbitals split by rows over the cards (xtb_split.h, Claude Generated, Dec 2026): CURCUMA_GPU_SPLIT = number of cards, 0 = off. No dense matrix then: F in dSpF.
#ifdef USE_SYCL
    std::unique_ptr<XtbSplitOrbitals> split;
#endif
    std::vector<cudaStream_t> split_streams;
    CudaBuffer<double> dSpF;
    bool split_on = false, split_first = false;
    static int splitCards()
    {
#ifndef USE_SYCL   // split orbitals need xtb_split.h (SYCL)
        return 0;
#endif
        static const int v = [] { const char* e = std::getenv("CURCUMA_GPU_SPLIT"); return e && *e ? std::atoi(e) : 0; }(); return v;
    }
    bool splitWanted() const { return splitCards() > 0 && sparse && !loop_open && !spin_channels && !pot_pbc && !dens_compl; }
    bool splitBegin(int n);
    bool splitMolecules(const std::vector<std::vector<int>>& ao, const std::vector<int>& off, const std::vector<int>& first, const std::vector<int>& place, const std::vector<double>& c,
                        const std::vector<std::vector<float>>& large);
    void splitRelease()
    {
#ifdef USE_SYCL
        split.reset();
#endif
        split_on = false;
        for (cudaStream_t s : split_streams) cudaStreamDestroy(s);
        split_streams.clear();
        dSpF.free();
    }
    CudaBuffer<float> dSecF, dSecP;       ///< first card: stored entries of F; the second card's part of the density
    long solve_count = 0;                 ///< eigensolves and rotation steps so far
    bool second_failed = false;
    bool patternProduct(cublasHandle_t lib, cudaStream_t queue, int n, int nc, const float* P, const int* perm, float* X, float* Y, const float* C, float* T) const;
    bool twoReady(int n, int no);
    bool twoStart(int n, int no, int h0, int v0, const float* F, const float* C);
    bool twoRotate(int n, int no, const float* theta);
    int  twoDensity(int n, int no, double* Psp);
    void releaseSecond();
    void secondOff(const char* why)   ///< one card from here on, said once
    {
        fprintf(stderr, "CURCUMA_GPU_TWO_CARDS: second card not used, %s\n", why);
        releaseSecond();
        second_failed = true;
    }
    CudaBuffer<double> dDbT, dDbRow;
    CudaBuffer<float>  dDbTf, dDbCwf, dDbCf;
    bool step_fp32 = false;   ///< the eigenvectors of the running SCF step come from an FP32 solve
    /// FP32 density: FP32 eigenvectors and the previous step far from convergence. Its rounding changes max|dq| by about 1e-5
    /// (2910 atoms); used up to the end it cost one more FP64 step.
    bool densityFP32() const
    {
        static const double lim = [] { const char* e = std::getenv("CURCUMA_GPU_DENSITY_FP32_DQ"); return e && *e ? std::atof(e) : 3e-4; }();
        return step_fp32 && last_dq > lim;
    }
#endif
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB E1): closed-shell density from the virtual complement,
    // P = 2 (S^-1 - C_v C_v^T), for the host-driven periodic loop (setHostLoopDensityComplement). S^-1 is built
    // once per Cholesky factor (dpotri, sinv_gen == l_generation); c_cols_valid = number of columns of dC that
    // hold eigenvectors (n after a full or pseudo step, n_eig after a partial solve).
    bool dens_compl = false;
    bool res_occ_all_two = false;     // R3: the resident step's occupations are all 2 (set per step)
    CudaBuffer<int> dOccFlag;
    CudaBuffer<double> dSinv, dSinvWork;
    long sinv_gen = -1;
    int  c_cols_valid = 0;
    long dens_compl_taken = 0;
    bool densityComplement(int n, int ncol);
#ifdef USE_SYCL
    static bool densitySyrkWanted() { return true; }   // half the time of the GEMM (Arc Pro B70)
#else
    static bool densitySyrkWanted() { static const bool on = [] { const char* e = std::getenv("CURCUMA_GPU_DENSITY_SYRK"); return e && *e && *e != '0'; }(); return on; }
#endif
    CudaBuffer<double> dLProbeV, dLProbeW, dLProbeU;   ///< probe vectors v, L L^T v, S v
    int  lprobe_fail_left = -2;                        ///< CURCUMA_GPU_FAIL_LPROBE=k: corrupt the factor k times (-2: not read yet)
    long lprobe_recomputes = 0;                        ///< factors recomputed after a failed probe
    int  pseudoDiagStep64(int n);
#if XTB_CARD_STEPS
    /// Claude Generated (Dec 2026): the FP64 step for the occupied orbitals only, see the definition. 1 = done, 0 = not applicable
    /// (F and the vectors untouched), -1 = failed after the FP32 vectors were changed (F untouched),
    /// -2 = failed while F was overwritten.
    int  pseudoDiagStepOcc64(int n);
    int  orthonormaliseOccF(int n, int no, const float* L, float* C, float* B, float* M, const float* theta = nullptr);
    /// Claude Generated (Dec 2026): short cuts of the FP32 pseudo steps, bit mask CURCUMA_GPU_STEP_SHORT (default 7, 0 = off):
    /// 1 = virtual Rayleigh quotients of an earlier step, 2 = overlap from theta^T theta, 4 = density by its change (densityDelta).
    static int stepShort() { static const int m = [] { const char* e = std::getenv("CURCUMA_GPU_STEP_SHORT"); return e && *e ? std::atoi(e) : 7; }(); return m; }
    bool ps_gv_valid = false;    ///< dPsG holds the virtual Rayleigh quotients of this SCF
    /// Claude Generated (Dec 2026): dOccCg holds G_vv = C_v^T F C_v of the first step of this SCF; the FP64 step takes it instead of F C_v.
    bool ps_gvv_valid = false;
    float ps_orth_rest = 0.0f;   ///< bound of |C_o^T S C_o - 1| left by steps that only normalised the columns (see normaliseOccF)
    int normaliseOccF(int n, int no, const float* theta, float* C, float* t, float max_theta);
    /// Claude Generated (Dec 2026): HOMO and LUMO as eigenvalues. Carried orbitals mix among themselves, their Rayleigh quotients are no
    /// orbital energies (gap of 1410 atoms 9.2 instead of 7.0 eV after 15 geometries).
    CudaBuffer<float> dEdge;
    template <typename Apply> bool edgeEigenvalue(int m, const double* g, bool highest, int blocks, Apply apply, double& value);
    bool ps_orth_valid = false;  ///< C_o was orthonormalised with the overlap matrix in this SCF
    double ps_orth_dq = 0.0;     ///< max|dq| of the step that did it last
    /// P += D S^T + S D^T with D = C_o - C_base, S = C_o + C_base in FP32; C_base (FP64) belongs to the stored FP64 density.
    CudaBuffer<double> dDensBase;
    CudaBuffer<float> dOccCg;    ///< G_vv and a work vector of solveAngles
    bool solveAngles(int no, int nv, const float* Goo, float* theta, float* r, float* p, float* A);
    int dens_base_ncol = 0;      ///< columns of dDensBase, 0 = none
    bool dens_base_split = false;   ///< the stored density comes from densitySplit (FP32 products, small rounding left)
    int densityDelta(int n, int ncol);
    int densitySplit(int n, int ncol);
    /// CURCUMA_GPU_DENSITY_SPLIT=0: FP64 product instead of densitySplit.
    static bool densitySplitWanted() { static const bool on = [] { const char* e = std::getenv("CURCUMA_GPU_DENSITY_SPLIT"); return !(e && *e == '0'); }(); return on; }
    bool densityKeepBase(int n, int ncol);
    bool pseudoOccupied(int ncol) const { return !c_exact_eigenvectors && loop_nao == resident_n && !loop_open && ncol == loop_nocc_pairs; }
    CudaBuffer<double> dPsB64;
    // fractionalStep(): the first fr_m columns of dCprev64 are its orbitals, the first fr_core of them doubly occupied, the others active
    bool fr_ready = false;
    bool fr_early = false;                     // the running series of steps began above max|dq| = 0.05
    int  fr_core = 0, fr_m = 0, fr_full = 0;   // fr_full: leading orbitals with two electrons in the last step
    std::vector<double> fr_ev;                 // energies of the virtual orbitals, from the last eigensolve
    CudaBuffer<double> dFrU;
    CudaBuffer<float>  dFrUf, dFrTc;
    bool fr_overlap64 = false;                 // S C_o in dPsGov64 comes from an FP64 product, not from FP32 ones only
    int  fractionalStep(int n, bool fp32);
    bool overlapF(int n, float* Sf);
    float fr_rest = 0.0f;                      // sum of the squared largest angles: size of C_v^T S C_o left by the rotations
    /// Claude Generated (Dec 2026): F C_o of the last FP64 step for the energy-weighted density of the gradient. It is in dPsT64,
    /// after releasePseudoDiag in dFcT, and belongs to the potentials v stored in dFcV. The gradient uses the potentials of the
    /// converged charges; F is linear in them, so XtbGpuContext::fockTimesC adds F(v_new - v) C_o with an FP32 product.
    bool fc_valid = false;
    CudaBuffer<double> dFcT, dFcV;
    /// Claude Generated (Dec 2026): the FP32 orbitals of the converged SCF, kept for the next geometry. carryOrbitals makes them
    /// orthonormal for the new overlap matrix; the first step of the next SCF is then a rotation instead of a full solve.
    CudaBuffer<float> dCarry;
    int carry_n = 0, carry_no = 0;
    int carry_max = 0;        ///< geometries in a row without a full solve, 0 = off
    int carry_age = 0;        ///< geometries since the last full solve
    int carry_steps_ref = 0;  ///< SCF steps of the geometry with the last full solve
    int carry_rotations = 0;  ///< rotations in the running step, 0 = the usual single one
    int scf_steps = 0;        ///< steps of the running SCF
    bool carryOrbitals(int n);
    static bool fragWanted(int n)   ///< CURCUMA_GPU_FRAG_START: smallest number of basis functions for it (default 2000), 0 = off
    {
#ifndef USE_SYCL   // the start from the single molecules is not ported to CUDA
        (void)n; return false;
#endif
        static const int from = [] { const char* e = std::getenv("CURCUMA_GPU_FRAG_START"); return e && *e ? std::atoi(e) : 2000; }();
        return from > 0 && n >= from;
    }
    bool blockOrbitals(int n, int m, const CudaBuffer<int>& idx, const float* S, CudaBuffer<float>& C, double* e);
    bool frag_failed = false;       ///< no start from molecules for this system
    bool fragmentOrbitals(int n);   ///< orbitals of the single molecules to dCarry
    bool pieceOrbitals(int n, const std::vector<int>& z, const std::vector<double>& n0, const std::vector<int>& ao2at,
                       const std::vector<std::vector<int>>& bonds, std::string& why);   ///< the same for large molecules cut into pieces
    /// CURCUMA_GPU_PIECES=0: molecules above 400 functions are not cut (default 1)
    static bool piecesWanted() { static const bool w = [] { const char* e = std::getenv("CURCUMA_GPU_PIECES"); return !e || !*e || std::atoi(e) != 0; }(); return w; }
    int  frag_state = 0;            ///< 1 = the running step started from them, 2 = and the empty orbitals are diagonal
    int  canonicalVirtuals(int n, int no, float* Cv, float* Gov, float* Gvv, float* work, double* gv);
    /// Claude Generated (Dec 2026): dL still holds the full symmetric S of this geometry. With carried orbitals no SCF step needs the
    /// Cholesky factor (gramWithS instead of L^T C); ensureFactor computes it when a full solve or an FP64 step asks for it.
    bool l_pending = false;
#if XTB_CARD_STEPS
    /// Claude Generated (Dec 2026): large molecule for the memory of this card (the FP64 step needs about 100 bytes per n^2). Then buffers are
    /// released as soon as they are idle, and dL is dropped (l_dropped, l_pending): the steps use S from the pair list, ensureFactor builds
    /// the factor again if a full solve asks for it. CURCUMA_GPU_TIGHT_MEMORY=1/0: always/never.
    bool tightMemory(int n) const
    {
#ifndef USE_SYCL   // CUDA: buffers and the factor are kept, as before
        (void)n; return false;
#endif
        static const int wanted = [] { const char* e = std::getenv("CURCUMA_GPU_TIGHT_MEMORY"); return e && *e ? std::atoi(e) : -1; }();
        if (wanted >= 0) return wanted > 0;
        static const double total = [] { size_t f = 0, t = 0; return cudaMemGetInfo(&f, &t) == cudaSuccess ? static_cast<double>(t) : 0.0; }();
        return total > 0.0 && 100.0 * n * n > 0.5 * total;
    }
    bool l_dropped = false;
    void dropFactor(int n)
    {
        if (!sparse || !tightMemory(n) || loop_open || dist || !in_resident_step || sp_nnz <= 0 || dSpS.n < sp_nnz) return;
        dL.free();
        l_pending = l_dropped = true;
    }
    bool factorOrOverlapF(int n, float* out);   ///< FP32 copy of dL: the factor, with l_pending S
#endif
    bool deferFactor(int nao)
    {
        static const bool on = [] { const char* e = std::getenv("CURCUMA_GPU_LAZY_CHOL"); return !(e && *e == '0'); }();
        if (splitWanted()) return true;
        const bool molecules = !dCarry.ptr && fragWanted(nao) && !frag_failed;
        return on && !distReady(nao, false) && (molecules || (dCarry.ptr && carry_n == nao && carry_age < carry_max && (carry_age == 0 || scf_steps <= carry_steps_ref + 4)))
            && !dens_compl && !std::getenv("CURCUMA_GPU_FAIL_LPROBE");
    }
    bool gramWithS(int n, int nc, const float* Sf, const float* C, float* T, float* M);
    /// Start of an SCF: CURCUMA_GPU_CARRY = geometries without a full solve (default 200, 0 = off; the true gap is tested in every geometry). An SCF that took clearly more
    /// steps than the one with the last full solve forces a full solve for the next geometry.
    void beginCarry()
    {
        static const int cm = [] { const char* e = std::getenv("CURCUMA_GPU_CARRY"); return e && *e ? std::atoi(e) : 200; }();
        carry_max = cm;
        if (carry_age == 0) carry_steps_ref = scf_steps;
        else if (scf_steps > carry_steps_ref + 4) carry_age = carry_max;
        scf_steps = 0;
        ps_gv_valid = ps_orth_valid = ps_gvv_valid = false;
        ps_orth_rest = 0.0f;
        dens_base_ncol = 0;
    }
    bool storePotentials(int n);
    /// Claude Generated (Dec 2026): Cw = C (2 G) for an occupied block G close to diagonal: diagonal in FP64, the rest in FP32.
    bool scaleByGoo(const double* C, const double* G, double* Cw, int n, int no);
    bool pseudo_occ64 = true;        ///< setPseudoOccupiedOnly
    /// Claude Generated (Dec 2026), spin polarisation: what belongs to the orbitals of one spin. swapSpin(s) exchanges it with the members of the same
    /// names; between two swaps the SCF step of a molecule without polarisation (Fock matrix, rotation step or eigensolve, density) runs on it.
    struct SpinChannel {
        CudaBuffer<double> dC, dEps, dOcc, dP, dSpP, dCprev64, dPsGov64, dPsG, dDensBase;
        CudaBuffer<float>  dCprev32, dPsGov, dOccCg, dEdge;
        std::vector<double> fr_ev;
        int    last_ncol = 0, dens_base_ncol = 0, fr_core = 0, fr_m = 0, fr_full = 0, c_cols_valid = 0, pseudo_consecutive = 0, pseudo_consecutive64 = 0;
        float  ps_orth_rest = 0.0f, fr_rest = 0.0f, pseudo_last_max_theta = 0.0f;
        bool   p_dense_valid = false, cprev_valid = false, cprev64_valid = false, cprev64_occ_only = false, c_exact_eigenvectors = true;
        bool   ps_gv_valid = false, ps_gvv_valid = false, ps_orth_valid = false, dens_base_split = false, fr_ready = false, fr_overlap64 = false;
        bool   fr_early = false;
        double ps_orth_dq = 0.0;
        // not exchanged
        double electrons = 0.0, band = 0.0;
        bool   gap = false;              // the last eigensolve left a gap: steps for doubly occupied orbitals, else for fractional occupations
        std::vector<double> v, pop, dp, qp;
    } spin[2];
    bool   spin_channels = false, spin_combined = false;
    double spin_last_dq = 1.0e30;
    void swapSpin(int s)
    {
        SpinChannel& c = spin[s];
        std::swap(dC, c.dC); std::swap(dEps, c.dEps); std::swap(dOcc, c.dOcc); std::swap(dP, c.dP); std::swap(dSpP, c.dSpP);
        std::swap(dCprev64, c.dCprev64); std::swap(dPsGov64, c.dPsGov64); std::swap(dPsG, c.dPsG); std::swap(dDensBase, c.dDensBase);
        std::swap(dCprev32, c.dCprev32); std::swap(dPsGov, c.dPsGov); std::swap(dOccCg, c.dOccCg); std::swap(dEdge, c.dEdge);
        std::swap(fr_ev, c.fr_ev);
        std::swap(last_ncol, c.last_ncol); std::swap(dens_base_ncol, c.dens_base_ncol); std::swap(fr_core, c.fr_core); std::swap(fr_m, c.fr_m);
        std::swap(fr_full, c.fr_full); std::swap(c_cols_valid, c.c_cols_valid);
        std::swap(pseudo_consecutive, c.pseudo_consecutive); std::swap(pseudo_consecutive64, c.pseudo_consecutive64);
        std::swap(ps_orth_rest, c.ps_orth_rest); std::swap(fr_rest, c.fr_rest); std::swap(pseudo_last_max_theta, c.pseudo_last_max_theta);
        std::swap(p_dense_valid, c.p_dense_valid); std::swap(cprev_valid, c.cprev_valid); std::swap(cprev64_valid, c.cprev64_valid);
        std::swap(cprev64_occ_only, c.cprev64_occ_only); std::swap(c_exact_eigenvectors, c.c_exact_eigenvectors);
        std::swap(ps_gv_valid, c.ps_gv_valid); std::swap(ps_gvv_valid, c.ps_gvv_valid); std::swap(ps_orth_valid, c.ps_orth_valid); std::swap(ps_orth_dq, c.ps_orth_dq); std::swap(fr_early, c.fr_early);
        std::swap(dens_base_split, c.dens_base_split); std::swap(fr_ready, c.fr_ready); std::swap(fr_overlap64, c.fr_overlap64);
    }
    /// The loop variables an SCF step of spin s reads
    void spinLoop(int s, int n)
    {
        loop_nao = n;
        loop_nelec = 2.0 * spin[s].electrons;
        loop_nalpha = loop_nbeta = spin[s].electrons;
        loop_nocc_pairs = static_cast<int>(std::lround(spin[s].electrons));
        loop_open = !spin[s].gap;
        last_dq = spin_last_dq;
    }
    bool cprev64_occ_only = false;   ///< dCprev64 holds the occupied columns only
#endif
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): FP64 eigenpairs of F C = S C eps by iterative refinement of an
    // FP32 solve (Ogita-Aishima, clusters by small exact solves) with FP64 GEMMs, cuBLAS fixed-point emulation.
    // Taken only when eig_refine is set (GpuScfBackend::setEigenRefinement, periodic SCF); returns 1 when dC/dEps hold
    // the accepted eigenpairs, 0 when not taken or not accepted (dC still holds F, the full FP64 solve follows).
    bool eig_refine = false;
    int  eig_strategy = 0;   // 0 fp64_direct, 1 fp32_refine, 2 emulated (selectEigenStrategy)
    long eig_refine_taken = 0, eig_refine_rejected = 0;
    CudaBuffer<double> dRfX, dRfY, dRfT, dRfM, dRfG, dRfLam, dRfMax, dRfZ, dRfBlkT, dRfBlkM;
    CudaBuffer<float>  dRfXf, dRfLf, dRfEpsf, dRfWorkf;
    CudaBuffer<int>    dRfColB0, dRfColK, dRfColZoff, dRfCid, dRfBlkSrc;
    int  rf_lwork_f32 = 0;
    int  refineEigenFP64(int n);
    template <typename R>
    int pseudoRotateOrthonormalise(int n, int no, const R* F, const R* L, R* C, R* Tb, R* Gov, R* M,
                                   CudaBuffer<R>& work, double* g, const char* tag);

    void releaseEigenWorkspaces()
    {
        releasePseudoDiag();
        dWork.free(); lwork = 0;
        dCf.free(); dLf.free(); dWorkf.free(); lwork_f32 = 0;
        dProbeA.free(); dProbeV.free(); dProbeY.free(); dProbeT.free(); dProbeU.free();
        dProbeAd.free(); dProbeVd.free(); dProbeYd.free(); dProbeTd.free(); dProbeSd.free();
        releaseRemoteBackup();
        if (dist) { dist->releaseBuffers(); cudaSetDevice(device); }
    }

    /**
     * @brief Check that a distributed FP32 solve returned eigenpairs of the matrix it was given.
     *
     * A random vector v is pushed through the matrix twice: y = A v from a copy of the input
     * (symv, lower triangle) and y2 = Q (eps .* (Q^T v)) from what the solver returned. They must
     * agree. Three matrix-vector products plus one n x n copy, done ONCE per run: cusolverMg's
     * FP32 eigenvectors were wrong here (4x A4500, CUDA 13.3, n = 15444 - the SCF diverged from
     * the first iteration while the eigenvalue SUM still matched, so a trace check does not catch
     * it), but that is one library version on one machine, so it is measured rather than assumed.
     * @return true when the verdict was reached (dist_fp32_state set), false when it could not run
     */
    bool verifyDistributedFp32(int n, const float* Q, const float* eps_dev, const float* L = nullptr)
    {
        if (dProbeA.n < n || dProbeV.n < n) return false;
        const float one = 1.0f, zero = 0.0f, minus = -1.0f;
        const int b = 256;
        if (cublasSsymv(cublas, CUBLAS_FILL_MODE_LOWER, n, &one, dProbeA.ptr, n, dProbeV.ptr, 1,
                        &zero, dProbeY.ptr, 1) != CUBLAS_STATUS_SUCCESS)                 // y = A v
            return false;
        if (L) {
            // Claude Generated (Sep 29, 2026): the solver returned C = L^-T Q, not Q. With
            // Q = L^T C the same identity reads  A v = L^T C (eps .* (C^T (L v))), i.e. two extra
            // triangular matrix-vector products; the residual and its reference are unchanged.
            try { dProbeU.ensure(n); } catch (...) { return false; }
            if (cudaMemcpyAsync(dProbeU.ptr, dProbeV.ptr, sizeof(float) * n, cudaMemcpyDeviceToDevice,
                                stream) != cudaSuccess
                || cublasStrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, L, n,
                               dProbeU.ptr, 1) != CUBLAS_STATUS_SUCCESS                  // u = L v
                || cublasSgemv(cublas, CUBLAS_OP_T, n, n, &one, Q, n, dProbeU.ptr, 1, &zero,
                               dProbeT.ptr, 1) != CUBLAS_STATUS_SUCCESS)                 // t = C^T u
                return false;
            k_scale_by<<<(n + b - 1) / b, b, 0, stream>>>(dProbeT.ptr, eps_dev, n);      // t *= eps
            if (cudaGetLastError() != cudaSuccess
                || cublasSgemv(cublas, CUBLAS_OP_N, n, n, &one, Q, n, dProbeT.ptr, 1, &zero,
                               dProbeU.ptr, 1) != CUBLAS_STATUS_SUCCESS                  // u = C t
                || cublasStrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, L, n,
                               dProbeU.ptr, 1) != CUBLAS_STATUS_SUCCESS                  // u = L^T u
                || cublasSscal(cublas, n, &minus, dProbeY.ptr, 1) != CUBLAS_STATUS_SUCCESS
                || cublasSaxpy(cublas, n, &one, dProbeU.ptr, 1, dProbeY.ptr, 1)
                       != CUBLAS_STATUS_SUCCESS)                                         // y := u - y
                return false;
        } else {
            if (cublasSgemv(cublas, CUBLAS_OP_T, n, n, &one, Q, n, dProbeV.ptr, 1, &zero,
                            dProbeT.ptr, 1) != CUBLAS_STATUS_SUCCESS)                    // t = Q^T v
                return false;
            k_scale_by<<<(n + b - 1) / b, b, 0, stream>>>(dProbeT.ptr, eps_dev, n);      // t *= eps
            if (cudaGetLastError() != cudaSuccess) return false;
            if (cublasSgemv(cublas, CUBLAS_OP_N, n, n, &one, Q, n, dProbeT.ptr, 1, &minus,
                            dProbeY.ptr, 1) != CUBLAS_STATUS_SUCCESS)                    // y := Q t - y
                return false;
        }
        float res = 0.0f, ref = 0.0f;
        if (cublasSnrm2(cublas, n, dProbeY.ptr, 1, &res) != CUBLAS_STATUS_SUCCESS
            || cublasSnrm2(cublas, n, dProbeT.ptr, 1, &ref) != CUBLAS_STATUS_SUCCESS
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return false;
        const double rel = (ref > 0.0f) ? static_cast<double>(res) / static_cast<double>(ref) : 1.0;
        // A = Q L Q^T alone is NOT enough: it is invariant under a consistent permutation of the
        // eigenpairs, while the SCF fills the LEADING columns and therefore needs the eigenvalues
        // ascending. Measured here (polymer, nao 3222, cusolverMg FP32): the residual check passed
        // at 1e-6 while the SCF diverged, which is exactly what a permuted spectrum looks like.
        std::vector<float> eps_host(n);
        if (cudaMemcpy(eps_host.data(), eps_dev, sizeof(float) * n, cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        // Only count inversions that MATTER: in FP32 two nearly degenerate orbitals can come back
        // swapped by ~1e-7 Eh, which changes nothing for the occupation, while a genuinely permuted
        // spectrum shows up as large steps in the wrong direction. Measured: cuSOLVERMp at
        // nao = 15444 returns exactly one such harmless swap, and rejecting it cost 36 s.
        const double span = std::fabs(static_cast<double>(eps_host[n - 1]) - static_cast<double>(eps_host[0]));
        const double ord_tol = std::max(1.0e-6, 1.0e-6 * span);
        int inversions = 0;
        for (int i = 1; i < n; ++i)
            if (static_cast<double>(eps_host[i - 1]) - static_cast<double>(eps_host[i]) > ord_tol)
                ++inversions;
        // FP32 over n ~ 1e4 accumulations lands well below 1e-3 when the solve is correct; the
        // observed failure was O(1), so the threshold does not need to be tight.
        if (std::getenv("CURCUMA_GPU_EIG_VERIFY_ALWAYS"))
            std::fprintf(stderr, "[eig verify] solve %d: relative residual %.3e, %d inversions\n",
                         dist_solves, rel, inversions);
        dist_fp32_state = (rel < 1.0e-3 && inversions == 0) ? 1 : -1;
        if (dist_fp32_state < 0)
            dist_status = std::string(dist->name()) + ": its FP32 eigenpairs failed verification "
                "here (relative residual " + std::to_string(rel) + ", " + std::to_string(inversions)
                + " eigenvalues out of ascending order); FP32 iterations stay on device "
                + std::to_string(device) + " and only FP64 is distributed";
        else
            dist_status = std::string(dist->name()) + ": FP32 eigenpairs verified (relative "
                "residual " + std::to_string(rel) + ", spectrum ascending)";
        return true;
    }

    /**
     * @brief FP64 twin of verifyDistributedFp32, for both the plain and the generalized solve.
     *
     * plain:       A v  ==  C (eps .* (C^T v))
     * generalized: F v  ==  S C (eps .* (C^T (S v)))  with S = L L^T applied by two trmv calls,
     *              which is the identity F = S C diag(eps) C^T S for  F C = S C diag(eps),
     *              C^T S C = I.
     * dProbeAd holds the copy of A (plain) or F (generalized) taken before the solve.
     */
    bool verifyDistributedFp64(int n, const double* C, const double* eps_dev, bool generalized,
                               bool y_ready = false)
    {
        if ((!y_ready && dProbeAd.n < n) || dProbeVd.n < n || dProbeYd.n < n) return false;
        const double one = 1.0, zero = 0.0, minus = -1.0;
        const int b = 256;
        // y = M v   (M = A or F, symmetric, lower triangle); y_ready: computed before the solve
        if (!y_ready
            && cublasDsymv(cublas, CUBLAS_FILL_MODE_LOWER, n, &one, dProbeAd.ptr, n, dProbeVd.ptr, 1,
                           &zero, dProbeYd.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
        // u = v (plain) or u = S v = L (L^T v) (generalized), kept in dProbeTd
        if (cudaMemcpyAsync(dProbeTd.ptr, dProbeVd.ptr, sizeof(double) * n,
                            cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
            return false;
        if (generalized) {
            if (cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n,
                            dL.ptr, n, dProbeTd.ptr, 1) != CUBLAS_STATUS_SUCCESS
                || cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n,
                               dL.ptr, n, dProbeTd.ptr, 1) != CUBLAS_STATUS_SUCCESS)
                return false;
        }
        // t = C^T u ; t *= eps ; w = C t   (w reuses dProbeTd)
        // Scratch for C^T u; kept across calls with the other probe buffers.
        try { dProbeSd.ensure(n); } catch (...) { return false; }
        CudaBuffer<double>& tmp = dProbeSd;
        if (cublasDgemv(cublas, CUBLAS_OP_T, n, n, &one, C, n, dProbeTd.ptr, 1, &zero,
                        tmp.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
        k_scale_byd<<<(n + b - 1) / b, b, 0, stream>>>(tmp.ptr, eps_dev, n);
        if (cudaGetLastError() != cudaSuccess) return false;
        if (cublasDgemv(cublas, CUBLAS_OP_N, n, n, &one, C, n, tmp.ptr, 1, &zero,
                        dProbeTd.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
        if (generalized) {   // y2 = S w
            if (cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n,
                            dL.ptr, n, dProbeTd.ptr, 1) != CUBLAS_STATUS_SUCCESS
                || cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n,
                               dL.ptr, n, dProbeTd.ptr, 1) != CUBLAS_STATUS_SUCCESS)
                return false;
        }
        double res = 0.0, ref = 0.0;
        if (cublasDaxpy(cublas, n, &minus, dProbeYd.ptr, 1, dProbeTd.ptr, 1) != CUBLAS_STATUS_SUCCESS
            || cublasDnrm2(cublas, n, dProbeTd.ptr, 1, &res) != CUBLAS_STATUS_SUCCESS
            || cublasDnrm2(cublas, n, dProbeYd.ptr, 1, &ref) != CUBLAS_STATUS_SUCCESS
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return false;
        std::vector<double> eps_host(n);
        if (cudaMemcpy(eps_host.data(), eps_dev, sizeof(double) * n, cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        // FP64 rounding is ~1e-16, so anything above a tiny tolerance is a real permutation.
        const double span = std::fabs(eps_host[n - 1] - eps_host[0]);
        const double ord_tol = std::max(1.0e-12, 1.0e-12 * span);
        int inversions = 0;
        for (int i = 1; i < n; ++i)
            if (eps_host[i - 1] - eps_host[i] > ord_tol) ++inversions;
        const double rel = (ref > 0.0) ? res / ref : 1.0;
        if (std::getenv("CURCUMA_GPU_EIG_VERIFY_ALWAYS"))
            std::fprintf(stderr, "[eig verify] FP64 solve %d: relative residual %.3e, %d inversions\n",
                         dist_solves, rel, inversions);
        // FP64 has ~1e-16 per operation, so a correct solve lands far below 1e-8 even at n = 15444.
        dist_fp64_state = (rel < 1.0e-8 && inversions == 0) ? 1 : -1;
        if (dist_fp64_state < 0)
            dist_status = std::string(dist->name()) + ": its FP64 eigenpairs failed verification "
                "here (relative residual " + std::to_string(rel) + ", " + std::to_string(inversions)
                + " eigenvalues out of ascending order); the eigensolve stays on device "
                + std::to_string(device);
        return true;
    }

    /// Buffer of `bytes` on the eigensolver device (other than this one) with the most free
    /// memory, kept across calls; false when none has room. Claude Generated (Sep 29, 2026).
    bool ensureRemoteBackup(size_t bytes)
    {
        if (std::getenv("CURCUMA_GPU_EIG_LOCAL_BACKUP")) return false;
        if (dist_backup && dist_backup_bytes >= bytes) return true;
        releaseRemoteBackup();
        int best = -1;
        size_t best_free = 0;
        for (int d : dist_devices) {
            if (d == device) continue;
            size_t fr = 0, tot = 0;
            cudaSetDevice(d);
            if (cudaMemGetInfo(&fr, &tot) == cudaSuccess && fr > best_free) { best_free = fr; best = d; }
        }
        bool ok = false;
        // keep 1 GB head room on the helper for its own solver buffers
        if (best >= 0 && best_free > bytes + (size_t(1) << 30)) {
            cudaSetDevice(best);
            if (cudaMalloc(&dist_backup, bytes) == cudaSuccess) {
                dist_backup_dev = best;
                dist_backup_bytes = bytes;
                ok = true;
            } else {
                cudaGetLastError();
                dist_backup = nullptr;
            }
        }
        cudaSetDevice(device);
        return ok;
    }

    void releaseRemoteBackup()
    {
        if (dist_backup) {
            cudaSetDevice(dist_backup_dev);
            cudaFree(dist_backup);
            cudaSetDevice(device);
        }
        dist_backup = nullptr;
        dist_backup_dev = -1;
        dist_backup_bytes = 0;
    }

    /// Create the multi-GPU solver on first use; false when it is not to be used for this call.
    bool distReady(int n, bool fp32)
    {
        if (dist_devices.size() < 2 || dist_failed || n < dist_min_nao || (fp32 && !dist_fp32))
            return false;
        if (!dist) {
            std::string why;
            dist = DistributedEigensolver::create(dist_backend, dist_devices, dist_block, why);
            cudaSetDevice(device);
            if (!dist) {
                dist_failed = true;
                dist_status = "unavailable: " + why;
                return false;
            }
        }
        // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md G2-8): cusolverMg is FP64-only by
        // design (its FP32 eigenpairs degraded after the first call, see the verification note
        // above). It used to be excluded only by the per-solve check, i.e. not at all with
        // -gpu_eigensolver_verify false. FP32 iterations stay on this device.
        if (fp32 && std::string(dist->name()) == "cusolverMg")
            return false;
        // FP32 correctness is a per-machine question (see dist_fp32_state): the first FP32 solve
        // is verified, and only a failed verification turns FP32 off for the rest of the run.
        // the wrapper reports dist_status; a backend that failed verification is not used again
        if (fp32 && dist_fp32_state < 0) return false;
        if (!fp32 && dist_fp64_state < 0) return false;
        return true;
    }

    /**
     * @brief Cholesky of the overlap in dL (S in the lower triangle) on the eigensolver's devices
     *        (Claude Generated, Sep 29, 2026).
     *
     * Same gates as the FP64 eigensolve (distReady), plus a check of the result: a copy of S is
     * kept, and S v == L (L^T v) is tested with a random v (relative residual < 1e-10; a correct
     * FP64 factorisation lands near 1e-15). On a failed check S is put back and the caller runs
     * the single-GPU potrf. The copy is one n x n buffer during setup, far below the SCF peak.
     * CURCUMA_GPU_DIST_POTRF=0 keeps the factorisation on this device.
     * @return 1 = dL holds L, 0 = not done (dL still holds S), -1 = dL destroyed
     */
    int distCholesky(int n)
    {
        if (!distReady(n, false) || !dist->supportsCholesky()) return 0;
        if (const char* e = std::getenv("CURCUMA_GPU_DIST_POTRF"); e && std::string(e) == "0") return 0;
        const size_t nn = static_cast<size_t>(n) * n;
        CudaBuffer<double> copy, v, y, t;
        try { copy.alloc(static_cast<int>(nn)); v.alloc(n); y.alloc(n); t.alloc(n); }
        catch (...) { return 0; }
        const int b = 256;
        k_probe_filld<<<(n + b - 1) / b, b, 0, stream>>>(v.ptr, n, 0x27D4EB2Fu);
        if (cudaGetLastError() != cudaSuccess
            || cudaMemcpyAsync(copy.ptr, dL.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return 0;
        const bool done = dist->cholesky(n, dL.ptr, device);
        cudaSetDevice(device);
        if (prof) {
            double sc = 0.0, so = 0.0, ga = 0.0;
            dist->lastTimings(sc, so, ga);
            profAdd("  multi-GPU potrf: scatter", sc);
            profAdd("  multi-GPU potrf: factorise", so);
            profAdd("  multi-GPU potrf: gather", ga);
        }
        bool good = false;
        if (done) {
            const double one = 1.0, zero = 0.0, minus = -1.0;
            double res = 0.0, ref = 0.0;
            good = cublasDsymv(cublas, CUBLAS_FILL_MODE_LOWER, n, &one, copy.ptr, n, v.ptr, 1, &zero,
                               y.ptr, 1) == CUBLAS_STATUS_SUCCESS                       // y = S v
                && cudaMemcpyAsync(t.ptr, v.ptr, sizeof(double) * n, cudaMemcpyDeviceToDevice, stream) == cudaSuccess
                && cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, dL.ptr, n,
                               t.ptr, 1) == CUBLAS_STATUS_SUCCESS                         // t = L^T v
                && cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, dL.ptr, n,
                               t.ptr, 1) == CUBLAS_STATUS_SUCCESS                         // t = L t
                && cublasDnrm2(cublas, n, y.ptr, 1, &ref) == CUBLAS_STATUS_SUCCESS
                && cublasDaxpy(cublas, n, &minus, y.ptr, 1, t.ptr, 1) == CUBLAS_STATUS_SUCCESS
                && cublasDnrm2(cublas, n, t.ptr, 1, &res) == CUBLAS_STATUS_SUCCESS
                && cudaStreamSynchronize(stream) == cudaSuccess
                && ref > 0.0 && res / ref < 1.0e-10;
            if (std::getenv("CURCUMA_GPU_EIG_VERIFY_ALWAYS"))
                std::fprintf(stderr, "[chol verify] relative residual %.3e\n", ref > 0.0 ? res / ref : -1.0);
        }
        if (good) {
            ++dist_potrf;
            return 1;
        }
        // Not factorised or failed the check: put S back for the single-GPU potrf.
        if (cudaMemcpyAsync(dL.ptr, copy.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return -1;
        if (dist_potrf_status.empty())
            dist_potrf_status = done ? "multi-GPU Cholesky of S failed its check; factorised on device "
                                           + std::to_string(device)
                                     : "multi-GPU Cholesky of S failed; factorised on device " + std::to_string(device);
        return 0;
    }

    /// Generalized variant (reduction + solve + back-transform on the devices). Same return codes
    /// as distSolve(); 0 also when the backend has no generalized path.
    int distSolveGeneralized(int n, void* A, const void* L, void* eig, bool fp32)
    {
        if (!distReady(n, fp32) || !dist->supportsGeneralized()) return 0;
        if (cudaStreamSynchronize(stream) != cudaSuccess) return 0;
        // Same verification as the plain path, on the generalized residual F c = eps S c with
        // S = L L^T. A backend that passes once is trusted for the rest of the run; one that fails
        // is dropped and the solve returns to this device. CURCUMA_GPU_EIG_VERIFY_ALWAYS=1 checks
        // every call - which is how the cusolverMg reuse defect was found (first call exact, second
        // call wrong).
        bool verify64 = !fp32 && dist_verify && dist_fp64_state >= 0;
        // Claude Generated (Sep 29, 2026): the verification needs y = F v and, only to redo a
        // rejected solve, a copy of F. y is now taken before the solve (F is still intact), and
        // the copy lives on one of the helper devices when it fits there: it was the largest
        // single buffer on this device during the FP64 solve (1.9 GB at n = 15444; with 2 GPUs the
        // device peaked 2.3 GB above the single-GPU run). On a helper-device failure the copy
        // stays here as before.
        bool backup_remote = false;
        if (verify64) {
            try {
                dProbeVd.ensure(n); dProbeYd.ensure(n); dProbeTd.ensure(n);
            } catch (...) {
                dProbeVd.free(); dProbeYd.free(); dProbeTd.free();
                verify64 = false;
            }
        }
        if (verify64) {
            const size_t bytes = sizeof(double) * static_cast<size_t>(n) * n;
            backup_remote = ensureRemoteBackup(bytes)
                && cudaMemcpyPeer(dist_backup, dist_backup_dev, A, device, bytes) == cudaSuccess;
            cudaSetDevice(device);
            if (!backup_remote) {
                try {
                    dProbeAd.ensure(static_cast<int>(static_cast<size_t>(n) * n));
                } catch (...) {
                    dProbeAd.free(); dProbeVd.free(); dProbeYd.free(); dProbeTd.free();
                    dist_fp64_state = -1;
                    dist_status = std::string(dist->name()) + ": FP64 verification needs one more n x n "
                        "buffer than fits on device " + std::to_string(device)
                        + "; the eigensolve stays on that device";
                    return 0;
                }
            }
            const double one = 1.0, zero = 0.0;
            const int b = 256;
            k_probe_filld<<<(n + b - 1) / b, b, 0, stream>>>(dProbeVd.ptr, n, 0x85EBCA6Bu);
            if (cudaGetLastError() != cudaSuccess
                || cublasDsymv(cublas, CUBLAS_FILL_MODE_LOWER, n, &one, static_cast<const double*>(A), n,
                               dProbeVd.ptr, 1, &zero, dProbeYd.ptr, 1) != CUBLAS_STATUS_SUCCESS   // y = F v
                || (!backup_remote
                    && cudaMemcpyAsync(dProbeAd.ptr, A, bytes, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
                || cudaStreamSynchronize(stream) != cudaSuccess)
                verify64 = false;
        }
        const bool solved = dist->solveGeneralized(n, A, L, l_generation, eig, fp32, device);
        cudaSetDevice(device);
        if (prof) {
            double sc = 0.0, so = 0.0, ga = 0.0, re = 0.0, ba = 0.0;
            dist->lastTimings(sc, so, ga);
            dist->lastGeneralizedTimings(re, ba);
            const std::string p = fp32 ? "  multi-GPU FP32: " : "  multi-GPU FP64: ";
            profAdd((p + "scatter F (+L)").c_str(), sc);
            profAdd((p + "sygst").c_str(), re);
            profAdd((p + "syevd").c_str(), so - re - ba);
            profAdd((p + "trsm back-transform").c_str(), ba);
            profAdd((p + "gather C").c_str(), ga);
        }
        if (solved) {
            ++dist_solves;
            bool rejected = false;
            if (verify64 && verifyDistributedFp64(n, static_cast<const double*>(A),
                                                  static_cast<const double*>(eig), true, true)
                && dist_fp64_state < 0) {
                const size_t bytes = sizeof(double) * static_cast<size_t>(n) * n;
                rejected = backup_remote
                    ? cudaMemcpyPeer(A, device, dist_backup, dist_backup_dev, bytes) == cudaSuccess
                    : (cudaMemcpyAsync(A, dProbeAd.ptr, bytes, cudaMemcpyDeviceToDevice, stream) == cudaSuccess
                       && cudaStreamSynchronize(stream) == cudaSuccess);
                cudaSetDevice(device);
                --dist_solves;
            }
            if (rejected) return 0;
            if (dist_fp64_state < 0) return -1;
            return 1;
        }
        dist_failed = true;
        dist_status = std::string(dist->name()) + " generalized solve failed (n = " + std::to_string(n)
            + (fp32 ? ", FP32" : ", FP64") + "); single-GPU solver from here on";
        return dist->inputIntact() ? 0 : -1;
    }

    int    sparse_mode = 1;          // 0 = always dense, 1 = auto, 2 = always sparse
    bool   sparse = false;           // storage used for the current geometry
    double sparse_eps = 1.0e-20;     // integrals below this are dropped
    int    sp_nnz = 0;
    double sp_fraction = 1.0;        // nnz / nao^2
    double sp_rmax = 0.0;            // largest element-pair cutoff (Bohr)
    CudaBuffer<int>    dSpRow, dSpCol, dSpColPtr, dSpPerm;
    CudaBuffer<int>    dSpUp;        ///< entries with row <= col (Oct 2026: k_density_sp_sym computes these, mirrors via dSpPerm)
    int                sp_nup = 0;
    // Claude Generated (Dec 2026): tiles of the pattern for k_density_sp_tiles (opt-in CURCUMA_GPU_DENSITY_TILES), made on
    // first use and after every new pattern: corner of each tile, its stored entries (index and place in the tile).
    CudaBuffer<int>    dTileR0, dTileFirst, dTileCount, dTileC0, dTileOff, dTileEnt;
    CudaBuffer<unsigned char> dTileLoc;
    int                ntiles = 0, ntile_blocks = 0;
    bool               tiles_ready = false;
    bool patternDensityTiles(int n, int ncol, double* Psp);
    // Claude Generated (Sep 29, 2026): atom-pair screen for the dense S/H0 build in screened
    // mode. Element kind per atom and the squared element-pair cutoff (the same table the pair
    // pattern is built from, slightly widened), so k_overlap_h0 skips the atom pairs whose
    // integrals the SCF never stores. screen_nk == 0: no screen (dense mode, or disabled).
    CudaBuffer<int>    dAtKind;
    CudaBuffer<double> dScreenCut2;
    int                screen_nk = 0;
    CudaBuffer<double> dSpS, dSpH0, dSpDp, dSpQp, dSpTmp;
    // Density: the resident screened loop keeps P only on the pattern (dSpP) and rebuilds the
    // dense dP on demand (gradient, host download). p_dense_valid says which one is current.
    CudaBuffer<double> dSpP;
    bool               p_dense_valid = true;
    int                last_ncol = 0;
    // Point 2 (Claude Generated, Sep 2026): the device gradient's H0-Pulay and CN-onsite
    // kernels read P and W ONLY at stored screened pairs (verified exhaustively - see
    // computeGradient) and at the AO diagonal (always in-pattern by construction, see
    // buildScreenedPairs). dSpW is the pattern-only twin of dSpP for the energy-weighted
    // density W (built by the *_spP gradient kernels below via k_density_sp_sym, weight 2*eps
    // instead of occ); dSpDiagIdx[mu] is the pair-storage index e of the (mu,mu) entry,
    // computed once in buildScreenedPairs (same loop that builds dSpRow/dSpCol, no extra
    // scan). Neither is needed when the geometry is small enough to stay dense.
    CudaBuffer<double> dSpW;
    CudaBuffer<int>    dSpDiagIdx;
    std::vector<int>   h_sp_row, h_sp_col;       // host copy (dense downloads)
    // Per-atom screening data captured in beginBasis (geometry independent).
    std::vector<int>    h_z, h_at_ao0, h_at_nao;
    /// Claude Generated (Dec 2026): shell pairs (A < B) of the pattern for k_grad_h0_shellpair, grouped by (l_a, l_b) and by the
    /// number of primitives, so that neighbouring work items do the same work.
    CudaBuffer<int>  dShPair;
    int              shpair_off[10] = {0};             ///< first pair of class 3 l_a + l_b
    /// Claude Generated (Dec 2026): geometry and settings of the pair list (buildScreenedPairs), which is kept for several geometries.
    std::vector<double> pat_xyz;
    int              pat_mode = 0;
    double           pat_eps = 0.0;
    bool             pat_sparse = false, pat_ready = false;
    int              shpair_kind = -1;                 ///< indices of the pairs: 1 pattern, 0 dense matrix, -1 no list
    std::vector<int> h_sh_ang, h_sh_iao, h_sh_nprim, h_at_sh0;
    void buildShellPairs(const std::vector<std::vector<int>>& nb, const std::vector<std::vector<int>>& nb_off,
                         const std::vector<int>& colptr, const double* xyz_bohr);   ///< empty nb_off: dense matrix
    /// Claude Generated (Dec 2026): the same for a cell, all atom pairs whose minimum image is near enough; kept while the atoms and the cell
    /// move by less than the skin (shellPairsCell).
    CudaBuffer<int>  dShPairCell;
    int              shcell_off[10] = {0};
    std::vector<double> shcell_xyz;
    double           shcell_L[3] = {0.0, 0.0, 0.0};
    bool shellPairsCell(const double* xyz_bohr, const double* L);
    std::vector<double> h_at_amin, h_at_cmax;
    bool                h_ao_contiguous = false;

    /// Free every nao²- and nat²-sized buffer. Called when a basis cannot be set up, so a
    /// refused or half-allocated basis does not keep gigabytes of device memory pinned for the
    /// rest of the process (the CPU fallback then runs with a clean device).
    void releaseLarge()
    {
        pat_ready = false;
#ifdef USE_SYCL
        l_dropped = false;
#endif
        for (CudaBuffer<double>* b : { &dH0, &dS, &dL, &dC, &dP, &dCw, &dCs, &dCa, &dPm, &dWork, &dDpInt, &dQpInt,
                                       &dSdR, &dPotrfWork, &dW, &dGamma, &dMpAmatSD, &dMpAmatDD,
                                       &dMpAmatSQ, &dSolvB, &dEeqM, &dEeqWork })
            b->free();
        for (CudaBuffer<float>* b : { &dCf, &dLf, &dWorkf })
            b->free();
        for (CudaBuffer<double>* b : { &dSpS, &dSpH0, &dSpDp, &dSpQp, &dSpTmp, &dSpP, &dSpW })
            b->free();
        releaseDensityHelpers();
#ifdef USE_SYCL
        releaseSecond();
        splitRelease();
#endif
        mp_otf = false;
        p_dense_valid = true;
        for (CudaBuffer<int>* b : { &dSpRow, &dSpCol, &dSpColPtr, &dSpPerm, &dSpDiagIdx, &dSpUp })
            b->free();
        h_sp_row.clear(); h_sp_row.shrink_to_fit();
        h_sp_col.clear(); h_sp_col.shrink_to_fit();
        sparse = false;
        sp_nnz = 0;
        lwork = 0;
        lwork_f32 = 0;
        potrf_lwork = 0;
        resident_n = 0;
        basis_nao = 0;
    }
};

// Claude Generated (Nov 23, 2026): exact token of CURCUMA_PBC_GPU_HOST (comma/space/colon/semicolon separated, "all"
// matches every token); the host side uses the same rule (pbcGpuStageOnHost in xtb_periodic.cpp).
static bool pbcHostTokenSet(const char* token);
/// The translations T for which some place of the pair, |d_k| <= L_k / 2, has |d - T| within the cutoff, in the same order. d + T asks the same.
/// Claude Generated (Dec 2026).
static std::vector<double> pbcReachable(const double* trans, int& n, const double* L, double cut2)
{
    std::vector<double> kept;
    for (int t = 0; t < n; ++t) {
        double gap2 = 0.0;
        for (int k = 0; k < 3; ++k) { const double g = std::max(0.0, std::fabs(trans[3 * t + k]) - 0.5000001 * L[k]); gap2 += g * g; }
        if (gap2 <= cut2) kept.insert(kept.end(), trans + 3 * t, trans + 3 * t + 3);
    }
    n = static_cast<int>(kept.size() / 3);
    return kept;
}
/// The translations of the direct Ewald sum up to r_cut, T = 0 first; only that one up to half the shortest edge.
static std::vector<double> pbcTranslations(const double* L, double r_cut)
{
    int m[3];
    for (int k = 0; k < 3; ++k) m[k] = static_cast<int>(std::floor(r_cut / L[k] + 0.5000001));
    std::vector<double> t(3, 0.0);
    if (r_cut <= 0.5000001 * std::min(L[0], std::min(L[1], L[2]))) return t;
    for (int a = -m[0]; a <= m[0]; ++a)
        for (int b = -m[1]; b <= m[1]; ++b)
            for (int c = -m[2]; c <= m[2]; ++c)
                if (a || b || c) t.insert(t.end(), { a * L[0], b * L[1], c * L[2] });
    int n = static_cast<int>(t.size() / 3);
    return pbcReachable(t.data(), n, L, r_cut * r_cut);
}
/// Half of the k vectors with twice the factor: k and -k contribute the same
static int pbcHalfSpace(int nk, const double* k, const double* factor, std::vector<double>& kh, std::vector<double>& fh)
{
    for (int t = 0; t < nk; ++t) {
        const double* v = k + 3 * t;
        const double lead = v[0] != 0.0 ? v[0] : v[1] != 0.0 ? v[1] : v[2];
        if (factor[t] == 0.0 || !(lead > 0.0)) continue;
        kh.insert(kh.end(), v, v + 3);
        fh.push_back(2.0 * factor[t]);
    }
    return static_cast<int>(fh.size());
}

static bool pbcHostTokenSet(const char* token)
{
    const char* e = std::getenv("CURCUMA_PBC_GPU_HOST");
    if (!e || !*e) return false;
    const std::string v(e), t(token);
    size_t pos = 0;
    while (pos <= v.size()) {
        const size_t end = v.find_first_of(", :;", pos);
        const std::string item = v.substr(pos, end == std::string::npos ? std::string::npos : end - pos);
        if (item == "all" || item == t) return true;
        if (end == std::string::npos) break;
        pos = end + 1;
    }
    return false;
}

// ---- Stage 3 element parameter tables in __constant__ memory --------------
// Only the D3 covalent radii (au) are needed for the CN kernel; more tables
// (hubbard, shell_hubbard, pauling_en, …) join here in 3b/3c/3d. The 86-element
// arrays are far under the 64 KB constant limit. Seeded once via ensureStage3Constants.
namespace {
__constant__ double c_covrad_d3[86];   // covalent_rad_d3_au(z), index z-1
__constant__ double c_pauling[86];     // pauling_en[z-1]
__constant__ double c_atomic_rad[86];  // atomic_rad_au(z), index z-1

// Claude Generated (Sep 2026, multi-GPU): __constant__ memory belongs to ONE device, so the
// tables must be uploaded once PER DEVICE, not once per process. The old `static bool`
// left every device but the first with uninitialised tables (wrong CN/EEQ, no error)
// and was a data race when several workers built contexts at the same time.
void ensureStage3Constants()
{
    static std::mutex mtx;
    static std::set<int> loaded_devices;
    int dev = 0;
    if (cudaGetDevice(&dev) != cudaSuccess) return;
    std::lock_guard<std::mutex> lock(mtx);
    if (loaded_devices.count(dev)) return;
    double covrad[86], pauling[86], arad[86];
    for (int z = 1; z <= 86; ++z) {
        covrad[z - 1]  = curcuma::xtb::covalent_rad_d3_au(z);
        pauling[z - 1] = curcuma::xtb::pauling_en[z - 1];
        arad[z - 1]    = curcuma::xtb::atomic_rad_au(z);
    }
    cudaMemcpyToSymbol(c_covrad_d3, covrad, sizeof(covrad));
    cudaMemcpyToSymbol(c_pauling, pauling, sizeof(pauling));
    cudaMemcpyToSymbol(c_atomic_rad, arad, sizeof(arad));
    loaded_devices.insert(dev);
}
} // namespace

// ---- Stage 3 device kernels ----------------------------------------------

__device__ __forceinline__ double d_warp_sum(double v)
{
    for (int o = 16; o > 0; o >>= 1) v += __shfl_down_sync(0xffffffffu, v, o);
    return v;
}

/* Sums of an atom over all partners. CUDA: one thread per atom. Intel GPUs: one sub-group per atom, every lane takes each 32nd partner
 * (a card has thousands of lanes, with one per atom most of them stay idle); launch with GATHER_LANES * nat threads (Claude Generated, Dec 2026).
 * GATHER_SUM(v): v becomes the sum over the lanes, valid in the lane that passes GATHER_LAST. */
#ifdef USE_SYCL
#define GATHER_LANES 32
#define GATHER_SUM(v) v = d_warp_sum(v)
#define GATHER_LAST if (threadIdx.x & 31) return
#else
#define GATHER_LANES 1
#define GATHER_SUM(v)
#define GATHER_LAST
#endif
#define GATHER_ATOM static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) / GATHER_LANES)
#define GATHER_FIRST static_cast<int>(threadIdx.x % GATHER_LANES)

// Coordination numbers: one thread per atom i sums c_ij over all j≠i. Mirrors
// cn_exp (GFN1) / cn_gfn (GFN2) (xtb_params_extra.hpp:153/183). The CPU loops
// unique pairs j<i and adds to both; summing all j per atom is identical.
// cutoff = 25 au, r²<1e-12 guards coincident atoms.
__global__ void k_cn(int nat, const double* __restrict__ xyz, const int* __restrict__ z,
                     int is_gfn2, double* __restrict__ cn)
{
    const int i = GATHER_ATOM;
    if (i >= nat) return;
    const double xi = xyz[3 * i + 0], yi = xyz[3 * i + 1], zi = xyz[3 * i + 2];
    const double rci = c_covrad_d3[z[i] - 1];
    const double cutoff2 = 25.0 * 25.0;
    double sum = 0.0;
    for (int j = GATHER_FIRST; j < nat; j += GATHER_LANES) {
        if (j == i) continue;
        const double dx = xi - xyz[3 * j + 0];
        const double dy = yi - xyz[3 * j + 1];
        const double dz = zi - xyz[3 * j + 2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > cutoff2 || r2 < 1.0e-12) continue;
        const double r  = sqrt(r2);
        const double rc = rci + c_covrad_d3[z[j] - 1];
        sum += d_cn_pair(r, rc, is_gfn2 != 0);
    }
    GATHER_SUM(sum);
    GATHER_LAST;
    cn[i] = sum;
}

// CN-shifted shell self-energies: se[s] = selfenergy[s] − kcn[s]·CN[sh2at[s]]
// (mirrors XTB::getSelfEnergies, xtb_h0.cpp:79).
__global__ void k_self_energy(int nsh, const double* __restrict__ selfenergy,
                              const double* __restrict__ kcn, const int* __restrict__ sh2at,
                              const double* __restrict__ cn, double* __restrict__ se)
{
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= nsh) return;
    se[s] = selfenergy[s] - kcn[s] * cn[sh2at[s]];
}

// Overlap S and bare Hamiltonian H0: one thread per shell-pair (ish_a, ish_b)
// computes the shell-pair h_factor once, then loops AO pairs writing S and H0.
// Mirrors XTB::getHamiltonianH0 (xtb_h0.cpp:140-231) index-for-index, incl. the
// on-atom same-orbital S=1 special case and the {py,pz,px} AO ordering. Outputs
// column-major nao×nao (S, H0 symmetric → layout-safe). se is the CN-shifted
// self-energy from k_self_energy.
__global__ void k_overlap_h0(
    int nsh, int nao, int is_gfn2,
    const int* __restrict__ sh2at, const int* __restrict__ ang_sh,
    const int* __restrict__ iao_sh, const int* __restrict__ nao_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly,
    const double* __restrict__ se, const int* __restrict__ z,
    const int* __restrict__ valence, const double* __restrict__ xyz,
    double* __restrict__ S, double* __restrict__ H0,
    const int* __restrict__ at_kind, const double* __restrict__ cut2, int nk,
    const int* __restrict__ diag)   // diag != nullptr: S, H0 on the stored entries, pairs on one atom only; diag[nu] = entry (nu,nu)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    const int b = blockIdx.y * blockDim.y + threadIdx.y;
    if (a >= nsh || b >= nsh) return;

    const int iat = sh2at[a], jat = sh2at[b];
    const int la = ang_sh[a], lb = ang_sh[b];
    const double xa = xyz[3 * iat + 0], ya = xyz[3 * iat + 1], za = xyz[3 * iat + 2];
    const double xb = xyz[3 * jat + 0], yb = xyz[3 * jat + 1], zb = xyz[3 * jat + 2];
    // Claude Generated (Sep 29, 2026): screened storage keeps only the atom pairs inside the
    // element-pair cutoff (every integral beyond it is below sparse_eps). The caller zeroed S and
    // H0, so a pair outside the (slightly widened) cutoff is skipped instead of computed.
    if (nk > 0 && iat != jat) {
        const double sx = xa - xb, sy = ya - yb, sz = za - zb;
        if (sx * sx + sy * sy + sz * sz > cut2[at_kind[iat] * nk + at_kind[jat]]) return;
    }
    const double avg_eps = 0.5 * (se[a] + se[b]);

    double h_factor;
    if (iat == jat) {
        h_factor = 1.0;
    } else {
        const int zi = z[iat], zj = z[jat];
        const double dx = xa - xb, dy = ya - yb, dz = za - zb;
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double rr = sqrt(sqrt(r2) / (c_atomic_rad[zi - 1] + c_atomic_rad[zj - 1]));
        const double pi_ij = (1.0 + shpoly[a] * rr) * (1.0 + shpoly[b] * rr);
        double hs;
        if (is_gfn2 == 0) {
            const bool vi = valence[a] != 0, vj = valence[b] != 0;
            if (vi && vj) {
                double den = c_pauling[zi - 1] - c_pauling[zj - 1]; den *= den;
                hs = d_kpair_gfn1(zi, zj) * d_kshell_gfn1(la, lb) * (1.0 + (-7.0e-3) * den);
            } else if (vi && !vj) {
                hs = 0.5 * (d_kshell_gfn1(la, la) + 2.85);
            } else if (!vi && vj) {
                hs = 0.5 * (d_kshell_gfn1(lb, lb) + 2.85);
            } else {
                hs = 2.85;
            }
        } else {
            double den = c_pauling[zi - 1] - c_pauling[zj - 1]; den *= den;
            const double enp = 1.0 + 2.0e-2 * den;
            const double km  = d_kshell_gfn2(la, lb) * enp;  // kpair=1 for GFN2
            const double za_ = sh_zeta[a], zb_ = sh_zeta[b];
            const double zij = pow(2.0 * sqrt(za_ * zb_) / (za_ + zb_), 0.5);  // wexp=0.5
            hs = zij * km;
        }
        h_factor = hs * pi_ij;
    }

    const int ia_start = iao_sh[a], ia_nao = nao_sh[a];
    const int jb_start = iao_sh[b], jb_nao = nao_sh[b];
    const double* pa_alpha = prim_alpha + sh_prim_off[a];
    const double* pa_coeff = prim_coeff + sh_prim_off[a];
    const int npa = sh_nprim[a];
    const double* pb_alpha = prim_alpha + sh_prim_off[b];
    const double* pb_coeff = prim_coeff + sh_prim_off[b];
    const int npb = sh_nprim[b];

    // X-I1: d-touching shell pairs use the cartesian->spherical element function;
    // pure s/p pairs keep the scalar d_cgto_overlap path (byte-identical).
    const bool dpair = (la >= 2 || lb >= 2);
    for (int ia = 0; ia < ia_nao; ++ia) {
        const int mu = ia_start + ia;
        for (int jb = 0; jb < jb_nao; ++jb) {
            const int nu = jb_start + jb;
            double s_ab;
            if (!dpair) {
                const int ta = d_ao_to_type(la, ia);
                const int tb = d_ao_to_type(lb, jb);
                if (ta < 0 || tb < 0) continue;
                s_ab = (iat == jat && a == b && ta == tb)
                    ? 1.0
                    : d_cgto_overlap(pa_alpha, pa_coeff, npa, pb_alpha, pb_coeff, npb,
                                     xa, ya, za, xb, yb, zb, ta, tb);
            } else {
                s_ab = d_overlap_elem(la, ia, lb, jb, pa_alpha, pa_coeff, npa,
                                      pb_alpha, pb_coeff, npb, xa, ya, za, xb, yb, zb);
                if (iat == jat && a == b && ia == jb) s_ab = 1.0;
            }
            const size_t idx = diag ? static_cast<size_t>(diag[nu] + mu - nu) : static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;
            S[idx]  = s_ab;
            H0[idx] = avg_eps * h_factor * s_ab;
        }
    }
}

// Coulomb γ matrix: one thread per shell-pair (is, js). Mirrors
// build_gamma_matrix (xtb_coulomb.hpp:98), gexp=2 for both methods, per-shell
// hardness g precomputed on the host. Column-major nsh×nsh (symmetric).
__global__ void k_gamma(int nsh, int is_gfn2, const int* __restrict__ sh2at,
                        const double* __restrict__ g, const double* __restrict__ xyz,
                        double* __restrict__ gamma)
{
    const int is = blockIdx.x * blockDim.x + threadIdx.x;
    const int js = blockIdx.y * blockDim.y + threadIdx.y;
    if (is >= nsh || js >= nsh) return;
    const int iat = sh2at[is], jat = sh2at[js];
    double val;
    if (is == js) {
        val = g[is];                                  // diagonal: raw hardness
    } else if (iat == jat) {
        val = d_coulomb_average(g[is], g[js], is_gfn2 != 0);  // on-atom cross-shell
    } else {
        const double dx = xyz[3 * iat + 0] - xyz[3 * jat + 0];
        const double dy = xyz[3 * iat + 1] - xyz[3 * jat + 1];
        const double dz = xyz[3 * iat + 2] - xyz[3 * jat + 2];
#ifdef USE_SYCL
        const double gam = d_coulomb_average(g[is], g[js], is_gfn2 != 0);
        val = 1.0 / sqrt(dx * dx + dy * dy + dz * dz + 1.0 / (gam * gam));
#else
        const double r1 = sqrt(dx * dx + dy * dy + dz * dz);
        const double r1g = pow(r1, 2.0);              // gexp=2
        const double gam = d_coulomb_average(g[is], g[js], is_gfn2 != 0);
        val = pow(r1g + pow(gam, -2.0), -0.5);        // (R² + γ̄⁻²)^(−1/2)
#endif
    }
    gamma[static_cast<size_t>(is) + static_cast<size_t>(js) * nsh] = val;
}

// GFN2 multipole integrals: one thread per AO pair (mu, nu). Computes the
// global-origin dipole/quadrupole (d_cgto_multipole), then the per-column origin
// shift (origin = atom of the column AO nu) + traceless transform using the
// resident overlap S. Mirrors setupMultipole (xtb_multipole.cpp:84-159).
// dp_int contiguous 3·nn, qp_int 6·nn, column-major (mu,nu) at mu+nu*nao —
// matching k_add_fock_multipole / k_multipole_moments. dp/qp NOT symmetric.
__global__ void k_multipole_ints(
    int nao, const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ iao_sh, const int* __restrict__ ang_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ xyz, const double* __restrict__ S,
    double* __restrict__ dp_int, double* __restrict__ qp_int
    , int onsite_only   // zero between different atoms (k_multipole_ints_shellpair follows)
    )
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    if (mu >= nao || nu >= nao) return;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);
    const size_t mn = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;

    const int isha = ao2sh[mu], iat = ao2at[mu];
    const int ishb = ao2sh[nu], jat = ao2at[nu];
    if (onsite_only && iat != jat) {
        for (int c = 0; c < 3; ++c) dp_int[c * nn + mn] = 0.0;
        for (int c = 0; c < 6; ++c) qp_int[c * nn + mn] = 0.0;
        return;
    }
    const int la = ang_sh[isha], lb = ang_sh[ishb];
    const int sa = mu - iao_sh[isha], sb = nu - iao_sh[ishb];
    const bool dpair = (la >= 2 || lb >= 2);   // X-I1

    for (int k = 0; k < 3; ++k) dp_int[static_cast<size_t>(k) * nn + mn] = 0.0;
    for (int k = 0; k < 6; ++k) qp_int[static_cast<size_t>(k) * nn + mn] = 0.0;

    const double* aA = prim_alpha + sh_prim_off[isha];
    const double* cA = prim_coeff + sh_prim_off[isha];
    const int npa = sh_nprim[isha];
    const double* aB = prim_alpha + sh_prim_off[ishb];
    const double* cB = prim_coeff + sh_prim_off[ishb];
    const int npb = sh_nprim[ishb];

    double Sx, D[3], Q[6];
    if (!dpair) {
        const int ta = d_ao_to_type(la, sa);
        const int tb = d_ao_to_type(lb, sb);
        if (ta < 0 || tb < 0) return;
        d_cgto_multipole(aA, cA, npa, aB, cB, npb,
                         xyz[3*iat+0], xyz[3*iat+1], xyz[3*iat+2],
                         xyz[3*jat+0], xyz[3*jat+1], xyz[3*jat+2], ta, tb, Sx, D, Q);
    } else {
        d_multipole_elem(la, sa, lb, sb, aA, cA, npa, aB, cB, npb,
                         xyz[3*iat+0], xyz[3*iat+1], xyz[3*iat+2],
                         xyz[3*jat+0], xyz[3*jat+1], xyz[3*jat+2], Sx, D, Q);
    }

    // Origin shift to the column atom (nu) + traceless transform with overlap S.
    // Claude Generated (Nov 2026, Known Issue #47): on the diagonal take <mu|mu> of the SAME
    // CGTO evaluation (Sx), not the resident S whose on-site diagonal is forced to 1.0; with 1.0
    // the on-site moments keep R*delta / R^2*delta and the energy depends on the absolute
    // position. Mirrors XTB::setupMultipole (xtb_multipole.cpp, s_diag_mp).
    const double Rx = xyz[3*jat+0], Ry = xyz[3*jat+1], Rz = xyz[3*jat+2];
    const double Smn = (mu == nu) ? Sx : S[mn];
    const double dx = D[0], dy = D[1], dz = D[2];
    dp_int[0*nn + mn] = dx - Rx * Smn;
    dp_int[1*nn + mn] = dy - Ry * Smn;
    dp_int[2*nn + mn] = dz - Rz * Smn;

    const double qxx = Q[0] - 2*Rx*dx + Rx*Rx*Smn;
    const double qxy = Q[1] - Rx*dy - Ry*dx + Rx*Ry*Smn;
    const double qyy = Q[2] - 2*Ry*dy + Ry*Ry*Smn;
    const double qxz = Q[3] - Rx*dz - Rz*dx + Rx*Rz*Smn;
    const double qyz = Q[4] - Ry*dz - Rz*dy + Ry*Rz*Smn;
    const double qzz = Q[5] - 2*Rz*dz + Rz*Rz*Smn;
    const double tr = 0.5 * (qxx + qyy + qzz);
    qp_int[0*nn + mn] = 1.5 * qxx - tr;
    qp_int[1*nn + mn] = 1.5 * qxy;
    qp_int[2*nn + mn] = 1.5 * qyy - tr;
    qp_int[3*nn + mn] = 1.5 * qxz;
    qp_int[4*nn + mn] = 1.5 * qyz;
    qp_int[5*nn + mn] = 1.5 * qzz - tr;
}

/* Claude Generated (Nov 2026, WP-PERIODIC-XTB G1b): periodic S and H0 as image sums, the statements of
 * XTB::getHamiltonianH0Periodic (xtb_periodic.cpp). One thread per AO pair (mu, nu); s/p shells only (a cell
 * refuses d shells). only_same: atom pairs iat == jat only, zero elsewhere (the rest by k_overlap_h0_shellpair). For iat == jat the T = 0 on-atom block (h_factor 1, exact 1 on the diagonal) comes first,
 * then every image d = d0 - T (d0 minimum image of x_i - x_j, T in list order, T = 0 skipped for iat == jat) with
 * r2 < cut2; the image of b sits at x_i - d and carries h_factor = hs * pi_ij(r). Each element is accumulated in
 * registers in the host order and written once (no atomics). r2 without FMA contraction (host cutoff decisions). */
__global__ void k_overlap_h0_pbc(
    int nao, int is_gfn2, const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ ang_sh, const int* __restrict__ iao_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly,
    const double* __restrict__ se, const int* __restrict__ z,
    const int* __restrict__ valence, const double* __restrict__ xyz,
    double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2,
    int only_same, double* __restrict__ S, double* __restrict__ H0)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    if (mu >= nao || nu >= nao) return;
    const int a = ao2sh[mu], b = ao2sh[nu];
    const int iat = ao2at[mu], jat = ao2at[nu];
    const int la = ang_sh[a], lb = ang_sh[b];
    const int ta = d_ao_to_type(la, mu - iao_sh[a]);
    const int tb = d_ao_to_type(lb, nu - iao_sh[b]);
    const size_t idx = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;
    if (ta < 0 || tb < 0 || (only_same && iat != jat)) { S[idx] = 0.0; H0[idx] = 0.0; return; }
    const double xa = xyz[3 * iat + 0], ya = xyz[3 * iat + 1], za = xyz[3 * iat + 2];
    const double avg_eps = 0.5 * (se[a] + se[b]);
    const int zi = z[iat], zj = z[jat];

    double hs;
    if (is_gfn2 == 0) {
        const bool vi = valence[a] != 0, vj = valence[b] != 0;
        if (vi && vj) {
            double den = c_pauling[zi - 1] - c_pauling[zj - 1]; den *= den;
            hs = d_kpair_gfn1(zi, zj) * d_kshell_gfn1(la, lb) * (1.0 + (-7.0e-3) * den);
        } else if (vi && !vj) {
            hs = 0.5 * (d_kshell_gfn1(la, la) + 2.85);
        } else if (!vi && vj) {
            hs = 0.5 * (d_kshell_gfn1(lb, lb) + 2.85);
        } else {
            hs = 2.85;
        }
    } else {
        double den = c_pauling[zi - 1] - c_pauling[zj - 1]; den *= den;
        const double enp = 1.0 + 2.0e-2 * den;
        const double km  = d_kshell_gfn2(la, lb) * enp;  // kpair=1 for GFN2
        const double za_ = sh_zeta[a], zb_ = sh_zeta[b];
        const double zij = pow(2.0 * sqrt(za_ * zb_) / (za_ + zb_), 0.5);  // wexp=0.5
        hs = zij * km;
    }
    const double rad_sum = c_atomic_rad[zi - 1] + c_atomic_rad[zj - 1];
    const double* pa_alpha = prim_alpha + sh_prim_off[a];
    const double* pa_coeff = prim_coeff + sh_prim_off[a];
    const int npa = sh_nprim[a];
    const double* pb_alpha = prim_alpha + sh_prim_off[b];
    const double* pb_coeff = prim_coeff + sh_prim_off[b];
    const int npb = sh_nprim[b];

    double s_acc = 0.0, h_acc = 0.0;
    const bool same = (iat == jat);
    if (same) {   // T = 0 on-atom block, h_factor 1, exact 1 on the diagonal of a shell
        const double s_ab = (a == b && ta == tb)
            ? 1.0 : d_cgto_overlap(pa_alpha, pa_coeff, npa, pb_alpha, pb_coeff, npb, xa, ya, za, xa, ya, za, ta, tb);
        s_acc += s_ab;
        h_acc += avg_eps * 1.0 * s_ab;
    }
    double d0x = xa - xyz[3 * jat], d0y = ya - xyz[3 * jat + 1], d0z = za - xyz[3 * jat + 2];
    double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
    s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
    s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
    for (int t = same ? 1 : 0; t < ntr; ++t) {
        const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
        const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
        if (r2 >= cut2 || r2 < 1.0e-24) continue;
        const double rr = sqrt(sqrt(r2) / rad_sum);
        const double pi_ij = (1.0 + shpoly[a] * rr) * (1.0 + shpoly[b] * rr);
        const double s_ab = d_cgto_overlap(pa_alpha, pa_coeff, npa, pb_alpha, pb_coeff, npb,
                                           xa, ya, za, xa - dx, ya - dy, za - dz, ta, tb);
        s_acc += s_ab;
        h_acc += avg_eps * (hs * pi_ij) * s_ab;
    }
    S[idx]  = s_acc;
    H0[idx] = h_acc;
}

/* Claude Generated (Nov 2026, WP-PERIODIC-XTB G1b): periodic GFN2 AO dipole/quadrupole integrals, the statements of
 * steps 1 + 2 of XTB::setupMultipolePeriodic: one thread per AO pair (mu, nu), per image the multipole block at the
 * image position R of atom(nu) (origin shifted to R with the block's own overlap), summed in the host image order,
 * then the traceless transform. s/p shells only. Layout as k_multipole_ints (dp 3 nn, qp 6 nn, mu + nu nao). */
__global__ void k_multipole_ints_pbc(
    int nao, const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ iao_sh, const int* __restrict__ ang_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ xyz, double Lx, double Ly, double Lz, int ntr,
    const double* __restrict__ trans, double cut2, int only_same,
    double* __restrict__ dp_int, double* __restrict__ qp_int)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    if (mu >= nao || nu >= nao) return;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);
    const size_t mn = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;

    const int isha = ao2sh[mu], iat = ao2at[mu];
    const int ishb = ao2sh[nu], jat = ao2at[nu];
    const int ta = d_ao_to_type(ang_sh[isha], mu - iao_sh[isha]);
    const int tb = d_ao_to_type(ang_sh[ishb], nu - iao_sh[ishb]);
    const double* aA = prim_alpha + sh_prim_off[isha];
    const double* cA = prim_coeff + sh_prim_off[isha];
    const int npa = sh_nprim[isha];
    const double* aB = prim_alpha + sh_prim_off[ishb];
    const double* cB = prim_coeff + sh_prim_off[ishb];
    const int npb = sh_nprim[ishb];
    const double xa = xyz[3 * iat + 0], ya = xyz[3 * iat + 1], za = xyz[3 * iat + 2];

    double dp[3] = { 0.0, 0.0, 0.0 }, qr[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    auto addBlock = [&](double Rx, double Ry, double Rz) {
        double Smn, D[3], Q[6];
        d_cgto_multipole(aA, cA, npa, aB, cB, npb, xa, ya, za, Rx, Ry, Rz, ta, tb, Smn, D, Q);
        const double dx = D[0], dy = D[1], dz = D[2];
        dp[0] += dx - Rx * Smn;
        dp[1] += dy - Ry * Smn;
        dp[2] += dz - Rz * Smn;
        qr[0] += Q[0] - 2 * Rx * dx + Rx * Rx * Smn;
        qr[1] += Q[1] - Rx * dy - Ry * dx + Rx * Ry * Smn;
        qr[2] += Q[2] - 2 * Ry * dy + Ry * Ry * Smn;
        qr[3] += Q[3] - Rx * dz - Rz * dx + Rx * Rz * Smn;
        qr[4] += Q[4] - Ry * dz - Rz * dy + Ry * Rz * Smn;
        qr[5] += Q[5] - 2 * Rz * dz + Rz * Rz * Smn;
    };
    const bool same = (iat == jat);
    if (ta >= 0 && tb >= 0 && (same || !only_same)) {
        if (same) addBlock(xyz[3 * jat], xyz[3 * jat + 1], xyz[3 * jat + 2]);
        double d0x = xa - xyz[3 * jat], d0y = ya - xyz[3 * jat + 1], d0z = za - xyz[3 * jat + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            addBlock(xa - dx, ya - dy, za - dz);
        }
    }
    dp_int[0 * nn + mn] = dp[0];
    dp_int[1 * nn + mn] = dp[1];
    dp_int[2 * nn + mn] = dp[2];
    const double tr = 0.5 * (qr[0] + qr[2] + qr[5]);
    qp_int[0 * nn + mn] = 1.5 * qr[0] - tr;
    qp_int[1 * nn + mn] = 1.5 * qr[1];
    qp_int[2 * nn + mn] = 1.5 * qr[2] - tr;
    qp_int[3 * nn + mn] = 1.5 * qr[3];
    qp_int[4 * nn + mn] = 1.5 * qr[4];
    qp_int[5 * nn + mn] = 1.5 * qr[5] - tr;
}

__global__ void k_get_diag(int n, const double* __restrict__ A, double* __restrict__ d)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) d[i] = A[i * (static_cast<size_t>(n) + 1)];
}

// Cholesky-factor probe helpers (Claude Generated, Oct 2026): fixed probe vector and the fault injection.
__global__ void k_lprobe_vec(int n, double* __restrict__ v)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) v[i] = sin(0.7 * static_cast<double>(i) + 0.3);
}
__global__ void k_lprobe_corrupt(double* __restrict__ L)
{
    if (blockIdx.x == 0 && threadIdx.x == 0) L[0] *= 1.001;   // fault injection: a silently wrong factor
}

// Order-independent gradient accumulation (Claude Generated, Oct 2026; docs/GPU_REPRODUCIBILITY.md): the contribution
// is rounded to a multiple of 2^-52 and added as a 64-bit integer into the 8 bytes of the double buffer (integer
// addition is associative, FP64 atomicAdd is not); k_grad_fix_to_double converts dGrad/dEdcn in place at the end of
// computeGradient. Range +-2048 Eh/Bohr per component. The buffers are zeroed first (0 bits == 0.0).
constexpr double GRAD_FIX = 4503599627370496.0;   // 2^52
/// Claude Generated (Oct 2026, CUDA/ROCm parity item 12): set (sticky) when a contribution was not finite or outside the
/// accumulator range; XtbGpuContext::computeGradient reads and resets it after the synchronised accumulation and fails the
/// device gradient (the caller falls back to the host gradient, as for any device error). Before, NaN became
/// llrint(NaN) = LLONG_MIN, a silent wrong number, and an infinite force looped for ever in the chunk loop.
__device__ int g_gfix_bad;
__device__ __forceinline__ void gfix_add(double* addr, double v)
{
    unsigned long long* a = reinterpret_cast<unsigned long long*>(addr);
    const double av = fabs(v);
    if (!(av * GRAD_FIX < 9.2e18)) {                   // beyond the int64 range (or NaN/Inf): the sum is wrong anyway
        atomicOr(&g_gfix_bad, 1);
        if (!(av < 5.7e17)) return;                    // not finite or beyond 2^59: add nothing usable
    }
    if (av < 64.0) {                                   // the common case: one rounded value
        atomicAdd(a, static_cast<unsigned long long>(llrint(v * GRAD_FIX)));
        return;
    }
    // |v| >= 64: the former loop added copysign(64, v) n times and then the remainder; the n chunks are folded into
    // one integer (same accumulator bits modulo 2^64, one atomic, bounded cost).
    const double n = trunc(av * (1.0 / 64.0));
    const double r = v - copysign(n * 64.0, v);
    const unsigned long long chunk = static_cast<unsigned long long>(llrint(copysign(64.0, v) * GRAD_FIX));
    atomicAdd(a, static_cast<unsigned long long>(n) * chunk + static_cast<unsigned long long>(llrint(r * GRAD_FIX)));
}
__global__ void k_grad_fix_to_double(int n, double* __restrict__ buf)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) buf[i] = static_cast<double>(reinterpret_cast<long long*>(buf)[i]) * (1.0 / GRAD_FIX);
}

// Overlap derivative dS_μν/dR_{atom(μ)} for every AO pair: one thread per (μ,ν),
// 3 components written to dSdR (contiguous 3·nn, column-major (μ,ν) at mu+nu*nao).
// Crux primitive of the Stage-4 H0/Pulay gradient; validated standalone first.
__global__ void k_overlap_grad(
    int nao, const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ iao_sh, const int* __restrict__ ang_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ xyz, double* __restrict__ dSdR)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    if (mu >= nao || nu >= nao) return;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);
    const size_t mn = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;

    const int isha = ao2sh[mu], iat = ao2at[mu];
    const int ishb = ao2sh[nu], jat = ao2at[nu];
    const int la = ang_sh[isha], lb = ang_sh[ishb];      // X-I1
    const int sa = mu - iao_sh[isha], sb = nu - iao_sh[ishb];

    double g[3] = {0.0, 0.0, 0.0};
    if (la >= 2 || lb >= 2) {
        d_overlap_grad_elem(la, sa, lb, sb,
            prim_alpha + sh_prim_off[isha], prim_coeff + sh_prim_off[isha], sh_nprim[isha],
            prim_alpha + sh_prim_off[ishb], prim_coeff + sh_prim_off[ishb], sh_nprim[ishb],
            xyz[3*iat+0], xyz[3*iat+1], xyz[3*iat+2],
            xyz[3*jat+0], xyz[3*jat+1], xyz[3*jat+2], g);
    } else {
        const int ta = d_ao_to_type(la, sa);
        const int tb = d_ao_to_type(lb, sb);
        if (ta >= 0 && tb >= 0) {
            d_cgto_overlap_grad(
                prim_alpha + sh_prim_off[isha], prim_coeff + sh_prim_off[isha], sh_nprim[isha],
                prim_alpha + sh_prim_off[ishb], prim_coeff + sh_prim_off[ishb], sh_nprim[ishb],
                xyz[3*iat+0], xyz[3*iat+1], xyz[3*iat+2],
                xyz[3*jat+0], xyz[3*jat+1], xyz[3*jat+2], ta, tb, g);
        }
    }
    dSdR[0*nn + mn] = g[0];
    dSdR[1*nn + mn] = g[1];
    dSdR[2*nn + mn] = g[2];
}

// ---- Stage 4 gradient kernels (grad layout [3*i+k], Eh/Bohr) ---------------

// Section 1: repulsion gradient. One thread per atom i, inner loop j<i.
__global__ void k_grad_repulsion(int nat, int is_gfn2, const int* __restrict__ z,
                                 const double* __restrict__ xyz, const double* __restrict__ rep_alpha,
                                 const double* __restrict__ rep_zeff, double kexp, double rexp,
                                 double kexp_light, double* __restrict__ grad)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const int zi = z[i];
    const double alfi = rep_alpha[i], zeffi = rep_zeff[i];
    const double xi = xyz[3*i+0], yi = xyz[3*i+1], zit = xyz[3*i+2];
    for (int j = 0; j < i; ++j) {
        const double dx = xi - xyz[3*j+0], dy = yi - xyz[3*j+1], dz = zit - xyz[3*j+2];
        const double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 < 1.0e-12) continue;
        const double r = sqrt(r2);
        const double alpha_pair = sqrt(alfi * rep_alpha[j]);
        double kexp_pair = kexp;
        if (is_gfn2 && zi <= 2 && z[j] <= 2) kexp_pair = kexp_light;
        const double r_kexp = pow(r, kexp_pair);
        const double E_pair = zeffi * rep_zeff[j] / pow(r, rexp) * exp(-alpha_pair * r_kexp);
        const double dEdr = -(rexp / r + alpha_pair * kexp_pair * pow(r, kexp_pair - 1.0)) * E_pair;
        const double fx = dEdr*dx/r, fy = dEdr*dy/r, fz = dEdr*dz/r;
        gfix_add(&grad[3*i+0], fx); gfix_add(&grad[3*j+0], -fx);
        gfix_add(&grad[3*i+1], fy); gfix_add(&grad[3*j+1], -fy);
        gfix_add(&grad[3*i+2], fz); gfix_add(&grad[3*j+2], -fz);
    }
}

// Section 2a: on-site CN coupling dEdcn[iat] += −kcn[ish]·P(μ,μ). One thread per AO μ.
__global__ void k_grad_cn_onsite(int nao, const double* __restrict__ P,
                                 const double* __restrict__ kcn, const int* __restrict__ ao2sh,
                                 const int* __restrict__ ao2at, double* __restrict__ dEdcn)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= nao) return;
    const double Pmm = P[static_cast<size_t>(mu) + static_cast<size_t>(mu) * nao];
    gfix_add(&dEdcn[ao2at[mu]], (-kcn[ao2sh[mu]]) * Pmm);
}

// Point 2 (Claude Generated, Sep 2026): pattern-only twin - P(mu,mu) read straight out of the
// compact dSpP array via the diagonal index dSpDiagIdx[mu] (built once in buildScreenedPairs;
// the AO diagonal is always in the screened pattern - an atom is always its own neighbour).
__global__ void k_grad_cn_onsite_spP(int nao, const double* __restrict__ Psp,
                                     const int* __restrict__ diag_idx,
                                     const double* __restrict__ kcn, const int* __restrict__ ao2sh,
                                     const int* __restrict__ ao2at, double* __restrict__ dEdcn)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= nao) return;
    const double Pmm = Psp[diag_idx[mu]];
    gfix_add(&dEdcn[ao2at[mu]], (-kcn[ao2sh[mu]]) * Pmm);
}

// Section 2b: H0/Pulay off-site gradient. One thread per AO pair (μ,ν) with iat<jat.
// Mirrors xtb_gradient.cpp:228-438 (GFN1/GFN2 isotropic part; the GFN2 multipole
// integral Pulay block is Stage 4b and handled separately).
// Pair body of the H0/Pulay gradient, shared by the dense kernel (every (mu,nu)), the
// screened-pair kernel (stored pairs only; S and H0 come from the sparse arrays, P/W from
// the dense buffers at the pattern position) and the pattern-only screened-pair kernel
// (S/H0/P/W all come from the sparse arrays - Point 2, Sep 2026).
// Claude Generated (Sep 2026): factored out of k_grad_h0_pulay unchanged. Pmn/Wmn are now
// passed in by the caller (was a dense P[mn]/W[mn] lookup here) so the same body serves a
// dense buffer, a dense buffer read at a pattern index, or a pattern-only array - the caller
// decides where Pmn/Wmn come from, this function no longer knows or cares.
__device__ __forceinline__ void d_grad_h0_pulay_pair(
    int mu, int nu, double Smn, double H0mn, double Pmn, double Wmn,
    int is_gfn2,
    const int* __restrict__ ao2sh, const int* __restrict__ ao2at, const int* __restrict__ ang,
    const int* __restrict__ iao_sh, const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const double* __restrict__ kcn,
    const int* __restrict__ valence, const int* __restrict__ z, const double* __restrict__ se,
    const double* __restrict__ xyz, const double* __restrict__ v_ao,
    const double* __restrict__ v_dp, const double* __restrict__ v_qp,
    double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int iat = ao2at[mu], jat = ao2at[nu];
    if (iat >= jat) return;  // unique atom pairs, off-site only

    const int isha = ao2sh[mu], ishb = ao2sh[nu];
    const int la = ang[isha], lb = ang[ishb];
    const int sa = mu - iao_sh[isha], sb = nu - iao_sh[ishb];
    const bool dpair = (la >= 2 || lb >= 2);   // X-I1
    int ta = -1, tb = -1;
    if (!dpair) {
        ta = d_ao_to_type(la, sa);
        tb = d_ao_to_type(lb, sb);
        if (ta < 0 || tb < 0) return;
    }

    const double xa = xyz[3*iat+0], ya = xyz[3*iat+1], za = xyz[3*iat+2];
    const double xb = xyz[3*jat+0], yb = xyz[3*jat+1], zb = xyz[3*jat+2];
    const double dxij = xa - xb, dyij = ya - yb, dzij = za - zb;
    const double r2 = dxij*dxij + dyij*dyij + dzij*dzij;
    if (r2 < 1.0e-12) return;
    const double r = sqrt(r2);
    const int zi = z[iat], zj = z[jat];
    const double rad_sum = c_atomic_rad[zi-1] + c_atomic_rad[zj-1];
    const double rr = sqrt(r / rad_sum);
    const double pi_a = 1.0 + shpoly[isha] * rr, pi_b = 1.0 + shpoly[ishb] * rr;

    double hs;
    if (is_gfn2 == 0) {
        const bool vi = valence[isha] != 0, vj = valence[ishb] != 0;
        if (vi && vj) {
            double den = c_pauling[zi-1] - c_pauling[zj-1]; den *= den;
            hs = d_kpair_gfn1(zi, zj) * d_kshell_gfn1(la, lb) * (1.0 + (-7.0e-3) * den);
        } else if (vi && !vj) hs = 0.5 * (d_kshell_gfn1(la, la) + 2.85);
        else if (!vi && vj)   hs = 0.5 * (d_kshell_gfn1(lb, lb) + 2.85);
        else                  hs = 2.85;
    } else {
        double den = c_pauling[zi-1] - c_pauling[zj-1]; den *= den;
        const double enp = 1.0 + 2.0e-2 * den;
        const double km = d_kshell_gfn2(la, lb) * enp;
        const double za_ = sh_zeta[isha], zb_ = sh_zeta[ishb];
        hs = pow(2.0 * sqrt(za_ * zb_) / (za_ + zb_), 0.5) * km;
    }
    const double h_factor = hs * pi_a * pi_b;
    const double h_av = 0.5 * (se[isha] + se[ishb]) * h_factor;
    const double dlog_pi_dr_r = (shpoly[isha] / pi_a + shpoly[ishb] / pi_b) * rr / (2.0 * r2);

    double dS[3];
    if (dpair) {
        d_overlap_grad_elem(la, sa, lb, sb,
            prim_alpha + sh_prim_off[isha], prim_coeff + sh_prim_off[isha], sh_nprim[isha],
            prim_alpha + sh_prim_off[ishb], prim_coeff + sh_prim_off[ishb], sh_nprim[ishb],
            xa, ya, za, xb, yb, zb, dS);
    } else {
        d_cgto_overlap_grad(
            prim_alpha + sh_prim_off[isha], prim_coeff + sh_prim_off[isha], sh_nprim[isha],
            prim_alpha + sh_prim_off[ishb], prim_coeff + sh_prim_off[ishb], sh_nprim[ishb],
            xa, ya, za, xb, yb, zb, ta, tb, dS);
    }

    const double sval = 2.0*Pmn*h_av - 2.0*Wmn - Pmn*(v_ao[mu] + v_ao[nu]);
    const double shp  = 2.0*Pmn*H0mn*dlog_pi_dr_r;
    double Gx = sval*dS[0] + shp*dxij;
    double Gy = sval*dS[1] + shp*dyij;
    double Gz = sval*dS[2] + shp*dzij;

    // GFN2 multipole-integral Pulay term (xtb_gradient.cpp:350-414). The
    // transformed dp_int/qp_int derivatives are contracted with the converged
    // multipole potential v_dp/v_qp; G_sval[l] -= Pmn·term[l]. dp_int origin is
    // the column atom jat, so dR = R_jat − R_iat.
    if (is_gfn2 && v_dp) {
        double D_mp[3], dD_dA[3][3], dQ_dA[3][6];
        if (dpair) {
            d_multipole_grad_elem(la, sa, lb, sb,
                prim_alpha + sh_prim_off[isha], prim_coeff + sh_prim_off[isha], sh_nprim[isha],
                prim_alpha + sh_prim_off[ishb], prim_coeff + sh_prim_off[ishb], sh_nprim[ishb],
                xa, ya, za, xb, yb, zb, D_mp, dD_dA, dQ_dA);
        } else {
            d_cgto_multipole_grad_transformed(
                prim_alpha + sh_prim_off[isha], prim_coeff + sh_prim_off[isha], sh_nprim[isha],
                prim_alpha + sh_prim_off[ishb], prim_coeff + sh_prim_off[ishb], sh_nprim[ishb],
                xa, ya, za, xb, yb, zb, ta, tb, D_mp, dD_dA, dQ_dA);
        }
        const double dR[3] = { xb - xa, yb - ya, zb - za };
        const int qa6[6] = {0,0,1,0,1,2}, qb6[6] = {0,1,1,2,2,2};
        double term[3];
        for (int l = 0; l < 3; ++l) {
            double t = 0.0;
            for (int k = 0; k < 3; ++k) {
                t += dD_dA[l][k] * v_dp[k + jat*3];
                const double dDiat = dD_dA[l][k] + dR[k]*dS[l] - (k==l ? Smn : 0.0);
                t += dDiat * v_dp[k + iat*3];
            }
            double dqr[6];
            for (int q = 0; q < 6; ++q) {
                const int a = qa6[q], b = qb6[q];
                dqr[q] = -(b==l ? D_mp[a] : 0.0) + dR[b]*dD_dA[l][a]
                       -  (a==l ? D_mp[b] : 0.0) + dR[a]*dD_dA[l][b]
                       + (-(a==l ? dR[b] : 0.0) - (b==l ? dR[a] : 0.0))*Smn
                       + dR[a]*dR[b]*dS[l];
            }
            const double dtr_c = 0.5*(dqr[0] + dqr[2] + dqr[5]);
            for (int q = 0; q < 6; ++q) {
                const bool is_diag = (qa6[q] == qb6[q]);
                t += dQ_dA[l][q] * v_qp[q + jat*6];
                const double dQiat = dQ_dA[l][q] + 1.5*dqr[q] - (is_diag ? dtr_c : 0.0);
                t += dQiat * v_qp[q + iat*6];
            }
            term[l] = t;
        }
        Gx -= Pmn * term[0];
        Gy -= Pmn * term[1];
        Gz -= Pmn * term[2];
    }

    gfix_add(&grad[3*iat+0], Gx); gfix_add(&grad[3*jat+0], -Gx);
    gfix_add(&grad[3*iat+1], Gy); gfix_add(&grad[3*jat+1], -Gy);
    gfix_add(&grad[3*iat+2], Gz); gfix_add(&grad[3*jat+2], -Gz);

    const double cn_c = h_factor * Pmn * Smn;
    gfix_add(&dEdcn[iat], (-kcn[isha]) * cn_c);
    gfix_add(&dEdcn[jat], (-kcn[ishb]) * cn_c);
}

__global__ void k_grad_h0_pulay(
    int nao, int is_gfn2,
    const int* __restrict__ ao2sh, const int* __restrict__ ao2at, const int* __restrict__ ang,
    const int* __restrict__ iao_sh, const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const double* __restrict__ kcn,
    const int* __restrict__ valence, const int* __restrict__ z, const double* __restrict__ se,
    const double* __restrict__ xyz, const double* __restrict__ P, const double* __restrict__ S,
    const double* __restrict__ H0, const double* __restrict__ W, const double* __restrict__ v_ao,
    const double* __restrict__ v_dp, const double* __restrict__ v_qp,
    double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    if (mu >= nao || nu >= nao) return;
    if (ao2at[mu] >= ao2at[nu]) return;  // unique atom pairs, off-site only
    const size_t mn = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;
    d_grad_h0_pulay_pair(mu, nu, S[mn], H0[mn], P[mn], W[mn], is_gfn2, ao2sh, ao2at, ang, iao_sh,
                         sh_nprim, sh_prim_off, prim_alpha, prim_coeff, sh_zeta, shpoly, kcn,
                         valence, z, se, xyz, v_ao, v_dp, v_qp, grad, dEdcn);
}

// Screened-pair twin: one thread per stored pair e = (row, col). P and W are dense (a full
// nao x nao buffer) but only ever read at the pattern position (mu,nu) - kept as the
// reference/fallback for callers that upload P/C explicitly (pc_resident=false in
// computeGradient) rather than reuse the resident screened-pattern density.
__global__ void k_grad_h0_pulay_sp(
    int nnz, const int* __restrict__ row, const int* __restrict__ col,
    const double* __restrict__ Ssp, const double* __restrict__ H0sp,
    int nao, int is_gfn2,
    const int* __restrict__ ao2sh, const int* __restrict__ ao2at, const int* __restrict__ ang,
    const int* __restrict__ iao_sh, const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const double* __restrict__ kcn,
    const int* __restrict__ valence, const int* __restrict__ z, const double* __restrict__ se,
    const double* __restrict__ xyz, const double* __restrict__ P, const double* __restrict__ W,
    const double* __restrict__ v_ao, const double* __restrict__ v_dp, const double* __restrict__ v_qp,
    double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    const int mu = row[e], nu = col[e];
    if (ao2at[mu] >= ao2at[nu]) return;
    const size_t mn = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;
    d_grad_h0_pulay_pair(mu, nu, Ssp[e], H0sp[e], P[mn], W[mn], is_gfn2, ao2sh, ao2at, ang, iao_sh,
                         sh_nprim, sh_prim_off, prim_alpha, prim_coeff, sh_zeta, shpoly, kcn,
                         valence, z, se, xyz, v_ao, v_dp, v_qp, grad, dEdcn);
}

// Point 2 (Claude Generated, Sep 2026): pattern-only twin of k_grad_h0_pulay_sp - P and W
// come from the compact nnz-sized dSpP/dSpW arrays (same pair index e that already indexes
// Ssp/H0sp), no dense nao x nao buffer at all. Used on the device-resident path
// (pc_resident=true) where dSpP is already the converged density from the SCF loop's last
// iteration and dSpW is built once per gradient call (see computeGradient).
__global__ void k_grad_h0_pulay_spP(
    int nnz, const int* __restrict__ row, const int* __restrict__ col,
    const double* __restrict__ Ssp, const double* __restrict__ H0sp,
    const double* __restrict__ Psp, const double* __restrict__ Wsp,
    int is_gfn2,
    const int* __restrict__ ao2sh, const int* __restrict__ ao2at, const int* __restrict__ ang,
    const int* __restrict__ iao_sh, const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const double* __restrict__ kcn,
    const int* __restrict__ valence, const int* __restrict__ z, const double* __restrict__ se,
    const double* __restrict__ xyz,
    const double* __restrict__ v_ao, const double* __restrict__ v_dp, const double* __restrict__ v_qp,
    double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    const int mu = row[e], nu = col[e];
    if (ao2at[mu] >= ao2at[nu]) return;
    d_grad_h0_pulay_pair(mu, nu, Ssp[e], H0sp[e], Psp[e], Wsp[e], is_gfn2, ao2sh, ao2at, ang, iao_sh,
                         sh_nprim, sh_prim_off, prim_alpha, prim_coeff, sh_zeta, shpoly, kcn,
                         valence, z, se, xyz, v_ao, v_dp, v_qp, grad, dEdcn);
}

/// Primitive pairs with a larger exponent are left out: exp(-52) = 3e-23, the pattern drops integrals below 1e-20. The pair list is
/// sorted by distance, so that neighbouring work items leave out the same ones.
constexpr double PRIM_EXP_MAX = 52.0;

/// Scale factor of H0 for two shells of different atoms without the distance polynomials, as in k_overlap_h0.
__device__ __forceinline__ double d_h0_shell_scale(int is_gfn2, int zi, int zj, int la, int lb, int va, int vb, double za, double zb)
{
    double den = c_pauling[zi-1] - c_pauling[zj-1]; den *= den;
    if (is_gfn2) return sqrt(2.0 * sqrt(za * zb) / (za + zb)) * d_kshell_gfn2(la, lb) * (1.0 + 2.0e-2 * den);
    if (va && vb) return d_kpair_gfn1(zi, zj) * d_kshell_gfn1(la, lb) * (1.0 + (-7.0e-3) * den);
    if (va) return 0.5 * (d_kshell_gfn1(la, la) + 2.85);
    if (vb) return 0.5 * (d_kshell_gfn1(lb, lb) + 2.85);
    return 2.85;
}

/// The next image of atom B within the cutoff of A in a cell (Claude Generated, Dec 2026): d0 = minimum image of x_A - x_B, images d0 - T in
/// list order from t on; dR = x_B(image) - x_A. Every work item looks for its own next image, so that a sub-group computes integrals together.
/// r2 without FMA for the cutoff decision, as in k_overlap_h0_pbc.
__device__ __forceinline__ bool d_next_image(int& t, int ntr, const double* d0, const double* __restrict__ trans, double cut2, double* dR, double& r2)
{
    for (; t < ntr; ++t) {
        const double dx = d0[0] - trans[3*t], dy = d0[1] - trans[3*t+1], dz = d0[2] - trans[3*t+2];
        r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
        if (r2 >= cut2 || r2 < 1.0e-24) continue;
        dR[0] = -dx; dR[1] = -dy; dR[2] = -dz;
        ++t;
        return true;
    }
    return false;
}

__device__ __forceinline__ void d_minimum_image(const double* __restrict__ xyz, int iat, int jat, double Lx, double Ly, double Lz, double* d0)
{
    const double L[3] = { Lx, Ly, Lz };
    for (int k = 0; k < 3; ++k) {
        double f = (xyz[3*iat+k] - xyz[3*jat+k]) * (1.0 / L[k]);
        f -= rint(f);
        d0[k] = L[k] * f;
    }
}

/// S and H0 of the shell pairs between different atoms, both triangles of the dense matrices (Claude Generated, Dec 2026). Same
/// integrals as k_overlap_h0, but one exponential per primitive pair for all functions of both shells, and each pair once. PBC: summed over
/// the images of B (d_next_image), s and p shells only.
template <int LA, int LB, bool PBC>
__global__ void k_overlap_h0_shellpair(
    int npair, int n, int sparse, const int* __restrict__ pair, const int* __restrict__ row, const int* __restrict__ col,
    int is_gfn2, const int* __restrict__ ao2sh, const int* __restrict__ ao2at, const int* __restrict__ sh_nprim,
    const int* __restrict__ sh_prim_off, const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const int* __restrict__ valence,
    const int* __restrict__ z, const double* __restrict__ se, const double* __restrict__ xyz,
    double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2, double* __restrict__ S, double* __restrict__ H0,
    const int* __restrict__ colptr, const int* __restrict__ perm)   // colptr != nullptr: S, H0 on the stored entries
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= npair) return;
    const int e0 = pair[t], mu0 = sparse ? row[e0] : e0 % n, nu0 = sparse ? col[e0] : e0 / n;
    const int iat = ao2at[mu0], jat = ao2at[nu0], isha = ao2sh[mu0], ishb = ao2sh[nu0];
    const int zi = z[iat], zj = z[jat];
    const double h0 = 0.5 * (se[isha] + se[ishb])
        * d_h0_shell_scale(is_gfn2, zi, zj, LA, LB, valence[isha], valence[ishb], sh_zeta[isha], sh_zeta[ishb]);

    constexpr int CA = (LA + 1)*(LA + 2)/2, CB = (LB + 1)*(LB + 2)/2;
    double sc[CA*CB], hc[PBC ? CA*CB : 1];   // hc: H0, its factor differs between the images
    for (int k = 0; k < CA*CB; ++k) sc[k] = 0.0;
    if constexpr (PBC) for (int k = 0; k < CA*CB; ++k) hc[k] = 0.0;
    const double *aa = prim_alpha + sh_prim_off[isha], *ca_ = prim_coeff + sh_prim_off[isha];
    const double *ab = prim_alpha + sh_prim_off[ishb], *cb_ = prim_coeff + sh_prim_off[ishb];
    const int npa = sh_nprim[isha], npb = sh_nprim[ishb];
    double dR[3], r2, d0[3], h = 0.0;
    if constexpr (PBC) d_minimum_image(xyz, iat, jat, Lx, Ly, Lz, d0);
    for (int im = 0;;) {
    if constexpr (PBC) {
        if (!d_next_image(im, ntr, d0, trans, cut2, dR, r2)) break;
    } else {
        for (int k = 0; k < 3; ++k) dR[k] = xyz[3*jat+k] - xyz[3*iat+k];
        r2 = dR[0]*dR[0] + dR[1]*dR[1] + dR[2]*dR[2];
    }
    const double rr = sqrt(sqrt(r2) / (c_atomic_rad[zi-1] + c_atomic_rad[zj-1]));
    h = h0 * (1.0 + shpoly[isha] * rr) * (1.0 + shpoly[ishb] * rr);
    for (int ip = 0; ip < npa; ++ip)
        for (int jp = 0; jp < npb; ++jp) {
            const double ai = aa[ip], aj = ab[jp], ig = 1.0 / (ai + aj), hg = 0.5 * ig, ex = ai * aj * ig * r2;
            if (ex > PRIM_EXP_MAX) continue;
            const double pg = 3.14159265358979323846 * ig;
            const double fac = ca_[ip] * cb_[jp] * pg * sqrt(pg) * exp(-ex);
            double o[3][LA + 1][LB + 1];
            for (int x = 0; x < 3; ++x) {
                const double PA = aj * ig * dR[x], PB = -ai * ig * dR[x];
                o[x][0][0] = 1.0;
                for (int i = 0; i < LA; ++i) o[x][i+1][0] = PA * o[x][i][0] + (i > 0 ? i * hg * o[x][i > 0 ? i-1 : 0][0] : 0.0);
                for (int j = 0; j < LB; ++j)
                    for (int i = 0; i <= LA; ++i)
                        o[x][i][j+1] = PB * o[x][i][j] + (i > 0 ? i * hg * o[x][i > 0 ? i-1 : 0][j] : 0.0)
                                     + (j > 0 ? j * hg * o[x][i][j > 0 ? j-1 : 0] : 0.0);
            }
            for (int cb = 0; cb < CB; ++cb) {
                int bx, by, bz;
                d_cart_pow(LB, cb, bx, by, bz);
                for (int ca = 0; ca < CA; ++ca) {
                    int ax, ay, az;
                    d_cart_pow(LA, ca, ax, ay, az);
                    const double v = fac * o[0][ax][bx] * o[1][ay][by] * o[2][az][bz];
                    sc[ca + CA*cb] += v;
                    if constexpr (PBC) hc[ca + CA*cb] += h * v;
                }
            }
        }
    if constexpr (!PBC) break;
    }
    for (int j = 0; j < 2*LB + 1; ++j)
        for (int i = 0; i < 2*LA + 1; ++i) {
            double v = 0.0, hv = 0.0;
            const int kc = LA < 2 && LB < 2 ? (LA == 1 ? (i + 1) % 3 : 0) + CA * (LB == 1 ? (j + 1) % 3 : 0) : 0;   // p order y, z, x
            if (LA < 2 && LB < 2)
                v = sc[kc];
            else
                for (int cb = 0; cb < CB; ++cb)
                    for (int ca = 0; ca < CA; ++ca) v += d_sph_cart_coeff(LA, i, ca) * d_sph_cart_coeff(LB, j, cb) * sc[ca + CA*cb];
            if constexpr (PBC) hv = hc[kc]; else hv = h * v;
            const size_t mu = mu0 + i, nu = nu0 + j;
            size_t e = mu + nu * n, et = nu + mu * n;
            if (colptr) { e = static_cast<size_t>(colptr[nu] + (e0 - colptr[nu0]) + i); et = static_cast<size_t>(perm[e]); }
            S[e] = S[et] = v;
            H0[e] = H0[et] = hv;
        }
}

/**
 * Dipole and quadrupole integrals of the shell pairs between different atoms (Claude Generated, Dec 2026), the quantities of
 * k_multipole_ints / k_multipole_ints_sp. The moments are taken about atom B directly, where a power of r only raises the angular
 * momentum of b; the transposed element (origin A) follows with r_A = r_B + dR:
 *     D_A = D_B + dR S,  Q_A(ij) = Q_B(ij) + dR_i D_B(j) + dR_j D_B(i) + dR_i dR_j S.
 * stride: distance of two components in dp and qp (MP_STRIDE, 1 = the components of a pair side by side, see d_mp_at; n^2 for dense matrices). One work item per pair and function of B: with
 * all functions in one the ten sums of each function pair do not fit into the registers.
 */
__device__ __forceinline__ void d_mp_store(double* __restrict__ dp, double* __restrict__ qp, size_t stride, size_t e, const double* d,
                                           const double* q, bool more = false)   // more: a further image, added
{
    const size_t e3 = stride == 1 ? 3 * e : e, e6 = stride == 1 ? 6 * e : e;
    for (int k = 0; k < 3; ++k) dp[k * stride + e3] = more ? dp[k * stride + e3] + d[k] : d[k];
    const double tr = 0.5 * (q[0] + q[2] + q[5]);
    for (int k = 0; k < 6; ++k) {
        const double v = 1.5 * q[k] - (k == 0 || k == 2 || k == 5 ? tr : 0.0);
        qp[k * stride + e6] = more ? qp[k * stride + e6] + v : v;
    }
}

template <int LA, int LB, bool PBC>
__global__ void k_multipole_ints_shellpair(
    int npair, int n, int sparse, size_t stride, const int* __restrict__ pair, const int* __restrict__ row, const int* __restrict__ col,
    const int* __restrict__ colptr, const int* __restrict__ perm, const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off, const double* __restrict__ prim_alpha,
    const double* __restrict__ prim_coeff, const double* __restrict__ xyz,
    double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2, double* __restrict__ dp, double* __restrict__ qp)
{
    const int item = blockIdx.x * blockDim.x + threadIdx.x, t = item / (2*LB + 1), j = item % (2*LB + 1);   // the functions of a pair side by side: near memory
    if (t >= npair) return;
    const int e0 = pair[t], mu0 = sparse ? row[e0] : e0 % n, nu0 = sparse ? col[e0] : e0 / n;
    const int len = sparse ? colptr[nu0 + 1] - colptr[nu0] : n;
    const int iat = ao2at[mu0], jat = ao2at[nu0], isha = ao2sh[mu0], ishb = ao2sh[nu0];
    double dR[3] = { xyz[3*jat] - xyz[3*iat], xyz[3*jat+1] - xyz[3*iat+1], xyz[3*jat+2] - xyz[3*iat+2] }, d0[3];
    double r2 = dR[0]*dR[0] + dR[1]*dR[1] + dR[2]*dR[2];
    if constexpr (PBC) d_minimum_image(xyz, iat, jat, Lx, Ly, Lz, d0);
    int im = 0;
    bool more = false;
    for (;; more = true) {   // the images of B, once without a cell
    if constexpr (PBC) if (!d_next_image(im, ntr, d0, trans, cut2, dR, r2)) break;

    constexpr int CA = (LA + 1)*(LA + 2)/2, CB = (LB + 1)*(LB + 2)/2;
    double m[CA][10];   // 1, x, y, z, xx, xy, yy, xz, yz, zz about B, for function j of B
    for (int k = 0; k < CA; ++k)
        for (int c = 0; c < 10; ++c) m[k][c] = 0.0;
    const double *aa = prim_alpha + sh_prim_off[isha], *ca_ = prim_coeff + sh_prim_off[isha];
    const double *ab = prim_alpha + sh_prim_off[ishb], *cb_ = prim_coeff + sh_prim_off[ishb];
    const int npa = sh_nprim[isha], npb = sh_nprim[ishb];
    for (int ip = 0; ip < npa; ++ip)
        for (int jp = 0; jp < npb; ++jp) {
            const double ai = aa[ip], aj = ab[jp], ig = 1.0 / (ai + aj), h = 0.5 * ig, ex = ai * aj * ig * r2;
            if (ex > PRIM_EXP_MAX) continue;
            const double pg = 3.14159265358979323846 * ig;
            const double fac = ca_[ip] * cb_[jp] * pg * sqrt(pg) * exp(-ex);
            double o[3][LA + 1][LB + 3];
            for (int x = 0; x < 3; ++x) {
                const double PA = aj * ig * dR[x], PB = -ai * ig * dR[x];
                o[x][0][0] = 1.0;
                for (int i = 0; i < LA; ++i) o[x][i+1][0] = PA * o[x][i][0] + (i > 0 ? i * h * o[x][i > 0 ? i-1 : 0][0] : 0.0);
                for (int j = 0; j < LB + 2; ++j)
                    for (int i = 0; i <= LA; ++i)
                        o[x][i][j+1] = PB * o[x][i][j] + (i > 0 ? i * h * o[x][i > 0 ? i-1 : 0][j] : 0.0)
                                     + (j > 0 ? j * h * o[x][i][j > 0 ? j-1 : 0] : 0.0);
            }
            for (int cb = 0; cb < CB; ++cb) {
                const double tb = LB < 2 ? (cb == (LB == 1 ? (j + 1) % 3 : 0) ? 1.0 : 0.0) : d_sph_cart_coeff(LB, j, cb);   // p order y, z, x
                if (tb == 0.0) continue;
                const double ft = fac * tb;
                int bx, by, bz;
                d_cart_pow(LB, cb, bx, by, bz);
                for (int ca = 0; ca < CA; ++ca) {
                    int ax, ay, az;
                    d_cart_pow(LA, ca, ax, ay, az);
                    const double *X = &o[0][ax][bx], *Y = &o[1][ay][by], *Z = &o[2][az][bz];
                    double* v = m[ca];
                    const double fz = ft * Z[0], x0 = X[0] * fz, y0 = Y[0] * fz, xy = ft * X[0] * Y[0];
                    v[0] += x0 * Y[0]; v[1] += X[1] * y0; v[2] += x0 * Y[1]; v[3] += xy * Z[1];
                    v[4] += X[2] * y0; v[5] += X[1] * Y[1] * fz; v[6] += x0 * Y[2];
                    v[7] += ft * X[1] * Y[0] * Z[1]; v[8] += ft * X[0] * Y[1] * Z[1]; v[9] += xy * Z[2];
                }
            }
        }
    for (int i = 0; i < 2*LA + 1; ++i) {
            double v[10];
            for (int c = 0; c < 10; ++c) {
                if (LA < 2) v[c] = m[LA == 1 ? (i + 1) % 3 : 0][c];
                else {
                    v[c] = 0.0;
                    for (int ca = 0; ca < CA; ++ca) v[c] += d_sph_cart_coeff(LA, i, ca) * m[ca][c];
                }
            }
            const size_t e = static_cast<size_t>(e0) + i + static_cast<size_t>(j) * len;
            const size_t et = sparse ? static_cast<size_t>(perm[e]) : static_cast<size_t>(nu0 + j) + static_cast<size_t>(mu0 + i) * n;
            d_mp_store(dp, qp, stride, e, v + 1, v + 4, more);
            const double x = dR[0], y = dR[1], z = dR[2], S = v[0];
            const double d[3] = { v[1] + x*S, v[2] + y*S, v[3] + z*S };
            const double q[6] = { v[4] + x*(2.0*v[1] + x*S), v[5] + x*v[2] + y*v[1] + x*y*S, v[6] + y*(2.0*v[2] + y*S),
                                  v[7] + x*v[3] + z*v[1] + x*z*S, v[8] + y*v[3] + z*v[2] + y*z*S, v[9] + z*(2.0*v[3] + z*S) };
            d_mp_store(dp, qp, stride, et, d, q, more);
        }
    if constexpr (!PBC) break;
    }
}

/**
 * H0/Pulay gradient by shell pairs (Claude Generated, Dec 2026). Same sum as d_grad_h0_pulay_pair, other order of the work.
 *
 * All terms with an integral derivative are d/dA of one integral per shell pair. With r = position relative to atom B, dR = B - A,
 * u = 1.5 v_qp(A) - 0.5 tr v_qp(A) and Q(v) the traceless transform:
 *     sum_ab <a| w_ab - P_ab (c.r + r q r) |b>,
 *     w_ab = 2 P h_av - 2 W - P (v_a + v_b) - P (dR.v_dp(A) + dR u dR),
 *     c    = v_dp(A) + v_dp(B) + 2 u dR (off-diagonal elements of u stored once),  q = Q(v_qp(A) + v_qp(B)).
 * The weights are contracted first; a power of r at B only raises the angular momentum of b. One exponential and three small
 * tables of 1-D overlaps (Obara-Saika) per primitive pair then serve all functions of both shells.
 * The rest needs no derivative: it holds sum P S and the first moments sum P <a| r |b>.
 *
 * pair[]: storage index of S and H0 of the first function pair of each shell pair. Function pair (i, j) is at
 * pair + i + j * stride with the column length as stride: n for a dense matrix, else the length of the pattern column (the
 * pattern consists of whole atom blocks). P and W are dense (pw_dense) or stored like S.
 * CELL 1: sum over the images of B (d_next_image), dense P, lower triangle of W, sum P S of each image from the primitives, s and p
 * shells only. CELL 2: also the virial G (x) dR in vir, nine numbers per atom.
 */
template <int LA, int LB, int MP, int CELL>
__global__ void k_grad_h0_shellpair(
    int npair, int n, int sparse, int pw_dense, const int* __restrict__ pair, const int* __restrict__ row, const int* __restrict__ col,
    const int* __restrict__ colptr, const double* __restrict__ Ssp, const double* __restrict__ H0sp,
    const double* __restrict__ Psp, const double* __restrict__ Wsp, int is_gfn2,
    const int* __restrict__ ao2sh, const int* __restrict__ ao2at, const int* __restrict__ sh_nprim,
    const int* __restrict__ sh_prim_off, const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const double* __restrict__ kcn,
    const int* __restrict__ valence, const int* __restrict__ z, const double* __restrict__ se,
    const double* __restrict__ xyz, const double* __restrict__ v_ao, const double* __restrict__ v_dp,
    const double* __restrict__ v_qp, double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2,
    double* __restrict__ vir, double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= npair) return;
    const int e0 = pair[t], mu0 = sparse ? row[e0] : e0 % n, nu0 = sparse ? col[e0] : e0 / n;
    const int len = sparse ? colptr[nu0 + 1] - colptr[nu0] : n;
    const int p0 = pw_dense ? mu0 + nu0 * n : e0, plen = pw_dense ? n : len;
    const int iat = ao2at[mu0], jat = ao2at[nu0], isha = ao2sh[mu0], ishb = ao2sh[nu0];
    const int zi = z[iat], zj = z[jat];
    const double hs = d_h0_shell_scale(is_gfn2, zi, zj, LA, LB, valence[isha], valence[ishb], sh_zeta[isha], sh_zeta[ishb]);
    double dR[3], r2, d0[3], sumG[3] = {0.0, 0.0, 0.0}, cn = 0.0, V[CELL == 2 ? 9 : 1];
    if constexpr (CELL) d_minimum_image(xyz, iat, jat, Lx, Ly, Lz, d0);
    if constexpr (CELL == 2) for (int k = 0; k < 9; ++k) V[k] = 0.0;
    for (int im = 0;;) {
    if constexpr (CELL) {
        if (!d_next_image(im, ntr, d0, trans, cut2, dR, r2)) break;
    } else {
        for (int k = 0; k < 3; ++k) dR[k] = xyz[3*jat+k] - xyz[3*iat+k];
        r2 = dR[0]*dR[0] + dR[1]*dR[1] + dR[2]*dR[2];
        if (r2 < 1.0e-12) return;
    }
    const double rr = sqrt(sqrt(r2) / (c_atomic_rad[zi-1] + c_atomic_rad[zj-1]));
    const double pi_a = 1.0 + shpoly[isha] * rr, pi_b = 1.0 + shpoly[ishb] * rr;
    const double h_factor = hs * pi_a * pi_b;
    const double h_av = 0.5 * (se[isha] + se[ishb]) * h_factor;

    // potentials of the atom pair; quadrupole order xx, xy, yy, xz, yz, zz
    double cS = 0.0, c[3] = {0.0, 0.0, 0.0}, q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, u[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (MP) {
        const double *di = v_dp + 3*iat, *dj = v_dp + 3*jat, *qi = v_qp + 6*iat, *qj = v_qp + 6*jat;
        const double ti = 0.5 * (qi[0] + qi[2] + qi[5]), tj = 0.5 * (qj[0] + qj[2] + qj[5]);
        for (int k = 0; k < 6; ++k) {
            const bool diag = k == 0 || k == 2 || k == 5;
            u[k] = 1.5 * qi[k] - (diag ? ti : 0.0);
            q[k] = u[k] + 1.5 * qj[k] - (diag ? tj : 0.0);
        }
        const double ux = 2.0*u[0]*dR[0] + u[1]*dR[1] + u[3]*dR[2];
        const double uy = u[1]*dR[0] + 2.0*u[2]*dR[1] + u[4]*dR[2];
        const double uz = u[3]*dR[0] + u[4]*dR[1] + 2.0*u[5]*dR[2];
        cS = dR[0]*di[0] + dR[1]*di[1] + dR[2]*di[2] + 0.5 * (dR[0]*ux + dR[1]*uy + dR[2]*uz);
        c[0] = di[0] + dj[0] + ux; c[1] = di[1] + dj[1] + uy; c[2] = di[2] + dj[2] + uz;
    }

    // weights of the spherical functions, contracted to Cartesian ones
    constexpr int NA = 2*LA + 1, NB = 2*LB + 1;
    constexpr int CA = (LA + 1)*(LA + 2)/2, CB = (LB + 1)*(LB + 2)/2;
    double w[CA*CB], p[CA*CB];
    for (int k = 0; k < CA*CB; ++k) w[k] = p[k] = 0.0;
    double sumPS = 0.0, sumPH = 0.0;
    for (int j = 0; j < NB; ++j)
        for (int i = 0; i < NA; ++i) {
            const int e = e0 + i + j*len, ep = p0 + i + j*plen;
            const double P = Psp[ep];
            if constexpr (!CELL) {
                sumPS += P * Ssp[e];
                sumPH += P * H0sp[e];
            }
            const double ws = P * (2.0*h_av - v_ao[mu0 + i] - v_ao[nu0 + j] - cS) - 2.0*Wsp[CELL ? (nu0 + j) + (mu0 + i) * n : ep];
            if (LA < 2 && LB < 2) {
                const int k = (LA == 1 ? (i + 1) % 3 : 0) + CA * (LB == 1 ? (j + 1) % 3 : 0);   // p order y, z, x
                w[k] = ws;
                p[k] = -P;
            } else {
                for (int cb = 0; cb < CB; ++cb) {
                    const double tb = d_sph_cart_coeff(LB, j, cb);
                    if (tb == 0.0) continue;
                    for (int ca = 0; ca < CA; ++ca) {
                        const double tt = tb * d_sph_cart_coeff(LA, i, ca);
                        w[ca + CA*cb] += tt * ws;
                        p[ca + CA*cb] -= tt * P;
                    }
                }
            }
        }

    double G[3] = {0.0, 0.0, 0.0}, D[3] = {0.0, 0.0, 0.0};   // D = -sum P <a| r |b>
    const double *aa = prim_alpha + sh_prim_off[isha], *ca_ = prim_coeff + sh_prim_off[isha];
    const double *ab = prim_alpha + sh_prim_off[ishb], *cb_ = prim_coeff + sh_prim_off[ishb];
    const int npa = sh_nprim[isha], npb = sh_nprim[ishb];
    constexpr int TB = LB + 1 + (MP ? 2 : 0);   // powers at B
    for (int ip = 0; ip < npa; ++ip)
        for (int jp = 0; jp < npb; ++jp) {
            const double ai = aa[ip], aj = ab[jp], ig = 1.0 / (ai + aj), h = 0.5 * ig, ex = ai * aj * ig * r2;
            if (ex > PRIM_EXP_MAX) continue;
            const double pg = 3.14159265358979323846 * ig;
            const double fac = ca_[ip] * cb_[jp] * pg * sqrt(pg) * exp(-ex);
            double o[3][LA + 2][TB], d[3][LA + 1][TB];   // overlaps and their derivatives with respect to A
            for (int x = 0; x < 3; ++x) {
                const double PA = aj * ig * dR[x], PB = -ai * ig * dR[x];
                o[x][0][0] = 1.0;
                for (int i = 0; i <= LA; ++i) o[x][i+1][0] = PA * o[x][i][0] + (i > 0 ? i * h * o[x][i > 0 ? i-1 : 0][0] : 0.0);
                for (int j = 0; j + 1 < TB; ++j)
                    for (int i = 0; i <= LA + 1; ++i)
                        o[x][i][j+1] = PB * o[x][i][j] + (i > 0 ? i * h * o[x][i > 0 ? i-1 : 0][j] : 0.0)
                                     + (j > 0 ? j * h * o[x][i][j > 0 ? j-1 : 0] : 0.0);
                for (int i = 0; i <= LA; ++i)
                    for (int j = 0; j < TB; ++j) d[x][i][j] = 2.0*ai * o[x][i+1][j] - (i > 0 ? i * o[x][i > 0 ? i-1 : 0][j] : 0.0);
            }
            double s0 = 0.0, g0 = 0.0, g1 = 0.0, g2 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
            for (int cb = 0; cb < CB; ++cb) {
                int bx, by, bz;
                d_cart_pow(LB, cb, bx, by, bz);
                for (int ca = 0; ca < CA; ++ca) {
                    int ax, ay, az;
                    d_cart_pow(LA, ca, ax, ay, az);
                    const double W = w[ca + CA*cb], Q = p[ca + CA*cb];
                    const double *X = &o[0][ax][bx], *Y = &o[1][ay][by], *Z = &o[2][az][bz];
                    const double *dX = &d[0][ax][bx], *dY = &d[1][ay][by], *dZ = &d[2][az][bz];
                    if constexpr (CELL) s0 -= Q * X[0] * Y[0] * Z[0];
                    if (!MP) {
                        g0 += W * dX[0] * Y[0] * Z[0];
                        g1 += W * X[0] * dY[0] * Z[0];
                        g2 += W * X[0] * Y[0] * dZ[0];
                    } else {
                        // polynomial in z for each power of x and y: x^0 y^0, y^1, y^2, x^1 y^0
                        const double z00 = W * Z[0] + Q * (c[2] * Z[1] + q[5] * Z[2]), z01 = Q * (c[1] * Z[0] + q[4] * Z[1]);
                        const double z10 = Q * (c[0] * Z[0] + q[3] * Z[1]), qz = Q * Z[0];
                        const double e00 = W * dZ[0] + Q * (c[2] * dZ[1] + q[5] * dZ[2]), e01 = Q * (c[1] * dZ[0] + q[4] * dZ[1]);
                        const double e10 = Q * (c[0] * dZ[0] + q[3] * dZ[1]), qe = Q * dZ[0];
                        const double x0 = Y[0] * z00 + Y[1] * z01 + Y[2] * q[2] * qz, x1 = Y[0] * z10 + Y[1] * q[1] * qz, x2 = Y[0] * q[0] * qz;
                        g0 += dX[0] * x0 + dX[1] * x1 + dX[2] * x2;
                        g1 += X[0] * (dY[0] * z00 + dY[1] * z01 + dY[2] * q[2] * qz) + X[1] * (dY[0] * z10 + dY[1] * q[1] * qz)
                            + X[2] * dY[0] * q[0] * qz;
                        g2 += X[0] * (Y[0] * e00 + Y[1] * e01 + Y[2] * q[2] * qe) + X[1] * (Y[0] * e10 + Y[1] * q[1] * qe)
                            + X[2] * Y[0] * q[0] * qe;
                        d0 += X[1] * Y[0] * qz;
                        d1 += X[0] * Y[1] * qz;
                        d2 += X[0] * Y[0] * Q * Z[1];
                    }
                }
            }
            if constexpr (CELL) sumPS += fac * s0;
            G[0] += fac * g0; G[1] += fac * g1; G[2] += fac * g2;
            D[0] += fac * d0; D[1] += fac * d1; D[2] += fac * d2;
        }

    // terms without an integral derivative: the origin B moves against A, and the shell polynomials
    if constexpr (CELL) sumPH = h_av * sumPS;
    const double shp = -2.0 * sumPH * (shpoly[isha] / pi_a + shpoly[ishb] / pi_b) * rr / (2.0 * r2);
    G[0] += shp * dR[0]; G[1] += shp * dR[1]; G[2] += shp * dR[2];
    if (MP) {
        const double *di = v_dp + 3*iat;
        const double b0 = sumPS * dR[0] - D[0], b1 = sumPS * dR[1] - D[1], b2 = sumPS * dR[2] - D[2];
        G[0] += sumPS * di[0] + 2.0*u[0]*b0 + u[1]*b1 + u[3]*b2;
        G[1] += sumPS * di[1] + u[1]*b0 + 2.0*u[2]*b1 + u[4]*b2;
        G[2] += sumPS * di[2] + u[3]*b0 + u[4]*b1 + 2.0*u[5]*b2;
    }
    for (int k = 0; k < 3; ++k) sumG[k] += G[k];
    cn += h_factor * sumPS;
    if constexpr (CELL == 2)
        for (int k = 0; k < 9; ++k) V[k] += G[k / 3] * dR[k % 3];
    if constexpr (!CELL) break;
    }
    for (int k = 0; k < 3; ++k) {
        gfix_add(&grad[3*iat + k], sumG[k]);
        gfix_add(&grad[3*jat + k], -sumG[k]);
    }
    gfix_add(&dEdcn[iat], -kcn[isha] * cn);
    gfix_add(&dEdcn[jat], -kcn[ishb] * cn);
    if constexpr (CELL == 2)
        for (int k = 0; k < 9; ++k) gfix_add(&vir[9*iat + k], V[k]);
}

// Section 3: isotropic Coulomb gradient. One thread per shell is, inner js<is.
//
// Point 5a (Claude Generated, Sep 2026): the only call site (computeGradient, below) always
// passes gexp=2.0 (xtb_coulomb.hpp:98, Klopman-Ohno kernel, both GFN1/GFN2 - the energy-side
// gamma-matrix kernel a few hundred lines up already hardcodes the same 2.0 for the same
// reason). The general path costs 4 FP64 pow() per shell pair; on this card (Ampere-class)
// FP64 transcendentals run at a fraction of the FP64 add/mul rate, so this loop was
// essentially the whole measured 234 ms Coulomb-gradient phase on polymer_2x (7320 atoms).
//
// For gexp==2 exactly, let X = r^2 + gam_bar^-2, so gamma = X^(-1/2). The code's "dgamma_dr"
// is actually d(gamma)/dr * (1/r) (that 1/r is what lets grad += force*dx work directly on
// the raw coordinate difference, no separate normalisation below) - algebraically
// dgamma/dr * (1/r) = -r^(gexp-2)*gamma^(gexp+1), and r^(gexp-2) = r^0 = 1 identically for
// gexp=2, leaving -gamma^3 with no r-dependence left to evaluate at all. Verified against the
// general formula symbolically (both reduce to the same closed form) and numerically at
// several (r, gam_bar) points before wiring in. NOT bit-identical to the general path -
// gamma*gamma*gamma rounds one ULP differently than pow(gamma,3.0) at some inputs - see the
// noise-floor/validation numbers in the report; treat this the same way the shell-pair-blocked
// integral kernels' FMA-contraction note is treated (docs/SQM_PERFORMANCE.md).
__global__ void k_grad_coulomb(int nsh, int is_gfn2, const int* __restrict__ sh2at,
                               const double* __restrict__ g, const double* __restrict__ q_sh,
                               const double* __restrict__ xyz, double gexp, double* __restrict__ grad)
{
    const int is = blockIdx.x * blockDim.x + threadIdx.x;
    if (is >= nsh) return;
    const int iat = sh2at[is];
    const bool fast_gexp2 = (gexp == 2.0);
    for (int js = 0; js < is; ++js) {
        const int jat = sh2at[js];
        if (iat == jat) continue;
        const double dx = xyz[3*iat+0] - xyz[3*jat+0];
        const double dy = xyz[3*iat+1] - xyz[3*jat+1];
        const double dz = xyz[3*iat+2] - xyz[3*jat+2];
        const double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 < 1.0e-12) continue;
        const double gam_bar = d_coulomb_average(g[is], g[js], is_gfn2 != 0);
        double dgamma_dr;
        if (fast_gexp2) {
            const double gamma = 1.0 / sqrt(r2 + 1.0 / (gam_bar * gam_bar));
            dgamma_dr = -(gamma * gamma * gamma);
        } else {
            const double r1 = sqrt(r2);
            const double gamma = pow(pow(r1, gexp) + pow(gam_bar, -gexp), -1.0 / gexp);
            dgamma_dr = -pow(r1, gexp - 2.0) * pow(gamma, gexp + 1.0);
        }
        const double force = q_sh[is] * q_sh[js] * dgamma_dr;
        gfix_add(&grad[3*iat+0], force*dx); gfix_add(&grad[3*jat+0], -force*dx);
        gfix_add(&grad[3*iat+1], force*dy); gfix_add(&grad[3*jat+1], -force*dy);
        gfix_add(&grad[3*iat+2], force*dz); gfix_add(&grad[3*jat+2], -force*dz);
    }
}

// ---- Device kernels (Stage 2 resident SCF) -------------------------------
// All matrices column-major n×n: element (i,j) at index i + j*n.

// F = H0 − ½·S·(v_ao(i) + v_ao(j))   (GFN1 isotropic Fock; H0, S symmetric).
__global__ void k_build_fock_iso(double* F, const double* H0, const double* S,
                                 const double* vao, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y * blockDim.y + threadIdx.y;
    if (i < n && j < n) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        F[idx] = H0[idx] - 0.5 * S[idx] * (vao[i] + vao[j]);
    }
}

// FP64↔FP32 element-wise conversion (mixed-precision eigensolve).
__global__ void k_d2f(const double* __restrict__ in, float* __restrict__ out, size_t n)
{
    const size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) out[i] = static_cast<float>(in[i]);
}
// Claude Generated (Sep 2026): deterministic pseudo-random probe vector and elementwise scale,
// used by verifyDistributedFp32() to check that a distributed eigensolve really returned
// eigenpairs of the matrix it was given.
__global__ void k_probe_fill(float* __restrict__ v, int n, unsigned seed)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    unsigned h = seed ^ (static_cast<unsigned>(i) * 2654435761u);
    h ^= h >> 13; h *= 1274126177u; h ^= h >> 16;
    v[i] = (static_cast<float>(h & 0xFFFFFu) / 524288.0f) - 1.0f;   // in [-1, 1)
}

__global__ void k_scale_by(float* __restrict__ x, const float* __restrict__ s, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) x[i] *= s[i];
}

__global__ void k_probe_filld(double* __restrict__ v, int n, unsigned seed)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    unsigned h = seed ^ (static_cast<unsigned>(i) * 2654435761u);
    h ^= h >> 13; h *= 1274126177u; h ^= h >> 16;
    v[i] = (static_cast<double>(h & 0xFFFFFu) / 524288.0) - 1.0;
}

__global__ void k_scale_byd(double* __restrict__ x, const double* __restrict__ s, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) x[i] *= s[i];
}

__global__ void k_f2d(const float* __restrict__ in, double* __restrict__ out, size_t n)
{
    const size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) out[i] = static_cast<double>(in[i]);
}

// Scale the leading ncol columns of C by the occupation: Cw(:,k) = occ[k]·C(:,k).
__global__ void k_scale_cols(double* Cw, const double* C, const double* occ,
                             int n, int ncol)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int k = blockIdx.y * blockDim.y + threadIdx.y;
    if (i < n && k < ncol) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(k) * n;
        Cw[idx] = C[idx] * occ[k];
    }
}

// Claude Generated (Oct 2026, C2): Cs(:,k) = sqrt(occ[k])·C(:,k) for the syrk density (occupations are >= 0).
__global__ void k_scale_cols_sqrt(double* Cs, const double* C, const double* occ, int n, int ncol)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int k = blockIdx.y * blockDim.y + threadIdx.y;
    if (i < n && k < ncol) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(k) * n;
        Cs[idx] = C[idx] * sqrt(fmax(occ[k], 0.0));
    }
}
// Copy the lower triangle of the column-major n x n matrix P onto its upper triangle.
__global__ void k_mirror_lower(double* P, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;   // row
    const int j = blockIdx.y * blockDim.y + threadIdx.y;   // column
    if (i < n && j < n && i < j) P[static_cast<size_t>(i) + static_cast<size_t>(j) * n] = P[static_cast<size_t>(j) + static_cast<size_t>(i) * n];
}

// Mulliken AO populations pop(μ) = Σ_ν P(μ,ν)·S(μ,ν)  (S symmetric → = Σ P_μν S_νμ).
__global__ void k_pop_ao(double* pop, const double* P, const double* S, int n)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu < n) {
        double s = 0.0;
        for (int nu = 0; nu < n; ++nu) {
            const size_t idx = static_cast<size_t>(mu) + static_cast<size_t>(nu) * n;
            s += P[idx] * S[idx];
        }
        pop[mu] = s;
    }
}

// GFN2 anisotropic Fock contribution (mirrors the multipole branch of XTB::buildFock):
//   F(μ,ν) −= ½·[ Σ_k dp_int[k](μ,ν)·v_dp(k,jat) + dp_int[k](ν,μ)·v_dp(k,iat)
//              + Σ_k qp_int[k](μ,ν)·v_qp(k,jat) + qp_int[k](ν,μ)·v_qp(k,iat) ]
// with iat=ao2at[μ], jat=ao2at[ν]. dp_int contiguous 3·nn, qp_int 6·nn (col-major).
__global__ void k_add_fock_multipole(double* F, const double* dp_int, const double* qp_int,
                                     const double* v_dp, const double* v_qp,
                                     const int* ao2at, int n)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    if (mu < n && nu < n) {
        const size_t nn  = static_cast<size_t>(n) * static_cast<size_t>(n);
        const size_t mn  = static_cast<size_t>(mu) + static_cast<size_t>(nu) * n; // (μ,ν)
        const size_t nm  = static_cast<size_t>(nu) + static_cast<size_t>(mu) * n; // (ν,μ)
        const int iat = ao2at[mu];
        const int jat = ao2at[nu];
        double dd = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double* dk = dp_int + static_cast<size_t>(k) * nn;
            dd += dk[mn] * v_dp[k + jat * 3] + dk[nm] * v_dp[k + iat * 3];
        }
        double qq = 0.0;
        for (int k = 0; k < 6; ++k) {
            const double* qk = qp_int + static_cast<size_t>(k) * nn;
            qq += qk[mn] * v_qp[k + jat * 6] + qk[nm] * v_qp[k + iat * 6];
        }
        F[mn] -= 0.5 * (dd + qq);
    }
}

// GFN2 atomic multipole moments (mirrors the multipole block of updatePopulations):
//   dp_at(k,iat) −= Σ_ν P(ν,μ)·dp_int[k](ν,μ)   summed over μ∈iat   (3×nat)
//   qp_at(k,iat) −= Σ_ν P(ν,μ)·qp_int[k](ν,μ)   summed over μ∈iat   (6×nat)
// One thread per μ; column-μ dot products, atomic-scattered into the owning atom.
// dp_at/qp_at must be zeroed before launch.
__global__ void k_multipole_moments(double* dp_at, double* qp_at,
                                    const double* P, const double* dp_int, const double* qp_int,
                                    const int* ao2at, int n, double* part = nullptr)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu < n) {
        const size_t nn   = static_cast<size_t>(n) * static_cast<size_t>(n);
        const size_t col  = static_cast<size_t>(mu) * n;   // start of column μ
        const int    iat  = ao2at[mu];
        for (int k = 0; k < 3; ++k) {
            const double* dk = dp_int + static_cast<size_t>(k) * nn + col;
            double acc = 0.0;
            for (int nu = 0; nu < n; ++nu) acc += P[col + nu] * dk[nu];
            if (part) part[static_cast<size_t>(mu) * 9 + k] = acc; else atomicAdd(&dp_at[k + iat * 3], -acc);
        }
        for (int k = 0; k < 6; ++k) {
            const double* qk = qp_int + static_cast<size_t>(k) * nn + col;
            double acc = 0.0;
            for (int nu = 0; nu < n; ++nu) acc += P[col + nu] * qk[nu];
            if (part) part[static_cast<size_t>(mu) * 9 + 3 + k] = acc; else atomicAdd(&qp_at[k + iat * 6], -acc);
        }
    }
}

// ====================================================================== *
//  Screened (sparse) AO-pair storage for S, H0 and the GFN2 multipole integrals.
//  Claude Generated (Sep 2026, large systems).
//
//  The Gaussian integrals decay as exp(-a_i a_j/(a_i+a_j) R^2) with the distance R of
//  the two atoms, so beyond a basis-derived cutoff every element of S, H0, dp_int and
//  qp_int is below 1e-20 and contributes nothing representable to the SCF. Storing only
//  the AO pairs of atom pairs within that cutoff turns eleven nao^2 matrices into eleven
//  nnz-length arrays (polymer_2x: 16 % of the pairs within 40 Bohr).
//
//  Layout: entry e is the AO pair (row[e], col[e]), ordered column-major (col ascending,
//  then row ascending) - the same order as the dense buffers - and colptr[mu] is the first
//  entry of column mu. perm[e] is the entry of the transposed pair (col[e], row[e]); the
//  atom-distance screen is symmetric, so it always exists. Every kernel below performs the
//  same arithmetic, in the same order, as its dense counterpart, so with nothing screened
//  away (forced mode on a small molecule) the results are identical to the dense path.
// ====================================================================== *

// values[e] = dense[row[e] + col[e]*n]
__global__ void k_sp_gather(const double* __restrict__ dense, const int* __restrict__ row,
                            const int* __restrict__ col, int n, int nnz, double* __restrict__ values)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    values[e] = dense[static_cast<size_t>(row[e]) + static_cast<size_t>(col[e]) * n];
}

// dense[row[e] + col[e]*n] = values[e]   (dense must be zeroed before)
__global__ void k_sp_scatter(const double* __restrict__ values, const int* __restrict__ row,
                             const int* __restrict__ col, int n, int nnz, double* __restrict__ dense)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    dense[static_cast<size_t>(row[e]) + static_cast<size_t>(col[e]) * n] = values[e];
}

// Sparse twin of k_multipole_ints: one thread per stored pair, S taken from the screened
// overlap values of the same entry. dp/qp are 3*nnz / 6*nnz, component k at k*nnz + e.
// Component k of w (3 or 6) of the stored pair e in the screened dipole and quadrupole integrals. Intel GPUs: the components of a pair
// lie side by side (the shell pair kernel writes them scattered; one cache line instead of nine), else one array per component.
#ifdef USE_SYCL
#define MP_STRIDE(nnz) static_cast<size_t>(1)     // d_mp_store: components side by side
#else
#define MP_STRIDE(nnz) static_cast<size_t>(nnz)   // one array per component
#endif
__host__ __device__ __forceinline__ size_t d_mp_at(int k, size_t ne, size_t e, int w)
{
#ifdef USE_SYCL   // same choice as MP_STRIDE
    return e * w + k;
#else
    return k * ne + e;
#endif
}

__global__ void k_multipole_ints_sp(
    int nnz, const int* __restrict__ row, const int* __restrict__ col,
    const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ iao_sh, const int* __restrict__ ang_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ xyz, const double* __restrict__ Ssp,
    double* __restrict__ dp_sp, double* __restrict__ qp_sp
    , int onsite_only   // leave out pairs of different atoms (k_multipole_ints_shellpair)
    )
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    if (onsite_only && ao2at[row[e]] != ao2at[col[e]]) return;
    const size_t ne = static_cast<size_t>(nnz);
    const size_t ee = static_cast<size_t>(e);
    const int mu = row[e], nu = col[e];

    const int isha = ao2sh[mu], iat = ao2at[mu];
    const int ishb = ao2sh[nu], jat = ao2at[nu];
    const int la = ang_sh[isha], lb = ang_sh[ishb];
    const int sa = mu - iao_sh[isha], sb = nu - iao_sh[ishb];
    const bool dpair = (la >= 2 || lb >= 2);

    for (int k = 0; k < 3; ++k) dp_sp[d_mp_at(k, ne, ee, 3)] = 0.0;
    for (int k = 0; k < 6; ++k) qp_sp[d_mp_at(k, ne, ee, 6)] = 0.0;

    const double* aA = prim_alpha + sh_prim_off[isha];
    const double* cA = prim_coeff + sh_prim_off[isha];
    const int npa = sh_nprim[isha];
    const double* aB = prim_alpha + sh_prim_off[ishb];
    const double* cB = prim_coeff + sh_prim_off[ishb];
    const int npb = sh_nprim[ishb];

    double Sx, D[3], Q[6];
    if (!dpair) {
        const int ta = d_ao_to_type(la, sa);
        const int tb = d_ao_to_type(lb, sb);
        if (ta < 0 || tb < 0) return;
        d_cgto_multipole(aA, cA, npa, aB, cB, npb,
                         xyz[3*iat+0], xyz[3*iat+1], xyz[3*iat+2],
                         xyz[3*jat+0], xyz[3*jat+1], xyz[3*jat+2], ta, tb, Sx, D, Q);
    } else {
        d_multipole_elem(la, sa, lb, sb, aA, cA, npa, aB, cB, npb,
                         xyz[3*iat+0], xyz[3*iat+1], xyz[3*iat+2],
                         xyz[3*jat+0], xyz[3*jat+1], xyz[3*jat+2], Sx, D, Q);
    }

    const double Rx = xyz[3*jat+0], Ry = xyz[3*jat+1], Rz = xyz[3*jat+2];
    const double Smn = (mu == nu) ? Sx : Ssp[e];   // Nov 2026 (#47): diagonal from the same CGTO evaluation
    const double dx = D[0], dy = D[1], dz = D[2];
    dp_sp[d_mp_at(0, ne, ee, 3)] = dx - Rx * Smn;
    dp_sp[d_mp_at(1, ne, ee, 3)] = dy - Ry * Smn;
    dp_sp[d_mp_at(2, ne, ee, 3)] = dz - Rz * Smn;

    const double qxx = Q[0] - 2*Rx*dx + Rx*Rx*Smn;
    const double qxy = Q[1] - Rx*dy - Ry*dx + Rx*Ry*Smn;
    const double qyy = Q[2] - 2*Ry*dy + Ry*Ry*Smn;
    const double qxz = Q[3] - Rx*dz - Rz*dx + Rx*Rz*Smn;
    const double qyz = Q[4] - Ry*dz - Rz*dy + Ry*Rz*Smn;
    const double qzz = Q[5] - 2*Rz*dz + Rz*Rz*Smn;
    const double tr = 0.5 * (qxx + qyy + qzz);
    qp_sp[d_mp_at(0, ne, ee, 6)] = 1.5 * qxx - tr;
    qp_sp[d_mp_at(1, ne, ee, 6)] = 1.5 * qxy;
    qp_sp[d_mp_at(2, ne, ee, 6)] = 1.5 * qyy - tr;
    qp_sp[d_mp_at(3, ne, ee, 6)] = 1.5 * qxz;
    qp_sp[d_mp_at(4, ne, ee, 6)] = 1.5 * qyz;
    qp_sp[d_mp_at(5, ne, ee, 6)] = 1.5 * qzz - tr;
}

// Sparse twin of k_build_fock_iso (+ optional k_add_fock_multipole): F must be zeroed first.
// F(mu,nu) = H0 - 1/2 S (v_mu + v_nu) - 1/2 [dp/qp(mu,nu).v(jat) + dp/qp(nu,mu).v(iat)].
__global__ void k_build_fock_sp(double* __restrict__ F, int n, int nnz,
                                const int* __restrict__ row, const int* __restrict__ col,
                                const int* __restrict__ perm,
                                const double* __restrict__ H0sp, const double* __restrict__ Ssp,
                                const double* __restrict__ vao,
                                const double* __restrict__ dp_sp, const double* __restrict__ qp_sp,
                                const double* __restrict__ v_dp, const double* __restrict__ v_qp,
                                const int* __restrict__ ao2at)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    const int mu = row[e], nu = col[e];
    const size_t mn = n > 0 ? static_cast<size_t>(mu) + static_cast<size_t>(nu) * n : static_cast<size_t>(e);   // n = 0: F on the stored entries
    double f = H0sp[e] - 0.5 * Ssp[e] * (vao[mu] + vao[nu]);
    if (dp_sp) {
        const size_t ne = static_cast<size_t>(nnz);
        const size_t em = static_cast<size_t>(e), et = static_cast<size_t>(perm[e]);
        const int iat = ao2at[mu], jat = ao2at[nu];
        double dd = 0.0;
        for (int k = 0; k < 3; ++k) {
            dd += dp_sp[d_mp_at(k, ne, em, 3)] * v_dp[k + jat * 3] + dp_sp[d_mp_at(k, ne, et, 3)] * v_dp[k + iat * 3];
        }
        double qq = 0.0;
        for (int k = 0; k < 6; ++k) {
            qq += qp_sp[d_mp_at(k, ne, em, 6)] * v_qp[k + jat * 6] + qp_sp[d_mp_at(k, ne, et, 6)] * v_qp[k + iat * 6];
        }
        f -= 0.5 * (dd + qq);
    }
    F[mn] = f;
}

// Sparse twin of k_pop_ao: pop(mu) = sum_nu P(mu,nu) S(mu,nu), nu ascending. Column mu of
// the pattern lists exactly the nu with S(nu,mu) stored; S(mu,nu) is at perm[e].
__global__ void k_pop_ao_sp(double* __restrict__ pop, const double* __restrict__ P,
                            const double* __restrict__ Ssp, const int* __restrict__ row,
                            const int* __restrict__ colptr, const int* __restrict__ perm, int n)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= n) return;
    double s = 0.0;
    for (int e = colptr[mu]; e < colptr[mu + 1]; ++e) {
        const size_t idx = static_cast<size_t>(mu) + static_cast<size_t>(row[e]) * n;
        s += P[idx] * Ssp[perm[e]];
    }
    pop[mu] = s;
}

// Sparse twin of k_multipole_moments (column mu, rows ascending).
__global__ void k_multipole_moments_sp(double* dp_at, double* qp_at, const double* __restrict__ P,
                                       const double* __restrict__ dp_sp, const double* __restrict__ qp_sp,
                                       const int* __restrict__ row, const int* __restrict__ colptr,
                                       const int* __restrict__ ao2at, int n, int nnz, double* part = nullptr)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= n) return;
    const size_t ne  = static_cast<size_t>(nnz);
    const size_t col = static_cast<size_t>(mu) * n;
    const int iat = ao2at[mu];
    for (int k = 0; k < 3; ++k) {
        double acc = 0.0;
        for (int e = colptr[mu]; e < colptr[mu + 1]; ++e) acc += P[col + row[e]] * dp_sp[d_mp_at(k, ne, e, 3)];
        if (part) part[static_cast<size_t>(mu) * 9 + k] = acc; else atomicAdd(&dp_at[k + iat * 3], -acc);
    }
    for (int k = 0; k < 6; ++k) {
        double acc = 0.0;
        for (int e = colptr[mu]; e < colptr[mu + 1]; ++e) acc += P[col + row[e]] * qp_sp[d_mp_at(k, ne, e, 6)];
        if (part) part[static_cast<size_t>(mu) * 9 + 3 + k] = acc; else atomicAdd(&qp_at[k + iat * 6], -acc);
    }
}

// Density on the screened pattern only (Claude Generated, Sep 2026). Populations, multipole
// moments and the band energy read P exclusively at stored pairs, so the SCF loop never needs
// the dense nao x nao product: P(row,col) = sum_k Cw(row,k) C(col,k) with Cw = C diag(occ),
// the same sum the dense GEMM P = Cw C^T performs for that element. polymer_2x: 6 % of the
// elements (the dense GEMM was 26 % of the SCF time) and no dense P buffer during the loop.
// (Kernel below; the one-thread-per-entry version without the symmetry was removed Oct 2026.)
// Symmetric variant (Claude Generated, Oct 2026): P(r,c) = P(c,r), and the screened pattern is
// symmetric (perm[e] = transposed entry). Only the entries with row <= col (up[]) are evaluated and
// both e and perm[e] are written, so every entry is written exactly once and the FMA count halves.
// P(c,r) is now the sum of Cw(r,k) C(c,k) instead of Cw(c,k) C(r,k): the same value up to FP64
// rounding (the two orders of the product differ in the last bit) and exactly symmetric.
__global__ void k_density_sp_sym(int nup, const int* __restrict__ up, const int* __restrict__ row,
                                 const int* __restrict__ col, const int* __restrict__ perm,
                                 const double* __restrict__ Cw, const double* __restrict__ C,
                                 int n, int ncol, double* __restrict__ Psp)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= nup) return;
    const int e = up[t];
    const size_t r = static_cast<size_t>(row[e]), c = static_cast<size_t>(col[e]);
    double acc = 0.0;
    for (int k = 0; k < ncol; ++k) {
        const size_t off = static_cast<size_t>(k) * n;
        acc += Cw[r + off] * C[c + off];
    }
    Psp[e] = acc;
    Psp[perm[e]] = acc;
}

#ifndef USE_SYCL
// Claude Generated (Dec 2026): the entries of k_density_sp_sym, computed in 4 x 4 tiles. One block holds DT_R rows of Cw
// for DT_KB columns in shared memory, each of its threads forms one tile P(r0..r0+3, c0..c0+3) = sum_k Cw(r,k) C(c,k) in
// registers and writes the stored entries of the tile. The whole tile is computed also where only part of it is stored.
constexpr int DT_R = 4, DT_KB = 64, DT_BS = 128;
__global__ void k_density_sp_tiles(const int* __restrict__ r0, const int* __restrict__ first, const int* __restrict__ count,
                                   const int* __restrict__ c0, const int* __restrict__ off, const int* __restrict__ ent,
                                   const unsigned char* __restrict__ loc, const int* __restrict__ perm,
                                   const double* __restrict__ Cw, const double* __restrict__ C, int n, int ncol,
                                   double* __restrict__ Psp)
{
    __shared__ double sA[DT_KB][DT_R];
    const int t = threadIdx.x, b = blockIdx.x;
    const bool busy = t < count[b];
    const int row = r0[b], tile = busy ? first[b] + t : 0, col = busy ? c0[tile] : 0;
    double s[DT_R * DT_R];
#pragma unroll
    for (int i = 0; i < DT_R * DT_R; ++i) s[i] = 0.0;
    for (int k0 = 0; k0 < ncol; k0 += DT_KB) {
        const int kn = min(DT_KB, ncol - k0);
        __syncthreads();
        for (int idx = t; idx < kn * DT_R; idx += DT_BS) {
            const int kk = idx / DT_R, i = idx % DT_R;
            sA[kk][i] = row + i < n ? Cw[row + i + static_cast<size_t>(k0 + kk) * n] : 0.0;
        }
        __syncthreads();
        if (!busy) continue;
        for (int kk = 0; kk < kn; ++kk) {
            const double* __restrict__ Ck = C + static_cast<size_t>(k0 + kk) * n;
            double bv[DT_R];
#pragma unroll
            for (int j = 0; j < DT_R; ++j) bv[j] = col + j < n ? Ck[col + j] : 0.0;
#pragma unroll
            for (int i = 0; i < DT_R; ++i) {
                const double av = sA[kk][i];
#pragma unroll
                for (int j = 0; j < DT_R; ++j) s[i * DT_R + j] += av * bv[j];
            }
        }
    }
    if (!busy) return;
    for (int j = off[tile]; j < off[tile + 1]; ++j) {
        const int e = ent[j];
        const double v = s[loc[j]];
        Psp[e] = v;
        Psp[perm[e]] = v;
    }
}

bool XtbGpuContext::Impl::patternDensityTiles(int n, int ncol, double* Psp)
{
    if (!tiles_ready) {
        const int nt = (n + DT_R - 1) / DT_R;
        std::vector<int> count(static_cast<size_t>(nt) * nt, 0);
        const size_t nnz = h_sp_row.size();
        auto key = [&](size_t e) { return static_cast<size_t>(h_sp_row[e] / DT_R) * nt + h_sp_col[e] / DT_R; };
        for (size_t e = 0; e < nnz; ++e)
            if (h_sp_row[e] <= h_sp_col[e]) ++count[key(e)];
        std::vector<int> tc, to(1, 0), tile_of(count.size(), -1), br, bf, bc;
        for (size_t k = 0; k < count.size(); ++k) {
            if (!count[k]) continue;
            const int row = static_cast<int>(k / nt) * DT_R, tile = static_cast<int>(tc.size());
            tile_of[k] = tile;
            if (br.empty() || br.back() != row || bc.back() == DT_BS) {
                br.push_back(row);
                bf.push_back(tile);
                bc.push_back(0);
            }
            ++bc.back();
            tc.push_back(static_cast<int>(k % nt) * DT_R);
            to.push_back(to.back() + count[k]);
        }
        std::vector<int> fill(to.begin(), to.end() - 1), ent(to.back());
        std::vector<unsigned char> loc(to.back());
        for (size_t e = 0; e < nnz; ++e) {
            if (h_sp_row[e] > h_sp_col[e]) continue;
            const int j = fill[tile_of[key(e)]]++;
            ent[j] = static_cast<int>(e);
            loc[j] = static_cast<unsigned char>((h_sp_row[e] % DT_R) * DT_R + h_sp_col[e] % DT_R);
        }
        ntiles = static_cast<int>(tc.size());
        ntile_blocks = static_cast<int>(br.size());
        if (ntiles == 0) return false;
        try {
            dTileR0.upload(br.data(), ntile_blocks, stream);
            dTileFirst.upload(bf.data(), ntile_blocks, stream);
            dTileCount.upload(bc.data(), ntile_blocks, stream);
            dTileC0.upload(tc.data(), ntiles, stream);
            dTileOff.upload(to.data(), ntiles + 1, stream);
            dTileEnt.upload(ent.data(), to.back(), stream);
            dTileLoc.upload(loc.data(), to.back(), stream);
        } catch (...) { return false; }
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;   // the host vectors end here
        if (const char* e = std::getenv("CURCUMA_GPU_DENSITY_TILES"); e && std::strcmp(e, "check") == 0)
            std::fprintf(stderr, "[density tiles] n %d, ncol %d: %d tiles, %.0f %% of their entries stored\n", n, ncol, ntiles,
                         100.0 * to.back() / (static_cast<double>(ntiles) * DT_R * DT_R));
        tiles_ready = true;
    }
    k_density_sp_tiles<<<ntile_blocks, DT_BS, 0, stream>>>(dTileR0.ptr, dTileFirst.ptr, dTileCount.ptr, dTileC0.ptr,
                                                           dTileOff.ptr, dTileEnt.ptr, dTileLoc.ptr, dSpPerm.ptr, dCw.ptr,
                                                           dC.ptr, n, ncol, Psp);
    return cudaGetLastError() == cudaSuccess;
}
#endif

// pop(mu) = sum_nu P(mu,nu) S(mu,nu) from pattern-only P (both at the transposed entry).
__global__ void k_pop_ao_spP(double* __restrict__ pop, const double* __restrict__ Psp,
                             const double* __restrict__ Ssp, const int* __restrict__ colptr,
                             const int* __restrict__ perm, int n)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= n) return;
    double s = 0.0;
    for (int e = colptr[mu]; e < colptr[mu + 1]; ++e) {
        const int t = perm[e];
        s += Psp[t] * Ssp[t];
    }
    pop[mu] = s;
}

// Multipole moments from pattern-only P: column mu, P(row,mu) = Psp[e].
__global__ void k_multipole_moments_spP(double* dp_at, double* qp_at, const double* __restrict__ Psp,
                                        const double* __restrict__ dp_sp, const double* __restrict__ qp_sp,
                                        const int* __restrict__ colptr, const int* __restrict__ ao2at,
                                        int n, int nnz, double* part = nullptr)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= n) return;
    const size_t ne = static_cast<size_t>(nnz);
    const int iat = ao2at[mu];
    for (int k = 0; k < 3; ++k) {
        double acc = 0.0;
        for (int e = colptr[mu]; e < colptr[mu + 1]; ++e) acc += Psp[e] * dp_sp[d_mp_at(k, ne, e, 3)];
        if (part) part[static_cast<size_t>(mu) * 9 + k] = acc; else atomicAdd(&dp_at[k + iat * 3], -acc);
    }
    for (int k = 0; k < 6; ++k) {
        double acc = 0.0;
        for (int e = colptr[mu]; e < colptr[mu + 1]; ++e) acc += Psp[e] * qp_sp[d_mp_at(k, ne, e, 6)];
        if (part) part[static_cast<size_t>(mu) * 9 + 3 + k] = acc; else atomicAdd(&qp_at[k + iat * 6], -acc);
    }
}

// Post-SCF: the whole 2-body D4 (energy + nuclear gradient + dE/dCN + dE/dq) in one per-atom
// GATHER — a superset of k_d4_dedq. No atomics: the pair force is antisymmetric (atom j's own
// thread accumulates the mirror term) and the energy is per-atom (host halves Σ e_atom). Port of
// D4Evaluator::computeEnergyAndGradient's per-reference 2-body path: the direct radial gradient is
// dE_dr = -C6·ddisp_dr2·(R_i-R_j) with ddisp_dr2 = s6·(-6r⁴t6²) + s8·r4r2·(-8r⁶t8²) (the C6·ζc6
// rescale cancels in the per-reference path), dEdcn_i = -dc6dcn_i·disp_sum, dEdq_i = -dc6dq_i·disp_sum.
// Claude Generated. CUDA port of the ROCm kernel (Sep 2026), unchanged.
__global__ void k_d4_grad(int nat, int max_elem, int max_ref,
                          const int* __restrict__ Z, const int* __restrict__ nref,
                          const double* __restrict__ sqrtZr4r2, const double* __restrict__ xyz,
                          const double* __restrict__ c6_flat,
                          const double* __restrict__ W, const double* __restrict__ dWq,
                          const double* __restrict__ dWc,
                          double s6, double s8, double a1, double a2, double cut2,
                          double* __restrict__ e_atom, double* __restrict__ grad,
                          double* __restrict__ dEdcn, double* __restrict__ dEdq)
{
    const int i = GATHER_ATOM;
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    const int nri = nref[i];
    if (ei < 0 || ei >= max_elem || nri <= 0) {
        e_atom[i] = 0.0; grad[3*i+0] = grad[3*i+1] = grad[3*i+2] = 0.0; dEdcn[i] = 0.0; dEdq[i] = 0.0;
        return;
    }
    const double xi = xyz[3 * i + 0], yi = xyz[3 * i + 1], zi = xyz[3 * i + 2];
    const double sq_i = sqrtZr4r2[i];
    const double* Wi   = W   + static_cast<size_t>(i) * max_ref;
    const double* dWqi = dWq + static_cast<size_t>(i) * max_ref;
    const double* dWci = dWc + static_cast<size_t>(i) * max_ref;

    double eacc = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, cnacc = 0.0, qacc = 0.0;
    for (int j = GATHER_FIRST; j < nat; j += GATHER_LANES) {
        if (j == i) continue;
        const double dx = xi - xyz[3 * j + 0];
        const double dy = yi - xyz[3 * j + 1];
        const double dz = zi - xyz[3 * j + 2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > cut2 || r2 < 1.0e-20) continue;
        const int ej = Z[j] - 1;
        const int nrj = nref[j];
        if (ej < 0 || ej >= max_elem || nrj <= 0) continue;

        const double r4r2ij = 3.0 * sq_i * sqrtZr4r2[j];
        const double r0 = a1 * sqrt(r4r2ij) + a2;
        const double r0_2 = r0 * r0;
        const double r0_6 = r0_2 * r0_2 * r0_2;
        const double r0_8 = r0_6 * r0_2;
        const double r6 = r2 * r2 * r2;
        const double r8 = r6 * r2;
        const double t6 = 1.0 / (r6 + r0_6);
        const double t8 = 1.0 / (r8 + r0_8);
        const double disp_sum = s6 * t6 + s8 * r4r2ij * t8;
        const double d6 = -6.0 * r2 * r2 * t6 * t6;            // -6·r⁴·t6²
        const double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;       // -8·r⁶·t8²
        const double ddisp_dr2 = s6 * d6 + s8 * r4r2ij * d8;

        const double* Wj = W + static_cast<size_t>(j) * max_ref;
        const size_t base = (static_cast<size_t>(ei) * max_elem + ej)
                          * static_cast<size_t>(max_ref) * max_ref;
        double C6 = 0.0, dc6dcni = 0.0, dc6dqi = 0.0;
        for (int a = 0; a < nri; ++a) {
            const size_t basea = base + static_cast<size_t>(a) * max_ref;
            double sW = 0.0;
            for (int b = 0; b < nrj; ++b) sW += Wj[b] * c6_flat[basea + b];
            C6      += Wi[a]   * sW;
            dc6dcni += dWci[a] * sW;
            dc6dqi  += dWqi[a] * sW;
        }
        eacc  += -C6 * disp_sum;                 // per-atom energy (host: E = ½·Σ e_atom)
        const double f = -C6 * ddisp_dr2;        // dE_dr = f·(R_i-R_j)
        gx += f * dx; gy += f * dy; gz += f * dz;
        cnacc += -dc6dcni * disp_sum;            // CN chain (host distributes via ∂CN/∂R)
        qacc  += -dc6dqi  * disp_sum;            // q-response first half (host folds ∂q/∂R)
    }
    GATHER_SUM(eacc);
    GATHER_SUM(gx);
    GATHER_SUM(gy);
    GATHER_SUM(gz);
    GATHER_SUM(cnacc);
    GATHER_SUM(qacc);
    GATHER_LAST;
    e_atom[i] = eacc;
    grad[3 * i + 0] = gx; grad[3 * i + 1] = gy; grad[3 * i + 2] = gz;
    dEdcn[i] = cnacc;
    dEdq[i]  = qacc;
}

// D4 ATM 3-body (energy + nuclear gradient + dE/dCN), CUDA port of the ROCm k_d4_atm (Claude
// Generated, Sep 2026) with one change: the pair loops run over a host-built neighbour list of
// atoms within the ATM cutoff (nb[nbptr[a]..nbptr[a+1]), ascending) instead of all atoms. Every
// skipped pair failed the r2 > cut2 test in the ROCm kernel and contributed nothing, and the
// remaining pairs are visited in the same (ascending) order, so the sums are the same. At 7320
// atoms this turns ~2e11 distance tests into ~5e8.
__global__ void k_d4_atm_nl(int nat, const double* __restrict__ xyz, const double* __restrict__ r4r2,
                            const double* __restrict__ c6, const double* __restrict__ dc6dcn,
                            const int* __restrict__ nbptr, const int* __restrict__ nb,
                            double s9, double a1, double a2, double alp, double cut2,
                            double* __restrict__ e_atom, double* __restrict__ grad,
                            double* __restrict__ dEdcn)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    const double eps = 2.220446049250313e-16;
    const double xa = xyz[3*a+0], ya = xyz[3*a+1], za = xyz[3*a+2];
    const double r4r2a = r4r2[a];
    const size_t nat_s = static_cast<size_t>(nat);
    const bool alp16 = (alp == 16.0);
    double eacc = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, cnacc = 0.0;
    for (int ix = nbptr[a]; ix < nbptr[a + 1]; ++ix) {
        const int x = nb[ix];
        const double vaxx = xyz[3*x+0]-xa, vaxy = xyz[3*x+1]-ya, vaxz = xyz[3*x+2]-za;
        const double r2ax = vaxx*vaxx + vaxy*vaxy + vaxz*vaxz;
        if (r2ax > cut2 || r2ax < eps) continue;
        const double c6ax = c6[a*nat_s + x];
        const double r0ax = a1*sqrt(3.0*r4r2a*r4r2[x]) + a2;
        for (int iy = nbptr[a]; iy < ix; ++iy) {        // y < x (list ascending)
            const int y = nb[iy];
            const double vayx = xyz[3*y+0]-xa, vayy = xyz[3*y+1]-ya, vayz = xyz[3*y+2]-za;
            const double r2ay = vayx*vayx + vayy*vayy + vayz*vayz;
            if (r2ay > cut2 || r2ay < eps) continue;
            const double dxyx = xyz[3*y+0]-xyz[3*x+0], dxyy = xyz[3*y+1]-xyz[3*x+1], dxyz_ = xyz[3*y+2]-xyz[3*x+2];
            const double r2xy = dxyx*dxyx + dxyy*dxyy + dxyz_*dxyz_;
            if (r2xy > cut2 || r2xy < eps) continue;

            const double c6ay = c6[a*nat_s + y];
            const double c6xy = c6[x*nat_s + y];
            const double c9 = -s9 * sqrt(fabs(c6ax*c6ay*c6xy));
            const double r0ay = a1*sqrt(3.0*r4r2a*r4r2[y]) + a2;
            const double r0xy = a1*sqrt(3.0*r4r2[x]*r4r2[y]) + a2;
            const double r0 = r0ax*r0ay*r0xy;
            const double r2 = r2ax*r2ay*r2xy;
            const double r1 = sqrt(r2);
            const double r3 = r2*r1;
            const double r5 = r3*r2;
            // alp = 16 (GFN2): (r0/r1)^(16/3) = q^5 * cbrt(q), far cheaper than pow on the device.
            const double q = r0/r1;
            const double pw = alp16 ? (q*q*q*q*q) * cbrt(q) : pow(q, alp/3.0);
            const double fdmp = 1.0/(1.0 + 6.0*pw);
            const double ang = 0.375*(r2ax + r2xy - r2ay)*(r2ax - r2xy + r2ay)*(-r2ax + r2xy + r2ay)/r5 + 1.0/r3;
            const double dE = ang*fdmp*c9;
            eacc += -dE;

            const double dfdmp = -2.0*alp*pw*fdmp*fdmp;
            const double dang_ax = -0.375*(r2ax*r2ax*r2ax + r2ax*r2ax*(r2xy+r2ay)
                          + r2ax*(3.0*r2xy*r2xy + 2.0*r2xy*r2ay + 3.0*r2ay*r2ay)
                          - 5.0*(r2xy-r2ay)*(r2xy-r2ay)*(r2xy+r2ay))/r5;
            const double gcax = c9*(-dang_ax*fdmp + ang*dfdmp)/r2ax;
            gx += -gcax*vaxx; gy += -gcax*vaxy; gz += -gcax*vaxz;
            const double dang_ay = -0.375*(r2ay*r2ay*r2ay + r2ay*r2ay*(r2xy+r2ax)
                          + r2ay*(3.0*r2xy*r2xy + 2.0*r2xy*r2ax + 3.0*r2ax*r2ax)
                          - 5.0*(r2xy-r2ax)*(r2xy-r2ax)*(r2xy+r2ax))/r5;
            const double gcay = c9*(-dang_ay*fdmp + ang*dfdmp)/r2ay;
            gx += -gcay*vayx; gy += -gcay*vayy; gz += -gcay*vayz;
            cnacc += -dE*0.5*(dc6dcn[a*nat_s+x]/c6ax + dc6dcn[a*nat_s+y]/c6ay);
        }
    }
    e_atom[a] = eacc;
    grad[3*a+0] = gx; grad[3*a+1] = gy; grad[3*a+2] = gz;
    dEdcn[a] = cnacc;
}

// ====================================================================== *
//  Stage 5 (Part A): single-shot D4 EEQ charge model device kernels.
//  Verbatim port of curcuma::dispersion::D4ChargeModel (d4_charge_model.cpp):
//  one smooth augmented linear system [[A,1],[1,0]]·[q;λ]=[b;Q], solved via LU,
//  plus the analytic ∂q/∂x charge-response (adjoint + closed-form pair loop).
//  Constants mirror the CPU file exactly. Claude Generated (2026-06).
// ====================================================================== *
namespace {
constexpr double D4EEQ_TSQRT2PI        = 0.797884560802866;   // sqrt(2/π)
constexpr double D4EEQ_TWO_OVER_SQRTPI = 1.1283791670955126;  // 2/sqrt(π)
constexpr double D4EEQ_KN     = -7.5;       // GFN-FF erf-CN steepness
constexpr double D4EEQ_CNMAX  = 4.4;        // CN log-compression cap
constexpr double D4EEQ_CN_EPS = 1.0e-10;    // guard for 1/sqrt(CN)
} // namespace

// CN (GFN-FF log-compressed erf form) + raw CN. One thread per atom i. rcov_bohr
// is the pre-scaled (4/3·rcov·Å→Bohr) covalent radius; rcov==0 → CN 0 (skipped).
// Mirrors D4ChargeModel::computeCharges CN loop (d4_charge_model.cpp:58-73).
__global__ void k_d4eeq_cn(int N, const double* __restrict__ xyz,
                           const double* __restrict__ rcov_bohr,
                           double* __restrict__ cn, double* __restrict__ cn_raw)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    const double rci = rcov_bohr[i];
    if (rci == 0.0) { cn[i] = 0.0; cn_raw[i] = 0.0; return; }
    const double xi = xyz[3 * i + 0], yi = xyz[3 * i + 1], zi = xyz[3 * i + 2];
    double raw = 0.0;
    for (int j = 0; j < N; ++j) {
        if (j == i) continue;
        const double rcj = rcov_bohr[j];
        if (rcj == 0.0) continue;
        const double dx = xi - xyz[3 * j + 0];
        const double dy = yi - xyz[3 * j + 1];
        const double dz = zi - xyz[3 * j + 2];
        const double r = sqrt(dx * dx + dy * dy + dz * dz);
        const double rcij = rci + rcj;
        const double dr = (r - rcij) / rcij;
        raw += 0.5 * (1.0 + erf(D4EEQ_KN * dr));
    }
    cn_raw[i] = raw;
    const double log1p_ecnmax = log(1.0 + exp(D4EEQ_CNMAX));
    cn[i] = log1p_ecnmax - log(1.0 + exp(D4EEQ_CNMAX - raw));
}

// Augmented EEQ matrix M = [[A,1],[1ᵀ,0]], column-major (N+1)×(N+1). One thread
// per (row r, col c). A_ii = γ_i + √(2/π)/√α_i² ; A_ij = erf(γ_ij·r)/r with
// γ_ij = 1/√(α_i²+α_j²); border = 1; corner = 0. (d4_charge_model.cpp:79-92).
__global__ void k_d4eeq_build(int N, const double* __restrict__ xyz,
                              const double* __restrict__ alpha_sq,
                              const double* __restrict__ gam,
                              double* __restrict__ M)
{
    const int r = blockIdx.x * blockDim.x + threadIdx.x;
    const int c = blockIdx.y * blockDim.y + threadIdx.y;
    const int m = N + 1;
    if (r >= m || c >= m) return;
    double val;
    if (r == N && c == N) {
        val = 0.0;
    } else if (r == N || c == N) {
        val = 1.0;
    } else if (r == c) {
        val = gam[r] + D4EEQ_TSQRT2PI / sqrt(alpha_sq[r]);
    } else {
        const double dx = xyz[3 * r + 0] - xyz[3 * c + 0];
        const double dy = xyz[3 * r + 1] - xyz[3 * c + 1];
        const double dz = xyz[3 * r + 2] - xyz[3 * c + 2];
        const double rr = sqrt(dx * dx + dy * dy + dz * dz);
        const double gammij = 1.0 / sqrt(alpha_sq[r] + alpha_sq[c]);
        val = erf(gammij * rr) / rr;
    }
    M[static_cast<size_t>(r) + static_cast<size_t>(c) * m] = val;
}

// RHS c = [b; Q], length N+1. b_i = -χ_i + κ_i·√max(CN_i,0); c(N)=total_charge.
__global__ void k_d4eeq_rhs(int N, const double* __restrict__ chi,
                            const double* __restrict__ cnf, const double* __restrict__ cn,
                            double total_charge, double* __restrict__ c_out)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > N) return;
    if (i == N) { c_out[N] = total_charge; return; }
    c_out[i] = -chi[i] + cnf[i] * sqrt(fmax(cn[i], 0.0));
}

// Adjoint RHS [dEdq; 0], length N+1 (for M·z = [dEdq;0]).
__global__ void k_d4eeq_adjoint_rhs(int N, const double* __restrict__ dEdq,
                                    double* __restrict__ rhs)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > N) return;
    rhs[i] = (i < N) ? dEdq[i] : 0.0;
}

// Per-atom b-term response weight u_i = z_q(i)·κ_i/(2√CN_i)·g_i, g_i the
// log-compression factor 1/(1+e^(cn_raw_i−cnmax)). (d4_charge_model.cpp:116-122).
__global__ void k_d4eeq_u(int N, const double* __restrict__ zq, const double* __restrict__ cnf,
                          const double* __restrict__ cn, const double* __restrict__ cn_raw,
                          double* __restrict__ u)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    const double cni = cn[i];
    if (cni <= D4EEQ_CN_EPS || cnf[i] == 0.0) { u[i] = 0.0; return; }
    const double g = 1.0 / (1.0 + exp(cn_raw[i] - D4EEQ_CNMAX));
    u[i] = zq[i] * cnf[i] / (2.0 * sqrt(cni)) * g;
}

// Charge-response gradient, one thread per atom a (no atomicAdd): the CPU pair
// loop (b<a) gives a += g_pair and b −= g_pair; summing the full b≠a loop per
// atom reproduces both halves since coeff is pair-symmetric and û flips sign.
// grad layout [3a+k], Eh/Bohr. Mirrors addChargeResponseGradient (lines 124-152).
__global__ void k_d4eeq_response(int N, const double* __restrict__ xyz,
                                 const double* __restrict__ alpha_sq,
                                 const double* __restrict__ rcov_bohr,
                                 const double* __restrict__ q, const double* __restrict__ zq,
                                 const double* __restrict__ u, double* __restrict__ grad)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= N) return;
    const double xa = xyz[3 * a + 0], ya = xyz[3 * a + 1], za = xyz[3 * a + 2];
    const double alp_a = alpha_sq[a], rc_a = rcov_bohr[a];
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (int b = 0; b < N; ++b) {
        if (b == a) continue;
        const double dx = xa - xyz[3 * b + 0];
        const double dy = ya - xyz[3 * b + 1];
        const double dz = za - xyz[3 * b + 2];
        const double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 1.0e-10) continue;
        const double inv_r = 1.0 / r;
        // A-term: −c_ab·A'(r)·û,  c_ab = z_q(a)q_b + z_q(b)q_a.
        const double gammij = 1.0 / sqrt(alp_a + alpha_sq[b]);
        const double gr = gammij * r;
        const double Aprime = gammij * D4EEQ_TWO_OVER_SQRTPI * exp(-gr * gr) * inv_r
                              - erf(gr) * inv_r * inv_r;
        const double c_ab = zq[a] * q[b] + zq[b] * q[a];
        // b-term (CN): (u_a+u_b)·d(cn_raw)/dr·û.
        double Draw = 0.0;
        const double rc_b = rcov_bohr[b];
        if (rc_a > 0.0 && rc_b > 0.0) {
            const double rcij = rc_a + rc_b;
            const double dr = (r - rcij) / rcij;
            const double earg = D4EEQ_KN * dr;
            Draw = 0.5 * D4EEQ_TWO_OVER_SQRTPI * exp(-earg * earg) * D4EEQ_KN / rcij;
        }
        const double coeff = (u[a] + u[b]) * Draw - c_ab * Aprime;
        gx += coeff * dx * inv_r;
        gy += coeff * dy * inv_r;
        gz += coeff * dz * inv_r;
    }
    grad[3 * a + 0] = gx;
    grad[3 * a + 1] = gy;
    grad[3 * a + 2] = gz;
}

// Stage 5 (Part B1): atomic Mulliken charges from the resident AO populations.
// q_at is pre-seeded to n0_at; one thread per AO subtracts its population into
// its atom bin. Mirrors updatePopulationsFromPopAo (xtb_scf.cpp): n_at(A) =
// Σ_{μ∈A} pop_ao(μ), q_at(A) = n0_at(A) − n_at(A). Claude Generated.
__global__ void k_qat_scatter(int nao, const double* __restrict__ pop,
                              const int* __restrict__ ao2at, double* __restrict__ q_at)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= nao) return;
    atomicAdd(&q_at[ao2at[mu]], -pop[mu]);
}

// Stage 6 (S6.2): shell Mulliken charges from the resident AO populations. q_sh is
// pre-seeded to n0_sh; one thread per AO subtracts its population into its shell
// bin. The shell half of updatePopulationsFromPopAo (xtb_scf.cpp): n_sh(s) =
// Σ_{μ∈s} pop_ao(μ), q_sh(s) = n0_sh(s) − n_sh(s). Claude Generated.
__global__ void k_qsh_scatter(int nao, const double* __restrict__ pop,
                              const int* __restrict__ ao2sh, double* __restrict__ q_sh)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= nao) return;
    atomicAdd(&q_sh[ao2sh[mu]], -pop[mu]);
}

// Oct 2026: deterministic twins of the three atomic scatters. One thread per shell / atom sums its AOs (or
// shells) in index order; q was pre-seeded with n0, so q = n0 - sum(pop) exactly as before up to the order.
__global__ void k_qsh_gather(int nsh, const double* __restrict__ pop, const int* __restrict__ off,
                             double* __restrict__ q_sh)
{
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= nsh) return;
    double acc = 0.0;
    for (int mu = off[s]; mu < off[s + 1]; ++mu) acc += pop[mu];
    q_sh[s] -= acc;
}

__global__ void k_qat_gather(int nat, const double* __restrict__ pop, const int* __restrict__ off,
                             double* __restrict__ q_at)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    double acc = 0.0;
    for (int mu = off[a]; mu < off[a + 1]; ++mu) acc += pop[mu];
    q_at[a] -= acc;
}

__global__ void k_qat_from_qsh(int nat, const double* __restrict__ q_sh, const int* __restrict__ off,
                               double* __restrict__ q_at)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    double acc = 0.0;
    for (int s = off[a]; s < off[a + 1]; ++s) acc += q_sh[s];
    q_at[a] = acc;
}

// Per-atom sum of the per-AO moment partials (dp: 3, qp: 6 values per AO), negated like the atomic version.
__global__ void k_mom_gather(int nat, const int* __restrict__ off, const double* __restrict__ part,
                             double* __restrict__ dp_at, double* __restrict__ qp_at)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    double d[3] = {0.0, 0.0, 0.0}, q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int mu = off[a]; mu < off[a + 1]; ++mu) {
        for (int k = 0; k < 3; ++k) d[k] += part[static_cast<size_t>(mu) * 9 + k];
        for (int k = 0; k < 6; ++k) q[k] += part[static_cast<size_t>(mu) * 9 + 3 + k];
    }
    for (int k = 0; k < 3; ++k) dp_at[k + a * 3] = -d[k];
    for (int k = 0; k < 6; ++k) qp_at[k + a * 6] = -q[k];
}

// Stage 6 (S6.2b): device ports of d4_zeta / d4_dzeta (d4_charge_scaling.h).
__device__ __forceinline__ double d4_zeta_dev(double a, double c, double qref, double qmod)
{
    if (qmod < 0.0) return exp(a);
    return exp(a * (1.0 - exp(c * (1.0 - qref / qmod))));
}
__device__ __forceinline__ double d4_dzeta_dev(double a, double c, double qref, double qmod)
{
    if (qmod < 0.0) return 0.0;
    const double g = exp(c * (1.0 - qref / qmod));
    const double z = exp(a * (1.0 - g));
    return -a * c * g * z * qref / (qmod * qmod);
}

// Stage 6 (S6.2b): rebuild the per-atom D4 reference weights W = gwk(CN)·ζ(q) and
// dWq = ∂W/∂q from the SCF charges on the device — the exact port of
// D4ParameterGenerator::buildAtomRefW (want_grad). One thread per atom; the
// q-independent tables (cn, gi=eta·gc, zeff, refcn, refcovcn, refq, nref) are
// uploaded once per geometry, q is read from the resident charges, and the
// outputs feed k_d4_dedq with no host round-trip. ga=3, wf=6, MAXCN=19 (dftd4
// defaults); the ngw bucketing uses refcn, the CN-Gaussian uses refcovcn.
// Claude Generated.
__global__ void k_d4_build_refw(int nat, int max_ref, const double* __restrict__ q,
                                const double* __restrict__ cn, const double* __restrict__ gi,
                                const double* __restrict__ zeff, const int* __restrict__ nref,
                                const double* __restrict__ refcn, const double* __restrict__ refcovcn,
                                const double* __restrict__ refq,
                                double* __restrict__ W, double* __restrict__ dWq,
                                double* __restrict__ dWc = nullptr)   // Oct 2026: dW/dCN for the post-SCF gradient
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    constexpr double ga = 3.0, wf = 6.0;
    constexpr int MAXCN = 19;
    const int MR = max_ref;                       // 7
    const size_t base = static_cast<size_t>(a) * MR;
    for (int ir = 0; ir < MR; ++ir) { W[base + ir] = 0.0; dWq[base + ir] = 0.0; if (dWc) dWc[base + ir] = 0.0; }
    int nr = nref[a];
    if (nr <= 0) return;
    if (nr > MR) nr = MR;
    const double cna = cn[a];
    const double gia = gi[a];
    const double zef = zeff[a];

    // ngw[ir] from refcn (dftd4 set_refgw): count refs sharing a rounded CN bucket.
    int cnc[MAXCN + 1];
    for (int k = 0; k <= MAXCN; ++k) cnc[k] = 0;
    cnc[0] = 1;
    for (int ir = 0; ir < nr; ++ir) {
        int icn = static_cast<int>(lround(refcn[base + ir]));
        if (icn < 0) icn = 0; if (icn > MAXCN) icn = MAXCN;
        cnc[icn] += 1;
    }
    // CN-Gaussian weights gwk = expw/norm (uses refcovcn, dftd4 weight_references).
    double expw[7], expd[7];
    double norm = 0.0, dnorm = 0.0;
    for (int ir = 0; ir < nr; ++ir) {
        int icn = static_cast<int>(lround(refcn[base + ir]));
        if (icn < 0) icn = 0; if (icn > MAXCN) icn = MAXCN;
        const int k = cnc[icn];
        const int ngw = k * (k + 1) / 2;
        const double dcov = cna - refcovcn[base + ir];
        double ew = 0.0, ed = 0.0;
        for (int igw = 1; igw <= ngw; ++igw) {
            const double wfe = igw * wf;
            const double gwe = exp(-wfe * dcov * dcov);
            ew += gwe;
            ed += 2.0 * wfe * (refcovcn[base + ir] - cna) * gwe;   // d(gw)/dCN (host buildAtomRefW)
        }
        expw[ir] = ew; expd[ir] = ed;
        norm += ew; dnorm += ed;
    }
    // Claude Generated (Oct 2026, CUDA/ROCm parity; mirrors D4ParameterGenerator::buildAtomRefW):
    // (1) When the CN lies so far beyond every reference that every Gaussian underflows (norm = 0, CN > ~15 for C in
    //     compressed geometries) dftd4 puts the whole weight on the reference with the largest covalent CN; gwk = 0
    //     zeroed C6 for the atom (energy jump, 0/0 in the ATM chain rule).
    // (2) d(gwk)/dCN = expd*ninv - gwk*(dnorm*ninv). The dftd4 order ninv*(expd - expw*dnorm*ninv) forms expw*dnorm
    //     first, which underflows to 0 while ninv is huge: dgwk became -2 wf (CN - refcn) although gwk is constant there.
    double maxcn = 0.0;
    for (int ir = 0; ir < nr; ++ir) maxcn = fmax(maxcn, refcovcn[base + ir]);
    const double ninv = 1.0 / norm;
    const double dnorm_n = dnorm * ninv;
    const double qmod = q[a] + zef;
    for (int ir = 0; ir < nr; ++ir) {
        double gwk  = expw[ir] * ninv;
        double dgwk = expd[ir] * ninv - gwk * dnorm_n;
        if (!isfinite(gwk))  gwk  = (refcovcn[base + ir] == maxcn) ? 1.0 : 0.0;
        if (!isfinite(dgwk)) dgwk = 0.0;
        const double qref = refq[base + ir] + zef;
        const double zt = d4_zeta_dev(ga, gia, qref, qmod);
        W[base + ir]   = gwk * zt;
        dWq[base + ir] = gwk * d4_dzeta_dev(ga, gia, qref, qmod);
        if (dWc) dWc[base + ir] = dgwk * zt;
    }
}

// Stage 5 (Part B2): in-SCF GFN2 D4 atom-potential dE_D4/dq, one thread per atom
// i (no atomicAdd — like k_d4eeq_response, each atom sums its own half of the
// symmetric pair contributions). For every j≠i within the 50-Bohr cutoff:
//   r4r2ij = 3·sqrtZr4r2_i·sqrtZr4r2_j ; R0 = a1·√r4r2ij + a2
//   disp_sum = s6/(r⁶+R0⁶) + s8·r4r2ij/(r⁸+R0⁸)              (BJ, geometry-fixed)
//   dc6/dq_i = ΣΣ dWq_i[a]·W_j[b]·c6ref(ei,ej,a,b)            (7×7 contraction)
//   dEdq(i) += −dc6/dq_i · disp_sum
// Mirrors D4Evaluator::computeEnergyAndGradient's per-reference path + contractC6Gfn2
// (the c6 cache is element-symmetric, so atom j's thread yields the CPU's dc6dqj).
// MAX_ELEM=118, MAX_REF=7. Claude Generated.
__global__ void k_d4_dedq(int nat, int max_elem, int max_ref,
                          const int* __restrict__ Z, const int* __restrict__ nref,
                          const double* __restrict__ sqrtZr4r2, const double* __restrict__ xyz,
                          const double* __restrict__ c6_flat,
                          const double* __restrict__ W, const double* __restrict__ dWq,
                          double s6, double s8, double a1, double a2, double cut2,
                          double* __restrict__ dEdq)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    const int nri = nref[i];
    if (ei < 0 || ei >= max_elem || nri <= 0) { dEdq[i] = 0.0; return; }
    const double xi = xyz[3 * i + 0], yi = xyz[3 * i + 1], zi = xyz[3 * i + 2];
    const double sq_i = sqrtZr4r2[i];
    const double* dWqi = dWq + static_cast<size_t>(i) * max_ref;

    double acc = 0.0;
    for (int j = 0; j < nat; ++j) {
        if (j == i) continue;
        const double dx = xi - xyz[3 * j + 0];
        const double dy = yi - xyz[3 * j + 1];
        const double dz = zi - xyz[3 * j + 2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > cut2 || r2 < 1.0e-20) continue;
        const int ej = Z[j] - 1;
        const int nrj = nref[j];
        if (ej < 0 || ej >= max_elem || nrj <= 0) continue;

        const double r4r2ij = 3.0 * sq_i * sqrtZr4r2[j];
        const double r0 = a1 * sqrt(r4r2ij) + a2;
        const double r0_2 = r0 * r0;
        const double r0_6 = r0_2 * r0_2 * r0_2;
        const double r0_8 = r0_6 * r0_2;
        const double r6 = r2 * r2 * r2;
        const double r8 = r6 * r2;
        const double t6 = 1.0 / (r6 + r0_6);
        const double t8 = 1.0 / (r8 + r0_8);
        const double disp_sum = s6 * t6 + s8 * r4r2ij * t8;

        const double* Wj = W + static_cast<size_t>(j) * max_ref;
        const size_t base = (static_cast<size_t>(ei) * max_elem + ej)
                          * static_cast<size_t>(max_ref) * max_ref;
        double dc6dqi = 0.0;
        for (int a = 0; a < nri; ++a) {
            const double dwa = dWqi[a];
            if (dwa == 0.0) continue;
            const size_t basea = base + static_cast<size_t>(a) * max_ref;
            double s = 0.0;
            for (int b = 0; b < nrj; ++b) s += Wj[b] * c6_flat[basea + b];
            dc6dqi += dwa * s;
        }
        acc += -dc6dqi * disp_sum;
    }
    dEdq[i] = acc;
}

// ---- Stage 5 (Part B3/B4): full device GFN2 potential build kernels ---------

// q_at(A) = Σ_{s∈A} q_sh(s). One thread per shell, atomicAdd into the (zeroed)
// atom bin. (q_at = n0_at − n_at = Σ_{s∈A}(n0_sh − n_sh) = Σ_{s∈A} q_sh.)
__global__ void k_qsh_to_qat(int nsh, const double* __restrict__ q_sh,
                             const int* __restrict__ sh2at, double* __restrict__ q_at)
{
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= nsh) return;
    atomicAdd(&q_at[sh2at[s]], q_sh[s]);
}

// GFN2 shell third-order: v_sh(s) += q_sh(s)²·Γ_s (added onto the γ·q_sh gemv
// result already in v_sh). Mirrors addThirdOrderPotential (shell-resolved).
__global__ void k_vsh_third(int nsh, const double* __restrict__ q_sh,
                            const double* __restrict__ gamma3, double* __restrict__ v_sh)
{
    const int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= nsh) return;
    v_sh[s] += q_sh[s] * q_sh[s] * gamma3[s];
}

// GFN2 multipole potential (one thread per atom i) — port of addMultipolePotential
// (xtb_multipole.cpp). amat_* are column-major nat×nat blocks; dp_at/qp_at are the
// uploaded mixed atomic moments ([k+j*3] / [k+j*6]); q_at the device shell→atom sum.
//   vdp(k,i) = Σ_j amat_sd[k](i,j)·q_at(j) + Σ_a amat_dd[k][a](i,j)·dp_at(a,j)
//              + 2·dkernel(i)·dp_at(k,i)
//   vqp(k,i) = Σ_j amat_sq[k](i,j)·q_at(j) + 2·qkernel(i)·qp_at(k,i)·mpscale_q[k]
//   v_at(i)  = Σ_j [Σ_k amat_sd[k](j,i)·dp_at(k,j) + Σ_k amat_sq[k](j,i)·qp_at(k,j)]
__global__ void k_multipole_potential(
    int nat, const double* __restrict__ amat_sd, const double* __restrict__ amat_dd,
    const double* __restrict__ amat_sq, const double* __restrict__ dkernel,
    const double* __restrict__ qkernel, const double* __restrict__ q_at,
    const double* __restrict__ dp_at, const double* __restrict__ qp_at,
    double* __restrict__ v_dp, double* __restrict__ v_qp, double* __restrict__ v_at)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
    double vd[3] = {0.0, 0.0, 0.0};
    double vq[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double vat = 0.0;
    for (int j = 0; j < nat; ++j) {
        const double qj = q_at[j];
        const size_t ij = static_cast<size_t>(i) + static_cast<size_t>(j) * nat;  // (i,j)
        const size_t ji = static_cast<size_t>(j) + static_cast<size_t>(i) * nat;  // (j,i)
        const double dpj0 = dp_at[0 + j * 3], dpj1 = dp_at[1 + j * 3], dpj2 = dp_at[2 + j * 3];
        for (int k = 0; k < 3; ++k) {
            vd[k] += amat_sd[static_cast<size_t>(k) * nn + ij] * qj
                   + amat_dd[(static_cast<size_t>(k) * 3 + 0) * nn + ij] * dpj0
                   + amat_dd[(static_cast<size_t>(k) * 3 + 1) * nn + ij] * dpj1
                   + amat_dd[(static_cast<size_t>(k) * 3 + 2) * nn + ij] * dpj2;
            vat += amat_sd[static_cast<size_t>(k) * nn + ji] * dp_at[k + j * 3];
        }
        for (int k = 0; k < 6; ++k) {
            vq[k] += amat_sq[static_cast<size_t>(k) * nn + ij] * qj;
            vat += amat_sq[static_cast<size_t>(k) * nn + ji] * qp_at[k + j * 6];
        }
    }
    for (int k = 0; k < 3; ++k) v_dp[k + i * 3] = vd[k] + 2.0 * dkernel[i] * dp_at[k + i * 3];
    for (int k = 0; k < 6; ++k)
        v_qp[k + i * 6] = vq[k] + 2.0 * qkernel[i] * qp_at[k + i * 6] * mpscale_q[k];
    v_at[i] = vat;
}

// Claude Generated (Sep 2026, large systems): on-the-fly twins of k_multipole_potential and
// k_energy_multipole. The GFN2 multipole interaction matrices are 18 nat^2 doubles (7.7 GB at
// 7320 atoms) but each element is a closed-form function of one atom pair (xtb_multipole.cpp
// step 5), so the kernels rebuild the elements they need instead of reading stored matrices.
// amat(row t, col s) uses v = x_s - x_t, r = |v|, rr = (mrad_t + mrad_s)/2 / r:
//   sd[k]    = v_k g3 fdmp3
//   dd[a][b] = delta_ab g3 fdmp5 - v_a v_b 3 g5 fdmp5
//   sq       = (vx^2, 2 vx vy, vy^2, 2 vx vz, 2 vy vz, vz^2) g5 fdmp5
__device__ __forceinline__ void d_mp_amat_pair(double vx, double vy, double vz, double rad_sum_half,
                                         double dmp3, double dmp5,
                                         double sd[3], double dd[9], double sq[6])
{
    const double r1 = sqrt(vx*vx + vy*vy + vz*vz);
    const double g1 = 1.0 / r1;
    const double g3 = g1 * g1 * g1;
    const double g5 = g3 * g1 * g1;
    const double rr = rad_sum_half * g1;
    const double fdmp3 = 1.0 / (1.0 + 6.0 * pow(rr, dmp3));
    const double fdmp5 = 1.0 / (1.0 + 6.0 * pow(rr, dmp5));
    sd[0] = vx * g3 * fdmp3; sd[1] = vy * g3 * fdmp3; sd[2] = vz * g3 * fdmp3;
    const double dd_iso = g3 * fdmp5, dd_anis = 3.0 * g5 * fdmp5;
    const double v[3] = {vx, vy, vz};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            dd[a * 3 + b] = ((a == b) ? dd_iso : 0.0) - v[a] * v[b] * dd_anis;
    sq[0] = vx * vx * g5 * fdmp5;
    sq[1] = 2.0 * vx * vy * g5 * fdmp5;
    sq[2] = vy * vy * g5 * fdmp5;
    sq[3] = 2.0 * vx * vz * g5 * fdmp5;
    sq[4] = 2.0 * vy * vz * g5 * fdmp5;
    sq[5] = vz * vz * g5 * fdmp5;
}

__global__ void k_multipole_potential_otf(
    int nat, const double* __restrict__ xyz, const double* __restrict__ mrad, double dmp3, double dmp5,
    const double* __restrict__ dkernel, const double* __restrict__ qkernel,
    const double* __restrict__ q_at, const double* __restrict__ dp_at, const double* __restrict__ qp_at,
    double* __restrict__ v_dp, double* __restrict__ v_qp, double* __restrict__ v_at)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    double vd[3] = {0.0, 0.0, 0.0};
    double vq[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double vat = 0.0;
    for (int j = 0; j < nat; ++j) {
        if (j == i) continue;   // amat diagonal is zero
        const double qj = q_at[j];
        const double dpj0 = dp_at[0 + j * 3], dpj1 = dp_at[1 + j * 3], dpj2 = dp_at[2 + j * 3];
        const double half = 0.5 * (mrad[i] + mrad[j]);
        double sd_ij[3], dd_ij[9], sq_ij[6], sd_ji[3], dd_ji[9], sq_ji[6];
        // (row i, col j): v = x_j - x_i ; (row j, col i): v = x_i - x_j
        d_mp_amat_pair(xyz[3*j] - xyz[3*i], xyz[3*j+1] - xyz[3*i+1], xyz[3*j+2] - xyz[3*i+2],
                       half, dmp3, dmp5, sd_ij, dd_ij, sq_ij);
        d_mp_amat_pair(xyz[3*i] - xyz[3*j], xyz[3*i+1] - xyz[3*j+1], xyz[3*i+2] - xyz[3*j+2],
                       half, dmp3, dmp5, sd_ji, dd_ji, sq_ji);
        for (int k = 0; k < 3; ++k) {
            vd[k] += sd_ij[k] * qj
                   + dd_ij[k * 3 + 0] * dpj0
                   + dd_ij[k * 3 + 1] * dpj1
                   + dd_ij[k * 3 + 2] * dpj2;
            vat += sd_ji[k] * dp_at[k + j * 3];
        }
        for (int k = 0; k < 6; ++k) {
            vq[k] += sq_ij[k] * qj;
            vat += sq_ji[k] * qp_at[k + j * 6];
        }
    }
    for (int k = 0; k < 3; ++k) v_dp[k + i * 3] = vd[k] + 2.0 * dkernel[i] * dp_at[k + i * 3];
    for (int k = 0; k < 6; ++k)
        v_qp[k + i * 6] = vq[k] + 2.0 * qkernel[i] * qp_at[k + i * 6] * mpscale_q[k];
    v_at[i] = vat;
}

__global__ void k_energy_multipole_otf(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                                       double dmp3, double dmp5,
                                       const double* __restrict__ dkernel, const double* __restrict__ qkernel,
                                       const double* __restrict__ dp_at, const double* __restrict__ qp_at,
                                       const double* __restrict__ q_at, double* e_out)
{
    extern __shared__ double sdata[];
    const int tid = threadIdx.x;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    const int i = blockIdx.x * blockDim.x + tid;
    double ei = 0.0;
    if (i < nat) {
        double dpi[3], qpi[6];
        for (int k = 0; k < 3; ++k) dpi[k] = dp_at[k + static_cast<size_t>(i) * 3];
        for (int k = 0; k < 6; ++k) qpi[k] = qp_at[k + static_cast<size_t>(i) * 6];
        for (int j = 0; j < nat; ++j) {
            if (j == i) continue;
            const double qj = q_at[j];
            double sd[3], dd[9], sq[6];
            d_mp_amat_pair(xyz[3*j] - xyz[3*i], xyz[3*j+1] - xyz[3*i+1], xyz[3*j+2] - xyz[3*i+2],
                           0.5 * (mrad[i] + mrad[j]), dmp3, dmp5, sd, dd, sq);
            for (int k = 0; k < 3; ++k)
                ei += dpi[k] * sd[k] * qj;
            for (int a = 0; a < 3; ++a) {
                const double dpia = dpi[a];
                for (int b = 0; b < 3; ++b)
                    ei += 0.5 * dpia * dd[a * 3 + b] * dp_at[b + static_cast<size_t>(j) * 3];
            }
            for (int k = 0; k < 6; ++k)
                ei += qpi[k] * sq[k] * qj;
        }
        const double dk = dkernel[i], qk = qkernel[i];
        for (int k = 0; k < 3; ++k) ei += dk * dpi[k] * dpi[k];
        for (int k = 0; k < 6; ++k) ei += qk * qpi[k] * qpi[k] * mpscale_q[k];
    }
    sdata[tid] = ei; __syncthreads();
    for (int st = blockDim.x >> 1; st > 0; st >>= 1) { if (tid < st) sdata[tid] += sdata[tid + st]; __syncthreads(); }
    if (tid == 0) e_out[blockIdx.x] = sdata[0];   // block partial (Oct 2026: deterministic, summed by k_sum_part)
}

// ---------------------------------------------------------------------------------------------
// Claude Generated (Sep 29, 2026): warp-per-atom variants of the three O(N^2)/O(N^3) atom-pair
// kernels. The thread-per-atom originals launch only nat threads (polymer_2x: 7320 threads, i.e.
// ~5 warps per SM on an A4500), so the FP64 pair loops ran latency-bound: k_d4_atm_nl 2.97 s,
// k_multipole_potential_otf 0.29 s per SCF iteration. Here a warp owns atom i, its 32 lanes stride
// over the partner atoms and a fixed shuffle tree reduces the partial sums - deterministic, but in
// a different summation order than the originals (last-bit differences). The multipole potential
// additionally evaluates the pair interaction once: for v -> -v the damping (|v| only) and the
// dipole-dipole and quadrupole tensors are unchanged and sd flips sign, all exactly in floating
// point, so the (j,i) terms are taken from the (i,j) evaluation bit for bit.
// CURCUMA_GPU_THREAD_PER_ATOM=1 selects the originals (for comparison).
// ---------------------------------------------------------------------------------------------

__global__ void k_multipole_potential_otf_w(
    int nat, const double* __restrict__ xyz, const double* __restrict__ mrad, double dmp3, double dmp5,
    const double* __restrict__ dkernel, const double* __restrict__ qkernel,
    const double* __restrict__ q_at, const double* __restrict__ dp_at, const double* __restrict__ qp_at,
    double* __restrict__ v_dp, double* __restrict__ v_qp, double* __restrict__ v_at)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;   // uniform per warp
    const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2];
    const double mi = mrad[i];
    double vd[3] = {0.0, 0.0, 0.0};
    double vq[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double vat = 0.0;
    for (int j = lane; j < nat; j += 32) {
        if (j == i) continue;   // amat diagonal is zero
        const double qj = q_at[j];
        const double dpj0 = dp_at[0 + j * 3], dpj1 = dp_at[1 + j * 3], dpj2 = dp_at[2 + j * 3];
        double sd[3], dd[9], sq[6];
        d_mp_amat_pair(xyz[3*j] - xi, xyz[3*j+1] - yi, xyz[3*j+2] - zi,
                       0.5 * (mi + mrad[j]), dmp3, dmp5, sd, dd, sq);
        for (int k = 0; k < 3; ++k) {
            vd[k] += sd[k] * qj + dd[k * 3 + 0] * dpj0 + dd[k * 3 + 1] * dpj1 + dd[k * 3 + 2] * dpj2;
            vat += (-sd[k]) * dp_at[k + j * 3];          // sd(j,i) = -sd(i,j)
        }
        for (int k = 0; k < 6; ++k) {
            vq[k] += sq[k] * qj;
            vat += sq[k] * qp_at[k + j * 6];             // sq(j,i) = sq(i,j)
        }
    }
    for (int k = 0; k < 3; ++k) vd[k] = d_warp_sum(vd[k]);
    for (int k = 0; k < 6; ++k) vq[k] = d_warp_sum(vq[k]);
    vat = d_warp_sum(vat);
    if (lane != 0) return;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    for (int k = 0; k < 3; ++k) v_dp[k + i * 3] = vd[k] + 2.0 * dkernel[i] * dp_at[k + i * 3];
    for (int k = 0; k < 6; ++k)
        v_qp[k + i * 6] = vq[k] + 2.0 * qkernel[i] * qp_at[k + i * 6] * mpscale_q[k];
    v_at[i] = vat;
}

// Energy twin: one warp per atom i, then the block's warp sums are added and one atomicAdd per
// block goes to e_out (as in the original). blockDim must be a multiple of 32, shared = warps.
__global__ void k_energy_multipole_otf_w(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                                         double dmp3, double dmp5,
                                         const double* __restrict__ dkernel, const double* __restrict__ qkernel,
                                         const double* __restrict__ dp_at, const double* __restrict__ qp_at,
                                         const double* __restrict__ q_at, double* e_out)
{
    extern __shared__ double sdata[];
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31, wib = threadIdx.x >> 5;
    double ei = 0.0;
    if (i < nat) {
        const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2];
        double dpi[3], qpi[6];
        for (int k = 0; k < 3; ++k) dpi[k] = dp_at[k + static_cast<size_t>(i) * 3];
        for (int k = 0; k < 6; ++k) qpi[k] = qp_at[k + static_cast<size_t>(i) * 6];
        for (int j = lane; j < nat; j += 32) {
            if (j == i) continue;
            const double qj = q_at[j];
            double sd[3], dd[9], sq[6];
            d_mp_amat_pair(xyz[3*j] - xi, xyz[3*j+1] - yi, xyz[3*j+2] - zi,
                           0.5 * (mrad[i] + mrad[j]), dmp3, dmp5, sd, dd, sq);
            for (int k = 0; k < 3; ++k)
                ei += dpi[k] * sd[k] * qj;
            for (int a = 0; a < 3; ++a) {
                const double dpia = dpi[a];
                for (int b = 0; b < 3; ++b)
                    ei += 0.5 * dpia * dd[a * 3 + b] * dp_at[b + static_cast<size_t>(j) * 3];
            }
            for (int k = 0; k < 6; ++k)
                ei += qpi[k] * sq[k] * qj;
        }
        ei = d_warp_sum(ei);
        if (lane == 0) {
            const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
            const double dk = dkernel[i], qk = qkernel[i];
            for (int k = 0; k < 3; ++k) ei += dk * dpi[k] * dpi[k];
            for (int k = 0; k < 6; ++k) ei += qk * qpi[k] * qpi[k] * mpscale_q[k];
        }
    }
    if (lane == 0) sdata[wib] = ei;
    __syncthreads();
    if (threadIdx.x == 0) {
        double s = 0.0;
        for (int w = 0; w < static_cast<int>(blockDim.x >> 5); ++w) s += sdata[w];
        e_out[blockIdx.x] = s;   // block partial (Oct 2026: deterministic, summed by k_sum_part)
    }
}

/* ------------------------------------------------------------------------------------------------------------------ *
 *  GFN2 atom-pair sums with fewer operations (Claude Generated, Dec 2026; docs/SQM_SYCL.md).                           *
 *  Same formulas in FP64 as k_multipole_potential_otf_w, k_energy_multipole_otf_w and k_d4_dedq:                       *
 *    - the damping exponents of GFN2 are 3 and 4: products instead of pow;                                             *
 *    - dd dp = dp g3 f5 - v (v dp) 3 g5 f5 and sq : qp = (v^T Q v) g5 f5, no stored tensors;                           *
 *    - D4: C6 contracted with the weights of atom i once per element, per pair only the references of j are left.      *
 *  One sub-group of 32 per atom, fixed summation order.                                                                *
 * ------------------------------------------------------------------------------------------------------------------ */
// a = g3 f3 (charge-dipole), b = g3 f5 (dipole-dipole, isotropic), c = g5 f5
__device__ __forceinline__ void d_mp_radial(double r2, double rad_sum_half, double& a, double& b, double& c)
{
    const double g2 = 1.0 / r2, g1 = sqrt(g2), g3 = g1 * g2;
    const double rr = rad_sum_half * g1, rr2 = rr * rr;
    const double d3 = 1.0 + 6.0 * rr2 * rr, d5 = 1.0 + 6.0 * rr2 * rr2;
    const double inv = 1.0 / (d3 * d5);     // one division for both
    a = g3 * d5 * inv;
    b = g3 * d3 * inv;
    c = b * g2;
}

__global__ void k_multipole_potential_short(
    int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
    const double* __restrict__ dkernel, const double* __restrict__ qkernel,
    const double* __restrict__ q_at, const double* __restrict__ dp_at, const double* __restrict__ qp_at,
    double* __restrict__ v_dp, double* __restrict__ v_qp, double* __restrict__ v_at)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;   // uniform per warp
    const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2], mi = mrad[i];
    double d0 = 0.0, d1 = 0.0, d2 = 0.0, q0 = 0.0, q1 = 0.0, q2 = 0.0, q3 = 0.0, q4 = 0.0, q5 = 0.0, vat = 0.0;
    for (int j = lane; j < nat; j += 32) {
        if (j == i) continue;
        const double x = xyz[3*j] - xi, y = xyz[3*j+1] - yi, z = xyz[3*j+2] - zi;
        double a, b, c;
        d_mp_radial(x * x + y * y + z * z, 0.5 * (mi + mrad[j]), a, b, c);
        const double* p = dp_at + 3 * static_cast<size_t>(j);
        const double* w = qp_at + 6 * static_cast<size_t>(j);
        const double qj = q_at[j], vp = x * p[0] + y * p[1] + z * p[2];
        const double f = a * qj - 3.0 * c * vp, h = c * qj;     // v_dp += v f + dp b
        d0 += x * f + b * p[0]; d1 += y * f + b * p[1]; d2 += z * f + b * p[2];
        q0 += x * x * h; q1 += x * y * h; q2 += y * y * h; q3 += x * z * h; q4 += y * z * h; q5 += z * z * h;
        vat += c * (x * (x * w[0] + 2.0 * (y * w[1] + z * w[3])) + y * (y * w[2] + 2.0 * z * w[4]) + z * z * w[5]) - a * vp;
    }
    d0 = d_warp_sum(d0); d1 = d_warp_sum(d1); d2 = d_warp_sum(d2);
    q0 = d_warp_sum(q0); q1 = d_warp_sum(q1); q2 = d_warp_sum(q2);
    q3 = d_warp_sum(q3); q4 = d_warp_sum(q4); q5 = d_warp_sum(q5);
    vat = d_warp_sum(vat);
    if (lane != 0) return;
    const double* p = dp_at + 3 * static_cast<size_t>(i);
    const double* w = qp_at + 6 * static_cast<size_t>(i);
    const double dk = 2.0 * dkernel[i], qk = 2.0 * qkernel[i];
    v_dp[3*i] = d0 + dk * p[0]; v_dp[3*i+1] = d1 + dk * p[1]; v_dp[3*i+2] = d2 + dk * p[2];
    v_qp[6*i]   = q0 + qk * w[0];         v_qp[6*i+1] = 2.0 * (q1 + qk * w[1]); v_qp[6*i+2] = q2 + qk * w[2];
    v_qp[6*i+3] = 2.0 * (q3 + qk * w[3]); v_qp[6*i+4] = 2.0 * (q4 + qk * w[4]); v_qp[6*i+5] = q5 + qk * w[5];
    v_at[i] = vat;
}

// Energy: e_part[i] = share of atom i (summed by k_sum_part in fixed order).
__global__ void k_energy_multipole_short(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                                         const double* __restrict__ dkernel, const double* __restrict__ qkernel,
                                         const double* __restrict__ dp_at, const double* __restrict__ qp_at,
                                         const double* __restrict__ q_at, double* __restrict__ e_part)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;
    const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2], mi = mrad[i];
    const double* p = dp_at + 3 * static_cast<size_t>(i);
    const double* w = qp_at + 6 * static_cast<size_t>(i);
    const double p0 = p[0], p1 = p[1], p2 = p[2], w0 = w[0], w1 = w[1], w2 = w[2], w3 = w[3], w4 = w[4], w5 = w[5];
    double e = 0.0;
    for (int j = lane; j < nat; j += 32) {
        if (j == i) continue;
        const double x = xyz[3*j] - xi, y = xyz[3*j+1] - yi, z = xyz[3*j+2] - zi;
        double a, b, c;
        d_mp_radial(x * x + y * y + z * z, 0.5 * (mi + mrad[j]), a, b, c);
        const double* o = dp_at + 3 * static_cast<size_t>(j);
        const double qj = q_at[j], vi = x * p0 + y * p1 + z * p2, vj = x * o[0] + y * o[1] + z * o[2];
        const double vqv = x * (x * w0 + 2.0 * (y * w1 + z * w3)) + y * (y * w2 + 2.0 * z * w4) + z * z * w5;
        e += qj * (a * vi + c * vqv) + 0.5 * (b * (p0 * o[0] + p1 * o[1] + p2 * o[2]) - 3.0 * c * vi * vj);
    }
    e = d_warp_sum(e);
    if (lane != 0) return;
    e_part[i] = e + dkernel[i] * (p0 * p0 + p1 * p1 + p2 * p2)
              + qkernel[i] * (w0 * w0 + w2 * w2 + w5 * w5 + 2.0 * (w1 * w1 + w3 * w3 + w4 * w4));
}

// dE_D4/dq. slot[j] = number of the element of atom j among the nslot <= D4_SLOTS elements present, slotz = Z - 1 of a slot,
// slotr = sqrtZr4r2 of a slot.
constexpr int D4_SLOTS = 8;
// FP32 tables of k_d4_dedq_short, 16 numbers per atom i and element t: 0-6 sum_a dW_i(a) C6(Z_i a, Z_t b), 7 and 8 the damping
// R0^6 and R0^8, 9 the weight of the r^-8 term; behind them 8 numbers per atom j: W_j and its element.
__global__ void k_d4_dedq_tables(int nat, int nslot, const int* __restrict__ slot, const int* __restrict__ slotz,
                                 const double* __restrict__ slotr, const int* __restrict__ nref, const double* __restrict__ c6_flat,
                                 const double* __restrict__ W, const double* __restrict__ dWq, double s8, double a1, double a2,
                                 float* __restrict__ u)
{
    constexpr int MR = 7, ELEM = 118;
    const int e = blockIdx.x * blockDim.x + threadIdx.x, ne = nat * nslot * 16;
    if (e >= ne) {
        const int j = (e - ne) / 8, b = (e - ne) % 8;
        if (j < nat) u[e] = b == 7 ? static_cast<float>(slot[j]) : b < nref[j] ? static_cast<float>(W[static_cast<size_t>(j) * MR + b]) : 0.0f;
        return;
    }
    const int i = e / (nslot * 16), t = (e / 16) % nslot, b = e % 16;
    double v = 0.0;
    if (b < MR) {
        const size_t base = (static_cast<size_t>(slotz[slot[i]]) * ELEM + slotz[t]) * MR * MR + b;
        const double* dw = dWq + static_cast<size_t>(i) * MR;
        for (int a = 0; a < nref[i]; ++a) v += dw[a] * c6_flat[base + static_cast<size_t>(a) * MR];
    } else if (b < 10) {
        const double rq = 3.0 * slotr[slot[i]] * slotr[t], r0 = a1 * sqrt(rq) + a2, r2 = r0 * r0;
        v = b == 7 ? r2 * r2 * r2 : b == 8 ? r2 * r2 * r2 * r2 : s8 * rq;
    }
    u[e] = static_cast<float>(v);
}

__global__ void k_d4_dedq_short(int nat, int nslot, const double* __restrict__ xyz, const float* __restrict__ tab, double s6, double cut2,
                                double* __restrict__ dEdq)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;
    // Pair terms in FP32, sum in FP64: relative error of a term about 1e-7, of the potential about 1e-11 Eh.
    const float* ui = tab + static_cast<size_t>(i) * nslot * 16;
    const float* wj = tab + static_cast<size_t>(nat) * nslot * 16;
    const float s6f = static_cast<float>(s6), cut2f = static_cast<float>(cut2);
    const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2];
    double acc = 0.0;
    for (int j = lane; j < nat; j += 32) {
        const float x = static_cast<float>(xi - xyz[3*j]), y = static_cast<float>(yi - xyz[3*j+1]), z = static_cast<float>(zi - xyz[3*j+2]);
        const float r2 = x * x + y * y + z * z;
        const float* w = wj + static_cast<size_t>(j) * 8;
        const float* u = ui + 16 * static_cast<int>(w[7]);
        const float r6 = r2 * r2 * r2, b6 = r6 + u[7], b8 = r6 * r2 + u[8];
        const float dc6 = w[0]*u[0] + w[1]*u[1] + w[2]*u[2] + w[3]*u[3] + w[4]*u[4] + w[5]*u[5] + w[6]*u[6];
        const float e = dc6 * (s6f / b6 + u[9] / b8);
        acc -= static_cast<double>(j == i || r2 > cut2f || r2 < 1.0e-20f ? 0.0f : e);
    }
    acc = d_warp_sum(acc);
    if (lane == 0) dEdq[i] = acc;
}

// Dense twin of k_multipole_moments_short: column mu of P, dp and qp.
__global__ void k_multipole_moments_dense_short(const double* __restrict__ P, const double* __restrict__ dp, const double* __restrict__ qp,
                                                int n, double* __restrict__ part)
{
    const int mu = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (mu >= n) return;
    const size_t nn = static_cast<size_t>(n) * n, c = static_cast<size_t>(mu) * n;
    double m[9];
    for (int k = 0; k < 9; ++k) m[k] = 0.0;
    for (int nu = lane; nu < n; nu += 32) {
        const double p = P[c + nu];
        for (int k = 0; k < 3; ++k) m[k] += p * dp[k * nn + c + nu];
        for (int k = 0; k < 6; ++k) m[3 + k] += p * qp[k * nn + c + nu];
    }
    for (int k = 0; k < 9; ++k) {
        const double v = d_warp_sum(m[k]);
        if (lane == 0) part[static_cast<size_t>(mu) * 9 + k] = v;
    }
}

// Pair terms of the gradient, gathered per atom or shell over all partners: one sub-group each and one addition to the
// fixed-point gradient, instead of one thread per atom with six atomic additions per pair.
// Repulsion as k_grad_repulsion with rep_rexp = 1 and rep_kexp = 1.5 (1 between H and He in GFN2).
__global__ void k_grad_repulsion_short(int nat, int is_gfn2, const int* __restrict__ z, const double* __restrict__ xyz,
                                       const double* __restrict__ rep_alpha, const double* __restrict__ rep_zeff,
                                       double* __restrict__ grad)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;
    const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2], ai = rep_alpha[i], qi = rep_zeff[i];
    const bool light = is_gfn2 && z[i] <= 2;
    double g0 = 0.0, g1 = 0.0, g2 = 0.0;
    for (int j = lane; j < nat; j += 32) {
        const double x = xi - xyz[3*j], y = yi - xyz[3*j+1], zz = zi - xyz[3*j+2];
        const double r2 = x * x + y * y + zz * zz;
        if (j == i || r2 < 1.0e-12) continue;
        const double r = sqrt(r2), a = sqrt(ai * rep_alpha[j]), ir = 1.0 / r;
        const bool lp = light && z[j] <= 2;
        const double w = lp ? 1.0 : sqrt(r);                       // r^(kexp - 1)
        const double f = -(ir + a * (lp ? 1.0 : 1.5) * w) * qi * rep_zeff[j] * ir * ir * exp(-a * r * w);
        g0 += f * x; g1 += f * y; g2 += f * zz;
    }
    g0 = d_warp_sum(g0); g1 = d_warp_sum(g1); g2 = d_warp_sum(g2);
    if (lane != 0) return;
    gfix_add(&grad[3*i], g0); gfix_add(&grad[3*i+1], g1); gfix_add(&grad[3*i+2], g2);
}

// Isotropic Coulomb gradient as k_grad_coulomb with gexp = 2.
__global__ void k_grad_coulomb_short(int nsh, int is_gfn2, const int* __restrict__ sh2at, const double* __restrict__ g,
                                     const double* __restrict__ q_sh, const double* __restrict__ xyz, double* __restrict__ grad)
{
    const int is = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (is >= nsh) return;
    const int iat = sh2at[is];
    const double xi = xyz[3*iat], yi = xyz[3*iat+1], zi = xyz[3*iat+2], gi = g[is];
    double g0 = 0.0, g1 = 0.0, g2 = 0.0;
    for (int js = lane; js < nsh; js += 32) {
        const int jat = sh2at[js];
        const double x = xi - xyz[3*jat], y = yi - xyz[3*jat+1], z = zi - xyz[3*jat+2];
        const double r2 = x * x + y * y + z * z;
        if (jat == iat || r2 < 1.0e-12) continue;
        const double gam = d_coulomb_average(gi, g[js], is_gfn2 != 0), s = r2 + 1.0 / (gam * gam);
        const double f = q_sh[js] / (s * sqrt(s));
        g0 -= f * x; g1 -= f * y; g2 -= f * z;
    }
    const double qi = q_sh[is];
    g0 = qi * d_warp_sum(g0); g1 = qi * d_warp_sum(g1); g2 = qi * d_warp_sum(g2);
    if (lane != 0) return;
    gfix_add(&grad[3*iat], g0); gfix_add(&grad[3*iat+1], g1); gfix_add(&grad[3*iat+2], g2);
}

// Multipole moments from the density on the pattern: 32 lanes per AO, one pass over its entries (part: 9 per AO).
__global__ void k_multipole_moments_short(const double* __restrict__ Psp, const double* __restrict__ dp_sp, const double* __restrict__ qp_sp,
                                          const int* __restrict__ colptr, int n, int nnz, double* __restrict__ part)
{
    const int mu = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (mu >= n) return;
    const size_t ne = static_cast<size_t>(nnz);
    double m[9];
    for (int k = 0; k < 9; ++k) m[k] = 0.0;
    for (int e = colptr[mu] + lane; e < colptr[mu + 1]; e += 32) {
        const double p = Psp[e];
        for (int k = 0; k < 3; ++k) m[k] += p * dp_sp[d_mp_at(k, ne, e, 3)];
        for (int k = 0; k < 6; ++k) m[3 + k] += p * qp_sp[d_mp_at(k, ne, e, 6)];
    }
    for (int k = 0; k < 9; ++k) {
        const double v = d_warp_sum(m[k]);
        if (lane == 0) part[static_cast<size_t>(mu) * 9 + k] = v;
    }
}

// Warp-per-atom twin of k_d4_atm_nl (see the note at k_multipole_potential_otf_w): lanes stride
// over the neighbour index ix, each keeps the inner y < x loop of the original.
__global__ void k_d4_atm_nl_w(int nat, const double* __restrict__ xyz, const double* __restrict__ r4r2,
                              const double* __restrict__ c6, const double* __restrict__ dc6dcn,
                              const int* __restrict__ nbptr, const int* __restrict__ nb,
                              double s9, double a1, double a2, double alp, double cut2,
                              double* __restrict__ e_atom, double* __restrict__ grad,
                              double* __restrict__ dEdcn)
{
    const int a = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (a >= nat) return;   // uniform per warp
    const double eps = 2.220446049250313e-16;
    const double xa = xyz[3*a+0], ya = xyz[3*a+1], za = xyz[3*a+2];
    const double r4r2a = r4r2[a];
    const size_t nat_s = static_cast<size_t>(nat);
    const bool alp16 = (alp == 16.0);
    double eacc = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, cnacc = 0.0;
    for (int ix = nbptr[a] + lane; ix < nbptr[a + 1]; ix += 32) {
        const int x = nb[ix];
        const double vaxx = xyz[3*x+0]-xa, vaxy = xyz[3*x+1]-ya, vaxz = xyz[3*x+2]-za;
        const double r2ax = vaxx*vaxx + vaxy*vaxy + vaxz*vaxz;
        if (r2ax > cut2 || r2ax < eps) continue;
        const double c6ax = c6[a*nat_s + x];
        const double r0ax = a1*sqrt(3.0*r4r2a*r4r2[x]) + a2;
        for (int iy = nbptr[a]; iy < ix; ++iy) {        // y < x (list ascending)
            const int y = nb[iy];
            const double vayx = xyz[3*y+0]-xa, vayy = xyz[3*y+1]-ya, vayz = xyz[3*y+2]-za;
            const double r2ay = vayx*vayx + vayy*vayy + vayz*vayz;
            if (r2ay > cut2 || r2ay < eps) continue;
            const double dxyx = xyz[3*y+0]-xyz[3*x+0], dxyy = xyz[3*y+1]-xyz[3*x+1], dxyz_ = xyz[3*y+2]-xyz[3*x+2];
            const double r2xy = dxyx*dxyx + dxyy*dxyy + dxyz_*dxyz_;
            if (r2xy > cut2 || r2xy < eps) continue;

            const double c6ay = c6[a*nat_s + y];
            const double c6xy = c6[x*nat_s + y];
            const double c9 = -s9 * sqrt(fabs(c6ax*c6ay*c6xy));
            const double r0ay = a1*sqrt(3.0*r4r2a*r4r2[y]) + a2;
            const double r0xy = a1*sqrt(3.0*r4r2[x]*r4r2[y]) + a2;
            const double r0 = r0ax*r0ay*r0xy;
            const double r2 = r2ax*r2ay*r2xy;
            const double r1 = sqrt(r2);
            const double r3 = r2*r1;
            const double r5 = r3*r2;
            const double q = r0/r1;
            const double pw = alp16 ? (q*q*q*q*q) * cbrt(q) : pow(q, alp/3.0);
            const double fdmp = 1.0/(1.0 + 6.0*pw);
            const double ang = 0.375*(r2ax + r2xy - r2ay)*(r2ax - r2xy + r2ay)*(-r2ax + r2xy + r2ay)/r5 + 1.0/r3;
            const double dE = ang*fdmp*c9;
            eacc += -dE;

            const double dfdmp = -2.0*alp*pw*fdmp*fdmp;
            const double dang_ax = -0.375*(r2ax*r2ax*r2ax + r2ax*r2ax*(r2xy+r2ay)
                          + r2ax*(3.0*r2xy*r2xy + 2.0*r2xy*r2ay + 3.0*r2ay*r2ay)
                          - 5.0*(r2xy-r2ay)*(r2xy-r2ay)*(r2xy+r2ay))/r5;
            const double gcax = c9*(-dang_ax*fdmp + ang*dfdmp)/r2ax;
            gx += -gcax*vaxx; gy += -gcax*vaxy; gz += -gcax*vaxz;
            const double dang_ay = -0.375*(r2ay*r2ay*r2ay + r2ay*r2ay*(r2xy+r2ax)
                          + r2ay*(3.0*r2xy*r2xy + 2.0*r2xy*r2ax + 3.0*r2ax*r2ax)
                          - 5.0*(r2xy-r2ax)*(r2xy-r2ax)*(r2xy+r2ax))/r5;
            const double gcay = c9*(-dang_ay*fdmp + ang*dfdmp)/r2ay;
            gx += -gcay*vayx; gy += -gcay*vayy; gz += -gcay*vayz;
            cnacc += -dE*0.5*(dc6dcn[a*nat_s+x]/c6ax + dc6dcn[a*nat_s+y]/c6ay);
        }
    }
    eacc = d_warp_sum(eacc);
    gx = d_warp_sum(gx); gy = d_warp_sum(gy); gz = d_warp_sum(gz);
    cnacc = d_warp_sum(cnacc);
    if (lane != 0) return;
    e_atom[a] = eacc;
    grad[3*a+0] = gx; grad[3*a+1] = gy; grad[3*a+2] = gz;
    dEdcn[a] = cnacc;
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G4a (Claude Generated, Nov 2026): periodic D4 ATM on the device.               *
 *  Image neighbour list of every atom a: all points x + T (T from the host LatticeImageList,     *
 *  T = 0 first) with 1e-24 <= |x_x + T - x_a|^2 < cut2, x == a only for T != 0; the image vector  *
 *  is formed as in PBCUtils::forEachImage (minimum image of x_a - x_x, then minus T). Candidates  *
 *  c = x * ntr + t are taken in ascending order (warp ballot compaction), so the list and every   *
 *  sum over it are fixed. The triple gather (k_d4_atm_pbc_w) is the periodic twin of             *
 *  k_d4_atm_nl_w: each unordered pair {X, Y} of list points of a (r_XY in the cutoff) is one      *
 *  triple entry; every translation class of triples appears once per member, so                 *
 *  E = 1/3 sum_a e_atom, the gradient of a is the derivative with respect to the centre only,     *
 *  dE/dCN as in the vacuum kernel, and the virial (a class quantity) 1/3 of the sum. Same         *
 *  formulas as D4Evaluator::computeATMPeriodic (the triple_scale weights there are the             *
 *  multiplicities of this gather). Not bitwise to the host (summation order, cbrt for alpha 16).  *
 * ---------------------------------------------------------------------------------------------- */
// Entry layout of the image neighbour list (kAtmNbStride doubles per entry): v (3, x_X - x_a), r^2, r, 1/r^2,
// r0_aX = a1 sqrt(3 r4r2_a r4r2_X) + a2, sqrt(C6_aX), dC6_aX/dCN_a / C6_aX. The per-entry factors move every sqrt and
// division but two out of the triple loop (consumer GPUs run FP64 sqrt/div at a small fraction of the FMA rate).
constexpr int kAtmNbStride = 10;   // A1: entry 9 = 1/r (per-class kernel)

// NB_SLICES warps per atom a: number of image neighbours (pass 1) or their compacted list (pass 2, FILL)
constexpr int NB_SLICES = 16;   // sub-groups per atom, each with its own range of candidates; cnt and ptr per slice
template <bool FILL>
__global__ void k_atm_pbc_nb(int nat, const double* __restrict__ xyz, double Lx, double Ly, double Lz,
                             int ntr, const double* __restrict__ trans, double cut2,
                             const double* __restrict__ r4r2, const double* __restrict__ c6,
                             const double* __restrict__ dc6dcn, double a1, double a2,
                             int* __restrict__ cnt, const int* __restrict__ ptr,
                             int* __restrict__ nb_idx, double* __restrict__ nb_v)
{
    const int slice = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5), a = slice / NB_SLICES;
    const int lane = threadIdx.x & 31;
    if (a >= nat) return;   // uniform per warp
    const double iLx = 1.0 / Lx, iLy = 1.0 / Ly, iLz = 1.0 / Lz;
    const double xa = xyz[3*a+0], ya = xyz[3*a+1], za = xyz[3*a+2];
    const int per = (nat + NB_SLICES - 1) / NB_SLICES, x0 = (slice % NB_SLICES) * per, x1 = min(nat, x0 + per);   // atoms of this slice
    const unsigned ncand = x1 > x0 ? static_cast<unsigned>(x1 - x0) * static_cast<unsigned>(ntr) : 0u;
    const size_t nat_s = static_cast<size_t>(nat);
    int count = 0;
    int base = FILL ? ptr[slice] : 0;
    for (unsigned c0 = 0; c0 < ncand; c0 += 32) {
        const unsigned c = c0 + lane;
        bool take = false;
        double vx = 0.0, vy = 0.0, vz = 0.0, r2 = 0.0;
        int x = 0;
        if (c < ncand) {
            const unsigned place = c / static_cast<unsigned>(ntr);
            x = x0 + static_cast<int>(place);
            const int t = static_cast<int>(c - place * static_cast<unsigned>(ntr));
            if (!(x == a && t == 0)) {
                double d0x = xa - xyz[3*x+0], d0y = ya - xyz[3*x+1], d0z = za - xyz[3*x+2];
                double s = d0x * iLx; s -= rint(s); d0x = Lx * s;
                s = d0y * iLy; s -= rint(s); d0y = Ly * s;
                s = d0z * iLz; s -= rint(s); d0z = Lz * s;
                const double dx = d0x - trans[3*t+0], dy = d0y - trans[3*t+1], dz = d0z - trans[3*t+2];
                r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
                take = (r2 < cut2 && r2 >= 1.0e-24);
                vx = -dx; vy = -dy; vz = -dz;
            }
        }
        const unsigned m = __ballot_sync(0xffffffffu, take);
        if (FILL && take) {
            const size_t o = static_cast<size_t>(base + __popc(m & ((1u << lane) - 1u)));
            nb_idx[o] = x;
            double* e = nb_v + kAtmNbStride * o;
            const double c6ax = c6[a*nat_s + x];
            e[0] = vx; e[1] = vy; e[2] = vz; e[3] = r2;
            e[4] = sqrt(r2);
            e[5] = 1.0 / r2;
            e[6] = a1 * sqrt(3.0 * r4r2[x] * r4r2[a]) + a2;
            e[7] = sqrt(fabs(c6ax));
            e[8] = dc6dcn[a*nat_s + x] / c6ax;
            e[9] = 1.0 / e[4];
        }
        base += __popc(m);
        count += __popc(m);
    }
    if (!FILL && lane == 0) cnt[slice] = count;
}

// in place: c6 -> sqrt(|c6|) (the triple loop needs sqrt(C6_XY) only)
__global__ void k_atm_sqrt_abs(size_t n, double* __restrict__ v)
{
    const size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) v[i] = sqrt(fabs(v[i]));
}

// INACTIVE (2026-11-23): superseded by the per-class ATM kernel (A1); kept as the comparison path, switch
// CURCUMA_PBC_GPU_HOST=triview (TODO.md "Loeschkandidaten").
__global__ void k_d4_atm_pbc_w(int nat, const double* __restrict__ sr4r2, const double* __restrict__ sc6,
                               const int* __restrict__ ptr, const int* __restrict__ nb_idx,
                               const double* __restrict__ nb_v,
                               double s9, double a1sq3, double a2, double alp, double cut2, int want_vir,
                               double* __restrict__ e_atom, double* __restrict__ grad,
                               double* __restrict__ dEdcn, double* __restrict__ vir6)
{
    const int a = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (a >= nat) return;   // uniform per warp
    const double eps = 2.220446049250313e-16;
    const size_t nat_s = static_cast<size_t>(nat);
    const bool alp16 = (alp == 16.0);
    double eacc = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, cnacc = 0.0;
    double v[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    const int p0 = ptr[a], p1 = ptr[a + 1];
    for (int ix = p0 + lane; ix < p1; ix += 32) {
        const int x = nb_idx[ix];
        const double* ex = nb_v + kAtmNbStride * static_cast<size_t>(ix);
        const double vaxx = ex[0], vaxy = ex[1], vaxz = ex[2], r2ax = ex[3], rax = ex[4], ir2ax = ex[5];
        const double r0ax = ex[6], sc6ax = ex[7], ratax = ex[8];
        const double srx = sr4r2[x];
        const double* sc6x = sc6 + x * nat_s;
        for (int iy = p0; iy < ix; ++iy) {
            const double* ey = nb_v + kAtmNbStride * static_cast<size_t>(iy);
            const double dxyx = ey[0] - vaxx, dxyy = ey[1] - vaxy, dxyz_ = ey[2] - vaxz;
            const double r2xy = dxyx*dxyx + dxyy*dxyy + dxyz_*dxyz_;
            if (r2xy > cut2 || r2xy < eps) continue;
            const int y = nb_idx[iy];
            const double vayx = ey[0], vayy = ey[1], vayz = ey[2], r2ay = ey[3];

            const double c9 = -s9 * (sc6ax * ey[7] * sc6x[y]);
            const double r0xy = a1sq3 * srx * sr4r2[y] + a2;
            const double r0 = r0ax * ey[6] * r0xy;
            const double r2 = r2ax*r2ay*r2xy;
            const double r1 = rax * ey[4] * sqrt(r2xy);
            const double ir1 = 1.0 / r1;
            const double ir2 = ir1 * ir1;
            const double ir3 = ir2 * ir1;
            const double ir5 = ir3 * ir2;
            const double q = r0 * ir1;
            const double pw = alp16 ? (q*q*q*q*q) * cbrt(q) : pow(q, alp/3.0);
            const double fdmp = 1.0/(1.0 + 6.0*pw);
            const double ang = 0.375*(r2ax + r2xy - r2ay)*(r2ax - r2xy + r2ay)*(-r2ax + r2xy + r2ay)*ir5 + ir3;
            const double dE = ang*fdmp*c9;
            eacc += -dE;

            const double dfdmp = -2.0*alp*pw*fdmp*fdmp;
            const double dang_ax = -0.375*(r2ax*r2ax*r2ax + r2ax*r2ax*(r2xy+r2ay)
                          + r2ax*(3.0*r2xy*r2xy + 2.0*r2xy*r2ay + 3.0*r2ay*r2ay)
                          - 5.0*(r2xy-r2ay)*(r2xy-r2ay)*(r2xy+r2ay))*ir5;
            const double gcax = c9*(-dang_ax*fdmp + ang*dfdmp)*ir2ax;
            gx += -gcax*vaxx; gy += -gcax*vaxy; gz += -gcax*vaxz;
            const double dang_ay = -0.375*(r2ay*r2ay*r2ay + r2ay*r2ay*(r2xy+r2ax)
                          + r2ay*(3.0*r2xy*r2xy + 2.0*r2xy*r2ax + 3.0*r2ax*r2ax)
                          - 5.0*(r2xy-r2ax)*(r2xy-r2ax)*(r2xy+r2ax))*ir5;
            const double gcay = c9*(-dang_ay*fdmp + ang*dfdmp)*ey[5];
            gx += -gcay*vayx; gy += -gcay*vayy; gz += -gcay*vayz;
            cnacc += -dE*0.5*(ratax + ey[8]);
            if (want_vir) {
                const double dang_xy = -0.375*(r2xy*r2xy*r2xy + r2xy*r2xy*(r2ay+r2ax)
                              + r2xy*(3.0*r2ay*r2ay + 2.0*r2ay*r2ax + 3.0*r2ax*r2ax)
                              - 5.0*(r2ay-r2ax)*(r2ay-r2ax)*(r2ay+r2ax))*ir5;
                const double gcxy = c9*(-dang_xy*fdmp + ang*dfdmp)/r2xy;
                v[0] -= gcax*vaxx*vaxx + gcay*vayx*vayx + gcxy*dxyx*dxyx;
                v[1] -= gcax*vaxx*vaxy + gcay*vayx*vayy + gcxy*dxyx*dxyy;
                v[2] -= gcax*vaxx*vaxz + gcay*vayx*vayz + gcxy*dxyx*dxyz_;
                v[3] -= gcax*vaxy*vaxy + gcay*vayy*vayy + gcxy*dxyy*dxyy;
                v[4] -= gcax*vaxy*vaxz + gcay*vayy*vayz + gcxy*dxyy*dxyz_;
                v[5] -= gcax*vaxz*vaxz + gcay*vayz*vayz + gcxy*dxyz_*dxyz_;
            }
        }
    }
    eacc = d_warp_sum(eacc);
    gx = d_warp_sum(gx); gy = d_warp_sum(gy); gz = d_warp_sum(gz);
    cnacc = d_warp_sum(cnacc);
    for (int k = 0; k < 6; ++k) v[k] = d_warp_sum(v[k]);
    if (lane != 0) return;
    e_atom[a] = eacc;
    grad[3*a+0] = gx; grad[3*a+1] = gy; grad[3*a+2] = gz;
    dEdcn[a] = cnacc;
    if (want_vir)
        for (int k = 0; k < 6; ++k) vir6[6*a+k] = v[k];
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB A1 (Claude Generated, Nov 2026): periodic D4 ATM, each translation class of    *
 *  triples once. k_d4_atm_pbc_w visits every class from each of its three members (E = 1/3 sum,   *
 *  gradient of the centre only). Here a class is taken only in the views of its members with the  *
 *  smallest atom index: in the list of a only entries X, Y with atom index >= a (a suffix, the     *
 *  list is sorted by atom index), weight w = 1 / (1 + [x == a] + [y == a]), which sums to one over *
 *  the views of every class. The gradient and dE/dCN of all three members follow from the same     *
 *  terms: a in registers per warp, X in registers per lane (the outer entry), Y (the inner entry,  *
 *  the same for the whole warp) by a fixed-order warp sum and one fixed-point add (gfix_add) per   *
 *  inner step; integer atomics, so the sums do not depend on the order. e_atom and the virial are  *
 *  returned times 3 so the caller's 1/3 stays. About a third of the FP64 work of the per-member    *
 *  form; the sqrt(C6_XY) and dC6/dCN ratios are read from matrices indexed [y][x] (coalesced over  *
 *  the lanes of a warp: the list is sorted by x).                                                  *
 * ---------------------------------------------------------------------------------------------- */
// ratio[i*nat+j] = dC6_ij/dCN_i / C6_ij, ratioT[j*nat+i] = ratio[i*nat+j]
__global__ void k_atm_ratio(int nat, const double* __restrict__ c6, const double* __restrict__ dc6,
                            double* __restrict__ ratio, double* __restrict__ ratioT)
{
    const size_t e = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (e >= nn) return;
    const size_t i = e / nat, j = e - i * nat;
    const double r = dc6[e] / c6[e];
    ratio[e] = r;
    ratioT[j * nat + i] = r;
}

__global__ void k_d4_atm_pbc_u(int nat, const double* __restrict__ sr4r2, const double* __restrict__ sc6,
                               const double* __restrict__ ratio, const double* __restrict__ ratioT,
                               const int* __restrict__ ptr, const int* __restrict__ nb_idx,
                               const double* __restrict__ nb_v,
                               double s9, double a1sq3, double a2, double alp, double cut2, int want_vir,
                               double* __restrict__ e_atom, double* __restrict__ grad_fix,
                               double* __restrict__ dcn_fix, double* __restrict__ vir6)
{
    const int a = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (a >= nat) return;   // uniform per warp
    const double eps = 2.220446049250313e-16;
    const size_t nat_s = static_cast<size_t>(nat);
    const bool alp16 = (alp == 16.0);
    const int p0 = ptr[a], p1 = ptr[a + 1];
    // first entry with atom index >= a (the list is sorted by atom index)
    int lo = p0, hi = p1;
    while (lo < hi) { const int mid = (lo + hi) >> 1; if (nb_idx[mid] < a) lo = mid + 1; else hi = mid; }
    const int q0 = lo;
    double eacc = 0.0, gax = 0.0, gay = 0.0, gaz = 0.0, cna = 0.0;
    double v[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    // Every lane runs the same number of inner steps (warp-uniform iy) so the warp sums for Y line up.
    for (int base = q0; base < p1; base += 32) {
        const int ix = base + lane;
        const bool xin = ix < p1;
        int x = 0;
        double vaxx = 0, vaxy = 0, vaxz = 0, r2ax = 1, irax = 1, ir2ax = 1, r0ax = 0, sc6ax = 0, ratax = 0, srx = 0;
        double ratxa = 0.0;
        if (xin) {
            x = nb_idx[ix];
            const double* ex = nb_v + kAtmNbStride * static_cast<size_t>(ix);
            vaxx = ex[0]; vaxy = ex[1]; vaxz = ex[2]; r2ax = ex[3]; irax = ex[9]; ir2ax = ex[5];
            r0ax = ex[6]; sc6ax = ex[7]; ratax = ex[8];
            srx = sr4r2[x];
            ratxa = ratioT[a * nat_s + x];    // dC6_xa/dCN_x / C6_xa
        }
        double gxx = 0.0, gxy = 0.0, gxz = 0.0, cnx = 0.0;
        const int iy_end = min(base + 31, p1 - 1);   // the largest ix of this chunk
        for (int iy = q0; iy < iy_end; ++iy) {
            const double* ey = nb_v + kAtmNbStride * static_cast<size_t>(iy);
            const int y = nb_idx[iy];
            double gyx = 0.0, gyy = 0.0, gyz = 0.0, cny = 0.0;
            if (xin && iy < ix) {
                const double dxyx = ey[0] - vaxx, dxyy = ey[1] - vaxy, dxyz_ = ey[2] - vaxz;
                const double r2xy = dxyx*dxyx + dxyy*dxyy + dxyz_*dxyz_;
                if (!(r2xy > cut2 || r2xy < eps)) {
                    const int nself = (x == a ? 1 : 0) + (y == a ? 1 : 0);
                    const double w = nself == 0 ? 1.0 : (nself == 1 ? 0.5 : (1.0 / 3.0));
                    const double vayx = ey[0], vayy = ey[1], vayz = ey[2], r2ay = ey[3];
                    const double c9 = -s9 * (sc6ax * ey[7] * sc6[y * nat_s + x]);
                    const double r0xy = a1sq3 * srx * sr4r2[y] + a2;
                    const double r0 = r0ax * ey[6] * r0xy;
                    const double rsxy = rsqrt(r2xy);       // one rsqrt instead of sqrt + two divisions
                    const double ir1 = irax * ey[9] * rsxy;
                    const double ir2 = ir1 * ir1;
                    const double ir3 = ir2 * ir1;
                    const double ir5 = ir3 * ir2;
                    const double q = r0 * ir1;
                    const double pw = alp16 ? (q*q*q*q*q) * cbrt(q) : pow(q, alp/3.0);
                    const double fdmp = 1.0/(1.0 + 6.0*pw);
                    const double ang = 0.375*(r2ax + r2xy - r2ay)*(r2ax - r2xy + r2ay)*(-r2ax + r2xy + r2ay)*ir5 + ir3;
                    const double dE = ang*fdmp*c9;          // E_triple = -dE
                    const double wE = w * dE;
                    eacc += -wE;
                    const double dfdmp = -2.0*alp*pw*fdmp*fdmp;
                    const double dang_ax = -0.375*(r2ax*r2ax*r2ax + r2ax*r2ax*(r2xy+r2ay)
                                  + r2ax*(3.0*r2xy*r2xy + 2.0*r2xy*r2ay + 3.0*r2ay*r2ay)
                                  - 5.0*(r2xy-r2ay)*(r2xy-r2ay)*(r2xy+r2ay))*ir5;
                    const double dang_ay = -0.375*(r2ay*r2ay*r2ay + r2ay*r2ay*(r2xy+r2ax)
                                  + r2ay*(3.0*r2xy*r2xy + 2.0*r2xy*r2ax + 3.0*r2ax*r2ax)
                                  - 5.0*(r2xy-r2ax)*(r2xy-r2ax)*(r2xy+r2ax))*ir5;
                    const double dang_xy = -0.375*(r2xy*r2xy*r2xy + r2xy*r2xy*(r2ay+r2ax)
                                  + r2xy*(3.0*r2ay*r2ay + 2.0*r2ay*r2ax + 3.0*r2ax*r2ax)
                                  - 5.0*(r2ay-r2ax)*(r2ay-r2ax)*(r2ay+r2ax))*ir5;
                    const double wc9 = w * c9;
                    const double gcax = wc9*(-dang_ax*fdmp + ang*dfdmp)*ir2ax;
                    const double gcay = wc9*(-dang_ay*fdmp + ang*dfdmp)*ey[5];
                    const double gcxy = wc9*(-dang_xy*fdmp + ang*dfdmp)*(rsxy*rsxy);
                    // dE/dR_a = -(gcax v_ax + gcay v_ay), dE/dR_X = gcax v_ax - gcxy d_xy, dE/dR_Y = gcay v_ay + gcxy d_xy
                    gax += -gcax*vaxx - gcay*vayx; gay += -gcax*vaxy - gcay*vayy; gaz += -gcax*vaxz - gcay*vayz;
                    gxx += gcax*vaxx - gcxy*dxyx; gxy += gcax*vaxy - gcxy*dxyy; gxz += gcax*vaxz - gcxy*dxyz_;
                    gyx = gcay*vayx + gcxy*dxyx; gyy = gcay*vayy + gcxy*dxyy; gyz = gcay*vayz + gcxy*dxyz_;
                    cna += -wE*0.5*(ratax + ey[8]);
                    cnx += -wE*0.5*(ratxa + ratioT[y * nat_s + x]);            // dC6_xy/dCN_x / C6_xy
                    cny = -wE*0.5*(ratio[y * nat_s + a] + ratio[y * nat_s + x]);   // dC6_ya/dCN_y, dC6_yx/dCN_y
                    if (want_vir) {
                        v[0] -= gcax*vaxx*vaxx + gcay*vayx*vayx + gcxy*dxyx*dxyx;
                        v[1] -= gcax*vaxx*vaxy + gcay*vayx*vayy + gcxy*dxyx*dxyy;
                        v[2] -= gcax*vaxx*vaxz + gcay*vayx*vayz + gcxy*dxyx*dxyz_;
                        v[3] -= gcax*vaxy*vaxy + gcay*vayy*vayy + gcxy*dxyy*dxyy;
                        v[4] -= gcax*vaxy*vaxz + gcay*vayy*vayz + gcxy*dxyy*dxyz_;
                        v[5] -= gcax*vaxz*vaxz + gcay*vayz*vayz + gcxy*dxyz_*dxyz_;
                    }
                }
            }
            // Y is the same atom for every lane of this step: one fixed-order warp sum, one fixed-point add.
            const unsigned any = __ballot_sync(0xffffffffu, gyx != 0.0 || gyy != 0.0 || gyz != 0.0 || cny != 0.0);
            if (any) {
                gyx = d_warp_sum(gyx); gyy = d_warp_sum(gyy); gyz = d_warp_sum(gyz);
                cny = d_warp_sum(cny);
                if (lane == 0) {
                    gfix_add(&grad_fix[3*y+0], gyx); gfix_add(&grad_fix[3*y+1], gyy); gfix_add(&grad_fix[3*y+2], gyz);
                    gfix_add(&dcn_fix[y], cny);
                }
            }
        }
        if (xin) {
            gfix_add(&grad_fix[3*x+0], gxx); gfix_add(&grad_fix[3*x+1], gxy); gfix_add(&grad_fix[3*x+2], gxz);
            gfix_add(&dcn_fix[x], cnx);
        }
    }
    eacc = d_warp_sum(eacc);
    gax = d_warp_sum(gax); gay = d_warp_sum(gay); gaz = d_warp_sum(gaz);
    cna = d_warp_sum(cna);
    for (int k = 0; k < 6; ++k) v[k] = d_warp_sum(v[k]);
    if (lane != 0) return;
    e_atom[a] = 3.0 * eacc;
    gfix_add(&grad_fix[3*a+0], gax); gfix_add(&grad_fix[3*a+1], gay); gfix_add(&grad_fix[3*a+2], gaz);
    gfix_add(&dcn_fix[a], cna);
    if (want_vir)
        for (int k = 0; k < 6; ++k) vir6[6*a+k] = 3.0 * v[k];
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G5d (Claude Generated, Nov 2026): periodic xTB repulsion (calcRepulsionEnergy-  *
 *  Periodic and section 1 of calculateGradientPeriodic). One thread per pair; energy mode writes   *
 *  the image sum of the pair into E[i nat + j] (j <= i, self images weight 1/2) and k_rep_rows     *
 *  sums each row in j order; gradient mode adds the pair force with gfix_add and the virial by the  *
 *  fixed-order block tree (self images weight 1/2, virial only).                                   *
 * ---------------------------------------------------------------------------------------------- */
template <bool GRAD, bool WANT_V>
__global__ void k_rep_pbc(int nat, const double* __restrict__ xyz, const double* __restrict__ alpha,
                          const double* __restrict__ zeff, const int* __restrict__ light, double kexp,
                          double kexp_light, double rexp, double Lx, double Ly, double Lz, int ntr,
                          const double* __restrict__ trans, double cut2, double* __restrict__ epair,
                          double* __restrict__ grad_fix, double* __restrict__ vir_fix)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = (i < nat && ((!GRAD || WANT_V) ? j <= i : j < i));
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    if (active) {
        const bool same = (i == j);
        const double alpha_pair = sqrt(alpha[i] * alpha[j]);
        const double kp = (light[i] && light[j]) ? kexp_light : kexp;
        const double zz = zeff[i] * zeff[j];
        double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        double e = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
        const double w = same ? 0.5 : 1.0;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r = sqrt(r2);
            const double r_kexp = pow(r, kp);
            const double E_pair = zz / pow(r, rexp) * exp(-alpha_pair * r_kexp);
            if (!GRAD) {
                e += w * E_pair;
            } else {
                const double dEdr = -(rexp / r + alpha_pair * kp * pow(r, kp - 1.0)) * E_pair;
                const double fx = dEdr * dx / r, fy = dEdr * dy / r, fz = dEdr * dz / r;
                if (!same) { gx += fx; gy += fy; gz += fz; }
                if (WANT_V) {
                    const double G[3] = { w * fx, w * fy, w * fz }, d[3] = { dx, dy, dz };
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) v[a][b] -= G[a] * d[b];
                }
            }
        }
        if (!GRAD) {
            epair[static_cast<size_t>(i) * nat + j] = e;
        } else if (!same) {
            gfix_add(&grad_fix[3 * i + 0], gx); gfix_add(&grad_fix[3 * j + 0], -gx);
            gfix_add(&grad_fix[3 * i + 1], gy); gfix_add(&grad_fix[3 * j + 1], -gy);
            gfix_add(&grad_fix[3 * i + 2], gz); gfix_add(&grad_fix[3 * j + 2], -gz);
        }
    }
    if (GRAD && WANT_V) {
        __shared__ double red[256];
        const int tid = threadIdx.y * blockDim.x + threadIdx.x;
        const int nthr = blockDim.x * blockDim.y;   // 256 (power of two, launch below)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                red[tid] = v[a][b];
                __syncthreads();
                for (int st = nthr / 2; st > 0; st >>= 1) {
                    if (tid < st) red[tid] += red[tid + st];
                    __syncthreads();
                }
                if (tid == 0) gfix_add(&vir_fix[3 * a + b], red[0]);
                __syncthreads();
            }
    }
}

__global__ void k_rep_rows(int nat, const double* __restrict__ epair, double* __restrict__ erow)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    double e = 0.0;
    for (int j = 0; j <= i; ++j) e += epair[static_cast<size_t>(i) * nat + j];
    erow[i] = e;
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB H1 (Claude Generated, Nov 2026): H0/Pulay gradient over the images, section 2b  *
 *  of XTB::calculateGradientPeriodic. One thread per AO pair (mu, nu) with atom(mu) <= atom(nu),   *
 *  s/p shells only (a cell refuses d shells). Per image d = d0 - T (images as k_overlap_h0_pbc, r2  *
 *  without FMA for the cutoff decisions; T = 0 skipped on the same atom) the image overlap S_T and  *
 *  its derivative at the image position x_i - d, h_factor = hs pi_a(r) pi_b(r), the shpoly term,   *
 *  and with MP the GFN2 multipole-integral Pulay term (dR = x_image - x_i = -d, the statements of  *
 *  d_grad_h0_pulay_pair). Same atom: weight 1/2, dE/dCN always, the derivative only for the        *
 *  virial. Image sum in registers; gradient and dE/dCN by gfix_add (order independent), virial      *
 *  -G (x) d by the fixed-order block tree. Not bitwise to the host loop (summation order).         *
 * ---------------------------------------------------------------------------------------------- */
template <bool WANT_V, bool MP>
__global__ void k_grad_h0_pulay_pbc(
    int nao, int is_gfn2, const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
    const int* __restrict__ ang_sh, const int* __restrict__ iao_sh,
    const int* __restrict__ sh_nprim, const int* __restrict__ sh_prim_off,
    const double* __restrict__ prim_alpha, const double* __restrict__ prim_coeff,
    const double* __restrict__ sh_zeta, const double* __restrict__ shpoly, const double* __restrict__ kcn,
    const double* __restrict__ se, const int* __restrict__ z, const int* __restrict__ valence,
    const double* __restrict__ xyz, const double* __restrict__ P, const double* __restrict__ W,
    const double* __restrict__ v_ao, const double* __restrict__ v_dp, const double* __restrict__ v_qp,
    double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2, int only_same,
    double* __restrict__ grad_fix, double* __restrict__ dEdcn_fix, double* __restrict__ vir_fix)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    const int nu = blockIdx.y * blockDim.y + threadIdx.y;
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    bool active = (mu < nao && nu < nao) && ao2at[mu] <= ao2at[nu] && (!only_same || ao2at[mu] == ao2at[nu]);   // only_same: rest by k_grad_h0_shellpair
    int a = 0, b = 0, iat = 0, jat = 0, la = 0, lb = 0, ta = -1, tb = -1;
    if (active) {
        a = ao2sh[mu]; b = ao2sh[nu]; iat = ao2at[mu]; jat = ao2at[nu];
        la = ang_sh[a]; lb = ang_sh[b];
        ta = d_ao_to_type(la, mu - iao_sh[a]);
        tb = d_ao_to_type(lb, nu - iao_sh[b]);
        active = (ta >= 0 && tb >= 0);
    }
    if (active) {
        const bool same = (iat == jat);
        const double wself = same ? 0.5 : 1.0;
        const double xa = xyz[3 * iat + 0], ya = xyz[3 * iat + 1], za = xyz[3 * iat + 2];
        const double avg_eps = 0.5 * (se[a] + se[b]);
        const int zi = z[iat], zj = z[jat];
        double hs;
        if (is_gfn2 == 0) {
            const bool vi = valence[a] != 0, vj = valence[b] != 0;
            if (vi && vj) {
                double den = c_pauling[zi - 1] - c_pauling[zj - 1]; den *= den;
                hs = d_kpair_gfn1(zi, zj) * d_kshell_gfn1(la, lb) * (1.0 + (-7.0e-3) * den);
            } else if (vi && !vj) {
                hs = 0.5 * (d_kshell_gfn1(la, la) + 2.85);
            } else if (!vi && vj) {
                hs = 0.5 * (d_kshell_gfn1(lb, lb) + 2.85);
            } else {
                hs = 2.85;
            }
        } else {
            double den = c_pauling[zi - 1] - c_pauling[zj - 1]; den *= den;
            const double enp = 1.0 + 2.0e-2 * den;
            const double km  = d_kshell_gfn2(la, lb) * enp;
            const double za_ = sh_zeta[a], zb_ = sh_zeta[b];
            hs = pow(2.0 * sqrt(za_ * zb_) / (za_ + zb_), 0.5) * km;
        }
        const double rad_sum = c_atomic_rad[zi - 1] + c_atomic_rad[zj - 1];
        const double* pa_alpha = prim_alpha + sh_prim_off[a];
        const double* pa_coeff = prim_coeff + sh_prim_off[a];
        const int npa = sh_nprim[a];
        const double* pb_alpha = prim_alpha + sh_prim_off[b];
        const double* pb_coeff = prim_coeff + sh_prim_off[b];
        const int npb = sh_nprim[b];
        const size_t mn = static_cast<size_t>(mu) + static_cast<size_t>(nu) * nao;
        const size_t mn_lo = (mu >= nu) ? mn : static_cast<size_t>(nu) + static_cast<size_t>(mu) * nao;   // W: lower
        const double Pmn = P[mn], Wmn = W[mn_lo];
        const double vsum = v_ao[mu] + v_ao[nu];
        double d0x = xa - xyz[3 * jat], d0y = ya - xyz[3 * jat + 1], d0z = za - xyz[3 * jat + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        double gx = 0.0, gy = 0.0, gz = 0.0, cn_acc = 0.0;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r = sqrt(r2);
            const double rr = sqrt(r / rad_sum);
            const double pi_a = 1.0 + shpoly[a] * rr, pi_b = 1.0 + shpoly[b] * rr;
            const double h_factor = hs * (pi_a * pi_b);
            const double xb = xa - dx, yb = ya - dy, zb = za - dz;
            const double S_T = d_cgto_overlap(pa_alpha, pa_coeff, npa, pb_alpha, pb_coeff, npb, xa, ya, za, xb, yb, zb,
                                              ta, tb);
            cn_acc += h_factor * S_T;
            if (same && !WANT_V) continue;
            const double h_av = avg_eps * h_factor;
            const double dlog_pi_dr_r = (shpoly[a] / pi_a + shpoly[b] / pi_b) * rr / (2.0 * r2);
            double dS[3];
            d_cgto_overlap_grad(pa_alpha, pa_coeff, npa, pb_alpha, pb_coeff, npb, xa, ya, za, xb, yb, zb, ta, tb, dS);
            const double sval = 2.0 * Pmn * h_av - 2.0 * Wmn - Pmn * vsum;
            double G[3] = { sval * dS[0], sval * dS[1], sval * dS[2] };
            if (MP) {
                double D_mp[3], dD_dA[3][3], dQ_dA[3][6];
                d_cgto_multipole_grad_transformed(pa_alpha, pa_coeff, npa, pb_alpha, pb_coeff, npb,
                                                  xa, ya, za, xb, yb, zb, ta, tb, D_mp, dD_dA, dQ_dA);
                const double dR[3] = { xb - xa, yb - ya, zb - za };
                const int qa6[6] = { 0, 0, 1, 0, 1, 2 }, qb6[6] = { 0, 1, 1, 2, 2, 2 };
                for (int l = 0; l < 3; ++l) {
                    double tt = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        tt += dD_dA[l][k] * v_dp[k + jat * 3];
                        const double dDiat = dD_dA[l][k] + dR[k] * dS[l] - (k == l ? S_T : 0.0);
                        tt += dDiat * v_dp[k + iat * 3];
                    }
                    double dqr[6];
                    for (int q = 0; q < 6; ++q) {
                        const int qa = qa6[q], qb = qb6[q];
                        dqr[q] = -(qb == l ? D_mp[qa] : 0.0) + dR[qb] * dD_dA[l][qa]
                               - (qa == l ? D_mp[qb] : 0.0) + dR[qa] * dD_dA[l][qb]
                               + (-(qa == l ? dR[qb] : 0.0) - (qb == l ? dR[qa] : 0.0)) * S_T
                               + dR[qa] * dR[qb] * dS[l];
                    }
                    const double dtr_c = 0.5 * (dqr[0] + dqr[2] + dqr[5]);
                    for (int q = 0; q < 6; ++q) {
                        const bool is_diag = (qa6[q] == qb6[q]);
                        tt += dQ_dA[l][q] * v_qp[q + jat * 6];
                        const double dQiat = dQ_dA[l][q] + 1.5 * dqr[q] - (is_diag ? dtr_c : 0.0);
                        tt += dQiat * v_qp[q + iat * 6];
                    }
                    G[l] -= Pmn * tt;
                }
            }
            const double shp = 2.0 * Pmn * (h_av * S_T) * dlog_pi_dr_r;
            const double Gx = wself * (G[0] + shp * dx);
            const double Gy = wself * (G[1] + shp * dy);
            const double Gz = wself * (G[2] + shp * dz);
            if (!same) { gx += Gx; gy += Gy; gz += Gz; }
            if (WANT_V) {
                const double Gv[3] = { Gx, Gy, Gz }, d[3] = { dx, dy, dz };
                for (int p = 0; p < 3; ++p)
                    for (int q = 0; q < 3; ++q) v[p][q] -= Gv[p] * d[q];
            }
        }
        if (!same) {
            gfix_add(&grad_fix[3 * iat + 0], gx); gfix_add(&grad_fix[3 * jat + 0], -gx);
            gfix_add(&grad_fix[3 * iat + 1], gy); gfix_add(&grad_fix[3 * jat + 1], -gy);
            gfix_add(&grad_fix[3 * iat + 2], gz); gfix_add(&grad_fix[3 * jat + 2], -gz);
        }
        if (cn_acc != 0.0) {
            const double cn_c = wself * Pmn * cn_acc;
            gfix_add(&dEdcn_fix[iat], (-kcn[a]) * cn_c);
            gfix_add(&dEdcn_fix[jat], (-kcn[b]) * cn_c);
        }
    }
    if (WANT_V) {
        __shared__ double red[256];
        const int tid = threadIdx.y * blockDim.x + threadIdx.x;
        const int nthr = blockDim.x * blockDim.y;   // 256 (power of two, launch below)
        for (int p = 0; p < 3; ++p)
            for (int q = 0; q < 3; ++q) {
                red[tid] = v[p][q];
                __syncthreads();
                for (int st = nthr / 2; st > 0; st >>= 1) {
                    if (tid < st) red[tid] += red[tid + st];
                    __syncthreads();
                }
                if (tid == 0) gfix_add(&vir_fix[3 * p + q], red[0]);
                __syncthreads();
            }
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB C1 (Claude Generated, Nov 2026): dE/dCN chain rule of the periodic D4 EN-       *
 *  weighted covalent CN, curcuma::dispersion::addD4CovalentCNGradientPeriodic on the device. The   *
 *  layout of k_cnchain_pbc (one thread per pair j < i, j <= i with the virial: self images enter   *
 *  only there; image sum in registers, gradient by gfix_add, virial by the fixed-order block tree) *
 *  with the D4 counting function dcount/dr = den k_n / sqrt(pi) exp(-(k_n (r/R - 1))^2) / R,      *
 *  den = k4 exp(-(|EN_i - EN_j| + k5)^2 / k6). rcov[i] = rad[Z_i] (0: atom skipped, as Z out of     *
 *  range on the host).                                                                             *
 * ---------------------------------------------------------------------------------------------- */
template <bool WANT_V>
__global__ void k_d4cnfold_pbc(int nat, const double* __restrict__ xyz, const double* __restrict__ rcov,
                               const double* __restrict__ en, const double* __restrict__ dEdcn, double kn,
                               double k4, double k5, double k6, double Lx, double Ly, double Lz, int ntr,
                               const double* __restrict__ trans, double cut2, double* __restrict__ grad_fix,
                               double* __restrict__ vir_fix)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = (i < nat && (WANT_V ? j <= i : j < i)) && rcov[i] > 0.0 && rcov[j] > 0.0;
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    if (active) {
        const double hlfosqrtpi = 1.0 / 1.7724538509055159;
        const bool same = (i == j);
        const double rc = rcov[i] + rcov[j];
        const double te = fabs(en[i] - en[j]) + k5;
        const double den = k4 * exp(-(te * te) / k6);
        const double dsum = same ? dEdcn[i] : dEdcn[i] + dEdcn[j];
        double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        double gx = 0.0, gy = 0.0, gz = 0.0;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r = sqrt(r2);
            const double u = kn * (r / rc - 1.0);
            const double dcountf = den * (-kn * hlfosqrtpi * exp(-(u * u))) / rc;
            const double factor = dsum * dcountf / r;
            if (!same) { gx += factor * dx; gy += factor * dy; gz += factor * dz; }
            if (WANT_V) {
                const double G[3] = { factor * dx, factor * dy, factor * dz }, d[3] = { dx, dy, dz };
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) v[a][b] -= G[a] * d[b];
            }
        }
        if (!same) {
            gfix_add(&grad_fix[3 * i + 0], gx); gfix_add(&grad_fix[3 * j + 0], -gx);
            gfix_add(&grad_fix[3 * i + 1], gy); gfix_add(&grad_fix[3 * j + 1], -gy);
            gfix_add(&grad_fix[3 * i + 2], gz); gfix_add(&grad_fix[3 * j + 2], -gz);
        }
    }
    if (WANT_V) {
        __shared__ double red[256];
        const int tid = threadIdx.y * blockDim.x + threadIdx.x;
        const int nthr = blockDim.x * blockDim.y;   // 256 (power of two, launch below)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                red[tid] = v[a][b];
                __syncthreads();
                for (int st = nthr / 2; st > 0; st >>= 1) {
                    if (tid < st) red[tid] += red[tid + st];
                    __syncthreads();
                }
                if (tid == 0) gfix_add(&vir_fix[3 * a + b], red[0]);
                __syncthreads();
            }
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G5c (Claude Generated, Nov 2026): CN chain rule of the periodic H0 CN, section 4 *
 *  of XTB::calculateGradientPeriodic. One thread per pair j < i (j <= i with the virial: self      *
 *  images enter only there); the image sum of a pair is formed in registers, then added to the     *
 *  gradient with gfix_add (order independent); the virial -factor d (x) d as the fixed-order block  *
 *  tree of k_mp_grad_pbc.                                                                          *
 * ---------------------------------------------------------------------------------------------- */
template <bool WANT_V>
__global__ void k_cnchain_pbc(int nat, const double* __restrict__ xyz, const double* __restrict__ rcov,
                              const double* __restrict__ dEdcn, double Lx, double Ly, double Lz, int ntr,
                              const double* __restrict__ trans, double cut2, int gfn1,
                              double* __restrict__ grad_fix, double* __restrict__ vir_fix)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = (i < nat && (WANT_V ? j <= i : j < i));
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    if (active) {
        const bool same = (i == j);
        const double rc = rcov[i] + rcov[j];
        const double dsum = same ? dEdcn[i] : dEdcn[i] + dEdcn[j];
        double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        double gx = 0.0, gy = 0.0, gz = 0.0;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r = sqrt(r2);
            double dcndr;
            if (gfn1) {
                const double k = 16.0;
                const double ef = exp(-k * (rc / r - 1.0));
                const double c = 1.0 / (1.0 + ef);
                dcndr = -c * (1.0 - c) * k * rc / r2;
            } else {
                const double ka = 10.0, kb = 20.0, rs = 2.0;
                const double ef1 = exp(-ka * (rc / r - 1.0));
                const double ef2 = exp(-kb * ((rc + rs) / r - 1.0));
                const double c1 = 1.0 / (1.0 + ef1), c2 = 1.0 / (1.0 + ef2);
                const double dc1dr = -c1 * (1.0 - c1) * ka * rc / r2;
                const double dc2dr = -c2 * (1.0 - c2) * kb * (rc + rs) / r2;
                dcndr = dc1dr * c2 + c1 * dc2dr;
            }
            const double factor = dsum * dcndr / r;
            if (!same) { gx += factor * dx; gy += factor * dy; gz += factor * dz; }
            if (WANT_V) {
                const double G[3] = { factor * dx, factor * dy, factor * dz }, d[3] = { dx, dy, dz };
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) v[a][b] -= G[a] * d[b];
            }
        }
        if (!same) {
            gfix_add(&grad_fix[3 * i + 0], gx); gfix_add(&grad_fix[3 * j + 0], -gx);
            gfix_add(&grad_fix[3 * i + 1], gy); gfix_add(&grad_fix[3 * j + 1], -gy);
            gfix_add(&grad_fix[3 * i + 2], gz); gfix_add(&grad_fix[3 * j + 2], -gz);
        }
    }
    if (WANT_V) {
        __shared__ double red[256];
        const int tid = threadIdx.y * blockDim.x + threadIdx.x;
        const int nthr = blockDim.x * blockDim.y;   // 256 (power of two, launch below)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                red[tid] = v[a][b];
                __syncthreads();
                for (int st = nthr / 2; st > 0; st >>= 1) {
                    if (tid < st) red[tid] += red[tid + st];
                    __syncthreads();
                }
                if (tid == 0) gfix_add(&vir_fix[3 * a + b], red[0]);
                __syncthreads();
            }
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G2 (Claude Generated, Nov 2026): periodic shell gamma on the device, the       *
 *  formulas of XTB::buildGammaMatrixPeriodic / EwaldSum::matrix (xtb_periodic.cpp, ewald.cpp).    *
 *  1. k_ewald_phase: M(i, kk) = sqrt(2 w_k) cos(k.r_i), M(i, nb + kk) = sqrt(2 w_k) sin(k.r_i) for *
 *     a block of nb k vectors; A_lower += M M^T by cublasDsyrk (deterministic, no atomics).        *
 *  2. k_ewald_finish: per pair i >= j the real-space erfc(a r)/r under the minimum image for       *
 *     r < r_cut, self -2a/sqrt(pi) on the diagonal, background -pi/(a^2 V); writes both mirrors.   *
 *  3. k_gamma_pbc: per shell pair js <= is A(iat, jat) + sum_T fsw(r) [KO(r) - 1/r] (images of    *
 *     PBCUtils::forEachImage, T = 0 first, self T = 0 skipped) + the on-atom hardness.            *
 *  Every element is written by one thread: run to run bitwise.                                     *
 * ---------------------------------------------------------------------------------------------- */
__global__ void k_ewald_phase(int n, int nb, const double* __restrict__ ktab, const double* __restrict__ xyz,
                              double* __restrict__ M)
{
    const long long t = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (t >= static_cast<long long>(n) * nb) return;
    const int kk = static_cast<int>(t / n);
    const int i = static_cast<int>(t - static_cast<long long>(kk) * n);
    const double* kv = ktab + 4 * kk;
    const double arg = kv[0] * xyz[3 * i] + kv[1] * xyz[3 * i + 1] + kv[2] * xyz[3 * i + 2];
    double s, c;
    sincos(arg, &s, &c);
    const double sw = sqrt(2.0 * kv[3]);
    M[static_cast<size_t>(kk) * n + i] = sw * c;
    M[static_cast<size_t>(nb + kk) * n + i] = sw * s;
}

__global__ void k_ewald_finish(int n, const double* __restrict__ xyz, double Lx, double Ly, double Lz, double alpha,
                               double rc2, int ntr, const double* __restrict__ trans, double cself, double cbg, double* __restrict__ A)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || j > i) return;
    const size_t ij = static_cast<size_t>(j) * n + i;   // column-major, lower triangle (i >= j)
    double v = A[ij];
    {
        double dx = xyz[3 * j] - xyz[3 * i], dy = xyz[3 * j + 1] - xyz[3 * i + 1], dz = xyz[3 * j + 2] - xyz[3 * i + 2];
        double s = dx * (1.0 / Lx); s -= rint(s); dx = Lx * s;
        s = dy * (1.0 / Ly); s -= rint(s); dy = Ly * s;
        s = dz * (1.0 / Lz); s -= rint(s); dz = Lz * s;
        for (int t = i == j ? 1 : 0; t < ntr; ++t) {
            const double x = dx - trans[3 * t], y = dy - trans[3 * t + 1], z = dz - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(x, x), __dmul_rn(y, y)), __dmul_rn(z, z));
            if (r2 < rc2) {
                const double r = sqrt(r2);
                v += erfc(alpha * r) * (1.0 / r);
            }
        }
    }
    if (i == j) v -= cself;
    v -= cbg;
    A[ij] = v;
    A[static_cast<size_t>(i) * n + j] = v;
}

__device__ __forceinline__ double d_ko_switch(double r, double rcut)
{
    const double offset = 1.0;
    if (r < rcut - offset) return 1.0;
    if (r > rcut) return 0.0;
    const double x = (r - (rcut - offset)) / offset;
    return -6.0 * x * x * x * x * x + 15.0 * x * x * x * x - 10.0 * x * x * x + 1.0;
}

__global__ void k_gamma_pbc(int nsh, int nat, const int* __restrict__ sh2at, const double* __restrict__ g,
                            int harmonic, double gexp, const double* __restrict__ A, const double* __restrict__ xyz,
                            double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans, double rcut,
                            double* __restrict__ gamma)
{
    const int is = blockIdx.y * blockDim.y + threadIdx.y;
    const int js = blockIdx.x * blockDim.x + threadIdx.x;
    if (is >= nsh || js > is) return;
    const int iat = sh2at[is], jat = sh2at[js];
    double gam;
    if (is == js) gam = g[is];
    else if (harmonic) gam = (g[is] == 0.0 || g[js] == 0.0) ? 0.0 : 2.0 / (1.0 / g[is] + 1.0 / g[js]);
    else gam = 0.5 * (g[is] + g[js]);
    const bool square = gexp == 2.0;   // GFN1 and GFN2
    const double gam_pow = square ? 1.0 / (gam * gam) : pow(gam, -gexp);
    const double inv_gexp = 1.0 / gexp;
    const double cut2 = rcut * rcut;
    double d0x = xyz[3 * iat] - xyz[3 * jat], d0y = xyz[3 * iat + 1] - xyz[3 * jat + 1], d0z = xyz[3 * iat + 2] - xyz[3 * jat + 2];
    double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
    s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
    s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
    double ko = 0.0;
    for (int t = (iat == jat) ? 1 : 0; t < ntr; ++t) {
        const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
        const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
        if (r2 >= cut2 || r2 < 1.0e-24) continue;
        const double r1 = sqrt(r2);
        const double f = d_ko_switch(r1, rcut);
        if (f == 0.0) continue;
        ko += f * ((square ? 1.0 / sqrt(r2 + gam_pow) : pow(pow(r1, gexp) + gam_pow, -inv_gexp)) - 1.0 / r1);
    }
    double val = A[static_cast<size_t>(jat) * nat + iat] + ko;
    if (iat == jat) val += gam;
    gamma[static_cast<size_t>(js) * nsh + is] = val;
    gamma[static_cast<size_t>(is) * nsh + js] = val;
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB H2 (Claude Generated, Nov 2026): section 3 of XTB::calculateGradientPeriodic on  *
 *  the device. Point-charge Ewald gradient and strain derivative (EwaldSum::realSpaceRange /        *
 *  reciprocalRange / realSpaceVirialRange / reciprocalVirialRange, ewald.cpp):                       *
 *  k_ewg_real: one thread per pair lo < hi, d = r_hi - r_lo under the minimum image, r2 < rc2,     *
 *    dK = -erfc(a r)/r^2 - (2 a/sqrt pi) exp(-a^2 r^2)/r, f = q q dK/r, grad_lo -= f d, grad_hi +=  *
 *    f d, Xi += -f d (x) d.                                                                        *
 *  k_ewg_sf: one block per k, S(k) = sum q_i e^{i k.r_i} by a fixed-order block tree.              *
 *  k_ewg_kvir: one block, E_k [delta_ab - 2 k_a k_b (1/k^2 + 1/(4 a^2))] summed over k.            *
 *  k_ewg_kgrad: one thread per atom, sum_k 2 w q_i (c_i S_i - s_i S_r) k in k order.               *
 *  k_ko_grad_pbc: Klopman-Ohno remainder f (gamma - 1/r) per shell pair js <= is over the images of *
 *    the switch radius (forEachImage order), self images (same atom) only for the virial, weights  *
 *    as the host loop. Gradients and virial in fixed point (gfix_add): run to run bitwise.         *
 * ---------------------------------------------------------------------------------------------- */
template <bool WANT_V>
__global__ void k_ewg_real(int nat, const double* __restrict__ xyz, const double* __restrict__ q, double Lx, double Ly,
                           double Lz, double alpha, double rc2, int ntr, const double* __restrict__ trans, double* __restrict__ grad_fix, double* __restrict__ vir_fix)
{
    const int hi = blockIdx.y * blockDim.y + threadIdx.y;
    const int lo = blockIdx.x * blockDim.x + threadIdx.x;
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    if (hi < nat && (WANT_V ? lo <= hi : lo < hi)) {   // an atom and its own images: virial only
        const bool same = lo == hi;
        const double weight = same ? 0.5 : 1.0;
        double gx = 0.0, gy = 0.0, gz = 0.0;
        const double kGauss = 2.0 * alpha / 1.7724538509055159;
        double d0x = xyz[3 * hi] - xyz[3 * lo], d0y = xyz[3 * hi + 1] - xyz[3 * lo + 1], d0z = xyz[3 * hi + 2] - xyz[3 * lo + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
        const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
        const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
        if (r2 < rc2) {
            const double r = sqrt(r2);
            const double inv_r = 1.0 / r;
            const double dK = -erfc(alpha * r) * inv_r * inv_r
                              - kGauss * exp(-alpha * alpha * r2) * inv_r;
            const double f = q[lo] * q[hi] * dK / r;
            gx += f * dx; gy += f * dy; gz += f * dz;
            if (WANT_V) {
                const double d[3] = { dx, dy, dz };
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) v[a][b] -= weight * f * d[a] * d[b];
            }
        }
        }
        if (!same) {
            gfix_add(&grad_fix[3 * lo + 0], -gx); gfix_add(&grad_fix[3 * hi + 0], gx);
            gfix_add(&grad_fix[3 * lo + 1], -gy); gfix_add(&grad_fix[3 * hi + 1], gy);
            gfix_add(&grad_fix[3 * lo + 2], -gz); gfix_add(&grad_fix[3 * hi + 2], gz);
        }
    }
    if (WANT_V) {
        __shared__ double red[256];
        const int tid = threadIdx.y * blockDim.x + threadIdx.x;
        const int nthr = blockDim.x * blockDim.y;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                red[tid] = v[a][b];
                __syncthreads();
                for (int st = nthr / 2; st > 0; st >>= 1) {
                    if (tid < st) red[tid] += red[tid + st];
                    __syncthreads();
                }
                if (tid == 0) gfix_add(&vir_fix[3 * a + b], red[0]);
                __syncthreads();
            }
    }
}

__global__ void k_ewg_sf(int nat, const double* __restrict__ xyz, const double* __restrict__ q,
                         const double* __restrict__ ktab, double* __restrict__ sf)
{
    const int kk = blockIdx.x;
    const double* kv = ktab + 4 * kk;
    double sr = 0.0, si = 0.0;
    for (int i = threadIdx.x; i < nat; i += blockDim.x) {
        double sn, cs;
        sincos(kv[0] * xyz[3 * i] + kv[1] * xyz[3 * i + 1] + kv[2] * xyz[3 * i + 2], &sn, &cs);
        sr += q[i] * cs;
        si += q[i] * sn;
    }
    __shared__ double rr[256], ri[256];
    rr[threadIdx.x] = sr; ri[threadIdx.x] = si;
    __syncthreads();
    for (int st = blockDim.x / 2; st > 0; st >>= 1) {
        if (threadIdx.x < st) { rr[threadIdx.x] += rr[threadIdx.x + st]; ri[threadIdx.x] += ri[threadIdx.x + st]; }
        __syncthreads();
    }
    if (threadIdx.x == 0) { sf[2 * kk] = rr[0]; sf[2 * kk + 1] = ri[0]; }
}

__global__ void k_ewg_kvir(int nk, const double* __restrict__ ktab, const double* __restrict__ sf, double alpha,
                           double* __restrict__ vir_fix)
{
    const double inv_4a2 = 1.0 / (4.0 * alpha * alpha);
    double v[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
    for (int kk = threadIdx.x; kk < nk; kk += blockDim.x) {
        const double* kv = ktab + 4 * kk;
        const double Sr = sf[2 * kk], Si = sf[2 * kk + 1];
        const double ek = kv[3] * (Sr * Sr + Si * Si);
        const double k2 = kv[0] * kv[0] + kv[1] * kv[1] + kv[2] * kv[2];
        const double c = 2.0 * (1.0 / k2 + inv_4a2);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) v[3 * a + b] += ek * ((a == b ? 1.0 : 0.0) - c * kv[a] * kv[b]);
    }
    __shared__ double red[256];
    for (int e = 0; e < 9; ++e) {
        red[threadIdx.x] = v[e];
        __syncthreads();
        for (int st = blockDim.x / 2; st > 0; st >>= 1) {
            if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
            __syncthreads();
        }
        if (threadIdx.x == 0) gfix_add(&vir_fix[e], red[0]);
        __syncthreads();
    }
}

__global__ void k_ewg_kgrad(int nat, int nk, const double* __restrict__ xyz, const double* __restrict__ q,
                            const double* __restrict__ ktab, const double* __restrict__ sf, double* __restrict__ grad_fix)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const double x = xyz[3 * i], y = xyz[3 * i + 1], z = xyz[3 * i + 2], qi = q[i];
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (int kk = 0; kk < nk; ++kk) {
        const double* kv = ktab + 4 * kk;
        double sn, cs;
        sincos(kv[0] * x + kv[1] * y + kv[2] * z, &sn, &cs);
        const double g = 2.0 * kv[3] * qi * (cs * sf[2 * kk + 1] - sn * sf[2 * kk]);
        gx += g * kv[0]; gy += g * kv[1]; gz += g * kv[2];
    }
    gfix_add(&grad_fix[3 * i + 0], gx);
    gfix_add(&grad_fix[3 * i + 1], gy);
    gfix_add(&grad_fix[3 * i + 2], gz);
}

template <bool WANT_V>
__global__ void k_ko_grad_pbc(int nsh, const int* __restrict__ sh2at, const double* __restrict__ g, int harmonic,
                              double gexp, const double* __restrict__ q_sh, const double* __restrict__ xyz, double Lx,
                              double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2, double rcut,
                              double* __restrict__ grad_fix, double* __restrict__ vir_fix)
{
    // one block per shell over all partners, one fixed-point addition per block: pairs added to both atoms collide on Intel GPUs (Dec 2026)
    const int is = blockIdx.x;
    if (is >= nsh) return;
    const int iat = sh2at[is];
    const bool square = gexp == 2.0;   // GFN1 and GFN2
    double sum[12] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };   // gradient of atom iat, virial
    for (int js = threadIdx.x; js < nsh; js += blockDim.x) {
        const int jat = sh2at[js];
        const bool same_atom = iat == jat;
        if (same_atom && !WANT_V) continue;
        double d0x = xyz[3 * iat] - xyz[3 * jat], d0y = xyz[3 * iat + 1] - xyz[3 * jat + 1], d0z = xyz[3 * iat + 2] - xyz[3 * jat + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        for (int t = same_atom ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r1 = sqrt(r2);
            const double f = d_ko_switch(r1, rcut);
            if (f == 0.0) continue;
            double gam;
            if (is == js) gam = g[is];
            else if (harmonic) gam = (g[is] == 0.0 || g[js] == 0.0) ? 0.0 : 2.0 / (1.0 / g[is] + 1.0 / g[js]);
            else gam = 0.5 * (g[is] + g[js]);
            const double gam_pow = square ? 1.0 / (gam * gam) : pow(gam, -gexp);
            const double gamma = square ? 1.0 / sqrt(r2 + gam_pow) : pow(pow(r1, gexp) + gam_pow, -1.0 / gexp);
            const double dgamma_dr = square ? -gamma * gamma * gamma * r1 : -pow(r1, gexp - 2.0) * pow(gamma, gexp + 1.0) * r1;
            double df = 0.0;
            if (r1 > rcut - 1.0 && r1 < rcut) {
                const double x = r1 - (rcut - 1.0);
                df = -30.0 * x * x * x * x + 60.0 * x * x * x - 30.0 * x * x;
            }
            const double dko = df * (gamma - 1.0 / r1) + f * (dgamma_dr + 1.0 / r2);
            const double force = q_sh[is] * q_sh[js] * dko / r1;
            const double d[3] = { dx, dy, dz };
            for (int a = 0; a < 3; ++a) {
                if (!same_atom) sum[a] += force * d[a];
                if (WANT_V)
                    for (int b = 0; b < 3; ++b) sum[3 + 3 * a + b] -= 0.5 * force * d[a] * d[b];   // every pair twice
            }
        }
    }
    __shared__ double red[128];
    for (int c = 0; c < (WANT_V ? 12 : 3); ++c) {
        red[threadIdx.x] = sum[c];
        __syncthreads();
        for (int st = blockDim.x / 2; st > 0; st >>= 1) {
            if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
            __syncthreads();
        }
        if (threadIdx.x == 0) gfix_add(c < 3 ? &grad_fix[3 * iat + c] : &vir_fix[c - 3], red[0]);
        __syncthreads();
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB H3 (Claude Generated, Nov 2026): periodic coordination number of the H0         *
 *  (XTB::computeCoordinationNumbersPeriodic). One block per atom i, 128 threads stride over j and   *
 *  its images (T = 0 skipped for j = i, r2 < cut2), fixed-order block tree (no atomics). mode 0: GFN2 product   *
 *  of two logistic counts 1/(1+e^{-10 (rc/r-1)}) 1/(1+e^{-20 ((rc+2)/r-1)}); mode 1: GFN1         *
 *  1/(1+e^{-16 (rc/r-1)}). rc = rcov_i + rcov_j. Not bitwise to the host (summation order).        *
 * ---------------------------------------------------------------------------------------------- */
__global__ void k_cn_pbc(int nat, const double* __restrict__ xyz, const double* __restrict__ rcov, double Lx, double Ly,
                         double Lz, int ntr, const double* __restrict__ trans, double cut2, int mode,
                         double* __restrict__ cn)
{
    const int i = blockIdx.x;   // one block per atom, the threads stride over j, fixed-order block tree
    if (i >= nat) return;
    double acc = 0.0;
    for (int j = threadIdx.x; j < nat; j += blockDim.x) {
        const double rc = rcov[i] + rcov[j];
        double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        for (int t = (i == j) ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r = sqrt(r2);
            if (mode == 1) acc += 1.0 / (1.0 + exp(-16.0 * (rc / r - 1.0)));
            else acc += (1.0 / (1.0 + exp(-10.0 * (rc / r - 1.0)))) * (1.0 / (1.0 + exp(-20.0 * ((rc + 2.0) / r - 1.0))));
        }
    }
    __shared__ double red[128];
    red[threadIdx.x] = acc;
    __syncthreads();
    for (int st = blockDim.x / 2; st > 0; st >>= 1) {
        if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
        __syncthreads();
    }
    if (threadIdx.x == 0) cn[i] = red[0];
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G3 (Claude Generated, Nov 2026): periodic GFN2 multipole interaction matrices  *
 *  on the device, statement for statement the pair body of XTB::buildMultipoleInteractionMatrices *
 *  Periodic (xtb_periodic.cpp): reciprocal part over the host k list (weights kexp, P2b factors)   *
 *  and the direct box translations. One thread per pair jat <= iat writes both mirrored elements  *
 *  (every element once: deterministic). Output column-major nat x nat blocks out[18][nat*nat]:    *
 *  sd 0-2, dd 3-11 (a*3+b), sq 12-17. The self terms on the diagonal are added by the host.        *
 * ---------------------------------------------------------------------------------------------- */
// cos and sin of k.x per atom, ph[2 (i nk + k)] (Claude Generated, Dec 2026)
__global__ void k_mp_phases(int nat, int nk, const double* __restrict__ xyz, const double* __restrict__ k, double* __restrict__ ph)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nat * nk) return;
    const int i = e / nk, t = e % nk;
    double sn, cs;
    sincos(xyz[3 * i] * k[3 * t] + xyz[3 * i + 1] * k[3 * t + 1] + xyz[3 * i + 2] * k[3 * t + 2], &sn, &cs);
    ph[2 * e] = cs;
    ph[2 * e + 1] = sn;
}

__global__ void k_mp_amat_pbc(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                              double Lx, double Ly, double Lz,
                              int ndt, const double* __restrict__ dtrans, int nrt, const double* __restrict__ rtrans,
                              const double* __restrict__ kexp, const double* __restrict__ ph, double alpha, double dmp3, double dmp5,
                              double sd_f, double sq_f, double fac, double* __restrict__ out_sd, double* __restrict__ out_dd, double* __restrict__ out_sq)
{
    const int iat = blockIdx.y * blockDim.y + threadIdx.y;
    const int jat = blockIdx.x * blockDim.x + threadIdx.x;
    if (iat >= nat || jat > iat) return;
    const double kSqrtPi_d = 1.7724538509055159;
    const double eps_r = 1.4901161193847656e-08;
    const double alp2 = alpha * alpha;
    double v0x = xyz[3*iat] - xyz[3*jat], v0y = xyz[3*iat+1] - xyz[3*jat+1], v0z = xyz[3*iat+2] - xyz[3*jat+2];
    { double s = v0x * (1.0 / Lx); s -= rint(s); v0x = Lx * s; }
    { double s = v0y * (1.0 / Ly); s -= rint(s); v0y = Ly * s; }
    { double s = v0z * (1.0 / Lz); s -= rint(s); v0z = Lz * s; }
    const double rr = 0.5 * (mrad[jat] + mrad[iat]);
    double sd[3] = { 0, 0, 0 }, dd[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } }, sq[6] = { 0, 0, 0, 0, 0, 0 };
    dd[0][0] += fac / 6.0; dd[1][1] += fac / 6.0; dd[2][2] += fac / 6.0;
    sq[0] -= fac / 9.0; sq[2] -= fac / 9.0; sq[5] -= fac / 9.0;
    for (int t = 0; t < nrt; ++t) {
        const double kx = kexp[t];
        if (kx == 0.0) continue;
        const double gx = rtrans[3*t], gy = rtrans[3*t+1], gz = rtrans[3*t+2];
        const double *pi = ph + 2 * (static_cast<size_t>(iat) * nrt + t), *pj = ph + 2 * (static_cast<size_t>(jat) * nrt + t);   // k (x_i - x_j)
        const double cs = pi[0] * pj[0] + pi[1] * pj[1], sn = pi[1] * pj[0] - pi[0] * pj[1];
        const double sink = sn * kx, cosk = cs * kx;
        sd[0] += sd_f * gx * sink; sd[1] += sd_f * gy * sink; sd[2] += sd_f * gz * sink;
        const double kv[3] = { gx, gy, gz };
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) dd[a][b] += kv[a] * kv[b] * cosk;
        const double cq = sq_f * cosk;
        sq[0] += gx * gx * cq; sq[1] += 2.0 * gx * gy * cq; sq[2] += gy * gy * cq;
        sq[3] += 2.0 * gx * gz * cq; sq[4] += 2.0 * gy * gz * cq; sq[5] += gz * gz * cq;
    }
    for (int t = 0; t < ndt; ++t) {
        const double vx = v0x + dtrans[3*t], vy = v0y + dtrans[3*t+1], vz = v0z + dtrans[3*t+2];
        const double r1 = sqrt(vx * vx + vy * vy + vz * vz);
        if (r1 < eps_r) continue;
        const double g1 = 1.0 / r1, g3 = g1 * g1 * g1, g5 = g3 * g1 * g1;
        const double x1 = rr * g1, x2 = x1 * x1;
        const double fdmp3 = 1.0 / (1.0 + 6.0 * (dmp3 == 3.0 ? x2 * x1 : pow(x1, dmp3)));
        const double fdmp5 = 1.0 / (1.0 + 6.0 * (dmp5 == 4.0 ? x2 * x2 : pow(x1, dmp5)));
        const double arg = r1 * alpha, arg2 = arg * arg;
        const double expt = exp(-arg2) / kSqrtPi_d;
        const double erft = -erf(arg) * g1;
        const double e1 = g1 * g1 * (erft + 2.0 * expt * alpha);
        const double e2 = g1 * g1 * (e1 + 4.0 * expt * alp2 * alpha / 3.0);
        const double tmp3 = fdmp3 * g3 + e1;
        const double t5 = g5 * fdmp5 + e2;
        const double t3 = fdmp5 * g3 + e1;
        sd[0] += vx * tmp3; sd[1] += vy * tmp3; sd[2] += vz * tmp3;
        const double vv[3] = { vx, vy, vz };
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) dd[a][b] += ((a == b) ? t3 : 0.0) - vv[a] * vv[b] * 3.0 * t5;
        sq[0] += vx * vx * t5 - t3 / 3.0; sq[1] += 2.0 * vx * vy * t5; sq[2] += vy * vy * t5 - t3 / 3.0;
        sq[3] += 2.0 * vx * vz * t5; sq[4] += 2.0 * vy * vz * t5; sq[5] += vz * vz * t5 - t3 / 3.0;
    }
    const size_t n2 = static_cast<size_t>(nat) * nat;
    const size_t eji = static_cast<size_t>(jat) + static_cast<size_t>(iat) * nat;   // (jat, iat) column-major
    const size_t eij = static_cast<size_t>(iat) + static_cast<size_t>(jat) * nat;   // (iat, jat)
    for (int k = 0; k < 3; ++k) {
        out_sd[k * n2 + eji] = (iat == jat) ? 0.0 : sd[k];
        out_sd[k * n2 + eij] = (iat == jat) ? 0.0 : -sd[k];
    }
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            out_dd[(a * 3 + b) * n2 + eji] = dd[a][b];
            out_dd[(a * 3 + b) * n2 + eij] = dd[a][b];
        }
    for (int k = 0; k < 6; ++k) {
        out_sq[k * n2 + eji] = sq[k];
        out_sq[k * n2 + eij] = sq[k];
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G5a (Claude Generated, Nov 2026): periodic GFN2 multipole gradient on the      *
 *  device, the pair body (`pairTerms`) of XTB::addMultipoleGradientPeriodic statement for         *
 *  statement: reciprocal k list (gradient for iat != jat, strain for every pair), direct box      *
 *  translations, dE/d(mrad) per pair. One thread per pair jat <= iat; gradient and dE/d(mrad) by  *
 *  fixed-point accumulation (gfix_add, order independent), the virial as a fixed-order block sum   *
 *  of -dE/d(eps) added with gfix_add. Moments dp [3 nat] and qp [6 nat] atom-major.               *
 * ---------------------------------------------------------------------------------------------- */
template <bool WANT_V, bool KV = true, bool KG = true>
__global__ void k_mp_grad_pbc(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                              const double* __restrict__ qat, const double* __restrict__ dpat,
                              const double* __restrict__ qpat, double Lx, double Ly, double Lz,
                              int ndt, const double* __restrict__ dtrans, int nrt, const double* __restrict__ rtrans,
                              const double* __restrict__ kexp, double alp, double fac, double sd_f, double sq_f,
                              double dmp3, double dmp5, double* __restrict__ grad_fix, double* __restrict__ dEdr_fix,
                              double* __restrict__ vir_fix)
{
    const int iat = blockIdx.y * blockDim.y + threadIdx.y;
    const int jat = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = (iat < nat && jat <= iat);
    const double kSqrtPi_d = 1.7724538509055159;
    const double eps_r = 1.4901161193847656e-08;
    double dEde[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    if (active) {
        const double alp2 = alp * alp;
        double dG[3] = { 0.0, 0.0, 0.0 };
        double dE = 0.0;
        const double wself = (iat == jat) ? 0.5 : 1.0;
        double v0x = xyz[3*jat] - xyz[3*iat], v0y = xyz[3*jat+1] - xyz[3*iat+1], v0z = xyz[3*jat+2] - xyz[3*iat+2];
        { double s = v0x * (1.0 / Lx); s -= rint(s); v0x = Lx * s; }
        { double s = v0y * (1.0 / Ly); s -= rint(s); v0y = Ly * s; }
        { double s = v0z * (1.0 / Lz); s -= rint(s); v0z = Lz * s; }
        const double rr = 0.5 * (mrad[jat] + mrad[iat]);
        const double qi = qat[iat], qj = qat[jat];
        const double mi[3] = { dpat[3*iat], dpat[3*iat+1], dpat[3*iat+2] };
        const double mj[3] = { dpat[3*jat], dpat[3*jat+1], dpat[3*jat+2] };
        double ti[6], tj[6];
        for (int k = 0; k < 6; ++k) { ti[k] = qpat[6*iat+k]; tj[k] = qpat[6*jat+k]; }
        const double dpidpj = mi[0] * mj[0] + mi[1] * mj[1] + mi[2] * mj[2];

        if ((KG && iat != jat) || (WANT_V && KV)) {
            for (int t = 0; t < nrt; ++t) {
                const double w = kexp[t];
                if (w == 0.0) continue;
                const double kv[3] = { rtrans[3*t], rtrans[3*t+1], rtrans[3*t+2] };
                const double gv = v0x * kv[0] + v0y * kv[1] + v0z * kv[2];
                double sg, cg;
                sincos(gv, &sg, &cg);
                const double cosk = cg * w;
                const double sink = sg * w;
                const double dpiv = kv[0] * mi[0] + kv[1] * mi[1] + kv[2] * mi[2];
                const double dpjv = kv[0] * mj[0] + kv[1] * mj[1] + kv[2] * mj[2];
                const double dpiqj = dpiv * qj, qidpj = dpjv * qi;
                const double qiqpj = qi * (tj[0]*kv[0]*kv[0] + tj[2]*kv[1]*kv[1] + tj[5]*kv[2]*kv[2]
                                          + 2*tj[1]*kv[0]*kv[1] + 2*tj[3]*kv[0]*kv[2] + 2*tj[4]*kv[1]*kv[2]);
                const double qpiqj = qj * (ti[0]*kv[0]*kv[0] + ti[2]*kv[1]*kv[1] + ti[5]*kv[2]*kv[2]
                                          + 2*ti[1]*kv[0]*kv[1] + 2*ti[3]*kv[0]*kv[2] + 2*ti[4]*kv[1]*kv[2]);
                if (KG && iat != jat)
                    for (int c = 0; c < 3; ++c) {
                        dG[c] -= sd_f * kv[c] * cosk * (dpiqj - qidpj);
                        dG[c] += kv[c] * sink * dpiv * dpjv;
                        dG[c] += sq_f * kv[c] * sink * (qiqpj + qpiqj);
                    }
                if (WANT_V && KV) {
                    const double g2 = kv[0] * kv[0] + kv[1] * kv[1] + kv[2] * kv[2];
                    const double X = 2.0 / g2 + 0.5 / alp2;
                    const double tjk[3] = { tj[0]*kv[0] + tj[1]*kv[1] + tj[3]*kv[2], tj[1]*kv[0] + tj[2]*kv[1] + tj[4]*kv[2], tj[3]*kv[0] + tj[4]*kv[1] + tj[5]*kv[2] };
                    const double tik[3] = { ti[0]*kv[0] + ti[1]*kv[1] + ti[3]*kv[2], ti[1]*kv[0] + ti[2]*kv[1] + ti[4]*kv[2], ti[3]*kv[0] + ti[4]*kv[1] + ti[5]*kv[2] };
                    const double A = dpiqj - qidpj;
                    const double B = (iat != jat) ? (qiqpj + qpiqj) : qpiqj;
                    const double DDw = (iat != jat) ? 1.0 : 0.5;
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) {
                            const double wprime = w * (-(a == b ? 1.0 : 0.0) + kv[a] * kv[b] * X);
                            double dE_ab = 0.0;
                            if (iat != jat)
                                dE_ab += sd_f * sg * (wprime * A + w * (-(mi[a] * qj - mj[a] * qi) * kv[b]));
                            dE_ab += DDw * cg * (wprime * dpiv * dpjv + w * (-mi[a] * kv[b] * dpjv - dpiv * mj[a] * kv[b]));
                            const double Bprime = (iat != jat) ? -2.0 * (qi * tjk[a] + qj * tik[a]) * kv[b]
                                                                : -2.0 * qi * tik[a] * kv[b];
                            dE_ab += sq_f * cg * (wprime * B + w * Bprime);
                            dEde[a][b] += dE_ab;
                        }
                }
            }
            if (WANT_V && KV) {
                const double cdd = (iat != jat) ? (fac / 6.0) * dpidpj : 0.5 * (fac / 6.0) * dpidpj;
                for (int a = 0; a < 3; ++a) dEde[a][a] -= cdd;
            }
        }
        // closed form of the direct part (cell_sums.h, multipoleGradient), Dec 2026
        const double ip = 1.0 / kSqrtPi_d, a2 = 2.0 * alp2, trace = qi * (tj[0] + tj[2] + tj[5]) + qj * (ti[0] + ti[2] + ti[5]);
        for (int t = 0; t < ndt; ++t) {
            const double v[3] = { v0x + dtrans[3*t], v0y + dtrans[3*t+1], v0z + dtrans[3*t+2] };
            const double r2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            if (r2 < eps_r * eps_r) continue;
            const double r1 = sqrt(r2), ir = 1.0 / r1, i2 = ir * ir, i3 = i2 * ir, i5 = i3 * i2, i7 = i5 * i2;
            const double ex = ip * exp(-alp2 * r2);
            const double e1 = i2 * (ex * a2 / alp - erf(alp * r1) * ir);
            const double e2 = i2 * (e1 + ex * a2 * a2 / (3.0 * alp));
            const double e3 = i2 * (e2 + ex * a2 * a2 * a2 / (15.0 * alp));
            const double x1 = rr * ir, x2 = x1 * x1;
            const double q3 = dmp3 == 3.0 ? x2 * x1 : pow(x1, dmp3), q5 = dmp5 == 4.0 ? x2 * x2 : pow(x1, dmp5);
            const double f3 = 1.0 / (1.0 + 6.0 * q3), f5 = 1.0 / (1.0 + 6.0 * q5);
            const double d3 = -3.0 * f3 - dmp3 * f3 * (f3 - 1.0), d5 = -5.0 * f5 - dmp5 * f5 * (f5 - 1.0);
            const double a = v[0] * mi[0] + v[1] * mi[1] + v[2] * mi[2], b = v[0] * mj[0] + v[1] * mj[1] + v[2] * mj[2];
            const double A = a * qj - qi * b, E = dpidpj * r2 - 3.0 * a * b;
            const double si[3] = { v[0]*ti[0] + v[1]*ti[1] + v[2]*ti[3], v[0]*ti[1] + v[1]*ti[2] + v[2]*ti[4], v[0]*ti[3] + v[1]*ti[4] + v[2]*ti[5] };
            const double sj[3] = { v[0]*tj[0] + v[1]*tj[1] + v[2]*tj[3], v[0]*tj[1] + v[1]*tj[2] + v[2]*tj[4], v[0]*tj[3] + v[1]*tj[4] + v[2]*tj[5] };
            const double Q = qj * (v[0]*si[0] + v[1]*si[1] + v[2]*si[2]) + qi * (v[0]*sj[0] + v[1]*sj[1] + v[2]*sj[2]);
            const double along = A * (3.0 * e2 - d3 * i5) + dpidpj * (3.0 * e2 - 2.0 * f5 * i5) - (E + Q) * d5 * i7
                               - 15.0 * e3 * a * b + 5.0 * e3 * Q - e2 * trace;
            const double u = e1 + f3 * i3, s2 = f5 * i5 + e2;
            for (int k = 0; k < 3; ++k) {
                const double f = along * v[k] - u * (qj * mi[k] - qi * mj[k]) + 3.0 * s2 * (a * mj[k] + b * mi[k])
                               - 2.0 * s2 * (qi * sj[k] + qj * si[k]);
                if (iat != jat) dG[k] += f;
                if (WANT_V)
                    for (int l = 0; l < 3; ++l) dEde[k][l] -= wself * f * v[l];
            }
            dE += (3.0 * dmp3 * A * f3 * f3 * i3 * q3 + 3.0 * dmp5 * (E + Q) * f5 * f5 * i5 * q5) / rr;
        }
        gfix_add(&dEdr_fix[iat], dE);
        if (iat != jat) {
            gfix_add(&dEdr_fix[jat], dE);
            for (int c = 0; c < 3; ++c) { gfix_add(&grad_fix[3*iat+c], dG[c]); gfix_add(&grad_fix[3*jat+c], -dG[c]); }
        }
    }
    if (WANT_V) {
        // Xi -= dEde: fixed-order block tree (inactive threads add zero), one fixed-point add per block
        __shared__ double red[256];
        const int tid = threadIdx.y * blockDim.x + threadIdx.x;
        const int nthr = blockDim.x * blockDim.y;   // 256 (power of two, launch below)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                red[tid] = -dEde[a][b];
                __syncthreads();
                for (int s = nthr / 2; s > 0; s >>= 1) {
                    if (tid < s) red[tid] += red[tid + s];
                    __syncthreads();
                }
                if (tid == 0) gfix_add(&vir_fix[3 * a + b], red[0]);
                __syncthreads();
            }
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB M1 (Claude Generated, Nov 2026): reciprocal-space strain derivative of the GFN2  *
 *  multipole Ewald sum by structure factors, O(N N_k) instead of the O(N^2 N_k) pair loop of       *
 *  k_mp_grad_pbc<true>. The k part of the pair sum is (1/2) sum_ij over all ordered pairs (the     *
 *  self pairs carry the weights 1/2 of the pair kernel), so with e_j = exp(i k.r_j) and            *
 *     Q = sum q_j e_j, D = sum (k.m_j) e_j, T = sum (k.Theta_j.k) e_j,                           *
 *     M_a = sum m_ja e_j, U_a = sum (Theta_j k)_a e_j,                                            *
 *  cos(k.(r_j - r_i)) and sin(...) are Re/Im of e_i^* e_j and per k                                *
 *     dE/de_ab = sd_f (w'_ab Im(D*Q) - w k_b Im(M_a*Q)) + w'_ab |D|^2/2 - w k_b Re(M_a*D)           *
 *              + sq_f (w'_ab Re(Q*T) - 2 w k_b Re(Q*U_a)),   w'_ab = w (-delta_ab + k_a k_b X),       *
 *  X = 2/k^2 + 1/(2 alpha^2): the terms of the pair kernel (A, dpiv dpjv, B, B') summed in closed  *
 *  form. The constant dipole term (fac/6) (sum m)^2 / 2 is added by the caller. k_mp_sf writes the *
 *  9 complex sums per k (one block per k, fixed-order block tree), k_mp_kvir sums the 9 strain    *
 *  derivatives over k in one block (fixed order). Deterministic, no atomics.                     *
 * ---------------------------------------------------------------------------------------------- */
__global__ void k_mp_sf(int nat, const double* __restrict__ xyz, const double* __restrict__ qat,
                        const double* __restrict__ dpat, const double* __restrict__ qpat, int nrt,
                        const double* __restrict__ rtrans, double* __restrict__ sf)
{
    const int t = blockIdx.x;
    if (t >= nrt) return;
    constexpr int NS = 18;   // Q, D, T, M_xyz, U_xyz as (re, im)
    __shared__ double red[256];
    const double kx = rtrans[3*t], ky = rtrans[3*t+1], kz = rtrans[3*t+2];
    double acc[NS];
    for (int c = 0; c < NS; ++c) acc[c] = 0.0;
    for (int j = threadIdx.x; j < nat; j += blockDim.x) {
        double sn, cs;
        sincos(kx * xyz[3*j] + ky * xyz[3*j+1] + kz * xyz[3*j+2], &sn, &cs);
        const double q = qat[j];
        const double m0 = dpat[3*j], m1 = dpat[3*j+1], m2 = dpat[3*j+2];
        const double* th = qpat + 6 * j;   // xx, xy, yy, xz, yz, zz
        const double u0 = th[0]*kx + th[1]*ky + th[3]*kz;
        const double u1 = th[1]*kx + th[2]*ky + th[4]*kz;
        const double u2 = th[3]*kx + th[4]*ky + th[5]*kz;
        const double km = kx*m0 + ky*m1 + kz*m2;
        const double tkk = th[0]*kx*kx + th[2]*ky*ky + th[5]*kz*kz + 2*th[1]*kx*ky + 2*th[3]*kx*kz + 2*th[4]*ky*kz;
        const double f[9] = { q, km, tkk, m0, m1, m2, u0, u1, u2 };
        for (int c = 0; c < 9; ++c) { acc[2*c] += f[c] * cs; acc[2*c+1] += f[c] * sn; }
    }
    for (int c = 0; c < NS; ++c) {
        red[threadIdx.x] = acc[c];
        __syncthreads();
        for (int st = blockDim.x / 2; st > 0; st >>= 1) {
            if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
            __syncthreads();
        }
        if (threadIdx.x == 0) sf[static_cast<size_t>(t) * NS + c] = red[0];
        __syncthreads();
    }
}

// M2 (Claude Generated, Nov 2026): k-space part of the multipole gradient from the structure factors of k_mp_sf,
//   dE/dr_i = sum_k w k [ -sd_f ((k.m_i) Re(e_i^* Q) - q_i Re(e_i^* D)) + (k.m_i) Im(e_i^* D)
//                         + sq_f (q_i Im(e_i^* T) + (k.Theta_i.k) Im(e_i^* Q)) ],
// the closed-form sum over j of the pair terms of k_mp_grad_pbc (the j = i term vanishes). One block per atom,
// threads over k, fixed-order block tree; the result is added to the converted gradient (gadd).
__global__ void k_mp_kgrad(int nat, const double* __restrict__ xyz, const double* __restrict__ qat,
                           const double* __restrict__ dpat, const double* __restrict__ qpat, int nrt,
                           const double* __restrict__ rtrans, const double* __restrict__ kexp,
                           const double* __restrict__ sf, double sd_f, double sq_f, double* __restrict__ gadd)
{
    const int i = blockIdx.x;
    if (i >= nat) return;
    __shared__ double red[256];
    const double xi = xyz[3*i], yi = xyz[3*i+1], zi = xyz[3*i+2];
    const double q = qat[i], m0 = dpat[3*i], m1 = dpat[3*i+1], m2 = dpat[3*i+2];
    const double* th = qpat + 6 * i;
    double g[3] = { 0.0, 0.0, 0.0 };
    for (int t = threadIdx.x; t < nrt; t += blockDim.x) {
        const double w = kexp[t];
        if (w == 0.0) continue;
        const double kx = rtrans[3*t], ky = rtrans[3*t+1], kz = rtrans[3*t+2];
        double sn, cs;
        sincos(kx * xi + ky * yi + kz * zi, &sn, &cs);
        const double* S = sf + static_cast<size_t>(t) * 18;
        const double reQ = cs * S[0] + sn * S[1], imQ = cs * S[1] - sn * S[0];
        const double reD = cs * S[2] + sn * S[3], imD = cs * S[3] - sn * S[2];
        const double imT = cs * S[5] - sn * S[4];
        const double km = kx*m0 + ky*m1 + kz*m2;
        const double tkk = th[0]*kx*kx + th[2]*ky*ky + th[5]*kz*kz + 2*th[1]*kx*ky + 2*th[3]*kx*kz + 2*th[4]*ky*kz;
        const double f = w * (-sd_f * (km * reQ - q * reD) + km * imD + sq_f * (q * imT + tkk * imQ));
        g[0] += f * kx; g[1] += f * ky; g[2] += f * kz;
    }
    for (int c = 0; c < 3; ++c) {
        red[threadIdx.x] = g[c];
        __syncthreads();
        for (int st = blockDim.x / 2; st > 0; st >>= 1) {
            if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
            __syncthreads();
        }
        if (threadIdx.x == 0) gadd[3*i + c] += red[0];
        __syncthreads();
    }
}

__global__ void k_mp_kvir(int nrt, const double* __restrict__ rtrans, const double* __restrict__ kexp,
                          const double* __restrict__ sf, double alp, double sd_f, double sq_f,
                          double* __restrict__ out9)
{
    __shared__ double red[256];
    double acc[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
    const double alp2 = alp * alp;
    for (int t = threadIdx.x; t < nrt; t += blockDim.x) {
        const double w = kexp[t];
        if (w == 0.0) continue;
        const double kv[3] = { rtrans[3*t], rtrans[3*t+1], rtrans[3*t+2] };
        const double* S = sf + static_cast<size_t>(t) * 18;
        const double Qr = S[0], Qi = S[1], Dr = S[2], Di = S[3], Tr = S[4], Ti = S[5];
        const double imDQ = Dr * Qi - Di * Qr;            // Im(D* Q)
        const double DD = Dr * Dr + Di * Di;              // |D|^2
        const double reQT = Qr * Tr + Qi * Ti;            // Re(Q* T)
        const double g2 = kv[0] * kv[0] + kv[1] * kv[1] + kv[2] * kv[2];
        const double X = 2.0 / g2 + 0.5 / alp2;
        for (int a = 0; a < 3; ++a) {
            const double Mr = S[6 + 2*a], Mi = S[7 + 2*a], Ur = S[12 + 2*a], Ui = S[13 + 2*a];
            const double imMQ = Mr * Qi - Mi * Qr;        // Im(M_a* Q)
            const double reMD = Mr * Dr + Mi * Di;        // Re(M_a* D)
            const double reQU = Qr * Ur + Qi * Ui;        // Re(Q* U_a)
            for (int b = 0; b < 3; ++b) {
                const double wp = w * (-(a == b ? 1.0 : 0.0) + kv[a] * kv[b] * X);
                const double dE = sd_f * (wp * imDQ - w * kv[b] * imMQ) + 0.5 * wp * DD - w * kv[b] * reMD
                                + sq_f * (wp * reQT - 2.0 * w * kv[b] * reQU);
                acc[3*a + b] -= dE;                       // Xi = -dE/de
            }
        }
    }
    for (int c = 0; c < 9; ++c) {
        red[threadIdx.x] = acc[c];
        __syncthreads();
        for (int st = blockDim.x / 2; st > 0; st >>= 1) {
            if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
            __syncthreads();
        }
        if (threadIdx.x == 0) out9[c] = red[0];
        __syncthreads();
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB G4b (Claude Generated, Nov 2026): in-SCF periodic D4 dE/dq on the device.       *
 *  The BJ factor of a pair is charge independent, so its image sum                                *
 *  D(i, j) = sum_T [s6/(r^6 + R0^6) + s8 r4r2_ij/(r^8 + R0^8)],  |x_i - x_j - T| < r_cut,          *
 *  (T != 0 for i == j; images as PBCUtils::forEachImage) is built once per geometry               *
 *  (k_d4_pbc_dmat, one thread per element, symmetric by construction). Per SCF iteration          *
 *  k_d4_dedq_pbc gathers dEdq(i) = -sum_j dC6_ij/dq_i D(i, j) over every j incl. i, the            *
 *  contraction of k_d4_dedq; the same terms as D4Evaluator::computeEnergyAndGradientPeriodic       *
 *  (dqb(i) -= dc6dqi edisp for every image, dqb(j) -= dc6dqj edisp for i != j).                   *
 * ---------------------------------------------------------------------------------------------- */
__global__ void k_d4_pbc_dmat(int nat, const double* __restrict__ xyz, const double* __restrict__ sqrtZr4r2,
                              double Lx, double Ly, double Lz, int ntr, const double* __restrict__ trans,
                              double s6, double s8, double a1, double a2, double cut2, double* __restrict__ D)
{
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    if (i >= nat || j >= nat) return;
    double d0x = xyz[3*i] - xyz[3*j], d0y = xyz[3*i+1] - xyz[3*j+1], d0z = xyz[3*i+2] - xyz[3*j+2];
    { double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s; }
    { double s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s; }
    { double s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s; }
    const double rrij = 3.0 * sqrtZr4r2[i] * sqrtZr4r2[j];
    const double r0 = a1 * sqrt(rrij) + a2;
    const double r0_2 = r0 * r0, r0_6 = r0_2 * r0_2 * r0_2, r0_8 = r0_6 * r0_2;
    double acc = 0.0;
    for (int t = (i == j) ? 1 : 0; t < ntr; ++t) {
        const double dx = d0x - trans[3*t], dy = d0y - trans[3*t+1], dz = d0z - trans[3*t+2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 >= cut2 || r2 < 1.0e-24) continue;
        const double r6 = r2 * r2 * r2, r8 = r6 * r2;
        acc += s6 / (r6 + r0_6) + s8 * rrij / (r8 + r0_8);
    }
    D[static_cast<size_t>(i) * nat + j] = acc;
}

// INACTIVE (2026-11-23): superseded by k_d4_dedq_pbc_b (D1, one block per atom); kept as the comparison path,
// switch CURCUMA_PBC_GPU_HOST=dedq1 (TODO.md "Loeschkandidaten").
__global__ void k_d4_dedq_pbc(int nat, int max_elem, int max_ref,
                              const int* __restrict__ Z, const int* __restrict__ nref,
                              const double* __restrict__ c6_flat, const double* __restrict__ W,
                              const double* __restrict__ dWq, const double* __restrict__ D,
                              double* __restrict__ dEdq)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    const int nri = nref[i];
    if (ei < 0 || ei >= max_elem || nri <= 0) { dEdq[i] = 0.0; return; }
    const double* dWqi = dWq + static_cast<size_t>(i) * max_ref;
    const double* Di = D + static_cast<size_t>(i) * nat;
    double acc = 0.0;
    for (int j = 0; j < nat; ++j) {
        const double dij = Di[j];
        if (dij == 0.0) continue;
        const int ej = Z[j] - 1;
        const int nrj = nref[j];
        if (ej < 0 || ej >= max_elem || nrj <= 0) continue;
        const double* Wj = W + static_cast<size_t>(j) * max_ref;
        const size_t base = (static_cast<size_t>(ei) * max_elem + ej) * static_cast<size_t>(max_ref) * max_ref;
        double dc6dqi = 0.0;
        for (int a = 0; a < nri; ++a) {
            const double dwa = dWqi[a];
            if (dwa == 0.0) continue;
            const size_t basea = base + static_cast<size_t>(a) * max_ref;
            double s = 0.0;
            for (int b = 0; b < nrj; ++b) s += Wj[b] * c6_flat[basea + b];
            dc6dqi += dwa * s;
        }
        acc += -dc6dqi * dij;
    }
    dEdq[i] = acc;
}

__global__ void k_d4_dedq_pbc_b(int nat, int max_elem, int max_ref,
                              const int* __restrict__ Z, const int* __restrict__ nref,
                              const double* __restrict__ c6_flat, const double* __restrict__ W,
                              const double* __restrict__ dWq, const double* __restrict__ D,
                              double* __restrict__ dEdq)
{
    // D1 (Claude Generated, Nov 2026): k_d4_dedq_pbc with one block per atom i, the threads stride over j, fixed-order
    // block tree (the thread-per-atom kernel left most of the card idle); CURCUMA_PBC_GPU_HOST=dedq1 keeps it.
    const int i = blockIdx.x;
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    const int nri = nref[i];
    if (ei < 0 || ei >= max_elem || nri <= 0) { if (threadIdx.x == 0) dEdq[i] = 0.0; return; }
    const double* dWqi = dWq + static_cast<size_t>(i) * max_ref;
    const double* Di = D + static_cast<size_t>(i) * nat;
    double acc = 0.0;
    for (int j = threadIdx.x; j < nat; j += blockDim.x) {
        const double dij = Di[j];
        if (dij == 0.0) continue;
        const int ej = Z[j] - 1;
        const int nrj = nref[j];
        if (ej < 0 || ej >= max_elem || nrj <= 0) continue;
        const double* Wj = W + static_cast<size_t>(j) * max_ref;
        const size_t base = (static_cast<size_t>(ei) * max_elem + ej) * static_cast<size_t>(max_ref) * max_ref;
        double dc6dqi = 0.0;
        for (int a = 0; a < nri; ++a) {
            const double dwa = dWqi[a];
            if (dwa == 0.0) continue;
            const size_t basea = base + static_cast<size_t>(a) * max_ref;
            double s = 0.0;
            for (int b = 0; b < nrj; ++b) s += Wj[b] * c6_flat[basea + b];
            dc6dqi += dwa * s;
        }
        acc += -dc6dqi * dij;
    }
    __shared__ double red[128];
    red[threadIdx.x] = acc;
    __syncthreads();
    for (int st = blockDim.x / 2; st > 0; st >>= 1) {
        if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
        __syncthreads();
    }
    if (threadIdx.x == 0) dEdq[i] = red[0];
}


// v_at(A) += dE_D4/dq(A) (resident from k_d4_dedq). One thread per atom.
__global__ void k_vat_add_d4(int nat, const double* __restrict__ d4_dedq, double* __restrict__ v_at)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    v_at[a] += d4_dedq[a];
}

// Expand the shell+atom potential to AO resolution: v_ao(μ)=v_sh(ao2sh[μ])+v_at(ao2at[μ]).
__global__ void k_expand_vao(int nao, const double* __restrict__ v_sh, const double* __restrict__ v_at,
                             const int* __restrict__ ao2sh, const int* __restrict__ ao2at,
                             double* __restrict__ v_ao)
{
    const int mu = blockIdx.x * blockDim.x + threadIdx.x;
    if (mu >= nao) return;
    v_ao[mu] = v_sh[ao2sh[mu]] + v_at[ao2at[mu]];
}

// ---- Stage 6 (S6.1) occupation kernel -------------------------------------
// Single-block port of XTB::occupationsFromEps (xtb_scf.cpp). One block, blockDim
// a power of two; eps/occ are length n (grid-stride within the block). For Tele=0
// the closed-shell integer fill (2.0 per occupied pair) is exact; for Tele>0 the
// Fermi level is found by bisection over [eps_min-1, eps_max+1] — 100 iterations,
// the same x<=500 exp clamp and 1e-14 width break as the host. The block-tree
// electron-count sum differs from the host's sequential sum only in rounding, so
// µ and occ agree to ~1e-13 (the bisection is self-correcting). mu_out/ncol_out
// optional (component test). Claude Generated.
__global__ void k_occupations(const double* __restrict__ eps, double* __restrict__ occ,
                              int n, double kT, double n_elec, int nocc_pairs,
                              int use_fermi, double* mu_out, int* ncol_out)
{
    extern __shared__ double sdata[];   // blockDim doubles
    const int tid = threadIdx.x;
    const int nthreads = blockDim.x;

    if (!use_fermi) {
        for (int i = tid; i < n; i += nthreads)
            occ[i] = (i < nocc_pairs) ? 2.0 : 0.0;
        if (tid == 0) { if (mu_out) *mu_out = 0.0; if (ncol_out) *ncol_out = nocc_pairs; }
        return;
    }

    // eps_min / eps_max via block reduction.
    double vmin = 1e300, vmax = -1e300;
    for (int i = tid; i < n; i += nthreads) {
        const double e = eps[i];
        vmin = fmin(vmin, e); vmax = fmax(vmax, e);
    }
    sdata[tid] = vmin; __syncthreads();
    for (int s = nthreads >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] = fmin(sdata[tid], sdata[tid + s]); __syncthreads(); }
    const double eps_min = sdata[0]; __syncthreads();
    sdata[tid] = vmax; __syncthreads();
    for (int s = nthreads >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] = fmax(sdata[tid], sdata[tid + s]); __syncthreads(); }
    const double eps_max = sdata[0]; __syncthreads();

    __shared__ double mu_lo_s, mu_hi_s;
    if (tid == 0) { mu_lo_s = eps_min - 1.0; mu_hi_s = eps_max + 1.0; }
    __syncthreads();

    for (int bisect = 0; bisect < 100; ++bisect) {
        const double mu = 0.5 * (mu_lo_s + mu_hi_s);
        double psum = 0.0;
        for (int i = tid; i < n; i += nthreads) {
            const double x = (eps[i] - mu) / kT;
            psum += 2.0 / (1.0 + exp(fmin(x, 500.0)));
        }
        sdata[tid] = psum; __syncthreads();
        for (int s = nthreads >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] += sdata[tid + s]; __syncthreads(); }
        const double n_sum = sdata[0];
        __syncthreads();
        if (tid == 0) { if (n_sum > n_elec) mu_hi_s = mu; else mu_lo_s = mu; }
        __syncthreads();
        if (mu_hi_s - mu_lo_s < 1e-14) break;
    }
    const double mu_f = 0.5 * (mu_lo_s + mu_hi_s);
#ifdef USE_SYCL
    // In a wide gap every mu gives the right sum and the bisection ends below the LUMO, where the sum changes by its last digit:
    // 3.6e-12 above 16384 electrons, so empty orbitals passed 1e-12 and densitySplit was not used. Claude Generated (Dec 27, 2026).
    const double occ_min = fmax(1.0e-12, 1.0e-15 * n_elec);
#else
    const double occ_min = 1.0e-12;
#endif
    int local_ncol = 0;
    for (int i = tid; i < n; i += nthreads) {
        const double x = (eps[i] - mu_f) / kT;
        const double o = 2.0 / (1.0 + exp(fmin(x, 500.0)));
        occ[i] = o;
        if (o > occ_min) local_ncol = i + 1;
    }
    __syncthreads();
    sdata[tid] = static_cast<double>(local_ncol); __syncthreads();
    for (int s = nthreads >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] = fmax(sdata[tid], sdata[tid + s]); __syncthreads(); }
    if (tid == 0) { if (mu_out) *mu_out = mu_f; if (ncol_out) *ncol_out = static_cast<int>(sdata[0]); }
}

// ---- Open-shell occupation (Claude Generated, Oct 2026) ----------------------
// Port of XTB::fermiFillingChannel (xtb_scf.cpp), tblite get_aufbau_filling + get_fermi_filling_:
// aufbau filling of one spin channel with nel electrons, then (kT > 0) Newton iterations on the Fermi
// level with the target occt = homo. Same start value, same x < 50 cut, same stopping rules (200 cycles,
// total_dfermi == 0, |occt - total| <= sqrt(eps)). The block-tree sums differ from the host's sequential
// sums only in rounding. One block; sdata holds 2 * blockDim doubles (number sum and derivative sum).
__device__ void occupation_channel(const double* __restrict__ eps, double* __restrict__ out, int n,
                                   double nel, double kT, double* sdata)
{
    __shared__ double s_ef;
    const int tid = threadIdx.x, nt = blockDim.x;
    for (int i = tid; i < n; i += nt) out[i] = 0.0;
    __syncthreads();
    if (n == 0 || nel <= 0.0) return;
    int homo = static_cast<int>(floor(nel));
    for (int i = tid; i < min(homo, n); i += nt) out[i] = 1.0;
    const double frac = nel - floor(nel);
    if (tid == 0 && homo < n) out[homo] = frac;
    if (frac > 0.5) ++homo;
    __syncthreads();
    if (homo <= 0) return;
    if (kT <= 0.0) return;
    if (tid == 0) s_ef = 0.5 * (eps[max(homo, 1) - 1] + eps[min(homo + 1, n) - 1]);
    __syncthreads();
    const double occt = static_cast<double>(homo);
    const double thr = 1.4901161193847656e-08;   // sqrt(epsilon(double))
    for (int cycle = 0; cycle < 200; ++cycle) {
        double pn = 0.0, pd = 0.0;
        const double ef = s_ef;
        for (int i = tid; i < n; i += nt) {
            double f = 0.0, df = 0.0;
            const double x = (eps[i] - ef) / kT;
            if (x < 50.0) {
                const double ex = exp(x);
                f = 1.0 / (ex + 1.0);
                df = ex / (kT * (ex + 1.0) * (ex + 1.0));
            }
            out[i] = f;
            pn += f; pd += df;
        }
        sdata[tid] = pn; sdata[nt + tid] = pd; __syncthreads();
        for (int s = nt >> 1; s > 0; s >>= 1) {
            if (tid < s) { sdata[tid] += sdata[tid + s]; sdata[nt + tid] += sdata[nt + tid + s]; }
            __syncthreads();
        }
        const double total_number = sdata[0], total_dfermi = sdata[nt];
        __syncthreads();
        if (total_dfermi == 0.0) break;
        if (tid == 0) s_ef += (occt - total_number) / total_dfermi;
        __syncthreads();
        if (fabs(occt - total_number) <= thr) break;
    }
    __syncthreads();
}

__global__ void k_occupations_uhf(const double* __restrict__ eps, double* __restrict__ occ,
                                  double* __restrict__ occ_a, double* __restrict__ occ_b, int n, double kT,
                                  double n_alpha, double n_beta, int* ncol_out)
{
    extern __shared__ double sdata[];   // 2 * blockDim doubles
    const int tid = threadIdx.x, nt = blockDim.x;
    occupation_channel(eps, occ_a, n, n_alpha, kT, sdata);
    occupation_channel(eps, occ_b, n, n_beta, kT, sdata);
    int local_ncol = 0;
    for (int i = tid; i < n; i += nt) {
        const double o = occ_a[i] + occ_b[i];
        occ[i] = o;
        if (o > 1.0e-12) local_ncol = i + 1;
    }
    __syncthreads();
    sdata[tid] = static_cast<double>(local_ncol); __syncthreads();
    for (int s = nt >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] = fmax(sdata[tid], sdata[tid + s]); __syncthreads(); }
    if (tid == 0 && ncol_out) *ncol_out = static_cast<int>(sdata[0]);
}

// ---- Stage 6 (S6.3) SCC energy kernels ------------------------------------
// GFN2 shell third-order energy E = Σ_s q_sh(s)³·Γ_s/3 (coulomb::energy_third_order,
// GFN2 branch). Grid-stride block reduction → atomicAdd into e_out (pre-zeroed).
// Claude Generated.
// Sum of n block partials in index order (one thread): the deterministic replacement of atomicAdd(e_out, ..).
__global__ void k_sum_part(int n, const double* __restrict__ part, double* __restrict__ out)
{
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += part[i];
    *out = s;
}

__global__ void k_energy_third_order_shell(int nsh, const double* __restrict__ q_sh,
                                           const double* __restrict__ gamma3, double* e_out)
{
    extern __shared__ double sdata[];
    const int tid = threadIdx.x;
    double e = 0.0;
    for (int s = blockIdx.x * blockDim.x + tid; s < nsh; s += gridDim.x * blockDim.x) {
        const double q = q_sh[s];
        e += q * q * q * gamma3[s] / 3.0;
    }
    sdata[tid] = e; __syncthreads();
    for (int st = blockDim.x >> 1; st > 0; st >>= 1) { if (tid < st) sdata[tid] += sdata[tid + st]; __syncthreads(); }
    if (tid == 0) e_out[blockIdx.x] = sdata[0];   // block partial (Oct 2026: deterministic, summed by k_sum_part)
}

// GFN2 multipole energy E (XTB::energyMultipole): one thread per atom i sums its
// SD/DD/SQ row contractions over j plus the on-site dipole/quadrupole XC, then a
// block reduction → atomicAdd into e_out (pre-zeroed). amat layouts mirror
// k_multipole_potential exactly (block a*3+b for DD; col-major (i,j)=i+j·nat;
// moments dp_at[k+i·3], qp_at[k+i·6]). Uses the OUTPUT moments/charges. Claude Generated.
__global__ void k_energy_multipole(int nat, const double* __restrict__ amat_sd,
                                   const double* __restrict__ amat_dd, const double* __restrict__ amat_sq,
                                   const double* __restrict__ dkernel, const double* __restrict__ qkernel,
                                   const double* __restrict__ dp_at, const double* __restrict__ qp_at,
                                   const double* __restrict__ q_at, double* e_out)
{
    extern __shared__ double sdata[];
    const int tid = threadIdx.x;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    const int i = blockIdx.x * blockDim.x + tid;
    double ei = 0.0;
    if (i < nat) {
        const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
        double dpi[3], qpi[6];
        for (int k = 0; k < 3; ++k) dpi[k] = dp_at[k + static_cast<size_t>(i) * 3];
        for (int k = 0; k < 6; ++k) qpi[k] = qp_at[k + static_cast<size_t>(i) * 6];
        for (int j = 0; j < nat; ++j) {
            const double qj = q_at[j];
            const size_t ij = static_cast<size_t>(i) + static_cast<size_t>(j) * nat;
            for (int k = 0; k < 3; ++k)
                ei += dpi[k] * amat_sd[static_cast<size_t>(k) * nn + ij] * qj;
            for (int a = 0; a < 3; ++a) {
                const double dpia = dpi[a];
                for (int b = 0; b < 3; ++b)
                    ei += 0.5 * dpia * amat_dd[(static_cast<size_t>(a) * 3 + b) * nn + ij]
                              * dp_at[b + static_cast<size_t>(j) * 3];
            }
            for (int k = 0; k < 6; ++k)
                ei += qpi[k] * amat_sq[static_cast<size_t>(k) * nn + ij] * qj;
        }
        const double dk = dkernel[i], qk = qkernel[i];
        for (int k = 0; k < 3; ++k) ei += dk * dpi[k] * dpi[k];
        for (int k = 0; k < 6; ++k) ei += qk * qpi[k] * qpi[k] * mpscale_q[k];
    }
    sdata[tid] = ei; __syncthreads();
    for (int st = blockDim.x >> 1; st > 0; st >>= 1) { if (tid < st) sdata[tid] += sdata[tid + st]; __syncthreads(); }
    if (tid == 0) e_out[blockIdx.x] = sdata[0];   // block partial (Oct 2026: deterministic, summed by k_sum_part)
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB R3): warp-per-atom twins of k_multipole_potential / k_energy_multipole
// for the periodic stored matrices (pot_pbc). One warp per target atom i reads column i of every block (contiguous in
// j) through the exact symmetry of the builders (sd(i,j) = -sd(j,i), dd and sq symmetric, as the host
// addMultipolePotential); lanes over j, fixed xor-tree warp sum (deterministic). The periodic diagonal (self terms)
// is included like every other element. The one-thread-per-atom kernels left 1296 threads on a whole card.
__global__ void k_multipole_potential_cw(
    int nat, const double* __restrict__ amat_sd, const double* __restrict__ amat_dd,
    const double* __restrict__ amat_sq, const double* __restrict__ dkernel,
    const double* __restrict__ qkernel, const double* __restrict__ q_at,
    const double* __restrict__ dp_at, const double* __restrict__ qp_at,
    double* __restrict__ v_dp, double* __restrict__ v_qp, double* __restrict__ v_at)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;   // uniform per warp
    const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
    const size_t col = static_cast<size_t>(i) * nat;
    double vd[3] = {0.0, 0.0, 0.0};
    double vq[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double vat = 0.0;
    for (int j = lane; j < nat; j += 32) {
        const size_t c = col + j;   // element (j, i)
        const double qj = q_at[j];
        const double p0 = dp_at[0 + j * 3], p1 = dp_at[1 + j * 3], p2 = dp_at[2 + j * 3];
        const double s0 = amat_sd[c], s1 = amat_sd[nn + c], s2 = amat_sd[2 * nn + c];
        const double d00 = amat_dd[0 * nn + c], d01 = amat_dd[1 * nn + c], d02 = amat_dd[2 * nn + c];
        const double d11 = amat_dd[4 * nn + c], d12 = amat_dd[5 * nn + c], d22 = amat_dd[8 * nn + c];
        vd[0] += -s0 * qj + d00 * p0 + d01 * p1 + d02 * p2;
        vd[1] += -s1 * qj + d01 * p0 + d11 * p1 + d12 * p2;
        vd[2] += -s2 * qj + d02 * p0 + d12 * p1 + d22 * p2;
        vat += s0 * p0 + s1 * p1 + s2 * p2;
        for (int k = 0; k < 6; ++k) {
            const double sqk = amat_sq[static_cast<size_t>(k) * nn + c];
            vq[k] += sqk * qj;
            vat += sqk * qp_at[k + j * 6];
        }
    }
    for (int k = 0; k < 3; ++k) vd[k] = d_warp_sum(vd[k]);
    for (int k = 0; k < 6; ++k) vq[k] = d_warp_sum(vq[k]);
    vat = d_warp_sum(vat);
    if (lane != 0) return;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    for (int k = 0; k < 3; ++k) v_dp[k + i * 3] = vd[k] + 2.0 * dkernel[i] * dp_at[k + i * 3];
    for (int k = 0; k < 6; ++k)
        v_qp[k + i * 6] = vq[k] + 2.0 * qkernel[i] * qp_at[k + i * 6] * mpscale_q[k];
    v_at[i] = vat;
}

// E_mp per atom (row i of energyMultipole, column reads as above) into e_atom[i]; the caller sums the nat entries in
// atom order (k_sum_part).
__global__ void k_energy_multipole_cw(int nat, const double* __restrict__ amat_sd,
                                      const double* __restrict__ amat_dd, const double* __restrict__ amat_sq,
                                      const double* __restrict__ dkernel, const double* __restrict__ qkernel,
                                      const double* __restrict__ dp_at, const double* __restrict__ qp_at,
                                      const double* __restrict__ q_at, double* __restrict__ e_atom)
{
    const int i = static_cast<int>((static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5);
    const int lane = threadIdx.x & 31;
    if (i >= nat) return;
    const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
    const size_t col = static_cast<size_t>(i) * nat;
    double dpi[3], qpi[6];
    for (int k = 0; k < 3; ++k) dpi[k] = dp_at[k + static_cast<size_t>(i) * 3];
    for (int k = 0; k < 6; ++k) qpi[k] = qp_at[k + static_cast<size_t>(i) * 6];
    double e = 0.0;
    for (int j = lane; j < nat; j += 32) {
        const size_t c = col + j;
        const double qj = q_at[j];
        for (int k = 0; k < 3; ++k) e -= dpi[k] * amat_sd[static_cast<size_t>(k) * nn + c] * qj;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                e += 0.5 * dpi[a] * amat_dd[(static_cast<size_t>(a) * 3 + b) * nn + c] * dp_at[b + static_cast<size_t>(j) * 3];
        for (int k = 0; k < 6; ++k) e += qpi[k] * amat_sq[static_cast<size_t>(k) * nn + c] * qj;
    }
    e = d_warp_sum(e);
    if (lane != 0) return;
    const double mpscale_q[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    const double dk = dkernel[i], qk = qkernel[i];
    for (int k = 0; k < 3; ++k) e += dk * dpi[k] * dpi[k];
    for (int k = 0; k < 6; ++k) e += qk * qpi[k] * qpi[k] * mpscale_q[k];
    e_atom[i] = e;
}

// R3: 1 when every occupied column k < *ncol carries occ = 2 exactly (closed-shell complement density), else 0.
__global__ void k_occ_all_two(const double* __restrict__ occ, const int* __restrict__ ncol, int* __restrict__ flag)
{
    __shared__ int bad;
    if (threadIdx.x == 0) bad = 0;
    __syncthreads();
    const int nc = *ncol;
    for (int k = threadIdx.x; k < nc; k += blockDim.x)
        if (occ[k] != 2.0) bad = 1;
    __syncthreads();
    if (threadIdx.x == 0) *flag = bad ? 0 : 1;
}

// ---- Stage 6 (S6.4) Broyden mixer kernels ---------------------------------
__global__ void k_vec_sub(double* __restrict__ out, const double* __restrict__ a,
                          const double* __restrict__ b, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) out[i] = a[i] - b[i];
}

// Normalised residual change dF = dFraw/norm and the Broyden direction
// u = alpha·dF + (vin − vin_last)/norm, written into the history slot columns.
// Mirrors BroydenMixer::update lines 106-107. Claude Generated.
__global__ void k_broyden_dfu(double* __restrict__ dfcol, double* __restrict__ ucol,
                              const double* __restrict__ dfraw, const double* __restrict__ vin,
                              const double* __restrict__ vinlast, double alpha, double inv_norm, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const double dfn = dfraw[i] * inv_norm;
    dfcol[i] = dfn;
    ucol[i]  = alpha * dfn + (vin[i] - vinlast[i]) * inv_norm;
}

// ---- Broyden seed preconditioner kernels (Claude Generated, Oct 2026) ------
// out = C v with C = fallback (alpha on indices outside every Schwarz block, 0 inside).
__global__ void k_pc_diag(double* __restrict__ out, const double* __restrict__ fb,
                          const double* __restrict__ v, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) out[i] = fb[i] * v[i];
}

// out += R_b^T B_b R_b v, one CUDA block per Schwarz block b: gather v_b = R_b v into shared
// memory, one warp per row of B_b (row-major) with a shuffle reduction, scatter-add the row
// result. The blocks of -scf_precond frag do not overlap, so every out[i] receives one add onto
// C v = 0 and the result does not depend on the order (atomicAdd only guards overlapping input).
__global__ void k_pc_blocks(double* __restrict__ out, const double* __restrict__ v,
                            const double* __restrict__ B, const int* __restrict__ boff,
                            const int* __restrict__ ioff, const int* __restrict__ idx)
{
    extern __shared__ double vl[];
    const int b = blockIdx.x;
    const int i0 = ioff[b];
    const int n = ioff[b + 1] - i0;
    const double* Bb = B + boff[b];
    for (int k = threadIdx.x; k < n; k += blockDim.x) vl[k] = v[idx[i0 + k]];
    __syncthreads();
    const int lane = threadIdx.x & 31;
    const int nwarp = blockDim.x >> 5;
    for (int r = threadIdx.x >> 5; r < n; r += nwarp) {
        const double* row = Bb + static_cast<size_t>(r) * n;
        double sum = 0.0;
        for (int j = lane; j < n; j += 32) sum += row[j] * vl[j];
        for (int o = 16; o > 0; o >>= 1) sum += __shfl_down_sync(0xffffffffu, sum, o);
        if (lane == 0) atomicAdd(&out[idx[i0 + r]], sum);
    }
}

// u = M dF + (vin - vin_last)/|dF|: the preconditioned Broyden direction (Mdf = M dF_n already
// computed). BroydenMixer::update with a step hook. Claude Generated (Oct 2026).
__global__ void k_broyden_u_pc(double* __restrict__ ucol, const double* __restrict__ mdf,
                               const double* __restrict__ vin, const double* __restrict__ vinlast,
                               double inv_norm, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) ucol[i] = mdf[i] + (vin[i] - vinlast[i]) * inv_norm;
}

// Guard with "keep": u_k += alpha dF_k - M dF_k (BroydenMixer::dropStepHook(true)).
__global__ void k_broyden_u_unprecond(double* __restrict__ ucol, const double* __restrict__ dfcol,
                                      const double* __restrict__ mdf, double alpha, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) ucol[i] += alpha * dfcol[i] - mdf[i];
}

// Single-thread solve of (w0²I + a)·gamma = c (M ≤ 20; a col-major M×M, symmetric):
// Gaussian elimination with partial pivoting → gamma = (w0²I+a)^{-1}·c, the host
// beta·c (BroydenMixer::update lines 133-135). Claude Generated.
__global__ void k_broyden_solve(int M, const double* __restrict__ a, const double* __restrict__ c,
                                double reg, double* __restrict__ gamma)
{
    if (threadIdx.x != 0 || blockIdx.x != 0) return;
    const int MM = 20;
    double A[MM][MM];
    double b[MM];
    for (int i = 0; i < M; ++i) {
        b[i] = c[i];
        for (int j = 0; j < M; ++j) A[i][j] = a[i + j * M] + (i == j ? reg : 0.0);
    }
    for (int k = 0; k < M; ++k) {
        int piv = k; double mx = fabs(A[k][k]);
        for (int i = k + 1; i < M; ++i) { const double v = fabs(A[i][k]); if (v > mx) { mx = v; piv = i; } }
        if (piv != k) {
            for (int j = 0; j < M; ++j) { const double t = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = t; }
            const double t = b[k]; b[k] = b[piv]; b[piv] = t;
        }
        const double akk = A[k][k];
        for (int i = k + 1; i < M; ++i) {
            const double f = A[i][k] / akk;
            for (int j = k; j < M; ++j) A[i][j] -= f * A[k][j];
            b[i] -= f * b[k];
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < M; ++j) s -= A[i][j] * gamma[j];
        gamma[i] = s / A[i][i];
    }
}

// Stage 6 (S6.5): max|a[i] − b[i]| over n (the SCF convergence dq on q_sh).
// One block, grid-stride, tree max-reduction → out (1 double). Claude Generated.
__global__ void k_maxabsdiff(const double* __restrict__ a, const double* __restrict__ b,
                             int n, double* out)
{
    extern __shared__ double sdata[];
    const int tid = threadIdx.x;
    double m = 0.0;
    for (int i = tid; i < n; i += blockDim.x) m = fmax(m, fabs(a[i] - b[i]));
    sdata[tid] = m; __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] = fmax(sdata[tid], sdata[tid + s]); __syncthreads(); }
    if (tid == 0) *out = sdata[0];
}

// Claude Generated (Nov 2026): sum of (a[i] − b[i])^2 over n, one block, grid-stride, tree reduction (RMS of the SCC
// residual for scf_criterion xtb).
__global__ void k_sumsqdiff(const double* __restrict__ a, const double* __restrict__ b,
                            int n, double* out)
{
    extern __shared__ double sdata[];
    const int tid = threadIdx.x;
    double acc = 0.0;
    for (int i = tid; i < n; i += blockDim.x) { const double d = a[i] - b[i]; acc += d * d; }
    sdata[tid] = acc; __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) { if (tid < s) sdata[tid] += sdata[tid + s]; __syncthreads(); }
    if (tid == 0) *out = sdata[0];
}

XtbGpuContext::XtbGpuContext(int device)
    : m_impl(std::make_unique<Impl>())
{
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count == 0)
        return; // no device — caller falls back to CPU

    // Claude Generated (Sep 2026, multi-GPU): device < 0 keeps the historical behaviour
    // (whatever device is current on this thread, normally 0). An explicit index binds the
    // calling thread to that device BEFORE the stream and the cuBLAS/cuSOLVER handles are
    // created, because CUDA ties all of them to the device that is current at creation.
    if (device >= count)
        return; // invalid index — caller falls back to CPU (the adapter warns)
    if (device >= 0 && cudaSetDevice(device) != cudaSuccess)
        return;
    if (cudaGetDevice(&m_impl->device) != cudaSuccess)
        return;

    cudaDeviceProp prop{};
    if (cudaGetDeviceProperties(&prop, m_impl->device) == cudaSuccess)
        m_impl->name = prop.name;

    if (cudaStreamCreate(&m_impl->stream) != cudaSuccess)
        return;

    if (cublasCreate(&m_impl->cublas) != CUBLAS_STATUS_SUCCESS)
        return;
    cublasSetStream(m_impl->cublas, m_impl->stream);

    if (cusolverDnCreate(&m_impl->cusolver) != CUSOLVER_STATUS_SUCCESS)
        return;
    cusolverDnSetStream(m_impl->cusolver, m_impl->stream);
#ifdef USE_SYCL
    m_impl->cusolver->host_potrf = true;
#endif

    m_impl->ok = true;
}

XtbGpuContext::~XtbGpuContext()
{
    if (!m_impl)
        return;
    // The multi-GPU solver switches devices while it tears down; drop it first.
    m_impl->dist.reset();
    m_impl->releaseDensityHelpers();
#ifdef USE_SYCL
    m_impl->releaseSecond();
#endif
    m_impl->releaseRemoteBackup();
    // Free the handles and every CudaBuffer (destroyed with m_impl) on OUR device.
    bindDevice();
    if (m_impl->cusolver) cusolverDnDestroy(m_impl->cusolver);
    if (m_impl->cublas)   cublasDestroy(m_impl->cublas);
    if (m_impl->stream)   cudaStreamDestroy(m_impl->stream);
}

bool XtbGpuContext::ok() const { return m_impl && m_impl->ok; }

bool XtbGpuContext::deviceHasFastFp64() const
{
    if (!m_impl || m_impl->device < 0) return false;
    cudaDeviceProp prop{};
    if (cudaGetDeviceProperties(&prop, m_impl->device) != cudaSuccess) return false;
    // FP64:FP32 is 1:2 on the datacenter parts and 1:32 / 1:64 elsewhere. By compute capability:
    // 6.0 P100, 7.0 V100, 8.0 A100, 9.x H100/H200/GH200, 10.x B200 - all 1:2. Consumer/workstation
    // (7.5, 8.6, 8.9, 12.x incl. the RTX PRO Blackwell parts) are not.
    const int cc = prop.major * 10 + prop.minor;
    return cc == 60 || cc == 70 || cc == 80 || prop.major == 9 || prop.major == 10;
}

std::string XtbGpuContext::deviceName() const
{
    return m_impl ? m_impl->name : std::string();
}

int XtbGpuContext::deviceId() const { return m_impl ? m_impl->device : -1; }

bool XtbGpuContext::bindDevice() const
{
    if (!m_impl || m_impl->device < 0) return false;
    int cur = -1;
    if (cudaGetDevice(&cur) == cudaSuccess && cur == m_impl->device) return true;
    return cudaSetDevice(m_impl->device) == cudaSuccess;
}

bool XtbGpuContext::deviceAvailable()
{
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
}

int XtbGpuContext::deviceCount()
{
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess ? count : 0;
}

bool XtbGpuContext::solveGeneralizedEigenF64(const double* F, const double* L, int n,
                                             double* C, double* eps)
{
    if (!ok() || n <= 0 || !F || !L || !C || !eps)
        return false;

    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);

    CudaBuffer<double> dA, dL, dW;
    try {
        dA.alloc(static_cast<int>(nn)); // Fock → Ã → C̃ → C (in place)
        dL.alloc(static_cast<int>(nn)); // lower Cholesky factor L (constant per geometry)
        dW.alloc(n);                    // eigenvalues
    } catch (...) {
        return false;
    }

    if (cudaMemcpyAsync(dA.ptr, F, sizeof(double) * nn, cudaMemcpyHostToDevice, stream) != cudaSuccess)
        return false;
    if (cudaMemcpyAsync(dL.ptr, L, sizeof(double) * nn, cudaMemcpyHostToDevice, stream) != cudaSuccess)
        return false;

    const double one = 1.0;

    // Step 1: dA <- F · L⁻ᵀ      (solve X·Lᵀ = F)
    if (cublasDtrsm(m_impl->cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, &one, dL.ptr, n, dA.ptr, n)
        != CUBLAS_STATUS_SUCCESS)
        return false;
    // Step 2: dA <- L⁻¹ · dA     (solve L·X = dA)  ⇒  Ã = L⁻¹·F·L⁻ᵀ
    if (cublasDtrsm(m_impl->cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, n, &one, dL.ptr, n, dA.ptr, n)
        != CUBLAS_STATUS_SUCCESS)
        return false;

    // Standard symmetric eigensolve of Ã (lower): eigenvectors overwrite dA
    // (column-major), ascending eigenvalues into dW.
    int lwork = 0;
    if (cusolverDnDsyevd_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                    CUBLAS_FILL_MODE_LOWER, n, dA.ptr, n, dW.ptr, &lwork)
        != CUSOLVER_STATUS_SUCCESS)
        return false;

    CudaBuffer<double> dWork;
    CudaBuffer<int>    dInfo;
    try {
        dWork.alloc(lwork > 0 ? lwork : 1);
        dInfo.alloc(1);
    } catch (...) {
        return false;
    }

    if (cusolverDnDsyevd(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
                         n, dA.ptr, n, dW.ptr, dWork.ptr, lwork, dInfo.ptr)
        != CUSOLVER_STATUS_SUCCESS)
        return false;

    // Step 3: dA <- L⁻ᵀ · C̃      (solve Lᵀ·C = C̃)  ⇒  generalized eigenvectors C
    if (cublasDtrsm(m_impl->cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, &one, dL.ptr, n, dA.ptr, n)
        != CUBLAS_STATUS_SUCCESS)
        return false;

    int info = 1;
    if (cudaMemcpyAsync(&info, dInfo.ptr, sizeof(int), cudaMemcpyDeviceToHost, stream) != cudaSuccess)
        return false;
    if (cudaMemcpyAsync(C, dA.ptr, sizeof(double) * nn, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
        return false;
    if (cudaMemcpyAsync(eps, dW.ptr, sizeof(double) * n, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
        return false;
    if (cudaStreamSynchronize(stream) != cudaSuccess)
        return false;

    return info == 0; // cusolver devInfo: 0 = success
}

/* ====================================================================== *
 *  Device-resident GFN1 SCF (Stage 2). H0/S/L stay on the GPU for the
 *  whole loop; only length-n vectors cross the bus per iteration.
 * ====================================================================== */

bool XtbGpuContext::residentBegin(const double* H0, const double* S,
                                  const double* L, int n)
{
    if (!ok() || n <= 0 || !H0 || !S || !L)
        return false;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    try {
        // Geometry-constant matrices, uploaded exactly once for this geometry.
        m_impl->sparse = false;   // host-uploaded integrals are always dense
        m_impl->dH0.upload(H0, static_cast<int>(nn), m_impl->stream);
        m_impl->dS.upload(S, static_cast<int>(nn), m_impl->stream);
        m_impl->dL.upload(L, static_cast<int>(nn), m_impl->stream);
#ifdef USE_SYCL
        m_impl->l_pending = m_impl->l_dropped = false;
#endif
        ++m_impl->l_generation;
        // Resident work buffers, reused across iterations.
        m_impl->dC.alloc(static_cast<int>(nn));
        m_impl->dP.alloc(static_cast<int>(nn));
        m_impl->dCw.alloc(static_cast<int>(nn));
        m_impl->dEps.alloc(n);
        m_impl->dVao.alloc(n);
        m_impl->dOcc.alloc(n);
        m_impl->dPop.alloc(n);
        // cuSOLVER dsyevd workspace (size is geometry-constant for fixed n).
        int lwork = 0;
        if (cusolverDnDsyevd_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                        CUBLAS_FILL_MODE_LOWER, n, m_impl->dC.ptr, n,
                                        m_impl->dEps.ptr, &lwork)
            != CUSOLVER_STATUS_SUCCESS)
            return false;
        m_impl->lwork = lwork;
        m_impl->dWork.alloc(lwork > 0 ? lwork : 1);
        m_impl->dInfo.alloc(1);
    } catch (...) {
        return false;
    }
    m_impl->resident_n = n;
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

// AP1 (Claude Generated): pad the host eigenvalue array beyond the partial window
// [0,neig) with an ascending sentinel safely above the highest computed eigenvalue.
// Those orbitals then carry occ≈0 in the host Fermi/integer occupation, so the
// density (lowest ncol≤neig columns) and the band/Fermi search are bit-faithful to
// a full solve whenever neig covers the occupied(+kT) window (validated by the caller).
static inline void fillEpsSentinel(double* eps_out, int neig, int n)
{
    const double sentinel = eps_out[neig - 1] + 1.0e3;  // Hartree; >> any valence eps
    for (int i = neig; i < n; ++i) eps_out[i] = sentinel;
}

// Reduce the Fock now in dC to standard form with the cached L, solve (dsyevd),
// back-transform → generalized eigenvectors in dC, eigenvalues → eps_out. The
// device analogue of the CPU dsygst+dsyevd+dtrsm path, reusing the resident L (no
// per-iteration L upload). Shared by residentSolve and residentSolveMultipole.
// ---- Stage 2: pseudo-diagonalisation (docs/GFN2_GPU_COST_PLAN.md) ----------------------------
// Claude Generated (Sep 29, 2026). Between two SCF steps the Fock matrix changes little, so the
// previous eigenvectors C (AO basis, C^T S C = I) are already close. One first-order Jacobi
// rotation between the occupied (o) and virtual (v) blocks removes the coupling
//     G = C^T F C,   theta_ai = G_ai / (G_ii - G_aa),   C_o += C_v theta,   C_v -= C_o theta^T
// (Stewart, Csaszar, Pulay, J. Comput. Chem. 3 (1982) 227), and a Cholesky re-orthonormalisation
// in the S metric (C^T S C = (L^T C)^T (L^T C) = R^T R, C <- C R^-1) restores C^T S C = I. The
// Cholesky order keeps the occupied span: column i only mixes with columns <= i. Only GEMMs, so it
// replaces an eigensolve whose tridiagonalisation is memory-bound. The orbital energies are the
// Rayleigh quotients G_pp of the rotated-from vectors (occupied block first, virtual block after -
// the occupation kernel does not need them sorted).

// g[p] = sum_mu C(mu,p) T(mu,p), accumulated in FP64; one block per column.
template <typename R>
__global__ void k_pseudo_coldot(const R* __restrict__ C, const R* __restrict__ T, int n,
                                double* __restrict__ g)
{
    extern __shared__ double sred[];
    const int p = blockIdx.x;
    const size_t off = static_cast<size_t>(p) * n;
    double acc = 0.0;
    for (int mu = threadIdx.x; mu < n; mu += blockDim.x)
        acc += static_cast<double>(C[off + mu]) * static_cast<double>(T[off + mu]);
    sred[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) sred[threadIdx.x] += sred[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) g[p] = sred[0];
}

// stats[0] = max_i g_i (occupied), stats[1] = min_a g_a (virtual). One block.
__global__ void k_pseudo_gap(const double* __restrict__ g, int no, int n, double* __restrict__ stats)
{
    extern __shared__ double sred[];
    double hi = -1e300, lo = 1e300;
    for (int p = threadIdx.x; p < n; p += blockDim.x) {
        if (p < no) hi = fmax(hi, g[p]); else lo = fmin(lo, g[p]);
    }
    double* smax = sred;
    double* smin = sred + blockDim.x;
    smax[threadIdx.x] = hi; smin[threadIdx.x] = lo;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
            smax[threadIdx.x] = fmax(smax[threadIdx.x], smax[threadIdx.x + s]);
            smin[threadIdx.x] = fmin(smin[threadIdx.x], smin[threadIdx.x + s]);
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) { stats[0] = smax[0]; stats[1] = smin[0]; }
}

// theta_ai = G_ai / (g_i - g_a) in place (G_ov is nv x no, column-major), and the largest
// |theta| as the bit pattern of a non-negative float (monotone as unsigned int).
template <typename R>
__global__ void k_pseudo_theta(R* __restrict__ gov, const double* __restrict__ g, int no, int nv,
                               unsigned int* __restrict__ maxbits)
{
    const size_t total = static_cast<size_t>(nv) * no;
    unsigned int local = 0u;
    for (size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x; e < total;
         e += static_cast<size_t>(gridDim.x) * blockDim.x) {
        const int a = static_cast<int>(e % nv), i = static_cast<int>(e / nv);
        const double t = static_cast<double>(gov[e]) / (g[i] - g[no + a]);
        gov[e] = static_cast<R>(t);
        const unsigned int bits = __float_as_uint(fabsf(static_cast<float>(t)));
        local = bits > local ? bits : local;
    }
    atomicMax(maxbits, local);
}

// Diagonal of the S-metric Gram matrix, M_pp = sum_mu B(mu,p)^2, accumulated in FP64 and written
// over the syrk diagonal. Measured on polymer: the FP32 syrk diagonal of these sums of ~3000
// squares is systematically ~1e-6 too small per column (sum over the occupied block -1.8e-3), so
// the Cholesky normalised every orbital slightly too long and the electron count drifted by
// ~4e-3 (SCC energy 1.9 mEh off). The off-diagonal elements keep their syrk values.
template <typename R>
__global__ void k_pseudo_gram_diag(const R* __restrict__ B, int n, R* __restrict__ M)
{
    extern __shared__ double sred[];
    const int p = blockIdx.x;
    const size_t off = static_cast<size_t>(p) * n;
    double acc = 0.0;
    for (int mu = threadIdx.x; mu < n; mu += blockDim.x) {
        const double x = static_cast<double>(B[off + mu]);
        acc += x * x;
    }
    sred[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) sred[threadIdx.x] += sred[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) M[static_cast<size_t>(p) + off] = static_cast<R>(sred[0]);
}

// Precision overloads of the cuBLAS/cuSOLVER calls of the pseudo step.
#ifdef USE_SYCL
/// Number of bf16 parts (SyclrtParts) per kind of FP32 product, Claude Generated (Dec 2026). CURCUMA_GPU_PARTS: one digit per kind in this
/// order, 0 = plain FP32 (a single 0 for all). Corrections (rotations, small remainders) need few digits, F C, overlaps and densities all: with
/// two parts for one of these the SCF takes 1 to 3 more iterations. Below 1000 basis functions plain FP32, nothing to gain there.
enum Product { P_FC, P_ROTATE, P_ANGLES, P_BLOCKS, P_OVERLAP, P_SERIES, P_DENSITY, P_DENSITY_REST, P_FC_OCC64, P_CORRECT64, P_EXACT_REST, P_W, P_COUNT };
static int productParts(Product p, int n)
{
    if (n < 1000) return 0;
    static const std::string digits = [] {
        const char* e = std::getenv("CURCUMA_GPU_PARTS");
        std::string d = e && *e ? e : "321233323223";
        d.resize(P_COUNT, d.size() == 1 ? d[0] : '0');
        return d;
    }();
    return std::clamp(digits[p] - '0', 0, 3);
}
#define PRODUCT_SCOPE(p) SyclrtParts product_parts(productParts(p, n))
#define PRODUCT_KIND(p) product_parts.set(productParts(p, n))
#else
#define PRODUCT_SCOPE(p)
#define PRODUCT_KIND(p)
#endif

namespace pseudo_blas {
inline cublasStatus_t gemm(cublasHandle_t h, cublasOperation_t a, cublasOperation_t b, int m, int n, int k,
                           const float* al, const float* A, int lda, const float* B, int ldb,
                           const float* be, float* C, int ldc)
{ return cublasSgemm(h, a, b, m, n, k, al, A, lda, B, ldb, be, C, ldc); }
inline cublasStatus_t gemm(cublasHandle_t h, cublasOperation_t a, cublasOperation_t b, int m, int n, int k,
                           const double* al, const double* A, int lda, const double* B, int ldb,
                           const double* be, double* C, int ldc)
{ return cublasDgemm(h, a, b, m, n, k, al, A, lda, B, ldb, be, C, ldc); }
inline cublasStatus_t trmm(cublasHandle_t h, int n, const float* al, const float* L, const float* C, float* B)
{ return cublasStrmm(h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, al, L, n, C, n, B, n); }
inline cublasStatus_t trmm(cublasHandle_t h, int n, const double* al, const double* L, const double* C, double* B)
{ return cublasDtrmm(h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, al, L, n, C, n, B, n); }
inline cublasStatus_t syrk(cublasHandle_t h, int n, const float* al, const float* B, const float* be, float* M)
{ return cublasSsyrk(h, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, n, n, al, B, n, be, M, n); }
inline cublasStatus_t syrk(cublasHandle_t h, int n, const double* al, const double* B, const double* be, double* M)
{ return cublasDsyrk(h, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, n, n, al, B, n, be, M, n); }
inline cublasStatus_t trsm(cublasHandle_t h, int n, const float* al, const float* R, float* C)
{ return cublasStrsm(h, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, n, al, R, n, C, n); }
inline cublasStatus_t trsm(cublasHandle_t h, int n, const double* al, const double* R, double* C)
{ return cublasDtrsm(h, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, n, al, R, n, C, n); }
inline cusolverStatus_t potrfSize(cusolverDnHandle_t h, int n, float* M, int* lw)
{ return cusolverDnSpotrf_bufferSize(h, CUBLAS_FILL_MODE_UPPER, n, M, n, lw); }
inline cusolverStatus_t potrfSize(cusolverDnHandle_t h, int n, double* M, int* lw)
{ return cusolverDnDpotrf_bufferSize(h, CUBLAS_FILL_MODE_UPPER, n, M, n, lw); }
inline cusolverStatus_t potrf(cusolverDnHandle_t h, int n, float* M, float* w, int lw, int* info)
{ return cusolverDnSpotrf(h, CUBLAS_FILL_MODE_UPPER, n, M, n, w, lw, info); }
inline cusolverStatus_t potrf(cusolverDnHandle_t h, int n, double* M, double* w, int lw, int* info)
{ return cusolverDnDpotrf(h, CUBLAS_FILL_MODE_UPPER, n, M, n, w, lw, info); }
} // namespace pseudo_blas

#if XTB_CARD_STEPS
// M += 1 (Claude Generated, Dec 2026).
__global__ void k_add_unit(float* __restrict__ M, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) M[i + static_cast<size_t>(i) * n] += 1.0f;
}

// As k_pseudo_gram_error for an FP32 Gram matrix M = A^T B, A = B or B = S A (n columns of length len): the diagonal is summed again in FP64
// from A and B, see k_pseudo_gram_diag. E = M - shift. Claude Generated (Dec 2026).
__global__ void k_pseudo_gram_error_f(const float* __restrict__ M, const float* A, const float* B, float* __restrict__ E, int n, int len,
                                      double shift, unsigned int* __restrict__ maxbits)
{
    extern __shared__ double sred[];
    const size_t j = blockIdx.x;
    double acc = 0.0;
    for (size_t k = threadIdx.x; k < static_cast<size_t>(len); k += blockDim.x) {
        acc += static_cast<double>(A[k + j * len]) * B[k + j * len];
    }
    sred[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) sred[threadIdx.x] += sred[threadIdx.x + s];
        __syncthreads();
    }
    const double diag = sred[0] - shift;
    __syncthreads();
    acc = 0.0;
    for (size_t i = threadIdx.x; i < static_cast<size_t>(n); i += blockDim.x) {
        const double m = i == j ? diag : static_cast<double>(i < j ? M[i + j * n] : M[j + i * n]);
        E[i + j * n] = static_cast<float>(m);
        acc += fabs(m);
    }
    sred[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) sred[threadIdx.x] += sred[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) atomicMax(maxbits, __float_as_uint(static_cast<float>(sred[0])));
}

// A += D, B = c A (Claude Generated, Dec 2026).
__global__ void k_add_f(const float* __restrict__ D, float* __restrict__ A, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) A[e] += D[e];
}

__global__ void k_pseudo_half(const float* __restrict__ A, float* __restrict__ B, float c, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) B[e] = c * A[e];
}

/**
 * C_o <- C_o (C_o^T S C_o)^(-1/2) in FP32 for the occupied orbitals only (Claude Generated, Dec 2026), by the series
 * 1 - E/2 + 3/8 E^2. B: n x no scratch, M: n x n scratch. The virtual orbitals keep an error of theta^2; they enter the
 * next step only through theta. 1 = done, 0 = not applicable (C untouched), -1 = failed.
 * With theta (nv x no) the overlap comes from the rotation itself: C_o + C_v theta of an orthonormal set has
 * C_o^T S C_o = 1 + theta^T theta, no product with L. Used for small rotations after a step with the full product.
 */
int XtbGpuContext::Impl::orthonormaliseOccF(int n, int no, const float* L, float* C, float* B, float* M, const float* theta)
{
    const size_t oo = static_cast<size_t>(no) * no, nocc = static_cast<size_t>(n) * no;
    if (2 * oo > static_cast<size_t>(n) * n) return 0;
    const int b = 256;
    const float one = 1.0f, zero = 0.0f, mone = -1.0f, c1 = 0.5f, c2 = -0.375f;
    float *Q = M, *E = M + oo;
    PRODUCT_SCOPE(P_SERIES);
    if (theta) {
        if (cublasSsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, no, n - no, &one, theta, n - no, &zero, M, no) != CUBLAS_STATUS_SUCCESS)
            return -1;
    } else if (l_pending) {   // L holds S
        if (!gramWithS(n, no, L, C, B, M)) return -1;
    } else if (cublasStrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, no, &one, L, n, C, n, B, n)
            != CUBLAS_STATUS_SUCCESS
        || cublasSsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, no, n, &one, B, n, &zero, M, no) != CUBLAS_STATUS_SUCCESS)
        return -1;
    dPsMax.zero(1, stream);
    k_pseudo_gram_error_f<<<no, b, b * sizeof(double), stream>>>(M, theta ? theta : (l_pending ? C : B), theta ? theta : B, E, no, theta ? n - no : n, theta ? 0.0 : 1.0,
                                                                 dPsMax.ptr);
    unsigned int maxbits = 0u;
    dPsMax.download(&maxbits, 1, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    float max_e = 0.0f;
    std::memcpy(&max_e, &maxbits, sizeof(float));
    if (!(max_e < 3.0e-3f)) return 0;
    k_pseudo_half<<<static_cast<int>((oo + b - 1) / b), b, 0, stream>>>(E, Q, c1, oo);
    if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, no, no, no, &c2, E, no, E, no, &one, Q, no) != CUBLAS_STATUS_SUCCESS
        || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &mone, C, n, Q, no, &zero, B, n) != CUBLAS_STATUS_SUCCESS)
        return -1;
    k_add_f<<<static_cast<int>((nocc + b - 1) / b), b, 0, stream>>>(B, C, nocc);
    return cudaGetLastError() == cudaSuccess ? 1 : -1;
}
#endif

#if XTB_CARD_STEPS
// t_i = sum_a theta_ai^2, one block per column, and the largest t_i (bits as in k_pseudo_theta). Claude Generated (Dec 2026).
__global__ void k_theta_colsq(const float* __restrict__ theta, float* __restrict__ t, int nv, unsigned int* __restrict__ maxbits)
{
    extern __shared__ float sredf[];
    const size_t off = static_cast<size_t>(blockIdx.x) * nv;
    float acc = 0.0f;
    for (int a = threadIdx.x; a < nv; a += blockDim.x) acc += theta[off + a] * theta[off + a];
    sredf[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) sredf[threadIdx.x] += sredf[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        t[blockIdx.x] = sredf[0];
        atomicMax(maxbits, __float_as_uint(sredf[0]));
    }
}

// C_i -= C_i t_i / 2 (Claude Generated, Dec 2026).
__global__ void k_shrink_cols(float* __restrict__ C, const float* __restrict__ t, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) C[e] -= 0.5f * t[e / n] * C[e];
}

/**
 * After a small rotation C_o + C_v theta of an orthonormal set, C_o^T S C_o = 1 + theta^T theta. This only restores the norms,
 * C_i (1 - t_i/2) with t_i = (theta^T theta)_ii, so that the number of electrons stays right; the elements between different
 * orbitals, |theta^T theta|_ij <= max t, stay. Allowed while their sum over the steps is below 1e-4 max|dq|: at 1e-2
 * the first SCF of a series took three more iterations. The last step (FP64) measures C_o^T S C_o and removes the rest.
 * 1 = done, 0 = rest too large (C untouched), -1 = failed. CURCUMA_GPU_ORTH_NORMS = the 1e-4, 0 = off;
 * CURCUMA_GPU_ORTH_FLOOR = t below which the norms always do, 0 = no such limit.
 * Claude Generated (Dec 2026).
 */
int XtbGpuContext::Impl::normaliseOccF(int n, int no, const float* theta, float* C, float* t, float max_theta)
{
    static const double limit = [] { const char* e = std::getenv("CURCUMA_GPU_ORTH_NORMS"); return e && *e ? std::atof(e) : 1.0e-4; }();
    // A rest below the FP32 rounding of C (6e-8) is nothing the series could remove; it knows the angles of this step only.
    static const double floor = [] { const char* e = std::getenv("CURCUMA_GPU_ORTH_FLOOR"); return e && *e ? std::atof(e) : 3.0e-8; }();
    if (!(limit > 0.0) || !(max_theta * max_theta < std::max(limit * last_dq, floor))) return 0;
    const int b = 256;
    const size_t nocc = static_cast<size_t>(n) * no;
    dPsMax.zero(1, stream);
    k_theta_colsq<<<no, b, b * sizeof(float), stream>>>(theta, t, n - no, dPsMax.ptr);
    unsigned int maxbits = 0u;
    dPsMax.download(&maxbits, 1, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    float tmax = 0.0f;
    std::memcpy(&tmax, &maxbits, sizeof(float));
    const bool ok = tmax < floor || ps_orth_rest + tmax < limit * last_dq;
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE norms: max|dq| %.3g largest t %.3g rest %.3g %s\n", last_dq, static_cast<double>(tmax),
                       static_cast<double>(ps_orth_rest), ok ? "norms only" : "series");
    if (!ok) return 0;
    k_shrink_cols<<<static_cast<int>((nocc + b - 1) / b), b, 0, stream>>>(C, t, n, nocc);
    ps_orth_rest += tmax;
    return cudaGetLastError() == cudaSuccess ? 1 : -1;
}

/**
 * Largest or smallest eigenvalue of a symmetric m x m operator, apply(X, Y): Y = A X for 32 columns, Claude Generated (Dec 2026).
 * Block Krylov space of the given number of blocks, started from the 32 unit vectors with the outermost diagonal elements g (device), orthonormalised in FP32,
 * then the eigenvalues of the projected matrix. false = failed.
 */
template <typename Apply>
bool XtbGpuContext::Impl::edgeEigenvalue(int m, const double* g, bool highest, int blocks, Apply apply, double& value)
{
    const int k = std::min(32, m);
    blocks = std::min(blocks, m / k);
    const int K = k * blocks;
    const size_t len = static_cast<size_t>(m) * k, all = len * blocks;
    const float one = 1.0f, zero = 0.0f, mone = -1.0f;
    const int n = loop_nao;
    PRODUCT_SCOPE(P_OVERLAP);
    std::vector<double> h(m), w(K);
    std::vector<float> start(len, 0.0f), H(static_cast<size_t>(K) * K);
    std::vector<int> order(m);
    CudaBuffer<double> A, W, work;
    CudaBuffer<float> workf;
    try { dEdge.ensure(static_cast<int>(2 * all + static_cast<size_t>(K) * K)); dInfo.ensure(1); } catch (...) { return false; }
    if (cudaMemcpyAsync(h.data(), g, sizeof(double) * m, cudaMemcpyDeviceToHost, stream) != cudaSuccess
        || cudaStreamSynchronize(stream) != cudaSuccess)
        return false;
    for (int i = 0; i < m; ++i) order[i] = i;
    std::partial_sort(order.begin(), order.begin() + k, order.end(),
                      [&](int x, int y) { return h[x] == h[y] ? x < y : (highest ? h[x] > h[y] : h[x] < h[y]); });
    for (int c = 0; c < k; ++c) start[order[c] + static_cast<size_t>(c) * m] = 1.0f;
    float *Q = dEdge.ptr, *Y = Q + all, *P = Y + all;
    if (cudaMemcpyAsync(Q, start.data(), sizeof(float) * len, cudaMemcpyHostToDevice, stream) != cudaSuccess) return false;
    int used = 0;
    for (int j = 0; j < blocks; ++j) {
        if (!apply(Q + j * len, Y + j * len)) return false;
        used = j + 1;
        if (used == blocks) break;
        float* N = Q + used * len;
        if (cudaMemcpyAsync(N, Y + j * len, sizeof(float) * len, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return false;
        int info = 0;
        for (int pass = 0; pass < 2 && info == 0; ++pass) {   // N orthogonal to the blocks before, then N = N R^-1
            int lw = 0;
            if (cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, used * k, k, m, &one, Q, m, N, m, &zero, P, K) != CUBLAS_STATUS_SUCCESS
                || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, m, k, used * k, &mone, Q, m, P, K, &one, N, m) != CUBLAS_STATUS_SUCCESS
                || cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, k, k, m, &one, N, m, N, m, &zero, P, k) != CUBLAS_STATUS_SUCCESS
                || pseudo_blas::potrfSize(cusolver, k, P, &lw) != CUSOLVER_STATUS_SUCCESS)
                return false;
            try { workf.ensure(std::max(1, lw)); } catch (...) { return false; }
            if (pseudo_blas::potrf(cusolver, k, P, workf.ptr, lw, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS) return false;
            dInfo.download(&info, 1, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            if (info == 0 && cublasStrsm(cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, m, k, &one, P, k,
                                         N, m) != CUBLAS_STATUS_SUCCESS)
                return false;
        }
        if (info != 0) break;   // the space is exhausted
    }
    const int d = used * k;
    if (cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, d, d, m, &one, Q, m, Y, m, &zero, P, d) != CUBLAS_STATUS_SUCCESS
        || cudaMemcpyAsync(H.data(), P, sizeof(float) * d * d, cudaMemcpyDeviceToHost, stream) != cudaSuccess
        || cudaStreamSynchronize(stream) != cudaSuccess)
        return false;
    std::vector<double> S(static_cast<size_t>(d) * d);
    for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) S[a + static_cast<size_t>(b) * d] = 0.5 * (static_cast<double>(H[a + static_cast<size_t>(b) * d]) + H[b + static_cast<size_t>(a) * d]);
    int lw = 0, info = 1;
    try {
        A.ensure(d * d); W.ensure(d);
        A.upload(S.data(), d * d, stream);
        if (cusolverDnDsyevd_bufferSize(cusolver, CUSOLVER_EIG_MODE_NOVECTOR, CUBLAS_FILL_MODE_LOWER, d, A.ptr, d, W.ptr, &lw) != CUSOLVER_STATUS_SUCCESS)
            return false;
        work.ensure(std::max(1, lw));
    } catch (...) { return false; }
    if (cusolverDnDsyevd(cusolver, CUSOLVER_EIG_MODE_NOVECTOR, CUBLAS_FILL_MODE_LOWER, d, A.ptr, d, W.ptr, work.ptr, lw, dInfo.ptr)
        != CUSOLVER_STATUS_SUCCESS)
        return false;
    W.download(w.data(), d, stream);
    dInfo.download(&info, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess || info != 0) return false;
    value = highest ? w[d - 1] : w[0];
    return std::isfinite(value);
}
#endif

/**
 * One pseudo-diagonalisation step in precision R (float or double), Claude Generated (Sep 29, 2026).
 * In:  F (n x n Fock, AO basis), L (lower Cholesky factor of S), C (previous eigenvectors, C^T S C = I,
 *      occupied block first). Scratch: Tb (n x n), Gov (nv x no), M (n x n; may alias F - F is not read
 *      after step 1), work (potrf).
 * Out: C rotated and S-orthonormalised, g = Rayleigh quotients of the rotated-from vectors.
 * Returns 1 on success, 0 when the step was rejected before C was touched (small gap or a large
 * rotation), -1 on a failure after C was modified.
 */
#if XTB_CARD_STEPS
__global__ void k_set_diag_f(const double* __restrict__ d, float* __restrict__ O, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) O[i + static_cast<size_t>(i) * n] = static_cast<float>(d[i]);
}
#endif

#ifdef USE_SYCL
/// G_vv = V diag(l) V^T: C_v <- C_v V, G_ov <- V^T G_ov, G_vv <- diag(l), g_v <- l (Claude Generated, Dec 2026). work: n x n. 1 = done, 0 = nothing changed, -1 = error.
int XtbGpuContext::Impl::canonicalVirtuals(int n, int no, float* Cv, float* Gov, float* Gvv, float* work, double* gv)
{
    const int nv = n - no, b = 256;
    const size_t vv = static_cast<size_t>(nv) * nv, nvir = static_cast<size_t>(n) * nv, ov = static_cast<size_t>(nv) * no;
    const float one = 1.0f, zero = 0.0f;
    CudaBuffer<float> w;
    CudaBuffer<double> wd;
    int lw = 0, info = 1;
    try {
        w.ensure(nv); wd.ensure(nv);
        if (cusolverDnSsyevd_bufferSize(cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, nv, Gvv, nv, w.ptr, &lw) != CUSOLVER_STATUS_SUCCESS) return 0;
        dPsWork.ensure(std::max(1, lw));
        if (cusolverDnSsyevd(cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, nv, Gvv, nv, w.ptr, dPsWork.ptr, lw, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS) return 0;
        dInfo.download(&info, 1, stream);
    } catch (...) { return 0; }
    if (cudaStreamSynchronize(stream) != cudaSuccess || info != 0) return 0;
    if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, nv, nv, &one, Cv, n, Gvv, nv, &zero, work, n) != CUBLAS_STATUS_SUCCESS
        || cudaMemcpyAsync(Cv, work, sizeof(float) * nvir, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
        || cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, no, nv, &one, Gvv, nv, Gov, nv, &zero, work, nv) != CUBLAS_STATUS_SUCCESS
        || cudaMemcpyAsync(Gov, work, sizeof(float) * ov, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
        || cudaMemsetAsync(Gvv, 0, sizeof(float) * vv, stream) != cudaSuccess)
        return -1;
    k_f2d<<<(nv + b - 1) / b, b, 0, stream>>>(w.ptr, wd.ptr, static_cast<size_t>(nv));
    k_set_diag_f<<<(nv + b - 1) / b, b, 0, stream>>>(wd.ptr, Gvv, nv);
    if (cudaMemcpyAsync(gv, wd.ptr, sizeof(double) * nv, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return -1;
    return cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess ? 1 : -1;
}
#endif

template <typename R>
int XtbGpuContext::Impl::pseudoRotateOrthonormalise(int n, int no, const R* F, const R* L, R* C, R* Tb,
                                                    R* Gov, R* M, CudaBuffer<R>& work, double* g, const char* tag)
{
    XtbGpuContext::Impl& I = *this;
    namespace pb = pseudo_blas;
    const int nv = n - no;
    const int b = 256;
    const R one = 1, zero = 0, mone = -1;
    cudaStream_t stream = I.stream;
    R* Cv = C + static_cast<size_t>(no) * n;
    auto mark = [&](const char* what) { I.profMark((std::string(tag) + what).c_str()); };

    // 1. T = F C, g = diag(C^T F C), G_ov = C_v^T (F C_o).
    int nt = n;
    PRODUCT_SCOPE(P_FC);
#ifdef USE_SYCL
    // The virtual quotients only divide in theta; close to convergence those of an earlier step do.
    const bool fp32_step = std::is_same_v<R, float>;
    static const double gv_dq = [] { const char* e = std::getenv("CURCUMA_GPU_GV_DQ"); return e && *e ? std::atof(e) : 5.0e-2; }();
    if (fp32_step && I.ps_gv_valid && I.carry_rotations == 0 && I.last_dq < gv_dq && (Impl::stepShort() & 1)) nt = no;
#endif
    bool product = false;
    int own = no;   // occupied columns of this card
#ifdef USE_SYCL
    bool two = false;
    int vend = n;   // end of the virtual columns of this card
    if constexpr (std::is_same_v<R, float>) {
        // the coupled angles of the first step need all of F C here
        two = I.carry_rotations == 0 && I.twoReady(n, no);
        if (two) {
            own = no / 2;
            vend = nt == n ? no + nv / 2 : n;
            if (!I.twoStart(n, no, own, vend, F, C)) { I.secondOff("a copy or product failed"); two = false; own = no; }
        }
        if (!two && !I.patternTimes(n, nt, F, C, Tb)) return 0;
        if (two) {
            float* Tv = Tb + static_cast<size_t>(no) * n;
            if (!I.patternTimes(n, own, F, C, Tb) || (nt == n && !I.patternTimes(n, vend - no, F, Cv, Tv))) return 0;
            if (nt == n) k_pseudo_coldot<R><<<vend - no, b, b * sizeof(double), stream>>>(Cv, Tv, n, g + no);
        }
        product = true;
    }
#endif
    if (!product && pb::gemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, nt, n, &one, F, n, C, n, &zero, Tb, n) != CUBLAS_STATUS_SUCCESS)
        return 0;
    const int here = own < no ? own : nt;
    k_pseudo_coldot<R><<<here, b, b * sizeof(double), stream>>>(C, Tb, n, g);
#ifdef USE_SYCL
    if (fp32_step) I.ps_gv_valid = true;
#endif
    if (pb::gemm(I.cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, own, n, &one, Cv, n, Tb, n, &zero, Gov, nv) != CUBLAS_STATUS_SUCCESS)
        return 0;
#ifdef USE_SYCL
    if constexpr (std::is_same_v<R, float>) {
        if (two && (syclrtPeerCopy(Gov + static_cast<size_t>(own) * nv, stream, I.second.G.ptr, I.second.stream, sizeof(float) * static_cast<size_t>(nv) * (no - own), true) != cudaSuccess
                    || syclrtPeerCopy(g + own, stream, I.second.g.ptr, I.second.stream, sizeof(double) * (no - own), true) != cudaSuccess
                    || (nt == n && syclrtPeerCopy(g + vend, stream, I.second.g.ptr + (no - own), I.second.stream, sizeof(double) * (n - vend), true) != cudaSuccess)))
            return 0;
    }
#endif
    mark("F*C, diag(G), G_ov");

    // 2. Is one rotation safe? The occupied/virtual gap must be large against kT (occupations stay
    //    0/2 and the two blocks keep their order) and every rotation angle small.
    k_pseudo_gap<<<1, b, 2 * b * sizeof(double), stream>>>(g, no, n, I.dPsStats.ptr);
    I.dPsMax.zero(1, stream);
    k_pseudo_theta<R><<<1024, b, 0, stream>>>(Gov, g, no, nv, I.dPsMax.ptr);
    if (cudaGetLastError() != cudaSuccess) return 0;
    double stats[2] = {0.0, 0.0};
    unsigned int maxbits = 0u;
    I.dPsStats.download(stats, 2, stream);
    I.dPsMax.download(&maxbits, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return 0;
    float max_theta = 0.0f;
    std::memcpy(&max_theta, &maxbits, sizeof(float));
    I.pseudo_last_max_theta = max_theta;
    const double kT = I.loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    {   // Claude Generated (Oct 2026): CURCUMA_PSEUDO_TRACE=1 prints the quantities the gate decides on
        static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
        if (trace)
            fprintf(stderr, "PSTRACE gate: homo %.17g lumo %.17g gap %.17g max_theta %.9g\n", stats[0], stats[1],
                    stats[1] - stats[0], static_cast<double>(max_theta));
    }
#ifdef USE_SYCL
    const float limit = I.frag_state ? 0.15f : 0.1f, early_limit = I.frag_state ? 0.15f : 0.05f;   // orbitals of single molecules: coupled angles
#else
    const float limit = 0.1f, early_limit = 0.05f;
#endif
    if (!(stats[1] - stats[0] > std::max(30.0 * kT, 1.0e-3)) || !(max_theta < limit)) return 0;
    // Early step (Claude Generated, Dec 2026): far from convergence only for a clear gap and a small rotation. Without this
    // the SCF of separated ions (Na2Cl2, gap below 0.01 Eh) no longer converged.
    if (I.last_dq >= I.pseudo_max_dq && !(stats[1] - stats[0] > 0.05 && max_theta < early_limit)) return 0;
    mark("gap/theta check");
#ifdef USE_SYCL
    // Orbitals of the previous geometry: angles of the coupled orbitals (solveAngles). F C is complete in Tb here; F (= M) is
    // no longer needed and takes G_oo, r and p.
    if constexpr (std::is_same_v<R, float>) {
        static const bool carry_coupled = [] { const char* e = std::getenv("CURCUMA_GPU_CARRY_CORR"); return !(e && *e == '0'); }();
        if (carry_coupled && I.carry_rotations > 0 && nt == n && M == F) {
            bool room = true;
            try { I.dOccCg.ensure(static_cast<int>(static_cast<size_t>(nv) * n)); } catch (...) { room = false; }
            if (room) {
                PRODUCT_KIND(P_BLOCKS);
                float *Goo = M, *r = M + static_cast<size_t>(no) * no, *p = r + static_cast<size_t>(nv) * no;
                if (pb::gemm(I.cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, nv, n, &one, Cv, n, Tb + static_cast<size_t>(no) * n, n, &zero, I.dOccCg.ptr, nv)
                        != CUBLAS_STATUS_SUCCESS
                    || pb::gemm(I.cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, n, &one, C, n, Tb, n, &zero, Goo, no) != CUBLAS_STATUS_SUCCESS)
                    return 0;
                if (I.frag_state == 1) {   // empty orbitals of single molecules are far from eigenvectors: diagonalise F among them, once
                    I.frag_state = 2;
                    const int rv = I.canonicalVirtuals(n, no, Cv, Gov, I.dOccCg.ptr, Tb, g + no);
                    if (rv <= 0) return rv;
                    mark("empty orbitals diagonalised");
                }
                double homo = 0.0, lumo = 0.0;
                const auto occupied = [&](const float* x, float* y) {
                    return pb::gemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, no, std::min(32, no), no, &one, Goo, no, x, no, &zero, y, no) == CUBLAS_STATUS_SUCCESS;
                };
                const auto virt = [&](const float* x, float* y) {
                    return pb::gemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, nv, std::min(32, nv), nv, &one, I.dOccCg.ptr, nv, x, nv, &zero, y, nv)
                        == CUBLAS_STATUS_SUCCESS;
                };
                if (!I.edgeEigenvalue(no, g, true, 5, occupied, homo) || !I.edgeEigenvalue(nv, g + no, false, 5, virt, lumo)) return 0;
                mark("gap from eigenvalues");
                if (std::getenv("CURCUMA_PSEUDO_TRACE")) fprintf(stderr, "PSTRACE eigenvalues: homo %.9g lumo %.9g\n", homo, lumo);
                if (!(lumo - homo > std::max(30.0 * kT, 0.05)) || !I.solveAngles(no, nv, Goo, Gov, r, p, Tb)) return 0;
                I.ps_gvv_valid = true;
                mark("coupled angles");
            }
        }
    }
#endif

    PRODUCT_KIND(P_ROTATE);
#ifdef USE_SYCL
    if constexpr (std::is_same_v<R, float>) {
        if (two && !I.twoRotate(n, no, Gov)) { I.secondOff("a copy or product failed"); two = false; }
    }
#endif
    // 3. Rotate: keep the old C_v in Tb, then C_v -= C_o theta^T, C_o += C_v(old) theta.
    if (cudaMemcpyAsync(Tb, Cv, sizeof(R) * static_cast<size_t>(n) * nv, cudaMemcpyDeviceToDevice, stream)
            != cudaSuccess
        || pb::gemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, nv, no, &mone, C, n, Gov, nv, &one, Cv, n)
            != CUBLAS_STATUS_SUCCESS
        || pb::gemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, nv, &one, Tb, n, Gov, nv, &one, C, n)
            != CUBLAS_STATUS_SUCCESS)
        return -1;
    mark("rotation");
#ifdef USE_SYCL
    if constexpr (std::is_same_v<R, float>) {
        if (max_theta < 1.0e-2f && !I.dens_compl) {
            // Spin polarisation, 20 to 30 steps: the error of C_o^T S C_o from the angles alone grew to 2e-4, and its removal by the FP64 step
            // changed the charges by more than the mixing had left (20 more iterations). S again whenever max|dq| has fallen to a tenth.
            const bool measure = I.spin_channels && I.last_dq < 0.1 * I.ps_orth_dq;
            const bool from_theta = I.ps_orth_valid && !measure && max_theta < 3.0e-3f && (Impl::stepShort() & 2);
            if (from_theta) {
                const int rn = I.normaliseOccF(n, no, Gov, C, M, max_theta);
                if (rn < 0) return -1;
                mark("orth (occupied, norms)");
                if (rn == 1 && two) {   // the same norms there
                    Impl::SecondCard& h = I.second;
                    k_theta_colsq<<<no, b, b * sizeof(float), h.stream>>>(h.G.ptr, h.t.ptr, nv, h.max.ptr);
                    k_shrink_cols<<<static_cast<int>((static_cast<size_t>(n) * no + b - 1) / b), b, 0, h.stream>>>(h.C.ptr, h.t.ptr, n, static_cast<size_t>(n) * no);
                    if (cudaGetLastError() == cudaSuccess) { h.valid = I.solve_count; h.of = C; }
                }
                if (rn == 1) return 1;
            }
            const int rc = I.orthonormaliseOccF(n, no, L, C, Tb, M, from_theta ? Gov : nullptr);
            if (rc < 0) return -1;
            if (rc == 1) I.ps_orth_valid = true;
            if (rc == 1 && !from_theta) I.ps_orth_dq = I.last_dq;
            mark("orth (occupied, series)");
            if (rc == 1) return 1;
        }
    }
#endif

    // 4. S-orthonormalise: B = L^T C (into Tb), M = B^T B (upper, diagonal re-summed in FP64),
    //    M = R^T R, C <- C R^-1. The Cholesky order keeps the occupied span (column i mixes only
    //    with columns <= i).
    bool gram_done = false;
    PRODUCT_KIND(P_OVERLAP);
#ifdef USE_SYCL
    if constexpr (std::is_same_v<R, float>) {
        // Orbitals just made orthonormal by carryOrbitals: the rotation alone gives C^T S C = 1 + theta^T theta (occupied),
        // 1 + theta theta^T (virtual), 0 between them. Occupied orbitals meet S again in the next step (ps_orth_valid is false).
        static const bool theta_gram = [] { const char* e = std::getenv("CURCUMA_GPU_CARRY_GRAM"); return !(e && *e == '0'); }();
        if (theta_gram && I.carry_rotations == 1 && !I.frag_state) {   // the diagonalised empty orbitals are orthonormal to 1e-5 only: measured
            const size_t nn = static_cast<size_t>(n) * n;
            float* Mv = M + static_cast<size_t>(no) * n + no;
            if (cudaMemsetAsync(M, 0, sizeof(float) * nn, stream) != cudaSuccess
                || cublasSsyrk(I.cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, no, nv, &one, Gov, nv, &zero, M, n) != CUBLAS_STATUS_SUCCESS
                || cublasSsyrk(I.cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, nv, no, &one, Gov, nv, &zero, Mv, n) != CUBLAS_STATUS_SUCCESS)
                return -1;
            k_add_unit<<<(n + b - 1) / b, b, 0, stream>>>(M, n);
            if (cudaGetLastError() != cudaSuccess) return -1;
            gram_done = true;
            mark("orth C^T S C from the angles");
        } else if (I.l_pending) {   // L holds S
            if (!I.gramWithS(n, n, L, C, Tb, M)) return -1;
            gram_done = true;
            mark("orth C^T S C");
        }
    }
#endif
    if (!gram_done) {
        if (pb::trmm(I.cublas, n, &one, L, C, Tb) != CUBLAS_STATUS_SUCCESS) return -1;
        mark("orth trmm L^T C");
        if (pb::syrk(I.cublas, n, &one, Tb, &zero, M) != CUBLAS_STATUS_SUCCESS) return -1;
        k_pseudo_gram_diag<R><<<n, b, b * sizeof(double), stream>>>(Tb, n, M);
        if (cudaGetLastError() != cudaSuccess) return -1;
        mark("orth syrk + FP64 diagonal");
    }
    int lw = 0;
    if (pb::potrfSize(I.cusolver, n, M, &lw) != CUSOLVER_STATUS_SUCCESS) return -1;
    try { work.ensure(std::max(1, lw)); I.dInfo.ensure(1); } catch (...) { return -1; }
    if (pb::potrf(I.cusolver, n, M, work.ptr, lw, I.dInfo.ptr) != CUSOLVER_STATUS_SUCCESS) return -1;
    int info = 0;
    I.dInfo.download(&info, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess || info != 0) return -1;
    mark("orth potrf");
    if (pb::trsm(I.cublas, n, &one, M, C) != CUBLAS_STATUS_SUCCESS) return -1;
    mark("orth trsm C R^-1");
    return 1;
}

static inline dim3 grid_for_square(int n) { return dim3((n + 15) / 16, (n + 15) / 16); }

bool XtbGpuContext::Impl::densitySyrk(int n, int ncol)
{
    try { dCs.ensure(n * ncol); } catch (...) { return false; }
    const dim3 block(16, 16);
    const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
    k_scale_cols_sqrt<<<grid, block, 0, stream>>>(dCs.ptr, dC.ptr, dOcc.ptr, n, ncol);
    if (cudaGetLastError() != cudaSuccess) return false;
#ifdef USE_SYCL
    if (densityFP32()) {
        const size_t nc = static_cast<size_t>(n) * ncol, nn = static_cast<size_t>(n) * n;
        const int b = 256;
        const float onef = 1.0f, zerof = 0.0f;
        PRODUCT_SCOPE(P_DENSITY);
        try { dDbCf.ensure(static_cast<int>(nc)); dDbTf.ensure(static_cast<int>(nn)); } catch (...) { return false; }
        k_d2f<<<static_cast<int>((nc + b - 1) / b), b, 0, stream>>>(dCs.ptr, dDbCf.ptr, nc);
        if (cublasSsyrk(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, ncol, &onef, dDbCf.ptr, n, &zerof, dDbTf.ptr, n)
            != CUBLAS_STATUS_SUCCESS)
            return false;
        k_f2d<<<static_cast<int>((nn + b - 1) / b), b, 0, stream>>>(dDbTf.ptr, dP.ptr, nn);
        k_mirror_lower<<<grid_for_square(n), dim3(16, 16), 0, stream>>>(dP.ptr, n);
        return cudaGetLastError() == cudaSuccess;
    }
#endif
    const double one = 1.0, zero = 0.0;
    if (cublasDsyrk(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, ncol, &one, dCs.ptr, n, &zero, dP.ptr, n)
        != CUBLAS_STATUS_SUCCESS)
        return false;
    k_mirror_lower<<<grid_for_square(n), dim3(16, 16), 0, stream>>>(dP.ptr, n);
    return cudaGetLastError() == cudaSuccess;
}

// 2 * (lower triangle of A) into B, column-major n x n (the upper triangle of B is left alone).
__global__ void k_twice_lower(const double* __restrict__ A, double* __restrict__ B, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y * blockDim.y + threadIdx.y;
    if (i < n && j < n && i >= j) {
        const size_t e = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        B[e] = 2.0 * A[e];
    }
}

/**
 * Closed-shell density from the virtual complement (Claude Generated, Nov 2026, WP-PERIODIC-XTB E1).
 * For an S-orthonormal set C = [C_o C_v] (C^T S C = I) C C^T = S^-1, so with every occupied orbital doubly occupied
 *     P = 2 C_o C_o^T = 2 (S^-1 - C_v C_v^T).
 * The dsyrk then runs over the nv = n - ncol virtual columns: n^2 nv flops instead of the 2 n^2 ncol of the GEMM
 * (water GFN2: ncol = 2 n / 3, a factor 4). S^-1 = L^-T L^-1 (cusolver dpotri on the resident Cholesky factor) is
 * built once per factor. The two forms differ only by the rounding of C^T S C = I (measured in the WP doc).
 * Returns false (P untouched or about to be rebuilt by the caller) on any device failure.
 */
bool XtbGpuContext::Impl::densityComplement(int n, int ncol)
{
    const size_t nn = static_cast<size_t>(n) * n;
    const int nv = n - ncol;
    if (nv <= 0) return false;
    try {
        dSinv.ensure(static_cast<int>(nn));
        dInfo.ensure(1);
    } catch (...) { return false; }
    if (!ensureFactor(n)) return false;
    if (sinv_gen != l_generation) {
        int lw = 0;
        if (cudaMemcpyAsync(dSinv.ptr, dL.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
            || cusolverDnDpotri_bufferSize(cusolver, CUBLAS_FILL_MODE_LOWER, n, dSinv.ptr, n, &lw)
                != CUSOLVER_STATUS_SUCCESS)
            return false;
        try { dSinvWork.ensure(std::max(1, lw)); } catch (...) { return false; }
        if (cusolverDnDpotri(cusolver, CUBLAS_FILL_MODE_LOWER, n, dSinv.ptr, n, dSinvWork.ptr, lw, dInfo.ptr)
            != CUSOLVER_STATUS_SUCCESS)
            return false;
        int info = 1;
        if (cudaMemcpyAsync(&info, dInfo.ptr, sizeof(int), cudaMemcpyDeviceToHost, stream) != cudaSuccess
            || cudaStreamSynchronize(stream) != cudaSuccess || info != 0)
            return false;
        dSinvWork.free();
        sinv_gen = l_generation;
        profMark("SCF step: S^-1 by dpotri (once per geometry)");
    }
    const dim3 blk(16, 16);
    k_twice_lower<<<grid_for_square(n), blk, 0, stream>>>(dSinv.ptr, dP.ptr, n);
    if (cudaGetLastError() != cudaSuccess) return false;
    const double mtwo = -2.0, one = 1.0;
    const double* Cv = dC.ptr + static_cast<size_t>(ncol) * n;
    if (cublasDsyrk(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, nv, &mtwo, Cv, n, &one, dP.ptr, n)
        != CUBLAS_STATUS_SUCCESS)
        return false;
    k_mirror_lower<<<grid_for_square(n), blk, 0, stream>>>(dP.ptr, n);
    if (cudaGetLastError() != cudaSuccess) return false;
    ++dens_compl_taken;
    {   // CURCUMA_PBC_DENSITY_CHECK=1: max |P_complement - P_direct| and the change of Tr(P S) (diagnostic only)
        static const bool chk = [] { const char* e = std::getenv("CURCUMA_PBC_DENSITY_CHECK"); return e && *e && *e != '0'; }();
        if (chk) {
            CudaBuffer<double> Pd;
            try { Pd.ensure(static_cast<int>(nn)); } catch (...) { return true; }
            const double two = 2.0, zero = 0.0;
            cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol, &two, dC.ptr, n, dC.ptr, n, &zero, Pd.ptr, n);
            std::vector<double> a(nn), b(nn), sm(nn);
            dP.download(a.data(), static_cast<int>(nn), stream);
            Pd.download(b.data(), static_cast<int>(nn), stream);
            dS.download(sm.data(), static_cast<int>(nn), stream);
            cudaStreamSynchronize(stream);
            double dmax = 0.0, tr_a = 0.0, tr_b = 0.0;
            for (size_t e = 0; e < nn; ++e) {
                dmax = std::max(dmax, std::fabs(a[e] - b[e]));
                tr_a += a[e] * sm[e]; tr_b += b[e] * sm[e];
            }
            fprintf(stderr, "PBC_DENSITY_CHECK n %d ncol %d max|dP| %.3e Tr(PS) compl %.15f direct %.15f\n", n, ncol,
                    dmax, tr_a, tr_b);
        }
    }
    return true;
}

int XtbGpuContext::Impl::probeCholeskyFactor(int n)
{
    // v, w = L^T v, w = L w, u = S v; |w - u|_2 against |u|_2. dS is the full symmetric overlap (dense storage).
    try { dLProbeV.ensure(n); dLProbeW.ensure(n); dLProbeU.ensure(n); } catch (...) { return -1; }
    k_lprobe_vec<<<(n + 255) / 256, 256, 0, stream>>>(n, dLProbeV.ptr);
    if (cudaGetLastError() != cudaSuccess) return -1;
    const double one = 1.0, zero = 0.0;
    if (cudaMemcpyAsync(dLProbeW.ptr, dLProbeV.ptr, sizeof(double) * n, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return -1;
    if (cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, dL.ptr, n, dLProbeW.ptr, 1)
            != CUBLAS_STATUS_SUCCESS
        || cublasDtrmv(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, dL.ptr, n, dLProbeW.ptr, 1)
            != CUBLAS_STATUS_SUCCESS
        || cublasDgemv(cublas, CUBLAS_OP_N, n, n, &one, dS.ptr, n, dLProbeV.ptr, 1, &zero, dLProbeU.ptr, 1)
            != CUBLAS_STATUS_SUCCESS)
        return -1;
    const double mone = -1.0;
    double un = 0.0, rn = 0.0;
    if (cublasDnrm2(cublas, n, dLProbeU.ptr, 1, &un) != CUBLAS_STATUS_SUCCESS
        || cublasDaxpy(cublas, n, &mone, dLProbeU.ptr, 1, dLProbeW.ptr, 1) != CUBLAS_STATUS_SUCCESS
        || cublasDnrm2(cublas, n, dLProbeW.ptr, 1, &rn) != CUBLAS_STATUS_SUCCESS)
        return -1;
    if (cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    return (std::isfinite(rn) && std::isfinite(un) && rn <= 1e-10 * un) ? 1 : 0;
}

// L = chol(S) after the integrals (moved out of computeIntegrals, Dec 2026).
int XtbGpuContext::Impl::factorOverlap(int nao)
{
    Impl& I = *this;
    const size_t nn = static_cast<size_t>(nao) * nao;
    // L = chol(S): factor the lower triangle in place (matches the CPU Eigen matrixL()
    // convention; the trsm path reads fill=LOWER only). Dense storage copies S -> L first.
    if (!I.sparse) {
        if (cudaMemcpyAsync(I.dL.ptr, I.dS.ptr, sizeof(double) * nn,
                            cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
            return -1;
    }
    const int dist_chol = I.distCholesky(nao);
    if (dist_chol < 0) return -1;
    int info = 1;
    if (dist_chol == 1) {
        info = 0;
        I.profMark("integrals: Cholesky of S (multi-GPU)");
    } else {
        // Claude Generated (Oct 2026, parity item 1): every new factor is probed (dense storage; the sparse S has no
        // dense copy to probe against) and recomputed up to twice when the probe fails; then the call fails and the
        // caller falls back to the host. CURCUMA_GPU_FAIL_LPROBE=k corrupts the first k factors (fault injection).
        if (I.lprobe_fail_left == -2) {
            const char* e = std::getenv("CURCUMA_GPU_FAIL_LPROBE");
            I.lprobe_fail_left = (e && *e) ? std::atoi(e) : 0;
        }
        for (int attempt = 0; attempt < 3; ++attempt) {
            if (attempt > 0 && !I.sparse
                && cudaMemcpyAsync(I.dL.ptr, I.dS.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
                return -1;
            if (cusolverDnDpotrf(I.cusolver, CUBLAS_FILL_MODE_LOWER, nao,
                                 I.dL.ptr, nao, I.dPotrfWork.ptr,
                                 I.potrf_lwork, I.dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
                return -1;
            if (cudaMemcpyAsync(&info, I.dInfo.ptr, sizeof(int),
                                cudaMemcpyDeviceToHost, stream) != cudaSuccess)
                return -1;
            if (cudaStreamSynchronize(stream) != cudaSuccess) return -1;
            if (info != 0 || I.sparse) break;               // not positive definite is the caller's business
            if (I.lprobe_fail_left > 0) {
                --I.lprobe_fail_left;
                k_lprobe_corrupt<<<1, 1, 0, stream>>>(I.dL.ptr);
            }
            const int pr = I.probeCholeskyFactor(nao);
            if (pr < 0) return -1;
            if (pr == 1) break;
            ++I.lprobe_recomputes;
            std::fprintf(stderr, "[WARN] CUDA xTB: Cholesky factor of S failed its probe (|L L^T v - S v| > 1e-10 |S v|), %s\n",
                         attempt < 2 ? "recomputing" : "giving up (host fallback)");
            if (attempt == 2) return -1;
        }
        I.profMark("integrals: Cholesky of S");
    }
    ++I.l_generation;
    return info == 0 ? 1 : 0;
}

/// The Cholesky factor if it was left out for this geometry (l_pending, SYCL only).
bool XtbGpuContext::Impl::ensureFactor(int n)
{
#ifdef USE_SYCL
    if (!l_pending) return true;
    if (l_dropped) {   // S from the pair list
        const size_t nn = static_cast<size_t>(n) * n;
        static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
        if (trace) fprintf(stderr, "PSTRACE Cholesky factor built again\n");
        dCw.free(); dDbCwf.free(); dDbCf.free(); dDbTf.free();
        try { dL.ensure(nn); } catch (...) { last_error = "no device memory for the Cholesky factor"; return false; }
        if (cudaMemsetAsync(dL.ptr, 0, sizeof(double) * nn, stream) != cudaSuccess) return false;
        k_sp_scatter<<<(sp_nnz + 255) / 256, 256, 0, stream>>>(dSpS.ptr, dSpRow.ptr, dSpCol.ptr, n, sp_nnz, dL.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        l_dropped = false;
    }
    l_pending = false;
    if (factorOverlap(n) == 1) return true;
    last_error = "Cholesky factorisation of the overlap matrix failed";
    return false;
#else
    (void)n;
    return true;
#endif
}

#if XTB_CARD_STEPS
// M_kk = sum_i C_ik T_ik in FP64 (n columns of length len, M with leading dimension ld). Claude Generated (Dec 2026).
__global__ void k_gram_diag2(const float* __restrict__ C, const float* __restrict__ T, float* __restrict__ M, int nc, int len, int ld)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= nc) return;
    const size_t off = static_cast<size_t>(k) * len;
    double a = 0.0;
    for (int i = 0; i < len; ++i) a += static_cast<double>(C[off + i]) * T[off + i];
    M[k + static_cast<size_t>(k) * ld] = static_cast<float>(a);
}

// Columns of A in spatial order, PT_ROWS rows of the block each (Claude Generated, Dec 2026).
__global__ void k_pattern_pack(const float* __restrict__ A, const int* __restrict__ perm, const int* __restrict__ col, const int* __restrict__ row,
                               float* __restrict__ P, int n, int nr, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const size_t c = e / nr;
    const int i = row[c] + static_cast<int>(e % nr);
    if (i < n) P[e] = A[perm[i] + static_cast<size_t>(perm[col[c]]) * n];
}

// Stored entries of A; rows of X in spatial order (back = 0) or from it (back = 1). Claude Generated (Dec 2026).
__global__ void k_pattern_values(const float* __restrict__ A, const int* __restrict__ row, const int* __restrict__ col, float* __restrict__ V, int n, int nnz)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e < nnz) V[e] = A[row[e] + static_cast<size_t>(col[e]) * n];
}

// Packed blocks of patternTimes from the stored entries (P cleared before). Claude Generated (Dec 2026).
__global__ void k_pattern_scatter(const float* __restrict__ V, const int* __restrict__ row, const int* __restrict__ col, const int* __restrict__ pos,
                                  const int* __restrict__ lut, float* __restrict__ P, int n, int nr, int nnz)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    const int r = pos[row[e]], k = r / nr;
    P[(r - k * nr) + static_cast<size_t>(lut[static_cast<size_t>(k) * n + pos[col[e]]]) * nr] = V[e];
}

__global__ void k_pattern_rows(const float* __restrict__ X, const int* __restrict__ perm, float* __restrict__ Y, int back, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const size_t i = e % n, o = e - i;
    if (back) Y[o + perm[i]] = X[e];
    else Y[e] = X[o + perm[i]];
}

/**
 * T = A C (n x nc, FP32) for A = F or S, which vanish outside the screened pair pattern (Claude Generated, Dec 2026).
 * The functions are taken in spatial order (buildPatternBlocks); each block of PT_ROWS rows is multiplied with the spans of columns it
 * couples to only, half of the work at 7000 atoms. C is handled in pieces of columns, so that the scratch stays below 1 GB.
 * Small systems, dense patterns, no memory for the scratch: the full product. CURCUMA_GPU_PATTERN_PRODUCTS=0 always, =1 at any size.
 */
bool XtbGpuContext::Impl::patternTimes(int n, int nc, const float* A, const float* C, float* T)
{
    const float one = 1.0f, zero = 0.0f;
    bool use = patternWanted(n, nc, pt_packed, 0.8);
    CudaBuffer<float> P, X, Y;
    const int m = std::min(nc, PT_PIECE);
    if (use) {
        try {
            P.ensure(static_cast<size_t>(pt_packed) * PT_ROWS);
            X.ensure(static_cast<size_t>(n) * m);
            Y.ensure(static_cast<size_t>(n) * m);
        } catch (...) { use = false; }
    }
    if (!use) return cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, nc, n, &one, A, n, C, n, &zero, T, n) == CUBLAS_STATUS_SUCCESS;
    const int b = 256;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const size_t np = static_cast<size_t>(pt_packed) * PT_ROWS;
    k_pattern_pack<<<blocks(np), b, 0, stream>>>(A, dPtPerm.ptr, dPtCol.ptr, dPtRow.ptr, P.ptr, n, PT_ROWS, np);
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE pattern products used, %d columns\n", nc);
    const bool ok = patternProduct(cublas, stream, n, nc, P.ptr, dPtPerm.ptr, X.ptr, Y.ptr, C, T);
    return cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess && ok;   // the scratch is released here
}

// Entries of the blocks k0 .. k1 - 1 as a list along up (part = 0), or P from such a list (part = 1). Claude Generated (Dec 2026).
__global__ void k_pattern_part(const float* __restrict__ T, const int* __restrict__ up, const int* __restrict__ row, const int* __restrict__ col,
                               const int* __restrict__ perm, const int* __restrict__ pos, const int* __restrict__ low, float* __restrict__ V,
                               double* __restrict__ Psp, int part, int k0, int k1, int n, int nr, int nup)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= nup) return;
    const int e = up[t], p = pos[row[e]], q = pos[col[e]], a = p < q ? p : q, z = p < q ? q : p, k = a / nr;
    if (k < k0 || k >= k1) return;
    if (part) { Psp[e] = V[t]; Psp[perm[e]] = V[t]; }
    else V[t] = T[(a - k * nr) + static_cast<size_t>(low[static_cast<size_t>(k) * n + z]) * nr];
}

// Stored entries from the packed blocks of patternOuter; up: one entry of each symmetric pair (Claude Generated, Dec 2026).
__global__ void k_pattern_gather(const float* __restrict__ T, const int* __restrict__ up, const int* __restrict__ row, const int* __restrict__ col,
                                 const int* __restrict__ perm, const int* __restrict__ pos, const int* __restrict__ low, double* __restrict__ Psp,
                                 int add, int n, int nr, int nup, int kend)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= nup) return;
    const int e = up[t], p = pos[row[e]], q = pos[col[e]], a = p < q ? p : q, z = p < q ? q : p, k = a / nr;
    if (k >= kend) return;
    const double v = (add ? Psp[e] : 0.0) + T[(a - k * nr) + static_cast<size_t>(low[static_cast<size_t>(k) * n + z]) * nr];
    Psp[e] = v;
    Psp[perm[e]] = v;
}

/// The products of patternTimes on one card: P packed blocks, X and Y n x PT_PIECE scratch (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::patternProduct(cublasHandle_t lib, cudaStream_t queue, int n, int nc, const float* P, const int* perm, float* X, float* Y,
                                         const float* C, float* T) const
{
    const int b = 256, m = std::min(nc, PT_PIECE);
    const float one = 1.0f, zero = 0.0f;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    bool ok = true;
    for (int j = 0; j < nc && ok; j += m) {
        const int w = std::min(m, nc - j);
        const size_t len = static_cast<size_t>(n) * w, off = static_cast<size_t>(n) * j;
        k_pattern_rows<<<blocks(len), b, 0, queue>>>(C + off, perm, X, 0, n, len);
        int last = -1;
        for (const PtSpan& s : pt_span) {
            ok = ok && cublasSgemm(lib, CUBLAS_OP_N, CUBLAS_OP_N, std::min(PT_ROWS, n - s.row), w, s.count, &one,
                                   P + static_cast<size_t>(s.packed) * PT_ROWS, PT_ROWS, X + s.first, n,
                                   s.row == last ? &one : &zero, Y + s.row, n) == CUBLAS_STATUS_SUCCESS;
            last = s.row;
        }
        k_pattern_rows<<<blocks(len), b, 0, queue>>>(Y, perm, T + off, 1, n, len);
    }
    return ok;
}

void XtbGpuContext::Impl::releaseSecond()
{
    if (second.device < 0) return;
    cudaSetDevice(second.device);
    if (second.stream) cudaStreamSynchronize(second.stream);
    SecondCard& h = second;
    for (CudaBuffer<float>* b : { &h.C, &h.T, &h.G, &h.P, &h.X, &h.Y, &h.F, &h.t }) b->free();
    for (CudaBuffer<int>* b : { &h.perm, &h.pos, &h.lut, &h.row, &h.col, &h.low, &h.up }) b->free();
    h.g.free(); h.max.free();
    if (std::getenv("CURCUMA_PSEUDO_TRACE")) fprintf(stderr, "PSTRACE second card: %d products\n", h.used);
    if (h.cublas) { cublasDestroy(h.cublas); h.cublas = nullptr; }
    if (h.stream) { cudaStreamDestroy(h.stream); h.stream = nullptr; }
    h.device = -1; h.pattern = h.valid = -1; h.of = nullptr;
    cudaSetDevice(device);
}

/// Second card wanted and set up for this pattern? A failure switches it off for the rest of the run (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::twoReady(int n, int no)
{
#ifndef USE_SYCL   // the second card needs copies between the SYCL queues
    (void)n; (void)no; return false;
#endif
    static const int wanted = [] { const char* e = std::getenv("CURCUMA_GPU_TWO_CARDS"); return e && *e ? std::atoi(e) : 0; }();
    if (!wanted || second_failed || !patternWanted(n, no, pt_packed, 0.8)) return false;
    SecondCard& h = second;
    if (h.device >= 0 && h.pattern == pattern_generation) return true;
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count < 2) { secondOff("only one visible"); return false; }
    bool ok = true;
    try {
        if (h.device < 0) {
            h.device = device == 0 ? 1 : 0;
            cudaSetDevice(h.device);
            ok = cudaStreamCreate(&h.stream) == cudaSuccess && cublasCreate(&h.cublas) == CUBLAS_STATUS_SUCCESS
                && cublasSetStream(h.cublas, h.stream) == CUBLAS_STATUS_SUCCESS;
        }
        cudaSetDevice(h.device);
        if (ok) {
            const size_t nv = n - no, nc = static_cast<size_t>(n) * std::max(n - no, no);
            h.C.ensure(static_cast<size_t>(n) * n); h.T.ensure(nc); h.G.ensure(nv * no); h.t.ensure(no); h.g.ensure(n); h.max.ensure(1);
            h.P.ensure(static_cast<size_t>(pt_packed) * PT_ROWS);
            h.X.ensure(static_cast<size_t>(n) * PT_PIECE); h.Y.ensure(static_cast<size_t>(n) * PT_PIECE);
            h.F.ensure(sp_nnz);
            h.perm.upload(h_pt_perm.data(), n, h.stream);
            h.pos.upload(h_pt_pos.data(), n, h.stream);
            h.low.upload(h_pt_low.data(), static_cast<int>(h_pt_low.size()), h.stream);
            h.up.ensure(sp_nup);
            ok = syclrtPeerCopy(h.up.ptr, h.stream, dSpUp.ptr, stream, sizeof(int) * sp_nup, false) == cudaSuccess;
            h.lut.upload(h_pt_lut.data(), static_cast<int>(h_pt_lut.size()), h.stream);
            h.row.upload(h_sp_row.data(), sp_nnz, h.stream);
            h.col.upload(h_sp_col.data(), sp_nnz, h.stream);
        }
        cudaSetDevice(device);
        if (ok) dSecF.ensure(sp_nnz);
    } catch (...) { ok = false; }
    cudaSetDevice(device);
    if (!ok) { secondOff("no memory or no stream there"); return false; }
    h.pattern = pattern_generation;
    h.valid = -1;
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE second card: device %d ready\n", h.device);
    return true;
}

/// Second card: T = F C, g_i = C_i T_i and G_ov = C_v^T T for the occupied columns h0 .. no - 1, T and g_i
/// also for the virtual ones v0 .. n - 1 (g after those of the occupied ones); nothing is waited for (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::twoStart(int n, int no, int h0, int v0, const float* F, const float* C)
{
    SecondCard& h = second;
    const int b = 256, nc = no - h0, nv = n - no;
    const size_t np = static_cast<size_t>(pt_packed) * PT_ROWS, off = static_cast<size_t>(h0) * n;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const float one = 1.0f, zero = 0.0f;
    if (h.valid + 1 != solve_count || h.of != C)
        if (syclrtPeerCopy(h.C.ptr, h.stream, C, stream, sizeof(float) * static_cast<size_t>(n) * n, true) != cudaSuccess) return false;
    h.valid = -1;
    ++h.used;
    k_pattern_values<<<blocks(sp_nnz), b, 0, stream>>>(F, dSpRow.ptr, dSpCol.ptr, dSecF.ptr, n, sp_nnz);
    if (syclrtPeerCopy(h.F.ptr, h.stream, dSecF.ptr, stream, sizeof(float) * sp_nnz, false) != cudaSuccess
        || cudaMemsetAsync(h.P.ptr, 0, sizeof(float) * np, h.stream) != cudaSuccess) return false;
    k_pattern_scatter<<<blocks(sp_nnz), b, 0, h.stream>>>(h.F.ptr, h.row.ptr, h.col.ptr, h.pos.ptr, h.lut.ptr, h.P.ptr, n, PT_ROWS, sp_nnz);
    if (!patternProduct(h.cublas, h.stream, n, nc, h.P.ptr, h.perm.ptr, h.X.ptr, h.Y.ptr, h.C.ptr + off, h.T.ptr)) return false;
    k_pseudo_coldot<float><<<nc, b, b * sizeof(double), h.stream>>>(h.C.ptr + off, h.T.ptr, n, h.g.ptr);
    if (v0 < n) {
        const float* Cv = h.C.ptr + static_cast<size_t>(v0) * n;
        float* Tv = h.T.ptr + static_cast<size_t>(nc) * n;
        if (!patternProduct(h.cublas, h.stream, n, n - v0, h.P.ptr, h.perm.ptr, h.X.ptr, h.Y.ptr, Cv, Tv)) return false;
        k_pseudo_coldot<float><<<n - v0, b, b * sizeof(double), h.stream>>>(Cv, Tv, n, h.g.ptr + nc);
    }
    return cublasSgemm(h.cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, nc, n, &one, h.C.ptr + static_cast<size_t>(no) * n, n, h.T.ptr, n, &zero, h.G.ptr, nv)
            == CUBLAS_STATUS_SUCCESS && cudaGetLastError() == cudaSuccess;
}

/// FP32 density Psp = 2 C C^T on both cards: the blocks of rows up to half of the work here, the others there, from the orbitals both hold after a
/// rotation step. 1 = done, 0 = not possible, -1 = failed (Claude Generated, Dec 2026).
int XtbGpuContext::Impl::twoDensity(int n, int no, double* Psp)
{
    SecondCard& h = second;
    if (h.device < 0 || h.valid != solve_count || h.of != dCprev32.ptr || h.pattern != pattern_generation || no != loop_nocc_pairs
        || !pseudoOccupied(no) || !patternWanted(n, no, pt_low_packed, 0.42)) return 0;
    const int b = 256;
    size_t cut = 0;   // spans of this card
    for (int sum = 0; cut < pt_low.size() && (sum < pt_low_packed / 2 || pt_low[cut].row == pt_low[cut - 1].row); ++cut) sum += pt_low[cut].count;
    if (cut == 0 || cut == pt_low.size()) return 0;
    const int kcut = pt_low[cut].row / PT_ROWS, base = pt_low[cut].packed, kend = (n + PT_ROWS - 1) / PT_ROWS;
    const size_t nc = static_cast<size_t>(n) * no;
    const int gc = static_cast<int>((nc + b - 1) / b), gu = (sp_nup + b - 1) / b;
    const float two = 2.0f, zero = 0.0f;
    CudaBuffer<float> T;
    try {
        dDbCf.ensure(nc); dSecP.ensure(sp_nup);
        T.ensure(static_cast<size_t>(base) * PT_ROWS);
        if (h.F.n < sp_nup) return 0;
    } catch (...) { return 0; }
    // P there holds the blocks (it is larger than the lower part), F the list
    const auto product = [&](cublasHandle_t lib, const float* A, float* to, size_t from, size_t end) {
        for (size_t i = from; i < end; ++i) {
            const PtSpan& s = pt_low[i];
            if (cublasSgemm(lib, CUBLAS_OP_N, CUBLAS_OP_T, std::min(PT_ROWS, n - s.row), s.count, no, &two, A + s.row, n, A + s.first, n, &zero,
                            to + static_cast<size_t>(s.packed) * PT_ROWS, PT_ROWS) != CUBLAS_STATUS_SUCCESS) return false;
        }
        return true;
    };
    PRODUCT_SCOPE(P_DENSITY);
    k_pattern_rows<<<gc, b, 0, h.stream>>>(h.C.ptr, h.perm.ptr, h.T.ptr, 0, n, nc);
    if (!product(h.cublas, h.T.ptr, h.P.ptr, cut, pt_low.size())) return -1;
    k_pattern_part<<<gu, b, 0, h.stream>>>(h.P.ptr, h.up.ptr, h.row.ptr, h.col.ptr, nullptr, h.pos.ptr, h.low.ptr, h.F.ptr, nullptr, 0, kcut, kend, n, PT_ROWS, sp_nup);
    k_pattern_rows<<<gc, b, 0, stream>>>(dCprev32.ptr, dPtPerm.ptr, dDbCf.ptr, 0, n, nc);
    if (!product(cublas, dDbCf.ptr, T.ptr, 0, cut)) return -1;
    k_pattern_gather<<<gu, b, 0, stream>>>(T.ptr, dSpUp.ptr, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr, dPtPos.ptr, dPtLow.ptr, Psp, 0, n, PT_ROWS, sp_nup, kcut);
    if (syclrtPeerCopy(dSecP.ptr, stream, h.F.ptr, h.stream, sizeof(float) * sp_nup, true) != cudaSuccess) return -1;
    k_pattern_part<<<gu, b, 0, stream>>>(nullptr, dSpUp.ptr, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr, dPtPos.ptr, dPtLow.ptr, dSecP.ptr, Psp, 1, kcut, kend, n, PT_ROWS, sp_nup);
    ++h.used;
    return cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess ? 1 : -1;   // T is released here
}

/// Second card: the rotation of the first one (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::twoRotate(int n, int no, const float* theta)
{
    SecondCard& h = second;
    const int nv = n - no;
    const float one = 1.0f, mone = -1.0f;
    float* Cv = h.C.ptr + static_cast<size_t>(no) * n;
    PRODUCT_SCOPE(P_ROTATE);
    return syclrtPeerCopy(h.G.ptr, h.stream, theta, stream, sizeof(float) * static_cast<size_t>(nv) * no, false) == cudaSuccess
        && cudaMemcpyAsync(h.T.ptr, Cv, sizeof(float) * static_cast<size_t>(n) * nv, cudaMemcpyDeviceToDevice, h.stream) == cudaSuccess
        && cublasSgemm(h.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, nv, no, &mone, h.C.ptr, n, h.G.ptr, nv, &one, Cv, n) == CUBLAS_STATUS_SUCCESS
        && cublasSgemm(h.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, nv, &one, h.T.ptr, n, h.G.ptr, nv, &one, h.C.ptr, n) == CUBLAS_STATUS_SUCCESS;
}

/// Blocks of the pattern instead of the full product? packed: columns of all blocks, most: largest share of n x n that pays.
bool XtbGpuContext::Impl::patternWanted(int n, int nc, int packed, double most) const
{
    static const int wanted = [] { const char* e = std::getenv("CURCUMA_GPU_PATTERN_PRODUCTS"); return e && *e ? std::atoi(e) : -1; }();
    if (wanted == 0 || !sparse || pt_generation != pattern_generation || pt_span.empty() || dPtPerm.n < n) return false;
    return wanted > 0 || (n >= 8000 && nc >= 1024 && static_cast<double>(packed) * PT_ROWS < most * n * n);
}

/**
 * Psp = scale A B^T (add = false; A B^T symmetric) or Psp += scale (A B^T + B A^T) (add = true) on the stored entries of the screened
 * pattern, A, B n x ncol in FP32 (Claude Generated, Dec 2026). Blocks as in patternTimes, each pair of blocks once: a quarter of the full
 * product at 7000 atoms, half of the triangle. The rows of A and B are left in spatial order.
 * 1 = done, 0 = not used (A, B, Psp untouched), -1 = failed.
 */
int XtbGpuContext::Impl::patternOuter(int n, int ncol, float scale, float* A, float* B, bool add, double* Psp)
{
    if (!patternWanted(n, ncol, pt_low_packed, 0.42)) return 0;
    const int b = 256, m = std::min(ncol, PT_PIECE);
    const float one = 1.0f, zero = 0.0f;
    CudaBuffer<float> T, X;
    try {
        T.ensure(static_cast<size_t>(pt_low_packed) * PT_ROWS);
        X.ensure(static_cast<size_t>(n) * m);
    } catch (...) { return 0; }
    for (int side = 0; side < (A == B ? 1 : 2); ++side) {
        float* M = side ? B : A;
        for (int j = 0; j < ncol; j += m) {
            const size_t len = static_cast<size_t>(n) * std::min(m, ncol - j);
            float* at = M + static_cast<size_t>(n) * j;
            k_pattern_rows<<<static_cast<int>((len + b - 1) / b), b, 0, stream>>>(at, dPtPerm.ptr, X.ptr, 0, n, len);
            if (cudaMemcpyAsync(at, X.ptr, sizeof(float) * len, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return -1;
        }
    }
    bool ok = true;
    for (const PtSpan& s : pt_low) {
        const int w = std::min(PT_ROWS, n - s.row);
        float* at = T.ptr + static_cast<size_t>(s.packed) * PT_ROWS;
        ok = ok && cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, w, s.count, ncol, &scale, A + s.row, n, B + s.first, n, &zero, at, PT_ROWS) == CUBLAS_STATUS_SUCCESS
            && (!add || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, w, s.count, ncol, &scale, B + s.row, n, A + s.first, n, &one, at, PT_ROWS) == CUBLAS_STATUS_SUCCESS);
    }
    k_pattern_gather<<<(sp_nup + b - 1) / b, b, 0, stream>>>(T.ptr, dSpUp.ptr, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr, dPtPos.ptr, dPtLow.ptr, Psp,
                                                             add ? 1 : 0, n, PT_ROWS, sp_nup, INT_MAX);
    return ok && cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess ? 1 : -1;   // the scratch is released here
}

/// T = S C, upper triangle of M = C^T S C (nc x nc) in FP32, its diagonal summed in FP64; Sf = S (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::gramWithS(int n, int nc, const float* Sf, const float* C, float* T, float* M)
{
    const int nb = 1024, b = 256;
    const float one = 1.0f, zero = 0.0f;
    PRODUCT_SCOPE(P_OVERLAP);
    if (!patternTimes(n, nc, Sf, C, T)) return false;
    for (int j = 0; j < nc; j += nb) {
        const int w = std::min(nb, nc - j);
        const size_t off = static_cast<size_t>(j);
        if (cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, j + w, w, n, &one, C, n, T + off * n, n, &zero, M + off * nc, nc) != CUBLAS_STATUS_SUCCESS)
            return false;
    }
    k_gram_diag2<<<(nc + b - 1) / b, b, 0, stream>>>(C, T, M, nc, n, nc);
    return cudaGetLastError() == cudaSuccess;
}

// out[e] = A(row[e], col[e]) in FP64 (Claude Generated, Dec 2026).
template <class T>
__global__ void k_gather_entries(const T* __restrict__ A, const int* __restrict__ row, const int* __restrict__ col, double* __restrict__ out, int n, int m)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e < m) out[e] = static_cast<double>(A[row[e] + static_cast<size_t>(col[e]) * n]);
}

// out[e] = A[at[e]], 0 for at[e] < 0 (Claude Generated, Dec 2026).
__global__ void k_gather_list(const double* __restrict__ A, const int* __restrict__ at, double* __restrict__ out, int m)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e < m) out[e] = at[e] < 0 ? 0.0 : A[at[e]];
}

// A(row[e], col[e]) = v[e] (Claude Generated, Dec 2026).
__global__ void k_scatter_entries(const double* __restrict__ v, const int* __restrict__ row, const int* __restrict__ col, float* __restrict__ A, int n, int m)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e < m) A[row[e] + static_cast<size_t>(col[e]) * n] = static_cast<float>(v[e]);
}

// B(i, j) = A(idx[i], idx[j]) in FP32, m x m (Claude Generated, Dec 2026).
template <class T>
__global__ void k_submatrix(const T* __restrict__ A, const int* __restrict__ idx, float* __restrict__ B, int n, int m)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < static_cast<size_t>(m) * m) B[e] = static_cast<float>(A[idx[e % m] + static_cast<size_t>(idx[e / m]) * n]);
}

// A(row[i], col[j]) = B(i, j), m x m (Claude Generated, Dec 2026).
__global__ void k_place_block(const float* __restrict__ B, const int* __restrict__ row, const int* __restrict__ col, float* __restrict__ A, int n, int m)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < static_cast<size_t>(m) * m) A[row[e % m] + static_cast<size_t>(col[e / m]) * n] = B[e];
}

// loc[idx[i]] = i; F and S among the functions with loc >= 0 as m x m matrices (Claude Generated, Dec 2026).
__global__ void k_local_index(const int* __restrict__ idx, int* __restrict__ loc, int m)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < m) loc[idx[i]] = i;
}
__global__ void k_block_entries(const double* __restrict__ F, const double* __restrict__ S, const int* __restrict__ row, const int* __restrict__ col,
                                const int* __restrict__ loc, float* __restrict__ Fm, float* __restrict__ Sm, int nnz, int m)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    const int i = loc[row[e]], j = loc[col[e]];
    if (i < 0 || j < 0) return;
    Fm[i + static_cast<size_t>(j) * m] = static_cast<float>(F[e]);
    Sm[i + static_cast<size_t>(j) * m] = static_cast<float>(S[e]);
}

/// S = nullptr: F and S from the stored entries (split orbitals, no dense matrix).
/// Orbitals C (m x m, FP32) and energies e of F and S among the basis functions idx: S = L L^T, L^-1 F L^-T y = e y, C = L^-T y (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::blockOrbitals(int n, int m, const CudaBuffer<int>& idx, const float* S, CudaBuffer<float>& C, double* e)
{
    const size_t mm = static_cast<size_t>(m) * m;
    const int b = 256, g = static_cast<int>((mm + b - 1) / b);
    const float one = 1.0f;
    CudaBuffer<float> L, w;
    CudaBuffer<int> loc;
    std::vector<float> wh(m);
    int lw = 0, lw2 = 0, info = 1;
    const auto failed = [&] { dInfo.download(&info, 1, stream); return cudaStreamSynchronize(stream) != cudaSuccess || info != 0; };
    try {
        C.ensure(static_cast<int>(mm)); L.ensure(static_cast<int>(mm)); w.ensure(m); dInfo.ensure(1);
        if (S) {
            k_submatrix<double><<<g, b, 0, stream>>>(dC.ptr, idx.ptr, C.ptr, n, m);
            k_submatrix<float><<<g, b, 0, stream>>>(S, idx.ptr, L.ptr, n, m);
        } else {   // from the stored entries of F and S
            loc.ensure(n);
            if (cudaMemsetAsync(loc.ptr, 0xff, sizeof(int) * n, stream) != cudaSuccess || cudaMemsetAsync(C.ptr, 0, sizeof(float) * mm, stream) != cudaSuccess
                || cudaMemsetAsync(L.ptr, 0, sizeof(float) * mm, stream) != cudaSuccess) return false;
            k_local_index<<<(m + b - 1) / b, b, 0, stream>>>(idx.ptr, loc.ptr, m);
            k_block_entries<<<(sp_nnz + b - 1) / b, b, 0, stream>>>(dSpF.ptr, dSpS.ptr, dSpRow.ptr, dSpCol.ptr, loc.ptr, C.ptr, L.ptr, sp_nnz, m);
        }
        if (cudaGetLastError() != cudaSuccess || cusolverDnSpotrf_bufferSize(cusolver, CUBLAS_FILL_MODE_LOWER, m, L.ptr, m, &lw) != CUSOLVER_STATUS_SUCCESS
            || cusolverDnSsyevd_bufferSize(cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, m, C.ptr, m, w.ptr, &lw2) != CUSOLVER_STATUS_SUCCESS)
            return false;
        dPsWork.ensure(std::max(1, std::max(lw, lw2)));
        if (cusolverDnSpotrf(cusolver, CUBLAS_FILL_MODE_LOWER, m, L.ptr, m, dPsWork.ptr, lw, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS || failed()
            || cublasStrsm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, m, m, &one, L.ptr, m, C.ptr, m) != CUBLAS_STATUS_SUCCESS
            || cublasStrsm(cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, m, m, &one, L.ptr, m, C.ptr, m) != CUBLAS_STATUS_SUCCESS
            || cusolverDnSsyevd(cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, m, C.ptr, m, w.ptr, dPsWork.ptr, lw2, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS || failed()
            || cublasStrsm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, m, m, &one, L.ptr, m, C.ptr, m) != CUBLAS_STATUS_SUCCESS)
            return false;
        w.download(wh.data(), m, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    } catch (...) { return false; }
    std::copy(wh.begin(), wh.end(), e);
    return true;
}

#ifdef USE_SYCL
/**
 * Orbitals of the single molecules as start of the first SCF step (Claude Generated, Dec 2026). A large system is a set of molecules: atoms
 * closer than 1.3 (r_i + r_j) belong together. Each molecule is diagonalised in its block of F and S; all occupied orbitals come first, then
 * the empty ones. carryOrbitals makes them orthonormal and the rotation with coupled angles follows, with the same gates; a refusal leads to
 * the full solve. Only for neutral molecules with an even number of
 * electrons. Molecules above 400 basis functions are solved on the card, the others on the host; no molecule may have more than 60 % of all functions.
 */
bool XtbGpuContext::Impl::fragmentOrbitals(int n)
{
    const int nat = basis_nat, no = loop_nocc_pairs;
    if ((!fragWanted(n) && !split_on) || frag_failed || !curcuma::hostlapack::available() || loop_open || spin_channels || pot_pbc || dens_compl || nat < 2 || dN0at.n < nat || dAo2at.n < n
        || dXyz.n < 3 * nat || dZ.n < nat)
        return false;
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    const auto no_start = [&](const char* why) { frag_failed = true; if (trace) fprintf(stderr, "PSTRACE no start from molecules: %s\n", why); return false; };
    std::vector<double> xyz(3 * nat), n0(nat);
    std::vector<int> z(nat), ao2at(n);
    dXyz.download(xyz.data(), 3 * nat, stream); dN0at.download(n0.data(), nat, stream);
    dZ.download(z.data(), nat, stream); dAo2at.download(ao2at.data(), n, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    std::vector<int> root(nat);
    std::iota(root.begin(), root.end(), 0);
    const auto find = [&](int i) { while (root[i] != i) i = root[i] = root[root[i]]; return i; };
    std::vector<double> rad(nat);
    double rmax = 0.0;
    std::vector<std::vector<int>> bonds(nat);
    for (int i = 0; i < nat; ++i) { rad[i] = 1.3 * 0.75 * curcuma::xtb::covalent_rad_d3_au(z[i]); rmax = std::max(rmax, rad[i]); }
    std::vector<int> byx(nat);   // sorted by x
    std::iota(byx.begin(), byx.end(), 0);
    std::sort(byx.begin(), byx.end(), [&](int a, int b) { return xyz[3 * a] < xyz[3 * b]; });
    for (int p = 0; p < nat; ++p)
        for (int q = p + 1; q < nat; ++q) {
            const int i = byx[p], j = byx[q];
            const double dx = xyz[3 * j] - xyz[3 * i], dy = xyz[3 * j + 1] - xyz[3 * i + 1], dz = xyz[3 * j + 2] - xyz[3 * i + 2], rc = rad[i] + rad[j];
            if (dx > rad[i] + rmax) break;
            if (dx * dx + dy * dy + dz * dz < rc * rc) { root[find(i)] = find(j); bonds[i].push_back(j); bonds[j].push_back(i); }
        }
    std::vector<int> id(nat, -1);
    int nf = 0;
    for (int i = 0; i < nat; ++i) { const int k = find(i); if (id[k] < 0) id[k] = nf++; }
    {   // molecules that are too large for a start of their own are cut into pieces
        std::vector<int> size(nf, 0);
        for (int i = 0; i < n; ++i) ++size[id[find(ao2at[i])]];
        const int most = *std::max_element(size.begin(), size.end());
        if (most > 400 && piecesWanted()) {
            std::string why;
            if (pieceOrbitals(n, z, n0, ao2at, bonds, why)) return true;
            if (trace) fprintf(stderr, "PSTRACE no start from pieces: %s\n", why.c_str());
        }
    }
    if (nf < 2) return no_start("one molecule");
    std::vector<std::vector<int>> ao(nf);
    std::vector<double> el(nf, 0.0);
    for (int i = 0; i < nat; ++i) el[id[find(i)]] += n0[i];
    for (int i = 0; i < n; ++i) ao[id[find(ao2at[i])]].push_back(i);
    std::vector<int> occ(nf), off(nf + 1, 0);
    size_t total = 0;
    int occ_sum = 0;
    constexpr int kHost = 400;
    for (int k = 0; k < nf; ++k) {
        const int m = static_cast<int>(ao[k].size());
        occ[k] = static_cast<int>(std::lround(0.5 * el[k]));
        if (std::fabs(el[k] - 2.0 * occ[k]) > 1.0e-6) return no_start("odd number of electrons");
        if (m > 0.6 * n || occ[k] > m) return no_start("molecule too large");
        occ_sum += occ[k];
        off[k] = static_cast<int>(total);
        if (m <= kHost) total += static_cast<size_t>(m) * m;
        if (total > 60000000) return no_start("blocks too large");
    }
    off[nf] = static_cast<int>(total);
    if (occ_sum != no) return no_start("charged system");
    const int m_all = static_cast<int>(total), b = 256, groups = (m_all + b - 1) / b;
    std::vector<int> row(total), col(total);
    for (int k = 0; k < nf; ++k) {
        const int m = static_cast<int>(ao[k].size());
        if (m > kHost) continue;
        for (int j = 0, e = off[k]; j < m; ++j)
            for (int i = 0; i < m; ++i, ++e) { row[e] = ao[k][i]; col[e] = ao[k][j]; }
    }
    std::vector<double> fv(total), sv(total), w(n);
    std::vector<int> aof(nf + 1, 0);
    for (int k = 0; k < nf; ++k) aof[k + 1] = aof[k] + static_cast<int>(ao[k].size());
    struct Large { int k; CudaBuffer<int> idx, col; CudaBuffer<float> C; };
    std::vector<std::unique_ptr<Large>> large;
    CudaBuffer<int> dRow, dCol;
    CudaBuffer<double> dV;
    const size_t nn = static_cast<size_t>(n) * n;
    try {
        if (split_on) {   // the entries of the pattern, 0 where there is none
            std::vector<int> cp(n + 1), at(total);
            dSpColPtr.download(cp.data(), n + 1, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            for (size_t e = 0; e < total; ++e) {
                const auto lo = h_sp_row.begin() + cp[col[e]], hi = h_sp_row.begin() + cp[col[e] + 1], it = std::lower_bound(lo, hi, row[e]);
                at[e] = it != hi && *it == row[e] ? static_cast<int>(it - h_sp_row.begin()) : -1;
            }
            dRow.upload(at.data(), m_all, stream); dV.ensure(m_all);
            for (int s = 0; s < 2; ++s) {
                k_gather_list<<<groups, b, 0, stream>>>(s ? dSpS.ptr : dSpF.ptr, dRow.ptr, dV.ptr, m_all);
                dV.download(s ? sv.data() : fv.data(), m_all, stream);
                if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return false;
            }
        } else {
        dLf.ensure(static_cast<int>(nn));
        if (!overlapF(n, dLf.ptr)) return false;
        }
        if (m_all > 0 && !split_on) {
            dRow.upload(row.data(), m_all, stream); dCol.upload(col.data(), m_all, stream); dV.ensure(m_all);
            k_gather_entries<double><<<groups, b, 0, stream>>>(dC.ptr, dRow.ptr, dCol.ptr, dV.ptr, n, m_all);
            dV.download(fv.data(), m_all, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            k_gather_entries<float><<<groups, b, 0, stream>>>(dLf.ptr, dRow.ptr, dCol.ptr, dV.ptr, n, m_all);
            dV.download(sv.data(), m_all, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        }
        for (int k = 0; k < nf; ++k) {
            const int m = static_cast<int>(ao[k].size());
            if (m <= kHost) continue;
            large.push_back(std::make_unique<Large>());
            Large& l = *large.back();
            l.k = k;
            l.idx.upload(ao[k].data(), m, stream);
            if (!blockOrbitals(n, m, l.idx, split_on ? nullptr : dLf.ptr, l.C, &w[aof[k]])) return no_start("large molecule not solved");
        }
    } catch (...) { return no_start("no memory"); }
    // F c = e S c of one molecule: S = L L^T, L^-1 F L^-T y = e y, c = L^-T y; the orbitals replace fv
    std::atomic<bool> good { true };
    const auto molecule = [&](int k) {
        const int m = static_cast<int>(ao[k].size());
        double *Fm = &fv[off[k]], *Lm = &sv[off[k]];
        int info = 0;
        if (!curcuma::hostlapack::potrf(true, m, Lm, &info, 1) || info != 0) { good = false; return; }
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < j; ++i) Fm[i + j * m] = Fm[j + i * m];
        const auto forward = [&](double* x) {   // x <- L^-1 x
            for (int j = 0; j < m; ++j) {
                const double v = x[j] /= Lm[j + j * m];
                for (int i = j + 1; i < m; ++i) x[i] -= v * Lm[i + j * m];
            }
        };
        for (int j = 0; j < m; ++j) forward(Fm + j * m);
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < j; ++i) std::swap(Fm[i + j * m], Fm[j + i * m]);
        for (int j = 0; j < m; ++j) forward(Fm + j * m);
        if (!curcuma::hostlapack::syevd(m, Fm, &w[aof[k]], 1)) { good = false; return; }
        for (int c = 0; c < m; ++c) {
            double* x = Fm + c * m;
            for (int j = m - 1; j >= 0; --j) {
                double v = x[j];
                for (int i = j + 1; i < m; ++i) v -= Lm[i + j * m] * x[i];
                x[j] = v / Lm[j + j * m];
            }
        }
    };
    const int nth = std::max(1, syclrtHostThreads());
    std::atomic<int> next { 0 };
    std::vector<std::thread> pool;
    for (int t = 0; t < nth; ++t)
        pool.emplace_back([&] { for (int k; (k = next.fetch_add(1)) < nf;) if (ao[k].size() <= kHost) molecule(k); });
    for (auto& t : pool) t.join();
    if (!good) return no_start("diagonalisation failed");
    // places: occupied orbitals of all molecules by energy, then the empty ones
    std::vector<int> order(n), place(n);
    std::vector<char> full(n);
    std::iota(order.begin(), order.end(), 0);
    for (int k = 0; k < nf; ++k) for (int c = 0; c < aof[k + 1] - aof[k]; ++c) full[aof[k] + c] = c < occ[k];
    std::sort(order.begin(), order.end(), [&](int a, int c) { return full[a] != full[c] ? full[a] > full[c] : w[a] != w[c] ? w[a] < w[c] : a < c; });
    for (int i = 0; i < n; ++i) place[order[i]] = i;
    if (split_on) {
        std::vector<std::vector<float>> cl(nf);
        for (auto& l : large) {
            const size_t m = ao[l->k].size();
            cl[l->k].resize(m * m);
            l->C.download(cl[l->k].data(), static_cast<int>(m * m), stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            l->C.free();
        }
        return splitMolecules(ao, off, aof, place, fv, cl);
    }
    for (int k = 0; k < nf; ++k) {
        const int m = static_cast<int>(ao[k].size());
        if (m > kHost) continue;
        for (int c = 0, e = off[k]; c < m; ++c) for (int i = 0; i < m; ++i, ++e) col[e] = place[aof[k] + c];
    }
    try {
        dCarry.ensure(static_cast<int>(nn));
        if (cudaMemsetAsync(dCarry.ptr, 0, sizeof(float) * nn, stream) != cudaSuccess) return false;
        if (m_all > 0) {
            dCol.upload(col.data(), m_all, stream); dV.upload(fv.data(), m_all, stream);
            k_scatter_entries<<<groups, b, 0, stream>>>(dV.ptr, dRow.ptr, dCol.ptr, dCarry.ptr, n, m_all);
        }
        for (auto& l : large) {
            const int m = static_cast<int>(ao[l->k].size());
            l->col.upload(&place[aof[l->k]], m, stream);
            k_place_block<<<static_cast<int>((static_cast<size_t>(m) * m + b - 1) / b), b, 0, stream>>>(l->C.ptr, l->idx.ptr, l->col.ptr, dCarry.ptr, n, m);
        }
        if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return false;
    } catch (...) { return no_start("no memory"); }
    carry_n = n; carry_no = no;
    if (trace) fprintf(stderr, "PSTRACE start from %d molecules (%zu on the card), homo %.5f lumo %.5f\n", nf, large.size(), w[order[no - 1]], w[order[no]]);
    profMark("eig FP32: orbitals of the single molecules");
    return true;
}

/**
 * Rough orbitals of large molecules from overlapping pieces (xtb_pieces.h, Claude Generated, Dec 2026), for one card (dCarry) and for the
 * orbitals split over the cards. The rotation steps of the first SCF step remove the error of the cuts.
 */
bool XtbGpuContext::Impl::pieceOrbitals(int n, const std::vector<int>& z, const std::vector<double>& n0, const std::vector<int>& ao2at,
                                        const std::vector<std::vector<int>>& bonds, std::string& why)
{
    using namespace curcuma::xtb;
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    static const int target = [] { const char* e = std::getenv("CURCUMA_GPU_PIECE_SIZE"); return e && *e ? std::max(20, std::atoi(e)) : 150; }();
    const std::vector<Piece> pc = planPieces(z, n0, ao2at, bonds, loop_nocc_pairs, target, 400, why);
    if (pc.empty()) return false;
    const int np = static_cast<int>(pc.size());
    std::vector<size_t> off(np + 1, 0);
    size_t widest = 0;
    for (int k = 0; k < np; ++k) { widest = std::max(widest, pc[k].ao.size()); off[k + 1] = off[k] + pc[k].ao.size() * pc[k].ao.size(); }
    if (widest > 1500) { why = "a piece is too large, no bond to cut"; return false; }
    if (off[np] > 100000000) { why = "blocks too large"; return false; }
    const int total = static_cast<int>(off[np]), b = 256, groups = (total + b - 1) / b;
    std::vector<int> row(total), col(total);
    for (int k = 0; k < np; ++k) {
        size_t e = off[k];
        for (int j : pc[k].ao) for (int i : pc[k].ao) { row[e] = i; col[e++] = j; }
    }
    std::vector<double> fv(total), sv(total);
    CudaBuffer<int> dRow, dCol;
    CudaBuffer<double> dV;
    const size_t nn = static_cast<size_t>(n) * n;
    why = "no memory";
    try {
        dV.ensure(total);
        if (split_on) {
            std::vector<int> cp(n + 1), at(total);
            dSpColPtr.download(cp.data(), n + 1, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            for (int e = 0; e < total; ++e) {
                const auto lo = h_sp_row.begin() + cp[col[e]], hi = h_sp_row.begin() + cp[col[e] + 1], it = std::lower_bound(lo, hi, row[e]);
                at[e] = it != hi && *it == row[e] ? static_cast<int>(it - h_sp_row.begin()) : -1;
            }
            dRow.upload(at.data(), total, stream);
            for (int s = 0; s < 2; ++s) {
                k_gather_list<<<groups, b, 0, stream>>>(s ? dSpS.ptr : dSpF.ptr, dRow.ptr, dV.ptr, total);
                dV.download(s ? sv.data() : fv.data(), total, stream);
                if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return false;
            }
        } else {
            dLf.ensure(static_cast<int>(nn));
            if (!overlapF(n, dLf.ptr)) return false;
            dRow.upload(row.data(), total, stream); dCol.upload(col.data(), total, stream);
            k_gather_entries<double><<<groups, b, 0, stream>>>(dC.ptr, dRow.ptr, dCol.ptr, dV.ptr, n, total);
            dV.download(fv.data(), total, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            k_gather_entries<float><<<groups, b, 0, stream>>>(dLf.ptr, dRow.ptr, dCol.ptr, dV.ptr, n, total);
            dV.download(sv.data(), total, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        }
    } catch (...) { return false; }
    std::vector<std::vector<double>> c(np), e(np);
    std::vector<double> sep(np, 1.0);
    std::vector<int> todo(np);
    std::iota(todo.begin(), todo.end(), 0);
    std::sort(todo.begin(), todo.end(), [&](int a, int d) { return pc[a].ao.size() != pc[d].ao.size() ? pc[a].ao.size() > pc[d].ao.size() : a < d; });
    std::atomic<bool> good { true };
    std::atomic<int> next { 0 };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, syclrtHostThreads()); ++t)
        pool.emplace_back([&] { for (int i; good && (i = next.fetch_add(1)) < np;) {
            const int k = todo[i];
            if (!solvePiece(pc[k], &fv[off[k]], &sv[off[k]], c[k], e[k], sep[k])) good = false;
        } });
    for (auto& t : pool) t.join();
    if (!good) { why = "diagonalisation of a piece failed"; return false; }
    // places: all occupied orbitals by energy, then the empty ones
    struct Orb { char empty; double e; int k, i; };
    std::vector<Orb> all;
    all.reserve(n);
    for (int k = 0; k < np; ++k) for (int i = 0; i < static_cast<int>(e[k].size()); ++i) all.push_back({ static_cast<char>(i >= pc[k].nocc), e[k][i], k, i });
    if (static_cast<int>(all.size()) != n) { why = "number of orbitals"; return false; }
    std::sort(all.begin(), all.end(), [](const Orb& x, const Orb& y) {
        return x.empty != y.empty ? x.empty < y.empty : x.e != y.e ? x.e < y.e : x.k != y.k ? x.k < y.k : x.i < y.i; });
    std::vector<SplitMolecule> mol(np);
    for (int k = 0; k < np; ++k) { mol[k].ao = pc[k].ao; mol[k].place.resize(e[k].size()); mol[k].c = std::move(c[k]); }
    for (int i = 0; i < n; ++i) mol[all[i].k].place[all[i].i] = i;
    if (trace) fprintf(stderr, "PSTRACE start from %d pieces, largest region %zu functions, separation %.3f, homo %.5f lumo %.5f\n", np, widest,
                       *std::min_element(sep.begin(), sep.end()), all[loop_nocc_pairs - 1].e, all[loop_nocc_pairs].e);
    if (split_on) {
        if (split->setOrbitals(mol)) { profMark("orbitals of the pieces"); return true; }
        why = split->error();
        return false;
    }
    int len = 0;
    for (const auto& m : mol)
        for (size_t j = 0; j < m.place.size(); ++j) for (size_t i = 0; i < m.ao.size(); ++i, ++len) { row[len] = m.ao[i]; col[len] = m.place[j]; fv[len] = m.c[i + j * m.ao.size()]; }
    try {
        dCarry.ensure(static_cast<int>(nn));
        if (cudaMemsetAsync(dCarry.ptr, 0, sizeof(float) * nn, stream) != cudaSuccess) return false;
        dRow.upload(row.data(), len, stream); dCol.upload(col.data(), len, stream); dV.upload(fv.data(), len, stream);
        k_scatter_entries<<<(len + b - 1) / b, b, 0, stream>>>(dV.ptr, dRow.ptr, dCol.ptr, dCarry.ptr, n, len);
        if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return false;
    } catch (...) { return false; }
    carry_n = n; carry_no = loop_nocc_pairs;
    profMark("eig FP32: orbitals of the pieces");
    return true;
}

bool XtbGpuContext::Impl::splitMolecules(const std::vector<std::vector<int>>& ao, const std::vector<int>& off, const std::vector<int>& first,
                                         const std::vector<int>& place, const std::vector<double>& c, const std::vector<std::vector<float>>& large)
{
    std::vector<SplitMolecule> mol(ao.size());
    for (size_t k = 0; k < ao.size(); ++k) {
        const size_t m = ao[k].size();
        mol[k].ao = ao[k];
        mol[k].place.assign(place.begin() + first[k], place.begin() + first[k] + m);
        if (!large[k].empty()) mol[k].c.assign(large[k].begin(), large[k].end());
        else mol[k].c.assign(c.begin() + off[k], c.begin() + off[k] + m * m);
    }
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE start from %zu molecules (%zu on the card), split orbitals\n", ao.size(),
                       static_cast<size_t>(std::count_if(large.begin(), large.end(), [](const std::vector<float>& x) { return !x.empty(); })));
    if (split->setOrbitals(mol)) return true;
    last_error = "split orbitals: " + split->error();
    return false;
}

/// First SCF step of a geometry with orbitals split over the cards: pattern and overlap to the cards, no dense matrix kept (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::splitBegin(int n)
{
    if (!split) {
        const int want = splitCards();
        int count = 0;
        cudaGetDeviceCount(&count);
        for (int i = 0; i < want; ++i) {   // more cards wanted than there are: again on the same ones (tests)
            cudaStream_t s = nullptr;
            cudaSetDevice((device + i) % std::max(1, count));
            if (cudaStreamCreate(&s) != cudaSuccess) { cudaSetDevice(device); last_error = "split orbitals: no queue"; return false; }
            split_streams.push_back(s);
        }
        cudaSetDevice(device);
        split = std::make_unique<XtbSplitOrbitals>(split_streams);
    }
    dL.free(); dC.free(); dCw.free();
    l_pending = l_dropped = true;
    SplitPattern p;
    p.n = n; p.nnz = sp_nnz;
    p.pos = h_pt_pos.data(); p.row = h_sp_row.data(); p.col = h_sp_col.data();
    p.perm = dSpPerm.ptr; p.colptr = dSpColPtr.ptr;
    for (const PtSpan& s : pt_span) p.spans.push_back({ s.row, s.first, s.count });
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    if (!split->setPattern(p, loop_nocc_pairs)) { last_error = "split orbitals: " + split->error(); return false; }
    split->setOverlap(dSpS.ptr);
    profMark("split orbitals: pattern and overlap");
    return true;
}

/// Eigensolve and density of one SCF step with split orbitals (Claude Generated, Dec 2026).
bool XtbGpuContext::splitSolve(bool fp32)
{
    Impl& I = *m_impl;
    using R = XtbSplitOrbitals;
    const int n = I.resident_n;
    const double kT = I.loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (cudaStreamSynchronize(I.stream) != cudaSuccess) return false;
    R::Result rc = R::Rejected;
    bool molecules = false;
    if (I.split_first) {
        I.split_first = false;
        if (!I.split->haveOrbitals()) {
            I.frag_failed = false;
            if (!I.fragmentOrbitals(n)) {
                if (I.last_error.empty()) I.last_error = "split orbitals: no start from single molecules or pieces (charged, an odd number of electrons, or a large molecule without a bond to cut)";
                return false;
            }
            molecules = true;
        }
        rc = I.split->firstStep(I.dSpF.ptr, molecules, kT);
    } else {
        if (!fp32) rc = I.split->stepFP64(I.dSpF.ptr, kT, !I.pseudo_occ64);
        if (rc == R::Done && !I.storePotentials(n)) { I.last_error = "split orbitals: potentials not kept"; return false; }
        if (rc == R::Rejected) rc = I.split->stepFP32(I.dSpF.ptr, I.last_dq, kT);
        if (rc == R::Rejected) rc = I.split->firstStep(I.dSpF.ptr, false, kT);
    }
    if (rc != R::Done) {
        I.last_error = "split orbitals: " + (rc == R::Failed ? I.split->error() : std::string("the gap is too small or the orbitals change too much; this needs a full eigensolve on one card"));
        return false;
    }
    I.dEps.upload(I.split->quotients().data(), n, I.stream);
    I.pseudo_last_max_theta = I.split->maxAngle();
    I.c_exact_eigenvectors = false;
    I.c_cols_valid = 0;
    ++I.pseudo_taken;
    I.profMark(fp32 ? "split orbitals: FP32 step" : "split orbitals: FP64 step");
    return cudaStreamSynchronize(I.stream) == cudaSuccess;
}

/// W on the pattern from the split orbitals for the converged potentials (Claude Generated, Dec 2026).
bool XtbGpuContext::splitWeightedDensity(int n, bool multipole)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const int nat = multipole ? I.loop_nat : 0, m = n + 9 * nat;
    double dmax = 1.0;
    CudaBuffer<double> vao, vdp, vqp, H;
    if (I.split->haveFockTimesC() && I.dFcV.n >= m) {
        std::vector<double> a(m), v(m);
        I.dFcV.download(a.data(), m, stream); I.dVao.download(v.data(), n, stream);
        if (nat > 0) { I.dVdp.download(v.data() + n, 3 * nat, stream); I.dVqp.download(v.data() + n + 3 * nat, 6 * nat, stream); }
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        dmax = 0.0;
        for (int k = 0; k < m; ++k) { v[k] -= a[k]; dmax = std::max(dmax, std::fabs(v[k])); }
        if (dmax < 1.0e-2) {
            vao.upload(v.data(), n, stream);
            if (nat > 0) { vdp.upload(v.data() + n, 3 * nat, stream); vqp.upload(v.data() + n + 3 * nat, 6 * nat, stream); }
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        }
    }
    const bool change = dmax < 1.0e-2;
    const auto exchange = [&] { std::swap(I.dSpH0, H); std::swap(I.dVao, vao); if (nat > 0) { std::swap(I.dVdp, vdp); std::swap(I.dVqp, vqp); } };
    if (change) { H.ensure(I.sp_nnz); H.zero(I.sp_nnz, stream); exchange(); }   // the Fock kernel with H0 = 0 and the differences
    const bool built = buildFockIntoC(n, multipole);
    if (change) exchange();
    if (!built || cudaStreamSynchronize(stream) != cudaSuccess) return false;
    H.free();
    I.dSpW.ensure(I.sp_nnz);
    if (I.split->weightedDensity(I.dSpF.ptr, !change, I.dSpP.ptr, I.dSpW.ptr, !I.pseudo_occ64)) return true;
    I.last_error = "split orbitals: " + I.split->error();
    return false;
}

#else
// Claude Generated (Dec 2026): the start from the single molecules and the split orbitals are not ported to CUDA.
bool XtbGpuContext::Impl::fragmentOrbitals(int n)
{
    return false;
}
bool XtbGpuContext::Impl::pieceOrbitals(int n, const std::vector<int>& z, const std::vector<double>& n0, const std::vector<int>& ao2at,
                                        const std::vector<std::vector<int>>& bonds, std::string& why)
{
    return false;
}
bool XtbGpuContext::Impl::splitMolecules(const std::vector<std::vector<int>>& ao, const std::vector<int>& off, const std::vector<int>& first,
                                         const std::vector<int>& place, const std::vector<double>& c, const std::vector<std::vector<float>>& large)
{
    return false;
}
bool XtbGpuContext::Impl::splitBegin(int n)
{
    return false;
}
bool XtbGpuContext::splitSolve(bool fp32)
{
    return false;
}
bool XtbGpuContext::splitWeightedDensity(int n, bool multipole)
{
    return false;
}
#endif

bool XtbGpuContext::Impl::carryOrbitals(int n)
{
    if (!dCarry.ptr || carry_n != n || carry_no != loop_nocc_pairs || loop_open || dens_compl) return false;
    if (carry_age >= carry_max) return false;
    const size_t nn = static_cast<size_t>(n) * n;
    const int b = 256;
    const float one = 1.0f, zero = 0.0f;
    namespace pb = pseudo_blas;
    dCprev32 = std::move(dCarry);
    try { dLf.ensure(static_cast<int>(nn)); dPsT.ensure(static_cast<int>(nn)); dCf.ensure(static_cast<int>(nn)); dInfo.ensure(1); }
    catch (...) { return false; }
    // M = C^T S C = R^T R, C <- C R^-1; in this order the occupied orbitals mix among themselves only
    if (!factorOrOverlapF(n, dLf.ptr)) return false;
    int lw = 0, info = 1;
    if ((l_pending ? !gramWithS(n, n, dLf.ptr, dCprev32.ptr, dPsT.ptr, dCf.ptr)
                   : pb::trmm(cublas, n, &one, dLf.ptr, dCprev32.ptr, dPsT.ptr) != CUBLAS_STATUS_SUCCESS
                         || pb::syrk(cublas, n, &one, dPsT.ptr, &zero, dCf.ptr) != CUBLAS_STATUS_SUCCESS)
        || pb::potrfSize(cusolver, n, dCf.ptr, &lw) != CUSOLVER_STATUS_SUCCESS)
        return false;
    try { dPsWork.ensure(std::max(1, lw)); } catch (...) { return false; }
    if (pb::potrf(cusolver, n, dCf.ptr, dPsWork.ptr, lw, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS) return false;
    dInfo.download(&info, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess || info != 0) return false;
    if (pb::trsm(cublas, n, &one, dCf.ptr, dCprev32.ptr) != CUBLAS_STATUS_SUCCESS) return false;
    profMark("eig FP32: orbitals of the previous geometry");
    return true;
}
#endif

bool XtbGpuContext::Impl::pseudoDiagStep(int n)
{
    const int no = loop_nocc_pairs, nv = n - no;
    if (no <= 0 || nv <= 0) return false;
    const size_t nn = static_cast<size_t>(n) * n;
    try {
        dCf.ensure(static_cast<int>(nn));
        dLf.ensure(static_cast<int>(nn));
        dPsT.ensure(static_cast<int>(nn));
        dPsGov.ensure(static_cast<int>(static_cast<size_t>(nv) * no));
        dPsG.ensure(n);
        dPsStats.ensure(2);
        dPsMax.ensure(1);
    } catch (...) { return false; }
    const int b = 256;
    const int gnn = static_cast<int>((nn + b - 1) / b);
    k_d2f<<<gnn, b, 0, stream>>>(dC.ptr, dCf.ptr, nn);   // F -> FP32
#ifdef USE_SYCL
    if (!factorOrOverlapF(n, dLf.ptr)) return false;
#else
    k_d2f<<<gnn, b, 0, stream>>>(dL.ptr, dLf.ptr, nn);   // L -> FP32
#endif
    if (cudaGetLastError() != cudaSuccess) return false;
    // M aliases the FP32 F (dCf): F is only read in step 1.
    const int rc = pseudoRotateOrthonormalise<float>(n, no, dCf.ptr, dLf.ptr, dCprev32.ptr, dPsT.ptr,
                                                     dPsGov.ptr, dCf.ptr, dPsWork, dPsG.ptr, "eig FP32 pseudo: ");
    if (rc < 0) cprev_valid = false;
    if (rc != 1) return false;
#ifdef USE_SYCL
    // Orbitals of the previous geometry: one rotation is not enough for this Fock matrix, repeat it (F is still in dC).
    for (int k = 1; k < carry_rotations; ++k) {
        k_d2f<<<gnn, b, 0, stream>>>(dC.ptr, dCf.ptr, nn);
        const int rk = pseudoRotateOrthonormalise<float>(n, no, dCf.ptr, dLf.ptr, dCprev32.ptr, dPsT.ptr,
                                                         dPsGov.ptr, dCf.ptr, dPsWork, dPsG.ptr, "eig FP32 pseudo: ");
        if (rk < 0) { cprev_valid = false; return false; }
        if (rk == 0) return false;
    }
#endif
    // Hand the result to the density: C in FP64, orbital energies = the Rayleigh quotients.
    k_f2d<<<gnn, b, 0, stream>>>(dCprev32.ptr, dC.ptr, nn);
    if (cudaGetLastError() != cudaSuccess
        || cudaMemcpyAsync(dEps.ptr, dPsG.ptr, sizeof(double) * n, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    c_exact_eigenvectors = false;
    return true;
}

#if XTB_CARD_STEPS
// R = T - X diag(g), columns k of length n, in FP64, stored in FP32 (Claude Generated, Dec 2026).
__global__ void k_pseudo_residual(const double* __restrict__ T, const double* __restrict__ X, const double* __restrict__ g,
                                  float* __restrict__ R, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) R[e] = static_cast<float>(T[e] - g[e / n] * X[e]);
}

// A += D for an FP32 correction D (Claude Generated, Dec 2026).
__global__ void k_add_f2d(const float* __restrict__ D, double* __restrict__ A, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) A[e] += static_cast<double>(D[e]);
}

// E = M - 1 (full symmetric matrix, FP32) from the upper triangle of M, one block per column, and the largest column sum of
// |E|, an upper bound of its spectral norm (bits as in k_pseudo_theta). Claude Generated (Dec 2026).
__global__ void k_pseudo_gram_error(const double* __restrict__ M, float* __restrict__ E, int n, unsigned int* __restrict__ maxbits)
{
    extern __shared__ double sred[];
    const size_t j = blockIdx.x;
    double acc = 0.0;
    for (size_t i = threadIdx.x; i < static_cast<size_t>(n); i += blockDim.x) {
        const double m = (i <= j ? M[i + j * n] : M[j + i * n]) - (i == j ? 1.0 : 0.0);
        E[i + j * n] = static_cast<float>(m);
        acc += fabs(m);
    }
    sred[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (threadIdx.x < s) sred[threadIdx.x] += sred[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) atomicMax(maxbits, __float_as_uint(static_cast<float>(sred[0])));
}

// Diagonal d of G and its off-diagonal rest in FP32, both times two (Claude Generated, Dec 2026).
__global__ void k_split_diag2(const double* __restrict__ G, double* __restrict__ d, float* __restrict__ O, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const size_t i = e % n, j = e / n;
    O[e] = i == j ? 0.0f : static_cast<float>(2.0 * (i < j ? G[e] : G[j + i * n]));   // upper triangle of G
    if (i == j) d[i] = 2.0 * G[e];
}

// W = C diag(d) + D (Claude Generated, Dec 2026).
__global__ void k_scale_add_f2d(const double* __restrict__ C, const double* __restrict__ d, const float* __restrict__ D,
                                double* __restrict__ W, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) W[e] = C[e] * d[e / n] + static_cast<double>(D[e]);
}

// A (FP64) without its diagonal in FP32, the diagonal in d (Claude Generated, Dec 2026).
__global__ void k_split_diag_f(const double* __restrict__ A, float* __restrict__ O, double* __restrict__ d, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const size_t i = e % n, j = e / n;
    O[e] = i == j ? 0.0f : static_cast<float>(A[e]);
    if (i == j) d[i] = A[e];
}

// The same from the values of the pair pattern; O and d are zero before (Claude Generated, Dec 2026).
__global__ void k_sp_scatter_offdiag_f(const double* __restrict__ values, const int* __restrict__ row, const int* __restrict__ col, int nnz,
                                       float* __restrict__ O, double* __restrict__ d, int n)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz) return;
    if (row[e] == col[e]) d[row[e]] = values[e];
    else O[row[e] + static_cast<size_t>(col[e]) * n] = static_cast<float>(values[e]);
}

// diag(M) = d (Claude Generated, Dec 2026).
__global__ void k_set_diag(const double* __restrict__ d, double* __restrict__ M, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) M[i + static_cast<size_t>(i) * n] = d[i];
}


// T = diag(d) C (Claude Generated, Dec 2026).
__global__ void k_row_scale(const double* __restrict__ d, const double* __restrict__ C, double* __restrict__ T, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) T[e] = d[e % n] * C[e];
}

/**
 * T = A C (n x no) for columns C that are exact in FP32 (Claude Generated, Dec 2026):
 *     T = diag(A) C  (FP64)  +  sum over blocks of 1024 rows of C:  O(:, block) C(block, :)  (FP32 products, summed in FP64)
 * The large diagonal does not enter the FP32 sums and the short sums keep their rounding error small.
 */
bool XtbGpuContext::Impl::splitProduct(int n, int no, const float* O, const double* d, const double* C, const float* Cf, float* W, double* T)
{
    const size_t nc = static_cast<size_t>(n) * no;
    const int b = 256, nb = 1024;
    const float one = 1.0f, zero = 0.0f;
    PRODUCT_SCOPE(P_FC_OCC64);
    k_row_scale<<<static_cast<int>((nc + b - 1) / b), b, 0, stream>>>(d, C, T, n, nc);
    for (int k = 0; k < n; k += nb) {
        if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, std::min(nb, n - k), &one, O + static_cast<size_t>(k) * n, n, Cf + k, n,
                        &zero, W, n) != CUBLAS_STATUS_SUCCESS)
            return false;
        k_add_f2d<<<static_cast<int>((nc + b - 1) / b), b, 0, stream>>>(W, T, nc);
    }
    return cudaGetLastError() == cudaSuccess;
}

// Grid of vector i of A (elements A[i si + k sk], k < len): H[i] = 2^-12 times the next power of two above its norm. Two factors rounded to
// such grids have products and partial sums that FP32 holds without rounding, see densitySplit. Claude Generated (Dec 2026).
static __device__ inline double grid_of_norm2(double q)
{
    const double lim = 1.02 * sqrt(q) / 4096.0;
    double h = 1.0 / 4096.0;
    while (h < lim && h < 1.0e6) h *= 2.0;
    while (0.5 * h >= lim && h > 1.0e-12) h *= 0.5;
    return h;
}

__global__ void k_grid(const double* __restrict__ A, double* __restrict__ H, int m, int len, size_t si, size_t sk)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= m) return;
    double q = 0.0;
    for (int k = 0; k < len; ++k) {
        const double a = A[i * si + k * sk];
        q += a * a;
    }
    H[i] = grid_of_norm2(q);
}

// The same for the rows of a symmetric matrix stored on the pattern.
__global__ void k_grid_sp(const double* __restrict__ val, const int* __restrict__ colptr, double* __restrict__ H, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double q = 0.0;
    for (int e = colptr[i]; e < colptr[i + 1]; ++e) q += val[e] * val[e];
    H[i] = grid_of_norm2(q);
}

// Out = A on the grid (rest = 0) or A minus that (rest = 1); grid per column, or per row without the diagonal (rows = 1).
__global__ void k_grid_part(const double* __restrict__ A, const double* __restrict__ H, float* __restrict__ Out, int rest, int rows, int n,
                            size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const size_t i = e % n, j = e / n;
    const double a = rows && i == j ? 0.0 : A[e], h = H[rows ? i : j], g = rint(a / h) * h;
    Out[e] = static_cast<float>(rest ? a - g : g);
}

__global__ void k_grid_part_sp(const double* __restrict__ val, const int* __restrict__ row, const int* __restrict__ col, const double* __restrict__ H,
                               float* __restrict__ Out, int rest, int n, int nnz)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= nnz || row[e] == col[e]) return;
    const double h = H[row[e]], g = rint(val[e] / h) * h;
    Out[row[e] + static_cast<size_t>(col[e]) * n] = static_cast<float>(rest ? val[e] - g : g);
}

/**
 * X = S C (n x no) from FP32 products with nearly FP64 accuracy (Claude Generated, Dec 2026):
 *     X = diag(S) C (FP64) + S_g C_g + S_g C_d + S_d C,   S - diag = S_g + S_d,  C = C_g + C_d,
 * with S_g, C_g on power-of-two grids per row and column: S_g C_g is added without rounding, the others are 1e-3 of it. C exact in FP32 (Cf).
 * O: n x n scratch, G: 2 n no floats scratch, W: n x no scratch, dS_diag: the diagonal of S.
 */
bool XtbGpuContext::Impl::exactOverlapTimesC(int n, int no, const double* C, const float* Cf, float* O, float* G, float* W, double* X, double* dS_diag)
{
    const size_t nn = static_cast<size_t>(n) * n, nc = static_cast<size_t>(n) * no;
    const int b = 256;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const float one = 1.0f, zero = 0.0f;
    try { dGridH.ensure(n + 2 * no); } catch (...) { return false; }
    double *Hs = dGridH.ptr, *Hc = Hs + n;
    if (sparse) k_grid_sp<<<blocks(n), b, 0, stream>>>(dSpS.ptr, dSpColPtr.ptr, Hs, n);
    else k_grid<<<blocks(n), b, 0, stream>>>(dS.ptr, Hs, n, n, n, 1);
    k_grid<<<blocks(no), b, 0, stream>>>(C, Hc, no, n, n, 1);
    k_grid_part<<<blocks(nc), b, 0, stream>>>(C, Hc, G, 0, 0, n, nc);
    k_grid_part<<<blocks(nc), b, 0, stream>>>(C, Hc, G + nc, 1, 0, n, nc);
    k_row_scale<<<blocks(nc), b, 0, stream>>>(dS_diag, C, X, n, nc);
    const float* right[3] = { G, G + nc, Cf };
    SyclrtParts parts(0);   // t = 0: the sums on the grid are exact in FP32
    for (int t = 0; t < 3; ++t) {
        if (t == 1) parts.set(productParts(P_EXACT_REST, n));
        if (t != 1) {
            if (sparse) {
                if (cudaMemsetAsync(O, 0, sizeof(float) * nn, stream) != cudaSuccess) return false;
                k_grid_part_sp<<<blocks(sp_nnz), b, 0, stream>>>(dSpS.ptr, dSpRow.ptr, dSpCol.ptr, Hs, O, t == 2, n, sp_nnz);
            } else k_grid_part<<<blocks(nn), b, 0, stream>>>(dS.ptr, Hs, O, t == 2, 1, n, nn);
        }
        if (!patternTimes(n, no, O, right[t], W)) return false;
        k_add_f2d<<<blocks(nc), b, 0, stream>>>(W, X, nc);
    }
    return cudaGetLastError() == cudaSuccess;
}

/**
 * Upper triangle of M = C^T X (no x no) in the same way: C_g^T X_g without rounding, C_d^T X_g and C^T X_d small. After
 * exactOverlapTimesC (grid of C). L, R: n x no scratch each; M: n x no doubles, the part behind no^2 takes the FP32 products of a
 * block of columns. Below the diagonal blocks M is undefined.
 */
bool XtbGpuContext::Impl::exactGram(int n, int no, const double* C, const float* Cf, const double* X, float* L, float* R, double* M)
{
    const size_t nc = static_cast<size_t>(n) * no, oo = static_cast<size_t>(no) * no;
    const int b = 256, nb = std::min({ no, 2 * (n - no), 512 });
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const float one = 1.0f, zero = 0.0f;
    double *Hc = dGridH.ptr + n, *Hx = Hc + no;
    float* W = reinterpret_cast<float*>(M + oo);
    k_grid<<<blocks(no), b, 0, stream>>>(X, Hx, no, n, n, 1);
    if (cudaMemsetAsync(M, 0, sizeof(double) * nc, stream) != cudaSuccess) return false;
    SyclrtParts parts(0);
    for (int t = 0; t < 3; ++t) {   // C_g^T X_g, C_d^T X_g, C^T X_d
        if (t == 1) parts.set(productParts(P_EXACT_REST, n));
        if (t < 2) k_grid_part<<<blocks(nc), b, 0, stream>>>(C, Hc, L, t, 0, n, nc);
        if (t != 1) k_grid_part<<<blocks(nc), b, 0, stream>>>(X, Hx, R, t == 2, 0, n, nc);
        for (int j = 0; j < no; j += nb) {
            const int w = std::min(nb, no - j);
            if (cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, j + w, w, n, &one, t < 2 ? L : Cf, n, R + static_cast<size_t>(j) * n, n, &zero, W, no)
                != CUBLAS_STATUS_SUCCESS)
                return false;
            const size_t len = static_cast<size_t>(no) * w;
            k_add_f2d<<<blocks(len), b, 0, stream>>>(W, M + static_cast<size_t>(j) * no, len);
        }
    }
    return cudaGetLastError() == cudaSuccess;
}

// Vector kernels of solveAngles; D_ai = g_a - g_i > 0 (Claude Generated, Dec 2026).
// r = D theta - A, z = r / D, p = z
__global__ void k_angles_start(const float* __restrict__ theta, const float* __restrict__ A, const double* __restrict__ g, int no, int nv,
                               float* __restrict__ r, float* __restrict__ z, float* __restrict__ p)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= static_cast<size_t>(nv) * no) return;
    const float d = static_cast<float>(g[no + e % nv] - g[e / nv]);
    r[e] = d * theta[e] - A[e];
    z[e] = r[e] / d;
    p[e] = z[e];
}

// theta += alpha p, r -= alpha A, z = r / D
__global__ void k_angles_step(float* __restrict__ theta, const float* __restrict__ p, const float* __restrict__ A, float alpha,
                              const double* __restrict__ g, int no, int nv, float* __restrict__ r, float* __restrict__ z)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= static_cast<size_t>(nv) * no) return;
    theta[e] += alpha * p[e];
    r[e] -= alpha * A[e];
    z[e] = r[e] / static_cast<float>(g[no + e % nv] - g[e / nv]);
}

// p = z + beta p
__global__ void k_angles_dir(float* __restrict__ p, const float* __restrict__ z, float beta, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) p[e] = z[e] + beta * p[e];
}

/**
 * Rotation angles for coupled orbitals (Claude Generated, Dec 2026):
 *     G_vv theta - theta G_oo = -G_ov
 * On entry theta = -G_ov / (g_a - g_i), the solution without the off-diagonal elements of G_oo and G_vv. Orbitals carried over from
 * earlier geometries mix among themselves, and these elements reach the size of the gap. The operator is symmetric and, with a
 * gap, positive definite: conjugate gradients with the diagonal as preconditioner, FP32, until the residual is 1 % of its start.
 * r, p, A: work arrays of nv x no; dOccCg holds G_vv and z.
 */
bool XtbGpuContext::Impl::solveAngles(int no, int nv, const float* Goo, float* theta, float* r, float* p, float* A)
{
    const size_t len = static_cast<size_t>(nv) * no;
    const int b = 256, grid = static_cast<int>((len + b - 1) / b);
    const float one = 1.0f, zero = 0.0f, mone = -1.0f, *Gvv = dOccCg.ptr;
    float* z = dOccCg.ptr + static_cast<size_t>(nv) * nv;
    const int n = loop_nao;
    PRODUCT_SCOPE(P_ANGLES);
    const auto apply = [&](const float* v, float* out) {
        return cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, nv, no, nv, &one, Gvv, nv, v, nv, &zero, out, nv) == CUBLAS_STATUS_SUCCESS
            && cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, nv, no, no, &mone, v, nv, Goo, no, &one, out, nv) == CUBLAS_STATUS_SUCCESS;
    };
    double rz = 0.0, pA = 0.0;
    profMark("eig pseudo: coupled angles, G_oo");
    if (!apply(theta, A)) return false;
    profMark("eig pseudo: coupled angles, first product");
    k_angles_start<<<grid, b, 0, stream>>>(theta, A, dPsG.ptr, no, nv, r, z, p);
    if (syclrtDotF(cublas, len, r, z, &rz) != CUBLAS_STATUS_SUCCESS) return false;
    const double start = rz;
    profMark("eig pseudo: coupled angles, start vectors");
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    int it = 0;
    for (; it < 12 && rz > 1.0e-4 * start && rz > 0.0; ++it) {
        if (!apply(p, A)) return false;
        profMark("eig pseudo: coupled angles, products");
        if (syclrtDotF(cublas, len, p, A, &pA) != CUBLAS_STATUS_SUCCESS) return false;
        if (!(pA > 0.0)) break;   // no gap in this direction: keep what is there
        k_angles_step<<<grid, b, 0, stream>>>(theta, p, A, static_cast<float>(rz / pA), dPsG.ptr, no, nv, r, z);
        double next = 0.0;
        if (syclrtDotF(cublas, len, r, z, &next) != CUBLAS_STATUS_SUCCESS) return false;
        k_angles_dir<<<grid, b, 0, stream>>>(p, z, static_cast<float>(next / rz), len);
        profMark("eig pseudo: coupled angles, vectors");
        rz = next;
    }
    if (trace) fprintf(stderr, "PSTRACE occ angles: %d steps, residual^2 %.3g -> %.3g\n", it, start, rz);
    return cudaGetLastError() == cudaSuccess && std::isfinite(rz);
}

/**
 * FP64 pseudo-diagonalisation of the occupied orbitals only (Claude Generated, Dec 2026).
 *
 * The density and the gradient need C_o alone. Near convergence C_v enters through a small rotation, so FP32 is enough for
 * it as long as the driving term is small itself:
 *     R = F C_o - S C_o diag(g)            FP64, S C_o = L (L^T C_o)
 *     theta_ai = (C_v^T R)_ai / (g_i - g_a)   FP32
 *     C_o <- C_o + C_v theta,  C_v <- C_v - C_o theta^T,  then C_o <- C_o R_c^-1 with R_c^T R_c = C_o^T S C_o (FP64).
 * The term S C_o diag(g) also removes the 1e-7 overlap between C_v and C_o that FP32 vectors carry. C_v is not
 * orthonormalised again; its error is theta^2, hence the limit on the rotation angle.
 *
 * Only for max|dq| > 1e-6: S C_o diag(g) leaves out the off-diagonal part of C_o^T F C_o, so the FP32 overlap of C_v and C_o
 * shifts the fixed point by 2e-8 to 1e-7 in max|dq|. With -scf_threshold 1e-9 the SCF then took 33 instead of 22 iterations
 * (1410 atoms). A tight threshold therefore switches it off for the whole SCF (setPseudoOccupiedOnly): changing the step
 * on the way also costs iterations (27).
 *
 * The angles of coupled orbitals come from solveAngles (CURCUMA_GPU_OCC_CORR=0: diagonals only).
 *
 * The first such step of an SCF starts from FP32 orbitals. F C_o and S C_o are then split products (splitProduct), and
 * C_o^T S C_o comes from S C_o (exactOverlapTimesC, exactGram, FP64 norms) and theta^T theta. CURCUMA_GPU_OCC_EXACT=0: norms from L^T C_o in FP64;
 * CURCUMA_GPU_OCC_FP64=1: all products FP64.
 */
int XtbGpuContext::Impl::pseudoDiagStepOcc64(int n)
{
    const int no = loop_nocc_pairs, nv = n - no;
    if (!pseudo_occ64 || !cprev_valid || dens_compl || last_dq < 1.0e-6 || no <= 0 || nv <= 0) return 0;
    const size_t nn = static_cast<size_t>(n) * n, nocc = static_cast<size_t>(n) * no, nvir = static_cast<size_t>(n) * nv;
    dPsWork.free();
    dFcT.free();
    if (tightMemory(n)) { dCw.free(); dDbCwf.free(); dDbCf.free(); dDbTf.free(); }
    try {
        dCf.ensure(static_cast<int>(nn));
        dLf.ensure(static_cast<int>(nn));
        dPsT.ensure(static_cast<int>(nn));
        dPsGov.ensure(static_cast<int>(static_cast<size_t>(nv) * no));
        if (!cprev64_valid) dCprev64.ensure(static_cast<int>(nocc));
        dPsT64.ensure(static_cast<int>(nocc));
        dPsGov64.ensure(static_cast<int>(nocc));
        dPsB64.ensure(static_cast<int>(nocc));
        dPsG.ensure(n);
        dPsStats.ensure(2);
        dPsMax.ensure(1);
        dInfo.ensure(1);
    } catch (...) { return 0; }
    const int b = 256;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const double one = 1.0, zero = 0.0;
    const float onef = 1.0f, zerof = 0.0f, monef = -1.0f;
    PRODUCT_SCOPE(P_CORRECT64);
    double *Co = dCprev64.ptr, *T = dPsT64.ptr, *X = dPsGov64.ptr, *B = dPsB64.ptr;
    float *Cof = dCprev32.ptr, *Cvf = dCprev32.ptr + nocc, *Tf = dPsT.ptr;
    if (!cprev64_valid) k_f2d<<<blocks(nocc), b, 0, stream>>>(Cof, Co, nocc);
    static const bool occ64_full = std::getenv("CURCUMA_GPU_OCC_FP64") != nullptr;
    const bool split = !occ64_full && !cprev64_valid && (sparse ? dSpS.n >= sp_nnz && sp_nnz > 0 : dS.n >= static_cast<int>(nn));
    static const bool exact_wanted = [] { const char* e = std::getenv("CURCUMA_GPU_OCC_EXACT"); return !(e && *e == '0'); }();
    const bool exact = exact_wanted && split;
    if (!exact && !ensureFactor(n)) return 0;
    CudaBuffer<double> diag;
    if (split) {
        try { diag.ensure(n); } catch (...) { return 0; }
        k_split_diag_f<<<blocks(nn), b, 0, stream>>>(dC.ptr, dCf.ptr, diag.ptr, n, nn);
        if (!splitProduct(n, no, dCf.ptr, diag.ptr, Co, Cof, Tf, T)) return 0;
        k_set_diag_f<<<blocks(n), b, 0, stream>>>(diag.ptr, dCf.ptr, n);
    } else {
        k_d2f<<<blocks(nn), b, 0, stream>>>(dC.ptr, dCf.ptr, nn);
        k_d2f<<<blocks(nn), b, 0, stream>>>(dL.ptr, dLf.ptr, nn);
    }

    // 1. Rayleigh quotients (virtual ones in FP32, they only divide), residual and rotation angles.
    static const bool use_angles = [] { const char* e = std::getenv("CURCUMA_GPU_OCC_CORR"); return !(e && *e == '0'); }();
    // G_vv of the first step (ps_gvv_valid) differs by the change of F and the rotations of this SCF, about 1 %, as much as the
    // angles are solved to; F C_v is then not needed (the virtual quotients stay as well). That of an earlier geometry is too far off (more SCF iterations, tried). CURCUMA_GPU_OCC_GVV=0: compute it.
    static const bool reuse = [] { const char* e = std::getenv("CURCUMA_GPU_OCC_GVV"); return !(e && *e == '0'); }();
    const bool kept = reuse && use_angles && split && ps_gvv_valid && nocc + static_cast<size_t>(no) * no <= nn
        && dOccCg.n >= static_cast<int>(static_cast<size_t>(nv) * n);
    if ((!split && cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, n, &one, dC.ptr, n, Co, n, &zero, T, n) != CUBLAS_STATUS_SUCCESS)
        || (!kept && !patternTimes(n, nv, dCf.ptr, Cvf, Tf)))
        return 0;
    k_pseudo_coldot<double><<<no, b, b * sizeof(double), stream>>>(Co, T, n, dPsG.ptr);
    if (!kept) k_pseudo_coldot<float><<<nv, b, b * sizeof(double), stream>>>(Cvf, Tf, n, dPsG.ptr + no);
    bool coupled = use_angles && split && nocc + static_cast<size_t>(no) * no <= nn;
    if (coupled && !kept) {
        try { dOccCg.ensure(static_cast<int>(static_cast<size_t>(nv) * n)); } catch (...) { coupled = false; }   // G_vv, z
    }
    if (coupled && !kept && cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, nv, n, &onef, Cvf, n, Tf, n, &zerof, dOccCg.ptr, nv) != CUBLAS_STATUS_SUCCESS)
        return 0;
    profMark("eig FP64 pseudo (occ): F*C, diag(G)");
    if (split) {   // S C_o; the FP32 buffer of L holds S here
        if (sparse) {
            dLf.zero(static_cast<int>(nn), stream);
            diag.zero(n, stream);
            k_sp_scatter_offdiag_f<<<blocks(sp_nnz), b, 0, stream>>>(dSpS.ptr, dSpRow.ptr, dSpCol.ptr, sp_nnz, dLf.ptr, diag.ptr, n);
        } else {
            k_split_diag_f<<<blocks(nn), b, 0, stream>>>(dS.ptr, dLf.ptr, diag.ptr, n, nn);
        }
        if (exact ? !exactOverlapTimesC(n, no, Co, Cof, dLf.ptr, reinterpret_cast<float*>(B), Tf, X, diag.ptr)
                  : !splitProduct(n, no, dLf.ptr, diag.ptr, Co, Cof, Tf, X))
            return 0;
        profMark("eig FP64 pseudo (occ): S C_o");
    } else if (cublasDtrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, no, &one, dL.ptr, n,
                    Co, n, B, n) != CUBLAS_STATUS_SUCCESS
        || cublasDtrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, no, &one, dL.ptr, n,
                       B, n, X, n) != CUBLAS_STATUS_SUCCESS)
        return 0;
    k_pseudo_residual<<<blocks(nocc), b, 0, stream>>>(T, X, dPsG.ptr, Tf, n, nocc);
    if (cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, no, n, &onef, Cvf, n, Tf, n, &zerof, dPsGov.ptr, nv) != CUBLAS_STATUS_SUCCESS)
        return 0;
    k_pseudo_gap<<<1, b, 2 * b * sizeof(double), stream>>>(dPsG.ptr, no, n, dPsStats.ptr);
    dPsMax.zero(1, stream);
    k_pseudo_theta<float><<<1024, b, 0, stream>>>(dPsGov.ptr, dPsG.ptr, no, nv, dPsMax.ptr);
    if (cudaGetLastError() != cudaSuccess) return 0;
    double stats[2] = {0.0, 0.0};
    unsigned int maxbits = 0u;
    dPsStats.download(stats, 2, stream);
    dPsMax.download(&maxbits, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return 0;
    float max_theta = 0.0f;
    std::memcpy(&max_theta, &maxbits, sizeof(float));
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace)
        fprintf(stderr, "PSTRACE occ gate: homo %.17g lumo %.17g gap %.17g max_theta %.9g\n", stats[0], stats[1],
                stats[1] - stats[0], static_cast<double>(max_theta));
    const double kT = loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (!(stats[1] - stats[0] > std::max(30.0 * kT, 1.0e-3)) || !(max_theta < 1.0e-3f)) return 0;
    pseudo_last_max_theta = max_theta;
    profMark("eig FP64 pseudo (occ): residual, angles");

    // 2. D = C_v theta (Tf), T += F D, L^T D (dCf; the FP32 F is no longer needed), C_v -= C_o theta^T.
    float* Xf = reinterpret_cast<float*>(X);
    if (exact) {
        // C_o^T S C_o before the rotation, from the nearly exact S C_o; norms in FP64 (they enter the energy in first order)
        if (!exactGram(n, no, Co, Cof, X, Tf, dLf.ptr, B)) return -1;
        k_pseudo_coldot<double><<<no, b, b * sizeof(double), stream>>>(Co, X, n, diag.ptr);
        k_set_diag<<<blocks(no), b, 0, stream>>>(diag.ptr, B, no);
        profMark("eig FP64 pseudo (occ): C_o^T S C_o");
    } else if (split) {
        // C_o^T S C_o before the rotation. The norms enter the energy in first order (2 eps_i each): FP64 from L^T C_o. With the
        // norms of the split product the energy was 1.3e-6 Eh too low at 2910 atoms, with FP32 off-diagonal elements 6e-7 off.
        if (cublasDtrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, no, &one, dL.ptr, n,
                        Co, n, B, n) != CUBLAS_STATUS_SUCCESS)
            return -1;
        k_pseudo_coldot<double><<<no, b, b * sizeof(double), stream>>>(B, B, n, diag.ptr);
        profMark("eig FP64 pseudo (occ): norms");
        if (syclrtDgemmtUpper(cublas, no, n, Co, n, X, n, B, no) != CUBLAS_STATUS_SUCCESS) return -1;
        k_set_diag<<<blocks(no), b, 0, stream>>>(diag.ptr, B, no);
        profMark("eig FP64 pseudo (occ): C_o^T S C_o");
    }
    // The host reads HOMO and LUMO, which must be eigenvalues: the quotients of mixed orbitals gave a gap up to 0.8 eV too large (water, no G_oo there).
    double homo = 0.0, lumo = 0.0;
    CudaBuffer<float> x1;
    try { x1.ensure(2 * n * 32); } catch (...) { return -1; }
    const auto among = [&](const float* C, int m) {   // y = C^T F C x for m orbitals
        return [&, C, m](const float* x, float* y) {
            const int k = std::min(32, m);
            float* x2 = x1.ptr + static_cast<size_t>(n) * k;
            return cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, k, m, &onef, C, n, x, m, &zerof, x1.ptr, n) == CUBLAS_STATUS_SUCCESS
                && cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, k, n, &onef, dCf.ptr, n, x1.ptr, n, &zerof, x2, n) == CUBLAS_STATUS_SUCCESS
                && cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, m, k, n, &onef, C, n, x2, n, &zerof, y, m) == CUBLAS_STATUS_SUCCESS;
        };
    };
    const auto edges = [&](auto occupied) {
        if (!edgeEigenvalue(no, dPsG.ptr, true, 6, occupied, homo) || !edgeEigenvalue(nv, dPsG.ptr + no, false, 9, among(Cvf, nv), lumo)
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return false;
        if (trace) fprintf(stderr, "PSTRACE occ eigenvalues: homo %.9g lumo %.9g\n", homo, lumo);
        profMark("eig FP64 pseudo (occ): HOMO and LUMO");
        return lumo - homo > std::max(30.0 * kT, 1.0e-3);   // else full solve, F is intact
    };
    if (!coupled && !edges(among(Cof, no))) return -1;
    if (coupled) {
        // dLf: F C_o in FP32, then r, and G_oo; dPsT: A and p
        float *Tof = dLf.ptr, *Goo = dLf.ptr + nocc;
        k_d2f<<<blocks(nocc), b, 0, stream>>>(T, Tof, nocc);
        profMark("eig FP64 pseudo (occ): F C_o in FP32");
        if (cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, n, &onef, Cof, n, Tof, n, &zerof, Goo, no) != CUBLAS_STATUS_SUCCESS) return -1;
        const auto occupied = [&](const float* x, float* y) {
            return cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, no, std::min(32, no), no, &onef, Goo, no, x, no, &zerof, y, no) == CUBLAS_STATUS_SUCCESS;
        };
        if (!edges(occupied)) return -1;
        if (!solveAngles(no, nv, Goo, dPsGov.ptr, Tof, dPsT.ptr + nocc, Tf))
            return -1;
        profMark("eig FP64 pseudo (occ): coupled angles");
    }
    if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, nv, &onef, Cvf, n, dPsGov.ptr, nv, &zerof, Tf, n) != CUBLAS_STATUS_SUCCESS
        || !patternTimes(n, no, dCf.ptr, Tf, Xf)
        || (split ? cublasSsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, no, nv, &onef, dPsGov.ptr, nv, &zerof, dCf.ptr, no)
                  : cublasStrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, no, &onef, dLf.ptr, n,
                                Tf, n, dCf.ptr, n)) != CUBLAS_STATUS_SUCCESS
        || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, nv, no, &monef, Cof, n, dPsGov.ptr, nv, &onef, Cvf, n) != CUBLAS_STATUS_SUCCESS)
        return -1;
    k_add_f2d<<<blocks(nocc), b, 0, stream>>>(Xf, T, nocc);
    k_add_f2d<<<blocks(nocc), b, 0, stream>>>(Tf, Co, nocc);
    const size_t nb_add = split ? static_cast<size_t>(no) * no : nocc;   // theta^T theta (upper triangle) or L^T D
    k_add_f2d<<<blocks(nb_add), b, 0, stream>>>(dCf.ptr, B, nb_add);
    profMark("eig FP64 pseudo (occ): rotation");

    // 3. S-orthonormalise C_o: M = B^T B = R_c^T R_c, C_o <- C_o R_c^-1.
    double* M = split ? B : X;
    if (!split && cublasDsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, no, n, &one, B, n, &zero, M, no) != CUBLAS_STATUS_SUCCESS) return -1;
    // M = 1 + E with a tiny E: C_o M^(-1/2) = C_o - C_o (E/2 - 3/8 E^2), the correction in FP32, error 5/16 |E|^3.
    dPsMax.zero(1, stream);
    k_pseudo_gram_error<<<no, b, b * sizeof(double), stream>>>(M, dCf.ptr, no, dPsMax.ptr);
    dPsMax.download(&maxbits, 1, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    float max_e = 0.0f;
    std::memcpy(&max_e, &maxbits, sizeof(float));
    if (trace) fprintf(stderr, "PSTRACE occ: |C^T S C - 1| <= %.3g\n", static_cast<double>(max_e));
    int lw = 0, info = 1;
    if (max_e < 3.0e-3f) {   // error below 1e-8
        const float c2 = -0.375f, c1 = 0.5f;
        k_d2f<<<blocks(nocc), b, 0, stream>>>(Co, Cof, nocc);
        // Q = E/2 - 3/8 E^2 (no x no) in the space of B, D = -C_o Q
        float *Ef = dCf.ptr, *Qf = reinterpret_cast<float*>(B);
        k_pseudo_half<<<blocks(static_cast<size_t>(no) * no), b, 0, stream>>>(Ef, Qf, c1, static_cast<size_t>(no) * no);
        if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, no, no, no, &c2, Ef, no, Ef, no, &onef, Qf, no) != CUBLAS_STATUS_SUCCESS
            || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &monef, Cof, n, Qf, no, &zerof, Tf, n) != CUBLAS_STATUS_SUCCESS)
            return -1;
        k_add_f2d<<<blocks(nocc), b, 0, stream>>>(Tf, Co, nocc);
        // T = F C_o follows: T -= T Q (Cof is written again below)
        k_d2f<<<blocks(nocc), b, 0, stream>>>(T, Xf, nocc);
        if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &monef, Xf, n, Qf, no, &zerof, Cof, n) != CUBLAS_STATUS_SUCCESS)
            return -1;
        k_add_f2d<<<blocks(nocc), b, 0, stream>>>(Cof, T, nocc);
        fc_valid = storePotentials(n);
    } else {
        if (cusolverDnDpotrf_bufferSize(cusolver, CUBLAS_FILL_MODE_UPPER, no, M, no, &lw) != CUSOLVER_STATUS_SUCCESS) return -1;
        try { dPsWork64.ensure(std::max(1, lw)); } catch (...) { return -1; }
        if (cusolverDnDpotrf(cusolver, CUBLAS_FILL_MODE_UPPER, no, M, no, dPsWork64.ptr, lw, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS) return -1;
        dInfo.download(&info, 1, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess || info != 0) return -1;
        if (cublasDtrsm(cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, no, &one, M, no, Co, n)
            != CUBLAS_STATUS_SUCCESS)
            return -1;
    }
    profMark("eig FP64 pseudo (occ): orthonormalisation");

    // 4. Hand over. F (dC) is overwritten only here.
    k_d2f<<<blocks(nocc), b, 0, stream>>>(Co, Cof, nocc);
    if (cudaGetLastError() != cudaSuccess) return -1;
    if (cudaMemcpyAsync(dC.ptr, Co, sizeof(double) * nocc, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return -2;
    k_f2d<<<blocks(nvir), b, 0, stream>>>(Cvf, dC.ptr + nocc, nvir);
    if (cudaMemcpyAsync(dEps.ptr, dPsG.ptr, sizeof(double) * n, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
        || cudaGetLastError() != cudaSuccess)
        return -2;
    {   // eigenvalues at the places the host reads HOMO and LUMO from; all other entries are Rayleigh quotients between them
        const double edge[2] = { homo, lumo };
        if (cudaMemcpyAsync(dEps.ptr + no - 1, edge, sizeof(edge), cudaMemcpyHostToDevice, stream) != cudaSuccess
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return -2;
    }
    if (tightMemory(n)) { dPsGov64.free(); dPsB64.free(); dOccCg.free(); ps_gvv_valid = false; }   // room for the density
    cprev64_valid = cprev64_occ_only = true;
    c_exact_eigenvectors = false;
    return 1;
}

// W for occupations between 0 and 2: G <- 2 G among the leading full orbitals, w on the diagonal of the others, else 0 (Claude Generated, Dec 2026).
__global__ void k_fractional_weight(double* __restrict__ G, const double* __restrict__ w, int m, int full)
{
    const size_t total = static_cast<size_t>(m) * m;
    for (size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x; e < total; e += static_cast<size_t>(gridDim.x) * blockDim.x) {
        const int i = static_cast<int>(e % m), j = static_cast<int>(e / m);
        if (i < full && j < full) G[e] = 2.0 * G[e];
        else G[e] = i == j ? w[i] : 0.0;
    }
}

namespace {
/// Eigenvectors V (columns) and ascending eigenvalues d of the symmetric n x n matrix A by cyclic Jacobi rotations; A is nearly diagonal here.
/// Claude Generated (Dec 2026).
bool jacobiEigen(int n, std::vector<double>& A, std::vector<double>& V, std::vector<double>& d)
{
    V.assign(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) V[i + static_cast<size_t>(i) * n] = 1.0;
    double scale = 0.0;
    for (const double x : A) scale = std::max(scale, std::fabs(x));
    bool done = false;
    for (int sweep = 0; sweep < 30 && !done; ++sweep) {
        done = true;
        for (int q = 1; q < n; ++q)
            for (int p = 0; p < q; ++p) {
                const double apq = A[p + static_cast<size_t>(q) * n];
                if (!(std::fabs(apq) > 1.0e-13 * scale)) continue;
                done = false;
                const double h = (A[q + static_cast<size_t>(q) * n] - A[p + static_cast<size_t>(p) * n]) / (2.0 * apq);
                const double t = (h >= 0.0 ? 1.0 : -1.0) / (std::fabs(h) + std::sqrt(h * h + 1.0)), c = 1.0 / std::sqrt(t * t + 1.0), sn = t * c;
                const auto turn = [&](double* x, double* y) {
                    for (int k = 0; k < n; ++k) { const double a = x[k], b = y[k]; x[k] = c * a - sn * b; y[k] = sn * a + c * b; }
                };
                turn(&A[static_cast<size_t>(p) * n], &A[static_cast<size_t>(q) * n]);
                for (int k = 0; k < n; ++k) {
                    double &x = A[p + static_cast<size_t>(k) * n], &y = A[q + static_cast<size_t>(k) * n];
                    const double a = x, b = y;
                    x = c * a - sn * b;
                    y = sn * a + c * b;
                }
                turn(&V[static_cast<size_t>(p) * n], &V[static_cast<size_t>(q) * n]);
            }
    }
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return A[a + static_cast<size_t>(a) * n] < A[b + static_cast<size_t>(b) * n]; });
    const std::vector<double> W = V;
    d.resize(n);
    for (int j = 0; j < n; ++j) {
        d[j] = A[order[j] + static_cast<size_t>(order[j]) * n];
        std::copy_n(&W[static_cast<size_t>(order[j]) * n], n, &V[static_cast<size_t>(j) * n]);
        if (!std::isfinite(d[j])) return false;
    }
    return done;
}
}   // namespace

bool XtbGpuContext::Impl::factorOrOverlapF(int n, float* out)
{
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (l_dropped) {
        if (trace) fprintf(stderr, "PSTRACE S from the pair list\n");
        return overlapF(n, out);
    }
    const size_t nn = static_cast<size_t>(n) * n;
    k_d2f<<<static_cast<int>((nn + 255) / 256), 256, 0, stream>>>(dL.ptr, out, nn);
    return cudaGetLastError() == cudaSuccess;
}

/// S in FP32, n x n (Claude Generated, Dec 2026).
bool XtbGpuContext::Impl::overlapF(int n, float* Sf)
{
    const int b = 256;
    const size_t nn = static_cast<size_t>(n) * n;
    CudaBuffer<double> diag;
    if (sparse) {
        if (sp_nnz <= 0 || dSpS.n < sp_nnz || cudaMemsetAsync(Sf, 0, sizeof(float) * nn, stream) != cudaSuccess) return false;
        try { diag.ensure(n); } catch (...) { return false; }
        k_sp_scatter_offdiag_f<<<(sp_nnz + b - 1) / b, b, 0, stream>>>(dSpS.ptr, dSpRow.ptr, dSpCol.ptr, sp_nnz, Sf, diag.ptr, n);
        k_set_diag_f<<<(n + b - 1) / b, b, 0, stream>>>(diag.ptr, Sf, n);
    } else {
        if (dS.n < n * n) return false;
        k_d2f<<<static_cast<int>((nn + b - 1) / b), b, 0, stream>>>(dS.ptr, Sf, nn);
    }
    return cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess;   // diag is released here
}

/**
 * SCF step without an eigensolve for an open shell (Claude Generated, Dec 2026), the device form of XTB::refineSplitLevels, refineActive and
 * refineStep of xtb_eigen_split.cpp (docs/SQM_THREADING.md, "Rotation steps with fractional occupations"). The orbitals with occupations between
 * 0 and 2 and up to 24 on both sides are active: F among them is diagonalised (host, 20 to 70 orbitals), they are turned by angles against the
 * doubly occupied and the virtual ones. Rotations between two full or two empty orbitals do not change the density and are left out.
 * F C_o is FP64, in the FP32 phase of the SCF a split FP32 product; S C_o is formed once in each phase and follows the rotations (FP32, their error
 * is relative to the rotation). The angles are FP32. 1 = done, 0 = refused (F in dC is intact, a full solve follows), -1 = failed.
 */
int XtbGpuContext::Impl::fractionalStep(int n, bool fp32)
{
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    const auto refuse = [&](const char* why) { fr_ready = false; if (trace) fprintf(stderr, "PSTRACE fractional step refused: %s\n", why); return 0; };
    if (!cprev_valid || dCprev32.n < static_cast<int>(static_cast<size_t>(n) * n) || !ensureFactor(n)) return 0;
    const int b = 256;
    const auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const bool first = !fr_ready;
    std::vector<double> eps(n), occ(n);
    if (first) {
        if (dOcc.n < n) return 0;
        dEps.download(eps.data(), n, stream);
        dOcc.download(occ.data(), n, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return -1;
        constexpr int margin = 24;
        constexpr double wide = 0.03;   // Eh
        int lo = n, hi = -1;
        for (int i = 0; i < n; ++i) {
            if (occ[i] < 2.0 - 1.0e-12) lo = std::min(lo, i);
            if (occ[i] > 1.0e-12) hi = i;
        }
        const auto border = [&](int from, int to, int far) {   // before the widest gap, at `far` if that is not wide
            int best = -1;
            for (int i = std::max(1, from); i <= std::min(n - 1, to); ++i)
                if (best < 0 || eps[i] - eps[i - 1] > eps[best] - eps[best - 1]) best = i;
            return best > 0 && eps[best] - eps[best - 1] < wide ? std::max(1, std::min(n - 1, far)) : best;
        };
        const int below = std::min(lo, hi + 1), above = hi + 1;
        fr_core = border(below - margin, below, below - margin);
        fr_m = border(above, above + margin, above + margin);
        if (fr_core <= 0 || fr_m <= fr_core || fr_m - fr_core > std::max(64, fr_core / 2)) return refuse("division of the levels");
        fr_ev.assign(eps.begin() + fr_m, eps.end());
    }
    const int m = fr_m, mc = fr_core, na = m - mc, nv = n - m;
    const size_t nm = static_cast<size_t>(n) * m, nma = static_cast<size_t>(n) * na, to = static_cast<size_t>(n) * mc, mm = static_cast<size_t>(m) * m;
    try {
        dCf.ensure(n * n); dLf.ensure(n * n);
        dCprev64.ensure(static_cast<int>(nm)); dPsT64.ensure(static_cast<int>(nm)); dPsGov64.ensure(static_cast<int>(nm)); dPsB64.ensure(static_cast<int>(nm));
        dPsT.ensure(static_cast<int>(nm)); dPsGov.ensure(nv * m); dPsG.ensure(n); dPsMax.ensure(1);
        dFrU.ensure(na * na); dFrUf.ensure(na * na); dFrTc.ensure(mc * na);
    } catch (...) { return refuse("memory"); }
    double *Co = dCprev64.ptr, *T = dPsT64.ptr, *X = dPsGov64.ptr, *B = dPsB64.ptr;
    float *Cof = dCprev32.ptr, *Cvf = Cof + nm, *D = dPsT.ptr, *theta = dPsGov.ptr;
    const double one = 1.0, zero = 0.0;
    const float onef = 1.0f, zerof = 0.0f, monef = -1.0f;
    const auto ok = [](cublasStatus_t s) { return s == CUBLAS_STATUS_SUCCESS; };
    const auto copy = [&](auto* out, const auto* in, size_t len) { return cudaMemcpyAsync(out, in, sizeof(*in) * len, cudaMemcpyDeviceToDevice, stream) == cudaSuccess; };
    cprev64_valid = false;
    if (first) {
        k_f2d<<<blocks(nm), b, 0, stream>>>(Cof, Co, nm);
        dPsG.upload(eps.data(), n, stream);
        fr_ready = true;
        fr_overlap64 = false;
    }
    // R = F C_o - S C_o e and its projections
    CudaBuffer<double> diag;
    if (fp32) {
        const size_t nn = static_cast<size_t>(n) * n;
        try { diag.ensure(n); } catch (...) { return refuse("memory"); }
        k_split_diag_f<<<blocks(nn), b, 0, stream>>>(dC.ptr, dCf.ptr, diag.ptr, n, nn);
        if (!splitProduct(n, m, dCf.ptr, diag.ptr, Co, Cof, D, T)) return refuse("F C");
    } else if (!ok(cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, m, n, &one, dC.ptr, n, Co, n, &zero, T, n))) return refuse("F C");
    profMark("eig fractional: F C_o");
    if (first || (!fp32 && !fr_overlap64)) {
        if (fp32) {
            if (!overlapF(n, dLf.ptr)) return refuse("S");
            std::fill(eps.begin(), eps.end(), 0.0);
            diag.upload(eps.data(), n, stream);
            if (!splitProduct(n, m, dLf.ptr, diag.ptr, Co, Cof, D, X)) return refuse("S C");
        } else if (!sparse && dS.n >= n * n) {
            if (!ok(cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, m, n, &one, dS.ptr, n, Co, n, &zero, X, n))) return refuse("S C");
        } else if (!ok(cublasDtrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, m, &one, dL.ptr, n, Co, n, B, n))
            || !ok(cublasDtrmm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, m, &one, dL.ptr, n, B, n, X, n))) return refuse("S C");
        fr_overlap64 = !fp32;
    }
    profMark("eig fractional: S C_o");
    if (first) fr_rest = 0.0f;
    if (fr_rest > (fp32 ? 1.0e-3f : 1.0e-7f)) {
        // R holds S C_o (e - G_oo), which an overlap of C_v and C_o would turn into angles: another fixed point. C_v <- C_v - C_o (C_v^T S C_o)^T
        k_d2f<<<blocks(nm), b, 0, stream>>>(X, D, nm);
        if (!ok(cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, m, n, &onef, Cvf, n, D, n, &zerof, theta, nv))
            || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, nv, m, &monef, Cof, n, theta, nv, &onef, Cvf, n))) return refuse("C_v");
        fr_rest = 0.0f;
        profMark("eig fractional: C_v orthogonal to C_o");
    }
    k_pseudo_coldot<double><<<m, b, b * sizeof(double), stream>>>(Co, T, n, dPsG.ptr);
    k_pseudo_residual<<<blocks(nm), b, 0, stream>>>(T, X, dPsG.ptr, D, n, nm);
    if (!ok(cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, nv, m, n, &onef, Cvf, n, D, n, &zerof, theta, nv))
        || !ok(cublasSgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, m, na, n, &onef, Cof, n, D + to, n, &zerof, dLf.ptr, m))) return refuse("projections");
    std::vector<float> W(static_cast<size_t>(m) * na);
    std::vector<double> e(m);
    dLf.download(W.data(), m * na, stream);
    dPsG.download(e.data(), m, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    profMark("eig fractional: residual");

    // active orbitals: eigenvectors U of their block of F, occupations of the new energies
    std::vector<double> G(static_cast<size_t>(na) * na), U, ea;
    for (int j = 0; j < na; ++j)
        for (int i = 0; i < na; ++i)
            G[i + static_cast<size_t>(j) * na] = (i == j ? e[mc + i] : 0.0)
                + 0.5 * (static_cast<double>(W[mc + i + static_cast<size_t>(j) * m]) + W[mc + j + static_cast<size_t>(i) * m]);
    if (!jacobiEigen(na, G, U, ea)) return refuse("active block");
    std::copy(ea.begin(), ea.end(), e.begin() + mc);
    if (cudaMemcpyAsync(dPsG.ptr, e.data(), sizeof(double) * m, cudaMemcpyHostToDevice, stream) != cudaSuccess || !copy(dEps.ptr, dPsG.ptr, n)) return -1;
    try { dOccA.ensure(n); dOccB.ensure(n); } catch (...) { return refuse("memory"); }
    k_occupations_uhf<<<1, b, 2 * b * sizeof(double), stream>>>(dEps.ptr, dOcc.ptr, dOccA.ptr, dOccB.ptr, n,
        loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB, loop_nalpha, loop_nbeta, dOccNcol.ptr);
    int ncol = 0;
    dOcc.download(occ.data(), n, stream);
    dOccNcol.download(&ncol, 1, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    if (ncol > m || ncol <= mc || !(*std::min_element(occ.begin(), occ.begin() + mc) > 2.0 - 1.0e-12)
        || !(*std::min_element(fr_ev.begin(), fr_ev.end()) > e[ncol - 1])) return refuse("occupations outside the division");
    int full = mc;
    while (full < m && occ[full] > 2.0 - 1.0e-12) ++full;
    std::vector<float> Uf(U.begin(), U.end()), Tc(static_cast<size_t>(mc) * na, 0.0f);
    float top = 0.0f;
    for (int j = full - mc; j < na; ++j)
        for (int k = 0; k < na; ++k) {
            const float u = Uf[k + static_cast<size_t>(j) * na];
            for (int i = 0; i < mc; ++i) Tc[i + static_cast<size_t>(j) * mc] += W[i + static_cast<size_t>(k) * m] * u;
        }
    for (int j = full - mc; j < na; ++j)
        for (int i = 0; i < mc; ++i) {
            float& x = Tc[i + static_cast<size_t>(j) * mc];
            x = -x / static_cast<float>(e[i] - e[mc + j]);
            top = std::max(top, std::fabs(x));
        }
    dFrU.upload(U.data(), na * na, stream);
    dFrUf.upload(Uf.data(), na * na, stream);
    dFrTc.upload(Tc.data(), mc * na, stream);
    profMark("eig fractional: active orbitals (host)");
    if (!ok(cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, na, na, &one, Co + to, n, dFrU.ptr, na, &zero, B, n)) || !copy(Co + to, B, nma)
        || !ok(cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, na, na, &one, X + to, n, dFrU.ptr, na, &zero, B, n)) || !copy(X + to, B, nma)
        || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, nv, na, na, &onef, theta + static_cast<size_t>(nv) * mc, nv, dFrUf.ptr, na, &zerof, dLf.ptr, nv))
        || !copy(theta + static_cast<size_t>(nv) * mc, dLf.ptr, static_cast<size_t>(nv) * na)) return refuse("rotation of the active orbitals");
    k_d2f<<<blocks(nma), b, 0, stream>>>(Co + to, Cof + to, nma);
    if (ncol < m && cudaMemsetAsync(theta + static_cast<size_t>(nv) * ncol, 0, sizeof(float) * nv * static_cast<size_t>(m - ncol), stream) != cudaSuccess) return -1;
    dPsMax.zero(1, stream);
    k_pseudo_theta<float><<<1024, b, 0, stream>>>(theta, dPsG.ptr, m, nv, dPsMax.ptr);
    unsigned int maxbits = 0u;
    dPsMax.download(&maxbits, 1, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    float largest = 0.0f;
    std::memcpy(&largest, &maxbits, sizeof(float));
    largest = std::max(largest, top);
    if (trace) fprintf(stderr, "PSTRACE fractional step: core %d m %d full %d ncol %d, largest angle %.3g\n", mc, m, full, ncol, static_cast<double>(largest));
    if (!(largest <= 0.05f)) return refuse("angle");
    fr_rest += largest * largest;

    // D = C_v theta + C_o A, A = [0 Tc; -Tc^T 0]; K = C_o^T S C_o - 1 + theta^T theta + A^T A; C_o <- C_o + D - C_o (K/2 - 3/8 K^2)
    float *Kf = dLf.ptr, *Q = dCf.ptr;
    if (!ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, m, nv, &onef, Cvf, n, theta, nv, &zerof, D, n))
        || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, na, mc, &onef, Cof, n, dFrTc.ptr, mc, &onef, D + to, n))
        || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, mc, na, &monef, Cof + to, n, dFrTc.ptr, mc, &onef, D, n))
        || !ok(cublasSsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, m, nv, &onef, theta, nv, &zerof, Kf, m))
        || !ok(cublasSsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, mc, na, &onef, dFrTc.ptr, mc, &onef, Kf, m))
        || !ok(cublasSsyrk(cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T, na, mc, &onef, dFrTc.ptr, mc, &onef, Kf + mc + static_cast<size_t>(m) * mc, m))
        || !ok(syclrtDgemmtUpper(cublas, m, n, Co, n, X, n, B, m))) return refuse("rotation");
    k_add_f2d<<<blocks(mm), b, 0, stream>>>(Kf, B, mm);
    dPsMax.zero(1, stream);
    k_pseudo_gram_error<<<m, b, b * sizeof(double), stream>>>(B, Kf, m, dPsMax.ptr);
    dPsMax.download(&maxbits, 1, stream);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    std::memcpy(&largest, &maxbits, sizeof(float));
    if (!(largest < 0.1f)) return refuse("overlap");
    const float c2 = -0.375f;
    k_pseudo_half<<<blocks(mm), b, 0, stream>>>(Kf, Q, 0.5f, mm);
    if (!ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, m, m, m, &c2, Kf, m, Kf, m, &onef, Q, m))
        || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, m, m, &monef, Cof, n, Q, m, &onef, D, n))
        || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, nv, m, &monef, Cof, n, theta, nv, &onef, Cvf, n))) return refuse("orthonormalisation");
    if (!overlapF(n, Q) || !ok(cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, m, n, &onef, Q, n, D, n, &zerof, Kf, n))) return refuse("S C after the rotation");
    k_add_f2d<<<blocks(nm), b, 0, stream>>>(Kf, X, nm);
    k_add_f2d<<<blocks(nm), b, 0, stream>>>(D, Co, nm);
    k_d2f<<<blocks(nm), b, 0, stream>>>(Co, Cof, nm);
    if (cudaGetLastError() != cudaSuccess) return refuse("kernel");
    profMark("eig fractional: rotation");
    // hand over: F is overwritten only here
    if (!copy(dC.ptr, Co, nm)) return -1;
    k_f2d<<<blocks(static_cast<size_t>(n) * nv), b, 0, stream>>>(Cvf, dC.ptr + nm, static_cast<size_t>(n) * nv);
    if (cudaGetLastError() != cudaSuccess) return -1;
    fr_full = full;
    c_exact_eigenvectors = false;
    return 1;
}

bool XtbGpuContext::Impl::storePotentials(int n)
{
    const int nat = basis_is_gfn2 ? loop_nat : 0;
    if (dVao.n < n || (nat > 0 && (dVdp.n < 3 * nat || dVqp.n < 6 * nat))) return false;
    try { dFcV.ensure(n + 9 * nat); } catch (...) { return false; }
    const auto copy = [&](double* to, const double* from, int m) {
        return m == 0 || cudaMemcpyAsync(to, from, sizeof(double) * m, cudaMemcpyDeviceToDevice, stream) == cudaSuccess;
    };
    return copy(dFcV.ptr, dVao.ptr, n) && copy(dFcV.ptr + n, dVdp.ptr, 3 * nat) && copy(dFcV.ptr + n + 3 * nat, dVqp.ptr, 6 * nat);
}

/// F C_o for the current potentials from the product of the last FP64 step, nullptr if there is none (Claude Generated, Dec 2026).
/// The rounding of the FP32 product is relative to max|v_new - v|, about 1e-5 Eh after a converged SCF.
const double* XtbGpuContext::fockTimesC(int n, int no, bool multipole)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    double* T = I.dFcT.ptr ? I.dFcT.ptr : I.dPsT64.ptr;
    const size_t nn = static_cast<size_t>(n) * n, nocc = static_cast<size_t>(n) * no;
    const int nat = multipole ? I.loop_nat : 0, m = n + 9 * nat;
    if (!I.fc_valid || !T || multipole != I.basis_is_gfn2 || no != I.loop_nocc_pairs || I.dFcV.n < m || I.dVao.n < n
        || (nat > 0 && (I.dVdp.n < 3 * nat || I.dVqp.n < 6 * nat)))
        return nullptr;
    I.fc_valid = false;
    std::vector<double> a(m), v(m);
    I.dFcV.download(a.data(), m, stream);
    I.dVao.download(v.data(), n, stream);
    I.dVdp.download(v.data() + n, 3 * nat, stream);
    I.dVqp.download(v.data() + n + 3 * nat, 6 * nat, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return nullptr;
    double dmax = 0.0;
    for (int k = 0; k < m; ++k) { v[k] -= a[k]; dmax = std::max(dmax, std::fabs(v[k])); }
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE F C_o of the last step used again, max|dv| %.3g\n", dmax);
    if (!(dmax < 1.0e-2)) return nullptr;
    if (dmax == 0.0) return T;

    const int b = 256;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    const float onef = 1.0f, zerof = 0.0f;
    CudaBuffer<double> dF, H, vao, vdp, vqp;
    CudaBuffer<float> Ff, Cf, D;
    CudaBuffer<double>& H0 = I.sparse ? I.dSpH0 : I.dH0;
    try {
        const int nh = I.sparse ? I.sp_nnz : static_cast<int>(nn);
        dF.ensure(nn);
        H.ensure(nh);
        H.zero(nh, stream);
        vao.upload(v.data(), n, stream);
        vdp.upload(v.data() + n, 3 * nat, stream);
        vqp.upload(v.data() + n + 3 * nat, 6 * nat, stream);
        // the Fock kernels with H0 = 0 and the differences, written to dF
        const auto exchange = [&] {
            std::swap(I.dC, dF); std::swap(H0, H); std::swap(I.dVao, vao);
            if (nat > 0) { std::swap(I.dVdp, vdp); std::swap(I.dVqp, vqp); }
        };
        exchange();
        const bool ok = buildFockIntoC(n, multipole);
        exchange();
        if (!ok) return nullptr;
        Ff.ensure(nn);
        k_d2f<<<blocks(nn), b, 0, stream>>>(dF.ptr, Ff.ptr, nn);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return nullptr;
        dF.free(); H.free();
        Cf.ensure(nocc);
        D.ensure(nocc);
    } catch (...) { return nullptr; }
    k_d2f<<<blocks(nocc), b, 0, stream>>>(I.dC.ptr, Cf.ptr, nocc);
    PRODUCT_SCOPE(P_CORRECT64);
    if (!I.patternTimes(n, no, Ff.ptr, Cf.ptr, D.ptr))
        return nullptr;
    k_add_f2d<<<blocks(nocc), b, 0, stream>>>(D.ptr, T, nocc);
    return cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess ? T : nullptr;
}

bool XtbGpuContext::Impl::scaleByGoo(const double* C, const double* G, double* Cw, int n, int no)
{
    const size_t nc = static_cast<size_t>(n) * no, ng = static_cast<size_t>(no) * no;
    const int b = 256;
    const float onef = 1.0f, zerof = 0.0f;
    if (!pseudo_occ64) {   // tight SCF threshold: the FP32 part would limit the gradient to about 1e-8 Eh/A
        const double two = 2.0, zero = 0.0;
        return cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &two, C, n, G, no, &zero, Cw, n) == CUBLAS_STATUS_SUCCESS;
    }
    CudaBuffer<double> d;
    CudaBuffer<float> O, Cf, D;
    try {
        d.ensure(no); O.ensure(static_cast<int>(ng)); Cf.ensure(static_cast<int>(nc)); D.ensure(static_cast<int>(nc));
    } catch (...) { return false; }
    k_split_diag2<<<static_cast<int>((ng + b - 1) / b), b, 0, stream>>>(G, d.ptr, O.ptr, no, ng);
    k_d2f<<<static_cast<int>((nc + b - 1) / b), b, 0, stream>>>(C, Cf.ptr, nc);
    if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &onef, Cf.ptr, n, O.ptr, no, &zerof, D.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return false;
    k_scale_add_f2d<<<static_cast<int>((nc + b - 1) / b), b, 0, stream>>>(C, d.ptr, D.ptr, Cw, n, nc);
    return cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess;
}
#endif

#if XTB_CARD_STEPS
// O = 2 G without its diagonal, full matrix from the upper triangle of G (Claude Generated, Dec 2026).
__global__ void k_offdiag2_f(const float* __restrict__ G, float* __restrict__ O, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const size_t i = e % n, j = e / n;
    O[e] = i == j ? 0.0f : 2.0f * (i < j ? G[e] : G[j + i * n]);
}

// A = C diag(2 g - s) + D in FP32 (Claude Generated, Dec 2026).
__global__ void k_scale_shift_add_f(const float* __restrict__ C, const double* __restrict__ g, double s, const float* __restrict__ D,
                                    float* __restrict__ A, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) A[e] = C[e] * static_cast<float>(2.0 * g[e / n] - s) + D[e];
}

// W = T (lower triangle, mirrored) + c P (Claude Generated, Dec 2026).
__global__ void k_w_from_lower_f(const float* __restrict__ T, const double* __restrict__ P, double c, double* __restrict__ W, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y * blockDim.y + threadIdx.y;
    if (i >= n || j > i) return;
    const size_t e = i + static_cast<size_t>(j) * n;
    const double v = T[e] + c * P[e];
    W[e] = v;
    W[j + static_cast<size_t>(i) * n] = v;
}

/**
 * Energy-weighted density after a pseudo-diagonalisation step with FP32 products (Claude Generated, Dec 2026).
 *     W = 2 C G C^T = C (2 G - s) C^T + (s/2) P,   G = C^T T,  T = F C,  P = 2 C C^T
 * s = twice the mean occupied orbital energy: the part s/2 P is FP64, the rest is smaller and FP32. The diagonal of G is summed in
 * FP64. Only at the default SCF threshold (pseudo_occ64), as scaleByGoo.
 */
bool XtbGpuContext::Impl::weightedDensityF(int n, int no, const double* C, const double* T, double s, bool pattern)
{
    const size_t nc = static_cast<size_t>(n) * no, ng = static_cast<size_t>(no) * no;
    const int b = 256;
    const float one = 1.0f, zero = 0.0f;
    auto blocks = [b](size_t len) { return static_cast<int>((len + b - 1) / b); };
    CudaBuffer<double> g;
    CudaBuffer<float> G, O, Tf;
    try {
        g.ensure(no); G.ensure(static_cast<int>(ng)); O.ensure(static_cast<int>(ng)); Tf.ensure(static_cast<int>(nc));
        dDbCf.ensure(static_cast<int>(nc)); dDbCwf.ensure(static_cast<int>(nc));
        if (!pattern) dDbTf.ensure(n * n);
    } catch (...) { return false; }
    PRODUCT_SCOPE(P_W);
    k_pseudo_coldot<double><<<no, b, b * sizeof(double), stream>>>(C, T, n, g.ptr);
    k_d2f<<<blocks(nc), b, 0, stream>>>(C, dDbCf.ptr, nc);
    k_d2f<<<blocks(nc), b, 0, stream>>>(T, Tf.ptr, nc);
    if (syclrtSgemmtUpperTN(cublas, no, n, dDbCf.ptr, n, Tf.ptr, n, G.ptr, no) != CUBLAS_STATUS_SUCCESS) return false;
    k_offdiag2_f<<<blocks(ng), b, 0, stream>>>(G.ptr, O.ptr, no, ng);
    if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &one, dDbCf.ptr, n, O.ptr, no, &zero, Tf.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return false;
    k_scale_shift_add_f<<<blocks(nc), b, 0, stream>>>(dDbCf.ptr, g.ptr, s, Tf.ptr, dDbCwf.ptr, n, nc);
    profMark("grad: W from G_oo (after a pseudo-diagonalisation step)");
    const double c = 0.5 * s;
    if (pattern) {
        if (!densityPatternBlocks(n, no, dSpW.ptr, true, /*converted=*/true)
            || cublasDaxpy(cublas, sp_nnz, &c, dSpP.ptr, 1, dSpW.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
    } else {
        if (syclrtSgemmtLowerNT(cublas, n, no, dDbCwf.ptr, n, dDbCf.ptr, n, dDbTf.ptr, n) != CUBLAS_STATUS_SUCCESS) return false;
        k_w_from_lower_f<<<grid_for_square(n), dim3(16, 16), 0, stream>>>(dDbTf.ptr, dP.ptr, c, dW.ptr, n);
    }
    const bool good = cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess;
    dDbCf.free(); dDbCwf.free(); dDbTf.free();
    return good;
}
#endif

int XtbGpuContext::Impl::pseudoDiagStep64(int n)
{
    const int no = loop_nocc_pairs, nv = n - no;
    if (no <= 0 || nv <= 0) return 0;
    const size_t nn = static_cast<size_t>(n) * n;
#if XTB_CARD_STEPS
    const int occ = pseudoDiagStepOcc64(n);
    if (occ == 1) return 1;
    if (occ == -2) return -1;
    if (occ < 0) { cprev_valid = cprev64_valid = false; return 0; }   // F is intact: full solve
    if (cprev64_occ_only) { cprev64_occ_only = false; cprev64_valid = false; }
    if (!cprev64_valid && !cprev_valid) return 0;
    dPsB64.free();
#endif
    // The FP32 scratch is idle in an FP64 step; release it before the FP64 buffers grow.
    dCf.free(); dLf.free(); dPsT.free(); dPsGov.free(); dPsWork.free();
    try {
        dCprev64.ensure(static_cast<int>(nn));
        dPsT64.ensure(static_cast<int>(nn));
        dPsGov64.ensure(static_cast<int>(static_cast<size_t>(nv) * no));
        dPsG.ensure(n);
        dPsStats.ensure(2);
        dPsMax.ensure(1);
    } catch (...) { return 0; }
    const int b = 256;
    const int gnn = static_cast<int>((nn + b - 1) / b);
    if (!cprev64_valid) {   // start from the FP32 eigenvectors of the previous step
        k_f2d<<<gnn, b, 0, stream>>>(dCprev32.ptr, dCprev64.ptr, nn);
        if (cudaGetLastError() != cudaSuccess) return 0;
        cprev64_valid = true;
    }
    if (!ensureFactor(n)) return 0;
    // M aliases F (dC): F is only read in step 1; C is copied back into dC afterwards.
    const int rc = pseudoRotateOrthonormalise<double>(n, no, dC.ptr, dL.ptr, dCprev64.ptr, dPsT64.ptr,
                                                      dPsGov64.ptr, dC.ptr, dPsWork64, dPsG.ptr, "eig FP64 pseudo: ");
    // rc < 0: F (dC) may already hold the Gram matrix - no silent fallback to a full solve on it.
    if (rc < 0) { cprev64_valid = false; return -1; }
    if (rc != 1) return 0;
    if (cudaMemcpyAsync(dC.ptr, dCprev64.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
        || cudaMemcpyAsync(dEps.ptr, dPsG.ptr, sizeof(double) * n, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return -1;
    // The FP32 copy follows, so a later FP32 step starts from these vectors.
    if (!dCprev32.empty() && dCprev32.n >= static_cast<int>(nn)) {
        k_d2f<<<gnn, b, 0, stream>>>(dCprev64.ptr, dCprev32.ptr, nn);
        cprev_valid = cudaGetLastError() == cudaSuccess;
    }
    c_exact_eigenvectors = false;
    return 1;
}

// ---------------------------------------------------------------------------------------------------------------------
// A1r (Claude Generated, Nov 2026, WP-PERIODIC-XTB): iterative refinement of the generalized eigenproblem F C = S C eps.
// Ogita and Aishima, Japan J. Indust. Appl. Math. 35, 1007 (2018) ("RefSyEv"), generalized form: for an approximate
// S-orthonormal X, T = X^T F X and M = X^T S X (R = I - M) give lam_i = T_ii / M_ii and the first-order correction
// X <- X (I + E), E_ii = R_ii / 2, E_ij = (T_ij + lam_j R_ij) / (lam_j - lam_i). Eigenvalues closer than dc (a cluster)
// are first rotated by the exact eigenvectors Z of the small pencil (T_cc, M_cc) (the cluster variant of the paper),
// E inside a cluster is R / 2. The convergence is quadratic; from an FP32 start two updates reach the FP64 level for
// the 432 H2O box (scratchpad benchmark eig/bench4.cu). The FP64 GEMMs run with the cuBLAS fixed-point emulation
// (CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH, dynamic mantissa: FP64 accuracy, integer tensor cores, deterministic).
// ---------------------------------------------------------------------------------------------------------------------
namespace {
std::string fmt_device(const std::string& name, int ma, int mi, int ratio, int sms, bool emu)
{
    char buf[256];
    std::snprintf(buf, sizeof(buf), "%s (cc %d.%d, FP32:FP64 %d:1, %d SMs, FP64 emulation %s)", name.c_str(), ma, mi,
                  ratio, sms, emu ? "yes" : "no");
    return buf;
}
// lam_i = T_ii / M_ii
__global__ void k_rf_lam(const double* __restrict__ T, const double* __restrict__ M, double* __restrict__ lam, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) lam[i] = T[i + static_cast<size_t>(i) * n] / M[i + static_cast<size_t>(i) * n];
}
// out[0] = max_{i != j} |T_ij|, out[1] = max |delta_ij - M_ij|; non-negative doubles compare like their bit patterns,
// so the atomicMax result is independent of the order (deterministic).
__global__ void k_rf_offmax(const double* __restrict__ T, const double* __restrict__ M, unsigned long long* out, int n)
{
    __shared__ double s_t[256], s_r[256];
    const size_t nn = static_cast<size_t>(n) * n;
    double mt = 0.0, mr = 0.0;
    for (size_t idx = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x; idx < nn;
         idx += static_cast<size_t>(gridDim.x) * blockDim.x) {
        const int i = static_cast<int>(idx % n), j = static_cast<int>(idx / n);
        if (i != j) mt = fmax(mt, fabs(T[idx]));
        mr = fmax(mr, fabs((i == j ? 1.0 : 0.0) - M[idx]));
    }
    s_t[threadIdx.x] = mt; s_r[threadIdx.x] = mr;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) {
            s_t[threadIdx.x] = fmax(s_t[threadIdx.x], s_t[threadIdx.x + s]);
            s_r[threadIdx.x] = fmax(s_r[threadIdx.x], s_r[threadIdx.x + s]);
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        atomicMax(&out[0], static_cast<unsigned long long>(__double_as_longlong(s_t[0])));
        atomicMax(&out[1], static_cast<unsigned long long>(__double_as_longlong(s_r[0])));
    }
}
// packed cluster blocks: dst[e] = A[src[e]]
__global__ void k_rf_gather(const double* __restrict__ T, const double* __restrict__ M, const int* __restrict__ src,
                            double* __restrict__ bt, double* __restrict__ bm, int ne)
{
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e < ne) { bt[e] = T[src[e]]; bm[e] = M[src[e]]; }
}
// G = A Zblk (column pass; columns outside a cluster are copied)
__global__ void k_rf_col(const double* __restrict__ A, double* __restrict__ G, const int* __restrict__ b0a,
                         const int* __restrict__ ka, const int* __restrict__ zoff, const double* __restrict__ Z, int n)
{
    const size_t idx = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (idx >= static_cast<size_t>(n) * n) return;
    const int i = static_cast<int>(idx % n), j = static_cast<int>(idx / n);
    const int k = ka[j];
    if (k <= 1) { G[idx] = A[idx]; return; }
    const int b0 = b0a[j], q = j - b0;
    const double* z = Z + zoff[j];
    double s = 0.0;
    for (int p = 0; p < k; ++p) s += A[i + static_cast<size_t>(b0 + p) * n] * z[p + q * k];
    G[idx] = s;
}
// A = Zblk^T G (trans = 1) or Zblk G (trans = 0) (row pass; rows outside a cluster are copied)
__global__ void k_rf_row(const double* __restrict__ G, double* __restrict__ A, const int* __restrict__ b0a,
                         const int* __restrict__ ka, const int* __restrict__ zoff, const double* __restrict__ Z, int n,
                         int trans)
{
    const size_t idx = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (idx >= static_cast<size_t>(n) * n) return;
    const int i = static_cast<int>(idx % n), j = static_cast<int>(idx / n);
    const int k = ka[i];
    if (k <= 1) { A[idx] = G[idx]; return; }
    const int b0 = b0a[i], q = i - b0;
    const double* z = Z + zoff[i];
    double s = 0.0;
    for (int p = 0; p < k; ++p)
        s += (trans ? z[p + q * k] : z[q + p * k]) * G[(b0 + p) + static_cast<size_t>(j) * n];
    A[idx] = s;
}
// G = I + E (Ogita-Aishima correction; inside a cluster E = R / 2)
__global__ void k_rf_E(const double* __restrict__ T, const double* __restrict__ M, const int* __restrict__ cid,
                       double* __restrict__ G, int n)
{
    const size_t idx = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (idx >= static_cast<size_t>(n) * n) return;
    const int i = static_cast<int>(idx % n), j = static_cast<int>(idx / n);
    const double R = (i == j ? 1.0 : 0.0) - M[idx];
    double e;
    if (i == j || cid[i] == cid[j]) {
        e = 0.5 * R;
    } else {
        const double li = T[i + static_cast<size_t>(i) * n] / M[i + static_cast<size_t>(i) * n];
        const double lj = T[j + static_cast<size_t>(j) * n] / M[j + static_cast<size_t>(j) * n];
        e = (T[idx] + lj * R) / (lj - li);
    }
    G[idx] = (i == j ? 1.0 : 0.0) + e;
}
// G = I + R / 2 = 1.5 I - 0.5 M (final orthonormalisation step)
__global__ void k_rf_orth(const double* __restrict__ M, double* __restrict__ G, int n)
{
    const size_t idx = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (idx >= static_cast<size_t>(n) * n) return;
    const int i = static_cast<int>(idx % n), j = static_cast<int>(idx / n);
    G[idx] = (i == j ? 1.5 : 0.0) - 0.5 * M[idx];
}

// Small generalized symmetric eigenproblem A z = mu B z (k x k, column-major, B SPD): Cholesky B = L L^T, cyclic
// Jacobi on L^-1 A L^-T, Z = L^-T V (B-orthonormal), mu ascending. Deterministic. False on a non-SPD B.
bool smallGeneralizedEigen(int k, std::vector<double> A, std::vector<double> B, double* Z)
{
    auto a = [&](int i, int j) -> double& { return A[i + static_cast<size_t>(j) * k]; };
    auto b = [&](int i, int j) -> double& { return B[i + static_cast<size_t>(j) * k]; };
    for (int j = 0; j < k; ++j) {   // Cholesky, lower triangle of B
        double d = b(j, j);
        for (int p = 0; p < j; ++p) d -= b(j, p) * b(j, p);
        if (!(d > 0.0)) return false;
        b(j, j) = std::sqrt(d);
        for (int i = j + 1; i < k; ++i) {
            double s = b(i, j);
            for (int p = 0; p < j; ++p) s -= b(i, p) * b(j, p);
            b(i, j) = s / b(j, j);
        }
    }
    for (int j = 0; j < k; ++j)   // A <- L^-1 A (columns)
        for (int i = 0; i < k; ++i) {
            double s = a(i, j);
            for (int p = 0; p < i; ++p) s -= b(i, p) * a(p, j);
            a(i, j) = s / b(i, i);
        }
    for (int i = 0; i < k; ++i)   // A <- A L^-T (rows)
        for (int j = 0; j < k; ++j) {
            double s = a(i, j);
            for (int p = 0; p < j; ++p) s -= a(i, p) * b(j, p);
            a(i, j) = s / b(j, j);
        }
    for (int j = 0; j < k; ++j)
        for (int i = j + 1; i < k; ++i) { const double s = 0.5 * (a(i, j) + a(j, i)); a(i, j) = s; a(j, i) = s; }
    std::vector<double> V(static_cast<size_t>(k) * k, 0.0);
    for (int i = 0; i < k; ++i) V[i + static_cast<size_t>(i) * k] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0, diag = 0.0;
        for (int j = 0; j < k; ++j) { diag += a(j, j) * a(j, j); for (int i = 0; i < j; ++i) off += a(i, j) * a(i, j); }
        if (off <= 1e-34 * diag || off == 0.0) break;
        for (int p = 0; p < k; ++p)
            for (int q = p + 1; q < k; ++q) {
                const double apq = a(p, q);
                if (apq == 0.0) continue;
                const double theta = (a(q, q) - a(p, p)) / (2.0 * apq);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int r = 0; r < k; ++r) {   // columns p, q
                    const double arp = a(r, p), arq = a(r, q);
                    a(r, p) = c * arp - s * arq; a(r, q) = s * arp + c * arq;
                }
                for (int r = 0; r < k; ++r) {   // rows p, q
                    const double apr = a(p, r), aqr = a(q, r);
                    a(p, r) = c * apr - s * aqr; a(q, r) = s * apr + c * aqr;
                }
                for (int r = 0; r < k; ++r) {
                    const double vrp = V[r + static_cast<size_t>(p) * k], vrq = V[r + static_cast<size_t>(q) * k];
                    V[r + static_cast<size_t>(p) * k] = c * vrp - s * vrq;
                    V[r + static_cast<size_t>(q) * k] = s * vrp + c * vrq;
                }
            }
    }
    std::vector<int> ord(k);
    for (int i = 0; i < k; ++i) ord[i] = i;
    std::stable_sort(ord.begin(), ord.end(), [&](int x, int y) { return a(x, x) < a(y, y); });
    for (int c = 0; c < k; ++c) {   // Z(:, c) = L^-T V(:, ord[c])
        const double* v = &V[static_cast<size_t>(ord[c]) * k];
        for (int i = k - 1; i >= 0; --i) {
            double s = v[i];
            for (int p = i + 1; p < k; ++p) s -= b(p, i) * Z[p + static_cast<size_t>(c) * k];
            Z[i + static_cast<size_t>(c) * k] = s / b(i, i);
        }
    }
    return true;
}
} // namespace

int XtbGpuContext::Impl::refineEigenFP64(int n)
{
#if defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
    const size_t nn = static_cast<size_t>(n) * n;
    if (n < 2 || dS.n < static_cast<int>(nn) || dL.n < static_cast<int>(nn) || dC.n < static_cast<int>(nn))
        return 0;
    try {
        for (CudaBuffer<double>* b : { &dRfX, &dRfY, &dRfT, &dRfM, &dRfG }) b->ensure(static_cast<int>(nn));
        dRfXf.ensure(static_cast<int>(nn)); dRfLf.ensure(static_cast<int>(nn)); dRfEpsf.ensure(n);
        dRfLam.ensure(n); dRfMax.ensure(2);
        dRfColB0.ensure(n); dRfColK.ensure(n); dRfColZoff.ensure(n); dRfCid.ensure(n);
    } catch (...) { return 0; }
    const int b = 256;
    const int gnn = static_cast<int>((nn + b - 1) / b);
    // 1. FP32 start: reduce, ssyevd, back-transform (the FP32 branch of eigensolveResidentFockFull).
    k_d2f<<<gnn, b, 0, stream>>>(dC.ptr, dRfXf.ptr, nn);
    k_d2f<<<gnn, b, 0, stream>>>(dL.ptr, dRfLf.ptr, nn);
    if (cudaGetLastError() != cudaSuccess) return 0;
    const float onef = 1.0f;
    if (cublasStrsm(cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, &onef,
                    dRfLf.ptr, n, dRfXf.ptr, n) != CUBLAS_STATUS_SUCCESS
        || cublasStrsm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, n, &onef,
                       dRfLf.ptr, n, dRfXf.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return 0;
    int lwf = 0;
    if (cusolverDnSsyevd_bufferSize(cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, n, dRfXf.ptr, n,
                                    dRfEpsf.ptr, &lwf) != CUSOLVER_STATUS_SUCCESS)
        return 0;
    if (rf_lwork_f32 < lwf) {
        try { dRfWorkf.alloc(lwf > 0 ? lwf : 1); } catch (...) { return 0; }
        rf_lwork_f32 = lwf;
    }
    if (cusolverDnSsyevd(cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, n, dRfXf.ptr, n, dRfEpsf.ptr,
                         dRfWorkf.ptr, rf_lwork_f32, dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
        return 0;
    if (cublasStrsm(cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, &onef,
                    dRfLf.ptr, n, dRfXf.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return 0;
    k_f2d<<<gnn, b, 0, stream>>>(dRfXf.ptr, dRfX.ptr, nn);
    int info = 0;
    if (cudaGetLastError() != cudaSuccess
        || cudaMemcpyAsync(&info, dInfo.ptr, sizeof(int), cudaMemcpyDeviceToHost, stream) != cudaSuccess
        || cudaStreamSynchronize(stream) != cudaSuccess || info != 0)
        return 0;
    profMark("eig FP64 refine: FP32 start");

    // 2. FP64 GEMMs by fixed-point emulation; the math mode is restored on every exit.
    struct MathScope {
        cublasHandle_t h; bool ok;
        explicit MathScope(cublasHandle_t hh) : h(hh)
        {
            ok = cublasSetMathMode(h, CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH) == CUBLAS_STATUS_SUCCESS
                && cublasSetEmulationStrategy(h, CUBLAS_EMULATION_STRATEGY_EAGER) == CUBLAS_STATUS_SUCCESS;
        }
        ~MathScope()
        {
            cublasSetEmulationStrategy(h, CUBLAS_EMULATION_STRATEGY_DEFAULT);
            cublasSetMathMode(h, CUBLAS_DEFAULT_MATH);
        }
    } math(cublas);
    if (!math.ok) return 0;
    const double one = 1.0, zero = 0.0;
    double* X = dRfX.ptr;
    double* Y = dRfY.ptr;
    std::vector<double> lam(n);
    unsigned long long hmax[2] = { 0, 0 };
    double t_off = 0.0, r_max = 0.0, l_max = 0.0;
    // T = X^T F X, M = X^T S X, lam, max|T_off|, max|R|
    auto pass = [&]() -> bool {
        if (cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, dC.ptr, n, X, n, &zero, Y, n) != CUBLAS_STATUS_SUCCESS
            || cublasDgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, n, n, n, &one, X, n, Y, n, &zero, dRfT.ptr, n) != CUBLAS_STATUS_SUCCESS
            || cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, dS.ptr, n, X, n, &zero, Y, n) != CUBLAS_STATUS_SUCCESS
            || cublasDgemm(cublas, CUBLAS_OP_T, CUBLAS_OP_N, n, n, n, &one, X, n, Y, n, &zero, dRfM.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
        k_rf_lam<<<(n + b - 1) / b, b, 0, stream>>>(dRfT.ptr, dRfM.ptr, dRfLam.ptr, n);
        if (cudaMemsetAsync(dRfMax.ptr, 0, 2 * sizeof(double), stream) != cudaSuccess) return false;
        k_rf_offmax<<<std::min(gnn, 1024), b, 0, stream>>>(dRfT.ptr, dRfM.ptr,
                                                            reinterpret_cast<unsigned long long*>(dRfMax.ptr), n);
        if (cudaGetLastError() != cudaSuccess
            || cudaMemcpyAsync(lam.data(), dRfLam.ptr, sizeof(double) * n, cudaMemcpyDeviceToHost, stream) != cudaSuccess
            || cudaMemcpyAsync(hmax, dRfMax.ptr, 2 * sizeof(double), cudaMemcpyDeviceToHost, stream) != cudaSuccess
            || cudaStreamSynchronize(stream) != cudaSuccess)
            return false;
        std::memcpy(&t_off, &hmax[0], sizeof(double));
        std::memcpy(&r_max, &hmax[1], sizeof(double));
        l_max = 0.0;
        for (int i = 0; i < n; ++i) l_max = std::max(l_max, std::fabs(lam[i]));
        return std::isfinite(t_off) && std::isfinite(r_max) && std::isfinite(l_max);
    };
    // Acceptance (FP64 level): off-diagonal of X^T F X and of X^T S X - I below these, eigenvalues ascending.
    const double tol_r = 1e-10;
    static const bool rftrace = std::getenv("CURCUMA_EIG_REFINE_TRACE") != nullptr;
    // CURCUMA_EIG_REFINE_MAX_UPDATES=k (test switch, default 3): k = 0 never accepts and exercises the fallback.
    static const int max_updates = [] { const char* e = std::getenv("CURCUMA_EIG_REFINE_MAX_UPDATES"); return e && *e ? std::atoi(e) : 3; }();
    const int kmax_cap = 256;
    std::vector<int> colB0(n), colK(n), colZoff(n), cid(n), blkSrc;
    std::vector<double> blkT, blkM, Zp;
    bool accepted = false;
    for (int upd = 0; upd <= max_updates; ++upd) {
        if (!pass()) return 0;
        const double tt = 1e-11 * std::max(1.0, l_max);
        bool sorted = true;
        for (int i = 1; i < n && sorted; ++i) sorted = lam[i] >= lam[i - 1];
        if (rftrace)
            fprintf(stderr, "EIGREFINE pass %d: max|T_off| %.3e max|R| %.3e max|lam| %.3f sorted %d\n", upd, t_off, r_max,
                    l_max, sorted ? 1 : 0);
        if (t_off <= tt && r_max <= tol_r && sorted) { accepted = true; break; }
        if (upd == max_updates) break;
        // clusters of consecutive eigenvalues closer than dc
        const double dc = 100.0 * (t_off + l_max * r_max);   // |E_ij| <= 1e-2 outside the clusters
        blkSrc.clear(); Zp.clear();
        int nclust = 0, zoff = 0, ncl_idx = 0;
        for (int i = 0; i < n;) {
            int j = i + 1;
            while (j < n && lam[j] - lam[j - 1] <= dc) ++j;
            const int k = j - i;
            if (k > kmax_cap) return 0;
            for (int t = i; t < j; ++t) { colB0[t] = i; colK[t] = k; colZoff[t] = zoff; cid[t] = ncl_idx; }
            if (k > 1) {
                for (int q = 0; q < k; ++q)
                    for (int p = 0; p < k; ++p) blkSrc.push_back((i + p) + (i + q) * n);
                zoff += k * k; ++nclust;
            }
            ++ncl_idx;
            i = j;
        }
        try {
            dRfColB0.upload(colB0.data(), n); dRfColK.upload(colK.data(), n);
            dRfColZoff.upload(colZoff.data(), n); dRfCid.upload(cid.data(), n);
        } catch (...) { return 0; }
        if (nclust > 0) {
            const int ne = static_cast<int>(blkSrc.size());
            blkT.resize(ne); blkM.resize(ne); Zp.resize(ne);
            try {
                dRfBlkSrc.upload(blkSrc.data(), ne);
                dRfBlkT.ensure(ne); dRfBlkM.ensure(ne);
            } catch (...) { return 0; }
            k_rf_gather<<<(ne + b - 1) / b, b, 0, stream>>>(dRfT.ptr, dRfM.ptr, dRfBlkSrc.ptr, dRfBlkT.ptr, dRfBlkM.ptr, ne);
            if (cudaGetLastError() != cudaSuccess
                || cudaMemcpyAsync(blkT.data(), dRfBlkT.ptr, sizeof(double) * ne, cudaMemcpyDeviceToHost, stream) != cudaSuccess
                || cudaMemcpyAsync(blkM.data(), dRfBlkM.ptr, sizeof(double) * ne, cudaMemcpyDeviceToHost, stream) != cudaSuccess
                || cudaStreamSynchronize(stream) != cudaSuccess)
                return 0;
            for (int i = 0; i < n;) {
                const int k = colK[i];
                if (k > 1) {
                    const int o = colZoff[i];
                    std::vector<double> A(blkT.begin() + o, blkT.begin() + o + k * k), B(blkM.begin() + o, blkM.begin() + o + k * k);
                    for (int q = 0; q < k; ++q)   // symmetrise
                        for (int p = q + 1; p < k; ++p) {
                            const double sa = 0.5 * (A[p + q * k] + A[q + p * k]), sb = 0.5 * (B[p + q * k] + B[q + p * k]);
                            A[p + q * k] = A[q + p * k] = sa; B[p + q * k] = B[q + p * k] = sb;
                        }
                    if (!smallGeneralizedEigen(k, std::move(A), std::move(B), &Zp[o])) return 0;
                }
                i += k;
            }
            try { dRfZ.upload(Zp.data(), static_cast<int>(Zp.size())); } catch (...) { return 0; }
            // T <- Z^T T Z, M <- Z^T M Z (block-diagonal Z)
            k_rf_col<<<gnn, b, 0, stream>>>(dRfT.ptr, dRfG.ptr, dRfColB0.ptr, dRfColK.ptr, dRfColZoff.ptr, dRfZ.ptr, n);
            k_rf_row<<<gnn, b, 0, stream>>>(dRfG.ptr, dRfT.ptr, dRfColB0.ptr, dRfColK.ptr, dRfColZoff.ptr, dRfZ.ptr, n, 1);
            k_rf_col<<<gnn, b, 0, stream>>>(dRfM.ptr, dRfG.ptr, dRfColB0.ptr, dRfColK.ptr, dRfColZoff.ptr, dRfZ.ptr, n);
            k_rf_row<<<gnn, b, 0, stream>>>(dRfG.ptr, dRfM.ptr, dRfColB0.ptr, dRfColK.ptr, dRfColZoff.ptr, dRfZ.ptr, n, 1);
        }
        k_rf_E<<<gnn, b, 0, stream>>>(dRfT.ptr, dRfM.ptr, dRfCid.ptr, dRfG.ptr, n);
        double* H = dRfG.ptr;
        if (nclust > 0) {   // H = Z (I + E)
            k_rf_row<<<gnn, b, 0, stream>>>(dRfG.ptr, dRfT.ptr, dRfColB0.ptr, dRfColK.ptr, dRfColZoff.ptr, dRfZ.ptr, n, 0);
            H = dRfT.ptr;
        }
        if (cudaGetLastError() != cudaSuccess
            || cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, X, n, H, n, &zero, Y, n) != CUBLAS_STATUS_SUCCESS)
            return 0;
        std::swap(X, Y);
    }
    if (!accepted) { ++eig_refine_rejected; return 0; }
    // 3. orthonormalisation X <- X (I + R / 2), eigenvalues = the Rayleigh quotients of the accepted pass.
    k_rf_orth<<<gnn, b, 0, stream>>>(dRfM.ptr, dRfG.ptr, n);
    if (cudaGetLastError() != cudaSuccess
        || cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, X, n, dRfG.ptr, n, &zero, dC.ptr, n) != CUBLAS_STATUS_SUCCESS
        || cudaMemcpyAsync(dEps.ptr, dRfLam.ptr, sizeof(double) * n, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return -1;   // F in dC may be overwritten: no silent fallback on it
    ++eig_refine_taken;
    profMark("eig FP64 refine: refinement");
    return 1;
#else
    (void)n;
    return 0;
#endif
}

void XtbGpuContext::setEigenRefinement(bool on)
{
    if (m_impl) m_impl->eig_refine = on;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): strategy of the full FP64 solves of the periodic SCF, from the
// request ("auto", "fp64_direct", "fp32_refine", "emulated") and the device attributes only (deterministic, no timing
// probe). Measured on an RTX 5080 (cc 12.0, FP64 1:64) only; the other device classes follow the rule without a
// measurement. Returns the chosen code (0 fp64_direct, 1 fp32_refine, 2 emulated) or -1 for an unknown name.
int XtbGpuContext::selectEigenStrategy(const std::string& requested, std::string* reason)
{
    if (!m_impl || m_impl->device < 0) return -1;
    int ratio = 0, cc_major = 0, cc_minor = 0, sms = 0;
    cudaDeviceGetAttribute(&ratio, cudaDevAttrSingleToDoublePrecisionPerfRatio, m_impl->device);
    cudaDeviceGetAttribute(&cc_major, cudaDevAttrComputeCapabilityMajor, m_impl->device);
    cudaDeviceGetAttribute(&cc_minor, cudaDevAttrComputeCapabilityMinor, m_impl->device);
    cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, m_impl->device);
    bool emulation = false;   // cuBLAS FP64 fixed-point emulation accepted by the library for this handle
#if defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
    if (m_impl->cublas) {
        emulation = cublasSetMathMode(m_impl->cublas, CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH) == CUBLAS_STATUS_SUCCESS;
        cublasSetMathMode(m_impl->cublas, CUBLAS_DEFAULT_MATH);
    }
#endif
    const bool fast_fp64 = deviceHasFastFp64() || (ratio > 0 && ratio <= 4);
    const std::string dev = fmt_device(m_impl->name, cc_major, cc_minor, ratio, sms, emulation);
    int code = -1;
    std::string why;
    if (requested == "auto") {
        if (fast_fp64) {
            code = 0; why = "auto: FP64 rate high, native FP64 solve (not measured on such a device)";
        } else if (emulation && cc_major >= 12) {
            code = 1; why = "auto: FP64-weak device with cuBLAS FP64 emulation, FP32 solve + FP64 refinement (measured on RTX 5080 only)";
        } else {
            code = 0; why = "auto: no FP64 emulation assumed for this device class, refinement with native FP64 GEMMs is slower (RTX 5080 measurement), native FP64 solve (not measured on this device)";
        }
    } else if (requested == "fp64_direct") {
        code = 0; why = "requested";
    } else if (requested == "fp32_refine") {
        code = 1; why = emulation ? "requested" : "requested; no FP64 emulation: the refinement GEMMs run in native FP64";
    } else if (requested == "emulated") {
        if (emulation) { code = 2; why = "requested"; }
        else { code = 0; why = "requested emulated, but cuBLAS FP64 emulation is unavailable: native FP64 solve"; }
    } else {
        return -1;
    }
    m_impl->eig_strategy = code;
    if (reason) *reason = dev + ": " + why;
    return code;
}

void XtbGpuContext::setPseudoDiagonalisation(bool on, double max_dq, int max_steps, bool fp64)
{
    if (!m_impl) return;
    m_impl->pseudo_enabled = on;
    m_impl->pseudo_max_dq = max_dq;
    m_impl->pseudo_max_steps = max_steps;
    m_impl->pseudo_fp64 = on && fp64;
    if (!on) m_impl->releasePseudoDiag();
}

void XtbGpuContext::setPseudoEarlyMaxDq(double dq) { if (m_impl) m_impl->pseudo_early_max_dq = dq; }
void XtbGpuContext::setPseudoOccupiedOnly(bool on)
{
#if XTB_CARD_STEPS
#ifdef USE_SYCL
    if (m_impl) m_impl->pseudo_occ64 = on;
#else   // CUDA: on since Dec 28, 2026; CURCUMA_GPU_OCC_STEP=0 = full FP64 pseudo steps
    static const bool wanted = [] { const char* e = std::getenv("CURCUMA_GPU_OCC_STEP"); return !(e && *e == '0'); }();
    if (m_impl) m_impl->pseudo_occ64 = on && wanted;
#endif
#else
    (void)on;
#endif
}
void XtbGpuContext::setPairKernels(bool on) { if (m_impl) { m_impl->pair_kernels = on; m_impl->pat_ready = false; m_impl->shpair_kind = -1; m_impl->d4_nslot = 0; } }
bool XtbGpuContext::pairKernels() const { return m_impl && m_impl->pair_kernels; }
bool XtbGpuContext::orbitalsAreEigenvectors() const { return !m_impl || m_impl->c_exact_eigenvectors; }
void XtbGpuContext::setPseudoFp64MinNao(int n) { if (m_impl) m_impl->pseudo_fp64_min_nao = n; }

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G1c): the gates of the resident pseudo-diagonalisation for one step
// of the host-driven loop (closed shell; the loop sets on = false for open shells and after the SCF). Sets the
// loop_* occupation fields the gap gate and pseudoDiagStep read; the resident loop begin overwrites them.
void XtbGpuContext::setHostLoopPseudo(bool on, int n, double n_elec, int nocc_pairs, double Tele, double last_dq)
{
    if (!m_impl) return;
    Impl& I = *m_impl;
    I.host_pseudo = on;
    if (!on) return;
    I.host_pseudo_n = n;
    I.loop_nelec = n_elec;
    I.loop_nocc_pairs = nocc_pairs;
    I.loop_Tele = Tele;
    I.loop_open = false;
    I.last_dq = last_dq;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB E1): closed-shell complement density in the host-driven periodic loop.
void XtbGpuContext::setHostLoopDensityComplement(bool on)
{
#ifdef USE_SYCL
    // Not on Intel GPUs (Claude Generated, Dec 2026): the density in parts (densitySplit) is faster than dpotri plus dsyrk, and the
    // rotation steps of the occupied orbitals and the carried orbitals do not work with it.
    static const bool wanted = std::getenv("CURCUMA_GPU_DENS_COMPL") != nullptr;
    on = on && wanted;
#endif
    if (m_impl) m_impl->dens_compl = on;
}

void XtbGpuContext::pseudoDiagonalisationCounts(int& taken, int& rejected) const
{
    taken = m_impl ? m_impl->pseudo_taken : 0;
    rejected = m_impl ? m_impl->pseudo_rejected : 0;
}

bool XtbGpuContext::eigensolveResidentFock(double* eps_out, bool fp32, int n_eig, bool download_eps)
{
    Impl& I = *m_impl;
    const int n = I.resident_n;
#if XTB_CARD_STEPS
    I.fc_valid = false;
    ++I.solve_count;
    if (I.split_on) { ++I.scf_steps; return splitSolve(fp32); }
    if (I.second.stream && cudaStreamSynchronize(I.second.stream) != cudaSuccess) { I.secondOff("a copy or product failed"); }   // it reads dPsGov
#endif
    const bool partial = (n_eig > 0 && n_eig < n);
    const bool closed_shell = !I.loop_open && std::fabs(I.loop_nelec - 2.0 * I.loop_nocc_pairs) < 1e-9;
    const bool step_ok = (I.in_resident_step && I.loop_nao == n) || (I.host_pseudo && I.host_pseudo_n == n);   // G1c
#ifdef USE_SYCL
    I.carry_rotations = I.frag_state = 0;
    if (I.scf_steps++ == 0 && I.in_resident_step && step_ok && fp32 && !partial && closed_shell && I.pseudo_enabled
        && I.pseudo_early_max_dq > 1.0 && (I.frag_state = !I.dCarry.ptr && I.fragmentOrbitals(n), I.carryOrbitals(n))) {
        I.cprev_valid = true;
        I.last_dq = 1.0;   // the gates of an early step
        if (I.frag_state) I.carry_age = 0;   // counts as a full solve: the next geometry compares its number of steps with this one
        else ++I.carry_age;
        static const int rotations = [] { const char* e = std::getenv("CURCUMA_GPU_CARRY_ROT"); return e && *e ? std::atoi(e) : 1; }();
        I.carry_rotations = I.frag_state ? 1 : rotations;   // one, with coupled angles (CURCUMA_GPU_CARRY_CORR=0: diagonals only, then two are needed)
    }
#endif
#ifdef USE_SYCL
    // open shell: no FP32 or FP64 pseudo step of the closed shell, but fractionalStep(), from max|dq| = 0.5 on (the angles have their own limit)
    const bool open_step = I.loop_open && I.in_resident_step && I.loop_nao == n && I.pseudo_enabled && !partial && n >= Impl::pseudoEarlyMinNao();
#endif
    const bool pseudo_ok = I.pseudo_enabled && step_ok && !partial && closed_shell
        && (I.last_dq < I.pseudo_max_dq || (fp32 && n >= Impl::pseudoEarlyMinNao() && I.last_dq < I.pseudo_early_max_dq));
    static const bool pstrace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (pstrace && I.in_resident_step)
        fprintf(stderr, "PSTRACE call: fp32 %d pseudo_ok %d cprev %d consecutive %d last_dq %.17g\n", fp32 ? 1 : 0,
                pseudo_ok ? 1 : 0, I.cprev_valid ? 1 : 0, I.pseudo_consecutive, I.last_dq);
    int max_steps = I.pseudo_max_steps;
#ifdef USE_SYCL
    if (I.spin_channels && max_steps >= 12) max_steps = 40;   // spin-polarised SCFs take 20 to 30 iterations; every step tests gap, angles and overlap
#endif
    auto finish_pseudo = [&](const char* what) {
        ++I.pseudo_taken;
        I.c_cols_valid = n;   // E1: a pseudo step rotates and re-orthonormalises all n columns
        I.profMark(what);
        if (download_eps && eps_out) I.dEps.download(eps_out, n, I.stream);
        return cudaStreamSynchronize(I.stream) == cudaSuccess;
    };
#ifdef USE_SYCL
    // Steps begun above 0.05 leave mixed virtual orbitals, whose angles converge slowly (an anion stopped at 1.7e-9): one full solve below 0.05
    const bool renew = I.fr_early && I.last_dq <= 0.05;
    if (open_step && !renew && (I.last_dq <= 0.5 || I.fr_ready) && I.cprev_valid) {
        if (!I.fr_ready) I.fr_early = I.last_dq > 0.05;
        const int rc = I.fractionalStep(n, fp32);
        if (rc < 0) { I.last_error = "SCF step with fractional occupations failed"; return false; }
        if (rc == 1) return finish_pseudo("eig fractional: hand-over to the density");
        ++I.pseudo_rejected;
    }
    I.fr_ready = I.fr_early = false;
#endif
    if (pseudo_ok && fp32 && I.cprev_valid && I.pseudo_consecutive < max_steps) {
        if (I.pseudoDiagStep(n)) {
            ++I.pseudo_consecutive;
            if (pstrace) fprintf(stderr, "PSTRACE pseudo step taken\n");
            I.cprev64_valid = false;   // the FP64 copy is now one step behind
            return finish_pseudo("eig FP32 pseudo: hand-over to the density");
        }
        ++I.pseudo_rejected;
        if (pstrace) fprintf(stderr, "PSTRACE rejected (gate failed): full solve follows\n");
        // dCprev32 may be half-rotated; the full solve below refreshes it.
    } else if (pseudo_ok && !fp32 && I.pseudo_fp64 && n >= I.pseudo_fp64_min_nao && (I.cprev64_valid || I.cprev_valid)
               && I.pseudo_consecutive64 < I.pseudo_max_steps) {
        const int rc = I.pseudoDiagStep64(n);
        if (rc < 0) {
            I.last_error = "FP64 pseudo-diagonalisation step failed after the Fock matrix was consumed";
            return false;
        }
        if (rc == 1) {
            ++I.pseudo_consecutive64;
            return finish_pseudo("eig FP64 pseudo: hand-over to the density");
        }
        ++I.pseudo_rejected;
    }
#ifdef USE_SYCL
    if (fp32) I.carry_age = 0;
    I.ps_gv_valid = I.ps_orth_valid = I.ps_gvv_valid = false;   // new vectors
    I.ps_orth_rest = 0.0f;
#endif
    const bool ok = eigensolveResidentFockFull(eps_out, fp32, n_eig, download_eps);
    if (ok) I.c_exact_eigenvectors = true;
#ifdef USE_SYCL
    if (ok && fp32 && I.pseudo_occ64) I.dropFactor(n);
#endif
    I.c_cols_valid = ok ? (partial ? n_eig : n) : 0;   // E1
    if (ok && I.pseudo_enabled && !partial) {
        const size_t nn = static_cast<size_t>(n) * n;
        const int b = 256;
        bool stored = false;
        try {
            I.dCprev32.ensure(static_cast<int>(nn));
            k_d2f<<<static_cast<int>((nn + b - 1) / b), b, 0, I.stream>>>(I.dC.ptr, I.dCprev32.ptr, nn);
            stored = cudaGetLastError() == cudaSuccess;
        } catch (...) { stored = false; }
        I.cprev_valid = stored;
        I.pseudo_consecutive = 0;
        I.cprev64_valid = false;
        if (I.pseudo_fp64 && n >= I.pseudo_fp64_min_nao && !fp32) {   // an FP64 solve seeds the FP64 pseudo steps directly
            try {
                I.dCprev64.ensure(static_cast<int>(nn));
#if XTB_CARD_STEPS
                I.cprev64_occ_only = false;
#endif
                I.cprev64_valid = cudaMemcpyAsync(I.dCprev64.ptr, I.dC.ptr, sizeof(double) * nn,
                                                  cudaMemcpyDeviceToDevice, I.stream) == cudaSuccess;
            } catch (...) { I.cprev64_valid = false; }
            I.pseudo_consecutive64 = 0;
        }
    }
    return ok;
}

bool XtbGpuContext::eigensolveResidentFockFull(double* eps_out, bool fp32, int n_eig,
                                               bool download_eps)
{
    const int n = m_impl->resident_n;
#ifdef USE_SYCL
    if (m_impl->tightMemory(n)) {   // scratch of the rotation steps, not read again after a full solve
        Impl& I = *m_impl;
        I.dPsT64.free(); I.dPsGov64.free(); I.dPsB64.free(); I.dPsT.free(); I.dPsGov.free(); I.dOccCg.free();
        I.cprev64_valid = false;
        I.dCprev64.free();
    }
#endif
    if (!m_impl->ensureFactor(n)) return false;
    cudaStream_t stream = m_impl->stream;
    const double one = 1.0;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);

    // AP1 (Claude Generated): partial diagonalisation. The density only needs the
    // occupied(+buffer) columns, so when 0 < n_eig < n we compute the lowest n_eig
    // eigenpairs (cusolverDnDsyevdx / Ssyevdx, range il=1..neig). The reduction
    // (full n×n) and the FP32/FP64 split are unchanged; only the eigensolver and the
    // back-transform (neig columns) shrink. eps_out[neig..n) gets an ascending
    // sentinel so the host occupation/Fermi logic is bit-faithful (those orbitals
    // carry occ≈0). neig==n is the full spectrum (cusolverDnDsyevd).
    const bool partial = (n_eig > 0 && n_eig < n);
    const int neig = partial ? n_eig : n;

    // Claude Generated (Sep 2026, multi-GPU step 3): FP64 iterations run the whole generalized
    // solve on several GPUs (sygst + syevd + trsm; L is distributed once per geometry). This device
    // only sends F and receives C, and allocates no cuSOLVER workspace. FP32 iterations distribute
    // only the eigensolve (distSolve in the FP32 branch below): measured on polymer_2x (n = 15444,
    // 4x A4500) the distributed reduction wins in FP64 (sygst 3.7 s vs two single-GPU trsm 21 s)
    // but not in FP32 (0.56 vs 0.57 s), and the cuBLASMp FP32 back-transform is slower than the
    // single-GPU trsm (1.74 vs 0.38 s).
    // Claude Generated (Sep 2026, G2-7): name the two cases in which the multi-GPU solver is set up
    // but this FP64 solve still runs (partly) on this device.
    if (m_impl->dist_devices.size() > 1 && n >= m_impl->dist_min_nao && m_impl->dist_degrade.empty()) {
        if (partial)
            m_impl->dist_degrade = "-scf_gpu_partial_diag runs the eigensolve on one device (the split is off)";
        else if (!fp32 && m_impl->distReady(n, false) && !m_impl->dist->supportsGeneralized())
            m_impl->dist_degrade = "no cuBLASMp: FP64 reduction and back-transform stay on one device, only syevd is split";
    }
    if (!partial && !fp32 && m_impl->distReady(n, false) && m_impl->dist->supportsGeneralized()) {
        // No single-GPU workspaces or FP32 copies while the FP64 solve is distributed.
        m_impl->dCf.free(); m_impl->dLf.free(); m_impl->dWorkf.free(); m_impl->lwork_f32 = 0;
        if (!m_impl->dWork.empty()) { m_impl->dWork.free(); m_impl->lwork = 0; }
        const int rc = m_impl->distSolveGeneralized(n, m_impl->dC.ptr, m_impl->dL.ptr, m_impl->dEps.ptr, false);
        if (rc < 0) return false;
        if (rc == 1) {
            m_impl->profMark("eig FP64: multi-GPU sygst+syevd+trsm");
            if (download_eps && eps_out) m_impl->dEps.download(eps_out, n, stream);
            return cudaStreamSynchronize(stream) == cudaSuccess;
        }
        // rc == 0: F is intact, continue with the single-GPU path below.
    }

    if (fp32) {
        // Mixed precision: reduce + diagonalise + back-transform in FP32, then
        // convert the eigenvectors/values back to FP64 so the resident density
        // (FP64) is unchanged. ~5–10× faster than FP64 on consumer GPUs.
        try {
            // Claude Generated (Sep 2026): the FP64 syevd workspace (~3.6 nao^2 doubles) is idle
            // while the SCF runs in FP32; release it so both precisions never coexist.
            if (!m_impl->dWork.empty()) { m_impl->dWork.free(); m_impl->lwork = 0; }
            if (m_impl->dCf.n   < static_cast<int>(nn)) m_impl->dCf.alloc(static_cast<int>(nn));
            if (m_impl->dLf.n   < static_cast<int>(nn)) m_impl->dLf.alloc(static_cast<int>(nn));
            if (m_impl->dEpsf.n < n)                    m_impl->dEpsf.alloc(n);
        } catch (...) { return false; }
        const int b = 256;
        const int gnn = static_cast<int>((nn + b - 1) / b);
        k_d2f<<<gnn, b, 0, stream>>>(m_impl->dC.ptr, m_impl->dCf.ptr, nn);  // F → FP32
        k_d2f<<<gnn, b, 0, stream>>>(m_impl->dL.ptr, m_impl->dLf.ptr, nn);  // L → FP32
        if (cudaGetLastError() != cudaSuccess) return false;
        const float onef = 1.0f;
        if (cublasStrsm(m_impl->cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER,
                        CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, &onef,
                        m_impl->dLf.ptr, n, m_impl->dCf.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
        if (cublasStrsm(m_impl->cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                        CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, n, &onef,
                        m_impl->dLf.ptr, n, m_impl->dCf.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
        m_impl->profMark("eig FP32: copy + reduce");
        bool back_done = false;   // eigenvectors already back-transformed on the devices
        const int dist_rc = partial ? 0 : m_impl->distSolve(n, m_impl->dCf.ptr, m_impl->dEpsf.ptr, true,
                                                            m_impl->dLf.ptr, &back_done);
        if (dist_rc < 0) return false;
        int lwork = 0;
        if (dist_rc == 1) {
            m_impl->profMark("eig FP32: syevd (multi-GPU)");
        } else if (partial) {
            const float vl = 0.0f, vu = 0.0f; int h_meig = 0;
            if (cusolverDnSsyevdx_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                             CUSOLVER_EIG_RANGE_I, CUBLAS_FILL_MODE_LOWER, n,
                                             m_impl->dCf.ptr, n, vl, vu, 1, neig, &h_meig,
                                             m_impl->dEpsf.ptr, &lwork) != CUSOLVER_STATUS_SUCCESS)
                return false;
            if (m_impl->lwork_f32 < lwork) {
                try { m_impl->dWorkf.alloc(lwork > 0 ? lwork : 1); } catch (...) { return false; }
                m_impl->lwork_f32 = lwork;
            }
            if (cusolverDnSsyevdx(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                  CUSOLVER_EIG_RANGE_I, CUBLAS_FILL_MODE_LOWER, n,
                                  m_impl->dCf.ptr, n, vl, vu, 1, neig, &h_meig,
                                  m_impl->dEpsf.ptr, m_impl->dWorkf.ptr, m_impl->lwork_f32,
                                  m_impl->dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
                return false;
            m_impl->profMark("eig FP32: syevd");
        } else {
            if (cusolverDnSsyevd_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                            CUBLAS_FILL_MODE_LOWER, n, m_impl->dCf.ptr, n,
                                            m_impl->dEpsf.ptr, &lwork) != CUSOLVER_STATUS_SUCCESS)
                return false;
            if (m_impl->lwork_f32 < lwork) {
                try { m_impl->dWorkf.alloc(lwork > 0 ? lwork : 1); } catch (...) { return false; }
                m_impl->lwork_f32 = lwork;
            }
            if (cusolverDnSsyevd(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
                                 n, m_impl->dCf.ptr, n, m_impl->dEpsf.ptr, m_impl->dWorkf.ptr,
                                 m_impl->lwork_f32, m_impl->dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
                return false;
            m_impl->profMark("eig FP32: syevd");
        }
        // Back-transform only the neig computed eigenvectors (columns 0..neig-1).
        if (!back_done
            && cublasStrsm(m_impl->cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                           CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, neig, &onef,
                           m_impl->dLf.ptr, n, m_impl->dCf.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
        // Convert the neig columns (column-major: first neig·n contiguous) + neig eps.
        const size_t conv = static_cast<size_t>(neig) * static_cast<size_t>(n);
        k_f2d<<<static_cast<int>((conv + b - 1) / b), b, 0, stream>>>(m_impl->dCf.ptr, m_impl->dC.ptr, conv);
        k_f2d<<<(neig + b - 1) / b, b, 0, stream>>>(m_impl->dEpsf.ptr, m_impl->dEps.ptr, neig);
        if (cudaGetLastError() != cudaSuccess) return false;
        m_impl->profMark("eig FP32: back-transform + to FP64");

        int info = 0;
        if (dist_rc != 1
            && cudaMemcpyAsync(&info, m_impl->dInfo.ptr, sizeof(int),
                               cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            return false;
        if (download_eps && eps_out) m_impl->dEps.download(eps_out, neig, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        if (download_eps && eps_out && partial) fillEpsSentinel(eps_out, neig, n);
        return info == 0;
    }

    // A1r (Claude Generated, Nov 2026): FP32 solve + FP64 refinement (periodic SCF, single device); not accepted -> dC
    // still holds F and the full solve below runs.
    if (!partial && m_impl->eig_refine && m_impl->eig_strategy == 1 && m_impl->dist_devices.size() <= 1) {
        const int rr = m_impl->refineEigenFP64(n);
        if (rr < 0) { m_impl->last_error = "FP64 eigen refinement failed after the Fock matrix was consumed"; return false; }
        if (rr == 1) {
            if (download_eps && eps_out) m_impl->dEps.download(eps_out, n, stream);
            return cudaStreamSynchronize(stream) == cudaSuccess;
        }
    }
    // A1e (Claude Generated, Nov 2026): strategy "emulated" - the same reduce + dsyevd + back-transform with the
    // cuBLAS/cuSOLVER FP64 fixed-point emulation (math modes restored when the function returns).
    struct EmuScope {
        cublasHandle_t cb = nullptr; cusolverDnHandle_t cs = nullptr; bool on = false;
        ~EmuScope()
        {
            if (!on) return;
#if defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
            cublasSetEmulationStrategy(cb, CUBLAS_EMULATION_STRATEGY_DEFAULT);
            cublasSetMathMode(cb, CUBLAS_DEFAULT_MATH);
            cusolverDnSetEmulationStrategy(cs, CUDA_EMULATION_STRATEGY_DEFAULT);
            cusolverDnSetMathMode(cs, CUSOLVER_DEFAULT_MATH);
#endif
        }
    } emu;
#if defined(CUBLAS_VER_MAJOR) && CUBLAS_VER_MAJOR >= 13
    if (!partial && m_impl->eig_refine && m_impl->eig_strategy == 2 && m_impl->dist_devices.size() <= 1) {
        emu.cb = m_impl->cublas; emu.cs = m_impl->cusolver; emu.on = true;
        if (cublasSetMathMode(emu.cb, CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH) != CUBLAS_STATUS_SUCCESS
            || cublasSetEmulationStrategy(emu.cb, CUBLAS_EMULATION_STRATEGY_EAGER) != CUBLAS_STATUS_SUCCESS
            || cusolverDnSetMathMode(emu.cs, CUSOLVER_FP64_EMULATED_FIXEDPOINT_MATH) != CUSOLVER_STATUS_SUCCESS
            || cusolverDnSetEmulationStrategy(emu.cs, CUDA_EMULATION_STRATEGY_EAGER) != CUSOLVER_STATUS_SUCCESS) {
            EmuScope reset; reset.cb = emu.cb; reset.cs = emu.cs; reset.on = true;   // native solve on failure
            emu.on = false;
        }
    }
#endif
    // dC holds F → Ã = L⁻¹·F·L⁻ᵀ → C̃ → C.
    if (cublasDtrsm(m_impl->cublas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, n, &one,
                    m_impl->dL.ptr, n, m_impl->dC.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return false;
    if (cublasDtrsm(m_impl->cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, n, n, &one,
                    m_impl->dL.ptr, n, m_impl->dC.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return false;
    m_impl->profMark("eig FP64: reduce");
    const int dist_rc = partial ? 0 : m_impl->distSolve(n, m_impl->dC.ptr, m_impl->dEps.ptr, false);
    if (dist_rc < 0) return false;
    if (dist_rc == 1) {
        m_impl->profMark("eig FP64: syevd (multi-GPU)");
    } else if (partial) {
        const double vl = 0.0, vu = 0.0; int h_meig = 0; int lwork_dx = 0;
        if (cusolverDnDsyevdx_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                         CUSOLVER_EIG_RANGE_I, CUBLAS_FILL_MODE_LOWER, n,
                                         m_impl->dC.ptr, n, vl, vu, 1, neig, &h_meig,
                                         m_impl->dEps.ptr, &lwork_dx) != CUSOLVER_STATUS_SUCCESS)
            return false;
        if (m_impl->lwork < lwork_dx) {   // only grow; dWork stays ≥ both syevd and syevdx
            try { m_impl->dWork.alloc(lwork_dx > 0 ? lwork_dx : 1); } catch (...) { return false; }
            m_impl->lwork = lwork_dx;
        }
        if (cusolverDnDsyevdx(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                              CUSOLVER_EIG_RANGE_I, CUBLAS_FILL_MODE_LOWER, n,
                              m_impl->dC.ptr, n, vl, vu, 1, neig, &h_meig,
                              m_impl->dEps.ptr, m_impl->dWork.ptr, m_impl->lwork,
                              m_impl->dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
            return false;
        m_impl->profMark("eig FP64: syevd");
    } else {
        // Claude Generated (Sep 2026): FP64 workspace on demand; drop the FP32 copies first.
        if (m_impl->lwork <= 0 || m_impl->dWork.empty()) {
            m_impl->dCf.free(); m_impl->dLf.free(); m_impl->dWorkf.free(); m_impl->lwork_f32 = 0;
            int lwork = 0;
            if (cusolverDnDsyevd_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                            CUBLAS_FILL_MODE_LOWER, n, m_impl->dC.ptr, n,
                                            m_impl->dEps.ptr, &lwork) != CUSOLVER_STATUS_SUCCESS)
                return false;
            try { m_impl->dWork.alloc(lwork > 0 ? lwork : 1); } catch (...) { return false; }
            m_impl->lwork = lwork;
        }
        if (cusolverDnDsyevd(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
                             n, m_impl->dC.ptr, n, m_impl->dEps.ptr, m_impl->dWork.ptr,
                             m_impl->lwork, m_impl->dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
            return false;
        m_impl->profMark("eig FP64: syevd");
    }
    // Back-transform only the neig computed eigenvectors (columns 0..neig-1).
    if (cublasDtrsm(m_impl->cublas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_T, CUBLAS_DIAG_NON_UNIT, n, neig, &one,
                    m_impl->dL.ptr, n, m_impl->dC.ptr, n) != CUBLAS_STATUS_SUCCESS)
        return false;
    m_impl->profMark("eig FP64: back-transform");

    int info = 0;
    if (dist_rc != 1
        && cudaMemcpyAsync(&info, m_impl->dInfo.ptr, sizeof(int),
                           cudaMemcpyDeviceToHost, stream) != cudaSuccess)
        return false;
    if (download_eps && eps_out) m_impl->dEps.download(eps_out, neig, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess)
        return false;
    if (download_eps && eps_out && partial) fillEpsSentinel(eps_out, neig, n);
    return info == 0;
}

bool XtbGpuContext::residentSolve(const double* v_ao, int n, double* eps_out, bool fp32,
                                  int n_eig)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || !v_ao || !eps_out)
        return false;
    cudaStream_t stream = m_impl->stream;

    // Upload the AO potential (the only matrix-sized input is already resident).
    m_impl->dVao.upload(v_ao, n, stream);

    // F = H0 − ½·S·(v_ao⊕v_ao), built straight into the eigenvector buffer dC.
    if (!buildFockIntoC(n, /*multipole=*/false))
        return false;

    return eigensolveResidentFock(eps_out, fp32, n_eig);
}

bool XtbGpuContext::residentDensity(const double* occ, int ncol, int n,
                                    double* pop_ao_out, double* band_out)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || !pop_ao_out || !band_out)
        return false;
    cudaStream_t stream = m_impl->stream;
    const double one = 1.0, zero = 0.0;

    try { m_impl->dP.ensure(static_cast<int>(static_cast<size_t>(n) * n)); } catch (...) { return false; }
    m_impl->p_dense_valid = true;
    if (ncol > 0) {
        m_impl->dOcc.upload(occ, ncol, stream);
        // Cw(:,k) = occ[k]·C(:,k)  for k < ncol  (n x ncol; Claude Generated Sep 2026: sized to
        // the occupied columns instead of n x n).
        try { m_impl->dCw.ensure(n * ncol); } catch (...) { return false; }
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, stream>>>(m_impl->dCw.ptr, m_impl->dC.ptr,
                                                 m_impl->dOcc.ptr, n, ncol);
        if (cudaGetLastError() != cudaSuccess)
            return false;
        // P = Cw[:, :ncol] · C[:, :ncol]ᵀ  ⇒  P_ij = Σ_k occ_k C_ik C_jk.
        // E1 (Claude Generated, Nov 2026): with a cell and every occupied column at occ = 2 exactly, the complement
        // P = 2 (S^-1 - C_v C_v^T) costs n^2 (n - ncol) instead of 2 n^2 ncol flops; any failure takes the GEMM below.
        bool compl_done = false;
        if (m_impl->dens_compl && ncol < n && m_impl->c_cols_valid == n) {
            bool all_two = true;
            for (int k = 0; k < ncol && all_two; ++k) all_two = (occ[k] == 2.0);
            if (all_two) compl_done = m_impl->densityComplement(n, ncol);
        }
        if (compl_done) {
            // done
        } else if (Impl::densitySyrkWanted()) {
            if (!m_impl->densitySyrk(n, ncol)) return false;
        } else if (cublasDgemm(m_impl->cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol,
                        &one, m_impl->dCw.ptr, n, m_impl->dC.ptr, n,
                        &zero, m_impl->dP.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
    } else {
        // No occupied orbitals — zero density.
        if (cudaMemsetAsync(m_impl->dP.ptr, 0, sizeof(double) * static_cast<size_t>(n) * n,
                            stream) != cudaSuccess)
            return false;
    }

    m_impl->profMark("SCF step: density P = C occ C^T");
    // pop_ao(μ) = Σ_ν P(μ,ν)·S(μ,ν); band energy = Σ_μν P_μν·H0_μν.
    if (!populationsAndBand(n, band_out))
        return false;

    m_impl->dPop.download(pop_ao_out, n, stream);
    const bool dens_ok = cudaStreamSynchronize(stream) == cudaSuccess;
    m_impl->profMark("SCF step: populations + band");
    return dens_ok;
}

// Stage 6: density + Mulliken-AO from the RESIDENT occupations (dOcc, set by
// k_occupations) — no occ upload, no pop_ao download (dPop stays resident for the
// device q_sh/q_at reductions). band_out = Σ P⊙H0 (host scalar). Claude Generated.
// Claude Generated (Sep 2026, multi-GPU): pattern density over several GPUs.
//
// P(r,c) = sum_k Cw(r,k) C(c,k) is a plain sum over the occupied columns, so each device can
// evaluate the full pattern over its own contiguous slice of k and the partials are added on the
// primary device. Per SCF step only the column slices of C (n x kn each) and the partial pattern
// arrays travel; the pattern indices are geometry-constant and uploaded once.
//
// Returns false when the split is not set up or fails, and leaves the target buffer untouched
// in that case, so the caller falls back to the single-device kernel.
//
// Point 6 (Claude Generated, Sep 2026): for_weighted_density retargets the same column-split
// SDDMM at the gradient's W = C_occ*diag(2eps)*C_occ^T instead of the SCF loop's P. Both are
// the identical sum-over-occupied-columns pattern (k_density_sp_sym doesn't know or care what the
// weight vector means), so nothing below needs duplicating - only which CudaBuffer the result
// lands in changes. The caller (computeGradient) uploads its own weight vector (2*eps) into
// the SAME dOcc buffer the SCF loop uses before calling this, so dOcc itself needs no
// generalisation either.
bool XtbGpuContext::densityPatternDistributed(int n, int ncol, bool for_weighted_density)
{
    Impl& I = *m_impl;
    // Claude Generated (Sep 2026, G2-6): remember WHY the split did not run, so the status names
    // the real cause instead of always "nao below min".
    if (!I.dens_devices.empty() && !I.dens_failed) {
        if (!I.sparse || I.sp_nnz <= 0)
            I.dens_skip_reason = "dense integral storage; the split needs screened storage (-gpu_sparse_integrals on)";
        else if (n < I.dens_min_nao)
            I.dens_skip_reason = "nao " + std::to_string(n) + " below gpu_density_min_nao = " + std::to_string(I.dens_min_nao);
    }
    if (I.dens_failed || I.dens_devices.empty() || !I.sparse || I.sp_nnz <= 0 || ncol <= 0
        || n < I.dens_min_nao)
        return false;   // below ~3000 basis functions the transfers cost more than the split saves

    const int nhelp = static_cast<int>(I.dens_devices.size());
    const int nworker = nhelp + 1;               // the helpers plus this device
    if (ncol < 16 * nworker) return false;       // too few columns to be worth splitting
    CudaBuffer<double>& target = for_weighted_density ? I.dSpW : I.dSpP;
    // The pattern density buffer is normally allocated by the single-device branch, which this
    // function replaces.
    try { target.ensure(I.sp_nnz); I.dCw.ensure(n * ncol); } catch (...) { return false; }

    // Create the helpers (streams, events, pattern buffers) on first use.
    if (I.dens_helpers.empty()) {
        for (int d : I.dens_devices) {
            Impl::DensityHelper h;
            h.device = d;
            cudaSetDevice(d);
            int can = 0;
            if (cudaDeviceCanAccessPeer(&can, d, I.device) == cudaSuccess && can)
                cudaDeviceEnablePeerAccess(I.device, 0);
            cudaGetLastError();   // "already enabled" is expected and must not linger
            if (cudaStreamCreate(&h.stream) != cudaSuccess
                || cudaEventCreateWithFlags(&h.done, cudaEventDisableTiming) != cudaSuccess) {
                cudaSetDevice(I.device);
                I.dens_failed = true;
                I.dens_error = "stream/event creation failed";
                I.releaseDensityHelpers();
                return false;
            }
            I.dens_helpers.push_back(h);
        }
        cudaSetDevice(I.device);
        for (int d : I.dens_devices) {
            int can = 0;
            if (cudaDeviceCanAccessPeer(&can, I.device, d) == cudaSuccess && can)
                cudaDeviceEnablePeerAccess(d, 0);
            cudaGetLastError();
        }
    }

    // Column split: contiguous slices, the primary device takes the first one.
    const int per = (ncol + nworker - 1) / nworker;
    const int own_cols = std::min(per, ncol);

    auto fail = [&](const char* where, cudaError_t err = cudaGetLastError()) {
        cudaSetDevice(I.device);
        I.dens_failed = true;
        I.dens_error = std::string(where) + ": " + cudaGetErrorString(err);
        I.releaseDensityHelpers();
        return false;
    };

    // Launch the helpers first so they overlap with this device's own slice.
    for (int i = 0; i < nhelp; ++i) {
        Impl::DensityHelper& h = I.dens_helpers[i];
        const int k0 = std::min(ncol, (i + 1) * per);
        const int kn = std::min(per, ncol - k0);
        if (kn <= 0) continue;
        cudaSetDevice(h.device);
        // Buffers: column slice (grown to the largest slice seen) and the pattern.
        if (h.cap_cols < kn) {
            if (h.dC) cudaFree(h.dC);
            if (h.dCw) cudaFree(h.dCw);
            if (h.dOcc) cudaFree(h.dOcc);
            const size_t bytes = sizeof(double) * static_cast<size_t>(n) * kn;
            if (cudaMalloc(reinterpret_cast<void**>(&h.dC), bytes) != cudaSuccess
                || cudaMalloc(reinterpret_cast<void**>(&h.dCw), bytes) != cudaSuccess
                || cudaMalloc(reinterpret_cast<void**>(&h.dOcc), sizeof(double) * kn) != cudaSuccess)
                return fail("alloc column slice");
            h.cap_cols = kn;
        }
        if (h.cap_nnz < I.sp_nnz) {
            if (h.dPsp) cudaFree(h.dPsp);
            if (h.dRow) cudaFree(h.dRow);
            if (h.dCol) cudaFree(h.dCol);
            if (h.dUp) cudaFree(h.dUp);
            if (h.dPerm) cudaFree(h.dPerm);
            if (cudaMalloc(reinterpret_cast<void**>(&h.dPsp), sizeof(double) * I.sp_nnz) != cudaSuccess
                || cudaMalloc(reinterpret_cast<void**>(&h.dRow), sizeof(int) * I.sp_nnz) != cudaSuccess
                || cudaMalloc(reinterpret_cast<void**>(&h.dCol), sizeof(int) * I.sp_nnz) != cudaSuccess
                || cudaMalloc(reinterpret_cast<void**>(&h.dUp), sizeof(int) * I.sp_nup) != cudaSuccess
                || cudaMalloc(reinterpret_cast<void**>(&h.dPerm), sizeof(int) * I.sp_nnz) != cudaSuccess)
                return fail("alloc pattern");
            h.cap_nnz = I.sp_nnz;
            h.pattern_gen = -1;
            cudaSetDevice(I.device);
            if (h.stage) cudaFree(h.stage);
            if (cudaMalloc(reinterpret_cast<void**>(&h.stage), sizeof(double) * I.sp_nnz) != cudaSuccess)
                return fail("alloc staging");
            cudaSetDevice(h.device);
        }
        if (h.pattern_gen != I.pattern_generation) {
            if (cudaMemcpyPeerAsync(h.dRow, h.device, I.dSpRow.ptr, I.device,
                                    sizeof(int) * I.sp_nnz, h.stream) != cudaSuccess
                || cudaMemcpyPeerAsync(h.dCol, h.device, I.dSpCol.ptr, I.device,
                                       sizeof(int) * I.sp_nnz, h.stream) != cudaSuccess
                || cudaMemcpyPeerAsync(h.dUp, h.device, I.dSpUp.ptr, I.device,
                                       sizeof(int) * I.sp_nup, h.stream) != cudaSuccess
                || cudaMemcpyPeerAsync(h.dPerm, h.device, I.dSpPerm.ptr, I.device,
                                       sizeof(int) * I.sp_nnz, h.stream) != cudaSuccess)
                return fail("copy pattern");
            h.pattern_gen = I.pattern_generation;
        }
        // Column slice of C and the matching occupations.
        if (cudaMemcpyPeerAsync(h.dC, h.device, I.dC.ptr + static_cast<size_t>(k0) * n, I.device,
                                sizeof(double) * static_cast<size_t>(n) * kn, h.stream) != cudaSuccess
            || cudaMemcpyPeerAsync(h.dOcc, h.device, I.dOcc.ptr + k0, I.device,
                                   sizeof(double) * kn, h.stream) != cudaSuccess)
            return fail("copy column slice");
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (kn + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, h.stream>>>(h.dCw, h.dC, h.dOcc, n, kn);
        const int bs = 256;
        k_density_sp_sym<<<(I.sp_nup + bs - 1) / bs, bs, 0, h.stream>>>(
            I.sp_nup, h.dUp, h.dRow, h.dCol, h.dPerm, h.dCw, h.dC, n, kn, h.dPsp);
        if (const cudaError_t e = cudaGetLastError(); e != cudaSuccess) return fail("helper kernels", e);
        if (cudaMemcpyPeerAsync(h.stage, I.device, h.dPsp, h.device,
                                sizeof(double) * I.sp_nnz, h.stream) != cudaSuccess
            || cudaEventRecord(h.done, h.stream) != cudaSuccess)
            return fail("copy partial back");
    }

    // This device's own slice, into the target pattern buffer (dSpP or dSpW).
    cudaSetDevice(I.device);
    {
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (own_cols + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, I.stream>>>(I.dCw.ptr, I.dC.ptr, I.dOcc.ptr, n, own_cols);
        const int bs = 256;
        k_density_sp_sym<<<(I.sp_nup + bs - 1) / bs, bs, 0, I.stream>>>(
            I.sp_nup, I.dSpUp.ptr, I.dSpRow.ptr, I.dSpCol.ptr, I.dSpPerm.ptr, I.dCw.ptr, I.dC.ptr, n, own_cols, target.ptr);
        if (const cudaError_t e = cudaGetLastError(); e != cudaSuccess) return fail("own slice", e);
    }

    // Add the partials once each helper has written its staging buffer.
    const double one = 1.0;
    for (int i = 0; i < nhelp; ++i) {
        Impl::DensityHelper& h = I.dens_helpers[i];
        const int k0 = std::min(ncol, (i + 1) * per);
        if (std::min(per, ncol - k0) <= 0) continue;
        if (cudaStreamWaitEvent(I.stream, h.done, 0) != cudaSuccess) return fail("wait event");
        if (cublasDaxpy(I.cublas, I.sp_nnz, &one, h.stage, 1, target.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return fail("reduce partials");
    }
    ++I.dens_steps;
    return true;
}

#if XTB_CARD_STEPS
// Entries [e0, e0 + ne) of the pattern (columns j0 ..) from the block T = Cw(j0:n, :) C(j0:j0+w, :)^T, lower triangle mirrored.
template <class R>
__global__ void k_density_gather(int e0, int ne, int j0, int ldt, const int* __restrict__ row, const int* __restrict__ col,
                                 const int* __restrict__ perm, const R* __restrict__ T, double* __restrict__ Psp)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= ne) return;
    const int e = e0 + t, r = row[e], c = col[e];
    if (r < c) return;
    const double v = T[static_cast<size_t>(r - j0) + static_cast<size_t>(c - j0) * ldt];
    Psp[e] = v;
    Psp[perm[e]] = v;
}

/**
 * Psp = Cw C^T on the screened pattern (Claude Generated, Dec 2026), Cw in dCw, C in dC. The lower triangle is computed in
 * column blocks by matrix products and only the stored entries are kept: more operations than k_density_sp_sym, but at the rate
 * of gemm (Arc Pro B70, FP32: 16 times FP64). fp32 = true only while the eigenvectors themselves are FP32; the
 * last SCF step and the gradient are FP64.
 */
bool XtbGpuContext::Impl::densityPatternBlocks(int n, int ncol, double* Psp, bool fp32, bool converted)
{
    const int nb = std::min(1024, n), b = 256;
    const size_t nc = static_cast<size_t>(n) * ncol;
    std::vector<int> cp(n + 1);
    try {
        if (fp32) { dDbCwf.ensure(static_cast<int>(nc)); dDbCf.ensure(static_cast<int>(nc)); }
        else dDbT.ensure(n * nb);
        dSpColPtr.download(cp.data(), n + 1, stream);
    } catch (...) { return false; }
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
#ifdef USE_SYCL
    SyclrtParts parts(productParts(converted ? P_W : P_DENSITY, n));
#endif
    if (fp32 && !converted) {
        const int g = static_cast<int>((nc + b - 1) / b);
        k_d2f<<<g, b, 0, stream>>>(dCw.ptr, dDbCwf.ptr, nc);
        k_d2f<<<g, b, 0, stream>>>(dC.ptr, dDbCf.ptr, nc);
    }
    if (fp32) {
        if (const int rc = patternOuter(n, ncol, 1.0f, dDbCwf.ptr, dDbCf.ptr, false, Psp)) return rc > 0;
        try { dDbTf.ensure(n * nb); } catch (...) { return false; }
    }
    for (int j = 0; j < n; j += nb) {
        const int w = std::min(nb, n - j), m = n - j, ne = cp[j + w] - cp[j];
        if (ne <= 0) continue;
        if (fp32) {
            const float one = 1.0f, zero = 0.0f;
            if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &one, dDbCwf.ptr + j, n, dDbCf.ptr + j, n, &zero,
                            dDbTf.ptr, m) != CUBLAS_STATUS_SUCCESS)
                return false;
            k_density_gather<float><<<(ne + b - 1) / b, b, 0, stream>>>(cp[j], ne, j, m, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr,
                                                                        dDbTf.ptr, Psp);
        } else {
            const double one = 1.0, zero = 0.0;
            if (cublasDgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &one, dCw.ptr + j, n, dC.ptr + j, n, &zero, dDbT.ptr,
                            m) != CUBLAS_STATUS_SUCCESS)
                return false;
            k_density_gather<double><<<(ne + b - 1) / b, b, 0, stream>>>(cp[j], ne, j, m, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr,
                                                                         dDbT.ptr, Psp);
        }
    }
    return cudaGetLastError() == cudaSuccess;
}
#endif

#ifdef USE_SYCL
// D = C - B, S = C + B in FP32, then B = C; maxbits = largest |D| (bits as in k_pseudo_theta). Claude Generated (Dec 2026).
__global__ void k_density_split(const double* __restrict__ C, double* __restrict__ B, float* __restrict__ D, float* __restrict__ S,
                                size_t total, unsigned int* __restrict__ maxbits)
{
    float m = 0.0f;
    for (size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x; e < total; e += static_cast<size_t>(gridDim.x) * blockDim.x) {
        const double c = C[e], o = B[e];
        D[e] = static_cast<float>(c - o);
        S[e] = static_cast<float>(c + o);
        B[e] = c;
        m = fmaxf(m, fabsf(D[e]));
    }
    atomicMax(maxbits, __float_as_uint(m));
}

// As k_density_gather, but adds to the stored entries.
__global__ void k_density_gather_add(int e0, int ne, int j0, int ldt, const int* __restrict__ row, const int* __restrict__ col,
                                     const int* __restrict__ perm, const float* __restrict__ T, double* __restrict__ Psp)
{
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= ne) return;
    const int e = e0 + t, r = row[e], c = col[e];
    if (r < c) return;
    const double v = Psp[e] + T[static_cast<size_t>(r - j0) + static_cast<size_t>(c - j0) * ldt];
    Psp[e] = v;
    Psp[perm[e]] = v;
}

// P += T for the lower triangle of T, mirrored.
__global__ void k_density_add_lower(const float* __restrict__ T, double* __restrict__ P, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y * blockDim.y + threadIdx.y;
    if (i >= n || j > i) return;
    const size_t e = i + static_cast<size_t>(j) * n;
    const double v = P[e] + T[e];
    P[e] = v;
    P[j + static_cast<size_t>(i) * n] = v;
}

bool XtbGpuContext::Impl::densityKeepBase(int n, int ncol)
{
    dens_base_ncol = 0;
    if (!(stepShort() & 4) || !pseudoOccupied(ncol)) return true;
    const size_t nc = static_cast<size_t>(n) * ncol;
    try { dDensBase.ensure(static_cast<int>(nc)); } catch (...) { return true; }   // without it the next density is a full one
    if (cudaMemcpyAsync(dDensBase.ptr, dC.ptr, sizeof(double) * nc, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return false;
    dens_base_ncol = ncol;
    return true;
}

/**
 * Closed-shell density from the previous one (Claude Generated, Dec 2026). With all occupations 2,
 *     2 C C^T - 2 B B^T = D S^T + S D^T,   D = C - B,  S = C + B  (occupied columns).
 * B and the stored density are FP64, D is formed in FP64. Close to convergence D is small, so the FP32 products leave an error of
 * 1e-7 |D| where the FP32 product C C^T leaves 1e-7. 1 = done, 0 = not applicable (density untouched), -1 = failed.
 */
int XtbGpuContext::Impl::densityDelta(int n, int ncol)
{
    if (dens_base_split && last_dq < 1.0e-6) return 0;   // tight threshold: the base has to be an FP64 product
    if (dens_base_ncol != ncol || ncol <= 0 || !dDensBase.ptr || !(stepShort() & 4) || !pseudoOccupied(ncol)) return 0;
    const size_t nc = static_cast<size_t>(n) * ncol;
    const int nb = std::min(1024, n), b = 256;
    dens_base_ncol = 0;
    try {
        dDbCwf.ensure(static_cast<int>(nc)); dDbCf.ensure(static_cast<int>(nc)); dPsMax.ensure(1);
        dDbTf.ensure(sparse ? n * nb : n * n);
    } catch (...) { return 0; }
    dPsMax.zero(1, stream);
    k_density_split<<<1024, b, 0, stream>>>(dC.ptr, dDensBase.ptr, dDbCf.ptr, dDbCwf.ptr, nc, dPsMax.ptr);
    unsigned int maxbits = 0u;
    dPsMax.download(&maxbits, 1, stream);
    std::vector<int> cp;
    if (sparse) { cp.resize(n + 1); dSpColPtr.download(cp.data(), n + 1, stream); }
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    float max_d = 0.0f;
    std::memcpy(&max_d, &maxbits, sizeof(float));
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE density change: max |D| %.3g\n", static_cast<double>(max_d));
    if (!(max_d < 1.0e-2f)) return 0;
    const float one = 1.0f, zero = 0.0f, *D = dDbCf.ptr, *S = dDbCwf.ptr;
    PRODUCT_SCOPE(P_DENSITY_REST);
    if (!sparse) {
        if (syclrtSsyr2kLower(cublas, n, ncol, D, n, S, n, dDbTf.ptr, n) != CUBLAS_STATUS_SUCCESS) return -1;
        k_density_add_lower<<<grid_for_square(n), dim3(16, 16), 0, stream>>>(dDbTf.ptr, dP.ptr, n);
    } else if (const int rc = patternOuter(n, ncol, 1.0f, dDbCf.ptr, dDbCwf.ptr, true, dSpP.ptr)) {
        if (rc < 0) return -1;
    } else {
        for (int j = 0; j < n; j += nb) {
            const int w = std::min(nb, n - j), m = n - j, ne = cp[j + w] - cp[j];
            if (ne <= 0) continue;
            if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &one, D + j, n, S + j, n, &zero, dDbTf.ptr, m) != CUBLAS_STATUS_SUCCESS
                || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &one, S + j, n, D + j, n, &one, dDbTf.ptr, m) != CUBLAS_STATUS_SUCCESS)
                return -1;
            k_density_gather_add<<<(ne + b - 1) / b, b, 0, stream>>>(cp[j], ne, j, m, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr, dDbTf.ptr, dSpP.ptr);
        }
    }
    if (cudaGetLastError() != cudaSuccess) return -1;
    dens_base_ncol = ncol;
    return 1;
}
#endif

#ifdef USE_SYCL
// Row sums Q[i] = sum_k C_ik^2 and the grid of row i, H[i] = 2^-12 times the next power of two above sqrt(Q[i]).
__global__ void k_density_rows(const double* __restrict__ C, double* __restrict__ Q, double* __restrict__ H, int n, int ncol)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double q = 0.0;
    for (int k = 0; k < ncol; ++k) {
        const double c = C[i + static_cast<size_t>(k) * n];
        q += c * c;
    }
    Q[i] = q;
    double h = 1.0 / 4096.0;
    const double lim = 1.01 * sqrt(q) / 4096.0;
    while (h < lim && h < 1.0e6) h *= 2.0;
    while (0.5 * h >= lim && h > 1.0e-12) h *= 0.5;
    H[i] = h;
}

// G = C rounded to multiples of H[row] (rest = 0), or D = C - G and S = C + G (rest = 1).
__global__ void k_density_grid(const double* __restrict__ C, const double* __restrict__ H, float* __restrict__ GD, float* __restrict__ S,
                               int rest, int n, size_t total)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const double c = C[e], h = H[e % n], g = rint(c / h) * h;
    if (rest) { GD[e] = static_cast<float>(c - g); S[e] = static_cast<float>(c + g); }
    else GD[e] = static_cast<float>(g);
}

// P_ii = 2 Q[i]; colptr/row: pattern storage, nullptr = dense.
__global__ void k_density_set_diag(const double* __restrict__ Q, double* __restrict__ P, const int* __restrict__ colptr,
                                   const int* __restrict__ row, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    if (!colptr) { P[static_cast<size_t>(i) * (static_cast<size_t>(n) + 1)] = 2.0 * Q[i]; return; }
    for (int e = colptr[i]; e < colptr[i + 1]; ++e)
        if (row[e] == i) { P[e] = 2.0 * Q[i]; break; }
}

/**
 * Closed-shell density P = 2 C C^T from FP32 products (Claude Generated, Dec 2026). G = C with every row i rounded to multiples of
 * a power of two h_i:
 *     2 C C^T = 2 G G^T + D S^T + S D^T,   D = C - G,  S = C + G.
 * The terms of (G G^T)_ij are multiples of h_i h_j and, by Cauchy-Schwarz, every partial sum is below 2^24 h_i h_j with
 * h_i >= 2^-12 |C_i|: FP32 (24 bits) adds them without rounding, in any order. D is about 2^-13 |C_i| or smaller, so the rounding of its
 * products is far below that of an FP32 product C C^T (which loses 1e-6 of every diagonal element, always to the same side: 4e-4 Eh for
 * 1410 atoms). The diagonal is computed in FP64. Close to a tight threshold (max|dq| < 1e-6) the FP64 product is used.
 * 1 = done, 0 = not applicable (density untouched), -1 = failed.
 */
int XtbGpuContext::Impl::densitySplit(int n, int ncol)
{
    const int nb = std::min(1024, n), b = 256;
    if (!densitySplitWanted() || last_dq < 1.0e-6 || ncol <= 0 || !pseudoOccupied(ncol)) return 0;
    const size_t nc = static_cast<size_t>(n) * ncol;
    const int gc = static_cast<int>((nc + b - 1) / b);
    std::vector<int> cp;
    try {
        dDbCf.ensure(static_cast<int>(nc)); dDbCwf.ensure(static_cast<int>(nc)); dDbRow.ensure(2 * n);
        dDbTf.ensure(sparse ? n * nb : n * n);
        if (sparse) { dSpP.ensure(sp_nnz); cp.resize(n + 1); dSpColPtr.download(cp.data(), n + 1, stream); }
    } catch (...) { return 0; }
    if (cudaStreamSynchronize(stream) != cudaSuccess) return -1;
    const float one = 1.0f, two = 2.0f, zero = 0.0f, *G = dDbCf.ptr, *D = dDbCf.ptr, *S = dDbCwf.ptr;
    if (!sparse && cudaMemsetAsync(dP.ptr, 0, sizeof(double) * static_cast<size_t>(n) * n, stream) != cudaSuccess) return -1;
    k_density_rows<<<(n + b - 1) / b, b, 0, stream>>>(dC.ptr, dDbRow.ptr, dDbRow.ptr + n, n, ncol);
    SyclrtParts parts(0);   // rest = 0: exact sums on the grid
    for (int rest = 0; rest < 2; ++rest) {
        if (rest) parts.set(productParts(P_DENSITY_REST, n));
        k_density_grid<<<gc, b, 0, stream>>>(dC.ptr, dDbRow.ptr + n, dDbCf.ptr, dDbCwf.ptr, rest, n, nc);
        if (!sparse) {
            if ((rest ? syclrtSsyr2kLower(cublas, n, ncol, D, n, S, n, dDbTf.ptr, n)
                      : cublasSsyrk(cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, ncol, &two, G, n, &zero, dDbTf.ptr, n)) != CUBLAS_STATUS_SUCCESS)
                return -1;
            k_density_add_lower<<<grid_for_square(n), dim3(16, 16), 0, stream>>>(dDbTf.ptr, dP.ptr, n);
            continue;
        }
        if (const int rc = rest ? patternOuter(n, ncol, one, dDbCf.ptr, dDbCwf.ptr, true, dSpP.ptr)
                                : patternOuter(n, ncol, two, dDbCf.ptr, dDbCf.ptr, false, dSpP.ptr)) {
            if (rc < 0) return -1;
            continue;
        }
        for (int j = 0; j < n; j += nb) {
            const int w = std::min(nb, n - j), m = n - j, ne = cp[j + w] - cp[j], g = (ne + b - 1) / b;
            if (ne <= 0) continue;
            if (rest) {
                if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &one, D + j, n, S + j, n, &zero, dDbTf.ptr, m) != CUBLAS_STATUS_SUCCESS
                    || cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &one, S + j, n, D + j, n, &one, dDbTf.ptr, m) != CUBLAS_STATUS_SUCCESS)
                    return -1;
                k_density_gather_add<<<g, b, 0, stream>>>(cp[j], ne, j, m, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr, dDbTf.ptr, dSpP.ptr);
            } else {
                if (cublasSgemm(cublas, CUBLAS_OP_N, CUBLAS_OP_T, m, w, ncol, &two, G + j, n, G + j, n, &zero, dDbTf.ptr, m) != CUBLAS_STATUS_SUCCESS)
                    return -1;
                k_density_gather<float><<<g, b, 0, stream>>>(cp[j], ne, j, m, dSpRow.ptr, dSpCol.ptr, dSpPerm.ptr, dDbTf.ptr, dSpP.ptr);
            }
        }
    }
    k_density_set_diag<<<(n + b - 1) / b, b, 0, stream>>>(dDbRow.ptr, sparse ? dSpP.ptr : dP.ptr, sparse ? dSpColPtr.ptr : nullptr,
                                                         sparse ? dSpRow.ptr : nullptr, n);
    return cudaGetLastError() == cudaSuccess ? 1 : -1;
}
#endif

bool XtbGpuContext::residentDensityResident(int n, int ncol, double* band_out)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || !band_out) return false;
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const double one = 1.0, zero = 0.0;
    I.last_ncol = ncol;
#ifdef USE_SYCL
    if (I.split_on) {
        I.dSpP.ensure(I.sp_nnz);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        if (!I.split->density(I.dSpP.ptr, I.densityFP32(), !I.pseudo_occ64)) { I.last_error = "split orbitals: " + I.split->error(); return false; }
        I.p_dense_valid = false;
        I.profMark(I.densityFP32() ? "split orbitals: density, FP32" : "split orbitals: density");
        return populationsAndBand(n, band_out);
    }
    if (const int rc = I.densityDelta(n, ncol)) {
        if (rc < 0) return false;
        I.p_dense_valid = !I.sparse;
        I.profMark("scf: density, change in FP32");
        return populationsAndBand(n, band_out);
    }
    if (const int rc = I.densityFP32() ? 0 : I.densitySplit(n, ncol)) {
        if (rc < 0 || !I.densityKeepBase(n, ncol)) return false;
        I.dens_base_split = true;
        I.p_dense_valid = !I.sparse;
        I.profMark("scf: density, split FP32");
        return populationsAndBand(n, band_out);
    }
    I.dens_base_split = false;
#endif
    if (ncol > 0) {
        try { I.dCw.ensure(n * ncol); } catch (...) { return false; }   // n x ncol
    }
    // Claude Generated (Sep 2026): pattern density split over several GPUs (see
    // densityPatternDistributed); falls through to the single-device kernels below when it is
    // not configured or fails.
    const bool split_done = ncol > 0 && densityPatternDistributed(n, ncol);
    if (ncol > 0 && !split_done) {
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, stream>>>(I.dCw.ptr, I.dC.ptr, I.dOcc.ptr, n, ncol);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    if (split_done) {
        I.p_dense_valid = false;
    } else if (I.sparse) {
        // Claude Generated (Sep 2026): pattern-only density (see k_density_sp_sym). A row-major
        // variant (contiguous rows, occ applied in the kernel) was measured 8x slower on polymer
        // (4.69 vs 0.60 s over 12 SCF steps) and dropped.
        try { I.dSpP.ensure(I.sp_nnz); } catch (...) { return false; }
        if (ncol > 0) {
#ifdef USE_SYCL
            // FP64: the products over all rows only pay when the pattern is dense enough (gfn1 22.8 %, gfn2 15.8 %)
            const bool blocks = I.densityFP32() || I.sp_nnz > 0.2 * n * n;
            const int two = I.densityFP32() ? I.twoDensity(n, ncol, I.dSpP.ptr) : 0;
            if (two < 0) return false;
            if (!two && blocks && !I.densityPatternBlocks(n, ncol, I.dSpP.ptr, I.densityFP32())) return false;
            if (!blocks)
#endif
            {
#ifndef USE_SYCL
            static const char* tiles_env = std::getenv("CURCUMA_GPU_DENSITY_TILES");
            // unset = on from 4000 basis functions (Jan 2027, A4500: 2 % slower at 3000, whole run 12-17 % shorter at 6100); 0 = off
            const bool forced = tiles_env && *tiles_env && *tiles_env != '0';
            bool tiles = forced || (!(tiles_env && *tiles_env) && n >= 4000);
            const bool check = forced && std::strcmp(tiles_env, "check") == 0;
            if (tiles && !I.patternDensityTiles(n, ncol, I.dSpP.ptr)) {
                if (forced) return false;
                tiles = false;   // no room for the tile lists: the plain kernel
            }
            std::vector<double> by_tiles;
            if (check) {
                by_tiles.resize(I.sp_nnz);
                I.dSpP.download(by_tiles.data(), I.sp_nnz, stream);
                if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
            }
            if (!tiles || check)
#endif
            {
            const int bs = 256;
            k_density_sp_sym<<<(I.sp_nup + bs - 1) / bs, bs, 0, stream>>>(
                I.sp_nup, I.dSpUp.ptr, I.dSpRow.ptr, I.dSpCol.ptr, I.dSpPerm.ptr, I.dCw.ptr, I.dC.ptr, n, ncol, I.dSpP.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
            }
#ifndef USE_SYCL
            if (check) {
                std::vector<double> plain(I.sp_nnz);
                I.dSpP.download(plain.data(), I.sp_nnz, stream);
                if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
                double m = 0.0;
                for (size_t e = 0; e < plain.size(); ++e) m = std::max(m, std::abs(plain[e] - by_tiles[e]));
                std::fprintf(stderr, "[density tiles check] max |dP| %.2e\n", m);
            }
#endif
            }
        } else {
            I.dSpP.zero(I.sp_nnz, stream);
        }
        I.p_dense_valid = false;
    } else if (ncol > 0 && I.dens_compl && I.res_occ_all_two && ncol < n && I.c_cols_valid == n
               && I.densityComplement(n, ncol)) {   // R3: P = 2 (S^-1 - C_v C_v^T), any failure takes the GEMM
        I.p_dense_valid = true;
    } else if (ncol > 0) {
        if (Impl::densitySyrkWanted()) {
            if (!I.densitySyrk(n, ncol)) return false;
        } else if (cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol,
                        &one, I.dCw.ptr, n, I.dC.ptr, n,
                        &zero, I.dP.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
        I.p_dense_valid = true;
    } else {
        if (cudaMemsetAsync(I.dP.ptr, 0, sizeof(double) * static_cast<size_t>(n) * n, stream) != cudaSuccess)
            return false;
        I.p_dense_valid = true;
    }
#ifdef USE_SYCL
    if (I.densityFP32()) I.dens_base_ncol = 0;
    else if (!I.densityKeepBase(n, ncol)) return false;
    I.profMark(I.densityFP32() ? "scf: density, FP32" : "scf: density, FP64");
#endif
    return populationsAndBand(n, band_out);
}

// Claude Generated (Sep 2026): rebuild the dense density from the resident eigenvectors and
// occupations of the last step when the loop only kept it on the screened pattern.
bool XtbGpuContext::ensureDenseDensity(int n)
{
    Impl& I = *m_impl;
    if (!I.sparse || I.p_dense_valid) return true;
    cudaStream_t stream = I.stream;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    try { I.dP.ensure(static_cast<int>(nn)); } catch (...) { return false; }
    const int ncol = I.last_ncol;
    if (ncol > 0) {
        try { I.dCw.ensure(n * ncol); } catch (...) { return false; }
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, stream>>>(I.dCw.ptr, I.dC.ptr, I.dOcc.ptr, n, ncol);
        if (cudaGetLastError() != cudaSuccess) return false;
        const double one = 1.0, zero = 0.0;
        if (cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol,
                        &one, I.dCw.ptr, n, I.dC.ptr, n, &zero, I.dP.ptr, n) != CUBLAS_STATUS_SUCCESS)
            return false;
    } else if (cudaMemsetAsync(I.dP.ptr, 0, sizeof(double) * nn, stream) != cudaSuccess) {
        return false;
    }
    I.p_dense_valid = true;
    return true;
}

bool XtbGpuContext::residentFinalize(double* P_colmajor, double* C_colmajor, int n)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || !P_colmajor || !C_colmajor)
        return false;
    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
#ifdef USE_SYCL
    if (m_impl->split_on) { m_impl->last_error = "split orbitals: no dense orbitals or density for the host"; return false; }
#endif
    m_impl->releaseEigenWorkspaces();   // SCF finished; see releaseEigenWorkspaces
    if (!ensureDenseDensity(n)) return false;
    m_impl->dP.download(P_colmajor, static_cast<int>(nn), stream);
    m_impl->dC.download(C_colmajor, static_cast<int>(nn), stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::residentDensityDiagonal(double* diagonal, int n)
{
    Impl& I = *m_impl;
    if (!ok() || n <= 0 || n != I.resident_n || !diagonal || !ensureDenseDensity(n)) return false;
    try {
        I.dPbcWocc.ensure(n);
        k_get_diag<<<(n + 127) / 128, 128, 0, I.stream>>>(n, I.dP.ptr, I.dPbcWocc.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.dPbcWocc.download(diagonal, n, I.stream);
    } catch (...) { return false; }
    return cudaStreamSynchronize(I.stream) == cudaSuccess;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5b): energy-weighted density of the periodic host gradient from the
// eigenvectors that stay resident after residentFinalize: Cw = C(:, 0:ncol) diag(w), W = Cw C(:, 0:ncol)^T (dgemm,
// the statement of the cell-free device gradient). Own buffers; dC is only read.
bool XtbGpuContext::residentEnergyWeightedDensity(const double* w, int ncol, int n, double* W_colmajor)
{
    Impl& I = *m_impl;
    if (!ok() || !I.cublas || n <= 0 || n != I.resident_n || ncol <= 0 || ncol > n || !w || !W_colmajor)
        return false;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    if (nn > static_cast<size_t>(INT_MAX) || I.dC.n < static_cast<int>(nn)) return false;
    cudaStream_t stream = I.stream;
    bool okk = true;
    try {
        I.dPbcWocc.upload(w, ncol, stream);
        I.dPbcCw.ensure(n * ncol);
        I.dPbcWmat.ensure(static_cast<int>(nn));
        if (!I.c_exact_eigenvectors) {
            okk = rotatedWeightedDensity(n, w, ncol, I.basis_is_gfn2 != 0);
        } else {
            const dim3 block(16, 16);
            const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
            k_scale_cols<<<grid, block, 0, stream>>>(I.dPbcCw.ptr, I.dC.ptr, I.dPbcWocc.ptr, n, ncol);
            if (cudaGetLastError() != cudaSuccess) okk = false;
            const double one = 1.0, zero = 0.0;
            if (okk && cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol, &one, I.dPbcCw.ptr, n, I.dC.ptr, n,
                                   &zero, I.dPbcWmat.ptr, n) != CUBLAS_STATUS_SUCCESS)
                okk = false;
        }
        if (okk && cudaMemcpyAsync(W_colmajor, I.dPbcWmat.ptr, nn * sizeof(double), cudaMemcpyDeviceToHost, stream)
                       != cudaSuccess)
            okk = false;
    } catch (...) {
        okk = false;
    }
    okk = (cudaStreamSynchronize(stream) == cudaSuccess) && okk;
    I.dPbcCw.free();
    I.dPbcWmat.free();
    return okk;
}

/* ====================================================================== *
 *  Device-resident GFN2 multipole (Stage 2b). Layered on residentBegin.
 * ====================================================================== */

bool XtbGpuContext::residentBeginMultipole(const double* dp_int3, const double* qp_int6,
                                           const int* ao2at, int n, int nat)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || nat <= 0
        || !dp_int3 || !qp_int6 || !ao2at)
        return false;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    try {
        // Geometry-constant multipole integrals (3·nn / 6·nn) + AO→atom map.
        m_impl->dDpInt.upload(dp_int3, static_cast<int>(3 * nn), m_impl->stream);
        m_impl->dQpInt.upload(qp_int6, static_cast<int>(6 * nn), m_impl->stream);
        m_impl->dAo2at.upload(ao2at, n, m_impl->stream);
        // Per-iteration multipole potentials / atomic moments.
        m_impl->dVdp.ensure(3 * nat);
        m_impl->dVqp.ensure(6 * nat);
        m_impl->dDpAt.ensure(3 * nat);
        m_impl->dQpAt.ensure(6 * nat);
    } catch (...) {
        return false;
    }
    m_impl->resident_nat = nat;
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::residentSolveMultipole(const double* v_ao, const double* v_dp,
                                           const double* v_qp, int n, double* eps_out,
                                           bool fp32, int n_eig)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || m_impl->resident_nat <= 0
        || !v_ao || !v_dp || !v_qp || !eps_out)
        return false;
    cudaStream_t stream = m_impl->stream;
    const int nat = m_impl->resident_nat;

    // Upload the iteration's potentials (isotropic AO + anisotropic multipole).
    m_impl->dVao.upload(v_ao, n, stream);
    m_impl->dVdp.upload(v_dp, 3 * nat, stream);
    m_impl->dVqp.upload(v_qp, 6 * nat, stream);

    // F = H0 − ½·S·(v_ao⊕v_ao) into dC, then add the GFN2 multipole contribution.
    m_impl->profMark("SCF step: host gap + upload v_ao/v_dp/v_qp");
    if (!buildFockIntoC(n, /*multipole=*/true))
        return false;
    m_impl->profMark("SCF step: Fock build (multipole)");

    return eigensolveResidentFock(eps_out, fp32, n_eig);
}

bool XtbGpuContext::residentMultipoleMoments(double* dp_at3, double* qp_at6, int n, int nat)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || nat != m_impl->resident_nat
        || !dp_at3 || !qp_at6)
        return false;
    cudaStream_t stream = m_impl->stream;

    if (!multipoleMomentsResident(n, nat))
        return false;

    m_impl->dDpAt.download(dp_at3, 3 * nat, stream);
    m_impl->dQpAt.download(qp_at6, 6 * nat, stream);
    const bool mom_ok = cudaStreamSynchronize(stream) == cudaSuccess;
    m_impl->profMark("SCF step: multipole moments");
    return mom_ok;
}

/* ====================================================================== *
 *  Spin polarisation (Claude Generated, Nov 2026; docs/SPIN_POLARISATION.md)
 *
 *  Device side of the tblite spin-polarization container on the host-driven
 *  resident loop. The host builds the spin potential u_l = sum_l' W_ll' m_l'
 *  and passes v_ao -/+ u_ao to the existing Fock builders, because
 *    F^alpha = H0 - 1/2 S ((v-u)_mu + (v-u)_nu),  F^beta = ... (v+u) ...
 *  equals F +- 1/2 S (u_mu + u_nu). These functions only keep the two orbital
 *  sets apart and form P = Pa + Pb, Pm = Pa - Pb and the spin-weighted W.
 * ====================================================================== */

// P (in: Pb, out: Pa + Pb) and Pm (in: Pa, out: Pa - Pb), element-wise over n*n entries.
__global__ void k_spin_combine(double* __restrict__ P, double* __restrict__ Pm, size_t nn)
{
    const size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nn) {
        const double pb = P[i], pa = Pm[i];
        P[i]  = pa + pb;
        Pm[i] = pa - pb;
    }
}

// W(i,j) -= 1/2 Pm(i,j) (u_i + u_j), column-major n x n: folds the spin term + Pm (u_a + u_b) of the
// overlap-gradient coefficient (sval = ... - 2 W ...) into W.
__global__ void k_spin_w_shift(double* __restrict__ W, const double* __restrict__ Pm,
                               const double* __restrict__ u, int n)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int j = blockIdx.y * blockDim.y + threadIdx.y;
    if (i < n && j < n) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        W[idx] -= 0.5 * Pm[idx] * (u[i] + u[j]);
    }
}

bool XtbGpuContext::residentSpinKeepAlpha(int n)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n) return false;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    try { m_impl->dCa.ensure(static_cast<int>(nn)); } catch (...) { return false; }
    return cudaMemcpyAsync(m_impl->dCa.ptr, m_impl->dC.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice,
                           m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::residentDensitySpin(const double* occ_a, int ncol_a, const double* occ_b, int ncol_b,
                                        int n, double* pop_ao_out, double* spop_ao_out, double* band_out)
{
    Impl& I = *m_impl;
    if (!ok() || n <= 0 || n != I.resident_n || !pop_ao_out || !spop_ao_out || !band_out
        || ncol_a < 0 || ncol_a > n || ncol_b < 0 || ncol_b > n || I.dCa.n < n * n)
        return false;
    cudaStream_t stream = I.stream;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    const double one = 1.0, zero = 0.0;
    try {
        I.dP.ensure(static_cast<int>(nn));
        I.dPm.ensure(static_cast<int>(nn));
        I.dPopM.ensure(n);
        const int ncw = std::max(std::max(ncol_a, ncol_b), 1);
        I.dCw.ensure(n * ncw);
    } catch (...) { return false; }

    // P_s = C_s diag(f_s) C_s^T over the leading ncol_s columns (same GEMM as residentDensity).
    auto channel = [&](const double* occ, int ncol, const double* C, double* Pout) -> bool {
        if (ncol <= 0)
            return cudaMemsetAsync(Pout, 0, sizeof(double) * nn, stream) == cudaSuccess;
        // dOcc is reused by the second channel: wait until the first one has consumed it (the
        // synchronous upload does not order against this stream on every runtime).
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        I.dOcc.upload(occ, ncol, stream);
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, stream>>>(I.dCw.ptr, C, I.dOcc.ptr, n, ncol);
        if (cudaGetLastError() != cudaSuccess) return false;
        return cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol, &one, I.dCw.ptr, n, C, n,
                           &zero, Pout, n) == CUBLAS_STATUS_SUCCESS;
    };
    if (!channel(occ_b, ncol_b, I.dC.ptr, I.dP.ptr)) return false;    // dP  <- Pb
    if (!channel(occ_a, ncol_a, I.dCa.ptr, I.dPm.ptr)) return false;  // dPm <- Pa
    const int b = 256;
    k_spin_combine<<<static_cast<unsigned>((nn + b - 1) / b), b, 0, stream>>>(I.dP.ptr, I.dPm.ptr, nn);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.p_dense_valid = true;
    I.last_ncol = 0;   // dP is not C diag(occ) C^T of one set; ensureDenseDensity must not rebuild it

    // Charge populations + band energy from P (dense or screened storage, as residentDensity).
    if (!populationsAndBand(n, band_out)) return false;
    // Spin populations from Pm with the same kernel pair.
    const int b1 = 128;
    if (I.sparse)
        k_pop_ao_sp<<<(n + b1 - 1) / b1, b1, 0, stream>>>(I.dPopM.ptr, I.dPm.ptr, I.dSpS.ptr,
                                                         I.dSpRow.ptr, I.dSpColPtr.ptr, I.dSpPerm.ptr, n);
    else
        k_pop_ao<<<(n + b1 - 1) / b1, b1, 0, stream>>>(I.dPopM.ptr, I.dPm.ptr, I.dS.ptr, n);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.dPop.download(pop_ao_out, n, stream);
    I.dPopM.download(spop_ao_out, n, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

#ifdef USE_SYCL
// P (in: P_b, out: (P_a + P_b)/2) and Pm (in: P_a, out: (P_a - P_b)/2), P_s the density of the closed shell of spin s (Claude Generated, Dec 2026).
__global__ void k_spin_mean(double* __restrict__ P, double* __restrict__ Pm, size_t nn)
{
    const size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < nn) {
        const double pb = P[i], pa = Pm[i];
        P[i]  = 0.5 * (pa + pb);
        Pm[i] = 0.5 * (pa - pb);
    }
}

bool XtbGpuContext::useSpinChannels(double n_alpha, double n_beta, double Tele, double last_dq, bool first)
{
    if (!ok()) return false;
    Impl& I = *m_impl;
    if (first) {
        static const bool off = [] { const char* e = std::getenv("CURCUMA_GPU_SPIN_CHANNELS"); return e && *e == '0'; }();   // 0: two eigensolves per iteration
        const auto whole = [](double x) { return x >= 1.0 && std::fabs(x - std::round(x)) < 1.0e-9; };
        for (Impl::SpinChannel& c : I.spin) c = Impl::SpinChannel();
        I.spin_channels = !off && I.pseudo_enabled && I.resident_n >= Impl::pseudoEarlyMinNao() && whole(n_alpha) && whole(n_beta);
        I.spin_combined = false;
        I.dens_compl = false;
        I.scf_steps = 1;   // no orbitals carried over from the previous geometry
        I.spin[0].electrons = n_alpha;
        I.spin[1].electrons = n_beta;
        I.loop_Tele = Tele;
    }
    I.spin_last_dq = last_dq;
    return I.spin_channels;
}

bool XtbGpuContext::spinChannelSolve(int spin, const double* v_ao, const double* v_dp, const double* v_qp, int n, int nat, double* eps, bool fp32)
{
    Impl& I = *m_impl;
    if (!ok() || !I.spin_channels || n != I.resident_n || spin < 0 || spin > 1) return false;
    cudaStream_t stream = I.stream;
    const bool mp = v_dp && v_qp;
    Impl::SpinChannel& c = I.spin[spin];
    I.spin_combined = false;
    I.swapSpin(spin);
    I.spinLoop(spin, n);
    bool done = false;
    try {
        I.dC.ensure(n * n); I.dEps.ensure(n); I.dOcc.ensure(n); I.dVao.ensure(n); I.dOccA.ensure(n); I.dOccB.ensure(n); I.dOccNcol.ensure(1); I.dOccMu.ensure(1);
        if (!I.sparse) I.dP.ensure(n * n);
        c.v.assign(v_ao, v_ao + n);
        c.pop.resize(n);
        I.dVao.upload(c.v.data(), n, stream);
        if (mp && spin == 0) {
            I.dVdp.ensure(3 * nat); I.dVqp.ensure(6 * nat);
            I.dVdp.upload(v_dp, 3 * nat, stream);
            I.dVqp.upload(v_qp, 6 * nat, stream);
        }
        I.in_resident_step = true;
        done = buildFockIntoC(n, mp) && eigensolveResidentFock(eps, fp32, 0, true);
        I.in_resident_step = false;
        if (done && I.c_exact_eigenvectors) {   // new levels: which kind of rotation steps may follow
            const int no = I.loop_nocc_pairs;
            constexpr double wide = 0.04;       // Eh, at 300 K 40 kT: all occupations 2 or 0
            c.gap = no < n && eps[no] - eps[no - 1] > std::max(wide, 40.0 * I.loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB);
            I.spinLoop(spin, n);
        }
        if (done) {
            const int b = 256;
            const double kT = I.loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
            k_occupations_uhf<<<1, b, 2 * b * sizeof(double), stream>>>(I.dEps.ptr, I.dOcc.ptr, I.dOccA.ptr, I.dOccB.ptr, n, kT, c.electrons, c.electrons, I.dOccNcol.ptr);
            int ncol = n;
            I.dOccNcol.download(&ncol, 1, stream);
            done = cudaGetLastError() == cudaSuccess && cudaStreamSynchronize(stream) == cudaSuccess && ncol > 0 && ncol <= n;
            if (!I.c_exact_eigenvectors && !I.loop_open) ncol = I.loop_nocc_pairs;
            I.step_fp32 = fp32;
            done = done && residentDensityResident(n, ncol, &c.band) && (!mp || multipoleMomentsResident(n, nat));
            if (done) {
                I.dPop.download(c.pop.data(), n, stream);
                if (mp) {
                    c.dp.resize(3 * nat); c.qp.resize(6 * nat);
                    I.dDpAt.download(c.dp.data(), 3 * nat, stream);
                    I.dQpAt.download(c.qp.data(), 6 * nat, stream);
                }
                done = cudaStreamSynchronize(stream) == cudaSuccess;
            }
            I.profMark("scf: density and populations of one spin");
        }
    } catch (...) { done = false; I.in_resident_step = false; }
    I.swapSpin(spin);
    return done;
}

bool XtbGpuContext::spinChannelPopulations(int n, double* pop_ao, double* spop_ao, double* band)
{
    const Impl::SpinChannel &a = m_impl->spin[0], &b = m_impl->spin[1];
    if (static_cast<int>(a.pop.size()) != n || static_cast<int>(b.pop.size()) != n) return false;
    for (int i = 0; i < n; ++i) {
        pop_ao[i] = 0.5 * (a.pop[i] + b.pop[i]);
        spop_ao[i] = 0.5 * (a.pop[i] - b.pop[i]);
    }
    *band = 0.5 * (a.band + b.band);
    return true;
}

bool XtbGpuContext::spinChannelMoments(int nat, double* dp_at, double* qp_at)
{
    const Impl::SpinChannel &a = m_impl->spin[0], &b = m_impl->spin[1];
    if (a.dp.size() != 3 * static_cast<size_t>(nat) || b.dp.size() != a.dp.size()) return false;
    for (int i = 0; i < 3 * nat; ++i) dp_at[i] = 0.5 * (a.dp[i] + b.dp[i]);
    for (int i = 0; i < 6 * nat; ++i) qp_at[i] = 0.5 * (a.qp[i] + b.qp[i]);
    return true;
}

/// P and Pm of the converged SCF as dense matrices in dP and dPm.
bool XtbGpuContext::spinChannelDensity(int n)
{
    Impl& I = *m_impl;
    if (I.spin_combined) return true;
    cudaStream_t stream = I.stream;
    const size_t nn = static_cast<size_t>(n) * n;
    const int b = 256;
    for (int s = 0; s < 2; ++s) {
        I.swapSpin(s);
        const bool made = ensureDenseDensity(n);
        I.swapSpin(s);
        if (!made) return false;
    }
    std::swap(I.dPm, I.spin[0].dP);
    std::swap(I.dP, I.spin[1].dP);
    k_spin_mean<<<static_cast<unsigned>((nn + b - 1) / b), b, 0, stream>>>(I.dP.ptr, I.dPm.ptr, nn);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.p_dense_valid = true;
    I.last_ncol = 0;
    I.spin_combined = true;
    return true;
}

/// dW = (W_a + W_b)/2 - Pm (u_mu + u_nu)/2. After a rotation step W_s = C G C^T with G = 2 C^T F_s C among the full orbitals (their block of F is not diagonal).
bool XtbGpuContext::spinChannelWeightedDensity(const double* u_ao, int n)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const double one = 1.0, zero = 0.0, half = 0.5;
    if (!spinChannelDensity(n)) return false;
    I.releaseEigenWorkspaces();
    I.dW.ensure(n * n);
    if (cudaMemsetAsync(I.dW.ptr, 0, sizeof(double) * static_cast<size_t>(n) * n, stream) != cudaSuccess) return false;
    CudaBuffer<double> F, T, G, CG;
    for (int s = 0; s < 2; ++s) {
        Impl::SpinChannel& c = I.spin[s];
        const int no = c.last_ncol;
        if (no <= 0 || no > n) return false;
        T.ensure(n * no); G.ensure(no * no); CG.ensure(n * no);
        std::vector<double> e(n), occ(n);
        c.dEps.download(e.data(), n, stream);
        c.dOcc.download(occ.data(), n, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        for (int k = 0; k < no; ++k) e[k] *= occ[k];
        I.dOcc.upload(e.data(), no, stream);
        const double* C = c.dC.ptr;
        if (c.c_exact_eigenvectors) {
            const dim3 block(16, 16), grid((n + 15) / 16, (no + 15) / 16);
            k_scale_cols<<<grid, block, 0, stream>>>(CG.ptr, C, I.dOcc.ptr, n, no);
        } else {
            F.ensure(n * n);
            I.dVao.upload(c.v.data(), n, stream);
            std::swap(I.dC, F);
            const bool built = buildFockIntoC(n, I.basis_is_gfn2 && !c.dp.empty());
            std::swap(I.dC, F);
            if (!built || cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, n, &one, F.ptr, n, C, n, &zero, T.ptr, n) != CUBLAS_STATUS_SUCCESS
                || cublasDgemm(I.cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, n, &one, C, n, T.ptr, n, &zero, G.ptr, no) != CUBLAS_STATUS_SUCCESS) return false;
            k_fractional_weight<<<256, 256, 0, stream>>>(G.ptr, I.dOcc.ptr, no, c.fr_ready ? std::min(no, c.fr_full) : no);
            if (cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &one, C, n, G.ptr, no, &zero, CG.ptr, n) != CUBLAS_STATUS_SUCCESS) return false;
        }
        if (cudaGetLastError() != cudaSuccess
            || cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, no, &half, CG.ptr, n, C, n, &one, I.dW.ptr, n) != CUBLAS_STATUS_SUCCESS
            || cudaStreamSynchronize(stream) != cudaSuccess) return false;
    }
    I.dVao.upload(u_ao, n, stream);
    const dim3 block(16, 16), grid((n + 15) / 16, (n + 15) / 16);
    k_spin_w_shift<<<grid, block, 0, stream>>>(I.dW.ptr, I.dPm.ptr, I.dVao.ptr, n);
    if (cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess) return false;
    I.w_spin_override = true;
    return true;
}

bool XtbGpuContext::spinChannelEnergies(double* eps_a, double* eps_b, int n)
{
    Impl& I = *m_impl;
    if (!ok() || !I.spin_channels || n != I.resident_n || !I.spin[0].c_exact_eigenvectors || !I.spin[1].c_exact_eigenvectors) return false;
    I.spin[0].dEps.download(eps_a, n, I.stream);
    I.spin[1].dEps.download(eps_b, n, I.stream);
    return cudaStreamSynchronize(I.stream) == cudaSuccess;
}

/// Orbitals of both spins to the host, after rotation steps by an eigensolve of the last Fock matrices; P and Pm as well.
bool XtbGpuContext::spinChannelFinalize(double* P, double* Pm, double* Ca, double* Cb, int n)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    if (!spinChannelDensity(n)) return false;
    I.dP.download(P, n * n, stream);
    I.dPm.download(Pm, n * n, stream);
    std::vector<double> eps(n);
    for (int s = 0; s < 2; ++s) {
        Impl::SpinChannel& c = I.spin[s];
        if (!c.c_exact_eigenvectors) {
            const std::vector<double> v = c.v;
            I.swapSpin(s);
            I.dVao.upload(v.data(), n, stream);
            const bool solved = buildFockIntoC(n, I.basis_is_gfn2 && !c.dp.empty()) && eigensolveResidentFockFull(eps.data(), false, 0, true);
            I.c_exact_eigenvectors = solved;
            I.swapSpin(s);
            if (!solved) return false;
        }
        c.dC.download(s == 0 ? Ca : Cb, n * n, stream);
    }
    I.releaseEigenWorkspaces();
    return cudaStreamSynchronize(stream) == cudaSuccess;
}
#else
bool XtbGpuContext::useSpinChannels(double, double, double, double, bool) { return false; }
bool XtbGpuContext::spinChannelSolve(int, const double*, const double*, const double*, int, int, double*, bool) { return false; }
bool XtbGpuContext::spinChannelPopulations(int, double*, double*, double*) { return false; }
bool XtbGpuContext::spinChannelMoments(int, double*, double*) { return false; }
bool XtbGpuContext::spinChannelEnergies(double*, double*, int) { return false; }
#endif

bool XtbGpuContext::residentFinalizeSpin(double* P_colmajor, double* Pm_colmajor, double* Ca_colmajor,
                                         double* Cb_colmajor, int n)
{
    Impl& I = *m_impl;
#ifdef USE_SYCL
    if (ok() && I.spin_channels && n == I.resident_n && P_colmajor && Pm_colmajor && Ca_colmajor && Cb_colmajor) {
        try { return spinChannelFinalize(P_colmajor, Pm_colmajor, Ca_colmajor, Cb_colmajor, n); } catch (...) { return false; }
    }
#endif
    if (!ok() || n <= 0 || n != I.resident_n || !P_colmajor || !Pm_colmajor || !Ca_colmajor || !Cb_colmajor
        || I.dPm.n < n * n || I.dCa.n < n * n)
        return false;
    cudaStream_t stream = I.stream;
    const int nn = n * n;
    I.releaseEigenWorkspaces();   // SCF finished, as residentFinalize
    I.dP.download(P_colmajor, nn, stream);
    I.dPm.download(Pm_colmajor, nn, stream);
    I.dCa.download(Ca_colmajor, nn, stream);
    I.dC.download(Cb_colmajor, nn, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::spinWeightedDensity(const double* we_a, int ncol_a, const double* we_b, int ncol_b,
                                        const double* u_ao, int n)
{
    Impl& I = *m_impl;
    I.w_spin_override = false;
#ifdef USE_SYCL
    if (ok() && I.spin_channels && n == I.resident_n && n == I.basis_nao && u_ao) {
        try { return spinChannelWeightedDensity(u_ao, n); } catch (...) { return false; }
    }
#endif
    if (!ok() || n <= 0 || n != I.resident_n || n != I.basis_nao || !u_ao
        || ncol_a < 0 || ncol_a > n || ncol_b < 0 || ncol_b > n
        || I.dPm.n < n * n || I.dCa.n < n * n || I.dC.n < n * n)
        return false;
    cudaStream_t stream = I.stream;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    const double one = 1.0;
    try {
        I.releaseEigenWorkspaces();
        I.dW.ensure(static_cast<int>(nn));
        I.dCw.ensure(n * std::max(std::max(ncol_a, ncol_b), 1));
        I.dVao.ensure(n);
    } catch (...) { return false; }
    if (cudaMemsetAsync(I.dW.ptr, 0, sizeof(double) * nn, stream) != cudaSuccess) return false;
    // W += C_s diag(f_s eps_s) C_s^T for both spins (beta = dC, alpha = dCa).
    auto channel = [&](const double* we, int ncol, const double* C) -> bool {
        if (ncol <= 0) return true;
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;   // dOcc reused, see residentDensitySpin
        I.dOcc.upload(we, ncol, stream);
        const dim3 block(16, 16);
        const dim3 grid((n + block.x - 1) / block.x, (ncol + block.y - 1) / block.y);
        k_scale_cols<<<grid, block, 0, stream>>>(I.dCw.ptr, C, I.dOcc.ptr, n, ncol);
        if (cudaGetLastError() != cudaSuccess) return false;
        return cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol, &one, I.dCw.ptr, n, C, n,
                           &one, I.dW.ptr, n) == CUBLAS_STATUS_SUCCESS;
    };
    if (!channel(we_a, ncol_a, I.dCa.ptr) || !channel(we_b, ncol_b, I.dC.ptr)) return false;
    // Spin term: dVao is overwritten by computeGradient's v_ao upload afterwards, so it can carry u here.
    I.dVao.upload(u_ao, n, stream);
    const dim3 block(16, 16);
    const dim3 grid((n + block.x - 1) / block.x, (n + block.y - 1) / block.y);
    k_spin_w_shift<<<grid, block, 0, stream>>>(I.dW.ptr, I.dPm.ptr, I.dVao.ptr, n);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    I.w_spin_override = true;
    return true;
}

/* ====================================================================== *
 *  Device-side integral build (Stage 3).
 * ====================================================================== */

size_t XtbGpuContext::estimateResidentBytes(int nat, int nsh, int nao, bool is_gfn2) const
{
    return estimateStorageBytes(nat, nsh, nao, is_gfn2, 0.0);
}

size_t XtbGpuContext::estimateStorageBytes(int nat, int nsh, int nao, bool is_gfn2, double nnz) const
{
    if (!ok() || nao <= 0) return 0;
    const double nn = static_cast<double>(nao) * nao;
    // cuSOLVER workspace sizes for this n (queries only; the array arguments are not read).
    int lw_syevd = 0, lw_ssyevd = 0, lw_potrf = 0;
    cusolverDnDsyevd_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
                                nao, nullptr, nao, nullptr, &lw_syevd);
    cusolverDnSsyevd_bufferSize(m_impl->cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
                                nao, nullptr, nao, nullptr, &lw_ssyevd);
    cusolverDnDpotrf_bufferSize(m_impl->cusolver, CUBLAS_FILL_MODE_LOWER, nao, nullptr, nao, &lw_potrf);

    double doubles = 0.0;
    // Claude Generated (Sep 2026): peak of the resident SCF (the gradient frees the eigensolver
    // workspaces before it allocates W, so it stays below this).
    if (nnz > 0.0) {
        doubles += nn;                                    // L (dense Cholesky factor)
        doubles += 3.0 * nnz + 1.5 * nnz;                 // S, H0, scratch + row/col/perm indices
    } else {
        doubles += 3.0 * nn;                              // S, H0, L
    }
    doubles += 3.0 * nn;                                  // C (holds F), P, Cw (<= n x n)
    // Only one precision's eigensolver workspace exists at a time.
    const double fp64_work = static_cast<double>(lw_syevd);
    const double fp32_work = nn + 0.5 * lw_ssyevd;        // F + L copies (2 x nn/2) + ssyevd work
    doubles += std::max(fp64_work, fp32_work) + lw_potrf;
    doubles += static_cast<double>(nsh) * nsh;            // Coulomb gamma
    doubles += 2.0 * (static_cast<double>(nat) + 1.0) * (nat + 1.0);  // D4-EEQ LU + getrf work
    if (is_gfn2) {
        doubles += 9.0 * (nnz > 0.0 ? nnz : nn);          // dipole (3) + quadrupole (6) integrals
        const double amat = 18.0 * static_cast<double>(nat) * nat;
        if (amat * sizeof(double) <= 1.0e9) doubles += amat;  // else rebuilt on the fly
    }
    doubles += 64.0 * (nao + nsh + nat) + 32.0 * 1024 * 1024;  // vectors + slack
    return static_cast<size_t>(doubles * sizeof(double));
}

std::string XtbGpuContext::profileReport() const
{
    if (!m_impl || !m_impl->prof || m_impl->prof_names.empty()) return {};
    std::string out = "GPU phase profile (CURCUMA_GPU_PROFILE, stream-synchronised; indented rows are\n"
                      "sub-phases already counted in the row above; mem = device memory in use):\n";
    double total = 0.0;
    for (size_t i = 0; i < m_impl->prof_ms.size(); ++i)
        if (m_impl->prof_names[i].rfind("  ", 0) != 0) total += m_impl->prof_ms[i];
    char line[200];
    for (size_t i = 0; i < m_impl->prof_names.size(); ++i) {
        std::snprintf(line, sizeof(line), "  %-44s %11.1f ms %6.1f %%  %5d calls  mem %7.0f MiB\n",
                      m_impl->prof_names[i].c_str(), m_impl->prof_ms[i],
                      total > 0 ? 100.0 * m_impl->prof_ms[i] / total : 0.0, m_impl->prof_calls[i],
                      m_impl->prof_mem_mib[i]);
        out += line;
    }
    std::snprintf(line, sizeof(line), "  %-44s %11.1f ms\n", "sum", total);
    out += line;
    return out;
}

void XtbGpuContext::setSparseIntegrals(int mode)
{
    if (m_impl) m_impl->sparse_mode = std::max(0, std::min(2, mode));
}
bool XtbGpuContext::sparseIntegrals() const { return m_impl && m_impl->sparse; }
double XtbGpuContext::sparseFraction() const { return m_impl ? m_impl->sp_fraction : 1.0; }
double XtbGpuContext::sparseCutoffBohr() const { return m_impl ? m_impl->sp_rmax : 0.0; }

void XtbGpuContext::setDistributedEigensolver(const std::vector<int>& devices,
                                              const std::string& backend, int block, int min_nao,
                                              bool fp32, bool verify)
{
    if (!m_impl) return;
    m_impl->dist.reset();
    bindDevice();
    m_impl->dist_devices.clear();
    int count = 0;
    cudaGetDeviceCount(&count);
    for (int d : devices) {
        if (d < 0) {   // "all"
            m_impl->dist_devices.clear();
            for (int i = 0; i < count; ++i) m_impl->dist_devices.push_back(i);
            break;
        }
        if (d < count && std::find(m_impl->dist_devices.begin(), m_impl->dist_devices.end(), d)
                             == m_impl->dist_devices.end())
            m_impl->dist_devices.push_back(d);
    }
    m_impl->dist_backend = backend.empty() ? std::string("auto") : backend;
    m_impl->dist_block = block > 0 ? block : 128;
    m_impl->dist_min_nao = std::max(0, min_nao);
    m_impl->dist_fp32 = fp32;
    m_impl->dist_verify = verify;
    m_impl->dist_fp32_state = 0;
    m_impl->dist_fp64_state = 0;
    m_impl->dist_failed = false;
    m_impl->dist_solves = 0;
    m_impl->dist_status.clear();
}

void XtbGpuContext::setDensityDevices(const std::vector<int>& devices, int min_nao)
{
    if (!m_impl) return;
    bindDevice();
    m_impl->releaseDensityHelpers();
    m_impl->dens_devices.clear();
    m_impl->dens_failed = false;
    m_impl->dens_steps = 0;
    m_impl->dens_min_nao = std::max(0, min_nao);
    int count = 0;
    cudaGetDeviceCount(&count);
    for (int d : devices) {
        if (d < 0) {   // "all"
            m_impl->dens_devices.clear();
            for (int i = 0; i < count; ++i)
                if (i != m_impl->device) m_impl->dens_devices.push_back(i);
            return;
        }
        if (d >= 0 && d < count && d != m_impl->device
            && std::find(m_impl->dens_devices.begin(), m_impl->dens_devices.end(), d)
                   == m_impl->dens_devices.end())
            m_impl->dens_devices.push_back(d);
    }
}

std::string XtbGpuContext::densityDevicesStatus() const
{
    if (!m_impl || m_impl->dens_devices.empty()) return {};
    if (m_impl->dens_steps == 0 && !m_impl->dens_failed)
        return "not used (" + (m_impl->dens_skip_reason.empty()
            ? std::string("never reached: only the GFN2 resident SCF loop splits the density, GFN1 has no such path")
            : m_impl->dens_skip_reason) + ")";
    if (m_impl->dens_failed)
        return "failed (" + m_impl->dens_error + "); single-device density from here on";
    std::string list = std::to_string(m_impl->device);
    for (int d : m_impl->dens_devices) list += "," + std::to_string(d);
    return "pattern density on devices [" + list + "], " + std::to_string(m_impl->dens_steps) + " steps";
}

std::string XtbGpuContext::distributedEigensolverDegradation() const
{
    return m_impl ? m_impl->dist_degrade : std::string();
}

std::string XtbGpuContext::distributedEigensolverStatus() const
{
    if (!m_impl || m_impl->dist_devices.size() < 2) return {};
    if (!m_impl->dist_status.empty()) return m_impl->dist_status;
    if (!m_impl->dist)
        return "not used (nao below gpu_eigensolver_min_nao = " + std::to_string(m_impl->dist_min_nao) + ")";
    return std::string(m_impl->dist->name()) + " on " + std::to_string(m_impl->dist->deviceCount())
        + " GPUs, " + std::to_string(m_impl->dist_solves) + " solves"
        + (m_impl->dist_verify ? " (each verified)" : " (verification off)")
        + (m_impl->dist_potrf > 0 ? ", " + std::to_string(m_impl->dist_potrf) + " Cholesky factorisation(s) of S (checked)"
                                  : std::string())
        + (m_impl->dist_potrf_status.empty() ? std::string() : "; " + m_impl->dist_potrf_status);
}

void XtbGpuContext::setMemoryCheck(bool on)
{
    if (m_impl) m_impl->memory_check = on;
}

std::string XtbGpuContext::lastError() const
{
    return m_impl ? m_impl->last_error : std::string();
}

bool XtbGpuContext::beginBasis(const XtbGpuBasisData& b)
{
    if (m_impl) { m_impl->pat_ready = false; m_impl->shcell_xyz.clear(); }
#ifdef USE_SYCL
    if (m_impl) m_impl->frag_failed = false;
#endif
    if (!ok() || b.nat <= 0 || b.nsh <= 0 || b.nao <= 0 || b.nprim_total <= 0
        || !b.z || !b.sh2at || !b.ang_sh || !b.iao_sh || !b.nao_sh
        || !b.sh_nprim || !b.sh_prim_off || !b.prim_alpha || !b.prim_coeff
        || !b.sh_zeta || !b.selfenergy || !b.kcn || !b.shpoly)
        return false;
    m_impl->last_error.clear();

    // A new basis size invalidates every large buffer (and the memory check, which now runs
    // in computeIntegrals once the geometry - hence the screened pair count - is known).
    if (b.nao != m_impl->basis_nao)
        m_impl->releaseLarge();

    ensureStage3Constants();
    try {
        // Molecule-constant uploads (synchronous memcpy inside CudaBuffer::upload).
        m_impl->h_sh_ang.assign(b.ang_sh, b.ang_sh + b.nsh);
        m_impl->h_sh_iao.assign(b.iao_sh, b.iao_sh + b.nsh);
        m_impl->h_sh_nprim.assign(b.sh_nprim, b.sh_nprim + b.nsh);
        m_impl->h_at_sh0.assign(b.nat + 1, 0);
        for (int is = 0; is < b.nsh; ++is) ++m_impl->h_at_sh0[b.sh2at[is] + 1];
        for (int a = 0; a < b.nat; ++a) m_impl->h_at_sh0[a + 1] += m_impl->h_at_sh0[a];
        m_impl->dZ.upload(b.z, b.nat, m_impl->stream);
        m_impl->dSh2at.upload(b.sh2at, b.nsh, m_impl->stream);
        m_impl->dAng.upload(b.ang_sh, b.nsh, m_impl->stream);
        m_impl->dIaoSh.upload(b.iao_sh, b.nsh, m_impl->stream);
        m_impl->dNaoSh.upload(b.nao_sh, b.nsh, m_impl->stream);
        m_impl->dShNprim.upload(b.sh_nprim, b.nsh, m_impl->stream);
        m_impl->dShPrimOff.upload(b.sh_prim_off, b.nsh, m_impl->stream);
        m_impl->dPrimAlpha.upload(b.prim_alpha, b.nprim_total, m_impl->stream);
        m_impl->dPrimCoeff.upload(b.prim_coeff, b.nprim_total, m_impl->stream);
        m_impl->dShZeta.upload(b.sh_zeta, b.nsh, m_impl->stream);
        m_impl->dSelfE0.upload(b.selfenergy, b.nsh, m_impl->stream);
        m_impl->dKcn.upload(b.kcn, b.nsh, m_impl->stream);
        m_impl->dShpoly.upload(b.shpoly, b.nsh, m_impl->stream);
        if (b.shell_hardness) m_impl->dHardness.upload(b.shell_hardness, b.nsh, m_impl->stream);
        if (b.rep_alpha) m_impl->dRepAlpha.upload(b.rep_alpha, b.nat, m_impl->stream);
        if (b.rep_zeff)  m_impl->dRepZeff.upload(b.rep_zeff, b.nat, m_impl->stream);
        // Valence flags (GFN1). For GFN2 the kernel ignores them; upload zeros so
        // the device pointer is always valid.
        if (b.valence) {
            m_impl->dValence.upload(b.valence, b.nsh, m_impl->stream);
        } else {
            std::vector<int> zeros(b.nsh, 0);
            m_impl->dValence.upload(zeros.data(), b.nsh, m_impl->stream);
        }
        // Resident integral outputs + per-geometry geometry buffer.
        m_impl->dCN.ensure(b.nat);
        m_impl->dSE.ensure(b.nsh);
        m_impl->dXyz.ensure(3 * b.nat);
        m_impl->dGamma.ensure(b.nsh * b.nsh);
        // AO→atom / AO→shell maps (used by the multipole integrals and the
        // overlap-derivative kernel; cheap, uploaded for both methods).
        if (b.ao2at) m_impl->dAo2at.upload(b.ao2at, b.nao, m_impl->stream);
        if (b.ao2sh) m_impl->dAo2sh.upload(b.ao2sh, b.nao, m_impl->stream);
        // Oct 2026: CSR offsets for the deterministic charge / moment sums (needs sorted AO -> shell -> atom maps).
        m_impl->csr_ok = false;
        if (b.ao2sh && b.ao2at && !std::getenv("CURCUMA_GPU_ATOMIC_SUMS")) {
            auto build_off = [](const int* map, int n, int nbin, std::vector<int>& off) {
                off.assign(nbin + 1, 0);
                int prev = 0;
                for (int i = 0; i < n; ++i) {
                    if (map[i] < prev || map[i] >= nbin) return false;      // unsorted or out of range
                    if (map[i] > prev + 1 && i > 0) return false;           // an empty bin
                    prev = map[i];
                    ++off[map[i] + 1];
                }
                if (n > 0 && map[0] != 0) return false;
                for (int k = 0; k < nbin; ++k) {
                    if (off[k + 1] == 0) return false;                       // empty bin
                    off[k + 1] += off[k];
                }
                return true;
            };
            std::vector<int> sh_off, at_off, ats_off;
            if (build_off(b.ao2sh, b.nao, b.nsh, sh_off) && build_off(b.ao2at, b.nao, b.nat, at_off)
                && build_off(b.sh2at, b.nsh, b.nat, ats_off)) {
                m_impl->dShAoOff.upload(sh_off.data(), b.nsh + 1, m_impl->stream);
                m_impl->dAtAoOff.upload(at_off.data(), b.nat + 1, m_impl->stream);
                m_impl->dAtShOff.upload(ats_off.data(), b.nat + 1, m_impl->stream);
                m_impl->csr_ok = true;
            }
        }
        if (m_impl->dInfo.n < 1) m_impl->dInfo.alloc(1);
        // The nao²-sized integral storage (dense S/H0/L/dp/qp or the screened pair arrays)
        // is allocated by computeIntegrals, which knows the geometry.
    } catch (const std::exception& e) {
        m_impl->last_error = std::string("device allocation failed: ") + e.what();
        m_impl->releaseLarge();
        return false;
    }
    // Claude Generated (Sep 2026): per-atom screening data for the sparse integral storage.
    // amin = smallest primitive exponent on the atom, cmax = largest |contraction coefficient|;
    // together they bound every integral between two atoms (see screenRadius). The AOs of an
    // atom must form one contiguous, ascending block (the pair layout relies on it).
    m_impl->h_z.assign(b.z, b.z + b.nat);
    m_impl->h_at_amin.assign(b.nat, 1.0e300);
    m_impl->h_at_cmax.assign(b.nat, 0.0);
    for (int ish = 0; ish < b.nsh; ++ish) {
        const int at = b.sh2at[ish];
        for (int p = 0; p < b.sh_nprim[ish]; ++p) {
            const int ip = b.sh_prim_off[ish] + p;
            m_impl->h_at_amin[at] = std::min(m_impl->h_at_amin[at], b.prim_alpha[ip]);
            m_impl->h_at_cmax[at] = std::max(m_impl->h_at_cmax[at], std::fabs(b.prim_coeff[ip]));
        }
    }
    m_impl->h_at_ao0.assign(b.nat, -1);
    m_impl->h_at_nao.assign(b.nat, 0);
    m_impl->h_ao_contiguous = (b.ao2at != nullptr);
    if (b.ao2at) {
        for (int mu = 0; mu < b.nao; ++mu) {
            const int at = b.ao2at[mu];
            if (mu > 0 && at < b.ao2at[mu - 1]) { m_impl->h_ao_contiguous = false; break; }
            if (m_impl->h_at_ao0[at] < 0) m_impl->h_at_ao0[at] = mu;
            ++m_impl->h_at_nao[at];
        }
    }

    m_impl->basis_nat     = b.nat;
    m_impl->basis_nsh     = b.nsh;
    m_impl->basis_nao     = b.nao;
    m_impl->basis_is_gfn2 = b.is_gfn2;
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

namespace {

// Radius (Bohr) beyond which every overlap-type integral between two atoms with smallest
// primitive exponents a1/a2 and largest contraction coefficients c1/c2 is below eps.
// A primitive product decays as c1 c2 (pi/g)^1.5 exp(-a1 a2/g R^2), g = a1 + a2; the angular
// and multipole factors add at most a polynomial in R, bounded here by (1 + R)^6, and the
// origin shift of the multipole integrals multiplies by up to (1 + |r|max)^2. The bound is
// deliberately loose: a larger radius costs memory, never accuracy. Claude Generated.
double screenRadius(double a1, double c1, double a2, double c2, double rabs, double eps)
{
    const double g = a1 + a2;
    const double mu = a1 * a2 / g;
    const double logc = std::log(c1 * c2 * std::pow(M_PI / g, 1.5) + 1.0e-300)
        + 2.0 * std::log1p(rabs);
    const double target = std::log(eps);
    auto significant = [&](double R) { return logc + 6.0 * std::log1p(R) - mu * R * R > target; };
    double lo = 0.0, hi = 8.0;
    while (significant(hi) && hi < 1.0e6) hi *= 2.0;
    for (int it = 0; it < 80; ++it) {
        const double mid = 0.5 * (lo + hi);
        (significant(mid) ? lo : hi) = mid;
    }
    return hi;
}

} // namespace

bool XtbGpuContext::buildScreenedPairs(const double* xyz_bohr, bool& use_sparse)
{
    use_sparse = false;
    Impl& I = *m_impl;
    const int nat = I.basis_nat, nao = I.basis_nao;
    // The list holds pairs up to cutoff + skin and stays valid until an atom has moved by half the skin.
    static const double skin_wanted = [] { const char* e = std::getenv("CURCUMA_GPU_PATTERN_SKIN"); return e && *e ? std::max(0.0, std::atof(e)) : 1.0; }();
    const double skin = I.pair_kernels ? skin_wanted : 0.0;
    if (I.pat_ready && I.pat_mode == I.sparse_mode && I.pat_eps == I.sparse_eps && I.pat_xyz.size() == 3 * static_cast<size_t>(nat)) {
        double far = 0.0;
        for (int a = 0; a < nat; ++a) {
            const double dx = xyz_bohr[3*a] - I.pat_xyz[3*a], dy = xyz_bohr[3*a+1] - I.pat_xyz[3*a+1], dz = xyz_bohr[3*a+2] - I.pat_xyz[3*a+2];
            far = std::max(far, dx*dx + dy*dy + dz*dz);
        }
        if (far < 0.25 * skin * skin) {
            use_sparse = I.pat_sparse;
            return true;
        }
    }
    I.pat_ready = false;
    const auto keep = [&] {
        I.pat_xyz.assign(xyz_bohr, xyz_bohr + 3 * static_cast<size_t>(nat));
        I.pat_mode = I.sparse_mode; I.pat_eps = I.sparse_eps; I.pat_sparse = use_sparse; I.pat_ready = true;
    };
    I.sp_fraction = 1.0;
    I.screen_nk = 0;
    I.shpair_kind = -1;
    if (I.sparse_mode == 0 || !I.h_ao_contiguous || nat <= 0) return true;

    // Element-pair cutoffs (atoms of one element share amin/cmax).
    double rabs = 0.0;
    for (int a = 0; a < 3 * nat; ++a) rabs = std::max(rabs, std::fabs(xyz_bohr[a]));
    std::map<int, int> kind_of_z;
    std::vector<int> kind(nat);
    std::vector<double> k_amin, k_cmax;
    for (int a = 0; a < nat; ++a) {
        auto it = kind_of_z.find(I.h_z[a]);
        if (it == kind_of_z.end()) {
            it = kind_of_z.emplace(I.h_z[a], static_cast<int>(k_amin.size())).first;
            k_amin.push_back(I.h_at_amin[a]);
            k_cmax.push_back(I.h_at_cmax[a]);
        }
        kind[a] = it->second;
    }
    const int nk = static_cast<int>(k_amin.size());
    std::vector<double> cut2(static_cast<size_t>(nk) * nk);
    I.sp_rmax = 0.0;
    for (int i = 0; i < nk; ++i)
        for (int j = 0; j < nk; ++j) {
            const double r = skin + screenRadius(k_amin[i], k_cmax[i], k_amin[j], k_cmax[j], rabs, I.sparse_eps);
            cut2[static_cast<size_t>(i) * nk + j] = r * r;
            I.sp_rmax = std::max(I.sp_rmax, r);
        }

    // Neighbour atoms per atom (symmetric by construction), ascending.
    const unsigned hw = std::max(1u, std::min(std::thread::hardware_concurrency(), 32u));
    std::vector<std::vector<int>> nb(nat);
    {
        std::vector<std::thread> pool;
        for (unsigned t = 0; t < hw; ++t)
            pool.emplace_back([&, t]() {
                for (int b = static_cast<int>(t); b < nat; b += static_cast<int>(hw)) {
                    const double xb = xyz_bohr[3*b], yb = xyz_bohr[3*b+1], zb = xyz_bohr[3*b+2];
                    for (int a = 0; a < nat; ++a) {
                        const double dx = xyz_bohr[3*a] - xb, dy = xyz_bohr[3*a+1] - yb, dz = xyz_bohr[3*a+2] - zb;
                        if (dx*dx + dy*dy + dz*dz < cut2[static_cast<size_t>(kind[a]) * nk + kind[b]])
                            nb[b].push_back(a);
                    }
                }
            });
        for (auto& th : pool) th.join();
    }

    // Column sizes -> nnz.
    std::vector<long long> col_atom_nnz(nat, 0);
    long long nnz = 0;
    for (int b = 0; b < nat; ++b) {
        for (int a : nb[b]) col_atom_nnz[b] += I.h_at_nao[a];
        nnz += col_atom_nnz[b] * I.h_at_nao[b];
    }
    I.sp_fraction = static_cast<double>(nnz) / (static_cast<double>(nao) * nao);
    const bool want = (I.sparse_mode == 2) || (I.sparse_mode == 1 && I.sp_fraction < 0.5);
    // The device buffers are int-indexed; the quadrupole block is 6 * nnz.
    if (!want || nnz <= 0 || nnz > INT_MAX / 6) {
        try { I.buildShellPairs(nb, {}, {}, xyz_bohr); keep(); } catch (const std::exception&) { I.shpair_kind = -1; }
        return true;
    }

    // colptr per AO (column-major), then row/col/perm.
    std::vector<int> colptr(nao + 1, 0);
    {
        // AOs are contiguous and ascending by atom, so the columns of atom b follow those of b-1.
        long long acc = 0;
        for (int b = 0; b < nat; ++b)
            for (int k = 0; k < I.h_at_nao[b]; ++k) {
                colptr[I.h_at_ao0[b] + k] = static_cast<int>(acc);
                acc += col_atom_nnz[b];
            }
        colptr[nao] = static_cast<int>(acc);
    }
    // AO offset of each neighbour atom block inside a column of atom b.
    std::vector<std::vector<int>> nb_off(nat);
    for (int b = 0; b < nat; ++b) {
        nb_off[b].resize(nb[b].size());
        int off = 0;
        for (size_t i = 0; i < nb[b].size(); ++i) { nb_off[b][i] = off; off += I.h_at_nao[nb[b][i]]; }
    }
    I.h_sp_row.assign(static_cast<size_t>(nnz), 0);
    I.h_sp_col.assign(static_cast<size_t>(nnz), 0);
    std::vector<int> perm(static_cast<size_t>(nnz), 0);
    // Point 2 (Claude Generated, Sep 2026): diag_idx[mu] = the pair-storage index e of the
    // (mu,mu) entry, so the gradient's CN-onsite kernel can read P(mu,mu) straight out of the
    // pattern-only dSpP instead of needing a dense nao x nao buffer. The diagonal AO block is
    // always in the pattern (an atom is its own neighbour, cut2[same-kind] > 0), and the loop
    // below already visits it - when the neighbour atom a equals the column atom b, r==k is
    // exactly mu==nu. Captured in the SAME pass, no extra scan.
    std::vector<int> diag_idx(nao, -1);
    {
        std::vector<std::thread> pool;
        for (unsigned t = 0; t < hw; ++t)
            pool.emplace_back([&, t]() {
                for (int b = static_cast<int>(t); b < nat; b += static_cast<int>(hw)) {
                    for (int k = 0; k < I.h_at_nao[b]; ++k) {
                        const int nu = I.h_at_ao0[b] + k;      // column AO (atom b)
                        long long e = colptr[nu];
                        for (size_t ia = 0; ia < nb[b].size(); ++ia) {
                            const int a = nb[b][ia];
                            // position of atom b inside the neighbour list of atom a
                            const auto& la = nb[a];
                            const size_t pos = static_cast<size_t>(std::lower_bound(la.begin(), la.end(), b) - la.begin());
                            const int boff = nb_off[a][pos];
                            for (int r = 0; r < I.h_at_nao[a]; ++r, ++e) {
                                const int mu = I.h_at_ao0[a] + r;   // row AO (atom a)
                                I.h_sp_row[e] = mu;
                                I.h_sp_col[e] = nu;
                                // transpose (nu, mu): column mu (atom a), row nu (atom b)
                                perm[e] = colptr[mu] + boff + k;
                                if (a == b && r == k) diag_idx[nu] = static_cast<int>(e);
                            }
                        }
                    }
                }
            });
        for (auto& th : pool) th.join();
    }

    try {
        I.dSpRow.upload(I.h_sp_row.data(), static_cast<int>(nnz), I.stream);
        I.dSpCol.upload(I.h_sp_col.data(), static_cast<int>(nnz), I.stream);
        I.dSpPerm.upload(perm.data(), static_cast<int>(nnz), I.stream);
        {   // entries of the upper triangle (row <= col), the ones k_density_sp_sym evaluates
            std::vector<int> up;
            up.reserve(static_cast<size_t>(nnz) / 2 + static_cast<size_t>(nao));
            for (long long e = 0; e < nnz; ++e)
                if (I.h_sp_row[e] <= I.h_sp_col[e]) up.push_back(static_cast<int>(e));
            I.sp_nup = static_cast<int>(up.size());
            I.dSpUp.upload(up.data(), I.sp_nup, I.stream);
            I.tiles_ready = false;
        }
        I.buildShellPairs(nb, nb_off, colptr, xyz_bohr);
        I.dSpColPtr.upload(colptr.data(), nao + 1, I.stream);
        I.dSpDiagIdx.upload(diag_idx.data(), nao, I.stream);
#ifdef USE_SYCL
        I.buildPatternBlocks(nb, xyz_bohr);
#endif
    } catch (const std::exception& ex) {
        I.last_error = std::string("screened pair upload failed: ") + ex.what();
        return false;
    }
    I.sp_nnz = static_cast<int>(nnz);
    ++I.pattern_generation;
#ifdef USE_SYCL
    I.pt_generation = I.pattern_generation;
#endif
    use_sparse = true;
    // Claude Generated (Sep 29, 2026): the same cutoff table for the dense S/H0 build. Widened by
    // 1e-6 relative so a pair the host put into the pattern can never be skipped on the device
    // because of a different rounding of the distance (FMA contraction); a borderline pair
    // outside the pattern that is computed anyway only adds a value below sparse_eps to the
    // dense S that is factorised. CURCUMA_GPU_FULL_DENSE_S=1 computes every pair (old path).
    I.screen_nk = 0;
    if (!std::getenv("CURCUMA_GPU_FULL_DENSE_S")) {
        std::vector<double> cut2w(cut2.size());
        for (size_t i = 0; i < cut2.size(); ++i) cut2w[i] = cut2[i] * (1.0 + 1.0e-6);
        try {
            I.dAtKind.upload(kind.data(), nat, I.stream);
            I.dScreenCut2.upload(cut2w.data(), nk * nk, I.stream);
            // upload() is asynchronous from pageable host memory; the vectors die on return.
            if (cudaStreamSynchronize(I.stream) != cudaSuccess) return false;
            I.screen_nk = nk;
        } catch (const std::exception&) {
            I.screen_nk = 0;   // unscreened dense build, same result
        }
    }
    keep();
    return true;
}

#ifdef USE_SYCL
/// Spatial order of the basis functions (recursive bisection of the atoms along the longest side) and, per block of PT_ROWS functions, the
/// spans of functions it couples to; gaps up to 256 functions are filled, short products are slow (Claude Generated, Dec 2026).
void XtbGpuContext::Impl::buildPatternBlocks(const std::vector<std::vector<int>>& nb, const double* xyz_bohr)
{
    const int nat = static_cast<int>(nb.size()), n = basis_nao, gap = 256;
    std::vector<int> order(nat);
    std::iota(order.begin(), order.end(), 0);
    std::vector<std::pair<int, int>> open{ { 0, nat } };
    while (!open.empty()) {
        const auto [lo, hi] = open.back();
        open.pop_back();
        if (hi - lo <= 8) continue;
        int axis = 0;
        double side = -1.0;
        for (int d = 0; d < 3; ++d) {
            double a = 1.0e300, z = -1.0e300;
            for (int k = lo; k < hi; ++k) { const double x = xyz_bohr[3 * order[k] + d]; a = std::min(a, x); z = std::max(z, x); }
            if (z - a > side) { side = z - a; axis = d; }
        }
        const int mid = lo + (hi - lo) / 2;
        std::nth_element(order.begin() + lo, order.begin() + mid, order.begin() + hi, [&](int p, int q) {
            const double x = xyz_bohr[3 * p + axis], y = xyz_bohr[3 * q + axis];
            return x != y ? x < y : p < q;
        });
        open.push_back({ lo, mid });
        open.push_back({ mid, hi });
    }
    std::vector<int> perm, start(nat), col, row;
    perm.reserve(n);
    for (int a : order) {
        start[a] = static_cast<int>(perm.size());
        for (int k = 0; k < h_at_nao[a]; ++k) perm.push_back(h_at_ao0[a] + k);
    }
    pt_span.clear();
    pt_packed = 0;
    std::vector<char> near(nat);
    for (int r0 = 0, first = 0; r0 < n; r0 += PT_ROWS) {
        std::fill(near.begin(), near.end(), 0);
        while (start[order[first]] + h_at_nao[order[first]] <= r0) ++first;
        for (int k = first; k < nat && start[order[k]] < r0 + PT_ROWS; ++k)
            for (int a : nb[order[k]]) near[a] = 1;
        const size_t begin = pt_span.size();
        for (int a : order) {
            if (!near[a]) continue;
            const int s = start[a], e = s + h_at_nao[a];
            if (pt_span.size() > begin && s - (pt_span.back().first + pt_span.back().count) <= gap) pt_span.back().count = e - pt_span.back().first;
            else pt_span.push_back({ r0, s, e - s, 0 });
        }
        for (size_t i = begin; i < pt_span.size(); ++i) {
            pt_span[i].packed = pt_packed;
            pt_packed += pt_span[i].count;
            for (int c = 0; c < pt_span[i].count; ++c) { col.push_back(pt_span[i].first + c); row.push_back(r0); }
        }
    }
    // the lower part: each block with the functions from its own first one on
    h_pt_lut.assign(static_cast<size_t>((n + PT_ROWS - 1) / PT_ROWS) * n, 0);
    for (const PtSpan& s : pt_span)
        for (int c = 0; c < s.count; ++c) h_pt_lut[static_cast<size_t>(s.row / PT_ROWS) * n + s.first + c] = s.packed + c;
    std::vector<int> pos(n), low(static_cast<size_t>((n + PT_ROWS - 1) / PT_ROWS) * n, 0);
    for (int i = 0; i < n; ++i) pos[perm[i]] = i;
    pt_low.clear();
    pt_low_packed = 0;
    for (const PtSpan& s : pt_span) {
        const int first = std::max(s.first, s.row), count = s.first + s.count - first;
        if (count <= 0) continue;
        pt_low.push_back({ s.row, first, count, pt_low_packed });
        for (int c = 0; c < count; ++c) low[static_cast<size_t>(s.row / PT_ROWS) * n + first + c] = pt_low_packed + c;
        pt_low_packed += count;
    }
    h_pt_perm = perm;
    h_pt_pos = pos;
    h_pt_low = low;
    dPtPos.upload(pos.data(), n, stream);
    dPtLow.upload(low.data(), static_cast<int>(low.size()), stream);
    dPtPerm.upload(perm.data(), n, stream);
    dPtCol.upload(col.data(), pt_packed, stream);
    dPtRow.upload(row.data(), pt_packed, stream);
    static const bool trace = std::getenv("CURCUMA_PSEUDO_TRACE") != nullptr;
    if (trace) fprintf(stderr, "PSTRACE pattern products: %.1f %% of the work, %zu spans, density %.1f %%\n", 100.0 * pt_packed * PT_ROWS / n / n,
                       pt_span.size(), 100.0 * pt_low_packed * PT_ROWS / n / n);
}
#endif

void XtbGpuContext::Impl::buildShellPairs(const std::vector<std::vector<int>>& nb, const std::vector<std::vector<int>>& nb_off,
                                          const std::vector<int>& colptr, const double* xyz_bohr)
{
    if (!pair_kernels) return;   // shpair_kind stays -1
    const bool dense = nb_off.empty();
    constexpr int NP = 8;   // primitives per shell, more share the last group
    constexpr int ND = 16;  // distance groups of 1.5 Bohr: neighbouring work items leave out the same primitive pairs
    std::vector<int> count(9 * NP * NP * ND + 1, 0);
    const auto visit = [&](const auto& f) {
        for (size_t b = 0; b < nb.size(); ++b)
            for (size_t ia = 0; ia < nb[b].size() && nb[b][ia] < static_cast<int>(b); ++ia) {   // neighbour lists are sorted
                const int a = nb[b][ia];
                const double dx = xyz_bohr[3*a] - xyz_bohr[3*b], dy = xyz_bohr[3*a+1] - xyz_bohr[3*b+1], dz = xyz_bohr[3*a+2] - xyz_bohr[3*b+2];
                const int far = std::min(ND - 1, static_cast<int>(std::sqrt(dx*dx + dy*dy + dz*dz) / 1.5));
                for (int sb = h_at_sh0[b]; sb < h_at_sh0[b + 1]; ++sb)
                    for (int sa = h_at_sh0[a]; sa < h_at_sh0[a + 1]; ++sa)
                        f((((3 * h_sh_ang[sa] + h_sh_ang[sb]) * NP + std::min(h_sh_nprim[sa], NP) - 1) * NP
                           + std::min(h_sh_nprim[sb], NP) - 1) * ND + far,
                          dense ? h_sh_iao[sa] + h_sh_iao[sb] * basis_nao
                                : colptr[h_sh_iao[sb]] + nb_off[b][ia] + h_sh_iao[sa] - h_at_ao0[a]);
            }
    };
    visit([&](int key, int) { ++count[key + 1]; });
    for (size_t k = 1; k < count.size(); ++k) count[k] += count[k - 1];
    for (int c = 0; c <= 9; ++c) shpair_off[c] = count[c * NP * NP * ND];
    std::vector<int> pairs(std::max(1, count.back()));
    visit([&](int key, int e) { pairs[count[key]++] = e; });
    dShPair.upload(pairs.data(), static_cast<int>(pairs.size()), stream);
    shpair_kind = dense ? 0 : 1;
}

bool XtbGpuContext::Impl::shellPairsCell(const double* xyz, const double* L)
{
    if (!pair_kernels || !h_ao_contiguous || h_at_sh0.empty()) return false;
    for (int l : h_sh_ang) if (l > 1) return false;
    const int nat = basis_nat;
    constexpr double skin = 1.5;
    const auto minimum = [&](const double* a, const double* b) {
        double r2 = 0.0;
        for (int k = 0; k < 3; ++k) { double d = (a[k] - b[k]) / L[k]; d = L[k] * (d - std::rint(d)); r2 += d * d; }
        return r2;
    };
    if (shcell_xyz.size() == 3 * static_cast<size_t>(nat)) {
        double far = 0.0, dl = 0.0;
        for (int a = 0; a < nat; ++a) far = std::max(far, minimum(xyz + 3*a, shcell_xyz.data() + 3*a));
        for (int k = 0; k < 3; ++k) dl += std::fabs(L[k] - shcell_L[k]);
        if (2.0 * std::sqrt(far) + dl < skin) return true;
    }
    shcell_xyz.clear();
    constexpr int NP = 8, ND = 16;   // as in buildShellPairs
    std::vector<int> count(9 * NP * NP * ND + 1, 0), pairs;
    const auto visit = [&](const auto& f) {
        for (int b = 1; b < nat; ++b)
            for (int a = 0; a < b; ++a) {
                const double r = std::sqrt(minimum(xyz + 3*a, xyz + 3*b)), ea = h_at_amin[a], eb = h_at_amin[b], near = std::max(0.0, r - skin);
                if (ea * eb / (ea + eb) * near * near > PRIM_EXP_MAX) continue;
                const int dist = std::min(ND - 1, static_cast<int>(r / 1.5));
                for (int sb = h_at_sh0[b]; sb < h_at_sh0[b + 1]; ++sb)
                    for (int sa = h_at_sh0[a]; sa < h_at_sh0[a + 1]; ++sa)
                        f((((3 * h_sh_ang[sa] + h_sh_ang[sb]) * NP + std::min(h_sh_nprim[sa], NP) - 1) * NP
                           + std::min(h_sh_nprim[sb], NP) - 1) * ND + dist, h_sh_iao[sa] + h_sh_iao[sb] * basis_nao);
            }
    };
    try {
        visit([&](int key, int) { ++count[key + 1]; });
        for (size_t k = 1; k < count.size(); ++k) count[k] += count[k - 1];
        for (int c = 0; c <= 9; ++c) shcell_off[c] = count[c * NP * NP * ND];
        pairs.resize(std::max(1, count.back()));
        visit([&](int key, int e) { pairs[count[key]++] = e; });
        dShPairCell.upload(pairs.data(), static_cast<int>(pairs.size()), stream);
    } catch (const std::exception&) { return false; }
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    shcell_xyz.assign(xyz, xyz + 3 * static_cast<size_t>(nat));
    std::copy(L, L + 3, shcell_L);
    return true;
}

bool XtbGpuContext::computeCnSelfEnergy(const double* xyz_bohr)
{
    if (!ok() || m_impl->basis_nat <= 0 || m_impl->basis_nsh <= 0 || !xyz_bohr)
        return false;
    const int nat = m_impl->basis_nat;
    const int nsh = m_impl->basis_nsh;
    cudaStream_t stream = m_impl->stream;

    m_impl->dXyz.upload(xyz_bohr, 3 * nat, stream);

    const int b = 128;
    k_cn<<<static_cast<unsigned>((static_cast<long long>(GATHER_LANES) * nat + b - 1) / b), b, 0, stream>>>(nat, m_impl->dXyz.ptr, m_impl->dZ.ptr,
                                              m_impl->basis_is_gfn2, m_impl->dCN.ptr);
    if (cudaGetLastError() != cudaSuccess)
        return false;
    k_self_energy<<<(nsh + b - 1) / b, b, 0, stream>>>(nsh, m_impl->dSelfE0.ptr,
                                                       m_impl->dKcn.ptr, m_impl->dSh2at.ptr,
                                                       m_impl->dCN.ptr, m_impl->dSE.ptr);
    if (cudaGetLastError() != cudaSuccess)
        return false;
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::computeIntegrals(const double* xyz_bohr)
{
    if (!ok() || m_impl->basis_nao <= 0 || !xyz_bohr) return false;
    const int nat = m_impl->basis_nat;
    const int nsh = m_impl->basis_nsh;
    const int nao = m_impl->basis_nao;
    cudaStream_t stream = m_impl->stream;
    Impl& I = *m_impl;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);

    // Claude Generated (Sep 2026): choose the storage for this geometry (dense nao^2 or the
    // screened pair list), check that it fits, then allocate. The check runs once per basis
    // and whenever the storage kind changes; later geometries of the same molecule reuse the
    // buffers they already hold (the free-memory figure no longer contains them).
    const bool was_sparse = I.sparse;
#ifdef USE_SYCL
    const bool had_storage = !I.dL.empty() || I.l_dropped;
    I.l_dropped = false;
#else
    const bool had_storage = !I.dL.empty();
#endif
    bool use_sparse = false;
#ifdef USE_SYCL
    I.split_on = false;
#endif
    if (!buildScreenedPairs(xyz_bohr, use_sparse)) return false;
    static const bool ints_by_ao = [] { const char* e = std::getenv("CURCUMA_GPU_INTS_AO"); return e && *e && *e != '0'; }();
    const auto by_shellpair = [&I](bool sp) { return !ints_by_ao && I.shpair_kind == (sp ? 1 : 0); };
    bool direct = false;   // S and H0 straight into the stored entries, no dense matrix (split orbitals)
#ifdef USE_SYCL
    direct = use_sparse && by_shellpair(true) && Impl::splitCards() > 0 && !I.loop_open && !I.spin_channels && !I.pot_pbc && !I.dens_compl;
#endif
    if (I.memory_check && (!had_storage || use_sparse != was_sparse)) {
        const double nnz = use_sparse ? static_cast<double>(I.sp_nnz) : 0.0;
        if (had_storage) { I.releaseLarge(); I.basis_nao = nao; }
        size_t need = estimateStorageBytes(nat, nsh, nao, I.basis_is_gfn2 != 0, nnz);
#ifdef USE_SYCL
        // S, H0, F, P, W, scratch, dipole and quadrupole integrals, 5 index lists; gamma; this card's rows of the orbitals and their scratch
        if (direct) need = static_cast<size_t>(8.0 * ((I.basis_is_gfn2 ? 18.0 : 9.0) * nnz + double(nsh) * nsh + 2.0 * nat * nat) + 24.0 * nn / Impl::splitCards());
#endif
        size_t free_b = 0, total_b = 0;
        if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess && need > free_b) {
            char msg[400];
            std::snprintf(msg, sizeof(msg),
                          "needs about %.1f GB of device memory for nao=%d, nat=%d (%s storage, "
                          "%.1f %% of AO pairs), but only %.1f of %.1f GB are free on device %d",
                          need / 1073741824.0, nao, nat, use_sparse ? "screened" : "dense",
                          100.0 * I.sp_fraction, free_b / 1073741824.0, total_b / 1073741824.0, I.device);
            I.last_error = msg;
            I.releaseLarge();
            I.basis_nao = nao;
            return false;
        }
        if (had_storage) {
            // releaseLarge dropped the pair arrays built above; rebuild them.
            if (!buildScreenedPairs(xyz_bohr, use_sparse)) return false;
        }
    }
    try {
        if (!direct) I.dL.ensure(static_cast<int>(nn));
        if (use_sparse) {
            // Dense S is built straight into dL (then factorised in place) and dense H0 into
            // dC, which the SCF reuses for the Fock matrix: no extra nao^2 buffer.
            for (CudaBuffer<double>* buf : { &I.dS, &I.dH0, &I.dDpInt, &I.dQpInt }) buf->free();
            if (!direct) I.dC.ensure(static_cast<int>(nn));
            I.dSpS.ensure(I.sp_nnz);
            I.dSpH0.ensure(I.sp_nnz);
            I.dSpTmp.ensure(I.sp_nnz);
            if (I.basis_is_gfn2) {
                I.dSpDp.ensure(3 * I.sp_nnz);
                I.dSpQp.ensure(6 * I.sp_nnz);
            }
        } else {
            for (CudaBuffer<double>* buf : { &I.dSpS, &I.dSpH0, &I.dSpTmp, &I.dSpDp, &I.dSpQp }) buf->free();
            for (CudaBuffer<int>* buf : { &I.dSpRow, &I.dSpCol, &I.dSpColPtr, &I.dSpPerm, &I.dSpUp }) buf->free();
            I.h_sp_row.clear(); I.h_sp_col.clear();
            I.dS.ensure(static_cast<int>(nn));
            I.dH0.ensure(static_cast<int>(nn));
            if (I.basis_is_gfn2) {
                I.dDpInt.ensure(static_cast<int>(3 * nn));
                I.dQpInt.ensure(static_cast<int>(6 * nn));
            }
        }
        int lwork = 0;
        if (cusolverDnDpotrf_bufferSize(I.cusolver, CUBLAS_FILL_MODE_LOWER, nao, I.dL.ptr, nao, &lwork)
            != CUSOLVER_STATUS_SUCCESS)
            return false;
        I.potrf_lwork = lwork;
        I.dPotrfWork.ensure(!direct && lwork > 0 ? lwork : 1);
    } catch (const std::exception& ex) {
        I.last_error = std::string("device allocation failed: ") + ex.what();
        I.releaseLarge();
        I.basis_nao = nao;
        return false;
    }
    I.sparse = use_sparse;

    // CN + self-energies (uploads xyz, runs k_cn + k_self_energy, syncs).
    I.profStart();
    if (!computeCnSelfEnergy(xyz_bohr)) return false;
    I.profMark("integrals: CN + self-energies");
    if (std::getenv("CURCUMA_GPU_FAIL_INTS")) { I.last_error = "CURCUMA_GPU_FAIL_INTS"; return false; }   // fault injection: host integrals

    // Overlap S + bare Hamiltonian H0 (one thread per shell-pair), dense.
    const double* S_dense_dst = direct ? I.dSpS.ptr : use_sparse ? I.dL.ptr : I.dS.ptr;
    const double* H_dense_dst = direct ? I.dSpH0.ptr : use_sparse ? I.dC.ptr : I.dH0.ptr;
    const dim3 block(16, 16);
    const dim3 grid((nsh + block.x - 1) / block.x, (nsh + block.y - 1) / block.y);
    int screen_nk = use_sparse ? I.screen_nk : 0;
    // pairs of different atoms by shell pairs; k_overlap_h0 with a cutoff of zero is left with the pairs on one atom
    const bool shpair = by_shellpair(use_sparse);
    CudaBuffer<double> zero_cut;
    CudaBuffer<int> one_kind;
    if (shpair) {
        screen_nk = 1;
        zero_cut.ensure(1); zero_cut.zero(1, stream);
        one_kind.ensure(nat); one_kind.zero(nat, stream);
    }
    if (screen_nk > 0
        && (cudaMemsetAsync(const_cast<double*>(S_dense_dst), 0, sizeof(double) * (direct ? static_cast<size_t>(I.sp_nnz) : nn), stream) != cudaSuccess
            || cudaMemsetAsync(const_cast<double*>(H_dense_dst), 0, sizeof(double) * (direct ? static_cast<size_t>(I.sp_nnz) : nn), stream) != cudaSuccess))
        return false;
    k_overlap_h0<<<grid, block, 0, stream>>>(
        nsh, nao, I.basis_is_gfn2,
        I.dSh2at.ptr, I.dAng.ptr, I.dIaoSh.ptr, I.dNaoSh.ptr,
        I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr,
        I.dPrimCoeff.ptr, I.dShZeta.ptr, I.dShpoly.ptr,
        I.dSE.ptr, I.dZ.ptr, I.dValence.ptr, I.dXyz.ptr,
        const_cast<double*>(S_dense_dst), const_cast<double*>(H_dense_dst),
        shpair ? one_kind.ptr : screen_nk > 0 ? I.dAtKind.ptr : nullptr, shpair ? zero_cut.ptr : screen_nk > 0 ? I.dScreenCut2.ptr : nullptr,
        screen_nk, direct ? I.dSpDiagIdx.ptr : nullptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (shpair) {
        const int bs = 256;
#define SHPAIR_RUN(LA, LB)                                                                                                    \
    k_overlap_h0_shellpair<LA, LB, false><<<(np + bs - 1) / bs, bs, 0, stream>>>(                                                    \
        np, nao, use_sparse ? 1 : 0, I.dShPair.ptr + o, I.dSpRow.ptr, I.dSpCol.ptr, I.basis_is_gfn2, I.dAo2sh.ptr,            \
        I.dAo2at.ptr, I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dShZeta.ptr, I.dShpoly.ptr,     \
        I.dValence.ptr, I.dZ.ptr, I.dSE.ptr, I.dXyz.ptr, 0.0, 0.0, 0.0, 0, nullptr, 0.0, const_cast<double*>(S_dense_dst), const_cast<double*>(H_dense_dst), \
        direct ? I.dSpColPtr.ptr : nullptr, direct ? I.dSpPerm.ptr : nullptr)
#define SHPAIR_CASE(LA, LB) case 3 * LA + LB: SHPAIR_RUN(LA, LB); break;
        for (int cl = 0; cl < 9; ++cl) {
            const int o = I.shpair_off[cl], np = I.shpair_off[cl + 1] - o;
            if (np <= 0) continue;
            switch (cl) {
                SHPAIR_CASE(0, 0) SHPAIR_CASE(0, 1) SHPAIR_CASE(0, 2)
                SHPAIR_CASE(1, 0) SHPAIR_CASE(1, 1) SHPAIR_CASE(1, 2)
                SHPAIR_CASE(2, 0) SHPAIR_CASE(2, 1) SHPAIR_CASE(2, 2)
            }
        }
#undef SHPAIR_CASE
#undef SHPAIR_RUN
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    if (use_sparse && !direct) {
        const int b1 = 256;
        const int g1 = (I.sp_nnz + b1 - 1) / b1;
        k_sp_gather<<<g1, b1, 0, stream>>>(I.dL.ptr, I.dSpRow.ptr, I.dSpCol.ptr, nao, I.sp_nnz, I.dSpS.ptr);
        k_sp_gather<<<g1, b1, 0, stream>>>(I.dC.ptr, I.dSpRow.ptr, I.dSpCol.ptr, nao, I.sp_nnz, I.dSpH0.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    I.profMark("integrals: overlap + H0");

    // Coulomb γ matrix (independent of S; one thread per shell-pair).
    if (!I.dHardness.empty()) {
        const dim3 gblock(16, 16);
        const dim3 ggrid((nsh + gblock.x - 1) / gblock.x, (nsh + gblock.y - 1) / gblock.y);
        k_gamma<<<ggrid, gblock, 0, stream>>>(nsh, I.basis_is_gfn2, I.dSh2at.ptr,
                                              I.dHardness.ptr, I.dXyz.ptr, I.dGamma.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    }

    I.profMark("integrals: gamma");

    // GFN2 multipole integrals (dp_int/qp_int); need S for the origin shift.
    if (I.basis_is_gfn2) {
        if (use_sparse) {
            const int b1 = 256;
            k_multipole_ints_sp<<<(I.sp_nnz + b1 - 1) / b1, b1, 0, stream>>>(
                I.sp_nnz, I.dSpRow.ptr, I.dSpCol.ptr, I.dAo2sh.ptr, I.dAo2at.ptr, I.dIaoSh.ptr, I.dAng.ptr,
                I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dXyz.ptr,
                I.dSpS.ptr, I.dSpDp.ptr, I.dSpQp.ptr, shpair ? 1 : 0);
            if (cudaGetLastError() != cudaSuccess) return false;
        } else if (!I.dDpInt.empty()) {
            const dim3 mblock(16, 16);
            const dim3 mgrid((nao + mblock.x - 1) / mblock.x, (nao + mblock.y - 1) / mblock.y);
            k_multipole_ints<<<mgrid, mblock, 0, stream>>>(
                nao, I.dAo2sh.ptr, I.dAo2at.ptr, I.dIaoSh.ptr, I.dAng.ptr,
                I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr,
                I.dPrimCoeff.ptr, I.dXyz.ptr, I.dS.ptr,
                I.dDpInt.ptr, I.dQpInt.ptr, shpair ? 1 : 0);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        I.profMark("integrals: multipole, one centre");
        if (shpair && (use_sparse || !I.dDpInt.empty())) {
            const int bs = 256;
            const size_t stride = use_sparse ? MP_STRIDE(I.sp_nnz) : static_cast<size_t>(nao) * nao;
#define SHPAIR_RUN(LA, LB)                                                                                                    \
    k_multipole_ints_shellpair<LA, LB, false><<<(np * (2 * LB + 1) + bs - 1) / bs, bs, 0, stream>>>(                                 \
        np, nao, use_sparse ? 1 : 0, stride, I.dShPair.ptr + o, I.dSpRow.ptr, I.dSpCol.ptr, I.dSpColPtr.ptr,                  \
        I.dSpPerm.ptr, I.dAo2sh.ptr, I.dAo2at.ptr, I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr,                        \
        I.dPrimCoeff.ptr, I.dXyz.ptr, 0.0, 0.0, 0.0, 0, nullptr, 0.0, use_sparse ? I.dSpDp.ptr : I.dDpInt.ptr, use_sparse ? I.dSpQp.ptr : I.dQpInt.ptr)
#define SHPAIR_CASE(LA, LB) case 3 * LA + LB: SHPAIR_RUN(LA, LB); break;
            for (int cl = 0; cl < 9; ++cl) {
                const int o = I.shpair_off[cl], np = I.shpair_off[cl + 1] - o;
                if (np <= 0) continue;
                switch (cl) {
                    SHPAIR_CASE(0, 0) SHPAIR_CASE(0, 1) SHPAIR_CASE(0, 2)
                    SHPAIR_CASE(1, 0) SHPAIR_CASE(1, 1) SHPAIR_CASE(1, 2)
                    SHPAIR_CASE(2, 0) SHPAIR_CASE(2, 1) SHPAIR_CASE(2, 2)
                }
            }
#undef SHPAIR_RUN
#undef SHPAIR_CASE
            if (cudaGetLastError() != cudaSuccess) return false;
        }
    }
    I.profMark("integrals: multipole");

    (void)nat;
#ifdef USE_SYCL
    I.l_pending = false;
    if (I.deferFactor(nao)) {   // probably not needed for this geometry
        if (!use_sparse && cudaMemcpyAsync(I.dL.ptr, I.dS.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return false;
        I.l_pending = true;
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        if (use_sparse && I.tightMemory(nao)) { I.dL.free(); I.l_dropped = true; }
        return true;
    }
#endif
    return I.factorOverlap(nao) == 1;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G1b): periodic S/H0 (+ GFN2 dp/qp) image sums and L = chol(S) on the
// device, dense storage only, single device. se[nsh] are the host self-energies of the periodic CN. On success
// dS/dH0/dL (and dDpInt/dQpInt) hold this geometry, as after computeIntegrals; residentBeginComputed follows.
bool XtbGpuContext::computeIntegralsPeriodic(const double* xyz_bohr, const double* se, const double* cell_L,
                                             int ntrans, const double* trans, double cut2, bool multipole)
{
    if (!ok() || m_impl->basis_nao <= 0 || !xyz_bohr || !se || !cell_L || !trans || ntrans < 1) return false;
    Impl& I = *m_impl;
#ifdef USE_SYCL
    I.l_pending = false;
#endif
    const int nat = I.basis_nat, nsh = I.basis_nsh, nao = I.basis_nao;
    const bool want_mp = multipole && I.basis_is_gfn2;
    cudaStream_t stream = I.stream;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);
    I.last_error.clear();
    if (I.memory_check && I.dL.empty()) {
        const size_t need = estimateStorageBytes(nat, nsh, nao, I.basis_is_gfn2 != 0, 0.0);
        size_t free_b = 0, total_b = 0;
        if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess && need > free_b) {
            I.last_error = "periodic integrals: not enough device memory for the dense storage";
            return false;
        }
    }
    try {
        for (CudaBuffer<double>* buf : { &I.dSpS, &I.dSpH0, &I.dSpTmp, &I.dSpDp, &I.dSpQp }) buf->free();
        for (CudaBuffer<int>* buf : { &I.dSpRow, &I.dSpCol, &I.dSpColPtr, &I.dSpPerm, &I.dSpUp }) buf->free();
        I.h_sp_row.clear(); I.h_sp_col.clear();
        I.dL.ensure(static_cast<int>(nn));
        I.dS.ensure(static_cast<int>(nn));
        I.dH0.ensure(static_cast<int>(nn));
        if (want_mp) {
            I.dDpInt.ensure(static_cast<int>(3 * nn));
            I.dQpInt.ensure(static_cast<int>(6 * nn));
        }
        int lwork = 0;
        if (cusolverDnDpotrf_bufferSize(I.cusolver, CUBLAS_FILL_MODE_LOWER, nao, I.dL.ptr, nao, &lwork)
            != CUSOLVER_STATUS_SUCCESS)
            return false;
        I.potrf_lwork = lwork;
        I.dPotrfWork.ensure(lwork > 0 ? lwork : 1);
        I.dXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dSE.upload(se, nsh, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcIntTrans.upload(near.data(), 3 * ntrans, stream); }
        if (I.dInfo.n < 1) I.dInfo.alloc(1);
    } catch (const std::exception& ex) {
        I.last_error = std::string("periodic integrals: device allocation failed: ") + ex.what();
        return false;
    }
    I.sparse = false;
    I.profStart();
    const dim3 block(16, 16);
    const dim3 grid((nao + block.x - 1) / block.x, (nao + block.y - 1) / block.y);
    static const bool by_ao = std::getenv("CURCUMA_GPU_INTS_AO") != nullptr;
    const bool by_pairs = !by_ao && I.shellPairsCell(xyz_bohr, cell_L);
    k_overlap_h0_pbc<<<grid, block, 0, stream>>>(
        nao, I.basis_is_gfn2, I.dAo2sh.ptr, I.dAo2at.ptr, I.dAng.ptr, I.dIaoSh.ptr,
        I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dShZeta.ptr, I.dShpoly.ptr,
        I.dSE.ptr, I.dZ.ptr, I.dValence.ptr, I.dXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans,
        I.dPbcIntTrans.ptr, cut2, by_pairs ? 1 : 0, I.dS.ptr, I.dH0.ptr);
#define SHPAIR_RUN(LA, LB)                                                                                                    \
    k_overlap_h0_shellpair<LA, LB, true><<<(np + 255) / 256, 256, 0, stream>>>(                                               \
        np, nao, 0, I.dShPairCell.ptr + o, nullptr, nullptr, I.basis_is_gfn2, I.dAo2sh.ptr, I.dAo2at.ptr, I.dShNprim.ptr,     \
        I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dShZeta.ptr, I.dShpoly.ptr, I.dValence.ptr, I.dZ.ptr,         \
        I.dSE.ptr, I.dXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcIntTrans.ptr, cut2, I.dS.ptr, I.dH0.ptr, nullptr, nullptr)
    for (int cl = 0; by_pairs && cl < 9; ++cl) {
        const int o = I.shcell_off[cl], np = I.shcell_off[cl + 1] - o;
        if (np <= 0) continue;
        if (cl == 0) { SHPAIR_RUN(0, 0); }
        else if (cl == 1) { SHPAIR_RUN(0, 1); }
        else if (cl == 3) { SHPAIR_RUN(1, 0); }
        else if (cl == 4) { SHPAIR_RUN(1, 1); }
    }
#undef SHPAIR_RUN
    if (cudaGetLastError() != cudaSuccess) { I.last_error = "periodic overlap/H0 kernel failed"; return false; }
    I.profMark("integrals PBC: overlap + H0");
    if (want_mp) {
        const dim3 mgrid((nao + block.x - 1) / block.x, (nao + block.y - 1) / block.y);
        k_multipole_ints_pbc<<<mgrid, block, 0, stream>>>(
            nao, I.dAo2sh.ptr, I.dAo2at.ptr, I.dIaoSh.ptr, I.dAng.ptr, I.dShNprim.ptr, I.dShPrimOff.ptr,
            I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans,
            I.dPbcIntTrans.ptr, cut2, by_pairs ? 1 : 0, I.dDpInt.ptr, I.dQpInt.ptr);
#define SHPAIR_RUN(LA, LB)                                                                                                    \
    k_multipole_ints_shellpair<LA, LB, true><<<(np * (2 * LB + 1) + 255) / 256, 256, 0, stream>>>(                            \
        np, nao, 0, nn, I.dShPairCell.ptr + o, nullptr, nullptr, nullptr, nullptr, I.dAo2sh.ptr, I.dAo2at.ptr,                \
        I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dXyz.ptr, cell_L[0], cell_L[1], cell_L[2],    \
        ntrans, I.dPbcIntTrans.ptr, cut2, I.dDpInt.ptr, I.dQpInt.ptr)
        for (int cl = 0; by_pairs && cl < 9; ++cl) {
            const int o = I.shcell_off[cl], np = I.shcell_off[cl + 1] - o;
            if (np <= 0) continue;
            if (cl == 0) { SHPAIR_RUN(0, 0); }
            else if (cl == 1) { SHPAIR_RUN(0, 1); }
            else if (cl == 3) { SHPAIR_RUN(1, 0); }
            else if (cl == 4) { SHPAIR_RUN(1, 1); }
        }
#undef SHPAIR_RUN
        if (cudaGetLastError() != cudaSuccess) { I.last_error = "periodic multipole integral kernel failed"; return false; }
        I.profMark("integrals PBC: multipole");
    }
#ifdef USE_SYCL
    if (I.deferFactor(nao)) {   // probably not needed for this geometry, as in computeIntegrals
        if (cudaMemcpyAsync(I.dL.ptr, I.dS.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return false;
        I.l_pending = true;
        return cudaStreamSynchronize(stream) == cudaSuccess;
    }
#endif
    // L = chol(S), lower triangle in place (the convention of computeIntegrals and the host Eigen matrixL()),
    // probed like every device factor; a failed factor or probe fails the call (host build follows).
    if (cudaMemcpyAsync(I.dL.ptr, I.dS.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    int info = 1;
    if (cusolverDnDpotrf(I.cusolver, CUBLAS_FILL_MODE_LOWER, nao, I.dL.ptr, nao, I.dPotrfWork.ptr, I.potrf_lwork,
                         I.dInfo.ptr) != CUSOLVER_STATUS_SUCCESS)
        return false;
    if (cudaMemcpyAsync(&info, I.dInfo.ptr, sizeof(int), cudaMemcpyDeviceToHost, stream) != cudaSuccess) return false;
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    if (info != 0) { I.last_error = "periodic overlap is not positive definite (device Cholesky)"; return false; }
    const int pr = I.probeCholeskyFactor(nao);
    if (pr != 1) { I.last_error = "device Cholesky factor of the periodic S failed its probe"; return false; }
    I.profMark("integrals PBC: Cholesky of S");
    ++I.l_generation;
    return true;
}

// ---- Storage-independent SCF building blocks (Claude Generated, Sep 2026) ----------------
// Each dispatches to the dense nao^2 kernel or its screened-pair twin; the arithmetic per
// matrix element is the same in both.

bool XtbGpuContext::buildFockIntoC(int n, bool multipole)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
#if XTB_CARD_STEPS
    I.fc_valid = false;
#endif
    if (I.sparse) {
        const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
        double* Fout = I.dC.ptr;
        int nf = n;
#ifdef USE_SYCL
        if (I.split_on) { I.dSpF.ensure(I.sp_nnz); Fout = I.dSpF.ptr; nf = 0; }
        else { I.dC.ensure(static_cast<int>(nn)); Fout = I.dC.ptr; }
#endif
        if (nf > 0 && cudaMemsetAsync(Fout, 0, sizeof(double) * nn, stream) != cudaSuccess) return false;
        const bool mp = multipole && !I.dSpDp.empty();
        const int bs = 256;
        k_build_fock_sp<<<(I.sp_nnz + bs - 1) / bs, bs, 0, stream>>>(
            Fout, nf, I.sp_nnz, I.dSpRow.ptr, I.dSpCol.ptr, I.dSpPerm.ptr,
            I.dSpH0.ptr, I.dSpS.ptr, I.dVao.ptr,
            mp ? I.dSpDp.ptr : nullptr, mp ? I.dSpQp.ptr : nullptr,
            mp ? I.dVdp.ptr : nullptr, mp ? I.dVqp.ptr : nullptr, I.dAo2at.ptr);
        return cudaGetLastError() == cudaSuccess;
    }
    const dim3 block(16, 16);
    const dim3 grid((n + block.x - 1) / block.x, (n + block.y - 1) / block.y);
    k_build_fock_iso<<<grid, block, 0, stream>>>(I.dC.ptr, I.dH0.ptr, I.dS.ptr, I.dVao.ptr, n);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (multipole) {
        k_add_fock_multipole<<<grid, block, 0, stream>>>(I.dC.ptr, I.dDpInt.ptr, I.dQpInt.ptr,
                                                         I.dVdp.ptr, I.dVqp.ptr, I.dAo2at.ptr, n);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    return true;
}

bool XtbGpuContext::populationsAndBand(int n, double* band_out)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const int b1 = 128;
    if (I.sparse && !I.p_dense_valid) {
        k_pop_ao_spP<<<(n + b1 - 1) / b1, b1, 0, stream>>>(I.dPop.ptr, I.dSpP.ptr, I.dSpS.ptr,
                                                           I.dSpColPtr.ptr, I.dSpPerm.ptr, n);
        if (cudaGetLastError() != cudaSuccess) return false;
        return cublasDdot(I.cublas, I.sp_nnz, I.dSpP.ptr, 1, I.dSpH0.ptr, 1, band_out)
            == CUBLAS_STATUS_SUCCESS;
    }
    if (I.sparse) {
        k_pop_ao_sp<<<(n + b1 - 1) / b1, b1, 0, stream>>>(I.dPop.ptr, I.dP.ptr, I.dSpS.ptr,
                                                          I.dSpRow.ptr, I.dSpColPtr.ptr, I.dSpPerm.ptr, n);
        if (cudaGetLastError() != cudaSuccess) return false;
        // Band energy over the stored pairs: gather P, then dot with H0.
        const int bs = 256;
        k_sp_gather<<<(I.sp_nnz + bs - 1) / bs, bs, 0, stream>>>(I.dP.ptr, I.dSpRow.ptr, I.dSpCol.ptr,
                                                                 n, I.sp_nnz, I.dSpTmp.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        return cublasDdot(I.cublas, I.sp_nnz, I.dSpTmp.ptr, 1, I.dSpH0.ptr, 1, band_out)
            == CUBLAS_STATUS_SUCCESS;
    }
    k_pop_ao<<<(n + b1 - 1) / b1, b1, 0, stream>>>(I.dPop.ptr, I.dP.ptr, I.dS.ptr, n);
    if (cudaGetLastError() != cudaSuccess) return false;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    return cublasDdot(I.cublas, static_cast<int>(nn), I.dP.ptr, 1, I.dH0.ptr, 1, band_out)
        == CUBLAS_STATUS_SUCCESS;
}

void XtbGpuContext::Impl::launchQshFromPop(cudaStream_t s)
{
    const int b = 128;
    if (csr_ok) {
        k_qsh_gather<<<(basis_nsh + b - 1) / b, b, 0, s>>>(basis_nsh, dPop.ptr, dShAoOff.ptr, dQsh.ptr);
    } else {
        k_qsh_scatter<<<(resident_n + b - 1) / b, b, 0, s>>>(resident_n, dPop.ptr, dAo2sh.ptr, dQsh.ptr);
    }
}

void XtbGpuContext::Impl::launchQatFromPop(cudaStream_t s)
{
    const int b = 128;
    if (csr_ok) {
        k_qat_gather<<<(basis_nat + b - 1) / b, b, 0, s>>>(basis_nat, dPop.ptr, dAtAoOff.ptr, dQat.ptr);
    } else {
        k_qat_scatter<<<(resident_n + b - 1) / b, b, 0, s>>>(resident_n, dPop.ptr, dAo2at.ptr, dQat.ptr);
    }
}

void XtbGpuContext::Impl::launchQatFromQsh(const double* qsh, double* qat, cudaStream_t s)
{
    const int b = 128;
    if (csr_ok) {
        k_qat_from_qsh<<<(basis_nat + b - 1) / b, b, 0, s>>>(basis_nat, qsh, dAtShOff.ptr, qat);
    } else {
        cudaMemsetAsync(qat, 0, sizeof(double) * basis_nat, s);
        k_qsh_to_qat<<<(basis_nsh + b - 1) / b, b, 0, s>>>(basis_nsh, qsh, dSh2at.ptr, qat);
    }
}

bool XtbGpuContext::multipoleMomentsResident(int n, int nat)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    // Deterministic path (Oct 2026): per-AO partials, then a fixed-order sum per atom. The atomic accumulators need
    // zeroed targets, the gather overwrites them.
    double* part = nullptr;
    if (I.csr_ok) {
        try { I.dMomPart.ensure(static_cast<int>(static_cast<size_t>(n) * 9)); part = I.dMomPart.ptr; }
        catch (...) { part = nullptr; }
    }
    if (!part) {
        if (cudaMemsetAsync(I.dDpAt.ptr, 0, sizeof(double) * 3 * nat, stream) != cudaSuccess) return false;
        if (cudaMemsetAsync(I.dQpAt.ptr, 0, sizeof(double) * 6 * nat, stream) != cudaSuccess) return false;
    }
    const int b1 = 128;
    if (I.pairShort() && part && !I.sparse) {
        k_multipole_moments_dense_short<<<static_cast<unsigned>((32LL * n + b1 - 1) / b1), b1, 0, stream>>>(
            I.dP.ptr, I.dDpInt.ptr, I.dQpInt.ptr, n, part);
    } else if (I.pairShort() && part && I.sparse && !I.p_dense_valid) {
        k_multipole_moments_short<<<static_cast<unsigned>((32LL * n + b1 - 1) / b1), b1, 0, stream>>>(
            I.dSpP.ptr, I.dSpDp.ptr, I.dSpQp.ptr, I.dSpColPtr.ptr, n, I.sp_nnz, part);
    } else
    if (I.sparse && !I.p_dense_valid) {
        k_multipole_moments_spP<<<(n + b1 - 1) / b1, b1, 0, stream>>>(
            I.dDpAt.ptr, I.dQpAt.ptr, I.dSpP.ptr, I.dSpDp.ptr, I.dSpQp.ptr,
            I.dSpColPtr.ptr, I.dAo2at.ptr, n, I.sp_nnz, part);
    } else if (I.sparse) {
        k_multipole_moments_sp<<<(n + b1 - 1) / b1, b1, 0, stream>>>(
            I.dDpAt.ptr, I.dQpAt.ptr, I.dP.ptr, I.dSpDp.ptr, I.dSpQp.ptr,
            I.dSpRow.ptr, I.dSpColPtr.ptr, I.dAo2at.ptr, n, I.sp_nnz, part);
    } else {
        k_multipole_moments<<<(n + b1 - 1) / b1, b1, 0, stream>>>(
            I.dDpAt.ptr, I.dQpAt.ptr, I.dP.ptr, I.dDpInt.ptr, I.dQpInt.ptr, I.dAo2at.ptr, n, part);
    }
    if (part)
        k_mom_gather<<<(nat + b1 - 1) / b1, b1, 0, stream>>>(nat, I.dAtAoOff.ptr, part, I.dDpAt.ptr, I.dQpAt.ptr);
    return cudaGetLastError() == cudaSuccess;
}

bool XtbGpuContext::residentBeginComputed()
{
    if (!ok() || m_impl->basis_nao <= 0) return false;
    const int n = m_impl->basis_nao;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    try {
        // dH0/dS/dL already hold the device-computed integrals (computeIntegrals).
        // Allocate the resident SCF work buffers, like residentBegin but without
        // uploading any matrix. ensure() reuses the allocation across MD/opt steps.
        // Claude Generated (Sep 2026): Cw (n x ncol) and the FP64/FP32 eigensolver workspaces
        // are allocated on first use by the density build and eigensolveResidentFock, which
        // keep only one precision's workspace at a time.
#ifdef USE_SYCL
        if (!m_impl->splitWanted())   // else buildFockIntoC, should the dense path be taken after all
#endif
        m_impl->dC.ensure(static_cast<int>(nn));
        // Screened storage keeps P on the pattern during the loop; dense P only on demand.
        if (!m_impl->sparse) m_impl->dP.ensure(static_cast<int>(nn));
        else m_impl->dP.free();
        m_impl->dEps.ensure(n);
        m_impl->dVao.ensure(n);
        m_impl->dOcc.ensure(n);
        m_impl->dPop.ensure(n);
        if (m_impl->dInfo.n < 1) m_impl->dInfo.alloc(1);
    } catch (const std::exception& e) {
        m_impl->last_error = std::string("device allocation failed: ") + e.what();
        m_impl->releaseLarge();
        return false;
    }
    m_impl->resident_n = n;
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::downloadCn(double* cn_out)
{
    if (!ok() || m_impl->basis_nat <= 0 || !cn_out) return false;
    m_impl->dCN.download(cn_out, m_impl->basis_nat, m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::downloadSelfEnergy(double* se_out)
{
    if (!ok() || m_impl->basis_nsh <= 0 || !se_out) return false;
    m_impl->dSE.download(se_out, m_impl->basis_nsh, m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

// Screened storage: scatter the stored pairs into a zeroed host dense matrix (the host keeps
// dense S/H0 for properties and the CPU fallback). Claude Generated (Sep 2026).
static bool scatterToHost(CudaBuffer<double>& values, const std::vector<int>& row,
                          const std::vector<int>& col, int n, int ncomp, int nnz,
                          double* out, cudaStream_t stream)
{
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    std::vector<double> v(static_cast<size_t>(ncomp) * nnz);
    values.download(v.data(), ncomp * nnz, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    // Claude Generated (Sep 29, 2026): zero fill and scatter split over host threads. Every
    // stored pair has its own target element, so the ranges never collide and the result is
    // identical to the serial loop (polymer_2x: 313 ms per matrix serial).
    const unsigned nt = std::max(1u, std::min(8u, std::thread::hardware_concurrency()));
    auto parallel = [nt](size_t count, const auto& body) {
        std::vector<std::thread> pool;
        for (unsigned t = 0; t < nt; ++t)
            pool.emplace_back([&, t]() { body(count * t / nt, count * (t + 1) / nt); });
        for (auto& th : pool) th.join();
    };
    parallel(static_cast<size_t>(ncomp) * nn,
             [&](size_t a, size_t b) { std::fill(out + a, out + b, 0.0); });
    for (int k = 0; k < ncomp; ++k) {
        double* dst = out + static_cast<size_t>(k) * nn;
        parallel(static_cast<size_t>(nnz), [&](size_t a, size_t b) {
            for (size_t e = a; e < b; ++e)
                dst[static_cast<size_t>(row[e]) + static_cast<size_t>(col[e]) * n] = v[d_mp_at(k, static_cast<size_t>(nnz), e, ncomp)];
        });
    }
    return true;
}

bool XtbGpuContext::downloadOverlap(double* S_out)
{
    if (!ok() || m_impl->basis_nao <= 0 || !S_out) return false;
    if (m_impl->sparse)
        return scatterToHost(m_impl->dSpS, m_impl->h_sp_row, m_impl->h_sp_col, m_impl->basis_nao, 1,
                             m_impl->sp_nnz, S_out, m_impl->stream);
    const size_t nn = static_cast<size_t>(m_impl->basis_nao) * m_impl->basis_nao;
    m_impl->dS.download(S_out, static_cast<int>(nn), m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::downloadH0(double* H0_out)
{
    if (!ok() || m_impl->basis_nao <= 0 || !H0_out) return false;
    if (m_impl->sparse)
        return scatterToHost(m_impl->dSpH0, m_impl->h_sp_row, m_impl->h_sp_col, m_impl->basis_nao, 1,
                             m_impl->sp_nnz, H0_out, m_impl->stream);
    const size_t nn = static_cast<size_t>(m_impl->basis_nao) * m_impl->basis_nao;
    m_impl->dH0.download(H0_out, static_cast<int>(nn), m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::downloadCholesky(double* L_out)
{
    if (!ok() || m_impl->basis_nao <= 0 || !L_out) return false;
    const size_t nn = static_cast<size_t>(m_impl->basis_nao) * m_impl->basis_nao;
    if (!m_impl->ensureFactor(m_impl->basis_nao)) return false;
    m_impl->dL.download(L_out, static_cast<int>(nn), m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::downloadGamma(double* gamma_out)
{
    if (!ok() || m_impl->basis_nsh <= 0 || m_impl->dGamma.empty() || !gamma_out) return false;
    const size_t nn = static_cast<size_t>(m_impl->basis_nsh) * m_impl->basis_nsh;
    m_impl->dGamma.download(gamma_out, static_cast<int>(nn), m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

bool XtbGpuContext::downloadMultipoleInts(double* dp_int3, double* qp_int6)
{
    if (!ok() || m_impl->basis_nao <= 0 || !dp_int3 || !qp_int6)
        return false;
    if (m_impl->sparse) {
        if (m_impl->dSpDp.empty()) return false;
        return scatterToHost(m_impl->dSpDp, m_impl->h_sp_row, m_impl->h_sp_col, m_impl->basis_nao, 3,
                             m_impl->sp_nnz, dp_int3, m_impl->stream)
            && scatterToHost(m_impl->dSpQp, m_impl->h_sp_row, m_impl->h_sp_col, m_impl->basis_nao, 6,
                             m_impl->sp_nnz, qp_int6, m_impl->stream);
    }
    if (m_impl->dDpInt.empty()) return false;
    const size_t nn = static_cast<size_t>(m_impl->basis_nao) * m_impl->basis_nao;
    m_impl->dDpInt.download(dp_int3, static_cast<int>(3 * nn), m_impl->stream);
    m_impl->dQpInt.download(qp_int6, static_cast<int>(6 * nn), m_impl->stream);
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

/* ====================================================================== *
 *  Stage 5 (Part A): single-shot D4 EEQ charge model on the device.
 *  Self-contained (no beginBasis): builds CN + the (N+1) augmented matrix +
 *  RHS on the device, factors with cusolverDnDgetrf (partial-pivot LU — the
 *  augmented system is symmetric *indefinite*, so LU, not Cholesky), solves
 *  with getrs. The LU factor, CN and per-atom params stay resident so
 *  eeqChargeResponseGradient reuses them. Claude Generated.
 * ====================================================================== */
bool XtbGpuContext::eeqCharges(int N, const double* xyz_bohr,
                               const double* chi, const double* gam,
                               const double* alpha_sq, const double* cnf,
                               const double* rcov_bohr, double total_charge,
                               double* q_out)
{
    if (!ok() || N <= 0 || !xyz_bohr || !chi || !gam || !alpha_sq || !cnf
        || !rcov_bohr || !q_out)
        return false;
    const int m = N + 1;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dEeqXyz.ensure(3 * N);
        m_impl->dEeqChi.ensure(N);
        m_impl->dEeqGam.ensure(N);
        m_impl->dEeqAlp.ensure(N);
        m_impl->dEeqCnf.ensure(N);
        m_impl->dEeqRcov.ensure(N);
        m_impl->dEeqCn.ensure(N);
        m_impl->dEeqCnRaw.ensure(N);
        m_impl->dEeqM.ensure(m * m);
        m_impl->dEeqRhs.ensure(m);
        m_impl->dEeqQ.ensure(N);
        m_impl->dEeqIpiv.ensure(m);
        if (m_impl->dInfo.n < 1) m_impl->dInfo.alloc(1);
    } catch (...) {
        return false;
    }

    m_impl->dEeqXyz.upload(xyz_bohr, 3 * N, stream);
    m_impl->dEeqChi.upload(chi, N, stream);
    m_impl->dEeqGam.upload(gam, N, stream);
    m_impl->dEeqAlp.upload(alpha_sq, N, stream);
    m_impl->dEeqCnf.upload(cnf, N, stream);
    m_impl->dEeqRcov.upload(rcov_bohr, N, stream);

    const int b = 128;
    k_d4eeq_cn<<<(N + b - 1) / b, b, 0, stream>>>(N, m_impl->dEeqXyz.ptr,
                                                  m_impl->dEeqRcov.ptr,
                                                  m_impl->dEeqCn.ptr, m_impl->dEeqCnRaw.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    const dim3 blk(16, 16);
    const dim3 grd((m + blk.x - 1) / blk.x, (m + blk.y - 1) / blk.y);
    k_d4eeq_build<<<grd, blk, 0, stream>>>(N, m_impl->dEeqXyz.ptr, m_impl->dEeqAlp.ptr,
                                           m_impl->dEeqGam.ptr, m_impl->dEeqM.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    k_d4eeq_rhs<<<(m + b - 1) / b, b, 0, stream>>>(N, m_impl->dEeqChi.ptr, m_impl->dEeqCnf.ptr,
                                                   m_impl->dEeqCn.ptr, total_charge,
                                                   m_impl->dEeqRhs.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    // LU factor M (getrf) then solve M·[q;λ] = [b;Q] (getrs). Workspace query is
    // size-stable for fixed m, so the buffer is reused across geometry steps.
    int lwork = 0;
    if (cusolverDnDgetrf_bufferSize(m_impl->cusolver, m, m, m_impl->dEeqM.ptr, m, &lwork)
        != CUSOLVER_STATUS_SUCCESS)
        return false;
    try {
        m_impl->eeq_lwork = lwork;
        m_impl->dEeqWork.ensure(lwork > 0 ? lwork : 1);
    } catch (...) {
        return false;
    }
    if (cusolverDnDgetrf(m_impl->cusolver, m, m, m_impl->dEeqM.ptr, m,
                         m_impl->dEeqWork.ptr, m_impl->dEeqIpiv.ptr, m_impl->dInfo.ptr)
        != CUSOLVER_STATUS_SUCCESS)
        return false;
    if (cusolverDnDgetrs(m_impl->cusolver, CUBLAS_OP_N, m, 1, m_impl->dEeqM.ptr, m,
                         m_impl->dEeqIpiv.ptr, m_impl->dEeqRhs.ptr, m, m_impl->dInfo.ptr)
        != CUSOLVER_STATUS_SUCCESS)
        return false;
    // rhs head N holds the atomic charges q → keep resident for the response.
    if (cudaMemcpyAsync(m_impl->dEeqQ.ptr, m_impl->dEeqRhs.ptr, sizeof(double) * N,
                        cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    int info = 1;
    if (cudaMemcpyAsync(&info, m_impl->dInfo.ptr, sizeof(int),
                        cudaMemcpyDeviceToHost, stream) != cudaSuccess)
        return false;
    m_impl->dEeqQ.download(q_out, N, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    m_impl->eeq_n = (info == 0) ? N : 0;
    return info == 0;
}

bool XtbGpuContext::eeqChargeResponseGradient(int N, const double* dEdq, double* grad_add)
{
    if (!ok() || N <= 0 || N != m_impl->eeq_n || !dEdq || !grad_add)
        return false;
    const int m = N + 1;
    cudaStream_t stream = m_impl->stream;
    if (N <= 1) {                       // no pairwise geometry dependence
        for (int i = 0; i < 3 * N; ++i) grad_add[i] = 0.0;
        return true;
    }
    try {
        m_impl->dEeqDedq.ensure(N);
        m_impl->dEeqAdjRhs.ensure(m);
        m_impl->dEeqU.ensure(N);
        m_impl->dEeqGrad.ensure(3 * N);
    } catch (...) {
        return false;
    }
    m_impl->dEeqDedq.upload(dEdq, N, stream);

    const int b = 128;
    k_d4eeq_adjoint_rhs<<<(m + b - 1) / b, b, 0, stream>>>(N, m_impl->dEeqDedq.ptr,
                                                           m_impl->dEeqAdjRhs.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    // Adjoint: M·z = [dEdq;0], reusing the LU factor + pivots from eeqCharges.
    if (cusolverDnDgetrs(m_impl->cusolver, CUBLAS_OP_N, m, 1, m_impl->dEeqM.ptr, m,
                         m_impl->dEeqIpiv.ptr, m_impl->dEeqAdjRhs.ptr, m, m_impl->dInfo.ptr)
        != CUSOLVER_STATUS_SUCCESS)
        return false;
    // dEeqAdjRhs head N = z_q. Build the per-atom CN-response weight then the pairs.
    k_d4eeq_u<<<(N + b - 1) / b, b, 0, stream>>>(N, m_impl->dEeqAdjRhs.ptr, m_impl->dEeqCnf.ptr,
                                                 m_impl->dEeqCn.ptr, m_impl->dEeqCnRaw.ptr,
                                                 m_impl->dEeqU.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    k_d4eeq_response<<<(N + b - 1) / b, b, 0, stream>>>(N, m_impl->dEeqXyz.ptr, m_impl->dEeqAlp.ptr,
                                                        m_impl->dEeqRcov.ptr, m_impl->dEeqQ.ptr,
                                                        m_impl->dEeqAdjRhs.ptr, m_impl->dEeqU.ptr,
                                                        m_impl->dEeqGrad.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    // Download the N×3 [3a+k] response contribution; the host adds it to its accumulator.
    m_impl->dEeqGrad.download(grad_add, 3 * N, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

/* ====================================================================== *
 *  Stage 5 (Part B1): atomic Mulliken charges from the resident density.
 *  Reduces the resident dPop (= pop_ao, set by residentDensity) into the
 *  resident dQat via the resident AO→atom map; q_at_out optionally downloads
 *  the result for validation. dQat stays resident for the in-SCF D4 potential.
 * ====================================================================== */
bool XtbGpuContext::residentAtomicCharges(const double* n0_at, int nat, double* q_at_out)
{
    if (!ok() || nat <= 0 || m_impl->resident_n <= 0 || m_impl->dPop.empty()
        || m_impl->dAo2at.empty() || !n0_at)
        return false;
    const int nao = m_impl->resident_n;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dN0at.ensure(nat);
        m_impl->dQat.ensure(nat);
    } catch (...) {
        return false;
    }
    // q_at ← n0_at, then subtract each AO population into its atom bin.
    m_impl->dN0at.upload(n0_at, nat, stream);
    if (cudaMemcpyAsync(m_impl->dQat.ptr, m_impl->dN0at.ptr, sizeof(double) * nat,
                        cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    const int b = 128;
    m_impl->launchQatFromPop(stream);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (q_at_out) m_impl->dQat.download(q_at_out, nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Stage 6 (S6.2): shell Mulliken charges from the resident density populations.
// q_sh ← n0_sh, then subtract each AO population into its shell bin (dAo2sh). The
// shell half of updatePopulationsFromPopAo, mirroring residentAtomicCharges. The
// result stays resident in dQsh for the device SCC energy (S6.3) + Broyden (S6.4);
// q_sh_out optionally downloads it for validation. Requires the resident dAo2sh
// (Stage-3 device-integral path). Claude Generated.
bool XtbGpuContext::residentShellCharges(const double* n0_sh, int nsh, double* q_sh_out)
{
    if (!ok() || nsh <= 0 || m_impl->resident_n <= 0 || m_impl->dPop.empty()
        || m_impl->dAo2sh.empty() || !n0_sh)
        return false;
    const int nao = m_impl->resident_n;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dN0sh.ensure(nsh);
        m_impl->dQsh.ensure(nsh);
    } catch (...) {
        return false;
    }
    m_impl->dN0sh.upload(n0_sh, nsh, stream);
    if (cudaMemcpyAsync(m_impl->dQsh.ptr, m_impl->dN0sh.ptr, sizeof(double) * nsh,
                        cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    const int b = 128;
    m_impl->launchQshFromPop(stream);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (q_sh_out) m_impl->dQsh.download(q_sh_out, nsh, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

/* ====================================================================== *
 *  Stage 5 (Part B2): in-SCF GFN2 D4 atom-potential dE_D4/dq on the device.
 *  beginDispersion uploads the geometry-fixed reference data once per geometry
 *  (c6_flat is element data → uploaded once per process); dispersionDedq runs
 *  the per-iteration O(N²) contraction + BJ disp_sum from the host-built W/dWq.
 * ====================================================================== */
bool XtbGpuContext::beginDispersion(int nat, const int* Z, const double* sqrtZr4r2,
                                    const int* nref, const double* xyz_bohr,
                                    const double* c6_flat, int c6_flat_len,
                                    double s6, double s8, double a1, double a2, double cutoff)
{
    if (!ok() || nat <= 0 || !Z || !sqrtZr4r2 || !nref || !xyz_bohr
        || !c6_flat || c6_flat_len <= 0)
        return false;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dD4Z.ensure(nat);
        m_impl->dD4Nref.ensure(nat);
        m_impl->dD4Sqrt.ensure(nat);
        m_impl->dD4Xyz.ensure(3 * nat);
        m_impl->dD4W.ensure(nat * Impl::D4_MAX_REF);
        m_impl->dD4dWq.ensure(nat * Impl::D4_MAX_REF);
        m_impl->dD4Dedq.ensure(nat);
        if (!m_impl->d4_c6_uploaded || m_impl->dD4C6Flat.n < c6_flat_len)
            m_impl->dD4C6Flat.ensure(c6_flat_len);
    } catch (...) {
        return false;
    }
    m_impl->dD4Z.upload(Z, nat, stream);
    m_impl->dD4Nref.upload(nref, nat, stream);
    m_impl->dD4Sqrt.upload(sqrtZr4r2, nat, stream);
    m_impl->dD4Xyz.upload(xyz_bohr, 3 * nat, stream);
    m_impl->h_d4_xyz.assign(xyz_bohr, xyz_bohr + 3 * nat);
    if (m_impl->pair_kernels) {
        std::vector<int> number(119, -1), slot(nat), slotz;
        std::vector<double> slotr;
        bool usable = true;
        for (int i = 0; i < nat && usable; ++i) {
            usable = Z[i] >= 1 && Z[i] <= 118 && nref[i] > 0;
            if (!usable) break;
            if (number[Z[i]] < 0) { number[Z[i]] = static_cast<int>(slotz.size()); slotz.push_back(Z[i] - 1); slotr.push_back(sqrtZr4r2[i]); }
            slot[i] = number[Z[i]];
            usable = sqrtZr4r2[i] == slotr[slot[i]];
        }
        m_impl->d4_nslot = usable && slotz.size() <= 8 ? static_cast<int>(slotz.size()) : 0;   // D4_SLOTS
        if (m_impl->d4_nslot > 0) {
            m_impl->dD4Slot.upload(slot.data(), nat, stream);
            m_impl->dD4SlotZ.upload(slotz.data(), m_impl->d4_nslot, stream);
            m_impl->dD4SlotR.upload(slotr.data(), m_impl->d4_nslot, stream);
            if (cudaStreamSynchronize(stream) != cudaSuccess) return false;   // the host vectors end here
        }
    }
    // The reference C6 block is element data (geometry- AND molecule-independent):
    // upload it only once per process. ensure() keeps the allocation across steps.
    if (!m_impl->d4_c6_uploaded) {
        m_impl->dD4C6Flat.upload(c6_flat, c6_flat_len, stream);
        m_impl->d4_c6_uploaded = true;
    }
    m_impl->d4_nat = nat;
    m_impl->d4_s6 = s6; m_impl->d4_s8 = s8; m_impl->d4_a1 = a1; m_impl->d4_a2 = a2;
    m_impl->d4_cut = cutoff;
    m_impl->d4_pbc_ready = false;   // G4b: a new geometry needs beginDispersionImages again
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::dispersionDedq(int nat, const double* W, const double* dWq, double* dEdq_out)
{
    if (!ok() || nat <= 0 || nat != m_impl->d4_nat || !W || !dWq || !dEdq_out
        || m_impl->dD4C6Flat.empty())
        return false;
    cudaStream_t stream = m_impl->stream;
    m_impl->dD4W.upload(W, nat * Impl::D4_MAX_REF, stream);
    m_impl->dD4dWq.upload(dWq, nat * Impl::D4_MAX_REF, stream);
    const double cut2 = m_impl->d4_cut * m_impl->d4_cut;
    const int b = 128;
    k_d4_dedq<<<(nat + b - 1) / b, b, 0, stream>>>(
        nat, 118, Impl::D4_MAX_REF, m_impl->dD4Z.ptr, m_impl->dD4Nref.ptr,
        m_impl->dD4Sqrt.ptr, m_impl->dD4Xyz.ptr, m_impl->dD4C6Flat.ptr,
        m_impl->dD4W.ptr, m_impl->dD4dWq.ptr,
        m_impl->d4_s6, m_impl->d4_s8, m_impl->d4_a1, m_impl->d4_a2, cut2,
        m_impl->dD4Dedq.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->dD4Dedq.download(dEdq_out, nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Sep 2026): post-SCF D4 on the device (CUDA twins of the ROCm path). For a
// 7k-atom GFN2 run the host ATM term alone was ~90 % of the 40 s post-SCF phase.
bool XtbGpuContext::dispersionGradient(int nat, const double* W, const double* dWq, const double* dWc,
                                       double* e_atom_out, double* grad_out,
                                       double* dEdcn_out, double* dEdq_out)
{
    if (!ok() || nat <= 0 || nat != m_impl->d4_nat || !W || !dWq || !dWc || !e_atom_out
        || !grad_out || !dEdcn_out || !dEdq_out || m_impl->dD4C6Flat.empty())
        return false;
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const int wlen = nat * Impl::D4_MAX_REF;
    try {
        I.dD4dWc.ensure(wlen);
        I.dD4Eat.ensure(nat);
        I.dD4Grad.ensure(3 * nat);
        I.dD4Dcn.ensure(nat);
    } catch (...) {
        return false;
    }
    I.dD4W.upload(W, wlen, stream);
    I.dD4dWq.upload(dWq, wlen, stream);
    I.dD4dWc.upload(dWc, wlen, stream);
    const double cut2 = I.d4_cut * I.d4_cut;
    const int b = 128;
    k_d4_grad<<<static_cast<unsigned>((static_cast<long long>(GATHER_LANES) * nat + b - 1) / b), b, 0, stream>>>(
        nat, 118, Impl::D4_MAX_REF, I.dD4Z.ptr, I.dD4Nref.ptr, I.dD4Sqrt.ptr, I.dD4Xyz.ptr,
        I.dD4C6Flat.ptr, I.dD4W.ptr, I.dD4dWq.ptr, I.dD4dWc.ptr,
        I.d4_s6, I.d4_s8, I.d4_a1, I.d4_a2, cut2,
        I.dD4Eat.ptr, I.dD4Grad.ptr, I.dD4Dcn.ptr, I.dD4Dedq.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.dD4Eat.download(e_atom_out, nat, stream);
    I.dD4Grad.download(grad_out, 3 * nat, stream);
    I.dD4Dcn.download(dEdcn_out, nat, stream);
    I.dD4Dedq.download(dEdq_out, nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::dispersionATM(int nat, const double* c6, const double* dc6dcn,
                                  double s9, double a1, double a2, double alp, double cutoff,
                                  double* e_atom_out, double* grad_out, double* dEdcn_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || nat != I.d4_nat || !c6 || !dc6dcn || !e_atom_out || !grad_out
        || !dEdcn_out || static_cast<int>(I.h_d4_xyz.size()) != 3 * nat)
        return false;
    cudaStream_t stream = I.stream;
    const double cut2 = cutoff * cutoff;

    // Neighbour list (host, threaded): atoms within the cutoff, ascending, self excluded.
    std::vector<std::vector<int>> nbl(nat);
    {
        const double* xyz = I.h_d4_xyz.data();
        const unsigned hw = std::max(1u, std::min(std::thread::hardware_concurrency(), 32u));
        std::vector<std::thread> pool;
        for (unsigned t = 0; t < hw; ++t)
            pool.emplace_back([&, t]() {
                for (int a = static_cast<int>(t); a < nat; a += static_cast<int>(hw))
                    for (int x = 0; x < nat; ++x) {
                        if (x == a) continue;
                        const double dx = xyz[3*x] - xyz[3*a], dy = xyz[3*x+1] - xyz[3*a+1], dz = xyz[3*x+2] - xyz[3*a+2];
                        if (dx*dx + dy*dy + dz*dz <= cut2) nbl[a].push_back(x);
                    }
            });
        for (auto& th : pool) th.join();
    }
    std::vector<int> nbptr(nat + 1, 0), nb;
    size_t total = 0;
    for (int a = 0; a < nat; ++a) total += nbl[a].size();
    if (total > static_cast<size_t>(INT_MAX)) return false;
    nb.reserve(total);
    for (int a = 0; a < nat; ++a) {
        nbptr[a] = static_cast<int>(nb.size());
        nb.insert(nb.end(), nbl[a].begin(), nbl[a].end());
    }
    nbptr[nat] = static_cast<int>(nb.size());

    const size_t nn = static_cast<size_t>(nat) * nat;
    if (nn > static_cast<size_t>(INT_MAX)) return false;
    try {
        I.dD4AtmC6.ensure(static_cast<int>(nn));
        I.dD4AtmDc6.ensure(static_cast<int>(nn));
        I.dD4Eat.ensure(nat);
        I.dD4Grad.ensure(3 * nat);
        I.dD4Dcn.ensure(nat);
        I.dD4NbPtr.upload(nbptr.data(), nat + 1, stream);
        I.dD4Nb.upload(nb.empty() ? nbptr.data() : nb.data(), std::max<int>(1, static_cast<int>(nb.size())), stream);
    } catch (...) {
        return false;
    }
    I.dD4AtmC6.upload(c6, static_cast<int>(nn), stream);
    I.dD4AtmDc6.upload(dc6dcn, static_cast<int>(nn), stream);
    if (I.thread_per_atom) {
        const int b = 64;
        k_d4_atm_nl<<<(nat + b - 1) / b, b, 0, stream>>>(
            nat, I.dD4Xyz.ptr, I.dD4Sqrt.ptr, I.dD4AtmC6.ptr, I.dD4AtmDc6.ptr, I.dD4NbPtr.ptr, I.dD4Nb.ptr,
            s9, a1, a2, alp, cut2, I.dD4Eat.ptr, I.dD4Grad.ptr, I.dD4Dcn.ptr);
    } else {
        const int b = 128;                                   // 4 atoms (warps) per block
        const long long threads = 32LL * nat;
        k_d4_atm_nl_w<<<static_cast<unsigned>((threads + b - 1) / b), b, 0, stream>>>(
            nat, I.dD4Xyz.ptr, I.dD4Sqrt.ptr, I.dD4AtmC6.ptr, I.dD4AtmDc6.ptr, I.dD4NbPtr.ptr, I.dD4Nb.ptr,
            s9, a1, a2, alp, cut2, I.dD4Eat.ptr, I.dD4Grad.ptr, I.dD4Dcn.ptr);
    }
    if (cudaGetLastError() != cudaSuccess) return false;
    I.dD4Eat.download(e_atom_out, nat, stream);
    I.dD4Grad.download(grad_out, 3 * nat, stream);
    I.dD4Dcn.download(dEdcn_out, nat, stream);
    const bool okk = cudaStreamSynchronize(stream) == cudaSuccess;
    // The nat^2 reference matrices are only needed for this call.
    I.dD4AtmC6.free();
    I.dD4AtmDc6.free();
    return okk;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G3): periodic multipole interaction matrices (kernel k_mp_amat_pbc).
// Claude Generated (Nov 2026, WP-PERIODIC-XTB R2): the on-site self terms of the periodic multipole matrices on the
// device copy (same additions as the host loop of buildMultipoleInteractionMatricesPeriodic; blocks of k_mp_amat_pbc).
__global__ void k_mp_pbc_self(int nat, double add_dd, double add_sq, double* __restrict__ dd, double* __restrict__ sq)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const size_t n2 = static_cast<size_t>(nat) * nat, ii = static_cast<size_t>(i) * nat + i;
    for (int k = 0; k < 3; ++k) dd[(k * 3 + k) * n2 + ii] += add_dd;
    sq[0 * n2 + ii] += add_sq;
    sq[2 * n2 + ii] += add_sq;
    sq[5 * n2 + ii] += add_sq;
}

bool XtbGpuContext::multipoleMatricesPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* cell_L,
                                              int ndtrans, const double* dtrans, int nrtrans, const double* rtrans,
                                              const double* kexp, double alpha, double dmp3, double dmp5, double sd_f,
                                              double sq_f, double fac, double* const* out18)
{
    Impl& I = *m_impl;
    if (m_impl) m_impl->mp_pbc_resident = false;
    if (!ok() || nat <= 0 || ndtrans <= 0 || nrtrans < 0 || !xyz_bohr || !mrad || !cell_L || !dtrans
        || (nrtrans > 0 && (!rtrans || !kexp)))
        return false;
    const size_t n2 = static_cast<size_t>(nat) * nat;
    if (18 * n2 > static_cast<size_t>(INT_MAX)) return false;
    cudaStream_t stream = I.stream;
    // R2 (Nov 2026): keep a resident copy for the periodic device potential (beginPotentialPeriodic) while the
    // 18 blocks stay below 2 GB; out18 == nullptr skips the host download (R4).
    const bool keep = 18.0 * static_cast<double>(n2) * sizeof(double) < 2.0e9;
    if (!out18 && !keep) return false;
    try {
        I.profStart();
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcMrad.upload(mrad, nat, stream);
        I.dPbcDtrans.upload(dtrans, 3 * ndtrans, stream);
        std::vector<double> kh, fh;
        if (nrtrans > 0) nrtrans = pbcHalfSpace(nrtrans, rtrans, kexp, kh, fh);
        if (nrtrans > 0) {
            I.dPbcRtrans.upload(kh.data(), 3 * nrtrans, stream);
            I.dPbcKexp.upload(fh.data(), nrtrans, stream);
        }
        // the resident matrices are filled in place; a buffer of their own only when they are too large to stay
        double *sd, *dd, *sq;
        if (keep) {
            I.dMpAmatSD.ensure(static_cast<int>(3 * n2)); I.dMpAmatDD.ensure(static_cast<int>(9 * n2)); I.dMpAmatSQ.ensure(static_cast<int>(6 * n2));
            sd = I.dMpAmatSD.ptr; dd = I.dMpAmatDD.ptr; sq = I.dMpAmatSQ.ptr;
        } else {
            I.dPbcAmat.ensure(static_cast<int>(18 * n2));
            sd = I.dPbcAmat.ptr; dd = sd + 3 * n2; sq = sd + 12 * n2;
        }
        const int nphase = nat * nrtrans;
        I.dPbcPhase.ensure(2 * std::max(1, nphase));
        if (nphase > 0)
            k_mp_phases<<<(nphase + 255) / 256, 256, 0, stream>>>(nat, nrtrans, I.dPbcXyz.ptr, I.dPbcRtrans.ptr, I.dPbcPhase.ptr);
        const dim3 blk(16, 16);
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        k_mp_amat_pbc<<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcMrad.ptr, cell_L[0], cell_L[1], cell_L[2],
                                               ndtrans, I.dPbcDtrans.ptr, nrtrans,
                                               nrtrans > 0 ? I.dPbcRtrans.ptr : nullptr,
                                               nrtrans > 0 ? I.dPbcKexp.ptr : nullptr, I.dPbcPhase.ptr, alpha, dmp3, dmp5, sd_f, sq_f,
                                               fac, sd, dd, sq);
        if (cudaGetLastError() != cudaSuccess) return false;
        if (out18)
            for (int b = 0; b < 18; ++b)
                if (cudaMemcpyAsync(out18[b], b < 3 ? sd + b * n2 : b < 12 ? dd + (b - 3) * n2 : sq + (b - 12) * n2, n2 * sizeof(double),
                                    cudaMemcpyDeviceToHost, stream) != cudaSuccess)
                    return false;
        const bool kept = keep;
        if (keep) {
            // self terms of buildMultipoleInteractionMatricesPeriodic (added there on the host after the download):
            // dipole 2 (-2/3 alpha^3/sqrt(pi)) on the dd diagonal blocks, quadrupole 4/9 alpha^3/sqrt(pi) on sq 0, 2, 5
            const double a3 = alpha * alpha * alpha / 1.7724538509055159;
            const double add_dd = 2.0 * (-2.0 / 3.0 * a3), add_sq = 4.0 / 9.0 * a3;
            k_mp_pbc_self<<<(nat + 127) / 128, 128, 0, stream>>>(nat, add_dd, add_sq, dd, sq);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        I.profMark("PBC: multipole matrices");
        I.mp_pbc_resident = kept;
        I.mp_pbc_nat = kept ? nat : 0;
    } catch (...) {
        return false;
    }
    I.dPbcAmat.free();
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G2): periodic shell gamma (kernels k_ewald_phase, k_ewald_finish,
// k_gamma_pbc, reciprocal rank update by cublasDsyrk). Any failure returns false and the host loop runs.
bool XtbGpuContext::ewaldGammaPeriodic(int nat, const double* xyz_bohr, const double* cell_L, double alpha,
                                       double volume, double r_cut, int nk, const double* ktab, int nsh,
                                       const int* sh2at, const double* hardness, bool harmonic, double gexp, int nko,
                                       const double* ko_trans, double ko_cut, double* gamma_out)
{
    Impl& I = *m_impl;
    if (!ok() || !I.cublas || nat <= 0 || nsh <= 0 || nk < 0 || nko <= 0 || !xyz_bohr || !cell_L || !sh2at
        || !hardness || !ko_trans || !gamma_out || (nk > 0 && !ktab) || !(alpha > 0.0) || !(volume > 0.0))
        return false;
    const size_t n2 = static_cast<size_t>(nat) * nat, s2 = static_cast<size_t>(nsh) * nsh;
    if (n2 > static_cast<size_t>(INT_MAX) || s2 > static_cast<size_t>(INT_MAX)) return false;
    // k block: the phase matrix M (nat x 2 nb) stays below 128 MB
    const int nb_max = std::max(1, std::min(std::max(nk, 1), static_cast<int>((16u << 20) / (2u * static_cast<unsigned>(nat)))));
    cudaStream_t stream = I.stream;
    bool okk = true, gamma_kept = false;
    I.gamma_pbc_resident = false;
    try {
        I.profStart();
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        if (nk > 0) I.dPbcKtab.upload(ktab, 4 * nk, stream);
        { const std::vector<double> near = pbcReachable(ko_trans, nko, cell_L, ko_cut * ko_cut); I.dPbcKoTrans.upload(near.data(), 3 * nko, stream); }
        I.dPbcShAt.upload(sh2at, nsh, stream);
        I.dPbcShG.upload(hardness, nsh, stream);
        I.dPbcEwA.ensure(static_cast<int>(n2));
        const std::vector<double> direct = pbcTranslations(cell_L, r_cut);
        I.dPbcEwTrans.upload(direct.data(), static_cast<int>(direct.size()), stream);
        I.dPbcGamma.ensure(static_cast<int>(s2));
        if (nk > 0) I.dPbcEwM.ensure(2 * nb_max * nat);
        if (cudaMemsetAsync(I.dPbcEwA.ptr, 0, n2 * sizeof(double), stream) != cudaSuccess) okk = false;
        const double one = 1.0;
        for (int k0 = 0; okk && k0 < nk; k0 += nb_max) {
            const int nb = std::min(nb_max, nk - k0);
            const long long nt = static_cast<long long>(nat) * nb;
            k_ewald_phase<<<static_cast<unsigned>((nt + 255) / 256), 256, 0, stream>>>(nat, nb, I.dPbcKtab.ptr + 4 * k0,
                                                                                      I.dPbcXyz.ptr, I.dPbcEwM.ptr);
            if (cudaGetLastError() != cudaSuccess) { okk = false; break; }
            if (cublasDsyrk(I.cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, nat, 2 * nb, &one, I.dPbcEwM.ptr, nat, &one,
                            I.dPbcEwA.ptr, nat) != CUBLAS_STATUS_SUCCESS) { okk = false; break; }
        }
        if (okk) {
            const double cself = 2.0 * alpha / sqrt(M_PI);
            const double cbg = M_PI / (alpha * alpha * volume);
            const dim3 blk(16, 16);
            k_ewald_finish<<<dim3((nat + 15) / 16, (nat + 15) / 16), blk, 0, stream>>>(
                nat, I.dPbcXyz.ptr, cell_L[0], cell_L[1], cell_L[2], alpha, r_cut * r_cut, static_cast<int>(direct.size() / 3),
                I.dPbcEwTrans.ptr, cself, cbg, I.dPbcEwA.ptr);
            if (cudaGetLastError() != cudaSuccess) okk = false;
            if (okk) {
                k_gamma_pbc<<<dim3((nsh + 15) / 16, (nsh + 15) / 16), blk, 0, stream>>>(
                    nsh, nat, I.dPbcShAt.ptr, I.dPbcShG.ptr, harmonic ? 1 : 0, gexp, I.dPbcEwA.ptr, I.dPbcXyz.ptr,
                    cell_L[0], cell_L[1], cell_L[2], nko, I.dPbcKoTrans.ptr, ko_cut, I.dPbcGamma.ptr);
                if (cudaGetLastError() != cudaSuccess) okk = false;
            }
            if (okk && cudaMemcpyAsync(gamma_out, I.dPbcGamma.ptr, s2 * sizeof(double), cudaMemcpyDeviceToHost,
                                       stream) != cudaSuccess)
                okk = false;
            // R2 (Nov 2026): the resident copy of the periodic potential (beginPotentialPeriodic, sccEnergy)
            if (okk) {
                I.dGamma.ensure(static_cast<int>(s2));
                gamma_kept = cudaMemcpyAsync(I.dGamma.ptr, I.dPbcGamma.ptr, s2 * sizeof(double), cudaMemcpyDeviceToDevice,
                                             stream) == cudaSuccess;
            }
        }
    } catch (...) {
        okk = false;
    }
    okk = (cudaStreamSynchronize(stream) == cudaSuccess) && okk;
    I.profMark("PBC: Ewald and Klopman-Ohno gamma");
    I.gamma_pbc_resident = okk && gamma_kept;
    I.dPbcEwM.free();
    I.dPbcEwA.free();
    I.dPbcGamma.free();
    return okk;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5d): periodic repulsion (kernels k_rep_pbc, k_rep_rows).
bool XtbGpuContext::repulsionPeriodic(int nat, const double* xyz_bohr, const double* alpha, const double* zeff,
                                      const int* light, double kexp, double kexp_light, double rexp,
                                      const double* cell_L, int ntrans, const double* trans, double cut2,
                                      bool gradient, bool want_virial, double* energy_out, double* grad_out,
                                      double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !xyz_bohr || !alpha || !zeff || !light || !cell_L || !trans
        || (!gradient && !energy_out) || (gradient && !grad_out) || (gradient && want_virial && !vir9_out))
        return false;
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (nn > static_cast<size_t>(INT_MAX)) return false;
    cudaStream_t stream = I.stream;
    const dim3 blk(16, 16);   // 256 threads: the block tree of the virial assumes a power of two
    const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
    bool okk = true;
    std::vector<double> erow;
    try {
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcRepAlp.upload(alpha, nat, stream);
        I.dPbcRepZeff.upload(zeff, nat, stream);
        I.dPbcRepLight.upload(light, nat, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcRepTrans.upload(near.data(), 3 * ntrans, stream); }
        if (!gradient) {
            I.dPbcRepE.ensure(static_cast<int>(nn) + nat);
            double* ep = I.dPbcRepE.ptr;
            k_rep_pbc<false, false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcRepAlp.ptr, I.dPbcRepZeff.ptr,
                I.dPbcRepLight.ptr, kexp, kexp_light, rexp, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcRepTrans.ptr,
                cut2, ep, nullptr, nullptr);
            if (cudaGetLastError() != cudaSuccess) okk = false;
            if (okk) {
                k_rep_rows<<<(nat + 127) / 128, 128, 0, stream>>>(nat, ep, ep + nn);
                if (cudaGetLastError() != cudaSuccess) okk = false;
            }
            erow.resize(nat);
            if (okk && cudaMemcpyAsync(erow.data(), ep + nn, sizeof(double) * nat, cudaMemcpyDeviceToHost, stream)
                           != cudaSuccess)
                okk = false;
        } else {
            I.dPbcRepFix.ensure(3 * nat + 9);
            if (cudaMemsetAsync(I.dPbcRepFix.ptr, 0, sizeof(double) * (3 * nat + 9), stream) != cudaSuccess) okk = false;
            double* gfix = I.dPbcRepFix.ptr;
            double* vfix = gfix + 3 * nat;
            if (okk) {
                if (want_virial)
                    k_rep_pbc<true, true><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcRepAlp.ptr,
                        I.dPbcRepZeff.ptr, I.dPbcRepLight.ptr, kexp, kexp_light, rexp, cell_L[0], cell_L[1], cell_L[2],
                        ntrans, I.dPbcRepTrans.ptr, cut2, nullptr, gfix, vfix);
                else
                    k_rep_pbc<true, false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcRepAlp.ptr,
                        I.dPbcRepZeff.ptr, I.dPbcRepLight.ptr, kexp, kexp_light, rexp, cell_L[0], cell_L[1], cell_L[2],
                        ntrans, I.dPbcRepTrans.ptr, cut2, nullptr, gfix, vfix);
                if (cudaGetLastError() != cudaSuccess) okk = false;
            }
            const int nfix = 3 * nat + 9;
            if (okk) {
                k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, gfix);
                if (cudaGetLastError() != cudaSuccess) okk = false;
            }
            if (okk && cudaMemcpyAsync(grad_out, gfix, sizeof(double) * 3 * nat, cudaMemcpyDeviceToHost, stream)
                           != cudaSuccess)
                okk = false;
            if (okk && want_virial
                && cudaMemcpyAsync(vir9_out, vfix, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
                okk = false;
        }
    } catch (...) {
        okk = false;
    }
    okk = (cudaStreamSynchronize(stream) == cudaSuccess) && okk;
    I.dPbcRepE.free();
    if (!okk) return false;
    if (gradient) {
        int fix_bad = 0;   // a non-finite or out-of-range contribution: fail (the host loop runs), reset the flag
        if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
        if (fix_bad) {
            const int zero = 0;
            cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
            return false;
        }
    } else {
        double e = 0.0;
        for (int i = 0; i < nat; ++i) e += erow[i];   // fixed atom order
        *energy_out = e;
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5c): periodic CN chain rule (kernel k_cnchain_pbc).
bool XtbGpuContext::cnChainGradientPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* dEdcn,
                                            const double* cell_L, int ntrans, const double* trans, double cut2,
                                            bool gfn1, bool want_virial, double* grad_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !xyz_bohr || !rcov || !dEdcn || !cell_L || !trans || !grad_out
        || (want_virial && !vir9_out))
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcCnRcov.upload(rcov, nat, stream);
        I.dPbcCnDedcn.upload(dEdcn, nat, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcCnTrans.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcCnFix.ensure(3 * nat + 9);
        if (cudaMemsetAsync(I.dPbcCnFix.ptr, 0, sizeof(double) * (3 * nat + 9), stream) != cudaSuccess) return false;
        double* gfix = I.dPbcCnFix.ptr;
        double* vfix = gfix + 3 * nat;
        const dim3 blk(16, 16);   // 256 threads: the block tree of the virial assumes a power of two
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        if (want_virial)
            k_cnchain_pbc<true><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcCnRcov.ptr, I.dPbcCnDedcn.ptr,
                cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcCnTrans.ptr, cut2, gfn1 ? 1 : 0, gfix, vfix);
        else
            k_cnchain_pbc<false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcCnRcov.ptr, I.dPbcCnDedcn.ptr,
                cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcCnTrans.ptr, cut2, gfn1 ? 1 : 0, gfix, vfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        const int nfix = 3 * nat + 9;
        k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, gfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.dPbcCnFix.download(grad_out, 3 * nat, stream);
        if (want_virial && cudaMemcpyAsync(vir9_out, vfix, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            return false;
    } catch (...) {
        return false;
    }
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    int fix_bad = 0;   // a non-finite or out-of-range contribution: fail (the host loop runs), reset the flag
    if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
    if (fix_bad) {
        const int zero = 0;
        cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
        return false;
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB C1): periodic D4 CN chain rule (kernel k_d4cnfold_pbc).
bool XtbGpuContext::d4CnFoldPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* en,
                                     const double* dEdcn, double kn, double k4, double k5, double k6,
                                     const double* cell_L, int ntrans, const double* trans, double cut2,
                                     bool want_virial, double* grad_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !xyz_bohr || !rcov || !en || !dEdcn || !cell_L || !trans || !grad_out
        || (want_virial && !vir9_out))
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcCnRcov.upload(rcov, nat, stream);
        I.dPbcCnEn.upload(en, nat, stream);
        I.dPbcCnDedcn.upload(dEdcn, nat, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcCnTrans.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcCnFix.ensure(3 * nat + 9);
        if (cudaMemsetAsync(I.dPbcCnFix.ptr, 0, sizeof(double) * (3 * nat + 9), stream) != cudaSuccess) return false;
        double* gfix = I.dPbcCnFix.ptr;
        double* vfix = gfix + 3 * nat;
        const dim3 blk(16, 16);   // 256 threads: the block tree of the virial assumes a power of two
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        if (want_virial)
            k_d4cnfold_pbc<true><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcCnRcov.ptr, I.dPbcCnEn.ptr,
                I.dPbcCnDedcn.ptr, kn, k4, k5, k6, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcCnTrans.ptr, cut2,
                gfix, vfix);
        else
            k_d4cnfold_pbc<false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcCnRcov.ptr, I.dPbcCnEn.ptr,
                I.dPbcCnDedcn.ptr, kn, k4, k5, k6, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcCnTrans.ptr, cut2,
                gfix, vfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        const int nfix = 3 * nat + 9;
        k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, gfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.dPbcCnFix.download(grad_out, 3 * nat, stream);
        if (want_virial && cudaMemcpyAsync(vir9_out, vfix, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            return false;
    } catch (...) {
        return false;
    }
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    int fix_bad = 0;   // a non-finite or out-of-range contribution: fail (the host loop runs), reset the flag
    if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
    if (fix_bad) {
        const int zero = 0;
        cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
        return false;
    }
    return true;
}

/// W in dPbcWmat after a pseudo-diagonalisation step (Claude Generated, Dec 2026): the occupied orbitals span the right space but do not
/// diagonalise F, so W = C_o (2 G) C_o^T with G = C_o^T F C_o, F from the potentials in dVao, dVdp, dVqp; the same statement as in
/// computeGradient. we: occupation times energy, used for the partly occupied orbitals of fractionalStep() only.
bool XtbGpuContext::rotatedWeightedDensity(int n, const double* we, int ncol, bool multipole)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const size_t nn = static_cast<size_t>(n) * n;
    const double one = 1.0, zero = 0.0;
#if XTB_CARD_STEPS
    const bool fractional = I.loop_open && I.fr_ready;
    if (fractional && ncol > I.fr_m) return false;
#else
    const bool fractional = false;
#endif
    const int no = fractional ? ncol : std::min(ncol, I.loop_nocc_pairs);
    if (no <= 0 || (I.loop_open && !fractional)) return false;
    CudaBuffer<double> Cbak, Goo, Cw;
    const double* Co = I.dC.ptr;
    const double* T = nullptr;   // F C_o
#if XTB_CARD_STEPS
    if (!fractional) T = fockTimesC(n, no, multipole);
    static const bool w64 = std::getenv("CURCUMA_GPU_W_FP64") != nullptr;   // the FP64 products, for comparison
    if (T && !w64 && I.pseudo_occ64 && no == I.loop_nocc_pairs && I.dP.n >= static_cast<int>(nn)) {
        double mean = 0.0;
        for (int k = 0; k < no; ++k) mean += 0.5 * we[k] / no;
        std::swap(I.dW, I.dPbcWmat);
        const bool done = I.weightedDensityF(n, no, Co, T, 2.0 * mean, false);
        std::swap(I.dW, I.dPbcWmat);
        I.dFcT.free();
        return done;
    }
#endif
    Goo.ensure(no * no);
    Cw.ensure(n * no);
    if (!T) {
        Cbak.ensure(static_cast<int>(nn));
        if (cudaMemcpyAsync(Cbak.ptr, I.dC.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return false;
        const bool done = buildFockIntoC(n, multipole)
            && cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, n, &one, I.dC.ptr, n, Cbak.ptr, n, &zero, Cw.ptr, n) == CUBLAS_STATUS_SUCCESS;
        if (cudaMemcpyAsync(I.dC.ptr, Cbak.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess || !done) return false;
        T = Cw.ptr;
    }
    if (cublasDgemm(I.cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, n, &one, Co, n, T, n, &zero, Goo.ptr, no) != CUBLAS_STATUS_SUCCESS) return false;
    double scale = 2.0;
#if XTB_CARD_STEPS
    I.dFcT.free();
    if (fractional) {
        I.dOcc.upload(we, no, stream);
        k_fractional_weight<<<256, 256, 0, stream>>>(Goo.ptr, I.dOcc.ptr, no, std::min(no, I.fr_full));
        if (cudaGetLastError() != cudaSuccess) return false;
        scale = 1.0;
    }
#endif
    return cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_N, n, no, no, &scale, Co, n, Goo.ptr, no, &zero, Cw.ptr, n) == CUBLAS_STATUS_SUCCESS
        && cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, no, &one, Cw.ptr, n, Co, n, &zero, I.dPbcWmat.ptr, n) == CUBLAS_STATUS_SUCCESS
        && cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB H1): periodic H0/Pulay gradient (kernel k_grad_h0_pulay_pbc). P is the
// resident dP of this SCF (residentFinalize), W = C(:, 0:ncol) diag(we) C(:, 0:ncol)^T is built here from the resident
// dC (the dgemm of residentEnergyWeightedDensity) and never downloaded. grad_out[3 nat], dEdcn_out[nat] and vir9_out
// are the contributions of section 2b only (the on-site CN term stays on the host).
bool XtbGpuContext::h0PulayGradientPeriodic(int nat, const double* xyz_bohr, const double* se, const double* v_ao,
                                            const double* v_dp, const double* v_qp, const double* we, int ncol,
                                            const double* cell_L, int ntrans, const double* trans, double cut2,
                                            bool multipole, bool want_virial, double* grad_out, double* dEdcn_out,
                                            double* vir9_out)
{
    Impl& I = *m_impl;
    const int n = I.basis_nao, nsh = I.basis_nsh;
    if (!ok() || !I.cublas || nat <= 0 || nat != I.basis_nat || n <= 0 || n != I.resident_n || ncol <= 0 || ncol > n
        || ntrans <= 0 || !xyz_bohr || !se || !v_ao || !we || !cell_L || !trans || !grad_out || !dEdcn_out
        || (want_virial && !vir9_out) || (multipole && (!v_dp || !v_qp || !I.basis_is_gfn2)))
        return false;
    const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
    if (nn > static_cast<size_t>(INT_MAX) || I.dC.n < static_cast<int>(nn) || I.dP.n < static_cast<int>(nn))
        return false;
    cudaStream_t stream = I.stream;
    bool okk = true;
    try {
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcH0Se.upload(se, nsh, stream);
        I.dPbcH0Vao.upload(v_ao, n, stream);
        if (multipole) {
            I.dPbcH0Vdp.upload(v_dp, 3 * nat, stream);
            I.dPbcH0Vqp.upload(v_qp, 6 * nat, stream);
        }
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcH0Trans.upload(near.data(), 3 * ntrans, stream); }
        // W: with every weight < 0 (occupied eps < 0, the usual case) W = -Cs Cs^T, Cs = C diag(sqrt(-we)), by dsyrk
        // (n^2 ncol flops instead of 2 n^2 ncol), else the dgemm; the kernel reads the lower triangle only.
        bool all_neg = true;
        for (int k = 0; k < ncol; ++k)
            if (!(we[k] < 0.0)) { all_neg = false; break; }
        std::vector<double> wabs;
        if (all_neg) {
            wabs.resize(ncol);
            for (int k = 0; k < ncol; ++k) wabs[k] = -we[k];
        }
        I.profStart();
        I.dPbcWocc.upload(all_neg ? wabs.data() : we, ncol, stream);
        I.dPbcCw.ensure(n * ncol);
        I.dPbcWmat.ensure(static_cast<int>(nn));
        const bool rotated = !I.c_exact_eigenvectors;
        if (rotated) {   // the orbitals do not diagonalise F: W from C_o^T F C_o at the potentials of this call
            if (I.dVao.n < n || (multipole && (I.dVdp.n < 3 * nat || I.dVqp.n < 6 * nat))) return false;
            I.dVao.upload(v_ao, n, stream);
            if (multipole) { I.dVdp.upload(v_dp, 3 * nat, stream); I.dVqp.upload(v_qp, 6 * nat, stream); }
            okk = rotatedWeightedDensity(n, we, ncol, multipole);
        }
        const dim3 wb(16, 16);
        const dim3 wg((n + wb.x - 1) / wb.x, (ncol + wb.y - 1) / wb.y);
        if (rotated) {}
        else if (all_neg) k_scale_cols_sqrt<<<wg, wb, 0, stream>>>(I.dPbcCw.ptr, I.dC.ptr, I.dPbcWocc.ptr, n, ncol);
        else k_scale_cols<<<wg, wb, 0, stream>>>(I.dPbcCw.ptr, I.dC.ptr, I.dPbcWocc.ptr, n, ncol);
        if (cudaGetLastError() != cudaSuccess) okk = false;
        const double one = 1.0, zero = 0.0, mone = -1.0;
        if (okk && !rotated && all_neg
            && cublasDsyrk(I.cublas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, ncol, &mone, I.dPbcCw.ptr, n, &zero,
                           I.dPbcWmat.ptr, n) != CUBLAS_STATUS_SUCCESS)
            okk = false;
        if (okk && !rotated && !all_neg
            && cublasDgemm(I.cublas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, ncol, &one, I.dPbcCw.ptr, n, I.dC.ptr, n,
                           &zero, I.dPbcWmat.ptr, n) != CUBLAS_STATUS_SUCCESS)
            okk = false;
        I.profMark(rotated ? "grad PBC: W from G_oo" : all_neg ? "grad PBC: W (dsyrk)" : "grad PBC: W (dgemm)");
        static const bool by_ao = [] { const char* e = std::getenv("CURCUMA_GPU_GRAD_AO"); return e && *e && *e != '0'; }();
        const bool by_pairs = !by_ao && I.shellPairsCell(xyz_bohr, cell_L);
        const int nfix = 4 * nat + 9 + (by_pairs && want_virial ? 9 * nat : 0);
        I.dPbcH0Fix.ensure(nfix);   // grad 3 nat | dEdcn nat | vir 9 | virial of the shell pairs 9 nat
        if (okk && cudaMemsetAsync(I.dPbcH0Fix.ptr, 0, sizeof(double) * nfix, stream) != cudaSuccess)
            okk = false;
        double* gfix = I.dPbcH0Fix.ptr;
        double* efix = gfix + 3 * nat;
        double* vfix = efix + nat;
        const dim3 blk(16, 16);   // 256 threads: the block tree of the virial assumes a power of two
        const dim3 grd((n + 15) / 16, (n + 15) / 16);
        const double* vdp = multipole ? I.dPbcH0Vdp.ptr : nullptr;
        const double* vqp = multipole ? I.dPbcH0Vqp.ptr : nullptr;
#define H0PBC_ARGS n, I.basis_is_gfn2, I.dAo2sh.ptr, I.dAo2at.ptr, I.dAng.ptr, I.dIaoSh.ptr, I.dShNprim.ptr,          \
        I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr, I.dShZeta.ptr, I.dShpoly.ptr, I.dKcn.ptr, I.dPbcH0Se.ptr, \
        I.dZ.ptr, I.dValence.ptr, I.dPbcXyz.ptr, I.dP.ptr, I.dPbcWmat.ptr, I.dPbcH0Vao.ptr, vdp, vqp, cell_L[0],      \
        cell_L[1], cell_L[2], ntrans, I.dPbcH0Trans.ptr, cut2, by_pairs ? 1 : 0, gfix, efix, vfix
        if (okk) {
            if (want_virial && multipole) k_grad_h0_pulay_pbc<true, true><<<grd, blk, 0, stream>>>(H0PBC_ARGS);
            else if (want_virial)         k_grad_h0_pulay_pbc<true, false><<<grd, blk, 0, stream>>>(H0PBC_ARGS);
            else if (multipole)           k_grad_h0_pulay_pbc<false, true><<<grd, blk, 0, stream>>>(H0PBC_ARGS);
            else                          k_grad_h0_pulay_pbc<false, false><<<grd, blk, 0, stream>>>(H0PBC_ARGS);
            if (cudaGetLastError() != cudaSuccess) okk = false;
        }
#undef H0PBC_ARGS
#define SHPAIR_RUN(LA, LB, MP, CELL)                                                                                          \
    k_grad_h0_shellpair<LA, LB, MP, CELL><<<(np + 255) / 256, 256, 0, stream>>>(                                              \
        np, n, 0, 1, I.dShPairCell.ptr + o, nullptr, nullptr, nullptr, nullptr, nullptr, I.dP.ptr, I.dPbcWmat.ptr,            \
        I.basis_is_gfn2, I.dAo2sh.ptr, I.dAo2at.ptr, I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr, I.dPrimCoeff.ptr,    \
        I.dShZeta.ptr, I.dShpoly.ptr, I.dKcn.ptr, I.dValence.ptr, I.dZ.ptr, I.dPbcH0Se.ptr, I.dPbcXyz.ptr, I.dPbcH0Vao.ptr,   \
        vdp, vqp, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcH0Trans.ptr, cut2, vfix + 9, gfix, efix)
#define SHPAIR_CASE(LA, LB)                                                                                                   \
    case 3 * LA + LB:                                                                                                         \
        if (want_virial) { if (multipole) { SHPAIR_RUN(LA, LB, 1, 2); } else { SHPAIR_RUN(LA, LB, 0, 2); } }                  \
        else if (multipole) { SHPAIR_RUN(LA, LB, 1, 1); } else { SHPAIR_RUN(LA, LB, 0, 1); }                                  \
        break;
        for (int cl = 0; okk && by_pairs && cl < 9; ++cl) {
            const int o = I.shcell_off[cl], np = I.shcell_off[cl + 1] - o;
            if (np <= 0) continue;
            switch (cl) { SHPAIR_CASE(0, 0) SHPAIR_CASE(0, 1) SHPAIR_CASE(1, 0) SHPAIR_CASE(1, 1) }
        }
        if (cudaGetLastError() != cudaSuccess) okk = false;
#undef SHPAIR_CASE
#undef SHPAIR_RUN
        I.profMark("grad PBC: H0/Pulay kernel");
        if (okk) {
            k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, gfix);
            if (cudaGetLastError() != cudaSuccess) okk = false;
        }
        if (okk && cudaMemcpyAsync(grad_out, gfix, sizeof(double) * 3 * nat, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            okk = false;
        if (okk && cudaMemcpyAsync(dEdcn_out, efix, sizeof(double) * nat, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            okk = false;
        if (okk && want_virial
            && cudaMemcpyAsync(vir9_out, vfix, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            okk = false;
        if (okk && want_virial && by_pairs) {
            std::vector<double> va(9 * static_cast<size_t>(nat));
            okk = cudaMemcpyAsync(va.data(), vfix + 9, sizeof(double) * va.size(), cudaMemcpyDeviceToHost, stream) == cudaSuccess
                && cudaStreamSynchronize(stream) == cudaSuccess;
            for (size_t k = 0; okk && k < va.size(); ++k) vir9_out[k % 9] += va[k];
        }
    } catch (...) {
        okk = false;
    }
    okk = (cudaStreamSynchronize(stream) == cudaSuccess) && okk;
    I.dPbcCw.free();
    I.dPbcWmat.free();
    if (!okk) return false;
    int fix_bad = 0;   // a non-finite or out-of-range contribution: fail (the host loop runs), reset the flag
    if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
    if (fix_bad) {
        const int zero = 0;
        cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
        return false;
    }
    return true;
}

// Shared tail of the fixed-point gradient calls: convert, download grad (3 nat) and vir9, check the range flag.
static bool pbcFixFinish(cudaStream_t stream, double* fix, int nat, bool want_virial, double* grad_out, double* vir9_out)
{
    const int nfix = 3 * nat + 9;
    k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, fix);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (cudaMemcpyAsync(grad_out, fix, sizeof(double) * 3 * nat, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
        return false;
    if (want_virial && cudaMemcpyAsync(vir9_out, fix + 3 * nat, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream)
                           != cudaSuccess)
        return false;
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    int fix_bad = 0;
    if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
    if (fix_bad) {
        const int zero = 0;
        cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
        return false;
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB H2): point-charge Ewald gradient + strain derivative (real and reciprocal
// parts; the background virial stays on the host). ktab as ewaldGammaPeriodic (kx ky kz w per k).
bool XtbGpuContext::ewaldGradientPeriodic(int nat, const double* xyz_bohr, const double* q_at, const double* cell_L,
                                          double alpha, double r_cut, int nk, const double* ktab, bool want_virial,
                                          double* grad_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || nk < 0 || !xyz_bohr || !q_at || !cell_L || (nk > 0 && !ktab) || !grad_out
        || (want_virial && !vir9_out))
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.profStart();
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcEgQ.upload(q_at, nat, stream);
        if (nk > 0) {
            I.dPbcEgKtab.upload(ktab, 4 * nk, stream);
            I.dPbcEgSf.ensure(2 * nk);
        }
        I.dPbcEgFix.ensure(3 * nat + 9);
        if (cudaMemsetAsync(I.dPbcEgFix.ptr, 0, sizeof(double) * (3 * nat + 9), stream) != cudaSuccess) return false;
        double* gfix = I.dPbcEgFix.ptr;
        double* vfix = gfix + 3 * nat;
        const std::vector<double> direct = pbcTranslations(cell_L, r_cut);
        const int nt = static_cast<int>(direct.size() / 3);
        I.dPbcEwTrans.upload(direct.data(), 3 * nt, stream);
        const dim3 blk(16, 16);
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        if (want_virial)
            k_ewg_real<true><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcEgQ.ptr, cell_L[0], cell_L[1], cell_L[2],
                                                      alpha, r_cut * r_cut, nt, I.dPbcEwTrans.ptr, gfix, vfix);
        else
            k_ewg_real<false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcEgQ.ptr, cell_L[0], cell_L[1], cell_L[2],
                                                       alpha, r_cut * r_cut, nt, I.dPbcEwTrans.ptr, gfix, vfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        if (nk > 0) {
            k_ewg_sf<<<nk, 256, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcEgQ.ptr, I.dPbcEgKtab.ptr, I.dPbcEgSf.ptr);
            if (want_virial) k_ewg_kvir<<<1, 256, 0, stream>>>(nk, I.dPbcEgKtab.ptr, I.dPbcEgSf.ptr, alpha, vfix);
            k_ewg_kgrad<<<(nat + 127) / 128, 128, 0, stream>>>(nat, nk, I.dPbcXyz.ptr, I.dPbcEgQ.ptr, I.dPbcEgKtab.ptr,
                                                               I.dPbcEgSf.ptr, gfix);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        const bool r = pbcFixFinish(stream, gfix, nat, want_virial, grad_out, vir9_out);
        I.profMark("grad PBC: Ewald gradient");
        return r;
    } catch (...) {
        return false;
    }
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB H2): Klopman-Ohno remainder gradient + virial (kernel k_ko_grad_pbc).
bool XtbGpuContext::koGradientPeriodic(int nat, const double* xyz_bohr, int nsh, const int* sh2at, const double* hardness,
                                       bool harmonic, double gexp, const double* q_sh, const double* cell_L, int ntrans,
                                       const double* trans, double cut2, double rcut, bool want_virial,
                                       double* grad_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || nsh <= 0 || ntrans <= 0 || !xyz_bohr || !sh2at || !hardness || !q_sh || !cell_L || !trans
        || !grad_out || (want_virial && !vir9_out))
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.profStart();
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcKoShAt.upload(sh2at, nsh, stream);
        I.dPbcKoG.upload(hardness, nsh, stream);
        I.dPbcKoQsh.upload(q_sh, nsh, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, std::min(cut2, rcut * rcut)); I.dPbcKoTr.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcKoFix.ensure(3 * nat + 9);
        if (cudaMemsetAsync(I.dPbcKoFix.ptr, 0, sizeof(double) * (3 * nat + 9), stream) != cudaSuccess) return false;
        double* gfix = I.dPbcKoFix.ptr;
        double* vfix = gfix + 3 * nat;
        if (want_virial)
            k_ko_grad_pbc<true><<<nsh, 128, 0, stream>>>(nsh, I.dPbcKoShAt.ptr, I.dPbcKoG.ptr, harmonic ? 1 : 0, gexp,
                I.dPbcKoQsh.ptr, I.dPbcXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcKoTr.ptr, cut2, rcut,
                gfix, vfix);
        else
            k_ko_grad_pbc<false><<<nsh, 128, 0, stream>>>(nsh, I.dPbcKoShAt.ptr, I.dPbcKoG.ptr, harmonic ? 1 : 0, gexp,
                I.dPbcKoQsh.ptr, I.dPbcXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcKoTr.ptr, cut2, rcut,
                gfix, vfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        const bool r = pbcFixFinish(stream, gfix, nat, want_virial, grad_out, vir9_out);
        I.profMark("grad PBC: KO remainder");
        return r;
    } catch (...) {
        return false;
    }
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB B1 (Claude Generated, Nov 2026): dftd4 EN-weighted covalent CN with lattice    *
 *  images (dispersion::computeD4CovalentCNPeriodic), layout of k_cn_pbc: one block per atom i,   *
 *  128 threads stride over j and its images (T = 0 skipped for j = i, r2 < cut2), fixed-order     *
 *  block tree. countf = k4 exp(-(|en_i - en_j| + k5)^2 / k6) 0.5 (1 + erf(-kn (r/rcov_ij - 1))).  *
 *  Not bitwise to the host (summation order, device erf).                                         *
 * ---------------------------------------------------------------------------------------------- */
__global__ void k_d4_cn_pbc(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                            const double* __restrict__ rad, const double* __restrict__ en, double kn, double k4,
                            double k5, double k6, double Lx, double Ly, double Lz, int ntr,
                            const double* __restrict__ trans, double cut2, double* __restrict__ cn)
{
    const int i = blockIdx.x;
    if (i >= nat) return;
    const int zi = Z[i];
    double acc = 0.0;
    if (zi >= 1 && zi <= 118) {
        for (int j = threadIdx.x; j < nat; j += blockDim.x) {
            const int zj = Z[j];
            if (zj < 1 || zj > 118) continue;
            const double rcov = rad[zi] + rad[zj];
            const double t = fabs(en[zi] - en[zj]) + k5;
            const double den = k4 * exp(-(t * t) / k6);
            double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
            double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
            s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
            s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
            for (int tt = (i == j) ? 1 : 0; tt < ntr; ++tt) {
                const double dx = d0x - trans[3 * tt], dy = d0y - trans[3 * tt + 1], dz = d0z - trans[3 * tt + 2];
                const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
                if (r2 >= cut2 || r2 < 1.0e-24) continue;
                acc += den * (0.5 * (1.0 + erf(-kn * (sqrt(r2) / rcov - 1.0))));
            }
        }
    }
    __shared__ double red[128];
    red[threadIdx.x] = acc;
    __syncthreads();
    for (int st = blockDim.x / 2; st > 0; st >>= 1) {
        if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
        __syncthreads();
    }
    if (threadIdx.x == 0) cn[i] = red[0];
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB B1): periodic D4 covalent CN (kernel k_d4_cn_pbc).
bool XtbGpuContext::d4CovalentCnPeriodic(int nat, const int* Z, const double* xyz_bohr, const double* rad,
                                         const double* en, double kn, double k4, double k5, double k6,
                                         const double* cell_L, int ntrans, const double* trans, double cut2,
                                         double* cn_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !Z || !xyz_bohr || !rad || !en || !cell_L || !trans || !cn_out) return false;
    cudaStream_t stream = I.stream;
    try {
        I.profStart();
        I.dD4CnZ.upload(Z, nat, stream);
        I.dD4CnXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dD4Rad.upload(rad, 119, stream);
        I.dD4En.upload(en, 119, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcCnTrans.upload(near.data(), 3 * ntrans, stream); }
        I.dD4CnOut.ensure(nat);
        k_d4_cn_pbc<<<nat, 128, 0, stream>>>(nat, I.dD4CnZ.ptr, I.dD4CnXyz.ptr, I.dD4Rad.ptr, I.dD4En.ptr, kn, k4, k5,
                                             k6, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcCnTrans.ptr, cut2,
                                             I.dD4CnOut.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.dD4CnOut.download(cn_out, nat, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        I.profMark("PBC: D4 covalent CN");
    } catch (...) {
        return false;
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB H3): periodic coordination number (kernel k_cn_pbc).
bool XtbGpuContext::cnPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* cell_L, int ntrans,
                               const double* trans, double cut2, int mode, double* cn_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !xyz_bohr || !rcov || !cell_L || !trans || !cn_out) return false;
    cudaStream_t stream = I.stream;
    try {
        I.profStart();
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcCnRcov.upload(rcov, nat, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcCnTrans.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcCnOut.ensure(nat);
        k_cn_pbc<<<nat, 128, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcCnRcov.ptr, cell_L[0], cell_L[1],
                                                        cell_L[2], ntrans, I.dPbcCnTrans.ptr, cut2, mode, I.dPbcCnOut.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.dPbcCnOut.download(cn_out, nat, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        I.profMark("PBC: coordination number");
    } catch (...) {
        return false;
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5a): periodic multipole gradient (kernel k_mp_grad_pbc).
bool XtbGpuContext::multipoleGradientPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* q_at,
                                           const double* dp_at, const double* qp_at, const double* cell_L, int ndtrans,
                                           const double* dtrans, int nrtrans, const double* rtrans, const double* kexp,
                                           double alpha, double fac, double sd_f, double sq_f, double dmp3, double dmp5,
                                           bool want_virial, double* grad_out, double* dEdr_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ndtrans <= 0 || nrtrans < 0 || !xyz_bohr || !mrad || !q_at || !dp_at || !qp_at || !cell_L
        || !dtrans || !grad_out || !dEdr_out || (want_virial && !vir9_out) || (nrtrans > 0 && (!rtrans || !kexp)))
        return false;
    cudaStream_t stream = I.stream;
    bool vir_sf = false, k_sf = false;   // M1, M2
    double kv9[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
    try {
        I.profStart();
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcMrad.upload(mrad, nat, stream);
        I.dPbcQ.upload(q_at, nat, stream);
        I.dPbcDp.upload(dp_at, 3 * nat, stream);
        I.dPbcQp.upload(qp_at, 6 * nat, stream);
        I.dPbcDtrans.upload(dtrans, 3 * ndtrans, stream);
        std::vector<double> kh, fh;
        if (nrtrans > 0) nrtrans = pbcHalfSpace(nrtrans, rtrans, kexp, kh, fh);
        if (nrtrans > 0) {
            I.dPbcRtrans.upload(kh.data(), 3 * nrtrans, stream);
            I.dPbcKexp.upload(fh.data(), nrtrans, stream);
        }
        I.dPbcGfix.ensure(4 * nat + 9);   // grad 3 nat | dEdr nat | vir 9
        if (cudaMemsetAsync(I.dPbcGfix.ptr, 0, sizeof(double) * (4 * nat + 9), stream) != cudaSuccess) return false;
        double* gfix = I.dPbcGfix.ptr;
        double* efix = gfix + 3 * nat;
        double* vfix = efix + nat;
        const dim3 blk(16, 16);   // 256 threads: the block tree of the virial assumes a power of two
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        const double* rt = nrtrans > 0 ? I.dPbcRtrans.ptr : nullptr;
        const double* kx = nrtrans > 0 ? I.dPbcKexp.ptr : nullptr;
        // M1/M2: the k-space strain derivative and gradient by structure factors (k_mp_sf, k_mp_kvir, k_mp_kgrad), the pair
        // kernel then runs only the real-space sum; CURCUMA_PBC_GPU_HOST=mppair keeps the k sums in the pair kernel.
        // INACTIVE (2026-11-23): the k-sum branch of the pair kernel is the superseded comparison path, switch
        // CURCUMA_PBC_GPU_HOST=mppair (TODO.md "Loeschkandidaten").
        static const bool k_pair = pbcHostTokenSet("mppair");
        k_sf = !k_pair && nrtrans > 0;
        vir_sf = want_virial && k_sf;
        if (k_sf) {
            I.dPbcMpSf.ensure(18 * nrtrans);
            I.dPbcMpKv.ensure(9);
            k_mp_sf<<<nrtrans, 256, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcQ.ptr, I.dPbcDp.ptr, I.dPbcQp.ptr, nrtrans,
                                                 rt, I.dPbcMpSf.ptr);
            if (want_virial)
                k_mp_kvir<<<1, 256, 0, stream>>>(nrtrans, rt, kx, I.dPbcMpSf.ptr, alpha, sd_f, sq_f, I.dPbcMpKv.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
            if (want_virial)
                k_mp_grad_pbc<true, false, false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcMrad.ptr, I.dPbcQ.ptr,
                    I.dPbcDp.ptr, I.dPbcQp.ptr, cell_L[0], cell_L[1], cell_L[2], ndtrans, I.dPbcDtrans.ptr, nrtrans, rt, kx,
                    alpha, fac, sd_f, sq_f, dmp3, dmp5, gfix, efix, vfix);
            else
                k_mp_grad_pbc<false, false, false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcMrad.ptr, I.dPbcQ.ptr,
                    I.dPbcDp.ptr, I.dPbcQp.ptr, cell_L[0], cell_L[1], cell_L[2], ndtrans, I.dPbcDtrans.ptr, nrtrans, rt, kx,
                    alpha, fac, sd_f, sq_f, dmp3, dmp5, gfix, efix, vfix);
        } else if (want_virial)
            k_mp_grad_pbc<true><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcMrad.ptr, I.dPbcQ.ptr, I.dPbcDp.ptr,
                I.dPbcQp.ptr, cell_L[0], cell_L[1], cell_L[2], ndtrans, I.dPbcDtrans.ptr, nrtrans, rt, kx, alpha, fac,
                sd_f, sq_f, dmp3, dmp5, gfix, efix, vfix);
        else
            k_mp_grad_pbc<false><<<grd, blk, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcMrad.ptr, I.dPbcQ.ptr, I.dPbcDp.ptr,
                I.dPbcQp.ptr, cell_L[0], cell_L[1], cell_L[2], ndtrans, I.dPbcDtrans.ptr, nrtrans, rt, kx, alpha, fac,
                sd_f, sq_f, dmp3, dmp5, gfix, efix, vfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        const int nfix = 4 * nat + 9;
        k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, gfix);
        if (cudaGetLastError() != cudaSuccess) return false;
        if (k_sf) {   // M2: + the k-space gradient (after the fixed-point conversion of the real-space part)
            k_mp_kgrad<<<nat, 256, 0, stream>>>(nat, I.dPbcXyz.ptr, I.dPbcQ.ptr, I.dPbcDp.ptr, I.dPbcQp.ptr, nrtrans, rt, kx,
                                                I.dPbcMpSf.ptr, sd_f, sq_f, gfix);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        I.dPbcGfix.download(grad_out, 3 * nat, stream);
        if (cudaMemcpyAsync(dEdr_out, efix, sizeof(double) * nat, cudaMemcpyDeviceToHost, stream) != cudaSuccess) return false;
        if (want_virial && cudaMemcpyAsync(vir9_out, vfix, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            return false;
        if (vir_sf) {   // M1: the k-space part, downloaded after the stream sync below
            if (cudaMemcpyAsync(kv9, I.dPbcMpKv.ptr, sizeof(double) * 9, cudaMemcpyDeviceToHost, stream) != cudaSuccess)
                return false;
        }
    } catch (...) {
        return false;
    }
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    I.profMark("grad PBC: multipoles");
    int fix_bad = 0;   // a non-finite or out-of-range contribution: fail (the host blocks run), reset the flag
    if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
    if (fix_bad) {
        const int zero = 0;
        cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
        return false;
    }
    if (vir_sf) {   // M1: k-space part plus the constant dipole term (fac/6) |sum m|^2 / 2 on the diagonal
        double M[3] = { 0.0, 0.0, 0.0 };
        for (int i = 0; i < nat; ++i)
            for (int k = 0; k < 3; ++k) M[k] += dp_at[3 * i + k];
        const double cdd = 0.5 * (fac / 6.0) * (M[0] * M[0] + M[1] * M[1] + M[2] * M[2]);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) vir9_out[3 * a + b] += kv9[3 * a + b] + (a == b ? cdd : 0.0);
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G4b): periodic in-SCF D4 dE/dq (kernels k_d4_pbc_dmat, k_d4_dedq_pbc).
bool XtbGpuContext::beginDispersionImages(int nat, const double* cell_L, int ntrans, const double* trans, double cut2)
{
    Impl& I = *m_impl;
    I.d4_pbc_ready = false;
    if (!ok() || nat <= 0 || nat != I.d4_nat || ntrans <= 0 || !cell_L || !trans) return false;
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (nn > static_cast<size_t>(INT_MAX)) return false;
    cudaStream_t stream = I.stream;
    try {
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcTrans.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcD4D.ensure(static_cast<int>(nn));
    } catch (...) {
        return false;
    }
    const dim3 blk(16, 16);
    const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
    k_d4_pbc_dmat<<<grd, blk, 0, stream>>>(nat, I.dD4Xyz.ptr, I.dD4Sqrt.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans,
                                           I.dPbcTrans.ptr, I.d4_s6, I.d4_s8, I.d4_a1, I.d4_a2, cut2, I.dPbcD4D.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    I.d4_pbc_ready = true;
    return true;
}

bool XtbGpuContext::dispersionDedqPeriodic(int nat, const double* W, const double* dWq, double* dEdq_out)
{
    Impl& I = *m_impl;
    if (!ok() || !I.d4_pbc_ready || nat <= 0 || nat != I.d4_nat || !W || !dWq || !dEdq_out || I.dD4C6Flat.empty())
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.dD4W.upload(W, nat * Impl::D4_MAX_REF, stream);
        I.dD4dWq.upload(dWq, nat * Impl::D4_MAX_REF, stream);
    } catch (...) {
        return false;
    }
    const int b = 128;
    static const bool dedq_thread = pbcHostTokenSet("dedq1");
    if (dedq_thread)
        k_d4_dedq_pbc<<<(nat + b - 1) / b, b, 0, stream>>>(nat, 118, Impl::D4_MAX_REF, I.dD4Z.ptr, I.dD4Nref.ptr,
                                                          I.dD4C6Flat.ptr, I.dD4W.ptr, I.dD4dWq.ptr, I.dPbcD4D.ptr,
                                                          I.dD4Dedq.ptr);
    else   // D1: one block per atom
        k_d4_dedq_pbc_b<<<nat, 128, 0, stream>>>(nat, 118, Impl::D4_MAX_REF, I.dD4Z.ptr, I.dD4Nref.ptr, I.dD4C6Flat.ptr,
                                                 I.dD4W.ptr, I.dD4dWq.ptr, I.dPbcD4D.ptr, I.dD4Dedq.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.dD4Dedq.download(dEdq_out, nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB G4a): periodic D4 ATM (kernels k_atm_pbc_nb, k_d4_atm_pbc_w).
bool XtbGpuContext::dispersionATMPeriodic(int nat, const double* xyz_bohr, const double* r4r2, const double* c6,
                                          const double* dc6dcn, const double* cell_L, int ntrans,
                                          const double* trans, double cutoff2, double s9, double a1, double a2,
                                          double alp, bool want_virial, double* e_atom_out, double* grad_out,
                                          double* dEdcn_out, double* vir6_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !xyz_bohr || !r4r2 || !c6 || !dc6dcn || !cell_L || !trans
        || !e_atom_out || !grad_out || !dEdcn_out || (want_virial && !vir6_out))
        return false;
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (nn > static_cast<size_t>(INT_MAX) || static_cast<long long>(nat) * ntrans > INT_MAX || nat > INT_MAX / (32 * NB_SLICES)) return false;
    cudaStream_t stream = I.stream;
    const int b = 128;                                   // 4 atoms (warps) per block
    const unsigned grid = static_cast<unsigned>((32LL * nat + b - 1) / b);
    const unsigned lists = static_cast<unsigned>((32LL * NB_SLICES * nat + b - 1) / b);
    std::vector<int> cnt(nat * NB_SLICES), slice(nat * NB_SLICES), ptr(nat + 1, 0);
    try {
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cutoff2); I.dPbcTrans.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcR4r2.upload(r4r2, nat, stream);
        I.dPbcNbCnt.ensure(nat * NB_SLICES);
        k_atm_pbc_nb<false><<<lists, b, 0, stream>>>(nat, I.dPbcXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans,
                                                    I.dPbcTrans.ptr, cutoff2, nullptr, nullptr, nullptr, a1, a2,
                                                    I.dPbcNbCnt.ptr, nullptr, nullptr, nullptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.profMark("ATM PBC: upload + neighbour count");
        I.dPbcNbCnt.download(cnt.data(), nat * NB_SLICES, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        long long total = 0;
        for (int a = 0; a < nat; ++a) {
            ptr[a] = static_cast<int>(total);
            for (int s = a * NB_SLICES; s < (a + 1) * NB_SLICES; ++s) { slice[s] = static_cast<int>(total); total += cnt[s]; }
            if (total > INT_MAX / kAtmNbStride) return false;
        }
        ptr[nat] = static_cast<int>(total);
        const int ntot = std::max(1, static_cast<int>(total));
        I.dPbcNbPtr.upload(ptr.data(), nat + 1, stream);
        I.dPbcNbSlice.upload(slice.data(), nat * NB_SLICES, stream);
        I.dPbcNbIdx.ensure(ntot);
        I.dPbcNbV.ensure(kAtmNbStride * ntot);
        I.dD4AtmC6.upload(c6, static_cast<int>(nn), stream);
        I.dD4AtmDc6.upload(dc6dcn, static_cast<int>(nn), stream);
        k_atm_pbc_nb<true><<<lists, b, 0, stream>>>(nat, I.dPbcXyz.ptr, cell_L[0], cell_L[1], cell_L[2], ntrans,
                                                   I.dPbcTrans.ptr, cutoff2, I.dPbcR4r2.ptr, I.dD4AtmC6.ptr,
                                                   I.dD4AtmDc6.ptr, a1, a2, nullptr, I.dPbcNbSlice.ptr,
                                                   I.dPbcNbIdx.ptr, I.dPbcNbV.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        I.profMark("ATM PBC: C6 upload + neighbour fill");
        // A1: per-class kernel (default) needs the dC6/dCN ratios before C6 becomes sqrt|C6|;
        // CURCUMA_PBC_GPU_HOST=triview keeps the per-member kernel k_d4_atm_pbc_w.
        static const bool triview = pbcHostTokenSet("triview");
        static const bool atm64 = std::getenv("CURCUMA_GPU_ATM_FP64") != nullptr;   // the FP64 kernels, for comparison
        const bool fp32 = I.pair_kernels && !atm64 && !triview && alp == 16.0 && I.atmFP32Periodic(nat, static_cast<int>(total), s9, a1, a2, cutoff2, want_virial);
        if (fp32) {
            I.profMark("ATM PBC: FP32 triples");
        } else {
        if (!triview) {
            I.dPbcAtmRatio.ensure(static_cast<int>(nn));
            I.dPbcAtmRatioT.ensure(static_cast<int>(nn));
            k_atm_ratio<<<static_cast<unsigned>((nn + 255) / 256), 256, 0, stream>>>(nat, I.dD4AtmC6.ptr, I.dD4AtmDc6.ptr,
                                                                                    I.dPbcAtmRatio.ptr, I.dPbcAtmRatioT.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        k_atm_sqrt_abs<<<static_cast<unsigned>((nn + 255) / 256), 256, 0, stream>>>(nn, I.dD4AtmC6.ptr);
        std::vector<double> sr(nat);
        for (int a = 0; a < nat; ++a) sr[a] = std::sqrt(r4r2[a]);
        I.dPbcSr4r2.upload(sr.data(), nat, stream);
        I.dPbcEat.ensure(nat);
        I.dPbcGrad.ensure(3 * nat);
        I.dPbcDcn.ensure(nat);
        I.dPbcVir.ensure(6 * nat);
        I.profMark("ATM PBC: ratios, sqrt C6, uploads");
        if (triview) {
            k_d4_atm_pbc_w<<<grid, b, 0, stream>>>(nat, I.dPbcSr4r2.ptr, I.dD4AtmC6.ptr, I.dPbcNbPtr.ptr,
                                                   I.dPbcNbIdx.ptr, I.dPbcNbV.ptr, s9, a1 * std::sqrt(3.0), a2, alp,
                                                   cutoff2, want_virial ? 1 : 0, I.dPbcEat.ptr, I.dPbcGrad.ptr,
                                                   I.dPbcDcn.ptr, I.dPbcVir.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
        } else {
            I.dPbcGrad.zero(3 * nat, stream);   // fixed-point accumulators
            I.dPbcDcn.zero(nat, stream);
            k_d4_atm_pbc_u<<<grid, b, 0, stream>>>(nat, I.dPbcSr4r2.ptr, I.dD4AtmC6.ptr, I.dPbcAtmRatio.ptr,
                                                   I.dPbcAtmRatioT.ptr, I.dPbcNbPtr.ptr, I.dPbcNbIdx.ptr, I.dPbcNbV.ptr,
                                                   s9, a1 * std::sqrt(3.0), a2, alp, cutoff2, want_virial ? 1 : 0,
                                                   I.dPbcEat.ptr, I.dPbcGrad.ptr, I.dPbcDcn.ptr, I.dPbcVir.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
            k_grad_fix_to_double<<<(3 * nat + 255) / 256, 256, 0, stream>>>(3 * nat, I.dPbcGrad.ptr);
            k_grad_fix_to_double<<<(nat + 255) / 256, 256, 0, stream>>>(nat, I.dPbcDcn.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        I.profMark(triview ? "ATM PBC: triple kernel (per member)" : "ATM PBC: triple kernel (per class)");
        }
        I.dPbcEat.download(e_atom_out, nat, stream);
        I.dPbcGrad.download(grad_out, 3 * nat, stream);
        I.dPbcDcn.download(dEdcn_out, nat, stream);
        if (want_virial) I.dPbcVir.download(vir6_out, 6 * nat, stream);
    } catch (...) {
        return false;
    }
    bool okk = cudaStreamSynchronize(stream) == cudaSuccess;
    I.dD4AtmC6.free();
    I.dD4AtmDc6.free();
    I.dPbcAtmRatio.free();
    I.dPbcAtmRatioT.free();
    if (okk) {   // A1: a non-finite or out-of-range fixed-point contribution fails the call (host loop), flag reset
        int fix_bad = 0;
        if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
        if (fix_bad) {
            const int zero = 0;
            cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
            return false;
        }
    }
    return okk;
}


/* ====================================================================== *
 *  Whole post-SCF D4 of GFN2 on the device (Claude Generated, Oct 2026).
 *  Replaces the host steps around dispersionGradient / dispersionATM:
 *   - W, dWq, dWc from the converged charges (k_d4_build_refw with dWc) instead of buildRefWFlat,
 *   - the q = 0 reference weights and the nat x nat C6 / dC6/dCN matrices of the ATM term
 *     (k_d4_atm_c6mat) instead of buildAtmC6Flat and a 2 nat^2 upload,
 *   - the ATM neighbour list (count / scan / fill) instead of the threaded host O(N^2) scan,
 *   - the dE/dCN fold with the EN-weighted covalent CN (k_d4_cn_fold) instead of
 *     addD4CovalentCNGradient.
 *  Same formulas as D4ParameterGenerator::buildAtomRefW / contractC6Gfn2 / buildAtmC6Flat and
 *  curcuma::dispersion::addD4CovalentCNGradient; only the order of summation can differ.
 * ====================================================================== */

// C6 and dC6/dCN of the q = 0 reference weights (ATM): c6[a*nat+b] = c6[b*nat+a],
// dc6[a*nat+b] = dC6(a,b)/dCN_a, dc6[b*nat+a] = dC6(a,b)/dCN_b  (host buildAtmC6Flat).
__global__ void k_d4_atm_c6mat(int nat, const int* __restrict__ Z, const int* __restrict__ nref,
                               const double* __restrict__ W0, const double* __restrict__ dWc0,
                               const double* __restrict__ c6flat,
                               double* __restrict__ c6m, double* __restrict__ dc6m)
{
    const long long t = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (t >= static_cast<long long>(nat) * nat) return;
    const int a = static_cast<int>(t / nat), b = static_cast<int>(t % nat);
    if (b > a) return;
    constexpr int MR = 7, ME = 118;
    const int ea = Z[a] - 1, eb = Z[b] - 1;
    double c6 = 0.0, di = 0.0, dj = 0.0;
    if (ea >= 0 && ea < ME && eb >= 0 && eb < ME) {
        const int nra = min(nref[a], MR), nrb = min(nref[b], MR);
        const size_t base = static_cast<size_t>(ea) * ME * MR * MR + static_cast<size_t>(eb) * MR * MR;
        const double* Wa = W0 + static_cast<size_t>(a) * MR;
        const double* Wb = W0 + static_cast<size_t>(b) * MR;
        const double* dWa = dWc0 + static_cast<size_t>(a) * MR;
        const double* dWb = dWc0 + static_cast<size_t>(b) * MR;
        for (int ra = 0; ra < nra; ++ra)
            for (int rb = 0; rb < nrb; ++rb) {
                const double c6ref = c6flat[base + static_cast<size_t>(ra) * MR + rb];
                c6 += Wa[ra] * Wb[rb] * c6ref;
                di += dWa[ra] * Wb[rb] * c6ref;
                dj += Wa[ra] * dWb[rb] * c6ref;
            }
    }
    const size_t nat_s = static_cast<size_t>(nat);
    c6m[a * nat_s + b] = c6;  c6m[b * nat_s + a] = c6;
    dc6m[a * nat_s + b] = di; dc6m[b * nat_s + a] = dj;
}

// Neighbour list of the ATM term: atoms x != a with |r_x - r_a|^2 <= cut2, ascending (one thread per row).
__global__ void k_d4_nb_count(int nat, const double* __restrict__ xyz, double cut2, int* __restrict__ cnt)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    int c = 0;
    for (int x = 0; x < nat; ++x) {
        if (x == a) continue;
        const double dx = xyz[3*x] - xyz[3*a], dy = xyz[3*x+1] - xyz[3*a+1], dz = xyz[3*x+2] - xyz[3*a+2];
        if (dx*dx + dy*dy + dz*dz <= cut2) ++c;
    }
    cnt[a] = c;
}

__global__ void k_d4_nb_fill(int nat, const double* __restrict__ xyz, double cut2,
                             const int* __restrict__ off, int* __restrict__ nb)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    int p = off[a];
    for (int x = 0; x < nat; ++x) {
        if (x == a) continue;
        const double dx = xyz[3*x] - xyz[3*a], dy = xyz[3*x+1] - xyz[3*a+1], dz = xyz[3*x+2] - xyz[3*a+2];
        if (dx*dx + dy*dy + dz*dz <= cut2) nb[p++] = x;
    }
}

__global__ void k_d4_add2(int n, const double* __restrict__ a, const double* __restrict__ b, double* __restrict__ out)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) out[i] = a[i] + b[i];
}

// grad += sum_pairs (dEdcn_i + dEdcn_j) dcountf/r (R_i - R_j) with the EN-weighted erf CN of dftd4
// (curcuma::dispersion::addD4CovalentCNGradient), gathered per atom (no atomics).
__global__ void k_d4_cn_fold(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                             const double* __restrict__ dEdcn, const double* __restrict__ rad,
                             const double* __restrict__ en, double kn, double k4, double k5, double k6,
                             double cutoff, double* __restrict__ grad)
{
    const int i = GATHER_ATOM;
    if (i >= nat) return;
    const int zi = Z[i];
    if (zi < 1 || zi > 118) return;
    const double hlfosqrtpi = 1.0 / 1.7724538509055159;
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (int j = GATHER_FIRST; j < nat; j += GATHER_LANES) {
        if (j == i) continue;
        const int zj = Z[j];
        if (zj < 1 || zj > 118) continue;
        const double rx = xyz[3*i] - xyz[3*j], ry = xyz[3*i+1] - xyz[3*j+1], rz = xyz[3*i+2] - xyz[3*j+2];
        const double r = sqrt(rx*rx + ry*ry + rz*rz);
        if (r > cutoff || r < 1e-12) continue;
        const double rcovij = rad[zi] + rad[zj];
        const double rr = r / rcovij;
        const double t = fabs(en[zi] - en[zj]) + k5;
        const double den = k4 * exp(-(t * t) / k6);
        const double u = kn * (rr - 1.0);
        const double dcountf = den * (-kn * hlfosqrtpi * exp(-(u * u))) / rcovij;
        const double factor = (dEdcn[i] + dEdcn[j]) * dcountf / r;
        gx += factor * rx; gy += factor * ry; gz += factor * rz;
    }
    GATHER_SUM(gx);
    GATHER_SUM(gy);
    GATHER_SUM(gz);
    GATHER_LAST;
    grad[3*i] += gx; grad[3*i+1] += gy; grad[3*i+2] += gz;
}

// EN-weighted covalent coordination number of dftd4 (curcuma::dispersion::computeD4CovalentCN) on the device:
// every atom gathers over all partners within the cutoff (the host adds each pair to both members).
__global__ void k_d4_cn(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                        const double* __restrict__ rad, const double* __restrict__ en, double kn, double k4,
                        double k5, double k6, double cutoff, double* __restrict__ cn)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const int zi = Z[i];
    double c = 0.0;
    if (zi >= 1 && zi <= 118) {
        for (int j = 0; j < nat; ++j) {
            if (j == i) continue;
            const int zj = Z[j];
            if (zj < 1 || zj > 118) continue;
            const double dx = xyz[3*i] - xyz[3*j], dy = xyz[3*i+1] - xyz[3*j+1], dz = xyz[3*i+2] - xyz[3*j+2];
            const double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (r > cutoff) continue;
            const double rr = r / (rad[zi] + rad[zj]);
            const double t = fabs(en[zi] - en[zj]) + k5;
            const double den = k4 * exp(-(t * t) / k6);
            c += den * (0.5 * (1.0 + erf(-kn * (rr - 1.0))));
        }
    }
    cn[i] = c;
}

bool XtbGpuContext::d4CovalentCnDevice(int nat, const int* Z, const double* xyz_bohr, const double* rad,
                                       const double* en, double kn, double k4, double k5, double k6,
                                       double cutoff, double* cn_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || !Z || !xyz_bohr || !rad || !en || !cn_out) return false;
    cudaStream_t stream = I.stream;
    try {
        I.dD4CnZ.ensure(nat); I.dD4CnXyz.ensure(3 * nat); I.dD4CnOut.ensure(nat);
        I.dD4Rad.ensure(119); I.dD4En.ensure(119);
    } catch (...) { return false; }
    I.dD4CnZ.upload(Z, nat, stream);
    I.dD4CnXyz.upload(xyz_bohr, 3 * nat, stream);
    I.dD4Rad.upload(rad, 119, stream);
    I.dD4En.upload(en, 119, stream);
    k_d4_cn<<<(nat + 127) / 128, 128, 0, stream>>>(nat, I.dD4CnZ.ptr, I.dD4CnXyz.ptr, I.dD4Rad.ptr, I.dD4En.ptr,
                                                   kn, k4, k5, k6, cutoff, I.dD4CnOut.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.dD4CnOut.download(cn_out, nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

/* ---------------------------------------------------------------------------------------------- *
 *  D4 three-body term in FP32 (Claude Generated, Dec 2026). Same sum       as k_d4_atm_nl_w: every  *
 *  atom a gathers over the pairs {x, y} of its neighbour list with r_xy in the cutoff. Differences:   *
 *  - the triple term is FP32, the sums over y FP32, all sums over x FP64 (Arc Pro B70: FP64 is 16     *
 *    times slower); against the FP64 kernel <= 4.5e-10 Eh/A and 2e-8 Eh in total (2910 atoms);        *
 *  - v = r_x - r_a (formed in FP64), sqrt(C6_ax) and dln(C6_ax)/dCN_a are stored per list entry, and   *
 *    r0_xy = a1 s_x s_y + a2 with s = sqrt(sqrt(3) r4r2), C9 = -s9 sqrt(C6_ax) sqrt(C6_ay) sqrt(C6_xy); *
 *  - ATM_SPLIT sub-groups per atom, otherwise small systems do not fill the card.                     *
 *  - with a cell the list holds the images (k_atm_pbc_nb, entries by k_atm32_entries_pbc); VIR: six      *
 *    components of the virial per atom as well.                                                     *
 *  Only for alpha = 16, the D4 value.                                                               *
 * ---------------------------------------------------------------------------------------------- */
constexpr int ATM_SPLIT = 8;

__global__ void k_atm32_sqrt_c6(size_t total, const double* __restrict__ c6, float* __restrict__ out)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e < total) out[e] = static_cast<float>(sqrt(fabs(c6[e])));
}

__global__ void k_atm32_entries(int nat, const double* __restrict__ xyz, const double* __restrict__ r4r2,
                                const double* __restrict__ c6, const double* __restrict__ dc6dcn,
                                const int* __restrict__ nbptr, const int* __restrict__ nb,
                                float* __restrict__ ev, float* __restrict__ ec)
{
    const int a = blockIdx.x;
    if (a >= nat) return;
    for (int i = nbptr[a] + threadIdx.x; i < nbptr[a + 1]; i += blockDim.x) {
        const int x = nb[i];
        const size_t ax = a * static_cast<size_t>(nat) + x, e = i;
        for (int k = 0; k < 3; ++k) ev[4 * e + k] = static_cast<float>(xyz[3 * x + k] - xyz[3 * a + k]);
        ev[4 * e + 3] = static_cast<float>(sqrt(1.7320508075688772 * r4r2[x]));
        ec[2 * e] = static_cast<float>(sqrt(fabs(c6[ax])));
        ec[2 * e + 1] = c6[ax] != 0.0 ? static_cast<float>(dc6dcn[ax] / c6[ax]) : 0.0f;
    }
}

// the same entries from the image list of k_atm_pbc_nb (layout there)
__global__ void k_atm32_entries_pbc(size_t total, const double* __restrict__ r4r2, const int* __restrict__ nb, const double* __restrict__ nb_v,
                                    float* __restrict__ ev, float* __restrict__ ec)
{
    const size_t e = blockIdx.x * static_cast<size_t>(blockDim.x) + threadIdx.x;
    if (e >= total) return;
    const double* v = nb_v + kAtmNbStride * e;
    for (int k = 0; k < 3; ++k) ev[4 * e + k] = static_cast<float>(v[k]);
    ev[4 * e + 3] = static_cast<float>(sqrt(1.7320508075688772 * r4r2[nb[e]]));
    ec[2 * e] = static_cast<float>(v[7]);
    ec[2 * e + 1] = static_cast<float>(v[8]);
}

template <bool VIR>
__global__ void k_atm32_triples(int nat, const double* __restrict__ r4r2, const int* __restrict__ nbptr,
                                const int* __restrict__ nb, const float* __restrict__ ev, const float* __restrict__ ec,
                                const float* __restrict__ sc6, float s9, float a1, float a2, float cut2,
                                double* __restrict__ part)
{
    const long long w = (static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x) >> 5;
    const int a = static_cast<int>(w / ATM_SPLIT), lane = threadIdx.x & 31;
    if (a >= nat) return;   // uniform per sub-group
    const int i0 = nbptr[a], i1 = nbptr[a + 1];
    const float sa = static_cast<float>(sqrt(1.7320508075688772 * r4r2[a]));
    const float eps = 1.0e-12f;
    double eacc = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, cnacc = 0.0;
    double vir[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    for (int ix = i0 + static_cast<int>(w % ATM_SPLIT) * 32 + lane; ix < i1; ix += 32 * ATM_SPLIT) {
        const size_t ex = ix;
        const float xx = ev[4 * ex], xy = ev[4 * ex + 1], xz = ev[4 * ex + 2], sx = ev[4 * ex + 3];
        const float c6ax = ec[2 * ex], lx = ec[2 * ex + 1];
        const float r2ax = xx * xx + xy * xy + xz * xz;
        if (r2ax < eps) continue;
        const float* sc6x = sc6 + nb[ix] * static_cast<size_t>(nat);
        const float r0ax = a1 * sa * sx + a2, i2ax = 1.0f / r2ax;
        float e = 0.0f, fxx = 0.0f, fx = 0.0f, fy = 0.0f, fz = 0.0f, cn = 0.0f;
        float t[6] = { 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f };
        for (int iy = i0; iy < ix; ++iy) {
            const size_t ey = iy;
            const float yx = ev[4 * ey], yy = ev[4 * ey + 1], yz = ev[4 * ey + 2], sy = ev[4 * ey + 3];
            const float dx = yx - xx, dy = yy - xy, dz = yz - xz;
            const float r2xy = dx * dx + dy * dy + dz * dz;
            if (r2xy > cut2 || r2xy < eps) continue;
            const float r2ay = yx * yx + yy * yy + yz * yz;
            if (r2ay < eps) continue;
            const float c9 = -s9 * c6ax * ec[2 * ey] * sc6x[nb[iy]];
            const float r0 = r0ax * (a1 * sa * sy + a2) * (a1 * sx * sy + a2);
            const float ir2 = i2ax / (r2ay * r2xy), ir1 = sqrtf(ir2), ir3 = ir2 * ir1, ir5 = ir3 * ir2;
            const float q = r0 * ir1, q2 = q * q;
            const float pw = q2 * q2 * q * cbrtf(q);
            const float fdmp = 1.0f / (1.0f + 6.0f * pw);
            const float ang = 0.375f * (r2ax + r2xy - r2ay) * (r2ax - r2xy + r2ay) * (-r2ax + r2xy + r2ay) * ir5 + ir3;
            const float dE = ang * fdmp * c9;
            const float dfd = ang * (-32.0f * pw * fdmp * fdmp);
            const float m = r2xy - r2ay, n = r2xy - r2ax;
            const float dang_ax = -0.375f * ir5 * (r2ax * r2ax * r2ax + r2ax * r2ax * (r2xy + r2ay)
                + r2ax * (3.0f * r2xy * r2xy + 2.0f * r2xy * r2ay + 3.0f * r2ay * r2ay) - 5.0f * m * m * (r2xy + r2ay));
            const float dang_ay = -0.375f * ir5 * (r2ay * r2ay * r2ay + r2ay * r2ay * (r2xy + r2ax)
                + r2ay * (3.0f * r2xy * r2xy + 2.0f * r2xy * r2ax + 3.0f * r2ax * r2ax) - 5.0f * n * n * (r2xy + r2ax));
            e -= dE;
            fxx += c9 * (-dang_ax * fdmp + dfd);
            const float gy_ = c9 * (-dang_ay * fdmp + dfd) / r2ay;
            fx += gy_ * yx; fy += gy_ * yy; fz += gy_ * yz;
            cn -= 0.5f * dE * (lx + ec[2 * ey + 1]);
            if constexpr (VIR) {
                const float o = r2ay - r2ax;
                const float dang_xy = -0.375f * ir5 * (r2xy * r2xy * r2xy + r2xy * r2xy * (r2ay + r2ax)
                    + r2xy * (3.0f * r2ay * r2ay + 2.0f * r2ay * r2ax + 3.0f * r2ax * r2ax) - 5.0f * o * o * (r2ay + r2ax));
                const float gd = c9 * (-dang_xy * fdmp + dfd) / r2xy;
                t[0] += gy_ * yx * yx + gd * dx * dx; t[1] += gy_ * yx * yy + gd * dx * dy; t[2] += gy_ * yx * yz + gd * dx * dz;
                t[3] += gy_ * yy * yy + gd * dy * dy; t[4] += gy_ * yy * yz + gd * dy * dz; t[5] += gy_ * yz * yz + gd * dz * dz;
            }
        }
        fxx *= i2ax;
        if constexpr (VIR) {
            t[0] += fxx * xx * xx; t[1] += fxx * xx * xy; t[2] += fxx * xx * xz; t[3] += fxx * xy * xy; t[4] += fxx * xy * xz; t[5] += fxx * xz * xz;
            for (int k = 0; k < 6; ++k) vir[k] -= t[k];
        }
        eacc += e; cnacc += cn;
        gx -= static_cast<double>(fxx) * xx + fx;
        gy -= static_cast<double>(fxx) * xy + fy;
        gz -= static_cast<double>(fxx) * xz + fz;
    }
    eacc = d_warp_sum(eacc);
    gx = d_warp_sum(gx); gy = d_warp_sum(gy); gz = d_warp_sum(gz);
    cnacc = d_warp_sum(cnacc);
    if constexpr (VIR) for (int k = 0; k < 6; ++k) vir[k] = d_warp_sum(vir[k]);
    if (lane != 0) return;
    double* p = part + 5 * static_cast<size_t>(w);
    p[0] = eacc; p[1] = gx; p[2] = gy; p[3] = gz; p[4] = cnacc;
    if constexpr (VIR) {
        double* q = part + 5 * static_cast<size_t>(ATM_SPLIT) * nat + 6 * static_cast<size_t>(w);
        for (int k = 0; k < 6; ++k) q[k] = vir[k];
    }
}

__global__ void k_atm32_collect_virial(int nat, const double* __restrict__ part, double* __restrict__ vir6)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    const double* q = part + 5 * static_cast<size_t>(ATM_SPLIT) * nat + 6 * static_cast<size_t>(a) * ATM_SPLIT;
    for (int k = 0; k < 6; ++k) {
        double s = 0.0;
        for (int j = 0; j < ATM_SPLIT; ++j) s += q[6 * j + k];
        vir6[6 * a + k] = s;
    }
}

__global__ void k_atm32_collect(int nat, const double* __restrict__ part, double* __restrict__ e_atom,
                                double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    double s[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (int k = 0; k < ATM_SPLIT; ++k)
        for (int c = 0; c < 5; ++c) s[c] += part[5 * (static_cast<size_t>(a) * ATM_SPLIT + k) + c];
    e_atom[a] = s[0];
    for (int c = 0; c < 3; ++c) grad[3 * a + c] = s[1 + c];
    dEdcn[a] = s[4];
}

bool XtbGpuContext::Impl::atmFP32(int nat, int total, double s9, double a1, double a2, double cut2)
{
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (static_cast<size_t>(total) * 4 > static_cast<size_t>(INT_MAX) || nn > static_cast<size_t>(INT_MAX)) return false;
    try {
        dAtmV.ensure(4 * std::max(1, total)); dAtmC.ensure(2 * std::max(1, total));
        dAtmSc6.ensure(static_cast<int>(nn)); dAtmPart.ensure(5 * ATM_SPLIT * nat);
    } catch (...) { return false; }
    const int b = 256, bw = 128;
    k_atm32_sqrt_c6<<<static_cast<int>((nn + b - 1) / b), b, 0, stream>>>(nn, dD4AtmC6.ptr, dAtmSc6.ptr);
    k_atm32_entries<<<nat, 64, 0, stream>>>(nat, dD4Xyz.ptr, dD4Sqrt.ptr, dD4AtmC6.ptr, dD4AtmDc6.ptr, dD4NbPtr.ptr, dD4Nb.ptr,
                                            dAtmV.ptr, dAtmC.ptr);
    const long long threads = 32LL * ATM_SPLIT * nat;
    k_atm32_triples<false><<<static_cast<unsigned>((threads + bw - 1) / bw), bw, 0, stream>>>(
        nat, dD4Sqrt.ptr, dD4NbPtr.ptr, dD4Nb.ptr, dAtmV.ptr, dAtmC.ptr, dAtmSc6.ptr, static_cast<float>(s9),
        static_cast<float>(a1), static_cast<float>(a2), static_cast<float>(cut2), dAtmPart.ptr);
    k_atm32_collect<<<(nat + bw - 1) / bw, bw, 0, stream>>>(nat, dAtmPart.ptr, dAtmEat.ptr, dAtmGrad.ptr, dAtmDcn.ptr);
    return cudaGetLastError() == cudaSuccess;
}

/// The three-body term with a cell from the image list dPbcNb*: results to dPbcEat, dPbcGrad, dPbcDcn, dPbcVir. Claude Generated (Dec 2026).
bool XtbGpuContext::Impl::atmFP32Periodic(int nat, int total, double s9, double a1, double a2, double cut2, bool virial)
{
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (static_cast<size_t>(total) * 4 > static_cast<size_t>(INT_MAX) || nn > static_cast<size_t>(INT_MAX)) return false;
    try {
        dAtmV.ensure(4 * std::max(1, total)); dAtmC.ensure(2 * std::max(1, total));
        dAtmSc6.ensure(static_cast<int>(nn)); dAtmPart.ensure(11 * ATM_SPLIT * nat);
        dPbcEat.ensure(nat); dPbcGrad.ensure(3 * nat); dPbcDcn.ensure(nat); dPbcVir.ensure(6 * nat);
    } catch (...) { return false; }
    const int b = 256, bw = 128;
    k_atm32_sqrt_c6<<<static_cast<int>((nn + b - 1) / b), b, 0, stream>>>(nn, dD4AtmC6.ptr, dAtmSc6.ptr);
    k_atm32_entries_pbc<<<(total + b - 1) / b, b, 0, stream>>>(static_cast<size_t>(total), dPbcR4r2.ptr, dPbcNbIdx.ptr, dPbcNbV.ptr, dAtmV.ptr, dAtmC.ptr);
    const unsigned groups = static_cast<unsigned>((32LL * ATM_SPLIT * nat + bw - 1) / bw);
    const float c = static_cast<float>(cut2);
    if (virial)
        k_atm32_triples<true><<<groups, bw, 0, stream>>>(nat, dPbcR4r2.ptr, dPbcNbPtr.ptr, dPbcNbIdx.ptr, dAtmV.ptr, dAtmC.ptr, dAtmSc6.ptr,
            static_cast<float>(s9), static_cast<float>(a1), static_cast<float>(a2), c, dAtmPart.ptr);
    else
        k_atm32_triples<false><<<groups, bw, 0, stream>>>(nat, dPbcR4r2.ptr, dPbcNbPtr.ptr, dPbcNbIdx.ptr, dAtmV.ptr, dAtmC.ptr, dAtmSc6.ptr,
            static_cast<float>(s9), static_cast<float>(a1), static_cast<float>(a2), c, dAtmPart.ptr);
    k_atm32_collect<<<(nat + bw - 1) / bw, bw, 0, stream>>>(nat, dAtmPart.ptr, dPbcEat.ptr, dPbcGrad.ptr, dPbcDcn.ptr);
    if (virial) k_atm32_collect_virial<<<(nat + bw - 1) / bw, bw, 0, stream>>>(nat, dAtmPart.ptr, dPbcVir.ptr);
    return cudaGetLastError() == cudaSuccess;
}

bool XtbGpuContext::d4PostScfDevice(int nat, const double* q_at, bool with_atm, double s9, double a1, double a2,
                                    double alp, double atm_cutoff, double cn_cutoff,
                                    const double* rad, const double* en, double kn, double k4, double k5,
                                    double k6, double* energy_out, double* grad_out, double* dEdq_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || nat != I.d4_nat || !q_at || !rad || !en || !energy_out || !grad_out || !dEdq_out
        || I.dD4C6Flat.empty() || I.dD4Cn.n < nat || I.dD4Refcn.n < nat * Impl::D4_MAX_REF
        || static_cast<int>(I.h_d4_xyz.size()) != 3 * nat)
        return false;
    cudaStream_t stream = I.stream;
    const int MR = Impl::D4_MAX_REF;
    const int wlen = nat * MR;
    const size_t nn = static_cast<size_t>(nat) * nat;
    if (with_atm && nn > static_cast<size_t>(INT_MAX)) return false;
    try {
        I.dD4Q.ensure(nat); I.dD4W.ensure(wlen); I.dD4dWq.ensure(wlen); I.dD4dWc.ensure(wlen);
        I.dD4Eat.ensure(nat); I.dD4Grad.ensure(3 * nat); I.dD4Dcn.ensure(nat); I.dD4Dedq.ensure(nat);
        I.dD4Dtot.ensure(nat); I.dD4Gtot.ensure(3 * nat);
        if (I.dD4Rad.n < 119) { I.dD4Rad.ensure(119); I.dD4En.ensure(119); }
        if (with_atm) {
            I.dD4QZero.ensure(nat); I.dD4W0.ensure(wlen); I.dD4dWq0.ensure(wlen); I.dD4dWc0.ensure(wlen);
            I.dAtmEat.ensure(nat); I.dAtmGrad.ensure(3 * nat); I.dAtmDcn.ensure(nat);
            I.dD4NbCnt.ensure(nat + 1); I.dD4NbPtr.ensure(nat + 1);
            I.dD4AtmC6.ensure(static_cast<int>(nn)); I.dD4AtmDc6.ensure(static_cast<int>(nn));
        }
    } catch (...) {
        I.last_error = "device allocation for the post-SCF D4 failed";
        return false;
    }
    I.dD4Q.upload(q_at, nat, stream);
    I.dD4Rad.upload(rad, 119, stream);
    I.dD4En.upload(en, 119, stream);
    const int b = 128, g = (nat + b - 1) / b;
    const unsigned gl = static_cast<unsigned>((static_cast<long long>(GATHER_LANES) * nat + b - 1) / b);
    const double cut2 = I.d4_cut * I.d4_cut;

    I.profStart();
    // 1. W, dWq, dWc at the converged charges; 2-body energy / gradient / dE/dCN / dE/dq.
    k_d4_build_refw<<<g, b, 0, stream>>>(nat, MR, I.dD4Q.ptr, I.dD4Cn.ptr, I.dD4Gi.ptr, I.dD4Zeff.ptr,
        I.dD4Nref.ptr, I.dD4Refcn.ptr, I.dD4Refcovcn.ptr, I.dD4Refq.ptr, I.dD4W.ptr, I.dD4dWq.ptr, I.dD4dWc.ptr);
    k_d4_grad<<<gl, b, 0, stream>>>(
        nat, 118, MR, I.dD4Z.ptr, I.dD4Nref.ptr, I.dD4Sqrt.ptr, I.dD4Xyz.ptr, I.dD4C6Flat.ptr,
        I.dD4W.ptr, I.dD4dWq.ptr, I.dD4dWc.ptr, I.d4_s6, I.d4_s8, I.d4_a1, I.d4_a2, cut2,
        I.dD4Eat.ptr, I.dD4Grad.ptr, I.dD4Dcn.ptr, I.dD4Dedq.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    I.profMark("dispersion: D4 two-body");
    const double* dcn_final = I.dD4Dcn.ptr;
    const double* grad_final = I.dD4Grad.ptr;
    std::vector<double> e_atm;
    if (with_atm) {
        // 2. ATM: reference weights at q = 0, C6 matrices, neighbour list, three-body kernel.
        cudaMemsetAsync(I.dD4QZero.ptr, 0, sizeof(double) * nat, stream);
        k_d4_build_refw<<<g, b, 0, stream>>>(nat, MR, I.dD4QZero.ptr, I.dD4Cn.ptr, I.dD4Gi.ptr, I.dD4Zeff.ptr,
            I.dD4Nref.ptr, I.dD4Refcn.ptr, I.dD4Refcovcn.ptr, I.dD4Refq.ptr, I.dD4W0.ptr, I.dD4dWq0.ptr, I.dD4dWc0.ptr);
        const long long tot = static_cast<long long>(nat) * nat;
        k_d4_atm_c6mat<<<static_cast<unsigned>((tot + 255) / 256), 256, 0, stream>>>(
            nat, I.dD4Z.ptr, I.dD4Nref.ptr, I.dD4W0.ptr, I.dD4dWc0.ptr, I.dD4C6Flat.ptr,
            I.dD4AtmC6.ptr, I.dD4AtmDc6.ptr);
        const double atm_cut2 = atm_cutoff * atm_cutoff;
        k_d4_nb_count<<<g, b, 0, stream>>>(nat, I.dD4Xyz.ptr, atm_cut2, I.dD4NbCnt.ptr);
        cudaMemsetAsync(I.dD4NbCnt.ptr + nat, 0, sizeof(int), stream);
        thrust::exclusive_scan(thrust::cuda::par.on(stream), I.dD4NbCnt.ptr, I.dD4NbCnt.ptr + nat + 1, I.dD4NbPtr.ptr);   // nbptr[nat] = total
        int total = 0;
        cudaMemcpyAsync(&total, I.dD4NbPtr.ptr + nat, sizeof(int), cudaMemcpyDeviceToHost, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        try { I.dD4Nb.ensure(std::max(1, total)); } catch (...) { return false; }
        k_d4_nb_fill<<<g, b, 0, stream>>>(nat, I.dD4Xyz.ptr, atm_cut2, I.dD4NbPtr.ptr, I.dD4Nb.ptr);
        static const bool atm64 = std::getenv("CURCUMA_GPU_ATM_FP64") != nullptr;   // the FP64 kernel, for comparison
        if (I.pair_kernels && !atm64 && alp == 16.0 && I.atmFP32(nat, total, s9, a1, a2, atm_cut2)) {
        } else
        if (I.thread_per_atom) {
            const int bt = 64;
            k_d4_atm_nl<<<(nat + bt - 1) / bt, bt, 0, stream>>>(
                nat, I.dD4Xyz.ptr, I.dD4Sqrt.ptr, I.dD4AtmC6.ptr, I.dD4AtmDc6.ptr, I.dD4NbPtr.ptr, I.dD4Nb.ptr,
                s9, a1, a2, alp, atm_cut2, I.dAtmEat.ptr, I.dAtmGrad.ptr, I.dAtmDcn.ptr);
        } else {
            const int bw = 128;
            const long long threads = 32LL * nat;
            k_d4_atm_nl_w<<<static_cast<unsigned>((threads + bw - 1) / bw), bw, 0, stream>>>(
                nat, I.dD4Xyz.ptr, I.dD4Sqrt.ptr, I.dD4AtmC6.ptr, I.dD4AtmDc6.ptr, I.dD4NbPtr.ptr, I.dD4Nb.ptr,
                s9, a1, a2, alp, atm_cut2, I.dAtmEat.ptr, I.dAtmGrad.ptr, I.dAtmDcn.ptr);
        }
        if (cudaGetLastError() != cudaSuccess) return false;
        k_d4_add2<<<(3 * nat + 255) / 256, 256, 0, stream>>>(3 * nat, I.dD4Grad.ptr, I.dAtmGrad.ptr, I.dD4Gtot.ptr);
        k_d4_add2<<<(nat + 255) / 256, 256, 0, stream>>>(nat, I.dD4Dcn.ptr, I.dAtmDcn.ptr, I.dD4Dtot.ptr);
        dcn_final = I.dD4Dtot.ptr;
        grad_final = I.dD4Gtot.ptr;
        e_atm.resize(nat);
        I.dAtmEat.download(e_atm.data(), nat, stream);
    }
    I.profMark("dispersion: D4 three-body");
    // 3. CN chain rule of dE/dCN into the gradient (in place on the final buffer).
    if (grad_final == I.dD4Grad.ptr) {   // 2-body only: work on the total buffer, keep dD4Grad intact
        cudaMemcpyAsync(I.dD4Gtot.ptr, I.dD4Grad.ptr, sizeof(double) * 3 * nat, cudaMemcpyDeviceToDevice, stream);
        grad_final = I.dD4Gtot.ptr;
    }
    k_d4_cn_fold<<<gl, b, 0, stream>>>(nat, I.dD4Z.ptr, I.dD4Xyz.ptr, dcn_final, I.dD4Rad.ptr, I.dD4En.ptr,
                                       kn, k4, k5, k6, cn_cutoff, I.dD4Gtot.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    std::vector<double> e2(nat);
    I.dD4Eat.download(e2.data(), nat, stream);
    I.dD4Gtot.download(grad_out, 3 * nat, stream);
    I.dD4Dedq.download(dEdq_out, nat, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    double E = 0.0;
    for (int a = 0; a < nat; ++a) E += e2[a];
    I.profMark("dispersion: D4 CN chain, download");
    E *= 0.5;                                     // 2-body: the gather counts every pair twice
    if (with_atm) {
        double ea = 0.0;
        for (int a = 0; a < nat; ++a) ea += e_atm[a];
        E += ea / 3.0;                            // every triple is counted by its three members
    }
    *energy_out = E;
    I.dD4AtmC6.free();
    I.dD4AtmDc6.free();
    if (nat > 4000) { I.dAtmSc6.free(); I.dAtmV.free(); I.dAtmC.free(); }   // about 300 MB at 7320 atoms
    return true;
}

/* ====================================================================== *
 *  GFN1 D3(BJ) dispersion on the device (Claude Generated, Oct 2026).
 *  Port of D3ParameterGenerator::prepareForEnergyGradient (CN, Gaussian weights),
 *  getEnergyAndGradient (two-body energy, direct gradient, dE/dCN with the dC6/dCN of computeDC6DCN)
 *  and CNCalculator::addD3CNGradient. Geometry in Angstrom as on the host; every atom gathers over all
 *  partners (no atomics, the pair terms are antisymmetric/symmetric exactly as on the host's i < j loop).
 * ====================================================================== */
constexpr int D3_MR = 7, D3_ME = 103;

__global__ void k_d3_cn(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                        const double* __restrict__ rcov, int nrcov, double k1, double k2, double cut_ang,
                        double* __restrict__ cn)
{
    const int i = GATHER_ATOM;
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    double c = 0.0;
    if (ei >= 0 && ei < nrcov) {
        const double rci = rcov[ei];
        for (int j = GATHER_FIRST; j < nat; j += GATHER_LANES) {
            if (j == i) continue;
            const int ej = Z[j] - 1;
            if (ej < 0 || ej >= nrcov) continue;
            const double dx = xyz[3*i] - xyz[3*j], dy = xyz[3*i+1] - xyz[3*j+1], dz = xyz[3*i+2] - xyz[3*j+2];
            const double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (cut_ang > 0.0 && r > cut_ang) continue;
            const double arg = -k1 * (k2 * (rci + rcov[ej]) / r - 1.0);
            c += 1.0 / (1.0 + exp(arg));
        }
    }
    GATHER_SUM(c);
    GATHER_LAST;
    cn[i] = c;
}

__global__ void k_d3_weights(int nat, const int* __restrict__ Z, const double* __restrict__ cn,
                             const int* __restrict__ nref_tab, const double* __restrict__ refcn_tab,
                             double* __restrict__ gw, double* __restrict__ dgw)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    for (int r = 0; r < D3_MR; ++r) { gw[i * D3_MR + r] = 0.0; dgw[i * D3_MR + r] = 0.0; }
    const int e = Z[i] - 1;
    if (e < 0 || e >= D3_ME) return;
    const int nref = min(nref_tab[e], D3_MR);
    if (nref <= 0) return;
    const double wf = 4.0;
    double raw[D3_MR], rawd[D3_MR];
    double sum = 0.0, dsum = 0.0, max_cn_ref = refcn_tab[e * D3_MR];
    for (int r = 0; r < nref; ++r) {
        const double cref = refcn_tab[e * D3_MR + r];
        const double diff = cn[i] - cref;
        raw[r] = exp(-wf * diff * diff);
        rawd[r] = -2.0 * wf * diff * raw[r];
        sum += raw[r]; dsum += rawd[r];
        if (r > 0) max_cn_ref = fmax(max_cn_ref, cref);
    }
    const double inv = 1.0 / sum;
    for (int r = 0; r < nref; ++r) {
        double g = raw[r] * inv;
        if (!isfinite(g)) g = (refcn_tab[e * D3_MR + r] == max_cn_ref) ? 1.0 : 0.0;
        gw[i * D3_MR + r] = g;
        double d = (rawd[r] * sum - raw[r] * dsum) / (sum * sum);
        if (!isfinite(d)) d = 0.0;
        dgw[i * D3_MR + r] = d;
    }
}

__global__ void k_d3_pairs(int nat, int nt, const int* __restrict__ Z, const int* __restrict__ atype,
                           const int* __restrict__ nref_tab, const double* __restrict__ xyz,
                           const double* __restrict__ gw, const double* __restrict__ dgw,
                           const double* __restrict__ c6tab, const double* __restrict__ r6tab,
                           double s6, double s8, double a1, double a2, double bohr_per_ang, int need_grad,
                           double* __restrict__ e_atom, double* __restrict__ grad, double* __restrict__ dEdcn)
{
    const int i = GATHER_ATOM;
    if (i >= nat) return;
    e_atom[i] = 0.0; grad[3*i] = grad[3*i+1] = grad[3*i+2] = 0.0; dEdcn[i] = 0.0;
    const int ti = atype[i];
    if (ti < 0) return;
    const int ni = min(nref_tab[Z[i] - 1], D3_MR);
    if (ni <= 0) return;
    double eacc = 0.0, gx = 0.0, gy = 0.0, gz = 0.0, dcnacc = 0.0;
    for (int j = GATHER_FIRST; j < nat; j += GATHER_LANES) {
        if (j == i) continue;
        const int tj = atype[j];
        if (tj < 0) continue;
        const int nj = min(nref_tab[Z[j] - 1], D3_MR);
        if (nj <= 0) continue;
        const double* T = c6tab + (static_cast<size_t>(ti) * nt + tj) * (D3_MR * D3_MR);
        double c6 = 0.0, dc6i = 0.0;
        for (int ra = 0; ra < ni; ++ra) {
            const double wi = gw[i * D3_MR + ra], dwi = dgw[i * D3_MR + ra];
            for (int rb = 0; rb < nj; ++rb) {
                const double c6ref = T[ra * D3_MR + rb];
                c6 += wi * gw[j * D3_MR + rb] * c6ref;
                if (need_grad) dc6i += dwi * gw[j * D3_MR + rb] * c6ref;
            }
        }
        if (c6 <= 0.0) continue;
        const double r6_ratio = r6tab[static_cast<size_t>(ti) * nt + tj];
        const double c8 = c6 * r6_ratio;
        const double dx = xyz[3*i] - xyz[3*j], dy = xyz[3*i+1] - xyz[3*j+1], dz = xyz[3*i+2] - xyz[3*j+2];
        const double r_ang = sqrt(dx*dx + dy*dy + dz*dz);
        if (r_ang < 1e-6) continue;
        const double r = r_ang * bohr_per_ang;
        const double r2 = r * r;
        const double r0 = a1 * sqrt(r6_ratio) + a2;
        const double r6_0 = pow(r0, 6.0), r8_0 = pow(r0, 8.0);
        const double t6 = 1.0 / (pow(r, 6.0) + r6_0);
        const double t8 = 1.0 / (pow(r, 8.0) + r8_0);
        eacc += (-s6 * c6 * t6) + (-s8 * c8 * t8);
        if (!need_grad) continue;
        const double d6 = -6.0 * r2 * r2 * t6 * t6;
        const double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
        const double gdisp = s6 * d6 + s8 * r6_ratio * d8;
        const double fac = -c6 * gdisp;
        gx += fac * (dx * bohr_per_ang); gy += fac * (dy * bohr_per_ang); gz += fac * (dz * bohr_per_ang);
        const double edisp = s6 * t6 + s8 * r6_ratio * t8;
        dcnacc -= dc6i * edisp;
    }
    GATHER_SUM(eacc);
    GATHER_SUM(gx);
    GATHER_SUM(gy);
    GATHER_SUM(gz);
    GATHER_SUM(dcnacc);
    GATHER_LAST;
    e_atom[i] = eacc;
    grad[3*i] = gx; grad[3*i+1] = gy; grad[3*i+2] = gz;
    dEdcn[i] = dcnacc;
}

__global__ void k_d3_cn_fold(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                             const double* __restrict__ dEdcn, const double* __restrict__ rcov, int nrcov,
                             double k1, double k2, double unit, double cut_ang, double* __restrict__ grad)
{
    const int i = GATHER_ATOM;
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    if (ei < 0 || ei >= nrcov) return;
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (int j = GATHER_FIRST; j < nat; j += GATHER_LANES) {
        if (j == i) continue;
        const int ej = Z[j] - 1;
        if (ej < 0 || ej >= nrcov) continue;
        const double rx = xyz[3*i] - xyz[3*j], ry = xyz[3*i+1] - xyz[3*j+1], rz = xyz[3*i+2] - xyz[3*j+2];
        const double r = sqrt(rx*rx + ry*ry + rz*rz);
        if (r < 1e-10) continue;
        if (cut_ang > 0.0 && r > cut_ang) continue;
        const double r0 = rcov[ei] + rcov[ej];
        const double count = 1.0 / (1.0 + exp(-k1 * (k2 * r0 / r - 1.0)));
        const double dcount_dr = -count * (1.0 - count) * k1 * k2 * r0 / (r * r);
        const double factor = (dEdcn[i] + dEdcn[j]) * dcount_dr / r;
        gx += factor * rx * unit; gy += factor * ry * unit; gz += factor * rz * unit;
    }
    GATHER_SUM(gx);
    GATHER_SUM(gy);
    GATHER_SUM(gz);
    GATHER_LAST;
    grad[3*i] += gx; grad[3*i+1] += gy; grad[3*i+2] += gz;
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB H4 (Claude Generated, Nov 2026): periodic GFN1 D3(BJ), XTB::calcD3Dispersion-   *
 *  Periodic + D3ParameterGenerator::getEnergyAndGradientPeriodic on the device.                    *
 *  k_d3_cn_pbc: D3 CN, one block per atom, images of the CN cutoff, rc = 4/3 (R_i + R_j) [A] * au, *
 *    1/(1 + e^{-16 (rc/r - 1)}), fixed-order block tree. The weights are k_d3_weights.             *
 *  k_d3_pairs_pbc: one thread per pair j <= i (weight 1/2 for j = i), C6 and dC6/dCN_i, dC6/dCN_j  *
 *    from the weights and the 7x7 block of the type pair, every image of the pair cutoff: energy,  *
 *    gradient (self images none), virial, dE/dCN. Sums in fixed point (gfix_add after a fixed-order *
 *    block tree for energy and virial). Layout fix[3 nat grad | 9 vir | 1 energy | nat dE/dCN].    *
 *  k_d3_fold_pbc: dE/dCN chain rule over the CN images (k_cnchain_pbc pattern, D3 radii).          *
 * ---------------------------------------------------------------------------------------------- */
__device__ __forceinline__ void d_block_fix_add(double val, double* __restrict__ target)
{
    __shared__ double red[256];
    const int tid = threadIdx.y * blockDim.x + threadIdx.x;
    const int nthr = blockDim.x * blockDim.y;   // 256, power of two
    red[tid] = val;
    __syncthreads();
    for (int st = nthr / 2; st > 0; st >>= 1) {
        if (tid < st) red[tid] += red[tid + st];
        __syncthreads();
    }
    if (tid == 0) gfix_add(target, red[0]);
    __syncthreads();
}

__global__ void k_d3_cn_pbc(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                            const double* __restrict__ rcov_ang, int nrcov, double aa_to_au, double Lx, double Ly,
                            double Lz, int ntr, const double* __restrict__ trans, double cut2, double* __restrict__ cn)
{
    const int i = blockIdx.x;   // one block per atom, threads stride over j, fixed-order block tree
    if (i >= nat) return;
    const int ei = Z[i] - 1;
    double acc = 0.0;
    if (ei >= 0 && ei < nrcov) {
        for (int j = threadIdx.x; j < nat; j += blockDim.x) {
            const int ej = Z[j] - 1;
            if (ej < 0 || ej >= nrcov) continue;
            const double rc = (4.0 / 3.0) * (rcov_ang[ei] + rcov_ang[ej]) * aa_to_au;
            double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
            double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
            s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
            s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
            for (int t = (i == j) ? 1 : 0; t < ntr; ++t) {
                const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
                const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
                if (r2 >= cut2 || r2 < 1.0e-24) continue;
                acc += 1.0 / (1.0 + exp(-16.0 * (rc / sqrt(r2) - 1.0)));
            }
        }
    }
    __shared__ double red[128];
    red[threadIdx.x] = acc;
    __syncthreads();
    for (int st = blockDim.x / 2; st > 0; st >>= 1) {
        if (threadIdx.x < st) red[threadIdx.x] += red[threadIdx.x + st];
        __syncthreads();
    }
    if (threadIdx.x == 0) cn[i] = red[0];
}

template <bool WANT_V>
__global__ void k_d3_pairs_pbc(int nat, int nt, const int* __restrict__ Z, const int* __restrict__ atype,
                               const int* __restrict__ nref_tab, const double* __restrict__ xyz,
                               const double* __restrict__ gw, const double* __restrict__ dgw,
                               const double* __restrict__ c6tab, const double* __restrict__ r6tab, double s6, double s8,
                               double a1, double a2, double Lx, double Ly, double Lz, int ntr,
                               const double* __restrict__ trans, double cut2, int need_grad, double* __restrict__ fix)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    double eacc = 0.0;
    bool active = (i < nat && j <= i);
    int ti = -1, tj = -1, ni = 0, nj = 0;
    if (active) {
        ti = atype[i]; tj = atype[j];
        active = (ti >= 0 && tj >= 0);
    }
    if (active) {
        ni = min(nref_tab[Z[i] - 1], D3_MR);
        nj = min(nref_tab[Z[j] - 1], D3_MR);
        active = (ni > 0 && nj > 0);
    }
    if (active) {
        const double* T = c6tab + (static_cast<size_t>(ti) * nt + tj) * (D3_MR * D3_MR);
        double c6 = 0.0, dc6i = 0.0, dc6j = 0.0;
        for (int ra = 0; ra < ni; ++ra) {
            const double wi = gw[i * D3_MR + ra], dwi = dgw[i * D3_MR + ra];
            for (int rb = 0; rb < nj; ++rb) {
                const double c6ref = T[ra * D3_MR + rb];
                c6 += wi * gw[j * D3_MR + rb] * c6ref;
                dc6i += dwi * gw[j * D3_MR + rb] * c6ref;
                dc6j += wi * dgw[j * D3_MR + rb] * c6ref;
            }
        }
        if (c6 > 0.0) {
            const bool same = (i == j);
            const double w = same ? 0.5 : 1.0;
            const double r6_ratio = r6tab[static_cast<size_t>(ti) * nt + tj];
            const double c8 = c6 * r6_ratio;
            const double r0 = a1 * sqrt(r6_ratio) + a2;
            const double r02 = r0 * r0, r6_0 = r02 * r02 * r02, r8_0 = r6_0 * r02;
            double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
            double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
            s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
            s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
            double gx = 0.0, gy = 0.0, gz = 0.0, dcn_i = 0.0, dcn_j = 0.0;
            for (int t = same ? 1 : 0; t < ntr; ++t) {
                const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
                const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
                if (r2 >= cut2 || r2 < 1.0e-24) continue;
                const double p6 = r2 * r2 * r2;
                const double t6 = 1.0 / (p6 + r6_0);
                const double t8 = 1.0 / (p6 * r2 + r8_0);
                eacc += w * (-s6 * c6 * t6 - s8 * c8 * t8);
                if (!need_grad) continue;
                const double d6 = -6.0 * r2 * r2 * t6 * t6;
                const double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
                const double gdisp = s6 * d6 + s8 * r6_ratio * d8;
                if (!same) { gx += -c6 * gdisp * dx; gy += -c6 * gdisp * dy; gz += -c6 * gdisp * dz; }
                if (WANT_V) {
                    const double gwt = -c6 * gdisp * w;
                    const double d[3] = { dx, dy, dz };
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) v[a][b] -= gwt * d[a] * d[b];
                }
                const double edisp = s6 * t6 + s8 * r6_ratio * t8;
                dcn_i -= w * dc6i * edisp;
                dcn_j -= w * dc6j * edisp;
            }
            if (need_grad) {
                if (!same) {
                    gfix_add(&fix[3 * i + 0], gx); gfix_add(&fix[3 * j + 0], -gx);
                    gfix_add(&fix[3 * i + 1], gy); gfix_add(&fix[3 * j + 1], -gy);
                    gfix_add(&fix[3 * i + 2], gz); gfix_add(&fix[3 * j + 2], -gz);
                }
                double* dcn = fix + 3 * nat + 10;
                gfix_add(&dcn[i], dcn_i);
                gfix_add(&dcn[j], dcn_j);
            }
        }
    }
    d_block_fix_add(eacc, &fix[3 * nat + 9]);
    if (WANT_V)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) d_block_fix_add(v[a][b], &fix[3 * nat + 3 * a + b]);
}

template <bool WANT_V>
__global__ void k_d3_fold_pbc(int nat, const int* __restrict__ Z, const double* __restrict__ xyz,
                              const double* __restrict__ rcov_ang, int nrcov, double aa_to_au,
                              const double* __restrict__ dEdcn, double Lx, double Ly, double Lz, int ntr,
                              const double* __restrict__ trans, double cut2, double* __restrict__ grad_fix,
                              double* __restrict__ vir_fix)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    bool active = (i < nat && (WANT_V ? j <= i : j < i));
    if (active) {
        const int ei = Z[i] - 1, ej = Z[j] - 1;
        active = (ei >= 0 && ei < nrcov && ej >= 0 && ej < nrcov);
        if (active) {
            const bool same = (i == j);
            const double rc = (4.0 / 3.0) * (rcov_ang[ei] + rcov_ang[ej]) * aa_to_au;
            const double dsum = same ? dEdcn[i] : dEdcn[i] + dEdcn[j];
            double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
            double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
            s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
            s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
            double gx = 0.0, gy = 0.0, gz = 0.0;
            for (int t = same ? 1 : 0; t < ntr; ++t) {
                const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
                const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
                if (r2 >= cut2 || r2 < 1.0e-24) continue;
                const double r = sqrt(r2);
                const double ef = exp(-16.0 * (rc / r - 1.0));
                const double c = 1.0 / (1.0 + ef);
                const double dcdr = -c * (1.0 - c) * 16.0 * rc / r2;
                const double f = dsum * dcdr / r;
                if (!same) { gx += f * dx; gy += f * dy; gz += f * dz; }
                if (WANT_V) {
                    const double d[3] = { dx, dy, dz };
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) v[a][b] -= f * d[a] * d[b];
                }
            }
            if (!same) {
                gfix_add(&grad_fix[3 * i + 0], gx); gfix_add(&grad_fix[3 * j + 0], -gx);
                gfix_add(&grad_fix[3 * i + 1], gy); gfix_add(&grad_fix[3 * j + 1], -gy);
                gfix_add(&grad_fix[3 * i + 2], gz); gfix_add(&grad_fix[3 * j + 2], -gz);
            }
        }
    }
    if (WANT_V)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) d_block_fix_add(v[a][b], &vir_fix[3 * a + b]);
}

/* ---------------------------------------------------------------------------------------------- *
 *  WP-PERIODIC-XTB H5 (Claude Generated, Nov 2026): periodic D4 pair term on the device,           *
 *  D4Evaluator::computeEnergyAndGradientPeriodic statement for statement. One thread per pair      *
 *  j <= i: C6, dC6/dq_i,j and dC6/dCN_i,j from the host reference weights W, dWq, dWc and the      *
 *  element-pair 7x7 block of the resident reference C6 cache (contractC6Gfn2), then every image of *
 *  the pair cutoff (T = 0 skipped for i = j): energy (weight 1/2 for i = j), gradient (none for    *
 *  self images), virial, dE/dCN and dE/dq (dftd4: the j terms only for i != j, no weight).         *
 *  Fixed point: fix[3 nat grad | 9 vir | 1 energy | nat dE/dCN | nat dE/dq].                       *
 * ---------------------------------------------------------------------------------------------- */
template <bool WANT_V>
__global__ void k_d4_pairs_pbc(int nat, int max_elem, int max_ref, const int* __restrict__ Z,
                               const int* __restrict__ nref, const double* __restrict__ c6_flat,
                               const double* __restrict__ W, const double* __restrict__ dWq,
                               const double* __restrict__ dWc, const double* __restrict__ sq_r4r2,
                               const double* __restrict__ xyz, double s6, double s8, double a1, double a2, double Lx,
                               double Ly, double Lz, int ntr, const double* __restrict__ trans, double cut2,
                               double* __restrict__ fix)
{
    const int i = blockIdx.y * blockDim.y + threadIdx.y;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    double v[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
    double eacc = 0.0;
    bool active = (i < nat && j <= i);
    int ei = -1, ej = -1, nri = 0, nrj = 0;
    if (active) {
        ei = Z[i] - 1; ej = Z[j] - 1;
        active = (ei >= 0 && ei < max_elem && ej >= 0 && ej < max_elem);
    }
    if (active) {
        nri = nref[i]; nrj = nref[j];
        const size_t base = (static_cast<size_t>(ei) * max_elem + ej) * static_cast<size_t>(max_ref) * max_ref;
        const double* Wi = W + static_cast<size_t>(i) * max_ref;
        const double* Wj = W + static_cast<size_t>(j) * max_ref;
        const double* Qi = dWq + static_cast<size_t>(i) * max_ref;
        const double* Qj = dWq + static_cast<size_t>(j) * max_ref;
        const double* Ci = dWc + static_cast<size_t>(i) * max_ref;
        const double* Cj = dWc + static_cast<size_t>(j) * max_ref;
        double c6 = 0.0, dqi = 0.0, dqj = 0.0, dci = 0.0, dcj = 0.0;
        for (int a = 0; a < nri; ++a) {
            const size_t base_a = base + static_cast<size_t>(a) * max_ref;
            for (int b = 0; b < nrj; ++b) {
                const double c6ref = c6_flat[base_a + b];
                c6 += Wi[a] * Wj[b] * c6ref;
                dqi += Qi[a] * Wj[b] * c6ref;
                dqj += Wi[a] * Qj[b] * c6ref;
                dci += Ci[a] * Wj[b] * c6ref;
                dcj += Wi[a] * Cj[b] * c6ref;
            }
        }
        const bool same = (i == j);
        const double rrij = 3.0 * sq_r4r2[i] * sq_r4r2[j];
        const double r0 = a1 * sqrt(rrij) + a2;
        const double r0_2 = r0 * r0;
        const double r0_6 = r0_2 * r0_2 * r0_2;
        const double r0_8 = r0_6 * r0_2;
        double d0x = xyz[3 * i] - xyz[3 * j], d0y = xyz[3 * i + 1] - xyz[3 * j + 1], d0z = xyz[3 * i + 2] - xyz[3 * j + 2];
        double s = d0x * (1.0 / Lx); s -= rint(s); d0x = Lx * s;
        s = d0y * (1.0 / Ly); s -= rint(s); d0y = Ly * s;
        s = d0z * (1.0 / Lz); s -= rint(s); d0z = Lz * s;
        double gx = 0.0, gy = 0.0, gz = 0.0, cni = 0.0, cnj = 0.0, qi = 0.0, qj = 0.0;
        for (int t = same ? 1 : 0; t < ntr; ++t) {
            const double dx = d0x - trans[3 * t], dy = d0y - trans[3 * t + 1], dz = d0z - trans[3 * t + 2];
            const double r2 = __dadd_rn(__dadd_rn(__dmul_rn(dx, dx), __dmul_rn(dy, dy)), __dmul_rn(dz, dz));
            if (r2 >= cut2 || r2 < 1.0e-24) continue;
            const double r6 = r2 * r2 * r2;
            const double r8 = r6 * r2;
            const double t6 = 1.0 / (r6 + r0_6);
            const double t8 = 1.0 / (r8 + r0_8);
            const double edisp = s6 * t6 + s8 * rrij * t8;
            eacc += -c6 * edisp * (same ? 0.5 : 1.0);
            const double d6 = -6.0 * r2 * r2 * t6 * t6;
            const double d8 = -8.0 * r2 * r2 * r2 * t8 * t8;
            const double gdisp = s6 * d6 + s8 * rrij * d8;
            const double g = -c6 * gdisp;
            if (!same) { gx += g * dx; gy += g * dy; gz += g * dz; }
            if (WANT_V) {
                const double gw = g * (same ? 0.5 : 1.0);
                const double d[3] = { dx, dy, dz };
                for (int p = 0; p < 3; ++p)
                    for (int q = 0; q < 3; ++q) v[p][q] -= gw * d[p] * d[q];
            }
            cni -= dci * edisp;
            qi -= dqi * edisp;
            if (!same) { cnj -= dcj * edisp; qj -= dqj * edisp; }
        }
        double* fcn = fix + 3 * nat + 10;
        double* fq = fcn + nat;
        if (!same) {
            gfix_add(&fix[3 * i + 0], gx); gfix_add(&fix[3 * j + 0], -gx);
            gfix_add(&fix[3 * i + 1], gy); gfix_add(&fix[3 * j + 1], -gy);
            gfix_add(&fix[3 * i + 2], gz); gfix_add(&fix[3 * j + 2], -gz);
            gfix_add(&fcn[j], cnj); gfix_add(&fq[j], qj);
        }
        gfix_add(&fcn[i], cni); gfix_add(&fq[i], qi);
    }
    d_block_fix_add(eacc, &fix[3 * nat + 9]);
    if (WANT_V)
        for (int p = 0; p < 3; ++p)
            for (int q = 0; q < 3; ++q) d_block_fix_add(v[p][q], &fix[3 * nat + 3 * p + q]);
}

// Claude Generated (Oct 2026): xTB repulsion energy on the device. Same pair term as XTB::calcRepulsionEnergy
// (E = Z_i Z_j / R^rexp exp(-sqrt(a_i a_j) R^kexp), kexp_light for H/He pairs in GFN2); one thread per atom i sums
// the pairs j < i, the per-atom sums are added on the host.
__global__ void k_rep_energy(int nat, int is_gfn2, const int* __restrict__ z, const double* __restrict__ xyz,
                             const double* __restrict__ alpha, const double* __restrict__ zeff,
                             double kexp, double rexp, double kexp_light, double* __restrict__ e_atom)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const int zi = z[i];
    double e = 0.0;
    for (int j = 0; j < i; ++j) {
        const double dx = xyz[3*i] - xyz[3*j], dy = xyz[3*i+1] - xyz[3*j+1], dz = xyz[3*i+2] - xyz[3*j+2];
        const double r = sqrt(dx*dx + dy*dy + dz*dz);
        if (r < 1.0e-12) continue;
        const double alpha_pair = sqrt(alpha[i] * alpha[j]);
        double kexp_pair = kexp;
        if (is_gfn2 && zi <= 2 && z[j] <= 2) kexp_pair = kexp_light;
        e += (zeff[i] * zeff[j] / pow(r, rexp)) * exp(-alpha_pair * pow(r, kexp_pair));
    }
    e_atom[i] = e;
}

// ---------------------------------------------------------------------------------------------
// Claude Generated (Oct 2026): the host O(nat^2) tail of the GPU gradient on the device.
//   section 5 (GFN2): direct multipole interaction gradient over the atomic moments dp_at / qp_at plus the
//                     dE/dr_mp that turns into dE/dCN through the damping radius mrad(CN);
//   section 4:        CN chain rule of dE/dCN into the Cartesian gradient (GFN1 logistic CN, GFN2 double logistic).
// Same formulas as XTB::calculateGradientGpu (xtb_gradient.cpp); every atom gathers over all partners (the
// host loop adds to both members of the pair i > j, the gather evaluates the pair from either side).
// ---------------------------------------------------------------------------------------------
__device__ __forceinline__ void d_mp_grad_pair(int iat, int jat, const double* __restrict__ xyz,
                                               const double* __restrict__ mrad, double dmp3, double dmp5,
                                               const double* __restrict__ q, const double* __restrict__ dp,
                                               const double* __restrict__ qp, double& gx, double& gy,
                                               double& gz, double& fddr, bool& valid)
{
    const double vx = xyz[3*jat+0] - xyz[3*iat+0];
    const double vy = xyz[3*jat+1] - xyz[3*iat+1];
    const double vz = xyz[3*jat+2] - xyz[3*iat+2];
    const double r2 = vx*vx + vy*vy + vz*vz;
    valid = !(r2 < 1.0e-12);
    gx = gy = gz = fddr = 0.0;
    if (!valid) return;
    const double r1 = sqrt(r2);
    const double g1 = 1.0 / r1;
    const double g3 = g1*g1*g1, g5 = g3*g1*g1, g7 = g5*g1*g1;
    const double rr_dmp = 0.5 * (mrad[iat] + mrad[jat]);
    const double fdmp3 = 1.0 / (1.0 + 6.0 * pow(rr_dmp * g1, dmp3));
    const double fdmp5 = 1.0 / (1.0 + 6.0 * pow(rr_dmp * g1, dmp5));
    const double ddmp3 = g5 * fdmp3 * (-3.0 + dmp3 * (1.0 - fdmp3));
    const double ddmp5 = fdmp5 * (-5.0 - dmp5 * (fdmp5 - 1.0));
    const double* dpi = dp + 3 * iat; const double* dpj = dp + 3 * jat;
    const double* qpi = qp + 6 * iat; const double* qpj = qp + 6 * jat;
    const double qi = q[iat], qj = q[jat];

    const double dpiqj = (vx*dpi[0]+vy*dpi[1]+vz*dpi[2]) * qj;
    const double qidpj = (vx*dpj[0]+vy*dpj[1]+vz*dpj[2]) * qi;
    const double diff_sd = dpiqj - qidpj;
    gx = -ddmp3*vx*diff_sd + fdmp3*g3*(qi*dpj[0] - qj*dpi[0]);
    gy = -ddmp3*vy*diff_sd + fdmp3*g3*(qi*dpj[1] - qj*dpi[1]);
    gz = -ddmp3*vz*diff_sd + fdmp3*g3*(qi*dpj[2] - qj*dpi[2]);
    const double fddr_sd = 3.0*diff_sd*dmp3*fdmp3*g3*(fdmp3/rr_dmp)*pow(rr_dmp*g1, dmp3);

    const double dpidpj = dpi[0]*dpj[0] + dpi[1]*dpj[1] + dpi[2]*dpj[2];
    const double dpiv = vx*dpi[0] + vy*dpi[1] + vz*dpi[2];
    const double dpjv = vx*dpj[0] + vy*dpj[1] + vz*dpj[2];
    const double edd = dpidpj*r2 - 3.0*dpjv*dpiv;
    gx += -2.0*fdmp5*g5*dpidpj*vx + 3.0*fdmp5*g5*(dpiv*dpj[0]+dpjv*dpi[0]) - edd*ddmp5*g7*vx;
    gy += -2.0*fdmp5*g5*dpidpj*vy + 3.0*fdmp5*g5*(dpiv*dpj[1]+dpjv*dpi[1]) - edd*ddmp5*g7*vy;
    gz += -2.0*fdmp5*g5*dpidpj*vz + 3.0*fdmp5*g5*(dpiv*dpj[2]+dpjv*dpi[2]) - edd*ddmp5*g7*vz;
    const double fddr_dd = 3.0*edd*dmp5*fdmp5*g5*(fdmp5/rr_dmp)*pow(rr_dmp*g1, dmp5);

    const double eq =
          (qj*qpi[0]+qpj[0]*qi)*vx*vx
        + 2.0*(qj*qpi[1]+qpj[1]*qi)*vx*vy
        + (qj*qpi[2]+qpj[2]*qi)*vy*vy
        + 2.0*(qj*qpi[3]+qpj[3]*qi)*vx*vz
        + 2.0*(qj*qpi[4]+qpj[4]*qi)*vy*vz
        + (qj*qpi[5]+qpj[5]*qi)*vz*vz;
    const double tivx = qpi[0]*vx+qpi[1]*vy+qpi[3]*vz;
    const double tivy = qpi[1]*vx+qpi[2]*vy+qpi[4]*vz;
    const double tivz = qpi[3]*vx+qpi[4]*vy+qpi[5]*vz;
    const double tjvx = qpj[0]*vx+qpj[1]*vy+qpj[3]*vz;
    const double tjvy = qpj[1]*vx+qpj[2]*vy+qpj[4]*vz;
    const double tjvz = qpj[3]*vx+qpj[4]*vy+qpj[5]*vz;
    gx += -eq*ddmp5*g7*vx - 2.0*fdmp5*g5*(qi*tjvx+qj*tivx);
    gy += -eq*ddmp5*g7*vy - 2.0*fdmp5*g5*(qi*tjvy+qj*tivy);
    gz += -eq*ddmp5*g7*vz - 2.0*fdmp5*g5*(qi*tjvz+qj*tivz);
    const double fddr_sq = eq*3.0*dmp5*fdmp5*g5*(fdmp5/rr_dmp)*pow(rr_dmp*g1, dmp5);
    fddr = fddr_sd + fddr_dd + fddr_sq;
}

__global__ void k_grad_tail_mp(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                               double dmp3, double dmp5, const double* __restrict__ q,
                               const double* __restrict__ dp, const double* __restrict__ qp,
                               double* __restrict__ grad, double* __restrict__ dEdr)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    double gx = 0.0, gy = 0.0, gz = 0.0, fd = 0.0;
    for (int b = 0; b < nat; ++b) {
        if (b == a) continue;
        double px, py, pz, pf; bool ok;
        if (b < a) {                    // host pair (iat = a, jat = b): +g on a
            d_mp_grad_pair(a, b, xyz, mrad, dmp3, dmp5, q, dp, qp, px, py, pz, pf, ok);
            if (!ok) continue;
            gx += px; gy += py; gz += pz;
        } else {                        // host pair (iat = b, jat = a): -g on a
            d_mp_grad_pair(b, a, xyz, mrad, dmp3, dmp5, q, dp, qp, px, py, pz, pf, ok);
            if (!ok) continue;
            gx -= px; gy -= py; gz -= pz;
        }
        fd += pf;
    }
    grad[3*a] = gx; grad[3*a+1] = gy; grad[3*a+2] = gz;
    dEdr[a] = fd;
}

// dE/dCN += dE/dr_mp * d(mrad)/dCN   (host: t2 = (rmax - rad) / (1 + t1), dmrad/dCN = -t2 kexp t1 / (1 + t1))
__global__ void k_grad_tail_dcn(int nat, const double* __restrict__ dEdr, const double* __restrict__ cn,
                                const double* __restrict__ rad, const double* __restrict__ vcn,
                                double shift, double kexp, double rmax, double* __restrict__ dEdcn)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nat) return;
    const double arg = cn[i] - vcn[i] - shift;
    const double t1 = exp(-kexp * arg);
    const double t2 = (rmax - rad[i]) / (1.0 + t1);
    dEdcn[i] += dEdr[i] * (-t2 * kexp * t1 / (1.0 + t1));
}

__global__ void k_grad_tail_cn(int nat, int is_gfn1, const double* __restrict__ xyz,
                               const double* __restrict__ rcov, const double* __restrict__ dEdcn,
                               double* __restrict__ grad)
{
    const int a = blockIdx.x * blockDim.x + threadIdx.x;
    if (a >= nat) return;
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (int b = 0; b < nat; ++b) {
        if (b == a) continue;
        const double dx = xyz[3*a] - xyz[3*b], dy = xyz[3*a+1] - xyz[3*b+1], dz = xyz[3*a+2] - xyz[3*b+2];
        const double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 < 1.0e-12 || r2 > 25.0 * 25.0) continue;   // cutoff of the CN itself, as addCnChainRuleGradient()
        const double r = sqrt(r2);
        const double rc = rcov[a] + rcov[b];
        double dcndr;
        if (is_gfn1) {
            const double k = 16.0;
            const double c = 1.0 / (1.0 + exp(-k * (rc / r - 1.0)));
            dcndr = -c * (1.0 - c) * k * rc / r2;
        } else {
            const double ka = 10.0, kb = 20.0, rs = 2.0;
            const double c1 = 1.0 / (1.0 + exp(-ka * (rc / r - 1.0)));
            const double c2 = 1.0 / (1.0 + exp(-kb * ((rc + rs) / r - 1.0)));
            const double dc1dr = -c1 * (1.0 - c1) * ka * rc / r2;
            const double dc2dr = -c2 * (1.0 - c2) * kb * (rc + rs) / r2;
            dcndr = dc1dr * c2 + c1 * dc2dr;
        }
        const double factor = (dEdcn[a] + dEdcn[b]) * dcndr / r;
        gx += factor * dx; gy += factor * dy; gz += factor * dz;
    }
    grad[3*a] += gx; grad[3*a+1] += gy; grad[3*a+2] += gz;
}

bool XtbGpuContext::gradientTailDevice(int nat, bool is_gfn2, bool with_mp, const double* xyz_bohr,
                                       const double* dEdcn, const double* rcov_au, const double* q_at,
                                       const double* dp_at, const double* qp_at, const double* mrad,
                                       const double* cn, const double* rad, const double* vcn, double dmp3,
                                       double dmp5, double shift, double kexp, double rmax, double* grad_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || !xyz_bohr || !dEdcn || !rcov_au || !grad_out
        || (with_mp && (!q_at || !dp_at || !qp_at || !mrad || !cn || !rad || !vcn)))
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.dTlXyz.ensure(3 * nat); I.dTlDcn.ensure(nat); I.dTlRcov.ensure(nat); I.dTlGrad.ensure(3 * nat);
        if (with_mp) {
            I.dTlQ.ensure(nat); I.dTlDp.ensure(3 * nat); I.dTlQp.ensure(6 * nat); I.dTlMrad.ensure(nat);
            I.dTlCn.ensure(nat); I.dTlRad.ensure(nat); I.dTlVcn.ensure(nat); I.dTlDer.ensure(nat);
            I.dTlGmp.ensure(3 * nat);
        }
    } catch (...) { return false; }
    I.dTlXyz.upload(xyz_bohr, 3 * nat, stream);
    I.dTlDcn.upload(dEdcn, nat, stream);
    I.dTlRcov.upload(rcov_au, nat, stream);
    const int b = 128, g = (nat + b - 1) / b;
    cudaMemsetAsync(I.dTlGrad.ptr, 0, sizeof(double) * 3 * nat, stream);
    if (with_mp) {
        I.dTlQ.upload(q_at, nat, stream); I.dTlDp.upload(dp_at, 3 * nat, stream);
        I.dTlQp.upload(qp_at, 6 * nat, stream); I.dTlMrad.upload(mrad, nat, stream);
        I.dTlCn.upload(cn, nat, stream); I.dTlRad.upload(rad, nat, stream); I.dTlVcn.upload(vcn, nat, stream);
        k_grad_tail_mp<<<g, b, 0, stream>>>(nat, I.dTlXyz.ptr, I.dTlMrad.ptr, dmp3, dmp5, I.dTlQ.ptr, I.dTlDp.ptr,
                                            I.dTlQp.ptr, I.dTlGmp.ptr, I.dTlDer.ptr);
        k_grad_tail_dcn<<<g, b, 0, stream>>>(nat, I.dTlDer.ptr, I.dTlCn.ptr, I.dTlRad.ptr, I.dTlVcn.ptr, shift,
                                             kexp, rmax, I.dTlDcn.ptr);
        cudaMemcpyAsync(I.dTlGrad.ptr, I.dTlGmp.ptr, sizeof(double) * 3 * nat, cudaMemcpyDeviceToDevice, stream);
    }
    k_grad_tail_cn<<<g, b, 0, stream>>>(nat, is_gfn2 ? 0 : 1, I.dTlXyz.ptr, I.dTlRcov.ptr, I.dTlDcn.ptr,
                                        I.dTlGrad.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    I.dTlGrad.download(grad_out, 3 * nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::repulsionEnergyDevice(int nat, bool is_gfn2, const int* z, const double* xyz_bohr,
                                          const double* alpha, const double* zeff, double kexp, double rexp,
                                          double kexp_light, double* energy_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || !z || !xyz_bohr || !alpha || !zeff || !energy_out) return false;
    cudaStream_t stream = I.stream;
    try {
        I.dRepEz.ensure(nat); I.dRepEXyz.ensure(3 * nat); I.dRepEAlpha.ensure(nat);
        I.dRepEZeff.ensure(nat); I.dRepEAt.ensure(nat);
    } catch (...) { return false; }
    I.dRepEz.upload(z, nat, stream);
    I.dRepEXyz.upload(xyz_bohr, 3 * nat, stream);
    I.dRepEAlpha.upload(alpha, nat, stream);
    I.dRepEZeff.upload(zeff, nat, stream);
    const int b = 128;
    k_rep_energy<<<(nat + b - 1) / b, b, 0, stream>>>(nat, is_gfn2 ? 1 : 0, I.dRepEz.ptr, I.dRepEXyz.ptr,
        I.dRepEAlpha.ptr, I.dRepEZeff.ptr, kexp, rexp, kexp_light, I.dRepEAt.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    std::vector<double> e(nat);
    I.dRepEAt.download(e.data(), nat, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    double E = 0.0;
    for (int a = 0; a < nat; ++a) E += e[a];
    *energy_out = E;
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB H4): periodic GFN1 D3(BJ) energy, gradient and virial (kernels
// k_d3_cn_pbc, k_d3_weights, k_d3_pairs_pbc, k_d3_fold_pbc); xyz in Bohr, rcov_ang the D3 radii in Angstrom.
bool XtbGpuContext::d3DispersionPeriodic(int nat, const int* Z, const double* xyz_bohr, int nt, const int* atom_type,
                                         const double* c6tab, const double* r6tab, const int* nref_tab,
                                         const double* refcn_tab, const double* rcov_ang, int nrcov, double s6,
                                         double s8, double a1, double a2, double aa_to_au, const double* cell_L,
                                         int ncn, const double* cn_trans, double cn_cut2, int npair,
                                         const double* pair_trans, double pair_cut2, bool need_gradient,
                                         bool want_virial, double* energy_out, double* grad_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || nt <= 0 || ncn <= 0 || npair <= 0 || !Z || !xyz_bohr || !atom_type || !c6tab || !r6tab
        || !nref_tab || !refcn_tab || !rcov_ang || !cell_L || !cn_trans || !pair_trans || !energy_out
        || (need_gradient && !grad_out) || (want_virial && (!need_gradient || !vir9_out)))
        return false;
    cudaStream_t stream = I.stream;
    const int nfix = 4 * nat + 10;
    try {
        I.profStart();
        I.dD3Z.ensure(nat); I.dD3Type.ensure(nat); I.dPbcXyz.ensure(3 * nat);
        I.dD3Cn.ensure(nat); I.dD3Gw.ensure(nat * D3_MR); I.dD3Dgw.ensure(nat * D3_MR);
        I.dD3C6.ensure(nt * nt * D3_MR * D3_MR); I.dD3R6.ensure(nt * nt);
        I.dD3Nref.ensure(D3_ME); I.dD3Refcn.ensure(D3_ME * D3_MR); I.dD3Rcov.ensure(nrcov);
        I.dD3Z.upload(Z, nat, stream);
        I.dD3Type.upload(atom_type, nat, stream);
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dD3C6.upload(c6tab, nt * nt * D3_MR * D3_MR, stream);
        I.dD3R6.upload(r6tab, nt * nt, stream);
        I.dD3Nref.upload(nref_tab, D3_ME, stream);
        I.dD3Refcn.upload(refcn_tab, D3_ME * D3_MR, stream);
        I.dD3Rcov.upload(rcov_ang, nrcov, stream);
        { const std::vector<double> near = pbcReachable(cn_trans, ncn, cell_L, cn_cut2); I.dPbcD3CnTr.upload(near.data(), 3 * ncn, stream); }
        { const std::vector<double> near = pbcReachable(pair_trans, npair, cell_L, pair_cut2); I.dPbcD3PairTr.upload(near.data(), 3 * npair, stream); }
        I.dPbcD3Fix.ensure(nfix);
        I.dPbcD3Fix2.ensure(3 * nat + 9);
        if (cudaMemsetAsync(I.dPbcD3Fix.ptr, 0, sizeof(double) * nfix, stream) != cudaSuccess) return false;
        if (cudaMemsetAsync(I.dPbcD3Fix2.ptr, 0, sizeof(double) * (3 * nat + 9), stream) != cudaSuccess) return false;
        const int b = 128, g = (nat + b - 1) / b;
        k_d3_cn_pbc<<<nat, 128, 0, stream>>>(nat, I.dD3Z.ptr, I.dPbcXyz.ptr, I.dD3Rcov.ptr, nrcov, aa_to_au, cell_L[0],
                                         cell_L[1], cell_L[2], ncn, I.dPbcD3CnTr.ptr, cn_cut2, I.dD3Cn.ptr);
        k_d3_weights<<<g, b, 0, stream>>>(nat, I.dD3Z.ptr, I.dD3Cn.ptr, I.dD3Nref.ptr, I.dD3Refcn.ptr, I.dD3Gw.ptr,
                                          I.dD3Dgw.ptr);
        const dim3 blk(16, 16);
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        if (want_virial)
            k_d3_pairs_pbc<true><<<grd, blk, 0, stream>>>(nat, nt, I.dD3Z.ptr, I.dD3Type.ptr, I.dD3Nref.ptr,
                I.dPbcXyz.ptr, I.dD3Gw.ptr, I.dD3Dgw.ptr, I.dD3C6.ptr, I.dD3R6.ptr, s6, s8, a1, a2, cell_L[0], cell_L[1],
                cell_L[2], npair, I.dPbcD3PairTr.ptr, pair_cut2, need_gradient ? 1 : 0, I.dPbcD3Fix.ptr);
        else
            k_d3_pairs_pbc<false><<<grd, blk, 0, stream>>>(nat, nt, I.dD3Z.ptr, I.dD3Type.ptr, I.dD3Nref.ptr,
                I.dPbcXyz.ptr, I.dD3Gw.ptr, I.dD3Dgw.ptr, I.dD3C6.ptr, I.dD3R6.ptr, s6, s8, a1, a2, cell_L[0], cell_L[1],
                cell_L[2], npair, I.dPbcD3PairTr.ptr, pair_cut2, need_gradient ? 1 : 0, I.dPbcD3Fix.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, I.dPbcD3Fix.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        if (need_gradient) {
            const double* dcn = I.dPbcD3Fix.ptr + 3 * nat + 10;
            if (want_virial)
                k_d3_fold_pbc<true><<<grd, blk, 0, stream>>>(nat, I.dD3Z.ptr, I.dPbcXyz.ptr, I.dD3Rcov.ptr, nrcov,
                    aa_to_au, dcn, cell_L[0], cell_L[1], cell_L[2], ncn, I.dPbcD3CnTr.ptr, cn_cut2, I.dPbcD3Fix2.ptr,
                    I.dPbcD3Fix2.ptr + 3 * nat);
            else
                k_d3_fold_pbc<false><<<grd, blk, 0, stream>>>(nat, I.dD3Z.ptr, I.dPbcXyz.ptr, I.dD3Rcov.ptr, nrcov,
                    aa_to_au, dcn, cell_L[0], cell_L[1], cell_L[2], ncn, I.dPbcD3CnTr.ptr, cn_cut2, I.dPbcD3Fix2.ptr,
                    I.dPbcD3Fix2.ptr + 3 * nat);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        std::vector<double> f1(nfix), f2(3 * nat + 9, 0.0);
        I.dPbcD3Fix.download(f1.data(), nfix, stream);
        if (!pbcFixFinish(stream, I.dPbcD3Fix2.ptr, nat, false, f2.data(), nullptr)) return false;
        if (want_virial && cudaMemcpy(f2.data() + 3 * nat, I.dPbcD3Fix2.ptr + 3 * nat, sizeof(double) * 9,
                                      cudaMemcpyDeviceToHost) != cudaSuccess)
            return false;
        *energy_out = f1[3 * nat + 9];
        if (need_gradient)
            for (int k = 0; k < 3 * nat; ++k) grad_out[k] = f1[k] + f2[k];
        if (want_virial)
            for (int k = 0; k < 9; ++k) vir9_out[k] = f1[3 * nat + k] + f2[3 * nat + k];
        I.profMark("PBC: D3 dispersion");
    } catch (...) {
        return false;
    }
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB H5): periodic D4 pair energy, gradient, dE/dCN, dE/dq and virial
// (kernel k_d4_pairs_pbc) with the reference C6 cache that beginDispersion keeps on the device.
bool XtbGpuContext::d4PairsPeriodic(int nat, const int* Z, const int* nref, const double* sq_r4r2,
                                    const double* xyz_bohr, const double* W, const double* dWq, const double* dWc,
                                    double s6, double s8, double a1, double a2, const double* cell_L, int ntrans,
                                    const double* trans, double cut2, bool want_virial, double* energy_out,
                                    double* grad_out, double* dEdcn_out, double* dEdq_out, double* vir9_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || ntrans <= 0 || !I.d4_c6_uploaded || I.dD4C6Flat.empty() || !Z || !nref || !sq_r4r2
        || !xyz_bohr || !W || !dWq || !dWc || !cell_L || !trans || !energy_out || !grad_out || !dEdcn_out || !dEdq_out
        || (want_virial && !vir9_out))
        return false;
    cudaStream_t stream = I.stream;
    const int MR = Impl::D4_MAX_REF;
    const int nfix = 5 * nat + 10;
    try {
        I.profStart();
        I.dPbcD4pZ.upload(Z, nat, stream);
        I.dPbcD4pNref.upload(nref, nat, stream);
        I.dPbcD4pSq.upload(sq_r4r2, nat, stream);
        I.dPbcXyz.upload(xyz_bohr, 3 * nat, stream);
        I.dPbcD4pW.upload(W, nat * MR, stream);
        I.dPbcD4pWq.upload(dWq, nat * MR, stream);
        I.dPbcD4pWc.upload(dWc, nat * MR, stream);
        { const std::vector<double> near = pbcReachable(trans, ntrans, cell_L, cut2); I.dPbcD4pTr.upload(near.data(), 3 * ntrans, stream); }
        I.dPbcD4pFix.ensure(nfix);
        if (cudaMemsetAsync(I.dPbcD4pFix.ptr, 0, sizeof(double) * nfix, stream) != cudaSuccess) return false;
        const dim3 blk(16, 16);
        const dim3 grd((nat + 15) / 16, (nat + 15) / 16);
        if (want_virial)
            k_d4_pairs_pbc<true><<<grd, blk, 0, stream>>>(nat, 118, MR, I.dPbcD4pZ.ptr, I.dPbcD4pNref.ptr,
                I.dD4C6Flat.ptr, I.dPbcD4pW.ptr, I.dPbcD4pWq.ptr, I.dPbcD4pWc.ptr, I.dPbcD4pSq.ptr, I.dPbcXyz.ptr, s6, s8,
                a1, a2, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcD4pTr.ptr, cut2, I.dPbcD4pFix.ptr);
        else
            k_d4_pairs_pbc<false><<<grd, blk, 0, stream>>>(nat, 118, MR, I.dPbcD4pZ.ptr, I.dPbcD4pNref.ptr,
                I.dD4C6Flat.ptr, I.dPbcD4pW.ptr, I.dPbcD4pWq.ptr, I.dPbcD4pWc.ptr, I.dPbcD4pSq.ptr, I.dPbcXyz.ptr, s6, s8,
                a1, a2, cell_L[0], cell_L[1], cell_L[2], ntrans, I.dPbcD4pTr.ptr, cut2, I.dPbcD4pFix.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        k_grad_fix_to_double<<<(nfix + 255) / 256, 256, 0, stream>>>(nfix, I.dPbcD4pFix.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
        std::vector<double> f(nfix);
        I.dPbcD4pFix.download(f.data(), nfix, stream);
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
        int fix_bad = 0;
        if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
        if (fix_bad) {
            const int zero = 0;
            cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
            return false;
        }
        for (int k = 0; k < 3 * nat; ++k) grad_out[k] = f[k];
        if (want_virial)
            for (int k = 0; k < 9; ++k) vir9_out[k] = f[3 * nat + k];
        *energy_out = f[3 * nat + 9];
        for (int a = 0; a < nat; ++a) {
            dEdcn_out[a] = f[3 * nat + 10 + a];
            dEdq_out[a] = f[4 * nat + 10 + a];
        }
        I.profMark("PBC: D4 pairs");
    } catch (...) {
        return false;
    }
    return true;
}

bool XtbGpuContext::d3DispersionDevice(int nat, const int* Z, const double* xyz_ang, int nt, const int* atom_type,
                                       const double* c6tab, const double* r6tab, const int* nref_tab,
                                       const double* refcn_tab, const double* rcov_ang, int nrcov,
                                       double s6, double s8, double a1, double a2, double k1, double k2,
                                       double cn_cut_ang, double bohr_per_ang, double fold_unit,
                                       bool need_gradient, double* energy_out, double* grad_out)
{
    Impl& I = *m_impl;
    if (!ok() || nat <= 0 || nt <= 0 || !Z || !xyz_ang || !atom_type || !c6tab || !r6tab || !nref_tab
        || !refcn_tab || !rcov_ang || !energy_out || (need_gradient && !grad_out))
        return false;
    cudaStream_t stream = I.stream;
    try {
        I.dD3Z.ensure(nat); I.dD3Type.ensure(nat); I.dD3Xyz.ensure(3 * nat);
        I.dD3Cn.ensure(nat); I.dD3Gw.ensure(nat * D3_MR); I.dD3Dgw.ensure(nat * D3_MR);
        I.dD3Eat.ensure(nat); I.dD3Grad.ensure(3 * nat); I.dD3Dcn.ensure(nat);
        I.dD3C6.ensure(nt * nt * D3_MR * D3_MR); I.dD3R6.ensure(nt * nt);
        I.dD3Nref.ensure(D3_ME); I.dD3Refcn.ensure(D3_ME * D3_MR); I.dD3Rcov.ensure(nrcov);
    } catch (...) {
        I.last_error = "device allocation for the GFN1 D3 dispersion failed";
        return false;
    }
    I.dD3Z.upload(Z, nat, stream);
    I.dD3Type.upload(atom_type, nat, stream);
    I.dD3Xyz.upload(xyz_ang, 3 * nat, stream);
    I.dD3C6.upload(c6tab, nt * nt * D3_MR * D3_MR, stream);
    I.dD3R6.upload(r6tab, nt * nt, stream);
    I.dD3Nref.upload(nref_tab, D3_ME, stream);
    I.dD3Refcn.upload(refcn_tab, D3_ME * D3_MR, stream);
    I.dD3Rcov.upload(rcov_ang, nrcov, stream);
    const int b = 128, g = (nat + b - 1) / b;
    const unsigned gl = static_cast<unsigned>((static_cast<long long>(GATHER_LANES) * nat + b - 1) / b);
    I.profStart();
    k_d3_cn<<<gl, b, 0, stream>>>(nat, I.dD3Z.ptr, I.dD3Xyz.ptr, I.dD3Rcov.ptr, nrcov, k1, k2, cn_cut_ang, I.dD3Cn.ptr);
    k_d3_weights<<<g, b, 0, stream>>>(nat, I.dD3Z.ptr, I.dD3Cn.ptr, I.dD3Nref.ptr, I.dD3Refcn.ptr,
                                      I.dD3Gw.ptr, I.dD3Dgw.ptr);
    k_d3_pairs<<<gl, b, 0, stream>>>(nat, nt, I.dD3Z.ptr, I.dD3Type.ptr, I.dD3Nref.ptr, I.dD3Xyz.ptr,
                                    I.dD3Gw.ptr, I.dD3Dgw.ptr, I.dD3C6.ptr, I.dD3R6.ptr, s6, s8, a1, a2,
                                    bohr_per_ang, need_gradient ? 1 : 0,
                                    I.dD3Eat.ptr, I.dD3Grad.ptr, I.dD3Dcn.ptr);
    if (need_gradient)
        k_d3_cn_fold<<<gl, b, 0, stream>>>(nat, I.dD3Z.ptr, I.dD3Xyz.ptr, I.dD3Dcn.ptr, I.dD3Rcov.ptr, nrcov,
                                          k1, k2, fold_unit, cn_cut_ang, I.dD3Grad.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    std::vector<double> e(nat);
    I.dD3Eat.download(e.data(), nat, stream);
    if (need_gradient) I.dD3Grad.download(grad_out, 3 * nat, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    double E = 0.0;
    for (int a = 0; a < nat; ++a) E += e[a];
    I.profMark("dispersion: D3");
    *energy_out = 0.5 * E;   // every pair is gathered from both of its atoms
    return true;
}

/* ====================================================================== *
 *  Stage 6 (S6.2b): device rebuild of the per-atom D4 reference weights W/dWq
 *  from the SCF charges (k_d4_build_refw). beginDispersionWeights uploads the
 *  q-independent reference tables once per geometry; dispersionBuildRefW (test
 *  entry) uploads a frozen q and downloads W/dWq. The device-driven loop (S6.5)
 *  launches k_d4_build_refw directly on the resident charges + dD4W/dD4dWq.
 * ====================================================================== */
bool XtbGpuContext::beginDispersionWeights(int nat, const double* cn, const double* gi,
                                           const double* zeff, const double* refcn,
                                           const double* refcovcn, const double* refq,
                                           const int* nref)
{
    if (!ok() || nat <= 0 || !cn || !gi || !zeff || !refcn || !refcovcn || !refq || !nref)
        return false;
    cudaStream_t stream = m_impl->stream;
    const int MR = Impl::D4_MAX_REF;
    try {
        m_impl->dD4Cn.ensure(nat);
        m_impl->dD4Gi.ensure(nat);
        m_impl->dD4Zeff.ensure(nat);
        m_impl->dD4Nref.ensure(nat);
        m_impl->dD4Refcn.ensure(nat * MR);
        m_impl->dD4Refcovcn.ensure(nat * MR);
        m_impl->dD4Refq.ensure(nat * MR);
        m_impl->dD4W.ensure(nat * MR);
        m_impl->dD4dWq.ensure(nat * MR);
    } catch (...) {
        return false;
    }
    m_impl->dD4Cn.upload(cn, nat, stream);
    m_impl->dD4Gi.upload(gi, nat, stream);
    m_impl->dD4Zeff.upload(zeff, nat, stream);
    m_impl->dD4Nref.upload(nref, nat, stream);
    m_impl->dD4Refcn.upload(refcn, nat * MR, stream);
    m_impl->dD4Refcovcn.upload(refcovcn, nat * MR, stream);
    m_impl->dD4Refq.upload(refq, nat * MR, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::dispersionBuildRefW(int nat, const double* q, double* W_out, double* dWq_out)
{
    if (!ok() || nat <= 0 || !q || m_impl->dD4Cn.empty()) return false;
    cudaStream_t stream = m_impl->stream;
    const int MR = Impl::D4_MAX_REF;
    m_impl->dQat.ensure(nat);
    m_impl->dQat.upload(q, nat, stream);
    const int b = 128;
    k_d4_build_refw<<<(nat + b - 1) / b, b, 0, stream>>>(
        nat, MR, m_impl->dQat.ptr, m_impl->dD4Cn.ptr, m_impl->dD4Gi.ptr,
        m_impl->dD4Zeff.ptr, m_impl->dD4Nref.ptr, m_impl->dD4Refcn.ptr,
        m_impl->dD4Refcovcn.ptr, m_impl->dD4Refq.ptr,
        m_impl->dD4W.ptr, m_impl->dD4dWq.ptr, nullptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (W_out)   m_impl->dD4W.download(W_out, nat * MR, stream);
    if (dWq_out) m_impl->dD4dWq.download(dWq_out, nat * MR, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

/* ====================================================================== *
 *  Stage 6 (S6.3): device SCC energy from the resident OUTPUT charges/moments.
 *  E_coulomb = ½ q_shᵀ γ q_sh (cuBLAS gemv+dot on the resident dGamma/dQsh);
 *  E_third = Σ q_sh³·Γ_s/3 (GFN2 shell, dGamma3) and E_multipole (SD/DD/SQ +
 *  on-site) via block reductions. The band energy stays Σ P⊙H0 (residentDensity).
 *  Requires the resident dQsh (residentShellCharges) + dQat (residentAtomicCharges)
 *  + dDpAt/dQpAt (residentMultipoleMoments) + dGamma/dGamma3/amat (Stage 3/5).
 * ====================================================================== */
bool XtbGpuContext::sccEnergy(int nat, int nsh, double* e_coulomb, double* e_third,
                              double* e_multipole)
{
    if (!ok() || nat <= 0 || nsh <= 0 || m_impl->dGamma.empty() || m_impl->dQsh.empty())
        return false;
    cudaStream_t stream = m_impl->stream;
    const double one = 1.0, zero = 0.0;

    // E_coulomb = ½ q_shᵀ (γ q_sh).
    m_impl->dEScratch.ensure(nsh);
    if (cublasDgemv(m_impl->cublas, CUBLAS_OP_N, nsh, nsh, &one, m_impl->dGamma.ptr, nsh,
                    m_impl->dQsh.ptr, 1, &zero, m_impl->dEScratch.ptr, 1) != CUBLAS_STATUS_SUCCESS)
        return false;
    double ec = 0.0;
    if (cublasDdot(m_impl->cublas, nsh, m_impl->dQsh.ptr, 1, m_impl->dEScratch.ptr, 1, &ec)
        != CUBLAS_STATUS_SUCCESS)
        return false;

    // E_third (GFN2 shell) + E_multipole via reductions into dESca[0..1].
    m_impl->dESca.ensure(2);
    m_impl->dEPart3.ensure(nsh / 128 + 64);                // one partial per block (256 threads)
    m_impl->dEPartM.ensure(nat / 2 + 64);                  // otf_w: 32 lanes per atom, 128 threads per block -> nat / 4 blocks
    if (cudaMemsetAsync(m_impl->dESca.ptr, 0, sizeof(double) * 2, stream) != cudaSuccess)
        return false;
    const int block = 256;
    int e3_blocks = 0, em_blocks = 0;   // blocks that wrote a partial (the sums below read exactly these)
    if (m_impl->loop_gfn1 && e_third) {
        // GFN1: atom-resolved, E3 = sum_A Gamma_A q_A^3 / 3 over the output atomic charges.
        const int grid = (nat + block - 1) / block;
        e3_blocks = grid;
        k_energy_third_order_shell<<<grid, block, block * sizeof(double), stream>>>(
            nat, m_impl->dQat.ptr, m_impl->dGamma3At.ptr, m_impl->dEPart3.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    } else if (m_impl->dGamma3.n >= nsh && e_third) {
        const int grid = (nsh + block - 1) / block;
        e3_blocks = grid;
        k_energy_third_order_shell<<<grid, block, block * sizeof(double), stream>>>(
            nsh, m_impl->dQsh.ptr, m_impl->dGamma3.ptr, m_impl->dEPart3.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    if (m_impl->loop_gfn1) {
        // no multipole terms in GFN1
    } else if (m_impl->mpShort() && e_multipole) {
        try { m_impl->dEPartM.ensure(nat); } catch (...) { return false; }
        em_blocks = nat;
        k_energy_multipole_short<<<static_cast<unsigned>((32LL * nat + 127) / 128), 128, 0, stream>>>(
            nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr,
            m_impl->dDpAt.ptr, m_impl->dQpAt.ptr, m_impl->dQat.ptr, m_impl->dEPartM.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    } else if (m_impl->mp_otf && e_multipole) {
        if (m_impl->thread_per_atom) {
            const int grid = (nat + block - 1) / block;
            em_blocks = grid;
            k_energy_multipole_otf<<<grid, block, block * sizeof(double), stream>>>(
                nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, m_impl->mp_dmp3, m_impl->mp_dmp5,
                m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dDpAt.ptr, m_impl->dQpAt.ptr,
                m_impl->dQat.ptr, m_impl->dEPartM.ptr);
        } else {
            const int wb = 128;                              // 4 atoms (warps) per block
            const long long threads = 32LL * nat;
            em_blocks = static_cast<int>((threads + wb - 1) / wb);
            k_energy_multipole_otf_w<<<static_cast<unsigned>((threads + wb - 1) / wb), wb,
                                       (wb / 32) * sizeof(double), stream>>>(
                nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, m_impl->mp_dmp3, m_impl->mp_dmp5,
                m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dDpAt.ptr, m_impl->dQpAt.ptr,
                m_impl->dQat.ptr, m_impl->dEPartM.ptr);
        }
        if (cudaGetLastError() != cudaSuccess) return false;
    } else if (m_impl->pot_pbc && !m_impl->dMpAmatSD.empty() && e_multipole) {   // R3: periodic, warp per atom
        try { m_impl->dEPartM.ensure(nat); } catch (...) { return false; }
        em_blocks = nat;
        const long long threads = 32LL * nat;
        k_energy_multipole_cw<<<static_cast<unsigned>((threads + 127) / 128), 128, 0, stream>>>(
            nat, m_impl->dMpAmatSD.ptr, m_impl->dMpAmatDD.ptr, m_impl->dMpAmatSQ.ptr,
            m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dDpAt.ptr, m_impl->dQpAt.ptr,
            m_impl->dQat.ptr, m_impl->dEPartM.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    } else if (!m_impl->dMpAmatSD.empty() && e_multipole) {
        const int grid = (nat + block - 1) / block;
        em_blocks = grid;
        k_energy_multipole<<<grid, block, block * sizeof(double), stream>>>(
            nat, m_impl->dMpAmatSD.ptr, m_impl->dMpAmatDD.ptr, m_impl->dMpAmatSQ.ptr,
            m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dDpAt.ptr, m_impl->dQpAt.ptr,
            m_impl->dQat.ptr, m_impl->dEPartM.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    // Fixed-order sums of the block partials (the energy kernels used to atomicAdd them in launch order).
    k_sum_part<<<1, 1, 0, stream>>>(e3_blocks, m_impl->dEPart3.ptr, m_impl->dESca.ptr + 0);
    k_sum_part<<<1, 1, 0, stream>>>(em_blocks, m_impl->dEPartM.ptr, m_impl->dESca.ptr + 1);
    double esca[2] = {0.0, 0.0};
    m_impl->dESca.download(esca, 2, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    if (e_coulomb)   *e_coulomb   = 0.5 * ec;
    if (e_third)     *e_third     = esca[0];
    if (e_multipole) *e_multipole = esca[1];
    return true;
}

/* ====================================================================== *
 *  Stage 6 (S6.4): device Broyden mixer (port of BroydenMixer::update). The
 *  vector ops + the M dot products (Gram via cuBLAS gemv/gemm) + the tiny M×M
 *  regularised solve all run on the device; the history + vin_last/F_last stay
 *  resident, so the mixed SCC vector never leaves the GPU in the fused loop.
 * ====================================================================== */
bool XtbGpuContext::broydenBegin(int N, double alpha, int max_hist, double w0)
{
    if (!ok() || N <= 0 || max_hist <= 0 || max_hist > 20) return false;
    try {
        m_impl->dBroyVin.ensure(N); m_impl->dBroyVout.ensure(N); m_impl->dBroyVnext.ensure(N);
        m_impl->dBroyF.ensure(N); m_impl->dBroyFLast.ensure(N);
        m_impl->dBroyVinLast.ensure(N); m_impl->dBroyDFtmp.ensure(N);
        m_impl->dBroyDFmat.ensure(N * max_hist); m_impl->dBroyUmat.ensure(N * max_hist);
        m_impl->dBroyGram.ensure(max_hist * max_hist);
        m_impl->dBroyC.ensure(max_hist); m_impl->dBroyGamma.ensure(max_hist);
    } catch (...) {
        return false;
    }
    m_impl->broyden_N = N; m_impl->broyden_iter = 0; m_impl->broyden_push = 0;
    m_impl->broyden_maxhist = max_hist; m_impl->broyden_alpha = alpha; m_impl->broyden_w0 = w0;
    // Claude Generated (Oct 2026): a new SCF starts without M; the blocks stay resident (pc_tag).
    m_impl->broyden_step = 0;
    m_impl->pc_active = false;
    m_impl->pc_guard = nullptr;
    m_impl->pc_fired_at = -1;
    return true;
}

/* ---- Broyden seed preconditioner (Claude Generated, Oct 2026) ----------- */
bool XtbGpuContext::broydenSetPreconditioner(const BroydenPrecond* pc, unsigned long long tag,
                                             BroydenGuard guard, bool keep, bool best)
{
    if (!ok() || tag == 0) return false;
    Impl& I = *m_impl;
    I.last_error.clear();
    I.pc_active = false;
    const int N = I.broyden_N;
    if (N <= 0) { I.last_error = "device Broyden not initialised"; return false; }
    if (pc) {
        if (pc->N != N || pc->nblocks < 0 || !pc->fallback
            || (pc->nblocks > 0 && (!pc->idx_off || !pc->idx || !pc->b_off || !pc->B))) {
            I.last_error = "preconditioner size does not match the device Broyden vector";
            return false;
        }
        // The gathered block vector lives in shared memory (48 KB without opt-in): 6144 doubles.
        if (pc->max_dim > 6144) {
            I.last_error = "a fragment block exceeds 6144 SCC entries (shared-memory limit of the device kernel)";
            return false;
        }
        I.pc_tag = 0;   // invalid until the upload below completed
        try {
            const int nidx = pc->nblocks > 0 ? pc->idx_off[pc->nblocks] : 0;
            const int nB = pc->nblocks > 0 ? pc->b_off[pc->nblocks] : 0;
            I.dPcFb.upload(pc->fallback, N);
            if (pc->nblocks > 0) {
                I.dPcIoff.upload(pc->idx_off, pc->nblocks + 1);
                I.dPcBoff.upload(pc->b_off, pc->nblocks + 1);
                I.dPcIdx.upload(pc->idx, nidx);
                I.dPcB.upload(pc->B, nB);
            }
        } catch (const std::exception& e) {
            I.last_error = std::string("preconditioner upload failed: ") + e.what();
            return false;
        }
        I.pc_N = N; I.pc_nblocks = pc->nblocks; I.pc_maxdim = pc->max_dim;
        I.pc_tag = tag;
    } else if (I.pc_tag != tag || I.pc_N != N) {
        I.last_error = "no resident preconditioner with this tag";
        return false;
    }
    try {
        I.dPcTmp.ensure(N); I.dPcXbest.ensure(N); I.dPcFbest.ensure(N);
    } catch (const std::exception& e) {
        I.last_error = std::string("preconditioner scratch allocation failed: ") + e.what();
        return false;
    }
    I.pc_guard = std::move(guard);
    I.pc_keep = keep; I.pc_best = best;
    I.pc_fired_at = -1;
    I.pc_active = true;
    return true;
}

unsigned long long XtbGpuContext::broydenPreconditionerTag() const { return m_impl ? m_impl->pc_tag : 0; }
bool XtbGpuContext::broydenPreconditionerActive() const { return m_impl && m_impl->pc_active; }
int XtbGpuContext::broydenGuardFiredAt() const { return m_impl ? m_impl->pc_fired_at : -1; }

bool XtbGpuContext::multiGpuScfSplit(int nao) const
{
    if (!m_impl) return false;
    const Impl& I = *m_impl;
    return (I.dist_devices.size() > 1 && nao >= I.dist_min_nao)
        || (!I.dens_devices.empty() && nao >= I.dens_min_nao);
}

bool XtbGpuContext::applyBroydenPreconditioner(const double* src, double* dst)
{
    Impl& I = *m_impl;
    cudaStream_t stream = I.stream;
    const int N = I.pc_N;
    const int b1 = 256;
    k_pc_diag<<<(N + b1 - 1) / b1, b1, 0, stream>>>(dst, I.dPcFb.ptr, src, N);
    if (I.pc_nblocks > 0) {
        const size_t smem = sizeof(double) * static_cast<size_t>(std::max(1, I.pc_maxdim));
        k_pc_blocks<<<I.pc_nblocks, 128, smem, stream>>>(dst, src, I.dPcB.ptr, I.dPcBoff.ptr,
                                                         I.dPcIoff.ptr, I.dPcIdx.ptr);
    }
    return cudaGetLastError() == cudaSuccess;
}

bool XtbGpuContext::dropBroydenPreconditioner(bool keep)
{
    Impl& I = *m_impl;
    if (!I.pc_active) return true;
    const int N = I.broyden_N;
    if (keep) {
        // Rewrite the stored u_k to the scalar form; the column order of the ring is irrelevant.
        const int M = (I.broyden_push < I.broyden_maxhist) ? I.broyden_push : I.broyden_maxhist;
        const int b1 = 256, grid = (N + b1 - 1) / b1;
        for (int k = 0; k < M; ++k) {
            double* df = I.dBroyDFmat.ptr + static_cast<size_t>(k) * N;
            double* u = I.dBroyUmat.ptr + static_cast<size_t>(k) * N;
            if (!applyBroydenPreconditioner(df, I.dPcTmp.ptr)) return false;
            k_broyden_u_unprecond<<<grid, b1, 0, I.stream>>>(u, df, I.dPcTmp.ptr, I.broyden_alpha, N);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
    } else {
        // BroydenMixer::reset() before update(): the update in progress becomes the first one.
        I.broyden_iter = 1;
        I.broyden_push = 0;
    }
    I.pc_active = false;
    return true;
}

// Device-pointer core (resident loop + the test wrapper). dvin/dvout/dvnext are
// device pointers of length broyden_N. Queues all work on the stream; the only
// host sync is the cuBLAS nrm2 (the norm<1e-14 branch decision). Claude Generated.
bool XtbGpuContext::runBroydenUpdate(const double* dvin, const double* dvout, double* dvnext)
{
    if (m_impl->broyden_N <= 0) return false;
    cudaStream_t stream = m_impl->stream;
    const int N = m_impl->broyden_N;
    const int maxh = m_impl->broyden_maxhist;
    const double alpha = m_impl->broyden_alpha;
    const size_t bytesN = sizeof(double) * static_cast<size_t>(N);
    const int b1 = 256;
    const int grid = (N + b1 - 1) / b1;

    // F = vout − vin.
    k_vec_sub<<<grid, b1, 0, stream>>>(m_impl->dBroyF.ptr, dvout, dvin, N);
    if (cudaGetLastError() != cudaSuccess) return false;
    ++m_impl->broyden_iter;
    const int step = m_impl->broyden_step++;

    // Claude Generated (Oct 2026): preconditioner guard on ||F||_2 (host rule, one scalar back).
    // Without M (default) none of this runs and the update below is the unchanged scalar path.
    const double one_pc = 1.0;
    const double* vin_eff = dvin;   // x_best after a guard hit with "best"
    if (m_impl->pc_active && m_impl->pc_guard) {
        double fnorm = 0.0;
        if (cublasDnrm2(m_impl->cublas, N, m_impl->dBroyF.ptr, 1, &fnorm) != CUBLAS_STATUS_SUCCESS)
            return false;
        bool store_best = false;
        const bool hit = m_impl->pc_guard(step, fnorm, &store_best);
        if (store_best) {
            cudaMemcpyAsync(m_impl->dPcXbest.ptr, dvin, bytesN, cudaMemcpyDeviceToDevice, stream);
            cudaMemcpyAsync(m_impl->dPcFbest.ptr, m_impl->dBroyF.ptr, bytesN, cudaMemcpyDeviceToDevice, stream);
        }
        if (hit) {
            m_impl->pc_fired_at = step;
            if (!dropBroydenPreconditioner(m_impl->pc_keep)) return false;
            if (m_impl->pc_best) {
                vin_eff = m_impl->dPcXbest.ptr;
                cudaMemcpyAsync(m_impl->dBroyF.ptr, m_impl->dPcFbest.ptr, bytesN, cudaMemcpyDeviceToDevice, stream);
            }
        }
    }
    const bool pc = m_impl->pc_active;
    // vnext += M F (preconditioned seed; replaces the daxpy with alpha).
    auto add_MF = [&]() -> bool {
        if (!applyBroydenPreconditioner(m_impl->dBroyF.ptr, m_impl->dPcTmp.ptr)) return false;
        return cublasDaxpy(m_impl->cublas, N, &one_pc, m_impl->dPcTmp.ptr, 1, dvnext, 1) == CUBLAS_STATUS_SUCCESS;
    };

    auto linear_step = [&]() -> bool {
        // vnext = vin + alpha·F (or vin + M·F); store vin_last, F_last.
        if (cudaMemcpyAsync(dvnext, vin_eff, bytesN, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
            return false;
        if (pc) {
            if (!add_MF()) return false;
        } else if (cublasDaxpy(m_impl->cublas, N, &alpha, m_impl->dBroyF.ptr, 1, dvnext, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
        cudaMemcpyAsync(m_impl->dBroyVinLast.ptr, vin_eff, bytesN, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(m_impl->dBroyFLast.ptr, m_impl->dBroyF.ptr, bytesN, cudaMemcpyDeviceToDevice, stream);
        return true;
    };

    if (m_impl->broyden_iter == 1)
        return linear_step();

    // dFraw = F − F_last; norm = ‖dFraw‖.
    k_vec_sub<<<grid, b1, 0, stream>>>(m_impl->dBroyDFtmp.ptr, m_impl->dBroyF.ptr, m_impl->dBroyFLast.ptr, N);
    if (cudaGetLastError() != cudaSuccess) return false;
    double norm = 0.0;
    if (cublasDnrm2(m_impl->cublas, N, m_impl->dBroyDFtmp.ptr, 1, &norm) != CUBLAS_STATUS_SUCCESS)
        return false;
    if (norm < 1.0e-14)
        return linear_step();

    const double inv_norm = 1.0 / norm;
    const int slot = m_impl->broyden_push % maxh;
    k_broyden_dfu<<<grid, b1, 0, stream>>>(
        m_impl->dBroyDFmat.ptr + static_cast<size_t>(slot) * N,
        m_impl->dBroyUmat.ptr + static_cast<size_t>(slot) * N,
        m_impl->dBroyDFtmp.ptr, vin_eff, m_impl->dBroyVinLast.ptr, alpha, inv_norm, N);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (pc) {   // u = M dF + dx/|dF| overwrites the scalar u of k_broyden_dfu (Oct 2026)
        if (!applyBroydenPreconditioner(m_impl->dBroyDFmat.ptr + static_cast<size_t>(slot) * N,
                                        m_impl->dPcTmp.ptr))
            return false;
        k_broyden_u_pc<<<grid, b1, 0, stream>>>(m_impl->dBroyUmat.ptr + static_cast<size_t>(slot) * N,
                                                m_impl->dPcTmp.ptr, vin_eff, m_impl->dBroyVinLast.ptr,
                                                inv_norm, N);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    ++m_impl->broyden_push;
    const int M = (m_impl->broyden_push < maxh) ? m_impl->broyden_push : maxh;

    // c = DFmatᵀ·F  (length M);  a = DFmatᵀ·DFmat  (M×M, col-major).
    const double one = 1.0, zero = 0.0, neg = -1.0;
    if (cublasDgemv(m_impl->cublas, CUBLAS_OP_T, N, M, &one, m_impl->dBroyDFmat.ptr, N,
                    m_impl->dBroyF.ptr, 1, &zero, m_impl->dBroyC.ptr, 1) != CUBLAS_STATUS_SUCCESS)
        return false;
    if (cublasDgemm(m_impl->cublas, CUBLAS_OP_T, CUBLAS_OP_N, M, M, N, &one,
                    m_impl->dBroyDFmat.ptr, N, m_impl->dBroyDFmat.ptr, N, &zero,
                    m_impl->dBroyGram.ptr, M) != CUBLAS_STATUS_SUCCESS)
        return false;
    // (w0²I + a)·gamma = c  (one thread, M ≤ 20).
    const double reg = m_impl->broyden_w0 * m_impl->broyden_w0;
    k_broyden_solve<<<1, 1, 0, stream>>>(M, m_impl->dBroyGram.ptr, m_impl->dBroyC.ptr, reg,
                                         m_impl->dBroyGamma.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    // vnext = vin + alpha·F − Umat·gamma  (vin + M·F − Umat·gamma with the preconditioner).
    if (cudaMemcpyAsync(dvnext, vin_eff, bytesN, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    if (pc) {
        if (!add_MF()) return false;
    } else if (cublasDaxpy(m_impl->cublas, N, &alpha, m_impl->dBroyF.ptr, 1, dvnext, 1) != CUBLAS_STATUS_SUCCESS)
        return false;
    if (cublasDgemv(m_impl->cublas, CUBLAS_OP_N, N, M, &neg, m_impl->dBroyUmat.ptr, N,
                    m_impl->dBroyGamma.ptr, 1, &one, dvnext, 1) != CUBLAS_STATUS_SUCCESS)
        return false;
    // store vin_last = vin, F_last = F.
    cudaMemcpyAsync(m_impl->dBroyVinLast.ptr, vin_eff, bytesN, cudaMemcpyDeviceToDevice, stream);
    cudaMemcpyAsync(m_impl->dBroyFLast.ptr, m_impl->dBroyF.ptr, bytesN, cudaMemcpyDeviceToDevice, stream);
    return true;
}

// Component-test entry: upload vin/vout, run the device update, download vnext.
bool XtbGpuContext::broydenUpdate(int N, const double* vin, const double* vout, double* vnext)
{
    if (!ok() || N != m_impl->broyden_N || !vin || !vout || !vnext) return false;
    cudaStream_t stream = m_impl->stream;
    m_impl->dBroyVin.upload(vin, N, stream);
    m_impl->dBroyVout.upload(vout, N, stream);
    if (!runBroydenUpdate(m_impl->dBroyVin.ptr, m_impl->dBroyVout.ptr, m_impl->dBroyVnext.ptr))
        return false;
    m_impl->dBroyVnext.download(vnext, N, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

/* ====================================================================== *
 *  Stage 6 (S6.5): fully device-resident GFN2 SCF loop (host polls only O(1)).
 *  beginResidentLoop uploads the initial SCC guess + the EEQ-guess q_at once and
 *  sets up the device Broyden; residentScfStep runs ONE fused iteration —
 *    D4 refw(q_at) → potential build + Fock + eigensolve → occupation → density →
 *    q_sh/q_at/moments → SCC energy → Broyden mix → unpack (next input) —
 *  entirely on the device, returning only dq + the 4 energy scalars. The eps /
 *  occ / pop_ao / moments / q_sh never cross the bus. residentLoopCharges
 *  downloads the converged charges into the host wavefunction once at the end, so
 *  the existing post-SCF energy + gradient path runs unchanged. Claude Generated.
 * ====================================================================== */
bool XtbGpuContext::beginResidentLoop(int nsh, int nat, int nao, double Tele, double n_elec,
                                      int nocc_pairs, const double* q_sh0, const double* dp_at0,
                                      const double* qp_at0, const double* q_at0,
                                      const double* n0_sh, const double* n0_at,
                                      double alpha, int max_hist, double w0)
{
    if (!ok() || nsh <= 0 || nat <= 0 || nao <= 0 || nao != m_impl->resident_n
        || m_impl->pot_nsh != nsh || m_impl->resident_nat != nat
        || !q_sh0 || !dp_at0 || !qp_at0 || !q_at0 || !n0_sh || !n0_at)
        return false;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dQat.ensure(nat); m_impl->dQsh.ensure(nsh);
        m_impl->dN0sh.ensure(nsh); m_impl->dN0at.ensure(nat);
        m_impl->dDq.ensure(1); m_impl->dDqSq.ensure(1);
        m_impl->dOccMu.ensure(1); m_impl->dOccNcol.ensure(1);   // occupied-column count (density)
    } catch (...) {
        return false;
    }
    // Initial mixed SCC input + the EEQ-guess q_at (drives the first D4 weights) +
    // the reference shell/atom occupations (scatter seeds for the q_sh/q_at output).
    m_impl->dPotQsh.upload(q_sh0, nsh, stream);
    m_impl->dInDpAt.upload(dp_at0, 3 * nat, stream);
    m_impl->dInQpAt.upload(qp_at0, 6 * nat, stream);
    m_impl->dQat.upload(q_at0, nat, stream);
    m_impl->dN0sh.upload(n0_sh, nsh, stream);
    m_impl->dN0at.upload(n0_at, nat, stream);
    // Device Broyden over the packed [q_sh; dp_at; qp_at] vector.
    if (!broydenBegin(nsh + 9 * nat, alpha, max_hist, w0)) return false;
    m_impl->loop_nsh = nsh; m_impl->loop_nat = nat; m_impl->loop_nao = nao;
    m_impl->loop_Tele = Tele; m_impl->loop_nelec = n_elec; m_impl->loop_nocc_pairs = nocc_pairs;
    m_impl->loop_open = false; m_impl->loop_nalpha = m_impl->loop_nbeta = 0.0;
    m_impl->loop_gfn1 = false;
    m_impl->last_dq = 1e300;             // a new SCF starts without usable previous eigenvectors
    m_impl->cprev_valid = m_impl->cprev64_valid = false;
    m_impl->pseudo_consecutive = m_impl->pseudo_consecutive64 = 0;
    m_impl->pseudo_taken = m_impl->pseudo_rejected = 0;
#ifdef USE_SYCL
    m_impl->beginCarry();
#endif
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Oct 2026): the fully device-resident loop for GFN1. Same fused iteration as GFN2
// without the D4 weights (GFN1's dispersion is not charge dependent), the multipole potential and the
// atomic moments: the SCC vector is the shell charges alone, v_sh = gamma q_sh, v_at = Gamma_A q_A^2
// (atom-resolved third order, GFN1: coulomb::potential_third_order_atom). gamma3_at is Gamma_A per atom.
bool XtbGpuContext::beginResidentLoopGfn1(int nsh, int nat, int nao, double Tele, double n_elec,
                                          int nocc_pairs, const double* q_sh0, const double* q_at0,
                                          const double* n0_sh, const double* n0_at,
                                          const double* gamma3_at, double alpha, int max_hist, double w0)
{
    if (!ok() || nsh <= 0 || nat <= 0 || nao <= 0 || nao != m_impl->resident_n
        || m_impl->dGamma.empty() || m_impl->basis_nat != nat
        || !q_sh0 || !q_at0 || !n0_sh || !n0_at || !gamma3_at)
        return false;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dQat.ensure(nat); m_impl->dQsh.ensure(nsh);
        m_impl->dN0sh.ensure(nsh); m_impl->dN0at.ensure(nat);
        m_impl->dPotQsh.ensure(nsh); m_impl->dVsh.ensure(nsh); m_impl->dVat.ensure(nat);
        m_impl->dGamma3At.ensure(nat);
        m_impl->dDq.ensure(1); m_impl->dDqSq.ensure(1);
        m_impl->dOccMu.ensure(1); m_impl->dOccNcol.ensure(1);
    } catch (...) {
        m_impl->last_error = "device allocation for the GFN1 resident loop failed";
        return false;
    }
    m_impl->dPotQsh.upload(q_sh0, nsh, stream);
    m_impl->dQat.upload(q_at0, nat, stream);
    m_impl->dN0sh.upload(n0_sh, nsh, stream);
    m_impl->dN0at.upload(n0_at, nat, stream);
    m_impl->dGamma3At.upload(gamma3_at, nat, stream);
    m_impl->pot_nsh = nsh;
    m_impl->pot_pbc = false;      // R5: GFN1 reads no D4 / multipole state
    m_impl->resident_nat = nat;   // the multipole upload (GFN2) is what sets it otherwise
    // No multipole matrices, no solvation: a stale GFN2 upload must not leak into this loop.
    m_impl->solv_active = false;
    if (!broydenBegin(nsh, alpha, max_hist, w0)) return false;
    m_impl->loop_nsh = nsh; m_impl->loop_nat = nat; m_impl->loop_nao = nao;
    m_impl->loop_Tele = Tele; m_impl->loop_nelec = n_elec; m_impl->loop_nocc_pairs = nocc_pairs;
    m_impl->loop_open = false; m_impl->loop_nalpha = m_impl->loop_nbeta = 0.0;
    m_impl->loop_gfn1 = true;
    m_impl->last_dq = 1e300;
    m_impl->cprev_valid = m_impl->cprev64_valid = false;
    m_impl->pseudo_consecutive = m_impl->pseudo_consecutive64 = 0;
    m_impl->pseudo_taken = m_impl->pseudo_rejected = 0;
#ifdef USE_SYCL
    m_impl->beginCarry();
#endif
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::residentScfStep(bool fp32, double* dq_out, double* e_band,
                                    double* e_coulomb, double* e_third, double* e_multipole)
{
    if (!ok() || m_impl->loop_nao <= 0 || !dq_out || !e_band) return false;
    // Claude Generated (Sep 2026): every failure below names itself - the host used to report
    // "GPU resident SCF step failed at iteration N" with no reason. Nested calls may set a more
    // specific message first; fail() only fills an empty one.
    m_impl->last_error.clear();
    auto fail = [&](const char* what) {
        if (m_impl->last_error.empty()) m_impl->last_error = what;
        return false;
    };
    cudaStream_t stream = m_impl->stream;
    const int nsh = m_impl->loop_nsh, nat = m_impl->loop_nat, nao = m_impl->loop_nao;
    const int b = 128;
    m_impl->profStart();
#ifdef USE_SYCL
    if (m_impl->scf_steps == 0) {
        m_impl->split_on = m_impl->splitWanted();
        m_impl->split_first = m_impl->split_on;
        static bool told = false;
        if (Impl::splitCards() > 0 && !m_impl->split_on && !told) {
            told = true;
            fprintf(stderr, "CURCUMA_GPU_SPLIT: not used, %s\n", m_impl->sparse ? "closed-shell molecules without a cell only" : "the molecule is too compact for a pair pattern");
        }
        if (m_impl->split_on && !m_impl->splitBegin(nao)) return fail("split orbitals");
    }
#endif

    const bool g1 = m_impl->loop_gfn1;   // GFN1: shell charges only, no D4 weights, no multipoles
    // 1. D4 reference weights from the current (previous-output) resident q_at.
    if (!g1) {
        k_d4_build_refw<<<(nat + b - 1) / b, b, 0, stream>>>(
            nat, Impl::D4_MAX_REF, m_impl->dQat.ptr, m_impl->dD4Cn.ptr, m_impl->dD4Gi.ptr,
            m_impl->dD4Zeff.ptr, m_impl->dD4Nref.ptr, m_impl->dD4Refcn.ptr,
            m_impl->dD4Refcovcn.ptr, m_impl->dD4Refq.ptr, m_impl->dD4W.ptr, m_impl->dD4dWq.ptr, nullptr);
        if (cudaGetLastError() != cudaSuccess) return fail("D4 reference-weight kernel failed");
        m_impl->profMark("scf: D4 reference weights");
    }

    // 2. Potential build (overwrites dQat with the input-derived q_at) + Fock +
    //    eigensolve; eps stays resident (no download).
    m_impl->in_resident_step = true;
    const bool solved = g1 ? buildDevicePotentialAndSolveGfn1(nao, fp32, /*n_eig=*/0, /*eps_out=*/nullptr,
                                                               /*download_eps=*/false)
                           : buildDevicePotentialAndSolve(nao, fp32, /*n_eig=*/0, /*eps_out=*/nullptr,
                                                          /*download_eps=*/false);
    m_impl->in_resident_step = false;
    if (!solved) return fail("potential build / Fock / eigensolve failed");

    // 3. Occupation on the device (resident eps → resident occ).
    const double kT = m_impl->loop_Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    const int use_fermi = (m_impl->loop_Tele > 0.0) ? 1 : 0;
    const int blk = 256;
    if (m_impl->loop_open) {
        // Open shell: n_alpha / n_beta fillings over the same eigenvectors (setResidentOpenShell).
        try { m_impl->dOccA.ensure(nao); m_impl->dOccB.ensure(nao); } catch (...) { return fail("open-shell occupation buffers"); }
        k_occupations_uhf<<<1, blk, 2 * blk * sizeof(double), stream>>>(
            m_impl->dEps.ptr, m_impl->dOcc.ptr, m_impl->dOccA.ptr, m_impl->dOccB.ptr, nao, kT,
            m_impl->loop_nalpha, m_impl->loop_nbeta, m_impl->dOccNcol.ptr);
    } else {
        k_occupations<<<1, blk, blk * sizeof(double), stream>>>(
            m_impl->dEps.ptr, m_impl->dOcc.ptr, nao, kT, m_impl->loop_nelec,
            m_impl->loop_nocc_pairs, use_fermi, m_impl->dOccMu.ptr, m_impl->dOccNcol.ptr);
    }
    if (cudaGetLastError() != cudaSuccess) return fail("occupation kernel failed");
    // Claude Generated (Sep 2026): build P from the occupied columns only (last column with
    // occ > 1e-12, reported by the kernel), exactly like the CPU density (xtb_scf.cpp,
    // leftCols(ncol)). The dropped columns weigh < 1e-12; the GEMM shrinks from nao^3 to
    // nao^2 * ncol (polymer: 26 % of the SCF time was this product over all nao columns).
    int ncol = nao;
    int all_two = 0;
    m_impl->res_occ_all_two = false;
    if (m_impl->dens_compl && !m_impl->loop_open) {   // R3: complement density of the periodic resident loop
        try { m_impl->dOccFlag.ensure(1); } catch (...) { return fail("occupation flag buffer"); }
        k_occ_all_two<<<1, 256, 0, stream>>>(m_impl->dOcc.ptr, m_impl->dOccNcol.ptr, m_impl->dOccFlag.ptr);
        if (cudaGetLastError() != cudaSuccess) return fail("occupation flag kernel failed");
        m_impl->dOccFlag.download(&all_two, 1, stream);
    }
    m_impl->dOccNcol.download(&ncol, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return fail("stream synchronisation after occupations failed");
    if (ncol <= 0 || ncol > nao) ncol = nao;
    m_impl->res_occ_all_two = (all_two == 1);
    m_impl->profMark("scf: occupations");

    // 4. Density + Mulliken-AO over the occupied columns.
#ifdef USE_SYCL
    m_impl->step_fp32 = fp32;
#endif
    if (!residentDensityResident(nao, ncol, e_band)) return fail("density / Mulliken populations failed");
    m_impl->profMark("scf: density P + populations");

    // 5. Output charges/moments from the resident density.
    // q_sh = n0_sh − Σ_{μ∈s} pop_ao; q_at = n0_at − Σ_{μ∈A} pop_ao.
    if (cudaMemcpyAsync(m_impl->dQsh.ptr, m_impl->dN0sh.ptr, sizeof(double) * nsh,
                        cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return fail("shell-charge copy failed");
    m_impl->launchQshFromPop(stream);
    if (cudaMemcpyAsync(m_impl->dQat.ptr, m_impl->dN0at.ptr, sizeof(double) * nat,
                        cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return fail("atomic-charge copy failed");
    m_impl->launchQatFromPop(stream);
    // Atomic multipole moments dp_at/qp_at from the resident density (resident).
    if (!g1 && !multipoleMomentsResident(nao, nat)) return fail("atomic multipole moments failed");
    m_impl->profMark("scf: charges + multipole moments");

    // 6. SCC energy components (resident charges/moments).
    if (!sccEnergy(nat, nsh, e_coulomb, e_third, e_multipole)) return fail("SCC energy failed");
    m_impl->profMark("scf: SCC energy");

    // 8. Broyden: pack input [dPotQsh; dInDpAt; dInQpAt] + output [dQsh; dDpAt; dQpAt],
    //    mix, and unpack the next input back into the resident dPotQsh/dInDpAt/dInQpAt.
    //    GFN1 mixes the shell charges alone.
    if (g1) {
        double* vin = m_impl->dBroyVin.ptr;
        double* vout = m_impl->dBroyVout.ptr;
        cudaMemcpyAsync(vin, m_impl->dPotQsh.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(vout, m_impl->dQsh.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream);
        k_maxabsdiff<<<1, blk, blk * sizeof(double), stream>>>(vout, vin, nsh, m_impl->dDq.ptr);
        if (cudaGetLastError() != cudaSuccess) return fail("convergence (max|dq|) kernel failed");
        m_impl->dDq.download(dq_out, 1, stream);
        k_sumsqdiff<<<1, blk, blk * sizeof(double), stream>>>(vout, vin, nsh, m_impl->dDqSq.ptr);
        if (cudaGetLastError() != cudaSuccess) return fail("convergence (sum dq^2) kernel failed");
        m_impl->dDqSq.download(&m_impl->last_dq_sumsq, 1, stream);
        if (!runBroydenUpdate(vin, vout, m_impl->dBroyVnext.ptr)) return fail("device Broyden update failed");
        cudaMemcpyAsync(m_impl->dPotQsh.ptr, m_impl->dBroyVnext.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream);
    } else
    {
        double* vin = m_impl->dBroyVin.ptr;
        double* vout = m_impl->dBroyVout.ptr;
        const size_t off_dp = static_cast<size_t>(nsh);
        const size_t off_qp = static_cast<size_t>(nsh) + 3 * nat;
        cudaMemcpyAsync(vin, m_impl->dPotQsh.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(vin + off_dp, m_impl->dInDpAt.ptr, sizeof(double) * 3 * nat, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(vin + off_qp, m_impl->dInQpAt.ptr, sizeof(double) * 6 * nat, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(vout, m_impl->dQsh.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(vout + off_dp, m_impl->dDpAt.ptr, sizeof(double) * 3 * nat, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(vout + off_qp, m_impl->dQpAt.ptr, sizeof(double) * 6 * nat, cudaMemcpyDeviceToDevice, stream);
        // 7. Convergence dq = max|x_out - x_in| over the FULL SCC vector the mixer works on: shell charges
        //    AND the atomic dipole/quadrupole moments, like the CPU loop (XTB::Calculation, Known Issue #29).
        //    Until Oct 16, 2026 this was the shell charges alone: for a molecule whose shell charges are
        //    pinned by symmetry (H2, H2+) the loop stopped after 2 iterations with the moments unconverged
        //    (GMTKN55 W4-11/h2 and SIE4x4/h2+_1.0: gradient 0.0020 against 0.0098 Eh/A at the default threshold).
        k_maxabsdiff<<<1, blk, blk * sizeof(double), stream>>>(vout, vin, nsh + 9 * nat, m_impl->dDq.ptr);
        if (cudaGetLastError() != cudaSuccess) return fail("convergence (max|dq|) kernel failed");
        m_impl->dDq.download(dq_out, 1, stream);
        k_sumsqdiff<<<1, blk, blk * sizeof(double), stream>>>(vout, vin, nsh + 9 * nat, m_impl->dDqSq.ptr);
        if (cudaGetLastError() != cudaSuccess) return fail("convergence (sum dq^2) kernel failed");
        m_impl->dDqSq.download(&m_impl->last_dq_sumsq, 1, stream);
        if (!runBroydenUpdate(vin, vout, m_impl->dBroyVnext.ptr)) return fail("device Broyden update failed");
        cudaMemcpyAsync(m_impl->dPotQsh.ptr, m_impl->dBroyVnext.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(m_impl->dInDpAt.ptr, m_impl->dBroyVnext.ptr + off_dp, sizeof(double) * 3 * nat, cudaMemcpyDeviceToDevice, stream);
        cudaMemcpyAsync(m_impl->dInQpAt.ptr, m_impl->dBroyVnext.ptr + off_qp, sizeof(double) * 6 * nat, cudaMemcpyDeviceToDevice, stream);
    }
    m_impl->profMark("scf: dq + Broyden");
    if (cudaStreamSynchronize(stream) != cudaSuccess) return fail("stream synchronisation at end of step failed");
    m_impl->last_dq = *dq_out;   // gates the next step's pseudo-diagonalisation
    return true;
}

double XtbGpuContext::lastDqSumSq() const { return m_impl ? m_impl->last_dq_sumsq : -1.0; }

bool XtbGpuContext::broydenGetState(int& iter, std::vector<double>& x_last, std::vector<double>& f_last,
                                    std::vector<double>& df, std::vector<double>& u)
{
    if (!ok() || m_impl->broyden_N <= 0) return false;
    cudaStream_t stream = m_impl->stream;
    const int N = m_impl->broyden_N, maxh = m_impl->broyden_maxhist, push = m_impl->broyden_push;
    const int M = (push < maxh) ? push : maxh;
    const int first = (push > maxh) ? push % maxh : 0;   // oldest slot of the ring
    iter = m_impl->broyden_iter;
    x_last.assign(N, 0.0); f_last.assign(N, 0.0);
    df.assign(static_cast<size_t>(M) * N, 0.0); u.assign(static_cast<size_t>(M) * N, 0.0);
    if (iter > 0) {
        m_impl->dBroyVinLast.download(x_last.data(), N, stream);
        m_impl->dBroyFLast.download(f_last.data(), N, stream);
    }
    const size_t bytes = sizeof(double) * static_cast<size_t>(N);
    for (int k = 0; k < M; ++k) {
        const size_t slot = static_cast<size_t>((first + k) % maxh) * N;
        if (cudaMemcpyAsync(df.data() + static_cast<size_t>(k) * N, m_impl->dBroyDFmat.ptr + slot, bytes,
                            cudaMemcpyDeviceToHost, stream) != cudaSuccess
            || cudaMemcpyAsync(u.data() + static_cast<size_t>(k) * N, m_impl->dBroyUmat.ptr + slot, bytes,
                               cudaMemcpyDeviceToHost, stream) != cudaSuccess)
            return false;
    }
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::broydenSetState(int iter, int N, int M, const double* x_last, const double* f_last,
                                    const double* df, const double* u)
{
    if (!ok() || N != m_impl->broyden_N || M < 0 || M > m_impl->broyden_maxhist || iter < 1) return false;
    cudaStream_t stream = m_impl->stream;
    m_impl->dBroyVinLast.upload(x_last, N, stream);
    m_impl->dBroyFLast.upload(f_last, N, stream);
    const size_t bytes = sizeof(double) * static_cast<size_t>(M) * N;
    if (M > 0
        && (cudaMemcpyAsync(m_impl->dBroyDFmat.ptr, df, bytes, cudaMemcpyHostToDevice, stream) != cudaSuccess
            || cudaMemcpyAsync(m_impl->dBroyUmat.ptr, u, bytes, cudaMemcpyHostToDevice, stream) != cudaSuccess))
        return false;
    m_impl->broyden_iter = iter;
    m_impl->broyden_push = M;
    m_impl->broyden_step = iter;
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::residentLoopInput(double* q_sh, double* q_at, double* dp_at, double* qp_at)
{
    if (!ok() || m_impl->loop_nao <= 0 || !q_sh || !q_at) return false;
    cudaStream_t stream = m_impl->stream;
    const int nsh = m_impl->loop_nsh, nat = m_impl->loop_nat;
    m_impl->dPotQsh.download(q_sh, nsh, stream);
    m_impl->dQat.download(q_at, nat, stream);
    if (dp_at && !m_impl->loop_gfn1) m_impl->dInDpAt.download(dp_at, 3 * nat, stream);
    if (qp_at && !m_impl->loop_gfn1) m_impl->dInQpAt.download(qp_at, 6 * nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::residentLoopCharges(double* q_sh, double* q_at, double* dp_at,
                                        double* qp_at, double* eps)
{
    if (!ok() || m_impl->loop_nao <= 0) return false;
    m_impl->releaseEigenWorkspaces();   // the resident loop is over (called once after it)
    cudaStream_t stream = m_impl->stream;
    const int nsh = m_impl->loop_nsh, nat = m_impl->loop_nat, nao = m_impl->loop_nao;
    if (q_sh)  m_impl->dQsh.download(q_sh, nsh, stream);
    if (q_at)  m_impl->dQat.download(q_at, nat, stream);
    if (dp_at && !m_impl->loop_gfn1) m_impl->dDpAt.download(dp_at, 3 * nat, stream);
    if (qp_at && !m_impl->loop_gfn1) m_impl->dQpAt.download(qp_at, 6 * nat, stream);
    if (eps)   m_impl->dEps.download(eps, nao, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

/* ====================================================================== *
 *  Stage 5 (Part B3/B4): full device GFN2 potential build + resident solve.
 *  beginPotential uploads the geometry-fixed multipole interaction matrices +
 *  the per-shell third-order hardness once per geometry. residentSolvePotential
 *  builds v_sh (γ·q_sh + third-order) + the multipole v_dp/v_qp/v_at scalar shift
 *  + the resident D4 dE/dq on the device, expands v_ao, and folds into the same
 *  Fock build + eigensolve as residentSolveMultipole — so the host SCF loop
 *  uploads only q_sh/dp_at/qp_at (+ the host-built D4 reference weights).
 * ====================================================================== */
bool XtbGpuContext::beginPotential(int nat, int nsh,
                                   const double* amat_sd, const double* amat_dd,
                                   const double* amat_sq, const double* dkernel,
                                   const double* qkernel, const double* gamma3)
{
    if (!ok() || nat <= 0 || nsh <= 0 || !amat_sd || !amat_dd || !amat_sq
        || !dkernel || !qkernel || !gamma3)
        return false;
    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
    // Claude Generated (Sep 2026): the STORED multipole path holds 18 nat^2 doubles on the
    // device - 7.7 GB at 7320 atoms - on top of everything the SCF already has resident.
    // Without this check the allocation (or a later one starved by it) failed deep inside the
    // SCF and the user saw only "GPU resident SCF step failed at iteration 0". Measured on
    // polymer_2x with `-gpu_multipole_otf off` on a 20 GB A4500.
    {
        const size_t need = 18 * nn * sizeof(double);
        size_t free_b = 0, total_b = 0;
        if (m_impl->memory_check && cudaMemGetInfo(&free_b, &total_b) == cudaSuccess
            && need + (64ull << 20) > free_b) {
            char msg[420];
            std::snprintf(msg, sizeof(msg),
                          "the stored GFN2 multipole interaction matrices need %.1f GB on device %d "
                          "for nat=%d, but only %.1f of %.1f GB are free - rebuild them per "
                          "iteration instead (-gpu_multipole_otf auto, the default above ~2700 atoms)",
                          need / 1073741824.0, m_impl->device, nat,
                          free_b / 1073741824.0, total_b / 1073741824.0);
            m_impl->last_error = msg;
            return false;
        }
    }
    try {
        m_impl->dMpAmatSD.ensure(static_cast<int>(3 * nn));
        m_impl->dMpAmatDD.ensure(static_cast<int>(9 * nn));
        m_impl->dMpAmatSQ.ensure(static_cast<int>(6 * nn));
        m_impl->dMpDkernel.ensure(nat);
        m_impl->dMpQkernel.ensure(nat);
        m_impl->dGamma3.ensure(nsh);
        m_impl->dPotQsh.ensure(nsh);
        m_impl->dInDpAt.ensure(3 * nat);
        m_impl->dInQpAt.ensure(6 * nat);
        m_impl->dVsh.ensure(nsh);
        m_impl->dVat.ensure(nat);
        m_impl->dQat.ensure(nat);
    } catch (...) {
        m_impl->last_error = "device allocation for the stored GFN2 multipole interaction "
                             "matrices failed (try -gpu_multipole_otf auto)";
        return false;
    }
    m_impl->mp_otf = false;
    m_impl->dMpXyz.free();
    m_impl->dMpRad.free();
    m_impl->pot_pbc = false;   // R2: cell-free potential
    m_impl->dMpAmatSD.upload(amat_sd, static_cast<int>(3 * nn), stream);
    m_impl->dMpAmatDD.upload(amat_dd, static_cast<int>(9 * nn), stream);
    m_impl->dMpAmatSQ.upload(amat_sq, static_cast<int>(6 * nn), stream);
    m_impl->dMpDkernel.upload(dkernel, nat, stream);
    m_impl->dMpQkernel.upload(qkernel, nat, stream);
    m_impl->dGamma3.upload(gamma3, nsh, stream);
    m_impl->pot_nsh = nsh;
    // WP4b: solvation is opt-in per geometry via beginSolvation() (called after this);
    // reset here so a solvent-free geometry never re-uses a stale Born matrix.
    m_impl->solv_active = false;
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Sep 2026): device potential without stored interaction matrices. Uploads
// the geometry and the CN-dependent damping radii (nat + 3 nat doubles instead of 18 nat^2);
// k_multipole_potential_otf / k_energy_multipole_otf rebuild the matrix elements per iteration.
bool XtbGpuContext::beginPotentialOnTheFly(int nat, int nsh, const double* xyz_bohr,
                                           const double* mrad, double dmp3, double dmp5,
                                           const double* dkernel, const double* qkernel,
                                           const double* gamma3)
{
    if (!ok() || nat <= 0 || nsh <= 0 || !xyz_bohr || !mrad || !dkernel || !qkernel || !gamma3)
        return false;
    cudaStream_t stream = m_impl->stream;
    try {
        m_impl->dMpAmatSD.free();
        m_impl->dMpAmatDD.free();
        m_impl->dMpAmatSQ.free();
        m_impl->dMpXyz.ensure(3 * nat);
        m_impl->dMpRad.ensure(nat);
        m_impl->dMpDkernel.ensure(nat);
        m_impl->dMpQkernel.ensure(nat);
        m_impl->dGamma3.ensure(nsh);
        m_impl->dPotQsh.ensure(nsh);
        m_impl->dInDpAt.ensure(3 * nat);
        m_impl->dInQpAt.ensure(6 * nat);
        m_impl->dVsh.ensure(nsh);
        m_impl->dVat.ensure(nat);
        m_impl->dQat.ensure(nat);
    } catch (...) {
        return false;
    }
    m_impl->dMpXyz.upload(xyz_bohr, 3 * nat, stream);
    m_impl->dMpRad.upload(mrad, nat, stream);
    m_impl->dMpDkernel.upload(dkernel, nat, stream);
    m_impl->dMpQkernel.upload(qkernel, nat, stream);
    m_impl->dGamma3.upload(gamma3, nsh, stream);
    m_impl->mp_dmp3 = dmp3;
    m_impl->mp_dmp5 = dmp5;
    m_impl->mp_otf = true;
    m_impl->pot_pbc = false;   // R2: cell-free potential
    m_impl->pot_nsh = nsh;
    m_impl->solv_active = false;
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Oct 2026): fill the stored multipole interaction matrices on the device (same element formula
// as the host step 5 of setupMultipole and as the on-the-fly kernels). Element (row t, col s): v = x_s - x_t,
// stored column-major (index t + s*nat); the diagonal stays zero.
__global__ void k_mp_build_amat(int nat, const double* __restrict__ xyz, const double* __restrict__ mrad,
                                double dmp3, double dmp5, double* __restrict__ sd, double* __restrict__ dd,
                                double* __restrict__ sq)
{
    const long long tid = static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    const long long nn = static_cast<long long>(nat) * nat;
    if (tid >= nn) return;
    const int t = static_cast<int>(tid % nat), c = static_cast<int>(tid / nat);   // row t, col s = c
    if (t == c) return;
    double vsd[3], vdd[9], vsq[6];
    d_mp_amat_pair(xyz[3*c] - xyz[3*t], xyz[3*c+1] - xyz[3*t+1], xyz[3*c+2] - xyz[3*t+2],
                   0.5 * (mrad[t] + mrad[c]), dmp3, dmp5, vsd, vdd, vsq);
    for (int k = 0; k < 3; ++k) sd[k * nn + tid] = vsd[k];
    for (int k = 0; k < 9; ++k) dd[k * nn + tid] = vdd[k];
    for (int k = 0; k < 6; ++k) sq[k * nn + tid] = vsq[k];
}

bool XtbGpuContext::beginPotentialStored(int nat, int nsh, const double* xyz_bohr, const double* mrad,
                                         double dmp3, double dmp5, const double* dkernel,
                                         const double* qkernel, const double* gamma3)
{
    if (!ok() || nat <= 0 || nsh <= 0 || !xyz_bohr || !mrad || !dkernel || !qkernel || !gamma3)
        return false;
    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
    {
        const size_t need = 18 * nn * sizeof(double);
        size_t free_b = 0, total_b = 0;
        if (m_impl->memory_check && cudaMemGetInfo(&free_b, &total_b) == cudaSuccess
            && need + (64ull << 20) > free_b) {
            m_impl->last_error = "the stored GFN2 multipole interaction matrices do not fit on the device";
            return false;
        }
    }
    try {
        m_impl->dMpAmatSD.ensure(static_cast<int>(3 * nn));
        m_impl->dMpAmatDD.ensure(static_cast<int>(9 * nn));
        m_impl->dMpAmatSQ.ensure(static_cast<int>(6 * nn));
        m_impl->dMpXyz.ensure(3 * nat);
        m_impl->dMpRad.ensure(nat);
        m_impl->dMpDkernel.ensure(nat);
        m_impl->dMpQkernel.ensure(nat);
        m_impl->dGamma3.ensure(nsh);
        m_impl->dPotQsh.ensure(nsh);
        m_impl->dInDpAt.ensure(3 * nat);
        m_impl->dInQpAt.ensure(6 * nat);
        m_impl->dVsh.ensure(nsh);
        m_impl->dVat.ensure(nat);
        m_impl->dQat.ensure(nat);
    } catch (...) {
        m_impl->last_error = "device allocation for the stored GFN2 multipole interaction matrices failed";
        return false;
    }
    m_impl->dMpXyz.upload(xyz_bohr, 3 * nat, stream);
    m_impl->dMpRad.upload(mrad, nat, stream);
    m_impl->dMpDkernel.upload(dkernel, nat, stream);
    m_impl->dMpQkernel.upload(qkernel, nat, stream);
    m_impl->dGamma3.upload(gamma3, nsh, stream);
    cudaMemsetAsync(m_impl->dMpAmatSD.ptr, 0, sizeof(double) * 3 * nn, stream);
    cudaMemsetAsync(m_impl->dMpAmatDD.ptr, 0, sizeof(double) * 9 * nn, stream);
    cudaMemsetAsync(m_impl->dMpAmatSQ.ptr, 0, sizeof(double) * 6 * nn, stream);
    k_mp_build_amat<<<static_cast<unsigned>((nn + 255) / 256), 256, 0, stream>>>(
        nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, dmp3, dmp5, m_impl->dMpAmatSD.ptr,
        m_impl->dMpAmatDD.ptr, m_impl->dMpAmatSQ.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->mp_otf = false;
    m_impl->pot_nsh = nsh;
    m_impl->pot_pbc = false;   // R2: cell-free potential
    m_impl->solv_active = false;
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB R2): periodic GFN2 device potential. The periodic gamma
// (ewaldGammaPeriodic) and the 18 periodic multipole blocks (multipoleMatricesPeriodic) of this geometry are already
// resident, the periodic D4 damping matrix comes from beginDispersionImages; only the on-site kernels and the shell
// third-order hardness are uploaded. Any missing piece returns false (the caller keeps the host potential).
bool XtbGpuContext::beginPotentialPeriodic(int nat, int nsh, const double* dkernel, const double* qkernel,
                                           const double* gamma3)
{
    if (!m_impl) return false;
    Impl& I = *m_impl;
    I.pot_pbc = false;
    if (!ok() || nat <= 0 || nsh <= 0 || !dkernel || !qkernel || !gamma3) return false;
    if (!I.gamma_pbc_resident || !I.mp_pbc_resident || I.mp_pbc_nat != nat || !I.d4_pbc_ready || I.d4_nat != nat
        || I.dD4C6Flat.empty() || I.dGamma.n < nsh * nsh) {
        I.last_error = "periodic device potential: gamma, multipole matrices or D4 images not resident";
        return false;
    }
    cudaStream_t stream = I.stream;
    try {
        I.dMpDkernel.ensure(nat);
        I.dMpQkernel.ensure(nat);
        I.dGamma3.ensure(nsh);
        I.dPotQsh.ensure(nsh);
        I.dInDpAt.ensure(3 * nat);
        I.dInQpAt.ensure(6 * nat);
        I.dVsh.ensure(nsh);
        I.dVat.ensure(nat);
        I.dQat.ensure(nat);
    } catch (...) {
        I.last_error = "device allocation for the periodic potential failed";
        return false;
    }
    I.dMpDkernel.upload(dkernel, nat, stream);
    I.dMpQkernel.upload(qkernel, nat, stream);
    I.dGamma3.upload(gamma3, nsh, stream);
    I.mp_otf = false;
    I.pot_nsh = nsh;
    I.solv_active = false;
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    I.pot_pbc = true;
    return true;
}

// WP4b (Claude Generated June 2026): upload the nat×nat Born interaction matrix B so
// the device potential build adds the in-SCF reaction field v_at += B·q_at. Call once
// per geometry after beginPotential() (GFN2 Mulliken path only). born_mat is the
// symmetric, keps-scaled m_born_mat (column-major == row-major for a symmetric matrix).
bool XtbGpuContext::beginSolvation(int nat, const double* born_mat, const double* v_shift)
{
    if (!ok() || nat <= 0 || !born_mat) return false;
    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(nat) * static_cast<size_t>(nat);
    try {
        m_impl->dSolvB.ensure(static_cast<int>(nn));
        if (v_shift) m_impl->dSolvShift.ensure(nat);
    } catch (...) {
        return false;
    }
    m_impl->dSolvB.upload(born_mat, static_cast<int>(nn), stream);
    if (v_shift) m_impl->dSolvShift.upload(v_shift, nat, stream);
    m_impl->solv_shift = v_shift != nullptr;
    m_impl->solv_active = true;
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::residentSolvePotential(const double* q_sh, const double* dp_at,
                                           const double* qp_at, const double* W,
                                           const double* dWq, int n, double* eps_out,
                                           bool fp32, int n_eig)
{
    if (!ok() || n <= 0 || n != m_impl->resident_n || m_impl->resident_nat <= 0
        || m_impl->pot_nsh <= 0 || m_impl->dD4C6Flat.empty() || m_impl->dGamma.empty()
        || !q_sh || !dp_at || !qp_at || !W || !dWq || !eps_out)
        return false;
    cudaStream_t stream = m_impl->stream;
    const int nat = m_impl->resident_nat;
    const int nsh = m_impl->pot_nsh;

    // Upload the iteration's mixed SCC quantities + the host-built D4 weights.
    m_impl->dPotQsh.upload(q_sh, nsh, stream);
    m_impl->dInDpAt.upload(dp_at, 3 * nat, stream);
    m_impl->dInQpAt.upload(qp_at, 6 * nat, stream);
    m_impl->dD4W.upload(W, nat * Impl::D4_MAX_REF, stream);
    m_impl->dD4dWq.upload(dWq, nat * Impl::D4_MAX_REF, stream);

    return buildDevicePotentialAndSolve(n, fp32, n_eig, eps_out, /*download_eps=*/true);
}

bool XtbGpuContext::residentPotential(const double* q_sh, const double* dp_at, const double* qp_at, const double* W, const double* dWq, int n,
                                      double* v_sh, double* v_at, double* v_dp, double* v_qp)
{
    Impl& I = *m_impl;
    if (!ok() || n <= 0 || n != I.resident_n || I.resident_nat <= 0 || I.pot_nsh <= 0 || I.dD4C6Flat.empty() || I.dGamma.empty()) return false;
    cudaStream_t stream = I.stream;
    const int nat = I.resident_nat, nsh = I.pot_nsh;
    I.dPotQsh.upload(q_sh, nsh, stream);
    I.dInDpAt.upload(dp_at, 3 * nat, stream);
    I.dInQpAt.upload(qp_at, 6 * nat, stream);
    I.dD4W.upload(W, nat * Impl::D4_MAX_REF, stream);
    I.dD4dWq.upload(dWq, nat * Impl::D4_MAX_REF, stream);
    if (!buildDevicePotentialOnly(n)) return false;
    I.dVsh.download(v_sh, nsh, stream);
    I.dVat.download(v_at, nat, stream);
    I.dVdp.download(v_dp, 3 * nat, stream);
    I.dVqp.download(v_qp, 6 * nat, stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

// Stage 6 core: build the full GFN2 potential from the RESIDENT mixed SCC inputs
// (dPotQsh/dInDpAt/dInQpAt + dD4W/dD4dWq, set by an upload or by the fused step)
// → Fock → eigensolve. Identical to residentSolvePotential's body minus the host
// uploads; download_eps=false keeps the eigenvalues resident for the device loop.
// Claude Generated (Oct 2026): the potential half of buildDevicePotentialAndSolve (D4 dE/dq, gamma q_sh + third
// order, multipole potential, solvation, expansion to v_ao), reused for the converged potentials of the gradient.
bool XtbGpuContext::buildDevicePotentialOnly(int n)
{
    cudaStream_t stream = m_impl->stream;
    const int nat = m_impl->resident_nat;
    const int nsh = m_impl->pot_nsh;
    const int b = 128;
    // D4 atom-potential dE/dq (B2 kernel; resident, no download). R2: with a cell the periodic gather of D1 over the
    // image-summed damping matrix of beginDispersionImages.
    if (m_impl->pot_pbc) {
        if (!m_impl->d4_pbc_ready) return false;
        k_d4_dedq_pbc_b<<<nat, 128, 0, stream>>>(nat, 118, Impl::D4_MAX_REF, m_impl->dD4Z.ptr, m_impl->dD4Nref.ptr,
                                                 m_impl->dD4C6Flat.ptr, m_impl->dD4W.ptr, m_impl->dD4dWq.ptr,
                                                 m_impl->dPbcD4D.ptr, m_impl->dD4Dedq.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    } else if (m_impl->pairShort() && m_impl->d4_nslot > 0) {
        const int nu = nat * (m_impl->d4_nslot * 16 + 8);
        try { m_impl->dD4Tab.ensure(nu); } catch (...) { return false; }
        k_d4_dedq_tables<<<(nu + b - 1) / b, b, 0, stream>>>(
            nat, m_impl->d4_nslot, m_impl->dD4Slot.ptr, m_impl->dD4SlotZ.ptr, m_impl->dD4SlotR.ptr, m_impl->dD4Nref.ptr, m_impl->dD4C6Flat.ptr,
            m_impl->dD4W.ptr, m_impl->dD4dWq.ptr, m_impl->d4_s8, m_impl->d4_a1, m_impl->d4_a2, m_impl->dD4Tab.ptr);
        k_d4_dedq_short<<<static_cast<unsigned>((32LL * nat + b - 1) / b), b, 0, stream>>>(
            nat, m_impl->d4_nslot, m_impl->dD4Xyz.ptr, m_impl->dD4Tab.ptr, m_impl->d4_s6, m_impl->d4_cut * m_impl->d4_cut, m_impl->dD4Dedq.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    } else {
        const double cut2 = m_impl->d4_cut * m_impl->d4_cut;
        k_d4_dedq<<<(nat + b - 1) / b, b, 0, stream>>>(
            nat, 118, Impl::D4_MAX_REF, m_impl->dD4Z.ptr, m_impl->dD4Nref.ptr,
            m_impl->dD4Sqrt.ptr, m_impl->dD4Xyz.ptr, m_impl->dD4C6Flat.ptr,
            m_impl->dD4W.ptr, m_impl->dD4dWq.ptr,
            m_impl->d4_s6, m_impl->d4_s8, m_impl->d4_a1, m_impl->d4_a2, cut2,
            m_impl->dD4Dedq.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    m_impl->profMark("scf: potential, D4 dE/dq");
    // q_at = Σ_{s∈A} q_sh(s) (input-derived, for the multipole potential).
    m_impl->launchQatFromQsh(m_impl->dPotQsh.ptr, m_impl->dQat.ptr, stream);
    if (cudaGetLastError() != cudaSuccess) return false;
    // v_sh = γ·q_sh (cuBLAS gemv on the resident symmetric γ) + shell third-order.
    {
        const double one = 1.0, zero = 0.0;
        if (cublasDgemv(m_impl->cublas, CUBLAS_OP_N, nsh, nsh, &one, m_impl->dGamma.ptr, nsh,
                        m_impl->dPotQsh.ptr, 1, &zero, m_impl->dVsh.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
        k_vsh_third<<<(nsh + b - 1) / b, b, 0, stream>>>(nsh, m_impl->dPotQsh.ptr,
                                                         m_impl->dGamma3.ptr, m_impl->dVsh.ptr);
        if (cudaGetLastError() != cudaSuccess) return false;
    }
    m_impl->profMark("scf: potential, gamma q");
    // Multipole potential v_dp/v_qp + v_at scalar shift, then v_at += D4.
    if (m_impl->mpShort()) {
        k_multipole_potential_short<<<static_cast<unsigned>((32LL * nat + b - 1) / b), b, 0, stream>>>(
            nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dQat.ptr,
            m_impl->dInDpAt.ptr, m_impl->dInQpAt.ptr, m_impl->dVdp.ptr, m_impl->dVqp.ptr, m_impl->dVat.ptr);
    } else
    if (m_impl->mp_otf && m_impl->thread_per_atom) {
        k_multipole_potential_otf<<<(nat + b - 1) / b, b, 0, stream>>>(
            nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, m_impl->mp_dmp3, m_impl->mp_dmp5,
            m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dQat.ptr,
            m_impl->dInDpAt.ptr, m_impl->dInQpAt.ptr,
            m_impl->dVdp.ptr, m_impl->dVqp.ptr, m_impl->dVat.ptr);
    } else if (m_impl->mp_otf) {
        const long long threads = 32LL * nat;
        k_multipole_potential_otf_w<<<static_cast<unsigned>((threads + b - 1) / b), b, 0, stream>>>(
            nat, m_impl->dMpXyz.ptr, m_impl->dMpRad.ptr, m_impl->mp_dmp3, m_impl->mp_dmp5,
            m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dQat.ptr,
            m_impl->dInDpAt.ptr, m_impl->dInQpAt.ptr,
            m_impl->dVdp.ptr, m_impl->dVqp.ptr, m_impl->dVat.ptr);
    } else if (m_impl->pot_pbc) {   // R3: periodic stored matrices, warp per atom
        const long long threads = 32LL * nat;
        k_multipole_potential_cw<<<static_cast<unsigned>((threads + b - 1) / b), b, 0, stream>>>(
            nat, m_impl->dMpAmatSD.ptr, m_impl->dMpAmatDD.ptr, m_impl->dMpAmatSQ.ptr,
            m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dQat.ptr,
            m_impl->dInDpAt.ptr, m_impl->dInQpAt.ptr,
            m_impl->dVdp.ptr, m_impl->dVqp.ptr, m_impl->dVat.ptr);
    } else {
        k_multipole_potential<<<(nat + b - 1) / b, b, 0, stream>>>(
            nat, m_impl->dMpAmatSD.ptr, m_impl->dMpAmatDD.ptr, m_impl->dMpAmatSQ.ptr,
            m_impl->dMpDkernel.ptr, m_impl->dMpQkernel.ptr, m_impl->dQat.ptr,
            m_impl->dInDpAt.ptr, m_impl->dInQpAt.ptr,
            m_impl->dVdp.ptr, m_impl->dVqp.ptr, m_impl->dVat.ptr);
    }
    if (cudaGetLastError() != cudaSuccess) return false;
    k_vat_add_d4<<<(nat + b - 1) / b, b, 0, stream>>>(nat, m_impl->dD4Dedq.ptr, m_impl->dVat.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    // WP4b: in-SCF implicit solvation reaction field v_at += B·q_at (GFN2 Mulliken).
    // B is symmetric so column-major (uploaded) vs row-major is identical; beta=1
    // accumulates onto the multipole+D4 v_at. dQat is the input-derived atomic charge.
    if (m_impl->solv_active) {
        const double one = 1.0;
        if (cublasDgemv(m_impl->cublas, CUBLAS_OP_N, nat, nat, &one, m_impl->dSolvB.ptr, nat,
                        m_impl->dQat.ptr, 1, &one, m_impl->dVat.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
    }
    // Expand to AO: v_ao(μ) = v_sh(ao2sh[μ]) + v_at(ao2at[μ]).
    k_expand_vao<<<(n + b - 1) / b, b, 0, stream>>>(n, m_impl->dVsh.ptr, m_impl->dVat.ptr,
                                                    m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr,
                                                    m_impl->dVao.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    return true;
}

bool XtbGpuContext::buildDevicePotentialAndSolve(int n, bool fp32, int n_eig,
                                                 double* eps_out, bool download_eps)
{
    if (!buildDevicePotentialOnly(n)) return false;
    m_impl->profMark("scf: potential, multipole");
    // F = H0 − ½·S·(v_ao⊕v_ao) + GFN2 multipole; then eigensolve (shared path).
    if (!buildFockIntoC(n, /*multipole=*/true)) return false;
    m_impl->profMark("scf: Fock build");

    return eigensolveResidentFock(eps_out, fp32, n_eig, download_eps);
}

// Claude Generated (Oct 2026): GFN1 potential from the resident mixed shell charges: v_sh = gamma q_sh,
// v_at = Gamma_A q_A^2 (q_A = sum of the shell charges of A), then Fock (no multipole) + eigensolve.
bool XtbGpuContext::buildDevicePotentialOnlyGfn1(int n)
{
    cudaStream_t stream = m_impl->stream;
    const int nat = m_impl->resident_nat;
    const int nsh = m_impl->pot_nsh;
    const int b = 128;
    m_impl->launchQatFromQsh(m_impl->dPotQsh.ptr, m_impl->dQat.ptr, stream);
    if (cudaGetLastError() != cudaSuccess) return false;
    {
        const double one = 1.0, zero = 0.0;
        if (cublasDgemv(m_impl->cublas, CUBLAS_OP_N, nsh, nsh, &one, m_impl->dGamma.ptr, nsh,
                        m_impl->dPotQsh.ptr, 1, &zero, m_impl->dVsh.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
    }
    m_impl->dVat.zero(nat, stream);
    k_vsh_third<<<(nat + b - 1) / b, b, 0, stream>>>(nat, m_impl->dQat.ptr, m_impl->dGamma3At.ptr,
                                                     m_impl->dVat.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    if (m_impl->solv_active) {   // reaction field of q + cm5: v_at += B q + B cm5 (Claude Generated, Dec 2026; as in the ROCm loop)
        const double one = 1.0;
        if (cublasDgemv(m_impl->cublas, CUBLAS_OP_N, nat, nat, &one, m_impl->dSolvB.ptr, nat, m_impl->dQat.ptr, 1, &one, m_impl->dVat.ptr, 1) != CUBLAS_STATUS_SUCCESS)
            return false;
        if (m_impl->solv_shift) {
            k_vat_add_d4<<<(nat + b - 1) / b, b, 0, stream>>>(nat, m_impl->dSolvShift.ptr, m_impl->dVat.ptr);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
    }
    k_expand_vao<<<(n + b - 1) / b, b, 0, stream>>>(n, m_impl->dVsh.ptr, m_impl->dVat.ptr,
                                                    m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr,
                                                    m_impl->dVao.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    return true;
}

bool XtbGpuContext::buildDevicePotentialAndSolveGfn1(int n, bool fp32, int n_eig,
                                                     double* eps_out, bool download_eps)
{
    if (!buildDevicePotentialOnlyGfn1(n)) return false;
    m_impl->profMark("scf: potential (gamma, third order)");
    if (!buildFockIntoC(n, /*multipole=*/false)) return false;
    m_impl->profMark("scf: Fock build");
    return eigensolveResidentFock(eps_out, fp32, n_eig, download_eps);
}

// Claude Generated (Oct 2026): the potentials the gradient needs (v_ao, and for GFN2 v_dp / v_qp) at the CONVERGED
// output charges of the resident loop, built on the device. The host used to rebuild them from the downloaded
// charges (addCoulombShellPotential, addMultipolePotential: 13 + 327 ms on peo201-water500 GFN2) and upload them.
bool XtbGpuContext::convergedPotentials(bool gfn2)
{
    Impl& I = *m_impl;
    I.potentials_resident = false;
    if (!ok() || I.loop_nao <= 0 || I.loop_gfn1 == gfn2) return false;
    cudaStream_t stream = I.stream;
    const int nsh = I.loop_nsh, nat = I.loop_nat, nao = I.loop_nao;
    const int b = 128;
    if (cudaMemcpyAsync(I.dPotQsh.ptr, I.dQsh.ptr, sizeof(double) * nsh, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
        return false;
    bool good;
    if (gfn2) {
        if (cudaMemcpyAsync(I.dInDpAt.ptr, I.dDpAt.ptr, sizeof(double) * 3 * nat, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
            || cudaMemcpyAsync(I.dInQpAt.ptr, I.dQpAt.ptr, sizeof(double) * 6 * nat, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
            return false;
        k_d4_build_refw<<<(nat + b - 1) / b, b, 0, stream>>>(
            nat, Impl::D4_MAX_REF, I.dQat.ptr, I.dD4Cn.ptr, I.dD4Gi.ptr, I.dD4Zeff.ptr, I.dD4Nref.ptr,
            I.dD4Refcn.ptr, I.dD4Refcovcn.ptr, I.dD4Refq.ptr, I.dD4W.ptr, I.dD4dWq.ptr, nullptr);
        good = buildDevicePotentialOnly(nao);
    } else {
        good = buildDevicePotentialOnlyGfn1(nao);
    }
    if (!good || cudaStreamSynchronize(stream) != cudaSuccess) return false;
    I.potentials_resident = true;
    return true;
}

// Claude Generated (Nov 2026, WP-PERIODIC-XTB R4): convergedPotentials(true) and the download of v_sh, v_at, v_dp, v_qp
// (the host m_pot of the periodic gradient; no host multipole matrices needed).
bool XtbGpuContext::periodicGammaResident(int nsh) const
{
    return m_impl && m_impl->gamma_pbc_resident && nsh > 0 && m_impl->dGamma.n >= nsh * nsh;
}

bool XtbGpuContext::residentLoopDims(int nsh, int nat) const
{
    return m_impl && m_impl->loop_nsh == nsh && m_impl->loop_nat == nat && m_impl->loop_nao > 0;
}

bool XtbGpuContext::downloadConvergedPotentials(double* v_sh, double* v_at, double* v_dp, double* v_qp)
{
    if (!ok() || !v_sh || !v_at || !v_dp || !v_qp || !convergedPotentials(true)) return false;
    Impl& I = *m_impl;
    I.dVsh.download(v_sh, I.loop_nsh, I.stream);
    I.dVat.download(v_at, I.loop_nat, I.stream);
    I.dVdp.download(v_dp, 3 * I.loop_nat, I.stream);
    I.dVqp.download(v_qp, 6 * I.loop_nat, I.stream);
    return cudaStreamSynchronize(I.stream) == cudaSuccess;
}

bool XtbGpuContext::computeOverlapGrad(const double* xyz_bohr, double* dSdR_out)
{
    if (!ok() || m_impl->basis_nao <= 0 || !xyz_bohr || !dSdR_out) return false;
    const int nao = m_impl->basis_nao;
    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);
    try {
        if (m_impl->dSdR.n < static_cast<int>(3 * nn)) m_impl->dSdR.alloc(static_cast<int>(3 * nn));
    } catch (...) { return false; }
    m_impl->dXyz.upload(xyz_bohr, 3 * m_impl->basis_nat, stream);

    const dim3 block(16, 16);
    const dim3 grid((nao + block.x - 1) / block.x, (nao + block.y - 1) / block.y);
    k_overlap_grad<<<grid, block, 0, stream>>>(
        nao, m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr, m_impl->dIaoSh.ptr, m_impl->dAng.ptr,
        m_impl->dShNprim.ptr, m_impl->dShPrimOff.ptr, m_impl->dPrimAlpha.ptr,
        m_impl->dPrimCoeff.ptr, m_impl->dXyz.ptr, m_impl->dSdR.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->dSdR.download(dSdR_out, static_cast<int>(3 * nn), stream);
    return cudaStreamSynchronize(stream) == cudaSuccess;
}

bool XtbGpuContext::computeGradient(const double* P, const double* C, const double* eps,
                                    int nocc_orbs, const double* v_ao, const double* q_sh,
                                    const double* v_dp, const double* v_qp,
                                    double* grad_out, double* dEdcn_out, bool pc_resident,
                                    bool resident_potentials)
{
    // AP8 (Claude Generated): pc_resident=true reuses the resident density dP and MO
    // coefficients dC the device-resident SCF already left on the GPU (downloaded
    // once by residentFinalize but not cleared), skipping the two nao²-sized P/C
    // host→device uploads (~2 ms/step on complex). The caller (calculateGradientGpu,
    // only invoked on the device-resident path) guarantees they are the converged
    // values; the gradient only reads dP/dC, so reuse is bit-identical to uploading.
    if (resident_potentials && !m_impl->potentials_resident) return false;
    if (!ok() || m_impl->basis_nao <= 0 || !eps || (!resident_potentials && (!v_ao || !q_sh))
        || !grad_out || !dEdcn_out || (!pc_resident && (!P || !C)))
        return false;
    const int nat = m_impl->basis_nat;
    const int nsh = m_impl->basis_nsh;
    const int nao = m_impl->basis_nao;
    cudaStream_t stream = m_impl->stream;
    const size_t nn = static_cast<size_t>(nao) * static_cast<size_t>(nao);
    const double one = 1.0, zero = 0.0;

    // Points 1+2 (Claude Generated, Sep 2026): on the device-resident sparse path
    // (pc_resident=true, screened pattern in use) P and W are only ever read at stored
    // pattern positions by the kernels below (k_grad_h0_pulay_spP, k_grad_cn_onsite_spP -
    // verified exhaustively, see the *_spP kernels above) - so neither needs the dense
    // nao x nao buffer at all. use_pattern_pw selects that fast path; pc_resident=false
    // (explicit P/C upload) and the small/dense-geometry case keep the original dense
    // buffers unchanged as the reference/fallback.
    // Claude Generated (Oct 16, 2026): only when the pattern density is the CURRENT one. The host-driven
    // loops (GFN1 before the resident loop existed, GFN2 without it) fill the dense dP and never dSpP;
    // reading the unallocated dSpP faulted in k_grad_cn_onsite_spP (illegal memory access, GFN1 with
    // screened storage from ~1400 atoms on). p_dense_valid says which of the two is current.
    const bool use_pattern_pw = pc_resident && m_impl->sparse && !m_impl->p_dense_valid;

    // Claude Generated (Sep 2026): phase marks for the device gradient, same
    // profMark/CURCUMA_GPU_PROFILE mechanism as the integral build and the resident
    // SCF loop (env-gated; no cost when unset — see profMark()).
    m_impl->profStart();

    try {
        // Claude Generated (Sep 2026): the eigensolver workspaces are not needed by the gradient;
        // release them BEFORE allocating W so the gradient phase does not add to the SCF peak
        // (the allocation used to come first).
        m_impl->releaseEigenWorkspaces();
        // Point 2: dW/dP (dense, nao x nao) are only needed by the dense-buffer paths.
        if (!use_pattern_pw) {
            if (m_impl->dW.n < static_cast<int>(nn)) m_impl->dW.alloc(static_cast<int>(nn));
            if (m_impl->dP.n  < static_cast<int>(nn)) m_impl->dP.alloc(static_cast<int>(nn));
        } else {
            m_impl->dSpW.ensure(m_impl->sp_nnz);
        }
        // dCw only ever holds nao x nocc_orbs (k_scale_cols/k_density_sp_sym write no more than
        // that) - was allocated at the full nao x nao here although residentDensityResident
        // already sizes it correctly; fixed while touching this block (memory only, no
        // measured time effect - flagged by the operator, not a separate optimisation).
#ifdef USE_SYCL
        const bool dense_c = !m_impl->split_on;
#else
        const bool dense_c = true;
#endif
        const size_t cw_n = dense_c && nocc_orbs > 0 ? static_cast<size_t>(nao) * nocc_orbs : 0;
        if (cw_n > 0 && m_impl->dCw.n < static_cast<int>(cw_n)) m_impl->dCw.alloc(static_cast<int>(cw_n));
        if (dense_c && m_impl->dC.n < static_cast<int>(nn)) m_impl->dC.alloc(static_cast<int>(nn));
        if (m_impl->dVao.n < nao) m_impl->dVao.alloc(nao);
        if (m_impl->dOcc.n < nao) m_impl->dOcc.alloc(nao);
        m_impl->dQsh.ensure(nsh);
        m_impl->dGrad.ensure(3 * nat);
        m_impl->dEdcn.ensure(nat);
    } catch (...) { return false; }
    m_impl->profMark("grad: workspace alloc");

    // Upload the converged SCF state (P/C symmetric-or-column-major from host).
    // AP8: skip the nao²-sized P/C uploads when they are already resident.
    if (!pc_resident) {
        m_impl->dP.upload(P, static_cast<int>(nn), stream);
        m_impl->dC.upload(C, static_cast<int>(nn), stream);
        m_impl->p_dense_valid = true;
    } else if (!use_pattern_pw) {
        if (!ensureDenseDensity(nao)) return false;   // dense geometry: rebuild if stale
    }
    // use_pattern_pw: nothing to do - dSpP already holds the converged pattern density
    // from the SCF loop's last iteration (built by the SAME k_density_sp_sym call the loop
    // already ran for the population/band energy, from the SAME dCw/dC this call reuses
    // via pc_resident). Point 1+2 together: no dense P, no download, no DGEMM rebuild.
    m_impl->profMark("grad: dense density rebuild (ensureDenseDensity)");
    if (!resident_potentials) {
        m_impl->dVao.upload(v_ao, nao, stream);
        m_impl->dQsh.upload(q_sh, nsh, stream);
    }
    // GFN2 multipole potentials (converged) for the multipole-integral Pulay term.
    const bool with_mp = (m_impl->basis_is_gfn2 && (resident_potentials || (v_dp && v_qp)));
    if (with_mp && !resident_potentials) {
        try {
            if (m_impl->dVdp.n < 3 * nat) m_impl->dVdp.alloc(3 * nat);
            if (m_impl->dVqp.n < 6 * nat) m_impl->dVqp.alloc(6 * nat);
        } catch (...) { return false; }
        m_impl->dVdp.upload(v_dp, 3 * nat, stream);
        m_impl->dVqp.upload(v_qp, 6 * nat, stream);
    }
    m_impl->profMark("grad: upload v_ao/q_sh/v_dp/v_qp");

    // Energy-weighted density W = C_occ · diag(2·ε_occ) · C_occᵀ.
    // Point 2 (Claude Generated, Sep 2026): on the pattern path, build W ONLY at the stored
    // screened pairs with the same SDDMM kernel (k_density_sp_sym) the SCF loop already uses for
    // P, weight swapped for 2*eps - no nao x nao DGEMM. polymer_2x: 12.75 s -> measured below.
    // Point 6 (Claude Generated, Sep 2026): W is this same SDDMM, so it can go through
    // densityPatternDistributed exactly like the SCF loop's P does - see its
    // for_weighted_density flag. dOcc already holds 2*eps (uploaded just above) and the
    // full-nao dCw computed here is kept as the fallback the single-device k_density_sp_sym below
    // still needs when the split is not configured or the geometry is too small to split.
    // Claude Generated (Sep 29, 2026): after a pseudo-diagonalisation step the columns of C span the
    // right occupied space but do not diagonalise the occupied block of the Fock matrix, so
    // C diag(2 eps) C^T misses the off-diagonal G_ij (polymer: 8.6e-4 Eh/A after FP64 pseudo steps
    // started from FP32 vectors). The basis-invariant form W = C_o (2 G_oo) C_o^T with
    // G_oo = C_o^T F C_o is exact for integer occupations (the pseudo step's gap gate). F is rebuilt
    // from the potentials uploaded above, i.e. the converged ones.
    // Spin polarisation (Claude Generated, Nov 2026): spinWeightedDensity already wrote the W of both
    // spins (with the spin term folded in) into dW; it is used as it is, once.
    const bool w_spin = m_impl->w_spin_override;
    m_impl->w_spin_override = false;
    if (w_spin && use_pattern_pw) return false;   // the spin loop keeps P dense; anything else is a caller error
    const bool w_from_goo = !w_spin && nocc_orbs > 0 && !m_impl->c_exact_eigenvectors;
    bool w_done = false;
    if (w_spin) {
        m_impl->profMark("grad: W of both spins (spinWeightedDensity)");
#ifdef USE_SYCL
    } else if (m_impl->split_on) {
        if (!use_pattern_pw || !splitWeightedDensity(nao, with_mp)) return false;
        w_done = true;
        m_impl->profMark("split orbitals: W");
#endif
    } else if (w_from_goo) {
        // Claude Generated (Dec 2026): the occupied block of the pseudo step, not the caller's count of orbitals with
        // occupation > 1e-12. The step accepts gaps from 30 kT on, where the LUMO still holds up to 3e-7; counted here it would
        // enter W with the full weight 2 (CsI and Cl2, GFN1: gradient wrong by up to 0.27 Eh/A).
#if XTB_CARD_STEPS
        const bool fractional = m_impl->loop_open && m_impl->fr_ready;   // after fractionalStep(): all orbitals with electrons
        if (fractional && nocc_orbs > m_impl->fr_m) return false;
        if (!fractional)
#endif
        nocc_orbs = std::min(nocc_orbs, m_impl->loop_nocc_pairs);
        const int no = nocc_orbs;
        CudaBuffer<double> Cbak, Goo;
        const double* Co = m_impl->dC.ptr;
        const double* T = nullptr;    // F C_o
#if XTB_CARD_STEPS
        if (pc_resident && !fractional) T = fockTimesC(nao, no, with_mp);
#else
        const double two = 2.0;
#endif
        try {
            if (!T) Cbak.ensure(static_cast<int>(nn));
            Goo.ensure(static_cast<int>(static_cast<size_t>(no) * no));
            m_impl->dCw.ensure(static_cast<int>(static_cast<size_t>(nao) * no));
        } catch (...) { return false; }
        if (!T) {
            if (cudaMemcpyAsync(Cbak.ptr, m_impl->dC.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
                || !buildFockIntoC(nao, with_mp)
                || cublasDgemm(m_impl->cublas, CUBLAS_OP_N, CUBLAS_OP_N, nao, no, nao, &one, m_impl->dC.ptr, nao,
                               Cbak.ptr, nao, &zero, m_impl->dCw.ptr, nao) != CUBLAS_STATUS_SUCCESS)
                return false;
            Co = Cbak.ptr;
            T = m_impl->dCw.ptr;
        }
#if XTB_CARD_STEPS
        if (fractional) {   // C_o G, G = 2 C^T F C among the full orbitals, f e on the diagonal of the partly occupied ones (eigenvectors)
            std::vector<double> fe(no);
            for (int k = 0; k < no; ++k) fe[k] = 2.0 * eps[k];
            m_impl->dOcc.upload(fe.data(), no, stream);
            CudaBuffer<double> CG;
            try { CG.ensure(nao * no); } catch (...) { return false; }
            if (cublasDgemm(m_impl->cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, nao, &one, Co, nao, T, nao, &zero, Goo.ptr, no) != CUBLAS_STATUS_SUCCESS) return false;
            k_fractional_weight<<<256, 256, 0, stream>>>(Goo.ptr, m_impl->dOcc.ptr, no, std::min(no, m_impl->fr_full));
            if (cublasDgemm(m_impl->cublas, CUBLAS_OP_N, CUBLAS_OP_N, nao, no, no, &one, Co, nao, Goo.ptr, no, &zero, CG.ptr, nao) != CUBLAS_STATUS_SUCCESS
                || cudaMemcpyAsync(m_impl->dCw.ptr, CG.ptr, sizeof(double) * static_cast<size_t>(nao) * no, cudaMemcpyDeviceToDevice, stream) != cudaSuccess
                || cudaGetLastError() != cudaSuccess || cudaStreamSynchronize(stream) != cudaSuccess)
                return false;
        } else {
        static const bool w64 = std::getenv("CURCUMA_GPU_W_FP64") != nullptr;   // the FP64 products, for comparison
        if (!w64 && !Cbak.ptr && m_impl->pseudo_occ64 && no == m_impl->loop_nocc_pairs) {
            double mean = 0.0;
            for (int k = 0; k < no; ++k) mean += eps[k] / no;
            if (!m_impl->weightedDensityF(nao, no, Co, T, 2.0 * mean, use_pattern_pw)) return false;
            w_done = true;
        } else
        // only the upper triangle: scaleByGoo reads no more
        if ((m_impl->pseudo_occ64 ? syclrtDgemmtUpper(m_impl->cublas, no, nao, Co, nao, T, nao, Goo.ptr, no)
                                  : cublasDgemm(m_impl->cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, nao, &one, Co, nao,
                                                T, nao, &zero, Goo.ptr, no)) != CUBLAS_STATUS_SUCCESS               // G_oo
            || !m_impl->scaleByGoo(Co, Goo.ptr, m_impl->dCw.ptr, nao, no))                                          // C_o 2G_oo
            return false;
        }
#else
        if (cublasDgemm(m_impl->cublas, CUBLAS_OP_T, CUBLAS_OP_N, no, no, nao, &one, Co, nao,
                        T, nao, &zero, Goo.ptr, no) != CUBLAS_STATUS_SUCCESS                                        // G_oo
            || cublasDgemm(m_impl->cublas, CUBLAS_OP_N, CUBLAS_OP_N, nao, no, no, &two, Co, nao,
                           Goo.ptr, no, &zero, m_impl->dCw.ptr, nao) != CUBLAS_STATUS_SUCCESS)                      // C_o 2G_oo
            return false;
#endif
        if (Cbak.ptr && cudaMemcpyAsync(m_impl->dC.ptr, Cbak.ptr, sizeof(double) * nn, cudaMemcpyDeviceToDevice, stream) != cudaSuccess)
            return false;
        if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
#if XTB_CARD_STEPS
        m_impl->dFcT.free();
        m_impl->fc_valid = false;
#endif
        if (!w_done) m_impl->profMark("grad: W from G_oo (after a pseudo-diagonalisation step)");
    }
    if (w_spin || w_done) {
        // W is in place
    } else if (nocc_orbs > 0) {
        if (!w_from_goo) {
            std::vector<double> occ2(nocc_orbs);
            for (int k = 0; k < nocc_orbs; ++k) occ2[k] = 2.0 * eps[k];
            m_impl->dOcc.upload(occ2.data(), nocc_orbs, stream);
            const dim3 block(16, 16);
            const dim3 grid((nao + block.x - 1) / block.x, (nocc_orbs + block.y - 1) / block.y);
            k_scale_cols<<<grid, block, 0, stream>>>(m_impl->dCw.ptr, m_impl->dC.ptr,
                                                     m_impl->dOcc.ptr, nao, nocc_orbs);
            if (cudaGetLastError() != cudaSuccess) return false;
        }
        if (use_pattern_pw) {
            // The split rebuilds Cw from C and the occupations on each helper, which the G_oo form
            // does not fit; that case stays on this device.
            const bool w_split = !w_from_goo
                && densityPatternDistributed(nao, nocc_orbs, /*for_weighted_density=*/true);
            if (!w_split) {
#ifdef USE_SYCL
                const bool blocks = m_impl->sp_nnz > 0.2 * nao * nao;
                if (blocks && !m_impl->densityPatternBlocks(nao, nocc_orbs, m_impl->dSpW.ptr, false)) return false;
                if (!blocks)
#endif
                {
                const int bs = 256;
                k_density_sp_sym<<<(m_impl->sp_nup + bs - 1) / bs, bs, 0, stream>>>(
                    m_impl->sp_nup, m_impl->dSpUp.ptr, m_impl->dSpRow.ptr, m_impl->dSpCol.ptr,
                    m_impl->dSpPerm.ptr, m_impl->dCw.ptr, m_impl->dC.ptr, nao, nocc_orbs, m_impl->dSpW.ptr);
                if (cudaGetLastError() != cudaSuccess) return false;
                }
            }
        }
#ifdef USE_SYCL
        else if (syclrtDgemmtLowerNT(m_impl->cublas, nao, nocc_orbs, m_impl->dCw.ptr, nao, m_impl->dC.ptr, nao, m_impl->dW.ptr, nao)
                 == CUBLAS_STATUS_SUCCESS)
            k_mirror_lower<<<grid_for_square(nao), dim3(16, 16), 0, stream>>>(m_impl->dW.ptr, nao);   // W is symmetric
#endif
        else if (cublasDgemm(m_impl->cublas, CUBLAS_OP_N, CUBLAS_OP_T, nao, nao, nocc_orbs,
                        &one, m_impl->dCw.ptr, nao, m_impl->dC.ptr, nao,
                        &zero, m_impl->dW.ptr, nao) != CUBLAS_STATUS_SUCCESS)
            return false;
    } else if (use_pattern_pw) {
        m_impl->dSpW.zero(m_impl->sp_nnz, stream);
    } else {
        if (cudaMemsetAsync(m_impl->dW.ptr, 0, sizeof(double) * nn, stream) != cudaSuccess)
            return false;
    }
    m_impl->profMark("grad: W = C_occ*diag(2eps)*C_occ^T (DGEMM)");

    if (cudaMemsetAsync(m_impl->dGrad.ptr, 0, sizeof(double) * 3 * nat, stream) != cudaSuccess)
        return false;
    if (cudaMemsetAsync(m_impl->dEdcn.ptr, 0, sizeof(double) * nat, stream) != cudaSuccess)
        return false;

    // Repulsion scalars (rep_kexp=1.5, rep_rexp=1.0 both; rep_kexp_light: GFN1 1.5, GFN2 1.0).
    const double kexp = 1.5, rexp = 1.0;
    const double kexp_light = m_impl->basis_is_gfn2 ? 1.0 : 1.5;

    const int b1 = 128;
    if (m_impl->pairShort())
        k_grad_repulsion_short<<<static_cast<unsigned>((32LL * nat + b1 - 1) / b1), b1, 0, stream>>>(
            nat, m_impl->basis_is_gfn2, m_impl->dZ.ptr, m_impl->dXyz.ptr, m_impl->dRepAlpha.ptr, m_impl->dRepZeff.ptr, m_impl->dGrad.ptr);
    else
    k_grad_repulsion<<<(nat + b1 - 1) / b1, b1, 0, stream>>>(
        nat, m_impl->basis_is_gfn2, m_impl->dZ.ptr, m_impl->dXyz.ptr,
        m_impl->dRepAlpha.ptr, m_impl->dRepZeff.ptr, kexp, rexp, kexp_light, m_impl->dGrad.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    // Point 2 (Claude Generated, Sep 2026): CN-onsite reads only P(mu,mu); on the pattern
    // path it comes from dSpP via the diagonal index instead of the dense buffer.
    if (use_pattern_pw) {
        k_grad_cn_onsite_spP<<<(nao + b1 - 1) / b1, b1, 0, stream>>>(
            nao, m_impl->dSpP.ptr, m_impl->dSpDiagIdx.ptr, m_impl->dKcn.ptr,
            m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr, m_impl->dEdcn.ptr);
    } else {
        k_grad_cn_onsite<<<(nao + b1 - 1) / b1, b1, 0, stream>>>(
            nao, m_impl->dP.ptr, m_impl->dKcn.ptr, m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr,
            m_impl->dEdcn.ptr);
    }
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->profMark("grad: repulsion + CN onsite");

    const dim3 block(16, 16);
    const dim3 grid((nao + block.x - 1) / block.x, (nao + block.y - 1) / block.y);
    static const bool by_ao = [] { const char* e = std::getenv("CURCUMA_GPU_GRAD_AO"); return e && *e && *e != '0'; }();
    if (!by_ao && m_impl->shpair_kind == (m_impl->sparse ? 1 : 0)) {
        Impl& I = *m_impl;
        const double *Ss = I.sparse ? I.dSpS.ptr : I.dS.ptr, *Hs = I.sparse ? I.dSpH0.ptr : I.dH0.ptr;
        const double *Ps = use_pattern_pw ? I.dSpP.ptr : I.dP.ptr, *Ws = use_pattern_pw ? I.dSpW.ptr : I.dW.ptr;
        const int bs = 256;
#define SHPAIR_RUN(LA, LB, MP)                                                                                                \
    k_grad_h0_shellpair<LA, LB, MP, 0><<<(np + bs - 1) / bs, bs, 0, stream>>>(                                                   \
        np, nao, I.sparse ? 1 : 0, use_pattern_pw ? 0 : 1, I.dShPair.ptr + o, I.dSpRow.ptr, I.dSpCol.ptr, I.dSpColPtr.ptr,    \
        Ss, Hs, Ps, Ws, I.basis_is_gfn2, I.dAo2sh.ptr, I.dAo2at.ptr, I.dShNprim.ptr, I.dShPrimOff.ptr, I.dPrimAlpha.ptr,      \
        I.dPrimCoeff.ptr, I.dShZeta.ptr, I.dShpoly.ptr, I.dKcn.ptr, I.dValence.ptr, I.dZ.ptr, I.dSE.ptr, I.dXyz.ptr,          \
        I.dVao.ptr, with_mp ? I.dVdp.ptr : nullptr, with_mp ? I.dVqp.ptr : nullptr, 0.0, 0.0, 0.0, 0,      \
        nullptr, 0.0, nullptr, I.dGrad.ptr, I.dEdcn.ptr)
#define SHPAIR_CASE(LA, LB)                                                                                                   \
    case 3 * LA + LB:                                                                                                         \
        if (with_mp) { SHPAIR_RUN(LA, LB, 1); } else { SHPAIR_RUN(LA, LB, 0); }                                               \
        break;
        for (int cl = 0; cl < 9; ++cl) {
            const int o = I.shpair_off[cl], np = I.shpair_off[cl + 1] - o;
            if (np <= 0) continue;
            switch (cl) {
                SHPAIR_CASE(0, 0) SHPAIR_CASE(0, 1) SHPAIR_CASE(0, 2)
                SHPAIR_CASE(1, 0) SHPAIR_CASE(1, 1) SHPAIR_CASE(1, 2)
                SHPAIR_CASE(2, 0) SHPAIR_CASE(2, 1) SHPAIR_CASE(2, 2)
            }
        }
#undef SHPAIR_CASE
#undef SHPAIR_RUN
    } else
    if (use_pattern_pw) {
        const int bs = 256;
        k_grad_h0_pulay_spP<<<(m_impl->sp_nnz + bs - 1) / bs, bs, 0, stream>>>(
            m_impl->sp_nnz, m_impl->dSpRow.ptr, m_impl->dSpCol.ptr, m_impl->dSpS.ptr, m_impl->dSpH0.ptr,
            m_impl->dSpP.ptr, m_impl->dSpW.ptr,
            m_impl->basis_is_gfn2, m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr, m_impl->dAng.ptr,
            m_impl->dIaoSh.ptr, m_impl->dShNprim.ptr, m_impl->dShPrimOff.ptr, m_impl->dPrimAlpha.ptr,
            m_impl->dPrimCoeff.ptr, m_impl->dShZeta.ptr, m_impl->dShpoly.ptr, m_impl->dKcn.ptr,
            m_impl->dValence.ptr, m_impl->dZ.ptr, m_impl->dSE.ptr, m_impl->dXyz.ptr,
            m_impl->dVao.ptr,
            with_mp ? m_impl->dVdp.ptr : nullptr, with_mp ? m_impl->dVqp.ptr : nullptr,
            m_impl->dGrad.ptr, m_impl->dEdcn.ptr);
    } else if (m_impl->sparse) {
        const int bs = 256;
        k_grad_h0_pulay_sp<<<(m_impl->sp_nnz + bs - 1) / bs, bs, 0, stream>>>(
            m_impl->sp_nnz, m_impl->dSpRow.ptr, m_impl->dSpCol.ptr, m_impl->dSpS.ptr, m_impl->dSpH0.ptr,
            nao, m_impl->basis_is_gfn2, m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr, m_impl->dAng.ptr,
            m_impl->dIaoSh.ptr, m_impl->dShNprim.ptr, m_impl->dShPrimOff.ptr, m_impl->dPrimAlpha.ptr,
            m_impl->dPrimCoeff.ptr, m_impl->dShZeta.ptr, m_impl->dShpoly.ptr, m_impl->dKcn.ptr,
            m_impl->dValence.ptr, m_impl->dZ.ptr, m_impl->dSE.ptr, m_impl->dXyz.ptr, m_impl->dP.ptr,
            m_impl->dW.ptr, m_impl->dVao.ptr,
            with_mp ? m_impl->dVdp.ptr : nullptr, with_mp ? m_impl->dVqp.ptr : nullptr,
            m_impl->dGrad.ptr, m_impl->dEdcn.ptr);
    } else {
        k_grad_h0_pulay<<<grid, block, 0, stream>>>(
            nao, m_impl->basis_is_gfn2, m_impl->dAo2sh.ptr, m_impl->dAo2at.ptr, m_impl->dAng.ptr,
            m_impl->dIaoSh.ptr, m_impl->dShNprim.ptr, m_impl->dShPrimOff.ptr, m_impl->dPrimAlpha.ptr,
            m_impl->dPrimCoeff.ptr, m_impl->dShZeta.ptr, m_impl->dShpoly.ptr, m_impl->dKcn.ptr,
            m_impl->dValence.ptr, m_impl->dZ.ptr, m_impl->dSE.ptr, m_impl->dXyz.ptr, m_impl->dP.ptr,
            m_impl->dS.ptr, m_impl->dH0.ptr, m_impl->dW.ptr, m_impl->dVao.ptr,
            with_mp ? m_impl->dVdp.ptr : nullptr, with_mp ? m_impl->dVqp.ptr : nullptr,
            m_impl->dGrad.ptr, m_impl->dEdcn.ptr);
    }
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->profMark(use_pattern_pw ? "grad: H0 Pulay (screened pair kernel, pattern-only P/W)"
                      : m_impl->sparse ? "grad: H0 Pulay (screened pair kernel)"
                                       : "grad: H0 Pulay (dense)");

    if (m_impl->pairShort())
        k_grad_coulomb_short<<<static_cast<unsigned>((32LL * nsh + b1 - 1) / b1), b1, 0, stream>>>(
            nsh, m_impl->basis_is_gfn2, m_impl->dSh2at.ptr, m_impl->dHardness.ptr, m_impl->dQsh.ptr, m_impl->dXyz.ptr, m_impl->dGrad.ptr);
    else
    k_grad_coulomb<<<(nsh + b1 - 1) / b1, b1, 0, stream>>>(
        nsh, m_impl->basis_is_gfn2, m_impl->dSh2at.ptr, m_impl->dHardness.ptr,
        m_impl->dQsh.ptr, m_impl->dXyz.ptr, 2.0, m_impl->dGrad.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->profMark("grad: Coulomb");

    k_grad_fix_to_double<<<(3 * nat + 255) / 256, 256, 0, stream>>>(3 * nat, m_impl->dGrad.ptr);
    k_grad_fix_to_double<<<(nat + 255) / 256, 256, 0, stream>>>(nat, m_impl->dEdcn.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;
    m_impl->dGrad.download(grad_out, 3 * nat, stream);
    m_impl->dEdcn.download(dEdcn_out, nat, stream);
    const bool ok_sync = cudaStreamSynchronize(stream) == cudaSuccess;
    m_impl->profMark("grad: download + sync");
    if (!ok_sync) return false;
    int fix_bad = 0;                                   // range / finiteness flag of the fixed-point accumulation
    if (cudaMemcpyFromSymbol(&fix_bad, g_gfix_bad, sizeof(int)) != cudaSuccess) return false;
    if (fix_bad != 0) {
        const int zero = 0;
        cudaMemcpyToSymbol(g_gfix_bad, &zero, sizeof(int));
        static bool warned = false;
        if (!warned) {
            warned = true;
            std::fprintf(stderr, "[WARN] CUDA xTB gradient: a contribution was not finite or outside the fixed-point "
                                 "range (+-2048 Eh/Bohr); the device gradient is rejected\n");
        }
        return false;
    }
    return true;
}

bool XtbGpuContext::setResidentOpenShell(double n_alpha, double n_beta)
{
    if (!ok() || m_impl->loop_nao <= 0 || n_alpha < 0.0 || n_beta < 0.0) return false;
    m_impl->loop_open = true;
    m_impl->loop_nalpha = n_alpha;
    m_impl->loop_nbeta = n_beta;
    m_impl->loop_nelec = n_alpha + n_beta;
    return true;
}

// Stage 6 (S6.1): device occupation. Component-test entry — uploads a frozen eps
// into the resident dEps, runs the single-block k_occupations, downloads occ (+
// µ, ncol). The device-driven loop (S6.5) calls the same kernel on the resident
// dEps with no upload/download. Claude Generated.
bool XtbGpuContext::occupations(const double* eps, int n, double Tele, double n_elec,
                                double* occ_out, int* ncol_out, double* mu_out)
{
    if (!ok() || n <= 0 || !eps || !occ_out) return false;
    cudaStream_t stream = m_impl->stream;
    m_impl->dEps.ensure(n);
    m_impl->dOcc.ensure(n);
    m_impl->dOccMu.ensure(1);
    m_impl->dOccNcol.ensure(1);
    m_impl->dEps.upload(eps, n, stream);

    const double kT = Tele * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;            // K → Hartree (host constant)
    const int nocc_pairs = static_cast<int>(std::floor(n_elec / 2.0));
    const int use_fermi = (Tele > 0.0) ? 1 : 0;
    const int block = 256;                            // power of two for the tree reduction
    k_occupations<<<1, block, block * sizeof(double), stream>>>(
        m_impl->dEps.ptr, m_impl->dOcc.ptr, n, kT, n_elec, nocc_pairs, use_fermi,
        m_impl->dOccMu.ptr, m_impl->dOccNcol.ptr);
    if (cudaGetLastError() != cudaSuccess) return false;

    m_impl->dOcc.download(occ_out, n, stream);
    int ncol_h = 0; double mu_h = 0.0;
    m_impl->dOccNcol.download(&ncol_h, 1, stream);
    m_impl->dOccMu.download(&mu_h, 1, stream);
    if (cudaStreamSynchronize(stream) != cudaSuccess) return false;
    if (ncol_out) *ncol_out = ncol_h;
    if (mu_out)   *mu_out   = mu_h;
    return true;
}

bool XtbGpuContext::residentBeginMultipoleComputed()
{
    const bool have_mp = m_impl && (m_impl->sparse ? !m_impl->dSpDp.empty() : !m_impl->dDpInt.empty());
    if (!ok() || m_impl->basis_nat <= 0 || !have_mp) return false;
    const int nat = m_impl->basis_nat;
    try {
        // dp_int/qp_int are already resident (computeIntegrals); dAo2at uploaded in
        // beginBasis. Allocate only the per-iteration potential / moment buffers.
        m_impl->dVdp.ensure(3 * nat);
        m_impl->dVqp.ensure(6 * nat);
        m_impl->dDpAt.ensure(3 * nat);
        m_impl->dQpAt.ensure(6 * nat);
    } catch (...) {
        return false;
    }
    m_impl->resident_nat = nat;
    return cudaStreamSynchronize(m_impl->stream) == cudaSuccess;
}

} // namespace gpu
} // namespace xtb
} // namespace curcuma

#endif // USE_CUDA
