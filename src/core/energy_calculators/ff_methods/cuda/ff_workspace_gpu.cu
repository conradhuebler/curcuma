/*
 * <FFWorkspaceGPU Implementation>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (March 2026): GPU implementation of FFWorkspaceGPU.
 *
 * This file defines:
 *   - FFWorkspaceGPUImpl   (CUDA-internal: all SoA buffers + stream)
 *   - SoA upload methods   (DispersionSoA::upload, etc.)
 *   - FFWorkspaceGPU class (constructor, calculate, postProcessCPU, getters)
 *
 * Kernel launch layout: blockDim = 256, gridDim = ceil(n/256).
 * All gradient accumulation via atomicAdd on double (requires compute ≥ 6.0).
 *
 * Reference: Spicher/Grimme J. Chem. Theory Comput. 2020 (GFN-FF)
 */

#include "src/core/energy_calculators/ff_methods/gfnff_dev_options.h"
#include "ff_workspace_gpu.h"
#include <limits>
#include "gfnff_soa.h"
#include "gfnff_kernels.cuh"
#ifndef USE_SYCL
#include "gfnff_kernels_tuned.h"   // Dec 2026: CUDA versions of the SYCL techniques
#endif

#include "../gfnff_parameters.h"
#include "../ff_terms.h"   // Bond, Angle, Dihedral, Inversion structs
#include "src/core/energy_calculators/ff_methods/gfnff_par.h"  // covalent_rad_d3

#include <cstdlib>  // (no environment variable is read here)

#include "src/core/curcuma_logger.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>
#include <thrust/device_ptr.h>
#include <thrust/execution_policy.h>
#include <thrust/gather.h>
#include <thrust/sequence.h>
#include <thrust/sort.h>
#include <thrust/transform.h>

// Matrix, Vector, SpMatrix are defined in global.h (via ff_workspace_gpu.h -> ff_workspace.h)
// global.h: Matrix = Eigen::Matrix<double, Dynamic, Dynamic, RowMajor>
// global.h: Vector = Eigen::VectorXd
// global.h: SpMatrix = Eigen::SparseMatrix<double>

// The PBC constant symbols (d_lattice, d_lattice_inv, d_has_pbc) are defined in gfnff_kernels.cu and written
// through gfnffUploadCell() there (S1, Nov 2026).

// ============================================================================
// GFN-FF covalent radii for the CN and the angle/dihedral distance damping.
// Built at init from the single source of truth GFNFFParameters::covalent_rad_d3
// (Å) so it can never drift from the CPU. See buildRcovD3Bohr() at the upload site.
// (Jul 2026) The previous hand-copied s_rcov_d3_bohr[] had drifted to the *Grimme
// D3* radii for Z>=37 (metals: Pt 1.38 vs GFN-FF 1.12 Å), so the GPU CN — and thus
// the metal bond-r0 and angle terms — diverged from the CPU by up to ~8 kcal/mol on
// MOR41 transition-metal complexes while main-group (identical radii) matched.

// ============================================================================
// GPU thread launch helpers (Phase 6: Dynamic block size optimization)
// Claude Generated (March 2026)
//
// Adaptive block sizing based on problem size for better GPU occupancy:
//   - Small problems (<256): 32 threads (1 warp)
//   - Medium problems (<1024): 128 threads (4 warps)
//   - Normal problems (<16384): 256 threads (8 warps)
//   - Large problems: 512 threads (16 warps)
//
// Warp-aligned block sizes ensure efficient reduction in blockReduceAddEnergy.
// ============================================================================

struct LaunchConfig {
    int blockSize;
    int gridSize;
};

static inline LaunchConfig getLaunchConfig(int n_elements, int block_size_override = 0) {
    LaunchConfig cfg;
    // G3a (Apr 2026): Optional fixed block size override.
    // If block_size_override > 0, use it directly (clamped 32..512).
    // If 0, fall back to adaptive logic based on problem size.
    if (block_size_override > 0) {
        cfg.blockSize = std::min(512, std::max(32, block_size_override));
    } else {
        // Adaptive block size based on problem size
        // IMPORTANT: maxBlockSize must match GFNFF_KERNEL_BOUNDS in gfnff_kernels.cuh
        // Current: __launch_bounds__(512, 2) - max 512 threads, min 2 blocks/SM
        if (n_elements < 256) {
            cfg.blockSize = 32;    // Single warp - minimal overhead for tiny problems
        } else if (n_elements < 1024) {
            cfg.blockSize = 128;   // 4 warps - good for small problems
        } else if (n_elements < 16384) {
            cfg.blockSize = 256;   // Standard - good balance for medium problems
        } else {
            cfg.blockSize = 512;   // 512 threads - maximize occupancy for large problems
        }
    }
    // Phase 8 (Claude Generated March 2026): min 1 block so n=0 launches a no-op block
    // instead of gridSize=0 (undefined in CUDA). All kernels early-return for i >= n.
    cfg.gridSize = std::max(1, (n_elements + cfg.blockSize - 1) / cfg.blockSize);
    return cfg;
}

/// GA3 (Dec 2026, Claude Generated): getLaunchConfig for a 64-bit element count (pair kernels over N (N-1)/2
/// indices; int overflowed above 46341 atoms). Same block size rule and, below 2^31 elements, the same grid.
static inline LaunchConfig getLaunchConfig64(long long n_elements, int block_size_override = 0) {
    const long long cap = 1LL << 30;   // block size rule only; the grid is formed below in 64 bit
    LaunchConfig cfg = getLaunchConfig(static_cast<int>(n_elements > cap ? cap : n_elements), block_size_override);
    cfg.gridSize = static_cast<int>(std::max<long long>(1, (n_elements + cfg.blockSize - 1) / cfg.blockSize));
    return cfg;
}

// Light variant for kernels declared with GFNFF_KERNEL_BOUNDS_LIGHT
// (__launch_bounds__(256, 4)). Caps blockSize at 256 so the runtime never
// rejects the launch with cudaErrorInvalidValue when adaptive logic would
// pick 512 for n_elements >= 16384. Use this for: k_cn_compute_pairs,
// k_logcn, k_check_dc6dcn_skip(+final), k_build_eeq_rhs,
// k_eeq_build_fragment_matrices, k_eeq_gather_rhs_fragments.
// Discovered May 2026: large mixture.xyz crashed Phase 1 because
// k_cn_compute_pairs got block=512 from getLaunchConfig at 40907 pairs.
static inline LaunchConfig getLaunchConfigLight(int n_elements, int block_size_override = 0) {
    LaunchConfig cfg = getLaunchConfig(n_elements, block_size_override);
    if (cfg.blockSize > 256) {
        cfg.blockSize = 256;
        cfg.gridSize  = std::max(1, (n_elements + cfg.blockSize - 1) / cfg.blockSize);
    }
    return cfg;
}

// Legacy helper for backward compatibility (still uses 256 as default)
static inline int gridFor(int n, int block = 256) {
    return (n + block - 1) / block;
}

// ============================================================================
// CUDA error check (host-side, after sync)
// ============================================================================

static void checkCuda(cudaError_t err, const char* msg) {
    if (err != cudaSuccess)
        throw std::runtime_error(std::string(msg) + ": " + cudaGetErrorString(err));
}

// ============================================================================
// SoA upload implementations (declared in gfnff_soa.h)
// ============================================================================

// ---------------------------------------------------------------------------
void DispersionSoA::upload(const std::vector<GFNFFDispersion>& v, cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    std::vector<int>    h_i(n), h_j(n);
    std::vector<double> h_C6(n), h_r4r2(n), h_r0sq(n), h_zeta(n), h_rcut(n);

    for (int k = 0; k < n; ++k) {
        h_i[k]    = v[k].i;
        h_j[k]    = v[k].j;
        h_C6[k]   = v[k].C6;
        h_r4r2[k] = v[k].r4r2ij;
        h_r0sq[k] = v[k].r0_squared;
        h_zeta[k] = v[k].zetac6;
        h_rcut[k] = v[k].r_cut;
    }

    idx_i.upload(h_i, stream);
    idx_j.upload(h_j, stream);
    C6.upload(h_C6, stream);
    r4r2ij.upload(h_r4r2, stream);
    r0_sq.upload(h_r0sq, stream);
    zetac6.upload(h_zeta, stream);
    r_cut.upload(h_rcut, stream);
}

// ---------------------------------------------------------------------------
void RepulsionSoA::upload(const std::vector<GFNFFRepulsion>& v, cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    std::vector<int>    h_i(n), h_j(n);
    std::vector<double> h_alpha(n), h_repab(n), h_rcut(n);

    for (int k = 0; k < n; ++k) {
        h_i[k]     = v[k].i;
        h_j[k]     = v[k].j;
        h_alpha[k] = v[k].alpha;
        h_repab[k] = v[k].repab;
        h_rcut[k]  = v[k].r_cut;
    }

    idx_i.upload(h_i, stream);
    idx_j.upload(h_j, stream);
    alpha.upload(h_alpha, stream);
    repab.upload(h_repab, stream);
    r_cut.upload(h_rcut, stream);
}

// ---------------------------------------------------------------------------
void CoulombSoA::upload(const std::vector<GFNFFCoulomb>& v, cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    std::vector<int>    h_i(n), h_j(n);
    std::vector<double> h_gamma(n), h_rcut(n);

    for (int k = 0; k < n; ++k) {
        h_i[k]     = v[k].i;
        h_j[k]     = v[k].j;
        h_gamma[k] = v[k].gamma_ij;
        h_rcut[k]  = v[k].r_cut;
    }

    idx_i.upload(h_i, stream);
    idx_j.upload(h_j, stream);
    gamma_ij.upload(h_gamma, stream);
    r_cut.upload(h_rcut, stream);
}

// ---------------------------------------------------------------------------
void BondSoA::upload(const std::vector<Bond>& v, const std::vector<int>& atom_types,
                     cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    std::vector<int>    h_i(n), h_j(n), h_nr_hb(n), h_hb_H(n);
    std::vector<double> h_r0(n), h_fc(n), h_alpha(n), h_rabshift(n), h_ff(n);
    std::vector<double> h_cnfak_i(n), h_cnfak_j(n), h_rb_i(n), h_rb_j(n);
    std::vector<double> h_hb_cn_H(n);

    for (int k = 0; k < n; ++k) {
        h_i[k]       = v[k].i;
        h_j[k]       = v[k].j;
        h_r0[k]      = v[k].r0_ij;
        h_fc[k]      = v[k].fc;
        h_alpha[k]   = v[k].exponent;
        h_rabshift[k]= v[k].rabshift;
        h_ff[k]      = v[k].ff;
        h_cnfak_i[k] = v[k].cnfak_i;
        h_cnfak_j[k] = v[k].cnfak_j;
        h_rb_i[k]    = v[k].r0_base_i;
        h_rb_j[k]    = v[k].r0_base_j;
        h_nr_hb[k]   = v[k].nr_hb;
        h_hb_cn_H[k] = v[k].hb_cn_H;
        // Determine which atom is H for HB alpha gradient
        if (v[k].nr_hb >= 1) {
            if (v[k].i < static_cast<int>(atom_types.size()) && atom_types[v[k].i] == 1)
                h_hb_H[k] = v[k].i;
            else if (v[k].j < static_cast<int>(atom_types.size()) && atom_types[v[k].j] == 1)
                h_hb_H[k] = v[k].j;
            else
                h_hb_H[k] = -1;
        } else {
            h_hb_H[k] = -1;
        }
    }

    idx_i.upload(h_i, stream);
    idx_j.upload(h_j, stream);
    r0.upload(h_r0, stream);
    fc.upload(h_fc, stream);
    alpha.upload(h_alpha, stream);
    rabshift.upload(h_rabshift, stream);
    ff.upload(h_ff, stream);
    cnfak_i.upload(h_cnfak_i, stream);
    cnfak_j.upload(h_cnfak_j, stream);
    r0_base_i.upload(h_rb_i, stream);
    r0_base_j.upload(h_rb_j, stream);
    nr_hb.upload(h_nr_hb, stream);
    hb_cn_H.upload(h_hb_cn_H, stream);
    hb_H_atom.upload(h_hb_H, stream);
}

// ---------------------------------------------------------------------------
void HBAlphaSoA::upload(const std::vector<int>& h_idx, const std::vector<int>& b_idx,
                        const std::vector<double>& rcov, cudaStream_t stream)
{
    n = static_cast<int>(h_idx.size());
    if (n == 0) return;
    idx_H.upload(h_idx, stream);
    idx_B.upload(b_idx, stream);
    rcov_sum.upload(rcov, stream);
}

// ---------------------------------------------------------------------------
void AngleSoA::upload(const std::vector<Angle>& v,
                      const std::vector<int>& atom_types,
                      cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    const int nat = static_cast<int>(atom_types.size());
    std::vector<int>    h_i(n), h_j(n), h_k(n);
    std::vector<int>    h_ati(n), h_atj(n), h_atk(n);
    std::vector<double> h_fc(n), h_th(n);

    for (int m = 0; m < n; ++m) {
        h_i[m]   = v[m].i;
        h_j[m]   = v[m].j;
        h_k[m]   = v[m].k;
        h_ati[m] = (v[m].i < nat) ? atom_types[v[m].i] : 0;
        h_atj[m] = (v[m].j < nat) ? atom_types[v[m].j] : 0;
        h_atk[m] = (v[m].k < nat) ? atom_types[v[m].k] : 0;
        h_fc[m]  = v[m].fc;
        h_th[m]  = v[m].theta0_ijk;
    }

    idx_i.upload(h_i, stream); idx_j.upload(h_j, stream); idx_k.upload(h_k, stream);
    ati.upload(h_ati, stream); atj.upload(h_atj, stream); atk.upload(h_atk, stream);
    fc.upload(h_fc, stream);
    theta0.upload(h_th, stream);
}

// ---------------------------------------------------------------------------
void DihedralSoA::upload(const std::vector<Dihedral>& standard,
                         const std::vector<Dihedral>& extra,
                         const std::vector<int>& atom_types,
                         cudaStream_t stream)
{
    const int ns  = static_cast<int>(standard.size());
    const int ne  = static_cast<int>(extra.size());
    n = ns + ne;
    if (n == 0) return;

    const int nat = static_cast<int>(atom_types.size());
    std::vector<int>    h_i(n), h_j(n), h_k(n), h_l(n);
    std::vector<int>    h_ati(n), h_atj(n), h_atk(n), h_atl(n);
    std::vector<double> h_V(n), h_phi0(n), h_nper(n);
    std::vector<int>    h_isnci(n);

    auto fill = [&](int offset, const std::vector<Dihedral>& v) {
        for (int m = 0; m < static_cast<int>(v.size()); ++m) {
            const int idx = offset + m;
            h_i[idx]     = v[m].i;  h_j[idx] = v[m].j;
            h_k[idx]     = v[m].k;  h_l[idx] = v[m].l;
            h_ati[idx]   = (v[m].i < nat) ? atom_types[v[m].i] : 0;
            h_atj[idx]   = (v[m].j < nat) ? atom_types[v[m].j] : 0;
            h_atk[idx]   = (v[m].k < nat) ? atom_types[v[m].k] : 0;
            h_atl[idx]   = (v[m].l < nat) ? atom_types[v[m].l] : 0;
            h_V[idx]     = v[m].V;
            h_phi0[idx]  = v[m].phi0;
            h_nper[idx]  = v[m].n;
            h_isnci[idx] = v[m].is_nci ? 1 : 0;
        }
    };

    fill(0,  standard);
    fill(ns, extra);

    idx_i.upload(h_i, stream); idx_j.upload(h_j, stream);
    idx_k.upload(h_k, stream); idx_l.upload(h_l, stream);
    ati.upload(h_ati, stream); atj.upload(h_atj, stream);
    atk.upload(h_atk, stream); atl.upload(h_atl, stream);
    V.upload(h_V, stream);
    phi0.upload(h_phi0, stream);
    n_period.upload(h_nper, stream);
    is_nci.upload(h_isnci, stream);
}

// ---------------------------------------------------------------------------
void InversionSoA::upload(const std::vector<Inversion>& v,
                           const std::vector<int>& atom_types,
                           cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    const int nat = static_cast<int>(atom_types.size());
    std::vector<int>    h_i(n), h_j(n), h_k(n), h_l(n), h_pt(n);
    std::vector<int>    h_ati(n), h_atj(n), h_atk(n), h_atl(n);
    std::vector<double> h_fc(n), h_om(n), h_C0(n), h_C1(n), h_C2(n);

    for (int m = 0; m < n; ++m) {
        h_i[m]  = v[m].i;  h_j[m] = v[m].j;
        h_k[m]  = v[m].k;  h_l[m] = v[m].l;
        h_ati[m] = (v[m].i < nat) ? atom_types[v[m].i] : 0;
        h_atj[m] = (v[m].j < nat) ? atom_types[v[m].j] : 0;
        h_atk[m] = (v[m].k < nat) ? atom_types[v[m].k] : 0;
        h_atl[m] = (v[m].l < nat) ? atom_types[v[m].l] : 0;
        h_fc[m] = v[m].fc;
        h_om[m] = v[m].omega0;
        h_C0[m] = v[m].C0;
        h_C1[m] = v[m].C1;
        h_C2[m] = v[m].C2;
        h_pt[m] = v[m].potential_type;
    }

    idx_i.upload(h_i, stream); idx_j.upload(h_j, stream);
    idx_k.upload(h_k, stream); idx_l.upload(h_l, stream);
    ati.upload(h_ati, stream); atj.upload(h_atj, stream);
    atk.upload(h_atk, stream); atl.upload(h_atl, stream);
    fc.upload(h_fc, stream);
    omega0.upload(h_om, stream);
    C0.upload(h_C0, stream);
    C1.upload(h_C1, stream);
    C2.upload(h_C2, stream);
    potential_type.upload(h_pt, stream);
}

// ---------------------------------------------------------------------------
void STorsionSoA::upload(const std::vector<GFNFFSTorsion>& v, cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    std::vector<int>    h_i(n), h_j(n), h_k(n), h_l(n);
    std::vector<double> h_eref(n);

    for (int m = 0; m < n; ++m) {
        h_i[m]    = v[m].i;
        h_j[m]    = v[m].j;
        h_k[m]    = v[m].k;
        h_l[m]    = v[m].l;
        h_eref[m] = v[m].erefhalf;
    }

    idx_i.upload(h_i, stream);  idx_j.upload(h_j, stream);
    idx_k.upload(h_k, stream);  idx_l.upload(h_l, stream);
    erefhalf.upload(h_eref, stream);
}

// ---------------------------------------------------------------------------
void BATMSoA::upload(const std::vector<GFNFFBatmTriple>& v, cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    std::vector<int>    h_i(n), h_j(n), h_k(n);
    std::vector<double> h_zi(n), h_zj(n), h_zk(n);

    for (int m = 0; m < n; ++m) {
        h_i[m]  = v[m].i;
        h_j[m]  = v[m].j;
        h_k[m]  = v[m].k;
        h_zi[m] = v[m].zb3atm_i;
        h_zj[m] = v[m].zb3atm_j;
        h_zk[m] = v[m].zb3atm_k;
    }

    idx_i.upload(h_i, stream);  idx_j.upload(h_j, stream);  idx_k.upload(h_k, stream);
    zb3atm_i.upload(h_zi, stream);
    zb3atm_j.upload(h_zj, stream);
    zb3atm_k.upload(h_zk, stream);
}

// ---------------------------------------------------------------------------
void ATMSoA::upload(const std::vector<ATMTriple>& v,
                     const std::vector<int>& atom_types,
                     cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    const int nat = static_cast<int>(atom_types.size());
    std::vector<int>    h_i(n), h_j(n), h_k(n);
    std::vector<int>    h_ati(n), h_atj(n), h_atk(n);
    std::vector<double> h_c6ij(n), h_c6ik(n), h_c6jk(n);
    std::vector<double> h_s9(n), h_a1(n), h_a2(n), h_alp(n), h_tscale(n);

    for (int m = 0; m < n; ++m) {
        h_i[m]      = v[m].i;
        h_j[m]      = v[m].j;
        h_k[m]      = v[m].k;
        h_ati[m]    = (v[m].i < nat) ? atom_types[v[m].i] : 0;
        h_atj[m]    = (v[m].j < nat) ? atom_types[v[m].j] : 0;
        h_atk[m]    = (v[m].k < nat) ? atom_types[v[m].k] : 0;
        h_c6ij[m]   = v[m].C6_ij;
        h_c6ik[m]   = v[m].C6_ik;
        h_c6jk[m]   = v[m].C6_jk;
        h_s9[m]     = v[m].s9;
        h_a1[m]     = v[m].a1;
        h_a2[m]     = v[m].a2;
        h_alp[m]    = v[m].alp;
        h_tscale[m] = v[m].triple_scale;
    }

    idx_i.upload(h_i, stream);  idx_j.upload(h_j, stream);  idx_k.upload(h_k, stream);
    ati.upload(h_ati, stream);  atj.upload(h_atj, stream);  atk.upload(h_atk, stream);
    C6_ij.upload(h_c6ij, stream);
    C6_ik.upload(h_c6ik, stream);
    C6_jk.upload(h_c6jk, stream);
    s9.upload(h_s9, stream);
    a1.upload(h_a1, stream);
    a2.upload(h_a2, stream);
    alp.upload(h_alp, stream);
    triple_scale.upload(h_tscale, stream);
}

// ---------------------------------------------------------------------------
void XBondSoA::upload(const std::vector<GFNFFHalogenBond>& v,
                       const std::vector<int>& atom_types,
                       cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    const int nat = static_cast<int>(atom_types.size());
    std::vector<int>    h_i(n), h_j(n), h_k(n);
    std::vector<int>    h_eA(n), h_eB(n);
    std::vector<double> h_qX(n), h_qB(n), h_aX(n), h_rcut(n);

    for (int m = 0; m < n; ++m) {
        h_i[m]    = v[m].i;   // donor A
        h_j[m]    = v[m].j;   // halogen X
        h_k[m]    = v[m].k;   // acceptor B
        h_eA[m]   = (v[m].i < nat) ? atom_types[v[m].i] : 0;
        h_eB[m]   = (v[m].k < nat) ? atom_types[v[m].k] : 0;
        h_qX[m]   = v[m].q_X;
        h_qB[m]   = v[m].q_B;
        h_aX[m]   = v[m].acidity_X;
        h_rcut[m] = v[m].r_cut;
    }

    idx_i.upload(h_i, stream);  idx_j.upload(h_j, stream);  idx_k.upload(h_k, stream);
    elem_A.upload(h_eA, stream);  elem_B.upload(h_eB, stream);
    q_X.upload(h_qX, stream);
    q_B.upload(h_qB, stream);
    acidity_X.upload(h_aX, stream);
    r_cut.upload(h_rcut, stream);
}

// ---------------------------------------------------------------------------
void HBondSoA::upload(const std::vector<GFNFFHydrogenBond>& v,
                       const std::vector<int>& atom_types,
                       cudaStream_t stream)
{
    n = static_cast<int>(v.size());
    if (n == 0) return;

    const int nat = static_cast<int>(atom_types.size());
    std::vector<int>    h_i(n), h_j(n), h_k(n);
    std::vector<int>    h_eA(n), h_eB(n), h_case(n);
    std::vector<double> h_qH(n), h_qA(n), h_qB(n);
    std::vector<double> h_basA(n), h_basB(n), h_aciA(n), h_aciB(n);
    std::vector<double> h_rcut(n);
    std::vector<int>    h_nbB_offset(n), h_nbB_count(n);
    std::vector<int>    h_acc_parent(n);
    std::vector<int>    h_nbC_offset(n), h_nbC_count(n);
    std::vector<double> h_repz(n);

    // First pass: count total neighbors
    int total_B = 0, total_C = 0;
    for (int m = 0; m < n; ++m) {
        total_B += static_cast<int>(v[m].neighbors_B.size());
        total_C += static_cast<int>(v[m].neighbors_C.size());
    }

    std::vector<int> h_nbB_flat(total_B);
    std::vector<int> h_nbC_flat(total_C);
    int offB = 0, offC = 0;

    for (int m = 0; m < n; ++m) {
        h_i[m]     = v[m].i;   // donor A
        h_j[m]     = v[m].j;   // hydrogen H
        h_k[m]     = v[m].k;   // acceptor B
        h_eA[m]    = (v[m].i < nat) ? atom_types[v[m].i] : 0;
        h_eB[m]    = (v[m].k < nat) ? atom_types[v[m].k] : 0;
        h_qH[m]    = v[m].q_H;
        h_qA[m]    = v[m].q_A;
        h_qB[m]    = v[m].q_B;
        h_basA[m]  = v[m].basicity_A;
        h_basB[m]  = v[m].basicity_B;
        h_aciA[m]  = v[m].acidity_A;
        h_aciB[m]  = v[m].acidity_B;
        h_rcut[m]  = v[m].r_cut;
        h_case[m]  = v[m].case_type;
        h_acc_parent[m] = v[m].acceptor_parent_index;

        // repz_B for case 4
        int zB = (v[m].k < nat) ? atom_types[v[m].k] : 0;
        h_repz[m] = (zB >= 1 && zB <= 86) ? GFNFFParameters::repz[zB - 1] : 1.0;

        // Pack neighbors_B
        h_nbB_offset[m] = offB;
        h_nbB_count[m]  = static_cast<int>(v[m].neighbors_B.size());
        for (int nb : v[m].neighbors_B) h_nbB_flat[offB++] = nb;

        // Pack neighbors_C
        h_nbC_offset[m] = offC;
        h_nbC_count[m]  = static_cast<int>(v[m].neighbors_C.size());
        for (int nb : v[m].neighbors_C) h_nbC_flat[offC++] = nb;
    }

    total_nb_B = total_B;
    total_nb_C = total_C;

    idx_i.upload(h_i, stream);  idx_j.upload(h_j, stream);  idx_k.upload(h_k, stream);
    elem_A.upload(h_eA, stream);  elem_B.upload(h_eB, stream);
    q_H.upload(h_qH, stream);  q_A.upload(h_qA, stream);  q_B.upload(h_qB, stream);
    basicity_A.upload(h_basA, stream);  basicity_B.upload(h_basB, stream);
    acidity_A.upload(h_aciA, stream);   acidity_B.upload(h_aciB, stream);
    r_cut.upload(h_rcut, stream);
    case_type.upload(h_case, stream);
    nb_B_offset.upload(h_nbB_offset, stream);
    nb_B_count.upload(h_nbB_count, stream);
    if (total_B > 0) nb_B_flat.upload(h_nbB_flat, stream);
    acceptor_parent.upload(h_acc_parent, stream);
    nb_C_offset.upload(h_nbC_offset, stream);
    nb_C_count.upload(h_nbC_count, stream);
    if (total_C > 0) nb_C_flat.upload(h_nbC_flat, stream);
    repz_B.upload(h_repz, stream);
}

// ============================================================================
// FFWorkspaceGPUImpl — CUDA-internal state (not visible outside this .cu)
// ============================================================================

/// VRAM report switch (Claude Generated, Dec 2026): -gfnff.dev_vram=1 or verbosity >= 3. Output only.
static bool vramReportEnabled(int verbosity)
{
    static const bool env = [] { const char* e = curcuma::gfnff::devopt("dev_vram"); return e && *e && *e != '0'; }();
    return env || verbosity >= 3;
}

/// Bytes held by CudaBuffers (element count times element size). Claude Generated (Dec 2026, VRAM report).
template <class T>
static size_t wsBufBytes(const CudaBuffer<T>& b) { return b.ptr ? static_cast<size_t>(b.n) * sizeof(T) : 0; }
template <class... B>
static size_t wsBufSum(const B&... b) { return (size_t{0} + ... + wsBufBytes(b)); }

/// Claude Generated (Oct 2026): buffers of the device-side H-bond detection (detectHBondsOnDevice()).
struct HBDetectDev {
    CudaBuffer<double> bas, aci, q, repz;
    CudaBuffer<char>   ab_ok;
    CudaBuffer<int>    hyd_list, bond_off, bond_idx, hyd_off, hyd_idx, nbr_off, nbr_idx;
    CudaBuffer<int>    counter, ct, par, perm, ab_counter, ab_i, ab_j;
    CudaBuffer<float>  fx, fy, fz;
    int ab_cap = 0;
    CudaBuffer<long long> key;
    int cap = 0;
    CudaBuffer<int>    hnb_cnt, hnb_off, hnb_idx;   ///< L1 (Nov 2026): hydrogens near each AB atom (k_hb_hnb)
};

/// Launch shape of the all-pairs list kernels: the SYCL versions (sycl/gfnff_kernels_sycl.cu) take one row i per sub-group of 32,
/// blocks of 256; the CUDA ones one pair per thread or one row per block. Claude Generated (Dec 2026).
#ifdef USE_SYCL
constexpr bool kListRowPerWarp = true;
#else
constexpr bool kListRowPerWarp = false;
#endif

struct FFWorkspaceGPUImpl {
    // Static SoA buffers (uploaded once at construction)
    DispersionSoA  disp;            ///< D4 dispersion pairs
    RepulsionSoA   bonded_rep;      ///< Bonded repulsion pairs
    RepulsionSoA   nonbonded_rep;   ///< Non-bonded repulsion pairs
    CoulombSoA     coulomb;         ///< Coulomb pairs (gamma + cutoff only; charges dynamic)
    // Claude Generated (Sep 2026): implicit all-pairs Coulomb (no pair list).
    bool               coulomb_implicit = false;
    double             coulomb_rcut = std::numeric_limits<double>::infinity();  // no cutoff (Sep 2026)
    // (per-atom alpeeq: the existing self-energy buffer d_coul_alp, same values)
    BondSoA        bonds;           ///< Bond stretching
    AngleSoA       angles;          ///< Angle bending
    DihedralSoA    dihedrals;       ///< Standard + extra torsions (combined)
    InversionSoA   inversions;      ///< Out-of-plane inversions

    // Phase 2 SoA buffers (March 2026): formerly CPU residual, now all GPU
    STorsionSoA    storsions;       ///< Triple bond torsions
    BATMSoA        batm;            ///< Bonded ATM 3-body
    ATMSoA         atm;             ///< Axilrod-Teller-Muto 3-body dispersion
    XBondSoA       xbonds;          ///< Halogen bonds
    HBondSoA       hbonds;          ///< Hydrogen bonds
    /// Claude Generated (Oct 2026): [>= hbonds.n] energy of each HB triple, written by k_hbonds only while
    /// setRecordHBondEnergies(true); allocated on first use, never otherwise.
    CudaBuffer<double> hb_triple_energy;
    HBDetectDev    hbdet;           ///< device-side H-bond detection buffers (Oct 2026)

    // Dynamic buffers (reset + upload each calculation step)
    CoordSoA    coords;      ///< Current geometry SoA (x[N], y[N], z[N]) — Phase 10, March 2026
    CudaBuffer<double> d_charges;   ///< [N] EEQ charges
    CudaBuffer<double> d_cn;        ///< [N] D3 coordination numbers
    CudaBuffer<double> d_topo_charges; ///< [N] topology charges (for BATM)
    CudaBuffer<double> d_grad;      ///< [N*3] gradient output (atomicAdd)
    CudaBuffer<double> d_dEdcn;     ///< [N] bond dE/dCN (atomicAdd)
    CudaBuffer<double> d_dlogdcn;  ///< [N] logistic squashing factor for CN chain-rule
    CudaBuffer<double> d_energy;    ///< [1] total GPU energy (atomicAdd)

    // CN chain-rule pair list (uploaded once, used every step)
    CudaBuffer<int>    d_cn_idx_i;     ///< [n_cn_pairs]
    CudaBuffer<int>    d_cn_idx_j;     ///< [n_cn_pairs]
    CudaBuffer<double> d_cn_rcov_sum;  ///< [n_cn_pairs]
    int                n_cn_pairs = 0;
    CudaBuffer<int>    d_cn_pair_counter; ///< [1] atomic counter for on-GPU pair generation (Apr 2026)

    // HB alpha chain-rule: per-atom zz accumulator + HB neighbor pair list
    CudaBuffer<double> d_zz_hb;        ///< [N] per-atom zz accumulator (zeroed each step)
    HBAlphaSoA         hb_alpha;       ///< (H, B) pairs for alpha gradient
    CudaBuffer<double> d_hb_cn_per_atom; ///< [N] per-H accumulator for HB CN (Apr 2026)

    // Coulomb self-energy parameters (uploaded once)
    // WP5-B (May 2026): d_coul_cnf removed — topology-constant eeq_topo.d_cnf is used
    // directly by k_coulomb_postprocess, eliminating per-step H2D copy.
    CudaBuffer<double> d_coul_chi_base; ///< [N]
    CudaBuffer<double> d_coul_gam;      ///< [N]
    CudaBuffer<double> d_coul_alp;      ///< [N]
    // Claude Generated (Sep 2026, F-3): multi-GPU Coulomb split
    struct CoulSplitPart {
        int dev = -1, t0 = 0, t1 = 0;
        cudaStream_t stream = nullptr;
        cudaEvent_t  done   = nullptr;
        CudaBuffer<double> x, y, z, q, alp, grad, E;
        CudaBuffer<int> tiles;
    };
    int own_device = -1;
    bool pbc_active = false;
    double pbc_L[3] = { 0, 0, 0 };   ///< orthorhombic edge lengths in Bohr, 0: no cell or not orthorhombic (cell lists off)
    // short (H, B) list built on the device (updateHBAlphaOnDevice), Claude Generated (Dec 2026)
    CudaBuffer<int> hba_off, hba_A, hba_slot, hba_H, hba_has, hba_counter;
    int  hba_keys = -1;                    ///< -1 not prepared, 0 not usable for this topology, 1 ready
    long hba_cn_build = -1;                ///< cnPairListBuilds() the list belongs to; -1: the list came from the host
    bool hb_triples_on_host = true;        ///< false: detectHBondsOnDevice() does not download the triples
    CudaBuffer<float4> d_sphere, d_sphere_h;          ///< SYCL: spheres around 32 atoms / 32 hydrogens for the list searches
    double pbc_skew_w[3] = { 0, 0, 0 };   ///< skewed cell: perpendicular widths 1/|row a of Ainv| (Bohr), else 0 (Dec 23, 2026)
    double pbc_skew_A[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };   ///< skewed cell: the uploaded lattice (HbSkewF pre-screen)
    CudaBuffer<int> hb_cid, hb_atom, hb_cell_start;   ///< scratch of the H-bond cell lists
    FFWorkspaceGPU::HbSearchStats hb_stats;   ///< search route of detectHBondsOnDevice (tests, Dec 23, 2026)
    std::vector<int> coul_split_devs;
    int coul_split_min_atoms = 0;
    bool disp_split_wanted = true;               ///< false: the D4 list stays compact (SYCL: split by launchDispCompactHelpers)
    std::vector<std::unique_ptr<CoulSplitPart>> coul_parts;
    int coul_split_natoms = -1;
    int coul_own_tiles = 0;
    CudaBuffer<double> d_coul_part_grad;   ///< [nparts * 3N] partial gradients from the helpers
    CudaBuffer<double> d_coul_part_E;      ///< [nparts]
    cudaEvent_t ev_coul = nullptr;
    bool coul_split_failed = false;
    std::string coul_split_status;
    long coul_split_calls = 0;
    void releaseCoulSplit() {
        for (auto& pp : coul_parts) {
            if (!pp) continue;
            cudaSetDevice(pp->dev);
            pp->x.free(); pp->y.free(); pp->z.free(); pp->q.free(); pp->alp.free();
            pp->grad.free(); pp->E.free(); pp->tiles.free();
            if (pp->done)   cudaEventDestroy(pp->done);
            if (pp->stream) cudaStreamDestroy(pp->stream);
        }
        coul_parts.clear();
        if (own_device >= 0) cudaSetDevice(own_device);
        d_coul_part_grad.free(); d_coul_part_E.free();
        coul_split_natoms = -1;
    }
    // Claude Generated (Oct 2026): multi-GPU dispersion split (contiguous pair ranges per device).
    /// Oct 2026: partner tables of the tabulated dc6dcn kernel for the device that owns the buffers.
    struct Dc6Tab {
        CudaBuffer<double> A, W;
        CudaBuffer<int> atype_idx, type_z;
        int nt = 0;
        bool ok() const { return nt > 0; }
        /// Types and buffers for the atoms in `z` (atomic numbers); nt = 0 if more than max_types are present.
        void prepare(const std::vector<int>& z, int max_types)
        {
            nt = 0;
            std::vector<int> types;
            for (int e : z)
                if (std::find(types.begin(), types.end(), e) == types.end()) types.push_back(e);
            std::sort(types.begin(), types.end());
            if (static_cast<int>(types.size()) > max_types || types.empty()) return;
            std::vector<int> idx(z.size());
            for (size_t a = 0; a < z.size(); ++a)
                idx[a] = static_cast<int>(std::find(types.begin(), types.end(), z[a]) - types.begin());
            nt = static_cast<int>(types.size());
            atype_idx.upload(idx);
            type_z.upload(types);
            A.alloc(static_cast<int>(z.size()) * nt * D4_MAX_REF);
            W.alloc(static_cast<int>(z.size()) * nt * D4_MAX_REF);
        }
        void release() { A.free(); W.free(); atype_idx.free(); type_z.free(); nt = 0; }
    };
    Dc6Tab dc6tab;                         ///< own device
    std::vector<int> host_atom_types;      ///< atomic numbers, kept for Dc6Tab::prepare
    bool dc6_tab_enabled = true;           ///< -gfnff.dev_dc6dcn_tables=0 restores k_dc6dcn_per_pair
    // GA2 (Dec 2026, Claude Generated): compact D4 list, see generateDispersionPairListOnGPU. While disp_compact is
    // set, disp.idx_i/idx_j hold the pairs and the seven double columns of DispersionSoA are empty.
    bool   disp_compact = false;
    bool   disp_compact_allowed = true;    ///< false once helper devices exist (the dispersion split copies full columns)
    bool   disp_pair_fp32 = false;         ///< PARAM gpu_d4_fp32
    int    disp_compact_rows = 0;          ///< rows (atoms) of the compact list = length of d_disp_row_off
    double disp_compact_rcut = 0.0;        ///< the r_cut every pair of the full list would hold
    CudaBuffer<double> d_disp_r4r2_tab, d_disp_r0sq_tab;   ///< [nt * nt] per ordered element-type pair
#ifdef USE_SYCL
    CudaBuffer<double> d_disp_soa;         ///< [((nt + 1) * MAX_REF + 3) * N] W, dgw reordered and forces on j (k_disp_soa_sycl), written every step
    CudaBuffer<double> d_rep_soa;          ///< [3 N] forces on j of the non-bonded repulsion, x, y, z apart (k_repulsion_soa_sycl)
#else
    CudaBuffer<unsigned long long> d_cu_disp_fj, d_cu_rep_fj;   ///< [3 N] fixed-point forces on j, x, y, z apart (CUDA, Dec 2026); zero between uses
#endif
    std::string disp_compact_off;          ///< why the last build stayed full (diagnostics)
    // Dec 2026 (Claude Generated): split of the compact D4 list over helper devices, see launchDispCompactHelpers
    struct DispCompactPart {
        int dev = -1, n = 0;
        long weights_gen = -1;             ///< disp_weights_gen the tables of this device belong to
        cudaStream_t stream = nullptr;
        cudaEvent_t  done   = nullptr;
        CudaBuffer<int> row_off, idx_j, atom_types, atype_idx, type_z;
        CudaBuffer<double> x, y, z, cn, gw, dgw, c6flat, A, W, soa, r4r2, r0sq, zeta, grad, dEdcn, E;
    };
    std::vector<std::unique_ptr<DispCompactPart>> dcomp_parts;
    CudaBuffer<int> d_dcomp_row_off;       ///< row starts of the own share, empty rows behind it
    CudaBuffer<double> d_dcomp_grad, d_dcomp_dEdcn, d_dcomp_E;   ///< results of the helpers
    cudaEvent_t ev_dcomp = nullptr;
    int  dcomp_own_n = 0;                  ///< list entries of the own device
    long dcomp_calls = 0;
    long dcomp_gen = -1;                   ///< disp_gen the helper lists belong to
    bool dcomp_failed = false, dcomp_pending = false;   ///< pending: helpers launched, results not added yet
    long disp_weights_gen = 0;             ///< bumped whenever d_gw / d_dgw change
    const double* disp_weights_cn = nullptr;   ///< CN they were made from on this device; nullptr: uploaded by the host
    std::vector<double> refcn_host;        ///< table of k_gaussian_weights for the helpers
    void releaseDispCompactSplit() {
        for (auto& pp : dcomp_parts) {
            if (!pp) continue;
            cudaSetDevice(pp->dev);
            if (pp->stream) cudaStreamSynchronize(pp->stream);
            for (auto* b : { &pp->row_off, &pp->idx_j, &pp->atom_types, &pp->atype_idx, &pp->type_z }) b->free();
            for (auto* b : { &pp->x, &pp->y, &pp->z, &pp->cn, &pp->gw, &pp->dgw, &pp->c6flat, &pp->A, &pp->W, &pp->soa, &pp->r4r2,
                             &pp->r0sq, &pp->zeta, &pp->grad, &pp->dEdcn, &pp->E }) b->free();
            if (pp->done)   cudaEventDestroy(pp->done);
            if (pp->stream) cudaStreamDestroy(pp->stream);
        }
        dcomp_parts.clear();
        if (own_device >= 0) cudaSetDevice(own_device);
        dcomp_gen = -1; dcomp_own_n = 0; dcomp_pending = false;
    }

    // Claude Generated (Dec 2026): split of the non-bonded repulsion and H-bond lists over the helper devices, see
    // launchListSplitHelpers. Both lists are sorted by atom, so a contiguous range is a set of atoms.
    struct ListPart {
        int dev = -1, rn = 0, hn = 0;
        cudaStream_t stream = nullptr;
        cudaEvent_t  done   = nullptr;
        CudaBuffer<double> x, y, z, grad, Erep, Ehb;
        CudaBuffer<int>    ri, rj;
        CudaBuffer<double> ralpha, rrepab, rcut;
        CudaBuffer<int>    hi, hj, hk, eA, eB, ct, par, obB, cnB, fB, obC, cnC, fC;
        CudaBuffer<double> qH, qA, qB, basA, basB, aciA, aciB, hcut, repz;
    };
    std::vector<std::unique_ptr<ListPart>> list_parts;
    CudaBuffer<double> d_lpart_grad, d_lpart_Erep, d_lpart_Ehb;
    cudaEvent_t ev_list = nullptr;
    long rep_gen = 0, hb_gen = 0;              ///< bumped with every new content of the two lists
    long list_rep_gen = -1, list_hb_gen = -1;  ///< content the helpers hold
    int  list_rep_own = 0, list_hb_own = 0;    ///< leading entries the own device computes
    bool list_pending = false, list_rep_used = false, list_hb_used = false, list_failed = false;
    long list_calls = 0;
    void releaseListSplit() {
        for (auto& pp : list_parts) {
            if (!pp) continue;
            cudaSetDevice(pp->dev);
            if (pp->stream) cudaStreamSynchronize(pp->stream);
            auto& P = *pp;
            for (auto* b : { &P.x, &P.y, &P.z, &P.grad, &P.Erep, &P.Ehb, &P.ralpha, &P.rrepab, &P.rcut, &P.qH, &P.qA, &P.qB,
                             &P.basA, &P.basB, &P.aciA, &P.aciB, &P.hcut, &P.repz }) b->free();
            for (auto* b : { &P.ri, &P.rj, &P.hi, &P.hj, &P.hk, &P.eA, &P.eB, &P.ct, &P.par, &P.obB, &P.cnB, &P.fB, &P.obC,
                             &P.cnC, &P.fC }) b->free();
            if (P.done)   cudaEventDestroy(P.done);
            if (P.stream) cudaStreamDestroy(P.stream);
        }
        list_parts.clear();
        if (own_device >= 0) cudaSetDevice(own_device);
        list_rep_gen = list_hb_gen = -1; list_pending = list_rep_used = list_hb_used = false;
    }

    struct DispSplitPart {
        int dev = -1, p0 = 0, p1 = 0;
        cudaStream_t stream = nullptr;
        cudaEvent_t  done   = nullptr;
        CudaBuffer<int> idx_i, idx_j, atom_types;
        CudaBuffer<double> C6, r4r2ij, r0_sq, zetac6, r_cut, dc6ij, dc6ji;
        CudaBuffer<double> x, y, z, gw, dgw, c6flat, grad, dEdcn, E;
        Dc6Tab tab;
    };
    std::vector<std::unique_ptr<DispSplitPart>> disp_parts;
    long disp_gen = 0;                 ///< bumped whenever the dispersion pair list is replaced
    long disp_split_gen = -1;          ///< disp_gen the helper copies belong to
    int  disp_own_n = 0;               ///< pairs [0, disp_own_n) stay on the own device
    int  disp_split_natoms = -1;
    bool disp_split_failed = false;
    std::string disp_split_status;
    long disp_split_calls = 0;
    std::vector<int> refn_host;        ///< refn table as uploaded to the own device's constant memory
    CudaBuffer<double> d_disp_part_grad, d_disp_part_dEdcn, d_disp_part_E;
    cudaEvent_t ev_disp_in = nullptr;
    void releaseDispSplit() {
        for (auto& pp : disp_parts) {
            if (!pp) continue;
            cudaSetDevice(pp->dev);
            pp->idx_i.free(); pp->idx_j.free(); pp->atom_types.free();
            pp->C6.free(); pp->r4r2ij.free(); pp->r0_sq.free(); pp->zetac6.free(); pp->r_cut.free();
            pp->dc6ij.free(); pp->dc6ji.free(); pp->x.free(); pp->y.free(); pp->z.free();
            pp->tab.release();
            pp->gw.free(); pp->dgw.free(); pp->c6flat.free(); pp->grad.free(); pp->dEdcn.free(); pp->E.free();
            if (pp->done)   cudaEventDestroy(pp->done);
            if (pp->stream) cudaStreamDestroy(pp->stream);
        }
        disp_parts.clear();
        if (own_device >= 0) cudaSetDevice(own_device);
        d_disp_part_grad.free(); d_disp_part_dEdcn.free(); d_disp_part_E.free();
        disp_split_gen = -1; disp_split_natoms = -1; disp_own_n = 0;
    }
    // Claude Generated (Sep 2026): tile-pair list for k_coulomb_tiles (bi <= bj, GFNFF_COUL_TILE atoms)
    CudaBuffer<int>    d_coul_tiles;    ///< [2*coul_ntiles]
    int                coul_ntiles = 0;
    int                coul_tiles_natoms = -1;
    bool               coul_self_on_gpu = false;
    bool               use_mixed_precision = false;  ///< INACTIVE (2026-12-05): no caller sets it, so the *_mixed
                                                     ///< kernels never run; switch: none (K15, TODO.md section 7)

    // GPU topology displacement check buffers (Claude Generated March 2026)
    RefCoordSoA ref_coords;  ///< Reference geometry SoA (rx[N], ry[N], rz[N]) — Phase 10, March 2026
    CudaBuffer<int>    d_disp_flag;       ///< [1] exceeded flag for displacement check
    RefCoordSoA        cn_ref_coords;     ///< K1 (Oct 2026): geometry of the last CN pair-list build
    CudaBuffer<double> d_disp_zeta_atom;  ///< L1 (Nov 2026): [N] per-atom D4 charge scaling (k_disp_atom_zeta)
    CudaBuffer<int>    d_cn_disp_flag;    ///< K1 (Oct 2026): [1] flag for cnPairListStale()

    // GPU CN computation buffers (Phase 1: GPU migration)
    // Claude Generated (March 2026): CN computed entirely on GPU
    CudaBuffer<double> d_cn_raw;        ///< [N] raw CN values (erf sum)
    CudaBuffer<double> d_cn_final;       ///< [N] log-transformed CN values
    CudaBuffer<int>    d_atom_types;    ///< [N] atomic numbers for CN lookup

    // WP5-C (May 2026): GPU-side D4 dc6dcn skip-check buffers
    CudaBuffer<double> d_cn_d4_ref;        ///< [N] CN snapshot from previous step
    CudaBuffer<double> d_dc6dcn_block_max; ///< [max_blocks] per-block max for reduction
    CudaBuffer<int>    d_dc6dcn_skip;      ///< [1] skip flag (0 = recompute, 1 = skip)
    int*               h_dc6dcn_skip = nullptr; ///< Pinned host buffer for async D2H
    int*               h_fix_bad = nullptr;     ///< pinned read-back of d_gfnff_fix_bad (parity item 12)
    long               fix_bad_steps = 0;       ///< steps with a non-finite / out-of-range fixed-point contribution
    /// Claude Generated (Dec 2026): the flag is a symbol per device. h_fix_bad[0] is this device, [1 + 8 kind + h] helper h of
    /// split `kind` (0 Coulomb, 1 dispersion, 2 compact dispersion, 3 repulsion/H bonds); one slot per stream, so no read
    /// taken before another stream's kernel overwrites its bit. Call with the helper's device current, after its kernels.
    static constexpr int FIX_SLOTS = 1 + 4 * 8;
    void readHelperFixBad(int kind, int h, cudaStream_t st) { if (h_fix_bad && h < 8) gfnffFixBadReadAsync(h_fix_bad + 1 + 8 * kind + h, st); }

    // Per-term energy accumulators — consolidated into single contiguous buffer
    // Claude Generated (March 2026): Reduces 14 individual cudaMemcpy to 1
    enum EnergySlot {
        E_DISP = 0, E_BREP = 1, E_NBREP = 2, E_COUL = 3, E_BOND = 4,
        E_ANGLE = 5, E_DIHED = 6, E_INV = 7, E_STORS = 8, E_BATM = 9,
        E_ATM = 10, E_XBOND = 11, E_HBOND = 12, E_COUL_SELF = 13,
        E_DISP_TAIL = 14,   ///< Nov 2026 (S1): homogeneous D4 tail (periodic cell only)
        N_ENERGY_SLOTS = 15
    };
    CudaBuffer<double> d_energies;      ///< [N_ENERGY_SLOTS] all per-term energies
    CudaBuffer<double> d_virial;        ///< A1 (Nov 2026): [GFNFF_VIR_BUFFER] fixed-point virial slots (gfnff_kernels.cuh)

    // Nov 2026 (S1): homogeneous D4 tail (setDispersionTail): per-atom element slot, per-slot tables, W[K*MAX_REF]
    bool               tail_active = false;
    int                tail_K = 0;
    double             tail_pref6 = 0.0, tail_pref8 = 0.0;
    CudaBuffer<int>    d_tail_slot_of_atom, d_tail_slot_elem, d_tail_nref;
    CudaBuffer<double> d_tail_sqz, d_tail_zeta, d_tail_W;

    // Phase 2: GPU dc6dcn per-pair computation (Claude Generated March 2026)
    // Gaussian weights and C6 reference table for on-GPU dc6dcn computation.
    // Eliminates O(N²) CPU computeDC6DCN() — only O(nd) pairs computed.
    CudaBuffer<double> d_gw;           ///< [N * MAX_REF] Gaussian weights (padded)
    CudaBuffer<double> d_dgw;          ///< [N * MAX_REF] weight derivatives
    CudaBuffer<double> d_c6_flat;      ///< [MAX_ELEM² * MAX_REF²] C6 reference table
    // d_refn and d_refcn moved to __constant__ memory (Phase 8: March 2026)
    // Uploaded via upload_refn_const() / upload_refcn_const() at init
    bool               dc6dcn_gpu_ready = false; ///< true after C6 table + refn uploaded

    // WP-A (Jun 2026): on-device D4 dispersion pair-list build buffers.
    CudaBuffer<double> d_sqrtzr4r2;    ///< [118] sqrt(Z·r4/r2) per element
    CudaBuffer<double> d_topo_q;       ///< [N] Phase-1 topology charges (for zetac6)
    CudaBuffer<double> d_zeta_zeff;    ///< [86] zeta zeff per element
    CudaBuffer<double> d_zeta_c;       ///< [86] zeta c per element
    CudaBuffer<int>    d_disp_pair_counter; ///< [N] per-row counts / fill counters of the two-pass build
    CudaBuffer<int>    d_disp_row_off;      ///< [N+1] exclusive scan of the row counts
    bool               disp_built_on_gpu = false; ///< true when disp SoA was device-built

    // Oct 2026: on-device non-bonded repulsion pair-list build (tables change with the topology only).
    CudaBuffer<int>       d_rep_valid, d_rep_metal, d_rep_hh_dist;
    CudaBuffer<double>    d_rep_dum, d_rep_repz;
    CudaBuffer<long long> d_rep_bond_keys, d_rep_hh_keys;
    CudaBuffer<int>       d_rep_counter, d_rep_row_off;   ///< [N] row counts / fill counters, [N+1] offsets

    // Diagnostic snapshot buffers (GPU-side, no pipeline stall)
    // Claude Generated (March 2026): Device-to-device copy instead of sync+download
    CudaBuffer<double> d_dEdcn_snapshot;   ///< [N] copy of dEdcn before qtmp
    CudaBuffer<double> d_grad_snapshot;    ///< [3*N] copy of gradient before CN chain-rule

    // Per-kernel gradient snapshots (Claude Generated April 2026)
    CudaBuffer<double> d_grad_after_sA;       ///< [3*N] snapshot after stream A (repulsion)
    CudaBuffer<double> d_grad_after_bonds;   ///< [3*N] snapshot after k_bonds
    CudaBuffer<double> d_grad_after_angles;  ///< [3*N] snapshot after k_angles
    CudaBuffer<double> d_grad_after_sB;      ///< [3*N] snapshot after all stream B kernels
    CudaBuffer<double> d_grad_after_sC;      ///< [3*N] snapshot after stream C (3-body)

    // WP2: topology-constant EEQ parameters on GPU (Claude Generated May 2026)
    // Uploaded once per topology build; per-step k_build_eeq_rhs reads d_chi_corrected
    // and d_cnf to construct d_rhs_atoms from d_cn_final without CPU involvement.
    struct EEQTopologyBuffers {
        CudaBuffer<double> d_alpha_corrected; ///< [N] charge-corrected alpha²
        CudaBuffer<double> d_gam_corrected;   ///< [N] gam + dgam
        CudaBuffer<double> d_chi_corrected;   ///< [N] -chi + dxi + amide_corr (no CN term)
        CudaBuffer<double> d_cnf;             ///< [N] cnf_eeq per atom
        CudaBuffer<double> d_rhs_atoms;       ///< [N] output of k_build_eeq_rhs (per-step)
        CudaBuffer<double> d_rhs_constraints; ///< [nfrag] fragment target charges
        int  nfrag = 1;
        bool valid = false;
    };
    EEQTopologyBuffers eeq_topo;

    int N = 0;
    cudaStream_t stream = nullptr;

    // Multi-stream concurrency for independent kernel groups
    // Claude Generated (March 2026): Parallel execution of pairwise/bonded/3-body terms
    cudaStream_t stream_pairwise = nullptr;  ///< Stream A: dispersion, repulsion, coulomb
    cudaStream_t stream_bonded   = nullptr;  ///< Stream B: bonds, angles, dihedrals, inversions
    cudaStream_t stream_threebody = nullptr; ///< Stream C: batm, atm, xbonds, hbonds
    cudaEvent_t  event_pairwise  = nullptr;  ///< Sync event for stream A completion
    cudaEvent_t  event_bonded    = nullptr;  ///< Sync event for stream B completion
    cudaEvent_t  event_threebody = nullptr;  ///< Sync event for stream C completion
    cudaEvent_t  event_upload    = nullptr;  ///< Reusable event for upload→stream sync
    // cudaEvent_t  event_cn_ready  = nullptr;  // (disabled) was for overlap experiment: CN D2H before gaussian weights

    // Claude Generated (May 2026): Per-stream timing events (timing-enabled).
    // Used at verbosity >= 2 to populate FFTermTimings via cudaEventElapsedTime.
    // 4 stream groups × 2 events. Recorded each step around the kernel block on each stream.
    cudaEvent_t timing_sA_start = nullptr, timing_sA_end = nullptr;  ///< dispersion + repulsion
    cudaEvent_t timing_sB_start = nullptr, timing_sB_end = nullptr;  ///< bonded (5 kernels)
    cudaEvent_t timing_sC_start = nullptr, timing_sC_end = nullptr;  ///< 3-body (4 kernels)
    cudaEvent_t timing_p2_start = nullptr, timing_p2_end = nullptr;  ///< Phase 2 (Coulomb + post)

    // INACTIVE (2026-12-05): graph capture never runs, d_grad_snapshot is always allocated and keeps
    // need_snapshots/p2_snapshot_guard true (capture failed on RTX 5080, Blackwell); switch: none. Deletion candidate F6,
    // TODO.md section 7 (Loeschkandidaten).
    // === CUDA Graph Capture — Phase 8 (Claude Generated March 2026) ===
    // For topology-stable MD steps, the entire charge-independent kernel sequence is
    // captured once into m_graph_phase1 and replayed via cudaGraphLaunch() — near-zero
    // CPU overhead instead of ~14 individual kernel-launch API calls (~70 µs/step).
    // Invalidated via invalidateGraph() whenever any SoA n-value changes (bonds, HB/XB).
    bool            m_graph_phase1_valid    = false;  ///< True when exec graph is ready to use
    cudaGraph_t     m_graph_phase1          = nullptr; ///< Captured graph (template)
    cudaGraphExec_t m_graph_exec_phase1     = nullptr; ///< Instantiated executable graph

    // === WP4 (May 2026): Phase-2 CUDA Graph Capture ===
    // launchChargeDependentAndFinish() is captured into one of two graph slots based on
    // gradient mode (energy-only vs gradient). Replay eliminates ~35 µs/step of kernel-
    // launch API overhead + ~10 µs of stream-event coordination on the charge-dependent
    // phase. Disabled when verbosity >= 3 (extra grad_snapshot writes) or per-kernel
    // diagnostics are active. Invalidated together with phase-1 graph on topology rebuild.
    bool            m_graph_phase2_grad_valid     = false;
    cudaGraph_t     m_graph_phase2_grad           = nullptr;
    cudaGraphExec_t m_graph_exec_phase2_grad      = nullptr;
    bool            m_graph_phase2_energy_valid   = false;
    cudaGraph_t     m_graph_phase2_energy         = nullptr;
    cudaGraphExec_t m_graph_exec_phase2_energy    = nullptr;
    /// WP4: Dedicated phase-2 events. Decouple phase-2 capture from phase-1's events.
    /// event_p2_pairwise: stream_pairwise → main stream sync (replaces event_pairwise inside Phase 2)
    /// event_p2_upload:   main stream → stream_pairwise upload fence (replaces event_upload inside Phase 2)
    /// Phase 2 still WAITS on event_bonded/event_threebody (recorded by Phase 1 graph), but never
    /// records them — that one-way dependency is safe under cudaStreamCaptureModeThreadLocal.
    cudaEvent_t     event_p2_pairwise             = nullptr;
    cudaEvent_t     event_p2_upload               = nullptr;
    // K2/K3 (Oct 2026, Claude Generated): stream overlap of dc6dcn, EEQ solve and dispersion.
    cudaEvent_t     event_eeq_inputs              = nullptr; ///< main: coords + rhs_atoms written (K3)
    cudaEvent_t     event_disp_ready              = nullptr; ///< main: dc6dcn/C6 written (K2)
    cudaEvent_t     event_disp_done               = nullptr; ///< pairwise: early k_dispersion done (K2)

    // Claude Generated (Oct 2026): pinned double buffer of the staged pair-list upload
    // (stagedListUpload(), used by updateDispersion() / updateRepulsion() during MD).
    void*           list_stage[2]                 = {nullptr, nullptr};
    size_t          list_stage_bytes              = 0;
    cudaEvent_t     list_stage_ev[2]              = {nullptr, nullptr};
};

// ============================================================================
// Staged upload of a rebuilt pair list (Claude Generated, Oct 2026)
// ============================================================================
//
// During MD the D4 and repulsion pair lists are rebuilt on the host and copied to the
// device (HB/XB keep the SoA upload; 50k entries). The SoA upload functions above convert
// the whole list serially into fresh
// std::vectors and copy each column with a blocking pageable cudaMemcpy: for the 9.4 M-pair
// D4 list of polymer_2x that was 118 ms per rebuild (27 ms allocation, 39 ms conversion,
// 30 ms copy, 22 ms host mirrors, the latter removed Oct 2026). Here the list is converted in chunks into a 2 x 32 MB
// pinned buffer by several host threads, and each chunk is copied asynchronously while the
// next one is converted. The device receives exactly the same bytes; the function returns
// after the last copy has finished, like the blocking copies it replaces.

namespace {

/// One device column of a SoA list: destination and element size.
struct StageColumn {
    void*  dst;
    size_t elem;
};

/// Run fn(a, b) on contiguous sub-ranges of [k0, k1) with up to T host threads.
template <class F>
void hostParallelRanges(size_t k0, size_t k1, int T, F&& fn)
{
    const size_t n = k1 - k0;
    if (T <= 1 || n < 32768) {
        fn(k0, k1);
        return;
    }
    std::vector<std::thread> workers;
    workers.reserve(T - 1);
    for (int t = 1; t < T; ++t)
        workers.emplace_back([&fn, k0, n, t, T]() { fn(k0 + n * t / T, k0 + n * (t + 1) / T); });
    fn(k0, k0 + n / T);
    for (auto& w : workers) w.join();
}

/// Copy nrec records into the device columns. fill(a, b, k0, host) writes records [a, b) into
/// the host columns host[c], record k at index k - k0. Returns when all copies are done.
template <class Fill>
void stagedListUpload(FFWorkspaceGPUImpl& impl, size_t nrec, const StageColumn* cols, int ncols,
                      int threads, Fill&& fill)
{
    if (nrec == 0 || ncols <= 0) return;
    constexpr size_t kStageBytes = size_t(32) << 20;
    constexpr size_t kAlign = 256;
    if (!impl.list_stage[0]) {
        for (int b = 0; b < 2; ++b) {
            checkCuda(cudaMallocHost(&impl.list_stage[b], kStageBytes), "cudaMallocHost list stage");
            checkCuda(cudaEventCreateWithFlags(&impl.list_stage_ev[b], cudaEventDisableTiming),
                      "cudaEventCreate list stage");
        }
        impl.list_stage_bytes = kStageBytes;
    }
    size_t rec_bytes = 0;
    for (int c = 0; c < ncols; ++c) rec_bytes += cols[c].elem;
    const size_t chunk = std::max<size_t>(1, (impl.list_stage_bytes - kAlign * ncols) / rec_bytes);

    std::vector<char*> host(ncols);
    bool used[2] = {false, false};
    size_t step = 0;
    for (size_t k0 = 0; k0 < nrec; k0 += chunk, ++step) {
        const int b = static_cast<int>(step & 1);
        const size_t k1 = std::min(nrec, k0 + chunk);
        if (used[b])  // the copy that last read this half must be finished before it is refilled
            checkCuda(cudaEventSynchronize(impl.list_stage_ev[b]), "list stage event sync");
        char* base = static_cast<char*>(impl.list_stage[b]);
        size_t off = 0;
        for (int c = 0; c < ncols; ++c) {
            host[c] = base + off;
            off += (chunk * cols[c].elem + kAlign - 1) / kAlign * kAlign;
        }
        char* const* hc = host.data();
        hostParallelRanges(k0, k1, threads, [&](size_t a, size_t e) { fill(a, e, k0, hc); });
        for (int c = 0; c < ncols; ++c)
            checkCuda(cudaMemcpyAsync(static_cast<char*>(cols[c].dst) + k0 * cols[c].elem, host[c],
                                      (k1 - k0) * cols[c].elem, cudaMemcpyHostToDevice, impl.stream),
                      "list stage H2D");
        checkCuda(cudaEventRecord(impl.list_stage_ev[b], impl.stream), "list stage event record");
        used[b] = true;
    }
    checkCuda(cudaStreamSynchronize(impl.stream), "list stage stream sync");
}

/// Repulsion list (bonded or non-bonded) through the staged upload; same device content as
/// RepulsionSoA::upload().
void stagedRepulsionUpload(FFWorkspaceGPUImpl& impl, RepulsionSoA& soa,
                           const std::vector<GFNFFRepulsion>& v, int threads)
{
    soa.n = static_cast<int>(v.size());
    if (soa.n == 0) return;
    soa.idx_i.ensure(soa.n);
    soa.idx_j.ensure(soa.n);
    soa.alpha.ensure(soa.n);
    soa.repab.ensure(soa.n);
    soa.r_cut.ensure(soa.n);
    const StageColumn cols[] = { { soa.alpha.ptr, sizeof(double) }, { soa.repab.ptr, sizeof(double) },
                                 { soa.r_cut.ptr, sizeof(double) }, { soa.idx_i.ptr, sizeof(int) },
                                 { soa.idx_j.ptr, sizeof(int) } };
    stagedListUpload(impl, v.size(), cols, 5, threads,
        [&v](size_t a, size_t e, size_t k0, char* const* h) {
            double* alpha = reinterpret_cast<double*>(h[0]);
            double* repab = reinterpret_cast<double*>(h[1]);
            double* rcut  = reinterpret_cast<double*>(h[2]);
            int*    ii    = reinterpret_cast<int*>(h[3]);
            int*    jj    = reinterpret_cast<int*>(h[4]);
            for (size_t k = a; k < e; ++k) {
                const size_t q = k - k0;
                alpha[q] = v[k].alpha;
                repab[q] = v[k].repab;
                rcut[q]  = v[k].r_cut;
                ii[q]    = v[k].i;
                jj[q]    = v[k].j;
            }
        });
}

/// Claude Generated (Oct 2026): hydrogen-bond list through the staged upload; same device content as
/// HBondSoA::upload() (urea400-water1000: 582k triples, the serial conversion was 32-46 ms per
/// re-detection). The two packed neighbour arrays are filled in the same pass at precomputed offsets.
void stagedHBondUpload(FFWorkspaceGPUImpl& impl, HBondSoA& soa, const std::vector<GFNFFHydrogenBond>& v,
                       const std::vector<int>& atom_types, int threads)
{
    soa.n = static_cast<int>(v.size());
    if (soa.n == 0) return;
    const size_t n = v.size();
    const int nat = static_cast<int>(atom_types.size());

    // Offsets of the packed neighbour arrays: per-range sums in parallel, a short serial prefix over the
    // ranges, then the offsets of each range in parallel (the serial pass over the ~200-byte entries
    // was ~5 ms of a re-detection at 582k triples).
    std::vector<int> offB(n), offC(n);
    int total_B = 0, total_C = 0;
    {
        const int T = (n < 32768) ? 1 : std::max(1, threads);
        std::vector<int> sumB(T, 0), sumC(T, 0);
        auto range = [&](int t, size_t& a, size_t& e) { a = n * t / T; e = n * (t + 1) / T; };
        auto run = [&](auto&& fn) {
            if (T == 1) { fn(0); return; }
            std::vector<std::thread> w;
            for (int t = 1; t < T; ++t) w.emplace_back([&fn, t]() { fn(t); });
            fn(0);
            for (auto& x : w) x.join();
        };
        run([&](int t) {
            size_t a, e; range(t, a, e);
            int sb = 0, sc = 0;
            for (size_t m = a; m < e; ++m) {
                sb += static_cast<int>(v[m].neighbors_B.size());
                sc += static_cast<int>(v[m].neighbors_C.size());
            }
            sumB[t] = sb; sumC[t] = sc;
        });
        std::vector<int> baseB(T, 0), baseC(T, 0);
        for (int t = 0; t < T; ++t) {
            baseB[t] = total_B; baseC[t] = total_C;
            total_B += sumB[t]; total_C += sumC[t];
        }
        run([&](int t) {
            size_t a, e; range(t, a, e);
            int ob = baseB[t], oc = baseC[t];
            for (size_t m = a; m < e; ++m) {
                offB[m] = ob; offC[m] = oc;
                ob += static_cast<int>(v[m].neighbors_B.size());
                oc += static_cast<int>(v[m].neighbors_C.size());
            }
        });
    }
    std::vector<int> h_nbB_flat(total_B), h_nbC_flat(total_C);

    CudaBuffer<int>* icols[] = { &soa.idx_i, &soa.idx_j, &soa.idx_k, &soa.elem_A, &soa.elem_B, &soa.case_type,
                                 &soa.nb_B_offset, &soa.nb_B_count, &soa.acceptor_parent, &soa.nb_C_offset,
                                 &soa.nb_C_count };
    CudaBuffer<double>* dcols[] = { &soa.q_H, &soa.q_A, &soa.q_B, &soa.basicity_A, &soa.basicity_B,
                                    &soa.acidity_A, &soa.acidity_B, &soa.r_cut, &soa.repz_B };
    StageColumn cols[20];
    int nc = 0;
    for (auto* b : icols) { b->ensure(soa.n); cols[nc++] = { b->ptr, sizeof(int) }; }
    for (auto* b : dcols) { b->ensure(soa.n); cols[nc++] = { b->ptr, sizeof(double) }; }

    stagedListUpload(impl, n, cols, nc, threads,
        [&](size_t a, size_t e, size_t k0, char* const* h) {
            int* i_i = reinterpret_cast<int*>(h[0]);   int* i_j = reinterpret_cast<int*>(h[1]);
            int* i_k = reinterpret_cast<int*>(h[2]);   int* eA  = reinterpret_cast<int*>(h[3]);
            int* eB  = reinterpret_cast<int*>(h[4]);   int* cs  = reinterpret_cast<int*>(h[5]);
            int* bO  = reinterpret_cast<int*>(h[6]);   int* bC  = reinterpret_cast<int*>(h[7]);
            int* par = reinterpret_cast<int*>(h[8]);   int* cO  = reinterpret_cast<int*>(h[9]);
            int* cC  = reinterpret_cast<int*>(h[10]);
            double* qH = reinterpret_cast<double*>(h[11]);  double* qA = reinterpret_cast<double*>(h[12]);
            double* qB = reinterpret_cast<double*>(h[13]);  double* bA = reinterpret_cast<double*>(h[14]);
            double* bB = reinterpret_cast<double*>(h[15]);  double* aA = reinterpret_cast<double*>(h[16]);
            double* aB = reinterpret_cast<double*>(h[17]);  double* rc = reinterpret_cast<double*>(h[18]);
            double* rz = reinterpret_cast<double*>(h[19]);
            for (size_t m = a; m < e; ++m) {
                const size_t q = m - k0;
                const GFNFFHydrogenBond& x = v[m];
                i_i[q] = x.i;  i_j[q] = x.j;  i_k[q] = x.k;
                eA[q] = (x.i < nat) ? atom_types[x.i] : 0;
                const int zB = (x.k < nat) ? atom_types[x.k] : 0;
                eB[q] = zB;
                cs[q] = x.case_type;
                par[q] = x.acceptor_parent_index;
                qH[q] = x.q_H;  qA[q] = x.q_A;  qB[q] = x.q_B;
                bA[q] = x.basicity_A;  bB[q] = x.basicity_B;
                aA[q] = x.acidity_A;   aB[q] = x.acidity_B;
                rc[q] = x.r_cut;
                rz[q] = (zB >= 1 && zB <= 86) ? GFNFFParameters::repz[zB - 1] : 1.0;
                bO[q] = offB[m];  bC[q] = static_cast<int>(x.neighbors_B.size());
                cO[q] = offC[m];  cC[q] = static_cast<int>(x.neighbors_C.size());
                int w = offB[m];
                for (int nb : x.neighbors_B) h_nbB_flat[w++] = nb;
                w = offC[m];
                for (int nb : x.neighbors_C) h_nbC_flat[w++] = nb;
            }
        });

    soa.total_nb_B = total_B;
    soa.total_nb_C = total_C;
    if (total_B > 0) soa.nb_B_flat.upload(h_nbB_flat, impl.stream);
    if (total_C > 0) soa.nb_C_flat.upload(h_nbC_flat, impl.stream);
    checkCuda(cudaStreamSynchronize(impl.stream), "hbond flat upload sync");
}

}  // namespace

// ============================================================================
// FFWorkspaceGPU Constructor
// ============================================================================

FFWorkspaceGPU::FFWorkspaceGPU(const GFNFFParameterSet& params,
                                int natoms,
                                const std::vector<int>& atom_types)
    : m_natoms(natoms)
{
    // Verify CUDA device
    int dev_count = 0;
    checkCuda(cudaGetDeviceCount(&dev_count), "cudaGetDeviceCount");
    if (dev_count == 0)
        throw std::runtime_error("FFWorkspaceGPU: no CUDA device found");

    // Pre-allocate pinned CPU staging buffers BEFORE any CUDA operations.
    // Claude Generated (March 2026): cudaMallocHost for async DMA and avoids
    // CUDA heap corruption issues with std::vector.
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_x), natoms * sizeof(double)),
              "pinned alloc m_h_x");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_y), natoms * sizeof(double)),
              "pinned alloc m_h_y");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_z), natoms * sizeof(double)),
              "pinned alloc m_h_z");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_dEdcn_snap), natoms * sizeof(double)),
              "pinned alloc m_h_dEdcn_snap");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad_snap), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad_snap");
    // Per-kernel diagnostic pinned buffers (Claude Generated April 2026)
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad_after_sA), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad_after_sA");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad_after_bonds), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad_after_bonds");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad_after_angles), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad_after_angles");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad_after_sB), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad_after_sB");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_grad_after_sC), 3 * natoms * sizeof(double)),
              "pinned alloc m_h_grad_after_sC");
    // Claude Generated (March 2026): Pre-allocate pinned CN download buffer
    // NOTE: Do NOT allocate Eigen Vectors here — heap may be corrupted after CUDA allocs.
    // The caller (gfnff_gpu_method.cpp) pre-allocates m_gpu_cn_final before CUDA init.
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_cn_final), natoms * sizeof(double)),
              "pinned alloc m_h_cn_final");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_cn_raw), natoms * sizeof(double)),
              "pinned alloc m_h_cn_raw");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_dlogdcn), natoms * sizeof(double)),
              "pinned alloc m_h_dlogdcn");
    checkCuda(cudaMallocHost(reinterpret_cast<void**>(&m_h_energies),
                             FFWorkspaceGPUImpl::N_ENERGY_SLOTS * sizeof(double)),
              "pinned alloc m_h_energies");

    m_impl = std::make_unique<FFWorkspaceGPUImpl>();
    cudaGetDevice(&m_impl->own_device);   // Claude Generated (Sep 2026): home device of the Coulomb split
    m_impl->N = natoms;

    // Create dedicated CUDA streams for multi-stream concurrency
    // Claude Generated (March 2026): Main stream + 3 concurrent streams for kernel groups
    checkCuda(cudaStreamCreate(&m_impl->stream), "cudaStreamCreate main");
    checkCuda(cudaStreamCreate(&m_impl->stream_pairwise), "cudaStreamCreate pairwise");
    checkCuda(cudaStreamCreate(&m_impl->stream_bonded), "cudaStreamCreate bonded");
    checkCuda(cudaStreamCreate(&m_impl->stream_threebody), "cudaStreamCreate threebody");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_pairwise, cudaEventDisableTiming), "cudaEventCreate pairwise");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_bonded, cudaEventDisableTiming), "cudaEventCreate bonded");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_threebody, cudaEventDisableTiming), "cudaEventCreate threebody");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_upload, cudaEventDisableTiming), "cudaEventCreate upload");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_p2_pairwise, cudaEventDisableTiming), "cudaEventCreate p2_pairwise");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_p2_upload, cudaEventDisableTiming), "cudaEventCreate p2_upload");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_eeq_inputs, cudaEventDisableTiming), "cudaEventCreate eeq_inputs");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_disp_ready, cudaEventDisableTiming), "cudaEventCreate disp_ready");
    checkCuda(cudaEventCreateWithFlags(&m_impl->event_disp_done, cudaEventDisableTiming), "cudaEventCreate disp_done");
    {   // K2 (Oct 2026): grid of the early dispersion launch
        int dev = 0;
        if (cudaGetDevice(&dev) != cudaSuccess
            || cudaDeviceGetAttribute(&m_sm_count, cudaDevAttrMultiProcessorCount, dev) != cudaSuccess)
            m_sm_count = 0;   // 0 = full grid
    }
    // Claude Generated (May 2026): timing-enabled events for stream-level kernel timing
    checkCuda(cudaEventCreate(&m_impl->timing_sA_start), "cudaEventCreate timing_sA_start");
    checkCuda(cudaEventCreate(&m_impl->timing_sA_end),   "cudaEventCreate timing_sA_end");
    checkCuda(cudaEventCreate(&m_impl->timing_sB_start), "cudaEventCreate timing_sB_start");
    checkCuda(cudaEventCreate(&m_impl->timing_sB_end),   "cudaEventCreate timing_sB_end");
    checkCuda(cudaEventCreate(&m_impl->timing_sC_start), "cudaEventCreate timing_sC_start");
    checkCuda(cudaEventCreate(&m_impl->timing_sC_end),   "cudaEventCreate timing_sC_end");
    checkCuda(cudaEventCreate(&m_impl->timing_p2_start), "cudaEventCreate timing_p2_start");
    checkCuda(cudaEventCreate(&m_impl->timing_p2_end),   "cudaEventCreate timing_p2_end");
    cudaStream_t stream = m_impl->stream;

    // Upload covalent radii to constant memory (used by the GPU CN and the
    // angle/dihedral distance damping). Taken directly from GFNFFParameters::covalent_rad_d3,
    // which is ALREADY in Bohr (raw_Å * gfnff_aatoau) — the SAME table the CPU CN
    // (CNCalculator::COVALENT_RADII * aatoau, identical values for Z 1..86) and the CPU
    // damping/ATM use — so the GPU and CPU CN now agree for metals too. The kernel applies
    // the 4/3 factor itself, matching the CPU's k_scaled.
    upload_rcov_d3(GFNFFParameters::covalent_rad_d3.data(), 87);

    // Upload covalent radii for HB/XB vdW radii lookup (Å units)
    upload_covalent_radii(GFNFFParameters::covalent_radii.data(),
                          static_cast<int>(GFNFFParameters::covalent_radii.size()));

    // Store topology charges for BATM kernel; uploaded once below (static per topology)
    m_topology_charges = params.topology_charges;

    // ---------------------------------------------------------------------
    // DIAGNOSTIC A5 (plan phase A, mixture.xyz crash): validate that every
    // pair/triple/quadruple index is in [0, natoms). Out-of-bounds indices
    // would surface on the GPU as cudaErrorInvalidValue/IllegalAddress on
    // the next kernel launch — exactly the symptom we are chasing on large
    // systems. This runs once at construction; cost is negligible.
    // Cleanup-target (plan phase C3): keep, or hide behind gpu_diagnostics.
    // ---------------------------------------------------------------------
    {
        const int N = natoms;
        int violations = 0;
        auto check2 = [&](int i, int j, const char* listName, int idx) {
            if (i < 0 || i >= N || j < 0 || j >= N) {
                if (violations < 16) {
                    CurcumaLogger::error(fmt::format(
                        "OOB index in {}[{}]: i={} j={} (N={})",
                        listName, idx, i, j, N));
                }
                ++violations;
            }
        };
        auto check3 = [&](int i, int j, int k, const char* listName, int idx) {
            if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N) {
                if (violations < 16) {
                    CurcumaLogger::error(fmt::format(
                        "OOB index in {}[{}]: i={} j={} k={} (N={})",
                        listName, idx, i, j, k, N));
                }
                ++violations;
            }
        };
        auto check4 = [&](int i, int j, int k, int l, const char* listName, int idx) {
            if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N || l < 0 || l >= N) {
                if (violations < 16) {
                    CurcumaLogger::error(fmt::format(
                        "OOB index in {}[{}]: i={} j={} k={} l={} (N={})",
                        listName, idx, i, j, k, l, N));
                }
                ++violations;
            }
        };
        for (size_t i = 0; i < params.dispersions.size(); ++i)
            check2(params.dispersions[i].i, params.dispersions[i].j, "dispersions", static_cast<int>(i));
        for (size_t i = 0; i < params.bonded_repulsions.size(); ++i)
            check2(params.bonded_repulsions[i].i, params.bonded_repulsions[i].j, "bonded_rep", static_cast<int>(i));
        for (size_t i = 0; i < params.nonbonded_repulsions.size(); ++i)
            check2(params.nonbonded_repulsions[i].i, params.nonbonded_repulsions[i].j, "nonbonded_rep", static_cast<int>(i));
        for (size_t i = 0; i < params.coulombs.size(); ++i)
            check2(params.coulombs[i].i, params.coulombs[i].j, "coulombs", static_cast<int>(i));
        for (size_t i = 0; i < params.bonds.size(); ++i)
            check2(params.bonds[i].i, params.bonds[i].j, "bonds", static_cast<int>(i));
        for (size_t i = 0; i < params.angles.size(); ++i)
            check3(params.angles[i].i, params.angles[i].j, params.angles[i].k, "angles", static_cast<int>(i));
        for (size_t i = 0; i < params.dihedrals.size(); ++i)
            check4(params.dihedrals[i].i, params.dihedrals[i].j,
                   params.dihedrals[i].k, params.dihedrals[i].l, "dihedrals", static_cast<int>(i));
        for (size_t i = 0; i < params.extra_dihedrals.size(); ++i)
            check4(params.extra_dihedrals[i].i, params.extra_dihedrals[i].j,
                   params.extra_dihedrals[i].k, params.extra_dihedrals[i].l, "extra_dihedrals", static_cast<int>(i));
        for (size_t i = 0; i < params.inversions.size(); ++i)
            check4(params.inversions[i].i, params.inversions[i].j,
                   params.inversions[i].k, params.inversions[i].l, "inversions", static_cast<int>(i));
        for (size_t i = 0; i < params.storsions.size(); ++i)
            check4(params.storsions[i].i, params.storsions[i].j,
                   params.storsions[i].k, params.storsions[i].l, "storsions", static_cast<int>(i));
        for (size_t i = 0; i < params.atm_triples.size(); ++i)
            check3(params.atm_triples[i].i, params.atm_triples[i].j,
                   params.atm_triples[i].k, "atm_triples", static_cast<int>(i));
        for (size_t i = 0; i < params.batm_triples.size(); ++i)
            check3(params.batm_triples[i].i, params.batm_triples[i].j,
                   params.batm_triples[i].k, "batm_triples", static_cast<int>(i));
        for (size_t i = 0; i < params.hbonds.size(); ++i)
            check3(params.hbonds[i].i, params.hbonds[i].j, params.hbonds[i].k, "hbonds", static_cast<int>(i));
        for (size_t i = 0; i < params.xbonds.size(); ++i)
            check3(params.xbonds[i].i, params.xbonds[i].j, params.xbonds[i].k, "xbonds", static_cast<int>(i));

        if (violations > 0) {
            CurcumaLogger::error(fmt::format(
                "FFWorkspaceGPU param validation: {} out-of-bounds indices "
                "(N={}). First {} reported above; remainder suppressed.",
                violations, N, std::min(violations, 16)));
        } else {
            CurcumaLogger::info(fmt::format(
                "FFWorkspaceGPU param validation: all pair/triple/quadruple "
                "indices in range (N={}, disp={}, hb={}, xb={}, atm={}, batm={})",
                N, params.dispersions.size(), params.hbonds.size(),
                params.xbonds.size(), params.atm_triples.size(), params.batm_triples.size()));
        }
    }

    // Claude Generated (Sep 2026): upload phase timings with -gfnff.dev_profile.
    const bool up_prof = curcuma::gfnff::devflag("dev_profile");
    auto up_t = std::chrono::high_resolution_clock::now();
    auto up_mark = [&](const char* name) {
        if (!up_prof) return;
        const auto t = std::chrono::high_resolution_clock::now();
        CurcumaLogger::result(fmt::format("  gpu upload: {:<32s} {:9.1f} ms", name,
                                          std::chrono::duration<double, std::milli>(t - up_t).count()));
        up_t = t;
    };
    up_mark("start (after validation)");
    // --- Upload static SoA interaction lists ---
    m_impl->disp.upload(params.dispersions, stream);
    up_mark("dispersion pairs");
    m_impl->bonded_rep.upload(params.bonded_repulsions, stream);
    m_impl->nonbonded_rep.upload(params.nonbonded_repulsions, stream);
    ++m_impl->rep_gen;
    up_mark("repulsion pairs");
    m_impl->coulomb.upload(params.coulombs, stream);
    if (params.coulomb_implicit && params.coul_self_alp.size() == natoms) {
        m_impl->coulomb_implicit = true;
        m_impl->coulomb_rcut = params.coulomb_implicit_rcut;
    }
    up_mark("coulomb pairs");
    m_impl->bonds.upload(params.bonds, atom_types, stream);
    m_impl->angles.upload(params.angles, atom_types, stream);
    m_impl->dihedrals.upload(params.dihedrals, params.extra_dihedrals, atom_types, stream);
    m_impl->inversions.upload(params.inversions, atom_types, stream);

    // Phase 2 SoA uploads (March 2026): HB/XB/ATM/BATM/sTors — all on GPU
    m_impl->storsions.upload(params.storsions, stream);
    m_impl->batm.upload(params.batm_triples, stream);
    m_impl->atm.upload(params.atm_triples, atom_types, stream);
    m_impl->xbonds.upload(params.xbonds, atom_types, stream);
    m_last_xbonds = params.xbonds;   // init CPU mirror for debug comparison
    m_impl->hbonds.upload(params.hbonds, atom_types, stream);
    ++m_impl->hb_gen;
    m_last_hbonds = params.hbonds;   // init CPU mirror for debug comparison
    up_mark("bonded + HB/XB/ATM/BATM lists");

    // --- Allocate dynamic per-step buffers ---
    const int N3 = 3 * natoms;
    m_impl->coords.alloc(natoms);
    m_impl->d_charges.alloc(natoms);
    m_impl->d_cn.alloc(natoms);
    m_impl->d_topo_charges.alloc(natoms);
    // G-P1 (Apr 2026): Upload topology charges once at init — they are static per topology.
    // Removes the per-step blocking cudaMemcpy from prepareAndLaunchChargeIndependent().
    if (m_topology_charges.size() > 0) {
        m_impl->d_topo_charges.upload(m_topology_charges.data(),
                                      static_cast<int>(m_topology_charges.size()), stream);
    }
    m_impl->d_grad.alloc(N3);
    m_impl->d_dEdcn.alloc(natoms);
    m_impl->d_energy.alloc(1);

    // Per-term energy accumulators — single contiguous buffer
    m_impl->d_energies.alloc(FFWorkspaceGPUImpl::N_ENERGY_SLOTS);
    m_impl->d_virial.alloc(GFNFF_VIR_BUFFER);   // A1: 81 + 1 doubles, used only with setWantVirial(true)

    // dEdcn snapshot — always needed: dEdcnTotal() is public API (Coulomb chain-rule)
    m_impl->d_dEdcn_snapshot.alloc(natoms);
    // INACTIVE (2026-12-05): graph capture never runs, d_grad_snapshot is always allocated and keeps
    // need_snapshots/p2_snapshot_guard true (capture failed on RTX 5080, Blackwell); switch: none. Deletion candidate F6,
    // TODO.md section 7 (Loeschkandidaten).
    // grad snapshot — always allocated to keep need_snapshots=true, which disables
    // Phase-1 CUDA graph capture. Graph capture fails on RTX 5080 (Blackwell): the
    // cudaStreamBeginCapture path captures kernels without executing them; if
    // cudaStreamEndCapture then fails, Phase-1 work is silently dropped → energy=0.
    // Keeping this allocated gates both Phase-1 and Phase-2 graph capture off.
    // Cost: ~32 KB (N3 doubles) GPU memory; acceptable until graph isolation is solved.
    m_impl->d_grad_snapshot.alloc(N3);
    // d_grad_after_* are debug-only snapshots. NOT allocated in normal mode:
    // keeping them null sets force_single_stream=false → enables 3-stream parallelism.
    // Allocate here only when gradient debugging is needed (guarded by m_verbosity if re-added).

    // --- GPU topology displacement check (Claude Generated March 2026) ---
    m_impl->d_disp_flag.alloc(1);

    // --- GPU CN computation buffers (Phase 1: GPU migration) ---
    // Claude Generated (March 2026): CN computed entirely on GPU
    m_impl->d_cn_raw.alloc(natoms);
    m_impl->d_cn_final.alloc(natoms);
    m_impl->d_atom_types.alloc(natoms);

    // WP5-C (May 2026): GPU-side D4 dc6dcn skip-check buffers
    m_impl->d_cn_d4_ref.alloc(natoms);
    // Fix (Dec 24, 2026, Claude Generated): the snapshot was uninitialised, so the first skip test compared the CN with
    // whatever the memory held and could skip the first Gaussian-weight / dC6/dCN rebuild (found by compute-sanitizer
    // initcheck; a 1-ulp gradient change that came and went with the memory content). A huge value never skips.
    {
        const std::vector<double> never_skip(natoms, 1e30);
        cudaMemcpy(m_impl->d_cn_d4_ref.ptr, never_skip.data(), sizeof(double) * natoms, cudaMemcpyHostToDevice);
    }
    // d_dc6dcn_block_max sized for max possible blocks (~8 for N=2000, blockSize=256)
    m_impl->d_dc6dcn_block_max.alloc(32);
    m_impl->d_dc6dcn_skip.alloc(1);
    cudaHostAlloc(&m_impl->h_dc6dcn_skip, sizeof(int), cudaHostAllocDefault);
    if (cudaHostAlloc(&m_impl->h_fix_bad, FFWorkspaceGPUImpl::FIX_SLOTS * sizeof(int), cudaHostAllocDefault) == cudaSuccess) {
        std::fill_n(m_impl->h_fix_bad, FFWorkspaceGPUImpl::FIX_SLOTS, 0);
        gfnffFixBadReset();
    } else {
        m_impl->h_fix_bad = nullptr;
    }
    // Upload atom types once (static during simulation)
    std::vector<int> h_atom_types = atom_types;  // copy
    m_impl->d_atom_types.upload(h_atom_types, stream);
    m_impl->host_atom_types = h_atom_types;
    {   // Oct 2026: tabulated dc6dcn (-gfnff.dev_dc6dcn_tables=0 keeps k_dc6dcn_per_pair)
        const char* e = curcuma::gfnff::devopt("dev_dc6dcn_tables");
        m_impl->dc6_tab_enabled = !(e && *e == '0');
    }

    // --- HB alpha chain-rule: allocate zz buffer + build (H,B) pair list ---
    m_impl->d_zz_hb.alloc(natoms);
    if (!params.bond_hb_data.empty()) {
        const auto& rcov_d3 = GFNFFParameters::covalent_rad_d3;  // already in Bohr
        constexpr double rcov_43 = 4.0 / 3.0;
        constexpr double rcov_scal = 1.78;

        std::vector<int> hb_h_idx, hb_b_idx;
        std::vector<double> hb_rcov;
        for (const auto& entry : params.bond_hb_data) {
            int H = entry.H;
            int ati = (H < natoms) ? atom_types[H] : 0;
            for (int B : entry.B_atoms) {
                int atj = (B < natoms) ? atom_types[B] : 0;
                if (ati < 1 || atj < 1) continue;
                double rcovij = rcov_scal * rcov_43 * (rcov_d3[ati - 1] + rcov_d3[atj - 1]);  // already in Bohr
                hb_h_idx.push_back(H);
                hb_b_idx.push_back(B);
                hb_rcov.push_back(rcovij);
            }
        }
        m_impl->hb_alpha.upload(hb_h_idx, hb_b_idx, hb_rcov, stream);
    }

    // --- Pre-allocate CPU result buffers ---
    m_result_gradient.resize(natoms, 3);
    m_result_gradient.setZero();
    m_dEdcn_total.resize(natoms);
    m_dEdcn_total.setZero();

    // --- Extract per-atom Coulomb self-energy params (for CPU postProcess TERM 2+3) ---
    // Mirrors FFWorkspace::setInteractionLists() lines 90-118
    if (params.coulomb_implicit && params.coul_self_alp.size() == natoms) {
        // No pair list to scan: the per-atom self-energy inputs come straight from the
        // parameter set (GFNFF::generateCoulombSelfEnergyNative, same formulas as fillPair).
        m_coul_chi_base   = params.coul_self_chi_base;
        m_coul_gam        = params.coul_self_gam;
        m_coul_alp        = params.coul_self_alp;
        m_coul_chi_static = params.coul_self_chi_static;
        setCoulombSelfEnergyParams(m_coul_chi_base, m_coul_gam, m_coul_alp, m_coul_chi_static);
    } else if (!params.coulombs.empty()) {
        m_coul_chi_base  = Vector::Zero(natoms);
        m_coul_gam       = Vector::Zero(natoms);
        m_coul_alp       = Vector::Zero(natoms);
        m_coul_chi_static= Vector::Zero(natoms);

        std::vector<bool> seen(natoms, false);
        for (const auto& c : params.coulombs) {
            if (c.i < natoms && !seen[c.i]) {
                m_coul_chi_base(c.i)   = c.chi_base_i;
                m_coul_gam(c.i)        = c.gam_i;
                m_coul_alp(c.i)        = c.alp_i;
                m_coul_chi_static(c.i) = c.chi_i;
                seen[c.i] = true;
            }
            if (c.j < natoms && !seen[c.j]) {
                m_coul_chi_base(c.j)   = c.chi_base_j;
                m_coul_gam(c.j)        = c.gam_j;
                m_coul_alp(c.j)        = c.alp_j;
                m_coul_chi_static(c.j) = c.chi_j;
                seen[c.j] = true;
            }
        }
        // Upload Coulomb self-energy parameters to GPU for k_coulomb_self kernel
        // WP5-B (May 2026): CNF omitted — eeq_topo.d_cnf (topology-constant) used instead.
        setCoulombSelfEnergyParams(m_coul_chi_base, m_coul_gam, m_coul_alp,
                                   m_coul_chi_static);
    }

    // Store initial charges and E0 from parameter set
    if (params.eeq_charges.size() == natoms)
        m_eeq_charges = params.eeq_charges;
    m_e0 = params.e0;

    up_mark("buffers + HB alpha + coulomb self-energy scan");
    // Synchronise: wait for all uploads to finish
    checkCuda(cudaStreamSynchronize(stream), "init sync");

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::info(fmt::format(
            "FFWorkspaceGPU: {} atoms | disp={} brep={} nbrep={} coul={} bond={} ang={} dih={} inv={}"
            " stors={} batm={} atm={} xb={} hb={}",
            natoms,
            m_impl->disp.n, m_impl->bonded_rep.n, m_impl->nonbonded_rep.n,
            m_impl->coulomb.n, m_impl->bonds.n, m_impl->angles.n,
            m_impl->dihedrals.n, m_impl->inversions.n,
            m_impl->storsions.n, m_impl->batm.n, m_impl->atm.n,
            m_impl->xbonds.n, m_impl->hbonds.n));
    }
}

// ============================================================================
// Destructor
// ============================================================================

FFWorkspaceGPU::~FFWorkspaceGPU()
{
    if (m_impl) {
        // Synchronize all streams before destroying
        if (m_impl->stream)          cudaStreamSynchronize(m_impl->stream);
        if (m_impl->stream_pairwise) cudaStreamSynchronize(m_impl->stream_pairwise);
        if (m_impl->stream_bonded)   cudaStreamSynchronize(m_impl->stream_bonded);
        if (m_impl->stream_threebody)cudaStreamSynchronize(m_impl->stream_threebody);
        // Claude Generated (Sep 2026): helper devices of the Coulomb split first (switches device).
        m_impl->releaseDispSplit();
        m_impl->releaseDispCompactSplit();
        m_impl->releaseListSplit();
        if (m_impl->ev_list) cudaEventDestroy(m_impl->ev_list);
        if (m_impl->ev_dcomp) cudaEventDestroy(m_impl->ev_dcomp);
        m_impl->releaseCoulSplit();
        if (m_impl->ev_coul) cudaEventDestroy(m_impl->ev_coul);

        if (m_impl->event_pairwise)    cudaEventDestroy(m_impl->event_pairwise);
        if (m_impl->event_bonded)      cudaEventDestroy(m_impl->event_bonded);
        if (m_impl->event_threebody)   cudaEventDestroy(m_impl->event_threebody);
        if (m_impl->event_upload)      cudaEventDestroy(m_impl->event_upload);
        if (m_impl->event_p2_pairwise) cudaEventDestroy(m_impl->event_p2_pairwise);
        if (m_impl->event_p2_upload)   cudaEventDestroy(m_impl->event_p2_upload);
        if (m_impl->event_eeq_inputs)  cudaEventDestroy(m_impl->event_eeq_inputs);
        if (m_impl->event_disp_ready)  cudaEventDestroy(m_impl->event_disp_ready);
        if (m_impl->event_disp_done)   cudaEventDestroy(m_impl->event_disp_done);
        for (int b = 0; b < 2; ++b) {   // Oct 2026: staged list upload buffers
            if (m_impl->list_stage_ev[b]) cudaEventDestroy(m_impl->list_stage_ev[b]);
            if (m_impl->list_stage[b])    cudaFreeHost(m_impl->list_stage[b]);
        }

        if (m_impl->stream)          cudaStreamDestroy(m_impl->stream);
        if (m_impl->stream_pairwise) cudaStreamDestroy(m_impl->stream_pairwise);
        if (m_impl->stream_bonded)   cudaStreamDestroy(m_impl->stream_bonded);
        if (m_impl->stream_threebody)cudaStreamDestroy(m_impl->stream_threebody);

        // Phase 8: destroy phase-1 graph objects
        if (m_impl->m_graph_exec_phase1) cudaGraphExecDestroy(m_impl->m_graph_exec_phase1);
        if (m_impl->m_graph_phase1)      cudaGraphDestroy(m_impl->m_graph_phase1);
        // WP4: destroy phase-2 graph objects (gradient + energy slots)
        if (m_impl->m_graph_exec_phase2_grad)   cudaGraphExecDestroy(m_impl->m_graph_exec_phase2_grad);
        if (m_impl->m_graph_phase2_grad)        cudaGraphDestroy(m_impl->m_graph_phase2_grad);
        if (m_impl->m_graph_exec_phase2_energy) cudaGraphExecDestroy(m_impl->m_graph_exec_phase2_energy);
        if (m_impl->m_graph_phase2_energy)      cudaGraphDestroy(m_impl->m_graph_phase2_energy);
    }

    // Free pinned memory staging buffers
    if (m_h_x)          cudaFreeHost(m_h_x);
    if (m_h_y)          cudaFreeHost(m_h_y);
    if (m_h_z)          cudaFreeHost(m_h_z);
    if (m_h_grad)       cudaFreeHost(m_h_grad);
    if (m_h_dEdcn_snap) cudaFreeHost(m_h_dEdcn_snap);
    if (m_h_grad_snap)  cudaFreeHost(m_h_grad_snap);
    if (m_h_grad_after_sA)     cudaFreeHost(m_h_grad_after_sA);
    if (m_h_grad_after_bonds)  cudaFreeHost(m_h_grad_after_bonds);
    if (m_h_grad_after_angles) cudaFreeHost(m_h_grad_after_angles);
    if (m_h_grad_after_sB)     cudaFreeHost(m_h_grad_after_sB);
    if (m_h_grad_after_sC)     cudaFreeHost(m_h_grad_after_sC);
    if (m_h_cn_final)   cudaFreeHost(m_h_cn_final);
    if (m_h_cn_raw)     cudaFreeHost(m_h_cn_raw);
    if (m_h_dlogdcn)    cudaFreeHost(m_h_dlogdcn);
    if (m_h_energies)   cudaFreeHost(m_h_energies);
    if (m_impl && m_impl->h_dc6dcn_skip) cudaFreeHost(m_impl->h_dc6dcn_skip);
    if (m_impl && m_impl->h_fix_bad) cudaFreeHost(m_impl->h_fix_bad);
}


#ifdef USE_SYCL
/// Spheres around 32 consecutive atoms (or entries of list) of the current coordinates for the SYCL list kernels, which take them
/// as last argument; nullptr with a cell (all partners are visited). Claude Generated (Dec 2026).
static const float4* listSpheres(FFWorkspaceGPUImpl& impl, int n, const int* list = nullptr)
{
    if (impl.pbc_active || n <= 0) return nullptr;
    auto& s = list ? impl.d_sphere_h : impl.d_sphere;
    if (s.n < (n + 31) / 32) s.alloc((n + 31) / 32);
    k_spheres_sycl<<<(n + 255) / 256, 256, 0, impl.stream>>>(n, list, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, s.ptr);
    return s.ptr;
}
#define LIST_SPHERES(p) , p
#else
#define LIST_SPHERES(p)
/// CUDA (Dec 24, 2026, Claude Generated): the row-per-warp list kernels of the SYCL port (gfnff_kernels_tuned.cuh) for
/// the searches without a cell; -gfnff.dev_cuda_row_lists 0 restores the pair-per-thread kernels. Same sets.
/// Dec 24, 2026 (Claude Generated): -gfnff.dev_cuda_soa_forces 0 = the former D4 and non-bonded repulsion kernels; empty =
/// forces on j in three separate fixed-point arrays (k_*_soa_cu), the same integers, the same gradient bits.
/// Claude Generated (Dec 2026): -gfnff.dev_cuda_d4_xe <mask 1..7>, see k_dispersion_compact_rows_xe_cu; 0 = off.
static int cudaD4Xe()
{
    static const int mask = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_d4_xe"); return e && *e ? std::atoi(e) & 7 : 0; }();
    return mask;
}

/// Dec 24, 2026 (Claude Generated): -gfnff.dev_cuda_coulomb_xe 1 = k_coulomb_tiles_xe_cu (opt-in, rounding changes).
static bool cudaCoulombXe()
{
    static const bool on = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_coulomb_xe"); return e && *e && std::string(e) != "0"; }();
    return on;
}
/// Claude Generated (Dec 2026): -gfnff.dev_cuda_hb_xe 1 = k_hbonds_c12_cu for the cases 1 and 2 (rounding changes).
static bool cudaHbXe()
{
    static const bool on = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_hb_xe"); return e && *e && std::string(e) != "0"; }();
    return on;
}
static bool cudaHbShared()
{
    static const bool off = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_hb_shared"); return e && std::string(e) == "0"; }();
    return !off;
}
static bool cudaSoaForces()
{
    static const bool off = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_soa_forces"); return e && std::string(e) == "0"; }();
    return !off;
}
/// A zeroed [3 N] buffer; the kernels that use it leave it zero (k_soa_force_add_cu).
static unsigned long long* zeroedForceSoa(CudaBuffer<unsigned long long>& b, int N, cudaStream_t s)
{
    if (b.n < 3 * N) {
        b.alloc(3 * N);
        cudaMemsetAsync(b.ptr, 0, sizeof(unsigned long long) * 3 * static_cast<size_t>(N), s);
    }
    return b.ptr;
}
/// Lists by bit: 1 CN pairs, 2 D4 rows, 4 repulsion rows, 8 H-bond donor-acceptor pairs, 16 hydrogens near each atom
/// (then k_hb_detect_pbc). -gfnff.dev_cuda_row_lists takes the mask, empty = all, 0 = none.
enum : int { kRowCN = 1, kRowD4 = 2, kRowRep = 4, kRowHbAB = 8, kRowHnb = 16 };
static bool cudaRowLists(const FFWorkspaceGPUImpl& impl, int bit)
{
    static const int mask = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_row_lists"); return (e && *e) ? std::atoi(e) : 31; }();
    return (mask & bit) && !impl.pbc_active;
}
/// Spheres around 32 consecutive atoms (or entries of list) for the CUDA row kernels; nullptr with a cell.
static const float4* listSpheresCu(FFWorkspaceGPUImpl& impl, int n, const int* list = nullptr)
{
    if (impl.pbc_active || n <= 0) return nullptr;
    // Dec 25, 2026 (Claude Generated): -gfnff.dev_cuda_sphere_margin scales the margin of the sphere test (negative control
    // of the ctest gfnff_gpu_tuned_sphere: far below 1 loses pairs). Empty or 1 = default; the symbol is then never written.
    static const float margin = [] { const char* e = curcuma::gfnff::devopt("dev_cuda_sphere_margin"); return (e && *e) ? std::strtof(e, nullptr) : 1.0f; }();
    if (margin != 1.0f) checkCuda(gfnffSetSphereMargin(margin), "sphere margin upload");
    auto& s = list ? impl.d_sphere_h : impl.d_sphere;
    if (s.n < (n + 31) / 32) s.alloc((n + 31) / 32);
    k_spheres_cu<<<(n + 255) / 256, 256, 0, impl.stream>>>(n, list, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, s.ptr);
    return s.ptr;
}
#endif

void FFWorkspaceGPU::setFarfieldShortcut(bool on)
{
    checkCuda(gfnffSetFarfield(on), "far-field threshold upload");
}

// ============================================================================
// Phase 8: CUDA Graph invalidation (Claude Generated March 2026)
// INACTIVE (2026-12-05): no graph is ever captured (F6), so this only resets null handles; it stays
// because the shared wrapper calls it on every topology change. Switch: none.
// ============================================================================

void FFWorkspaceGPU::invalidateGraph()
{
    auto& impl = *m_impl;
    if (impl.m_graph_exec_phase1) {
        cudaGraphExecDestroy(impl.m_graph_exec_phase1);
        impl.m_graph_exec_phase1 = nullptr;
    }
    if (impl.m_graph_phase1) {
        cudaGraphDestroy(impl.m_graph_phase1);
        impl.m_graph_phase1 = nullptr;
    }
    impl.m_graph_phase1_valid = false;

    // WP4: invalidate phase-2 gradient slot
    if (impl.m_graph_exec_phase2_grad) {
        cudaGraphExecDestroy(impl.m_graph_exec_phase2_grad);
        impl.m_graph_exec_phase2_grad = nullptr;
    }
    if (impl.m_graph_phase2_grad) {
        cudaGraphDestroy(impl.m_graph_phase2_grad);
        impl.m_graph_phase2_grad = nullptr;
    }
    impl.m_graph_phase2_grad_valid = false;

    // WP4: invalidate phase-2 energy slot
    if (impl.m_graph_exec_phase2_energy) {
        cudaGraphExecDestroy(impl.m_graph_exec_phase2_energy);
        impl.m_graph_exec_phase2_energy = nullptr;
    }
    if (impl.m_graph_phase2_energy) {
        cudaGraphDestroy(impl.m_graph_phase2_energy);
        impl.m_graph_phase2_energy = nullptr;
    }
    impl.m_graph_phase2_energy_valid = false;
}

// ============================================================================
// Per-step state setters
// ============================================================================

static void expandCompactDispersion(FFWorkspaceGPUImpl& impl);   // GA2, defined with the D4 list build

// Claude Generated (Sep 2026, F-3): multi-GPU Coulomb split, see ff_workspace_gpu.h.
void FFWorkspaceGPU::setCoulombSplitDevices(const std::vector<int>& helper_devices, int min_atoms, bool split_dispersion)
{
    auto& impl = *m_impl;
    if (impl.own_device < 0) cudaGetDevice(&impl.own_device);
    impl.releaseCoulSplit();
    impl.coul_split_devs.clear();
    for (int d : helper_devices)
        if (d != impl.own_device) impl.coul_split_devs.push_back(d);
    // GA2 (Dec 2026): the dispersion split copies the full columns to the helpers, so with helper devices the D4 list
    // stays full; a compact list of the set-up build is expanded here (same values as the full build).
    impl.disp_split_wanted = split_dispersion;
    impl.releaseDispCompactSplit();
    impl.dcomp_failed = false;
    impl.releaseListSplit();
    impl.list_failed = false;
    if (split_dispersion && !impl.coul_split_devs.empty()) {
        impl.disp_compact_allowed = false;
        expandCompactDispersion(impl);
    }
    impl.coul_split_min_atoms = min_atoms;
    impl.coul_split_failed = false;
    impl.coul_split_status.clear();
}

std::string FFWorkspaceGPU::coulombSplitStatus() const
{
    const auto& I = *m_impl;
    if (I.coul_split_devs.empty()) return {};
    if (!I.coul_split_status.empty()) return I.coul_split_status;
    if (I.coul_parts.empty())
        return "configured, not used (needs implicit Coulomb, no PBC and N >= "
               + std::to_string(I.coul_split_min_atoms) + ")";
    std::string list = std::to_string(I.own_device);
    for (int d : I.coul_split_devs) list += "," + std::to_string(d);
    return "Coulomb tiles on devices [" + list + "], " + std::to_string(I.coul_split_calls) + " calls";
}

bool FFWorkspaceGPU::prepareCoulombSplit()
{
    auto& impl = *m_impl;
    if (impl.coul_split_devs.empty() || impl.coul_split_failed || impl.pbc_active
        || m_natoms < impl.coul_split_min_atoms) {
        if (!impl.coul_parts.empty()) impl.releaseCoulSplit();
        return false;
    }
    if (impl.coul_split_natoms == m_natoms && !impl.coul_parts.empty()) return true;
    impl.releaseCoulSplit();
    const int N = m_natoms;
    const int nparts = static_cast<int>(impl.coul_split_devs.size()) + 1;
    std::vector<int> bounds(nparts + 1, 0);
    for (int k = 0; k <= nparts; ++k)
        bounds[k] = static_cast<int>((static_cast<long long>(impl.coul_ntiles) * k) / nparts);
    std::vector<int> tiles(2 * static_cast<size_t>(impl.coul_ntiles));
    impl.d_coul_tiles.download(tiles.data(), 2 * impl.coul_ntiles);
    try {
        for (int h = 0; h < nparts - 1; ++h) {
            auto part = std::make_unique<FFWorkspaceGPUImpl::CoulSplitPart>();
            part->dev = impl.coul_split_devs[h];
            part->t0 = bounds[h + 1];
            part->t1 = bounds[h + 2];
            if (cudaSetDevice(part->dev) != cudaSuccess)
                throw std::runtime_error("cudaSetDevice(" + std::to_string(part->dev) + ") failed");
            int can = 0;
            cudaDeviceCanAccessPeer(&can, part->dev, impl.own_device);
            if (can) cudaDeviceEnablePeerAccess(impl.own_device, 0);
            cudaGetLastError();
            if (cudaStreamCreate(&part->stream) != cudaSuccess
                || cudaEventCreateWithFlags(&part->done, cudaEventDisableTiming) != cudaSuccess)
                throw std::runtime_error("stream/event setup failed on device " + std::to_string(part->dev));
            part->x.alloc(N); part->y.alloc(N); part->z.alloc(N); part->q.alloc(N); part->alp.alloc(N);
            part->grad.alloc(3 * N); part->E.alloc(1);
            const int nt = part->t1 - part->t0;
            part->tiles.alloc(2 * nt);
            part->tiles.upload(tiles.data() + 2 * static_cast<size_t>(part->t0), 2 * nt);
            impl.coul_parts.push_back(std::move(part));
        }
        cudaSetDevice(impl.own_device);
        for (int d : impl.coul_split_devs) {
            int can = 0;
            cudaDeviceCanAccessPeer(&can, impl.own_device, d);
            if (can) cudaDeviceEnablePeerAccess(d, 0);
        }
        cudaGetLastError();
        impl.d_coul_part_grad.alloc(3 * N * (nparts - 1));
        impl.d_coul_part_E.alloc(nparts - 1);
        if (!impl.ev_coul) cudaEventCreateWithFlags(&impl.ev_coul, cudaEventDisableTiming);
        impl.coul_own_tiles = bounds[1];
        impl.coul_split_natoms = N;
    } catch (const std::exception& e) {
        impl.releaseCoulSplit();
        cudaSetDevice(impl.own_device);
        impl.coul_split_failed = true;
        impl.coul_split_status = std::string("unavailable: ") + e.what();
        return false;
    }
    return true;
}

void FFWorkspaceGPU::launchCoulombSplit()
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    const size_t b1 = sizeof(double) * static_cast<size_t>(N);
    double* E_slot = &impl.d_energies.ptr[impl.E_COUL];
    cudaEventRecord(impl.ev_coul, impl.stream_pairwise);   // coords + charges are final here
    for (auto& pp : impl.coul_parts) {
        auto& P = *pp;
        cudaSetDevice(P.dev);
        cudaStreamWaitEvent(P.stream, impl.ev_coul, 0);
        cudaMemcpyPeerAsync(P.x.ptr, P.dev, impl.coords.d_x.ptr, impl.own_device, b1, P.stream);
        cudaMemcpyPeerAsync(P.y.ptr, P.dev, impl.coords.d_y.ptr, impl.own_device, b1, P.stream);
        cudaMemcpyPeerAsync(P.z.ptr, P.dev, impl.coords.d_z.ptr, impl.own_device, b1, P.stream);
        cudaMemcpyPeerAsync(P.q.ptr, P.dev, impl.d_charges.ptr, impl.own_device, b1, P.stream);
        cudaMemcpyPeerAsync(P.alp.ptr, P.dev, impl.d_coul_alp.ptr, impl.own_device, b1, P.stream);
#ifdef USE_SYCL
        // The copies read on this device's only compute engine: started after the kernel below they would wait for its end.
        cudaEventRecord(P.done, P.stream);
        cudaEventSynchronize(P.done);
#endif
        cudaMemsetAsync(P.grad.ptr, 0, 3 * b1, P.stream);
        cudaMemsetAsync(P.E.ptr, 0, sizeof(double), P.stream);
#ifndef USE_SYCL
        if (cudaCoulombXe())   // same opt-in on every device of the split
            k_coulomb_tiles_xe_cu<<<P.t1 - P.t0, GFNFF_COUL_TILE, 0, P.stream>>>(
                N, P.tiles.ptr, P.alp.ptr, impl.coulomb_rcut, P.x.ptr, P.y.ptr, P.z.ptr, P.q.ptr,
                P.grad.ptr, P.E.ptr);
        else
#endif
        k_coulomb_tiles<<<P.t1 - P.t0, GFNFF_COUL_TILE, 0, P.stream>>>(
            N, P.tiles.ptr, P.alp.ptr, impl.coulomb_rcut, P.x.ptr, P.y.ptr, P.z.ptr, P.q.ptr,
            P.grad.ptr, P.E.ptr);
    }
    cudaSetDevice(impl.own_device);
#ifndef USE_SYCL
    if (impl.coul_own_tiles > 0 && cudaCoulombXe())
        k_coulomb_tiles_xe_cu<<<impl.coul_own_tiles, GFNFF_COUL_TILE, 0, impl.stream_pairwise>>>(
            N, impl.d_coul_tiles.ptr, impl.d_coul_alp.ptr, impl.coulomb_rcut,
            impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_charges.ptr, impl.d_grad.ptr, E_slot);
    else
#endif
    if (impl.coul_own_tiles > 0)
        k_coulomb_tiles<<<impl.coul_own_tiles, GFNFF_COUL_TILE, 0, impl.stream_pairwise>>>(
            N, impl.d_coul_tiles.ptr, impl.d_coul_alp.ptr, impl.coulomb_rcut,
            impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_charges.ptr, impl.d_grad.ptr, E_slot);
    // After the launch on this device: with SYCL, submitting a copy between two GPUs blocks until the helper's kernel is done.
    int h = 0;
    for (auto& pp : impl.coul_parts) {
        auto& P = *pp;
        cudaSetDevice(P.dev);
        cudaMemcpyPeerAsync(impl.d_coul_part_grad.ptr + static_cast<size_t>(h) * 3 * N, impl.own_device,
                            P.grad.ptr, P.dev, 3 * b1, P.stream);
        cudaMemcpyPeerAsync(impl.d_coul_part_E.ptr + h, impl.own_device, P.E.ptr, P.dev,
                            sizeof(double), P.stream);
        impl.readHelperFixBad(0, h, P.stream);
        cudaEventRecord(P.done, P.stream);
        ++h;
    }
    cudaSetDevice(impl.own_device);
    for (auto& pp : impl.coul_parts)
        cudaStreamWaitEvent(impl.stream_pairwise, pp->done, 0);
    const int n3 = 3 * N;
    k_add_coulomb_parts<<<(n3 + 255) / 256, 256, 0, impl.stream_pairwise>>>(
        n3, static_cast<int>(impl.coul_parts.size()), impl.d_coul_part_grad.ptr,
        impl.d_coul_part_E.ptr, impl.d_grad.ptr, E_slot);
    ++impl.coul_split_calls;
}

// ============================================================================
// Multi-GPU dispersion split (Claude Generated, Oct 2026)
// D4 dispersion E = -sum_pairs C6 f(r) zetac6 is a pair sum; the pairs are independent, so a
// contiguous range of the pair list goes to each device. Per step a helper evaluates
// k_dc6dcn_per_pair (needs gw/dgw of all atoms, copied from the own device) and k_dispersion on
// its range and returns grad[3N], dE/dCN[N] and E; the own device adds them (atomicAdd, other
// streams write d_grad concurrently). The C6 refresh of k_dc6dcn_per_pair writes the helper's
// private C6 slice, so energy-only calls (no dc6dcn) see the C6 of the last gradient step
// exactly as on one device. Summation order differs from the one-device run (FP64 rounding).
// ============================================================================
std::string FFWorkspaceGPU::compactDispSplitStatus() const
{
    const auto& I = *m_impl;
    if (I.dcomp_failed) return "unavailable: D4 list not split over the devices";
    if (I.dcomp_parts.empty()) return {};
    std::string list = std::to_string(I.own_device);
    for (auto& pp : I.dcomp_parts) list += "," + std::to_string(pp->dev);
    return "compact D4 list on devices [" + list + "], " + std::to_string(I.dcomp_calls) + " calls";
}

std::string FFWorkspaceGPU::dispSplitStatus() const
{
    const auto& I = *m_impl;
    if (I.coul_split_devs.empty()) return {};
    if (!I.disp_split_status.empty()) return I.disp_split_status;
    if (I.disp_parts.empty()) return "configured, not used";
    std::string list = std::to_string(I.own_device);
    for (auto& pp : I.disp_parts) list += "," + std::to_string(pp->dev);
    return "dispersion pairs on devices [" + list + "], " + std::to_string(I.disp_split_calls) + " calls";
}

bool FFWorkspaceGPU::prepareDispSplit()
{
    auto& impl = *m_impl;
    static const bool env_off = [] {
        const char* e = curcuma::gfnff::devopt("dev_disp_split");
        return e && std::string(e) == "0";
    }();
    constexpr int kMinPairs = 200000;   // below this the peer copies cost more than the kernels
    if (env_off || !impl.disp_split_wanted || !m_dispersion_enabled || impl.coul_split_devs.empty() || impl.disp_split_failed || impl.disp_compact
        || impl.pbc_active || m_natoms < impl.coul_split_min_atoms || impl.disp.n < kMinPairs
        || !impl.dc6dcn_gpu_ready || impl.refn_host.empty()) {
        if (!impl.disp_parts.empty()) {
            // Own C6 of the helper ranges is stale; pairs in them must never be read from the own device.
            impl.releaseDispSplit();
            impl.disp_split_failed = true;
            impl.disp_split_status = "switched off after start (conditions changed); restart the run";
        }
        return false;
    }
    if (impl.disp_split_gen == impl.disp_gen && impl.disp_split_natoms == m_natoms && !impl.disp_parts.empty())
        return true;
    impl.releaseDispSplit();
    const int N = m_natoms;
    const int nd = impl.disp.n;
    const int nparts = static_cast<int>(impl.coul_split_devs.size()) + 1;
    // Equal WORK per device, not equal pair count: the first pairs belong to the chain atoms with many D4
    // references (dc6dcn 4.4 ms on 1/4 of the pairs), the last ones to waters (1.4 ms).
    std::vector<int> bounds(nparts + 1, 0);
    bounds[nparts] = nd;
    try {
        CudaBuffer<long long> d_scan;
        d_scan.alloc(nd);
        disp_pair_cost_scan(nd, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr, impl.d_atom_types.ptr,
                            d_scan.ptr, impl.stream);
        checkCuda(cudaStreamSynchronize(impl.stream), "disp cost scan");
        auto at = [&](int i) { long long v = 0; cudaMemcpy(&v, d_scan.ptr + i, sizeof(v), cudaMemcpyDeviceToHost); return v; };
        const long long total = at(nd - 1);
        for (int k = 1; k < nparts; ++k) {
            const long long target = total * k / nparts;
            int lo = 0, hi = nd - 1;   // first index with scan >= target
            while (lo < hi) { const int mid = lo + (hi - lo) / 2; if (at(mid) >= target) hi = mid; else lo = mid + 1; }
            bounds[k] = std::max(lo + 1, bounds[k - 1]);
        }
        d_scan.free();
        for (int h = 0; h < nparts - 1; ++h) {
            auto part = std::make_unique<FFWorkspaceGPUImpl::DispSplitPart>();
            part->dev = impl.coul_split_devs[h];
            part->p0 = bounds[h + 1];
            part->p1 = bounds[h + 2];
            const int n = part->p1 - part->p0;
            if (cudaSetDevice(part->dev) != cudaSuccess)
                throw std::runtime_error("cudaSetDevice(" + std::to_string(part->dev) + ") failed");
            int can = 0;
            cudaDeviceCanAccessPeer(&can, part->dev, impl.own_device);
            if (can) cudaDeviceEnablePeerAccess(impl.own_device, 0);
            cudaGetLastError();
            // Oct 2026: lowest priority, so the EEQ helper work (high priority) overtakes the dispersion blocks
            int prio_lo = 0, prio_hi = 0;
            cudaDeviceGetStreamPriorityRange(&prio_lo, &prio_hi);
            const int kLowPriority = prio_lo;
            if (cudaStreamCreateWithPriority(&part->stream, cudaStreamDefault, kLowPriority) != cudaSuccess
                || cudaEventCreateWithFlags(&part->done, cudaEventDisableTiming) != cudaSuccess)
                throw std::runtime_error("stream/event setup failed on device " + std::to_string(part->dev));
            upload_refn_const(impl.refn_host.data(), static_cast<int>(impl.refn_host.size()));
            part->idx_i.alloc(n); part->idx_j.alloc(n);
            part->C6.alloc(n); part->r4r2ij.alloc(n); part->r0_sq.alloc(n); part->zetac6.alloc(n);
            part->r_cut.alloc(n); part->dc6ij.alloc(n); part->dc6ji.alloc(n);
            part->x.alloc(N); part->y.alloc(N); part->z.alloc(N);
            part->atom_types.alloc(N);
            part->gw.alloc(N * D4_MAX_REF); part->dgw.alloc(N * D4_MAX_REF);
            part->c6flat.alloc(impl.d_c6_flat.n);
            part->grad.alloc(3 * N); part->dEdcn.alloc(N); part->E.alloc(1);
            const int own = impl.own_device;
            auto cp = [&](void* dst, const void* src, size_t bytes) {
                cudaMemcpyPeer(dst, part->dev, src, own, bytes);
            };
            const size_t o = static_cast<size_t>(part->p0);
            cp(part->idx_i.ptr, impl.disp.idx_i.ptr + o, sizeof(int) * n);
            cp(part->idx_j.ptr, impl.disp.idx_j.ptr + o, sizeof(int) * n);
            cp(part->C6.ptr, impl.disp.C6.ptr + o, sizeof(double) * n);
            cp(part->r4r2ij.ptr, impl.disp.r4r2ij.ptr + o, sizeof(double) * n);
            cp(part->r0_sq.ptr, impl.disp.r0_sq.ptr + o, sizeof(double) * n);
            cp(part->zetac6.ptr, impl.disp.zetac6.ptr + o, sizeof(double) * n);
            cp(part->r_cut.ptr, impl.disp.r_cut.ptr + o, sizeof(double) * n);
            cp(part->atom_types.ptr, impl.d_atom_types.ptr, sizeof(int) * N);
            cp(part->c6flat.ptr, impl.d_c6_flat.ptr, sizeof(double) * impl.d_c6_flat.n);
            if (impl.dc6_tab_enabled) part->tab.prepare(impl.host_atom_types, 48);
            impl.disp_parts.push_back(std::move(part));
        }
        cudaSetDevice(impl.own_device);
        for (auto& pp : impl.disp_parts) {
            int can = 0;
            cudaDeviceCanAccessPeer(&can, impl.own_device, pp->dev);
            if (can) cudaDeviceEnablePeerAccess(pp->dev, 0);
        }
        cudaGetLastError();
        const int nh = nparts - 1;
        impl.d_disp_part_grad.alloc(3 * N * nh);
        impl.d_disp_part_dEdcn.alloc(N * nh);
        impl.d_disp_part_E.alloc(nh);
        if (!impl.ev_disp_in) cudaEventCreateWithFlags(&impl.ev_disp_in, cudaEventDisableTiming);
        impl.disp_own_n = bounds[1];
        impl.disp_split_gen = impl.disp_gen;
        impl.disp_split_natoms = N;
        // The own device wrote its slice only; the helpers start from the list-build C6.
        cudaDeviceSynchronize();
    } catch (const std::exception& e) {
        impl.releaseDispSplit();
        cudaSetDevice(impl.own_device);
        impl.disp_split_failed = true;
        impl.disp_split_status = std::string("unavailable: ") + e.what();
        return false;
    }
    return true;
}

/// Enqueue the helper work of one step. Must run after the own device's coordinates (and, for
/// the gradient, the Gaussian weights d_gw/d_dgw) are final on impl.stream. Needs prepareDispSplit().
void FFWorkspaceGPU::launchDispSplitHelpers(bool gradient)
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    const size_t b1 = sizeof(double) * static_cast<size_t>(N);
    cudaEventRecord(impl.ev_disp_in, impl.stream);
    int h = 0;
    for (auto& pp : impl.disp_parts) {
        auto& P = *pp;
        const int n = P.p1 - P.p0;
        cudaSetDevice(P.dev);
        cudaStreamWaitEvent(P.stream, impl.ev_disp_in, 0);
        cudaMemcpyPeerAsync(P.x.ptr, P.dev, impl.coords.d_x.ptr, impl.own_device, b1, P.stream);
        cudaMemcpyPeerAsync(P.y.ptr, P.dev, impl.coords.d_y.ptr, impl.own_device, b1, P.stream);
        cudaMemcpyPeerAsync(P.z.ptr, P.dev, impl.coords.d_z.ptr, impl.own_device, b1, P.stream);
        cudaMemsetAsync(P.grad.ptr, 0, 3 * b1, P.stream);
        cudaMemsetAsync(P.dEdcn.ptr, 0, b1, P.stream);
        cudaMemsetAsync(P.E.ptr, 0, sizeof(double), P.stream);
        LaunchConfig cfg = getLaunchConfig(n, m_block_size);
        if (gradient) {
            const size_t bw = sizeof(double) * static_cast<size_t>(N) * D4_MAX_REF;
            cudaMemcpyPeerAsync(P.gw.ptr, P.dev, impl.d_gw.ptr, impl.own_device, bw, P.stream);
            cudaMemcpyPeerAsync(P.dgw.ptr, P.dev, impl.d_dgw.ptr, impl.own_device, bw, P.stream);
            if (P.tab.ok())
                launch_dc6dcn_tabulated(P.stream, N, P.tab.nt, n, P.idx_i.ptr, P.idx_j.ptr, P.atom_types.ptr,
                                        P.tab.atype_idx.ptr, P.tab.type_z.ptr, P.gw.ptr, P.dgw.ptr, P.c6flat.ptr,
                                        P.tab.A.ptr, P.tab.W.ptr, P.dc6ij.ptr, P.dc6ji.ptr,
                                        m_disp_c6_update ? P.C6.ptr : nullptr, cfg.blockSize);
            else
            k_dc6dcn_per_pair<<<cfg.gridSize, cfg.blockSize, 0, P.stream>>>(
                n, P.idx_i.ptr, P.idx_j.ptr, P.atom_types.ptr, P.gw.ptr, P.dgw.ptr, P.c6flat.ptr,
                P.dc6ij.ptr, P.dc6ji.ptr, m_disp_c6_update ? P.C6.ptr : nullptr);
        }
        k_dispersion<<<cfg.gridSize, cfg.blockSize, 0, P.stream>>>(
            n, P.idx_i.ptr, P.idx_j.ptr, P.C6.ptr, P.r4r2ij.ptr, P.r0_sq.ptr, P.zetac6.ptr, P.r_cut.ptr,
            gradient ? P.dc6ij.ptr : nullptr, gradient ? P.dc6ji.ptr : nullptr,
            P.x.ptr, P.y.ptr, P.z.ptr, P.dEdcn.ptr, P.grad.ptr, P.E.ptr);
        cudaMemcpyPeerAsync(impl.d_disp_part_grad.ptr + static_cast<size_t>(h) * 3 * N, impl.own_device,
                            P.grad.ptr, P.dev, 3 * b1, P.stream);
        cudaMemcpyPeerAsync(impl.d_disp_part_dEdcn.ptr + static_cast<size_t>(h) * N, impl.own_device,
                            P.dEdcn.ptr, P.dev, b1, P.stream);
        cudaMemcpyPeerAsync(impl.d_disp_part_E.ptr + h, impl.own_device, P.E.ptr, P.dev,
                            sizeof(double), P.stream);
        impl.readHelperFixBad(1, h, P.stream);
        cudaEventRecord(P.done, P.stream);
        ++h;
    }
    cudaSetDevice(impl.own_device);
}

/// After the own device's k_dispersion on pairs [0, disp_own_n): wait for the helpers and add their parts.
void FFWorkspaceGPU::appendDispSplitParts(void* stream_)
{
    auto& impl = *m_impl;
    cudaStream_t stream = static_cast<cudaStream_t>(stream_);
    const int N = m_natoms;
    for (auto& pp : impl.disp_parts) cudaStreamWaitEvent(stream, pp->done, 0);
    k_add_disp_parts<<<(3 * N + 255) / 256, 256, 0, stream>>>(
        N, static_cast<int>(impl.disp_parts.size()), impl.d_disp_part_grad.ptr,
        impl.d_disp_part_dEdcn.ptr, impl.d_disp_part_E.ptr, impl.d_grad.ptr, impl.d_dEdcn.ptr,
        &impl.d_energies.ptr[impl.E_DISP]);
    ++impl.disp_split_calls;
}

// Claude Generated (Sep 2026): build the (bi <= bj) tile-pair list of k_coulomb_tiles once per
// atom count. Row-major over the upper triangle; a contiguous sub-range is a balanced share
// for another device.
void FFWorkspaceGPU::ensureCoulombTiles()
{
    auto& impl = *m_impl;
    if (impl.coul_tiles_natoms == m_natoms && impl.coul_ntiles > 0) return;
    const int nb = (m_natoms + GFNFF_COUL_TILE - 1) / GFNFF_COUL_TILE;
    std::vector<int> tiles;
    tiles.reserve(static_cast<size_t>(nb) * (nb + 1));
    for (int bi = 0; bi < nb; ++bi)
        for (int bj = bi; bj < nb; ++bj) { tiles.push_back(bi); tiles.push_back(bj); }
    impl.coul_ntiles = static_cast<int>(tiles.size() / 2);
    impl.d_coul_tiles.alloc(static_cast<int>(tiles.size()));
    impl.d_coul_tiles.upload(tiles.data(), static_cast<int>(tiles.size()));
    impl.coul_tiles_natoms = m_natoms;
}

void FFWorkspaceGPU::setEEQCharges(const Vector& q)
{
    m_eeq_charges = q;
    // Claude Generated (Sep 2026): host charges supersede any pending device copy, so the
    // upload in launchChargeDependentAndFinish() must not be skipped.
    m_device_charges_ready = false;
}

void FFWorkspaceGPU::setEEQDeviceCharges(const double* d_src)
{
    // WP5-A: d_src is d_rhs[0..N-1] from EEQ solver (EEQ stream fully synced by caller).
    // Enqueue D2D copy on main workspace stream — no CPU involvement.
    cudaMemcpyAsync(m_impl->d_charges.ptr, d_src, m_natoms * sizeof(double),
                    cudaMemcpyDeviceToDevice, m_impl->stream);
    m_device_charges_ready = true;
}

void FFWorkspaceGPU::setTopologyCharges(const Vector& q)
{
    m_topology_charges = q;
}

void FFWorkspaceGPU::setD3CN(const Vector& cn)
{
    m_cn = cn;
}

void FFWorkspaceGPU::setCNDerivatives(const Vector& /* cn */, const Vector& /* cnf */,
                                       const std::vector<SpMatrix>& /* dcn */)
{
    // WP5-B (May 2026): No-op. CNF for the Coulomb postprocess (TERM 1b / k_subtract_qtmp)
    // already lives on GPU as the topology-constant `impl.eeq_topo.d_cnf` buffer from
    // uploadEEQTopologyParams(). The previous per-step copy into m_cnf was only used as a
    // size probe for the do_subtract guard, which now checks impl.coul_self_on_gpu directly.
}

void FFWorkspaceGPU::setE0(double e0)
{
    m_e0 = e0;
}

void FFWorkspaceGPU::updateBondHBCN(const std::vector<double>& hb_cn_values)
{
    const int nb = m_impl->bonds.n;
    if (nb == 0 || static_cast<int>(hb_cn_values.size()) != nb) return;
    m_impl->bonds.hb_cn_H.upload(hb_cn_values.data(), nb);
}

// Claude Generated (Apr 2026): Re-upload HB alpha (H,B) pair list after dynamic HB re-detection.
// Mirrors the construction-time logic at ff_workspace_gpu.cu:848-870.
void FFWorkspaceGPU::updateHBAlphaPairs(const std::vector<BondHBEntry>& bond_hb_data,
                                          const std::vector<int>& atom_types)
{
    if (!m_impl) return;
    const auto& rcov_d3 = GFNFFParameters::covalent_rad_d3;
    constexpr double rcov_43 = 4.0 / 3.0;
    constexpr double rcov_scal = 1.78;

    // Dec 2026 (Claude Generated): offsets first, then the entries in parallel (11M pairs at 98k atoms); same order as a serial pass
    const size_t ne = bond_hb_data.size();
    std::vector<size_t> off(ne + 1, 0);
    for (size_t e = 0; e < ne; ++e) {
        const int H = bond_hb_data[e].H;
        size_t c = 0;
        if (((H < m_natoms) ? atom_types[H] : 0) >= 1)
            for (int B : bond_hb_data[e].B_atoms)
                c += ((B < m_natoms) ? atom_types[B] : 0) >= 1;
        off[e + 1] = off[e] + c;
    }
    std::vector<int> hb_h_idx(off[ne]), hb_b_idx(off[ne]);
    std::vector<double> hb_rcov(off[ne]);
    auto fill = [&](size_t a, size_t b) {
        for (size_t e = a; e < b; ++e) {
            const int H = bond_hb_data[e].H;
            const int ati = (H < m_natoms) ? atom_types[H] : 0;
            if (ati < 1) continue;
            size_t q = off[e];
            for (int B : bond_hb_data[e].B_atoms) {
                const int atj = (B < m_natoms) ? atom_types[B] : 0;
                if (atj < 1) continue;
                hb_h_idx[q] = H;
                hb_b_idx[q] = B;
                hb_rcov[q] = rcov_scal * rcov_43 * (rcov_d3[ati - 1] + rcov_d3[atj - 1]);
                ++q;
            }
        }
    };
    const int T = off[ne] < 200000 ? 1 : std::max(1, m_host_threads);
    if (T == 1) {
        fill(0, ne);
    } else {
        std::vector<std::thread> workers;
        for (int t = 0; t < T; ++t)
            workers.emplace_back(fill, ne * t / T, ne * (t + 1) / T);
        for (auto& w : workers) w.join();
    }
    m_impl->hb_alpha.upload(hb_h_idx, hb_b_idx, hb_rcov, m_impl->stream);
    m_impl->hba_cn_build = -1;
}

/// Prepare the device build of the (H, B) list: slots per hydrogen for the X-H bonds with X = N or O. False: use the host path.
bool FFWorkspaceGPU::hbAlphaDeviceReady(const std::vector<Bond>& bonds, const std::vector<int>& atom_types)
{
    static const bool off = [] { const char* e = curcuma::gfnff::devopt("dev_hb_alpha_device"); return e && std::string(e) == "0"; }();
    if (!m_impl || off || m_impl->pbc_active || m_impl->cn_ref_coords.empty() || !m_cn_pairs_on_gpu) return false;
    auto& I = *m_impl;
    const int N = m_natoms, nb = static_cast<int>(bonds.size());
    if (I.hba_keys >= 0) return I.hba_keys == 1 && I.hba_slot.n >= nb && I.bonds.n == nb;
    I.hba_keys = 0;
    if (nb == 0 || I.bonds.n != nb || static_cast<int>(atom_types.size()) < N) return false;
    std::vector<int> off_h(N + 1, 0), slot(nb, -1), hyd(nb, -1), other(nb, -1);
    for (int b = 0; b < nb; ++b) {   // same choice of A and H as GFNFF::rebuildBondHBDataCore
        const int i = bonds[b].i, j = bonds[b].j;
        if (i < 0 || j < 0 || i >= N || j >= N) continue;
        const int H = atom_types[i] == 1 ? i : atom_types[j] == 1 ? j : -1, A = H == i ? j : i;
        if (H < 0 || (atom_types[A] != 7 && atom_types[A] != 8)) continue;
        hyd[b] = H; other[b] = A;
        ++off_h[H + 1];
    }
    for (int a = 0; a < N; ++a) off_h[a + 1] += off_h[a];
    if (off_h[N] == 0) return false;
    std::vector<int> key(off_h[N], -1), fill(off_h.begin(), off_h.end() - 1);
    for (int b = 0; b < nb; ++b) {
        if (hyd[b] < 0) continue;
        for (int q = off_h[hyd[b]]; q < fill[hyd[b]]; ++q)
            if (key[q] == other[b]) return false;   // the same bond twice: host path
        slot[b] = fill[hyd[b]]++;
        key[slot[b]] = other[b];
    }
    I.hba_off.upload(off_h.data(), N + 1);
    I.hba_A.upload(key.data(), off_h[N]);
    I.hba_slot.upload(slot.data(), nb);
    I.hba_H.upload(hyd.data(), nb);
    I.hba_has.alloc(off_h[N]);
    I.hba_counter.alloc(1);
    I.hba_keys = 1;
    return true;
}

#ifndef USE_SYCL   // plain names: scripts/cuda2sycl.py rewrites the launches below
#define k_hb_alpha_select_sycl k_hb_alpha_select_cu
#define k_hb_alpha_bonds_sycl k_hb_alpha_bonds_cu
#endif
/// (H, B) list, nr_hb and hb_H_atom from the triples on the device; valid until the CN pair list is rebuilt (max_disp_bohr is
/// its displacement limit). Claude Generated (Dec 2026).
void FFWorkspaceGPU::updateHBAlphaOnDevice(double max_disp_bohr)
{
    auto& I = *m_impl;
    auto& P = I.hb_alpha;
    const int n = I.hbonds.n, nb = I.bonds.n;
    cudaMemsetAsync(I.hba_has.ptr, 0, sizeof(int) * I.hba_has.n, I.stream);
    int count = 0, cap = std::max(P.idx_H.n, 4096);
    for (int attempt = 0; n > 0 && attempt < 3; ++attempt) {
        P.idx_H.ensure(cap); P.idx_B.ensure(cap); P.rcov_sum.ensure(cap);
        cudaMemsetAsync(I.hba_counter.ptr, 0, sizeof(int), I.stream);
        k_hb_alpha_select_sycl<<<(n + 255) / 256, 256, 0, I.stream>>>(n, I.hbonds.idx_i.ptr, I.hbonds.idx_j.ptr, I.hbonds.idx_k.ptr,
            I.d_atom_types.ptr, I.hba_off.ptr, I.hba_A.ptr, I.cn_ref_coords.d_rx.ptr, I.cn_ref_coords.d_ry.ptr, I.cn_ref_coords.d_rz.ptr,
            27.5, 2.0 * max_disp_bohr, cap, I.hba_counter.ptr, I.hba_has.ptr, P.idx_H.ptr, P.idx_B.ptr, P.rcov_sum.ptr);
        checkCuda(cudaMemcpyAsync(&count, I.hba_counter.ptr, sizeof(int), cudaMemcpyDeviceToHost, I.stream), "hb alpha count");
        checkCuda(cudaStreamSynchronize(I.stream), "k_hb_alpha_select");
        if (count <= cap) break;
        cap = count + count / 4;
    }
    if (count > cap) throw std::runtime_error("GPU hydrogen-bond pairs: count exceeds the buffer after reruns");
    P.n = count;
    k_hb_alpha_bonds_sycl<<<(nb + 255) / 256, 256, 0, I.stream>>>(nb, I.hba_slot.ptr, I.hba_H.ptr, I.hba_has.ptr, I.bonds.nr_hb.ptr, I.bonds.hb_H_atom.ptr);
    checkCuda(cudaGetLastError(), "k_hb_alpha_bonds launch");
    I.hba_cn_build = m_cn_pair_builds;
    invalidateGraph();   // a captured graph (CUDA) holds the length and the pointers of the former list
}

bool FFWorkspaceGPU::hbAlphaOnDevice() const { return m_impl && m_impl->hba_cn_build >= 0; }
bool FFWorkspaceGPU::hbAlphaOutdated() const { return hbAlphaOnDevice() && m_impl->hba_cn_build != m_cn_pair_builds; }
void FFWorkspaceGPU::setHBTriplesOnHost(bool on) { if (m_impl) m_impl->hb_triples_on_host = on; }

// Claude Generated (Apr 2026): Re-upload per-bond nr_hb and hb_H_atom to GPU BondSoA.
// Called after updateHBAlphaPairs() to keep k_bonds kernel HB modulation current.
void FFWorkspaceGPU::updateBondHBMetadata(const std::vector<int>& nr_hb,
                                            const std::vector<int>& hb_H_atom)
{
    if (!m_impl) return;
    const int nb = m_impl->bonds.n;
    if (nb == 0) return;
    if (static_cast<int>(nr_hb.size()) != nb || static_cast<int>(hb_H_atom.size()) != nb)
        return;
    m_impl->bonds.nr_hb.upload(nr_hb.data(), nb, m_impl->stream);
    m_impl->bonds.hb_H_atom.upload(hb_H_atom.data(), nb, m_impl->stream);
}

// ============================================================================
// GPU HB CN per-bond computation (Apr 2026)
// Replaces CPU HB CN loop in gfnff_gpu_method.cpp.
// ============================================================================
void FFWorkspaceGPU::computeBondHBCN()
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    if (N <= 0 || (impl.hb_alpha.n == 0 && impl.hba_cn_build < 0)) return;   // a short list may be empty: then the CN is zero

    // Allocate/zero per-H accumulator
    if (!impl.d_hb_cn_per_atom.ptr || impl.d_hb_cn_per_atom.n < N)
        impl.d_hb_cn_per_atom.alloc(N);
    cudaMemsetAsync(impl.d_hb_cn_per_atom.ptr, 0, N * sizeof(double), impl.stream);

    // Pass 1: accumulate HB CN per H-atom
    auto cfg1 = getLaunchConfig(std::max(impl.hb_alpha.n, 1), m_block_size);
    k_hb_cn_per_atom<<<cfg1.gridSize, cfg1.blockSize, 0, impl.stream>>>(
        impl.hb_alpha.n,
        impl.hb_alpha.idx_H.ptr,
        impl.hb_alpha.idx_B.ptr,
        impl.hb_alpha.rcov_sum.ptr,
        impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
        impl.d_hb_cn_per_atom.ptr,
        27.5,   // kn
        900.0); // thr_sq
    {   // fixed-point accumulator -> double (order-independent, docs/GPU_REPRODUCIBILITY.md)
        auto cfgc = getLaunchConfig(N, m_block_size);
        k_fix_to_double<<<cfgc.gridSize, cfgc.blockSize, 0, impl.stream>>>(
            N, impl.d_hb_cn_per_atom.ptr, 1.0 / GFNFF_FIX_CN);
    }

    // Pass 2: map per-H CN to per-bond CN
    auto cfg2 = getLaunchConfig(impl.bonds.n, m_block_size);
    k_hb_cn_map_to_bonds<<<cfg2.gridSize, cfg2.blockSize, 0, impl.stream>>>(
        impl.bonds.n,
        impl.bonds.nr_hb.ptr,
        impl.bonds.hb_H_atom.ptr,
        impl.d_hb_cn_per_atom.ptr,
        impl.bonds.hb_cn_H.ptr);

    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info("  GPU HB CN per-bond computed on GPU");
}

void FFWorkspaceGPU::setCoulombSelfEnergyParams(const Vector& chi_base, const Vector& gam,
                                                  const Vector& alp,
                                                  const Vector& chi_static)
{
    m_coul_chi_base   = chi_base;
    m_coul_gam        = gam;
    m_coul_alp        = alp;
    m_coul_chi_static = chi_static;

    // Upload Coulomb self-energy parameters to GPU
    // Claude Generated (March 2026): GPU-side Coulomb TERM 2+3 + qtmp
    // WP5-B (May 2026): CNF no longer uploaded here — topology-constant eeq_topo.d_cnf
    // (from uploadEEQTopologyParams) is used directly by k_coulomb_postprocess.
    const int N = m_natoms;
    if (chi_base.size() == N && gam.size() == N && alp.size() == N) {
        auto& impl = *m_impl;
        impl.d_coul_chi_base.alloc(N);
        impl.d_coul_gam.alloc(N);
        impl.d_coul_alp.alloc(N);
        impl.d_coul_chi_base.upload(chi_base.data(), N);
        impl.d_coul_gam.upload(gam.data(), N);
        impl.d_coul_alp.upload(alp.data(), N);
        impl.coul_self_on_gpu = true;
    }
}

/// Claude Generated (Oct 2026): device array k_hbonds writes the per-triple energies to, or nullptr when
/// recording is off or the array does not cover the current list (then the kernel records nothing).
static double* hbTripleEnergyTarget(FFWorkspaceGPUImpl& impl, bool record)
{
    return (record && impl.hbonds.n > 0 && impl.hb_triple_energy.n >= impl.hbonds.n)
        ? impl.hb_triple_energy.ptr : nullptr;
}

/// Claude Generated (Oct 2026): grow the per-triple energy array to the current list. A new device
/// pointer is baked into a captured Phase-1 graph, so the graph is dropped when the array moves.
static void ensureHBTripleEnergyBuffer(FFWorkspaceGPUImpl& impl, FFWorkspaceGPU& ws)
{
    const double* before = impl.hb_triple_energy.ptr;
    impl.hb_triple_energy.ensure(impl.hbonds.n);
    if (impl.hb_triple_energy.ptr != before)
        ws.invalidateGraph();
}

void FFWorkspaceGPU::setRecordHBondEnergies(bool on)
{
    if (on == m_record_hb_energies)
        return;
    m_record_hb_energies = on;
    m_hb_energy_valid = false;
    if (on)
        ensureHBTripleEnergyBuffer(*m_impl, *this);
    // The kernel argument changes (nullptr <-> array): a captured graph would keep the old one.
    invalidateGraph();
}

bool FFWorkspaceGPU::downloadHBondEnergies(std::vector<GFNFFHBondEnergy>& out)
{
    out.clear();
    auto& impl = *m_impl;
    const int n = impl.hbonds.n;
    if (!m_hb_energy_valid || n <= 0 || impl.hb_triple_energy.n < n)
        return false;
    // k_hbonds runs on a worker stream; wait for the device before reading its arrays.
    std::vector<double> e(n);
    std::vector<int> a(n), h(n), b(n), ct(n);
    cudaError_t err = cudaDeviceSynchronize();
    if (err == cudaSuccess) err = cudaMemcpy(e.data(), impl.hb_triple_energy.ptr, n * sizeof(double), cudaMemcpyDeviceToHost);
    if (err == cudaSuccess) err = cudaMemcpy(a.data(), impl.hbonds.idx_i.ptr, n * sizeof(int), cudaMemcpyDeviceToHost);
    if (err == cudaSuccess) err = cudaMemcpy(h.data(), impl.hbonds.idx_j.ptr, n * sizeof(int), cudaMemcpyDeviceToHost);
    if (err == cudaSuccess) err = cudaMemcpy(b.data(), impl.hbonds.idx_k.ptr, n * sizeof(int), cudaMemcpyDeviceToHost);
    if (err == cudaSuccess) err = cudaMemcpy(ct.data(), impl.hbonds.case_type.ptr, n * sizeof(int), cudaMemcpyDeviceToHost);
    if (err != cudaSuccess) {
        CurcumaLogger::warn(std::string("FFWorkspaceGPU: download of the hydrogen-bond triple energies failed: ")
                            + cudaGetErrorString(err));
        return false;
    }
    // Device order is the order of the uploaded list (HBondSoA::upload keeps it).
    out.resize(n);
    for (int m = 0; m < n; ++m)
        out[m] = { a[m], h[m], b[m], ct[m], e[m] };
    return true;
}

void FFWorkspaceGPU::updateHBonds(const std::vector<GFNFFHydrogenBond>& hbonds,
                                    const std::vector<int>& atom_types)
{
    // Re-upload HBond SoA after dynamic re-detection.
    // Claude Generated (March 2026): Needed because updateHBXBIfNeeded() may find
    // additional HBonds on re-detection that weren't in the initial parameter set.
    if (m_staged_list_upload)   // Oct 2026: same device content, see stagedHBondUpload()
        stagedHBondUpload(*m_impl, m_impl->hbonds, hbonds, atom_types, m_host_threads);
    else
        m_impl->hbonds.upload(hbonds, atom_types, m_impl->stream);
    ++m_impl->hb_gen;
    // Claude Generated (Oct 2026): per-triple energies belong to the old list until the next launch.
    m_hb_energy_valid = false;
    if (m_record_hb_energies)
        ensureHBTripleEnergyBuffer(*m_impl, *this);
    // Store for CPU vs GPU comparison debugging. Oct 2026: only where that comparison runs
    // (verbosity >= 3 in the GPU wrapper); the deep copy was ~1 ms per MD re-detection.
    if (CurcumaLogger::get_verbosity() >= 3)
        m_last_hbonds = hbonds;
    else
        m_last_hbonds.clear();
}

FFWorkspaceGPU::HbSearchStats FFWorkspaceGPU::hbSearchStats() const { return m_impl->hb_stats; }

int FFWorkspaceGPU::detectHBondsOnDevice(const GFNFFHBDetectInputs& in, std::vector<int>& hb_i,
                                         std::vector<int>& hb_j, std::vector<int>& hb_k,
                                         std::vector<int>* hb_case, std::vector<int>* hb_parent)
{
    ++m_impl->hb_gen;   // new list content (helpers of the list split re-copy it)
    auto& impl = *m_impl;
    HBDetectDev& D = impl.hbdet;
    HBondSoA& soa = impl.hbonds;
    const int N = m_natoms;
    auto pol = thrust::cuda::par.on(impl.stream);
    // -gfnff.dev_stepphase=1: phase times on stderr (timing only), Claude Generated (Nov 2026)
    static const bool hd_log = [] { const char* e = curcuma::gfnff::devopt("dev_stepphase"); return e && *e && std::string(e) != "0"; }();
    auto hd_t = std::chrono::steady_clock::now();
    auto hd_lap = [&](const char* what) {
        if (!hd_log) return;
        checkCuda(cudaStreamSynchronize(impl.stream), "hb detect lap");
        const auto now = std::chrono::steady_clock::now();
        fmt::print(stderr, "HBDEV {} {:.2f}\n", what, std::chrono::duration<double, std::milli>(now - hd_t).count());
        hd_t = now;
    };

    // inputs (a few arrays of N and the CSR lists: well below 1 MB on urea400-water1000)
    D.bas.upload(in.basicity.data(), N);
    D.aci.upload(in.acidity.data(), N);
    D.q.upload(in.charge.data(), N);
    D.ab_ok.upload(in.ab_ok.data(), N);
    D.hyd_list.upload(in.hb_hyd_list.data(), static_cast<int>(in.hb_hyd_list.size()));
    D.bond_off.upload(in.bond_off.data(), N + 1);
    D.bond_idx.upload(in.bond_idx.data(), static_cast<int>(in.bond_idx.size()));
    D.hyd_off.upload(in.hyd_off.data(), N + 1);
    D.hyd_idx.upload(in.hyd_idx.data(), static_cast<int>(in.hyd_idx.size()));
    D.nbr_off.upload(in.nbr_off.data(), N + 1);
    D.nbr_idx.upload(in.nbr_idx.data(), static_cast<int>(in.nbr_idx.size()));
    {
        std::vector<double> repz86(86, 1.0);
        for (size_t z = 0; z < repz86.size() && z < GFNFFParameters::repz.size(); ++z) repz86[z] = GFNFFParameters::repz[z];
        D.repz.upload(repz86.data(), 86);
    }
    if (!D.counter.ptr) D.counter.alloc(1);
    hd_lap("upload");

    // pass 1: AB pairs (compacted), pass 2: one warp per AB pair; both write into buffers of a capacity that grows
    // when the counter shows an overflow (the kernels count past the end and the pass is rerun larger)
    const long long n_pairs = static_cast<long long>(N) * (N - 1) / 2;
    D.fx.ensure(N); D.fy.ensure(N); D.fz.ensure(N);
    if (!D.ab_counter.ptr) D.ab_counter.alloc(1);
    // Dec 23, 2026 (triclinic stage 6): a skewed cell keeps wrapped fractional floats in fx/fy/fz (HbSkewF pre-screen)
    const bool hb_skew = impl.pbc_skew_w[0] > 0.0;
    HbSkewF skf {};
    if (hb_skew) {
        double amax = 0.0;   // max_c sum_a |A_ca|: bound of the float error of d
        for (int c = 0; c < 3; ++c)
            amax = std::max(amax, std::abs(impl.pbc_skew_A[c]) + std::abs(impl.pbc_skew_A[3 + c]) + std::abs(impl.pbc_skew_A[6 + c]));
        const double delta = std::sqrt(3.0) * amax * 3e-7;
        for (int e = 0; e < 9; ++e) skf.A[e] = static_cast<float>(impl.pbc_skew_A[e]);
        skf.thr2_hi = static_cast<float>(in.hbthr2 + 8.0 * delta * std::sqrt(in.hbthr2) + 1e-4 * in.hbthr2);
    }
    {
        auto c = getLaunchConfigLight(N, m_block_size);
        if (hb_skew)
            k_hb_to_frac_skew<<<c.gridSize, c.blockSize, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr,
                impl.coords.d_z.ptr, D.fx.ptr, D.fy.ptr, D.fz.ptr);
        else
        k_hb_to_float<<<c.gridSize, c.blockSize, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr,
            impl.coords.d_z.ptr, D.fx.ptr, D.fy.ptr, D.fz.ptr);
        checkCuda(cudaGetLastError(), "k_hb_to_float launch");
    }
    // Dec 17, 2026 (Claude Generated): cell list of `n` atoms (list = nullptr: all) with edge >= sqrt(thr); false = all-pairs search
    static const bool hb_cells_on = [] { const char* e = curcuma::gfnff::devopt("dev_hb_cells"); return !e || std::string(e) != "0"; }();
    int3 nc = make_int3(0, 0, 0);
    // Dec 23, 2026 (triclinic stage 6): a skewed cell bins fractional coordinates (k_hb_*_skew), n_a = floor(w_a / edge)
    auto build_cells = [&](int n, const int* list, double thr) -> bool {
        if (hb_skew) {
            if (!hb_cells_on || !impl.pbc_active || !m_list_fast_rebuild || n <= 0) return false;
            const double edge = std::sqrt(thr) * 1.001 + 0.05;
            nc = make_int3(static_cast<int>(impl.pbc_skew_w[0] / edge), static_cast<int>(impl.pbc_skew_w[1] / edge),
                           static_cast<int>(impl.pbc_skew_w[2] / edge));
            if (nc.x < 3 || nc.y < 3 || nc.z < 3) return false;
            const int ncell = nc.x * nc.y * nc.z;
            impl.hb_cid.ensure(n); impl.hb_atom.ensure(n); impl.hb_cell_start.ensure(ncell + 1);
            k_hb_cell_id_skew<<<(n + 255) / 256, 256, 0, impl.stream>>>(n, list, impl.coords.d_x.ptr, impl.coords.d_y.ptr,
                impl.coords.d_z.ptr, nc, impl.hb_cid.ptr, impl.hb_atom.ptr);
            thrust::device_ptr<int> ck(impl.hb_cid.ptr), cv(impl.hb_atom.ptr);
            thrust::stable_sort_by_key(pol, ck, ck + n, cv);
            k_hb_cell_start<<<(ncell + 256) / 256, 256, 0, impl.stream>>>(n, ncell, impl.hb_cid.ptr, impl.hb_cell_start.ptr);
            checkCuda(cudaGetLastError(), "hb cell list (skew)");
            return true;
        }
        if (!hb_cells_on || !impl.pbc_active || !m_list_fast_rebuild || impl.pbc_L[0] <= 0.0 || n <= 0) return false;
        const double edge = std::sqrt(thr) * 1.001 + 0.05;
        nc = make_int3(static_cast<int>(impl.pbc_L[0] / edge), static_cast<int>(impl.pbc_L[1] / edge), static_cast<int>(impl.pbc_L[2] / edge));
        if (nc.x < 3 || nc.y < 3 || nc.z < 3) return false;
        const int ncell = nc.x * nc.y * nc.z;
        impl.hb_cid.ensure(n); impl.hb_atom.ensure(n); impl.hb_cell_start.ensure(ncell + 1);
        k_hb_cell_id<<<(n + 255) / 256, 256, 0, impl.stream>>>(n, list, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cid.ptr, impl.hb_atom.ptr);
        thrust::device_ptr<int> ck(impl.hb_cid.ptr), cv(impl.hb_atom.ptr);
        thrust::stable_sort_by_key(pol, ck, ck + n, cv);
        k_hb_cell_start<<<(ncell + 256) / 256, 256, 0, impl.stream>>>(n, ncell, impl.hb_cid.ptr, impl.hb_cell_start.ptr);
        checkCuda(cudaGetLastError(), "hb cell list");
        return true;
    };
    const bool ab_cells = build_cells(N, nullptr, in.hbthr1);
    // Dec 23, 2026 (Claude Generated): record the route (read-only diagnostics, hbSearchStats())
    ++impl.hb_stats.calls;
    if (hb_skew) ++impl.hb_stats.skew_calls;
    if (ab_cells) ++impl.hb_stats.ab_cell_calls;
    impl.hb_stats.last_ab_cells[0] = ab_cells ? nc.x : 0;
    impl.hb_stats.last_ab_cells[1] = ab_cells ? nc.y : 0;
    impl.hb_stats.last_ab_cells[2] = ab_cells ? nc.z : 0;
    impl.hb_stats.last_hnb_cells[0] = impl.hb_stats.last_hnb_cells[1] = impl.hb_stats.last_hnb_cells[2] = 0;
    int n_ab = 0;
    int ab_cap = std::max(D.ab_cap, 1 << 17);
    for (int attempt = 0; attempt < 4; ++attempt) {
        D.ab_i.ensure(ab_cap); D.ab_j.ensure(ab_cap);
        int zero = 0;
        D.ab_counter.upload(&zero, 1);
        auto cfg = getLaunchConfig64(n_pairs, m_block_size);   // GA3: was narrowed to int
        if (kListRowPerWarp) { cfg.gridSize = (N + 7) / 8; cfg.blockSize = 256; }
        if (ab_cells && hb_skew)
            k_hb_ab_pairs_cells_skew<<<(N + 3) / 4, 128, 0, impl.stream>>>(
                N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, D.bas.ptr, D.aci.ptr, D.ab_ok.ptr, in.hbthr1,
                nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr, ab_cap, D.ab_counter.ptr, D.ab_i.ptr, D.ab_j.ptr);
        else if (ab_cells)
            k_hb_ab_pairs_cells<<<(N + 3) / 4, 128, 0, impl.stream>>>(
                N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, D.bas.ptr, D.aci.ptr, D.ab_ok.ptr, in.hbthr1,
                impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr,
                ab_cap, D.ab_counter.ptr, D.ab_i.ptr, D.ab_j.ptr);
#ifndef USE_SYCL
        else if (cudaRowLists(impl, kRowHbAB))   // Dec 24, 2026: one row per warp, spheres around 32 atoms (same candidate set)
            k_hb_ab_pairs_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(
                N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, D.bas.ptr, D.aci.ptr, D.ab_ok.ptr,
                in.hbthr1, ab_cap, D.ab_counter.ptr, D.ab_i.ptr, D.ab_j.ptr, listSpheresCu(impl, N));
#endif
        else
        k_hb_ab_pairs<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
            N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, D.bas.ptr, D.aci.ptr, D.ab_ok.ptr,
            in.hbthr1, ab_cap, D.ab_counter.ptr, D.ab_i.ptr, D.ab_j.ptr LIST_SPHERES(listSpheres(impl, N)));
        checkCuda(cudaGetLastError(), "k_hb_ab_pairs launch");
        checkCuda(cudaStreamSynchronize(impl.stream), "k_hb_ab_pairs sync");
        D.ab_counter.download(&n_ab, 1);
        checkCuda(cudaStreamSynchronize(impl.stream), "hb ab count download");
        if (n_ab <= ab_cap) break;
        ab_cap = n_ab + n_ab / 4;
    }
    D.ab_cap = std::max(D.ab_cap, ab_cap);
    if (hd_log) fmt::print(stderr, "HBDEV n_ab {}\n", n_ab);
    hd_lap("ab_pairs");
    if (n_ab > ab_cap) throw std::runtime_error("GPU H-bond detection: AB pair count exceeds the buffer after reruns");

    // L1 (Nov 2026, Claude Generated): with a cell, the hydrogens near each AB atom for k_hb_detect_pbc
#ifdef USE_SYCL
    const bool hb_fast = m_list_fast_rebuild;   // Dec 2026: k_hb_hnb_sycl tests the distance without a cell too
#else
    // Dec 24, 2026: without a cell too (k_hb_hnb_cu tests the distance there), see cudaRowLists
    const bool hb_fast = (impl.pbc_active || cudaRowLists(impl, kRowHnb)) && m_list_fast_rebuild;
#endif
    if (hb_fast && n_ab > 0) {
        const int n_hyd = static_cast<int>(in.hb_hyd_list.size());
        D.hnb_cnt.ensure(N); D.hnb_off.ensure(N + 1);
        const int hnb_blocks = kListRowPerWarp ? (N + 3) / 4 : (N + 127) / 128;   // one warp per atom, or one thread
        const bool hnb_cells = build_cells(n_hyd, D.hyd_list.ptr, in.hbthr2);
        ++impl.hb_stats.hnb_calls;
        if (hnb_cells) {
            ++impl.hb_stats.hnb_cell_calls;
            impl.hb_stats.last_hnb_cells[0] = nc.x;
            impl.hb_stats.last_hnb_cells[1] = nc.y;
            impl.hb_stats.last_hnb_cells[2] = nc.z;
        }
        if (hnb_cells && hb_skew)
            k_hb_hnb_cells_skew<<<(N + 127) / 128, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.fx.ptr, D.fy.ptr, D.fz.ptr, D.ab_ok.ptr, skf, nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr, D.hnb_cnt.ptr, nullptr, nullptr);
        else if (hnb_cells)
            k_hb_hnb_cells<<<(N + 127) / 128, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.ab_ok.ptr, in.hbthr2, impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr,
                D.hnb_cnt.ptr, nullptr, nullptr);
#ifndef USE_SYCL
        else if (cudaRowLists(impl, kRowHnb))
            k_hb_hnb_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.ab_ok.ptr, D.hyd_list.ptr, n_hyd, in.hbthr2, D.hnb_cnt.ptr, nullptr, nullptr, listSpheresCu(impl, n_hyd, D.hyd_list.ptr));
#endif
        else
        k_hb_hnb<<<hnb_blocks, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            D.ab_ok.ptr, D.hyd_list.ptr, n_hyd, in.hbthr2, D.hnb_cnt.ptr, nullptr, nullptr LIST_SPHERES(listSpheres(impl, n_hyd, D.hyd_list.ptr)));
        exclusive_scan_int(D.hnb_cnt.ptr, D.hnb_off.ptr, N, impl.stream);
        int last[2] = { 0, 0 };
        checkCuda(cudaMemcpyAsync(&last[0], D.hnb_off.ptr + (N - 1), sizeof(int), cudaMemcpyDeviceToHost, impl.stream), "hnb off");
        checkCuda(cudaMemcpyAsync(&last[1], D.hnb_cnt.ptr + (N - 1), sizeof(int), cudaMemcpyDeviceToHost, impl.stream), "hnb cnt");
        checkCuda(cudaStreamSynchronize(impl.stream), "hnb count sync");
        const int total = last[0] + last[1];
        checkCuda(cudaMemcpyAsync(D.hnb_off.ptr + N, &total, sizeof(int), cudaMemcpyHostToDevice, impl.stream), "hnb end");
        if (D.hnb_idx.n < std::max(total, 1)) D.hnb_idx.ensure(std::max(total + total / 8, 1));
        if (hnb_cells && hb_skew)
            k_hb_hnb_cells_skew<<<(N + 127) / 128, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.fx.ptr, D.fy.ptr, D.fz.ptr, D.ab_ok.ptr, skf, nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr, nullptr, D.hnb_off.ptr, D.hnb_idx.ptr);
        else if (hnb_cells)
            k_hb_hnb_cells<<<(N + 127) / 128, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.ab_ok.ptr, in.hbthr2, impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr,
                nullptr, D.hnb_off.ptr, D.hnb_idx.ptr);
#ifndef USE_SYCL
        else if (cudaRowLists(impl, kRowHnb))
            k_hb_hnb_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.ab_ok.ptr, D.hyd_list.ptr, n_hyd, in.hbthr2, nullptr, D.hnb_off.ptr, D.hnb_idx.ptr, impl.d_sphere_h.ptr);
#endif
        else
        k_hb_hnb<<<hnb_blocks, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            D.ab_ok.ptr, D.hyd_list.ptr, n_hyd, in.hbthr2, nullptr, D.hnb_off.ptr, D.hnb_idx.ptr
            LIST_SPHERES(impl.pbc_active ? nullptr : impl.d_sphere_h.ptr));
        checkCuda(cudaGetLastError(), "k_hb_hnb launch");
        checkCuda(cudaStreamSynchronize(impl.stream), "hnb write sync");
        if (hd_log) fmt::print(stderr, "HBDEV hnb_total {}\n", total);
        hd_lap("h_neighbours");
    }

    int cap = std::max(D.cap, 1 << 20);
    int count = 0;
    for (int attempt = 0; attempt < 4 && n_ab > 0; ++attempt) {
        D.key.ensure(cap); D.ct.ensure(cap); D.par.ensure(cap);
        int zero = 0;
        D.counter.upload(&zero, 1);
        const int threads = 128;   // 4 warps per block, one warp per AB pair
        const long long blocks = (static_cast<long long>(n_ab) * 32 + threads - 1) / threads;
        // L1 (Nov 2026): with a cell the float minimum-image pre-filter (same entries, setListFastRebuild(false) = former kernel)
        if (hb_fast && hb_skew)
            k_hb_detect_skew<<<static_cast<unsigned>(blocks), threads, 0, impl.stream>>>(
                n_ab, D.ab_i.ptr, D.ab_j.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.fx.ptr, D.fy.ptr, D.fz.ptr, N, impl.d_atom_types.ptr, D.bas.ptr, D.aci.ptr, D.q.ptr,
                D.hyd_list.ptr, static_cast<int>(in.hb_hyd_list.size()),
                D.bond_off.ptr, D.bond_idx.ptr, D.hyd_off.ptr, D.hyd_idx.ptr, D.nbr_off.ptr, D.nbr_idx.ptr,
                in.hbthr1, in.hbthr2, in.min_pair_energy, cap, D.counter.ptr, D.key.ptr, D.ct.ptr, D.par.ptr,
                D.hnb_off.ptr, D.hnb_idx.ptr, skf);
        else if (hb_fast)
            k_hb_detect_pbc<<<static_cast<unsigned>(blocks), threads, 0, impl.stream>>>(
                n_ab, D.ab_i.ptr, D.ab_j.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                D.fx.ptr, D.fy.ptr, D.fz.ptr, N, impl.d_atom_types.ptr, D.bas.ptr, D.aci.ptr, D.q.ptr,
                D.hyd_list.ptr, static_cast<int>(in.hb_hyd_list.size()),
                D.bond_off.ptr, D.bond_idx.ptr, D.hyd_off.ptr, D.hyd_idx.ptr, D.nbr_off.ptr, D.nbr_idx.ptr,
                in.hbthr1, in.hbthr2, in.min_pair_energy, cap, D.counter.ptr, D.key.ptr, D.ct.ptr, D.par.ptr,
                D.hnb_off.ptr, D.hnb_idx.ptr);
        else
        k_hb_detect<<<static_cast<unsigned>(blocks), threads, 0, impl.stream>>>(
            n_ab, D.ab_i.ptr, D.ab_j.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            D.fx.ptr, D.fy.ptr, D.fz.ptr, N, impl.d_atom_types.ptr, D.bas.ptr, D.aci.ptr, D.q.ptr,
            D.hyd_list.ptr, static_cast<int>(in.hb_hyd_list.size()),
            D.bond_off.ptr, D.bond_idx.ptr, D.hyd_off.ptr, D.hyd_idx.ptr, D.nbr_off.ptr, D.nbr_idx.ptr,
            in.hbthr1, in.hbthr2, in.min_pair_energy, cap, D.counter.ptr, D.key.ptr, D.ct.ptr, D.par.ptr);
        checkCuda(cudaGetLastError(), "k_hb_detect launch");
        checkCuda(cudaStreamSynchronize(impl.stream), "k_hb_detect sync");
        D.counter.download(&count, 1);
        checkCuda(cudaStreamSynchronize(impl.stream), "hb count download");
        if (count <= cap) break;
        cap = count + count / 4;
    }
    D.cap = std::max(D.cap, cap);
    if (hd_log) fmt::print(stderr, "HBDEV n_entries {}\n", count);
    hd_lap("detect");
    if (count > cap) throw std::runtime_error("GPU H-bond detection: entry count exceeds the buffer after reruns");
    impl.hb_stats.last_n_ab = n_ab;
    impl.hb_stats.last_entries = count;

    const int n = count;
    soa.n = n;
    hb_i.clear(); hb_j.clear(); hb_k.clear();
    if (hb_case) hb_case->clear();
    if (hb_parent) hb_parent->clear();
    if (n == 0) { soa.total_nb_B = 0; soa.total_nb_C = 0; return 0; }

    // deterministic order: sort by (A, H, B)
    D.perm.ensure(D.cap);
    thrust::device_ptr<int> pp(D.perm.ptr);
    thrust::device_ptr<long long> pk(D.key.ptr);
    thrust::sequence(pol, pp, pp + n);
    thrust::sort_by_key(pol, pk, pk + n, pp);
    hd_lap("sort");

    CudaBuffer<int>* icols[] = { &soa.idx_i, &soa.idx_j, &soa.idx_k, &soa.elem_A, &soa.elem_B, &soa.case_type,
                                 &soa.nb_B_offset, &soa.nb_B_count, &soa.acceptor_parent, &soa.nb_C_offset,
                                 &soa.nb_C_count };
    CudaBuffer<double>* dcols[] = { &soa.q_H, &soa.q_A, &soa.q_B, &soa.basicity_A, &soa.basicity_B,
                                    &soa.acidity_A, &soa.acidity_B, &soa.r_cut, &soa.repz_B };
    // with a margin (Dec 2026): a list that grows by a few triples freed and allocated 20 buffers, and every cudaFree waits
    // for the kernels of the device (18 instead of 2 ms for the fill at 41472 atoms, CUDA; SYCL: 9 ms at 4.1 million entries)
#ifdef USE_SYCL
    const auto cap_for = [](int have, int need) { return need <= have ? need : need + need / 16; };
#else
    const auto cap_for = [](int have, int need) { return need <= have ? need : need + need / 8; };
#endif
    for (auto* b : icols) b->ensure(cap_for(b->n, n));
    for (auto* b : dcols) b->ensure(cap_for(b->n, n));
    {
        auto cfg = getLaunchConfigLight(n, m_block_size);   // the two fill kernels are __launch_bounds__(256, 4)
        k_hb_fill_columns<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
            n, N, D.key.ptr, D.perm.ptr, D.ct.ptr, D.par.ptr, impl.d_atom_types.ptr, D.bas.ptr, D.aci.ptr, D.q.ptr,
            D.repz.ptr, D.nbr_off.ptr, D.nbr_idx.ptr,
            soa.idx_i.ptr, soa.idx_j.ptr, soa.idx_k.ptr, soa.elem_A.ptr, soa.elem_B.ptr,
            soa.q_H.ptr, soa.q_A.ptr, soa.q_B.ptr, soa.basicity_A.ptr, soa.basicity_B.ptr,
            soa.acidity_A.ptr, soa.acidity_B.ptr, soa.r_cut.ptr, soa.case_type.ptr, soa.acceptor_parent.ptr,
            soa.repz_B.ptr, soa.nb_B_count.ptr, soa.nb_C_count.ptr);
        checkCuda(cudaGetLastError(), "k_hb_fill_columns launch");
        thrust::device_ptr<int> cB(soa.nb_B_count.ptr), oB(soa.nb_B_offset.ptr);
        thrust::device_ptr<int> cC(soa.nb_C_count.ptr), oC(soa.nb_C_offset.ptr);
        thrust::exclusive_scan(pol, cB, cB + n, oB);
        thrust::exclusive_scan(pol, cC, cC + n, oC);
        int lastB[2] = {0, 0}, lastC[2] = {0, 0};   // {offset, count} of the last entry
        checkCuda(cudaMemcpyAsync(&lastB[0], soa.nb_B_offset.ptr + n - 1, sizeof(int), cudaMemcpyDeviceToHost, impl.stream), "hb tail");
        checkCuda(cudaMemcpyAsync(&lastB[1], soa.nb_B_count.ptr + n - 1, sizeof(int), cudaMemcpyDeviceToHost, impl.stream), "hb tail");
        checkCuda(cudaMemcpyAsync(&lastC[0], soa.nb_C_offset.ptr + n - 1, sizeof(int), cudaMemcpyDeviceToHost, impl.stream), "hb tail");
        checkCuda(cudaMemcpyAsync(&lastC[1], soa.nb_C_count.ptr + n - 1, sizeof(int), cudaMemcpyDeviceToHost, impl.stream), "hb tail");
        checkCuda(cudaStreamSynchronize(impl.stream), "hb fill sync");
        soa.total_nb_B = lastB[0] + lastB[1];
        soa.total_nb_C = lastC[0] + lastC[1];
        if (soa.total_nb_B > 0) soa.nb_B_flat.ensure(cap_for(soa.nb_B_flat.n, soa.total_nb_B));
        if (soa.total_nb_C > 0) soa.nb_C_flat.ensure(cap_for(soa.nb_C_flat.n, soa.total_nb_C));
        k_hb_fill_neighbors<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
            n, soa.idx_k.ptr, soa.case_type.ptr, soa.acceptor_parent.ptr, D.nbr_off.ptr, D.nbr_idx.ptr,
            soa.nb_B_offset.ptr, soa.nb_C_offset.ptr, soa.nb_B_flat.ptr, soa.nb_C_flat.ptr);
        checkCuda(cudaStreamSynchronize(impl.stream), "k_hb_fill_neighbors sync");
    }
    hd_lap("fill");

    static const bool hash_log = [] { const char* e = curcuma::gfnff::devopt("dev_listhash"); return e && *e && std::string(e) != "0"; }();
    if (!impl.hb_triples_on_host && !hash_log && !hb_case && !hb_parent) {
        m_last_hbonds.clear();
        return n;
    }
    hb_i.resize(n); hb_j.resize(n); hb_k.resize(n);
    soa.idx_i.download(hb_i.data(), n, impl.stream);
    soa.idx_j.download(hb_j.data(), n, impl.stream);
    soa.idx_k.download(hb_k.data(), n, impl.stream);
    if (hb_case) { hb_case->resize(n); soa.case_type.download(hb_case->data(), n, impl.stream); }
    if (hb_parent) { hb_parent->resize(n); soa.acceptor_parent.download(hb_parent->data(), n, impl.stream); }
    checkCuda(cudaStreamSynchronize(impl.stream), "hb triple download sync");
    hd_lap("download");
    {   // -gfnff.dev_listhash=1: FNV-1a hash of the (A, H, B) triples (L1 gate), Claude Generated (Nov 2026)
        if (hash_log) {
            std::uint64_t h = 1469598103934665603ull;
            for (const auto* v : { &hb_i, &hb_j, &hb_k })
                for (int x : *v)
                    for (int k = 0; k < 4; ++k) { h ^= (static_cast<unsigned>(x) >> (8 * k)) & 0xffu; h *= 1099511628211ull; }
            fmt::print(stderr, "LISTHASH hbtriples {} {:016x}\n", n, h);
        }
    }
    m_last_hbonds.clear();
    return n;
}

void FFWorkspaceGPU::updateXBonds(const std::vector<GFNFFHalogenBond>& xbonds,
                                    const std::vector<int>& atom_types)
{
    m_impl->xbonds.upload(xbonds, atom_types, m_impl->stream);
    // Store for CPU vs GPU comparison debugging (verbosity >= 3 only, see updateHBonds())
    if (CurcumaLogger::get_verbosity() >= 3)
        m_last_xbonds = xbonds;
    else
        m_last_xbonds.clear();
}

void FFWorkspaceGPU::updateRepulsion(const std::vector<GFNFFRepulsion>& bonded_reps,
                                       const std::vector<GFNFFRepulsion>& nonbonded_reps)
{
    // Claude Generated (Sep 2026): RepulsionSoA::upload() sets its own `n` (the count used
    // by every kernel launch) from the passed vector on every call and grows the backing
    // CudaBuffer only if the new count exceeds current capacity — safe for both a growing
    // and a shrinking pair count, no separate resize path needed.
    if (m_staged_list_upload) {   // Oct 2026: same device content, see stagedListUpload()
        stagedRepulsionUpload(*m_impl, m_impl->bonded_rep, bonded_reps, m_host_threads);
        stagedRepulsionUpload(*m_impl, m_impl->nonbonded_rep, nonbonded_reps, m_host_threads);
        return;
    }
    m_impl->bonded_rep.upload(bonded_reps, m_impl->stream);
    m_impl->nonbonded_rep.upload(nonbonded_reps, m_impl->stream);
    ++m_impl->rep_gen;
}

void FFWorkspaceGPU::updateDispersion(const std::vector<GFNFFDispersion>& pairs)
{
    // Claude Generated (Sep 2026): see the declaration. DispersionSoA::upload() sets disp.n from
    // the vector (also for 0 pairs) and grows each buffer only when needed.
    auto& impl = *m_impl;
    ++impl.disp_gen;
    impl.disp_compact = false;   // GA2: a host-built list is always the full one
    if (m_staged_list_upload) {
        // Oct 2026: staged upload (see stagedListUpload()); fills the device columns with the
        // values of the serial path.
        DispersionSoA& d = impl.disp;
        d.n = static_cast<int>(pairs.size());
        const int nd = d.n;
        if (nd == 0) return;
        d.idx_i.ensure(nd);
        d.idx_j.ensure(nd);
        d.C6.ensure(nd);
        d.r4r2ij.ensure(nd);
        d.r0_sq.ensure(nd);
        d.zetac6.ensure(nd);
        d.r_cut.ensure(nd);
        if (impl.dc6dcn_gpu_ready) {
            d.dc6dcn_ij.ensure(nd);
            d.dc6dcn_ji.ensure(nd);
        }
        const StageColumn cols[] = { { d.C6.ptr, sizeof(double) }, { d.r4r2ij.ptr, sizeof(double) },
                                     { d.r0_sq.ptr, sizeof(double) }, { d.zetac6.ptr, sizeof(double) },
                                     { d.r_cut.ptr, sizeof(double) }, { d.idx_i.ptr, sizeof(int) },
                                     { d.idx_j.ptr, sizeof(int) } };
        stagedListUpload(impl, pairs.size(), cols, 7, m_host_threads,
            [&pairs](size_t a, size_t e, size_t k0, char* const* h) {
                double* c6   = reinterpret_cast<double*>(h[0]);
                double* r4r2 = reinterpret_cast<double*>(h[1]);
                double* r0sq = reinterpret_cast<double*>(h[2]);
                double* zeta = reinterpret_cast<double*>(h[3]);
                double* rcut = reinterpret_cast<double*>(h[4]);
                int*    ii   = reinterpret_cast<int*>(h[5]);
                int*    jj   = reinterpret_cast<int*>(h[6]);
                for (size_t k = a; k < e; ++k) {
                    const size_t q = k - k0;
                    const GFNFFDispersion& p = pairs[k];
                    c6[q]   = p.C6;
                    r4r2[q] = p.r4r2ij;
                    r0sq[q] = p.r0_squared;
                    zeta[q] = p.zetac6;
                    rcut[q] = p.r_cut;
                    ii[q]   = p.i;
                    jj[q]   = p.j;
                }
            });
        return;
    }
    impl.disp.upload(pairs, impl.stream);
    const int nd = impl.disp.n;

    // Per-pair dc6dcn outputs of k_dc6dcn_per_pair (allocated once in uploadC6ReferenceTable()).
    if (impl.dc6dcn_gpu_ready && nd > 0) {
        impl.disp.dc6dcn_ij.ensure(nd);
        impl.disp.dc6dcn_ji.ensure(nd);
    }
}

void FFWorkspaceGPU::updateCoulombPairs(const std::vector<GFNFFCoulomb>& pairs)
{
    // Claude Generated (Sep 2026): CoulombSoA::upload() sets coulomb.n from the vector.
    m_impl->coulomb.upload(pairs, m_impl->stream);
}

void FFWorkspaceGPU::setDispersionEnabled(bool v)  { m_dispersion_enabled = v; }
void FFWorkspaceGPU::setHBondEnabled(bool v)        { m_hbond_enabled = v; }
void FFWorkspaceGPU::setRepulsionEnabled(bool v)    { m_repulsion_enabled = v; }
void FFWorkspaceGPU::setCoulombEnabled(bool v)      { m_coulomb_enabled = v; }

/// Claude Generated (April 2026): Upload unit cell to GPU constant memory for PBC.
/// cell_bohr_9 and cell_bohr_inv_9 are column-major 3×3 matrices (9 doubles each).
/// Zero overhead when has_pbc==false because applyMIC() returns immediately.
void FFWorkspaceGPU::setD4PairFP32(bool on) { m_impl->disp_pair_fp32 = on; }

void FFWorkspaceGPU::setUnitCell(const double* cell_bohr_9, const double* cell_bohr_inv_9, bool has_pbc)
{
    // Claude Generated (Nov 2026, S1): the constant symbols are one state per device for the whole process; two
    // workspaces (one with a cell, one without) must not inherit each other's state, so every workspace sets them
    // before each step. The copy is skipped while the device state is already the requested one (no per-step cost
    // for the non-periodic path).
    struct CellState { int device = -1; int flag = -1; double L[9] = {}; double Linv[9] = {}; };
    static CellState s_last[16];
    static std::mutex s_mutex;
    const int flag = has_pbc ? 1 : 0;
    int dev = 0;
    cudaGetDevice(&dev);
    CellState* st = nullptr;
    {
        std::lock_guard<std::mutex> lock(s_mutex);
        for (auto& c : s_last)
            if (c.device == dev) { st = &c; break; }
        if (!st)
            for (auto& c : s_last)
                if (c.device < 0) { st = &c; st->device = dev; break; }
        bool same = st && st->flag == flag;
        if (same && has_pbc)
            same = std::memcmp(st->L, cell_bohr_9, 9 * sizeof(double)) == 0
                && std::memcmp(st->Linv, cell_bohr_inv_9, 9 * sizeof(double)) == 0;
        if (!same) {
            checkCuda(gfnffUploadCell(cell_bohr_9, cell_bohr_inv_9, flag), "setUnitCell: cell symbols upload");
            if (st) {
                st->flag = flag;
                if (has_pbc) {
                    std::memcpy(st->L, cell_bohr_9, 9 * sizeof(double));
                    std::memcpy(st->Linv, cell_bohr_inv_9, 9 * sizeof(double));
                }
            }
        }
    }
    {
        bool ortho = has_pbc;
        for (int a : { 1, 2, 3, 5, 6, 7 })
            ortho = ortho && std::abs(cell_bohr_9[a]) < 1e-9;
        for (int a = 0; a < 3; ++a)
            m_impl->pbc_L[a] = ortho ? cell_bohr_9[4 * a] : 0.0;
        // Dec 23, 2026 (triclinic stage 6): widths of a skewed cell for the fractional H-bond cell lists
        for (int a = 0; a < 3; ++a) {
            const double b2 = cell_bohr_inv_9[a] * cell_bohr_inv_9[a] + cell_bohr_inv_9[3 + a] * cell_bohr_inv_9[3 + a]
                + cell_bohr_inv_9[6 + a] * cell_bohr_inv_9[6 + a];
            m_impl->pbc_skew_w[a] = (has_pbc && !ortho && b2 > 0.0) ? 1.0 / std::sqrt(b2) : 0.0;
        }
        for (int e = 0; e < 9; ++e) m_impl->pbc_skew_A[e] = (has_pbc && !ortho) ? cell_bohr_9[e] : 0.0;
    }
    m_impl->pbc_active = has_pbc;   // the Coulomb split runs without PBC only (helpers have no cell)
}

void FFWorkspaceGPU::setDispersionTail(bool active, double rc_bohr, double volume_bohr3,
                                       const std::vector<double>& zeta_atom, const std::vector<int>& atom_types,
                                       const std::vector<double>& sqrtzr4r2, const std::vector<int>& refn)
{
    // Claude Generated (Nov 2026, S1): tables of k_d4_tail_W / k_d4_tail_atoms, the slot layout of
    // D4ParameterGenerator::homogeneousDispersionTail() (elements in order of first appearance).
    auto& impl = *m_impl;
    const int N = m_natoms;
    impl.tail_active = false;
    if (!active || N <= 0 || !(rc_bohr > 0.0) || !(volume_bohr3 > 0.0)
        || static_cast<int>(zeta_atom.size()) != N || static_cast<int>(atom_types.size()) != N)
        return;
    std::vector<int> slot_of_atom(N), slot_elem;
    std::vector<int> slot(D4_MAX_ELEM + 1, -1);
    for (int i = 0; i < N; ++i) {
        const int Z = atom_types[i];
        if (Z < 1 || Z > D4_MAX_ELEM) return;   // the pair list skips such atoms; the tail stays off, as on the CPU
        if (slot[Z] < 0) { slot[Z] = static_cast<int>(slot_elem.size()); slot_elem.push_back(Z); }
        slot_of_atom[i] = slot[Z];
    }
    const int K = static_cast<int>(slot_elem.size());
    std::vector<int> nref(K);
    std::vector<double> sqz(K);
    for (int s = 0; s < K; ++s) {
        const int e = slot_elem[s] - 1;
        nref[s] = std::min<int>(e < static_cast<int>(refn.size()) ? refn[e] : 0, D4_MAX_REF);
        sqz[s] = e < static_cast<int>(sqrtzr4r2.size()) ? sqrtzr4r2[e] : 0.0;
    }
    impl.d_tail_slot_of_atom.upload(slot_of_atom.data(), N);
    impl.d_tail_slot_elem.upload(slot_elem.data(), K);
    impl.d_tail_nref.upload(nref.data(), K);
    impl.d_tail_sqz.upload(sqz.data(), K);
    impl.d_tail_zeta.upload(zeta_atom.data(), N);
    if (impl.d_tail_W.n < K * D4_MAX_REF) impl.d_tail_W.alloc(K * D4_MAX_REF);
    const double pi = 3.14159265358979323846;
    const double rc3 = rc_bohr * rc_bohr * rc_bohr;
    const double rc5 = rc3 * rc_bohr * rc_bohr;
    impl.tail_pref6 = -(2.0 * pi / volume_bohr3) / (3.0 * rc3);
    impl.tail_pref8 = -(2.0 * pi / volume_bohr3) * 2.0 / (5.0 * rc5);
    impl.tail_K = K;
    impl.tail_active = true;
}

// ============================================================================
// GPU-only CN chain-rule setters (Claude Generated March 2026)
// ============================================================================

void FFWorkspaceGPU::setDlogDCN(const Vector& dlogdcn)
{
    m_dlogdcn = dlogdcn;
    // Upload to GPU
    auto& impl = *m_impl;
    const int N = m_natoms;
    if (dlogdcn.size() != N) return;
    if (!impl.d_dlogdcn.ptr) impl.d_dlogdcn.alloc(N);
    impl.d_dlogdcn.upload(dlogdcn.data(), N);
}

// ============================================================================
// GPU CN pair list generation (Apr 2026)
// Two-pass GPU kernels (replaced the former host O(N^2) loop, removed Oct 2026).
// ============================================================================
void FFWorkspaceGPU::generateCNPairListOnGPU()
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    if (N <= 0) return;

    // Ensure counter buffer is allocated
    if (!impl.d_cn_pair_counter.ptr) impl.d_cn_pair_counter.alloc(1);

    // Pass 1: count valid pairs
    int h_count = 0;
    impl.d_cn_pair_counter.upload(&h_count, 1);  // zero the counter

    const long long n_total = static_cast<long long>(N) * (N - 1) / 2;   // GA3: 64-bit
    auto cfg = getLaunchConfig64(n_total, m_block_size);
    if (kListRowPerWarp) { cfg.gridSize = (N + 7) / 8; cfg.blockSize = 256; }
    // Dec 2026 (Claude Generated): with a cell, candidates from a cell list instead of all N(N-1)/2 pairs
    static const bool cells_on = [] { const char* e = curcuma::gfnff::devopt("dev_cn_cells"); return !e || std::string(e) != "0"; }();
    int3 nc = make_int3(0, 0, 0);
    bool cells = false;
    if (cells_on && impl.pbc_active && m_list_fast_rebuild && impl.pbc_L[0] > 0.0
        && static_cast<int>(impl.host_atom_types.size()) == N) {
        const double rmax = gfnff_cn_rcov_max(impl.host_atom_types.data(), N);
        const double edge = (m_cn_pair_cutoff_factor * 2.0 * rmax + 2.0 * m_cn_pair_skin_bohr) * 1.001 + 0.05;
        if (rmax > 0.0) {
            nc = make_int3(static_cast<int>(impl.pbc_L[0] / edge), static_cast<int>(impl.pbc_L[1] / edge), static_cast<int>(impl.pbc_L[2] / edge));
            cells = nc.x >= 3 && nc.y >= 3 && nc.z >= 3;
        }
    }
    if (cells) {
        const int ncell = nc.x * nc.y * nc.z;
        impl.hb_cid.ensure(N); impl.hb_atom.ensure(N); impl.hb_cell_start.ensure(ncell + 1);
        k_hb_cell_id<<<(N + 255) / 256, 256, 0, impl.stream>>>(N, nullptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cid.ptr, impl.hb_atom.ptr);
        thrust::device_ptr<int> ck(impl.hb_cid.ptr), cv(impl.hb_atom.ptr);
        thrust::stable_sort_by_key(thrust::cuda::par.on(impl.stream), ck, ck + N, cv);
        k_hb_cell_start<<<(ncell + 256) / 256, 256, 0, impl.stream>>>(N, ncell, impl.hb_cid.ptr, impl.hb_cell_start.ptr);
        k_generate_cn_pairs_cells<<<(N + 3) / 4, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, m_cn_pair_cutoff_factor, 2.0 * m_cn_pair_skin_bohr, impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc,
            impl.hb_cell_start.ptr, impl.hb_atom.ptr, impl.d_cn_pair_counter.ptr, nullptr, nullptr, nullptr);
    }
#ifndef USE_SYCL
    else if (cudaRowLists(impl, kRowCN))   // Dec 24, 2026: one row per warp, spheres around 32 atoms (same pairs)
        k_generate_cn_pairs_count_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, m_cn_pair_cutoff_factor, 2.0 * m_cn_pair_skin_bohr, impl.d_cn_pair_counter.ptr, listSpheresCu(impl, N));
#endif
    else
    k_generate_cn_pairs_count<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        N,
        impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
        impl.d_atom_types.ptr,
        m_cn_pair_cutoff_factor,  // cutoff_factor (Task #10: tunable)
        2.0 * m_cn_pair_skin_bohr, // K1 (Oct 2026): Verlet skin, 0 = legacy list
        impl.d_cn_pair_counter.ptr LIST_SPHERES(listSpheres(impl, N)));
    checkCuda(cudaStreamSynchronize(impl.stream), "k_generate_cn_pairs_count sync");

    // Download count
    impl.d_cn_pair_counter.download(&h_count, 1);
    checkCuda(cudaStreamSynchronize(impl.stream), "download pair count");

    if (h_count == 0) {
        impl.n_cn_pairs = 0;
        m_cn_pairs_on_gpu = false;
        if (CurcumaLogger::get_verbosity() >= 3)
            CurcumaLogger::info("  GPU CN pair list: 0 pairs");
        return;
    }

    // Allocate pair buffers based on count
    impl.d_cn_idx_i.alloc(h_count);
    impl.d_cn_idx_j.alloc(h_count);
    impl.d_cn_rcov_sum.alloc(h_count);
    impl.n_cn_pairs = h_count;

    // Pass 2: write valid pairs
    int h_zero = 0;
    impl.d_cn_pair_counter.upload(&h_zero, 1);  // reset counter for write indices

    if (cells)
        k_generate_cn_pairs_cells<<<(N + 3) / 4, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, m_cn_pair_cutoff_factor, 2.0 * m_cn_pair_skin_bohr, impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc,
            impl.hb_cell_start.ptr, impl.hb_atom.ptr, impl.d_cn_pair_counter.ptr, impl.d_cn_idx_i.ptr, impl.d_cn_idx_j.ptr, impl.d_cn_rcov_sum.ptr);
#ifndef USE_SYCL
    else if (cudaRowLists(impl, kRowCN))
        k_generate_cn_pairs_write_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, m_cn_pair_cutoff_factor, 2.0 * m_cn_pair_skin_bohr, impl.d_cn_pair_counter.ptr,
            impl.d_cn_idx_i.ptr, impl.d_cn_idx_j.ptr, impl.d_cn_rcov_sum.ptr, impl.d_sphere.ptr);
#endif
    else
    k_generate_cn_pairs_write<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        N,
        impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
        impl.d_atom_types.ptr,
        m_cn_pair_cutoff_factor,  // cutoff_factor (Task #10: tunable)
        2.0 * m_cn_pair_skin_bohr, // K1 (Oct 2026): Verlet skin, 0 = legacy list
        impl.d_cn_pair_counter.ptr,
        impl.d_cn_idx_i.ptr,
        impl.d_cn_idx_j.ptr,
        impl.d_cn_rcov_sum.ptr LIST_SPHERES(impl.pbc_active ? nullptr : impl.d_sphere.ptr));
    checkCuda(cudaStreamSynchronize(impl.stream), "k_generate_cn_pairs_write sync");
    {   // Dec 24, 2026 (Claude Generated): -gfnff.dev_listhash=1 also hashes the CN pair list, sorted (the order is not fixed)
        static const bool on = [] { const char* e = curcuma::gfnff::devopt("dev_listhash"); return e && *e && std::string(e) != "0"; }();
        if (on) {
            std::vector<int> vi(h_count), vj(h_count);
            std::vector<double> vr(h_count);
            checkCuda(cudaMemcpy(vi.data(), impl.d_cn_idx_i.ptr, sizeof(int) * h_count, cudaMemcpyDeviceToHost), "listhash");
            checkCuda(cudaMemcpy(vj.data(), impl.d_cn_idx_j.ptr, sizeof(int) * h_count, cudaMemcpyDeviceToHost), "listhash");
            checkCuda(cudaMemcpy(vr.data(), impl.d_cn_rcov_sum.ptr, sizeof(double) * h_count, cudaMemcpyDeviceToHost), "listhash");
            std::vector<int> perm(h_count);
            for (int k = 0; k < h_count; ++k) perm[k] = k;
            std::sort(perm.begin(), perm.end(), [&](int a, int b) { return vi[a] != vi[b] ? vi[a] < vi[b] : vj[a] < vj[b]; });
            std::uint64_t h = 1469598103934665603ull;
            auto mix = [&](const void* p, size_t bytes) {
                const unsigned char* c = static_cast<const unsigned char*>(p);
                for (size_t k = 0; k < bytes; ++k) { h ^= c[k]; h *= 1099511628211ull; }
            };
            for (int k : perm) { mix(&vi[k], 4); mix(&vj[k], 4); mix(&vr[k], 8); }
            fmt::print(stderr, "LISTHASH cnpairs {} {:016x}\n", h_count, h);
            if (std::string(curcuma::gfnff::devopt("dev_listhash")) == "2")   // the pairs themselves
                for (int k : perm) fmt::print(stderr, "CNPAIR {} {} {:.17g}\n", vi[k], vj[k], vr[k]);
        }
    }

    m_cn_pairs_on_gpu = true;
    ++m_cn_pair_builds;

    // K1 (Oct 2026, Claude Generated): remember the geometry this list was built from, so
    // cnPairListStale() can measure the largest atom displacement since this build.
    if (impl.cn_ref_coords.empty()) impl.cn_ref_coords.alloc(N);
    checkCuda(cudaMemcpyAsync(impl.cn_ref_coords.d_rx.ptr, impl.coords.d_x.ptr, N * sizeof(double),
                              cudaMemcpyDeviceToDevice, impl.stream), "CN pair ref: D2D x");
    checkCuda(cudaMemcpyAsync(impl.cn_ref_coords.d_ry.ptr, impl.coords.d_y.ptr, N * sizeof(double),
                              cudaMemcpyDeviceToDevice, impl.stream), "CN pair ref: D2D y");
    checkCuda(cudaMemcpyAsync(impl.cn_ref_coords.d_rz.ptr, impl.coords.d_z.ptr, N * sizeof(double),
                              cudaMemcpyDeviceToDevice, impl.stream), "CN pair ref: D2D z");

    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info(fmt::format("  GPU CN pair list: {} pairs generated on GPU (build {})",
                                        h_count, m_cn_pair_builds));
}

// ============================================================================
// K1 (Oct 2026, Claude Generated): staleness test of the CN pair list.
// True when some atom moved more than max_disp_bohr since the last
// generateCNPairListOnGPU() (or when no list reference exists yet). Uses the same
// flag kernel as checkDisplacement(), but against the pair-list reference geometry,
// which is independent of the topology reference used by checkDisplacement().
// ============================================================================
bool FFWorkspaceGPU::cnPairListStale(double max_disp_bohr)
{
    if (!m_impl) return true;
    auto& impl = *m_impl;
    if (impl.cn_ref_coords.empty() || impl.coords.empty()) return true;
    if (!impl.d_cn_disp_flag.ptr) impl.d_cn_disp_flag.alloc(1);

    int zero = 0;
    checkCuda(cudaMemcpyAsync(impl.d_cn_disp_flag.ptr, &zero, sizeof(int),
                              cudaMemcpyHostToDevice, impl.stream), "cnPairListStale: zero flag");
    LaunchConfig cfg = getLaunchConfig(m_natoms, m_block_size);
    k_check_displacement<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        m_natoms,
        impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
        impl.cn_ref_coords.d_rx.ptr, impl.cn_ref_coords.d_ry.ptr, impl.cn_ref_coords.d_rz.ptr,
        max_disp_bohr * max_disp_bohr,
        impl.d_cn_disp_flag.ptr);
    int result = 0;
    checkCuda(cudaMemcpyAsync(&result, impl.d_cn_disp_flag.ptr, sizeof(int),
                              cudaMemcpyDeviceToHost, impl.stream), "cnPairListStale: download flag");
    checkCuda(cudaStreamSynchronize(impl.stream), "cnPairListStale: sync");
    return result != 0;
}

// ============================================================================
// WP-A (Jun 2026): on-device D4 dispersion pair-list build.
// Two-pass (count + build) device replacement for the host
// GenerateDispersionPairsNative O(N²) loop + per-build H2D upload. Opt-in.
// ============================================================================
/// Claude Generated (Oct 2026): sort key of a dispersion pair, unique per (i<j): i*N+j.
struct DispPairKey {
    long long N;
    __host__ __device__ long long operator()(int a, int b) const { return static_cast<long long>(a) * N + b; }
};

// ============================================================================
// Split of the compact D4 list over several devices (Claude Generated, Dec 2026)
// By default the helpers take the whole list (-gfnff.dev_disp_share 1): repulsion and hydrogen bonds run on the own device
// meanwhile, and equal parts were slower. The list is cut at any entry. Every device runs k_dispersion_compact_rows on all rows with its own row starts; the rows of
// the others are empty there. A helper gets its part of idx_j and the static data when the list is rebuilt, and per step
// the coordinates and the coordination numbers: weights and partner tables are formed there with the same kernels. Forces and
// dE/dCN are fixed-point sums, so they have the bits of the one-device run; the energy is rounded once per thread.
// ============================================================================
static bool prepareDispCompactSplit(FFWorkspaceGPUImpl& impl)
{
    static const bool off = [] { const char* e = curcuma::gfnff::devopt("dev_disp_split"); return e && std::string(e) == "0"; }();
    static const double share = [] { const char* e = curcuma::gfnff::devopt("dev_disp_share"); return e && *e ? std::atof(e) : 1.0; }();   // of the helpers
    const int N = impl.disp_compact_rows, nh = static_cast<int>(impl.coul_split_devs.size()), nd = impl.disp.n;
    if (off || nh == 0 || impl.disp_split_wanted || impl.dcomp_failed || !impl.disp_compact || impl.disp_pair_fp32 || impl.pbc_active
        || N < impl.coul_split_min_atoms || nd < 200000 || impl.refn_host.empty() || impl.refcn_host.empty() || !impl.d_gw.ptr) {
        if (!impl.dcomp_parts.empty()) impl.releaseDispCompactSplit();
        return false;
    }
    if (impl.dcomp_gen == impl.disp_gen && !impl.dcomp_parts.empty()) return true;
    try {
        const int own = impl.own_device, nt = impl.dc6tab.nt;
        std::vector<int> off_all(N), o(N + 1);
        checkCuda(cudaMemcpy(off_all.data(), impl.d_disp_row_off.ptr, sizeof(int) * N, cudaMemcpyDeviceToHost), "disp split: row starts");
        const auto rows = [&](int lo, int hi) {   // row starts of the entries [lo, hi), counted from lo
            for (int i = 0; i < N; ++i) o[i] = std::min(std::max(off_all[i], lo), hi) - lo;
            o[N] = hi - lo;
        };
        const int own_n = static_cast<int>(nd * (1.0 - std::min(1.0, std::max(0.0, share))));
        rows(0, own_n);
        impl.d_dcomp_row_off.ensure(N + 1);
        impl.d_dcomp_row_off.upload(o.data(), N + 1);
        const bool fresh = impl.dcomp_parts.empty();
        for (int h = 0; h < nh; ++h) {
            if (fresh) {
                auto p = std::make_unique<FFWorkspaceGPUImpl::DispCompactPart>();
                p->dev = impl.coul_split_devs[h];
                if (cudaSetDevice(p->dev) != cudaSuccess) throw std::runtime_error("cudaSetDevice(" + std::to_string(p->dev) + ") failed");
                if (cudaStreamCreate(&p->stream) != cudaSuccess || cudaEventCreateWithFlags(&p->done, cudaEventDisableTiming) != cudaSuccess)
                    throw std::runtime_error("stream/event setup failed on device " + std::to_string(p->dev));
                upload_refn_const(impl.refn_host.data(), static_cast<int>(impl.refn_host.size()));
                upload_refcn_const(impl.refcn_host.data(), static_cast<int>(impl.refcn_host.size()));
                impl.dcomp_parts.push_back(std::move(p));
            }
            auto& P = *impl.dcomp_parts[h];
            cudaSetDevice(P.dev);
            cudaStreamSynchronize(P.stream);
            const auto cut = [&](int k) { return own_n + static_cast<int>(static_cast<long long>(nd - own_n) * k / nh); };
            const int lo = cut(h), hi = cut(h + 1);
            P.n = hi - lo;
            P.weights_gen = -1;
            rows(lo, hi);
            P.row_off.ensure(N + 1);
            P.row_off.upload(o.data(), N + 1);
            P.idx_j.ensure(std::max(P.n, 1));
            for (auto* b : { &P.x, &P.y, &P.z, &P.cn, &P.zeta, &P.dEdcn }) b->ensure(N);
            for (auto* b : { &P.gw, &P.dgw }) b->ensure(N * D4_MAX_REF);
            for (auto* b : { &P.A, &P.W }) b->ensure(N * nt * D4_MAX_REF);
            P.soa.ensure(((nt + 1) * D4_MAX_REF + 3) * N);
            P.grad.ensure(3 * N); P.E.ensure(1); P.r4r2.ensure(nt * nt); P.r0sq.ensure(nt * nt); P.c6flat.ensure(impl.d_c6_flat.n);
            P.atom_types.ensure(N); P.atype_idx.ensure(N); P.type_z.ensure(nt);
            const auto cp = [&](void* d, const void* src, size_t bytes) {   // in pieces: the copies go through pinned host memory
                constexpr size_t piece = size_t(32) << 20;
                for (size_t a = 0; a < bytes; a += piece) {
                    checkCuda(cudaMemcpyPeerAsync(static_cast<char*>(d) + a, P.dev, static_cast<const char*>(src) + a, own,
                                                  std::min(piece, bytes - a), P.stream), "disp split: copy");
                    checkCuda(cudaStreamSynchronize(P.stream), "disp split: copy");
                }
            };
            cp(P.idx_j.ptr, impl.disp.idx_j.ptr + lo, sizeof(int) * static_cast<size_t>(P.n));
            cp(P.atom_types.ptr, impl.d_atom_types.ptr, sizeof(int) * N);
            cp(P.atype_idx.ptr, impl.dc6tab.atype_idx.ptr, sizeof(int) * N);
            cp(P.type_z.ptr, impl.dc6tab.type_z.ptr, sizeof(int) * nt);
            cp(P.c6flat.ptr, impl.d_c6_flat.ptr, sizeof(double) * impl.d_c6_flat.n);
            cp(P.r4r2.ptr, impl.d_disp_r4r2_tab.ptr, sizeof(double) * nt * nt);
            cp(P.r0sq.ptr, impl.d_disp_r0sq_tab.ptr, sizeof(double) * nt * nt);
            cp(P.zeta.ptr, impl.d_disp_zeta_atom.ptr, sizeof(double) * N);
        }
        cudaSetDevice(own);
        impl.d_dcomp_grad.ensure(3 * N * nh);
        impl.d_dcomp_dEdcn.ensure(N * nh);
        impl.d_dcomp_E.ensure(nh);
        if (!impl.ev_dcomp) cudaEventCreateWithFlags(&impl.ev_dcomp, cudaEventDisableTiming);
        impl.dcomp_own_n = own_n;
        impl.dcomp_gen = impl.disp_gen;
    } catch (const std::exception& e) {
        impl.releaseDispCompactSplit();
        impl.dcomp_failed = true;
        CurcumaLogger::warn(std::string("GFN-FF GPU: D4 list not split over the devices (") + e.what() + ")");
        return false;
    }
    return true;
}

/// Start the helpers; coordinates and weights are final on `st`. The results are fetched by addDispCompactParts().
static void launchDispCompactHelpers(FFWorkspaceGPUImpl& impl, bool gradient, cudaStream_t st)
{
    const int N = impl.disp_compact_rows, own = impl.own_device, nt = impl.dc6tab.nt;
    const size_t b1 = sizeof(double) * static_cast<size_t>(N);
    cudaEventRecord(impl.ev_dcomp, st);
    for (auto& pp : impl.dcomp_parts) {
        auto& P = *pp;
        cudaSetDevice(P.dev);
        cudaStreamWaitEvent(P.stream, impl.ev_dcomp, 0);
        cudaMemcpyPeerAsync(P.x.ptr, P.dev, impl.coords.d_x.ptr, own, b1, P.stream);
        cudaMemcpyPeerAsync(P.y.ptr, P.dev, impl.coords.d_y.ptr, own, b1, P.stream);
        cudaMemcpyPeerAsync(P.z.ptr, P.dev, impl.coords.d_z.ptr, own, b1, P.stream);
        const bool weights = P.weights_gen != impl.disp_weights_gen;   // frozen CN: the tables of the last update stay
        if (weights && impl.disp_weights_cn) cudaMemcpyPeerAsync(P.cn.ptr, P.dev, impl.disp_weights_cn, own, b1, P.stream);
        else if (weights) {
            cudaMemcpyPeerAsync(P.gw.ptr, P.dev, impl.d_gw.ptr, own, b1 * D4_MAX_REF, P.stream);
            cudaMemcpyPeerAsync(P.dgw.ptr, P.dev, impl.d_dgw.ptr, own, b1 * D4_MAX_REF, P.stream);
        }
        cudaEventRecord(P.done, P.stream);   // before the own kernel starts: the copies need the same engine (launchCoulombSplit)
        cudaEventSynchronize(P.done);
        if (weights) {
            if (impl.disp_weights_cn)
                k_gaussian_weights<<<(N + 255) / 256, 256, 0, P.stream>>>(N, P.cn.ptr, P.atom_types.ptr, P.gw.ptr, P.dgw.ptr);
            launch_dc6dcn_tabulated(P.stream, N, nt, 0, nullptr, nullptr, P.atom_types.ptr, P.atype_idx.ptr, P.type_z.ptr,
                                    P.gw.ptr, P.dgw.ptr, P.c6flat.ptr, P.A.ptr, P.W.ptr, nullptr, nullptr, nullptr, 256);
            P.weights_gen = impl.disp_weights_gen;
        }
        cudaMemsetAsync(P.grad.ptr, 0, 3 * b1, P.stream);
        cudaMemsetAsync(P.dEdcn.ptr, 0, b1, P.stream);
        cudaMemsetAsync(P.E.ptr, 0, sizeof(double), P.stream);
        const double* W = P.W.ptr;
#ifdef USE_SYCL   // W and dgw reordered, forces on j in P.soa (same integers as the CUDA kernel)
        k_disp_soa_sycl<<<(N + 255) / 256, 256, 0, P.stream>>>(N, nt, P.W.ptr, gradient ? P.dgw.ptr : nullptr, P.soa.ptr);
        W = P.soa.ptr;
#endif
#ifndef USE_SYCL
        if (cudaD4Xe() && !impl.pbc_active)
            launch_dispersion_compact_rows_xe_cu(cudaD4Xe(), P.stream, N, P.row_off.ptr, gradient, P.n, P.idx_j.ptr, P.atom_types.ptr,
                P.atype_idx.ptr, nt, P.gw.ptr, P.dgw.ptr, P.A.ptr, W, P.r4r2.ptr, P.r0sq.ptr, P.zeta.ptr, impl.disp_compact_rcut,
                P.x.ptr, P.y.ptr, P.z.ptr, P.dEdcn.ptr, P.grad.ptr, P.E.ptr);
        else
#endif
        launch_dispersion_compact_rows(P.stream, N, P.row_off.ptr, false, gradient, P.n, nullptr, P.idx_j.ptr, P.atom_types.ptr,
            P.atype_idx.ptr, nt, P.gw.ptr, P.dgw.ptr, P.A.ptr, W, P.r4r2.ptr, P.r0sq.ptr, P.zeta.ptr, impl.disp_compact_rcut,
            P.x.ptr, P.y.ptr, P.z.ptr, P.dEdcn.ptr, P.grad.ptr, P.E.ptr);
#ifdef USE_SYCL
        k_soa_force_add_sycl<<<(N + 255) / 256, 256, 0, P.stream>>>(N, P.soa.ptr + static_cast<size_t>((nt + 1) * D4_MAX_REF) * N, P.grad.ptr);
#endif
        checkCuda(cudaGetLastError(), "disp split: helper launch");
    }
    cudaSetDevice(own);
    impl.dcomp_pending = true;
    ++impl.dcomp_calls;
}

void FFWorkspaceGPU::launchDispersionHelpersEarly(bool gradient)
{
    auto& impl = *m_impl;
    impl.dcomp_pending = false;
    if (!m_dispersion_enabled || !impl.disp_compact || !impl.dc6dcn_gpu_ready || !impl.d_cn_final.ptr || !prepareDispCompactSplit(impl)) return;
    if (!m_frozen_cn) {
        ++impl.disp_weights_gen;
        impl.disp_weights_cn = impl.d_cn_final.ptr;
    }
    launchDispCompactHelpers(impl, gradient, impl.stream);
}

/// Fetch and add the parts of the helpers. Called after everything else of the step is launched on this device: submitting
/// a copy between two devices blocks until the kernels of the helper are done.
static void addDispCompactParts(FFWorkspaceGPUImpl& impl, cudaStream_t st)
{
    if (!impl.dcomp_pending) return;
    impl.dcomp_pending = false;
    const int N = impl.disp_compact_rows, own = impl.own_device, nh = static_cast<int>(impl.dcomp_parts.size());
    const size_t b1 = sizeof(double) * static_cast<size_t>(N);
    for (int h = 0; h < nh; ++h) {
        auto& P = *impl.dcomp_parts[h];
        cudaSetDevice(P.dev);
        cudaMemcpyPeerAsync(impl.d_dcomp_grad.ptr + static_cast<size_t>(h) * 3 * N, own, P.grad.ptr, P.dev, 3 * b1, P.stream);
        cudaMemcpyPeerAsync(impl.d_dcomp_dEdcn.ptr + static_cast<size_t>(h) * N, own, P.dEdcn.ptr, P.dev, b1, P.stream);
        cudaMemcpyPeerAsync(impl.d_dcomp_E.ptr + h, own, P.E.ptr, P.dev, sizeof(double), P.stream);
        impl.readHelperFixBad(2, h, P.stream);
        cudaEventRecord(P.done, P.stream);
    }
    cudaSetDevice(own);
    for (auto& pp : impl.dcomp_parts) cudaStreamWaitEvent(st, pp->done, 0);
    k_add_disp_parts<<<(3 * N + 255) / 256, 256, 0, st>>>(N, nh, impl.d_dcomp_grad.ptr, impl.d_dcomp_dEdcn.ptr, impl.d_dcomp_E.ptr,
        impl.d_grad.ptr, impl.d_dEdcn.ptr, &impl.d_energies.ptr[impl.E_DISP]);
    checkCuda(cudaGetLastError(), "disp split: add parts");
}

static void addListSplitParts(FFWorkspaceGPUImpl& impl, cudaStream_t st);

#ifndef USE_SYCL
// ============================================================================
// Split of the non-bonded repulsion and the H bonds over several devices (Claude Generated, Dec 2026). Every device takes
// an equal range of each list (the own device the first one). Forces and energies are fixed-point sums, so they have the
// bits of the one-device run. INACTIVE (Dec 2026): off unless -gfnff.dev_list_split 1. 4x A4500: 20736 atoms -0.8 ms per
// MD step with four devices, +5 ms with two, no gain at 41472 (the H-bond work then lands on the slowest helper).
// ============================================================================
static bool prepareListSplit(FFWorkspaceGPUImpl& impl, bool allowed)
{
    static const bool on = [] { const char* e = curcuma::gfnff::devopt("dev_list_split"); return e && std::string(e) == "1"; }();
    const int nh = static_cast<int>(impl.coul_split_devs.size()), N = impl.coul_split_natoms;
    if (!on || !allowed || nh == 0 || impl.disp_split_wanted || impl.list_failed || impl.pbc_active || impl.use_mixed_precision
        || N <= 0 || N < impl.coul_split_min_atoms || (impl.nonbonded_rep.n < 100000 && impl.hbonds.n < 10000))
        return false;
    const int own = impl.own_device;
    try {
        if (static_cast<int>(impl.list_parts.size()) != nh) {
            impl.releaseListSplit();
            for (int h = 0; h < nh; ++h) {
                auto p = std::make_unique<FFWorkspaceGPUImpl::ListPart>();
                p->dev = impl.coul_split_devs[h];
                if (cudaSetDevice(p->dev) != cudaSuccess) throw std::runtime_error("cudaSetDevice(" + std::to_string(p->dev) + ") failed");
                if (cudaStreamCreate(&p->stream) != cudaSuccess || cudaEventCreateWithFlags(&p->done, cudaEventDisableTiming) != cudaSuccess)
                    throw std::runtime_error("stream/event setup failed on device " + std::to_string(p->dev));
                upload_covalent_radii(GFNFFParameters::covalent_radii.data(), static_cast<int>(GFNFFParameters::covalent_radii.size()));
                impl.list_parts.push_back(std::move(p));
                cudaSetDevice(own);
            }
        }
        const bool new_rep = impl.list_rep_gen != impl.rep_gen, new_hb = impl.list_hb_gen != impl.hb_gen;
        if (new_rep || new_hb) {
            checkCuda(cudaStreamSynchronize(impl.stream), "list split: own list");
            const auto cut = [nh](int n, int k) { return static_cast<int>(static_cast<long long>(n) * k / (nh + 1)); };
            auto& r = impl.nonbonded_rep;
            auto& b = impl.hbonds;
            for (int h = 0; h < nh; ++h) {
                auto& P = *impl.list_parts[h];
                cudaSetDevice(P.dev);
                cudaStreamSynchronize(P.stream);
                const auto cp = [&](auto& dst, const auto& src, int lo, int count) {
                    // with a margin: every growth frees and allocates, and cudaFree waits for the whole device
                    if (dst.n < std::max(count, 1)) dst.ensure(std::max(count + count / 4, 1));
                    if (count > 0)
                        checkCuda(cudaMemcpyPeerAsync(dst.ptr, P.dev, src.ptr + lo, own, sizeof(*dst.ptr) * static_cast<size_t>(count),
                                                      P.stream), "list split: copy");
                };
                if (new_rep) {
                    const int lo = cut(r.n, h + 1);
                    P.rn = cut(r.n, h + 2) - lo;
                    cp(P.ri, r.idx_i, lo, P.rn); cp(P.rj, r.idx_j, lo, P.rn);
                    cp(P.ralpha, r.alpha, lo, P.rn); cp(P.rrepab, r.repab, lo, P.rn); cp(P.rcut, r.r_cut, lo, P.rn);
                }
                if (new_hb) {
                    const int lo = cut(b.n, h + 1);
                    P.hn = cut(b.n, h + 2) - lo;
                    cp(P.hi, b.idx_i, lo, P.hn); cp(P.hj, b.idx_j, lo, P.hn); cp(P.hk, b.idx_k, lo, P.hn);
                    cp(P.eA, b.elem_A, lo, P.hn); cp(P.eB, b.elem_B, lo, P.hn); cp(P.ct, b.case_type, lo, P.hn);
                    cp(P.par, b.acceptor_parent, lo, P.hn);
                    cp(P.obB, b.nb_B_offset, lo, P.hn); cp(P.cnB, b.nb_B_count, lo, P.hn);
                    cp(P.obC, b.nb_C_offset, lo, P.hn); cp(P.cnC, b.nb_C_count, lo, P.hn);
                    cp(P.fB, b.nb_B_flat, 0, b.total_nb_B); cp(P.fC, b.nb_C_flat, 0, b.total_nb_C);
                    cp(P.qH, b.q_H, lo, P.hn); cp(P.qA, b.q_A, lo, P.hn); cp(P.qB, b.q_B, lo, P.hn);
                    cp(P.basA, b.basicity_A, lo, P.hn); cp(P.basB, b.basicity_B, lo, P.hn);
                    cp(P.aciA, b.acidity_A, lo, P.hn); cp(P.aciB, b.acidity_B, lo, P.hn);
                    cp(P.hcut, b.r_cut, lo, P.hn); cp(P.repz, b.repz_B, lo, P.hn);
                }
            }   // no wait: the kernels follow on the same stream, the own lists change at the next re-detection only
            cudaSetDevice(own);
            impl.list_rep_own = static_cast<int>(static_cast<long long>(r.n) / (nh + 1));
            impl.list_hb_own = static_cast<int>(static_cast<long long>(b.n) / (nh + 1));
            impl.list_rep_gen = impl.rep_gen;
            impl.list_hb_gen = impl.hb_gen;
        }
        impl.d_lpart_grad.ensure(3 * N * nh);
        impl.d_lpart_Erep.ensure(nh);
        impl.d_lpart_Ehb.ensure(nh);
        if (!impl.ev_list) cudaEventCreateWithFlags(&impl.ev_list, cudaEventDisableTiming);
    } catch (const std::exception& e) {
        cudaSetDevice(own);
        impl.releaseListSplit();
        impl.list_failed = true;
        CurcumaLogger::warn(std::string("GFN-FF GPU: repulsion and H bonds not split over the devices (") + e.what() + ")");
        return false;
    }
    return true;
}
#endif

/// GA2 (Dec 2026, Claude Generated): dispersion energy (and gradient) of the compact D4 list, see k_dispersion_compact.
static void launchDispersionCompact(FFWorkspaceGPUImpl& impl, int grid, int block, bool gradient, cudaStream_t st)
{
    static const bool rows_on = [] { const char* e = curcuma::gfnff::devopt("dev_d4_rows"); return !e || std::string(e) != "0"; }();
    if (rows_on) {
        const double* W = impl.dc6tab.W.ptr;
        const int* row_off = impl.d_disp_row_off.ptr;
        int n_own = impl.disp.n;
        // usually started by launchDispersionHelpersEarly() already
        const bool started = impl.dcomp_pending && impl.dcomp_gen == impl.disp_gen;
        if (started || prepareDispCompactSplit(impl)) {
            if (!started) launchDispCompactHelpers(impl, gradient, st);
            row_off = impl.d_dcomp_row_off.ptr;
            n_own = impl.dcomp_own_n;
            if (n_own == 0) return;
        }
#ifdef USE_SYCL
        // Dec 2026: the SYCL kernel reads W and dgw reordered (k_disp_soa_sycl)
        if (!impl.disp_pair_fp32) {
            const int N = impl.disp_compact_rows, nt = impl.dc6tab.nt;
            impl.d_disp_soa.ensure(((nt + 1) * D4_MAX_REF + 3) * N);
            k_disp_soa_sycl<<<(N + 255) / 256, 256, 0, st>>>(N, nt, W, gradient ? impl.d_dgw.ptr : nullptr, impl.d_disp_soa.ptr);
            W = impl.d_disp_soa.ptr;
        }
#endif
#ifndef USE_SYCL
        if (!impl.disp_pair_fp32 && !impl.pbc_active && cudaD4Xe())
            launch_dispersion_compact_rows_xe_cu(cudaD4Xe(), st, impl.disp_compact_rows, row_off, gradient, n_own, impl.disp.idx_j.ptr,
                impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.nt, impl.d_gw.ptr, impl.d_dgw.ptr, impl.dc6tab.A.ptr, W,
                impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr, impl.d_disp_zeta_atom.ptr, impl.disp_compact_rcut,
                impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, impl.d_dEdcn.ptr, impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_DISP]);
        else if (!impl.disp_pair_fp32 && cudaSoaForces())
            launch_dispersion_compact_rows_soa_cu(st, impl.disp_compact_rows, row_off, gradient, n_own,
                impl.disp.idx_i.ptr, impl.disp.idx_j.ptr, impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.nt,
                impl.d_gw.ptr, impl.d_dgw.ptr, impl.dc6tab.A.ptr, W, impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr,
                impl.d_disp_zeta_atom.ptr, impl.disp_compact_rcut, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_dEdcn.ptr, impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_DISP],
                zeroedForceSoa(impl.d_cu_disp_fj, impl.disp_compact_rows, st));
        else
#endif
        launch_dispersion_compact_rows(st, impl.disp_compact_rows, row_off, impl.disp_pair_fp32, gradient, n_own,
            impl.disp.idx_i.ptr, impl.disp.idx_j.ptr, impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.nt,
            impl.d_gw.ptr, impl.d_dgw.ptr, impl.dc6tab.A.ptr, W, impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr,
            impl.d_disp_zeta_atom.ptr, impl.disp_compact_rcut, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_dEdcn.ptr, impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_DISP]);
#ifdef USE_SYCL
        if (!impl.disp_pair_fp32) {
            const int N = impl.disp_compact_rows;
            k_soa_force_add_sycl<<<(N + 255) / 256, 256, 0, st>>>(N, impl.d_disp_soa.ptr + static_cast<size_t>((impl.dc6tab.nt + 1) * D4_MAX_REF) * N, impl.d_grad.ptr);
        }
#endif
        return;
    }
    launch_dispersion_compact(st, grid, block, gradient, impl.disp.n, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
        impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.nt, impl.d_gw.ptr, impl.d_dgw.ptr,
        impl.dc6tab.A.ptr, impl.dc6tab.W.ptr, impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr,
        impl.d_disp_zeta_atom.ptr, impl.disp_compact_rcut, impl.coords.d_x.ptr, impl.coords.d_y.ptr,
        impl.coords.d_z.ptr, impl.d_dEdcn.ptr, impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_DISP]);
}

/// GA2 (Dec 2026, Claude Generated): check the type-pair tables r4r2ij / R0^2 bit for bit against k_disp_rows_build
/// itself (the kernel that writes them into the full list). Test system: the nt element types in order, then again,
/// 0.05 Bohr apart on a line and without a cell, so every ordered type pair (ta, tb) occurs as a pair i < j and the
/// kernel writes the values a full list would hold. False (with the reason) if any bit differs.
static bool verifyDispTypePairTables(FFWorkspaceGPUImpl& impl, int nt, double a1, double a2, double cutoff_sq,
                                     std::string& why)
{
    const int M = 2 * nt;
    const double h = 0.05;
    const double span = h * (M - 1);
    if (!(cutoff_sq > 1.01 * span * span)) { why = "test system wider than the list cutoff"; return false; }
    std::vector<int> type_z(nt);
    checkCuda(cudaMemcpy(type_z.data(), impl.dc6tab.type_z.ptr, sizeof(int) * nt, cudaMemcpyDeviceToHost), "d4 check z");
    const int np = M * (M - 1) / 2;
    std::vector<double> x(M), zero3(M, 0.0);
    std::vector<int> at(M), row_off(M + 1, 0);
    for (int k = 0; k < M; ++k) { at[k] = type_z[k % nt]; x[k] = h * k; }
    for (int i = 0; i < M; ++i) row_off[i + 1] = row_off[i] + (M - 1 - i);
    CudaBuffer<double> dx, dy, dz, gw0, zeta0, oC6, or4, or0, oz, orc;
    CudaBuffer<int> dat, droff, oi, oj;
    dx.upload(x); dy.upload(zero3); dz.upload(zero3); zeta0.upload(zero3);
    std::vector<double> gwz(static_cast<size_t>(M) * D4_MAX_REF, 0.0);
    gw0.upload(gwz);
    dat.upload(at); droff.upload(row_off);
    oi.alloc(np); oj.alloc(np); oC6.alloc(np); or4.alloc(np); or0.alloc(np); oz.alloc(np); orc.alloc(np);
    k_disp_rows_build<<<M, 256, 0, impl.stream>>>(M, dx.ptr, dy.ptr, dz.ptr, dat.ptr, cutoff_sq, gw0.ptr,
        impl.d_c6_flat.ptr, impl.d_sqrtzr4r2.ptr, zeta0.ptr, a1, a2, 0.0, droff.ptr,
        oi.ptr, oj.ptr, oC6.ptr, or4.ptr, or0.ptr, oz.ptr, orc.ptr);
    checkCuda(cudaGetLastError(), "d4 check launch");
    checkCuda(cudaStreamSynchronize(impl.stream), "d4 check sync");
    std::vector<int> hi(np), hj(np);
    std::vector<double> h4(np), h0(np), t4(static_cast<size_t>(nt) * nt), t0(static_cast<size_t>(nt) * nt);
    checkCuda(cudaMemcpy(hi.data(), oi.ptr, sizeof(int) * np, cudaMemcpyDeviceToHost), "d4 check");
    checkCuda(cudaMemcpy(hj.data(), oj.ptr, sizeof(int) * np, cudaMemcpyDeviceToHost), "d4 check");
    checkCuda(cudaMemcpy(h4.data(), or4.ptr, sizeof(double) * np, cudaMemcpyDeviceToHost), "d4 check");
    checkCuda(cudaMemcpy(h0.data(), or0.ptr, sizeof(double) * np, cudaMemcpyDeviceToHost), "d4 check");
    checkCuda(cudaMemcpy(t4.data(), impl.d_disp_r4r2_tab.ptr, sizeof(double) * nt * nt, cudaMemcpyDeviceToHost), "d4 check");
    checkCuda(cudaMemcpy(t0.data(), impl.d_disp_r0sq_tab.ptr, sizeof(double) * nt * nt, cudaMemcpyDeviceToHost), "d4 check");
    std::vector<char> seen(static_cast<size_t>(nt) * nt, 0);
    for (int p = 0; p < np; ++p) {
        if (hi[p] < 0 || hi[p] >= M || hj[p] < 0 || hj[p] >= M) { why = "pair index out of range"; return false; }
        const int tp = (hi[p] % nt) * nt + (hj[p] % nt);
        if (std::memcmp(&h4[p], &t4[tp], sizeof(double)) != 0 || std::memcmp(&h0[p], &t0[tp], sizeof(double)) != 0) {
            why = fmt::format("type pair ({}, {}) differs", type_z[hi[p] % nt], type_z[hj[p] % nt]);
            return false;
        }
        seen[tp] = 1;
    }
    for (char c : seen)
        if (!c) { why = "type pair not covered"; return false; }
    return true;
}

/// GA2 (Dec 2026, Claude Generated): turn a compact D4 list into the full one (columns C6, r4r2ij, R0^2, zetac6, r_cut
/// from the tables, C6 from the current d_gw with the build statements; dC6/dCN columns allocated, filled per step as
/// after a full build). Called before a multi-GPU dispersion split is configured, i.e. during the set-up, when d_gw
/// still holds the weights of the build: the result equals the full build.
static void expandCompactDispersion(FFWorkspaceGPUImpl& impl)
{
    if (!impl.disp_compact) return;
    impl.disp_compact = false;
    DispersionSoA& d = impl.disp;
    const int n = d.n;
    if (n <= 0) return;
    d.C6.alloc(n); d.r4r2ij.alloc(n); d.r0_sq.alloc(n); d.zetac6.alloc(n); d.r_cut.alloc(n);
    d.dc6dcn_ij.alloc(n); d.dc6dcn_ji.alloc(n);
    launch_disp_compact_expand(impl.stream, n, d.idx_i.ptr, d.idx_j.ptr, impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr,
        impl.dc6tab.nt, impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr, impl.d_disp_zeta_atom.ptr,
        impl.disp_compact_rcut, impl.d_gw.ptr, impl.d_c6_flat.ptr, d.C6.ptr, d.r4r2ij.ptr, d.r0_sq.ptr, d.zetac6.ptr,
        d.r_cut.ptr);
    checkCuda(cudaGetLastError(), "d4 compact expand launch");
    checkCuda(cudaStreamSynchronize(impl.stream), "d4 compact expand sync");
}

// -gfnff.dev_listhash=1 (Claude Generated, Nov 2026, L1 gate): FNV-1a hash of the device D4 pair list (indices and
// the five per-pair columns) after a build, on stderr; diagnostics only (downloads the list).
// GA2 (Dec 2026): a compact list is hashed as the full list it stands for (columns expanded in chunks).
static void listHashDisp(FFWorkspaceGPUImpl& impl, int n)
{
    static const bool on = [] { const char* e = curcuma::gfnff::devopt("dev_listhash"); return e && *e && std::string(e) != "0"; }();
    if (!on || n <= 0) return;
    std::uint64_t h = 1469598103934665603ull;
    auto mix = [&](const void* p, size_t bytes) {
        const unsigned char* c = static_cast<const unsigned char*>(p);
        for (size_t k = 0; k < bytes; ++k) { h ^= c[k]; h *= 1099511628211ull; }
    };
    if (impl.disp_compact) {
        std::vector<int> vi(n);
        for (int* col : { impl.disp.idx_i.ptr, impl.disp.idx_j.ptr }) {
            checkCuda(cudaMemcpy(vi.data(), col, sizeof(int) * n, cudaMemcpyDeviceToHost), "listhash");
            mix(vi.data(), sizeof(int) * n);
        }
        const int chunk = 1 << 22;
        CudaBuffer<double> tmp;
        tmp.alloc(std::min(n, chunk));
        std::vector<double> vd(std::min(n, chunk));
        for (int col = 0; col < 5; ++col)
            for (int o = 0; o < n; o += chunk) {
                const int c = std::min(chunk, n - o);
                double* outs[5] = { nullptr, nullptr, nullptr, nullptr, nullptr };
                outs[col] = tmp.ptr;
                launch_disp_compact_expand(impl.stream, c, impl.disp.idx_i.ptr + o, impl.disp.idx_j.ptr + o,
                    impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.nt, impl.d_disp_r4r2_tab.ptr,
                    impl.d_disp_r0sq_tab.ptr, impl.d_disp_zeta_atom.ptr, impl.disp_compact_rcut, impl.d_gw.ptr,
                    impl.d_c6_flat.ptr, outs[0], outs[1], outs[2], outs[3], outs[4]);
                checkCuda(cudaStreamSynchronize(impl.stream), "listhash expand");
                checkCuda(cudaMemcpy(vd.data(), tmp.ptr, sizeof(double) * c, cudaMemcpyDeviceToHost), "listhash");
                mix(vd.data(), sizeof(double) * c);
            }
        fmt::print(stderr, "LISTHASH d4pairs {} {:016x}\n", n, h);
        return;
    }
    std::vector<int> vi(n);
    std::vector<double> vd(n);
    for (int* col : { impl.disp.idx_i.ptr, impl.disp.idx_j.ptr }) {
        checkCuda(cudaMemcpy(vi.data(), col, sizeof(int) * n, cudaMemcpyDeviceToHost), "listhash");
        mix(vi.data(), sizeof(int) * n);
    }
    for (double* col : { impl.disp.C6.ptr, impl.disp.r4r2ij.ptr, impl.disp.r0_sq.ptr, impl.disp.zetac6.ptr, impl.disp.r_cut.ptr }) {
        checkCuda(cudaMemcpy(vd.data(), col, sizeof(double) * n, cudaMemcpyDeviceToHost), "listhash");
        mix(vd.data(), sizeof(double) * n);
    }
    fmt::print(stderr, "LISTHASH d4pairs {} {:016x}\n", n, h);
}

void FFWorkspaceGPU::generateDispersionPairListOnGPU(
    const std::vector<double>& gw_flat,
    const std::vector<double>& sqrtzr4r2,
    const std::vector<double>& topo_charges,
    double a1, double a2, double cutoff_bohr, double r_cut_eval_bohr)
{
    auto& impl = *m_impl;
    ++impl.disp_gen;
    const int N = m_natoms;
    if (N <= 0) return;
    // -gfnff.dev_stepphase=1: phase times of the build on stderr (timing only), Claude Generated (Nov 2026)
    static const bool db_log = [] { const char* e = curcuma::gfnff::devopt("dev_stepphase"); return e && *e && std::string(e) != "0"; }();
    auto db_t = std::chrono::steady_clock::now();
    auto db_lap = [&](const char* what) {
        if (!db_log) return;
        checkCuda(cudaStreamSynchronize(impl.stream), "disp build lap");
        const auto now = std::chrono::steady_clock::now();
        fmt::print(stderr, "DISPBUILD {} {:.2f}\n", what, std::chrono::duration<double, std::milli>(now - db_t).count());
        db_t = now;
    };
    if (!impl.dc6dcn_gpu_ready) {
        if (CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::warn("GPU disp pair build skipped: C6 reference table not uploaded");
        return;
    }

    // Use the HOST Gaussian weights (the same m_gaussian_weights getChargeWeightedC6
    // uses) for the C6 contraction so the result is bit-identical to the host list.
    // The host CN/gw is O(N) and cheap; only the O(N^2) pair loop is offloaded. The
    // device gw (computeGaussianWeightsOnGPU) is recomputed later for dc6dcn and may
    // use a slightly different CN, so we must NOT rely on it here. gw_flat is laid out
    // [atom*D4_MAX_REF + ref], zero-padded to D4_MAX_REF.
    // Dec 2026: with frozen CN (static_cn) the device weights of the last CN update stay; the host generator refreshes
    // its weights at every rebuild, which would unfreeze C6 and mix new weights with the kept partner tables.
    if (static_cast<int>(gw_flat.size()) >= N * D4_MAX_REF && !(m_frozen_cn && impl.d_gw.ptr))
        impl.d_gw.upload(gw_flat.data(), N * D4_MAX_REF);

    // Upload the element/atom tables the build kernel needs.
    impl.d_sqrtzr4r2.upload(sqrtzr4r2.data(), static_cast<int>(sqrtzr4r2.size()));
    impl.d_zeta_zeff.upload(GFNFFParameters::zeta_zeff.data(),
                            static_cast<int>(GFNFFParameters::zeta_zeff.size()));
    impl.d_zeta_c.upload(GFNFFParameters::zeta_c.data(),
                         static_cast<int>(GFNFFParameters::zeta_c.size()));
    {
        std::vector<double> q(N, 0.0);
        for (int i = 0; i < N && i < static_cast<int>(topo_charges.size()); ++i)
            q[i] = topo_charges[i];
        impl.d_topo_q.upload(q.data(), N);
    }

    // Oct 2026: per-row counts + exclusive scan, so the list is grouped by row i like the host list.
    if (impl.d_disp_pair_counter.n < N) impl.d_disp_pair_counter.alloc(N);       // row counts, then row fill counters
    if (impl.d_disp_row_off.n < N + 1) impl.d_disp_row_off.alloc(N + 1);

    db_lap("upload");
    const double cutoff_sq = cutoff_bohr * cutoff_bohr;
    const long long n_total = static_cast<long long>(N) * (N - 1) / 2;   // GA3: 64-bit
    auto cfg = getLaunchConfig64(n_total, m_block_size);

    // L1 (Nov 2026, Claude Generated): the ordered row-block build (k_disp_rows_*): same pairs, values and (i, j)
    // order as the two-pass build plus key sort below; setListFastRebuild(false) keeps the former path.
    // GA1 (Dec 2026, Claude Generated): also without a cell (there the float pre-filter is off and the pair test is
    // the double test of k_disp_pairs_count). The list is written in its final order, so the rebuild needs neither
    // the sort temporaries (20 B/pair) nor thrust's sort scratch (~12 B/pair): at 25380 atoms 3.3 GB less peak,
    // which made the first D4 rebuild of an MD run out of memory. Gate: -gfnff.dev_listhash=1 equal to the sort.
    const bool rows_build = m_list_fast_rebuild;

    // Pass 1: count surviving pairs per row i.
    if (rows_build) {
#ifdef USE_SYCL
        k_disp_rows_sycl<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, cutoff_sq, impl.d_disp_pair_counter.ptr, nullptr, nullptr, nullptr, listSpheres(impl, N));
#else
        if (cudaRowLists(impl, kRowD4))   // Dec 24, 2026: one row per warp, spheres around 32 atoms (same counts)
            k_disp_rows_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_atom_types.ptr, cutoff_sq, impl.d_disp_pair_counter.ptr, nullptr, nullptr, nullptr, listSpheresCu(impl, N));
        else
        k_disp_rows_count<<<N, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, cutoff_sq, impl.d_disp_pair_counter.ptr);
#endif
        checkCuda(cudaGetLastError(), "k_disp_rows_count launch");
    } else {
    cudaMemsetAsync(impl.d_disp_pair_counter.ptr, 0, sizeof(int) * N, impl.stream);
    k_disp_pairs_count<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
        impl.d_atom_types.ptr, cutoff_sq, impl.d_disp_pair_counter.ptr);
    }
    exclusive_scan_int(impl.d_disp_pair_counter.ptr, impl.d_disp_row_off.ptr, N, impl.stream);
    int h_last[2] = { 0, 0 };   // row_off[N-1] + count[N-1] = total
    checkCuda(cudaMemcpyAsync(&h_last[0], impl.d_disp_row_off.ptr + (N - 1), sizeof(int),
                              cudaMemcpyDeviceToHost, impl.stream), "disp row_off last");
    checkCuda(cudaMemcpyAsync(&h_last[1], impl.d_disp_pair_counter.ptr + (N - 1), sizeof(int),
                              cudaMemcpyDeviceToHost, impl.stream), "disp count last");
    checkCuda(cudaStreamSynchronize(impl.stream), "k_disp_pairs_count sync");
    const int h_count = h_last[0] + h_last[1];
    db_lap("count");

    // GA2 (Dec 2026, Claude Generated): compact list, (i, j) only (8 instead of 64 B per pair), when every other column
    // is a function of per-atom or per-type data and the only readers are the fused kernels (minimum image included; with
    // the virial of a compact list comes from k_dispersion_compact_virial), per-step C6 refresh on the tabulated dc6dcn path (C6 and dC6/dCN then come
    // from the partner tables A/W of the step), no multi-GPU dispersion split (frozen CN is fine: weights and partner tables keep the values of the last CN update), and the type-pair tables
    // equal to what k_disp_rows_build writes (checked bit for bit at every build). Otherwise the full list as before.
    // -gfnff.dev_d4_compact=0 keeps the full list.
    bool compact = false;
    impl.disp_compact_off.clear();
    {
        static const bool env_off = [] { const char* e = curcuma::gfnff::devopt("dev_d4_compact"); return e && std::string(e) == "0"; }();
        if (env_off) impl.disp_compact_off = "-gfnff.dev_d4_compact=0";
        else if (!rows_build) impl.disp_compact_off = "list_fast_rebuild false";
        else if (!m_disp_c6_update) impl.disp_compact_off = "per-step C6 refresh off";
        else if (!impl.dc6_tab_enabled) impl.disp_compact_off = "-gfnff.dev_dc6dcn_tables=0";
        else if (!impl.disp_compact_allowed || (impl.disp_split_wanted && !impl.coul_split_devs.empty())) impl.disp_compact_off = "multi-GPU split";
        else if (h_count == 0) impl.disp_compact_off = "no pairs";
        else {
            if (!impl.dc6tab.ok()) impl.dc6tab.prepare(impl.host_atom_types, 48);
            if (!impl.dc6tab.ok()) impl.disp_compact_off = "more than 48 element types";
            else {
                const int nt = impl.dc6tab.nt;
                impl.d_disp_r4r2_tab.ensure(nt * nt);
                impl.d_disp_r0sq_tab.ensure(nt * nt);
                launch_disp_type_pair_tables(impl.stream, nt, impl.dc6tab.type_z.ptr, impl.d_sqrtzr4r2.ptr, a1, a2,
                                             impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr);
                checkCuda(cudaGetLastError(), "k_disp_type_pair_tables launch");
                std::string why;
                compact = verifyDispTypePairTables(impl, nt, a1, a2, cutoff_sq, why);
                if (!compact) {
                    impl.disp_compact_off = "type-pair table check failed: " + why;
                    static bool warned = false;
                    if (!warned && CurcumaLogger::get_verbosity() >= 1) {
                        CurcumaLogger::warn("GFN-FF GPU: compact D4 pair list not used (" + impl.disp_compact_off + ")");
                        warned = true;
                    }
                }
            }
        }
        if (vramReportEnabled(m_verbosity))
            fmt::print("GFNFF-VRAM d4-build: {} pairs, {} list ({})\n", h_count, compact ? "compact 8 B/pair" : "full 64 B/pair",
                       compact ? "type-pair tables checked" : impl.disp_compact_off);
    }
    impl.disp_compact = compact;
    impl.disp_compact_rcut = r_cut_eval_bohr;
    impl.disp_compact_rows = N;

    // (Re)allocate the DispersionSoA to the device-counted pair count.
    impl.disp.n = h_count;
    impl.disp.idx_i.alloc(h_count);
    impl.disp.idx_j.alloc(h_count);
    if (compact) {   // GA2: the seven double columns are not stored
        impl.disp.C6.free();
        impl.disp.r4r2ij.free();
        impl.disp.r0_sq.free();
        impl.disp.zetac6.free();
        impl.disp.r_cut.free();
        impl.disp.dc6dcn_ij.free();
        impl.disp.dc6dcn_ji.free();
    } else {
    impl.disp.C6.alloc(h_count);
    impl.disp.r4r2ij.alloc(h_count);
    impl.disp.r0_sq.alloc(h_count);
    impl.disp.zetac6.alloc(h_count);
    impl.disp.r_cut.alloc(h_count);
    impl.disp.dc6dcn_ij.alloc(h_count);
    impl.disp.dc6dcn_ji.alloc(h_count);
    }

    if (h_count == 0) {
        impl.disp_built_on_gpu = true;
        return;
    }

    db_lap("alloc");
    if (rows_build) {
        impl.d_disp_zeta_atom.ensure(N);
        k_disp_atom_zeta<<<(N + 255) / 256, 256, 0, impl.stream>>>(N, impl.d_atom_types.ptr, impl.d_topo_q.ptr,
            impl.d_zeta_zeff.ptr, impl.d_zeta_c.ptr, impl.d_disp_zeta_atom.ptr);
        if (compact)   // GA2: same pairs and order, (i, j) only
#ifdef USE_SYCL
            k_disp_rows_sycl<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_atom_types.ptr, cutoff_sq, nullptr, impl.d_disp_row_off.ptr, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
                impl.pbc_active ? nullptr : impl.d_sphere.ptr);
#else
            if (cudaRowLists(impl, kRowD4))   // same pairs in the same order
                k_disp_rows_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                    impl.d_atom_types.ptr, cutoff_sq, nullptr, impl.d_disp_row_off.ptr, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
                    impl.d_sphere.ptr);
            else
            launch_disp_rows_build_idx(impl.stream, N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_atom_types.ptr, cutoff_sq, impl.d_disp_row_off.ptr, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr);
#endif
        else
        k_disp_rows_build<<<N, 256, 0, impl.stream>>>(
            N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, impl.d_atom_types.ptr, cutoff_sq,
            impl.d_gw.ptr, impl.d_c6_flat.ptr, impl.d_sqrtzr4r2.ptr, impl.d_disp_zeta_atom.ptr,
            a1, a2, r_cut_eval_bohr, impl.d_disp_row_off.ptr,
            impl.disp.idx_i.ptr, impl.disp.idx_j.ptr, impl.disp.C6.ptr, impl.disp.r4r2ij.ptr, impl.disp.r0_sq.ptr,
            impl.disp.zetac6.ptr, impl.disp.r_cut.ptr);
        checkCuda(cudaGetLastError(), "k_disp_rows_build launch");
        checkCuda(cudaStreamSynchronize(impl.stream), "k_disp_rows_build sync");
        db_lap("rows_build");
        listHashDisp(impl, h_count);
        impl.disp_built_on_gpu = true;
        return;
    }

    // Pass 2: write idx + per-pair static data (C6 contraction, r4r2ij, R0², zetac6).
    cudaMemsetAsync(impl.d_disp_pair_counter.ptr, 0, sizeof(int) * N, impl.stream);
    k_disp_pairs_build<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
        impl.d_atom_types.ptr, cutoff_sq,
        impl.d_gw.ptr, impl.d_c6_flat.ptr,
        impl.d_sqrtzr4r2.ptr, impl.d_topo_q.ptr,
        impl.d_zeta_zeff.ptr, impl.d_zeta_c.ptr,
        a1, a2, r_cut_eval_bohr,
        impl.d_disp_row_off.ptr,
        impl.d_disp_pair_counter.ptr,
        impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
        impl.disp.C6.ptr, impl.disp.r4r2ij.ptr, impl.disp.r0_sq.ptr,
        impl.disp.zetac6.ptr, impl.disp.r_cut.ptr);
    checkCuda(cudaStreamSynchronize(impl.stream), "k_disp_pairs_build sync");
    db_lap("build");

    // Claude Generated (Oct 2026): put the pairs in the host's serial (i, j) order. k_disp_pairs_build
    // takes its slot from a global atomic counter, so the order depended on which warp arrived first:
    // the dispersion kernels then summed in a run-dependent order and read the per-pair arrays with
    // less locality than the host list. Sort by key i*N+j (unique per pair), apply the permutation to
    // the seven per-pair arrays (dc6dcn_ij/ji are filled later, per index). -gfnff.dev_gpu_disp_sort=0
    // keeps the arrival order (for A/B timing).
    {
        const char* env_sort = curcuma::gfnff::devopt("dev_gpu_disp_sort");
        if (!(env_sort && env_sort[0] == '0')) {
            const int n = h_count;
            CudaBuffer<long long> d_key;
            CudaBuffer<int>       d_perm;
            CudaBuffer<double>    d_tmp;
            d_key.alloc(n);
            d_perm.alloc(n);
            d_tmp.alloc(n);
            // Claude Generated (Dec 2026, VRAM report): the sort temporaries are the set-up peak of the D4 list (they
            // and thrust's sort scratch sit on top of the 64 B/pair list). Print only, no effect on the build.
            if (vramReportEnabled(m_verbosity)) {
                size_t fr = 0, tot = 0;
                cudaMemGetInfo(&fr, &tot);
                fmt::print("GFNFF-VRAM d4-build: {} pairs, list {:.1f} MiB, sort temporaries key+perm+tmp {:.1f} MiB "
                           "(+ thrust sort scratch, not visible here), device used {:.1f} MiB\n",
                           n, n * 64.0 / 1048576.0, n * 20.0 / 1048576.0, (tot - fr) / 1048576.0);
            }
            auto pol = thrust::cuda::par.on(impl.stream);
            thrust::device_ptr<const int> pi(impl.disp.idx_i.ptr), pj(impl.disp.idx_j.ptr);
            thrust::device_ptr<long long> pk(d_key.ptr);
            thrust::device_ptr<int>       pp(d_perm.ptr);
            thrust::transform(pol, pi, pi + n, pj, pk, DispPairKey{static_cast<long long>(N)});
            thrust::sequence(pol, pp, pp + n);
            thrust::sort_by_key(pol, pk, pk + n, pp);
            thrust::device_ptr<double> pt(d_tmp.ptr);
            auto permute_d = [&](double* arr) {
                thrust::device_ptr<double> pa(arr);
                thrust::gather(pol, pp, pp + n, pa, pt);
                checkCuda(cudaMemcpyAsync(arr, d_tmp.ptr, sizeof(double) * n,
                                          cudaMemcpyDeviceToDevice, impl.stream), "disp sort copy");
            };
            permute_d(impl.disp.C6.ptr);
            permute_d(impl.disp.r4r2ij.ptr);
            permute_d(impl.disp.r0_sq.ptr);
            permute_d(impl.disp.zetac6.ptr);
            permute_d(impl.disp.r_cut.ptr);
            // idx_i / idx_j last: the key was built from them; reuse d_tmp bits through an int view.
            auto permute_i = [&](int* arr) {
                thrust::device_ptr<int> pa(arr);
                thrust::device_ptr<int> pti(reinterpret_cast<int*>(d_tmp.ptr));
                thrust::gather(pol, pp, pp + n, pa, pti);
                checkCuda(cudaMemcpyAsync(arr, d_tmp.ptr, sizeof(int) * n,
                                          cudaMemcpyDeviceToDevice, impl.stream), "disp sort copy");
            };
            permute_i(impl.disp.idx_i.ptr);
            permute_i(impl.disp.idx_j.ptr);
            checkCuda(cudaStreamSynchronize(impl.stream), "disp pair sort sync");
        }
    }

    db_lap("sort");
    listHashDisp(impl, h_count);
    impl.disp_built_on_gpu = true;

    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format(
            "  GPU D4 dispersion pair list: {} pairs built on GPU (was host O(N^2) + upload)", h_count));
}

/// Claude Generated (Dec 2026): VRAM report of the workspace (see ff_workspace_gpu.h). Bookkeeping only.
void FFWorkspaceGPU::deviceMemoryReport(std::vector<std::pair<std::string, std::size_t>>& out) const
{
    const auto& I = *m_impl;
    out.emplace_back("D4 pairs idx_i + idx_j (int)", wsBufSum(I.disp.idx_i, I.disp.idx_j));
    out.emplace_back("D4 pairs C6", wsBufBytes(I.disp.C6));
    out.emplace_back("D4 pairs r4r2ij", wsBufBytes(I.disp.r4r2ij));
    out.emplace_back("D4 pairs r0_sq", wsBufBytes(I.disp.r0_sq));
    out.emplace_back("D4 pairs zetac6", wsBufBytes(I.disp.zetac6));
    out.emplace_back("D4 pairs r_cut", wsBufBytes(I.disp.r_cut));
    out.emplace_back("D4 pairs dc6dcn_ij + dc6dcn_ji", wsBufSum(I.disp.dc6dcn_ij, I.disp.dc6dcn_ji));
    out.emplace_back(I.disp_compact ? "D4 compact list: type-pair tables (list = idx_i + idx_j)" : "D4 type-pair tables (full list in use)",
                     wsBufSum(I.d_disp_r4r2_tab, I.d_disp_r0sq_tab));
    out.emplace_back("D4 Gaussian weights, C6 reference table, dc6dcn tables",
                     wsBufSum(I.d_gw, I.d_dgw, I.d_c6_flat, I.dc6tab.A, I.dc6tab.W, I.dc6tab.atype_idx, I.dc6tab.type_z));
    std::size_t disp_helpers = 0;
    for (const auto& pp : I.disp_parts)
        if (pp) disp_helpers += wsBufSum(pp->idx_i, pp->idx_j, pp->atom_types, pp->C6, pp->r4r2ij, pp->r0_sq, pp->zetac6,
                                         pp->r_cut, pp->dc6ij, pp->dc6ji, pp->x, pp->y, pp->z, pp->gw, pp->dgw, pp->c6flat,
                                         pp->grad, pp->dEdcn, pp->E, pp->tab.A, pp->tab.W);
    out.emplace_back("D4 split copies (helper devices, not on this device)", disp_helpers);
    auto rep = [](const RepulsionSoA& r) { return wsBufSum(r.idx_i, r.idx_j, r.alpha, r.repab, r.r_cut); };
    out.emplace_back("repulsion pairs, non-bonded", rep(I.nonbonded_rep));
    out.emplace_back("repulsion pairs, bonded", rep(I.bonded_rep));
    out.emplace_back("repulsion device build tables",
                     wsBufSum(I.d_rep_valid, I.d_rep_metal, I.d_rep_hh_dist, I.d_rep_dum, I.d_rep_repz, I.d_rep_bond_keys,
                              I.d_rep_hh_keys, I.d_rep_counter, I.d_rep_row_off));
    out.emplace_back("Coulomb pair list + tiles",
                     wsBufSum(I.coulomb.idx_i, I.coulomb.idx_j, I.coulomb.gamma_ij, I.coulomb.r_cut, I.d_coul_tiles));
    out.emplace_back("CN pair list", wsBufSum(I.d_cn_idx_i, I.d_cn_idx_j, I.d_cn_rcov_sum));
    const auto& hb = I.hbonds;
    out.emplace_back("H-bond triples (SoA) + triple energies",
                     wsBufSum(hb.idx_i, hb.idx_j, hb.idx_k, hb.elem_A, hb.elem_B, hb.q_H, hb.q_A, hb.q_B, hb.basicity_A,
                              hb.basicity_B, hb.acidity_A, hb.acidity_B, hb.r_cut, hb.case_type, hb.nb_B_offset,
                              hb.nb_B_count, hb.nb_B_flat, hb.acceptor_parent, hb.nb_C_offset, hb.nb_C_count, hb.nb_C_flat,
                              hb.repz_B, I.hb_triple_energy));
    const auto& hd = I.hbdet;
    out.emplace_back("H-bond device detection scratch",
                     wsBufSum(hd.bas, hd.aci, hd.q, hd.repz, hd.ab_ok, hd.hyd_list, hd.bond_off, hd.bond_idx, hd.hyd_off,
                              hd.hyd_idx, hd.nbr_off, hd.nbr_idx, hd.counter, hd.ct, hd.par, hd.perm, hd.ab_counter,
                              hd.ab_i, hd.ab_j, hd.fx, hd.fy, hd.fz, hd.key, hd.hnb_cnt, hd.hnb_off, hd.hnb_idx));
    const auto& b = I.bonds;
    const auto& a = I.angles;
    const auto& d = I.dihedrals;
    const auto& v = I.inversions;
    out.emplace_back("bonded terms (bonds, angles, dihedrals, inversions)",
                     wsBufSum(b.idx_i, b.idx_j, b.r0, b.fc, b.alpha, b.rabshift, b.ff, b.cnfak_i, b.cnfak_j, b.r0_base_i,
                              b.r0_base_j, b.nr_hb, b.hb_cn_H, b.hb_H_atom, a.idx_i, a.idx_j, a.idx_k, a.ati, a.atj, a.atk,
                              a.fc, a.theta0, d.idx_i, d.idx_j, d.idx_k, d.idx_l, d.ati, d.atj, d.atk, d.atl, d.V, d.phi0,
                              d.n_period, d.is_nci, v.idx_i, v.idx_j, v.idx_k, v.idx_l, v.ati, v.atj, v.atk, v.atl, v.fc,
                              v.omega0, v.C0, v.C1, v.C2, v.potential_type));
    const auto& s = I.storsions;
    const auto& bt = I.batm;
    const auto& at = I.atm;
    const auto& x = I.xbonds;
    out.emplace_back("three-body terms (sTors, BATM, ATM, XB)",
                     wsBufSum(s.idx_i, s.idx_j, s.idx_k, s.idx_l, s.erefhalf, bt.idx_i, bt.idx_j, bt.idx_k, bt.zb3atm_i,
                              bt.zb3atm_j, bt.zb3atm_k, at.idx_i, at.idx_j, at.idx_k, at.ati, at.atj, at.atk, at.C6_ij,
                              at.C6_ik, at.C6_jk, at.s9, at.a1, at.a2, at.alp, at.triple_scale, x.idx_i, x.idx_j, x.idx_k,
                              x.elem_A, x.elem_B, x.q_X, x.q_B, x.acidity_X, x.r_cut));
    out.emplace_back("per-atom vectors (coordinates, gradient, CN, charges, snapshots, EEQ inputs)",
                     wsBufSum(I.coords.d_x, I.coords.d_y, I.coords.d_z, I.d_charges, I.d_cn, I.d_topo_charges, I.d_grad,
                              I.d_dEdcn, I.d_dlogdcn, I.d_zz_hb, I.d_hb_cn_per_atom, I.d_coul_chi_base, I.d_coul_gam,
                              I.d_coul_alp, I.ref_coords.d_rx, I.ref_coords.d_ry, I.ref_coords.d_rz, I.cn_ref_coords.d_rx,
                              I.cn_ref_coords.d_ry, I.cn_ref_coords.d_rz, I.d_disp_zeta_atom, I.d_cn_raw, I.d_cn_final,
                              I.d_atom_types, I.d_cn_d4_ref, I.d_topo_q, I.d_disp_pair_counter, I.d_disp_row_off,
                              I.d_dEdcn_snapshot, I.d_grad_snapshot, I.d_grad_after_sA, I.d_grad_after_bonds,
                              I.d_grad_after_angles, I.d_grad_after_sB, I.d_grad_after_sC, I.d_coul_part_grad,
                              I.d_disp_part_grad, I.d_disp_part_dEdcn, I.eeq_topo.d_alpha_corrected,
                              I.eeq_topo.d_gam_corrected, I.eeq_topo.d_chi_corrected, I.eeq_topo.d_cnf,
                              I.eeq_topo.d_rhs_atoms, I.hb_alpha.idx_H, I.hb_alpha.idx_B, I.hb_alpha.rcov_sum));
}

// ============================================================================
// Oct 2026: on-device non-bonded repulsion pair-list build, replacement of the host
// generateRepulsionPairsNative() (26 ms per rebuild on polymer_2x with 16 threads) plus the
// 6 ms upload. Same two-pass scheme as the D4 list above.
// ============================================================================
// -gfnff.dev_listhash=1 (Claude Generated, Nov 2026, L1 gate): hash of the device repulsion list as a set (entries
// sorted by (i, j) on the host first, because the two-pass build places a row in atomic arrival order).
static void listHashRep(FFWorkspaceGPUImpl& impl, int n)
{
    static const bool on = [] { const char* e = curcuma::gfnff::devopt("dev_listhash"); return e && *e && std::string(e) != "0"; }();
    if (!on || n <= 0) return;
    auto& nb = impl.nonbonded_rep;
    std::vector<int> vi(n), vj(n);
    std::vector<double> va(n), vr(n), vc(n);
    checkCuda(cudaMemcpy(vi.data(), nb.idx_i.ptr, sizeof(int) * n, cudaMemcpyDeviceToHost), "listhash");
    checkCuda(cudaMemcpy(vj.data(), nb.idx_j.ptr, sizeof(int) * n, cudaMemcpyDeviceToHost), "listhash");
    checkCuda(cudaMemcpy(va.data(), nb.alpha.ptr, sizeof(double) * n, cudaMemcpyDeviceToHost), "listhash");
    checkCuda(cudaMemcpy(vr.data(), nb.repab.ptr, sizeof(double) * n, cudaMemcpyDeviceToHost), "listhash");
    checkCuda(cudaMemcpy(vc.data(), nb.r_cut.ptr, sizeof(double) * n, cudaMemcpyDeviceToHost), "listhash");
    std::vector<int> perm(n);
    for (int k = 0; k < n; ++k) perm[k] = k;
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return vi[a] != vi[b] ? vi[a] < vi[b] : vj[a] < vj[b]; });
    std::uint64_t h = 1469598103934665603ull;
    auto mix = [&](const void* p, size_t bytes) {
        const unsigned char* c = static_cast<const unsigned char*>(p);
        for (size_t k = 0; k < bytes; ++k) { h ^= c[k]; h *= 1099511628211ull; }
    };
    for (int k : perm) { mix(&vi[k], 4); mix(&vj[k], 4); mix(&va[k], 8); mix(&vr[k], 8); mix(&vc[k], 8); }
    fmt::print(stderr, "LISTHASH reppairs {} {:016x}\n", n, h);
}

void FFWorkspaceGPU::generateNonbondedRepulsionOnGPU(const GFNFF::RepulsionDeviceInputs& in)
{
    ++m_impl->rep_gen;   // new list content (helpers of the list split re-copy it)
    auto& impl = *m_impl;
    const int N = m_natoms;
    if (N <= 1) return;

    impl.d_rep_valid.upload(in.valid);
    impl.d_rep_metal.upload(in.metal);
    impl.d_rep_dum.upload(in.dum);
    impl.d_rep_repz.upload(in.repz);
    impl.d_rep_bond_keys.upload(in.bond_keys);
    impl.d_rep_hh_keys.upload(in.hh_keys);
    impl.d_rep_hh_dist.upload(in.hh_dist);

    RepDevTables t{};
    t.valid = impl.d_rep_valid.ptr;  t.metal = impl.d_rep_metal.ptr;
    t.dum = impl.d_rep_dum.ptr;      t.repz = impl.d_rep_repz.ptr;
    t.bond_keys = impl.d_rep_bond_keys.ptr;  t.n_bond_keys = static_cast<int>(in.bond_keys.size());
    t.hh_keys = impl.d_rep_hh_keys.ptr;      t.hh_dist = impl.d_rep_hh_dist.ptr;
    t.n_hh_keys = static_cast<int>(in.hh_keys.size());
    t.repscaln = in.repscaln;  t.hhfac = in.hhfac;  t.hh13 = in.hh13;  t.hh14 = in.hh14;
    t.r_cut = in.r_cut_bohr;

    if (impl.d_rep_counter.n < N) impl.d_rep_counter.alloc(N);
    if (impl.d_rep_row_off.n < N + 1) impl.d_rep_row_off.alloc(N + 1);

    const double cutoff_sq = in.build_radius_bohr * in.build_radius_bohr;
    auto cfg = getLaunchConfig64(static_cast<long long>(N) * (N - 1) / 2, m_block_size);   // GA3: 64-bit

    // L1 (Nov 2026, Claude Generated): with a cell the ordered row-block build (same pair set and values, (i, j) order)
#ifdef USE_SYCL   // Dec 2026: on Intel GPUs also without a cell
    const bool rows_build = m_list_fast_rebuild;
#else
    // Dec 24, 2026: without a cell the row kernels of cudaRowLists (spheres around 32 atoms), same pairs in (i, j) order
    const bool rows_cu = cudaRowLists(impl, kRowRep) && m_list_fast_rebuild;
    const bool rows_build = (impl.pbc_active || rows_cu) && m_list_fast_rebuild;
#endif
    // Dec 2026 (Claude Generated): with a cell of at least 3 build radii per edge, candidates from a cell list
    static const bool cells_on = [] { const char* e = curcuma::gfnff::devopt("dev_rep_cells"); return !e || std::string(e) != "0"; }();
    int3 nc = make_int3(0, 0, 0);
    bool cells = false;
    if (cells_on && rows_build && impl.pbc_L[0] > 0.0) {
        const double edge = in.build_radius_bohr * 1.001 + 0.05;
        nc = make_int3(static_cast<int>(impl.pbc_L[0] / edge), static_cast<int>(impl.pbc_L[1] / edge), static_cast<int>(impl.pbc_L[2] / edge));
        cells = nc.x >= 3 && nc.y >= 3 && nc.z >= 3;
    }
    if (cells) {
        const int ncell = nc.x * nc.y * nc.z;
        impl.hb_cid.ensure(N); impl.hb_atom.ensure(N); impl.hb_cell_start.ensure(ncell + 1);
        k_hb_cell_id<<<(N + 255) / 256, 256, 0, impl.stream>>>(N, nullptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cid.ptr, impl.hb_atom.ptr);
        thrust::device_ptr<int> ck(impl.hb_cid.ptr), cv(impl.hb_atom.ptr);
        thrust::stable_sort_by_key(thrust::cuda::par.on(impl.stream), ck, ck + N, cv);
        k_hb_cell_start<<<(ncell + 256) / 256, 256, 0, impl.stream>>>(N, ncell, impl.hb_cid.ptr, impl.hb_cell_start.ptr);
        k_rep_pairs_cells<<<(N + 3) / 4, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            impl.d_atom_types.ptr, cutoff_sq, t, impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr,
            impl.d_rep_counter.ptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
        checkCuda(cudaGetLastError(), "k_rep_pairs_cells count launch");
    }
#ifndef USE_SYCL
    else if (rows_cu) {
        k_rep_rows_count_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            cutoff_sq, t, impl.d_rep_counter.ptr, listSpheresCu(impl, N));
        checkCuda(cudaGetLastError(), "k_rep_rows_count_cu launch");
    }
#endif
    else if (rows_build) {
        k_rep_rows_count<<<kListRowPerWarp ? (N + 7) / 8 : N, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
            cutoff_sq, t, impl.d_rep_counter.ptr LIST_SPHERES(listSpheres(impl, N)));
        checkCuda(cudaGetLastError(), "k_rep_rows_count launch");
    } else {
    cudaMemsetAsync(impl.d_rep_counter.ptr, 0, sizeof(int) * N, impl.stream);
    k_rep_pairs_count<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, cutoff_sq, t, impl.d_rep_counter.ptr);
    }
    exclusive_scan_int(impl.d_rep_counter.ptr, impl.d_rep_row_off.ptr, N, impl.stream);
    int h_last[2] = { 0, 0 };
    checkCuda(cudaMemcpyAsync(&h_last[0], impl.d_rep_row_off.ptr + (N - 1), sizeof(int),
                              cudaMemcpyDeviceToHost, impl.stream), "rep row_off last");
    checkCuda(cudaMemcpyAsync(&h_last[1], impl.d_rep_counter.ptr + (N - 1), sizeof(int),
                              cudaMemcpyDeviceToHost, impl.stream), "rep count last");
    checkCuda(cudaStreamSynchronize(impl.stream), "k_rep_pairs_count sync");
    const int h_count = h_last[0] + h_last[1];

    auto& nb = impl.nonbonded_rep;
    nb.n = h_count;
    if (nb.idx_i.n < h_count) {   // grow only: the SoA keeps its capacity across rebuilds
        const int cap = h_count + h_count / 8;
        nb.idx_i.alloc(cap); nb.idx_j.alloc(cap); nb.alpha.alloc(cap); nb.repab.alloc(cap); nb.r_cut.alloc(cap);
    }
    if (h_count == 0) return;

    if (rows_build) {
        if (cells)
            k_rep_pairs_cells<<<(N + 3) / 4, 128, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_atom_types.ptr, cutoff_sq, t, impl.pbc_L[0], impl.pbc_L[1], impl.pbc_L[2], nc, impl.hb_cell_start.ptr, impl.hb_atom.ptr,
                nullptr, impl.d_rep_row_off.ptr, nb.idx_i.ptr, nb.idx_j.ptr, nb.alpha.ptr, nb.repab.ptr, nb.r_cut.ptr);
#ifndef USE_SYCL
        else if (rows_cu)
            k_rep_rows_build_cu<<<(N + 7) / 8, 256, 0, impl.stream>>>(N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_atom_types.ptr, cutoff_sq, t, impl.d_rep_row_off.ptr, nb.idx_i.ptr, nb.idx_j.ptr, nb.alpha.ptr, nb.repab.ptr,
                nb.r_cut.ptr, impl.d_sphere.ptr);
#endif
        else
        k_rep_rows_build<<<kListRowPerWarp ? (N + 7) / 8 : N, 256, 0, impl.stream>>>(
            N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, impl.d_atom_types.ptr,
            cutoff_sq, t, impl.d_rep_row_off.ptr, nb.idx_i.ptr, nb.idx_j.ptr, nb.alpha.ptr, nb.repab.ptr, nb.r_cut.ptr
            LIST_SPHERES(impl.pbc_active ? nullptr : impl.d_sphere.ptr));
        checkCuda(cudaGetLastError(), "k_rep_rows_build launch");
        checkCuda(cudaStreamSynchronize(impl.stream), "k_rep_rows_build sync");
        listHashRep(impl, h_count);
        return;
    }
    cudaMemsetAsync(impl.d_rep_counter.ptr, 0, sizeof(int) * N, impl.stream);
    k_rep_pairs_build<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        N, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, impl.d_atom_types.ptr,
        cutoff_sq, t, impl.d_rep_row_off.ptr, impl.d_rep_counter.ptr,
        nb.idx_i.ptr, nb.idx_j.ptr, nb.alpha.ptr, nb.repab.ptr, nb.r_cut.ptr);
    checkCuda(cudaStreamSynchronize(impl.stream), "k_rep_pairs_build sync");
    listHashRep(impl, h_count);
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info(fmt::format("  GPU non-bonded repulsion list: {} pairs built on GPU", h_count));
}

// ============================================================================
// Phase 2: GPU dc6dcn per-pair computation (Claude Generated March 2026)
// ============================================================================

void FFWorkspaceGPU::uploadC6ReferenceTable(const std::vector<double>& c6_flat,
                                              const std::vector<int>& refn)
{
    auto& impl = *m_impl;

    // Upload C6 reference table (one-time, ~3.1 MB)
    impl.d_c6_flat.upload(c6_flat.data(), static_cast<int>(c6_flat.size()));

    // Upload refn array (118 ints) to constant memory (Phase 8: broadcast via L1)
    upload_refn_const(refn.data(), static_cast<int>(refn.size()));
    impl.refn_host = refn;   // helpers of the dispersion split need the same constant table

    // Pre-allocate gw/dgw GPU buffers
    const int gw_size = m_natoms * D4_MAX_REF;
    impl.d_gw.alloc(gw_size);
    impl.d_dgw.alloc(gw_size);

    // Pre-allocate dc6dcn output buffers (written by k_dc6dcn_per_pair kernel)
    const int nd = impl.disp.n;
    if (nd > 0 && !impl.disp_compact) {   // GA2: a compact list has no dC6/dCN columns
        impl.disp.dc6dcn_ij.alloc(nd);
        impl.disp.dc6dcn_ji.alloc(nd);
    }

    // Pre-allocate host staging buffers
    m_h_gw_flat.resize(gw_size, 0.0);
    m_h_dgw_flat.resize(gw_size, 0.0);

    impl.dc6dcn_gpu_ready = true;
}

void FFWorkspaceGPU::computeDC6DCNOnGPU(const std::vector<std::vector<double>>& gw,
                                          const std::vector<std::vector<double>>& dgw)
{
    auto& impl = *m_impl;
    if (!impl.dc6dcn_gpu_ready) return;

    const int N = m_natoms;
    const int nd = impl.disp.n;
    if (nd == 0) return;

    // Flatten nested weight arrays to [N × MAX_REF] with zero-padding
    for (int i = 0; i < N; ++i) {
        int base = i * D4_MAX_REF;
        int nref = static_cast<int>(gw[i].size());
        for (int r = 0; r < D4_MAX_REF; ++r) {
            m_h_gw_flat[base + r]  = (r < nref) ? gw[i][r] : 0.0;
            m_h_dgw_flat[base + r] = (r < nref) ? dgw[i][r] : 0.0;
        }
    }

    // Upload to GPU
    const int gw_size = N * D4_MAX_REF;
    impl.d_gw.upload(m_h_gw_flat.data(), gw_size);
    impl.d_dgw.upload(m_h_dgw_flat.data(), gw_size);
    ++impl.disp_weights_gen;
    impl.disp_weights_cn = nullptr;

    // Oct 2026: this path refreshes C6/dc6dcn of the WHOLE list on the own device; the helper copies
    // of the dispersion split would be stale, so drop them (rebuilt from the fresh C6 on next use).
    if (!impl.disp_parts.empty()) { impl.releaseDispSplit(); m_disp_helpers_launched = false; }
    // Launch dc6dcn per-pair kernel (Phase 6: dynamic block size)
    LaunchConfig cfg = getLaunchConfig(nd, m_block_size);
    // refn read from constant memory d_refn_const (Phase 8)
    if (impl.dc6_tab_enabled && !impl.dc6tab.ok()) impl.dc6tab.prepare(impl.host_atom_types, 48);
    if (impl.dc6tab.ok())   // GA2: compact list -> partner tables only (n_pairs 0), the pairs are fused into the dispersion kernel
        launch_dc6dcn_tabulated(impl.stream, N, impl.dc6tab.nt, impl.disp_compact ? 0 : nd, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
                                impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.type_z.ptr,
                                impl.d_gw.ptr, impl.d_dgw.ptr, impl.d_c6_flat.ptr, impl.dc6tab.A.ptr, impl.dc6tab.W.ptr,
                                impl.disp.dc6dcn_ij.ptr, impl.disp.dc6dcn_ji.ptr,
                                m_disp_c6_update ? impl.disp.C6.ptr : nullptr, cfg.blockSize);
    else
    k_dc6dcn_per_pair<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        nd,
        impl.disp.idx_i.ptr,
        impl.disp.idx_j.ptr,
        impl.d_atom_types.ptr,
        impl.d_gw.ptr,
        impl.d_dgw.ptr,
        impl.d_c6_flat.ptr,
        impl.disp.dc6dcn_ij.ptr,
        impl.disp.dc6dcn_ji.ptr,
        m_disp_c6_update ? impl.disp.C6.ptr : nullptr   // Sep 2026: per-step C6 refresh
    );

    // No sync needed here: k_dc6dcn_per_pair runs on impl.stream (main stream).
    // launchChargeDependentAndFinish() does cudaStreamWaitEvent(stream_pairwise, stream)
    // before launching k_dispersion, which guarantees dc6dcn is ready.
    // Phase 4a: Removed unnecessary cudaStreamSynchronize (Claude Generated March 2026)
}

// ============================================================================
// Phase 6: Upload reference CN values (one-time at init)
// Claude Generated (March 2026)
// ============================================================================

void FFWorkspaceGPU::uploadRefCN(const std::vector<std::vector<double>>& refcn)
{
    auto& impl = *m_impl;

    // Flatten nested refcn[MAX_ELEM][var_len] → flat [MAX_ELEM × D4_MAX_REF]
    const int flat_size = D4_MAX_ELEM * D4_MAX_REF;
    std::vector<double> refcn_flat(flat_size, 0.0);

    for (int elem = 0; elem < D4_MAX_ELEM && elem < static_cast<int>(refcn.size()); ++elem) {
        int base = elem * D4_MAX_REF;
        int nref = static_cast<int>(refcn[elem].size());
        for (int r = 0; r < D4_MAX_REF && r < nref; ++r) {
            refcn_flat[base + r] = refcn[elem][r];
        }
    }

    // Upload to constant memory (Phase 8: L1-broadcast instead of global memory load)
    upload_refcn_const(refcn_flat.data(), flat_size);
    m_impl->refcn_host = refcn_flat;
}

// ============================================================================
// Phase 6: Compute Gaussian weights + dc6dcn entirely on GPU
// Claude Generated (March 2026): Eliminates CPU precomputeGaussianWeights()
// + computeGaussianWeightDerivatives() + flatten + sync H2D upload.
// ============================================================================

void FFWorkspaceGPU::computeGaussianWeightsOnGPU(bool use_cn_final)
{
    auto& impl = *m_impl;
    if (!impl.dc6dcn_gpu_ready) return;

    const int N = m_natoms;
    const int nd = impl.disp.n;
    if (nd == 0) return;

    // Select CN source buffer:
    //   use_cn_final=true  → d_cn_final (written by computeCN(), current step).
    //                         Call BEFORE prepareAndLaunchChargeIndependent() so
    //                         dc6dcn is ready on the main stream before the event_upload
    //                         fence that sA (dispersion stream) waits on.
    //   use_cn_final=false → d_cn (updated by D2D copy inside prepareAndLaunchChargeIndependent).
    //                         Call AFTER prepareAndLaunchChargeIndependent() — legacy path.
    double* cn_buf = (use_cn_final && impl.d_cn_final.ptr) ? impl.d_cn_final.ptr : impl.d_cn.ptr;

    LaunchConfig cfg_gw = getLaunchConfig(N, m_block_size);
    k_gaussian_weights<<<cfg_gw.gridSize, cfg_gw.blockSize, 0, impl.stream>>>(
        N,
        cn_buf,
        impl.d_atom_types.ptr,
        impl.d_gw.ptr,
        impl.d_dgw.ptr);
    ++impl.disp_weights_gen;
    impl.disp_weights_cn = cn_buf;
    if (impl.dcomp_pending)   // started by launchDispersionHelpersEarly() with the same CN
        for (auto& pp : impl.dcomp_parts) pp->weights_gen = impl.disp_weights_gen;

    // Oct 2026: the helpers of the dispersion split need coordinates + gw/dgw only; start them here,
    // before the own dc6dcn kernel, instead of after it (they used to wait ~4 ms for it).
    const bool split = prepareDispSplit();
    if (split) {
        launchDispSplitHelpers(true);
        m_disp_helpers_launched = true;
    }

    // Oct 2026: with the dispersion split the own device handles pairs [0, disp_own_n) only.
    const int nd_own = split ? impl.disp_own_n : nd;
    LaunchConfig cfg_dc6 = getLaunchConfig(nd_own, m_block_size);
    if (impl.dc6_tab_enabled && !impl.dc6tab.ok()) impl.dc6tab.prepare(impl.host_atom_types, 48);
    if (impl.dc6tab.ok())   // GA2: compact list -> partner tables only (n_pairs 0)
        launch_dc6dcn_tabulated(impl.stream, N, impl.dc6tab.nt, impl.disp_compact ? 0 : nd_own, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
                                impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.type_z.ptr,
                                impl.d_gw.ptr, impl.d_dgw.ptr, impl.d_c6_flat.ptr, impl.dc6tab.A.ptr, impl.dc6tab.W.ptr,
                                impl.disp.dc6dcn_ij.ptr, impl.disp.dc6dcn_ji.ptr,
                                m_disp_c6_update ? impl.disp.C6.ptr : nullptr, cfg_dc6.blockSize);
    else
    k_dc6dcn_per_pair<<<cfg_dc6.gridSize, cfg_dc6.blockSize, 0, impl.stream>>>(
        nd_own,
        impl.disp.idx_i.ptr,
        impl.disp.idx_j.ptr,
        impl.d_atom_types.ptr,
        impl.d_gw.ptr,
        impl.d_dgw.ptr,
        impl.d_c6_flat.ptr,
        impl.disp.dc6dcn_ij.ptr,
        impl.disp.dc6dcn_ji.ptr,
        m_disp_c6_update ? impl.disp.C6.ptr : nullptr);  // Sep 2026: per-step C6 refresh
    // No explicit sync needed: stream ordering + event_upload fence in
    // prepareAndLaunchChargeIndependent guarantees dc6dcn is ready before k_dispersion on sA.
}

// ============================================================================
// K2/K3 (Oct 2026, Claude Generated): overlap of dc6dcn, EEQ solve and dispersion
// ============================================================================

void FFWorkspaceGPU::recordEEQInputsReady()
{
    // Everything the device EEQ reads that changes per step is written on the main stream
    // before this point: coordinates (setGeometry) and rhs_atoms (k_build_eeq_rhs, Phase 1).
    // alpha/gam/chi/cnf are synchronous uploads at topology changes.
    cudaEventRecord(m_impl->event_eeq_inputs, m_impl->stream);
}

void* FFWorkspaceGPU::eeqInputsReadyEvent() const
{
    return m_impl ? static_cast<void*>(m_impl->event_eeq_inputs) : nullptr;
}

bool FFWorkspaceGPU::launchDispersionGradientEarly()
{
    auto& impl = *m_impl;
    m_disp_grad_launched = false;
    // Single-stream debug mode keeps the per-kernel snapshot order (dispersion in Phase 2).
    if (!m_dispersion_enabled || impl.d_grad_after_bonds.ptr)
        return false;

    // Inputs of k_dispersion: coords (main, setGeometry), disp SoA idx/r4r2ij/r0_sq/zetac6/r_cut
    // (pair-list build, host-synchronous), C6 + dc6dcn_ij/ji (k_dc6dcn_per_pair on main, just
    // enqueued). d_grad/d_dEdcn/d_energies were zeroed on main in Phase 1. No EEQ charge is read.
    cudaEventRecord(impl.event_disp_ready, impl.stream);
    cudaStreamWaitEvent(impl.stream_pairwise, impl.event_disp_ready, 0);
    // One block per SM (grid-stride loop in k_dispersion): the CG kernels of the EEQ solve on the
    // high-priority solver stream then find free SM slots instead of queueing behind dispersion
    // blocks. Measured on polymer_2x (RTX 5080, 84 SMs, CUPTI step median, n=1 each): full grid
    // 18.4 ms, 1 block/SM 15.9, 0.75/SM 16.9, 1.5/SM 16.1. Fewer blocks also mean fewer
    // blockReduceAddEnergy atomics on the one E_DISP slot.
    const int nd_own = m_disp_helpers_launched ? impl.disp_own_n : impl.disp.n;
    LaunchConfig cfg = getLaunchConfig(nd_own, m_block_size);
    if (m_sm_count > 0) cfg.gridSize = std::min(cfg.gridSize, m_sm_count);
    if (impl.disp_compact)   // GA2: compact list (no split then: nd_own = n)
        launchDispersionCompact(impl, cfg.gridSize, cfg.blockSize, true, impl.stream_pairwise);
    else
    k_dispersion<<<cfg.gridSize, cfg.blockSize, 0, impl.stream_pairwise>>>(
        nd_own,
        impl.disp.idx_i.ptr,  impl.disp.idx_j.ptr,
        impl.disp.C6.ptr,     impl.disp.r4r2ij.ptr,
        impl.disp.r0_sq.ptr,  impl.disp.zetac6.ptr,
        impl.disp.r_cut.ptr,
        impl.disp.dc6dcn_ij.ptr,
        impl.disp.dc6dcn_ji.ptr,
        impl.coords.d_x.ptr,
        impl.coords.d_y.ptr,
        impl.coords.d_z.ptr,
        impl.d_dEdcn.ptr,
        impl.d_grad.ptr,
        &impl.d_energies.ptr[impl.E_DISP]);
    checkCuda(cudaGetLastError(), "k_dispersion (early) launch");
    if (m_disp_helpers_launched) {
        appendDispSplitParts(impl.stream_pairwise);
        m_disp_helpers_launched = false;
    }
    // Phase 2 makes the main stream wait on this before anything else (outside any graph capture),
    // so the dEdcn snapshot, k_coulomb_postprocess, k_cn_chainrule and the downloads follow it.
    cudaEventRecord(impl.event_disp_done, impl.stream_pairwise);
    m_disp_grad_launched = true;
    return true;
}

// ============================================================================
// Phase 3: Split calculation for CPU/GPU overlap
// Claude Generated (March 2026)
//
// prepareAndLaunchChargeIndependent() — zeros accumulators, uploads CN+geometry+
//   topology charges, launches ALL charge-independent kernels (everything except
//   k_coulomb, k_coulomb_self, k_subtract_qtmp). Non-blocking.
//
// launchChargeDependentAndFinish() — uploads EEQ charges, launches Coulomb +
//   postprocess kernels, downloads results. Blocking.
//
// The original calculate() is preserved for backward compatibility and calls
// both methods in sequence.
// ============================================================================

void FFWorkspaceGPU::prepareAndLaunchChargeIndependent(bool gradient)
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    cudaStream_t stream = impl.stream;
    // Claude Generated (Oct 2026): this launch (or graph replay; a toggle or reallocation invalidates the
    // graph) writes the per-triple HB energies of the current list when recording is on.
    m_hb_energy_valid = m_hbond_enabled && hbTripleEnergyTarget(impl, m_record_hb_energies) != nullptr;

    // =========================================================================
    // INACTIVE (2026-12-05): graph capture never runs, d_grad_snapshot is always allocated and keeps
    // need_snapshots/p2_snapshot_guard true (capture failed on RTX 5080, Blackwell); switch: none. Deletion candidate F6,
    // TODO.md section 7 (Loeschkandidaten).
    // Phase 8: CUDA Graph fast path (Claude Generated March 2026)
    // For topology-stable MD steps, the entire charge-independent kernel sequence
    // was captured on the first call and is replayed here via cudaGraphLaunch().
    // CPU-GPU overlap with EEQ is preserved: cudaGraphLaunch() is asynchronous.
    // =========================================================================
    // need_snapshots=true when both snapshot buffers are allocated (always true in practice).
    // d_grad_snapshot is always allocated to keep need_snapshots=true, disabling graph capture.
    // Phase-1 graph capture fails on RTX 5080: captured kernels are silently dropped when
    // cudaStreamEndCapture fails (stream isolation due to pending non-captured work on worker
    // streams). Keep graph capture disabled until root cause is resolved on Blackwell.
    const bool need_snapshots = impl.d_dEdcn_snapshot.ptr && impl.d_grad_snapshot.ptr;
    const bool force_single_stream = (gradient && impl.d_grad_after_bonds.ptr);
    // Claude Generated (May 2026): m_record_kernel_timings disables graph replay so
    // per-stream events get recorded each step (graph-replay events don't update times).
    if (impl.m_graph_phase1_valid && !need_snapshots && !force_single_stream
        && !m_record_kernel_timings && !m_want_virial && !impl.list_pending) {
        cudaGraphLaunch(impl.m_graph_exec_phase1, stream);
        return;  // GPU executes the graph asynchronously; CPU proceeds to EEQ
    }

    // === CAPTURE START: on the first topology-stable step, record this execution ===
    bool capturing = false;
    if (!impl.m_graph_phase1_valid && !need_snapshots && !force_single_stream
        && !m_record_kernel_timings && !m_want_virial && !impl.list_pending) {
        cudaError_t cap_err = cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal);
        capturing = (cap_err == cudaSuccess);
    }

    // =========================================================================
    // 1. Zero GPU accumulators (total + per-term)
    // =========================================================================
    cudaMemsetAsync(impl.d_energy.ptr, 0, sizeof(double),         stream);
    cudaMemsetAsync(impl.d_grad.ptr,   0, 3*N*sizeof(double),     stream);
    cudaMemsetAsync(impl.d_dEdcn.ptr,  0, N*sizeof(double),       stream);
    cudaMemsetAsync(impl.d_energies.ptr, 0,
                    FFWorkspaceGPUImpl::N_ENERGY_SLOTS * sizeof(double), stream);
    // A1 (Nov 2026): virial slots of this step (only on request; the kernels write them only then)
    const bool want_vir = m_want_virial && gradient && impl.pbc_active;
    if (want_vir)
        cudaMemsetAsync(impl.d_virial.ptr, 0, GFNFF_VIR_BUFFER * sizeof(double), stream);
    auto vir_slot = [&](int s) -> double* { return want_vir ? impl.d_virial.ptr + 9 * s : nullptr; };

    // =========================================================================
    // 2. Upload CN (NOT EEQ charges — those come later)
    //    Geometry was already uploaded by setGeometry() before this call.
    //    Topology charges (d_topo_charges) uploaded once at setParameter() — static per topology.
    // =========================================================================
    // G-P1 (Apr 2026): Use GPU-side D2D copy d_cn_final → d_cn instead of CPU round-trip.
    // d_cn_final was written by k_cn_compute on the same (main) stream, so it is ready here.
    // D2D copy is async on main stream; event_upload recorded below makes worker streams wait.
    if (impl.d_cn_final.ptr && impl.d_cn.ptr && impl.d_cn_final.n >= N) {
        cudaMemcpyAsync(impl.d_cn.ptr, impl.d_cn_final.ptr,
                        N * sizeof(double), cudaMemcpyDeviceToDevice, stream);
    } else if (static_cast<int>(m_cn.size()) == N) {
        impl.d_cn.upload(m_cn.data(), N, stream);  // fallback (before first CN compute)
    }

    // WP2: Build EEQ RHS on GPU — rhs[i] = chi_corr[i] + cnf[i]*sqrt(max(cn[i],0))
    // Runs on main stream directly after d_cn_final is available; no CPU sync needed.
    // finalizeCNForCPU() (called later) syncs main stream, so d_rhs_atoms is ready
    // before solveWithDeviceRHS() starts its D2D copy.
    if (impl.eeq_topo.valid && impl.d_cn_final.ptr) {
        // BOUNDS_LIGHT kernel — cap block at 256.
        LaunchConfig cfg = getLaunchConfigLight(N, m_block_size);
        k_build_eeq_rhs<<<cfg.gridSize, cfg.blockSize, 0, stream>>>(
            N,
            impl.d_cn_final.ptr,
            impl.eeq_topo.d_chi_corrected.ptr,
            impl.eeq_topo.d_cnf.ptr,
            impl.eeq_topo.d_rhs_atoms.ptr);
    }

    // =========================================================================
    // 3. Launch charge-independent kernels on parallel streams
    //    These kernels do NOT read d_charges (EEQ). They use only coords, CN,
    //    topology charges, and static SoA parameters.
    // =========================================================================
    // Per-kernel diagnostic mode: force all kernels onto main stream so
    // snapshots reflect exactly one kernel's contribution at a time.
    // Normal mode: 3 parallel streams for maximum GPU occupancy.
    cudaStream_t sA = force_single_stream ? stream : impl.stream_pairwise;
    cudaStream_t sB = force_single_stream ? stream : impl.stream_bonded;
    cudaStream_t sC = force_single_stream ? stream : impl.stream_threebody;

    // Ensure all uploads on main stream are visible to worker streams
    if (!force_single_stream) {
        cudaEventRecord(impl.event_upload, stream);
        cudaStreamWaitEvent(sA, impl.event_upload, 0);
        cudaStreamWaitEvent(sB, impl.event_upload, 0);
        cudaStreamWaitEvent(sC, impl.event_upload, 0);
    }

    // Claude Generated (May 2026): Stream-level timing — record start events
    if (m_record_kernel_timings) {
        cudaEventRecord(impl.timing_sA_start, sA);
        cudaEventRecord(impl.timing_sB_start, sB);
        cudaEventRecord(impl.timing_sC_start, sC);
    }

    // --- Stream A: Charge-independent pairwise terms (dispersion, repulsion) ---
    // k_dispersion: energy mode only. Gradient mode is deferred to Phase 2
    // (computeGaussianWeightsOnGPU runs after Phase 1 on d_cn; dc6dcn is only
    // ready on stream_pairwise after the Phase-2 event_upload fence).
    if (m_dispersion_enabled && !gradient) {
        // computeGaussianWeightsOnGPU() has already started the helpers (with the C6 refresh of this
        // geometry) unless the CN is frozen; then start them here without dc6dcn.
        bool split = m_disp_helpers_launched;
        if (!split && prepareDispSplit()) { launchDispSplitHelpers(false); split = true; }
        m_disp_helpers_launched = false;
        const int nd_own = split ? impl.disp_own_n : impl.disp.n;
        LaunchConfig cfg = getLaunchConfig(nd_own, m_block_size);
        if (impl.disp_compact)   // GA2
            launchDispersionCompact(impl, cfg.gridSize, cfg.blockSize, false, sA);
        else
        k_dispersion<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
            nd_own,
            impl.disp.idx_i.ptr,  impl.disp.idx_j.ptr,
            impl.disp.C6.ptr,     impl.disp.r4r2ij.ptr,
            impl.disp.r0_sq.ptr,  impl.disp.zetac6.ptr,
            impl.disp.r_cut.ptr,
            nullptr,  // dc6dcn: energy-only, no gradient contribution
            nullptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_dEdcn.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_DISP]);
        if (split) appendDispSplitParts(sA);
    }
    if (m_repulsion_enabled) {
        // Phase 8: n > 0 guard removed — n=0 produces a 1-block no-op (graph-capture safe)
        LaunchConfig cfg = getLaunchConfig(impl.bonded_rep.n, m_block_size);
        // INACTIVE (2026-12-05): use_mixed_precision is always false; the *_mixed branches here and in the
        // BATM/XB launches are dead code (K15, TODO.md section 7); switch: none
        if (impl.use_mixed_precision) {
            k_repulsion_mixed<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
                impl.bonded_rep.n,
                impl.bonded_rep.idx_i.ptr,  impl.bonded_rep.idx_j.ptr,
                impl.bonded_rep.alpha.ptr,  impl.bonded_rep.repab.ptr,
                impl.bonded_rep.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_BREP]);
        } else {
            k_repulsion<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
                impl.bonded_rep.n,
                impl.bonded_rep.idx_i.ptr,  impl.bonded_rep.idx_j.ptr,
                impl.bonded_rep.alpha.ptr,  impl.bonded_rep.repab.ptr,
                impl.bonded_rep.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_BREP]);
        }
    }
    if (m_repulsion_enabled) {
        // Phase 8: n > 0 guard removed — n=0 produces a 1-block no-op (graph-capture safe)
        // Claude Generated (Dec 2026): with the list split this device takes the leading entries only
        const int rep_n = impl.list_pending && impl.list_rep_used && impl.list_rep_gen == impl.rep_gen ? impl.list_rep_own
                                                                                                       : impl.nonbonded_rep.n;
        LaunchConfig cfg = getLaunchConfig(rep_n, m_block_size);
        if (impl.use_mixed_precision) {
            k_repulsion_mixed<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
                rep_n,
                impl.nonbonded_rep.idx_i.ptr,  impl.nonbonded_rep.idx_j.ptr,
                impl.nonbonded_rep.alpha.ptr,  impl.nonbonded_rep.repab.ptr,
                impl.nonbonded_rep.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_NBREP]);
        } else {
#ifdef USE_SYCL   // Dec 2026: forces on j in three separate arrays, then added to the gradient (same integers)
            impl.d_rep_soa.ensure(3 * N);
            k_zero_double<<<(3 * N + 255) / 256, 256, 0, sA>>>(impl.d_rep_soa.ptr, 3 * N);
            k_repulsion_soa_sycl<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
                N, impl.d_rep_soa.ptr, rep_n,
                impl.nonbonded_rep.idx_i.ptr,  impl.nonbonded_rep.idx_j.ptr,
                impl.nonbonded_rep.alpha.ptr,  impl.nonbonded_rep.repab.ptr,
                impl.nonbonded_rep.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_NBREP]);
            k_soa_force_add_sycl<<<(N + 255) / 256, 256, 0, sA>>>(N, impl.d_rep_soa.ptr, impl.d_grad.ptr);
#else
            if (cudaSoaForces()) {   // Dec 24, 2026: forces on j apart, i summed per warp (same integers)
                k_repulsion_soa_cu<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
                    rep_n, impl.nonbonded_rep.idx_i.ptr, impl.nonbonded_rep.idx_j.ptr,
                    impl.nonbonded_rep.alpha.ptr, impl.nonbonded_rep.repab.ptr, impl.nonbonded_rep.r_cut.ptr,
                    impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, impl.d_grad.ptr,
                    &impl.d_energies.ptr[impl.E_NBREP], zeroedForceSoa(impl.d_cu_rep_fj, N, sA), N);
                k_soa_force_add_cu<<<(N + 255) / 256, 256, 0, sA>>>(N, impl.d_cu_rep_fj.ptr, impl.d_grad.ptr);
            } else
            k_repulsion<<<cfg.gridSize, cfg.blockSize, 0, sA>>>(
                rep_n,
                impl.nonbonded_rep.idx_i.ptr,  impl.nonbonded_rep.idx_j.ptr,
                impl.nonbonded_rep.alpha.ptr,  impl.nonbonded_rep.repab.ptr,
                impl.nonbonded_rep.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_NBREP]);
#endif
        }
    }
    // NOTE: k_coulomb is NOT launched here — it needs EEQ charges
    // Per-kernel snapshot: after stream A repulsion (Claude Generated April 2026)
    if (gradient && impl.d_grad_after_sA.ptr) {
        k_fix_copy<<<(3*N + 255) / 256, 256, 0, sA>>>(3*N, impl.d_grad.ptr, impl.d_grad_after_sA.ptr, 1.0 / GFNFF_FIX_FORCE);
    }
    if (m_record_kernel_timings) cudaEventRecord(impl.timing_sA_end, sA);
    cudaEventRecord(impl.event_pairwise, sA);

    // --- Stream B: Bonded terms (bonds, angles, dihedrals, inversions, storsions, hb_alpha) ---
    // Phase 8: outer bonds.n > 0 guard removed — n=0 produces a 1-block no-op.
    // Inner hb_alpha guard kept: d_zz_hb.ptr may be null when hb_alpha.n == 0.
    if (gradient && impl.hb_alpha.n > 0) {
        impl.d_zz_hb.zero(N, sB);
    }
    {
        LaunchConfig cfg = getLaunchConfig(impl.bonds.n, m_block_size);
        k_bonds<<<cfg.gridSize, cfg.blockSize, 0, sB>>>(
            impl.bonds.n,
            impl.bonds.idx_i.ptr,     impl.bonds.idx_j.ptr,
            impl.bonds.r0.ptr,
            impl.bonds.r0_base_i.ptr, impl.bonds.r0_base_j.ptr,
            impl.bonds.cnfak_i.ptr,   impl.bonds.cnfak_j.ptr,
            impl.bonds.rabshift.ptr,
            impl.bonds.ff.ptr,
            impl.bonds.fc.ptr,
            impl.bonds.alpha.ptr,
            impl.bonds.nr_hb.ptr,
            impl.bonds.hb_cn_H.ptr,
            impl.bonds.hb_H_atom.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_cn.ptr,
            impl.d_grad.ptr,
            impl.d_dEdcn.ptr,
            (gradient && impl.hb_alpha.n > 0) ? impl.d_zz_hb.ptr : nullptr,
            &impl.d_energies.ptr[impl.E_BOND]);
    }
    // Per-kernel snapshot: after k_bonds (Claude Generated April 2026)
    if (gradient && impl.d_grad_after_bonds.ptr) {
        k_fix_copy<<<(3*N + 255) / 256, 256, 0, sB>>>(3*N, impl.d_grad.ptr, impl.d_grad_after_bonds.ptr, 1.0 / GFNFF_FIX_FORCE);
    }
    {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.angles.n, m_block_size);
        launch_k_angles(impl.pbc_active, cfg.gridSize, cfg.blockSize, sB,
            impl.angles.n,
            impl.angles.idx_i.ptr,  impl.angles.idx_j.ptr,  impl.angles.idx_k.ptr,
            impl.angles.ati.ptr,    impl.angles.atj.ptr,    impl.angles.atk.ptr,
            impl.angles.fc.ptr,     impl.angles.theta0.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            (double*)nullptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_ANGLE],
            vir_slot(VIR_ANGLE));
    }
    // Per-kernel snapshot: after k_angles (Claude Generated April 2026)
    if (gradient && impl.d_grad_after_angles.ptr) {
        k_fix_copy<<<(3*N + 255) / 256, 256, 0, sB>>>(3*N, impl.d_grad.ptr, impl.d_grad_after_angles.ptr, 1.0 / GFNFF_FIX_FORCE);
    }
    {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.dihedrals.n, m_block_size);
        launch_k_dihedrals(impl.pbc_active, cfg.gridSize, cfg.blockSize, sB,
            impl.dihedrals.n,
            impl.dihedrals.idx_i.ptr, impl.dihedrals.idx_j.ptr,
            impl.dihedrals.idx_k.ptr, impl.dihedrals.idx_l.ptr,
            impl.dihedrals.ati.ptr,   impl.dihedrals.atj.ptr,
            impl.dihedrals.atk.ptr,   impl.dihedrals.atl.ptr,
            impl.dihedrals.V.ptr,
            impl.dihedrals.phi0.ptr,
            impl.dihedrals.n_period.ptr,
            impl.dihedrals.is_nci.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            (double*)nullptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_DIHED],
            vir_slot(VIR_DIHED));
    }
    {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.inversions.n, m_block_size);
        launch_k_inversions(impl.pbc_active, cfg.gridSize, cfg.blockSize, sB,
            impl.inversions.n,
            impl.inversions.idx_i.ptr, impl.inversions.idx_j.ptr,
            impl.inversions.idx_k.ptr, impl.inversions.idx_l.ptr,
            impl.inversions.ati.ptr,   impl.inversions.atj.ptr,
            impl.inversions.atk.ptr,   impl.inversions.atl.ptr,
            impl.inversions.fc.ptr,    impl.inversions.omega0.ptr,
            impl.inversions.C0.ptr,    impl.inversions.C1.ptr,    impl.inversions.C2.ptr,
            impl.inversions.potential_type.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_INV],
            vir_slot(VIR_INV));
    }
    {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.storsions.n, m_block_size);
        launch_k_storsions(impl.pbc_active, cfg.gridSize, cfg.blockSize, sB,
            impl.storsions.n,
            impl.storsions.idx_i.ptr, impl.storsions.idx_j.ptr,
            impl.storsions.idx_k.ptr, impl.storsions.idx_l.ptr,
            impl.storsions.erefhalf.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_STORS],
            vir_slot(VIR_STORS));
    }
    if (gradient && impl.hb_alpha.n > 0 && impl.d_zz_hb.ptr) {
        constexpr double hb_kn = 27.5;
        // zz_hb is a fixed-point accumulator (k_bonds): convert before the chain rule reads it
        k_fix_to_double<<<(N + 255) / 256, 256, 0, sB>>>(N, impl.d_zz_hb.ptr, 1.0 / GFNFF_FIX_FORCE);
        LaunchConfig cfg = getLaunchConfig(impl.hb_alpha.n, m_block_size);
        k_hb_alpha_chainrule<<<cfg.gridSize, cfg.blockSize, 0, sB>>>(
            impl.hb_alpha.n,
            impl.hb_alpha.idx_H.ptr,
            impl.hb_alpha.idx_B.ptr,
            impl.hb_alpha.rcov_sum.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_zz_hb.ptr,
            impl.d_grad.ptr,
            hb_kn);
    }
    // Per-kernel snapshot: after all stream B kernels (Claude Generated April 2026)
    if (gradient && impl.d_grad_after_sB.ptr) {
        k_fix_copy<<<(3*N + 255) / 256, 256, 0, sB>>>(3*N, impl.d_grad.ptr, impl.d_grad_after_sB.ptr, 1.0 / GFNFF_FIX_FORCE);
    }
    if (m_record_kernel_timings) cudaEventRecord(impl.timing_sB_end, sB);
    cudaEventRecord(impl.event_bonded, sB);

    // --- Stream C: 3-body terms (batm, atm, xbonds, hbonds) ---
    // All charge-independent: batm uses topology charges (static),
    // hbonds uses q_H/q_A/q_B baked into SoA at construction time.
    {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.batm.n, m_block_size);
        if (impl.use_mixed_precision && !want_vir) {   // A1: the virial takes the FP64 kernel
            k_batm_mixed<<<cfg.gridSize, cfg.blockSize, 0, sC>>>(
                impl.batm.n,
                impl.batm.idx_i.ptr, impl.batm.idx_j.ptr, impl.batm.idx_k.ptr,
                impl.batm.zb3atm_i.ptr, impl.batm.zb3atm_j.ptr, impl.batm.zb3atm_k.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_topo_charges.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_BATM]);
        } else {
            launch_k_batm(vir_slot(VIR_BATM), cfg.gridSize, cfg.blockSize, sC,
                impl.batm.n,
                impl.batm.idx_i.ptr, impl.batm.idx_j.ptr, impl.batm.idx_k.ptr,
                impl.batm.zb3atm_i.ptr, impl.batm.zb3atm_j.ptr, impl.batm.zb3atm_k.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_topo_charges.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_BATM]);
        }
    }
    {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.atm.n, m_block_size);
        k_atm<<<cfg.gridSize, cfg.blockSize, 0, sC>>>(
            impl.atm.n,
            impl.atm.idx_i.ptr, impl.atm.idx_j.ptr, impl.atm.idx_k.ptr,
            impl.atm.ati.ptr,   impl.atm.atj.ptr,   impl.atm.atk.ptr,
            impl.atm.C6_ij.ptr, impl.atm.C6_ik.ptr, impl.atm.C6_jk.ptr,
            impl.atm.s9.ptr, impl.atm.a1.ptr, impl.atm.a2.ptr, impl.atm.alp.ptr,
            impl.atm.triple_scale.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_ATM]);
    }
    // Nov 2026 (S1): the XB term follows the hbond switch, as in the CPU workspace (`hbond false` covers HB and XB);
    // the FP32 variant has no image frame, so a cell takes the FP64 kernel.
    if (m_hbond_enabled) {
        // Phase 8: n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        LaunchConfig cfg = getLaunchConfig(impl.xbonds.n, m_block_size);
        if (impl.use_mixed_precision && !impl.pbc_active) {
            k_xbonds_mixed<<<cfg.gridSize, cfg.blockSize, 0, sC>>>(
                impl.xbonds.n,
                impl.xbonds.idx_i.ptr, impl.xbonds.idx_j.ptr, impl.xbonds.idx_k.ptr,
                impl.xbonds.elem_A.ptr, impl.xbonds.elem_B.ptr,
                impl.xbonds.q_X.ptr, impl.xbonds.q_B.ptr, impl.xbonds.acidity_X.ptr,
                impl.xbonds.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_XBOND]);
        } else {
            launch_k_xbonds(impl.pbc_active, cfg.gridSize, cfg.blockSize, sC,   // S1: image frames only with a cell
                
                impl.xbonds.n,
                impl.xbonds.idx_i.ptr, impl.xbonds.idx_j.ptr, impl.xbonds.idx_k.ptr,
                impl.xbonds.elem_A.ptr, impl.xbonds.elem_B.ptr,
                impl.xbonds.q_X.ptr, impl.xbonds.q_B.ptr, impl.xbonds.acidity_X.ptr,
                impl.xbonds.r_cut.ptr,
                impl.coords.d_x.ptr,
                impl.coords.d_y.ptr,
                impl.coords.d_z.ptr,
                impl.d_grad.ptr,
                &impl.d_energies.ptr[impl.E_XBOND],
                vir_slot(VIR_XBOND));
            if (want_vir && m_hb_cross_on)   // HB-X (Nov 2026): crossing estimator, own kernel after the term
                launch_k_xb_crossing(cfg.gridSize, cfg.blockSize, sC, impl.xbonds.n,
                    impl.xbonds.idx_i.ptr, impl.xbonds.idx_j.ptr, impl.xbonds.idx_k.ptr,
                    impl.xbonds.elem_A.ptr, impl.xbonds.elem_B.ptr,
                    impl.xbonds.q_X.ptr, impl.xbonds.q_B.ptr, impl.xbonds.acidity_X.ptr, impl.xbonds.r_cut.ptr,
                    impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                    m_hb_cross_h0, m_xb_cross_thr2, vir_slot(VIR_XB_CROSS));
        }
    }
    if (m_hbond_enabled) {
        // Phase 8: hbonds.n > 0 guard removed — n=0 → 1-block no-op, graph-capture safe
        const int hb_n = impl.list_pending && impl.list_hb_used && impl.list_hb_gen == impl.hb_gen ? impl.list_hb_own
                                                                                                   : impl.hbonds.n;
        LaunchConfig cfg = getLaunchConfig(hb_n, m_block_size);
        // HB-X (Nov 2026): the crossing kernel reads the per-triple energies, so they are recorded with it (the
        // kernel argument changes from nullptr to the array; the kernel itself is unchanged; no graphs with the virial)
        const bool want_cross = want_vir && m_hb_cross_on;
        if (want_cross)
            ensureHBTripleEnergyBuffer(impl, *this);
#ifndef USE_SYCL
        // Dec 24, 2026: forces on A and H summed in the warp (k_hbonds_sh_cu, same bits); -gfnff.dev_cuda_hb_shared 0 = former
        (cudaHbXe() ? launch_k_hbonds_xe_cu : cudaHbShared() ? launch_k_hbonds_sh_cu : launch_k_hbonds)(impl.pbc_active, cfg.gridSize, cfg.blockSize, sC,
#else
        launch_k_hbonds(impl.pbc_active, cfg.gridSize, cfg.blockSize, sC,
#endif
            hb_n,
            impl.hbonds.idx_i.ptr, impl.hbonds.idx_j.ptr, impl.hbonds.idx_k.ptr,
            impl.hbonds.elem_A.ptr, impl.hbonds.elem_B.ptr,
            impl.hbonds.q_H.ptr, impl.hbonds.q_A.ptr, impl.hbonds.q_B.ptr,
            impl.hbonds.basicity_A.ptr, impl.hbonds.basicity_B.ptr,
            impl.hbonds.acidity_A.ptr,  impl.hbonds.acidity_B.ptr,
            impl.hbonds.r_cut.ptr,
            impl.hbonds.case_type.ptr,
            impl.hbonds.nb_B_offset.ptr, impl.hbonds.nb_B_count.ptr,
            impl.hbonds.nb_B_flat.ptr,
            impl.hbonds.acceptor_parent.ptr,
            impl.hbonds.nb_C_offset.ptr, impl.hbonds.nb_C_count.ptr,
            impl.hbonds.nb_C_flat.ptr,
            impl.hbonds.repz_B.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_HBOND],
            hbTripleEnergyTarget(impl, m_record_hb_energies || want_cross),   // Oct 2026: nullptr unless recording
            vir_slot(VIR_HBOND));
        if (want_cross && impl.hbonds.n > 0)
            launch_k_hb_crossing(cfg.gridSize, cfg.blockSize, sC, impl.hbonds.n,
                impl.hbonds.idx_i.ptr, impl.hbonds.idx_j.ptr, impl.hbonds.idx_k.ptr, impl.hbonds.case_type.ptr,
                impl.hb_triple_energy.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                m_hb_cross_h0, m_hb_cross_thr1, m_hb_cross_thr2, vir_slot(VIR_HB_CROSS));
    }
    // Per-kernel snapshot: after all stream C kernels (Claude Generated April 2026)
    if (gradient && impl.d_grad_after_sC.ptr) {
        k_fix_copy<<<(3*N + 255) / 256, 256, 0, sC>>>(3*N, impl.d_grad.ptr, impl.d_grad_after_sC.ptr, 1.0 / GFNFF_FIX_FORCE);
    }
    if (m_record_kernel_timings) cudaEventRecord(impl.timing_sC_end, sC);
    cudaEventRecord(impl.event_threebody, sC);

    // === CAPTURE END: finalise graph and execute immediately ===
    if (capturing) {
        // Join all forked streams back to main before EndCapture.
        // These are GPU-side edges only; cudaGraphLaunch() below is still async from CPU.
        cudaStreamWaitEvent(stream, impl.event_pairwise,  0);
        cudaStreamWaitEvent(stream, impl.event_bonded,    0);
        cudaStreamWaitEvent(stream, impl.event_threebody, 0);

        cudaError_t end_err = cudaStreamEndCapture(stream, &impl.m_graph_phase1);
        if (end_err == cudaSuccess && impl.m_graph_phase1) {
            cudaError_t inst_err = cudaGraphInstantiate(
                &impl.m_graph_exec_phase1, impl.m_graph_phase1, NULL, NULL, 0);
            if (inst_err == cudaSuccess) {
                impl.m_graph_phase1_valid = true;
                // cudaStreamBeginCapture suppressed actual kernel execution; replay now.
                cudaGraphLaunch(impl.m_graph_exec_phase1, stream);
                return;
            }
        }
        // Capture or instantiation failed — fall back silently (normal execution already done)
        if (impl.m_graph_phase1) { cudaGraphDestroy(impl.m_graph_phase1); impl.m_graph_phase1 = nullptr; }
    }
    // Returns immediately — charge-independent kernels run asynchronously on GPU
}

// Claude Generated (June 2026): OPT-IN device-resident HB charge refresh.
// IMPORTANT — default is OFF. The GFN-FF reference (Fortran) and the curcuma CPU path
// both evaluate the H-bond term with the charges FROZEN at topology build (CPU uses the
// stored hb.q_H/q_A/q_B, forcefieldthread.cpp:2525+), NOT live per-step EEQ charges. The
// GPU's frozen HB charges therefore MATCH the reference; refreshing them to live charges
// makes MD diverge from CPU/Fortran (verified: acetic-dimer 1000 fs heat-exchange CPU
// 0.00709227 / GPU-frozen 0.00707467 / GPU-resident 0.00658143). This path is kept only
// as an opt-in experiment — enable with -gfnff.dev_gpu_resident_hbq=1.
// Called by the orchestrator AFTER launchChargeDependentAndFinish() returns (impl.stream
// idle, d_charges final) → no stream hazard with the captured graphs.
void FFWorkspaceGPU::refreshHBChargesFromDevice()
{
    static const bool resident = (curcuma::gfnff::devflag("dev_gpu_resident_hbq"));
    if (!resident || !m_hbond_enabled)
        return;
    auto& impl = *m_impl;
    if (impl.hbonds.n <= 0)
        return;
    LaunchConfig cfg = getLaunchConfig(impl.hbonds.n, m_block_size);
    k_gather_hb_charges<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        impl.hbonds.n,
        impl.hbonds.idx_i.ptr, impl.hbonds.idx_j.ptr, impl.hbonds.idx_k.ptr,
        impl.d_charges.ptr,
        impl.hbonds.q_A.ptr, impl.hbonds.q_H.ptr, impl.hbonds.q_B.ptr);
    checkCuda(cudaGetLastError(), "k_gather_hb_charges launch");
    // Ensure the q arrays are fully written before the next step's HB (Phase 1) reads them.
    cudaStreamSynchronize(impl.stream);
}

double FFWorkspaceGPU::launchChargeDependentAndFinish(bool gradient)
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    cudaStream_t stream = impl.stream;

    // Claude Generated (May 2026): Phase 2 timing start
    if (m_record_kernel_timings) cudaEventRecord(impl.timing_p2_start, stream);

    // K2 (Oct 2026): k_dispersion was enqueued on stream_pairwise after dc6dcn. Order the main
    // stream after it here, before any Phase-2 capture begins, so every Phase-2 consumer of
    // d_grad/d_dEdcn/E_DISP (snapshot, postprocess, CN chain rule, downloads) follows it.
    const bool disp_launched_early = m_disp_grad_launched && gradient;
    if (m_disp_grad_launched) {
        cudaStreamWaitEvent(stream, impl.event_disp_done, 0);
        m_disp_grad_launched = false;
    }

    // =========================================================================
    // WP4 (May 2026): Phase-2 CUDA-Graph capture / replay
    //   Two graph slots — one for gradient=true, one for energy-only — kept in step
    //   with the topology cache (invalidateGraph() destroys both alongside Phase 1).
    //   Capture guard matches Phase 1: stream_pairwise must be idle (no pending Phase 1
    //   non-captured work) before it can be joined to a capture via cudaStreamWaitEvent.
    //   d_grad_snapshot is deliberately kept allocated (see Phase 1 comment at
    //   prepareAndLaunchChargeIndependent()) so this guard always disables capture
    //   until stream isolation is solved.
    // Phase-1 graph flag: if Phase-1 ran as a graph, all its sub-streams (sA, sB, sC)
    // are fully synchronized to the main stream before Phase-2 entries execute.
    // Phase-1-internal events (event_bonded, event_threebody) are NOT externally signaled
    // after graph replay → Phase-2 must NOT wait on them in that case.
    // (Sep 28, 2026: with d_grad_snapshot always allocated, Phase-1 never runs as a graph, so
    // p1_was_graph is always false today; kept for when graph capture is re-enabled.)
    // INACTIVE (2026-12-05): graph capture never runs, d_grad_snapshot is always allocated and keeps
    // need_snapshots/p2_snapshot_guard true (capture failed on RTX 5080, Blackwell); switch: none. Deletion candidate F6,
    // TODO.md section 7 (Loeschkandidaten).
    const bool p1_was_graph = impl.m_graph_phase1_valid;

    // WP5-A fix: d_grad_snapshot is only allocated at verbosity >= 3 now.
    // p2_snapshot_guard is false in normal mode → capture guard is pure verbosity check.
    const bool p2_snapshot_guard      = impl.d_dEdcn_snapshot.ptr && impl.d_grad_snapshot.ptr;
    const bool p2_need_snapshots      = (m_verbosity >= 3) || p2_snapshot_guard;
    const bool p2_force_single_stream = (gradient && impl.d_grad_after_bonds.ptr);
    // Phase-1 graph fix: when Phase-1 ran as a graph, stream_pairwise may still have
    // pending graph work when Phase-2 tries to begin capture. CUDA rejects the
    // cudaStreamWaitEvent join with cudaErrorStreamCaptureIsolation, invalidating
    // the Phase-2 capture and causing all charge-dependent kernels to be silently
    // skipped → energy = 0. Disable Phase-2 capture whenever Phase-1 is graph-active.
    // Claude Generated (May 2026): m_record_kernel_timings disables graph for accurate per-step events.
    const bool p2_capture_disabled    = p2_need_snapshots || p2_force_single_stream || p1_was_graph
                                          || m_record_kernel_timings || m_want_virial || impl.list_pending;   // A1: no graph with the virial
    bool&            p2_valid = gradient ? impl.m_graph_phase2_grad_valid
                                         : impl.m_graph_phase2_energy_valid;
    cudaGraph_t&     p2_graph = gradient ? impl.m_graph_phase2_grad
                                         : impl.m_graph_phase2_energy;
    cudaGraphExec_t& p2_exec  = gradient ? impl.m_graph_exec_phase2_grad
                                         : impl.m_graph_exec_phase2_energy;
    bool p2_capturing = false;

    if (p2_valid && !p2_capture_disabled) {
        // Replay: cudaGraphLaunch is async; sync + extraction happen below.
        cudaGraphLaunch(p2_exec, stream);
    } else {
        if (!p2_valid && !p2_capture_disabled) {
            cudaError_t cap_err = cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal);
            p2_capturing = (cap_err == cudaSuccess);
        }

    // =========================================================================
    // 1. Upload EEQ charges
    //    WP5-A: if setEEQDeviceCharges() was called, charges are already in
    //    impl.d_charges via D2D — skip H2D upload and reset the flag.
    // =========================================================================
    if (m_device_charges_ready) {
        m_device_charges_ready = false;  // consumed; next step will upload normally
    } else if (m_eeq_charges.size() == N) {
        impl.d_charges.upload(m_eeq_charges.data(), N, stream);
    }

    // =========================================================================
    // 2. Launch deferred kernels on stream A
    //    Wait for charge-independent pairwise kernels to finish first,
    //    since these kernels write to the same d_grad/d_energies buffers.
    // =========================================================================
    // Record event on main stream (after charge upload) so pairwise stream can wait.
    // WP4: dedicated phase-2 event (event_p2_upload) to keep capture isolated from
    // phase-1's event_upload, which is recorded inside the phase-1 graph.
    cudaEventRecord(impl.event_p2_upload, stream);
    cudaStreamWaitEvent(impl.stream_pairwise, impl.event_p2_upload, 0);

    // k_dispersion (gradient mode): deferred from Phase 1.
    // computeGaussianWeightsOnGPU() was called after Phase 1 (using d_cn, current step)
    // and runs on the main stream. The event_upload fence above ensures stream_pairwise
    // sees the completed dc6dcn values before k_dispersion launches.
    // K2 (Oct 2026): skipped when launchDispersionGradientEarly() already enqueued it.
    if (m_dispersion_enabled && gradient && !disp_launched_early) {
        const int nd_own = m_disp_helpers_launched ? impl.disp_own_n : impl.disp.n;
        LaunchConfig cfg = getLaunchConfig(nd_own, m_block_size);
        if (impl.disp_compact)   // GA2
            launchDispersionCompact(impl, cfg.gridSize, cfg.blockSize, true, impl.stream_pairwise);
        else
        k_dispersion<<<cfg.gridSize, cfg.blockSize, 0, impl.stream_pairwise>>>(
            nd_own,
            impl.disp.idx_i.ptr,  impl.disp.idx_j.ptr,
            impl.disp.C6.ptr,     impl.disp.r4r2ij.ptr,
            impl.disp.r0_sq.ptr,  impl.disp.zetac6.ptr,
            impl.disp.r_cut.ptr,
            impl.disp.dc6dcn_ij.ptr,
            impl.disp.dc6dcn_ji.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_dEdcn.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_DISP]);
        checkCuda(cudaGetLastError(), "k_dispersion launch");
        if (m_disp_helpers_launched) {
            appendDispSplitParts(impl.stream_pairwise);
            m_disp_helpers_launched = false;
        }
    }

    // k_coulomb (needs EEQ charges)
    // S2 (Nov 2026): the periodic hybrid skips the device pair sum (m_coulomb_pair_on_device false): the host adds the
    // Ewald pair energy and gradient at these charges; self term and TERM 1b below stay on the device.
    if (m_coulomb_enabled && m_coulomb_pair_on_device && impl.coulomb_implicit) {
        // Claude Generated (Sep 2026): each pair once (k_coulomb_tiles); the row-wise kernel
        // evaluated every pair twice. -gfnff.dev_coulomb_rowwise=1 selects the old kernel.
        static const bool rowwise = [] {
            const char* e = curcuma::gfnff::devopt("dev_coulomb_rowwise");
            return e && *e && std::string(e) != "0";
        }();
        if (rowwise) {
            LaunchConfig cfg = getLaunchConfig(m_natoms, m_block_size);
            k_coulomb_implicit<<<cfg.gridSize, cfg.blockSize, 0, impl.stream_pairwise>>>(
                m_natoms, impl.d_coul_alp.ptr, impl.coulomb_rcut,
                impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_charges.ptr, impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_COUL]);
            checkCuda(cudaGetLastError(), "k_coulomb_implicit launch");
        } else {
            ensureCoulombTiles();
            if (prepareCoulombSplit()) {
                launchCoulombSplit();
            }
#ifndef USE_SYCL
            else if (cudaCoulombXe()) {   // opt-in, Dec 24, 2026: far pairs in FP32 pairs (changes the rounding)
                k_coulomb_tiles_xe_cu<<<impl.coul_ntiles, GFNFF_COUL_TILE, 0, impl.stream_pairwise>>>(
                    m_natoms, impl.d_coul_tiles.ptr, impl.d_coul_alp.ptr, impl.coulomb_rcut,
                    impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                    impl.d_charges.ptr, impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_COUL]);
            }
#endif
            else {
                k_coulomb_tiles<<<impl.coul_ntiles, GFNFF_COUL_TILE, 0, impl.stream_pairwise>>>(
                    m_natoms, impl.d_coul_tiles.ptr, impl.d_coul_alp.ptr, impl.coulomb_rcut,
                    impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                    impl.d_charges.ptr, impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_COUL]);
            }
            checkCuda(cudaGetLastError(), "k_coulomb_tiles launch");
        }
    } else if (m_coulomb_enabled && m_coulomb_pair_on_device && impl.coulomb.n > 0) {
        LaunchConfig cfg = getLaunchConfig(impl.coulomb.n, m_block_size);
        k_coulomb<<<cfg.gridSize, cfg.blockSize, 0, impl.stream_pairwise>>>(
            impl.coulomb.n,
            impl.coulomb.idx_i.ptr,  impl.coulomb.idx_j.ptr,
            impl.coulomb.gamma_ij.ptr,
            impl.coulomb.r_cut.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_charges.ptr,
            impl.d_grad.ptr,
            &impl.d_energies.ptr[impl.E_COUL]);
        checkCuda(cudaGetLastError(), "k_coulomb launch");
    }
    addDispCompactParts(impl, impl.stream_pairwise);
    addListSplitParts(impl, impl.stream_pairwise);
    // Re-record pairwise event to include k_coulomb completion.
    // WP4: event_p2_pairwise — phase-2-dedicated, never aliased with phase-1 graph.
    cudaEventRecord(impl.event_p2_pairwise, impl.stream_pairwise);

    // =========================================================================
    // 3. Postprocess on main stream
    // Phase 4b+Fusion: Fused Coulomb postprocess (Claude Generated March 2026)
    //   k_coulomb_postprocess — fused self-energy + qtmp subtraction in single O(N) pass
    //     Needs d_dEdcn (from pairwise + bonded) for qtmp, NOT threebody
    //   k_cn_chainrule   — needs d_dEdcn complete from ALL streams → wait for all 3
    // =========================================================================

    const bool need_snapshots = (m_verbosity >= 3);
    // d_dEdcn / d_grad are fixed-point accumulators (order-independent, docs/GPU_REPRODUCIBILITY.md): dEdcn is
    // converted to doubles once every producer is done (before its first double consumer), d_grad after the
    // CN chain rule (the last accumulation), before the download.
    bool dEdcn_converted = false;
    auto convert_dEdcn = [&] {
        if (dEdcn_converted) return;
        k_fix_to_double<<<(N + 255) / 256, 256, 0, stream>>>(N, impl.d_dEdcn.ptr, 1.0 / GFNFF_FIX_FORCE);
        dEdcn_converted = true;
    };
    // Claude Generated (Nov 2026, S1): homogeneous D4 tail (periodic cell): energy slot E_DISP_TAIL and its dE/dCN
    // (fixed point into d_dEdcn, before the conversion). Reads the Gaussian weights of this step (d_gw / d_dgw,
    // computeGaussianWeightsOnGPU on this stream), so it runs here on the main stream. With frozen CN the weights
    // are those of the last CN update, like the pair term.
    const bool tail_ran = impl.tail_active && m_dispersion_enabled && impl.dc6dcn_gpu_ready && impl.d_gw.ptr && impl.d_dgw.ptr;
    if (tail_ran) {
        LaunchConfig cfg_w = getLaunchConfigLight(impl.tail_K * D4_MAX_REF, m_block_size);
        k_d4_tail_W<<<cfg_w.gridSize, cfg_w.blockSize, 0, stream>>>(
            N, impl.tail_K, impl.d_tail_slot_of_atom.ptr, impl.d_tail_nref.ptr, impl.d_tail_zeta.ptr,
            impl.d_gw.ptr, impl.d_tail_W.ptr);
        LaunchConfig cfg_a = getLaunchConfigLight(N, m_block_size);
        k_d4_tail_atoms<<<cfg_a.gridSize, cfg_a.blockSize, 0, stream>>>(
            N, impl.tail_K, impl.d_tail_slot_of_atom.ptr, impl.d_tail_slot_elem.ptr, impl.d_tail_nref.ptr,
            impl.d_tail_sqz.ptr, impl.d_tail_zeta.ptr, impl.d_gw.ptr, impl.d_dgw.ptr, impl.d_c6_flat.ptr,
            impl.d_tail_W.ptr, impl.tail_pref6, impl.tail_pref8, gradient ? 1 : 0,
            impl.d_dEdcn.ptr, &impl.d_energies.ptr[impl.E_DISP_TAIL]);
        checkCuda(cudaGetLastError(), "k_d4_tail launch");
    }
    if (m_coulomb_enabled && impl.coul_self_on_gpu) {
        // Wait for pairwise+bonded streams (dEdcn dependency for qtmp subtraction).
        // event_p2_pairwise: Phase-2-dedicated — always wait (records k_coulomb completion).
        // event_bonded: Phase-1-internal — skip if Phase-1 ran as graph (already sequenced).
        cudaStreamWaitEvent(stream, impl.event_p2_pairwise, 0);
        if (!p1_was_graph)
            cudaStreamWaitEvent(stream, impl.event_bonded, 0);

        convert_dEdcn();
        // d_dEdcn_snapshot must always be populated — dEdcnTotal() is public API
        // used by external code (tests, chain-rule validation) regardless of verbosity.
        if (m_coulomb_enabled && impl.coul_self_on_gpu && impl.d_dEdcn_snapshot.ptr) {
            cudaMemcpyAsync(impl.d_dEdcn_snapshot.ptr, impl.d_dEdcn.ptr,
                            N * sizeof(double), cudaMemcpyDeviceToDevice, stream);
        }

        if (need_snapshots) {
            // Grad snapshot is only for diagnostics at verbosity >= 3
            k_fix_copy<<<(3*N + 255) / 256, 256, 0, stream>>>(3*N, impl.d_grad.ptr, impl.d_grad_snapshot.ptr, 1.0 / GFNFF_FIX_FORCE);
        }

        // WP5-B: do_subtract only needs the GPU CNF buffer + EEQ charges — no CPU vector.
        bool do_subtract = gradient && impl.coul_self_on_gpu && m_eeq_charges.size() == N;
        LaunchConfig cfg = getLaunchConfig(N, m_block_size);
        k_coulomb_postprocess<<<cfg.gridSize, cfg.blockSize, 0, stream>>>(
            N,
            impl.d_charges.ptr,
            impl.d_coul_chi_base.ptr,
            impl.eeq_topo.d_cnf.ptr,
            impl.d_cn.ptr,
            impl.d_coul_gam.ptr,
            impl.d_coul_alp.ptr,
            impl.d_dEdcn.ptr,
            &impl.d_energies.ptr[impl.E_COUL_SELF],
            do_subtract,
            m_cn_zero_guard);
        checkCuda(cudaGetLastError(), "k_coulomb_postprocess launch");
    }

    // k_cn_chainrule: reads d_dEdcn (must be final) and d_grad (accumulated by ALL
    // kernels), so wait for all 3 stream events.
    // Static-Mode (WP-S1): skip when frozen_cn — Term 1b is zero by definition (dcn=0).
    if (gradient && m_cn_pairs_on_gpu && impl.n_cn_pairs > 0 && impl.d_dlogdcn.ptr
        && !m_frozen_cn) {
        // event_p2_pairwise: Phase-2-dedicated — always wait.
        // event_bonded/threebody: Phase-1-internal — skip if Phase-1 ran as graph.
        cudaStreamWaitEvent(stream, impl.event_p2_pairwise, 0);
        if (!p1_was_graph) {
            cudaStreamWaitEvent(stream, impl.event_bonded, 0);
            cudaStreamWaitEvent(stream, impl.event_threebody, 0);
        }

        convert_dEdcn();
        if (need_snapshots) {
            k_fix_copy<<<(3*N + 255) / 256, 256, 0, stream>>>(3*N, impl.d_grad.ptr, impl.d_grad_snapshot.ptr, 1.0 / GFNFF_FIX_FORCE);
        }

        LaunchConfig cfg_cn = getLaunchConfig(impl.n_cn_pairs, m_block_size);
        k_cn_chainrule<<<cfg_cn.gridSize, cfg_cn.blockSize, 0, stream>>>(
            impl.n_cn_pairs,
            impl.d_cn_idx_i.ptr,
            impl.d_cn_idx_j.ptr,
            impl.d_cn_rcov_sum.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_dEdcn.ptr,
            impl.d_dlogdcn.ptr,
            impl.d_grad.ptr,
            m_kn,
            m_cn_r2_max);
        checkCuda(cudaGetLastError(), "k_cn_chainrule launch");
    }

    // =========================================================================
    // 4. Async download of final results (Phase 6: Async DMA)
    // Claude Generated (March 2026): All D2H transfers enqueued on main stream,
    // single cudaStreamSynchronize at end. Pinned buffers enable true async DMA.
    // =========================================================================
    // Final fence before D2H: wait for all Phase-2 stream work.
    // event_p2_pairwise: Phase-2-dedicated (dispersion + Coulomb on stream_pairwise).
    // event_bonded/threebody: Phase-1-internal — skip if Phase-1 ran as graph.
    cudaStreamWaitEvent(stream, impl.event_p2_pairwise, 0);
    if (!p1_was_graph) {
        cudaStreamWaitEvent(stream, impl.event_bonded, 0);
        cudaStreamWaitEvent(stream, impl.event_threebody, 0);
    }

    convert_dEdcn();   // no-op unless neither the Coulomb postprocess nor the chain rule ran

    // A1 (Nov 2026, GPU_PERIODIC_GAPS): virial of the pair terms and of the two chain rules, by separate kernels on
    // the main stream after every producer of d_dEdcn / d_zz_hb / hb_cn_H is done (fences above); the multi-atom
    // terms wrote their slots in Phase 1 (VIR instantiations). The gradient kernels are not touched.
    m_virial_ready = false;
    if (gradient && m_want_virial && impl.pbc_active) {
        double* V = impl.d_virial.ptr;
        {
            LaunchConfig c = getLaunchConfig(impl.bonds.n, m_block_size);
            k_bonds_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.bonds.n, impl.bonds.idx_i.ptr, impl.bonds.idx_j.ptr,
                impl.bonds.r0.ptr, impl.bonds.r0_base_i.ptr, impl.bonds.r0_base_j.ptr, impl.bonds.cnfak_i.ptr,
                impl.bonds.cnfak_j.ptr, impl.bonds.rabshift.ptr, impl.bonds.ff.ptr, impl.bonds.fc.ptr, impl.bonds.alpha.ptr,
                impl.bonds.nr_hb.ptr, impl.bonds.hb_cn_H.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_cn.ptr, V + 9 * VIR_BOND);
        }
        if (impl.hb_alpha.n > 0 && impl.d_zz_hb.ptr) {   // zz_hb converted to doubles on stream B (k_hb_alpha_chainrule)
            LaunchConfig c = getLaunchConfig(impl.hb_alpha.n, m_block_size);
            k_hb_alpha_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.hb_alpha.n, impl.hb_alpha.idx_H.ptr,
                impl.hb_alpha.idx_B.ptr, impl.hb_alpha.rcov_sum.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr,
                impl.coords.d_z.ptr, impl.d_zz_hb.ptr, 27.5, V + 9 * VIR_BOND);
        }
        if (m_dispersion_enabled && impl.disp.n > 0) {
            LaunchConfig c = getLaunchConfig(impl.disp.n, m_block_size);
            if (impl.disp_compact)   // Dec 2026: no columns, the values come from the tables
                k_dispersion_compact_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.disp.n, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
                    impl.d_atom_types.ptr, impl.dc6tab.atype_idx.ptr, impl.dc6tab.nt, impl.d_gw.ptr, impl.dc6tab.A.ptr,
                    impl.d_disp_r4r2_tab.ptr, impl.d_disp_r0sq_tab.ptr, impl.d_disp_zeta_atom.ptr, impl.disp_compact_rcut,
                    impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, V + 9 * VIR_DISP);
            else
            k_dispersion_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.disp.n, impl.disp.idx_i.ptr, impl.disp.idx_j.ptr,
                impl.disp.C6.ptr, impl.disp.r4r2ij.ptr, impl.disp.r0_sq.ptr, impl.disp.zetac6.ptr, impl.disp.r_cut.ptr,
                impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, V + 9 * VIR_DISP);
        }
        if (m_repulsion_enabled) {
            if (impl.bonded_rep.n > 0) {
                LaunchConfig c = getLaunchConfig(impl.bonded_rep.n, m_block_size);
                k_repulsion_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.bonded_rep.n, impl.bonded_rep.idx_i.ptr,
                    impl.bonded_rep.idx_j.ptr, impl.bonded_rep.alpha.ptr, impl.bonded_rep.repab.ptr, impl.bonded_rep.r_cut.ptr,
                    impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, V + 9 * VIR_REP);
            }
            if (impl.nonbonded_rep.n > 0) {
                LaunchConfig c = getLaunchConfig(impl.nonbonded_rep.n, m_block_size);
                k_repulsion_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.nonbonded_rep.n, impl.nonbonded_rep.idx_i.ptr,
                    impl.nonbonded_rep.idx_j.ptr, impl.nonbonded_rep.alpha.ptr, impl.nonbonded_rep.repab.ptr,
                    impl.nonbonded_rep.r_cut.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr, V + 9 * VIR_REP);
            }
        }
        if (m_cn_pairs_on_gpu && impl.n_cn_pairs > 0 && impl.d_dlogdcn.ptr && !m_frozen_cn) {
            LaunchConfig c = getLaunchConfig(impl.n_cn_pairs, m_block_size);
            k_cn_chainrule_virial<<<c.gridSize, c.blockSize, 0, stream>>>(impl.n_cn_pairs, impl.d_cn_idx_i.ptr,
                impl.d_cn_idx_j.ptr, impl.d_cn_rcov_sum.ptr, impl.coords.d_x.ptr, impl.coords.d_y.ptr, impl.coords.d_z.ptr,
                impl.d_dEdcn.ptr, impl.d_dlogdcn.ptr, m_kn, m_cn_r2_max, V + 9 * VIR_CN);
        }
        if (tail_ran) {   // C8 part of the tail alone (pref6 = 0, no dE/dCN) for the pressure correction E6/E8
            LaunchConfig cfg_a = getLaunchConfigLight(N, m_block_size);
            k_d4_tail_atoms<<<cfg_a.gridSize, cfg_a.blockSize, 0, stream>>>(
                N, impl.tail_K, impl.d_tail_slot_of_atom.ptr, impl.d_tail_slot_elem.ptr, impl.d_tail_nref.ptr,
                impl.d_tail_sqz.ptr, impl.d_tail_zeta.ptr, impl.d_gw.ptr, impl.d_dgw.ptr, impl.d_c6_flat.ptr,
                impl.d_tail_W.ptr, 0.0, impl.tail_pref8, 0, impl.d_dEdcn.ptr, V + GFNFF_VIR_TAIL_E8);
        }
        k_fix_to_double<<<1, 128, 0, stream>>>(GFNFF_VIR_BUFFER, V, 1.0 / GFNFF_FIX_ENERGY);
        checkCuda(cudaGetLastError(), "virial kernels launch");
        m_virial_ready = true;
    }

    if (gradient)      // last accumulation is done: fixed-point -> double before the download
        k_fix_to_double<<<(3*N + 255) / 256, 256, 0, stream>>>(3*N, impl.d_grad.ptr, 1.0 / GFNFF_FIX_FORCE);
    // energy slots are fixed-point accumulators too (blockReduceAddEnergy, k_coulomb_postprocess, k_add_*_parts)
    static_assert(FFWorkspaceGPUImpl::E_DISP == 0, "slot 0 is the dispersion slot (own fixed-point scale)");
    k_fix_to_double<<<1, 1, 0, stream>>>(1, impl.d_energies.ptr, 1.0 / GFNFF_FIX_ENERGY_DISP);
    k_fix_to_double<<<1, FFWorkspaceGPUImpl::N_ENERGY_SLOTS, 0, stream>>>(
        FFWorkspaceGPUImpl::N_ENERGY_SLOTS - 1, impl.d_energies.ptr + 1, 1.0 / GFNFF_FIX_ENERGY);
    checkCuda(cudaGetLastError(), "postprocess final check");
    if (impl.h_fix_bad)   // range / finiteness flag of the accumulation, read after the final sync (parity item 12)
        gfnffFixBadReadAsync(impl.h_fix_bad, stream);

    // Async energy download (pinned m_h_energies buffer)
    checkCuda(cudaMemcpyAsync(m_h_energies, impl.d_energies.ptr,
                              FFWorkspaceGPUImpl::N_ENERGY_SLOTS * sizeof(double),
                              cudaMemcpyDeviceToHost, stream),
              "async energy download");

    // Async gradient + diagnostic snapshot downloads
    if (gradient) {
        checkCuda(cudaMemcpyAsync(m_h_grad, impl.d_grad.ptr,
                                  3 * N * sizeof(double),
                                  cudaMemcpyDeviceToHost, stream),
                  "async gradient download");

        // Always download dEdcn snapshot — dEdcnTotal() is public API
        checkCuda(cudaMemcpyAsync(m_h_dEdcn_snap, impl.d_dEdcn_snapshot.ptr,
                                  N * sizeof(double),
                                  cudaMemcpyDeviceToHost, stream),
                  "async dEdcn snapshot download");

        if (need_snapshots) {
            checkCuda(cudaMemcpyAsync(m_h_grad_snap, impl.d_grad_snapshot.ptr,
                                      3 * N * sizeof(double),
                                      cudaMemcpyDeviceToHost, stream),
                      "async grad snapshot download");
        }
        // Per-kernel snapshot downloads (Claude Generated April 2026)
        if (impl.d_grad_after_sA.ptr) {
            checkCuda(cudaMemcpyAsync(m_h_grad_after_sA, impl.d_grad_after_sA.ptr,
                                      3 * N * sizeof(double),
                                      cudaMemcpyDeviceToHost, stream),
                      "async grad after_sA download");
        }
        if (impl.d_grad_after_bonds.ptr) {
            checkCuda(cudaMemcpyAsync(m_h_grad_after_bonds, impl.d_grad_after_bonds.ptr,
                                      3 * N * sizeof(double),
                                      cudaMemcpyDeviceToHost, stream),
                      "async grad after_bonds download");
        }
        if (impl.d_grad_after_angles.ptr) {
            checkCuda(cudaMemcpyAsync(m_h_grad_after_angles, impl.d_grad_after_angles.ptr,
                                      3 * N * sizeof(double),
                                      cudaMemcpyDeviceToHost, stream),
                      "async grad after_angles download");
        }
        if (impl.d_grad_after_sB.ptr) {
            checkCuda(cudaMemcpyAsync(m_h_grad_after_sB, impl.d_grad_after_sB.ptr,
                                      3 * N * sizeof(double),
                                      cudaMemcpyDeviceToHost, stream),
                      "async grad after_sB download");
        }
        if (impl.d_grad_after_sC.ptr) {
            checkCuda(cudaMemcpyAsync(m_h_grad_after_sC, impl.d_grad_after_sC.ptr,
                                      3 * N * sizeof(double),
                                      cudaMemcpyDeviceToHost, stream),
                      "async grad after_sC download");
        }
    }

        // === WP4: Phase-2 capture end + immediate replay ===
        // BeginCapture suppressed real kernel execution; the captured graph must be
        // launched once now to actually run this step's work (matches Phase 1 pattern).
        if (p2_capturing) {
            cudaError_t end_err = cudaStreamEndCapture(stream, &p2_graph);
            if (end_err == cudaSuccess && p2_graph) {
                cudaError_t inst_err = cudaGraphInstantiate(
                    &p2_exec, p2_graph, NULL, NULL, 0);
                if (inst_err == cudaSuccess) {
                    p2_valid = true;
                    cudaGraphLaunch(p2_exec, stream);
                } else {
                    cudaGraphDestroy(p2_graph);
                    p2_graph = nullptr;
                }
            } else if (p2_graph) {
                cudaGraphDestroy(p2_graph);
                p2_graph = nullptr;
            }
        }
    } // end else (WP4 replay-or-capture)

    // Claude Generated (May 2026): Phase 2 timing end (before sync, so it captures kernel time only)
    if (m_record_kernel_timings) cudaEventRecord(impl.timing_p2_end, stream);

    // Single synchronization point — all async transfers complete here
    checkCuda(cudaStreamSynchronize(stream), "final stream sync");

    // Claude Generated (May 2026): Compute per-stream elapsed times after sync.
    // Stream-level totals are mapped to per-component timings (all kernels in a
    // stream share its total). True per-kernel timing would require per-kernel
    // event pairs; stream-level grouping is the pragmatic compromise.
    if (m_record_kernel_timings) {
        m_kernel_timings.reset();
        float ms_sA = 0, ms_sB = 0, ms_sC = 0, ms_p2 = 0;
        cudaError_t e1 = cudaEventElapsedTime(&ms_sA, impl.timing_sA_start, impl.timing_sA_end);
        cudaError_t e2 = cudaEventElapsedTime(&ms_sB, impl.timing_sB_start, impl.timing_sB_end);
        cudaError_t e3 = cudaEventElapsedTime(&ms_sC, impl.timing_sC_start, impl.timing_sC_end);
        cudaError_t e4 = cudaEventElapsedTime(&ms_p2, impl.timing_p2_start, impl.timing_p2_end);
        // Map stream times to per-component slots so the unified report's GPU column shows non-empty values.
        // Components within the same stream share the stream's wall-clock — this is intentional
        // (per-kernel timing not available without per-kernel event pairs).
        if (e1 == cudaSuccess) {
            m_kernel_timings.dispersion    = ms_sA;
            m_kernel_timings.bonded_rep    = ms_sA;
            m_kernel_timings.nonbonded_rep = ms_sA;
        }
        if (e2 == cudaSuccess) {
            m_kernel_timings.bonds      = ms_sB;
            m_kernel_timings.angles     = ms_sB;
            m_kernel_timings.dihedrals  = ms_sB;
            m_kernel_timings.inversions = ms_sB;
            m_kernel_timings.stors      = ms_sB;
        }
        if (e3 == cudaSuccess) {
            m_kernel_timings.atm   = ms_sC;
            m_kernel_timings.batm  = ms_sC;
            m_kernel_timings.hbond = ms_sC;
            m_kernel_timings.xbond = ms_sC;
        }
        if (e4 == cudaSuccess) {
            m_kernel_timings.coulomb = ms_p2;
        }
    }

    // WP5-C (May 2026): Update skip-pending flag from async D2H copy.
    // h_dc6dcn_skip was written by k_check_dc6dcn_skip_final → cudaMemcpyAsync on the
    // same stream; now that the stream is synchronized, the host buffer is valid.
    m_dc6dcn_skip_pending = (impl.h_dc6dcn_skip != nullptr && *impl.h_dc6dcn_skip != 0);

    // A non-finite or out-of-range contribution cannot be represented in the fixed-point accumulators; the FP64 path
    // would return NaN or a huge value there, so the step returns NaN (energy and gradient) instead of a wrapped
    // number. The flag is sticky on the device and reset here. (Only this workspace's device; the kernels of the
    // multi-GPU helper devices keep their own flag, which is not read.)
    bool fix_bad = false;
    if (impl.h_fix_bad && std::any_of(impl.h_fix_bad, impl.h_fix_bad + FFWorkspaceGPUImpl::FIX_SLOTS, [](int v) { return v != 0; })) {
        fix_bad = true;
        std::fill_n(impl.h_fix_bad, FFWorkspaceGPUImpl::FIX_SLOTS, 0);
        for (int d : impl.coul_split_devs) {
            cudaSetDevice(d);
            gfnffFixBadReset();
        }
        if (!impl.coul_split_devs.empty()) cudaSetDevice(impl.own_device);
        gfnffFixBadReset();
        if (impl.fix_bad_steps++ == 0)
            CurcumaLogger::warn("CUDA GFN-FF: a force, energy or CN contribution was not finite or outside the "
                                "fixed-point range; the step returns NaN");
    }

    // Extract per-term energies from pinned buffer
    const double e_disp      = m_h_energies[impl.E_DISP];
    const double e_brep      = m_h_energies[impl.E_BREP];
    const double e_nbrep     = m_h_energies[impl.E_NBREP];
    const double e_coul1     = m_h_energies[impl.E_COUL];
    const double e_bond      = m_h_energies[impl.E_BOND];
    const double e_angle     = m_h_energies[impl.E_ANGLE];
    const double e_dihedral  = m_h_energies[impl.E_DIHED];
    const double e_inversion = m_h_energies[impl.E_INV];
    const double e_stors     = m_h_energies[impl.E_STORS];
    const double e_batm      = m_h_energies[impl.E_BATM];
    const double e_atm       = m_h_energies[impl.E_ATM];
    const double e_xbond     = m_h_energies[impl.E_XBOND];
    const double e_hbond     = m_h_energies[impl.E_HBOND];
    const double e_coul_self = m_h_energies[impl.E_COUL_SELF];
    const double e_disp_tail = m_h_energies[impl.E_DISP_TAIL];   // S1: 0 without a cell

    // Copy gradient from pinned buffer to Eigen matrix
    if (gradient) {
        for (int i = 0; i < N; ++i) {
            m_result_gradient(i, 0) = m_h_grad[3*i+0];
            m_result_gradient(i, 1) = m_h_grad[3*i+1];
            m_result_gradient(i, 2) = m_h_grad[3*i+2];
        }

        // GPU POST-CN GRADIENT (verbosity >= 3)
        if (m_verbosity >= 3) {
            CurcumaLogger::info(fmt::format("=== GPU POST-CN GRADIENT (natoms={}) ===", N));
            for (int i = 0; i < N; ++i) {
                fmt::print("  atom {:3d}: {:+.15e} {:+.15e} {:+.15e}\n",
                           i, m_result_gradient(i,0), m_result_gradient(i,1), m_result_gradient(i,2));
            }
        }

        // Per-kernel gradient decomposition (Claude Generated April 2026)
        // With single-stream mode, snapshots are clean: sA → bonds → angles → rest_sB → sC
        if (m_h_grad_after_sA && m_h_grad_after_bonds && m_h_grad_after_angles
            && m_h_grad_after_sB && m_h_grad_after_sC) {
            if (m_verbosity >= 3) {
                CurcumaLogger::info("=== GPU PER-KERNEL GRADIENT DECOMPOSITION (single-stream) ===");
                fmt::print("  Atom   |rep(sA)|    |bonds|       |angles|      |sB_rest|    |3body(sC)|  |coul_ph2|   |CN_chain|\n");
            }
            for (int i = 0; i < N; ++i) {
                auto norm3 = [](const double* buf, int idx) {
                    double x = buf[3*idx+0], y = buf[3*idx+1], z = buf[3*idx+2];
                    return std::sqrt(x*x + y*y + z*z);
                };
                auto delta_norm = [](const double* a, const double* b, int idx) {
                    double dx = a[3*idx+0]-b[3*idx+0], dy = a[3*idx+1]-b[3*idx+1], dz = a[3*idx+2]-b[3*idx+2];
                    return std::sqrt(dx*dx + dy*dy + dz*dz);
                };

                double rep     = norm3(m_h_grad_after_sA, i);
                double bonds   = delta_norm(m_h_grad_after_bonds, m_h_grad_after_sA, i);
                double angles  = delta_norm(m_h_grad_after_angles, m_h_grad_after_bonds, i);
                double rest_sB = delta_norm(m_h_grad_after_sB, m_h_grad_after_angles, i);
                double threebody = delta_norm(m_h_grad_after_sC, m_h_grad_after_sB, i);
                // Coulomb phase 2 = pre_CN - after_sC (disp_grad + coulomb + coulomb_postprocess)
                double coul_ph2 = delta_norm(m_h_grad_snap, m_h_grad_after_sC, i);
                // CN chain-rule = post_CN - pre_CN
                double cn_chain = delta_norm(m_h_grad, m_h_grad_snap, i);

                if (m_verbosity >= 3) {
                    fmt::print("  {:2d}  {:11.4e} {:11.4e} {:11.4e} {:11.4e} {:11.4e} {:11.4e} {:11.4e}\n",
                               i, rep, bonds, angles, rest_sB, threebody, coul_ph2, cn_chain);
                }
            }
            // Print full gradient vectors for each decomposed component (verbosity >= 3)
            if (m_verbosity >= 3) {
                const char* labels[] = {"REPULSION(sA)", "BONDS", "ANGLES", "sB_REST(dihed+inv+stors+hb_alpha)", "3BODY(sC:batm+atm+xb+hb)", "COULOMB_PH2(disp_gr+coul+postproc)", "CN_CHAINRULE"};
                const double* bases[] = {nullptr, m_h_grad_after_sA, m_h_grad_after_bonds, m_h_grad_after_angles, m_h_grad_after_sB, m_h_grad_after_sC, m_h_grad_snap};
                const double* snaps[] = {m_h_grad_after_sA, m_h_grad_after_bonds, m_h_grad_after_angles, m_h_grad_after_sB, m_h_grad_after_sC, m_h_grad_snap, m_h_grad};
                for (int c = 0; c < 7; ++c) {
                    CurcumaLogger::info(fmt::format("=== GPU {} GRADIENT ===", labels[c]));
                    for (int i = 0; i < N; ++i) {
                        double gx = snaps[c][3*i+0] - (bases[c] ? bases[c][3*i+0] : 0.0);
                        double gy = snaps[c][3*i+1] - (bases[c] ? bases[c][3*i+1] : 0.0);
                        double gz = snaps[c][3*i+2] - (bases[c] ? bases[c][3*i+2] : 0.0);
                        fmt::print("  atom {:3d}: {:+.15e} {:+.15e} {:+.15e}\n", i, gx, gy, gz);
                    }
                }
                CurcumaLogger::info("=== GPU PER-KERNEL END ===");
            }
        }

        // Always populate m_dEdcn_total — dEdcnTotal() is public API
        m_dEdcn_total.resize(N);
        for (int i = 0; i < N; ++i)
            m_dEdcn_total[i] = m_h_dEdcn_snap[i];

        // GPU dEdcn BEFORE qtmp (verbosity >= 3)
        if (m_verbosity >= 3) {
            CurcumaLogger::info(fmt::format("=== GPU dEdcn BEFORE qtmp (natoms={}) ===", N));
            for (int i = 0; i < N; ++i) {
                fmt::print("  atom {:3d}: dEdcn={:+.15e}\n", i, m_dEdcn_total[i]);
            }
            CurcumaLogger::info("=== GPU dEdcn END ===");
        }

        const bool need_snapshots = (m_verbosity >= 3);
        if (need_snapshots) {
            m_grad_before_cn.resize(N, 3);
            for (int i = 0; i < N; ++i) {
                m_grad_before_cn(i, 0) = m_h_grad_snap[3*i+0];
                m_grad_before_cn(i, 1) = m_h_grad_snap[3*i+1];
                m_grad_before_cn(i, 2) = m_h_grad_snap[3*i+2];
            }
            // GPU PRE-CN GRADIENT (verbosity >= 3)
            if (m_verbosity >= 3) {
                CurcumaLogger::info(fmt::format("=== GPU PRE-CN GRADIENT (natoms={}) ===", N));
                for (int i = 0; i < N; ++i) {
                    fmt::print("  atom {:3d}: {:+.15e} {:+.15e} {:+.15e}\n",
                               i, m_grad_before_cn(i,0), m_grad_before_cn(i,1), m_grad_before_cn(i,2));
                }
                CurcumaLogger::info("=== GPU PRE-CN GRADIENT END ===");
            }
        }
    }

    // =========================================================================
    // 5. Populate energy components
    // =========================================================================
    m_result_energy.reset();
    m_result_energy.dispersion    = e_disp;
    m_result_energy.bonded_rep    = e_brep;
    m_result_energy.nonbonded_rep = e_nbrep;
    m_result_energy.coulomb       = e_coul1 + e_coul_self;
    m_result_energy.bond          = e_bond;
    m_result_energy.angle         = e_angle;
    m_result_energy.dihedral      = e_dihedral;
    m_result_energy.inversion     = e_inversion;
    m_result_energy.stors         = e_stors;
    m_result_energy.batm          = e_batm;
    m_result_energy.atm           = e_atm;
    m_result_energy.xbond         = e_xbond;
    m_result_energy.hbond         = e_hbond;
    m_result_energy.disp_tail     = e_disp_tail;

    // GPU ENERGY TERMS (verbosity >= 3)
    if (m_verbosity >= 3) {
        CurcumaLogger::info("=== GPU ENERGY TERMS ===");
        fmt::print("  bond      = {:+.15e}\n", e_bond);
        fmt::print("  angle     = {:+.15e}\n", e_angle);
        fmt::print("  dihedral  = {:+.15e}\n", e_dihedral);
        fmt::print("  inversion = {:+.15e}\n", e_inversion);
        fmt::print("  stors     = {:+.15e}\n", e_stors);
        fmt::print("  batm      = {:+.15e}\n", e_batm);
        fmt::print("  atm       = {:+.15e}\n", e_atm);
        fmt::print("  disp      = {:+.15e}\n", e_disp);
        fmt::print("  brep      = {:+.15e}\n", e_brep);
        fmt::print("  nbrep     = {:+.15e}\n", e_nbrep);
        fmt::print("  coul1     = {:+.15e}\n", e_coul1);
        fmt::print("  coul_self = {:+.15e}\n", e_coul_self);
        fmt::print("  hbond     = {:+.15e}\n", e_hbond);
        fmt::print("  xbond     = {:+.15e}\n", e_xbond);
        CurcumaLogger::info("=== GPU ENERGY END ===");
    }

    if (fix_bad) {
        if (gradient) m_result_gradient.setConstant(std::numeric_limits<double>::quiet_NaN());
        return std::numeric_limits<double>::quiet_NaN();
    }
    return m_result_energy.total() + m_e0;
}

// ============================================================================
// calculate() — original entry point (backward compatible, calls both stages)
// ============================================================================

double FFWorkspaceGPU::calculate(bool gradient)
{
    // Backward-compatible: upload charges, then run both stages sequentially.
    // For CPU/GPU overlap, call prepareAndLaunchChargeIndependent() and
    // launchChargeDependentAndFinish() separately from the orchestrator.
    auto& impl = *m_impl;
    const int N = m_natoms;

    // Upload EEQ charges to member (launchChargeDependentAndFinish reads them)
    // setEEQCharges() was already called before calculate() in the old path.

    prepareAndLaunchChargeIndependent(gradient);
    return launchChargeDependentAndFinish(gradient);
}

// ============================================================================
// setGeometry — extract N×3 RowMajor matrix to flat array and upload to GPU
// ============================================================================

void FFWorkspaceGPU::setGeometry(const GeoGradMatrix& geom)
{
    auto& impl = *m_impl;
    const int N = m_natoms;
    if (geom.rows() != N) return;
#ifdef USE_SYCL
    impl.dcomp_pending = false;   // results of a step that was given up
#endif

    // Fill pinned staging buffers in-place, then async DMA to GPU (SoA layout).
    // Claude Generated (Phase 10, March 2026): SoA pinned buffers for coalesced warp reads.
    for (int i = 0; i < N; ++i) {
        m_h_x[i] = geom(i, 0);
        m_h_y[i] = geom(i, 1);
        m_h_z[i] = geom(i, 2);
    }
    if (impl.coords.empty()) impl.coords.alloc(N);
    cudaMemcpyAsync(impl.coords.d_x.ptr, m_h_x, N*sizeof(double),
                    cudaMemcpyHostToDevice, impl.stream);
    cudaMemcpyAsync(impl.coords.d_y.ptr, m_h_y, N*sizeof(double),
                    cudaMemcpyHostToDevice, impl.stream);
    cudaMemcpyAsync(impl.coords.d_z.ptr, m_h_z, N*sizeof(double),
                    cudaMemcpyHostToDevice, impl.stream);
}

// ============================================================================
// GPU CN Computation (Phase 1: GPU migration)
// Claude Generated (March 2026): Compute coordination numbers on GPU
// ============================================================================

void FFWorkspaceGPU::computeCN(const std::vector<int>& atom_types)
{
    auto& impl = *m_impl;
    const int N = m_natoms;

    // Constants for GFN-FF CN calculation
    // Reference: gfnff_cn.f90:66-126, cn_calculator.cpp:99-155
    constexpr double kn = -7.5;          // CN decay constant
    constexpr double cnmax = 4.4;       // Squashing limit
    // A16 (Nov 2026, Claude Generated): the CN range of the CPU reference (cn_cutoff_bohr, or
    // cnthr(cn_accuracy) with cn_cutoff_bohr = 0), set by setCNCutoffR2Max(); it was a fixed
    // 30 Bohr here and no cutoff in the pair-list path. k_cn_compute skips r^2 > threshold_sq.
    const double threshold_sq = m_cn_r2_max;

    // Ensure CN buffers are allocated
    if (impl.d_cn_raw.n < N) impl.d_cn_raw.alloc(N);
    if (impl.d_cn_final.n < N) impl.d_cn_final.alloc(N);
    if (impl.d_dlogdcn.n < N) impl.d_dlogdcn.alloc(N);

    // WP3: Pair-list-based CN path — O(n_pairs) instead of O(N²) per step.
    // Pair list built once per topology by generateCNPairListOnGPU().
    // ~5-10x fewer erf() calls for N=1410 (21K pairs vs 2M atoms×atoms).
    if (m_cn_pairs_on_gpu && impl.n_cn_pairs > 0) {
        // Zero cn_raw (atomicAdd kernel requires zeroed input)
        LaunchConfig cfg_zero = getLaunchConfig(N, m_block_size);
        k_zero_double<<<cfg_zero.gridSize, cfg_zero.blockSize, 0, impl.stream>>>(
            impl.d_cn_raw.ptr, N);

        // 1 thread per pair: atomicAdd into cn_raw[i] and cn_raw[j]
        // BOUNDS_LIGHT kernel — must cap block at 256 (May 2026 fix).
        LaunchConfig cfg_pairs = getLaunchConfigLight(impl.n_cn_pairs, m_block_size);
        k_cn_compute_pairs<<<cfg_pairs.gridSize, cfg_pairs.blockSize, 0, impl.stream>>>(
            impl.n_cn_pairs,
            impl.d_cn_idx_i.ptr,
            impl.d_cn_idx_j.ptr,
            impl.d_cn_rcov_sum.ptr,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_cn_raw.ptr,
            kn,
            m_cn_r2_max);
        // fixed-point accumulator -> double (order-independent CN, docs/GPU_REPRODUCIBILITY.md)
        k_fix_to_double<<<cfg_zero.gridSize, cfg_zero.blockSize, 0, impl.stream>>>(
            N, impl.d_cn_raw.ptr, 1.0 / GFNFF_FIX_CN);

        // Log squashing: cn_final[i] = log(1+exp(cnmax)) - log(1+exp(cnmax-cn_raw[i]))
        // BOUNDS_LIGHT kernel — cap block at 256.
        LaunchConfig cfg_log = getLaunchConfigLight(N, m_block_size);
        k_logcn<<<cfg_log.gridSize, cfg_log.blockSize, 0, impl.stream>>>(
            N, impl.d_cn_raw.ptr, impl.d_cn_final.ptr, cnmax);

    } else {
        // Fallback: O(N²) kernel (initial step before pair list is built, or n_pairs==0)
        LaunchConfig cfg_cn = getLaunchConfig(N, m_block_size);
        k_cn_compute<<<cfg_cn.gridSize, cfg_cn.blockSize, 0, impl.stream>>>(
            N,
            impl.coords.d_x.ptr,
            impl.coords.d_y.ptr,
            impl.coords.d_z.ptr,
            impl.d_atom_types.ptr,
            impl.d_cn_raw.ptr,
            impl.d_cn_final.ptr,
            kn,
            cnmax,
            threshold_sq);
    }

    // WP5-C (May 2026): GPU-side D4 dc6dcn skip check.
    // Compare current CN against previous-step snapshot. If max|ΔCN| < 0.01,
    // the next step can skip Gaussian weight + dc6dcn recomputation.
    // Stage 1: per-block max reduction → d_block_max[].
    // Stage 2: single block reduces d_block_max[] → d_dc6dcn_skip[0].
    // Asynchronous D2H copy of skip flag (read by caller in next step).
    {
        // BOUNDS_LIGHT kernels — cap block at 256.
        LaunchConfig cfg_skip = getLaunchConfigLight(N, m_block_size);
        // Fix (Dec 15, 2026, Claude Generated): one slot per block. The buffer had 32 slots (set-up), so above 8192
        // atoms (32 blocks of 256) stage 1 wrote past it into neighbouring device memory; at 28200 atoms that ended
        // in cudaErrorInvalidAddressSpace (found by compute-sanitizer during the GA4 size scan).
        impl.d_dc6dcn_block_max.ensure(cfg_skip.gridSize);
        // Zero d_dc6dcn_skip before Stage 2 writes the final flag.
        cudaMemsetAsync(impl.d_dc6dcn_skip.ptr, 0, sizeof(int), impl.stream);
        k_check_dc6dcn_skip<<<cfg_skip.gridSize, cfg_skip.blockSize, 0, impl.stream>>>(
            N, impl.d_cn_final.ptr, impl.d_cn_d4_ref.ptr,
            impl.d_dc6dcn_block_max.ptr);
        k_check_dc6dcn_skip_final<<<1, cfg_skip.blockSize, 0, impl.stream>>>(
            cfg_skip.gridSize, impl.d_dc6dcn_block_max.ptr, 0.01,
            impl.d_dc6dcn_skip.ptr);
        cudaMemcpyAsync(impl.h_dc6dcn_skip, impl.d_dc6dcn_skip.ptr, sizeof(int),
                        cudaMemcpyDeviceToHost, impl.stream);

        // Snapshot current CN for next step's comparison (D2D copy, async)
        cudaMemcpyAsync(impl.d_cn_d4_ref.ptr, impl.d_cn_final.ptr,
                        N * sizeof(double), cudaMemcpyDeviceToDevice, impl.stream);
    }

    // Compute dlogdcn on GPU: dlogdcn[i] = exp(cnmax)/(exp(cnmax)+exp(cn_raw[i]))
    // Runs on same stream after either CN path — cn_raw is always valid at this point.
    LaunchConfig cfg_dlog = getLaunchConfig(N, m_block_size);
    k_dlogdcn<<<cfg_dlog.gridSize, cfg_dlog.blockSize, 0, impl.stream>>>(
        N, impl.d_cn_raw.ptr, impl.d_dlogdcn.ptr, std::exp(cnmax)
    );

    // Download CN_final, CN_raw, and dlogdcn to pre-allocated pinned buffers
    // Claude Generated (March 2026): Avoids heap corruption from CUDA allocator
    // CN_raw needed for correct dlogdcn computation (chain-rule gradient)
    cudaMemcpyAsync(m_h_cn_final, impl.d_cn_final.ptr, N * sizeof(double),
                    cudaMemcpyDeviceToHost, impl.stream);
    cudaMemcpyAsync(m_h_cn_raw, impl.d_cn_raw.ptr, N * sizeof(double),
                    cudaMemcpyDeviceToHost, impl.stream);
    cudaMemcpyAsync(m_h_dlogdcn, impl.d_dlogdcn.ptr, N * sizeof(double),
                    cudaMemcpyDeviceToHost, impl.stream);
    // G-P1 (Apr 2026): Sync deferred — caller calls finalizeCNForCPU() after Phase 4 launch.
    // GPU finishes CN kernel in ~0.15ms; by the time finalizeCNForCPU() is reached (~0.3ms
    // later after Phase 4 launch overhead), the stream is already complete → no sleep penalty.
    m_cn_computed = false;
}

// G-P1 (Apr 2026): Finalize deferred CN download — sync main stream, copy to caller's buffer.
// Must be called after Phase 4 launch so the GPU CN kernel completes during launch overhead.
void FFWorkspaceGPU::finalizeCNForCPU(Vector& out_cn)
{
    const int N = m_natoms;
    cudaStreamSynchronize(m_impl->stream);   // returns near-instantly if GPU already done
    if (out_cn.size() != N) out_cn.resize(N);
    std::memcpy(out_cn.data(), m_h_cn_final, N * sizeof(double));
    m_cn_computed = true;
}

// ============================================================================
// Getters
// ============================================================================

const Matrix& FFWorkspaceGPU::gradient() const
{
    // Debug: Check if result is properly sized
    if (m_result_gradient.rows() != m_natoms || m_result_gradient.cols() != 3) {
        std::cout << "[DEBUG FFWorkspaceGPU::gradient] WARNING: gradient size mismatch! "
                  << "rows=" << m_result_gradient.rows() << " cols=" << m_result_gradient.cols()
                  << " expected (" << m_natoms << ", 3)\n" << std::flush;
    }
    return m_result_gradient;
}

const FFEnergyComponents& FFWorkspaceGPU::energyComponents() const
{
    return m_result_energy;
}

const Vector& FFWorkspaceGPU::dEdcnTotal() const
{
    return m_dEdcn_total;
}

int FFWorkspaceGPU::dispersionCount() const
{
    return m_impl ? m_impl->disp.n : 0;
}

int FFWorkspaceGPU::hbondCount() const
{
    return m_impl ? m_impl->hbonds.n : 0;
}

int FFWorkspaceGPU::bondCount() const
{
    return m_impl ? m_impl->bonds.n : 0;
}

// DEPRECATED (Phase 10, March 2026): coords now in SoA layout. Use getDeviceXPtr/YPtr/ZPtr().
const double* FFWorkspaceGPU::getDeviceCoordsPtr() const
{
    return nullptr;  // Deprecated: coords now in SoA layout. Use getDeviceXPtr/YPtr/ZPtr().
}

const double* FFWorkspaceGPU::getDeviceXPtr() const
{
    return m_impl ? m_impl->coords.d_x.ptr : nullptr;
}
const double* FFWorkspaceGPU::getDeviceYPtr() const
{
    return m_impl ? m_impl->coords.d_y.ptr : nullptr;
}
const double* FFWorkspaceGPU::getDeviceZPtr() const
{
    return m_impl ? m_impl->coords.d_z.ptr : nullptr;
}

// Claude Generated (March 2026): Explicit sync for cross-stream safety
void FFWorkspaceGPU::synchronizeMainStream()
{
    if (m_impl && m_impl->stream)
        checkCuda(cudaStreamSynchronize(m_impl->stream), "synchronizeMainStream");
}

// ---------------------------------------------------------------------------
// WP2: uploadEEQTopologyParams + device pointer getters
// Claude Generated (May 2026): Upload topology-constant EEQ parameters once
// per topology build so k_build_eeq_rhs can construct rhs_atoms on GPU.
// ---------------------------------------------------------------------------

void FFWorkspaceGPU::uploadEEQTopologyParams(const GFNFF::EEQGPUParams& params)
{
    if (!m_impl) return;
    auto& et = m_impl->eeq_topo;
    const int N = m_natoms;

    et.d_alpha_corrected.upload(params.alpha_corrected.data(), N);
    et.d_gam_corrected.upload(params.gam_corrected.data(), N);
    et.d_chi_corrected.upload(params.chi_corrected_static.data(), N);
    et.d_cnf.upload(params.cnf.data(), N);

    const int nfrag = params.nfrag;
    if (nfrag > 0)
        et.d_rhs_constraints.upload(params.rhs_constraints.data(), nfrag);
    et.nfrag = nfrag;

    // Allocate output buffer for k_build_eeq_rhs (written per-step, not uploaded here)
    if (et.d_rhs_atoms.n < N)
        et.d_rhs_atoms.alloc(N);

    et.valid = true;
}

bool FFWorkspaceGPU::isEEQTopoValid() const
{
    return m_impl && m_impl->eeq_topo.valid;
}

const double* FFWorkspaceGPU::getDeviceRHSPtr() const
{
    return (m_impl && m_impl->eeq_topo.valid) ? m_impl->eeq_topo.d_rhs_atoms.ptr : nullptr;
}

const double* FFWorkspaceGPU::getDeviceRHSConstraintsPtr() const
{
    return (m_impl && m_impl->eeq_topo.valid) ? m_impl->eeq_topo.d_rhs_constraints.ptr : nullptr;
}

const double* FFWorkspaceGPU::getDeviceAlphaPtr() const
{
    return (m_impl && m_impl->eeq_topo.valid) ? m_impl->eeq_topo.d_alpha_corrected.ptr : nullptr;
}

const double* FFWorkspaceGPU::getDeviceGamPtr() const
{
    return (m_impl && m_impl->eeq_topo.valid) ? m_impl->eeq_topo.d_gam_corrected.ptr : nullptr;
}

// ---------------------------------------------------------------------------
// setMixedPrecision — enable/disable FP32 intermediates for repulsion/batm/xbonds
// INACTIVE (2026-12-05): no caller in src/; switch: none (K15, TODO.md section 7)
// Claude Generated (March 2026)
// ---------------------------------------------------------------------------
void FFWorkspaceGPU::setMixedPrecision(bool enable)
{
    if (m_impl) m_impl->use_mixed_precision = enable;
}

// ---------------------------------------------------------------------------
// checkDisplacement — GPU flag-based topology displacement check
// Claude Generated (March 2026)
// ---------------------------------------------------------------------------
bool FFWorkspaceGPU::checkDisplacement(double threshold)
{
    if (!m_impl) return true;
    auto& impl = *m_impl;
    if (impl.ref_coords.empty() || impl.coords.empty()) return true;

    // Zero the flag
    int zero = 0;
    checkCuda(cudaMemcpyAsync(impl.d_disp_flag.ptr, &zero, sizeof(int),
                               cudaMemcpyHostToDevice, impl.stream),
              "checkDisplacement: zero flag");

    // Launch displacement check kernel
    LaunchConfig cfg = getLaunchConfig(m_natoms, m_block_size);
    k_check_displacement<<<cfg.gridSize, cfg.blockSize, 0, impl.stream>>>(
        m_natoms,
        impl.coords.d_x.ptr,
        impl.coords.d_y.ptr,
        impl.coords.d_z.ptr,
        impl.ref_coords.d_rx.ptr,
        impl.ref_coords.d_ry.ptr,
        impl.ref_coords.d_rz.ptr,
        threshold * threshold,
        impl.d_disp_flag.ptr);

    // Download single int result
    int result = 0;
    checkCuda(cudaMemcpyAsync(&result, impl.d_disp_flag.ptr, sizeof(int),
                               cudaMemcpyDeviceToHost, impl.stream),
              "checkDisplacement: download flag");
    checkCuda(cudaStreamSynchronize(impl.stream), "checkDisplacement: sync");

    return result != 0;
}

// ---------------------------------------------------------------------------
// updateReferenceGeometry — copy coords SoA → ref_coords SoA (device-to-device)
// Claude Generated (March 2026)
// ---------------------------------------------------------------------------
void FFWorkspaceGPU::updateReferenceGeometry()
{
    if (!m_impl || m_impl->coords.empty()) return;
    auto& impl = *m_impl;

    // Allocate ref_coords on first call
    if (impl.ref_coords.empty()) {
        impl.ref_coords.alloc(m_natoms);
    }

    checkCuda(cudaMemcpyAsync(impl.ref_coords.d_rx.ptr, impl.coords.d_x.ptr,
                               m_natoms * sizeof(double),
                               cudaMemcpyDeviceToDevice, impl.stream),
              "updateReferenceGeometry: D2D copy x");
    checkCuda(cudaMemcpyAsync(impl.ref_coords.d_ry.ptr, impl.coords.d_y.ptr,
                               m_natoms * sizeof(double),
                               cudaMemcpyDeviceToDevice, impl.stream),
              "updateReferenceGeometry: D2D copy y");
    checkCuda(cudaMemcpyAsync(impl.ref_coords.d_rz.ptr, impl.coords.d_z.ptr,
                               m_natoms * sizeof(double),
                               cudaMemcpyDeviceToDevice, impl.stream),
              "updateReferenceGeometry: D2D copy z");
}


// Claude Generated (Nov 2026, GPU_PERIODIC_GAPS A1): see ff_workspace_gpu.h
void FFWorkspaceGPU::setWantVirial(bool v)
{
    if (v == m_want_virial)
        return;
    m_want_virial = v;
    m_virial_ready = false;
    invalidateGraph();   // the captured graphs hold the non-virial launches
}

bool FFWorkspaceGPU::downloadVirial(std::vector<double>& out)
{
    if (!m_virial_ready || !m_impl)
        return false;
    out.assign(GFNFF_VIR_BUFFER, 0.0);
    checkCuda(cudaMemcpyAsync(out.data(), m_impl->d_virial.ptr, GFNFF_VIR_BUFFER * sizeof(double),
                              cudaMemcpyDeviceToHost, m_impl->stream), "downloadVirial");
    checkCuda(cudaStreamSynchronize(m_impl->stream), "downloadVirial sync");
    return true;
}

void FFWorkspaceGPU::launchListSplitHelpers(bool repulsion, bool hbonds)
{
#ifndef USE_SYCL
    auto& impl = *m_impl;
    impl.list_pending = impl.list_rep_used = impl.list_hb_used = false;
    // dev_gpu_resident_hbq rewrites the H-bond charges on this device only, the helpers would keep those of the last copy
    static const bool resident_hbq = curcuma::gfnff::devflag("dev_gpu_resident_hbq");
    if (!prepareListSplit(impl, !m_want_virial && !m_record_hb_energies && !resident_hbq)) return;
    const int N = impl.coul_split_natoms, own = impl.own_device;
    const size_t b1 = sizeof(double) * static_cast<size_t>(N);
    cudaEventRecord(impl.ev_list, impl.stream);   // coordinates of this step are final on the main stream
    for (auto& pp : impl.list_parts) {
        auto& P = *pp;
        cudaSetDevice(P.dev);
        cudaStreamWaitEvent(P.stream, impl.ev_list, 0);
        P.x.ensure(N); P.y.ensure(N); P.z.ensure(N); P.grad.ensure(3 * N); P.Erep.ensure(1); P.Ehb.ensure(1);
        cudaMemcpyPeerAsync(P.x.ptr, P.dev, impl.coords.d_x.ptr, own, b1, P.stream);
        cudaMemcpyPeerAsync(P.y.ptr, P.dev, impl.coords.d_y.ptr, own, b1, P.stream);
        cudaMemcpyPeerAsync(P.z.ptr, P.dev, impl.coords.d_z.ptr, own, b1, P.stream);
        cudaMemsetAsync(P.grad.ptr, 0, 3 * b1, P.stream);
        cudaMemsetAsync(P.Erep.ptr, 0, sizeof(double), P.stream);
        cudaMemsetAsync(P.Ehb.ptr, 0, sizeof(double), P.stream);
        if (repulsion && P.rn > 0) {
            LaunchConfig cfg = getLaunchConfig(P.rn, m_block_size);
            k_repulsion<<<cfg.gridSize, cfg.blockSize, 0, P.stream>>>(P.rn, P.ri.ptr, P.rj.ptr, P.ralpha.ptr, P.rrepab.ptr,
                P.rcut.ptr, P.x.ptr, P.y.ptr, P.z.ptr, P.grad.ptr, P.Erep.ptr);
        }
        if (hbonds && P.hn > 0) {
            LaunchConfig cfg = getLaunchConfig(P.hn, m_block_size);
            (cudaHbXe() ? launch_k_hbonds_xe_cu : cudaHbShared() ? launch_k_hbonds_sh_cu : launch_k_hbonds)(false, cfg.gridSize, cfg.blockSize, P.stream, P.hn,
                P.hi.ptr, P.hj.ptr, P.hk.ptr, P.eA.ptr, P.eB.ptr, P.qH.ptr, P.qA.ptr, P.qB.ptr, P.basA.ptr, P.basB.ptr,
                P.aciA.ptr, P.aciB.ptr, P.hcut.ptr, P.ct.ptr, P.obB.ptr, P.cnB.ptr, P.fB.ptr, P.par.ptr, P.obC.ptr, P.cnC.ptr,
                P.fC.ptr, P.repz.ptr, P.x.ptr, P.y.ptr, P.z.ptr, P.grad.ptr, P.Ehb.ptr, nullptr, nullptr);
        }
        checkCuda(cudaGetLastError(), "list split: helper launch");
    }
    cudaSetDevice(own);
    impl.list_pending = true;
    impl.list_rep_used = repulsion;
    impl.list_hb_used = hbonds;
    ++impl.list_calls;
#else
    (void)repulsion; (void)hbonds;
#endif
}

/// Fetch and add the parts of the helpers (integer sums, order does not matter).
static void addListSplitParts(FFWorkspaceGPUImpl& impl, cudaStream_t st)
{
    if (!impl.list_pending) return;
    impl.list_pending = false;
    const int N = impl.coul_split_natoms, own = impl.own_device, nh = static_cast<int>(impl.list_parts.size());
    const size_t b1 = sizeof(double) * static_cast<size_t>(N);
    for (int h = 0; h < nh; ++h) {
        auto& P = *impl.list_parts[h];
        cudaSetDevice(P.dev);
        cudaMemcpyPeerAsync(impl.d_lpart_grad.ptr + static_cast<size_t>(h) * 3 * N, own, P.grad.ptr, P.dev, 3 * b1, P.stream);
        cudaMemcpyPeerAsync(impl.d_lpart_Erep.ptr + h, own, P.Erep.ptr, P.dev, sizeof(double), P.stream);
        cudaMemcpyPeerAsync(impl.d_lpart_Ehb.ptr + h, own, P.Ehb.ptr, P.dev, sizeof(double), P.stream);
        impl.readHelperFixBad(3, h, P.stream);
        cudaEventRecord(P.done, P.stream);
    }
    cudaSetDevice(own);
    for (auto& pp : impl.list_parts) cudaStreamWaitEvent(st, pp->done, 0);
    const int n3 = 3 * N;
    k_add_coulomb_parts<<<(n3 + 255) / 256, 256, 0, st>>>(n3, nh, impl.d_lpart_grad.ptr, impl.d_lpart_Erep.ptr,
        impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_NBREP]);
    k_add_coulomb_parts<<<1, 256, 0, st>>>(0, nh, impl.d_lpart_grad.ptr, impl.d_lpart_Ehb.ptr,
        impl.d_grad.ptr, &impl.d_energies.ptr[impl.E_HBOND]);
    checkCuda(cudaGetLastError(), "list split: add parts");
}

std::string FFWorkspaceGPU::listSplitStatus() const
{
    const auto& I = *m_impl;
    if (I.list_failed) return "unavailable: repulsion and H bonds not split over the devices";
    if (I.list_parts.empty()) return {};
    std::string list = std::to_string(I.own_device);
    for (auto& pp : I.list_parts) list += "," + std::to_string(pp->dev);
    return "repulsion and H bonds on devices [" + list + "], " + std::to_string(I.list_calls) + " calls";
}
