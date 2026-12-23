/*
 * <GFN-FF CUDA Kernel Declarations>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (March 2026): GPU kernels for GFN-FF energy and gradient.
 * Minimum compute capability: 6.0 (Pascal) — native double atomicAdd.
 *
 * Each kernel computes one energy term, accumulates energy via atomicAdd
 * on a single double, and accumulates gradients via atomicAdd on grad[N*3].
 *
 * Thread layout: dynamic block size (32-512), grid = ceil(n/blockSize)
 * Phase 6 (March 2026): Warp-level reduction + adaptive block sizing.
 */

#pragma once

#ifdef USE_CUDA

#include <cuda_runtime.h>
#include "gfnff_soa.h"
#include "../coulomb_farfield.h"   // shared far-field threshold (Dec 19, 2026)
#include "gfnff_virial_slots.h"   // A1 (Nov 2026)

// ============================================================================
// Launch bounds for optimal GPU occupancy (Phase 6: March 2026)
//
// GFNFF_KERNEL_BOUNDS: 512 threads, min 2 blocks/SM for good occupancy
// - Targets compute capability 6.0+ (Pascal and newer)
// - Balance between register pressure and occupancy
// - Allows dynamic block sizing via getLaunchConfig() for better throughput
// - 512 threads gives better occupancy on modern GPUs (RTX 3080, A100, etc.)
// ============================================================================
#define GFNFF_KERNEL_BOUNDS __launch_bounds__(512, 2)
// Light kernel bound for simple element-wise kernels (k_build_eeq_rhs, k_zero, etc.)
#define GFNFF_KERNEL_BOUNDS_LIGHT __launch_bounds__(256, 4)

// D4 constants (matching d4param_generator.h)
#define D4_MAX_ELEM 118
#define D4_MAX_REF  7

// ============================================================================
// Pairwise kernels: 1 thread = 1 pair
// ============================================================================

/// GFN-FF D4 dispersion (BJ-damped, GFN-FF modified formula)
/// E = -C6 * zetac6 * (t6 + 2*r4r2ij*t8)  where t6=1/(r6+R06), t8=1/(r8+R08)
/// Reference: Fortran gfnff_gdisp0.f90:365-377
__global__ GFNFF_KERNEL_BOUNDS void k_dispersion(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ C6,
    const double* __restrict__ r4r2ij,
    const double* __restrict__ r0_sq,
    const double* __restrict__ zetac6,
    const double* __restrict__ r_cut,
    const double* __restrict__ dc6dcn_ij, ///< [n] dC6/dCN(i) per pair (nullptr if no dEdcn)
    const double* __restrict__ dc6dcn_ji, ///< [n] dC6/dCN(j) per pair (nullptr if no dEdcn)
    const double* __restrict__ cx,       ///< [N] x-coordinates (Bohr, SoA)
    const double* __restrict__ cy,       ///< [N] y-coordinates (Bohr, SoA)
    const double* __restrict__ cz,       ///< [N] z-coordinates (Bohr, SoA)
    double*                    dEdcn,    ///< [N] CN chain-rule accumulator (atomicAdd, nullptr ok)
    double*                    grad,     ///< [N*3] atomicAdd
    double*                    energy    ///< [1]   atomicAdd
);

/// GFN-FF bonded or non-bonded repulsion (same formula, different params)
/// E = repab * exp(-alpha * r^1.5) / r
/// Reference: Fortran gfnff_engrad.F90:467-495 (bonded), 255-276 (nonbonded)
__global__ GFNFF_KERNEL_BOUNDS void k_repulsion(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ alpha,
    const double* __restrict__ repab,
    const double* __restrict__ r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

/// Claude Generated (Nov 2026, revgfnff GPU hybrid M3): repulsion with the rev-gfnff blend, the device twin of
/// FFWorkspace::calcBondedRepulsionImpl / calcNonbondedRepulsionImpl. A pair with blend[t] != 0 gives
///   E = b E(alpha_b, repab_b) + (1 - b) E(alpha_n, repab_n),  b = (1 + erf(x)) / 2,  x = k (r - R) / R,
///   R = center (rcov_i + rcov_j) fat_i fat_j  (RevSettings::R4 for the bonded list, R5 for the non-bonded one),
///   dE/dr = b dE_b/dr + (1 - b) dE_n/dr + (E_b - E_n) db/dr,  db/dr = k / (R sqrt(pi)) exp(-x^2)
/// (RevGFNFF::bondOrder); b depends on r and per-atom constants only, so there is no CN chain rule. Any other pair
/// is the k_repulsion formula.
template <bool VIRIAL>   // gpu_box S1: false = former kernel, true = also the atomic virial
__global__ GFNFF_KERNEL_BOUNDS void k_repulsion_blend(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ alpha,
    const double* __restrict__ repab,
    const double* __restrict__ r_cut,
    const int*    __restrict__ blend,      ///< [n] 1 = blend pair
    const double* __restrict__ blend_par,  ///< [4n] alpha_b, repab_b, alpha_n, repab_n
    const double* __restrict__ rcov,       ///< [N] RevSettings::rcov
    const double* __restrict__ fat,        ///< [N] RevSettings::fat
    double center, double width,           ///< bo4_center/bo4_width (bonded) or bo5_* (non-bonded)
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
    , double* virial   ///< gpu_box S1: 9 fixed-point virial slots (VIRIAL instantiation; nullptr otherwise)
);

/// Mixed-precision variant: FP32 intermediates, FP64 accumulation
/// INACTIVE (2026-12-05): never launched (setMixedPrecision has no caller); switch: none. Deletion candidate K15.
__global__ GFNFF_KERNEL_BOUNDS void k_repulsion_mixed(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ alpha,
    const double* __restrict__ repab,
    const double* __restrict__ r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

/// GFN-FF Coulomb TERM 1 (pairwise, dynamic EEQ charges)
/// E = qi * qj * erf(gamma_ij * r) / r
/// Reference: Fortran gfnff_engrad.F90:1378-1389
__global__ GFNFF_KERNEL_BOUNDS void k_coulomb(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ gamma_ij,
    const double* __restrict__ r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ charges,  ///< [N] EEQ charges per atom
    double*                    grad,
    double*                    energy
);

/// Implicit all-pairs Coulomb (Claude Generated, Sep 2026): one thread per atom i, gathering
/// over every j != i instead of reading a stored pair list. gamma_ij = 1/sqrt(alp_i + alp_j)
/// exactly as GFNFF::generateCoulombPairsNative builds it; each thread adds only its own atom's
/// force and half of every pair energy. Removes the N^2/2 host pair list (7320 atoms: 24.5 M
/// pairs, 2.7 GB, ~1.5 s to build/upload/scan) and the per-pair atomic gradient adds.
__global__ GFNFF_KERNEL_BOUNDS void k_coulomb_implicit(
    int natoms,
    const double* __restrict__ alp,      ///< [N] charge-corrected alpeeq
    double                     r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ charges,  ///< [N] EEQ charges per atom
    double*                    grad,
    double*                    energy
);

/// grad[0..3N) += sum_k parts[k*3N + ...], energy += sum_k part_E[k] (multi-GPU Coulomb reduce).
/// Claude Generated (Sep 2026).
__global__ void k_add_coulomb_parts(int n3, int nparts, const double* __restrict__ parts,
                                    const double* __restrict__ part_E,
                                    double* grad, double* energy);

/// grad += sum_k gparts[k*3N..], dEdcn += sum_k dparts[k*N..], energy += sum_k part_E[k]
/// (multi-GPU dispersion reduce). Claude Generated (Oct 2026).
__global__ void k_add_disp_parts(int N, int nparts, const double* __restrict__ gparts,
                                 const double* __restrict__ dparts, const double* __restrict__ part_E,
                                 double* grad, double* dEdcn, double* energy);

/// Tile size of k_coulomb_tiles (atoms per tile, power of two).
constexpr int GFNFF_COUL_TILE = 128;

/**
 * @brief Far-field threshold of the erf-damped Coulomb pair, (gamma_ij r)^2 >= 42.25 (g r >= 6.5).
 *
 * Claude Generated (Oct 2026). Exact up to rounding, NOT a cutoff: for gamma_ij r >= 6.5 (6 until Dec 19, 2026), tested as
 * r^2 >= 42.25 (alp_i + alp_j) without sqrt or division, erf(gamma_ij r) is exactly 1.0 in FP64 (CUDA
 * erf returns 1.0 from x = 5.9007 on, erfc(6) = 2.2e-17 < half an ulp of 1) and the Gaussian
 * exp(-(gamma_ij r)^2) <= 4.4e-19. The pair is then q_i q_j / r, and its matrix element 1 / r, without
 * evaluating erf or exp. Used by k_coulomb, k_coulomb_implicit, k_coulomb_tiles and the EEQ matrix
 * builds (k_eeq_build_matrix, k_eeq_build_augmented, k_eeq_build_fragment_matrices). The matrix
 * builds use 1.0 / r (bit-identical to erf()/r). k_coulomb_tiles and k_coulomb_implicit use rsqrt
 * (1 ulp) when r_cut is infinite (the default), and sqrt plus division inside a finite cutoff;
 * k_coulomb (stored pair list with per-pair cutoff) always uses sqrt plus division.
 */
constexpr double GFNFF_COUL_FARFIELD_X2 = curcuma_coulomb_farfield::kX2;   // 42.25 since Dec 19, 2026 (was 36)

/**
 * @brief Implicit all-pairs Coulomb (erf-damped), each pair i<j evaluated ONCE.
 *
 * Claude Generated (Sep 2026). Same physics as k_coulomb_implicit, which evaluates every pair
 * twice (once per atom). One block handles one tile pair (bi, bj), bi <= bj, of
 * GFNFF_COUL_TILE atoms each; tiles[2*t], tiles[2*t+1] list them. The j tile is staged in shared
 * memory, j-gradients are accumulated in shared memory and added once per atom per tile. A
 * contiguous range of the tile list can run on another device (multi-GPU split), writing into
 * that device's own gradient/energy buffers.
 */
__global__ void k_coulomb_tiles(
    int natoms,
    const int* __restrict__    tiles,    ///< [2*ntiles] (bi, bj), bi <= bj
    const double* __restrict__ alp,
    double                     r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ charges,
    double*                    grad,
    double*                    energy
);

// ============================================================================
// Bonded kernels: 1 thread = 1 interaction
// ============================================================================

/// GFN-FF bond stretching (exponential potential, CN-dependent r0)
/// E = fc * exp(-alpha * (r - r0)^2)
/// Reference: Fortran gfnff_engrad.F90:675-721
__global__ GFNFF_KERNEL_BOUNDS void k_bonds(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ r0,
    const double* __restrict__ r0_base_i,
    const double* __restrict__ r0_base_j,
    const double* __restrict__ cnfak_i,
    const double* __restrict__ cnfak_j,
    const double* __restrict__ rabshift,
    const double* __restrict__ ff,
    const double* __restrict__ fc,
    const double* __restrict__ alpha,
    const int*    __restrict__ nr_hb,      ///< HB count per bond
    const double* __restrict__ hb_cn_H,    ///< HB coordination number of H
    const int*    __restrict__ hb_H_atom,  ///< Index of H atom per bond (-1 if no HB)
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ cn,     ///< [N] D3 coordination numbers
    double*                    grad,
    double*                    dEdcn,  ///< [N] CN chain-rule accumulator (atomicAdd)
    double*                    zz_hb,  ///< [N] HB alpha chain-rule zz accumulator (atomicAdd, nullable)
    double*                    energy
);

/// GFN-FF angle bending (cosine + distance damping)
/// E = fc * (cos(theta) - cos(theta0))^2 * damp_ij * damp_jk
/// Reference: Fortran gfnff_engrad.F90:857-916
template <bool PBC>   // S1: false = former kernel, true = image frame of the cell
__global__ GFNFF_KERNEL_BOUNDS void k_angles(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ ati,
    const int*    __restrict__ atj,
    const int*    __restrict__ atk,
    const double* __restrict__ fc,
    const double* __restrict__ theta0,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ rcov_d3, ///< [MAX_ELEM] covalent radii table (Bohr)
    double*                    grad,
    double*                    energy
);

/// GFN-FF dihedral torsions (Fourier + distance damping, standard + extra)
/// E = V * (1 + cos(n*(phi - phi0) + pi)) * damp
/// Reference: Fortran gfnff_engrad.F90:1041-1122
template <bool PBC>   // S1: false = former kernel, true = image frame of the cell
__global__ GFNFF_KERNEL_BOUNDS void k_dihedrals(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ idx_l,
    const int*    __restrict__ ati,
    const int*    __restrict__ atj,
    const int*    __restrict__ atk,
    const int*    __restrict__ atl,
    const double* __restrict__ V,
    const double* __restrict__ phi0,
    const double* __restrict__ n_period,
    const int*    __restrict__ is_nci,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ rcov_d3,
    double*                    grad,
    double*                    energy
);

/// GFN-FF out-of-plane inversions
/// E = fc * (1 - cos(omega)) * damp  or  fc * (cos(omega) - cos(omega0))^2 * damp
/// Reference: Fortran gfnff_ini.f90 inversion potential
template <bool PBC>   // S1: false = former kernel, true = image frame of the cell
__global__ GFNFF_KERNEL_BOUNDS void k_inversions(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ idx_l,
    const int*    __restrict__ ati,
    const int*    __restrict__ atj,
    const int*    __restrict__ atk,
    const int*    __restrict__ atl,
    const double* __restrict__ fc,
    const double* __restrict__ omega0,
    const double* __restrict__ C0,
    const double* __restrict__ C1,
    const double* __restrict__ C2,
    const int*    __restrict__ potential_type,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

// ============================================================================
// Phase 2 kernels: CPU residual terms ported to GPU (March 2026)
// ============================================================================

/// Triple bond torsions: E = -erefhalf * cos(2φ) + erefhalf
/// Reference: ff_workspace_gfnff.cpp:calcSTorsions, Fortran gfnff_engrad.F90:3454
template <bool PBC>   // S1: false = former kernel, true = image frame of the cell
__global__ GFNFF_KERNEL_BOUNDS void k_storsions(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ idx_l,
    const double* __restrict__ erefhalf,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

/// Bonded ATM (BATM): 3-body charge-scaled angular term for 1,4-pairs
/// Reference: ff_workspace_gfnff.cpp:calcBATM, Fortran gfnff_engrad.F90:3267-3334
/// A1 (Nov 2026): k_batm_vir (virial variant, same body) lives in gfnff_kernels.cu, launched through launch_k_batm().
__global__ GFNFF_KERNEL_BOUNDS void k_batm(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const double* __restrict__ zb3atm_i,
    const double* __restrict__ zb3atm_j,
    const double* __restrict__ zb3atm_k,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ topo_charges, ///< [N] Phase-1 topology charges
    double*                    grad,
    double*                    energy
);

/// Mixed-precision variant of k_batm: FP32 intermediates, FP64 accumulation
/// INACTIVE (2026-12-05): never launched (setMixedPrecision has no caller); switch: none. Deletion candidate K15.
__global__ GFNFF_KERNEL_BOUNDS void k_batm_mixed(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const double* __restrict__ zb3atm_i,
    const double* __restrict__ zb3atm_j,
    const double* __restrict__ zb3atm_k,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ topo_charges,
    double*                    grad,
    double*                    energy
);

/// Mixed-precision variant of k_xbonds: FP32 intermediates, FP64 accumulation
/// INACTIVE (2026-12-05): never launched (setMixedPrecision has no caller); switch: none. Deletion candidate K15.
__global__ GFNFF_KERNEL_BOUNDS void k_xbonds_mixed(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ elem_A,
    const int*    __restrict__ elem_B,
    const double* __restrict__ q_X,
    const double* __restrict__ q_B,
    const double* __restrict__ acidity_X,
    const double* __restrict__ r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

/// ATM (Axilrod-Teller-Muto): 3-body dispersion with BJ damping (energy + gradient)
/// Reference: ff_workspace_gfnff.cpp:calcATM+calcATMGradient
__global__ GFNFF_KERNEL_BOUNDS void k_atm(
    int n,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const int*    __restrict__ idx_k,
    const int*    __restrict__ ati,
    const int*    __restrict__ atj,
    const int*    __restrict__ atk,
    const double* __restrict__ C6_ij,
    const double* __restrict__ C6_ik,
    const double* __restrict__ C6_jk,
    const double* __restrict__ s9,
    const double* __restrict__ a1,
    const double* __restrict__ a2,
    const double* __restrict__ alp,
    const double* __restrict__ triple_scale,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

/// Halogen bonds (3-body A-X...B): distance damped electrostatic
/// Reference: ff_workspace_gfnff.cpp:calcHalogenBonds, Fortran rbxgfnff_eg
template <bool PBC>   // S1: false = former kernel, true = image frame of the cell
__global__ GFNFF_KERNEL_BOUNDS void k_xbonds(
    int n,
    const int*    __restrict__ idx_i,     ///< donor A
    const int*    __restrict__ idx_j,     ///< halogen X
    const int*    __restrict__ idx_k,     ///< acceptor B
    const int*    __restrict__ elem_A,
    const int*    __restrict__ elem_B,
    const double* __restrict__ q_X,
    const double* __restrict__ q_B,
    const double* __restrict__ acidity_X,
    const double* __restrict__ r_cut,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy
);

/// Claude Generated (June 2026): device-resident HB charge refresh. Gathers the live
/// per-atom EEQ charges (q_atom) into the HB SoA arrays by donor/H/acceptor index, so the
/// next step's k_hbonds uses current charges instead of values frozen at topology build.
__global__ void k_gather_hb_charges(
    int n,
    const int* __restrict__ idx_i, const int* __restrict__ idx_j, const int* __restrict__ idx_k,
    const double* __restrict__ q_atom,
    double* __restrict__ q_A, double* __restrict__ q_H, double* __restrict__ q_B);

/// Hydrogen bonds (3-body A-H...B): multi-case with neighbor damping
/// Reference: ff_workspace_gfnff.cpp:calcHydrogenBonds, Fortran abhgfnff_eg*
/// e_triple (Claude Generated, Oct 2026): [n] energy of each triple (0 outside its cut-off), the value
/// the block reduction adds to `energy`; nullptr = not recorded, no extra memory access.
template <bool PBC>   // S1: false = former kernel, true = image frame of the cell
__global__ GFNFF_KERNEL_BOUNDS void k_hbonds(
    int n,
    const int*    __restrict__ idx_i,     ///< donor A
    const int*    __restrict__ idx_j,     ///< hydrogen H
    const int*    __restrict__ idx_k,     ///< acceptor B
    const int*    __restrict__ elem_A,
    const int*    __restrict__ elem_B,
    const double* __restrict__ q_H,
    const double* __restrict__ q_A,
    const double* __restrict__ q_B,
    const double* __restrict__ basicity_A,
    const double* __restrict__ basicity_B,
    const double* __restrict__ acidity_A,
    const double* __restrict__ acidity_B,
    const double* __restrict__ r_cut,
    const int*    __restrict__ case_type,
    const int*    __restrict__ nb_B_offset,
    const int*    __restrict__ nb_B_count,
    const int*    __restrict__ nb_B_flat,
    const int*    __restrict__ acceptor_parent,
    const int*    __restrict__ nb_C_offset,
    const int*    __restrict__ nb_C_count,
    const int*    __restrict__ nb_C_flat,
    const double* __restrict__ repz_B,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*                    grad,
    double*                    energy,
    double*       __restrict__ e_triple   ///< [n] per-triple energy, nullptr = off
);

// ============================================================================
// GPU-only postprocess kernels (replace postProcessCPU)
// Claude Generated (March 2026): Full GPU gradient consistency
// ============================================================================

/// Coulomb TERM 2+3 self-energy (O(N), energy only — no gradient contribution)
/// E_en = -Σ qi * chi_eff_i,  E_self = 0.5 * Σ qi² * (gam_i + sqrt(2/pi)/sqrt(alp_i))
/// Reference: ff_workspace.cpp::postProcess() lines 354-383
__global__ GFNFF_KERNEL_BOUNDS void k_coulomb_self(
    int N,
    const double* __restrict__ eeq_charges,   ///< [N] dynamic EEQ charges
    const double* __restrict__ chi_base,       ///< [N] base electronegativity
    const double* __restrict__ cnf,            ///< [N] CN-dependent chi correction
    const double* __restrict__ cn,             ///< [N] coordination numbers
    const double* __restrict__ gam,            ///< [N] chemical hardness
    const double* __restrict__ alp,            ///< [N] Coulomb exponent
    double*                    energy           ///< [1] atomicAdd
);

/// Subtract qtmp from dEdcn in-place: dEdcn[i] -= q[i]*cnf[i]/(2*sqrt(cn[i])+eps)
/// This implements Coulomb TERM 1b chain-rule correction.
/// Reference: ff_workspace.cpp::postProcess() lines 391-399
__global__ GFNFF_KERNEL_BOUNDS void k_subtract_qtmp(
    int N,
    const double* __restrict__ eeq_charges,
    const double* __restrict__ cnf,
    const double* __restrict__ cn,
    double*                    dEdcn            ///< [N] modified in-place
);

/// Fused Coulomb self-energy + qtmp subtraction (single O(N) pass)
/// Replaces separate k_coulomb_self + k_subtract_qtmp launches.
/// Uses blockReduceAddEnergy for energy (fixes pattern inconsistency).
__global__ GFNFF_KERNEL_BOUNDS void k_coulomb_postprocess(
    int N,
    const double* __restrict__ eeq_charges,
    const double* __restrict__ chi_base,
    const double* __restrict__ cnf,
    const double* __restrict__ cn,
    const double* __restrict__ gam,
    const double* __restrict__ alp,
    double*                    dEdcn,
    double*                    energy,
    bool                       do_subtract,
    bool                       cn_zero_guard   ///< gfnff.cn_zero_guard: TERM 1b = 0 at CN == 0.0 (Oct 2026)
);

/// CN chain-rule gradient: pairwise kernel over CN-relevant atom pairs.
/// For each pair (i,j): grad_i += fac*(ri-rj), grad_j -= fac*(ri-rj)
/// where fac = dS/dr / rij * (dEdcn[i]*dlogdcn[i] + dEdcn[j]*dlogdcn[j])
/// Replaces: dcn[dim] * dEdcn_combined sparse matrix-vector multiply
/// Reference: gfnff_method.cpp:calculateCoordinationNumberDerivatives (CN formula)
__global__ GFNFF_KERNEL_BOUNDS void k_cn_chainrule(
    int n_pairs,
    const int*    __restrict__ idx_i,
    const int*    __restrict__ idx_j,
    const double* __restrict__ rcov_sum,       ///< [n_pairs] scaled cov. radius sum
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ dEdcn,          ///< [N] combined dE/dCN (bond+disp-qtmp)
    const double* __restrict__ dlogdcn,        ///< [N] logistic squashing factor
    double*                    grad,
    double        kn,                           ///< CN decay constant (-7.5)
    double        r2_max                        ///< A16: pairs with r^2 > r2_max skipped (cnCutoffR2Max)
);

/// HB alpha-modulation chain-rule gradient: pairwise kernel over (H, B) pairs.
/// For each pair: grad_H += zz_H * dS/dr * (rH-rB)/r, grad_B -= same
/// where dS/dr = (-kn / (rcov*sqrt(pi))) * exp(-(kn*dr)^2), dr=(r-rcov)/rcov
/// Reference: Fortran gfnff_engrad.F90:1054-1063
__global__ GFNFF_KERNEL_BOUNDS void k_hb_alpha_chainrule(
    int n_pairs,
    const int*    __restrict__ idx_H,
    const int*    __restrict__ idx_B,
    const double* __restrict__ rcov_sum,       ///< [n_pairs] scaled cov. radius sum
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ zz_hb,          ///< [N] per-H zz accumulator from k_bonds
    double*                    grad,
    double        kn                            ///< HB CN decay constant (27.5)
);

// ============================================================================
// CN Compute kernel - GFN-FF coordination number calculation
// Claude Generated (March 2026): GPU implementation for Phase 1 GPU migration
// ============================================================================

/// Compute GFN-FF coordination numbers on GPU.
/// CN_raw[i] = sum_{j≠i} 0.5 * (1 + erf(kn * (r_ij - rcov_ij) / rcov_ij))
/// CN_final[i] = log(1 + e^cnmax) - log(1 + e^(cnmax - CN_raw[i]))
/// Thread layout: 1 thread per atom, each loops over all other atoms.
/// Uses constant memory d_rcov_d3 for covalent radii (uploaded via upload_rcov_d3)
/// Reference: gfnff_cn.f90:66-126, Spicher & Grimme J. Chem. Theory Comput. 2020
__global__ GFNFF_KERNEL_BOUNDS void k_cn_compute(
    int natoms,
    const double* __restrict__ cx,           ///< [N] x-coordinates (Bohr, SoA)
    const double* __restrict__ cy,           ///< [N] y-coordinates (Bohr, SoA)
    const double* __restrict__ cz,           ///< [N] z-coordinates (Bohr, SoA)
    const int*    __restrict__ atom_types,   ///< [N] 1-based atomic numbers
    double*       __restrict__ cn_raw,      ///< [N] output: raw CN (erf sum)
    double*       __restrict__ cn_final,    ///< [N] output: log-transformed CN
    double        kn,                        ///< decay constant (-7.5)
    double        cnmax,                     ///< squashing limit (4.4)
    double        threshold_sq);             ///< distance cutoff squared (Bohr²)

// ============================================================================
// DC6DCN per-pair kernel (Phase 2 GPU optimization)
// Claude Generated (March 2026): Compute dc6/dcn directly per dispersion pair,
// eliminating O(N²) CPU matrix construction.
// ============================================================================

/// Compute dC6(i,j)/dCN(i) and dC6(i,j)/dCN(j) for each dispersion pair.
/// Formula: dc6dcn(i,j) = Σ_{ri,rj} dgw(i,ri) * gw(j,rj) * C6_ref(Zi,Zj,ri,rj)
/// Thread layout: 1 thread per dispersion pair.
/// Reference: d4param_generator.cpp:computeDC6DCN(), Fortran gfnff_gdisp0.f90:262-305
__global__ GFNFF_KERNEL_BOUNDS void k_dc6dcn_per_pair(
    int n_pairs,
    const int*    __restrict__ idx_i,          ///< [n] pair atom i indices
    const int*    __restrict__ idx_j,          ///< [n] pair atom j indices
    const int*    __restrict__ atom_types,     ///< [N] atomic numbers (1-based)
    const double* __restrict__ gw,             ///< [N * MAX_REF] Gaussian weights (padded)
    const double* __restrict__ dgw,            ///< [N * MAX_REF] weight derivatives
    const double* __restrict__ c6_flat,        ///< [MAX_ELEM² * MAX_REF²] C6 reference table
    double*       __restrict__ dc6dcn_ij,      ///< [n] output: dC6(i,j)/dCN(i)
    double*       __restrict__ dc6dcn_ji,      ///< [n] output: dC6(i,j)/dCN(j)
    double*       __restrict__ c6_out          ///< [n] output: C6(i,j) at the current CN, or nullptr
    // refn read from d_refn_const (constant memory, uploaded via upload_refn_const)
    // Claude Generated (Sep 2026): c6_out = sum gw_i gw_j C6ref — the per-step C6 refresh
    // (the CPU 'Stale-CN fix B' block in GFNFF prepareCNAndEEQ); nullptr keeps the stored C6 (dispersion_c6_update=false).
);

// ============================================================================
// GPU dlogdcn computation (Apr 2026)
// Compute logistic squashing derivative directly on GPU after k_cn_compute.
// dlogdcn[i] = exp(cnmax) / (exp(cnmax) + exp(cn_raw[i]))
// Eliminates CPU loop + H2D upload in gfnff_gpu_method.cpp.
// ============================================================================

__global__ GFNFF_KERNEL_BOUNDS void k_dlogdcn(
    int natoms,
    const double* __restrict__ cn_raw,  ///< [N] raw CN values (erf sum)
    double*       __restrict__ dlogdcn, ///< [N] output: logistic derivative
    double        exp_cnmax             ///< pre-computed exp(cnmax)
);

// ============================================================================
// GPU Gaussian weight computation (Phase 6: March 2026)
// Claude Generated: Compute gw and dgw/dCN on GPU, eliminating CPU computation
// + flatten + H2D upload.
// ============================================================================

/// Compute normalized Gaussian weights and their CN-derivatives per atom.
/// gw(ref) = exp(-wf*(CN-CN_ref)^2) / norm,  dgw/dCN via quotient rule.
/// Thread layout: 1 thread per atom, each loops over MAX_REF references.
/// Reference: d4param_generator.cpp:precomputeGaussianWeights() + computeGaussianWeightDerivatives()
__global__ GFNFF_KERNEL_BOUNDS void k_gaussian_weights(
    int natoms,
    const double* __restrict__ cn,           ///< [N] coordination numbers
    const int*    __restrict__ atom_types,   ///< [N] atomic numbers (1-based)
    double*       __restrict__ gw,           ///< [N * MAX_REF] output: normalized weights
    double*       __restrict__ dgw           ///< [N * MAX_REF] output: weight derivatives
    // refcn and refn read from d_refcn_const/d_refn_const (constant memory)
);

// ============================================================================
// Utility: zero device array
// ============================================================================
__global__ void k_zero_double(double* arr, int n);

// ============================================================================
// GPU topology displacement check (flag-based, March 2026)
// ============================================================================
__global__ void k_check_displacement(
    int N,
    const double* __restrict__ cx,           ///< [N] current x-coordinates (SoA)
    const double* __restrict__ cy,           ///< [N] current y-coordinates (SoA)
    const double* __restrict__ cz,           ///< [N] current z-coordinates (SoA)
    const double* __restrict__ rx,           ///< [N] reference x-coordinates (SoA)
    const double* __restrict__ ry,           ///< [N] reference y-coordinates (SoA)
    const double* __restrict__ rz,           ///< [N] reference z-coordinates (SoA)
    double        threshold_sq,
    int*          exceeded_flag);

// ============================================================================
// Upload covalent radii table to GPU constant memory
// ============================================================================
void upload_rcov_d3(const double* rcov, int n);
/// Claude Generated (Nov 2026, S1): cell (column-major, Bohr), its inverse and the PBC flag into the constant symbols
/// d_lattice / d_lattice_inv / d_has_pbc of gfnff_kernels.cu; returns the CUDA status of the copies.
cudaError_t gfnffUploadCell(const double* lattice_9, const double* lattice_inv_9, int has_pbc);
/// Far-field shortcut of the Coulomb kernels on (36) or off (never), `-gfnff.farfield_shortcut` (Dec 19, 2026).
cudaError_t gfnffSetFarfield(bool on);

// ============================================================================
// Upload covalent radii table for HB/XB vdW radii to GPU constant memory
// ============================================================================
void upload_covalent_radii(const double* radii, int n);

// ============================================================================
// Upload D4 reference CN and nref tables to GPU constant memory (once at init)
// Claude Generated (March 2026): Phase 8 — constant memory broadcast for refcn/refn
// ============================================================================
void upload_refcn_const(const double* data, int n);
void upload_refn_const(const int* data, int n);

/// Exclusive prefix sum of n ints on the device (Claude Generated, Oct 2026).
void exclusive_scan_int(const int* in, int* out, int n, cudaStream_t stream);

/// Inclusive prefix sum of the per-pair work estimate of the dispersion list (multi-GPU split),
/// out[n] on the current device; needs upload_refn_const() on this device. Claude Generated (Oct 2026).
void disp_pair_cost_scan(int n, const int* idx_i, const int* idx_j, const int* atom_types,
                         long long* out, cudaStream_t stream);

// ============================================================================
// GPU CN pair list generation (Apr 2026)
// Two-pass kernels: count valid pairs, then write (i, j, rcov_sum).
// Replaces the former host O(N^2) CN pair loop.
// ============================================================================

__global__ GFNFF_KERNEL_BOUNDS void k_generate_cn_pairs_count(
    int N,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const int*    __restrict__ atom_types,
    double        cutoff_factor,
    double        extra_bohr,
    int*          d_count);   ///< [N] per-row counts (zeroed before)

double gfnff_cn_rcov_max(const int* types, int N);   ///< largest scaled D3 covalent radius of the elements present
__global__ void k_generate_cn_pairs_cells(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_factor, double extra_bohr,
    double Lx, double Ly, double Lz, int3 nc, const int* __restrict__ cell_start, const int* __restrict__ atoms,
    int* d_counter, int* idx_i, int* idx_j, double* rcov_sum);
__global__ GFNFF_KERNEL_BOUNDS void k_generate_cn_pairs_write(
    int N,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const int*    __restrict__ atom_types,
    double        cutoff_factor,
    double        extra_bohr,
    int*          d_counter,
    int*          idx_i,
    int*          idx_j,
    double*       rcov_sum);

// ============================================================================
// WP-A (Jun 2026): on-device D4 dispersion pair-list build.
// Two-pass enumeration (count + build) mirroring the CN pair list, plus the
// per-pair static data (C6 contraction + r4r2ij + R0² + zetac6) so the host
// O(N²) GenerateDispersionPairsNative loop + the per-build H2D upload are not
// needed when -gfnff.gpu_disp_pairs_on_device is on. Reference (bit-identical
// target): d4param_generator.cpp:GenerateDispersionPairsNative (line 1789).
// ============================================================================

/// Pass 1: count i<j pairs with r² ≤ cutoff_sq and valid elements (1..118).
__global__ GFNFF_KERNEL_BOUNDS void k_disp_pairs_count(
    int N,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const int*    __restrict__ atom_types,
    double        cutoff_sq,
    int*          d_count);

/// Pass 2: write idx_i/idx_j + per-pair static data for each surviving pair.
/// C6 = Σ_{ri,rj} gw_i·gw_j·c6ref (CN-only weighting, == getChargeWeightedC6);
/// r4r2ij = 3·sqrtZr4r2_i·sqrtZr4r2_j; r0_sq = (a1·√r4r2ij + a2)²;
/// zetac6 = zetaChargeScale(Zi,q_i)·zetaChargeScale(Zj,q_j); r_cut = 50.
__global__ GFNFF_KERNEL_BOUNDS void k_disp_pairs_build(
    int N,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const int*    __restrict__ atom_types,
    double        cutoff_sq,
    const double* __restrict__ gw,          ///< [N*MAX_REF] device Gaussian weights
    const double* __restrict__ c6_flat,     ///< C6 reference table
    const double* __restrict__ sqrtzr4r2,   ///< [118] sqrt(Z·r4/r2) per element
    const double* __restrict__ topo_q,      ///< [N] Phase-1 topology charges
    const double* __restrict__ zeta_zeff,   ///< [86] zeta zeff per element
    const double* __restrict__ zeta_c,      ///< [86] zeta c per element
    double        a1,
    double        a2,
    double        r_cut_eval,             ///< per-pair evaluation radius written to out_rcut (S1: dispersionRadiiBohr().eval)
    const int*    __restrict__ row_off,   ///< [N] exclusive scan of the per-row counts of pass 1
    int*          d_counter,              ///< [N] per-row fill counters (zeroed)
    int*          out_i,
    int*          out_j,
    double*       out_C6,
    double*       out_r4r2,
    double*       out_r0sq,
    double*       out_zeta,
    double*       out_rcut
    // refn read from d_refn_const (constant memory)
);

/// L1 (Nov 2026): ordered D4 pair build, one block of 256 threads per row (gfnff_kernels.cu): row counts without
/// atomics, then the pairs in (i, j) order by a block prefix sum; same pair set and values as the two kernels above.
__global__ __launch_bounds__(256) void k_disp_rows_count(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, int* __restrict__ row_count);
__global__ __launch_bounds__(256) void k_disp_rows_build(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq,
    const double* __restrict__ gw, const double* __restrict__ c6_flat, const double* __restrict__ sqrtzr4r2,
    const double* __restrict__ zeta_atom,
    double a1, double a2, double r_cut_eval, const int* __restrict__ row_off,
    int* out_i, int* out_j, double* out_C6, double* out_r4r2, double* out_r0sq, double* out_zeta, double* out_rcut);
/// L1: per-atom zetaChargeScale of the D4 pairs (the factors k_disp_pairs_build computes per pair).
__global__ void k_disp_atom_zeta(int N, const int* __restrict__ atom_types, const double* __restrict__ topo_q,
    const double* __restrict__ zeta_zeff, const double* __restrict__ zeta_c, double* __restrict__ zeta_atom);

/// GA2 (Dec 2026, Claude Generated): compact device D4 list, (i, j) only (gfnff_kernels.cu, section GA2).
/// r4r2ij / R0^2 per ordered element-type pair [nt * nt] with the statements of k_disp_rows_build.
void launch_disp_type_pair_tables(cudaStream_t s, int nt, const int* type_z, const double* sqrtzr4r2, double a1,
                                  double a2, double* r4r2_tab, double* r0sq_tab);
/// k_disp_rows_build writing only (i, j): same pair test and order (row offsets from k_disp_rows_count).
void launch_disp_rows_build_idx(cudaStream_t s, int N, const double* cx, const double* cy, const double* cz,
                                const int* atom_types, double cutoff_sq, const int* row_off, int* out_i, int* out_j);
/// Full-list columns of pairs [0, n) from the compact data; C6 from gw with the build statements; null outputs skipped.
void launch_disp_compact_expand(cudaStream_t s, int n, const int* idx_i, const int* idx_j, const int* atom_types,
                                const int* atype_idx, int nt, const double* r4r2_tab, const double* r0sq_tab,
                                const double* zeta_atom, double r_cut, const double* gw, const double* c6_flat,
                                double* out_C6, double* out_r4r2, double* out_r0sq, double* out_zeta, double* out_rcut);
/// k_dispersion on the compact list (C6, dC6/dCN from the partner tables A/W of this step, fused per pair).
/// Dec 17, 2026: one warp per list row, see k_dispersion_compact_rows
void launch_dispersion_compact_rows(cudaStream_t s, int N, const int* row_off, bool fp32, bool gradient, int n, const int* idx_i,
                               const int* idx_j, const int* atom_types, const int* atype_idx, int nt, const double* gw,
                               const double* dgw, const double* A, const double* W, const double* r4r2_tab,
                               const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx,
                               const double* cy, const double* cz, double* dEdcn, double* grad, double* energy);
void launch_dispersion_compact(cudaStream_t s, int grid, int block, bool gradient, int n, const int* idx_i,
                               const int* idx_j, const int* atom_types, const int* atype_idx, int nt, const double* gw,
                               const double* dgw, const double* A, const double* W, const double* r4r2_tab,
                               const double* r0sq_tab, const double* zeta_atom, double r_cut, const double* cx,
                               const double* cy, const double* cz, double* dEdcn, double* grad, double* energy);

/// Tabulated replacement of k_dc6dcn_per_pair (Claude Generated, Oct 2026): builds the per-atom partner tables A, W
/// ([N * nt * D4_MAX_REF] each) from gw, then the pair kernel. nt = number of distinct elements, type_z[t] their
/// atomic numbers, atype_idx[a] the type index of atom a. Same outputs as k_dc6dcn_per_pair.
void launch_dc6dcn_tabulated(cudaStream_t s, int N, int nt, int n_pairs, const int* idx_i, const int* idx_j,
                             const int* atom_types, const int* atype_idx, const int* type_z,
                             const double* gw, const double* dgw, const double* c6_flat, double* A, double* W,
                             double* dc6ij, double* dc6ji, double* c6_out, int block);

// ============================================================================
// Non-bonded repulsion pair list on the device (Claude Generated, Oct 2026)
// Two-pass (count per row i, build) like the D4 list. Pair term and exclusions as in
// GFNFF::generateRepulsionPairsNative() / make_nb_rep(): alpha = sqrt(dum_i dum_j) * ff,
// repab = repz_i repz_j * repscaln. Pairs between the kernel cutoff and the Verlet build radius
// are stored; the repulsion kernel skips them through r_cut.
// ============================================================================
struct RepDevTables {
    const int*       valid;       ///< [N]
    const int*       metal;       ///< [N]
    const double*    dum;         ///< [N]
    const double*    repz;        ///< [N]
    const long long* bond_keys;   ///< sorted, n_bond_keys entries
    int              n_bond_keys;
    const long long* hh_keys;     ///< sorted, n_hh_keys entries
    const int*       hh_dist;     ///< 2 or 3 per hh key
    int              n_hh_keys;
    double           repscaln, hhfac, hh13, hh14;
    double           r_cut;
};

__global__ GFNFF_KERNEL_BOUNDS void k_rep_pairs_count(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double cutoff_sq, RepDevTables t, int* d_count);

__global__ GFNFF_KERNEL_BOUNDS void k_rep_pairs_build(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, RepDevTables t,
    const int* __restrict__ row_off, int* d_counter,
    int* out_i, int* out_j, double* out_alpha, double* out_repab, double* out_rcut);
/// L1 (Nov 2026): ordered repulsion pair build with a cell, one block of 256 threads per row (gfnff_kernels.cu).
/// k_rep_rows_count / _build over a cell list; out_i == nullptr: count pass - Claude Generated (Dec 2026)
__global__ void k_rep_pairs_cells(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, RepDevTables t,
    double Lx, double Ly, double Lz, int3 nc, const int* __restrict__ cell_start, const int* __restrict__ atoms,
    int* __restrict__ row_count, const int* __restrict__ row_off,
    int* out_i, int* out_j, double* out_alpha, double* out_repab, double* out_rcut);
__global__ __launch_bounds__(256) void k_rep_rows_count(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    double cutoff_sq, RepDevTables t, int* __restrict__ row_count);
__global__ __launch_bounds__(256) void k_rep_rows_build(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const int* __restrict__ atom_types, double cutoff_sq, RepDevTables t, const int* __restrict__ row_off,
    int* out_i, int* out_j, double* out_alpha, double* out_repab, double* out_rcut);

// ============================================================================
// GPU HB CN per-bond computation (Apr 2026)
// Replaces CPU HB CN loop in gfnff_gpu_method.cpp.
// ============================================================================

/// 1 thread = 1 (H,B) pair. Atomically accumulates into per-H buffer.
__global__ GFNFF_KERNEL_BOUNDS void k_hb_cn_per_atom(
    int n_pairs,
    const int*    __restrict__ idx_H,
    const int*    __restrict__ idx_B,
    const double* __restrict__ rcov_sum,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    double*       __restrict__ hb_cn_per_atom, // [N] zeroed before launch
    double        kn,                          // 27.5
    double        thr_sq);                     // 900.0

/// 1 thread = 1 bond. Reads hb_H_atom from BondSoA and scatters per-H CN into hb_cn_H.
__global__ GFNFF_KERNEL_BOUNDS void k_hb_cn_map_to_bonds(
    int nb,
    const int*    __restrict__ nr_hb,
    const int*    __restrict__ hb_H_atom,
    const double* __restrict__ hb_cn_per_atom,
    double*       __restrict__ hb_cn_H);       // [nb] output, BondSoA buffer

// ============================================================================
// GPU EEQ Schur complement (Apr 2026)
// Replaces CPU Schur loop after Cholesky solve in gfnff_gpu_method.cpp.
// For nfrag == 1 only (common case). nfrag > 1 falls back to CPU path.
// ============================================================================

// Fixed-point scales of the order-independent accumulators (gfnff_kernels.cu, fix_add): CN-like quantities are
// small (< 64) and get 2^-56, forces and their chain-rule inputs 2^-52 (range +-2048 Eh/Bohr).
constexpr double GFNFF_FIX_CN = 72057594037927936.0;          // 2^56
// Energy slots: 2^48 (resolution 3.6e-15 Eh per thread/atom contribution, range +-32768 Eh per term); the dispersion
// slot sums one rounded value per pair and uses 2^52 (range +-2048 Eh).
constexpr double GFNFF_FIX_ENERGY = 281474976710656.0;        // 2^48
constexpr double GFNFF_FIX_ENERGY_DISP = 4503599627370496.0;  // 2^52
constexpr double GFNFF_FIX_FORCE = 4503599627370496.0;        // 2^52
__global__ void k_fix_to_double(int n, double* __restrict__ buf, double inv_scale);
__global__ void k_fix_copy(int n, const double* __restrict__ src, double* __restrict__ dst, double inv_scale);
__global__ void k_eeq_reduce_sums_det(int N, const double* __restrict__ d_rhs, double* __restrict__ d_sums);
__global__ void k_frag_sum_csr(int nfrag, const double* __restrict__ v, const int* __restrict__ off,
                               const int* __restrict__ idx, double* __restrict__ out);
__global__ void k_frag_sum_warp(int nfrag, const double* __restrict__ v, const int* __restrict__ off,
                                const int* __restrict__ idx, double* __restrict__ out);
__global__ void k_eeq_reduce_fragment_sums_csr(int N, int nfrag, const double* __restrict__ d_rhs,
                                               const int* __restrict__ off, const int* __restrict__ idx,
                                               double* __restrict__ d_Cz1, double* __restrict__ d_S);

/// Block-reduce S = sum(Z2_col0) and Cz1 = sum(z1) on GPU.
/// Launch with 1 block. Shared mem: 2 * blockSize * sizeof(double).
/// Writes 2 scalars to d_sums[0] = Cz1, d_sums[1] = S.
__global__ void k_eeq_reduce_sums(
    int N,
    const double* __restrict__ d_rhs,  ///< [N * nrhs] column-major, nrhs >= 2
    double*       __restrict__ d_sums); ///< [2] output: [Cz1, S]

/// Element-wise Schur complement for nfrag == 1.
/// charges[i] = z1[i] - Z2[i] * lambda
__global__ void k_eeq_schur_nfrag1(
    int N,
    const double* __restrict__ d_rhs,   ///< [N * 2] column-major: col0=z1, col1=Z2
    double        lambda,
    double*       __restrict__ charges); ///< [N] output

// ============================================================================
// WP7-A: General Schur complement for nfrag > 1 (May 2026)
// Replaces CPU Schur loop in gfnff_gpu_method.cpp for multi-fragment systems.
// k_eeq_reduce_fragment_sums: Cz1[f] = Σ_{i∈frag_f} z1[i],
//                             S[f,g] = Σ_{i∈frag_f} Z2[i,g]
// k_eeq_schur_general:        q[i] = z1[i] - Σ_g Z2[i,g] * λ[g]
// ============================================================================

/// Block-reduce per-fragment sums of z1 (column 0) and Z2[:,g] (columns 1..nfrag).
/// Each block reduces a tile of atoms in shared memory, then atomicAdd's
/// (nfrag + 1) values into d_Cz1[atom_frag[i]] and d_S[atom_frag[i]*nfrag + g].
/// Caller must zero d_Cz1 and d_S before launch (cudaMemsetAsync).
__global__ void k_eeq_reduce_fragment_sums(
    int N,
    int nfrag,
    const double* __restrict__ d_rhs,        ///< [N*(nfrag+1)] column-major
    const int*    __restrict__ d_atom_frag,  ///< [N] 0-indexed fragment id per atom
    double*       __restrict__ d_Cz1,        ///< [nfrag] output: per-fragment Σ z1
    double*       __restrict__ d_S);         ///< [nfrag*nfrag] row-major: S[f*nfrag+g]

/// Element-wise Schur apply for nfrag > 1.
/// charges[i] = z1[i] - Σ_{g=0..nfrag-1} Z2[i,g] * lambda[g]
__global__ void k_eeq_schur_general(
    int N,
    int nfrag,
    const double* __restrict__ d_rhs,        ///< [N*(nfrag+1)] column-major
    const double* __restrict__ d_lambda,     ///< [nfrag] Lagrange multipliers
    double*       __restrict__ charges);     ///< [N] output (in-place on d_rhs[0..N-1] OK)

// ============================================================================
// WP7-C: GPU PCG kernels (May 2026)
// 1-thread-per-atom helpers used by EEQSolverGPU::solveSinglePCG.
// Matvec / dot / axpy go via cuBLAS (cublasDsymv / Ddot / Daxpy).
// ============================================================================

/// Extract A's diagonal and invert it: M_inv[i] = 1/A[i,i].
/// A is column-major N×N (k_eeq_build_matrix output, both triangles filled).
__global__ void k_pcg_extract_diag_inv(
    int N,
    const double* __restrict__ d_A,
    double*       __restrict__ d_M_inv);

/// Compute initial residual r = b − A·x.
/// d_Ax must hold A·x (precomputed via cublasDsymv).
__global__ void k_pcg_init_residual(
    int N,
    const double* __restrict__ d_b,
    const double* __restrict__ d_Ax,
    double*       __restrict__ d_r);

/// Apply Jacobi preconditioner: z = M_inv ⊙ r (elementwise multiply).
__global__ void k_pcg_apply_precond(
    int N,
    const double* __restrict__ d_M_inv,
    const double* __restrict__ d_r,
    double*       __restrict__ d_z);

/// PCG direction update: p_out = z + β·p_in. Single fused kernel.
__global__ void k_pcg_dir_update(
    int N,
    const double* __restrict__ d_z,
    double        beta,
    const double* __restrict__ d_p_in,
    double*       __restrict__ d_p_out);

// ============================================================================
// WP7-D: GPU block-Jacobi preconditioner for the PCG (Jun 2026)
// Port of the CPU EEQSolver::BlockJacobiPC (per-fragment exact inverse). Replaces
// the diagonal Jacobi z = M_inv⊙r with z = blockdiag(A_ff^-1)·r for nfrag>=2,
// cutting PCG iterations from ~30-100 to ~2-5 on many-fragment (solvent) systems.
// Reference: eeq_solver.cpp BlockJacobiPC::apply / buildBlockJacobi.
// ============================================================================

/// Symmetrize each per-fragment block in place (mirror lower → upper triangle).
/// cusolverDnDpotri(LOWER) leaves the upper triangle untouched; the block-Jacobi
/// apply does a full GEMV, so the upper triangle must be filled. One block / fragment.
__global__ void k_eeq_symmetrize_blocks(
    int           nfrag,
    double*       __restrict__ d_A_blocks,    ///< [sum N_f²] explicit inverses, column-major per block
    const int*    __restrict__ frag_sizes,    ///< [nfrag] N_f
    const int*    __restrict__ frag_offsets_A);///< [nfrag] start of fragment f's N_f² block

/// Apply the block-Jacobi preconditioner: z = blockdiag(A_ff^-1)·r.
/// One thread-block per fragment; r/z stay in global atom order, gather/scatter via
/// frag_atom_map. d_Ainv_blocks holds the (symmetric) per-fragment inverse blocks.
/// Dynamic shared memory: m_max_frag_N doubles (staged r_f).
__global__ void k_eeq_block_jacobi_apply(
    int           nfrag,
    const double* __restrict__ d_Ainv_blocks, ///< [sum N_f²] symmetric inverses, column-major per block
    const int*    __restrict__ frag_sizes,    ///< [nfrag] N_f
    const int*    __restrict__ frag_offsets_A,///< [nfrag] start of fragment f's N_f² block
    const int*    __restrict__ frag_atom_offsets,///< [nfrag+1] sorted-position start per fragment
    const int*    __restrict__ frag_atom_map, ///< [N] sorted-position → global atom index
    const double* __restrict__ d_r,           ///< [N] residual (global order)
    double*       __restrict__ d_z);          ///< [N] preconditioned residual (global order)

// ── WP7-E: GPU projected PCG (Sep 2026) ──────────────────────────────────────
// Single-solve port of the CPU EEQSolver::solveWithProjectedPCG: the PCG runs
// directly in the constraint tangent space (Σ_{i∈frag} v_i = 0), avoiding the
// (nfrag+1)-separate-solves + CPU-Schur-reduction pattern of WP7-C above.

/// Sum a vector by fragment: frag_sum[f] = Σ_{i∈frag_f} v[i]. Caller must zero frag_sum first.
__global__ void k_frag_sum(
    int N,
    const double* __restrict__ v,
    const int*    __restrict__ atom_frag,
    double*       __restrict__ frag_sum);

/// Scatter a per-fragment delta back onto every atom of that fragment: v[i] += frag_delta[atom_frag[i]].
__global__ void k_frag_scatter_add(
    int N,
    double*       __restrict__ v,
    const int*    __restrict__ atom_frag,
    const double* __restrict__ frag_delta);

/// Projection delta (subtract the per-fragment mean): frag_delta[f] = -frag_sum[f] * inv_frag_atoms[f].
__global__ void k_frag_project_delta(
    int nfrag,
    const double* __restrict__ frag_sum,
    const double* __restrict__ inv_frag_atoms,
    double*       __restrict__ frag_delta);

/// Feasibility-shift delta: frag_delta[f] = (rhs_constraints[f] - frag_sum[f]) * inv_frag_atoms[f].
__global__ void k_frag_feasibility_delta(
    int nfrag,
    const double* __restrict__ frag_sum,
    const double* __restrict__ rhs_constraints,
    const double* __restrict__ inv_frag_atoms,
    double*       __restrict__ frag_delta);

/// M-weighted preconditioner correction (in-place): z[i] -= Minv[i]*frag_sum[frag[i]]/frag_sM[frag[i]],
/// so that C·z = 0 (mirrors CPU EEQSolver::solveWithProjectedPCG's precondition() lambda).
__global__ void k_frag_precond_correct(
    int N,
    const double* __restrict__ Minv,
    const int*    __restrict__ atom_frag,
    const double* __restrict__ frag_sum,
    const double* __restrict__ frag_sM,
    double*       __restrict__ z);

// ============================================================================
// WP2: GPU-side EEQ RHS construction
// ============================================================================

/// Build EEQ RHS vector on GPU: rhs[i] = chi_corr[i] + cnf[i]*sqrt(max(cn[i],0))
/// Launch after k_cn_compute on same stream — eliminates finalizeCNForCPU() sync
/// for the EEQ RHS. chi_corr and cnf are topology-constant (upload once per topo).
/// Reference: gfnff_method.cpp prepareEEQParametersForGPU lines 1029-1037
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_build_eeq_rhs(
    int N,
    const double* __restrict__ d_cn,       ///< [N] log-transformed CN (d_cn_final)
    const double* __restrict__ d_chi_corr, ///< [N] -chi+dxi+amide_corr (topology-const)
    const double* __restrict__ d_cnf,      ///< [N] cnf_eeq per atom (topology-const)
    double*       __restrict__ d_rhs       ///< [N] output RHS
);

// ============================================================================
// WP5-C: GPU-side D4 dc6dcn skip check
// ============================================================================

/// Stage 1: per-block max reduction of |cn_cur - cn_ref| → d_block_max[]
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_check_dc6dcn_skip(
    int N,
    const double* __restrict__ cn_cur,
    const double* __restrict__ cn_ref,
    double* __restrict__ d_block_max);

/// Stage 2: single-block reduction of d_block_max[] → skip_flag (0 or 1)
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_check_dc6dcn_skip_final(
    int n_blocks,
    const double* __restrict__ d_block_max,
    double abs_threshold,
    int* __restrict__ skip_flag);

// ============================================================================
// WP3: Pair-list-based CN computation — O(N²) → O(n_pairs)
// ============================================================================

/// Compute raw GFN-FF CN from pre-built pair list: 1 thread per (i,j) pair.
/// atomicAdd into d_cn_raw[i] and d_cn_raw[j] — caller must zero d_cn_raw first.
/// Uses same erf formula as k_cn_compute: contrib = 0.5*(1+erf(kn*(r/rcov-1))).
/// Reuses CN pair list from generateCNPairListOnGPU() (built once per topology).
/// Reference: gfnff_cn.f90:66-126
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_cn_compute_pairs(
    int           n_pairs,
    const int*    __restrict__ idx_i,    ///< [n_pairs] atom i index
    const int*    __restrict__ idx_j,    ///< [n_pairs] atom j index
    const double* __restrict__ rcov_sum, ///< [n_pairs] sum of 4/3-scaled covalent radii
    const double* __restrict__ cx,       ///< [N] x-coordinates (Bohr, SoA)
    const double* __restrict__ cy,       ///< [N] y-coordinates (Bohr, SoA)
    const double* __restrict__ cz,       ///< [N] z-coordinates (Bohr, SoA)
    double*       __restrict__ cn_raw,   ///< [N] output: erf sum (atomicAdd, zero before)
    double        kn,                    ///< CN decay constant (-7.5)
    double        r2_max                 ///< A16: pairs with r^2 > r2_max skipped (cnCutoffR2Max)
);

/// Apply log squashing transform from cn_raw to cn_final: 1 thread per atom.
/// cn_final[i] = log(1+exp(cnmax)) - log(1+exp(cnmax-cn_raw[i]))
/// Called after k_cn_compute_pairs; replaces the embedded transform in k_cn_compute.
/// Reference: gfnff_cn.f90:93-96
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_logcn(
    int natoms,
    const double* __restrict__ cn_raw,   ///< [N] raw erf-sum CN
    double*       __restrict__ cn_final, ///< [N] output: log-squashed CN
    double        cnmax                  ///< squashing limit (4.4)
);

// ============================================================================
// WP6: Batched per-fragment EEQ kernels (nfrag > 1)
// Claude Generated (May 2026): Independent N_f×N_f Coulomb blocks per fragment.
// Cross-fragment Coulomb set to zero (valid for well-separated fragments in MD).
// ============================================================================

/**
 * @brief Build independent per-fragment N_f×N_f Coulomb blocks for batched EEQ.
 *
 * 1 thread per lower-triangle element across ALL fragments (packed).
 * total_pairs = sum_f N_f*(N_f+1)/2 total threads.
 * Thread maps to (fragment_f, local_i, local_j) via binary search on frag_offsets_pair.
 * Writes column-major block into d_A_blocks[frag_offsets_A[f] + local_j*N_f + local_i].
 *
 * Reference: same erf(gamma*r)/r formula as k_eeq_build_matrix, intra-fragment only.
 */
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_eeq_build_fragment_matrices(
    int           total_pairs,               ///< sum_f N_f*(N_f+1)/2
    const double* __restrict__ cx,           ///< [N] x-coordinates (Bohr, SoA, global order)
    const double* __restrict__ cy,           ///< [N] y-coordinates
    const double* __restrict__ cz,           ///< [N] z-coordinates
    const double* __restrict__ alpha,        ///< [N] alpha² per atom (global order)
    const double* __restrict__ gam,          ///< [N] gam_corrected per atom (global order)
    const int*    __restrict__ frag_sizes,       ///< [nfrag] N_f per fragment
    const int*    __restrict__ frag_offsets_A,   ///< [nfrag] start in d_A_blocks
    const int*    __restrict__ frag_offsets_pair,///< [nfrag+1] prefix sum N_f*(N_f+1)/2
    const int*    __restrict__ frag_atom_offsets,///< [nfrag+1] prefix sum N_f (atom start)
    const int*    __restrict__ frag_atom_map,    ///< [N] sorted-position → global atom index
    double*       __restrict__ d_A_blocks,       ///< [sum N_f²] output, column-major per block
    int           nfrag,
    double        cutoff_sq                      ///< distance cutoff² (0 = no cutoff)
);

/**
 * @brief Gather per-atom RHS (b_atoms) from global order into per-fragment RHS blocks.
 *
 * 1 thread per sorted atom position k (0..N-1).
 * Reads d_rhs_global[frag_atom_map[k]] and writes to d_rhs_blocks col0.
 * Col1 (constraint = all-ones per fragment) is pre-filled at uploadFragmentTopology.
 */
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_eeq_gather_rhs_fragments(
    int           N,
    const double* __restrict__ d_rhs_global,      ///< [N] from k_build_eeq_rhs (global order)
    const int*    __restrict__ frag_atom_map,      ///< [N] sorted-position → global index
    const int*    __restrict__ frag_atom_offsets,  ///< [nfrag+1] prefix sum N_f
    const int*    __restrict__ frag_offsets_rhs,   ///< [nfrag] start in d_rhs_blocks
    const int*    __restrict__ frag_sizes,         ///< [nfrag] N_f per fragment
    double*       __restrict__ d_rhs_blocks,       ///< [sum N_f*2] col0 written here
    int           nfrag
);


// ============================================================================
// Device-side H-bond detection (Claude Generated, Oct 2026; -gfnff.gpu_hb_detect_on_device)
// Port of the cell-list branch of GFNFF::detectHydrogenBondsNative(): same (A, H, B) triples, A < B
// by atom index for case 1 (the host orientation follows its cell order, the energy is symmetric).
// ============================================================================

/// Pass 1: one thread per atom pair i < j; the pairs that can be an AB pair (both atoms ab_ok, r^2 <= thr1,
/// basicity x acidity criterion) are appended to ab_i / ab_j at positions from d_counter (>= cap: counted only).
__global__ GFNFF_KERNEL_BOUNDS void k_hb_ab_pairs(
    int N,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const double* __restrict__ bas,
    const double* __restrict__ aci,
    const char*   __restrict__ ab_ok,
    double        thr1,
    int           cap,
    int*          d_counter,
    int*          ab_i,
    int*          ab_j);

/// double -> float copies of the coordinates for the pre-filter of k_hb_detect.
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_hb_to_float(
    int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    float* fx, float* fy, float* fz);

/// Pass 2: one warp per AB pair. Lane 0 emits the case 2/3/4 entries (hydrogen bonded to the donor); the lanes
/// split the HB hydrogens for the case 1 entries (hydrogen bonded to neither, strength test of
/// estimateHBStrengthCase1()). Entries go to key/ct/par at positions from d_counter (>= cap: counted only).
__global__ GFNFF_KERNEL_BOUNDS void k_hb_detect(
    int n_ab,
    const int*    __restrict__ ab_i,
    const int*    __restrict__ ab_j,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const float*  __restrict__ fx,     ///< float copies of the coordinates (pre-filter only)
    const float*  __restrict__ fy,
    const float*  __restrict__ fz,
    int           N,
    const int*    __restrict__ Z,
    const double* __restrict__ bas,
    const double* __restrict__ aci,
    const double* __restrict__ q,
    const int*    __restrict__ hyd_list,   ///< HB hydrogens
    int           n_hyd,
    const int*    __restrict__ bond_off,
    const int*    __restrict__ bond_idx,
    const int*    __restrict__ hyd_off,
    const int*    __restrict__ hyd_idx,
    const int*    __restrict__ nbr_off,
    const int*    __restrict__ nbr_idx,
    double        thr1,
    double        thr2,
    double        min_pair_energy,
    int           cap,
    int*          d_counter,
    long long*    out_key,     ///< (A*N + H)*N + B
    int*          out_ct,      ///< case type 1..4
    int*          out_par);
/// L1 (Nov 2026): k_hb_detect with a float minimum-image pre-filter for a periodic cell; emits the same entries.
__global__ GFNFF_KERNEL_BOUNDS void k_hb_detect_pbc(
    int n_ab,
    const int*    __restrict__ ab_i,
    const int*    __restrict__ ab_j,
    const double* __restrict__ cx,
    const double* __restrict__ cy,
    const double* __restrict__ cz,
    const float*  __restrict__ fx,     ///< float copies of the coordinates (pre-filter only)
    const float*  __restrict__ fy,
    const float*  __restrict__ fz,
    int           N,
    const int*    __restrict__ Z,
    const double* __restrict__ bas,
    const double* __restrict__ aci,
    const double* __restrict__ q,
    const int*    __restrict__ hyd_list,   ///< HB hydrogens
    int           n_hyd,
    const int*    __restrict__ bond_off,
    const int*    __restrict__ bond_idx,
    const int*    __restrict__ hyd_off,
    const int*    __restrict__ hyd_idx,
    const int*    __restrict__ nbr_off,
    const int*    __restrict__ nbr_idx,
    double        thr1,
    double        thr2,
    double        min_pair_energy,
    int           cap,
    int*          d_counter,
    long long*    out_key,     ///< (A*N + H)*N + B
    int*          out_ct,      ///< case type 1..4
    int*          out_par,
    const int* __restrict__ hnb_off, const int* __restrict__ hnb_idx);
/// Dec 17, 2026: cell-list versions of k_hb_ab_pairs and k_hb_hnb (orthorhombic cell, >= 3 cells per axis).
__global__ void k_hb_cell_id(int n, const int* list, const double* cx, const double* cy, const double* cz,
    double Lx, double Ly, double Lz, int3 nc, int* cid, int* atom);
__global__ void k_hb_cell_start(int n, int ncell, const int* cid_sorted, int* start);
__global__ void k_hb_ab_pairs_cells(int N, const double* cx, const double* cy, const double* cz, const double* bas, const double* aci,
    const char* ab_ok, double thr1, double Lx, double Ly, double Lz, int3 nc, const int* cell_start, const int* atoms,
    int cap, int* d_counter, int* ab_i, int* ab_j);
__global__ void k_hb_hnb_cells(int N, const double* cx, const double* cy, const double* cz, const char* ab_ok, double thr2,
    double Lx, double Ly, double Lz, int3 nc, const int* cell_start, const int* atoms, int* count, const int* off, int* out);
/// Dec 23, 2026 (triclinic stage 6): FP32 pre-screen of the H-bond searches in a skewed cell. fx/fy/fz hold the wrapped
/// fractional coordinates (k_hb_to_frac_skew); d = A (ds - rint(ds)) in float; thr2_hi / thr1_hi carry the float error bound
/// (host: delta = sqrt(3) max_c sum_a |A_ca| 3e-7, thr_hi = thr + 8 delta sqrt(thr) + 1e-4 thr). Only rejects.
struct HbSkewF {
    float A[9];
    float thr2_hi;
};
__global__ void k_hb_to_frac_skew(int N, const double* cx, const double* cy, const double* cz, float* fx, float* fy, float* fz);
/// k_hb_detect_pbc for a skewed cell: the float pre-screen of HbSkewF before the double tests (same emitted set).
__global__ GFNFF_KERNEL_BOUNDS void k_hb_detect_skew(
    int n_ab, const int* __restrict__ ab_i, const int* __restrict__ ab_j,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const float* __restrict__ fx, const float* __restrict__ fy, const float* __restrict__ fz, int N,
    const int* __restrict__ Z, const double* __restrict__ bas, const double* __restrict__ aci,
    const double* __restrict__ q,
    const int* __restrict__ hyd_list, int n_hyd,
    const int* __restrict__ bond_off, const int* __restrict__ bond_idx,
    const int* __restrict__ hyd_off, const int* __restrict__ hyd_idx,
    const int* __restrict__ nbr_off, const int* __restrict__ nbr_idx,
    double thr1, double thr2, double min_pair_energy,
    int cap, int* d_counter, long long* out_key, int* out_ct, int* out_par,
    const int* __restrict__ hnb_off, const int* __restrict__ hnb_idx, HbSkewF skf);
/// Dec 23, 2026 (triclinic stage 6): the same searches for a skewed cell, bins in fractional coordinates of the reduced
/// cell (d_lattice_inv), nc = floor(width / edge) >= 3 per axis; hnb filter by the HbSkewF pre-screen (fx/fy/fz fractional).
__global__ void k_hb_cell_id_skew(int n, const int* list, const double* cx, const double* cy, const double* cz,
    int3 nc, int* cid, int* atom);
__global__ void k_hb_ab_pairs_cells_skew(int N, const double* cx, const double* cy, const double* cz, const double* bas,
    const double* aci, const char* ab_ok, double thr1, int3 nc, const int* cell_start, const int* atoms,
    int cap, int* d_counter, int* ab_i, int* ab_j);
__global__ void k_hb_hnb_cells_skew(int N, const double* cx, const double* cy, const double* cz, const float* fx, const float* fy,
    const float* fz, const char* ab_ok, HbSkewF skf, int3 nc, const int* cell_start, const int* atoms, int* count, const int* off, int* out);
/// L1 (Nov 2026): hydrogens near each AB atom (count pass with count != nullptr, then write pass at off).
__global__ void k_hb_hnb(int N, const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const char* __restrict__ ab_ok, const int* __restrict__ hyd_list, int n_hyd, double thr2,
    int* __restrict__ count, const int* __restrict__ off, int* __restrict__ out);    ///< acceptor parent (case 3) or -1

/// One thread per sorted entry: the 20 columns of HBondSoA except the packed neighbour arrays.
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_hb_fill_columns(
    int n, int N,
    const long long* __restrict__ key_sorted,
    const int*       __restrict__ perm,
    const int*       __restrict__ in_ct,
    const int*       __restrict__ in_par,
    const int*       __restrict__ Z,
    const double*    __restrict__ bas,
    const double*    __restrict__ aci,
    const double*    __restrict__ q,
    const double*    __restrict__ repz,   ///< [86]
    const int*       __restrict__ nbr_off,
    const int*       __restrict__ nbr_idx,
    int* idx_i, int* idx_j, int* idx_k, int* elem_A, int* elem_B,
    double* q_H, double* q_A, double* q_B,
    double* bas_A, double* bas_B, double* aci_A, double* aci_B,
    double* r_cut, int* case_type, int* acc_parent, double* repz_B,
    int* nbB_count, int* nbC_count);

/// One thread per entry: copy neighbors_B (case >= 2) and neighbors_C (case 3, parent neighbours except B).
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_hb_fill_neighbors(
    int n,
    const int* __restrict__ idx_k,
    const int* __restrict__ case_type,
    const int* __restrict__ acc_parent,
    const int* __restrict__ nbr_off,
    const int* __restrict__ nbr_idx,
    const int* __restrict__ nbB_offset,
    const int* __restrict__ nbC_offset,
    int* nbB_flat, int* nbC_flat);

// Claude Generated (Oct 2026): fixed-point range / finiteness flag of the order-independent accumulators
// (d_gfnff_fix_bad, gfnff_kernels.cu). Read-back queued on `stream` into a pinned int; reset after a bad step.
void gfnffFixBadReadAsync(int* h_pinned, cudaStream_t stream);

// Claude Generated (Nov 2026, S1): homogeneous long-range D4 tail (A3c) on the device, see gfnff_kernels.cu.
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_d4_tail_W(
    int N, int K, const int* __restrict__ slot_of_atom, const int* __restrict__ nref_slot,
    const double* __restrict__ zeta, const double* __restrict__ gw, double* __restrict__ W);
__global__ GFNFF_KERNEL_BOUNDS_LIGHT void k_d4_tail_atoms(
    int N, int K, const int* __restrict__ slot_of_atom, const int* __restrict__ slot_elem,
    const int* __restrict__ nref_slot, const double* __restrict__ sqz_slot, const double* __restrict__ zeta,
    const double* __restrict__ gw, const double* __restrict__ dgw, const double* __restrict__ c6_flat,
    const double* __restrict__ W, double pref6, double pref8, int want_grad,
    double* __restrict__ dEdcn, double* __restrict__ energy);
void gfnffFixBadReset();

#endif // USE_CUDA

// Claude Generated (Nov 2026, S1): launch wrappers of the PBC-templated kernels above (defined in gfnff_kernels.cu).
void launch_k_angles(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* ati, const int* atj, const int* atk, const double* fc, const double* theta0, const double* cx, const double* cy, const double* cz, const double* rcov_d3, double* grad, double* energy, double* vir);
void launch_k_dihedrals(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* idx_l, const int* ati, const int* atj, const int* atk, const int* atl, const double* V, const double* phi0, const double* n_period, const int* is_nci, const double* cx, const double* cy, const double* cz, const double* rcov_d3_unused, double* grad, double* energy, double* vir);
void launch_k_inversions(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* idx_l, const int* ati, const int* atj, const int* atk, const int* atl, const double* fc, const double* omega0, const double* C0, const double* C1, const double* C2, const int* potential_type, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* vir);
void launch_k_storsions(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* idx_l, const double* erefhalf, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* vir);
void launch_k_xbonds(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_X, const double* q_B, const double* acidity_X, const double* r_cut, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* vir);
void launch_k_hbonds(bool pbc, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_H, const double* q_A, const double* q_B, const double* basicity_A, const double* basicity_B, const double* acidity_A, const double* acidity_B, const double* r_cut, const int* case_type, const int* nb_B_offset, const int* nb_B_count, const int* nb_B_flat, const int* acceptor_parent, const int* nb_C_offset, const int* nb_C_count, const int* nb_C_flat, const double* repz_B, const double* cx, const double* cy, const double* cz, double* grad, double* energy, double* e_triple, double* vir);
void launch_k_batm(double* vir, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const double* zb3atm_i, const double* zb3atm_j, const double* zb3atm_k, const double* cx, const double* cy, const double* cz, const double* topo_charges, double* grad, double* energy);
// HB-X (Nov 2026): pressure crossing estimator of the HB/XB search radii (virial with a cell only)
void launch_k_hb_crossing(dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* case_type, const double* e_triple, const double* cx, const double* cy, const double* cz, double h0, double thr1, double thr2, double* vir_cross);
void launch_k_xb_crossing(dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* idx_k, const int* elem_A, const int* elem_B, const double* q_X, const double* q_B, const double* acidity_X, const double* r_cut, const double* cx, const double* cy, const double* cz, double h0, double thr_ab, double* vir_cross);
// revgfnff GPU hybrid M4 (Claude Generated, Nov 17, 2026): hb_coop_term and hb_qassist (gfnff_kernels.cu, contract there).
// Parameters as FFWorkspace::HBCoopParams / HBQAssistParams (Bohr, Eh); virial != nullptr launches the VIRIAL instantiation.
struct RevHBKernelParams {
    int coop_on = 0, q_on = 0;
    double k_seq = 0.0, k_dd = 0.0, k_aa = 0.0, kappa = 0.0, cos0 = 0.0, coop_beta = 0.0, coop_r0 = 0.0;
    double strength_power = 0.0, k_dd_q = 0.0;
    int coop_m = 1, q_m = 1;
    double q_alpha = 0.0, q_r0 = 0.0;
    double q_rsat = 0.0;  ///< hb_qassist_bounded (Nov 2026): 0 = unbounded radial factor
};
void launch_k_rev_hb_triples(double* virial_q, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* tA, const int* tH, const int* tB, const double* rc, const double* Kq, const double* cx, const double* cy, const double* cz, const RevHBKernelParams& p, double* F, double* gFH, double* L, double* dLA, double* dLB, double* grad, double* energy_q);
void launch_k_rev_hbcoop_pairs(double* virial_c, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* tA, const int* tH, const int* tB, const double* s, const double* qM, const double* F, const double* gFH, const double* L, const double* dLA, const double* dLB, const int* don_off, const int* don_list, const int* acc_off, const int* acc_list, const double* cx, const double* cy, const double* cz, const RevHBKernelParams& p, double* grad, double* energy_c);
// revgfnff GPU hybrid M3 (Claude Generated, Nov 2026): virial != nullptr launches the VIRIAL instantiation of
// k_repulsion_blend, which adds the atomic virial into the 9 fixed-point slots at virial[0..8] (VIR_REP of gfnff_virial_slots.h).
void launch_k_repulsion_blend(double* virial, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const double* alpha, const double* repab, const double* r_cut, const int* blend, const double* blend_par, const double* rcov, const double* fat, double center, double width, const double* cx, const double* cy, const double* cz, double* grad, double* energy);
// Claude Generated (Nov 17, 2026, revgfnff GPU hybrid M2): E_over on the device (gfnff_kernels.cu, contract there).
// sum/A are fixed-point accumulators (GFNFF_FIX_FORCE); w == nullptr in launch_k_rev_over_sum means weight 1;
// g == nullptr in launch_k_rev_over_grad means no partner weight (dg, A unused).
void launch_k_rev_over_sum(dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* blend, const double* bo_mult, const double* rcov, const double* fat, double center, double width, double far_c, const double* cx, const double* cy, const double* cz, const double* w, double* sum);
void launch_k_rev_over_weights(dim3 grid, dim3 block, cudaStream_t stream, int N, const double* bo_sum, const double* val, double a, double* g, double* dg);
void launch_k_rev_over_atoms(dim3 grid, dim3 block, cudaStream_t stream, int N, const double* s, const double* val, const double* p, double k, double shift, double* dEdsum, double* energy);
void launch_k_rev_over_grad(double* virial, dim3 grid, dim3 block, cudaStream_t stream, int n, const int* idx_i, const int* idx_j, const int* blend, const double* bo_mult, const double* rcov, const double* fat, double center, double width, double far_c, const double* cx, const double* cy, const double* cz, const double* dEdsum, const double* g, const double* dg, const double* A, double* grad);

// ============================================================================
// Atomic virial on the device (Claude Generated, Nov 2026, GPU_PERIODIC_GAPS A1)
// Nine fixed-point slots (2^-48 Eh, row-major Xi_ab, a = position component, b = gradient component) per term in
// one buffer; k_fix_to_double converts them after the step. VIR_CN is the whole CN chain rule (bond dr0/dCN,
// dC6/dCN incl. the D4 tail, TERM 1b): the device keeps one dE/dCN vector, the CPU splits it in three.
// VIR_TAIL_E8 is one energy slot (not a tensor): the C8 part of the D4 tail for the pressure correction.
// ============================================================================
// slot layout: gfnff_virial_slots.h (shared with the host wrapper)

__global__ __launch_bounds__(512) void k_bonds_virial(int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ r0,
    const double* __restrict__ r0_base_i, const double* __restrict__ r0_base_j, const double* __restrict__ cnfak_i,
    const double* __restrict__ cnfak_j, const double* __restrict__ rabshift, const double* __restrict__ ff,
    const double* __restrict__ fc, const double* __restrict__ alpha, const int* __restrict__ nr_hb,
    const double* __restrict__ hb_cn_H, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, const double* __restrict__ cn, double* vir);
__global__ __launch_bounds__(512) void k_dispersion_compact_virial(int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j,
    const int* __restrict__ atom_types, const int* __restrict__ atype_idx, int nt, const double* __restrict__ gw,
    const double* __restrict__ A, const double* __restrict__ r4r2_tab, const double* __restrict__ r0sq_tab,
    const double* __restrict__ zeta_atom, double r_cut, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, double* vir);
__global__ __launch_bounds__(512) void k_dispersion_virial(int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ C6,
    const double* __restrict__ r4r2ij, const double* __restrict__ r0_sq, const double* __restrict__ zetac6,
    const double* __restrict__ r_cut, const double* __restrict__ cx, const double* __restrict__ cy,
    const double* __restrict__ cz, double* vir);
__global__ __launch_bounds__(512) void k_repulsion_virial(int n, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ alpha,
    const double* __restrict__ repab, const double* __restrict__ r_cut, const double* __restrict__ cx,
    const double* __restrict__ cy, const double* __restrict__ cz, double* vir);
__global__ __launch_bounds__(512) void k_cn_chainrule_virial(int n_pairs, const int* __restrict__ idx_i, const int* __restrict__ idx_j, const double* __restrict__ rcov_sum,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ dEdcn, const double* __restrict__ dlogdcn, double kn, double r2_max, double* vir);
__global__ __launch_bounds__(512) void k_hb_alpha_virial(int n_pairs, const int* __restrict__ idx_H, const int* __restrict__ idx_B, const double* __restrict__ rcov_sum,
    const double* __restrict__ cx, const double* __restrict__ cy, const double* __restrict__ cz,
    const double* __restrict__ zz_hb, double kn, double* vir);
