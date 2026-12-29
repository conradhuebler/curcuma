/*
 * <Unified Native xTB Implementation — GFN1 / GFN2>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Unified semi-empirical extended tight-binding solver covering GFN1-xTB and
 * GFN2-xTB through a single parameterised class, mirroring tblite's
 * architecture (xtb/h0.f90, xtb/coulomb.f90, coulomb/{charge,multipole,
 * thirdorder}.f90, scf/{iterator,potential}.f90).
 *
 * Parameters are read from the auto-generated headers
 *   parameters/gfn1_params.hpp, parameters/gfn2_params.hpp
 * produced by scripts/extract_xtb_params.py directly from the tblite Fortran
 * source, so this implementation is standalone — tblite is not required at
 * run-time, only at parameter-extraction time.
 *
 * References:
 *   GFN1: S. Grimme, C. Bannwarth, P. Shushkov, JCTC 13 (2017) 1989.
 *   GFN2: C. Bannwarth, S. Ehlert, S. Grimme, JCTC 15 (2019) 1652.
 *   tblite: S. Ehlert et al., https://github.com/tblite/tblite
 *
 * Claude Generated (Phase 2 skeleton, Apr 2026): architectural skeleton
 * mirroring the tblite split. Numerical SCC correctness is the Phase 3 goal
 * and is NOT yet asserted.
 *
 * This program is free software under GPL-3.0.
 */

#pragma once

#include "src/core/global.h"
#include "src/core/blas_threads.h"  // blas::openblasPoolThreads (pthread OpenBLAS)
#include "src/core/solvation/implicit_solvation.h"
#include "src/tools/pbc_utils.h"   // OrthoCell, lattice images (WP-PERIODIC-XTB)
#include "interface/abstract_interface.h"
#include "json.hpp"

#include <stdexcept>
#include <sstream>
#include <Eigen/Dense>
#include <array>
#include <cctype>
#include <deque>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

// Forward declarations — the D3/D4 stack only lives in xtb_native.cpp /
// xtb_gradient.cpp, so we keep this header free of the dispersion include.
class D4ParameterGenerator;
class D3ParameterGenerator;
namespace curcuma::dispersion { class D4Evaluator; }

// The native xTB owns an optional intra-molecule worker pool (built lazily for a
// single large molecule, see m_pool). Forward-declared to keep the heavy
// CxxThreadPool header out of this widely-included file; the .cpp includes it.
class CxxThreadPool;

#include "diis_accelerator.h"
#include "broyden_mixer.h"
#include "xtb_precond.h"

namespace CGTO { struct Shell; }
namespace curcuma::xtb::shellpair { struct Kinds; struct PairWork; }   // xtb_gradient_shellpair.h
namespace curcuma::xtb { struct EigenSplit; }         // xtb_eigen_split.h

namespace curcuma::xtb {

/* ------------------------------------------------------------------------- *
 *  MKL thread scope (Claude Generated)
 *
 *  MKL spawns an OpenMP thread team for every BLAS/LAPACK call. The native xTB
 *  SCF is mostly a serial iteration over small/medium dense matrices, so for the
 *  hand-threaded regions (integral setup, Fock build, gradient — which own the
 *  cores via the project CxxThreadPool) MKL must stay at ONE thread to avoid
 *  oversubscription. The one region that genuinely benefits from BLAS threading
 *  is the per-iteration generalized eigensolve (dsygst/dsyevd/dtrsm), so we bump
 *  MKL up only around solveEigen for a single large molecule.
 *
 *  MklThreadScope(n) sets the thread-local BLAS/LAPACK thread count to n and
 *  restores the previous value on scope exit (nesting-safe: an inner scope restores
 *  the outer count). It only affects the calling thread, so running many calculations
 *  in parallel through CxxThreadPool keeps each one independent.
 *
 *  Covers BOTH backends (Jun 2026): MKL via the thread-local MKL_Set_Num_Threads_Local,
 *  AND OpenMP-threaded OpenBLAS via omp_set_num_threads (per-thread). The latter is the
 *  ONLY knob the OpenMP OpenBLAS build honours (openblas_set_num_threads is a no-op there),
 *  and curcuma's global OMP=1 pin (CxxThreadPool/main.cpp) otherwise starves the eigensolve.
 *  A pthread OpenBLAS (Windows/macOS CI builds, Dec 2026) has one process-wide pool that
 *  neither knob reaches; it is resized to n and back (not thread-local: a molecule-parallel
 *  pool passes n = 1 anyway). See src/core/blas_threads.h for the standalone version.
 * ------------------------------------------------------------------------- */
#ifdef USE_MKL
extern "C" int MKL_Set_Num_Threads_Local(int nt);
#endif
struct MklThreadScope {
#ifdef USE_MKL
    int prev_mkl;
#endif
#ifdef _OPENMP
    int  prev_omp = 1;
    bool omp_active = false;
#endif
    int prev_openblas = 0;  // pthread OpenBLAS pool size to restore, 0: untouched
    explicit MklThreadScope(int n)
#ifdef USE_MKL
        : prev_mkl(MKL_Set_Num_Threads_Local(n < 1 ? 1 : n))
#endif
    {
        if (n < 1) n = 1;
#ifdef _OPENMP
        prev_omp = omp_get_max_threads();
        if (n != prev_omp) { omp_set_num_threads(n); omp_active = true; }
#endif
        const int pool = curcuma::blas::openblasPoolThreads();
        if (pool > 0 && pool != n) { curcuma::blas::setOpenblasPoolThreads(n); prev_openblas = pool; }
    }
    ~MklThreadScope() {
        if (prev_openblas > 0) curcuma::blas::setOpenblasPoolThreads(prev_openblas);
#ifdef USE_MKL
        MKL_Set_Num_Threads_Local(prev_mkl);
#endif
#ifdef _OPENMP
        if (omp_active) omp_set_num_threads(prev_omp);
#endif
    }
};
// Back-compat alias: pin BLAS/LAPACK to one thread for the enclosing scope.
struct MklSerialScope { MklThreadScope s{1}; };

/* ------------------------------------------------------------------------- *
 *  Method selector
 * ------------------------------------------------------------------------- */
enum class MethodType {
    GFN1 = 1,
    GFN2 = 2,
};

inline const char* methodName(MethodType m) {
    switch (m) {
    case MethodType::GFN1: return "native-gfn1-xtb";
    case MethodType::GFN2: return "native-gfn2-xtb";
    }
    return "unknown-xtb";
}

/* ------------------------------------------------------------------------- *
 *  SCF convergence strategy (Claude Generated)
 *
 *  Plain      : pure linear density mixing every iteration, no DIIS. The most
 *               robust (and slowest) path — the safe fallback for systems where
 *               DIIS extrapolates out of the convergence basin.
 *  Diis       : damped warmup for the first `diis_start` iterations, then Pulay
 *               DIIS extrapolation. The default; unchanged from the historic
 *               behaviour for backward compatibility.
 *  LevelShift : Saunders–Hillier virtual-orbital level shift on the Fock matrix
 *               (faded out near convergence so the fixed point is unshifted),
 *               combined with DIIS once the iteration has settled. Designed for
 *               large / polar systems prone to charge sloshing (e.g. the 231-atom
 *               `complex`). See docs/SCF_MODES.md.
 *  Broyden    : modified-Broyden quasi-Newton mixing of the SCC charge/multipole
 *               vector (q_sh, and for GFN2 the atomic dipoles/quadrupoles), the
 *               same scheme tblite/xtb use by default. Mixes the low-dimensional
 *               charge vector rather than the density matrix or Fock matrix — the
 *               most robust mode for stiff systems. See broyden_mixer.h.
 * ------------------------------------------------------------------------- */
enum class ScfMode {
    Plain,
    Diis,
    LevelShift,
    Broyden,
};

/// Parse a user string to a ScfMode. Unknown strings fall back to Broyden (the
/// default). Aliases: normal->plain, levelshift/ls->level-shift. Claude Generated.
inline ScfMode parseScfMode(const std::string& s) {
    if (s == "plain" || s == "normal" || s == "damped") return ScfMode::Plain;
    if (s == "level-shift" || s == "levelshift" || s == "level_shift" || s == "ls")
        return ScfMode::LevelShift;
    if (s == "diis" || s == "pulay") return ScfMode::Diis;
    return ScfMode::Broyden;
}

inline const char* scfModeName(ScfMode m) {
    switch (m) {
    case ScfMode::Plain:      return "plain";
    case ScfMode::Diis:       return "diis";
    case ScfMode::LevelShift: return "level-shift";
    case ScfMode::Broyden:    return "broyden";
    }
    return "diis";
}

/* ------------------------------------------------------------------------- *
 *  Contracted gaussian primitive description for one shell.
 *  Mirrors tblite %cgto(ish, izp) record.
 * ------------------------------------------------------------------------- */
struct CGTOShell {
    int  ang            = 0;   // 0=s, 1=p, 2=d
    int  n_prim         = 0;   // number of primitives in contraction
    int  principal_n    = 0;   // principal quantum number (n=1,2,3,...)
    double slater_exp   = 0.0; // STO exponent that the CGTO fits
    std::vector<double> alpha; // primitive exponents   (size n_prim)
    std::vector<double> coeff; // primitive coefficients (size n_prim)
};

/* ------------------------------------------------------------------------- *
 *  Per-atom / per-shell basis bookkeeping.
 *  Mirrors tblite basis_type: ish_at(iat), iao_sh(ish), nsh_id(izp), etc.
 * ------------------------------------------------------------------------- */
struct BasisMap {
    int nat       = 0;  // number of atoms
    int nsh       = 0;  // total shells
    int nao       = 0;  // total contracted AOs

    std::vector<int> z;         // atomic number per atom, length nat
    std::vector<int> nsh_at;    // number of shells per atom, length nat
    std::vector<int> ish_at;    // first-shell offset per atom, length nat (exclusive prefix-sum of nsh_at)
    std::vector<int> nao_sh;    // AOs per shell, length nsh (= 2·ang+1)
    std::vector<int> iao_sh;    // first-AO offset per shell, length nsh
    std::vector<int> ang_sh;    // angular momentum per shell, length nsh
    std::vector<int> sh2at;     // shell → atom map
    std::vector<int> ao2at;     // AO → atom map
    std::vector<int> ao2sh;     // AO → shell map

    std::vector<CGTOShell> cgto; // length nsh, one CGTO description per shell
};

/* ------------------------------------------------------------------------- *
 *  Precomputed H0 parameter block for the current molecule.
 *  Mirrors tblite tb_hamiltonian record.
 * ------------------------------------------------------------------------- */
struct H0Data {
    // Per-shell arrays (length BasisMap::nsh)
    std::vector<double> selfenergy;  // ε0 (Eh) after kCN/kq shift in get_selfenergy
    std::vector<double> kcn;         // CN-dependence coefficient
    std::vector<double> shpoly;      // distance-polynomial coeff

    // Per-atom (length BasisMap::nat)
    std::vector<double> rad;         // atomic radius for distance polynomial
};

/* ------------------------------------------------------------------------- *
 *  Flattened, CUDA-free snapshot of the basis (BasisMap) and H0 parameters
 *  (H0Data) for the GPU integral build (Stage 3, Claude Generated). The GPU
 *  path keeps no project types; XTB::exportGpuBasis fills these plain-vector
 *  bundles once per molecule and the device context uploads them. The post-
 *  orthogonalisation primitives are flattened with an exclusive-prefix-sum
 *  offset per shell (sh_prim_off); the device consumes them verbatim and never
 *  re-orthogonalises.
 * ------------------------------------------------------------------------- */
struct GpuBasisFlat {
    int nat = 0, nsh = 0, nao = 0;

    std::vector<int>    z;            // atomic number per atom, length nat
    std::vector<double> xyz_bohr;     // geometry in bohr, length 3·nat (per geometry)

    std::vector<int>    sh2at, ang_sh, iao_sh, nao_sh;  // length nsh
    std::vector<int>    ish_at, nsh_at;                 // length nat
    std::vector<int>    ao2at, ao2sh;                   // length nao

    std::vector<int>    sh_nprim, sh_prim_off;          // length nsh
    std::vector<double> sh_zeta;                        // slater_exp per shell, length nsh
    std::vector<double> prim_alpha, prim_coeff;         // length Σ nprim (post-ortho)

    std::vector<int>    valence;                        // GFN1 valence flags, length nsh
    std::vector<double> shell_hardness;                 // Coulomb per-shell hardness, length nsh
    std::vector<double> rep_alpha, rep_zeff;            // per-atom repulsion params, length nat
    int                 is_gfn2 = 0;                    // method flag for the device
};

struct GpuH0Flat {
    std::vector<double> selfenergy, kcn, shpoly;        // length nsh
};

/* ------------------------------------------------------------------------- *
 *  Density-dependent potential container.  Mirrors tblite potential_type:
 *    v_at[nat]       — atom-resolved shift (third-order in GFN1)
 *    v_sh[nsh]       — shell-resolved shift (isotropic Coulomb)
 *    v_ao[nao]       — AO-resolved shift (expanded from v_sh)
 *    v_dp[3, nat]    — dipolar potential (GFN2 only)
 *    v_qp[6, nat]    — quadrupolar potential (GFN2 only)
 * ------------------------------------------------------------------------- */
struct Potential {
    Eigen::VectorXd v_at;    // length nat
    Eigen::VectorXd v_sh;    // length nsh
    Eigen::VectorXd v_ao;    // length nao
    Eigen::MatrixXd v_dp;    // 3 × nat
    Eigen::MatrixXd v_qp;    // 6 × nat

    void reset() {
        v_at.setZero(); v_sh.setZero(); v_ao.setZero();
        v_dp.setZero(); v_qp.setZero();
    }
};

/* ------------------------------------------------------------------------- *
 *  Wavefunction container: density + derived population data.
 * ------------------------------------------------------------------------- */
struct Wavefunction {
    Matrix  P;        // density matrix, nao × nao
    Matrix  C;        // MO coefficients, nao × nao
    Vector  eps;      // MO energies, length nao

    // Per-MO occupation numbers used to build P (length nao). X-G3 (Claude Generated):
    // at electronic_temperature > 0 these are the fractional Fermi occupations, so the
    // gradient's energy-weighted density W = Σ_i f_i·ε_i·C_i·C_iᵀ matches the fractional
    // density (the old integer W mismatched the Pulay term for small-gap systems). At
    // T = 0 they are exactly {2,…,2,0,…} so W is bit-identical to the old integer build.
    // Empty when the density came from a path that did not set it (gradient then falls
    // back to the integer build).
    Vector  focc;

    // Energy-weighted density matrix (AO basis): W_μν = 2·Σ_occ ε_i C_μi C_νi. Normally the
    // gradient rebuilds this from C/eps; the purification density path (eigensolver="purify",
    // no eigenpairs) instead stores it here as W = 2·L⁻ᵀ·(P̃·Ã·P̃)·L⁻¹ and sets W_valid so the
    // gradient uses it directly. Claude Generated.
    Matrix  W;
    bool    W_valid = false;

    // Spin polarisation (spin_polarization, Claude Generated Nov 2026): Pm = P_alpha - P_beta
    // (AO basis, nao x nao) and the shell magnetisation m_sh(l) = sum_{mu in l, nu} Pm_{mu nu} S_{nu mu}
    // (alpha minus beta shell population; Broyden mixes it together with q_sh). Empty / zero unless
    // XTB::spinPolActive().
    Matrix  Pm;
    Vector  m_sh;
    Vector  n_at;     // atomic populations, length nat
    Vector  n_sh;     // shell populations, length nsh
    Vector  q_at;     // atomic charges (= z_eff - n_at), length nat
    Vector  q_sh;     // shell charges (= n0_sh - n_sh), length nsh

    // GFN2 atomic multipoles: dipole (3, nat) and traceless quadrupole (6, nat)
    Eigen::MatrixXd dp_at;   // 3 × nat, zero for GFN1
    Eigen::MatrixXd qp_at;   // 6 × nat, zero for GFN1

    // Reference occupations (constant after build)
    Vector  n0_at;
    Vector  n0_sh;
    double  nocc = 0.0;  // target electron count
};

/* ------------------------------------------------------------------------- *
 *  Device-resident SCF backend (Claude Generated, GPU port Stage 2).
 *
 *  Abstract seam that lets the SCF loop offload its heavy linear algebra to a
 *  GPU while keeping H0/S/L (and the per-iteration density and MO coefficients)
 *  RESIDENT on the device — so only small length-nao vectors cross the bus each
 *  iteration, never the nao×nao matrices that Stage 1 still re-uploaded. The
 *  interface speaks only project types (Matrix/Vector/Eigen), so the core XTB
 *  class stays free of every CUDA header; the concrete backend (built by nvcc in
 *  the GPU wrapper) owns the device context.
 *
 *  Contract (one calculation = one geometry; GFN1 isotropic Fock only):
 *    begin(H0,S,L)  — upload the geometry-constant H0, overlap S and its lower
 *                     Cholesky factor L (S = L·Lᵀ, column-major); allocate the
 *                     resident F/C/P work buffers. Called once before the loop.
 *    solve(v_ao,eps)— build F = H0 − ½·S·(v_ao⊕v_ao) on the device, solve the
 *                     generalized eigenproblem F C = S C ε with the cached L,
 *                     return ascending eps (C stays resident).
 *    density(occ,ncol,pop_ao,band)
 *                   — P = C·diag(occ)·Cᵀ over the leading ncol columns; return
 *                     the Mulliken AO populations pop_ao(μ) = Σ_ν P_μν·S_μν and
 *                     the band energy band = Σ_μν P_μν·H0_μν (P stays resident).
 *    finalize(P,C)  — download the converged P and C to the host for the
 *                     post-SCF energies and the (still CPU) gradient.
 *
 *  Any method returning false makes the caller fall back to the CPU path for the
 *  whole calculation, so an unavailable / failing device never corrupts results.
 * ------------------------------------------------------------------------- */
/**
 * @brief Flat copy of the -scf_precond frag block matrix M for a device upload
 *        (Claude Generated, Oct 2026; SchwarzPreconditioner::flatten, xtb_precond.h).
 *
 * M v = fallback .* v + sum_b R_b^T B_b R_b v on the packed SCC vector [q_sh | dp | qp] of
 * length N in the DEVICE packing (moments atom-major: dp at nsh + 3*atom + k, qp at
 * nsh + 3*nat + 6*atom + k; the host packSCC is component-major). Block b covers idx[idx_off[b] .. idx_off[b+1]) with its row-major matrix at
 * B[b_off[b]]; fallback holds alpha (scf_damping) on indices outside every block, 0 inside.
 */
struct GpuPrecondFlat {
    int N = 0;
    int max_dim = 0;               ///< largest block
    std::vector<int> idx_off;      ///< nblocks + 1
    std::vector<int> idx;
    std::vector<int> b_off;        ///< nblocks + 1
    std::vector<double> B;
    std::vector<double> fallback;  ///< N
    int nblocks() const { return idx_off.empty() ? 0 : static_cast<int>(idx_off.size()) - 1; }
    GpuPrecondFlat();    // out of line (xtb_precond.cpp) so that -Winline stays quiet
    ~GpuPrecondFlat();
};

/// Guard callback of the device Broyden (Claude Generated, Oct 2026): called once per update
/// while M is active with the update index n (0-based in this SCF) and ||F_n||_2; sets
/// *store_best when x_n/F_n are to be kept as the "best" pair; returns true to drop M.
using GpuBroydenGuardFn = std::function<bool(int n, double fnorm, bool* store_best)>;

/// G2-G6 (Nov 2026, xtb_periodic.cpp): true when env CURCUMA_PBC_GPU_HOST names the periodic device stage (or all).
bool pbcGpuStageOnHost(const char* token);
/// Fault injection (Claude Generated, Nov 23, 2026; GPU_PERIODIC_GAPS A4/A7): true when env CURCUMA_PBC_GPU_FAIL names
/// the periodic device stage (exact token or all); the stage then skips its device call and takes the failure path.
/// Test/diagnostic only.
bool pbcGpuStageInjectFail(const char* token);
/// Count a host fallback of a periodic device stage through curcuma::reportGpuFallback (-gpu_strict ends the run).
/// Category "xTB periodic device stage <token>"; reason = the backend's last error. Claude Generated (Nov 23, 2026).
void pbcGpuStageFallback(const char* token, const std::string& reason);

struct GpuScfBackend {
    virtual ~GpuScfBackend() = default;
    virtual bool begin(const Matrix& H0, const Matrix& S,
                       const Eigen::MatrixXd& L) = 0;
    // fp32=true solves this SCF step in single precision (far-from-convergence).
    // n_eig>0 (AP1): compute only the lowest n_eig eigenpairs (occupied+buffer);
    // eps beyond the window is sentinel-padded. 0 = full spectrum (default).
    virtual bool solve(const Eigen::VectorXd& v_ao, Vector& eps, bool fp32 = false,
                       int n_eig = 0) = 0;
    virtual bool density(const Eigen::VectorXd& occ, int ncol,
                         Eigen::VectorXd& pop_ao, double& band) = 0;
    virtual bool finalize(Matrix& P, Matrix& C) = 0;

    /* ----- GFN2 multipole extensions (Stage 2b) ------------------------- *
     * GFN2 adds an anisotropic (dipole/quadrupole) Fock contribution and
     * atomic multipole moments to the isotropic GFN1 loop. The isotropic
     * potential (incl. shell third-order, the multipole scalar shift and the
     * in-SCF D4 charge coupling) is still folded into v_ao on the host, so only
     * these three device hooks are extra. A backend that does not implement them
     * leaves supportsMultipole() false and GFN2 falls back to the Stage-1
     * per-iteration eigensolver path. The integrals dp_int (3) / qp_int (6) are
     * geometry-constant (uploaded once). solveMultipole adds the multipole Fock
     * term v_dp (3×nat) / v_qp (6×nat) to the isotropic Fock before the solve;
     * multipoleMoments returns the atom-resolved dp_at (3×nat) / qp_at (6×nat)
     * from the resident density (the GFN2 part of updatePopulations). */
    virtual bool supportsMultipole() const { return false; }
    virtual bool beginMultipole(const std::array<Eigen::MatrixXd, 3>& dp_int,
                                const std::array<Eigen::MatrixXd, 6>& qp_int,
                                const std::vector<int>& ao2at) { (void)dp_int; (void)qp_int; (void)ao2at; return false; }

    /* ----- Device-side integral build (Stage 3) ------------------------- *
     * Instead of begin() uploading the CPU-built H0/S/L, the device builds them
     * itself from the geometry: beginBasis uploads the molecule-constant
     * flattened basis once, beginComputed (per geometry) runs CN → self-energy →
     * S/H0 → L = chol(S) on the device and allocates the resident SCF buffers,
     * so no nao²-sized matrix crosses the bus. A backend that does not implement
     * them returns false and the caller falls back to the begin() upload path. */
    virtual bool beginBasis(const GpuBasisFlat& basis, const GpuH0Flat& h0) { (void)basis; (void)h0; return false; }
    virtual bool beginComputed(const std::vector<double>& xyz_bohr) { (void)xyz_bohr; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G1b): the periodic twin of beginComputed (after beginBasis): S/H0
    /// image sums with the host self-energies se[nsh], for GFN2 with multipole the AO dipole/quadrupole image sums,
    /// L = chol(S) and the resident buffers, all on the device. cell_L[3], trans[3 ntrans] (T = 0 first, the
    /// LatticeImageList of the integral cutoff) and cut2 in Bohr. Default false -> host build + upload.
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G1c): allow the device pseudo-diagonalisation (-scf_pseudo_diag) in
    /// the next solve of the host-driven loop: closed shell, n_elec electrons in nocc_pairs orbitals, Tele (K),
    /// last_dq = max|dq| of the previous step. on = false switches it off again. Default: no-op.
    virtual void setHostLoopPseudo(bool on, int n, double n_elec, int nocc_pairs, double Tele, double last_dq)
    { (void)on; (void)n; (void)n_elec; (void)nocc_pairs; (void)Tele; (void)last_dq; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB E1): closed-shell density of the host-driven loop as
    /// P = 2 (S^-1 - C_v C_v^T) when every occupied orbital carries occ = 2 exactly (else the GEMM). Default: no-op.
    virtual void setHostLoopDensityComplement(bool on) { (void)on; }
    /// false: the occupied orbitals of the last SCF were rotated and do not diagonalise F (Claude Generated, Dec 2026). C diag(f e) C^T is
    /// then not the energy-weighted density; energyWeightedDensity and h0PulayGradientPeriodic know it, the host product does not.
    virtual bool orbitalsAreEigenvectors() const { return true; }
    /// Claude Generated (Dec 2026): the direct sums of ewaldGammaPeriodic and ewaldGradientPeriodic run over the images, so r_cut may exceed
    /// half the shortest edge; false = nearest image only.
    virtual bool ewaldOverImages() const { return false; }
    /// Claude Generated (Dec 2026): diagonal of the converged density, for the periodic gradient without a download of P and C.
    virtual bool densityDiagonal(Vector& d) { (void)d; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): full FP64 solves of the SCF as an FP32 solve plus FP64
    /// iterative refinement (emulated FP64 GEMMs); a refinement that misses the FP64 acceptance runs the full solve.
    /// Default: no-op.
    virtual void setEigenRefinement(bool on) { (void)on; }
    virtual bool beginComputedPeriodic(const std::vector<double>& xyz_bohr, const double* se, const double* cell_L,
                                       int ntrans, const double* trans, double cut2, bool multipole)
    { (void)xyz_bohr; (void)se; (void)cell_L; (void)ntrans; (void)trans; (void)cut2; (void)multipole; return false; }
    /// Fetch the device-computed Coulomb γ matrix (nsh×nsh) so the host
    /// potential build (v_sh += γ·q_sh) uses the device-built γ. Returns false if
    /// unavailable (caller keeps its own CPU γ). Claude Generated (Stage 3c).
    virtual bool downloadGamma(Eigen::MatrixXd& gamma_out) { (void)gamma_out; return false; }
    /// AP4 (Claude Generated): fetch the device-computed overlap S, bare Hamiltonian
    /// H0 (both nao×nao, column-major; symmetric so a row-major host copy is value-
    /// identical) and lower Cholesky factor L (nao×nao, column-major) so the caller
    /// can SKIP the redundant host integral build on the device-resident path. Return
    /// false if unavailable. Require a prior beginComputed.
    virtual bool downloadOverlap(Eigen::MatrixXd& S_out)   { (void)S_out;  return false; }
    virtual bool downloadH0(Eigen::MatrixXd& H0_out)       { (void)H0_out; return false; }
    virtual bool downloadCholesky(Eigen::MatrixXd& L_out)  { (void)L_out;  return false; }
    /// Claude Generated (Sep 29, 2026): the same S / H0 written column-major straight into
    /// caller storage of nao*nao doubles, so the host needs no temporary and no extra copy
    /// (polymer_2x: 2.4 s of host copies). Default false: the caller uses the functions above.
    virtual bool downloadOverlapInto(double* S_colmajor) { (void)S_colmajor; return false; }
    virtual bool downloadH0Into(double* H0_colmajor)     { (void)H0_colmajor; return false; }

    /* ----- Device nuclear gradient (Stage 4) ---------------------------- *
     * The electronic + repulsion + Coulomb gradient (sections 1/2/3 of
     * calculateGradient) on the device, from the converged SCF state. The
     * dispersion gradient (3b) and the CN chain-rule (4) stay on the host. */
    virtual bool supportsGradient() const { return false; }
    // v_dp (3×nat) / v_qp (6×nat) are the converged GFN2 multipole potentials;
    // empty for GFN1 (then the multipole-integral Pulay term is skipped).
    // pc_resident=true (AP8): the device-resident SCF left the converged density /
    // MO coefficients on the GPU, so skip re-uploading P/C (which may be empty).
    virtual bool gradient(const Matrix& P, const Eigen::MatrixXd& C, const Vector& eps,
                          int nocc_orbs, const Vector& v_ao, const Vector& q_sh,
                          const Eigen::MatrixXd& v_dp, const Eigen::MatrixXd& v_qp,
                          Matrix& grad_out, Vector& dEdcn_out, bool pc_resident = false)
    { (void)P; (void)C; (void)eps; (void)nocc_orbs; (void)v_ao; (void)q_sh;
      (void)v_dp; (void)v_qp; (void)grad_out; (void)dEdcn_out; (void)pc_resident; return false; }
    /// GFN2: enter the device-resident multipole loop using the device-computed
    /// dp_int/qp_int (no upload of the 9 nao² matrices). Returns false → caller
    /// falls back to beginMultipole (upload). Claude Generated (Stage 3d).
    virtual bool beginMultipoleComputed() { return false; }
    /// Fetch the device-built AO multipole integrals dp_int (3) / qp_int (6), each
    /// nao×nao column-major, after beginMultipoleComputed — so the HOST GFN2 SCF (the
    /// non-resident Vulkan/ROCm path) consumes the device integrals and skips its own
    /// O(nao²) setupMultipole integral loop. Returns false if unavailable (caller keeps
    /// the CPU build). Claude Generated (Stage 3m / R-AP1 / V-AP2).
    virtual bool downloadMultipoleInts(std::array<Eigen::MatrixXd, 3>& dp_int,
                                       std::array<Eigen::MatrixXd, 6>& qp_int)
    { (void)dp_int; (void)qp_int; return false; }
    virtual bool solveMultipole(const Eigen::VectorXd& v_ao,
                                const Eigen::MatrixXd& v_dp,
                                const Eigen::MatrixXd& v_qp,
                                Vector& eps, bool fp32 = false, int n_eig = 0) { (void)v_ao; (void)v_dp; (void)v_qp; (void)eps; (void)fp32; (void)n_eig; return false; }
    virtual bool multipoleMoments(Eigen::MatrixXd& dp_at, Eigen::MatrixXd& qp_at) { (void)dp_at; (void)qp_at; return false; }

    /* ----- GFN2 multipole potential/energy of the host-driven resident loop ------------ *
     * Claude Generated (Oct 2026), ROCm -xtb.rocm_device_multipole. In the host-driven GFN2
     * loop (no supportsDevicePotential) the host builds the whole potential; with this hook
     * only the multipole part (XTB::addMultipolePotential, XTB::energyMultipole) runs on the
     * device from the host-built interaction matrices. v_dp/v_qp then stay on the device for
     * solveMultipoleResident (no per-iteration upload). Default false -> host path. */
    /// True when the backend runs the multipole potential/energy on the device (opt-in switch).
    virtual bool supportsDeviceMultipolePotential() const { return false; }
    /// Upload the host interaction matrices of one setupMultipole() (version > 0); a call with
    /// the version already on the device returns true without copying.
    virtual bool beginMultipolePotential(const std::array<Eigen::MatrixXd, 3>& amat_sd,
                                         const std::array<std::array<Eigen::MatrixXd, 3>, 3>& amat_dd,
                                         const std::array<Eigen::MatrixXd, 6>& amat_sq,
                                         const std::vector<double>& dkernel,
                                         const std::vector<double>& qkernel,
                                         unsigned long long version)
    { (void)amat_sd; (void)amat_dd; (void)amat_sq; (void)dkernel; (void)qkernel; (void)version; return false; }
    /// v_at = scalar shift (nat), v_dp (3 x nat), v_qp (6 x nat), as XTB::addMultipolePotential.
    virtual bool multipolePotential(const Vector& q_at, const Eigen::MatrixXd& dp_at,
                                    const Eigen::MatrixXd& qp_at, Vector& v_at,
                                    Eigen::MatrixXd& v_dp, Eigen::MatrixXd& v_qp)
    { (void)q_at; (void)dp_at; (void)qp_at; (void)v_at; (void)v_dp; (void)v_qp; return false; }
    /// E_mp as XTB::energyMultipole for the given charges and moments.
    virtual bool multipoleEnergy(const Vector& q_at, const Eigen::MatrixXd& dp_at,
                                 const Eigen::MatrixXd& qp_at, double& e)
    { (void)q_at; (void)dp_at; (void)qp_at; (void)e; return false; }
    /// solveMultipole with the v_dp/v_qp of the last multipolePotential() call.
    virtual bool solveMultipoleResident(const Eigen::VectorXd& v_ao, Vector& eps, bool fp32 = false)
    { (void)v_ao; (void)eps; (void)fp32; return false; }
    /// Called once by XTB::Calculation when the device multipole path failed and the host took
    /// over; lets the backend record the event for its own notice. Default: nothing.
    virtual void noteDeviceMultipoleFallback(const std::string& why) { (void)why; }

    /* ----- Single-shot D4 EEQ charge model (Stage 5, Part A) ------------- *
     * The default scf_guess=eeq and d4_charge_source=eeq both run the
     * curcuma::dispersion::D4ChargeModel (one (N+1) augmented LU solve per
     * geometry) on the host. On the device-resident path the backend solves it
     * on the GPU instead, so -opt/-md need not pull back to the host for the EEQ
     * guess or the D4 gradient charge-response. A backend that does not implement
     * it leaves supportsDeviceEeq() false and the host D4ChargeModel is used.
     * Inputs are length-N host arrays from D4ChargeModel::resolveParams. */
    virtual bool supportsDeviceEeq() const { return false; }
    virtual bool eeqCharges(int N, const double* xyz_bohr,
                            const double* chi, const double* gam, const double* alpha_sq,
                            const double* cnf, const double* rcov_bohr,
                            double total_charge, double* q_out)
    { (void)N; (void)xyz_bohr; (void)chi; (void)gam; (void)alpha_sq; (void)cnf;
      (void)rcov_bohr; (void)total_charge; (void)q_out; return false; }
    /// Write the D4 charge-response gradient Σ_A dEdq(A)·∂q_A/∂R into grad_add
    /// (N×3, layout [3a+k], Eh/Bohr). Reuses the LU factor from the most recent
    /// eeqCharges call (same geometry). The caller adds it to its accumulator.
    virtual bool eeqChargeResponse(int N, const double* dEdq, double* grad_add)
    { (void)N; (void)dEdq; (void)grad_add; return false; }

    /* ----- Device atomic Mulliken charges (Stage 5, Part B1) ------------- *
     * q_at(A) = n0_at(A) − Σ_{μ∈A} pop_ao(μ), reduced on the device from the
     * resident density populations (set by the preceding density() call). The
     * result stays resident for the in-SCF D4 potential; q_at_out optionally
     * downloads it for validation. Default false → host updatePopulations. */
    virtual bool atomicCharges(const Vector& n0_at, Vector& q_at_out)
    { (void)n0_at; (void)q_at_out; return false; }

    /* ----- Device shell Mulliken charges (Stage 6, S6.2) ---------------- *
     * q_sh(s) = n0_sh(s) − Σ_{μ∈s} pop_ao(μ), reduced on the device from the
     * resident density populations via the AO→shell map. The shell analogue of
     * atomicCharges; the result stays resident for the device SCC energy + the
     * device Broyden mixer in the fused resident loop. Default false → host
     * updatePopulationsFromPopAo. */
    virtual bool shellCharges(const Vector& n0_sh, Vector& q_sh_out)
    { (void)n0_sh; (void)q_sh_out; return false; }

    /* ----- Device SCC energy (Stage 6, S6.3) ---------------------------- *
     * The per-iteration SCC energy components from the resident OUTPUT charges /
     * moments: E_coulomb = ½ q_shᵀ γ q_sh, the GFN2 shell third-order, and the
     * GFN2 multipole energy. The band energy stays the resident density's
     * Σ P⊙H0. Default false → the host energyCoulombShell/ThirdOrder/Multipole. */
    virtual bool sccEnergy(int nat, int nsh, double& e_coulomb, double& e_third,
                           double& e_multipole)
    { (void)nat; (void)nsh; (void)e_coulomb; (void)e_third; (void)e_multipole; return false; }

    /* ----- Fully device-resident SCF loop (Stage 6, S6.5) --------------- *
     * The fused device-driven loop: beginResidentLoop uploads the initial SCC
     * guess + the EEQ-guess q_at + the reference occupations once and sets up the
     * device Broyden; residentScfStep runs ONE iteration entirely on the device
     * (potential → Fock → eigensolve → occupation → density → charges/moments →
     * SCC energy → Broyden) and returns only dq + the 4 energy scalars; nothing of
     * size > O(1) crosses the bus per step. residentLoopCharges downloads the
     * converged charges once at the end (finalize() still downloads P/C). Default
     * false → the per-iteration host-driven loop. GFN2 device-potential path. */
    virtual bool supportsResidentLoop() const { return false; }
    /* Wavefunction / SCF state file (Claude Generated): a backend returning true serves wf_save / wf_restart.
     * Host-driven loops need nothing else. Resident loop: get returns the input of the NEXT step (q_sh, and for
     * GFN2 dp/qp atom-major, plus q_at) and the device Broyden history (oldest first, device packing); set
     * restores the history after beginResidentLoop*. */
    virtual bool supportsScfState() const { return false; }
    virtual bool residentGetState(Vector& q_sh, Vector& q_at, Eigen::MatrixXd& dp_at, Eigen::MatrixXd& qp_at,
                                  BroydenMixer::State& mixer)
    { (void)q_sh; (void)q_at; (void)dp_at; (void)qp_at; (void)mixer; return false; }
    virtual bool residentSetMixer(const BroydenMixer::State& mixer) { (void)mixer; return false; }
    /// Claude Generated (Oct 2026): the fully device-resident loop for GFN1 (shell charges only; atom-resolved
    /// third order with Gamma_A per atom). Backends without it keep the host-driven GFN1 device loop.
    virtual bool supportsResidentLoopGfn1() const { return false; }
    virtual bool beginResidentLoopGfn1(const Vector& q_sh0, const Vector& q_at0, const Vector& n0_sh,
                                       const Vector& n0_at, const std::vector<double>& gamma3_at,
                                       double Tele, double n_elec, int nocc_pairs,
                                       double alpha, int max_hist, double w0)
    { (void)q_sh0; (void)q_at0; (void)n0_sh; (void)n0_at; (void)gamma3_at; (void)Tele; (void)n_elec;
      (void)nocc_pairs; (void)alpha; (void)max_hist; (void)w0; return false; }
    /* Open shell on the resident loop (Oct 16, 2026, Known Issue #39): call AFTER a successful
     * beginResidentLoop to fill the orbitals as two Fermi fillings (n_alpha, n_beta) over the same
     * eigenvectors, summed (tblite nspin == 1, XTB::occupationsFromEps). Default false: the loop
     * only knows the closed-shell filling and the caller keeps the host-driven loop. */
    virtual bool setResidentOpenShell(double n_alpha, double n_beta) { (void)n_alpha; (void)n_beta; return false; }
    /* X-I1: true if the backend's device integral/SCF/gradient kernels handle d
     * shells. Default false -> the XTB engine routes d systems to the CPU path
     * (m_has_dshell gate). The CUDA backend overrides to true; ROCm/Vulkan keep
     * the CPU fallback until their kernels are ported. Claude Generated. */
    virtual bool supportsDshell() const { return false; }
    virtual bool beginResidentLoop(const Vector& q_sh0, const Eigen::MatrixXd& dp_at0,
                                   const Eigen::MatrixXd& qp_at0, const Vector& q_at0,
                                   const Vector& n0_sh, const Vector& n0_at,
                                   double Tele, double n_elec, int nocc_pairs,
                                   double alpha, int max_hist, double w0)
    { (void)q_sh0; (void)dp_at0; (void)qp_at0; (void)q_at0; (void)n0_sh; (void)n0_at;
      (void)Tele; (void)n_elec; (void)nocc_pairs; (void)alpha; (void)max_hist; (void)w0;
      return false; }
    /// Per-phase device timings (CURCUMA_GPU_PROFILE), "" when unsupported/disabled.
    /// Claude Generated (Sep 2026).
    virtual std::string profileReport() const { return {}; }

    /* ----- Broyden seed preconditioner in the resident loop (Oct 2026) ---- *
     * -scf_precond frag on the device (Claude Generated, docs/SCF_PRECOND.md): the device
     * Broyden of the fully resident loop replaces alpha*F by M*F (linear step and seed) and
     * alpha*dF by M*dF (update vectors u), like BroydenMixer::setStepHook on the host. Call
     * residentSetPreconditioner after beginResidentLoop (which clears it); data == nullptr
     * reactivates the upload already resident under @p tag. The guard runs on ||F||_2 of each
     * update (one scalar to the host); on a hit M is dropped as in BroydenMixer::dropStepHook
     * (keep: history rewritten to the scalar form, otherwise reset), and with @p best the next
     * step starts from the stored device copies x_best + alpha*F_best. Default: unsupported. */
    virtual bool supportsResidentPreconditioner() const { return false; }
    /// True if the device preconditioner also serves the resident GFN1 loop (SCC vector = q_sh).
    /// Claude Generated (Oct 2026, ROCm WP5); default false (CUDA: GFN2 only).
    virtual bool supportsResidentPreconditionerGfn1() const { return false; }
    /// Tag of the M upload resident on the device (0 = none).
    virtual unsigned long long residentPreconditionerTag() const { return 0; }
    /// True if a multi-GPU split (eigensolver or density over several devices) would engage
    /// for a basis of @p nao functions; the device preconditioner is then not used.
    virtual bool multiGpuScfSplit(int nao) const { (void)nao; return false; }
    virtual bool residentSetPreconditioner(const GpuPrecondFlat* data, unsigned long long tag,
                                           GpuBroydenGuardFn guard, bool keep, bool best)
    { (void)data; (void)tag; (void)guard; (void)keep; (void)best; return false; }

    virtual bool residentScfStep(bool fp32, double& dq, double& e_band, double& e_coulomb,
                                 double& e_third, double& e_multipole)
    { (void)fp32; (void)dq; (void)e_band; (void)e_coulomb; (void)e_third; (void)e_multipole;
      return false; }
    /// Claude Generated (Nov 2026): sum over the SCC vector of (x_out - x_in)^2 of the LAST residentScfStep, for
    /// scf_criterion xtb (RMS = sqrt(sum / nat)). Negative = the backend does not provide it (default rule runs).
    virtual double residentLastDqSumSq() const { return -1.0; }
    virtual bool residentLoopCharges(Vector& q_sh, Vector& q_at, Eigen::MatrixXd& dp_at,
                                     Eigen::MatrixXd& qp_at, Vector& eps)
    { (void)q_sh; (void)q_at; (void)dp_at; (void)qp_at; (void)eps; return false; }
    /// Claude Generated (Oct 2026, ROCm WP2): residentScfStep() failed. True lets the caller restart this SCF
    /// from its initial guess on the host-driven loop (the backend records the event for its notice and stops
    /// offering the resident loop); false (default) keeps the failure a hard error.
    virtual bool residentLoopFallback(const std::string& why) { (void)why; return false; }

    /* ----- In-SCF GFN2 D4 atom-potential (Stage 5, Part B2) -------------- *
     * Move the per-iteration dE_D4/dq (XTB::addDispersionPotential) to the
     * device: the host builds the per-atom reference weights W/∂W/∂q once per
     * iteration (D4ParameterGenerator::buildRefWFlat) and the device runs the
     * O(N²) 7×7 contraction × BJ disp_sum. beginDispersion uploads the geometry-
     * fixed reference data once per geometry. Default false → host evaluator. */
    virtual bool supportsDeviceDispersion() const { return false; }
    virtual bool beginDispersion(int nat, const int* Z, const double* sqrtZr4r2,
                                 const int* nref, const double* xyz_bohr,
                                 const double* c6_flat, int c6_flat_len,
                                 double s6, double s8, double a1, double a2, double cutoff)
    { (void)nat; (void)Z; (void)sqrtZr4r2; (void)nref; (void)xyz_bohr; (void)c6_flat;
      (void)c6_flat_len; (void)s6; (void)s8; (void)a1; (void)a2; (void)cutoff; return false; }
    /// Per iteration: host-built W/∂W/∂q (each nat·7) → device dE_D4/dq (nat).
    virtual bool dispersionDedq(int nat, const double* W, const double* dWq, double* dEdq_out)
    { (void)nat; (void)W; (void)dWq; (void)dEdq_out; return false; }
    /// Post-SCF: the whole 2-body D4 (energy + nuclear gradient + dE/dCN + dE/dq) on the
    /// device in one gather, reusing the geometry-fixed reference data from beginDispersion.
    /// Inputs W/dWq/dWc each nat·7 (the converged-charge reference weights + their q/CN
    /// derivatives). Outputs: e_atom (nat; total 2-body E = ½·Σ e_atom — each pair counted
    /// twice by the gather), grad (3·nat, [3*i+k], Eh/Bohr), dEdcn (nat), dEdq (nat). The
    /// host adds ATM + the CN-distribution + the q-response on top. Default false → host
    /// D4Evaluator. Claude Generated.
    virtual bool dispersionGradient(int nat, const double* W, const double* dWq, const double* dWc,
                                    double* e_atom_out, double* grad_out,
                                    double* dEdcn_out, double* dEdq_out)
    { (void)nat; (void)W; (void)dWq; (void)dWc; (void)e_atom_out; (void)grad_out;
      (void)dEdcn_out; (void)dEdq_out; return false; }
    /// Post-SCF: the D4 ATM 3-body (energy + nuclear gradient + dE/dCN) on the device in a
    /// per-atom gather over pairs, reusing the resident geometry + √r4r2 from beginDispersion.
    /// c6 / dc6dcn are the q=0 reference C6 + ∂C6/∂CN matrices (nat·nat, from buildAtmC6Flat).
    /// Outputs: e_atom (nat; total ATM E = ⅓·Σ — each triple counted by its 3 members), grad
    /// (3·nat, [3*i+k], accumulated on top of the 2-body), dEdcn (nat). s9/a1/a2/alp/cutoff are
    /// the D4 ATM params (GFN2: 5.0/0.52/5.0/16.0/25.0). Default false → host computeATM.
    virtual bool dispersionATM(int nat, const double* c6, const double* dc6dcn,
                               double s9, double a1, double a2, double alp, double cutoff,
                               double* e_atom_out, double* grad_out, double* dEdcn_out)
    { (void)nat; (void)c6; (void)dc6dcn; (void)s9; (void)a1; (void)a2; (void)alp; (void)cutoff;
      (void)e_atom_out; (void)grad_out; (void)dEdcn_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G4a): periodic D4 ATM on the device, self-contained (needs no
    /// earlier begin*). Orthorhombic cell L[3] (Bohr), translations trans[3 ntrans] (T = 0 first, the
    /// PBCUtils::LatticeImageList of the ATM cutoff), xyz_bohr [3 nat], r4r2 = sqrt(Z r4r2) per atom, c6/dc6dcn
    /// nat x nat (buildAtmC6Flat). Per-atom gather over the image neighbours of each atom: e_atom (E = 1/3 sum),
    /// grad [3 nat] and dEdcn [nat] (full, not 1/3), vir6 [6 nat] (xx xy xz yy yz zz; Xi += 1/3 sum) when
    /// want_virial. Deterministic (warp per atom, fixed lane order). Default false -> host computeATMPeriodic.
    virtual bool dispersionATMPeriodic(int nat, const double* xyz_bohr, const double* r4r2, const double* c6,
                                       const double* dc6dcn, const double* cell_L, int ntrans, const double* trans,
                                       double cutoff2, double s9, double a1, double a2, double alp, bool want_virial,
                                       double* e_atom_out, double* grad_out, double* dEdcn_out, double* vir6_out)
    { (void)nat; (void)xyz_bohr; (void)r4r2; (void)c6; (void)dc6dcn; (void)cell_L; (void)ntrans; (void)trans;
      (void)cutoff2; (void)s9; (void)a1; (void)a2; (void)alp; (void)want_virial; (void)e_atom_out; (void)grad_out;
      (void)dEdcn_out; (void)vir6_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G3): the periodic GFN2 multipole interaction matrices (Ewald:
    /// reciprocal k list with weights kexp and the P2b factors sd_f/sq_f, direct box translations dtrans) on the
    /// device, self-contained. out18 = 18 host column-major nat x nat blocks (sd 0-2, dd 3-11 as a*3+b, sq 12-17),
    /// written completely except the diagonal self terms, which the host adds. Default false -> host loop.
    virtual bool multipoleMatricesPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* cell_L,
                                           int ndtrans, const double* dtrans, int nrtrans, const double* rtrans,
                                           const double* kexp, double alpha, double dmp3, double dmp5, double sd_f,
                                           double sq_f, double fac, double* const* out18)
    { (void)nat; (void)xyz_bohr; (void)mrad; (void)cell_L; (void)ndtrans; (void)dtrans; (void)nrtrans; (void)rtrans;
      (void)kexp; (void)alpha; (void)dmp3; (void)dmp5; (void)sd_f; (void)sq_f; (void)fac; (void)out18; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5a): the pair loop of the periodic GFN2 multipole gradient
    /// (XTB::addMultipoleGradientPeriodic) on the device, self-contained. Moments atom-major (dp [3 nat], qp [6 nat]).
    /// Outputs grad [3 nat] (Eh/Bohr), dE/d(mrad) [nat], vir9 (Xi_ab, row-major, only with want_virial); fixed-point
    /// accumulation (order independent). Default false -> host blocks.
    virtual bool multipoleGradientPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* q_at,
                                           const double* dp_at, const double* qp_at, const double* cell_L, int ndtrans,
                                           const double* dtrans, int nrtrans, const double* rtrans, const double* kexp,
                                           double alpha, double fac, double sd_f, double sq_f, double dmp3, double dmp5,
                                           bool want_virial, double* grad_out, double* dEdr_out, double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)mrad; (void)q_at; (void)dp_at; (void)qp_at; (void)cell_L; (void)ndtrans;
      (void)dtrans; (void)nrtrans; (void)rtrans; (void)kexp; (void)alpha; (void)fac; (void)sd_f; (void)sq_f;
      (void)dmp3; (void)dmp5; (void)want_virial; (void)grad_out; (void)dEdr_out; (void)vir9_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G4b): after beginDispersion, build the image-summed BJ factor
    /// D(i, j) of the periodic in-SCF D4 dE/dq once per geometry (cell L[3] in Bohr, translations trans[3 ntrans]
    /// with T = 0 first, squared pair cutoff). Default false -> host loop.
    virtual bool beginDispersionImages(int nat, const double* cell_L, int ntrans, const double* trans, double cut2)
    { (void)nat; (void)cell_L; (void)ntrans; (void)trans; (void)cut2; return false; }
    /// Per SCF iteration: dE_D4/dq with the D(i, j) of beginDispersionImages; W/dWq as dispersionDedq.
    virtual bool dispersionDedqPeriodic(int nat, const double* W, const double* dWq, double* dEdq_out)
    { (void)nat; (void)W; (void)dWq; (void)dEdq_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G2): the periodic shell gamma of XTB::buildGammaMatrixPeriodic on
    /// the device, self-contained. Point-charge Ewald matrix A of the atoms (real erfc(a r)/r under the minimum image
    /// for r < r_cut, reciprocal sum over the nk half-space vectors ktab[4 nk] = kx ky kz w as a rank update
    /// (cuBLAS dsyrk), self -2a/sqrt(pi), background -pi/(a^2 V)), then per shell pair A(iat, jat) + the Klopman-Ohno
    /// remainder over the images ko_trans[3 nko] (T = 0 first) within ko_cut + the on-atom hardness. hardness[nsh]
    /// per shell, harmonic = GFN1 average (else arithmetic, GFN2). gamma_out nsh x nsh (symmetric). Default false.
    virtual bool ewaldGammaPeriodic(int nat, const double* xyz_bohr, const double* cell_L, double alpha, double volume,
                                    double r_cut, int nk, const double* ktab, int nsh, const int* sh2at,
                                    const double* hardness, bool harmonic, double gexp, int nko,
                                    const double* ko_trans, double ko_cut, double* gamma_out)
    { (void)nat; (void)xyz_bohr; (void)cell_L; (void)alpha; (void)volume; (void)r_cut; (void)nk; (void)ktab;
      (void)nsh; (void)sh2at; (void)hardness; (void)harmonic; (void)gexp; (void)nko; (void)ko_trans; (void)ko_cut;
      (void)gamma_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5b): energy-weighted density W = C diag(w) C^T (n x n,
    /// column-major) from the eigenvectors left on the device by the resident SCF (finalize), w[ncol] = focc * eps of
    /// the first ncol orbitals (cuBLAS dgemm). Default false -> host GEMM.
    virtual bool energyWeightedDensity(const double* w, int ncol, int n, double* W_colmajor)
    { (void)w; (void)ncol; (void)n; (void)W_colmajor; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5c): CN chain rule of the periodic H0 coordination number
    /// (section 4 of XTB::calculateGradientPeriodic) on the device, self-contained: pairs j < i (j <= i with the
    /// virial) over the images trans[3 ntrans] (T = 0 first) within cut2, rcov [nat] (Bohr), dEdcn [nat]. Outputs
    /// grad [3 nat] (Eh/Bohr, to be added) and vir9 (Xi_ab contribution, row-major, want_virial only); fixed-point
    /// accumulation. gfn1: the single erf-free exponential CN of GFN1, else the GFN2 double exponential.
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5d): periodic xTB repulsion over the images trans[3 ntrans]
    /// (T = 0 first) within cut2 on the device, self-contained; per atom alpha, zeff and kexp (the pair uses kexp_i
    /// only when both atoms carry the light exponent: kexp_pair = light_i && light_j ? kexp_light : kexp). Energy
    /// mode (gradient false): *energy_out = sum over j <= i (self images weight 1/2), rows summed in atom order.
    /// Gradient mode: grad [3 nat] (Eh/Bohr, to be added) for j < i and, with want_virial, vir9 (incl. the self
    /// images with weight 1/2); fixed-point accumulation. Default false -> host loops.
    virtual bool repulsionPeriodic(int nat, const double* xyz_bohr, const double* alpha, const double* zeff,
                                   const int* light, double kexp, double kexp_light, double rexp,
                                   const double* cell_L, int ntrans, const double* trans, double cut2, bool gradient,
                                   bool want_virial, double* energy_out, double* grad_out, double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)alpha; (void)zeff; (void)light; (void)kexp; (void)kexp_light; (void)rexp;
      (void)cell_L; (void)ntrans; (void)trans; (void)cut2; (void)gradient; (void)want_virial; (void)energy_out;
      (void)grad_out; (void)vir9_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H2): point-charge Ewald gradient and real + reciprocal strain
    /// derivative at q_at (ktab = EwaldSum::kVectorTable), and the Klopman-Ohno remainder gradient + virial over the
    /// images of the switch radius. Contributions only (grad 3 nat, vir9). Default false -> host loops.
    virtual bool ewaldGradientPeriodic(int nat, const double* xyz_bohr, const double* q_at, const double* cell_L,
                                       double alpha, double r_cut, int nk, const double* ktab, bool want_virial,
                                       double* grad_out, double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)q_at; (void)cell_L; (void)alpha; (void)r_cut; (void)nk; (void)ktab;
      (void)want_virial; (void)grad_out; (void)vir9_out; return false; }
    virtual bool koGradientPeriodic(int nat, const double* xyz_bohr, int nsh, const int* sh2at, const double* hardness,
                                    bool harmonic, double gexp, const double* q_sh, const double* cell_L, int ntrans,
                                    const double* trans, double cut2, double rcut, bool want_virial, double* grad_out,
                                    double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)nsh; (void)sh2at; (void)hardness; (void)harmonic; (void)gexp; (void)q_sh;
      (void)cell_L; (void)ntrans; (void)trans; (void)cut2; (void)rcut; (void)want_virial; (void)grad_out;
      (void)vir9_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H5): periodic D4 pair term (D4Evaluator::computeEnergyAndGradient-
    /// Periodic) on the device: W/dWq/dWc = D4ParameterGenerator::buildRefWFlat at the zeta charges, nref per atom,
    /// the reference C6 cache of beginDispersion. Outputs the full pair contribution. Default false -> host.
    virtual bool d4PairsPeriodic(int nat, const int* Z, const int* nref, const double* sq_r4r2, const double* xyz_bohr,
                         const double* W, const double* dWq, const double* dWc, double s6, double s8, double a1,
                         double a2, const double* cell_L, int ntrans, const double* trans, double cut2,
                         bool want_virial, double* energy_out, double* grad_out, double* dEdcn_out, double* dEdq_out,
                         double* vir9_out)
    { (void)nat; (void)Z; (void)nref; (void)sq_r4r2; (void)xyz_bohr; (void)W; (void)dWq; (void)dWc; (void)s6; (void)s8;
      (void)a1; (void)a2; (void)cell_L; (void)ntrans; (void)trans; (void)cut2; (void)want_virial; (void)energy_out;
      (void)grad_out; (void)dEdcn_out; (void)dEdq_out; (void)vir9_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H4): periodic GFN1 D3(BJ) (D3 CN over the CN images, weights,
    /// pair sum over the pair images, CN chain rule) on the device; tables of D3ParameterGenerator::buildDeviceTables,
    /// xyz in Bohr, rcov_ang the D3 radii (A). grad_out[3 nat] / vir9_out are the full D3 contributions. Default false.
    virtual bool d3DispersionPeriodic(int nat, const int* Z, const double* xyz_bohr, int nt, const int* atom_type,
                              const double* c6tab, const double* r6tab, const int* nref_tab, const double* refcn_tab,
                              const double* rcov_ang, int nrcov, double s6, double s8, double a1, double a2,
                              double aa_to_au, const double* cell_L, int ncn, const double* cn_trans, double cn_cut2,
                              int npair, const double* pair_trans, double pair_cut2, bool need_gradient,
                              bool want_virial, double* energy_out, double* grad_out, double* vir9_out)
    { (void)nat; (void)Z; (void)xyz_bohr; (void)nt; (void)atom_type; (void)c6tab; (void)r6tab; (void)nref_tab;
      (void)refcn_tab; (void)rcov_ang; (void)nrcov; (void)s6; (void)s8; (void)a1; (void)a2; (void)aa_to_au; (void)cell_L;
      (void)ncn; (void)cn_trans; (void)cn_cut2; (void)npair; (void)pair_trans; (void)pair_cut2; (void)need_gradient;
      (void)want_virial; (void)energy_out; (void)grad_out; (void)vir9_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H3): periodic coordination number over the images of cut2,
    /// rc = rcov_i + rcov_j; mode 0 GFN2 counting, 1 GFN1 (k = 16). Default false -> host loop.
    virtual bool cnPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* cell_L, int ntrans,
                            const double* trans, double cut2, int mode, double* cn_out)
    { (void)nat; (void)xyz_bohr; (void)rcov; (void)cell_L; (void)ntrans; (void)trans; (void)cut2; (void)mode;
      (void)cn_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB B1): dftd4 EN-weighted covalent CN over the images of cut2
    /// (computeD4CovalentCNPeriodic): rad/en are the 119-entry tables of d4CovalentCNTables. Default false -> host.
    virtual bool d4CovalentCnPeriodic(int nat, const int* Z, const double* xyz_bohr, const double* rad, const double* en,
                                      double kn, double k4, double k5, double k6, const double* cell_L, int ntrans,
                                      const double* trans, double cut2, double* cn_out)
    { (void)nat; (void)Z; (void)xyz_bohr; (void)rad; (void)en; (void)kn; (void)k4; (void)k5; (void)k6; (void)cell_L;
      (void)ntrans; (void)trans; (void)cut2; (void)cn_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H1): H0/Pulay gradient over the images (section 2b of
    /// calculateGradientPeriodic) on the device from the resident P and C of this SCF: se[nsh] self-energies,
    /// v_ao[nao] = v_sh + v_at, v_dp[3 nat] / v_qp[6 nat] (atom-major, GFN2 only, multipole), we[ncol] = focc eps
    /// (W built on the device). Outputs are the contributions of 2b (grad 3 nat, dEdcn nat, vir9). Default false.
    virtual bool h0PulayGradientPeriodic(int nat, const double* xyz_bohr, const double* se, const double* v_ao,
                                         const double* v_dp, const double* v_qp, const double* we, int ncol,
                                         const double* cell_L, int ntrans, const double* trans, double cut2,
                                         bool multipole, bool want_virial, double* grad_out, double* dEdcn_out,
                                         double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)se; (void)v_ao; (void)v_dp; (void)v_qp; (void)we; (void)ncol; (void)cell_L;
      (void)ntrans; (void)trans; (void)cut2; (void)multipole; (void)want_virial; (void)grad_out; (void)dEdcn_out;
      (void)vir9_out; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB C1): dE/dCN chain rule of the periodic D4 covalent CN
    /// (addD4CovalentCNGradientPeriodic) on the device: rcov[i] = rad[Z_i] (0 skips the atom), en[i] = EN[Z_i], the
    /// d4CovalentCNTables constants, images of the D4 CN cutoff. Adds nothing itself: grad_out[3 nat] and vir9_out
    /// are the contributions. Default false -> host loop.
    virtual bool d4CnFoldPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* en,
                                  const double* dEdcn, double kn, double k4, double k5, double k6, const double* cell_L,
                                  int ntrans, const double* trans, double cut2, bool want_virial, double* grad_out,
                                  double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)rcov; (void)en; (void)dEdcn; (void)kn; (void)k4; (void)k5; (void)k6;
      (void)cell_L; (void)ntrans; (void)trans; (void)cut2; (void)want_virial; (void)grad_out; (void)vir9_out;
      return false; }
    virtual bool cnChainGradientPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* dEdcn,
                                         const double* cell_L, int ntrans, const double* trans, double cut2,
                                         bool gfn1, bool want_virial, double* grad_out, double* vir9_out)
    { (void)nat; (void)xyz_bohr; (void)rcov; (void)dEdcn; (void)cell_L; (void)ntrans; (void)trans; (void)cut2;
      (void)gfn1; (void)want_virial; (void)grad_out; (void)vir9_out; return false; }
    /// Claude Generated (Oct 2026): potentials of the gradient at the converged charges of the resident loop built on the
    /// device (XtbGpuContext::convergedPotentials) and the gradient that reads them (no host potential, no upload).
    virtual bool prepareConvergedPotentials(bool gfn2) { (void)gfn2; return false; }
    virtual bool gradientResident(const Vector& eps, int nocc_orbs, Matrix& grad_out, Vector& dEdcn_out)
    { (void)eps; (void)nocc_orbs; (void)grad_out; (void)dEdcn_out; return false; }
    /// Claude Generated (Oct 2026): sections 5 (GFN2 direct multipole) and 4 (CN chain rule) of the GPU gradient
    /// on the device (see XtbGpuContext::gradientTailDevice).
    virtual bool gradientTailDevice(int nat, bool is_gfn2, bool with_mp, const double* xyz_bohr,
                                    const double* dEdcn, const double* rcov_au, const double* q_at,
                                    const double* dp_at, const double* qp_at, const double* mrad,
                                    const double* cn, const double* rad, const double* vcn, double dmp3,
                                    double dmp5, double shift, double kexp, double rmax, double* grad_out)
    { (void)nat; (void)is_gfn2; (void)with_mp; (void)xyz_bohr; (void)dEdcn; (void)rcov_au; (void)q_at;
      (void)dp_at; (void)qp_at; (void)mrad; (void)cn; (void)rad; (void)vcn; (void)dmp3; (void)dmp5;
      (void)shift; (void)kexp; (void)rmax; (void)grad_out; return false; }
    /// Claude Generated (Oct 2026): D4 covalent CN and the Hamiltonian CN of the device-built integrals.
    virtual bool d4CovalentCnDevice(int nat, const int* Z, const double* xyz_bohr, const double* rad,
                                    const double* en, double kn, double k4, double k5, double k6, double cutoff,
                                    double* cn_out)
    { (void)nat; (void)Z; (void)xyz_bohr; (void)rad; (void)en; (void)kn; (void)k4; (void)k5; (void)k6;
      (void)cutoff; (void)cn_out; return false; }
    virtual bool downloadCn(double* cn_out, int nat) { (void)cn_out; (void)nat; return false; }
    /// Claude Generated (Oct 2026): xTB repulsion energy on the device (see XtbGpuContext::repulsionEnergyDevice).
    virtual bool repulsionEnergyDevice(int nat, bool is_gfn2, const int* z, const double* xyz_bohr,
                                       const double* alpha, const double* zeff, double kexp, double rexp,
                                       double kexp_light, double* energy_out)
    { (void)nat; (void)is_gfn2; (void)z; (void)xyz_bohr; (void)alpha; (void)zeff; (void)kexp; (void)rexp;
      (void)kexp_light; (void)energy_out; return false; }
    /// Claude Generated (Oct 2026, ROCm WP8b): true lets XTB::Calculation keep the host copies lazy on the resident
    /// loop: no download of the GFN2 multipole integrals (deferred as on CUDA, built on demand by the host
    /// fallbacks) and no post-SCF host potential rebuild while S/H0 are still deferred (it only fed the debug Fock
    /// m_F; the gradient rebuilds or takes the device potentials). Default false (CUDA unchanged).
    virtual bool deferHostCopies() const { return false; }
    /// Claude Generated (Dec 2026): true keeps the converged P and C on the device after every closed-shell resident SCF, not only
    /// after large ones; the accessors download them on demand (XTB::ensureHostWavefunction).
    virtual bool lazyHostWavefunction() const { return false; }
    /// Claude Generated (Oct 2026): GFN1 D3(BJ) dispersion on the device (see XtbGpuContext::d3DispersionDevice).
    virtual bool d3DispersionDevice(int nat, const int* Z, const double* xyz_ang, int nt, const int* atom_type,
                                    const double* c6tab, const double* r6tab, const int* nref_tab,
                                    const double* refcn_tab, const double* rcov_ang, int nrcov,
                                    double s6, double s8, double a1, double a2, double k1, double k2,
                                    double cn_cut_ang, double bohr_per_ang, double fold_unit,
                                    bool need_gradient, double* energy_out, double* grad_out)
    { (void)nat; (void)Z; (void)xyz_ang; (void)nt; (void)atom_type; (void)c6tab; (void)r6tab; (void)nref_tab;
      (void)refcn_tab; (void)rcov_ang; (void)nrcov; (void)s6; (void)s8; (void)a1; (void)a2; (void)k1; (void)k2;
      (void)cn_cut_ang; (void)bohr_per_ang; (void)fold_unit; (void)need_gradient; (void)energy_out;
      (void)grad_out; return false; }
    /// Claude Generated (Oct 2026): the whole post-SCF D4 of GFN2 on the device (weights from the converged
    /// charges, 2-body, ATM incl. its C6 matrices and neighbour list, dE/dCN fold). energy_out = E_2body + E_ATM,
    /// grad_out [3 nat] Eh/Bohr (CN fold included), dEdq_out = dE_2body/dq. Default false -> host flow.
    virtual bool d4PostScfDevice(int nat, const double* q_at, bool with_atm, double s9, double a1, double a2,
                                 double alp, double atm_cutoff, double cn_cutoff, const double* rad,
                                 const double* en, double kn, double k4, double k5, double k6,
                                 double* energy_out, double* grad_out, double* dEdq_out)
    { (void)nat; (void)q_at; (void)with_atm; (void)s9; (void)a1; (void)a2; (void)alp; (void)atm_cutoff;
      (void)cn_cutoff; (void)rad; (void)en; (void)kn; (void)k4; (void)k5; (void)k6; (void)energy_out;
      (void)grad_out; (void)dEdq_out; return false; }
    /// Stage 6 (S6.2b): upload the q-independent D4 reference tables once per
    /// geometry so the fused resident loop rebuilds W/dWq on the device from the
    /// resident SCF charges (no host buildRefWFlat per iteration). Arrays are
    /// length nat (cn/gi/zeff/nref) or nat·7 (refcn/refcovcn/refq).
    virtual bool beginDispersionWeights(const std::vector<double>& cn, const std::vector<double>& gi,
                                        const std::vector<double>& zeff, const std::vector<double>& refcn,
                                        const std::vector<double>& refcovcn, const std::vector<double>& refq,
                                        const std::vector<int>& nref)
    { (void)cn; (void)gi; (void)zeff; (void)refcn; (void)refcovcn; (void)refq; (void)nref; return false; }

    /* ----- Full device GFN2 potential build (Stage 5, Part B3/B4) -------- *
     * Build the WHOLE per-iteration potential (γ·q_sh + shell third-order +
     * multipole v_dp/v_qp/v_at scalar shift + in-SCF D4) on the device, folded
     * straight into the Fock + eigensolve, so the SCF loop uploads only the mixed
     * q_sh/dp_at/qp_at (+ host D4 reference weights) instead of v_ao. beginPotential
     * uploads the geometry-fixed multipole interaction matrices + third-order
     * hardness once per geometry. Default false → the host builds the potential. */
    virtual bool supportsDevicePotential() const { return false; }
    virtual bool beginPotential(int nat, int nsh,
                                const double* amat_sd, const double* amat_dd,
                                const double* amat_sq, const double* dkernel,
                                const double* qkernel, const double* gamma3)
    { (void)nat; (void)nsh; (void)amat_sd; (void)amat_dd; (void)amat_sq;
      (void)dkernel; (void)qkernel; (void)gamma3; return false; }
    /// Device potential without the stored multipole interaction matrices (the backend
    /// rebuilds them from geometry + damping radii). Claude Generated (Sep 2026).
    /// Why the last begin*/step call returned false, when the backend can say. Empty
    /// otherwise. Claude Generated (Sep 2026).
    virtual std::string lastError() const { return {}; }
    virtual bool supportsOnTheFlyMultipole() const { return false; }
    /// Claude Generated (Oct 2026, ROCm WP11): in the automatic choice (`-gpu_multipole_otf auto`, no
    /// CURCUMA_GPU_MP_OTF) keep the stored interaction matrices for this atom count although the 1 GB rule asks for
    /// the on-the-fly path (the ROCm stored limit is 4 GB). Default false: the 1 GB rule (CUDA unchanged).
    virtual bool preferStoredMultipole(int nat) const { (void)nat; return false; }
    /// Claude Generated (Dec 2026): in the automatic choice rebuild the interaction matrices at every size (Intel GPUs:
    /// reading 18 nat^2 stored doubles costs more than evaluating the pairs). Default false: the 1 GB rule.
    virtual bool preferOnTheFlyMultipole() const { return false; }
    /// Claude Generated (Oct 2026): the stored multipole interaction matrices are built on the device from the
    /// geometry (no host matrices); needs setupMultipole(..., defer_amat) on the host side.
    virtual bool supportsStoredMultipoleOnDevice() const { return false; }
    virtual bool beginPotentialStored(int nat, int nsh, const double* xyz_bohr, const double* mrad,
                                      double dmp3, double dmp5, const double* dkernel, const double* qkernel,
                                      const double* gamma3)
    { (void)nat; (void)nsh; (void)xyz_bohr; (void)mrad; (void)dmp3; (void)dmp5; (void)dkernel; (void)qkernel;
      (void)gamma3; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB R2): periodic GFN2 device potential from the periodic gamma and
    /// multipole matrices that ewaldGammaPeriodic / multipoleMatricesPeriodic left on the device for this geometry and
    /// the periodic D4 images of beginDispersionImages (the dE/dq gather of dispersionDedqPeriodic); uploads only the
    /// on-site kernels and the shell third-order hardness. Default false -> host potential.
    virtual bool beginPotentialPeriodic(int nat, int nsh, const double* dkernel, const double* qkernel,
                                        const double* gamma3)
    { (void)nat; (void)nsh; (void)dkernel; (void)qkernel; (void)gamma3; return false; }
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB R4): the converged potentials of the resident loop (device
    /// convergedPotentials: gamma q_sh + third order, multipole, D4 dE/dq at the output charges/moments) downloaded
    /// into v_sh (nsh), v_at (nat), v_dp (3 x nat), v_qp (6 x nat). Default false -> host rebuild.
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB R5): the periodic gamma (nsh x nsh) of this geometry is resident
    /// (ewaldGammaPeriodic kept its device copy). Default false.
    virtual bool periodicGammaResident(int nsh) const { (void)nsh; return false; }
    /// Claude Generated (Nov 24, 2026, ROCm parity A3): false for a periodic device stage (token of the stage table in
    /// docs/WP-PERIODIC-XTB.md "Stage tokens") that this backend does not implement by design (ROCm: ints,
    /// devpot). The host path of that stage then runs without a GPU fallback count, as every host-only part of the
    /// periodic path does; a device call that fails is still counted. Default true (CUDA implements every stage).
    virtual bool periodicStageOnDevice(const char* token) const { (void)token; return true; }
    virtual bool downloadConvergedPotentials(Vector& v_sh, Vector& v_at, Eigen::MatrixXd& v_dp, Eigen::MatrixXd& v_qp)
    { (void)v_sh; (void)v_at; (void)v_dp; (void)v_qp; return false; }
    virtual bool beginPotentialOnTheFly(int nat, int nsh, const double* xyz_bohr,
                                        const double* mrad, double dmp3, double dmp5,
                                        const double* dkernel, const double* qkernel,
                                        const double* gamma3)
    { (void)nat; (void)nsh; (void)xyz_bohr; (void)mrad; (void)dmp3; (void)dmp5;
      (void)dkernel; (void)qkernel; (void)gamma3; return false; }
    /// q_sh (nsh), dp_at (3×nat), qp_at (6×nat) are the mixed SCC input; W/dWq
    /// (each nat·7) the host-built D4 reference weights at those charges. Builds
    /// the potential + Fock on the device and writes the eigenvalues to eps.
    virtual bool solvePotential(const Vector& q_sh, const Eigen::MatrixXd& dp_at,
                                const Eigen::MatrixXd& qp_at, const std::vector<double>& W,
                                const std::vector<double>& dWq, Vector& eps,
                                bool fp32 = false, int n_eig = 0)
    { (void)q_sh; (void)dp_at; (void)qp_at; (void)W; (void)dWq; (void)eps;
      (void)fp32; (void)n_eig; return false; }
    /// Claude Generated (Oct 2026, ROCm WP1): solvePotential() failed inside the SCF. True lets the caller build
    /// this and every later potential of the SCF on the host (the backend records the event for its notice);
    /// false (default) keeps the failure a hard error.
    virtual bool devicePotentialFallback(const std::string& why) { (void)why; return false; }

    /* ----- WP4b: in-SCF implicit solvation on the device potential path ----- *
     * When supported, beginSolvation uploads the nat×nat Born matrix B (keps-scaled,
     * symmetric) once per geometry so the device potential build adds v_at += B·q_at
     * (GFN2 Mulliken). Lets GFN2+solvent use the fully device-resident loop instead
     * of the WP4a host-driven fallback. Default false → host-driven path. */
    virtual bool supportsDeviceSolvation() const { return false; }
    virtual bool beginSolvation(int nat, const double* born_mat)
    { (void)nat; (void)born_mat; return false; }
    /// Claude Generated (Oct 2026, ROCm WP6): the GFN1 resident loop with ALPB/GBSA. GFN1 uses q_solute =
    /// q_at + cm5, so the device adds v_at += B q_at + v_shift with v_shift = B cm5 (geometry-only). Called after
    /// beginResidentLoopGfn1; false keeps the host-driven loop. Default false (CUDA: GFN1 + solvent stays there).
    virtual bool supportsDeviceSolvationGfn1() const { return false; }
    virtual bool beginSolvationGfn1(int nat, const double* born_mat, const double* v_shift)
    { (void)nat; (void)born_mat; (void)v_shift; return false; }

    /// Claude Generated (Dec 2026): GFN2 potential (Coulomb, third order, multipoles, D4) of the given charges and moments, built on the device after
    /// beginPotential*() and returned: the host-driven loop with spin polarisation, COSMO or CPCM adds its own terms to it.
    virtual bool supportsPotentialDownload() const { return false; }
    virtual bool potentialFromDevice(const Vector& q_sh, const Eigen::MatrixXd& dp_at, const Eigen::MatrixXd& qp_at, const std::vector<double>& W,
                                     const std::vector<double>& dWq, Vector& v_sh, Vector& v_at, Eigen::MatrixXd& v_dp, Eigen::MatrixXd& v_qp)
    { (void)q_sh; (void)dp_at; (void)qp_at; (void)W; (void)dWq; (void)v_sh; (void)v_at; (void)v_dp; (void)v_qp; return false; }

    /* ----- Spin polarisation on the host-driven device loop (Nov 2026) --------------------- *
     * Claude Generated (docs/SPIN_POLARISATION.md, section GPU). -xtb.spin_polarization with
     * -spin N > 0: the host builds the charge potential v_ao and the spin potential u_ao
     * (u_l = sum_l' W_ll' m_l', expanded to AOs); the device solves the alpha Fock matrix
     * (potential v - u) and the beta one (v + u), keeps both orbital sets, and builds P = Pa + Pb
     * and Pm = Pa - Pb from the host Fermi fillings of the two channels. A backend without it
     * (ROCm, Vulkan) keeps false and XTB::Calculation stops with an error. */
    virtual bool supportsSpinPolarization() const { return false; }
    /// Claude Generated (Dec 2026): called before every solveSpin(); first = first iteration of an SCF. true: the backend runs each spin with orbitals
    /// of its own through its rotation steps; solveSpin() then makes the densities too, densitySpin() ignores the occupations of the host, and
    /// finalizeSpin() may be called at any time until the next SCF. Default: two full eigensolves per iteration.
    virtual bool useSpinChannels(double n_alpha, double n_beta, double Tele, double last_dq, bool first)
    { (void)n_alpha; (void)n_beta; (void)Tele; (void)last_dq; (void)first; return false; }
    /// Both eigensolves. v_dp/v_qp: GFN2 multipole potentials (nullptr for GFN1). eps_a/eps_b ascending.
    virtual bool solveSpin(const Eigen::VectorXd& v_ao, const Eigen::VectorXd& u_ao,
                           const Eigen::MatrixXd* v_dp, const Eigen::MatrixXd* v_qp,
                           Vector& eps_a, Vector& eps_b, bool fp32)
    { (void)v_ao; (void)u_ao; (void)v_dp; (void)v_qp; (void)eps_a; (void)eps_b; (void)fp32; return false; }
    /// Densities of both channels; pop_ao from P, spop_ao(mu) = sum_nu Pm_mu,nu S_mu,nu, band = Tr(P H0).
    virtual bool densitySpin(const Eigen::VectorXd& occ_a, int ncol_a, const Eigen::VectorXd& occ_b, int ncol_b,
                             Eigen::VectorXd& pop_ao, Eigen::VectorXd& spop_ao, double& band)
    { (void)occ_a; (void)ncol_a; (void)occ_b; (void)ncol_b; (void)pop_ao; (void)spop_ao; (void)band; return false; }
    /// Converged P, Pm and both orbital sets to the host.
    virtual bool finalizeSpin(Matrix& P, Matrix& Pm, Matrix& Ca, Matrix& Cb)
    { (void)P; (void)Pm; (void)Ca; (void)Cb; return false; }
    /// Orbital energies that belong to the orbitals finalizeSpin() returned; false: those of the last solveSpin() (Claude Generated, Dec 2026).
    virtual bool finalSpinEnergies(Vector& eps_a, Vector& eps_b) { (void)eps_a; (void)eps_b; return false; }
    /// Device W for the next gradient(): sum_s C_s diag(we_s) C_s^T - 1/2 Pm o (u_mu + u_nu), we_s = f_s eps_s.
    virtual bool spinWeightedDensity(const Vector& we_a, int ncol_a, const Vector& we_b, int ncol_b,
                                     const Vector& u_ao)
    { (void)we_a; (void)ncol_a; (void)we_b; (void)ncol_b; (void)u_ao; return false; }
};

/* ------------------------------------------------------------------------- *
 *  Unified xTB solver.  A single class, parametrised by MethodType, covering
 *  GFN1-xTB and GFN2-xTB.  Implementation is distributed across the files
 *     xtb_native.cpp    — public API, SCF driver, glue
 *     xtb_h0.cpp        — bare Hamiltonian, overlap, multipole integrals
 *     xtb_coulomb.cpp   — isotropic second-order (shell-resolved)
 *     xtb_multipole.cpp — GFN2-only damped dipole / quadrupole interactions
 *     xtb_thirdorder.cpp— on-site third-order (shell-res. GFN2, atom GFN1)
 *     xtb_scf.cpp       — SCF iterator + DIIS mixer
 *  matching tblite's module split.
 * ------------------------------------------------------------------------- */

// Map a solvation-model name to the internal code (0=none, 1=CPCM, 2=GBSA, 3=ALPB, 4=COSMO).
// Accepts descriptive names (preferred, case-insensitive) and the legacy numeric
// codes for backward compatibility. Returns -1 for an unrecognised value.
// Claude Generated (June 2026).
inline int solventModelCode(const std::string& s)
{
    std::string t;
    t.reserve(s.size());
    for (char c : s) t += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (t == "none" || t == "0" || t == "gas" || t == "vacuum") return 0;
    if (t == "cpcm" || t == "1")                                return 1;
    if (t == "gbsa" || t == "gb" || t == "2")                   return 2;
    if (t == "alpb" || t == "3")                                return 3;
    if (t == "cosmo" || t == "ddcosmo")                         return 4;   // native ddCOSMO (Nov 2026), xtb --cosmo
    if (t == "cpcmx" || t == "cpcm-x" || t == "5")              return 5;   // CPCM-X (Nov 2026), xtb --cpcmx: conductor COSMO SCF here, post-SCF in NativeXtbMethod
    return -1;
}

class XTB : public QMInterface {
public:
    explicit XTB(MethodType method);
    ~XTB() override;

    // QMInterface API
    using QMInterface::InitialiseMolecule;   // unhide base-class overloads (Mol& / Mol*)
    bool   InitialiseMolecule() override;
    double Calculation(bool gradient = false) override;

    // Properties
    MethodType method() const { return m_method; }
    std::string methodName() const { return ::curcuma::xtb::methodName(m_method); }

    Vector  getCharges() const { return m_wfn.q_at; }
    Vector  getShellCharges() const { return m_wfn.q_sh; }
    Matrix  dipoleMoments() const { return m_wfn.dp_at; }       // GFN2 atomic dipoles, 3 x nat (P4 probes)
    Matrix  quadrupoleMoments() const { return m_wfn.qp_at; }   // GFN2 atomic quadrupoles, 6 x nat, traceless
    // GFN2 component audit (Claude Generated): reference shell occupations
    // n0_sh (length nsh). Built in buildReferenceOccupations() from the gfn1_
    // / gfn2_params reference_occ tables. Exposing this lets diagnostics
    // reconstruct q_sh from external (tblite) shell populations without
    // mirroring the params table.
    Vector  getReferenceShellOccupations() const { return m_wfn.n0_sh; }
    // Reference atom occupations n0_at (length nat). Feeds the device atomic-charge
    // reduction q_at(A)=n0_at(A)−Σ pop_ao (Stage 5, Part B1). Claude Generated.
    Vector  getReferenceAtomOccupations() const { return m_wfn.n0_at; }
    // GFN2 in-SCF D4 atom-potential dE_D4/dq at the given charges, on the active
    // path (device when a GPU backend supports it, else the host evaluator). The
    // body addDispersionPotential folds into pot.v_at; exposed for the Stage-5
    // Part-B2 component test (device-vs-host at a frozen q). Claude Generated.
    bool computeD4PotentialDedq(const Vector& q_at, Vector& dEdq) const;  // xtb_native.cpp
    // Stage 6 (S6.2b) validation passthroughs (Claude Generated). buildD4RefWFlat:
    // the host reference per-atom D4 weights W/dWq (= D4ParameterGenerator::
    // buildRefWFlat at q). exportD4RefWDeviceData: the q-independent per-atom
    // reference tables the device kernel rebuilds W/dWq from. Both require a prior
    // GFN2 Calculation (m_d4_generator prepared); no-op if it is null.
    void buildD4RefWFlat(const Vector& q, std::vector<double>& W,
                         std::vector<double>& dWq) const;                 // xtb_native.cpp
    void exportD4RefWDeviceData(std::vector<double>& cn, std::vector<double>& gi,
                                std::vector<double>& zeff, std::vector<double>& refcn,
                                std::vector<double>& refcovcn, std::vector<double>& refq,
                                std::vector<int>& nref) const;            // xtb_native.cpp
    Vector  getOrbitalEnergies() const { if (m_carry_pending) const_cast<XTB*>(this)->carryEigenvectors(false); return m_local_last ? Vector() : m_wfn.eps; }
    Matrix  getMOCoefficients() const { const_cast<XTB*>(this)->ensureHostWavefunction(); const_cast<XTB*>(this)->carryEigenvectors(); return m_wfn.C; }
    Matrix  MolecularOrbitals() const { const_cast<XTB*>(this)->ensureHostWavefunction(); const_cast<XTB*>(this)->carryEigenvectors(); return m_mo; }
    Vector  Energies() const { if (m_carry_pending) const_cast<XTB*>(this)->carryEigenvectors(false); return m_energies; }
    int     NumElectrons() const { return m_num_electrons; }
    Matrix  getDensity() const { const_cast<XTB*>(this)->ensureHostWavefunction(); const_cast<XTB*>(this)->completeDensity(); return m_wfn.P; }
    // Converged per-iteration SCC energy components (Eh), cached from the last
    // SCF iteration. Reference for the device SCC-energy reductions (Stage 6,
    // S6.3). Claude Generated.
    double  getECoulombShell() const { return m_E_coulomb_shell; }
    double  getEThirdOrder()   const { return m_E_third_order; }
    double  getEMultipole()    const { return m_E_multipole; }
    const Matrix& getOverlap() const { ensureHostIntegrals(); return m_S; }
    // Bare Hamiltonian H0 (CN-shifted self-energies × hscale × overlap), the
    // reference for the Stage-3b GPU overlap/H0 validation. Claude Generated.
    const Matrix& getBareHamiltonian() const { ensureHostIntegrals(); const_cast<XTB*>(this)->completeH0(); return m_H0; }
    // Shell-resolved Coulomb γ matrix (nsh×nsh), the reference for the Stage-3c
    // GPU gamma validation. Claude Generated.
    const Eigen::MatrixXd& getGammaMatrix() const { ensureHostIntegrals(); return m_gamma; }
    // GFN2 dipole (3) / traceless quadrupole (6) AO integral matrices (nao×nao),
    // the reference for the Stage-3d GPU multipole-integral validation. Built by
    // setupMultipole. Claude Generated.
    const std::array<Eigen::MatrixXd, 3>& getDipoleIntegrals() const { const_cast<XTB*>(this)->ensureHostMultipoleIntegrals(); return m_dp_int; }
    const std::array<Eigen::MatrixXd, 6>& getQuadrupoleIntegrals() const { const_cast<XTB*>(this)->ensureHostMultipoleIntegrals(); return m_qp_int; }
    const Matrix& getFock()    const { const_cast<XTB*>(this)->completeFock(); return m_F; }
    double  getHOMOEnergy() const;
    double  getLUMOEnergy() const;
    double  getHOMOLUMOGap() const;
    double  getElectronicEnergy() const { return m_E_electronic; }
    double  getRepulsionEnergy() const  { return m_E_repulsion;  }

    // Geometry update with cache invalidation
    bool UpdateMolecule(const Matrix& geometry) override;

    // Energy component accessors (for wrapper decomposition)
    double getCoulombShellEnergy() const { return m_E_coulomb_shell; }
    double getThirdOrderEnergy() const   { return m_E_third_order; }
    double getMultipoleEnergy() const    { return m_E_multipole; }
    double getHalogenBondEnergy() const  { return m_E_halogen_bond; }
    double getDispersionEnergy() const   { return m_E_dispersion; }
    double getEntropyEnergy() const      { return m_E_entropy; }
    double getTotalEnergy() const        { return m_E_total; }

    nlohmann::json getEnergyDecomposition() const;
    int getNumElectrons() const { return static_cast<int>(m_wfn.nocc); }

    // API compatibility for the NativeXtbMethod wrapper
    Vector getPartialCharges() const { return getCharges(); }
    /// The active implicit-solvation model (nullptr in the gas phase). Claude Generated (Nov 2026, CPCM-X segments).
    const ImplicitSolvationModel* solvationModel() const { return m_solvation.get(); }
    Vector getCoordinationNumbers() const { return m_coordination_numbers; }

    /* ----- periodic cell (WP-PERIODIC-XTB, Claude Generated Nov 2026; xtb_periodic.cpp) -----
     * setPeriodicCell: orthorhombic lattice matrix in Angstrom (Mol::m_unit_cell); a non-orthorhombic
     * cell is refused (false, message in `error`), the previous state is kept. clearPeriodicCell()
     * returns to the vacuum path. Stage P1: only the classical terms (CN, repulsion, halogen bond,
     * D3/D4) read the cell; the electronic part follows in P2 (docs/WP-PERIODIC-XTB.md). */
    bool setPeriodicCell(const Eigen::Matrix3d& cell_angstrom, std::string& error);
    void clearPeriodicCell() { m_pbc = false; m_cell_bohr = PBCUtils::OrthoCell{}; m_cn_cache_valid = false; }
    bool hasPeriodicCell() const { return m_pbc; }
    const PBCUtils::OrthoCell& periodicCellBohr() const { return m_cell_bohr; }
    // P4 of the gap closure (Claude Generated, Nov 23, 2026): an invalid pbc_* value is an error (std::invalid_argument,
    // like scf_criterion), no longer silently replaced by the default.
    void setPbcIntegralCutoff(double bohr) {
        if (!(bohr >= 0.0)) throw std::invalid_argument("pbc_integral_cutoff_bohr must be >= 0 (0 = tblite rule), got " + std::to_string(bohr));
        m_pbc_integral_cutoff = bohr;
    }
    void setPbcEwaldTolerance(double eps) {
        if (!(eps > 0.0 && eps < 1.0)) throw std::invalid_argument("pbc_ewald_tolerance must lie in (0, 1), got " + std::to_string(eps));
        m_pbc_ewald_tolerance = eps;
    }
    void setPbcEwaldRCut(double bohr) {
        if (!(bohr >= 0.0)) throw std::invalid_argument("pbc_ewald_r_cut_bohr must be >= 0 (0 = automatic), got " + std::to_string(bohr));
        m_pbc_ewald_r_cut = bohr;
    }
    void setPbcCoulombSwitch(double bohr) {
        if (!(bohr > 1.0)) throw std::invalid_argument("pbc_coulomb_switch_bohr must be > 1 Bohr (the quintic switch spans the last Bohr), got " + std::to_string(bohr));
        m_pbc_coulomb_switch = bohr;
    }
    void setPbcMultipoleTbliteFactors(bool on) { m_pbc_mp_tblite_factors = on; }   // P2b/P4: -xtb.pbc_multipole_tblite_factors
    double pbcEwaldAlphaUsed() const { return m_pbc_ewald_alpha_used; }
    int pbcEwaldKVectorsUsed() const { return m_pbc_ewald_nk_used; }
    /* P4 (Claude Generated, Nov 2026): atomic virial Xi_ab = -dE/d(eps_ab) at fixed fractional coordinates (Eh),
     * of the complete periodic energy (every image sum, Ewald real/reciprocal/background, Pulay terms through the
     * strain derivative of the image integrals). Computed with the gradient when setWantVirial(true) and a cell
     * is set; virialValid() is false otherwise. Pressure: P = (2 K + tr Xi) / (3 V). */
    void setWantVirial(bool v) { m_want_virial = v; }
    bool virialValid() const { return m_virial_valid; }
    const Eigen::Matrix3d& virial() const { return m_virial; }
    /// New orthorhombic cell between two calls (barostat); image lists, Ewald parameters and cutoff boxes are
    /// rebuilt from the cell at every Calculation(), nothing is frozen (docs/WP-PERIODIC-XTB.md P4).
    bool updateCell(const Eigen::Matrix3d& cell_angstrom, std::string& error) { return setPeriodicCell(cell_angstrom, error); }
    // Test hooks (P1, Claude Generated): the classical terms at the current geometry and cell, so the
    // periodic image sums can be checked term by term (supercell scaling, vacuum limit, brute force)
    // before the SCF is periodic. dispersionEnergyNow() evaluates D3 (GFN1) or D4 (GFN2) at the given
    // atomic charges (D4 zeta weighting; ignored by D3) and leaves the gradient in dispersionGradientNow().
    double repulsionEnergyNow() const { return calcRepulsionEnergy(); }
    double halogenBondEnergyNow() const { return calcHalogenBondEnergy(); }
    Vector coordinationNumbersNow() const { m_cn_cache_valid = false; return computeCoordinationNumbers(); }
    double dispersionEnergyNow(const Vector& q_at, bool gradient);
    const Matrix& dispersionGradientNow() const { return m_disp_gradient; }
    const Eigen::Matrix3d& dispersionVirialNow() const { return m_disp_virial; }   // P4 probe (with gradient = true)
    // P4 probes of the GFN2 multipole electrostatics at given atomic moments (q, dipoles 3 x nat, quadrupoles
    // 6 x nat): energy at a (strained) cell and geometry with the current damping radii and the current Ewald
    // parameters (matrices rebuilt), and the analytic virial of the same term. Needs a converged Calculation first.
    double multipoleEnergyProbe(const Eigen::Matrix3d& cell_angstrom, const Matrix& geometry_angstrom,
                                const Vector& q, const Matrix& dp, const Matrix& qp);
    Eigen::Matrix3d multipoleVirialProbe(const Vector& q, const Matrix& dp, const Matrix& qp);

    // --- CPSCF / Z-vector public API (Phase 3b) ---

    // Orbital-Hessian matrix-vector product A·z = (ε_a−ε_i)·z + K·z.
    // K is the SCC coupling kernel: δP → δq/δmultipole → δv → δF → occ-virt block.
    // z_ov: nocc × nvirt, returns A·z of same shape.
    Matrix applyOrbitalHessian(const Matrix& z_ov) const;  // xtb_response.cpp

    // Preconditioned CG solver for A·z = rhs_ov.
    // Preconditioner: 1/(ε_a−ε_i). Tolerance 1e-10, max 200 iterations.
    Matrix solveZVector(const Matrix& rhs_ov) const;       // xtb_response.cpp

    // Mulliken charge-response gradient: folds Σ_A dEdq(A)·∂q_A/∂x into grad_out
    // (Eh/Bohr) via the CPSCF/Z-vector. Isotropic GFN2 (multipole-Pulay deferred,
    // Phase 3b-4). grad_out is accumulated into, not overwritten.
    void computeMullikenChargeResponse(const Vector& dEdq,
                                       Matrix& grad_out) const; // xtb_response.cpp

    // H0-free delta-Fock from a potential perturbation δpot (public for test access).
    Matrix buildFockFromPotential(const Potential& dpot) const; // xtb_scf.cpp

    // Mulliken charges and multipoles from a density perturbation δP (public for tests).
    void mullikenFromDensity(const Matrix& dP,
                             Vector& dq_sh, Vector& dq_at,
                             Eigen::MatrixXd& ddp_at,
                             Eigen::MatrixXd& dqp_at) const; // xtb_scf.cpp

    /**
     * @brief Jacobian J = G'(x*) - I of the SCC fixed-point map by linear response, without a new
     *        eigensolve per column (Claude Generated, Oct 2026; xtb_response.cpp).
     *
     * GFN1 or GFN2, closed shell. x = [q_sh | dp | qp] for GFN2, [q_sh] for GFN1 (packSCC layout in Calculation()). One eigensolve at v(x*),
     * then for every column k: dv = dv/dx_k (central difference of the potential alone), dF in the
     * MO basis, dP_pq = w_pq dF_pq with w_pq = (f_p - f_q)/(eps_p - eps_q) (Fermi derivative for
     * degenerate pairs, chemical-potential shift for a fixed electron count), Mulliken/multipole
     * projection of dP. Changes m_wfn and m_pot (the caller restores them). Row-major dim x dim,
     * row = output component, same convention as numericalScfJacobian.
     * @return false with @p err set if a precondition fails.
     */
    bool computeScfJacobianResponse(const Vector& x_star, PrecondMatrix& J, std::string& err);
    /// SCC vector x (q_sh, then GFN2 dp and qp component-wise over atoms, as packSCC in Calculation()) into m_wfn;
    /// q_at is rederived from q_sh (Claude Generated, Oct 2026).
    void unpackSccVector(const Vector& x);
    /// In-SCF potential of the SCC vector x (Coulomb, third order, GFN2 multipoles and D4, solvation),
    /// the potential part of the fixed-point map; sets m_wfn charges to x (Claude Generated, Oct 2026).
    Potential scfPotentialAt(const Vector& x);

    // Convergence
    bool isConverged() const { return m_scf_converged; }
    int  scfIterations() const { return m_scf_iterations; }

    // Hard-error state (Claude Generated): set on genuine solve failures
    // (eigensolver/Cholesky breakdown, singular overlap, NaN/Inf) — distinct from a
    // benign max-iteration non-convergence, which still yields a usable energy. A
    // caller must refuse to consume the energy/gradient when hasError() is true.
    bool hasError() const { return m_has_error; }
    const std::string& errorMessage() const { return m_error_message; }

    // D4 charge-response source: "eeq" (single-shot dftd4 EEQ, default) or
    // "mulliken" (GFN2 SCF charges + CPSCF response). Set by the wrapper.
    void setD4ChargeSource(const std::string& s) { m_d4_charge_source = s; }
    const std::string& d4ChargeSource() const { return m_d4_charge_source; }

    // Implicit-solvation config (set by the wrapper from the `xtb` scope).
    void setSolvent(const std::string& s) { m_solvent = s; }
    const std::string& solventName() const { return m_solvent; }
    void setSolventModel(int m) { m_solvent_model = m; }
    // Name-based overload (preferred): "none"/"cpcm"/"gbsa"/"alpb" (case-insensitive),
    // numeric codes still accepted. An unrecognised name is ignored (keeps current).
    void setSolventModel(const std::string& name) {
        int c = solventModelCode(name);
        if (c >= 0) m_solvent_model = c;
    }
    void setSolventEpsilon(double e) { m_solvent_epsilon = e; }
    /// ddCOSMO discretisation (solvent_model cosmo): surface grid points, lmax, solver threshold, switch width.
    /// Claude Generated (Nov 2026).
    void setCosmoSettings(int nang, int lmax, double conv, double eta)
    {
        if (nang > 0) m_cosmo_nang = nang;
        if (lmax > 0) m_cosmo_lmax = lmax;
        if (conv > 0.0) m_cosmo_conv = conv;
        if (eta > 0.0) m_cosmo_eta = eta;
    }
    /// Reference state of the solvation free energy (gsolv, bar1M, reference); validated in InitialiseMolecule. Claude Generated (Nov 2026).
    void setSolventState(const std::string& s) { m_solvent_state = s; }

    // Tighten the SCF convergence threshold (for FD charge-response validation).
    void setScfThreshold(double t) { m_scf_threshold = t; }
    double scfThreshold() const { return m_scf_threshold; }   // Claude Generated (Nov 2026)
    /// Claude Generated (Nov 2026): the convergence limit the SCF test works at: scf_threshold for the default rule,
    /// the RMS limit (1e-4*acc GFN2, 2e-5*acc GFN1) for scf_criterion xtb. The GPU FP32 switch point must not lie below it.
    double scfConvergenceLimit() const
    { return m_scf_criterion_xtb ? (m_method == MethodType::GFN2 ? 1.0e-4 : 2.0e-5) * m_scf_accuracy : m_scf_threshold; }

    /* ----- SCF convergence controls (Claude Generated) -------------------- *
     * Set by the GFN1/GFN2 wrappers from the `xtb` config scope. Defaults
     * reproduce the historic DIIS behaviour, so unset = no change.          */
    void setScfMode(ScfMode m)            { m_scf_mode = m; }
    void setScfMode(const std::string& s) { m_scf_mode = parseScfMode(s); }
    void setScfDamping(double d)          { m_scf_damping = d; }
    // Claude Generated (Nov 2026): opt-in xtb convergence rule (scf_criterion xtb), see the SCF loop.
    void setScfCriterion(const std::string& s) {
        if (s == "default")  m_scf_criterion_xtb = false;
        else if (s == "xtb") m_scf_criterion_xtb = true;
        else throw std::invalid_argument("scf_criterion must be 'default' or 'xtb', got '" + s + "'");
    }
    void setScfAccuracy(double a)         { if (a > 0.0) m_scf_accuracy = a; }
    bool scfCriterionXtb() const          { return m_scf_criterion_xtb; }
    void setScfMaxIter(int n)             { if (n > 0) m_scf_max_iter = n; }
    void setDiisStart(int n)              { if (n >= 0) m_diis_start = n; }
    void setDiisSubspace(int n)           { if (n >= 2) m_diis_subspace = n; }
    void setLevelShift(double b)          { m_level_shift = b; }
    void setScfGuess(const std::string& g){ m_scf_guess = g; }
    void setScfAllowUnconverged(bool b){ m_scf_allow_unconverged = b; }
    // Opt-in: build the 4s/4p shells from xtb's older STO-6G tables instead of
    // tblite's (K, Ca, Ge-Kr only). See STO_CGTO.hpp pAlpha6_legacy_4s.
    void setSto6gLegacy4sp(bool b)        { m_sto6g_legacy_4sp = b; }
    // D4 three-body (ATM) real-space cutoff in Bohr; <= 0 = automatic (d4AtmCutoffEffective).
    // tblite uses 25.0 (the default, since tblite is curcuma's reference for GFN1/GFN2), xtb
    // passes 40.0. Set 40.0 to reproduce the xtb binary on molecules extending past ~25 Bohr.
    void setD4AtmCutoff(double c)         { m_d4_atm_cutoff = c > 0.0 ? c : 0.0; }
    // D4 two-body real-space cutoff in Bohr (non-periodic); <= 0 = automatic. 50.0 = tblite;
    // the xtb 6.7.1 GFN2 energy uses 72.0 (build_wdispmat), its gradient 60.0. Claude Generated (Nov 2026).
    void setD4PairCutoff(double c)        { m_d4_pair_cutoff = c > 0.0 ? c : 0.0; }
    /// Claude Generated (Nov 2026, Known Issue #47): the D4 cutoffs in use. An explicit value wins;
    /// otherwise tblite's 25 (ATM) / 50 (pair) Bohr, or xtb 6.7.1's 40 / 72 Bohr when the xtb-compatible
    /// convergence rule (scf_criterion xtb) is on and no cell is set. Energy, gradient and the in-SCF
    /// dE/dq all read the same value, so the surface stays consistent (xtb itself takes its pair
    /// gradient at 60 Bohr; curcuma uses 72 for both and stays FD-consistent).
    double d4AtmCutoffEffective() const
    { return m_d4_atm_cutoff > 0.0 ? m_d4_atm_cutoff : ((m_scf_criterion_xtb && !m_pbc) ? 40.0 : 25.0); }
    double d4PairCutoffEffective() const
    { return m_d4_pair_cutoff > 0.0 ? m_d4_pair_cutoff : ((m_scf_criterion_xtb && !m_pbc) ? 72.0 : 50.0); }
    ScfMode scfMode() const               { return m_scf_mode; }

    // Electronic temperature in Kelvin (0 → integer occupation, no Fermi smearing).
    // Propagated by applyXtbScfConfig so that -xtb.electronic_temperature 0 reaches
    // both the dense solveEigen() path and the per-block sub-block diagonaliser in
    // large_system_mode=dc.
    /// Reach (Bohr) of the localised occupied orbitals, 0 = eigensolves (-large_system_mode local, xtb_local_density.h)
    void setLocalDensityReach(double bohr) { m_local_wanted = bohr; }
    void setElectronicTemperature(double K) { if (K >= 0.0) m_electronic_temp = K; }
    /// Spin polarisation (alpha/beta Fock matrices, tblite spin-polarization); acts only with -spin N > 0.
    void setSpinPolarization(bool on, double scale) { m_spin_pol = on; m_spin_pol_scale = scale; }
    bool spinPolarization() const { return m_spin_pol; }
    double spinEnergy() const { return m_E_spin; }
    /// Electronic temperature in Kelvin (Stage-6 GPU occupation validation).
    double electronicTemperature() const { return m_electronic_temp; }
    /// Public diagnostic accessor (Stage-6 GPU validation, Claude Generated):
    /// Fermi/integer occupations for the current electronic temperature from a
    /// given ascending eps, via the SCF's own occupationsFromEps. Lets a device
    /// occupation kernel be compared to the authoritative host logic.
    void computeOccupations(const Vector& eps, Eigen::VectorXd& occ, int& ncol) const
    { occupationsFromEps(eps, occ, ncol); }

    // Eigensolver backend for the per-iteration generalized eigenproblem (WP4):
    // "mkl" (default) = LAPACK dsygst + dsyevd; "native"/"dnc" = self-contained
    // Householder+QL solver (native_eigensolver.h, no LAPACK eigensolve). MKL stays
    // default; native is selectable for a no-MKL / future-GPU path. Claude Generated.
    void setEigensolver(const std::string& s) { if (!s.empty()) m_eigensolver = s; }
    const std::string& eigensolver() const    { return m_eigensolver; }

    // External (GPU) eigensolver hook (Claude Generated, GPU port). When set,
    // solveEigen() delegates the per-iteration generalized eigenproblem
    //   F C = S C ε,  S = L·Lᵀ
    // to this callback instead of LAPACK/native: it receives the Fock matrix F and
    // the cached lower Cholesky factor L (m_X), and must return the generalized
    // eigenvectors C (Cᵀ S C = I) with ascending eigenvalues eps. The density
    // (incl. Fermi smearing) is still assembled by solveEigen, so this only
    // replaces the diagonalisation. Return false to fall back to the CPU path for
    // that step. Unset (default) → the CPU eigensolve is bit-identical to before.
    // Types match the members passed at the call site: F and C are the row-major
    // project Matrix (F=Fock, C=m_wfn.C); L is the column-major Cholesky factor
    // m_X (Eigen::MatrixXd); eps is Vector (m_wfn.eps). A GPU backend that works
    // column-major must transpose C on the way out (F is symmetric, so it needs no
    // transpose on the way in).
    using ExternalEigensolver =
        std::function<bool(const Matrix& F, const Eigen::MatrixXd& L,
                           Matrix& C, Vector& eps)>;
    void setExternalEigensolver(ExternalEigensolver fn) { m_external_eigensolver = std::move(fn); }
    bool hasExternalEigensolver() const { return static_cast<bool>(m_external_eigensolver); }

    // Device-resident SCF backend (Claude Generated, GPU port Stage 2). When set
    // AND the run is GFN1 with the default Broyden charge mixing, Calculation()
    // keeps H0/S/L and the density/MO matrices on the device for the whole SCF,
    // delegating Fock build + eigensolve + density + Mulliken-AO + band to it
    // (begin/solve/density/finalize). Mixing, energies, occupation and
    // convergence stay on the validated CPU path. Non-Broyden modes and GFN2 keep
    // the per-iteration eigensolver hook above. The backend is owned by the
    // caller (the GPU wrapper) and must outlive every Calculation(). Unset
    // (default) → unchanged CPU SCF. begin() returning false → CPU fallback.
    void setGpuScfBackend(GpuScfBackend* b) { m_gpu_scf = b; }
    /** WP-PERIODIC-XTB G1 (Claude Generated, Nov 2026): allow a periodic cell together with the device backend.
     *  Only the CUDA wrapper sets this: with a cell the host builds the periodic S/H0/L, gamma and multipole
     *  integrals/matrices and uploads them (begin/beginMultipole), the device runs Fock/eigensolve/density/moments,
     *  the potential, the dispersion and the gradient/virial stay on the host. ROCm/Vulkan keep the CPU fallback. */
    void setPeriodicDeviceScf(bool on) { m_pbc_device_scf = on; }
    bool periodicDeviceScf() const { return m_pbc_device_scf; }
    bool hasGpuScfBackend() const { return m_gpu_scf != nullptr; }

    // Export a flattened, CUDA-free snapshot of the built basis (m_basis) and H0
    // parameters (m_h0) for the GPU integral build (Stage 3, Claude Generated).
    // Requires the basis to be built (run a Calculation or InitialiseMolecule
    // first). Fills the geometry-dependent xyz_bohr from the current geometry, so
    // it can be re-called per step while the rest stays molecule-constant.
    void exportGpuBasis(GpuBasisFlat& basis, GpuH0Flat& h0) const;  // xtb_h0.cpp

    // Mixed-precision SCF (opt-in, MKL path): early iterations (max|dq| above the threshold)
    // solve the eigenproblem in FP32 (~2x), reverting to FP64 near convergence so the energy
    // is FP64. Default off. Claude Generated.
    void setMixedPrecision(bool b)      { m_scf_mixed_precision = b; }
    void setFp32Threshold(double t)     { if (t > 0.0) m_scf_fp32_threshold = t; }
    /// Claude Generated (Nov 2026): FP32->FP64 switch point used only while the SCF runs on the device-resident
    /// loop (CUDA sets max(1e-5, convergence limit)). A host SCF loop - also the CPU fallback of a failed device
    /// integral build - keeps m_scf_fp32_threshold (1e-3 or the user's value): with the device switch point the
    /// 7320-atom fallback switched to FP64 only at max|dq| 1.7e-5 and its gradient differed from the CPU by 3.2e-4 Eh/A.
    void setFp32ThresholdDevice(double t) { if (t > 0.0) m_scf_fp32_threshold_device = t; }
    /// Claude Generated (Dec 2026): switch point of a CPU run up to kFp32CpuMaxAtoms atoms. Larger systems keep
    /// m_scf_fp32_threshold: at 2910 atoms a single FP64 step was left and the rms gradient error rose from 2e-7 to 6e-6 Eh/A.
    void setFp32ThresholdCpu(double t)  { if (t > 0.0) m_scf_fp32_threshold_cpu = t; }
    static constexpr int kFp32CpuMaxAtoms = 1500;
    void setGpuPartialDiag(bool b)      { m_gpu_partial_diag = b; }
    void setGpuGfn1Resident(bool b)     { m_gpu_gfn1_resident = b; }
    // CPU pseudo-diagonalisation (opt-in, Claude Generated Oct 2026): replace the eigensolve of the
    // middle SCF iterations by one first-order rotation between occupied and virtual orbitals plus an
    // S-orthonormalisation (GEMMs only). See XTB::pseudoDiagStepCpu(). Default off.
    void setPseudoDiagCpu(bool on, double max_dq, int max_steps, int min_nao)
    { m_pseudo_cpu = on; if (max_dq > 0.0) m_pseudo_max_dq = max_dq; if (max_steps > 0) m_pseudo_max_steps = max_steps; if (min_nao >= 0) m_pseudo_min_nao = min_nao; }
    void setCarryOrbitals(bool on) { m_carry_cpu = on; }   // -scf_carry_orbitals (Claude Generated, Dec 2026)
    void setRefineMaxAngle(double a) { m_refine_max_angle = a; }   // -scf_refine_max_angle (Claude Generated, Dec 2026)
    int  refineSteps() const { return m_refine_steps; }             // FP64 iterations of the last SCF without an eigensolve
    void setCarryMinNao(int n) { m_carry_min_nao = std::max(1, n); }
    int  carrySteps() const { return m_carry_steps; }      // rotation steps of the last SCF
    int  pseudoDiagCpuCounts(int& rejected) const { rejected = m_pseudo_rejected; return m_pseudo_taken; }
    // Performance knobs, all with their measured defaults (see the PARAM help in
    // native_xtb_method.h). Claude Generated (Sep 2026).
    void setEigensolverMaxThreads(int n)    { m_eig_max_threads = std::max(0, n); }
    /// -xtb.fast_cpu / fast_cpu_levers (Claude Generated, Nov 27, 2026): levers, not bit-identical to the old path
    /// (eig, ints, atm, reduce on by default through applyXtbScfConfig since Nov 30, 2026).
    void setFastCpu(bool eig, bool ints, bool atm, bool reduce)
    { m_fast_eig = eig; m_fast_ints = ints; m_fast_atm = atm; m_fast_reduce = reduce; }
    bool fastCpuAtm() const { return m_fast_atm; }
    /// -xtb.fast_cpu lever icut (Claude Generated, Nov 27, 2026): skip the S/H0 and multipole integrals of atom
    /// pairs farther apart than the cutoff (bohr; 0 = tblite rule, see molecularIntegralCutoffBohr()). Molecules only.
    void setFastIntegralCutoff(bool on, double bohr) { m_fast_icut = on; m_icut_bohr = bohr; }
    void setFastPlace(bool on) { m_fast_place = on; }   // -xtb.fast_cpu lever place (Nov 27, 2026)
    double molecularIntegralCutoffBohr() const;
    void setScfReduce(const std::string& r) { m_scf_reduce = r; }
    void setScfReduceThreads(int n)         { m_scf_reduce_threads = std::max(1, n); }
    void setFp32StallPatience(int n)        { m_fp32_stall_patience = std::max(0, n); }
    void setFp32FalseFixpointFactor(double f) { m_fp32_false_fixpoint = f; }
    void setGpuMultipoleOtf(const std::string& m) { m_gpu_mp_otf = m; }
    // Broyden seed preconditioner (Claude Generated, Oct 2026; xtb_precond.h, docs/SCF_PRECOND.md).
    void setScfPrecond(const std::string& s)      { m_scf_precond = s; }
    void setScfPrecondGuard(const std::string& s) { m_scf_precond_guard = s; }
    void setScfPrecondRebuildRms(double r)        { m_scf_precond_rebuild_rms = (r > 0.0) ? r : 0.0; }
    void setScfPrecondMaxFragmentAtoms(int n);    // 0 = no limit, negative: warning, default 100 (xtb_precond.cpp)
    void setScfPrecondSegmentAtoms(int n)         { m_scf_precond_segment_atoms = (n > 0) ? n : 0; }    // 0 = no segmentation
    void setScfPrecondJacobian(const std::string& s) { m_scf_precond_jacobian = s; }   // fd | response
    void setScfPrecondSegmentRadius(double r);    // Angstrom; <= 0: warning, value kept (xtb_precond.cpp)
    // Internal (no CLI parameter): take part in the process-wide sharing of M (adoptSharedPreconditioner).
    // Set only by the Hessian for its worker calculators and the reference calculator (Claude Generated, Oct 2026).
    void setScfPrecondShare(bool b)               { m_scf_precond_share = b; }

    // Warm-start: reuse converged charges from the previous geometry step.
    // Activated by MD/opt capabilities; also settable via -warm_start false.
    // DIIS/Broyden history is always reset per geometry step by default;
    // set m_keep_diis=true via -keep_diis true to experiment with history reuse.
    // Claude Generated.
    void setWarmStart(bool on)    { m_warmstart = on; }
    /** Claude Generated (Aug 2026): forget the saved SCC state.
     *  The warm start is meant for the NEXT GEOMETRY STEP of the same structure. When one
     *  calculator is reused for a batch of different conformers, the guess of structure k comes
     *  from structure k-1 -- a different geometry, and with -scf_extrapolation even a history of
     *  them -- which can make the first diagonalisation fail outright. Callers that switch
     *  structures call this in between. */
    void resetWarmStart()
    {
        m_warmstart_q_sh.resize(0);
        m_warmstart_dp_at.resize(0, 0);
        m_warmstart_qp_at.resize(0, 0);
        m_warmstart_m_sh.resize(0);
        m_scf_history.clear();
        // Clearing the saved guess is not enough: UpdateMolecule() PROMOTES the live
        // wavefunction into the warm-start slot (`m_warmstart_q_sh = m_wfn.q_sh`) whenever the
        // last SCF converged, and setMolecule() runs after this call -- so the charges of the
        // PREVIOUS structure were saved right back in. The promotion is gated on
        // m_scf_converged, which is the honest state here anyway: no SCF has converged for the
        // structure that is about to be set. Also drop the live SCC vector itself.
        m_scf_converged = false;
        m_wfn.q_sh.resize(0);
        m_wfn.dp_at.resize(0, 0);
        m_wfn.qp_at.resize(0, 0);
    }
    bool isWarmStart() const      { return m_warmstart; }
    void setKeepDiis(bool on)     { m_keep_diis = on; }
    bool isKeepDiis() const       { return m_keep_diis; }

    // Multi-step SCC extrapolation across geometry steps (Claude Generated, opt-in;
    // generalises the 1-step warm-start). See applyXtbScfConfig / the m_scf_history
    // member doc and docs/SQM_SCF_EXTRAPOLATION.md. Unknown strings leave the value
    // untouched (parsed/validated lazily in Calculation()).
    void setScfExtrapolation(const std::string& s)      { if (!s.empty()) m_scf_extrapolation = s; }
    void setScfExtrapolationOrder(int k)                { if (k >= 0) m_scf_extrap_order = k; }
    void setScfExtrapolationApply(const std::string& s) { if (!s.empty()) m_scf_extrap_apply = s; }
    void setScfXlbomdCorrectors(int n)                  { if (n >= 1) m_scf_xlbomd_correctors = n; }
    const std::string& scfExtrapolation() const         { return m_scf_extrapolation; }

    // Iterative-mode flag: when true, the SCF loop raises its display threshold
    // by one level so the caller needs -verbosity 2 (not 1) to see per-iteration
    // output. Set by MD/opt capabilities to avoid flooding output at default
    // verbosity while still allowing inspection with explicit -verbosity 2.
    // Claude Generated.
    /// Wavefunction / SCF state file (xtb_wavefunction_io.cpp, docs/WAVEFUNCTION_IO.md). CPU SCF only.
    void setWavefunctionSave(const std::string& path, int interval, bool orbitals)
    { m_wf_save = path; m_wf_interval = std::max(0, interval); m_wf_orbitals = orbitals; }
    void setWavefunctionRestart(const std::string& path) { m_wf_restart = path; m_wf_restart_used = false; }

    void setIterativeMode(bool on) { m_is_iterative = on; }
    bool isIterativeMode() const   { return m_is_iterative; }

    // Intra-molecule thread budget (Claude Generated). The number of cores this
    // single SCF may fan out over (integral setup, Fock build, gradient, and the
    // MKL eigensolve). Set by the wrapper from the global -threads. Default 1
    // (serial). It is only ever honoured for a single large molecule: the runtime
    // gate effectiveIntraThreads() forces 1 when this calculation is itself running
    // under molecule-level parallelism (curcuma::intraParallelSuppressed) or the
    // work is too small, so conformer/batch/Hessian runs keep their coarse
    // molecule-level parallelism. See src/core/intra_parallel_context.h.
    void setIntraThreads(int n) { m_intra_threads = (n < 1) ? 1 : n; }
    int  intraThreads() const   { return m_intra_threads; }

    // GFN2 component audit (Claude Generated): SCF-free evaluation of every
    // per-container energy at an externally supplied (typically tblite-derived)
    // wavefunction state. Skips diagonalisation, performs the pre-SCF setup
    // (CN, self-energies, S+H0, gamma, multipole), copies the inputs into
    // m_wfn, then calls every energy helper once. After it returns, all
    // m_E_* members and the public getters (getElectronicEnergy(),
    // getCoulombShellEnergy(), …) report values evaluated *at the injected
    // density* — directly comparable to tblite's per-container exports.
    //
    //   P:     density matrix, nao x nao
    //   q_at:  Mulliken atomic charges, length nat (= z_eff - n_at)
    //   q_sh:  Mulliken shell charges, length nsh (= n0_sh - n_sh)
    //   dp_at: atomic dipole moments, 3 x nat (GFN2 only; ignored for GFN1)
    //   qp_at: atomic traceless quadrupoles, 6 x nat (GFN2 only; ignored for GFN1)
    //
    // Returns false if shapes are inconsistent with the built basis.
    bool evaluateComponentsAtFixedDensity(
        const Matrix& P,
        const Vector& q_at,
        const Vector& q_sh,
        const Eigen::MatrixXd& dp_at,
        const Eigen::MatrixXd& qp_at);

    // Debug (Jul 2026): audit the GFN2 multipole (AES) analytic gradient against a
    // frozen-density finite difference. Must be called on a converged GFN2 state
    // (after Calculation(gradient=true)). Isolates the analytic multipole gradient
    // as g(full)-g(mp_off) [Eh/Bohr], then FDs the multipole energy at R±h with the
    // density matrix P frozen (moments RECOMPUTED from P via updatePopulations, so
    // the FD carries both the §5 interaction and the AP5b integral-Pulay response).
    // Prints a per-term analytic-vs-FD table (multipole/AES, ES2 Coulomb, D4).
    // GFN2 only; no effect on results.
    void auditGfn2GradientTerms();

    // --- large_system_mode=dc divide-and-conquer DC-SCF (Claude Generated, June 2026) -
    // Energy-only large-system SCF that exploits locality: each outer iteration
    // builds the GLOBAL potential + Fock from the current density (so severed
    // covalent bonds still see their real neighbours), diagonalises only the
    // core+buffer SUB-BLOCKS instead of the full O(N^3) matrix, finds a shared
    // chemical potential by global electron-count bisection over all sub-spectra
    // (Fermi smearing at m_electronic_temp), and assembles a global density by
    // Yang's core-projection. The converged density is fed to
    // evaluateComponentsAtFixedDensity for the (validated) energy. APPROXIMATE:
    // the energy converges to the dense SCF result as the buffer grows.
    // The sub-block diagonaliser honours m_eigensolver (mkl/native/lobpcg/purify),
    // so combining -large_system_mode=dc with -eigensolver=native/lobpcg gives a
    // fully GPU-portable (or subspace-recycled) pipeline.
    //   subsystems[a] : global atom indices of core+buffer for sub-system a
    //   cores[a]      : global atom indices of the core (subset of subsystems[a]);
    //                   the cores must tile the molecule (disjoint, covering all).
    // Fills converged_out / iters_out; returns the total energy (Eh). xtb_dc.cpp.
    double calculateDivideConquer(const std::vector<std::vector<int>>& subsystems,
                                  const std::vector<std::vector<int>>& cores,
                                  bool& converged_out, int& iters_out);

    // --- large_system_mode=sparse non-orthogonal density purification (Claude Generated) -
    // Energy-only SCF that replaces the O(N^3) eigensolve with non-orthogonal
    // canonical density-matrix purification (Palser & Manolopoulos, PRB 58
    // (1998) 12704, generalised to the S metric: products P^2 -> PSP, P^3 ->
    // PSPSP, traces Tr(P) -> Tr(PS)). The density is thresholded each step
    // (drop |P_ij| < threshold) to expose the achievable sparsity. 0 K, GAPPED
    // systems only — purification needs a HOMO-LUMO gap; on non-convergence it
    // warns and falls back to the eigensolver. The Coulomb gamma.q stays an
    // O(N^2) matvec. First cut: dense Eigen storage with thresholding (measures
    // energy error and nnz fraction vs the threshold); true sparse storage /
    // S^-1-free O(N) is deferred. The -eigensolver flag is intentionally
    // ignored here (sparse IS the eigensolver replacement). Fills
    // converged_out / iters_out / nnz_frac_out; returns the total energy (Eh).
    // xtb_sparse.cpp.
    double calculateSparsePurification(double threshold,
                                       bool& converged_out, int& iters_out,
                                       double& nnz_frac_out);

private:
    /* ----- build-once state ------------------------------------------- */
    void buildBasis();                                   // xtb_native.cpp
    void buildH0Data();                                  // xtb_h0.cpp
    void buildGammaMatrix();                             // xtb_coulomb.cpp
    // integrals_on_device=true: skip the O(nao²) CPU dp_int/qp_int integral build
    // (already filled by GpuScfBackend::downloadMultipoleInts); only the CN-damping
    // radii + atom-pair interaction matrices are computed. Claude Generated (Stage 3m).
    void setupMultipole(bool integrals_on_device = false, bool defer_amat = false);   // xtb_multipole.cpp (GFN2)
    /// Oct 2026: the nat x nat multipole interaction matrices (step 5), built on demand when the device holds them.
    void buildMultipoleInteractionMatrices() const;
    void ensureHostMultipoleMatrices() const;
    mutable bool m_mp_amat_deferred = false;
    /// Build the host dense dipole/quadrupole AO integrals if their build was deferred
    /// because a large system runs the fully device-resident GPU SCF (Claude Generated,
    /// Sep 2026). Every host path that reads m_dp_int/m_qp_int calls this first.
    void ensureHostMultipoleIntegrals();
    // Integrals by shell pairs, Fock matrix and populations from blocks of atom pairs (xtb_pair_blocks.cpp, Claude Generated, Dec 2026)
    bool   isValenceShell(int ish) const;
    double h0ShellScale(int ish_a, int ish_b) const;
    struct PairBlocks {
        struct Column {                 // atom B with all atoms A <= B in reach
            std::vector<int> atom;
            std::vector<double> data;   // per pair: S, D (3), Q (6), each n_ao(A) x n_ao(B), row by row; D and Q in FP32 where far is set
            std::vector<unsigned char> far;   // per pair: all elements of D and Q are small, see kFarIntegral in xtb_pair_blocks.cpp
            /// With a cell: D and Q sums over the images are relative to the image of B; other holds D (3) and Q (6) relative to A per pair, after
            /// kPad unused numbers. image: B(image) - A of every image in reach, n_image: their number per pair.
            std::vector<double> other, image;
            std::vector<int> n_image;
            std::vector<double> s, h, f, p, w;   // S (GFN1 only), H0, F, P and W, each n_ao(A) x n_ao(B) per pair
            std::vector<double> g, q;   // spin polarisation (xtb_spin_channels.cpp): workspace, P_alpha - P_beta
        };
        static constexpr int kPad = 256;
        bool valid = false;
        bool cell = false;              // image sums, see Column::other
        bool integrals = false;         // Column::data is filled (GFN2); GFN1 needs the list of pairs only
        Matrix geometry;                // Bohr
        std::vector<int> first_ao, n_ao;
        std::vector<Column> columns;
        std::shared_ptr<shellpair::Kinds> kinds;
        static std::size_t blockLength(int ne, bool far) { return far ? ne + (9 * static_cast<std::size_t>(ne) + 1) / 2 : 10 * static_cast<std::size_t>(ne); }
        mutable const double* fock = nullptr;   // storage of the last Fock matrix of this geometry: zero outside the pairs
    };
    void   shellKinds(const std::vector<CGTO::Shell>& shells, shellpair::Kinds& out) const;
    bool   overlapH0Blocks(const Vector& se, Matrix& S, Matrix& H0) const;
    bool   buildPairBlocks(const Vector& se, Matrix& S);   // S as a dense matrix as well; H0 only in the blocks (completeH0)
    void   completeH0();
    void   completeOverlap();                             // m_S from the blocks, if m_s_pairs
    Matrix fockFromPairBlocks(const Matrix& H0, const Eigen::VectorXd& v_ao, const Potential& pot, Matrix F) const;
    void   populationsFromPairBlocks(Vector& n_sh);
    /// Download the converged density P and MO coefficients C from the device if a large
    /// GPU single point skipped that (Claude Generated, Sep 2026).
    void ensureHostWavefunction();
    bool downloadSpinWavefunction();   ///< P, Pm, orbitals, energies and occupations of both spins from the device
    Vector computeCoordinationNumbers() const;           // xtb_native.cpp
    void buildReferenceOccupations();                    // xtb_native.cpp

    /* ----- per-iteration kernels -------------------------------------- */
    void getSelfEnergies(const Vector& cn, Vector& se_out) const;        // xtb_h0.cpp
    void getHamiltonianH0(const Vector& se,
                          Matrix& S, Matrix& H0) const;                   // xtb_h0.cpp

    // Isotropic Coulomb: v_sh update from current shell charges.
    void addCoulombShellPotential(Potential& pot) const;                 // xtb_coulomb.cpp
    void addCoulombShellPotential(Potential& pot, const Vector& q_sh) const; // parametrized
    double energyCoulombShell() const;                                   // xtb_coulomb.cpp

    // Third-order (on-site, GFN2: shell-resolved; GFN1: atom-resolved).
    void addThirdOrderPotential(Potential& pot) const;                   // xtb_thirdorder.cpp
    void addThirdOrderPotential(Potential& pot,                          // parametrized
                                const Vector& q_sh,
                                const Vector& q_at) const;
    // Linearized third-order Jacobian: 2·Γ_s·q_sh (GFN2) or 2·Γ_i·q_at broadcast (GFN1)
    Vector thirdOrderKernelDiag(const Vector& q_sh, const Vector& q_at) const; // xtb_thirdorder.cpp
    double energyThirdOrder() const;                                     // xtb_thirdorder.cpp

    // Implicit solvation (Claude Generated, June 2026; xtb_native.cpp).
    // In-SCF potential v_at += dE_solv/dq = (B*q_at); energy added separately.
    void addSolvationPotential(Potential& pot) const;
    double energySolvation() const;

    // SCF Jacobian debug dump (Claude Generated, Oct 2026; xtb_precond.cpp). Active only with the
    // environment variable CURCUMA_SCF_JAC=<dir>; see the definition for the file format.
    void writeScfJacobianDump(const std::string& dir, const Vector& x_star, const Vector& g_loop,
                              double e_scc, const std::function<Vector(const Vector&)>& evalG);

    // SCF preconditioner matrix for the Broyden step hook (Claude Generated, Oct 2026;
    // xtb_precond.cpp). Active only with CURCUMA_SCF_PRECOND_FILE=<file>.
    bool loadScfPrecondMatrix(const std::string& path, int dim, std::string& err);

    // Broyden seed preconditioner (Claude Generated, Oct 2026; xtb_precond.cpp): picks the step
    // hook (file > -scf_precond frag > none) and the guard for one SCF; builds or reuses the
    // fragment M. Returns false only for an unusable CURCUMA_SCF_PRECOND_FILE.
    bool selectScfPreconditioner(bool broyden_mode, bool cpu_loop, bool device_loop,
                                 const std::string& no_device_reason, int dim,
                                 std::function<Vector(const Vector&)>& hook,
                                 ScfPrecondGuard& guard, std::string& err);
    bool buildFragmentPreconditioner(std::string& err);
    // Process-wide sharing of M between XTB objects of the same molecule (Claude Generated, Oct 2026;
    // xtb_precond.cpp): Hessian workers take over the M of the first builder instead of building their own.
    bool adoptSharedPreconditioner();
    void publishSharedPreconditioner();
    std::string scfPrecondShareKey() const;

    // GFN2 multipole interactions (damped).
    void addMultipolePotential(Potential& pot) const;                    // xtb_multipole.cpp
    void addMultipolePotential(Potential& pot,                           // parametrized
                               const Vector& q_at,
                               const Eigen::MatrixXd& dp_at,
                               const Eigen::MatrixXd& qp_at) const;
    template <class Out> void potentialOfPairBlocks(const Eigen::VectorXd& v_ao, const Potential& pot, Out&& out) const;
    Vector gammaTimes(const Vector& q) const;                            // xtb_coulomb.cpp
    void scatterPairBlocks(std::vector<double> PairBlocks::Column::*from, bool integrals, Matrix& M) const;
    void gatherPairBlocks(const Matrix& M, std::vector<double> PairBlocks::Column::*to);   // blocks of a dense symmetric matrix
    void pairFock();                                                     // F of m_pot to Column::f, m_F stays empty (m_fock_pairs)
    void completeFock();                                                 // m_F from Column::f
    void shellPairGradient(shellpair::PairWork* work, int nwork, const double* sum_ps, const double* shp, int iat, int jat, bool mp_grad, double* G) const;
    void addPairBlockGradient(const Vector& se, bool mp_grad, Vector& dEdcn);
    bool pairBlockColumnCell(int jat, const Vector& se, const PBCUtils::LatticeImageList& images);
    void addPairBlockGradientCell(const Vector& se, bool mp_grad, Vector& dEdcn, Eigen::Matrix3d* virial);
    double bandEnergyFromPairBlocks() const;                             // Tr(P H0), xtb_pair_blocks.cpp
    double energyMultipole() const;                                      // xtb_multipole.cpp
    void addMultipoleDirectGradient(Matrix& grad, Vector& dEdcn) const;   // xtb_multipole.cpp
    void addCnChainRuleGradient(const Vector& dEdcn);                    // xtb_gradient.cpp
    void multipoleSweep(const Vector& q_at, const Eigen::MatrixXd& dp_at, const Eigen::MatrixXd& qp_at, Eigen::MatrixXd& V) const;   // xtb_multipole.cpp
    // Electronic free-energy (Mermin/Fermi entropy) term g = -T*S from the
    // fractional occupations m_wfn.focc (xtb fermismear, scc_core.f90). Claude Generated.
    double electronicFreeEnergy() const;                                 // xtb_scf.cpp

    // Alpha/beta electron counts (tblite get_alpha_beta_occupation). Equal to
    // nocc/2 each in the closed-shell case, in which none of the open-shell code runs.
    double m_nalpha = 0.0;
    double m_nbeta = 0.0;
    // Electronic entropy accumulated by the two-channel occupation; consumed by
    // electronicFreeEnergy(). Only meaningful while openShell() is true.
    mutable double m_ts_uhf = 0.0;

    // Assemble full Fock matrix: F = H0 + isotropic potential + multipole.
    // Isotropic: F_μν = H0_μν - 0.5·S_μν·(v_ao(μ) + v_ao(ν))
    // GFN2:      adds dp_int·vdp + qp_int·vqp via tblite add_vmp_to_h1.
    Matrix buildFock(const Matrix& H0,
                     const Matrix& S,
                     const Potential& pot,
                     Matrix space = Matrix()) const;                        // xtb_scf.cpp

    // Build the Löwdin orthonormalizer m_X = S^{-1/2} from m_S. Called once per
    // geometry so solveEigen() can reduce the generalized problem to a standard
    // one each SCF iteration. (xtb_scf.cpp)
    void buildOrthonormalizer();
    // Orbitals of the previous geometry instead of eigensolves (xtb_orbital_carry.cpp)
    bool carryBySplit() const;     // -scf_carry_orbitals by refineCarry() and refineStep() of xtb_eigen_split.cpp
    bool carryWanted() const;
    bool carryBegin();
    bool carryStep(const Matrix& F, const Matrix& S);
    template <typename Real> bool carryStepT(const Matrix& F, const Matrix& S);
    template <typename Real> void carrySymmetric(const Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>& U, Matrix& out);
    template <class K, class MA, class MB, class MC>
    void carryProduct(const MA& A, bool ta, const MB& B, bool tb, MC& C, bool upper = false, typename MC::Scalar alpha = 1, bool add = false) const;
    template <class Mat> double carryEdge(const Mat& G, int sign, int blocks) const;
    void carryEnd(bool converged);
    void carryEigenvectors(bool orbitals = true);   // false: the orbital energies are enough
    // Eigensolve in parts, occupied orbitals only (xtb_eigen_split.cpp, Claude Generated, Dec 2026)
    bool splitEigensolveAllowed() const;
    bool localWeightedPairs();
    void completeLocalDensity();
    bool pairSolverAllowed() const;     ///< xtb_local_density.cpp
    bool splitFactorOverlap();
    int  splitThreads(int all) const;   ///< size of the thread team of the SCF, all = threads that may be used
    bool splitEigensolve(const Matrix& F, const std::function<void(const std::function<void()>&)>& placed);
    template <typename T> bool splitEigensolveT(const Matrix& F, const std::function<void(const std::function<void()>&)>& placed);
    bool splitWeightedDensity(Matrix& W) const;
    bool splitWeightedPairs();   // the same to PairBlocks::Column::w
    bool refineStep();           // FP64 iteration by a rotation of the FP32 orbitals
    bool splitSolverUsable() const;                                // processor, basis size and options, without the spin polarisation
    bool splitSpinSolve(const Matrix& Fa, const Matrix& Fb);       // both Fock matrices of the spin polarisation
    bool refineSplitLevels();    // its division into doubly occupied, active and virtual orbitals for fractional occupations
    bool refineActive(Eigen::MatrixXd* SC);         // its rotation of the active orbitals among themselves and against the doubly occupied ones
    bool refineEigenvectors(bool orbitals);   // the eigenvectors and energies after it, on demand; false: the last step was none
    template <typename Real, class M, class Done> void pairProducts(const M& C, Done&& done) const;
    template <typename Real> void refineResidual(Eigen::MatrixXd* SC);
    bool refineTurn(EigenSplit& s) const;
    bool refineAngles(EigenSplit& s, const Eigen::MatrixXf& T) const;
    void refineDensity(bool single);
    bool refineCarry();   // first iteration from the orbitals of the previous geometry
    void completeOrbitals();
    template <typename T> bool splitPairDensityT(int m, const Eigen::VectorXd& occ, std::vector<double> PairBlocks::Column::*to);   // xtb_eigen_split.cpp
    void completeDensity();   // m_wfn.P of the last split eigensolve outside the pairs of m_pair_blocks as well
    void splitNewOverlap();
    /// Density of an SCF step from localised occupied orbitals (xtb_local_density.h). Claude Generated (Dec 2026).
    bool localDensityStep();
    std::shared_ptr<class LocalDensity> m_local;
    double m_local_wanted = 0.0;      // Bohr, 0 = off
    double m_local_reach = 0.0;       // the same, 0 after a refusal for this geometry
    bool   m_local_new = true;        // the overlap has changed
    bool   m_local_last = false;      // P of the last solveEigen() is from there
    void splitDrop();   // the orbitals of the last split eigensolve are out of date
    // Diagonalise F in S metric, update wavefunction populations.
    bool solveEigen(const Matrix& F, const Matrix& S);                   // xtb_scf.cpp

    // ---- Spin polarisation (spin_polarization; Claude Generated, Nov 2026; docs/SPIN_POLARISATION.md) ----
    // True when the SCF runs two Fock matrices (alpha, beta): option on AND -spin N > 0.
    bool spinPolActive() const { return m_spin_pol && openShell(); }
    /// W_{ll'}(shell a, shell b) of one atom [Eh]: spin_constants[Z][lidx[l_a][l_b]] * spin_polarization_scale.
    double spinConstant(int z, int l_a, int l_b) const;
    /// u_l = sum_{l' on the same atom} W_{ll'} m_{l'}  (spin potential per shell)
    void   spinPotential(const Vector& m_sh, Vector& u_sh) const;
    /// E_spin = 1/2 sum_A sum_{l,l' on A} W_{ll'} m_l m_l'  for the shell magnetisation of m_wfn
    double energySpin() const;
    /// F^alpha = F + 1/2 S (u_mu + u_nu), F^beta = F - 1/2 S (u_mu + u_nu)
    void   buildSpinFocks(const Matrix& F, const Matrix& S, const Vector& u_sh, Matrix& Fa, Matrix& Fb) const;
    /// Diagonalise F C = S C eps with the cached Cholesky factor (dsygst + dsyevd), FP64, ascending eps.
    bool   diagonalizeFock(const Matrix& F, const Matrix& S, Matrix& C, Vector& eps) const;
    /// Two-Fock-matrix eigensolve: Pa, Pb, P = Pa + Pb, Pm = Pa - Pb, W (both spins), entropy m_ts_uhf.
    bool   solveEigenUhf(const Matrix& Fa, const Matrix& Fb, const Matrix& S);
    /// W = sum_s sum_i f^s_i eps^s_i C^s_i C^s_i^T from the orbitals of the CUDA spin loop
    /// (m_wfn.C/eps = alpha, m_gpu_spin_Cb/eb = beta); sets m_wfn.W_valid. Host gradient fallback only.
    void   spinHostEnergyWeightedDensity();
    // The same on blocks of atom pairs, each spin as a closed shell (xtb_spin_channels.cpp, Claude Generated, Dec 2026)
    struct ChannelNumbers;
    struct SpinChannel {
        std::shared_ptr<EigenSplit> split;
        Vector eps;
        Eigen::VectorXd focc;
        Matrix C, P;                 // orbitals and density of a LAPACK solution
        bool refine = true;          // m_refine_ok of this spin
        bool pairs = false;          // the density was made on atom pairs only
    };
    bool   solveSpinPairs(const Vector& u_sh);
    Vector spinPairPopulations();
    bool   spinWeightedPairs();
    void   completeSpinDensity();
    bool   spinEigenvectors(bool orbitals);
    void   swapChannel(int s);
    template <class F> void overSpinBlocks(const Vector& u_sh, F&& f);
    bool pseudoDiagStepCpu(const Matrix& F);                            // xtb_scf.cpp (Oct 2026)
    void updatePopulations(const Matrix& S);                             // xtb_scf.cpp

    // Device-resident GFN1 SCF helpers (Claude Generated, GPU port Stage 2),
    // both bit-faithful copies of the corresponding solveEigen/updatePopulations
    // sub-steps so the GPU loop shares the CPU occupation + Mulliken logic.
    //   occupationsFromEps: ascending eps → occupations occ (length nao) and the
    //     count ncol of columns with non-negligible weight (Fermi smearing at
    //     m_electronic_temp, or integer closed-shell at T=0). Mirrors solveEigen.
    //   updatePopulationsFromPopAo: shell/atom Mulliken charges from precomputed
    //     AO populations pop_ao(μ)=Σ_ν P_μν·S_μν (GFN1: no multipole moments).
    /**
     * @brief Fermi occupations of ONE spin channel, max 1.0 per orbital.
     *
     * Verbatim port of tblite's get_fermi_filling / get_aufbau_filling /
     * get_fermi_filling_ (src/tblite/wavefunction/fermi.f90): aufbau to obtain the
     * channel's HOMO index, then a Newton iteration on the Fermi level that targets
     * exactly that integer electron count. `entropy` returns this channel's
     * sum(f ln f + (1-f) ln(1-f)) * kT, i.e. tblite's get_electronic_entropy.
     * Claude Generated (Sep 2026, open-shell support).
     */
    static void fermiFillingChannel(const Vector& eps, double nel, double kT,
                                    Eigen::VectorXd& occ_ch, double& entropy);

    /// Number of unpaired electrons (tblite nuhf). m_spin carries multiplicity - 1.
    double nUhf() const { return (m_spin > 0.0) ? m_spin : 0.0; }
    /// True when the SCF must run the two-channel (open-shell) occupation.
    bool openShell() const { return nUhf() > 0.0; }

    void occupationsFromEps(const Vector& eps,
                            Eigen::VectorXd& occ, int& ncol) const;      // xtb_scf.cpp
    void updatePopulationsFromPopAo(const Eigen::VectorXd& pop_ao);      // xtb_scf.cpp

    // Saunders–Hillier level shift (Claude Generated): raise virtual orbital
    // energies by `shift` to damp the density's response during the SCF.
    //   F' = F + shift·(S − ½·S·P·S) = F + shift·S·Q_virt·S
    // At self-consistency (P fixed) the occupied block and density are exactly
    // unchanged, so the converged fixed point is identical to no shift.
    Matrix applyLevelShift(const Matrix& F, const Matrix& S,
                           const Matrix& P, double shift) const;         // xtb_scf.cpp

    // EEQ initial guess (Claude Generated): seed m_wfn.q_sh / q_at from a
    // single-shot dftd4 EEQ solve so iter 0 builds the Fock with a physically
    // correct Coulomb shift. Returns false if EEQ is unavailable (caller then
    // falls back to the bare-H0 guess).
    bool seedEEQGuess(Vector& q_sh_out);                                 // xtb_native.cpp

    // Fragment initial guess (Claude Generated, Sep 2026, operator's idea): split the system
    // into covalently bonded fragments (Molecule::GetFragments, same partition as
    // large_system_mode=fragments), converge each fragment's SCF on its own, and scatter the
    // fragment SCC states (q_sh, GFN2 dp_at/qp_at) onto the global indices. Aimed at large
    // many-molecule clusters, where the first full Fock from EEQ or bare-H0 charges moves
    // electrons between distant molecules by several e and the SCF runs away. Returns false
    // for a single fragment or on any failure (caller falls back to the EEQ guess).
    bool seedFragmentGuess(Vector& q_sh_out, Matrix& dp_out, Matrix& qp_out);  // xtb_native.cpp

    // Multi-step SCC extrapolation helpers (Claude Generated). xtb_native.cpp.
    // packSccState  : flatten the current m_wfn SCC vector — GFN1 [q_sh],
    //                 GFN2 [q_sh; vec(dp_at); vec(qp_at)] (column-major).
    // unpackSccState: inverse; also rebuilds q_at from q_sh (like the warm-start).
    // extrapolationWeights: charge-conserving weights w_j (Σ w_j = 1) for
    //                 P_pred = Σ_j w_j * history[j] (history[0] = newest). Empty
    //                 vector => fall back to the 1-step warm-start. mode = aspc|gauss.
    Eigen::VectorXd packSccState() const;
    void            unpackSccState(const Eigen::VectorXd& v);
    static Eigen::VectorXd extrapolationWeights(const std::string& mode, int order,
                                                int n_hist);
    // Niklasson dissipative XL-BOMD coefficients for dissipation order K (3..7):
    // kappa (spring), alpha (dissipation scale), c[0..K] (sum to 0). Returns false
    // for an unsupported K. xtb_native.cpp. Claude Generated (Phase 2).
    static bool xlbomdCoefficients(int K, double& kappa, double& alpha,
                                   std::vector<double>& c);

    // Repulsion + (GFN1) halogen-bond energies.
    double calcRepulsionEnergy() const;                                  // xtb_native.cpp
    double calcHalogenBondEnergy() const;                                // xtb_h0.cpp

    /* ----- periodic cell (WP-PERIODIC-XTB, Claude Generated Nov 2026; xtb_periodic.cpp) ------
     * Orthorhombic cell in Bohr. Every periodic kernel is a separate function chosen by
     * `if (m_pbc)` at its call site, so the cell-free path keeps its statements verbatim.
     * Image sums: lattice translations T with |x_i - x_j - T| < cutoff (PBCUtils::forEachImage),
     * self images (i, i, T != 0) included; cutoffs follow tblite 0.4.0 (docs/WP-PERIODIC-XTB.md). */
    PBCUtils::OrthoCell m_cell_bohr;          ///< active only with a cell
    bool m_pbc = false;                       ///< a cell is set and valid
    static constexpr double kPbcCnCutoffBohr        = 25.0;  ///< H0 coordination number (tblite cn_cutoff)
    static constexpr double kPbcRepulsionCutoffBohr = 25.0;  ///< repulsion (tblite new_repulsion default)
    static constexpr double kPbcHalogenCutoffBohr   = 20.0;  ///< GFN1 halogen bond (tblite default)
    static constexpr double kPbcD3CnCutoffBohr      = 25.0;  ///< D3 coordination number (tblite disp/d3.f90)
    static constexpr double kPbcD3PairCutoffBohr    = 50.0;  ///< D3 pair sum
    static constexpr double kPbcD4CnCutoffBohr      = 30.0;  ///< D4 EN-weighted covalent CN (dftd4 default)
    static constexpr double kPbcD4PairCutoffBohr    = 50.0;  ///< D4 pair sum (tblite disp/d4.f90)
    Vector computeCoordinationNumbersPeriodic() const;                   // xtb_periodic.cpp
    double calcRepulsionEnergyPeriodic() const;                          // xtb_periodic.cpp
    double calcHalogenBondEnergyPeriodic() const;                        // xtb_periodic.cpp
    /// GFN1 D3 with image sums (energy, direct gradient, CN chain rule), the periodic branch of calcDispersionEnergy
    double calcD3DispersionPeriodic(bool need_gradient) const;           // xtb_periodic.cpp
    /// GFN2 D4 with image sums (pairs, ATM, CN chain rule); charges from m_wfn.q_at; the q-response is variational
    double calcD4DispersionPeriodic(bool need_gradient) const;           // xtb_periodic.cpp
    /// Periodic D4 covalent CN pushed into the generator before GenerateParameters() (replaces its plain CN)
    void primeD4CnPeriodic(const Matrix& geom_bohr) const;               // xtb_periodic.cpp
    /* P2a (electronic part, Gamma point): S(Gamma) = sum_T S(T), H0 likewise, every shell pair over the lattice
     * images within the integral cutoff (self images with the off-site formula, the T = 0 on-atom block as in the
     * vacuum kernel); gamma = point-charge Ewald matrix (EwaldSum::matrix) + Klopman-Ohno remainder
     * fcut (KO - 1/r) over images within pbc_coulomb_switch (tblite effective.f90 get_amat_3d). */
    void getHamiltonianH0Periodic(const Vector& se, Matrix& S, Matrix& H0) const;   // xtb_periodic.cpp
    void buildGammaMatrixPeriodic();                                                 // xtb_periodic.cpp
    /* P2b (GFN2 anisotropic electrostatics): AO dipole/quadrupole integrals as image sums with the origin at the
     * image of the column atom; interaction matrices by Ewald summation with tblite's alpha search, box-shaped
     * translation lists and conv = 100 eps (coulomb/multipole.f90 get_multipole_matrix_3d, coulomb/ewald.f90). */
    void setupMultipolePeriodic(bool ao_ints_on_device = false);                                                   // xtb_periodic.cpp
    /// R4 (Nov 2026): host_copy = false leaves the matrices on the device only (resident periodic loop); the host
    /// copies are then deferred (m_mp_amat_deferred) and ensureHostMultipoleMatrices() rebuilds them with a copy.
    void buildMultipoleInteractionMatricesPeriodic(bool host_copy = true) const;     // xtb_periodic.cpp
    bool m_pbc_mp_device_only = false;             ///< R4: this geometry's periodic multipole matrices stay on the device
    mutable double m_mp_pbc_alpha = 0.0;                              ///< Ewald alpha of the last periodic multipole build
    mutable std::vector<std::array<double, 3>> m_mp_pbc_dtrans;       ///< its direct translation box
    mutable std::vector<std::array<double, 3>> m_mp_pbc_rtrans;       ///< its reciprocal box (k vectors, no origin)
    /* P3 (gradient with a cell): the sections of calculateGradient() over the lattice images (repulsion, XB, H0/Pulay
     * incl. multipole integral Pulay and the CN terms of the self images, Klopman-Ohno remainder), the point-charge
     * Ewald gradient (EwaldSum::gradient at q_at), the periodic multipole gradient (tblite get_multipole_gradient_3d
     * with the P2b reciprocal factors), the cached periodic dispersion gradient and the CN chain rule over images. */
    void calculateGradientPeriodic();                                                // xtb_periodic.cpp
    void addHalogenBondGradientPeriodic(Matrix& gradient, Eigen::Matrix3d* virial = nullptr) const;   // xtb_periodic.cpp
    void addMultipoleGradientPeriodic(Matrix& gradient, Vector& dEdcn, Eigen::Matrix3d* virial = nullptr) const;   // xtb_periodic.cpp
    /// tblite basis get_cutoff: min(sqrt(2 intcut / min_alpha), 40) Bohr with intcut 25 (accuracy 1); 0 = this rule
    double pbcIntegralCutoffBohr() const;                                            // xtb_periodic.cpp
    double m_pbc_integral_cutoff = 0.0;    ///< -xtb.pbc_integral_cutoff_bohr (0 = tblite rule)
    double m_pbc_ewald_tolerance = 1.0e-10; ///< -xtb.pbc_ewald_tolerance (chooseEwaldParameters eps)
    double m_pbc_ewald_r_cut = 0.0;        ///< -xtb.pbc_ewald_r_cut_bohr (0 = L_min on the CPU, L_min/2 on a device)
    double m_pbc_coulomb_switch = 10.0;    ///< -xtb.pbc_coulomb_switch_bohr (tblite rcut, fsmooth over the last Bohr)
    bool m_pbc_mp_tblite_factors = false;  ///< -xtb.pbc_multipole_tblite_factors: reciprocal sd 2 / sq +1 (tblite 0.4.0) instead of 1 / -1/3
    mutable double m_pbc_ewald_alpha_used = 0.0;   ///< reporting: alpha of the last gamma build
    mutable int m_pbc_ewald_nk_used = 0;           ///< reporting: k vectors of the last gamma build
    bool m_pbc_device_scf = false;                 ///< G1: cell + device backend allowed (CUDA wrapper only)
    bool m_want_virial = false;                    ///< P4: accumulate Xi in calculateGradientPeriodic()
    bool m_virial_valid = false;
    Eigen::Matrix3d m_virial = Eigen::Matrix3d::Zero();
    mutable Eigen::Matrix3d m_disp_virial = Eigen::Matrix3d::Zero();   ///< D3/D4 part, filled by calcD{3,4}DispersionPeriodic
    // Analytic gradient of the GFN1 halogen-bond correction; adds into `gradient`
    // (nat×3, Eh/Bohr). No-op for GFN2. Claude Generated.
    void   addHalogenBondGradient(Matrix& gradient) const;               // xtb_h0.cpp

    // GFN2 D4 dispersion (optional — requires USE_D4 at compile time).
    // need_gradient gates the (expensive) GFN1 D3 finite-difference geometry
    // gradient — skip it for single-point energies, where it is unused.
    double calcDispersionEnergy(bool need_gradient = false) const;        // xtb_native.cpp

    // GFN2 self-consistent D4 (AP6b): add dE_D4/dq_A (exact per-reference,
    // at the current SCF Mulliken charges m_wfn.q_at) to the atom potential
    // pot.v_at, so the D4 charge-coupling enters the Fock during the SCF
    // (matches tblite's dispersion%get_potential). GFN2 only. Claude Generated.
    void addDispersionPotential(Potential& pot) const;                   // xtb_native.cpp

    void calculateGradient();   // xtb_gradient.cpp — fills m_gradient in Eh/Bohr
    // GFN1 device gradient (Stage 4a, Claude Generated): sections 1/2/3 via the
    // GpuScfBackend, dispersion (3b) + CN chain-rule (4) on the host. Fills
    // m_gradient in Eh/Bohr like calculateGradient. Returns false (→ CPU fallback)
    // if the backend has no gradient or shapes mismatch.
    bool calculateGradientGpu();  // xtb_gradient.cpp

    /* ----- intra-molecule parallelism (Claude Generated) -------------------- *
     * effectiveIntraThreads(work_units): the thread count to actually use for a
     * region with `work_units` independent items. Returns 1 when m_intra_threads<=1,
     * when running under molecule-level parallelism (intraParallelSuppressed), or
     * when there is too little work per thread (size guard kMinWorkPerThread).
     *
     * parallelStripes(n_threads, worker): runs worker(thread_id, n_threads) on
     * n_threads, the main thread doing stripe 0 and the rest dispatched to the
     * lazily-created pool (ensurePool). worker must only touch state disjoint per
     * stripe, or accumulate into per-thread buffers the caller reduces afterwards.
     * Mirrors the gfnff cn_worker idiom. Defined in xtb_native.cpp. */
    static constexpr int kMinWorkPerThread = 24;
    int  effectiveIntraThreads(int work_units) const;                        // xtb_native.cpp
    static int physicalCoreCount();   ///< physical cores from /sys (0 = unknown); xtb_native.cpp
    void ensurePool(int n_threads) const;                                    // xtb_native.cpp
    void parallelStripes(int n_threads,
                         const std::function<void(int, int)>& worker) const; // xtb_native.cpp

    /// A <- L^-1 A L^-T with the cached Cholesky factor; picks dsygst or two triangular solves
    /// by thread count (see xtb_scf.cpp for the measurements). Claude Generated (Sep 2026).
    void reduceToStandardForm(Eigen::MatrixXd& A, int n, int threads, bool& ok) const;
    /// BLAS/LAPACK threads in force right now (what MklThreadScope set).
    static int blasThreadsNow();

private:
    MethodType m_method;

    // Converged MO coefficients / orbital energies / occupied-orbital count,
    // mirrored from m_wfn after every Calculation() for the wrapper accessors
    // MolecularOrbitals()/Energies()/NumElectrons() (formerly inherited from
    // the QMDriver base, which this class no longer derives from).
    Matrix m_mo;
    Vector m_energies;
    int    m_num_electrons = 0;

    // LAPACK dsyevd/ssyevd scratch, reused across SCF iterations (xtb_scf.cpp).
    std::vector<double> m_lapack_work;
    std::vector<float>  m_lapack_work_f;
    std::vector<int>    m_lapack_iwork;

    BasisMap     m_basis;
    H0Data       m_h0;
    Wavefunction m_wfn;
    Potential    m_pot;

    // Wavefunction I/O (Claude Generated; xtb_wavefunction_io.cpp)
    std::string m_wf_save;              ///< output path, empty = off
    std::string m_wf_restart;           ///< input path, empty = off; read by the first Calculation only
    int  m_wf_interval = 0;             ///< write every N iterations, 0 = only at stop / end
    bool m_wf_orbitals = true;          ///< orbitals and basis in the file of a converged SCF
    bool m_wf_restart_used = false;
    int  m_wf_iter_offset = 0;          ///< iterations done before this run (exact resume)

    /// Scalars of the SCF loop that an exact resume needs besides the SCC vector and the mixer.
    struct WfLoopState {
        double e_old = 0.0, dq_prev = 1.0e30, dq_best_fp32 = 1.0e30, dq_fp32_last = -1.0;
        int  fp32_stall = 0;
        bool fp32_exhausted = false, xtb_lastdiag = false, xtb_converged_once = false;
        /// GFN2 resident GPU loop only: atomic charges of the last output, which weight D4 in the next step (the
        /// host loops use the charges of the mixed input instead). Empty = not saved by a resident loop.
        Vector resident_q_at;
    };
    nlohmann::json wavefunctionHeader() const;
    /// Write the state. loop/mixer null: SCC vector only. false: warning already printed.
    bool writeWavefunction(int iterations, bool converged, const WfLoopState* loop, const BroydenMixer::State* mixer,
                           bool with_energy = false) const;
    /// Load SCC vector into m_wfn. exact: loop and mixer filled, the SCF continues where it stopped.
    /// false: file unusable for this system (error set).
    bool readWavefunction(bool& exact, WfLoopState& loop, BroydenMixer::State& mixer);

    // Cached matrices
    Matrix m_S;                 // overlap
    Matrix m_H0;                // bare Hamiltonian (updated each SCC)
    Matrix m_F;                 // converged Fock matrix (GFN: H0 + potential)
    // Cached factor of the constant overlap S, built once per geometry
    // (buildOrthonormalizer, xtb_scf.cpp): the lower Cholesky factor L (S = L·Lᵀ)
    // when LAPACK is available, else the dense Löwdin S^{-1/2}. solveEigen() uses
    // it to reduce the generalized problem F C = S C ε to standard form each SCF
    // iteration. COLUMN-MAJOR (Eigen::MatrixXd, not the row-major project Matrix)
    // so its raw buffer can be passed straight to the column-major Fortran
    // LAPACK dsygst — a row-major buffer would feed dsygst Lᵀ and corrupt the SCF.
    Eigen::MatrixXd m_X;
    // Seeded LOBPCG (eigensolver="lobpcg") subspace recycled across SCF iterations: the previous
    // iteration's lowest-kb standard-basis eigenvectors (n × kb), used as the next solve's initial
    // guess. Empty/size-mismatched → LOBPCG cold-starts. Claude Generated.
    Eigen::MatrixXd m_eig_seed;
    Eigen::MatrixXd m_gamma;    // shell-resolved Coulomb matrix (nsh × nsh)
    std::vector<double> m_gamma_upper;   // its upper triangle by columns, m_gamma is empty then (-large_system_mode local)
    void completeGamma();
    PairBlocks m_pair_blocks;   // xtb_pair_blocks.cpp
    std::array<Eigen::MatrixXd, 3> m_dp_int;   // dipole integrals (GFN2), each nao×nao
    std::array<Eigen::MatrixXd, 6> m_qp_int;   // quadrupole integrals (GFN2), each nao×nao

    // GFN2 multipole interaction matrices (built once per geometry)
    mutable std::array<Eigen::MatrixXd, 3> m_mp_amat_sd;
    mutable std::array<std::array<Eigen::MatrixXd, 3>, 3> m_mp_amat_dd;
    mutable std::array<Eigen::MatrixXd, 6> m_mp_amat_sq;
    /// Bumped by every setupMultipole(); keys the device copy of the matrices above
    /// (GpuScfBackend::beginMultipolePotential). Claude Generated (Oct 2026).
    unsigned long long m_mp_version = 0;
    /// The device multipole potential failed once in this object: stay on the host path.
    bool m_mp_device_failed = false;
    std::vector<double> m_mp_mrad;
    std::vector<double> m_mp_dkernel;
    std::vector<double> m_mp_qkernel;
    bool m_mp_initialized = false;
    bool m_mp_ints_deferred = false;   // host m_dp_int/m_qp_int not built yet (GPU large system)
    bool m_wfn_on_device = false;      // converged P/C not downloaded yet (GPU large system)
    /// Claude Generated (Oct 2026): S, H0, L (m_X) and gamma stay on the device after the device integral build and
    /// are copied into the host matrices only when a host consumer asks (host SCF loop, host gradient, responses,
    /// getters ...): downloaded from the device if it still holds this geometry, else rebuilt on the host.
    /// CURCUMA_HOST_INTS_EAGER=1 downloads them at once as before.
    void ensureHostIntegrals(const char* who = nullptr) const;
    void ensureHostIntegralsImpl(const char* who);
    mutable bool m_host_ints_deferred = false;
    /// G1b (Nov 2026): with a cell the device built S/H0/L; the host copies of these three (not gamma, which the
    /// host keeps) are fetched by the first consumer. ensureHostGamma() is the check of the gamma-only consumers.
    mutable bool m_pbc_sx_deferred = false;
    void ensureHostGamma(const char* who = nullptr) const
    { if (m_host_ints_deferred) const_cast<XTB*>(this)->ensureHostIntegralsImpl(who); }
    /// Oct 2026: hand the D4 generator the device-computed covalent CN (no host O(nat^2) loop in GenerateParameters).
    void primeD4CnFromDevice(const Matrix& geom_bohr) const;
    bool m_dev_potentials = false;     // Oct 2026: the gradient reads the potentials the device built (no host m_pot)

    // B0 (Jul 2026): setupMultipole() sub-phase timings (ms), for the verbosity-3
    // setup report. The single "multipole setup" bucket could not be attributed.
    double m_mp_t_ao_ints = 0.0;   ///< pass 1: O(nao^2) AO dipole/quadrupole integrals
    double m_mp_t_d_block = 0.0;   ///< pass 1b: d-touching shell pairs (serial)
    double m_mp_t_shift   = 0.0;   ///< pass 2: origin shift + traceless transform
    double m_mp_t_cn_mrad = 0.0;   ///< steps 3-4: CN + damping radii
    double m_mp_t_amat    = 0.0;   ///< step 5: O(nat^2) interaction matrices
    // Debug (Jul 2026): when true, calculateGradient() skips the GFN2 multipole
    // (AES) gradient (§5 direct interaction + mrad/CN chain + AP5b integral Pulay).
    // Used by auditMultipoleGradient() to isolate the analytic multipole gradient
    // as g(full) - g(mp_off) and FD-check it against the frozen-density multipole
    // energy. Zero effect on the default path.
    bool m_mp_grad_off = false;
    bool m_coulomb_grad_off = false;   // debug: skip the ES2 Coulomb gradient (section 3)
    bool m_d4_grad_off = false;        // debug: skip the D4 dispersion gradient (section 3b)
    bool m_repulsion_grad_off = false; // debug: skip the repulsion gradient (section 1)
    bool m_sval_h0_only = false;       // debug: sval = 2·P·h_av (drop −2W and the charge-Pulay)
                                       //   -> with all potential terms gated off, the gradient
                                       //      becomes exactly Tr(P·dH0/dR) (the band term).
    bool m_cnchain_off = false;        // debug: skip section 4 (the CN chain-rule that
                                       //   distributes dEdcn into forces). With m_sval_h0_only
                                       //   this isolates the band term's overlap+shpoly part
                                       //   (2·P·h_av·dS + G_shpoly) from its H0/CN chain part.
    bool m_d4_variational_qresp = false;  // F5: handle the GFN2 self-consistent-D4 q-response
                                       //   variationally (dE_D4/dq in the gradient v_at → charge-Pulay
                                       //   + W, exactly like tblite) instead of the separate eeq/cpscf
                                       //   response. Default ON for d4_charge_source="mulliken" (set in
                                       //   Calculation before calcDispersionEnergy). CURCUMA_D4_NONVARIATIONAL
                                       //   forces the legacy separate-response path for A/B validation.

    // Energy components
    double m_E_electronic    = 0.0;
    double m_E_repulsion     = 0.0;
    double m_E_coulomb_shell = 0.0;
    double m_E_third_order   = 0.0;
    double m_E_multipole     = 0.0;
    double m_E_halogen_bond  = 0.0;
    double m_E_dispersion    = 0.0;
    double m_E_total         = 0.0;
    // Electronic free-energy term -T*S (Mermin/Fermi entropy). Only non-zero when
    // Fermi smearing produces fractional occupations (small-gap systems). Folded
    // into the electronic container to match tblite/xtb, which report the free
    // energy A = E - T*S. Claude Generated.
    double m_E_entropy       = 0.0;
    // Spin-polarisation energy 1/2 sum W m m (included in m_E_electronic); 0 unless spinPolActive().
    double m_E_spin          = 0.0;
    bool   m_spin_pol        = false;   ///< -xtb.spin_polarization
    double m_spin_pol_scale  = 1.0;     ///< -xtb.spin_polarization_scale (tblite wscale)
    // Spin polarisation on the CUDA device loop (Claude Generated, Nov 2026): the last iteration's
    // beta orbitals and both Fermi fillings, kept for the device W (spinWeightedDensity) and for
    // the host gradient fallback, which rebuilds m_wfn.W from them (spinHostEnergyWeightedDensity).
    bool   m_gpu_spin_loop   = false;   ///< this SCF ran spin-polarised on the device loop
    bool   m_gpu_spin_channels = false; ///< with GpuScfBackend::useSpinChannels
    bool   m_gpu_spin_lazy   = false;   ///< P, Pm and the orbitals are still on the device (ensureHostWavefunction)
    Matrix m_gpu_spin_Cb;               ///< beta eigenvectors (host copy after finalizeSpin)
    Vector m_gpu_spin_eb, m_gpu_spin_fa, m_gpu_spin_fb;   ///< beta eps; alpha / beta occupations [0,1]

    // SCF config / state
    int    m_scf_max_iter    = 150;
    bool   m_scf_criterion_xtb = false;  // true: xtb rule (RMS dq/sqrt(nat), |dE|, one extra iteration), scf_accuracy scales it
    double m_scf_accuracy      = 1.0;    // xtb 'acc': qconv = 1e-4*acc (GFN2) / 2e-5*acc (GFN1), econv = 1e-6*acc; xtb MD uses 2.0
    double m_scf_threshold   = 2.0e-5;  // max|dq_shell|; 2e-5 since Nov 2026 (was 1e-5), docs/SCF_THRESHOLD_2026-11.md
    double m_scf_damping     = 0.4;
    double m_electronic_temp = 300.0;  // K; 0 → integer occupation
    bool   m_scf_converged   = false;
    int    m_scf_iterations  = 0;

    // X-I3 (Claude Generated): geometry-keyed cache for computeCoordinationNumbers()
    // (called up to 3× per Calculation). Invalidated in UpdateMolecule/InitialiseMolecule.
    mutable Vector m_cn_cache;
    mutable bool   m_cn_cache_valid = false;

    // Hard-error state (Claude Generated). Reset at the top of Calculation(), set by
    // setHardError() at genuine solve breakdowns so the wrapper / EnergyCalculator can
    // refuse the result instead of silently returning E=0.
    bool        m_has_error = false;
    std::string m_error_message;
    void setHardError(const std::string& msg);

    // Intra-SCF eigensolve timing buckets (ms), summed over iterations by
    // solveEigen() and printed at verbosity >= 3. Reset in Calculation().
    // Claude Generated 2026-06 (SCF profiling).
    mutable double m_t_xfx = 0.0;   // X·F·X transform (two GEMMs)
    // Claude Generated (Sep 2026): the reduce timer above covers a row-major -> column-major
    // copy of F plus the LAPACK call; they are timed separately here because the copy turned out
    // to be a large share. m_blas_threads records what the BLAS actually had during the solve.
    mutable double m_t_xfx_copy = 0.0;
    mutable int    m_blas_threads = 0;
    mutable int    m_eig_calls_native = 0, m_eig_calls_fp32 = 0, m_eig_calls_lapack = 0;
    mutable double m_t_diag = 0.0;  // dsyevd standard eigensolve
    mutable double m_t_back = 0.0;  // back-transform C = X·C~ (one GEMM)
    mutable double m_t_dens = 0.0;  // density P = C·occ·Cᵀ
    mutable double m_t_pop_nsh = 0.0, m_t_pop_mp = 0.0;  // updatePopulations: shell Mulliken / GFN2 moments (Nov 2026)

    // SCF convergence strategy (Claude Generated). Default is Broyden charge
    // mixing (tblite-style) — robust on stiff systems and energy-identical to
    // DIIS on the established set. `-scf_mode diis` selects the historic path.
    ScfMode     m_scf_mode      = ScfMode::Broyden;
    int         m_diis_start    = 5;     // damped warmup iterations before DIIS
    int         m_diis_subspace = 6;     // DIIS history depth (Fock matrices kept)
    double      m_level_shift   = 0.2;   // virtual-orbital shift magnitude (Eh), LevelShift mode
    std::string m_scf_guess     = "eeq"; // initial charge guess: "eeq" (default, dftd4 EEQ) | "h0" (bare) | "fragments" (converged fragments)
    bool        m_scf_allow_unconverged = false; // Sep 2026: unconverged SCF = hard error unless set
    // xtb and tblite disagree on the STO-6G 4s/4p expansion; curcuma follows
    // tblite (the better fit to the exact Slater function). Set true to
    // reproduce the xtb binary bit-for-bit on K, Ca and Ge-Kr. STO_CGTO.hpp.
    bool        m_sto6g_legacy_4sp = false;
    // D4 ATM cutoff (Bohr). 25.0 = tblite (default), 40.0 = xtb. Carries the ENTIRE
    // GFN2 energy deviation against xtb on molecules extending past ~25 Bohr, and
    // ~45 % of the gfn2 runtime on a 231-atom system. Claude Generated (Sep 2026).
    // Nov 2026: 0 = automatic (25 tblite, 40 with scf_criterion xtb), read via d4AtmCutoffEffective().
    double      m_d4_atm_cutoff = 0.0;
    double      m_d4_pair_cutoff = 0.0;  // D4 two-body cutoff (Bohr); 0 = automatic (50 tblite disp2, 72 xtb); Nov 2026
    // Runaway-solution recovery (Claude Generated, Sep 2026). The GFN third-order term
    // scales as q^3 and is unbounded below, so an SCF started far from the ground state
    // can converge to a spurious stationary point with absurd charges. Observed on
    // GMTKN55 W4-11/so3 with gfn1: the single-shot EEQ guess put iteration 0 at
    // -32.7 Eh (SO2, the closest analogue, starts at -11.7), and the SCF settled at
    // -108.066 Eh against xtb's -17.649, with a third-order term of -134.6 Eh. Starting
    // from the bare-H0 guess instead reproduces xtb to 1e-8. The reference's own default
    // guess is "sad" (q = charge/nat, i.e. zero for a neutral molecule; tblite
    // app/cli.f90:585), which is what H0 amounts to here. Rather than change curcuma's
    // faster EEQ default for everyone, the converged charges are checked and the whole
    // calculation is redone from H0 when they are physically impossible. If H0 ends on the
    // same kind of distribution the result is kept with a warning (SiH3-, GFN1: the solution
    // of xtb itself, Si = -5.55 e); H0 as the only start fails elsewhere (ALKBDE10/lio, GFN2).
    bool m_force_h0_guess = false;   ///< set by the retry; suppresses the EEQ guess
    bool m_in_scf_retry   = false;   ///< guards against recursing more than once
    bool m_scf_unconverged = false;  ///< the last Calculation() ran out of iterations
    bool m_scf_rescue     = false;   ///< an unconverged SCF is reported to scfFromHigherTemperature() without a message
    double scfFromHigherTemperature(bool gradient);
    std::string m_eigensolver   = "mkl"; // eigensolve backend: "mkl" (dsyevd) | "native"/"dnc"
    // FP32 early-iteration eigensolve (MKL path), ON by default since Jul 2026.
    // The eigensolve is ~58% of native-GFN runtime after the shell-pair-blocked
    // integrals, so this is the largest single CPU lever: complex/231 single core
    // gfn2 1077 -> 916 ms, gfn1 1027 -> 787 ms. Convergence is never accepted on an
    // FP32 step, so the fixed point stays FP64. NOTE the Vulkan wrapper explicitly
    // turns this back OFF — it is measured net-negative there (see xtb_vulkan_method.cpp).
    bool        m_scf_mixed_precision = true;
    double      m_scf_fp32_threshold  = 1.0e-3;  // switch FP32→FP64 once max|dq| < this
    double      m_scf_fp32_threshold_cpu = 0.0;     // CPU run up to kFp32CpuMaxAtoms; 0 = m_scf_fp32_threshold (Dec 2026)
    double      m_scf_fp32_threshold_device = 0.0;  // device-resident loop only; 0 = m_scf_fp32_threshold (Nov 2026)
    bool        m_gpu_gfn1_resident   = true;    // Oct 2026: GFN1 on the fully device-resident loop (scf_gpu_gfn1_resident)
    bool        m_gpu_partial_diag    = false;   // opt-in GPU partial diagonalisation (AP1; net-neutral, see PARAM)
    // Tunables that were environment variables / hard-coded heuristics until Sep 2026.
    // Defaults reproduce the previous behaviour exactly. Claude Generated.
    int         m_eig_max_threads     = 0;       // 0 = follow -threads (CURCUMA_EIG_MAX_THREADS overrides)
    // Levers of -xtb.fast_cpu (Nov 27, 2026). False here = the old path for an XTB object nobody configures (internal
    // fragment guess solvers, unit tests); every NativeXtbMethod runs applyXtbScfConfig(), which since Nov 30, 2026
    // switches eig, ints, atm and reduce on by default.
    bool        m_fast_eig            = false;   // dsytrd on the largest-L3 domain, rest of the eigensolve on all threads
    bool        m_fast_ints           = false;   // S/H0 and multipole integrals once per unordered shell pair, mirrored
    bool        m_fast_atm            = false;   // D4 ATM damping power from a per-pair table
    bool        m_fast_reduce         = false;   // scf_reduce auto takes dsygst at every thread count
    bool        m_fast_place          = false;   // eigensolve threads pinned one per CPU of the mask (lever place)
    bool        m_fast_icut           = false;   // molecular S/H0/multipole integrals skipped beyond the cutoff (lever icut)
    double      m_icut_bohr           = 0.0;     // its cutoff in bohr, 0 = tblite rule
    std::string m_scf_reduce          = "auto";  // auto | sygst | trsm
    int         m_scf_reduce_threads  = 8;       // 'auto' takes trsm from this thread count up
    int         m_fp32_stall_patience = 3;       // FP32 iterations without progress before FP64 (0 = off)
    double      m_fp32_false_fixpoint = 10.0;    // FP64/FP32 residual ratio that unmasks a false fixed point (0 = off)
    std::string m_gpu_mp_otf          = "auto";  // GFN2 GPU multipole matrices: auto | on | off
    // Optional GPU eigensolver; default unset → CPU path unchanged. Claude Generated.
    ExternalEigensolver m_external_eigensolver;
    bool        m_eig_fp32 = false;              // per-iteration flag set by the SCF loop
    // CPU pseudo-diagonalisation state (Oct 2026): flags set by the SCF loop, counters for the log.
    bool        m_pseudo_cpu = false;
    double      m_pseudo_max_dq = 0.05;
    int         m_pseudo_max_steps = 8;
    int         m_pseudo_min_nao = 1500;         // below this the eigensolve is cheap and the extra full solve costs more
    bool        m_eig_pseudo = false;            // this iteration may take a pseudo step (set by the SCF loop)
    bool        m_pseudo_used = false;           // this iteration DID take one (convergence is never accepted on it)
    bool        m_pseudo_c_valid = false;        // m_wfn.C holds this SCF's eigenvectors (full solve or pseudo step)
    int         m_pseudo_consecutive = 0;
    int         m_pseudo_taken = 0, m_pseudo_rejected = 0;
    // Orbitals of the previous geometry on the CPU (xtb_orbital_carry.cpp, Claude Generated, Dec 2026)
    bool        m_carry_cpu = false;             // -scf_carry_orbitals
    double      m_refine_max_angle = 0.02;       // -scf_refine_max_angle, 0 = off
    int         m_refine_steps = 0;              // of this SCF
    int         m_refine_age = 0;                // geometries since the last eigensolve (refineCarry)
    bool        m_refine_converged = false;      // m_split belongs to a converged SCF of this molecule
    bool        m_refine_ok = false;             // this SCF may use refineStep(): F as pair blocks, no refusal for want of a gap
    bool        m_refine_early = false;          // this iteration would be FP32 without refineStep(): its replacement if refused
    int         m_carry_min_nao = 400;             // -scf_carry_min_nao
    double      m_carry_dq = 0.0;                // max|dq| of the previous iteration
    double      m_carry_rest = 0.0;              // bound of |C_o^T S C_o - 1| left by steps that only restored the norms
    int         m_carry_max_age = 200;           // geometries in a row without a full solve
    double      m_carry_cg_tol = 0.01;           // residual of the rotation angles relative to its start
    int         m_carry_state = 0;               // 0 = no orbitals, 1 = of the previous geometry or this one
    int         m_carry_age = 0;
    int         m_carry_steps = 0;               // rotation steps of this SCF
    bool        m_carry_active = false;          // inside an SCF that uses them
    std::shared_ptr<EigenSplit> m_split;         // state of splitEigensolve()
    SpinChannel m_channel[2];                    // alpha, beta
    bool        m_channels = false;              // the last SCF iteration was solveSpinPairs()
    std::shared_ptr<EigenSplit> m_refine_prev;   // orbitals of the previous geometry for refineCarry()
    bool        m_density_pairs = false;         // P is in PairBlocks::Column::p only, m_wfn.P is not made
    bool        m_s_pairs = false;               // S is in the blocks only, m_S is empty (-large_system_mode local)
    bool        m_h0_pairs = false;              // H0 is in PairBlocks::Column::h only, m_H0 is empty
    Matrix      m_S_space;                       // storage of the former overlap matrix: new pages cost more than writing it
    bool        m_fock_pairs = false;            // F is in PairBlocks::Column::f only, m_F is empty
    bool        m_density_pairs_ok = false;      // the caller of solveEigen() reads no other elements
    bool        m_split_ok = false;              // the caller of solveEigen() can do without m_wfn.C
    bool        m_carry_pending = false;         // m_wfn.C / eps are not eigenvectors yet (carryEigenvectors)
    bool        m_x_pending = false;             // Cholesky factor of S not built, solveEigen does it when needed
    bool        m_carry_used = false;            // this iteration was a rotation step
    bool        m_carry_exact = false;           // its angles were small enough to accept convergence
    Eigen::MatrixXd m_carry_co, m_carry_goo;     // occupied orbitals (nao x nocc), C_o^T F C_o
    Eigen::MatrixXf m_carry_cv;                  // virtual orbitals
    Eigen::MatrixXd m_carry_x;                   // S C_o between two late steps
    Eigen::MatrixXf m_carry_sf, m_carry_gvv;     // S in FP32, C_v^T F C_v
    // Optional device-resident SCF backend (GPU port Stage 2); non-owning, set by
    // the GPU wrapper, default null → CPU SCF unchanged. Claude Generated.
    GpuScfBackend* m_gpu_scf = nullptr;
    // X-I1: true when the basis contains a d shell. The device integral / SCF /
    // gradient kernels are s/p-only, so for d-containing systems those device
    // paths fall back to the (validated) CPU path; the atom-based D4/EEQ device
    // paths stay (d-independent). Set in buildBasis. Device d kernels are a
    // follow-up (see docs/SQM_DSHELL_WP.md B6). Claude Generated.
    bool m_has_dshell = false;
    // GPU: the molecule-constant flattened basis is uploaded to the device only
    // when the basis is (re)built (set in buildBasis), not every geometry — so
    // MD/opt steps re-upload only xyz and recompute the integrals. Claude Generated.
    bool m_gpu_basis_dirty = true;

    Vector m_coordination_numbers;   ///< CN, filled in Calculation()

    // GFN2 D4 dispersion (forward-declared types to keep this header light)
    // — implementation in xtb_native.cpp, gradient hook in xtb_gradient.cpp.
    // Created lazily on first dispersion evaluation; only meaningful for GFN2.
    mutable std::unique_ptr<::D4ParameterGenerator> m_d4_generator;
    mutable std::unique_ptr<curcuma::dispersion::D4Evaluator> m_d4_evaluator;
    // GFN1 D3(BJ) dispersion — energy from D3ParameterGenerator, geometry
    // gradient by finite differences (the generator exposes no analytic grad).
    mutable std::unique_ptr<::D3ParameterGenerator> m_d3_generator;
    mutable Matrix m_disp_gradient;       ///< Cached D3/D4 geometry gradient (Eh/Bohr)
    mutable Vector m_disp_dEdcn;          ///< Cached D4 dE/dCN (Eh per CN unit)
    mutable Vector m_disp_dEdq;           ///< Cached D4 dE/dq (Eh per electron), q-response
    mutable bool   m_disp_gradient_valid = false;
    // Claude Generated (2026-05): D4 "prepared for this geometry" guard. The heavy
    // D4 setup (CN + Gaussian weights + C6 reference) is geometry-dependent and fixed
    // across SCF iterations; only the SCF Mulliken charges change. Reset to false at
    // the top of Calculation() (new geometry -> re-prepare); set true after the first
    // GenerateParameters of the current geometry so per-SCF addDispersionPotential()
    // only refreshes the charges instead of regenerating the full reference set.
    mutable bool   m_d4_prepared = false;
    bool           m_pbc_dev_wfn = false;        ///< G5b: the device eigenvectors are m_wfn.C of this SCF (finalize)
    mutable bool   m_pbc_d4_dev_ready = false;   ///< G4b: device D(i, j) of this geometry built (reset with m_d4_prepared)
    mutable int    m_d4_genparams_calls = 0;  // diagnostic: GenerateParameters calls (verbosity>=3)
    // GFN2 component audit (Claude Generated): when set, calcDispersionEnergy
    // skips the Mulliken CPSCF charge-response fold. The diagnostic injects a
    // density without running SCF, so m_wfn.C / m_wfn.eps are empty and the
    // Z-vector solver in computeMullikenChargeResponse would dereference into
    // unallocated MO storage. The dispersion *energy* is still computed.
    mutable bool   m_disp_audit_mode = false;

    // D4 charge-response source: "eeq" (dftd4-conform, default) or "mulliken"
    // (CPSCF response on the GFN2 SCF). Empty disables the q-response term
    // (static-prefactor mode). Set from config in the constructor.
    std::string m_d4_charge_source = "mulliken";

    // ── Implicit solvation (Claude Generated, June 2026) ──
    // Self-consistent ALPB (later GBSA/CPCM) coupled into the SCF. The model is
    // built in InitialiseMolecule when m_solvent != "none"; its potential v = B*q
    // enters the Fock via m_pot.v_at each iteration, its energy is added to
    // m_E_total (separately, NOT into Tr(P*H0)), and its gradient is added in
    // Eh/Bohr before the final unit conversion. See docs/SQM_SOLVATION_WP.md.
    std::unique_ptr<ImplicitSolvationModel> m_solvation;
    std::string m_solvent = "none";   ///< solvent name; "none" disables solvation
    int    m_solvent_model = 0;        ///< 0=none, 1=CPCM, 2=GBSA, 3=ALPB, 4=COSMO (ddCOSMO)
    double m_solvent_epsilon = -1.0;   ///< explicit dielectric (COSMO); -1 = from name
    int    m_cosmo_nang = 230;         ///< COSMO surface grid; cavity grid nearest to half of it (xtb)
    int    m_cosmo_lmax = 6;           ///< COSMO spherical-harmonics order (xtb)
    double m_cosmo_conv = 1.0e-8;      ///< COSMO linear-solver threshold (xtb)
    double m_cosmo_eta = 0.2;          ///< COSMO switching-region width (xtb)
    std::string m_solvent_state = "gsolv";   ///< reference state: gsolv | bar1M | reference
    double m_E_solvation = 0.0;        ///< last solvation free energy (Eh)

    // Warm-start and iterative-mode state (Claude Generated).
    // m_warmstart: reuse converged q_sh from the previous call as initial guess.
    //   UpdateMolecule() saves q_sh to m_warmstart_q_sh before clearing it;
    //   Calculation() restores it as the starting shell-charge vector.
    // m_keep_diis: when true, DIIS/Broyden history survives across geometry steps
    //   (experimental; default false — old error vectors from a different geometry
    //   typically slow convergence).
    // m_is_iterative: raises SCF display threshold so -verbosity 2 is needed
    //   to see per-iteration output (SP default needs only -verbosity 1).
    bool   m_warmstart      = true;   ///< on by default; harmless for SP (no saved guess)
    Vector m_warmstart_q_sh;          ///< Converged q_sh saved before geometry update
    // GFN2: the rest of the converged SCC vector (atomic dipoles/quadrupoles), saved
    // alongside q_sh so the warm-start restores the FULL state [q_sh; dp_at; qp_at].
    // Restoring only q_sh leaves the multipoles to re-converge from zero each geometry
    // step, keeping the GFN2 opt/md SCF plateaued instead of dropping toward the
    // GFN1-like few-iteration tail. Claude Generated (opt/md warm-start).
    Eigen::MatrixXd m_warmstart_dp_at; ///< Converged 3×nat atomic dipoles (GFN2)
    Eigen::MatrixXd m_warmstart_qp_at; ///< Converged 6×nat atomic quadrupoles (GFN2)
    Vector m_warmstart_m_sh;           ///< Converged shell magnetisation (spin_polarization)
    bool   m_keep_diis      = false;  ///< preserve DIIS/Broyden history across steps
    bool   m_is_iterative   = false;

    // Multi-step SCC extrapolation (Claude Generated, opt-in). Generalises the
    // 1-step warm-start: instead of reusing only the previous converged SCC vector,
    // predict the new-geometry SCC vector from a history of the last few converged
    // steps. m_scf_history holds the packed SCC vectors (packSccState()), most-recent
    // at front(); a poor prediction only costs iterations (guess mode keeps full SCF).
    //   m_scf_extrapolation: "none" (default, 1-step) | "aspc" | "gauss" | "local"
    //   m_scf_extrap_order : ASPC order k (history k+2) / Gauss polynomial degree
    //   m_scf_extrap_apply : "guess" (full SCF) | "xlbomd" (corrector-only, experimental)
    //   m_scf_xlbomd_correctors: corrector SCF maps per step in xlbomd mode
    std::string m_scf_extrapolation   = "none";
    int         m_scf_extrap_order    = 3;
    std::string m_scf_extrap_apply    = "guess";
    int         m_scf_xlbomd_correctors = 1;
    bool        m_xlbomd_warned       = false; ///< one-shot "xlbomd experimental" notice
    Eigen::MatrixXd m_scf_geometry;                      ///< geometry of the last SCF (mode "local")
    std::deque<Eigen::MatrixXd> m_scf_history_geometry;  ///< geometries of m_scf_history (mode "local")
    std::deque<Eigen::VectorXd> m_scf_history; ///< packed converged SCC vectors, front=newest
    // XL-BOMD (apply=xlbomd): the time-reversibly propagated auxiliary SCC trajectory
    // (NOT converged densities — the dynamical variable of the extended Lagrangian).
    // Bootstrap seeds it with converged states; the Niklasson integrator advances it
    // per step. front()=newest, length K+1. Claude Generated (Phase 2).
    std::deque<Eigen::VectorXd> m_xlbomd_aux;

    // DIIS and Broyden mixers promoted from stack-local to member variables so
    // their history can optionally be preserved across Calculation() calls
    // (m_keep_diis=true). Reset unconditionally by default.
    DIISAccelerator m_diis;
    BroydenMixer    m_broyden;

    // SCF preconditioner matrix M from CURCUMA_SCF_PRECOND_FILE (Claude Generated, Oct 2026,
    // debug/experiment path). Read once per XTB object; re-read when path or mtime change.
    std::shared_ptr<const PrecondMatrix> m_scf_precond_M;
    std::string  m_scf_precond_path;
    long long    m_scf_precond_mtime = 0;

    // -scf_precond frag (Claude Generated, Oct 2026; xtb_precond.cpp). The block preconditioner is
    // built at the first SCF that uses it and kept with the geometry it was built at; rebuilt for
    // a new molecule or when the RMS displacement exceeds m_scf_precond_rebuild_rms (0 = never).
    std::string  m_scf_precond = "none";            // none | frag
    std::string  m_scf_precond_guard = "g2:4:best"; // ScfPrecondGuard spec, "off" = no guard
    double       m_scf_precond_rebuild_rms = 0.0;   // Angstrom
    int          m_scf_precond_max_frag_atoms = 100;   // molecules above this keep the scalar seed (0 = no limit)
    int          m_scf_precond_segment_atoms = 0;      // >0: segment larger molecules (RAS), heavy atoms per segment
    std::string  m_scf_precond_jacobian = "fd";      // cluster Jacobian: fd (central differences) | response
    double       m_scf_precond_segment_radius = 2.0;   // RAS domain radius around a segment (Angstrom)
    bool         m_scf_precond_warned = false;      // "ignored" warning given once per object
    bool         m_scf_precond_input_warned = false;   // invalid setter input warned once per object
    bool         m_scf_precond_share = false;       // share M process-wide (Hessian workers only)
    std::string  m_scf_precond_guard_checked;       // guard spec already parsed (warn once per spec)
    std::shared_ptr<const SchwarzPreconditioner> m_scf_precond_frag;
    // Device copy (Claude Generated, Oct 2026): M of m_scf_precond_dev_src is uploaded to the
    // resident CUDA loop under m_scf_precond_dev_tag (process-unique, 0 = none) and re-uploaded
    // only when the device holds another tag.
    std::shared_ptr<const SchwarzPreconditioner> m_scf_precond_dev_src;
    unsigned long long m_scf_precond_dev_tag = 0;
    Matrix           m_scf_precond_geom;            // geometry (Angstrom) M was built at
    std::vector<int> m_scf_precond_atoms;           // atomic numbers M was built for
    // Fragment objects only: compute the SCC Jacobian after convergence into m_scf_jac_result.
    bool          m_scf_jac_capture = false;
    PrecondMatrix m_scf_jac_result;

    // Intra-molecule parallelism (Claude Generated). m_intra_threads is the budget
    // granted by the wrapper (global -threads); m_pool is the persistent worker pool,
    // created lazily by ensurePool() only for a single large molecule and reused
    // across SCF iterations and geometry steps. unique_ptr to a forward-declared type;
    // ~XTB() is defined in the .cpp where CxxThreadPool is complete.
    int m_intra_threads = 1;
    mutable std::unique_ptr<CxxThreadPool> m_pool;
};

/* ------------------------------------------------------------------------- *
 *  Apply SCF-convergence settings from a controller JSON to a native XTB.
 *
 *  Reads the "xtb" config scope first (-xtb.<name>, flat flags of module xtb
 *  such as -scf_guess), then the shared "scf" scope (-scf_threshold, -scf_mode,
 *  ...), then the top-level as a fallback. Keys absent from the config leave the
 *  native defaults untouched, so a plain run is unchanged.
 *  Shared by the GFN1 and GFN2 wrappers. Claude Generated.
 * ------------------------------------------------------------------------- */
inline void applyXtbScfConfig(XTB& xtb, const json& cfg)
{
    // Look up `key` in cfg["xtb"] first, then in the shared cfg["scf"] scope (Oct 2026,
    // scf_parameters.h; MethodFactory::applySharedScfScope has already dropped its "method
    // default" markers and resolved its aliases), then cfg at top level; call `apply` with
    // the value if found.
    auto lookup = [&](const char* key, auto&& apply) {
        if (cfg.contains("xtb") && cfg["xtb"].is_object() && cfg["xtb"].contains(key))
            apply(cfg["xtb"][key]);
        else if (cfg.contains("scf") && cfg["scf"].is_object() && cfg["scf"].contains(key))
            apply(cfg["scf"][key]);
        else if (cfg.contains(key))
            apply(cfg[key]);
    };
    // SCF iteration limit (Oct 2026): scf_max_iterations, or the old spellings max_iterations /
    // SCFmaxiter in the xtb scope. Values <= 0 keep the native default (150).
    {
        const json* n = nullptr;
        if (cfg.contains("xtb") && cfg["xtb"].is_object())
            for (const char* k : { "scf_max_iterations", "max_iterations", "SCFmaxiter" })
                if (!n && cfg["xtb"].contains(k)) n = &cfg["xtb"][k];
        if (!n && cfg.contains("scf") && cfg["scf"].is_object() && cfg["scf"].contains("scf_max_iterations"))
            n = &cfg["scf"]["scf_max_iterations"];
        if (!n && cfg.contains("scf_max_iterations"))
            n = &cfg["scf_max_iterations"];
        if (n && n->is_number())
            xtb.setScfMaxIter(static_cast<int>(std::lround(n->get<double>())));   // CLI numbers arrive as double
    }

    {
        std::string save, restart;
        int interval = 0;
        bool orbitals = true;
        lookup("wf_save",          [&](const json& v){ if (v.is_string()) save = v.get<std::string>(); });
        lookup("wf_restart",       [&](const json& v){ if (v.is_string()) restart = v.get<std::string>(); });
        lookup("wf_save_interval", [&](const json& v){ if (v.is_number()) interval = static_cast<int>(std::lround(v.get<double>())); });
        lookup("wf_orbitals",      [&](const json& v){ if (v.is_boolean()) orbitals = v.get<bool>(); else if (v.is_number()) orbitals = v.get<double>() != 0.0; });
        xtb.setWavefunctionSave(save, interval, orbitals);
        xtb.setWavefunctionRestart(restart);
    }

    lookup("scf_mode",     [&](const json& v){ if (v.is_string()) xtb.setScfMode(v.get<std::string>()); });
    lookup("scf_guess",    [&](const json& v){ if (v.is_string()) xtb.setScfGuess(v.get<std::string>()); });
    lookup("scf_allow_unconverged", [&](const json& v){ if (v.is_boolean()) xtb.setScfAllowUnconverged(v.get<bool>()); else if (v.is_number()) xtb.setScfAllowUnconverged(v.get<double>() != 0.0); });
    lookup("sto6g_legacy_4sp", [&](const json& v){ if (v.is_boolean()) xtb.setSto6gLegacy4sp(v.get<bool>()); });
    lookup("d4_atm_cutoff", [&](const json& v){ if (v.is_number()) xtb.setD4AtmCutoff(v.get<double>()); });
    lookup("d4_pair_cutoff", [&](const json& v){ if (v.is_number()) xtb.setD4PairCutoff(v.get<double>()); });
    // Periodic cell (WP-PERIODIC-XTB P2a, Claude Generated Nov 2026); no effect without a cell.
    lookup("pbc_integral_cutoff_bohr", [&](const json& v){ if (v.is_number()) xtb.setPbcIntegralCutoff(v.get<double>()); });
    lookup("pbc_ewald_tolerance",      [&](const json& v){ if (v.is_number()) xtb.setPbcEwaldTolerance(v.get<double>()); });
    lookup("pbc_ewald_r_cut_bohr",     [&](const json& v){ if (v.is_number()) xtb.setPbcEwaldRCut(v.get<double>()); });
    lookup("pbc_coulomb_switch_bohr",  [&](const json& v){ if (v.is_number()) xtb.setPbcCoulombSwitch(v.get<double>()); });
    lookup("pbc_multipole_tblite_factors", [&](const json& v){ if (v.is_boolean()) xtb.setPbcMultipoleTbliteFactors(v.get<bool>()); });
    lookup("eigensolver",  [&](const json& v){ if (v.is_string()) xtb.setEigensolver(v.get<std::string>()); });
    lookup("scf_damping",  [&](const json& v){ if (v.is_number()) xtb.setScfDamping(v.get<double>()); });
    lookup("scf_threshold",[&](const json& v){ if (v.is_number()) xtb.setScfThreshold(v.get<double>()); });
    lookup("scf_criterion",[&](const json& v){ if (v.is_string()) xtb.setScfCriterion(v.get<std::string>()); });
    lookup("scf_accuracy", [&](const json& v){ if (v.is_number()) xtb.setScfAccuracy(v.get<double>()); });
    // scf_diis_start / scf_diis_subspace (the scf_ prefix keeps them apart from the optimiser's -diis_start); the old
    // spellings -xtb.diis_start / -xtb.diis_subspace stay valid in the xtb scope (Oct 26, 2026).
    lookup("scf_diis_start",   [&](const json& v){ if (v.is_number()) xtb.setDiisStart(static_cast<int>(std::lround(v.get<double>()))); });   // CLI numbers arrive as double
    lookup("scf_diis_subspace",[&](const json& v){ if (v.is_number()) xtb.setDiisSubspace(static_cast<int>(std::lround(v.get<double>()))); });
    if (cfg.contains("xtb") && cfg["xtb"].is_object()) {
        if (!cfg["xtb"].contains("scf_diis_start") && cfg["xtb"].contains("diis_start") && cfg["xtb"]["diis_start"].is_number())
            xtb.setDiisStart(static_cast<int>(std::lround(cfg["xtb"]["diis_start"].get<double>())));
        if (!cfg["xtb"].contains("scf_diis_subspace") && cfg["xtb"].contains("diis_subspace") && cfg["xtb"]["diis_subspace"].is_number())
            xtb.setDiisSubspace(static_cast<int>(std::lround(cfg["xtb"]["diis_subspace"].get<double>())));
    }
    lookup("level_shift",  [&](const json& v){ if (v.is_number()) xtb.setLevelShift(v.get<double>()); });
    lookup("warm_start",   [&](const json& v){ if (v.is_boolean()) xtb.setWarmStart(v.get<bool>()); });
    lookup("keep_diis",    [&](const json& v){ if (v.is_boolean()) xtb.setKeepDiis(v.get<bool>()); });
    lookup("scf_mixed_precision", [&](const json& v){ if (v.is_boolean()) xtb.setMixedPrecision(v.get<bool>()); });
    lookup("scf_fp32_threshold",  [&](const json& v){ if (v.is_number()) xtb.setFp32Threshold(v.get<double>()); });
    lookup("scf_gpu_partial_diag",[&](const json& v){ if (v.is_boolean()) xtb.setGpuPartialDiag(v.get<bool>()); });
    lookup("scf_gpu_gfn1_resident",[&](const json& v){ if (v.is_boolean()) xtb.setGpuGfn1Resident(v.get<bool>()); });
    {   // Oct 2026: CPU pseudo-diagonalisation (the GPU flag scf_pseudo_diag is read by the GPU wrapper)
        bool pd = false; double pdq = 0.0; int pst = 0; int pmin = -1;
        lookup("scf_pseudo_diag_cpu", [&](const json& v){ if (v.is_boolean()) pd = v.get<bool>(); });
        lookup("scf_pseudo_diag_max_dq", [&](const json& v){ if (v.is_number()) pdq = v.get<double>(); });
        lookup("scf_pseudo_diag_max_steps", [&](const json& v){ if (v.is_number()) pst = static_cast<int>(std::lround(v.get<double>())); });
        lookup("scf_pseudo_diag_cpu_min_nao", [&](const json& v){ if (v.is_number()) pmin = static_cast<int>(std::lround(v.get<double>())); });
        xtb.setPseudoDiagCpu(pd, pdq, pst, pmin);
    }
    lookup("scf_carry_orbitals", [&](const json& v){ if (v.is_boolean()) xtb.setCarryOrbitals(v.get<bool>()); });
    lookup("scf_refine_max_angle", [&](const json& v){ if (v.is_number()) xtb.setRefineMaxAngle(v.get<double>()); });
    lookup("scf_carry_min_nao",  [&](const json& v){ if (v.is_number()) xtb.setCarryMinNao(static_cast<int>(std::lround(v.get<double>()))); });
    // Performance knobs (Claude Generated, Sep 2026). Defaults are the measured ones;
    // these exist so a machine can be tuned without a rebuild (scripts/tuning_sweep.py).
    lookup("eigensolver_max_threads", [&](const json& v){ if (v.is_number()) xtb.setEigensolverMaxThreads(static_cast<int>(v.get<double>())); });
    {   // -xtb.fast_cpu (Claude Generated, Nov 27, 2026): levers that are not bit-identical to the old path; unknown lever
        // names are an error. Default ON since Nov 30, 2026 (operator decision, docs/SQM_THREADING.md "fast_cpu"):
        // fast_cpu true + levers "all"; -xtb.fast_cpu false or -xtb.fast_cpu_levers none restores the old path.
        // This literal is the runtime default (PARAM fast_cpu and NativeXtbMethod::getDefaultConfig() say the same).
        bool on = true;
        std::string levers = "all";
        lookup("fast_cpu", [&](const json& v){ if (v.is_boolean()) on = v.get<bool>(); else if (v.is_number()) on = v.get<double>() != 0.0; });
        lookup("fast_cpu_levers", [&](const json& v){ if (v.is_string()) levers = v.get<std::string>(); });
        bool eig = false, ints = false, atm = false, reduce = false, pdiag = false, icut = false, place = false;
        if (on) {
            std::stringstream ss(levers);
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                tok.erase(0, tok.find_first_not_of(" \t"));
                tok.erase(tok.find_last_not_of(" \t") + 1);
                if (tok == "all") eig = ints = atm = reduce = true;
                else if (tok == "none") {}                // Nov 30, 2026: no lever = the old bit-identical path
                else if (tok == "eig") eig = true;
                else if (tok == "ints") ints = true;
                else if (tok == "atm") atm = true;
                else if (tok == "reduce") reduce = true;
                else if (tok == "pdiag") pdiag = true;   // Nov 27, 2026: not part of 'all'
                else if (tok == "icut") icut = true;     // Nov 27, 2026: not part of 'all'
                else if (tok == "place") place = true;   // Nov 27, 2026: not part of 'all'
                else if (!tok.empty())
                    throw std::invalid_argument("fast_cpu_levers: unknown lever '" + tok + "' (all, none, eig, ints, atm, reduce, pdiag, icut, place)");
            }
        }
        xtb.setFastCpu(eig, ints, atm, reduce);
        // Lever pdiag = scf_pseudo_diag_cpu (its max_dq/max_steps/min_nao knobs keep their values); lever icut =
        // molecular integral cutoff (integral_cutoff_bohr, 0 = tblite rule). Claude Generated, Nov 27, 2026.
        if (pdiag) xtb.setPseudoDiagCpu(true, 0.0, 0, -1);
        xtb.setFastPlace(place);
        double icut_bohr = 0.0;
        lookup("integral_cutoff_bohr", [&](const json& v){ if (v.is_number()) icut_bohr = v.get<double>(); });
        if (!(icut_bohr >= 0.0)) throw std::invalid_argument("integral_cutoff_bohr must be >= 0 (0 = tblite rule)");
        xtb.setFastIntegralCutoff(icut, icut_bohr);
    }
    lookup("scf_reduce",              [&](const json& v){ if (v.is_string()) xtb.setScfReduce(v.get<std::string>()); });
    lookup("scf_reduce_threads",      [&](const json& v){ if (v.is_number()) xtb.setScfReduceThreads(static_cast<int>(v.get<double>())); });
    lookup("scf_fp32_stall_patience", [&](const json& v){ if (v.is_number()) xtb.setFp32StallPatience(static_cast<int>(v.get<double>())); });
    lookup("scf_fp32_false_fixpoint_factor", [&](const json& v){ if (v.is_number()) xtb.setFp32FalseFixpointFactor(v.get<double>()); });
    lookup("gpu_multipole_otf",       [&](const json& v){ if (v.is_string()) xtb.setGpuMultipoleOtf(v.get<std::string>()); });
    // Broyden seed preconditioner (Claude Generated, Oct 2026, docs/SCF_PRECOND.md).
    lookup("scf_precond",             [&](const json& v){ if (v.is_string()) xtb.setScfPrecond(v.get<std::string>()); });
    lookup("scf_precond_guard",       [&](const json& v){ if (v.is_string()) xtb.setScfPrecondGuard(v.get<std::string>()); });
    lookup("scf_precond_rebuild_rms", [&](const json& v){ if (v.is_number()) xtb.setScfPrecondRebuildRms(v.get<double>()); });
    lookup("scf_precond_max_fragment_atoms", [&](const json& v){ if (v.is_number()) xtb.setScfPrecondMaxFragmentAtoms(static_cast<int>(std::lround(v.get<double>()))); });   // CLI numbers arrive as double
    lookup("scf_precond_segment_atoms",  [&](const json& v){ if (v.is_number()) xtb.setScfPrecondSegmentAtoms(static_cast<int>(std::lround(v.get<double>()))); });   // CLI numbers arrive as double
    // Internal key set by the Hessian (not a registered parameter): share M between its worker calculators.
    lookup("_scf_precond_share",         [&](const json& v){ if (v.is_boolean()) xtb.setScfPrecondShare(v.get<bool>()); });
    lookup("scf_precond_jacobian",       [&](const json& v){ if (v.is_string()) xtb.setScfPrecondJacobian(v.get<std::string>()); });
    lookup("scf_precond_segment_radius", [&](const json& v){ if (v.is_number()) xtb.setScfPrecondSegmentRadius(v.get<double>()); });
    lookup("scf_extrapolation",      [&](const json& v){ if (v.is_string())          xtb.setScfExtrapolation(v.get<std::string>()); });
    lookup("scf_extrapolation_order",[&](const json& v){ if (v.is_number())  xtb.setScfExtrapolationOrder(static_cast<int>(std::lround(v.get<double>()))); });
    lookup("scf_extrapolation_apply",[&](const json& v){ if (v.is_string())          xtb.setScfExtrapolationApply(v.get<std::string>()); });
    lookup("scf_xlbomd_correctors",  [&](const json& v){ if (v.is_number())  xtb.setScfXlbomdCorrectors(static_cast<int>(std::lround(v.get<double>()))); });
    lookup("electronic_temperature", [&](const json& v){ if (v.is_number()) xtb.setElectronicTemperature(v.get<double>()); });
    // Spin polarisation (Claude Generated, Nov 2026); fallback literals equal the PARAM defaults in native_xtb_method.h.
    {
        bool sp = false; double sps = 1.0;
        lookup("spin_polarization",       [&](const json& v){ if (v.is_boolean()) sp = v.get<bool>(); else if (v.is_number()) sp = v.get<double>() != 0.0; });
        lookup("spin_polarization_scale", [&](const json& v){ if (v.is_number()) sps = v.get<double>(); });
        xtb.setSpinPolarization(sp, sps);
    }
    // Implicit solvation (Claude Generated, June 2026). solvent_model is a
    // descriptive name ("none"/"cpcm"/"gbsa"/"alpb"); legacy numeric codes (0..3) are
    // still accepted. The number branch also covers CLI flat-flags, which arrive as a
    // float (2.0) — an is_number_integer()-only check would silently drop them.
    // A plain number (-xtb.solvent 78.4) is a dielectric constant for COSMO, as in xtb --cosmo 78.4; the CLI
    // parser hands it over as a JSON number. Claude Generated (Nov 2026).
    lookup("solvent",         [&](const json& v){
        if (v.is_string()) xtb.setSolvent(v.get<std::string>());
        else if (v.is_number()) xtb.setSolvent(v.dump());
    });
    lookup("solvent_model",   [&](const json& v){
        if (v.is_string())      xtb.setSolventModel(v.get<std::string>());        // name or numeric string
        else if (v.is_number()) xtb.setSolventModel(static_cast<int>(std::lround(v.get<double>())));
    });
    lookup("solvent_state",   [&](const json& v){ if (v.is_string()) xtb.setSolventState(v.get<std::string>()); });
    {   // ddCOSMO discretisation (Claude Generated, Nov 2026); CLI numbers arrive as double
        int nang = 0, lmax = 0; double conv = 0.0, eta = 0.0;
        lookup("cosmo_grid",  [&](const json& v){ if (v.is_number()) nang = static_cast<int>(std::lround(v.get<double>())); });
        lookup("cosmo_lmax",  [&](const json& v){ if (v.is_number()) lmax = static_cast<int>(std::lround(v.get<double>())); });
        lookup("cosmo_conv",  [&](const json& v){ if (v.is_number()) conv = v.get<double>(); });
        lookup("cosmo_eta",   [&](const json& v){ if (v.is_number()) eta = v.get<double>(); });
        xtb.setCosmoSettings(nang, lmax, conv, eta);
    }
    lookup("solvent_epsilon", [&](const json& v){
        if (v.is_number()) xtb.setSolventEpsilon(v.get<double>());
        else if (v.is_string()) { try { xtb.setSolventEpsilon(std::stod(v.get<std::string>())); } catch (...) {} }
    });
}

} // namespace curcuma::xtb
