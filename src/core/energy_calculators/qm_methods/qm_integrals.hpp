/*
 * <Native KS-DFT 1-Electron GTO Integrals (Overlap, Kinetic, Nuclear Attraction)>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Obara-Saika / McMurchie-Davidson recurrence relations for contracted
 * cartesian Gaussian-type orbitals. Produces the overlap matrix S, the
 * kinetic-energy matrix T, the nuclear-attraction matrix V (Hamiltonian sign,
 * i.e. V_ij = -sum_C Z_C <a|1/r_C|b>), and the core Hamiltonian Hc = T + V.
 *
 * Conventions:
 *   - All quantities in atomic units (Bohr, Hartree); exponents in Bohr^-2.
 *   - Primitives are normalized at load time (basissetparser pre-multiplies the
 *     contraction coefficients by the primitive norm and renormalizes each
 *     contracted shell so that S_ii = 1). The kernels here therefore only need
 *     the raw primitives and the (already normalized) coefficients.
 *   - Cartesian 6d by default; spherical 5d is applied as a post-assembly
 *     transformation (see applySphericalTransform) for bases that use pure d
 *     (e.g. ORCA def2-SVP defaults to spherical 5d).
 *
 * Literature:
 *   - S. Obara, A. Saika, J. Chem. Phys. 84, 3963 (1986).
 *   - T. Helgaker, P. Jrgensen, J. Olsen, Molecular Electronic-Structure
 *     Theory (Wiley, 2000), ch. 9.2 (overlap), 9.4 (kinetic), 9.5 (nuclear
 *     attraction), 9.9 (McMurchie-Davidson Hermite expansion).
 *
 * Claude Generated (WP1): native 1e integrals for the curcuma KS-DFT engine.
 *
 * This program is free software under GPL-3.0
 */

#pragma once

#include "src/core/global.h"  // Matrix (Eigen::MatrixXd RowMajor)

#include "GTOIntegrals.hpp"  // GTO::Orbital, GTO::OrbitalType
#include "qm_gpu_backend.h"  // QMGpuEriTables (pointer view, no CUDA)

#include <memory>
#include <string>
#include <vector>

/**
 * @brief Native 1-electron GTO integral kernels (WP1).
 *
 * Namespace `dft1e` holds the Obara-Saika / McMurchie-Davidson integrals over a
 * contracted cartesian Gaussian basis and the cartesian->spherical d transform.
 * The basis is a flat list of GTO::Orbital (one entry per cartesian AO),
 * produced by BasisSetParser::createGTOFromBasis with pre-normalized
 * coefficients. Atom positions are passed in Bohr.
 */
namespace qmint {

// ---------------------------------------------------------------------------
// Normalization helpers (used by basissetparser at load time)
// ---------------------------------------------------------------------------

/// Double factorial (2n-1)!! with the conventions (-1)!! = 1, (-2)!! = 1.
double doubleFactorial(int n);

/// @brief Primitive cartesian Gaussian normalization factor.
///
/// N(alpha, l, m, n) = (2*alpha/pi)^(3/4) * (4*alpha)^(L/2) /
///                     sqrt( (2l-1)!! (2m-1)!! (2n-1)!! ),  L = l+m+n.
/// Multiplied into the raw contraction coefficient at load time so each
/// primitive in a contracted shell is individually normalized.
double primitiveNorm(double alpha, int l, int m, int n);

/// @brief Renormalize a contracted shell so its self-overlap is exactly 1.
///
/// `orb.coefficients` are assumed already multiplied by primitiveNorm (raw
/// basis-file coeff * N). This computes S_ii = sum_{a,b} c_a c_b <g_a|g_b>
/// (using the overlap primitive) and divides every coefficient by sqrt(S_ii).
/// Call once per orbital after pre-normalizing the primitives.
void normalizeOrbitalSelfOverlap(GTO::Orbital& orb);

// ---------------------------------------------------------------------------
// 1-electron matrices (cartesian, contracted)
// ---------------------------------------------------------------------------

/// @brief Overlap matrix S (nbf x nbf) for a contracted cartesian GTO basis.
/// @param basis  Flat list of contracted cartesian orbitals (Bohr centers).
Matrix buildOverlap(const std::vector<GTO::Orbital>& basis);

/// @brief Kinetic-energy matrix T (nbf x nbf) via the gradient identity
///        T_ab = (1/2) <grad g_a | grad g_b> (reuses the OS overlap primitives).
Matrix buildKinetic(const std::vector<GTO::Orbital>& basis);

/// @brief Nuclear-attraction matrix V (Hamiltonian sign).
///
/// V_ij = - sum_C Z_C <g_i | 1/r_C | g_j>, computed via McMurchie-Davidson
/// Hermite expansion + Boys function F_n. Core Hamiltonian is Hc = T + V.
/// @param atomZ         nuclear charges (element numbers)
/// @param atomPosBohr   atom coordinates in Bohr (rows = atoms, cols = x/y/z)
Matrix buildNuclearAttraction(const std::vector<GTO::Orbital>& basis,
                              const std::vector<int>& atomZ,
                              const Matrix& atomPosBohr);

/// @brief Core Hamiltonian Hc = T + V (nuclear repulsion is NOT included).
Matrix buildCoreHamiltonian(const std::vector<GTO::Orbital>& basis,
                            const std::vector<int>& atomZ,
                            const Matrix& atomPosBohr);

// ---------------------------------------------------------------------------
// Cartesian -> spherical d transformation (5d pure functions)
// ---------------------------------------------------------------------------

/// @brief Build the spherical-transform matrix Q for the basis.
///
/// Q is (nbf_cart x nbf_sph). s and p functions map 1:1 (identity). Each d
/// shell (6 cartesian components) is collapsed to 5 real spherical harmonics
/// whose coefficient vectors are orthonormalized against the actual cartesian
/// d-block of the overlap matrix (so the spherical set is exactly orthonormal,
/// independent of normalization conventions). A matrix in the spherical basis
/// is M_sph = Q^T * M_cart * Q.
///
/// @param Scart  the cartesian overlap matrix (needed to orthonormalize the
///               d-block); only the d-shell diagonal blocks are read.
/// @param basis  the flat cartesian basis (used to locate d shells)
/// @return Q, or an empty matrix if the basis has no d functions (caller keeps
///         cartesian matrices as-is).
Matrix buildSphericalTransform(const std::vector<GTO::Orbital>& basis,
                               const Matrix& Scart);

/// @brief Columns col..col+2L of Q for the f (L = 3) or g (L = 4) shell whose cartesian components start at row
/// `base` (lexicographic order, basissetparser): 2L+1 real solid harmonics (order m = 0, +1, -1, ...), orthonormal
/// in the shell block of Scart. Used by buildSphericalTransform (qm_spherical_fg.cpp). Claude Generated (Nov 2026).
void higherShellSphericalColumns(const std::vector<GTO::Orbital>& basis, const Matrix& Scart, int base, int L,
                                 Matrix& Q, int col);

/// @brief Apply the spherical transform: M_sph = Q^T * M_cart * Q.
/// Returns M_cart unchanged if Q is empty.
Matrix applySphericalTransform(const Matrix& Mcart, const Matrix& Q);

// ===========================================================================
// WP2 -- 4-centre electron-repulsion integrals (McMurchie-Davidson)
// ===========================================================================
//
// Chemists' notation throughout: (mu nu | lam sig) =
//   integral integral phi_mu(1) phi_nu(1) (1/r12) phi_lam(2) phi_sig(2).
// The tensor is stored as a FULL nbf^4 array (no symmetry compression): for the
// WP2 target (<= ~30 basis functions) a dense tensor is simplest, most
// transparent, and matches the xcDFT G array. The 8-fold permutation symmetry
// (mu nu | lam sig) = (nu mu | lam sig) = (mu nu | sig lam) = ... = (sig lam | nu mu)
// is exploited at BUILD time (each canonical quartet is computed once and written
// to all 8 index permutations) and CHECKED by the test harness, not used for
// storage compression.
//
// NOTE on the xcDFT reference: xcDFT stores ERI in PHYSICISTS' notation
// ERI(i,j,k,l) = <ij|kl> = integral phi_i(1) phi_j(2) (1/r12) phi_k(1) phi_l(2),
// so that ERI(mu,lam,nu,sig) = (mu nu | lam sig)_chem. curcuma stores chemists'
// directly; the J/K contractions below are the standard chemists' forms
// (equivalent to xcDFT's hartree_coulomb.f90 / fock_exchange_potential.f90 once
// the physicists->chemists index map is applied).
//
// Literature:
//   - L. E. McMurchie, E. R. Davidson, J. Comput. Phys. 26, 218 (1977/1978).
//   - T. Helgaker, P. Jorgensen, J. Olsen, Molecular Electronic-Structure
//     Theory (Wiley, 2000), ch. 9.9 (Hermite Gaussian expansion, auxiliary R,
//     and the two-electron McMurchie-Davidson scheme).
//   - S. Obara, A. Saika, J. Chem. Phys. 84, 3963 (1986) -- recurrence reference.

/// @brief Dense 4-centre ERI tensor in chemists' notation (mu nu | lam sig).
///
/// Flat n^4 storage, index = ((mu*n + nu)*n + lam)*n + sig. Use eri(mu,nu,lam,sig)
/// for read access; buildERI fills all 8 symmetry-equivalent entries per computed
/// canonical quartet so every permutation reads the same value.
class ERITensor {
public:
    ERITensor() : m_n(0) {}
    explicit ERITensor(int n) : m_n(n), m_data((size_t)n * n * n * n, 0.0) {}

    int n() const { return m_n; }
    bool empty() const { return m_n == 0; }

    /// Read (mu nu | lam sig). No bounds checking in release builds.
    double operator()(int mu, int nu, int lam, int sig) const {
        return m_data[((size_t)mu * m_n + nu) * m_n * m_n + (size_t)lam * m_n + sig];
    }
    /// Writable reference for a single index tuple.
    double& at(int mu, int nu, int lam, int sig) {
        return m_data[((size_t)mu * m_n + nu) * m_n * m_n + (size_t)lam * m_n + sig];
    }

    /// Write v to all 8 permutation-equivalent entries of (mu,nu,lam,sig).
    /// The 8-fold symmetry of (mu nu | lam sig): swap within the bra pair
    /// {mu,nu}, within the ket pair {lam,sig}, and swap the two pairs.
    void set8(int mu, int nu, int lam, int sig, double v);

    /// Flat storage, index ((mu*n + nu)*n + lam)*n + sig -- i.e. an (n^2 x n^2)
    /// row-major matrix, which is how J/K and the spherical transform use it.
    double* data() { return m_data.data(); }
    const double* data() const { return m_data.data(); }

private:
    int m_n;
    std::vector<double> m_data;
};

/// @brief Build the full 4-centre ERI tensor (chemists' notation) for a
/// contracted cartesian GTO basis via McMurchie-Davidson.
///
/// Reuses hermiteCoeffs (Hermite expansion, Helgaker 9.9.2-9.9.8) for both the
/// bra (ab) and ket (cd) shell pairs and boysArray (Boys function) for the
/// Coulomb auxiliary. The new piece vs WP1 is the two-centre Hermite-Hermite
/// Coulomb contraction (Helgaker 9.9.17-9.9.20): the bra R auxiliary built
/// w.r.t. the ket centre Q, contracted with the ket Hermite coefficients and the
/// (-1)^(tau+ups+om) sign. The overall primitive prefactor
/// 2*pi^(5/2) / (p q sqrt(p+q)) sits outside the R sum (p, q are the bra/ket
/// composite exponents, rho = pq/(p+q) the reduced exponent, Boys arg
/// T = rho*|P-Q|^2).
///
/// Shell-quartet blocked (Sep 2026): per-shell-pair primitive tables are built
/// once, Boys/R once per primitive quartet for all components. Quartets with a
/// Schwarz bound sqrt((ab|ab)(cd|cd)) below `screening` are skipped (left 0).
/// `threads` > 1 distributes bra shell pairs over OpenMP threads.
/// If `Q` (cartesian -> spherical transform, buildSphericalTransform) is given
/// and non-empty, each shell quartet is transformed on the fly and the result is
/// the spherical tensor (Q.cols()^4) -- the cartesian tensor is never stored.
ERITensor buildERI(const std::vector<GTO::Orbital>& basis, int threads = 1, double screening = 0.0,
                   const Matrix* Q = nullptr);

/// @brief Host-side storage of the flat tables the device ERI kernel reads (Q-G2).
///
/// Built from the same groupShells / makeShellOutput / makeScreeningPairs data as
/// buildERI, so shell- and primitive-level screening decide identically; the canonical
/// quartets that survive the shell-level Schwarz test are listed and grouped by the
/// angular-momentum class (LA, LB, LC, LD). view() hands pointers into these vectors to the
/// plugin (qm_gpu_backend.h). Claude Generated (Oct 2026).
struct EriGpuTables {
    int n_out = 0, maxL = 0;
    std::vector<int> sh_L, sh_ncomp, sh_nprim, sh_lmn_off, sh_coef_off, sh_out_first, sh_out_width, sh_T_off;
    std::vector<int> lmn;
    std::vector<double> coef, T;
    std::vector<int> pr_A, pr_B, pr_prim_off, pr_nprim;
    std::vector<int> pp_ia, pp_ib;
    std::vector<double> pp_p, pp_P, pp_schwarz;
    std::vector<long long> pp_E_off;
    std::vector<double> E;
    std::vector<int> q_bra, q_ket;
    std::vector<long long> class_off;
    std::vector<int> class_L;
    std::vector<double> pr_schwarz;         ///< Q-G3: per shell pair
    std::vector<int> pc_off, pc_pairs;      ///< Q-G3: shell pairs grouped by (LA, LB)
    double prim_thr = 0.0, pref = 0.0, screening = 0.0;
    double device_mem_limit_mb = 0.0;       ///< copied into the view (-qm.gpu_max_memory_mb)
    // Q-G7 (2e gradient, buildEriGradGpuTables only): E then holds the raised Hermite tables
    std::vector<int> sh_atom;               ///< per shell: atom index
    std::vector<double> pp_ea, pp_eb;       ///< per primitive pair: exponents of its two primitives
    QMGpuEriTables view() const;
    // Special members out of line: the implicit inline destructor trips -Winline.
    EriGpuTables();
    EriGpuTables(const EriGpuTables&);
    EriGpuTables& operator=(const EriGpuTables&);
    EriGpuTables& operator=(EriGpuTables&&) noexcept;
    ~EriGpuTables();
};

/// @brief Fill `out` for the device ERI build (same arguments as buildERI). Returns false
/// (and leaves a reason in `why`) when the basis has angular momentum above g (stage 6b, Nov 2026;
/// before: above d), which the device kernels do not handle. Claude Generated (Oct 2026, Q-G2).
/// `list_quartets` = false (Q-G3, integral-direct): the O(npair^2) list of Schwarz-screened
/// quartets is not built; the device enumerates pair-class x pair-class rectangles instead and
/// screens them with the density per build (as DirectJK). Memory then stays O(npair).
bool buildEriGpuTables(const std::vector<GTO::Orbital>& basis, double screening, const Matrix* Q,
                       EriGpuTables& out, std::string& why, bool list_quartets = true);

/// @brief Tables for the device two-electron gradient (Q-G7, Claude Generated Oct 2026): the
/// integral-direct tables of buildEriGpuTables in the CARTESIAN basis (Q = nullptr, no quartet
/// list) with the Hermite tables of every primitive pair rebuilt one angular-momentum step
/// higher on both shells (as makeShellPair(..., 1, 1) for gradientTwoElectron), plus the shell
/// atoms and primitive exponents. Same shells, shell pairs, primitive-pair order and Schwarz
/// factors as the device J/K tables. False (+ reason) for L > 4 (f/g since stage 6b, Nov 2026).
bool buildEriGradGpuTables(const std::vector<GTO::Orbital>& basis, double screening, EriGpuTables& out,
                           std::string& why);

/// @brief Density-weighted quartet threshold of the device 2e gradient (Q-G7): eri_screening / 100 for s/p/d bases
/// (unchanged), / 1e4 when the basis has f/g shells (stage 6b, Nov 2026: the Schwarz bound of the undifferentiated
/// quartet underestimates the derivative integrals more; CH4/def2-QZVP 1.0e-10 vs 4.5e-13 Eh/Bohr from the CPU).
/// Claude Generated.
inline double gpuGradScreen(double eri_screening, int maxL) { return eri_screening * (maxL > 2 ? 1.0e-4 : 1.0e-2); }

/// @brief Boys function F_n(T) = int_0^1 t^(2n) exp(-T t^2) dt for n = 0..maxN.
/// Grid (spacing 0.05) + 7-term Taylor + downward recurrence below T = 36, closed
/// form + upward recurrence above (Claude Generated, Sep 2026). Used by every ERI.
void boysFunction(int maxN, double T, std::vector<double>& F);
/// @brief Long-double reference implementation of the Boys function (slow; for the
/// table and for tests).
void boysFunctionReference(int maxN, double T, std::vector<double>& F);

/// @brief Integral-direct Coulomb/exchange build (Claude Generated, Sep 2026).
///
/// Holds the shell-pair tables and Schwarz factors of a basis (built once per
/// geometry); build() recomputes every screened canonical shell quartet and
/// digests it straight into J(P) and K(P) -- memory O(n^2) instead of the n^4
/// ERITensor. Screening is density-weighted: a quartet is skipped when
/// Q_AB Q_CD max|P| (over the shell blocks it touches) < screening, which makes an
/// incremental build on a small dP cheap. J and K have the same meaning as
/// buildCoulomb/buildExchange. `Q`: as in buildERI (spherical output when given).
class DirectJK {
public:
    DirectJK() = default;
    /// omega > 0: the operator is erf(omega r)/r instead of 1/r (long-range part of a range-separated exchange, GQC-Rxn-3c;
    /// Claude Generated Dec 2026): J and K both refer to that operator. Schwarz screening with the Coulomb factors stays
    /// valid (the attenuated integral is bounded by the Coulomb one).
    DirectJK(const std::vector<GTO::Orbital>& basis, double screening, const Matrix* Q = nullptr, double omega = 0.0);
    bool ready() const { return m_impl != nullptr; }
    int n() const;
    /// J(P) and K(P); returns the number of shell quartets actually computed.
    /// thr >= 0 replaces the screening threshold of this build (primitive threshold thr * 1e-3);
    /// prim_density: primitive quartets screened against prim_thr / pq (pq = the quartet's density
    /// factor), i.e. by their bound on the J/K contribution (Claude Generated, Oct 2026).
    long build(const Matrix& P, Matrix& J, Matrix& K, int threads = 1, double thr = -1.0,
               bool prim_density = false) const;
    /// Open shell (stage 6a, Claude Generated Nov 2026): J = J[Pa + Pb], Ka = K[Pa], Kb = K[Pb] from ONE pass over
    /// the screened quartets; the density factor of the screen is max(|Pa|, |Pb|) per shell block, a superset of the
    /// screen of build() for either density (the device QMGpuJK::buildSpin uses the same expression).
    long buildSpin(const Matrix& Pa, const Matrix& Pb, Matrix& J, Matrix& Ka, Matrix& Kb, int threads = 1,
                   double thr = -1.0, bool prim_density = false) const;

private:
    template <bool SPIN>
    long buildImpl(const Matrix& P, const Matrix* P2, Matrix& J, Matrix& K, Matrix* K2, int threads, double thr,
                   bool prim_density) const;
    struct Impl;
    std::shared_ptr<const Impl> m_impl;
    double m_screening = 0.0;
};

/// @brief One contracted (a b | c d), computed directly -- the readable
/// reference form of the kernel buildERI blocks over shells.
double contractedERI(const GTO::Orbital& a, const GTO::Orbital& b,
                     const GTO::Orbital& c, const GTO::Orbital& d);

/// @brief Coulomb matrix J_munu = sum_{lam,sig} P_lamsig (mu nu | lam sig).
/// Symmetric for a symmetric density P. (Standard closed-shell Coulomb.)
Matrix buildCoulomb(const ERITensor& eri, const Matrix& P, int threads = 1);

/// @brief Exchange matrix K_munu = sum_{lam,sig} P_lamsig (mu lam | nu sig).
/// Symmetric for a symmetric density P. The closed-shell Fock exchange
/// contribution is -0.5*K (factor applied by the SCF in WP3, NOT here);
/// E_exchange = 0.25*Tr(P*K).
Matrix buildExchange(const ERITensor& eri, const Matrix& P, int threads = 1);

/// @brief 4-index spherical transform of the ERI tensor:
/// ERI_sph[i,j,k,l] = sum_{a,b,c,d} Q[a,i] Q[b,j] Q[c,k] Q[d,l] ERI_cart[a,b,c,d].
/// Returns a tensor with n_sph^4 entries (n_sph = Q.cols()). If Q is empty the
/// cartesian tensor is returned unchanged (in an n^4 wrapper). Evaluated as four
/// one-index transforms using only the nonzeros of Q (~n^4 per pass; Sep 2026,
/// was the O(n^8) direct sum). The SCF no longer calls it -- buildERI(..., &Q)
/// transforms per shell quartet. Provided for the
/// WP3 SCF (ORCA def2-SVP runs spherical 5d); the WP2 kernel gate validates the
/// cartesian tensor directly.
ERITensor applySphericalTransformERI(const ERITensor& eriCart, const Matrix& Q);

/// @brief One-electron part of the RHF nuclear gradient (Eh/Bohr, natoms x 3):
/// sum P dT + sum P dV (basis and operator/Hellmann-Feynman parts) - sum W dS.
/// P, W: spin-summed density and energy-weighted density in THIS (cartesian) basis.
/// Claude Generated (WP8, Sep 2026).
Matrix gradientOneElectron(const std::vector<GTO::Orbital>& basis,
                           const std::vector<int>& atomZ, const Matrix& atomPosBohr,
                           const Matrix& P, const Matrix& W, int threads = 1);

/// @brief Two-electron part 1/2 sum D (mn|ls)^A of the RHF gradient (Eh/Bohr),
/// D = P_mn P_ls - 1/4 (P_ml P_ns + P_ms P_nl); shell-blocked derivative kernel.
/// Claude Generated (WP8, Sep 2026).
Matrix gradientTwoElectron(const std::vector<GTO::Orbital>& basis, const Matrix& P,
                           int natoms, int threads = 1);

}  // namespace qmint