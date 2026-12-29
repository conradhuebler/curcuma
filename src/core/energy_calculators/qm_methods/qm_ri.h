/*
 * <Native QM engine -- density fitting (RI-J / RI-JK), WP10>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Resolution of the identity (density fitting) for the Coulomb and exchange
 * matrices of the closed-shell RHF in QMEngine. The four-centre integrals are
 * replaced by the Coulomb-metric fit
 *
 *   (mn|ls) ~ sum_PQ (mn|P) [J^-1]_PQ (Q|ls),   J_PQ = (P|Q),
 *
 * over an auxiliary basis {P} (def2-universal-JFIT for RI-J, -JKFIT for RI-JK).
 *
 *   RI-J : c = J^-1 g,  g_P = sum_ls (P|ls) D_ls,  J_mn = sum_P (mn|P) c_P
 *          (Vahtras, Almloef, Feyereisen, Chem. Phys. Lett. 213, 514 (1993);
 *           Eichkorn, Treutler, Oehm, Haeser, Ahlrichs, Chem. Phys. Lett. 240, 283 (1995)).
 *   RI-JK: B^Q_mn = sum_P [L^-1]_QP (P|mn) with J = L L^T (or J^-1/2 from the
 *          eigendecomposition), J_mn = sum_Q B^Q_mn (B^Q . D),
 *          K_mn = sum_Q (B^Q D B^Q)_mn, evaluated as sum_Q (B^Q V)(B^Q V)^T with
 *          D = V S V^T (eigenvectors of D scaled by sqrt|lambda|, S = signs)
 *          (Weigend, Phys. Chem. Chem. Phys. 4, 4285 (2002)).
 *
 * The integrals (mn|P) and (P|Q) are McMurchie-Davidson integrals over shell
 * PAIRS: an auxiliary function is a pair of itself with a unit s function
 * (exponent 0) on the same centre, so one pair-pair kernel serves (ab|cd),
 * (ab|P) and (P|Q). The auxiliary sets contain f and g functions (L = 4 for
 * H-Ne), which the GTO::Orbital list of the orbital basis cannot hold, hence
 * the own shell type here. The kernel is the readable form of the scheme in
 * qm_integrals.cpp (Helgaker, Jorgensen, Olsen, ch. 9.9), not its tuned copy.
 *
 * RI is a method VARIANT (-qm.ri j|jk, default off): energies differ from the
 * exact path by the fitting error. The exact path stays the reference.
 *
 * Claude Generated (Oct 2026, WP10). AI-generated, machine-tested.
 *
 * This program is free software under GPL-3.0
 */

#pragma once

#include "src/core/global.h"  // Matrix (RowMajor), Vector

#include "GTOIntegrals.hpp"  // GTO::Orbital

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <istream>
#include <string>
#include <vector>

namespace qmri {

// ---------------------------------------------------------------------------
// Auxiliary basis file (Turbomole format, as downloaded from the Basis Set Exchange)
// ---------------------------------------------------------------------------

/// One contracted shell as read from the file (coefficients refer to normalised primitives).
struct AuxShellData {
    int L = 0;
    std::vector<double> exps, coefs;
};
/// Element symbol (lower case, e.g. "c") -> shells in file order.
using AuxBasisMap = std::map<std::string, std::vector<AuxShellData>>;

/// @brief Parse a Turbomole-format basis file ($jbas / $jkbas blocks, "*" separators,
/// "n l" shell headers followed by n "exponent coefficient" lines). Throws on malformed input.
/// `path` may be the pseudo path "[embedded]/<name>.turbomole" of a built-in set (qm_basis_embedded.h).
/// max_z: element blocks of a built-in set read up to this Z (qmbasis::parseMaxZ(atoms); 0 = all). A file is always
/// read whole. (max_z Claude Generated, Nov 2026.)
AuxBasisMap parseTurbomoleBasis(const std::string& path, int max_z = 0);

/// @brief The same parser on a stream; `path` only labels error messages (Claude Generated, Nov 2026).
AuxBasisMap parseTurbomoleStream(std::istream& in, const std::string& path);

/// @brief Resolve an auxiliary set name to a file: "auto" -> def2-universal-JFIT (mode j) or
/// def2-universal-JKFIT (mode jk); def2/J, def2/JK, def2-universal-jfit ... accepted; a path is used as
/// is. Search order as for the orbital basis: $CURCUMA_QM_BASIS, $CURCUMA_DATA, the source directory, cwd, then the
/// built-in copy (pseudo path "[embedded]/<name>.turbomole"). Throws naming the search path if nothing is found.
std::string resolveAuxBasisFile(const std::string& name, const std::string& mode);

// ---------------------------------------------------------------------------
// Shells and the pair-pair McMurchie-Davidson kernel
// ---------------------------------------------------------------------------

/// A contracted cartesian shell. coef[comp][prim] already contains the primitive normalisation.
struct Shell {
    double x = 0, y = 0, z = 0;              ///< centre (Bohr)
    int L = 0;
    int atom = -1;
    int first = 0;                            ///< first cartesian function (orbital shells: index in the flat basis)
    std::vector<double> exps;
    std::vector<std::array<int, 3>> lmn;      ///< cartesian powers per component
    std::vector<std::vector<double>> coef;    ///< [component][primitive]
    // Special members out of line: the implicit inline ones trip -Winline.
    Shell();
    Shell(const Shell&);
    Shell(Shell&&) noexcept;
    Shell& operator=(const Shell&);
    Shell& operator=(Shell&&) noexcept;
    ~Shell();
};

/// Group the flat orbital basis (one GTO::Orbital per cartesian AO) into shells.
std::vector<Shell> orbitalShells(const std::vector<GTO::Orbital>& basis);

/// Auxiliary shells for a molecule: per atom, the shells of its element in file order, cartesian
/// components in the order xx..x, (x^(L-1) y), ... (lexicographic, x first; PySCF order), every
/// component sharing the radial factor sum_i c_i N(alpha_i, L) exp(-alpha_i r^2).
/// Throws if an element is missing.
std::vector<Shell> auxiliaryShells(const AuxBasisMap& aux, const std::vector<int>& atomZ, const Matrix& atomPosBohr);

/// @brief Cartesian -> real spherical (pure) transform for one shell of angular momentum L:
/// (L+1)(L+2)/2 x (2L+1). The columns are an orthonormal basis (in coefficient space) of the
/// homogeneous harmonic polynomials of degree L (the null space of the Laplacian), for cartesian
/// components that share one radial factor (as auxiliaryShells builds them). Same span as the
/// real solid harmonics; RI energies only depend on the span. Identity for L <= 1.
Eigen::MatrixXd harmonicTransform(int L);

/// @brief Two-index Coulomb metric J_PQ = (P|Q) over the auxiliary shells (cartesian, or spherical
/// with harmonicTransform per shell). No normalisation applied. Validation and setup use it.
Matrix coulombMetric(const std::vector<Shell>& aux, bool spherical, int threads = 1, double omega = 0.0);

// ---------------------------------------------------------------------------
// Packed storage of symmetric orbital-pair quantities (Claude Generated, Oct 2026)
// ---------------------------------------------------------------------------
// (P|mn) = (P|nm), B^Q_mn = B^Q_nm and the gradient densities G^P_mn are symmetric in the orbital pair,
// so each row of the 3-index tensor stores only the lower triangle m >= k, row by row:
//   column index p(m, k) = m (m + 1) / 2 + k,   n (n + 1) / 2 columns instead of n^2.
// A contraction sum_mk T_mk P_mk becomes sum_p T_p w_p with w = P_mm on the diagonal and P_mk + P_km off it.

/// Packed column of the orbital pair (m, k) (either order).
inline Eigen::Index pairIndex(int m, int k)
{
    return m >= k ? (Eigen::Index)m * (m + 1) / 2 + k : (Eigen::Index)k * (k + 1) / 2 + m;
}
/// Full symmetric n x n block (row-major = column-major) from a packed lower triangle.
void unpackSymmetric(const double* packed, int n, double* full);
/// Weights w (n(n+1)/2) so that sum_mk T_mk P_mk = sum_p T_p w_p for a symmetric T: w = P_mm, P_mk + P_km.
void packContractionWeights(const Matrix& P, std::vector<double>& w);

// ---------------------------------------------------------------------------
// RI-J / RI-JK builder
// ---------------------------------------------------------------------------

struct RIOptions {
    std::string mode = "jk";             ///< j | jk
    /// > 0: fit the long-range operator erf(omega r)/r instead of 1/r, in the 3-index integrals AND the metric (PySCF's
    /// range-separated DF; Claude Generated, Dec 2026, GQC-Rxn-3c). Needs kernel3c reference; J of such a fit is not used.
    double omega = 0.0;
    std::string metric = "cholesky";     ///< cholesky | eigen
    double metric_cutoff = 1.0e-10;      ///< eigen: drop eigenvalues of the Coulomb-normalised metric below this
    double screening = 1.0e-12;          ///< skip (mn|P) shell blocks with sqrt((mn|mn)) sqrt((P|P)) below it
    double max_memory_mb = 16000.0;      ///< host limit for the 3-index tensor
    bool spherical_aux = true;           ///< false: cartesian aux functions (follows -qm.cartesian_d)
    int threads = 1;
    /// Optional device solve T := L^-1 T for mode jk + Cholesky (QMEngine sets it for -qm.gpu_ri_fit).
    /// Returns 1 = done, 0 = failed with T untouched (host solve follows), -1 = failed with T partly
    /// overwritten (setup then fails with `why` starting "device metric solve"). Claude Generated (Oct 2026).
    std::function<int(const Eigen::MatrixXd& L, Matrix& T, std::string& why)> device_lower_solve;
    /// The device solve may take the column-compact tensor (-qm.gpu_ri_kernel compact, Claude Generated, Nov 2026): it
    /// solves whatever columns T holds. false = a device solve keeps the packed tensor (the Oct 2026 rule).
    bool device_solve_compact = false;
    // Resource-saving storage (Claude Generated, Oct 2026; docs WP10 "RI-JK ressourcensparend").
    /// stored: tensor kept (error above max_memory_mb) | batched: no tensor, 3-index integrals recomputed per build
    /// | auto: stored if it fits max_memory_mb, else batched. Default stored (RI-MP2 / gradient setups need the tensor).
    std::string storage = "stored";
    /// mode jk: keep B in FP32 (half the memory; setup in column chunks, no FP64 peak). The FP64 builds of the final
    /// SCF iterations use FP64 arithmetic on it plus exact batched corrections (buildExact()).
    bool fp32 = false;
    double batch_mb = 0.0;  ///< batched: buffer for one batch of recomputed rows (0 = min(256, max_memory_mb / 8))
    /// Local fit (mode jk, an APPROXIMATION): > 0 = the exchange densities of each (pivoted-Cholesky, localised) occupied
    /// orbital k are fitted only with the auxiliary functions on atoms within fit_radius (Bohr) of its core atoms; J keeps
    /// the global fit. Implies batched storage. 0 = exact global fit.
    double fit_radius = 0.0;
    /// Loop order of the stored FP64 J/K build (Claude Generated, Nov 2026; docs/QM_RI_KERNEL_2026-11.md): classic = one
    /// dsymm per fit row on the row copied into a full n x n buffer, J accumulated per row | blocked (default since
    /// Nov 8 2026) = the packed row staged in row blocks of kBlockRows rows (L2-sized buffer), two dgemm per block.
    /// Same mathematics, other summation order (agreement ~1e-12 Eh). Other storages ignore it.
    std::string kernel = "blocked";
    /// Thread schedule of the blocked kernel (Claude Generated, Nov 8 2026; docs/QM_RI_SPEED_2026-11.md): dynamic =
    /// batches taken by any free thread, rank updates accumulated into 64 fixed slots in a fixed order (J and K bitwise
    /// independent of the thread count) | static = equal batch ranges per thread, one K per thread (the code of
    /// Nov 6 2026; bitwise only at a fixed thread count). J = B^T g after the K loop in both.
    std::string schedule = "dynamic";
    /// Columns of the setup solve B = L^-1 T (Claude Generated, Nov 2026; docs/QM_RI_SETUP_2026-11.md). A packed column
    /// whose orbital shell pair fails the Schwarz screen for every auxiliary shell is exactly zero before and after the
    /// solve. compact (default since Nov 19 2026, operator decision) = only the non-zero columns, gathered into chunks of
    /// 256 (least work; last bits of B can differ from skip/all) | skip = the 256-column chunks of the old code on the same
    /// grid, all-zero chunks left out (the solved chunks are the same calls on the same data: B keeps the bits of all) |
    /// all = every chunk (the code up to Nov 2026).
    std::string fit_solve = "compact";
    /// Kernel of the 3-index integrals (P|mn) in RIJK::fillRows (Claude Generated, Nov 22 2026; docs/QM_RI_SETUP_2026-11.md
    /// section 7): tables = Hermite tables per orbital shell pair and per auxiliary shell, directly in the output
    /// (spherical) functions (default) | reference = pairBlock + transformAxis3 per block (the code up to Nov 2026). The
    /// same formula in another summation order: the integrals agree to rounding, not bit for bit.
    std::string kernel3c = "tables";
    /// Column-compact storage of the fitted RI-JK tensor (Claude Generated, Nov 19 2026; docs/QM_RI_COLCOMPACT_2026-11.md),
    /// exact: only the packed columns that are not identically zero (orbital shell pairs that pass the Schwarz screen for
    /// at least one auxiliary shell) are stored and streamed by the CPU J/K build. auto (default) = when at most 85 %
    /// of the columns are non-zero and fit_solve is compact | true = whenever it applies | false = the packed tensor.
    /// Applies to mode jk, Cholesky metric, stored FP64, kernel blocked, host fit solve; otherwise the packed tensor is
    /// used and colCompactNote() says why. Consumers of tensor() get the packed layout (expanded on demand).
    std::string colcompact = "auto";
    /// Tile width of the rank update K += X X^T of the blocked kernel (Claude Generated, Nov 20 2026;
    /// docs/QM_RI_RANKUPDATE_2026-11.md): > 0 = the lower triangle is updated in column panels of this many columns (one
    /// SYRK on the diagonal block, one GEMM on the block below it), 0 = one SYRK on the whole n x n triangle (the code
    /// up to Nov 19 2026, bitwise). Same products, same order per element group; K agrees to rounding. < 0 is an error.
    int rank_tile = 160;
    /// Row blocks of the column-compact kernel (Claude Generated, Nov 20 2026): band (default) = blocks of 12-96 rows
    /// chosen so that rows with a similar band start share a block (fewer zeros inside the staged band) | fixed = whole
    /// shells, at least 48 rows per block (the code of Nov 19 2026, bitwise). Exact either way.
    std::string row_blocks = "band";
    /// fp32 was chosen by -qm.ri_mixed_precision auto because the packed FP64 tensor does not fit the host limit: the
    /// setup takes the column-compact FP64 tensor instead when that fits (Nov 19 2026).
    bool fp32_auto = false;
    /// Sparse fitted tensor (Claude Generated, Nov 2026; docs/QM_RI_SPARSE_2026-11.md), an APPROXIMATION: > 0 = B is
    /// set up in column chunks and kept only in the tiles (auxiliary atom A, orbital tile I, orbital tile J <= I) whose
    /// largest |B^Q_mn| (Q on A, m in I, n in J) exceeds this value; J and K are built from the kept tiles. 0 = the
    /// dense tensor (default, bitwise the code without the option). Needs mode jk, the Cholesky metric, stored FP64.
    double sparse_threshold = 0.0;
    /// occ-RI-K (Claude Generated, Nov 2026; docs/QM_RI_OCCK_2026-11.md), an APPROXIMATION: > 0 = K is built from the
    /// pivoted-Cholesky factor of P (local occupied orbitals), dropping factor blocks (orbital tile, orbital) and X blocks
    /// (aux atom, orbital tile, orbital) with max |.| <= this value. Holds B as tiles (section 4c; every tile kept when
    /// sparse_threshold is 0). J stays exact for the held tensor. 0 = off (default, bitwise the code without the option).
    double occ_threshold = 0.0;
    /// Q-index compression (Claude Generated, Nov 2026; docs/QM_RI_QCOMP_2026-11.md), an APPROXIMATION and INACTIVE
    /// (measured not beneficial): > 0 = the stored fitted tensor is projected onto the eigenvectors of its Gram matrix
    /// B W B^T with eigenvalue > this value (k < naux rows). 0 = off (default, bitwise the code without the option).
    double qcomp_threshold = 0.0;
    /// Local RI-K with a selection fixed after the first builds (Claude Generated, Nov 21 2026;
    /// docs/QM_RI_LOCALK_2026-11.md; qm_ri.cpp section 4g), an APPROXIMATION and opt-in (-qm.ri_k_local): K is built
    /// from the blocks X(aux group, AO row block, local orbital) of X = B L whose largest |X| exceeded k_tau in ONE dense
    /// build (the selection build); the set is then kept for every later build of this setup. J stays the dense fit.
    /// Aux group = AO row block = an atom group (a heavy atom with its hydrogens). Needs the column-compact tensor (forced
    /// where it applies, in a kernel order that keeps the groups together). false = off (default, bitwise the code without it).
    bool k_local = false;
    double k_tau = 1.0e-6;   ///< block threshold on max |X| (0 keeps every block that is not exactly zero)
    /// Lever 1 (Claude Generated, Nov 21 2026; docs/QM_RI_LOCALK_2026-11.md section 10): how tight the selection is.
    /// k_loc: local orbitals of the selection build: boys (Foster-Boys, needs the dipole matrices; the default since
    /// Nov 22 2026) | pm (Pipek-Mezey with coefficient populations, the P3 behaviour) | pm_mulliken (Pipek-Mezey with
    /// Mulliken populations, needs S) | cholesky (the pivoted Cholesky factor of the density without any rotation).
    /// k_blocks: AO row blocks of the selection and of the kernel: group (an atom group, the P3 behaviour) | atom
    /// (single atoms; the kernel order then keeps the functions of an atom together inside its group).
    std::string k_loc = "boys";
    std::string k_blocks = "group";
};

/// @brief Setup (3-index tensor, metric factor) once per geometry, then J/K builds per SCF iteration.
class RIJK {
public:
    RIJK() = default;
    ~RIJK();  // out of line (Nov 2026): the implicit inline one trips -Winline since the occ-RI-K members
    /// @param basis  flat cartesian orbital basis (Bohr)
    /// @param Q      cartesian -> active (spherical) transform of the orbital basis, nullptr/empty = cartesian
    /// @param aux    auxiliary shells (auxiliaryShells)
    /// Returns false with a reason in `why` (memory limit, metric failure).
    bool setup(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const std::vector<Shell>& aux,
               const RIOptions& opt, std::string& why);

    /// J(P) (and K(P) if K != nullptr and mode jk) in the active basis, same meaning as qmint::buildCoulomb /
    /// qmint::buildExchange: J_mn = sum P_ls (mn|ls), K_mn = sum P_ls (ml|ns), with the fitted integrals.
    /// Vocc (optional, mode jk): n x r factor with P = Vocc Vocc^T exactly as the caller built P (sqrt(2) C_occ);
    /// it replaces the eigen-factorisation of P. With K, J and K come from one pass over the tensor.
    void build(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc = nullptr) const;

    /// Coulomb fit only (any mode): J(P).
    Matrix coulomb(const Matrix& P) const;

    /// Factorisation of a symmetric matrix P = V diag(sign) V^T used by the exchange build
    /// (eigenvectors scaled by sqrt|lambda|, eigenvalues below 1e-13 max|lambda| dropped).
    /// npos = number of leading columns with positive sign.
    static void factorDensity(const Matrix& P, Eigen::MatrixXd& V, int& npos);

    int n() const { return m_n; }
    int naux() const { return m_naux; }          ///< auxiliary functions (after spherical transform)
    int nfit() const { return m_nfit; }          ///< rows of B (naux, or fewer after the eigen cutoff)
    const std::string& mode() const { return m_opt.mode; }
    const std::string& metricUsed() const { return m_metric_used; }
    /// rows: fitted 3-index tensor, row Q holds the PACKED lower triangle of the symmetric n x n block
    /// (npair() columns, pairIndex(m, k)) -- B (mode jk) or (Q|mn) (mode j). Packed since Oct 2026 (before: n^2
    /// columns); unpackRow() gives the full block. With column-compact storage (colCompact(), Nov 19 2026) the first
    /// call EXPANDS the tensor to the packed layout and drops the compact copy (both exist during the copy; the J/K
    /// builds use the packed kernel from then on; throws above max_memory_mb): use tensorRows()/unpackRow() to read rows
    /// without that. Not to be called from inside a parallel region.
    const Matrix& tensor() const;
    /// Rows of the fitted tensor (mode jk: nfit, mode j: naux) in either layout, without expanding it.
    int tensorRows() const { return (int)(m_cc ? m_Tc.rows() : m_T.rows()); }
    Eigen::Index npair() const { return (Eigen::Index)m_n * (m_n + 1) / 2; }
    /// Full symmetric n x n block of tensor row Q into `full` (n^2 doubles); either layout.
    void unpackRow(int Q, double* full) const;
    /// Column-compact storage in use (-qm.ri_colcompact): fraction of the packed columns stored, and why not ("" if in use).
    struct ColCompact;  ///< run tables (qm_ri.cpp section 4f): which packed columns are stored, how a row block is staged
    bool colCompact() const { return (bool)m_cc; }
    double colCompactFraction() const;
    const std::string& colCompactNote() const { return m_cc_note; }
    /// Column-compact tensor for the device upload (-qm.gpu_ri_kernel compact; Claude Generated, Nov 2026): the stored
    /// columns (nfit x nnz row-major; nullptr without colCompact()), never expanded by this call.
    const Matrix* compactTensor() const { return m_cc ? &m_Tc : nullptr; }
    /// Per stored column the orbital pair in KERNEL order (col_mu >= col_kappa) and perm[m] = kernel position of caller
    /// function m. false without colCompact().
    bool compactLayout(std::vector<int>& col_mu, std::vector<int>& col_kappa, std::vector<int>& perm) const;
    /// Contraction weights of P on the stored columns (P_mm, P_mk + P_km: packContractionWeights restricted to them).
    void compactWeights(const Matrix& P, std::vector<double>& w) const;
    /// J (n x n, caller order) from its values on the stored columns; every other element 0 (those columns are zero).
    void compactUnpackSymmetric(const double* Jc, Matrix& J) const;
    /// mode j: J^-1 g applied on the host (exposed for the device path)
    Eigen::VectorXd fitCoefficients(const Eigen::VectorXd& g) const;
    /// RI-MP2 (Claude Generated, Oct 2026): X has one row per row of tensor() and was obtained from
    /// tensor() by a linear map on the orbital pair index (e.g. (Q|mn) -> (Q|ia)). Applies the metric
    /// factor so that X^T X is the fitted integral: mode j (raw tensor) cholesky X := L^-1 X, eigen
    /// X := w^-1/2 U^T X (nfit rows); mode jk: unchanged (the tensor is already B = L^-1 T).
    void fitRows(Matrix& X) const;
    double tensorMB() const
    {
        return (double)m_T.rows() * m_T.cols() * 8.0 / 1.0e6 + (double)m_Tc.rows() * m_Tc.cols() * 8.0 / 1.0e6 +
               (double)m_T32.size() * 4.0 / 1.0e6 + sparseMB();
    }
    /// -qm.ri_sparse_threshold > 0 (Claude Generated, Nov 2026): the fitted tensor is held as kept tiles only (tensor()
    /// empty, storedFP64() false); sparseFraction() = stored doubles / (nfit n(n+1)/2) of the dense packed tensor.
    bool sparse() const { return (bool)m_sp; }
    /// -qm.ri_qcomp_threshold > 0 (Nov 2026): tensor() holds k < naux projected rows, not the fitted tensor of the aux set
    /// (RI-MP2/LMP2 must not reuse it, the RI gradient is refused).
    bool qcompressed() const { return m_qcomp_k > 0; }
    double sparseFraction() const;
    double sparseMB() const;
    std::string stats() const { return m_stats; }

    // --- Resource-saving storage (Claude Generated, Oct 2026; docs WP10 "RI-JK ressourcensparend") ---
    /// Storage in use: "stored", "stored column-compact", "stored sparse", "stored FP32" or "batched".
    std::string storageUsed() const;
    /// No stored tensor: every build recomputes the 3-index integrals (J in two passes, K from Y = T V, X = L^-1 Y).
    bool batched() const { return m_batched; }
    /// The fitted tensor is held in FP32 (tensor32(), mode jk, ri_mixed_precision).
    bool fp32() const { return !m_T32.empty(); }
    /// The fitted FP64 tensor is held, packed or column-compact (RI-MP2 reuse, RI gradient, FP64 device upload need it).
    bool storedFP64() const { return !m_batched && m_T32.empty() && (m_T.size() > 0 || m_cc); }
    /// FP32 copy of the fitted tensor (same packed row layout as tensor()), empty unless fp32().
    const std::vector<float>& tensor32() const { return m_T32; }
    /// FP32 tensor: true = FP32 GEMM/SYRK (first phase), false = rows widened to FP64, FP64 arithmetic (second phase).
    void setFP32Arithmetic(bool on) const { m_fp32_arith = on; }
    /// Exact FP64 build without the stored tensor (recomputed integrals, as ri_storage batched); needs fp32() or batched().
    void buildExact(const Matrix& P, Matrix& J, Matrix& K, const Eigen::MatrixXd* Vocc = nullptr) const { buildBatched(P, J, &K, Vocc); }
    bool fp32Arithmetic() const { return m_fp32_arith; }
    /// Batched builds since the last call: count, passes and the split of the time (diagnostic, "" if none).
    std::string takeBuildStats() const;
    /// Lower Cholesky factor of the Coulomb-normalised metric (empty for the eigen metric).
    const Eigen::MatrixXd& metricCholesky() const { return m_gL; }
    /// Batched exchange on the device (QMEngine sets it with -gpu): adds sign sum_P (L^-1 Y)^P (L^-1 Y)^P^T into K
    /// (full n x n). Y: row-major naux x (n rb), row P = column-major n x rb block. false = device error (the CPU
    /// then does that batch and the hook is dropped).
    using DeviceExchange = std::function<bool(const Matrix& Y, int rb, double sign, Eigen::MatrixXd& K)>;
    void setDeviceExchange(DeviceExchange f) const { m_dev_exchange = std::move(f); }
    bool hasDeviceExchange() const { return (bool)m_dev_exchange; }
    /// Time spent in factorDensity() since the last takeFactorMs() (diagnostic).
    double takeFactorMs() const
    {
        const double t = m_factor_ms;
        m_factor_ms = 0.0;
        return t;
    }
    /// Raw (unnormalised) metric and 3-index tensor (full n^2 columns) kept for CURCUMA_QM_RI_DUMP (empty otherwise).
    const Matrix& rawMetric() const { return m_raw_metric; }
    const Matrix& rawThreeIndex() const { return m_raw_T3; }

    /// @brief Gradient of the RI energy (Claude Generated, Oct 2026; derivation in qm_ri.cpp, section 6), used by
    /// QMEngine::riGradientTwoElectron: dE/dx = sum G^P_mn (mn|P)^x - sum M2_PQ (P|Q)^x (Eh/Bohr). mode j: only
    /// the fitted Coulomb energy (the exact exchange gradient is qmint::gradientTwoElectronExchange).
    /// Densities of the RI gradient in the raw (unnormalised, spherical or cartesian) auxiliary basis:
    /// G (naux x npair(), packed like tensor(), active orbital basis; empty in mode j where G^P_mn = c_P P_mn) and the 2-index
    /// density M2 (naux x naux), so that dE/dx = sum G^P_mn (mn|P)^x - sum M2_PQ (P|Q)^x.
    /// Exposed for the device contraction (-qm.gpu_ri_grad). Claude Generated (Oct 2026).
    /// kx scales the exchange part (WP8 Kohn-Sham: a_x of the hybrid, 0 = Coulomb only, G empty; 1 = RHF).
    bool gradientDensities(const Matrix& P, double kx, Eigen::VectorXd& c, Matrix& G, Eigen::MatrixXd& M2, std::string& why) const;
    /// 2-index part sum_PQ M2_PQ (P|Q)^x (Eh/Bohr, natoms x 3) on the host (cheap, N^2 shell pairs).
    Matrix metricGradient(const Eigen::MatrixXd& M2, int natoms) const;
    /// 3-index part sum G^P_mn (mn|P)^x on the host. G empty: G^P_mn = c_P P_mn (mode j).
    Matrix threeIndexGradient(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const Eigen::VectorXd& c, const Matrix& P,
                              const Matrix& G, int natoms) const;
    /// The same 3-index part with the integrals on the device (-qm.gpu_ri_grad, cuda/qm_gpu_ri_grad.cu); false with
    /// a reason when the plugin, a limit or a device call fails (the caller then runs threeIndexGradient).
    bool threeIndexGradientDevice(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const Eigen::VectorXd& c, const Matrix& P,
                                  const Matrix& G, int natoms, const std::string& backend, int device, Matrix& grad,
                                  std::string& info, std::string& why) const;
    const std::vector<Shell>& auxShells() const { return m_aux; }
    /// WP12 stage 2 (Claude Generated, Oct 2026, double-hybrid RI-PT2 gradient): X (nfit rows) := F^T X (naux rows),
    /// the transpose of the metric factor of fitRows (B = F T_n), and the Coulomb normalisation D_PP = 1/sqrt((P|P)), so
    /// that J_raw^-1 (P|..) = D F^T B: the raw-basis fitting coefficients of a fitted quantity.
    void fitTransposeRows(Matrix& X) const { applyFitTranspose(X); }
    const Eigen::VectorXd& auxNormalisation() const { return m_dn; }

    // --- Local RI-K with a fixed selection (Claude Generated, Nov 21 2026; qm_ri.cpp section 4g) ---
    struct LocalK;  ///< blocks, groups, reference orbitals, selection and counters
    /// The option is on and the setup holds what it needs (column-compact tensor); else localKNote() says why not.
    bool localK() const { return (bool)m_lk; }
    const std::string& localKNote() const { return m_lk_note; }
    /// Overlap matrix of the active orbital basis (tracking of the reference orbitals needs it); call once after setup.
    void setLocalKOverlap(const Matrix& S) const;
    /// Dipole matrices <mu|x,y,z|nu> of the active orbital basis (Bohr): needed by -qm.ri_k_loc boys only.
    void setLocalKDipole(const Eigen::MatrixXd D[3]) const;
    bool localKNeedsDipole() const { return m_lk && m_opt.k_loc == "boys"; }
    /// allow = true: the next builds that come with an orbital factor (Vocc, P = Vocc Vocc^T) take the local path: the
    /// first of them is the dense selection build, the later ones are local. false: dense builds (the selection, once
    /// made, is kept). Set by the SCF loop per iteration (builds before -qm.ri_k_select_iter are dense).
    void setLocalKAllow(bool allow) const;
    bool localKSelected() const;
    /// The local kernel is what the builds use: a selection exists and the "not worth it" rule did not send the builds
    /// back to the dense kernel (then the energy is the dense RI-JK energy).
    bool localKActive() const;
    /// The last build() call ran the local kernel (truncated exchange); false after a dense or a selection build.
    bool localKLastLocal() const;
    /// Local builds since the last takeLocalKStats() (diagnostic: CURCUMA_QM_SCF_TRACE).
    long localKBuilds() const;
    /// Counters since the last call ("" if the option is off): builds, selection statistics, phase times.
    std::string takeLocalKStats() const;

private:
    RIOptions m_opt;
    int m_n = 0, m_naux = 0, m_nfit = 0;
    std::string m_metric_used, m_stats;
    mutable Matrix m_T;               ///< nfit x n(n+1)/2 (packed lower triangle per row); mutable: tensor() expands m_Tc
    // Column-compact storage (Claude Generated, Nov 19 2026, -qm.ri_colcompact; qm_ri.cpp section 4f)
    mutable std::shared_ptr<ColCompact> m_cc;  ///< set = m_Tc holds the tensor and m_T is empty
    mutable Matrix m_Tc;              ///< nfit x nnz: the non-zero packed columns in packed order
    std::string m_cc_note;            ///< why the packed tensor is used although colcompact was not "false"
    void expandColCompact() const;    ///< m_Tc -> m_T (packed), m_cc dropped
    Eigen::MatrixXd m_L;              ///< mode j, cholesky: lower Cholesky factor of the normalised metric
    Eigen::MatrixXd m_U;              ///< mode j, eigen: kept eigenvectors
    Eigen::VectorXd m_w;              ///< mode j, eigen: kept eigenvalues
    Matrix m_raw_metric, m_raw_T3;
    mutable double m_factor_ms = 0.0;
    // Gradient (Claude Generated, Oct 2026): kept from setup in both modes.
    std::vector<Shell> m_aux;         ///< auxiliary shells (raw radial coefficients)
    Eigen::VectorXd m_dn;             ///< Coulomb normalisation 1/sqrt((P|P)) per auxiliary function
    Eigen::MatrixXd m_gL;             ///< cholesky: lower factor of the normalised metric (both modes)
    Eigen::MatrixXd m_gU;             ///< eigen: kept eigenvectors (both modes)
    Eigen::VectorXd m_gw;             ///< eigen: kept eigenvalues (both modes)
    std::vector<double> m_osch;       ///< Schwarz factors of the canonical orbital shell pairs (A <= B, row-wise)
    std::vector<double> m_asch;       ///< Schwarz factors of the auxiliary shells
    /// X (nfit rows) := F^T X (naux rows), F the metric factor with B = F T_n (F = L^-1 or w^-1/2 U^T).
    void applyFitTranspose(Matrix& X) const;

    // Resource-saving storage (Claude Generated, Oct 2026)
    struct Direct;                                  ///< shells, pairs and out-maps kept for recomputing rows
    std::shared_ptr<Direct> m_dd;
    bool m_batched = false;
    std::vector<float> m_T32;                       ///< fp32: nfit x npair() row-major
    std::vector<std::pair<int, int>> m_aux_batches; ///< batched: aux shell ranges [c0, c1) of one row batch
    long m_batch_rows = 0;                          ///< rows of the largest batch (buffer size)
    double m_fixed_mb = 0.0;                        ///< batched: memory besides Y (metric factor, buffers, per-thread K)
    mutable DeviceExchange m_dev_exchange;
    mutable long m_bt_builds = 0, m_bt_passes = 0, m_bt_ybatches = 0;
    mutable double m_bt_int_ms = 0, m_bt_y_ms = 0, m_bt_solve_ms = 0, m_bt_syrk_ms = 0, m_bt_j_ms = 0, m_bt_dev_ms = 0;
    mutable long m_fp_builds = 0;
    mutable bool m_fp32_arith = true;
    mutable double m_fp_ms = 0;
    mutable bool m_kernel_checked = false;          ///< CURCUMA_QM_RI_KERNEL_CHECK done for this setup
    mutable bool m_kernel_hashed = false;           ///< CURCUMA_QM_RI_KERNEL_HASH printed for this setup (Nov 8 2026)
    /// Raw (unnormalised) rows (P|mn) for aux shells [c0, c1) and the orbital shell pairs `pairs` (indices into the
    /// Direct pair list) into out (row P - first row of c0, column pairIndex - col0, leading dimension ld); out zeroed by
    /// the caller. Same kernel, transforms and screen as the stored setup, so the values are bitwise the same.
    /// scale (optional, one factor per auxiliary function of the whole set): each value is multiplied by the factor of
    /// its row as it is written (the stored setup passes the Coulomb normalisation, Nov 2026); nullptr = raw values.
    /// colmap (optional, npair() entries, Nov 19 2026): the column of out is colmap[pairIndex] instead of pairIndex - col0
    /// (column-compact setup; only columns of kept pairs are looked up).
    void fillRows(const std::vector<int>* pairs, int c0, int c1, double* out, Eigen::Index ld, Eigen::Index col0, long& blocks,
                  long& skipped, const double* scale = nullptr, const Eigen::Index* colmap = nullptr) const;
    /// c = J_n^-1 g with the kept metric factor (Cholesky or eigen).
    Eigen::VectorXd metricSolve(const Eigen::VectorXd& g) const;
    void buildBatched(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc) const;
    void buildFP32(const Matrix& P, Matrix& J, Matrix* K, const Eigen::MatrixXd* Vocc) const;
    /// Stored FP64 tensor, kernel blocked (Claude Generated, Nov 2026): J and K from the density factor V (first npos
    /// columns sign +, the rest sign -); the classic loop is the inline code of build().
    /// With column-compact storage the same loop on the stored columns only (stageBatchCompact).
    /// rec (Nov 21 2026, local RI-K selection build, column-compact dynamic schedule only): the block maxima of X are
    /// recorded into it; nullptr (default) = the build as before.
    void buildStoredBlocked(const Eigen::MatrixXd& V, int npos, Matrix& J, Matrix& K, LocalK* rec = nullptr) const;
    // Local RI-K (Claude Generated, Nov 21 2026; qm_ri.cpp section 4g)
    mutable std::shared_ptr<LocalK> m_lk;
    std::string m_lk_note;
    /// Tables that depend only on the setup (row blocks, aux groups); called at the end of setup().
    void setupLocalK(const std::vector<int>& ao_atom, const std::vector<int>& auxfn_atom, const std::vector<int>& group_of, int ngroups,
                     bool atom_blocks);
    /// The local path of build(): selection build (dense, in local orbitals) or a local build. false = not applicable
    /// for this call (nothing written; the caller runs the dense kernel), with the reason counted.
    bool buildLocalK(const Matrix& P, const Eigen::MatrixXd& Vocc, Matrix& J, Matrix& K) const;
    void localKSelect() const;
    void localKKernel(const Matrix& P, const Eigen::MatrixXd& Lk, Matrix& J, Matrix& K) const;
    /// Dense J and K of a setup with -qm.ri_k_local through the staged X step of the local kernel (Nov 23 2026); exact.
    void localKDense(const Matrix& P, const Eigen::MatrixXd& V, int npos, Matrix& J, Matrix& K, LocalK* rec) const;
    bool localKDenseUsed() const;
    // Local fit (Claude Generated, Oct 2026)
    Eigen::MatrixXd m_Jn;                            ///< local fit: Coulomb-normalised metric (domain blocks)
    std::vector<int> m_ao_atom;                      ///< atom of each active orbital function
    std::vector<int> m_auxfn_atom;                   ///< atom of each active auxiliary function
    Eigen::MatrixXd m_atom_xyz;                      ///< natoms x 3 (Bohr), from the shell centres
    mutable std::map<std::vector<int>, std::shared_ptr<Eigen::MatrixXd>> m_dom_cache;  ///< atom set -> L of J_F
    mutable std::vector<int> m_loc_piv;              ///< pivot order of the last local build
    mutable std::vector<std::vector<int>> m_loc_dom; ///< domains (atom sets) of the last local build
    mutable bool m_loc_frozen = false;               ///< pivots and domains fixed (smooth Fock matrix from then on)
    mutable int m_loc_unchanged = 0;                 ///< consecutive builds with the same pivots and domains
    mutable long m_loc_builds = 0, m_loc_global = 0, m_loc_orbitals = 0, m_loc_aux_sum = 0, m_loc_new_domains = 0;
    mutable double m_loc_factor_ms = 0, m_loc_y_ms = 0, m_loc_solve_ms = 0;
    /// Batched build with the local exchange fit (fit_radius > 0); false = not applicable for this density (indefinite
    /// P), the caller then runs the global batched build.
    bool buildBatchedLocal(const Matrix& P, Matrix& J, Matrix& K, const Eigen::MatrixXd* Vocc) const;
    // Sparse fitted tensor (Claude Generated, Nov 2026, -qm.ri_sparse_threshold; qm_ri.cpp section 4c)
    struct SparseTensor;
    std::shared_ptr<SparseTensor> m_sp;
    /// Sparse setup: B in column chunks of whole orbital tiles (raw rows, normalisation, B = L^-1 T per chunk), only
    /// the kept tiles stored. Called by setup() after the metric factor; false with `why` (memory limit, layout).
    bool setupSparse(const Eigen::VectorXd& dn, double& t_3c, long& blocks, long& skipped, std::string& why);
    /// J and K from the kept tiles (density factor V, first npos columns sign +).
    void buildSparse(const Eigen::MatrixXd& V, int npos, Matrix& J, Matrix& K) const;
    /// J_p = sum_Q g_Q B^Q_p over the kept tiles, unpacked into the full n x n J.
    void sparseCoulombFromG(const std::vector<double>& g, Matrix& J) const;
    // Q-index compression (Claude Generated, Nov 2026, -qm.ri_qcomp_threshold; qm_ri.cpp section 4e)
    /// m_T := U_k^T m_T (eigenvectors of the Gram matrix with eigenvalue > threshold), m_nfit := k; info for the stats.
    void qcompProject(int threads, std::string& info);
    int m_qcomp_k = 0;  ///< 0 = no compression, else the number of kept rows
    // occ-RI-K (Claude Generated, Nov 2026, -qm.ri_occ_threshold; qm_ri.cpp section 4d)
    /// J and K from the tiles with K from the localised factor of P; false (nothing written) for a density that has no
    /// Cholesky factor (npos != r: negative eigenvalues), the caller then runs buildSparse.
    bool buildOccK(const Matrix& P, int npos, int r, Matrix& J, Matrix& K) const;
    mutable long m_oc_calls = 0, m_oc_builds = 0, m_oc_indefinite = 0;
    mutable double m_oc_fx = 0, m_oc_fk = 0, m_oc_ofrac = 0, m_oc_loc_ms = 0, m_oc_x_ms = 0, m_oc_k_ms = 0;
    mutable bool m_oc_sel_frozen = false;            ///< localisation U, factor and X selections fixed (smooth Fock matrix)
    mutable Eigen::MatrixXd m_oc_U;                  ///< reference local orbitals W (n x r) of L = P W (W^T P W)^-1/2
    mutable Eigen::MatrixXd m_oc_Pprev;              ///< density of the last build (freeze test)
    mutable std::vector<std::vector<char>> m_oc_omark;            ///< [orbital tile][orbital] factor block kept
    mutable std::vector<std::vector<std::vector<int>>> m_oc_sel;  ///< [work item][orbital] kept orbital tiles of X
    mutable long m_oc_sweeps = 0, m_oc_frozen_builds = 0;
    std::vector<std::vector<int>> m_oc_atom_aos;     ///< active orbital functions per atom (localisation)
};

// ---------------------------------------------------------------------------
// Integral-direct 3-index integrals (Claude Generated, Oct 2026, WP15 local fitting)
// ---------------------------------------------------------------------------

/// @brief Raw 3-index integrals (P|mn) block by block, without storing a tensor (local MP2 with local fit domains,
/// qm_lmp2.cpp). One block = one auxiliary shell c and two orbital shells A, B, in the ACTIVE orbital basis
/// (cartesian -> spherical via Q exactly as RIJK::setup) and the active auxiliary basis (harmonicTransform for
/// L >= 2 when spherical). Same kernel (pairBlock), same transforms and the same screening expression as
/// RIJK::setup: a block is zero when sqrt((AB|AB)) sqrt((c|c)) < screening. Orbital shell pairs whose Gaussian
/// product prefactor exp(-ab/(a+b) R_AB^2) is below 1e-22 for every primitive pair are not built at all (their
/// Schwarz factor is far below any screening threshold), so setup memory and time grow with the number of
/// overlapping shell pairs (linear for large molecules), not with n^2.
class ThreeIndexDirect {
public:
    ThreeIndexDirect();
    ~ThreeIndexDirect();
    /// @param basis flat cartesian orbital basis (Bohr), @param Q cartesian -> active transform (nullptr/empty =
    /// cartesian), @param aux auxiliary shells (auxiliaryShells). Returns false with a reason in `why`.
    bool setup(const std::vector<GTO::Orbital>& basis, const Matrix* Q, const std::vector<Shell>& aux, bool spherical_aux,
               double screening, int threads, std::string& why);
    int n() const;                  ///< active orbital functions
    int naux() const;               ///< active auxiliary functions
    int nShells() const;            ///< orbital shells
    int shellFirst(int A) const;    ///< first active function of orbital shell A
    int shellWidth(int A) const;    ///< active functions of orbital shell A
    int shellAtom(int A) const;
    int nAuxShells() const;
    int auxFirst(int c) const;      ///< first active auxiliary function of aux shell c (functions of one atom are contiguous)
    int auxWidth(int c) const;
    int auxAtom(int c) const;
    double auxSchwarz(int c) const;
    /// Schwarz factor sqrt(max |(AB|AB)|) of the orbital shell pair (either order), 0 if the pair was not built.
    double pairSchwarz(int A, int B) const;
    long nPairs() const;            ///< orbital shell pairs A <= B that were built
    /// All shells B (either order, incl. A itself) that form a built pair with A, ascending.
    const std::vector<int>& neighbours(int A) const;
    /// (P|mn), P in aux shell c, m in shell A, n in shell B (active functions), out[(a * wB + b) * wc + p].
    /// Returns false (out untouched) when the block is screened or the pair was not built.
    bool block(int c, int A, int B, std::vector<double>& out) const;

private:
    struct Impl;
    std::shared_ptr<Impl> m_impl;
};

}  // namespace qmri

namespace qmint {
/// @brief Localisers of qm_lmp2.cpp for the selection build of the local RI-K (-qm.ri_k_loc pm_mulliken | boys;
/// Claude Generated, Nov 21 2026). L (n x o, columns orthonormal in the metric S) is rotated in place; the return value
/// is the number of Jacobi sweeps (negative = not converged). Defined in qm_lmp2.cpp (thin wrappers around
/// pmLocalizeFast and jacobiLocalize, whose arithmetic is unchanged); declared here so that qm_ri.cpp does not include
/// the LMP2 header.
///   Pipek-Mezey (Mulliken):  maximise sum_A sum_s (Q^A_ss)^2,  Q^A_st = 1/2 sum_{mu in A} (L_mu,s (S L)_mu,t + L_mu,t (S L)_mu,s)
///   Foster-Boys:             maximise sum_c sum_s <s|r_c|s>^2  (c = x, y, z; equivalent to the smallest sum of spreads)
int localizePMMulliken(Eigen::MatrixXd& L, const Eigen::MatrixXd& S, const std::vector<std::vector<int>>& atom_aos, int threads);
int localizeBoys(Eigen::MatrixXd& L, const Eigen::MatrixXd Dip[3], int threads);
/// @brief Dipole matrices <mu|x|nu>, <mu|y|nu>, <mu|z|nu> (origin 0, Bohr) in the active orbital basis (Q: the
/// cartesian -> spherical transform, empty for a cartesian basis). false with a reason when the overlap that comes
/// out of the same integral code differs from S by more than 1e-8 (self-check, as LMP2 does). Claude Generated (Nov 21 2026).
bool activeDipoleMatrices(const std::vector<GTO::Orbital>& basis, const Matrix& Q, const Matrix& S, Eigen::MatrixXd Dip[3], std::string& why);
/// @brief Exchange part only, -1/8 sum (P_ml P_ns + P_ms P_nl) (mn|ls)^A, of the exact two-electron RHF
/// gradient (Eh/Bohr): the same canonical-quartet kernel as gradientTwoElectron. Used by the RI-J
/// gradient (Coulomb fitted, exchange exact). Defined in qm_integrals.cpp; declared here so that
/// qm_integrals.hpp (included by the CUDA kernel units) stays untouched. Claude Generated (Oct 2026).
Matrix gradientTwoElectronExchange(const std::vector<GTO::Orbital>& basis, const Matrix& P, int natoms, int threads = 1,
                                   double screening = 0.0, const Matrix* Q = nullptr);
/// @brief J = buildCoulomb(eri, P) and K = buildExchange(eri, P) from one pass over the stored tensor, bit for bit the
/// values of the two calls (same expressions per (mu, lam) block; K through gemvRowsSequential, the DGEMV arithmetic
/// of the reference BLAS in eight independent chains, used only when a start-up check finds it bitwise equal to the
/// Eigen/BLAS call of this build). Declared here so that qm_integrals.hpp stays untouched. Claude Generated (Nov 2026).
class ERITensor;
void buildCoulombExchange(const ERITensor& eri, const Matrix& P, Matrix& J, Matrix& K, int threads = 1);
/// @brief Open shell: J = buildCoulomb(eri, Pa + Pb), Ka = buildExchange(eri, Pa), Kb = buildExchange(eri, Pb) from one
/// tensor pass, bit for bit the three calls. Claude Generated (Nov 2026).
void buildCoulombExchangeSpin(const ERITensor& eri, const Matrix& Pa, const Matrix& Pb, Matrix& J, Matrix& Ka, Matrix& Kb,
                              int threads = 1);
/// @brief gradientTwoElectron with the quartet screen of the Hermite-matrix kernel (Nov 2026): f/g bases skip quartets
/// with Q_AB Q_CD |D|max < screening * 1e-4 (the threshold of the device gradient, qmint::gpuGradScreen); s/p/d bases
/// and screening = 0 compute every quartet. The same `screening` argument (pass -qm.eri_screening) on the functions
/// below. Q (the cartesian -> spherical transform of the engine, nullptr or empty = cartesian basis): the f/g kernel then
/// works in the active basis (fewer components; P stays the CARTESIAN density). Declared here so that qm_integrals.hpp
/// stays untouched. Claude Generated.
Matrix gradientTwoElectron(const std::vector<GTO::Orbital>& basis, const Matrix& P, int natoms, int threads,
                           double screening, const Matrix* Q = nullptr);
/// @brief Exact two-electron gradient of a Kohn-Sham energy (Eh/Bohr): Coulomb part plus kx times the exchange part,
/// D = P_mn P_ls - (kx/4) (P_ml P_ns + P_ms P_nl); kx = a_x of a hybrid (0.2 for B3LYP), 0 for LDA/GGA, 1 = the RHF
/// Derivative of the long-range exchange -(kx/4) sum P_ml P_ns (mn|erf(omega r)/r|ls) of a range-separated functional
/// (GQC-Rxn-3c); Hermite-matrix kernel only, CPU. Claude Generated (Dec 2026).
Matrix gradientTwoElectronErfExchange(const std::vector<GTO::Orbital>& basis, const Matrix& P, double kx, double omega,
                                      int natoms, int threads, double screening, const Matrix* Q = nullptr);
/// gradientTwoElectron. Same kernel. Claude Generated (Oct 2026, WP8).
Matrix gradientTwoElectronScaled(const std::vector<GTO::Orbital>& basis, const Matrix& P, double kx, int natoms,
                                 int threads = 1, double screening = 0.0, const Matrix* Q = nullptr);
/// @brief Exact two-electron gradient of an unrestricted (UHF/UKS) energy (Eh/Bohr), cartesian spin densities Pa, Pb:
/// D = Pt_mn Pt_ls - (kx/2) sum_s (Ps_ml Ps_ns + Ps_ms Ps_nl), Pt = Pa + Pb; kx = 1 for UHF, a_x for UKS. Same kernel as
/// gradientTwoElectron (Pa = Pb = P/2 is the RHF weight). Claude Generated (Nov 2026, stage 5b).
Matrix gradientTwoElectronUHF(const std::vector<GTO::Orbital>& basis, const Matrix& Pa, const Matrix& Pb, double kx,
                              int natoms, int threads = 1, double screening = 0.0, const Matrix* Q = nullptr);
/// @brief PT2 part of the double-hybrid two-electron gradient (Eh/Bohr; WP12 stage 2, Claude Generated, Oct 2026):
/// 1/2 sum D2 (mn|ls)^X with the separable P2 x P part, exchange scaled by kx = a_x,
///   D2 = P2_mn P_ls + P_mn P2_ls - (kx/4)(P2_ml P_ns + P_ml P2_ns + P2_ms P_nl + P_ms P2_nl) + Dns,
/// Dns the non-separable canonical-PT2 part in the ACTIVE basis (as gradientTwoElectronMP2) or nullptr (RI-PT2: its
/// non-separable part is the 3-index derivative of qmri::RIJK). P, P2 cartesian. Same driver as gradientTwoElectron.
/// include_ks = true (Oct 31 2026) adds the Kohn-Sham part P_mn P_ls - (kx/4)(P_ml P_ns + P_ms P_nl) of
/// gradientTwoElectronScaled to the same quartet weights: ONE pass over the derivative integrals for KS + PT2 instead
/// of two (the integral derivatives dominate; the result equals the sum of the two passes up to rounding).
Matrix gradientTwoElectronDHPT2(const std::vector<GTO::Orbital>& basis, const Matrix& P, const Matrix& P2,
                                const double* Dns, const Matrix* Q, double kx, int natoms, int threads = 1,
                                bool include_ks = false, double screening = 0.0);
}  // namespace qmint
