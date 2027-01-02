/*
 * <Native KS-DFT -- WP3 closed-shell HF-SCF>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Closed-shell Roothaan-Hall SCF for the native DFT engine. This is the
 * "hard ERI gate" of the roadmap: it exercises the WP1 1e matrices and the
 * WP2 4-centre ERI end-to-end and, for the first time, makes the MO spectrum
 * + total energy vs ORCA a valid comparison (ORCA orbital energies are the SCF
 * Fock spectrum H + 2J - K, not the 1e Hcore that WP1 had alone).
 *
 * Convention (Szabo-Ostlund / PySCF, spin-summed density):
 *   P_munu  = 2 * sum_{i=1}^{n_occ} C_mui C_nui           (factor 2 = spin)
 *   J_munu = sum_{lam,sig} P_lamsig (mu nu | lam sig)     (Coulomb)
 *   K_munu = sum_{lam,sig} P_lamsig (mu lam | nu sig)     (exchange)
 *   F      = H + J - 1/2 K                                 (RHF Fock)
 *   E_elec = 1/2 * Tr(P (H + F))                           (total electronic)
 *   components: ET = Tr(P T), EV = Tr(P V), EJ = 1/2 Tr(P J),
 *               Ex = -1/4 Tr(P K);  E_elec = (ET + EV) + EJ + Ex.
 * (The roadmap note used the equivalent spatial-density form F = H + 2J - K;
 * both give the same Fock eigenvalues and the same total energy. The form here
 * is the standard spin-summed one and matches buildCoulomb/buildExchange with a
 * factor-2 density directly.)
 *
 * SCF driver mirrors the NDDO Fock-DIIS pattern (nddo.cpp runSCF): build Fock,
 * DIIS-extrapolate once the history is long enough, diagonalize, rebuild the
 * density, damp, check ||dP||. The generalized eigenproblem F C = S C eps is
 * reduced to the standard one via the one-time Lowdin orthonormalizer
 * X = S^{-1/2} (no generalized eigensolver exists in curcuma::eigsolver).
 *
 * Literature:
 *   - P. Pulay, Chem. Phys. Lett. 73, 393 (1980); J. Comput. Chem. 3, 556 (1982).
 *   - T. Helgaker, P. Jorgensen, J. Olsen, Molecular Electronic-Structure
 *     Theory (Wiley, 2000), ch. 10 (SCF) + ch. 9.9 (ERI).
 *   - A. Szabo, N. S. Ostlund, Modern Quantum Chemistry (Dover, 1996), ch. 3.
 *   - xcDFT RKS.f90 (TCCM winter school 2019: DFT) -- structural SCF template.
 *
 * Claude Generated: WP3 HF-SCF
 *
 * This program is free software under GPL-3.0
 */

#include "qm_scf_print.h"
#include "qm_citations.h"
#include "qm_engine.h"
#include "qm_ri.h"  // RIJK::coulomb (WP5 J-only build)
#include "qm_scf_internal.h"  // gemmThreaded, QMScfAccelerator, ScfConvergence (shared with qm_uscf.cpp, Nov 2026)

#include <future>
#include <cstdlib>
#include "src/core/energy_calculators/gpu_plugin.h"
#include "src/core/gpu_fallback.h"
#include "src/core/curcuma_logger.h"
#include "src/core/units.h"
#include "src/core/charge_extrapolation.h"

#include "native_eigensolver.h"
#include "qm_orbital_refine.h"

#include <Eigen/Dense>
#include <fmt/format.h>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <string>

namespace {

// Symmetric Loewdin orthonormalizer X = S^{-1/2} via S = U diag(w) U^T,
// X = U diag(1/sqrt(w)) U^T. Returns true on success; leaves X empty on a
// singular / indefinite S (caller reports the error).
// Claude Generated: Lowdin S^{-1/2} for the generalized SCF eigenproblem.
bool lowdinOrthonormalizer(const Eigen::MatrixXd& S, Eigen::MatrixXd& X)
{
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(S);
    if (es.info() != Eigen::Success) return false;
    const Eigen::VectorXd w = es.eigenvalues();
    const Eigen::MatrixXd U = es.eigenvectors();
    // Reject a singular / indefinite overlap (linearly dependent basis).
    for (int i = 0; i < w.size(); ++i)
        if (w(i) < 1.0e-10) return false;
    Eigen::VectorXd inv_sqrt(w.size());
    for (int i = 0; i < w.size(); ++i) inv_sqrt(i) = 1.0 / std::sqrt(w(i));
    X = U * inv_sqrt.asDiagonal() * U.transpose();
    return true;
}
}  // namespace


namespace {

// Integral-direct SCF: full J/K rebuild after this many incremental builds (host and device loop).
constexpr int kDirectRebuild = 8;

// Claude Generated (Oct 2026): Fock-build cadence of the integral-direct SCF, shared by the host
// and the device loop. Incremental builds on dP = P - P_ref are screened with the same absolute
// threshold as a full build (Q_AB Q_CD max|dP| < eri_screening), so each one drops terms of up to
// eri_screening per quartet whatever the size of dP. That error does not shrink with dP: the
// accumulated Fock matrix carries a path-dependent noise of ~1e-10 Eh (naphthalene/def2-SVP at
// eri_screening 1e-12), which shows up as a floor of ||dP||_F ~ 1e-8 (benzene) to 3e-7 (anthracene,
// pyrene); below it the SCF cannot converge (docs/QM_GPU_ROADMAP.md section 2, "Incremental-build floor").
// A full build is a fixed function of P (its screen only sees P), so full builds converge like the
// stored tensor. Rule: once ||dP|| (below kIncrementalStallMaxDP) has not fallen below
// kIncrementalProgress times its smallest earlier value for kIncrementalStallCount iterations in a
// row, the rest of this SCF uses full builds. A run that converges before it stalls (every default
// run measured) is unchanged; a false trigger costs time, never accuracy. The constants were chosen
// on recorded ||dP|| traces at scf_threshold 1e-10: no trigger in the stored-tensor and full-build
// traces of benzene, naphthalene, anthracene; the pyrene full-build trace (slow tail near 2e-10)
// would trigger 3 iterations before convergence; on incremental traces it fires 1-4 iterations
// after the floor is reached. At the switch the DIIS history drops its entries from incremental
// builds (QMScfAccelerator::dropIncrementalEntries()).
constexpr int kIncrementalStallCount = 2;
constexpr double kIncrementalProgress = 0.5;
constexpr double kIncrementalStallMaxDP = 1.0e-4;

struct DirectFockCadence {
    bool direct = false;
    bool have_ref = false;          // a full build exists (J/K of P_ref accumulated)
    int since_full = 0;             // incremental builds since the last full one
    bool incremental_off = false;   // stall seen: full builds for the rest of this SCF
    double best_dP = std::numeric_limits<double>::infinity();
    int stall = 0;
    // Claude Generated (Oct 2026): early phase with a looser screening threshold (-qm.scf_early_screening).
    // It ends once ||dP|| < -qm.scf_early_switch; the next build is then a full one with eri_screening, so
    // nothing accumulated under the loose threshold survives into the converged Fock matrix.
    bool early = false;
    // Claude Generated (Oct 2026, Q-G5): FP32 phase of the device direct builder (-qm.gpu_eri_precision).
    // It ends once ||dP|| < -qm.gpu_fp32_switch or after kFP32NoProgress iterations without a new
    // smallest ||dP|| (FP32 noise floor); the next build is then a full FP64 one, so no FP32 J/K
    // contribution survives, and convergence is only accepted with fp32 == false.
    bool fp32 = false;
    int fp32_builds = 0;
    double fp32_best = std::numeric_limits<double>::infinity();
    int fp32_noprog = 0;
    static constexpr int kFP32NoProgress = 3;

    explicit DirectFockCadence(bool d, bool early_phase = false, bool fp32_phase = false)
        : direct(d), early(d && early_phase), fp32(d && fp32_phase) {}
    /// Feed ||P_new - P||_F; true when the FP32 phase just ended.
    bool endFP32(double delta_P, double switch_dP)
    {
        if (!fp32) return false;
        if (delta_P < fp32_best) {
            fp32_best = delta_P;
            fp32_noprog = 0;
        } else {
            ++fp32_noprog;
        }
        if (delta_P >= switch_dP && fp32_noprog < kFP32NoProgress) return false;
        fp32 = false;
        have_ref = false;  // next build: full, FP64
        return true;
    }
    /// Feed ||P_new - P||_F; true when the early (loose-screening) phase just ended.
    bool endEarly(double delta_P, double switch_dP)
    {
        if (!early || delta_P >= switch_dP) return false;
        early = false;
        have_ref = false;  // next build: full, with the final threshold
        return true;
    }
    bool nextFull() const { return !direct || !have_ref || incremental_off || since_full >= kDirectRebuild; }
    void built(bool full)
    {
        have_ref = true;
        since_full = full ? 0 : since_full + 1;
    }
    /// Feed ||P_new - P||_F of this iteration; true when incremental builds were just switched off.
    bool observe(double delta_P)
    {
        if (!direct || incremental_off) return false;
        const bool progress = delta_P < kIncrementalProgress * best_dP;
        best_dP = std::min(best_dP, delta_P);
        if (progress) {
            stall = 0;
            return false;
        }
        if (delta_P < kIncrementalStallMaxDP && ++stall >= kIncrementalStallCount) {
            incremental_off = true;
            return true;
        }
        return false;
    }
};

// One line at verbosity >= 2 when the incremental scheme is switched off (diagnostic only).
void reportIncrementalStall(int iter, double best_dP, double screening)
{
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format(
            "QM: integral-direct SCF: incremental J/K builds stalled near ||dP|| = {:.2e} (screening noise of "
            "eri_screening {:.1e}); full J/K builds from iteration {} on",
            best_dP, screening, iter + 2));
}

// One line at verbosity >= 2 when the FP32 phase ends (diagnostic only). Claude Generated (Oct 2026).
void reportFP32End(int iter, double delta_P, int builds)
{
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format(
            "QM: integral-direct SCF: ||dP|| = {:.2e}, FP32 phase ends after {} FP32 J/K builds; full FP64 J/K build "
            "from iteration {} on",
            delta_P, builds, iter + 2));
}

// One line at verbosity >= 2 when the early (loose-screening) phase ends (diagnostic only).
void reportEarlyEnd(int iter, double delta_P)
{
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format(
            "QM: integral-direct SCF: ||dP|| = {:.2e}, early screening phase ends; full J/K build with eri_screening "
            "from iteration {} on",
            delta_P, iter + 2));
}

// Host storage of the DIIS/ADIIS history (the device loop keeps the same data in QMGpuSCF).
struct HostDiisStore {
    std::vector<Matrix> F, P, e;  // indexed by slot

    explicit HostDiisStore(int slots) : F(slots), P(slots), e(slots) {}
    ~HostDiisStore();  // out of line: -Winline in the grown runSCF (Oct 2026)

    /// Store F (built from P) in `slot`, form its orthonormal-basis error and return max|e|.
    double push(int slot, const Matrix& Fi, const Matrix& Pi, const Matrix& S, const Matrix& X, int threads)
    {
        e[slot] = orbitalGradient(Fi, Pi, S, X, threads);
        F[slot] = Fi;
        P[slot] = Pi;
        return e[slot].cwiseAbs().maxCoeff();
    }
    /// Orbital gradient (= DIIS error) of the closed-shell SCF in the Lowdin-orthonormal basis,
    /// e = X^T (F P S - S P F) X; zero exactly at a stationary density (Pulay 1982).
    static Matrix orbitalGradient(const Matrix& Fi, const Matrix& Pi, const Matrix& S, const Matrix& X, int threads)
    {
        const Eigen::MatrixXd Fc(Fi), Pc(Pi), Sc(S), Xc(X);
        const Eigen::MatrixXd FPS = gemmThreaded(gemmThreaded(Fc, false, Pc, threads), false, Sc, threads);
        const Eigen::MatrixXd comm = FPS - FPS.transpose();
        return Matrix(gemmThreaded(gemmThreaded(Xc, true, comm, threads), false, Xc, threads));
    }
    Eigen::MatrixXd gram(const std::vector<int>& sl) const
    {
        const int m = static_cast<int>(sl.size());
        Eigen::MatrixXd G(m, m);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j <= i; ++j) G(i, j) = G(j, i) = e[sl[i]].cwiseProduct(e[sl[j]]).sum();
        return G;
    }
    /// ADIIS (ARH) model, n = newest: a_i = Tr[(P_i - P_n) F_n], M_ij = Tr[(P_i - P_n)(F_j - F_n)].
    void adiisData(const std::vector<int>& sl, Eigen::VectorXd& a, Eigen::MatrixXd& M) const
    {
        const int m = static_cast<int>(sl.size());
        const Matrix& Pn = P[sl.back()];
        const Matrix& Fn = F[sl.back()];
        a.resize(m);
        M.resize(m, m);
        for (int i = 0; i < m; ++i) {
            const Matrix dP = P[sl[i]] - Pn;
            a(i) = dP.cwiseProduct(Fn).sum();
            for (int j = 0; j < m; ++j) M(i, j) = dP.cwiseProduct(F[sl[j]] - Fn).sum();
        }
    }
    Matrix combine(const std::vector<int>& sl, const Eigen::VectorXd& c) const
    {
        Matrix out = Matrix::Zero(F[sl[0]].rows(), F[sl[0]].cols());
        for (int i = 0; i < c.size(); ++i) out += c(i) * F[sl[i]];
        return out;
    }
};

HostDiisStore::~HostDiisStore() = default;

// Claude Generated (Oct 27 2026): verified stop of the RHF loop (-qm.scf_verified_stop, host and device loop).
// The rule before: converged at iteration n when |dE_n|, g_n (orbital gradient of P_n) and dP_n = ||P_(n+1) - P_n||
// are small; the loop then returned P_(n+1) after one more full J/K build. Here the test is applied to the density
// that is returned: at the top of iteration n, right after a FULL (exact) build of P_n, |dE_n| < thr_E, g_n < thr_G
// and dP_(n-1) = ||P_n - P_(n-1)|| < thr_dP mean P_n, F(P_n) and the orbitals C_(n-1) that P_n was built from are the
// result (the same structure as before: the orbitals come from the previous, DIIS-extrapolated Fock matrix). This
// saves the final build, and the returned density meets the gradient threshold itself. Integral-direct builds are
// mostly incremental; when g_(n-1)^2 / g_(n-2) (geometric decay) and dP_(n-1) predict convergence, build n is made
// a full one. A wrong prediction costs one full instead of one incremental build. Needs undamped updates
// (P_n = 2 C_(n-1),occ C_(n-1),occ^T), i.e. diis/adiis, and scf_convergence auto.
// Energy-only SCFs only: the old rule returned P_(n+1), about one DIIS step (factor ~0.25 in g) better than the
// tested P_n; the HF energy is second order in g (no visible change), but gradients and correlation energies are
// first order (methanol HF gradient 5e-8 instead of 5e-9 Eh/A from the tight reference), so tight SCFs
// (m_scf_tight_now) keep the old rule.
struct ScfVerifiedStop {
    bool enabled = false;
    bool force_full = false;           // the next build is a full one
    bool have_prev = false;            // C_prev / eps_prev / dP_prev belong to the density of the next build
    double dP_prev = std::numeric_limits<double>::infinity();
    double g_older = std::numeric_limits<double>::infinity();  // orbital gradient one iteration before conv.grad
    Matrix C_prev;
    Vector eps_prev;

    explicit ScfVerifiedStop(bool on) : enabled(on) {}
    ~ScfVerifiedStop();  // out of line: -Winline (as HostDiisStore)
    /// Top of an iteration, after conv.observe(): true when this build's density is the converged result.
    bool accept(const ScfConvergence& conv, bool exact_full_build) const
    {
        return enabled && have_prev && exact_full_build && conv.converged(dP_prev);
    }
    /// End of an iteration that did not converge: remember dP and decide whether the next build must be full.
    void afterStep(const ScfConvergence& conv, double delta_P, bool may_force)
    {
        if (!enabled) return;
        have_prev = true;
        dP_prev = delta_P;
        const double g = conv.grad;
        const double g_pred = (std::isfinite(g_older) && g < g_older && g_older > 0.0) ? g * g / g_older : g;
        force_full = may_force && delta_P < conv.thr_dP && g_pred < conv.thr_G;
        g_older = g;
    }
};

ScfVerifiedStop::~ScfVerifiedStop() = default;

}  // namespace

// =================================================================================
// SCF driver
// =================================================================================

bool QMEngine::runSCF()
{
    // Claude Generated: WP3 closed-shell RHF SCF (DIIS / plain damping).
    const int n = m_nbf;
    if (n <= 0) {
        CurcumaLogger::error("QM SCF: no basis functions (InitialiseMolecule failed?)");
        return false;
    }
    // Closed-shell only: even electron count.
    if (m_num_electrons < 0 || (m_num_electrons % 2) != 0) {
        CurcumaLogger::error(fmt::format(
            "QM SCF: closed-shell HF needs an even electron count, got {}",
            m_num_electrons));
        return false;
    }
    const int n_occ = m_num_electrons / 2;
    if (n_occ > n) {
        CurcumaLogger::error(fmt::format(
            "QM SCF: {} electrons need {} occupied orbitals but basis has only {}",
            m_num_electrons, n_occ, n));
        return false;
    }

    // One-time setup: Lowdin orthonormalizer + active-basis ERI.
    buildOrthonormalizer();
    if (m_X.size() == 0) {
        CurcumaLogger::error("QM SCF: S^{-1/2} construction failed (linear basis?)");
        return false;
    }
    if (CurcumaLogger::get_verbosity() >= 3) {
        Eigen::MatrixXd Scol(m_S), Hcol(m_H);
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esS(Scol);
        const Eigen::VectorXd sw = esS.eigenvalues();
        std::string svals = "S eigvals:";
        for (int i = 0; i < sw.size(); ++i) svals += fmt::format(" {:.4e}", sw(i));
        CurcumaLogger::info(svals);
        // Cross-check: direct generalized eigensolver for the bare H (iter 0 Fock).
        Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges(Hcol, Scol);
        const Eigen::VectorXd hv = ges.eigenvalues();
        std::string hvals = "H gen-eigvals:";
        for (int i = 0; i < std::min<int>(5, hv.size()); ++i)
            hvals += fmt::format(" {:.4f}", hv(i));
        CurcumaLogger::info(hvals);
    }
    // Two-electron part: stored tensor (built once here) or integral-direct. WP10: RI-JK needs
    // neither (no 4-index tensor, full builds only); RI-J keeps the exact path for the exchange.
    const bool ri_jk = riActive() && m_ri_mode == "jk";
    if (!riLocalKValidate()) return false;  // -qm.ri_k_local (Nov 21 2026): refusals before any setup
    if (riActive() && !ensureRI()) return false;
    // COSX (Nov 2026): RIJCOSX needs no 4-index quantity; COSX with exact J keeps the CPU tensor / direct path for J
    const bool cosx = cosxActive();
    // QM_PERIODIC P2 (Nov 2026): the periodic path has its own fitted J/K (buildJK -> periodicBuildJK), no exact tensor
    const bool no_exact = ri_jk || (cosx && riActive()) || m_pbc;
    if (cosx && !ensureCosx()) return false;
    // WP5: Kohn-Sham functional -> grid of this geometry (built once, cached until the geometry changes)
    if (isKohnSham()) {
        if (!ensureXCGrid()) return false;
        qmcite::kohnSham(m_xc, m_grid_options.radial == "treutler");
    }
    const bool direct = !no_exact && useDirectSCF();
    if (direct) qmcite::directScf();
    if (m_scf_mode == "adiis") CitationRegistry::cite("adiis");
    if (m_scf_level_shift > 0.0) qmcite::levelShift();
    if (!no_exact && !direct && (cosx || !ensureGpuJK())) {  // KS: J only, from the same tensor
        const qmint::ERITensor& eri = eriActive();  // builds (and caches) on first call
        if (eri.n() != n) {
            CurcumaLogger::error(fmt::format(
                "QM SCF: active ERI dimension {} != basis dimension {}", eri.n(), n));
            return false;
        }
    }
    m_direct_quartets = 0;

    // Wavefunction I/O (Claude Generated, Dec 2026): read wf_restart once; the guess below picks the density up.
    m_wf_stopped = false;
    if (!wfLoadRestart()) return false;

    const bool use_diis = (m_scf_mode != "plain");   // diis | adiis (other names are rejected by the constructor)
    // Fraction of the OLD density kept per step: plain mode 1 - scf_damping (default 0.5, the value before Oct 27 2026)
    const double damping = use_diis ? 0.0 : 1.0 - m_scf_damping;

    // Initial guess (m_scf_guess): SAD (default) or the bare core Hamiltonian
    // (zero density -> first Fock = H).
    m_density = buildInitialGuess();
    // Idempotent start density (Claude Generated, Nov 8 2026; -qm.scf_guess_idempotent, see wantIdempotentGuess):
    // cold starts only; the orbital factor is handed to the RI-JK build of the first iteration (riOccFactor).
    bool idempotent_guess = false;
    if (!m_last_warm_start && wantIdempotentGuess()) {
        Eigen::MatrixXd Cocc;
        double lam_occ = 0.0, lam_virt = 0.0;
        const Matrix Pi = projectIdempotent(m_density, n_occ, Cocc, lam_occ, lam_virt);
        if (Pi.size() != 0) {
            idempotent_guess = true;
            m_density = Pi;
            if (riActive() && m_ri_mode == "jk") {
                m_ri_occ_factor = std::sqrt(2.0) * Cocc;
                m_ri_occ_density = m_density;
            }
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::param("SCF guess", fmt::format("idempotent projection of the {} density (natural occupations: lowest "
                                                              "kept {:.4f}, highest dropped {:.4f})", m_scf_guess, lam_occ, lam_virt));
        }
    }
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::param("SCF guess",
                             fmt::format("{}{} (Tr(PS) = {:.6f})", m_last_warm_start ? "warm start" : m_scf_guess,
                                         idempotent_guess ? ", idempotent" : "", m_density.cwiseProduct(m_S).sum()));

    // Q-G4: device-resident loop (same iterations on device matrices); -1 = not usable or a
    // device error, then the host loop below runs from the same start density.
    // KS (WP5): the device loop needs V_xc on the device (GPU KS-DFT, Oct 2026: -qm.gpu_xc); without it the host
    // loop runs (J/K and V_xc may still come from the device).
    // Level shift (Nov 2026): host loop only; the device loop is skipped and counted (as its other fallbacks)
    const bool device_loop_wanted = !riActive() && !cosx && !m_pbc && gpuRequested() && m_gpu_scf != "off" && m_gpu_scf != "false"
        && !m_gpu_scf_failed;
    if (device_loop_wanted && m_scf_level_shift > 0.0)
        curcuma::reportGpuFallback("qm_scf", "-qm.scf_level_shift runs in the host SCF loop only");
    if (device_loop_wanted && m_scf_level_shift <= 0.0 && (!isKohnSham() || ensureGpuXC())) {
        if (m_scf_refine) CurcumaLogger::warn("QM: -qm.scf_refine has no effect in the device-resident SCF loop (host loop only)");
        const Matrix guess = m_density;
        const int r = runSCFDevice(n_occ, direct, use_diis, damping);
        if (r >= 0) return r == 1;
        m_density = guess;
        m_direct_quartets = 0;
    }

    QMScfAccelerator diis(m_diis_subspace, m_scf_mode == "adiis");
    HostDiisStore store(diis.capacity());
    ScfConvergence conv = makeConvergence(m_scf_convergence == "density", m_scf_threshold, m_scf_energy_threshold,
                                          m_scf_tight_now ? m_scf_gradient_threshold_tight : m_scf_gradient_threshold);
    const auto t_scf0 = std::chrono::steady_clock::now();
    double t_fock_ms = 0.0, t_eig_ms = 0.0;

    m_scf_converged = false;
    m_scf_iterations = 0;

    // Incremental Fock build (integral-direct only): J and K are linear in P, so
    // J(P_n) = J(P_ref) + J(P_n - P_ref). The density change shrinks as the SCF
    // converges and the density-weighted screening then skips most quartets.
    // A full build every kDirectRebuild iterations bounds the accumulated
    // screening error; the final energy always comes from a full build.
    // When ||dP|| stalls at the incremental screening noise, full builds only
    // (DirectFockCadence).
    Matrix J_acc, K_acc, P_ref;
    DirectFockCadence cadence(direct, useEarlyScreening(), useGpuFP32Phase(direct));
    DirectFockCadence xc_low(true, false, useGpuFP32XC());   // only its FP32 phase is used
    // Verified stop (Claude Generated, Oct 27 2026; -qm.scf_verified_stop): see ScfVerifiedStop.
    OrbitalRefine refine(m_scf_refine);
    Eigen::MatrixXd refine_SX;
    Matrix fock_refined;   // Fock matrix of the last rotated iteration
    double refine_dP = std::numeric_limits<double>::infinity();   // density change of the last iteration
    if (refine.enabled) {
        refine.X = m_X;
        refine_SX = gemmThreaded(Eigen::MatrixXd(m_S), false, refine.X, m_threads);
    }
    ScfVerifiedStop vstop(m_scf_verified_stop && use_diis && !conv.density_only && !m_scf_tight_now && m_ri_mp_stage == 0);
    // Level shift (Claude Generated, Nov 2026; -qm.scf_level_shift): see ScfLevelShift. `shifted_prev`: the current
    // density came from a shifted diagonalisation (its orbitals C_prev are then not those of F, no verified stop).
    ScfLevelShift lshift(m_scf_level_shift, m_scf_level_shift_off);
    bool shifted_prev = false;
    auto fockFromDensity = [&](const Matrix& P) -> Matrix {
        const bool full = cadence.nextFull() || vstop.force_full;
        vstop.force_full = false;
        m_direct_thr_now = cadence.early ? m_scf_early_screening : -1.0;
        m_direct_fp32_now = cadence.fp32;
        m_xc_fp32_now = xc_low.fp32;
        if (cadence.fp32) ++cadence.fp32_builds;
        if (full) {
            // -qm.gpu_xc_overlap (Claude Generated, Dec 31 2026): V_xc of P on the device in a second host thread while this
            // thread builds the RI J/K on the CPU (the card is busy with V_xc, J/K there only waits behind it). Only once the
            // grid and the device object exist (no setup inside the thread), one device, RI-JK in its plain mode.
            std::future<void> xc_async;
            bool overlap = m_gpu_xc_overlap != "off" && isKohnSham() && m_ri_mode == "jk" && riActive() && m_ri_mp_stage == 0
                && m_gpu_device <= 0 && m_xc_grid_ready && m_gpu_xc_obj && !m_xc_frozen_grid;
            OverlapTimes* ot = nullptr;   // auto: builds 1-2 of a grid one after the other, 3-4 overlapped (the first of each pair only warms up), then the faster
            bool measure = false;
            if (overlap && m_gpu_xc_overlap == "auto") {
                ot = &m_overlap_times[m_xc_grid.size()];
                if (ot->n_seq < 2) { overlap = false; measure = true; }
                else if (ot->n_ov < 2) measure = true;
                else overlap = ot->t_ov < ot->t_seq;
            }
            const auto t_ov0 = std::chrono::steady_clock::now();
            if (overlap) {
                m_ri_host_only = true;
                xc_async = std::async(std::launch::async, [&]() { (void)xcFor(P); });
            }
            struct Join { std::future<void>& f; bool& host; bool on; ~Join() { if (on) { if (f.valid()) f.wait(); host = false; } } } join { xc_async, m_ri_host_only, overlap };
            buildJKForSCF(P, J_acc, K_acc);
            if (overlap) {
                // auto: K_erf of the range-separated hybrid on the device only while the card has slack (the host J/K is the
                // longer part, coarse pre-SCF grid); once V_xc keeps the card longer than the host (fine grid) K_erf stays on the host.
                const auto t_w0 = std::chrono::steady_clock::now();
                xc_async.get();
                const double wait_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_w0).count();
                const double total_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_ov0).count();
                if (m_gpu_xc_overlap == "auto")
                    m_overlap_erf_dev = m_overlap_erf_dev ? wait_ms < 0.3 * total_ms : wait_ms < 1.0;
            }
            if (ot && measure) {   // the Fock build of this grid includes V_xc (lazily inside composeFock when not overlapped)
                const Matrix Fm = composeFock(P, J_acc, K_acc);
                const double dt = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_ov0).count();
                int& n = overlap ? ot->n_ov : ot->n_seq;
                double& t = overlap ? ot->t_ov : ot->t_seq;
                if (n % 2 == 1) t = dt;   // second of the pair
                ++n;
                cadence.built(full);
                P_ref = P;
                return Fm;
            }
        } else {
            Matrix dJ, dK;
            buildJKForSCF(P - P_ref, dJ, dK);
            J_acc += dJ;
            K_acc += dK;
        }
        cadence.built(full);
        P_ref = P;
        // HF: H + J - K/2; KS: + V_xc[P] - (a_x/2) K (V_xc is not linear in P: always from the full density)
        return composeFock(P, J_acc, K_acc);
    };

    qmscf::IterationTable table(m_scf_mode, m_last_warm_start ? "warm start" : m_scf_guess);
    for (int iter = 0; iter < m_scf_max_iter; ++iter) {
        m_scf_iterations = iter + 1;

        // Fock from the current density (F = H + J - 1/2 K, spin-summed convention).
        const auto t_f0 = std::chrono::steady_clock::now();
        riLocalKBeginIteration(iter + 1);  // -qm.ri_k_local (Nov 21 2026): dense builds before -qm.ri_k_select_iter
        Matrix fock = fockFromDensity(m_density);
        t_fock_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_f0).count();

        if (CurcumaLogger::get_verbosity() >= 3 && iter < 2) {
            // Inspect J/K in the MO basis of the *previous* orbitals (m_prev_C).
            Matrix Jm, Km;
            buildJK(m_density, Jm, Km);
            CurcumaLogger::info(fmt::format(
                "DBG Fock diag[0..3]={:.4} {:.4} {:.4} {:.4}  J_00(AO)={:.4} K_00(AO)={:.4} Tr(PJ)={:.6} Tr(PK)={:.6}",
                fock(0, 0), n > 1 ? fock(1, 1) : 0, n > 2 ? fock(2, 2) : 0, n > 3 ? fock(3, 3) : 0,
                Jm(0, 0), Km(0, 0),
                m_density.cwiseProduct(Jm).sum(), m_density.cwiseProduct(Km).sum()));
        }

        // DIIS: push the commutator error e = F P S - S P F every iter once the
        // history can support it; use the extrapolated Fock for the diagonalization.
        Matrix fock_use = fock;
        double grad_norm = 0.0;  // ||e||_F of this Fock build (convergence test)
        if (use_diis && iter >= m_diis_start) {
            // FP32 RI builds (mixed precision) and FP32 direct builds (Q-G5) count as non-full: dropped
            // when the SCF switches to FP64
            // -qm.ri_k_polish (Nov 22 2026): a Fock matrix with the truncated exchange is tagged like an incremental one
            const int slot = diis.push(cadence.since_full == 0 && !riLowPrecision() && !cadence.fp32 && !riLocalKApprox());
            diis.setLastError(store.push(slot, fock, m_density, m_S, m_X, m_threads));
            grad_norm = store.e[slot].norm();
            Eigen::MatrixXd G, M;
            Eigen::VectorXd a;
            if (diis.needsDiis()) G = store.gram(diis.slots());
            if (diis.needsAdiis()) store.adiisData(diis.slots(), a, M);
            fock_use = store.combine(diis.slots(), diis.coefficients(G, a, M));
        } else if (!conv.density_only) {
            grad_norm = HostDiisStore::orbitalGradient(fock, m_density, m_S, m_X, m_threads).norm();
        }
        // energy of the density this Fock matrix was built from (variational, unlike Tr(P_new (H + F)))
        conv.observe(scfEnergy(m_density, fock), grad_norm);

        // Verified stop: this full build of P_n meets every condition -> P_n, F(P_n) and the orbitals C_(n-1)
        // that P_n was built from are the result; no further diagonalisation and no final build.
        if (!shifted_prev
            && vstop.accept(conv, cadence.since_full == 0 && !cadence.early && !cadence.fp32 && !xc_low.fp32 && !riLowPrecision() && !riLocalKApprox())) {
            riLocalKAccepted();  // -qm.ri_k_polish: later builds of this geometry stay dense
            m_scf_last_dE = conv.dE;
            m_scf_last_grad = conv.grad;
            m_direct_thr_now = -1.0;
            m_direct_fp32_now = m_xc_fp32_now = false;
            if (refine.last && !solveFock(fock_refined, vstop.C_prev, vstop.eps_prev)) return false;   // all orbitals
            refine.report();
            finishConvergedSCF(vstop.C_prev, vstop.eps_prev, n_occ, iter + 1, vstop.dP_prev, direct,
                               std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_scf0).count(),
                               t_fock_ms, t_eig_ms, std::string(), &J_acc, &K_acc);
            return true;
        }

        // Level shift: F_use + b (S - 1/2 S P S) on the (extrapolated) Fock matrix that is diagonalised; the DIIS
        // error and the energy above came from the unshifted F.
        if ((use_diis && iter >= m_diis_start) || !conv.density_only) lshift.observe(conv.grad);  // grad_norm was formed
        const bool shifted_now = lshift.on;
        Matrix fock_unshifted;  // kept for the final unshifted diagonalisation
        if (shifted_now) {
            fock_unshifted = fock_use;
            fock_use = lshift.apply(fock_use, m_S, m_density, 0.5, m_threads);
        }

        // Solve F C = S C eps (Lowdin-reduced standard problem).
        Matrix C;
        Vector eps;
        const auto t_e0 = std::chrono::steady_clock::now();
        // -qm.scf_refine (Claude Generated, Dec 2026): rotation of the last orbitals; the first iterations and refused steps diagonalise
        Eigen::MatrixXd Co;
        Eigen::VectorXd eo;
        const bool refined = refine.enabled && !shifted_now && iter > 0 && refine.worthTrying(refine_dP) && refine.step(Eigen::MatrixXd(fock_use), Co, eo, m_threads);
        if (refined) {
            C = Co;
            eps = eo;
            fock_refined = fock_use;
        } else if (!solveFock(fock_use, C, eps)) {
            CurcumaLogger::error(fmt::format(
                "QM SCF: diagonalization failed at iteration {}", iter + 1));
            return false;
        }
        if (refine.enabled && !refined && !shifted_now) refine.take(refine_SX, Eigen::MatrixXd(C), eps, n_occ, m_threads);
        if (shifted_now) refine.ready = refine.last = false;
        t_eig_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_e0).count();

        // New density from the occupied MOs.
        Matrix density_new = buildDensity(C, n_occ);
        if (riActive() && m_ri_mode == "jk") {
            // RI-JK: keep the orbital factor of this density for the exchange build (QMEngine::riOccFactor)
            m_ri_occ_factor = std::sqrt(2.0) * Eigen::MatrixXd(C.leftCols(n_occ));
            m_ri_occ_density = density_new;
        }

        // Convergence: Frobenius norm of the density change.
        const double delta_P = (density_new - m_density).norm();
        refine_dP = delta_P;

        if (CurcumaLogger::get_verbosity() >= 3 && iter < 3) {
            const double trPS = (m_density.cwiseProduct(m_S).sum());
            const double trPSnew = (density_new.cwiseProduct(m_S).sum());
            const double cSc = (C.col(0).transpose() * m_S * C.col(0)).value();
            CurcumaLogger::info(fmt::format(
                "DBG iter {} Tr(PS)={} Tr(PS_new)={} c0Sc={} eps0={:.6} eps1={:.6} ||P||={:.3}",
                iter + 1, trPS, trPSnew, cSc, eps.size() > 0 ? eps(0) : 0.0,
                eps.size() > 1 ? eps(1) : 0.0, density_new.norm()));
        }

        table.row(iter + 1, conv.e_prev, delta_P, conv.grad, t_f0,
                  shifted_now ? fmt::format("level shift {:.2f}", lshift.b)
                      : refined ? fmt::format("rotated by {:.1e}", refine.angle) : std::string());

        // Never converged on an FP32 RI build (mixed precision): the FP32 noise floor is not the FP64 fixed point
        if (conv.converged(delta_P) && !cadence.early && !cadence.fp32 && !xc_low.fp32 && !riLowPrecision() && !riLocalKApprox()) {
            riLocalKAccepted();  // -qm.ri_k_polish: the final build and later ones of this geometry are dense
            if (shifted_now) {
                // Level shift (ScfLevelShift): the returned orbitals, orbital energies and density come from the
                // unshifted (extrapolated) Fock matrix of this iteration, as in the run without shift.
                if (!solveFock(fock_unshifted, C, eps)) {
                    CurcumaLogger::error(fmt::format("QM SCF: diagonalization failed at iteration {}", iter + 1));
                    return false;
                }
                density_new = buildDensity(C, n_occ);
                if (riActive() && m_ri_mode == "jk") {
                    m_ri_occ_factor = std::sqrt(2.0) * Eigen::MatrixXd(C.leftCols(n_occ));
                    m_ri_occ_density = density_new;
                }
                if (CurcumaLogger::get_verbosity() >= 2)
                    CurcumaLogger::info(fmt::format("QM: level shift {:.3f} Eh: converged; final orbitals from the "
                                                    "unshifted Fock matrix", lshift.b));
            }
            if (refined) {   // all orbitals and the density of the same Fock matrix
                const auto t_f = std::chrono::steady_clock::now();
                if (!solveFock(fock_use, C, eps)) return false;
                density_new = buildDensity(C, n_occ);
                if (riActive() && m_ri_mode == "jk") {
                    m_ri_occ_factor = std::sqrt(2.0) * Eigen::MatrixXd(C.leftCols(n_occ));
                    m_ri_occ_density = density_new;
                }
                t_eig_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_f).count();
            }
            refine.report();
            m_scf_last_dE = conv.dE;
            m_scf_last_grad = conv.grad;
            riRequestExactBuild();  // mixed-precision RI: the final J/K build is exact FP64
            m_density = density_new;
            m_direct_thr_now = -1.0;
            m_direct_fp32_now = m_xc_fp32_now = false;
            finishConvergedSCF(C, eps, n_occ, iter + 1, delta_P, direct,
                               std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_scf0).count(),
                               t_fock_ms, t_eig_ms, std::string());
            return true;
        }
        if (cadence.endEarly(delta_P, m_scf_early_switch)) {
            reportEarlyEnd(iter, delta_P);
            conv.resetEnergy();  // next energy from a build with another screening threshold
        }
        if (cadence.endFP32(delta_P, gpuFP32Switch())) {
            reportFP32End(iter, delta_P, cadence.fp32_builds);
            diis.dropIncrementalEntries();  // Fock matrices of FP32 builds leave the subspace
            conv.resetEnergy();
        }
        if (riEndLowPrecision(delta_P)) {  // FP32 -> exact FP64 RI builds (host loop only: RI never runs the device loop)
            diis.dropIncrementalEntries();
            conv.resetEnergy();
        }
        // -qm.ri_k_polish (Claude Generated, Nov 22 2026; QMEngine::riLocalKApprox): the test is met on a build with the
        // truncated exchange -> dense builds from the next iteration on, until the same test holds with them.
        if (conv.converged(delta_P) && riLocalKStartPolish(iter + 1)) {
            // Measured (urea3-water8, tight test, tau 1e-6 / 1e-5; doc section 11.4): 3 / 4 dense iterations when the
            // Fock matrices of the local builds leave the DIIS subspace, 12 / 13 when they stay; switching earlier
            // (|g| < 1e-4, 1e-3) needs 6-8 dense iterations. So: switch at convergence, restart the subspace.
            diis.dropIncrementalEntries();
            conv.resetEnergy();  // the energy of the truncated exchange is not comparable with the dense one
        }
        if (xc_low.endFP32(delta_P, gpuFP32Switch())) conv.resetEnergy();   // the Fock matrices stay in the DIIS subspace
        if (cadence.observe(delta_P)) {
            reportIncrementalStall(iter, cadence.best_dP, m_eri_screening);
            diis.dropIncrementalEntries();  // keep only Fock matrices from full builds
        }
        vstop.afterStep(conv, delta_P, direct && !cadence.early && !cadence.fp32 && !xc_low.fp32 && !riLowPrecision());
        vstop.C_prev = std::move(C);
        vstop.eps_prev = std::move(eps);
        shifted_prev = shifted_now;

        // Density update: damped (plain) or direct (diis -- the extrapolation
        // already smoothed the Fock). Reuses NDDO's update form.
        m_density = damping * m_density + (1.0 - damping) * density_new;

        // Wavefunction I/O: m_density is now the input of the next iteration. Only with wf_save does the SCF look for the
        // 'stop' file (written by Ctrl-C).
        if (!m_wf_save.empty()) {
            if (wfStopRequested()) {
                wfWrite(iter + 1, false, &m_density, nullptr, nullptr, false);
                return false;
            }
            if (m_wf_interval > 0 && (iter + 1) % m_wf_interval == 0)
                wfWrite(iter + 1, false, &m_density, nullptr, nullptr, false);
        }
    }

    // Ran out of iterations: keep the last density/Fock for diagnostics.
    if (!m_wf_save.empty()) wfWrite(m_scf_iterations, false, &m_density, nullptr, nullptr, false);
    m_direct_thr_now = -1.0;
    m_direct_fp32_now = m_xc_fp32_now = false;
    m_fock = buildFock(m_density);
    m_e_elec = scfEnergy(m_density, m_fock);
    return false;
}

// Claude Generated (Oct 2026, Q-G4): common tail of the host and the device loop. The final
// Fock matrix and the energy components always come from ONE full J/K build of the converged
// density through buildJK() (never incremental), identical for both loops.
void QMEngine::finishConvergedSCF(const Matrix& C, const Vector& eps, int n_occ, int iterations, double delta_P,
                                  bool direct, double loop_ms, double fock_ms, double eig_ms,
                                  const std::string& device_stats, const Matrix* J_in, const Matrix* K_in)
{
    Matrix J, K;
    if (J_in && K_in && J_in->rows() == m_nbf && K_in->rows() == m_nbf) {
        J = *J_in;  // verified stop: the loop's last (full, exact) build of m_density
        K = *K_in;
    } else {
        buildJKForSCF(m_density, J, K);
    }
    m_fock = composeFock(m_density, J, K);
    m_scf_converged = true;
    m_scf_tight_done = m_scf_tight_now;

    // Final energy + components from the converged density and Fock.
    m_et = m_density.cwiseProduct(m_T).sum();
    m_ev = m_density.cwiseProduct(m_V).sum();
    m_ej = 0.5 * m_density.cwiseProduct(J).sum();
    m_ex = isKohnSham() ? -0.25 * m_xc.exact_exchange * m_density.cwiseProduct(K).sum()
                        : -0.25 * m_density.cwiseProduct(K).sum();
    m_e_elec = scfEnergy(m_density, m_fock);
    if (isKohnSham()) {
        const qmxc::XCResult& xc = xcFor(m_density);
        m_exc = xc.exc;
        m_exc_x = xc.ex;
        m_exc_c = xc.ec;
        m_exc_nelec = xc.nelec;
    }

    // Store the MO spectrum for wrapper compatibility (QMDriver slots).
    m_mo = C;
    if (!m_wf_save.empty()) { m_energies = eps; wfWrite(iterations, true, &m_density, nullptr, nullptr, false); }
    // Keep the occupied orbitals for the next geometry's warm start.
    m_warm_C = C.leftCols(n_occ);
    m_warm_atoms = m_atoms;
    m_energies = eps;
    // -qm.scf_extrapolation (Oct 27 2026): converged density per geometry, newest first; a second SCF of the same
    // geometry (tightening) replaces its entry. Trimmed to what the predictor uses (as the xtb history).
    if (m_scf_extrapolation != "none") {
        if (!m_dens_hist.empty() && m_dens_hist.front().rows() != m_nbf) m_dens_hist.clear();
        if (!m_dens_hist.empty() && m_dens_hist_serial == m_geom_serial)
            m_dens_hist.front() = m_density;
        else
            m_dens_hist.push_front(m_density);
        m_dens_hist_serial = m_geom_serial;
        const size_t maxlen = m_scf_extrapolation == "aspc" ? static_cast<size_t>(std::max(m_scf_extrap_order + 2, 2))
                                                            : static_cast<size_t>(std::min(2 * m_scf_extrap_order + 2, 10));
        while (m_dens_hist.size() > maxlen) m_dens_hist.pop_back();
    }

    // Diagnostic (Q-G4): -opt and batch -sp silence the method, so the loop choice and warm start
    // are not visible there; CURCUMA_QM_SCF_TRACE=1 prints one ASCII line per converged SCF.
    if (const char* tr = std::getenv("CURCUMA_QM_SCF_TRACE"); tr && tr[0] == '1')
        fmt::print(stderr, "QM SCF trace: loop={} n={} iterations={} start={} E_elec={:.10f}{}\n",
                   device_stats.empty() ? "host" : "device", m_nbf, iterations,
                   m_last_warm_start ? "warm" : m_scf_guess, m_e_elec, riLocalKTrace());

    if (CurcumaLogger::get_verbosity() >= 2) {
        CurcumaLogger::success(fmt::format(
            "QM {} SCF converged in {} iterations (dP = {:.3e}{}, start: {}{})",
            isKohnSham() ? "KS-" + m_xc.label().substr(0, m_xc.label().find(' ')) : std::string("HF"), iterations, delta_P,
            m_scf_convergence == "density"
                ? std::string()
                : fmt::format(", dE = {:.1e}, |g| = {:.1e} < {:.0e}", m_scf_last_dE, m_scf_last_grad,
                              m_scf_tight_now ? m_scf_gradient_threshold_tight : m_scf_gradient_threshold),
            m_scf_continue ? "tightened from the converged density" : (m_last_warm_start ? "previous geometry" : m_scf_guess),
            device_stats.empty() ? std::string() : ", device-resident loop"));
        CurcumaLogger::info(fmt::format("QM: SCF loop {:.1f} ms, of which Fock (J/K) builds {:.1f} ms, eigensolve{} {:.1f} ms{}",
            loop_ms, fock_ms, device_stats.empty() ? "" : " + density", eig_ms,
            direct ? fmt::format(" (integral-direct{}, {})", m_gpu_djk ? " on " + m_gpu_djk->name() : std::string(),
                                 m_gpu_djk && m_gpu_j_only ? std::string("J only") : fmt::format("{} shell quartets computed", m_direct_quartets))
                   : std::string()));
        if (!device_stats.empty()) CurcumaLogger::info("QM: device SCF: " + device_stats);
        if (m_gpu_djk) CurcumaLogger::info("QM: device direct J/K: " + m_gpu_djk->stats());
        if (isKohnSham())
            CurcumaLogger::info(fmt::format("QM: V_xc builds {} ({:.1f} ms; grid {} points, {} above rho {:.0e} in the "
                                            "last build; {} threads)", m_xc_builds, m_xc_ms, m_xc_grid.size(),
                                            m_xc_last.points_used, m_xc_rho_threshold, m_threads));
        if (isKohnSham() && m_gpu_xc_obj) CurcumaLogger::info("QM: device XC: " + m_gpu_xc_obj->stats());
    }
}

// Claude Generated (Oct 2026, Q-G4): device J/K builder for the resident loop -- the same
// object buildJK() would use for this SCF (stored device tensor, or device integral-direct).
qmint::QMGpuJK* QMEngine::gpuScfJK(bool direct) const
{
    if (direct) return (gpuDirectAllowed() && ensureGpuDirect()) ? m_gpu_djk.get() : nullptr;
    return ensureGpuJK() ? m_gpu_jk.get() : nullptr;
}

// Claude Generated (Oct 2026, Q-G4 of docs/QM_GPU_ROADMAP.md): device-resident SCF loop.
// Step for step the host loop of runSCF(): same Fock cadence (full / incremental on dP with a
// full rebuild every kDirectRebuild builds), same DIIS/ADIIS subspace logic (QMScfAccelerator,
// only the inner products come from the device), same convergence test ||P_new - P||_F <
// scf_threshold, same damping, same final full J/K build (finishConvergedSCF). P, F, the DIIS
// history and C stay on the device; per iteration the host gets max|e|, the m x m subspace
// matrices, ||dP|| and E, and sends m coefficients. Any device error: counted fallback
// ("qm_scf"), return -1, and the caller restarts the host loop from the same guess.
int QMEngine::runSCFDevice(int n_occ, bool direct, bool use_diis, double damping)
{
    const int n = m_nbf;
    const bool forced = (m_gpu_scf == "on" || m_gpu_scf == "true");
    if (!forced && m_gpu_scf != "auto") {
        static bool warned = false;
        if (!warned && CurcumaLogger::get_verbosity() >= 1) {
            warned = true;
            CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_scf '{}' (use auto|on|off); using auto", m_gpu_scf));
        }
    }
    if (!forced && n < m_gpu_scf_min_nbf) return -1;  // auto: host loop is faster for small bases
    qmint::QMGpuJK* jk = gpuScfJK(direct);
    if (!jk) {
        if (forced) curcuma::reportGpuFallback("qm_scf", "J/K not on the device; host SCF loop");
        return -1;
    }
    auto fail = [&](const std::string& what) {
        m_gpu_scf_failed = true;
        m_gpu_scf_state.reset();
        curcuma::reportGpuFallback("qm_scf", "device SCF loop: " + what + " failed; host SCF loop");
        return -1;
    };
    const auto t_setup0 = std::chrono::steady_clock::now();
    if (!m_gpu_scf_state || m_gpu_scf_state->n() != n) {
        m_gpu_scf_state.reset();
        const std::string backend = m_gpu;
        std::string why;
        m_gpu_scf_state = gpu_plugin::createQmScf(backend, n, m_gpu_device, why);
        if (!m_gpu_scf_state) return fail("state creation (" + why + ")");
    }
    qmint::QMGpuSCF& dev = *m_gpu_scf_state;
    QMScfAccelerator diis(m_diis_subspace, m_scf_mode == "adiis");
    if (!dev.setup(m_H.data(), m_S.data(), m_X.data(), n_occ, diis.capacity())) return fail("setup");
    // Kohn-Sham (GPU KS-DFT, Oct 2026): V_xc of every Fock build from the device XC object, F = H + J + V_xc - (a_x/2) K
    if (!dev.setKohnSham(isKohnSham() ? m_gpu_xc_obj.get() : nullptr, isKohnSham() ? m_xc.exact_exchange : 1.0))
        return fail("Kohn-Sham setup");
    if (!dev.setDensity(m_density.data())) return fail("density upload");
    const double setup_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_setup0).count();

    const auto t_scf0 = std::chrono::steady_clock::now();
    double t_fock_ms = 0.0, t_eig_ms = 0.0;
    m_scf_converged = false;
    m_scf_iterations = 0;
    DirectFockCadence cadence(direct, useEarlyScreening(), useGpuFP32Phase(direct));
    DirectFockCadence xc_low(true, false, useGpuFP32XC());   // only its FP32 phase is used
    ScfConvergence conv = makeConvergence(m_scf_convergence == "density", m_scf_threshold, m_scf_energy_threshold,
                                          m_scf_tight_now ? m_scf_gradient_threshold_tight : m_scf_gradient_threshold);
    // screening of the device direct builder (early phase / eri_screening, primitive mode) and the
    // integral precision (Q-G5: FP32 phase / FP64)
    auto setJKScreening = [&](bool early) {
        if (direct && !jk->setFP32(cadence.fp32)) cadence.fp32 = false;  // builder without FP32: FP64 throughout
        if (m_gpu_xc_obj) m_gpu_xc_obj->setFP32(xc_low.fp32);
        if (direct && !jk->setScreening(early ? m_scf_early_screening : m_eri_screening, m_eri_prim_density)) {
            cadence.early = false;  // builder without the hook: final threshold throughout
            return false;
        }
        return true;
    };

    ScfVerifiedStop vstop(m_scf_verified_stop && use_diis && !conv.density_only && !m_scf_tight_now);  // as the host loop (Oct 27 2026)

    qmscf::IterationTable table(m_scf_mode, m_last_warm_start ? "warm start" : m_scf_guess);
    for (int iter = 0; iter < m_scf_max_iter; ++iter) {
        m_scf_iterations = iter + 1;

        // Fock (host: fockFromDensity)
        const bool full = cadence.nextFull() || vstop.force_full;
        vstop.force_full = false;
        setJKScreening(cadence.early);
        const bool fp32_build = cadence.fp32;
        if (fp32_build) ++cadence.fp32_builds;
        const auto t_f0 = std::chrono::steady_clock::now();
        if (!dev.buildFock(jk, full)) return fail("Fock build");
        if (isKohnSham()) ++m_xc_builds;  // one device V_xc per Fock build (its time is in the Fock time)
        cadence.built(full);
        if (direct) m_direct_quartets += jk->lastQuartets();
        const double fock_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_f0).count();
        t_fock_ms += fock_ms;

        // DIIS / ADIIS: history on the device, subspace solve here
        const auto t_d0 = std::chrono::steady_clock::now();
        int diis_slot = -1;  // slot holding this build's error vector (convergence test), -1 = none
        if (use_diis && iter >= m_diis_start) {
            const int slot = diis.push(cadence.since_full == 0 && !fp32_build);  // FP32 entries leave at the switch
            diis_slot = slot;
            double err = 0.0;
            if (!dev.diisPush(slot, err)) return fail("DIIS error vector");
            diis.setLastError(err);
            const std::vector<int>& sl = diis.slots();
            const int m = static_cast<int>(sl.size());
            Eigen::MatrixXd G, M;
            Eigen::VectorXd a;
            if (diis.needsDiis()) {
                std::vector<double> B((size_t)m * m);
                if (!dev.diisErrorGram(sl.data(), m, B.data())) return fail("DIIS Gram matrix");
                G = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(B.data(), m, m);
            }
            if (diis.needsAdiis()) {
                std::vector<double> av((size_t)m), Mv((size_t)m * m);
                if (!dev.adiisData(sl.data(), m, av.data(), Mv.data())) return fail("ADIIS model");
                a = Eigen::Map<const Eigen::VectorXd>(av.data(), m);
                M = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(Mv.data(), m, m);
            }
            const Eigen::VectorXd c = diis.coefficients(G, a, M);
            if (!dev.selectFock(sl.data(), c.data(), m)) return fail("DIIS extrapolation");
        } else if (!dev.selectFock(nullptr, nullptr, 0)) {
            return fail("Fock selection");
        }
        // convergence scalars of this build (host loop: conv.observe), Claude Generated (Oct 25 2026)
        if (!conv.density_only) {
            double e_n = 0.0, g_n = 0.0;
            if (!dev.scfMeasures(diis_slot, e_n, g_n)) return fail("SCF energy / orbital gradient");
            conv.observe(e_n, g_n);
        }
        // Verified stop (host loop: the same test): the current device P, its J/K and the orbitals of the last
        // eigensolve are the result.
        if (vstop.accept(conv, cadence.since_full == 0 && !cadence.early && !cadence.fp32 && !xc_low.fp32)) {
            m_scf_last_dE = conv.dE;
            m_scf_last_grad = conv.grad;
            cadence.fp32 = false;
            setJKScreening(false);
            Matrix P(n, n), C(n, n), J(n, n), K(n, n);
            Vector eps(n);
            if (!dev.downloadDensity(false, P.data()) || !dev.downloadOrbitals(C.data(), eps.data()))
                return fail("result download");
            const bool have_jk = dev.downloadJK(J.data(), K.data());  // false: finishConvergedSCF builds J/K
            m_density = P;
            finishConvergedSCF(C, eps, n_occ, iter + 1, vstop.dP_prev, direct,
                               std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_scf0).count(),
                               t_fock_ms, t_eig_ms,
                               fmt::format("{} on {} (state setup {:.1f} ms)", dev.stats(), dev.name(), setup_ms),
                               have_jk ? &J : nullptr, have_jk ? &K : nullptr);
            return 1;
        }

        const double diis_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_d0).count();

        // eigensolve, density, convergence scalars
        double delta_P = 0.0, e_elec = 0.0;
        const auto t_e0 = std::chrono::steady_clock::now();
        if (!dev.solveAndDensity(delta_P, e_elec)) return fail("eigensolve / density");
        const double eig_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_e0).count();
        t_eig_ms += eig_ms;

        // printed energy: E(P_n) of this build (auto), as the host loop; density mode keeps Tr(P_new (H + F)) / 2
        const double e_print = conv.density_only ? e_elec : conv.e_prev;
        std::string note;
        if (CurcumaLogger::get_verbosity() >= 3) {
            note = fmt::format("Fock {:.1f} ms {}{}, DIIS {:.1f} ms, eigensolve + density {:.1f} ms", fock_ms,
                               full ? "full" : "incremental", fp32_build ? " FP32" : "", diis_ms, eig_ms);
            if (direct) note += fmt::format(", {} quartets", jk->lastQuartets());
        }
        table.row(iter + 1, e_print, delta_P, conv.grad, t_f0, note);

        if (conv.converged(delta_P) && !cadence.early && !cadence.fp32 && !xc_low.fp32) {
            m_scf_last_dE = conv.dE;
            m_scf_last_grad = conv.grad;
            cadence.fp32 = false;
            setJKScreening(false);
            Matrix P(n, n), C(n, n);
            Vector eps(n);
            if (!dev.downloadDensity(true, P.data()) || !dev.downloadOrbitals(C.data(), eps.data()))
                return fail("result download");
            m_density = P;
            finishConvergedSCF(C, eps, n_occ, iter + 1, delta_P, direct,
                               std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_scf0).count(),
                               t_fock_ms, t_eig_ms,
                               fmt::format("{} on {} (state setup {:.1f} ms)", dev.stats(), dev.name(), setup_ms));
            return 1;
        }
        if (cadence.endEarly(delta_P, m_scf_early_switch)) {
            reportEarlyEnd(iter, delta_P);
            conv.resetEnergy();
        }
        if (cadence.endFP32(delta_P, gpuFP32Switch())) {
            reportFP32End(iter, delta_P, cadence.fp32_builds);
            diis.dropIncrementalEntries();  // Fock matrices of FP32 builds leave the subspace
            conv.resetEnergy();
        }
        if (xc_low.endFP32(delta_P, gpuFP32Switch())) conv.resetEnergy();   // the Fock matrices stay in the DIIS subspace
        if (cadence.observe(delta_P)) {
            reportIncrementalStall(iter, cadence.best_dP, m_eri_screening);
            diis.dropIncrementalEntries();  // keep only Fock matrices from full builds
        }
        vstop.afterStep(conv, delta_P, direct && !cadence.early && !cadence.fp32 && !xc_low.fp32);
        if (!dev.acceptDensity(damping)) return fail("density update");

        // Wavefunction I/O (Claude Generated, Dec 2026): the density that the next iteration starts from is downloaded only
        // when it is written (interval, 'stop' file); wf_restart needs nothing here (the loop starts from the host density).
        if (!m_wf_save.empty()) {
            const bool stop = wfStopRequested();
            if (stop || (m_wf_interval > 0 && (iter + 1) % m_wf_interval == 0)) {
                Matrix Pw(n, n);
                if (!dev.downloadDensity(false, Pw.data())) return fail("density download for wf_save");
                wfWrite(iter + 1, false, &Pw, nullptr, nullptr, false);
                if (stop) { m_density = Pw; return 0; }
            }
        }
    }

    // Ran out of iterations: as the host loop, last density/Fock for diagnostics.
    cadence.fp32 = false;
    setJKScreening(false);
    m_direct_thr_now = -1.0;
    Matrix P(n, n);
    if (!dev.downloadDensity(false, P.data())) return fail("density download");
    m_density = P;
    if (!m_wf_save.empty()) wfWrite(m_scf_iterations, false, &m_density, nullptr, nullptr, false);
    m_fock = buildFock(m_density);
    m_e_elec = 0.5 * m_density.cwiseProduct(m_H + m_fock).sum();
    return 0;
}

// =================================================================================
// SCF initial guess
// =================================================================================

// Atom index of each active basis function. The cartesian -> spherical transform is
// block-diagonal per shell (Q's column j has nonzeros only in its own shell's
// cartesian rows), so every active AO belongs to exactly one atom.
std::vector<int> QMEngine::activeAtomIndex() const
{
    const int n = m_nbf;
    std::vector<int> ao_atom(n, -1);
    const int ncart = static_cast<int>(m_gto_basis.size());
    if (m_Q.size() == 0) {
        for (int i = 0; i < n && i < ncart; ++i) ao_atom[i] = m_gto_basis[i].atom;
        return ao_atom;
    }
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < ncart; ++i) {
            if (std::abs(m_Q(i, j)) > 1.0e-10) { ao_atom[j] = m_gto_basis[i].atom; break; }
        }
    }
    return ao_atom;
}

// Claude Generated: SAD (superposition of atomic densities) initial guess.
// For every atom, diagonalize that atom's block of the core Hamiltonian in its own
// atomic basis and fill the atom's electrons into the resulting atomic orbitals
// (aufbau; the last orbital is fractionally occupied when Z is odd). Summing the
// atomic densities gives Tr(P S) = N and a start far closer to the physical
// solution than the bare core guess -- which is what keeps the HF SCF from settling
// on a secondary solution (BH is the case in the validation set).
Matrix QMEngine::buildAtomicGuess() const
{
    const int n = m_nbf;
    const std::vector<int> ao_atom = activeAtomIndex();
    Matrix P = Matrix::Zero(n, n);
    double occupied = 0.0;

    const Eigen::MatrixXd Hcol(m_H);   // RowMajor -> ColMajor for Eigen
    const Eigen::MatrixXd Scol(m_S);

    for (int a = 0; a < m_atomcount; ++a) {
        std::vector<int> idx;
        for (int i = 0; i < n; ++i)
            if (ao_atom[i] == a) idx.push_back(i);
        const int m = static_cast<int>(idx.size());
        if (m == 0) continue;

        Eigen::MatrixXd Hs(m, m), Ss(m, m);
        for (int p = 0; p < m; ++p)
            for (int q = 0; q < m; ++q) {
                Hs(p, q) = Hcol(idx[p], idx[q]);
                Ss(p, q) = Scol(idx[p], idx[q]);
            }
        Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges(Hs, Ss);
        if (ges.info() != Eigen::Success) continue;   // skip: keep the atom's block empty
        const Eigen::MatrixXd C = ges.eigenvectors();

        // Aufbau over this atom's orbitals with fractional occupation of the last.
        double z = static_cast<double>(m_core_charges[a]);  // Z - n_core with an ECP
        for (int k = 0; k < m && z > 0.0; ++k) {
            const double f = std::min(2.0, z);
            z -= f;
            occupied += f;
            for (int p = 0; p < m; ++p)
                for (int q = 0; q < m; ++q)
                    P(idx[p], idx[q]) += f * C(p, k) * C(q, k);
        }
    }

    // Charged systems: scale so the guess carries exactly the right electron count.
    const double nelec = static_cast<double>(m_num_electrons);
    if (occupied > 1.0e-12 && std::abs(occupied - nelec) > 1.0e-12)
        P *= nelec / occupied;
    return P;
}

// Claude Generated (Oct 2026): "atom" guess -- superposition of atomic RHF densities.
// The "sad" guess above fills each atom's electrons into the eigenvectors of its block of the
// MOLECULAR core Hamiltonian (no electron repulsion, attraction of all nuclei), which for long
// chains starts the SCF far from the solution (C40H82: E_elec(iter 1) 9 % above the converged value,
// ||dP|| above 50 for the first 9 iterations). Here every element gets one small SCF of the free atom
// in its own basis (core Hamiltonian of its own nucleus only, exact J/K of the atomic basis):
//   F = H_atom + J(P) - 1/2 K(P),  F C = S C eps,  P = sum_k n_k C_k C_k^T,
// with spherically averaged fractional occupations: orbitals with the same eigenvalue (within
// 1e-5 Eh) form one group and share the electrons left for that group equally (e.g. C: 1s^2 2s^2
// 2p^(2/3,2/3,2/3)), which keeps the density spherical. This is the usual SAD of molecular codes
// (e.g. Van Lenthe et al., J. Comput. Chem. 27, 926 (2006); PySCF init_guess "atom"). Only the start
// density changes; the SCF fixed point is the same.
Matrix QMEngine::buildAtomicHFGuess() const
{
    const int n = m_nbf;
    const std::vector<int> ao_atom = activeAtomIndex();
    const int ncart = static_cast<int>(m_gto_basis.size());
    Matrix P = Matrix::Zero(n, n);
    double occupied = 0.0;
    std::map<int, Eigen::MatrixXd> cache;  // element -> atomic density in the atom's active basis

    for (int a = 0; a < m_atomcount; ++a) {
        std::vector<int> idx, cidx;
        for (int i = 0; i < n; ++i)
            if (ao_atom[i] == a) idx.push_back(i);
        for (int i = 0; i < ncart; ++i)
            if (m_gto_basis[i].atom == a) cidx.push_back(i);
        const int m = static_cast<int>(idx.size());
        if (m == 0) continue;
        const int Z = m_atoms[a];
        auto it = cache.find(Z);
        if (it == cache.end() || it->second.rows() != m) {
            std::vector<GTO::Orbital> sub;
            for (int i : cidx) sub.push_back(m_gto_basis[i]);
            Matrix pos(1, 3);
            for (int k = 0; k < 3; ++k) pos(0, k) = CurcumaUnit::Length::angstrom_to_bohr(m_geometry(a, k));
            const std::vector<int> zv{ m_core_charges[a] };
            Matrix Sa = qmint::buildOverlap(sub);
            Matrix Ha = qmint::buildKinetic(sub) + qmint::buildNuclearAttraction(sub, zv, pos);
            // the free atom's own ECP (Nov 2026)
            for (const auto& c : m_ecp_centres)
                if (c.atom == a) {
                    qmecp::EcpOptions eo;
                    qmecp::EcpLevels lv;
                    Matrix Ve;
                    std::string why;
                    if (qmecp::buildECP(sub, { c }, eo, Ve, lv, why)) Ha += Ve;
                }
            Matrix Qa;
            if (m_Q.size() != 0) {
                Qa = Matrix::Zero((int)cidx.size(), m);
                for (int r = 0; r < (int)cidx.size(); ++r)
                    for (int c = 0; c < m; ++c) Qa(r, c) = m_Q(cidx[r], idx[c]);
                Sa = qmint::applySphericalTransform(Sa, Qa);
                Ha = qmint::applySphericalTransform(Ha, Qa);
            }
            if (Sa.rows() != m) return buildAtomicGuess();  // basis bookkeeping mismatch: old guess
            const qmint::ERITensor eri = qmint::buildERI(sub, 1, 0.0, m_Q.size() != 0 ? &Qa : nullptr);
            const Eigen::MatrixXd Scol(Sa);
            Eigen::MatrixXd Pa = Eigen::MatrixXd::Zero(m, m);
            Eigen::MatrixXd Pold = Pa;
            for (int it2 = 0; it2 < 200; ++it2) {
                const Matrix Pr(Pa);
                Matrix Jg, Kg;  // one tensor pass, the bits of buildCoulomb + buildExchange (Nov 2026)
                qmint::buildCoulombExchange(eri, Pr, Jg, Kg, 1);
                const Matrix Fa = Ha + Jg - 0.5 * Kg;
                Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges(Eigen::MatrixXd(Fa), Scol);
                if (ges.info() != Eigen::Success) break;
                const Eigen::VectorXd e = ges.eigenvalues();
                const Eigen::MatrixXd C = ges.eigenvectors();
                Eigen::MatrixXd Pn = Eigen::MatrixXd::Zero(m, m);
                double left = static_cast<double>(m_core_charges[a]);
                for (int k = 0; k < m && left > 1.0e-12;) {
                    int g = 1;
                    while (k + g < m && std::abs(e(k + g) - e(k)) < 1.0e-5) ++g;
                    const double per = std::min(2.0, left / g);
                    for (int q = k; q < k + g; ++q) Pn += per * C.col(q) * C.col(q).transpose();
                    left -= per * g;
                    k += g;
                }
                // damped update (fractional occupations can oscillate between groups)
                Pa = it2 == 0 ? Pn : 0.5 * (Pn + Pa);
                if (it2 > 0 && (Pa - Pold).norm() < 1.0e-9) break;
                Pold = Pa;
            }
            cache[Z] = Pa;
            it = cache.find(Z);
        }
        const Eigen::MatrixXd& Pa = it->second;
        for (int p = 0; p < m; ++p)
            for (int q = 0; q < m; ++q) P(idx[p], idx[q]) = Pa(p, q);
        occupied += static_cast<double>(m_core_charges[a]);
    }
    const double nelec = static_cast<double>(m_num_electrons);
    if (occupied > 1.0e-12 && std::abs(occupied - nelec) > 1.0e-12)
        P *= nelec / occupied;
    return P;
}

// Claude Generated (Sep 2026): warm start for the next geometry of the same molecule.
// The basis functions moved with the atoms, so the old occupied orbitals C are no
// longer orthonormal in the new metric S. Symmetric (Loewdin) re-orthonormalisation
//   C' = C (C^T S C)^{-1/2},   P = 2 C' C'^T
// restores Tr(P S) = N and idempotency (P S P = 2 P) exactly, and is the closest
// orthonormal set to C -- a much better start than superposed atomic densities once
// the steps are small (optimisation, MD).
Matrix QMEngine::buildWarmStartGuess() const
{
    const int n_occ = m_num_electrons / 2;
    if (!m_scf_warm_start || m_warm_C.size() == 0 || m_warm_atoms != m_atoms
        || m_warm_C.rows() != m_nbf || m_warm_C.cols() != n_occ || n_occ == 0)
        return Matrix();
    const Eigen::MatrixXd C(m_warm_C);
    const Eigen::MatrixXd M = C.transpose() * Eigen::MatrixXd(m_S) * C;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M);
    if (es.info() != Eigen::Success || es.eigenvalues().minCoeff() < 1.0e-8)
        return Matrix();  // near-singular: the geometry step was too large, fall back
    const Eigen::MatrixXd Minvsqrt = es.eigenvectors()
        * es.eigenvalues().cwiseSqrt().cwiseInverse().asDiagonal() * es.eigenvectors().transpose();
    const Eigen::MatrixXd Cp = C * Minvsqrt;
    return Matrix(2.0 * Cp * Cp.transpose());
}

// Claude Generated (Oct 27 2026): -qm.scf_extrapolation aspc|gauss. P_pred = sum_j w_j P_j over the converged
// densities of the last geometries (weights of src/core/charge_extrapolation.h, sum w_j = 1, as the xtb SCC
// extrapolation), then projected onto an idempotent closed-shell density in the CURRENT metric: natural orbitals of
// M = (S X)^T P_pred (S X) (X = S^-1/2, so S X = S^1/2), the n_occ largest occupations kept, C = X V_occ,
// P = 2 C C^T. Empty (warm start instead) when the history is too short, the molecule or basis changed, or the
// predicted occupations have no clear gap (lambda_occ - lambda_virt < 1; exact: 2 and 0).
Matrix QMEngine::buildExtrapolatedGuess() const
{
    const int n_occ = m_num_electrons / 2;
    if (m_scf_extrapolation == "none" || !m_scf_warm_start || m_dens_hist.size() < 2 || m_warm_atoms != m_atoms
        || n_occ == 0 || m_X.size() == 0 || m_dens_hist_serial == m_geom_serial)
        return Matrix();
    for (const Matrix& P : m_dens_hist)
        if (P.rows() != m_nbf || P.cols() != m_nbf) return Matrix();
    const Eigen::VectorXd w = curcuma::extrapolation::weights(m_scf_extrapolation, m_scf_extrap_order,
                                                              static_cast<int>(m_dens_hist.size()));
    if (w.size() < 2) return Matrix();
    Eigen::MatrixXd P = Eigen::MatrixXd::Zero(m_nbf, m_nbf);
    for (int j = 0; j < w.size(); ++j) P.noalias() += w(j) * Eigen::MatrixXd(m_dens_hist[j]);
    if (!P.allFinite()) return Matrix();
    double lam_occ = 0.0, lam_virt = 0.0;
    Eigen::MatrixXd Cocc;
    const Matrix Pi = projectIdempotent(Matrix(P), n_occ, Cocc, lam_occ, lam_virt);
    if (Pi.size() == 0 || !(lam_occ - lam_virt > 1.0)) return Matrix();
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::param("SCF guess", fmt::format("{} extrapolation over {} densities (natural occupations: "
                                                      "lowest occupied {:.4f}, highest virtual {:.4f})",
                                                      m_scf_extrapolation, static_cast<int>(w.size()), lam_occ, lam_virt));
    CurcumaLogger::citation(m_scf_extrapolation == "aspc" ? "aspc" : "density_extrapolation");
    return Pi;
}

// Claude Generated (Nov 8 2026; the operations of buildExtrapolatedGuess of Oct 27 2026, unchanged bit for bit):
// projection of a symmetric density P onto an idempotent closed-shell density in the current metric: natural
// orbitals of M = (S X)^T P (S X) (X = S^-1/2, so S X = S^1/2), the n_occ largest occupations kept, C = X V_occ,
// P' = 2 C C^T (Tr(P' S) = N exactly). Cocc = C (n x n_occ), lam_occ / lam_virt = lowest kept / highest dropped
// occupation. Empty when the eigensolver fails or n_occ is not below the basis size. Used by the density
// extrapolation and by -qm.scf_guess_idempotent (docs/QM_RI_SPEED_2026-11.md).
Matrix QMEngine::projectIdempotent(const Matrix& P, int n_occ, Eigen::MatrixXd& Cocc, double& lam_occ, double& lam_virt) const
{
    if (n_occ <= 0 || m_X.size() == 0 || P.rows() != m_nbf || P.cols() != m_nbf) return Matrix();
    const Eigen::MatrixXd Pc(P), Xc(m_X), Sc(m_S);
    const Eigen::MatrixXd SX = gemmThreaded(Sc, false, Xc, m_threads);
    const Eigen::MatrixXd PSX = gemmThreaded(Pc, false, SX, m_threads);
    Eigen::MatrixXd M = gemmThreaded(SX, true, PSX, m_threads);
    M = 0.5 * (M + M.transpose());
    Eigen::VectorXd lam;
    Eigen::MatrixXd V;
    if (!curcuma::eigsolver::solveSymmetric(M, lam, V, m_threads)) return Matrix();
    const int m = static_cast<int>(lam.size());
    if (m <= n_occ) return Matrix();
    lam_occ = lam(m - n_occ);       // ascending order
    lam_virt = lam(m - n_occ - 1);
    const Eigen::MatrixXd Vo = V.rightCols(n_occ);
    const Eigen::MatrixXd CoT = gemmThreaded(Vo, true, Xc.transpose(), m_threads);  // (X V_occ)^T
    const Eigen::MatrixXd Ph = gemmThreaded(CoT, true, CoT, m_threads);
    Cocc = CoT.transpose();
    return Matrix(Ph + Ph.transpose());  // = 2 C_occ C_occ^T
}

// Claude Generated (Nov 8 2026): -qm.scf_guess_idempotent. The superposed atomic start density (sad/atom) is not
// idempotent: its eigen-factor has 2-2.3 times n_occ columns, and an RI-JK exchange build costs in proportion to that
// rank (the first build cost 2.2 steady-state builds at C32H66/def2-SVP, 2.6 at C64H130). Projected onto its n_occ
// most occupied natural orbitals the first build takes the orbital factor like every later one. The SCF fixed point
// is the same; only the path changes. auto = RI-JK exchange of Hartree-Fock only; true = every path; false = off.
// Kohn-Sham is excluded from auto (Claude Generated, Nov 23 2026; docs/QM_B3LYP_RI_CONVERGENCE_2026-11.md): the
// n_occ most occupied natural orbitals of a superposed atomic density are an ionic density (urea3-water8: Mulliken
// charge C +1.4, O -0.9; the cut falls between occupations 0.55 and 0.44 on aaa-bglc.conf76), and the first B3LYP
// Fock matrix of it has a HOMO-LUMO gap of 0.01-0.04 Eh (0.14-0.30 Eh from the unprojected density). b3lyp with
// -qm.ri jk then needed 15 instead of 12 (urea3-water8) and 25 instead of 14 (aaa-bglc.conf76) iterations and did
// not converge in 100 on urea-water-cluster197 (25 without the projection). The exact and the RI-J path show the
// same iteration counts with `true`, so this is the start density, not the fit.
bool QMEngine::wantIdempotentGuess() const
{
    if (m_scf_guess_idempotent == "false") return false;
    if (m_scf_guess == "h0") return false;  // zero density, nothing to project
    if (m_scf_guess_idempotent == "true") return true;
    return riActive() && m_ri_mode == "jk" && !isKohnSham();
}

Matrix QMEngine::buildInitialGuess() const
{
    m_last_warm_start = false;
    if (m_wf_P.rows() == m_nbf && m_wf_P.cols() == m_nbf) {   // wf_restart (qm_wavefunction_io.cpp): the first SCF only
        m_last_warm_start = true;
        const Matrix P = m_wf_P;
        m_wf_P = Matrix();
        return P;
    }
    if (m_scf_continue && m_density.rows() == m_nbf && m_density.cols() == m_nbf) {
        m_last_warm_start = true;  // tightening a converged SCF of this geometry: its density (Oct 25 2026)
        return m_density;
    }
    const Matrix predicted = buildExtrapolatedGuess();  // -qm.scf_extrapolation aspc|gauss (Oct 27 2026)
    if (predicted.size() != 0) {
        m_last_warm_start = true;
        return predicted;
    }
    const Matrix warm = buildWarmStartGuess();
    if (warm.size() != 0) {
        m_last_warm_start = true;
        return warm;
    }
    if (m_scf_guess == "h0")
        return Matrix::Zero(m_nbf, m_nbf);   // bare core: first Fock = H
    if (m_scf_guess != "h0") qmcite::atomicGuess();
    if (m_scf_guess == "atom")
        return buildAtomicHFGuess();
    if (m_scf_guess != "sad" && CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::warn(fmt::format(
            "QM: unknown -qm.scf_guess '{}' (use sad|atom|h0); using sad", m_scf_guess));
    return buildAtomicGuess();
}

// =================================================================================
// Fock build: F = H + J - 1/2 K  (closed-shell RHF, spin-summed density)
// =================================================================================

Matrix QMEngine::buildFock(const Matrix& P) const
{
    Matrix J, K;
    buildJKForSCF(P, J, K);
    return composeFock(P, J, K);
}

// =================================================================================
// WP5 Kohn-Sham pieces (Claude Generated, Oct 2026): F = H + J - (a_x/2) K + V_xc, E with E_xc
// =================================================================================

void QMEngine::invalidateXC() const
{
    m_gpu_xc_obj.reset();  // GPU KS-DFT: the device grid belongs to the old geometry
    m_xc_grid_ready = false;
    m_xc_grid = qmgrid::MolecularGrid();
    m_xc_ao = qmgrid::AOEvaluator();
    m_xc_screen = qmgrid::BlockScreen();
    m_xc_last_valid = false;
    m_xc_last_P = Matrix();
    m_xc_failed = false;
    m_xcs_last_valid = false;  // stage 5b: spin V_xc cache
    invalidateCosx();          // Nov 2026: the COSX grid belongs to the old geometry
}

bool QMEngine::ensureXCGrid() const
{
    if (m_xc_grid_ready) return true;
    std::string why;
    if (m_xc_frozen_grid) {
        m_xc_grid = *m_xc_frozen_grid;  // WP8 validation hook: grid fixed in space
    } else if (!buildGrid(m_xc_grid, why)) {
        m_xc_failed = true;
        CurcumaLogger::error("QM: DFT grid could not be built: " + why);
        return false;
    }
    // QM_PERIODIC K1 (Nov 2026): with a cell the Bloch sums of the AOs (image shells mapped onto the home functions)
    m_xc_ao = m_pbc ? periodicAOEvaluator() : qmgrid::AOEvaluator(m_gto_basis, m_Q);  // active basis, this geometry
    // AO screening (Claude Generated, Oct 2026, -qm.xc_ao_threshold): points of every atom sorted into compact
    // blocks of <= 128 points, kept shells per block; CPU XC and the device object use the same grid and lists.
    m_xc_screen = qmgrid::BlockScreen();
    if (m_xc_ao_threshold > 0.0 && !m_pbc) {  // the Bloch evaluator maps several shells onto one function: no screen
        const auto ts = std::chrono::steady_clock::now();
        std::vector<int> begin, count;
        qmgrid::sortGridBlocks(m_xc_grid, xcBlockPoints(), begin, count);
        if (!qmgrid::buildBlockScreen(m_xc_grid, m_xc_ao, m_xc_ao_threshold, begin, count, m_xc_screen, why)) {
            m_xc_screen = qmgrid::BlockScreen();
            if (CurcumaLogger::get_verbosity() >= 1)
                CurcumaLogger::warn("QM: " + why + "; XC without AO screening");
        } else if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info(fmt::format(
                "QM: AO screening (threshold {:.1e}): {} blocks, {:.1f} % of the functions kept per block on average "
                "({:.1f} ms)", m_xc_ao_threshold, m_xc_screen.nblocks(),
                100.0 * double(m_xc_screen.fn_kept) / double(std::max<long long>(1, m_xc_screen.fn_total)),
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ts).count()));
        }
    }
    m_xc_grid_ready = true;
    m_xc_last_valid = false;
    m_xc_builds = 0;
    m_xc_ms = 0.0;
    return true;
}

// GPU KS-DFT (Claude Generated, Oct 2026): device XC object of the current geometry (cuda/qm_gpu_xc.cu). Grid points
// and weights are built on the host (qmgrid::buildMolecularGrid, a few ms; measured in docs/QM_GPU_ROADMAP.md section 4)
// and uploaded once; the shells come from the AOEvaluator of the same grid, so the device evaluates exactly the
// functions of the CPU path.
bool QMEngine::ensureGpuXC() const
{
    if (!isKohnSham() || !gpuDeviceRequested() || m_gpu_xc_failed || m_pbc) return false;  // K1: no device path with a cell
    if (m_gpu_xc == "off" || m_gpu_xc == "false") return false;
    if (m_gpu_xc != "auto" && m_gpu_xc != "on" && m_gpu_xc != "true") {
        static bool warned = false;
        if (!warned && CurcumaLogger::get_verbosity() >= 1) {
            warned = true;
            CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_xc '{}' (use auto|on|off); using auto", m_gpu_xc));
        }
    }
    // WP11 stage 3 (Oct 2026): meta-GGAs (tau) run on the device too (QMGpuXCSetup::mgga); no fallback of their own.
    // WP12 stage 3 (Oct 31 2026): the double-hybrid kernels P86 (PZ81 and VWN5 local part, GGA path) and B95
    // (meta-GGA path) run on the device as well; they reach the device through the same evaluatePoint /
    // evaluatePointMGGA of qm_xc_kernels.h, so the former CPU-only gate (counted qm_xc fallback) is gone.
    if (m_gpu_xc_obj) return true;
    if (!ensureXCGrid()) return false;
    const auto t0 = std::chrono::steady_clock::now();
    const std::string backend = m_gpu;
    if (backend == "none" || !gpu_plugin::available(backend)) {
        gpuXCFailed("no GPU plugin for -gpu " + m_gpu);
        return false;
    }
    std::string why;
    qmgrid::FlatShells fs;
    if (!m_xc_ao.flatten(fs, why)) {
        gpuXCFailed(why);
        return false;
    }
    const Matrix pos = atomPositionsBohr();
    Matrix inv_dist, a_adj;
    bool stratmann = false;
    if (!qmgrid::partitionTables(m_atoms, pos, m_grid_options, inv_dist, a_adj, stratmann, why)) {
        gpuXCFailed(why);
        return false;
    }
    std::vector<int> sh_atom(fs.nshell), kernels;
    std::vector<double> weights;
    for (int s = 0; s < fs.nshell; ++s) sh_atom[s] = m_gto_basis[fs.cart_first[s]].atom;
    for (const qmxc::XCTerm& t : m_xc.terms) {
        kernels.push_back(static_cast<int>(t.kernel));
        weights.push_back(t.weight);
    }
    qmint::QMGpuXCSetup su;
    su.nbf = m_nbf;
    su.npts = m_xc_grid.size();
    su.natoms = m_atomcount;
    su.points = m_xc_grid.points.data();
    su.weights = m_xc_grid.weights.data();
    su.quad_weights = m_xc_grid.quadrature_weights.size() == m_xc_grid.weights.size() ? m_xc_grid.quadrature_weights.data()
                                                                                       : nullptr;
    su.point_atom = m_xc_grid.atom.data();
    su.atom_offset = m_xc_grid.atom_offset.data();
    su.nshell = fs.nshell;
    su.max_ncomp = fs.max_ncomp;
    su.nexps = (int)fs.exps.size();
    su.ncoef = (int)fs.coef.size();
    su.nlmn = (int)fs.lmn.size();
    su.nT = (int)fs.T.size();
    su.ncomp_total = (int)fs.coef_off.size();
    su.sh_xyz = fs.xyz.data();
    su.sh_amin = fs.amin.data();
    su.sh_nprim = fs.nprim.data();
    su.sh_prim_off = fs.prim_off.data();
    su.sh_ncomp = fs.ncomp.data();
    su.sh_comp_off = fs.comp_off.data();
    su.sh_out_first = fs.out_first.data();
    su.sh_out_width = fs.out_width.data();
    su.sh_T_off = fs.T_off.data();
    su.sh_atom = sh_atom.data();
    su.exps = fs.exps.data();
    su.coef = fs.coef.data();
    su.coef_off = fs.coef_off.data();
    su.lmn = fs.lmn.data();
    su.T = fs.T.empty() ? nullptr : fs.T.data();
    su.nterms = (int)kernels.size();
    su.term_kernel = kernels.data();
    su.term_weight = weights.data();
    su.gga = m_xc.needsGradient() ? 1 : 0;
    su.mgga = m_xc.needsTau() ? 1 : 0;  // needsGradient() is true as well (WP11)
    // WP12 stage 3 (Oct 31 2026): double hybrids reserve the buffers of F_xc / the response gradient (gradient path);
    // every other functional keeps the setup, and so the block sizes, of before
    su.fxc = m_functional == QMFunctional::DoubleHybrid ? 1 : 0;
    // stage 6a (Nov 2026): open shell reserves the beta-spin buffers; no AO screening on that path (as the CPU UKS)
    su.spin = m_open_shell ? 1 : 0;
    su.rho_min = qmxc::kern::effectiveThreshold(m_xc.needsGradient(), m_xc_rho_threshold);
    su.atom_xyz = pos.data();
    su.inv_dist = inv_dist.data();
    su.a_adjust = a_adj.data();
    su.stratmann = stratmann ? 1 : 0;
    su.max_device_mb = m_gpu_xc_max_memory_mb;
    su.block_points = m_gpu_xc_block_points;
    su.fp64_emulation_bits = m_gpu_xc_emulation_bits;
    su.fp64_int8 = m_gpu_xc_int8 == "on" ? 1 : m_gpu_xc_int8 == "auto" ? 2 : 0;
    // auto (CUDA): the products of V_xc are emulated from 400 basis functions. A4500: 246 functions 8 % slower, 636 27 % faster.
    su.fp64_emulation = m_gpu_xc_emulation == "on" ? 1 : m_gpu_xc_emulation == "auto" && m_gpu == "cuda" && m_nbf >= 400 ? 2 : 0;
    su.incremental = m_gpu_xc_incremental >= 0.0 || m_gpu == "cuda" ? m_gpu_xc_incremental : 0.0;
    su.ao_cache_share = m_gpu_xc_ao_cache >= 0.0 ? m_gpu_xc_ao_cache : (m_gpu == "sycl" ? 0.3 : 0.0);
    if (m_xc_screen.active() && !m_open_shell) {  // AO screening (Oct 2026): the host blocks and shell lists of the sorted grid
        su.screen_nblocks = m_xc_screen.nblocks();
        su.screen_begin = m_xc_screen.begin.data();
        su.screen_count = m_xc_screen.count.data();
        su.screen_shell_off = m_xc_screen.shell_off.data();
        su.screen_shells = m_xc_screen.shells.empty() ? nullptr : m_xc_screen.shells.data();
    }
    m_gpu_xc_obj = gpu_plugin::createQmXC(backend, su, m_gpu_device, why);
    if (!m_gpu_xc_obj) {
        gpuXCFailed("device XC setup: " + why);
        return false;
    }
    if (m_gpu_xc_obj->stats().find("own int8 products") != std::string::npos) CitationRegistry::cite("ozaki2012");  // operand slicing of the int8 products
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM: V_xc/E_xc on {} ({} grid points uploaded, blocks of {} points; setup {:.1f} ms)",
                                        m_gpu_xc_obj->name(), su.npts, m_gpu_xc_obj->blockPoints(),
                                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()));
    return true;
}

void QMEngine::gpuXCFailed(const std::string& why) const
{
    m_gpu_xc_failed = true;
    m_gpu_xc_obj.reset();
    curcuma::reportGpuFallback("qm_xc", "device exchange-correlation: " + why + "; CPU XC");
}

// WP8 (Claude Generated, Oct 2026): validation hook, grid fixed in space (see qm_engine.h).
void QMEngine::freezeXCGrid(const qmgrid::MolecularGrid& grid)
{
    m_xc_frozen_grid = std::make_shared<const qmgrid::MolecularGrid>(grid);
    invalidateXC();
}

// WP8 (Claude Generated, Oct 2026): XC part of the Kohn-Sham nuclear gradient of the converged density (Eh/Bohr).
//   g_basis    = the basis-function part (qmxc::buildXCGradient), the whole XC gradient of a grid fixed in space;
//   g_response = with -qm.grid_response: point motion (qmxc XCGradient::points) + Becke weight derivative
//                (qmgrid::gridWeightGradient), so that g_basis + g_response is the derivative of the energy whose
//                grid moves with the atoms (the energy curcuma reports); zero otherwise.
bool QMEngine::xcGradient(Matrix& g_basis, Matrix& g_response, std::string& why) const
{
    g_response = Matrix::Zero(m_atomcount, 3);
    if (!ensureXCGrid()) {
        why = "no DFT grid";
        g_basis = Matrix::Zero(m_atomcount, 3);
        return false;
    }
    std::vector<int> bf_atom(m_nbf, 0);
    if (m_Q.size() != 0) {
        for (int a = 0; a < m_nbf; ++a)
            for (int c = 0; c < m_Q.rows(); ++c)
                if (m_Q(c, a) != 0.0) {
                    bf_atom[a] = m_gto_basis[c].atom;
                    break;
                }
    } else {
        for (int a = 0; a < m_nbf; ++a) bf_atom[a] = m_gto_basis[a].atom;
    }
    // GPU KS-DFT (Oct 2026): basis part, point part and Becke weight derivative on the device (not for the frozen-grid
    // validation hook). CURCUMA_QM_GPU_XC_CHECK=1 also runs the CPU parts and prints "QM GPU XC grad check: ...".
    qmxc::XCGradient xg;  // CPU result (also the reference of the device check below)
    if (!m_xc_frozen_grid && ensureGpuXC()) {
        const auto t0 = std::chrono::steady_clock::now();
        Matrix gb = Matrix::Zero(m_atomcount, 3), gp = Matrix::Zero(m_atomcount, 3), gw = Matrix::Zero(m_atomcount, 3);
        long long used = 0;
        const Matrix P = m_density;  // contiguous row-major
        if (m_gpu_xc_obj->gradient(P.data(), m_grid_response, gb.data(), gp.data(), gw.data(), used)) {
            const double dev_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            g_basis = gb;
            g_response = m_grid_response ? Matrix(gp + gw) : Matrix(Matrix::Zero(m_atomcount, 3));
            if (const char* chk = std::getenv("CURCUMA_QM_GPU_XC_CHECK"); chk && chk[0] == '1') {
                const auto c0 = std::chrono::steady_clock::now();
                qmxc::XCGradient& xc = xg;
                qmxc::buildXCGradient(m_xc_grid, m_xc_ao, m_density, m_xc, m_xc_rho_threshold, m_threads, bf_atom,
                                      m_atomcount, xc, 128, &m_xc_screen);
                Matrix cw = Matrix::Zero(m_atomcount, 3);
                if (m_grid_response)
                    qmgrid::gridWeightGradient(m_atoms, atomPositionsBohr(), m_grid_options, m_xc_grid, xc.edens, cw, why,
                                               m_threads);
                const double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - c0).count();
                const double db = (gb - xc.basis).cwiseAbs().maxCoeff();
                const double dp = m_grid_response ? (gp - xc.points).cwiseAbs().maxCoeff() : 0.0;
                const double dw = m_grid_response ? (gw - cw).cwiseAbs().maxCoeff() : 0.0;
                CurcumaLogger::result(fmt::format(
                    "QM GPU XC grad check: natoms={} max|dbasis|={:.3e} max|dpoints|={:.3e} max|dweights|={:.3e} "
                    "max|basis|={:.3e} points_used dev={} cpu={} dev_ms={:.1f} cpu_ms={:.1f}",
                    m_atomcount, db, dp, dw, xc.basis.cwiseAbs().maxCoeff(), used, xc.points_used, dev_ms, cpu_ms));
            }
            if (CurcumaLogger::get_verbosity() >= 3)
                CurcumaLogger::info(fmt::format("QM: XC gradient on {} {:.1f} ms ({} points above threshold); |g_xc basis| "
                                                "{:.3e}, |g_response| {:.3e} Eh/Bohr; device XC: {}", m_gpu_xc_obj->name(), dev_ms,
                                                used, g_basis.norm(), g_response.norm(), m_gpu_xc_obj->stats()));
            return true;
        }
        gpuXCFailed("XC gradient kernel failed");
    }
    qmxc::buildXCGradient(m_xc_grid, m_xc_ao, m_density, m_xc, m_xc_rho_threshold, m_threads, bf_atom, m_atomcount, xg,
                          128, &m_xc_screen);
    g_basis = xg.basis;
    double wms = 0.0;
    if (m_grid_response) {
        if (m_xc_frozen_grid) {
            why = "grid response with a frozen grid (validation hook) is undefined; use -qm.grid_response false";
            return false;
        }
        const auto t0 = std::chrono::steady_clock::now();
        Matrix gw = Matrix::Zero(m_atomcount, 3);
        if (m_pbc) {  // QM_PERIODIC K2: weights of the periodic grid (images fold onto their home atoms)
            if (!periodicGridWeightGradient(xg.edens, gw, why)) return false;
        } else if (!qmgrid::gridWeightGradient(m_atoms, atomPositionsBohr(), m_grid_options, m_xc_grid, xg.edens, gw, why,
                                               m_threads))
            return false;
        g_response = xg.points + gw;
        wms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    }
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info(fmt::format("QM: XC gradient {:.1f} ms ({} points above threshold), weight derivative "
                                        "{:.1f} ms; |g_xc basis| {:.3e}, |g_response| {:.3e} Eh/Bohr",
                                        xg.ms, xg.points_used, wms, g_basis.norm(), g_response.norm()));
    return true;
}

const qmxc::XCResult& QMEngine::xcFor(const Matrix& P) const
{
    if (m_xc_last_valid && m_xc_last_P.rows() == P.rows() && m_xc_last_P.cols() == P.cols()
        && (m_xc_last_P.array() == P.array()).all())
        return m_xc_last;
    if (!ensureXCGrid()) {
        // never a silent zero V_xc: NaN makes the SCF fail loudly
        m_xc_last = qmxc::XCResult();
        m_xc_last.V = Matrix::Constant(m_nbf, m_nbf, std::numeric_limits<double>::quiet_NaN());
        m_xc_last.exc = std::numeric_limits<double>::quiet_NaN();
        m_xc_last_valid = false;
        return m_xc_last;
    }
    bool on_device = false;
    if (ensureGpuXC()) {
        // GPU KS-DFT (Oct 2026): host density in, V_xc and the E_xc parts back (host SCF loop, final energy)
        const auto t0 = std::chrono::steady_clock::now();
        qmint::QMGpuXCScalars sc;
        Matrix V(m_nbf, m_nbf);
        const Matrix Pc = P;  // contiguous row-major
        m_gpu_xc_obj->setFP32(m_xc_fp32_now);
        if (m_gpu_xc_obj->vxc(Pc.data(), V.data(), sc)) {
            m_xc_last.V = V;
            m_xc_last.ex = sc.ex;
            m_xc_last.ec = sc.ec;
            m_xc_last.exc = sc.ex + sc.ec;
            m_xc_last.nelec = sc.nelec;
            m_xc_last.points_used = static_cast<long>(sc.points_used);
            m_xc_last.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            on_device = true;
            // CURCUMA_QM_GPU_XC_CHECK=1: the CPU V_xc of the same density, one comparison line (test_cases/qm_gpu_dft)
            if (const char* chk = std::getenv("CURCUMA_QM_GPU_XC_CHECK"); chk && chk[0] == '1') {
                qmxc::XCResult cpu;
                qmxc::buildVxc(m_xc_grid, m_xc_ao, P, m_xc, m_xc_rho_threshold, m_threads, cpu, 128, &m_xc_screen);
                const double vmax = cpu.V.cwiseAbs().maxCoeff();
                CurcumaLogger::result(fmt::format(
                    "QM GPU XC check: n={} points={} max|dV|={:.3e} max|V|={:.3e} rel_dV={:.3e} dExc={:.3e} rel_dExc={:.3e} "
                    "dEx={:.3e} dEc={:.3e} dN={:.3e} used dev={} cpu={} dev_ms={:.1f} cpu_ms={:.1f}",
                    m_nbf, m_xc_grid.size(), (V - cpu.V).cwiseAbs().maxCoeff(), vmax,
                    (V - cpu.V).cwiseAbs().maxCoeff() / std::max(vmax, 1e-300), m_xc_last.exc - cpu.exc,
                    std::abs(m_xc_last.exc - cpu.exc) / std::max(std::abs(cpu.exc), 1e-300), m_xc_last.ex - cpu.ex,
                    m_xc_last.ec - cpu.ec, m_xc_last.nelec - cpu.nelec, sc.points_used, cpu.points_used, m_xc_last.ms, cpu.ms));
            }
        } else {
            gpuXCFailed("V_xc kernel failed");
        }
    }
    if (!on_device) qmxc::buildVxc(m_xc_grid, m_xc_ao, P, m_xc, m_xc_rho_threshold, m_threads, m_xc_last, 128, &m_xc_screen);
    m_xc_last_P = P;
    m_xc_last_valid = true;
    ++m_xc_builds;
    m_xc_ms += m_xc_last.ms;
    if (CurcumaLogger::get_verbosity() >= 3)
        CurcumaLogger::info(fmt::format("QM: V_xc build {}: E_xc = {:.10f} Eh (E_x {:.10f}, E_c {:.10f}), N_grid = {:.8f}, "
                                        "{:.1f} ms", m_xc_builds, m_xc_last.exc, m_xc_last.ex, m_xc_last.ec,
                                        m_xc_last.nelec, m_xc_last.ms));
    return m_xc_last;
}

Matrix QMEngine::composeFock(const Matrix& P, const Matrix& J, const Matrix& K) const
{
    if (!isKohnSham()) return m_H + J - 0.5 * K;  // HF: unchanged expression
    Matrix F = m_H + J + xcFor(P).V;
    if (m_xc.exact_exchange != 0.0) F -= (0.5 * m_xc.exact_exchange) * K;  // hybrids (WP7)
    return F;
}

double QMEngine::scfEnergy(const Matrix& P, const Matrix& F) const
{
    const double e = 0.5 * P.cwiseProduct(m_H + F).sum();
    if (!isKohnSham()) return e;
    // 1/2 Tr(P(H+F)) counts 1/2 Tr(P V_xc) instead of E_xc: E = Tr(Ph) + 1/2 Tr(PJ) - a_x/4 Tr(PK) + E_xc
    const qmxc::XCResult& xc = xcFor(P);
    return e - 0.5 * P.cwiseProduct(xc.V).sum() + xc.exc;
}

void QMEngine::buildJKForSCF(const Matrix& P, Matrix& J, Matrix& K) const
{
    if (m_pbc && isKohnSham() && m_xc.exact_exchange == 0.0) {  // QM_PERIODIC K1: periodic J, no exchange
        buildJK(P, J, K);
        K = Matrix::Zero(m_nbf, m_nbf);
        return;
    }
    if (!isKohnSham() || m_xc.exact_exchange != 0.0) {
        buildJK(P, J, K);
        return;
    }
    buildCoulombOnly(P, J);
    K = Matrix::Zero(m_nbf, m_nbf);
}

// J(P) alone (pure density functionals). Stored tensor: buildCoulomb only (the exchange contraction is skipped);
// RI (-qm.ri j|jk): J from the fit, no exchange; device stored tensor: the J/K kernel, K discarded; integral-direct
// (CPU DirectJK or the device builder): J/K digest of the same quartets, K discarded -- a J-only direct kernel with
// its own (looser) screen does not exist yet. RI mixed precision keeps the full buildJK (its stage machine counts
// exact builds there).
void QMEngine::buildCoulombOnly(const Matrix& P, Matrix& J) const
{
    if (riActive()) {
        if (m_ri_mp_stage != 0) {
            Matrix K;
            buildJK(P, J, K);
            return;
        }
        if (!ensureRI()) {
            J = Matrix::Constant(m_nbf, m_nbf, std::numeric_limits<double>::quiet_NaN());
            return;
        }
        const auto t0 = std::chrono::steady_clock::now();
        if (!gpuRIBuild(P, J, nullptr)) J = m_ri->coulomb(P);
        m_ri_build_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        ++m_ri_builds;
        return;
    }
    if (!useDirectSCF()) {
        Matrix K;
        if (ensureGpuJK() && gpuBuildJK(P, J, K)) return;
        if (!useDirectSCF()) {
            J = qmint::buildCoulomb(eriActive(), P, m_threads);
            return;
        }
    }
    Matrix K;
    buildJKExact(P, J, K);
}

// Claude Generated (Oct 2026): the early loose-screening phase applies to a cold-started
// integral-direct SCF only (a warm start begins below any sensible switch threshold).
bool QMEngine::useEarlyScreening() const
{
    return m_scf_early_screening > 0.0 && m_scf_early_screening > m_eri_screening && !m_last_warm_start;
}

// Claude Generated (Oct 2026, Q-G5): -qm.gpu_eri_precision fp64|fp32|mixed|auto. True when this SCF
// starts with FP32 device direct builds: cold start, exact J/K integral-direct on the device, a
// builder with FP32 kernels, and for auto a device whose FP64 rate is <= 1/16 of FP32.
bool QMEngine::useGpuFP32Phase(bool direct) const
{
    std::string mode = m_gpu_eri_precision;
    std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) { return (char)std::tolower(c); });
    if (mode != "fp64" && mode != "fp32" && mode != "mixed" && mode != "auto") {
        static bool warned = false;
        if (!warned && CurcumaLogger::get_verbosity() >= 1) {
            warned = true;
            CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_eri_precision '{}' (use fp64|fp32|mixed|auto); using auto",
                                            m_gpu_eri_precision));
        }
        mode = "auto";
    }
    if (mode == "fp64" || !direct || m_last_warm_start || riActive()) return false;
    const bool explicit_fp32 = mode != "auto";
    auto unavailable = [&](const std::string& why) {
        static bool warned = false;
        if (explicit_fp32 && !warned && CurcumaLogger::get_verbosity() >= 1) {
            warned = true;
            CurcumaLogger::warn("QM: -qm.gpu_eri_precision " + mode + " not available (" + why + "); FP64 J/K builds");
        }
        return false;
    };
    if (!gpuDirectAllowed() || !ensureGpuDirect()) return unavailable("needs the device integral-direct J/K");
    if (m_gpu_j_only) return false;   // the J engine chooses FP32 per contribution, in every build
    // auto: FP64-poor device and not a small basis (benzene, 114 functions, was 16 % slower with the
    // FP32 phase: one extra iteration outweighs the cheaper builds; naphthalene, 180, 10 % faster)
    constexpr int kFP32AutoMinNbf = 150;
    if (mode == "auto" && (m_gpu_djk->fp32Ratio() < 16 || m_nbf < kFP32AutoMinNbf)) return false;
    if (!m_gpu_djk->setFP32(true)) return unavailable("no FP32 kernels for this basis on " + m_gpu_djk->name());
    m_gpu_djk->setFP32(false);
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM: FP32 integrals until ||dP|| < {:.1e} (-qm.gpu_eri_precision {}, FP32:FP64 rate {} on {})",
                                        gpuFP32Switch(), mode, m_gpu_djk->fp32Ratio(), m_gpu_djk->name()));
    return true;
}

// Claude Generated (Dec 2026): FP32 matrix products in the early V_xc builds of a Kohn-Sham SCF whose J/K builds are FP64 (RI, stored
// tensor). Same rules as the FP32 integrals (-qm.gpu_eri_precision, ends at gpuFP32Switch); V_xc is built from the whole density
// every time, so nothing of these builds is carried into the FP64 ones.
bool QMEngine::useGpuFP32XC() const
{
    constexpr int kFP32AutoMinNbf = 150;
    std::string mode = m_gpu_xc_fp32;
    std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) { return (char)std::tolower(c); });
    const bool on = mode == "on" || mode == "true";
    if (!on && mode != "auto" && mode != "off" && mode != "false") {
        static bool warned = false;
        if (!warned && CurcumaLogger::get_verbosity() >= 1) {
            warned = true;
            CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_xc_fp32 '{}' (use auto|on|off); using auto", m_gpu_xc_fp32));
        }
        mode = "auto";
    }
    if (!isKohnSham() || m_open_shell || m_last_warm_start) return false;
    if (!on && (mode != "auto" || (m_gpu != "sycl" && m_gpu != "cuda") || m_gpu_eri_precision == "fp64" || m_nbf < kFP32AutoMinNbf)) return false;
    if (!ensureGpuXC()) return false;   // it decides whether V_xc runs on the device at all
    if (!on && m_gpu == "cuda" && m_gpu_xc_obj->fp32Ratio() < 16) return false;   // FP64-strong card: not measured
    const bool can = m_gpu_xc_obj->setFP32(true);
    m_gpu_xc_obj->setFP32(false);
    return can;
}

double QMEngine::gpuFP32Switch() const
{
    std::string mode = m_gpu_eri_precision;
    std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) { return (char)std::tolower(c); });
    return mode == "fp32" ? std::min(m_gpu_fp32_switch, 1.0e-5) : m_gpu_fp32_switch;
}

bool QMEngine::basisHasFShells() const
{
    return std::any_of(m_gto_basis.begin(), m_gto_basis.end(), [](const GTO::Orbital& o) { return o.type > GTO::DYZ; });
}

// Claude Generated (Sep 2026): -qm.scf_direct on|off|auto. auto keeps the stored
// tensor (fastest J/K) as long as it fits in -qm.eri_max_memory_mb.
bool QMEngine::useDirectSCF() const
{
    // Q-G3: -qm.gpu_direct on forces integral-direct J/K on the device for every -gpu run.
    if (m_gpu_direct == "on" && gpuRequested() && !m_gpu_direct_failed) return true;
    if (m_scf_direct == "on" || m_scf_direct == "true") return true;
    if (m_scf_direct == "off" || m_scf_direct == "false") return false;
    // Intel GPUs: with s, p and d functions the direct builds of a whole SCF cost less than filling the stored tensor (Arc Pro
    // B70, HF/def2-SVP: 114 functions 0.27 against 0.30 s, 246 functions 1.4 against 3.0 s); f and g functions go through
    // the generic kernels, there the tensor wins (benzene/def2-TZVP 2.6 against 9.1 s), except for the J engine. Claude Generated (Dec 2026)
    constexpr int kSyclDirectMinNbf = 110;
    if (m_scf_direct == "auto" && m_gpu == "sycl" && m_gpu_direct == "auto" && !m_gpu_direct_failed && !m_gpu_failed
        && m_nbf >= kSyclDirectMinNbf && (!basisHasFShells() || wantsJEngine(false)))
        return true;
    if (m_scf_direct != "auto" && CurcumaLogger::get_verbosity() >= 1)
        CurcumaLogger::warn(fmt::format("QM: unknown -qm.scf_direct '{}' (use auto|on|off); using auto", m_scf_direct));
    if (hostTensorAllowed()) return false;
    // Q-G2: a tensor built on the device needs no host memory, so auto keeps the stored
    // (device) tensor as long as it fits into device memory.
    if (gpuRequested() && m_gpu_eri && ensureGpuJK()) return false;
    return true;
}

// Claude Generated (Oct 2026, Q-G1/Q-G2): J/K on the device from a device-resident tensor.
// Q-G2 (default, -qm.gpu_eri true): the tensor is computed on the device from the flat
// shell-pair tables (qmint::buildEriGpuTables) and never exists on the host.
// Q-G1 (fallback): CPU tensor, uploaded once per geometry (only if the host may hold it).
// m_gpu_jk is reset with the ERI caches. Every failure falls back to the CPU and is
// counted (gpu_fallback): "qm_eri" for the device build, "qm_jk" for the J/K path.
bool QMEngine::gpuRequested() const
{
    // stage 6a (Nov 2026): open shell uses the device J/K, XC and gradient parts too (qm_uscf.cpp); the host SCF loop
    // of UHF/UKS is counted there (qm_uhf_scf)
    // GQC-Rxn-3c (Dec 2026): the erf exchange exists on the host only, so J/K, the SCF loop, the 2e gradient and RI stay
    // there; the XC part alone runs on the device (ensureGpuXC uses gpuDeviceRequested)
    return gpuDeviceRequested() && !rangeSeparated();
}

bool QMEngine::gpuDeviceRequested() const
{
    return !(m_gpu == "none" || m_gpu == "cpu" || m_gpu.empty() || m_gpu_failed);
}

bool QMEngine::hostTensorAllowed() const
{
    if (m_scf_direct == "off" || m_scf_direct == "false") return true;
    const double n = static_cast<double>(m_nbf);
    return n * n * n * n * 8.0 / 1.0e6 <= m_eri_max_memory_mb;
}

bool QMEngine::ensureGpuJK() const
{
    if (!gpuRequested()) return false;
    if (m_gpu_jk) return true;
    const std::string backend = m_gpu;
    if (backend == "none" || !gpu_plugin::available(backend)) {
        m_gpu_failed = true;
        curcuma::reportGpuFallback("qm_jk", "no GPU plugin for -gpu " + m_gpu);
        return false;
    }
    if (m_gpu_eri && !m_gpu_eri_failed) {
        const auto t0 = std::chrono::steady_clock::now();
        qmint::EriGpuTables tables;
        std::string why;
        bool ok = true;
        const double tensor_mb = std::pow((double)m_nbf, 4) * 8.0 / 1.0e6;
        // Fit check BEFORE the host tables (Claude Generated, Oct 2026): the tables of the stored
        // device tensor include the O(npair^2) quartet list (~8 s at 970 and ~160 s at 1930 basis
        // functions) and were built even when the n^4 tensor was larger than the whole card. The
        // card's total memory is a static device property (no context); the plugin's own margin
        // (3 n^2 matrices + 256 MB) is added. Below the total, the free memory is still checked by
        // the plugin after the tables exist, as before.
        const json info = gpu_plugin::deviceInfo(backend, m_gpu_device >= 0 ? m_gpu_device : 0);
        const double card_mb = info.contains("memory_total_bytes") && info["memory_total_bytes"].is_number()
            ? info["memory_total_bytes"].get<double>() / 1.0e6
            : 0.0;
        const double need_mb = tensor_mb + 3.0 * (double)m_nbf * m_nbf * 8.0 / 1.0e6 + 256.0 * 1.048576;
        if (m_gpu_max_memory_mb > 0.0 && tensor_mb > m_gpu_max_memory_mb) {
            // -qm.gpu_max_memory_mb: decided on the host, no tables built
            ok = false;
            why = fmt::format("ERI tensor {:.1f} MB above -qm.gpu_max_memory_mb {:.1f}", tensor_mb, m_gpu_max_memory_mb);
        } else if (card_mb > 0.0 && need_mb > card_mb) {
            ok = false;
            why = fmt::format("ERI tensor {:.1f} MB does not fit the device memory {:.1f} MB (decided before building "
                              "the host tables)", tensor_mb, card_mb);
        } else {
            ok = qmint::buildEriGpuTables(m_gto_basis, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr, tables, why);
            tables.device_mem_limit_mb = m_gpu_max_memory_mb;
        }
        const auto t1 = std::chrono::steady_clock::now();
        if (ok) m_gpu_jk = gpu_plugin::createQmEriJK(backend, tables.view(), m_gpu_device, why);
        if (m_gpu_jk) {
            if (CurcumaLogger::get_verbosity() >= 2) {
                const auto t2 = std::chrono::steady_clock::now();
                const int n = m_gpu_jk->n();
                CurcumaLogger::info(fmt::format(
                    "QM: built 4-centre ERI on {} ({} basis functions, {:.1f} MB on the device) in {:.1f} ms "
                    "(host tables {:.1f} ms; device: {}); J/K on {}",
                    m_gpu_jk->name(), n, (double)n * n * n * n * 8.0 / 1.0e6,
                    std::chrono::duration<double, std::milli>(t2 - t0).count(),
                    std::chrono::duration<double, std::milli>(t1 - t0).count(), m_gpu_jk->stats(), m_gpu_jk->name()));
            }
            // Diagnostic (test_cases/qm_gpu): element-wise device tensor vs the CPU buildERI.
            if (const char* chk = std::getenv("CURCUMA_QM_GPU_ERI_CHECK"); chk && chk[0] == '1')
                checkGpuEri();
            return true;
        }
        m_gpu_eri_failed = true;
        if (!hostTensorAllowed() && gpuDirectAllowed()) {
            // Q-G3: not a CPU fallback -- the SCF goes integral-direct on the device next.
            if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info("QM: no stored device ERI tensor (" + why + "); J/K integral-direct on the device");
        } else {
            curcuma::reportGpuFallback("qm_eri", "device ERI build not possible: " + why);
        }
    }
    // Q-G1: CPU tensor + upload. Not when the host may not hold the tensor (direct SCF then).
    if (!hostTensorAllowed()) return false;
    const qmint::ERITensor& eri = eriActive();
    const auto t0 = std::chrono::steady_clock::now();
    m_gpu_jk = gpu_plugin::createQmJK(backend, eri.data(), eri.n(), m_gpu_device);
    if (!m_gpu_jk) {
        m_gpu_failed = true;
        curcuma::reportGpuFallback("qm_jk", "device upload of the ERI tensor failed (" + backend + ")");
        return false;
    }
    if (CurcumaLogger::get_verbosity() >= 2)
        CurcumaLogger::info(fmt::format("QM: J/K on {} ({} basis functions, ERI uploaded in {:.1f} ms)",
            m_gpu_jk->name(), eri.n(),
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()));
    return true;
}

// Claude Generated (Oct 2026, Q-G2): CURCUMA_QM_GPU_ERI_CHECK=1 downloads the device tensor and
// compares it element by element with the CPU tensor (same screening, same 5d/6d basis).
// Prints one ASCII line that test_cases/qm_gpu/check_qm_gpu_eri.py parses. Diagnostic only:
// it costs a full CPU ERI build and n^4 doubles of host memory.
void QMEngine::checkGpuEri() const
{
    if (!m_gpu_jk) return;
    const int n = m_gpu_jk->n();
    std::vector<double> dev((size_t)n * n * n * n);
    if (!m_gpu_jk->downloadERI(dev.data())) {
        CurcumaLogger::error("QM GPU ERI check: download of the device tensor failed");
        return;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const qmint::ERITensor cpu = qmint::buildERI(m_gto_basis, m_threads, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr);
    const double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    double max_abs = 0.0, max_ref = 0.0;
    size_t nbad = 0, zero_mismatch = 0;
    const double* c = cpu.data();
    for (size_t k = 0; k < dev.size(); ++k) {
        const double d = std::abs(dev[k] - c[k]);
        max_abs = std::max(max_abs, d);
        max_ref = std::max(max_ref, std::abs(c[k]));
        if (d > 1e-12) ++nbad;
        if ((dev[k] == 0.0) != (c[k] == 0.0)) ++zero_mismatch;
    }
    CurcumaLogger::result(fmt::format(
        "QM GPU ERI check: n={} elements={} max|dev-cpu|={:.3e} max|cpu|={:.3e} above_1e-12={} zero_pattern_mismatch={} cpu_build_ms={:.1f}",
        n, dev.size(), max_abs, max_ref, nbad, zero_mismatch, cpu_ms));
}

bool QMEngine::gpuBuildJK(const Matrix& P, Matrix& J, Matrix& K) const
{
    if (!m_gpu_jk) return false;
    const int n = m_gpu_jk->n();
    const Matrix Pc = P;
    J = Matrix::Zero(n, n);
    K = Matrix::Zero(n, n);
    if (!m_gpu_jk->build(Pc.data(), J.data(), K.data())) {
        m_gpu_failed = true;
        m_gpu_jk.reset();
        curcuma::reportGpuFallback("qm_jk", "device J/K build failed");
        return false;
    }
    return true;
}

// Claude Generated (Oct 2026, Q-G3): integral-direct J/K on the device. Used whenever the SCF
// runs integral-direct (useDirectSCF()) with -gpu and -qm.gpu_direct auto|on. The device
// builder recomputes the screened shell quartets per call exactly like qmint::DirectJK (same
// tables, same density-weighted screen), so the incremental-on-dP scheme of runSCF() applies
// unchanged. Any failure: CPU DirectJK, counted as "qm_direct".
bool QMEngine::gpuDirectAllowed() const
{
    static bool warned = false;
    if (!warned && m_gpu_direct != "auto" && m_gpu_direct != "on" && m_gpu_direct != "off" && CurcumaLogger::get_verbosity() >= 1) {
        warned = true;
        CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_direct '{}' (use auto|on|off); using auto", m_gpu_direct));
    }
    return gpuRequested() && m_gpu_direct != "off" && !m_gpu_direct_failed;
}

// J engine (Claude Generated, Dec 2026; -qm.gpu_j_engine): a functional without exact exchange needs no K
bool QMEngine::wantsJEngine(bool report) const
{
    std::string mode = m_gpu_j_engine;
    std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) { return (char)std::tolower(c); });
    if (!isKohnSham() || m_xc.exact_exchange != 0.0 || mode == "off" || mode == "false") return false;
    if (mode == "on" || mode == "true") return true;
    if (report && mode != "auto") CurcumaLogger::warn(fmt::format("QM: unknown -qm.gpu_j_engine '{}' (use auto|on|off); using auto", m_gpu_j_engine));
    return m_gpu == "sycl";
}

void QMEngine::configureJEngine(bool report) const
{
    m_gpu_j_only = false;
    if (wantsJEngine(report)) {
        // FP32 below this bound (Eh per primitive contribution). Its rounding is noise for the SCF: with 1e-7 benzene/pbe needed 28 to
        // 59 iterations instead of 20 at a density threshold of 1e-10, so a strict SCF gets a smaller
        // bound, and so does the tight SCF before a gradient.
        const double fp32_bound = std::min({ 1.0e-7, m_scf_threshold, m_scf_tight_now ? 1.0e-8 : 1.0 });
        std::string jwhy;
        m_gpu_j_only = m_gpu_djk->setCoulombOnly(true, m_gpu_eri_precision == "fp64" ? 0.0 : fp32_bound, jwhy);
        if (report && CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(m_gpu_j_only ? std::string("QM: no exact exchange: Coulomb matrix alone (J engine)")
                                             : "QM: J engine not used (" + jwhy + "), J and K together");
    }
}

bool QMEngine::ensureGpuDirect() const
{
    if (m_gpu_djk) {
        configureJEngine(false);   // the threshold of this SCF may differ
        return true;
    }
    if (!gpuDirectAllowed()) return false;
    const std::string backend = m_gpu;
    if (backend == "none" || !gpu_plugin::available(backend)) {
        m_gpu_direct_failed = true;
        curcuma::reportGpuFallback("qm_direct", "no GPU plugin for -gpu " + m_gpu);
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    qmint::EriGpuTables tables;
    std::string why;
    const bool ok = qmint::buildEriGpuTables(m_gto_basis, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr,
                                             tables, why, /*list_quartets=*/false);
    const auto t1 = std::chrono::steady_clock::now();
    if (ok) m_gpu_djk = gpu_plugin::createQmDirectJK(backend, tables.view(), m_gpu_device, why);
    if (!m_gpu_djk) {
        m_gpu_direct_failed = true;
        curcuma::reportGpuFallback("qm_direct", "device integral-direct J/K not possible: " + why);
        return false;
    }
    if (CurcumaLogger::get_verbosity() >= 2) {
        const int n = m_gpu_djk->n();
        CurcumaLogger::info(fmt::format(
            "QM: integral-direct J/K on {} ({} basis functions; stored tensor would need {:.1f} MB; setup {:.1f} ms, "
            "host tables {:.1f} ms)",
            m_gpu_djk->name(), n, std::pow((double)n, 4) * 8.0 / 1.0e6,
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(),
            std::chrono::duration<double, std::milli>(t1 - t0).count()));
    }
    configureJEngine(true);
    return true;
}

bool QMEngine::gpuDirectBuild(const Matrix& P, Matrix& J, Matrix& K) const
{
    if (!m_gpu_djk) return false;
    const int n = m_gpu_djk->n();
    const Matrix Pc = P;
    J = Matrix::Zero(n, n);
    K = Matrix::Zero(n, n);
    if (!m_gpu_djk->build(Pc.data(), J.data(), K.data())) {
        m_gpu_direct_failed = true;
        m_gpu_djk.reset();
        curcuma::reportGpuFallback("qm_direct", "device integral-direct J/K build failed");
        return false;
    }
    m_direct_quartets += m_gpu_djk->lastQuartets();
    if (!m_gpu_jk_checked) {
        m_gpu_jk_checked = true;
        if (const char* chk = std::getenv("CURCUMA_QM_GPU_JK_CHECK"); chk && chk[0] == '1')
            checkGpuDirectJK(Pc, J, K);
    }
    return true;
}

// Claude Generated (Oct 2026, Q-G3): CURCUMA_QM_GPU_JK_CHECK=1 compares J and K of the FIRST
// device integral-direct build (a full density) with (a) the CPU DirectJK, (b) the stored
// device tensor (Q-G2) if it fits on the card, (c) the stored CPU tensor if the host may hold
// it. One ASCII line, parsed by test_cases/qm_gpu/check_qm_gpu_direct.py. Diagnostic only.
void QMEngine::checkGpuDirectJK(const Matrix& P, const Matrix& J, const Matrix& K) const
{
    auto maxdiff = [](const Matrix& a, const Matrix& b) {
        return (a.rows() == b.rows() && a.cols() == b.cols()) ? (a - b).cwiseAbs().maxCoeff() : -1.0;
    };
    const long dev_q = (long)m_gpu_djk->lastQuartets();
    // (a) CPU integral-direct, same tables and screen
    const auto t0 = std::chrono::steady_clock::now();
    const qmint::DirectJK cpu(m_gto_basis, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr);
    Matrix Jc, Kc;
    const long cpu_q = cpu.build(P, Jc, Kc, m_threads, m_direct_thr_now, m_eri_prim_density);
    const double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    std::string line = fmt::format(
        "QM GPU JK check: n={} quartets_dev={} quartets_cpu={} max|J|={:.3e} max|K|={:.3e} "
        "dJ_cpu_direct={:.3e} dK_cpu_direct={:.3e} cpu_direct_ms={:.1f}",
        J.rows(), dev_q, cpu_q, J.cwiseAbs().maxCoeff(), K.cwiseAbs().maxCoeff(), maxdiff(J, Jc), maxdiff(K, Kc), cpu_ms);
    // (b) stored device tensor
    const std::string backend = m_gpu;
    qmint::EriGpuTables tables;
    std::string why;
    std::unique_ptr<qmint::QMGpuJK> stored;
    if (qmint::buildEriGpuTables(m_gto_basis, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr, tables, why))
        stored = gpu_plugin::createQmEriJK(backend, tables.view(), m_gpu_device, why);
    if (stored) {
        const int n = stored->n();
        Matrix Js = Matrix::Zero(n, n), Ks = Matrix::Zero(n, n);
        if (stored->build(P.data(), Js.data(), Ks.data()))
            line += fmt::format(" dJ_dev_stored={:.3e} dK_dev_stored={:.3e}", maxdiff(J, Js), maxdiff(K, Ks));
        else
            line += " dJ_dev_stored=failed";
    } else {
        line += " dJ_dev_stored=n/a(" + why + ")";
    }
    stored.reset();
    // (c) stored CPU tensor
    if (hostTensorAllowed()) {
        const qmint::ERITensor eri = qmint::buildERI(m_gto_basis, m_threads, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr);
        const Matrix Jh = qmint::buildCoulomb(eri, P, m_threads), Kh = qmint::buildExchange(eri, P, m_threads);
        line += fmt::format(" dJ_cpu_stored={:.3e} dK_cpu_stored={:.3e}", maxdiff(J, Jh), maxdiff(K, Kh));
    } else {
        line += " dJ_cpu_stored=n/a(host limit)";
    }
    CurcumaLogger::result(line);
}

// J(P), K(P) in the active basis: from the stored tensor (device or host), or
// integral-direct (device first with -gpu, Q-G3; shell-pair tables built on the first call
// per geometry).
// Range-separated exchange (GQC-Rxn-3c, Dec 2026): the HF exchange of the functional is
//   a_SR K[1/r] + a_LR K[erf(omega r)/r]     (a_SR = exact_exchange, a_LR = exact_exchange_lr).
// Everything downstream (Fock matrix, energy, SCF loops) multiplies the K it gets by exact_exchange, so K is returned as
//   K' = K[1/r] + (a_LR / a_SR) K[erf(omega r)/r]
// and the existing expressions F -= a_SR/2 K', E -= a_SR/4 Tr(P K') are the range-separated ones. Linear in P, so the
// incremental builds of the direct SCF stay valid. The gradient adds the erf part separately (computeGradient).
void QMEngine::buildJKExact(const Matrix& P, Matrix& J, Matrix& K) const
{
    buildJKExactBase(P, J, K);
    if (isKohnSham() && m_xc.omega > 0.0 && m_xc.exact_exchange_lr != 0.0 && m_xc.exact_exchange != 0.0) {
        Matrix Ke;
        buildKErf(P, Ke);
        K += (m_xc.exact_exchange_lr / m_xc.exact_exchange) * Ke;
    }
}

void QMEngine::buildKErf(const Matrix& P, Matrix& K) const
{
    if (!m_direct_erf.ready()) {
        m_direct_erf = qmint::DirectJK(m_gto_basis, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr, m_xc.omega);
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format("QM: erf-attenuated exchange K[erf({:g} r)/r], integral-direct, CPU", m_xc.omega));
    }
    Matrix Je;
    m_direct_quartets += m_direct_erf.build(P, Je, K, m_threads, m_direct_thr_now, m_eri_prim_density);
}

void QMEngine::buildJKExactBase(const Matrix& P, Matrix& J, Matrix& K) const
{
    if (!useDirectSCF()) {
        if (ensureGpuJK() && gpuBuildJK(P, J, K)) return;
        // re-evaluated: after a device failure the host may not be allowed to hold the tensor
        if (!useDirectSCF()) {
            const qmint::ERITensor& eri = eriActive();
            qmint::buildCoulombExchange(eri, P, J, K, m_threads);  // one tensor pass, bits of the two calls (Nov 2026)
            return;
        }
    }
    if (gpuDirectAllowed() && ensureGpuDirect()) {
        m_gpu_djk->setScreening(m_direct_thr_now >= 0.0 ? m_direct_thr_now : m_eri_screening, m_eri_prim_density);
        m_gpu_djk->setFP32(m_direct_fp32_now);  // Q-G5: FP32 only inside the FP32 phase of the host loop
        if (gpuDirectBuild(P, J, K)) return;
    }
    if (!m_direct.ready()) {
        m_direct = qmint::DirectJK(m_gto_basis, m_eri_screening, m_Q.size() != 0 ? &m_Q : nullptr);
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format(
                "QM: integral-direct J/K ({} basis functions; stored tensor would need {:.1f} MB)",
                m_direct.n(), std::pow((double)m_direct.n(), 4) * 8.0 / 1.0e6));
    }
    m_direct_quartets += m_direct.build(P, J, K, m_threads, m_direct_thr_now, m_eri_prim_density);
}

// =================================================================================
// Generalized eigenproblem via the Lowdin reduce: F C = S C eps
//   F' = X^T F X  (symmetric),  F' C' = C' eps,  C = X C'.
// =================================================================================

bool QMEngine::solveFock(const Matrix& F, Matrix& C, Vector& eps) const
{
    const Eigen::MatrixXd Fcol(F);          // RowMajor -> ColMajor copy
    const Eigen::MatrixXd Xc(m_X);
    const Eigen::MatrixXd Fp = gemmThreaded(gemmThreaded(Xc, true, Fcol, m_threads), false, Xc, m_threads);
    Eigen::VectorXd ev;
    Eigen::MatrixXd evecs;
    if (!curcuma::eigsolver::solveSymmetric(Fp, ev, evecs, m_threads))
        return false;
    eps = ev;                                // ascending orbital energies
    C = gemmThreaded(Xc, false, evecs, m_threads);  // back to the AO basis
    return true;
}

// =================================================================================
// Closed-shell density: P = 2 * sum_{i<n_occ} C_i C_i^T
// =================================================================================

Matrix QMEngine::buildDensity(const Matrix& C, int n_occ) const
{
    // P = 2 C_occ C_occ^T as one (threaded) matrix product; the former sum of n_occ rank-1
    // updates streamed the whole n x n matrix n_occ times (~1 s per call at 2000 functions).
    const Eigen::MatrixXd Co(C.leftCols(n_occ));
    const Eigen::MatrixXd CoT = Co.transpose();
    const Eigen::MatrixXd P = gemmThreaded(CoT, true, CoT, m_threads);
    return P + P.transpose();  // = 2 C_occ C_occ^T, exactly symmetric (blocks may round differently)
}

// =================================================================================
// Lowdin orthonormalizer X = S^{-1/2}
// =================================================================================

void QMEngine::buildOrthonormalizer()
{
    const Eigen::MatrixXd Scol(m_S);         // RowMajor -> ColMajor copy
    Eigen::MatrixXd X;
    if (!lowdinOrthonormalizer(Scol, X)) {
        CurcumaLogger::error("QM SCF: overlap matrix is singular (basis linearly dependent)");
        m_X = Matrix();
        return;
    }
    m_X = X;                                  // store as RowMajor
}

// =================================================================================
// Active-basis ERI (cartesian, or the spherical-5d transform of it)
// =================================================================================

const qmint::ERITensor& QMEngine::eriActive() const
{
    // No d shells / cartesian_d: the cartesian tensor IS the active one -- return
    // it directly instead of keeping a second n^4 copy.
    if (m_Q.size() == 0)
        return cartesianERI();
    if (!m_eri_active_ready) {
        // Spherical: transform every shell quartet as it is computed, so the
        // cartesian tensor (1.7 GB for benzene/def2-SVP) is never formed.
        const auto t0 = std::chrono::steady_clock::now();
        m_eri_active = qmint::buildERI(m_gto_basis, m_threads, m_eri_screening, &m_Q);
        m_eri_active_ready = true;
        if (CurcumaLogger::get_verbosity() >= 2) {
            const int n = m_eri_active.n();
            CurcumaLogger::info(fmt::format(
                "QM: built 4-centre ERI (spherical, {} basis functions, {:.1f} MB) in {:.1f} ms ({} threads)",
                n, (double)n * n * n * n * 8.0 / 1.0e6,
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(),
                m_threads));
        }
    }
    return m_eri_active;
}

// =================================================================================
// Energy components {ET, EV, EJ, Ex, E_elec} for the HF run (Hartree)
// =================================================================================

std::vector<double> QMEngine::energyComponents() const
{
    return { m_et, m_ev, m_ej, m_ex, m_e_elec };
}