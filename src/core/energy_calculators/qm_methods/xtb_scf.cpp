/*
 * <xTB SCF driver — Fock builder, eigensolver, population update>
 * Copyright (C) 2019 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Ported from test_xtb_scf_snapshot.cpp (tblite-validated kernels).
 *
 * Fock matrix assembly:
 *   F = H0 - 0.5 * S * diag(v_ao)  (diagonal expansion of shell potential)
 *
 * For GFN2, multipole contributions are added:
 *   vdp, vqp → F += -0.5 * (vdp contributions via dp_int + vqp contributions via qp_int)
 *
 * Generalized eigenproblem: F C = ε S C  (closed-shell)
 * Mulliken populations: P = 2 * C_occ * C_occ^T
 *
 * Claude Generated. GPL-3.0.
 */

#include <optional>   // std::optional is used unconditionally (llt_blas); outside the _OPENMP block since Nov 23, 2026
#ifdef _OPENMP
#include <omp.h>
#endif

#include <limits>
#include "xtb_native.h"
#include "src/core/units.h"
#include "native_eigensolver.h"
#include "parameters/spin_constants.hpp"
#include "src/core/curcuma_logger.h"

#include <Eigen/Dense>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

// When MKL/BLAS is linked (EIGEN_USE_BLAS is set by CMake via USE_BLAS/USE_MKL,
// see curcuma_eigen_config.h) we call LAPACK's divide-and-conquer symmetric
// eigensolver dsyevd directly. It is several times faster than Eigen's built-in
// QR path for full eigenvector computation, which dominates the SCF on large
// systems. No LAPACKE header is needed — we declare the Fortran symbol. Without
// BLAS, solveEigenStandard() falls back to Eigen's SelfAdjointEigenSolver.
#if defined(EIGEN_USE_BLAS) || defined(USE_BLAS) || defined(USE_MKL)
#  define CURCUMA_XTB_HAVE_LAPACK_SYEVD 1
extern "C" void dsyevd_(const char* jobz, const char* uplo, const int* n,
                        double* a, const int* lda, double* w,
                        double* work, const int* lwork,
                        int* iwork, const int* liwork, int* info);
// Cholesky-based reduction of the generalized problem F C = S C ε. The overlap
// S is constant over the SCF, so we factor it once (Eigen LLT → L, BLAS-backed)
// and per iteration reduce F to standard form with LAPACK dsygst (triangular,
// ~3x fewer flops than the former dense S^{-1/2} double-GEMM), then back-transform
// eigenvectors with one triangular solve (Eigen's triangularView, BLAS dtrsm).
// dsygst is LAPACK and not declared by the BLAS backend; dtrsm/dpotrf WOULD
// collide with the BLAS-backend prototypes, so we route those through Eigen.
extern "C" void dsygst_(const int* itype, const char* uplo, const int* n,
                        double* a, const int* lda, const double* b,
                        const int* ldb, int* info);
// Single-precision counterparts for the opt-in mixed-precision SCF: the early SCF
// iterations (far from convergence) solve the eigenproblem in FP32 (~2x faster), and the
// loop switches back to the FP64 path above once max|dq| drops below the threshold, so the
// converged fixed point — and the energy — are FP64. Claude Generated.
extern "C" void ssygst_(const int* itype, const char* uplo, const int* n,
                        float* a, const int* lda, const float* b,
                        const int* ldb, int* info);
extern "C" void ssyevd_(const char* jobz, const char* uplo, const int* n,
                        float* a, const int* lda, float* w,
                        float* work, const int* lwork,
                        int* iwork, const int* liwork, int* info);
// The three stages of dsyevd, called one by one by the fast_cpu lever "eig" (Nov 27, 2026; default since Nov 30).
extern "C" void dsytrd_(const char* uplo, const int* n, double* a, const int* lda, double* d, double* e,
                        double* tau, double* work, const int* lwork, int* info);
extern "C" void dstedc_(const char* compz, const int* n, double* d, double* e, double* z, const int* ldz,
                        double* work, const int* lwork, int* iwork, const int* liwork, int* info);
extern "C" void dormtr_(const char* side, const char* uplo, const char* trans, const int* m, const int* n,
                        const double* a, const int* lda, const double* tau, double* c, const int* ldc,
                        double* work, const int* lwork, int* info);
#endif

#if defined(CURCUMA_XTB_HAVE_LAPACK_SYEVD) && defined(USE_MKL) && defined(_OPENMP) && defined(__linux__)
#  define CURCUMA_XTB_FAST_EIG 1
#  include <atomic>
#  include <pthread.h>
#  include <sched.h>
#  include <fstream>
#  include <map>
#  include <set>
#  include <string>
#endif

// The whole native xTB Calculation() runs MKL-serial via curcuma::xtb::
// MklSerialScope (declared in xtb_native.h) — MKL's per-call thread team is
// pure overhead for the serial SCF up to at least 231 atoms (measured). The
// canonical C symbol MKL_Set_Num_Threads_Local lives there; nothing extra is
// needed here.

namespace curcuma::xtb {

namespace {
#ifdef CURCUMA_XTB_FAST_EIG
/* ------------------------------------------------------------------ *
 *  fast_cpu lever "eig" (Claude Generated, Nov 27, 2026; default on  *
 *  since Nov 30, 2026, -xtb.fast_cpu false restores dsyevd)          *
 *                                                                    *
 *  dsyevd = dsytrd (Householder tridiagonalisation, half its flops   *
 *  in the memory-bound dsymv) + dstedc (divide and conquer) +        *
 *  dormtr (back-transformation, BLAS3). Offline on peo201 (nao 3222, *
 *  scripts/eig_bench.c in the Skalierung-1.4k folder): dsytrd takes  *
 *  ~360 ms at 8 and at 16 threads spread over both CCDs of a 9950X3D,*
 *  but ~240 ms on the 8 cores of the 96 MB V-cache CCD alone (the    *
 *  83 MB matrix fits there); dstedc/dormtr keep scaling to 16.       *
 *  So dsytrd runs on the physical cores of the largest-L3 domain of  *
 *  the process mask and the other two stages on all eigensolve       *
 *  threads. With at most that many eigensolve threads the unchanged  *
 *  dsyevd runs pinned on the domain (same thread count = same bits). *
 * ------------------------------------------------------------------ */
// Physical cores (one CPU per thread_siblings_list) of the L3 domain with the largest L3 inside the affinity mask
// of the calling thread; empty with fewer than two domains or unreadable sysfs. Read once per process.
const std::vector<int>& largestL3DomainCores()
{
    static const std::vector<int> cores = []() {
        std::vector<int> out;
        cpu_set_t mask;
        if (sched_getaffinity(0, sizeof(mask), &mask) != 0) return out;
        struct Dom { long size_kb = 0; std::vector<int> cpus; };
        std::map<std::string, Dom> doms;
        std::set<std::string> seen_cores;
        for (int c = 0; c < CPU_SETSIZE; ++c) {
            if (!CPU_ISSET(c, &mask)) continue;
            const std::string base = "/sys/devices/system/cpu/cpu" + std::to_string(c) + "/";
            std::ifstream fl(base + "cache/index3/level"), fs(base + "cache/index3/shared_cpu_list"),
                fz(base + "cache/index3/size"), ft(base + "topology/thread_siblings_list");
            int level = 0;
            std::string shared, size, sib;
            if (!(fl >> level) || level != 3 || !(fs >> shared) || !(fz >> size) || !(ft >> sib)) return std::vector<int>();
            if (!seen_cores.insert(sib).second) continue;   // SMT sibling of a core already listed
            Dom& d = doms[shared];
            d.size_kb = std::atol(size.c_str());           // "98304K" -> 98304
            d.cpus.push_back(c);
        }
        if (doms.size() < 2) return out;
        const Dom* best = nullptr;
        for (const auto& kv : doms)
            if (!best || kv.second.size_kb > best->size_kb
                || (kv.second.size_kb == best->size_kb && kv.second.cpus.size() > best->cpus.size()))
                best = &kv.second;
        out = best->cpus;
        return out;
    }();
    return cores;
}

// Process-wide pin slot (Claude Generated, Nov 30, 2026, when eig became a default lever): only one calculation of
// the process pins at a time. A second, concurrent calculation (another std::thread with its own OpenMP team, e.g. a
// GPU batch worker on its CPU fallback) would otherwise be pinned onto the same cores. It gets the same thread counts
// without pinning, so its bits are unchanged (placement does not change MKL's result, cf. lever place); nested scopes
// of the owning thread (lever place + eig) re-pin as before.
std::atomic<bool> g_pin_slot_taken{ false };
thread_local int t_pin_depth = 0;

// RAII: pins the first k OpenMP pool threads one each to cores[0..k) and sets the MKL/OpenMP thread count to k;
// the destructor restores every pool thread's own mask and the thread count. The libgomp pool threads keep their team
// index between consecutive non-nested regions, so the k threads MKL starts inside the scope are the pinned ones.
// Without the pin slot (see g_pin_slot_taken) only the thread count is set.
class L3PinScope {
public:
    L3PinScope(int k, const std::vector<int>& cores, int nmax)
        : m_nmax(std::max(nmax, k)), m_saved(static_cast<size_t>(m_nmax)), m_have(static_cast<size_t>(m_nmax), 0)
    {
        bool expected = false;
        m_pinned = t_pin_depth > 0 || g_pin_slot_taken.compare_exchange_strong(expected, true);
        if (m_pinned) ++t_pin_depth;
        if (!m_pinned) { m_threads.emplace(k); return; }
#pragma omp parallel num_threads(m_nmax)
        {
            const int t = omp_get_thread_num();
            if (pthread_getaffinity_np(pthread_self(), sizeof(cpu_set_t), &m_saved[t]) == 0) {
                m_have[t] = 1;
                if (t < k) {
                    cpu_set_t one;
                    CPU_ZERO(&one);
                    CPU_SET(cores[static_cast<size_t>(t) % cores.size()], &one);
                    pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &one);
                }
            }
        }
        m_threads.emplace(k);
    }
    ~L3PinScope()
    {
        m_threads.reset();
        if (!m_pinned) return;
#pragma omp parallel num_threads(m_nmax)
        {
            const int t = omp_get_thread_num();
            if (m_have[t]) pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &m_saved[t]);
        }
        if (--t_pin_depth == 0) g_pin_slot_taken.store(false);
    }
    L3PinScope(const L3PinScope&) = delete;
    L3PinScope& operator=(const L3PinScope&) = delete;

private:
    bool m_pinned = false;
    int m_nmax;
    std::vector<cpu_set_t> m_saved;
    std::vector<char> m_have;
    std::optional<MklThreadScope> m_threads;
};

// Pins the whole eigensolve (reduction, solve, back-transformation) on the largest-L3 domain when the eigensolve
// thread count fits into it: the thread count is the default one, so the bits are too.
void pinEigensolveIfFits(std::optional<L3PinScope>& pin)
{
    const std::vector<int>& dom = largestL3DomainCores();
    const int nthr = omp_get_max_threads();
    if (dom.size() < 2 || nthr < 2 || nthr > static_cast<int>(dom.size())) return;
    pin.emplace(nthr, dom, nthr);
}

/* ------------------------------------------------------------------ *
 *  fast_cpu lever "place" (Claude Generated, Nov 27, 2026; opt-in)   *
 *  peo201, N = 16: the eigensolve took 0.8 s longer on mask 0-15     *
 *  than on 0-31. Thread sampling (thread_sampler.py, Skalierung-1.4k *
 *  folder): on 0-15 two runnable OpenMP threads shared one CPU in    *
 *  255 of 468 samples (0-31: 5 of 433) and the 16 OpenMP threads had *
 *  3.1x the involuntary context switches; offline (eig_bench, no     *
 *  pool threads) the masks differ by 3 % only. With as many threads  *
 *  as CPUs the scheduler stacks two barrier-synchronised threads on  *
 *  one CPU. The lever pins eigensolve thread t to the t-th CPU of     *
 *  the process mask, one CPU per physical core first, then the SMT    *
 *  siblings. Same thread count, so the same bits as the default.      *
 * ------------------------------------------------------------------ */
const std::vector<int>& maskCpusPhysicalFirst()
{
    static const std::vector<int> cpus = []() {
        std::vector<int> first, second;
        cpu_set_t mask;
        if (sched_getaffinity(0, sizeof(mask), &mask) != 0) return first;
        std::set<std::string> seen_cores;
        for (int c = 0; c < CPU_SETSIZE; ++c) {
            if (!CPU_ISSET(c, &mask)) continue;
            std::ifstream ft("/sys/devices/system/cpu/cpu" + std::to_string(c) + "/topology/thread_siblings_list");
            std::string sib;
            if (!(ft >> sib)) sib = std::to_string(c);
            (seen_cores.insert(sib).second ? first : second).push_back(c);
        }
        first.insert(first.end(), second.begin(), second.end());
        return first;
    }();
    return cpus;
}

void pinEigensolveAllCpus(std::optional<L3PinScope>& pin)
{
    const std::vector<int>& cpus = maskCpusPhysicalFirst();
    const int nthr = omp_get_max_threads();
    if (nthr < 2 || nthr > static_cast<int>(cpus.size())) return;   // more threads than CPUs: nothing to place
    pin.emplace(nthr, cpus, nthr);
}

// The eigensolve of the MKL path with the lever on. A holds the reduced matrix (lower triangle) on entry and the
// eigenvectors on exit, as dsyevd. The split is FP64 only: in the FP32 (ssyevd) iterations of the mixed-precision
// SCF it gave no gain on peo201 (n = 1); those only take the pinned form (pinEigensolveIfFits). Returns false when the lever does not apply (caller runs dsyevd);
// a LAPACK failure returns true with info set.
bool fastEigensolve(Eigen::MatrixXd& A, Eigen::VectorXd& eps, int n, std::vector<double>& work,
                    std::vector<int>& iwork, int& info)
{
    const std::vector<int>& dom = largestL3DomainCores();
    const int nthr = omp_get_max_threads();           // the eigensolve thread count (MklThreadScope of the caller)
    const int ndom = static_cast<int>(dom.size());
    if (ndom < 2 || nthr < 2) return false;
    const char uplo = 'L';
    int lwork = static_cast<int>(work.size()), liwork = static_cast<int>(iwork.size());
    static bool logged = false;
    if (!logged && CurcumaLogger::get_verbosity() >= 3) {
        CurcumaLogger::info_fmt("fast_cpu eig: largest-L3 domain {} cores (first CPU {}), eigensolve threads {}",
                                ndom, dom.front(), nthr);
        logged = true;
    }
    if (nthr <= ndom) return false;                  // pinEigensolveIfFits() already pinned the plain dsyevd
    static thread_local std::vector<double> e, tau, wtrd;
    static thread_local Eigen::MatrixXd Z;
    e.resize(static_cast<size_t>(std::max(1, n - 1)));
    tau.resize(static_cast<size_t>(std::max(1, n - 1)));
    if (Z.rows() != n || Z.cols() != n) Z.resize(n, n);
    int lq = -1;
    double wq = 0.0;
    dsytrd_(&uplo, &n, A.data(), &n, eps.data(), e.data(), tau.data(), &wq, &lq, &info);
    if (info != 0) return true;
    lq = static_cast<int>(wq);
    if (wtrd.size() < static_cast<size_t>(lq)) wtrd.resize(static_cast<size_t>(lq));
    {
        L3PinScope pin(ndom, dom, nthr);
        dsytrd_(&uplo, &n, A.data(), &n, eps.data(), e.data(), tau.data(), wtrd.data(), &lq, &info);
    }
    if (info != 0) return true;
    const char compz = 'I';
    dstedc_(&compz, &n, eps.data(), e.data(), Z.data(), &n, work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) return true;
    const char side = 'L', trans = 'N';
    lq = -1;
    dormtr_(&side, &uplo, &trans, &n, &n, A.data(), &n, tau.data(), Z.data(), &n, &wq, &lq, &info);
    if (info != 0) return true;
    lq = static_cast<int>(wq);
    if (wtrd.size() < static_cast<size_t>(lq)) wtrd.resize(static_cast<size_t>(lq));
    dormtr_(&side, &uplo, &trans, &n, &n, A.data(), &n, tau.data(), Z.data(), &n, wtrd.data(), &lq, &info);
    A.swap(Z);                                         // eigenvectors to A; Z keeps the buffer for the next call
    return true;
}
#endif
// Solve the standard symmetric eigenproblem A·C = C·ε for a symmetric matrix A.
// On success fills `evals` (ascending) and `evecs` (columns = eigenvectors).
// Uses LAPACK dsyevd (divide-and-conquer) when available, else Eigen.
// `A` is taken by value as a column-major buffer LAPACK can overwrite.
[[maybe_unused]] bool solveStandardSymmetric(Eigen::MatrixXd A,
                            Eigen::VectorXd& evals,
                            Eigen::MatrixXd& evecs)
{
    const int n = static_cast<int>(A.rows());
    if (n == 0) return false;
    evals.resize(n);
#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
    // A is Eigen::MatrixXd → column-major contiguous, exactly what LAPACK wants.
    // For a symmetric matrix the triangle choice is immaterial (full matrix set).
    const char jobz = 'V', uplo = 'U';
    int info = 0;
    int lwork = 1 + 6 * n + 2 * n * n;
    int liwork = 3 + 5 * n;
    std::vector<double> work(static_cast<size_t>(lwork));
    std::vector<int>    iwork(static_cast<size_t>(liwork));
    dsyevd_(&jobz, &uplo, &n, A.data(), &n, evals.data(),
            work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) return false;
    evecs = std::move(A);  // dsyevd overwrote A with eigenvectors (column-major)
    return true;
#else
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(A);
    if (es.info() != Eigen::Success) return false;
    evals = es.eigenvalues();
    evecs = es.eigenvectors();
    return true;
#endif
}
} // namespace

/* ------------------------------------------------------------------ *
 *  Expand shell + atom potential to AO-resolved v_ao:                *
 *    v_ao(mu) = v_sh[shell(mu)] + v_at[atom(mu)]                     *
 * ------------------------------------------------------------------ */
static void expand_potential(const BasisMap& basis,
                             const Potential& pot,
                             Eigen::VectorXd& v_ao)
{
    v_ao.resize(basis.nao);
    for (int ao = 0; ao < basis.nao; ++ao) {
        const int sh = basis.ao2sh[ao];
        const int at = basis.ao2at[ao];
        v_ao(ao) = pot.v_sh(sh) + pot.v_at(at);
    }
}

/* ------------------------------------------------------------------ *
 *  Build Fock matrix from H0, S, and the current potential.          *
 *                                                                    *
 *  Isotropic part (tblite scf/potential.f90):                        *
 *    F_μν = H0_μν - 0.5 * S_μν * (v_ao(μ) + v_ao(ν))               *
 *                                                                    *
 *  GFN2 multipole (tblite add_vmp_to_h1):                            *
 *    F_μν -= 0.5 * [dp_int[:,μ,ν]·vdp(atom_ν) + dp_int[:,ν,μ]·vdp(atom_μ)
 *                   + qp_int[:,μ,ν]·vqp(atom_ν) + qp_int[:,ν,μ]·vqp(atom_μ)]
 * ------------------------------------------------------------------ */
Matrix XTB::buildFock(const Matrix& H0,
                       const Matrix& S,
                       const Potential& pot) const
{
    const int nao = m_basis.nao;
    Eigen::VectorXd v_ao;
    expand_potential(m_basis, pot, v_ao);

    Matrix F = H0;
    const bool gfn2_mp = (m_method == MethodType::GFN2 && m_mp_initialized);

    // Parallel over the row AO mu (Claude Generated): each mu writes only row mu of
    // F, so the stripes are independent (disjoint rows, bit-identical to serial).
    // Combines the isotropic shift and the GFN2 multipole Fock contribution
    // (tblite add_vmp_to_h1) into one pass to dispatch the pool only once per build.
    const int n_threads = effectiveIntraThreads(nao);
    parallelStripes(n_threads, [&](int tid, int nth) {
    for (int mu = tid; mu < nao; mu += nth) {
        const int iat = gfn2_mp ? m_basis.ao2at[mu] : 0;
        for (int nu = 0; nu < nao; ++nu) {
            double f = -0.5 * S(mu, nu) * (v_ao(mu) + v_ao(nu));
            if (gfn2_mp) {
                const int jat = m_basis.ao2at[nu];
                double dd = 0.0;
                for (int k = 0; k < 3; ++k)
                    dd += m_dp_int[k](mu, nu) * pot.v_dp(k, jat)
                        + m_dp_int[k](nu, mu) * pot.v_dp(k, iat);
                double qq = 0.0;
                for (int k = 0; k < 6; ++k)
                    qq += m_qp_int[k](mu, nu) * pot.v_qp(k, jat)
                        + m_qp_int[k](nu, mu) * pot.v_qp(k, iat);
                f -= 0.5 * (dd + qq);
            }
            F(mu, nu) += f;
        }
    }
    });  // parallelStripes over mu
    return F;
}

/* ------------------------------------------------------------------ *
 *  reduceToStandardForm() (Claude Generated, Sep 2026)               *
 *                                                                    *
 *  A <- L^-1 A L^-T with the cached lower Cholesky factor L of S.    *
 *  Two equivalent routes, chosen by the thread count because their   *
 *  scaling differs (measured n = 3222 on 36 cores, OpenMP OpenBLAS,  *
 *  CURCUMA_XTB_REDUCE_PROBE=1 reprints this per machine):            *
 *                                                                    *
 *    threads:        1      8     16     36                          *
 *    dsygst      620 ms  195 ms 190 ms 308 ms                        *
 *    2x dtrsm    900 ms  192 ms 123 ms 156 ms                        *
 *                                                                    *
 *  dsygst does half the flops (n^3/3 vs 2 n^3) but threads poorly;   *
 *  the triangular solves are BLAS3 and keep scaling. The two agree   *
 *  to 8e-15 elementwise, so the choice is a rounding-level change.   *
 * ------------------------------------------------------------------ */
int XTB::blasThreadsNow()
{
#ifdef _OPENMP
    return omp_get_max_threads();   // what MklThreadScope set for this eigensolve
#else
    return 1;
#endif
}

void XTB::reduceToStandardForm(Eigen::MatrixXd& A, int n, int threads, bool& ok) const
{
    ensureHostIntegrals(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy
    ok = true;
    // -scf_reduce auto|sygst|trsm, -scf_reduce_threads N (Claude Generated, Sep 2026).
    // 'auto' with the default threshold of 8 is what this function did before.
#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
    // -xtb.fast_cpu lever reduce (Nov 27, 2026; default since Nov 30, 2026): 'auto' keeps dsygst at every thread count (peo201,
    // -threads 16: reduction timer 1354 -> 1216 ms, n = 1; trsm and sygst agree to rounding).
    const bool use_trsm = (m_scf_reduce == "trsm")
        || (m_scf_reduce != "sygst" && !(m_fast_reduce && m_scf_reduce == "auto") && threads >= m_scf_reduce_threads);
#else
    // No LAPACK in this build (dsygst_ is only declared under the BLAS guard
    // above): the triangular-solve route is the only one available.
    // Claude Generated (Sep 2026): fixes the non-BLAS build.
    (void)threads;
    const bool use_trsm = true;
#endif
    if (use_trsm) {
        // A <- L^-1 A, then A <- A L^-T (BLAS dtrsm through Eigen's triangular solve).
        m_X.triangularView<Eigen::Lower>().solveInPlace(A);
        m_X.triangularView<Eigen::Lower>().transpose().template solveInPlace<Eigen::OnTheRight>(A);
        return;
    }
#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
    const char uplo = 'L';
    int itype = 1, info = 0;
    dsygst_(&itype, &uplo, &n, A.data(), &n, m_X.data(), &n, &info);
    ok = (info == 0);
#else
    // Every call site is itself gated on CURCUMA_XTB_HAVE_LAPACK_SYEVD (see solveEigen()),
    // so this branch is unreachable without BLAS/MKL linked; kept buildable without a LAPACK
    // symbol declaration (which is only declared above under the same guard).
    (void)n;
    ok = false;
#endif
}

/* ------------------------------------------------------------------ *
 *  Solve generalized eigenvalue problem: F C = ε S C                 *
 *  using Eigen's GeneralizedSelfAdjointEigenSolver.                  *
 *                                                                    *
 *  Two occupation schemes controlled by m_electronic_temp:           *
 *    temp == 0  → integer closed-shell (2/0 per orbital)             *
 *    temp > 0   → Fermi-Dirac smearing (fractional occupation)       *
 *                                                                    *
 *  Default: 300 K (matches TBLite default).                          *
 * ------------------------------------------------------------------ */
void XTB::buildOrthonormalizer()
{
    ensureHostIntegrals(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy
    const int nao = m_basis.nao;
    if (nao == 0 || m_S.rows() != nao) { m_X.resize(0, 0); return; }

#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
    // Cache the lower Cholesky factor L of the constant overlap, S = L·Lᵀ
    // (Eigen LLT, BLAS-backed, ~nao³/3 flops — far cheaper than the former full
    // eigendecomposition of S). solveEigen() reduces each F to standard form with
    // dsygst and back-transforms eigenvectors with a triangular solve; m_X holds L.
    // CPU stage 2 (Claude Generated, Nov 2026): the factorisation runs on threaded BLAS (the gated intra-thread
    // budget). Thread-scaling fix (Nov 26, 2026): also without a cell; before, the molecular path kept MKL serial here
    // (peo201, nao 3222: 225 ms at every -threads).
    std::optional<MklThreadScope> llt_blas;
    static const bool serial_blas = std::getenv("CURCUMA_PBC_SERIAL_BLAS") != nullptr;   // diagnostic, see xtb_periodic
    // Nov 26, 2026: at most one thread per physical core, as the eigensolve (peo201, -threads 32: 114 ms on 32
    // threads, 66 ms on 16 at -threads 16; n = 3).
    int llt_threads = serial_blas ? 1 : effectiveIntraThreads(m_atomcount);
    if (const int cores = physicalCoreCount(); cores > 0 && llt_threads > cores) llt_threads = cores;
    llt_blas.emplace(llt_threads);
    Eigen::LLT<Matrix> llt(m_S);
    if (llt.info() != Eigen::Success) {
        // S not positive definite (near-linear-dependent basis): fall back to the
        // robust generalized solver by leaving m_X empty.
        if (CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::warn("Overlap Cholesky failed; using generalized eigensolver");
        m_X.resize(0, 0);
        return;
    }
    m_X = llt.matrixL();             // dense lower-triangular L (upper part zero)
#else
    // No LAPACK: X = S^{-1/2} (Löwdin) via one eigendecomposition of the overlap.
    Eigen::SelfAdjointEigenSolver<Matrix> es(m_S);
    if (es.info() != Eigen::Success) { m_X.resize(0, 0); return; }
    const double smin = es.eigenvalues().minCoeff();
    if (smin < 1.0e-8) { m_X.resize(0, 0); return; }
    const Eigen::VectorXd inv_sqrt = es.eigenvalues().cwiseSqrt().cwiseInverse();
    const Matrix Us = es.eigenvectors() * inv_sqrt.asDiagonal();
    m_X.noalias() = Us * es.eigenvectors().transpose();
#endif
}

/* ------------------------------------------------------------------ *
 *  CPU pseudo-diagonalisation (Claude Generated, Oct 2026)           *
 *                                                                    *
 *  Between two SCF iterations the Fock matrix changes little, so the *
 *  previous eigenvectors C (AO basis, C^T S C = I, occupied block   *
 *  first) are already close. One first-order Jacobi rotation between *
 *  the occupied (o) and virtual (v) blocks removes their coupling    *
 *      G = C^T F C,  theta_ai = G_ai / (G_ii - G_aa),                *
 *      C_v <- C_v - C_o theta^T,  C_o <- C_o + C_v(old) theta        *
 *  (Stewart, Csaszar, Pulay, J. Comput. Chem. 3 (1982) 227), and a   *
 *  Cholesky re-orthonormalisation in the S metric restores           *
 *  C^T S C = I:  B = L^T C,  B^T B = R^T R,  C <- C R^-1  (S = L L^T,*
 *  L = m_X). The Cholesky order keeps the occupied span. Only GEMMs  *
 *  and one Cholesky - no tridiagonalisation. The orbital energies    *
 *  are the Rayleigh quotients of the rotated-from vectors; the       *
 *  occupied block comes first, the virtual block is not sorted (the  *
 *  occupation code only needs the occupied columns to lead).         *
 *  Same algorithm as XtbGpuContext::Impl::pseudoRotateOrthonormalise *
 *  (cuda/xtb_gpu_context.cu), here in FP64 on the host.              *
 *  Returns false (m_wfn untouched) when a step is unsafe: open shell,*
 *  odd electron count, small gap, large rotation, failed Cholesky.   *
 *  NOT exact eigenvectors: the SCF loop never accepts convergence on *
 *  such a step and runs full solves for the last iterations.         *
 * ------------------------------------------------------------------ */
bool XTB::pseudoDiagStepCpu(const Matrix& F)
{
    ensureHostIntegrals(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy
    const int n = m_basis.nao;
    if (n < m_pseudo_min_nao || openShell() || m_X.rows() != n || m_wfn.C.rows() != n || m_wfn.C.cols() != n) return false;
    const long nel = std::lround(m_wfn.nocc);
    if (nel % 2 != 0) return false;
    const int no = static_cast<int>(nel / 2), nv = n - no;
    if (no <= 0 || nv <= 0) return false;

    Eigen::MatrixXd C = m_wfn.C;                       // column-major working copy
    // F is symmetric, so the row-major storage of F read as column-major is F itself (no copy).
    const Eigen::Map<const Eigen::MatrixXd> Fm(F.data(), n, n);
    // 1. T = F C, g = diag(C^T F C), G_ov = C_v^T (F C_o).
    const Eigen::MatrixXd T = Fm * C;
    Eigen::VectorXd g(n);
    for (int p = 0; p < n; ++p) g(p) = C.col(p).dot(T.col(p));
    Eigen::MatrixXd theta = C.rightCols(nv).transpose() * T.leftCols(no);   // nv x no

    // 2. Is one rotation safe? The occupied/virtual gap must be large against kT and every angle small.
    const double homo = g.head(no).maxCoeff();
    const double lumo = g.tail(nv).minCoeff();
    const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
    if (!(lumo - homo > std::max(30.0 * kT, 1.0e-3))) return false;
    double max_theta = 0.0;
    for (int i = 0; i < no; ++i)
        for (int a = 0; a < nv; ++a) {
            const double th = theta(a, i) / (g(i) - g(no + a));
            theta(a, i) = th;
            max_theta = std::max(max_theta, std::fabs(th));
        }
    if (!(max_theta < 0.1)) return false;

    // 3. Rotate: C_v -= C_o theta^T (old C_o), then C_o += C_v(old) theta.
    const Eigen::MatrixXd Cv_old = C.rightCols(nv);
    C.rightCols(nv).noalias() -= C.leftCols(no) * theta.transpose();
    C.leftCols(no).noalias() += Cv_old * theta;

    // 4. S-orthonormalise: B = L^T C, M = B^T B = R^T R (R upper), C <- C R^-1.
    const Eigen::MatrixXd B = m_X.triangularView<Eigen::Lower>().transpose() * C;
    Eigen::MatrixXd M = Eigen::MatrixXd::Zero(n, n);
    M.selfadjointView<Eigen::Upper>().rankUpdate(B.transpose());
    Eigen::LLT<Eigen::MatrixXd, Eigen::Upper> llt(M);
    if (llt.info() != Eigen::Success) return false;
    const Eigen::MatrixXd R = llt.matrixU();
    R.triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(C);

    m_wfn.C   = C;                                     // column-major -> row-major copy
    m_wfn.eps = g;
    return true;
}

bool XTB::solveEigen(const Matrix& F, const Matrix& S)
{
    ensureHostIntegrals(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy
    const int nao = m_basis.nao;
    m_wfn.W_valid = false;            // only the purification path supplies W directly

    // PROTOTYPE fragment-wise SCF (Claude Generated): in the masked fragment modes F and S have no inter-fragment
    // blocks, so every fragment is diagonalised on its own (parallel over fragments); occupations are global
    // (same Fermi level / lowest-orbital filling as the dense path), the density is built block by block.
    if (m_fs_blocksolve && !openShell() && static_cast<int>(m_fs_fid_g.size()) == m_atomcount) {
        int nf = 0;
        for (int f : m_fs_fid_g) nf = std::max(nf, f + 1);
        std::vector<std::vector<int>> aos(nf);
        for (int sh = 0; sh < m_basis.nsh; ++sh)
            for (int k = 0; k < m_basis.nao_sh[sh]; ++k)
                aos[m_fs_fid_g[m_basis.sh2at[sh]]].push_back(m_basis.iao_sh[sh] + k);
        std::vector<Eigen::MatrixXd> Cb(nf);
        std::vector<Eigen::VectorXd> eb(nf);
        std::vector<char> okb(nf, 1);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if (nf > 1)
#endif
        for (int f = 0; f < nf; ++f) {
            const int n = static_cast<int>(aos[f].size());
            Eigen::MatrixXd Fb(n, n), Sb(n, n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) { Fb(i, j) = F(aos[f][i], aos[f][j]); Sb(i, j) = S(aos[f][i], aos[f][j]); }
            Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> sol(Fb, Sb);
            if (sol.info() != Eigen::Success) { okb[f] = 0; continue; }
            eb[f] = sol.eigenvalues(); Cb[f] = sol.eigenvectors();
        }
        bool ok = true;
        for (char c : okb) ok = ok && c;
        if (ok) {
            std::vector<std::array<int, 2>> order;   // (fragment, orbital) of the global ascending list
            order.reserve(nao);
            for (int f = 0; f < nf; ++f) for (int j = 0; j < static_cast<int>(eb[f].size()); ++j) order.push_back({ f, j });
            std::stable_sort(order.begin(), order.end(), [&](const auto& a, const auto& b) { return eb[a[0]](a[1]) < eb[b[0]](b[1]); });
            m_wfn.eps.resize(nao);
            for (int r = 0; r < nao; ++r) m_wfn.eps(r) = eb[order[r][0]](order[r][1]);
            Eigen::VectorXd occ = Eigen::VectorXd::Zero(nao);
            // Claude Generated: neutral fragments keep their own electron count (no charge transfer between the
            // separately solved fragments); only if every fragment has an even number of electrons and the
            // fragment sum equals the total. CURCUMA_FRAGGLOBALOCC=1 restores the global filling.
            std::vector<double> nel_f(nf, 0.0);
            bool per_frag = !fragEnv("CURCUMA_FRAGGLOBALOCC") && m_wfn.n0_at.size() == m_atomcount;
            if (per_frag) {
                for (int a = 0; a < m_atomcount; ++a) nel_f[m_fs_fid_g[a]] += m_wfn.n0_at(a);
                double tot = 0.0;
                for (int f = 0; f < nf; ++f) {
                    tot += nel_f[f];
                    if (std::abs(nel_f[f] / 2.0 - std::round(nel_f[f] / 2.0)) > 1e-8) per_frag = false;
                }
                if (std::abs(tot - m_wfn.nocc) > 1e-8) per_frag = false;
            }
            if (per_frag) {
                std::vector<int> rank_of_orb;   // global rank -> occupation, filled per fragment below
                std::vector<std::vector<double>> of(nf);
                for (int f = 0; f < nf; ++f) {
                    const int n = static_cast<int>(eb[f].size());
                    of[f].assign(n, 0.0);
                    if (m_electronic_temp > 0.0) {
                        const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
                        double lo = eb[f].minCoeff() - 1.0, hi = eb[f].maxCoeff() + 1.0;
                        for (int bisect = 0; bisect < 100; ++bisect) {
                            const double mu = 0.5 * (lo + hi);
                            double ns = 0.0;
                            for (int i = 0; i < n; ++i) ns += 2.0 / (1.0 + std::exp(std::min((eb[f](i) - mu) / kT, 500.0)));
                            if (ns > nel_f[f]) hi = mu; else lo = mu;
                            if (hi - lo < 1e-14) break;
                        }
                        const double mu = 0.5 * (lo + hi);
                        for (int i = 0; i < n; ++i) of[f][i] = 2.0 / (1.0 + std::exp(std::min((eb[f](i) - mu) / kT, 500.0)));
                    } else {
                        const int no = static_cast<int>(std::lround(nel_f[f] / 2.0));
                        for (int i = 0; i < no && i < n; ++i) of[f][i] = 2.0;
                    }
                }
                for (int r = 0; r < nao; ++r) occ(r) = of[order[r][0]][order[r][1]];
                // The final step and the gradient take the lowest nocc global orbitals as occupied. If the per-fragment
                // filling is not ordered by energy (HOMO of one fragment above the LUMO of another), use the global filling.
                for (int r = 1; r < nao; ++r)
                    if (occ(r) > occ(r - 1) + 1e-8) { per_frag = false; occ.setZero(); break; }
            }
            if (!per_frag && m_electronic_temp > 0.0) {
                const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
                double mu_lo = m_wfn.eps.minCoeff() - 1.0, mu_hi = m_wfn.eps.maxCoeff() + 1.0;
                for (int bisect = 0; bisect < 100; ++bisect) {
                    const double mu = 0.5 * (mu_lo + mu_hi);
                    double n_sum = 0.0;
                    for (int i = 0; i < nao; ++i) n_sum += 2.0 / (1.0 + std::exp(std::min((m_wfn.eps(i) - mu) / kT, 500.0)));
                    if (n_sum > m_wfn.nocc) mu_hi = mu; else mu_lo = mu;
                    if (mu_hi - mu_lo < 1e-14) break;
                }
                const double mu_f = 0.5 * (mu_lo + mu_hi);
                for (int i = 0; i < nao; ++i) occ(i) = 2.0 / (1.0 + std::exp(std::min((m_wfn.eps(i) - mu_f) / kT, 500.0)));
            } else if (!per_frag) {
                const int nocc = static_cast<int>(std::floor(m_wfn.nocc / 2.0));
                if (nocc < 0 || nocc > nao) return false;
                occ.head(nocc).setConstant(2.0);
            }
            std::vector<Eigen::VectorXd> ob(nf);
            for (int f = 0; f < nf; ++f) ob[f] = Eigen::VectorXd::Zero(eb[f].size());
            m_wfn.C.setZero(nao, nao);
            for (int r = 0; r < nao; ++r) {
                const int f = order[r][0], j = order[r][1];
                ob[f](j) = occ(r);
                for (size_t i = 0; i < aos[f].size(); ++i) m_wfn.C(aos[f][i], r) = Cb[f](i, j);
            }
            m_wfn.P.setZero(nao, nao);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if (nf > 1)
#endif
            for (int f = 0; f < nf; ++f) {
                const Eigen::MatrixXd Pb = Cb[f] * ob[f].asDiagonal() * Cb[f].transpose();
                for (size_t i = 0; i < aos[f].size(); ++i)
                    for (size_t j = 0; j < aos[f].size(); ++j) m_wfn.P(aos[f][i], aos[f][j]) = Pb(i, j);
            }
            m_wfn.focc = occ;
            m_pseudo_c_valid = false;
            return true;
        }
    }

    // Claude Generated (Sep 29, 2026): CURCUMA_DUMP_FS=<file> writes this call's F and S
    // (int nao, double nel, then F and S column-major) and overwrites it on every call, so
    // after the run it holds the last SCF iteration. Input for offline eigensolver-precision
    // experiments (docs/GFN2_GPU_COST_PLAN.md stage 0.2). Zero cost when unset.
    if (const char* dump = std::getenv("CURCUMA_DUMP_FS")) {
        if (std::FILE* f = std::fopen(dump, "wb")) {
            const double nel = m_wfn.nocc;
            std::fwrite(&nao, sizeof(int), 1, f);
            std::fwrite(&nel, sizeof(double), 1, f);
            std::fwrite(F.data(), sizeof(double), static_cast<size_t>(nao) * nao, f);
            std::fwrite(S.data(), sizeof(double), static_cast<size_t>(nao) * nao, f);
            std::fclose(f);
        }
    }

#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
    // Opt-in density-matrix purification (eigensolver="purify"): build the 0 K idempotent
    // density straight from F by trace-correcting TC2 (GEMM/trace only, no eigendecomposition) —
    // the GPU-portable density path. Requires the cached Cholesky L (m_X) and 0 K (integer
    // occupation); finite-T Fermi smearing keeps the eigensolver. No eps/C are produced, so the
    // gradient's energy-weighted density is supplied as W = 2·L⁻ᵀ·(P̃·Ã·P̃)·L⁻¹. Falls back to the
    // eigensolver below if T>0, the overlap is near-singular, or purification fails to converge.
    // Claude Generated.
    if (m_eigensolver == "purify" && m_X.rows() == nao && m_X.cols() == nao) {
        if (m_electronic_temp > 0.0) {
            static bool warned_T = false;
            if (!warned_T && CurcumaLogger::get_verbosity() >= 1) {
                CurcumaLogger::warn("eigensolver=purify is a 0 K density path; set "
                                    "-electronic_temperature 0 to use it. Falling back to the "
                                    "eigensolver for this run.");
                warned_T = true;
            }
        } else {
            const int Nocc = static_cast<int>(std::lround(m_wfn.nocc / 2.0));
            // Ã = L⁻¹·F·L⁻ᵀ (same reduction as the native eigensolver path).
            const Eigen::MatrixXd Yred = m_X.triangularView<Eigen::Lower>().solve(F);
            const Eigen::MatrixXd Atil = m_X.triangularView<Eigen::Lower>().solve(Yred.transpose());
            Eigen::MatrixXd Ptil, Wtil;
            if (curcuma::eigsolver::purifyDensity(Atil, Nocc, Ptil, Wtil)) {
                // Congruence back-transform L⁻ᵀ·M·L⁻¹ (M symmetric) via two triangular solves.
                auto congr = [&](const Eigen::MatrixXd& M) {
                    const Eigen::MatrixXd t =
                        m_X.triangularView<Eigen::Lower>().transpose().solve(M);   // L⁻ᵀ·M
                    return Eigen::MatrixXd(
                        m_X.triangularView<Eigen::Lower>().transpose().solve(t.transpose())); // ·L⁻¹
                };
                m_wfn.P.noalias() = 2.0 * congr(Ptil);    // closed-shell: 2 e⁻ per occupied orbital
                m_wfn.W.noalias() = 2.0 * congr(Wtil);
                m_wfn.W_valid = true;
                return true;
            }
            static bool warned_conv = false;
            if (!warned_conv && CurcumaLogger::get_verbosity() >= 1) {
                CurcumaLogger::warn("Density purification did not converge (gapless?); "
                                    "using the eigensolver for this step.");
                warned_conv = true;
            }
        }
    }
#endif

    // Eigenvalues + eigenvectors of F in the S metric. With the cached
    // orthonormalizer m_X = S^{-1/2} we reduce the generalized problem
    //   F C = S C ε   to the standard one   (X F X) C~ = C~ ε,   C = X C~,
    // which avoids the per-iteration Cholesky/transform of the constant S and
    // lets the fast divide-and-conquer dsyevd do the heavy lifting. The result
    // satisfies Cᵀ S C = I, identical to the generalized solver, so the gradient
    // and CPSCF paths are unaffected.
    if (m_X.rows() == nao && m_X.cols() == nao) {
        // Sub-phase timing for the verbosity>=3 SCF profile (a few steady_clock
        // reads per iteration — negligible vs the ms-scale GEMM/eigensolve work).
        using clk = std::chrono::steady_clock;
        auto ms = [](clk::time_point a, clk::time_point b) {
            return std::chrono::duration<double, std::milli>(b - a).count();
        };

        // External (GPU) eigensolver hook (Claude Generated, GPU port): delegate
        // the generalized eigenproblem (F, S=L·Lᵀ)→(C, eps) to the device using the
        // cached lower Cholesky factor L (m_X). On success the shared density build
        // below runs unchanged; on failure (or when unset) the CPU path runs.
        bool external_done = false;
        if (m_external_eigensolver) {
            const auto tge0 = clk::now();
            external_done = m_external_eigensolver(F, m_X, m_wfn.C, m_wfn.eps);
            if (external_done) m_t_diag += ms(tge0, clk::now());
        }
        // Oct 2026: opt-in pseudo-diagonalisation step instead of the eigensolve (see pseudoDiagStepCpu()).
        bool pseudo_done = false;
        m_pseudo_used = false;
        if (!external_done && m_pseudo_cpu && m_eig_pseudo && m_pseudo_c_valid
            && m_pseudo_consecutive < m_pseudo_max_steps
            && m_eigensolver != "native" && m_eigensolver != "dnc" && m_eigensolver != "lobpcg") {
            const auto tp0 = clk::now();
            pseudo_done = pseudoDiagStepCpu(F);
            if (pseudo_done) { ++m_pseudo_taken; ++m_pseudo_consecutive; m_pseudo_used = true; m_t_diag += ms(tp0, clk::now()); }
            else ++m_pseudo_rejected;
        }
        if (!external_done && !pseudo_done) {
#ifdef CURCUMA_XTB_FAST_EIG
        // -xtb.fast_cpu lever eig (Nov 27, 2026; default since Nov 30, 2026): with at most as many eigensolve threads as the largest-L3
        // domain has cores, the whole eigensolve below runs pinned there (same bits); above, fastEigensolve() pins
        // only dsytrd. Released at the end of this block.
        std::optional<L3PinScope> eig_pin;
        if (m_fast_eig) pinEigensolveIfFits(eig_pin);
        // -xtb.fast_cpu lever place (opt-in, Nov 27, 2026): one eigensolve thread per CPU of the mask, physical cores
        // first; with eig the dsytrd split of fastEigensolve() re-pins its first threads inside this scope.
        if (m_fast_place && !eig_pin) pinEigensolveAllCpus(eig_pin);
#endif
#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
        // m_X holds the lower Cholesky factor L of S (S = L·Lᵀ). Reduce F to the
        // standard problem  Ftil = L⁻¹·F·L⁻ᵀ  (dsygst, itype=1, lower), solve it
        // (dsyevd), then back-transform the eigenvectors  C = L⁻ᵀ·C~  by solving
        // Lᵀ·C = C~ (dtrsm). All three steps use the triangular L, so this costs
        // ~2·nao³ versus the ~6·nao³ of the former dense S^{-1/2} double-GEMM.
        const int n = nao;
        const char uplo = 'L';
        int info = 0;
        const bool use_native = (m_eigensolver == "native" || m_eigensolver == "dnc");
        const bool use_lobpcg = (m_eigensolver == "lobpcg");
        const auto te0 = clk::now();
        Eigen::MatrixXd A(n, n);                 // holds the standard-form matrix, then its eigenvectors
        Eigen::VectorXd eps(n);

        // Seeded block LOBPCG (opt-in, EXPERIMENTAL): solve only the lowest nocc(+margin)
        // eigenpairs of Ã = L⁻¹·F·L⁻ᵀ, recycled from the previous SCF iteration's subspace
        // (m_eig_seed). GEMM-based / GPU-portable, BUT a net-loss vs dsyevd on a dense GFN basis at
        // ~50% occupancy (the ~3·nocc Rayleigh-Ritz subspace > one dsyevd) — see the eigensolver
        // PARAM help. The kb computed eigenvectors fill the lowest columns of A; virtuals beyond kb
        // are sentinels (occ ≈ 0), so HOMO and the buffer LUMOs are real but higher virtuals are
        // absent (no mulliken-CPSCF in this mode). Falls back to dsyevd on non-convergence. The
        // default eeq-D4 gradient uses only occupied W, so it is unaffected. Claude Generated.
        bool lobpcg_done = false;
        if (use_lobpcg) {
            const Eigen::MatrixXd Yl   = m_X.triangularView<Eigen::Lower>().solve(F);
            const Eigen::MatrixXd Atil = m_X.triangularView<Eigen::Lower>().solve(Yl.transpose());
            const auto te1 = clk::now();
            const int npair = static_cast<int>(std::lround(m_wfn.nocc / 2.0));   // doubly-occupied
            const int guard = std::max(8, n / 16);
            const int kb    = std::min(n, npair + guard);
            const int nconv = std::min(kb, npair + 2);     // occupied + HOMO/LUMO margin must be tight
            Eigen::VectorXd evk;
            if (npair > 0 && kb >= 1
                && curcuma::eigsolver::lobpcgLowest(Atil, kb, m_eig_seed, evk, 50, 1e-8, nconv)) {
                A.setZero();
                A.leftCols(kb) = m_eig_seed;               // standard-basis lowest-kb eigenvectors
                eps.setConstant(1.0e3);                    // sentinel virtuals beyond kb (occ ≈ 0)
                eps.head(kb) = evk;
                lobpcg_done = true;
                const auto te2 = clk::now();
                m_t_xfx  += ms(te0, te1);                  // reduce (triangular solves)
                m_t_diag += ms(te1, te2);                  // LOBPCG
            } else {
                m_eig_seed.resize(0, 0);                   // drop a bad seed before the dense fallback
            }
        }

        if (!lobpcg_done && use_native) {
            // Native path (no LAPACK eigensolve): reduce A = L⁻¹·F·L⁻ᵀ with Eigen
            // triangular solves (BLAS dtrsm), then diagonalise with our own self-contained
            // solver. Y = L⁻¹·F; A = L⁻¹·Yᵀ = L⁻¹·F·L⁻ᵀ (F symmetric). Claude Generated.
            ++m_eig_calls_native;
            const Eigen::MatrixXd Y = m_X.triangularView<Eigen::Lower>().solve(F);
            A = m_X.triangularView<Eigen::Lower>().solve(Y.transpose());
            const auto te1 = clk::now();
            Eigen::MatrixXd Cstd;
            // Parallelise the D&C's independent subtrees on the gated intra-thread budget
            // (serial under molecule-level parallelism / for small bases).
            if (!curcuma::eigsolver::solveSymmetric(A, eps, Cstd, effectiveIntraThreads(n)))
                return false;
            A = std::move(Cstd);                 // standard-problem eigenvectors
            const auto te2 = clk::now();
            m_t_xfx  += ms(te0, te1);            // reduce (triangular solves)
            m_t_diag += ms(te1, te2);            // native eigensolve
        } else if (!lobpcg_done && m_eig_fp32 && !use_lobpcg) {
            // Mixed-precision iteration (opt-in): the REDUCTION stays FP64 (dsygst) and only the
            // divide-and-conquer eigensolve runs in FP32 (ssyevd). Reducing in FP32 as well
            // (ssygst) was measured 12x SLOWER than FP64 with the OpenMP OpenBLAS build used
            // here - its single-precision triangular kernels are not optimised: n = 3222,
            // 8 threads, ssygst 2430 ms vs dsygst 193 ms, strsm-pair 2558 vs dtrsm-pair 203 ms
            // (CURCUMA_XTB_REDUCE_PROBE=1 prints this on any machine). ssyevd, in contrast, is
            // the faster one (polymer: 0.92 vs 1.35 s per iteration), so the split pays.
            // The FP64 back-transform below runs on the FP32-quality eigenvectors; the SCF
            // reverts to the FP64 branch once max|dq| < scf_fp32_threshold, so the converged
            // fixed point - and the energy - is FP64. Claude Generated.
            ++m_eig_calls_fp32;
            A = F;                               // row-major Matrix -> column-major (transpose copy)
            const auto te0b = clk::now();
            bool red_ok = true;
            reduceToStandardForm(A, n, blasThreadsNow(), red_ok);
            if (!red_ok) return false;
            Eigen::MatrixXf Af = A.cast<float>();
            const auto te1 = clk::now();
            m_t_xfx_copy += ms(te0, te0b);
            int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n;
            // Persistent scratch (Claude Generated, Sep 2026): the ~2·nao² work
            // array was allocated (and zero-filled) on every SCF iteration.
            if (m_lapack_work_f.size() < static_cast<size_t>(lwork)) m_lapack_work_f.resize(lwork);
            if (m_lapack_iwork.size()  < static_cast<size_t>(liwork)) m_lapack_iwork.resize(liwork);
            Eigen::VectorXf epsf(n);
            const char jobz = 'V';
            // fast_cpu eig: only the pinned form of pinEigensolveIfFits(); the dsytrd split of the FP64 branch was
            // measured without gain for these FP32 iterations on peo201 (dsyevd+ssyevd timer 3571 -> 3654 ms at
            // -threads 16, n = 1; Nov 27, 2026).
            ssyevd_(&jobz, &uplo, &n, Af.data(), &n, epsf.data(),
                    m_lapack_work_f.data(), &lwork, m_lapack_iwork.data(), &liwork, &info);
            if (info != 0) return false;
            const auto te2 = clk::now();
            A   = Af.cast<double>();             // standard-form eigenvectors → FP64 back-transform
            eps = epsf.cast<double>();
            m_t_xfx  += ms(te0, te1);            // reduce (dsygst) + cast to FP32
            m_t_diag += ms(te1, te2);            // ssyevd
        } else if (!lobpcg_done) {
            // MKL path (default, and the LOBPCG dense fallback): reduce F to standard form
            // (dsygst, in-place lower triangle) then solve with the divide-and-conquer dsyevd.
            // Claude Generated (Sep 2026): CURCUMA_XTB_REDUCE_PROBE=1 times the reduction in this
            // process once (dsygst at 1/8/all OMP threads and the equivalent pair of dtrsm calls),
            // to tell a slow LAPACK path apart from a starved BLAS thread pool.
            if (std::getenv("CURCUMA_XTB_REDUCE_PROBE") && m_t_xfx_copy == 0.0) {
                Eigen::MatrixXd P0 = F, Lc = m_X;
                const int itype_p = 1;
                int info_p = 0;
#ifdef _OPENMP
                const int omp_now = omp_get_max_threads();
                const int hw = omp_get_num_procs();
#else
                const int omp_now = 1, hw = 1;
#endif
                for (int nt : { 0, 1, 8, hw }) {   // 0 = leave the thread count untouched
#ifdef _OPENMP
                    if (nt > 0) omp_set_num_threads(nt);
#endif
                    Eigen::MatrixXd Ap = P0;
                    const auto p0 = clk::now();
                    dsygst_(&itype_p, &uplo, &n, Ap.data(), &n, Lc.data(), &n, &info_p);
                    const double t_sygst = ms(p0, clk::now());
                    Eigen::MatrixXd Bp = P0;
                    const auto p1 = clk::now();
                    Lc.triangularView<Eigen::Lower>().solveInPlace(Bp);
                    Lc.triangularView<Eigen::Lower>().transpose().template solveInPlace<Eigen::OnTheRight>(Bp);
                    const double t_trsm = ms(p1, clk::now());
                    // FP32 equivalents (the mixed-precision branch uses ssygst).
                    Eigen::MatrixXf Afp = P0.cast<float>(), Lfp = Lc.cast<float>();
                    const auto p2 = clk::now();
                    ssygst_(&itype_p, &uplo, &n, Afp.data(), &n, Lfp.data(), &n, &info_p);
                    const double t_ssygst = ms(p2, clk::now());
                    Eigen::MatrixXf Bfp = P0.cast<float>();
                    const auto p3 = clk::now();
                    Lfp.triangularView<Eigen::Lower>().solveInPlace(Bfp);
                    Lfp.triangularView<Eigen::Lower>().transpose().template solveInPlace<Eigen::OnTheRight>(Bfp);
                    const double t_strsm = ms(p3, clk::now());
                    CurcumaLogger::info_fmt("reduce probe n={} omp={}: dsygst {:.1f} / 2x dtrsm {:.1f} / "
                                            "ssygst {:.1f} / 2x strsm {:.1f} ms",
                                            n, nt, t_sygst, t_trsm, t_ssygst, t_strsm);
                }
#ifdef _OPENMP
                omp_set_num_threads(omp_now);
#endif
            }
            ++m_eig_calls_lapack;
            A = F;                               // row-major Matrix -> column-major (transpose copy)
            const auto te0b = clk::now();
            bool red_ok = true;
            reduceToStandardForm(A, n, blasThreadsNow(), red_ok);
            if (!red_ok) return false;
            const auto te1 = clk::now();
            m_t_xfx_copy += ms(te0, te0b);
#ifdef _OPENMP
            m_blas_threads = omp_get_max_threads();
#endif
            int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n;
            // Persistent scratch (Claude Generated, Sep 2026): for nao=4000 the
            // work array is 256 MB; allocating + zero-filling it per iteration
            // cost more than the reduction step itself. Bit-identical.
            if (m_lapack_work.size()  < static_cast<size_t>(lwork))  m_lapack_work.resize(lwork);
            if (m_lapack_iwork.size() < static_cast<size_t>(liwork)) m_lapack_iwork.resize(liwork);
            const char jobz = 'V';
            bool fast_done = false;
#ifdef CURCUMA_XTB_FAST_EIG
            // -xtb.fast_cpu lever eig (default since Nov 30, 2026): see fastEigensolve() above.
            if (m_fast_eig)
                fast_done = fastEigensolve(A, eps, n, m_lapack_work, m_lapack_iwork, info);
#endif
            if (!fast_done)
                dsyevd_(&jobz, &uplo, &n, A.data(), &n, eps.data(),
                        m_lapack_work.data(), &lwork, m_lapack_iwork.data(), &liwork, &info);
            if (info != 0) return false;
            const auto te2 = clk::now();
            m_t_xfx  += ms(te0, te1);            // reduce (dsygst)
            m_t_diag += ms(te1, te2);            // dsyevd
        }
        // Back-transform C = L⁻ᵀ·C~  ⇔ solve Lᵀ·C = C~ (Eigen triangular solve → BLAS dtrsm).
        const auto te2b = clk::now();
        m_X.triangularView<Eigen::Lower>().transpose().solveInPlace(A);
        const auto te3 = clk::now();
        m_wfn.eps = std::move(eps);
        m_wfn.C   = std::move(A);               // A now holds the generalized eigenvectors
        m_t_back += ms(te2b, te3);              // back-transform (dtrsm)
#else
        const auto te0 = clk::now();
        Eigen::MatrixXd Ftil = m_X * F * m_X;   // X = S^{-1/2}: Xᵀ F X (dense GEMMs)
        const auto te1 = clk::now();
        Eigen::VectorXd eps;
        Eigen::MatrixXd Ctil;
        if (!solveStandardSymmetric(std::move(Ftil), eps, Ctil)) return false;
        const auto te2 = clk::now();
        m_wfn.eps = eps;
        m_wfn.C.noalias() = m_X * Ctil;         // back-transform C = X C~
        const auto te3 = clk::now();
        m_t_xfx += ms(te0, te1);
        m_t_diag += ms(te1, te2);
        m_t_back += ms(te2, te3);
#endif
        } // end CPU eigensolve (skipped when the external GPU solver handled it)
    } else {
        // Fallback: generalized solver (m_X unavailable / near-singular overlap).
        Eigen::GeneralizedSelfAdjointEigenSolver<Matrix> solver(F, S);
        if (solver.info() != Eigen::Success) return false;
        m_wfn.eps = solver.eigenvalues();
        m_wfn.C   = solver.eigenvectors();
    }

    m_pseudo_c_valid = true;                    // m_wfn.C now holds this SCF's eigenvectors
    if (!m_pseudo_used) m_pseudo_consecutive = 0;
    const auto t_dens0 = std::chrono::steady_clock::now();
    if (openShell()) {
        // Open shell: one set of orbitals, two Fermi fillings, summed occupations —
        // tblite's nspin == 1 branch (src/tblite/scf/iterator.f90:309-323). This is the
        // restricted-open / fractional-occupation treatment that `xtb --uhf` uses for
        // GFN1 and GFN2; it is NOT a UHF with two Fock matrices. Claude Generated
        // (Sep 2026). The closed-shell branches below are untouched and stay
        // bit-identical.
        Eigen::VectorXd occ_a, occ_b;
        double s_a = 0.0, s_b = 0.0;
        const double kT_uhf = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
        fermiFillingChannel(m_wfn.eps, m_nalpha, kT_uhf, occ_a, s_a);
        fermiFillingChannel(m_wfn.eps, m_nbeta, kT_uhf, occ_b, s_b);
        Eigen::VectorXd occ = occ_a + occ_b;
        m_ts_uhf = s_a + s_b;
        int ncol = 0;
        for (int i = 0; i < nao; ++i)
            if (occ(i) > 1.0e-12) ncol = i + 1;
        if (ncol == 0) return false;
        const auto Cocc = m_wfn.C.leftCols(ncol);
        const Matrix Cw = Cocc * occ.head(ncol).asDiagonal();
        m_wfn.P.noalias() = Cw * Cocc.transpose();
        m_wfn.focc = occ;
    } else if (m_electronic_temp > 0.0) {
        // Fermi-Dirac smearing: bisect for Fermi level, build fractional-occupation density
        const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;  // K → Hartree
        const double n_elec = m_wfn.nocc;

        double mu_lo = m_wfn.eps.minCoeff() - 1.0;
        double mu_hi = m_wfn.eps.maxCoeff() + 1.0;
        for (int bisect = 0; bisect < 100; ++bisect) {
            const double mu = 0.5 * (mu_lo + mu_hi);
            double n_sum = 0.0;
            for (int i = 0; i < nao; ++i) {
                const double x = (m_wfn.eps(i) - mu) / kT;
                n_sum += 2.0 / (1.0 + std::exp(std::min(x, 500.0)));
            }
            if (n_sum > n_elec) mu_hi = mu;
            else                mu_lo = mu;
            if (mu_hi - mu_lo < 1e-14) break;
        }
        const double mu_f = 0.5 * (mu_lo + mu_hi);

        // Fractional occupations, then P = C·diag(occ)·Cᵀ as a single weighted GEMM
        // (replaces the per-orbital rank-1 accumulation). Eigenvalues are ascending,
        // so occupations are descending: only the leading `ncol` columns carry a
        // non-negligible weight. Restricting the GEMM to leftCols(ncol) cuts it from
        // nao³ to nao²·ncol (ncol ≈ nocc); the dropped columns weigh < 1e-12.
        Eigen::VectorXd occ(nao);
        int ncol = 0;
        for (int i = 0; i < nao; ++i) {
            const double x = (m_wfn.eps(i) - mu_f) / kT;
            occ(i) = 2.0 / (1.0 + std::exp(std::min(x, 500.0)));
            if (occ(i) > 1.0e-12) ncol = i + 1;
        }
        const auto Cocc = m_wfn.C.leftCols(ncol);
        const Matrix Cw = Cocc * occ.head(ncol).asDiagonal();
        m_wfn.P.noalias() = Cw * Cocc.transpose();
        // X-G3: keep the fractional occupations so the gradient builds an
        // occupation-consistent energy-weighted density W (matches this P).
        m_wfn.focc = occ;
    } else {
        // Integer occupation: closed-shell, 2 electrons per occupied orbital
        const int nocc = static_cast<int>(std::floor(m_wfn.nocc / 2.0));
        if (nocc < 0 || nocc > nao) return false;
        m_wfn.P.noalias() =
            2.0 * m_wfn.C.leftCols(nocc) * m_wfn.C.leftCols(nocc).transpose();
        // X-G3: integer occupations {2,…,2,0,…} for the gradient's W build.
        m_wfn.focc = Eigen::VectorXd::Zero(nao);
        m_wfn.focc.head(nocc).setConstant(2.0);
    }
    m_t_dens += std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t_dens0).count();

    return true;
}

/* ================================================================== *
 *  Spin polarisation (spin_polarization)  -  Claude Generated, Nov 2026 *
 *                                                                    *
 *  Port of tblite's spin_polarization container (src/tblite/spin.f90) *
 *  with nspin = 2 (src/tblite/scf/iterator.f90). Notation:            *
 *    m_l  = alpha - beta Mulliken population of shell l on atom A:    *
 *           m_l = sum_{mu in l, nu} (Pa - Pb)_{mu nu} S_{nu mu}       *
 *    W^A_{ll'} = spin_constants[Z_A][lidx(ang_l, ang_l')] * scale     *
 *           (all shell pairs of ONE atom, also l != l' and equal l)   *
 *    E_spin = 1/2 sum_A sum_{l,l' on A} W^A_{ll'} m_l m_l'    (W < 0) *
 *    u_l    = dE_spin/dm_l = sum_{l'} W_{ll'} m_l'                    *
 *    F^sigma_{mu nu} = F_{mu nu} + sigma * 1/2 S_{mu nu} (u_mu + u_nu)*
 *           sigma = +1 (alpha), -1 (beta); F = buildFock() (charge    *
 *           part, identical for both spins).                          *
 *  Because dE/dn^alpha_l = +u_l and dE/dn^beta_l = -u_l, the sign of  *
 *  the shift is opposite to the charge part -1/2 S (v_mu + v_nu).     *
 *  Gradient (xtb_gradient.cpp): no derivative of W; W_energy uses     *
 *  both orbital sets and the Mulliken Pulay term gets + Pm (u_a+u_b). *
 * ================================================================== */

/** @brief Spin constant W_{ll'} of element z for shells with angular momenta l_a, l_b [Eh] (times scale). */
double XTB::spinConstant(int z, int l_a, int l_b) const
{
    if (z < 1 || z > spin_params::max_elem || l_a < 0 || l_a > 2 || l_b < 0 || l_b > 2)
        return 0.0;
    return m_spin_pol_scale * spin_params::spin_constants[z - 1][spin_params::lidx[l_a][l_b]];
}

/** @brief u_l = sum_{l' on atom(l)} W_{ll'} m_{l'} for every shell (index by ang_sh, not by shell position). */
void XTB::spinPotential(const Vector& m_sh, Vector& u_sh) const
{
    const int nat = m_atomcount;
    u_sh = Vector::Zero(m_basis.nsh);
    for (int iat = 0; iat < nat; ++iat) {
        const int z = m_basis.z[iat];
        const int i0 = m_basis.ish_at[iat];
        const int n  = m_basis.nsh_at[iat];
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b)
                u_sh(i0 + a) += spinConstant(z, m_basis.ang_sh[i0 + a], m_basis.ang_sh[i0 + b]) * m_sh(i0 + b);
    }
}

/** @brief E_spin = 1/2 sum_l m_l u_l (0 unless the shell magnetisation of m_wfn exists). */
double XTB::energySpin() const
{
    if (!spinPolActive() || m_wfn.m_sh.size() != m_basis.nsh) return 0.0;
    Vector u;
    spinPotential(m_wfn.m_sh, u);
    return 0.5 * m_wfn.m_sh.dot(u);
}

/** @brief Spin Fock matrices F^{alpha,beta} = F +- 1/2 S (u_mu + u_nu); F is the charge Fock matrix. */
void XTB::buildSpinFocks(const Matrix& F, const Matrix& S, const Vector& u_sh, Matrix& Fa, Matrix& Fb) const
{
    const int nao = m_basis.nao;
    Vector u_ao(nao);
    for (int mu = 0; mu < nao; ++mu) u_ao(mu) = u_sh(m_basis.ao2sh[mu]);
    Fa.resize(nao, nao);
    Fb.resize(nao, nao);
    for (int mu = 0; mu < nao; ++mu)
        for (int nu = 0; nu < nao; ++nu) {
            const double ds = 0.5 * S(mu, nu) * (u_ao(mu) + u_ao(nu));
            Fa(mu, nu) = F(mu, nu) + ds;
            Fb(mu, nu) = F(mu, nu) - ds;
        }
}

/**
 * @brief Generalised symmetric eigenproblem F C = S C eps in FP64 (CPU), eps ascending, C^T S C = 1.
 *
 * Same reduction as solveEigen() (Cholesky factor L of S in m_X, A = L^-1 F L^-T, dsyevd, C = L^-T C~);
 * without LAPACK or without m_X the Eigen generalised solver is used. No GPU hook, no pseudo-diagonalisation.
 */
bool XTB::diagonalizeFock(const Matrix& F, const Matrix& S, Matrix& C, Vector& eps) const
{
    ensureHostIntegrals(__func__);
    const int n = m_basis.nao;
#ifdef CURCUMA_XTB_HAVE_LAPACK_SYEVD
    if (m_X.rows() == n && m_X.cols() == n) {
        Eigen::MatrixXd A = F;                  // row-major Matrix -> column-major (transpose copy, F symmetric)
        bool red_ok = true;
        reduceToStandardForm(A, n, blasThreadsNow(), red_ok);
        if (!red_ok) return false;
        Eigen::VectorXd e(n);
        int lwork = 1 + 6 * n + 2 * n * n, liwork = 3 + 5 * n, info = 0;
        std::vector<double> work(lwork);
        std::vector<int> iwork(liwork);
        const char jobz = 'V', uplo = 'L';
        dsyevd_(&jobz, &uplo, &n, A.data(), &n, e.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        if (info != 0) return false;
        m_X.triangularView<Eigen::Lower>().transpose().solveInPlace(A);
        eps = std::move(e);
        C = A;
        return true;
    }
#endif
    Eigen::GeneralizedSelfAdjointEigenSolver<Matrix> solver(F, S);
    if (solver.info() != Eigen::Success) return false;
    eps = solver.eigenvalues();
    C = solver.eigenvectors();
    return true;
}

/**
 * @brief Eigensolve of the alpha and beta Fock matrix (spin polarisation).
 *
 * Each channel gets its own orbitals C^s, eps^s and its own Fermi filling f^s in [0,1] with n_alpha/n_beta
 * electrons (fermiFillingChannel, tblite get_fermi_filling). Outputs in m_wfn:
 *   P  = Pa + Pb  (all existing consumers of the total density stay valid), Pm = Pa - Pb,
 *   W  = sum_s sum_i f^s_i eps^s_i C^s_i C^s_i^T (energy-weighted density of both spins, W_valid = true),
 *   C, eps = alpha set (HOMO/LUMO printout only), focc = fa + fb (diagnostic), m_ts_uhf = -T*S of both channels.
 */
bool XTB::solveEigenUhf(const Matrix& Fa, const Matrix& Fb, const Matrix& S)
{
    const int nao = m_basis.nao;
    m_wfn.W_valid = false;
    m_eig_fp32 = false;            // two FP64 eigensolves; mixed precision and pseudo-diagonalisation are not used
    m_pseudo_used = false;
    m_pseudo_c_valid = false;
    m_pseudo_consecutive = 0;

    const auto t0 = std::chrono::steady_clock::now();
    Matrix Ca, Cb;
    Vector ea, eb;
    if (!diagonalizeFock(Fa, S, Ca, ea) || !diagonalizeFock(Fb, S, Cb, eb)) return false;
    m_t_diag += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    const double kT = m_electronic_temp * 3.166808e-6;   // K -> Eh, same constant as solveEigen
    Eigen::VectorXd fa, fb;
    double s_a = 0.0, s_b = 0.0;
    fermiFillingChannel(ea, m_nalpha, kT, fa, s_a);
    fermiFillingChannel(eb, m_nbeta,  kT, fb, s_b);
    m_ts_uhf = s_a + s_b;

    auto channel = [&](const Matrix& C, const Vector& e, const Vector& f, Matrix& P, Matrix& Wc) {
        int ncol = 0;
        for (int i = 0; i < nao; ++i)
            if (f(i) > 1.0e-12) ncol = i + 1;
        if (ncol == 0) {
            P = Matrix::Zero(nao, nao);
            Wc = Matrix::Zero(nao, nao);
            return;
        }
        const auto Cocc = C.leftCols(ncol);
        const Matrix Cw = Cocc * f.head(ncol).asDiagonal();
        P.noalias() = Cw * Cocc.transpose();
        const Eigen::VectorXd fe = (f.head(ncol).array() * e.head(ncol).array()).matrix();
        const Matrix Cwe = Cocc * fe.asDiagonal();
        Wc.noalias() = Cwe * Cocc.transpose();
    };
    Matrix Pa, Pb, Wa, Wb;
    channel(Ca, ea, fa, Pa, Wa);
    channel(Cb, eb, fb, Pb, Wb);

    m_wfn.P  = Pa + Pb;
    m_wfn.Pm = Pa - Pb;
    m_wfn.W  = Wa + Wb;
    m_wfn.W_valid = true;
    m_wfn.C   = std::move(Ca);
    m_wfn.eps = std::move(ea);
    m_wfn.focc = fa + fb;
    return true;
}

/**
 * @brief Energy-weighted density of both spins after the CUDA spin-polarised SCF (Claude Generated, Nov 2026).
 *
 * The device loop keeps W on the device (XtbGpuContext::spinWeightedDensity); this host copy is built only
 * when the host gradient runs instead (device gradient unavailable or failed). Same sum as solveEigenUhf.
 */
void XTB::spinHostEnergyWeightedDensity()
{
    const int nao = m_basis.nao;
    m_wfn.W_valid = false;
    if (m_wfn.C.rows() != nao || m_gpu_spin_Cb.rows() != nao || m_wfn.eps.size() != nao
        || m_gpu_spin_eb.size() != nao || m_gpu_spin_fa.size() != nao || m_gpu_spin_fb.size() != nao)
        return;
    auto channel = [&](const Matrix& C, const Vector& e, const Vector& f) -> Matrix {
        int ncol = 0;
        for (int i = 0; i < nao; ++i)
            if (f(i) > 1.0e-12) ncol = i + 1;
        if (ncol == 0) return Matrix::Zero(nao, nao);
        const auto Cocc = C.leftCols(ncol);
        const Eigen::VectorXd fe = (f.head(ncol).array() * e.head(ncol).array()).matrix();
        const Matrix Cwe = Cocc * fe.asDiagonal();
        Matrix Wc = Cwe * Cocc.transpose();
        return Wc;
    };
    m_wfn.W = channel(m_wfn.C, m_wfn.eps, m_gpu_spin_fa) + channel(m_gpu_spin_Cb, m_gpu_spin_eb, m_gpu_spin_fb);
    m_wfn.W_valid = true;
}

/* ------------------------------------------------------------------ *
 *  Saunders–Hillier level shift (Claude Generated).                  *
 *                                                                    *
 *  Raises the virtual-orbital energies by `shift` to damp the        *
 *  density's response to changes in the Fock matrix, which keeps a   *
 *  charge-sloshing iteration inside the convergence basin:           *
 *                                                                    *
 *     F' = F + shift·(S − ½·S·P·S)                                   *
 *                                                                    *
 *  The bracket is the virtual-space projector in the S metric:       *
 *  with the closed-shell P = 2·C_occ·C_occᵀ one has ½·S·P·S =        *
 *  S·C_occ·C_occᵀ·S, and S − that = S·C_virt·C_virtᵀ·S. Hence F'     *
 *  leaves the occupied orbitals (and the density) invariant at       *
 *  self-consistency and only shifts the virtuals up by `shift`.      *
 *  Reference: V. R. Saunders, I. H. Hillier, Int. J. Quantum Chem.   *
 *  7, 699 (1973).                                                    *
 * ------------------------------------------------------------------ */
Matrix XTB::applyLevelShift(const Matrix& F, const Matrix& S,
                            const Matrix& P, double shift) const
{
    if (shift == 0.0 || P.rows() != S.rows() || P.cols() != S.cols())
        return F;
    // S·P·S is symmetric; 0.5 because the closed-shell P already carries the
    // factor 2 (½·P = C_occ·C_occᵀ).
    return F + shift * (S - 0.5 * (S * P * S));
}

/* ------------------------------------------------------------------ *
 *  Update Mulliken populations from density and overlap.             *
 *    n_sh(s) = sum_{μ∈s, ν} P_μν * S_νμ                             *
 *    q_sh(s) = n0_sh(s) - n_sh(s)                                    *
 *    n_at(i) = sum_{s∈i} n_sh(s)                                     *
 * ------------------------------------------------------------------ */
void XTB::updatePopulations(const Matrix& S)
{
    ensureHostMultipoleIntegrals();
    const int nao = m_basis.nao;
    const int nsh = m_basis.nsh;
    const auto t_pop0 = std::chrono::steady_clock::now();   // verbosity-3 timers (Nov 2026)

    // Shell populations via Mulliken: n_sh = sum_{μ∈sh, ν} P_μν * S_νμ
    // (Serial: ~1.3 ms/it — too small to amortise a per-iteration pool dispatch.)
    // Claude Generated (Nov 26, 2026): parallel over the shells. Each n_sh(s) is still one accumulator summed
    // in the serial order (mu, then nu), so the result is bit-identical for every thread count. Serial this
    // was 1.3 ms/it on complex/231 but 20-25 ms/it on peo201 (nao 3222, strided S reads).
    Vector n_sh = Vector::Zero(nsh);
    parallelStripes(effectiveIntraThreads(nsh), [&](int tid, int nth) {
    for (int s = tid; s < nsh; s += nth) {
        const int ao_start = m_basis.iao_sh[s];
        const int ao_nao   = m_basis.nao_sh[s];
        double acc = 0.0;
        for (int mu = ao_start; mu < ao_start + ao_nao; ++mu) {
            for (int nu = 0; nu < nao; ++nu) {
                acc += m_wfn.P(mu, nu) * S(nu, mu);
            }
        }
        n_sh(s) = acc;
    }
    });

    // Compute shell charges relative to reference
    m_wfn.q_sh = m_wfn.n0_sh - n_sh;

    // Spin polarisation: shell magnetisation m_l = sum_{mu in l, nu} Pm_{mu nu} S_{nu mu}
    // (alpha - beta population), the second Broyden variable next to q_sh. Claude Generated (Nov 2026).
    if (spinPolActive() && m_wfn.Pm.rows() == nao && m_wfn.Pm.cols() == nao) {
        Vector msh = Vector::Zero(nsh);
        for (int s = 0; s < nsh; ++s) {
            const int ao_start = m_basis.iao_sh[s];
            const int ao_nao   = m_basis.nao_sh[s];
            for (int mu = ao_start; mu < ao_start + ao_nao; ++mu)
                for (int nu = 0; nu < nao; ++nu)
                    msh(s) += m_wfn.Pm(mu, nu) * S(nu, mu);
        }
        m_wfn.m_sh = msh;
    }

    // Accumulate atomic populations and charges
    m_wfn.n_at.setZero(m_atomcount);
    m_wfn.q_at.setZero(m_atomcount);
    for (int s = 0; s < nsh; ++s) {
        const int iat = m_basis.sh2at[s];
        m_wfn.n_at(iat) += n_sh(s);
    }
    for (int i = 0; i < m_atomcount; ++i) {
        m_wfn.q_at(i) = static_cast<double>(m_atoms[i]) - m_wfn.n_at(i);
        // valence-only charge (GFN convention): Z_valence - n_at
        // Actually, GFN uses q = n0_at - n_at (where n0 includes only valence)
        m_wfn.q_at(i) = m_wfn.n0_at(i) - m_wfn.n_at(i);
    }

    const auto t_pop1 = std::chrono::steady_clock::now();
    m_t_pop_nsh += std::chrono::duration<double, std::milli>(t_pop1 - t_pop0).count();
    // GFN2 atomic multipoles via Mulliken on tblite-convention integrals
    if (m_method == MethodType::GFN2 && m_mp_initialized) {
        // Claude Generated (Sep 2026): parallel over the AO mu. Each mu contributes to the atom
        // that owns it, so threads accumulate into private per-atom blocks that are summed in a
        // fixed thread order afterwards. The per-mu inner sums keep their original order, but an
        // atom whose AOs land on different threads is summed in a different order than serially,
        // so this is NOT bit-identical: measured over polymer, -threads 1 vs 16 gives the same
        // energy to 12 decimals and gradients within 1.5e-14 Eh/Angstrom.
        // Measured on polymer (nao 3222, gfn2, -threads 16): the populations phase went
        // 214 -> 76 ms per SCF iteration - the loop streams ten row-major matrices at stride nao,
        // so it is memory bound rather than compute bound.
        m_wfn.dp_at.setZero(3, m_atomcount);
        m_wfn.qp_at.setZero(6, m_atomcount);
        const int mp_threads = effectiveIntraThreads(nao);
        std::vector<Eigen::MatrixXd> dp_part(mp_threads > 1 ? mp_threads : 0);
        std::vector<Eigen::MatrixXd> qp_part(mp_threads > 1 ? mp_threads : 0);
        parallelStripes(mp_threads, [&](int tid, int nth) {
        Eigen::MatrixXd dp_loc = Eigen::MatrixXd::Zero(3, m_atomcount);
        Eigen::MatrixXd qp_loc = Eigen::MatrixXd::Zero(6, m_atomcount);
        for (int mu = tid; mu < nao; mu += nth) {
            const int iat = m_basis.ao2at[mu];
            double d0 = 0, d1 = 0, d2 = 0;
            double q0 = 0, q1 = 0, q2 = 0, q3 = 0, q4 = 0, q5 = 0;
            for (int nu = 0; nu < nao; ++nu) {
                const double Pji = m_wfn.P(nu, mu);
                d0 += Pji * m_dp_int[0](nu, mu);
                d1 += Pji * m_dp_int[1](nu, mu);
                d2 += Pji * m_dp_int[2](nu, mu);
                q0 += Pji * m_qp_int[0](nu, mu);
                q1 += Pji * m_qp_int[1](nu, mu);
                q2 += Pji * m_qp_int[2](nu, mu);
                q3 += Pji * m_qp_int[3](nu, mu);
                q4 += Pji * m_qp_int[4](nu, mu);
                q5 += Pji * m_qp_int[5](nu, mu);
            }
            // Sign: multipoles are valence deviations (like q_sh)
            dp_loc(0, iat) -= d0;
            dp_loc(1, iat) -= d1;
            dp_loc(2, iat) -= d2;
            qp_loc(0, iat) -= q0;
            qp_loc(1, iat) -= q1;
            qp_loc(2, iat) -= q2;
            qp_loc(3, iat) -= q3;
            qp_loc(4, iat) -= q4;
            qp_loc(5, iat) -= q5;
        }
        if (nth > 1) { dp_part[tid] = std::move(dp_loc); qp_part[tid] = std::move(qp_loc); }
        else         { m_wfn.dp_at = std::move(dp_loc); m_wfn.qp_at = std::move(qp_loc); }
        });
        for (int t = 0; t < static_cast<int>(dp_part.size()); ++t) {
            if (dp_part[t].size()) m_wfn.dp_at += dp_part[t];
            if (qp_part[t].size()) m_wfn.qp_at += qp_part[t];
        }
    }
    m_t_pop_mp += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_pop1).count();
}

/* ------------------------------------------------------------------ *
 *  occupationsFromEps()  (Claude Generated, GPU port Stage 2)         *
 *                                                                    *
 *  Occupation numbers for the device-resident density build, a       *
 *  bit-faithful copy of the occupation logic inside solveEigen() so   *
 *  the GPU loop produces the same P = C·diag(occ)·Cᵀ as the CPU path. *
 *  Fills occ (length nao) and ncol (leading columns with weight).     *
 *    T > 0 : Fermi–Dirac smearing (bisect Fermi level).               *
 *    T = 0 : integer closed-shell (2 per occupied orbital).           *
 *  Keep in sync with solveEigen (xtb_scf.cpp).                        *
 * ------------------------------------------------------------------ */
/* ------------------------------------------------------------------ *
 *  fermiFillingChannel()  (Claude Generated, Sep 2026)               *
 *                                                                    *
 *  One spin channel, occupations in [0,1]. Verbatim port of tblite    *
 *  get_fermi_filling / get_aufbau_filling / get_fermi_filling_        *
 *  (src/tblite/wavefunction/fermi.f90) plus get_electronic_entropy    *
 *  (src/tblite/scf/iterator.f90:341-346).                             *
 *                                                                    *
 *  NOTE the target of the Newton iteration is the INTEGER homo count  *
 *  from the aufbau step, not `nel` itself - that is what the          *
 *  reference does, and it matters for fractional nel.                 *
 * ------------------------------------------------------------------ */
void XTB::fermiFillingChannel(const Vector& eps, double nel, double kT,
                              Eigen::VectorXd& occ_ch, double& entropy)
{
    const int n = static_cast<int>(eps.size());
    occ_ch.setZero(n);
    entropy = 0.0;
    if (n == 0 || nel <= 0.0) return;

    // get_aufbau_filling
    int homo = static_cast<int>(std::floor(nel));
    for (int i = 0; i < std::min(homo, n); ++i) occ_ch(i) = 1.0;
    const double frac = nel - std::floor(nel);
    if (homo < n) occ_ch(homo) = frac;
    if (frac > 0.5) ++homo;
    if (homo <= 0) return;
    if (kT <= 0.0) return;   // T = 0: aufbau filling is the answer

    // get_fermi_filling_ : Newton on the Fermi level, target occt = homo
    double e_fermi = 0.5 * (eps(std::max(homo, 1) - 1) + eps(std::min(homo + 1, n) - 1));
    const double occt = static_cast<double>(homo);
    const double thr = std::sqrt(std::numeric_limits<double>::epsilon());
    for (int cycle = 0; cycle < 200; ++cycle) {
        double total_number = 0.0, total_dfermi = 0.0;
        for (int i = 0; i < n; ++i) {
            double fermifunct = 0.0, dfermifunct = 0.0;
            const double x = (eps(i) - e_fermi) / kT;
            if (x < 50.0) {
                const double ex = std::exp(x);
                fermifunct = 1.0 / (ex + 1.0);
                dfermifunct = ex / (kT * (ex + 1.0) * (ex + 1.0));
            }
            occ_ch(i) = fermifunct;
            total_number += fermifunct;
            total_dfermi += dfermifunct;
        }
        if (total_dfermi == 0.0) break;
        const double change_fermi = (occt - total_number) / total_dfermi;
        e_fermi += change_fermi;
        if (std::abs(occt - total_number) <= thr) break;
    }

    // get_electronic_entropy: s = sum(log(f^f * (1-f)^(1-f))) * kT
    for (int i = 0; i < n; ++i) {
        const double f = occ_ch(i);
        if (f > 1.0e-14 && (1.0 - f) > 1.0e-14)
            entropy += f * std::log(f) + (1.0 - f) * std::log(1.0 - f);
    }
    entropy *= kT;
}

void XTB::occupationsFromEps(const Vector& eps,
                             Eigen::VectorXd& occ, int& ncol) const
{
    const int nao = m_basis.nao;
    occ.setZero(nao);
    ncol = 0;
    // Open shell: two Fermi fillings over the SAME orbitals, summed - tblite's
    // nspin == 1 branch (src/tblite/scf/iterator.f90:309-323). Closed shell keeps the
    // original single-channel code below untouched, so those results stay bit-identical.
    // Claude Generated (Sep 2026).
    if (openShell()) {
        Eigen::VectorXd occ_a, occ_b;
        double s_a = 0.0, s_b = 0.0;
        const double kT_uhf = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;
        fermiFillingChannel(eps, m_nalpha, kT_uhf, occ_a, s_a);
        fermiFillingChannel(eps, m_nbeta, kT_uhf, occ_b, s_b);
        occ = occ_a + occ_b;
        m_ts_uhf = s_a + s_b;
        for (int i = 0; i < nao; ++i)
            if (occ(i) > 1.0e-12) ncol = i + 1;
        return;
    }
    if (m_electronic_temp > 0.0) {
        const double kT = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;  // K → Hartree
        const double n_elec = m_wfn.nocc;
        double mu_lo = eps.minCoeff() - 1.0;
        double mu_hi = eps.maxCoeff() + 1.0;
        for (int bisect = 0; bisect < 100; ++bisect) {
            const double mu = 0.5 * (mu_lo + mu_hi);
            double n_sum = 0.0;
            for (int i = 0; i < nao; ++i) {
                const double x = (eps(i) - mu) / kT;
                n_sum += 2.0 / (1.0 + std::exp(std::min(x, 500.0)));
            }
            if (n_sum > n_elec) mu_hi = mu;
            else                mu_lo = mu;
            if (mu_hi - mu_lo < 1e-14) break;
        }
        const double mu_f = 0.5 * (mu_lo + mu_hi);
        for (int i = 0; i < nao; ++i) {
            const double x = (eps(i) - mu_f) / kT;
            occ(i) = 2.0 / (1.0 + std::exp(std::min(x, 500.0)));
            if (occ(i) > 1.0e-12) ncol = i + 1;
        }
    } else {
        const int nocc = static_cast<int>(std::floor(m_wfn.nocc / 2.0));
        const int n = std::max(0, std::min(nocc, nao));
        for (int i = 0; i < n; ++i) occ(i) = 2.0;
        ncol = n;
    }
}

/* ------------------------------------------------------------------ *
 *  electronicFreeEnergy()  (Claude Generated)                        *
 *                                                                    *
 *  Electronic free-energy (Mermin) term g = -T*S from the fractional *
 *  Fermi occupations, a port of xtb's fermismear entropy             *
 *  (external/xtb/src/scc_core.f90:1047-1058):                        *
 *                                                                    *
 *    s  = Σ_i [ f_i·ln f_i + (1-f_i)·ln(1-f_i) ]   (per spin channel,*
 *              only thr < f_i < 1-thr, f_i in [0,1])                 *
 *    g  = s · kB·T                                                    *
 *                                                                    *
 *  xtb sums both spin channels (ga+gb); for the restricted           *
 *  closed-shell path the channels are identical, so with m_wfn.focc  *
 *  stored as 0..2 and the per-channel occupation f = focc/2:         *
 *                                                                    *
 *    g = 2 · kB·T · Σ_i [ f·ln f + (1-f)·ln(1-f) ]                   *
 *                                                                    *
 *  s ≤ 0, so g ≤ 0 and it lowers the total energy: xtb/tblite report *
 *  the free energy A = E - T*S. kB·T uses the same constant as the   *
 *  smearing (solveEigen/occupationsFromEps) so the Fermi level and   *
 *  entropy are mutually consistent. Returns 0 at T=0 (integer occ).  *
 * ------------------------------------------------------------------ */
double XTB::electronicFreeEnergy() const
{
    if (m_electronic_temp <= 0.0 || m_wfn.focc.size() == 0)
        return 0.0;
    // Open shell: the two channels have different occupations, so the entropy cannot be
    // recovered from the summed focc. The occupation routine stores it (tblite sums the
    // per-channel get_electronic_entropy, src/tblite/scf/iterator.f90:319-322).
    // Claude Generated (Sep 2026).
    if (openShell()) return m_ts_uhf;
    const double kT  = m_electronic_temp * CurcumaUnit::Constants::BOLTZMANN_HARTREE_K_XTB;  // K → Hartree (matches smearing)
    const double thr = 1.0e-9;                            // xtb fermismear cutoff
    double s = 0.0;
    for (int i = 0; i < m_wfn.focc.size(); ++i) {
        const double f = 0.5 * m_wfn.focc(i);            // per spin channel, 0..1
        if (f > thr && (1.0 - f) > thr)
            s += f * std::log(f) + (1.0 - f) * std::log(1.0 - f);
    }
    return 2.0 * kT * s;   // g = ga + gb (restricted closed shell); ≤ 0
}

/* ------------------------------------------------------------------ *
 *  updatePopulationsFromPopAo()  (Claude Generated, GPU port Stage 2) *
 *                                                                    *
 *  Shell/atom Mulliken charges from precomputed AO populations        *
 *    pop_ao(μ) = Σ_ν P_μν·S_μν      (= Σ_ν P_μν·S_νμ, S symmetric)   *
 *  so n_sh(s) = Σ_{μ∈s} pop_ao(μ). Bit-faithful to updatePopulations  *
 *  (xtb_scf.cpp) minus the GFN2 multipole-moment block (GFN1 path).   *
 * ------------------------------------------------------------------ */
void XTB::updatePopulationsFromPopAo(const Eigen::VectorXd& pop_ao)
{
    const int nsh = m_basis.nsh;

    Vector n_sh = Vector::Zero(nsh);
    for (int s = 0; s < nsh; ++s) {
        const int ao_start = m_basis.iao_sh[s];
        const int ao_nao   = m_basis.nao_sh[s];
        for (int mu = ao_start; mu < ao_start + ao_nao; ++mu)
            n_sh(s) += pop_ao(mu);
    }

    m_wfn.q_sh = m_wfn.n0_sh - n_sh;

    m_wfn.n_at.setZero(m_atomcount);
    m_wfn.q_at.setZero(m_atomcount);
    for (int s = 0; s < nsh; ++s)
        m_wfn.n_at(m_basis.sh2at[s]) += n_sh(s);
    for (int i = 0; i < m_atomcount; ++i)
        m_wfn.q_at(i) = m_wfn.n0_at(i) - m_wfn.n_at(i);
}

/* X-S2 (Claude Generated): the dead `static bool checkConvergence(...)` with the
 * strict `de < threshold` criterion was removed here. The live SCF loop uses
 * XTB::checkConvergence_impl (xtb_native.cpp) with `de < thresh*100` — keeping the
 * unused strict variant around was a wiring hazard (a 100x convergence change if
 * someone called the wrong one). */

/* ------------------------------------------------------------------ *
 *  buildFockFromPotential()                                          *
 *                                                                    *
 *  H0-free delta-Fock from a potential perturbation δpot:           *
 *    δF_μν = -0.5·S_μν·(δv_ao(μ) + δv_ao(ν))                        *
 *  + GFN2 multipole terms if δpot.v_dp/v_qp are populated.          *
 *                                                                    *
 *  Used in the CPSCF orbital-Hessian to compute (K·z)_ai:           *
 *    δF = buildFockFromPotential(δpot)  → (Cᵀ δF C)_ai             *
 * ------------------------------------------------------------------ */
Matrix XTB::buildFockFromPotential(const Potential& dpot) const
{
    ensureHostIntegrals(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy
    const int nao = m_basis.nao;
    const int nat = m_atomcount;
    Eigen::VectorXd v_ao;
    expand_potential(m_basis, dpot, v_ao);

    Matrix dF = Matrix::Zero(nao, nao);
    for (int mu = 0; mu < nao; ++mu)
        for (int nu = 0; nu < nao; ++nu)
            dF(mu, nu) -= 0.5 * m_S(mu, nu) * (v_ao(mu) + v_ao(nu));

    if (m_method == MethodType::GFN2 && m_mp_initialized
        && dpot.v_dp.cols() == nat && dpot.v_qp.cols() == nat) {
        for (int mu = 0; mu < nao; ++mu) {
            const int iat = m_basis.ao2at[mu];
            for (int nu = 0; nu < nao; ++nu) {
                const int jat = m_basis.ao2at[nu];
                double dd = 0.0;
                for (int k = 0; k < 3; ++k)
                    dd += m_dp_int[k](mu, nu) * dpot.v_dp(k, jat)
                        + m_dp_int[k](nu, mu) * dpot.v_dp(k, iat);
                double qq = 0.0;
                for (int k = 0; k < 6; ++k)
                    qq += m_qp_int[k](mu, nu) * dpot.v_qp(k, jat)
                        + m_qp_int[k](nu, mu) * dpot.v_qp(k, iat);
                dF(mu, nu) -= 0.5 * (dd + qq);
            }
        }
    }
    return dF;
}

/* ------------------------------------------------------------------ *
 *  mullikenFromDensity()                                             *
 *                                                                    *
 *  Compute Mulliken charges and multipoles from a density            *
 *  perturbation δP without modifying any member state.              *
 *                                                                    *
 *    δn_sh(s) = Σ_{μ∈s,ν} δP_μν · S_νμ                              *
 *    δq_sh    = -δn_sh     (n0 constant)                             *
 *    δq_at    = -Σ_{s∈i} δn_sh(s)                                   *
 *    δdp_at, δqp_at  via tblite-convention integrals (GFN2 only)    *
 * ------------------------------------------------------------------ */
void XTB::mullikenFromDensity(const Matrix& dP,
                               Vector& dq_sh, Vector& dq_at,
                               Eigen::MatrixXd& ddp_at,
                               Eigen::MatrixXd& dqp_at) const
{
    ensureHostIntegrals(__func__);   // Claude Generated (Oct 2026): host copies of S/H0/L/gamma are lazy
    const int nao = m_basis.nao;
    const int nsh = m_basis.nsh;
    const int nat = m_atomcount;

    Vector dn_sh = Vector::Zero(nsh);
    for (int s = 0; s < nsh; ++s) {
        const int ao_start = m_basis.iao_sh[s];
        const int ao_nao   = m_basis.nao_sh[s];
        for (int mu = ao_start; mu < ao_start + ao_nao; ++mu)
            for (int nu = 0; nu < nao; ++nu)
                dn_sh(s) += dP(mu, nu) * m_S(nu, mu);
    }
    dq_sh = -dn_sh;

    dq_at = Vector::Zero(nat);
    for (int s = 0; s < nsh; ++s)
        dq_at(m_basis.sh2at[s]) -= dn_sh(s);

    ddp_at = Eigen::MatrixXd::Zero(3, nat);
    dqp_at = Eigen::MatrixXd::Zero(6, nat);
    if (m_method == MethodType::GFN2 && m_mp_initialized) {
        for (int mu = 0; mu < nao; ++mu) {
            const int iat = m_basis.ao2at[mu];
            for (int nu = 0; nu < nao; ++nu) {
                const double dPji = dP(nu, mu);
                for (int k = 0; k < 3; ++k)
                    ddp_at(k, iat) -= dPji * m_dp_int[k](nu, mu);
                for (int k = 0; k < 6; ++k)
                    dqp_at(k, iat) -= dPji * m_qp_int[k](nu, mu);
            }
        }
    }
}

} // namespace curcuma::xtb
