/*
 * <Native xTB GPU Method Wrapper — implementation>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (2026-06, restructured Sep 2026): the ComputationalMethod half of this
 * wrapper — the forwarding, the device handshake/logging and the CPU fallback — is shared
 * with the ROCm and Vulkan wrappers and lives in xtb_gpu_adapter.h. What stays here is
 * CUDA-specific: the cuSOLVER eigensolver hook, the host-thread default, and the
 * device-resident SCF backend below.
 *
 * Why the backend class is NOT on the shared XtbGpuResidentBackend template: the CUDA
 * context drives device stages the other two backends do not have — the fused resident SCF
 * loop (Stage 6 S6.5: beginResidentLoop/residentScfStep/residentLoopCharges), the full
 * device GFN2 potential build (beginPotential/solvePotential), in-SCF solvation, device
 * atomic + shell Mulliken charges and the device SCC energy — and it passes the dimension
 * `n` explicitly to most calls plus keeps its own copy of the flattened basis. Templating
 * it would mean a dozen trait hooks with one user each; the seam it implements is the same
 * GpuScfBackend, so nothing is lost by writing it out.
 *
 * Host-compiled (no device code) — the CUDA kernels live in the .cu translation units.
 */

#ifdef USE_CUDA

#include "xtb_gpu_method.h"
#include "xtb_local_device.h"
#include "../gpu_plugin.h"

#include "src/core/gpu_device_pool.h"
#include "src/core/gpu_fallback.h"

#include <algorithm>
#include <cstring>
#include <sstream>
#include <thread>
#include <vector>

using curcuma::xtb::MethodType;
using curcuma::xtb::gpu::XtbGpuContext;

namespace {

/**
 * @brief Concrete device-resident SCF backend (GPU port Stage 2, Claude Generated).
 *
 * Adapts the column-major XtbGpuContext resident kernels to the project-typed
 * GpuScfBackend interface the core XTB calls. Owns nothing but a context pointer
 * (the wrapper owns both). H0/S are symmetric, so the row-major→column-major copy
 * (Eigen::MatrixXd = H0) preserves values; L (m_X) is already column-major.
 */
class XtbGpuScfBackend : public curcuma::xtb::GpuScfBackend {
public:
    explicit XtbGpuScfBackend(XtbGpuContext* ctx) : m_ctx(ctx) {}

    bool begin(const Matrix& H0, const Matrix& S, const Eigen::MatrixXd& L) override
    {
        const int n = static_cast<int>(H0.rows());
        if (!m_ctx || n <= 0 || S.rows() != n || L.rows() != n || L.cols() != n)
            return false;
        m_n = n;
        // Column-major copies of the symmetric H0/S; Hcm.data()[i+j*n] == H0(i,j).
        Eigen::MatrixXd Hcm = H0;
        Eigen::MatrixXd Scm = S;
        return m_ctx->residentBegin(Hcm.data(), Scm.data(), L.data(), n);
    }

    bool solve(const Eigen::VectorXd& v_ao, Vector& eps, bool fp32 = false,
               int n_eig = 0) override
    {
        if (!m_ctx || static_cast<int>(v_ao.size()) != m_n) return false;
        eps.resize(m_n);
        return m_ctx->residentSolve(v_ao.data(), m_n, eps.data(), fp32, n_eig);
    }

    bool density(const Eigen::VectorXd& occ, int ncol,
                 Eigen::VectorXd& pop_ao, double& band) override
    {
        if (!m_ctx || ncol < 0 || ncol > m_n) return false;
        pop_ao.resize(m_n);
        band = 0.0;
        return m_ctx->residentDensity(occ.data(), ncol, m_n, pop_ao.data(), &band);
    }

    bool finalize(Matrix& P, Matrix& C) override
    {
        if (!m_ctx) return false;
        Eigen::MatrixXd Pcm(m_n, m_n), Ccm(m_n, m_n);  // column-major device layout
        if (!m_ctx->residentFinalize(Pcm.data(), Ccm.data(), m_n)) return false;
        reportDistributedEigensolver();
        P = Pcm;   // → row-major project Matrix, values preserved (P symmetric)
        C = Ccm;   // col-major eigenvectors → row-major, values preserved
        return true;
    }

    // ---- Spin polarisation (Claude Generated, Nov 2026; docs/SPIN_POLARISATION.md) -------
    // Alpha: Fock with v - u, then its eigenvectors are kept in dCa; beta: Fock with v + u (dC).
    bool supportsSpinPolarization() const override { return true; }

    /// Intel GPUs (Claude Generated, Dec 2026), see XtbGpuContext::spinChannelSolve
    bool useSpinChannels(double n_alpha, double n_beta, double Tele, double last_dq, bool first) override
    {
        m_channels = m_ctx && m_ctx->useSpinChannels(n_alpha, n_beta, Tele, last_dq, first);
        return m_channels;
    }

    bool solveSpin(const Eigen::VectorXd& v_ao, const Eigen::VectorXd& u_ao,
                   const Eigen::MatrixXd* v_dp, const Eigen::MatrixXd* v_qp,
                   Vector& eps_a, Vector& eps_b, bool fp32) override
    {
        if (!m_ctx || static_cast<int>(v_ao.size()) != m_n || static_cast<int>(u_ao.size()) != m_n) return false;
        const bool mp = v_dp && v_qp;
        auto one = [&](const Eigen::VectorXd& v, Vector& eps) {
            return mp ? solveMultipole(v, *v_dp, *v_qp, eps, fp32, 0) : solve(v, eps, fp32, 0);
        };
        const Eigen::VectorXd va = v_ao - u_ao, vb = v_ao + u_ao;
        if (m_channels) {
            eps_a.resize(m_n);
            eps_b.resize(m_n);
            return m_ctx->spinChannelSolve(0, va.data(), mp ? v_dp->data() : nullptr, mp ? v_qp->data() : nullptr, m_n, m_nat, eps_a.data(), fp32)
                && m_ctx->spinChannelSolve(1, vb.data(), mp ? v_dp->data() : nullptr, mp ? v_qp->data() : nullptr, m_n, m_nat, eps_b.data(), fp32);
        }
        return one(va, eps_a) && m_ctx->residentSpinKeepAlpha(m_n) && one(vb, eps_b);
    }

    bool densitySpin(const Eigen::VectorXd& occ_a, int ncol_a, const Eigen::VectorXd& occ_b, int ncol_b,
                     Eigen::VectorXd& pop_ao, Eigen::VectorXd& spop_ao, double& band) override
    {
        if (!m_ctx || ncol_a < 0 || ncol_a > m_n || ncol_b < 0 || ncol_b > m_n) return false;
        pop_ao.resize(m_n);
        spop_ao.resize(m_n);
        band = 0.0;
        if (m_channels) return m_ctx->spinChannelPopulations(m_n, pop_ao.data(), spop_ao.data(), &band);
        return m_ctx->residentDensitySpin(occ_a.data(), ncol_a, occ_b.data(), ncol_b, m_n,
                                          pop_ao.data(), spop_ao.data(), &band);
    }

    bool finalSpinEnergies(Vector& eps_a, Vector& eps_b) override
    {
        if (!m_channels) return false;
        eps_a.resize(m_n);
        eps_b.resize(m_n);
        return m_ctx->spinChannelEnergies(eps_a.data(), eps_b.data(), m_n);
    }

    bool finalizeSpin(Matrix& P, Matrix& Pm, Matrix& Ca, Matrix& Cb) override
    {
        if (!m_ctx || m_n <= 0) return false;
        Eigen::MatrixXd Pcm(m_n, m_n), Pmcm(m_n, m_n), Cacm(m_n, m_n), Cbcm(m_n, m_n);
        if (!m_ctx->residentFinalizeSpin(Pcm.data(), Pmcm.data(), Cacm.data(), Cbcm.data(), m_n)) return false;
        reportDistributedEigensolver();
        P = Pcm; Pm = Pmcm; Ca = Cacm; Cb = Cbcm;   // column-major -> project Matrix, values preserved
        return true;
    }

    bool spinWeightedDensity(const Vector& we_a, int ncol_a, const Vector& we_b, int ncol_b,
                             const Vector& u_ao) override
    {
        if (!m_ctx || static_cast<int>(u_ao.size()) != m_n) return false;
        return m_ctx->spinWeightedDensity(we_a.data(), ncol_a, we_b.data(), ncol_b, u_ao.data(), m_n);
    }

    // ---- GFN2 multipole (Stage 2b) ----------------------------------------
    bool supportsMultipole() const override { return true; }

    bool beginMultipole(const std::array<Eigen::MatrixXd, 3>& dp_int,
                        const std::array<Eigen::MatrixXd, 6>& qp_int,
                        const std::vector<int>& ao2at) override
    {
        if (!m_ctx || m_n <= 0 || static_cast<int>(ao2at.size()) != m_n) return false;
        const size_t nn = static_cast<size_t>(m_n) * static_cast<size_t>(m_n);
        // Pack the 3 dipole / 6 quadrupole integral matrices contiguously. Each
        // Eigen::MatrixXd is column-major n×n, so block k is its raw buffer.
        std::vector<double> dp(3 * nn), qp(6 * nn);
        for (int k = 0; k < 3; ++k) {
            if (dp_int[k].rows() != m_n || dp_int[k].cols() != m_n) return false;
            std::memcpy(dp.data() + static_cast<size_t>(k) * nn, dp_int[k].data(), nn * sizeof(double));
        }
        for (int k = 0; k < 6; ++k) {
            if (qp_int[k].rows() != m_n || qp_int[k].cols() != m_n) return false;
            std::memcpy(qp.data() + static_cast<size_t>(k) * nn, qp_int[k].data(), nn * sizeof(double));
        }
        m_nat = *std::max_element(ao2at.begin(), ao2at.end()) + 1;
        if (m_nat <= 0) return false;
        return m_ctx->residentBeginMultipole(dp.data(), qp.data(), ao2at.data(), m_n, m_nat);
    }

    bool solveMultipole(const Eigen::VectorXd& v_ao, const Eigen::MatrixXd& v_dp,
                        const Eigen::MatrixXd& v_qp, Vector& eps, bool fp32 = false,
                        int n_eig = 0) override
    {
        if (!m_ctx || static_cast<int>(v_ao.size()) != m_n
            || v_dp.rows() != 3 || v_dp.cols() != m_nat
            || v_qp.rows() != 6 || v_qp.cols() != m_nat) return false;
        eps.resize(m_n);
        return m_ctx->residentSolveMultipole(v_ao.data(), v_dp.data(), v_qp.data(),
                                             m_n, eps.data(), fp32, n_eig);
    }

    bool multipoleMoments(Eigen::MatrixXd& dp_at, Eigen::MatrixXd& qp_at) override
    {
        if (!m_ctx || m_nat <= 0) return false;
        dp_at.resize(3, m_nat);
        qp_at.resize(6, m_nat);
        if (m_channels) return m_ctx->spinChannelMoments(m_nat, dp_at.data(), qp_at.data());
        return m_ctx->residentMultipoleMoments(dp_at.data(), qp_at.data(), m_n, m_nat);
    }

    // ---- Device-side integral build (Stage 3) -----------------------------
    bool beginBasis(const curcuma::xtb::GpuBasisFlat& bf,
                    const curcuma::xtb::GpuH0Flat& hf) override
    {
        if (!m_ctx || bf.nao <= 0) return false;
        // Own copies so the device-upload pointers stay valid past this call.
        m_bf = bf;
        m_hf = hf;
        XtbGpuContext::XtbGpuBasisData bd;
        bd.nat         = m_bf.nat;
        bd.nsh         = m_bf.nsh;
        bd.nao         = m_bf.nao;
        bd.is_gfn2     = m_bf.is_gfn2;
        bd.z           = m_bf.z.data();
        bd.sh2at       = m_bf.sh2at.data();
        bd.ang_sh      = m_bf.ang_sh.data();
        bd.iao_sh      = m_bf.iao_sh.data();
        bd.nao_sh      = m_bf.nao_sh.data();
        bd.sh_nprim    = m_bf.sh_nprim.data();
        bd.sh_prim_off = m_bf.sh_prim_off.data();
        bd.nprim_total = static_cast<int>(m_bf.prim_alpha.size());
        bd.prim_alpha  = m_bf.prim_alpha.data();
        bd.prim_coeff  = m_bf.prim_coeff.data();
        bd.sh_zeta     = m_bf.sh_zeta.data();
        bd.selfenergy  = m_hf.selfenergy.data();
        bd.kcn         = m_hf.kcn.data();
        bd.shpoly      = m_hf.shpoly.data();
        bd.valence     = m_bf.valence.empty() ? nullptr : m_bf.valence.data();
        bd.shell_hardness = m_bf.shell_hardness.empty() ? nullptr : m_bf.shell_hardness.data();
        bd.ao2at       = m_bf.ao2at.empty() ? nullptr : m_bf.ao2at.data();
        bd.ao2sh       = m_bf.ao2sh.empty() ? nullptr : m_bf.ao2sh.data();
        bd.rep_alpha   = m_bf.rep_alpha.empty() ? nullptr : m_bf.rep_alpha.data();
        bd.rep_zeff    = m_bf.rep_zeff.empty() ? nullptr : m_bf.rep_zeff.data();
        m_n = m_bf.nao;
        m_nat = m_bf.nat;
#ifdef USE_SYCL
        int nel = 0;   // valence electrons of the neutral atoms, only to choose the kernels created in advance
        for (const int z : m_bf.z) {
            int core = 0;
            for (const int c : { 2, 10, 18, 36, 54, 86 }) if (z > c) core = c;
            nel += z - core - ((z > 30 && z <= 36) || (z > 48 && z <= 54) ? 10 : z > 80 && z <= 86 ? 24 : z > 71 && z <= 80 ? 14 : 0);
        }
        if (m_ctx->ok()) syclrtWarmUp(m_n, nel / 2, syclrtHostLimit());
#endif
        const bool ok = m_ctx->beginBasis(bd);
        if (!ok) warnDeviceFallback("basis setup");
        return ok;
    }

    bool beginComputed(const std::vector<double>& xyz_bohr) override
    {
        if (!m_ctx || m_n <= 0) return false;
        const bool ok = m_ctx->computeIntegrals(xyz_bohr.data())
            && m_ctx->residentBeginComputed();
        if (!ok) warnDeviceFallback("integral build");
        else if (!m_storage_reported && CurcumaLogger::get_verbosity() >= 2) {
            m_storage_reported = true;
            CurcumaLogger::info(m_ctx->sparseIntegrals()
                ? fmt::format("GPU integrals: screened pair storage, {:.1f} % of AO pairs (largest cutoff {:.1f} Bohr)",
                              100.0 * m_ctx->sparseFraction(), m_ctx->sparseCutoffBohr())
                : fmt::format("GPU integrals: dense storage ({:.1f} % of AO pairs within the screening cutoff)",
                              100.0 * m_ctx->sparseFraction()));
        }
        return ok;
    }

    std::string profileReport() const override { return m_ctx ? m_ctx->profileReport() : std::string(); }

    // Claude Generated (Sep 2026): a GPU run that falls back to the CPU must say so at the
    // default verbosity - for a large system that fallback turns a minutes-long GPU job into
    // hours on the host. Warned once per backend object.
    void warnDeviceFallback(const char* stage)
    {
        if (m_fallback_warned) return;
        m_fallback_warned = true;
        const std::string why = m_ctx->lastError();
        CurcumaLogger::warn(fmt::format("GPU {} on device {} failed{}; this calculation runs on the CPU",
                                        stage, m_ctx->deviceId(), why.empty() ? std::string() : " - " + why));
        curcuma::reportGpuFallback(fmt::format("native xTB: GPU {} failed, calculation on the CPU", stage),
                                   fmt::format("device {}{}", m_ctx->deviceId(), why.empty() ? std::string() : ", " + why));
    }

    bool downloadGamma(Eigen::MatrixXd& gamma_out) override
    {
        if (!m_ctx) return false;
        const int nsh = static_cast<int>(m_bf.nsh);
        if (nsh <= 0) return false;
        gamma_out.resize(nsh, nsh);  // Eigen column-major matches the device layout
        return m_ctx->downloadGamma(gamma_out.data());
    }

    // AP4 (Claude Generated): download the device-built S/H0/L (nao×nao, column-major)
    // so the host can skip its redundant integral build on the resident path.
    bool downloadOverlap(Eigen::MatrixXd& S_out) override
    {
        if (!m_ctx || m_n <= 0) return false;
        S_out.resize(m_n, m_n);
        return m_ctx->downloadOverlap(S_out.data());
    }
    bool downloadH0(Eigen::MatrixXd& H0_out) override
    {
        if (!m_ctx || m_n <= 0) return false;
        H0_out.resize(m_n, m_n);
        return m_ctx->downloadH0(H0_out.data());
    }
    bool downloadCholesky(Eigen::MatrixXd& L_out) override
    {
        if (!m_ctx || m_n <= 0) return false;
        L_out.resize(m_n, m_n);
        return m_ctx->downloadCholesky(L_out.data());
    }
    bool downloadOverlapInto(double* S_colmajor) override
    {
        return m_ctx && m_n > 0 && m_ctx->downloadOverlap(S_colmajor);
    }
    bool downloadH0Into(double* H0_colmajor) override
    {
        return m_ctx && m_n > 0 && m_ctx->downloadH0(H0_colmajor);
    }

    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G1c): pseudo-diagonalisation in the host-driven loop.
    void setHostLoopPseudo(bool on, int n, double n_elec, int nocc_pairs, double Tele, double last_dq) override
    {
        if (m_ctx) m_ctx->setHostLoopPseudo(on, n, n_elec, nocc_pairs, Tele, last_dq);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB E1): complement density in the host-driven loop.
    bool ewaldOverImages() const override { return true; }
    bool densityDiagonal(Vector& d) override { d.resize(m_n); return m_ctx && m_ctx->residentDensityDiagonal(d.data(), m_n); }
    bool orbitalsAreEigenvectors() const override { return !m_ctx || m_ctx->orbitalsAreEigenvectors(); }
    void setHostLoopDensityComplement(bool on) override
    {
        if (m_ctx) m_ctx->setHostLoopDensityComplement(on);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): FP32 solve + FP64 refinement for the full FP64 solves.
    void setEigenRefinement(bool on) override
    {
        if (m_ctx) m_ctx->setEigenRefinement(on);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G1b): periodic integrals on the device, see GpuScfBackend.
    bool beginComputedPeriodic(const std::vector<double>& xyz_bohr, const double* se, const double* cell_L,
                               int ntrans, const double* trans, double cut2, bool multipole) override
    {
        if (!m_ctx || m_n <= 0) return false;
        return m_ctx->computeIntegralsPeriodic(xyz_bohr.data(), se, cell_L, ntrans, trans, cut2, multipole)
            && m_ctx->residentBeginComputed();
    }
    bool beginMultipoleComputed() override
    {
        if (!m_ctx || m_nat <= 0) return false;
        m_nat = m_bf.nat;  // matches the resident_nat set by residentBeginMultipoleComputed
        return m_ctx->residentBeginMultipoleComputed();
    }

    // ---- Device nuclear gradient (Stage 4) --------------------------------
    /// CURCUMA_GPU_HOST_GRADIENT=1: gradient on the host from the downloaded density and orbitals (check of that way, ctest xtb_sycl_spin)
    bool supportsGradient() const override
    {
        static const bool host = [] { const char* e = std::getenv("CURCUMA_GPU_HOST_GRADIENT"); return e && *e == '1'; }();
        return !host;
    }
#ifdef USE_SYCL
    bool lazyHostWavefunction() const override { return true; }
#endif
    // X-I1: the CUDA integral/SCF/gradient kernels handle d shells (cartesian->
    // spherical dtrafo in xtb_gpu_integrals_device.cuh). Claude Generated.
    bool supportsDshell() const override { return true; }

    bool gradient(const Matrix& P, const Eigen::MatrixXd& C, const Vector& eps,
                  int nocc_orbs, const Vector& v_ao, const Vector& q_sh,
                  const Eigen::MatrixXd& v_dp, const Eigen::MatrixXd& v_qp,
                  Matrix& grad_out, Vector& dEdcn_out, bool pc_resident = false) override
    {
        if (!m_ctx || m_n <= 0 || m_nat <= 0) return false;
        if (static_cast<int>(eps.size()) < nocc_orbs || static_cast<int>(v_ao.size()) != m_n)
            return false;
        // AP8: when the SCF left dP/dC resident, skip the host column-major copy +
        // the upload; otherwise pass P/C (P symmetric → column-major copy preserves it).
        Eigen::MatrixXd Pcm;
        const double* Pp = nullptr;
        const double* Cp = nullptr;
        if (!pc_resident) {
            if (P.rows() != m_n || C.rows() != m_n) return false;
            Pcm = P;
            Pp = Pcm.data();
            Cp = C.data();
        }
        // v_dp/v_qp are Eigen::MatrixXd (column-major) → contiguous [k + iat*rows].
        const bool with_mp = (v_dp.rows() == 3 && v_dp.cols() == m_nat
                           && v_qp.rows() == 6 && v_qp.cols() == m_nat);
        std::vector<double> grad(3 * m_nat, 0.0), dEdcn(m_nat, 0.0);
        if (!m_ctx->computeGradient(Pp, Cp, eps.data(), nocc_orbs,
                                    v_ao.data(), q_sh.data(),
                                    with_mp ? v_dp.data() : nullptr,
                                    with_mp ? v_qp.data() : nullptr,
                                    grad.data(), dEdcn.data(), pc_resident))
            return false;
        grad_out.resize(m_nat, 3);
        for (int i = 0; i < m_nat; ++i) {
            grad_out(i, 0) = grad[3*i+0];
            grad_out(i, 1) = grad[3*i+1];
            grad_out(i, 2) = grad[3*i+2];
        }
        dEdcn_out.resize(m_nat);
        for (int i = 0; i < m_nat; ++i) dEdcn_out(i) = dEdcn[i];
        return true;
    }

    bool prepareConvergedPotentials(bool gfn2) override { return m_ctx && m_ctx->convergedPotentials(gfn2); }
    bool gradientResident(const Vector& eps, int nocc_orbs, Matrix& grad_out, Vector& dEdcn_out) override
    {
        if (!m_ctx || m_n <= 0 || m_nat <= 0 || static_cast<int>(eps.size()) < nocc_orbs) return false;
        std::vector<double> grad(3 * m_nat, 0.0), dEdcn(m_nat, 0.0);
        if (!m_ctx->computeGradient(nullptr, nullptr, eps.data(), nocc_orbs, nullptr, nullptr, nullptr, nullptr,
                                    grad.data(), dEdcn.data(), /*pc_resident=*/true, /*resident_potentials=*/true))
            return false;
        grad_out.resize(m_nat, 3);
        for (int i = 0; i < m_nat; ++i)
            for (int k = 0; k < 3; ++k) grad_out(i, k) = grad[3 * i + k];
        dEdcn_out.resize(m_nat);
        for (int i = 0; i < m_nat; ++i) dEdcn_out(i) = dEdcn[i];
        return true;
    }

    // ---- Single-shot D4 EEQ charge model (Stage 5, Part A) ----------------
    bool supportsDeviceEeq() const override { return true; }

    bool eeqCharges(int N, const double* xyz_bohr,
                    const double* chi, const double* gam, const double* alpha_sq,
                    const double* cnf, const double* rcov_bohr,
                    double total_charge, double* q_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->eeqCharges(N, xyz_bohr, chi, gam, alpha_sq, cnf, rcov_bohr,
                                 total_charge, q_out);
    }

    bool eeqChargeResponse(int N, const double* dEdq, double* grad_add) override
    {
        if (!m_ctx) return false;
        return m_ctx->eeqChargeResponseGradient(N, dEdq, grad_add);
    }

    // ---- Device atomic Mulliken charges (Stage 5, Part B1) ----------------
    bool atomicCharges(const Vector& n0_at, Vector& q_at_out) override
    {
        if (!m_ctx) return false;
        const int nat = static_cast<int>(n0_at.size());
        if (nat <= 0) return false;
        q_at_out.resize(nat);
        return m_ctx->residentAtomicCharges(n0_at.data(), nat, q_at_out.data());
    }

    // ---- Device shell Mulliken charges (Stage 6, S6.2) --------------------
    bool shellCharges(const Vector& n0_sh, Vector& q_sh_out) override
    {
        if (!m_ctx) return false;
        const int nsh = static_cast<int>(n0_sh.size());
        if (nsh <= 0) return false;
        q_sh_out.resize(nsh);
        return m_ctx->residentShellCharges(n0_sh.data(), nsh, q_sh_out.data());
    }

    // ---- Device SCC energy (Stage 6, S6.3) --------------------------------
    bool sccEnergy(int nat, int nsh, double& e_coulomb, double& e_third,
                   double& e_multipole) override
    {
        if (!m_ctx || nat <= 0 || nsh <= 0) return false;
        return m_ctx->sccEnergy(nat, nsh, &e_coulomb, &e_third, &e_multipole);
    }

    // ---- In-SCF GFN2 D4 atom-potential (Stage 5, Part B2) -----------------
    bool supportsDeviceDispersion() const override { return true; }

    bool beginDispersion(int nat, const int* Z, const double* sqrtZr4r2,
                         const int* nref, const double* xyz_bohr,
                         const double* c6_flat, int c6_flat_len,
                         double s6, double s8, double a1, double a2, double cutoff) override
    {
        if (!m_ctx) return false;
        return m_ctx->beginDispersion(nat, Z, sqrtZr4r2, nref, xyz_bohr,
                                      c6_flat, c6_flat_len, s6, s8, a1, a2, cutoff);
    }

    bool dispersionDedq(int nat, const double* W, const double* dWq, double* dEdq_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->dispersionDedq(nat, W, dWq, dEdq_out);
    }

    // Claude Generated (Sep 2026): post-SCF D4 2-body gradient + ATM on the device.
    bool dispersionGradient(int nat, const double* W, const double* dWq, const double* dWc,
                            double* e_atom_out, double* grad_out,
                            double* dEdcn_out, double* dEdq_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->dispersionGradient(nat, W, dWq, dWc, e_atom_out, grad_out, dEdcn_out, dEdq_out);
    }
    bool dispersionATM(int nat, const double* c6, const double* dc6dcn,
                       double s9, double a1, double a2, double alp, double cutoff,
                       double* e_atom_out, double* grad_out, double* dEdcn_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->dispersionATM(nat, c6, dc6dcn, s9, a1, a2, alp, cutoff,
                                    e_atom_out, grad_out, dEdcn_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G4a): periodic ATM, see GpuScfBackend.
    bool dispersionATMPeriodic(int nat, const double* xyz_bohr, const double* r4r2, const double* c6,
                               const double* dc6dcn, const double* cell_L, int ntrans, const double* trans,
                               double cutoff2, double s9, double a1, double a2, double alp, bool want_virial,
                               double* e_atom_out, double* grad_out, double* dEdcn_out, double* vir6_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->dispersionATMPeriodic(nat, xyz_bohr, r4r2, c6, dc6dcn, cell_L, ntrans, trans, cutoff2, s9, a1,
                                            a2, alp, want_virial, e_atom_out, grad_out, dEdcn_out, vir6_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G3): periodic multipole interaction matrices, see GpuScfBackend.
    bool multipoleMatricesPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* cell_L,
                                   int ndtrans, const double* dtrans, int nrtrans, const double* rtrans,
                                   const double* kexp, double alpha, double dmp3, double dmp5, double sd_f,
                                   double sq_f, double fac, double* const* out18) override
    {
        if (!m_ctx) return false;
        return m_ctx->multipoleMatricesPeriodic(nat, xyz_bohr, mrad, cell_L, ndtrans, dtrans, nrtrans, rtrans, kexp,
                                                alpha, dmp3, dmp5, sd_f, sq_f, fac, out18);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G5a): periodic multipole gradient, see GpuScfBackend.
    bool multipoleGradientPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* q_at,
                                           const double* dp_at, const double* qp_at, const double* cell_L, int ndtrans,
                                           const double* dtrans, int nrtrans, const double* rtrans, const double* kexp,
                                           double alpha, double fac, double sd_f, double sq_f, double dmp3, double dmp5,
                                           bool want_virial, double* grad_out, double* dEdr_out, double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->multipoleGradientPeriodic(nat, xyz_bohr, mrad, q_at, dp_at, qp_at, cell_L, ndtrans, dtrans,
                                                nrtrans, rtrans, kexp, alpha, fac, sd_f, sq_f, dmp3, dmp5,
                                                want_virial, grad_out, dEdr_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G2): periodic shell gamma (Ewald + KO remainder), see GpuScfBackend.
    bool ewaldGammaPeriodic(int nat, const double* xyz_bohr, const double* cell_L, double alpha, double volume,
                            double r_cut, int nk, const double* ktab, int nsh, const int* sh2at,
                            const double* hardness, bool harmonic, double gexp, int nko, const double* ko_trans,
                            double ko_cut, double* gamma_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->ewaldGammaPeriodic(nat, xyz_bohr, cell_L, alpha, volume, r_cut, nk, ktab, nsh, sh2at, hardness,
                                         harmonic, gexp, nko, ko_trans, ko_cut, gamma_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G5b): W = C diag(w) C^T from the resident eigenvectors.
    bool energyWeightedDensity(const double* w, int ncol, int n, double* W_colmajor) override
    {
        if (!m_ctx) return false;
        return m_ctx->residentEnergyWeightedDensity(w, ncol, n, W_colmajor);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G5d): periodic repulsion, see GpuScfBackend.
    bool repulsionPeriodic(int nat, const double* xyz_bohr, const double* alpha, const double* zeff, const int* light,
                           double kexp, double kexp_light, double rexp, const double* cell_L, int ntrans,
                           const double* trans, double cut2, bool gradient, bool want_virial, double* energy_out,
                           double* grad_out, double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->repulsionPeriodic(nat, xyz_bohr, alpha, zeff, light, kexp, kexp_light, rexp, cell_L, ntrans,
                                        trans, cut2, gradient, want_virial, energy_out, grad_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB H2): periodic Ewald / Klopman-Ohno gradient, see GpuScfBackend.
    bool ewaldGradientPeriodic(int nat, const double* xyz_bohr, const double* q_at, const double* cell_L, double alpha,
                               double r_cut, int nk, const double* ktab, bool want_virial, double* grad_out,
                               double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->ewaldGradientPeriodic(nat, xyz_bohr, q_at, cell_L, alpha, r_cut, nk, ktab, want_virial, grad_out,
                                            vir9_out);
    }
    bool koGradientPeriodic(int nat, const double* xyz_bohr, int nsh, const int* sh2at, const double* hardness,
                            bool harmonic, double gexp, const double* q_sh, const double* cell_L, int ntrans,
                            const double* trans, double cut2, double rcut, bool want_virial, double* grad_out,
                            double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->koGradientPeriodic(nat, xyz_bohr, nsh, sh2at, hardness, harmonic, gexp, q_sh, cell_L, ntrans, trans,
                                         cut2, rcut, want_virial, grad_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB H5): periodic D4 pair term, see GpuScfBackend.
    bool d4PairsPeriodic(int nat, const int* Z, const int* nref, const double* sq_r4r2, const double* xyz_bohr,
                         const double* W, const double* dWq, const double* dWc, double s6, double s8, double a1,
                         double a2, const double* cell_L, int ntrans, const double* trans, double cut2,
                         bool want_virial, double* energy_out, double* grad_out, double* dEdcn_out, double* dEdq_out,
                         double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->d4PairsPeriodic(nat, Z, nref, sq_r4r2, xyz_bohr, W, dWq, dWc, s6, s8, a1, a2, cell_L, ntrans, trans,
                                      cut2, want_virial, energy_out, grad_out, dEdcn_out, dEdq_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB H4): periodic GFN1 D3, see GpuScfBackend.
    bool d3DispersionPeriodic(int nat, const int* Z, const double* xyz_bohr, int nt, const int* atom_type,
                              const double* c6tab, const double* r6tab, const int* nref_tab, const double* refcn_tab,
                              const double* rcov_ang, int nrcov, double s6, double s8, double a1, double a2,
                              double aa_to_au, const double* cell_L, int ncn, const double* cn_trans, double cn_cut2,
                              int npair, const double* pair_trans, double pair_cut2, bool need_gradient,
                              bool want_virial, double* energy_out, double* grad_out, double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->d3DispersionPeriodic(nat, Z, xyz_bohr, nt, atom_type, c6tab, r6tab, nref_tab, refcn_tab, rcov_ang,
                                           nrcov, s6, s8, a1, a2, aa_to_au, cell_L, ncn, cn_trans, cn_cut2, npair,
                                           pair_trans, pair_cut2, need_gradient, want_virial, energy_out, grad_out,
                                           vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB H3): periodic coordination number, see GpuScfBackend.
    bool cnPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* cell_L, int ntrans,
                    const double* trans, double cut2, int mode, double* cn_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->cnPeriodic(nat, xyz_bohr, rcov, cell_L, ntrans, trans, cut2, mode, cn_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB B1): periodic D4 covalent CN, see GpuScfBackend.
    bool d4CovalentCnPeriodic(int nat, const int* Z, const double* xyz_bohr, const double* rad, const double* en,
                              double kn, double k4, double k5, double k6, const double* cell_L, int ntrans,
                              const double* trans, double cut2, double* cn_out) override
    {
        return m_ctx && m_ctx->d4CovalentCnPeriodic(nat, Z, xyz_bohr, rad, en, kn, k4, k5, k6, cell_L, ntrans, trans,
                                                    cut2, cn_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB H1): periodic H0/Pulay gradient, see GpuScfBackend.
    bool h0PulayGradientPeriodic(int nat, const double* xyz_bohr, const double* se, const double* v_ao,
                                 const double* v_dp, const double* v_qp, const double* we, int ncol,
                                 const double* cell_L, int ntrans, const double* trans, double cut2, bool multipole,
                                 bool want_virial, double* grad_out, double* dEdcn_out, double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->h0PulayGradientPeriodic(nat, xyz_bohr, se, v_ao, v_dp, v_qp, we, ncol, cell_L, ntrans, trans,
                                              cut2, multipole, want_virial, grad_out, dEdcn_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB C1): periodic D4 CN chain rule, see GpuScfBackend.
    bool d4CnFoldPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* en, const double* dEdcn,
                          double kn, double k4, double k5, double k6, const double* cell_L, int ntrans,
                          const double* trans, double cut2, bool want_virial, double* grad_out,
                          double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->d4CnFoldPeriodic(nat, xyz_bohr, rcov, en, dEdcn, kn, k4, k5, k6, cell_L, ntrans, trans, cut2,
                                       want_virial, grad_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G5c): periodic CN chain rule, see GpuScfBackend.
    bool cnChainGradientPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* dEdcn,
                                 const double* cell_L, int ntrans, const double* trans, double cut2, bool gfn1,
                                 bool want_virial, double* grad_out, double* vir9_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->cnChainGradientPeriodic(nat, xyz_bohr, rcov, dEdcn, cell_L, ntrans, trans, cut2, gfn1,
                                              want_virial, grad_out, vir9_out);
    }
    // Claude Generated (Nov 2026, WP-PERIODIC-XTB G4b): periodic in-SCF D4 dE/dq, see GpuScfBackend.
    bool beginDispersionImages(int nat, const double* cell_L, int ntrans, const double* trans, double cut2) override
    {
        if (!m_ctx) return false;
        return m_ctx->beginDispersionImages(nat, cell_L, ntrans, trans, cut2);
    }
    bool dispersionDedqPeriodic(int nat, const double* W, const double* dWq, double* dEdq_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->dispersionDedqPeriodic(nat, W, dWq, dEdq_out);
    }

    bool gradientTailDevice(int nat, bool is_gfn2, bool with_mp, const double* xyz_bohr, const double* dEdcn,
                            const double* rcov_au, const double* q_at, const double* dp_at, const double* qp_at,
                            const double* mrad, const double* cn, const double* rad, const double* vcn,
                            double dmp3, double dmp5, double shift, double kexp, double rmax,
                            double* grad_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->gradientTailDevice(nat, is_gfn2, with_mp, xyz_bohr, dEdcn, rcov_au, q_at, dp_at, qp_at, mrad,
                                         cn, rad, vcn, dmp3, dmp5, shift, kexp, rmax, grad_out);
    }
    bool d4CovalentCnDevice(int nat, const int* Z, const double* xyz_bohr, const double* rad, const double* en,
                            double kn, double k4, double k5, double k6, double cutoff,
                            double* cn_out) override
    {
        return m_ctx && m_ctx->d4CovalentCnDevice(nat, Z, xyz_bohr, rad, en, kn, k4, k5, k6, cutoff, cn_out);
    }
    bool downloadCn(double* cn_out, int nat) override
    {
        return m_ctx && cn_out && nat == m_nat && m_ctx->downloadCn(cn_out);
    }
    bool repulsionEnergyDevice(int nat, bool is_gfn2, const int* z, const double* xyz_bohr, const double* alpha,
                               const double* zeff, double kexp, double rexp, double kexp_light,
                               double* energy_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->repulsionEnergyDevice(nat, is_gfn2, z, xyz_bohr, alpha, zeff, kexp, rexp, kexp_light,
                                            energy_out);
    }
    bool d3DispersionDevice(int nat, const int* Z, const double* xyz_ang, int nt, const int* atom_type,
                            const double* c6tab, const double* r6tab, const int* nref_tab,
                            const double* refcn_tab, const double* rcov_ang, int nrcov,
                            double s6, double s8, double a1, double a2, double k1, double k2,
                            double cn_cut_ang, double bohr_per_ang, double fold_unit,
                            bool need_gradient, double* energy_out, double* grad_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->d3DispersionDevice(nat, Z, xyz_ang, nt, atom_type, c6tab, r6tab, nref_tab, refcn_tab,
                                         rcov_ang, nrcov, s6, s8, a1, a2, k1, k2, cn_cut_ang, bohr_per_ang,
                                         fold_unit, need_gradient, energy_out, grad_out);
    }
    bool d4PostScfDevice(int nat, const double* q_at, bool with_atm, double s9, double a1, double a2, double alp,
                         double atm_cutoff, double cn_cutoff, const double* rad, const double* en, double kn,
                         double k4, double k5, double k6, double* energy_out, double* grad_out,
                         double* dEdq_out) override
    {
        if (!m_ctx) return false;
        return m_ctx->d4PostScfDevice(nat, q_at, with_atm, s9, a1, a2, alp, atm_cutoff, cn_cutoff, rad, en,
                                      kn, k4, k5, k6, energy_out, grad_out, dEdq_out);
    }

    // ---- Device D4 reference weights from resident q_at (Stage 6, S6.2b) ---
    bool beginDispersionWeights(const std::vector<double>& cn, const std::vector<double>& gi,
                                const std::vector<double>& zeff, const std::vector<double>& refcn,
                                const std::vector<double>& refcovcn, const std::vector<double>& refq,
                                const std::vector<int>& nref) override
    {
        if (!m_ctx || cn.empty()) return false;
        return m_ctx->beginDispersionWeights(static_cast<int>(cn.size()), cn.data(), gi.data(),
                                             zeff.data(), refcn.data(), refcovcn.data(),
                                             refq.data(), nref.data());
    }

    // ---- Fully device-resident SCF loop (Stage 6, S6.5) -------------------
    bool supportsResidentLoop() const override { return true; }

    // Wavefunction / SCF state file (Claude Generated)
    bool supportsScfState() const override { return true; }
    bool residentGetState(Vector& q_sh, Vector& q_at, Eigen::MatrixXd& dp_at, Eigen::MatrixXd& qp_at,
                          BroydenMixer::State& mixer) override
    {
        if (!m_ctx || !m_ctx->residentLoopInput(q_sh.data(), q_at.data(), dp_at.size() ? dp_at.data() : nullptr,
                                                qp_at.size() ? qp_at.data() : nullptr))
            return false;
        std::vector<double> x, f, df, u;
        if (!m_ctx->broydenGetState(mixer.iter, x, f, df, u)) return false;
        const Eigen::Index N = static_cast<Eigen::Index>(x.size());
        const size_t M = df.size() / x.size();
        mixer.vin_last = Eigen::Map<const Eigen::VectorXd>(x.data(), N);
        mixer.F_last = Eigen::Map<const Eigen::VectorXd>(f.data(), N);
        mixer.dF.clear(); mixer.u.clear();
        for (size_t k = 0; k < M; ++k) {
            mixer.dF.emplace_back(Eigen::Map<const Eigen::VectorXd>(df.data() + k * N, N));
            mixer.u.emplace_back(Eigen::Map<const Eigen::VectorXd>(u.data() + k * N, N));
        }
        mixer.w.assign(M, 1.0);
        return true;
    }
    bool residentSetMixer(const BroydenMixer::State& mixer) override
    {
        if (!m_ctx) return false;
        const int N = static_cast<int>(mixer.vin_last.size()), M = static_cast<int>(mixer.dF.size());
        std::vector<double> df, u;
        for (int k = 0; k < M; ++k) {
            df.insert(df.end(), mixer.dF[k].data(), mixer.dF[k].data() + N);
            u.insert(u.end(), mixer.u[k].data(), mixer.u[k].data() + N);
        }
        return m_ctx->broydenSetState(mixer.iter, N, M, mixer.vin_last.data(), mixer.F_last.data(), df.data(), u.data());
    }

    bool beginResidentLoop(const Vector& q_sh0, const Eigen::MatrixXd& dp_at0,
                           const Eigen::MatrixXd& qp_at0, const Vector& q_at0,
                           const Vector& n0_sh, const Vector& n0_at,
                           double Tele, double n_elec, int nocc_pairs,
                           double alpha, int max_hist, double w0) override
    {
        if (!m_ctx) return false;
        const int nsh = static_cast<int>(q_sh0.size());
        const int nat = static_cast<int>(q_at0.size());
        const int nao = m_n;
        if (nsh <= 0 || nat <= 0 || nao <= 0) return false;
        return m_ctx->beginResidentLoop(nsh, nat, nao, Tele, n_elec, nocc_pairs,
                                        q_sh0.data(), dp_at0.data(), qp_at0.data(), q_at0.data(),
                                        n0_sh.data(), n0_at.data(), alpha, max_hist, w0);
    }

    bool supportsResidentLoopGfn1() const override { return true; }
    bool beginResidentLoopGfn1(const Vector& q_sh0, const Vector& q_at0, const Vector& n0_sh,
                               const Vector& n0_at, const std::vector<double>& gamma3_at,
                               double Tele, double n_elec, int nocc_pairs,
                               double alpha, int max_hist, double w0) override
    {
        if (!m_ctx) return false;
        const int nsh = static_cast<int>(q_sh0.size());
        const int nat = static_cast<int>(q_at0.size());
        if (nsh <= 0 || nat <= 0 || m_n <= 0 || static_cast<int>(gamma3_at.size()) != nat) return false;
        return m_ctx->beginResidentLoopGfn1(nsh, nat, m_n, Tele, n_elec, nocc_pairs, q_sh0.data(), q_at0.data(),
                                            n0_sh.data(), n0_at.data(), gamma3_at.data(), alpha, max_hist, w0);
    }

    bool setResidentOpenShell(double n_alpha, double n_beta) override
    {
        return m_ctx && m_ctx->setResidentOpenShell(n_alpha, n_beta);
    }

    bool residentScfStep(bool fp32, double& dq, double& e_band, double& e_coulomb,
                         double& e_third, double& e_multipole) override
    {
        if (!m_ctx) return false;
        return m_ctx->residentScfStep(fp32, &dq, &e_band, &e_coulomb, &e_third, &e_multipole);
    }
    double residentLastDqSumSq() const override { return m_ctx ? m_ctx->lastDqSumSq() : -1.0; }

    // ---- Broyden seed preconditioner in the resident loop (Claude Generated, Oct 2026) ----
    bool supportsResidentPreconditioner() const override { return true; }
    // Claude Generated (Oct 2026, parity item C1): the GFN1 resident loop mixes the shell charges alone through the same
    // device Broyden (broydenBegin(nsh)), the blocks and indices of M are layout-neutral, so GFN1 takes M as well.
    bool supportsResidentPreconditionerGfn1() const override { return true; }
    unsigned long long residentPreconditionerTag() const override
    {
        return m_ctx ? m_ctx->broydenPreconditionerTag() : 0;
    }
    bool multiGpuScfSplit(int nao) const override { return m_ctx && m_ctx->multiGpuScfSplit(nao); }
    bool residentSetPreconditioner(const curcuma::xtb::GpuPrecondFlat* data, unsigned long long tag,
                                   curcuma::xtb::GpuBroydenGuardFn guard, bool keep, bool best) override
    {
        if (!m_ctx) return false;
        if (!data) return m_ctx->broydenSetPreconditioner(nullptr, tag, std::move(guard), keep, best);
        XtbGpuContext::BroydenPrecond pc;
        pc.N = data->N;
        pc.nblocks = data->nblocks();
        pc.max_dim = data->max_dim;
        pc.idx_off = data->idx_off.data();
        pc.idx = data->idx.data();
        pc.b_off = data->b_off.data();
        pc.B = data->B.data();
        pc.fallback = data->fallback.data();
        if (static_cast<int>(data->fallback.size()) != data->N) return false;
        return m_ctx->broydenSetPreconditioner(&pc, tag, std::move(guard), keep, best);
    }

    bool residentLoopCharges(Vector& q_sh, Vector& q_at, Eigen::MatrixXd& dp_at,
                             Eigen::MatrixXd& qp_at, Vector& eps) override
    {
        if (!m_ctx) return false;
        const bool ok = m_ctx->residentLoopCharges(q_sh.data(), q_at.data(), dp_at.data(),
                                                   qp_at.data(), eps.data());
        reportDistributedEigensolver();
        const std::string dens = m_ctx ? m_ctx->densityDevicesStatus() : std::string();
        if (!dens.empty() && dens != m_dens_reported) {
            m_dens_reported = dens;
            if (dens.rfind("failed", 0) == 0)
                CurcumaLogger::warn("GPU distributed density " + dens);
            else if (CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info("GPU distributed density: " + dens);
        }
        return ok;
    }

    // Claude Generated (Sep 2026, multi-GPU step 3): say whether the multi-GPU eigensolve ran
    // (info at verbosity 2) or why it did not (warning). Called at the end of every SCF.
    void reportDistributedEigensolver()
    {
        const std::string dist = m_ctx ? m_ctx->distributedEigensolverStatus() : std::string();
        if (dist.empty() || dist == m_dist_reported) return;
        m_dist_reported = dist;
        // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md G2-7): every status that means "not
        // (fully) distributed" or "slower library" is a warning and a counted GPU fallback, not an
        // info line at verbosity 2 - batch workers and default runs never showed them.
        const bool degraded = dist.rfind("unavailable", 0) == 0 || dist.find("failed") != std::string::npos
            || dist.find("needs one more") != std::string::npos || dist.find("stays on") != std::string::npos
            || dist.find("only FP64") != std::string::npos;
        if (degraded) {
            CurcumaLogger::warn("GPU multi-GPU eigensolver " + dist);
            curcuma::reportGpuFallback("multi-GPU eigensolver not (fully) used", dist);
        } else if (dist.rfind("cusolverMg", 0) == 0) {
            CurcumaLogger::warn("GPU multi-GPU eigensolver: " + dist
                + " - cusolverMg is the fallback library (FP64 only, slower than cuSOLVERMp)");
            curcuma::reportGpuFallback("multi-GPU eigensolver on cusolverMg instead of cuSOLVERMp", dist);
        } else if (CurcumaLogger::get_verbosity() >= 2) {
            CurcumaLogger::info("GPU multi-GPU eigensolver: " + dist);
        }
        const std::string degr = m_ctx ? m_ctx->distributedEigensolverDegradation() : std::string();
        if (!degr.empty() && degr != m_degr_reported) {
            m_degr_reported = degr;
            CurcumaLogger::warn("GPU multi-GPU eigensolver: " + degr);
            curcuma::reportGpuFallback("multi-GPU eigensolver partly on one device", degr);
        }
    }

    // ---- Full device GFN2 potential build (Stage 5, Part B3/B4) -----------
    bool supportsDevicePotential() const override { return true; }

    bool beginPotential(int nat, int nsh,
                        const double* amat_sd, const double* amat_dd, const double* amat_sq,
                        const double* dkernel, const double* qkernel, const double* gamma3) override
    {
        if (!m_ctx) return false;
        return m_ctx->beginPotential(nat, nsh, amat_sd, amat_dd, amat_sq,
                                     dkernel, qkernel, gamma3);
    }

    bool supportsOnTheFlyMultipole() const override { return true; }
    bool preferOnTheFlyMultipole() const override { return m_ctx && m_ctx->pairKernels(); }
    bool supportsStoredMultipoleOnDevice() const override { return true; }
    bool beginPotentialStored(int nat, int nsh, const double* xyz_bohr, const double* mrad, double dmp3,
                              double dmp5, const double* dkernel, const double* qkernel,
                              const double* gamma3) override
    {
        if (!m_ctx) return false;
        return m_ctx->beginPotentialStored(nat, nsh, xyz_bohr, mrad, dmp3, dmp5, dkernel, qkernel, gamma3);
    }
    std::string lastError() const override { return m_ctx ? m_ctx->lastError() : std::string(); }
    bool periodicGammaResident(int nsh) const override { return m_ctx && m_ctx->periodicGammaResident(nsh); }
    bool downloadConvergedPotentials(Vector& v_sh, Vector& v_at, Eigen::MatrixXd& v_dp, Eigen::MatrixXd& v_qp) override
    {
        // sized by the caller (nsh, nat); the context checks them against its loop dimensions
        if (!m_ctx || v_sh.size() <= 0 || v_at.size() <= 0 || v_dp.rows() != 3 || v_qp.rows() != 6
            || v_dp.cols() != v_at.size() || v_qp.cols() != v_at.size()) return false;
        if (!m_ctx->residentLoopDims(static_cast<int>(v_sh.size()), static_cast<int>(v_at.size()))) return false;
        return m_ctx->downloadConvergedPotentials(v_sh.data(), v_at.data(), v_dp.data(), v_qp.data());
    }
    bool beginPotentialPeriodic(int nat, int nsh, const double* dkernel, const double* qkernel,
                                const double* gamma3) override
    {
        return m_ctx && m_ctx->beginPotentialPeriodic(nat, nsh, dkernel, qkernel, gamma3);
    }
    bool beginPotentialOnTheFly(int nat, int nsh, const double* xyz_bohr, const double* mrad,
                                double dmp3, double dmp5, const double* dkernel,
                                const double* qkernel, const double* gamma3) override
    {
        if (!m_ctx) return false;
        return m_ctx->beginPotentialOnTheFly(nat, nsh, xyz_bohr, mrad, dmp3, dmp5,
                                             dkernel, qkernel, gamma3);
    }

    // WP4b: in-SCF implicit solvation on the device potential path.
    bool supportsDeviceSolvation() const override { return true; }
    bool beginSolvation(int nat, const double* born_mat) override
    {
        if (!m_ctx) return false;
        return m_ctx->beginSolvation(nat, born_mat);
    }

    /// Claude Generated (Dec 2026): run on Intel GPUs only; CUDA keeps the host terms on the host. CURCUMA_GPU_HOST_POTENTIAL=1 as well.
    static bool deviceHostTerms()
    {
#ifdef USE_SYCL
        static const bool off = [] { const char* e = std::getenv("CURCUMA_GPU_HOST_POTENTIAL"); return e && *e == '1'; }();
        return !off;
#else
        return false;
#endif
    }
    bool supportsDeviceSolvationGfn1() const override { return deviceHostTerms(); }
    bool beginSolvationGfn1(int nat, const double* born_mat, const double* v_shift) override
    {
        return m_ctx && m_ctx->beginSolvation(nat, born_mat, v_shift);
    }
    bool supportsPotentialDownload() const override { return deviceHostTerms(); }
    bool potentialFromDevice(const Vector& q_sh, const Eigen::MatrixXd& dp_at, const Eigen::MatrixXd& qp_at, const std::vector<double>& W,
                             const std::vector<double>& dWq, Vector& v_sh, Vector& v_at, Eigen::MatrixXd& v_dp, Eigen::MatrixXd& v_qp) override
    {
        if (!m_ctx || m_n <= 0 || m_nat <= 0) return false;
        v_sh.resize(q_sh.size());
        v_at.resize(m_nat);
        v_dp.resize(3, m_nat);
        v_qp.resize(6, m_nat);
        return m_ctx->residentPotential(q_sh.data(), dp_at.data(), qp_at.data(), W.data(), dWq.data(), m_n,
                                        v_sh.data(), v_at.data(), v_dp.data(), v_qp.data());
    }

    bool solvePotential(const Vector& q_sh, const Eigen::MatrixXd& dp_at,
                        const Eigen::MatrixXd& qp_at, const std::vector<double>& W,
                        const std::vector<double>& dWq, Vector& eps,
                        bool fp32 = false, int n_eig = 0) override
    {
        if (!m_ctx || m_n <= 0) return false;
        eps.resize(m_n);
        // dp_at/qp_at are Eigen::MatrixXd (column-major): .data() is [k + j*rows].
        return m_ctx->residentSolvePotential(q_sh.data(), dp_at.data(), qp_at.data(),
                                             W.data(), dWq.data(), m_n, eps.data(), fp32, n_eig);
    }

private:
    bool m_channels = false;   ///< useSpinChannels
    XtbGpuContext* m_ctx = nullptr;
    int            m_n   = 0;
    int            m_nat = 0;
    curcuma::xtb::GpuBasisFlat m_bf;
    curcuma::xtb::GpuH0Flat    m_hf;
    bool           m_fallback_warned = false;
    bool           m_storage_reported = false;
    std::string    m_dist_reported;
    std::string    m_degr_reported;
    std::string    m_dens_reported;
};

} // namespace

// Public factory (Stage 4 validation, Claude Generated): build a device-resident
// SCF+gradient backend over an existing context, so a bare XTB can be driven on
// the GPU path from a test without the full XtbGpuComputationalMethod wrapper.
std::unique_ptr<curcuma::xtb::GpuScfBackend>
createXtbGpuScfBackend(curcuma::xtb::gpu::XtbGpuContext* ctx)
{
    return std::make_unique<XtbGpuScfBackend>(ctx);
}

XtbGpuComputationalMethod::XtbGpuComputationalMethod(MethodType method, const json& config)
    : XtbGpuAdapter(method, config, "GPU", "CUDA device")
{
    if (!gpuActive()) return;   // the adapter already warned; the CPU path stands

    // The dense XTB exists at construction; when a large_system_mode driver is active
    // solver() is the (unused) dense instance, so the hooks below are harmless there
    // (GPU + large_system_mode is not yet wired and runs on the CPU fragment driver).
    if (curcuma::xtb::XTB* xtb = cpuSolver()) {
        XtbGpuContext* ctx = context();

        // Claude Generated (Sep 2026): `-gpu_memory_check false` skips the pre-allocation
        // estimate (e.g. when the estimate is too conservative for a card that just fits).
        if (config.contains("gpu_memory_check")) {
            const auto& v = config["gpu_memory_check"];
            const bool on = v.is_boolean() ? v.get<bool>()
                          : v.is_number()  ? v.get<double>() != 0.0
                          : !(v.is_string() && (v.get<std::string>() == "false" || v.get<std::string>() == "0"));
            ctx->setMemoryCheck(on);
        }
        // Claude Generated (Sep 2026): `-gpu_sparse_integrals auto|on|off` - screened pair
        // storage for S/H0/multipole integrals (auto = when < 50 % of the AO pairs survive).
        if (config.contains("gpu_sparse_integrals")) {
            const auto& v = config["gpu_sparse_integrals"];
            std::string m = v.is_string() ? v.get<std::string>() : (v.is_boolean() ? (v.get<bool>() ? "on" : "off") : "auto");
            ctx->setSparseIntegrals(m == "on" || m == "true" || m == "sparse" ? 2
                                    : (m == "off" || m == "false" || m == "dense") ? 0 : 1);
        }

        auto num = [&](const char* key, double def) {
            if (!config.contains(key)) return def;
            const auto& x = config[key];
            if (x.is_number()) return x.get<double>();
            if (x.is_string()) { try { return std::stod(x.get<std::string>()); } catch (...) {} }
            return def;
        };

        // Claude Generated (Sep 2026, multi-GPU step 3; default ON per operator decision):
        // multi-GPU eigensolve of the resident SCF, `-gpu_eigensolver_devices all|0,1,2,3|none`.
        // With more than one visible device it defaults to ALL of them - unless this calculation
        // runs inside a batch worker that leased one device (then every worker already owns a
        // device and must not grab the others).
        // Both multi-GPU paths only engage from gpu_eigensolver_min_nao / gpu_density_min_nao
        // (4000) basis functions up; below that they cost more than they save.
        // See docs/GPU_TUNING.md for the measured numbers.
        //
        // Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md G2-2/G2-3): which devices "all" means
        // and when the split is allowed at all.
        //  - "all"/"auto"/default = the device pool (-gpu_devices) when one is configured, else
        //    every visible device. It used to be every visible device regardless of -gpu_devices,
        //    so a single large run on a shared node put ranks on GPUs the user had excluded.
        //  - An explicit -gpu_device N (not the pool's automatic choice, gpu_device_auto) keeps the
        //    default split off: the user asked for one card.
        //  - A batch worker holding a lease never splits, not even on an explicit flag: every
        //    worker would otherwise build NCCL communicators over all GPUs. The flag is ignored
        //    with a warning and counted as a GPU fallback.
        const int leased = curcuma::leasedGpuDevice();
        const auto& pool = curcuma::GpuDevicePool::instance();
        const std::vector<int> pool_devices = pool.active() ? pool.devices() : std::vector<int>{};
        const bool auto_device = config.contains("gpu_device_auto") && config["gpu_device_auto"].is_boolean()
            && config["gpu_device_auto"].get<bool>();
        const bool user_pinned = leased < 0 && config.contains("gpu_device") && !auto_device;
        const int usable = pool_devices.empty() ? XtbGpuContext::deviceCount()
                                                : static_cast<int>(pool_devices.size());
        const bool several_devices = usable > 1 && leased < 0 && !user_pinned;
        auto push_all = [&](std::vector<int>& devs) {
            if (pool_devices.empty()) devs.push_back(-1);   // the context expands -1 to every visible device
            else devs.insert(devs.end(), pool_devices.begin(), pool_devices.end());
        };
        auto split_requested = [&](const char* key) {
            if (!config.contains(key)) return false;
            const auto& v = config[key];
            if (v.is_array()) return !v.empty();
            if (!v.is_string()) return false;
            const std::string x = v.get<std::string>();
            return !x.empty() && x != "none" && x != "off";
        };
        m_split_explicit = leased < 0 && (split_requested("gpu_eigensolver_devices") || split_requested("gpu_density_devices"));
        m_split_implicit = several_devices && !m_split_explicit;
        for (const char* key : { "gpu_eigensolver_devices", "gpu_density_devices" }) {
            if (leased >= 0 && split_requested(key)) {
                CurcumaLogger::warn(fmt::format("-{} ignored: this calculation is a batch worker on "
                                                "leased device {}; batch workers do not split one molecule", key, leased));
                curcuma::reportGpuFallback(std::string("-") + key + " ignored in a batch worker",
                                           "device " + std::to_string(leased));
            }
        }
        if (leased < 0 && (config.contains("gpu_eigensolver_devices") || several_devices)) {
            std::vector<int> devs;
#ifdef USE_SYCL
            std::string spec = "none";   // no such solver for Intel GPUs: asked for by default it was a counted fallback, an error with -gpu_strict
#else
            std::string spec = "all";
#endif
            if (config.contains("gpu_eigensolver_devices")) {
                const auto& v = config["gpu_eigensolver_devices"];
                spec = v.is_string() ? v.get<std::string>() : std::string();
                if (v.is_array()) {
                    spec.clear();
                    for (const auto& d : v) if (d.is_number()) devs.push_back(static_cast<int>(d.get<double>()));
                }
            }
            if (spec == "all" || spec == "auto") {
                push_all(devs);
            } else if (!spec.empty() && spec != "none" && spec != "off") {
                std::stringstream ss(spec);
                for (std::string tok; std::getline(ss, tok, ',');) {
                    try { devs.push_back(std::stoi(tok)); } catch (...) {
                        CurcumaLogger::warn("gpu_eigensolver_devices: cannot parse '" + tok + "'");
                    }
                }
            }
            std::string backend = "auto";
            if (config.contains("gpu_eigensolver_backend") && config["gpu_eigensolver_backend"].is_string())
                backend = config["gpu_eigensolver_backend"].get<std::string>();
            bool fp32 = true;
            if (config.contains("gpu_eigensolver_fp32")) {
                const auto& x = config["gpu_eigensolver_fp32"];
                fp32 = x.is_boolean() ? x.get<bool>()
                     : x.is_number()  ? x.get<double>() != 0.0
                     : !(x.is_string() && (x.get<std::string>() == "false" || x.get<std::string>() == "0"));
            }
            bool verify = true;
            if (config.contains("gpu_eigensolver_verify")) {
                const auto& x = config["gpu_eigensolver_verify"];
                verify = x.is_boolean() ? x.get<bool>()
                       : x.is_number()  ? x.get<double>() != 0.0
                       : !(x.is_string() && (x.get<std::string>() == "false" || x.get<std::string>() == "0"));
            }
            if (!devs.empty())
                ctx->setDistributedEigensolver(devs, backend,
                                               static_cast<int>(num("gpu_eigensolver_block", 128)),
                                               static_cast<int>(num("gpu_eigensolver_min_nao", 4000)),
                                               fp32, verify);
        }

        // Claude Generated (Sep 29, 2026): -scf_pseudo_diag - FP32 SCF steps rotate the previous
        // eigenvectors instead of diagonalising (docs/GFN2_GPU_COST_PLAN.md stage 2).
        {
            // SCF keys arrive in the xtb scope (-xtb.scf_pseudo_diag / the flat flag routed there).
            auto scfval = [&](const char* key) -> const json* {
                if (config.contains("xtb") && config["xtb"].is_object() && config["xtb"].contains(key))
                    return &config["xtb"][key];
                return config.contains(key) ? &config[key] : nullptr;
            };
            auto scfnum = [&](const char* key, double def) {
                const json* x = scfval(key);
                if (!x) return def;
                if (x->is_number()) return x->get<double>();
                if (x->is_string()) { try { return std::stod(x->get<std::string>()); } catch (...) {} }
                return def;
            };
            bool pseudo = true;   // Oct 15, 2026: default on (PARAM scf_pseudo_diag)
            if (const json* x = scfval("scf_pseudo_diag"))
                pseudo = x->is_boolean() ? x->get<bool>()
                       : x->is_number()  ? x->get<double>() != 0.0
                       : (x->is_string() && (x->get<std::string>() == "true" || x->get<std::string>() == "1"));
            bool pseudo64 = true;   // from 250 basis functions on: Intel GPUs, CUDA since Dec 28, 2026 (docs/SQM_SYCL.md)
            ctx->setPseudoFp64MinNao(scfval("scf_pseudo_diag_fp64") ? 0 : 250);
            // Early FP32 step with the stricter gates; CUDA too since Jan 2027 (RTX A4500). An explicit limit is taken as it is.
            if (!scfval("scf_pseudo_diag_max_dq")) ctx->setPseudoEarlyMaxDq(1.5);
            if (const json* x = scfval("scf_pseudo_diag_fp64"))
                pseudo64 = x->is_boolean() ? x->get<bool>()
                         : x->is_number()  ? x->get<double>() != 0.0
                         : (x->is_string() && (x->get<std::string>() == "true" || x->get<std::string>() == "1"));
            ctx->setPseudoDiagonalisation(pseudo, scfnum("scf_pseudo_diag_max_dq", 0.3),
                                          static_cast<int>(scfnum("scf_pseudo_diag_max_steps", 12)), pseudo64);
        }

        // Claude Generated (Dec 27, 2026): `-gpu_pair_kernels auto|on|off`, auto = on (CUDA since Dec 27, 2026).
        {
            const json* x = (config.contains("xtb") && config["xtb"].is_object() && config["xtb"].contains("gpu_pair_kernels"))
                ? &config["xtb"]["gpu_pair_kernels"]
                : (config.contains("gpu_pair_kernels") ? &config["gpu_pair_kernels"] : nullptr);
            const std::string v = !x ? "auto" : x->is_boolean() ? (x->get<bool>() ? "on" : "off") : x->is_string() ? x->get<std::string>() : "?";
            if (v == "on" || v == "true") ctx->setPairKernels(true);
            else if (v == "off" || v == "false") ctx->setPairKernels(false);
            else if (v != "auto")
                CurcumaLogger::warn(fmt::format("{}: unknown gpu_pair_kernels '{}' (auto|on|off), using auto", getMethodName(), v));
        }

        // Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): strategy of the full FP64 eigensolves of the periodic SCF
        // (-xtb.gpu_eigen_strategy auto|fp64_direct|fp32_refine|emulated; CURCUMA_GPU_EIGEN_STRATEGY overrides it for
        // tests). Chosen from the device attributes only; acts only while XTB enables it (SCF with a unit cell).
        {
            std::string req = "auto";
            const json* x = (config.contains("xtb") && config["xtb"].is_object() && config["xtb"].contains("gpu_eigen_strategy"))
                ? &config["xtb"]["gpu_eigen_strategy"]
                : (config.contains("gpu_eigen_strategy") ? &config["gpu_eigen_strategy"] : nullptr);
            if (x && x->is_string()) req = x->get<std::string>();
            if (const char* e = std::getenv("CURCUMA_GPU_EIGEN_STRATEGY"); e && *e) req = e;
            std::string why;
            int code = ctx->selectEigenStrategy(req, &why);
            if (code < 0) {
                CurcumaLogger::warn(fmt::format("{}: unknown gpu_eigen_strategy '{}' (auto|fp64_direct|fp32_refine|emulated), using auto",
                                                getMethodName(), req));
                code = ctx->selectEigenStrategy("auto", &why);
            }
            static const char* names[] = { "fp64_direct", "fp32_refine", "emulated" };
            if (code >= 0 && CurcumaLogger::get_verbosity() >= 2)
                CurcumaLogger::info(fmt::format("{}: periodic FP64 eigensolve strategy {} - {}", getMethodName(), names[code], why));
        }

        // Claude Generated (Sep 2026, multi-GPU): `-gpu_density_devices all|0,1,..|solver|none`
        // splits the screened-pattern density of the resident SCF over several GPUs (exact, see
        // XtbGpuContext::densityPatternDistributed). "solver" reuses the eigensolver's devices.
        // Defaults to all visible devices under the same condition as the eigensolve above.
        // Intel GPUs (Claude Generated, Dec 27, 2026): only on request. The split uses the FP64 pattern kernel; the block products of one card
        // (densityPatternBlocks) are ten times as fast, and the default made MD steps of 2820 atoms 58 (gfn2) to 85 % (gfn1) longer.
#ifdef USE_SYCL
        const bool density_split = config.contains("gpu_density_devices");
#else
        const bool density_split = config.contains("gpu_density_devices") || several_devices;
#endif
        if (leased < 0 && density_split) {
            std::vector<int> devs;
            std::string spec = "all";
            if (config.contains("gpu_density_devices")) {
                const auto& v = config["gpu_density_devices"];
                spec = v.is_string() ? v.get<std::string>() : std::string();
                if (v.is_array()) {
                    spec.clear();
                    for (const auto& d : v) if (d.is_number()) devs.push_back(static_cast<int>(d.get<double>()));
                }
            }
            if (spec == "all" || spec == "auto") {
                push_all(devs);
            } else if (spec == "solver" && config.contains("gpu_eigensolver_devices")
                       && config["gpu_eigensolver_devices"].is_string()) {
                const std::string es = config["gpu_eigensolver_devices"].get<std::string>();
                if (es == "all" || es == "auto") {
                    push_all(devs);
                } else {
                    std::stringstream ss(es);
                    for (std::string tok; std::getline(ss, tok, ',');) {
                        try { devs.push_back(std::stoi(tok)); } catch (...) {}
                    }
                }
            } else if (!spec.empty() && spec != "none" && spec != "off") {
                std::stringstream ss(spec);
                for (std::string tok; std::getline(ss, tok, ',');) {
                    try { devs.push_back(std::stoi(tok)); } catch (...) {
                        CurcumaLogger::warn("gpu_density_devices: cannot parse '" + tok + "'");
                    }
                }
            }
            if (!devs.empty())
                ctx->setDensityDevices(devs, static_cast<int>(num("gpu_density_min_nao", 4000)));
        }

        // large_system_mode local (Claude Generated, Dec 2026): the SCF stays on the host's blocks of atom pairs; only the
        // conjugate-gradient steps of the localised orbitals run on the device. No device eigensolver, no resident loop.
        {
            const json& own = config.contains("xtb") && config["xtb"].is_object() && config["xtb"].contains("large_system_mode") ? config["xtb"] : config;
            if (own.value("large_system_mode", std::string("none")) == "local") {
                std::string why;
                if (auto device = gpu_plugin::createXtbLocalCg(
#ifdef USE_SYCL
                        "sycl",
#else
                        "cuda",
#endif
                        why)) {
                    xtb->setLocalCgDevice(std::move(device));
                    CurcumaLogger::info(fmt::format("{}: large_system_mode local, correction steps on the GPU, everything else on the CPU", getMethodName()));
                } else
                    CurcumaLogger::warn(fmt::format("{}: large_system_mode local stays on the CPU: {}", getMethodName(), why));
                return;
            }
        }

        // Stage 1: install the GPU eigensolver. solveEigen() delegates the per-iteration
        // generalized eigenproblem (F, S=L·Lᵀ)→(C, eps) to the device; everything else
        // (integrals, Fock build, density, gradient) still runs on the CPU pipeline.
        // CUDA-SPECIFIC: cuSOLVER takes the Cholesky factor L directly.
        xtb->setExternalEigensolver(
            [ctx](const Matrix& F, const Eigen::MatrixXd& L,
                  Matrix& C, Vector& eps) -> bool {
                const int n = static_cast<int>(F.rows());
                if (n <= 0 || L.rows() != n || L.cols() != n)
                    return false;
                // cuSOLVER/cuBLAS are column-major. F (row-major Matrix) is
                // symmetric, so its buffer already reads as column-major F.
                // The eigenvectors come back column-major in Ccm; assigning to
                // the row-major m_wfn.C (C) lets Eigen transpose-convert, values
                // preserved. eps is a plain vector (no storage-order ambiguity).
                Eigen::MatrixXd Fcm = F;     // guaranteed contiguous column-major
                Eigen::MatrixXd Ccm(n, n);   // column-major eigenvector output
                eps.resize(n);
                if (!ctx->solveGeneralizedEigenF64(Fcm.data(), L.data(), n,
                                                   Ccm.data(), eps.data()))
                    return false;
                C = Ccm;                     // col-major → row-major, values kept
                return true;
            });
        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format(
                "{}: GPU eigensolver active (cuSOLVER Dsyevd, FP64); "
                "SCF/integrals/gradient on CPU (Stage 1)", getMethodName()));

        // Stage 2: install the device-resident SCF backend. With the default
        // Broyden charge mixing, XTB::Calculation keeps H0/S/L and the
        // density/MO matrices on the device for the whole SCF (begin/solve/
        // density/finalize), so only length-nao vectors cross the bus each
        // iteration instead of the per-iteration Fock upload of Stage 1. GFN1
        // runs the isotropic loop (Stage 2a); GFN2 additionally keeps the
        // multipole integrals resident and adds the anisotropic Fock + atomic
        // moments on the device (Stage 2b). Non-Broyden modes keep the
        // Stage-1 eigensolver hook above.
        m_scf_backend = std::make_unique<XtbGpuScfBackend>(ctx);
        xtb->setGpuScfBackend(m_scf_backend.get());
        // WP-PERIODIC-XTB G1 (Claude Generated, Nov 2026): with a unit cell the host builds the periodic
        // S/H0/L, gamma and multipole integrals and uploads them through begin()/beginMultipole(); the device
        // runs the resident Fock/eigensolve/density/moments, the potential, dispersion, gradient and virial stay
        // on the host (XTB::Calculation gates every image-free device kernel with !m_pbc). CUDA only.
        xtb->setPeriodicDeviceScf(true);
        // CUDA-SPECIFIC: FP64 is ~1/64 of FP32 on consumer GPUs, so the per-iteration
        // FP64 eigensolve is the bottleneck. Default mixed precision ON for the GPU
        // path: far-from-convergence iterations solve in FP32, reverting to
        // FP64 near convergence (max|dq| < threshold) so the converged energy
        // stays FP64 (gpu_gfn{1,2}_validation @1e-8 holds). Claude Generated.
        // Claude Generated (Sep 2026, measured on H200): mixed precision is a CONSUMER-GPU trick.
        // Where FP64 runs at half the FP32 rate it does not pay - polymer_2x on an H200 NVL took
        // 5.29 s per FP32 iteration and 3.36 s per FP64 one - and it is worse than that: at
        // nao = 15444 the FP32 phase converged to a fixed point 1.1 kcal/mol off (dq 7.1e-6 while
        // the truth was 9.4e-3), so the SCF had to discover that through its FP64 check and spent
        // 42 iterations instead of 15. On such a device the default is therefore FP64 throughout;
        // -scf_mixed_precision true overrides it.
        // The user's own -scf_mixed_precision (applied by applyXtbScfConfig before this
        // point) wins over the device-class default. Claude Generated (Sep 2026): this used
        // to be an unconditional assignment, so the flag the message below advertises had
        // no effect on a full-rate-FP64 device.
        auto cfg_has = [&](const char* key) {
            return config.contains(key)
                || (config.contains("xtb") && config["xtb"].is_object() && config["xtb"].contains(key));
        };
        const bool fast_fp64 = ctx->deviceHasFastFp64();
        const bool mp_explicit = cfg_has("scf_mixed_precision") || cfg_has("mixed_precision");
        if (!mp_explicit) xtb->setMixedPrecision(!fast_fp64);
        if (fast_fp64 && !mp_explicit && CurcumaLogger::get_verbosity() >= 2)   // info() is level >= 2
            CurcumaLogger::info(fmt::format(
                "{}: {} has full-rate FP64 - mixed precision OFF by default "
                "(-scf_mixed_precision true to force it)", getMethodName(), ctx->deviceName()));
        // Claude Generated (Sep 2026, operator decision): on the GPU switch to FP64 only once
        // max|dq| < 1e-5 (CPU default stays 1e-3). Measured on polymer (1410 atoms, RTX A4500):
        // FP64 eigensolves 4 -> 1, SCF 6.7 -> 4.5 s, energy identical to 1e-12 Eh, gradient vs
        // CPU 2.6e-6 -> 7.0e-6 Eh/A (within the loose default scf_threshold). An explicit
        // -scf_fp32_threshold (or its alias fp32_threshold) wins. See docs/MULTI_GPU.md.
        // Claude Generated (Nov 2026): never below scf_threshold. Convergence is not accepted on an
        // FP32 step, so a switch point under scf_threshold (1e-5 against the 2e-5 default) makes
        // the SCF converge at the switch point and wastes the looser threshold.
        if (!cfg_has("scf_fp32_threshold") && !cfg_has("fp32_threshold"))
            xtb->setFp32ThresholdDevice(std::max(1.0e-5, xtb->scfConvergenceLimit()));   // Nov 2026: device loop only
        ctx->setPseudoOccupiedOnly(xtb->scfConvergenceLimit() >= 1.0e-6);   // Intel GPUs, see pseudoDiagStepOcc64

        if (CurcumaLogger::get_verbosity() >= 2)
            CurcumaLogger::info(fmt::format(
                "{}: GPU device-resident SCF backend active (Broyden; "
                "GFN1 Stage 2a, GFN2 Stage 2b)", getMethodName()));
    }
    // Default the host work to several cores (the SCF/gradient are on the GPU,
    // but the host integral build + per-iter potential are not). Overridden by
    // an explicit -threads via setThreadCount. Claude Generated.
    setThreadCount(0);
}

XtbGpuComputationalMethod::~XtbGpuComputationalMethod() = default;

// ---- CUDA-SPECIFIC override: host-thread default --------------------------
// Everything else in the ComputationalMethod interface is forwarded by XtbGpuAdapter.
// GPU_PERIODIC_GAPS A6 (Claude Generated, Nov 23, 2026): multi-GPU split with a unit cell. The periodic device stages
// and the FP32-refinement solve (refineEigenFP64) were built and measured for one device; the distributed eigensolver
// and the density split never ran with a cell. Explicit request: refused. Implicit default split: off for the cell.
bool XtbGpuComputationalMethod::setMolecule(const Mol& mol)
{
    if (mol.m_has_pbc && m_split_explicit) {
        const std::string msg = "native GFN with a unit cell on CUDA: the multi-GPU split (-gpu_eigensolver_devices / "
                                "-gpu_density_devices) was never run with a cell; use one device "
                                "(-gpu_eigensolver_devices none -gpu_density_devices none)";
        CurcumaLogger::error(msg);
        m_split_refused = true;
        m_split_message = msg;
        return false;
    }
    m_split_refused = false;
    if (mol.m_has_pbc && m_split_implicit && !m_split_disabled_for_cell && context() && context()->ok()) {
        context()->setDistributedEigensolver({}, "auto", 128, 4000, true, true);
        context()->setDensityDevices({});
        m_split_disabled_for_cell = true;
        if (CurcumaLogger::get_verbosity() >= 1)
            CurcumaLogger::info("CUDA: unit cell - the default multi-GPU eigensolver/density split is off (one device; "
                                "never run with a cell, docs/GPU_PERIODIC_GAPS.md A6)");
    }
    return XtbGpuAdapter<XtbGpuContext>::setMolecule(mol);
}

void XtbGpuComputationalMethod::setThreadCount(int threads)
{
    // On the GPU path the eigensolve + gradient run on the device, but the host
    // still does the per-geometry integral build and the per-iteration isotropic
    // potential. Those parallelise well, so default to several host cores when no
    // explicit -threads is given — otherwise a `-gpu cuda` run without `-threads`
    // runs that host work serial and loses to the threaded CPU. An explicit
    // -threads N (>1) is respected; capped at 8 (the host work stops scaling past
    // that for these sizes, and the device eigensolve is the real bottleneck).
    // Claude Generated.
    if (m_gpu && m_gpu->ok() && threads <= 1) {
        const unsigned hc = std::thread::hardware_concurrency();
        threads = (hc > 0) ? static_cast<int>(std::min(hc, 8u)) : 4;
    }
    m_cpu->setThreadCount(threads);
#ifdef USE_SYCL
    syclrtSetHostThreads(threads);   // tridiagonal part of the eigensolver, sycl/syclrt_eig.h
#endif
}

#endif // USE_CUDA
