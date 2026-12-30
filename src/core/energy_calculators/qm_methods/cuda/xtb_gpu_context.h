/*
 * <Native xTB GPU Context — cuSOLVER / cuBLAS handle + stream owner>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0.
 *
 * Claude Generated (2026-06): Device-side context for the native GFN1/GFN2 GPU
 * path. Owns one CUDA stream, a cuBLAS handle, and a cuSOLVER dense handle, all
 * bound to the same stream. A pimpl keeps every CUDA header out of the host
 * translation units that merely hold an XtbGpuContext (the method wrapper, the
 * factory), so only the .cu is compiled by nvcc.
 *
 * Stage 0 (current): the context only proves the build/link and performs the
 * device handshake. The numerical GPU kernels (eigensolve, SCF, integrals,
 * gradient) are added on this object in later stages.
 */

#pragma once

#ifdef USE_CUDA

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace curcuma {
namespace xtb {
namespace gpu {

/**
 * @brief Opaque CUDA context (cuSOLVER + cuBLAS + stream) for native xTB.
 *
 * Non-copyable; one instance per XtbGpuComputationalMethod. Construction is
 * non-throwing: if no usable CUDA device is present, ok() returns false and the
 * caller falls back to the CPU path. Claude Generated.
 */
class XtbGpuContext {
public:
    /// @param device CUDA device index to bind this context to; -1 = the calling thread's
    ///               current device (historical behaviour). An out-of-range index leaves
    ///               ok() false so the caller falls back to the CPU. Claude Generated (Sep 2026).
    explicit XtbGpuContext(int device = -1);
    ~XtbGpuContext();

    XtbGpuContext(const XtbGpuContext&) = delete;
    XtbGpuContext& operator=(const XtbGpuContext&) = delete;

    /// True once stream + cuBLAS + cuSOLVER handles are created on a real device.
    bool ok() const;

    /// Selected device name (e.g. "NVIDIA GeForce RTX 5080"); empty if none.
    std::string deviceName() const;

    /**
     * @brief True when this device's FP64 throughput is a HALF of its FP32 (datacenter parts),
     *        false for the 1:32 / 1:64 consumer and workstation parts.
     *
     * Decides whether the mixed-precision SCF pays: on an H200 the FP32 iterations were measured
     * SLOWER than the FP64 ones (5.29 vs 3.36 s on polymer_2x), while on an A4500 FP64 costs 4x
     * an FP32 iteration. Claude Generated (Sep 2026).
     */
    bool deviceHasFastFp64() const;

    /// Selected CUDA device id, or -1 if none.
    int deviceId() const;

    /// Make this context's device current on the CALLING thread (no-op when it already is).
    /// The CUDA current device is per host thread, so every entry point that may run on a
    /// different thread than the constructor (thread pools, MD workers) calls this first.
    /// Claude Generated (Sep 2026, multi-GPU).
    bool bindDevice() const;

    /// True if at least one CUDA device is visible (static probe, no allocation).
    static bool deviceAvailable();

    /// Number of visible CUDA devices (0 when none / no driver).
    static int deviceCount();

    /**
     * @brief Solve the generalized symmetric eigenproblem F C = S C ε on the GPU,
     * with S = L·Lᵀ, reusing the host-supplied lower Cholesky factor L.
     *
     * Reduction Ã = L⁻¹·F·L⁻ᵀ via two triangular solves (cublasDtrsm), standard
     * eigensolve cusolverDnDsyevd, back-transform C = L⁻ᵀ·C̃ via one more trsm —
     * the device analogue of the CPU "native" path (cuSOLVER has no standalone
     * sygst). All matrices are column-major, size n×n (F symmetric, L lower).
     * On success C holds the generalized eigenvectors (Cᵀ S C = I) and eps the
     * ascending eigenvalues. FP64. Returns false on any CUDA/cuSOLVER error.
     * Claude Generated (Stage 1).
     */
    bool solveGeneralizedEigenF64(const double* F_colmajor,
                                  const double* L_colmajor,
                                  int           n,
                                  double*       C_colmajor,
                                  double*       eps);

    /* ----- Device-resident GFN1 SCF (Stage 2) ---------------------------- *
     * These four calls keep H0, S, the Cholesky factor L and the per-iteration
     * density P and MO coefficients C RESIDENT on the device for one geometry,
     * so only length-n vectors cross the bus inside the SCF loop. All matrices
     * are column-major n×n; H0 and S are symmetric, so a row-major host buffer
     * may be passed unchanged. The driving SCF loop (mixing, energies,
     * occupation, convergence) stays on the host. Claude Generated. */

    /// Upload the geometry-constant H0, overlap S and lower Cholesky L (S=L·Lᵀ);
    /// allocate the resident F/C/P work buffers + the cuSOLVER workspace. Once
    /// per geometry, before the SCF loop. Returns false on any CUDA error.
    bool residentBegin(const double* H0_colmajor, const double* S_colmajor,
                       const double* L_colmajor, int n);

    /// One SCF step: build F = H0 − ½·S·(v_ao⊕v_ao) on the device, solve
    /// F C = S C ε with the cached L, write the ascending eigenvalues to eps_out
    /// (length n). The eigenvectors C stay resident. fp32=true solves in single
    /// precision (far-from-convergence iterations). Returns false on error.
    /// n_eig (AP1): if 0 < n_eig < n, solve only the lowest n_eig eigenpairs; the
    /// density only needs the occupied(+buffer) columns. 0/>=n = full spectrum.
    bool residentSolve(const double* v_ao, int n, double* eps_out, bool fp32 = false,
                       int n_eig = 0);

    /// Build the density P = C·diag(occ)·Cᵀ over the leading ncol columns, then
    /// return the Mulliken AO populations pop_ao_out(μ)=Σ_ν P_μν·S_μν (length n)
    /// and the band energy band_out = Σ_μν P_μν·H0_μν. P stays resident.
    bool residentDensity(const double* occ, int ncol, int n,
                         double* pop_ao_out, double* band_out);

    /// Download the converged density and MO coefficients to the host (column
    /// major; symmetric P may be read as row-major). Called once after the loop.
    bool residentFinalize(double* P_colmajor, double* C_colmajor, int n);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5b): W = C diag(w) C^T (column-major) from the resident dC.
    bool residentEnergyWeightedDensity(const double* w, int ncol, int n, double* W_colmajor);

    /* ----- Device-resident GFN2 multipole (Stage 2b) --------------------- *
     * Layered on residentBegin: the geometry-constant dipole (3) and quadrupole
     * (6) AO integrals and the AO→atom map are uploaded once, then each iteration
     * adds the anisotropic Fock term and reads off the atomic moments. Matrices
     * column-major n×n; dp_int/qp_int are NOT symmetric (both triangles used).
     * Claude Generated. */

    /// Upload the geometry-constant multipole integrals (3 dipole + 6 quadrupole,
    /// each n×n column-major) and the AO→atom map (length n). After residentBegin.
    bool residentBeginMultipole(const double* dp_int3, const double* qp_int6,
                                const int* ao2at, int n, int nat);

    /// Like residentSolve, but the device Fock additionally gets the GFN2 multipole
    /// contribution −½·Σ(dp_int·v_dp + qp_int·v_qp) before the eigensolve.
    /// v_dp is 3×nat, v_qp is 6×nat (column-major). Eigenvalues → eps_out.
    bool residentSolveMultipole(const double* v_ao, const double* v_dp,
                                const double* v_qp, int n, double* eps_out,
                                bool fp32 = false, int n_eig = 0);

    /// Atom-resolved multipole moments from the resident density:
    ///   dp_at(k,iat) = −Σ_{μ∈iat} Σ_ν P_νμ·dp_int[k]_νμ   (3×nat)
    ///   qp_at(k,iat) = −Σ_{μ∈iat} Σ_ν P_νμ·qp_int[k]_νμ   (6×nat)
    /// Call after residentDensity (reads the resident P). Column-major outputs.
    bool residentMultipoleMoments(double* dp_at3, double* qp_at6, int n, int nat);

    /* ----- Spin polarisation on the host-driven resident loop (Nov 2026) - *
     * Claude Generated (docs/SPIN_POLARISATION.md, section GPU). The alpha and beta Fock matrices
     * F^sigma = F + sigma 1/2 S (u_mu + u_nu) have the form of the isotropic potential term, so they
     * are built by residentSolve/residentSolveMultipole with v_ao -/+ u_ao (alpha: v - u, beta: v + u);
     * no new Fock kernel. Sequence per SCF iteration:
     *   residentSolve*(v - u) -> residentSpinKeepAlpha() -> residentSolve*(v + u)
     *   -> residentDensitySpin(f_alpha, f_beta)
     * dCa holds the alpha eigenvectors, dC the beta ones; dP = Pa + Pb (all spin-independent
     * consumers - populations, band energy, multipole moments, gradient - read it unchanged),
     * dPm = Pa - Pb. HIP port: the same four calls on XtbHipContext, kernels k_spin_combine and
     * k_spin_w_shift (plain element-wise loops, no atomics). */
    /// Copy the eigenvectors of the last solve (dC) into the alpha buffer dCa.
    bool residentSpinKeepAlpha(int n);
    /// Pa from dCa/occ_a, Pb from dC/occ_b; dP = Pa + Pb, dPm = Pa - Pb; pop_ao (from P),
    /// spop_ao(mu) = sum_nu Pm_mu,nu S_mu,nu (from Pm), band = sum P H0. All outputs length n.
    bool residentDensitySpin(const double* occ_a, int ncol_a, const double* occ_b, int ncol_b, int n,
                             double* pop_ao_out, double* spop_ao_out, double* band_out);
    /// Download P, Pm, Ca (alpha) and Cb (beta), each n x n column-major, after the loop.
    bool residentFinalizeSpin(double* P_colmajor, double* Pm_colmajor, double* Ca_colmajor,
                              double* Cb_colmajor, int n);
    /// Energy-weighted density of both spins for the device gradient, with the spin term folded in:
    ///   W' = Ca diag(fa ea) Ca^T + Cb diag(fb eb) Cb^T - 1/2 Pm o (u_mu + u_nu)
    /// (the overlap-gradient coefficient -2 W' then carries + Pm (u_a + u_b)). The next computeGradient
    /// uses this W instead of building one from C (one-shot flag).
    bool spinWeightedDensity(const double* we_a, int ncol_a, const double* we_b, int ncol_b,
                             const double* u_ao, int n);
    /// Claude Generated (Dec 2026), Intel GPUs only: each spin (0 = alpha, 1 = beta) as a closed shell with 2 n_s electrons in its own Fock matrix, with
    /// orbitals, density and rotation steps of its own. spinChannelSolve: Fock matrix of the potential v, orbitals and density. The populations,
    /// the band energy and the moments are those of P = (P_a + P_b)/2 and Pm = (P_a - P_b)/2. See Impl::SpinChannel.
    bool useSpinChannels(double n_alpha, double n_beta, double Tele, double last_dq, bool first);
    bool spinChannelSolve(int spin, const double* v_ao, const double* v_dp, const double* v_qp, int n, int nat, double* eps, bool fp32);
    bool spinChannelPopulations(int n, double* pop_ao, double* spop_ao, double* band);
    bool spinChannelMoments(int nat, double* dp_at, double* qp_at);
    bool spinChannelEnergies(double* eps_a, double* eps_b, int n);   ///< after residentFinalizeSpin

    /* ----- Device-side integral build (Stage 3) -------------------------- *
     * Move the one-time-per-geometry integral build (CN, self-energies, S, H0,
     * γ, GFN2 multipole) onto the device. beginBasis uploads the molecule-
     * constant flattened basis + H0 parameters ONCE; the per-geometry compute
     * calls then build the integrals from the geometry alone, so nothing nao²-
     * sized crosses the bus per step. The flattened arrays are plain pointers so
     * this header stays free of the project basis types. Claude Generated. */

    /// Molecule-constant flattened basis + H0 parameters for the device integral
    /// build. Raw pointers (host-owned, copied during beginBasis); the post-
    /// orthogonalisation primitives are flattened with an exclusive-prefix-sum
    /// offset per shell (sh_prim_off). valence (length nsh, GFN1 valence flags)
    /// may be null for GFN2. Plain POD so this header stays project-type-free.
    struct XtbGpuBasisData {
        int nat = 0, nsh = 0, nao = 0;
        int is_gfn2 = 0;
        const int*    z = nullptr;            // nat
        const int*    sh2at = nullptr;        // nsh
        const int*    ang_sh = nullptr;       // nsh
        const int*    iao_sh = nullptr;       // nsh
        const int*    nao_sh = nullptr;       // nsh
        const int*    sh_nprim = nullptr;     // nsh
        const int*    sh_prim_off = nullptr;  // nsh
        int           nprim_total = 0;
        const double* prim_alpha = nullptr;   // nprim_total (post-ortho)
        const double* prim_coeff = nullptr;   // nprim_total
        const double* sh_zeta = nullptr;      // nsh (slater_exp)
        const double* selfenergy = nullptr;   // nsh
        const double* kcn = nullptr;          // nsh
        const double* shpoly = nullptr;       // nsh
        const int*    valence = nullptr;      // nsh (GFN1; null/zeros for GFN2)
        const double* shell_hardness = nullptr; // nsh (Coulomb gamma hardness)
        const int*    ao2at = nullptr;        // nao (AO→atom; GFN2 multipole)
        const int*    ao2sh = nullptr;        // nao (AO→shell; GFN2 multipole)
        const double* rep_alpha = nullptr;    // nat (repulsion; Stage-4 gradient)
        const double* rep_zeff = nullptr;     // nat (repulsion; Stage-4 gradient)
    };

    /// Upload the molecule-constant flattened basis + H0 parameters and allocate
    /// the resident integral buffers (CN, self-energies, S, H0, L). Loads the
    /// element parameter tables into __constant__ memory on first use. Call once
    /// per molecule, before the per-geometry compute. Returns false on any error.
    bool beginBasis(const XtbGpuBasisData& basis);

    /**
     * @brief Device memory the resident SCF + gradient path will need for this basis.
     *
     * Sums every buffer the resident path allocates (S/H0/L, C/P/Cw, the GFN2 dipole and
     * quadrupole integrals, gamma, the cuSOLVER syevd/potrf workspaces for FP64 and the FP32
     * mixed-precision copies, the GFN2 multipole interaction matrices, the D4-EEQ system and
     * the gradient's energy-weighted density). The workspace sizes are queried from cuSOLVER,
     * not guessed. Used by beginBasis() to refuse a basis that cannot fit instead of failing
     * half-way through the allocation. Claude Generated (Sep 2026, multi-GPU/large systems).
     */
    size_t estimateResidentBytes(int nat, int nsh, int nao, bool is_gfn2) const;

    /// Enable/disable the pre-allocation memory check in beginBasis (default on).
    void setMemoryCheck(bool on);

    /// Reason for the last refused/failed beginBasis ("" when it succeeded).
    std::string lastError() const;

    /// Accumulated per-phase device timings when CURCUMA_GPU_PROFILE is set, else "".
    std::string profileReport() const;

    /**
     * @brief Storage of S, H0 and the GFN2 multipole integrals on the device.
     * @param mode 0 = always dense (nao^2 each), 1 = auto (screened pair list when fewer than
     *             half of the AO pairs survive the distance screen), 2 = always screened.
     * The screen drops integrals below 1e-20 (atom-pair cutoff derived from the smallest
     * primitive exponent and largest coefficient of each element). Claude Generated (Sep 2026).
     */
    void setSparseIntegrals(int mode);

    /// Screened storage in use for the last geometry, and its fill fraction / largest cutoff.
    bool sparseIntegrals() const;
    double sparseFraction() const;
    double sparseCutoffBohr() const;

    /**
     * @brief Spread the per-iteration full-spectrum eigensolve of the resident SCF over several
     *        GPUs (the rest of the SCF stays on this context's device).
     * @param devices  CUDA device indices; fewer than two disables it
     * @param backend  "auto" (cuSOLVERMp, else cusolverMg), "mp" or "mg"
     * @param block    column block size of the 1 x ndev distribution
     * @param min_nao  only for bases with at least this many AOs
     * @param fp32     also for the mixed-precision FP32 iterations
     * Falls back to the single-GPU cuSOLVER solve when the backend is missing or fails.
     * Claude Generated (Sep 2026, multi-GPU step 3).
     */
    void setDistributedEigensolver(const std::vector<int>& devices, const std::string& backend,
                                   int block, int min_nao, bool fp32, bool verify = true);

    /// "" when not configured, else backend/device/solve summary or the reason it is not used.
    std::string distributedEigensolverStatus() const;

    /// "" or why part of the multi-GPU eigensolve runs on this device anyway (no cuBLASMp for the
    /// FP64 generalized path, -scf_gpu_partial_diag). Claude Generated (Sep 2026, G2-7).
    std::string distributedEigensolverDegradation() const;

    /**
     * @brief Spread the screened-pattern density of the resident SCF over several GPUs.
     * @param devices helper devices (this context's own device is skipped); empty disables it
     * P(r,c) = sum_k Cw(r,k) C(c,k) is a sum over the occupied columns, so every device evaluates
     * the whole pattern over its own slice of columns and the partials are added here - exact, not
     * an approximation. Per SCF step only the column slices of C travel. Claude Generated (Sep 2026).
     */
    void setDensityDevices(const std::vector<int>& devices, int min_nao = 4000);
    /// Stage 2 of docs/GFN2_GPU_COST_PLAN.md (Claude Generated, Sep 29, 2026): FP32 SCF steps
    /// replace the full diagonalisation by one occupied-virtual rotation of the previous
    /// eigenvectors (pseudo-diagonalisation, Stewart/Csaszar/Pulay 1982) once the previous step's
    /// max|dq| is below max_dq, at most max_steps times in a row; a full solve follows otherwise,
    /// and whenever the HOMO-LUMO gap estimate is small against kT or a rotation is large.
    /// fp64: also in FP64 steps (the whole SCF where mixed precision is off, the final steps otherwise).
    void setPseudoDiagonalisation(bool on, double max_dq, int max_steps, bool fp64 = false);
    /// Claude Generated (Dec 2026): FP64 pseudo steps only from n basis functions on (0 = always). SYCL default: smaller matrices
    /// are solved faster on the host.
    void setPairKernels(bool on);   ///< shell-pair and atom-pair kernels of Dec 2026 (-gpu_pair_kernels), before the first geometry
    bool pairKernels() const;
    bool orbitalsAreEigenvectors() const;   ///< see GpuScfBackend
    bool residentDensityDiagonal(double* diagonal, int n);   ///< see GpuScfBackend::densityDiagonal
    void setPseudoFp64MinNao(int n);
    /// Claude Generated (Dec 2026): allow the FP64 pseudo step for the occupied orbitals only (Intel GPUs; no effect elsewhere).
    /// Off for tight SCF thresholds, see pseudoDiagStepOcc64.
    void setPseudoOccupiedOnly(bool on);
    /// Claude Generated (Dec 2026): FP32 pseudo steps also for max|dq| between the limit of setPseudoDiagonalisation and dq, but only
    /// from 1000 basis functions on, with a gap above 0.05 Eh and rotation angles below 0.05 (0 = off). Replaces full solves of the first iterations.
    void setPseudoEarlyMaxDq(double dq);
    /// Pseudo-diagonalisation steps taken / tried and rejected since the last beginResidentLoop.
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G1c): see GpuScfBackend::setHostLoopPseudo.
    void setHostLoopPseudo(bool on, int n, double n_elec, int nocc_pairs, double Tele, double last_dq);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB E1): see GpuScfBackend::setHostLoopDensityComplement.
    void setHostLoopDensityComplement(bool on);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): see GpuScfBackend::setEigenRefinement.
    void setEigenRefinement(bool on);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB A1r): strategy of the FP64 solves while setEigenRefinement is on:
    /// "auto" (from the device attributes), "fp64_direct", "fp32_refine", "emulated". Returns 0/1/2 or -1 (unknown
    /// name); *reason names the device and the rule.
    int selectEigenStrategy(const std::string& requested, std::string* reason);
    void pseudoDiagonalisationCounts(int& taken, int& rejected) const;

    /// "" when not configured, else the devices used and the number of split steps.
    std::string densityDevicesStatus() const;

    /// Per-geometry: upload xyz_bohr (3·nat) and run the CN kernel (cn_exp/cn_gfn
    /// per is_gfn2 from beginBasis) + the self-energy kernel. Results resident;
    /// download with downloadCn / downloadSelfEnergy. Requires a prior beginBasis.
    bool computeCnSelfEnergy(const double* xyz_bohr);

    /// Per-geometry: CN → self-energy → overlap S + bare Hamiltonian H0 (device
    /// k_overlap_h0) → lower Cholesky L = chol(S) (cusolverDnDpotrf). All resident
    /// in the same dH0/dS/dL buffers the resident SCF consumes. Requires beginBasis.
    bool computeIntegrals(const double* xyz_bohr);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G1b): periodic S/H0 (and GFN2 dp/qp) image sums + L = chol(S) on
    /// the device (GpuScfBackend::beginComputedPeriodic); dense storage, se[nsh] host self-energies, cell_L[3] and
    /// translations trans[3 ntrans] (T = 0 first) in Bohr, cut2 the squared integral cutoff.
    bool computeIntegralsPeriodic(const double* xyz_bohr, const double* se, const double* cell_L, int ntrans,
                                  const double* trans, double cut2, bool multipole);

    /// Download the resident coordination numbers (length nat) to the host.
    bool downloadCn(double* cn_out);
    /// Download the resident CN-shifted shell self-energies (length nsh).
    bool downloadSelfEnergy(double* se_out);
    /// Download the resident overlap S / bare Hamiltonian H0 / Cholesky L
    /// (nao×nao column-major; S and H0 symmetric). For Stage-3b validation.
    bool downloadOverlap(double* S_out);
    bool downloadH0(double* H0_out);
    bool downloadCholesky(double* L_out);
    /// Download the resident Coulomb γ matrix (nsh×nsh column-major, symmetric).
    /// Computed by computeIntegrals; consumed host-side for v_sh += γ·q_sh (3c).
    bool downloadGamma(double* gamma_out);
    /// Download the resident GFN2 multipole integrals (3 dipole + 6 quadrupole,
    /// each nao×nao column-major, contiguous 3·nn / 6·nn). For Stage-3d validation.
    bool downloadMultipoleInts(double* dp_int3, double* qp_int6);

    /// GFN2: allocate the per-iteration multipole potential / moment buffers and
    /// mark the device-computed dp_int/qp_int (from computeIntegrals) as resident,
    /// so residentSolveMultipole/residentMultipoleMoments run without any upload.
    /// Requires a prior beginBasis(is_gfn2) + computeIntegrals. Claude Generated (3d).
    bool residentBeginMultipoleComputed();

    /// Stage 4 primitive: overlap derivative dS_μν/dR_{atom(μ)} for every AO pair,
    /// written to dSdR_out (contiguous 3·nao² column-major). The crux of the
    /// nuclear-gradient H0/Pulay term; validated standalone before the full
    /// gradient assembly. Requires a prior beginBasis. Claude Generated (Stage 4).
    bool computeOverlapGrad(const double* xyz_bohr, double* dSdR_out);

    /// Stage 4: the electronic + repulsion + Coulomb nuclear gradient on the
    /// device — sections 1 (repulsion), 2a/2b (on-site CN + H0/Pulay) and 3
    /// (isotropic Coulomb) of XTB::calculateGradient. Requires a prior
    /// beginBasis + computeIntegrals (S/H0/SE resident). The converged SCF state
    /// (density P, MO coefficients C, eigenvalues eps, AO potential v_ao, shell
    /// charges q_sh) is uploaded; the energy-weighted density W = 2·Σ ε_i c_i c_iᵀ
    /// is built on the device. Outputs grad_out (3·nat, layout [3*i+k], Eh/Bohr)
    /// and dEdcn_out (nat, the H0/Pulay CN coupling). The caller folds in the
    /// dispersion gradient (section 3b) and the CN chain-rule (section 4) on the
    /// host. Claude Generated (Stage 4a).
    /// v_dp (3·nat) / v_qp (6·nat) are the converged GFN2 multipole potentials
    /// (column-major); pass nullptr for GFN1 (then the multipole Pulay term is
    /// skipped). Claude Generated (Stage 4a/4b).
    /// pc_resident=true (AP8): reuse the resident dP/dC from the device-resident
    /// SCF instead of uploading P/C (skips the two nao²-sized H2D transfers); P/C
    /// may then be nullptr. The gradient only reads dP/dC, so it is bit-identical.
    bool computeGradient(const double* P, const double* C, const double* eps,
                         int nocc_orbs, const double* v_ao, const double* q_sh,
                         const double* v_dp, const double* v_qp,
                         double* grad_out, double* dEdcn_out, bool pc_resident = false,
                         bool resident_potentials = false);
    /// Build v_ao (and for GFN2 v_dp / v_qp) at the converged charges of the resident loop on the device; the next
    /// computeGradient(..., resident_potentials = true) uses them (Claude Generated, Oct 2026).
    bool convergedPotentials(bool gfn2);

    /// Allocate the resident SCF work buffers (C/P/Cw/eps/occ/pop + cuSOLVER
    /// dsyevd workspace) sized to the basis nao, and mark the device-computed
    /// dH0/dS/dL as the resident matrices. Call after computeIntegrals to enter
    /// the resident SCF loop without uploading any nao²-sized matrix.
    bool residentBeginComputed();

    /* ----- Stage 5 (Part A): single-shot D4 EEQ charge model ------------- *
     * Port of curcuma::dispersion::D4ChargeModel. Self-contained (independent of
     * beginBasis): builds the GFN-FF log-compressed CN, the (N+1) augmented EEQ
     * matrix M=[[A,1],[1,0]] and RHS [b;Q] on the device, factors M with a
     * partial-pivot LU (cusolverDnDgetrf — M is symmetric *indefinite*, so LU,
     * not Cholesky) and solves for the atomic charges. The LU factor + CN + the
     * per-atom params stay resident so eeqChargeResponseGradient can reuse them
     * for the adjoint (Z-vector) solve. Claude Generated. */

    /// Solve the single-shot EEQ system on the device. Inputs are length-N host
    /// arrays (per-atom χ, γ, α² (squared), κ, 4/3·rcov·Å→Bohr) + xyz_bohr (3·N)
    /// + the total molecular charge. Writes the N atomic charges to q_out.
    /// Returns false on any CUDA/cuSOLVER error (caller falls back to the host).
    bool eeqCharges(int N, const double* xyz_bohr,
                    const double* chi, const double* gam, const double* alpha_sq,
                    const double* cnf, const double* rcov_bohr,
                    double total_charge, double* q_out);

    /// Accumulate the D4 charge-response gradient Σ_A dEdq(A)·∂q_A/∂R into
    /// grad_add (N×3, layout [3a+k], Eh/Bohr) — written, not added (the host
    /// adds it to its own accumulator). Reuses the LU factor from the most recent
    /// eeqCharges call for the same geometry/N. Returns false on error.
    bool eeqChargeResponseGradient(int N, const double* dEdq, double* grad_add);

    /* ----- Stage 5 (Part B1): device atomic Mulliken charges -------------- *
     * q_at(A) = n0_at(A) − Σ_{μ∈A} pop_ao(μ), reduced from the resident density
     * populations (dPop, set by residentDensity) via the resident AO→atom map.
     * The result stays resident (dQat) for the in-SCF D4 potential (Part B2);
     * q_at_out optionally downloads it for validation. Requires a prior
     * residentDensity + a resident ao2at map (GFN2). Claude Generated. */
    bool residentAtomicCharges(const double* n0_at, int nat, double* q_at_out);

    /* ----- Stage 5 (Part B2): in-SCF GFN2 D4 atom-potential ------------- *
     * Port of XTB::addDispersionPotential's per-reference dE_D4/dq. The CN-Gaussian
     * + zeta reference weights are built on the host (D4ParameterGenerator::
     * buildRefWFlat) and uploaded per iteration as W/dWq; the device runs the
     * O(N²) 7×7 contraction × BJ disp_sum. beginDispersion uploads the geometry-
     * fixed reference data once per geometry (the element-only c6_flat block once
     * per process). Claude Generated. */

    /// Upload the geometry-fixed D4 reference data: per-atom Z, sqrtZr4r2, nref
    /// (length nat), geometry xyz_bohr (3·nat), the reference C6 block c6_flat
    /// (MAX_ELEM²·MAX_REF² = 118²·7²), and the BJ parameters s6/s8/a1/a2 + the
    /// pair cutoff (Bohr). Call once per geometry before dispersionDedq.
    bool beginDispersion(int nat, const int* Z, const double* sqrtZr4r2,
                         const int* nref, const double* xyz_bohr,
                         const double* c6_flat, int c6_flat_len,
                         double s6, double s8, double a1, double a2, double cutoff);

    /// Per SCF iteration: the host-built per-atom reference weights W and ∂W/∂q
    /// (each nat·MAX_REF, MAX_REF=7) drive the device contraction; the per-atom
    /// dE_D4/dq is written to dEdq_out (length nat). Requires a prior
    /// beginDispersion for the same geometry. Returns false on error.
    bool dispersionDedq(int nat, const double* W, const double* dWq, double* dEdq_out);

    /// Post-SCF 2-body D4 energy/gradient/dEdcn/dEdq and ATM 3-body on the device (see the
    /// GpuScfBackend docs in xtb_native.h). Claude Generated (Sep 2026).
    bool dispersionGradient(int nat, const double* W, const double* dWq, const double* dWc,
                            double* e_atom_out, double* grad_out, double* dEdcn_out, double* dEdq_out);
    /**
     * Whole post-SCF D4 of GFN2 on the device (Claude Generated, Oct 2026): weights W/dWq/dWc from the converged
     * charges, 2-body energy and gradient, the ATM three-body term (q = 0 weights, C6 matrices, neighbour list and
     * kernel), and the dE/dCN fold with the EN-weighted covalent CN. Needs beginDispersion + beginDispersionWeights
     * of the same geometry. energy_out = E_2body + E_ATM (Eh), grad_out [3 nat] Eh/Bohr including the CN fold,
     * dEdq_out [nat] = dE_2body/dq. rad/en/kn/k4/k5/k6: tables of d4_ncoord. False = the caller uses the host flow.
     */
    /**
     * GFN1 D3(BJ) dispersion on the device (Claude Generated, Oct 2026): D3 CN, Gaussian weights, two-body
     * energy / direct gradient / dE/dCN and the CN chain rule (D3ParameterGenerator::buildDeviceTables supplies
     * the element-pair tables). xyz_ang in Angstrom. energy_out in Eh; grad_out [3 nat] in Eh/Bohr (CN fold
     * included, only written when need_gradient). bohr_per_ang is the factor of getEnergyAndGradient, fold_unit
     * the `au` of the host fold. False = the caller uses the host D3.
     */
    /**
     * The host O(nat^2) tail of the GPU gradient on the device (Claude Generated, Oct 2026): for GFN2 (with_mp) the
     * direct multipole interaction gradient and the dE/dr_mp -> dE/dCN conversion through the damping radius,
     * then the CN chain rule of dEdcn (plus that conversion) into the Cartesian gradient. xyz in Bohr, dEdcn [nat]
     * as the host holds it before section 5, rcov_au the D3 covalent radii in Bohr. dp_at is [k + 3 atom],
     * qp_at [k + 6 atom]. grad_out [3 nat] Eh/Bohr is the sum of both sections, to be added to the gradient.
     */
    bool gradientTailDevice(int nat, bool is_gfn2, bool with_mp, const double* xyz_bohr, const double* dEdcn,
                            const double* rcov_au, const double* q_at, const double* dp_at, const double* qp_at,
                            const double* mrad, const double* cn, const double* rad, const double* vcn,
                            double dmp3, double dmp5, double shift, double kexp, double rmax, double* grad_out);
    /// EN-weighted covalent CN of dftd4 on the device (Claude Generated, Oct 2026); same tables and constants as
    /// curcuma::dispersion::computeD4CovalentCN, cutoff in Bohr, cn_out [nat].
    bool d4CovalentCnDevice(int nat, const int* Z, const double* xyz_bohr, const double* rad, const double* en,
                            double kn, double k4, double k5, double k6, double cutoff, double* cn_out);
    /// xTB repulsion energy on the device (Claude Generated, Oct 2026); alpha / zeff are the per-atom parameters.
    bool repulsionEnergyDevice(int nat, bool is_gfn2, const int* z, const double* xyz_bohr, const double* alpha,
                               const double* zeff, double kexp, double rexp, double kexp_light, double* energy_out);
    bool d3DispersionDevice(int nat, const int* Z, const double* xyz_ang, int nt, const int* atom_type,
                            const double* c6tab, const double* r6tab, const int* nref_tab,
                            const double* refcn_tab, const double* rcov_ang, int nrcov,
                            double s6, double s8, double a1, double a2, double k1, double k2,
                            double cn_cut_ang, double bohr_per_ang, double fold_unit,
                            bool need_gradient, double* energy_out, double* grad_out);
    bool d4PostScfDevice(int nat, const double* q_at, bool with_atm, double s9, double a1, double a2, double alp,
                         double atm_cutoff, double cn_cutoff, const double* rad, const double* en, double kn,
                         double k4, double k5, double k6, double* energy_out, double* grad_out, double* dEdq_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G4b): see GpuScfBackend::beginDispersionImages / dispersionDedqPeriodic.
    bool beginDispersionImages(int nat, const double* cell_L, int ntrans, const double* trans, double cut2);
    bool dispersionDedqPeriodic(int nat, const double* W, const double* dWq, double* dEdq_out);
    bool dispersionATM(int nat, const double* c6, const double* dc6dcn,
                       double s9, double a1, double a2, double alp, double cutoff,
                       double* e_atom_out, double* grad_out, double* dEdcn_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G4a): periodic D4 ATM (see GpuScfBackend::dispersionATMPeriodic).
    bool dispersionATMPeriodic(int nat, const double* xyz_bohr, const double* r4r2, const double* c6,
                               const double* dc6dcn, const double* cell_L, int ntrans, const double* trans,
                               double cutoff2, double s9, double a1, double a2, double alp, bool want_virial,
                               double* e_atom_out, double* grad_out, double* dEdcn_out, double* vir6_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G3): see GpuScfBackend::multipoleMatricesPeriodic.
    bool multipoleMatricesPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* cell_L,
                                   int ndtrans, const double* dtrans, int nrtrans, const double* rtrans,
                                   const double* kexp, double alpha, double dmp3, double dmp5, double sd_f,
                                   double sq_f, double fac, double* const* out18);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G2): see GpuScfBackend::ewaldGammaPeriodic.
    bool ewaldGammaPeriodic(int nat, const double* xyz_bohr, const double* cell_L, double alpha, double volume,
                            double r_cut, int nk, const double* ktab, int nsh, const int* sh2at,
                            const double* hardness, bool harmonic, double gexp, int nko, const double* ko_trans,
                            double ko_cut, double* gamma_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5d): see GpuScfBackend::repulsionPeriodic.
    bool repulsionPeriodic(int nat, const double* xyz_bohr, const double* alpha, const double* zeff, const int* light,
                           double kexp, double kexp_light, double rexp, const double* cell_L, int ntrans,
                           const double* trans, double cut2, bool gradient, bool want_virial, double* energy_out,
                           double* grad_out, double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H2): see GpuScfBackend::ewaldGradientPeriodic / koGradientPeriodic.
    bool ewaldGradientPeriodic(int nat, const double* xyz_bohr, const double* q_at, const double* cell_L, double alpha,
                               double r_cut, int nk, const double* ktab, bool want_virial, double* grad_out,
                               double* vir9_out);
    bool koGradientPeriodic(int nat, const double* xyz_bohr, int nsh, const int* sh2at, const double* hardness,
                            bool harmonic, double gexp, const double* q_sh, const double* cell_L, int ntrans,
                            const double* trans, double cut2, double rcut, bool want_virial, double* grad_out,
                            double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H5): see GpuScfBackend::d4PairsPeriodic.
    bool d4PairsPeriodic(int nat, const int* Z, const int* nref, const double* sq_r4r2, const double* xyz_bohr,
                         const double* W, const double* dWq, const double* dWc, double s6, double s8, double a1,
                         double a2, const double* cell_L, int ntrans, const double* trans, double cut2,
                         bool want_virial, double* energy_out, double* grad_out, double* dEdcn_out, double* dEdq_out,
                         double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H4): see GpuScfBackend::d3DispersionPeriodic.
    bool d3DispersionPeriodic(int nat, const int* Z, const double* xyz_bohr, int nt, const int* atom_type,
                              const double* c6tab, const double* r6tab, const int* nref_tab, const double* refcn_tab,
                              const double* rcov_ang, int nrcov, double s6, double s8, double a1, double a2,
                              double aa_to_au, const double* cell_L, int ncn, const double* cn_trans, double cn_cut2,
                              int npair, const double* pair_trans, double pair_cut2, bool need_gradient,
                              bool want_virial, double* energy_out, double* grad_out, double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H3): see GpuScfBackend::cnPeriodic.
    bool cnPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* cell_L, int ntrans,
                    const double* trans, double cut2, int mode, double* cn_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB B1): see GpuScfBackend::d4CovalentCnPeriodic.
    bool d4CovalentCnPeriodic(int nat, const int* Z, const double* xyz_bohr, const double* rad, const double* en,
                              double kn, double k4, double k5, double k6, const double* cell_L, int ntrans,
                              const double* trans, double cut2, double* cn_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB H1): see GpuScfBackend::h0PulayGradientPeriodic.
    bool h0PulayGradientPeriodic(int nat, const double* xyz_bohr, const double* se, const double* v_ao,
                                 const double* v_dp, const double* v_qp, const double* we, int ncol,
                                 const double* cell_L, int ntrans, const double* trans, double cut2, bool multipole,
                                 bool want_virial, double* grad_out, double* dEdcn_out, double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB C1): see GpuScfBackend::d4CnFoldPeriodic.
    bool d4CnFoldPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* en, const double* dEdcn,
                          double kn, double k4, double k5, double k6, const double* cell_L, int ntrans,
                          const double* trans, double cut2, bool want_virial, double* grad_out, double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5c): see GpuScfBackend::cnChainGradientPeriodic.
    bool cnChainGradientPeriodic(int nat, const double* xyz_bohr, const double* rcov, const double* dEdcn,
                                 const double* cell_L, int ntrans, const double* trans, double cut2, bool gfn1,
                                 bool want_virial, double* grad_out, double* vir9_out);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB G5a): see GpuScfBackend::multipoleGradientPeriodic.
    bool multipoleGradientPeriodic(int nat, const double* xyz_bohr, const double* mrad, const double* q_at,
                                           const double* dp_at, const double* qp_at, const double* cell_L, int ndtrans,
                                           const double* dtrans, int nrtrans, const double* rtrans, const double* kexp,
                                           double alpha, double fac, double sd_f, double sq_f, double dmp3, double dmp5,
                                           bool want_virial, double* grad_out, double* dEdr_out, double* vir9_out);

    /* ----- Stage 5 (Part B3/B4): full device GFN2 potential build -------- *
     * Move the WHOLE per-iteration isotropic+anisotropic potential build onto the
     * device so the SCF loop uploads only q_sh/dp_at/qp_at (+ host D4 weights)
     * instead of v_ao. beginPotential uploads the geometry-fixed multipole
     * interaction matrices (amat_sd 3·nat², amat_dd 9·nat², amat_sq 6·nat²,
     * column-major blocks) + the on-site XC kernels (dkernel/qkernel, nat) + the
     * per-shell third-order hardness (gamma3, nsh), once per geometry. Requires a
     * prior beginDispersion (D4 reference data) + the resident integrals/γ. */
    bool beginPotential(int nat, int nsh,
                        const double* amat_sd, const double* amat_dd, const double* amat_sq,
                        const double* dkernel, const double* qkernel, const double* gamma3);

    /// Same as beginPotential, but without the 18 nat² interaction matrices: the device
    /// rebuilds their elements per iteration from the geometry (Bohr) and the damping radii.
    /// Claude Generated (Sep 2026, large systems).
    /// Same state as beginPotential(), but the stored interaction matrices are built on the device from the
    /// geometry and the damping radii (Claude Generated, Oct 2026): no 18 nat^2 doubles on the host or over the bus.
    bool beginPotentialStored(int nat, int nsh, const double* xyz_bohr, const double* mrad, double dmp3,
                              double dmp5, const double* dkernel, const double* qkernel, const double* gamma3);
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB R4): see GpuScfBackend::downloadConvergedPotentials.
    bool downloadConvergedPotentials(double* v_sh, double* v_at, double* v_dp, double* v_qp);
    /// R5: the periodic gamma of this geometry sits in the resident dGamma (nsh x nsh).
    bool periodicGammaResident(int nsh) const;
    /// true when the resident loop was set up for nsh shells and nat atoms (R4 size check).
    bool residentLoopDims(int nsh, int nat) const;
    /// Claude Generated (Nov 2026, WP-PERIODIC-XTB R2): see GpuScfBackend::beginPotentialPeriodic.
    bool beginPotentialPeriodic(int nat, int nsh, const double* dkernel, const double* qkernel, const double* gamma3);
    bool beginPotentialOnTheFly(int nat, int nsh, const double* xyz_bohr, const double* mrad,
                                double dmp3, double dmp5, const double* dkernel,
                                const double* qkernel, const double* gamma3);

    /* ----- WP4b: in-SCF implicit solvation on the device potential path ----- *
     * Upload the nat×nat Born interaction matrix B (keps-scaled, symmetric) once per
     * geometry, after beginPotential; the device build then adds v_at += B·q_at so the
     * GFN2 device/resident SCF feels the reaction field (GFN2 Mulliken charges). */
    bool beginSolvation(int nat, const double* born_mat, const double* v_shift = nullptr);   ///< v_shift: GFN1, B cm5 (Dec 2026)
    /// GFN2 potential of the given charges and moments, built on the device and downloaded (Claude Generated, Dec 2026).
    bool residentPotential(const double* q_sh, const double* dp_at, const double* qp_at, const double* W, const double* dWq, int n,
                           double* v_sh, double* v_at, double* v_dp, double* v_qp);

    /// Per SCF iteration: build v_sh (γ·q_sh + shell third-order) + the multipole
    /// v_dp/v_qp + v_at scalar shift + the resident D4 dE/dq, expand v_ao, fold into
    /// the Fock and eigensolve. q_sh (nsh), dp_at (3·nat), qp_at (6·nat) are the
    /// mixed SCC input; W/dWq (each nat·MAX_REF) are the host-built D4 reference
    /// weights at the same charges. n = nao. Returns false on error.
    bool residentSolvePotential(const double* q_sh, const double* dp_at, const double* qp_at,
                                const double* W, const double* dWq, int n, double* eps_out,
                                bool fp32 = false, int n_eig = 0);

    /* ----- Stage 6 (S6.1): device occupation (Fermi / integer) ----------- *
     * Port of XTB::occupationsFromEps to a single-block kernel: integer closed-
     * shell fill at Tele=0, else a Fermi-level bisection (100 iterations, the
     * same exp clamp + 1e-14 break as the host). Reads the ascending eps and
     * writes occ (length n); ncol_out (last column with occ>1e-12) and mu_out
     * (the converged chemical potential) are downloaded for validation. This
     * upload/download form is for the component test; the device-driven loop
     * (S6.5) runs the same kernel on the resident eps with no round-trip.
     * Claude Generated. */
    bool occupations(const double* eps, int n, double Tele, double n_elec,
                     double* occ_out, int* ncol_out, double* mu_out);

    /* ----- Stage 6 (S6.2): resident shell charges q_sh ------------------- *
     * q_sh(s) = n0_sh(s) − Σ_{μ∈s} pop_ao(μ), reduced from the resident density
     * populations (dPop, set by residentDensity) via the resident AO→shell map
     * (dAo2sh, Stage-3 path). The shell analogue of residentAtomicCharges; the
     * result stays resident in dQsh for the device SCC energy + Broyden mixer,
     * and q_sh_out optionally downloads it for validation. Claude Generated. */
    bool residentShellCharges(const double* n0_sh, int nsh, double* q_sh_out);

    /* ----- Stage 6 (S6.2b): device D4 reference weights from q ------------ *
     * Rebuild the per-atom D4 reference weights W = gwk(CN)·ζ(q) / dWq = ∂W/∂q on
     * the device (k_d4_build_refw, the port of D4ParameterGenerator::buildAtomRefW)
     * so the in-SCF D4 potential needs no host buildRefWFlat + upload each
     * iteration. beginDispersionWeights uploads the q-independent reference tables
     * once per geometry; dispersionBuildRefW (component test) uploads a frozen q
     * and downloads W/dWq. The device-driven loop (S6.5) launches the kernel on the
     * resident charges. Each table is length nat (cn/gi/zeff/nref) or nat·MAX_REF
     * (refcn/refcovcn/refq). Claude Generated. */
    bool beginDispersionWeights(int nat, const double* cn, const double* gi,
                                const double* zeff, const double* refcn,
                                const double* refcovcn, const double* refq, const int* nref);
    bool dispersionBuildRefW(int nat, const double* q, double* W_out, double* dWq_out);

    /* ----- Stage 6 (S6.3): device SCC energy ----------------------------- *
     * E_coulomb = ½ q_shᵀ γ q_sh, E_third = Σ q_sh³·Γ_s/3 (GFN2 shell), and the
     * GFN2 multipole energy, all from the resident OUTPUT charges/moments (dQsh,
     * dQat, dDpAt/dQpAt) + the resident γ/Γ_s/amat. The band energy stays the
     * residentDensity Σ P⊙H0. Three host scalars out per call; the device-driven
     * loop sums them with the band into E_scc. Claude Generated. */
    bool sccEnergy(int nat, int nsh, double* e_coulomb, double* e_third, double* e_multipole);

    /* ----- Stage 6 (S6.4): device Broyden mixer -------------------------- *
     * Port of BroydenMixer::update over the packed SCC vector (length N = nsh for
     * GFN1, nsh+9·nat for GFN2). broydenBegin allocates the resident history +
     * scratch and resets the iteration state; broydenUpdate (component test) takes
     * host vin/vout and returns the mixed vnext, with the history kept resident
     * across calls. The device-driven loop (S6.5) drives the device-pointer core
     * (runBroydenUpdate) on the resident packed vectors. Claude Generated. */
    bool broydenBegin(int N, double alpha, int max_hist, double w0);
    bool broydenUpdate(int N, const double* vin, const double* vout, double* vnext);
    /* Device Broyden history for the SCF state file (Claude Generated). N = vector length, df/u = M columns of
     * length N concatenated, oldest first. Set only after broydenBegin / beginResidentLoop* with the same N. */
    bool broydenGetState(int& iter, std::vector<double>& x_last, std::vector<double>& f_last,
                         std::vector<double>& df, std::vector<double>& u);
    bool broydenSetState(int iter, int N, int M, const double* x_last, const double* f_last,
                         const double* df, const double* u);
    /// Input of the next resident step. dp_at/qp_at may be null (GFN1).
    bool residentLoopInput(double* q_sh, double* q_at, double* dp_at, double* qp_at);

    /* ----- Broyden seed preconditioner (Claude Generated, Oct 2026) ------ *
     * -scf_precond frag on the device (docs/SCF_PRECOND.md). M = sum_b R_b^T B_b R_b + C is
     * block-diagonal on the packed SCC vector: block b covers the indices
     * idx[idx_off[b] .. idx_off[b+1]) with the row-major matrix B + b_off[b]; C = fallback
     * (alpha outside every block, 0 inside). With M set, runBroydenUpdate uses M*F instead of
     * alpha*F in the linear step and the seed, and u = M*dF + dx/|dF| (BroydenMixer step hook).
     * M*v: one CUDA block per Schwarz block, v gathered into shared memory, one warp per row.
     * broydenBegin clears the active state, the guard and the fired index; the uploaded blocks
     * stay resident under their tag, so a later SCF with the same M passes pc = nullptr.
     *
     * Guard: while M is active every update computes ||F||_2 (cublasDnrm2, one scalar to the
     * host) and calls guard(n, ||F||, &store_best) with the update index n since broydenBegin.
     * store_best: x_n and F_n are copied into device buffers. A true return drops M like
     * BroydenMixer::dropStepHook(keep) - keep: u_k += alpha*dF_k - M*dF_k, otherwise the history
     * is reset - and with best the update continues from x_best with F_best. No evaluation of the
     * SCC map. An empty guard means no guard. */
    struct BroydenPrecond {
        int N = 0, nblocks = 0, max_dim = 0;
        const int* idx_off = nullptr;   ///< nblocks + 1
        const int* idx = nullptr;
        const int* b_off = nullptr;     ///< nblocks + 1
        const double* B = nullptr;
        const double* fallback = nullptr;  ///< N
    };
    using BroydenGuard = std::function<bool(int n, double fnorm, bool* store_best)>;
    /// Activate M for the current SCF (after broydenBegin). pc = nullptr reuses the resident upload,
    /// which must carry @p tag. False (M stays off, last error set) on a size mismatch, a block
    /// larger than the shared-memory limit, or a failed upload.
    bool broydenSetPreconditioner(const BroydenPrecond* pc, unsigned long long tag,
                                  BroydenGuard guard, bool keep, bool best);
    /// Tag of the resident M upload (0 = none).
    unsigned long long broydenPreconditionerTag() const;
    /// True while M is applied (set and not dropped by the guard).
    bool broydenPreconditionerActive() const;
    /// Update index at which the guard dropped M in this SCF, -1 = not fired.
    int broydenGuardFiredAt() const;
    /// True if a multi-GPU eigensolver or density split would engage for @p nao basis functions.
    bool multiGpuScfSplit(int nao) const;

    /* ----- Stage 6 (S6.5): fully device-resident GFN2 SCF loop ----------- *
     * beginResidentLoop uploads the initial SCC guess (q_sh/dp_at/qp_at), the
     * EEQ-guess q_at, and the reference shell/atom occupations once, and sets up
     * the device Broyden. residentScfStep runs ONE fused iteration entirely on the
     * device (D4 refw → potential+Fock+eigensolve → occupation → density →
     * charges/moments → SCC energy → Broyden → unpack) and returns only dq + the 4
     * energy scalars — eps/occ/pop_ao/moments/q_sh never cross the bus.
     * residentLoopCharges downloads the converged charges once at the end so the
     * host post-SCF energy + gradient path is unchanged. GFN2 device-potential
     * path only. Claude Generated. */
    bool beginResidentLoop(int nsh, int nat, int nao, double Tele, double n_elec,
                           int nocc_pairs, const double* q_sh0, const double* dp_at0,
                           const double* qp_at0, const double* q_at0,
                           const double* n0_sh, const double* n0_at,
                           double alpha, int max_hist, double w0);
    /** Open shell on the resident loop: two Fermi fillings (n_alpha, n_beta), summed. Call after
     *  beginResidentLoop (which resets it to the closed-shell filling). Claude Generated (Oct 2026). */
    /** GFN1 on the resident loop (Claude Generated, Oct 2026): shell charges only, v_sh = gamma q_sh,
     *  v_at = Gamma_A q_A^2 (atom-resolved third order, gamma3_at = Gamma_A per atom), no D4 weights, no
     *  multipoles. residentScfStep / residentLoopCharges are shared with GFN2 (dp/qp are not touched). */
    bool beginResidentLoopGfn1(int nsh, int nat, int nao, double Tele, double n_elec, int nocc_pairs,
                               const double* q_sh0, const double* q_at0, const double* n0_sh,
                               const double* n0_at, const double* gamma3_at,
                               double alpha, int max_hist, double w0);
    bool setResidentOpenShell(double n_alpha, double n_beta);
    bool residentScfStep(bool fp32, double* dq_out, double* e_band, double* e_coulomb,
                         double* e_third, double* e_multipole);
    /// Claude Generated (Nov 2026): sum of (x_out - x_in)^2 over the SCC vector of the last residentScfStep (-1: none yet).
    double lastDqSumSq() const;
    bool residentLoopCharges(double* q_sh, double* q_at, double* dp_at, double* qp_at,
                             double* eps);

private:
    // Screened AO-pair list for the current geometry (host build + device upload). Sets
    // use_sparse when the screened storage should be used. Claude Generated (Sep 2026).
    bool buildScreenedPairs(const double* xyz_bohr, bool& use_sparse);
    size_t estimateStorageBytes(int nat, int nsh, int nao, bool is_gfn2, double nnz) const;

    /// Pattern density over the helper devices of setDensityDevices(); false = caller falls back.
    /// Point 6 (Claude Generated, Sep 2026): for_weighted_density selects the target pattern
    /// buffer - false (default, SCF loop) writes P into dSpP from the resident dOcc
    /// (occupation weights); true (gradient's W = C_occ*diag(2eps)*C_occ^T) writes into dSpW
    /// instead, reading whatever the caller has already uploaded into dOcc (computeGradient
    /// uploads 2*eps there before calling this). Same SDDMM, same column split, only the
    /// weight vector's content and the output buffer differ - both already live in Impl, so no
    /// new device buffers are needed for this.
    bool densityPatternDistributed(int n, int ncol, bool for_weighted_density = false);
    // Storage-independent building blocks (dense or screened). Claude Generated (Sep 2026).
    bool buildFockIntoC(int n, bool multipole);
    bool rotatedWeightedDensity(int n, const double* we, int ncol, bool multipole);
#if 1   // Intel GPUs and CUDA (Dec 2026)
    const double* fockTimesC(int n, int no, bool multipole);
    bool splitSolve(bool fp32);                          // orbitals split over several cards, sycl/xtb_split.h
    bool splitWeightedDensity(int n, bool multipole);
#endif
    bool populationsAndBand(int n, double* band_out);
    bool multipoleMomentsResident(int n, int nat);
    bool ensureDenseDensity(int n);

    /// Device-pointer Broyden update core (S6.4); shared by broydenUpdate (test
    /// upload/download) and the fused resident loop. Queues all work on the stream.
    bool runBroydenUpdate(const double* dvin, const double* dvout, double* dvnext);
    /// dst = M*src on the device (dst must not alias src). Claude Generated (Oct 2026).
    bool applyBroydenPreconditioner(const double* src, double* dst);
    /// Guard hit: drop M, rewrite (keep) or reset the history. Claude Generated (Oct 2026).
    bool dropBroydenPreconditioner(bool keep);

    /// Reduce the resident Fock in dC to standard form with the cached L, solve
    /// it and back-transform → generalized eigenvectors in dC, ascending
    /// eigenvalues downloaded to eps_out. Shared by residentSolve and
    /// residentSolveMultipole (which differ only in how dC's Fock is built).
    /// AP1 (Claude Generated): if 0 < n_eig < n, only the lowest n_eig eigenpairs
    /// are computed (cusolverDnDsyevdx / Ssyevdx, range il=1..n_eig); eps_out[n_eig..n)
    /// is filled with an ascending sentinel (occ≈0) so the host occupation logic is
    /// unchanged. n_eig<=0 or >=n solves the full spectrum (cusolverDnDsyevd).
    /// download_eps=false (Stage 6 device loop) keeps the eigenvalues resident in
    /// dEps for the device occupation kernel — no per-iteration nao-sized eps
    /// round-trip. The default true downloads eps_out as before.
    bool eigensolveResidentFock(double* eps_out, bool fp32, int n_eig = 0,
                                bool download_eps = true);
    /// The full solve behind eigensolveResidentFock (which may take a pseudo-diagonalisation
    /// step instead, see setPseudoDiagonalisation).
    bool eigensolveResidentFockFull(double* eps_out, bool fp32, int n_eig, bool download_eps);
    /// Stage 6: device potential build + Fock + eigensolve from the RESIDENT mixed
    /// SCC inputs (dPotQsh/dInDpAt/dInQpAt + dD4W/dD4dWq) — the body of
    /// residentSolvePotential without the host uploads. Shared by it and the fused
    /// resident step.
    bool buildDevicePotentialAndSolve(int n, bool fp32, int n_eig, double* eps_out,
                                      bool download_eps);
    bool buildDevicePotentialOnly(int n);       ///< the potential half of the above (Oct 2026)
    bool buildDevicePotentialOnlyGfn1(int n);
    /// GFN1 counterpart (shell gamma + atom-resolved third order, no D4/multipole).
    bool buildDevicePotentialAndSolveGfn1(int n, bool fp32, int n_eig, double* eps_out,
                                          bool download_eps);
    /// Stage 6: density + Mulliken-AO from the RESIDENT occupations (dOcc), keeping
    /// the populations resident (no pop_ao download). band_out = Σ P⊙H0.
    bool residentDensityResident(int n, int ncol, double* band_out);

    struct Impl;
    bool spinChannelDensity(int n);   // Intel GPUs only, see useSpinChannels
    bool spinChannelWeightedDensity(const double* u_ao, int n);
    bool spinChannelFinalize(double* P, double* Pm, double* Ca, double* Cb, int n);
    std::unique_ptr<Impl> m_impl;
};

} // namespace gpu
} // namespace xtb
} // namespace curcuma

#endif // USE_CUDA
