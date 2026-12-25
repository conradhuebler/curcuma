/*
 * <EEQSolverGPU - CUDA-Accelerated EEQ Charge Solver>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (March 2026): GPU EEQ solver using cuSOLVER Cholesky.
 * Builds the N×N Coulomb matrix on GPU via k_eeq_build_matrix kernel,
 * then solves via cusolverDnDpotrf (Cholesky) + cusolverDnDpotrs (triangular solve).
 *
 * Interface is CUDA-agnostic (Pimpl pattern) — can be forward-declared
 * from non-CUDA translation units.
 *
 * Claude Generated (Sep 2026): SHARED by the CUDA and the ROCm backend - the Pimpl
 * keeps cuSOLVER/rocSOLVER out of this file, so the two copies differed only in the
 * class name.  The ROCm build gets this exact declaration under its hipified names via
 * rocm/eeq_solver_hip.h (EEQSolverGPU -> EEQSolverHip, rocSOLVER dpotrf/dpotrs); the
 * names stay distinct because libcurcuma_cuda.so and libcurcuma_rocm.so are dlopen'd
 * with RTLD_GLOBAL and must not export colliding symbols.
 *
 * Minimum compute capability: 6.0 (Pascal) — native double atomicAdd.
 *
 * Reference: Spicher/Grimme J. Chem. Theory Comput. 2020 (GFN-FF EEQ)
 */

#pragma once

#if defined(USE_CUDA) || defined(USE_ROCM)

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>
#include <string>

struct EEQSolverGPUImpl;

/**
 * @brief GPU-accelerated EEQ Coulomb matrix build + Cholesky solve.
 *
 * Usage:
 *   EEQSolverGPU eeq_gpu(max_natoms);
 *   bool ok = eeq_gpu.solve(N, nfrag, cx, cy, cz, alpha, gam, fraglist,
 *                            rhs_atoms, rhs_constr, z1, Z2);  // cx/cy/cz: SoA device ptrs
 *   if (!ok) { ... CPU fallback ... }
 *   // CPU Schur complement: q = z1 - Z2 * S^{-1} * (C*z1 - d)
 */
class EEQSolverGPU {
public:
    /// @param fp32_matrix G3 (Dec 2026, Claude Generated; -gfnff.cuda_eeq_fp32, default false): the projected PCG keeps
    ///        the dense matrix only in FP32 storage (N^2 floats instead of doubles); the FP64 matrix is then not
    ///        allocated here, a dense direct path allocates it on first use. Changes results (class C); the variant
    ///        is read from -gfnff.dev_eeq_fp32_variant (1, 2, 3), see eeq_solver_gpu.cu.
    /// packed (Dec 2026): the projected PCG stores only the lower triangle, in 128 x 128 tiles (FP64 or FP32).
    explicit EEQSolverGPU(int max_natoms, bool fp32_matrix = false, bool packed = false);
    ~EEQSolverGPU();

    /// G3 (Dec 2026, Claude Generated): one line on the FP32 matrix mode (variant, matvec, FP64 matrix-free matvecs),
    /// empty when the mode is off.
    std::string fp32MatrixStatus() const;

    EEQSolverGPU(const EEQSolverGPU&) = delete;
    EEQSolverGPU& operator=(const EEQSolverGPU&) = delete;

    /**
     * @brief Enable FP32-factor + FP64 iterative-refinement EEQ solve (WP-B, Jun 2026).
     *
     * Mixed-precision analog of LAPACK dsposv: factor the SPD Coulomb matrix in FP32
     * (cheap on FP64-weak consumer GPUs, e.g. GTX 1660 1/32), then refine the solution
     * with the FP64 residual r = b − A·x and an FP32 correction solve, 1–2 steps →
     * full FP64 accuracy. The FP64 matrix is retained (not factored in place) so the
     * residual is exact. Off by default; falls back to FP64 Cholesky / LU automatically
     * when the FP32 factor is not SPD. Applies to all SPD-Cholesky solve variants;
     * the indefinite LU fallback path stays FP64.
     *
     * @param enabled       true = FP32 factor + FP64 refinement; false = pure FP64.
     * @param refine_iters  Max FP64 residual / FP32 correction steps (default 2, min 1).
     */
    void setMixedPrecision(bool enabled, int refine_iters = 2);

    /// `-gfnff.farfield_shortcut`: false evaluates erf for every pair of the EEQ matrix/matvec kernels (default: 1/r from
    /// g r >= 6). The threshold is a device constant, process-wide per device. Claude Generated (Dec 19, 2026).
    void setFarfieldShortcut(bool on);

    /**
     * @brief Split the projected-PCG EEQ solve (WP7-E) of ONE molecule over several GPUs.
     *
     * Claude Generated (Sep 2026, docs/MULTI_GPU_GAPS.md F-3). Every participating device builds a
     * column block of the (symmetric) EEQ matrix and computes its block of each PCG matrix-vector
     * product; this device keeps the PCG recurrences. Per iteration only N doubles travel to each
     * helper and N/k back (peer copies). The matrix elements are bit-identical to the single-device
     * build; the products differ in summation order only.
     *
     * @param helper_devices  other devices (not this one); empty = off
     * @param min_atoms       use the split only from this many atoms on
     */
    void setSplitDevices(const std::vector<int>& helper_devices, int min_atoms);
    /// FP32 matrix mode only (cuda_eeq_fp32): split the 128 x 128 tiles of the lower triangle over the devices of
    /// setSplitDevices, 2 N^2 / n_gpu bytes each, instead of the FP64 column blocks. Claude Generated (Dec 2026); run on
    /// two Intel GPUs (SYCL), never on CUDA, so only the SYCL wrapper calls it.
    void setTileSplit(bool on);
    /**
     * @brief Mixed precision for the matvec of the split projected PCG (Claude Generated, Oct 2026).
     *
     * Besides the FP64 column blocks every device keeps an FP32 copy; the PCG iterations multiply with the FP32
     * copy and each round of iterations stops at rho times the residual it started from. Then the true residual
     * b - A q is formed with the FP64 matvec and the Krylov space restarts from it (defect correction), until the
     * FP64 residual meets the tolerance. The tolerance is the same as in the pure FP64 solve; only the cost of the
     * iterations changes (half the matrix traffic). Call before the first solve.
     *
     * @param on  false = FP64 matvec only
     * @param rho round reduction, e.g. 1e-5 (1e-3 and larger need more rounds; below ~1e-7 the FP32 error limits it)
     */
    void setSplitMixedPrecision(bool on, double rho = 1e-5);
    /// "" when off, else a one-line status (devices, columns, solves) or why it is not used.
    std::string splitStatus() const;

    /**
     * @brief Build N×N Coulomb matrix on GPU + Cholesky solve via cuSOLVER.
     *
     * @param natoms           Number of atoms N
     * @param nfrag            Number of fragments (typically 1)
     * @param cx               GPU pointer to [N] x-coordinates (Bohr, SoA)
     * @param cy               GPU pointer to [N] y-coordinates (Bohr, SoA)
     * @param cz               GPU pointer to [N] z-coordinates (Bohr, SoA)
     * @param alpha_corrected  Host [N] charge-corrected alpha² values (already squared!)
     * @param gam_corrected    Host [N] corrected hardness values
     * @param fraglist         Host [N] fragment ID per atom (1-indexed), empty for single-fragment
     * @param rhs_atoms        Host [N] RHS vector for atoms
     * @param rhs_constraints  Host [nfrag] target charges per fragment
     * @param out_z1           Host [N] output: A⁻¹ · b_atoms
     * @param out_Z2           Host [N*nfrag] output: A⁻¹ · C^T columns (column-major)
     * @return true on success, false if Cholesky fails (not SPD → caller falls back to CPU)
     */
    /**
     * @param force_refactor   If true: always rebuild matrix + dpotrf (full solve).
     *                         If false: reuse cached Cholesky factor L (lazy solve).
     *                         Caller decides based on geometry RMSD from last refactorization.
     *                         Default: true (always refactorize = matches reference).
     */
    bool solve(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* alpha_corrected,
        const double* gam_corrected,
        const std::vector<int>& fraglist,
        const double* rhs_atoms,
        const double* rhs_constraints,
        double* out_z1,
        double* out_Z2,
        double cutoff_sq = 0.0,
        bool force_refactor = true
    );

    /**
     * @brief WP2 variant: alpha, gam, rhs_atoms already on GPU.
     *
     * Eliminates per-step H2D upload of alpha_corrected, gam_corrected, and rhs_atoms.
     * alpha and gam come from uploadEEQTopologyParams (topology-constant);
     * rhs_atoms comes from k_build_eeq_rhs (written on main stream each step).
     * Caller must synchronize the main workspace stream before calling
     * (finalizeCNForCPU() satisfies this requirement).
     *
     * @param d_alpha_corrected  Device [N] alpha² (from FFWorkspaceGPU::getDeviceAlphaPtr())
     * @param d_gam_corrected    Device [N] gam+dgam (from FFWorkspaceGPU::getDeviceGamPtr())
     * @param d_rhs_atoms        Device [N] RHS from k_build_eeq_rhs
     * @param d_rhs_constraints  Device [nfrag] target charges (unused in GPU solve, for WP4)
     */
    bool solveWithDeviceRHS(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha_corrected,
        const double* d_gam_corrected,
        const double* d_rhs_atoms,
        const double* d_rhs_constraints,
        const std::vector<int>& fraglist,
        double* out_z1,
        double* out_Z2,
        double cutoff_sq = 0.0,
        bool force_refactor = true
    );

    /// ⚠️ NOT USED in production (kept for reference). ~4 s slower than solve() + CPU Schur.
    bool solveAndComputeCharges(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* alpha_corrected,
        const double* gam_corrected,
        const std::vector<int>& fraglist,
        const double* rhs_atoms,
        const double* rhs_constraints,
        double* out_charges,
        double cutoff_sq = 0.0
    );

    /**
     * @brief WP5-A: WP2 solve + GPU-side Schur complement (no D2H for z1/Z2).
     *
     * Replaces the 22 KB D2H + CPU O(N) Schur loop + 11 KB H2D with:
     *   - k_eeq_reduce_sums (sum z1, Z2 on GPU)
     *   - 2-scalar D2H (16 bytes) for lambda
     *   - k_eeq_schur_nfrag1 (charges stored in d_rhs[0..N-1])
     *
     * On success: charges available via getDeviceChargesPtr().
     * Caller must NOT call setEEQCharges() afterwards — use setEEQDeviceCharges() instead.
     *
     * Only supported for nfrag == 1 (fast path). Returns false for nfrag > 1
     * or if Cholesky fails; caller must fall back to CPU solve + setEEQCharges().
     *
     * @param rhs_c0         m_eeq_rhs_constraints[0] — target fragment charge (scalar)
     * @param force_refactor See solveWithDeviceRHS()
     */
    bool solveWithDeviceRHSAndGPUSchur(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha_corrected,
        const double* d_gam_corrected,
        const double* d_rhs_atoms,
        const std::vector<int>& fraglist,
        double rhs_c0,
        double cutoff_sq = 0.0,
        bool force_refactor = true
    );

    /// WP5-A: Device pointer to EEQ charges after successful solveWithDeviceRHSAndGPUSchur().
    /// Points to d_rhs[0..N-1] (valid until next solve call).
    /// EEQ stream is fully synced before return — safe to use immediately on any stream.
    double* getDeviceChargesPtr();

    /// Step B (May 2026): true if the last successful refactorization used the
    /// LU fallback (cusolverDnDgetrf) because Cholesky failed on an indefinite
    /// matrix. Persists across lazy solves until the next refactorization.
    /// Used by gfnff_gpu_method.cpp to log a one-line warning matching the
    /// CPU dispatcher's "ill-conditioned matrix → using LU" message.
    bool isUsingLUFallback() const;

    /// Step B (May 2026): leading minor index returned by cusolverDnDpotrf when
    /// the most recent Cholesky attempt failed. 0 if Cholesky succeeded.
    int getLastCholInfo() const;

    /// F8 (Claude Generated, Dec 2026): true once after a dense solve failed the FP64 residual check
    /// |b - A q|/|b| (ROCm, -gfnff.rocm_eeq_dense_check); clears the flag. The wrapper then takes the CPU EEQ
    /// for this step. CUDA has no such check and always returns false.
    bool consumeDenseResidualRejection();

    /**
     * @brief WP7-A: General Schur for nfrag > 1 (May 2026), full GPU-resident path.
     *
     * Generalizes solveWithDeviceRHSAndGPUSchur() to multi-fragment systems:
     *   - Single N×N Cholesky (cross-fragment Coulomb correctly retained).
     *   - dpotrs solves [b_atoms | C^T] in one call (nfrag+1 RHS columns).
     *   - GPU reduction yields Cz1[nfrag] + S[nfrag×nfrag] (8·nfrag·(nfrag+1) bytes D2H).
     *   - Tiny CPU Gauss-elim for λ; H2D upload (8·nfrag bytes).
     *   - One apply kernel produces charges in d_rhs[0..N-1].
     *
     * uploadFragmentTopology() must have been called first (provides d_atom_frag and
     * d_rhs_constraint_cols). Returns false on Cholesky failure or invalid topo —
     * caller must fall back to solveWithDeviceRHS() + CPU Schur.
     *
     * On success: charges available via getDeviceChargesPtr() (same contract as WP5-A).
     */
    bool solveWithDeviceRHSAndGPUSchurGeneral(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha_corrected,
        const double* d_gam_corrected,
        const double* d_rhs_atoms,
        const std::vector<int>& fraglist,
        const std::vector<double>& rhs_constraints,  ///< [nfrag] target charge per fragment
        double cutoff_sq = 0.0,
        bool force_refactor = true
    );

    // ── WP6: Batched per-fragment Cholesky (nfrag > 1) ──────────────────────

    /**
     * @brief Upload fragment topology for the batched Cholesky path (nfrag > 1).
     *
     * Claude Generated (May 2026): Topology-constant; call once per topology build
     * before any solveWithDeviceRHSAndGPUSchurBatched() call.
     * Computes fragment sizes, A-block offsets, sorted-atom permutation on CPU,
     * uploads all index arrays to GPU, pre-fills constraint cols (all-ones) in
     * d_rhs_blocks, and queries the cuSOLVER workspace for the largest fragment.
     *
     * @param nfrag    Number of fragments
     * @param fraglist [N] fragment ID per atom (1-indexed)
     * @param natoms   Total atom count N
     */
    void uploadFragmentTopology(int nfrag,
                                const std::vector<int>& fraglist,
                                int natoms);

    /// Returns true after a successful uploadFragmentTopology() call.
    bool isFragmentTopoValid() const;

    /**
     * @brief WP7-C: GPU PCG solver for nfrag>=1 (May 2026).
     *
     * Iterative O(k·N²) replacement for the WP7-A Cholesky path. Reuses WP7-A's
     * Schur-complement infrastructure: the (1+nfrag) PCG runs solve A·z1 = b and
     * A·Z2[:,f] = e_f independently, then k_eeq_reduce_fragment_sums + CPU Gauss-elim
     * + k_eeq_schur_general apply the constraint exactly. Warm-start uses
     * d_z1_persistent / d_Z2_persistent (kept across calls until topology changes).
     *
     * Returns false on PCG stall (max_iter reached without |r|<tol) — caller must
     * fall back to solveWithDeviceRHSAndGPUSchurGeneral (WP7-A).
     *
     * @param max_iter        Per-PCG-call iteration cap (e.g. 200).
     * @param tol             Convergence tolerance on |r| (e.g. 1e-10).
     * @param force_refactor  If true: rebuild A and re-extract Jacobi precond.
     * @param block_jacobi_max_frag_atoms  Skip the block-Jacobi build for any fragment larger
     *        than this many atoms (falls back to diagonal Jacobi for that step). See
     *        eeq_solver.h PARAM gpu_block_jacobi_max_frag_atoms.
     * @param block_jacobi_max_nfrag       Skip the block-Jacobi build entirely above this many
     *        fragments — its serial per-fragment cudaStreamSynchronize pair is the dominant
     *        cost at nfrag~1500+ regardless of fragment size. See PARAM
     *        gpu_block_jacobi_max_nfrag.
     */
    bool solveWithDeviceRHSAndGPUPCG(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha_corrected,
        const double* d_gam_corrected,
        const double* d_rhs_atoms,
        const std::vector<int>& fraglist,
        const std::vector<double>& rhs_constraints,
        int    max_iter,
        double tol,
        double cutoff_sq    = 0.0,
        bool   force_refactor = true,
        int    block_jacobi_max_frag_atoms = 300,
        int    block_jacobi_max_nfrag = 400
    );

    /**
     * @brief WP7-E: GPU projected PCG solver for nfrag>=1 (Sep 2026).
     *
     * Single-solve port of the CPU EEQSolver::solveWithProjectedPCG: instead of
     * (nfrag+1) independent PCG solves + a Schur reduction (WP7-C above), one PCG
     * runs directly in the constraint tangent space (Σ_{i∈frag} v_i = 0) and
     * returns the final charges in place at d_rhs[0..N-1] (getDeviceChargesPtr()).
     * Uses only the diagonal Jacobi preconditioner (no block-Jacobi cost) — this
     * is the path to use for many-fragment, large systems where WP7-C's
     * per-fragment solve loop and/or block-Jacobi setup are intractable (see
     * eeq_solver.h PARAM gpu_block_jacobi_max_nfrag doc / "curcuma EEQ-Löser-
     * Benchmark" project).
     *
     * Returns false on PCG stall (max_iter reached without |r|<=tol) — caller
     * must fall back to solveWithDeviceRHSAndGPUSchurGeneral (WP7-A).
     *
     * @param max_iter        Per-solve iteration cap (e.g. 500).
     * @param tol             Convergence tolerance on |r| (absolute, e.g. 1e-10).
     * @param force_refactor  If true: rebuild A and re-extract the Jacobi precond
     *                        (+ its per-fragment sum, sM).
     */
    bool solveWithDeviceRHSAndGPUProjectedPCG(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha_corrected,
        const double* d_gam_corrected,
        const double* d_rhs_atoms,
        const std::vector<int>& fraglist,
        const std::vector<double>& rhs_constraints,
        int    max_iter,
        double tol,
        double cutoff_sq    = 0.0,
        bool   force_refactor = true
    );

    /**
     * @brief Local-inverse preconditioner for the WP7-E projected PCG (eeq_ppcg_precond localinv).
     *
     * Claude Generated (Oct 2026). Built on the host (EEQSolver::buildLocalInverse, maths in
     * eeq_solver.h, LocalInversePreconditioner) and uploaded here as CSR: G (N x N), H = G C^T
     * (N x nfrag) and the dense S^-1 = (C G C^T)^-1 (nfrag x nfrag). While set, the projected
     * PCG applies z = G r - H S^-1 C G r instead of the diagonal Jacobi. CUDA and (Oct 2026)
     * ROCm (rocm/eeq_solver_hip.hiph); the wrapper calls it for Backend::has_localinv_upload.
     * The device-build members below are defined for CUDA and (Oct 2026) ROCm; the multi-GPU split is CUDA only.
     * @return false if the upload failed (preconditioner stays off)
     */
    bool setLocalInversePreconditioner(int N, int nfrag,
        const std::vector<int>& G_rowptr, const std::vector<int>& G_col, const std::vector<double>& G_val,
        const std::vector<int>& H_rowptr, const std::vector<int>& H_col, const std::vector<double>& H_val,
        const std::vector<double>& S_inv);
    void clearLocalInversePreconditioner();
    bool localInversePreconditionerActive() const;
    /// Solves in which the local inverse showed rz <= 0 / pAp <= 0 or stalled and Jacobi redid the solve.
    long localInverseRuntimeFallbacks() const;

    /**
     * @brief Build the local inverse G on the device (Claude Generated, Oct 2026).
     *
     * Marks a build for the next solveWithDeviceRHSAndGPUProjectedPCG call: there, after the EEQ
     * matrix A is on the device, G is built from it (one thread block per atom: neighbours within
     * ext_bohr in ascending atom order, dense block A[E,E] gathered from the device matrix,
     * Cholesky + one column of the inverse in shared memory, entries within radius_bohr kept,
     * G = (Gl + Gl^T)/2). The device applies z = P G r (P = orthogonal projection onto the
     * fragment constraints) instead of the host's constraint form G - H S^-1 H^T, so no S and no
     * nfrag limit. Definiteness: every local Cholesky pivot must be > 0 (else the build is
     * rejected), rz <= 0 / pAp <= 0 / stall stop the CG, and the converged charges must pass a
     * true residual |P(b - A q)| <= 2 tol; each failure redoes the solve with Jacobi.
     * Not available with the multi-GPU split (no full matrix on one device).
     */
    void requestLocalInverseDeviceBuild(double radius_bohr, double ext_bohr);
    /**
     * @brief Row-sum clamp of the device-built local inverse (Claude Generated, Dec 2026; eeq_localinv_clamp).
     *
     * With `on` a device-built G that made the CG break down (rz <= 0 / pAp <= 0 / stall) or fail the true-residual
     * check gets one repair before the Jacobi re-solve: G_ii += max(0, -s_i) with s_i the row sum of G
     * (k_li_clamp_rowsums, one thread per row, fixed order), then the solve is repeated with the repaired G; after the
     * first repair every later device build is clamped at once. Maths: LocalInversePreconditioner in eeq_solver.h.
     * Default on. Not part of the host-built G (EEQSolver::buildLocalInverse has its own clamp_mode).
     */
    void setLocalInverseClamp(bool on);
    /**
     * K3 (Oct 2026, Claude Generated): cudaEvent_t (as void*) recorded on the workspace main stream
     * after the solve inputs (coordinates, rhs_atoms) are written. When set, the WP7-E projected PCG
     * waits on this event instead of the legacy-stream barrier, which also waited for dc6dcn and every
     * Phase-1 worker stream. The caller sets it right before a solve and clears it (nullptr) after;
     * the other solve paths keep their implicit legacy-stream ordering.
     */
    void setInputReadyEvent(void* cuda_event);
    /**
     * K2/K3 (Oct 2026, Claude Generated): give the solver stream the greatest device priority, so the
     * latency-bound CG kernels (symv, dots, one host round trip per iteration) are scheduled ahead of
     * pending blocks of dc6dcn / dispersion running on default-priority streams; those fill the gaps.
     * Recreates the stream and rebinds the cuSOLVER/cuBLAS handles; call between solves.
     * @return false if the runtime refused (stream unchanged).
     */
    bool setStreamPriorityHigh(bool high);
    /// true when a device build can run for N atoms (single device, full matrix present).
    bool localInverseDeviceBuildPossible(int N) const;
    /// Counters of the local inverse on this device (builds of both kinds, failures, fallbacks).
    struct LocalInverseDeviceStats {
        long   builds = 0;              ///< successful device builds
        long   build_failures = 0;      ///< rejected device builds (pivot <= 0, pattern error, test hook)
        long   runtime_fallbacks = 0;   ///< solves redone with Jacobi (host or device build)
        long   residual_fallbacks = 0;  ///< part of runtime_fallbacks: true-residual check failed
        long   clamps = 0;              ///< Dec 2026: solves repaired by the row-sum clamp of the device-built G (no fallback)
        double last_build_ms = 0.0;     ///< wall time of the last device build (host clock, synchronised)
        double total_build_ms = 0.0;
        double last_true_residual_ratio = 0.0;  ///< |P(b - A q)| / tol of the last accepted device-build solve
        std::string last_why;           ///< reason of the last rejection or fallback
    };
    LocalInverseDeviceStats localInverseDeviceStats() const;

    /**
     * @brief Device buffers of this solver as (name, bytes) pairs, for the VRAM report of the GPU wrapper.
     *
     * Claude Generated (Dec 2026): read-only bookkeeping (CudaBuffer element counts times element size), no
     * runtime call; used by GFNFFGpuMethodImpl::reportDeviceMemory (-gfnff.dev_vram=1 or verbosity >= 3).
     * @param out appended to; one entry per buffer or buffer group, zero-sized ones included
     */
    void deviceMemoryReport(std::vector<std::pair<std::string, std::size_t>>& out) const;

    /**
     * @brief Batched per-fragment EEQ: independent N_f×N_f Cholesky + host Schur per fragment.
     *
     * Claude Generated (May 2026): Replaces single N×N Cholesky for nfrag > 1 systems.
     * Each fragment is solved independently (cross-fragment Coulomb = 0).
     * On success: charges for all N atoms available via getDeviceChargesPtr()
     *   (in global atom order, in d_rhs[0..N-1]).
     * Returns false if any fragment's Cholesky fails → caller falls back to CPU.
     *
     * uploadFragmentTopology() must have been called first.
     *
     * @param natoms            Total atom count N
     * @param nfrag             Number of fragments
     * @param cx/cy/cz          Device SoA coordinate pointers (global atom order)
     * @param d_alpha           Device [N] alpha² (from uploadEEQTopologyParams)
     * @param d_gam             Device [N] gam_corrected (from uploadEEQTopologyParams)
     * @param d_rhs_atoms       Device [N] RHS from k_build_eeq_rhs
     * @param rhs_constraints   Host [nfrag] target charge per fragment
     * @param cutoff_sq         Distance cutoff² (0 = no cutoff)
     * @param force_refactor    If false: reuse cached Cholesky factors (lazy solve)
     */
    bool solveWithDeviceRHSAndGPUSchurBatched(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha,
        const double* d_gam,
        const double* d_rhs_atoms,
        const std::vector<double>& rhs_constraints,
        double cutoff_sq = 0.0,
        bool force_refactor = true);

    /**
     * @brief Dense LU of the augmented EEQ system on the device (-eeq_solver.solve_method lu).
     *
     * Claude Generated (Oct 2026). Same semantics as the CPU `lu` (EEQSolver::dispatchSolve,
     * Eigen PartialPivLU of the full (N+nfrag) x (N+nfrag) matrix [A C^T; C 0]): the augmented
     * matrix is built on the device (column-major, M = N + nfrag), factorized with
     * cusolverDnDgetrf (partial pivoting) and solved for the one right-hand side
     * [b_atoms; Q_frag] with cusolverDnDgetrs. No Schur complement, no lazy factor reuse:
     * refactorized on every call, like the CPU. Works for nfrag >= 1.
     *
     * Needs uploadFragmentTopology() (d_atom_frag) and keeps an M x M device matrix
     * (623 MB at N = 7320, nfrag = 1502) for the lifetime of the solver.
     * On success: charges in d_rhs[0..N-1] (getDeviceChargesPtr()). Returns false on an
     * invalid topology, a too large system (M*M > INT_MAX) or an exactly singular U.
     */
    /**
     * @brief Bunch-Kaufman LDL^T of A_nn on the device (-eeq_solver.solve_method ldlt). Claude Generated (Oct 2026).
     *
     * Same semantics as the CPU ldlt (solveSchurLDLT: LAPACK dsytrf on A_nn, then the nfrag x nfrag
     * Schur complement): cusolverDnDsytrf (lower) + cusolverDnXsytrs on [b_atoms | C^T], then the
     * WP7-A reduction and Schur solve. Overwrites d_A (the cached Cholesky/LU factor of WP5-A/WP7-A
     * is invalidated). Memory as WP7-A: N x N matrix + N x (nfrag+1) right-hand sides.
     * On success: charges in d_rhs[0..N-1]. Returns false on an invalid topology or info != 0.
     */
    bool solveWithDeviceRHSAndGPUSchurLDLT(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha,
        const double* d_gam,
        const double* d_rhs_atoms,
        const std::vector<double>& rhs_constraints,
        double cutoff_sq = 0.0);

    bool solveWithDeviceRHSAndGPUAugmentedLU(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha,
        const double* d_gam,
        const double* d_rhs_atoms,
        const std::vector<double>& rhs_constraints,
        double cutoff_sq = 0.0);

    /// Host LAPACK dsytrs (uplo 'U', one right-hand side) on a dsytrf factor: EEQSolver::hostSytrsUpper,
    /// handed in by the wrapper so that the device TU needs no LAPACK of its own. Claude Generated (Nov 2026).
    using HostSytrsFn = bool (*)(int n, const double* factor, const int* ipiv, double* rhs);

    /**
     * @brief The linear solve of the Fortran reference on the augmented EEQ system
     *        (-eeq_solver.solve_method sytrf). Claude Generated (Nov 2026), AI-generated.
     *
     * Same semantics as the CPU sytrf (EEQSolver::dispatchSolve, solveAugmentedSytrfUpper): the
     * augmented matrix [A C^T; C 0] of order M = N + nfrag is built on the device (column-major, both
     * triangles, the element formula of the dense paths), factorised by Bunch-Kaufman LDL^T with
     * uplo upper, and solved for the one right-hand side [b_atoms; Q_frag]. Refactorised on every call.
     *   - CUDA: cusolverDnDsytrf (upper) + cusolverDnXsytrs (upper, nrhs 1) on the device.
     *     compiled as a translation unit (nvcc 13.4), not linked into a plugin, NOT run (no CUDA device): see
     *     docs/EEQ_SOLVER_CONTROL.md. `host_sytrs` is ignored.
     *   - ROCm: rocsolver_dsytrf (upper) on the device; rocSOLVER has no sytrs, so the factor
     *     (M x M) and the pivots are copied to the host and solved there with `host_sytrs`
     *     (O(M^2) per call plus an M^2 download): a reference path, not a performance path.
     * Needs uploadFragmentTopology() (0-based atom -> fragment map on the device) and keeps an
     * M x M device matrix for the lifetime of the solver.
     * On success: charges in d_rhs[0..N-1] (getDeviceChargesPtr()). Returns false on an invalid
     * topology, a too large system (M*M > INT_MAX), info != 0, or (ROCm) host_sytrs == nullptr or
     * host_sytrs failing (core without LAPACK).
     */
    bool solveWithDeviceRHSAndAugmentedSytrf(
        int natoms, int nfrag,
        const double* cx, const double* cy, const double* cz,
        const double* d_alpha,
        const double* d_gam,
        const double* d_rhs_atoms,
        const std::vector<double>& rhs_constraints,
        double cutoff_sq,
        HostSytrsFn host_sytrs);

private:
    std::unique_ptr<EEQSolverGPUImpl> m_impl;
    int m_max_natoms;
    int m_last_N = 0;  ///< cached N for workspace reuse

    // ── WP-B (Jun 2026): mixed-precision FP32-factor + FP64-refine helpers ──────
    // CUDA only: defined in eeq_solver_gpu.cu.  The ROCm TU implements the same two
    // steps as file-static functions (mixedFactorHip / mixedSolveRefineHip in
    // rocm/eeq_solver_hip.hiph), so for USE_ROCM these are declared but never used.
    /// FP32 Cholesky of the FP64 matrix currently in d_A (left intact). Stores the
    /// FP32 factor in d_A_f32. Returns the cuSOLVER info (0 = SPD success). Does NOT
    /// modify d_A, so the caller can fall back to the FP64 dpotrf/LU path on failure.
    int  mixedFactor(int N);
    /// Solve A·X = B (B in d_rhs, nrhs columns) by FP32 forward/back-substitution on
    /// the d_A_f32 factor + FP64 iterative refinement against the FP64 matrix in d_A.
    /// Leaves the FP64 solution in d_rhs (same contract as the dpotrs path).
    void mixedSolveRefine(int N, int nrhs);
};

#endif // USE_CUDA || USE_ROCM
