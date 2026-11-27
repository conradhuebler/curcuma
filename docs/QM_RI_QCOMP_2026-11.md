# Q-index compression of the RI-JK tensor, measured, not built (Nov 7, 2026)

> 🤖 AI-generated measurement, n = 1 per cell, one machine (Intel Core Ultra 9 285K, 24 threads, shared: load 34-37
> from other jobs during all curcuma runs). Not ✅ TESTED. **Outcome: no-go, measured not beneficial.** The gram
> variant is in the tree since Nov 7, 2026 as an INACTIVE, default-off option (`-qm.ri_qcomp_threshold`, section
> [Code](#code)) for transparency and reproduction only; the PySCF probe is `scripts/ri_qcomp_probe/probe_pyscf.py`.

Question: can the auxiliary dimension of the stored fitted tensor B^Q_mn (naux rows) be reduced to k < naux rows
B'^k = sum_Q U_Qk B^Q, so that the J/K builds (work proportional to the number of rows) and maybe the setup solve get
cheaper? Go rule set before measuring: total-energy error <= ~1e-7 Eh against the dense RI-JK at a threshold that
gives >= 1.3x fewer rows, composable with `-qm.ri_kernel blocked` and `-qm.ri_sparse_threshold`.

## Which compression is sound

Any orthogonal projection of the fitted rows, B' = U_k^T B with U_k^T U_k = 1, gives the approximate integrals
(mn|ls)' = B^T U_k U_k^T B, which stay positive semidefinite and below the RI integrals B^T B. It is a Coulomb-metric
fit in a subspace of the auxiliary space: the J energy stays a lower bound and its extra error is the squared norm of
the extra fit residual (second order, Dunlap's robust-fit argument applied to the subspace). So a projection cannot
collapse the SCF the way the non-PSD truncation of `-qm.ri_sparse_threshold 1e-5` did (-10.4 Eh in
[QM_RI_SPARSE_2026-11.md](QM_RI_SPARSE_2026-11.md)), and every SCF below converged in the usual number of iterations.
The open choice is the subspace:

| Variant | Subspace = leading eigenvectors of | Usable before the SCF? |
|---|---|---|
| gram | M = B W B^T over all AO pairs (W = 2 for off-diagonal packed pairs: full-matrix Frobenius norm; Eckart-Young optimal for the whole ERI matrix) | yes |
| gramoa_g | M = sum_Q,P sum_(m,i) X^Q_mi X^P_mi, X^Q = B^Q V, V V^T = guess density (minao) / 2: one index weighted by the occupied space | yes (guess density) |
| gramocc | M over the occupied-occupied pairs (C^T B^Q C) of the CONVERGED density | no: upper bound of any density-weighted scheme |
| gramocc_g | the same with the guess density | yes |
| metric | drop eigenvalues w < t of the Coulomb-normalised metric (as `-qm.ri_metric eigen -qm.ri_metric_cutoff t`) | yes |

## Measurements

HF, def2-universal-JKFIT, SCF to 1e-10. "rows" = naux / k (work factor of a build); dE = E(compressed) - E(dense RI-JK)
after a full SCF (the first-order errors at the fixed dense density agree with these to about 1 % in every row shown). Geometries: the alkanes and
(H2O)20 of the earlier RI documents (session scratchpad, not optimised), benzene from `test_cases/structures/small/`.
gram on C16H34/SVP, C32H66/SVP, C16H34/TZVP and (H2O)20 from the curcuma probe (8 threads, `-qm.ri_kernel blocked`);
benzene and all density-weighted and metric variants from a PySCF 2.14 probe on PySCF's own DF tensor (same aux set,
SCF restarted from the dense density). Cross-check: on C16H34/SVP both probes keep the same k (1767 at 1e-5, 1610 at
1e-4) and give the same dE (+5.10e-7 / +1.68e-5 Eh).

**gram (density independent)**, smallest eigenvalue of M in brackets:

| t | benzene/SVP (558) [1e-7..1e-6] | C16H34/SVP (1812) [2.0e-6] | C32H66/SVP (3588) [1.5e-6] | C16H34/TZVP (1812) [3.3e-5] | (H2O)20/SVP (2260) [1.6e-6] |
|---|---|---|---|---|---|
| 1e-4 | 1.185x, +6.9e-6 | 1.125x, +1.7e-5 | 1.125x, +3.1e-5 | 1.010x, +5.4e-7 | 1.083x, +4.9e-5 |
| 1e-5 | 1.051x, -3.5e-8 | 1.025x, +5.1e-7 | 1.027x, +1.1e-6 | 1.000x (none dropped) | 1.013x, +1.9e-7 |
| 3e-6 | - | - | - | - | 1.003x, +6.0e-8 |
| 1e-6 | 1.007x, +4.4e-9 | 1.000x | - | - | 1.000x |

**Density-weighted subspaces** (PySCF):

| Variant, t | benzene/SVP | C16H34/SVP | (H2O)20/SVP | C16H34/TZVP |
|---|---|---|---|---|
| gramoa_g 1e-4 | - | 1.711x, +2.7e-4 | 1.687x, +4.5e-4 | 1.312x, +6.6e-5 |
| gramoa_g 1e-5 | 1.345x, +7.6e-6 | 1.294x, +2.6e-5 | 1.305x, +5.8e-5 | 1.103x, +3.3e-6 |
| gramoa_g 1e-6 | 1.139x, +3.0e-7 | 1.088x, -4.7e-7 | 1.059x, -1.4e-6 | 1.012x, +7.4e-8 |
| gramoa_g 1e-7 | 1.041x, +1.4e-8 | 1.011x, +4.3e-8 | 1.004x, +1.1e-8 | 1.000x |
| gramocc (converged) 1e-8 | 3.00x, +6.6e-8 | 2.76x, +6.2e-7 | 2.28x, +1.2e-6 | 2.98x, +4.5e-7 |
| gramocc (converged) 1e-9 | 2.70x, +5.6e-9 | 2.26x, +6.3e-8 | 1.77x, +1.3e-7 | 2.52x, +5.1e-8 |
| gramocc_g 1e-9 / 1e-10 | 1.37x, +1.0e-5 / 1.18x, +8.9e-6 | - | - | - |
| metric 1e-6 / 1e-7 | 1.020x, -3.8e-6 / 1.002x, +4.2e-8 | 1.013x, -6.9e-6 / 1.001x, +5.7e-7 | - | - |

**Time** (curcuma probe, 8 threads, load ~35, so per-build differences below ~10 % are noise): the extra setup is the
Gram matrix (one pass over B, naux^2 npair flops, OpenMP over sequential-BLAS GEMMs), its eigendecomposition (Eigen,
single-threaded) and the projection U_k^T B (2 k naux npair flops):

| System | dense setup factor/B | Gram + eig + project | ms per build dense / t 1e-5 / t 1e-4 | wall dense / 1e-5 / 1e-4 |
|---|---|---|---|---|
| C16H34/SVP | 1.2 s | 2.6 + 2.1 + 2.1 s | 521 / 461 / 434 | 14 / 20 / 21 s |
| C32H66/SVP | 15.3 s | 32.9 + 41.3 + 29.5 s | 4770 / 4740 / 4093 | 127 / 230 / 209 s |

The setup solve L^-1 T does not shrink: B' = (L^-T U_k)^T T would replace the triangular solve (naux^2 npair) by a
GEMM of 2 k naux npair flops, cheaper only for k < naux / 2, and U_k needs the Gram matrix first (another naux^2
npair). Even at k = naux / 1.125 the setup costs about 4x the dense one.

## Reading

- **def2-universal-JKFIT has no tail to cut.** The Gram spectrum over all AO pairs ends at 1.5e-6..2e-6 (SVP) and
  3.3e-5 (TZVP): every fit direction is used by the orbital-pair space. A threshold that keeps the error at ~1e-7 Eh
  removes 0-3 % of the rows (W20 1.003x at 6e-8, C16/SVP 1.025x already at 5.1e-7, TZVP nothing below 1e-4). The
  ratio does not improve from C16 to C32 (1.025x / 1.027x at 1e-5), and the error per threshold is extensive (5.1e-7 ->
  1.1e-6). The metric eigenvalue cut is worse at the same reduction (its small eigenvalues are the large ones of
  J^-1).
- **Weighting by the occupied space helps only with the converged density.** The guess-density projector for X = B V
  (gramoa_g) reaches 1.3x only at 2.6e-5..6.6e-5 Eh, at ~1e-7 it is 1.00-1.04x (TZVP 1.012x at 7.4e-8). The occupied-occupied Gram of the
  converged density would allow 1.8-2.7x at ~1e-7 (it is the subspace that carries the energy at that density), but
  with the guess density the same construction misses by 1e-5 Eh at 1.2x (benzene), so it needs the SCF density, i.e.
  a projector updated during the SCF: a P-dependent, non-linear truncation of the kind that slowed or stalled the SCF
  in [QM_RI_OCCK_2026-11.md](QM_RI_OCCK_2026-11.md), plus a Gram matrix (~2-3 builds of work) per update. The
  advantage also shrinks with size (benzene 2.7x, C16 2.3x, (H2O)20 1.8x at 1e-9; C16/TZVP 2.5x).
- **Cost.** Even where rows are dropped, the Gram matrix and projection cost 4-7x the dense setup (C32/SVP +104 s
  against at most ~0.7 s saved per build).

## Decision: no-go

No variant usable before the SCF meets the rule (error <= ~1e-7 Eh with >= 1.3x fewer rows): the best is gram at
1.003x-1.05x (water, benzene) and gramoa_g at 1.01x-1.04x. The physical soundness of the projection (PSD, robust,
no SCF collapse) is confirmed, but the compact JKFIT basis leaves nothing to project away. The remaining RI-JK levers
stay those in TODO.md (sparse tensor default, a cheaper setup, the K rank update).

## Code

Since Nov 7, 2026 in `qm_ri.cpp` section 4e (`RIJK::qcompProject`, called at the end of the Cholesky setup), marked
`INACTIVE (2026-11): measured not beneficial, switch -qm.ri_qcomp_threshold`; TODO.md section 7 holds the entry. It
exists for transparency and reproduction of the gram rows above, not for use.

- `-qm.ri_qcomp_threshold t` (default 0 = off, bitwise the code before: md5 of the SCF lines and E_elec identical to a
  build of 7beb1487 for benzene, C16H34 and (H2O)20, def2-SVP, RI-JK classic and blocked kernel, 4 threads). Only the
  density-independent gram variant is implemented (it replaces the env probe `CURCUMA_QM_RI_QCOMP_PROBE=<t>`); the
  density-weighted and metric variants exist only in the PySCF probe. The RI setup line names the kept rows.
- Refused with an error: open shell, an RI gradient, `-qm.ri_metric eigen` (or a failed Cholesky), batched storage (also
  when `auto` storage would fall back to batched), `-qm.ri_mixed_precision true`, `-qm.ri_fit_radius`,
  `-qm.ri_sparse_threshold`, `-qm.ri_occ_threshold`, a negative value. `-qm.ri j` only warns (ignored); `-gpu` is a
  counted fallback (`qm_ri`). RI-MP2/LMP2/double hybrids do not reuse the compressed SCF tensor (own setup).
- Tests: `ctest -L qm_ri_qcomp` (`test_cases/qm_ri_qcomp`): default unchanged, all rows kept = dense to 1e-10 Eh,
  vs dense RI-JK <= 1e-7 Eh with rows dropped (def2-SVP: benzene t 1e-5 531/558 rows, -3.0e-8 Eh;
  water octamer t 3e-6 888/904, +1.5e-8 Eh), repeat at 4 threads
  bitwise, ri-mp2 not reusing the tensor, refusals.
- PySCF probe (kept for reproduction): `NT=<threads> python3 scripts/ri_qcomp_probe/probe_pyscf.py <xyz> <basis>
  gram,gramoa_g,gramocc,metric` (PySCF 2.14), prints k, naux/k and dE at fixed density and after an SCF per threshold.

## Not tested

Bases other than def2-SVP/TZVP, aux sets other than def2-universal-JKFIT (an over-complete aux set such as def2-QZVPP
fitting with a small orbital basis may compress), KS functionals, open shell, GPU, elements other than H/C/O,
systems larger than C32H66, combination with `-qm.ri_sparse_threshold` (moot after the no-go), timings on an idle
machine or at 24 threads.
