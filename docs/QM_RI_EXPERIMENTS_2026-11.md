# RI-JK exchange build: what was tried, what worked, what did not (Nov 6-7, 2026)

> 🤖 AI-run measurements, ⚙️ n = 1-2 per cell, one machine (Intel Core Ultra 9 285K, 24 threads, shared, load
> 8-37 during several runs), HF unless noted. Nothing here is ✅ TESTED. Numbers are copied from the linked documents;
> they were not re-measured for this overview.

Starting point: `-qm.ri jk` (stored B_Q,mn, dense K build, cost ~ naux n^2 nocc) was not faster than integral-direct exact
exchange on CPU for def2-SVP up to C64H130 ([QM_EXCHANGE_BENCHMARK_2026-11.md](QM_EXCHANGE_BENCHMARK_2026-11.md)).
Five ideas were measured in this order. Read this table before trying one of them again.

| # | Idea | Outcome | Why | Code | Details |
|---|---|---|---|---|---|
| 1 | Low-rank incremental dP: K(P_n) = K(P_ref) + K(dP), dP = V S V^T truncated | no-go, not built | rank(dP) stays ~2 nocc above 1e-6 until the last 1-2 builds; 57-63 % of a K build does not depend on the rank (rank 1 only 1.6-1.7x faster); bound on the K-build total <= 1.1x | none (probe never committed) | [benchmark doc, section low-rank](QM_EXCHANGE_BENCHMARK_2026-11.md#low-rank-incremental-ri-k-measured-not-built-nov-6-2026) |
| 2 | Blocked J/K kernel (remove staging copy, per-row J loop, operand packing) | works, opt-in | removes the rank-independent overhead | `-qm.ri_kernel blocked` | [QM_RI_KERNEL_2026-11.md](QM_RI_KERNEL_2026-11.md) |
| 3 | Block-sparse fitted B (tiles of aux atom x 16 AO functions) | works, opt-in | error and size grow with the system; C64H130/SVP 1.9x per build, 16 GB instead of 69 GB; rank update stays dense | `-qm.ri_sparse_threshold` | [QM_RI_SPARSE_2026-11.md](QM_RI_SPARSE_2026-11.md) |
| 4 | occ-RI-K: Pipek-Mezey local occupied orbitals, per-(Q, orbital) supports | no-go | X = B L does not shrink (92-99 % of blocks kept up to C32); selections that follow P cost extra SCF iterations; TZVP does not converge | `-qm.ri_occ_threshold`, INACTIVE | [QM_RI_OCCK_2026-11.md](QM_RI_OCCK_2026-11.md) |
| 5 | Q-index compression: project B onto Gram-matrix eigenvectors above a threshold | no-go | no spectral tail of def2-universal-JKFIT; 0-5 % of the rows at ~1e-7 Eh; setup cost exceeds the saving | `-qm.ri_qcomp_threshold`, INACTIVE | [QM_RI_QCOMP_2026-11.md](QM_RI_QCOMP_2026-11.md) |

## Follow-up (Nov 8, 2026): the cheap items of the root-cause analysis

[QM_RI_WHY_SLOWER_2026-11.md](QM_RI_WHY_SLOWER_2026-11.md) ranked the remaining overheads; the avoidable ones were then
implemented and measured in [QM_RI_SPEED_2026-11.md](QM_RI_SPEED_2026-11.md): #2 (blocked kernel) is the default now,
a thread-count-independent dynamic schedule (`-qm.ri_schedule`) and an idempotent start density for the first build
(`-qm.scf_guess_idempotent`) came on top (C32H66/def2-SVP 29.4 -> 21.1 s, C16H34/def2-TZVP 9.1 -> 6.7 s at 24 threads);
fusing the Coulomb pass into the exchange batches was measured and dropped. None of it changes the N^4 scaling.

## What is still true after all five

- Integral-direct exact exchange is faster than every RI-JK variant at C64H130/def2-SVP (96 s against 236 s with the sparse
  tensor, 358 s classic; 327 s with the Nov 8 defaults, 474 s classic in the same session). RI-JK is fastest for def2-TZVP.
- The cost that remains is the dense rank update K += X X^T (about a third of the dense flops) and the RI setup
  (about 90 s at C64H130/SVP). All truncation ideas attack the part that the blocked kernel and the sparse tensor
  already shrank; none removes the N^4 scaling.

## Where a new attempt could start (not measured unless stated)

- **Truncation that is linear in P** (occ-RI-K, #4): the selections follow P, so K becomes a non-linear function of P and DIIS
  slows down (27-29 instead of 20 iterations at C32). Selections fixed from the guess density, or exact builds for
  the last iterations, are untried.
- **Orbitals with faster-decaying AO tails** (#4): Pipek-Mezey with coefficient populations leaves AO coefficients
  above 1e-6 over ~15 Angstrom. Boys or PM with the overlap matrix are untried.
- **A cheaper RI setup** (#3, #4): at C64 the setup is a large part of the wall time; the L^-1 solve does not shrink with the
  threshold (#5).
- **A different auxiliary set** (#5): an over-complete set with a small orbital basis might have a spectral tail;
  def2-universal-JKFIT does not. Not measured.
- **Updating the Q projector during the SCF** (#5): only the converged density compresses (1.8-3x); the guess density
  misses by ~1e-5 Eh. Same non-linearity problem as #4, and the Gram matrix costs 2-3 builds per update.
- **Rank structure of dP** (#1): measured only for def2-TZVP alkanes; SVP, water clusters, other functionals not measured.

## Where the code is

- #2 and #3 are in `feature/qm` (opt-in, default off).
- #4 and #5 are in `feature/qm` as INACTIVE opt-in options (`-qm.ri_occ_threshold`, `-qm.ri_qcomp_threshold`, default 0,
  bitwise old behaviour; help text says "experimental, measured not beneficial"). Refused combinations and the known
  failure (occ-RI-K does not converge on C16H34/def2-TZVP) are in the two measurement documents. The first prototypes
  (with env switches, the occ v1 variant and the qcomp probe) are kept in the local, unpushed branch
  `archive/ri-experiments` on top of 7beb1487: one commit each, occ-RI-K prototype (cherry-pick of b084efae) and
  Q-index compression probe (cherry-pick of fadeb141). Not for merging, not built or tested after the cherry-pick.
  The older branches `feature/qm-ri-occk-prototype` and `feature/qm-ri-qcomp-prototype` carry the same two commits.
  The original commits `b084efae` and `fadeb141` are also kept as the local tags `archive/ri-occk-prototype` and
  `archive/ri-qcomp-prototype` (2026-11-23), so the two branches can be deleted without losing them. They are not merged
  into `feature/qm`: the commit messages say "not for merging", and the productive INACTIVE versions are already there.
- #1: never written. The method is described in the benchmark document above; the probe was a throwaway in
  `QMEngine::buildJK` at base commit 8ccbf3c8.
- Also measured earlier and documented in the benchmark document: FP32 CPU RI-JK (slower than FP64), thread scaling
  and the bandwidth test; GPU RI-JK is limited by the FP64 rate of the GeForce card (hypothesis, not isolated).
