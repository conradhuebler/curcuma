# occ-RI-K: RI-JK exchange from local occupied orbitals, measured, not built (Nov 6, 2026)

> 🤖 AI-generated prototype and measurement, n = 1 per cell, one machine. Not ✅ TESTED. **Outcome: no-go for an opt-in
> option in this form.** The prototype code is not on this branch; it is kept on the local, unpushed branch
> `feature/qm-ri-occk-prototype` (one commit on top of this one, not meant for merging).

Question (TODO.md, from [QM_RI_SPARSE_2026-11.md](QM_RI_SPARSE_2026-11.md)): the sparse RI tensor leaves the rank
update K += X X^T (X^Q = B^Q V) dense, about a third of the RI-K flops. Because K = sum_Q B^Q P B^Q does not depend on the
factor of P = L L^T, K can be built from local occupied orbitals L instead of the canonical V; then X^Q(mu, i) is
negligible for most (fit atom, AO tile, orbital) blocks, and both the product X = B L and the rank update could be cut.
The earlier probe (pivoted-Cholesky factor, element-wise supports) predicted 22 % of the rank-update flops at
C32H66/def2-SVP, threshold 1e-6, K error 8.8e-9 Eh. This document records the prototype that was built to check it.

## What the prototype did

On the tile tensor of `-qm.ri_sparse_threshold` (aux atom x orbital tile x orbital tile, all tiles kept when the
sparse threshold is 0), per SCF build, one threshold t (`-qm.ri_occ_threshold`):

1. Factor L of P: pivoted Cholesky (Aquilante et al., J. Chem. Phys. 125, 174101 (2006)), then Pipek-Mezey rotations
   with coefficient populations sum_{mu on A} L_mu,i^2 (Pipek, Mezey, J. Chem. Phys. 90, 4916 (1989); no overlap matrix
   needed, any rotation keeps P = L L^T), columns sorted by their dominant atom.
2. Factor blocks: L(T, i) used only where max |L(T, i)| > t (runs of orbitals per AO tile T).
3. X^Q(I, O) += B^Q(I, J) L(J, O) over the kept tiles; X blocks (aux atom, tile T, orbital i) with max |X| <= t dropped;
   K(S, S) += G G^T per batch of 4 orbitals on the union S of their kept tiles (SYRK into a block of K or a scratch
   matrix plus scatter). J exact for the held tensor (g_Q = Tr(B^Q P) over all kept tiles).
4. Selections (factor blocks, X blocks, rotation) frozen once max |P - P_prev| < 1e-2, so the Fock matrix is smooth from
   then on. Two variants of the factor after the freeze: v1 = Cholesky in the frozen pivot order times the frozen
   rotation U; v2 = L = P W (W^T P W)^-1/2 with the frozen local orbitals W (exact, L L^T = P).

Refusals were wired as for the sparse tensor (open shell, gradient, eigen metric, batched storage, `-gpu` counted
fallback). Default 0 = old code path (not md5-checked, since nothing is committed).

## Measurements

HF, `-qm.ri jk`, def2-universal-JKFIT, `-qm.scf_threshold 1e-10`, 24 threads (Intel Core Ultra 9 285K, MKL sequential).
The machine was shared: load 8-20 from other jobs during most runs, so differences below ~20 % are not significant.
Geometries: the alkanes and water cluster of the earlier RI documents (session scratchpad, not optimised).
"base" = same binary without the option; "sp8" = `-qm.ri_sparse_threshold 1e-8` in both runs of a row. dE = E(occ) -
E(base) after the SCF. Flops are given as a share of the dense RI-K flops (X: 2 n^2 r, rank update: n^2 r per fit row);
"factor runs" = share of the n x r factor inside the kept (tile, orbital) runs.

| System / basis | variant | dE (Eh) | SCF iter. occ / base | ms per build occ / base | X flops | rank-update flops | factor runs |
|---|---|---|---|---|---|---|---|
| C16H34 / SVP | v1, t 1e-6 | -1.3e-9 | 20 / 20 | 132 / 122 | 97 % | 59 % | 95 % |
| C32H66 / SVP | v1, t 1e-5 | -2.5e-7 | 41 / 20 | 1054 / 1968 | 91 % | 9 % | 86 % |
| C32H66 / SVP | v1, t 1e-6 | +2.0e-8 | 29 / 20 | 1104 / 1968 | 95 % | 18 % | 92 % |
| C32H66 / SVP | v1, t 1e-6, factor threshold 1e-4 | no SCF | 100+ / 20 | 1129 / 1968 | 87 % | 19 % | 78 % |
| C32H66 / SVP | v1, sp8, t 1e-6 | +1.9e-8 | 29 / 20 | 654 / 837 | 34 % | 18 % | 92 % |
| C32H66 / SVP | v1, sp8, t 1e-7 | +1.4e-9 | 28 / 20 | 966 / 837 | 35 % | 33 % | 95 % |
| C32H66 / SVP | v2, sp8, t 1e-6 | +1.3e-8 | 27 / 20 | 625 / 837 | 33 % | 22 % | 87 % |
| C64H130 / SVP | v1, sp8, t 1e-6 | +1.1e-7 | 23 / 21 | 4568 / 12274 | 14 % | 4 % | 72 % |
| C64H130 / SVP | v2, sp8, t 1e-7 | -2.0e-10 | 21 / 21 | 4627 / 12274 | 12 % | 10 % | 63 % |
| C16H34 / TZVP | v1, sp8, t 1e-6 | +2.1e-9 (E converged) | 100+ / 34 | 449 / 289 | 68 % | 62 % | 99 % |
| C16H34 / TZVP | v2, t 1e-6 | no SCF | 100+ / - | 410 / - | 99 % | 69 % | 99 % |
| (H2O)20 / SVP | v1, t 1e-6 | +3.4e-9 | 23 / 23 | 312 / 323 | 97 % | 72 % | 96 % |
| (H2O)20 / SVP | v1, sp8, t 1e-6 | +3.5e-9 | 23 / 23 | 289 / 261 | 92 % | 72 % | 96 % |

The v1 rows sort the orbitals by their AO-index centroid and do one rank update per orbital; the v2 rows sort by the
dominant atom and batch 4 orbitals per rank update; otherwise the kernels are the same. "base" without sp8 is the dense
tensor with the default classic kernel (the blocked kernel is ~1.4x faster per build, QM_RI_KERNEL_2026-11.md).

Wall time of the whole `-sp` call: C64H130 sp8 379 s, sp8 + occ 1e-6 (v1) 236 s, sp8 + occ 1e-7 (v2) 208 s (setup
~90 s in all three; load 8-20 from other jobs); the integral-direct exact exchange took 96 s in
[QM_EXCHANGE_BENCHMARK_2026-11.md](QM_EXCHANGE_BENCHMARK_2026-11.md). C32H66: sp8 27.2 s, sp8 + occ 1e-6 (v1) 30.5 s,
(v2) 28.2 s (more iterations).

Localisation cost: pivoted Cholesky + Pipek-Mezey sweeps 5-7 ms per build at C32H66 (n 778, r 129), 40 ms at
C64H130 (n 1546, r 257) against builds of 0.6-4.6 s; it does not eat the gain.

Additional findings:

- **The product X = B L does not get cheaper below ~C64.** The coefficients of the local orbitals in the AO basis fall by
  about one decade per two AO tiles (~2.5 A of chain) and stay above 1e-6 over ~15 A (dump of max |L| per tile for a
  central orbital of C32H66). At t = 1e-6, 92-99 % of the (tile, orbital) blocks are kept up to C32 and 72 % at C64.
  Raising only the factor threshold breaks the SCF (1e-4: no convergence in 100 iterations at C32H66, still 78 % kept).
  The rank update shrinks as predicted by the probe (18 % at C32/SVP, 4 % at C64/SVP), but it is only a third of the work.
- **SCF convergence.** Selections that follow P give noise of the size of the truncation in the Fock matrix (C16H34
  without freezing: 69 instead of 37 iterations). Frozen selections remove the noise but K(P) is then a non-linear
  function of P (truncation in a P-dependent orbital basis), and DIIS slows down below that level: C32H66 27-29 instead
  of 20 iterations, C16H34/def2-TZVP not converged to 1e-10 in 100 iterations with either variant. In v2 the frozen
  orbitals drift out of the frozen blocks: the K error at fixed density (`CURCUMA_QM_RI_OCC_CHECK`, compared with the
  tile tensor) grew from 1e-6 to 5.7e-5 within 8 builds after the freeze at C16H34/TZVP. Two attempts did not fix
  def2-TZVP: Pipek-Mezey converged to 1e-15 instead of 1e-10 (still no SCF), and dropping a tile by
  max |X(T, i)| max |X(., i)| <= t instead of max |X(T, i)| <= t (C16H34/TZVP t 1e-7: 3.4e-5 Eh off, 57 iterations).
  The SCF failures are on def2-TZVP only; all def2-SVP runs converged (C8H18 def2-TZVP also converged, 20 iterations,
  K error 4e-7 per build).
- **Compact systems gain nothing** ((H2O)20: 72 % of the rank update, 92-97 % of X).

## Decision: no-go

Rule set before the build: extra energy error <= ~1e-7 Eh at a threshold, flops well below the sparse/blocked path at
C32 and above, localisation not eating the gain. The error rule holds at t = 1e-6 (<= 2e-8 at C32, 1.1e-7 at C64) and
the localisation is cheap, but (a) at C32H66 the extra SCF iterations cancel the 1.3x per-build gain over the sparse
tensor (wall 30.5 s against 27.2 s), (b) the only clear gain (C64H130, 2.65x per build at t = 1e-7 with the same 21
iterations and -2e-10 Eh, 208 s against 379 s) is still about 2x slower than exact integral-direct exchange on this
machine because of the RI setup, (c) SCFs on C16H34/def2-TZVP did not converge (to the 1e-10 test threshold in v1, at
all in v2) and in v2 the K error there grew to 5.7e-5. An opt-in that can stall the SCF on a plain alkane with def2-TZVP
is not worth shipping; the C64 result says the idea pays off at that size once the robustness problem is solved.

What would be needed for another attempt (not done):

- a truncation that is linear in P (masks on B or on the AO pairs of K, not in an orbital basis), or exact builds for
  the last SCF iterations (the occ builds then only accelerate the early ones; at C32 that saves ~1/2 of the builds at
  ~1.3x each, little);
- orbitals with faster decaying AO coefficients (overlap-weighted Pipek-Mezey or Boys with S; the coefficient-PM here
  needs no S but was not compared with them), or domains in the auxiliary index (the local fit, error 7.7e-6 Eh);
- a cheaper RI setup at C64 and above, without which no RI-K variant beats exact exchange for def2-SVP there.

## Not tested

Kohn-Sham functionals, open shell, GPU, elements other than H/C/O, bases other than def2-SVP/TZVP, systems other than
alkanes and one water cluster, thread counts other than 24 (and 8 once), repeated timings on an idle machine.
