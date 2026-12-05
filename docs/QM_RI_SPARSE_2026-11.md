# Sparse fitted RI-JK tensor, `-qm.ri_sparse_threshold` (Nov 6, 2026)

> 🤖 AI-generated code and measurement, ⚙️ machine-tested (`ctest -L qm_ri_sparse`). Not ✅ TESTED. An APPROXIMATION
> (opt-in, default 0 = the dense tensor). Measured on ONE machine (Intel Core Ultra 9 285K, 8 P + 16 E cores, AVX2, MKL
> sequential under OpenMP, 24 threads, shared with other jobs), on linear alkanes and two water clusters only. Human
> production test pending.

Motivation: the dense CPU RI-JK (`-qm.ri jk`) stores B^Q_mn = sum_P (L^-1)_QP (P|mn) for every fit function Q and pair
mn (naux x n(n+1)/2 doubles) and builds K in naux n^2 nocc operations; at C64H130/def2-SVP that is 70 GB and 3.7x slower
than exact exchange ([QM_EXCHANGE_BENCHMARK_2026-11.md](QM_EXCHANGE_BENCHMARK_2026-11.md)). The raw integrals (P|mn) are
screened at setup, the fit with the dense inverse factor L^-1 was assumed to destroy that sparsity. Step 1 measured how
sparse B really is before anything was built.

## Step 1: sparsity of B and the error of dropping it (throwaway probe, not committed)

Probe in `RIJK::build` (env-gated `CURCUMA_RI_SPARSE_PROBE`, removed again; the session patch was not brought into the
tree on Nov 7, 2026: it applies only to the qm_ri.cpp before the sparse tensor, and step 2 below implements its
conclusion): on the converged density of the final SCF build, the tensor is cut into
blocks (aux atom A) x (block of the orbital pair), a block is dropped when max |B| over it is <= thr, and J/K are rebuilt
from the truncated tensor. "Stored" = doubles of the kept blocks / doubles of the dense packed tensor; dE = change of
1/2 Tr(PJ) - 1/4 Tr(PK) at the fixed density (first-order energy error; the relaxed SCF error is measured in step 2).
HF, `-qm.ri jk`, def2-universal-JKFIT. The probe binary linked the reference BLAS (only its timings are affected, not
reported). Element = single entries above thr.

**Cholesky-fitted B (the current tensor), blocks (aux atom, orbital shell pair):**

| thr | C16H34/SVP stored / elements | C32H66/SVP stored / elements | C16H34/TZVP stored / elements | (H2O)20/SVP stored / elements |
|---|---|---|---|---|
| 1e-4 | 0.161 / 0.047 | 0.067 / 0.015 | 0.183 / 0.049 | 0.076 / 0.026 |
| 1e-6 | 0.312 / 0.174 | 0.150 / 0.067 | 0.315 / 0.173 | 0.182 / 0.103 |
| 1e-7 | 0.348 / 0.239 | 0.178 / 0.104 | 0.354 / 0.229 | 0.236 / 0.155 |
| 1e-8 | 0.377 / 0.285 | 0.196 / 0.136 | 0.383 / 0.271 | 0.298 / 0.208 |
| 1e-9 | 0.400 / 0.316 | 0.211 / 0.159 | - | 0.353 / 0.262 |
| 1e-10 | 0.427 / 0.340 | 0.225 / 0.175 | - | 0.394 / 0.316 |

Blocks (aux atom, orbital ATOM pair), stored: C16/SVP 0.524 / 0.567 / 0.622 / 0.658 at 1e-7 / 1e-8 / 1e-9 / 1e-10,
C32/SVP 0.274 / 0.304 / 0.333 / 0.367, (H2O)20 0.639 / 0.702 / 0.769 / 0.825. The fraction halves from C16 to C32 at
every threshold: the kept part grows about linearly with the chain, the dense tensor quadratically.

Fixed-density energy error of the shell-pair truncation (Eh; J part dominates, K part in brackets):

| thr | C16H34/SVP | C32H66/SVP | C16H34/TZVP | (H2O)20/SVP |
|---|---|---|---|---|
| 1e-6 | -1.7e-4 | -8.3e-4 (K +5.5e-6) | +6.3e-5 | +3.7e-4 |
| 1e-7 | -1.4e-5 | -6.9e-5 (K +5.2e-7) | +5.2e-9 | -3.4e-6 |
| 1e-8 | -2.3e-7 | -4.1e-6 (K +1.6e-8) | -3.8e-7 | -8.0e-8 |
| 1e-9 | +4.7e-8 | +7.6e-8 (K -6.7e-10) | - | +1.5e-8 |
| 1e-10 | +4.2e-9 | +2.0e-8 (K -2.7e-11) | - | +9.0e-10 |

The J error is 10-100x the K error: g_Q = Tr(B^Q P) sums many dropped small elements of the same sign (the charge of
distant pair densities).

Alternatives measured on the same densities:

- **Symmetric metric J^-1/2** (`-qm.ri_metric eigen`, rows rotated by U back to fit functions): denser, C16/TZVP stored
  0.348 / 0.402 / 0.458 at 1e-6 / 1e-8 / 1e-10 against 0.315 / 0.383 / - for Cholesky, error at 1e-8 -7.6e-7.
- **Raw (P|mn)** (normalised, before the fit; K then needs L^-1 on the truncated tensor): denser than the fitted B,
  C16/TZVP 0.373 / 0.427 at 1e-6 / 1e-8, (H2O)20 0.263 / 0.370 against 0.182 / 0.298. The fit removes the long-range
  part: row Q of B is the part of (Q|mn) that the fit functions before Q do not describe.
- **"Support-dense"** storage (per aux atom all pairs within the AO shells that occur in a kept block): no gain, every aux
  atom touches every AO shell (support 0.94-1.00 of n already at 1e-4).
- **Local occupied orbitals** (iv, pivoted-Cholesky factor of P, X^Q = B^Q L truncated per (aux atom, AO atom, orbital)):
  C32/SVP kept X 0.164 / 0.288 / 0.430 / 0.571 at 1e-4 / 1e-5 / 1e-6 / 1e-7, ideal K flops (sparse per (Q, orbital))
  0.051 / 0.117 / 0.223 / 0.365, K error 1.1e-4 / 1.7e-6 / 8.8e-9 / -1.9e-10. Promising for the K rank update (the
  part tiles cannot reduce, below), but only with per-(Q, orbital) supports; with per-aux-atom supports the rank update
  stays 0.97-1.0 of dense. Not built: needs localisation every SCF step (frozen pivots as in the local fit) and a
  scatter-gather kernel; left as the next lever (TODO.md).
- **Local fit** `-qm.ri_fit_radius` (existing): its error E(R) - E(global) is 7.7e-6 Eh at R = 12 Bohr for C30H62
  ([WP10](DFT_ROADMAP/WP10_korrelation_ri_mpn_ccsd.md)), 70x the 1e-7 target at the largest measured radius; not pursued.

Go/no-go (rule set before the build: extra error <= 1e-7 Eh at C32/SVP, <= 35 % of the blocks at C32, clearly falling
from C16 to C32 to C64): Cholesky B with shell-pair blocks at 1e-9..1e-10 meets the error (7.6e-8, 2.0e-8) with 21-23 %
stored at C32 and 40-43 % at C16. **Go** for (i), a block-sparse B with dense small blocks. C64 could not be probed (the
dense C64 setup with the reference-BLAS probe binary did not finish in 55 min); with the implemented 16-function tiles
the stored fraction at 1e-8 is C16/SVP 66 % (probe) -> C32/SVP 38 % -> C64/SVP 19 %, so the C64 condition holds too.

## Step 2: what was built

`-qm.ri_sparse_threshold t` (registry module `qm`, catalog group `qm_ri`), `src/core/energy_calculators/qm_methods/qm_ri.cpp`
section 4c (`RIJK::setupSparse`, `RIJK::buildSparse`, `RIJK::sparseCoulombFromG`):

- Granularity: groups = the aux functions of one atom (contiguous rows of B); orbital tiles = runs of whole consecutive
  shells with >= 16 functions (input order). A tile (group, I, J <= I) is kept when max |B^Q_mn| over it > t.
  Tile width 16 was the fastest of 8 / 16 / 24 / 32 at C32/SVP (1e-8: 1325 / 957 / - / 994 ms per build; 1e-9:
  1149 / 979 / 974 / 1009 ms, first kernel version, under heavier load from other jobs than the tables below). Tiles are coarser than shell pairs: more is stored (C32 38 % at
  1e-8 against 20 % for shell pairs), and the error per threshold is smaller.
- Setup: column chunks of whole row tiles (about 1 GB), raw rows by `fillRows` (same integrals and screen as the stored
  setup), normalisation, B = L^-1 T per chunk (the solve acts on the aux index only), then only the kept tiles are
  copied. The dense tensor never exists; the setup flops are those of the dense setup.
- Storage per (group, row tile I): the kept tiles J concatenated, per row q a row-major wI x sum(wJ) block; the diagonal
  tile is a full square (both halves).
- K build: per row q, per row tile I, per run of consecutive kept tiles two GEMMs, X[I] += B(I, run) V[run] and
  X[run] += B(I, run)^T V[I] (without the diagonal square); then g_q = sum_k s_k v_k . X^q_k and the SYRK per batch of
  rows exactly as `buildStoredBlocked`; J = sum_Q g_Q B^Q per row tile. A version that gathered V for non-contiguous
  tiles was 20 % slower (copy traffic) and was replaced by the runs.
- Determinism: fixed item order, static schedule, per-thread K summed in thread order (bitwise for a fixed thread count);
  J per row tile in fixed group/row order (independent of the thread count).
- Refusals: needs `-qm.ri jk`, the Cholesky metric, stored storage (`auto` or `stored`), no `-qm.ri_mixed_precision`, no
  `-qm.ri_fit_radius` (setup error naming the option); an RI gradient is an error (`riGradientForDensity`, as the local
  fit); `-gpu`: counted fallback `qm_ri` once, CPU builds; `-qm.gpu_ri_fit` is not used by the sparse setup. RI-MP2/LMP2
  see `storedFP64() == false` and build their own dense setup (`correlationRI`). Above 1e-7 a warning is printed.
- Log (verbosity 2): setup line `storage stored sparse (threshold ..: kept of total tiles, % of the dense packed tensor,
  MB)`, build line `CPU, sparse tensor (threshold .., X % of the dense tensor stored)`.

## Threshold curve: error, speed, memory (HF, 24 threads, SCF converged, E relative to the dense RI-JK)

"blocked" = dense tensor with `-qm.ri_kernel blocked`, "classic" = the dense default kernel. ms/build from the RI build
line (2 runs where two numbers are given), wall = whole `curcuma -sp` call, RSS = peak resident memory of the process.
Energies of repeated runs identical to all 10 printed digits.

**C16H34/def2-TZVP** (n 700, naux 1812):

| variant | E - dense (Eh) | stored % | tensor MB | ms/build | setup s | wall s | max RSS GB |
|---|---|---|---|---|---|---|---|
| dense, blocked | 0 | 100 | 3557 | 324 / 348 | 2.1 | 6.7 / 7.1 | 4.4 |
| dense, classic | 0 | 100 | 3557 | 528 / 529 | 2.1 | 9.0 / 9.1 | 4.6 |
| sparse 1e-5 | **-10.4** (36 builds) | 53.3 | 1897 | 251 / 257 | 2.2 | 14.4 / 14.7 | 3.0 |
| sparse 1e-6 | -6.2e-6 | 60.3 | 2145 | 281 / 285 | 2.3 | 6.6 / 6.6 | 3.3 |
| sparse 1e-7 | -2.0e-8 | 65.5 | 2330 | 295 / 293 | 2.3 | 6.7 / 6.7 | 3.4 |
| sparse 1e-8 | -4.9e-9 | 70.7 | 2514 | 307 / 315 | 2.3 | 6.9 / 7.0 | 3.6 |
| sparse 1e-9 | +6.0e-10 | 74.3 | 2642 | 320 / 317 | 2.3 | 7.0 / 7.0 | 3.7 |
| sparse 1e-10 | +1.0e-10 | 77.5 | 2756 | 331 / 318 | 2.3 | 7.2 / 7.0 | 3.8 |

**C32H66/def2-SVP** (n 778, naux 3588):

| variant | E - dense (Eh) | stored % | tensor MB | ms/build | setup s | wall s | max RSS GB |
|---|---|---|---|---|---|---|---|
| dense, blocked | 0 | 100 | 8698 | 1379 / 1381 | 6.7 | 23.4 / 23.4 | 9.6 |
| dense, classic | 0 | 100 | 8698 | 1986 / 1997 | 6.7 | 30.1 / 30.2 | 9.5 |
| sparse 1e-5 | -1.2e-3 | 27.0 | 2350 | 847 / 850 | 7.3 | 18.2 / 18.2 | 3.6 |
| sparse 1e-6 | +1.3e-5 | 31.0 | 2700 | 877 / 874 | 7.3 | 18.5 / 18.5 | 4.0 |
| sparse 1e-7 | +5.4e-7 | 35.0 | 3048 | 897 / 900 | 7.3 | 18.8 / 18.8 | 4.3 |
| sparse 1e-8 | +6.9e-9 | 38.2 | 3319 | 932 / 932 | 7.3 | 19.2 / 19.2 | 4.6 |
| sparse 1e-9 | +3.2e-9 | 40.5 | 3519 | 936 / 939 | 7.3 | 19.3 / 19.3 | 4.8 |
| sparse 1e-10 | -1.0e-10 | 43.8 | 3807 | 974 / 968 | 7.3 | 19.7 / 19.7 | 5.0 |

**(H2O)40/def2-SVP** (n 960, naux 4520; n = 1 per cell):

| variant | E - dense (Eh) | stored % | tensor MB | ms/build | setup s | wall s | max RSS GB |
|---|---|---|---|---|---|---|---|
| dense, blocked | 0 | 100 | 16680 | 4037 | 16.3 | 67.6 | 17.6 |
| dense, classic | 0 | 100 | 16680 | 6145 | 16.1 | 92.7 | 17.5 |
| sparse 1e-6 | -1.5e-5 | 61.5 | 10253 | 3435 | 17.3 | 61.7 | 11.5 |
| sparse 1e-7 | +1.4e-7 | 71.7 | 11951 | 3633 | 17.3 | 64.1 | 13.2 |
| sparse 1e-8 | +2.3e-8 | 81.0 | 13519 | 3806 | 17.5 | 66.3 | 14.7 |
| sparse 1e-9 | -7.0e-10 | 87.7 | 14628 | 3932 | 17.5 | 67.9 | 15.9 |
| sparse 1e-10 | 0 (10 digits) | 92.2 | 15372 | 3983 | 17.5 | 68.5 | 16.5 |

**C64H130/def2-SVP** (n 1546, naux 7140; n = 1 per cell, machine load ~20 from other jobs during all five runs; the
classic kernel was not rerun, 470 s wall in the benchmark doc):

| variant | E - dense (Eh) | stored % | tensor MB | ms/build | setup s | wall s | max RSS GB |
|---|---|---|---|---|---|---|---|
| dense, blocked | 0 | 100 | 68306 | 23607 | 88.9 | 359.3 | 69.2 |
| sparse 1e-7 | +2.7e-6 | 17.3 | 11815 | 12161 | 89.9 | 234.0 | 14.7 |
| sparse 1e-8 | +2.1e-8 | 19.3 | 13214 | 12323 | 89.9 | 235.7 | 16.1 |
| sparse 1e-9 | +1.3e-8 | 20.4 | 13912 | 12424 | 90.1 | 237.2 | 16.7 |
| sparse 1e-10 | +1.3e-9 | 22.2 | 15184 | 12552 | 90.2 | 238.6 | 18.0 |

Setup split at C64: dense 3-index 16.1 s + factor/B 68.2 s; sparse 3-index 4.0 s + chunked solve and selection 85.5 s
(the integral pass is cheaper per chunk, the per-chunk solve slower than one solve over the whole tensor).

## Reading

- Error: <= 1e-7 Eh against the dense RI-JK at t <= 1e-8 in every measured case (largest 2.3e-8, (H2O)40, and 2.1e-8,
  C64H130, both at 1e-8); t = 1e-7 gives 5.4e-7 (C32), 2.7e-6 (C64) and 1.4e-7 ((H2O)40). At fixed t the error grows
  with the chain (1e-8: C32 6.9e-9, C64 2.1e-8), so it is an extensive error, about 1e-10 Eh per atom at 1e-8 here. The
  plain RI error against exact exchange is 3.5e-4 Eh at C32/SVP, so 1e-8 adds about 1/10000 of it. The error is not
  monotone in t (sign changes), its size is.
- Large thresholds are dangerous: t = 1e-5 sent the C16H34/TZVP SCF to an energy 10.4 Eh BELOW the dense one (36
  iterations, converged): the truncated tensor is not a positive approximation of the Coulomb operator any more, and
  the SCF exploits it. A warning is printed above 1e-7.
- Memory: the stored fraction falls with the chain length (C16/TZVP 71 %, C32/SVP 38 %, C64/SVP 19 % at 1e-8) and stays
  high for the compact cluster ((H2O)40 81 %). Peak RSS C32 9.6 -> 4.6 GB.
- Speed: only the X = B V part of the build shrinks; the rank update K += X X^T (about a third of the dense flops) is
  unchanged, so a build cannot become more than ~3x faster with this representation. Per build against the dense
  blocked kernel at 1e-8: C16/TZVP 1.1x, C32/SVP 1.48x, (H2O)40 1.06x, C64/SVP 1.92x (wall 359 -> 236 s, RSS 69 ->
  16 GB). Against the default classic kernel C32 2.1x. The setup is 0.6 s slower at C32 (chunked solve and tile selection).
- Scaling: the setup (dense integrals pass and the N^2-per-column solve) and the rank update stay N^4-like; the tensor
  memory and the X part scale better. Exact integral-direct exchange stays faster for def2-SVP above ~800 basis
  functions (C64: exact 96 s in the benchmark doc against 236 s sparse at 1e-8).
- Default: a later default 1e-8 would cost <= 2.3e-8 Eh on the measured systems; not tested on other systems, so left
  to the operator.

## Tests (`ctest -L qm_ri_sparse`, 12 tests, `test_cases/qm_ri_sparse/`)

Default == explicit 0 (every SCF line, no sparse path) for benzene, PEO8 chain (`peo8-chain.h-capped`) and the water
octamer (`water8-cluster`); 1e-10 vs dense |dE| <= 1e-7 for the three (PEO8 and the octamer must drop tiles); all tiles
kept (1e-300) vs dense <= 1e-10 (benzene); 4 vs 4 threads SCF lines identical (PEO8); 1/3/8 vs 4 threads <= 1e-10;
threshold curve 1e-6..1e-10 on PEO8 (stored fraction monotone, |dE| at 1e-9/1e-10 <= 1e-7); gradient refused; eigen
metric, batched storage and a negative value refused. All 12 pass; measured: PEO8 curve 1e-6 / 1e-7 / 1e-8 / 1e-9 /
1e-10 stored 87.9 / 92.5 / 95.5 / 98.0 / 99.9 %, E - dense +4.7e-7 / +4.4e-8 / -8.8e-9 / -6.0e-10 / 0 Eh (PEO8 is short;
the tests check the mechanics, the tables above the scaling).

Off = the old code, bitwise: md5 of every printed SCF line and E_elec of base commit b762be5d (same build options)
against this branch without the flag and with `-qm.ri_sparse_threshold 0`, `-qm.ri jk` (classic and blocked kernel),
benzene, C16H34 and (H2O)20, def2-SVP, 4 threads: identical in all 15 RI runs. (The exact integral-direct C16H34 run
differed in the printed dE of one iteration, as two runs of the base binary do; that path is untouched.)

Hand checks (no ctest): `-gpu cuda` with the option: one counted fallback `qm_ri` ("the sparse RI tensor has no device
path"), energy = the CPU sparse energy (benzene); UHF C16H34+ (`-charge 1 -spin 1`, SVP, 8 threads) at 1e-8: E - dense
+1.1e-8 Eh, 22 iterations as dense, 70 % stored.

## Not tested / not done

- Open shell beyond the one UHF hand check above (no ctest; UKS not run); Kohn-Sham functionals (same J/K build, not
  run); basis sets other than def2-SVP/TZVP, def2-QZVP; ECP elements and metals; molecules other than alkanes, PEO8,
  benzene and water clusters (compact 3D molecules are expected to stay near 100 % stored); other CPUs/BLAS; thread
  counts other than 1/3/4/8/24; atom orderings other than the input order of these files (tiles follow the shell order).
- Timings are n = 1-2 on a machine shared with other jobs (load 13-20 during the tables); differences below ~10 % are
  not significant. The base RI-JK error and exact-exchange timings are those of the benchmark doc (not rerun).
- GPU: no device path (counted fallback); the device solve `-qm.gpu_ri_fit` is not used by the sparse setup.
- Analytic gradient with the option (refused), -opt/-md with it (refused through the gradient).
- The (iv) local-orbital rank update that would reduce the remaining N^4 part; a sparse setup (the solve is still
  dense per column).
