# Why RI-JK is slower than integral-direct exact exchange for def2-SVP on this CPU (Nov 8, 2026)

> 🤖 AI-run measurement and analysis, ⚙️ n = 1-2 per cell unless stated, one machine. Not ✅ TESTED. The question
> ([QM_RI_EXPERIMENTS_2026-11.md](QM_RI_EXPERIMENTS_2026-11.md)): with def2-SVP from ~500 basis functions on, `-qm.ri jk`
> is slower than the integral-direct exact J/K (C64H130/SVP: 96 s exact, 236 s sparse RI, 358 s dense RI), while the
> literature has RI-J/K several times faster than conventional direct SCF. Which of the three explanations holds:
> an unfair comparison, an unusually good exact code, or an avoidable inefficiency in the RI code? Answer in
> section 7; everything above it is the evidence.

Setup: branch `feature/qm-ri-why` on 8e6b3b26, CPU-only Release build with MKL sequential (`BLA_VENDOR=Intel10_64lp_seq`,
`ldd`: only `libmkl_intel_lp64/sequential/core`, no reference BLAS, unlike `release/` which links both). Machine:
Intel Core Ultra 9 285K, 8 P-cores (CPUs 0-7) + 16 E-cores (8-23), AVX2 only, **package power limit PL1 = 125 W**
(`/sys/class/powercap/intel-rapl:0/constraint_0_power_limit_uw`; the stock value of this CPU is 250 W), one NUMA node,
transparent huge pages `always`, 263 GB RAM. Shared machine; the load before each run is in the tables (my own runs
contribute up to 24). HF, default thresholds (`scf_convergence auto`, `eri_screening` 1e-12, `scf_early_screening` 1e-10,
SAD guess, DIIS), `-verbosity 2`, wall = the whole `curcuma -sp` call. Structures: the all-trans n-alkanes and the
(H2O)40 lattice cluster of [QM_EXCHANGE_BENCHMARK_2026-11.md](QM_EXCHANGE_BENCHMARK_2026-11.md) (same files).

Instrumentation (env-gated probe in the measurement tree, NOT committed; the committed code is unchanged): per
`DirectJK::build` the number of canonical shell quartets, the Schwarz-only count (Q_AB Q_CD >= thr, no density), the
quartets and primitive quartets computed, and the thread time per (L_bra, L_ket) class; per `RIJK::buildStoredBlocked`
the per-thread time of X = B V (and of the row-block staging copy inside it), of the SYRK, the K reduction and the J
pass; switches that set every shell-block density maximum to max|P| (Schwarz-only screen), force full builds
(no incremental dP builds) and run the batch loop with a dynamic schedule. With the env variables unset the probe
binary gives the RI path bitwise (md5 of all SCF lines, C16H34/SVP classic and blocked kernel) and the exact path
within its own run-to-run noise (two runs of the clean binary differ in the last printed digit of dE as well; the
integral-direct reduction is thread-order dependent).

## 1. Whole-SCF decomposition, C32H66/def2-SVP (n 778, naux 3588, nocc 129), 24 threads

Same 11 SCF iterations and 11 J/K builds (the 11th is the final full build of the converged density) for every
variant; eigensolve 0.73-0.77 s in all of them; DIIS and the rest of the loop < 0.4 s.

| variant | wall s | SCF loop s | J/K builds s | per build ms | setup s | E_total (Eh) |
|---|---|---|---|---|---|---|
| exact, default (early 1e-10 phase, incremental dP, density-weighted screen, primitive density screen) | 19.7 | 19.2 | 18.2 | 272 / 2065 / 1931 / 1796 / 1712 / 1481 / 1300 / 1117 / 2552 / 1340 / 2552 | 0 | -1249.37446186 |
| exact, `-qm.eri_prim_density false` | 24.2 | 23.7 | 22.6 | 291 .. 3097 | 0 | same |
| exact, `-qm.scf_early_screening 0` (1e-12 throughout) | 27.6 | 27.2 | 26.1 | 331 .. 3132 | 0 | same |
| exact, full builds only (probe) | 28.1 | 27.6 | 26.6 | 288, 2462, 2447, 2496, ... | 0 | same |
| exact, Schwarz-only screen (probe) | 31.1 | 30.6 | 29.6 | 3016, 2880, 2786, ... | 0 | -1249.37446187 |
| exact, Schwarz-only and full builds (probe) | 36.8 | 36.3 | 35.3 | 3008-3133 (1e-10), 3598-3600 (1e-12) | 0 | -1249.37446187 |
| RI-JK classic kernel (default) | 30.6 | 23.7 | 22.7 | 2064 | 6.39 | -1249.37411618 |
| RI-JK `-qm.ri_kernel blocked` | 23.6 | 16.4 | 15.3 | 2691 (first, r = 292), then 1245-1255 | 6.71 | -1249.37411618 |

RI setup split (classic / blocked run): Schwarz 0.05 s, 3-index integrals 1.78 / 1.85 s (28.9e6 of 91.2e6 shell
blocks pass the setup Schwarz screen), metric 0.02 s, Cholesky 0.27 s, solve B = L^-1 T 3.75 / 3.99 s. Tensor 8.70 GB
(packed), peak RSS 9.5 GB; system time 3.2 s of 437 s CPU, 166k minor faults, 0 major: pages are not a factor (THP).

**Exact path, quartet statistics** (shell pairs 76,245; canonical quartets 2.907e9):

| screen | quartets per full build | % of canonical |
|---|---|---|
| Schwarz only, thr 1e-10 | 183.7e6 | 6.32 |
| Schwarz only, thr 1e-12 | 224.0e6 | 7.71 |
| Schwarz x density, full build, 1e-10 (iteration 2, max\|P\| 0.47) | 149.4e6 | 5.14 |
| Schwarz x density, full build, 1e-12 (final, max\|P\| 2.09) | 185.2e6 | 6.37 (83 % of Schwarz-only) |
| incremental dP builds, 1e-10 (iterations 3-8, max\|dP\| 0.19 .. 1.3e-4) | 140 .. 78e6 | 4.8 .. 2.7 |
| incremental dP build, 1e-12 (iteration 10, max\|dP\| 4.8e-6) | 96.3e6 | 3.3 |
| SAD guess density (block diagonal), 1e-10 | 13.4e6 | 0.46 |

Sum over the 11 builds: 1297e6 shell quartets, 6800e6 primitive quartets (default) against 2212e6 / 11296e6 with
Schwarz-only full builds. Per-build cost is linear in the quartet count: 331-346 ns thread time per shell quartet
(62-69 ns per primitive quartet) in every density-weighted build, 376-395 ns with the Schwarz-only screen (more
primitive quartets per shell quartet). 72-74 % of the thread time of a build is inside the integral kernel
(`activeQuartetMD`), 26-28 % is the J/K digest, the ket scan, the shell-block maxima and the reduction.

Thread time per shell quartet by class (sum of the two bra angular momenta, sum of the two ket angular momenta; final
full build, 1e-12): L00 101 ns, L10 168, L11 222, L20 192, L21 308, L22 527, L30 286, L31 481, L32 937, L33 1705,
L40 410, L41 786, L42 1556, L43 2962, L44 5609. Class counts: L10 53.0e6, L11 27.5e6, L21 27.5e6, L20 26.4e6, L00 25.6e6,
L22 6.9e6, L31 6.4e6, L30 6.2e6, L32 3.2e6, the rest < 1e6. For def2-SVP (s, p, d; C 12 primitives in 6 shells,
H 5 in 3) the (ss|ss) to (pp|pp) classes carry 85 % of the quartets and cost 100-310 ns each.

What the exact code's tricks are worth at C32/SVP (wall, 24 threads): primitive density screen 4.5 s (19 %),
early 1e-10 phase 8.0 s (29 %), incremental builds 8.4 s (30 %), density-weighted shell screen 11.4 s (37 %);
all of them together 17.1 s (46 %): the exact code without density weighting and without incremental builds, i.e. a
plain Schwarz-screened direct SCF with the same kernel, takes 36.8 s, still only 1.56x the blocked RI-JK (23.6 s) and
1.2x the default classic RI-JK (30.6 s).

## 2. Flop and byte accounting of the RI-JK build (C32/SVP, blocked kernel, steady-state build r = 129)

Per build: X = B V 2 n^2 r naux = 5.60e11 flop over the 8.70 GB tensor read once (64 flop/byte, compute bound);
K += X X^T (SYRK) n^2 r naux = 2.80e11 flop on L2/L3-resident operands; J = B^T g 2 np naux = 2.2e9 flop over the
tensor read once more (0.25 flop/byte, memory bound). Measured (probe, average of builds 2-11):

| phase | thread ms avg / max | wall ms | rate |
|---|---|---|---|
| X = B V (incl. staging copy 55 ms) | 605 / 717 | - | 926 GF/s (avg thread), 783 GF/s (slowest thread) |
| SYRK | 315 / 358 | - | 890 / 784 GF/s |
| parallel region (X + SYRK, ends at the slowest thread) | - | 1071 | 0.785 TF/s |
| K reduction over threads | - | 6 | |
| J pass | - | 176 | 49 GB/s (8.70 GB) |
| total | - | 1255 | 0.67 TF/s overall |

Machine reference (`roof.cpp`, MKL sequential under OpenMP, same shapes): one P-core dgemm 1024^3 77 GF/s, one E-core
51 GF/s; 24 threads each running the blocked X-step shapes on L2-resident operands 1124 GF/s; the same shape as one
dsymm on a full n x n buffer (classic kernel) 806 GF/s; 24 independent dsyrk n 778, k 258: 717 GF/s; 24 independent
dgemm 1024^3: 725 GF/s (that test streams 24 x 24 MB through the caches and is not a clean peak); read-only stream
57 GB/s, triad 53 GB/s, the J pass alone 178 ms = 49 GB/s. **Dense compute peak** (`roof2.cpp`: every thread repeats an
L2-resident 256^3 dgemm, no DRAM traffic): 24 threads 1070-1106 GF/s (fastest thread 68-74 GF/s = a P-core, slowest
44-46 = an E-core); 8 P-cores pinned 596 GF/s (71.5 each); 16 E-cores pinned 736 GF/s (46 each); one P-core alone 75.8,
one E-core alone 50.8. The sum of the pinned halves is 1332 GF/s, the 24-thread value is 80 % of it: the package power
limit, not the cores, sets the dense peak of this machine (section 5).

Roofline position of the RI build: X at 783 GF/s (slowest thread) / 926 (average thread) = 72 / 85 % of the 1090 GF/s
dense peak and 70 / 83 % of the same GEMM shapes in isolation; SYRK 784 GF/s = 72 %; the J pass at 86 % of the read
bandwidth; the whole build (0.67 TF/s) at 61 % of the dense peak. The build is compute bound (1071 of 1255 ms are in
the GEMM/SYRK region at 64 flop/byte), not bandwidth bound: the bandwidth hypothesis of the benchmark doc is
refuted for the blocked kernel (and was only ever true of the classic kernel's per-row J update). The remaining
per-build overheads: P/E imbalance (slowest/average thread 717/605 = 1.19 in X; the static schedule gives every thread
the same number of batches; a dynamic schedule gives 1242 -> 1153 ms per build, -7 %, at the price of a thread-order
dependent K sum: E_elec identical to 10 decimals, the SCF trace no longer bitwise), the memory-bound J pass (14 %), the
staging copy (4 %).

The exact path has no flop count (Boys function plus Hermite recursions per primitive quartet, class dependent). Its
rate: 72.6e6 shell quartets/s and 387e6 primitive quartets/s on 24 threads (final full build), 331 ns / 62 ns thread
time each, 26 % of it outside the integral kernel.

## 3. Setup: the 3-index integrals and the metric solve

| | C32/SVP | C64/SVP (sparse-doc numbers, dense setup) |
|---|---|---|
| 3-index integrals | 1.8 s for 28.9e6 of 91.2e6 shell blocks (1196 aux shells x 76,245 pairs): 1.5 us thread time per block | 16.1 s |
| Cholesky of the 3588^2 metric | 0.27 s | |
| B = L^-1 T (naux^2 np = 3.90e12 flop, dtrsm per 256-column chunk) | 3.75 s = 1.04 TF/s | 68.2 s |
| setup total | 6.4-6.7 s = 28 % of the RI wall time, 3.0 steady-state builds | 85-90 s = 25 % (dense) / 38 % (sparse) |

The solve runs at the dgemm rate; its cost is the flop count, naux^2 np, the same N^4 as the K build with a constant
worth 3 builds. The alternative (no stored B: Y = T V, X = L^-1 Y per build, `-qm.ri_storage batched`) moves
naux^2 n r = 1.29e12 flop into every build, so with 11 builds the stored tensor is right. The 3-center kernel
(`pairBlock`, generic McMurchie-Davidson with the generic Boys function and `coulombR0`) needs 1.5 us thread time per
shell block against 0.33 us per 4-centre shell quartet of the templated `mdQuartetT` (aux shells up to g and larger
output blocks, so not the same work, but a templated 3-centre kernel would plausibly gain 2-3x); at C32 that is
1.8 of 6.7 s, at C64 16 of 85 s, so it is the smaller setup item.

First build of every RI-JK SCF: the SAD guess density is not idempotent, `factorDensity` keeps 292 eigenvectors
(positive and negative) instead of nocc = 129 columns, and the first build costs 2.69 s instead of 1.25 s at C32
(+1.4 s, 6 % of the wall time); the first-build column count and cost at C64 are in section 4.

## 4. Size series: cost_exact(N) and cost_RI(N)

24 threads, blocked RI kernel, HF, n = 1 per cell (the machine load before each run was 12-24, i.e. the tail of the
previous run plus other users; C32/TZVP exact is 11 % slower than in the benchmark doc, C64/SVP 14 %, so single cells
carry about that uncertainty). "quartets" = shell quartets computed, summed over all builds; "Schwarz" = quartets with
Q_AB Q_CD >= 1e-10 per full build, as a fraction of the canonical count; RI build = steady-state build (first build
excluded, see below).

**def2-SVP alkanes**

| system | n / naux / nocc | SCF it | exact: Fock s, wall s | quartets (sum), ns per quartet (thread) | Schwarz % | RI: setup s, first build s (r), build ms, wall s | RI build GF/s | RI / exact wall |
|---|---|---|---|---|---|---|---|---|
| C8H18 | 202 / 924 / 33 | 10 | 0.8, 0.9 | 57e6, 337 | 55.9 | 0.11, 0.014 (76), 9, 0.3 | 415 | 0.33 |
| C16H34 | 394 / 1812 / 65 | 10 | 4.1, 5.1 | 301e6, 327 | 20.9 | 0.74, 0.17 (148), 94, 2.0 | 584 | 0.39 |
| C32H66 | 778 / 3588 / 129 | 11 | 18.2, 19.7 | 1297e6, 337 | 6.3 | 6.7, 2.7 (292), 1255, 23.6 | 670 | 1.20 |
| C64H130 | 1546 / 7140 / 257 | 11 | 99.7, 109.6 | 5353e6, 447 | 1.7 | 96.8, 53.9 (580), 20482, 368.1 | 642 | 3.36 |

**def2-TZVP alkanes**

| system | n / naux / nocc | SCF it | exact: Fock s, wall s | quartets (sum), ns per quartet (thread) | Schwarz % | RI: setup s, first build s (r), build ms, wall s | RI build GF/s | RI / exact wall |
|---|---|---|---|---|---|---|---|---|
| C8H18 | 356 / 924 / 33 | 11 | 8.0, 8.3 | 344e6, 559 | 52.8 | 0.29, 0.05 (76), 29, 0.9 | 400 | 0.11 |
| C16H34 | 700 / 1812 / 65 | 11 | 43.1, 44.3 | 1717e6, 602 | 19.9 | 2.1, 0.57 (148), 310, 6.9 | 559 | 0.16 |
| C32H66 | 1388 / 3588 / 129 | 11 (12 builds) | 202.7, 240.8 | 8032e6, 606 | 6.0 | 23.4, 9.2 (292), 3929, 80.5 | 681 | 0.33 |

Scaling exponents per doubling of the chain (N = atoms):

| step | exact Fock | quartets computed | Schwarz-only quartets | RI build | RI setup | RI wall |
|---|---|---|---|---|---|---|
| SVP C8 -> C16 | N^2.36 | N^2.40 | N^2.40 | N^3.38 | N^2.75 | N^2.74 |
| SVP C16 -> C32 | N^2.15 | N^2.11 | N^2.18 | N^3.74 | N^3.18 | N^3.56 |
| SVP C32 -> C64 | N^2.45 | N^2.05 | N^2.08 | N^4.03 | N^3.85 | N^3.96 |
| TZVP C8 -> C16 | N^2.43 | N^2.32 | N^2.44 | N^3.42 | N^2.84 | N^2.94 |
| TZVP C16 -> C32 | N^2.23 | N^2.23 | N^2.19 | N^3.66 | N^3.49 | N^3.54 |

Reading:

- The exact path is quadratic in the chain length (significant quartets N^2.05-2.2 from C16 on, the 1D-chain limit of
  Schwarz screening) at a constant 330-340 ns per shell quartet for SVP; at C64 the cost per quartet rises to 447 ns
  (kernel 245 -> 331 ns, digest and scan 92 -> 116 ns: the per-thread J/K accumulators are 2 x 19 MB, times 24 threads, far
  beyond the 36 MB L3, and the pair tables of 300k shell pairs no longer cache), which is the N^2.45 of the last step.
- The RI path is N^4 (build 3 n^2 nocc naux at a constant 640-680 GF/s from C32 on; setup naux^2 np) and nothing in it
  is screened. From C32 to C64 the RI wall grows 15.6x, the exact wall 5.6x.
- Break-even on this machine, 24 threads, chain, SVP: between C16 (RI 2.6x faster) and C32 (1.2x slower), i.e. around
  600-700 basis functions; TZVP: RI is 3x faster at C32 and the ratio doubles per doubling of the chain (0.11, 0.16,
  0.33), so by extrapolation the exact path would pass RI-JK around C128/TZVP (n ~5500, 110 GB tensor; not measured).
- Why TZVP flips the order: from SVP to TZVP at C32 the exact Fock time grows 11.1x (shell pairs x2.5 (390 -> 616
  shells per molecule: C 6 -> 11 shells, H 3 -> 4), quartets x6.2 at the same Schwarz fraction, and 1.8x more time
  per quartet (606 vs 337 ns: C has 20 instead of 12 primitives, f shells, 31 instead of 14 functions per atom)),
  while the RI build grows only 3.1x (n^2: 1.78^2 = 3.2; nocc and naux are the same, so the universal JKFIT set has
  naux/n = 2.6 instead of 4.6). The RI cost depends on n^2 nocc naux, the exact cost on (shells^2 x contraction x L)
  per significant quartet; def2-SVP (C 5s1s1s3p1p1d, H 3s1s1p) is about the cheapest basis there is for a direct code
  and the aux set is 4.6x larger than it, the worst ratio for RI.
- The first RI build of every SCF uses the eigen-factor of the SAD guess density: r = 76 / 148 / 292 / 580 columns
  instead of nocc = 33 / 65 / 129 / 257, so it costs 1.5 / 1.8 / 2.2 / 2.6 steady-state builds (C64: 53.9 s = 15 % of
  the RI wall, more than the K-build saving of the whole sparse-tensor work at C32).
- The setup solve is worth 5-12 steady-state builds at C8-C32 (small systems: fixed costs) and 4.7 at C64.

**Compact 3D system, (H2O)40/def2-SVP** (n 960, naux 4520, nocc 200; 24 threads): exact 51.6 s wall (14 iterations,
48.4 s in 14 builds, 3362e6 quartets, 345 ns each; Schwarz-only 8.0 % of 6.66e9 canonical quartets at 1e-10, 11.6 % at
1e-12; a full density-weighted build takes 66 % of the Schwarz-only quartets, against 83 % for the chain); RI-JK blocked
68.2 s (12 iterations; setup 16.5 s = 3-index 4.3 + Cholesky 0.6 + solve 10.4; first build 7.9 s with r = 400; then
3705 ms per build at 747 GF/s in X). Per build: exact 3.46 s average against RI 4.07 s, so even the compact cluster at
n = 960 is on the exact side of the crossover (the exact SCF took two iterations more here; the benchmark doc had
43.3 s for the same run). The chain is the extreme case of screening, but not the reason for the ordering.

## 5. Thread scaling on the hybrid CPU

C32/SVP, pinned (`taskset`), same binary and settings:

| threads | exact: Fock s / wall s | RI blocked: Fock s / setup s / wall s | RI build ms (X GF/s slowest thread, SYRK GF/s) |
|---|---|---|---|
| 8 P-cores (0-7) | 41.0 / 42.6 | 21.7 / 11.3 / 34.6 | 1788 (520, 543) |
| 16 E-cores (8-23) | 29.9 / 31.9 | 19.2 / 8.9 / 30.1 | 1576 (603, 605) |
| 24 (8 P + 16 E) | 18.2 / 19.7 | 15.3 / 6.7 / 23.6 | 1255 (783, 784) |

On the 8 P-cores alone RI-JK is 1.23x faster than exact at C32/SVP; with all 24 threads it is 1.20x slower. The
exact path adds P and E throughput almost perfectly (1/41.0 + 1/29.9 predicts 17.3 s, measured 18.2 s, 95 %), the
RI build does not (predicted 10.2 s, measured 15.3 s, 67 %): the dense AVX2 FMA code of MKL on all 24 cores runs into
the 125 W package limit and the cores clock down, the integral kernel (scalar FMA chains, table lookups, scattered
digest) draws less and keeps its frequency. Measured (`/proc/cpuinfo` sampled every second during the whole run,
first 3 samples dropped): exact run P-cores 5090 MHz, E-cores 4520 MHz (steady, 4.9-5.3 / 4.4-4.6 GHz); RI blocked run
P 4364 MHz, E 3760 MHz, oscillating between 3.9-4.3 / 3.7-3.9 GHz inside the GEMM/SYRK region and 5.3 / 4.6 GHz in
the J pass and setup phases. The dense kernel runs 14-17 % slower clocks than the integral kernel on the same cores,
and the L2-resident dgemm peak itself (section 2) is 80 % of the sum of the pinned halves for the same reason. With the
exact path's thread scaling (95 % additive), the RI Fock time at C32/SVP would be about 10.8 s instead of 15.3 s, which
alone closes the gap to the exact path there (19.7 vs 23.6 s wall). On a CPU without the hybrid/power constraint the
C32/SVP ordering is expected to flip (not measured; one machine).

## 6. Fairness of the comparison

Same SCF convergence test and thresholds (auto: dE, orbital gradient, ||dP||), same SAD guess, same DIIS, same
iteration counts (10 at C8/C16, 11 at C32/C64) and build counts, same eigensolver time, both walls include their
setup (RI: 3-index, Cholesky, solve; exact: shell-pair tables, Schwarz factors and Hermite tables built inside the
first build, 0.27 s at C32), both end with one full build of the converged density. Two asymmetries, both in favour
of the exact path and both inherent to the methods rather than to the benchmark: the exact path runs its first
8 builds at the loose 1e-10 screen and only then at 1e-12 (the RI path has no screening and no cheaper early phase),
and the exact path builds on dP after the first iteration (the RI path must rebuild from the full density, since B is
stored and K is a dense contraction). Section 1 quantifies both (29 % and 30 % of the exact wall at C32). The RI
result differs from the exact one by +3.5e-4 Eh (the RI fitting error, as in the benchmark doc). Nothing in the setup
of the two runs is tilted against RI.

## 7. Ranked causes and conclusion

Of the three explanations: the comparison is fair (section 6); the exact code is good but not unusual (a standard
production screening stack: Schwarz-sorted quartet enumeration, density-weighted shell and primitive screens,
incremental dP builds, a loose early phase, templated McMurchie-Davidson at 330 ns per (s,p,d) shell quartet); the RI
code has measurable overheads, but none of them, nor all of them together, reaches the gap at C64. The gap is
dominated by the algorithm and the basis, amplified by this machine. Ranked by measured contribution:

| # | cause | measured contribution | avoidable? |
|---|---|---|---|
| 1 | Dense N^4 K build (3 n^2 nocc naux, nothing screened) against an exact path that is N^2 on chains (Schwarz-only quartets 6.3 % of canonical at C32, 1.7 % at C64; density weighting and incremental builds take another 46 % off) | C64/SVP: RI builds 259 s (10 x 20.5 + 54) against exact Fock 99.7 s; the ratio grows 2.9x per doubling of the chain (15.6x RI vs 5.6x exact) | no, it is the method; only a sparse/local RI-K (per-orbital supports, local metric) changes the exponent; the measured attempts ([overview](QM_RI_EXPERIMENTS_2026-11.md)) did not |
| 2 | RI setup, mostly the solve B = L^-1 T (naux^2 np, 1.04 TF/s = at the dgemm rate; the 3-index integrals are the smaller part) | C32 6.7 s = 28 % of RI wall (3 builds); C64 97 s = 26 % (4.7 builds), alone 88 % of the whole exact run | the flop count is intrinsic to stored-B RI-JK; the 3-index kernel (1.5 us per shell block, generic MD) could gain 2-3x = 1.8 s at C32, 22 s at C64 |
| 3 | def2-SVP is the cheapest basis for a direct code and the dearest for the universal JK aux set: naux/n = 4.6 (TZVP 2.6), 337 ns per shell quartet (TZVP 606), 2.5x fewer shell pairs than TZVP. From SVP to TZVP at C32 the exact Fock time grows 11.1x, the RI build 3.1x | SVP: RI/exact wall 1.20 (C32), 3.36 (C64); TZVP 0.16 (C16), 0.33 (C32) | no; it is what the literature speedups (TZVPP/QZVPP class bases) are about |
| 4 | Hybrid CPU with PL1 = 125 W: dense BLAS on 24 cores clocks down to 4.36/3.76 GHz (exact kernel 5.09/4.52), the RI build gets 67 % of the additive P+E throughput, the exact path 95 %; dense peak 24 threads 1.09 TF/s = 80 % of the pinned halves' sum | C32/SVP: on 8 P-cores RI is 1.23x FASTER than exact; on 24 threads 1.20x slower; the machine effect is about 4.5 s of RI Fock time at C32, the whole gap there | not in software; another CPU gives another crossover (not measured) |
| 5 | Classic J/K kernel is still the default: per-row staging copy into an n x n buffer, dsymm with MKL re-packing, per-row J update of a thread-private 2.4 MB array | 2064 vs 1245 ms per build at C32: 9 s of builds, 7 s of wall (30.6 -> 23.6); C64 470 -> 358 s | yes, opt-in `-qm.ri_kernel blocked` exists; default left to the operator ([QM_RI_KERNEL_2026-11.md](QM_RI_KERNEL_2026-11.md)) |
| 6 | First build factorises the non-idempotent SAD guess density: r = 292 (C32) / 580 (C64) columns instead of nocc 129 / 257 | +1.4 s at C32 (6 % of RI wall), +33 s at C64 (9 %), +4.2 s at (H2O)40 | yes (an idempotent start density from one diagonalisation, or the exact path for build 1); changes the SCF path, not bitwise |
| 7 | Static batch schedule on P/E cores: slowest/average thread 1.19 in X | 7 % per build (1242 -> 1153 ms with a dynamic schedule), 0.8 s wall at C32 | yes, at the price of the fixed-thread-count bitwise K sum |
| 8 | J = B^T g as a second stream over the tensor (memory bound, 49 GB/s) | 14 % of a build at C32 (176 ms), 7 % at C64 (1.39 s) | partly: a fused pass needs the full row g_q before the row is used, and the row (2.4 MB at C32, 9.5 MB at C64) does not stay in L2 at C64 |
| 9 | Staging copy of the packed row block | 4 % of a build | small |
| - | Not causes (measured): memory bandwidth of the K build (compute bound at 64 flop/byte, 72-85 % of dense peak); page faults, THP, NUMA (sys time 0.7 %, 0 major faults, one node); BLAS linkage (MKL only); benchmark settings (identical thresholds, guess, DIIS, iteration and build counts) | | |

What it would take for RI-JK to beat exact at C64/def2-SVP on this machine (exact 110 s): the RI wall must fall 3.4x.
An ideal dense build at the 1.09 TF/s peak with zero overhead is 12.1 s (10 builds 121 s) plus the 97 s setup = 218 s,
still 2.0x slower. The sparse tensor at 1e-8 keeps 19 % of B and shrinks the X part only: an ideal sparse build is
(0.19 x 2/3 + 1/3) x 12.1 = 5.5 s, 55 s plus a setup that the sparse tensor does not reduce (90 s) = 145 s, 1.3x
slower. So beating exact there needs, at the same time, a setup that is not naux^2 np (a local or sparse fit, which
`-qm.ri_fit_radius` already shows to carry a 1e-5 Eh class error) and a rank update K += X X^T that is sparse in the
orbital index (local occupied orbitals with per-(Q, orbital) supports), i.e. a linear-scaling RI-K or LinK-type
algorithm, not an improvement of the dense code. Honest answer: not realistic with dense RI-JK; the cheap items 5-7
together are worth about 1.4x at C32 (30.6 -> ~21.7 s, just below the exact 19.7 s) and 1.5x at C64 (470 -> ~310 s,
still 2.8x the exact path). On CPU, def2-SVP at >= 600 basis functions belongs to the exact path on this machine;
RI-JK belongs to def2-TZVP and larger bases (3x at C32/TZVP, extrapolated crossover near C128/TZVP on a chain).

## Not measured / not verified

- One machine, one CPU family; n = 1-2 per cell under varying load (12-24): differences below ~10 % are not
  significant. The RI/exact ordering at C32/SVP is within 20 % and depends on the thread count (section 5); another
  CPU without the hybrid/power constraint was not available.
- GPU paths (CPU-only build here): the open question "GPU exact only 1.8x over CPU with TZVP" was not addressed.
- Per-class flop counts of the integral kernel (no fraction-of-peak for the exact path, only rates); the per-quartet
  timing adds two `omp_get_wtime` calls per quartet (about 5 % of a 330 ns quartet; the untimed clean binary gives the
  same Fock times within noise: 18.2 vs 18.3 s at C32).
- def2-QZVP, other molecules (branched, aromatic, metals), open shell, Kohn-Sham (same builds, not run), C64/TZVP and
  C128 (extrapolated only), RI with the sparse tensor at C32/C64 in this tree (numbers taken from
  [QM_RI_SPARSE_2026-11.md](QM_RI_SPARSE_2026-11.md)).
- Whether an idempotent start density (item 6) changes the iteration count; whether a templated 3-centre kernel
  reaches the 4-centre rate (item 2); dynamic schedule on other thread counts.
- The probe patch (env-gated, three files) is not committed; it is kept with the raw logs, the roofline programs
  (`roof.cpp`, `roof2.cpp`) and the driver scripts in the session scratchpad (`why/`), not in the repository.
