# Native GFN1/GFN2 SCF — intra-molecule multi-threading

> ⚠️ 🤖 AI-generated / ⚙️ machine-tested. Energies and gradients are bit-identical
> between serial and threaded runs on the validation set; not yet human production
> tested. See the caveats at the end.

## What this is

The native `curcuma::xtb::XTB` SCF (GFN1/GFN2) can use multiple cores **within a
single calculation**. Before, the whole SCF ran serial (MKL pinned to one thread) so
that Curcuma's coarse, *molecule-level* parallelism — one independent SCF per
`CxxThreadPool` worker in MD/conformer/batch runs — was never oversubscribed.

Intra-molecule threading helps the case the molecule-level model cannot: a **single
large molecule** (`-sp`/`-opt` of e.g. the 231-atom `complex`). It uses the project
`CxxThreadPool` (the GFN-FF idiom), not OpenMP.

## How to use it

Pass `-threads N`. A single-molecule `-sp`/`-opt`/MD run then fans the SCF out over up
to `N` cores:

```bash
curcuma -sp complex.xyz -method gfn2 -threads 8
```

Default (no `-threads`) is serial — identical to before. There is nothing else to set.

## Auto-gate (why it is safe)

Intra-molecule threading is honoured **only** when it will not oversubscribe:

- **Molecule-level batches stay coarse.** The concurrent batch workers
  (`CurcumaOpt::SPThread`/`OptThread`, the numerical-Hessian `HessianThread`) raise
  `curcuma::intraParallelSuppressed()` (RAII, `src/core/intra_parallel_context.h`) for
  the duration of their task; the SCF inside them runs serial. So N molecules × N
  intra-threads never happens. Single `-sp`/`-opt` and MD run on the main thread where
  the flag is false → full thread budget. Conformer search optimises sequentially on
  the main thread, so each conformer's SCF is free to thread.
- **Small work stays serial.** A size guard (`effectiveIntraThreads`,
  `kMinWorkPerThread`) keeps tiny systems serial — the pool dispatch would cost more
  than the work. Only molecules with enough shells/atoms/AOs parallelise.

The gate lives in tracked curcuma code, not the vendored `CxxThreadPool` header.

## What is parallelised

| Region | Where | Mechanism |
|---|---|---|
| Overlap + H0 integrals | `xtb_h0.cpp` `getHamiltonianH0` | `CxxThreadPool`, stripe over shells (disjoint rows) |
| GFN2 multipole integrals | `xtb_multipole.cpp` `setupMultipole` | stripe over AOs / source atoms |
| Gradient (dominant: overlap & multipole integral derivatives) | `xtb_gradient.cpp` | stripe over atoms, thread-local grad/dEdcn + reduce |
| Fock build | `xtb_scf.cpp` `buildFock` | stripe over AO rows (disjoint) |
| Eigensolve (dsygst/dsyevd/dtrsm) | `xtb_scf.cpp` `solveEigen` | MKL threads (`MklThreadScope`), not the pool; `-threads N`, at most the physical cores (see below) |
| Overlap Cholesky (orthonormalizer) | `xtb_scf.cpp` `buildOrthonormalizer` | MKL threads (`MklThreadScope`), with and without a cell (Nov 2026); not used where the eigensolve in parts runs |
| Energy-weighted density W (gradient) | `xtb_gradient.cpp`, `xtb_periodic.cpp` | fixed row blocks (count from nao only), one serial GEMM per block on the pool: same bits for every `-threads` (Nov 2026) |

`buildFock`–`solveEigen` are the *only* regions threaded inside the SCF loop (others
are too small to amortise a per-iteration dispatch). The pool is persistent (workers
reused across iterations and geometry steps).

## Eigensolve thread count (current rule, Nov 2026)

The per-iteration MKL eigensolve uses the `-threads N` budget, but **never more threads
than physical cores** (SMT siblings skipped), with and without a cell; an explicit
`-eigensolver_max_threads N` (or `CURCUMA_EIG_MAX_THREADS`, which wins) replaces this rule.
The verbosity-3 line `Eigensolve BLAS/LAPACK threads: ...` names the count and its origin.

History: from 2026-07 the eigensolve was capped at `min(threads, 8)`; that cap was removed
in Sep 2026 (operator decision, the optimum is machine-dependent, see the comment in
`xtb_native.cpp`). The physical-core cap came for periodic runs on Nov 22, 2026 and for
molecules on Nov 26, 2026 (peo201, 1410 atoms: `-threads 32` 12.7 s -> 10.0 s, see below).
On this 16-core Ryzen a cap of 8 at `-threads 16` is slower (peo201: 12.6 s vs 12.0 s, n = 3).

## Performance (complex, 231 atoms, nao=558, single-point E+grad)

> ⚠️ **The per-phase table below is from 2026-06 and its t1 column is now stale.**
> The 2026-07 shell-pair-blocked integral kernels cut the single-core setup from
> 209 to 91 ms and the gfn1 gradient from 132 to 73 ms
> ([docs/SQM_PERFORMANCE.md](SQM_PERFORMANCE.md#integral-setup-2026-07)), so the
> t1 numbers here — and therefore the speedup ratios, which had more serial work
> to amortise — no longer apply. **Re-measure before quoting.** The t8 numbers
> and the qualitative picture (eigensolve-bound) still hold.

Per-phase, gfn2, min-representative (`-verbosity 3`), **as measured 2026-06**:

| Phase | t1 (2026-06) | t8 | speedup |
|---|---|---|---|
| overlap + H0 | 88 ms | 17 ms | 5.2× |
| multipole setup | 116 ms | 30 ms | 3.8× |
| **setup total** | **206 ms** | **49 ms** | **4.2×** |
| build Fock | 92 ms | 28 ms | 3.3× |
| solve eigen | 614 ms | 215 ms | **2.85×** (after WP1) |
| gradient | 218 ms | 59 ms | 3.7× |
| **TOTAL** | **1550 ms** | **679 ms** | **2.3×** (after WP1) |

Current single-core reference for the same buckets: overlap+H0 28 ms, multipole
setup 56 ms, setup total 91 ms, gradient 175 ms (gfn2) / 73 ms (gfn1).

## Where the scaling limit actually is (2026-07)

Re-measured after the blocked integrals and with mixed precision on, gfn2
complex/231, `-verbosity 3`, speedup t1 -> t16:

| phase | t1 | t16 | speedup |
|---|---:|---:|---|
| gradient | 168 ms | 31 ms | **5.4x** |
| eigensolve back-transform (`dtrsm`) | 65 ms | 12 ms | 5.4x |
| density P | 48 ms | 12 ms | 4.0x |
| setup | 115 ms | 30 ms | 3.8x |
| build Fock | 78 ms | 21 ms | 3.6x |
| **eigensolve reduce (`dsygst`)** | 68 ms | **56 ms** | **1.22x** |
| **potential build** | 38 ms | **30 ms** | **1.25x** |
| **energy / mixing** | 29 ms | **26 ms** | **1.13x** |
| **populations** | 29 ms | **28 ms** | **1.05x** |
| TOTAL | 1012 ms | 396 ms | 2.6x |

Everything that was parallelised scales. The four blocks at the bottom are
~139 ms of the 396 ms at t16 — that is the whole remaining scaling limit. Four
attacks on it were implemented and measured; **all lost**, and the reasons
generalise, so they are recorded here rather than retried.

### 1. Raising the eigensolve thread cap — no

The cap is `min(intra, 8)`. Re-tested at `-threads 16` **with** mixed precision
(the FP32 `ssyevd` could in principle scale differently from `dsyevd`):

| cap | eigensolve | TOTAL |
|---|---:|---:|
| 4 | 210 ms | 420 ms |
| **8** | **181 ms** | **382 ms** |
| 12 | 224 ms | 426 ms |
| 16 | 249 ms | 436 ms |

8 remains optimal. The D&C eigensolver is memory-bandwidth-bound; more threads
make it slower, not faster.

### 2. Replacing `dsygst` with two `dtrsm` calls — no

`dsygst` is the worst-scaling block (1.22x), while the back-transform right next
to it — plain `dtrsm` — scales 5.4x. So express the same reduction
`A = L^-1 F L^-T` as two triangular solves, the routine that demonstrably
parallelises. Implemented and measured:

| variant | reduce t1 (pinned) | reduce t16 | TOTAL t16 |
|---|---:|---:|---:|
| `dsygst` | **70 ms** | 49 ms | **413 ms** |
| two `dtrsm` | 90 ms | 47 ms | 437 ms |

At t16 the two land within noise of each other: `dtrsm`'s better scaling buys
back exactly the extra flops it costs, and nothing more. Single-core it is 29%
worse. **Poor scaling is not the same as waste** — `dsygst` does ~3x fewer flops,
and the alternative that parallelises well is slower in absolute terms at every
thread count. Reverted.

### 3. Parallelising `updatePopulations` — no

The comment in `xtb_scf.cpp` calls it "too small to amortise a per-iteration pool
dispatch". That was written for GFN1; GFN2 adds a 9 x nao^2 multipole
contraction, so it was worth re-testing. Both loops stripe over disjoint output
slots (own `n_sh(s)`, own atom column — AOs are ordered by atom) and keep the
original summation order, so the threaded version is race-free and bit-identical.
A/B in the same binary at `-threads 16`, best of 5:

| | populations | TOTAL |
|---|---:|---:|
| serial | **20 ms** | **434 ms** |
| striped | 31 ms | 440 ms |

Slower, so the original comment holds for GFN2 too. Reverted.

Note the *reason* is not what it looks like: the dispatch is only 18 µs
(measured, see 4 below), so overhead cannot account for the 11 ms. The phase
streams ~25 MB of nao² arrays per iteration and is L3-bandwidth-bound, so extra
threads add contention without adding usable bandwidth.

### 4. Fusing the serial phases into one parallel region — the premise was false

The three experiments above were explained as "dispatch-bound", and the proposed
fix was to fuse `populations`, `energy/mix` and `potential build` into a single
per-iteration parallel region so one dispatch is amortised over ~85 ms of work.
**Both halves of that reasoning turned out to be wrong when measured.**

**The dispatch is cheap.** An empty `parallelStripes` costs:

| threads | 2 | 4 | 8 | 14 | 16 |
|---|---:|---:|---:|---:|---:|
| µs per call | 5.0 | 3.8 | 8.7 | 17.8 | 20.1 |

**18 µs**, not the ~0.8 ms that had been inferred from the t1/t16 deltas. Three
extra dispatches over 19 SCF iterations cost **1 ms total** — irrelevant. So
dispatch overhead cannot explain why striping `populations` lost, and fusing
regions cannot recover anything.

**There is also nothing to fuse.** The whole SCF loop body contains exactly ONE
pool dispatch (`buildFock`); the other phases are plain serial code, not
separately dispatched regions.

The next hypothesis — that those phases are memory-bound with a bad access
pattern — was also tested and **also refuted**, but it produced the useful
finding below.

### Matrix storage orders are MIXED — check before "fixing" a loop

`updatePopulations` contracts P against the multipole integrals as `X(nu, mu)`
with `nu` in the inner loop, which looks like a column-wise sweep of a row-major
matrix. It is not, because the arrays do not share a layout:

| array | type | order |
|---|---|---|
| `m_dp_int` / `m_qp_int` | `Eigen::MatrixXd` | **column-major** (Eigen default) |
| `m_wfn.P`, `m_S`, `m_H0`, `F` | project `Matrix` | **row-major** (`global.h`) |

With `nu` innermost, `X(nu, mu)` is **contiguous** for the nine column-major
multipole arrays and strided only for the single row-major `P`. The existing loop
order is therefore already the cache-optimal one for the dominant nine arrays.

Swapping the loops (to make `P` contiguous) was implemented and **broke the
energy by 7.8 mEh on triose/gfn2** — `&m_dp_int[k](nu, 0)` is not a row start in a
column-major matrix, so the inner loop read the wrong elements. Caught
immediately by the `-dump_gradient` gate. Reverted.

Lesson for anyone tuning these loops: `Matrix` (row-major) and `Eigen::MatrixXd`
(column-major) are both used in the SCF, sometimes in the same expression. Verify
the declared type before reasoning about strides.

### Where this leaves it

(The `min(intra, 8)` cap of this 2026-07 section is gone, see above.) `dsygst` for the reduction, and serial
`populations` / `energy/mix` / `potential build` are all measured-optimal for this
code on this machine. The remaining ~139 ms of poorly-scaling t16 work is L3-
bandwidth-bound streaming over the nao² arrays with already-contiguous access —
not dispatch overhead, not a bad access pattern, and not something more threads
fix. Further gains would need to reduce the *traffic* (fewer nao² sweeps per
iteration, or fewer iterations), not redistribute it.

> **Measurement note.** These numbers need an otherwise idle machine. Multi-thread
> wall times on this box moved by 20-30% under an unrelated 4-5 core job, which is
> larger than every effect in this section. Check `uptime` before trusting a
> scaling measurement, and prefer A/B inside one binary (an env switch) over
> comparing two builds.

Total min-of-5 scaling, complex/231 (after WP1+WP2+WP2b — threaded MKL + D4 cache/threading):

| method | t1 | t2 | t4 | t8 |
|---|---|---|---|---|
| gfn1 | 1149 | 738 | 478 | **372 (3.09×)** |
| gfn2 | 1371 | 896 | 631 | **513 (2.67×)** |

(After WP1 alone it was gfn1 375 / gfn2 650 at t8; WP2/2b cut the D4 in-SCF cost.)

**Single-core unchanged** (taskset -c 0, default, no `-threads`): gfn1 1160 ms,
gfn2 1336 ms (≈ the pre-WP1 1200/1362; slightly faster from the `W`-as-gemm).

## Scaling on a 1410-atom chain (peo201, Nov 2026)

Measured Nov 26, 2026 on the Ryzen 9 9950X3D (16 cores / 32 threads, CCD0 = CPUs 0-7 with the
96 MB V-cache), `-sp -method gfn2 -dump_gradient`, wall clock, median of 3 runs after a discarded
warm-up, `taskset -c 0-31`; xtb 6.7.1 with `-P N` on the same mask. Campaign, raw data and phase
tables: `/m2scratch/conrad/Projekte/2026/Skalierung-1.4k/` (BERICHT.md).

| N | curcuma before (s) | curcuma after (s) | xtb 6.7.1 (s) |
|---|---:|---:|---:|
| 1 | 55.0 | 55.1 | 77.7 |
| 4 | 18.4 | 17.9 | 28.8 |
| 8 | 12.8 | 12.3 | 17.6 |
| 16 | 10.8 | 10.3 | 13.5 |
| 32 | 12.7 | 10.0 | 13.6 |

- Amdahl fit T = a + b/N (N <= 16): curcuma a = 7.1 s before, 6.4 s after; xtb a = 10.0 s. xtb's
  larger speedup (5.8 against 5.1-5.4 at N = 16) comes from its larger parallel part (b = 69 s
  against 48 s), not from a smaller serial part.
- The SCF loop stops scaling at 8 threads (9.4 s at N = 8, 9.1 s at N = 16, `dsyevd` 4.4 s -> 4.7 s);
  serial per-iteration work: populations ~0.45 s, energy/mix ~0.12 s in total.
- Fixed (Nov 26, 2026): W GEMM in the gradient (480 ms serial -> 64 ms at N = 16), overlap Cholesky
  (225 -> 59 ms), eigensolve skips SMT siblings (N = 32 eigensolve 8.7 -> 6.7 s).
- Placement matters: 8 threads on one CCD (`taskset -c 0-7`) 11.6 s, on 0-15 12.9 s; 16 threads on
  mask 0-15 12.0 s but on 0-31 10.8 s (n = 3, cause not found).

### Second pass: phases against xtb in absolute time (Nov 26, 2026, AI-generated, machine-tested)

Same machine and protocol (mask 0-31, n = 3 per point, `-verbosity 3` / xtb `--verbose`). Wall and phases in ms,
before (9ab68f01) / after; xtb 6.7.1 for comparison. Setup = setup + pre-SCF (xtb: SCC setup + integral evaluation +
classical contributions); post-SCF = D4 ATM and the rest after the loop (xtb: Dispersion).

| Phase | N=1 | xtb | N=8 | xtb | N=16 | xtb | N=32 | xtb |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Setup | 3274 / 3086 | 1232 | 937 / 666 | 363 | 799 / 524 | 297 | 779 / 446 | 316 |
| SCF per iteration | 3913 / 3910 | 5634 | 877 / 863 | 1198 | 742 / 730 | 892 | 761 / 736 | 934 |
| post-SCF | 1872 / 1424 | 152 | 590 / 286 | 128 | 572 / 226 | 167 | 378 / 200 | 269 |
| Gradient | 6787 / 6786 | 17631 | 1104 / 1094 | 5284 | 677 / 669 | 3184 | 621 / 618 | 2515 |
| Wall | 55039 / 54370 | 77611 | 12365 / 11582 | 18861 | 10332 / 9479 | 13572 | 10247 / 9430 | 13628 |

- xtb is faster in absolute time only in the setup and after the SCF; per iteration and in the gradient curcuma is
  faster at every N, also single-threaded.
- **False sharing** was the ATM limit: per-thread partials allocated back to back by the caller plus the energy in
  `E_part[tid]` (one cache line for all threads) let the triple loop scale 4.6x from 1 to 16 threads. The workers now own
  their accumulators (`computeATM`, and the same in the D4 pair loop `computeEnergyAndGradient`); ATM 456 -> 104 ms at
  N = 16. Also `pow` once per triple, distance tests first, C6 only for neighbour pairs.
- Multipole setup without nine serial nao x nao zero fills, origin shift in place, loops along the columns of the
  column-major matrices (382 -> 226 ms); Coulomb gamma and shell Mulliken populations parallel (bit-identical); P_old copy
  skipped under Broyden; overlap Cholesky at most one thread per physical core.
- All of it is bit-identical to 9ab68f01 at N = 1, 8, 16 (N = 32: Cholesky on 16 instead of 32 threads, gradient 3e-14).
- Tried and dropped: 32x32 tiles for the Fock build and the GFN2 moments (not bit-identical, slower at N = 1);
  computing S/dp/qp once per unordered shell pair (setup 524 -> 376 ms at N = 16, 3086 -> 1972 ms at N = 1, but the
  gradient moves by 3-6e-7 Eh/A, the size of the SCF convergence noise: any rounding change before the SCF does that).
- Still open: setup 1.4-2.5x xtb (all nsh^2 ordered shell pairs, no distance screening), ATM single-threaded 1.2 s
  (`std::pow`), memory-bound moments/populations (strided P and S reads), eigensolve beyond 8 threads.
- Not tested: other systems than peo201, other machines, GFN1 timing (GFN1 shares the D4-free parts only).

## `-xtb.fast_cpu` (Nov 27, 2026; default on since Nov 30, 2026; AI-generated, machine-tested)

### Default since Nov 30, 2026

**Default on (operator decision, Nov 30, 2026): `fast_cpu true`, `fast_cpu_levers all` (= eig, ints, atm, reduce).
pdiag, place and icut stay opt-in.** The default is no longer bit-identical to the path before Nov 30, 2026;
`-xtb.fast_cpu false` or `-xtb.fast_cpu_levers none` restores that path byte for byte. A lever list without `all`
keeps only the levers it names (`-xtb.fast_cpu_levers all,pdiag` = default plus pdiag; `pdiag` alone = pdiag only).

- Reason (Skalierung-1.4k report, sections 9-11): GFN2 NVE MD, 5 ps, dt 0.5 fs, n = 4 seeds per cell, 173 and 325
  atoms: drift, sigma E_tot and T of `all` inside the seed spread of the old default; force of `all` against the old
  default on 20 MD frames per system RMS 2e-15 Eh/A (one frame max 1.2e-7), while the convergence error of the old
  default itself (scf_threshold 2e-5 against 1e-8) is RMS 6e-7, max 5.5e-6 Eh/A.
- Gate for a lever to enter `all`: max |dG| <= 2e-6 Eh/A and RMS <= 3e-7 Eh/A against the default at the same thread
  count, |dE| at SCF-noise level, NVE drift inside the seed spread.
- Check of the switch (Nov 30, 2026, `default_equiv.sh`/`default_peo.sh` in the report folder): new default = old
  binary with `-xtb.fast_cpu true` and new `-xtb.fast_cpu false` = `fast_cpu_levers none` = old default, byte for byte
  (gfn1/gfn2 x 7 molecules x -threads 1/4/16, 42/42; peo201 N = 1/8/16/32). New against old default: small molecules
  |dE| <= 5.7e-14 Eh, |dG| <= 2.3e-14 Eh/A; peo201 |dE| <= 3.1e-11 Eh, max |dG| <= 6.4e-7 Eh/A. Repeat at the same N
  byte-identical (peo201 4 runs per N); N = 1 against 16: 5.2e-7 Eh/A (old default 4.3e-7).
- peo201 gfn2 `-sp` + gradient, mask 0-31, median (min-max) of n = 3 interleaved pairs, ms: N = 1 54264 -> 52731
  (-2.8 %), N = 8 11563 -> 9668 (-16.4 %), N = 16 9485 -> 8906 (-6.1 %), N = 32 9552 -> 8764 (-8.2 %).
- Concurrency: inside one process only one calculation pins at a time (`g_pin_slot_taken` in `xtb_scf.cpp`); a
  second concurrent one runs the same thread counts unpinned (same bits expected: pinning alone is cmp-identical, lever place; the concurrent case was not run). Two processes with the same CPU mask still
  pin onto the same cores. With one eigensolve thread (-threads 1, CPU batch workers) eig does nothing.
- Limits of the evidence: GFN2 only, two MD systems (neutral, closed shell), 5 ps NVE, n = 4 seeds, one machine
  (Ryzen 9 9950X3D). Not measured: GFN1 MD, NVT/NPT, charged or open-shell systems, MD beyond 5 ps, ROCm/Vulkan.
- CUDA (RTX 5080): `-gpu cuda -gpu_strict true` gives cmp-identical gradient files with and without the levers (gfn1/gfn2
  on caffeine, complex, peo201, -threads 16), so the molecular CUDA path does not see them; its CPU fallback is the CPU
  path above. `ctest -L gpu` in release_cuda 296/296, 5 skipped; the 4 skipped CLI tests pick release/curcuma (no plugin) and pass with `CURCUMA` set to the CUDA binary (GPU CLI tests 6/6).

### Levers (measured Nov 27, 2026, when the switch was opt-in)

In this subsection and the next, "default" means the old default (`-xtb.fast_cpu false`). With the switch off the code takes the old path (peo201 at
N = 1/8/16/32 and the 36 bit3 runs byte-identical to a3432ae1). Tested only on peo201 (1410 atoms, nao 3222), the seven
small gate molecules below and the tblite reference suite, on one machine (Ryzen 9 9950X3D); deeper tests are pending.
`-xtb.fast_cpu_levers all|eig,ints,atm,reduce` picks the levers:

- **eig**: the eigensolve runs on the physical cores of the largest-L3 domain of the process mask (`L3PinScope`,
  `xtb_scf.cpp`). With at most that many eigensolve threads the unchanged dsyevd runs pinned there (same thread count,
  same bits); with more, only dsytrd runs pinned and dstedc/dormtr use all eigensolve threads. Reason (offline,
  `eig_bench.c` on the peo201 F/S dump): dsytrd takes ~360 ms at 8 and 16 threads spread over both CCDs, 238 ms on the
  eight cores of the 96 MB V-cache CCD (the 83 MB matrix fits there). Needs MKL + OpenMP + Linux and two or more L3
  domains, else no-op. It sets thread affinities: two such jobs on one machine land on the same cores.
- **reduce**: `scf_reduce auto` keeps dsygst at every thread count (default switches to two dtrsm at 8 threads).
- **ints**: S/H0 and the GFN2 global-origin multipole integrals once per unordered shell pair, mirrored (S exactly
  symmetric; the default evaluates the transposed block separately).
- **atm**: the D4 ATM damping power as the product of three per-pair powers (one `pow` per neighbour pair, not per
  triple); the `cbrt` form x^5 cbrt(x) was tried and was slower (1184 -> 1259 ms at N = 1).

peo201 gfn2 `-sp` with gradient, mask 0-31 unless noted, wall in ms, median of n = 3 (1 warm-up discarded):

| N | default | fast_cpu all | eig | reduce | ints | atm | xtb 6.7.1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 54547 | 52744 | - | - | 53198 | 53961 | 77611 |
| 8 | 11554 | 9651 | 10410 | 11050 | - | - | 18861 |
| 16 | 9394 | 8851 | 9068 | 9357 | 9371 | 9355 | 13572 |
| 32 | 9554 | 8789 | 9110 | 9097 | - | - | 13628 |
| 8, mask 0-7 | 10286 | 9521 | 10272 | - | - | - | 16321 |
| 16, mask 0-15 | 10600 | 10530 | - | - | - | - | - |

- Phases at N = 1: setup 3082 -> 1953 ms (ints), ATM 1197 -> 736 ms (atm). On mask 0-15 the gain vanishes (cause not
  found); on mask 0-7 eig is a no-op by design (one L3 domain).
- Gates against the default at the same N: peo201 |dE| <= 3.1e-11 Eh, max |dG| <= 6.5e-7 Eh/A (ints/reduce; eig and atm
  <= 2.4e-14); this is the SCF convergence noise any rounding change before the SCF causes (default N = 1 against
  N = 16: 4.3e-7). Every fast point three times byte-identical. gfn1/gfn2 on methanol, benzene, HCN, ammonia, caffeine,
  butane, complex (231 atoms) at -threads 1/4: |dE| <= 5.7e-14 Eh, |dG| <= 1.8e-14 Eh/A, repeat byte-identical.
- FD of the assembled surface with the switch on, central differences in Angstrom: caffeine gfn2 (h 1e-3: 2.9e-6 Eh/A,
  h^2-limited, 1.8e-7 at h 2.5e-4), caffeine gfn1 -threads 4 (7.3e-7 at h 5e-4), complex gfn2 -threads 16 with the
  dsytrd split active (1.6e-7 at h 5e-4, 15 components); the default gives the same numbers.
- tblite reference suite (gfn1/gfn2_validation molecules) with the switch on: 29 of 32 within 1e-8 Eh, the three
  others are the known expected failures (gfn1 He2, complex; gfn2 complex).
- Measured and dropped: MKL with Intel OpenMP instead of GNU OpenMP (dsytrd 345-370 ms, same as GNU), dsyevr for all
  eigenpairs (1186 against 560 ms), dsyevr/dsyevx for nocc + 64 eigenpairs (2650 ms), dsyevd_2stage (MKL refuses
  JOBZ = V), the dsytrd split in the FP32 iterations (no gain, n = 1), 16 SMT threads on the V-cache CCD for dsytrd
  (276 ms), `-scf_pseudo_diag_cpu` (8.54 s at N = 16 but gradient 1.2e-6 Eh/A off), a distance cutoff for the integrals
  (peo201 is compact: 5 % of the atom pairs beyond 32 A).
- Open: dsytrd itself (memory-bound, ~240-265 ms per FP64 iteration), setup still 1.6x xtb at N = 1, ATM 736 ms against
  xtb's 152 ms dispersion, 11 against 10 SCF iterations, the mask 0-15 result.

### Levers pdiag, place, icut (Nov 27, 2026, AI-generated, machine-tested; opt-in also after Nov 30, 2026)

Not part of `all`; select them by name (`-xtb.fast_cpu_levers all,pdiag,place`). With the switch off the default path
is byte-identical to c671b7e5 (peo201 N = 1/8/16/32 `cmp`, bit3 36/36). Plugin ABI 29 -> 30 (new `XTB` members).

- **pdiag** = `scf_pseudo_diag_cpu` (`pseudoDiagStepCpu`, `xtb_scf.cpp`): middle SCF iterations rotate the previous
  orbitals instead of a full eigensolve; only from `scf_pseudo_diag_cpu_min_nao` (1500) basis functions, closed shell;
  a step that fails a gate (gap, rotation angle >= 0.1, Cholesky) falls back to the full solve and is counted
  ("taken / rejected or gated" at verbosity 2); convergence is never accepted on a rotation step.
- **place**: the eigensolve threads are pinned one per CPU of the process mask, one CPU per physical core first, then
  the SMT siblings (`maskCpusPhysicalFirst`). Same thread count, so the same bits as the default. Cause it removes
  (peo201, N = 16): on mask 0-15 two runnable OpenMP threads shared one CPU in 255 of 468 samples of
  `/proc/<pid>/task` (mask 0-31: 5 of 433), the 16 OpenMP threads had 3.1x the involuntary context switches (n = 1),
  dsyevd took 0.8 s longer; offline without curcuma's pool threads the masks differ by 3 % only. Pins threads: two
  such jobs with the same mask land on the same CPUs.
- **icut**: overlap, H0 and multipole integrals of atom pairs farther apart than `integral_cutoff_bohr` are skipped
  (left zero; `molecularIntegralCutoffBohr`, `xtb_h0.cpp`). 0 = tblite's rule min(sqrt(50/min_alpha), 40) Bohr, the
  formula of `pbcIntegralCutoffBohr()` of the periodic path, which is unchanged. tblite applies the same cutoff to
  molecules as well (`xtb/singlepoint.f90`: `get_cutoff` + `new_adjacency_list`), the default curcuma path computes all
  pairs. curcuma's gradient still runs over all pairs (tblite's is cut as well); the FD gate below covers the mismatch.
  Molecules on the CPU only.
- peo201 gfn2 `-sp` with gradient, wall in ms, median (min-max) of n runs, 1 warm-up discarded, runs with > 0.5 foreign
  cores dropped; N = 1/32 and N = 8 on mask 0-15 not measured (machine shared from 13:00 on):

| point | default | pdiag | place | icut | all | all,pdiag,place |
|---|---:|---:|---:|---:|---:|---:|
| N = 16, mask 0-31 | 9322 (9261-9611) n=3 | 8715 (8409-8779) n=3 | 8762 (8714-8788) n=3 | 9375 (9200-9475) n=3 | 8898 (8704-8973) n=3 | 7947 (7896-8009) n=3 |
| N = 16, mask 0-15 | 10995 (10735-11315) n=3 | 9526 (9476-9863) n=3 | 9211 (9207-9377) n=3 | 10362 (9854-12132) n=3 | 11093 (10427-11759) n=2 | 8771 n=1 |
| N = 8, mask 0-31 | 11631 n=1 | 11141 (11077-11167) n=3 | 10394 (10384-10405) n=2 | - | - | - |

- Gates against the default at the same N: pdiag |dE| <= 5.0e-12 Eh, max |dG| <= 1.3e-6 Eh/A (peo201; small molecules
  with `scf_pseudo_diag_cpu_min_nao 0`: 1.4e-6); place `cmp`-identical; icut peo201 4.6e-13 Eh / 4.3e-7 Eh/A, peo201 + 500
  waters (2910 atoms, 5 % of the atom pairs inside 17.35 Bohr) 3.1e-11 Eh / 4.7e-7 Eh/A with overlap + H0 2375 -> 368 ms
  and multipole setup 3955 -> 1095 ms (4 threads, shared machine, n = 1). FD of the assembled surface with the levers on
  (caffeine gfn1/gfn2, complex gfn2): same numbers as the default (7.3e-7, 1.5e-7 Eh/A). tblite suite 29/32, the three
  known expected failures. place under foreign load not measured: pinned threads cannot move away from other jobs.
- MD (GFN2 NVE, 1 ps, dt 0.5 fs, 173 and 325 atoms, 2 seeds each, details in the Skalierung-1.4k report section 10):
  drift, sigma E_tot and T of `all` and `all,pdiag` at N = 8 lie inside the seed spread of the default at N = 1/8/16. On
  20 frames per system the force difference to the default is ~1e-15 (all) and RMS 0.4-2.1e-7, max 1.0e-6 Eh/A (pdiag),
  against RMS 6e-7, max 5e-6 Eh/A between the default (scf_threshold 2e-5) and a converged SCF (1e-8).
- Not done: **moments** (GFN2 Mulliken moments, 21-22 ms per iteration at N = 8/16): the same access pattern alone
  (`bw_bench.c`, ten column-major 83 MB matrices) takes 18.6 ms (44.6 GB/s), so the loop runs at 85-91 % of the read
  bandwidth; at most ~35 ms per peo201 run to gain.
- **11 against 10 SCF iterations** (peo201, `CURCUMA_SCF_TRACE`): the stopping rule, not the mixer. The RMS residual per
  atom falls as in xtb (both ~1.2e-5 after 10 diagonalisations); the default needs max|dq| < 2e-5, which iteration 9
  misses (3.2e-5). FP32 off: still 11; `-scf_guess h0`: 12. Under `-scf_criterion xtb` the |dE| < 1e-6 test costs the
  extra iterations: curcuma's iteration energy changes linearly with the residual, xtb's quadratically. Not changed.

## Carried orbitals, `-scf_carry_orbitals true` (Dec 25, 2026, opt-in, AI-generated, machine-tested)

MD and optimisation on the CPU: the SCF starts from the orbitals of the previous geometry and rotates them in every iteration;
no eigensolve, no Cholesky factor of S. Same idea as on Intel GPUs ([SQM_SYCL.md](SQM_SYCL.md)), code `xtb_orbital_carry.cpp`:

- occupied orbitals, residual `F C_o - S C_o G_oo` and density in FP64, virtual orbitals and rotation angles in FP32; while the
  SCF is in its FP32 phase (`scf_fp32_threshold`) everything in FP32
- angles from `G_vv theta - theta G_oo = -C_v^T R` by conjugate gradients (2 to 3 products)
- `S C_o` is updated once the SCF is in FP64; `G_vv` of the first step serves the whole SCF (same number of iterations)
- after small rotations only the norms of the occupied orbitals are restored
- eigensolve every 200 geometries, when the gap is below 30 kT (0.78 eV at 300 K) and after a rejected step. The gap is
  tested once per geometry with eigenvalues (block Krylov space, 13 to 15 ms at 1410 atoms); the diagonal elements overestimate it
- matrix products with own kernels, next section
- orbital energies and orbitals (HOMO, LUMO, wavefunction file) are made on demand by two half-size diagonalisations
- closed shell, molecules, `-scf_mode broyden`, `-eigensolver mkl`, at least `-scf_carry_min_nao` (400) basis functions

First version, before the own products and the new gradient (below). Ryzen 9 9950X3D, 8 threads on one CCD, MD with 1 fs, wall time per step in ms (n = 1, repeats differ by up to 10 %; the machine
was shared, 1410 atoms without output, the others from the SCF profile):

| atoms | method | eigensolves | carried | carried + `-scf_extrapolation local` |
|---|---|---:|---:|---:|
| 1410 (peo201) | gfn2 | 7414 | 5078 | 4725 |
| 1410 | gfn1 | 8351 | 5358 | - |
| 648 (water) | gfn2 / gfn1 | 739 / 994 | 594 / 775 | - |
| 325 (polystyrene) | gfn2 / gfn1 | 285 / 274 | 211 / 172 | - |
| 231 (macrocycle) | gfn2 / gfn1 | 169 / 146 | 132 / 89 | - |
| 108 (pdmaema, below the limit) | gfn2 / gfn1 | 78 / 88 | 85 / 78 | - |

Checked: number of SCF iterations unchanged (one more per step for gfn1 water: 5.4 to 5.9); at `-scf_threshold 1e-9` energy
within 5e-9 Eh, gradient 5e-10 Eh/A, occupied orbital energies and LUMO 3e-7 Eh of the eigensolver (ctest
`xtb_carry_orbitals_*`, 24 and 173 atoms, five geometries); 1410 atoms, two MD steps: 1e-8 Eh. NVE, 66 atoms, 3 ps, 0.5 fs, one
seed, drift eigensolver / carried: gfn1 0.002 / 0.003, gfn2 -0.043 / -0.048 mEh/ps. Optimisation of 66 atoms: gfn1 2e-7, gfn2
1.5e-5 Eh apart, both converged. A 231-atom complex whose gap crosses the limit: 64 of 201 iterations carried, energy equal.
Not checked: more than 1410 atoms, NVE of large systems, metals, other machines and BLAS libraries, builds without BLAS.
Not implemented: cells, open shell, spin polarisation, finite temperature with a small gap. A swap of HOMO and LUMO between two
eigensolves is only noticed through the gap of the diagonal elements.

What was not taken from the GPU code: products summed exactly on a grid in FP32. The split replaces one FP64 product by three FP32
products and pays only where FP32 is more than three times as fast. With vector units (SSE, AVX2, AVX-512, NEON, SVE) the factor is
two (measured here 1.9). Matrix units with outer products (Apple M, SME) reach four in theory, at most 1.3 times faster; not measured.

Also without the switch: the Fock matrix of the last SCF iteration is kept instead of built again after the SCF (34 ms at 1410
atoms, same bits).

## Own matrix products with AVX-512 (Dec 25, 2026, AI-generated, machine-tested)

MKL 2026.2 uses AVX2 on this AMD processor. `avx512_product.h` (packed panels as in BLIS) computes FP64, FP32 and, for quantities
that need two digits, products with factors rounded to bf16 (`vdpbf16ps`). GFLOP/s, 2200 x 2200 times 2200 x 1100, Ryzen 9 9950X3D:

| | MKL, 1 core | own, 1 core | MKL, 4 cores | own, 4 cores |
|---|---:|---:|---:|---:|
| FP64 | 80 | 150 | 302 | 565 |
| FP32 | 142 | 305 | 420 | 1190 |
| bf16 | 143 (falls back) | 589 | 422 | 2090 |

If only the upper triangle is needed, half of that time is saved as well. Used by `-scf_carry_orbitals` and by the eigensolve in parts below; bf16 only
for the rotation angles. FP64 and FP32 with AVX-512 on AMD, with AVX2 on processors without AVX-512 ([below](#avx2-kernels-dec-28-2026)), bf16 on every processor that has it; else MKL.
`CURCUMA_AVX512_PRODUCT=0`: always MKL. Test: ctest `avx512_product` (1152 cases). Not measured: Zen 4 (AVX-512 in two halves,
probably no gain in FP64 and FP32), Intel processors, more than one CCD.

## H0/Pulay, Coulomb and multipole gradient (Dec 25, 2026, AI-generated, machine-tested)

For every gfn1/gfn2 gradient on the CPU without a cell, with or without carried orbitals:

- H0/Pulay by shell pairs (`xtb_gradient_shellpair.h`, formulas of the Intel GPU kernel): weights contracted first, tables per pair of
  shell kinds, primitive pairs below 1e-20 skipped, eight at a time, AVX-512, AVX2 or baseline chosen at run time. d shells since Dec 27, 2026, see "d shells and spin polarisation".
- Coulomb: `(r^2 + gam^-2)^(-3/2)` instead of four `pow`, vectorised and threaded; before one thread
- multipole pairs of gfn2: threaded; before one thread

| ms, 1410 atoms, 8 threads, former / new | gfn2 | gfn1 |
|---|---|---|
| H0/Pulay | 897 / 7 | 348 / 10 |
| Coulomb | 90 / 1 | 173 / 1 |
| multipole pairs | 54 / 7 | - |
| MD step, eigensolves | 7025 / 6051 | 8063 / 7548 |
| MD step, `-scf_carry_orbitals true`, with the own products | 4326 / 2664 | 5298 / 3266 |

(mean of 5 steps of 1 fs, one run each, no output. 7 ms include the pairs skipped: the molecule is a long chain, dense systems gain less.)

Against the former loops (`CURCUMA_GRAD_SHELLPAIR=0`), 112 structures: largest difference 3.3e-13 Eh/A, energies equal.

## Integrals, Fock matrix and populations by pairs (Dec 25, 2026, AI-generated, machine-tested)

On the CPU, molecules with s and p shells only, no cell, no spin polarisation, no open shell (S and H0: also open shell and gfn1).
Everything else keeps the dense matrices.

- S and H0 with the shell-pair tables of the gradient, every atom pair once (`xtb_pair_blocks.cpp`, formulas in its head).
- gfn2: S, dipole and quadrupole integrals of an atom pair next to each other in one block instead of ten dense matrices; Fock matrix and
  populations read each block once. Pairs with every primitive pair below 1e-20 have no block. The dense matrices are made on demand.
- gfn1: the list of pairs with the dense S and H0. Both methods: H0 is exactly zero outside the pairs, so Fock matrix and band energy touch
  the pairs only; the storage of the Fock matrix is kept, its zeros are written once per geometry.
- gfn2: potential and energy of the multipoles from one routine (`multipoleSweep`) that visits each atom pair once; since Dec 26, 2026 without stored matrices, with a cell from half of them.

| ms, 1410 atoms, 8 threads, former / new | gfn2 | gfn1 |
|---|---|---|
| Fock matrix, per iteration | 34 / 6 | - |
| populations, per iteration | 18 / 5 | - |
| MD step, eigensolves | 6039 / 5485 | 7874 / 7464 |
| MD step, `-scf_carry_orbitals true` | 2651 / 2175 | 2652 / 2469 |

(mean of 5 steps of 1 fs, one run each; a long chain, dense systems have more blocks.) Later the same day, against `444c03df`:

| ms, 1410 atoms, 8 threads, before / after | gfn2 | gfn1 |
|---|---|---|
| Fock matrix, per iteration | 6.3 / 2.9 | 26.9 / 3.6 |
| band energy, per iteration | 2.7 / 0.8 | 4.6 / 1.3 |
| multipole energy, per iteration | 4.9 / 3.5 | - |
| MD step (two runs each) | 2456 / 2411 | 2809 / 2703 |

These parts wait for the memory, more threads do not help, less data does. Compact or small molecules hardly change: 216 water molecules 3 to 4 %
less per iteration, 72, 231 and 309 atoms within the scatter of 5 %. Same 107 structures: gradient within 1e-11 Eh/A of `444c03df`, energies equal;
40 MD steps (231 atoms) with identical trajectories.

Against the former code (`CURCUMA_GRAD_SHELLPAIR=0` switches both off), 112 structures, `-scf_threshold 1e-10`: gradient within
2.3e-11 Eh/A, energies equal to the 8 printed digits. At the default threshold the gradients differ by up to 1.2e-6 Eh/A with the same number of
iterations: the FP32 eigensolves of the first iterations amplify the last digits of S and H0 (5e-10 without them, seven structures).

### D4 potential in the SCF (Dec 25, 2026)

`D4Evaluator::chargePotential`: between SCF iterations only the charges change. The damping sum of every atom pair is kept per geometry, the
potential is a product of this matrix with the reference weights, element by element. Before, every iteration went through the pair list with 49
terms per pair and made a gradient nobody read. Up to 8000 atoms, no cell; above, or with `CURCUMA_D4_PAIR_LOOP=1`, the kernel of the energy
([below](#d4-without-a-pair-list-dec-26-2026)) makes the damping sums again in every iteration.

D4 part per iteration incl. the set-up of the geometry, 1410 atoms: 35.7 to 6.1 ms with one thread, 9.1 to 4.8 ms with eight; MD step gfn2 1 %
(2414 / 2386 ms, three runs each, close to the scatter), 216 water molecules 6 % less per iteration (best of three). 107 structures: gradient within 1e-12 Eh/A of the loop.

## Eigensolve in parts (Dec 25, 2026, AI-generated, machine-tested)

`xtb_eigen_split.cpp`, default on AMD processors with AVX-512 and on every x86-64 processor with AVX2 and without AVX-512 (Dec 28, 2026), from 200 basis functions, closed shell, no cell, `-eigensolver` not changed.
`CURCUMA_AVX512_PRODUCT=0` restores the LAPACK path; other processors always use it.

- L^-1 once per geometry, without L ([setup](#setup-of-a-geometry-dec-26-2026)); reduction and back transformation are triangular products with it. F is split into a lower triangle and its
  mirror image, both factors of each product are triangular: n^3 operations instead of 4/3 n^3
- triangular products: small groups of columns, the next one to the thread that is free; the factors of the Householder blocks one block per thread
- tridiagonal matrix (`avx512_tridiagonal.h`): the method of LAPACK, but only the upper triangle is read, once per product for A and A^T
- its eigenvectors (`avx512_divide_conquer.h`): divide and conquer with LAPACK's deflation and root finder, merges with the own products;
  the last merge makes only the vectors of orbitals with electrons
- the other orbitals (wavefunction file, CPSCF, `-scf_carry_orbitals`) on demand, from a second divide and conquer
- density and W: one triangle; iterations in FP32 are FP32 throughout, before only their eigensolve

| ms, 1410 atoms (3222 basis functions), 8 threads | LAPACK (MKL) | own |
|---|---|---|
| tridiagonal matrix, FP64 / FP32 | 237 / 126 | 112 / 64 |
| its eigenvectors, FP64 / FP32 | 101 / 56 | 43 / 18 |
| standard form, FP64 / FP32 | - | 40 / 21 |
| back transformation without L^-T, FP64 / FP32 | - | 45 / 22 |
| eigensolve and density, gfn2, per iteration | 620 | 212 |
| MD step gfn2 | 5485 | 2590 |
| MD step gfn1 | 7464 | 2810 |

(MD: mean of 5 steps of 1 fs; own: three runs gfn2, two gfn1, spread below 4 %; former path one run. With `-scf_carry_orbitals true`
2175 and 2469 before; 2023 and 2272 before the last change of the products, one run each.)

Scaling from 1 to 8 threads, one gfn2 gradient of the same molecule: total 5.3 (17.8 to 3.4 s), eigensolve and density 5.9; the
three-body D4 term, which hardly touches the memory, reaches 7.3. Poor: energies and populations about 2 to 3, about 100 ms together, bound by
memory bandwidth (other settings for the allocation of memory: 1 to 3 % of the total). Small matrices use one thread per 64 basis functions at most.

Against the former path, 112 structures, own path forced for every size: gradient within 2.1e-10 Eh/A at `-scf_threshold 1e-10`. At the
default threshold both are equally far from that result (median 6.5e-7 against 8.0e-7 Eh/A gfn2, 5.3e-7 against 5.4e-7 gfn1), iterations
equal within two except for `pdmaema-ab2-h2.polymerbuild` (gfn1, 36 to 60 on either path when the atoms are moved by 1e-7 A, same scatter of the error). Exception: `na2cl2-isolated-ions` (gfn2) converges in 112 iterations on the former path only; the own path is not used for so
small a system, and the former one fails there in pure FP64.

Tests: ctest `xtb_eigen_split_gfn1`, `_gfn2` (all orbitals, two geometries), `avx512_product` (products and tridiagonal matrix), `avx512_divide_conquer`.
Not tested: more than 8 threads, two CCDs, more than 1410 atoms. Memory: about 5 n^2 numbers more during the SCF.

### Three-body dispersion of D4 (Dec 26, 2026)

`d4_atm_kernel.h` computes eight triples at a time, with compiled variants for AVX-512, AVX2 and plain x86-64 (chosen at run time). C6, damping
power, distance and dC6/dCN of a pair come from tables, zero outside the cutoff; one division per triple is left. Neighbour lists and tables
are built on all threads, one triangle only. Used with the fast_cpu lever `atm` (default of gfn2); without it, in D4 of the native DFT and
with a cell the former loops run. Not ported to ARM or Windows variants: there the plain code is compiled.

Triples, 1410 atoms, 8 threads: 114 to 24 ms, set-up 13.7 to 3.8 ms; 216 water molecules, one thread: 248 to 43 ms. MD step gfn2 at 1410
atoms 2129 to 1975 ms (two runs each). 107 structures: gradient within 1.4e-17 Eh/A.

### Pair sums outside the SCF (Dec 26, 2026)

AI-generated, machine-tested. peo201 (1410 atoms), 8 threads, one single point with gradient, before and after:

| part | before | after | change |
|---|---|---|---|
| D3(BJ) energy, gradient, dE/dCN (gfn1) | 63.5 ms | 0.5 ms | `ff_methods/d3_pair_kernel.h`: atoms by element, eight pairs at a time, threads |
| D3 CN and weights, CN chain rule (gfn1) | 7.7 + 6.4 ms | 1.5 + 1.5 ms | threads |
| repulsion energy (gfn1 / gfn2, with halogen bond and entropy) | 19 / 16 ms | 0.7 / 1.3 ms | pairs with exp(-100) and less left out, threads |
| D4 energy and gradient with CN (gfn2) | 54 ms | 34 ms | D4 CN and its derivative only where the counting function is not 0 (2 and 2.5 covalent radii) |

- MD step (n = 3 each): gfn2 1953 -> 1870 ms, gfn1 2285 -> 2173 ms.
- Every atom collects its own gradient in the order of the former pair loop: the bits do not depend on the number of threads.
- 107 structures: energies equal; gradients bitwise equal for gfn2, at most 2.8e-17 Eh/A apart for gfn1. The D3 kernel in its three
  variants (SSE2, AVX2, AVX-512) agrees with the plain formula and with finite differences. hf-3c uses it on one thread (acetic acid dimer, equal energy).
- Times of phases taken with `-verbosity 3` are wrong where a loop writes messages: D3 showed 722 ms there, 993000 lines of `getR6`.
  Use `CURCUMA_GPU_PROFILE=1 -verbosity 1`.
- `ctest` (916 of 1836 without SYCL: gfn, dispersion, hf-3c, double hybrids, CLI, everything that is not native QM; GPU tests skip without
  CUDA). Failures known before: `cli_confsearch_05_seed_cold_bias`, two `qm_dh_grad_threads` (TODO.md). Five scripts need numpy, which this
  machine lacks. Two `qm_dh_opt` ran into the time limit on 6 shared cores: formaldehyde passes with fewer threads; for water
  (dsd-pbeb95-d3bj) the optimised structure is byte for byte that of the former code, which passes. SYCL 16 of 16.
- Not changed: periodic cells. Not tested: more than 8 threads, the other native QM tests.

### Setup of a geometry (Dec 26, 2026)

AI-generated, machine-tested. peo201 (1410 atoms, 3222 basis functions), 8 threads, one of three equal runs each:

| part | before, gfn2 / gfn1 | after, gfn2 / gfn1 | change |
|---|---|---|---|
| Cholesky factor of S | 50 / 81 ms | - | not made; L^-1 directly at the first eigensolve, next line |
| L^-1 from S, test matrix of the same size | 80 ms with the factor | 27 ms | `avx512_inverse_factor.h`: elimination on S and the unit matrix at once, blocks of 96 |
| multipole interaction matrices (gfn2) | 38 ms | - | made on the fly by `multipolePairs` in every potential and energy: one root and two divisions per atom pair instead of 18 stored n^2 matrices (286 MB) |
| overlap and H0 | 33 / 47 ms | 11 / 18 ms | far atom pairs left out before their shells; check for finite numbers on all threads |
| Coulomb gamma | 16 / 33 ms | 1.2 / 1.6 ms | no `pow` (both exponents are 2), columns, eight at a time |
| coordination numbers | 3.8 + 3.9 / 2.5 ms | 1.6 / 1.1 ms | threads; gfn2 no longer makes them twice |

- MD step (n = 3 each, alternating): gfn2 1901 -> 1707 ms, gfn1 2265 -> 2054 ms. Peak memory 1975 -> 1600 MB (gfn2), 2167 -> 2030 MB (gfn1).
- 107 (gfn1) and 106 (gfn2) structures with the own eigensolver forced: energies and iterations equal, gradients within 7e-12 Eh/A at
  `-scf_threshold 1e-10`. At the default threshold silane and germane (gfn2) differ by 1.1e-7 and 4.4e-7: degenerate levels, SCF residual.
- Six equal runs of the 1410-atom chain are bitwise equal, gfn1 and gfn2.
- The matrices are still built for a GPU path that uploads them and for periodic cells. The factor L is made on demand (LAPACK path, sparse mode).
- `ctest`: 492 distinct tests of the three gfn groups and the new one, only `cli_confsearch_05_seed_cold_bias` fails (known). SYCL 17 tests; `xtb_sycl_series_gfn2`
  failed once after 360 s when started without the lock on cards shared with another program, and passed alone (58 s).
- HOMO and LUMO energies (printed from `-verbosity 2` on) no longer make all orbitals: 280 ms (gfn2) and 535 ms (gfn1) of a single point,
  one run each, same values.
- `-scf_carry_orbitals true` against this state, ms per MD step, two runs each: gfn2 1815 and 1685 against 1709 and 1680, gfn1 1955 and 1971
  against 2077 and 2083. No gain left for gfn2, 6 % for gfn1; it stays opt-in.
- Test: ctest `avx512_inverse_factor`. Not tested: more than 8 threads, OpenBLAS (its threads are not limited in the small LAPACK blocks).
- For other backends: the damped multipole kernels need no powers either (exponents 3 and 4); the CUDA kernels already do this for the
  pairs made on the fly (`mpShort`).

### Parts after the SCF (Dec 26, 2026)

1410 atoms, 8 threads:

- The whole P is made only when something asks for it (`getDensity()`, `auditGfn2GradientTerms()`); band energy and gradient read neighbour pairs.
- Pair gradient of the multipoles (`multipoleGradientPairs`, eight pairs at a time, no powers): 7.3 -> 0.3 ms. The GPU path's host fallback
  uses the same function; its own copy of the loops is gone.
- CN chain rule: pairs beyond 25 Bohr left out, 3.6 -> 1.6 ms.
- EEQ start charges: CN and matrix on all threads, 59-70 -> 27 ms. Only a single point or the first MD step makes them.
- Repulsion: roots instead of powers, 6.7 -> 6.1 ms.

MD step, mean of three alternating runs: gfn2 1679 -> 1625 ms, gfn1 2018 -> 1983 ms (one of the three gfn1 pairs was slower). Energies equal
on 106 (gfn2) and 107 (gfn1) structures with the split solver forced, gfn2 gradients to 4e-12 Eh/A; 6 equal runs bitwise equal.

**Defect found on the way:** the CN chain rule summed all pairs, but the CN has a cutoff of 25 Bohr. For GFN1 a far pair still counts
(1 / (1 + e^16) = 1e-7), so the gradient did not belong to the energy: up to 2e-8 Eh/A on the test structures. Check: two copies of
macrocycle-bgal with every pair beyond 25 Bohr, force on one copy along the axis, five-point difference of energies: 5.925e-6 Eh/A, new
gradient 5.923e-6, old 6.614e-6. GFN2 is not affected (tail e^-30). The CUDA and ROCm kernels `k_grad_tail_cn` have the same cutoff now
(compiled for SYCL only, not with nvcc or hipcc).

For GFN2 the same check gives 7.933e-6 against 6.478e-6, before and after: the D4 pair cutoff of 50 Bohr (as in tblite) lies in the range of
these pairs. Without the cutoffs (`-xtb.d4_atm_cutoff 200 -xtb.d4_pair_cutoff 400`): 7.375e-6 against 7.377e-6.

### D4 without a pair list (Dec 26, 2026)

- `d4_pair_kernel.h`: two-body energy, gradient, dE/dCN and dE/dq, and the damping matrix of the SCF potential, eight pairs at a time from the
  coordinates, atoms sorted by element. The list of all pairs (one million at 1410 atoms) is no longer made. Every atom sums over all
  partners: the same bits for any number of threads. Also used by DFT-D4 of the native DFT methods. GFN-FF keeps its own list.
- Three-body term: atoms along a space filling curve; a block of eight triples whose third distance is beyond the cutoff is left out
  (about half of all triples are).
- Covalent CN of D4 and its derivative on all threads, bitwise the same.

gfn2, 8 threads, verbosity 3, one run each:

| ms | 1410 atoms (chain) | 2910 atoms (chain in water) |
|---|---|---|
| two-body energy and gradient | 4.6 -> 0.5 | 13.8 -> 1.9 |
| three-body triples | 25.6 -> 15.2 | 39.7 -> 24.5 |
| CN derivative | 1.4 -> 0.5 | 4.7 -> 1.7 |
| D4 potential, whole SCF with set-up | 35.7 -> 18.4 | 141.6 -> 45.1 |

`GenerateParameters` in every MD step (verbosity 1): 6.9 -> 0.7 ms. It made a JSON list of bonded triples that only the force field generator
reads; `setBuildPairLists(false)` (GFN2, DFT-D4) now covers this list too. At verbosity 3 the log lines add about 6 ms to the set-up above.

MD step at 1410 atoms, gfn2, six alternating runs each: 1634 -> 1614 ms (scatter 1624-1641 and 1596-1636). 107 structures: energies and iterations equal, gradients within 9e-12 Eh/A; 6 equal runs bitwise equal.

For other backends: leaving out blocks beyond the cutoff also fits the three-body kernels of the GPUs; not tried.

### All matrices of an SCF step by atom pairs, one set of threads (Dec 26, 2026)

AI-generated, machine-tested. Molecules (d shells since Dec 27, 2026), no spin polarisation; everything else runs as before.

- **Threads.** Small parts ran on a thread pool of their own (`parallelStripes`, D4) while the OpenMP threads of the eigensolve still waited
  actively on the same cores. They now run on the OpenMP threads. The team has the size the eigensolve uses (nao / 64, at most `-threads`):
  libgomp ends and starts threads when it changes. Switching the active waiting off instead (`OMP_WAIT_POLICY=passive`) costs more in the eigensolve
  (MD step 1377 -> 1618 ms in the profile).
- **Matrices.** H0, F, P and W exist as blocks of the atom pairs in reach only (`PairBlocks::Column`); F goes straight into the work matrix of the
  eigensolve. `getFock()`, `getDensity()` and `getBareHamiltonian()` make the dense matrix on demand. S stays dense for L^-1.
- **Setup.** Overlap, multipole integrals and H0 in one pass; gfn2 made the overlap twice.
- **Cutoff.** Integrals below exp(-36) = 2e-16 are left out (before: exp(-46) = 1e-20). The integrals of 1410 atoms (98 MB, read twice per
  iteration) are limited by the memory bandwidth.
- **Coulomb.** gamma q from the upper triangle, on all threads (before: one thread, both triangles).
- **Density.** With occupations 2 only, no weighted copy of the orbitals.

1410 atoms, 8 threads, last MD step of one profiled run, ms:

| part | gfn2 | gfn1 |
|---|---|---|
| setup of the geometry | 18.5 -> 10.0 | 27.0 -> 14.5 |
| potential, per iteration | 2.6 -> 1.7 | 1.2 -> 0.3 |
| Fock matrix, per iteration | 3.4 -> 1.7 | 3.8 -> 1.2 |
| density, per iteration | 7.1 -> 5.6 | 13.8 -> 10.5 |
| populations, per iteration | 3.8 -> 1.9 | 2.5 -> 0.6 |
| energies, per iteration | 2.4 -> 0.9 | 3.2 -> 1.2 |
| gradient | 39.9 -> 22.4 | 48.1 -> 32.9 |

MD step, mean of three alternating runs, ms (gfn2 unless noted):

| system | before | after |
|---|---|---|
| 1410 atoms, peak memory 1503 -> 1272 MB | 1631 | 1525 |
| 1410 atoms, gfn1, peak memory 2036 -> 1608 MB | 1946 | 1869 |
| 648 atoms, water | 162 | 131 |
| 325 atoms | 75 | 56 |
| 173 atoms | 38 | 23 |
| 66 atoms | 13 | 4 to 12 (scatter) |

Checks: with the former cutoff and the split solver forced, 106 (gfn2) and 107 (gfn1) structures have equal energies and gradients within
6e-16 Eh/A. The new cutoff changes the rounding noise of the FP32 iterations, so at the default SCF threshold gradients differ by up to 4e-6 (the SCF
residual); at `-scf_threshold 1e-10` by at most 4e-11. Six equal runs are bitwise equal for both methods. `na2cl2-isolated-ions` with the split
solver forced does not converge reliably, before and after; in normal use it takes the LAPACK path and is unchanged. Not tested: more than 8
threads, several molecules at once for speed, OpenBLAS.

For other backends: the GPU loops keep H0, F and P dense; whether blocks of pairs pay off there is not tried.

### Density on neighbour pairs (Dec 26, 2026)

With Broyden mixing the SCF reads P in the populations and the band energy only, on the pairs of `m_pair_blocks`. `splitPairDensityT` computes
the tiles (24 or 48 x 8) with such a pair; `completeDensity()` makes the whole P on demand. Used when at most 80 % of the tiles are
needed (`CURCUMA_DENSITY_TILES` = other limit, 0 = off), so not for compact molecules. Bitwise the same results. 1410 atoms, 8 threads, per
iteration: 15.1 to 7.6 ms (gfn2), 22.6 to 12.7 ms (gfn1); MD step gfn2 2067 to 2036 ms, gfn1 2295 to 2282 ms (two runs each).

The energy-weighted density W of the gradient uses the same tiles (its shell pairs have the same cutoff): 27 -> 17 ms (gfn2), 44 -> 28 ms
(gfn1) at 1410 atoms, bitwise equal on 107 (gfn1) and 106 (gfn2) structures with the tiles forced; below the scatter of the time per MD step.

Tried and left out: keeping freed matrices in the process (glibc `mmap_threshold`) removes 180000 to 250000 page faults per MD step, but
only 2 % of the time for gfn2 and none for gfn1 (n = 3), for 90 to 180 MB more memory.

### Equal runs, equal results (Dec 26, 2026)

From `d89a23af` to `ac290731` two equal runs with several threads differed by about 1e-13 Eh/A: the parts of the divide and conquer went to
the thread that was free, and the MKL eigenvectors of a part depend on the thread. The parts and the Householder blocks now have fixed
threads. 1410 atoms, 8 threads: 12 runs each with gfn2 and gfn1 and 6 in FP64 bitwise equal; before, 6 FP64 runs gave 6 results. Rule for
new code: no LAPACK or BLAS call in a dynamically scheduled part.

### FP32 to FP64 switch on the CPU (Dec 26, 2026)

`-scf_fp32_threshold`: a CPU run has 1e-4 up to 1500 atoms and 1e-3 above (before: 1e-3; operator decision). The host loop and the CPU
fallback of a GPU run keep 1e-3, a value of the user wins. One iteration at 1410 atoms: FP32 157 ms, FP64 292 ms (gfn2), 262 and 503 ms (gfn1).
MD step at 1410 atoms, 8 threads, mean of two: gfn2 2386 to 2072 ms, gfn1 2695 to 2319 ms.

Gradient error in Eh/A against FP64 with a tight SCF threshold (1e-10; 1410 atoms 1e-9; 2910 atoms 1e-8):

| system | gfn2, 1e-3 | gfn2, 1e-4 | gfn1, 1e-3 | gfn1, 1e-4 |
|---|---|---|---|---|
| 103 / 104 small structures, largest | 9.6e-6 | 9.6e-6 | 7.2e-6 | 7.0e-6 |
| 1410 atoms, 4 geometries, largest | 2.2e-6 | 4.4e-6 | 2.7e-6 | 1.0e-5 |
| 1410 atoms, rms | 3e-7 | 1.1e-6 to 1.6e-6 | 6e-7 | 2.9e-6 to 3.4e-6 |
| 2910 atoms, largest | 2.2e-6 | 1.8e-5 | 3.8e-6 | 2.0e-5 |
| 2910 atoms, rms | 2.4e-7 | 5.8e-6 | 7.8e-7 | 6.6e-6 |

With 2910 atoms one FP64 step is left, too few to remove the FP32 noise, hence the limit; 1e-4 would save about 29 % of the SCF there.
3e-5 is not faster for gfn1 (more iterations). NVE at about 300 K, 0.5 fs, 1e-3 against 1e-4: the same drift in 12 pairs of 0.2 to 2.7 ps
(66, 173 and 197 atoms) and 2 pairs of 1.7 and 1.9 ps, at most 0.03 K/ps per atom apart. NVE with 1410 atoms was not run.
The first version of this section (Dec 25) named larger errors: the script had read the gradient norm in the file header as a gradient.

### FP64 iterations without an eigensolve (Dec 27, 2026)

AI-generated, machine-tested. `XTB::refineStep` in `xtb_eigen_split.cpp`, default on where the eigensolve in parts and the blocks of atom pairs are used
(AVX-512 on AMD or AVX2, molecules, no spin polarisation, from 200 basis functions); `-scf_refine_max_angle 0` switches it off.

The last FP32 solution gives all orbitals. An FP64 iteration then rotates the occupied ones, C_o in FP64, C_v in FP32:

    R = F C_o - S C_o e,   theta_ki = -(C_v^T R)_ki / (e_k - e_i),   C_o <- C_o + C_v theta - C_o U,   U + U^T = C_o^T S C_o - 1 + theta^T theta,  U upper triangular

- first order in the change of F, exact at the fixed point R = 0; only R needs FP64, and it comes from the blocks of atom pairs
- R row by row of F and S (up to four rows, two vectors of orbitals, eight strips share the packed rows): 35 -> 27 ms per step (gfn2), 57 -> 43 ms (gfn1)
- U instead of half the symmetric matrix: same space, half the work of the product
- while max|dq| is above `-scf_fp32_threshold`, R and the density are FP32 too; the SCF does not end on such a step
- W of the gradient is 2 C_o G C_o^T with the full matrix G = C_o^T F C_o
- the error of the orthonormality left by the steps is summed up; above 1e-4 x the SCF threshold C_o^T S C_o is computed
- used from max|dq| = 1e-2 on, as a step is cheaper than an FP32 eigensolve; a value of `-scf_fp32_threshold` set by the user stays the switch point
- a gap below 56 kT, fractional occupations: the former path for the rest of the SCF. An angle above 0.02: an eigensolve for this iteration
- orbital energies (HOMO, LUMO at verbosity 2 and above) cost one more reduction with eigenvalues, orbitals one full eigensolve, both only on request;
  neither changes the energy or the gradient

MD step at 1410 atoms, 8 threads, verbosity 0, two alternating runs, ms (together with the three changes of the next section):

| | before | switch at 1e-4 | 1e-3 | 1e-2 (default) | 1e-1 |
|---|---|---|---|---|---|
| gfn2 | 1532 | 1235 | 1092 | 951 | 960 |
| gfn1 | 1860 | 1652 | 1432 | 1224 | 1228 |
| largest gradient error, gfn2 / gfn1, 1e-6 Eh/A | 4.1 / 7.9 | 3.5 / 7.9 | 2.2 / 2.5 | 2.1 / 3.2 | 2.1 / 3.2 |

The gradient error is against an SCF threshold of 1e-9. On 103 (gfn2) and 104 (gfn1) small structures with the path forced the largest error does not change
(9.6e-6 and 7.1e-6). At a threshold of 1e-10 the gradients differ by at most 7.0e-10 (gfn2) and 9.1e-10 (gfn1) from the eigensolver, with up to 7 more iterations. HOMO and LUMO of two molecules are equal in all printed digits, six equal runs are bitwise equal.
NVE, 0.5 fs, 600 K start, 0.3 to 0.7 ps, two molecules x two methods x two seeds: drift of both versions between -0.18 and 0.06 mEh/ps.
The row kernel, U and the FP32 steps came after this table: gfn2 950 -> 820 ms, gfn1 1246 -> 1090 ms (four alternating runs each), gradient errors as in
the table. At 1e-10 the gradients then differ by at most 7.0e-10 (106 structures, gfn2) and 6.7e-10 Eh/A (107, gfn1), with up to 6 more iterations.
Caffeine with the path forced, 18 coordinates, 4-point differences of energies printed to 1e-8 Eh: 5.6e-7 (gfn2), 4.7e-7 Eh/A (gfn1).
Tests: ctest `xtb_fp64_refine_gfn1`, `_gfn2`.
Not tested: long NVE runs, more than 1410 atoms, more than 8 threads, optimisations with a gap that closes on the way.

### Open shell (Dec 27, 2026)

AI-generated, machine-tested. Without `-xtb.spin_polarization` an open shell has one Fock matrix and only other occupations. It now takes the blocks of atom
pairs and the eigensolve in parts as well; rotation steps: next section.
MD step, cations with one unpaired electron, 8 threads, ms, n = 1: 173 atoms gfn2 65 -> 36, gfn1 75 -> 45; 325 atoms gfn2 291 -> 96, gfn1 357 -> 138.
At an SCF threshold of 1e-9 gradients agree within 1.7e-9 Eh/A (cations with one and neutral molecules with two unpaired electrons, 103 to 107 structures each).
Not tested: MD runs, more than 325 atoms. d elements and spin polarisation keep the former path.

### Rotation steps with fractional occupations (Dec 27, 2026)

AI-generated, machine-tested, on with `-scf_refine_max_angle` > 0 (default). `refineStep()` needed doubly occupied orbitals and a gap. Now the orbitals with
occupations between 0 and 2, and up to 24 on both sides (fewer where a gap of 0.03 Eh is nearer), are *active* (`refineSplitLevels`): F among them is
diagonalised exactly in every step (FP64, 20 to 70 orbitals), their occupations follow from these energies, and they are turned by angles against the doubly
occupied and the virtual orbitals (`refineActive`). Rotations between two full or two empty orbitals are left out: they do not change the density, and
their energies lie as close as 0.005 Eh, which made the angles too large (63 refusals in 20 MD steps, none since). W takes F among all full orbitals.
Second cause of the slow open shell: the guard for a stalled FP32 phase counted iterations at max|dq| = 0.3, where the SCF of a cation oscillates, and
switched to FP64 eigensolves for the rest. It counts below 1e-2 only.
With an open shell the steps begin at max|dq| = 0.05 (closed shell 0.01); the rows of 173 atoms were measured with 0.01.

| ms per MD step, 8 threads, n = 2 | eigensolves (`-scf_refine_max_angle 0`) | rotation steps | closed shell |
|---|---|---|---|
| 173 atoms, cation, gfn2 / gfn1 | 38 / 44 | 32 / 35 | 16 / 15 |
| 173 atoms, triplet, gfn2 / gfn1 | 46 / 54 | 39 / 42 | |
| 325 atoms, cation, gfn2 / gfn1 | 95 / 124 | 62 / 69 | 34 / 38 |
| 325 atoms, triplet, gfn2 / gfn1 | 86 / 90 | 52 / 55 | |
| 1410 atoms, cation, gfn2 (n = 1) | 3839 | 2776 | 820 |

The rest of the distance to the closed shell is the number of iterations (325 atoms: 13 to 14 against 8). Checks: gradients against eigensolves at an SCF threshold of 1e-9,
cation, anion and triplet of 173, 231 and 325 atoms, both methods: at most 1.4e-9 Eh/A; neutral molecules at 800 and 1200 K 3.9e-10 Eh/A; from 1800 K on the
division is refused (too many partly occupied orbitals) and the steps are eigensolves. Caffeine cation with the path forced, 4-point differences of 0.01 A:
6.6e-7 (gfn2), 4.7e-7 Eh/A (gfn1), the rounding of the printed energies. NVE 0.5 ps, cation of 173 atoms: drift -2.9e-5 against -3.0e-5 (gfn2), -1.3e-5 against
-1.0e-5 Eh/ps (gfn1), n = 1. Tests: ctest `xtb_fp64_refine_cation_*`, `xtb_fp64_refine_triplet_*`.
Not tested: more than two unpaired electrons, metals and other systems without a gap, optimisations. d elements and spin polarisation keep the former path.

### Orbitals of the previous geometry with the rotation steps (Dec 27, 2026)

AI-generated, machine-tested, only with `-scf_carry_orbitals true` (default off). `XTB::refineCarry`: H = C^T F C and M = C^T S C of all orbitals of the last
geometry, one step of iterative eigenvector refinement, then `refineStep`; no eigensolve and no Cholesky factor. It replaces the code in `xtb_orbital_carry.cpp`
where the blocks of atom pairs exist.

| ms per MD step, two runs | 1410 atoms | 648 (water) | 325 | 173 |
|---|---|---|---|---|
| gfn2, eigensolve at every geometry (default) | 854, 833 | 92, 94 | 27, 35 | 16, 14 |
| gfn2, carried | 756, 829 | 97, 93 | 29, 31 | 14, 15 |
| gfn1, default | 1141, 1176 | 139, 141 | 35, 36 | 14, 13 |
| gfn1, carried | 1265, 1238 | 158, 162 | 36, 31 | 13, 14 |

The former carried code took about 1900 (gfn2) and 2500 ms (gfn1) per step (profile at verbosity 3, 1410 atoms). No gain over the default: the start costs 140 ms against 240 ms for the
eigensolve with the virtual orbitals, and one more iteration is needed. On a GPU, where eigensolves are dearer, the same scheme may pay.
A trap: C_v^T S C_o left at second order shifts the fixed point, as the residual contains S C_o (e - G_oo). NVE of a urea cluster drifted by -1.1 mEh/ps, which
no single-point test showed; with C_v made orthogonal once per geometry all eight runs are below 0.07 mEh/ps.

### Finer tiles, FP32 for small integrals and for the three-body term (Dec 27, 2026)

AI-generated, machine-tested. Per MD step, 1410 atoms:

- density and W: a tile leaves out its rows without a near pair in steps of one vector (8 or 16 rows): 4 ms (gfn2), 6 ms (gfn1), bitwise equal
- gfn2 dipole and quadrupole integrals of a pair are FP32 when all of them are below 1e-2 (rounding below 6e-10): Fock matrix 11.8 -> 8.7 ms,
  populations 13.0 -> 8.8 ms. `CURCUMA_FAR_INTEGRAL=0`: all in FP64
- D4 three-body term: one FP32 record per pair instead of five FP64 tables, 16 triples at a time: D4 19.5 -> 12.3 ms.
  `-xtb.fast_cpu_levers eig,ints,reduce` keeps the FP64 loop

At an SCF threshold of 1e-10 the last two change gradients by at most 9.4e-11 Eh/A (106 structures).

### Periodic cells: eigensolve in parts and three-body term in FP32 (Dec 27, 2026)

AI-generated, machine-tested. Gamma point, CPU. The eigensolve in parts (FP32 iterations, rotation steps, occupied orbitals only) had been limited to
molecules. The three-body term of D4 runs over the images of the atoms k 16 at a time (`imageTriples`, `D4Evaluator::atmImages`); there is no table
for r_jk, so its powers are computed in the kernel. `-xtb.fast_cpu_levers eig,ints,reduce` keeps the FP64 loop.

216 waters, L = 18.63 A, 8 threads, single point with gradient at `-scf_threshold 1e-10`, one run each, ms:

| | before | now |
|---|---|---|
| gfn2 total | 2182 | 1271 |
| gfn2 three-body term | 242 | 68-71 |
| gfn1 total | 2629 | 1418 |

- Gradients before and after: at most 2.1e-10 Eh/A (216 waters, caffeine in 14 and 9 A, jl22-bgal in 24 A, gfn1 and gfn2).
- Virial, water dimer in 8 and 12 A: FP32 against FP64 3.8e-10 Eh, energies of strained cells 2.7e-11 Eh (ctest `pbc_xtb_virial`). The energy is
  rounded to a few 1e-12 Eh, so a finite difference with a step of 1e-5 has to use the FP64 loop; the test does so, with its old limit.
- Equal runs are bitwise equal at a fixed thread count.
- Not tested: MD and NPT runs beyond the existing ctests, open shell with a cell, cells of more than 648 atoms.
- Native DFT-D4 keeps the FP64 loop: the DFT part takes 34 s for caffeine (`pbe-d4`, def2-SVP, 4 threads), three-body term of 24 atoms not timed.

### Periodic cells: pair blocks and vectorised image sums (Dec 27, 2026)

AI-generated, machine-tested. 216 waters, 18.65 A box, 8 threads, Ryzen 9 9950X3D, ms per MD step (n = 1 to 2):

| | gfn2 | gfn1 |
|---|---|---|
| before | 804 | 675 |
| S, H0, F, W and gradient by atom pairs with images | 610 | 359 |
| all sums over images eight at a time | 190 | 184 |

- **Image sums** (`cell_sums.h`): one atom against all atoms and their images, eight at a time: CN, repulsion, D3, D4 pairs, Klopman-Ohno
  remainder, Ewald real space, multipole matrices and gradient. Every row is summed on its own.
- **Ewald split**: the real-space sum runs over the images up to the shortest edge, not to half of it. An eighth of the k vectors is left at the
  same tolerance. `-xtb.pbc_ewald_r_cut_bohr` still wins. The devices keep the nearest image and half the edge.
- **C6 of D3 and D4** by element: the weights of atom i are contracted with the reference table once per partner element. D3 pairs 154 to 1.9 ms.
- **D4 potential in the SCF**: the sums over the images once per geometry, as without a cell (up to 8000 atoms).
- **Comparisons of vectors** (`vector_select.h`): GCC 16 takes `a < b` on 64-byte vectors apart into single comparisons inside functions with
  `target_clones`, also in the AVX-512 clone. With the sign bit of a - b the three-body kernel needs 19 instead of 88 ns per 16 triples. The kernels
  without a cell use it too; their MD step at 1410 atoms did not get measurably shorter (854 / 1161 ms, n = 1).

Checked: gradient against the old loops 2.2e-10 Eh/A (gfn2), 1.8e-10 (gfn1), energies equal to 1e-8 Eh; 8 against 3 threads 2.0e-10 Eh/A; virial against
the GPU path 3e-8 Eh; central differences of the total energy, extrapolated to step 0, three components per method, within 5e-7 Eh/A. One gfn2 component is off by 2e-5:
the atom moves across the hard 25 Bohr cutoff of the D4 three-body term, a step of 3e-7 Eh that the reference model has as well (gone with another
cutoff, the same on the GPU). Not tested: other cell shapes with this many atoms, more than 648 atoms, processors without AVX-512, spin polarisation with a cell.

### Waiting threads (Dec 27, 2026)

AI-generated, machine-tested, Linux with glibc and libgomp only. Idle OpenMP threads wait actively before they sleep, in libgomp 300000 turns. On cores that
other threads or programs need, this blocks the work. curcuma now sets `GOMP_SPINCOUNT=1000`; libgomp reads it when it is loaded, so the program
restarts itself once at the very beginning (`src/openmp_wait.cpp`, about 1 ms). A `GOMP_SPINCOUNT` or `OMP_WAIT_POLICY` of the user is kept, and programs
that curcuma starts do not see the variable. `GOMP_SPINCOUNT=300000` restores the former behaviour.

MD, ms for the whole run, Ryzen 9 9950X3D:

| | before | now |
|---|---|---|
| gfnff, 1410 atoms, 100 steps, 8 threads on 8 cores | 2544-2799 | 1061-1085 |
| the same on 8 cores with SMT (16 logical) | 1292-1353 | 1209-1237 |
| gfn2, 173 atoms, 60 steps, 8 threads on 8 cores | 993-1006 | 1023-1037 |
| gfn1, the same | 894-900 | 924-935 |
| two gfn2 runs at once, 4 threads each, on the same 4 cores, 20 steps | stopped after 15 s | 1021-1301 |

- The first row is the case of a batch system that gives a job as many cores as threads.
- 173 atoms, gfn1 and gfn2 alone: about 3 % slower. 1410 atoms, gfn2: no difference (measured with 2000).
- Fully passive waiting (0) costs a single gfn2 run about 40 %; 5000 and 20000 are slower than 1000 for a single run and for two.
- Native HF/DFT (Dec 29, 2026; caffeine, RI-JK, 8 threads, s, best of 3): hf alone 0.92 with 1000 and with 300000, 0.97 passive; b3lyp 3.22, 3.22, 3.27. Three
  hf runs at once on 8 cores with SMT (n = 1): 2.25 with 1000, 2.22 passive, stopped after 20 s with 300000. The default stays 1000.
- Not tested: other processors, GPU runs, macOS and Windows (unchanged there), start through `ld.so` (no restart, default of libgomp).
- Test programs of their own do not restart; `xtb_fp64_refine_*`, `xtb_carry_orbitals_*` and `lobpcg` get the variable from ctest.

### More than eight threads, several molecules (Dec 27, 2026)

AI-generated, machine-tested, Ryzen 9 9950X3D (two chiplets with eight cores each, 96 and 32 MB L3). With as many threads as cores the system often put two
threads on one core while another was idle. Rules for the eigensolve in parts, only where the process may use several L3 domains (`XTB::splitThreads`):

- below 600 basis functions the threads are not pinned (pinning twice per iteration costs more than it gives);
- below 1600 basis functions at most as many threads as the largest L3 domain has cores, pinned there;
- above that all threads, each on a core of its own.

The limits were set from the four structures below. `-xtb.fast_cpu_levers ints,atm,reduce` switches the rules off, `all,place` pins at every size.

ms per MD step on cores 0-15, 16 threads, two runs each:

| | before | now | 8 threads, now |
|---|---|---|---|
| 325 atoms, gfn2 | 35, 39 | 38, 35 | 34, 33 |
| 325 atoms, gfn1 | 48, 49 | 31, 31 | 30, 29 |
| 216 waters, gfn2 | 148, 143 | 98, 103 | 96, 96 |
| 216 waters, gfn1 | 190, 222 | 133, 134 | 143, 143 |

1410 atoms, 16 threads, SCF of steps 4 to 7: gfn2 661-839 to 557-656 ms, gfn1 787-1095 to 725-841 ms; with 8 threads 696-842 and 937-1098 ms.

- **8 threads:** bitwise the results of before on cores 0-7 and 0-15 (173 and 325 atoms, 216 waters). 16 threads: equal runs are bitwise equal.
- **SMT gives nothing.** 1410 atoms on cores 0-7 with their second threads, ms per step with 8, 12 and 16 threads: gfn2 815, 955, 901, gfn1 1164, 1262, 1152.
- **One to eight threads**, gfn2: 1410 atoms 4986 to about 820 ms (6 times), 173 atoms 38 to 16 ms (2.4 times).
- **Several molecules.** 173 atoms, gfn2, eight cores, steps per second of all runs together: 1 x 8 threads 57, 2 x 4 104, 4 x 2 151, 8 x 1 170. Many
  small molecules are done faster one per core.
- **Two programs on the same 16 cores**, 173 atoms, 8 threads each: 3.3 to 2.4 s, as both had been pinned to the same eight cores. Larger molecules
  still are; give such runs separate cores with `taskset`.
- GFN-FF, 1410 atoms: 16 threads are not faster than 8 (9.9 and 9.7 ms per step).
- Not tested: Intel, processors with more than two L3 domains, OpenBLAS (the rules need MKL).

### Two-stage tridiagonalisation: not built (Dec 27, 2026)

Reduction to a band and from there to tridiagonal form avoids the products limited by the memory. Measured with the AVX-512 kernels, 8 threads, FP32, ms per
solve; the lower bound has only the rank-2k updates (band 64) and the additional back-transformation of n/2 orbitals, not the QR of the panels and
not the step from band to tridiagonal form:

| n | reduction now | lower bound of two stages |
|---|---|---|
| 1296 | 7.7 | 3.0 |
| 3222 (1410 atoms) | 67 | 34 |
| 7000 | 552 | 372 |

An MD step at 1410 atoms has two full solves, so less than 66 of 820 ms could be saved; the two missing parts are expected to take most of it
(estimate, not measured). Worth another look above about 5000 basis functions.

## The eigensolve — was the wall, now threads (WP1, fixed)

Originally the per-iteration eigensolve did **not** thread (dsyevd unchanged t1→t8 at
nao=558 *and* 4028, even with `MKL_NUM_THREADS=8`). Root cause: the build linked
**`libmkl_sequential`** alongside the threaded layer (CMake's `find_package(BLAS)`
resolved to the sequential MKL; it loaded first and won), so MKL's BLAS/LAPACK was
single-threaded regardless of any setting — `MklThreadScope` was a no-op. The old
single-core note "MKL threading the eigensolve: no effect at 231 atoms" was a
build-config artifact, not a `dsyevd` limitation.

**WP1 removed the sequential MKL** (guard `find_package(BLAS/LAPACK)` linkage with
`if(NOT USE_MKL)` so only the explicit threaded `mkl_gnu_thread` links; `main.cpp` sets
`MKL_Set_Num_Threads(1)` as the global default so existing BLAS users and
molecule-level batches are unchanged, and only `MklThreadScope(eig_threads)` around
`solveEigen` bumps it). The eigensolve now threads:

| gfn2 complex/231 | t1 | t8 | speedup |
|---|---|---|---|
| dsyevd | 425 ms | 133 ms | 3.2× |
| back-transform | 63 ms | 11 ms | 5.6× |
| solve eigen (total) | 614 ms | 215 ms | 2.85× |

This is why the totals above scale 2.3–3.1× rather than the pre-WP1 1.3–1.4×. gfn1
scales best (3.07×); gfn2 is gated by the serial D4 in-SCF potential (~180 ms),
addressed by WP2. Further headroom (custom CPU divide-and-conquer eigensolver,
purification, GPU) is tracked in [SQM_THREADING_WP.md](SQM_THREADING_WP.md).

## d shells and spin polarisation (Dec 27, 2026)

AI-generated, machine-tested, one machine (Ryzen 9 9950X3D, 8 threads).

**d shells.** One d shell anywhere in the molecule switched off the blocks of atom pairs, and with them the rotation steps: also S, P, Cl, Br, I in
gfn2. The kernels of `xtb_gradient_shellpair.h` now take d shells, as six Cartesian functions with the transformation to five outside of the
loop over primitives. The s and p kernels are unchanged.

| ms per MD step (1 fs, n = 1) | build of the morning | now |
|---|---|---|
| 24 Mn complexes, 336 atoms, gfn2 / gfn1 | 696 / 497 | 100 / 165 |
| 182 atoms with Cl, gfn2 / gfn1 | 115 / 42 | 50 / 25 |
| 325 atoms, C and H only, gfn2 / gfn1 | 33 / 38 | 35 / 37 |

Single point of the 336 atoms, gfn2: gradient 155 to 5.5 ms, Fock matrix 6.7 to 0.09 ms per iteration. The Mn system is one MOR41 structure copied on a grid of 9 A.
Checks: 13 structures (Al, Si, S, Cl, I, Ti, Mn, Zn, Hg, Cs among them), both methods, against the former loops (`CURCUMA_GRAD_SHELLPAIR=0`): energies equal,
gradients within 6e-10 Eh/A at an SCF threshold of 1e-10; central differences on four molecules at most 9e-7 Eh/A (step 0.01 A, energies with 8 decimals).
Test: ctest `xtb_pair_blocks_d`. Not tested: lanthanides, NVE, more than 336 atoms.

**Noise of the rotation steps.** max|dq| does not fall below 3e-11 to 3e-10 with them; the 336 atoms did not converge at `-scf_threshold 1e-10`. When max|dq| is below 1e-7 and
has not improved ten times, the rest of the SCF uses eigensolves. No effect at the default threshold.

**Spin polarisation.** `splitSpinSolve`: both Fock matrices with the eigensolve in parts, in FP32 until max|dq| is below the switch point, instead of two LAPACK solutions in FP64.

| SCF in ms, cation | before | now |
|---|---|---|
| 173 atoms, gfn2 / gfn1 | 260 / 353 | 134 / 180 |
| 325 atoms, gfn2 / gfn1 | 1443 / 2360 | 470 / 643 |

Checks: gradients against LAPACK at 1e-9: at most 1.3e-9 Eh/A (cation, triplet, both sizes and methods); against differences 9.2e-9; test: ctest `xtb_spin_split_*`.

**Blocks of atom pairs and rotation steps with two sets of orbitals** (`xtb_spin_channels.cpp`, `solveSpinPairs`). The density of spin s is half of that of a closed shell with
2 n_s electrons in F_s. Each spin runs as such a closed shell through the existing eigensolve in parts, rotation steps and densities on atom pairs;
P, Pm and the entropy are the half sum and the half difference. The spin term of the gradient is part of W: W' = (W_a + W_b)/2 - Pm (u_a + u_b)/2.
Fewer than one electron of one spin (H atom), processors without the own products and `-scf_pseudo_diag_cpu` keep the former path.

| MD, ms per step, cation, 8 threads | before | now | without polarisation |
|---|---|---|---|
| 231 atoms, gfn2 / gfn1 | 176 / 194 | 113 / 140 | 55 / 70 |
| 325 atoms, gfn2 / gfn1 | not measured | 108 / 129 | 60 / 72 |

(two runs, before: n = 1.) Two sets of orbitals cost twice the time of one. Checks at an SCF threshold of 1e-9 against eigensolves (`CURCUMA_SPLIT_MIN_NAO=100000`): 231 and 325
atoms, cation and triplet, both methods, at most 2.2e-9 Eh/A, 1 against 8 threads 1.4e-9; O2, OH, H, a cluster with Cl (spin 2, 4) and 24 Mn complexes (gfn2, spin 2) at most 2.8e-9.
24 Mn complexes with gfn1 do not converge in 150 iterations on either path. Differences: 3.4e-7 Eh/A, all of it the error of the difference formula at one atom
(16 times larger at twice the step). ctest `xtb_spin_split_*` fails when no rotation step runs. Not tested: optimisations, NVE, more than 336 atoms.
Intel GPUs do the same: [SQM_SYCL.md](SQM_SYCL.md), "Spin polarisation". CUDA and ROCm keep two eigensolves per iteration.

## AVX2 kernels (Dec 28, 2026)

AI-generated, machine-tested. The eigensolve in parts, the rotation steps and the spin channels needed AVX-512 (on AMD); a processor with AVX2 only took the
LAPACK path. Now the kernels exist for AVX2 with FMA as well, chosen at run time (`simd_level.h`): the matrix products (the packed layout is the same, a
tile is computed in parts of 3 vectors x 4 columns), the loops of the tridiagonal reduction (`avx512_tridiagonal_kernels.h`, compiled twice, 4 instead of 8 columns
at a time) and F C / S C of the rotation steps. Everything else is shared. Single point with gradient, wall time, 8 threads, best of 2 or 3 (3000 atoms: 1),
all three on the same Ryzen 9 9950X3D:

| atoms | LAPACK (MKL), the path before on AVX2 | own, AVX2 | own, AVX-512 |
|---|---:|---:|---:|
| 231, gfn2 | 0.16 s | 0.11 s | 0.08 s |
| 648, gfn2 | 0.51 s | 0.28 s | 0.18 s |
| 1410, gfn2 / gfn1 | 6.67 / 9.18 s | 2.39 / 3.27 s | 1.50 / 2.05 s |
| 1500, gfn2 | 5.04 s | 1.89 s | 1.22 s |
| 3000, gfn2 | 37.1 s | 12.4 s | 7.9 s |

- The energies are equal to all printed digits (1e-8 Eh). The AVX-512 path is unchanged (same gradient files, same time).
- Tests: the kernel tests and the tests of the eigensolve, of the rotation steps and of spin polarisation run a second time as `*_avx2*` with `CURCUMA_SIMD=avx2`.
- **Forced with `CURCUMA_SIMD=avx2` on a processor with AVX-512; not run on one without it** (Intel Core, Zen 2, Zen 3). Intel processors: section "Intel processors: own kernels and libraries".
- LAPACK is still needed for small parts (`dpotrf`, `dtrtri`, `dlarft`, `dlaed4`, `dstedc` of the leaves). With OpenBLAS instead of MKL: next section.

## OpenBLAS instead of MKL (Dec 28, 2026)

AI-generated measurement. Two builds of the same source, `USE_MKL=ON` and `USE_MKL=OFF -DBLA_VENDOR=OpenBLAS` (OpenBLAS 0.3.34, OpenMP build, its Cooperlake
kernels; BLAS and LAPACK symbols checked with `LD_DEBUG=bindings`), Ryzen 9 9950X3D, 8 threads, runs of the two alternating, best of 1 to 3, whole program:

| calculation | MKL | OpenBLAS |
|---|---:|---:|
| gfn2, 231 / 1500 atoms, gradient | 0.08 / 1.18 s | 0.08 / 1.17 s |
| gfn2, 1500 atoms, `CURCUMA_SIMD=avx2` | 1.82 s | 1.83 s |
| gfn1, 1410 atoms, gradient | 1.99 s | 2.01 s |
| gfn2, 3000 atoms, `-large_system_mode local` | 3.78 s | 3.77 s |
| gfn2, 1500 atoms, LAPACK path (`CURCUMA_AVX512_PRODUCT=0`) | 4.78 s | 3.43 s |
| gfn1, 1410 atoms, LAPACK path | 9.03 s | 7.15 s |
| GFN-FF, 1500 atoms / 3000 atoms `cholesky` / 3000 atoms `sytrf` | 0.10 / 0.52 / 0.62 s | 0.10 / 0.49 / 0.72 s |
| hf, caffeine, gradient: exact / `-qm.ri jk` | 11.27 / 2.65 s | 11.31 / 2.40 s |
| b3lyp, caffeine, `-qm.ri jk`, gradient | 6.10 s | 5.44 s |
| ri-mp2, caffeine, def2-SVP / def2-TZVP | 1.34 / 5.30 s | 1.05 / 4.08 s |
| mp2 / ccsd, benzene | 0.57 / 11.95 s | 0.51 / 9.56 s |
| lmp2, caffeine | 12.21 s | 11.20 s |

- With the own kernels gfn1/gfn2 do not depend on the library any more. Of the rest only `sytrf` is slower with OpenBLAS (16 %).
- Energies equal to all printed digits (`local`: 1e-8 Eh). Gradients: GFN-FF 1e-12, HF/DFT 3e-12, gfn1/gfn2 2e-6, LAPACK path 2e-5 Eh/A. The last two are the
  convergence of the SCF: 1410 atoms differ by 0.9e-5 (own kernels) and 1.3 to 3.2e-5 (LAPACK path) from a run with `-scf_threshold 1e-9`, with either library.
- Three runs each of gfn2 (231 and 1500 atoms, also the LAPACK path), GFN-FF and hf with OpenBLAS: bit-identical gradient files.
- Intel processors: next section. **Not tested:** OpenBLAS with its own thread pool (pthreads).
- **Fixed: with the OpenMP build of OpenBLAS GFN-FF crashed or hung at some `-threads`** (Dec 29, 2026; 1410 atoms: 4, 6 and 7 in every run). The workers of
  `CxxThreadPool` started with the OpenMP default (all cores), the main thread with `-threads`; OpenBLAS resizes its process-wide state whenever this count changes between
  calls. Workers now start with one OpenMP thread (CxxThreadPool `c514139`; without a pool `curcuma::serialThread`): 68 of 68 runs with 1 to 16 threads pass
  (1410, 1500 and 2910 atoms). MKL was not affected.
- ctest on the OpenBLAS build without `OMP_NUM_THREADS`: GFN-FF, EEQ, ConfSearch 142, MD 43 and gfn1/gfn2 43 tests pass; of the native QM 9 of 1011 fail. They
  demand equal bits for different thread counts, the gradients differ by at most 5e-13 Eh/Bohr. Not tested: a sequential or pthread OpenBLAS, Intel processors.
- The eigensolver test program timed out when three copies ran on 16 logical cores (0.45 s alone, over 12 s, MKL and OpenBLAS alike): waiting threads of libgomp spin. The
  program curcuma limits this itself (section "Waiting threads"), test programs do not; ctest sets `OMP_WAIT_POLICY=passive` for these tests now.

## Intel processors: own kernels and libraries (Dec 29, 2026)

Measured by the operator on two machines, best of 3 runs, whole program, seconds. i9-10980XE (AVX-512, 8 threads, commit `12f8b627`): "library" was the default
there, "own" is `CURCUMA_SIMD=avx2`. Core Ultra 5 225 (no AVX-512, 6 threads on the 5.0 GHz cores, commit `3810089c`): "own" (AVX2) was the default already.

| calculation | i9, library MKL / OpenBLAS | i9, own MKL / OpenBLAS | Ultra 5, library MKL / OpenBLAS | Ultra 5, own MKL / OpenBLAS |
|---|---:|---:|---:|---:|
| gfn1, 231 atoms, gradient | 0.41 / 0.57 | 0.37 / 0.37 | 0.27 / 0.42 | 0.20 / 0.18 |
| gfn1, polymer (Ultra 5: 1410 atoms) | 14.33 / 20.31 | 9.43 / 9.31 | 13.24 / 15.57 | 7.11 / 7.11 |
| gfn2, 231 atoms, gradient | 0.44 / 0.49 | 0.36 / 0.34 | 0.24 / 0.37 | 0.19 / 0.20 |
| gfn2, polymer (Ultra 5: 1410 atoms) | 9.87 / 13.97 | 7.09 / 7.09 | 9.10 / 10.99 | 5.87 / 5.89 |

| calculation | i9, MKL / OpenBLAS | Ultra 5, MKL / OpenBLAS |
|---|---:|---:|
| gfn2, polymer, `-large_system_mode local` | 2.16 / 2.18 | 3.86 / 3.87 |
| GFN-FF, polymer, `cholesky` | 0.23 / 0.27 | 0.11 / 0.12 |
| GFN-FF, polymer, `sytrf` | 0.29 / 0.32 | 0.12 / 0.15 |
| hf, caffeine (Ultra 5: `-qm.ri jk`) | 5.57 / 5.67 | 3.35 / 3.74 |
| b3lyp, caffeine (Ultra 5: `-qm.ri jk`) | 12.98 / 13.50 | 8.59 / 8.86 |
| ri-mp2, caffeine, energy | 2.08 / 2.17 | 1.68 / 1.92 |
| ccsd, benzene | 20.36 / 20.22 | 24.44 / 24.64 |

- **The own AVX2 kernels are faster than MKL on both.** They are the default on Intel processors with AVX-512 since Dec 29, 2026 (`simd::productLevel`, also the
  eigensolver); `CURCUMA_AVX512_PRODUCT=0` restores the library. The blocks of `-large_system_mode local` keep AVX-512, as measured.
- `CURCUMA_SIMD=avx512` selects the AVX-512 kernels on Intel as well: not measured, the reason for the switch.
- MKL and OpenBLAS: energies within 4e-9 Eh (gfn1/gfn2) and 4e-12 Eh (others). Gradients of gfn1/gfn2 1e-6 to 1.7e-6 Eh/A with the own kernels, 3.3e-5 with the
  library path. Against a tightly converged run (gfn1, i9): MKL 4.0e-5, OpenBLAS 1.1e-5, own kernels 9e-6 Eh/A.
- OpenBLAS is 0 to 24 % slower than MKL outside gfn1/gfn2 on these processors, but faster on Zen 5 (section before): MKL stays the default.
- Tests there: kernel and eigensolver tests 24 of 24 on both; native QM without failure in the code (the ConfSearch command-line tests look for the program only in the source tree).
- **Not tested:** the new default itself on an Intel processor with AVX-512, AMD without AVX-512, more than 8 threads.

## One eigensolver for all methods (Dec 28, 2026)

AI-generated, machine-tested. The eigensolve in parts was a set of member functions of the native xTB class. Its general part is now
`curcuma::eig::SymmetricSolver<double|float>` (`symmetric_eigensolver.h`): matrices in, eigenvalues, orbitals and density out, no knowledge of a method.

| caller | uses |
|---|---|
| gfn1/gfn2, `xtb_eigen_split.cpp` | FP64 and FP32, F C = S C eps with L^-1, wanted orbitals only, density on atom pairs |
| `eigsolver::solveSymmetric` (`native_eigensolver.cpp`): HF/DFT, NDDO, EHT, `-eigensolver native` | FP64, A C = C eps, all orbitals, from 100 functions on; below, and without own kernels, the code before |

`solveSymmetric` alone, random symmetric matrix, FP64, Ryzen 9 9950X3D, best of 2 to 5:

| functions | 1 thread, before / now | 8 threads, before / now | 8 threads, AVX2 forced |
|---|---:|---:|---:|
| 200 | 4.2 / 2.3 ms | 2.8 / 1.1 ms | 1.1 ms |
| 400 | 18.3 / 8.5 ms | 14.4 / 2.6 ms | - |
| 800 | 112 / 45 ms | 79 / 9.0 ms | 11.6 ms |
| 1600 | 692 / 214 ms | 584 / 43 ms | 60 ms |

- Whole calculations: J/K dominates in HF/DFT (caffeine def2-TZVP with RI-JK 10.5 to 10.2 s, one run each); pm3/am1/mndo of PEO8 0.07 to 0.05 s.
- gfn1/gfn2 bit-identical to before: 8 cases (231 to 1500 atoms, AVX2, FP64 only, spin polarisation, `local`). HF/DFT, NDDO, EHT: same printed energies, HF gradients
  within 3e-13 Eh/A.
- Accuracy: reconstruction of A 5e-15 instead of 1e-12 (relative) for a spectrum with deep core levels.
- `solveSymmetric` gives the same bits for every number of threads: its sums are made in 16 fixed parts (`reduceToTridiagonal`, `DivideConquer::solve`), at most 7 % slower
  from 400 functions on. The code before did not (100 to 1500 functions); the thread tests of the QM gradients passed with it by the size of their molecules. gfn1/gfn2 keep one
  part per thread.
- `CURCUMA_EIG_TRED2=eigen|blocked|scalar` still selects the code before.
- Tests: 1011 native QM tests, 96 CPU, 43 MD, 16 on two Intel cards. Three thread tests of the native QM fail here for reasons outside this solver (TODO.md); four tests that failed
  under load pass alone.
- **Not done:** the FP64 steps without an eigensolve (`refineStep`), FP32 iterations and `local` for HF/DFT; the smaller eigensolves in `qm_ri.cpp` and `qm_scf.cpp` that call Eigen directly.
- **Not tested:** an Intel processor with AVX-512 (keeps the code before), macOS and Windows.

## Native QM: thread count of BLAS (Dec 29, 2026)

AI-generated, machine-tested. With the default `-threads 1` native HF/DFT of small molecules spent nearly all its time on starting threads, one water molecule up to 17 s;
several such processes at once stood nearly still. Two causes:

- `ScopedBlasThreads` left MKL at the OpenMP maximum (every core) when it went out of scope, instead of the value before (1, set in `main.cpp`).
- The products of small matrices then ran inside `omp parallel num_threads(1)`. MKL does not count that as parallel and opened a nested team, for which libgomp
  starts new threads in every call: 271859 teams and 1.9 million threads for the Hessian of one water molecule.

Now the guard saves and restores every counter (OpenMP, MKL global and per thread, OpenBLAS pool; ctest `blas_threads`), and the entry points of `QMEngine` (SCF and
gradient, Hessian, MP2, RI-MP2, CCSD, LMP2, double hybrids) hold BLAS and Eigen at `-threads`. Ryzen 9 9950X3D, 8 cores allowed:

| calculation | before | now |
|---|---:|---:|
| hf, analytic Hessian, H2O | 17.0 s | 0.18 s |
| the same, 7 processes at once | not finished after 25 s | 0.21 s each |
| b3lyp, `-opt`, H2O | 4.5 s | 1.9 s |
| tpss / b2plyp, gradient, H2O | 1.13 / 1.12 s | 0.29 / 0.45 s |
| hf, `-qm.ri jk`, gradient, caffeine | 32.0 s | 17.5 s |

- With `-threads 8` nothing changes (hf, b3lyp, ri-mp2, lmp2, pm3, gfn2, GFN-FF). Energies equal to all printed digits, gradients within 5e-13 Eh/A.
- Tests: 1011 native QM (7 CUDA tests skipped, two thread tests fail as before, TODO.md), 97 CPU, 43 MD, 16 on two Intel cards; the native QM suite takes 42 instead of 127 minutes.
- A build with Eigen's own products (no BLAS) has the second cause as well and is covered by the same guards; not measured. Not run: OpenBLAS with these guards, CUDA.

## Tested / not tested

- **Tested:** energy and gradient bit-identical between t1 and t8 on `complex` (gfn1
  and gfn2); native-xTB ctest suite green at the default (serial) and unchanged with
  threading; small-molecule gradient tests run via the serial size-guard path.
- **Not tested:** correctness of the auto-gate under a real oversubscribing batch
  (verified by construction/guards, not by a stress benchmark); systems > 1410 atoms;
  thread counts beyond the host core count; Windows/macOS thread behaviour.
- **Not implemented:** threading of the D4 in-SCF potential (`addDispersionPotential`,
  a separate dispersion subsystem) and of the eigensolve beyond MKL.
