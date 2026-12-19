# GFN-FF on the CPU: Phase-2 EEQ matrix in FP32 storage (`-gfnff.eeq_fp32`, Dec 15, 2026)

Claude Generated. 🤖 AI-generated, ⚙️ machine-tested on one Ryzen 9 9950X3D (16 cores, AVX-512); human review and
production testing pending. Opt-in, default false; changes results when on (class C). Off: bitwise the former code
(gate below). CPU counterpart of [GFNFF_GPU_EEQ_FP32_2026-12-15.md](GFNFF_GPU_EEQ_FP32_2026-12-15.md).

## What it does

The CPU projected PCG (default EEQ from 500 atoms) multiplies with the dense Phase-2 Coulomb matrix, stored since H5 as
upper 64-row block rows (`PackedUpperBlocks`, about 4 N^2 bytes). The matvec is bandwidth bound at 8 threads (15 ms at
12690 atoms = 43 GB/s). With the switch on the same layout holds floats only (`fdata`, about 2 N^2 bytes, no FP64 copy):

- Build: every element is formed in FP64 by the unchanged statements and rounded once when stored. The switch also
  takes the packed path below 1024 atoms (small systems reach the projected PCG only with `-gfnff.solve_method ppcg`).
- Matvec: `ppcgRowFusedF32` (same tiles, lanes and order as `ppcgRowFused`; floats widened, FP64 products and sums,
  AVX-512 form bitwise equal to its scalar form; thread-count independent). It sits outside the FP64 matvec lambda and is
  `noinline`: inlined, it slowed the FP64 path at 1 thread by 1.7 % (matvec 345.7 -> 351.6 ms, peo_12k), measured.
- Matrix-free FP64 product (`phase2FreeRowFused`): the elements from coordinates, alpha, gamma, cutoff and far field by
  the build's statements (AVX-512: distance, sqrt and 1/r vectorised and correctly rounded, erf scalar inside the exact
  far-field radius), same block rows and reduction as the stored matvec. No storage.
- Jacobi diagonal, local-inverse blocks and the H6 plausibility pass (now an own FP32 pass, 8 lanes) read the FP32 matrix.
- Direct-solver fallback after a failed projected PCG: the exact FP64 matrix is formed again (`phase2OffdiagFree`).

Variants (`CURCUMA_EEQ_FP32_VARIANT`, `CURCUMA_EEQ_FP32_RHO` default 1e-3, `CURCUMA_EEQ_FP32_MAXFREE` default 1;
measurement switches, the round logic of the CUDA solver):

| variant | CG matvec | FP64 check | stop |
|---|---|---|---|
| V1 (`1`) | FP32 | none | recursive residual <= tol (charges of the FP32 matrix) |
| V2 (`2`, `MAXFREE=0`) | FP32 | rounds end at rho x start residual, true residual matrix-free, restart | true residual <= tol |
| V3 (`3`, `MAXFREE=0`) | FP32 | as V2 with rho = 0 | true residual <= tol |
| V2m1 (default of the switch) | FP32 | V2, after one matrix-free product the next round ending at tol is accepted | recursive residual |
| V4 (`4`, measurement only) | matrix-free FP64 for every CG product (the FP32 matrix only for the preconditioner) | - | recursive residual |

Guards: rz > 0 and pAp > 0 as before; the true-residual check after a new local-inverse build uses the matrix-free FP64
product in V2/V3 (with the FP32 product every build would fail: the FP32 matrix differs by |A - A32| |q| > tol), the
FP32 product in V1 (its own system). The H6 Coulomb-ratio test runs on the FP32 matrix (no rejection in any run here).
`CURCUMA_PPCG_ITERS=1` adds a `PPCG-FP32` line per solve.

## Accuracy against FP64 (switch off), single points

Same binary, `-sp -threads 8`, n = 1 per entry; charges from `-dump_atomic_charges` (10 decimals: 1e-10 is the
resolution). caffeine, polystyrene20, ammonium (+1) and hydronium-water2 (+1, `frag_charge_model reference`) with
`-gfnff.solve_method ppcg -gfnff.eeq_ppcg_min_atoms 1` in both runs, the others on the default (auto) path. Entries:
max |dq| (e) / |dE| (Eh) / max |dG| (Eh/Bohr) / CG iterations of the Phase-2 solve (the SP solves twice, same count).
CPU tolerance: |P r| <= 1e-12 (|b| + 1) (relative, tighter than the 1e-10 absolute of the GPU).

| system (atoms) | FP64 iter | V1 | V2 | V3 | V2m1 (default) |
|---|---|---|---|---|---|
| caffeine (24) | 7 | 4.0e-8 / 2e-15 / 3.3e-9 / 7 | 0 / 2e-15 / 2.9e-14 / 7 | 0 / 3e-15 / 1.2e-14 / 10 | 0 / 2e-15 / 2.8e-13 / 7 |
| polystyrene20 (325) | 10 | 1.0e-8 / 7e-15 / 1.6e-10 / 10 | 0 / 0 / 3.0e-14 / 12 | 0 / 1e-14 / 2.7e-14 / 14 | 0 / 0 / 2.1e-14 / 11 |
| ammonium (5) | 1 | 4.3e-7 / 1e-14 / 1.2e-8 / 1 | 0 / 0 / 5.0e-15 / 2 | 0 / 0 / 5.0e-15 / 2 | 0 / 0 / 5.0e-15 / 2 |
| hydronium-water2 (10) | 5 | 9.3e-8 / 2e-15 / 3.0e-8 / 5 | 0 / 1e-15 / 1.5e-14 / 5 | 0 / 1e-15 / 1.8e-13 / 7 | 0 / 0 / 1.1e-14 / 5 |
| peo201-chain (1410) | 14 | 6.4e-8 / 5e-13 / 2.6e-9 / 14 | 1e-10 / 2e-13 / 1.0e-13 / 17 | 1e-10 / 4e-13 / 1.2e-13 / 20 | 1e-10 / 3e-14 / 2.4e-13 / 16 |
| peo201-water500 (2910) | 14 | 1.5e-7 / 7e-13 / 2.3e-8 / 14 | 1e-10 / 1e-12 / 4.4e-13 / 17 | 1e-10 / 1e-12 / 5.7e-13 / 20 | 1e-10 / 7e-13 / 5.7e-13 / 16 |
| polymer_2x (7320) | 16 | 2.2e-7 / 3e-12 / 3.6e-8 / 16 | 1e-10 / 2e-12 / 2.3e-13 / 19 | 1e-10 / 6e-12 / 2.5e-13 / 23 | 1e-10 / 2e-12 / 6.7e-13 / 17 |
| peo_12k (12690) | 19 | 1.1e-7 / 4e-12 / 1.3e-8 / 19 | 1e-10 / 2e-11 / 1.0e-13 / 22 | 1e-10 / 3e-12 / 1.6e-13 / 26 | 1e-10 / 2e-12 / 2.5e-13 / 21 |
| peo_25k (25380) | 20 | 1.5e-7 / 3e-11 / 9.5e-9 / 20 | 1e-10 / 7e-12 / 2.2e-13 / 23 | 1e-10 / 2e-11 / 1.4e-13 / 28 | 1e-10 / 2e-12 / 2.0e-13 / 22 |
| peo_50k (50760) | 24 | 1.6e-7 / 1e-11 / 1.3e-8 / 24 | 1e-10 / 2e-11 / 1.0e-13 / 27 | 1e-10 / 2e-11 / 2.5e-13 / 33 | 1e-10 / 5e-11 / 2.6e-13 / 26 |

|dE| <= 5.2e-11 Eh (<= 1.1e-15 Eh/atom) in every case, V1 included (the energy is stationary in q). Matrix-free FP64
products per solve: V2 4-5, V3 2-3, V2m1 1 (plus 1 for the true-residual check after a new local-inverse build, all
variants 2/3). V1 gives the charges of the rounded matrix; its gradient error (up to 3.6e-8 Eh/Bohr) is first order in
that charge error. V4 (n = 1 each; caffeine, ammonium, hydronium-water2, peo201-water500, peo_12k): max |dq| <= 1e-10,
max |dG| <= 7.3e-16 Eh/Bohr, |dE| <= 1.1e-13 Eh, the FP64 iteration counts.

Finite differences of the fully assembled surface (`-dump_gradient` against central differences of `-sp` energies,
8 threads; the 2-point stencil cannot see FP32 errors, see the GPU document): 4-point stencil (h, 2h; h = 5e-4 A),
atoms drawn at random (seed 7), n = 1 per entry, max |FD - analytic| (Eh/Bohr):

| system | FP64 | V1 | V2m1 | V3 | V4 |
|---|---|---|---|---|---|
| caffeine, 8 atoms (ppcg forced) | 8.4e-11 | 3.3e-9 | 8.3e-11 | 8.2e-11 | 8.3e-11 |
| peo201-water500, 4 atoms: max (median) | 1.3e-8 (9.4e-10) | 1.8e-8 (2.4e-9) | 1.1e-8 (6.7e-10) | 1.3e-8 (8.3e-10) | 1.3e-8 (9.4e-10) |

V1 is visible to the 4-point FD (40x on caffeine); V2m1, V3 and V4 are not distinguishable from FP64.

Delta E between two structures (`-sp`, 8 threads, n = 1 per mode), difference to the FP64 Delta E: aaa-bglc conf76 /
conf96 (117 atoms, ppcg forced, Delta E -1.3221 kcal/mol) V1 -2.7e-11, V2m1 -3.6e-11, V4 -6.7e-11 kcal/mol; aaa-host
rmsd-a / rmsd-b (90, forced, -0.5833) -1.1e-11 / +1.5e-9 / -6.7e-12; trisaccharide gfn2-opt / gfnff-opt (66, forced,
-17.1728) <= 3.4e-12 in all modes; peo201x2-water1500 gfn2-relaxed / gfnff-min (7320 atoms, auto path; Delta E
+3030.7 kcal/mol: same atoms in the same order, the GFN2-relaxed geometry lies 4.8 Eh below the "gfnff-min" file in
GFN-FF; not a conformer pair, cause not examined)
+3.0e-9 / +8.6e-10 / -1.0e-9 kcal/mol. No conformer pair of the PEO size class exists in `test_cases/structures`.

Radius of gyration of peo201-chain (1410 atoms, one chain, auto path) after MD (CSVR 300 K, 3000 steps of 1 fs, frames
every 10 fs, mean over the second half), seeds 42 / 43 (n = 2, a conjecture): FP64 13.7105 / 13.7202 A (std 0.090 /
0.026), V1 13.7073 / 13.7249, V2m1 13.7105 / 13.7202 (equal to FP64 to 4 decimals, also the last frame to 1e-4 A:
the trajectories had not diverged within 3 ps). V1 moves Rg by 3e-3 to 5e-3 A, below the frame standard deviation.

## NVE MD

`-md -md.thermostat none -md.temperature 300 -md.time_step 1`, 8 threads, seeds 42 and 43 (n = 2 per mode, a conjecture),
observables from `<name>.md.csv` (every 10 steps): drift = slope of E_tot after the first 10 %; Epot mean and standard
deviation over the second half.

| system, steps | mode | drift (Eh/ps) 42 / 43 | Epot mean (Eh) 42 / 43 | Epot std (Eh) 42 / 43 | CG iter. (median) |
|---|---|---|---|---|---|
| caffeine, 20000 (ppcg forced) | FP64 | 3.9e-7 / -6.1e-7 | -4.659977 / -4.658877 | 0.0022 / 0.0030 | 7 |
| | V1 | -8.5e-8 / -8.0e-7 | -4.659342 / -4.658866 | 0.0024 / 0.0030 | 7 |
| | V2m1 | 3.6e-7 / -2.5e-7 | -4.659989 / -4.659050 | 0.0022 / 0.0029 | 7 |
| peo_12k, 5000 | FP64 | -6.6e-4 / -5.8e-4 | -1852.5823 / -1852.5908 | 0.097 / 0.115 | 22 |
| | V2m1 | -6.8e-4 / -5.2e-4 | -1852.5786 / -1852.5801 | 0.106 / 0.117 | 24 |

Within these two seeds V1 and V2m1 do not differ from FP64 by more than the seed-to-seed spread: peo_12k Epot means span
0.012 Eh over the 4 runs (std 0.10-0.12 Eh), E_tot rises by 0.13-0.14 Eh in every run (unrelaxed start, as on the GPU),
drifts -5.2e-4 to -6.8e-4 Eh/ps; no non-converged solve. V1 at peo_12k was not run (wall time; covered by caffeine
here and by the GPU runs). Not checked: longer runs, thermostats, other systems.

## Speed and memory

`-md -md.thermostat none`, verbosity 3, step = median of the GFNFFPROF totals from call 2 on (MD steps 2..6), 5 runs
at 7320 and 12690 atoms (range <= 9 %), 1 run of 3 steps at 25380 and 50760 atoms; same binary for all modes.
Memory: VmRSS/VmHWM of the `GFNFFMEM process` line (after set-up; at 25k/50k equal within 2 % to the last /proc sample).

| atoms, threads | FP64 | V1 | V2m1 | V4 (measurement) |
|---|---:|---:|---:|---:|
| 7320, 8 T: step / PPCG (ms) | 162.8 / 73.1 | 111.7 / 31.3 | 112.7 / 34.0 | 129.7 / 48.6 |
| 7320, 1 T | 451.7 / 102.5 | 410.5 / 71.2 | 434.6 / 91.6 | 623.5 / 283.7 |
| 12690, 8 T | 500.9 / 273.3 | 346.8 / 135.2 | 370.4 / 155.0 | 355.7 / 142.3 |
| 12690, 1 T | 1441.7 / 353.8 | 1287.1 / 230.4 | 1358.6 / 301.1 | 2019.1 / 960.0 |
| 25380, 8 T (n = 1) | 1845.3 / 1168.5 | 1245.3 / 614.8 | 1306.5 / 675.4 | 1185.1 / 551.7 |
| 50760, 8 T (n = 1) | 7633.8 / 5390.9 | 4779.6 / 2819.5 | 5021.6 / 3057.7 | 4571.9 / 2603.0 |

| atoms | VmRSS FP64 -> FP32 (MB) | VmHWM FP64 -> FP32 (MB) | Phase-2 matrix FP64 -> FP32 (MB) |
|---|---|---|---|
| 7320 | 639 -> 537 | 1078 -> 976 | 206 -> 103 |
| 12690 | 2000 -> 1694 | 2592 -> 2282 | 618 -> 309 |
| 25380 | 5912 -> 4677 | 10054 -> 8825 | 2472 -> 1236 (from N2eq 0.503) |
| 50760 | 16153 -> 11227 | 39890 -> 34968 | 9843 -> 4921 |

V2m1 at 8 threads: -31 % (7k), -26 % (12k), -29 % (25k), -34 % (50k) step time; at 1 thread -4 % / -6 %. The matrix-free
FP64 product costs about 7 ms at 12690 atoms and 110 ms at 50760 atoms (8 threads; the stored FP64 matvec 15 ms /
about 215 ms), at 1 thread about 45 ms at 12690 atoms. V4 shows that at 8 threads a CG on matrix-free FP64 products
is as fast as the FP32 matrix from 12k atoms on (bit-close to FP64 charges), but 40-50 % slower than FP64 at 1 thread.
The set-up peak (VmHWM) is the Phase-1 dense matrix (E4); the switch lowers it only by the Phase-2 half that coexists.

100k atoms (estimate from N^2 scaling, not run): the Phase-2 packed matrix is 0.503 x 8 N^2 B = 38450 MB in FP64 at
100110 atoms (N2eq 0.503 as measured at 12k and 50k), 19225 MB in FP32. Measured FP64 steady state 51.5 GB -> about
32 GB with the switch; at 50k VmRSS and VmHWM both fell by exactly the saving (4922 MB), so the whole Phase-2 matrix
coexists with the set-up peak there; the same at 100k would lower the 154 GB peak (Phase-1 dense matrix,
8 (N+nfrag)^2 B = 80 GB, plus everything else) to about 135 GB.

## Phase-1 matrix in FP32 (E4, experiment only, not implemented)

The Phase-1 EEQ (topological distances) gives the topology charges that set the CN- and charge-dependent bond, angle,
torsion and repulsion parameters. Experiment (patch not committed: `/m2scratch/conrad/Projekte/2026/GFNFF-Speed/cpu_work/e4_experiment.diff`): the N x N block of the
Phase-1 matrix rounded to FP32 before the solve (`CURCUMA_EEQ_FP32_PHASE1=1`) = the accuracy of FP32 storage without
any correction (a matrix-free FP64 product would need the topological distance rows, i.e. a Dijkstra pass per
product); parameter lists dumped before they enter the workspace. 12 systems, n = 1 each, Phase 2 in FP64:

- Topology (hybridisation, fragments, rings, pi atoms, aromaticity, qfrag) and every index list (bonds, angles, torsions,
  extra torsions, inversions, bonded repulsion) identical in all 12 (caffeine, ammonium +1, peo201-chain,
  peo201-water500, polystyrene20, hydronium-water2 +1, pdmaema-cl2, trisaccharide, aaa-host, polymer_2x, peo_12k, peo_25k).
- Topology charges: max |dq| 5e-9 to 7e-8 e; parameter values: max relative change 2.6e-7 (inversions), 4e-8
  (torsions), <= 1e-7 (angles, bonds); repulsion unchanged.
- Energy: |dE| 4e-10 to 2.4e-6 Eh, growing with size (peo_12k 1.2e-6, peo_25k 2.4e-6 Eh, i.e. ~1e-10 Eh/atom, a
  systematic shift of the parameters, about 1e5 x the Phase-2 FP32 energy error of <= 5.2e-11 Eh); max |dG| <= 2.0e-9 Eh/Bohr; final charges
  <= 1.7e-8 e.
- Memory (25380 atoms, `CURCUMA_GFNFF_MEMCP=1`, n = 1): the set-up peak is the second topology pass, resident 3.8 GB
  (with the switch) plus the full Phase-1 matrix 8 (N+nfrag)^2 B = 5.0 GB -> VmHWM 8.8 GB. FP32 packed Phase-1 storage
  (about 2 N^2 B = 1.3 GB) would put the peak near 5.1 GB; estimates: 50760 atoms 35.0 -> about 19.5 GB, 100110
  atoms about 135 -> about 75 GB (Phase-1 matrix 80 GB -> 20 GB).
- Effort (not done): the Phase-1 build (`calculateTopologyCharges`, OpenMP over Dijkstra rows, writes both
  triangles) would write each row's upper part into a float `PackedUpperBlocks`; `dispatchSolve` would get
  `m_ppcg_packed` for Phase 1 (only when the projected PCG is resolved; direct solvers and their fallback need the full
  FP64 matrix, i.e. a second Dijkstra build); no local inverse in Phase 1 (Jacobi), no FP64 correction: V1 accuracy as
  measured above. About 150-200 lines plus gates; the energy shift of ~1e-10 Eh/atom is the price.

## Other FP32 candidates (E5, measurement only, nothing changed)

`CURCUMA_GFNFF_PHASE=1`, verbosity 2, 8 threads, FP64, MD 4 steps, median of calls 3-4 (n = 1 run each); term values are
CPU sums over the 8 partitions (wall about sum / 8 for a balanced split), cn/eeq are wall times; matrix build from E3.

| term | 12690 atoms | 50760 atoms | data per step | bound by |
|---|---|---|---|---|
| Coulomb pairs (`calcCoulombImpl`, implicit N^2/2) | 366.5 ms CPU (~46 wall) | 5870 ms CPU (~734 wall) | per-atom arrays only (no list) | scalar arithmetic: 23 cycles/pair |
| D4 dispersion (compact list) | 322.6 CPU (~40 wall) | 1676 CPU (~210 wall) | 38.75 M pairs x 16 B = 620 MB (12k) | 15.5 GB/s of 43: not bandwidth |
| non-bonded repulsion | 40.8 CPU (~5 wall) | 170 CPU (~21 wall) | 4.0 M x 32 B = 128 MB (12k) | ~25 GB/s |
| CN | 29.1 wall | 256.4 wall | - | grows 8.8x for 4x atoms |
| Phase-2 matrix build | 30 (FP32 store: 27) | 448 (402) | 618 / 9843 MB written | sqrt, division, erf |
| whole step | 473 | 7451 | | |

Micro-prototype (`pairbench`, scratch only: far-field Coulomb energy + gradient over all pairs, OpenMP simd, random
charges): FP64 pair term 42.0 ms (1 T) / 5.6 ms (8 T) at 12690 atoms, 728.9 / 95.4 ms at 50760; FP32 pair term with FP64
accumulation 47.3 / 6.2 and 768.9 / 101.5 ms, i.e. 6-13 % slower (conversions, gradient scatter), max |dG| 2.9e-7 to
6.7e-7 against max |G| 0.1 (relative 3e-6 to 7e-6).

Estimates (assumptions stated, not measured in the production code):
- Coulomb: FP32 gains nothing (prototype). The same loop in vectorised FP64 needs 0.52 ns/pair (prototype, far field
  only, no erf branch) against 4.6 ns/pair now: up to ~8x on this term, ~40 ms at 12k and ~650 ms at 50k per step
  (13 % of the V2m1 step there). Assumption: the near-field erf pairs (a few hundred per atom) stay scalar.
- D4: not bandwidth bound, indices are int already; FP32 pair arithmetic would at most halve the vector part of a
  gather-dominated loop: estimated < 10 ms at 12k, < 50 ms at 50k; not worth a class-C change.
- Repulsion: FP32 for alpha/repab/r_cut cuts the record from 32 to 20 B: at most ~2 ms at 12k.
- CN: quadratic growth suggests an all-pair loop; a cell list (as `d4_cn_cell_list` for the D4 CN) is the lever, not FP32.
- Phase-2 build: rounding the arithmetic itself to FP32 would change the elements beyond the single rounding; the store
  is already halved by the switch (-10 % build time).

## Recommendation (proposal, the operator decides)

- Keep `-gfnff.eeq_fp32` (V2m1) as an option now. Numbers: step time -26 to -34 % at 8 threads (7k-50k atoms, n = 5
  at 7k/12k, n = 1 above), -4 to -6 % at 1 thread; Phase-2 matrix memory halved (50k: VmRSS 16.2 -> 11.2 GB, VmHWM
  39.9 -> 35.0 GB); charges within 1e-10 e and gradients within 6.7e-13 Eh/Bohr of FP64 (10 systems, n = 1 each), 4-point
  FD equal to FP64, Delta E within 1.5e-9 kcal/mol, Rg equal over 3 ps, NVE observables (peo_12k 5000 steps, caffeine 20000) within the seed spread (n = 2).
- As the default for the projected-PCG path: only after human review and longer MD with thermostats (not run here);
  the gain is a bandwidth gain, so it is largest at many threads and large N and nearly gone at 1 thread.
- V1: not recommended (gradient up to 3.6e-8 Eh/Bohr off, visible to the 4-point FD), although 1-6 % faster than V2m1.
- V4 deserves its own work package: a CG on matrix-free FP64 products is as fast as the FP32 matrix at 8 threads from
  12k atoms on and gives FP64 results (|dG| <= 7e-16 Eh/Bohr); if the preconditioner blocks and the plausibility pass were
  formed on the fly too, the Phase-2 matrix (50k: 9.8 GB FP64) would vanish. Price: 40-50 % slower than FP64 at 1 thread;
  class B (not bitwise to the stored FP64 path).
- Phase-1 FP32 (E4): not as a default (systematic energy shift ~1e-10 Eh/atom through the parameters, topology kept);
  worth building only if the 100k set-up peak (estimate 135 GB with the switch) is the blocker (estimate -> 75 GB).
- E5: no FP32 pair terms; a vectorised FP64 far-field Coulomb loop is the next lever (estimate ~8x on that term).

## Tested, not tested, not implemented

- Tested: one Ryzen 9 9950X3D, 1 and 8 threads, AVX-512 build (`-march=native`); single points of the 10 systems above,
  MD timing runs (NVE, no cell); default `localinv` preconditioner. Direct-solver fallback: peo201-water500 with
  `-gfnff.eeq_ppcg_max_iter 2` (every projected PCG fails, Schur-Cholesky on the re-formed FP64 matrix), V2m1 and V1
  against FP64: |dE| 1.1e-13 Eh, max |dG| 1.1e-15 Eh/Bohr (n = 1).
- Switch off, gate against the reference binary (a8a2bcc9): energy/gradient md5 of caffeine, ammonium (+1), peo201-chain,
  peo201-water500, polystyrene20, hydronium-water2 (+1), pdmaema-cl2, caffeine simplified PBO, polystyrene react, and
  5-step MD trajectories/Epot of the same 9: identical; peo_12k and polymer_2x SP gradient md5 identical; step time at
  1 thread equal (7320 atoms: 451.6-454.1 vs 451.6-452.5 ms, n = 2 x 2); CUDA (-gpu cuda -gpu_strict true, plugin ABI 38)
  SP/MD md5 of 5 structures identical to the reference; ctest -R "gfnff|structinv|gradient|method_catalog|param":
  386 of 386.
- Not tested: AVX2-only and non-x86 builds (scalar forms of the kernels, not run), periodic cells (the Ewald EEQ does not
  use this path), implicit solvent (reaction field: packed path off, the switch has no effect), the matrix cache
  (`eeq_matrix_rebuild_eps_bohr`, packed path off), Jacobi preconditioner alone, charge groups, thermostats in the NVE checks, MD longer than 20 ps (caffeine) or 5 ps (peo_12k), `-gpu cuda` together with the switch (the host Phase-2 solve of the GPU set-up would use it; not run).
- Not implemented: FP32 Phase-1 matrix (E4: accuracy measured, storage not built), a matrix-free path without any stored matrix (V4 still builds the FP32
  matrix for the preconditioner and the plausibility pass; since C2-2 the separate switch `-gfnff.eeq_matrix_free`
  does this: [GFNFF_CPU_COULOMB_SIMD_MATRIX_FREE_2026-12-15.md](GFNFF_CPU_COULOMB_SIMD_MATRIX_FREE_2026-12-15.md)).
- 🤖 AI-generated, ⚙️ machine-tested only; human production testing pending.
