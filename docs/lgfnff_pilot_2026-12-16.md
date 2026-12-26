# lgfnff phase 0: cost model and cutoff pilot (Dec 16, 2026)

Status: 🤖 AI-generated measurements (Claude), ⚙️ machine-run on one Ryzen 9 9950X3D, n = 1 per point unless stated.
No production code: the main tree is unchanged; the pilot kernel forms live on the local branch `lgfnff-pilot`
(worktree under /m2scratch/conrad/Projekte/2026/GFNFF-Speed/lgfnff_worktree, commit 69867faf, not pushed).
Raw data: /m2scratch/conrad/Projekte/2026/GFNFF-Speed/lgfnff_work/ (L0A/, sp_table.txt, sp_table2.txt, nve/).
Design built on these numbers: [LGFNFF_DESIGN_2026-12-16.md](LGFNFF_DESIGN_2026-12-16.md).

## L0-A: cost per phase

Binary: release build of ecf89a4a. PEO inputs peo_{12,25,50,100}k (12690 / 25380 / 50760 / 100110 atoms), 8 threads.
Step phases: `GFNFFPROF` of `-md` (3 steps, median of calls 2-4, n = 3 calls of one run per size). Set-up phases:
`-sp` with `CURCUMA_GFNFF_PROFILE=1` (summed over both q-loop passes, n = 1 per size). Exponent = log-log slope
12k -> 100k (in brackets 50k -> 100k).

| Phase (ms) | 12k | 25k | 50k | 100k | exponent | linear? | cause of the N^2 work |
|---|---:|---:|---:|---:|---:|---|---|
| step total (default) | 480 | 1727 | 7121 | 28995 | 1.99 (2.07) | no | EEQ Phase 2 |
| step total (`eeq_matrix_free`) | 303 | 1009 | 3827 | 14579 | 1.88 (1.97) | no | EEQ Phase 2 |
| EEQ Phase 2, ppcg matvec | 265 | 1140 | 5267 | 22189 | 2.14 | no | dense A (no cutoff, `eeq_solver.cpp` packed/matrix-free product), 18-24 iterations |
| EEQ Phase 2, matrix build | 29 | 114 | 449 | 1784 | 1.99 | no | all pairs (`calculateFinalCharges`, tile build) |
| EEQ plausibility check | 19 | 66 | 350 | 1889 | 2.23 | no | dense residual |
| EEQ precond (localinv apply) | 3.2 | 6.3 | 15 | 34 | 1.15 | ~yes | local blocks (10 Bohr) |
| CN (per step) | 34 | 83 | 255 | 845 | 1.55 (1.76) | no | neighbour scan over all pairs without a cell (`cn_calculator.cpp`, no cell list without a cell) |
| D4 Gaussian weights | 8.6 | 17 | 34 | 68 | 1.00 | yes | - |
| workspace (wall) | 109 | 287 | 725 | 2110 | 1.43 (1.57) | no | Coulomb |
| Coulomb pairs (thread sum) | 161 | 643 | 2586 | 10156 | 2.01 | no | implicit all-pairs loop, no cutoff |
| D4 dispersion (thread sum) | 320 | 870 | 1665 | 3683 | 1.18 | ~yes | list radius 50 Bohr: already local at these sizes |
| non-bonded repulsion (thread sum) | 41 | 90 | 171 | 356 | 1.05 | yes | cell list from 800 atoms |
| workspace post (CN chain rule, self) | 35 | 70 | 139 | 272 | 0.99 | yes | - |
| set-up total | 3211 | 11797 | 47561 | 192164 | 1.98 | no | Phase-1 and Phase-2 EEQ |
| set-up EEQ Phase 1 | 1433 | 5822 | 24495 | 100835 | 2.06 | no | dense topological matrix, one Dijkstra per row (`eeq_solver.cpp` `calculateTopologyCharges`) |
| set-up EEQ Phase 2 (topology) | 804 | 3126 | 14074 | 60621 | 2.09 | no | same as per step |
| set-up bond list | 82 | 294 | 1181 | 4645 | 1.95 | no | all-pairs distance test (`gfnff_method.cpp` bond detection) |
| set-up metallic character | 180 | 592 | 2140 | 7927 | 1.83 | no | inside the neighbour-list set (`computeMetallicCharacter`) |
| set-up topology CN (40 Bohr) | 87 | 240 | 656 | 2112 | 1.54 | no | full scan |
| set-up torsions | 213 | 689 | 2422 | 8810 | 1.80 | no | cause not located (the loops over bonds are local) |
| set-up angles | 57 | 149 | 389 | 1161 | 1.46 | no | not located |
| set-up D4 pair list | 144 | 456 | 1347 | 4338 | 1.65 | no | build is an all-pairs scan, twice (count and fill) |
| set-up repulsion pairs, HB/XB, bonds, rings, Hueckel | <= 520 | | | | ~1.0 | yes | cell lists from 800 atoms |

Memory (VmHWM / steady RSS of the MD run, MB): default 2099 / 2075, 6141 / 6058, 16713 / 16339, 52828 / 51634
(steady exponent 1.56); `eeq_matrix_free` 750 / 1458 (the 2-s HWM poll missed most of this 4-s run),
3668 / 3598, 10377 / 6485, 39848 / 13392 (steady exponent 1.07). With `eeq_matrix_free` the steady memory is already
O(N); the D4 pair list (460 M pairs at 100k, about 4600 per atom at 50 Bohr) is most of it. The peak stays N^2: the
packed Phase-1 matrix (38 GB at 100k).

## L0-B: which cutoffs act today (CPU, no cell)

Code audit of ecf89a4a (file:line in the audit, summarised): CN 10 Bohr (`cn_cutoff_bohr`), all-pairs scan without a
cell; topology CN 40 Bohr hardcoded; dCN on the CPU uses the 10-Bohr CN list (the 40-Bohr / `max(...)` dCN radius
only acts with `cn_cutoff_bohr 0`); CUDA dCN list 2.5 (rcov_i + rcov_j) + skin. D4: build 60 / evaluation 50 Bohr
by default (`dispersion_cutoff_bohr 0` means these, not "all pairs" as its help text says). Repulsion 20 Bohr
hardcoded (cell list + 2 Bohr skin from 800 atoms; below 800 atoms an unfiltered N^2 list). HB search 15.8 / 21.2
Bohr (hb_accuracy 0.1), HB energy cut 50 (never reached), XB 20. Coulomb: no cutoff (implicit all pairs);
`coulomb_r_cut` cuts the pair energy only; `eeq_distance_cutoff` cuts the explicit pair list at every N but the
Phase-2 matrix only for N > 200 (CPU and GPU). Phase 1: Dijkstra stops at a 12 Angstrom path; every unreached pair
(other fragment or farther along the bonds) gets the fixed distance 1.175 * 13 Angstrom = 28.9 Bohr, so the
inter-fragment block is NOT zero.

Inconsistencies found: (1) `eeq_distance_cutoff` alone with N <= 200: energy cut, charges from the full matrix
(gradient not dE/dx); (2) `coulomb_r_cut` alone: energy cut, matrix full (same defect at every N); (3) both set:
`coulomb_r_cut` is ignored; (4) `eeq_distance_cutoff_auto` cuts only the solver, the energy stays full, the GPU
ignores the auto value; (5) dCN radius `max(40, eeq, disp)` is dead with the default CN list; (6) help text of
`dispersion_cutoff_bohr` wrong, values above 50/60 have no effect; (7) `dispersion_cutoff_bohr <= 50`: skin 0, the
list is rebuilt (all pairs) every call; (8) three CN radii for one quantity (40 / 10 / GPU 2.5 rcov); (9) CN list
without a cell is N^2 although a cell list exists; (10) possible race in CN mode 1 (`neighbors[j].push_back` inside
`omp parallel for`, cn_calculator.cpp:419-433, not checked whether it runs threaded); (11) below 800 atoms repulsion,
HB/XB and cutoff-Coulomb lists are N^2; (12) an EEQ cutoff today saves nothing: the matrix stays dense, zeros are
multiplied, and the cutoff disables the far-field SIMD path; (13) the HB energy cut is the search radius at the
last re-detection (a step between refreshes); (14) the ff_methods CLAUDE.md statement "Phase-1 zero between
fragments" is wrong (28.9 Bohr, see above).

## L0-B: pilot of the Coulomb/EEQ kernel

One pair kernel V(r) used by the Phase-2 matrix (dense, packed, matrix-free, `buildCorrectedEEQMatrix`) and by the
pair Coulomb energy and gradient, any N; a self term enters the EEQ diagonal (-2c) and the energy (-c q^2).
Forms (g(r) = erf(gamma r)/r, rc the cutoff):

- `hard`: V = g for r < rc, 0 beyond (consistent at every N, unlike `eeq_distance_cutoff` today).
- `sf` (shifted force): V = g(r) - g(rc) - g'(rc)(r - rc); no self term.
- `sfneu`: `sf` plus the self term c = (g(rc) - g'(rc) rc)/2 (= 1/rc), which cancels the constant -2/rc that `sf`
  adds to every pair inside rc for a neutral set. (The Fennell-Gezelter DSF self term g(rc)/2 cancels only half.)
- `dsf01`: `sfneu` on g = (erf(gamma r) - erf(a r))/r, a = 0.1 / Bohr, self term + a/sqrt(pi).
- `fsw<rc>_<ron>`: force switch: exact kernel below r_on plus a constant D, force -S(r)/r^2 with a quintic step S
  in [r_on, rc] (1/r part, erf saturated), self term c = -D/2 cancelling D.

Reference: the pilot binary without the switch (energies bitwise those of ecf89a4a; gradients differ in the last bit,
<= 1.4e-16 Eh/Angstrom, CPU-only build). FD gate (central, h = 5e-4 Angstrom, 30 components, n = 1 structure each):
peo201-chain ref / sfneu15 / hard15 / dsf15 all 1.6e-6 Eh/Angstrom; peo201-water500 ref / fsw20_14 5.5e-7 / 5.5e-7.
The FD residual is that of the reference, the forms add none measurable. Fragment net charges stay integer to
<= 3.1e-8 e (charge files have 10 decimals) in every run.

Single points (12 structures, n = 1 geometry each; dE per atom in Eh, max|dG| in Eh/Angstrom, max|dq| in e):

| system (atoms) | form | dE/atom | max abs dG | max abs dq |
|---|---|---:|---:|---:|
| water216 box (648) | hard20 / hard30 / hard40 | 9.5e-4 / 5.7e-3 / -5.7e-5 | 0.21 / 0.10 / 0.042 | 0.46 / 0.51 / 0.14 |
| | sf20 / sf30 | 7.2e-3 / 5.3e-3 | 0.053 / 0.040 | 0.18 / 0.13 |
| | sfneu15 / 20 / 30 / 40 / 60 | -6.9e-4 / -3.7e-4 / -1.6e-4 / -8.9e-5 / -3.9e-5 | 4.8e-3 / 2.6e-3 / 1.2e-3 / 6.0e-4 / 2.6e-4 | 0.022 / 0.012 / 5.3e-3 / 2.7e-3 / 1.2e-3 |
| | dsf01 20 / 30 / 60 | -8.5e-5 / -6.7e-5 / -6.7e-5 | 3.5e-3 / 3.3e-3 / 3.3e-3 | 0.010 / 9.5e-3 / 9.5e-3 |
| | fsw20_14 / fsw30_24 / fsw30_15 / fsw40_34 | 1.7e-5 / 6.5e-6 / -6.4e-6 / 5.3e-6 | 3.3e-3 / 1.5e-3 / 8.7e-4 / 6.3e-4 | 9.2e-3 / 4.4e-3 / 2.5e-3 / 2.0e-3 |
| peo201-water500 (2910) | hard30 | -2.1e-3 | 0.16 | 0.49 |
| | sfneu20 / 30 / 60 | -2.3e-4 / -1.0e-4 / -2.5e-5 | 2.1e-3 / 1.0e-3 / 2.8e-4 | 0.015 / 7.8e-3 / 2.0e-3 |
| | fsw20_14 / fsw30_15 / fsw40_34 | -7.7e-6 / -3.1e-6 / -9.8e-7 | 2.2e-3 / 9.6e-4 / 7.9e-4 | 0.013 / 5.3e-3 / 3.4e-3 |
| peo201-chain (1410) | sfneu20 / 30 | -9.1e-5 / -4.1e-5 | 5.0e-4 / 3.0e-4 | 8.7e-3 / 4.7e-3 |
| | fsw20_14 / fsw30_15 | -1.3e-5 / -6.1e-6 | 1.2e-3 / 3.2e-4 | 0.011 / 3.4e-3 |
| polymer_2x (7320) | hard30 | -2.4e-3 | 0.26 | 0.58 |
| | sfneu20 / 30 | -2.5e-4 / -1.1e-4 | 2.6e-3 / 1.5e-3 | 0.015 / 8.5e-3 |
| | fsw20_14 / fsw30_15 | -5.7e-6 / -2.3e-6 | 2.9e-3 / 9.2e-4 | 0.014 / 6.3e-3 |
| peo_12k (12690) | sfneu20 / 30 | -7.3e-5 / -3.3e-5 | 1.0e-3 / 4.3e-4 | 0.010 / 6.2e-3 |
| | fsw20_14 / fsw30_15 | -6.1e-6 / -2.2e-6 | 1.6e-3 / 4.5e-4 | 0.010 / 5.7e-3 |
| caffeine (24) | sfneu20 / fsw20_14 | -1.1e-4 / 4.6e-12 | 5.4e-4 / 7.5e-9 | 6.9e-3 / 2.6e-9 |

Conformer and structure pairs, ddE = (E_a - E_b)_form - (E_a - E_b)_ref in kcal/mol (n = 1 pair each; reference
dE_ab: aaa-bglc conf76/96 1.322, aaa-host a/b 0.583, trisaccharide gfnff-opt/gfn2-opt -17.173):

| form | bglc 76/96 | host a/b | trisaccharide |
|---|---:|---:|---:|
| hard20 | -2.04 | -0.25 | -1.93 |
| sf20 | -0.055 | -0.091 | -2.56 |
| sfneu15 / 20 / 30 / 60 | -0.008 / +0.001 / -0.000 / -0.000 | -0.013 / -0.008 / +0.001 / +0.000 | -0.029 / +0.049 / +0.026 / +0.006 |
| dsf01 20 / 30 | -0.019 / -0.019 | +0.002 / +0.003 | -0.110 / -0.113 |
| fsw15_9 / 20_14 / 30_15 / 30_24 | +0.085 / +0.010 / +0.001 / -0.003 | +0.020 / -0.031 / +0.014 / +0.001 | -0.65 / +0.15 / -0.030 / -0.067 |

NVE (1000 steps x 0.5 fs, no thermostat, start 300 K from the unrelaxed input, seeds 42/43; slope of Etot over the
second half in Eh/ps, n = 2 seeds each):

| system | ref | sfneu20 | sfneu30 | dsf01_20 | fsw20_14 | fsw30_15 | hard30 |
|---|---|---|---|---|---|---|---|
| peo201-water500 | -1.25e-3 / -1.04e-3 | -1.34e-3 / -0.91e-3 | -1.48e-3 / -1.12e-3 | -1.39e-3 / -0.91e-3 | - | -1.36e-3 / -1.30e-3 | blows up (status output ends after 15 / 130 fs) |
| water216 box | +3.7e-4 / -0.6e-4 | +5.1e-4 / +5.5e-4 | +5.2e-4 / +6.3e-4 | +4.5e-4 / +0.4e-4 | +4.7e-4 / +8.3e-4 | -0.0e-4 / +2.4e-4 | +26.8 / +28.1 |

The reference itself fluctuates (Etot std about the fit 3.5e-3 Eh for peo201-water500, 2e-4 Eh for the box; jumps at
H-bond list refreshes, see the vault lab note on GFN-FF water, P7); every smooth form lies inside the two-seed range
of the reference. 500 fs is short: a drift below about 1e-3 Eh/ps (pw500) or 5e-4 Eh/ps (box) cannot be resolved.

## Analytical error of the smooth forms

- `sfneu` replaces 1/r by 1/r + r/rc^2 for every pair inside rc (the constants cancel for a neutral set). For one
  neutral molecule the error is sum q_i q_j r_ij / rc^2; for GFN-FF water (q_O -0.57, r_OH 1.8, r_HH 2.9 Bohr)
  -0.35/rc^2 Eh per molecule: -2.9e-4 / -1.3e-4 / -3.2e-5 Eh per atom at 20 / 30 / 60 Bohr against measured
  -3.7e-4 / -1.6e-4 / -3.9e-5. The error is intramolecular and falls as 1/rc^2; its force q_i q_j / rc^2 along
  each pair is the max|dG| floor.
- `fsw` is exact below r_on except a constant that the self term removes; molecules smaller than r_on are exact
  (caffeine 4.6e-12 Eh per atom at fsw20_14). The remaining error is the dipole far field beyond r_on: for neutral molecules
  with dipole mu at density rho, random orientation, the variance per molecule is (8 pi/9) rho mu^4 / r_on^3;
  a polar liquid adds a missing reaction-field energy of order -mu^2/rc^3 per molecule (water, mu 0.8 au: 7.9e-5 Eh
  per molecule at rc 20 Bohr, 2.3e-5 at 30). Both cancel largely in energy differences of the same environment.
- A hard cut moves charge: atoms near rc see an uncompensated partial charge, max|dq| 0.14-1.7 e at every tested
  rc up to 40 Bohr (0.05-0.34 e at 60); MD blows up. The `eeq_distance_cutoff` path of today has the same form (and, below 200 atoms,
  an inconsistent matrix).

Not measured: speed of any form (the pilot keeps the N^2 loops), ensemble observables (density, Rg, g(r)),
runs longer than 500 fs, GPU, periodic cells, charged fragments (all test systems are neutral fragments), D4/CN/
repulsion cutoffs (no pilot), a Phase-1 sparse solve.
