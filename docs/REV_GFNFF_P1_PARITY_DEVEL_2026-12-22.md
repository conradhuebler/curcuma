# P1: plain gfnff parity, revgfnff against origin/devel/methods (Dec 22, 2026)

AI-generated measurement, machine-tested. Measurement only: no source change, no commit. Pre-registration: `test_cases/revgfnff_p1/PREREG.md`
(written before the first parity energy; amendments are listed there and marked).

## Result

Plain `-method gfnff` single points on revgfnff (836949c3) and origin/devel/methods (0b0c6ce2) are bitwise identical in the energy on
all 2837 structures; the criterion |dE| <= 1e-8 Eh holds with max |dE| = 0 (n = 1 per structure and binary, 15 printed decimals).
The analytic gradient (`-dump_gradient`, 17 digits) differs on 7 of 2837 structures, max 1.7e-17 Eh/Angstrom (rounding level).
10-step NVE MD of plain gfnff is bitwise identical on both branches (n = 2 systems).

## Setup

- Builds: git worktrees `p1_devel` (0b0c6ce2) and `p1_rev` (836949c3), `cmake -DCMAKE_BUILD_TYPE=Release` defaults (FMA contraction on, all other options at default,
  CPU only, same as the cache of `release_m`), `make curcuma`. Second pair with `-DCURCUMA_FP_CONTRACT_OFF=ON`. Merge base c4592941 built as a third tree for the attribution.
- Run: `-sp -method gfnff -threads 1 -no_bmt -verbosity 1 -dump_gradient g.txt`, `.CHRG`/`.UHF` applied, fresh scratch directory per structure and binary, 24 jobs.
  The energy is read from the `-dump_gradient` header (15 decimals), because the default print has only 8 decimals (amendment in the PREREG, before the full run).
- Structures: MOR41 285 xyz files (all `*.xyz` of the set directory, i.e. the species of the 95 reactions, not 95 reactions), GMTKN55 2462 `struc.xyz`, S30L-CI 90 (A, B, AB of 30 complexes, from the Turbomole
  coord files, charges from `.CHRG`). Tool: `test_cases/revgfnff_p1/p1_run.py` (`scripts/refset_regression.py` prints only the top 5 and 8 decimals, and has no S30L-CI), results `*.csv` there, summary by `p1_analyze.py`.
- Cost: both default-build runs plus the FP_CONTRACT_OFF run about 1 min wall each on 24 jobs (sum of single-thread times 310 s per pair of binaries); builds about 25 min wall each on 12 to 24 cores (five builds, roughly 10 core-hours); total core-hours about 12.

## Energies and gradients

| comparison | build | set | n | failed | dE != 0 | max abs dE (Eh) | gradient text differs | max abs dg (Eh/A) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| devel vs rev | FMA (default) | MOR41 | 285 | 0 | 0 | 0 | 0 | 0 |
| devel vs rev | FMA (default) | GMTKN55 | 2462 | 0 | 0 | 0 | 1 | 5.2e-18 |
| devel vs rev | FMA (default) | S30L-CI | 90 | 0 | 0 | 0 | 6 | 1.7e-17 |
| devel vs rev | FP_CONTRACT_OFF | MOR41 | 285 | 0 | 0 | 0 | 0 | 0 |
| devel vs rev | FP_CONTRACT_OFF | GMTKN55 | 2462 | 0 | 0 | 0 | 1 | 5.2e-18 |
| devel vs rev | FP_CONTRACT_OFF | S30L-CI | 90 | 0 | 0 | 0 | 6 | 1.7e-17 |
| release_m (b7e83126) vs p1_rev | FMA | all three | 2837 | 0 | 0 | 0 | 0 | 0 |
| merge base vs devel | FMA | all three | 2837 | 0 | 0 | 0 | 0 | 0 |
| merge base vs rev | FMA | all three | 2837 | 0 | 0 | 0 | 7 | 1.7e-17 |

(The FP_CONTRACT_OFF comparison covers every structure, not the planned sample of 100; the full run took one minute, amendment in the PREREG. It compares the two branches among themselves; FMA against non-FMA was not compared.)

All structures above the criterion: none (energy). Structures with a gradient difference (all energies bit-identical, same 7 in both build configurations):

| structure | max abs dg (Eh/A) |
|---|---:|
| GMTKN55 DC13/c20bowl | 5.2e-18 |
| S30L-CI 7/A | 1.0e-17 |
| S30L-CI 7/B | 6.9e-18 |
| S30L-CI 7/AB | 1.2e-17 |
| S30L-CI 8/A | 1.7e-17 |
| S30L-CI 8/B | 1.0e-17 |
| S30L-CI 8/AB | 1.4e-17 |

Each of the three structures tested (c20bowl, 7/A, 8/AB, n = 3 runs per binary) gives identical gradient text across repeated runs of the same binary on both branches, so the difference is a code difference, not run-to-run noise.

## Attribution of the 7 gradient differences

- The merge base (c4592941) is bitwise identical to devel/methods on all 2837 structures, energy and gradient. The 31 devel-side commits (large-system EEQ, PME, far-field, GPU work) therefore change nothing in this plain CPU gfnff path.
- The merge base differs from revgfnff in exactly the same 7 gradients. The cause lies in the revgfnff-side changes since the merge base (468 commits; 149 of them touch `ff_workspace.cpp`, `ff_workspace_gfnff.cpp` or `gfnff_method.cpp`). A commit-level bisect was not done (it needs one build per step); the likely class is a changed summation order of a gradient term, not a physics change, since the energies are bitwise equal. What was not shown: which commit, and why only these 7 structures.
- Whether 1e-17 Eh/A matters downstream (MD trajectories would diverge chaotically in principle): the NVE MD test below did not show it over 10 steps on caffeine and the bath system, whose gradients are among the 2830 identical ones; c20bowl or S30L-CI 7/8 were not run in MD.

## MD (10 steps NVE, plain gfnff)

`test_cases/revgfnff_p1/p1_md.py`: caffeine (`caffeine.gfnff-opt.xyz`) and the 12 H2 bath of cli_simplemd_18, 300 K, dt 0.5 fs, `-md.seed 42`, one table row per step, 11 rows each, md5 over the physics columns 1-13.

| system | devel (FMA) | rev (FMA) | devel (FP_CONTRACT_OFF) | rev (FP_CONTRACT_OFF) |
|---|---|---|---|---|
| caffeine | 24e187e8... | 24e187e8... | 24e187e8... | 24e187e8... |
| bath | 22e28245... | 22e28245... | 22e28245... | 22e28245... |

All four builds give the same hash for each system (n = 2 systems, n = 1 run each); the table columns are printed with limited digits, so FMA against non-FMA agreement at the print precision is not a bitwise statement on the dynamics.

## What is not covered

- CPU only. No CUDA/ROCm/Vulkan run (the devel-side GPU changes are not exercised); no periodic cells; MD only 10 steps on two systems.
- Only default options of plain `gfnff`. `-gfnff.frag_charge_counterion` (Q55/Q56) and the revgfnff modes were not run on devel (not available there).
- The Q55/Q56 commit is in the tested p1_rev (836949c3); `release_m` (md5 b7e83126, built before it) gives bitwise identical energies and gradients on all 2837 structures (n = 1), so with the switch at its default nothing changes.
- Bit-identity holds for these build configurations on one machine at one thread (`-threads 1`); the multi-thread and run-to-run behaviour at higher thread counts was not tested.
- Human production testing is pending; this is machine testing only.

Directories left on disk: worktrees `/home/conrad/src/curcuma_branches/p1_devel` and `p1_rev` (release builds kept for reuse). The merge-base worktree, the FP_CONTRACT_OFF build trees and the scratch directory were removed.
