# react quality harness (`scripts/react_quality.py`, RWP0, Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-tested only; human testing pending. Work package RWP0 of
[REV_GFNFF_REACTIVITY_WP_2026-12-05.md](REV_GFNFF_REACTIVITY_WP_2026-12-05.md). Measured with `release_m/curcuma`
(md5 `73558cfdd454e0d0e38f1c14813647fe`, banner commit `06d6ceca`, 1 thread, CPU).

## Use

| command | what it does |
|---|---|
| `react_quality.py make-manifest --paths-dir D --out M.json` | manifest of reference paths (`D/<name>/frames.xyz` + `ref.json` with `e_ref_eh`, charge, mult, `ref_method`, optional `half_path`); class from the folder name; subset `core11` = the 11 reactions of the Nov 19 table |
| `react_quality.py static --manifest M.json --out O [--preset b0 b1s] [--arm "NAME=METHOD FLAGS"] [--modes pf,react]` | one `-sp -batch` per path, arm and mode; `pf` = topology per frame, `react` = replay in `topology_mode react`; writes `O/static.json` and `O/static.md` (tables with n per class) |
| `react_quality.py md --xyz F --temperature K --maxtime FS --out O [--preset b2] [--replicas 6] [--with-unperturbed]` | react-MD replicas (1e-5 A random displacement, csvr 10 fs, seed 42, dt 0.25, cap off, harmonic wall 2 A beyond the centroid radius), always `-gfnff.disp_c6_fused false`; events, event times, Tmax, `dE_jump` sum / sum abs / max (n) and the spread |
| `react_quality.py jumps LOG...` | `dE_jump` statistics of existing logs |

`--preset b0|b1s|b2` = `-gfnff.rev_preset b0|b1s|b2` (B2 is the default of `-method revgfnff` since Dec 6, 2026, B1s was it from Dec 1; the md subcommand defaults to b2 since then, the static subcommand still to b0 b1s; the tables below were measured with B0/B1s). Resume: finished runs are skipped.
Metrics per path: reaction-energy error, barrier error (only with an interior reference maximum), arc-length and frame-index
deviation of the maximum, rms of the path shape after subtracting the linear end-point error, spurious interior maxima
(paths without a reference maximum), extra extrema, number of frame steps off by more than 10 kcal/mol. A reference whose
`ref_method` contains GFN2 (CI-NEB stand-in) is marked (diag) in the tables and is a diagnostic, not a reference.

## Path set (40 paths, data outside the repository)

Source: `_agent_artifacts_2026-11-18/react_paths/paths/` (next to the clone, not versioned): 18 BH76 radical H transfers (`P_*`,
ORCA r2SCAN-3c UKS NEB bands, 12 frames, 10 of 18 without interior maximum), 6 NEB-TS bands (`B_*`, 10 frames, N2+H among them),
3 PX13 half paths (`B_px13_*`, reactant to TS only), 9 r2SCAN-3c scans (`K5_*`, `A_c2h6_CC`), GFN2 CI-NEB (diag): SN2 Cl and F,
Diels-Alder, cyclobutene. Without that folder the harness has no path set; the manifest only stores absolute paths.

## Result, B0 vs B1s (kcal/mol, mean over paths, n in brackets; `static.md` has the full tables)

| class (paths) | arm | \|dErxn\| | \|dBarrier\| | rms shape |
|---|---|---|---|---|
| BH76 radical HT (18) | B0 pf / react | 33.2 (18) / 33.2 (18) | 24.4 (10) / 32.4 (10) | 11.9 / 17.2 (18) |
| | B1s pf / react | 30.7 (18) / 30.7 (18) | 20.1 (10) / 24.1 (10) | 10.1 / 13.0 (18) |
| NEB-TS (6) | B0 pf / react | 43.6 / 42.9 (6) | 43.5 / 45.8 (6) | 27.6 / 30.7 (6) |
| | B1s pf / react | 30.2 / 29.2 (6) | 13.6 / 16.3 (6) | 24.7 / 25.5 (6) |
| PX13 (3, half path) | B0 pf / react | - | 142.2 / 303.0 (3) | 65.9 / 140.1 (3) |
| | B1s pf / react | - | 52.8 / 192.0 (3) | 25.9 / 86.7 (3) |
| SN2 Cl, F (2, diag) | B0 / B1s react | 72.5 / 78.0 (2) | 97.8 / 87.6 (1) | 36.2 / 33.9 (2) |
| DA (1, diag) | B0 / B1s react | 98.6 / 87.9 (1) | 49.6 / 41.3 (1) | 33.9 / 29.3 (1) |

Spurious interior maxima (paths without reference maximum, pf / react): BH76 B0 8/8, 8/8; B1s 6/8, 8/8; scans B0 5/6, 1/6; B1s 5/6, 2/6.
Reproduction of the Nov 19 table (`REV_GFNFF_REACT_PATHS_2026-11-19.md`, rows ALL, n = 10 / 8 / 11 reactions): GFN2 11.7 / 4.5 / 3.7,
gfnff pf 46.4 / 52.7 / 30.7, "Standard" = B0 react 47.6 / 47.6 / 24.4, "ALL" = B1s react 43.4 / 32.0 / 20.9: all four rows agree
to the printed digits (the old M1 equals B0, M2 equals B1s on these paths). Today: B0 pf 40.8 / 48.1 / 31.0, B1s pf 34.0 / 20.5 / 19.4.

## Not done / limits

- n = 1 path per reaction; the references of the 11 core reactions include GFN2 CI-NEB paths (SN2, DA, cyclobutene), which
  are diagnostics; no r2SCAN-3c path for SN2, DA, cyclobutene. 8 of 40 open-shell paths do not converge in GFN2 (9 without result here).
- The 3-point high-level check (SN2, cyclobutene, DA from BH76/BHPERI/DARC) is not in the harness.
- Static replay only; no NEB with the force field (the NEB optimiser used the topology of image 0, REACT_PATHS doc).
- `dE_jump` statistics only count rebuilds with a measured jump; `n/a` rebuilds (first rebuild, no previous state) are counted apart.
- The `md` subcommand cannot place a replica scheme identical to older campaigns (`mkrun.py`, `drv7.py` of the archive); runs are chaotic, so only statistics compare.

## Noise of short react MD (B1s, n = 6 perturbed replicas of 1e-5 A + 1 unperturbed, seed 42, fused false)

| system | T, time | events mean +- sd (min-max) | Tmax mean +- sd (K) | first event fs mean +- sd | unperturbed |
|---|---|---|---|---|---|
| aaa-bglc conf76 (117 atoms, conf76 chosen, conf96 also has 117) | 1500 K, 1 ps | 1987 +- 1432 (332-4448) | 1800 +- 71 | 12.0 +- 14.3 | 2944 events |
| f_w30 (91 atoms, q = -1) | 1200 K, 1 ps | 227 +- 65 (134-321) | 1901 +- 239 | 13.3 +- 2.1 | 249 events |
| meoh2 (12 atoms) | 2000 K, 5 ps | 4.0 +- 2.1 (2-7) | 4053 +- 276 | 2194 +- 1865 | 4 events |

Event counts scatter by a factor 3 to 13 between replicas that differ by 1e-5 A: a change of the event count of less than
about 2 sd (aaa-bglc 70 %, meoh2 50 %, f_w30 30 % of the mean) is not a result at n = 6.

## `dE_jump` with and without the fused D4 view (same trajectory)

`-gfnff.disp_c6_fused` exists since Oct 30, 2026 (commit 18283d94); statements measured earlier cannot carry the artefact.
Re-measured with `release_m`, each run once with `true` and once with `false`; the trajectory md5 is equal in every pair (48 TS-shooting
pairs and 29 other job pairs; test 14 could not run in a copy). The sums of `dE_jump` collapse where the old runs carried a D4 term; maxima and
counts of large jumps do not change (they are real).

| case (n runs) | sum / sum abs, fused true | sum / sum abs, fused false |
|---|---|---|
| cli_simplemd_16 (1) | +5.9 / 34.5 | 0.0 / 0.0 |
| cli_simplemd_17 (1) | +67.4 / 231.2 | 0.0 / 0.0 |
| cli_simplemd_18 rev_info (1) | +144.3 / 333.3 | -3.0 / 3.2 |
| N2 + 3 H2 3500 K B1s (1) | -0.4 / 20.8 | +0.6 / 1.4 |
| constructed Pt4 + 2 H2 + O2, 5 ps (2 seeds) | -211, -67 / 947, 914 | -110, -115 / 456, 669 |
| fading-well removal jump, test 25 / 26 (1 each) | -13.09 (old behaviour) | -13.09 |

Single large jumps are independent of the switch: N2 + 3 H2 3500 K, three temperatures x two presets (n = 6): 4 runs with one event
>= 85 kJ/mol (max 327.9), identical with `true` and `false`; SN2 Cl TS shooting B0 / B1s: max 189 / 216 kJ/mol (n = 24 each cell group);
CH3 + H2 (rkt03) max 0.3 (fused true) / 0.0 (false) kJ/mol (n = 24 runs).
