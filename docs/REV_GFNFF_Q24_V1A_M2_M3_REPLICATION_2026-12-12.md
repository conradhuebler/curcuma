# RWP-Q Q24: V1a + skip_h, replication of Q19 M2 and M3 (Dec 12, 2026)
AI-generated, machine-run only, not reviewed. Measurement only, no source change, no rebuild. Scripts and small results in `test_cases/revgfnff_q24/`
(`PREREG.md` written before any run, `run_q24.sh`, `q24_analyse.py`, `q24_analyse.out`, `q24_results.json`; run directories `runs_*` not for commit).

## Question
Q19 (docs/REV_GFNFF_Q19_SKIP_H_MD_2026-12-25.md): for V1a + skip_h, M2 (r(N-C) max <= 1.7 A, CH3NH- + 25 H2O) failed at 5 of 6 runs (1.711 A, 1000 K, seed 42) and M3
(NVE drift, tolerance 0.3 kcal/mol/ps) failed by +0.47 on `amide_w30` (n = 3 seeds). Real deficits or seed scatter?

## Setup (as pre-registered)
Binary `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec before and after. Preset b2 already sets `rev_well_tail_match_skip_h true` (Q23), so no skip_h flag.
Arm A = B0 flags (react_contact_window_pair true, _skip F-H, react_corner_consistent true, react_undo_energy_consistent true); arm B = A + V1a
(`rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`). Q19 drivers (`q19_md.py` part a and c), same seed in both arms, 1 thread per run, 8 at a time, 160 runs, all finished.
Pre-run check: arm A (800 K, seed 100) repeated with explicit `skip_h true`: all energy, temperature and wall columns of the 8001-row csv equal (only the wall-clock columns `remaining` and `dt` differ).

## Answer (plain)
**M2 is a real deficit of V1a, not seed noise. M3 is mixed: on `amide_w30` the drift is dominated by large seed scatter that exists in both arms (no systematic V1a effect shown, but also not excluded); on `mamide_w25` V1a adds a small, probably real drift of about 0.3 kcal/mol/ps.** V1a does not dissociate the C-N bond in 60 of 60 runs (largest r 1.824 A); that Q19 finding holds.

## M2-rep: CH3NH- + 25 H2O, NVT 2 ps, seeds 100-129 (n = 30 pairs per temperature)
| T | arm | r(N-C) <= 1.7 A | Wilson 95% | > 3 A | collapses | r max median / max (A) | plan changes (30 runs): total / heavy / N...H-O / other H |
|---|---|---|---|---|---|---|---|
| 800 K | A (B0) | 30/30 | [0.886, 1.000] | 0 | 0 | 1.564 / 1.655 | 12 / 0 / 10 / 2 |
| 800 K | B (V1a) | 25/30 | [0.664, 0.927] | 0 | 0 | 1.642 / 1.811 | 19984 / 0 / 19983 / 1 |
| 1000 K | A | 30/30 | [0.886, 1.000] | 0 | 0 | 1.563 / 1.650 | 6 / 0 / 4 / 2 |
| 1000 K | B | 23/30 | [0.591, 0.882] | 0 | 0 | 1.677 / 1.824 | 16499 / 0 / 16412 / 87 |
Paired difference of the share <= 1.7 A, B - A (bootstrap 95% CI, 20000 resamples, seed 1): 800 K -0.167 [-0.300, -0.033], 1000 K -0.233 [-0.400, -0.100]; in 12 of 60 pairs B is above 1.7 A while A is not, in 0 pairs the reverse.
Paired difference of r max: +0.086 A [+0.070, +0.104] (800 K), +0.106 A [+0.084, +0.127] (1000 K). Runs of B above 1.7 A: 800 K seeds 100, 108, 110, 116, 128; 1000 K seeds 108, 110, 111, 114, 118, 125, 126.
Largest plan-change |dE_jump| in B 7.59 / 6.21 kcal/mol (A 0.18 / 0.02).
**Rule: M2 not met** at both temperatures: clause (i) B >= 28/30 fails (25, 23), clause (iii) lower CI bound > -0.15 fails (-0.300, -0.400); clause (ii) no dissociation holds (0 of 60).
Reading: V1a stretches C-N by about 0.09-0.11 A more than A in every pair on average, the tail reaches 1.82 A. Q19 (5/6 = 83%) lies at the observed share of B over both temperatures (48/60 = 80%), so the Q19 miss by 0.011 A was not a lucky outlier. The plan-change counts of B are two to three orders above A (about 550-670 per run, almost all N...H-O hydrogen moves, no heavy-atom changes), which is the V1a variant ensemble flipping between hydrogen-bond assignments; the mechanism of the longer bond is not isolated.

## M3-rep: NVE 1 ps, seeds 100-109 (n = 10 pairs per system), drift in kcal/mol/ps
| system | arm | drift median | \|drift\| median | largest \|drift\| | S_master median (mean) kcal/mol | rebuilds median | collapses |
|---|---|---|---|---|---|---|---|
| amide_w30 | A | -0.188 | 0.377 | 4.69 | 286.5 (278.4) | 957 | 0 |
| amide_w30 | B | +0.047 | 0.658 | 5.22 | 77.0 (111.2) | 684 | 0 |
| mamide_w25 | A | -0.770 | 0.770 | 1.11 | 0.04 (0.04) | 45 | 0 |
| mamide_w25 | B | -0.987 | 0.987 | 1.59 | 9.6 (46.3) | 317 | 0 |
Per-seed drifts: amide_w30 A `0.12 -0.34 0.20 -0.56 4.69 -0.23 -0.41 -0.93 0.44 -0.14`; B `-1.12 4.18 -0.14 5.22 0.73 -0.59 -0.06 1.42 -0.02 0.11`. Both arms have outlier runs (A 1 of 10 above 1.0 in |drift|, B 4 of 10 above 1.0).
| system | d = abs(drift B) - abs(drift A), mean [95% CI] (n = 10) | Q19-style abs(median B) - abs(median A) | S_master difference B - A | Spearman abs(drift) vs S, pooled n = 20 / paired n = 10 | M3 rule (upper CI <= 0.3) |
|---|---|---|---|---|---|
| amide_w30 | +0.553 [-0.813, +1.987], 5 pairs +, 5 pairs - | -0.141 | -167.2 [-240.6, -83.9] | -0.23 / -0.30 | not met (CI too wide to decide) |
| mamide_w25 | +0.297 [+0.059, +0.549], 8 +, 2 - | +0.217 | +46.3 [+5.5, +119.6] | +0.04 / -0.24 | not met |
Reading: `amide_w30`: the Q19 value +0.47 (n = 3) corresponds to d = +0.55 here (n = 10), but the interval spans -0.8 to +2.0 and the Q19-style median difference is -0.14; the drift is a few large single-seed events of either sign in both arms, so the 0.3 tolerance cannot be tested with n = 10 at this scatter (it would need a larger n or a median-based rule, which was not registered). `mamide_w25`: 8 of 10 pairs go the same way, the CI excludes 0 and its upper bound 0.55 is above the tolerance; the central estimate (+0.30) sits on the tolerance. The rebuild sum does not explain the drift under the registered rule (pooled |rho| < 0.7): on `amide_w30` A has the larger rebuild sum and the smaller drift, on `mamide_w25` B has the larger sum and the larger drift but the rank correlation is +0.04 (paired Pearson +0.65, n = 10, driven by one seed with S = 364; correlation only, not isolated).

## Limits and caveats
- One start structure per system, one binary, NVT/NVE protocols of Q19 only; n = 30 (M2) and n = 10 (M3) seeds. The seeds change the Maxwell start velocities, not the geometry.
- M2 states the share of runs with a single-frame maximum <= 1.7 A on 10 fs frames (a run with the bond above 1.7 A for one frame counts as failing), as in Q19.
- The M3 rule uses the mean of a paired difference with a bootstrap over 10 pairs; with outliers of 4-5 kcal/mol/ps the interval is wide. Median-based statements are information only.
- Arm A of M3 is B0 + skip_h by preset; in Q19 B0Xh equalled B0 in NVE row by row, so A is comparable with Q19 B0. Not checked here: whether the V1a drift on `mamide_w25` exists without skip_h.
- Human production testing is pending; the decision on V1a stays with the operator.

## Late decisions
- The pre-run bitwise check compares all csv columns except the two wall-clock columns (`remaining`, `dt`); not stated in the pre-registration.
- S_master (sum of abs REACT rebuild dE_jump) is the registered rebuild measure; the FRAGENS plan-change sum (`plan_dEjump_abs`) is stored in `q24_results.json` but not evaluated.
- No criterion changed after the results; no run discarded.
