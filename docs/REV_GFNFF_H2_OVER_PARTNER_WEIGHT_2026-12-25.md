# H2: `rev_over_partner_weight` (PW) against b2 on react MD, rigid contacts and GMTKN55 (Dec 25, 2026)

AI-generated measurement (Claude), machine-run only, not human-reviewed. No source change, no commit. Pre-registration:
`test_cases/revgfnff_h2/PREREG.md` (written before the campaign; not edited afterwards). Question: lever 2 (B2) of
[REV_GFNFF_FABLE_RESTPOTENTIAL_2026-12-25.md](REV_GFNFF_FABLE_RESTPOTENTIAL_2026-12-25.md). Binary `release_m4/curcuma`, md5
`f4198c9625e23b3a93f683b740f364d7` (HEAD 8c1a70c0 + H1 react correction), copy in `test_cases/revgfnff_h2/bin/`.

## Verdict by the registered rule: NOT MET (and not refuted)

The rule has four conditions; three hold, one fails.

| condition | result | holds |
|---|---|---|
| P1 collapse difference, "bad" count, dt 0.25, n = 180 pairs | +0.000 (A0 1/180, A1 1/180), cluster 95 % [-0.017, +0.017]; upper bound <= +0.03 | yes |
| P2 collapse difference, Kollaps count, 2000 K, 3 dt, n = 180 pairs | -0.044 (A0 12/180, A1 4/180), cluster 95 % [-0.100, -0.006] | yes |
| NH3 at 2000 K (nh3_3, nh3_h2o) | 0 collapses in both arms (n = 36 replicate runs per arm, see the seed caveat) | yes |
| class-S contact curves, loss of repulsion <= 2 kcal/mol for d >= 2.2 A | loss 60.7 (ch4_h2o_CO), 27.4 (nh3_h2o_NO), 9.9 (water_dimer_OO), 2.1 (hf_dimer_FF) kcal/mol, all at d = 2.30 A | NO |
| refutation (collapse difference excludes 0 on the positive side) | P1 and P2 intervals lie at or below 0 | not refuted |

Static check: GMTKN55 WTMAD-2 b2 76.92, b2 + PW 75.76, difference -1.16 [-2.12, -0.31] (n = 1505 reactions, 20000 bootstrap draws,
Q37 harness): the number of the Fable report is reproduced to the printed digit (arm D = repeat of b2 is identical to b2 in
2647/2647 energies; 154 of 2647 structures change with PW).

## Definitions (source, and what is new)

- Source of the 180 runs: `test_cases/revgfnff_pw_md/pw_md_sweep.py` (Oct 2026) and the react-MD section of
  [REV_GFNFF_COMBINED_2026-11-18.md](REV_GFNFF_COMBINED_2026-11-18.md): 10 systems x 3 temperatures (600, 1200, 2000 K) x 6 paired
  replicates (r0 unperturbed, r1-r5 displaced by 1e-5 A), react, csvr 10 fs, 20 ps, `-threads 1`, wall, `-md.rev_dt_cap 0` (as Nov 18).
  The Nov 18 campaign script (`md_combined/`) is not on disk; the Oct script plus that one flag was used (copy `pw_md_sweep.py` in the
  campaign directory, plus an `--md_seed` option).
- The sources use "collapse fraction" for two counts; both were registered. "Bad" = a single-step Epot jump >= 100 kJ/mol (the Oct 17
  numbers 0.033 -> 0.128 and Nov 18 0.011 are this count at dt 0.25). "Kollaps" = NaN or T_max > 5 T or Epot_min - Epot_0 < -150 kJ/mol
  (operational counter of Nov 18; the Nov 27 numbers 0.072/0.094 are this count at 2000 K pooled over three dt).
- New (not in the sources, registered before the run): the cluster bootstrap (clusters = system x T cells, 2000 resamples, seed
  20261225), the rule combining P1 and P2, the reading of "S-H...X contact curve" as the four class-S rigid scans of
  `test_cases/revgfnff/ref/S` with d = heavy-atom separation (the sources contain no script of that name; the sentence follows
  [REV_GFNFF_STAGE3A.md](REV_GFNFF_STAGE3A.md) 1.5.2).

## Results

Arms: A0 = b2 (`-gfnff.rev_over_partner_weight false`), A1 = b2 + PW; both `-md.rev_dt_cap 0`. 600 runs (0 with rc != 0), 3.75 core hours
(18 parallel single-thread runs, about 35 min wall), trajectories deleted, tables in `test_cases/revgfnff_h2/out/`.

**P1, dt 0.25 fs, 30 cells x 6 replicates = 180 pairs:** bad A0 1/180 (0.0056), A1 1/180 (0.0056); discordant pairs 1 and 1;
difference +0.0000, cluster 95 % [-0.0167, +0.0167], pair-level 95 % [-0.0167, +0.0167]. The Oct 17 values 0.033 and 0.128 are not
reproduced (same as Nov 18). By temperature (n = 60 pairs each): bad 0/0 (600, 1200 K), 1/1 (2000 K).

**P2, Kollaps at 2000 K, 10 systems x 6 replicates x dt 0.25/0.125/0.0625 = 180 pairs:** A0 12/180 (0.067), A1 4/180 (0.022);
discordant pairs: A1 only 2, A0 only 10; difference -0.044, cluster 95 % [-0.100, -0.006], pair-level [-0.083, -0.011]. Per dt
(n = 60): -0.033, -0.050, -0.050 (intervals contain 0 except where the upper edge is 0.000). Collapsed A0 runs by system: acoh2 6, fa2 5, meoh2 1; A1: fa2 3, acoh2 1. Median time to first T > 1.5 T or NaN among collapsed runs: A0 0.20 ps (n = 12), A1 0.14 ps
(n = 4). The direction differs from Nov 27 (0.094 against 0.072, PW worse, other arm, other binary, ALL preset). All 180 pairs are
paired start geometries but chaotic trajectories; the cluster bootstrap has 10 clusters.

**Descriptive (not registered as a criterion):** Kollaps at dt 0.25 over all T: A0 10/180, A1 9/180 (d -0.006 [-0.044, +0.022]);
6 of the 6 acoh2_T600 runs collapse in both arms (Epot_min below -150 kJ/mol relative to the start; the operational counter does not
separate tautomerism or a bound proton transfer from a collapse, as stated in Nov 18; not examined here). NaN: 0 in all 600 runs.
NVE drift was not measured (the protocol is csvr NVT).

**NH3, 2000 K:** nh3_3 and nh3_h2o, replicate set: 36 runs per arm (2 systems x 6 replicates x 3 dt), collapses 0 and 0. Deviation:
12 additional runs per system and arm with `-md.seed 1..12` (dt 0.25, r0) are bit-identical to one another (T_max 5081 K, 6185 K in
A0; 4584 K, 6337 K in A1, the same value for all 12 seeds): `-md.seed` has no effect on this protocol, so they count as ONE run, not 12.
The independent n per arm and system is the replicate set (18 runs; r1-r5 differ by 1e-5 A displacements, trajectories diverge).
Collapses 0 of 24 extra runs per arm (not independent).

**Class-S rigid contacts (revgfnff, kept topology of the 6.0 A frame, E_int referenced to d = 6.00 A, n = 20 points x 4 systems):**
E_int(A0) - E_int(A1) at d = 2.30 / 2.40 / 2.50 A (kcal/mol): ch4_h2o_CO 60.74 / 18.41 / 1.07; nh3_h2o_NO 27.37 / 2.58 / 0.03;
water_dimer_OO 9.87 / 0.30 / 0.00; hf_dimer_FF 2.10 / 0.03 / 0.00; zero (<= 0.01) for d >= 2.6 A in all four. Condition (loss <= 2.0 at
every d >= 2.2 A) fails in 4 of 4 systems at d = 2.30 A and in 2 of 4 at 2.40 A. "Fresh" curves: 47.3, 12.0, 9.9, 2.1 at 2.30 A.
Against the r2SCAN-3c reference (E_int at d = 2.30: 48.4, 25.6, 10.7, 5.2): A0 80.9, 40.9, 19.0, 4.4; A1 20.1, 13.5, 9.1, 2.3
(post hoc; the registered rule counts loss against A0 only, so a lower A1 value fails even where A0 is over-repulsive).

**Post hoc, not registered:** with "d >= 2.2 A" read as the nearest N/O/F...H distance instead of the heavy-atom separation, a crude
nearest-H...X estimate puts the failing points at 1.3 - 1.4 A (ch4_h2o_CO at d = 2.30: 2.86 A), i.e. only the methane complex at 2.30 A
would remain a failure (60.7 kcal/mol); that distance is a rough estimate from the scan geometries (no bond perception), n = 4 systems.
Under the registered reading the verdict is "not met".

## Interpretation (limits)

- MD: PW does not raise the collapse fraction on this binary, protocol and 10 systems; P1 upper bound +0.017, P2 point estimate negative.
  P2 is an in-sample curiosity of 12 against 4 events (cluster interval upper edge -0.006); no mechanism was examined.
- Not tested: charged systems, solvent, cells, GPU, metals, open shell, runs over 20 ps, thermostats other than csvr, the shipped dt cap,
  the preset arms ALL/M6 of Nov 27 (those carry a different well/charge setup), reaction barriers by MD, NVE energy drift.
- The static side is unchanged: PX13 102.5 -> 38.5 (n = 13) and MB16-43 291.1 -> 241.5 (n = 43) come with the loss of the class-S
  short-contact repulsion, i.e. exactly the Oct finding of STAGE3A 1.5.2, now with a number per system.
- Decision for the operator: the registered rule is NOT MET because of the contact curves. Whether a 2 kcal/mol loss at heavy-atom
  separations <= 2.4 A (0.6 - 1.5 A inside the r2SCAN-3c minimum separations of 3.80, 3.25, 3.00, 2.90 A) matters is an operator call; the
  MD condition by itself would allow PW (P1, P2, NH3). No default was changed.

## Files

`test_cases/revgfnff_h2/` (untracked): `PREREG.md`, `pw_md_sweep.py` (campaign script), `run_campaign.sh`, `analyze_h2.py`,
`sh_contact.py`, `run_q37.py`/`analyze_q37.py` (copies for the static check), `out/` (tables: `runs_*.csv`, `analysis_md.txt`,
`sh_contact.json/.log`, `results_static.md`, `static/energies_*.json`), `bin/curcuma` (not for commit).
