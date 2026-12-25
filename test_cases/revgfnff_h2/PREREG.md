# H2: `rev_over_partner_weight` (PW) on react MD, pre-registration

Registered 2026-12-25 before any MD run of this campaign (one 10 s timing run of fa2_T2000 A1 was made to size the budget; it is
not part of any table). Not edited after the first campaign run; later decisions go to the report section "Late decisions".

## Criterion (verbatim from docs/REV_GFNFF_FABLE_RESTPOTENTIAL_2026-12-25.md, B2)
"Rule met if the paired difference of the collapse fraction has an upper 95 % bound <= +0.03 (n = 180), no NH3 system collapses at
2000 K, and no S-H...X contact curve loses more than 2 kcal/mol of repulsion at >= 2.2 A against b2. Refuting observation: the collapse
difference excludes 0 on the positive side, as on Oct 17 (0.033 -> 0.128)."

## Source of the definitions (read, not invented)
Protocol and script: test_cases/revgfnff_pw_md/pw_md_sweep.py (Oct 2026) and the react-MD section of docs/REV_GFNFF_COMBINED_2026-11-18.md
(Nov 18). 180 = 10 systems (nh3_3, hf3, w2, w3, w6, w8, fa2, meoh2, acoh2, nh3_h2o) x 3 temperatures (600, 1200, 2000 K) x 6 paired
replicates (r0 unperturbed, r1-r5 every atom displaced by 1e-5 A) at one time step; react topology, csvr 10 fs, md.seed 42, 20 ps,
-threads 1, spherical harmonic wall, `-md.rev_dt_cap 0` in both arms (Nov 18 deviation from the shipped dt cap, kept for comparability).
The Nov 18 report's own campaign script (md_combined/) is not on disk; the Oct script is used with that one flag added (the Nov 18
protocol text matches it). Two different counts carry the name "collapse fraction" in the sources:
- "bad" trajectory = max single-step Epot jump >= 100 kJ/mol (CSV column max_step_kj). The Oct 17 numbers 0.033 -> 0.128 (= 23/180) and
  the Nov 18 numbers 0.011 [0, 0.028] (2/180) are this count at dt 0.25, 30 cells x 6.
- "Kollaps" (Nov 18 report, operational counter) = NaN, or T_max > 5 T, or Epot_min - Epot_0 < -150 kJ/mol; the Nov 27 numbers 0.094
  against 0.072 (n = 180) are this count at 2000 K pooled over dt 0.25, 0.125, 0.0625 (10 systems x 6 replicates x 3 dt).

## Arms
A0 = b2 (the default preset) with `-gfnff.rev_over_partner_weight false`; A1 = the same plus `true`; both `-md.rev_dt_cap 0`.
Binary: release_m4/curcuma, md5 f4198c9625e23b3a93f683b740f364d7 (HEAD 8c1a70c0 + react correction H1), copied to bin/.

## Measurements and rule (fixed now)
- P1 (primary, "bad", Oct-17-type): dt 0.25, 30 cells x 6 replicates = 180 pairs. Paired difference d1 = frac_bad(A1) - frac_bad(A0).
- P2 (co-primary, Kollaps, Nov-27-type): 2000 K, dt 0.25/0.125/0.0625, 10 systems x 6 replicates x 3 dt = 180 pairs.
  Difference d2 = frac_collapse(A1) - frac_collapse(A0). Pairs of one dt are not independent of those of another dt (same start
  geometry); the bootstrap clusters on the cell (system x T) to account for that.
- Interval: cluster bootstrap of the mean paired difference, 2000 resamples, seed 20261225, percentile 2.5 / 97.5 %, clusters = cells.
  Additionally a pair-level bootstrap (no clustering) as a sensitivity row. n is printed with every number.
- NH3: systems nh3_3 and nh3_h2o at 2000 K. All their runs (6 replicates x 3 dt of the P2 set, plus 12 extra md.seed values 1-12 at dt
  0.25, r0, per arm and system = at least 6 independent seeds per arm). Condition: no collapse (Kollaps definition above) in the A1 arm.
  The A0 count is reported next to it; if A0 collapses too, the condition is reported as "not separable" and still counts as failed
  for A1 only if A1 has strictly more collapses.
- S-H...X contacts: interpreted as the four class-S rigid-contact scans (test_cases/revgfnff/ref/S: ch4_h2o_CO, hf_dimer_FF,
  nh3_h2o_NO, water_dimer_OO; 20 points, heavy-atom separation 2.30-6.00 A, r2SCAN-3c reference); STAGE3A 1.5.2 reports class-S H
  contacts losing repulsion (ch4_h2o_CO at 2.3 A 69.5 -> 8.7 kcal/mol) and is the origin of the sentence. This reading is new (the
  sources name no script called S-H). Method: scripts/revgfnff_contact.py protocol (topology frame = largest separation, batch reuse,
  cache off), revgfnff A0 against A1, E_int referenced to d = 6.00 A. Loss of repulsion at a point = E_int(A0) - E_int(A1). Condition:
  loss <= 2.0 kcal/mol at every point with d >= 2.2 A (all scan points qualify, smallest is 2.30 A), per system, "kept" curve; the
  "fresh" curve is reported only.
- Static: GMTKN55 WTMAD-2 b2 against b2 + PW with the Q37 harness (test_cases/revgfnff_q37), to reproduce -1.16 [-2.12, -0.31]; no
  further static work.

## Verdict (decided by these rules only)
- Met: upper 95 % bound of d1 <= +0.03 AND of d2 <= +0.03 AND the NH3 condition AND the S-H condition.
- Refuted: the 95 % interval of d1 or d2 lies entirely above 0 (lower bound > 0).
- Otherwise: missed (not met, not refuted).
A bootstrap interval for a rare event is a poor measure near 0 (the lower edge is 0 whenever no pair differs in the unfavourable
direction); this is stated, not corrected.

## Not part of this campaign
Charged systems, solvent, cells, GPU, metals, open shell, runs over 20 ps, other dt than the three above, other thermostat.
