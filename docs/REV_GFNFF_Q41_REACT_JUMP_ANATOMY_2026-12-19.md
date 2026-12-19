# RWP-Q Q41: anatomy of the react rebuild jumps (dE_jump) of revgfnff b2 (Dec 19, 2026)
AI-generated, machine-run only, not reviewed. Evaluation of existing MD logs; no source change, no new MD run, no ORCA run, no commit. Scripts and small
results in `test_cases/revgfnff_q41/` (`PREREG.md` written before any evaluation, `q41_parse.py`, `q41_analyse.py`, `q41_extra.py`, `q41_table.py`,
`q41_results.json`, `q41_analyse.out`, `q41_extra.out`, `q41_tables.md`; the run directories `runs_*` of Q10/Q13/Q19/Q21/Q24 are not for commit).
Binary of the logs: `release_m/curcuma` (md5 796ddf66... for Q19/Q21, cce56f08... for Q24, as in the reports); the Q37 copy `curcuma_b2` (md5 477e49a0) was not run.

## Question
Which energy-term types and event kinds carry the rebuild jumps (`REACT rebuild #N: ... dE_jump`, the quantity Q21 sums per run) and the plan changes of the
fragment-charge ensemble, and is it the topology, i.e. angle / torsion / inversion / list terms of the 2^k corner blend ([REV_GFNFF_STAGE1.md](REV_GFNFF_STAGE1.md))?

## Answer (plain)
**In the charged solvent boxes the jumps are not the topology corners. 80-100 % of sum abs(dE_jump) are plan changes of the fragment-charge ensemble
(a changed set of charge variants, no bond change), which carry no per-term output in any log. The corner-blend events (begin, undo, completion) carry
at most 5-17 % in Cl-/water (Q21), and inside them bond, Coulomb and the blend remainder carry 88-99 %, angle/torsion/inversion/list terms 1-12 %.**
Pre-registered rule: "Topologieanteil dominiert" is not met in any solution cell; "Bindung/Coulomb dominiert" holds for the term-resolved events of
every solution cell (they are only 8-14 % of the sum in Cl-/H3O+ water and 0.1-4 % in the V1a CH3NH- boxes), and the all-jumps verdict is "mixed" there.
Exception: gas-phase runs at 3000 K (urea trimer, CH3NH2): angle or torsion carry 56-99 % of small sums (21-72 kcal/mol, n = 6-9 runs, topology above 50 %
in 1-2 runs each).

## What the logs contain
- `REACT rebuild #N: K bonds, dE_jump = X Eh`: one line per entry of the calculator event list; with the ensemble the list is master events x master weight +
  variant events x variant weight + plan changes. The jump is the energy after minus before at one geometry (`gfnff_method.cpp`, `e_after - e_before`).
- `REACT_EV <kind> i j Zi Zj s c <M|V0x...>` followed by `REACT_EVT dE bond angle tors inv brep nbrep coul disp hb over batm` (kJ/mol, unweighted, per instance):
  the term split exists for every bond event (begin, undo, completion) in all cells used here (event log was on). Kinds: begin_form, begin_break,
  revert_form/break_undone, demote_form/break_undone, complete_form/break_kept.
- In a blended call the Coulomb column holds the blend remainder (Q8 note, `ff_workspace.cpp:1626`); after an undo it is reported nowhere. Reported here
  as "Coulomb + remainder" = Coulomb column + (dE - sum of the 11 columns).
- A plan change has no term split: it is E_blend(now) - sum w_prev E_variant at the same geometry (`gfnff_frag_charge.cpp` ~1395-1424); the component lines of the
  blend (verbosity >= 2) do not appear in these logs (0 lines in the checked Q24 log), `CURCUMA_FRAGENS_TRACE` prints bookkeeping only. A short run with term output was
  therefore not possible; none was made.
- Not observable: "fading well end" has no REACT_EV kind (closest signature: complete_*), "misclassification" has no log signature (needs a reference).
  Undos are reported as the upper bound of "a begin that did not complete", not as misclassification.

## Method (as pre-registered; deviations under "Late decisions")
Per MD step (block between MD rows / `Wall stats` lines) the rebuild lines are attributed: a line preceded by a SimpleMD `REACT bond formed/broken (t = ` line is a bond event
and takes the kind and the term split of the matching REACT_EV line; a line without it is a plan change (or, in a step with a printed complete_* event, "complete or plan", not split).
Per-event allocation: abs(dE_logged) is distributed over the 11 columns and the remainder by abs(term)/sum abs(terms), so the shares add to 100 % of the term-resolved sum.
Topology (wide, registered) = angle + torsion + inversion + HB + bonded and non-bonded repulsion; narrow = angle + torsion + inversion; other = dispersion + over-coordination + BATM.

Checks of the attribution (all cells, 110788 rebuild lines, 85664 steps with a rebuild):
- Reproduction of Q21: sum abs(dE_jump) per run in Q21 B0 median 17.7 kcal/mol (74.1 kJ/mol), mean 43.9 (n = 30); B0Xh median 21.4, mean 46.0 (n = 30): equal to the Q21 table.
- Count agreement between bond lines and printed events: 85618 of 85664 steps (99.95 %); 46 steps unattributed; 1 event rejected by the plausibility test (abs(dE_rebuild) <= abs(dE_EVT)).
- Plan signature: where the log prints the `FRAGENS plan change` line (Q24a, Q19a; none in Q21, Q19d) its dE equals the dE of the rebuild line without bond lines in 43755 of 43870 cases (99.7 %).
  In Q21 the plan class is therefore an inference from the signature, not a printed fact; steps with a printed complete_* event are kept apart (5.9 % of the sum in B0, 1.4 % in B0Xh).

## Result 1: event kinds (share of sum abs(dE_jump); n = runs, seeds in brackets)
Q21 = cl_w30 (Cl- + 30 H2O, 91 atoms), 2000 K NVT, 2 ps, seeds 100-129. NOTE: Q21 has no H3O+ box; H3O+ is in Q19 part d (seeds 42-44).

| cell | n runs | rebuild lines (n/a) | sum abs(dE) kcal/mol (kJ/mol) | per run median / p90 / max kcal/mol | plan change | undo | begin_break | begin_form | complete or plan | unattributed |
|---|---|---|---|---|---|---|---|---|---|---|
| Q21 cl_w30 B0 (seeds 100-129) | 30 | 11329 (951) | 1317.1 (5511) | 17.7 / 105.3 / 320.3 | 82.8 % | 7.2 % | 4.1 % | 0.1 % | 5.9 % | 0.0 % |
| Q21 cl_w30 B0Xh | 30 | 10979 (798) | 1380.2 (5775) | 21.4 / 85.4 / 382.7 | 90.6 % | 6.3 % | 1.5 % | 0.0 % | 1.4 % | 0.1 % |
| Q19d cl_w30, B0 and B0Xh (42-44) | 6 | 2006 (127) | 329.8 | 35.1 / 127.5 / 161.6 | 79.5 % | 3.1 % | 8.9 % | 0.0 % | 8.5 % | 0.0 % |
| Q19d cl_w30, V1a arms (42-44) | 9 | 3061 (204) | 457.5 | 46.9 / 107.0 / 161.6 | 78.7 % | 3.1 % | 6.5 % | 0.0 % | 11.7 % | 0.0 % |
| Q19d h3o_w30, B0 and B0Xh | 6 | 3212 (163) | 75.3 | 6.8 / 25.8 / 25.8 | 85.7 % | 13.6 % | 0.0 % | 0.0 % | 0.7 % | 0.0 % |
| Q19d h3o_w30, V1a arms | 9 | 4753 (236) | 112.9 | 6.6 / 25.8 / 25.8 | 85.5 % | 13.6 % | 0.0 % | 0.0 % | 0.9 % | 0.0 % |
| Q24a CH3NH- + 25 H2O 1000 K, arm V1a (100-129) | 30 | 21089 (187) | 3476.5 (14546) | 43.6 / 318.1 / 462.5 | 99.6 % | 0.4 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |
| Q24a same 800 K, arm V1a | 30 | 24155 (141) | 3535.0 (14790) | 41.7 / 272.5 / 454.8 | 99.9 % | 0.1 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |
| Q24a same 1000 K, arm B0 | 30 | 2471 (5) | 5.6 | 0.1 / 0.2 / 0.9 | 0.9 % | 99.1 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |
| Q24a same 800 K, arm B0 | 30 | 2708 (5) | 4.2 | 0.1 / 0.2 / 0.5 | 5.6 % | 94.4 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |
| Q19a CH3NH- + 25 H2O 1000 K / 800 K, V1a arms (42-44) | 9 each | 4768 / 5248 | 638.8 / 851.5 | 42.0 / 174.6 / 233.3 and 30.7 / 168.5 / 686.1 | 95.8 % / 72.3 % | 4.2 % / 23.3 % | 0.0 % / 3.3 % | 0 | 0.0 % / 1.2 % | 0 |
| Q19gas 3000 K, ethane / CH3NH2 / urea trimer (B0 arms, 42-44) | 6 each | 309 / 317 / 1524 | 80.8 / 21.4 / 38.1 | 0.1 / 40.3 / 80.5; 0.0 / 10.7 / 21.3; 2.1 / 16.4 / 27.9 | 18.6 / 0 / 0.1 % | 62.8 / 100 / 99.8 % | 0 / 0 / 0.1 % | 18.6 / 0 / 0 % | 0 | 0 |

Not in the table (sum < 1 kcal/mol or no react event): Q24c NVE amide_w30 / mamide_w25 (n = 10 per arm, sums 0.00-0.21 kcal/mol; no cell shows a jump in 1 ps NVE), the 1000 K neutral boxes of Q19b,
the 1000 K gas cells (no rebuild or sums < 1). The Q24a arm B0 (94-99 % undo) and the Q19b neutral boxes (CH3NH2, CH3OH, urea trimer, 2000 K; n = 6 and 9, sums 3.6-10.8 kcal/mol; 100 % undo) are almost only undo events.
The complete table with all 50 cells: `test_cases/revgfnff_q41/q41_tables.md`, `q41_results.json`.

Concentration (`q41_extra.out`): Q21 B0: plan share of the run sum median 0.83, 21 of 30 runs above 0.5 (B0Xh median 0.87, 24 of 30); the 10 largest events hold 33.7 % of the sum
(6 of 10 are plan changes), the 100 largest 74.3 % (91 plan); 151 plan jumps above 1 kcal/mol (4.2 kJ/mol) carry 898.3 of the 1090.2 kcal/mol of plan changes, the largest is 106.2 kcal/mol
(444 kJ/mol). Q24a V1a 1000 K: plan share median 0.99, 30 of 30 runs above 0.5, 1057 plan jumps above 1 kcal/mol carry 2130.3 of 3461.0; 16371 of the 17361 plan lines (3431.3 of 3461.0
kcal/mol) are N...H-O hydrogen moves where the log printed the plan line (903 lines not printed; 87 other H; 0 heavy-atom plan changes; Q19 rule).
Event distribution Q21 B0 (measured events, n = 10378): 90 % have abs(dE) < 0.05 kcal/mol; begin_form median 0.0000, max 0.38; undo median 0.0019 / max 25.3; plan median 0.0085 / p90 0.51 / max 106.2;
begin_break max 26.6 (19 term-resolved events carry 54.2 kcal/mol). Event shares by count in B0: begin_form 33.1 %, undo 30.6 %, plan 24.9 %, complete or plan 5.3 %, begin_break 4.8 %.
Printed complete_* master events in Q21: B0 151 (63 form, 88 break), B0Xh 115; their jumps are inside the "complete or plan" column (upper bound 77.4 and 18.9 kcal/mol).

## Result 2: terms of the term-resolved events (bond events with a REACT_EVT line)

| cell | term-resolved events (n) | their sum / share of all jumps | bond | Coulomb + remainder | topology wide (narrow) | other | runs with topology > 50 % | verdict (a) term-resolved | verdict (b) all jumps |
|---|---|---|---|---|---|---|---|---|---|
| Q21 cl_w30 B0 | 1787 | 149.3 / 11.3 % | 28.6 % | 59.5 % | 11.6 % (9.1 %) | 0.4 % | 0 of 30 | bond/Coulomb | mixed |
| Q21 cl_w30 B0Xh | 1806 | 108.7 / 7.9 % | 33.5 % | 64.8 % | 1.3 % (0.4 %) | 0.4 % | 0 of 30 | bond/Coulomb | mixed |
| Q19d cl_w30 B0-type | 321 | 39.6 / 12.0 % | 65.5 % | 33.4 % | 0.9 % (0.1 %) | 0.2 % | 0 of 6 | bond/Coulomb | mixed |
| Q19d h3o_w30 B0-type | 429 | 10.2 / 13.6 % | 10.9 % | 87.1 % | 0.6 % (0.2 %) | 1.3 % | 0 of 6 | bond/Coulomb | mixed |
| Q24a CH3NH- 1000 K V1a | 726 | 15.4 / 0.4 % | 23.1 % | 71.3 % | 0.2 % | 5.4 % | 0 of 30 | bond/Coulomb | mixed |
| Q24a CH3NH- 800 K V1a | 708 | 3.9 / 0.1 % | 0.0 % | 73.9 % | 0.3 % | 25.8 % | 0 of 30 | bond/Coulomb | mixed |
| Q19a CH3NH- 800 K V1a-type | 261 | 226.3 / 26.6 % | 54.0 % | 39.7 % | 6.1 % (5.1 %) | 0.2 % | 0 of 9 | bond/Coulomb | mixed |
| Q19gas ethane 3000 K B0 | 52 | 65.7 / 81.4 % | 72.7 % | 22.9 % | 4.0 % (3.8 %) | 0.4 % | 0 of 6 | bond/Coulomb | bond/Coulomb |
| Q19gas CH3NH2 3000 K B0 | 31 | 21.4 / 100 % | 0.0 % | 0.3 % | 99.1 % (99.1 %, angle) | 0.6 % | 1 of 5 | topology | topology |
| Q19gas urea trimer 3000 K B0 | 286 | 38.0 / 99.9 % | 29.7 % | 11.2 % | 55.7 % (55.7 %, torsion) | 3.4 % | 1 of 6 | topology | topology |
| Q19gas urea trimer 3000 K V1a-type | 453 | 71.5 / 100 % | 27.8 % | 10.2 % | 59.2 % (59.2 %) | 2.8 % | 2 of 9 | topology | topology |

Per kind (term-resolved, Q21 B0 / B0Xh): undo_revert (n = 1741 / 1763, 93.9 / 86.5 kcal/mol): bond 20 / 23 %, Coulomb + remainder 64 / 76 %, topology 15 / 1 % (the 14 % angle of B0 stay below 50 % in every run: 0 of 30 runs have topology above 50 % of their term-resolved sum); begin_break (n = 19 / 14, 54.2 / 20.9): bond 42 / 74 %, Coulomb + remainder 52 / 23 %, topology 6 / 3 %. In the neutral boxes the undo events are Coulomb + remainder
(94-100 %) with sums of 0.5-6 kcal/mol, so the value of the "Coulomb" share rests on the Coulomb column and the remainder in about equal parts (e.g. Q24a B0: coul 49 %, remainder 48 %).
Plan changes and the complete-or-plan column are not term-resolved: in Q21 B0 they are 88.7 % of the sum (82.8 + 5.9), so the term statement covers 11.3 % of the jumps.
Gross shares (sum abs(t_i) / sum of all, sensitivity) are lower in the cells with a topology share: Q21 B0 2.3 % instead of 11.6 %, urea trimer 42-47 % instead of 56-59 %; the verdicts do not change.

## What is and is not shown
- Shown (n as given): the largest part of sum abs(dE_jump) in the Cl-/H3O+ and CH3NH- boxes comes from rebuild lines without a bond change. For Q24 their dE equals the printed plan-change jump
  in 99.7 % of the lines (n = 43870); for Q21 the same signature is used without a printed plan line.
- Not shown: which terms a plan change moves. Reading of the code, not a measurement: variants are full react instances with fixed EEQ constraint groups (REV_GFNFF_REACT_FRAG_ENSEMBLE.md), i.e. a plan change
  switches between charge assignments of one bond topology, which points at charge-dependent terms; whether bond, angle or HB terms move was not checked.
  A per-term plan jump needs component output of the blend (an env switch in the code; not done).
- The "complete or plan" class cannot be split: 5.9 % (B0) and 1.4 % (B0Xh) of the Q21 sum.
- Counter-question: which measurement would refute "plan changes dominate Q21"? A printed plan line whose dE differs from the no-bond rebuild line; the 0.3 % mismatches (115 of 43870) are all in Q24a and Q19a with the plan class
  still on the same side, and Q21 itself has no printed plan line to test. Plan share without the ambiguous class (lower bound): 82.8 % (B0) and 90.6 % (B0Xh).
- Anchor check: the starting statement that Q21 sums are bond events was not assumed; the first attribution rule (94 % unattributed) was dropped before any share was read (late decision 1).

## Meaning for a continuous replacement of the corner blend (described, not judged)
The corner blend (2^k topology corners) acts in the begin, undo and completion events. In Q21 B0 these are 17.3 % of the sum (undo 7.2, begin_break 4.1, begin_form 0.1, complete-or-plan at most 5.9), in Q24a V1a 0.4 %.
Within the term-resolved part of these events, angle + torsion + inversion carry 9.1 % (B0) and 0.4 % (B0Xh) in Q21 and 0.0-6.5 % in the other solution cells, i.e. in Q21 B0 about 1.0 % of the whole sum
(9.1 % of 11.3 %; with HB and repulsion lists 1.3 %). A bond-order-continuous angle and torsion would act on this share. Only the neutral gas phase at 3000 K shows angle or torsion as the main carrier (CH3NH2, urea
trimer; sums 21-72 kcal/mol over 6-9 runs, in 1-2 runs each). The plan-change jumps belong to the ensemble selection of the charge variants, which is not part of the corner blend, and stay as they are under such a replacement.

## Limits
- One protocol per cell (2000 K NVT 2 ps for the Cl-/H3O+ boxes, 800/1000 K for CH3NH-), one start structure per system, one binary per series; Q21 n = 30 per arm, Q19 n = 3 seeds per arm (cells pooled by arm family: B0-type = B0 + B0Xh, V1a-type = V1a + V1aXh + V1aXhS).
- The V1a arms pool arms that differ in switches; their shares are not a statement about one arm. Q24a V1a is a known plan-change storm (Q24, about 550-670 plan changes per run); its 99.9 % plan share is a property of that arm.
- Attribution is by log order and counts, not by identifiers; 46 of 85664 steps and 1 event are unattributed (0.0-0.1 % of the sum in each cell).
- The jump is measured at one geometry (before/after of the rebuild); it is the discontinuity of the surface, not the energy change of the trajectory, and not the force jump.
- Q25, Q13 and Q14 logs were not evaluated (series with other protocols); Q10 logs have no REACT_EVT lines.
- Human production testing is pending; the interpretation of the plan class for Q21 rests on the signature validated in Q24a and Q19a.

## Late decisions (also in PREREG.md)
1. Attribution key changed from the FRAGENS lines to the bond-line signature and the V / MV / M policy (first rule: 94.0 % of the Q21 B0 sum unattributed); decided before any share was read.
2. Steps with printed complete_* events and rebuild lines without bond lines form the class "complete or plan".
3. Per-class term shares and `q41_extra.py` (concentration) added after the first tables; registered rules unchanged.
4. No short run: no switch prints plan-change terms.
