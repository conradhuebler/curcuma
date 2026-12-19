# Q41 pre-registration (written before any evaluation of this study; Dec 19, 2026)

Question: which energy-term types and event kinds carry the react rebuild jumps (dE_jump) of revgfnff b2, and is it the topology
(angle / torsion / inversion / list terms)? Evaluation of existing logs only; no new MD run, no source change, no ORCA, no commit.

## What was looked at before this file (disclosed)
Only the log format: line types and counts of REACT_EV kinds over the Q21 B0, Q24 runs_a and Q19 runs_bgas/runs_d logs, one example
log (Q21 B0 seed 100) read by eye around two jumps (+29.2 kJ/mol without an own event line; #53/#54), the source of
`printReactEventTerms`, `flushReactEvents`, the ensemble event list (`gfnff_frag_charge.cpp`) and the Q10/Q19/Q21/Q24 reports. No number of
this study was computed yet.

## What the logs contain (format facts, checked in source and logs)
- `REACT rebuild #N: K bonds, dE_jump = X Eh` (SimpleMD, one per entry of the calculator event list; Q21 sums |X|). In ensemble runs the list is
  [master events x master weight] + [variant events x variant weight] + [plan change], so a jump line is not always a bond event.
- `REACT_EV <kind> i j Zi Zj s c <M|V0x..>` + `REACT_EVT dE bond angle tors inv brep nbrep coul disp hb over batm` (kJ/mol, instance's own,
  unweighted, after minus before at the same geometry) exist when `CURCUMA_REACT_EVENTLOG` was set (all runs used here, to be verified per cell).
  Kinds: begin_form, begin_break, revert_form_undone, revert_break_undone, complete_form_kept, complete_break_kept, demote_form_undone,
  demote_break_undone. In blended calls the Coulomb column holds the blend remainder (Q8 note, `ff_workspace.cpp:1626`), so "Coulomb" is
  Coulomb + remainder; the residual dE - sum(11 columns) is reported separately.
- `FRAGENS plan change #N ... dE_jump` and `FRAGENS variant react rebuild: ..., weight w, dE_jump (unweighted)`. A plan change has NO term split in
  any log (it is E_blend(now) - sum w_prev E_variant at one geometry).

## Event kinds (fixed mapping)
1. Bond formation = begin_form; 2. bond breaking = begin_break; 3. undo = revert_* and demote_* (demote = snap of a transition when the slots are full;
   reported as sub-row); 4. completion of a transition (complete_*_kept; the "fading well end" has no REACT_EV kind of its own, so it is not observable
   as a separate event and the completion row is the closest log signature, stated as such); 5. plan change of the fragment-charge ensemble, split
   by the Q19 rule (`q19_analyse.classify`: heavy / N...H-O hydrogen move / other H); 6. misclassification: no log signature (needs a reference);
   reported only as "undo of a formation (revert_form_undone)" = a begin that did not complete, NOT claimed as misclassification; 7. unattributed.

## Attribution procedure
Per run, per MD step (block between two `Wall stats`/MD-row lines, else between rebuild groups): rebuild lines in order = master events (M REACT_EV
lines, in order) + variant events (as many as `FRAGENS variant react rebuild` lines, matched in order to V REACT_EV lines) + plan change (a
`FRAGENS plan change` line in the step). Validation, reported per cell: (i) fraction of steps where the counts agree; (ii) for matched events
|dE_rebuild| <= |dE_EVT| (1 + 1e-3) + 0.01 kJ/mol and same sign (weight in (0,1]). Steps that fail (i) go to "unattributed" with their full |dE|;
nothing is forced. Rebuild lines with `n/a` are counted separately (no |dE|).
Term shares: per event |dE_logged| is distributed over the 11 EVT columns + residual by |term| / sum |term|, so shares add to 100 % of sum |dE_jump|
(primary); the gross share sum|t_i| / sum_j sum|t_j| is reported as sensitivity.

## Term groups and the two rules
Bond = bond; Coulomb group = coul (incl. blend remainder) + residual; Topology (registered, wide) = angle + torsion + inversion + hb + brep + nbrep
(the terms whose parameters or interaction lists are generated from the bond list; "list updates" = hb list re-detection and the repulsion pair lists);
Other = disp + over + batm. Sensitivity (narrow): angle + torsion + inversion only.
- "Topology dominates": Topology (wide) > 50 % of sum |dE_jump| of the term-resolved events of a cell.
- "Bond/Coulomb dominates": (Bond + Coulomb group) > 50 %.
- otherwise "mixed". If both exceed 50 % (impossible for disjoint shares), n/a. The rule is applied per cell on the pooled sum; per-run fractions of
  runs with Topology > 50 % are reported next to it. Plan changes and unattributed jumps are not term-resolved: they stay in the denominator of a
  second line ("all jumps") and the rule is stated for (a) term-resolved events only (registered primary) and (b) all jumps with plan changes as own class.

## Cells (all existing runs; n = runs)
- Q21: `runs_B0` seeds 100-129 (n = 30), `runs_B0Xh` seeds 100-129 (n = 30); cl_w30 (q -1), 2000 K NVT, 2 ps, 1 thread. NOTE: Q21 contains no H3O+ box.
- Q19 part d: cl_w30 / h3o_w30 x arms B0, B0Xh, V1a, V1aXh, V1aXhS where present, seeds 42-44 (n = 3 per cell).
- Q24 runs_a: CH3NH- + 25 H2O (mamide_w25) NVT 2 ps, 800 and 1000 K, arms B0 and V1a, seeds 100-129 (n = 30 per cell).
- Q24 runs_c: amide_w30 and mamide_w25 NVE 1 ps, arms B0 and V1a, seeds 100-109 (n = 10 per cell).
- Q19 runs_bgas (gas phase, 1000/3000 K, seeds 42-44, rev arms; GFN2 arm has no react) and runs_a / runs_c (n = 3 per cell) as small cells.
Cells where `REACT_EVT` is absent are reported as "ordered by event kind only, no term split possible" (no new run without asking).

## Metrics per cell
Number of jump lines, sum |dE_jump| (kcal/mol), share of sum |dE| and of the event count per kind and per term group; per-event |dE| distribution
(median, 90 %, max; all measured events and per kind); per-run sum |dE| distribution (median, 90 %, max; check: Q21 B0 median 17.7 kcal/mol, n = 30).
Gross shares of events whose |dE| < 0.05 kcal/mol are reported (the begin events are blends at s = 0).

## Late decisions
Any change after the first result is listed under "Late decisions" in the report; criteria above are not changed.
Item 5 of the task (meaning for a continuous replacement of the corner blend: angle/torsion continuous in the bond order) is described, not judged.

## Late decisions (added after the first results; the criteria above are unchanged)
1. Attribution key. The registered key (rebuild lines = master + variant lines + plan lines, variant lines read from `FRAGENS variant react rebuild`)
   failed on the first run (Q21 B0: 94.0 % of sum |dE| unattributed, 12 % of steps with disagreeing counts) because the FRAGENS lines are printed only
   in part of the steps (verbosity of the blend thread; none in Q21). Replaced, before any share was read, by: a rebuild line preceded by a SimpleMD
   `REACT bond formed/broken ... (t = ` line is a bond event, one without it is a plan change of the ensemble (validated where the plan line
   is printed, see report); bond events are matched in order to the printed REACT_EV lines by the policy V (events of the variant instances, master
   dropped), MV (master + variants) or M (master only), chosen per step by which count equals the number of bond lines; no match = unattributed.
2. Steps with a printed `complete_*` REACT_EV and rebuild lines without bond lines: class "complete or plan (ambiguous)", not split.
3. Added after the first tables: per-class term shares, concentration in the largest events (`q41_extra.py`). Registered rules not touched.
4. No short MD run: no switch prints per-term energies of a plan change (the blended component lines at verbosity >= 2 do not appear in these logs;
   `CURCUMA_FRAGENS_TRACE` prints bookkeeping only).
