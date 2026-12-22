# RWP-Q Q56: counter-ion placement without the carbenium defect (host filter + contact guard), Dec 22, 2026

AI-generated (Claude), machine-tested only; human review and production testing pending. Energies in kcal/mol (kJ/mol in
brackets), charges in e, every number with its n. Follow-up of [Q55](REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md).

- Branch `feature/revgfnff-counterion-placement` (worktree `/home/conrad/src/curcuma_branches/rev_cp`), not merged, not pushed.
  Binary md5 `58c249a6` (not tracked). Rule and criteria fixed before the build: `test_cases/revgfnff_q56/PREREG.md` (commit
  `cf76176f`). Scripts: `q56_structs.py`, `q56_ke.py`, `run_q56.sh`; the Q55 scripts are reused (`Q55_RUNS` = Q56 runs directory).

## 0. Briefing

**Recommendation: keep the amended rule as the opt-in; the BH76 defect is gone, two registered sub-criteria miss narrowly.**

| Option | Benefit (measured) | Cost (measured) | Risk |
|---|---|---|---|
| A (recommended): Q56 rule as built, opt-in | BH76 identical to the switch off (26.97 / 48.50, 0 of 76 reactions change); Cl- -1.00 in 8 of 8; IL16 71.07 -> 33.45 (297.4 -> 140.0); 42 of 44 counter-example checks | S30L-CI gain smaller than in Q55: revgfnff 7.59 (Q55 7.41), gfnff 9.71 (Q55 9.52; registered limit 9.57 missed), off 8.68 / 10.46, n = 30 | a salt of a pure hydrocarbon cation is not made an ion pair (by design, n = 1 checked) |
| B: host filter only (`-gfnff.frag_charge_counterion_s_max 1.0`) | IL16/008 a full ion pair again | a leaving group at a carbon whose fragment holds N is made a free anion again (+109.7 / +52.5 instead of +0.5 / +0.3, n = 1 constructed structure) | no benchmark structure of that class among the 975 |
| C: discard the switch | 0 | Cl- stays +1 in cationic clusters | - |

**Largest uncertainty:** unchanged from Q55: right charges are measured, right energies only through association energies
(IL16 6 pairs, S30L-CI 6 systems) and 250 fs of MD.

## 1. Rule added to Q55 (same switch)

- (a) Host filter: a positive remaining charge is placed only over fragments that hold an atom of group 15 or 16 or a metal;
  without such a fragment the corner keeps the old placements. A CH3 fragment never becomes CH3+.
- (b) Contact guard: an isolated halogen / alkali atom X with a heavy non-metal atom inside `s = r / r_thr` in [1, 1.25]
  (`frag_charge_counterion_s_max`, the window end of `react_frag_heavy_split_s_max`) is blended between "free ion" (weight
  prod L(s)) and "not pre-assigned"; hydrogen and metal partners do not count. Corners with identical placements are
  evaluated once, so a guard that changes nothing leaves the result bitwise.
- Rejected before the build: a sign guard (refuses anion-rich clusters) and an energy criterion IE(host) - EA(X) - Coulomb
  (the ionisation energy of a fragment is not atomic data). No new class member, plugin ABI 54 unchanged.

## 2. Criteria

| K | Result | Verdict |
|---|---|---|
| K-a | BH76 on = off: revgfnff 26.966, gfnff 48.495 (n = 76), 0 reactions changed, none worse by > 1 | passed |
| K-b | free Cl -1.0000 in 8 of 8 (4 clusters), both arms; energies identical to Q55 | passed |
| K-c | IL16 33.45 (revgfnff), 35.16 (gfnff), limit 38, n = 16; S30L-CI 7.592 (revgfnff, limit 7.6), **9.712 (gfnff, limit 9.57)**, n = 30 | **failed in 1 of 4 cells** (gfnff S30L-CI, by 0.14; still below off 10.46) |
| K-d | K2a 1950 of 1950 equal; K5 max 2.9e-8 Eh/A (6 cases, same values as Q55); K6 668 tests, 7 known failures, test 39 passes; K7 drift 0.014 against 0.069 kcal/mol/ps, largest step 0.014 against 0.505 (n = 4 seeds; same numbers as Q55); K8 <= 4.2e-12 Eh (8 of 8); K9 counted CPU fallback, md5 = CPU in 4 of 4 (plugin target rebuilt) | passed |
| K-e | 42 of 44; ION 14 of 16, SAME 26 of 26, GUARD 2 of 2 | **failed** (IL16/008 in both arms: Cl -0.950 instead of -1.00 +- 0.01) |

Reported, not decided: K2b with the switch 1938 of 1950 equal, 12 moved = the 6 IL16 chloride pairs x 2 arms (Q55: 16; the two
SN2 transition states no longer move). WATER27 unchanged. K1b and K4 unchanged (not re-measured beyond K-b; no rule acts there).

## 3. Details

- **SN2 transition states** (K-e SAME): clch3clts, fch3fts, fch3clts and the constructed [Br...CH3...Br]-, [I...CH3...I]- are
  byte-identical to the switch off in both arms (n = 5 x 2), also with the guard off: the host filter alone removes the Q55
  defect. [Cl...CH3...Cl]- at 4.0 A (outside the window) likewise (n = 1 x 2). The four X- + CH3X complexes, Cl- + H2O and
  Cl- (H2O)6 are unchanged, free halide -1.00 (n = 6 x 2).
- **What only the guard catches** (K-e GUARD, n = 1 constructed): clch3clts with one H replaced by NH2. Guard off: Cl-, CH2NH2+, Cl-
  with +109.7 (gfnff) / +52.5 (revgfnff) against off; guard on: +0.54 / +0.26.
- **IL16/008** (the failed K-e case): the chloride sits 2.65 A above a ring carbon of the imidazolium cation (N...Cl 3.13 A; the
  other five pairs have N...Cl 2.83 to 2.87 A and no C closer than 3.40 A). That contact is inside the window, the pair is
  blended (Cl -0.950; pair error -125.2 -> +9.6 instead of +16.6 in Q55, revgfnff). The pre-registered estimate "ion pairs have
  s >= 1.35" does not hold for this geometry. IL16 as a set moves 33.89 -> 33.45.
- **S30L-CI 25 and 26** (the missed K-c cell): tetracationic host with 4 Cl- and a hydrocarbon guest (C18H12). In Q55 the +4 was
  weighted over placements that also charged the guest; the host filter excludes the guest, the +4 sits on the host alone.
  Errors -0.1 / +0.6 (Q55) -> -3.4 / -3.0 (gfnff), off -5.1 / -5.0. The Q55 value was partly a mixture with a guest cation.
- **Ion pairs kept** (K-e ION): NH4+ Cl-, CH3NH3+ Cl-, guanidinium Cl-, H3O+ Cl- (H2O)30, NaCl at 4.0 and 8.0 A, and CH3NH3+ with two
  Cl- (Q = -1, the case a sign guard would break): halide -1.00, Na +1.00 (n = 7 x 2).
- **Limit by design** (K-e SAME, n = 1): tert-butyl + Cl at 3.5 A stays as without the switch (no host atom).

## 4. Late decisions and side effects

1. K-e structures were fixed with the pre-registration; no structure was replaced after the run.
2. The rule was not changed after the measurement (window end 1.25 kept although IL16/008 fails with it).
3. Side effect on the main checkout: `external/` of this worktree is a symlink to the revgfnff checkout; every `cmake`
   configure re-populates the FetchContent directories there (pinned commits; fmt, LBFGSpp, CxxThreadPool, ripser, cpp-d4,
   eigen, ulysses). One CPU build failed once because a second configure ran at the same time; it was repeated.

## 5. Not tested

As Q55 section 7; in addition: the guard in `topology_mode react` beyond the K7 system (no contact inside the window there,
same trajectories as Q55), more than 4 guarded ions, alkali atoms as guarded ions, a negative rest charge on a group without
an anion site (no mirror of the host filter), S, P, Se hosts (only N and O occur in the data).

## 6. Decisions for the operator

1. Accept the Q56 rule as the opt-in (option A), with the two narrow misses (K-c gfnff S30L-CI 9.71 against 9.57; K-e 42 of 44)?
2. Window end of the guard: keep 1.25 (IL16/008 blended at C...Cl 2.65 A) or lower it; any value is a choice, the data hold
   one structure on each side (008 at s inside the window, the aminated transition state near s = 1).
3. Hydrocarbon cations (trityl, tropylium): leave them out, as built?
