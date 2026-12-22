# RWP-Q Q56: counter-ion placement without the carbenium defect, pre-registration (Dec 22, 2026)

AI-generated (Claude), not reviewed. Written after Q55 (`docs/REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md`, commit
`dfb385ad`) and BEFORE any source change and any run of a binary with the amended rule. No measurement was made for Q56 before
this file; the only inputs are the Q55 numbers and the geometries. sha256 in `PREREG.sha256`. Energies kcal/mol.

## 1. Defect and options

Q55 defect: BH76 clch3clts and fch3fts become X- CH3+ X- (revgfnff BH76 26.97 -> 31.28, gfnff 48.50 -> 61.79, n = 76),
because the acceptance test counts open shells and a carbenium ion is closed shell like an ammonium ion.

| Option | Reading | Decision before the build |
|---|---|---|
| sign guard | Q' must keep the sign of Q | rejected (Q55): refuses an anion-rich cluster, the target case |
| (a) host | the positive rest charge may only go to a fragment that holds an atom able to carry it | **built**: element based, a property of the corner's groups (no bond list, continuous through the existing corner blend), costs nothing |
| (b) contact | a halogen inside the bonding window of a heavy atom is not a free ion | **built** on top: covers the case (a) cannot see, a leaving group at a carbon whose fragment holds N or O |
| (c) energy | IE(host) - EA(X) - Coulomb(r) against the neutral description | rejected: the ionisation energy of a FRAGMENT is not atomic data; it would need a table per fragment class or GFN-FF's own charge-state energies, which are not on one scale (Q55 4.1: ion pair +99 to +178 above the neutral description) |

## 2. Rule (amendment of the Q55 rule; same switch `-gfnff.frag_charge_counterion`, default false)

```
(a) host filter, in every corner:
    host(g) = group g holds an atom of group 15 or 16 (N, P, As, Sb, Bi, O, S, Se, Te) or a metal (PeriodicTable::getMetalType > 0)
    if Q' > 0: the |Q'| positive units are placed (old rule) over the rest groups with host(g) only; every other rest group stays 0;
               no host group: the corner keeps the old placements
    if Q' <= 0: as in Q55 (no filter)
(b) contact guard, per isolated halogen / alkali atom X:
    partners = atoms j that are neither H nor a metal, s_Xj = r_Xj / r_thr(X, j)  (pass-1 bond threshold, as the charge window)
    lambda_X = prod_j L(s_Xj),  L = smootherstep from s = 1 (0) to s = s_c (1);  s_c = frag_charge_counterion_s_max, default 1.25
    lambda_X < 1 gives one more blended contact of the ensemble (2 corners): weight lambda_X  -> X is a free ion (rule as above),
                                                                       weight 1 - lambda_X -> X is not pre-assigned (old rule)
    at most 4 such contacts (the lowest lambda first; a dropped one counts as free, warning once)
    corners that end with identical placements are evaluated once (so a guard that changes nothing leaves the result bitwise)
```

- s_c = 1.25 is not fitted: it is the window end the code already uses for a stretched heavy-atom bond
  (`react_frag_heavy_split_s_max`). Expected geometry (estimate from covalent radii, not measured): SN2 transition states
  s about 1.0 to 1.1; N-H...Cl and O-H...Cl ion pairs s(N...Cl), s(O...Cl) about 1.35 to 1.5. `s_max <= 1` switches (b) off.
- Known limits, stated before the measurement: a salt of a pure hydrocarbon cation (tert-butyl, trityl, tropylium) is no longer
  made an ion pair (stays as without the switch); nothing mirrors (a) for a negative rest charge; all-or-nothing per corner
  remains; inside the window the energy is a blend of the two placements.
- No new class member (the PARAM is read where it is used); plugin ABI stays 54 unless the build shows otherwise.

## 3. Criteria (arms `-method gfnff` and `-method revgfnff`, each with the switch)

| K | Measurement | Passed if |
|---|---|---|
| K-a | BH76 MAD (n = 76), switch on against off, new binary (`q55_k3_detail.py`) | on <= off + 0.005 in both arms (off: revgfnff 26.97, gfnff 48.50); every reaction worse by > 1 kcal/mol is listed |
| K-b | free Cl in the 4 clusters (8 Cl) | each -1.00 +- 0.01, both arms |
| K-c | IL16 (n = 16) and S30L-CI (n = 30) MAD | revgfnff: IL16 <= 38 and S30L-CI <= 7.6; gfnff: IL16 <= 38 and S30L-CI <= 9.57 (Q55 value 9.52 + 0.05) |
| K-d | the Q55 criteria K2a, K5, K6, K7, K8, K9 with the Q55 scripts and limits, new binary | each passes as registered in Q55 |
| K-e | counter-example set of `q56_structs.py` (22 structures, fixed before the build): 8 ION, 13 SAME, 1 GUARD, both arms = 44 checks | 44 of 44; ION: every isolated halogen -1.00 +- 0.01 (Na +1.00 +- 0.01); SAME: gradient dump byte-identical to the switch off; GUARD: abs(E_on - E_off) <= 0.25 abs(E_on(s_max 1.0) - E_off) when the latter exceeds 1 kcal/mol |

K-e list. ION: NH4+ Cl-, CH3NH3+ Cl-, guanidinium Cl- (constructed), H3O+ Cl- (H2O)30, NaCl at 4.0 and 8.0 A, IL16/008, CH3NH3+ with two
Cl- (Q = -1, constructed). SAME: BH76 clch3clts, fch3fts, fch3clts, clch3clcomp, fch3fcomp, fch3clcomp1, fch3clcomp2; constructed
D3h [Br...CH3...Br]- (2.47 A) and [I...CH3...I]- (2.70 A); [Cl...CH3...Cl]- at 4.00 A (outside the window: tests (a) alone);
Cl- H2O; Cl- (H2O)6; tert-butyl + Cl at 3.5 A (limit stated above: expected to stay). GUARD: clch3clts with one H replaced by NH2
(tests (b): the carbon fragment holds a host atom).

Also reported, not decided: K2b (which of the 975 structures move), the other scorecard sets, BH76 with `s_max 1.0` ((a) alone),
K1b and K4 (no change expected; not re-argued).

## 4. Predictions

- K-a: BH76 identical to off (both transition states are rejected by (a); 0 of 76 reactions change). K-b, K-c: Q55 values
  (IL16 33.89 / 35.59, S30L-CI 7.41 / 9.52) if every cation of the 6 + 6 chloride systems holds N, O, S, P or a metal;
  a cation without one loses its gain (not checked beforehand).
- K-e: 44 of 44. Least certain: GUARD (depends on s at the constructed geometry) and SAME for the three transition states
  (needs the "identical corners evaluated once" clause to be bitwise).
- Refutation of the approach: K-a fails although both transition states are rejected, or K-c is lost (a host-less cation
  among the IL16 / S30L-CI chlorides). Then (a) is the wrong discriminator and the report says so.

## 5. Rules

As Q55: no criterion changed after the first run of the new binary; late decisions named; every number with n; one thread per
run; no commit on revgfnff, no push; runs, binaries and copied structures not committed.
