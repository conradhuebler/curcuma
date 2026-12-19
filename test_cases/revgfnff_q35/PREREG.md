# RWP-Q Q35: pre-registration, variants of the onium counter-ion check (acceptor and charge-state readings)

Written 2026-12-19, before any code change and before any measurement of a variant. The criteria below are fixed. A
decision taken later is listed as such in the report. Short version: `docs/REV_GFNFF_Q35_ONIUM_VARIANTS_PREREG_2026-12-19.md`.
Predecessor: `test_cases/revgfnff_q34/PREREG.md`, report `docs/REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md`.
Energies in kcal/mol, kJ/mol in brackets. n is given with every number.

The feasibility probes of section 7 used a copy of the Q34 binary (`curcuma_eeaba8bb`, md5 eeaba8bb21c7c5a519183738bfb3f1b2,
2 threads at most). They show which structures each variant can reach. They do not evaluate any variant. No variant exists
in code yet.

## 1. Problem

Condition (d) of the onium rule (`FFWorkspace::prepareShareCaps()`) reads any odd-electron component of an even system as
the cation of an ion pair. Radical pairs (H3O + H, NH4 + H) and the collapsed methanol dimer (frame 1848) therefore get the
onium share cap X >= 1. The Q34 counter-ion check (`-gfnff.rev_share_onium_counterion true`, called `en` below) removes
these cases (K1, K2 met). It failed K3 for two reasons. At WCPT18/ts6h2o the partner is the hydrocarbon fragment C3H5,
which the EN > carbon acceptor test does not see (WCPT18 MAD 24.88 -> 28.38 [104.1 -> 118.7], n = 18). At the n2h7
proton-transfer scan (charge +1) the largest forward step goes from 5.15 to 10.57 [21.5 -> 44.2], n = 1 scan.

## 2. Variants

### 2.1 Common definitions (unchanged from Q34)

For each corner (static topology: the one bond list; react: every slot and every frag-ensemble variant instance):

```
centre[i]  = onium candidate after (a)-(c) (N with 4 / O with 3 partners; F with 2 for the halonium rule)
components c of the corner bond list:
  Qf_c   = lround(sum_{i in c} q_topo_i)            (phase-1 topological charges)
  e_c    = sum_{i in c} Z_i - Qf_c                   (electron count of the component)
  hasC_c = exists i in c with centre[i]
PC        = { c : hasC_c and Qf_c < 1 and e_c odd }  (cation-by-parity components)
Q_tot     = lround(sum_{all i} q_topo_i)             (= system charge through the EEQ constraint; implementation asserts it)
partner_en(c)  = !hasC_c and Qf_c <= 0 and e_c odd and exists i in c: PAULING_EN(Z_i) > PAULING_EN(C)   [Q34]
partner_any(c) = !hasC_c and Qf_c <= 0 and e_c odd and exists i in c: Z_i > 1
partner_q(c)   = !hasC_c and e_c odd and exists i in c: Z_i > 1                                          [no sign test on Qf]
count(p)  = number of components with p(c) true
centre i keeps its flag  <=>  Qf_comp(i) >= 1  or  (parity_ok and e_comp(i) odd)
```

The halonium rule uses the same `parity_ok`, with centre = halonium F or onium centre (as in Q34).

### 2.2 The modes

All variants are values of the existing switch. No new switch is added.

| Mode | Variant | parity_ok | Parameters | Kind of switch |
|---|---|---|---|---|
| `off` (= legacy `false`) | b2 | true | 0 | none |
| `en` (= legacy `true`) | Q34 | count(partner_en) >= \|PC\| | 0 (EN of carbon from the element table) | parity per component, element test per atom |
| `any` | V-a | count(partner_any) >= \|PC\| | 0 | parity per component, atom test Z > 1 |
| `en_noparity_charged` | V-b1 (literal reading of "parity only in neutral systems") | Q_tot != 0: false; Q_tot == 0: as `en` | 0 | plus system charge state |
| `en_neutral` | V-b2 (check only in neutral systems) | Q_tot != 0: true; Q_tot == 0: as `en` | 0 | plus system charge state |
| `any_neutral` | V-c = V-a + V-b2 | Q_tot != 0: true; Q_tot == 0: as `any` | 0 | system charge state, parity, Z > 1 |
| `any_q` | V-d (own analysis, section 2.3) | count(partner_q) >= \|PC\| | 0 | parity and charge per component, Z > 1; no system-wide switch |

Physical reading and known blind spots:
- `any` (V-a): any heavy atom can hold the extra electron (carbanion, BH4-, amide). The H atom still cannot, which keeps
  K1 and frame 1848 excluded. Blind spot, accepted: a hydrocarbon radical (CH3, C3H5) next to an onium radical counts
  as an ion pair (false positive). Ammonium hydride NH4+ H- counts as a radical pair (false negative).
- `en_noparity_charged` (V-b1): in a charged system only the charge route Qf >= 1 grants the cap. This is the literal
  reading of the request. Section 7.3 shows that it gives the same result at n2h7 as `en`, so it cannot answer the n2h7
  question.
- `en_neutral` (V-b2): the Q34 check applies only when the system is neutral. Charged systems keep b2.
- `any_neutral` (V-c): V-a in neutral systems, b2 in charged ones.
- `any_q` (V-d): suppose the fragment charge of a charged system sits on the "wrong" fragment (NH3 with Qf = +1 next to
  NH4 with Qf = 0). Then the odd, centre-free, positively charged component is the hole partner of the odd onium component.
  Electron parity pairs them, whatever the sign. V-d drops the sign test, so charged and neutral systems use one rule.
  Blind spot: it accepts a radical-cation-plus-radical description (NH3+. + NH4.) as an ion pair. In that placement b2 grants
  two caps: N of NH3+ by the charge rule (cap 1.0 seen in the dump, section 7.3) and N of NH4 by parity. V-d keeps this
  possible double budget. So do V-b2 and V-c.

### 2.3 Why V-d and not another alternative

The probes show that the n2h7 cost of `en` sits in a corner where the positive fragment charge is on the NH3 fragment
(section 7.3). A per-component test that accepts this placement is the smallest change that keeps n2h7. It needs no
system-wide charge condition. Two alternatives were rejected. Fable C-1 (budget from the group charge, parity clause
removed) needs ionpair perception as default (C-2). That is a larger change, and Q34/M9 measured costs for it outside
this question. Requiring the partner to be within a distance was also rejected, because it needs a new length parameter.

### 2.4 Switch, PARAM and ABI

- PARAM `rev_share_onium_counterion` changes from Bool to String, default `off`. Accepted values: the modes above. A JSON
  bool is also accepted (`true` = `en`, `false` = `off`), so Q34 command lines, `-export_run` files and `cli_gfnff_38` keep
  working. An unknown value is an error. The hardcoded fallback is `off`, and `gfnff_param_fallbacks` must agree.
- `RevSettings::share_onium_counterion` (bool) becomes `int share_onium_counterion_mode` (0..6). One layout change, so
  the plugin ABI goes 50 -> 51. Every new value of the existing switch costs the same single bump. A new switch for the charge
  axis would also cost one bump, plus a second PARAM and its fallback, so one mode switch is the smallest effort. GPU:
  any mode other than `off` is a counted CPU fallback (as Q34).
- `Q_tot` is computed from the topological charges inside `prepareShareCaps()`, so no new field is needed for it.

## 3. Measurements and acceptance criteria

Binaries: REF = `test_cases/revgfnff_q34/curcuma_ref_431ed077` (b2 state, md5 431ed077); Q34 = `test_cases/revgfnff_q35/
curcuma_eeaba8bb` (md5 eeaba8bb); NEW = `release_m/curcuma` after the change (md5 in the report). Arms: "b2" = `-method
revgfnff`, "off" = b2 + `-gfnff.rev_share_onium_rule false`, "var" = b2 + `-gfnff.rev_share_onium_counterion <mode>`.
K1-K7 are the Q34 criteria, unchanged in wording and thresholds. Each variant is judged on its own. A variant passes only
if every criterion holds. The result may be negative for all of them.

- **K1** radical pairs (n = 2, M8 geometries, `q34_measure.py k1`): var: dE(XH_{n+1} + H -> XH_n + 2 H) equals "off" within
  0.01 kcal/mol for H3O + H and NH4 + H (both negative).
- **K2** the 26 ORCA MD frames of M6 (22 non-trivial, r2SCAN-3c, relative to frame 0 of each run): MAD(var) <= MAD(b2), and
  |err(var)| <= |err(b2)| at frame 1848.
- **K3** scorecard (`scripts/revgfnff_scorecard.py`, axes pa, holdout, sentinel, pt, sugar, bitwise, time; no MD), variant
  NEW + var, base REF + b2. Rule B (MAD <= base + 0.05 kcal/mol) must hold on every sentinel set (AHB21 CHB6 IL16 PA26
  PArel BH76 W4-11 S66 PCONF21 SCONF) and on PX13 and WCPT18. A set that meets rule A under the base must still meet it.
  PA anions/cations and both hold-outs must not be R. PT fwd and bwd must be G or =. Sugar must be G or =.
- **K4** the 38 onium structures (IL16 24, S30L-CI 6, PArel 4, PA26 2, RSE43 1, WATER27 1): the number with OverCoord < 1
  under var is >= the number under b2, and >= 31.
- **K5** FD of the assembled surface (`-dump_gradient` vs central differences of `-sp`, h = 1e-4 A, every coordinate) for
  NH4 + H, frame 1848 and acetate-ammonium-6a. For modes `any`, `any_neutral` and `any_q`, also P3 (NH4 + C3H5, 13 atoms).
  max |analytic - FD| <= max(1e-6 Eh/A, 1.5 x the b2 value of that structure).
- **K6** ctest `cli_gfnff_*` and `gfnff_param_fallbacks` in release_m with CURCUMA=release_m/curcuma: 100 % pass.
  `cli_gfnff_38` is extended by one check per new mode (NH4 + H var == off within 1e-10 Eh), by legacy `true` == `en` (md5),
  and by one positive control (var == b2) for the `any*` modes.
- **K7** bitwise: (a) mode `off`: 975 structures x 2 single points (bw975 wrapper, md5 of `-dump_gradient`), REF vs NEW:
  0 differences, 0 missing. (b) Backward compatibility: NEW with `en` and with legacy `true` vs Q34 binary with `true` on
  the same 975 structures: 0 differences.
- **K8** (new):
  - (a) Gap to the reference: |err1848(var)| <= |err1848(en)| + 0.05 and MAD22(var) <= MAD22(en) + 0.05, with the Q34
    values err1848(en) = -212.5 [-889] and MAD22(en) = 50.25 [210.2]. The variant must keep the Q34 gain. The remaining gap
    (frame 1848 err and MAD22 under var) is reported as information. On these frames var cannot go below "rule off", so a gap
    of about 212 kcal/mol stays by construction.
  - (b) Positive controls, at least 4 new radical pairs with a carbanion-type partner, all must hold. Constructed as in
    `q35_probe_controls.py`: neutral, spin 0, partner 6 A along -z.
    - P2 H3O + C3H5. C3H5 is the allyl fragment cut from WCPT18/ts6h2o, atoms 1, 2, 3, 4, 6, 10, 11, 12.
    - P3 NH4 + C3H5.
    - P4 NH4 + CH3 (planar, C-H 1.08 A).
    - P6 H3O + CH3.
    - P5 NH4 + BH4 (B-H 1.24 A). BH4- is the second named blind spot.
    - P1 WCPT18/ts6h2o itself.
    The condition: E(var) == E(b2) within 1e-8 Eh in all six. Negative controls N1 NH4 + H, N2 H3O + H, frame 1848 and
    r2 MDmin: E(var) == E(off) within 1e-8 Eh. The modes `en`, `en_noparity_charged` and `en_neutral` fail K8(b) by
    construction (section 7.4). This is a registered prediction, not a reason to drop the criterion. For the ctest
    (K6), P3 and P4 are built from library structures (`ammonium.ideal-td` plus an allyl/methyl fragment added through
    `scripts/structlib.py add` with GMTKN55 provenance). The library has no allyl or methyl radical yet.

Criteria are not changed after the data. Any decision taken after measurement is reported as late.

## 4. Power and what is not decidable

- K1: n = 2 constructed systems. K2: 22 frames, of which 2 change under any check mode: frame 1848 and r2 MDmin. Both are
  from run r2 and have the same component pattern (section 7.2). That makes one independent configuration.
- K3: of 975 scorecard structures, 19 neutral ones reach the onium rule through a multi-component corner: IL16 12,
  PX13 2, WCPT18 5 (ts1, ts3, ts6, ts7, ts9h2o). Charged structures: 24 of 280 reach the rule, all through Qf >= 1 with one
  fragment, so 0 use the parity route on fresh topology. PT: 1 of 7 systems (n2h7) is touched. K3 can only detect harm
  at ts6h2o and n2h7.
- A pass of `any_neutral` or `any_q` is predicted to be bitwise b2 on the whole scorecard. A pass then shows "no harm in the
  sets". Any gain rests on K1 and K2: 4 structures, 2 of them constructed, n = 1 per structure.
- Not decidable with these data:
  - Whether the onium cap is physically right for the five WCPT18 TS and the two PX13 TS. There is no per-TS reference
    decomposition.
  - Whether V-c or V-d is the better rule. They differ only in charged corners with a parity cation. In the data this
    occurs only in n2h7, n = 1 scan, where both are predicted to equal b2.
  - Whether the false positives of `any*` (a real radical pair with a hydrocarbon radical) or the possible double budget at
    n2h7 cost energy against a reference. No ORCA run is part of this work, and the positive controls test the mechanism
    only.

## 5. Decision tree (fixed now)

1. No variant passes K1-K8: report negative. The failed modes are deleted in the same change (dead code rule). The
   operator decides whether the Q34 switch `en` stays (then marked `INACTIVE (date): failed K3 in Q34 and Q35, switch` with a
   TODO entry) or is deleted. The AI recommendation, fixed now: delete, since two registrations failed.
2. Exactly one variant passes: it stays as an opt-in mode, the other new modes are deleted, and the report names it as a
   preset candidate. Whether it enters `b2` or a new preset is an operator decision. The AI does not change the preset.
3. Several pass: all passing modes are reported. Tie-break recommendation, fixed now: the mode with fewer structures
   differing from b2 over K3, K4 and K8(b). If that number is equal, `any_q` is recommended (one rule for all charge states,
   no system-wide switch). The non-recommended passing modes stay until the operator decides.
4. A variant that passes K1-K7 and fails only K8: it counts as failed (step 1). The report states this separately.
5. Falsification of the predictions of section 7 is reported whatever the verdict. Two examples: a check mode changes a
   scorecard structure outside the en-changed set, or `any_q` changes n2h7. Such a result means the monotonicity argument
   or the n2h7 deduction is wrong. It is a bug suspect before it is a result.

## 6. Costs

- Code (Opus agent, one session): mode parsing with bool compatibility, `parityCounterionsPresent()` with a partner
  predicate and the Q_tot gate (both loops), PARAM and fallback, ABI 50 -> 51, GPU fallback message, `cli_gfnff_38`
  extension, two library structures. Estimate: about 80 changed lines in src and 40 in the test.
- Build: release_m, `gfnff.h` touched, so a wide rebuild (estimated 15-30 min at -j4). The CUDA/ROCm plugins must be rebuilt
  for the ABI bump before a GPU user runs (counted fallback, no device code change).
- Measurements (Sonnet agent): about 3,500 single points per mode (K1 8, K2 52, K4 76, K5 about 300, K7 1950 + 975, K8 20,
  scorecard about 1400 + 14 carried scans). The 975-structure probe took 20 s wall for 2925 points on 2 workers, so about
  1-3 min CPU per mode and below 30 min for all six modes including the scorecard. ctest `cli_gfnff_*` takes a few minutes.
  No ORCA run, no MD.

## 7. Feasibility probes (before any code; existing binary md5 eeaba8bb; run files in this directory)

Each probe is an arm of the existing binary (`b2`, `en`, `off`). No variant was run.

### 7.1 Which structures can a variant reach (`q35_probe_firing.py`, `probe_firing.log`)

975 structures x 3 arms, fresh topology, 0 missing.
- Neutral (n = 695): the rule fires (b2 != off) in 19 structures, 18 of them with 2+ GFN-FF fragments. ts7h2o has
  1 EEQ fragment but 2 corner components. `en` changes 1 structure: WCPT18/ts6h2o, +81.61 [+341.5] total energy, which
  equals the barrier change 50.31 -> 131.92 of Q34.
- Charged (n = 280): the rule fires in 24, all with one fragment, so all through Qf >= 1. `en` changes 0.

Monotonicity argument: for `any`, `any_q`, `en_neutral` and `any_neutral`, the set of corners with parity_ok is a superset
of that of `en` in every corner. Their change set relative to b2 is therefore a subset of the `en` change set: ts6h2o, the
n2h7 scan, K1, frames 1848 and r2 MDmin, and the controls. `en_noparity_charged` is outside this chain. In charged corners it
removes every parity-only centre. On fresh topology that is 0 of 280 structures. In react variants it is not determinable
with the existing binary; the upper bound is the 7 PT scans.

### 7.2 Corner components (`q35_probe_components.py`, `probe_components.log`, Qf = 0 assumed for neutral systems)

| Structure | Cation-by-parity component | Partner component(s) | en | any | any_q |
|---|---|---|---|---|---|
| frame 1848, r2 MDmin | CH3O (centre O1) and CH5O (centre O7) | none centre-free | drop | drop | drop |
| WCPT18/ts6h2o | H3O | C3H5 (C, H only) | drop | keep | keep |
| WCPT18/ts1, ts3, ts9, ts7h2o | H3O | CHO2 / C2H3O / C2H3S / CHOS | keep | keep | keep |
| PX13/nh3_2_ts, nh3_4_ts | NH4 | NH2 (+ 2 even NH3) | keep | keep | keep |
| IL16/144, IL16/227 | C2H8N | C2F2HO2 / Cl | keep | keep | keep |

### 7.3 n2h7 (`q35_probe_n2h7.py`, runs in `runs/`)

- Reproduced: forward en - b2 = +3.40, +13.26, +5.53, +0.52 at frames 4-7 [+14.2, +55.5, +23.1, +2.2]. Backward: +2.68,
  +8.12, +6.33, +1.49 at frames 6-9. All other frames are 0. n = 1 scan.
- With `react_frag_charge_ensemble` off, forward en == b2 (max 0.0, 16 frames). The forward cost lives only in the
  frag-ensemble variant instances, which print nothing at verbosity 0.
- Backward without the ensemble, en - b2 = +149.8 at frame 0, falling to 0 at frame 10 [+626.8]. Here the main instance
  shows the placement: `CURCUMA_SHAREDUMP` gives N1 (3 partners) cap 1.0 and N6 (4 partners) cap 1.0. The +1 sits on the
  NH3 group, and the NH4 group gets its cap only through parity. NH3 with Qf = +1 has e = 9, odd, so it fails the
  `Qf <= 0` test of `en` and `any`.
- Deduction (not a measurement of the variants): `any` and `en_noparity_charged` give the `en` result at n2h7 (+13.3
  forward, PT fwd R). `en_neutral` and `any_neutral` give b2 by construction. `any_q` gives b2 if every corner that costs
  under `en` has this placement. That holds for the main instance backward; for the ensemble variants it is inferred, since
  no dump prints the per-variant Qf.

### 7.4 Constructed controls (`q35_probe_controls.py`, `probe_controls.log`), E(arm) - E(off), n = 1 each

| Case | b2 - off | en - off | prediction any / any_q | prediction en-based modes |
|---|---|---|---|---|
| P2 H3O + C3H5 | -130.42 [-545.7] | 0.00 | = b2 | = off |
| P3 NH4 + C3H5 | -151.43 [-633.6] | 0.00 | = b2 | = off |
| P4 NH4 + CH3 | -151.43 [-633.6] | 0.00 | = b2 | = off |
| P5 NH4 + BH4 | -151.43 [-633.6] | 0.00 | = b2 | = off |
| P6 H3O + CH3 | -130.42 [-545.7] | 0.00 | = b2 | = off |
| C1 NH4 + OH (en partner) | -151.43 | -151.43 | = b2 | = b2 |
| N1 NH4 + H | -151.43 | 0.00 | = off | = off |

The controls separate the modes: the parity route is active in b2 in every case. The size of the cap (130 to 151 kcal/mol
per centre at 6 A) is not checked against any reference.

### 7.5 Expected outcome per mode (predictions, not criteria)

| Mode | K1 | K2 / K8a | WCPT18 | PX13 | PT n2h7 | K4 | K8b | Predicted verdict |
|---|---|---|---|---|---|---|---|---|
| `en` (Q34) | met | met: 50.25, -212.5 | 28.38 | 102.52 = | fwd R | 0 changed | fails | fail (measured in Q34) |
| `any` V-a | met | met | 24.88 = | = | fwd R (deduced) | 0 | met | fail (PT) |
| `en_noparity_charged` V-b1 | met | met | 28.38 | = | fwd R (deduced) | 0 | fails | fail |
| `en_neutral` V-b2 | met | met | 28.38 | = | = b2 | 0 | fails | fail (WCPT18, K8b) |
| `any_neutral` V-c | met | met | = | = | = b2 | 0 | met | pass, scorecard bitwise b2 |
| `any_q` V-d | met | met | = | = | = b2 (contingent, 7.3) | 0 | met | pass if the deduction holds |

What would refute the predictions:
- Any scorecard structure outside {ts6h2o, n2h7} changing under a mode of the monotone chain.
- `any` keeping n2h7 at b2.
- `any_q` changing n2h7.
- Any control deviating from the table in 7.4.

Probe scripts and logs in this directory are AI-generated and not for commit (as in Q34). The binary copy
`curcuma_eeaba8bb` is the Q34 binary, unchanged.
