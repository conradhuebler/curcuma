# RWP-Q Q35 result: variants of the onium counter-ion check (2026-12-19)

AI-generated, machine-tested only; human review pending. Pre-registration: `test_cases/revgfnff_q35/PREREG.md`, short form
[REV_GFNFF_Q35_ONIUM_VARIANTS_PREREG_2026-12-19.md](REV_GFNFF_Q35_ONIUM_VARIANTS_PREREG_2026-12-19.md). Predecessor:
[REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md](REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md). Criteria were not changed
after the measurement. Energies in kcal/mol, kJ/mol in brackets; n is given with every number. Run files:
`test_cases/revgfnff_q35/` (untracked: `q35_measure.py`, `q35_k3.py`, `chain.sh`, logs `k12458.log`, `k7.log`, `ctest.log`,
`scorecard_<mode>.log`).

Modes removed on 2026-12-19 (commit 7cb77fd3 reproduces them): `en`, `any`, `en_noparity_charged`, `en_neutral`; `true` is an error since then ([Q36](REV_GFNFF_Q36_ONIUM_CLEANUP_STRUCTINV_2026-12-19.md)).

## Answer

Two modes pass all criteria K1-K8: `any_neutral` and `any_q`. Both keep the Q34 gain on the radical pairs and the methanol
frames. On the 975 scorecard structures and the 7 proton-transfer scans they are bitwise b2. The other three new modes fail,
and every verdict equals the registered prediction (section 7.5 of the PREREG). The n2h7 deduction for `any_q` holds:
n2h7 is bitwise b2 forward and backward (n = 1 scan). A pass means "no harm in the sets". Any gain rests on 4 structures
(2 constructed, n = 1 each) and has no reference calculation behind the onium cap itself.

| Mode | K1 | K2 | K3 | K4 | K5 | K6 | K7 | K8a | K8b | Predicted | Measured |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `en` (Q34) | met | met | fails: WCPT18, PT fwd | met | met | met | met | met | fails 0/6 | fail | fail |
| `any` | met | met | fails: PT fwd (n2h7) | met | met | met | met | met | met | fail (PT) | fail (PT) |
| `en_noparity_charged` | met | met | fails: WCPT18, PT fwd | met | met | met | met | met | fails 0/6 | fail | fail |
| `en_neutral` | met | met | fails: WCPT18 | met | met | met | met | met | fails 0/6 | fail (WCPT18, K8b) | fail (WCPT18, K8b) |
| `any_neutral` | met | met | met, bitwise b2 | met | met | met | met | met | met | pass | pass |
| `any_q` | met | met | met, bitwise b2 | met | met | met | met | met | met | pass if 7.3 holds | pass |

No prediction of section 7.5 was falsified. No mode of the monotone chain changed a structure outside {ts6h2o, n2h7}.

## 1. Code (HEAD 0c1c265b + this change)

- PARAM `rev_share_onium_counterion` is now a String, default `off`. Values: `off`/`false`, `en`/`true`, `any`,
  `en_noparity_charged`, `en_neutral`, `any_neutral`, `any_q`. A JSON bool is read as before (`false` = `off`,
  `true` = `en`). An unknown value is an error (`GFNFF::setupRevSettings`). Fallback literal `std::string("off")`;
  `gfnff_param_fallbacks` checks it.
- `RevSettings::share_onium_counterion` (bool) -> `int share_onium_counterion_mode` (enum `OniumCounterionMode`,
  `ff_workspace.h`) plus `int system_charge`. Plugin ABI 50 -> 51. GPU: every mode but `off` is the counted CPU fallback of
  Q34 (`gfnff_gpu_method_impl.h`), never run on a device.
- `ff_workspace_gfnff.cpp`: `parityCounterionsPresent()` takes the partner predicate (EN / ANY / Q). The new
  `parityOkForMode()` adds the system-charge gate. Both (d) loops (onium, halonium) call it. Mode `off` does no work, as before.
- Test `cli_gfnff_38` extended (27 checks, all pass):
  - legacy `true` == `en` and `false` == `off` (md5);
  - NH4 + H == rule off for each new mode;
  - positive controls P3 and P4 from library structures: `any`, `any_neutral`, `any_q` == b2 (md5), `en` == rule off;
  - an unknown mode is an error;
  - FD gate of `any_q` at P3.
- New library structures: `methyl-radical.w4-11` (GMTKN55 W4-11 ch3) and `allyl-fragment.wcpt18-ts6h2o` (cut from WCPT18
  ts6h2o).

Late decisions (taken during implementation, before any measurement):
- The PREREG says the implementation "asserts" Q_tot = system charge. Implemented as a warning, printed once, in the charge-gated
  modes 3-5, not as an abort, so that no measurement run could stop on it. Not seen in two spot checks (PA26/cysp q +1,
  WATER27/H3OpH2O6OHm, verbosity 1). Whether it ever fires in the 975 structures is not known: they ran at verbosity 0.
- `RevSettings::system_charge` was added for this comparison. It is part of the same ABI bump and is not used numerically.

## 2. Binaries and reference (K7)

- NEW = `release_m/curcuma` md5 d5cb30cfd4c36373e663423034ba6cc6. Measured from a copy `test_cases/revgfnff_q35/curcuma_new`
  (same md5). After the build, `make -n` lists nothing to rebuild.
- `release_m/curcuma` before the change: md5 eeaba8bb. That is the Q34 binary, built from HEAD 0c1c265b, since no src file
  changed after abdbeb17. Copied to `test_cases/revgfnff_q35/curcuma_ref_eeaba8bb` (not for commit).
- REF431 = `test_cases/revgfnff_q34/curcuma_ref_431ed077` (b2 state before Q34).
- Chosen reference for K7(a): REF431 with `-method revgfnff`, as registered. eeaba8bb with the switch off was also used, as
  a second check. Both are b2 (`q34` vs `ref431`: 0 differences in 975).

K7, 975 structures, md5 of `-dump_gradient` (energy and gradient), 0 single points missing:

| Comparison | Differences |
|---|---|
| NEW default / `off` / legacy `false` vs REF431 default | 0 / 0 / 0 |
| NEW `off` vs eeaba8bb default and vs eeaba8bb `false` | 0 / 0 |
| NEW `en` and NEW legacy `true` vs eeaba8bb `true` | 0 / 0 |

Number of structures that differ from NEW b2 (information): `en` 1, `en_noparity_charged` 1, `en_neutral` 1 (each
WCPT18/ts6h2o); `any`, `any_neutral`, `any_q` 0 of 975.

## 3. Results per criterion

**K1** (n = 2): dE(XH_{n+1} + H -> XH_n + 2 H). H3O: b2 +68.85 [+288.1], all six modes -61.57 [-257.6] = off. NH4: b2
+102.89 [+430.5], all modes -48.54 [-203.1] = off. Difference to off: 0 in all 12 cases. Met by all modes.

**K2 / K8a** (26 ORCA MD frames, 22 non-trivial, r2SCAN-3c):
- MAD: b2 61.63 [257.9]; off and all six modes 50.25 [210.2].
- Frame 1848 error: b2 -335.9 [-1405]; all modes -212.5 [-889].
- Only frames meoh2_r2_fr1848 and meoh2_r2_MDmin change, in every mode, and they then equal off.
- K2 and K8a are met by all modes. The remaining gap to the reference is unchanged: 212.5 kcal/mol at frame 1848 and MAD 50.25
  (n = 22). As registered, no mode can go below "rule off" there.

**K3** (scorecard, base REF431 + b2; files `test_cases/revgfnff_scorecard/q35_<mode>.md`):

| Mode | Sets with changed structures | WCPT18 MAD (n = 18) | n2h7 fwd largest step | n2h7 bwd rms | PT fwd / bwd | Other axes | K3 |
|---|---|---|---|---|---|---|---|
| `en` | WCPT18 1 | 24.88 -> 28.38 [104.1 -> 118.7] | 5.15 -> 10.57 [21.5 -> 44.2] | 4.98 -> 5.21 | R / G | = | fails |
| `any` | none | 24.88 = | 5.15 -> 10.57 | 4.98 -> 5.21 | R / G | = | fails |
| `en_noparity_charged` | WCPT18 1 | 24.88 -> 28.38 | 5.15 -> 10.57 | 4.98 -> 5.21 | R / G | = | fails |
| `en_neutral` | WCPT18 1 | 24.88 -> 28.38 | 5.15 = | 4.98 = | = / = | = | fails |
| `any_neutral` | none | 24.88 = | 5.15 = | 4.98 = | = / = | = | met |
| `any_q` | none | 24.88 = | 5.15 = | 4.98 = | = / = | = | met |

- "Other axes": PA anions and cations, both hold-outs, the 10 sentinel sets, PX13 and sugar are all "=" in every mode.
- The n2h7 scan is the only PT system that changes (n = 7 systems). The largest |E(var) - E(b2)| on it is 13.26 [55.5] for
  `en`, `any` and `en_noparity_charged`. The curves of `en_noparity_charged` equal those of `en` exactly (16 frames per path),
  as deduced in PREREG 7.3.

**K4** (38 onium structures): OverCoord < 1 kcal/mol in 31 of 38 under b2 and under every mode. Total energy changed in 0
of 38 for every mode. Met by all modes.

**K5** (FD, h = 1e-4 A, every coordinate; limit max(1e-6, 1.5 x b2)), max |analytic - FD| in Eh/A:

| Structure | b2 | Modes |
|---|---|---|
| NH4 + H | 1.2e-9 | 3.5e-9 (all six) |
| frame 1848 | 3.8e-8 | 3.8e-8 |
| acetate-ammonium-6a | 1.3e-8 | 1.3e-8 |
| P3 NH4 + C3H5 | 9.6e-9 | 9.6e-9 (`any`, `any_neutral`, `any_q`) |

Met by all modes.

**K6**: ctest `cli_gfnff_*` + `gfnff_param_fallbacks`, CURCUMA = release_m/curcuma: 46 of 46 passed, with
`cli_gfnff_10_gpu_eeq_scope_flags` skipped (no GPU build), as in Q34. `cli_gfnff_38`: 27 of 27 checks.

**K8b**: E(mode) - E(off), n = 1 each.

| Case | b2 | `en`, `en_noparity_charged`, `en_neutral` | `any`, `any_neutral`, `any_q` |
|---|---|---|---|
| P1 WCPT18/ts6h2o | -81.61 [-341.5] | 0.00 | -81.61 |
| P2 H3O + C3H5 | -130.42 [-545.7] | 0.00 | -130.42 |
| P3 NH4 + C3H5 | -151.43 [-633.6] | 0.00 | -151.43 |
| P4 NH4 + CH3 | -151.43 | 0.00 | -151.43 |
| P5 NH4 + BH4 | -151.43 | 0.00 | -151.43 |
| P6 H3O + CH3 | -130.42 | 0.00 | -130.42 |
| N1 NH4 + H, N2 H3O + H, frame 1848, r2 MDmin | -151.43, -130.42, -123.37, -127.01 | 0.00 | 0.00 |

- The `any*` modes equal b2 in 6 of 6 positive controls and off in 4 of 4 negative controls.
- The three `en*` modes equal off in all 10, so they fail K8b by construction, as registered.

## 4. Decision tree (PREREG section 5)

- Step 3 applies: two modes pass, `any_neutral` and `any_q`.
- Tie-break, fixed in advance: count the structures that differ from b2 over K3, K4 and K8(b).
  - `any_neutral`: 0 + 0 + 4 (the negative controls).
  - `any_q`: 0 + 0 + 4.
  - The counts are equal, so the registered recommendation is `any_q`: one rule for every charge state and no system-wide
    switch.
- `any_neutral` stays until the operator decides.
- The preset is unchanged. `b2` still runs with `off`.

Step 3 does not say what happens to the failed modes. The PREREG has a rule only for steps 1 and 2: the failed new modes are
deleted. By analogy, the AI recommends deleting `any`, `en_noparity_charged` and `en_neutral`. They were not deleted here,
because the operator decides. The same holds for the Q34 mode `en` (recommendation of the PREREG: delete).

## 5. What is not covered

- GPU: the counted fallback was never run. The CUDA plugin in `release_m_cuda` has ABI 50 and must be rebuilt for ABI 51
  before a GPU run. The loader refuses the old plugin. It was not rebuilt here.
- Not run: react MD, optimisation, periodic cells and open-shell input.
- The charge-gate warning was not checked over the 975 structures (verbosity 0).
- `any_neutral` and `any_q` differ only in charged corners with a parity cation. On fresh topology the scorecard has no such
  structure. In the data they are told apart only by n2h7 (n = 1 scan), where both equal b2. Which rule is physically better
  is not decidable with these data.
- The `any*` modes have a known false positive: a hydrocarbon radical next to an onium radical counts as an ion pair (P2-P4,
  P6 keep the cap). No reference energy decides whether the cap is right there or at the five WCPT18 and two PX13 TS that
  reach the parity route. The size of the cap (130-151 kcal/mol at 6 A) is not checked against any reference.
