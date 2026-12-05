# revgfnff: review of all opt-in switches and their defaults (Nov 27, 2026)

🤖 AI-generated (Claude, agent session), ⚙️ machine-measured where marked M27. Not human-reviewed, nothing here is
TESTED or APPROVED. Decision basis for the operator: no default and no code was changed. Base: branch
`agent/switch-review` at `363b90e3` (= `d4133d75` + one doc commit), binary `release_m/curcuma` (CPU, built Nov 24,
md5 `f5835bc6b6ae2806d86f753cf6c8fcfb`). Builds on the draft inventory
[REV_GFNFF_SWITCH_INVENTORY_2026-11-20.md](REV_GFNFF_SWITCH_INVENTORY_2026-11-20.md) (INV); only what changed since
then or was missing there is repeated.

Source keys used in the tables: CMB = [REV_GFNFF_COMBINED_2026-11-18.md](REV_GFNFF_COMBINED_2026-11-18.md) (incl. S5
C0-C5), RH = [REV_GFNFF_REACT_HEAT_2026-11-19.md](REV_GFNFF_REACT_HEAT_2026-11-19.md) (incl. S1, S4, measuring rule),
SOFT = [REV_GFNFF_FRAG_SOFT_CHARGE.md](REV_GFNFF_FRAG_SOFT_CHARGE.md), CSR = [REV_GFNFF_CHARGE_STATE_REF.md](REV_GFNFF_CHARGE_STATE_REF.md),
ENS / S8 = [REV_GFNFF_REACT_FRAG_ENSEMBLE.md](REV_GFNFF_REACT_FRAG_ENSEMBLE.md), PT = [REV_GFNFF_PT_STORM.md](REV_GFNFF_PT_STORM.md),
CNZ = [REV_GFNFF_CN_ZERO_GUARD_2026-11-20.md](REV_GFNFF_CN_ZERO_GUARD_2026-11-20.md), OV = [REV_GFNFF_RULES_OVERVIEW.md](REV_GFNFF_RULES_OVERVIEW.md),
ABL = [REV_GFNFF_ABLATION_2026-11-16.md](REV_GFNFF_ABLATION_2026-11-16.md), ORD = [GFNFF_ORDER_DEPENDENCE.md](GFNFF_ORDER_DEPENDENCE.md),
OXO = [REV_GFNFF_OXONIUM.md](REV_GFNFF_OXONIUM.md), S6 / S7 = `_agent_artifacts_2026-11-18/s6_dtcap/report.md` /
`s7_large/report.md` (not versioned), M27 = the measurement of section 2 of this document.

**Decision (operator, Dec 1, 2026): bundle B1s is the default of `-method revgfnff`** (preset `rev_preset b1s` in
`method_factory.cpp:createNativeGfnff`; `-gfnff.rev_preset b0` restores the earlier preset bit for bit; C14, CSR, PW, TM,
LG, `rev_window_c2`, `react_frag_*` stay opt-in). Gates run before the decision (🤖 ⚙️): FD gate, NVE, neutral react MD
0/360 runs > 5 T0, charged react clusters without a shown deterioration (one new collapse, h3o_w30 2000 K r0, not
explained, TODO.md), GPU parity. Open after the decision: sugar train Spearman -0.005 without C14 (F2), archive list (F7).

**Decision (operator, Dec 6, 2026): preset B2 is the default of `-method revgfnff`** (`rev_preset b2` = B1s +
`rev_well_strength_pi 0.555` + `rev_well_strength_ring4 0.074`, both only when the well form resolves to `strength`;
`-gfnff.rev_preset b1s` restores the Dec 1 default and `b0` the earlier preset, each bit for bit). Measurement basis:
[REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md](REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md) (LOSO over 29 sets +46.2 kcal/mol
sum of set MADs, DARC 53.15 -> 24.7, ISO34 15.97 -> 14.0, CDIE20 2.71 -> 2.37; FD gate max 4.2e-8 Eh/A) and the S12 report
(`/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/s12/report.md`, not versioned: 12 GMTKN55 sets sum
-42.0; neutral react MD 0/360 runs > 5 T0 in both arms, charged clusters 0/42 collapses in both arms, sn2_w30 hotter with
B2, n = 3 per cell). Costs accepted by the operator, to be improved later (TODO.md): PArel 27.81 -> 31.01 (+3.20, n = 20,
rule A), rule-B excesses ISOL24 +0.42, YBDE18 +0.41, BH76RC +0.36, RC21 +0.30, MB16-43 +0.18, cyclobutene path worse
(reaction error 4.0 -> 22.6 pf, n = 1, GFN2 stand-in); the Diels-Alder endpoint stays 40+ kcal/mol off; the 4-ring
evidence rests on n = 20 reactions outside MB16-43. Not measured for B2: MOR41, S30L-CI, the full GMTKN55 beyond the 29
affected sets of RWP2, GPU parity (no current CUDA plugin), metals with the wall schedule. 🤖 ⚙️, not TESTED.

## 0. Briefing (recommendation first)

- **Recommended next default step: bundle B1s** = today's standard + WELL + K2 + PT + `rev_frag_soft_charge`, after two
  gates that are still missing: the FD gate of the assembled surface (mandatory, never run for any combination) and one
  react-MD repetition on the current binary. Static benefit (M27, 52 sets): mean set MAD 37.64 -> 27.66 kcal/mol;
  Rule-A violations (n >= 10) 19 -> 3 (PArel +5.26, ICONF +0.18, INV24 +0.07); Rule B against today's revgfnff 8 sets
  (measured for B1; soft changes none of them; largest HEAVYSB11 +3.14, n = 11), all of them within gfnff + 0.05 except ICONF. Cost: sugar ranking train
  Spearman 0.691 -> 0.686 (n = 174), test 0.410 -> 0.414 (n = 171): the train side gets worse by 0.005, which the
  standing sugar rule forbids unless the operator accepts it or adds C14 (next bullet).
- **`coulomb_14_oo_scale 0.9` (C14) is the only switch that moves the sugar ranking** (M27, on B1s: train/test
  Spearman 0.686/0.414 -> 0.744/0.493, MAD 2.077/2.224 -> 1.824/1.944, n = 174/171), at the cost of UPU23 +0.19
  (n = 23, violates Rule A by +0.16 and Rule B) and SCONF +0.10 (n = 17, Rule B). Operator decision (question F2).
- **`rev_charge_state_ref` should stay opt-in for static use**: it violates Rule A and B on IL16 (+1.24 / +1.81, n = 16,
  M27) and its cation keys have no out-of-sample skill (CSR LOSO). In react MD it acts only together with the ensemble
  and proton mode, where the bundle XC removed all runs above 5 T0 (S7: 8/46 -> 0/46; S8: 0/30), at 2.7x wall time.
- **React-only presets that look ready apart from short checks**: `rev_metal_form_guard` (Pt4 rebuilds 64911/168957 ->
  714-1966, n = 2 vs n = 8, no change without a metal, PT) together with `rev_window_c2`; missing: Fe4/Pt7 runs and a
  window_c2 campaign on today's binary.
- **Retire (archive or INACTIVE)**: `rev_tm_l_depth`, `hb_qassist_bounded`, `rev_well_strength_ionic_h`,
  `rev_share_onethree`, `rev_pair_validity`, `rev_h_scope` (as a whole), the oxonium trio, `hb_cooperativity`/
  `hb_anticooperativity`; each is worse than the B1 basis on at least one set by Rule B (M27, section 3).
- **Not ready**: `rev_over_partner_weight` (static best single lever, PX13 102.50 -> 38.48, n = 13, but the largest
  react-MD collapse rate, 0.094 at 2000 K, n = 180, CMB), `rev_tm_x_depth` (fitted on MOR41, no independent set),
  `rev_linear_guard` (changes every hot trajectory, benefit shown on n = 1 case).
- **Rule-A baseline moved**: the devel merge made `inversion_sort_xtb true` the gfnff default; gfnff changes on 328 of
  2442 GMTKN55, 36 of 95 MOR41 and 64 of 90 S30L-CI structures (M27). revgfnff is unaffected (`orbit`), but its Rule-A
  margins change: ICONF becomes a violator (+0.18, n = 17) and C60ISO grows from +1.53 to +1.95 (n = 9). Question F1.

## 1. Inventory update (state `363b90e3`, against INV at `de237c2c`)

- `gfnff.h` now has **331 PARAMs** (INV: 309): 23 new, 1 removed (`gpu_ewald_recip`, replaced by `gpu_ewald_device`),
  no PARAM default changed among the 308 common ones (script `params.py`, same parser as INV, n = 309 reproduced at
  `de237c2c`); plus the 3 `rev_dt_cap*` PARAMs of `simplemd.h`, unchanged: n = 334.
- `test_cases/scripts/check_gfnff_fallbacks.py`: 332 literal fallbacks of registered keys checked, no error printed.
- **Preset** (`method_factory.cpp:createNativeGfnff`, lines 562-626, read): unchanged against INV except
  `cn_zero_guard = true` for every revgfnff run (commit `2036e42d`, Nov 20; INV still lists it as PF with revgfnff
  false). Current preset: `rev_enabled` true, react filters off (`react_valence_cap` false, `react_refractory_scans` 0,
  `react_exchange_scans` 0, `react_check_every` 1), `inversion_role_rule orbit` (top-level key only), `hb_qassist_kcap`
  18.45, `cn_zero_guard` true, with `topology_mode react` also `rev_react_p1_definite` and `rev_fading_remove_in_place`;
  `rev_gpu_hybrid false` drops `-gpu`. None of the new switches is in the preset.
- `inversion_sort_xtb` (devel, default true) acts only in the `reference` branch of `generateInversionsNative`
  (`gfnff_inversions.cpp:424-452`, read); revgfnff with `orbit` never reads it (also MERGE_DEVEL_METHODS_2026-11-24.md).

| new PARAM (default) | category | first commit | note |
|---|---|---|---|
| `rev_frag_soft_charge` (false) + `_c0` 1.0, `_b_lo` 0.05, `_b_hi` 0.5, `_pairs` heavy, `_scope` charged | RE (+5 WP) | fe1de2ce, Nov 20 | soft Phase-2 fragment constraint; inactive in react mode (S8: S = M1 10/10 bitwise) and with a cell |
| `rev_charge_state_ref` (false) + `_values` "" | RE (+1 WP) | 55e99613, Nov 21 | per-group offset for charged constraint groups; CPU only |
| `react_frag_charge_ensemble` (false) | RE | f0eb1eaa, Nov 20 | frag ensemble in react mode |
| `react_frag_proton_assign` (false) + `react_frag_proton_width` 0.25 | RE (+1 WP) | f0eb1eaa, Nov 20 | acts only with the ensemble (S8: P0 = M1 10/10) |
| `react_frag_max_variants` (0 = off) | WP (memory) | 8b848564, Nov 24 | LRU cap; changes trajectories after the first re-entry |
| `react_frag_variant_limit` (256) | INF guard, on | 8b848564, Nov 24 | stops a run (MD exit code 0) |
| `rev_metal_form_guard` (false) + `rev_metal_form_order` 0.7, `rev_metal_revert_order` 0.02 | RE (+2 WP) | 9ed90ffc, Nov 24 (help text says Nov 21, ff_methods CLAUDE.md Nov 23) | react scan only |
| `inversion_sort_xtb` (true) | PF, default changed for gfnff | 4868a869 (devel) | gfnff energies change (ORD: 332 of 2462 GMTKN55 structures) |
| `dgam_pi_membership` (false) | PF opt-in | ad354ddd (devel) | atom-order fix of the dgam N rule, both references keep the bug |
| `gpu_ewald_device` (true), `list_fast_rebuild` (true), `pressure_hb_crossing` (true), `pressure_crossing_shell` 0.03, `solvent_state` gsolv | INF | devel merge | no model effect on energies/forces (pressure terms: cell only) |

Status of INV section 4 (deviations code / help text / overview), checked against the code of `363b90e3`:

| INV # | status today |
|---|---|
| 1 `rev_cation_nonbonded` PARAM true, fallback follows `rev_enabled` | open (gfnff.h:489, gfnff_method.cpp:5074, line moved from 4891) |
| 2 `hb_qassist` help text contradicts itself | open (gfnff.h:566: "default auto = on ..." and "off (default) is the reference for gfnff and revgfnff") |
| 3 overview 5.3 wording | fixed in the help texts (as INV said); the overview text itself is unchanged |
| 5 rows missing in OV | still missing, now also every switch of the table above and `rev_linear_guard`, `cn_zero_guard` (0 hits each in OV) |
| 6 `-export_run`/`-import_config` overrides the preset | open (REV_GFNFF_TODO #42); export now carries 331 gfnff defaults |
| 7 GMTKN55 2462 vs 2442 | resolved, see section 6 item 1 |
| 9 BH76RC gfnff 45.60 (ABL) vs 49.07 (S5), n = 30 | not re-investigated; M27 gives 49.07 with both inversion sorts |

## 2. New measurement M27 (static only)

Harness: copy of `_agent_artifacts_2026-11-18/s5_inventory/run_arms.py` with the binary replaced, 3 workers; 2972
structures (GMTKN55 2442 = every species of the 1505 reactions of 55 sets, MOR41 95, S30L-CI 90, sugar 345), CPU,
`-threads 1`, `-gfnff.cache_topology false`, fresh directory per structure; 25 arms x 2972 = 74300 single points,
0 failures, 0 flagged lines, about 17 s per arm. Rule balance over the 52 closed-shell sets (PA26, G21IP, G21EA,
DIPCS10, SIE4x4 excluded as in CMB; the harness's PA26 uses the bare-proton convention, not the e_H shift of CSR).
Raw data, scripts and full output (untracked): `_m27_switch_review/` in this worktree (`arms/E_*.json`, `run_m.py`,
`ana_m.py`, `ana3.txt`).

- **Controls.** R0 (revgfnff) = S5 C0 in 2954/2972 printed energies; the 18 differing structures are HEAVY28 and
  HEAVYSB11 Pb/Bi species, max 0.039 kcal/mol (devel `99c44bb2`, Sn/Pb/Bi small-CN rule); the same 18 for gfnff with the
  old sort vs S5 C5, and R2 vs S5 C2. No set MAD moves by 0.005. R0 + soft + CSR reproduces CSR's "soft+csr" column
  (BH76 34.16, BH76RC 40.55, IL16 72.95, PArel 40.70); soft on C2 changes 12 structures, as SOFT reports on C0.
- **gfnff baseline.** G = `-method gfnff` (new sort), Gp = `-gfnff.inversion_sort_xtb false`: 328 GMTKN55, 36 MOR41,
  64 S30L-CI structures differ (164/15/47 by more than 1e-6 Eh); mean set MAD 37.59 vs 37.61; ISO34 21.34 vs 21.31,
  ICONF 3.00 vs 3.31, C60ISO 19.22 vs 19.64, MB16-43 389.44 vs 389.94 (n = 34/17/9/43).

Rule columns: A = sets with MAD > G + 0.05 (n >= 10 / n < 10); B = sets with MAD > basis + 0.05; mean = mean set MAD of
the 52 sets (orientation only). Sugar = Spearman train/test (n = 174/171).

| arm (flags on top of `-method revgfnff`) | changed structures | mean | A (n>=10 / n<10) | B against | B violations (n >= 10 unless noted) | sugar |
|---|---:|---:|---|---|---|---|
| G gfnff | - | 37.59 | - | - | - | 0.665/0.394 |
| R0 today's standard | - | 37.64 | 19 / 2 | - | - | 0.691/0.410 |
| R2 = R0 + WELL + K2 + PT (= C2) | - | 27.83 | 3 / 2: PArel +5.72, ICONF +0.18, INV24 +0.07; C60ISO +1.95, ALK8 +1.51 | R0 | 8 + 1 small: HEAVYSB11 +3.14, ALKBDE10 +2.86, BSR36 +1.10, BHDIV10 +0.69, BHPERI +0.47, SCONF +0.16, UPU23 +0.12, ICONF +0.12; AL2X6 +0.05 | 0.686/0.414 |
| R2S = R2 + soft | 12 (vs R2) | 27.66 | 3 / 2 (PArel +5.26) | R2 | none | 0.686/0.414 |
| R2C = R2 + CSR | 293 | 27.49 | 4 / 2 (+ IL16 +1.24) | R2 | IL16 +1.81 | 0.686/0.414 |
| R2SC = R2 + soft + CSR | 293 (vs R2S) | 27.41 | 4 / 2 (+ IL16 +1.24) | R2 | IL16 +1.81 | 0.686/0.414 |
| R0SC = R0 + soft + CSR | 294 (vs R0) | 37.20 | 19 / 2 | R0 | IL16 +1.72 | 0.691/0.410 |
| C14 = R2 + `coulomb_14_oo_scale 0.9` | 417 (345 sugar) | 27.83 | 4 / 2 (+ UPU23 +0.16) | R2 | UPU23 +0.19, SCONF +0.10 | **0.744/0.493** |
| B1C = R2S + C14 | 429 | 27.66 | 4 / 2 | R2 | UPU23 +0.19, SCONF +0.10 | 0.744/0.493 |
| PW = R2 + `rev_over_partner_weight` (= C4) | 166 | 25.63 | 3 / 2 | R2 | BHDIV10 +0.31 | 0.686/0.414 |
| TM = R2 + `rev_tm_x_depth 46.5` (= C3) | 56 (MOR41 only) | 27.45 | 3 / 2 | R2 | none | 0.686/0.414 |
| B3 = B1C + PW + TM + LG | 644 | 25.09 | 4 / 2 | R2 | BHDIV10 +0.31, UPU23 +0.19, BHPERI +0.14, SCONF +0.10 | 0.744/0.493 |
| B3C = B3 + CSR | 867 | 24.83 | 5 / 2 (+ IL16 +1.24) | R2 | IL16 +1.81, BHDIV10 +0.31, UPU23 +0.19, BHPERI +0.14, SCONF +0.10 | 0.744/0.493 |
| LG = R2 + `rev_linear_guard` | 27 | 27.83 | 3 / 2 | R2 | BHPERI +0.14 | 0.686/0.414 |
| HQB = R2 + `hb_qassist_bounded` | 4 | 27.83 | 3 / 2 | R2 | AHB21 +0.12, BH76RC +0.05 | 0.686/0.414 |
| DGP = R2 + `dgam_pi_membership` | 442 | 27.82 | 4 / 2 (+ CARBHB12 +0.09) | R2 | CARBHB12 +0.07 | 0.686/0.414 |
| OX = R2 + oxonium 104 / 0.7 / 0.32 | 34 | 27.88 | 3 / 2 | R2 | MB16-43 +1.40, WCPT18 +0.86, WATER27 +0.40, BHDIV10 +0.16 | 0.686/0.414 |
| IQ0 = R2 + `ion_q2_k 2.74` | 0 | 27.83 | 3 / 2 | R2 | none (no effect without groups) | 0.686/0.414 |
| IP = R2 + `charge_groups ionpairs` | 32 | 28.60 | 4 / 3 | R2 | WCPT18 +14.39, PX13 +10.94, WATER27 +0.68; CHB6 +49.47 (n = 6) | 0.686/0.414 |
| IQ = IP + `ion_q2_k 2.74` | 32 | 28.30 | 4 / 3 | R2 | PX13 +10.27, WCPT18 +9.48, WATER27 +0.68; CHB6 +49.47 (n = 6) | 0.686/0.414 |
| WIH = R2 + `rev_well_strength_ionic_h` | 2450 | 27.89 | 3 / 2 | R2 | 9: TAUT15 +2.73, PX13 +2.35, ISOL24 +1.45, NBPRC +1.44, ISO34 +0.89, MB16-43 +0.76, W4-11 +0.68, WCPT18 +0.17, MOR41 +0.10 | 0.686/0.414 |
| PV = R2 + `rev_pair_validity` | 5 | 28.07 | 3 / 2 | R2 | PX13 +37.68 | 0.686/0.414 |
| HS = R2 + `rev_h_scope` | 76 | 29.04 | 4 / 2 (PX13 +3.44) | R2 | 7: PX13 +43.99, MB16-43 +15.89, BH76 +3.22, RC21 +2.86, WATER27 +2.28, BHPERI +2.00, W4-11 +0.65 | 0.686/0.414 |
| S13 = R2 + `rev_share_onethree` | 15 | 27.70 | 3 / 2 (PArel +20.37) | R2 | PArel +14.65, RC21 +7.40, BHPERI +5.95 | 0.686/0.414 |

Selected set MAD (kcal/mol; n reactions) G / R0 / R2 / R2S / B1C / B3 / B3C: BH76 (76) 48.50 / 43.25 / 35.35 / 27.64 /
27.64 / 27.64 / 26.37; BH76RC (30) 49.07 / 55.67 / 47.03 / 47.03 / 47.03 / 47.03 / 33.17; PX13 (13) 143.04 / 360.69 /
102.50 / 102.50 / 102.50 / 38.48 / 38.48; MB16-43 (43) 389.44 / 322.53 / 290.56 / 290.56 / 290.51 / 241.21 / 241.21;
MOR41 (41) 62.58 / 58.49 / 57.03 / 57.03 / 56.99 / 37.47 / 37.47; IL16 (16) 71.62 / 71.24 / 71.05 / 71.05 / 71.05 /
71.05 / 72.86; S30L-CI (30) 10.46 / 10.23 / 9.21 / 9.21 / 9.21 / 9.23 / 9.23. Further: soft lowers RC21 27.28 -> 26.84
(n = 21) and PArel 28.27 -> 27.81 (n = 20); WIH shifts all 345 sugar frames but leaves their ranking unchanged to three
digits (constant shift per frame set, as SIGMA_DEPTH_CV found for depth tables; not decomposed further). IP/IQ: an
explicit `charge_groups ionpairs` replaces the `metal_ions` groups that `rev_cation_nonbonded` implies, so CHB6 falls
back to the gfnff value (51.88 vs G 51.36, n = 6); IQ gives IL16 26.84 (n = 16), not the 7.13 of OV (Nov 12, older basis).

What M27 is not: no MD, no gradient check, no GPU, only the 2972-structure harness (falsifier sets APA7/APT21/FPT3 of CSR
not rerun, their scripts are in the agent worktree `agent-a2330fed1b278608c/_csr/`, untracked).

## 3. Decision table (RE/RO model switches and the DA that only the preset or `auto` switches on)

Recommendation codes: (a) default on for revgfnff, (b) stays opt-in, (c) remove or archive (INACTIVE), (d) measurement
missing. "react" = acts only with `-gfnff.topology_mode react`. A/B = Rule A / Rule B violations (n >= 10 unless noted).

### 3.1 Already on through preset or `auto` (confirmation only)

| switch | what it does | default today | evidence (set, n, numbers, source) | A/B | side effects | rec. | reason |
|---|---|---|---|---|---|---|---|
| `rev_enabled` + 4 react filters | master of every rev rule; react filters off | preset | R0 vs G: mean 37.64 vs 37.59 (52 sets), A 19/2 (M27) | A 19 | defines revgfnff | (a) keep | the A violations are what WELL/K2/PT remove |
| `inversion_role_rule orbit` | order-independent inversion roles | preset | orbit 38.00 vs 38.04 MAD (set not named, preset comment); ablation <= 0.02 except ICONF 3.06 vs 2.85 (n = 17, ABL) | - | makes `inversion_sort_xtb` irrelevant for revgfnff | (a) keep | exact symmetry, no measured cost |
| `hb_qassist_kcap 18.45` | cap on the hbq K | preset | static 0/2972 changed; fa2 case B 9.8e7 -> 5683 K (n = 1) (RH) | - | none static | (a) keep | |
| `cn_zero_guard` | TERM 1b = 0 at CN = 0 | preset since Nov 20 | 2972/2972 energies identical, ahb21 FD 18.8 -> 4.0e-8 Eh/A (n = 1 frame + 6), constant-topology MD 72/72 bitwise (CNZ) | - | gradient only | (a) keep | exact derivative of the evaluated energy |
| `rev_react_p1_definite`, `rev_fading_remove_in_place` | refuse indefinite Phase-1 sets; drop fading wells in place | preset, react only | fa2 2000 K n = 36: runs > 5 T0 2 -> 0; M1 33/36 bitwise; S1 840 pairs: no run worse (RH) | - | react trajectories differ from earlier versions | (a) keep | |
| `hb_coop_term`, `hb_qassist`, `hb_coop_k_dd_q` 1.66 (auto) | HB cooperativity, charge-assisted HB, charged double donor | auto with rev | ablation on mg3: no hbq AHB21 14.40 vs 11.08 (n = 21), no coop: no effect on 19 sets (ABL); without hbq 23 structures change, max 29.6 (RH) | not re-ablated on R2 | hbq was the source of react case B | (a) keep, (d) ablation on B1 | evidence is from the mg3 basis (INV L2) |
| `rev_cation_nonbonded` (+ implied `charge_groups metal_ions`) | metal cation as non-covalent partner | auto with rev | CHB6 51.36 (G) -> 2.41 (R0), n = 6 (M27) | - | an explicit `charge_groups` value removes the implied `metal_ions` (IP: CHB6 51.88) | (a) keep | fix INV #1 and document the override |
| `rev_dt_cap*` (md) | react dt 0.125 fs, 0.03125 above 1000 K | automatic | cap on/off: runs with a non-event Epot step >= 100 kJ/mol 3/78 vs 24/78; wall time 10-21x (13 cells, n = 6 each, S6) | - | wall time | (a) keep | |

### 3.2 Static model switches (constant topology; MD effect noted where measured)

| switch | what it does | default today | evidence | A/B | side effects / risks | rec. | reason |
|---|---|---|---|---|---|---|---|
| WELL (`rev_well_form strength`, `rev_well_strength_ionic 8`, `rev_well_mixed_hb_min_ring 7`) | bond-well depth by sigma/pi + ionic resonance, ring rule | off (mg3) | C0 -> C1 mean 37.64 -> 31.87, A 18 -> 4 (52 sets, CMB S5); R2 in M27 (above) | in R2: A 3/2, B 8/1 vs R0 (7 of 8 within gfnff + 0.05) | sugar train Spearman 0.691 -> 0.686 (n = 174); react MD: collapse at 2000 K M2 0.072 vs M1 0.022 (n = 180, dp CI [0, 0.122], old binary 8019c6db, CMB); S1: > 5 T0 M2 2/1 vs M1 1/1 (old/new default) | (a) after FD gate (d) | broad static gain on 2972 structures, reproduced on release_m; MD within noise but not re-measured with W5 on today's binary |
| K2 (`rev_share_halogen_donor`, `rev_over_exclude_halogen_pairs`) | halogen donor rule, N/O/F-Cl/Br/I pairs out of E_over | off | HAL59 7.61 -> 4.05 (n = 59, OV); additive in the combination (CMB) | none | no react test (no Cl/Br/I in the campaign, CMB) | (a) with WELL+PT | additive, narrow reach (GMTKN55 16/117 halogen structures change, OV) |
| PT (`rev_share_h_first`, `rev_share_halonium_rule`, `rev_x_bridge_share`) | valence share of bridging H/halogen | off | PX13 276.05 -> 102.50 with strength form (n = 13, CMB); alone on mg3 WATER27 8.67 -> 9.40 (n = 27, OV), in R2 WATER27 6.76 | PArel stays a Rule-A violator (+5.72, n = 20) | WELL x PT non-additive on PX13 (+61.44) and PArel (+6.11) (CMB) | (a) with WELL | same set of evidence as WELL |
| `rev_frag_soft_charge` | soft fragment charge (SN2 contacts) | off | on R2: BH76 35.35 -> 27.64 (n = 76), RC21 27.28 -> 26.84, 12 structures change (M27); BH76 anionic 75.58 -> 35.03 (n = 16, SOFT) | none | c0 = 1 was chosen on BH76 anionic (in-sample, SOFT); inactive in react; constant-topology MD/NVE, optimisation and GPU not tested; dense LU N + nfrag per call | (d) then (a) | static result clean, but the target set is the fitting set |
| `coulomb_14_oo_scale 0.9` | scales 1,4 O...O Coulomb | 1.0 | on R2: sugar Spearman 0.686/0.414 -> 0.744/0.493, MAD 2.077/2.224 -> 1.824/1.944 (174/171) (M27); Nov 11: sugar test 2.21 -> 1.94 (n = 171, OV) | UPU23 A +0.16 / B +0.19 (n = 23); SCONF B +0.10 (n = 17) | refused with a cell or SQE, forces the CPU in the GPU hybrid (OV); whether 0.9 was chosen on train or test not checked | operator (F2): (a) with UPU23 exception, else (b) | the only lever on the sugar ranking; violates Rule A by 0.16 |
| `rev_over_partner_weight` (PW) | E_over partner weighting | off | on R2: mean 27.83 -> 25.63, PX13 102.50 -> 38.48, MB16-43 290.56 -> 241.34 (M27 = C4) | B BHDIV10 +0.31 (n = 10) | react: collapse 0.094 (M6) vs 0.072 (M2), n = 180 (CMB); case A was M6 (RH); Oct 17 result not reproduced | (d) | static gain large, MD risk measured only before W5 |
| `rev_tm_x_depth 46.5` | depth of TM-ligand X bonds | 0 | MOR41 57.03 -> 37.51 (n = 41); only MOR41 changes (56/95) (M27, CMB) | none | fitted on MOR41 (mg3 basis); 2-fold CV 34.1 (STAGE3A) | (b) | no independent TM set (INV L6) |
| `rev_tm_l_depth` | depth of TM-ligand L bonds | 0 | CV 36.7 vs 34.1 (n = 41, INV) | - | - | (c) | second depth does not help |
| `rev_charge_state_ref` (CSR) | offset per charged group | off | on R2S: BH76RC 47.03 -> 33.17 (n = 30), BH76 27.64 -> 26.37 (M27); APA7 128.3 -> 19.4 (n = 7), APT21 75.8 -> 22.7 (n = 21) (CSR) | IL16 A +1.24, B +1.81 (n = 16) | gauge sets G21EA 590 -> 670 (excluded); cation keys no out-of-sample skill; table rests on <= 5 reactions per anion key, reference levels "(m)" unchecked (CSR); static alone does not change react dynamics (S7: 56/56 pairs equal) | (b) static; react see 3.3 | violates both rules on IL16 |
| `ion_q2_k` (+ `charge_groups ionpairs`) | ion-pair contact term | 0 | k alone: 0 structures change; with ionpairs IL16 71.05 -> 26.84 (n = 16) (M27) | ionpairs: WCPT18 +14.39, PX13 +10.94, WATER27 +0.68, CHB6 +49.47 (M27) | ionpairs replaces the implied metal_ions | (b) | tool only; conflict with metal_ions to be resolved first |
| `rev_oxonium_angle_r0/_f2/_cn_scale` | angle and radius at O+ | off | H3O+ 7.81 -> 5.51 (n = 5, mg3, OXO); on R2 PArel 28.27 -> 27.94 (M27) | B: MB16-43 +1.40, WCPT18 +0.86, WATER27 +0.40, BHDIV10 +0.16 (M27) | fitted on H3O+ alone (n = 1, OXO) | (c) | worse on the current basis |
| `rev_linear_guard` | torsion/inversion damped near 180 deg | off | case A 1.0e7 -> 4927 K (n = 1); static on R2: 27 structures, BHPERI +0.14 (n = 26) (RH, M27) | B BHPERI +0.14 | changes 36/36 M1 react trajectories at 2000 K (RH); acts in constant topology too | (d) | benefit shown on one case; no campaign on today's binary |
| `hb_qassist_bounded` | saturation of the hbq radial factor | off | react: alone no bound (case B 36957-163047 K, n = 1 each, RH); static on R2: 4 structures (M27) | B AHB21 +0.12, BH76RC +0.05 | - | (c) | kcap does the job |
| `rev_well_strength_ionic_h` | ionic depth also on X-H | off | on R2: 2450 structures change (M27) | 9 B violations (TAUT15 +2.73 ...) | - | (c) | |
| `rev_pair_validity` | veto on closed-shell pairs | off | on R2: 5 structures, MB16-43 290.56 -> 265.63 (M27) | B PX13 +37.68 (n = 13) | react effect unmeasured | (c) | |
| `rev_h_scope` (+ `_h1/_h2/_r1`) | bridging-H perception rules | off | on R2: AHB21 8.75 -> 6.64, PArel 28.27 -> 24.62 (M27) | 7 B violations (PX13 +43.99, MB16-43 +15.89, BH76 +3.22, ...) | sub-rules not separated | (c) as a whole | gains on AHB21/PArel could be split out (optional (d)) |
| `rev_share_onethree` | 1,3 proxy of the share | off | on R2: MB16-43 290.56 -> 262.38 (M27) | B PArel +14.65, RC21 +7.40, BHPERI +5.95 | - | (c) | |
| `dgam_pi_membership` | dgam N rule by true pi membership | off (both methods) | on R2: 442 structures change, mean 27.82 (M27) | CARBHB12 A +0.09, B +0.07 (n = 12) | changes gfnff too if set there (port fidelity) | operator (F5): (a) as revgfnff preset like `orbit`, else (b) | G4 goal, cost within noise |
| `inversion_sort_xtb` | xtb sort of inversion neighbours | true (devel) | gfnff GMTKN55 MAD -0.022 (n = 1505, ORD); M27 baseline numbers in section 2 | moves the Rule-A reference | open test question TODO.md section 6 | already decided (devel) | see F1 |
| `hb_cooperativity`, `hb_anticooperativity` | multiplicative HB scaling | 0 | superseded by `hb_coop_term` (OV) | - | force the CPU | (c) | |
| `charge_group_radius`, `ionpair_charge`, `ionpair_aromatic` | EXPERIMENTAL group options | - | no evidence (INV RO) | - | - | (b) | |

### 3.3 React-only switches (`topology_mode react`)

| switch | what it does | default today | evidence | A/B | side effects / risks | rec. | reason |
|---|---|---|---|---|---|---|---|
| `rev_metal_form_guard` (+ `_order` 0.7, `_revert_order` 0.02) | metal pairs form at bo 0.7, revert at 0.02 | off | Pt4 20 ps: rebuilds 714-1966 (n = 8) vs 64911 / 168957 (n = 2), wall 126-324 vs 682 / 1322-1339 s, event pattern equal to the default (n = 8 each), sum abs dE_jump 166-1334 vs 308 / 1689 kJ/mol (`disp_c6_fused false`); 10 neutral systems 60/60 bitwise on and off (PT) | static none | Fe4, Pt7, other metals untested; late begins +236.7 kJ/mol (n = 1); FD O(h) at the window start with the C1 window (PT) | (d) Fe4/Pt7, then (a) react preset | only metal react runs change; storm costs time, not energy |
| `rev_window_c2` | C2 window of the corner blend | off | Oct: small-dt drift 3.75e-4 -> 4.5e-5 Eh/ps, at dt 0.125 worse 3.3e-2 vs 8.0e-3 (OV); with the metal guard FD O(h) -> O(h^2), 10/10 checks (PT) | static none | contradictory old drift data | (d) | recommended with the metal guard, but no campaign on today's binary |
| `react_frag_charge_ensemble` (E) alone | frag ensemble in react | off | S8: 23 of 28 E runs killed by memory before the cap, 3/5 valid > 5 T0; w27 16/36 > 5 T0 (ENS) | - | unbounded variants without the proton mode | (b), never alone | code proposal: refuse E without P (operator) |
| `react_frag_proton_assign` (P) | blended H assignment | off | alone = M1 bitwise 10/10 (S8); EP: 3/30 > 5 T0 (F- only), H on F in 0.93 of the frames (S8) | - | needs E | (b) | part of XC |
| XC = E + P + CSR (+ soft, inactive in react) | charged react bundle | off | S7: runs > 5 T0 8/46 (M1) vs 0/46, non-event Epot steps >= 100 kJ/mol 31 vs 21 runs (sum 9418 vs 386 kJ/mol), proton transfer in 45 vs 6 runs, wall 2.7x (n = 46 pairs); S8: 0/30 (ENS) | CSR static: IL16 (above) | suppresses proton transfer (H switches median 353 -> 0); whether that is physical is not known; ahb21 XC 18/36 > 5 T0 is the canonical chi2 tail of 6 dof (CSR) | (d), operator F4 | heating removed, physics of the suppressed PT unchecked |
| `react_frag_max_variants` | LRU cap | 0 (off) | cap 32: peak RSS 10.2 GB -> 0.78 GB (sn2_w30 E rep 0, n = 1, ENS) | - | trajectory differs after the first re-entry | (b) | only matters for E without P |
| `rev_bo13_guard`, `rev_bo13_ordinary_join` | 1,3 formation guards | off | none (INV L1) | - | - | (c) unless wanted | no measurement in two months |
| `topology_mode react` | react topology | constant | - | - | - | stays opt-in | not a default question |

## 4. Interactions that a single-switch number does not show

- **WELL x PT** (CMB): non-additive on PX13 (+61.44, n = 13) and PArel (+6.11, n = 20); PArel stays the only large
  Rule-A violator of every bundle (+5.2 to +5.8, n = 20; three cations carry 100 % of it, TODO.md).
- **soft + CSR + E + P**: soft acts only in constant topology, E + P only in react, CSR in both (static offset; in react a
  dynamic effect only through the ensemble variants, S7: CSR alone = M1 in 56/56 pairs). XC in S7/S8 ran on the M1
  basis (no WELL/K2/PT): **B1 + XC was never measured**. The attribution of the XC effect to CSR is by elimination
  (arm EP + CSR without soft not run, S8).
- **PW** acts statically only together with the strength form as measured (C4); its MD risk (M6) was measured before W5.
- **TM**: `rev_tm_x_depth` changes only MOR41 (56/95) and is additive with B3 (MOR41 37.47, M27); with `sigmapi` it
  changes H2 on Pt (TODO.md), with the metal guard it was not measured.
- **hbq family**: kcap 18.45 (preset) bounds react; bounded is redundant (RH, M27).
- **`charge_groups`**: any explicit value disables the `metal_ions` groups implied by `rev_cation_nonbonded`
  (IP/IQ: CHB6 2.41 -> 51.88, M27). Users of `ionpairs` or `auto` lose the CHB6 fix silently.
- **`rev_linear_guard`** acts in constant-topology MD and single points (27 structures, M27), not only in react.
- **metal guard + `rev_window_c2`**: recommended together (PT section 6); measured together only in the FD check.
- **`inversion_sort_xtb`** moves gfnff, not revgfnff; Rule-A margins of all bundles change (section 2).

## 5. Candidate bundles

| bundle | switches on top of today | static (M27, 52 sets) | MD evidence | measured together? |
|---|---|---|---|---|
| B0 | today's preset/auto (3.1) | mean 37.64; A 19/2 vs G | W5 campaign (RH, S1) | yes |
| B1 | + WELL + K2 + PT | 27.83; A 3/2; B 8/1 vs B0 (7 within gfnff + 0.05); sugar 0.686/0.414 | M2 = ALL on 8019c6db without W5 (CMB n = 180); S1 M2 with W5 n = 12 pairs per system and T | static yes; MD not on today's binary; FD gate never |
| B1s | B1 + `rev_frag_soft_charge` (option: + C14) | 27.66; A 3/2; B vs B1 none (with C14: A 4/2, B UPU23 +0.19, SCONF +0.10, sugar 0.744/0.493) | none (soft inactive in react; constant-topology MD untested) | static yes (M27); MD no |
| B2 | B1s + react-only preset: `rev_metal_form_guard` + `rev_window_c2` (+ XC = E + P + CSR only under react, if F4 = yes) | = B1s (react-only switches do not act statically) | metal guard on Pt4 (B0 basis, n = 8), XC on M1 basis (S7 n = 46, S8 n = 30) | **no** |
| B3 | B2 + PW + TM + LG + CSR also static + C14 | B3C: 24.83; A 5/2 (PArel +5.23, IL16 +1.24, ICONF +0.18, UPU23 +0.16, INV24 +0.07); B vs B1 5 (IL16 +1.81, BHDIV10 +0.31, UPU23 +0.19, BHPERI +0.14, SCONF +0.10); PX13 38.48, MOR41 37.47 (fitted) | none for the combination | static yes (M27); MD **no** |

A react-only preset for XC needs code (CSR is one switch for static and react); it would keep the IL16 violation out
of static runs. Not implemented, not measured.

## 6. Inconsistencies in the repository (correction list, not corrected here)

1. **Structure counts.** `test_cases/GMTKN55-testset` holds 2462 `struc.xyz` in 54 directories; the 1505 reactions of
   55 sets (BH76RC uses the BH76 directory) reference 2442 of them; 20 are unreferenced (BHPERI 9, BH76 7, PX13 3,
   S22 1) (script `count.py`, M27). So 2462 is right for md5/bitwise gates over all files (FRAG_SOFT, CSR, STAGE3A
   2.11 "2992/2992 (GMTKN55 2462, MOR41 95, S30L-CI 90, sugar 345)" is internally consistent), 2442 for MAD
   harnesses. Wrong: RH line 162 ("keine der 2972 Strukturen (GMTKN55 2462, ...)" mixes both) and CMB line 99 (the
   reason "aeltere Validierungen (54 Teilmengen)" is not the cause; the difference is the 20 unreferenced files).
   MOR41: 95 referenced structures, 285 `mol.xyz` files on disk (STAGE3A lines 652/698 "MOR41 285").
2. STAGE3A 2.11 reports 70 MOR41 structures changed by the TM switch (with D_L 10), CMB/M27 56 (D_L 0): different
   settings, not a contradiction, but neither text names the other.
3. PT_STORM cites `test_cases/reaction_md/reactions-doebereiner-pt4.json`; the directory does not exist on this branch
   (the file is in worktree `agent-a4a709b392722201f`, scenarios branch not merged), so section 4 of PT and the test
   `cli_simplemd_28_rev_react_metal_guard` depend on a file this checkout lacks (test not run here).
4. `rev_metal_form_guard` date: help text Nov 21, ff_methods CLAUDE.md Nov 23, commit 9ed90ffc Nov 24.
5. ff_methods CLAUDE.md: the `rev_fading_remove_in_place` bullet says "default false" without the react preset; the
   bullet for `rev_linear_guard`/`hb_qassist_kcap`/`rev_react_p1_definite` says "default off" and then lists the preset.
6. OV (Nov 16) lacks every switch added since (section 1) and still states the pre-Nov-20 preset; its 5.3 still says
   275 exported defaults (now 331).
7. INV lists `cn_zero_guard` as PF with revgfnff false (preset true since Nov 20) and 309 PARAMs (now 331).
8. `hb_qassist` help text contradicts itself (INV #2, open); `rev_cation_nonbonded` PARAM true vs effective false for
   gfnff (INV #1, open).
9. OV row `ion_q2_k`: "IL16 19.56 -> 7.13 at k = 2.74" holds only with `charge_groups ionpairs` and on an older basis;
   on B1 M27 gives 26.84, and without ionpairs the switch has no effect.
10. Root CLAUDE.md line on atom-order dependence ("inversion part fixed by default since Nov 24") is true for gfnff; for
    revgfnff the inversion part was already order-independent through `orbit` since Oct 10.

## 7. Measurement plan (Sonnet order)

Binaries: candidate = `release_m/curcuma` (CPU, `d4133d75`, md5 above); Rule-A reference = the same binary with
`-method gfnff` (current gfnff) and, for comparison with older documents, `-gfnff.inversion_sort_xtb false`; GPU
parity: `release_m_cuda` (not checked by me which commit it carries; the agent records `git describe` and md5).
Process limit 3, `systemd-run --user --scope -p MemoryMax=12G -p OOMPolicy=continue`, `-threads 1`,
`-gfnff.cache_topology false`, fresh directory per run. Report: one table per part, n with every number, <= 100 lines.

Flags: WELL = `-gfnff.rev_well_form strength -gfnff.rev_well_strength_ionic 8 -gfnff.rev_well_mixed_hb_min_ring 7`;
K2 = `-gfnff.rev_share_halogen_donor true -gfnff.rev_over_exclude_halogen_pairs true`; PT = `-gfnff.rev_share_h_first true
-gfnff.rev_share_halonium_rule true -gfnff.rev_x_bridge_share true`; SOFT = `-gfnff.rev_frag_soft_charge true`;
C14 = `-gfnff.coulomb_14_oo_scale 0.9`; CSR = `-gfnff.rev_charge_state_ref true`; PW = `-gfnff.rev_over_partner_weight true`;
TM = `-gfnff.rev_tm_x_depth 46.5`; LG = `-gfnff.rev_linear_guard true`; MG = `-gfnff.rev_metal_form_guard true
-gfnff.rev_window_c2 true`; XC = `-gfnff.react_frag_charge_ensemble true -gfnff.react_frag_proton_assign true` + CSR;
REACT = `-gfnff.topology_mode react`; every dE_jump statistic with `-gfnff.disp_c6_fused false`.

| part | arms | data | evaluation | estimated wall (3 processes) |
|---|---|---|---|---|
| P1 FD gate (mandatory) | B0, B1, B1s, B1s + C14, B3C | 16 library structures incl. charged ones (as RH), `-dump_gradient` vs central differences of `-sp`, h = 1e-4 A, all 3N | max abs(ana - FD) per structure; gate 1e-5 Eh/A | < 30 min |
| P2 ablation on B1s | B1s minus one of: `rev_over_coord`, `rev_valence_share`, `rev_h_not_sp`, `rev_blend_repulsion`, `rev_bond_weight`, `rev_term_weights`, `rev_well_table v2`, `rev_share_form legacy`, `hb_coop_term off`, `hb_qassist off`, `inversion_role_rule reference`, `rev_cation_nonbonded false`, `rev_share_donor_rule`, `rev_share_onium_rule`, `rev_budget_fix_h`, `rev_over_budget` (each false) | 2972 harness (`_m27_switch_review/run_m.py`) | Rule A vs gfnff, Rule B vs B1s, sugar | 16 arms x 20 s |
| P3 charged falsifiers | B0, B1s, B1s + CSR | APA7 (7), APT21 (21), FPT3 (3), 124 falsifier species, PA26 with the e_H convention (scripts `agent-a2330fed1b278608c/_csr/`, copy them first) | MAD per set with n; IL16 check | < 30 min |
| P4 soft hold-out | B1 vs B1s | SN2 paths (26 structures, SOFT; location to be found), G21EA Cl2- (n = 1) | barrier error vs GFN2 path | < 30 min |
| P5 react campaign, neutral | gfnff react, B0, B1, B1s + C14, B1s + C14 + MG, B1s + C14 + MG + LG, B3C | 10 systems nh3_3, hf3, w2, w3, w6, w8, fa2, meoh2, acoh2, nh3_h2o x 600/1200/2000 K x 12 paired replicas, `s1_breadth/drv.py` protocol (react, csvr 10 fs, seed 42, harmonic wall, 20 ps, dt 0.25 with `-md.rev_dt_cap 0`); B0 and the final candidate also with the shipped cap | runs > 10 T0 and the chi2 tail test (5 T0 only for >= 10 atoms: nh3_3, w6, w8, fa2, meoh2, acoh2), collapse definition of CMB, NaN, non-event Epot steps >= 100 kJ/mol, paired differences against B0 with bootstrap CI | about 20 min per arm without cap (s6: 6-9 s per small run), about 3 h per arm with cap |
| P6 react, charged | M1 = B0, XC on B0, XC on B1s + C14, EP + CSR without soft | S7 structures (`s7_large/structures`): f_w10, f_w30, oh_w10, oh_w30, cl_w30, sn2_w30, h3o_w30 x 1200/2000 K x n = 3 | as P5 plus proton-transfer count, charge location | about 70 min per XC arm (S7: 296 s median per run) |
| P7 metals | B0, B0 + MG, B1s + MG | Pt4 Doebereiner seeds 1-8 (JSON only in worktree `agent-a4a709b392722201f`, copy), Fe4 Haber-Bosch, Pt7 | rebuilds, wall, sum and sum abs dE_jump (`disp_c6_fused false`), event pattern | 126-324 s per run with guard, up to 1339 s without (PT) |
| P8 NVE | B0, B1s + C14, B3C | 5 systems of CMB, 2 ps, dt 0.0625, n = 3 | slope of Etot, max deviation | < 15 min |
| P9 constant-topology MD | B0, B1s, B1s + C14 | 10 systems 1200 K NVT + 2 ps NVE, n = 3 | drift, max force, NaN | < 30 min |
| P10 GPU parity | B1s, B3C | 16 structures, `-gpu cuda -gpu_strict false`, count fallbacks | abs dE, abs dG vs CPU; which switches force a fallback | < 15 min |

Rule evaluation per static set: n reactions with energy in every arm; violation if MAD > reference + 0.05; report big
(n >= 10) and small separately; open-shell sets excluded and listed; sugar Spearman train/test with n.

## 8. Open questions for the operator (by importance, recommendation first)

1. **F1 Rule-A reference: recommend the current gfnff (`inversion_sort_xtb true`).** With it ICONF (+0.18, n = 17) is a
   new Rule-A violator of every bundle and C60ISO grows to +1.95 (n = 9); with the pprcht sort the documents of Nov 18-20
   stay comparable. Which one counts?
2. **F2 Sugar rule vs Rule A: recommend accepting C14 with the UPU23 exception (+0.16 over gfnff, n = 23).** Without
   C14, WELL lowers sugar train Spearman by 0.005 (n = 174) and violates the sugar rule; with C14 the ranking rises to
   0.744/0.493.
3. **F3 Standing-rule reading: recommend "Rule B may fail where Rule A holds"** (the sentence "darf schlechter sein als
   der Vorgaengerstand, solange besser als gfnff"). B1 fails Rule B in 8 sets, 7 of them within gfnff + 0.05.
4. **F4 XC (E + P + CSR) in react: recommend a react-only preset only after a reference check of proton transfer**
   (XC suppresses it: H switches median 353 -> 0, S7/S8). Is suppressing proton transfer acceptable, and should CSR
   be split into a react-only and a static switch?
5. **F5 `dgam_pi_membership` for revgfnff: recommend preset true** (G4 atom-order goal, cost CARBHB12 +0.07, n = 12).
6. **F6 `rev_metal_form_guard` + `rev_window_c2` as react preset: recommend yes after P7** (Fe4, Pt7).
7. **F7 Archive list (section 0): recommend marking the nine switches INACTIVE** with TODO entries, as the repository
   rule for deliberate dead paths asks.
8. **F8 PW and TM: recommend keeping both opt-in** until P5 (PW) and an independent TM reference set (TM) exist.

## 9. Not checked

- No MD, no gradient/FD check, no GPU run, no optimisation in M27; all MD statements are copied from the sources with
  their binaries (8019c6db, 5d94434f, 8de39f91, 6e69a78b, 577a03c7), none on `release_m`.
- Help texts were read only for the new PARAMs and the INV #1/#2 items; the other 308 help texts not re-read.
- The falsifier sets of CSR, the SN2 paths of SOFT and the Pt4/Fe4 inputs are not on this branch; not rerun.
- `release_m_cuda` commit and md5 not checked. BH76RC gfnff 45.60 vs 49.07 (INV #9) not investigated.
- Whether the 0.9 of `coulomb_14_oo_scale` was fitted on the sugar train or test split was not checked.
