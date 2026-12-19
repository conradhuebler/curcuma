# RWP-Q Q13: V1a in react, mechanism of the F1.25 jumps and `react_frag_variant_jump_current` (Dec 19, 2026)

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_REACT_EVENTLOG` by `-gfnff.dev_react_eventlog`.

> Diagnoseschalter am 2026-12-14 entfernt (`CURCUMA_ANIONHYB_LOG`), Befunde unverändert; reproduzieren mit Commit 48919c52.

🤖 AI-generated, ⚙️ machine-tested only. No ORCA. Base B0 = Q12b combination (`react_contact_window_pair true`, `_skip F-H`, `react_corner_consistent true`, `react_undo_energy_consistent true`); V1a = `rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`. Protocols of F1.25 unchanged (20 fs csvr 800 K, 1 ps NVE, dt 0.25 fs read back from all 44 MD logs). Binaries: REF = HEAD f0f09340 (md5 f543fb01), Q13 = 0e7037ef. Scripts `test_cases/revgfnff_q13/` (runs not for commit), ctest `cli_gfnff_33`.
**Result**: the F1.25 reading (the rule switches the hyb step of a variant's N when its neighbour count changes) is **refuted**; the blend `rev_anion_hyb_blend` was **not built** (agent decision, below); built instead the reporting fix of the measured mechanism. With it C1, C3-C6 are met, **C2 fails** (CH3NH-), and in 2 of 6 CH3NH- NVT runs with V1a the C-N bond dissociates: V1a is not react-suitable, no preset candidate.
## 1. Mechanism (`q13_events.py`, `q13_sp_events.py`; env logs `CURCUMA_REACT_EVENTLOG`, new `CURCUMA_ANIONHYB_LOG`, new `REACT_EVSTATE` line)
- F1.25 reproduced bit for bit on its own base (no B0 flags): NH2- s44 drift -3.63, largest variant jump 18.58; CH3NH- s42 -6.92, 19.40 (n = 1 each).
- Its 9 variant events >= 4 kcal/mol are Q10-type undo/demote/promote jumps carried by the bond term (+13.6 of +18.6, -19.4 of -19.4), at N1-H83 and O30-H31; the rule had fired in the instance in 2 of 9; at 18.6 the weight was 0.000, at 19.4 0.118.
- Single points at 3 events (frames 2 fs before/after, fresh -sp, same geometry and topology with and without V1a): rule offset +13.65 -> +13.72, +29.25 -> +29.49, 0.00 -> 0.00 kcal/mol (change 0.07 / 0.24 / 0.00 against jumps -7.15 / -19.40 / +8.51): the jumps are not the rule.
- With B0 (n = 3 per system) only 3 variant events reach 2 kcal/mol (2.67, 8.51, 3.51), all in one instance, weight <= 0.003, idle >= 30 / 334 / 541 steps, re-entered at a plan change; their charges were 1.04 / 2.79 / 5.19 Bohr old (all variant events: median 0.038, n = 391); 8.51 = +33.2 Coulomb: a stale 'before' energy, not a surface jump.
- The rule state per corner: 115 changes between consecutive topology builds of one instance (one run, NH2- s42), each in a build of a react event (N-H/O-H begin/revert): the stage-1 corner blend already weights sp2/sp3. A proton-weighted blend on top would duplicate it; therefore not built.
## 2. Fix (opt-in `-gfnff.react_frag_variant_jump_current`, default false; PARAM `gfnff.h:399`, `gfnff_frag_charge.cpp:1101, 1107, 1129-1137`)
An event of a charge variant not evaluated in the preceding energy call reports dE_jump = NaN ('n/a', left out of the MD statistics). Reporting only: no new member (ABI stays 45), no GPU path (CPU ensemble code; nothing to fall back from), static -sp untouched. In the 6 NVE runs 371 of 1271 variant events (29 %) become n/a. Diagnostics (log only): `CURCUMA_ANIONHYB_LOG=1` (`gfnff_method.cpp:12236-12253`), `REACT_EVSTATE` with `CURCUMA_REACT_EVENTLOG` (`:4708-4714`, `:20659-20668`).
## 3. Acceptance (fixed in the task; arms [B0], [B0+V1a], [BL] = B0 + V1a + fix; n = 3 seeds per system)
| | criterion | B0 | B0+V1a | BL | met (BL) |
|---|---|---|---|---|---|
| C1 | NVE drift median, NH2- / CH3NH- (kcal/mol/ps), not > 1.0 worse than B0 | +0.12 / -0.30 | +0.72 / -0.51 | +0.72 / -0.51 (trajectories = V1a) | yes (0.60 / 0.21) |
| C2 | master plan changes median (sum), <= 2 x max(B0, 20) | 721 (2244) / 0 (0) | 679 (1689) / 48 (193) | as V1a | **no** (CH3NH- 48 > 40) |
| C3 | largest variant rebuild jump, unweighted, <= 8 kcal/mol | 0.25 | 8.51 | 0.09 | yes (V1a alone no) |
| C4 | NVT 800 / 1000 K, 2 ps: collapses (rc, NaN, t_end, d < 0.5 A), n = 12 per arm | 0 | - | 0 | yes |
| C5 | carried PT scan: largest step of dE vs B0, fwd / bwd (B0's own largest step 29.58 / 103.72) | - | 0.00 / 14.29 | 0.00 / 14.29 | yes (<= B0) |
| C6 | hold-out 3 (f124 script, imported) and 975 SP md5 | - | 0.702 | 0.702149, 20 of 20 errors equal, 975 md5 equal | yes |
| C7 | scorecard vs frozen f113, all axes incl. `--with-md` (`revgfnff_scorecard/q13_b0_v1a{,_jc}.md`) | - | PA LOO 27.01, HO1 29.03, HO2 16.76, NVE -1.13, PT fwd R (clh2o +0.16, from B0) | every axis = B0+V1a (time 1.037 vs 1.038, info) | yes |
| C8 | tests | - | - | `cli_gfnff_*` + `gfnff_param_fallbacks` 41/41 (1 GPU skipped; `cli_gfnff_33`: 500 fs, 31 of 229 events n/a, stale up to 5.48 Bohr), `check_gfnff_fallbacks.py` 375 literals 0 mismatches, structinv 293/294 (known formic-acid rotate 3.66e-8), `check_docs.py` 2 known + 2 links to this untracked file | yes |
Off gate (`q13_bitwise.py`): 975 SP (absent = false = true; protonated alone REF = Q13; V1a REF = Q13 + fix), 15 SP x 2, react MD 20/250 fs (2 structures, + NH2- B0+V1a) all md5 equal; BL NVE trajectories = V1a (6 of 6, csv energy columns equal).
## 4. Not counted, but decisive: C-N dissociation of CH3NH- under V1a
r(N-C) NVT: B0 max 1.62 A (6 runs); BL s42 800 K reaches 12.6 A (dissociated), s42 1000 K 4.06 A; NVE median 1.40 (B0) vs 1.43-1.45 A (V1a). Sequence (800 K s42, verbosity-2 rerun, same trajectory): r(N-C) 1.65 -> 1.79 A over 12 fs, then the ensemble cuts the stretched bond in its base fragmentation (hard pass-1 split, not blended) and builds 4 new N/CH3-split variants: plan change +187.2 kcal/mol (1000 K: +132.8), the master breaks N-C at 744 fs. Reading (not isolated): the rule weakens the C-N well (F1.19: bstrength of C-N at an sp2-perceived N 1.2896, at sp3 1.0; not re-measured).
## 5. Options and fazit
- V1a (with or without the fix) is **not react-suitable** by C2 and section 4; no preset 'anions in water (react)' proposed. Would-be flags of a candidate: B0 + V1a + `react_frag_variant_jump_current true`.
- Options: (a) blend the ensemble's heavy-atom split like the proton edges (general defect, also without V1a); (b) apply the anion valence state to EEQ/self-energy only, not to bstrength (new rule, needs PA hold-out); (c) C2 counts N...H-O proton bridges that the stronger base forms (sum |dE_jump| 10.1 / 6.2 kcal/mol over 145 / 48 changes): operator decision whether they count as defects.
- Errors and late decisions: C2 read as limit 2 x max(B0, 20) (also fails with 20); C1 compared by |drift|; the blend of the task was replaced by the fix (task clause 'other mechanism'); FD gate not run for the fix (no surface change; 1 ps trajectories bitwise instead).
