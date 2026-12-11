# RWP8 Q11: anion-hydrogen contact windows in react, `react_hbond_window_scale` (Dec 17, 2026)
🤖 AI-generated, ⚙️ machine-tested only. Opt-in `-gfnff.react_hbond_window_scale` (default 1.0 = bitwise: 975 structures, 15 SP, 4 react MD, 11 react NVE), CPU react only, ABI 44 -> 45 (`RevTransition::c_scale`). Scripts `test_cases/revgfnff_q11/` (runs not for commit). No ORCA. Lines: HEAD + this change. **Result**: the scale removes the Cl-H storm (0 Cl-H begins in 1 ps, n = 3) but the pre-registered acceptance fails on A1, A3, A4 and the PT scans. Prerequisite for (A) not met.
## 1. Thresholds (`gfnff_method.cpp` unless noted)
thr = (rcov_X + rcov_H) fat_X fat_H (3607; radii `element_tables.h:35`, fat `gfnff.h` table). **No charge, no hardness in the scan**: the pass-2 shrink rqshrink 0.23 (1515) acts only in the topology perception and the X2- extension (1712); the scan reads geometry only (3392). Switch erf, b = 0.5 (1 + erf(k (r - R)/R)).
- Entry (fresh pair): order o > `rev_bo2_form` 0.1 on R2 = 1.4 thr, k = -6 (3618, 3669) -> **1.611x**; window s from max(0.1, c_now) to 0.9 on the same switch (3890) -> s = 1 at **1.189x**. Release of a formation still at s = 0 (`tight`): c < `rev_tr_begin` 0.02 (3503) -> **1.739x**, not 1.89x (1.89x is the bo3 coordinate, R3 = 1.6 thr, k = -8, of fading-well re-formations and breaks): **error in the Q10 doc section 4 and in the code comment at 3495**.
- Hysteresis 1.611x -> 1.739x. A demoted `well_blend` formation leaves no fading well (20653) and has cooldown `rev_demote_cooldown` 0 (18358): it may restart at the next scan (`react_check_every` 1 in the preset, `method_factory.cpp:571`, every 0.25 fs). **Demote snap**: with `rev_max_transitions` 4 in flight, a new candidate snaps the transition nearest an end (3800, 20770); s < 0.5 -> demote (undo).

| pair | thr / A | entry / s=1 / release (A) | reference H-bond minima (A, r/thr) |
|---|---|---|---|
| Cl-H | 1.346 | 2.169 / 1.601 / 2.341 | 2.117 (1.572, AHB21/5), 2.194 (1.629, r2SCAN-3c ClH2O); AHB21/4, 6, 7 1.89-2.33 |
| F-H | 0.985 | 1.587 / 1.172 / 1.713 | 1.375 (1.395, AHB21/2), 1.586 (AHB21/1) |
| Br-H / I-H | 1.520 / 1.679 | 2.448 / 1.807 / 2.643; 2.705 / 1.997 / 2.920 | none in the data |
| O-H / N-H | 0.999 / 1.051 | 1.609 / 1.188 / 1.737; 1.692 / 1.249 / 1.827 | anionic O 1.68-2.00 (1.68-2.00x), N 1.81-2.11 (1.72-2.01x): outside; S...H 1.42-1.76x partly inside |

Halide contacts (`q11_ref_contacts.py`, n = 9): 5 inside the entry, 7 inside the release radius. **Answer**: the H-bond of a halide sits inside the formation window through one element-blind factor; not an intended HCl channel (ClH2O: HCl + OH- is +50.9 kcal/mol, r2SCAN-3c).
## 2. Contacts at events (cl_w30, 1 ps react NVE from the Q7 800 K states, dt 0.25 fs in 24 of 24 logs, seeds 42-44, master instance)

| arm | Cl-H begins | at r (median, p10-p90) | Cl-H demote / revert | k = 3 before begin | Cl-O begins |
|---|---|---|---|---|---|
| off | 88 | 2.166 (2.160-2.169) | 5 / 79 (revert at 2.344) | 24 of 142 | 0 |
| `react_corner_consistent` (cc) | 373 | 2.096 (1.894-2.165) | 328 / 27 | 479 of 528 | 3 |
| scale 0.78 | 0 | - | 0 / 0 | 0 of 46 | 0 |
| scale 0.78 + cc | 0 | - | 0 / 0 | 0 of 38 | 1 |

Variants log their own events (instance tag added to `REACT_EV`; Q10 counted all instances: cc 2335 Cl-H begins, 27-51 instances). Why cc storms: without the copies the in-flight Cl-H well (s ~ 0.4 at 1.9 A) pulls the shell H inward (begin median 2.17 -> 1.95 A, all instances), the pair stays between entry and release, four fill the limit and every new candidate demotes one per scan. h3o_w30: scale = off and scale+cc = cc bitwise (3 of 3). ClH2O (NVT 800 K 1 ps, n = 3): off 19 Cl-H begins, scale 1 (the real PT, completes at 1.23 A).
## 3. Opt-in and acceptance (value 0.78 = 0.9 x 1.395 / 1.611, fixed from the references before any MD; criteria as given)

| | criterion | measured (n) | met |
|---|---|---|---|
| A3 | undo count +-30 % vs off | scorecard median 156 vs 265 (0.59; cl 75/64/70 vs 243/200/569, h3o = cc) | no (fewer: the off count is mostly Cl-H HB entries) |
| A4 | NVT 2000 K 2 ps: 0 collapse, no limit stop, dE_jump sums not worse | 1 collapse + limit stop (cl s42, 1.612 ps, 23 Cl-O formations); sum +185.0 vs off +55.0 (Q10), abs 377 vs 947 | no |
| A1 | NVE median drift >= -2.11 (Q8 protocol, n = 6) | -3.48 (cl -4.82/-5.33/-4.37, h3o -2.00/-2.60/-1.61); info: + `react_undo_energy_consistent` -1.36 (cl -1.02/-1.80/-1.15), scale alone cl -5.42 (n = 3) | no |
| PT | carried scans, largest step not larger | fwd 24.16 -> 27.42 (fh2o, frame 3); clh2o 11.63 -> 10.71; bwd unchanged | no |
| off | bitwise | 975 + 15 + 4 MD md5 equal; 11 NVE logs equal | yes |

Scorecard (`revgfnff_scorecard/q11_hbond_window_cc.md`): PA, hold-outs, sentinels, sugar, bitwise Q5 identical; NVE G (-6.33 -> -3.48).
## 4. Next causes and options (not built)
- F-H: one factor set by F- (1.395x) puts the F-H window end (0.914 A) below r(HF) 0.92 A: per-element-pair factor (Cl/Br/I vs F) needed (fh2o step R). Cl-O: the anion-acceptor heavy pair enters at 1.611x = 2.695 A, inside the compressed 2000 K shell (off 14/37/9 Cl-O formations), same element-blind factor.
- Variant growth (`react_frag_variant_limit` 256): 65 variants at the stop; the ensemble path multiplies every storm. The h3o share of A1 is the dt-dependent error of Q10 section 5. (A): not now; it needs a contact window that admits only real transfer events for every element pair.
