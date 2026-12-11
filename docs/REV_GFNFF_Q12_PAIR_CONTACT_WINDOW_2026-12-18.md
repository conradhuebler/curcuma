# RWP8 Q12: react contact window per element pair, `react_contact_window_pair` (Dec 18, 2026)
🤖 AI-generated, ⚙️ machine-tested only. Opt-in `-gfnff.react_contact_window_pair` (default false = bitwise), CPU react only, GPU = counted CPU fallback, no new member (ABI stays 45; reuses `RevTransition::c_scale`). Code: PARAM `gfnff.h:423`, `reactContactPairFactor` `gfnff.h:1226`, scan `gfnff_method.cpp:3590-3601, 3643-3646, 3889-3894`, fallback `gfnff_gpu_method_impl.h:988`; error together with `react_hbond_window_scale != 1`. Scripts `test_cases/revgfnff_q12/` (runs not for commit), ctest `cli_gfnff_31`. No ORCA. **Result**: Cl-H storm and Cl-H entries at H-bond distance gone (0 of 29 begins > 2.0 A), Cl-O formations cut, NVE with cc+ue -1.13; acceptance fails on A1 ([W+cc] -3.51), A3 (count 0.60-0.73) and A5/A7 (fh2o PT step 24.16 -> 27.42).
## 1. Rule and pair table (`q12_ref_pairs.py`, fixed before any Q12 MD; entry 1.611 f thr, s = 1 at 1.189 f thr, revert 1.739 f thr)
H pairs: f = max(1.05 r(HX) / (1.189 thr), 0.95 d_HB / (1.611 thr)), r(HX) = 0.92 / 1.27 / 1.41 / 1.61 A (HEAVY28 0.915-1.590, r2SCAN-3c A1h_mol 0.923-1.611), d_HB = shortest X...H-D minimum (AHB21 + r2SCAN-3c A2_min, A1_cplx, A1n_cplx; H nearest to D != X, r >= 1.25 r_DH; n = 62/72/47/37). Heavy pairs X-O: f = 1.05 r(HOCl) / (1.189 thr) (W4-11/hocl 1.694 A, the single-bond molecule; ClO 1.575, ClO4- 1.449 shorter), Br-O/I-O on the same r/thr (no HOBr/HOI in the data: **assumption**). F-O (HOF 1.435, contact 2.415) and Cl-N (contact 3.344) not in the table: no F-O/Cl-N begin in any Q12 log.

| pair | r_cov sum | entry today | new entry | new s = 1 | new revert | f | reason |
|---|---|---|---|---|---|---|---|
| F-H | 0.92 | 1.587 | 1.310 | 0.967 | 1.414 | 0.825 | covalent bound (HF 0.92 x 1.05) binds; H-bond bound 0.823 (AHB21/2 1.375 A) |
| Cl-H | 1.32 | 2.169 | 1.807 | 1.334 | 1.950 | 0.833 | covalent bound binds; H-bond bound 0.830 (AHB21/6 Cl...HF 1.894; ClH2O- 2.194) |
| Br-H | 1.49 | 2.448 | 2.204 | 1.626 | 2.379 | 0.900 | 0.95 x 2.320 A (A1_cplx_OH_Br_F, O-H donor); covalent 0.819 |
| I-H | 1.68 | 2.705 | 2.475 | 1.827 | 2.672 | 0.915 | 0.95 x 2.606 A (A1_cplx_I_OH_F); covalent 0.847 |
| Cl-O / Br-O / I-O | 1.64 / 1.81 / 2.00 | 2.695 / 2.974 / 3.221 | 2.412 / 2.662 / 2.883 | 1.780 / 1.965 / 2.127 | 2.604 / 2.873 / 3.112 | 0.895 | s = 1 at 1.05 r(HOCl); contacts 3.095 / 3.289 / 3.563 (AHB21/5, A1_cplx) stay outside |

Deviation from the brief, named: the revert (1.08 x entry) cannot sit outside the bridge minimum while the entry sits inside it; the revert lies below the Cl...H minimum (1.95 < 2.12 A), so a begun formation is released at the H-bond distance. Error found: the 1.25 asymmetry filter dropped the shared-proton F...H 1.320 A of A2_min_fh2o (f would be 0.790 < 0.825, same result).
## 2. Cl-O: a window problem (`q12_clo_dist.py`, `q12_events.py`, master instance)
800 K NVE (2502 frames per run, off and W): shortest Cl...O per frame median 3.03-3.07, minimum 2.69-2.75 A in the 5 runs without Cl-O chemistry; every off Cl-O begin sits at the entry (NVE n = 10, 2.628-2.695; NVT n = 13, 2.690-2.696 A): the plain entry touches the thermal shell edge. 2000 K NVT: frames below 2.410 A 0.000-0.104 (W), the shell still reaches 2.29 A (W s42: 2 begins at 2.37-2.41, 22 Cl-O formations).
## 3. Acceptance (protocols of Q10/Q11 unchanged; dt 0.25 fs in all 24 NVE, 24 NVT and 9 cluster logs; seeds 42-44)

| | criterion | off | [W] | [W+cc] | [W+cc+ue] | met |
|---|---|---|---|---|---|---|
| A1 | NVE median drift >= -2.11 (n = 6) | -6.33 | -5.80 | -3.51 (cl -6.59/-6.06/-4.42, h3o -2.00/-2.60/-1.61) | -1.13 (cl -0.93/-1.28/-0.99, h3o -0.90/-2.06/-1.56) | no ([W+cc]) |
| A3 | master begins +-30 % (sum, n = 6) | 1334 (cl 637, h3o 697) | 904 (0.68) | 968 (0.73) | 952 (0.71) | no |
| A3b | Cl-H begins at r > 2.0 A (NVE) | 336 of 337 | 0 of 9 | 0 of 8 | 0 of 12 | yes |
| A4 | NVT 2000 K 2 ps: collapses / limit stops | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | yes |
| A4 | sum dE_jump (abs sum), kcal/mol | +55.0 (947.5) | -75.7 (245.8) | +32.2 (215.1) | +27.5 (135.7) | [W]: no (sum) |
| A4 | Cl-O formations (log, 3 cl runs) | 14/37/9 | 22/0/0 | 6/0/0 | 0/1/0 | yes |
| A5 | ClH2O- NVT 800 K 1 ps: Cl-H begins (n = 3) | 19 (3/7/9, all > 2.0 A) | 2 (1/0/1) | 2 | - | yes |
| A5 | carried PT scans, largest step fwd / bwd | 24.16 / 28.11 | 27.42 / 28.11 | 27.42 / 28.11 | - | no |
| A6 | 562 GMTKN55 (scorecard f) | - | 562 equal | 562 equal | - | yes |
| A7 | scorecard vs frozen f113 (`revgfnff_scorecard/q12_pair_window{,_cc}.md`) | - | PT fwd R, NVE G (+0.54) | PT fwd R, NVE G (+2.82) | - | no |
| A8 | `cli_simplemd_18` (H2 bath, no listed pair) | fails on HEAD and new: gfnff slope 5.64e-6 > 2.0e-6 Eh/ps; rev 6.85e-4 <= 9e-4, 286 rebuilds | switch via REV_EXTRA: same numbers | | | report (limit not changed) |
| off | bitwise | 975 + 15 SP + 4 react MD (20/250 fs) md5 equal (`q12_bitwise.py`); 1 ps react NVE logs (off 6, cc 6) vs the Q11 binary: 12 of 12 equal (`q11_logcmp.py`) | | | | yes |

A3: 337 of the 637 off begins of cl_w30 are Cl-H H-bond entries (cl: 637 -> 213 with W+cc), h3o unchanged (697 -> 755): the criterion counts the events the switch is meant to remove. PT: fh2o fwd step at frame 3 (F-H 1.314 -> 1.256 A), equal to Q11's 0.78 arm (27.42): **Q11's cause (F-H window end below r(HF)) is refuted** (window end now 0.967 > 0.92 A, same step). Cause (inferred from both arms, not isolated): the r2SCAN-3c FH2O- minimum has F...H 1.32 A (r/thr 1.34), at the new entry, so the master F-H bond never forms on the fwd path (only variants begin it); clh2o fwd 11.63 -> 12.62 (W); with cc h7o3/h9o4 fwd 13.38/15.95 -> 5.26/6.48 (`q12_pt.py`).
## 4. Causes and recommendation
- A1 [W+cc]: the cl_w30 drift (-4.4 to -6.6) is the Q9 follow-row loss, not the window (inferred: with ue the same arm gives -0.93 to -1.28); the variant limit is not the driver (0 stops, NVT and NVE).
- PT/A7: for F-H no factor separates H-bond and transfer (minimum 1.32 A vs covalent floor entry 1.31 A); for Cl, Br, I the gap exists. A rule with f(F-H) = 1 would be a post-hoc change and was not run.
- (A) hybridisation blend: not yet; first an operator decision on F-H (exempt or keep) and on A3 (counts include the removed H-bond entries).
## Q12b F-H skip (Dec 19, 2026)
Operator decision: F-H out of the pair window. Opt-in `-gfnff.react_contact_window_pair_skip` (String, default '' = the Q12 table bitwise; PARAM `gfnff.h:427`, parser `parseReactContactPairSkip` `gfnff.h:1253`, scan `gfnff_method.cpp:3600-3611`, set-up check `:828`): listed table pairs keep factor 1.0; a pair outside the table (F-H, Cl-H, Br-H, I-H, Cl-O, Br-O, I-O) is an error, also for a static `-sp`; no new member, ABI 45. ctest `cli_gfnff_32`. Scripts `test_cases/revgfnff_q12/q12b_*.py`, `q12b_run_each.sh`. No ORCA. Arms: WS = pair + skip F-H, WScc, WSccue.
- Off bitwise vs the Q12 binary (`q12b_bitwise.py`): 975 SP (also with pair + skip), 15 SP x 2 (off; pair true), react MD 20/250 fs (off and pair true; MD hashes = Q12's); W NVE logs 6 of 6 equal. **cl_w30 and h3o_w30 hold no F**: WS/WScc/WSccue NVE and NVT logs equal the Q12 W/Wcc/Wccue logs (36 of 36, `q11_logcmp.py`), so B2-B4 repeat the Q12 numbers; on F/O/H systems WS equals off (ctest, path md5).

| | criterion (fixed before) | off | WS | WScc | WSccue | met |
|---|---|---|---|---|---|---|
| B1 | carried PT, largest step per system not > off: fh2o fwd / bwd | 24.16 / 28.11 | 24.16 / 28.11 | 24.16 / 28.11 | 24.16 / 28.11 | yes |
| B1 | ohh2o fwd / bwd; clh2o fwd / bwd | 16.01 / 11.04; 11.63 / 13.05 | equal; **12.62** / 13.05 | equal; **11.79** / 13.05 | equal; **11.79** / 13.05 | **no** (clh2o fwd) |
| B2 | NVE median drift >= -2.11 (n = 6) | -6.33 | -5.80 | -3.51 | -1.13 | yes (WSccue) |
| B3 | NVT 2000 K 2 ps (n = 6): collapse / limit stop; Cl-O formations (3 cl runs); sum dE_jump (abs sum) | 0 / 0; 14/37/9; +55.0 (947.4) | 0 / 0; 22/0/0; -75.7 (245.8) | 0 / 0; 6/0/0; +32.2 (215.1) | 0 / 0; 0/1/0; +27.6 (135.7) | WSccue yes, WS no (sum) |
| B4 | A3' (post hoc): master begins minus Cl-H begins > 2.0 A, sum n = 6, +-30 % | 998 | 904 (0.91) | 968 (0.97) | 952 (0.95) | yes |
| B5 | 562 GMTKN55/Q5 bitwise (scorecard f) | - | - | - | 562 equal | yes |
| B6 | scorecard vs frozen f113 (`revgfnff_scorecard/q12b_skip_fh_ccue.md`) | - | - | - | PT fwd R (clh2o +0.16), NVE G (+5.20), others = | **no** |

- F- + 25 H2O (`q12b_fh2o.py`: cl_w30, Cl -> F, the 25 waters nearest by O kept, **choice made here**; NVT 800 K 1 ps eq, then 1 ps NVE, n = 3): F-H begins at r > 1.4 A off 0/0/12, WSccue 0/0/16 (all at 1.57-1.59 A = plain entry, all undone; one kept F-H formation in s42 and s43 each, both arms); drift off -10.42/-3.39/-6.39, WSccue -1.02/+1.42/-0.71 kcal/mol/ps. With F-H skipped the shell entries return (they are the plain-window entries of Q11); the drift gain is cc+ue, not the window (WS = off here).
- B1 cause (inferred from the event logs, not isolated): on clh2o fwd off logs a kept master Cl-H formation before the O-H break; under the pair window only variants begin Cl-H (r/thr 1.316 of the plain threshold) and the master logs the O-H break alone, so the step at frame 14 lands without the Cl-H bond: the fh2o mechanism of Q12, now for Cl-H. Present since Q12 (W 12.62, Wcc 11.79), hidden there behind the fh2o step. The F-H skip fixes fh2o (27.42 -> 24.16) and nothing else.
- B7 `cli_simplemd_18` (report only): this shell's `nproc` 1 comes from `OMP_NUM_THREADS=1` (affinity 32 CPUs, no cgroup CPU limit); with OMP_NUM_THREADS 1, unset and 6 the same binary gives the same numbers (gfnff slope 5.636e-6 > 2e-6, rev 6.85e-4, 286 rebuilds; the test pins `-threads 1`): not a core-count effect.
- **Not a preset candidate**: B1 and B6 fail on clh2o fwd. Flags of the measured combination: `-gfnff.react_contact_window_pair true -gfnff.react_contact_window_pair_skip F-H -gfnff.react_corner_consistent true -gfnff.react_undo_energy_consistent true`.
