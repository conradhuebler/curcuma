# RWP-Q Q14: blend of the react ensemble's base fragmentation at a heavy-atom bond, `react_frag_heavy_split_blend` (Dec 20, 2026)
🤖 AI-generated, ⚙️ machine-tested only. No ORCA. Base B0 = Q12b combination (`react_contact_window_pair true`, `_skip F-H`, `react_corner_consistent true`, `react_undo_energy_consistent true`); V1a = `rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`; all runs with `react_frag_charge_ensemble` + `react_frag_proton_assign` (Q7 BASE). Binaries: REF = HEAD 378e9fdf built unchanged (md5 0e7037ef), NEW = this change (md5 3a78922a for all measurements; the final build 6d92977a differs only in a PARAM help text: ctest as K5, bitwise G2/G3 and the carried V1a+switch scan re-run, all equal). First build without the eligibility rule (section 3): runs in `runs_build_a/`. Scripts `test_cases/revgfnff_q14/` (runs not for commit), ctest `cli_gfnff_34`. Date in the file name follows the RWP-Q series.
**Result**: the +170 kcal/mol jump is a general defect of the base fragmentation (also B0 without V1a, also fresh single points); the switch turns it into a continuous ramp on carried paths (largest step 6.95 kcal/mol per 0.01 A instead of 169.89). **K1 fails** (distance and plan-change count, both reasons outside the switch, section 3), K2, K3, K5 met, **K4 met only by decomposition** (the surface fails the plain FD gate without the switch). No preset candidate.

## 1. Mechanism (step 1)
Measured (`q14_scan.py`, rigid stretch of the methyl group along N->C of library `methylamide-water25`, 101 frames 1.40-2.40 A, n = 1 path; `-sp -batch`, fresh and carried fwd/bwd):

| arm | largest step, fresh / fwd / bwd (kcal/mol) | at r(N-C) | E(1.75) - E(1.47) | E(1.80) - E(1.47) |
|---|---|---|---|---|
| B0 | 169.89 / 169.89 / 107.92 | 1.84-1.85 A | 14.79 | 14.47 |
| B0 + V1a | 143.10 / 143.10 / 81.13 | 1.84-1.85 A | 9.17 | 8.63 |

- The jump sits at the pass-1 threshold of C-N (s = r/thr = 1 between 1.84 and 1.85 A) in B0 **without V1a** too: a general ensemble defect, not V1a-specific. The plan after the cut puts the -1 on CH3 (carbanion + NH, parity rule: 0 radicals), weight 0.976 (Q13 probe log, plan change #78, n = 1 event; read from the variant keys).
- V1a weakens the C-N well on this path (measured): rise to 1.75 A 9.17 instead of 14.79 kcal/mol; V1a raises E by 33.1 kcal/mol at 1.47 A and by 26.8 at 1.84 A, and by 0 above s = 1 (fresh). Both wells are flat or falling between 1.75 and 1.84 A. The F1.19 bstrength values (1.2896 vs 1.0) were read, not re-measured.
- MD (Q13 runs re-read): CH3NH- B0+V1a s42 reaches 1.775 A (800 K) and 1.742 A (1000 K) in the trajectory frame (10 fs) before the first window entry; B0 alone stays <= 1.622 A (n = 6).
- Not isolated: why fresh variants lose the C-N bond above s = 1 (they perceive their own topology; fresh single points keep a step at s = 1 with the switch on, 89.70 B0 / 62.91 V1a).

## 2. Switch (opt-in `-gfnff.react_frag_heavy_split_blend`, default false; `react_frag_heavy_split_s_max` 1.25)
- Code: PARAMs `gfnff.h` (before `frag_charge_autodetect`), check s_max > 1 in the constructor (`gfnff_method.cpp`, after `react_frag_variant_limit`), block "react_frag_heavy_split_blend" and the edge-limit branch in `fragEnsembleBlend()` (`gfnff_frag_charge.cpp`).
- A master bond between two non-hydrogens that the base fragmentation cuts (s > 1) becomes a window contact between the two base fragments, lambda = prod L(s), L = smootherstep from s = 1 (0, merged corner = the variants of the unsplit fragmentation, same keys) to s = s_max (1, hard split); analytic dlambda/dx through the existing contact-edge gradient. Proton edges unchanged; above `frag_charge_max_edges` heavy contacts are kept first.
- Eligibility (added after the first K2 run, section 3): bonds of the first evaluated topology plus bonds seen at s <= 1 since; a bond the master breaks leaves the set. A bond the master forms inside the window keeps the hard rule until it was compressed below s = 1. New members `m_frag_heavy_eligible`, `m_frag_heavy_seeded`: **plugin ABI 45 -> 46**. GPU: the wrapper's plan check sees k > 0 and falls back (counted); not run on a GPU.
- s_max 1.25 chosen, not fitted. No parameter per element, pair or group.

## 3. Acceptance (fixed in the task; n per cell given)
| | criterion | result | met |
|---|---|---|---|
| K1 | CH3NH- B0+V1a+switch, 800/1000 K NVT 2 ps, seeds 42-44 (n = 6): r(N-C) <= 1.7 A and plan changes <= 20 | r max: s42 1.878 / 1.898 A (without switch 12.58 / 4.06, dissociated), s43/s44 1.614-1.686 (switch never acts, trajectories = without); plan changes 30-739 per run (without switch 23-739); largest plan jump 6.45 kcal/mol (without 187.16 / 132.80) | **no** |
| K2 | B0+switch not worse than B0 | identical trajectories: Q13 systems NVE 6/6 and NVT 800/1000 K 12/12 (md5 of coordinates vs Q13 B0 runs), Q12b NVT 2000 K cl_w30/h3o_w30 6/6 (0 collapses, Cl-O formations 0/1/0, sum abs dE_jump 135.7 kcal/mol); scorecard `revgfnff_scorecard/q14_b0_heavy_split.md` every axis = `q12b_skip_fh_ccue.md` (NVE drift -1.13, PT fwd/bwd 24.16/28.11) | yes |
| K3 | V1a PA ratio 0.702 (n = 20) | 0.702149, 20 of 20 errors equal F1.24 (`q14_k3.py`; static, not react: switch inactive by construction) | yes |
| K4 | FD gate of the assembled surface, switch on | plain: max abs(ana - FD) 2.3e-5 / 1.1e-4 / 3.7e-4 / 6.0e-4 Eh/A at r(N-C) 1.90 / 2.00 / 2.10 / 2.20 A (lambda 0.015 / 0.22 / 0.60 / 0.92), the switch-off surface there 5.9e-4 - 6.6e-4; linearity err_on = (1-lambda) err_merged + lambda err_split to <= 3.6e-8 Eh/A (4 frames x 30 coordinates, h = 1e-4 A, `q14_fd_decomp.py`; B0 and V1a give the same numbers, V1a is inactive at these fresh frames) | by decomposition only |
| K5 | switch off bitwise; ctest | `q14_bitwise.py`: 975 SP md5 (REF == NEW == NEW + switch; V1a REF == NEW + V1a + switch), 15 x 2 SP, react MD 20/250 fs (2 structures; amide-water30 B0+V1a with switch on; methylamide-water25 B0+V1a switch false) all equal; ctest `cli_gfnff_*` + `gfnff_param_fallbacks` 41 passed, 1 GPU test skipped (the task named 16; 41 is the count today); `check_gfnff_fallbacks.py` 377 literals, 0 mismatches | yes |

- K1 reasons: (1) s42 exceeds 1.7 A before s = 1, on the surface the switch does not touch (trajectories frame-identical up to the first window entry); a blend that keeps s < 1 unchanged cannot meet 1.7 A. (2) The plan changes are N...H-O proton-bridge entries (Q13 option c), identical with and without the switch in 4 of 6 runs.
- The blend is a wall, not chemistry: the split corner lies +170 kcal/mol (B0) above the merged one, so the energy ramps over 1.85-2.31 A (largest force about 695 kcal/mol/A on the carried path); C-N heterolysis of CH3NH- is suppressed, not described. NVE through the window not measured (the NVE runs of K1/C1 never enter it, 3/3 identical to V1a).
- Late decision (open): the first build without eligibility made B0 worse in K2 (5 of 6 Q12b NVT runs diverged at a master O-O formation inside the window; Cl-O formations 0 -> 80 in cl s42, sum abs dE_jump 135.7 -> 210.9 kcal/mol, n = 6); the eligibility rule was added after seeing this, criteria unchanged. K1 numbers equal in both builds (6/6 trajectories).

## 4. Found on the way: revgfnff FD error at a stretched C-N bond (pre-existing)
Static `-method revgfnff -sp`, same frame r(N-C) 2.00 A, N1/C2 coordinates: max abs(ana - FD) 1.91e-4 / 1.92e-4 / 1.92e-4 / 1.92e-4 Eh/A at h = 1e-3 / 3e-4 / 1e-4 / 3e-5 A (h-independent, REF binary); `-method gfnff` 3.1e-7 -> 5.7e-10 (falls with h^2). Cause not isolated (same class as the "CH4 socket" of `test_cases/revgfnff_gradient_defects/AUFTRAG.md`?); TODO entry.

## 5. Options
- Switch stays opt-in; no default or preset proposed (K1 not met).
- K1 can only be reached by changing the surface below s = 1 (the V1a well, Q13 option b) or by not counting proton-bridge plan changes (option c): operator decisions.
