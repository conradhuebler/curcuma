# RWP-Q Q43 PREREG: softer weighting of the fragment-charge variants (plan changes of the react ensemble)

Status: written Dec 19, 2026, AI-generated (Claude), not reviewed. This file is written in two steps.
Step 1 (this block, written BEFORE the feasibility runs F1/F2 below were started): registration of the feasibility runs and their predictions.
Step 2 (added after F1/F2): sections 1-7 (mechanism, hypotheses, switch variants, emulation, acceptance, cost, risks).

## Step 1: feasibility runs registered before running

Finding from code reading and from the printed plan lines of Q24a (before any run): the plan-change dE_jump is computed in
`gfnff_frag_charge.cpp:1389-1420` as E(now) - sum_prev a_prev(last call) E_v(now). The old plan is evaluated at the current
geometry, but with the weights of the PREVIOUS energy call. If the weights moved between the two calls (proton window sigma,
class softmax), the logged "jump" contains the smooth one-step change sum (a_now - a_prev) E_v of the persisting variants, which
is not a discontinuity of the surface. Q24a V1a (n = 60 runs, 36423 plan lines): the entering variants carry printed weight
0.000 in 76 % of the sum |dE| and at most 0.1 in every line; lines where both the entering and the leaving weight print as 0.000
still carry 35-36 % of the sum with |dE| up to 6.2 kcal/mol.

H4 (measurement artefact): the plan-change dE_jump is dominated by the one-step weight drift of persisting variants.
Cheapest refuting measurement (F1/F2): the same protocol at three time steps. A drift term scales with the step (the weights move
by about dt x velocity per call); a discontinuity does not depend on the step.

- F1: mamide_w25 (CH3NH- + 25 H2O), arm V1a (= Q24a), NVT csvr 10 fs, 1000 K, 0.5 ps, seeds 100-103, dt 0.25 / 0.125 / 0.0625 fs,
  verbosity 2, 1 thread per run, binary = copy of `test_cases/revgfnff_q37/curcuma_b2` (md5 477e49a0).
- F2: cl_w30 (Cl- + 30 H2O), arm B0 (= Q21 B0 flags), NVT csvr 10 fs, 2000 K, 0.5 ps, seeds 100-103, the same three steps,
  verbosity 2 (so that FRAGENS lines are printed; Q21 ran at verbosity 1 and printed none).
- Metric: per cell (system x dt, n = 4 runs pooled) the median |dE| of the printed plan-change lines and their sum |dE| per ps.
- Prediction of H4: median |dE| ratio dt 0.125 / dt 0.25 in 0.35-0.65 and dt 0.0625 / dt 0.25 in 0.12-0.40, sum |dE| per ps
  falling with dt. H4 refuted if the median ratio for dt 0.0625 / 0.25 is above 0.6 in a system (the jumps are then step independent).
- Side metric: share of sum |dE| in lines with |dE| >= 1 kcal/mol at each dt (a true discontinuity keeps its large lines).
- Reproduction check: seed 100 of F1 at dt 0.25 for 2 ps against the Q24a log of the same seed (binary of Q24a cce56f08 differs;
  reported, not required to be bitwise).

### Step 1b (added after F1/F2 had been evaluated, before F3 was run)
F1/F2 result (q43_feas_analyse.out): the median plan |dE| falls with dt in mamide_w25 (ratio 0.23 at 0.125, 0.06 at 0.0625; H4
not refuted by its registered rule), but the p90 (0.26-0.28 kcal/mol) and the run sums of seed 103 (134 / 123 / 89 kcal/mol per ps)
do not; cl_w30 has too few plan lines (28-49 per cell, 2 of 4 runs without any) to judge. So the population splits: many small
drift-like lines plus a step-independent tail. F3 decides which term carries the tail, using the per-call variant list that
verbosity 3 prints (weight and E - E(reference rule) of every weighted variant in every call; found by a 3 fs probe).
- F3: mamide_w25 V1a 1000 K seeds 103 and 101 at dt 0.25 and seed 103 at dt 0.0625; cl_w30 B0 2000 K seed 103 at dt 0.25;
  0.5 ps each, verbosity 3. Check first that verbosity 3 does not change the trajectory (status rows vs. the F1/F2 run of the same seed).
- Decomposition per plan change (exact identity of the code, line 1420): dE = D + N - Lv with D = sum over persisting keys
  (a_now - a_prev) E_v(now), N = sum over entering keys a_now E_v(now), Lv = sum over leaving keys a_prev E_v(now); E_v(now) of a
  leaving key is not printed and is replaced by E_v of the previous call (error reported as the residual).
- Registered reading: if |D| carries >= 70 % of the sum |dE| of the plan lines, the plan jump is mainly the one-step weight drift
  (H4 holds); if N + Lv carries >= 50 %, a variant enters or leaves with weight (a real discontinuity, H3/H6).
  Control: the same D evaluated at calls WITHOUT a plan change (the drift that is never logged).

### Step 1c (added after F3/F4 had been evaluated, before F5 was run)
F4 (Q21 B0Xh seeds 102, 106, 119, 122, 128 rerun at verbosity 3 with the b2 copy; md.csv equal to Q21 in 5 of 5) shows discrete
plan changes of two kinds: heavy-atom merges/cuts of the base fragmentation (Cl1-O at r = 2.10 A, the pass-1 threshold, with the
master's Cl-O bond present) and three-partner swaps of a free hydrogen at a symmetric bridge (weight 0.5 moves to another partner).
- F5: the existing opt-in `react_frag_heavy_split_blend true` (Q14, no build) on B0Xh seeds 106, 102, 119 (verbosity 3), to see how much
  of the heavy-atom class it already removes. Registered reading: heavy-class sum with the switch / without, per seed; the
  trajectories diverge after the first changed call, so only the per-run class sums are compared (n = 3, a hint, not a test).

## Step 2: pre-registration of the lever (written after F1-F5, before any source change)

Files: scripts `q43_plan_parse.py`, `q43_plan_classes.py` (printed plan lines), `q43_feas.py` + `q43_feas_analyse.py` (F1/F2),
`q43_f3.sh`, `q43_f3_decomp.py`, `q43_f3_split.py` (F3), `q43_q21rerun.py`, `q43_discrete.py`, `q43_discrete_kind.py`, `q43_q21_heavy.py`,
`run_f5.sh`, `q43_dump.py`; results `*.out`, `*.json`. Run directories `runs_*` (1 GB, verbosity-3 logs) and `curcuma_b2_copy` are not for commit.
Binary: copy of `test_cases/revgfnff_q37/curcuma_b2`, md5 477e49a0 (= `release_m/curcuma` today). Reproduction: Q24a mamide_w25 V1a
s100 1000 K 2 ps: md.csv columns 1-14 equal, 1036 plan lines, sum 274.68 kcal/mol equal (Q24a binary cce56f08); Q21 B0Xh seeds 102,
106, 119, 122, 128: md.csv equal in 5 of 5; Q21 **B0** seeds 109 and 127 do NOT reproduce (rows differ from row 6): the b2 preset of
this binary contains `rev_well_tail_match_skip_h` (Q24 run_q24.sh: "B0 (skip_h by preset b2)"), so with it B0 runs as B0Xh; the Q21 B0
logs came from 796ddf66 (not re-checked which other preset items differ).

### 1. Mechanism (code of HEAD 3e86da04, `src/core/energy_calculators/ff_methods/gfnff_frag_charge.cpp`)

- **Variants** (`fragEnsembleBlend`, 540-1494). Base fragments at the current geometry (566-672); in proton mode
  (`react_frag_proton_assign`, used by every Q19/Q21/Q24 arm) the non-hydrogens plus hydrogens with a pass-1 H partner are core
  atoms, base fragments = components of the master's react bonds between core atoms with r <= pass-1 threshold (576-592), every
  other H joins the fragment of its closest core atom, or becomes a bridge with one 2-state edge if the second-closest fragment is
  inside the window d = s_B - s_A < `react_frag_proton_width` (0.25, s = r / pass-1 threshold, 601-634). Corners = 2^k assignments of
  the k edges (k <= `frag_charge_max_edges` 4, truncation 757-816); per corner the groups get integer charge placements (rank by
  bare nuclei and radical count, then <= `frag_charge_max_placements` 6 by the free-charge score S, 931-1089). A variant is one
  (grouping, placement) key, a full react GFN-FF instance with fixed EEQ constraint groups (`fragVariant`, 331-376).
- **Weights**: a_v = W_corner x Omega_class x omega_v (1258-1302). W_corner = product of lambda / (1 - lambda) of the edges (886-895),
  lambda = 1 - sigma, sigma = (1 - L(d/w))/2, L = smootherstep (626-628; sigma = 1/2 at d = 0, 0 at d >= w, C2). Omega = softmax(S/sigma_q)
  over the charge classes with `frag_charge_sigma` 0.05 e (1030-1051; S from the free single-constraint Phase-1 charges, cached per master
  topology version, 553-558, 820-844). omega = softmax(-E/tau) inside a class with `frag_charge_tau` 1 kcal/mol (1282-1293). So two weights
  are Boltzmann-like (tau on energies, sigma on charges), the proton weight is geometric. Gradient: b_v incl. the tau term and dW/dlambda
  (1336-1381).
- **Plan and plan change** (1389-1463): the plan is the set of keys with a > 0 (`m_frag_prev_weights`); it changes when that set changes
  (a key enters or leaves). The logged dE_jump = E(now) - sum_prev a_prev E_v(now): the old keys are evaluated at THIS geometry, but
  with the weights of the PREVIOUS call (1398-1420). It is reported as a rebuild event without bond change (1455-1460).
- **Where the logged jump comes from (measured, F3/F4)**: identity dE = D + N - Lv (persisting keys: D = sum (a_now - a_prev) E_v;
  entering N; leaving Lv); residual <= 0.9 kcal/mol per run (`q43_f3_decomp.out`). Two populations:
  (A) **drift**: D plus the first/last-call weight of a key whose proton window is crossed within one step. It is the smooth change of
  the proton-window weights over one MD step times the energy spread between groupings (20-150 kcal/mol between e.g. CH3NH- + H2O and
  CH3NH2 + OH-), not a discontinuity: the inner part (Omega, tau) is <= 1.3 kcal/mol of it per run, all of it is corner weight
  (`q43_f3_split.out`); the same drift at calls without a plan change is 10-300x larger in sum and never logged; max weight entering in one
  call 0.0002 at dt 0.0625 against 0.016 at 0.25 fs; geometry of two entries checked (an H closing 0.024 A per step, `runs_probe`).
  (B) **discrete**: a weight >= 0.1 enters or leaves in one call (`q43_discrete.py`; smooth entries reach at most 0.055 at 2000 K):
  (B1) heavy-atom merge/cut of the base fragmentation: Cl1-O at r = 2.10 A, the pass-1 threshold, with the master's Cl-O bond present;
  whole plan replaced (w 1 -> 1), 5.8-25 kcal/mol each, flapping merge/cut (Q21 B0Xh s106: 28 events, 367.9 kcal/mol);
  (B2) three-partner swap: a free hydrogen 2.6-2.9 A from three waters sits at d ~ 0 (sigma 0.5) and its second partner changes rank
  (warning text at 629-633: "the third enters discontinuously"); weight 0.5 moves to another grouping, 0.2-79 kcal/mol.
- Already known in Q13/Q14 and not repeated here: stale-charge 'before' energies of idle variants concern the VARIANT react events
  (Q13, `react_frag_variant_jump_current`), not plan changes; the hard heavy-atom cut is Q14 (`react_frag_heavy_split_blend`, which keeps the
  hard rule for a bond formed inside the window, 682-697).

### 2. Hypotheses and their test (registered refutation; outcome on F1-F5)

| | hypothesis | cheapest refuting measurement | outcome |
|---|---|---|---|
| H1 | softer weights (larger tau, sigma or proton width) smooth the plan jumps | per-call decomposition: share of the jump carried by the tau/sigma (inner) weights vs the corner weights; discrete share | **refuted as a cure**: inner part <= 6.3 kcal/mol against a corner-weight drift of 85-1441 kcal/mol per run (n = 7 runs, plan and no-plan calls); the drift is not a jump; a wider proton window lowers the drift per call (cosmetic) and does not touch (B1)/(B2) |
| H2 | stale charges of the new/old variants cause the jump | code: every key of the previous plan had a > 0 in the previous call, i.e. was evaluated one step before, and is re-solved at this geometry (1400-1415); measured: identity residual <= 0.9 kcal/mol per run | **refuted for plan changes** (holds for variant react events, Q13) |
| H3 | the integer discretisation of the charge placements is the jump | key changes with an unchanged grouping ('placement' kind) | **refuted**: 0 placement-only plan changes in Q24a (36423 lines, `q43_plan_classes.py`); D inner ~ 0 |
| H4 | the logged plan jump is mainly the one-step weight drift (registered in step 1) | dt scaling (F1/F2) and decomposition (F3) | **holds** for Q24a V1a and the drift-type Q21 runs: D 93-100 % (s103), discrete 0 % in 6 of 6 runs without heavy-atom chemistry |
| H5 | (B1) heavy-atom merges/cuts and (B2) three-partner swaps carry the discrete part | v3 rerun of the largest Q21 B0Xh runs | **holds**: 5 seeds, discrete 691.6 of 835.4 kcal/mol (B1 543.6, B2 148.0) |

### 3. Switch variants (opt-in, default off = bitwise, react ensemble with proton mode only, weight function per variant only, no group parameter)

```
V1 wider proton window (no build; existing PARAM):   react_frag_proton_width 0.25 -> 0.5
V2 softer class softmax (no build; existing PARAM):   frag_charge_tau 1 -> 5 kcal/mol
V3 heavy-atom window (no build; existing switch, Q14): react_frag_heavy_split_blend true
   eligible pair (i,j) non-H, bond in master, seen once at s <= 1:
     L = smootherstep((r/thr - 1)/(s_max - 1)), s_max 1.25; merged corner weight 1 - L, split corner L
V4 multi-partner proton weight (build; 0 new parameters, reuses react_frag_proton_width w):   react_frag_proton_partition true
   for each non-core H:
     s_f = min_{j core in f} r_Hj / thr_Hj  for every base fragment f
     s0  = min_f s_f ; P = { f : s_f - s0 < w }          (always contains the closest)
     g_f = 1 - L((s_f - s0)/w)   (L smootherstep on [0,1]; g = 1 at the closest, 0 at the window edge, C2)
     weight of "H joins f" = g_f / sum_{f' in P} g_{f'}
   corners = product over bridging H of |P_H| states (mixed radix instead of the 2-state bit), cap by frag_charge_max_edges
   on the number of bridging H (the least mixed one, largest max weight, keeps its closest partner, as now);
   gradient: d(weight)/dx by the quotient rule through every s_f in P and s0; two partners: weight_B = g/(1+g) (equals 1/2 at d = 0
   like now; differs from (1-L)/2 elsewhere, so V4 on is not the current surface even for two partners).
V0 (reporting only, optional, no weight change): plan dE_jump measured with the old plan's weights re-evaluated at the current geometry
   (old edges' lambda from current distances, Omega/omega from current energies); removes (A) from the log. Not needed for the
   acceptance below because q43_discrete.py on verbosity-3 logs gives the same split without a build.
```
Recommended build: V4, measured together with V3 (V3 alone already exists). V1 and V2 are listed because they are the literal reading of
"softer weights"; their emulation (section 4) shows no effect on discrete jumps, so they are measured only as controls if at all.

### 4. Emulation before any build (existing logs plus F1-F5)

| cell | logged plan sum (source) | drift (A) | discrete (B1 / B2) | V1 width 0.5 | V2 tau 5 | V3 (measured F5, n = 3) | V4 (emulated) |
|---|---|---|---|---|---|---|---|
| Q24a mamide_w25 V1a 1000 K (n = 30) | 3459.8 kcal/mol | >= 96.6 % (printed weights: no entering weight >= 0.1 in 16469 lines; leaving >= 0.1 at the previous printed line 3.4 %, an upper bound) | <= 3.4 %, 0 heavy-atom lines (Q41) | drift per call ~ 1/2 (scales with dsigma/dd = 1/w); discrete 0 | inner part 0, no change | no heavy events: 0 | no B2 seen in F3 (n = 3 runs): ~0 |
| Q24a same 800 K (n = 30) | 3530.1 | >= 97.7 % | <= 2.3 % | as above | 0 | 0 | ~0 |
| Q21 B0Xh 2000 K (n = 30, sum 1269.9) | 5 largest runs rerun (65.8 % of the sum): 835.4 | 143.8 (17 %) | 543.6 / 148.0 | discrete unchanged | 0 | heavy class 543.6 -> 101.5 on seeds 102/106/119 (-81 %; left: the first merge of a bond formed inside the window); raw plan sum of those 3 seeds 691.4 -> 279.9 (-60 %) | B2 148.0 -> 0 by construction (continuous partner swap) |
| Q21 B0Xh, other 25 runs | 434.5 | unknown | unknown | | | | |
| Q21 B0 (n = 30) | 1167.6 | not reproducible with this binary (see above); association with heavy-atom events is weak (48 % within 4 steps vs 28 % chance coverage) | | | | | |
| Q19/Q24c NVE amide_w30, mamide_w25 | 0.00-0.21 per run (Q41) | | | | | | nothing to remove |

Arm-level expectation Q21 B0Xh: discrete share of the plan sum between 54.5 % (only the 5 rerun runs discrete) and 88.7 % (all of the rest
discrete). V3 + V4 remove (B2) fully and (B1) by ~ 81 % (n = 3, selected seeds): discrete sum -85 % (range -70 to -95 %); raw logged plan
sum -45 to -85 % (the drift stays). Q24a: raw sum unchanged within noise for V3/V4 (drift only), discrete ~0 before and after; V1 would
lower the raw sum through the drift (estimate -30 to -50 %), which K1c below does not count.
Uncertainty: n = 3-5 selected seeds for Q21, n = 2-3 runs for the F3 decomposition; the 0.1 threshold is a rule, not a derivation (largest
smooth entry seen 0.055).

### 5. Acceptance criteria (fixed now; not to be changed after the switch runs)

Arms with the b2 copy rebuilt with V4: BASE = Q21 B0Xh flags (with this binary B0 = B0Xh by preset; checked by md5 of one run first,
if they differ both arms are run) and Q24 V1a flags; variant = BASE + `react_frag_heavy_split_blend true` + V4; control = BASE +
`react_frag_heavy_split_blend true` (V3 alone). All MD runs at verbosity 3 so that `q43_discrete.py` splits drift and discrete (logs
deleted after evaluation, only the per-run json kept).
- **K1 (as specified by the operator, raw)**: share of plan changes in sum |dE_jump| and their absolute sum in Q21 (n = 30, seeds 100-129,
  B0 and B0Xh), Q24 (CH3NH- + 25 H2O, n = 30 per T) and the Q19 NVE systems fall by >= 50 %, and the per-run median below half. Reported
  for every cell. Expected to FAIL in Q24 for V3/V4 (drift only) and to be passable there only cosmetically (V1); therefore K1 raw alone
  does not decide.
- **K1c (deciding, discrete part)**: sum of discrete plan jumps (q43_discrete.py, weight >= 0.1 in/out per call) falls by >= 50 % and the
  per-run median below half, in Q21 B0Xh and B0; in a cell whose baseline discrete sum is < 5 kcal/mol over n = 30 (expected: Q24a, NVE)
  the variant must not add more than 5 kcal/mol. The drift part (A) must not grow by more than 25 % (a steeper weight function would
  show here).
- **K2**: NVE drift amide_w30, mamide_w25 (n = 10 each, Q24c protocol) median not worse than BASE by more than 0.3 kcal/mol/ps.
- **K3**: static scorecard (`scripts/revgfnff_scorecard.py`, rule A/B, protection rule +0.05 kcal/mol per set) unchanged. Answer to the
  question: the switch does not touch static single points of the default method; the ensemble runs only with `react_frag_charge_ensemble`
  (default false) and V4 only in proton mode, so default `-sp`/scorecard numbers must be bitwise (checked by K7); a `-sp` with
  topology_mode react + ensemble + proton assign does evaluate the blend at one geometry, so a static set run with those flags WOULD change
  (only where a hydrogen has two or more partners inside the window).
- **K4**: collapses (rc, NaN, t_end, d < 0.5 A, Tmax > 10 T) and Cl-O formations over n = 30 seeds not worse: collapses <= BASE, Cl-O
  formations not higher by a one-sided Mann-Whitney test at p < 0.05.
- **K5**: FD gate of the assembled `-sp -dump_gradient` surface (h = 1e-4 A, central) on >= 6 frames with a hydrogen that has 2 and 3
  partners inside the window (from F4 frames: s102 around call 7428 and 7871, s128 around 3644) and on 2 frames of a heavy-atom window:
  max |g - g_FD| <= 1e-5 Eh/A.
- **K6**: `ctest -R cli_gfnff_` and `gfnff_param_fallbacks` pass (known failures as listed in Q13 unchanged).
- **K7**: switch absent == false bitwise: 975 structures x 2 (`-sp -dump_gradient` md5, gfnff and revgfnff) and react MD 250 fs on 2
  structures (status lines minus timing) equal to the reference binary 477e49a0.
- **K8**: Q12b path ClH2O- / FH2O- forward and back: hysteresis (max |E_fwd - E_bwd| over the path) and largest single step not larger than
  BASE + 0.1 kcal/mol.

Decision tree:
1. K7, K6, K5 fail -> fix the build, nothing else is evaluated.
2. K1c fails in Q21 B0Xh -> lever closed (report; the discrete part is then something else than B1/B2).
3. K1c passes but K2, K4 or K8 fails -> not a preset candidate; report which cost.
4. K1c, K2, K4, K8 pass, K3 bitwise -> candidate for the operator (preset decision is the operator's); K1 raw is reported, its expected
   Q24 failure is not a reason to reject (it is the drift artefact), but it must be named in the report.
5. V3 alone (control) passing K1c would make the V4 build unnecessary: then report V3 as the candidate.

### 6. Cost

- Sessions: 1 Opus build session for V4 (mixed-radix corners in `fragEnsembleBlend`, quotient-rule gradient, PARAM in `gfnff.h` + fallback
  literal, ctest `cli_gfnff_NN` with a three-partner hydrogen, FD gate): estimate 4-6 h; 1 Sonnet campaign session; evaluation by the
  orchestrator. V1/V2/V3 need no build.
- ABI: V4 adds no GFNFF member if the switch is read from `m_parameters` (like Q14); `FragEdge` is a nested struct of GFNFF (`gfnff.h`), a
  layout change there is a header change of a class the plugin shares -> raise the plugin ABI 51 -> 52 to be safe.
- Compute (1 thread per run, wall times of this session): Q21 cl_w30 2 ps at verbosity 3 ~ 90-120 s (verbosity 1: 41 s), 30 seeds x 3 arms
  (BASE, V3, V3+V4; B0 only if it differs) = 90 runs ~ 3 CPU-h; Q24a 2 ps 76 s (v2) ~ 100 s at v3, 30 seeds x 2 T x 3 arms = 180 runs
  ~ 5 CPU-h; NVE K2 40 runs ~ 0.5 CPU-h; K5/K7/K8 and ctest ~ 1 CPU-h. Total ~ 10 CPU-h, ~ 1.5 h wall at 8 jobs; disk for verbosity-3 logs
  ~ 60 MB per run (delete after `q43_discrete.py`).

### 7. Risks

- V4 changes the equilibrium charge distribution where an H has 2+ partners (also for two partners: g/(1+g) instead of (1-L)/2), i.e.
  proton-transfer paths and PT barriers (K8, PT scans of the scorecard with react flags) may move; the X-H tail and V1a rule interact with the
  window (Q13: V1a broke C-N in CH3NH-).
- Cost: corners become a product of |P_H| states; a free H between 3 waters triples its corners; with max_edges 4 the variant count can
  rise from 2^4 to 3^4 = 81 per placement set (memory: ~10 MB per variant at 96 atoms; react_frag_variant_limit 256 may stop runs).
- C1 only at triple contacts: s0 = min is not differentiable when the closest partner changes while a third partner is inside the window;
  g'(0) = 0 hides it only for the two nearest. Energy stays continuous; FD gate frames must include such a point (K5).
- Gradients with weight derivatives: every partner's s_f enters through the normalisation; a missed term shows only in K5.
- The free hydrogen at 2.6-2.9 A from three waters (B2) is itself a product of the Cl-O chemistry at 2000 K; V4 smooths its energy but
  does not make the state physical.
- V3 leaves the first merge of a bond formed inside the window hard (Q14 design); after V4 + V3 that is the expected remainder.
- The measurement rule (weight >= 0.1 per call) can misclassify a very fast proton at 2000 K as discrete; the largest smooth entry seen
  was 0.055 (n = 1 event checked by geometry).
- Anchor check: the starting reading "plan changes are 80-100 % of the jumps" (Q41) holds for the LOGGED sum; that most of that sum is not a
  discontinuity was found here and rests on 7 decomposed runs (F3/F4) plus the printed weights of 36423 Q24a lines.
