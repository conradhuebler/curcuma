# RWP-Q Q38 pre-registration: tail match of the bond well for X-H bonds of non-bridging H (Dec 19, 2026)

AI-generated (Claude Opus agent), not reviewed by a human. Preparation only: no source change, no ORCA run, no commit.
Measurements in this file are offline single points with a copy of `test_cases/revgfnff_q37/curcuma_b2` (md5 477e49a0,
unchanged before and after; `-threads 1`, at most 2 runs at once). Scripts and outputs in this directory (`runs_cache/` not
for commit). Units kcal/mol, kJ/mol = x 4.184. Every number carries its n. The criteria in section 5 are fixed here and
must not be changed after the reference data or the build exist.

## 1. Problem

The b2 well (`rev_well_form strength`, form 6) replaces the GFN-FF Gaussian beyond u = (r - r0)/R_cov = 0.20 by a Morse tail
whose range a = sqrt(alpha |k_b| / D) is pinned to the curvature; between u = 0.20 and 0.40 the curve flattens, and for bonds
without an H end this is cured since Dec 12 by the Q16/Q17 tail match (`rev_well_tail_match_skip_h`, preset b2). Bonds to
hydrogen were left out because the tail match on all bonds (Q16 X) cost AHB21 +0.327 and the PT scans +0.12/+0.19 (largest
step), while it gave PArel -0.152 and WCPT18 -0.211. The b2 X-H wells stay too soft: model/reference rise at 1.4 r_e 0.36 to
0.84 (median 0.59, n = 8 r2SCAN-3c curves, energetics review 2.3), and no DLPNO X-H stretch curve exists.

## 2. Reference measurement (NOT run; needs operator approval)

**Selection rule (fixed before choosing structures).** For each X in {C, N, O, S, P, F, Cl} with normal valence n_X:
(a) parent hydride X H_n; (b) methyl derivative CH3-X H_(n-1) (n_X >= 2); (c) vinyl derivative CH2=CH-X H_(n-1) (n_X >= 2);
(d) anion X H_(n-1)^- (n_X >= 2); (e) anion CH3-X H_(n-2)^- (n_X >= 3). For X = C, (b) and (c) are ethane and ethene, the
carbanions (d)/(e) are excluded (methyl and ethyl radical electron affinity <= 0.1 eV: anion not bound at a stretched
geometry), and the C anion slot is filled by (f) the C-H bond of the X-centred anions CH3O-, CH3S-, CH3NH-. Stretched bond:
one X-H bond (lowest atom index among the equivalent ones in the r2SCAN-3c minimum); only H with one heavy neighbour, no H-bond
partner in the molecule; at most 3 heavy atoms (limit was 8).

| X | neutral | anion | n |
|---|---|---|---:|
| C | CH4, C2H6, C2H4 | CH3O- (C-H), CH3S- (C-H), CH3NH- (C-H) | 6 |
| N | NH3, CH3NH2, CH2=CHNH2 | NH2-, CH3NH- | 5 |
| O | H2O, CH3OH, CH2=CHOH | OH- | 4 |
| S | H2S, CH3SH, CH2=CHSH | SH- | 4 |
| P | PH3, CH3PH2, CH2=CHPH2 | PH2-, CH3PH- | 5 |
| F | HF | - | 1 |
| Cl | HCl | - | 1 |

26 curves; elements with n >= 3: C, N, O, S, P; F and Cl n = 1: no statement. Anions per element n <= 3 (C 3, N 2, O 1, S 1,
P 2): anion statements only pooled over elements (n = 9). O-H is outside form 6 in b2 (`rev_well_mixed_pairs` H-O keeps the
`mixed` core), so the variant does not touch O-H: the O curves are a control (must stay identical) and an information row.

**Level and frames (as Q15).** DLPNO-CCSD(T)/aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF, ORCA 6.1.0, one core
per job, `%maxcore 2800`; rigid scans: only the H moves along X-H, f = r/r_e = 0.90, 0.95, ..., 1.60 (15 frames) from the
r2SCAN-3c minimum (`! r2SCAN-3c TightSCF Opt Freq`, Q0 protocol). Minima exist in `_q0_orca/jobs` or `revgfnff_q15/runs_orca`
for 22 of the 25 distinct species; new optimisations: C2H6, CH2=CHOH, CH2=CHSH (3 jobs; the Q15 vinyl optimisations took 18-22 s each). T1 is
recorded per frame; a frame with T1 > 0.05 or without "ORCA TERMINATED NORMALLY" is reported and dropped; a curve with a dropped
frame at f <= 1.25 does not count. The f = 1.00 single point of the 9 species shared with Q15 (same minimum, same settings) is
reused if the geometry is identical to 1e-8 A.

**Cost (derived from the Q15 runs).** Source: the 210 DLPNO single points of `test_cases/revgfnff_q15/runs_orca/*/fNN/out.log`
("TOTAL RUN TIME", one core each, run 8 at a time): 27.8 core hours in total. Fit over those 210 jobs
t = exp(-13.83) N_bf^2.12 x 1.58 (anion), ln residual sd 0.20, max 0.49; N_bf = 23 per H, 52 per C/N/O/F, 75 per P/S/Cl
(aug-cc-pVTZ counts of the Q15 outputs). Estimate for 380 new single points (26 x 15 minus 10 reused): **28 core hours**
(largest single job CH2=CHPH2, about 10 min), with a factor 1.5 margin **42 core hours**; at 8 one-core jobs in parallel
(never more than 8 cores) 3.5 to 5.3 h wall time. The 3 r2SCAN-3c optimisations add < 0.1 core hour.
Script: a copy of `revgfnff_q15/q15_orca.py` with the species table above and `stretch_bond` replaced by the X-H rule (resumable,
largest systems first, `--jobs 8`).

## 3. Model: weight of the X-H tail match

Common to all variants (form 6, b2 well forms sigmapi/strength): for a bond with an H end (H-X, X != O; H-H included as in Q16),
the Morse part of the well becomes

    Em_eff = w Em(a_tm) + (1 - w) Em(a_cp)
    a_cp = sqrt(alpha |k_b| / D)                                      (b2 now)
    a_tm = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e,  x_e = 0.40 R_cov   (Q16 tail match, no new number)

so E = (1 - S)(w_b Eg - dD) + S Em_eff (w_b the existing bond weight; both ranges get the HB softening factor sqrt(alpha_eff/alpha)
as now). w = 1 is the Q16 X behaviour on X-H, w = 0 is b2. w only matters where S > 0 (u > 0.20). Below, h = the H atom,
X = its partner in this bond, S5(t) = 10t^3 - 15t^4 + 6t^5 with t clamped to [0, 1]. All variants: 0 numerical parameters
(constants are existing GFN-FF ones), so no leave-one-species-out is needed; group-switch nature in brackets.

- **V-1 (neighbour count, bond-detection radius):**
  `n13 = sum_{k heavy, k != X} [1 - S5((r_hk / (1.3 (R_h + R_k)) - 0.95) / 0.10)]`, R = GFN-FF atomic radii (bond-detection
  rule 1.3 x radii sum); `w = 1 - S5(n13)`. (number of heavy neighbours of H)
- **V-2 (pair-corrected CN of H):** `e = CN_h - c_hX(r_hX) + 1 - 1` with the GFN-FF CN (erf count, kn -7.5, 4/3 D3 radii,
  log cap 4.4) and c_hX the pair's own count (the rev_cn_pair correction already used for r0); `w = 1 - S5(e)`. (CN)
- **V-3 (GFN-FF HB coordination of H):** `w = 1 - S5(hb_cn_H)`, hb_cn_H = the HB-CN the code already computes for the egbond_hb
  softening (sum over the topology acceptor list of 0.5 (1 + erf(-27.5 (r - R)/R)), R = 1.78 x 4/3 (R_D3,h + R_D3,B)).
  Replaces "HB energy" of the brief: per-triple HB energies are not available for a single point without a code change; the
  HB-CN is the quantity gfnff computes anyway. (H-bond)
- **V-4 (HB-CN count over non-neighbours; formed after the V-1 to V-3 pilot, see 4):**
  `n_acc = sum_{k heavy, k != X, d_topo(k, X) > 2 without paths through h} 0.5 (1 + erf(-27.5 (r_hk - R)/R))`, R as in V-3,
  pairs with r_hk^2 > 900 Bohr^2 skipped; `w = 1 - S5(n_acc)`. Independent of the HB candidate list (which loses a bridging H
  once it has two topology bonds); 1,3 and 1,4 partners of h are excluded, so vinyl/geminal contacts do not count.
  (bridging, topology distance)
- **Suffix h (element-pair switch, combinable with every variant):** w = 0 for H-F, H-Cl, H-Br, H-I.

Pseudocode of the build (V-4h, the candidate):

    prepareWellForms():  per form-6 bond with an H end, X not O, not (X in {F,Cl,Br,I}):  store a_tm next to a_cp (constant)
    per energy call, per such bond with S > 0:
        n_acc = 0; for k in heavy atoms with d_topo(k, X) > 2 (paths avoiding h, list built at topology set-up):
            n_acc += 0.5 (1 + erf(-27.5 (r_hk - R_hk)/R_hk))
        w = 1 - S5(n_acc);  Em_eff = w Em(a_tm) + (1 - w) Em(a_cp)
        gradient: S (Em(a_tm) - Em(a_cp)) dw/dn_acc d n_acc/d r_hk on h and k, plus the existing terms with Em_eff
    switch: -gfnff.rev_well_tail_match_xh (String: off | v4h; default off), RevSettings field -> plugin ABI 51 -> 52

## 4. Emulation before the build (done here, binary copy, no code)

Emulator `q38_lib.py`: one `-sp` with `-gfnff.dump_params` per structure, the exact form-6 kernel expression with the dynamic
r0 (CN reproduced to 1e-4), HB softening, and the valence share approximated by 1/(number of topology bonds of h).
**Validation (V-0 = w 1 = Q16 X on X-H) against the measured X-H share of Q16** (cached scorecard arms: (Q16 X - b2 on
dd006aa9) - (Q17 Xh - b2 on 939aadfd); `q38_q16diff.py`): 1388 single points, the same 36 change in both (0 false positives or
negatives); 33 of 36 agree within 0.002, three are overestimated (WCPT18/ts4 +2.6, PX13/nh3_3_ts +0.59, BH76/hfch3ts +0.58:
continuous share factor). Set changes of V-0 reproduce Q16: AHB21 +0.327 (Q16 +0.327), PArel -0.152 (-0.152), WCPT18 -0.356
(-0.211; ts4 overestimated). Not emulated: the PT scans run with carried react topology; they are emulated as fresh static
frames (largest frame change 4.6-6.0 emulated vs 3.2-10.4 measured for V-0, so only the classification "changed / unchanged" is used).

**Where the costs come from (new finding).** AHB21 +0.327 is not a shared proton: both changed structures are isolated HF
(3B, +5.91) and HCl (8B, +0.95) fragments at the complex geometry (r/r0 = 1.35 and 1.28, no partner atom). No bridging
weight can remove it (V-1 to V-4 all +0.327); only the halogen-pair switch does. The PT cost (Q16 measured per system:
clh2o bwd +0.87, fh2o +0.12/+0.19, n2h7 +0.25/+0.21, `q38_pt_measured.py`) splits into halogen-H (clh2o, fh2o) and N-H (n2h7).

**Emulated scorecard (1402 single points; kcal/mol MAD change vs b2; `q38_emulate.out`).**

| variant | SP changed (main/PT frames) | AHB21 | PA26 | PArel | BH76 | PX13 | WCPT18 | PT frames changed | PA cation LOO |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| V-0 (= Q16 X on X-H) | 36 / 27 | +0.327 | +0.039 | -0.152 | -0.039 | +0.340 | -0.356 | clh2o, fh2o, n2h7 | 24.584 -> 24.567 |
| V-1 | 30 / 25 | +0.327 | 0.000 | 0.000 | +0.031 | +0.026 | -0.114 | clh2o, fh2o, n2h7 | = |
| V-2 | 36 / 27 | +0.327 | +0.003 | -0.027 | +0.026 | +0.090 | +0.082 | clh2o, fh2o, n2h7 | 24.582 |
| V-3 | 33 / 19 | +0.327 | +0.039 | -0.152 | -0.039 | +0.317 | -0.344 | clh2o, fh2o, n2h7 | 24.567 |
| V-4 | 22 / 0 | +0.327 | +0.039 | -0.155 | +0.031 | 0.000 | -0.049 | none | 24.567 |
| V-0h | 31 / 9 | 0 | +0.039 | -0.155 | -0.069 | +0.340 | -0.356 | n2h7 | 24.567 |
| V-1h | 26 / 9 | 0 | 0.000 | 0.000 | +0.001 | +0.026 | -0.114 | n2h7 (1.5 per frame) | = |
| V-2h | 31 / 9 | 0 | +0.003 | -0.027 | -0.005 | +0.090 | +0.082 | n2h7 (1.1 per frame) | 24.582 |
| V-3h | 28 / 1 | 0 | +0.039 | -0.155 | -0.069 | +0.317 | -0.344 | n2h7 | 24.567 |
| **V-4h** | **18 / 0** | **0** | **+0.039** | **-0.155** | **+0.001** | **0** | **-0.049** | **none** | **24.567** |

All variants: CHB6, IL16, S66, PCONF21, SCONF, W4-11, G21IP 0 changed; G21EA < 0.001; PA anion LOO 28.461 unchanged; hold-outs
1/2 and the 345 sugar conformers 0 changed. Upper bound: the emulator overestimates where the share factor acts (above).

**Emulated GMTKN55 (Q37 set, 2647 structures; this run reproduces Q37 arm B to 5e-9 Eh, WTMAD-2 76.922; paired bootstrap as
Q37, n = 1505; `q38_gmtkn.out`).** V-4h: WTMAD-2 -0.027 [-0.088, +0.029], 23 GMTKN55 structures changed, MOR41 and S30L-CI 0
changed; largest subset moves DIPCS10 +0.205 (C2H6 2+), PArel -0.155, WCPT18 -0.049. All ten variants lie within
[-0.04, +0.02] with intervals containing 0.

**K1 preview on existing r2SCAN-3c rigid curves** (`test_cases/revgfnff/ref/A/*_rks`, NOT the Q38 level, n = 1 per bond, rise to
1.2 r_e because the grid has no 1.25 point; isolated molecules: every variant has w = 1; `q38_k1_preview.out`): C-H 0.78 -> 1.07,
NC-H 0.97 -> 1.17, N-H 0.73 -> 1.05, H-F 0.57 -> 0.75, H-Cl 0.50 -> 0.52, O-H 0.84 and 0.83 unchanged (not form 6), H-H 0.13 ->
0.27. V-4 weight on the planned K1 species: n_acc = 0 at f = 1.00, 1.25, 1.60 for all 22 species whose minimum exists
(`q38_k1_weights.out`).

**Prediction for the build (V-4h).** AHB21, the 7 PT scans, CHB6, IL16, S66, PCONF21, SCONF, W4-11, hold-outs and sugar bitwise
equal to b2; PA26 +0.04 (within rule B, margin 0.011); PArel -0.15; WCPT18 -0.05 (the aimed -0.21 is not reached); BH76 within
+-0.01; K3 within the scatter. Refutation: any change of an AHB21 or PT energy, or a counted set beyond rule B.

## 5. Acceptance criteria (fixed now)

Arms: base = b2 (`-method revgfnff`) with the new binary; variant = b2 + `-gfnff.rev_well_tail_match_xh v4h`. Rule B = MAD not
larger than base + 0.05 kcal/mol (0.21 kJ/mol).

- **K0 (gate before the build, offline):** with the DLPNO curves and the emulator (static b2 + V-4h, fresh `-sp` per frame), K1
  is evaluated before any code is written. K0 fails = K1 fails in the emulation: no build, report.
- **K1 X-H curves** (counted species: the curves of C, N, S, P where the variant acts, n = 20; O n = 4 reported, must be
  bitwise b2; F, Cl n = 1 each reported only): rise E(1.25 r_e) - min E(f <= 1.25) (Q15 metric M1), ratio model/DLPNO in the
  band [1/1.5, 1.5] for at least 80 % of the counted species (>= 16 of 20), and median |ln ratio| <= 0.106 (the Q17 statistic, a
  median over 7 heavy-atom curves; the mean is reported next to it). Mode: react arm B0 + variant (Q12b combination on the Q7
  react base, topology carried from f = 0.90, `react_check_every 1`) counts; static b2 + variant reported (a static topology
  cut before f = 1.25 is labelled inherited, as in Q16). Per element (n >= 3) and pooled anions (n = 9) reported; ratios at
  1.4 and 1.6 r_e reported.
- **K2 scorecard** (`scripts/revgfnff_scorecard.py`): AHB21 and all 7 PT scans bitwise or within the rule (AHB21 rule B, PT
  largest step of no system larger than base + 0.01, fwd and bwd); every sentinel set (AHB21, CHB6, IL16, PA26, PArel, BH76,
  W4-11, S66, PCONF21, SCONF) within rule B; PA anion and cation LOO and hold-outs 1/2 not larger than base x 1.005; sugar
  train Spearman not below base. PArel <= -0.15 and WCPT18 <= -0.21 are aims reported as met/not met, not counted (predicted:
  PArel met, WCPT18 not met). PX13, G21EA, G21IP information rows.
- **K3 GMTKN55, MOR41, S30L-CI** (Q37 harness, 2647 single points, paired bootstrap seed 1, 20000 repetitions, reactions as
  units, stratified by subset): the 95 % interval of WTMAD-2(variant) - WTMAD-2(b2) (b2 = 76.92, n = 1505) has its lower end
  <= 0 and the point estimate <= +0.05; MOR41 MAD (n = 41) and S30L-CI MAD (n = 30): interval of the paired difference with
  lower end <= 0.
- **K4 react MD** (Q13 NVE protocol, `amide_w30` and `mamide_w25`, seeds 42-44, n = 6): B0 + variant vs B0 with the same
  binary: collapses 0 and not more than B0; |median drift| per system not larger than B0's + 0.5 kcal/mol/ps (n = 3 per system).
- **K5 FD gate** (central differences, h = 1e-4 A, all coordinates; `-dump_gradient` vs `-sp` energies of the assembled
  surface): max |analytic - FD| <= 1e-6 Eh/A at CH3NH2 N-H f = 1.25 (w = 1), PH2- f = 1.25, AHB21/3B, WCPT18/ts4, BH76/RKT03,
  one n2h7 frame or constructed NH4+...NH3 geometry with 0.2 < n_acc < 0.8 on a stretched N-H (weight in transition, the new
  gradient term), and B0 + variant carried at CH3NH2 N-H f = 1.20.
- **K6 tests:** `ctest -R "cli_gfnff_|gfnff_param_fallbacks"` 100 % (GPU skipped) incl. a new `cli_gfnff_39`;
  `ctest -L structinv` all pass (the weight depends on geometry and topology distance: translation/rotation/permutation);
  `check_gfnff_fallbacks.py` 0 mismatches.
- **K7 switch off bitwise:** REF = HEAD before the change, built in a worktree with the `release_m` options: 975 scorecard single
  points, 7 PT scans and the react MD gates of `q17_bitwise.py` with the switch absent and `off` equal to REF; b2 preset unchanged.

**Decision tree.** K0 fails -> stop before the build, report the curves (the X-H tail in this form does not fit DLPNO; no
tuning). K0 met -> build. K5 or K6 or K7 fails -> fix the code, not the criteria, and re-run all K. K1 fails after the build
although K0 was met -> the emulator was wrong; report the term difference, no preset. K2 fails on AHB21/PT -> term
decomposition of every changed structure (measurement only); the weight form is not changed after the data. K1-K3 and K5-K7
met, K4 met -> preset candidate (b2 + V-4h), operator decision. K4 fails -> opt-in only. Statements per element only for
n >= 3; F, Cl: none.

## 6. Cost

| item | estimate | basis |
|---|---|---|
| ORCA DLPNO curves | 28 core h (42 with margin), 3.5-5.3 h wall at 8 cores | Q15 fit, section 2 |
| r2SCAN-3c minima (3) | < 0.1 core h | Q15 opt jobs 18-22 s |
| agent sessions | 3: Sonnet (ORCA + collect + K0), Opus (code, PARAM + fallback, ctest `cli_gfnff_39`, FD), Sonnet (scorecard, Q37 repeat, MD, bitwise, ctest); orchestrator review | Q16/Q17 pattern |
| build | `release_m` (gfnff.h PARAM regenerates the registry: near-full rebuild) + REF worktree build; plugin ABI 51 -> 52 (RevSettings field); CUDA rev hybrid evaluates bonds on the host (no kernel change, not run on a GPU); ROCm has no rev hybrid | Q17 |
| scorecard | 1402 SP x 2 arms, a few minutes at 6 jobs | Q17 log: 13 s with cache |
| Q37 repeat | 2647 SP, about 1 min at 2 jobs (this emulation incl. dumps: 20 s) | q38_gmtkn run |
| MD K4 | 6 runs, about 4 min each (Q17 runs 12:05-12:08) | Q17 runs_md |
| FD, ctest, bitwise | < 1 h | Q17 |

## 7. Risks

1. In-sample design: V-4 and the halogen switch were formed after seeing the scorecard/GMTKN55 emulation of V-1 to V-3; their
   scorecard and GMTKN55 numbers are not a test. The independent tests are K1 (DLPNO, not yet computed) and K4.
2. The halogen-pair switch hides a real error: AHB21 gets worse because the isolated stretched HF/HCl fragment becomes more
   correct and the complex error shows (error compensation in b2). H-F and H-Cl stay soft (preview 0.75 and 0.52 of the
   r2SCAN-3c rise at 1.2 r_e, n = 1 each); F and Cl have n = 1 reference curve each, so no statement.
3. Few species: K1 n = 20 counted curves (C 6, N 5, S 4, P 5), anions only pooled (n = 9 incl. O); one bond per species.
4. No H-bond or shared-proton geometry in the reference curves: the bridged regime keeps b2 by construction and is never compared
   with a reference; whether the b2 X-H well is right there is unknown.
5. Steep weight: the gfnff HB count (kn 27.5) switches w within about 0.1 A of acceptor distance (2.3-3.4 A); in MD a stretched
   X-H meeting an acceptor gets an extra force S (Em_tm - Em_cp) dw/dr; K4 has little power because the B0 systems are likely
   inactive (Q17: Xh changed nothing there); a high-temperature C-H/N-H activation MD is the informative test, not registered.
6. Emulator limits: share factor approximated (3 of 36 off by 0.58-2.6, all overestimates), PT carried topology not emulated
   (PT predicted bitwise only because no stretched X-H with n_acc < 1 occurs in the static frames).
7. O-H is untouched (mixed core): HO-H and CH3O-H stay at 0.69/0.72 of the r2SCAN-3c rise at 1.4 r_e (review 2.3, n = 1 each).
8. Rigid scans with an RHF-based DLPNO reference: T1 up to 0.057 at f = 1.6 in Q15; K1 stops at 1.25 r_e (Q15 T1 <= 0.026 there).
9. PA26 margin: +0.039 against the rule-B limit 0.05 (two protonated species; the emulator matched them to 0.001 for V-0).
