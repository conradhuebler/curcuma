# RWP-Q Q5: proton-assignment window about the crossing (A) and ionic depth on every X-H bond (B) (Dec 7, 2026)

🤖 AI-generated, ⚙️ machine-tested only, human review pending. Two opt-in switches, both default false (bitwise the
state before). Acceptance criteria were fixed by the operator before the work; none was changed after the data.
Binaries (CPU, `release_m`, HEAD `355ab408` + this change, not committed): reference `4f685d2daa2a` (state before), A
`7a166423b962` (part A only), B `8ff8fe9a5c55` (A + B, the current `release_m/curcuma`). Scripts and raw data:
`test_cases/revgfnff_q5/` (`q5_a2.py` -> `a2/`, `q5_sets.py` -> `sets/`, `sets_x/`, `q5_decomp.py` -> `decomp_out/`,
`q5_bitwise.py`, `q5_md.py`). No ORCA run; reference data are the existing `_q0_orca` jobs.

## Result in short

| part | criterion | measured | met |
|---|---|---|---|
| A1 | largest neighbour step ClH2O- <= 20 kcal/mol (today 83) | 72.1 (b2_react + cross); 53.0 (b2_csr_react + cross, today 78.1) | **no** |
| A2 | no other system's largest step larger than today + 2 | FH2O 34.09 -> 36.25 (+2.16); csr arm 25.72 -> 26.32; 5 same-element systems bitwise unchanged | **no** (FH2O, by 0.16) |
| A3 | median rms of the profile shape <= 6.6 | 6.56 -> 6.56 (both react arms, n = 7) | yes |
| A4 | FD gate in / outside the window | 8.2e-8 / 3.1e-8 Eh/A (h = 1e-4 A) | yes |
| A5 | no change without react / proton assignment | 562 GMTKN55 structures bitwise; A2 off arms bitwise = F0.2 (3 x 110 frames) | yes |
| A6 | react MD, 2 ps, 3 seeds, 0 collapses | 0 of 6 (cl_w30, h3o_w30, 2000 K); off arm 0 of 6 | yes |
| B1 | neutral part N of the 18 pairs <= 7 (today 10.8) | 7.01 (n = 18) | **no** (by 0.01) |
| B2 | rules A/B on PX13, WCPT18, PA26, PArel, AHB21, W4-11, BH76, G21EA/IP | rule A: no new violation; rule B violated in PX13 (+3.88), WCPT18 (+1.84), W4-11 (+0.54), PArel (+0.14) | **no** (rule B) |
| B3 | A2 forward barriers not more than +5 larger | max +4.6 (ClH2O-), others <= +0.9 (n = 7) | yes |
| B4 | FD gate | 1.4e-8 (methanol), 1.5e-8 (formic acid-water PT TS) Eh/A | yes |
| B5 | switch off bitwise | 9 SP + 2 react-MD md5 equal; 7 old decomposition variants identical | yes |

**Neither switch is a default candidate.** A does not reach its target because the ClH2O- step is not where the
F0.2 report placed it (section A.3); B fails B1 narrowly and costs proton-transfer sets under rule B.

## Part A: `react_frag_proton_window_cross`

### A.1 Code

`GFNFF::fragEnsembleBlend` (`gfnff_frag_charge.cpp`), proton mode only (`topology_mode react` +
`react_frag_charge_ensemble` + `react_frag_proton_assign`). Off: partners of a hydrogen ranked by s = r / thr (pass-1
threshold of the element pair), window coordinate d = s_B - s_A. On: ranked by r, d = (r_B - r_A) / T, T = (thr_A + thr_B)/2,
so d = 0 at r_A = r_B; `react_frag_proton_width` (0.25) is the half width in units of T. T is a topology constant like thr,
so the gradient is the existing one with thr_a = thr_b = T (FD gate A4). Element-pair radii only, no group table. PARAM in
`gfnff.h` with fallback literal = default (`check_gfnff_fallbacks.py`: 367 checked, 0 mismatches); member
`m_react_frag_proton_cross`, plugin ABI 41 -> 42. GPU: react ensemble is already a counted CPU fallback; no device path.

### A.2 Measurement (set A2: 7 scans, 110 frames, r2SCAN-3c relaxed geometries, `-sp`)

| system | b2_react step / rms | + cross | b2_csr_react step / rms | + cross | window (frame idx) off -> on |
|---|---|---|---|---|---|
| ClH2O- | 82.95 / 42.34 | 72.11 / 44.13 | 78.11 / 31.68 | 53.02 / 22.33 | 4-10 -> 8-16 |
| FH2O- | 34.09 / 61.53 | 36.25 / 61.41 | 25.72 / 18.15 | 26.32 / 18.31 | 3-8 -> 3-8 |
| H5O2+, H7O3+, H9O4+, N2H7+, OH-...H2O | as F0.2 | bitwise equal | as F0.2 | bitwise equal | unchanged |

Same-element transfers have thr_A = thr_B, so the window does not move (5 of 7 systems). Median rms 6.56 in all four
arms (n = 7). Raw: `test_cases/revgfnff_q5/a2/a2_tables.txt`.

### A.3 Why A1 fails: the step is the fresh topology of the single point, not the window

- The F0.2 statement "the ensemble window ends 0.10 A before the crossing, where the 84 kcal/mol step sits" does not hold:
  the s window ends at frame 10 (r_OH 1.45), the step lies at frames 8 -> 9 (r_OH 1.35 -> 1.40), inside the window.
- Linear interpolation of the geometry between neighbour frames (11 points each, b2_react, with and without cross): the
  energy is smooth except at one point per interval, and that point is where the initial (pass-1) bond count of the
  react `-sp` changes. Frames 5 -> 6: O-H leaves the perceived bond set (s_OH crosses 1; 2 -> 1 initial bonds),
  E +47.8 kcal/mol between t = 0.8 and 0.9. Frames 8 -> 9: H-Cl enters (s_HCl 1.002 -> 0.974; 1 -> 2 initial bonds),
  E -115 kcal/mol between t = 0 and 0.1 (bond term -45, Coulomb -57). Both are steps of the discrete pass-1 perception;
  every A2 frame is a fresh single point, so the react history that would carry the bond through a stage-1 blend in MD
  does not exist. Moving the charge-assignment window cannot remove them (n = 1 system, 2 steps).
- Counter-question: which measurement would refute this? A scan evaluated with a topology carried from frame to frame
  (react history, as in MD) that still shows the step. Not done.

### A.4 MD sample (A6)

Protocol of REV_GFNFF_EEQ_PHASE2_REG.md 3.2 (react, csvr 10 fs, harmonic spheric wall r_max + 2 A, wall_temp 3000,
dt 0.25 fs, `rev_dt_cap 0`, 1 thread, `disp_c6_fused false`) + ensemble + proton assignment, 2000 K, 2 ps, seeds 42-44;
structures cl_w30 (Cl- + 30 H2O) and h3o_w30 (H3O+ + 30 H2O) from the S12 campaign (`structs7`, scratchpad, not in the
library). Collapse = Tmax > 10 T0, NaN or early end. cross: 0 of 6 (Tmax 2000-2073 K); off: 0 of 6 (2000-2148 K).
A first attempt without the wall flags lost a molecule in every run ("structure spans 114 A") in both arms; not counted.

## Part B: `rev_well_ionic_xh`

### B.1 Code

In b2 (`rev_well_form strength`, `rev_well_strength_ionic 8`) the Pauling depth P (chi_i - chi_j)^2 acts on bonds between
heavy non-metals only. The existing `rev_well_strength_ionic_h` adds X-H bonds except the pairs of `rev_well_mixed_pairs`
(default H-O), whose mixed core keeps the Gaussian depth. The new switch applies it to every X-H bond: it implies
`ionic_h`, and in `FFWorkspace::prepareWellForms` the mixed X-H core takes s += rev_depth_scale - 1 (for an X-H bond the
depth scale has no pi, ring or TM part, so this is exactly the ionic part); a = ca sqrt(alpha / s) keeps the curvature.
Read only with form strength and ionic > 0. Element-pair quantity (chi of both ends). New member
`RevSettings::well_mixed_ionic`, plugin ABI 42 -> 43. GPU: the CUDA hybrid evaluates the bond wells on the host
(`docs/REV_GFNFF_GPU.md` table (a)), so the switch acts there too; not run on a GPU.

### B.2 Neutral part N (B1), 18 SN2 pairs, DLPNO reference (`q5_decomp.py`, 27 species x 8 variants)

| variant | N MAD Q18 (n = 18) | N MAD all 36 | D error OH (gauge F) | P MAD Q18 |
|---|---|---|---|---|
| gfnff | 6.25 | 6.6 | +6.4 | 60.0 |
| b2 | 10.77 | 9.8 | +18.0 | 58.8 |
| b2 ionic 0 (diag.) | 6.63 | 6.8 | +8.0 | 58.8 |
| b2 + `rev_well_strength_ionic_h` (diag.) | 5.19 | 6.2 | -7.4 | 67.6 |
| **b2 + `rev_well_ionic_xh`** | **7.01** | 6.9 | +5.0 | 63.5 |

The F1.1 diagnosis 5.2 came from `ionic_h`, which leaves H-O without the depth while C-O has it: the OH group then
gains 12.3 kcal/mol (= 8 x 1.24^2) on the C-O side only, and that offset happens to cancel part of the pattern. The
consistent variant puts OH back at +5.0 and N at 7.01. Every other group is identical between the two (they differ only on
H-O). The 7 old variants reproduce the F1.1 json exactly.

### B.3 Rules A/B (B2), GMTKN55 subsets, every structure (562), set MAD in kcal/mol

| set | n | gfnff | b2 | + ionic_h | ionic 0 (diag.) | **+ ionic_xh** | rule A | rule B (vs b2) |
|---|---|---|---|---|---|---|---|---|
| PX13 | 13 | 143.04 | 102.50 | 104.85 | 102.50 | 106.38 | ok | **+3.88** |
| WCPT18 | 18 | 31.76 | 24.88 | 25.05 | 24.88 | 26.72 | ok | **+1.84** |
| PA26 | 26 | 1034.57 | 1009.28 | 1006.55 | 1009.28 | 1004.18 | ok | ok |
| PArel | 20 | 22.55 | 31.01 | 30.55 | 29.90 | 31.15 | violated (b2 too) | **+0.14** |
| AHB21 | 21 | 10.32 | 8.75 | 8.78 | 8.75 | 8.77 | ok | ok |
| W4-11 | 140 | 67.74 | 46.86 | 47.21 | 52.73 | 47.40 | ok | **+0.54** |
| BH76 | 76 | 48.50 | 27.29 | 27.08 | 26.98 | 27.13 | ok | ok |
| G21EA | 25 | 587.04 | 590.46 | 590.46 | 590.46 | 590.47 | violated (b2 too) | ok (exception) |
| G21IP | 36 | 717.56 | 712.61 | 712.65 | 712.61 | 712.66 | ok | ok (exception) |

Reported, not tuned (operator rule). Of the PX13/WCPT18 cost, ionic_h already brings +2.35/+0.17; the H-O part adds
+1.54/+1.68. The ionic-0 alternative of F1.1 ("0 on both") costs W4-11 +5.87 (rule B) and leaves PX13/WCPT18 unchanged.

### B.4 Proton-transfer barriers of A2 (B3), default `-sp`

Forward barrier b2 -> b2 + ionic_xh: ClH2O- 53.8 -> 58.4 (+4.6), FH2O- 13.4 -> 13.5, H5O2+ 20.9 -> 20.9, H7O3+ 26.4 -> 26.5,
H9O4+ 35.0 -> 35.2, N2H7+ 55.1 -> 55.1, OH-...H2O 46.3 -> 47.2 (n = 7, max +4.6: B3 met). Not part of the criterion:
reverse barrier FH2O- 142.9 -> 156.0 (+13.1); in react mode (b2_react) the ClH2O- forward barrier rises 61.1 -> 73.4.

## Checks (both parts)

ctest `cli_gfnff_*` + `gfnff_param_fallbacks`: 31 passed, 1 skipped (GPU), incl. new `cli_gfnff_23_react_proton_window_cross`
and `cli_gfnff_24_rev_well_ionic_xh`; `ctest -L structinv -j8`: 221/222, the one failure is the known
formic_acid_water_proton_transfer_ts gfnff rotate (3.66e-8 > 1e-8); `scripts/check_docs.py`: the 2 known errors
(root CLAUDE.md line 332, ff_methods CLAUDE.md budget). New library structures `chloride-water.pt-scan-r1.05` /
`-r1.55` (two A2 frames, ORCA 6.1.0 r2SCAN-3c) for test 23.

## Limits and counter-questions

- A2 is a single-point scan at frozen r2SCAN-3c geometries with a fresh topology per frame; the anion reference
  (r2SCAN-3c) is a shape reference only (F0.2). The A conclusion rests on one system with unequal thresholds (ClH2O-) and
  one near-equal one (FH2O-).
- MD sample: 2 ps x 3 seeds per arm, 2 systems; a 0-of-6 collapse count bounds the rate only weakly (Clopper-Pearson
  upper 0.46). cl_w30 is the only MD system with unequal partner thresholds.
- B1 misses by 0.01 on n = 18; the criterion was not moved. Would a different P change it? Not tested (no tuning to the
  sets); P = 8 stays the W4-11 choice.
- Not measured: TAUT15 and other sets named in the `ionic_h` help text, MOR41, S30L-CI, GPU runs, NVE drift.
- What would refute "B costs proton transfer"? A set of proton-transfer barriers at a higher level than GMTKN55's where
  ionic_xh is neutral; the A2 forward barriers (+0.0 to +4.6) are the only other data here.

## Recommendation

- A: keep opt-in or drop; no default. The next lever for the A2 steps is the discrete pass-1 perception of a react
  single point (bonds near s = 1), not the charge window.
- B: opt-in only. If the operator wants consistency between C-X and H-X, the measured price is PX13 +3.9 and WCPT18 +1.8
  against b2 for N 10.8 -> 7.0; neither consistent variant (ionic on both: 7.0, off on both: 6.6 with W4-11 +5.9) passes
  B1 and B2 together.
