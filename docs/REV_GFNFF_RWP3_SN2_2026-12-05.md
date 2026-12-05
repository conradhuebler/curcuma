# revgfnff RWP3 phase 1: anionic SN2, hold-out, term attribution, detection steps (Dec 5, 2026)

🤖 AI-generated analysis, ⚙️ machine-measured; nothing here is TESTED. Work package RWP3 of
[REV_GFNFF_REACTIVITY_WP_2026-12-05.md](REV_GFNFF_REACTIVITY_WP_2026-12-05.md). No code change, no default change.
Binary `release_m/curcuma` (CPU, md5 `73558cfdd454e0d0e38f1c14813647fe`, preset B1s; `-gfnff.rev_preset b0` = old
preset), `-threads 1`, `-cache_topology false`, fresh directory per structure, 1 thread, `systemd-run` scope. Scripts and
raw JSONL in `_rwp3/` (not versioned): `run.py`, `make_jobs.py`, `evaluate.py`, `intrinsic.py`, `terms.py`, `census.py`,
`symscan.py`, `stepterms.py`, `x2_exception.py`, `react_replay.py`, `pathc0.py`. All energies kcal/mol, n = reactions or
transition states (TS) as stated. GFN2 is used as path shape only, it is not a reference.

## 1. Hold-out: what exists locally

- **There is no independent anionic SN2 reaction with a reference value on this machine.** GMTKN55 holds four anionic SN2
  TS, all in BH76 (`fch3fts`, `clch3clts`, `fch3clts`, `hoch3fts`; 16 reaction entries, of which 8 are duplicates),
  and these are the 16 reactions c0 was chosen on. BH76RC uses the same species. MOR41 has no charged species.
  The GFN2 CI-NEB paths `G_sncl` (Cl-/CH3Cl) and `G_sn2` (F-/CH3Cl) are two of the same reactions, their
  "high-level three-point check" values are the BH76 references. `s7_large/sn2_w30` (CH3Cl + Cl- in 30 H2O) has no
  reference. Searched: `test_cases/`, `_agent_artifacts_2026-11-18/`, the vault artefacts, `/tmp` session folders.
- Missing data (not invented here): an anionic SN2 set with other nucleophiles/leaving groups (Br-, I-, OH-, CN-,
  SH-, alkoxides; alpha-substituted and neopentyl substrates), barriers from separated reactants and from the ion-dipole
  complexes, ideally DLPNO-CCSD(T)/CBS on DFT geometries, plus a few relaxed paths. Without it c0 cannot be validated
  out of sample.
- What was done instead: (a) leave-one-TS-out cross-validation inside the 4 BH76 TS (n = 4 folds); (b) a side-effect
  hold-out: every species of the 17 GMTKN55 sets that contain a charged species (751 species, 327 charged, 18 arms,
  7832 single points, 0 failures). Variant arms ran on the charged species only; their neutral species are identical to
  B1s (checked bitwise: 0 of 250 neutral species differ with c0 = 3 and `pairs all`).

## 2. c0 and the other switches

The 16-reaction MAD mixes two things. For the asymmetric reactions the forward and reverse errors share the TS energy and
differ by the reaction-energy error, so the soft switch moves one up and the other down: in the OH/F group the MAD is
83.04 for every c0 from 0.25 to 5. The TS part is the **intrinsic error** I = (err_fwd + err_rev)/2 (reaction-energy
error cancels), one value per TS and reactant state (separated, complex): 8 values, 4 TS.

| arm | BH76 SN2 MAD (16) | mean abs I (8 pairs, 4 TS) | I per TS F/F, Cl/Cl, F/Cl, OH/F (separated) |
|---|---|---|---|
| gfnff | 84.91 | 82.49 | +112.5, +50.7, +84.0, +99.7 |
| b0 | 75.58 | 66.63 | +84.2, +46.0, +80.8, +64.0 |
| B1s, soft off | 70.86 | 67.37 | +79.2, +37.2, +88.9, +74.5 |
| c0 = 0.5 | 36.77 | 19.49 | +16.4, +14.3, +37.5, +20.1 |
| c0 = 0.75 | 31.17 | 8.59 | -2.5, +6.1, +22.4, +3.8 |
| **c0 = 1 (B1s)** | **34.21** | **10.96** | -17.2, -0.7, +11.0, -8.7 |
| c0 = 1.5 | 42.19 | 23.01 | -38.4, -11.3, -5.2, -26.8 |
| c0 = 3 | 55.57 | 49.71 | -72.6, -30.7, -29.7, -55.5 |
| GFN2 (native, shape) | | 6.32 | -7.4, +0.1, -4.8, -8.3 |

- Leave-one-TS-out CV on abs I, c0 in {0, 0.25, ..., 5}: chosen c0 = 1 (F/F held out) or 0.75 (other three folds);
  CV mean abs I 12.25 against 10.96 in-sample and 67.37 without the switch (n = 4 folds, 2 values each). Best c0 in
  hindsight per TS: 0.75, 1, 1.5, 0.75. So c0 in [0.75, 1] survives the CV; with 4 TS that is a weak statement.
- **Reaction-energy error, untouched by any soft setting** (identical in off and B1s): CH3F + OH- -> CH3OH + F- model
  +136.9 against ref -20.3 (error +157, from Coulomb +107.8 and Bond +24.8); CH3Cl + F- -> CH3F + Cl- model -93.9
  against -32.1 (error -62, Coulomb -65.0, Bond -30.0). GFN2: -38.3 and -36.5. With a perfect TS (I = 0) the
  16-reaction MAD would still be 29.0 (now 34.2). **The SN2 MAD lever is the energetics of the isolated anions and
  their parent molecules (Coulomb of F-, OH-, Cl-), not the TS.** That belongs with RWP4 (charge state).
- Window b_lo/b_hi: only `fch3clts` (b = 0.39, inside the window) reacts; (0.05, 0.3) gives abs I 9.34, (0.05, 1.0)
  16.91, (0.2, 0.8) 19.73; one TS decides, not recommended. `pairs all`: abs I 10.42, but AHB21 8.75 -> 13.34 and
  CHB6 2.41 -> 33.34 (n = 21, 6): rejection of Nov 20 confirmed.
- Side effects of c0 (MAD, set n): only BH76, G21EA, PArel, RC21 and SIE4x4 move. BH76 (76) 35.35 off, 28.18 c0 0.5,
  27.00 c0 0.75, 27.64 c0 1, 29.32 c0 1.5; PArel (20) and RC21 (21) improve monotonically with c0 (27.81 / 26.84 at 1,
  27.22 / 26.26 at 5); G21EA (25) worsens monotonically (588.51 off, 590.26 at 1, 591.76 at 5), one structure (Cl2-).
- Recommendation: keep c0 = 1 (0.75 is equally supported: smaller abs I, BH76 27.00 instead of 27.64, but it is a
  choice on the same 4 TS). A real hold-out needs the data of section 1.

## 3. Term attribution and the discrete detection steps

Intrinsic TS terms of B1s (kcal/mol, separated reactants; `soft` = transfer energy, not in the term table):

| TS | Bond | Angle | Rep | Coulomb | soft | total | error |
|---|---|---|---|---|---|---|---|
| F/F | +10.9 | +10.2 | +12.1 | -103.4 | +51.9 | -17.8 | -17.2 |
| Cl/Cl | +11.6 | +12.7 | +5.9 | -52.5 | +24.9 | +1.8 | -0.7 |
| F/Cl | +27.5 | +8.2 | +28.9 | -89.4 | +40.1 | +14.7 | +11.0 |
| OH/F | -10.1 | +8.7 | +18.6 | -62.5 | +44.5 | -1.3 | -8.7 |

**Phase-1 charges are not the lever** (diagnosis with `charge_source method`, GFN2 Mulliken per geometry):
- `charge_scope phase1` with `charges_fragment_project eeq` (GFN2 Phase-1 charges, projected on the integer fragment
  sums, frag ensemble kept): mean abs I 10.96 -> 10.48 (n = 4 TS); the bond term goes UP (F/F +10.9 -> +17.5,
  Cl/Cl +11.6 -> +16.1, OH/F -10.1 -> +9.5). Unprojected Phase-1 charges (q1): 34.00, worse; this arm also switches the
  frag ensemble off and is confounded. Phase 2 GFN2 unprojected: 60.23; all: 56.00 (overshoot as on Nov 20).
- The statement of Nov 19/20 "half the SN2 error sits in Phase-1 dependent bond (+36) and angle (+27.5) terms" came from
  path frame `G_sncl/6` (C-Cl 2.205 A), which lies in a narrow topology regime (3 pass-1 bonds, 5 final bonds, both
  C-Cl bonded); at the BH76 TS geometry (2.32 A, 3/4 bonds) bond and angle are +11.6 and +12.7. It is not supported.

**Census at the TS** (`census.py`, verbosity 3, B1s): the identity TS are three EEQ constraint groups (X, CH3, X;
pass 1: only C-H bonds), the Phase-1 charge of each placement variant puts -1.000 on one halide and 0 on the other, and
the pass-2 bond list (radius shrink `rqshrink` 0.23 x qa) then bonds the charged halide to C: an asymmetric topology
for a symmetric TS (`clch3clts`, `fch3fts`: 3/4 bonds; `hoch3fts` 4/5). The ensemble average of the two mirror
placements makes the energy order-independent (swapping the two halides in the file: dE = 0.000, n = 6 structures,
4 arms).

**Symmetric stretch of the identity TS** (`symscan.py`: both C-X set to d, CH3 fixed; E relative to the first point):

| d C-Cl (A) | 2.200 | 2.225 | 2.350 | 2.375 | | d C-F (A) | 1.750 | 1.775 | 1.925 | 1.950 |
|---|---|---|---|---|---|---|---|---|---|---|
| bonds pass1/final, nfrag | 5/5, 1 | 3/4, 3 | 3/4, 3 | 3/3, 3 | | | 5/5, 1 | 3/4, 3 | 3/4, 3 | 3/3, 3 |
| B1s | -9.8 | +17.1 | +14.2 | +31.1 | | | -9.1 | +87.3 | +85.5 | +148.5 |
| soft off | -9.8 | +54.3 | +52.3 | +69.5 | | | -9.1 | +183.2 | +182.5 | +245.6 |
| gfnff | +8.0 | +153.9 | +155.9 | +163.1 | | | +9.8 | +284.5 | +279.8 | +307.4 |
| GFN2 (shape) | -2.6 | -2.6 | +0.5 | +1.5 | | | -2.6 | -3.3 | -2.0 | -1.0 |

- **Step A** (fragment split at 1.25 x R0, 1 -> 3 groups): B1s +26.9 (Cl) / +96.4 (F); soft off +64.1 / +192.3. Terms
  (B1s, Cl): Coulomb +51.4, transfer +24.6, Bond -38.0, Angle -13.8. The soft switch halves the step, it does not
  close it.
- **Step B** (the charged halide loses its pass-2 bond): +17.0 (Cl) / +63.0 (F) in every arm: Bond +14.4 / +38.0,
  nonbonded repulsion +16.7 / +37.7, Angle -12.5 / -9.3; independent of the soft switch.
- The BH76 TS geometries (2.32 and 1.82 A) lie between the steps, so c0 = 1 is calibrated on that regime. The
  one-group regime (d below step A) is 24 (Cl) / 95 (F) kcal/mol lower than B1s at the BH76 TS distance, while
  GFN2 changes by 1 to 2: there the TS is overbound.
- GFN2 CI-NEB path `G_sncl`: the TS frame (2.205 A, 3/5 bonds) stands +69 above the mean of its two neighbours (2/4
  regime) in every revgfnff arm and for every c0 from 0.5 to 3 (+64 to +70; GFN2 +2.3, gfnff -5.6). The B1s path
  barrier +63.0 against GFN2 +9.6 is this spike; c0 only moves the neighbours (`pathc0.py`). `G_sn2`: barrier +5.7 at
  c0 = 1, end -96.4 against GFN2 -29.1 (reaction-energy error as above).
- Existing continuous window `frag_charge_s_max 1.4` with `frag_charge_window_scope all` (not in B1s) removes step A
  on both scans but creates new jumps (Cl: -21 between 2.275 and 2.300; F: +41 between 1.825 and 1.850), leaves step B
  and overbinds the TS (Cl -35, F -13 relative to the first point at the BH76 distance). Scope `x2` (default) does not act
  on SN2 at all.

**Attribution, answer to question 2** (n = 4 TS, BH76 geometries, B1s): remaining intrinsic error 10.96 mean abs; the
discrete topology decisions (fragment split, charge-dependent pass-2 bond list) carry steps of 17 to 96 kcal/mol within
0.025 A, i.e. the dominant uncertainty of any SN2 TS geometry that is not a BH76 one; Coulomb is the term the soft switch
changes (-62 to -148, with +25 to +52 transfer); Phase-1 charge values carry at most about 0.5 on average (projected
oracle).

## 4. Design note: Phase-1 coupling with an adjoint EEQ solve (not built)

- What it would be: Phase-1 topology charges qa(x) with a geometry-dependent fragment merge (weight w(b_AB(x))), and the
  exact gradient through dE/dqa. Adjoint form: solve A1^T lambda = dE/dqa once per step (A1 symmetric, same factor as
  the Phase-1 solve, N + nfrag), then add lambda^T (dA1/dx qa - db/dx), which here only contains the merge weight's
  derivative (A1 uses bond-graph distances). Cost per step: one extra back-substitution, negligible.
- The real work is dE/dqa: qa enters about ten parameter classes (bond fc via fqq, r0 shift, angle, alpeeq, dgam, HB/XB
  strengths, BATM, D4 zeta, E_over budget, hbq), each needs an analytic derivative with respect to qa, CPU and the CUDA
  hybrid, plus the FD gate. Effort L (weeks), risk high (every class is a place for a silent gradient error).
- It does not remove the discontinuities of section 3: the pass-2 bond list depends on qa through `rqshrink` and stays
  discrete (step B), and the fragment split (step A) is a set decision unless the merge itself is blended.
- Benefit measured in section 3: the projected Phase-1 oracle gains about 0.5 on mean abs I (n = 4), the steps are
  17 to 96. **Not worth building now.** Better order: (i) continuous fragment merge in Phase 2 only (the soft switch is
  that) plus a smooth pass-2 bond membership (blend of the bonded and non-bonded description of the C-X pair, as the
  stage-1 corner blending does for react bonds); (ii) only then measure again whether Phase-1 charges matter.

## 5. React mode (question 4, analysis only)

`buildFragSoftCoupling()` returns false for `topology_mode react` (also periodic cells). React replay of the two GFN2
paths (`react_replay.py`, one instance follows the 13 frames, forward and backward, n = 2 paths x 2 directions):

| arm | G_sncl max / end fwd | G_sncl max / end bwd | G_sn2 end fwd / bwd |
|---|---|---|---|
| B1s (react, no ensemble) | +97.2 / +97.2 | +8.0 / +2.5 | -87.8 / -129.5 |
| B1s, soft false | identical to B1s (switch inactive, confirmed) | | |
| b0 | +107.5 / +107.5 | 0.0 / -5.4 | -66.7 / -129.2 |
| B1s + `react_frag_charge_ensemble` | +62.5 / 0.0 | +62.5 / 0.0 | -96.4 / -96.4 |
| ... + `react_frag_proton_assign` | identical to the line above | | |

- With the react ensemble the identity endpoint is exact (0.0) and both directions end where the per-frame static path
  ends; the endpoint artefact (+97/+107) is the reference placement rule of react mode without the ensemble. Hysteresis
  remains: frames 4-7 differ by up to 24 between directions; largest step between neighbours 34.
- A react analogue of soft: inside each ensemble variant (a full react instance with fixed constraint groups) the same
  KKT block could be applied; the gate is one condition. Not built: the variants' groups come from react bonds (formed
  at 1.6 x, broken at 2.6 x R), so at the SN2 TS the groups are usually already merged and the expected effect is
  unknown. Variant guard (`react_frag_variant_limit`, `react_frag_max_variants`): not exercised by a 13-frame replay;
  the solvated XC result (4514 events) was not re-run.

## 6. X2- (G21EA Cl2-, question 5)

- G21EA is outside the force field's domain: MAD 587 (gfnff) to 590 (B1s), n = 25. Cl2- (EA_25, Cl-Cl 2.73 A, two
  groups) error: off +538.3, B1s +582.0, b0 +509.5; the soft switch puts -0.5/-0.5 on the atoms (physically right for
  Cl2-) and adds -43.8 to an anion that is already 538 too stable. The existing X2- window (`frag_charge_s_max 1.4`,
  scope x2) makes it worse: +637.
- Candidate rule "no soft contact between two single-atom groups" (evaluated without code: of the 12 species the switch
  changes, only Cl2- and SIE4x4 He2+ have nothing but such a contact): G21EA 590.26 -> 588.51 (= off), SIE4x4
  296.28 -> 295.54, BH76, RC21, PArel, AHB21 unchanged. Alternative "closed shell only" (odd electron count reverts
  5 species): G21EA 588.51, but SIE4x4 296.90 and RC21 26.84 -> 27.28. **Proposal: the single-atom-pair rule** (a
  one-line test in `buildFragSoftCoupling()`, opt-in PARAM, then measured with a build). Note: even with it G21EA stays
  +0.77 above b0 (588.51 against 587.74) from the other B1s items, so rule B on G21EA needs an operator decision
  (proposal: exclude sets whose MAD exceeds 100 kcal/mol in every arm, G21EA, G21IP, SIE4x4, PA26, DIPCS10, from rule B).

## Not checked

FD gate (no code); MD with the soft switch; any SN2 other than the 4 BH76 TS and 2 GFN2 paths; whether the BH76 TS
regime (3/4 bonds) holds for other leaving groups; GPU; the solvated SN2 (`sn2_w30`) under the proposals; the
single-atom-pair rule as code; the high-level references of the paths beyond the BH76 values.
