# revgfnff: search for new static accuracy levers on B1s (Nov 28, 2026)

🤖 AI-generated (Claude, agent session), ⚙️ machine-measured and emulated. Not human-reviewed; nothing here is TESTED or
APPROVED. No default, no source file changed, nothing committed. Branch `agent/lever-static` at `89cc6093`; binary
`release_m/curcuma` (CPU, md5 `8eeeaf26340fece9b25ec231fd7b39cc`, built Nov 28 at `89cc6093`). Scripts, raw data and
logs (untracked): `_lev/` in this worktree.

Basis: the M27 harness (2972 structures: GMTKN55 2442 referenced, MOR41 95, S30L-CI 90, sugar 345; 1576 reactions),
arms B0 = M27 `R0`, B1s = M27 `R2S` (B1 + `rev_frag_soft_charge`; flags in
[REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md](REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md) section 7), Rule-A reference Gp = gfnff
with `inversion_sort_xtb false`. Rule A: set MAD <= Gp + 0.05, Rule B: <= B0 + 0.05 (n >= 10); a set that B1s already
violates may not get worse. 52 closed-shell sets as in M27 (PA26, G21IP, G21EA, DIPCS10, SIE4x4 excluded). All MAD in
kcal/mol.

## 0. Briefing

- **No new lever passes all rules with a clear gain except a small one-molecule term (N2).** Every global term scale
  and every class of the bond term that gains under leave-one-set-out (LOSO) also makes >= 1 set with n >= 10 worse
  than the rules allow; the largest LOSO gains (over-coordination off, hypercoordination count) are the known
  `rev_over_coord` / PW territory.
- **New and strongest for sugars: the non-bonded repulsion of 1,3 (geminal) C...O pairs.** Scaling it by 0.5 lifts the
  sugar Spearman train/test 0.686/0.414 -> 0.788/0.602 (n = 174/171; C14 gives 0.744/0.493) and lowers SCONF by 0.76
  (n = 17, never used for the fit), but makes UPU23 worse by +0.66 (n = 23; Rule B). Leave-one-sugar-out picks the
  same direction in 4/4 folds. Needs a new rule (one PARAM).
- **Rule-clean sugar lever: no 1,4 O...O non-bonded repulsion.** Sugar 0.736/0.481 (n = 174/171), SCONF -0.13,
  UPU23 -0.11, no Rule-A/B violation (n >= 10 and n < 10). Weaker than C14 for sugars, but without C14's UPU23/SCONF
  cost. Needs a new rule.
- **Residual is mostly out of reach of parameters**: 67.4 % of all |error| sits in the five excluded IP/EA/PA/SIE/DIPCS
  sets (electron-count gauge); of the 52-set sum of set MAD (1438.5) 20.2 % is MB16-43, 17.0 % open-shell, 12.0 %
  metal, 11.3 % charged reactions (disjoint). Linear levers in the available features reach <= +200 (14 %) under
  LOSO, and only with rule violations.

## 1. Residual attribution (M27 energies, nothing recomputed; `_lev/attrib.py`, `attrib_closed.py`)

Controls reproduce M27: mean set MAD B0 37.64, B1s 27.66; BH76 27.64, PX13 102.50, MB16-43 290.56, MOR41 57.03, IL16
71.05 (n = 76/13/43/41/16); sugar B1s 0.686/0.414. All 1576 reactions: sum|e| B0 142301, B1s 128315, Gp 144239.

Chemistry groups over the 52 closed sets (weight = |e|/n_set, i.e. a set contributes its MAD; sum B1s 1438.5, B0
1957.3, Gp 1955.8; BH76 split by reaction index: 0-11 and 28-37 heavy-atom/association, 12-27 SN2, 38-73 H transfer,
74-75 pericyclic):

| group (sets) | n | B1s weight | share | B1s MSE | B0 | Gp |
|---|---:|---:|---:|---:|---:|---:|
| MB16-43 | 43 | 290.6 | 20.2 % | -160.1 | 322.5 | 389.9 |
| metal/heavy main group (MOR41, ALKBDE10, AL2X6, ALK8, HEAVYSB11) | 76 | 257.4 | 17.9 % | +12.7 | 252.8 | 261.8 |
| thermochemistry closed shell (G2RC, FH51, DC13, BSR36, CDIE20, NBPRC, YBDE18) | 175 | 224.5 | 15.6 % | +9.2 | 268.6 | 318.7 |
| proton-transfer barriers (PX13, WCPT18) | 31 | 128.7 | 8.9 % | +45.9 | 400.7 | 174.8 |
| isomerisation (ISO34, ISOL24, C60ISO, TAUT15, PArel) | 102 | 117.1 | 8.1 % | -9.0 | 188.5 | 151.1 |
| radicals/atomisation (W4-11, RC21, RSE43) | 204 | 87.7 | 6.1 % | -8.8 | 129.0 | 129.4 |
| ions (AHB21, CHB6, IL16) | 43 | 82.2 | 5.7 % | -15.2 | 84.7 | 133.3 |
| pericyclic/diverse barriers (BHPERI, BHDIV10, BH76 74-75) | 38 | 61.9 | 4.3 % | +21.9 | 60.4 | 77.3 |
| pericyclic reaction energies (DARC) | 14 | 53.1 | 3.7 % | +53.1 | 70.9 | 132.4 |
| non-covalent (11 sets incl. S30L-CI) | 297 | 37.7 | 2.6 % | +0.3 | 56.7 | 66.4 |
| radical reaction energies (BH76RC neutral) | 26 | 31.6 | 2.2 % | +2.3 | 39.6 | 34.3 |
| conformers/rotation/inversion (10 sets) | 336 | 24.7 | 1.7 % | -1.3 | 25.1 | 25.0 |
| SN2 reaction energies (BH76RC anionic) / SN2 barriers (BH76) | 4 / 16 | 15.5 / 7.2 | 1.1 / 0.5 % | +50.1 / -6.5 | 16.1 / 15.9 | 14.8 / 17.9 |
| H-transfer barriers / heavy-atom transfer (BH76, radical) | 36 / 22 | 9.1 / 9.6 | 0.6 / 0.7 % | +0.6 / +1.5 | 10.9 / 14.9 | 18.3 / 10.4 |

Ten largest set contributions n x MAD (= sum|e|) with B1s: PA26 26334 (26, MAD 1012.84), G21IP 25707 (36, 714.08),
DIPCS10 14980 (10, 1497.98), G21EA 14757 (25, 590.26), MB16-43 12494 (43, 290.56), W4-11 6847 (140, 48.91), SIE4x4
4741 (16, 296.28), MOR41 2338 (41, 57.03), BH76 2100 (76, 27.64), FH51 1529 (51, 29.99); next BH76RC 1411 (30, 47.03),
PX13 1332 (13, 102.50), G2RC 1286 (25, 51.43), IL16 1137 (16, 71.05), DC13 1094 (13, 84.18). Sugar (not a reaction
set): MAD train/test 2.077/2.224 (n = 174/171).

## 2. Data-driven lever search (`_lev/run_terms.py`, `features.py`, `run_pairs.py`, `lever.py`)

**Data.** B1s and B0 single points of all 2972 structures with `-verbosity 2` (term table) and `CURCUMA_SHAREDUMP=1`
(per-bond energy E, depth D, weight w, share c). Checks: printed energies equal M27 in 2972/2972 (max 0 Eh); one
topology corner everywhere; per-bond E sums to the Bond term within 3.7e-7 Eh (2972/2972). The term table omits two
parts (kept as `unlisted`): the soft-charge energy (12 structures, up to 0.083 Eh) and a charged-cluster term (22
WATER27 ions, up to 0.35 Eh). For pair energies a diagnostic binary (`_lev/build_diag.py`: release_m with
`ff_workspace_gfnff.cpp` recompiled from this worktree with `-DCURCUMA_PAIR_DUMP_ENABLED`, `CURCUMA_PAIR_DUMP=1`) gives
identical energies in 2972/2972 structures (max 0 Eh); pair sums equal the non-bonded repulsion term in 2904/2972 and
dispersion in 2909/2972 (rest kept as `[rest]`); its Coulomb lines are undamped q_i q_j / r and were not used.

**Features** (reaction = stoichiometric sum; lever lam acts as E_f -> (1 + lam) E_f, exact at fixed geometry):
15 term scales (Bond ... OverCoord, HB charge-assisted/cooperativity, terms split neutral/charged); bond-term energy by
class (element pair x CN-hybridisation, ring 3/4, C-C ring/chain, partial w < 0.98, shared c < 0.98, charged
structures, Fable's X-H hybridisation lever); non-bonded repulsion and dispersion by element pair x topological distance
(1,2 / 1,3 / 1,4 / 1,5 / far / intermolecular; 1,3 also by the central atom, 1,3 C...O by the oxygen's partners);
counts (atoms in 3/4-rings, hypercoordinated H/C/O/F/Cl, sum of excess bond weight, close non-bonded contacts, unpaired
electrons, Born q^2/R). 302 features with support in >= 3 folds.

**Method.** Target = B1s error of the 1463 reactions of the 52 sets, loss = mean set MAD (each set weight 1). LOSO with
51 folds (BH76 + BH76RC one fold, they share species). Single lever: exact 1-D weighted-median L1 fit on the training
folds, lam bounded to [-1, 1] for scales. Multi-lever: greedy forward (IRLS-L1) chosen inside each outer fold (nested).
Rule feasibility: largest fraction t of the fitted lam with no Rule-A/B violation (in-sample).

**Single levers, LOSO gain in sum of set MAD (base 1438.5; /52 = change of the mean set MAD); "worse" = sets n >= 10
more than 0.05 above B1s:**

| lever | lam | in-sample | LOSO | sets > 5 % better / worse | reading |
|---|---:|---:|---:|---|---|
| OverCoord term (= `rev_over_coord` off) | -1 | +109.1 | +109.1 | 3 / 9 | PX13 +62.4, MB16-43 +55.5; BHDIV10 -3.95, AHB21 -2.17, WATER27 -1.84 (known, S9a) |
| hypercoordinated atoms, kcal/mol per atom | -27.2 | +97.9 | +78.1 | 4 / 9 | same physics as E_over; BH76 -6.56 |
| atoms in 3-rings, per atom | -8.9 | +44.6 | +38.9 | 4 / 8 | AL2X6/MB16-43/ALK8 (bridged metal "rings"); MOR41 -9.27 |
| Fable X-H hybridisation (sp2/sp C,N-H) | -0.053 (= lam_H 0.72) | +41.8 | +25.2 | 6 / 10 | reproduces Fable's lam_H 0.75; DARC +17.4; MOR41 -7.4 |
| C(sp2)-N(sp3) depth | -0.14 | +24.2 | +21.3 | 4 / 5 | TAUT15 +13.8; BHDIV10 -3.9 |
| N(sp)-N(sp) depth (N2) | +0.21 [0.20, 0.38] | +16.4 | +9.3 | 1 / 0 | 7 structures in 5 sets |
| C(sp)-H depth | -0.16 | +19.4 | +8.4 | 3 / 2 | YBDE18 -14.9 |
| non-bonded repulsion (whole) | -0.51 | +20.9 | +7.9 | 13 / 14 | DARC/BHPERI gain, WATER27 -8.9 |
| angle / dihedral / dispersion / Coulomb / HB / bonded rep. / Bond (whole) | | <= +19.5 | -2.3 / -12.7 / -9.7 / -19.3 / -1.7 / -8.1 / -15.8 | | no global term scale survives LOSO |
| unpaired electrons / Born q^2/R / close contacts (heavy < 2.6 A, X-H < 1.6 A) | | <= +12.6 | -55.0 / -18.2 / -12.0 / -5.5 | | no spin, Born or contact constant |
| best pair class (1,4 C...C repulsion off) | -1 | +7.2 | +7.2 | 4 / 6 | pair classes reach the 52 sets weakly |

Single-molecule classes look large but are the SIGMA_DEPTH_CV trap (one set carries >= 78 %): F-F (MB16-43 93 %),
Cl-H (DC13 79 %), Cl-Cl (DC13 78 %). Nested greedy: terms only K = 1/2/3/5 LOSO +119.0/+104.2/+122.0/+60.2
(9-17 sets worse); all features K = 5 +200.1 (16 sets worse; chosen in >= 49/51 folds: Bond scale, OverCoord, F-F,
unpaired electrons, X-H hybridisation). No combination is rule-feasible.

**Sugar-directed screen** (`_lev/sugar_screen.py`, `sugar_rep.py`): lam chosen on the sugar train split (n = 174),
scored on test (n = 171) and on the 52 sets. The ranking is dominated by non-bonded repulsion: whole term off gives
test 1.292 MAD / 0.839 Spearman but 16 rule violations (WATER27 +18.4). The 52-set LOSO alone does not find the 1,3
C...O lever (lam -0.60, LOSO -2.2, 8 sets worse): the gain lives in sugar-type conformers (sugar, SCONF, BUT14DIOL).

## 3. Emulation of the best candidates against the rules (`_lev/emulate.py`, `sugar_rep.py`)

Exact linear emulation on B1s. Check against two real binary arms: `-gfnff.dispersion_scale 1.1` vs lam +0.1 max
0.026 kcal/mol (2972 structures, 11 > 0.01); `-gfnff.rev_over_p 0.15` vs OverCoord lam -0.5: 2971/2972 within 0.043,
WATER27 H3O+(H2O)6 2d off by 14.5 (E_over 43 kcal/mol there; not linear in p_over). No flag exists for the class
levers; their emulation follows from the code (energy linear in the pair prefactor / depth scale).

| candidate | mean 52 | Rule A new | Rule B vs B0 new | worse vs B1s (n >= 10) | gains | sugar MAD / rho (train/test) | SCONF / UPU23 |
|---|---:|---|---|---|---|---|---|
| B1s | 27.66 | - | - | - | - | 2.077/2.224, 0.686/0.414 | 1.94 / 2.93 |
| L1 1,3 C...O repulsion x0.75 | 27.65 | none | UPU23 (+0.32) | UPU23 +0.32 | | 1.729/1.916, 0.742/0.508 | -0.42 / +0.32 |
| L1 1,3 C...O repulsion x0.5 | 27.65 | none | UPU23 (+0.66) | UPU23 +0.66 | | 1.498/1.720, 0.788/0.602 | -0.76 / +0.66 |
| L2 1,4 O...O repulsion x0 | 27.65 | none | none | none (n < 10: none) | | 1.930/2.002, 0.736/0.481 | -0.13 / -0.11 |
| L1 x0.75 + L2 | 27.64 | none | UPU23 (+0.21) | UPU23 +0.21 | | 1.620/1.746, 0.789/0.573 | -0.53 / +0.21 |
| L3 N2 depth x1.20 | 27.35 | none | none | none | MB16-43 +10.39, G2RC +3.48, BH76RC +1.60 | unchanged | 0 / 0 |
| L4 C(sp)-H depth x0.91 | 27.39 | YBDE18 +0.09 | none | YBDE18 +1.48 | G2RC +6.71, DARC +5.31 | unchanged | 0 / 0 |
| L4' Fable X-H lam_H 0.5 | 26.93 | none | MOR41 +3.42 | MOR41 +4.88, BHPERI +1.68, YBDE18 +1.33, CDIE20 +1.02 + 4 | DARC +22.55, G2RC +6.89 | unchanged | 0 / 0 |
| L5 E_over x0.5 (`rev_over_p 0.15`) | 26.49 | worse: ALK8, INV24, PArel | IL16 +0.23 | 9 sets (BHDIV10 +1.08, AHB21 +1.08 ...) | PX13 +35.14, MB16-43 +28.78 | unchanged | 0 / 0 |

Out-of-sample evidence for L1/L2: leave-one-sugar-out (lam from three sugars, MAD on the fourth) chooses lam = -1 for
L1 in 4/4 folds: held-out MAD aGlu 1.684 -> 1.310 (n = 64), bGlu 4.245 -> 1.591 (108), aGal 1.674 -> 1.302 (76), bGal
4.763 -> 1.622 (97); L2 also lam = -1 in 4/4 (bGlu 4.245 -> 3.732, bGal 4.763 -> 4.219). The B1s error correlates with
the reaction difference of the 1,3 C...O repulsion: SCONF r = +0.95 (n = 17), BUT14DIOL +0.81 (n = 64), UPU23 -0.19
(n = 23; there the change is a systematic +2.0 kcal/mol offset on an MSE of -2.32). Splitting by the oxygen's partners
(hydroxyl C-O-H 604 structures, ether C-O-C 521, phosphate ester C-O-P 24) does not remove the UPU23 cost: both
hydroxyl and ether classes make it worse. The four sugars share train and test molecules; SCONF (17 reactions) is the
only molecule-independent check.

## 4. Lever list (at most 5)

| # | lever | physical reading | expected gain (out of sample) | sets | side effects | category |
|---|---|---|---|---|---|---|
| 1 | 1,3 (geminal) C...O non-bonded repulsion x0.5-0.75 | GFN-FF prices the geminal C...O contact twice (angle term plus full non-bonded repulsion); sugar ring and exocyclic O orientation follow it | at x0.5-0.75: sugar test rho +0.09 to +0.19 (n = 171), SCONF -0.42 to -0.76 (n = 17); at x0 (leave-one-sugar-out choice) held-out sugar MAD -0.37 to -3.14 per sugar (n = 64-108); 52-set mean -0.01 | sugar, SCONF, BUT14DIOL | UPU23 +0.32 / +0.66 / +1.53 at x0.75 / x0.5 / x0 (Rule B); BUT14DIOL +0.08 at x0.25; react unknown (1,3 pairs change in a reaction) | new rule (prefactor of the C-O 1,3 pair, like `hh13rep` for H-H) |
| 2 | no 1,4 O...O non-bonded repulsion | classical 1,4 scaling, absent in GFN-FF; same target as C14 by another term | sugar test rho +0.07 (n = 171), SCONF -0.13, UPU23 -0.11 | sugar, SCONF, UPU23 | none in the 52 sets; at the bound lam = -1 | new rule (like `coulomb_14_oo_scale`) |
| 3 | N(sp)-N(sp) well depth x1.2 | GFN-FF underbinds N2 (N2+H, N2O+H errors sit in the Bond term) | LOSO +9.3 sum set MAD (mean -0.18) | MB16-43, G2RC, BH76RC, BH76 | none; 7 structures only, effectively one molecule | new rule (element-pair depth; strength form has pi/ring3/ionic only) |
| 4 | C(sp)-H depth x0.91 (part of Fable's X-H factor) | the sp stiffness factor 1.32 is not a bond energy | LOSO +8.4 (fitted lam -0.16; x0.91 is Rule-limited) | G2RC, DARC, RC21 | YBDE18 +1.48 (Rule A +0.09) | new rule (Fable's proposed `rev_well_strength_hyb_h`) |
| 5 | E_over split by centre (bridging H vs heavy atom) | E_over is too strong for shared protons (PX13, MB16-43) and needed for heavy-atom hypercoordination (BHDIV10, AHB21, WATER27) | LOSO of the global scale +109 with 9 sets worse; split not emulable | PX13, MB16-43 vs BHDIV10, AHB21 | | data missing (no per-atom E_over dump); `rev_over_p` exists only globally |

## 5. What a parameter cannot reach

Over all 1576 reactions 67.4 % of the B1s |error| (86518 of 128315) sit in PA26, G21IP, G21EA, DIPCS10, SIE4x4: a
force field has no electrons, so ionisation, electron attachment and protonation energies carry an electron-count
gauge (G21EA MSE +590, PA26 -1013); not a parameter question. Within the 52 sets (sum 1438.5, disjoint in this order):
MB16-43 290.6 (20.2 %; artificial molecules, MSE -160, B1s already -32 against B0); open-shell reactions 244.6 (17.0 %;
no spin state, and Fable found no transferable radical feature; the unpaired-electron constant here: LOSO -55.0);
metal-containing 172.9 (12.0 %; MOR41 alone 57.03 x 41); charged 163.1 (11.3 %; IL16 71.05 is integer charge transfer
between ions, CSR made it worse, S9a); closed-shell neutral without metal 567.3 (39.4 %;
among them PX13 102.50, DC13 84.18, DARC 53.15, FH51 29.99). The free-atom reference of W4-11 is 48.9 (3.4 %).

Delta-ML (estimate, nothing computed): the closed-shell neutral 39 % is the part a structure-based correction could
learn, because there the linear features already explain some of it in-sample but not out of sample (LOSO <= 14 %),
which points at non-linear, environment-dependent errors. The existing `deltaml` works per molecule at fixed topology;
a transferable model needs r2SCAN-3c single points (not available) of all 2442 + 95 + 90 structures plus far more
training molecules, and it would not fix the gauge sets or spin without charged/open-shell training data.

## 6. Not checked

- No real binary arm for levers 1-4 (no flag exists); emulation at fixed geometry only (no geometry relaxation, no
  gradient, no FD gate, no MD, no react mode, no GPU). Lever 5's split was not emulated.
- Angle, torsion, inversion and E_over cannot be split by class with the available dumps; per-pair Coulomb only
  undamped (not used), so C14 + lever 2 together was not emulated.
- Sugar train and test frames share the four molecules; leave-one-sugar-out and SCONF are the only independent checks.
  Lambdas of levers 1/2 sit at or near the bound -1 in the leave-one-sugar-out folds.
- B0 was decomposed (`terms/T_R0.json`) but the search ran on B1s only; levers on B3C were not searched.
- 68 (repulsion) and 63 (dispersion) structures where the pair sum differs from the term keep that part in `[rest]`;
  the classes themselves are exact for the pairs the dump prints.
