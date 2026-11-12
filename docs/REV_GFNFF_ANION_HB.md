# Ion-water hydrogen bonds in GFN-FF / rev-gfnff: diagnosis and the opt-in term `hb_qassist` (Nov 11, 2026)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Entry #26 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md).
Question (operator brief): why does `revgfnff` underbind OH-(H2O)n by 28 to 42 kcal/mol (WATER27, n = 7 reactions) and
H3O+(H2O)n by 11 (n = 5), why does the double-acceptor part of the cooperativity term (`hb_coop_k_aa`, [REV_GFNFF_HB_COOPERATIVITY.md](REV_GFNFF_HB_COOPERATIVITY.md))
seem to act against the binding of OH- clusters, and what structural (not scale-factor) fix follows. Binary 9d23c7fe
plus this change; all curcuma runs `-cache_topology false`, one thread, fresh directory per energy; references
r2SCAN-3c (ORCA 6.0.0, TightSCF) and DLPNO-CCSD(T)/aug-cc-pVTZ (TightPNO) on the frozen WATER27 geometries.
Scripts and raw data: scratchpad `fable_anion/` of the session (mbe_orca.py, mbe_cur.py, ana_mbe.py, scan.py, hirsh.py,
fit.py, fit2.py, dlpno.py, w27.py, eval_sets.py, fd.py, perm.py, accept.py), report `fable_anion/BERICHT.md`.

## 1. Finding: the error is two-body, the three-body part is right

Many-body expansion (MBE) of the frozen WATER27 ion clusters (ion first, every H assigned to its nearest O; monomers,
pairs, triples; r2SCAN-3c 340 single points, 394 s on 16 cores), kcal/mol, binding = E(cluster) - sum E(monomers):

| cluster | r2SCAN-3c: total / E2 ion-water / E2 water-water / E3 ion-w-w | revgfnff (coop term on): same | revgfnff coop off: E3 ion-w-w |
|---|---|---|---|
| OH-(H2O)2 | -63.8 / -71.4 / +0.7 / +6.9 | -26.7 / -33.0 / +0.3 / +6.0 | +1.2 |
| OH-(H2O)3 | -83.0 / -100.2 / +1.4 / +17.0 | -37.9 / -54.9 / +0.8 / +16.5 | +4.3 |
| OH-(H2O)4 c4 | -99.3 / -124.2 / -1.0 / +30.6 | -47.2 / -77.0 / +1.2 / +29.7 | +9.9 |
| OH-(H2O)4 cs | -102.3 / -109.1 / -10.2 / +18.4 | -54.9 / -61.6 / -6.4 / +14.1 | +5.3 |
| OH-(H2O)5 | -117.6 / -131.0 / -12.3 / +32.0 | -65.9 / -82.2 / -6.5 / +25.6 | +9.8 |
| OH-(H2O)6 | -133.9 / -141.1 / -20.0 / +34.6 | -81.8 / -87.0 / -14.9 / +25.6 | +10.4 |
| H3O+(H2O)2 | -63.2 / -70.5 / +1.0 / +6.4 | -40.5 / -43.2 / +0.9 / +1.8 | +1.7 |
| H3O+(H2O)3 | -80.0 / -96.2 / +2.2 / +14.6 | -62.4 / -68.4 / +2.0 / +4.1 | +3.9 |
| H3O+(H2O)6 3d | -124.4 / -114.2 / -22.3 / +10.9 | -95.1 / -79.3 / -15.2 / -0.7 | +3.5 |
| H3O+(H2O)6 2d | -135.6 / -130.4 / -11.0 / +1.1 | -115.0 / -103.1 / -13.3 / -1.6 | -0.4 |

Per first-shell ion-water pair (n = 20 OH-, 8 H3O+ pairs without the Zundel pair): r2SCAN-3c -27 to -36, revgfnff
-16.5 to -19.2 (OH-), -20.7 to -22.8 (H3O+): the **two-body ion-water interaction is 40 % (OH-) and 30 % (H3O+) too
weak**. Second-shell waters (no bond to the ion, n = 4): deficit 2 to 3.5 per pair. The double-acceptor three-body
energy at the hydroxide O is **anti-cooperative in the reference** (+5.7 per pair in OH-(H2O)3, +4.8 to +5.3 in c4) and
the cooperativity term reproduces it (+5.5 resp. +4.1 to +5.4; off: +1.4 resp. +0.8 to +2.1). So the brief's hypothesis
"k_aa acts wrongly for anions" is **refuted**: the WATER27 gain with `hb_coop_k_aa 0` (OH- MAD 36.9 -> 24.6) was error
cancellation between a correct three-body term and a two-body deficit of 12 to 19 kcal/mol per bond. What would have
confirmed the hypothesis: a negative (cooperative) reference E3 for the double-acceptor triples; it is +5 to +7.
For H3O+ the double-donor three-body is also anti-cooperative in the reference (+4.9 to +6.4 per pair) and the term,
fitted to neutral water (`hb_coop_k_dd` 0.05), gives +1.4 to +1.8: a second, smaller deficit (open).

Why the kernel cannot see the ion: the GFN-FF H-bond prefactor is acidity x basicity x Q_A Q_B with
Q = e^{15 q}/(e^{15 q} + 1) of the topology charges, which is 0.9998 for water O (q -0.571) and 1.0000 for the hydroxide
O (-0.925) and the H3O+ hydrogen (+0.515 against +0.285): the per-bond HB energy is -2.8 kcal/mol for OH-...H-OH, the
same as for the water dimer (-2.84). The missing part is the charge-assisted (partly covalent) strengthening of the
bond; the Coulomb term carries the ion charge (EEQ energy charges: bridging H +0.41 to +0.46 against +0.23 to +0.31 for
the far H, OH- O -1.02 to -1.05, fragment charges exactly -1 / 0 since EEQ equalises per fragment; Hirshfeld r2SCAN-3c
shows 0.3 to 0.6 e transferred to the waters, but Hirshfeld is no EEQ reference).

Rigid two-body scans along O...O (fragments of OH-(H2O)3 / H3O+(H2O)3, interaction energies, kcal/mol): OH-...H2O
r2SCAN-3c minimum -33.9 at 2.54 A, revgfnff -19.2 at 2.74-2.84; deficit 18.2 (r_HB 1.52 A), 15.1 (1.62), 13.1 (1.72),
11.6 (1.82), 10.6 (1.92), 9.2 (2.12), 7.8 (2.42), 6.2 (2.83). H3O+...OH2: minimum -32.9 at 2.47 vs -23.0 at 2.67; deficit
11.9 (1.45), 9.3 (1.55), 7.5 (1.65), 6.2 (1.75), 5.2 (1.85), 3.9 (2.05), 2.7 (2.35), 1.8 (2.75). Water dimer unchanged (GFN-FF
0.5 too deep, as known). The deficit decays with about exp(-2 r) inside the H-bond range and keeps a 6 to 8 kcal/mol
tail beyond it (electrostatics/induction of the water in the ion field; not addressed).

Two separate defects outside this term: (i) the dimers with a shared proton (OH-...H2O r(O...H) 1.13/1.34 A,
H5O2+ 1.20/1.20): the second topology pass (charge-shrunk radii) bonds the proton to both O; gfnff then gives +49.5
(OH-) / -1.3 (H5O2+) against r2SCAN-3c -46.7 / -54.4, revgfnff +4.1 / -37.8 (frozen). WATER27_015/020 stay at -1.8 / -42.0
with any H-bond term. (ii) The Part-B charge table of the session (`chg1/BERICHT.md`) reports the master (reference
rule: fragment of atom 1) charges, which put the -1 on a water molecule in every OH- cluster; the energy is the
ensemble's (right placement, `E - E(reference rule)` -57 kcal/mol for the dimer), the printed per-atom charges and the
verbosity-2 term block are not. Every number here uses the ion-first ordering, where both coincide (shift 0.00).

## 2. The term

Per donor-bonded triple A-H...B (cases 2 to 4) with raw topology charges:

    E_t = -K_t w(r_HB) exp(-alpha (r_HB - r0)) L^m,   K_t = k_acc max(0, -q_B - q_acc0) + k_don max(0, q_H - q_don0)

w = the erf count of the HB coordination number (exactly 0 beyond 1.22 r_cov, about 2.4 A for H...O), L = (1 - cos(A-H...B))/2,
r0 = 1.6 A, q_acc0 = 0.60 (water O -0.571, alcohol -0.42, OH- -0.925), q_don0 = 0.40 (water H +0.285, H3O+ +0.515).
Own component `hbq` ("HB charge-assisted" at verbosity 2), `GFNFF::HBQAssistEnergy()`, gradient component
`gradientHBQAssist()`, virial `hbq`; code `FFWorkspace::buildHBQAssistTriples()` / `calcHBQAssistImpl<VIRIAL>` in
`ff_workspace_gfnff.cpp`; PARAMs `hb_qassist on|off` (**default off** for gfnff and revgfnff), `hb_qassist_k_acc`,
`hb_qassist_k_don` (kcal/mol per e), `hb_qassist_alpha` (1/A), `hb_qassist_r0`, `hb_qassist_q_acc0`, `hb_qassist_q_don0`,
`hb_qassist_lin_power`; the hardcoded fallbacks in `GFNFF::GFNFF(const json&)` are the defaults. K_t = 0 for every
neutral water, alcohol, amide and carboxylate bond (the triple is not listed), so neutral systems are untouched even
with the switch on. CPU only (`-gpu` falls back, counted). Not a scale factor: it has its own radial form (the kernel's
E_HB is flat, -2.8, over 1.5 to 1.9 A where the deficit halves) and vanishes for neutral partners.

### Fit (3 free parameters: k_acc, k_don, alpha; r0 and the two thresholds chosen, not fitted)

Target: the two-body deficit D = E2(revgfnff) - E2(reference) of the first-shell ion-water pairs (MBE pairs of
OH-(H2O)2/3/4c4 and H3O+(H2O)2/3 plus the scan points inside the H-bond range), linear least squares in k at fixed
alpha, model selection by leave-one-cluster-out (LOCO, the scan counts as one cluster).

**r2SCAN-3c is not good enough as the reference for OH-**: on the WATER27 OH- reactions (relaxed monomers) it
overbinds by +8.1 (dimer) and +10.0 to +14.5 kcal/mol (n = 2 to 6), the H3O+ reactions by +1.4 to +2.5 (n = 5). Per
first-shell pair, DLPNO-CCSD(T)/aug-cc-pVTZ (TightPNO; 51 serial single points, 705 s) is 5.3 to 6.2 kcal/mol less
bound than r2SCAN-3c for OH-...H2O (n = 16) and 0.5 to 0.8 for H3O+...OH2 (n = 11). Fitted to r2SCAN-3c the term
(k_acc 50, k_don 78, alpha 2.0) reproduces r2SCAN-3c and therefore overshoots WATER27 OH- by +9 to +12 (n = 6).

| reference | ion | n | alpha (1/A) | k (kcal/mol/e) | train rms | LOCO rms |
|---|---|---|---|---|---|---|
| r2SCAN-3c | OH- | 27 | 2.00 | 49.7 | 1.01 | 1.08 |
| r2SCAN-3c | H3O+ | 16 | 3.00 | 73.9 | 1.01 | 1.11 |
| **DLPNO-CCSD(T)** | OH- | 16 | 2.75 (2.5-3.0 within 0.05) | 31.8 | 0.80 | 0.90 |
| **DLPNO-CCSD(T)** | H3O+ | 11 | 2.75 | 70.6 | 0.62 | 0.79 |

Defaults (PARAM and fallback): **k_acc 32, k_don 70 kcal/mol per e, alpha 2.75 /A, r0 1.6 A**, i.e. K = 10.4 kcal/mol for
an OH- acceptor and 8.1 for an H3O+ donor hydrogen at r0. The DLPNO data are two cluster families per ion plus one
scan; the LOCO error (0.8 to 0.9) is the honest accuracy of the pair model inside the fit domain.

### Effect (MAD kcal/mol, error = computed - reference; `rev` = 9d23c7fe behaviour = switch off)

| set | n | rev | rev + hb_qassist | gfnff | note |
|---|---|---|---|---|---|
| WATER27 OH- | 7 | 36.89 | **12.75** (signed -12.8) | 30.03 | without the shared-proton dimer (n = 6): 36.0 -> 7.9; errors -3 to -12 (still underbound) |
| WATER27 H3O+ | 5 | 11.36 | **7.81** (signed +4.9) | 27.84 | n = 2, 3 now overbound by +10 / +17: the missing double-donor three-body (+10.5 in H3O+(H2O)3) no longer cancels |
| WATER27 neutral | 14 | 5.77 | 5.77 (bitwise) | 13.38 | |
| AHB21 | 21 | 14.40 | **11.08** (signed -4.3) | 10.32 | without 003/008 (shared-proton F-/Cl- complexes, a rev topology defect of -84 / -68): 7.93 -> 4.27 (gfnff 8.23) |
| AHB21 by anion | | | | | F- (n = 3) 46.1 -> 33.7 (002: +41 -> +17, 001: +13 -> 0; 003 unchanged -84); Cl- (5) 16.3 -> 15.2 (-0.8..+7 -> -2.5..+2.7; 008 unchanged); OH- (2) 18.1 -> 6.0; SH- (3) 2.5 -> 1.5; N3- (4) and HCOO- (4) untouched (charges inside the thresholds) |
| CHB6 | 6 | 52.73 | 52.73 (bitwise) | 51.36 | metal cations, no H-bond triple |
| IL16 | 16 | 71.24 | 71.24 (bitwise) | 71.62 | C-H donors are no GFN-FF donors; NO3-/RCOO- O inside the threshold |
| S66, S22, CARBHB12, SCONF, ACONF, BUT14DIOL, Amino20x4, PCONF21, HAL59, PNICO23, WCPT18 | 394 reactions | | all 394 exactly equal to rev | | the term lists no triple |

The sugar-conformer ranking (SCONF, BUT14DIOL, Amino20x4, ACONF, PCONF21; the DLPNO glycoside set is neutral too) is
untouched by construction: no neutral O reaches q < -0.60 and no neutral H exceeds +0.40 in these sets (verified by
the exact equality above, 394 of 394 reactions). Cross-validation at the set level: WATER27 geometries were the only fit
input; AHB21 (OH-, F-, Cl-, SH- partners other than water) is held out and improves for every anion the term touches,
except that F-...H2O (002) keeps +17 while F-...NH3 (001) moves from +13 to 0 with the same element-independent K.

## 3. Acceptance (CPU, machine)

- Bitwise: `gfnff` and `revgfnff` (switch off = default) against the binary of 9d23c7fe on 7 structures (OH-(H2O)3,
  H3O+(H2O)3, H2O6, AHB21/9, IL16/230, SCONF/C1, S66/01) x 1/4 threads: `-sp` energy (15 digits) and `-dump_gradient`
  md5 equal, 28/28 (accept.py), repeated with the final binary (28/28).
- Switch on, neutral water hexamer: energy bitwise equal to off (no triple listed); 394 guard reactions exactly equal.
- FD gate of the fully assembled gradient (`-dump_gradient` vs Richardson central differences of the 15-digit
  `-dump_gradient` energy, h = 0.002 / 0.001 A, Eh/A, limit 1e-6 of max|g|): OH-(H2O)3 switch off 4.5e-11, term alone
  (on minus off, final defaults) 9.9e-13; switch on H3O+(H2O)3 1.5e-11, AHB21/2 (F-...H2O) 2.7e-10. A plain central
  difference with h = 0.005 A shows 5e-5 to 8e-5 on O atoms for every method (truncation error of the stiff bonded
  terms, also with gfnff and on the neutral trimer), not a gradient defect.
- Atom permutation (ion first, waters and their atoms shuffled, 3 permutations each): OH-(H2O)3 0.0, H3O+(H2O)3 4e-15,
  OH-(H2O)6 1.8e-15 Eh total, term bitwise.
- `make GenerateParams` without warnings; ctest `gfnff_hb_cooperativity` and `gfnff_rev_fd` pass (2/2) with the new
  component in the accumulator. Full ctest not run.
- `-gpu` with `hb_qassist on` falls back to the CPU (counted), not run-tested. No virial FD with a cell.

## 4. Not tested / not implemented

- Fitted and measured on OH- and H3O+ water clusters only; AHB21 / CHB6 / IL16 are the only non-water ionic data (held
  out); no F-, Cl-, carboxylate, ammonium or metal-ion fit. No liquid or MD run. No periodic cell run (the term is
  minimum-image like the cooperativity term, FD virial not run).
- The three-body double-donor deficit at H3O+ (+4.9 to +6.4 per pair in the reference vs +1.4 to +1.8 from
  `hb_coop_k_dd`), the shared-proton topology of the dimers, and the long-range (beyond 2.4 A) part of the deficit are
  not addressed.
- GPU kernels do not have the term.
