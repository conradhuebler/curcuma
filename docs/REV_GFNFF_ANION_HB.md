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
`ff_workspace_gfnff.cpp`; PARAMs `hb_qassist auto|on|off` (**default auto = on for revgfnff, off for gfnff (bitwise) since Nov 12, 2026, operator decision**), `hb_qassist_k_acc`,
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
- The shared-proton topology of the dimers and the long-range (beyond 2.4 A) part of the deficit are not addressed;
  the double-donor three-body deficit at H3O+ is the subject of section 5.
- GPU kernels do not have the term.

## 5. Double donor at a cation: `hb_coop_k_dd_q` (Nov 12, 2026; default `auto` = 1.66 for revgfnff, 0 for gfnff since Nov 13, 2026)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Binary 1677cc1a (= hb_qassist) plus this change;
scripts and raw data in the session scratchpad `fable_dd/` (mbe_dd.py, orca_dd.py, fit_dd.py, fit_all.py, nh4_mbe.py,
eval_dd.py, fd.py, perm.py, accept.py), report `fable_dd/BERICHT.md`. All curcuma numbers with `hb_qassist on`.

### 5.1 Is the H3O+ deficit a three-body one? Yes, and a one-body one comes with it

Full decomposition of the WATER27 H3O+ reactions (frozen cluster, relaxed dataset monomers; r2SCAN-3c monomers
H3O+ -76.6927008, H2O -76.4189102 Eh), kcal/mol, error = revgfnff - reference; E1 = deformation of the monomers,
E2 ion-water / water-water, E3 by motif (dd = the hydronium donates to both waters), E4+ rest, ref = r2SCAN-3c,
"W27" = the WATER27 reference reaction energy (CCSD(T) level):

| cluster | ref react / W27 | E1 ref / rev | E2 iw ref / rev+qassist | E2 ww ref / rev | E3 dd per triple ref / rev (n) | react rev+qassist - W27 |
|---|---|---|---|---|---|---|
| H3O+(H2O)2 | -58.9 / -56.9 | +4.3 / -2.3 | -70.5 / -67.0 | +1.0 / +0.9 | +6.4 / +1.8 (1) | -9.7 |
| H3O+(H2O)3 | -77.9 / -76.5 | +2.1 / -3.9 | -96.2 / -95.7 | +2.2 / +2.0 | +4.9 / +1.4 (3) | -17.1 |
| H3O+(H2O)6 3d | -120.3 / -117.8 | +4.1 / +0.9 | -114.2 / -107.8 | -22.3 / -15.2 | +5.4 / +1.4 (3) | -5.0 |
| H3O+(H2O)6 2d | -117.0 / -114.9 | +18.6 / +7.3 | -130.4 / -115.7 | -11.0 / -13.3 | Zundel unit, see text | +5.6 |

- `hb_qassist` is a pure pair term here: E3 of every triple is identical with the switch on and off (n = 2, 3, 3d),
  so it does not cause the three-body deficit. In the 2d hexamer the H3O+ forms a Zundel unit (shared proton 1.20 A)
  with one water and the topology, hence the charge and K of the qassist triples, differs between the sub-clusters
  (E3 "changes" by +11 with qassist on); that cluster is excluded from the three-body fit.
- Three-body: the dd triples are anti-cooperative by +4.9 to +6.4 (r2SCAN-3c, n = 7 triples in 3 clusters) against
  +1.4 to +1.8 from the kernel: deficit 3.5 to 4.6 per pair, 4.6 / 10.5 / 12.0 per cluster. Divided by the radial
  factor F F' of the cooperativity term (2.0 to 2.4) the deficit is 1.75 to 1.96, i.e. the beta = 1 /A radial form
  fits within 10 %. DLPNO-CCSD(T)/aug-cc-pVTZ (TightPNO; monomers, pairs and ion triples of n = 2, 3, 3d, 2d plus
  the full n = 2, 3 clusters, 113 serial points, 2397 s wall on 12 cores) confirms it: dd triples +4.4 to +5.9, i.e.
  r2SCAN-3c is 0.44 to 0.51 per triple too anti-cooperative; the DLPNO reaction energies reproduce WATER27 within
  0.5 / 0.7 (n = 2, 3), the one-body E1 is +4.6 / +2.4 (rev -2.3 / -3.9) and the pair sum with qassist is +1.9 / -1.2
  from DLPNO.
- One-body, not seen by the predecessor report (which compared binding energies at frozen monomers): the GFN-FF H3O+
  monomer is planar with r(O-H) = 1.025 A (revgfnff optimum; gfnff 1.022 A) against the pyramidal reference 0.980 A
  (sum of HOH angles 337 deg); the dataset H3O+ geometry lies 7.0 kcal/mol (gfnff 6.0) above the force-field
  minimum, and the cluster hydroniums (r 1.01 to 1.04 A) in between. The deformation energy E1 is therefore
  **negative** (-2.3 / -3.9) where the reference has +4.3 / +2.1: an error of -6.6 / -6.0 kcal/mol on the n = 2, 3
  reactions, as large as the three-body deficit. The OH- clusters do not have this (E1 rev within 1 kcal/mol of
  r2SCAN-3c, n = 7, including the 1.13 A O-H stretch of the shared-proton dimer, 11.3 vs 11.9). Not addressed here
  (H3O+ bond and inversion parameters of the kernel).
- Error budget of the n = 3 reaction with qassist (-17.1): E1 -6.0, E2 +0.3, E3 -10.5, E4 +0.5, r2SCAN-3c vs W27 -1.4.

### 5.2 The term, and why the donor-H charge is the wrong variable

Second cation as the held-out test: NH4+(H2O)n, n = 2, 3, 4 (r2SCAN-3c optimised, `nh4/`), r2SCAN-3c MBE. The dd
triples at NH4+ are anti-cooperative too, +1.9 to +2.7 against +0.6 to +0.8 from the kernel (deficit 1.4 to 1.9,
n = 10), while the pair assist is nearly right there (E2 ion-water -39.7 vs -41.4 for n = 2). The raw topology charge
of the NH4+ hydrogen is +0.401, i.e. exactly at the hb_qassist threshold 0.40 (H3O+ +0.515, water +0.285): a term in the
excess donor-H charge (tried first, k dq dq', fitted to H3O+ alone with LOCO rms 0.33) predicts +0.01 for NH4+ and is
refuted. The variable that both cations share is the formal charge of the donor molecule: per dd pair at one
donor molecule M,

    E_dd = [ k_dd (s s')^p + k_dd_q Q_M^2 ] F F' (L L')^m,   Q_M = formal charge of M's EEQ fragment / charge group

(polarisation of two acceptors by one ion saturates; the per-fragment EEQ has no such three-body energy). Water and
every neutral donor keep k_dd exactly (Q_M = 0), the gradient is the existing one (k is a constant per pair). Code:
`GFNFFHydrogenBond::q_frag_A` (set once at the end of `detectHydrogenBondsNative()` from `fraglist`/`qfrag` of the
instance's placement), `HBCoopTriple::qM`, `buildHBCoopPairs()` / `calcHBCoopImpl()`, PARAM `hb_coop_k_dd_q`
(kcal/mol per e^2, default 0 = off for gfnff and revgfnff), HBCOOP dump prints qH, qM, k.

Fit of the one parameter (target E3_ref - E3_rev per dd triple, r2SCAN-3c, X = Q^2 F F' L L'):

| data | n triples (clusters) | k_dd_q | rms | leave-one-cluster-out rms |
|---|---|---|---|---|
| H3O+ only, r2SCAN-3c | 7 (3) | 1.86 | 0.20 | 0.33 |
| H3O+ only, DLPNO-CCSD(T) | 7 (3) | 1.63 | 0.18 | 0.29 |
| H3O+ + NH4+, r2SCAN-3c | 17 (6) | **1.66** | 0.49 | 0.60; leave-one-species-out 1.02 (H3O+ held out: +1.3 mean residual) |

The default of the opt-in value is **1.66**: the r2SCAN-3c all-species fit and the DLPNO H3O+ fit coincide within 0.03
(no DLPNO check of the NH4+ triples; if r2SCAN-3c overshoots there as at H3O+, the NH4+ value on the DLPNO scale is
about 1.1 and the species gap stays).

Third and fourth cation (r2SCAN-3c optimised to a converged gradient, the step criterion not met after 50 cycles;
r2SCAN-3c MBE): CH3NH3+(H2O)3 dd triples +1.7 vs +0.3 (n = 3), CH3OH2+(H2O)2 +5.2 vs +0.7 (n = 1). With all four
species (21 triples, 8 clusters) k_dd_q = 1.67, rms 0.51, leave-one-cluster-out rms 0.60: the same value, so the
default stays 1.66. The residual is a **donor-element split**, not a charge one: the deficit per unit F F' is 1.75 to
2.07 for the two oxonium donors (H3O+, CH3OH2+) and 1.19 to 1.30 for the two ammonium donors (NH4+, CH3NH3+); a
k per donor element (O 1.89, N 1.24; rms 0.15, hold-out of either species of an element within 0.1 for N and 0.45
for O) would fit but rests on n = 2 species per element and is **not built** (recorded as the next step). The donor-H
charge is refuted a second time: its values are 0.515 (H3O+), 0.401 (NH4+), 0.363 (CH3OH2+), 0.259 (CH3NH3+, below
water), uncorrelated with the deficit. Q^2 vs |Q| cannot be separated with |Q| = 1 data; Q^2 was chosen
(polarisation scales with Q^2) and is untested for |Q| = 2.

Side finding on `hb_qassist` (section 2): its donor-H threshold 0.40 misses the protonated alcohol and amine
entirely (no triple listed): the first-shell pair sum is -29.8 against -60.5 for CH3OH2+(H2O)2 and -46.3 against
-54.4 for CH3NH3+(H2O)3 (r2SCAN-3c, 2 and 3 pairs), i.e. the pair deficit the term was built for is 15 kcal/mol per
bond at CH3OH2+ and 2.7 at CH3NH3+, while the term is silent. Open.

### 5.3 Effect (MAD kcal/mol, error = computed - reference, `hb_qassist on` in both columns)

| set | n | rev + qassist | + `hb_coop_k_dd_q 1.66` | note |
|---|---|---|---|---|
| WATER27 H3O+ | 5 | 7.81 (signed +4.9) | **6.08** (signed -1.0) | 016 +9.7 -> +5.7, 017 +17.1 -> +7.2, 018 +5.0 -> -5.2, 019 (Zundel 2d) -5.6 -> -10.6, 015 unchanged |
| WATER27 OH- / neutral / 027 | 7 / 14 / 1 | 12.75 / 5.77 / 33.6 | bitwise equal | no charged double donor |
| AHB21, CHB6, IL16 | 21 / 6 / 16 | 11.08 / 52.73 / 71.24 | bitwise equal | no charged H-donor molecule with two bonds (IL16 C-H donors are not GFN-FF donors) |
| S66, S22, CARBHB12, SCONF, ACONF, BUT14DIOL, Amino20x4, PCONF21, HAL59, PNICO23 | 376 reactions | | bitwise equal | 847 structures evaluated, exactly 4 differ (the four H3O+ clusters) |

Remaining H3O+ error after the term (n = 2, 3): -5.6 / -5.9 from the one-body H3O+ geometry defect (5.1); the 3d
hexamer is now 5 kcal/mol underbound (E2 ion-water +6.3 and water-water +7.1 too weak against r2SCAN-3c, formerly
cancelled by the missing three-body); the 2d Zundel hexamer loses the cancellation of its one-body (-11) and two-body
(+15) errors. Rule A/B: revgfnff + qassist + dd stays far better than gfnff on H3O+ (27.8); the sugar and other guards
are untouched by construction.

### 5.4 Acceptance (CPU, machine)

- Bitwise: gfnff and revgfnff (default = switch off) against the 1677cc1a binary, 7 structures x 1/4 threads, energy
  (15 digits) + gradient md5: 28/28 (accept.py, final binary f1b74c3e).
- FD gate of the fully assembled gradient (Richardson h = 0.002 / 0.001 A, `hb_qassist on`, k_dd_q 1.66):
  H3O+(H2O)3 1.5e-11 Eh/A (limit 4e-8), term alone 7.5e-13; H3O+(H2O)6 3d 3.0e-11.
- Atom permutation (waters and their atoms shuffled, 3 each): OH-(H2O)3 1.3e-15, H3O+(H2O)3 4.0e-15, OH-(H2O)6
  1.8e-15 Eh total, term bitwise.
- `make GenerateParams` without warnings; ctest `gfnff_hb_cooperativity`, `gfnff_rev_fd` 2/2.
- Not run: liquid, MD, periodic cell (virial by rows as before, not FD-checked), GPU (falls back, counted).

### 5.5 Shared-proton dimers: what the topology pass does (diagnostic only)

Pass 1 of the bond perception (`perceiveGeometricBonds`, gfnff_method.cpp:1377-1381: `r < 1.25 rco` with the
charge shrink `qshift = 0`) already bonds the shared proton to both heavy atoms in H5O2+ (1.20/1.20 A: 6 bonds, 1
fragment, "Detected 0 hydrogen bonds"), FHF- (AHB21_003, 1.14/1.14) and ClHCl- (AHB21_008); pass 2 with the
charge-shrunk radii (`rco -= qshift[i] + qshift[j]`, line 1378) changes nothing (same bond count). OH-(H2O)
(WATER27_020, 1.13/1.34 A) stays two fragments (3 bonds) in both passes; its -42 kcal/mol is not a bonding defect:
the reference rule puts the -1 on the fragment of atom 1, which is the H2O (atoms 1, 3, 5), so the "hydroxide" is a
neutral OH fragment (predecessor report corrected on this point).

## 6. Charged H-bond complexes and ion pairs: CHB6, AHB21, IL16 (Nov 12, 2026); opt-in `-gfnff.charge_groups metal_ions`

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Entry #28 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md).
Binary 52b4161e (= hb_qassist + hb_coop_k_dd_q merged, both off) plus this change; scripts and raw data in the session
scratchpad `fable_ionpair/` (diag.py, frac.py, coul.py, chb6_groups.py, orca_hirsh.py, orca_metal.py, eval_sets.py,
eval_metal.py, fd.py, perm.py, accept.py), report `fable_ionpair/BERICHT.md`. Brief: why does revgfnff overbind CHB6
(MAD 52.7, n = 6) and IL16 (71.2, n = 16) and scatter on AHB21 (14.4, n = 21), and is the vault hypothesis "the formal
fragment charges +-1 are too large, r2SCAN-3c Hirshfeld gives 0.65 for the cation in the complex" a lever?

### 6.1 Diagnosis (term differences complex - fragments, revgfnff; the brief's MADs reproduced exactly)

- **CHB6** (Li+/Na+/K+ with H2O or C6H6): in 5 of 6 complexes GFN-FF bonds the metal to the ligand (btyp 5, ONE
  fragment) and the free EEQ moves 0.36-0.60 e from the ligand onto the cation (q(M) 0.40-0.64; r2SCAN-3c Hirshfeld
  0.52-0.88, i.e. 0.12-0.48 e moved, CHELPG 0.66-1.00). Coulomb difference -84 (Li+ H2O), -155 (Li+ C6H6), -50 (K+ C6H6)
  plus an M-L bond term of -25 to -40 kcal/mol; Na+ C6H6 (two fragments, q = 1) has only -5.6 error. TODO #3 (the EEQ
  over-rewards delocalisation) at a new case. Holding +1 on the metal by an EEQ group: MAD 52.7 -> 23.0 (6/6 better);
  the remainder is the M-L bond term (bond and electrostatics count the contact twice; port fidelity, not touched).
- **AHB21** (anion + HX): no placement error (the -1 sits on the anion in all 19 two-fragment cases, ensemble shift 0),
  no one-body term (frozen monomers). The error grows with the shortness of the X...H contact: non-bonded repulsion
  +12 to +29 at r < 1.6 A against an HB kernel of -2 to -4 (F- NH3 +13, F- H2O +41, OH- H2O +30), the two-body
  deficit of section 1; `hb_qassist on` takes them to 0 / +17 / +10 (AHB21 14.40 -> 11.08). FHF- (003) and ClHCl-
  (008) are one fragment (shared proton bonded to both): revgfnff -84 / -68 (bond -63 / -47, OverCoord +24 / +25)
  against gfnff -27 / -33, a rev defect of the symmetric three-centre case (#26 (ii)). Damping of the Coulomb kernel is
  irrelevant: point-charge minus erf-damped inter-fragment energy <= 0.4 kcal/mol in all 43 complexes of the three sets.
- **IL16** (neutral onium / imidazolium pairs): the default error is placement (both fragments 0 in the complex, +-1 as
  monomers; the Coulomb difference is then the EEQ self-energy of the ions with any sign per anion class: Cl- pairs
  -97 to -138, NO3-/RCOO-/RSO3- +8 to +65). With `-gfnff.charge_groups ionpairs -gfnff.ionpair_aromatic true` all
  16 pairs get +1/-1: MAD 71.24 -> **19.56, signed +19.6** (+4 to +27, uniform over anion classes and whether a
  classical N-H...X bridge exists: Me4N+ Cl- +25, imidazolium Cl- +17). The point-charge Coulomb between the
  fragments with GFN-FF's charges is -86 to -124 (mean -104) against the reference total -87 to -121 (mean -109): the
  +-1 electrostatics alone carry the binding; GFN-FF's other terms sum to +20 (repulsion +4 to +10, dispersion -1 to
  -3, HB -1 to -4, charge reorganisation +5 to +10) where the reference has about 0 +- 10. `hb_qassist on` adds -6
  to -7 on the five N-H+...Cl- pairs (17.49); `hb_coop_k_dd_q` nothing.

### 6.2 The fractional-charge hypothesis is refuted (frac.py)

Complex with the ion fragment held at +-q by an EEQ group, monomers at +-1, revgfnff, MAD / signed mean:

| q | CHB6 (6) | AHB21 (21) | IL16 (16) |
|---|---|---|---|
| free (default) | 52.7 / -52.7 | 14.4 / -0.2 | 71.2 / -38.9 |
| 1.00 | **23.0** / -23.0 | **8.7** / +8.5 | **19.6** / +19.6 |
| 0.80 | 57.0 / -57.0 | 32.7 / -31.4 | 26.4 / -21.1 |
| 0.65 | 68.9 / -68.9 | 43.0 / -38.1 | 43.6 / -40.2 |
| 0.50 | 49.2 / -49.2 | 42.3 / -26.9 | 55.5 / -51.4 |

The EEQ energy gain for 0.2 e of transfer (q 1.0 -> 0.8) is -72 to -78 for chloride pairs, -25 to -27 for ClO4-, -15 to
-25 for NO3-/RCOO- (IL16), -103 / -107 for F-...NH3 / H2O, -0 to -6 for HCOO- (AHB21), -42 to -57 for the metals:
-75 to -540 kcal/mol per electron and class dependent. What would have supported the hypothesis: E(q = 0.65) - E(q = 1)
of about -20 +- 10 in every class (the IL16 remainder); measured -110 (Cl-), -45 (ClO4-), -20 to -30 (oxyanions). The
EEQ is no model for the energy of a partial charge transfer between fragments (same root as #3 and #27); a fractional
fragment charge, Hirshfeld-like or fitted, worsens all three sets. The IL16 remainder +20 scales with the charge, not
with a bridge (induction / charge penetration of contact ions, absent in GFN-FF), and is **not built**; the missing
measurement is a decomposition of the reference interaction (cation in the point-charge field of the anion, ORCA
`%pointcharges`, or SAPT on 4-6 pairs) that shows -15 to -25 of induction + penetration before a term is justified.

### 6.3 The switch: `-gfnff.charge_groups metal_ions` (default off, gfnff and revgfnff bitwise)

`GFNFF::buildMetalIonChargeGroups()` (gfnff_method.cpp, same mechanism as `ionpairs`: perceived once on the final
reference topology, one rebuilt q-loop with the groups in Phase 10 of pass 1): every alkali (Li-Cs) or alkaline-earth
(Be-Ba) atom becomes its own EEQ group with +1 / +2, the other atoms of every topological fragment one neutral group
(every atom covered; the groups may split a fragment, `m_user_groups_allow_split`). Fires only when the metal charges
sum to the molecule charge (cation plus neutral ligands); neutral salts, anions and mixed systems: no effect with a
warning. Element and fragment membership only (Known Issue #34). The groups are constants of the topology (no extra
gradient term); the limit of an infinitely hard M-L bond in a split-charge model, no fitted parameter.

| set | n | rev (off) | rev + metal_ions | gfnff | note |
|---|---|---|---|---|---|
| CHB6 | 6 | 52.73 (signed -52.7) | **23.02** (-23.0) | 51.36 | 001 -84 -> -30, 002 -12 -> -6, 003 -25 -> -11, 004 -144 -> -67, 006 -45 -> -19, 005 unchanged (two fragments); rule = group file bitwise 6/6 |
| held-out M+(H2O)2/4, M+ NH3 (M = Li, Na, K; r2SCAN-3c opt + frozen-monomer E_int, new, unseen) | 9 | 46.26 (-34.4) | **24.46** (-4.8) | 46.15 | 7/9 better (Li(H2O)2 -87 -> -32, Li NH3 -111 -> -42, Na NH3 -35 -> -20, K NH3 -51 -> -28), 2/9 worse: Na(H2O)4 +41 -> +49, K(H2O)4 +12 -> +33 (already underbound with the free EEQ); scatter stays +-30 to 50 (M-L energetics of the kernel) |
| WATER27, AHB21, IL16, S66, S22, CARBHB12, SCONF, ACONF, BUT14DIOL, Amino20x4, PCONF21, HAL59, PNICO23 | 876 structures | | 0 energies change | | no metal atom, the rule does not fire; falsifier package (124 species) 0 differ |

Rule A/B: revgfnff + metal_ions stays better than gfnff on CHB6 and on the held-out clusters; the sugar sets are
untouched by construction (no metals).

### 6.4 Acceptance (CPU, machine)

- Bitwise: gfnff and revgfnff (switch off = default) against the 52b4161e binary on 9 structures (incl. CHB6/22, CHB6/25)
  x 1/4 threads, energy (15 digits) + gradient md5: 36/36 (accept.py, final binary 46f43013).
- FD gate of the fully assembled gradient (Richardson h = 0.002 / 0.001 A, limit 1e-6 of max|g|): CHB6/22 Li+ H2O
  switch on 3.5e-11 Eh/A (off 3.3e-11), CHB6/25 Li+ C6H6 switch on 2.9e-8 (limit 5.7e-8; the mg3 bonded terms, same
  order with every switch). Energy smooth along the Li displacement (+-0.01 A, 8 points, no topology flip).
- Atom permutation (metal last, ligand atoms shuffled, 3 each): CHB6/22 and CHB6/25 0.0 Eh.
- `make GenerateParams` without warnings; ctest `gfnff_rev_fd`, `gfnff_charge_groups`, `gfnff_hb_cooperativity` 3/3
  passed. Full ctest not run. `scripts/check_docs.py`: 11 errors before and after this change (none added).
- Not run: liquid, MD, periodic cell, GPU (charge groups reach the CUDA EEQ per GFNFF_STATUS; this mode not run there;
  ROCm falls back), Mg2+/Ca2+ (+2 assigned, no test), mixed metal + counter-ion systems (rule switches off).

## 7. Dispersion of ions: diagnosis, nothing built (Nov 12, 2026)

🤖 AI-measured, no code change. Entry #29 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md). Binary dfe9796a; scripts and raw
data in the session scratchpad `fable_iondisp/` (run_cur.py, pairs.py, run_xtb.py, run_orca_disp.py, run_led.py,
`BERICHT.md`). Brief: the IL16 LED decomposition (section 6, n = 4) shows curcuma's inter-fragment dispersion at
-1.0 against LED -3.1 to -3.9; does the charge scaling of the D4 C6 (zeta) lower the anion C6, and is a correction justified?

**What GFN-FF uses** (port checked against `gfnff_ini.f90:684-701, 1979-2028`): pairwise D4 reference C6 interpolated
over the CN, BJ damping R0 = 0.58 sqrt(r4r2ij) + 4.80 Bohr, s6 = 1, s8 = 2.0, evaluated to 50 Bohr, no ATM (#13);
zeta_ij = zeta(Z_i, qa_i) zeta(Z_j, qa_j) with the fixed Phase-1 topology charges, qref = 0 and the dftd4 `gam` table
**without** dftd4's factor gc = 2 (`gfnff_par.h:1025`). zeta(Cl-, -1) = 1.083 (dftd4 1.170), O-/F- 1.27 (1.59), N+ 0.82,
H(+0.3) 0.71, Li+/Na+/K+ 0.88/0.96/0.98: the scaling **raises** the anion C6 by 8 % and lowers the cation H C6 by 30 %.

**Inter-fragment dispersion** (complex minus frozen monomers, kcal/mol; IL16 with `charge_groups ionpairs`; xtb 6.7.1;
ORCA 6.0.0 HF/def2-SVP host with `%method D3S6 1.0 D3S8 2.0 D3A1 0.58 D3A2 4.80`; LED = DLPNO-CCSD(T)/def2-TZVP strong +
weak pairs, AHB21/CHB6 LED new, 7 runs):

| set | n | curcuma rev = gfnff | xtb-gfnff | GFN2-D4 (SCC charges) | dftd4-EEQ, GFN-FF damping | D3, GFN-FF damping | LED |
|---|---|---|---|---|---|---|---|
| IL16 148/212/227/228 | 4 | -0.86 / -1.09 / -0.99 / -1.08 | -1.17 / -1.52 / -1.35 / -1.38 | -1.26 / -1.46 / -1.33 / -1.38 | -1.25 / -1.42 / -1.26 / -1.23 | -0.81 / -1.02 / -0.96 / -1.05 | -3.14 / -3.41 / -3.45 / -3.94 |
| AHB21 Cl-...NH3 / H2O / HF / H2S (4, 5, 6, 7) | 4 | -0.39 / -0.31 / -0.21 / -0.50 | same | -0.55 / -0.45 / -0.31 / -0.69 | -0.49 / -0.39 / -0.28 / -0.57 | -0.38 / -0.31 / -0.22 / -0.47 | -1.25 / -1.46 / -1.60 / -2.45 |
| CHB6 Li+ / Na+ / K+ H2O | 3 | -0.16 / -0.18 / -0.21 | same | -0.14 / -0.18 / -0.26 | -0.10 / -0.16 / -0.20 | -0.22 / -0.24 / -0.27 | -0.33 / -0.59 / -0.92 |

- **zeta is irrelevant**: with zeta = 1 the inter-fragment dispersion of all 11 complexes moves by -0.06 to +0.06, with
  the dftd4 zeta (gc = 2) by -0.04 to +0.04 kcal/mol (pairs.py on `-gfnff.dump_params`, reproduces the curcuma sum to
  1e-3). The hypothesis "the charge scaling lowers the anion C6" is refuted (zeta > 1 for q < 0). A Slater-Kirkwood
  estimate (alpha Cl 14.7 / Cl- 37 a.u., I 0.477 / EA 0.133 Eh) gives C6(Cl-,C)/C6(Cl,C) ~ 1.15: the order of zeta.
- **The gap to LED is the damping, by design**: undamped C6/r^6 sums of the same pairs are -20 to -33 (IL16), -6 to
  -19 (AHB21), -14 to -63 (CHB6); the BJ damping removes 95 to 99 % (R0(Cl-H) ~ 3.5 A against contacts of 1.8 to 2.3 A).
  Every damped model (topology, EEQ or self-consistent charges, D3 without charge) agrees within 0.5; LED is 2.5 to 7.6x
  larger because it contains the undamped short-range correlation that DFT-D leaves to the functional and GFN-FF to the
  fitted repulsion / H-bond terms (also for neutral contacts: the GFN-FF water dimer is 0.5 too deep, not too shallow).
- **What it would take**: a1/a2 scan on the IL16 dumps (no code): 0.52/5.00 (GFN2) -0.94 to -1.18; 0.40/4.00
  -2.8 to -3.6 (= LED); 0.44/3.10 -4.5 to -5.5. Only a damping that triples every pair energy in the force field reaches
  LED; a1/a2 are global constants, so this is a refit, not an ion correction. An ion-only damping has no physical
  basis (the same short-range correlation is missing and fitted away for neutral contacts).
- **Gain bound**: even with the LED dispersion as target the IL16 gap drops from +19.5 to +17.0 (n = 4): rule 3 of the
  brief, nothing built. AHB21 Cl- would gain 0.9 to 2.0, CHB6 0.2 to 0.7, far below their errors (section 6).
- Side finding: without charge groups the complex has both fragments at 0 and the monomers at +-1, so the zeta of the
  **intramolecular** pairs differ between complex and monomers: 0.3 to 0.4 kcal/mol of the default-mode "dispersion
  interaction" of the IL16 pairs is a setup artefact (227: complex dispersion -3.24 default vs -2.88 ionpairs, inter-
  fragment part identical -0.99); xtb-gfnff shows the same numbers (curcuma default = xtb to 2 decimals). `ionpairs`
  removes it.
- Not done: no local dftd4/s-dftd3 binary (cpp-d4 needs LAPACKE, absent); ORCA D4 includes ATM (estimated < 0.1); no
  counterpoise in LED; Cl-(H2O)n only n = 1 (AHB21/5); no oxyanion besides 228; no FD / permutation / bitwise runs
  (no code change).

## 8. Ion-pair contact term `-gfnff.ion_q2_k` (Nov 12, 2026, opt-in investigation tool, default 0)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested, **not a recommended default**. Entry #30 in
[REV_GFNFF_TODO.md](REV_GFNFF_TODO.md). Section 7 (ion dispersion) is kept in a separate branch. Built on dfe9796a;
scripts and raw data in the session scratchpad `fable_q2/` (il16.py, guard.py, accept.py, zero15.py, fd.py, perm.py,
`v2_*.log`), report `fable_q2/BERICHT.md`. Brief: provide a one-parameter energy that grows with the product of the
fragment charges, for the uniform IL16 underbinding of section 6 (+4 to +27, mean +19.6, n = 16, with `ionpairs`).

### 8.1 Form

E = -k Σ_{A<B, Q_A Q_B < 0} |Q_A Q_B| S(N_AB), N_AB = Σ_{i∈A, j∈B} ½(1 + erf(-kn (r_ij - r0_ij)/r0_ij)),
r0_ij = rscale (R_i + R_j) (GFN-FF CN radii), S(N) = N (`ion_q2_sat 0`) or n0 (1 - exp(-N/n0)) (`ion_q2_sat n0`).
A, B are EEQ fragments / charge groups with their formal charges (constants of the topology; a group pair inside one
bonded molecule is skipped). N_AB is the coordination-number count between the two ions at a non-bonded contact
radius (rscale 1.78 = the HB coordination number's scale, kn 7.5 = the CN steepness; neither fitted): smooth, no list
threshold, 0 for separated ions. Reasoning against the LED (n = 4): two thirds of the gap are HF level (penetration,
exchange, induction of contact ions), one third correlation; all vanish for neutral partners and grow with charge and
overlap. Alternatives not built: distance of the closest atoms (non-smooth min), a 1/R^4 induction tail (no LED data on
the distance dependence, long-ranged in a cell), fractional charges (refuted, 6.2). Code: `FFWorkspace::buildIonQ2Pairs`
/ `computeIonQ2Counts` / `calcIonQ2Impl<VIRIAL>` (ff_workspace_gfnff.cpp), own component `ionq2`, report row
"Ion-pair contact Q2", minimum image and pair virial; PARAMs `ion_q2_k` (kcal/mol/e^2), `ion_q2_rscale`, `ion_q2_kn`,
`ion_q2_sat`. Acts under `-method gfnff` as well (like `hb_qassist`); `-gpu` with k != 0 falls back to the CPU (counted;
fallback path not run, no GPU plugin in the test build). The term needs formal fragment charges: for IL16 only with
`-gfnff.charge_groups ionpairs` (or a group file); without them the neutral complex has no +- pair and nothing changes.

### 8.2 IL16 (n = 16, revgfnff + `ionpairs` + `ionpair_aromatic`, real runs at every k)

Linear form, scan (signed mean / std / min..max in kcal/mol):

| k (kcal/mol/e^2) | 0 | 1 | 2 | 2.74 (LS fit) | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|
| MAD | 19.56 | 13.41 | 8.71 | 7.13 | 6.87 | 8.60 | 13.34 |
| signed | +19.56 | +12.98 | +6.41 | +1.54 | -0.17 | -6.74 | -13.31 |
| std | 5.88 | 6.61 | 7.65 | 8.55 | 8.88 | 10.24 | 11.68 |
| min..max | +4.4..+27.4 | -3.4..+21.3 | -11.1..+15.2 | -16.9..+10.7 | -18.9..+9.5 | -26.7..+4.9 | -36.4..+0.2 |

Leave-one-out (k fitted on 15, error of the 16th, 16 folds), against "one constant per ion pair" (shift by the mean of
the other 15): constant 5.13 (in-sample 4.81); linear rscale 1.78 7.66 (k 2.65-2.95), rscale 1.4 6.11, rscale 2.2 7.70;
saturated n0 = 1 5.13 (k 19.1-20.7), n0 = 3 5.43. The contact count N_AB spreads 4.0-10.3 over the 16 pairs, but
correlates with the wrong sign with the gap (r = +0.32: larger gap, fewer contacts; rscale 1.4: r = -0.11, rscale 2.2:
+0.18). **The term does not distinguish the reactions**: the spread grows (std 5.88 -> 8.55 at the fit) and the best
form, n0 = 1, saturates to -k per ion pair for all 16 (response -0.98 to -1.00 per unit k), i.e. it **is** one constant
per ion pair (in-sample range -15.3..+7.8, std 5.88 unchanged). With `hb_qassist on` and `hb_coop_k_dd_q 1.66` on top
(k = 2.74 not refitted): 17.56 -> 6.23. Every one of the 32 monomers is bitwise unchanged (single ions have no pair).

### 8.3 Guards and acceptance (CPU, machine, binary c100d191)

- Energies that change at k = 2.74 (and at k = 19.63, n0 = 1, for IL16/AHB21/CHB6/WATER27): IL16 16/48 (the complexes);
  0 of AHB21 63, CHB6 18 (with and without `metal_ions`), WATER27 30 (with and without the `hb_qassist` / `hb_coop_k_dd_q`
  switches: neutral 5.77, H3O+ 6.08, OH- 12.75 unchanged), S66 198, S22 57, CARBHB12 36, HAL59 105, PNICO23 69, SCONF 19,
  BUT14DIOL 65, Amino20x4 100, ACONF 18, PCONF21 21: none has two oppositely charged fragments. Rule A/B and the sugar
  order hold by construction; **no guard set exercises the term**, so they cannot falsify it.
- Q = 0 exactness: k = 20 vs k = 0, energy (15 digits) and gradient md5, 12 systems x gfnff/revgfnff: 24/24 bitwise.
- Bitwise with the switch off against dfe9796a (9 structures x gfnff/revgfnff x 1/4 threads, energy + gradient md5): 36/36.
- FD gate of the fully assembled gradient (Richardson h = 0.002 / 0.001 A, limit 1e-6 max|g|), k = 20: IL16/227
  1.0e-11, IL16/230 1.3e-11, IL16/008 with n0 = 1 9.8e-11 Eh/A. Unit test `gfnff_ion_q2` (test_gfnff_ion_q2.cpp):
  energy = independent loop (<= 1.9e-15 relative), gradient FD <= 5.9e-11 Eh/A, virial FD (cell 44 Bohr, pair across
  the boundary, one and two NH4+ Cl- pairs) <= 7.8e-11 relative, k = 0 and a neutral water pair bitwise.
- Atom permutation (3 orders each): IL16/008, 230 (linear), 214 (n0 = 1): the term bitwise; the total moves by 0, 6.5e-6
  and 1.2e-4 Eh with and without the term alike (Known Issue #34).
- `make GenerateParams` 1185 definitions; ctest `gfnff_rev_fd`, `gfnff_charge_groups`, `gfnff_hb_cooperativity`,
  `gfnff_ion_q2` 4/4. Full ctest not run. `scripts/check_docs.py` 11 errors on dfe9796a and with this change.
- Not run: liquid, MD, GPU, a real periodic ionic system, metal_ions pairs with counter-anions, 2+ charges.

## 9. `hb_qassist` as the revgfnff default: liquid, MD with ions, GPU (Nov 12, 2026)

Operator decision Nov 12, 2026: `hb_qassist` is `auto` (on for `revgfnff`, off for `gfnff`, bitwise reference kept). Checks done before and after the switch (binary `release_cell`, `-cache_topology false`):

- **Bitwise:** the new default equals the earlier explicit `-gfnff.hb_qassist on` and plain `gfnff` equals the old binary on 7 (structure, method) cases (OH-(H2O)4, H3O+(H2O)3, (H2O)6, SCONF C1; revgfnff and gfnff); neutral structures are unchanged by construction (thresholds q_B < -0.60, q_H > 0.40 lie above the water charges). ctest labels `gfnff|rev|react|pbc|hb`: 139 of 146 passed; the 7 failures (`cli_confgen_*`, `cli_confsearch_02..05`, `cli_simplemd_15_rattle_mtd_fragments`) call the stale `release/curcuma` of Oct 31, not the tested binary.
- **Liquid (432 H2O, v3 table, 3 seeds, 4 threads, 20 ps production after 20 ps NPT):** density 1.0112 +- 0.0198, g_OO minimum 3.325 A, coordination 4.83, q 0.642, dvapH 10.59 kcal/mol, identical for `hb_qassist on`, off (same binary) and the V3 run of Nov 11 (older binary); the trajectories are bitwise equal in the analysis (n = 3 seeds, one thread count). The term does not act in neutral liquid water.
- **MD with an ion (gas-phase droplets of 40 H2O, 122 to 124 atoms, NVE 20 ps, dt 0.5 fs, n = 4 seeds per row; scratchpad `md_ion/BERICHT.md`):** drift of Etot -1.2e-5 Eh/ps (OH-) and -1.1e-5 (H3O+) with the term on and off alike and -9.7e-6 for the neutral control; HB/XB lists updated at every call lower it 8 to 10 times (-9.4e-7), so the drift comes from the list interval (#21), not from the term. Largest 25 fs step in Etot 3.7e-4 to 5.3e-4 Eh in every variant (integration noise); no NaN, no topology break. NVT: no proton transfer (static topology), droplets lose a water in 3 of 12 runs. Not tested: a cell with an ion, reactive mode.
- **GPU (RTX 5080, CUDA build of 109352b3, sm_120 included; CPU against `-gpu cuda`, n = 1 run per structure and variant, 5 small structures plus the 432-water box):** `revgfnff` ignores `-gpu` (CPU, warning). Under `-method gfnff`: `hb_qassist on`, `ion_q2_k != 0`, `hb_coop_term on` run on the CPU with a warning and a counted fallback, energies bitwise equal to the CPU, `-gpu_strict true` stops (exit code 3); charged multi-fragment systems and the periodic box fall back as before; `charge_groups metal_ions` acts on the GPU (CPU = GPU 1.05852836 Eh, one charged case). Silent-ignore defect found and fixed: `-method gfnff -gfnff.rev_enabled true -gpu cuda` computed plain GFN-FF on the GPU without a message (W20 -6.8278 Eh against -9.8903 Eh); `rev_enabled` is now in the CPU-only list of `createNativeGfnff` (commit `aeda783c`). Not tested: a neutral metal system, performance, other GPUs or backends (ROCm, Vulkan).
- **Virial in a cell with an ion (unit test `gfnff_hb_qassist_cell`, Nov 12, 2026, n = 2 systems: OH-(H2O)4 and H3O+(H2O)3 in a 24 x 25 x 26 A cell, one H...B contact across the x face, `frag_charge_model reference`):** gradient FD (n = 42 / 39 components, Richardson) total <= 7.3e-10 relative to max|g|, term alone <= 4.5e-11; virial FD (isotropic, xx, yy, zz) of E_hbq <= 4.0e-10 and of the total difference on - off <= 3.8e-10 (limit 1e-8); 4 threads against 1 thread <= 4.7e-16; shear components not checked. E_on - E_off is -29.6 (OH-) and -27.3 kcal/mol (H3O+). A cell below about 22.5 A is refused (HB search radius 21.2 bohr > L/2). With the default `frag_charge_model ensemble` the virial of a charged cell is refused with a message (use `reference`); energy and gradient run. Two traps found: (A) with `reference` the net charge goes to the fragment of atom 1, so with a water first in the file `hb_qassist` silently drops out (E_hbq = 0, energy 0.17 Eh higher), the ion must be atom 1; (B) in `ensemble` mode `HBQAssistEnergy()`, `getWorkspace()->gradient()` and the verbosity 2 component print show only the master placement (E_hbq = 0, total -3.2263 Eh) while the final energy (-3.40025 Eh) and `GFNFF::Gradient()` are right: a misleading diagnostic print, not a computation error. Not checked: an ion in a water box, triclinic cells, MD/NPT with an ion, other ions.

## 10. `metal_ions` as a default? Mg2+, Ca2+, six waters (Nov 13, 2026)

Result of the preparation measurement (details and numbers in TODO #35, scratchpad `metal_ions/BERICHT.md`): the switch is not default-ready. Fires in 12 of 12 charged Mg2+/Ca2+ cases, silent for neutral metal systems (8 of 8 bitwise); Mg2+ MAD 342.7 -> 52.0 (n = 6, Spearman 1.00, relative error -30 %); Ca2+ 135.6 -> 58.2 against gfnff 55.8 (n = 6, three of six worse); CHB6 23.02 reproduced; Li+/Na+/K+ with six waters: revgfnff itself binds repulsively (+428 to +537 kcal/mol against -106 to -1 in gfnff, n = 3), the switch fixes Li+, Mg2+, Ca2+ but not Na+/K+. Correction to section 6: the CHB6 remainder at Li+ H2O and Li+ C6H6 is Coulomb (-30 / -71), not the M-L bond term. Criteria for a default ("not worse than gfnff in every sub-group, mean better"): met by CHB6, the held-out set of section 6 (n = 9, two worse) and Mg2+; not met by Ca2+ and by M(H2O)6. References r2SCAN-3c without counterpoise, symmetric (Td/Oh) start geometries.

## 11. The M(H2O)6 defect is the valence share, not the bond term: `-gfnff.rev_share_metal_pairs false` (default since Nov 14, 2026) (Nov 14, 2026)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Entry #35 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md).
Binary adf48799 (baseline) and the same plus this change; scripts, logs and the 13 new r2SCAN-3c geometries in the
session scratchpad `fable_mh2o6/` (diag.py, scan6.py, sets_metal.py, fd.py, perm.py, accept.py, orca_n35.py,
newset35/, ref35.json), report `fable_mh2o6/BERICHT.md`. Brief: which term carries the +470 kcal/mol of section 10,
why does gfnff not have it, and is there a small, structurally justified correction?

### 11.1 Diagnosis (term differences complex - ion - ligands, revgfnff against gfnff, `frag_charge_model reference`)

- Only the **bond term** differs: Li/Na/K/Mg/Ca(H2O)6 +533.7 / +538.7 / +537.1 / +434.5 / +476.5 kcal/mol against
  gfnff; angle, repulsion, Coulomb, dispersion, H-bond within 0.1, OverCoord 0.0 (metal pairs are outside E_over since
  Oct 16, 2026, `rev_over_metal_pairs false`). At n <= 4 the bond term is within 1.8 of gfnff for every metal.
- The share dump (`CURCUMA_SHAREDUMP=1`) names the mechanism: every water oxygen bonded to the metal carries
  **S_O = 3.000** (two O-H and one O-M term weight, all 1.000) against **Val_Z = 2**. Up to metal CN 5 the donor rule
  of the conserving share hides it: the metal (nominal valence 6 since the CHB6 fix) has a free site
  (`nb_count < 5.5`), the oxygen counts as a donor and gets cap 1, Val_O = 3 = S_O, f_O = 1. At CN 6 the rule stops,
  cap(O) falls to clip(Q_group) = 0.02-0.22, Val_O = 2.02-2.22 and **f_O = 0.674-0.740**; every O-H and M-O well of
  the complex is multiplied by it (c = f_O f_H = f_O). Sum of D_p (1 - c_p) over the complex: 536.1 / 540.1 / 437.0 /
  479.1 kcal/mol (Li, K, Mg, Ca) against the measured bond-term differences 533.7 / 537.1 / 434.5 / 476.5 - the
  share accounts for the whole defect to 2.6 kcal/mol (the remainder is the rev CN-pair r0 correction, present at n <= 4
  too). The metal itself is never shared (S_M = 6 = Val_Z(M)).
- Why `charge_groups metal_ions` fixes Li/Mg/Ca and not Na/K (section 10): with the formal charge on the metal the
  topology perceives **no** M-O bond for Li+, Mg2+, Ca2+ (0 of 6; S_O = 2, f = 1), but keeps all 6 for Na+/K+ (f_O =
  0.667, cap 0 for a neutral water group). A charge effect on the topology, not on the term.
- Gegenfragen. (i) "The Gaussian fallback for Na-O/K-O (no class-A pair) is the cause": refuted, Li-O has no class-A
  entry either and is fine at n <= 4, and all five metals show the same defect at n = 6 with the same f. (ii) "The
  over-coordination penalty": E_over = 0.0 in every row. (iii) "The CN-dependent r0 or the repulsion": < 0.1 kcal/mol
  against gfnff. (iv) "It is a property of the geometry, not a step": the scan of the sixth water approaching
  Na(H2O)5 (scan6.py, Na_w6 geometry, one water pulled along the Na-O axis) is smooth for 5 perceived Na-O bonds and
  jumps by **+559 kcal/mol** where the sixth bond enters the topology (2.6 -> 2.7 A), against +17.7 for gfnff and
  +19.4 with the correction: a step in the surface at every sixth coordination of an alkali or alkaline-earth ion.

### 11.2 The switch: `-gfnff.rev_share_metal_pairs` (default false since Nov 14, 2026 on operator decision; true = legacy, revgfnff only)

`RevSettings::share_metal_pairs`, read in `FFWorkspace::prepareValenceShare()` (ff_workspace_gfnff.cpp): a pair with a
metal end (`PeriodicTable::getMetalType > 0`: alkali, alkaline earth, d-block, main-group metals) is outside the share
- it claims no valence on either end (w = 0 in S_i), counts as no settled partner (sigma = 0), and its own well keeps
c = 1 (`m_rev_share_skip`, read by calcBonds and applyValenceShareGradient). The same decision `rev_over_metal_pairs`
made for E_over; zero new parameters. With the flag true (default) the skip vector is empty and every expression is
the former one bit for bit.

| set | n | ref | gfnff | rev (off) | rev + switch | note |
|---|---|---|---|---|---|---|
| Li/Na/K/Mg/Ca(H2O)6 E_int error | 5 | r2SCAN-3c | +22.1 / +106.9 / +80.0 / -261.2 / +82.5 | +555.8 / +645.5 / +616.9 / +173.3 / +559.0 | **+19.7 / +104.5 / +76.8 / -263.8 / +79.9** | every metal 2-3 better than gfnff; the remaining Na/K/Ca errors are Coulomb (+66 / +66 / -72) and gfnff's own |
| M(L)n, n <= 4, Li/Na/K/Mg/Ca, L = H2O, NH3, MeOH (sections 6, 10) | 25 | | | | 0 energies change | c was 1 already (donor rule) |
| M(H2O)n, n = 1, 3, 5 (Li/Na/K), n = 3, 5 (Mg/Ca); new r2SCAN-3c geometries, fable_mh2o6/newset35 | 13 | r2SCAN-3c | e.g. Li -84 / -66 / -9, Na -12 / +14 / +75, K -27 / -13 / +48, Mg(3,5) -363 / -298, Ca(3,5) -20 / +47 | within 2 of gfnff | = rev (off) | f_O = 1.000 at every n <= 5, the defect is a step at n = 6 only (5 of 37 M(L)n systems move, all five n = 6); the Na/K error growing with n is Coulomb (+2 -> +67), gfnff's own |
| CHB6 | 6 | | 51.36 | 52.73 | 52.73 | metal CN 1, nothing moves |
| AL2X6 (bridging hydrides Al-H-Al) | 6 rx | | 59.01 | 140.19 | **58.63** | 5 reactions move, 5/5 closer to the reference, 5/5 better than gfnff |
| ALK8 (Li/Na clusters, Li4Me4, Li5CH) | 8 rx | | 59.09 | 115.05 | 60.55 | 4 move: 003 (Li4Me4 -> 4 LiMe) -441 -> +3.6 (ref 131, gfnff 3.4), 005 better, 006 (Li5CH) 61.4 -> 90.1 against ref 66.3 (gfnff 86.9), 008 unchanged within 0.3; 2 better / 2 worse vs ref, set MAD 1.5 above gfnff |
| MB16-43 (mindless, Li/Na/Mg/Al) | 42 rx | | 388.3 | 372.8 | **327.8** | 30 reactions move by up to 335 kcal/mol, 18 closer / 12 farther from the reference; GFN-FF is 300-500 off here either way |
| MOR41 | 41 rx | DLPNO | 62.57 | 66.10 | **58.49** | 3 move (H2 adducts PR06 Cr(CO)5H2, PR07 W(CO)3(PR3)2H2, PR17 Ru-MeOH): 151.6 / 147.1 / 126.3 -> 36.4 / 26.5 / 49.9 against -23.2 / -16.2 / -16.1 (gfnff 119.4 / 104.3 / 5.7); 3/3 closer to the reference, reaction 17 stays 44 above gfnff |
| ALKBDE10, DC13, DIPCS10, G21IP, G2RC, HEAVY28, HEAVYSB11, W4-11 | 285 structures with metal atoms | | | | 0 move | metal CN <= 5 or no shared ligand atom (Pb/Bi hydrides: the H has one partner) |
| S66, S22, CARBHB12, SCONF, ACONF, BUT14DIOL, Amino20x4, PCONF21, HAL59, PNICO23, WATER27, AHB21, IL16 | all | | | | 0 by construction | element scan over every GMTKN55 structure: no metal atom in any of these subsets; 4 metal-free probes bitwise |

Where the share moved (AL2X6, ALK8, MB16-43, MOR41) the shared atom was a bridging hydride, a carbon with 5-6 Li
partners or a dihydrogen ligand's H - i.e. an atom whose electron-poor metal contacts the share had counted as full
sigma partners. In every one of those sets the reference does not support the share (the defect was +80 to +445
kcal/mol against gfnff); ALK8_006 is the one reaction where the shared well happened to be closer to the reference.

### 11.3 Acceptance (CPU, machine)

- Bitwise, switch off, against the adf48799 binary: gfnff and revgfnff, 1 and 4 threads, energy (15 digits) and
  gradient md5 on 11 structures (Li/Na/Mg(H2O)6, Ca(H2O)4, K(H2O)2, CHB6/22, CHB6/25, WATER27 H2O6b, AHB21/3, S66/01,
  SCONF C1): **44/44**; switch on for the 4 metal-free structures = off bitwise.
- FD gate of the fully assembled gradient (Richardson h = 0.002 / 0.001 A, limit 1e-6 of max|g|), switch on:
  Na(H2O)6 3.2e-11 Eh/A, Mg(H2O)6 1.5e-11, Ca(H2O)4 3.2e-11, CHB6/25 (Li+ C6H6) 3.0e-8 (limit 5.2e-8); Li(H2O)6
  1.56e-7 against a limit of 9.4e-8 **with the switch off and on alike** (identical digits), 9.0e-8 = pass for both
  at h = 0.0005 / 0.00025: an FD-step artefact of a sharp Li term, not of this change. Switch off Na(H2O)6 3.1e-11.
- Atom permutation (metal last, ligand atoms shuffled, 3 each), switch on: Na(H2O)6, Mg(H2O)6, CHB6/25 all 0.0 Eh.
- `make GenerateParams` without warnings. ctest `-L "gfnff|rev|react"` (145 tests, all test targets built): 144 pass;
  `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` fails on its plain-gfnff arm (|slope| 6.364e-6 > 2e-6 Eh/ps) with the
  adf48799 binary digit for digit the same way - pre-existing, not this change (the 36 CLI tests need a `build/` or
  `release/` directory to find the binary).
- Not run: liquid, MD, periodic cell, GPU (revgfnff is CPU-only), transition-metal complexes beyond MOR41, mixed
  metal + counter-ion systems, any system with a metal at CN >= 7.

### 11.4 Verdict and the open question

The +470 is a bookkeeping defect of the valence share (a metal contact counted as a sigma partner of the ligand
atom) that the donor rule masks up to CN 5 and that appears as a 540 kcal/mol step at the sixth coordination. The
correction is parameter-free and returns the metal-ligand wells to gfnff's behaviour; metal-free systems cannot
change. Default decision for the operator (rule A/B): rev + switch is better than gfnff on M(H2O)6 (5/5), AL2X6,
MB16-43 and MOR41, 1.5 kcal/mol (n = 8) worse on ALK8 through one Li5CH reaction. Open: `metal_ions` as a default
(section 10) can now be re-judged with the share corrected - the Na/K(H2O)6 Coulomb error (+66) is gfnff's own and
not touched by either switch.

### 11.x Default decision (Nov 14, 2026)

Operator decision on the data of section 11: `rev_share_metal_pairs` is **false by default** in `revgfnff` (PARAM default and the fallback in `gfnff_method.cpp` flipped; `gfnff` untouched, the rev_* family is inactive there). My re-measurement with the frozen binary of the branch (n = 3 structures, `frag_charge_model reference`): E_int of M(H2O)6 (kcal/mol) Na+ +537.2 -> -3.7, K+ +533.1 -> -7.1, Li+ +427.9 -> -108.2 (gfnff -1.4 / -3.9 / -105.9); GMTKN55 AL2X6 (n = 6) 140.19 -> 58.63 (gfnff 59.01), ALK8 (n = 8) 115.05 -> 60.55 (gfnff 59.09, rule B missed by 1.5); SCONF, S66, WATER27 (n = 27), CHB6 unchanged (max change 0.000). The agent reports for n <= 5 ligands 32 systems unchanged and MOR41 66.10 -> 58.49 (gfnff 62.57), MB16-43 372.8 -> 327.8 (gfnff 388.3, 18 better and 12 worse of 30). Not tested: MD, cell, GPU, metal coordination >= 7, transition-metal complexes beyond MOR41, react mode with metals.

## 12. The cation as a non-covalent partner: `rev_cation_nonbonded`, `rev_cation_wall`, `rev_cation_induction_k` (Nov 14, 2026)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Entry #35 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md).
Binary c4648cb3 (baseline) and the same plus this change (worktree `feature/metal-water-clusters`); scripts, logs and
the ORCA charge references in the session scratchpad `fable_metal_water/` (cur.py, diag.py, eeq_replica.py,
eeq_variants.py, coul_model.py, fitwall.py, opt.py, fd.py, perm.py, accept.py, sets.py, guard_chg12.py, orca_q.py),
report `fable_metal_water/BERICHT.md`. Brief: for M = Li+, Na+, K+, Mg2+, Ca2+ and M(H2O)n, n = 1..6 (30 systems,
r2SCAN-3c references without counterpoise, ligands frozen from the complex), which terms carry the error of section
11 (Na/K/Ca(H2O)6 +77 to +105, Mg -264, Li -84 at n = 1), how does it grow with n, and is there a structurally
justified, parameter-poor correction? All new switches are off by default (operator decision pending).

### 12.1 Diagnosis: the EEQ Coulomb of a cation-ligand contact is a cancellation, not electrostatics

Reproduced with the c4648cb3 binary (gfnff = revgfnff within 2.5 kcal/mol here; `frag_charge_model ensemble` =
`reference`, one fragment): E_int errors Li -84/-87/-66/-38/-9/+22, Na -12/-8/+14/+43/+75/+107, K -27/-31/-13/+14/+48/+80,
Mg -255/-362/-363/-335/-298/-261, Ca +17/-29/-20/+8/+47/+83 (n = 1..6; per-metal MAD 51 / 43 / 35 / 312 / 34).

- **Term shares.** Only the bond term (M-O well, -39 kcal/mol for one Na-O, saturating to -73 for six) and the
  Coulomb term move with n; angle, repulsion, dispersion stay below 3. The Coulomb term of Na(H2O)n is **+2.0 at n = 1
  and +66 at n = 6** (+13 to +17 per further water from n = 3 on); for K the same (+66), for Ca -72, Li -47, Mg -493.
- **A Python replica of the GFN-FF EEQ energy** (topo.json dump + charges; EN, self and pair parts reproduced to 1e-10
  Eh, eeq_replica.py) splits E_coul(complex) - E_coul(ion) - n E_coul(H2O) at frozen fragment charges into
  (a) the CN shift of the electronegativity chi(CN) = chi + cnf sqrt(CN): the metal raises CN(O) from 1.92 to 2.69-2.78
  (its CN radius is large), cnf(O) = 0.157 - **+16 to +17 kcal/mol per coordinated water**;
  (a') the topology-dependent one-body EEQ parameters: the water O loses the "H2O" dxi rule (-0.03 -> +0.005, "O with
  three partners", **+13.6 per water**), the metal's alpeeq and dgam follow its topology charge (+54 to +72 per complex);
  (b) the frozen-charge electrostatics ion-water (-21.8 for Na-H2O, -92.6 for six; undamped: the erf damping is 0 at
  these distances) and water-water (+2.6);
  (c) the EEQ relaxation (charge transfer M <- ligands, q(Na) 1 -> 0.56-0.64): -57 at n = 1, saturating at -69 by n = 3.
  Na(H2O)6: +0.8 + 93.9 + 62.3 + 68.2 - 92.6 + 2.6 - 69.2 = +66.1. The growth with n is (a) + (a') = +27 per water
  against an electrostatic gain of -15 per water and a relaxation gain that saturates. For Mg2+ the relaxation is
  -709 (n = 1) to -1024 (n = 6), q(Mg) 0.67 -> 0.23 (section 10: the free-EEQ over-binding).
- **Charges.** r2SCAN-3c on the same geometries (orca_q.py, 8 complexes): Hirshfeld q(M) Na 0.83 / 0.53 / 0.31 (n = 1, 3,
  6), K 0.45, Li 0.19, Mg 1.60 / 0.46 (n = 1, 6), Ca 0.53; CHELPG 1.00 / 1.08 / 0.69, 0.80, 0.82, 1.94 / 2.16, 2.23. The two
  population schemes disagree by up to 1.7 e on the buried dication; neither fixes "the" charge of the cation. The EEQ
  gives Na 0.64 -> 0.56, Mg 0.67 -> 0.23, i.e. Hirshfeld-like charges with a 10-20 x too large energy for the transfer.
- **What-if (eeq_variants.py, same replica, EEQ re-solved):** restoring the fragment one-body parameters alone makes
  everything far too attractive (Na(H2O)6 error +107 -> -76, Mg -261 -> -423): the one-body penalties are the brake
  on the EEQ charge transfer, not an independent error. **The one combination that works:** cation held at its formal
  charge (metal_ions group), every water a neutral group, every atom with the one-body EEQ parameters of its isolated
  fragment, complex pair matrix (coul_model.py): the Coulomb part alone is Li -34.7 / -65.6 / -91.3 / -109.8 / -115.2 /
  -119.0, Na -24.0 / -46.1 / -65.0 / -80.9 / -91.1 / -96.8, K -16.6 / -32.0 / -45.9 / -58.2 / -67.7 / -74.5, Mg -69.0 / -133.1 /
  -189.4 / -236.9 / -269.6 / -300.9, Ca -50.9 / -95.6 / -138.6 / -176.5 / -207.4 / -236.2 against the references -34.1 / ... /
  -127.9, -24.4 / ... / -108.2, -16.9 / ... / -83.9, -80.2 / ... / -326.3, -59.0 / ... / -255.8: the fixed-charge electrostatics
  of the ion with the polarisable water is 88-101 % (M+) and 85-92 % (M2+) of the whole interaction; the M-O "bond"
  of the reference GFN-FF (-39 for Na-O) is what the EEQ Coulomb should have been.
- **Gegenfragen.** (i) "The bond term saturates wrongly" - its per-bond energy does fall from 39 to 12 kcal/mol
  (Na, n = 1 -> 6), but the sum of bond + Coulomb at n = 1 is what the reference fitted; the n-dependence comes from
  the Coulomb's one-body penalties (+27 per water, measured at frozen charges), not from the well. (ii) "The water-
  water repulsion is too large" - +2.6 (Na, n = 6) at frozen charges, +28 for Mg; the r2SCAN-3c total already
  includes it; refuted as the main carrier. (iii) "A fractional cation charge is the answer" - section 6.2 refuted it
  for CHB6/AHB21/IL16; here the free EEQ charge (0.23-0.64) carries -57 to -1024 kcal/mol of relaxation for 0.4-1.8 e
  of transfer; the formal charge with frozen fragment identity reproduces the references within 12 % without any of it.

### 12.2 The switches (revgfnff only, all default off)

- `-gfnff.rev_cation_nonbonded true` (implies `charge_groups metal_ions` when none is given; no effect without a firing
  metal_ions rule): the alkali / alkaline-earth cation is a non-covalent partner - no bond is perceived to it (bond
  list and icase 2/3 lists), it is left out of every coordination number (`cnAtoms()`: Z 0 in the CN routines, CN 0
  itself, no contribution to the ligands; the CN derivative loops skip a zero radius), its non-bonded pairs stay out
  of the rev repulsion blend. The ligand then keeps the neighbour count, dxi, hybridisation, D4 weights and dynamic
  bond lengths of the free ligand; the bond-term change of the O-H bonds is exactly 0.0. Zero parameters.
- `-gfnff.rev_cation_wall nonbonded|bonded|none|born` (+ `rev_cation_wall_a` kcal/mol, `rev_cation_wall_rho` A): the
  short-range repulsion of the cation pairs. `born` = Born-Mayer exchange wall A q_M^2 exp(-(r - R_M - R_j)/rho) with
  the Shannon ionic radius (CN 6) of the cation and the Bondi vdW radius of the ligand element, replacing the GFN-FF
  repulsion pair; energy in the non-bonded repulsion component (printed separately), analytic gradient, virial.
- `-gfnff.rev_cation_induction_k k`: cation-ligand induction -1/2 k q_M^2 alpha_j / (r^4 + R0^4), alpha_j free-atom
  static polarizabilities (Schwerdtfeger & Nagle 2019, 12 ligand elements), R0 = D3 covalent radii (Becke-Johnson
  damping), formal q_M; energy in the Coulomb component (printed separately), analytic gradient, virial.

### 12.3 Results (E_int error calc - ref, kcal/mol, n = 1..6; MAD per metal; 30 systems)

| arm | Li | Na | K | Mg | Ca | MAD (5 metals) |
|---|---|---|---|---|---|---|
| gfnff | -84/-87/-66/-38/-9/+22 (51.2) | -12/-8/+14/+43/+75/+107 (43.0) | -27/-31/-13/+14/+48/+80 (35.4) | -255/-362/-363/-335/-298/-261 (312.3) | +17/-29/-20/+8/+47/+83 (33.9) | 95.2 |
| revgfnff c4648cb3 | (51.4) | (42.0) | (34.3) | (313.8) | (32.9) | 94.9 |
| rev + metal_ions (sec. 10) | (18.9) | (46.0) | (38.0) | (70.1) | (41.7) | 42.9 |
| rev + cation_nonbonded, wall nonbonded, k 0 | -1/-2/-3/-3/+2/+10 (3.6) | +5/+9/+12/+15/+19/+28 (14.8) | +1/+1/+2/+2/+4/+10 (3.4) | +20/+36/+45/+51/+54/+57 (43.8) | +10/+16/+20/+22/+24/+25 (19.4) | 17.0 |
| ... wall bonded, k 0.154 (fit, LOMO 0.14-0.16) | (5.3) | (2.1) | (2.1) | (2.9) | (2.4) | **3.0**, 30/30 within 15 % - but the geometries collapse (12.4) |
| **... wall born A 2.8 q^2 rho 0.30, k 1.1** | -0/-2/-5/-9/-12/-12 (6.7) | +2/+3/+2/+1/+2/+5 (2.4) | +3/+4/+5/+6/+8/+13 (6.3) | +3/+1/-9/-23/-40/-58 (22.3) | +14/+18/+21/+19/+13/+6 (14.8) | **10.5**, 26/30 within 15 % or 3 kcal/mol |

Criterion fixed before the measurements: per system |error| <= 15 % of |E_int| or <= 3 kcal/mol; saturation
(increments decreasing in magnitude, Spearman against the reference increments >= 0.8, every water bound); ion order
Mg > Ca > Li > Na > K at every n; optimised M-O distances within 0.15 A, coordination number kept; metal-free systems
bitwise. The born arm: increments Spearman 0.94 / 0.94 / 0.83 / 1.00 / 0.94 (Li/Na/K/Mg/Ca), all increments negative,
ion order right at all six n; **CHB6 (held out, not fitted) MAD 52.7 -> 2.41** (001 Li+ H2O +0.3, 002 +1.4, 003 +3.5,
004 Li+ C6H6 -0.5, 005 Na+ C6H6 +1.4, 006 K+ C6H6 +7.4; metal_ions alone 23.0).

### 12.4 Geometries (`-opt -method revgfnff -opt.optimizer lbfgspp` from the r2SCAN-3c geometries, 30 systems)

| arm | mean dr(M-O) | MAD | max | CN kept | per metal mean dr |
|---|---|---|---|---|---|
| gfnff | -0.02 A | 0.07 | 0.21 | 30/30 | Li -0.04 Na -0.01 K -0.08 Mg +0.12 Ca 0.00 |
| revgfnff c4648cb3 | -0.01 | 0.07 | 0.21 | 30/30 | Li -0.05 Na +0.02 K -0.09 Mg +0.13 Ca 0.00 |
| cation_nonbonded, wall nonbonded, k 0.333 | -0.30 | 0.47 | 3.9 | 28/30 | Li -0.27 Na -0.15 K -0.54 Mg -0.30 Ca -0.56 (Li(H2O)6 loses 3 waters) |
| wall bonded, k 0.154 | -0.5 to -0.9 | 1.9 | - | 27/30 | Li -0.27 Na -0.41 K -0.82 Mg (one water expelled) Ca -0.75 |
| **wall born A 2.8 q^2 rho 0.30, k 1.1** | +0.01 | 0.10 | 0.93 | 29/30 | Li -0.11 Na -0.03 K +0.16 Mg -0.08 Ca +0.10 (K(H2O)6 -> 4 + 2 at 3.75 A) |

Both GFN-FF repulsions (non-bonded and bonded parameters) are too soft to hold a formal point charge against a water
dipole; the reference holds the distance with the Gaussian M-O well. The Born-Mayer wall restores the distances to
0.1 A with two global numbers. The exact per-system solutions of (k, A) at the reference geometry (energy and
equilibrium condition, fitwall.py) are strikingly constant within a metal and in k (k 0.9-1.7, mean 1.3; A/q^2 Li
3.4-4.0, Na 3.0-3.5, K 2.2-2.4, Mg 3.2-3.4, Ca 2.2-2.4): a per-metal A (5 numbers) would satisfy energies and
geometries at once; with the global A = 2.8 Li (needs 3.7) sits 0.11 A too close, K/Ca (need 2.3) 0.1-0.16 A too far.
The joint least-squares fit of (k, A) over the 60 conditions is dominated by the dication forces and useless (k < 0);
the quoted values are the mean of the per-system solutions, rounded, rho fixed at the Tosi-Fumi 0.30 A (not fitted).
Leave-one-metal-out of the per-metal A/q^2 is trivially stable (constant in n); for the global pair the held-out
errors are the per-metal columns above.

### 12.5 Acceptance (CPU, machine)

- Bitwise, switches off, against the c4648cb3 binary: gfnff and revgfnff, 1 and 4 threads, energy (15 digits) and
  gradient md5 on 11 structures: 44/44; metal-free structures with the switches on = off 4/4; **922 metal-free
  GMTKN55 structures of 17 sets x gfnff/revgfnff (1844 energies) = the chg12 reference cache, 0 differ**.
- FD gate (Richardson h 0.002 / 0.001 A, limit 1e-6 of max|g|), every arm: Na(H2O)6 3.4e-11 Eh/A, Mg(H2O)6 1.3e-11,
  Ca(H2O)3 1.5e-11, Ca(H2O)5 3.6e-11, Li(H2O) 1.4e-11, K(H2O)5 2.5e-11, CHB6/25 1.4e-11 (16 FD runs, all PASS).
- Atom permutation (metal last, ligands shuffled, 3 each): Na(H2O)6, Mg(H2O)6, CHB6/25 0.0 Eh in every arm.
- Switches on where metal_ions does not fire: AL2X6 (11), ALK8 (17), MOR41 (3), WATER27 (5 incl. OH-/H3O+), AHB21 (3),
  IL16 (1): 0 energies differ (bitwise); the 13 guard sets carry no metal atom (section 11).
- `make GenerateParams` rc 0 without warnings; ctest `-L "gfnff|rev|react"` (145 tests, all test targets built): 144 pass,
  `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` fails on its plain-gfnff arm with slope +6.3637e-06 Eh/ps, digit for digit
  the pre-existing failure of section 11.3 (metal-free system, binary bitwise equal to the baseline there).
- Not run: liquid, MD, periodic cell, GPU (revgfnff CPU-only), transition metals, mixed cation + anion systems
  (metal_ions rule off by construction), cations beyond Ca (Rb, Cs, Sr, Ba have radii but no reference), ligands
  other than water and benzene (CHB6), counterpoise or DLPNO references for more than the 6 systems of section 10.

### 12.6 Verdict

The reference GFN-FF describes a cation-water contact as a covalent bond whose well (-39 kcal/mol for Na-O) carries
what electrostatics should, while its EEQ Coulomb is a near-cancellation (+2 at n = 1) that grows by +27 per further
water through the re-identification of every coordinated oxygen (CN-dependent chi, loss of the H2O dxi rule) against a
saturating charge-transfer gain. Treating the cation as a non-covalent partner (formal charge, no bond, no CN
radius) makes the fixed-charge EEQ electrostatics 85-100 % of the reference interaction at the reference geometries
(0 parameters, MAD 17 kcal/mol over 30 systems against 95 for gfnff) but leaves no wall; the Born-Mayer wall with
q^2 scaling and one induction scale (2 fitted numbers, rho fixed) gives MAD 10.5 (26/30 within 15 %), right ion
order and saturation, CHB6 2.4 (held out), M-O distances within 0.10 A on average. Rule A/B: better than gfnff on
every metal and on CHB6, bitwise elsewhere. Default decision for the operator: the per-metal spread of the wall
(factor 1.7 in A/q^2) is the known residual; five per-metal A values or a better radius rule would remove it.

### 12.x Default decision (Nov 15, 2026)

Operator decision (condition: no difficulties in the MD test): `rev_cation_nonbonded true`, `rev_cation_wall born`, `rev_cation_wall_a 2.8`, `rev_cation_induction_k 1.1` are the defaults of `revgfnff` (PARAM defaults and the fallbacks in `gfnff_method.cpp`; the terms are active only with the rev settings and only where the `metal_ions` rule fires, cation plus neutral ligands; plain `gfnff` untouched). Checks with the new binary (`-cache_topology false`): 922 structures of 19 metal-free sets and gfnff bitwise identical to the state before (916 of 922 revgfnff energies identical, the 6 changed are the metal CHB6 structures; max change 0.23 Eh); CHB6 52.73 -> 2.41 (n = 6, not fitted); AL2X6 (6), ALK8 (8), AHB21 (21), IL16 (16), WATER27 (27) unchanged to 0.000. **MD test (n = 4 seeds per row, 20 ps, gas phase, 8 systems M(H2O)6 and M+40 H2O; scratchpad `md_metal/BERICHT.md`, 160 runs, binary `4a5a00b5` = `37f0a850`):** with the switches on no NaN, no abort, no step above 1e-3 Eh (max 8.2e-4), NVE drift 1e-7 Eh/ps (M(H2O)6) and -7e-6 to -1.25e-5 (M+40 H2O; -2e-7 to -1.3e-6 with HB lists updated every step, so the remainder is the list interval, not the switches); NVT: Mg2+ shell stable (CN 6.00 and 8.01), Ca2+ stable (CN 6). **The old default is unstable:** Mg2+(H2O)6 and Mg2+ + 40 H2O fall apart in under 3.1 ps (MD aborts, 8 of 8 NVE, 6 of 8 NVT), Li+(H2O)6 NVE aborts in 4 of 4 at 6 to 11 ps, Na+/K+ show energy jumps of 1e-3 to 1.5e-1 Eh and drift 1e-3 to 4e-3 Eh/ps (the starting geometries were relaxed with the switches on, which disadvantages the old default slightly). Observations with the switches on: one water evaporates in Li+(H2O)6 2 of 4, Na+(H2O)6 1 of 4 and Na+ + 40 H2O 1 of 4 NVT runs (gas-phase droplet artefact), minimum Li-O 1.55 A in one frame, mean M-O distances 0.1 to 0.45 A larger than with the old default (K+ + 40 H2O 3.07 against 2.62 A; no reference distance compared), K+ + 40 H2O shell CN 7.5 (4 to 11) with 1079 exchange events. Not tested: GPU (see section 13), cell, liquid, transition metals, Rb/Cs/Sr/Ba, counter-ions.

## 13. The cation switches on plain gfnff and on the GPU (Nov 15, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080), **not** human production tested. Worktree `feature/gpu-cation-terms`
on 37f0a850; scripts and logs in the session scratchpad `gpu_cation/` (sp.py, eint.py, parity.py, fd.py, optcheck.py,
report `BERICHT.md`).

- **Prior question: can the GPU reproduce revgfnff + switches?** The GPU runs the gfnff path only (the rev family is
  CPU-only). Measured with `rev_cation_nonbonded` opened to plain gfnff: E_int of the 30 M(H2O)n and the 6 CHB6
  reactions, gfnff + switches against revgfnff + switches (born, A 2.8, rho 0.30, k 1.1): 32/36 equal within 1e-12
  kcal/mol, max 0.25 (Na(H2O)6), 0.13 (K(H2O)5,6), 0.01 (Li(H2O)6); MAD 10.50 against 10.52 (M(H2O)n), CHB6 2.41
  both. Total energies differ (rev well tables of the O-H bonds), E_int does not: for these clusters the switches
  carry the whole rev effect. Optimised geometries and anything with rev bond orders were not compared.
- **What changed.** (i) `rev_cation_nonbonded` acts on plain gfnff too (opt-in, warning). (ii) GPU: the topology and
  the cation charge group come from the host topology as before; the CN kernels (`k_cn_compute`, CN pair list) read
  masked atom numbers (`FFWorkspaceGPU::setCNAtomTypes`, cation Z 0); induction and Born-Mayer wall run on the host
  (`FFWorkspace::evaluateCationTermsHost`, the same pair loops as `postProcess`, O(n_cations N)) and are added to the
  device energy and gradient; `rev_cation_wall` bonded/none/born keeps the host repulsion build.
- **Limits.** Until Nov 15, 2026 `-gpu cuda` needed `-gfnff.frag_charge_model reference` (a charged cluster has several
  fragments once the cation has no bond; the ensemble default took the counted CPU fallback, `-gpu_strict` stopped). On the
  CPU ensemble = reference bitwise on Na/Mg/K(H2O)6 and CHB6/22 (n = 4). Since Nov 15, 2026 the default `ensemble` runs on
  CUDA for these clusters too (one charge variant: docs/FRAG_CHARGE_MODEL.md "GPU"). ROCm and a periodic cell: counted CPU
  fallback (not run). `-method revgfnff -gpu` stays CPU-only.
- **Acceptance.** CPU against GPU, 10 systems (Li/Na/K/Mg/Ca(H2O)6, Mg/K(H2O)3, CHB6 22/24/27) x 4 wall arms: max
  |dE| 3.7e-14 Eh, max |dg| 1.4e-14 Eh/A, 40/40 on the GPU without fallback; E_int GPU = CPU within 1.6e-11 kcal/mol.
  FD gate of the assembled GPU surface: Mg(H2O)3 born 1.6e-11, K(H2O)3 bonded 1.7e-11, Na(H2O)6 born 3.4e-11 Eh/A
  (PASS). `-opt` lbfgspp CPU against GPU (Na/Mg/K(H2O)6, CHB6/27): same step count, same energy (6 digits), geometry
  within 2e-6 A. Bitwise against 37f0a850: switches off (gfnff, revgfnff, 1 and 4 threads, gfnff GPU) and revgfnff with
  the switches on (refactored loops), 15 structures incl. 5 metal-free: 105/105.
- **ctest** `-L "gfnff|rev|react"` (183 tests, CUDA build, `CURCUMA` set to the build): 178 pass; `gfnff_gpu_charge_groups`,
  `cli_gfnff_06_eeq_solver_control`, `cli_confsearch_05_seed_cold_bias`, `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` fail
  identically with the 37f0a850 binary; `hbond_energies_cuda` (C++ test, no base build) fails on the HB-list entry count,
  a path this change does not touch with the switches off; not proven pre-existing.

### 13.x Merge note (Nov 15, 2026)

The GPU branch was built before the default decision of section 12.x and is merged with it: `rev_cation_nonbonded` defaults to the value of `rev_enabled` (on for `revgfnff`, off for plain `gfnff`), so `-method gfnff` (also with `-gpu cuda`) stays bitwise unchanged unless the switch is set explicitly; with an explicit `-gfnff.rev_cation_nonbonded true` plain `gfnff` runs the terms on the CPU or, with `-gfnff.frag_charge_model reference`, on the GPU. The wall and induction values `rev_cation_wall born`, `rev_cation_wall_a 2.8`, `rev_cation_induction_k 1.1` are the PARAM defaults and act only where the switch is active.
