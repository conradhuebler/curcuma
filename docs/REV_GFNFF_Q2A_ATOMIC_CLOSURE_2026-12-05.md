# RWP-Q Q2a: atomic closure of the charge-state reference (Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-measured, human review pending. No source change, no new ORCA run. Binary `release_m/curcuma`
(CPU, md5 `8374498bfc76`, same results as Q1: b2 and CSR hold-out summaries identical). Work directory (untracked):
`test_cases/revgfnff_q2a_closure/` (`q2a_eval.py`, `q2a_eval.out`, `holdout_summary.txt`, `holdout/q1_holdout.json`,
`atoms/atoms.txt`). Hold-out: `scripts/q0_holdout.py --csr-table NAME:SPEC` (new option, built-in variants and cache
keys unchanged). All energies kcal/mol; MAD / mean / max |err| (n).

## Model energies of the free atom (step 1)

curcuma computes single atoms: E(X, q=0) = 0, the ion energy is the EEQ self-energy only (revgfnff = gfnff, identical).
Model transitions dE(-1) = E(X-) - E(X) span -0.66 (C) to -1.24 Eh (O), dE(+1) +1.46 to +2.09 Eh, against reference -EA
-0.05..-0.13 and IE +0.30..+0.64 Eh (Q0 table: CCSD(T), I r2SCAN/QZ; H: IE 0.5 exact, EA 0.754 eV quoted from memory).

## Tables (Eh per unit charge, full specs in `q2a_eval.json`)

- T0 built-in. T1 atomic closure: anion a[Z] = -EA - dE(-1), cation c[Z] = IE - dE(+1); sign convention checked against
  T0: T0 - T1 is -1.164 (F) and -1.154 Eh (Cl) for the anions, i.e. T1 reproduces the fitted Cl-F difference (+49 against
  +56 kcal/mol) up to the gauge. Other anions relative to F, T1 / T0: O +270/+180, S +139/+177, N +288/+162, C -88/+137.
- T2 = s T1, s = 0.505: one global parameter, grid 0..1.5, objective = mean set MAD of APA7, PA26, PArel, BH76RC (the CSR
  training sets, e_H = -mean PA26 error as in the CSR doc). T3 = T0 + Br/I from T1 shifted by the mean T0 - T1 of F and Cl
  (anion -1.159, cation +0.964 Eh; no fit, but the anchor is the in-sample T0).
- T4 (diagnostic, not asked, NOT an atomic closure): T3 with the O, N, C, S anion entries from the model's own transition
  of the hydride radical (OH, NH2, CH3, SH; G21EA species) against the G21EA molecular EA, same gauge shift. No
  optimisation, but G21EA EAs enter APA7, so T4 is not independent of the T0 training data.
- Linear prediction E_T = E_base + sum feat_k T_k checked against real runs on 327 charged GMTKN55 structures: max |diff|
  6e-4 (T1), 4e-4 (T2), 5e-6 (T0, T3), 3e-4 (T4). Neutral structures: gradient md5 (incl. energy) of 3 structures
  (ACONF/B_G, MB16-43/01, W4-11/h2o) identical for base, T1, T3.

## Hold-out (Q0 SN2, curcuma minus DLPNO-CCSD(T) unless noted)

| table | fwd (20) | I (20) | rxn (14) | fwd vs wB97X-3c (26) | mean abs I BH76 (4, in-sample of SOFT) | abs I halide-only (6) / OH,SH,CN (14) |
|---|---|---|---|---|---|---|
| b2, no CSR | 24.5 / +21.0 / 86 | 28.2 / +13.9 / 80 | 69.1 / +20.4 / 156 | 25.5 | 9.4 | 19.5 / 32.0 |
| T0 | 34.2 / +12.7 / 132 | 35.3 / -0.6 / 89 | 82.4 / +38.0 / 209 | 36.7 | 25.6 | 26.0 / 39.3 |
| T1 | 37.6 / +15.9 / 159 | 39.8 / +20.2 / 103 | 79.1 / -12.3 / 153 | 42.9 | 32.3 | 10.6 / 52.3 |
| T2 (s 0.505) | 26.7 / +18.4 / 105 | 26.0 / +17.1 / 79 | 42.5 / +3.9 / 106 | 28.8 | 18.2 | 15.0 / 30.7 |
| T3 | 28.7 / +16.9 / 98 | 28.5 / +13.3 / 80 | 40.1 / +10.2 / 93 | 30.3 | 25.6 | 10.1 / 36.4 |
| T4 (diag.) | 26.1 / +19.3 / 84 | 22.0 / +11.1 / 80 | 35.1 / +23.5 / 85 | 27.4 | 20.6 | 10.1 / 27.1 |

Methyl-cation-affinity error relative to F (n = 1 each; I against wB97X-3c, no DLPNO for I):

| table | Cl | Br | I | OH | SH | CN |
|---|---|---|---|---|---|---|
| b2 | +61 | +51 | +84 | +156 | +140 | +70 |
| T0 | +6 | -203 | -170 | -24 | -37 | -87 |
| T1 | +12 | -5 | -17 | -114 | +1 | -141 |
| T2 | +37 | +22 | +33 | +20 | +70 | -36 |
| T3 | +6 | -9 | -20 | -24 | -37 | -87 |
| T4 | +6 | -9 | -20 | +37 | +21 | -48 |

The 14 reaction errors are differences of 7 group values, so the effective sample is 6 group values, not 14.

## Training and other sets (GMTKN55, set MAD; * = training set of T0 and of s)

| set (n) | b2 | T0 | T1 | T2 | T3 | T4 |
|---|---|---|---|---|---|---|
| APA7* (7) | 98.6 | 26.7 | 101.4 | 54.7 | 26.7 | 49.4 |
| PA26* (26) | 25.1 | 21.2 | 47.5 | 35.6 | 21.2 | 21.2 |
| PArel* (20) | 31.0 | 31.0 | 31.0 | 30.4 | 31.0 | 31.0 |
| BH76RC* (30) | 47.4 | 33.5 | 40.0 | 36.7 | 33.5 | 35.8 |
| mean of the four | 50.5 | 28.1 | 55.0 | 39.3 | 28.1 | 34.4 |
| APT21 (21) | 58.3 | 44.1 | 144.9 | 72.5 | 44.1 | 30.2 |
| BH76 (76) | 27.3 | 26.0 | 27.4 | 25.4 | 26.0 | 25.0 |
| IL16 (16) | 71.1 | 72.9 | 81.4 | 47.6 | 72.9 | 96.1 |
| AHB21 (21) / CHB6 (6) | 8.75 / 2.41 | unchanged | unchanged | unchanged | unchanged | unchanged |
| G21EA (25) / G21IP (36), gauge sets | 590 / 713 | 670 / 719 | 51 / 174 | 289 / 406 | 670 / 719 | 700 / 719 |

F- + H2O -> HF + OH- (reference +20.8, error): b2 -138.2, T0 +41.7 (CSR doc had +17.6 on the older base), T1 +131.6,
T2 -1.9 (APA7 is in the s training), T3 +41.7, T4 -19.2. Ion-pair sets of the falsifier package (FPT3, `fpkg/species/*.xyz`)
could not be run: the species geometries are missing from the archive copy (`_agent_artifacts_2026-11-18/worktree_extracts/a2330fed1b278608c/_csr/fpkg`).

## Findings (each with the measurement that would refute it)

1. **The atomic closure is exact for monatomic ions and fixes the halides without a fit.** T1 MCA errors Cl +12, Br -5,
   I -17 (n = 1 each), G21EA atom entries 0 +- 1. T3 (T0 + closure for Br/I) removes the Br/I break of T0 (Br -203 -> -9,
   I -170 -> -20) and halves the hold-out reaction error (69.1 -> 40.1, n = 14, effective 6). Refuted if a halide outside
   the hold-out (e.g. BH76 Br/I entries, halide PAs with Br/I) misses by more than 20; not measured (no such data here).
2. **The atomic closure is wrong for polyatomic anions.** The model's transition of the hydride radical differs from the
   free atom by about 0.23 Eh (145 kcal/mol) with opposite signs: OH -1.010 vs O -1.240, NH2 -0.979 vs N -1.209, CH3
   -0.900 vs C -0.664 Eh (the EEQ spreads the charge over the H atoms and the element spread of the free-atom
   self-energy is compressed). G21EA residuals under T1: OH -154, NH2 -166, CH3 +175, CN -112, SH -24 (n = 1 each), and
   the MCA errors follow them (OH -114, CN -141). One global s cannot remove an error of opposite sign: s = 0.5 trades the
   halides (Cl +37) against OH (+20). Refuted if a closure on the atom-in-molecule transition (T4-type) still leaves the
   OH/CN MCA errors above 100; measured: +37 / -48 (n = 1 each), so not refuted.
3. **In-sample and hold-out rank the tables in opposite order.** Training mean MAD: T0 = T3 28.1 < T4 34.4 < T2 39.3 <
   b2 50.5 < T1 55.0; hold-out reaction error: T4 35.1 < T3 40.1 < T2 42.5 < b2 69.1 < T1 79.1 < T0 82.4. T0's in-sample
   advantage does not transfer (Br/I absent from its training). Refuted by a hold-out with more groups where T0 beats T3.
4. **No table improves the forward barrier or the intrinsic error beyond the noise floor.** fwd MAD b2 24.5 against
   26.1-37.6 for every CSR table; I: T2 26.0, T4 22.0 against 28.2 (n = 20; wB97X-3c - DLPNO noise 3.2). The BH76 SN2 TS
   (where SOFT was tuned) get worse with every table (9.4 -> 18-32, n = 4). A diagonal offset per species moves reaction
   energies; the barrier error sits in the TS (CN_CN I +80 in every table). Refuted if a table lowers I MAD below 20 on
   the 20 TS; none does.
5. **IL16 decides against the cation side of T1/T4:** T1 cations worsen PA26 (25.1 -> 47.5) and IL16 (+10.4); T4 IL16
   +25 over b2 (T4 anions with T0 cations, gauge anchored on F/Cl only). AHB21 and CHB6 do not move (cause not checked; presumably the
   same centre weights in complex and fragment).

## F1.2 second anion per element (Dec 7, 2026)

Test of whether the charge-state offset of an element is an element constant (roadmap F1.2, REACTIVITY_WP section 2a). AI-generated, machine-run, not reviewed.
Quantity PA = E(HA) - E(A-) (electronic, kcal/mol, sign as in the decomposition note), DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO on r2SCAN-3c geometries
(ORCA 6.1.0); curcuma `-sp`, CPU, `release_m` (md5 4f685d2daa2a). Error = curcuma - DLPNO; the absolute error carries one constant (missing E(H+)), so only the
spread between anions of one element (max - min of the error) is read. Criterion: spread <= 15 = element constant plausible.

| element | n anions | anions | spread b2 | spread b2 + CSR | spread gfnff |
|---|---|---|---|---|---|
| C | 3 | CN-, CH3-, HCC- | 79.4 | 79.4 | 79.7 |
| N | 2 | NH2-, CH3NH- | 76.6 | 86.7 | 76.3 |
| O | 3 | OH-, CH3O-, HCOO- | 43.0 | 57.8 | 45.2 |
| S | 2 | SH-, CH3S- | 15.0 | 32.1 | 14.9 |
| P | 2 | PH2-, CH3PH- | 29.8 | 90.9 | 29.8 |
| F, Cl, Br, I | 1 | X- only (second anion would be a complex) | n/a | n/a | n/a |

n = 5 elements with a spread (7 anion-to-first-anion pairs). Spread above 15 kcal/mol for 4 of 5 elements (b2, gfnff) and 5 of 5 (CSR): an element constant does
not describe the anions; S sits at the limit (n = 1 pair, 15.0 / 14.9, no statement). CSR does not reduce the spread, it raises it. Per-anion errors,
checks and the re-optimisation of two anions: `_q0_orca/Q0_P8.md`, `q0_p8_summary.json`.
Limits: gas phase; electronic energies, no ZPE; r2SCAN-3c geometries (CH3-, marginally bound, without diffuse functions in the geometry step); one or two
extra anions per element, substituent changes rather than systematic hybridisation series; CH3NH- and CH3PH- first minima had one imaginary mode, the
re-optimised minima are used (verdicts unchanged with the saddles); no ZPE; human review pending.

## F1.2b function of the anion atom (Dec 7, 2026)

Question: does a function of the anion atom's own quantities remove the F1.2 spread with an element-species rule (no group table)? AI-generated,
machine-run, not reviewed. Data: the 16 anions of F1.2 (no new ORCA run), curcuma `release_m` b2 and b2 + CSR; errors reproduce `q0_p8_summary.json`.
Anion atom = atom of the family element with the most negative Phase-2 charge. Models fixed in advance: M0 element constant; M1 + global b q;
M2 + global b1 q + b2 q^2; M3 = M1 + global c CN; M4 element constant + element slope in q (C, O only). Evaluation: leave-one-anion-out (LOO), the element
constant only from the remaining anions of that element; F, Cl, Br, I (one anion each) are never predictable, so n = 12 anions in 5 elements carry the test
(M1: 12 points, 5 constants + 1 slope). Criterion: in-sample spread <= 15 for every element AND LOO MAD <= 20, for M1 or M2.

| model (b2) | free parameters | LOO n | LOO MAD | LOO max | spread after fit (C / N / O / P / S) | slope |
|---|---|---|---|---|---|---|
| M0 | 9 constants | 12 | 37.5 | 76.6 | 79.4 / 76.6 / 43.0 / 29.8 / 15.0 | - |
| M1 | 9 + 1 | 12 | 25.8 | 49.8 | 41.4 / 43.0 / 8.7 / 1.8 / 36.7 | 161 kcal/mol/e |
| M2 | 9 + 2 | 12 | 29.9 | 55.3 | 43.2 / 47.0 / 6.3 / 6.7 / 30.2 | 254 q + 72 q^2 |
| M3 | 9 + 2 | 12 | 452 | 5207 | 3.3 / 46.2 / 5.7 / 1.3 / 31.6 | 145 q, 24 CN |
| M4 | C, O: 2 + 2 | 6 | 96 | 438 | C 43.1, O 5.5 | C 227, O 141 |

b2 + CSR is worse throughout (LOO MAD M0 54.7, M1 38.2, M2 47.0; spread M1 up to 62.0). **Verdict: refuted.** No model meets the criterion; M1 reduces the
LOO MAD from 37.5 to 25.8 (n = 12) but leaves C, N and S spreads of 37-43 kcal/mol. M3 and M4 are not determined under LOO (CN is constant within N, P, S and
varies in C only through CH3-; M4 has zero residual degrees of freedom per left-out C or O anion), so their in-sample spreads are fits, not predictions.
Descriptive (no model): within-element correlation of the error with the Phase-1 charge qa r = +0.87, with q r = +0.81, with the own hardness term
1/2 A_ii q^2 r = -0.75, with the neighbour charge sum r = -0.05 (n = 12, element means removed). Sum of bond orders is not printed by `-sp`, not used.
Counter-questions: would a charge slope that passes need a per-element sign? M1 fits O and P but makes S worse (15.0 -> 36.7), so one global slope
does not carry. Would more anions change the verdict? With 1-2 extra anions per element a pass would not have been robust either; a refutation at n = 12
holds for the tested descriptors only. Limits as F1.2; CH3- is assigned CN 2.77 and sp2 by the topology (pyramidal r2SCAN-3c geometry), HCC- terminal C
selected by charge. Script and per-anion table: `test_cases/revgfnff_q2b_evb/f12b_anion_function.py`, `f12b_anion_function.json`.

## F1.4 data for E_Z(q) (Dec 9, 2026)

Data collection for an element-specific charge-state function E_Z(q) (design rule of Dec 9: per atom/element, no group parameters); no model, no evaluation here.
AI-generated, machine-run, not reviewed. Per pair: r2SCAN-3c Opt+Freq (ORCA 6.1.0) and DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO single points of both sides;
curcuma `-sp` (`release_m`, md5 a8c2bedf, b2 and b2 + CSR = built-in table). Anion pair PA = E(HA) - E(A-) (as F1.2, minus the conventional value), cation pair
PA = E(B) - E(BH+) (conventional); electronic, no ZPE; error = curcuma - DLPNO, which carries one constant per variant whose sign differs between the roles (anions
about +830 ... +1160, cations about -950 ... -1050): compare within one role only. Table `test_cases/revgfnff_q2b_evb/f14_species_table.json`
(`f14_collect.py`): formula, charge, site atom, DLPNO PA, curcuma PA and error (b2, b2 + CSR), Phase-2 and Phase-1 charge, CN and hybridisation class of the site,
the family atom with the extreme Phase-2 charge, all atoms with |q2| > 0.2. Details, sign conventions, checks: `_q0_orca/Q0_P9.md`.

| element | anions (n) | cations, proton on the element (n) |
|---|---|---|
| C | CN-, CH3-, HCC-, C2H3-, CH2CN-, CH3COCH2-, C6H5- (7) | HCO+, C2H3+, C2H5+, C6H7+, CH5+ (5) |
| N | NH2-, CH3NH-, (CH3)2N-, N3-, HC(O)NH-, NCO- (6) | NH4+, CH3NH3+, (CH3)2NH2+, (CH3)3NH+, C5H5NH+ (5) |
| O | OH-, CH3O-, HCOO-, CH3COO-, HOO-, NO2-, C6H5O- (7) | H3O+, CH3OH2+, (CH3)2OH+, HCOOH2+, (CH3)2COH+ (5) |
| S | SH-, CH3S-, HCS2-, CH2=CHS-, SCN- (5) | H3S+, CH3SH2+, (CH3)2SH+, H2C=SH+ (4) |
| P | PH2-, CH3PH-, (CH3)2P-, HCC-PH-, CH2=CH-PH-, HC(O)PH- (6) | PH4+, CH3PH3+, (CH3)2PH2+, (CH3)3PH+ (4) |
| F, Cl, Br | halide only (1 each, I- too; other anions would be complexes) | H2F+, CH3FH+; H2Cl+, CH3ClH+; H2Br+, CH3BrH+ (2 each) |

64 species, all complete (the 16 earlier anions were reused, their b2 / b2 + CSR errors reproduced to 0.1 kcal/mol with the new binary). 48 new pairs: 73 new Opt+Freq jobs and
73 DLPNO jobs, 9 re-optimisations. Failures and restarts: H2F+, H2Cl+, H2Br+, CH3FH+ (linear xtb start, 2 imaginary modes), acetone and (CH3)2COH+ (methyl rotors), H2O2, HCC-PH2,
CH5+ had imaginary modes and were re-optimised from a start displaced along the mode (all true minima afterwards, saddles not used); one DLPNO job (pyridine) was killed by
the kernel OOM killer with 8 jobs at `%maxcore 4000` under `MemoryMax=24G`, the DLPNO jobs then ran at 2800 MB per core (energy identity with 4000 MB not checked);
four aromatic DLPNO jobs were stopped by hand and rerun later. Nothing failed in the end.
Limits: gas phase; electronic energies, no ZPE; r2SCAN-3c geometries (CH3- only marginally bound, no diffuse functions in the geometry step; CH5+ and C2H5+ non-classical,
r2SCAN-3c minima, not compared to literature); one conformer each; conjugate acids of N3-, NCO-, NO2-, SCN- are the isomers with H on the named atom, not the lowest isomers;
delocalised anions have charge on several atoms (list in the table); no T1 diagnostics, no canonical CCSD(T) check of DLPNO; halogens have only n = 2 cations and no second anion;
site for cations = atom carrying the new proton (bridged C2H3+/C2H5+: atom index 1, symmetry-equivalent partner exists); species list written down after the run started
(fixed in `gen/make_inputs_p9.py` before it). Human review pending.

## Limits

- Hold-out = 20 TS / 14 reactions / 7 groups (6 effective group values), one geometry each, gas phase, r2SCAN-3c geometries;
  no cations, no Br/I entries of the CSR training sets, no FPT3/ion-pair falsifier set (geometries missing).
- T2's s and T3's gauge anchor use the in-sample data; T4 uses G21EA EAs that also define APA7 and is applied from one
  hydride per element to every O/N/C/S anion (alkoxide, carboxylate, thiolate untested).
- Atomic references: CCSD(T) except I (r2SCAN/QZ); H EA quoted from memory; hybrid valence states not available (Q0).
- Not run: react MD, FD gradients (CSR has no own gradient; unchanged code path), GPU.

## Consequence for Q2b

The charge-state energy of a monatomic ion is closed by the atom; for a polyatomic group the missing piece is the model's
own atom-in-molecule transition, i.e. the EEQ self-energy of the centre in its valence state (charge partly on the H atoms).
An element x valence-state closure computed from the model itself (as T4, but from model hydrides with ATOMIC valence-state
references instead of molecular EAs) is the design-rule-compatible candidate for the diagonal of Q2b. The EVB coupling
must then carry the TS (finding 4): the diagonal offsets alone leave the intrinsic error at 22-40.
