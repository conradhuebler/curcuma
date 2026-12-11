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

## F1.5 E_Z(q) under the clarified rule (Dec 9, 2026)

Question: does an element function of the site atom's Phase-2 charge q (allowed under option A: per atom and per element pair) remove the PA-error spread of
F1.4? AI-generated, machine-run, not reviewed. Data: the 64 species of `f14_species_table.json`, no ORCA, no new energies; missing descriptors (A_ii, neighbour
bond orders) from one `-sp` per ion (b2, `release_m`). Target: PA error (curcuma - DLPNO) within one role; each role fitted separately (role constant absorbed).
Models fixed in advance: M0 constant per element; M5 per element c0 + a q + b q^2 (elements with >= 4 species per role: C, N, O, S, P in both roles; halogens keep a
constant); M5h constant per (element, hybridisation class); M6 = M5 + pair constant (site element, neighbour with the largest bond order = 1 + topological pibo; tie
-> larger Z, rule set before the run; pair only if >= 2 species share it); M7 = M6 + global CN slope. Leave-one-species-out (LOO) per role; a species whose
feature row is outside the row space of the training rows is 'not predictable'. Criterion (fixed): LOO MAD <= 15 and spread <= 15 for every element, for M5,
M5h or M6 in either variant. Spread = max - min of the residuals per element.

| variant / role | model | params (rank) / n | not predictable | LOO n | LOO MAD | LOO max | in-sample MAD | max spread in-sample / LOO (C N O P S) |
|---|---|---|---|---|---|---|---|---|
| b2 anion | M0 | 9 / 35 | 4 (halides) | 31 | **28.5** | 100.7 | 21.3 | 149 / 174 (C) |
| b2 anion | M5 | 19 / 35 | 4 | 31 | 90.4 | 560 | 15.4 | 119 (C) / 618 (P) |
| b2 anion | M5h | 22 / 35 | 4 | 31 | 115.1 | 882 | 11.4 | 66 (C) / 932 (O) |
| b2 anion | M6 | 24 / 35 | 6 (+SH-, PH2-) | 29 | 90.3 | 442 | 11.1 | 77 (C) / 884 (N) |
| b2 anion | M7 | 25 / 35 | 6 | 29 | 103.5 | 631 | 10.2 | 68 / 1263 |
| b2 cation | M0 | 8 / 29 | 0 | 29 | **24.6** | 67.5 | 17.9 | 95 (C) / 118 (C) |
| b2 cation | M5 | 18 / 29 | 0 | 29 | 71.0 | 709 | 9.7 | 77 (O) / 813 (O) |
| b2 cation | M5h | 21 / 29 | 4 (C) | 25 | 140.9 | 1417 | 6.0 | 77 / 980 |
| b2 cation | M6 | 23 / 29 | 10 | 19 | 595 | 5036 | 7.8 | 50 / 10072 |
| b2 + CSR anion | M0 / M5 / M5h / M6 | 9 / 19 / 22 / 24 | 4 / 4 / 4 / 6 | 31-29 | **33.7** / 72.6 / 89.7 / 95.1 | 94-918 | 25.1 / 14.3 / 9.6 / 10.5 | M5: 122 / 618 |
| b2 + CSR cation | M0 / M5 / M5h / M6 | 8 / 18 / 21 / 23 | 0 / 0 / 4 / 10 | 29-19 | **21.5** / 71.3 / 144 / 597 | 68-5036 | 15.5 / 9.7 / 6.0 / 7.9 | M5: 78 / 817 |

**Verdict: refuted.** No M5/M5h/M6 run meets the criterion; the best of them is M5 at LOO MAD 71.0 (b2 cations, n = 29) or 72.6 (b2 + CSR anions, n = 31), with
in-element LOO spreads of 300-800. Every q model predicts worse than the element constant M0 (LOO MAD 21.5-33.7), which fails the criterion itself (LOO spreads up to 174; below 15 only for P cations with CSR, 5.8).
The in-sample numbers look good (MAD 6-15, P and S cation spreads 0.0-3.2) because the models are saturated: M5 has 3 parameters per element against 4-7 species,
i.e. more than n/2 for every cation element and for S anions; M5h/M6/M7 exceed n/2 for every element of both roles except P anions under M5h (counts in the JSON, `npar`). M6 pair constants
exist only for X-C (C-C, N-C, O-C, P-C, S-C; 13 anion and 12 cation pairs have n < 2), so a species with an X-H or X-N/X-O neighbour has no fitted pair and, when the
remaining species of its element all share X-C, its constant is not determined (10 cations, 2 anions not predictable under M6/M7).
Controls: (a) permutation of q within each element (1000 permutations): the LOO gain M0 -> M5 is negative (-39 to -63 kcal/mol, n = 23-31) and not better than
permuted assignments (p = 0.13-0.68): q carries no out-of-sample information beyond the element. (b) Leave-one-element-out, role constant + global a q + b q^2:
per-element MAD 10.3-15.8 for N, P and S cations (n = 4-5, spreads 4-41), 23.6-48.6 for C and O cations, 14.8-54.9 for the anion elements (spreads 47-239). (c) M5 with the Phase-1 charge:
LOO MAD 49.4-109.6; with the hardness term 1/2 A_ii q^2: 93-1053 (n = 29-31); neither helps.
Coefficients (M5, kcal/mol per e and per e^2, all species of the element): signs of the quadratic term differ between elements and between roles of the same
element (anions C -858, N +96, O -793, P +1385, S -50; cations C +360, N -98, O -297, P -51953, S +2033), against J/2 = 1/2 (IE - EA) of the atom table (C 115, N 170,
O 140, P 113, S 95 kcal/mol/e^2), positive for every element; not a charge-state energy. The q span within an element is small (P cations 0.065-0.087 e, C anions
-0.40 ... -0.09 e) against error ranges of 28-149 kcal/mol, so any slope that fits is 10^3-10^4 kcal/mol/e. No gradient work: the adjoint EEQ solve (dq/dx) is not
needed for a model that does not pass.
Counter-questions: would more species change it? The permutation test says the q assignment is not better than chance at n = 23-31 per role; a pass would need a
descriptor that is not a function of q alone. Is the site the right atom? For delocalised anions (HCOO-, N3-, NCO-, NO2-, SCN-, CH2CN-, CH3COCH2-) the charge
sits on several atoms (list in the table); a sum over those atoms is a group quantity and would violate the rule. Refuted only for these descriptors (q2, q1,
1/2 A_ii q^2, CN, first-shell pair); the element constant M0 remains the best predictor tested, at 21.5-33.7 LOO MAD.
Limits: as F1.4; DLPNO error and the missing ZPE are part of the target; bond order = topological 1 + pibo (no continuous rev bond order printed by `-sp`); A_ii of
the nine ions above 10 atoms reconstructed from gameeq (site atom moved to position 0) and a per-element fit of alpeeq = (alpha + ff qa)^2 (fit residual <= 3e-7,
A_ii identity on the small ions 1.1e-6 Eh). Script `test_cases/revgfnff_q2b_evb/f15_ez_function.py`, results `f15_ez_function.json`, descriptor cache
`f15_descriptors.json`. Human review pending.

## F1.6 reference charges (Dec 9, 2026)

AI-generated (🤖), machine-run (⚙️), no human review. Data and description only; no model fit, no interpretation beyond reading the numbers.
Question behind it: does the real electron distribution at the charge-carrying atom vary strongly between the species of one element
while the curcuma Phase-2 charge hardly varies (P cations q2 = 0.065-0.087)?

- **Species and geometries**: the 64 ions of `test_cases/revgfnff_q2b_evb/f14_species_table.json` (anion A-, protonated cation BH+, the charged species, not the neutral);
  geometry = r2SCAN-3c Opt+Freq minimum of the table's `ion_job` (`A9b_*` for the 9 re-optimised ones). Gas phase, one conformer each, no solvent.
- **Level 1** (n = 64, 64 ok, 0 non-converged SCF): ORCA 6.1.0 single point PBE0/def2-TZVPD (diffuse functions for the anions; I with the def2-ECP, 28 core electrons),
  TightSCF, conventional integrals, `%maxcore` 2500 x 8 under `MemoryMax=24G`. **Level 2** (n = 64, 64 ok; planned for the 12 largest errors only, run for all 64 because
  the cost was about 1 min in total): wB97X-V/def2-TZVPD, same schemes. **Level 3** (no new calculation, n = 60; the four halide atoms had no Hirshfeld output): Hirshfeld of the r2SCAN-3c Opt+Freq job itself.
- **Schemes in every Level-1/2 run** (n = 64 each, from the ORCA output): Hirshfeld (`Print[P_Hirshfeld]`), CHELPG (`%chelpg grid 0.3 rmax 3.0`, total charge constrained, rmax raised from the default 2.8 A for the ions),
  MBIS (`! MBIS`, ORCA 6.1 keyword; 100-129 iterations for 9 anions, all converged), Loewdin, Mulliken, Mayer (QA, valences, bond orders > 0.1), IAO.
  IAO: the `%loc` block of the main run uses the range "1 to N" and drops the core orbital (printed charges summed to +3 for NH4+), so IAO charges come from a separate `orca_loc` run on `inp.gbw` with the full
  occupied range (`omin 0`, LocMet 3 = IAO-IBO; sum of charges = total charge to 2e-6 for all 60 polyatomic ions). The four halide atoms get the ion charge by construction (no `orca_loc` run, 4 of 64).
- **Failures**: none (no job failed, no SCF unconverged, no missing scheme apart from the four IAO atoms above). Charge sums vs total charge: CHELPG, Loewdin, Mulliken, IAO <= 3e-6; Hirshfeld and MBIS <= 0.0058 (F-, grid integration).
- **Level dependence**: |q(PBE0) - q(wB97X-V)| at the site atom, median / max over 64: Hirshfeld 0.005/0.022, CHELPG 0.008/0.066, MBIS 0.009/0.045, Loewdin 0.006/0.018, Mulliken 0.020/0.140, IAO 0.009/0.054. Hirshfeld r2SCAN-3c vs PBE0 (n = 60): median 0.004, max 0.051 (NH2-).
- **Not tested / limits**: gas phase, one conformer per ion, geometries from r2SCAN-3c not from the PBE0 level, no basis-set series (TZVPD only, not TZVPPD or ma-def2-TZVP; no test whether the charges move), no multireference check of the delocalised anions,
  halogen cations n = 2 (no correlation), halide anions are atoms (charge = -1 by construction in every scheme except Hirshfeld/MBIS integration noise).
  The schemes are not observables and differ systematically: Hirshfeld gives small charges (NH4+ nitrogen +0.07), Loewdin and Mulliken depend on the basis, CHELPG is poorly determined for buried atoms
  (C anions down to -1.55, a known weakness of potential-fitted charges), MBIS and IAO give large formal-like charges (NH4+ nitrogen -0.88 / -0.70 at PBE0, -0.865 / -0.677 at wB97X-V; the earlier -0.89 / -0.68 mixed the two levels, corrected Dec 11). No scheme is taken as the truth here.
- **Files**: `_q0_orca/gen/make_inputs_p10.py`, `_q0_orca/parse_charges_p10.py` (own parser, `jobs/C10_*`, `jobs/D10_*`, `charges_p10.json` each), `manifest_before_p10.json`, `Q0_P10.md`, `f16_describe.out`; `test_cases/revgfnff_q2b_evb/f16_collect.py` -> `f16_ref_charges.json`
  (per species and scheme: all atom charges, site charge, family sum (all atoms of the site element), group sum (site plus atoms with |q2| > 0.2 in curcuma), Mayer data; curcuma q1/q2 alongside).

Description (PBE0/def2-TZVPD, site atom of the table; range = min..max (sample sd), n species; Pearson/Spearman between curcuma q and reference q within element and role; n = 4-7, so a coefficient of +-1.00 at n = 4 is not informative; F, Cl, Br cations (n = 2) and halide anions (n = 1) omitted, in the JSON):

Hirshfeld

| el | role | n | ref min..max (sd) | curcuma q2 min..max (sd) | q1 min..max (sd) | Pearson/Spearman q2 | Pearson/Spearman q1 |
|---|---|---|---|---|---|---|---|
| C | anion | 7 | -0.61..-0.29 (0.12) | -0.40..-0.09 (0.11) | -0.44..-0.08 (0.13) | 0.53/0.64 | 0.51/0.54 |
| C | cation | 5 | -0.00..0.57 (0.23) | -0.16..0.64 (0.32) | -0.26..0.40 (0.25) | 0.92/0.70 | 0.91/0.70 |
| N | anion | 6 | -0.77..-0.46 (0.12) | -0.88..-0.50 (0.13) | -0.85..-0.45 (0.15) | 0.94/0.77 | 0.97/0.83 |
| N | cation | 5 | 0.02..0.07 (0.02) | -0.71..-0.20 (0.21) | -0.61..-0.08 (0.21) | -0.53/-0.40 | -0.51/-0.40 |
| O | anion | 7 | -0.88..-0.45 (0.16) | -0.95..-0.48 (0.15) | -0.92..-0.46 (0.16) | 0.89/0.89 | 0.92/0.93 |
| O | cation | 5 | -0.03..0.07 (0.04) | -0.64..-0.36 (0.11) | -0.54..-0.26 (0.11) | -0.66/-0.60 | -0.70/-0.70 |
| P | anion | 6 | -0.75..-0.46 (0.12) | -0.57..-0.27 (0.11) | -0.51..-0.23 (0.11) | 0.77/0.43 | 0.82/0.77 |
| P | cation | 4 | 0.42..0.55 (0.06) | 0.07..0.09 (0.01) | 0.08..0.09 (0.00) | -1.00/-1.00 | -0.08/-0.40 |
| S | anion | 5 | -0.93..-0.48 (0.19) | -0.94..-0.48 (0.19) | -0.88..-0.43 (0.18) | 0.90/1.00 | 0.89/0.90 |
| S | cation | 4 | 0.36..0.48 (0.05) | 0.10..0.32 (0.10) | 0.09..0.28 (0.09) | 0.43/0.80 | 0.29/0.80 |

MBIS

| el | role | n | ref min..max (sd) | curcuma q2 min..max (sd) | q1 min..max (sd) | Pearson/Spearman q2 | Pearson/Spearman q1 |
|---|---|---|---|---|---|---|---|
| C | anion | 7 | -1.64..-0.51 (0.37) | -0.40..-0.09 (0.11) | -0.44..-0.08 (0.13) | -0.37/-0.43 | -0.56/-0.64 |
| C | cation | 5 | -0.80..0.66 (0.59) | -0.16..0.64 (0.32) | -0.26..0.40 (0.25) | 0.85/0.90 | 0.96/0.90 |
| N | anion | 6 | -1.50..-0.83 (0.24) | -0.88..-0.50 (0.13) | -0.85..-0.45 (0.15) | 0.87/0.77 | 0.93/0.89 |
| N | cation | 5 | -0.88..-0.12 (0.30) | -0.71..-0.20 (0.21) | -0.61..-0.08 (0.21) | 0.99/1.00 | 0.97/1.00 |
| O | anion | 7 | -1.11..-0.53 (0.18) | -0.95..-0.48 (0.15) | -0.92..-0.46 (0.16) | 0.92/0.86 | 0.88/0.79 |
| O | cation | 5 | -0.79..-0.28 (0.19) | -0.64..-0.36 (0.11) | -0.54..-0.26 (0.11) | 0.98/1.00 | 0.91/0.90 |
| P | anion | 6 | -0.99..-0.64 (0.13) | -0.57..-0.27 (0.11) | -0.51..-0.23 (0.11) | 0.76/0.26 | 0.80/0.60 |
| P | cation | 4 | 0.54..0.95 (0.18) | 0.07..0.09 (0.01) | 0.08..0.09 (0.00) | 1.00/1.00 | 0.23/0.40 |
| S | anion | 5 | -1.19..-0.60 (0.23) | -0.94..-0.48 (0.19) | -0.88..-0.43 (0.18) | 0.91/1.00 | 0.90/0.90 |
| S | cation | 4 | 0.26..0.40 (0.07) | 0.10..0.32 (0.10) | 0.09..0.28 (0.09) | 0.17/0.20 | 0.32/0.20 |

IAO

| el | role | n | ref min..max (sd) | curcuma q2 min..max (sd) | q1 min..max (sd) | Pearson/Spearman q2 | Pearson/Spearman q1 |
|---|---|---|---|---|---|---|---|
| C | anion | 7 | -1.26..-0.48 (0.26) | -0.40..-0.09 (0.11) | -0.44..-0.08 (0.13) | -0.36/-0.25 | -0.53/-0.46 |
| C | cation | 5 | -0.90..0.53 (0.56) | -0.16..0.64 (0.32) | -0.26..0.40 (0.25) | 0.86/0.90 | 0.97/0.90 |
| N | anion | 6 | -1.40..-0.65 (0.29) | -0.88..-0.50 (0.13) | -0.85..-0.45 (0.15) | 0.83/0.54 | 0.92/0.71 |
| N | cation | 5 | -0.70..-0.12 (0.24) | -0.71..-0.20 (0.21) | -0.61..-0.08 (0.21) | 1.00/1.00 | 0.97/1.00 |
| O | anion | 7 | -1.33..-0.57 (0.25) | -0.95..-0.48 (0.15) | -0.92..-0.46 (0.16) | 0.98/0.79 | 0.99/0.86 |
| O | cation | 5 | -0.58..-0.30 (0.11) | -0.64..-0.36 (0.11) | -0.54..-0.26 (0.11) | 0.97/0.90 | 0.92/0.70 |
| P | anion | 6 | -0.85..-0.37 (0.19) | -0.57..-0.27 (0.11) | -0.51..-0.23 (0.11) | 0.82/0.26 | 0.86/0.60 |
| P | cation | 4 | 0.54..1.10 (0.24) | 0.07..0.09 (0.01) | 0.08..0.09 (0.00) | 1.00/1.00 | 0.24/0.40 |
| S | anion | 5 | -1.05..-0.41 (0.27) | -0.94..-0.48 (0.19) | -0.88..-0.43 (0.18) | 0.92/1.00 | 0.91/0.90 |
| S | cation | 4 | 0.32..0.59 (0.12) | 0.10..0.32 (0.10) | 0.09..0.28 (0.09) | -0.09/-0.40 | 0.07/-0.40 |

Loewdin, Mulliken and CHELPG tables for the same grouping and the wB97X-V level: `_q0_orca/f16_describe.out`. Reading of the numbers only: for the P cations the Hirshfeld range is 0.42..0.55 (sd 0.06), MBIS 0.54..0.95, IAO 0.54..1.10, against
curcuma q2 0.07..0.09 (sd 0.01); the sign of the correlation between q2 and the reference differs between schemes for several groups (N and O cations: Hirshfeld negative, MBIS and IAO positive), and the Hirshfeld range of N and O cations (0.02..0.07, -0.03..0.07) is
narrow while q2 spans -0.71..-0.20 and -0.64..-0.36.

## F1.7 do reference charges explain the PA error? (Dec 10, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Diagnostic only: no model is built, no parameter enters the code (design rule: per atom and per element pair).
Data: the 64 species (F1.4 errors b2 and b2 + CSR, F1.6 charges, F1.5 CN/hybridisation/pair); no curcuma or ORCA run. Hypotheses fixed by the operator before the run, one
slope per role, element constants per role: H1 x = q_ref of the site; H2 x = q_ref - q2 (model charge error at the site); H3 x = group sum of q_ref (site + atoms with |q2| > 0.2).
Reference sets: 6 schemes x 2 levels (PBE0, wB97X-V) = 12. **72 counted tests** = 12 sets x 3 forms x 2 variants; one test fits anions and cations separately and is scored on the
pooled LOO-MAD (n = 60 predictable; the four halide anions are singletons). Controls outside the 72: H4 (q1, q2), H3 with the group charge error, r2SCAN-3c Hirshfeld (all 'no').
Criterion (fixed): 'explained' = LOO-MAD <= 0.70 M0 AND permutation p < 0.05/72 = 6.9e-4 (2000 permutations of x within role and element) AND same slope sign in both roles AND
0.1 <= |b|/J_bar <= 10 (J_bar = species-weighted atomic IE - EA, 251 / 254 kcal/mol for anions / cations); 'partly' = LOO-MAD <= 0.85 M0 AND p < 0.05/72.
M0 (element constant) reproduces F1.5: b2 26.6 (anion 28.5, cation 24.6), b2 + CSR 27.8 (33.7, 21.5), n = 60 (31 + 29).

| rank | form | reference | variant | LOO-MAD (n) | / M0 | p (2000; 20000 post hoc) | b anion, kcal/mol/e (R^2 within, n) | b cation (R^2 within, n) | b/J_bar an, cat | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | H2 | CHELPG PBE0 | b2 + CSR | 23.0 (60) | 0.83 | 0.0005; 0.0003 | -129 (0.55, 31) | -21 (0.02, 29) | -0.51, -0.08 | partly |
| 2 | H2 | CHELPG wB97X-V | b2 + CSR | 23.2 (60) | 0.84 | 0.0010; 0.0004 | -122 (0.53, 31) | -20 (0.02, 29) | -0.49, -0.08 | no (p) |
| 3 | H1 | Loewdin PBE0 | b2 | 23.6 (60) | 0.89 | 0.0005; 0.0009 | +59 (0.13, 31) | -97 (0.36, 29) | +0.23, -0.38 | no |
| 4 | H1 | Loewdin wB97X-V | b2 | 23.6 (60) | 0.89 | 0.0005; 0.0008 | +59 (0.13, 31) | -96 (0.36, 29) | +0.24, -0.38 | no |
| 5-6 | H1 | Hirshfeld (both) | b2 | 24.3 (60) | 0.91 | 0.020-0.029 | +105..+107 (0.18) | -119..-120 (0.27) | +0.42, -0.47 | no |
| 7-8 | H2 | CHELPG (both) | b2 | 24.6-24.8 (60) | 0.93 | 0.020-0.031 | -101..-108 (0.46-0.49) | +1..+2 (0.00) | -0.4, +0.01 | no |
| 9-10 | H3 | Hirshfeld (both) | b2 | 24.9 (60) | 0.94 | 0.010-0.012 | +44..+45 (0.06) | -37 (0.21-0.22) | +0.17, -0.15 | no |

**Verdict: not explained; one test 'partly' under the fixed rule, and that pass is fragile.** 0 of 72 'explained', 1 'partly' (H2 CHELPG PBE0, b2 + CSR, LOO-MAD 23.0 vs 27.8).
Its wB97X-V twin has the same LOO ratio (0.84) and fails only on p = 2/2001 vs the limit (the Bonferroni line lies between 1/2001 and 2/2001; a declared post-hoc run with 20000
permutations gives 0.0003 and 0.0004 for the two, both below 6.9e-4, the verdict rule stays on the 2000-permutation p). Median LOO-MAD / M0 over the 72: 1.03 (H1), 1.03 (H2), 1.01 (H3).
p < 0.05 in 18 of 72 (3.6 expected by chance), p < 0.05/72 in 3; the tests are strongly correlated (the two DFT levels differ by <= 0.02 in LOO ratio), so the effective number is about 36 or less.
What the 'partly' signal is: **anions only** (anion LOO 22.8 vs M0 33.7 = 0.68, n = 31; cation 23.2 vs 21.5, worse, n = 29). Within every anion element the error falls with
dq = q_CHELPG - q2 (b2 + CSR: r = -0.89 C, -0.66 N, -0.61 O, -0.79 P, -0.67 S; n = 7, 6, 7, 6, 5); dropping any one anion leaves R^2 within 0.46-0.62 (slope -121..-147).
Physically it would mean: where the potential-fitted charge sits more on the site atom than the Phase-2 charge does (dq < 0 for 30 of 31 anions), curcuma makes the anion too stable
relative to its acid, by about 0.5 J_bar per e of charge error, the size of a hardness-times-charge-error energy. Against it: (a) a single scheme carries it, CHELPG, the scheme
least determined for buried atoms (C anions dq -0.43..-1.39 set the x range); (b) H2 anion slopes across schemes: 10/12 negative but r from -0.70/-0.74 (CHELPG) to -0.01/-0.15
(Hirshfeld) and +0.10/+0.15 (Loewdin); (c) b2 without CSR: 0.93, p 0.02; (d) no transfer to a new element (leave-one-element-out, role constant + slope: element-mean MAD 29.9 vs
29.4 role constant only for anions, 27.3 vs 26.8 for cations; F, Cl, Br, I enter here with n = 1-2).
(i) Scheme stability (within-element r, 12 sets each): cations have one sign in every scheme for H1 and H3 (12/12 negative, r -0.19..-0.60, n = 29), i.e. a scheme-independent
direction 'more positive site charge, more negative error'; it does not survive LOO in the pooled test (best Loewdin H1 b2: cation LOO 18.7 vs 24.6 = 0.76 read per role post hoc,
pooled 0.89 because the anion slope has the opposite sign). Anions under H1 and H3 split 6/12 (Hirshfeld, Loewdin positive; CHELPG, MBIS, Mulliken negative): a scheme artefact.
(iii) Descriptors the model has, pooled LOO-MAD (n), alone -> + b x of the best test (x selected as best of 72, so the gain is optimistic): element 26.6 -> 24.6 (b2), 27.8 -> 23.0
(CSR), n = 60; element + CN 24.3 -> 22.6, 24.5 -> 20.4 (n = 60); element x hybridisation 25.4 -> 22.7, 25.3 -> 22.5 (n = 57); element + pair 29.0 -> 31.0, 29.6 -> 27.9 (n = 54).
CN already removes part of the variance; the CHELPG charge error adds 2-4 kcal/mol to it.
Counter-questions: would a schema-independent electron distribution show up? Then H2 would have one sign and similar r in all schemes; it does not (Hirshfeld r ~ 0). Would more
species pass the criterion? The anion signal holds under drop-one, but the cation side is flat (R^2 within 0.02); a role-independent lever is not seen at n = 60.
Limits: charges are not observables; 64 species, 4-7 per element and role, halides 1-2; one conformer, gas phase, DLPNO error and missing ZPE in the target; slopes read as
kcal/mol per e against J in kcal/mol per e^2 (order-of-magnitude reading only); the group of H3 is defined by curcuma q2. Script `test_cases/revgfnff_q2b_evb/f17_ref_charge_explains.py`,
results `f17_ref_charge_explains.json`, printout `f17_ref_charge_explains.out`. Human review pending.

## F1.8 independent charge schemes (Dec 10, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Data and description only: no model, no parameter, no interpretation beyond reading the numbers.
Question: F1.7 found that the anion PA error (b2 + CSR) falls with dq = q_CHELPG - q2 at the site atom (r -0.89 C, -0.66 N, -0.61 O, -0.79 P, -0.67 S; n = 7, 6, 7, 6, 5) but not with Hirshfeld or Loewdin;
suspicion: a CHELPG artefact of buried atoms. Two differently built schemes were added on the same 64 species (r2SCAN-3c minima) and the same density (PBE0/def2-TZVPD, the F1.6 level-1 `gbw`; no new SCF).

- **Schemes** (n = 60 polyatomic ions each; the 4 halide atoms are one-centre cases, every scheme = ion charge by construction):
  `mk` Merz-Kollman ESP fit (shells 1.4/1.6/1.8/2.0 x vdW, Gaussian MK radii, Fibonacci-sphere points, 1 point/A^2, 312-787 points), `mk6` the same at 6 points/A^2 (1871-4832 points),
  `resp` RESP-like (mk6 points, hyperbolic restraint on non-H atoms a = 0.001, b = 0.1, one stage, no equivalence constraint, so not Bayly's two-stage RESP), all with total charge as the only constraint.
  Potentials by `orca_vpot` on own point sets (density container of the C10 job), fits in numpy (Lagrange constraint). `becke` Becke 1988 fuzzy cells (Bragg radii, H 0.35 A, 3 smoothing steps)
  on a 100 x 24 x 48 product grid per atom, density rebuilt from the `gbw` (`orca_2json`: Gaussian AOs, MO coefficients) in numpy. Charges are not observables.
- **Controls (all n = 60)**: (1) own CHELPG (ORCA lattice 0.3 A, rmax 3.0, ORCA radii read from its point sets) with `orca_vpot` potentials vs ORCA's CHELPG charges: max |dq| 0.0047 (Me2P-), median 5e-7 (limit 0.01 met);
  the same fit on ORCA's own points and potentials: max 5e-7 (fit code exact). My point sets equal ORCA's except 197 of ~4 x 10^5 points (141 of them at the rmax boundary, 56 in 25 species elsewhere; I radius only bounded to 2.30-2.34 A, P and S radii read from minimum distances).
  (2) Becke: electron count vs ORCA max 4.7e-6, MO orthonormality C^T S C (S on the Becke grid) max deviation 1.2e-6, sum of charges = ion charge to 4.7e-6; grid-converged on N3- and NH4+ (150 x 32 x 64 changes nothing).
  The first run failed this control (40 of 60 above 1e-3, up to 1.5e-2): the sign of the two f(+-3) real harmonics differed from ORCA's; fixed by the orthonormality test itself, all 60 rerun, no result of the failed run used.
  (3) F1.7 numbers reproduced from this pipeline's inputs: CHELPG r = -0.89, -0.66, -0.61, -0.79, -0.67 (the table below).
- **Not available / not done**: QTAIM/Bader: `Multiwfn`, `critic2`, `bader` not installed, nothing installed (would need a network source); Becke is a different partition, not QTAIM. No Hirshfeld-I/stockholder run (MBIS exists), no basis-set series, no other density level than PBE0/def2-TZVPD.
- **Failures**: none; no scheme missing (ECP iodine appears only as I-, a single atom).

Description (PBE0/def2-TZVPD site atom; range min..max (sd); Pearson/Spearman within element and role, n = 4-7, halide anions and F, Cl, Br cations omitted (n <= 2)):

| el | role | n | mk range (sd) | r mk vs CHELPG / Hirshfeld / MBIS / IAO / q2 | becke range (sd) | r becke vs CHELPG / Hirshfeld / MBIS / IAO / q2 |
|---|---|---|---|---|---|---|
| C | anion | 7 | -1.52..-0.55 (0.35) | 0.99 / -0.18 / 0.84 / 0.63 / -0.09 | -0.69..-0.36 (0.12) | -0.28 / 0.97 / 0.01 / 0.33 / 0.31 |
| C | cation | 5 | -0.67..0.53 (0.49) | 1.00 / 0.86 / 0.99 / 0.99 / 0.79 | -0.12..0.30 (0.20) | 0.94 / 0.92 / 0.96 / 0.93 / 0.76 |
| N | anion | 6 | -1.37..-0.89 (0.19) | 0.99 / 0.58 / 0.72 / 0.76 / 0.35 | -0.75..-0.38 (0.13) | 0.73 / 0.94 / 0.81 / 0.88 / 0.81 |
| N | cation | 5 | -0.82..-0.08 (0.31) | 0.99 / -0.51 / 0.95 / 0.95 / 0.98 | 0.11..0.17 (0.02) | -0.61 / -0.46 / -0.59 / -0.49 / -0.49 |
| O | anion | 7 | -1.19..-0.44 (0.24) | 1.00 / 0.74 / 0.97 / 0.85 / 0.87 | -0.87..-0.34 (0.22) | 0.59 / 0.97 / 0.70 / 0.85 / 0.77 |
| O | cation | 5 | -0.43..-0.20 (0.10) | 1.00 / -0.42 / 0.87 / 0.85 / 0.89 | 0.18..0.24 (0.02) | -0.61 / 0.88 / -0.87 / -0.92 / -0.88 |
| P | anion | 6 | -1.08..-0.75 (0.12) | 0.99 / 0.79 / 0.79 / 0.74 / 0.23 | -0.97..-0.62 (0.13) | 0.85 / 0.49 / 0.43 / 0.39 / -0.13 |
| P | cation | 4 | 0.17..0.63 (0.20) | 1.00 / -0.99 / 1.00 / 1.00 / 1.00 | -0.27..0.43 (0.30) | -1.00 / 0.99 / -1.00 / -1.00 / -1.00 |
| S | anion | 5 | -1.07..-0.63 (0.19) | 1.00 / 0.99 / 0.97 / 0.98 / 0.83 | -1.05..-0.66 (0.17) | 0.94 / 0.89 / 0.85 / 0.86 / 0.59 |
| S | cation | 4 | 0.28..0.42 (0.07) | 1.00 / 0.67 / -0.10 / -0.34 / 0.93 | -0.12..0.38 (0.20) | 0.71 / 0.98 / -0.72 / -0.87 / 0.56 |

`mk6` and `resp` give the same ranges and correlations to within 0.02 (mk vs mk6 site charge: median 0.002, max 0.075; resp vs mk6: median 0.002, max 0.076); mk vs ORCA CHELPG site charge: median 0.010, max 0.148 (n = 60).
Becke vs Hirshfeld site charge: median |dq| 0.13, max 0.69; vs MBIS 0.36 / 1.21; vs IAO 0.31 / 1.36; vs CHELPG 0.27 / 1.02.

F1.7 quantity, anions only, r(err b2 + CSR, dq) with dq = q_scheme(site) - q2(site), within element (n = 7, 6, 7, 6, 5):

| el | CHELPG (ORCA) | Hirshfeld | MBIS | IAO | Loewdin | mk | mk6 | resp | becke |
|---|---|---|---|---|---|---|---|---|---|
| C | -0.89 | 0.32 | -0.63 | -0.39 | 0.55 | -0.86 | -0.87 | -0.87 | 0.20 |
| N | -0.66 | -0.84 | 0.21 | 0.20 | -0.84 | -0.71 | -0.72 | -0.71 | -0.64 |
| O | -0.61 | 0.21 | -0.69 | 0.21 | 0.37 | -0.68 | -0.68 | -0.68 | 0.31 |
| P | -0.79 | -0.54 | -0.50 | 0.04 | 0.38 | -0.81 | -0.80 | -0.80 | -0.80 |
| S | -0.67 | -0.72 | -0.55 | -0.24 | 0.20 | -0.73 | -0.73 | -0.73 | -0.79 |

Reading of the numbers only: the three ESP-fit variants (mk, mk6, resp), built on own point sets with different geometry (shells instead of a lattice), give C-anion site charges down to -1.52 (CHELPG: down to -1.55, F1.6) and the same signs and magnitudes of r with the error in all five elements (-0.68..-0.87), i.e. the F1.7 signal is not specific to the CHELPG lattice but shared by the potential-fitted charges.
The non-fitted Becke charges have small C-anion charges (-0.69..-0.36, r with Hirshfeld 0.97) and r with the error +0.20 (C), +0.31 (O), but -0.64 (N), -0.80 (P), -0.79 (S); Hirshfeld, MBIS, IAO and Loewdin keep the mixed signs of F1.7.
Counts: 5 elements x 9 schemes, n = 5-7 each, so every coefficient carries a sampling range of about +-0.3; no test for significance was run here (the F1.7 criterion was not applied to the new schemes).
Limits: one density level (PBE0/def2-TZVPD), one conformer, gas phase; ESP charges of buried atoms are poorly determined by construction (CH3- carbon -1.52 in mk, CHELPG -1.55, Becke -0.69); the two ESP point-set generators
differ from the originals in details (MK Fibonacci spiral instead of Gaussian's point placement; CHELPG boundary points); no human review. Files: `_q0_orca/f18_lib.py`, `_q0_orca/f18_run.py` (per species `f18/<job>/charges_f18.json`),
`test_cases/revgfnff_q2b_evb/f18_collect.py` -> `f18_ref_charges2.json` (structure of `f16_ref_charges.json`, schemes `chelpg_own`, `mk`, `mk6`, `resp`, `becke`), printout `_q0_orca/f18_describe.out`.

## F1.9 ESP charges and the PA error (Dec 10, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Diagnostic only, offline (F1.4 errors, F1.6/F1.8 charges at PBE0/def2-TZVPD); no model, no parameter.
Hypothesis H2 and criterion fixed by the operator before the run: err = c(element) + b dq, dq = q_scheme(site) - q2(site), one slope per role; schemes mk, mk6, resp, chelpg_own (replicate),
becke (counter-check), CHELPG ORCA (F1.7 reference) x variants b2, b2 + CSR = **12 tests**. Primary role anions (n = 35, 31 predictable; the four halides are singletons); cations reported only.
LOO within element vs M0, permutation of dq within element (2000; declared control run 20000), Bonferroni 0.05/12 = 0.0042. Per test: (a) LOO-MAD <= 0.85 M0, (b) p(2000) < 0.0042,
(c) b < 0 and 0.3 <= |b|/J_bar <= 1.0 (J_bar = 251 kcal/mol, window 75..251; the alternative reading 100..400 changes (c) only for becke b2 + CSR, b -79, which fails (a) and (b) anyway). 'Confirmed' if >= 2 of mk/mk6/resp pass in a variant.

| scheme | variant | LOO-MAD (n) | M0 | / M0 | p 2000 | p 20000 | b, kcal/mol/e | b/J_bar | R^2 within (n) | (a)(b)(c) |
|---|---|---|---|---|---|---|---|---|---|---|
| mk | b2 | 23.0 (31) | 28.5 | 0.81 | 0.0025 | 0.0020 | -110 | -0.44 | 0.49 (35) | yes yes yes |
| mk6 | b2 | 23.0 (31) | 28.5 | 0.81 | 0.0010 | 0.0018 | -110 | -0.44 | 0.50 (35) | yes yes yes |
| resp | b2 | 23.1 (31) | 28.5 | 0.81 | 0.0035 | 0.0020 | -111 | -0.44 | 0.49 (35) | yes yes yes |
| chelpg_own | b2 | 22.8 (31) | 28.5 | 0.80 | 0.0030 | 0.0014 | -108 | -0.43 | 0.49 (35) | yes yes yes |
| becke | b2 | 29.0 (31) | 28.5 | 1.02 | 0.30 | 0.30 | -29 | -0.11 | 0.01 (35) | no no no |
| CHELPG ORCA | b2 | 22.8 (31) | 28.5 | 0.80 | 0.0015 | 0.0020 | -108 | -0.43 | 0.49 (35) | yes yes yes |
| mk | b2 + CSR | 23.1 (31) | 33.7 | 0.69 | 0.0005 | 0.0003 | -134 | -0.53 | 0.56 (35) | yes yes yes |
| mk6 | b2 + CSR | 22.9 (31) | 33.7 | 0.68 | 0.0005 | 0.0002 | -134 | -0.53 | 0.57 (35) | yes yes yes |
| resp | b2 + CSR | 23.1 (31) | 33.7 | 0.69 | 0.0005 | 0.0002 | -134 | -0.53 | 0.56 (35) | yes yes yes |
| chelpg_own | b2 + CSR | 22.8 (31) | 33.7 | 0.68 | 0.0010 | 0.0002 | -129 | -0.51 | 0.55 (35) | yes yes yes |
| becke | b2 + CSR | 33.8 (31) | 33.7 | 1.00 | 0.18 | 0.17 | -79 | -0.31 | 0.08 (35) | no no yes |
| CHELPG ORCA | b2 + CSR | 22.8 (31) | 33.7 | 0.68 | 0.0010 | 0.0001 | -129 | -0.51 | 0.55 (35) | yes yes yes |

**Verdict under the fixed rule: 'confirmed' for anions in both variants** (mk, mk6, resp all pass; Becke fails). The rule is looser than F1.7 (anion-only statistic and 12 instead of 72 tests; this is
why b2 now passes where F1.7 pooled with the flat cations gave p 0.02). **What the confirmation is worth:** within element the anion dq of mk, mk6, resp, chelpg_own and CHELPG correlate
at r >= 0.99 (n = 35), Becke at 0.29; Li-Ji effective number of tests = 2 schemes (ESP block, Becke) x 2 variants (error variants r 0.92 within element) = **4, not 12**. The "independently built"
ESP fits are therefore one measurement, not three replicates: they rule out the CHELPG lattice as the cause (F1.8), not a property shared by every ESP fit (poorly determined charges of buried
atoms). The hypothesis itself was selected as the best of 72 tests in F1.7 on the same 64 species, so this is a re-test on the same data, not an independent hold-out.
- **Cations** (n = 29): no scheme helps (LOO/M0 1.06-1.09 for the ESP fits, p >= 0.47; Becke b2 0.93, p 0.03); the effect is anion-only.
- **Without carbanions** (n = 28, 24 predictable): b2 + CSR still passes (mk/mk6/resp LOO/M0 0.77-0.78, p 0.0010-0.0015, b -170..-172, R^2 within 0.49-0.50); b2 fails (0.87, p 0.010). The C anions
  sharpen the fit but do not carry it alone in the CSR variant.
- **(i) New element** (leave-one-element-out, mk6 b2 + CSR, role constant + slope vs role constant): element-mean MAD 30.1 vs 29.4 (n = 9 elements, 1-7 species): **no transfer**; the slope works only
  inside an element whose constant is known.
- **(ii) mk group sum** (site + atoms |q2| > 0.2, dq_group = Q_mk - Q2): b2 LOO/M0 0.74 (p 0.0005, b -62, R^2 within 0.47), b2 + CSR 0.76 (p 0.0020, b -72, 0.50), n = 31; within-element r(site dq, group dq)
  = 0.61. The group form is about as good as the site form (slightly better for b2, worse for CSR); post hoc, not counted.
- **(iii) Size**: b2 + CSR mk, b dq spans 127 kcal/mol within elements, sd 25.6 against sd 34.2 of the within-element error (n = 35 incl. 4 halides at zero), in-sample R^2 within 0.56; LOO leaves 23 kcal/mol.
  Slope -134 kcal/mol/e = 0.53 J_bar. Sign: dq < 0 (ESP site charge more negative than q2) in nearly all anions (median |dq_mk| 0.38), larger |dq| -> more positive error -> anion too stable
  relative to its acid. Compatibility with an environment-Coulomb reading: in the gas-phase PA there is no environment; an ESP charge describes the potential outside the ion, so a slope of
  ~0.5 J per e means "the model anion's charge sits too far from the site / too delocalised, and its self-energy (J q^2/2-type) is correspondingly too low". It is not a test of a model-environment
  Coulomb energy; that reading needs an embedded (water, counter-ion) reference which is not in the data.
- **(iv) Largest anion residuals** (|M0 LOO residual|, b2 + CSR, kcal/mol; q2, dq mk / CHELPG / Becke): PH2- -94 (-0.57; -0.43/-0.43/-0.20), HCC- -91 (-0.40; -0.51/-0.48/-0.21), (CH3)2N- +82
  (-0.50; -0.67/-0.63/+0.03), NH2- -72 (-0.88; -0.38/-0.39/+0.13), CN- -65 (-0.13; -0.42/-0.43/-0.46), (CH3)2P- +60 (-0.27; -0.72/-0.74/-0.70), CH3COCH2- +57 (-0.09; -1.15/-1.27/-0.27).
  b (dq - element mean of dq) with b = -134 has the sign of the residual in all 7, but covers it only partly: -17/-94, -65/-91, +30/+82, -9/-72, -76/-65, +21/+60, +21/+57 (predicted/residual);
  PH2- and NH2- stay largely unexplained. CH3COCH2- (dq -1.15) is only 0.16 below the C-anion mean dq, so the large raw |dq| of carbanions enters through the element constant, not the slope.

If taken at face value, the affected model element is the Phase-2 site charge q2 of anions: q2 smaller in magnitude at the site than the charge that reproduces the outside potential, i.e. too much
charge spread onto neighbours/H atoms; a hint at missing site multipoles/polarisation or a too weak self-energy (hardness) of the anion centre. Nothing built.
Counter-questions: would a density-partition scheme show the same? No: Becke (r 0.29 with ESP) fails, Hirshfeld/MBIS/IAO had mixed signs (F1.7, F1.8). Would it transfer to a new element? No (i).
Would it survive a new species set? Not tested; this is the data the hypothesis came from. Limits: n = 31 predictable anions, 4-7 per element; one density level, one conformer, gas phase;
DLPNO target without ZPE; slope read as kcal/mol per e against J in kcal/mol per e^2 (order of magnitude only); charges are not observables. Script `test_cases/revgfnff_q2b_evb/f19_esp_charge_error.py`,
results `f19_esp_charge_error.json`, printout `f19_esp_charge_error.out` (seeds 20261210/20261211). Human review pending.

## F1.10 (Dec 10, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Task: [Fable review ESP](REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md) section 5, stages A and A' (released); B and C not run.
Hypotheses, criteria and the reading of the results were fixed in the task; primary variant b2, primary role anions (n = 35, 31 predictable), LOO within element,
20000 permutations, 4 counted tests, Bonferroni 0.0125 (A4: 0.00625). F1.9 reproduced (mk6 b2: LOO 23.0, M0 28.5, b -110).

| test | x | n (LOO) | LOO-MAD | reference | ratio | p | verdict |
|---|---|---|---|---|---|---|---|
| A1 H_conf | Mnd = c + s n_heavy + b dq_mk6, perm. of dq in (element, n_heavy) cells | 35 (31) | 21.0 | Mn 25.7 (M0 28.5) | 0.82 | 0.0017 | pass |
| A2 H_dip | x_dip = (mu_DFT - mu_q2) . u, e*A | 35 (31) | 31.1 | M0 28.5 | 1.09 | 0.98 | fail |
| A3 H_esp | RRMS of the q2 potential on the CHELPG grid | 35 (31) | 30.7 | M0 28.5 | 1.08 | 0.91 | fail |
| A4 H_hard | eta_mol = 1/(1^T A^-1 1) (better of eta_mol, f_site) | 35 (31) | 25.5 | M0 28.5 | 0.89 | 0.0025 | fail (ratio) |

- **Reading fixed in advance: "A1 passes, A2 and A3 fail: the signal hangs on the ESP single-atom charges; record as artefact, no stage C"**; A4 fails, so no hardness candidate; stage B is not indicated by the pre-set reading.
- A1 robustness (post hoc): without carbanions 0.90, p 0.015 (n = 28) and without the 7 delocalised anions 0.73, p 0.017 (n = 28) both fail; b2 + CSR passes (0.60, p 4e-4, n = 35); cations 1.04, p 0.46 (n = 29). n_heavy alone helps (Mn/M0 0.90 anions, 0.79 cations).
- A5 two slopes (b2 anions, n = 35): err = c + b1 q_mk6 + b2 q2, b1 -101, b2 +183, b1 + b2 = +82, bootstrap 95 % [+23, +163] (2000): 0 outside, so the dq form (b1 = -b2) is not supported; q2 carries its own, larger slope.
- Post hoc, not counted: cations A4 eta_mol 0.74 (p 0.0013) and A3 0.80 (p 0.007), b2 + CSR anions A4 eta_mol 0.84 (p 1e-4) (n = 29 / 35). Correlation of the four x within element: x_dip vs RRMS 0.92, dq vs eta_mol 0.50; effective tests Nyholt 3.4 (Li-Ji 4.0, which equals M when all eigenvalues < 2).
- A0 variance split (b2, within element, n = 4-7 per element): var(PA_model)/var(err) anions 1.07 (C) - 6.07 (S), pooled 1.37 (n = 31); cations 1.22-5.42, pooled 1.69 (n = 29); cov(model, DLPNO) > 0 in all 10 groups; the model PA spreads 1.8x (anions) / 2.4x (cations) more than DLPNO (pooled sd ratio): the regressand is mostly a model quantity (review 2.2 confirmed on all species).
- Controls: A2 CHELPG point-charge dipole vs mu_DFT median 0.009, max 0.085 e*A (n = 60); 3 above the 0.05 limit (SH- 0.085, HCS2- 0.074, C6H5- 0.067). Read as CHELPG fit residual, not sign/origin (deviation: run not stopped). A4 A_ii vs f15 <= 9.5e-7 (n = 51); rebuilt A of the 9 ions > 10 atoms: printed dgam of the first 3 atoms <= 3.3e-7.
- RRMS medians on the CHELPG grid (anions, n = 31): q2 0.079, Hirshfeld 0.073, CHELPG 0.035; cations (n = 29) 0.051 / 0.031 / 0.011: q2 reproduces the outside potential about as well as Hirshfeld.

**Stage A'** (109 unique structures = 64 ions + 45 neutrals, 19 neutrals shared; curcuma -sp b2, `release_m` md5 a8c2bedf, fresh directory each, PA reproduces f14 exactly).
dT = T(neutral) - T(ion), kcal/mol; span within element, r(dT, err b2) in brackets; Coulomb split E_lin = -q.x, E_hard = 1/2 sum A_ii q^2, E_pair (check -q.x vs residual <= 8.5e-7 Eh).

| anions | n | span err | Bond | E_lin | E_hard | E_pair | Coulomb | largest (split / coarse) |
|---|---|---|---|---|---|---|---|---|
| C | 7 | 149 | 69 (+0.76) | 76 (+0.01) | 102 (+0.80) | 46 (+0.22) | 99 (+0.76) | E_hard / Coulomb |
| N | 6 | 115 | 64 (+0.93) | 77 (-0.25) | 50 (+0.39) | 77 (+0.59) | 104 (+0.33) | E_lin / Coulomb |
| O | 7 | 45 | 45 (+0.47) | 51 (+0.16) | 84 (-0.31) | 60 (+0.62) | 101 (+0.30) | E_hard / Coulomb |
| P | 6 | 93 | 71 (+0.73) | 43 (+0.51) | 56 (+0.13) | 21 (+0.57) | 75 (+0.64) | Bond / Coulomb |
| S | 5 | 23 | 26 (+0.25) | 43 (+0.62) | 74 (-0.04) | 36 (+0.39) | 66 (+0.62) | E_hard / Coulomb |

Angle, repulsion, dispersion, torsion, BATM, OverCoord <= 7 per element (anions). Cations (n = 4-5): Coulomb largest coarse term in all five, Bond 115 for C. Coulomb parts cancel partly (sum of part spans > Coulomb span).
Reading of the numbers: the PA spread of the model sits in the Coulomb energy and, second, in the bond term (r with the error +0.73..+0.93 for C, N, P), not in angle or repulsion; no fit.
Decisions taken during the work: verbosity 3 instead of 2 (A and x are printed only at 3; same energy); 109 instead of 128 runs (shared neutrals); A of ions > 10 atoms rebuilt
(alpeeq exact; dgam carbon rule empirical because the printed hybridisation label differs from the one `calculateDgam` uses; pyridine N factor unchecked, < 0.2 kcal/mol); dipole axis = site -> unweighted
centroid of the other atoms; ORCA origin from its nuclear dipole. Limits: as F1.9; one geometry, gas phase, n = 4-7 per element. Files: `test_cases/revgfnff_q2b_evb/f110_esp_followup.py`
(`.json`, `.out`), runner `f110_sp_run.py`, logs `f110_sp/` (not tracked). Human review pending.

## F1.11 SQE bond hardness in charged fragments (Dec 11, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Hypothesis B of the [Fable review ESP](REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md) ("ranking of alternatives", item 2):
SQE bond hardness damps the over-spread anion charge and shrinks the substituent dependence of the model PA. Plan and criteria fixed in the task; 109 structures x 14 configurations,
`release_m` md5 a8c2bedf, fresh directory per run, `-sp -gradient -dump_gradient` energies; eeq PA reproduces f14 to 6e-6 kcal/mol (n = 64). One uniform kappa_Z on H, C, N, O, F, Cl
(the six existing PARAMs), kappa0_ij = mean of the two atoms, form `inverse`, q0 rule `mu`; P, S, Br, I have kappa_Z = 0 (code limit: a P-H bond gets kappa/2). Pre-set success (anions):
M0 LOO-MAD <= 0.85 x own baseline AND sd ratio <= 1.3 AND |dPA_model(NH2- -> (CH3)2N-)| <= 40. sd ratio = sqrt of the pooled within-element variance ratio (C, N, O, P, S; F1.10 A0);
the task calls it "var ratio" but quotes the sd values 1.8/2.4, so the criterion was applied to the sd ratio (the variance ratio, also printed, would be stricter).

| variant | kappa (Eh) | anions M0 (n = 35, 31 LOO) | /base | sd ratio (var) | span median | N series NH2- -> CH3NH- / -> (CH3)2N- | OH- -> CH3O- | cations M0 (n = 29) | cation sd ratio |
|---|---|---|---|---|---|---|---|---|---|
| b2 | eeq | 28.5 | 1.00 | 1.80 (3.25) | 93 | +76 / +121 | +48 | 24.6 | 2.41 |
| b2 | 0.05 | 29.1 | 1.02 | 1.82 | 97 | +73 / +118 | +45 | 20.9 | 2.22 |
| b2 | 0.2 | 30.5 | 1.07 | 1.91 | 103 | +66 / +110 | +37 | 17.3 | 1.90 |
| b2 | 0.8 | 35.3 | 1.24 | 2.18 (4.76) | 89 | +55 / +96 | +20 | 24.2 | 1.57 |
| b2 + CSR | eeq | 33.7 | 1.00 | 1.87 | 127 | +87 / +135 | +64 | 21.5 | 2.19 |
| b2 + CSR | 0.05 / 0.2 / 0.8 | 33.9 / 35.2 / 38.1 | 1.01-1.13 | 1.87-2.11 | 125-103 | +83 to +65 / +131 to +109 | +60 to +35 | 22.4-36.8 | 2.01-1.47 |

DLPNO: N series -0 / +7, O series +6 kcal/mol. kappa 0.1 and 0.4 lie between their neighbours (all five in `f111_sqe_anions.out`).

- **Result: SQE line in the anion refuted.** 0 of 10 configurations (5 kappa x 2 variants) pass; best of 5 (b2) is kappa 0.05 with M0 29.1 (= 1.02 x b2). Anion M0 and sd ratio grow
  monotonically with kappa; the N series shrinks only from 121 to 96 at kappa 0.8 (target <= 40), the O series from 48 to 20. B2 (neutral guards) and B3 (per-element kappa) not run, as pre-set.
- Post hoc, not counted (cations were not a criterion role, best of 5): cation M0 24.6 -> 17.3 at kappa 0.2 (b2, n = 29) and sd ratio 2.41 -> 1.57 at 0.8; with CSR the cation M0 gets worse
  (21.5 -> 36.8). The roadmap records global kappa 0.25 costs neutral water 5.77 -> 27.7 and IL16 71.2 -> 110.8 ([RULES_OVERVIEW](REV_GFNFF_RULES_OVERVIEW.md)), so not a candidate without B2.
- Control (pre-set "kappa 0 = b2 bitwise"): 107 of 109 structures agree to <= 3e-15 Eh; CH3- differs by 1.7e-5 Eh, HSCN by 4.6e-7 Eh. Traced for CH3-: the eeq path reuses the
  initialisation Phase-2 charges ("Skipping redundant Phase-2 EEQ", topology CN), SQE re-solves with the current CN; the same mechanism as the IL16 side finding of [STAGE2](REV_GFNFF_STAGE2.md) (TODO #32), not an SQE effect.
- FD gate of the full surface (b2, sqe kappa 0.05, h 5e-4 A): max |g - g_FD| 2.6e-7 (CH3O-), 2.8e-7 ((CH3)2N-), 2.0e-7 (CH3COO-) Eh/A (n = 3 anions).
- Counterquestions: would a kappa on P/S change the verdict? N and O alone (both have kappa) already fail the series criterion. Would the `mu` q0 rule or `vanishing` form give kappa
  more lever? `vanishing` is ~0 at intact bonds (b ~ 1), so it can only weaken the effect; `uniform` q0 not tested. Single geometry, gas phase, n = 4-7 per element.
- Files: `test_cases/revgfnff_q2b_evb/f111_sqe_anions.py` (`.json` with all energies, `.out`). Human review pending.

## F1.12 EEQ parameters and the charge-state energy (Dec 11, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Hypothesis C of the [Fable review ESP](REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md) (rank 5, EEQ refit): element EEQ parameters
move the within-element PA error without moving the neutral sets. Stage C1 only (sensitivity, no fit); C2/C3 not run because C1 fails. `release_m` md5 a8c2bedf, b2,
`-sp`, fresh directory, cache off; 40 candidates (chi, gam, alpha, cnf for H C N O F P S Cl Br I), central difference +-2 % relative; 797 structures (109 PA + 688
sentinel) x 81 = 64557 single points, 0 failed. Reproduction: PA vs f14 max 9e-8 kcal/mol (n = 64), M0 anions 28.46 / cations 24.58; sentinels below equal the known b2 values.

**Defect of the override path (found here, not fixed, no src change allowed):** `-gfnff.param_json` chi_eeq/gam_eeq/cnf_eeq reach both EEQ solves, but the Phase-2
terms EN = -q.x and Self = 1/2 sum A_ii q^2 use the built-in values (`GFNFF::getEEQParameters` reads `GFNFFParameters`, cached in `TopologyInfo::eeq_chi/gam/cnf`).
Methoxide, chi_O +2 %: 15 kcal/mol error. Energies corrected offline from the Phase-2 charges (`f112_runner.corrected`), check against verbosity-3 sums 1e-6 Eh (n = 1 structure, 3 kinds).

| set (n reactions) | AHB21 (21) | CHB6 (6) | IL16 (16) | PA26 (26) | PArel (20) | BH76 (76) | W4-11 (140) | S66 (66) | PCONF21 (18) | SCONF (17) |
|---|---|---|---|---|---|---|---|---|---|---|
| b2 MAD | 8.751 | 2.406 | 71.07 | 1009.28 | 31.009 | 27.294 | 46.860 | 0.825 | 1.687 | 1.945 |

Definitions fixed before the Jacobian was seen (deviations from the task wording): sentinel rows = 406 reactions, each set weighted to its RMS change (10 set-MAD rows
leave a >= 30-dim null space); PA measure = RMS of the (element, role)-centred error change (n = 64); step ||u|| = 0.10 in relative units; ratio = dPA / (20 dN);
directions with >= 50 % weight on Br/I are "blind" (no sentinel contains Br or I) and do not count.

| quantity (n = 64 species, 406 reactions, 40 parameters) | value |
|---|---|
| centred PA RMS change along the singular directions of J_PA at ||u|| = 0.10 | 37.0, 13.9, 8.6, 7.0, 6.6, ... (1 direction >= 20) |
| generalized directions with ratio >= 3 and dPA >= 20 (gate: >= 2) | **0**; best non-blind ratio 0.75 at dPA < 0.1; 5 blind (Br/I) directions unbounded |
| single parameters +10 % (PA / sentinel RMS) | chi_H 26.8 / 36.6, chi_C 26.5 / 16.5, chi_N 13.3 / 9.2, chi_S 7.7 / 6.9, chi_O 6.2 / 79.5; ratio dPA/(20 dN) <= 0.08 for all but five parameters, largest cnf_P 0.142, all at dPA < 3 kcal/mol (corrected Dec 11 after the paper check, see JSON f112_c1_result.json) |
| post hoc: forward / backward J, without W4-11 | best ratio 0.85 / 1.62 / 1.68 |
| post hoc: null space of the 10 set-MAD rows (22 dim), linear in-sample best | M0 anions 27.8 / 27.2 / 25.0, cations 22.8 / 20.6 / 18.1 at ||u|| <= 0.1 / 0.3 / 1.0; IL16 per-reaction RMS change 10 / 31 / 103 |

- **Verdict (pre-set gate): EEQ refit while sparing the neutral sets is not possible.** The directions that spread the PA within an element are the chi directions
  that shift every set (ratio <= 0.142 per parameter, <= 0.75 for any non-blind combination). Even ignoring per-reaction changes and asking only for unchanged
  first-order set MADs, the in-sample anion M0 stays >= 25 (target 20) and IL16 reactions move by up to 100 kcal/mol (post hoc, best of 3 step limits).
- Counter-questions: a consistent override (src fix) could change numbers; the correction is exact only for the two per-atom terms and checked on one structure;
  curvature up to 0.78 (chi_C, |e+ + e- - 2 e0| / |e+ - e-|) makes the central J approximate, the one-sided Js give the same verdict. Not done: C2 fit, hold-out, GPU.
- Seen candidates: 40 parameters, 1 step size, 4 Jacobian variants (1 pre-set + 3 post hoc), 3 post-hoc step limits. Files: `test_cases/revgfnff_q2b_evb/f112_*.py`
  (`f112_jacobian.json`, `f112_c1_result.json`, `f112_c1_robust.json`, `.out`; single points in `f112_sp/`, not tracked). Human review pending.

### F1.12 correction (Dec 10, 2026)

AI-generated (🤖), machine-tested (⚙️), not reviewed. Cause: `GFNFF::getEEQParameters` read the built-in `GFNFFParameters`
arrays; it fills `TopologyInfo::eeq_chi/gam/cnf/alp`, which the Coulomb pair/self parameters (`generateCoulombPairsNative`, `generateCoulombSelfEnergyNative`) and
`prepareEEQParametersForGPU` use, while `EEQSolver` reads the runtime tables. Fix: it reads `T()` (the tables); the alpha
fallbacks in `eeq_solver.cpp` and `ewaldGaussianRadiusBohr` too; the topology-cache fingerprint of an override run carries
`|EEQT=1` (old override caches are not replayed). Without overrides the values are the same doubles.

| check (binary before a8c2bedf, after c46ffc61, release_m) | result |
|---|---|
| methoxide, chi_O +2 %, revgfnff `-sp` | before -1.75704033, after -1.78110384 Eh (15.1 kcal/mol); Coulomb term = EEQ dump `e_coulomb_phase2` after (before off by 0.0241 Eh) |
| no override: 562 GMTKN55 structures of Q5 part A, gfnff and revgfnff | 1124 of 1124 md5 equal (energy %.16e + gradient) |
| no override: `q5_bitwise.py` (3 structures x gfnff/b2/b2 react, 2 react MDs 250 fs) | 11 of 11 md5 equal |
| CUDA (RTX 5080, plugin rebuilt, ABI 43 unchanged): override chi/gam/cnf, 4 structures x gfnff/revgfnff | GPU = CPU within 1.6e-13 Eh, no fallback; the device EEQ and self term read the same host arrays |
| F1.12 offline correction (`f112_runner.corrected`) on the old binary vs the corrected code | 18 structures (10 PA pairs) x 10 overrides (chi/gam/cnf of O, chi/cnf of N, +-2 %): max 8.5e-9 Eh, median 7e-10; uncorrected max 28.6 kcal/mol |
| J_PA columns chi_O, chi_N, gam_O, 10 species, corrected code without offline correction | max deviation 2.8e-4 kcal/mol per unit relative change (max entry 362), rank order identical |

- **The F1.12 verdict stands** (0 directions with Schonungsgrad >= 3): the offline correction is exact to 1e-8 Eh on 180 cases,
  so the Jacobian built with it equals the corrected code; checked by column comparison only (3 of 40 columns, 10 of 64 species).
- ctest `cli_gfnff_26_param_override_eeq_energy`: unchanged-value override bitwise; monatomic ions (F-, Cl-: Phase-1 charge fixed
  by the fragment constraint, so dE/dp = Phase-2 term exactly) central difference vs q, q^2/2, -q sqrt(CN) to 2e-10; uniform chi
  shift dE/dc = total charge; Coulomb term = solver energy on one-fragment ions; FD gate with overrides 3e-8 - 7e-8 Eh/A. The old
  binary fails every check except the bitwise one. A per-element FD check on polyatomic species is not exact (chi also moves the
  Phase-1 charges, dgam and alpeeq), hence the monatomic-ion design. Library structure added: `ahb21-chloride-water`.
- Not checked: periodic cells, react MD with overrides, ROCm (same host arrays, not run), `scripts/revgfnff_fit.py` results before
  this date (they carry the defect for chi/gam/cnf).

## F1.13 EEQ-BC offline (Dec 11, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Fable review ESP, ranking item 2 (bond capacitance). numpy re-implementation of EEQ-BC and eeq2019 from multicharge 0.6.0
(Apache-2.0, local tree of xtb-6.6.1 `_deps`, git 576f499b; tables parsed from the Fortran source, md5 in the .json), molecular case only. No curcuma run, no fit.
Validation: V1 library unit-test references (MB16-43 01-04, charges and per-atom energies, neutral) max 4e-16 (EEQ-BC) / 1.3e-14 (eeq2019), library tolerance 2.2e-14;
V2 multicharge executable built from the same tree (scratchpad, not tracked) on all 109 structures (64 charged): max |dq| 4e-16, |dE| 2e-15 Eh. Limit: V2 tests the port, not the source.

**E1 site charges (description, PBE0/def2-TZVPD references).** Within-element pooled r vs Hirshfeld: anions q_bc 0.90 / q2 0.82 (n = 31), cations 0.86 / 0.64 (n = 23);
vs mk6 q_bc is worse (anions 0.22 / 0.40, cations 0.28 / 0.81). Within-element sd: anions q_bc 0.155, q2 0.128, Hirshfeld 0.131 (q_bc spreads more);
cations 0.084, 0.175, 0.104 (q_bc spreads less, e.g. N cations span 0.07 vs q2 0.52, Hirshfeld 0.05). Series ratio dq(model)/dq(Hirshfeld) at the site:
NH2- -> (CH3)2N- q_bc 1.55, q2 1.27; NH2- -> CH3NH- 2.12 / 1.41; OH- -> CH3O- 1.86 / 1.19 (n = 1 pair each). **q_bc does not carry the substituent series better than q2; it over-shoots more.**

**E2 energy test.** PA_corr = PA + (dE_BC - dE_ref), dE = E(neutral) - E(ion). dE_ref = curcuma Coulomb term (E_lin + E_hard + E_pair, f110 A' run, b2), chosen because
PA contains exactly this term; eeq2019 seen as secondary. Counted: anions b2, cations b2 (p < 0.025). 20000 permutations, 2000 bootstrap.

| role | variant | dE_ref | n (LOO) | M0 base -> corr | /M0 | sd ratio base -> corr | p | b post hoc [95 %] | LOO with b |
|---|---|---|---|---|---|---|---|---|---|
| anion | b2 (counted) | Coulomb | 35 (31) | 28.5 -> 142.9 | 5.02 | 1.80 -> 6.62 | 0.041 | +0.065 [-0.014, +0.137] | 27.3 |
| anion | b2 / b2+CSR / b2+CSR | eeq2019 / Coulomb / eeq2019 | 35 (31) | 28.5 / 33.7 / 33.7 -> 144.6 / 141.4 / 143.2 | 4.2-5.1 | 6.5-6.7 | 0.04-0.06 | +0.05 to +0.08 | 28.1 / 33.6 / 34.5 |
| cation | b2 (counted) | Coulomb | 29 (29) | 24.6 -> 187.4 | 7.62 | 2.41 -> 15.85 | 0.98 | -0.055 [-0.097, -0.011] | 20.8 |
| cation | three seen variants | as above | 29 (29) | -> 171.6-184.3 | 7.5-8.2 | 15.4-15.6 | 0.50-0.99 | -0.03 to -0.06 | 20.8-21.5 |

Series (model PA, DLPNO -0 / +7 / +6): b2 +76 / +121 / +48; PA_corr -229 / -320 / -431 (NH2- -> CH3NH- / -> (CH3)2N- / OH- -> CH3O-).
- **Result: EEQ-BC refuted for the PA error.** Best of 4 anion rows M0 141.4 (b2 + CSR, n = 35, 31 LOO) = 4.2 x its base; sd ratio 6.5-6.7 instead of <= 1.3; series sign flips.
  The within-element sd of dE_BC is 129 (anions) / 192 (cations) kcal/mol against 31 / 28 for the curcuma Coulomb term; the identity part 1/2 sum q^2 of the BC matrix
  (A_ii carries + 1) alone gives 45 / 19 (post hoc). The fitted slope b ~ 0.07 / -0.06 (expected 1) says the EEQ-BC functional is not an energy on the PA scale; the source calls it a
  "charge model" (eeqbc.f90 header), the energy is the generic quadratic form of `type.F90`. Post hoc, not counted: with b the LOO-MAD is 27.3 (anions, 0.96 x M0) and 20.8 (cations, 0.85 x M0), b's interval excludes 1.
- E3: all 10 elements (H C N O F P S Cl Br I) are in eeqbc2025 (Z <= 103), 0 of 64 species drop out. Neither source nor README states whether the fit set contained
  charged species (only "averaged CN over the fitset"); the paper (doi 10.1063/5.0268978) was not read. E4 not done (E2 fails).
- Counter-questions: would only the charges help (charges from BC, energy kept in curcuma's functional)? Not tested here; E1 shows q_bc overshoots the N/O series
  more than q2, so the series would not improve. Single geometry, gas phase, n = 4-7 per element; p of the counted anion row (0.041) is moot because M0 rises.
- Files: `test_cases/revgfnff_q2b_evb/f113_eeqbc.py` (`.json`, `.out`); decisions taken during the work printed under DECISIONS. Human review pending.

## F1.14 atomic dipoles offline (Dec 11, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Hypothesis D (operator; [Fable review ESP](REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md) item 4): induced atomic dipoles in the field of the model
charges supply the substituent effect of the PA error. Python only, no new single point: geometries and b2 Phase-2 charges of both sides from the F1.10 A' runs (`release_m` md5 a8c2bedf).
Model fixed before the run, no fitted parameter: alpha = static D4 free-atom reference (dftd4 reference 1, refcovcn 0, hcount 0; `d4_alphaiw_data.cpp`, H 5.05, C 12.36, N 7.54, O 5.20, P 25.95,
S 19.61 bohr^3); Thole exponential damping a = 0.39 (Thole 1981; Ren and Ponder 2003, AMOEBA) on charge field and dipole tensor, no exclusions; direct solve of (alpha^-1 - T) mu = E^q,
E_pol = -1/2 mu . E^q; PA_corr = PA_f14 + E_pol(HA or B) - E_pol(A- or BH+). Sign: a charge -1 at 4 bohr from C gives E_pol -14.4 (undamped -alpha/2r^4 -15.1) kcal/mol, so anion stabilisation
raises the f14 PA (= lowers the conventional PA). MK6 (f18) exists for ions only: the mk6 set uses q2 on the neutral side (decided from the file layout, before any result). CSR is an energy
offset, so q2 serves b2 and b2 + CSR. Smallest eigenvalue of the response matrix 0.025 (n = 192 solves, no polarisation catastrophe).

| D4 (b2, anions) | C (7) | N (6) | O (7) | P (6) | S (5) |
|---|---|---|---|---|---|
| span err | 149 | 115 | 45 | 93 | 23 |
| span dE_pol q2 / mk6 | 9.8 / 33.0 | 25.5 / 37.2 | 15.5 / 20.1 | 6.5 / 18.4 | 7.3 / 15.7 |
| r(dE_pol q2, err) | -0.51 | -0.22 | -0.30 | -0.30 | -0.66 |

| D3 (anions counted, n = 35, 31 LOO; cations n = 29) | M0 base | M0 corr | ratio | sd ratio base -> corr | p (20000 perm.) |
|---|---|---|---|---|---|
| anions q2 b2 / b2 + CSR | 28.5 / 33.7 | 27.6 / 33.2 | 0.97 / 0.99 | 1.80 -> 1.65 / 1.87 -> 1.73 | 0.096 / 0.21 |
| anions mk6 b2 / b2 + CSR | 28.5 / 33.7 | 28.8 / 35.5 | 1.01 / 1.05 | 1.80 -> 1.58 / 1.87 -> 1.72 | 0.27 / 0.58 |
| cations q2 b2 / b2 + CSR (not counted) | 24.6 / 21.5 | 23.0 / 21.7 | 0.94 / 1.01 | 2.41 -> 2.28 / 2.19 -> 2.07 | 0.048 / 0.58 |

Series (n = 1 pair each, model / + dE_pol q2 / + mk6 / DLPNO): NH2- -> (CH3)2N- +121 / +113 / +105 / +7; NH2- -> CH3NH- +76 / +70 / +71 / -0; OH- -> CH3O- +48 / +44 / +37 / +6.

- **Atomic dipoles refuted for the PA error (in this form).** D4 first: dE_pol spans 7-37 kcal/mol per anion element against error spans 23-149 (q2: 0.07x C and P, 0.22x N, 0.32-0.34x O and S);
  the sign is right (q2: r < 0 in all five anion elements; mk6: C +0.15; the N series shrinks by 8-16), the size is 4-15x too small. 0 of 4 counted tests pass; best of 4 = q2 b2, M0 27.6 vs 28.5 (0.97, p 0.096, n = 31).
- Post hoc, not counted: fitted b in err + b dE_pol (in-sample, within element, bootstrap 2000): anions q2 b2 +1.80 [-0.63, +4.08], mk6 b2 +0.47 [-0.96, +1.68] (n = 31); every interval contains 0
  and 1; even a scaled term would need b ~ 7-14 to close the N series, i.e. alpha far beyond the free atom.
- Counter-questions: free-atom alpha is larger than the in-molecule value (upper side for this form); Thole damping cuts bonded-pair fields (lambda3 about 0.5 for C-C at 1.5 A), an undamped variant was not run (ill-posed at bonded distances). Not tested: a
  coupled model where polarisation replaces part of the EEQ charge spread (charges re-solved with dipoles, as in EEQ+induced-dipole models), which could move q2 itself; per-element alpha fit (forbidden in D1).
- Limits: as F1.10; one geometry, gas phase, n = 4-7 per element; MK6 is a PBE0 ESP fit, not a model charge. Files: `test_cases/revgfnff_q2b_evb/f114_polarization.py` (`.json`, `.out`). Human review pending.

## F1.15 substituent term and dipoles, step 1 (Dec 12, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Operator question: does an empirical substituent term (allowed: per atom and per element pair) plus the
induced dipoles of F1.14 explain the anion PA error? Offline, no new single point: err from f14, n_heavy (non-H neighbours of the site) from F1.10, dE_pol (q2,
factor 1) from F1.14. Models and criterion fixed in the task: every model has c_Z; S1 + global s n_heavy; S2 + s_Z per element (C, N, O, P, S eligible, halides
singletons); S3 = S1 on err + dE_pol; S4 = S2 on err + dE_pol; S5 = S1 + fitted b_pol (post hoc). Pass: LOO-MAD <= 0.85 M0 AND sd ratio <= 1.4 AND p < 0.0125
(20000 permutations of n_heavy (S1, S2) or dE_pol (S3, S4) within element) AND s > 0 (err rises with n_heavy = model anion too stable, correction downward).

| b2 anions (counted), n = 35 (31 LOO) | LOO-MAD kcal/mol (kJ/mol) | /M0 | sd ratio (LOO form) | p | slopes per n_heavy | pass |
|---|---|---|---|---|---|---|
| S0 = M0 | 28.5 (119) | 1.00 | 1.80 (2.04) | - | - | - |
| S1 | 25.7 (107) | 0.90 | 1.59 (1.82) | 0.0088 | s +29.0 | no (ratio, sd) |
| S2 (best of 4) | 24.5 (103) | 0.86 | 1.55 (1.75) | 0.019 | C +21, N +57, O +21, P +19, S +10 | no |
| S3 / S4 | 25.7 / 25.7 (108) | 0.90 / 0.90 | 1.47 / 1.44 | 0.36 / 0.53 | s +25.4 / C +18, N +53, O +13, P +18, S +7 | no |
| S5 (post hoc) | 26.7 (112) | 0.94 | 1.48 | (0.65) | s +25.7, b_pol +0.92 | - |

Side rows, not counted: b2 + CSR anions (n = 35, 31) M0 33.7, S1 27.4 (0.81, p 0.002, sd 1.42), S2-S4 0.84-0.94; cations C, N, O, P, S (n = 23) M0 24.6,
S1 0.87 (p 0.006), S4 0.81 (p 0.11), S2 C slope negative (-21, the only negative slope); full table in `f115_substituent.out`.
Series (kJ/mol, n = 1 pair each; model b2 / S1 / S2 in-sample / DLPNO): NH2- -> CH3NH- +320 / +198 / +80 / -1; NH2- -> (CH3)2N- +508 / +265 / +28 / +28;
OH- -> CH3O- +203 / +81 / +114 / +24; OH- -> CH3COO- +314 / +193 / +225 / +196. S2 closes the N series because its N slope is fitted on these three species.

- **Result: 0 of 4 counted models pass.** n_heavy carries a real but small signal (S1 p 0.0088, sign right in every anion element; 0.86-0.90 x M0); the
  dipole term adds nothing out of sample (S3/S4 p 0.36/0.53), the fitted factor b_pol +0.92 agrees with 1 but S5 predicts worse than S1. sd ratio stays >= 1.44.
- Faults and late decisions: S2 in the folds of OH- and SH- (only n_heavy = 0 species of O and S) has no element slope and falls back to S1 (fixed before
  the run); sd ratio counted in-sample (S0 reproduces 1.80), LOO form shown; the S2 slopes of O and S rest on one species each. Best of 4 = S2, chosen by LOO-MAD.
- Counter-question (what would refute "n_heavy carries"): a hold-out ratio >= 1.12 at n = 14 (bootstrap, see the pre-registration). Expected hold-out ratio
  S1 0.91 [0.71, 1.12], so the 0.85 criterion is passed with probability 0.29 (S2 0.44), by the null with 0.022.
- Step 2 (pre-registered, not computed): [REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md](REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md), 14 new anions, 4
  extrapolated carbanions (n_heavy 3), frozen S1 (primary) and S2; model side on xtb start geometries done (`f115_holdout_predict.py`, frozen binary a8c2bedf).
- Even if it passed, the term would remove about 10 % of the anion MAD (28.5 -> 25.7) and leave sd ratio 1.6: not a closure of the PA error.
- Files: `test_cases/revgfnff_q2b_evb/f115_substituent.py` (`.json`, `.out`), `f115_holdout_predict.py` (`.json`, `.out`). Human review pending.

## F1.15 hold-out result (Dec 12, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Evaluation exactly after [the pre-registration](REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md) (criterion, formulas, frozen values unchanged).
Reference: r2SCAN-3c Opt+Freq + DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO of 14 anions + 14 acids (P11, ORCA 6.1.0, 56 jobs, all ok, 0 imaginary modes, no re-optimisation needed, connectivity kept;
wall 1.34 h on 8 cores). Model: b2, frozen binary a8c2bedf, recomputed on the r2SCAN-3c geometries; n_heavy unchanged against the registered values for all 14. Script `test_cases/revgfnff_q2b_evb/f115_holdout_eval.py` (`.json`, `.out`).

| n = 14 anions, err = PA_model - PA_DLPNO | MAD kcal/mol (kJ/mol) | ratio to S0 [bootstrap 95 %] | Spearman rho (within element) |
|---|---|---|---|
| S0 (c_Z only) | 32.7 (137) | 1 | - |
| S1 (primary) | 13.8 (58) | 0.42 [0.27, 0.70] | 0.84 (0.43) |
| S2 (secondary, best of 4) | 17.8 (74) | 0.54 [0.42, 0.74] | 0.84 (0.45) |
| S5 (post hoc) | 13.6 (57) | 0.42 [0.26, 0.70] | 0.90 (0.78) |

- **Criterion for S1: 1 ratio 0.42 <= 0.85 met; 2 hold-out slope +34.7 kcal/mol (145 kJ/mol) per heavy neighbour, bootstrap 95 % [+28.5, +38.8], sign positive as in training (+29.0), met; 3 rho 0.84 >= 0.5 met.**
  Verdict by the pre-registered rule: **the substituent term n_heavy carries (n = 14, S1 passes 1-3).** S2 also passes 1-3 (reported as best of 2, not as support).
- Where it comes from (post hoc split, not a criterion): the 4 carbanions with n_heavy 3 (outside the training range, n = 4): MAD S0 70.6, S1 14.9; the other 10 (n = 10): S0 17.5, S1 13.4 (ratio 0.76), S2 13.7.
  Residuals S1 per species: C(CN)3- +22, CH3C(CN)2- +17, (CH3)2C(CHO)- +16, (CH3)2C(CN)- -5, CF3CH2O- +49 (largest, the registered blind spot, inductive effect), others |<= 16|.
- Limits of the reading: (i) all four n_heavy = 3 species are acceptor-substituted carbanions (CN, CHO), so n_heavy is confounded with delocalisation; the hold-out cannot separate them. (ii) The slope
  bootstrap rests on 4 C species (x = 2) and 2 diethyl species (x = 1); the other 8 have x <= 0.2. (iii) Within-element rho of S1 is 0.43 (not counted). (iv) The observed ratio 0.42 lies far below the training expectation 0.91
  [0.71, 1.12]; the part of it that comes from S0 failing outside the carbon training range (n_heavy <= 2) is not a measure of the small-signal effect found in step 1. (v) S1 still leaves MAD 58 kJ/mol; bias +7.7 kcal/mol.
  (vi) DLPNO, missing ZPE and single conformers as in F1.4; one DLPNO setting.
- Decisions where the pre-registration is silent (listed in `f115_holdout_eval.out`): evaluability rule, outcome mapping (carries / refuted at ratio >= 1.12 / otherwise not decidable), bootstrap seed 20261212, average-rank Spearman,
  slope without intercept, S5 sign as in the prediction script. Not run: PBE0/def2-TZVPD (not required), CSR variant, cations.
- Consequence: the empirical per-element substituent term is supported as a description of this error (S1 13.8 vs S0 32.7 kcal/mol on the hold-out); it is not a closure (MAD 58 kJ/mol) and it is not yet in the code. Human review pending; no code was changed.

## F1.16 neighbour-effect directions, offline Jacobian (Dec 12, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Plan, gate and abort limits of [the design note](REV_GFNFF_NEIGHBOUR_EFFECT_DESIGN_2026-12-12.md) section 3b. Directions:
D3' scales the existing ff factors per element, dgam_i = (1 + l_Z) ff_i qa_i (`EEQSolver::calculateDgam`) and alpeeq_i = (alp_Z + (1 + m_Z) ff_Z qa_i)^2 (`GFNFF::calculateAlpeeq`), Z = C N O S P H F Cl
(alp ff is 0 for H and P: 14 columns); D1 dxi_i += a sum_j b_ij (chi_j - chi_i); D2 dgam_i += b sum_j b_ij (J_j - J_i). Base pass: 797 `-sp` (109 PA + 688 sentinel, frozen binary a8c2bedf,
b2, verbosity 3, fresh directory, cache off, dump_charges), 0 failed; PA errors equal f14 to 9e-8 kcal/mol (n = 64), all ten sentinel MADs equal the b2 values of F1.12.

- Rebuild: Phase-2 system per structure in numpy from dump, geometry, tables, printed dxi; dgam factors inferred from the stationarity of the dumped q2 (every atom one admissible
  `calculateDgam` value). 793 of 797 reproduce q2 (median 1e-15) and the Coulomb term to 1e-6 Eh. Not exact: 4 BH76 TS (3 three-variant ensembles with soft fragment charges, 1 fragment split).
- Hellmann-Feynman check: numpy central difference (h = 1e-4) vs dE/dp, 3 structures x 16 parameters: max rel. 8e-7. No FD over curcuma (param_json cannot express D1/D2/D3');
  that no other term reads q2, dgam, alpeeq is a code reading (grep), not a measurement.

| family (first order, step at the abort limit) | best ratio dPA/(20 dN) | dPA | dN rms (worst set) | N series (CH3)2N- - NH2- |
|---|---|---|---|---|
| D3' all 14 | 0.222 | 0.25 | 0.06 (W4-11 0.1) | -0.7 |
| D3' dgam (8): mainly dgam_ff_N -1 | 0.157 | 4.0 (17 kJ/mol) | 1.28 (IL16 2.9) | -19.8 (-83 kJ/mol) |
| same, second order (numpy re-solve, 797) | 0.155 | 6.0 | 1.94 | -33.4 (-140 kJ/mol); curvature 0.42 PA / 0.81 reactions |
| N columns dgam_ff_N -1, alp_ff_N +1 (post hoc), first / second order | 0.114 / 0.127 | 6.2 / 11.6 | 2.72 / 4.54 | -32.4 / -59.7 (-250 kJ/mol); curvature 0.70 / 0.96 |
| D3' alp (6) | 0.125 | 1.7 | 0.67 (IL16 1.6) | -7.8 |
| D1 (a = -0.254) / D2 (b = -0.232) / D1+D2 | 0.007 / 0.001 / 0.019 | 12.8 / 4.0 / 12.4 | 97 / 261 / 32 (IL16 291 / 825, W4-11 64) | -9.2 / -12.2 / -13.5 |

- **Gate (ratio >= 3, dPA >= 20 kcal/mol, N series shrink >= 40 kcal/mol): 0 directions pass. D1/D2/D3' do not help under sparing.** Best ratio 0.222 (13x short) at
  dPA 0.25; dPA = 20 needs 5x the abort limit along D3'-dgam #1. The series criterion alone is reachable: the two N columns at their limits shrink the N series by
  59.7 in second order (32.4 first order, curvature 0.96 > 0.5, n = 1 pair), but at ratio 0.127 and dPA 11.6, i.e. by moving the sentinels (dN 4.5) more than the PA spread.
- Counter-question of the note answered (post hoc, re-solved, n = 1 pair each): removing the N dgam shrinks (CH3)2N- - NH2- by 33.3 and CH3NH- - NH2- by 26.2 kcal/mol (term
  energy 19.7 / 14.8), so charge relaxation amplifies, not compensates; it explains about 30 of the 121, at sentinel ratio 0.155 (IL16 changes most).
- Abort limits fixed before the Jacobian (the note gives no number for ||u||): |delta dgam|, |delta dxi| <= 0.45 at every atom, |l_Z|, |m_Z| <= 1.
- Seen: 32 generalized directions (6 families), 6 series-optimal directions, 16 single parameters, 1 post-hoc pair, 1 step (abort limit), 4 second-order evaluations
  (2 pre-set, 2 post hoc), 4 post-hoc series re-solves.
- Faults and late decisions (printed under DECISIONS): the rebuild checks were repaired after a first run had printed the Jacobian (41 -> 4 inexact structures; gate,
  families, limits and verdict unchanged); verbosity 3 instead of 0; inferred instead of re-implemented dgam factors; bond list matched to the printed neighbour
  counts; Coulomb check against the blended ensemble Coulomb and without the cation induction (CHB6); 4 inexact structures kept; second-order rows 3-4 post hoc.
- Files: `test_cases/revgfnff_q2b_evb/f116_run.py`, `f116_jacobian.py` (`.json`, `.out`); single points in `f116_sp/` (not tracked). Human review pending.

## F1.17 second hold-out, pre-registration (Dec 13, 2026)

AI-generated (🤖), machine-run (⚙️, model side only), not reviewed; no ORCA. Full text: [PREREG](REV_GFNFF_F117_HOLDOUT2_PREREG_2026-12-13.md); script
`test_cases/revgfnff_q2b_evb/f117_holdout2_predict.py` (`.json`, `.out`; structures in `f117_holdout2/`, not tracked).
- Purpose: separate n_heavy from delocalisation, the confound of hold-out 1 (all n_heavy 3 = acceptor carbanions). 20 new anions, no carbon site:
  O 5, S 4 (n_heavy 1), N 7, P 6 (n_heavy 1 or 2; 7 species with n_heavy 2); substituents n-propyl, iso-butyl, tert-butyl, cyclopropyl, rings
  (azetidide, pyrrolidide, piperidide, phospholanide, phosphinanide), fluoroalkyl (CH2FCH2O-, CHF2CH2O-, CF3CH2S-, CF3CH2NH-), silyl.
- Frozen models: S1_49 (primary; 35 training + 14 hold-out-1 anions, s = +32.18) and S1_35 (control, s = +28.97), each against S0 of its set;
  S1_45 (49 minus the four acceptor carbanions, s = +28.85) reported only. Here S1_49 - S0_49 is +28.2 for the 7 n_heavy 2 species and -4.0 to
  +4.0 for the others, so the ratio test rests on 7 species.
- Criterion A as F1.15 (ratio <= 0.85, s_h > 0, rho >= 0.5; refuted at >= 1.12); criterion B: within-element slope over N and P without
  element constants, exact permutation p < 0.05 (700 assignments). All six F1.15 after-the-fact decisions are fixed beforehand; reading table
  with the next decision per outcome (build opt-in / constants only / no build / discard; fluoro and silyl patterns).
- Power (simulation with 34 out-of-sample residuals): at a true ratio 0.76, P(carries) 0.80, P(carries and B) 0.70; at a true ratio 1.00
  (slope 42 % of s_49) P(carries) 0.16; with no slope P(carries) 0.005, P(refuted) 0.78. The 0.85 threshold does not separate 0.76 from 1.00
  at n <= 20 (stated in the PREREG, threshold not changed).
- Model side on xtb start geometries: 40/40 converged, connectivity and registered n_heavy kept. Cost of the reference side: 40 r2SCAN-3c
  Opt+Freq + 40 DLPNO, estimate 2.1-3.0 h on 8 cores (not measured).

## F1.17 hold-out 2 result (Dec 13, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed. Evaluation exactly after the [PREREG](REV_GFNFF_F117_HOLDOUT2_PREREG_2026-12-13.md) (criteria A and B, decisions 1-7, reading table). Reference: r2SCAN-3c Opt+Freq +
DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO, 20 anions + 20 acids (P12, ORCA 6.1.0, 84 jobs, all ok; 40 evaluable pairs of 40, connectivity kept; pyrrolidide- and azetidide- had one imaginary mode, re-optimised from the displaced start, 0 after; no oxirane closure of CH2FCH2O-). Model: b2, frozen binary a8c2bedf, recomputed on the r2SCAN-3c geometries; n_heavy as registered for all 20. n = 20 of 20. Script `test_cases/revgfnff_q2b_evb/f117_holdout2_eval.py` (`.json`, `.out`).

| n = 20, err = PA_model - PA_DLPNO | MAD S0 kcal/mol (kJ/mol) | MAD S1 kcal/mol (kJ/mol) | ratio [boot. 95 %] | s_h kcal/mol | rho | verdict |
|---|---|---|---|---|---|---|
| S1_49 vs S0_49 (primary) | 23.6 (98.6) | 18.4 (76.8) | 0.779 [0.58, 0.97] | +28.7 [+18.2, +38.6] | 0.795 (within element 0.30) | carries |
| S1_35 vs S0_35 (control) | 26.3 (110.0) | 18.8 (78.8) | 0.717 | +32.9 | 0.795 | carries |
| S1_45 vs S0_45 (reported only) | 23.6 (98.6) | 18.2 (76.0) | 0.770 | +28.7 | 0.795 | carries |

- **A: ratio 0.779 <= 0.85, s_h > 0, rho >= 0.5: carries.** The gain sits in the 7 n_heavy = 2 species (ratio 0.374); the 13 n_heavy = 1 species do not improve (ratio 1.030). S1_49 bias +6.6 kcal/mol (28 kJ/mol).
- **B: s_w = +13.65 kcal/mol (57 kJ/mol) per heavy neighbour (N 7, P 6; N alone +17.9, P alone +8.8, post hoc); one-sided exact permutation p = 0.097 (700 assignments): B fails.** s_w against s_49: two-sided p = 0.059, consistent
  with s_49 (>= 0.05); stratified bootstrap 95 % [-4.7, +30.7]. The two tests differ on the same data: A (constants fitted on 49 anions plus a slope) carries, the constants-free within-element slope is not significant at n = 13.
- Patterns (rule 7, threshold = MAD of the 13 plain residuals 10.9 kcal/mol): **fluoro: 4 of 4 residuals positive and above the threshold** (CF3CH2S- +41.4, CHF2CH2O- +41.0, CF3CH2NH- +56.7, CH2FCH2O- +36.0), pattern present; the O series against S1_35 is
  F1 +42.0, F2 +47.0 (hold-out 1: F3 +49.3), flat in the fluorine count. **Silyl: no pattern** (2 of 3 below -threshold: (CH3)3SiO- -33.9, H3SiNH- -15.0; H3SiPH- +2.4).
- Reading table (rule applied, not chosen): **A carries + B fails** -> gain from the constants, not from n_heavy; parameters per element only, no slope. **Fluoro pattern** -> beta-fluorine inductive effect not described by n_heavy;
  no fluoro term (group parameters excluded), only an atom-level route (F1.16 directions). The "build as opt-in with a global slope" rows do not apply.
- Post hoc, not counted: without the 4 fluoro species (n = 16) ratio 0.663, s_w +21.8 (n = 12); without fluoro and silyl (n = 13) ratio 0.591, s_w +10.9 (n = 10). Residuals S1_49 by cell: N n_heavy 2 +5.5 (n = 4), P n_heavy 2 -12.9 (n = 3), N n_heavy 1 +19.8 (n = 3).
- Limits: power for B at n = 20 was 0.77 at a true ratio 0.76 (PREREG e), so a miss at p = 0.097 does not refute a slope; MAD stays 77 kJ/mol; the A pass is carried by 7 species; one geometry each, gas phase, DLPNO and missing ZPE are part of the target. Human review pending.
- Faults and decisions: no deviation from the PREREG; extra decisions 1-6 in the `.out` (S1_45 against S0_45, perm-matrix restricted to elements with both levels, bootstrap one index vector per draw). The saddle DLPNO jobs of the two re-optimised anions were run and are not used.

## F1.18 valence equalisation, offline test (Dec 13, 2026)

AI-generated (🤖), machine-run (⚙️), not reviewed; no curcuma run, no ORCA, no build. Design note:
[REV_GFNFF_VALENCE_EQUALISATION_DESIGN_2026-12-13.md](REV_GFNFF_VALENCE_EQUALISATION_DESIGN_2026-12-13.md); script
`test_cases/revgfnff_q2b_evb/f118_valence.py` (`.json`, `.out`).
- Operator idea (Dec 13): bond orders from a valence equalisation (Brown bond-valence model, linear, Lagrange), force constants k_ij ~ b_ij,
  so that substituent effects act nonlocally. Tested on the 35 anion pairs (31 within-element LOO), b2, M0 = 28.46 reproduced.
- Descriptor x = gain of the remaining carrier-bond orders of the site atom, A- minus (HA minus the removed X-H bond). x_dft from the r2SCAN-3c
  Mayer orders of the existing Opt+Freq jobs (f16 holds PBE0 Mayer only for the ions, so not usable for A- minus HA); x_brown from a soft
  valence equalisation on the bond graph (b0 = 1, s = k = 1, formal V, no fitted parameter). Decisions D1-D7 fixed before the run.
- (a) DFT: the series rise (N: NH2- +0.09, CH3NH- +0.22, (CH3)2N- +0.34; O: OH- +0.09, CH3O- +0.30, CH3COO- +0.73; n = 1 each), but over
  the set x_dft is not systematic in n_heavy: within-element r +0.13, slope +0.071 per n_heavy (n = 31); sp/sp2 carbanions lose bond order
  (CN- -0.43, HCC- -0.40, C6H5- -0.32).
- (b) Counted tests (2, alpha 0.025): x_dft LOO-MAD 28.5 (ratio 1.000), p 0.165, beta +48 -> fails all three; x_brown LOO-MAD 24.7 (ratio
  0.867), p 0.0056, beta +404 -> fails on ratio (> 0.85) and on the pre-set sign (beta < 0). n_heavy S1 for comparison: 0.902, p 0.0088.
  Within-element r(x_dft, x_brown) = +0.12: the uniform Brown model does not reproduce the DFT response, its correlation with err (+0.62) is
  not the DFT mechanism (post hoc). r(x, dT_Bond) +0.23 / +0.34; r(dT_Bond, err) +0.73 (n = 31).
- Reading (post hoc, not a test): the error rises where the anion's bonds gain order (beta > 0 for both x). A term k_ij ~ b_ij with the
  physical sign stabilises exactly those anions further and would enlarge the PA error; the model bond term already moves with the error
  (r +0.73), so the bond term over-responds rather than under-responds.
- Decision: no opt-in build of the valence equalisation for the PA error. The hard-constraint (Lagrange) form is infeasible on bipartite
  graphs (every acyclic molecule; B B^T singular), only the penalty form is well posed. Next step proposed: per-bond split of dT_Bond.

## F1.19 bond term by force-constant factor (Dec 13, 2026)

🤖 ⚙️, not reviewed; 109 new `-sp` (frozen binary md5 a8c2bedf, b2, fresh dir each, `-gfnff.dump_params`, verbosity 3, `CURCUMA_WELLDUMP`), no src change.
Script `test_cases/revgfnff_q2b_evb/f119_bondfactors.py` (`.json`, `.out`; runs in `f119_sp/`, not for commit). GM = `gfnff_method.cpp`, FWG = `ff_workspace_gfnff.cpp`.
- k_b = -(bond_i bond_j bstrength fqq ringf fheavy fpi fxh fcn) (GM:9203); bstrength = bsmat[hyb_i][hyb_j] (GM:8500), N sp3-sp2 rule 1.2896 (GM:8512);
  fqq = 1 + qfacbm0 logistic(-15 * 70 qa_i qa_j) (GM:8647-8670, Phase-1 qa); fpi = 1 - hueckelp2 (bzref2 - pibo) (GM:8936); fcn only Z > 10 at both ends
  (GM:8821-8822); r0 = ((r0_Z + cnfak CN)_i + (r0_Z + cnfak CN)_j) ff + rabshift (GM:8239, 9198; runtime CN with pair correction FWG:471-501); alpha = srb1 (1 + fsrb2 dEN^2 +
  srb3 bstrength) (GM:9249). b2 energy (form 6/7, S = 0): E = w k_b exp(-alpha (r - r0)^2) - (D - |k_b|), D = |k_b| g (FWG:573, 3567).
- Split per matched bond, first order from HA, each part alone set to its A- value; cross term = rest (never dropped). P convention (HA minus A-, = f110 dT;
  the task's A- minus HA is the negative). Gates: sum = f110 dT_Bond to 1.9e-7 kcal/mol (35 anions); WELLDUMP sum = Bond row; factor product = fc.

| part (sum over matched bonds) | sd within el. | r(x, n_heavy) | slope per n_heavy | r(x, err) | LOO-MAD / M0 | p (20000) | carries |
|---|---|---|---|---|---|---|---|
| (i) k_b | 20.6 | +0.08 | +3.5 | +0.66 | 0.722 | 0.0001 | no (r_nh) |
| (ii) r0 | 3.5 | -0.31 | -2.2 | +0.22 | 1.031 | 0.55 | no |
| (iii) alpha | 0.2 | -0.12 | -0.0 | -0.57 | 0.935 | 0.029 | no |
| (iv) geometry | 2.7 | -0.48 | -2.6 | -0.08 | 1.014 | 0.25 | no |

n = 31 (within element, M0 28.46 reproduced), 4 counted tests, alpha 0.0125: **0 of 4 carry the n_heavy dependence.** Not counted: depth (g) sd 5.2,
cross sd 5.4, X-H bond of HA sd 6.6 (r_err +0.64), total dT_Bond sd 19.7 (r_err +0.73, slope -3.8 per n_heavy). Per element (20 cells, n = 5-7): best
r_err of 20 = N k_b +0.87 (also r_nh +0.79, n = 6); largest span = P k_b 88.6; best r_nh = S r0 -0.92 (n = 5).
- k_b by factor (log share, not counted): bstrength sd 16.4 (r_err +0.62, r_nh +0.12), fqq 9.8 (+0.13), fpi 7.0 (+0.31); fcn, ringf, fheavy, fxh 0.
  Carrier fqq is the only factor with r_nh +0.51, but sd 4.0 and slope +4.1 per n_heavy against the +29 of F1.15.
- Mechanism (read from the per-bond tables, post hoc): the site atom loses a neighbour and the neighbour-count hybridisation rule re-perceives it one
  step lower (N/P nb 2 -> sp2 GM:11910-11911; O/S nb 1 -> sp2 GM:11962, SH- sp GM:11967), so bstrength of every carrier bond rises (1.0 -> 1.0792,
  C-N 1.2896, S-H 1.3234): 24 of 35 anions; lone-pair anion priced like an imine/carbonyl centre. Post hoc: k_b + n_heavy LOO ratio 0.580 (nearly orthogonal).
- Answer: the bond term does not carry the n_heavy slope (at most +3.5 of +29 per neighbour; the rest is in other terms, F1.10 points to Coulomb). It carries
  a separate, n_heavy-independent part of the error through bstrength via site hybridisation. Minimal design-rule form (per atom species, element x
  valence x charge; sketch, not run): hybridisation of an anionic site with a lone pair taken as for the protonated valence state (nb + 1). Gate as
  F1.12/F1.16 (PA change >= 20, ratio >= 3 to the 406 sentinel reactions), offline from these dumps, then a hold-out (F1.17).
- Errors, assumptions, after-the-fact choices: F8 gates loosened after the first attempt (WELLDUMP prints 6 decimals, BOND_FACTORS bstr 4: full-precision
  values from the dump, bstr recomputed from k_b); S = 0 assumed (7 bonds have x/r0 > 0.2, proxy; their r0/alpha/geom split is approximate, k_b is exact
  because E is linear in |k_b|); H-O wells (other form) kept whole ("unsplit", OH- and HOO-); first atom map of symmetric atoms used; one conformer each.

## F1.20 anionic-site hybridisation as the protonated valence state (Dec 14, 2026)

🤖 ⚙️, not reviewed. Opt-in `-gfnff.rev_anion_hyb_protonated` (default false; end of `determineHybridizationFortran`, GM): in a system with net charge < 0,
a C/N/O/P/S atom with one neighbour fewer than its normal valence (4/3/2/3/2) whose neighbours are all valence-saturated (H/halogen 1, C/Si 4, O/S 2,
N/P 3 without terminal O/S) gets hyb 3 (= NH3, H2O, H2S, PH3, CH4). Topology only, no EEQ charge, no number; the reference rule itself reads qa only for
2-coordinate carbon (qa < -0.4, GM:11883), so nothing else of the hybridisation depends on the charge. Delocalised sites (carboxylate, phenolate, enolate,
acceptor carbanions, sulfonate) fail the saturation test and keep sp2: the rule fires at 12 of 35 training anions, not at the 24 of F1.19. Known gap: a
neutral radical fragment inside an anionic system passes the test. Runs: `f120_run.py` (975 structures x 5 arms + verbosity-3 pass, new binary md5 6d127e2d),
`f120_eval.py`, `f120_holdout.py`, `f120_bitwise.py` (`.out`/`.json`; `f120_sp/` not for commit). Criteria as fixed in the task; E1-E4 and H1-H4 in the script heads, set before the first evaluation.

- Reproduction (frozen a8c2bedf): PA err vs f14 8.9e-8 kcal/mol after rounding to the 8 printed decimals (5.7e-6 with full-precision energies; f14 parsed the printed value), all ten sentinel MADs as given.
- Bitwise (md5 of energy + gradient): frozen = absent = false in 975 of 975 structures, 5 structures x 3 modes and react MD 20 fs (also true) equal; switch on: 844 of 844 with charge >= 0 equal (149 cations: (D) met; 482 of the 562 Q5 structures),
  of 131 anions 32 change, each where the rule fired (12 PA ions, AHB21 OH-/SH- complexes, BH76 OH-, hoch3fcomp2/ts, CH3 of the SN2 TS, G21EA EA_10/12/13/18/19).

| criterion (kcal/mol, kJ/mol in brackets) | b2 | switch on | met |
|---|---|---|---|
| (A) LOO-MAD, 35 anions (31 LOO) | 28.46 (119) | 29.86 (125), ratio 1.049 | no (<= 0.85) |
| (A) sd ratio, n = 31 | 1.80 | 2.02 | no (<= 1.4) |
| (A) N series (CH3)2N- - NH2- model / DLPNO +6.6 | +121.4 | +84.4 | shrinks |
| (A) O series CH3O- - OH- model / DLPNO +5.8 | +48.4 | +83.8 | grows: no |
| (B) hold-out 1, n = 14, MAD (c_Z from 35 per arm; off = F1.15 to 1e-7) | 32.71 (137) | 28.38 (119), ratio 0.868 [0.63, 0.97], sd 1.49 -> 1.47 | no |
| (B) hold-out 2, n = 20, MAD (c_Z from 49 per arm; off = F1.17 to 1e-7) | 23.57 (99) | 16.75 (70), ratio 0.711 [0.51, 0.90], sd 2.92 -> 2.86 | no (sd) |
| (C) 10 sentinel sets, worst change | - | BH76 27.29 -> 26.03 (-1.27, n = 76), AHB21 +0.002, rest 0.000 | yes |

- **Result: (A) fails on all three parts, (B) fails on both hold-outs (hold-out 1 ratio, hold-out 2 sd ratio), (C) and (D) pass.** Not a standard candidate; stays opt-in.
- Why (per element, post hoc; LOO-MAD b2 -> on): N 30.9 -> 22.9 (n = 6), O 19.7 -> 28.4 (7), S 10.0 -> 15.6 (5), P 28.9 -> 29.4 (6), C unchanged (7). OH- -47.7 vs CH3O- -12.3, SH- -26.4 vs CH3S- -5.2:
  bare OH-/SH- start from sp (CO rule, GM:11967) and jump two steps; HOO- +9.4. N grows with substitution (NH2- -15.0, CH3NH- -34.8, (CH3)2N- -52.0): N series closes by 37 of 115;
  hold-out 2: all 7 N species -29 to -54 (pyrrolidide residual +34.1 -> +3.6); O, S, P shift by a near-constant -4 to -10 that the constants absorb.
- Charged sets: AHB21 5 of 21 reactions change (+1*10: +9.22 -> +10.17, +1*9: -2.69 -> -1.88), BH76 12 of 76 (OH- + CH3F pair; F/Cl SN2 TS within 0.02), G21EA 590.46 -> 586.55; rule B (information) ok in all 14 sets, rule A violated only by PArel (as b2).
  Post hoc (not counted): + n_heavy slope (S1 LOO) b2 25.68 (0.902), on 25.16 (0.884), no additive gain (F1.19 expected 0.580). Late decision: the reproduction gate compares after rounding (found in the first evaluation).
- Checks: FD gate of the full surface, switch on (`cli_gfnff_27`, h = 1e-4 A): methoxide 1.0e-8, hydrosulfide 4.0e-9, methanide 6.4e-9 Eh/A; `cli_gfnff_*` 35/35 incl. `gfnff_param_fallbacks` (369 literals, 0 mismatches);
  `ctest -L structinv -j4` 253/254 (known formic-acid rotate 3.7e-8); `check_docs.py` only the 2 known errors. GPU: hyb is host topology, no device code; not run on a GPU; react MD with a firing site not run.
- Reading: the defect named in F1.19 is real for N (and the rule repairs it there), but OH-/SH- carry a second, larger artefact (sp from the CO rule) that the same
  rule overcorrects. A narrower form (only sites the reference perceives as sp2, or N/P only) would be a new, post-hoc rule and needs its own pre-registration and hold-out.

## F1.21 scorecard and coupling map (Dec 14, 2026)

🤖 ⚙️, not reviewed; no src change, no build, no ORCA. Operator request: judge every variant on all axes at once.
- `scripts/revgfnff_scorecard.py --binary B --flags '...' --label L` (base default frozen a8c2bedf, `-method revgfnff`): (a) PA 64 species (LOO-MAD per role,
  sd ratio, N/O series) + hold-out 1 (n = 14) and 2 (n = 20) as F1.20; (b) ten sentinel sets + PX13/WCPT18/G21EA/G21IP, rules A/B; (c) 7 PT scans, topology
  carried fwd/bwd (Q6); (d) `--with-md` react NVE (Q8/Q9, n = 6 per arm); (e) sugar Spearman (n = 174/171); (f) md5 bitwise on the 562 Q5 structures; (g) time.
  Verdicts are a display only. Cache `test_cases/revgfnff_scorecard/_cache/` (not for commit). Standard axes about 1 min on 6 cores (uncached), with MD about 10 min.
- Test (i) frozen vs frozen: every axis '='; base reproduces f14 (PA 8.9e-8 after rounding), F1.12 sentinel MADs, hold-out registers (7e-8), Q6 G1 (FH2O- 24.16 / 28.11, median rms 13.26 / 6.16), sugar 0.686/0.414.
- Test (ii) `release_m` (md5 1239b558, not the F1.20 build 6d127e2d) + `rev_anion_hyb_protonated true`: F1.20 reproduced (LOO 29.86, hold-out 1 28.38, hold-out 2 16.75, BH76 26.03, AHB21 +0.002, G21EA 586.55);
  new: the carried PT scans of the 3 anionic systems change (rms ClH2O- 23.8 -> 10.4 fwd / 34.5 -> 13.7 bwd, OH-...H2O 18.7 -> 3.2 / 14.7 -> 4.7, FH2O- bwd 53.3 -> 35.5; largest step never larger), cations bitwise;
  r2SCAN-3c is no anion reference, so this is a coupling, not a gain. Fluoro residuals unchanged (+37 to +52).
- Test (iii) `release_m` + `react_undo_energy_consistent true`, `--with-md`: base reproduces Q8 E0 run by run (median -6.33), variant Q9 F0 (median -2.54, undo median 244 vs 265, sum 2593 vs 1893); static axes '='.
- Late decisions (set by this script, not pre-registered): MD display G/Y/R at 0 / -1.0 kcal/mol/ps of the base median (Q9 A1 threshold -2.11 is only reported in Q9, so (iii) shows G although A1 was missed);
  cation PA uses the anion rule by analogy; PT tolerance +0.01; hold-out 2 shows Y in (ii) because sd 2.86 > 1.4. Gaps: no SN2 hold-out axis (`q0_holdout.py`), no GMTKN55/MOR41-wide or GPU axis.
- Coupling map: [REV_GFNFF_COUPLING_MAP_2026-12-14.md](REV_GFNFF_COUPLING_MAP_2026-12-14.md) (model site -> findings, status, test, axes; joint variants V1-V4; hold-outs 1 and 2 are now seen for any hybridisation variant).

## F1.22 anionic-site hybridisation by fragment charge (Dec 14, 2026)

🤖 ⚙️, not reviewed. Defect of F1.20: the gate was `m_charge < 0` (GM:12033, cache key GM:6005), the net charge. Data at hybridisation time: Phase 10 of
`calculateTopologyInfoOnce` (fragments, charge-group / variant override, pass-2 carry) runs before `determineHybridizationFortran`, so `topo.fraglist`/`qfrag` are known;
only a charged multi-fragment system without override holds the placeholder 0 in pass 1 (reference placement follows after the hybridisation). react corners and
frag-ensemble variants rebuild the topology, so they follow by construction (variants are fresh instances with their override).
- Fix (opt-in kept, behaviour changed, PARAM text updated, fallback = default false): candidate test unchanged; candidates of an EEQ constraint group with integer charge
  Q < 0 fire only if the group holds exactly -Q of them, else none (conservative); placeholder (sum qfrag != net charge) = reference placement (fragment of atom 1);
  cache key `anionhyb=2` when on. Late decisions: integer test |Q - round Q| < 1e-6; Lewis formal charge of a neutral fragment not used (anion vs radical undecidable).
- **Consequence not expected by the task:** a pair with net charge 0 is two neutral fragments in GFN-FF (reference rule), so the anion of a pair counts as an anion only
  with `-gfnff.charge_groups` (file or `ionpairs`); without it the rule does not fire (bitwise, as F1.20).
- md5 gate (`f122_bitwise.py`, 975 structures, binary 51f415b9): off == F1.20 off 975/975; charge >= 0 on == off 844/844; anions on == F1.20 on 130/131 (32 changed by the
  switch in both); the difference is BH76/hoch3fts (fragments HO/CH3/F, q -1): F1.20 fired C and O in every variant (+36.2), F1.22 per variant charge (+7.4 kcal/mol).

| case (`f122_pairs.py`, b2, n = 1 each, kcal/mol) | charges | dE on - off | ddE vs alone | fired |
|---|---|---|---|---|
| methoxide (q -1) | - | +12.32 | - | O |
| methoxide + Na 6 / 12 A, + NH4+ 6 A (q 0) | reference (fragments 0) | 0, bitwise | - | none |
| methoxide + Na 6 / 12 A; + NH4+ 6 A | group file; `ionpairs` | +12.75 / +12.44; +12.75 | +0.43 / +0.12; +0.43 | O |
| acetate + NH4+ (`ionpairs`), glycine zwitterion (groups +1/-1) | both | 0, bitwise | - | none |
| ethanediolate q -2 / q -1 | - | +28.60 / 0 bitwise | - | 2 O / none |

- Scorecard (`test_cases/revgfnff_scorecard/f122_anion_hyb_fragcharge.md`): every number equal to F1.20 (LOO 29.86, HO1 28.38, HO2 16.75, BH76 26.03, IL16 0.000, AHB21
  +0.002, G21EA 586.55, PT rms 10.41/5.16, neutral Q5 390/390). BH76 equal by cancellation: its 4 hoch3fts reactions move by -28.8 each (sum |err| 236.0 both). IL16 cannot
  change in any charge model (its anions Cl-, NO3-, ClO4-, CF3COO-, CHF2COO-, CH3SO3-, CF3SO3- have no site); AHB21/CHB6 hold no counter-ion pairs. (C) met.
- react MD (`f122_md.py`, Q7 flags, 1 ps NVE, n = 3 seeds): cl_w30 on == off (identical trajectories); OH- in 30 waters (constructed, not equilibrated): rule fires at t = 0
  (E0 +47.9), stable, no NaN, median drift on +1.04 vs off -0.21 kcal/mol/ps (|drift| larger in 2 of 3): **not as good as off**. Seed 42 at verbosity 2: 153 FRAGENS plan
  changes on (0 off), net dE_jump +1.9 kcal/mol, the size of the drift difference: the +48 on the OH- variant makes the ensemble switch placements (n = 1, a reading).
- Tests: `cli_gfnff_28` (lone anion = F1.20 value, pairs, zwitterion, two-site anion, FD 1.0e-8 Eh/A methoxide + Na 6 A with groups); `cli_gfnff_*` 36/36 (1 GPU skipped)
  incl. `gfnff_param_fallbacks` (369); structinv 285/286 (known formic-acid rotate 3.7e-8; 4 new ion pairs excluded for gfn1/gfn2: SCF not converged, fd 1.3e-6);
  `check_docs.py` 2 known errors. Not run: GPU; V1 not built.

## F1.23 V1 narrower anionic-site hybridisation (Dec 15, 2026)

🤖 ⚙️, not reviewed; no ORCA. Two opt-ins on top of `rev_anion_hyb_protonated` (no effect without it; default = F1.22 bit for bit): `rev_anion_hyb_elements`
(String, "" = all; e.g. `N,P`: only these site elements change, the candidate search and the per-group count stay those of F1.22) and `rev_anion_hyb_co_fix`
(Bool: an O/S candidate still at sp from the reference CO rule, i.e. bare OH-/SH-, goes one step to sp2 instead of two to sp3). Cache key `|anionhyb_el=`, `|anionhyb_co=1` only when set.
- **Deviation from the task (agent decision):** the literal co_fix ("CO rule off, then sp3 by nb + 1") ends OH-/SH- at sp3 as F1.20 does, so V1b would equal F1.22 except at C. Built
  instead: one step. The literal form = elements `N,P,O,S` without co_fix (`V1b_lit`), measured too. V1a = `N,P`; V1b = `N,P,O,S` + co_fix.
- md5 gate (`f123_bitwise.py`, binary 57b6468b; the final `release_m` build 0c866399 after the CMake re-run gives equal md5 on 180 of 180 hold-out-3 single points, 975 structures): off and protonated alone = F1.22 975/975; V1a/V1b/V1b_lit on charge >= 0 = off 844/844; anions changed 8 / 28 / 28,
  all inside the F1.22 set (V1b_lit = F1.22 on 28 of 32; the other 4 are C sites). co_fix: OH- +24.3 instead of +47.7, SH- +20.1 instead of +26.4 kcal/mol anion energy.

| tuning data (SEEN: V1 derived from F1.20 on them), kcal/mol | off (b2) | F1.22 | V1a | V1b | V1b_lit |
|---|---|---|---|---|---|
| PA anions LOO-MAD, n = 35 (31 LOO) (ratio) | 28.46 | 29.86 (1.049) | 27.01 (0.949) | 28.56 (1.004) | 29.87 (1.049) |
| sd ratio (n = 31) | 1.80 | 2.02 | 1.87 | 1.94 | 2.02 |
| hold-out 1 MAD, n = 14 (ratio) / hold-out 2, n = 20 (ratio, sd) | 32.71 / 23.57 | 28.38 (0.868) / 16.75 (0.711, 2.86) | 29.03 (0.888) / 16.76 (0.711, 2.87) | 28.24 (0.864) / 16.71 (0.709, 2.86) | as F1.22 |
| element LOO 35 O / S (n = 7 / 5); N, P as F1.22 (22.9, 29.4) | 19.7 / 10.0 | 28.4 / 15.6 | 19.7 / 10.0 | 24.0 / 13.8 | 28.4 / 15.6 |
| series gap N / O (DLPNO +6.6 / +5.8) | 114.7 / 42.6 | 77.8 / 78.0 | 77.8 / 42.6 | 77.8 / 54.6 | 77.8 / 78.0 |
| sentinels worst change; PT carried rms fwd / bwd | - ; 13.26 / 6.16 | BH76 -1.27; 10.41 / 5.16 | all 0.000; = | BH76 -0.64, AHB21 -0.008; 13.07 / 5.83 | BH76 -1.27; 10.41 / 5.16 |

- Reading (in sample, no test): V1a keeps the N gain and removes the O/S loss (LOO 0.949; first form below 1); co_fix halves the OH-/SH- overshoot but V1b still loses at O
  (24.0 vs 19.7) and S; neither form meets the F1.20 criterion (A) (ratio <= 0.85, sd <= 1.4) on the data it came from; hold-out 1/2 numbers are no longer out of sample.
- Scorecard axes e (sugar), f (562 Q5 neutrals bitwise), cations: unchanged for all arms (`test_cases/revgfnff_scorecard/f123_*.md`, not tracked); `--with-md` not run.
- Hold-out 3 pre-registration: [REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md](REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md), 30 new saturated-site anions (N 12, P 8, O 5, S 5),
  constants frozen on the 69 tuning anions. **As specified it cannot decide**: P(sd ratio <= 1.4) about 0.02 for either arm; a true ratio 0.76 is unreachable (constants absorb the
  uniform shift; best expected ratio 0.81-0.83), P(criteria 1, 3, 4) 0.31 (V1a) / 0.42 (V1b) even if V1 is fully right. Operator decision on the criteria before ORCA (PREREG f).
- Checks: `cli_gfnff_29` (defaults bitwise, element filter, co_fix one step, unknown symbol error; FD gate V1b methoxide 1.0e-8, hydrosulfide 4.0e-9, methanide 6.4e-9,
  V1a dimethylamide 1.1e-8 Eh/A); `cli_gfnff_*` + `gfnff_param_fallbacks` 37/37 (1 GPU skipped); `check_gfnff_fallbacks.py` 373 literals, 0 mismatches; structinv 293/294
  (known formic-acid rotate 3.7e-8; new library structure `dimethylamide.r2scan3c`); `check_docs.py` 2 known errors + the untracked PREREG link. GPU: host topology only, not run. Files: `test_cases/revgfnff_q2b_evb/f123_bitwise.py`, `f123_tuning.py`, `f123_holdout3_predict.py` (`.out`, `.json`); `f123_sp/`, `f123_holdout3/` not for commit.

## F1.24 hold-out 3 result (Dec 15, 2026)

🤖 ⚙️, not reviewed. Version B of [PREREG](REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md) (operator choice, section i): V1a (`rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`) against off (frozen b2,
md5 a8c2bedf), 20 N and P anions (12 N, 8 P), r2SCAN-3c Opt+Freq + DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO (`_q0_orca`, P13, 80 jobs + 1 re-optimisation, 49.8 core-h, 6.3 h wall), element constants frozen on the 69 tuning
anions (recomputed, equal to table (c) to 0.006). V1a binary `release_m/curcuma` md5 0c866399 (not the registered 57b6468b): reproduces the 69 tuning errors of the scorecard with max deviation 0. 20 of 20 evaluable;
N2H3- acid had one imaginary mode, re-optimised from the displaced start (0 after; the saddle DLPNO is unused); rule fires at the registered site in 20 of 20; n_heavy unchanged; no exclusion.

| counted, n = 20 | value | threshold | met |
|---|---|---|---|
| B1 MAD ratio V1a/off (bootstrap 95 %, seed 20261215) | 0.702 [0.544, 0.930]; MAD 18.00 -> 12.64 kcal/mol (75.3 -> 52.9 kJ/mol) | <= 0.85 | yes |
| B2 pooled within-element sd of the predicted PA / sd(DLPNO) | V1a 3.29, off 4.80 | V1a <= off | yes |
| B3 Spearman (pred V1a, PA_DLPNO) | 0.811 | >= 0.5 | yes |
| B4 per-element MAD V1a / off | N 14.18/22.34 = 0.635 (n 12), P 10.32/11.49 = 0.898 (n 8) | <= 1.10 | yes |

**Result: V1a carries on the 20 N and P anions (ratio 0.702, refuted threshold 1.12 not near); O/S not tested.** Reading table (f): opt-in candidate, narrower than F1.22; default decision is the operator's.
Reported, not counted: (1) N n_heavy 2 (n = 6, d = -19) carries the gain: MAD 27.1 -> 14.1 (ratio 0.52), without them ratio 0.852 on n = 14 (alkyl N n_heavy 1, hydrazides, all P; P 0.898 alone, n = 8, CI not
computed); (2) role constant: ratio 0.428 [0.327, 0.545] (MAD 31.6 -> 13.5); element-mean range N-P of the role residual 47.2 -> 13.0 kcal/mol (tuning N-P: 50.9 -> 23.4; O/S absent, 4-element range not formable);
(3) bias (pred - DLPNO): off +7.0, V1a +1.5; N -2.7, P +7.7 (V1a); hetero n = 4: 31.8 -> 21.5, alkyl/ring n = 17: 17.1 -> 12.0; (4) within-element Spearman 0.441; (5) F1.22 arm = V1a on N/P (identical numbers, only O/S differ);
(6) B2 is easy to meet here (the sd ratio is 3-5 because the within-element spread of the DLPNO PAs is small); the evidence is B1 plus the N n_heavy 2 group, not P. Decisions beyond the PREREG: report threshold 24 -> 80 % of 20 = 16 (not
reached as a limit); role-constant and element-mean definitions in the script header (`DECISIONS_EXTRA`). One conformer, no ZPE, DLPNO as target (as F1.4). Files: `test_cases/revgfnff_q2b_evb/f124_holdout3_eval.py` (`.json`, `.out`), `_q0_orca/Q0_P14.md`.

## F1.25 V1a in react and opt-in bundles (Dec 16, 2026)

🤖 ⚙️, not reviewed; no src change, no build, no ORCA. Binary `release_m/curcuma` md5 0c866399 (= F1.24); base of part C frozen b2 a8c2bedf. Arms: off, V1a (`-gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P`),
all (F1.22 rule, scale only); react flags of Q7 (preset b2 + react + `react_frag_charge_ensemble` + `react_frag_proton_assign`, `disp_c6_fused false`). New library structures `amide-water30`, `methylamide-water25`, `nh3-hydroxide-water6.gfn2-scan0` (`f125_build.py`, not equilibrated).
- (a) Path NH3 + OH- -> NH2- + H2O in 6 waters: relaxed GFN2 scan (xtb 6.7.1, concerted r(N-H*) 1.00 -> 1.90 / r(O-H*) 1.90 -> 1.00 A, 37 frames; a first r(N-H*)-only scan jumped and was replaced, post hoc). GFN2 relays the proton: between frames 24 and 25 the N takes a proton from another water (NH3 + OH- again), so the path has one geometric jump (GFN2 step 8.5 kcal/mol).

| scan (`f125_scan.py`, n = 1 path, kcal/mol) | fresh | carried fwd | carried bwd |
|---|---|---|---|
| largest step off / V1a / all | 94.9 / 95.3 / 94.8 | 29.6 / 29.6 / 60.4 | 101.8 / 116.1 / 77.6 |
| largest step of dE = V1a - off; frames fired | 14.3 (at the relay); 10 of 37 | 0; 0 | 14.3 (relay); 11 |

- V1a fires only where the -1 variant sits on a 2-coordinate N; dE grows with the variant weight in steps <= 2.5 (0.3 -> 14.3 over 10 frames) and drops at the relay. Criterion (a) (<= 2 x off or <= 20) met, but off itself is rough (95-102 against a GFN2 range of 27), so the test is weak.
- (b, c) react MD (`f125_md.py`): 20 fs csvr 800 K, then 1 ps NVE from its restart; dt 0.25 fs read back from the restart dT and the log (= the dt Q8/Q9 really ran; task wording "800 K" taken, F1.22 itself ran 300 K). Fired = fresh -sp of every 20 fs frame differs from off.

| n = 3 seeds each | drift median (range), kcal/mol/ps | plan changes median (sum) | bond events median | max csv-row jump | fired frames; dE median |
|---|---|---|---|---|---|
| NH2- + 30 H2O off / V1a | -2.35 (-4.92..-2.12) / -3.63 (-7.52..-2.64) | 610 (1762) / 873 (2538) | 315 / 1111 | 0.5-1.7 / 4.1-7.8 | - / 108 of 153 from t = 0; +14.2 |
| CH3NH- + 25 H2O off / V1a | -2.62 (-3.88..-2.47) / -3.87 (-6.92..-1.77) | 0 (0) / 0 (576, seed 42) | 34 / 27 | 0.2-0.5 / 0.2-3.6 | - / 147 of 153 from t = 0; +34.0 |
| NH3 + OH- + 6 H2O off / V1a | -1.96 / -1.96, energies identical in all 4001 rows | 0 / 0 | 71 / 71 | 0.3-0.6 | 0 of 153 |

- 0 collapses (no NaN, 1000 fs, smallest distance >= 0.80 A) in 27 runs. **V1a is not react-suitable by the fixed criteria:** drift worse by 1.28 (NH2-) and 1.25 (CH3NH-) > 1.0 (n = 3, inside the seed range); plans 1.43x (NH2-), CH3NH- 576 vs 0 in seed 42.
- Cause (reading, n = 3): the rule raises the N-anion variants by +14 (NH2-) / +34 (CH3NH-) kcal/mol, so N takes protons from water (bond events 3.5x; CH3NH- seed 42) and the FRAGENS plans switch more often with larger jumps (plan changes with |dE_jump| > 1 kcal/mol 125-203 vs 64-84);
  variant rebuilds jump by up to 18.6 / 19.4 kcal/mol unweighted (off <= 5.7): the hyb step of the rule is a whole-step switch when a variant's N changes its neighbour count, not blended. Proton uptake by NH2-/CH3NH- is the GFN2 chemistry (path above), so part of the change is physical; the jump part is not.
- Fix sketch, not built (needs the react corner machinery, outside `rev_anion_hyb_*`): treat the sp2/sp3 choice of a fired site as two corners blended by the bond-order weight of its closest proton (as stage-1 corners), so the rule fades in with the N-H breaking; a variant-frozen rule would remove the jumps but adds history (Q6/Q7).

| part C (scorecard, kcal/mol (kJ/mol); n as F1.21) | b2 | C0 V1a | C1 +undo | C2 +CSR | C3 +CSR+undo | C4 +ionic_xh | C5 +window_cross |
|---|---|---|---|---|---|---|---|
| PA anion LOO (n 35) / cation LOO (n 29) | 28.46 (119.1) / 24.58 | 27.01 (113.0) / = | 27.01 / = | 31.57 (132.1) / 21.47 | 31.57 / 21.47 | 27.02 / +0.0005 | 27.01 / = |
| hold-out 1 (n 14) / 2 (n 20) MAD | 32.71 / 23.57 | 29.03 / 16.76 | = C0 | 46.46 / 54.69 | 46.46 / 54.69 | 29.04 / 16.76 | = C0 |
| sentinel worst counted change | - | 0.00 | 0.00 | PA26 +21.45, IL16 +1.79 | as C2 | W4-11 +0.54 | 0.00 |
| PT largest step fwd / bwd (7 systems) | 24.16 / 28.11 | = | = | 31.32 / 33.69 | as C2 | 23.91 / 28.51 | 25.20 / 28.79 |
| react NVE drift median (n 6, Cl-/H3O+ clusters) | -6.33 | -6.33 | -2.54 | -6.20 | -4.72 | -5.33 | -5.90 |
| neutrals bitwise (Q5 390, 975-set 695, sugar 345) | - | yes | yes | yes | yes | no (265/569/345 differ) | yes |
| rule: no axis worse, one better | - | yes | **yes** | no | no | no | no (PT clh2o fwd 11.63 -> 17.57) |

- Interactions (single switches S1/S2/S4/S5 without V1a, `f125_S*`): additive on every axis except CSR x V1a on PA (LOO -0.67, hold-out 1 -0.60, hold-out 2 -0.39 below the sum) and CSR x undo on the NVE drift (-2.32 below the sum, n = 6); CSR alone already fails (PA anions +5.23, hold-out 2 +38.3).
- **Reading:** C1 (V1a + `react_undo_energy_consistent`) passes the scorecard rules, but its react axis holds no N/P anion (V1a never fires there, C0 = b2 in all 6 runs); with part B V1a fails the react criterion, so no charge-state react preset is proposed; S1 (undo alone) remains the only react gain. Late decision: rule checks use the scorecard's +0.01 PT tolerance and treat C4's cation +0.0005 as worse.
- Files: `test_cases/revgfnff_q2b_evb/f125_build.py`, `f125_scan.py`, `f125_md.py`, `f125_scorecard.py` (`.out`, `.json`), `test_cases/revgfnff_scorecard/f125_C*.md/.json`, `f125_S*.md/.json`; `f125_sp/` not for commit. Not run: GPU, P anions in react, O/S (V1a does not touch them).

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
