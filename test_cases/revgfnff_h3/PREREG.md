# H3 pre-registration (written Dec 25, 2026, before any geometry or energy exists; do not edit afterwards)

Question: does `-gfnff.rev_tm_x_depth 46.5` (D_X, fitted on MOR41 only) help on oxidative additions outside MOR41?

Criterion of the Fable report (lever 3, B3), verbatim: "Regel erfuellt wenn auf >= 12 konstruierten oxidativen Additionen ausserhalb MOR41
(>= 4 mit 3d-Metall, Referenz natives GFN2) MAD mit Schalter <= 0,6 x ohne und mittlerer Fehler innerhalb +-20 kcal/mol; widerlegt bei
Ueberkorrektur der 3d-Faelle (mittlerer Fehler < -30) oder Gewinn < 20 %."

## (a) Reaction list (A-B + M(L)n -> M(A)(B)(L)n; neutral, closed-shell singlet, charge 0, spin 0)
Primary list R1-R15 (9 with 4d/5d, 6 with 3d). Ligand order L1 L2 L3 L4 as in the builder (build.py).
| id | metal | ligands | substrate A-B |
|---|---|---|---|
| R1 | Rh | NH3 NH3 Cl CO | H2 |
| R2 | Ir | NH3 NH3 Cl CO | CH3-Cl |
| R3 | Ir | NH3 NH3 Cl CO | Cl2 |
| R4 | Pd | PH3 PH3 | CH3-Cl |
| R5 | Pt | PH3 PH3 | H2 |
| R6 | Pt | PH3 PH3 | Cl2 |
| R7 | Os | CO CO CO CO | H2 |
| R8 | Ru | CO CO CO CO | CH3-Cl |
| R9 | Pd | NH3 NH3 | Cl2 |
| R10 | Ni | PH3 PH3 | H2 |
| R11 | Ni | PH3 PH3 | CH3-Cl |
| R12 | Fe | CO CO PH3 PH3 | H2 |
| R13 | Co | PH3 PH3 Cl CO | H2 |
| R14 | Fe | CO CO PH3 PH3 | CH3-Cl |
| R15 | Ni | NH3 NH3 | H-Cl |
Reserves (used only in this order and only if fewer than 12 primary reactions are valid): R16 Pd PH3 PH3 + H2; R17 Ni PH3 PH3 + Cl2;
R18 Ru CO x4 + H-Cl; R19 Fe CO CO PH3 PH3 + H-Cl.
MOR41 overlap: MOR41 metals include Rh, Ir, Pd, Pt, Ru, Fe, Co, Ni; ligand sets of MOR41 are PMe3, PCy3, CO (Fe(CO)4, Ni(CO)3, Cr(CO)5),
Cp, COD, N-donors of larger size. No reaction above has the ligand set AND substrate of a MOR41 reaction. Nearest neighbours
(documented, not removed): Ru(CO)4 / Os(CO)4 and Fe(CO)2(PH3)2 are carbonyl-phosphine sets with CO/PMe3 in MOR41 on other metals/substrates;
Pd/Pt(PH3)2 vs MOR41 Pt/Pd with PMe3/N donors (substrates H2, CH3Cl, Cl2 on Pt(PH3)2: Cl2 and CH3Cl never appear as a MOR41 substrate).
Substrate H2 on Rh/Ir/Pt/Os is in MOR41 for other ligand sets (reactions 6-9).

## (b) Geometries
Constructed by `build.py` from ideal-geometry templates (linear ML2, planar ML4, octahedral product with cis A,B), then every
species (complex, product, free substrate H2/CH3Cl/Cl2/HCl) optimised with native `-method gfn2 -opt` (curcuma, release_m4, md5 f4198c96,
default optimiser, 1 thread). One optimisation per species, no conformer search, no restarts. Validity of a reaction (all three needed):
(i) the optimisation of complex, product and substrate converged (last gradient norm < 1e-3 Eh/Bohr in the step table) and the SCF
produced no error; (ii) in the optimised product every metal-ligand contact present in the constructed geometry (distance < 1.25 x
sum of covalent radii) is still present, and A, B are bonded to M and not to each other (A-B distance > 1.25 x covalent sum; for H-H the threshold is 1.0 A, i.e. an intact H2 sigma complex is invalid); (iii) the
optimised complex keeps all its M-L contacts. A failure is reported individually and the reaction is excluded from the primary
analysis (it stays in a secondary all-converged table). No geometry is re-built or re-started after seeing an energy.

## (c) Reference
Native curcuma GFN2 reaction energy, dE = E(product) - E(complex) - E(substrate), same GFN2-optimised geometries, -sp. NOT DLPNO.
Every statement is "gain against GFN2, not against the truth" (GFN2 is only an approximation for transition-metal energetics; it
may also be wrong in sign for the 3d additions, and singlet states are forced for Fe/Co/Ni).

## (d) Arms
Single points (-method revgfnff = preset b2, charge 0, spin 0, `-gfnff.cache_topology false`, 1 thread) on the GFN2 geometries:
arm B = b2 without switch; arm T = b2 + `-gfnff.rev_tm_x_depth 46.5`. error = dE(arm) - dE(GFN2), kcal/mol (627.5094740631).

## (e) Statistics
Per group (all, 3d, 4d/5d) with n: MAD and mean signed error for B and T; paired difference d_i = |err_T,i| - |err_B,i|, mean and 95 %
percentile bootstrap interval (10000 resamples of reactions, seed 1; interval for n < 6 per group is labelled uninformative).
Gain = 1 - MAD_T/MAD_B. Reported also: median, max |err|.

## Verdict rules (fixed now)
- Rule met: n_valid >= 12 with >= 4 valid 3d reactions, MAD_T <= 0.6 MAD_B (all valid), and mean signed error of T in [-20, +20].
- Refuted: mean signed error of T over the valid 3d reactions < -30 (over-correction), or gain (all valid) < 20 %.
- Otherwise: not met, not refuted (stated with the numbers). If n_valid < 12 or valid 3d < 4: the criterion's reach is stated, no verdict.
Expectation (stated before measuring): D_X shifts every OA by about 2 x 46.5 = -93 kcal/mol (two new X-type bonds, ligand fragment
H, Cl, CH3 all odd). In MOR41, b2 errors on OA of heavy metals are about +80 without the switch, so for Rh/Ir/Pd/Pt/Ru/Os I expect the
mean error to move from about +60..+100 into -20..+20 (rule met on the 4d/5d subgroup, weak confidence, n = 9). For 3d metals the
real OA is less exothermic, GFN2 shows this, but the switch is metal-blind and gives the same -93 shift; I expect over-correction
there (mean error below -30 is plausible, about 40 % probability), which would refute the lever. Blind spots: X2 (Cl2) additions
involve no extra Cl-M parity trick (Cl odd, X-type), so they should move like H2.
