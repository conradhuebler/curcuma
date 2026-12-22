# RWP-Q Q54: does the valence state of the N acceptor explain the GFN-FF H-bond over-binding? 22 N...H-OH complexes against DLPNO-CCSD(T) (Dec 22, 2026)

Status: AI-generated, machine-run, not human-reviewed. Measurement only (no source change, no rebuild, no commit). Pre-registration: `test_cases/revgfnff_q54/PREREG.md` (written before any job; criteria unchanged).
Scripts and small results: `test_cases/revgfnff_q54/` (`q54_common.py`, `q54_build.py`, `q54_orca.py`, `q54_models.py`, `q54_analyse.py`, `q54_ref_T.json`, `q54_models.json`, `q54_analyse.out`).
Q49 geometries and DLPNO energies are reused from `test_cases/revgfnff_q49/`. Run directories `runs_*` are large and not for commit.

## Answer in plain words
Does the valence state of the N (substituent count, sp3 against aromatic, conjugated, sp, imine) explain the over-binding of the H bond to water, and does a scale per valence state help? No on both counts, at n = 22.
- The class explains 43 % of the variance of the gfnff error (eta^2 = 0.434, 8 classes, n = 22). A random relabelling of the same 22 errors gives 0.33 on average; the permutation p is 0.23. The pre-registered rule needed eta^2 >= 0.5 and a leave-one-out error 30 % below the global mean: eta^2 fails, the ratio is 1.01 (no gain).
- A scale factor per class, fitted on half of the complexes (n = 14), makes the other half (n = 8) worse: mean |e| 1.62 -> 2.25 kcal/mol (+39 %), the rule needed -40 %. A single N factor (0.78) does better on the same half: 1.62 -> 1.05 (-35 %, also below the -40 % bar).
- The error is not set by the class: the aromatic ring N alone splits into over-bound (pyridine -2.95, 2-methylpyridine -2.65) and under-bound (imidazole +1.56, pyridazine +1.73, pyrimidine +0.79). Over-binding goes with a large HB term (r(e, E_HB,int) = 0.67, n = 22, post hoc), not with the valence state.
- Recommendation for the design rule (element x valence state, no group table): do not introduce an N basicity scale per valence state on this evidence. The recommended next measurement is what makes the HB term large for pyridine and 2-methylpyridine and small for the diazines (candidates: the N charge from EEQ, the neighbour coordination), not another class split.

## Method (as registered)
- 16 new complexes, one water (donor), r2SCAN-3c TightSCF optimum (ORCA 6.1.0), CP-DLPNO-CCSD(T)/aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF, monomers frozen, 3 jobs per complex (48 jobs, rc 0, T1 max 0.014, no SCF failure);
  plus the 6 N complexes of Q49 (same level) = n = 22; the 4 O complexes of Q49 are reference only.
- Models: binary copy of `release_m/curcuma`, md5 b7e831264bca42be8f73596ca0e79eeb (checked after the runs, unchanged); `-sp -verbosity 2 -threads 1`, gfnff, revgfnff (b2), gfn2 native; E_int = E(AB) - E(A) - E(B), E_HB,int from the H-bond line.
  The Q49 complexes were re-run with this binary (e identical to the Q49 report within 0.01).
- Classes (n): nh3 1, prim 3 (CH3NH2, ethylamine, isopropylamine), sec 3 ((CH3)2NH, diethylamine, pyrrolidine), tert 3 ((CH3)3N, dimethylethylamine, N-methylpyrrolidine), arom 5 (pyridine, imidazole N3, pyrimidine, pyridazine, 2-methylpyridine),
  conj 3 (aniline, N-methylaniline, p-toluidine), nitrile 2 (acetonitrile, HCN), imine 2 (methylenimine, N-methylmethylenimine).

## Results (kcal/mol; 1 kcal/mol = 4.184 kJ/mol; e = model - DLPNO, negative = over-binding)
Mean +- sd (n-1) of e, gfnff (revgfnff b2 within 0.02; GFN2 last column):
| class | n | e gfnff | e GFN2 | members e gfnff |
|---|---|---|---|---|
| nh3 | 1 | -2.88 | +1.04 | -2.88 |
| prim | 3 | -0.98 +- 0.13 | +1.64 +- 0.14 | -0.97, -0.86, -1.11 |
| sec | 3 | -0.16 +- 1.11 | +1.93 +- 0.72 | +0.38, -1.43, +0.58 |
| tert | 3 | -0.27 +- 0.27 | +1.76 +- 0.22 | -0.14, -0.58, -0.09 |
| arom | 5 | -0.30 +- 2.31 | +1.59 +- 0.33 | -2.95, +1.56, +0.79, +1.73, -2.65 |
| conj | 3 | -3.22 +- 1.17 | +1.46 +- 0.02 | -3.95, -1.88, -3.85 |
| nitrile | 2 | -1.48 +- 0.23 | +0.76 +- 0.02 | -1.64, -1.31 |
| imine | 2 | -1.08 +- 2.40 | +1.67 +- 0.08 | +0.62, -2.78 |
| all N | 22 | -1.06 +- 1.65 (-4.4 kJ/mol) | +1.55 +- 0.42 | |
GFN2 under-binds all 22 N complexes (+0.74 to +2.42); as in Q49 it is not a usable reference for N acceptors. Per-complex table: `q54_analyse.out`. Over-bound by more than 1.5 (n = 8 of 22): NH3, pyridine, 2-methylpyridine, aniline, N-methylaniline, p-toluidine, acetonitrile, N-methylmethylenimine.

## Pre-registered tests (gfnff decisive; revgfnff b2 identical to 0.001 in every number)
- (2) eta^2 = 0.434 (n = 22, k = 8), null mean 0.333, permutation p = 0.2308 (20000, seed 1), epsilon^2 = 0.151; LOO-MAD class prediction 1.41, global mean 1.40, ratio 1.01. Rule (eta^2 >= 0.5 and ratio <= 0.7): NOT MET.
  GFN2 (for orientation): eta^2 0.576, p 0.0515, ratio 0.84, not met either.
- (3) Split, within class alphabetically, positions 1, 3, 5 train (n = 14), 2, 4 test (n = 8). Per-class factors f_c (train): nh3 0.56, prim 0.82, sec 0.90, tert 0.94, arom 1.43, conj 0.38, nitrile 0.51, imine 1.20.
  Test mean |e|: unscaled 1.62, per class 2.25 (+39 %): rule (<= -40 %) NOT MET. Pyridine and 2-methylpyridine (test) go from -2.95 / -2.65 to -5.96 / -5.55, because the train members of arom are the under-bound diazines and imidazole (f = 1.43, i.e. strengthening).
  Swapped split (not a criterion, train n = 8, test n = 13): 1.45 -> 1.20 (-18 %).
- (4) Single N factor fitted on the same 14: f = 0.78, test mean |e| 1.05 (-35 %); the per-class scale is not better than the single factor (by >= 0.2 it would be); f = 0.5 (the Q49 emulation) 1.25 (-23 %). Swapped split: single f 0.72, 1.50 (+3 %), per class 1.20.
  The single factor improves one fixed split and fails the swapped one; both are n <= 13 on one geometry per complex.
- Bias of the emulation (as in Q49): E_HB,int is the total intermolecular HB term, including N-H...O(water) triples of the amine donors.

## Check of the claims of the Fable review (REV_GFNFF_FABLE_SYNTHESIS_SOLVENT_CHARGE_2026-12-22.md)
- eta^2 0.43, p 0.23, test half +39 % (n = 22): reproduced (0.434, 0.2308, +39 %); the Fable run and this run use the same scripts and data.
- Aromatic ring N splits (pyridine -2.95, pyridazine +1.73): confirmed (n = 5: -2.95, -2.65, +0.79, +1.56, +1.73).
- Geometry acceptance (not checked in the review): 15 of 16 new complexes pass the Q49 rule (H...N 1.89-2.24 A, other heavy atom > 2.6 A from the bound H). N-methylaniline fails in both starts (C3 at 2.59 A and 2.58 A from the bound H, rule 2.6 A) and stays by the registered keep rule
  (H...N 2.12 A, N is the closest heavy atom to the bound H, 2.12 against 2.58 A); the two optima differ by 0.2 microEh, so the tilted start gives the same minimum. Without N-methylaniline: eta^2 0.475, p 0.19 (n = 21, post hoc): same verdict.
- Constant E_HB beats the model: direction confirmed, value not. Replacing E_HB,int by a constant (mean over the other complexes, n = 21 each, leave-one-out) gives mean |error| 1.23 (in-sample with the mean -5.18: 1.22; the review quotes 1.06 with a constant of -4.12, which I cannot reproduce from E_HB,int;
  the quantity may differ). The comparison numbers: raw model mean |e| 1.58, leave-one-out global mean shift 1.40, single factor on E_HB (leave-one-out, n = 22) 1.31. The review's 1.58 is the uncorrected mean |e|, not a leave-one-out number. All of this is post hoc, not registered.
- S66 confirms pyridine (+2.58 / +1.81): not checked here (S66 not part of this work).

## Design rule (element x valence state, no group table)
- Classes of atom-level type (neighbour count, aromatic flag, sp): nh3, prim, sec, tert, arom, nitrile. Group-like or borderline: conj (needs the pi status of the neighbour C), imine (needs the double-bond partner).
- Verdict at n = 22: no valence-state rule of either kind is supported; a rule on the aromatic flag fails inside its own class.

## Not tested, caveats, late decisions
- One water, one conformer and one r2SCAN-3c geometry per complex (not model optima), no frequencies; monomer deformation and many-body effects are excluded; CP-DLPNO residual error 0.1-1.3 kcal/mol (Q49 calibration). Models without BSSE.
- The class split of 22 complexes with 8 classes has low power: eta^2 of random labels is 0.33, the p value 0.23 does not exclude a real effect of 0.2-0.3 in eta^2; it does not support one.
- Cost: 48 jobs 35.2 core hours (sum of job wall times; estimate 27.9) plus 0.84 for the r2SCAN-3c optimisations: 36.0 core hours, above the 29 central and inside the 38 band; the gate (start only if central <= 35) was met. Another session ran DLPNO in parallel; my jobs at most 4 at once; disk 83 % to 89 %, never above 90 %; scratch of a heavy job was about 25 GB.
- Late decisions: none changed a rule. N-methylaniline kept by the registered rule (see above). Post-hoc numbers are marked "post hoc".
