# RWP-Q Q49: do GFN-FF H-bond energies over-bind N acceptors with water? DLPNO-CCSD(T) reference (Dec 20, 2026)

Status: AI-generated, machine-run, not human-reviewed. Measurement only (no source change, no rebuild, no commit). Pre-registration: `test_cases/revgfnff_q49/PREREG.md` (written before any job; the
section "Late decisions" was appended after the complex stage and changes none of the rules). Scripts and small results: `test_cases/revgfnff_q49/` (`q49_build.py`, `q49_orca.py`, `q49_models.py`,
`q49_analyse.py`, `q49_ref_T.json`, `q49_ref_D.json`, `q49_models.json`, `q49_analyse.out`). Run directories `runs_*` are large and not for commit.

## Question and answer in plain words
The branch `origin/feature/hybrid-qmmm-gfnff` (REV_GFNFF_TODO entries 23 and 24) reports that the GFN-FF H-bond term over-binds nitrogen acceptors with water (NH3 and pyridine, n = 1 each), with native GFN2
as reference. Against DLPNO-CCSD(T)/aug-cc-pVTZ with counterpoise (n = 10 complexes) the answer is split:
- Over-binding is real for NH3 (-2.9 kcal/mol = -12.0 kJ/mol), pyridine (-3.0 = -12.3) and aniline (-4.0 = -16.5), n = 3 complexes. It is absent for the alkyl amines CH3NH2 (-1.0), (CH3)2NH (+0.4) and
  (CH3)3N (-0.1), n = 3. The pre-registered rule M2 (mean error of the N set <= -1.5 and 1.5 below the O set) is not met: N set -1.3 (n = 5), O set -0.4 (n = 3), difference -0.9, for gfnff and for revgfnff b2.
- GFN2 is not a usable reference for N acceptors: it under-binds all six by +1.0 to +2.3 kcal/mol (mean +1.7, n = 6); M3 fails for N (1.68 > 1.0) and holds for O (0.75, n = 4).
- For tertiary-amine N (PDMAEMA-type, here only (CH3)3N, n = 1) GFN-FF is within 0.15 kcal/mol of DLPNO at the optimum. The basicity scale N:0.5 of the branch, emulated on E_HB, would leave it 2.7 kcal/mol too weak.

## Method (as registered)
- 10 complexes, water donor, one H-bond: N acceptors NH3, CH3NH2, (CH3)2NH, (CH3)3N, pyridine, aniline (n = 6); O acceptors H2O, CH3OH, (CH3)2O, formamide (n = 4). Geometry: r2SCAN-3c TightSCF Opt, ORCA 6.1.0.
  No frequency job; minima not proven. Reference: DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF, E_int = E(AB) - E(A in AB basis) - E(B in AB basis), monomers frozen at the complex geometry.
  T1 max 0.016 (formamide), all < 0.03, no SCF failures (n = 25 geometry sets with 3 jobs each).
- Models: binary copy of `release_m/curcuma`, md5 477e49a06c8d398cd3efd451e046e5a5 (unchanged after the runs); `-sp -verbosity 2 -threads 1`, E_int = E(AB) - E(A) - E(B) in the complex geometry, no CP.
  E_HB = H-bond line of the energy decomposition; E_HB,int = complex minus monomers (total intermolecular HB term, no per-triple output in the CLI).
- Scans: H...A 1.600-2.600 A, 7 points, water rigid along A -> H, acceptors NH3, (CH3)3N, pyridine, H2O (n = 4 curves, 28 geometries).

## M1 Interaction energies and errors (kcal/mol; 1 kcal/mol = 4.184 kJ/mol; e = model - DLPNO, negative = over-binding)
| complex | DLPNO | gfnff | revgfnff b2 | GFN2 | e gfnff | e b2 | e GFN2 | E_HB,int gfnff |
|---|---|---|---|---|---|---|---|---|
| NH3 | -6.13 | -9.01 | -9.00 | -5.09 | -2.88 | -2.87 | +1.04 | -6.47 |
| CH3NH2 | -7.00 | -7.97 | -7.95 | -5.20 | -0.97 | -0.95 | +1.80 | -5.65 |
| (CH3)2NH | -7.51 | -7.13 | -7.12 | -5.23 | +0.38 | +0.39 | +2.28 | -5.05 |
| (CH3)3N | -7.50 | -7.64 | -7.63 | -5.52 | -0.14 | -0.13 | +1.98 | -5.64 |
| pyridine | -6.68 | -9.62 | -9.61 | -5.14 | -2.95 | -2.93 | +1.54 | -7.08 |
| aniline | -4.79 | -8.73 | -8.72 | -3.35 | -3.95 | -3.94 | +1.44 | -6.24 |
| H2O (dimer) | -4.68 | -5.50 | -5.49 | -4.89 | -0.82 | -0.81 | -0.21 | -2.62 |
| CH3OH | -5.05 | -5.23 | -5.22 | -4.17 | -0.18 | -0.17 | +0.89 | -1.92 |
| (CH3)2O | -5.62 | -5.83 | -5.82 | -4.84 | -0.22 | -0.20 | +0.78 | -2.42 |
| formamide | -6.62 | -6.15 | -6.13 | -5.51 | +0.48 | +0.49 | +1.11 | -2.35 |

Mean +- standard deviation (n-1) of e (kcal/mol; gfnff / revgfnff b2 / GFN2):
- N, all (n = 6): -1.75 +- 1.75 / -1.74 +- 1.75 / +1.68 +- 0.44 (gfnff -7.3 kJ/mol).
- N set without aniline (n = 5): -1.31 +- 1.54 / -1.30 +- 1.54 / +1.73 +- 0.47.
- O, all (n = 4): -0.18 +- 0.53 / -0.17 +- 0.53 / +0.64 +- 0.59.
- O set without formamide (n = 3): -0.40 +- 0.36 / -0.39 +- 0.36 / +0.48 +- 0.60.
revgfnff b2 and gfnff differ by <= 0.03 kcal/mol in every complex (same HB term).

## Rules
- M2 "N over-binding is real": FALSE for gfnff and revgfnff b2 (N set -1.31 / -1.30, n = 5; O set -0.40 / -0.39, n = 3; difference -0.91, needed <= -1.5 and 1.5 below). With aniline in the N set (n = 6) the mean is -1.75, below -1.5,
  but the second condition (difference to the O set 1.35 to 1.36) is also not met; the registered set is n = 5. The result is a split by acceptor type, not a uniform N effect (n = 3 over-bound against n = 3 not).
- M3 "GFN2 is a usable reference": FALSE for N (mean |e| 1.68, max 2.28, n = 6), TRUE for O (0.75, max 1.11, n = 4); not usable unrestricted. GFN2 under-binds every N complex.
- M4 emulation (E_int - (1 - f) E_HB,int, f = 0.5, aniline 0.15; not a branch binary): N all (n = 6) mean e gfnff -1.75 -> +1.62, revgfnff -1.74 -> +1.64, sd 1.75 -> 1.05; the registered "helps" criterion
  (smaller |mean e| for both models) is met, by 0.13 kcal/mol. N set without aniline (n = 5): -1.31 -> +1.68 (gfnff), the |mean| grows. Per complex gfnff after scaling: NH3 +0.36, pyridine +0.59, aniline +1.36 (improved),
  CH3NH2 +1.86, (CH3)2NH +2.91, (CH3)3N +2.68 (overshoot, under-binding). Bias of the emulation: E_HB,int includes N-H...O(water) triples of the amine donors, which the branch factor does not scale.
- M5 curve shape (r_min by 3-point parabola, rise = E(1.25 r_min) - E(r_min), natural cubic spline; n = 4 curves). Levels: NH3 and H2O at aug-cc-pVTZ and aug-cc-pVDZ, (CH3)3N and pyridine at aug-cc-pVDZ only (late decision, below).
  | acceptor | ref level | r_min ref (A) | gfnff - ref (A) | rise ref (kcal/mol) | rise gfnff / ref | GFN2 - ref (A) | rise GFN2 / ref |
  |---|---|---|---|---|---|---|---|
  | NH3 | aTZ | 2.011 | +0.015 | 1.59 | 1.79 | -0.111 | 0.97 |
  | NH3 | aDZ | 2.077 | -0.051 | 1.45 | 1.96 | -0.177 | 1.06 |
  | H2O | aTZ | 2.000 | +0.006 | 1.30 | 1.43 | -0.095 | 1.11 |
  | H2O | aDZ | 2.053 | -0.047 | 1.19 | 1.55 | -0.148 | 1.21 |
  | (CH3)3N | aDZ | 1.978 | +0.090 | 1.85 | 1.40 | -0.069 | 0.85 |
  | pyridine | aDZ | 2.014 | +0.012 | 1.57 | 1.80 | -0.111 | 0.93 |
  GFN-FF puts r_min within 0.02 A of the reference at aTZ (NH3, H2O; n = 2) and 0.09 A farther out for (CH3)3N (aDZ, n = 1). Its curve is steeper than the reference on the long-range side by a factor 1.4-2.0 for all four acceptors, including
  water (1.43), so the shape deviation is not N-specific; at aDZ the (CH3)3N ratio is the smallest (1.40). GFN2 has r_min 0.07-0.18 A too short and the right rise (0.85-1.21). Curve values are in `q49_analyse.out`.
  Calibration aDZ against aTZ on the same curves (NH3, H2O; n = 2): max |E_int(DZ) - E_int(TZ)| 1.33 and 1.10 kcal/mol (largest at 1.600 A), r_min +0.05 to +0.07 A, rise ratio 0.91 and 0.92. The aDZ curves of (CH3)3N and pyridine inherit this.

## What this says for the earlier claim and for PDMAEMA
- The branch numbers are reproduced (GFN2 NH3 -5.09 vs -5.4, HB term -6.47 / -7.08 vs -6.3 / -6.8, water dimer -2.62 vs -2.7; different geometries). What changes is the reference: GFN-FF over-binds NH3 and pyridine by 2.9 and 3.0 kcal/mol
  against DLPNO, not 3.0 and 3.9 as against GFN2, because GFN2 itself under-binds them by 1.0 to 1.5.
- A single factor N:0.5 fitted to GFN2 follows GFN2's under-binding: on the three alkyl amines (n = 3, incl. the tertiary amine) it would worsen the agreement with DLPNO from +-1.0 to +1.9 ... +2.9 kcal/mol (emulation).
  The error pattern in the data (n = 3 acceptors over-bound by 2.9-4.0, n = 3 alkyl amines within 1.0) suggests a dependence on the acceptor environment (NH3, aromatic and conjugated N against alkylated sp3 N) rather than on the element N;
  with n = 3 against n = 3 and one geometry each this is a hypothesis, not a result.
- For PDMAEMA only (CH3)3N is a model (n = 1, water at the lone pair, no ester, no second amine): error -0.14 (T level). Not tested: protonated amine, several waters, the polymer environment, the second shell.

## Not tested, caveats
- Geometries are r2SCAN-3c optima (not model optima; model r_min within 0.02 A for NH3, H2O, pyridine). Monomer deformation, thermal and many-body effects excluded. One water per complex, one conformer per complex, no frequencies.
- Model energies without BSSE correction (they have no basis set); DLPNO with CP. Residual DLPNO and basis errors not quantified (aTZ vs aDZ differences above give the scale, 0.1-1.3 kcal/mol).
- GFN2 here is native curcuma GFN2 (not compared with tblite in this study). E_HB,int is the total intermolecular HB term.
- n = 10 complexes, n = 4 curves, one machine; the M2 rule compares n = 5 with n = 3.

## Late decisions and incidents (named, not hidden)
- Disk 97-99 % full: 3 of the 30 complex jobs (aniline AB and A, pyridine A) failed with a scratch error in the 8-parallel run and were rerun alone; the wall time (not the result) changed. Scratch of a heavy job: 6-19 GB.
- The aug-cc-pVTZ scans of (CH3)3N and pyridine (about 16 core hours, 2 heavy jobs at a time because of the disk, about 8 h wall) were replaced by aug-cc-pVDZ for all four scans (PREREG "Late decisions"); NH3 and H2O at aTZ exist as well (cheap) and give the calibration.
  Cost gate (60 core hours) was not the reason. Jobs counted: aTZ 9.2 core hours (76 jobs) + aDZ 3.3 (84 jobs) + r2SCAN-3c optimisations 0.24 = 12.8 core hours (estimate 36 central), plus about 3 core hours of failed or killed jobs (not counted exactly).
  One partial aTZ job set of (CH3)3N (s0, three jobs) exists and is unused.
- (CH3)3N: first optimisation failed the acceptance rule (2.59 A, rule 2.6 A; the contact is the bound water H to a methyl C); restarted once from the tilted start (energy 0.07 mEh lower, rule met 2.62 A), that optimum is used.
  Formamide: both starts "REJECT" by the rule (bound water H to the carbonyl C 2.48 A); geometry is a single O...H-O bond (H...O 1.94 A, free water H 3.4 A from any atom); kept, flagged. CH3NH2: the optimisation stopped at 50 cycles, continued from the last geometry (2 cycles).
- A pkill pattern that matched too widely stopped the first optimisation driver once; only my own jobs were running (checked by process list), no other session's job was affected as far as visible.
