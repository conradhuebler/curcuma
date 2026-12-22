# Q54 pre-registration (written before any ORCA or model number of this study; Dec 21, 2026)
Question: does the valence state of the nitrogen acceptor (number of substituents, sp3 against aromatic / conjugated / sp / sp2-imine, alkyl against H) explain the GFN-FF
H-bond over-binding of N...H-O(water) found in Q49 (n = 3 of 6 N complexes over-bound by 2.9-4.0 kcal/mol, n = 3 within 1.0), and does a basicity scale per valence state help?
Operator-approved (ORCA, estimate about 20 core hours). Measurement only: no source change, no rebuild, no commit. Result may be "open". Source of the idea: REV_GFNFF_TODO entries 46, 47;
lever row "N acceptors over-bind" in REV_GFNFF_QMMM_LEVERS_2026-12-21.md.

## Systems: 16 new complexes (one H2O, water = donor, one H-bond to the acceptor N), plus the n = 6 N complexes of Q49 (reused, `../revgfnff_q49/q49_ref_T.json`, `q49_models.json` is not reused: models are rerun with the Q54 binary)
Classes of the N acceptor (the class is defined now; n = Q49 + new):
| class | members (Q49 reused / new) | n |
|---|---|---|
| nh3 (0 heavy substituents) | NH3 / - | 1 |
| prim (sp3, 1 substituent) | CH3NH2 / ethylamine, isopropylamine | 3 |
| sec (sp3, 2 substituents) | (CH3)2NH / diethylamine, pyrrolidine | 3 |
| tert (sp3, 3 substituents) | (CH3)3N / dimethylethylamine, N-methylpyrrolidine | 3 |
| arom (aromatic ring N, no H) | pyridine / imidazole (N3), pyrimidine, pyridazine, 2-methylpyridine | 5 |
| conj (amino N on an aromatic ring) | aniline / N-methylaniline, p-toluidine | 3 |
| nitrile (sp) | - / acetonitrile, HCN | 2 |
| imine (sp2, C=N, no ring) | - / methylenimine, N-methylmethylenimine | 2 |
N total n = 22 (new n = 16); 7 classes with n >= 2 (nh3 has n = 1). Heavy atoms incl. the water O: 3 to 9 (limit 12 respected).
Why these: classes follow the levers row (aromatic 2-coordinate N, 3-coordinate N in a pi system, sp3 N by substituent count) plus sp and imine as the remaining hybridisation states of N.
The Q49 O acceptors (n = 4) are shown for reference, never inside the eta^2 and fit numbers. Not chosen: amide N (no sensible acceptor), 4-aminopyridine (water goes to the ring N, not the amino N), triethylamine (size).
Which classes are group-like (a functional-group table in disguise) and which atom-level, stated now: atom-level = nh3, prim, sec, tert (neighbour count of the N), arom (aromatic flag of the own N), nitrile (one neighbour, sp);
group-like or borderline = conj (needs the pi status of the neighbour C, a neighbour property), imine (needs the double-bond partner). The report repeats this and states which classes the result needs.

## Geometry and reference (as Q49, same scripts `../revgfnff_q49/q49_build.py`, `q49_orca.py`)
Open Babel MMFF94 monomer, water on the acceptor lone-pair axis (opposite of the sum of unit vectors to the N neighbours), H...N 1.95 A start, r2SCAN-3c TightSCF Opt (ORCA 6.1.0 `/opt/orca_6_1/orca`).
Acceptance rule of Q49 (bound water H on the acceptor N < 2.3 A and closest water H to any other heavy atom > 2.6 A); a rejected optimum is restarted once from the tilted start; if both are rejected the
geometry stays if the bound H...N < 2.3 A and N is the closest heavy atom to the bound H (flagged "kept, flagged"); otherwise the complex is dropped and its class n reduced (reported). No frequency job.
Reference: `DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF`, %maxcore 2800, 1 core per job, counterpoise 3 jobs per geometry, monomers frozen at the complex geometry. T1 reported.
Operating rules: at most 4 ORCA jobs at once, disk guard (no new job below 30 GB free; stop and report above 90 % used, `df -h /` checked between batches), scratch removed after each job, runs in `runs_*` (not committed).
Cost estimate before any job (fit to the Q49 measured wall times, 10 complexes: heavy ab and a jobs, light b job; basis count N_bf = 46 per heavy atom + 23 per H; sp3 class t = 3478 s (N_bf/483)^3.47,
all pi-containing complexes t = 6387 s (N_bf/483)^3.47, anchored on Me3N and pyridine, aniline reproduced within 2 %; residual of a single power law in Q49 up to 33 %):
sum over the 16 new complexes 27.9 core hours (per complex 0.09 to 5.4), plus about 1 core hour of r2SCAN-3c optimisations = 29 core hours central, up to about 38 with the 33 % residual. Start rule: central <= 35 (met).
Stop rule: if the measured sum of finished complexes exceeds the estimate by more than 35 core hours in total, the largest remaining complexes (N-methylaniline, p-toluidine) are not run and the classes are reported with the reduced n.

## Models (n = 3 runs per geometry: AB, A, B rigid at the complex geometry; no CP)
Binary copy `test_cases/revgfnff_q54/bin/curcuma` (not committed) of `release_m/curcuma`, md5 b7e831264bca42be8f73596ca0e79eeb (target b7e83126, matches; md5 checked after the runs).
`-sp -verbosity 2 -threads 1` with `-method gfnff`, `-method revgfnff` (preset b2 default), `-method gfn2` (native); E_int = E(AB) - E(A) - E(B); E_HB,int = difference of the H-bond line.
All 22 N complexes (and the 4 O complexes) are run with the Q54 binary, so that the Q49 and the new complexes share one binary. E_HB,int is the total intermolecular HB term, not N triples only
(it includes N-H...O(water) triples of amine donors; no per-triple output in the CLI): known bias of every scale emulation.

## Metrics and rules (fixed now; n always stated; criteria are not changed afterwards)
e = E_int(model) - E_int(DLPNO), kcal/mol (kJ/mol = 4.184 x), negative = over-binding. Main model gfnff; revgfnff b2 and GFN2 reported (b2 = gfnff within 0.03 in Q49).
(1) Table e per complex and mean +- sd (n-1) per class, all 22 N complexes (n = 22), plus the O reference (n = 4).
(2) "Valence state explains the error": 22 N complexes, 8 classes, eta^2 = SS_between/SS_total of e(gfnff). Permutation test: class labels permuted 20000 times, numpy RandomState seed 1,
p = (1 + number of permuted eta^2 >= observed)/(20001). Reported also: the null mean eta^2 (a many-class split of n = 22 inflates eta^2) and epsilon^2 = (SS_b - (k-1) MS_w)/SS_t.
Leave-one-complex-out: prediction of e_i = mean e of the other members of its class (class empty after removal = mean of all others); baseline prediction = mean e of all others. MAD = mean |e_i - prediction_i|.
Success rule (both): eta^2 >= 0.5 AND MAD(class) <= 0.7 x MAD(global mean). Evaluated for gfnff (decisive); revgfnff b2 and GFN2 reported.
Counter-question stated now: which result would refute it? eta^2 < 0.5, or a permutation p > 0.05 (reported, not a rule), or a LOO-MAD ratio > 0.7; any of them is reported as "not explained".
(3) Scale per valence state: E_int(new) = E_int - (1 - f_c) E_HB,int. Split of the 22 N complexes: within each class sorted alphabetically by name, positions 1, 3, 5 go to training, positions 2, 4 to test
(a singleton class is training only). Train n = 14 (nh3 1, prim 2, sec 2, tert 2, arom 3, conj 2, nitrile 1, imine 1), test n = 8 (prim 1, sec 1, tert 1, arom 2, conj 1, nitrile 1, imine 1).
f_c by least squares on the training members: (1 - f_c) = sum e_i H_i / sum H_i^2 with H = E_HB,int (kcal/mol), clipped to f_c in [0, 2]; f_nh3 from its single member.
Criterion: mean |e| over the test half falls by >= 40 % against the unscaled mean |e| of the test half (gfnff decisive). Reported additionally: the swapped split (training <-> test) as a second estimate, not a criterion.
(4) Comparison with a single N factor: one f fitted by the same least squares to all 14 training complexes, applied to the 8 test complexes; same criterion; reported as: scale per class better than the single factor
if its test-half mean |e| is lower by >= 0.2 kcal/mol (orientation, not a rule). Also reported: the exact Q49 emulation f = 0.5 on all test complexes.
Design rule check: only element x valence state (neighbour count, hybridisation of the own N) is allowed in the recommendation; classes listed above as group-like or borderline are named as such.
Late decisions (anything not listed here) are named as such in the report.
