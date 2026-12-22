# RWP-Q Q57: which factor of the GFN-FF H-bond term carries the N-acceptor error? 22 N...H-OH complexes (Dec 22, 2026)

Status: AI-generated, machine-run, not human-reviewed. Measurement and analysis only (no src change, no commit, no new ORCA job; reference energies from Q49 and Q54).
Pre-registration: `test_cases/revgfnff_q57/PREREG.md` (written before any factor was regressed against the error; unchanged). Scripts and small results: `test_cases/revgfnff_q57/`
(`q57_hbdump.cpp` standalone driver outside `src/`, `q57_run.py`, `q57_analyse.py`, `q57_posthoc.py`, `q57_analyse.out`, `q57_posthoc.out`, `runs/*.csv`).
Model data: `test_cases/revgfnff_q54/q54_models.json` (binary `release_m/curcuma` md5 b7e831264bca42be8f73596ca0e79eeb, the driver links `release_m/libcurcuma_core.a` of the same build).

## Answer in plain words
Does one factor of the H-bond term explain at least 70 % of the variance of the error (model minus DLPNO) over the 22 complexes? No.
- The acceptor basicity cannot: it is one number for every N (1.68, sd 0, n = 22). The same holds for the donor side (water O: acidity 1.5, charge terms 0.9998 and 0.9863, sd below 1e-9 in all 22). Of the factors with any spread, the best is the distance function (`rdamp`): R^2 = 0.574, leave-one-out Q^2 = 0.503, bootstrap 95 % interval of R^2 0.284 to 0.793 (n = 22). The registered rule needed R^2 >= 0.70, Q^2 >= 0.60 and a lower bootstrap limit >= 0.50: all three fail.
- The acceptor charge term Q_B explains R^2 = 0.286 (Q^2 0.186), the angle/neighbour factor 0.308 (Q^2 0.165), distance times angle 0.351 (Q^2 0.222).
- The H-bond term itself explains only R^2 = 0.451 of the error (E_HB,int, n = 22); the rest of the error is outside the H-bond term, so no factor of that term can reach 70 %.
- Verdict by the registered rule: no single factor explains the error; N acceptors are closed for revgfnff on this evidence (no basicity or charge-term change). revgfnff b2 gives the same numbers (control below).

## Method (as registered)
- n = 22 complexes (6 of Q49, 16 of Q54), geometries and DLPNO-CCSD(T) energies as Q54; e = E_int(model) - E_int(DLPNO), kcal/mol, negative = over-binding; gfnff decisive, revgfnff b2 control.
- Driver: `EnergyCalculator` + `GFNFF::setRecordHBondEnergies(true)` + `hydrogenBondEnergies()` ([HBOND_ENERGIES.md](HBOND_ENERGIES.md)); the factors of `FFWorkspace::calcHydrogenBonds` (cases 2 and 4: E = -rdamp Q_H damp_outl outl_nb outl_lp acidity_A basicity_B Q_A Q_B scale) are recomputed from the list fields and the geometry.
  There is no CLI switch for per-triple output (the `-hb_log_frequency` log of MD holds sums only), hence the driver.
- Main triple per complex = water O (donor) to N (acceptor) with the largest |E|: case 2 in 15 complexes, case 4 in 7, case 3 in 0. The other O...N triples are below 1e-6 Eh in all but at most 3 per complex (median 1).
- Integrity (n = 22 per method): sum of the triple energies = H-bond term of the decomposition within 4.7e-13 Eh (44 files); energy and H-bond term equal the Q54 json within 4.9e-9 Eh (json holds 8 digits; the registered 1e-9 applies to the sum check, which passes); recorded energy / factor product = 1 within 1.3e-6 (printed factors have 6 digits).
- Statistics: single linear regression e = a + b f, R^2, leave-one-out Q^2, bootstrap (2000 resamples, seed 1), permutation p of the maximum R^2 over the K tested factors (20000, seed 1), Spearman rank correlation.

## Results (gfnff; n = 22 in every row; e mean -1.06, sd 1.65 kcal/mol)
Factors with zero spread (excluded by the registered rule): basicity_B 1.68, acidity_A 1.5, Q_A 0.9998, Q_H 0.9863, acidity x Q_A x Q_H 1.479.
| factor | mean | sd | R^2 | Q^2 (LOO) | boot 2.5 % | boot 97.5 % | Spearman |
|---|---|---|---|---|---|---|---|
| Q_B (acceptor charge term) | 0.9641 | 0.0306 | 0.286 | +0.186 | 0.045 | 0.566 | -0.51 |
| basicity_B x Q_B (acceptor side) | 1.62 | 0.0514 | 0.286 | +0.186 | 0.045 | 0.566 | -0.51 |
| rdamp (distance function) | 0.01621 | 0.000641 | 0.574 | +0.503 | 0.284 | 0.793 | -0.77 |
| damp_outl x outl_nb x outl_lp (angle, neighbours) | 0.7717 | 0.182 | 0.308 | +0.165 | 0.056 | 0.596 | -0.55 |
| rdamp x angle | 0.0126 | 0.00333 | 0.351 | +0.222 | 0.082 | 0.625 | -0.61 |
K = 5 tested factors; permutation p of the maximum R^2 (0.574) = 0.0002, so the best factor is not a selection artefact, but it is below the bar: criteria 1 to 3 fail, criterion 4 passes.
Reference quantities: R^2 of e on E_HB,int 0.451 (Q^2 +0.335), on the main-triple energy 0.404 (Q^2 +0.287), n = 22.
Per-complex factor table: `q57_analyse.out`.

## Control revgfnff b2 (n = 22)
Table and verdict equal gfnff to the third decimal (max R^2 0.574, Q^2 0.503, same factor, no factor meets the rule). Triple energies equal gfnff to 1e-4 kcal/mol; max |dE_int| = 0.015 kcal/mol; max |d E_HB,int| < 1e-4 kcal/mol.
The cooperative (hb_coop) and charge-assisted (hb_qassist) components are separate energy lines and not factors of the triple: the printed `HB cooperativity` line is at most 4.7e-6 Eh (0.003 kcal/mol) over the 22 complexes, no charge-assisted line is printed. They are no source of the variance (neutral, no chain motif).

## Post hoc analyses (not registered; n = 22, gfnff)
- Variance of ln|E_main| (sd 0.310) by factor: damp_outl 35.7 %, outl_nb 26.9 %, outl_lp 22.0 %, rdamp 11.6 %, Q_B 3.8 %, all parameter factors 0.0 %. The spread of the model's H-bond energy is geometry (angles to the lone pair, neighbour atoms), not a parameter.
- The error follows the distance function more than the angle factor: R^2 0.574 (rdamp) against 0.308 (angle). rdamp is not simply the H...N distance: R^2 of e on r(H...N) is 0.102 (Q^2 -0.048), on r(O...N) 0.236 (Q^2 -0.003); r(H...N) spans 1.893 to 2.237 A (sd 0.091).
- Two or three factors: rdamp + angle R^2 0.607 (adjusted 0.566, Q^2 0.497); rdamp + Q_B 0.620 (0.580, 0.493); all three 0.632 (0.570, 0.466). No gain in Q^2 over rdamp alone.
- Class eta^2 of e 0.434 (as Q54); case 2 (n = 15) mean e -1.31, case 4 (n = 7) mean e -0.52.
- rdamp fitted on the 17 non-aromatic complexes predicts the 5 aromatic ones with mean |error| 0.64 kcal/mol against 2.19 for a constant (n = 5; pyridine and 2-methylpyridine have a large rdamp, the diazines and imidazole a small one). One split, one geometry per complex: a hint, not a result.
- The N-H...O(water) triples of the amine donors sum to 0.000 kcal/mol in all 22 complexes (n = 22); E_HB,int is the water-donor triple plus at most 0.3 kcal/mol of O...C triples.
- Interpretation (hypothesis): the model has no acceptor-specific parameter for N beyond the element (basicity) and the topology charge (Q_B, sd 0.031); what differs between pyridine and the diazines in the H-bond term is geometry-dependent damping. A parameter change in the basicity or charge term would act on one number that is the same for all 22 complexes (basicity) or on a factor that explains 29 % (Q_B).

## Deviations, limits
- The PREREG item "share of the sum of squares outside the H-bond term" cannot be formed (the DLPNO reference has no H-bond part); only R^2 on E_HB,int is given. Registered threshold for the sum check is met (4.7e-13 Eh); the json comparison (4.9e-9) is limited by its 8 digits.
- Before the PREREG the list of non-zero triple energies per complex was looked at (which triple dominates), not the factors against e (stated in the PREREG).
- One water, one r2SCAN-3c geometry per complex (not model optima), n = 22, 8 classes; the factors are evaluated at the reference geometry, so they contain the geometry difference between reference and model minimum. Not tested: the distance function at the model's own optimum, other donors than water, several waters.
- E_int contains all terms; only the H-bond term is decomposed. Q49 M5 found the model's distance dependence steeper than the reference by 1.4 to 2.0 on four curves (n = 4); this is consistent with `rdamp` being the best single factor, but not tested here as a mechanism.
- Cost: 44 driver runs, each below 1 s on 1 core; no GPU, no ORCA.
