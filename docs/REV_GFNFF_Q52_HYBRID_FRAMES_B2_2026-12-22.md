# Q52: revgfnff preset b2 against plain gfnff and GFN2 on the hybrid-frames interface sets (Dec 22, 2026)

AI-generated measurement, machine-run, n = 1 structure per entry, single machine. No source change, no ORCA. Pre-registration: `test_cases/revgfnff_q52/PREREG.md`
(written before the b2 numbers existed). Description of the question: `docs/REV_GFNFF_QMMM_LEVERS_2026-12-21.md`, Q52.

## Setup

- Data: copy of the artefact `2026-12-21_curcuma_hybrid-frames` (vault, geometries in `test_cases/revgfnff_q52/geoms/`, 160 KB).
- Quantity: E_int = E(complex) - sum E(fragments at complex geometry), kcal/mol (water = 3 atoms, solute = first n atoms; N dimers: water = last 3 atoms).
- Binary `test_cases/revgfnff_q51/curcuma_release_m` (md5 b7e83126, checked), `-sp`, `-method revgfnff` (default preset b2), `-method gfnff`, `-method gfn2`.
- Script and raw tables: `test_cases/revgfnff_q52/run.py`, `gfnff.csv`, `revgfnff.csv`, `gfn2.csv`, `analysis.txt`.
- Deviation from the order: the three method runs were started in parallel with 4 threads each (12 threads, not 4 cores). Energies do not depend on it; only timing.
- The N-acceptor dimers are not in `energies.csv`; their GFN2 value is the native `gfn2` of the same binary (not tblite).

## Check 0: reproduction

Plain gfnff and gfn2 reproduce every csv value to the printed 0.01 kcal/mol (19 of 19 structures, max difference 0.00). Nothing to report.

## Results (kcal/mol; kJ/mol = x 4.184)

Mean absolute deviation to GFN2 (MAD), signed mean deviation in brackets (negative = more bound than GFN2):

| Set | n | MAD gfnff | MAD b2 | b2 - gfnff | C1 | C2 |
|---|---|---|---|---|---|---|
| Water clusters (w2, c2-c13) | 9 | 11.32 (+11.21) | 4.08 (+3.97) | -7.24 (-30.3 kJ/mol) | yes | yes |
| Sugar + water (s1-s12) | 6 | 8.91 (+8.91) | 2.75 (+2.67) | -6.16 (-25.8 kJ/mol) | yes | yes |
| Receptor + water (r2, r6, r12.opt, r12) | 4 | 12.28 (-11.87) | 13.43 (-13.43) | +1.14 (+4.8 kJ/mol) | no | no (+1.14 > 0.5) |
| N-acceptor dimers | 10 | 3.68 (-3.68) | 3.68 (-3.68) | +0.00 | no (equal) | yes |

Additional criterion (K2 of the levers document): receptor r12 at the FF-MD geometry, b2 -67.14 against gfnff -70.41 kcal/mol (-280.9 against -294.6 kJ/mol): b2 is 3.3 kcal/mol
less bound, not more over-bound; K2 holds (n = 1).

Key rows (GFN2 / gfnff / b2, kcal/mol):

| Structure | GFN2 | gfnff | b2 |
|---|---|---|---|
| c13 (13 H2O) | -108.05 | -85.59 | -103.54 |
| c6 | -39.66 | -27.29 | -33.64 |
| s12 | -114.59 | -92.99 | -107.52 |
| r2 | -13.81 | -18.70 | -18.68 |
| r6 | -41.18 | -44.24 | -45.70 |
| r12.opt | -100.06 | -99.23 | -107.29 |
| r12 (FF-MD geometry) | -30.06 | -70.41 | -67.14 |
| nh3 + H2O | -5.42 | -8.41 | -8.40 |
| aniline + H2O (amino N) | -3.36 | -8.44 | -8.43 |

## Reading

- Water clusters and sugar-water: b2 closes 64 % (water, MAD 11.32 to 4.08) and 69 % (sugar, 8.91 to 2.75) of the gfnff-GFN2 error. The remaining deviation is the same sign
  (b2 still too weakly bound, +3.97 and +2.67 on average), growing with cluster size (c13: +4.5, s12: +7.1). n = 9 and 6, one geometry each; GFN2-optimised geometries,
  so the reference geometry favours GFN2.
- Receptor-water: b2 does not improve, and worsens the relaxed r12.opt (-7.2 against GFN2, gfnff -0.2; the gfnff value is close to GFN2 there possibly by cancellation of
  an over-bound N contact and the water-water under-binding, not checked). r2 and r6 are unchanged within 1.5 kcal/mol. The FF-MD geometry r12 stays over-bound by about 37 kcal/mol
  (-153 kJ/mol) in both methods; b2 does not touch the receptor-N error (W2/L3 of the levers document).
- N-acceptor dimers: b2 equals gfnff within 0.07 kcal/mol in all 10 (max difference 0.06, n = 10): the b2 rules (cooperative H-bond term) do not act on a single water.
  Both are 2 to 5.5 kcal/mol more bound than GFN2 (mean -3.68). Aniline and aminopyridine (amino N) carry the largest gaps (-5.1 and -4.9).
- Duplicates reduce the effective n: w2 and c2 give the same energies (same dimer), aniline_d / aniline_w.opt and aminopyridine_d / aminopyridine_w.opt give identical
  energies (differ only in the comment line); effective n = 8, 6, 4, 8.

## Caveat on the reference

GFN2 is not a safe reference (README of the artefact; levers document entries 24, 25): too weak at amino N, too attractive at C-H...O (against RI-MP2). The N-dimer deviation
to GFN2 therefore does not say that gfnff and b2 are 3.7 kcal/mol too attractive; at amino N the sign of the error may belong to GFN2. Likewise, "b2 closer to GFN2" on the water
clusters is agreement with GFN2, not proof that b2 is correct; no DLPNO or other independent number enters this report. K1 of the levers document (share of the 8 kcal/mol
water-water gap at the relaxed receptor geometry) was not evaluated: the sets contain no water-water decomposition of the receptor complex.

## Not done

`fit_hb_interface_factor.py` with `-method revgfnff` on the five droplets (third item of Q52): not run, the droplet frames are not in the artefact. CHCl3 sets not included
(not in the task). Not tested: geometries relaxed with b2 (all geometries are GFN2 or GFN-FF-MD), GPU path, any second structure per set.
