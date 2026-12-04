# GFN-FF on GMTKN55: curcuma, pprcht/gfnff and xtb; GFN1 and GFN2 against xtb (Nov 30, 2026)

Status: AI-generated measurement, machine-run. Not human production-tested.

Single points on all 2462 structures of the 54 subsets (`test_cases/GMTKN55-testset`, charge from `.CHRG`, 327
charged; 320 with `.UHF`), xtb 6.7.1 (edcfbbe), pprcht/gfnff `0491df2`. GFN-FF three-way and gfn2: binary built from commit
`68d54818`; the gfn1 row below: binary of commit `f0a662bf` (SCF retry change), rerun of all 2462 structures.

## GFN-FF three-way (n = 2460 of 2462, kcal/mol)

`scripts/gfnff_threeway_compare.py test_cases/GMTKN55-testset --work DIR --pprcht <path>/app/gfnff --jobs 8`
(1 min 20 s, `--jobs 8`, one thread per program; every run in a fresh directory). `PX13/hf_4_ts` and `PX13/hf_6_ts` are missing: xtb prints `TOTAL ENERGY NaN`, pprcht
gives no energy either; curcuma has values. No spin is passed to any program; `.UHF` structures are flagged `uhf`
in the JSON. On the radical `RC21/me` curcuma and xtb give the same GFN-FF energy with and without spin; pprcht has no spin input (n = 1).

| Pair | median | max | structures > 0.1 |
|---|---|---|---|
| curcuma default vs pprcht | 9e-6 | 131.6 | 46 |
| `cur_nosort` (inversion sort as pprcht) vs pprcht | 9e-6 | 131.6 | 20 |
| `cur_ref` (also `frag_charge_model reference`) vs pprcht | 9e-6 | 0.044 | 0 |
| curcuma default vs xtb | 3e-6 | 131.6 | 103 |
| pprcht vs xtb | 8e-6 | 84.5 | 105 |

Of the 103 structures where curcuma differs from xtb (41 charged, 29 with `.UHF`, 20 subsets, MB16-43 19, RSE43 15,
WATER27 11): 20 are the deliberate defaults (with `cur_ref` curcuma equals xtb), 83 are a pprcht/xtb split
(`cur_ref` equals pprcht, differs from xtb), 0 are unexplained. Structures with `.UHF` only (n = 320; GFN-FF has no spin state, they are radicals run like any other): curcuma vs xtb 29 above
0.1, `cur_ref` vs pprcht none (max 0.014).

## GFN1 and GFN2 against xtb (`scripts/gmtkn55_compare.py --method all --recompute`, 11 min; gfn1 rerun alone afterwards)

| Method | n | MAD | max | RMSD |
|---|---|---|---|---|
| gfn1 | 2462 | 0.000 | 0.011 | 0.001 |
| gfn2 | 2458 | 0.000 | 0.017 | 0.001 |

`G21EA/EA_16` (SiH3-, charge -1, gfn1) has a value since the SCF retry no longer ends in an error: the retry from the bare-H0 start reaches -7.928181688 Eh
(xtb -7.928181693 Eh, both with Si = -5.55 e); the first pass from the EEQ start ends on the same charges (max |q| = 5.55 e, its energy was not printed); the plausibility check of the charges now repeats
from H0 and keeps the result with a warning if H0 ends on the same kind of charges (`xtb_native.cpp`, Known Issue #9). The solution is
the one of xtb and physically implausible in both (Si = -5.55 e, 4.6 Eh below GFN2). gfn2: `G21IP/b+`, `be+`, `c+` without a value in both
programs (curcuma: SCF oscillates, Known Issue #9), `CARBHB12/1N` without an xtb value. Energies: `test_cases/GMTKN55-testset/_run/energies.json`
(keys `<subset>/<name>|cur|<method>` and `|xtb|`); the state of Sep 8, 2026 is kept in `_run_2026-09-08/`.

The remaining deviations are the two documented splits (measured Nov 30, 2026, binary of commit `f0a662bf`, one switch changed, all structures with an xtb value):

| Run | n | MAD | max |
|---|---|---|---|
| gfn2 default | 2458 | 0.00004 | 0.0167 (ISOL24/i4p) |
| gfn2 `-xtb.d4_atm_cutoff 40.0` (xtb cutoff) | 2458 | 0.00001 | 0.0001 |
| gfn1 default | 2462 | 0.00008 | 0.0106 (HAL59/BrBr_pyr) |
| gfn1 `-xtb.sto6g_legacy_4sp true` (xtb table) | 2462 | 0.00001 | 0.0005 |

## Limits

- Reference is xtb (and pprcht), not the GMTKN55 reference energies; no WTMAD-2.
- pprcht and curcuma share the port source: agreement shows port fidelity, not which program is right.
- GFN1/GFN2 against xtb 6.7.1, not tblite (`USE_TBLITE=OFF`).
- Total energies only; no gradients.
