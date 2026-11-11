# Sugar conformer reference set (DLPNO-CCSD(T))

AI-generated, machine-tested (Nov 11, 2026). Human production testing pending.

## Origin and level
- 345 conformers of four sugars, formula C7H14O6, presumably methyl glycosides of alpha/beta-D-glucose
  (`aGlu`, `bGlu`) and alpha/beta-D-galactose (`aGal`, `bGal`); 27 atoms, neutral, singlet. The glycoside
  identity is an assumption from the formula.
- Reference geometries: double-hybrid DSD-PBEP86-D3 with spin component scaling and D3 dispersion correction,
  def2-QZVPP basis. Single point energies: DLPNO-CCSD(T) with TightPNO settings and the 3/4 extrapolation scheme
  with the def2 basis sets (ORCA 4.2: DLPNO-CCSD(T) TightPNO Extrapolate(3/4,def2) def2-QZVPP/C RIJK def2/JK
  TightSCF CDouble). RIJK approximation in the SCF, RI in the correlation part; auxiliary basis sets def2/JK and
  def2-QZVPP/C. Conformers from CREST and simulated-annealing (siman) searches; provided by the operator,
  Nov 2026. Literature reference of the data set: not given.
- Source: `/m2scratch/conrad/Projekte/2026/zucker/{crest,siman}/<sugar>/DLPNO-CCSDT-cbs_conf.xyz`
  (multi-xyz, comment line = energy in Eh).

## Selection (from the source files, per sugar)
- Duplicates removed: |dE| < 0.1 kcal/mol and total RMSD < 0.05 A.
- Energy window <= 8 kcal/mol above the lowest conformer of the sugar.
- Scaffold families: heavy-atom RMSD, single linkage 0.35 A.
- Split: families go as a whole into train or test (not random). Numbers (train/test): aGlu 32/32, bGlu 54/54,
  aGal 39/37, bGal 49/48; sum 174/171.

## Files
- `test_cases/structures/ensembles/sugar-{aglu,bglu,agal,bgal}-dlpno-frames{64,108,76,97}.xyz`: frames sorted by
  DLPNO energy; comment line `<sugar>_<crest|siman>_k<index in source file> id=<ensemble id> ...`.
- `test_cases/reference_data/sugar_dlpno/sugar_dlpno_reference.json`: header (method, source, criteria) and 345
  entries (`id`, `sugar`, `source`, `source_index`, `ensemble_file`, `frame_index`, `E_dlpno_Eh`, `family`, `split`).
- `scripts/sugar_confs_eval.py`: evaluation.

## Evaluation
```
python3 scripts/sugar_confs_eval.py --curcuma BIN --method revgfnff --extra "-gfnff.rev_well_table v3" \
    --jobs 8 --cache cache.json --json out.json
```
One `curcuma -sp -threads 1 -no_bmt` per frame in its own temporary directory; cache key = md5 of binary + method
+ extra + id. Error = (E_model - E_model,ref) - (E_DLPNO - E_DLPNO,ref) in kcal/mol, ref = lowest-DLPNO frame of the
half (train, test, all) over the four sugars. Reported: n, MAD, SD of all errors, mean SD within the four sugars
(population SD), mean error per sugar, Spearman rho (model against DLPNO energy), missing energies.

Baseline (binary md5 7212065f..., Nov 11, 2026; n = 174 train / 171 test, one run each):

| method | train MAD / SD / rho | test MAD / SD / rho |
|---|---|---|
| revgfnff, rev_well_table v3 | 2.03 / 1.95 / 0.69 | 2.21 / 2.27 / 0.41 |
| revgfnff, rev_well_table v2 | 1.82 / 1.77 / 0.73 | 2.05 / 2.18 / 0.44 |
| gfnff | 2.18 / 2.09 / 0.67 | 2.29 / 2.33 / 0.39 |

(SD = mean SD within the four sugars, kcal/mol.) Differences of 0.1-0.2 kcal/mol between methods are not tested for
significance.

## Not checked
- Literature reference of the data set is missing; license not stated.
- Methyl glycoside identity is an assumption from the formula.
- Single points at the reference geometries only; no optimisation or MD with the methods, no gradients.
- Families are from a heavy-atom RMSD criterion, not an independent split; the test half is one partition of one set.
