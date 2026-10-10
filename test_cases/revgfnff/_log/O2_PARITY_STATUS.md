# O2_PARITY_STATUS — does the frag_charge parity key misplace the charge next to O2? (2026-10-09)

Status: 🤖 AI-generated investigation, ⚙️ machine-measured only. **No source change remains** —
the narrow fix was built, measured, found incorrect and reverted. Human review pending.

Branch `revgfnff` @ 45ceb5f1 (clean). Binaries: base md5 `5c801bc0aa78b7cd81f89da747b324f8`
(= the worktree's rebuilt release after the revert, bit-identical), experiment md5
`46302434ea1c732df79baf8f2cb0722f` (diff: `../o2_parity/spin_table_experiment.diff`).
Inputs, probe script and logs: `test_cases/revgfnff/o2_parity/` (`run_probe.sh <bin> <tag>`,
`*.base.log` = unmodified, `*.fix.log` = experiment).

## 1. The claim (FABLE_CONTINUITY_UNIFICATION_GAMETHEORY.md §3.4)

The first stage of `frag_charge_model ensemble` (`gfnff_frag_charge.cpp`, candidate loop in
`fragEnsembleBlend`, `if (ne & 1L) ++c.radicals;`) keeps the placements with the fewest groups of
ODD electron count. It counts electron parity, not spin: O2 (16 e, triplet ground state) is scored
as closed shell. Predicted: O2 + CH3 / O2 + C2H5 with charge -1 puts the -1 on the alkyl.
Correct (vertical EA): O2 0.45 eV > CH3 0.08 eV; C2H5- is unbound. So the -1 belongs on O2.

## 2. Confirmed (unmodified binary)

Geometries: O2 (1.2075 A) plus the radical, nearest O...C/X contact 9.0 A; 0 window contacts,
so the placement is the only decision. `-sp -method gfnff -charge -1 -verbosity 2 -no_bmt`, default
ensemble. Observable: the variant key `|q,...` = the per-group EEQ constraint (group 1 = O2 when
O2 is written first).

| system | atom order | kept placements | carrier | correct |
|---|---|---|---|---|
| O2 + CH3 | O2 first / CH3 first | 1 | CH3 (weight 1.000) | O2 — **wrong** |
| O2 + C2H5 | O2 first / C2H5 first | 1 | C2H5 (1.000) | O2 — **wrong** |
| O2 + Cl | O2 first | 1 | Cl | Cl (EA 3.61) — right |
| O2 + H | O2 first | 1 | H | H (EA 0.75) — right |
| O2 + NH2 | O2 first | 1 | NH2 | NH2 (EA 0.77) — right |

Both atom orders give the identical energy (-1.7926219605 / -2.2874729825 Eh): the decision is
index-free, just the wrong carrier.

## 3. Narrow fix attempted — and why it is not correct

Experiment: rank by ground-state unpaired electrons (ne mod 2 by default; triplet table for
O2, S2, SO, NH, PH, NF, CH2 and Hund's rule for single atoms up to 18 e), with a
`frag_charge_spin_table` opt-out. Result:

| system | carrier with spin table | weight | correct |
|---|---|---|---|
| O2 + CH3 | O2 | 0.99994 | yes |
| O2 + C2H5 | O2 | 0.99966 | yes |
| O2 + Cl | **O2** | 0.997 | no (wrong by ~3.2 eV) |
| O2 + H | **O2** | 1.000 | no (0.3 eV) |
| O2 + NH2 | **O2** | 0.9997 | no (0.3 eV) |

Why: with O2 counted as a triplet, BOTH placements carry 2 unpaired electrons for every
O2 + doublet-radical pair, so stage 1 ties and stage 2 decides — the free single-constraint EEQ
charge, an electronegativity measure, which puts the -1 on O2 even against Cl.

No parity/spin rule can be correct here, independently of the tie-breaker: O2 + CH3 and
O2 + NH2 have identical spin bookkeeping (triplet + doublet; 2 unpaired electrons in either
placement) but opposite correct answers, because EA(CH3) 0.08 < EA(O2) 0.45 < EA(NH2) 0.77 eV.
The decision needs an electron-affinity-type quantity for molecular fragments, i.e. the
comparable-currency change ("P1" of the source report, or a molecular extension of
`frag_charge_atomic_ea`). Per the task, that is an operator decision; it was not built.

## 4. Exposure of the motif in the reference sets (measured with the experiment binary)

`scripts/refset_regression.py`, gfnff, base vs experiment, fresh scratch dir per structure:

- GMTKN55: 2462 compared, 0 failed, **0 with any difference**
- MOR41: 285 compared, 0 failed, **0 with any difference**
- S30L-CI: all 90 `.CHRG` files are `+0`; the ensemble engages only for charged multi-fragment
  systems, so this path cannot run there (checked from the charge files, not by a run).

So no reference-set structure places a charge next to a triplet fragment: the bug is real but
invisible to all three sets, and any fix must be judged on new test systems (the seven above).

## 5. What was not tested / caveats

- Only O2 at 9 A from five partners. S2, SO, CH2, NH and atoms were in the table, not probed.
- EA values are literature values from memory (O2 0.448, CH3 0.08, NH2 0.77, H 0.754, Cl 3.61 eV);
  verify before using them as a table.
- GFN-FF has no spin; this concerns only the carrier logic, not O2's energetics.
- Full `ctest` was NOT run: no source change remains (rebuilt binary md5 == base).
- Side finding: stage 2 (free-EEQ-charge proxy) ranks O2 above Cl as an anion carrier. Any
  stage-1 tie between an O-based and a halide carrier is misdecided the same way (cf.
  I2_CLF_STATUS.md for the F/Cl analogue).

## 6. Options for the operator

1. Leave as is, document as a known limitation (no reference structure affected).
2. Extend `frag_charge_atomic_ea` into a small **molecular** EA table (O2, CH3, C2H5, NH2, OH, ...)
   used as the stage-2 key when stage 1 ties, plus the spin table of §3 for stage 1 — corrects all
   seven probes, but is the P1-type currency change and needs a table policy (which fragments,
   fallback for untabulated ones).
3. Full P1 (per-fragment vertical EA/IP from GFN2 per topology) — largest change.
