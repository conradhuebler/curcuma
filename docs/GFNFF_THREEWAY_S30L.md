# GFN-FF on S30L and S30L-CI: curcuma, pprcht/gfnff and xtb (Nov 30, 2026)

Status: AI-generated measurement, machine-run. Not human production-tested.

Total energies of host (A), guest (B) and complex (AB) of all 30 complexes (90 structures per set) and association
energies E(AB) - E(A) - E(B), each structure in a fresh directory, one thread. Commit `68d54818` plus
`scripts/gfnff_threeway_compare.py` of the following commit, xtb 6.7.1 (edcfbbe), pprcht/gfnff `0491df2`.
All three programs read the same xyz, converted once from the Turbomole `coord` (Bohr, factor 0.529177210903).
Charges: S30L 16 files `.CHRG` (complexes 23-30: +1, +2, +4, -1), S30L-CI none (explicit counterions).

Reproduce: `scripts/gfnff_threeway_compare.py test_cases/s30l_test_set --work DIR --pprcht <path>/app/gfnff`
(same for `s30lci_test_set`). Variants: `cur` = curcuma defaults; `cur_ref` = `-gfnff.inversion_sort_xtb false
-gfnff.frag_charge_model reference` (the reference behaviour of pprcht and xtb).

## Association energies, n = 30 complexes per set (kcal/mol)

| Pair | S30L max | S30L > 0.1 | S30L-CI max | S30L-CI > 0.1 |
|---|---|---|---|---|
| curcuma default vs xtb | 187.2 | 6 | 9.9 | 3 |
| curcuma `cur_ref` vs pprcht | 0.43 | 2 | 0.43 | 2 |
| pprcht vs xtb | 5.4 | 5 | 9.9 | 8 |

## Reading

- **S30L, charged complexes without counterions:** curcuma default differs from xtb for 23, 24, 27, 28, 29, 30 (up
  to 187.2 kcal/mol at 24). For 24, 27, 28, 29, 30 the whole difference is the default
  `-gfnff.frag_charge_model ensemble` (with `reference`, curcuma equals xtb within 0.1 kcal/mol). Complex 23
  differs from xtb also with `reference` (5.4 kcal/mol) and equals pprcht: a pprcht/xtb split.
- **S30L-CI:** the default model does not matter (all species neutral). curcuma differs from xtb for 25, 26 (0.4)
  and 29 (9.9); in all three pprcht equals curcuma and differs from xtb.
- **Complexes 7 and 8 (neutral, 60-180 atoms per structure):** curcuma vs pprcht 0.41 and 0.43 kcal/mol, pprcht vs xtb 0.42 and
  0.35; the three programs scatter at the same sub-kcal level also for A and B alone (0.14-0.67). Same order as the
  documented atom-order dependence of the Coulomb term ([GFNFF_ORDER_DEPENDENCE.md](GFNFF_ORDER_DEPENDENCE.md)); not
  tested here.
- The default `ensemble` model is a deliberate deviation from the reference, documented in
  [FRAG_CHARGE_MODEL.md](FRAG_CHARGE_MODEL.md); whether it is closer to a physical reference than the pprcht/xtb placement was not
  evaluated here (no comparison with the S30L experimental values).

## Limits

- Reference is xtb (and pprcht), not the experimental or DLPNO values of `reference_s30l`/`reference_s30lci`.
- pprcht and curcuma share the port source; agreement shows port fidelity, not which program is right.
- GFN-FF only; no GFN1/GFN2, no gradients, no spin input (GFN-FF has no spin state), single geometry per structure.
- Atom counts of the converted xyz were checked against `number_of_atoms` where a file declares it (2 files).
