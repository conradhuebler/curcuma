# GFN-FF on MOR41: curcuma, pprcht/gfnff and xtb (Nov 30, 2026)

Status: AI-generated measurement, machine-run. Not human production-tested.

Single-point total GFN-FF energies of all 95 MOR41 species, each in a fresh directory, one thread.
Commit `68d54818` (branch `devel/methods`, no modified tracked files), xtb 6.7.1 (edcfbbe), pprcht/gfnff `0491df2`
(`external/gfnff`, `cmake -Dbuild_exe=ON -DWITH_OpenMP=ON -DWITH_TESTS=OFF`, built outside the repository).

Reproduce: `scripts/gfnff_threeway_compare.py test_cases/MOR41-testset --work DIR --pprcht <path>/app/gfnff`.

## Result (n = 95, kcal/mol)

| Pair | median | max | species > 0.1 |
|---|---|---|---|
| curcuma default vs pprcht | 3e-5 | 0.061 | 0 |
| curcuma `-gfnff.inversion_sort_xtb false` vs pprcht | 2e-5 | 0.000 | 0 |
| curcuma vs xtb | 7e-6 | 178.3 | 20 |
| pprcht vs xtb | 3e-5 | 178.3 | 20 |

The 20 species where xtb differs: ED04, ED10, ED13, ED16a, ED21, ED25, ED26, ED29, ED36, PR04, PR10, PR13, PR15,
PR16, PR21, PR25, PR26, PR27, PR28, PR36. For all 20, curcuma equals pprcht (< 0.1 kcal/mol) and differs from xtb:
the reference split of Known Issue #6. The elements of these species are C, H, N, O, P, Cl, I, Co, Mo, Ni, Pd, Pt,
Rh, Ru; only Co occurs exclusively among them (ED04, PR04). The cause of the xtb difference was not investigated.

## Other methods on MOR41 (curcuma vs xtb, same commit)

- gfn2: all 95 species agree; reaction energies n = 41, max 0.001 kcal/mol.
- gfn1: 94 of 95 species agree within 0.01 kcal/mol. `PR40` differs by 43102 kcal/mol (xtb -93.607 Eh after 3
  iterations, curcuma -24.919 Eh; both give -25.074 Eh for gfn2). xtb puts -17.28 e on Ti (own log), the
  non-physical convergence of Known Issue #26. tblite is not built in this binary (`USE_TBLITE=OFF`), so there is no
  third value for `PR40` from this run.
  Quoted MAD and RMSD of the reaction energies (1051 and 6731 kcal/mol) come from this one species.

## eta and TM-TM species (Nov 30, 2026, 🤖 ⚙️)

22 of the 95 species have a metal-eta bond (`METAL_BOND ... bbtyp=6`, `-verbosity 3`), 3 a TM-TM bond (ED22, PR22, PR39).
Switches `-gfnff.eta_bond_promotion` and `-gfnff.tmtm_mchar_attenuation` (default true, only in
`getGFNFFBondParameters`), run with `-gfnff.inversion_sort_xtb false` against the pprcht energy of the table above:

| Switch off | species changed | change | species > 0.1 kcal/mol from pprcht |
|---|---|---|---|
| `eta_bond_promotion` | exactly the 22 eta species | up to 45.1 (ED13) | 22 (default: 0) |
| `tmtm_mchar_attenuation` | exactly the 3 TM-TM species | 0.109, 0.139, 0.142 | 3 |

The other 70 species are bitwise unchanged; defaults are bitwise identical to the runs before the switches.
The agreement with pprcht thus depends strongly on the eta rule (n = 22) and weakly on the `mchar` factor (n = 3).

pprcht minus xtb on the 22 eta species (term sums, pprcht and xtb 6.7.1 `--gfnff`): Coulomb, dispersion and H-bond terms are
equal; bond and angle differ in 12 species by -14.4 and -9.0 to -9.5 kcal/mol (two Cp rings: -28.9 and -18.5), repulsion
in 10 species (-14 to -155). The bond lists are equal in all 22 (pairs, type, R0, fqq, alp); in the 12 species the 5 (ED36, PR36:
10) C-C bonds of the Cp ring differ in `kbond(tot)` (ED04: pprcht -0.239, xtb -0.234) and in the column `in ring` (5 and 0).
ED29 and PR15 differ only in the repulsion. Not investigated: why xtb does not assign the ring, and which program is physically right.
`classifyBondType` never returns bond type 6, so the stored bond types hold no eta bond and the torsion skip `btyp == 3 || 6`
(`gfnff_torsions.cpp`) does not fire for them; curcuma equals pprcht to 0.0000 kcal/mol on all 22 eta species, so the omission has no
measurable effect on MOR41 (not measured elsewhere).

**Decision (operator, Nov 30, 2026):** GFN-FF follows pprcht/gfnff; the differences to xtb 6.7.1 on transition-metal complexes (Cp ring
bond strength and ring flag, repulsion of the type-5 metal bonds) are properties of the references and are not pursued further. The
paper states that the agreement is with the standalone code and gives the deliberate deviations (inversion sort, fragment charge model).

Repulsion difference (Nov 30, 2026, 🤖, ⚙️): in the 10 eta species where the repulsion differs (ED10, ED26, ED29, PR04, PR10, PR15, PR26,
PR27, PR28, PR36) the excess of xtb equals, to 0.06 mEh (PR10: 1.5 mEh), the repulsion that a subset of the metal-ligand bonds of
type 5 (not eta) would have if they were counted a second time in the non-bonded form (`E = repz_i repz_j repscaln exp(-alphanb r^1.5)/r`,
`gfnff_engrad.F90:256`; tables of `gfnff_param.f90`), e.g. ED29: 119.681 mEh measured, 119.693 mEh for the two Pt-C pairs. In all
species with a difference but one (PR27: one of three Ru-P pairs) every type-5 pair is counted twice; in 7 species with type-5 pairs
(ED32, ED33, ED37, EDPR41, PR12, PR14, PR32) none is. Bond lengths relative to R0 and the ligand element do not separate the two
groups (Rh-O, Rh(6): not in ED32, Rh-C in ED10). Which program lists the bond in the non-bonded loop (`bpair != 1`) is not known from the
output; the atom tables (neighbours, CN, mchar, hybridisation, imet, pi, qa) of pprcht and xtb are equal for ED29 and ED04.
Script and numbers: vault `_artefacts/2026-11-30_curcuma_fac5c212_devel-methods_mor41_eta_repulsion_pairs.py`.

## Limits

- pprcht and curcuma share the port source: agreement shows port fidelity, not which of pprcht and xtb is right.
- Only MOR41 (closed-shell, neutral); no charged or open-shell structures, no gradients.
- Total energies only, no per-term decomposition (use `scripts/gfnff_order_scan.py` for terms).
