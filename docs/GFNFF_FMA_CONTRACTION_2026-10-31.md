# gfnff -opt on revgfnff vs devel/methods: FMA contraction, not a semantic change (Oct 31, 2026)

AI-generated measurement, machine-tested only. Trigger: `gfnff_charge_groups` fails on revgfnff after the
merge of devel/methods (`rest per_fragment, permuted`: |dE_groups - dE_plain| = 1.18e-5 Eh against the
tolerance 1e-5; devel/methods passes with 5e-6). Its input chain (polymerbuild with GFN-FF optimisation,
`-ionize`, solvation) gives a different geometry on revgfnff (max 7.41e-4 A on the polymerbuild opt).

## Binaries

| Tag | Source | Flags |
|---|---|---|
| dev | origin/devel/methods 62bcb8d2 (merge agent, `_mw2/devel_src/build`) | release flags (AVX2/AVX512, `-march=native`, `-O3`) |
| base | e776ea06 (merge base revgfnff/devel, Oct 26) | same |
| new | revgfnff 014bffd8 (= merge 49146904 + MD warn fix) | same |
| base/new nofma | the same sources | same plus `-DCMAKE_CXX_FLAGS=-ffp-contract=off` |

## Results

- `gfnff -opt`, 7 structures (pmA = polymerbuild start, charge +2; hydronium-water2; acetic-acid-dimer;
  methyl-a-d-glucopyranoside; pep20-peptide; urea3-water8; water8-cluster), `-threads 1`: dev == base on 7/7
  (bitwise xyz); new differs on 2/7 (pmA 7.41e-4 A, urea3-water8 5.32e-3 A, final energies equal to 1e-6 Eh).
- SP gradient (`-dump_gradient`): new differs from dev/base on pmA by max 2.7e-17 Eh/A (7 of 108 atoms) and on
  7 of 62 library structures (`small/`, `medium/`, `clusters/`, three of `large/`; jl22-bgal x3, macrocycle-bgal x2,
  pep20, polystyrene20) by <= 1.4e-17 Eh/A, the other 55 bitwise equal; energies identical.
- Per-term gradients (temporary dump, not committed): on pmA bond, angle, torsion/inversion and repulsion
  components differ in the last bit, Coulomb, dispersion, HB, XB, ATM do not.
- With `-ffp-contract=off` in both builds: base == new bitwise for the pmA SP gradient, every component and
  `-opt` on 7/7 structures.

## Reading

GCC contracts `a*b+c` to FMA by default (`-ffp-contract=fast`, `-march=native`). revgfnff restructured the
bonded and repulsion kernels in `ff_workspace_gfnff.cpp` (rev branches, list/range signatures); with the rev
switches off the arithmetic is the same, but the compiler fuses different operations, so the last bit of a
few gradient elements differs and an optimisation path diverges after ~37 steps. No revgfnff change alters
the plain gfnff formulas. The failing check is a permutation-invariance difference of ~1e-5 Eh measured on a
freshly built polymer, which inherits that chaos.

## Not changed, open (operator decision)

- The tolerance stays at 1e-5 (no loosening without the operator).
- Options: (a) the permutation sub-check of `check_charge_groups.py` reads a stored library geometry instead of a
  fresh polymerbuild output; (b) `-ffp-contract=off` for `ff_workspace_gfnff.cpp` on all branches (changes
  results against today's binaries); (c) restructure the rev kernels so that the plain path compiles as before
  (fragile, compiler-dependent).
- Side observation, n=1: with the nofma revgfnff binary the same test fails another sub-check,
  `rest per_fragment: gradient against finite difference` 9.37e-1 Eh/A, on its (different) generated geometry;
  not followed up.
