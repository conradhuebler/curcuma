# GFN-FF inversion role rule (`-gfnff.inversion_role_rule`)

🤖 AI-generated, ⚙️ machine-tested (Oct 2026). Human production testing pending.
**The PARAM's own default stays `reference`** (plain `-method gfnff`, bit-identical to the
Fortran port including its sort bug — port fidelity is the stated default for plain GFN-FF).
**Method `revgfnff`/`gfnff-rev` default it to `orbit` instead** (operator decision, Oct 10, 2026,
set in `method_factory.cpp`'s `createNativeGfnff()`, overridable with an explicit flag): it is
the only option that is both exactly order-independent and smooth in the geometry, at no measured
r2SCAN-3c accuracy cost (38.04 vs 38.00) — see the table below.

## What it controls

The out-of-plane (inversion) term of a three-coordinate centre i uses its neighbours in three roles:
`jj` is the hub of all three damping factors, `ll` the atom whose angle against the plane
(i, jj, kk) is measured (`gfnff_engrad.F90:1355-1387`). The reference picks the roles with a
distance sort `ssort` (`gfnff_helpers.f90:267-289`) whose outer loop exits as soon as the first two
entries are in order, so the roles - and the energy - depend on the atom order of the input and
even on the last bits of the coordinates.

| value | rule | order-invariant | smooth |
|---|---|---|---|
| `reference` (default: plain gfnff) | the verbatim ssort port | no | no |
| `sorted` | full distance sort: jj nearest, ll farthest (the reference comment's stated intent) | yes | no (switches where two distances cross) |
| `orbit` (default: revgfnff/gfnff-rev) | mean over all six role assignments (six terms at fc/6) | yes | yes |

Only the roles change; the force constant, omega0 and the potential type are symmetric in the
neighbours and are untouched. Both options also change energies in the ORIGINAL atom order.

## Measured (GMTKN55 / MOR41 / S30L-CI, original atom order)

- Order spread: RSE43/P25 4.29, ICONF/N3P3H12_1 7.84, BHPERI/04ts 2.42 kcal/mol with `reference`;
  <= 3e-4 kcal/mol with `sorted`/`orbit` (the remainder is a separate Coulomb effect).
- Structures moved by > 0.1 kcal/mol: GMTKN55 26 (`sorted`) / 57 (`orbit`), max 9.9 / 16.7;
  MOR41 none; S30L-CI 7 / 18, max 0.42 / 0.45.
- r2SCAN-3c on the 25 most-affected non-MB16-43 GMTKN55 reactions: MAD vs r2SCAN-3c 38.04
  (`reference`), 37.60 (`sorted`), 38.00 (`orbit`); `sorted` leans weakly towards r2SCAN-3c,
  `orbit` is neutral. Option shifts (~1 kcal/mol) are far smaller than GFN-FF's own error.

Full record, tables and caveats: `test_cases/revgfnff/_log/INVERSION_ORDER_STATUS.md`.
Test: `ctest -R gfnff_inversion_roles`. Not tested: GPU, MD/optimisation, react mode.
