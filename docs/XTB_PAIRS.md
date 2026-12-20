# Pair decomposition of GFN1/GFN2 (`gfn2-pairs`, `gfn1-pairs`)

🤖 AI-generated, ⚙️ machine-tested on one system class. Not validated against a reference method and not human-tested.

## What it does

For an assembly of separate molecules the energy is the many-body expansion cut after pairs:

`E = sum_i E_i + sum_(i<j) s(r_ij) (E_ij - E_i - E_j)`

`E_i` and `E_ij` are ordinary native GFN calculations of one molecule or of two molecules. `r_ij` is the smallest
atom-atom distance between the two molecules. `s` is a quintic switch (1 up to `pair_cutoff - pair_switch`, 0 from
`pair_cutoff` on), so the energy is continuous in MD. The gradient is the exact derivative of this energy; because `r_ij` is a
minimum over atom pairs, the force can still jump when the closest atom pair changes inside the switch zone.
Every single-molecule and pair calculation is independent and runs in parallel; each keeps its own SCF state for MD warm starts.
Terms that need three molecules (polarisation or charge transfer through a bridging partner) are not included.
Code: `src/core/energy_calculators/qm_methods/xtb_pair_method.{h,cpp}`.

## Use

`curcuma -sp file.xyz -method gfn2-pairs` (also `-md`, `-opt`). Molecules are the covalently connected fragments of the
input; for touching molecules or an ion with a bonded counter-ion give `-xtb.fragment_sizes 90,27,...`
(consecutive atom counts) and, for charged molecules, `-xtb.fragment_charges`.
`-xtb.pair_cutoff` (default 12 A) and `-xtb.pair_switch` (2 A). Closed shell, CPU, no unit cell, no solvation tested.

## Measured (aaa-glucose receptor complexes, three copies, 351 atoms; one machine, n = 1 per number)

- Interaction energy, sum over all pairs against full GFN2: difference <= 0.2 kcal/mol for contacts down to 2.4 A between
  molecules, 3.6 kcal/mol (of 450) for 1.06 A overlap; one receptor with two sugars (three-body test): 0.17 kcal/mol.
- Total energy with `pair_cutoff 12`: within 0.2 mEh of full GFN2 on three frames, including a frame in which a hydroxyl
  proton sits between the sugar O and the receptor N (full GFN2 -496.74532, pairs -496.74517 Eh). The cutoff itself costs about 0.1 mEh here.
- Gradient against central finite differences of the energy with the switch active: 5e-6 Eh/A (15 components).
- Hydrogen-bonded cluster of three ureas and eight waters (Fable review, n = 1): with `pair_cutoff 100` the pair sum lies 29 mEh (18 kcal/mol)
  from full GFN2. The three-body and higher terms of dense hydrogen-bond networks are not small; the 0.2 mEh above holds for the receptor-sugar complexes only.
- Time of a single point with 8 threads, 351 atoms: 4.1 s full GFN2, 0.9 s pairs (including start-up).

## Not tested / not included

Real solvent (liquid-like contact networks make a large number of pairs), charged fragments, open shell, GFN1 beyond
compiling, many-body polarisation in cooperative hydrogen-bond chains (the urea-water cluster above shows it matters), energy conservation over long MD (see the Labor
entry in the vault for the one run), the long-range tail beyond the cutoff. Literature for the many-body expansion is
not added yet (unchecked).
