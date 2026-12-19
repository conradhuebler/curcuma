# Subtractive QM/MM: GFN2 region inside GFN-FF (`gfn2-in-gfnff`)

Status: 🤖 AI-generated, ⚙️ machine-tested (ctest `hybrid_qmff`); human production testing pending. Not a reference method.

Methods `gfn2-in-gfnff` and `gfn1-in-gfnff` (`hybrid_method.{h,cpp}` in `src/core/energy_calculators/`) compute a region with native
GFN2/GFN1-xTB and everything else with GFN-FF, for example a host-guest complex in explicit solvent:

`E = E_FF(all) + E_xTB(region) - E_FF(region)`

`E_FF(all)` carries the solvent, the solvent-region interaction and the region at force-field level; the last two terms replace the
force-field description of the region by xTB (subtractive scheme, ONIOM2 with mechanical embedding; literature reference not added, unchecked).
The gradient is the same combination (exact for this energy). Three independent sub-calculations: GFN-FF on all atoms, GFN-FF on the
region, native xTB on the region; each keeps its own warm start for MD.

## Use

```
curcuma -sp system.xyz -method gfn2-in-gfnff -xtb.hybrid_qm_atoms 1-173
curcuma -md system.xyz -method gfn2-in-gfnff -xtb.hybrid_qm_atoms 1-173 ...
```

- `-xtb.hybrid_qm_atoms`: 1-based atoms of the xTB region, comma separated with ranges (`1-60,75`). Required; the region must not be the whole system.
- `-xtb.hybrid_qm_charge`: charge of the region (default 0; the rest keeps the remaining charge).
- `scripts/solvent_droplet.py solute.xyz out.xyz --n 200`: puts N CHCl3 on a face-centred grid (density 1.489 g/cm3) around a solute, solute atoms first.
  A starting structure with rough contacts: relax with `-opt` or a short MD before use. No numpy needed.

## What it does not do

- Mechanical embedding only: the solvent does not polarise the xTB region (no point charges in the xTB Hamiltonian). Electrostatic embedding is not implemented.
- The region must not be covalently bonded to the rest (no link atoms). Closed shell, CPU, no unit cell, GPU backends not used.
- Solvation of the region by the rest is whatever GFN-FF gives: the quality of the solvent-region interaction is the quality of GFN-FF.

## Measured (one machine, acetic-acid dimer and one jl22-bgal droplet; n = 1 per case)

- Gradient against central finite differences: 9e-8 Eh/A (acetic acid dimer, Richardson, ctest) and 3e-6 Eh/A (jl22-bgal + 20 CHCl3, 7 components).
- 1173 atoms (jl22-bgal, 173 atoms in the region, + 200 CHCl3), single point with gradient, 8 threads: 0.6 s.
- Interaction of the 173-atom solute with 20 CHCl3 (E(all) - E(solute) - E(solvent), all with the method named; same geometry):
  - at a GFN-FF relaxed geometry (3 droplets): full GFN2 +3 to +15 kcal/mol, GFN-FF -135 to -146 kcal/mol; GFN2 lowers the energy of the same droplet
    by 0.6 Eh (390 kcal/mol) when relaxed, so this geometry is far from a GFN2 structure and the comparison says little about the hybrid;
  - at the same droplet after 150 GFN2 optimisation steps (not converged, energy still falling by 2e-4 Eh per step): full GFN2 -81.7, GFN-FF (= the hybrid interaction) -105.5 kcal/mol,
    i.e. GFN-FF binds 24 kcal/mol (29 %) more.
  - Solvent-induced force on the solute atoms: rms 1.4e-3 Eh/A in full GFN2; the hybrid differs from it by 1.5e-3 Eh/A (error as large as the signal).
  This is one droplet at one geometry: it does not say how the hybrid behaves in MD or on the binding energy of a sugar.

## GFN-FF alone on the droplet (jl22-bgal + 200 CHCl3, 1173 atoms; one start, 20 ps NVT-like CSVR 298 K, spherical wall 26 A never touched)

- Relaxation (`-opt`, 1676 steps) 33 s; MD 20 ps took about 6 minutes on 16 threads. Temperature 298 +- 6 K, no evaporation (largest solvent C distance from the solute centre 17.7 A at the start, 18.2 A at the end).
- The droplet keeps its start density (grid for 1.489 g/cm3): 200 CHCl3 occupy a sphere of about 18 A radius. A droplet in vacuum has no bulk density to compare with, so this says only that it neither collapses nor expands.
- C...C solvent distribution in the core: first maximum at 4.4 A (g about 2.0). Not compared with experiment (literature value unchecked).
- 65-73 of the 200 molecules are in contact (< 4 A) with the 173-atom solute.
- A tail of too-short contacts appears: Cl...H(solute) minimum 1.75 A (0.1 % of the Cl...H pairs below 2.5 A) and Cl...C(solute) below 2.8 A in about 8 pairs per frame. Whether this is GFN-FF's Cl description or the start structure is open.

## Interface correction `-gfnff.pair_repulsion` (opt-in, Dec 19, 2026)

GFN-FF holds the solute-solvent interface in the hybrid method (mechanical embedding), and GFN-FF is too soft there (docs/REV_GFNFF_TODO.md entry 22).
The opt-in term E = A exp(-b r) acts between atoms of different fragments (topological molecules at set-up) on the non-bonded repulsion pair list:

- `-gfnff.pair_repulsion "Cl-H:56350:4.3:x"`: list `El1-El2:A:b[:scope];...`, A in kcal/mol, b in 1/Angstrom; empty = off (reference). Scope `i`: both atoms inside the region, `x`: one inside and one outside (solute-solvent), `o`: both outside (solvent-solvent); no scope = every pair of different fragments.
- `-gfnff.pair_repulsion_region 1-173` defines the region; without a region every pair counts as outside.
- CPU only (`-gpu` falls back to the CPU, counted); plugin ABI 47; ctest `gfnff_pair_repulsion` (off = reference, single molecule unchanged, scopes, bad specification, FD gradient).
- Fit (Cl...H of the solute against CHCl3, GFN2 minus GFN-FF interaction of one CHCl3 moved outward along its contact vector, jl22-bgal droplet frames of the hybrid MD, 10 molecules x 4 shifts per frame, points with a pair below 1.9 A left out; one machine, n = 1): training frame rms 9.7 -> 1.4 kcal/mol, held-out frame 9.2 -> 1.6 kcal/mol.
  Valid only for Cl...H distances >= 1.9 A and for this solute class (sugar-receptor complex, CHCl3); no fit for H...H (amplitude 4 kcal/mol, left out), not tested for another solvent.
- Effect: in a 20 ps GFN-FF MD of the 200-CHCl3 droplet (one start, seed 7) the shortest Cl...H(solute) distance rises from 1.84 to 2.38 A, the number of pairs below 2.48 A falls from 51 to 3.
- Without a scope the term also acts between CHCl3 molecules: there it overshoots (CHCl3 dimers: GFN2 +7 to +9 kcal/mol, GFN-FF -1.5 to -3.6, with the term +13 to +22). Use scope `x`.

### Open: chloroform in GFN-FF is too dense, Cl...Cl is not the cause (Dec 19, 2026)

`scripts/solvent_droplet.py` now relaxes contacts after the grid placement (rigid-body moves, Cl...Cl >= 3.3 A, Cl...H >= 2.5 A): the start has no Cl...Cl pair below 3.0 A (shortest 3.30 A; the plain fcc grid had 93 below 3.0 A, shortest 2.35 A).
GFN-FF alone (one start, seed 7, no correction) then makes 334 intermolecular Cl...Cl pairs below 3.0 A after `-opt` (shortest 2.63 A) and 250 after 20 ps MD (shortest 2.45 A); the droplet radius falls from 20.3 A (start) to 17.0 A (opt) and 18.6 A (MD end).
A volume of 200 CHCl3 plus solute at 1.489 g/cm3 corresponds to about 19.6 A, so the droplet is clearly denser than the target (rough estimate from the largest distance, not a density measurement).
The earlier dimer fit for Cl...Cl used dimers from the hybrid-MD frames, which hold several close contacts at once; a scan of 252 clean dimer points (inward and outward shifts of dimers from the well-packed start) gives GFN2 against GFN-FF interaction:
Cl...Cl minimum 2.6-2.9 A: +2.3 / -0.8 kcal/mol, 2.9-3.2 A: -1.0 / -1.8, 3.2-3.5 A: -1.7 / -2.0, above 3.5 A: equal within 0.1; below 2.6 A GFN-FF is more repulsive (+47 against +18).
A Cl...Cl pair term is therefore not supported. In the liquid, GFN-FF has -0.67 Eh (H-bond term, -2.1 kcal/mol per molecule) and -0.54 Eh (halogen-bond term, -1.7 kcal/mol per molecule) for the 200 solvent molecules alone; whether these or the sum of weak many-body terms compress the liquid is not separated.

## Not tested

Chloroform liquid structure against experiment, the hybrid in MD (only single points ran), the solvent around the complex over longer times,
binding energy of the sugar in solvent, charged regions, GFN1, electrostatic embedding, energy conservation in NVE.
The literature reference for the subtractive QM/MM scheme is not added (unchecked).
