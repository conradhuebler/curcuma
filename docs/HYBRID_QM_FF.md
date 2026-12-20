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

### Cluster of 30 CHCl3: which GFN-FF term shortens Cl...Cl (Dec 19, 2026)

A blob of 30 CHCl3 from the clean start (no Cl...Cl below 3.0 A), optimised with GFN-FF (default, `-gfnff.hb_scale 0`, `-gfnff.xbond false`, `-gfnff.hbond false`) and with GFN2 (400 steps, not converged; one cluster, n = 1):

| optimiser | Cl...Cl pairs < 3.0 A | shortest Cl...Cl | R_g of the C atoms |
|---|---|---|---|
| start | 0 | 3.30 A | 8.59 A |
| GFN-FF default | 25 | 2.73 A | 6.42 A |
| GFN-FF H-bond scale 0 (halogen bond on) | 32 | 2.71 A | 6.76 A |
| GFN-FF halogen bond off | 7 | 2.79 A | 6.11 A |
| GFN-FF both off | 0 | 3.00 A | 6.14 A |
| GFN2 | 0 | 3.10 A | 7.08 A |

GFN2 binding per molecule at the geometries (kcal/mol): GFN-FF default -2.8, H-bond term off -5.1, halogen bond off -3.7, both off -6.9, GFN2 optimum -7.5.
GFN-FF binding per molecule at its own geometry -10.3 (GFN2 optimum geometry: -8.0).
Reading: both the H-bond and the halogen-bond terms pull Cl...Cl below 3 A; each term alone leaves part of it, both off give a GFN2-like structure. The cluster is still 10 to 15 % more compact than the GFN2 one with every variant,
so dispersion/Coulomb cohesion contribute too. `-gfnff.xbond false` (opt-in, CPU only, plugin ABI 48) switches off the halogen bond alone; the H-bond term has `-gfnff.hbond` (switches off both) and `-gfnff.hb_scale`.

Scan of `hb_scale` with the halogen bond off (same cluster, n = 1): Cl...Cl pairs below 3.0 A / GFN2 binding per molecule at the geometry: scale 1 (halogen bond off only) 7 / -3.7; 0.75: 4 / -4.6; 0.5: 2 / -5.8; 0.25: 2 / -6.3; H-bond off 0 / -6.9.
`hb_scale` is global and would also weaken the sugar-receptor hydrogen bonds; a solvent-solvent-only scale does not exist (the HB kernels would have to take a per-triple factor).
A reference comparison with pprcht/gfnff or xtb was not possible here (neither program is installed).

### Scoped H-bond factors `hb_scale_inside` / `hb_scale_cross` / `hb_scale_outside` (opt-in, Dec 19, 2026)

Water droplet, interaction of the complex with the k nearest waters (GFN2 against GFN-FF), split into complex-water and water-water: water-water agrees (k = 20: GFN2 -22.4 / -16.4, GFN-FF -19.4 / -15.2 kcal/mol; k = 40: -71.1 / -84.4 against -62.3 / -85.8), the over-binding sits at the interface (complex-water k = 20: -39.7 / -59.0 against -105.5 / -111.9).
GFN-FF terms of that interface (frame 41, k = 20, kcal/mol): H-bonds -68.9, Coulomb -44.0, dispersion -34.4, repulsion +42.9, bond (H-bond-modulated) -7.4; total -111.9.
`-gfnff.hb_scale_cross S` with `-gfnff.pair_repulsion_region 1-173` multiplies only the H-bond triples with one of donor and acceptor in the region (the others are `hb_scale_inside`, `hb_scale_outside`; all multiply `hb_scale`; CPU only, plugin ABI 48; ctest `gfnff_pair_repulsion` on a water dimer, FD 5e-7 Eh/A).
Complex-water interaction k = 20 (kcal/mol), GFN2 / S = 1 / 0.3 / 0.2 / 0: frames 20, 41 (fit): -39.7 / -105.5 / -58.3 / -51.6 / -38.1 and -59.0 / -111.9 / -63.8 / -56.9 / -43.2; frames 8, 31 (not used in the choice): -59.4 / -107.7 / -65.2 / -59.1 and -51.4 / -102.0 / -58.0 / -51.7.
S = 0.2 reproduces GFN2 to 0.4 kcal/mol on the two held-out frames and within 12 kcal/mol on the two fit frames; at k = 40 (frames 20, 41) it leaves -84 against -75 / -83. One droplet, one machine, n = 1; the factor is a fit to this complex and to water, not a general parametrisation.
MD check (20 ps GFN-FF, one start, with `hb_scale_cross 0.2` against without): the droplet stays together (one water more than 20 A from the complex at the end, none without), waters in contact with the complex (< 3.5 A) 87 against 97, shortest O(water)...H(complex) 2.06 against 1.80 A.
Chloroform: `-gfnff.xbond false` with `hb_scale_outside 0.25` was only tested as a global `hb_scale 0.25` on the 30-molecule cluster (table above); the interface factor for CHCl3 is not fitted.

### Fitting the factor per system: `scripts/fit_hb_interface_factor.py`

The cross H-bond energy is linear in `hb_scale_cross` (the EEQ charges do not change), so two GFN-FF single points per sample (factor 0 and 1) and one GFN2 interaction give the least-squares factor directly.
`fit_hb_interface_factor.py CURCUMA trj.xyz N_SOLUTE ATOMS_PER_SOLVENT FRAMES K [-- extra gfnff arguments]` does this for frames of a GFN-FF droplet MD (water, one start each, n = 1 droplet per system, k = 20 and 40 nearest waters, GFN2 as reference):

| solute (atoms) | least-squares `hb_scale_cross` | rms residual at that factor | rms at factor 1 |
|---|---|---|---|
| jl22-bgal complex (173) | 0.163 | 4.9 kcal/mol | 60.1 |
| receptor alone (146) | 0.199 | 5.1 | 72.8 |
| galactoside alone (27) | 0.683 | 3.3 | 9.5 |
| aaa-bglc complex (117) | 0.341 | 3.6 | 31.3 |
| macrocycle-bgal complex (231) | 0.000 (residuals -12 / -3 at k = 20) | 8.6 | 63.3 |

The factor is therefore not transferable between solutes (0 to 0.7); the fit per target system is the dynamic strategy. Samples are the same frames the factor is judged on (no hold-out except the jl22 frames 8 and 31 above).

### Binding energy of the sugar in water: what the hybrid can and cannot say (Dec 19, 2026)

Receptor and galactoside, frozen water environment of the complex droplet (6 frames of the GFN-FF MD): `E(R+S+W) - E(R+W) - E(S+W) + E(W)` with the hybrid method (QM region = the solute part), against the gas-phase GFN2 interaction at the same geometries: -34.9 / -38.2 / -35.4 / -40.2 / -37.3 / -38.4 kcal/mol (gas) against -36.1 / -38.5 / -35.6 / -40.9 / -39.1 / -37.4 (GFN-FF factor 1) and -35.9 / -38.2 / -35.3 / -40.5 / -38.9 / -37.1 (factor 0.163).
Result: the water does not change the interaction by more than 2 kcal/mol, because with mechanical embedding the QM region does not feel the water and the solute-water terms of GFN-FF cancel in the difference. Using the three per-system factors in the three terms instead shifts the result by +8 to +10 kcal/mol (an inconsistency, not physics).
A solvent effect on the binding therefore needs either electrostatic embedding (polarisation of the QM region by the water) or the free energy along a separation coordinate (umbrella sampling with `gfn2-in-gfnff`, about 1 s per step); neither was run.

### Chloroform interface (Dec 19, 2026)

20 ps GFN-FF MD from the clean start with `-gfnff.xbond false`, `hb_scale_outside 0.25`, `hb_scale_cross 0.25` and `pair_repulsion Cl-H:56350:4.3:x` (one start): Cl...Cl pairs below 3.0 A 144 (without these settings 250), shortest 2.55 A (2.45 A); Cl...H(complex) shortest 2.36 A; the droplet is looser (largest C distance 22.3 A against 18.6 A).
The complex-CHCl3 interaction (k = 20, frames 20 and 41) is -76.8 / -82.8 kcal/mol with `hb_scale_cross 0` and -85.4 / -89.8 with 1, GFN2 -49.0 / -55.0: the over-binding of about 28 kcal/mol does not come from the cross H-bond term; which other terms (Coulomb, dispersion) is not separated.

### Water droplet as a second solvent

500 H2O around the same complex (`solvent_droplet.py --solvent water --n 500`), GFN-FF `-opt` and 20 ps MD (one start): no collapse and no short contacts (shortest O...O 2.55 A after `-opt`, 2.43 A in the MD, no O...H below 1.5 A), first O...O maximum 2.95 A in the core.
GFN2 comparison and the interface correction are not done for water.

## Electrostatic embedding `-xtb.hybrid_embedding electrostatic` (Dec 19, 2026, 🤖, ⚙️ acetic acid dimer only)

The rest of the system enters the xTB Hamiltonian as fixed point charges Q_c (EEQ charges of the rest alone, frozen at set-up; `-xtb.hybrid_env_charges <file>` replaces them). Plain Coulomb, no damping. xTB energy E = sum_A q_A V_A with V_A = sum_c Q_c/r_Ac, added through the implicit-solvation slot (`ExternalPointCharges`, `src/core/solvation/external_point_charges.h`); `-xtb.external_charges <file>` ("x y z q" in A, e) does the same for a plain xTB run.

Energy: E = E_FF(all, no Coulomb) - E_FF(region, no Coulomb) + [E_FF(rest) - E_FF(rest, no Coulomb)] + E_xTB(region in the field). The Coulomb term of GFN-FF between region and rest is removed, the one inside the rest is kept; the Coulomb inside the region is xTB. Gradient exact for fixed Q, including the force of the region on the rest.

Checked: finite differences of the assembled energy, QM and MM atoms, max 1.6e-6 Eh/A (ctest `hybrid_qmff`, with fixed charges; without `hybrid_env_charges` every displaced geometry would freeze new charges, so a finite-difference test of the energy would be inconsistent by construction).

Not checked, so not claimed: physical quality (no comparison against a full GFN2 reference of region plus solvent), charge quality (EEQ charges frozen at set-up are wrong after the solvent reorganises), over-polarisation by close point charges (no damping; very short region-solvent contacts raise the QM energy without bound), refusals against GPU/cell/solvent only by code reading. CPU only.

Binding energy in frozen water (jl22-bgal + 500 H2O, six MD frames, n = 1 droplet; E(R+S+W) - E(R+W) - E(S+W) + E(W)): gas-phase GFN2 -34.9 ... -40.2 kcal/mol, mechanical -35.6 ... -40.9, electrostatic -34.5 ... -40.1 (hb_scale_cross 1) and -34.1 ... -39.7 (0.163); deviation from the gas phase at most 3 kcal/mol, no common sign. The embedding shows no solvent effect on the binding with a frozen environment (suspected: no reorganisation, so no dehydration cost); that needs a free-energy method (umbrella sampling). Raw numbers: vault Labor entry 2026-12-20 01 00.

## `-gfnff.hb_basicity_scale` (Dec 20, 2026, opt-in, CPU only)

`-gfnff.hb_basicity_scale "N:0.5"` multiplies the H-bond basicity of every acceptor atom of that element after the reference overrides (HB term only; acidity and halogen bonds unchanged). Why and how it was fitted: [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md) entry 24. Not part of the scoped factors: it applies to every H-bond of that acceptor, also solvent-solvent and inside the solute. Not tested with the hybrid method on a droplet.

Key `Nconj` (`"N:0.5;Nconj:0.15"`): replaces the N factor on nitrogen with three neighbours that belongs to a pi system (`pi_fragments > 0`: aniline, aminotriazine, amide, pyrrole type). Reason: at the receptor, three waters at conjugated amino N bind -0.6 to -1.1 kcal/mol in GFN2 but -3.5 to -6.7 in GFN-FF with N:0.5. Fit (two models only, water above the plane, GFN2 -3.4 and -3.9): aniline and 2-aminopyridine, factor 0.1 to 0.2 (0.15 chosen). Receptor + 12 H2O, error of the interaction energy against GFN2: MD geometry +18.3 (N:0.5) to +12.8 (with Nconj 0.15); relaxed geometry +16.1 to +16.5, unchanged. The rest there is many-body (GFN-FF -31, GFN2 -39) and water without N contact (six waters, GFN-FF 2.7 kcal/mol too weak in total against GFN2; the six waters at N are 5.4 too weak with N:0.5). **Reference check against native RI-MP2 (Dec 20, 2026, one GFN2-optimised geometry per model, no counterpoise, no CCSD(T)):** GFN2 is not a safe reference here. Water at amino N (def2-QZVPP/TZVPP): aniline GFN2 -3.4, MP2 -4.8, FF N:0.5 -5.8, Nconj 0.15 -4.0; 2-aminopyridine GFN2 -3.9, MP2 -5.8 (TZVPP), FF N:0.5 -5.7, Nconj 0.15 -3.6; NH3 GFN2 -5.4, MP2 -6.6, FF N:0.5 -5.3, N:1 -8.4. Against MP2 the best Nconj is about 0.3 (aniline) to 0.5 (aminopyridine), i.e. hardly a reduction; 0.15 follows GFN2. CH4...H2O (C-H to O, MP2 -0.60 at 2.4 A): GFN2 -0.95 (too attractive at short range, -0.78 against MP2 -0.13 at 2.2 A), GFN-FF -0.33 (too weak at 3.0 A: -0.24 against -0.55). Dispersion agrees between GFN2 and GFN-FF per water within 0.2 kcal/mol. Not tested: amides, pyrrole, other receptors, GPU. Central differences on the amino H atoms of aniline (and on NH3) differ from the analytic gradient by up to 2.6e-4 Eh/A, with and without any factor. Cause (Dec 20, 2026, measured): the inversion term of a three-coordinate N damps along its first neighbour (the hub), and the neighbour order is sorted from the geometry at set-up; a displacement of 0.004 A flips the order (0 3 2 1 -> 0 2 3 1 or 0 3 1 2) and changes the damped energy by about 2 % of 3e-5 Eh. The analytic gradient of the inversion term, reimplemented in Python, equals central differences of its energy at fixed order (3 digits or better). So an FD gate on such N atoms must keep the neighbour order fixed (or compare at a geometry with a unique order); the ctest uses atoms that are not affected.
