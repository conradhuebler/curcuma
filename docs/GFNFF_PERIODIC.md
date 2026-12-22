# Periodic GFN-FF: quick start

AI-generated, machine-tested on constructed water boxes (CPU, one RTX 5090, one RX 9060 XT); human production testing pending.
Details and measurements: [WP-PERIODIC-NONBONDED.md](WP-PERIODIC-NONBONDED.md), [GFNFF_PME.md](GFNFF_PME.md), [NPT.md](NPT.md).

## Input

The cell is the second line of the XYZ file: `unitcell a b c [alpha beta gamma]` in Angstrom and degrees (90 when omitted). Skewed
(triclinic) cells: CPU only, limits in [GFNFF_TRICLINIC.md](GFNFF_TRICLINIC.md). Without a cell the calculation is not periodic.

```bash
curcuma -sp box.xyz -method gfnff                          # CPU, Ewald Coulomb (default with a cell)
curcuma -md box.xyz -method gfnff -gfnff.pme true          # CPU, particle-mesh Ewald for large boxes
curcuma -md box.xyz -method gfnff -gpu rocm -gfnff.gpu_periodic true -gfnff.pme true   # or -gpu cuda
```

## What is periodic

Coordination numbers, D4 dispersion, repulsion, bonded terms, hydrogen and halogen bonds use the minimum image. The Coulomb term and the
EEQ charges use the same Ewald matrix (`-gfnff.coulomb_ewald`, default on), so energy, charges and gradient belong together. The atomic
virial gives the pressure (`-compute_pressure true`) and the barostats `-barostat berendsen|crescale` ([NPT.md](NPT.md)).

## Settings that matter

| Setting | Default | Use |
|---|---|---|
| `-gfnff.pme` | false | reciprocal Ewald sum on a mesh. With it the EEQ solve is matrix-free (`eeq_ewald_dense_max_atoms` 0). Faster than the direct sum from about 1500 atoms on ROCm. |
| `-gfnff.ewald_r_cut` | automatic | real-space radius in Bohr; with `pme` 18 Bohr unless set |
| `-gfnff.gpu_periodic` | false | `-gpu cuda` or `-gpu rocm` with a cell: without it a periodic cell runs on the CPU |
| `-gfnff.dispersion_cutoff_bohr` | 0 | D4 pair list: list built at 60 Bohr, pairs evaluated up to 50 Bohr, never beyond half the smallest cell width (edge of a box) |
| `-gfnff.hb_update_force_every` | 10 | NVE: set 1, equilibrate first (energy drifts otherwise) |
| `-gfnff.dev_cn_cells`, `dev_rep_cells`, `dev_hb_cells`, `dev_ewald_cells` | on | device cell-list pair searches (CUDA, ROCm; at least 3 cells per edge, otherwise the all-pairs search runs); 0 restores the all-pairs search |

## Limits

- Skewed (triclinic) cells (Dec 2026): CPU `-sp`, `-opt`, gradients, Ewald Coulomb and periodic EEQ; no PME, no GPU, no MD ([GFNFF_TRICLINIC.md](GFNFF_TRICLINIC.md)).
- `-gfnff.static_cn true` freezes CN, its derivatives and the D4 weights after the first step; the force is the derivative of the frozen energy.
  `static_charges` freezes the EEQ charges of the first step, `static_all` both; this holds on the CPU and on the ROCm device. On CUDA not run.
- Explicit `-gfnff.solve_method cholesky|lu|ldlt` stays dense under `pme` and is not the PME operator.
- GPU runs on two devices and cells above 46341 atoms on the device were never run.
