# GFN-FF for large periodic boxes: PME, FP32 dispersion, NVE

AI-generated (Dec 17, 2026), machine-tested on constructed water boxes on one Ryzen + RTX 5090. Human production testing pending.

## How to run

```bash
curcuma -md box.xyz -method gfnff -gpu cuda -gfnff.gpu_periodic true -gfnff.pme true
curcuma -md box.xyz -method gfnff -gfnff.pme true        # CPU
curcuma -md box.xyz -method gfnff -gpu rocm -gfnff.gpu_periodic true -gfnff.pme true
```

| Parameter | Default | Meaning |
|---|---|---|
| `-gfnff.pme` | false | reciprocal Ewald sum on a mesh (smooth PME); real-space radius 18 Bohr unless `ewald_r_cut` is set |
| `-gfnff.pme_spacing` | 1.0 | largest mesh spacing in Bohr |
| `-gfnff.pme_order` | 6 | B-spline order, 4 to 12 |
| `-gfnff.gpu_d4_fp32` | false | CUDA: D4 pair arithmetic in FP32, sums in fixed point (the virial stays FP64) |
| `-gfnff.eeq_p1_sparse 2` | built-in | sparse Phase-1 charges; shortens the setup of large systems |

## NVE: what you must do

Two settings decide whether the total energy is conserved. Neither has to do with PME or FP32.

1. **Equilibrate first** (e.g. 10 ps with `-md.thermostat csvr`). A constructed water box heated itself to 650 K.
2. **Rebuild the hydrogen-bond list every step: `-gfnff.hb_update_force_every 1`.** The default rebuilds it every 10 steps, and in between energy and forces do not belong to the same list.

Measured: 3000 atoms, periodic, CUDA, 5 ps, 0.5 fs, drift of the total energy, two seeds each.

| Run | Drift (mEh/ps) |
|---|---|
| constructed box (653 K) | -5.46 / -5.29 |
| equilibrated (304 K) | -1.52 / -1.56 |
| equilibrated, 0.25 fs | -0.81 / -0.80 |
| equilibrated, direct Ewald instead of PME | -1.47 / -1.51 |
| **equilibrated, `hb_update_force_every 1`** | **+0.07 / -0.06** |

One box, one start frame. Why halving the time step also halves the drift has not been examined. The cost of `1` at 100k atoms has not been measured.

## Accuracy

- PME against the direct Ewald sum on the GPU: largest force deviation 3.1e-7 Eh/A at the defaults, 7.5e-10 at order 8 / 0.6 Bohr.
- Orthorhombic boxes with unequal edges (8x10x14 and 14x8x10 waters, ~3400 atoms), 4 NaCl, and a net charge of +2: largest force deviation from the direct sum 2.7e-7 to 5.0e-7 at the defaults, 5e-10 to 1.6e-9 at order 8 / 0.6 Bohr (CPU and CUDA; the charged case on CUDA with `-gfnff.frag_charge_model reference`).
- `gpu_d4_fp32` against FP64, 24000 atoms: largest force deviation 7.4e-11 Eh/A; NVE drift unchanged in three paired 5 ps runs; repeated runs identical.

## Speed

RTX 5090, seconds per MD step, `pme` and `gpu_d4_fp32` on: 0.044 at 24000 atoms, 0.205 at 98304 atoms. NPT (Berendsen) runs at 98304 atoms (10 GiB VRAM) and 192000 atoms (19 GiB).

## Observables over 20 ps

24000 atoms of water, NPT (Berendsen, CSVR, 300 K), 0.5 fs, CUDA, one run each, density from the second half. `D4 30` = `-gfnff.dispersion_cutoff_bohr 30`.

| Run | Density (g/cm3) | O-O g(r) peak |
|---|---|---|
| direct Ewald | 1.0279 | 3.00 at 2.88 A |
| PME | 1.0256 | 3.05 at 2.93 A |
| PME + FP32 | 1.0269 | 2.94 at 2.93 A |
| PME + FP32 + D4 30 | 1.0254 | 3.00 at 2.93 A |
| PME + FP32 + `static_all` (at 2c613e7f) | 1.0161 | 3.00 at 2.93 A |

`static_all` lowers the density by about 1 % in this run (48 instead of 54 min). Which of the two freezes causes it has not been separated.

NVE, 3000 atoms, 20 ps, `hb_update_force_every 1`: drift -0.014 mEh/ps (direct Ewald) and +0.010 mEh/ps (PME + FP32). D4 30 was not run in NVE.

A `dispersion_cutoff_bohr` up to 50 builds the pair list at cutoff + 5 Bohr; the kernels cut at the given value. The cutoff must be below L_min/2.

## Not tested, not implemented

- Not tested: trajectories beyond 20 ps, repeated NPT runs, other liquids, a complete ctest run of this state.
- Not implemented: PME without a cell.
- With `pme true` the host sets `eeq_ewald_dense_max_atoms` to 0 (`gfnff_method.cpp`), so `auto` always takes the matrix-free pcg, which applies the PME operator and keeps the charges stationary for the PME energy. Before Dec 17, 2026, up to 1000 atoms the dense direct-Ewald matrix gave a virial error of 1.1e-5 Eh against 2e-8 Eh with the threshold at 0 (60 atoms, defaults; CPU, CUDA and ROCm alike, the code is shared). An explicit `cholesky`/`lu`/`ldlt` is still dense and not consistent with PME. Checked on ROCm (`gfnff_rocm_pbc_virial_pme` without the former workaround); the CUDA path shares the host code but was not built or run here (TODO.md).
- PME is one process-wide instance: not for concurrent calculators.
- Reference: Essmann et al., J. Chem. Phys. 103, 8577 (1995), doi:10.1063/1.470117 (not yet checked against the DOI).

## Developer options

The former `CURCUMA_*` environment variables of the GFN-FF code are parameters `-gfnff.dev_*`: drop `CURCUMA_` and a following `GFNFF_`, lower case.
`CURCUMA_GFNFF_STEPPHASE=1` is `-gfnff.dev_stepphase true`, `CURCUMA_PPCG_ITERS=1` is `-gfnff.dev_ppcg_iters true`. Older documents still name the variables.

## ROCm

AI-generated (Dec 17, 2026), machine-tested on one RX 9060 XT (gfx1200, 16 GiB) with constructed water boxes. Human
production testing pending.

`GfnffEwaldHip` (`rocm/ewald_hip.hip`) takes `-gfnff.pme`, `pme_spacing` and `pme_order` like the CUDA class: B-spline
weights, fixed-point spread, influence function and gather are the CUDA kernels. Two differences:

- FFT: hipFFT and rocFFT are not part of the ROCm 7.2.4 installation the plugin is built against, so the plugin has its
  own FP64 complex-to-complex FFT on the full mesh (Stockham passes in LDS, radices 2, 3, 4, 5). Against a direct DFT:
  relative error 2.2e-15 on four mesh shapes. A mesh edge above 1024 is refused: counted GPU fallback
  `gfnff_periodic_ewald_device` (`-gpu_strict true` stops with exit code 3), the EEQ and the Coulomb term then run on
  the host PME (equal to the CPU PME to 2e-11 Eh on one 6912-atom box, `pme_spacing 0.2`, edge 1080).
- Energy and virial of the mesh are summed per block in a fixed order (512 blocks) instead of one item per mesh point.

Off (default) the device code paths are unchanged: gradient md5 of the non-periodic w1k and caffeine and of two
periodic water boxes (3000, 12288 atoms), and a 30-step periodic MD (`.md.csv`, diagnostics) are those of the plugin
before the port.

Accuracy, `-sp -dump_gradient`, `-gfnff.ewald_r_cut 18` everywhere (same alpha), 3000 to 3360 atoms (cubic 10^3
waters; 8 x 10 x 14 and 14 x 8 x 10 waters; 4 NaCl; 2 Na+ with `-charge 2 -gfnff.frag_charge_model reference`):

| Comparison | Energy | Largest force deviation |
|---|---|---|
| ROCm PME against CPU PME, PME part (difference of the PME-minus-direct differences, all five boxes) | <= 2.5e-11 Eh | <= 9.2e-12 Eh/A |
| ROCm PME against CPU PME, whole model, the four non-cubic boxes | <= 2.1e-11 Eh | <= 9.2e-12 Eh/A |
| ROCm PME against ROCm direct Ewald, defaults | 1.2e-5 to 2.0e-5 Eh | 1.5e-7 to 9.8e-7 Eh/A (2 Na+ largest) |
| same, order 8 / 0.6 Bohr | 2.7e-8 to 3.5e-8 Eh | 1.5e-10 to 9.1e-10 Eh/A |

The CUDA numbers in the section Accuracy (other boxes of similar size) are 2.7e-7 to 5.0e-7 Eh/A at the defaults and
5e-10 to 1.6e-9 at order 8 / 0.6 Bohr.

On the cubic 3000-atom box ROCm and CPU differed by 8.3e-6 Eh and 4.3e-8 Eh/A with or without PME; the cause was
the D4 evaluation radius at L/2 on a lattice-built box, not PME (fixed Dec 17, 2026, see WP-PERIODIC-NONBONDED.md,
"Pairs at exactly L/2"); since then they agree to 7.5e-12 Eh (direct sum) and 1.3e-10 Eh with PME (gradients 7.5e-12 and 3.6e-14 Eh/A).

Mesh against the direct sum, cubic box, ROCm (largest force deviation in Eh/A, energy deviation in brackets):

| spacing (Bohr) | order 4 | order 6 | order 8 |
|---|---|---|---|
| 1.0 | 3.6e-6 (4.1e-4 Eh) | 1.5e-7 (1.8e-5 Eh) | 6.5e-9 (7.4e-7 Eh) |
| 0.8 | 8.6e-7 (8.9e-5 Eh) | 1.9e-8 (1.7e-6 Eh) | 5.0e-10 (5.8e-9 Eh) |
| 0.6 | 5.3e-7 (2.1e-5 Eh) | 5.8e-9 (2.3e-7 Eh) | 1.5e-10 (3.0e-8 Eh) |

Finite differences of the assembled surface (2160-atom box, 8 x 9 x 10 waters, `-sp` energies, steps 1e-3 and 5e-4 A,
Richardson, 8 components): largest deviation 4.4e-8 Eh/A on a component whose true value is zero by symmetry; the
same 4.4e-8 appears with the CPU PME and with the ROCm direct sum. The other seven components agree to 6.5e-9 Eh/A.
Virial (`test_gfnff_rocm_pbc_virial --pme`, ctest `gfnff_rocm_pbc_virial_pme`, with the matrix-free EEQ, see the
dense-EEQ item above): ROCm against CPU per term <= 6.4e-13 Eh (5 systems), against FD cell scaling <= 2.1e-8 Eh
(isotropic and three axial strains on two systems).

Speed, MD with 0.5 fs steps, time per step = (wall of 80 steps - wall of 1 step) / 79, one run each, 8 host
threads:

| Atoms | ROCm PME | ROCm direct | CPU PME | CPU direct |
|---|---|---|---|---|
| 1536 | 11.4 ms | 13.6 ms | 36.0 ms | 31.8 ms |
| 3000 | 24.0 ms | 31.4 ms | 59.9 ms | 75.6 ms |
| 12288 | 98.7 ms | 225.2 ms | 302.5 ms | 643.8 ms |
| 24000 | 204.0 ms | 598.3 ms | not run | not run |

1536 atoms is the smallest water box the H-bond search radius (21.2 Bohr below L_min/2) allows; PME was faster on
ROCm at every size measured, so no crossover was found. At 24000 atoms the energy call takes 181 ms with PME (median),
The device Ewald set-up per geometry (`-gfnff.dev_ewald_profile 1`, one single point) takes about 25 ms of it: candidate
search and list 10.3 ms with the cell list (6 x 6 x 6 cells), 14.2 ms with the all-pairs search, kernel values 10.1 ms;
the MD step is dominated by the EEQ pcg (195 of 208 ms in the step trace). ROCm and CUDA search candidates with a cell
list (edge r_cut + 0.1 Bohr, at least 3 cells per edge; ROCm also needs more than 27 cells, because 3 x 3 x 3 prunes
nothing); the list equals the all-pairs one (`-gfnff.dev_ewald_cells 0`) entry for entry. MD step medians, n = 3,
PME, cell list vs all-pairs: 14.5 vs 14.5 ms (3000 atoms, too few cells, same path), 84.2 vs 84.0 ms (12288),
187.5 vs 190.8 ms (24000); 34 MiB more device memory at 24000 atoms (unsorted row copy).
Device memory used (peak of `-gfnff.dev_vram 1`): 15418 MiB with PME and 16130 MiB without at 24000 atoms; 31944 atoms
do not fit either way (out of memory in the workspace set-up, before the Ewald part).

NVE, 3000 atoms, equilibrated 5 ps (CSVR, 300 K), then 2 ps, 0.5 fs, `hb_update_force_every 1`, one run each from the
same frame: drift -0.18 mEh/ps with ROCm PME, -0.18 mEh/ps with the CPU PME, -0.13 mEh/ps with the ROCm direct sum
(CUDA above: +0.07 and -0.06 mEh/ps over 5 ps; other box and start frame).

Not tested on ROCm: NPT with PME, trajectories longer than 2 ps, other liquids, wave64 devices, more than one GPU,
a mesh edge above 144 on the device (the largest one computed above).
