# GFN-FF for large periodic boxes: PME, FP32 dispersion, NVE

AI-generated (Dec 17, 2026), machine-tested on constructed water boxes on one Ryzen + RTX 5090. Human production testing pending.

## How to run

```bash
curcuma -md box.xyz -method gfnff -gpu cuda -gfnff.gpu_periodic true -gfnff.pme true
curcuma -md box.xyz -method gfnff -gfnff.pme true        # CPU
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

NVE, 3000 atoms, 20 ps, `hb_update_force_every 1`: drift -0.014 mEh/ps (direct Ewald) and +0.010 mEh/ps (PME + FP32). D4 30 was not run in NVE.

A `dispersion_cutoff_bohr` up to 50 builds the pair list at cutoff + 5 Bohr; the kernels cut at the given value. The cutoff must be below L_min/2.

## Not tested, not implemented

- Not tested: trajectories beyond 20 ps, repeated NPT runs, other liquids, a complete ctest run of this state.
- Not implemented: PME on ROCm (warning, direct sum), PME without a cell.
- PME is one process-wide instance: not for concurrent calculators.
- Reference: Essmann et al., J. Chem. Phys. 103, 8577 (1995), doi:10.1063/1.470117 (not yet checked against the DOI).

## Developer options

The former `CURCUMA_*` environment variables of the GFN-FF code are parameters `-gfnff.dev_*`: drop `CURCUMA_` and a following `GFNFF_`, lower case.
`CURCUMA_GFNFF_STEPPHASE=1` is `-gfnff.dev_stepphase true`, `CURCUMA_PPCG_ITERS=1` is `-gfnff.dev_ppcg_iters true`. Older documents still name the variables.

ROCm: not ported, see [GFNFF_PME_ROCM_PORT.md](GFNFF_PME_ROCM_PORT.md).
