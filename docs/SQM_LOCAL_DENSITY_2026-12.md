# gfn1/gfn2 on the CPU with localised occupied orbitals (`-large_system_mode local`)

Dec 28, 2026. 🤖 AI-generated, ⚙️ machine-tested on one machine; human production testing is pending.
Code: `xtb_local_density.{h,cpp}`, `xtb_pieces.{h,cpp}` in `src/core/energy_calculators/qm_methods/`. Test: `ctest -R xtb_local_density`.

```
curcuma -sp big.xyz -method gfn2 -large_system_mode local                                # reach 12 Bohr
curcuma -sp big.xyz -method gfn2 -large_system_mode local -large_system_reach_bohr 14    # closer to the full result
```

## Idea

Divide-and-conquer after Yang (`-large_system_mode dc`) takes the density of each core from its own sub-system and adds the parts up.
The result is not idempotent, and its error falls only slowly with the buffer. Here the sub-systems give the start only:

1. The molecule is cut at single bonds into pieces of about 80 functions; the occupied orbitals of the pieces are the first guess of C.
2. For each Fock matrix of the SCF the first-order correction X of all occupied orbitals together is solved by conjugate gradients,
   `F X - S X G + sigma S C (C^T S X) = -(F C - S C G)`, `G = C^T F C`, with the orbitals of the pieces as the preconditioner.
3. The density is `P = 2 C (C^T S C)^-1 C^T`, idempotent up to the cut of the orbitals.

Each orbital has coefficients only on blocks of about 100 functions that come closer than the reach to its own block. This reach is the
one approximation. Error of the band energy at a fixed Fock matrix (1410 atoms, numpy prototype):

| reach or buffer | Yang | + coupled second order | one coupled rotation, orbitals not cut |
|---:|---:|---:|---:|
| 6 Bohr | 41 mEh | -0.12 mEh | 0.0005 mEh |
| 10 Bohr | 4.5 mEh | -0.00002 mEh | 0 |
| 14 Bohr | 0.16 mEh | 0 | 0 |

Details that were needed:

- Orbitals cut at the reach are not orthonormal at the minimum of the energy. The metric is kept (`Inv`) instead of orthonormalising them.
- Mixing occupied orbitals with each other leaves a small force because of the cut, and the orbitals drifted for hundreds of steps. Once
  the corrections are small (below 3e-4, or no longer falling) the reference orbitals stay, and the density depends on F only.
- Residuals are made in FP64, the conjugate-gradient steps run in FP32 (2910 atoms: 12.1 s to 6.6 s, together with the looser limit of the
  steps, 0.02 to 0.1).

## Accuracy

gfn2 unless noted, against the eigensolves of the same binary. dG: largest difference of a gradient component, Eh/Angstrom.

| system | reach 8: dE / dG | reach 12: dE / dG |
|---|---|---|
| 1410 atoms, polymer | -222 uEh / 1.9e-4 | 3.4 uEh / 6.7e-6 |
| 2910 atoms, polymer in water | -220 uEh / 1.7e-4 | 3.5 uEh / 6.4e-6 |
| 648 atoms, water (0 K) | 0.1 uEh / 2.5e-7 | 0.2 uEh / 2.5e-7 |
| polypeptide, 20 units | 6.0 uEh / 7.4e-5 | 0.2 uEh / 2.0e-6 |
| polystyrene, 20 units | -45 uEh / 1.4e-4 | 0.0 uEh / 6.0e-6 |
| `complex`, 231 atoms (0 K) | 0.0 uEh / 2.3e-7 | 0.0 uEh / 2.3e-7 |

- 1410 atoms by reach 6, 7, 8, 9, 10, 12 Bohr: -980, -612, -222, -96, -39, 3.4 uEh. The energy is not variational: it can lie below the full one.
- 3000 atoms of water at the default thresholds: 0.6 uEh, dG 1.6e-5 (SCF threshold, not the reach).
- gfn1, 1410 atoms, reach 12: 14.6 uEh, dG 6.3e-6.
- **The orbitals are filled as at 0 K.** The normal SCF smears at 300 K, which matters for a small gap: `complex` (0.32 eV) differs by
  12.8 uEh and dG 4.9e-4 from the run at 300 K and by 0.02 uEh and 2.3e-7 from the run with `-electronic_temperature 0`.
- **The gradient is not the exact derivative of the approximate energy where the reach cuts.** Difference quotients, 1410 atoms, three
  components: up to 1.4e-5 Eh/Angstrom off at 12 Bohr, 2.1e-4 at 7 Bohr; below 4e-6 where nothing is cut. Energy conservation in long NVE runs is therefore open.

## Time

gfn2, 8 threads, single point with gradient, one run each, wall time.

| atoms | eigensolves | reach 8 | reach 12 |
|---:|---:|---:|---:|
| 648 | 0.3 s | 0.85 s (first version) | - |
| 1410 | 1.9 s | - | 2.6 s |
| 2910 | 10.8 s | 3.9 s | 6.6-7.7 s |
| 3000 (water) | 9.5 s | - | 8.6 s |
| 5640 | not finished after 95 s | - | 10 s |
| 7320 | not measured | - | 17 s |

It pays from about 2000 to 3000 atoms. Below that the eigensolves are faster and exact. Memory: 9.1 GB at 7320 atoms; 10200 atoms of water went
beyond a limit of 12 GB, because the overlap and other matrices are still stored in full. The scaling of the solver is close to linear, that of
the memory is not.

Threads (gfn2, energy only, one thread per core, one run each, wall time; speed-up against the fewest threads of the row):

| system | 1 | 2 | 4 | 8 |
|---|---:|---:|---:|---:|
| 1410 atoms, local | 15.6 s | 8.0 s | 4.3 s | 2.4 s (6.6x) |
| 1410 atoms, eigensolves | 9.1 s | 4.9 s | 2.7 s | 1.7 s (5.4x) |
| 2910 atoms, local | 46.4 s | 23.8 s | 12.6 s | 7.2 s (6.5x) |
| 2910 atoms, eigensolves | - | 29.9 s | 16.8 s | 10.4 s (2.9x of 4x; local 3.3x) |

## Limits

- CPU, closed shell, neutral molecules, no unit cell, Broyden SCF, AVX-512, at least 200 basis functions. Everything else gives a warning
  and the eigensolves; the result is then the normal one. The same holds when the steps fail (gap too small, no bond to cut).
- No orbital energies, no HOMO-LUMO gap, no orbitals: the getters return nothing, the output says so.
- A small gap is noticed only when the steps fail. For a system with an unknown gap compare a smaller piece with the normal SCF.
- Only started, not validated: two trioses (132 atoms), geometry optimisation ends 2 uEh from that with eigensolves; 100 steps of NVE ran
  without a refusal. Each geometry starts again from the pieces.
- Not tested: transition metals, solvation, long molecular dynamics, optimisation of a molecule larger than the reach by much, conjugated or
  metallic systems, more than 7320 atoms.
- Diagnostics: `CURCUMA_LOCAL_TRACE=1` (times and steps), `CURCUMA_LOCAL_PIECE`, `CURCUMA_LOCAL_EXTRA`, `CURCUMA_LOCAL_ACCURACY`.

## Checks

`xtb_local_density` (energy and gradient against the eigensolves for gfn2 and gfn1, difference quotients, open shell, charge, wrong reach),
`large_system_modes`, `gpu_plugin_abi*` (ABI 62), all 16 `xtb_sycl_*` tests on two Arc Pro B70 after the move of `xtb_pieces`, `nvcc` compiles
`xtb_gpu_context.cu`. Not run: CUDA and ROCm devices.
