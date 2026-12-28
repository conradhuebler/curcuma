# gfn1/gfn2 with matrices split over several GPUs (Dec 28, 2026)

🤖 AI-generated. **State: prototype measured, implementation under way; nothing of this is reachable from curcuma yet.** Machine: 2x Intel Arc Pro B70 (32 GB).
One card today: [SQM_SYCL.md](SQM_SYCL.md); 10800 atoms (21600 basis functions) fill it.

## Aim and limit

Dense orbitals need n^2 memory, so two cards give at most sqrt(2) in size, about 15000 instead of 10800 atoms, and the time still grows with n^3.
Larger systems need divide and conquer (`-large_system_mode dc`, [SQM_LARGE_SYSTEMS.md](SQM_LARGE_SYSTEMS.md)).

## Prototype: one FP32 rotation step

`scripts/gpu_bench/dist_rotation.cpp` runs F C_o, G_ov = C_v^T F C_o, the angles, the rotation and the density on the pair pattern, once on one card and once with
the orbitals split **by rows** (basis functions in spatial order; border where half of the products lie on each side).

- F and P: each card holds its blocks of rows of the pattern. C: its rows of all orbitals.
- F C_o and the density need rows of the other card; they are fetched in pieces of 4096 columns while the piece before is multiplied.
- G_ov: sum over the cards. Rotation: each card alone.

Random orbitals, pair pattern of water spheres, mean of 3 steps, one run:

| atoms / functions | one card, ms | two cards, ms | faster | memory per card, GB (one / two cards) |
|---|---|---|---|---|
| 7500 / 15000 | 410 | 248 | 1.65 | 3.5 / 2.3 |
| 10200 / 20400 | 937 | 523 | 1.79 | 5.8 / 3.6 |
| 15000 / 30000 | 2769 | 1513 | 1.83 | 11.0 / 6.6 |

With the exchange before instead of during the products: 1.51, 1.63, 1.70 (two runs, equal within 1 %). In these compact spheres each half needs nearly all rows of the other one.

Checked at 9000 functions against FP64 on the host (`dist_check.py`): orbitals of both layouts equal to 1e-9 (largest element 6e-3), density to 3e-7 (largest 0.1), no
pair of the pattern missing or counted twice.

Not in the prototype: FP64 step, orthonormalisation, HOMO/LUMO, energy-weighted density, real F and S.

## Plan

Integrals, potentials, populations and gradient already work on the pair pattern. Dense n x n matrices exist only between the Fock build and the density on the
pattern, so the new layer replaces that part:

1. Fock matrix written to the stored entries instead of a dense matrix.
2. Orbitals from the single molecules or the geometry before, split by rows; orthonormalisation by the series with S on the pattern.
3. FP32 rotation steps, then the FP64 step of the occupied orbitals.
4. Density and energy-weighted density on the pattern, collected on the first card.
5. No full eigensolve: a system that needs one (small gap, no separate molecules) is an error with a clear text above the one-card limit.
6. Then divide and conquer as the rough first estimate for systems without small molecules, refined by the same rotation steps, so that the result stays exact.
