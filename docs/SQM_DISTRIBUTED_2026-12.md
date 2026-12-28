# gfn1/gfn2 with matrices split over several GPUs (Dec 28, 2026)

🤖 AI-generated, ⚙️ machine-tested on one machine (2x Intel Arc Pro B70, 32 GB); human production testing pending. **Opt-in: `CURCUMA_GPU_SPLIT=2`.**
One card: [SQM_SYCL.md](SQM_SYCL.md); 10800 atoms (21600 basis functions) fill it. Split over two cards 12900 atoms (25800 functions) were run.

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

## In curcuma: `CURCUMA_GPU_SPLIT=<number of cards>`

`src/core/energy_calculators/sycl/xtb_split.{h,cpp}` (class `XtbSplitOrbitals`); `xtb_gpu_context.cu` calls it in `splitBegin`, `splitSolve`, `splitWeightedDensity`.
There is no dense n x n matrix any more: S and H0 are computed into the stored entries, F, P and W live there too, only the orbitals are n x n and each card holds
its rows. Integrals, potentials, populations, mixing and gradient stay on the first card.

- Start: orbitals of the single molecules, later geometries: orbitals of the geometry before. Then FP32 rotation steps, FP64 for the occupied orbitals at the end.
- SCF threshold below 1e-6: all products with F, S and the occupied orbitals in FP64, as on one card.
- `CURCUMA_GPU_SPLIT=1`: the same code on one card. More shares than cards: several on the same card (tests).

gfn2, single point with gradient, water spheres (7320 atoms: PEO in water), one run each:

| atoms | one card, s | split over two, s | largest memory, first card, GB |
|---|---|---|---|
| 2910 | 2.9 | 3.7 | |
| 7320 | 13.7 | 12.3 | |
| 10800 | 34 | 26.6 | 20.4 |
| 12900 | does not fit | 49.0 | 26.9 |

gfn1, 10800 atoms: 49.7 s. Below about 7000 atoms one card is faster.

**Checked** (648 water atoms, SCF threshold 1e-9, gfn1 and gfn2, ctest `xtb_sycl_distributed`): gradient on one and on two cards within 6e-11 Eh/A of the normal
path, 3e-10 of the CPU; short MD. At the default threshold: energy of 1500 to 10800 atoms within 3e-7 Eh, gradient of 1500 to 7320 atoms within 2.1e-6 Eh/A (rms 3e-7) of one card.
Not checked against another path: 12900 atoms, where only the energy per molecule follows the smaller spheres (-5.07822 Eh at 10800, -5.07842 at 12900 atoms).

**Not available** (error or normal path, which says so): charged systems, open shells, spin polarisation, cells, small gaps, one molecule with more than 60 % of all
functions (needs a full eigensolve); orbitals and dense density for the host (wavefunction output, properties from the host).

**Limits still open:** 15000 atoms do not fit yet. The host needs n_shell^2 doubles for an array of the H0 scale factors (2.4 GB at 12900 atoms).

## Plan

1. Memory of the first card, which also holds the integrals and the lists of the pattern.
2. Divide and conquer as the rough first estimate for systems without small molecules, refined by the same rotation steps, so that the result stays exact.
