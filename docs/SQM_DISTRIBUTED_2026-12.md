# gfn1/gfn2 with matrices split over several GPUs (Dec 28, 2026)

🤖 AI-generated, ⚙️ machine-tested on one machine (2x Intel Arc Pro B70, 32 GB); human production testing pending. **Opt-in: `CURCUMA_GPU_SPLIT=2`.**
One card: [SQM_SYCL.md](SQM_SYCL.md); 10800 atoms (21600 basis functions) fill it. Split over two cards 12900 atoms (25800 functions) were run.

## Aim and limit

Dense orbitals need n^2 memory, so two cards give at most sqrt(2) in size, about 15000 instead of 10800 atoms, and the time still grows with n^3.
Larger closed-shell systems with a gap: `-large_system_mode local` on the CPU ([SQM_LOCAL_DENSITY_2026-12.md](SQM_LOCAL_DENSITY_2026-12.md)).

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

- Start: orbitals of the single molecules or of pieces of them (next section), later geometries: orbitals of the geometry before. Then FP32 rotation steps, FP64 for the occupied orbitals at the end.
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

**Not available** (error or normal path, which says so): charged systems, open shells, spin polarisation, cells, small gaps, large
molecules that cannot be cut (next section); orbitals and dense density for the host (wavefunction output, properties from the host).

**Limits still open:** 15000 atoms do not fit yet. The host needs n_shell^2 doubles for an array of the H0 scale factors (2.4 GB at 12900 atoms).

## Start of large molecules: divide and conquer, then the exact rotation steps

`src/core/energy_calculators/qm_methods/xtb_pieces.{h,cpp}`, `XtbGpuContext::Impl::pieceOrbitals`. Default on Intel GPUs from 2000 basis functions on, for one card and for
split orbitals; `CURCUMA_GPU_PIECES=0` = off, `CURCUMA_GPU_PIECE_SIZE` = functions per piece (150).

- Molecules above 400 functions are cut at acyclic single bonds between an sp3 carbon and C, N, O or S. Each piece is diagonalised together with everything within
  four bonds (region, about 200 functions).
- A piece keeps a fixed number of occupied and empty orbitals: the combinations with the largest weight on its atoms. The electron pair of a cut bond belongs to one
  side, the empty antibonding orbital to the other one, so the numbers add up exactly. No common chemical potential is needed.
- All levels of bonds cut at the rim of the region are filled. Half filled they took the electrons of the oxygen lone pairs in gfn1.
- Only the first SCF step of the first geometry uses these orbitals. Orthonormalisation and rotation steps with the whole Fock matrix follow, so the converged result
  does not contain the cuts. The largest first angle was 0.01 to 0.11 (limit 0.15).
- No start (then the former way: molecule solved whole, or full solve; with split orbitals an error if that is not possible): charged systems, odd numbers of electrons,
  a region above 1500 functions (nothing to cut, e.g. large conjugated systems).

gfn2 single points with gradient, one run each, s:

| system | atoms | one card, before | one card, pieces | two cards, pieces |
|---|---|---|---|---|
| PEO, one molecule | 1410 | 1.72 | 1.49 | (1.83) |
| PEO, two molecules | 2820 | 3.34 | 2.86 | 3.61 |
| PEO in water | 2910 | 3.00 | 2.72 | 3.26 |
| PEO, four molecules | 5640 | 9.7 | 8.5 | 7.7 |
| two PEO in water | 7320 | 13.7 | 13.7 | 11.1 |
| PEO, eight molecules | 11280 | not run | not run | 32.4 |

gfn1: 1.73 to 1.78 s (1410 atoms), 4.9 to 4.0 s (2820), 3.7 to 3.4 s (2910). Often one SCF step more than before, but cheaper ones.

**Checked** at an SCF threshold of 1e-9, gfn1 and gfn2, against the way without pieces: PEO with 1410 atoms, one card and split, energy and MD (ctest `xtb_sycl_pieces`,
gradient within 1e-10 Eh/A); a peptide with 309 and polystyrene with 325 atoms (one card, `CURCUMA_GPU_FRAG_START=500`), gradient within 1e-9 Eh/A.
Not tested: real proteins, zwitterions, branched or cross-linked polymers, elements beyond H, C, N, O. The 11280 atoms have no independent reference.

**Open:** gfn1 with split orbitals on two PEO molecules (2820 atoms) needs 20 instead of 11 SCF steps: the FP32 phase ends in a false fixed point, which is noticed and
continued in FP64 (energy within 2e-7 Eh). One card without pieces also stalls in FP32 there (14 steps).

## Plan

1. Memory of the first card, which also holds the integrals and the lists of the pattern.
2. FP32 noise of the split rotation steps for gfn1 (see above).
