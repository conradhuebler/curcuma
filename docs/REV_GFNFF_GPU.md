# revgfnff on the GPU: inventory, stage plan, M1 hybrid (Nov 15, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080, two sessions), **not** human production tested. Worktree
`feature/gpu-revgfnff` on 3f5ea7b6; scripts, logs and raw tables in the session scratchpad `gpu_revgfnff/` (`timing.py`,
`mdbench.py`, `parity.py`, `fd.py`, `verify.py`, `fdv.py`, `md_cmp.py`, `mdtime.py`, `BERICHT.md`). Operator request: "revgfnff soll auch auf der GPU funktionieren".

## 1. Where the revgfnff CPU time goes (task 1)

Method: `-sp -dump_gradient` (one energy+gradient call, Calculation() wall time, HB/XB lists detected in this call),
`-cache_topology false`, median of 3 runs, 12 structures of 13 to 1296 atoms; ms. The GPU column is plain gfnff
(`-gpu cuda`), the first call too. The GPU plugin at 3f5ea7b6 runs the gfnff kernels only; `-method revgfnff -gpu cuda`
ignored `-gpu`.

| structure | N | revgfnff 1 thr | gfnff 1 thr | revgfnff 4 thr | gfnff GPU | of revgfnff (1 thr): HB/XB detect | rev E_over (serial) | repulsion nonbonded gfnff -> rev | bonded terms | rev prep + share | hbcoop | CN+EEQ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| caffeine | 24 | 0.25 | 0.19 | 0.52 | 1.68 | 0.05 | 0.01 | 0.00 -> 0.01 | 0.05 | 0.01 | 0.00 | 0.03 |
| WATER27 H2O20 | 60 | 1.44 | 1.27 | 1.51 | 2.13 | 0.67 | 0.05 | 0.02 -> 0.07 | 0.02 | 0.02 | 0.01 | 0.09 |
| trisaccharide | 66 | 0.89 | 0.68 | 0.71 | 2.10 | 0.22 | 0.07 | 0.02 -> 0.07 | 0.11 | 0.03 | 0.00 | 0.10 |
| aaa-bglc | 117 | 1.91 | 1.37 | 1.00 | 2.47 | 0.59 | 0.20 | 0.06 -> 0.24 | 0.17 | 0.03 | 0.02 | 0.21 |
| urea/water 197 | 197 | 9.31 | 7.96 | 5.40 | 3.01 | 5.50 | 0.62 | 0.18 -> 0.59 | 0.14 | 0.05 | 0.14 | 0.37 |
| pep20 | 309 | 9.40 | 7.49 | 5.46 | 3.17 | 3.69 | 1.41 | 0.33 -> 0.99 | 0.44 | 0.08 | 0.03 | 0.66 |
| polystyrene20 | 325 | 9.66 | 6.54 | 5.20 | 2.75 | 4.04 | 1.50 | 0.28 -> 0.81 | 0.51 | 0.09 | 0.00 | 0.54 |
| 432 H2O, no cell | 1296 | 71.55 | 57.35 | 42.61 | 13.84 | 23.40 | 8.31 | 2.62 -> 7.98 | 0.18 | 0.47 | 0.57 | 2.90 |

Unchanged by rev at 1296 atoms (1 thread): dispersion 8.8, H-bonds 9.2, Coulomb 4.1 ms. The 4-thread columns of the
per-term sums are CPU sums over threads, not wall time (raw: `timing_t4.tsv`).

Per MD step (4 threads, dt 0.5 fs, slope between 50 and 150 steps, lists refreshed as in production, n = 1 per cell):

| structure | N | revgfnff CPU | gfnff CPU | gfnff GPU |
|---|---:|---:|---:|---:|
| urea/water 197 | 197 | 3.34 | 1.88 | 2.06 |
| polystyrene20 | 325 | 4.70 | 2.38 | 1.24 |
| 432 H2O, no cell | 1296 | 38.68 | 22.68 | 1.30 |

Reading: the rev surcharge over gfnff is two pair terms and nothing else of weight - the over-coordination energy E_over
(a serial loop over every bonded and non-bonded repulsion pair, 8.3 ms = 12 % of the 1296-atom call, 20 % without the
HB detection) and the repulsion blend (the non-bonded repulsion kernel evaluates two exponentials and an erf per pair
instead of one exponential, +5.4 ms). The bonded terms carry all the rev complexity (continuous bond order, well forms,
valence share, CN pair correction) but cost 0.2-0.5 ms at every size. The GPU gfnff step at 1296 atoms is 1.3 ms, 17x
below the 4-thread CPU gfnff step and 30x below revgfnff.

## 2. What the rev family changes, sorted by how it can reach the GPU (task 2)

| class | rev part | CPU code | cost at 1296 atoms | GPU route |
|---|---|---|---:|---|
| (a) host-side additive term | hb_coop_term, hb_qassist, hb_coop_k_dd_q, ion_q2_k, cation wall/induction | `calcHBCoop`, `calcHBQAssist`, `calcIonQ2`, `cationInductionTerm`/`cationWallTerm` | 0.6 ms | add host energy and gradient to the device result (the cation terms already do) |
| (a) host-side, O(N) | the five bonded terms with w(r), well forms mg3/v3, valence share + chain rule, CN pair correction, prepareValenceShare/prepareWellForms | `calcBondsImpl` ... `calcSTorsionsImpl`, `applyValenceShareGradient` | 0.7 ms | host, as (a); the bond dE/dCN enters the device CN chain rule (`setHostDEdcn`) |
| (b) per-pair factors to an existing kernel | repulsion blend: b E(alpha_b, repab_b) + (1-b) E(alpha_n, repab_n), b = erf switch on R5/R4 of the pair | `calcNonbondedRepulsionImpl`, `calcBondedRepulsionImpl` | 8.0 ms CPU (2.6 without blend) | `k_repulsion` variant with the second parameter set and `bo_mult`; the device list builder needs the 1,3 and cation exclusions (`blend` false there) |
| (c) new kernels | E_over: per-atom sum of b2 orders over all blend pairs, softplus penalty, pair gradient (`rev_over_partner_weight` adds two more passes) | `calcOverCoordination` | 8.3 ms serial | k_rev_bo_sum (fixed-point per-atom sums) -> per-atom energy/dEdsum -> k_rev_over_grad over the same pair list |
| (d) not in the first step | react mode (2^k topology corners, transitions), SQE charge model, ensemble fragment charge (parallel work package gpu-ensemble), periodic cell/Ewald, ROCm/Vulkan twins | `FFWorkspace::calculate` corners, `calcSqeHardness`, `fragEnsembleBlend` | - | counted CPU fallback (`-gpu_strict true` stops) |

Benefit per stage, computed from the table above (1296 atoms, 4 threads, per step; 325 atoms in brackets):

| stage | host work left per step | expected step | gain vs CPU revgfnff 38.7 (4.7) ms |
|---|---|---:|---:|
| M1 (this document): (a) on the host, repulsion blend and E_over on the host too | bonded 0.3 + prep/share 0.5 + hbcoop 0.6 + repulsion 7.8 CPU-sum (~2 wall at 4 thr) + E_over 8.5 serial = ~12 | ~13-14 ms (~3.5) | ~2.8x (1.3x) |
| M2: E_over kernels (c) | ~3.5 | ~5 (~2.5) | ~8x (1.9x) |
| M3: repulsion blend kernel (b), device repulsion list again | ~1.5 | ~3 (~2) | ~13x (2.4x) |
| M4: hbcoop/hbq on the device | ~0.9 | ~2.5 | ~15x |

These are sums of measured parts, not measured runs of the later stages. The M1 row was too optimistic: measured 18.5 ms
(1.6x, section 3.1) instead of ~13-14 ms; the sum left out the host H-bond detection the hybrid needs (1.8 ms per step,
gfnff GPU with `-gfnff.gpu_hb_detect_on_device false` minus default) and the host part not overlapping the device work, so
the M2-M4 rows are upper bounds of the gain, not forecasts. Below
~150 atoms the GPU is slower than the CPU for gfnff already (1.7 ms fixed cost against 0.2 ms), so the hybrid pays
from a few hundred atoms on.

Parity question: bitwise GPU = CPU is not reachable (fixed-point device sums, different summation order of the pair
terms). The tolerance of 1e-8 Eh and 1e-6 Eh/A is the one plain gfnff meets against the CPU (GPU_REPRODUCIBILITY.md:
4.6e-12 Eh, 1.7e-13 Eh/A on 1410 atoms); the host part of the hybrid is the CPU code itself (same partition, same order).

## 3. M1: the host/device hybrid (built, task 3)

`-method revgfnff -gpu cuda` (PARAM `rev_gpu_hybrid`, default true; false = the old rule, revgfnff ignores `-gpu`):

- Device (plain gfnff kernels, unchanged): CN, EEQ, Coulomb pairs + self term + TERM 1b, D4 dispersion, H-bonds, X-bonds,
  BATM, CN chain rule. The five bonded kernels and the HB-alpha chain rule are not launched (`FFWorkspaceGPU::setBondedOnDevice(false)`),
  the device repulsion is off (`setRepulsionEnabled(false)`), the repulsion list is built on the host.
- Host (the CPU `FFWorkspace` of the wrapper's `GFNFF`, `setHostHybridTerms(true)`): bonds (w, well form, share, CN pair
  correction), angles, dihedrals, inversions, sTors, both repulsion lists with the blend, E_over, share chain rule, SQE
  hardness (never active here), hbcoop, hbq, ionq2, cation wall/induction; it skips dispersion, Coulomb, H/X-bonds, ATM,
  BATM and the CN chain rule. It runs at the device CN (`finalizeCNForCPU`) with the host-detected H-bond list
  (`gpu_hb_detect_on_device` forced off; the X-H HB coordination numbers and the hbcoop pairs need it).
- Seams: host energy and gradient (Eh/Bohr) are added to the device result like the cation terms; the host bond dE/dCN
  is uploaded once per step (`setHostDEdcn`) and added to the device dE/dCN right after its fixed-point conversion, before
  TERM 1b's qtmp and the CN chain rule read it (`k_add_host_vector`).
- Counted CPU fallback (`requestsCpuFallback`, `-gpu_strict true` stops): react topology mode, periodic cell, `rev_charge_model sqe`,
  ROCm (`GFNFFRocmBackend::has_rev_hybrid = false`: the HIP workspace shares the header with `setBondedOnDevice`/`setHostDEdcn`
  but neither defines nor honours them), Vulkan (plugin declines GFN-FF), charged multi-fragment systems with the ensemble charge
  model (as for gfnff; `-gfnff.frag_charge_model reference` keeps the GPU). `rev_gpu_hybrid false` is the old rule (warning,
  `-gpu` ignored, not counted, bitwise the 3f5ea7b6 result). `MethodFactory::createNativeGfnff` no longer
  routes `hb_coop_term on`, `hb_qassist on`, `ion_q2_k` and `rev_enabled` to the CPU when the hybrid is on.

### 3.1 Acceptance

Second pass (successor session, binary with the fixes of section 3.2; scripts `verify.py`, `fdv.py`, `md_cmp.py`, `mdtime.py`):

- CPU = GPU, `-sp -dump_gradient`, 16 structures of 13-1296 atoms (WATER27 H2O6/H2O20/OH-/H3O+, SCONF, two sugars, aaa-bglc,
  CHB6, Na+(H2O)6, Ca2+ cluster, caffeine, urea/water 197, pep20, polystyrene20, 432 H2O without cell), q = -1..+2 with
  `frag_charge_model reference`: worst |dE| 9.6e-12 Eh (1296 atoms), worst |dg| 1.1e-13 Eh/A at 1 thread; 1.1e-11 / 1.1e-13
  at 4 threads; the hybrid was announced and no fallback counted in every run (`-gpu_strict true`).
- FD gate of the assembled GPU surface (Richardson, h = 1e-3 and 1e-4 A, 3 random atoms x 3 components on 6 structures):
  worst 4.9e-11 Eh/A (h 1e-3), 6.0e-10 (h 1e-4, energy noise); CPU revgfnff 1.8e-11 / 2.4e-10. A first FD run of the
  first session gave 1.2e-5 Eh/A; it ran with an earlier version of the FD script (modified after it) and was not reproduced.
- Permutation (reversed atom order, 5 structures): GPU = CPU control to two digits in every case (<= 6.6e-10 Eh, urea/water
  197: 1.5e-3 Eh on both and on plain gfnff = Known Issue #34, atom-order dependence of GFN-FF, not the hybrid).
- Hybrid off, CPU path: 0 of 96 cases differ (energy string and gradient-file md5) against a fresh 3f5ea7b6 CUDA build:
  16 structures x {gfnff 1 and 4 threads, revgfnff 1 and 4 threads, gfnff GPU, revgfnff `-gpu cuda` (reference: ignored)
  against `-gfnff.rev_gpu_hybrid false`}.
- Counted fallback: react, `rev_charge_model sqe`, periodic cell, charged multi-fragment system with the ensemble model each
  count one fallback, give the CPU result bitwise and stop with exit 3 under `-gpu_strict true`; ROCm/Vulkan not run here.
- NVE MD (seed 42, dt 0.5 fs, 200 and 2000 steps, 1 thread) CPU against GPU hybrid: <Epot> differs 5e-13 Eh (H2O20, 200
  steps) to 1.4e-6 Eh (urea/water 197, 2000 steps, chaotic divergence), the same order as plain gfnff CPU against GPU
  (4.5e-13 / 2.0e-5); n = 1 per structure, 3 structures.
- ctest `-L "gfnff|rev|react"`: 177 of 184 pass, 2 skip, 5 fail; the same 5 fail and the same 2 skip on the 3f5ea7b6 build (hbond_energies_cuda,
  gfnff_gpu_charge_groups, cli_gfnff_06_eeq_solver_control, cli_simplemd_18 gfnff drift slope, cli_confsearch_05); the new
  `cli_gfnff_gpu_06_revgfnff_gpu_hybrid` passes.

MD wall time per step (slope 50 -> 250 steps, CSVR 300 K, dt 0.5 fs; median of n = 3, min-max in brackets; RTX 5080 shared
with other jobs, machine load ~12 of 32 cores; ms):

| structure | N | revgfnff CPU 4 thr | revgfnff GPU 4 thr | gain | gfnff CPU 4 thr | gfnff GPU 4 thr |
|---|---:|---:|---:|---:|---:|---:|
| caffeine | 24 | 0.10 (0.09-0.13) | 0.39 (0.29-0.44) | 0.26x | 0.09 | 0.46 |
| trisaccharide | 66 | 0.43 (0.41-0.43) | 0.98 (0.97-1.22) | 0.44x | 0.30 | 0.80 |
| aaa-bglc | 117 | 0.83 (0.79-0.92) | 1.59 (1.53-1.76) | 0.52x | 0.58 | 1.18 |
| urea/water 197 | 197 | 2.78 (2.75-2.81) | 3.62 (3.18-3.62) | 0.77x | 1.89 | 1.79 |
| polystyrene20 | 325 | 3.93 (3.82-4.31) | 4.13 (3.77-4.32) | 0.95x | 1.74 | 1.58 |
| 432 H2O, no cell | 1296 | 29.0 (26.6-30.3) | 18.5 (17.0-19.3) | 1.57x | 16.5 | 1.54 |

At 8 threads (n = 3): 325 atoms 3.92 / 4.00 ms (0.98x), 1296 atoms 26.0 / 16.5 ms (1.58x). Host phases of the hybrid
at 1296 atoms, 4 threads, first call (n = 3): E_over 8.4-9.4 ms (serial), bonded + repulsion partition 2.8-2.9 ms.

### 3.2 Fixes of the second pass

- ROCm: the backend check was a declaration trait on `setBondedOnDevice`/`setHostDEdcn`; the HIP workspace shares
  `cuda/ff_workspace_gpu.h`, so the trait was true there while `setHostDEdcn` has no HIP definition (link error of the ROCm
  plugin, or bonded terms counted twice). Now `Backend::has_rev_hybrid` (CUDA true, ROCm false) with `if constexpr` at the
  two calls. Not compiled with a ROCm SDK. The same pattern exists for `gfnffWorkspaceCNAtomTypes`/`setCNAtomTypes` (3f5ea7b6, not changed).
- The host workspace skips the CN chain rule explicitly with `setHostHybridTerms` (before: only because its CN derivative store
  stays empty in the hybrid).
- The hybrid announcement is a `result()` line (verbosity 1), which the cli test greps; the fallback note no longer appends
  "-gfnff.solvent none keeps the GPU" to reasons that are not the solvent.

## 4. Not done, limits

- E_over and the repulsion blend still run on the host (M2/M3 above); E_over now runs on the thread pool (section 5).
  Superseded: the repulsion blend runs on the device since M3 (section 6), E_over since M2 (section 9).
- ROCm/Vulkan: counted fallback (the HIP workspace has no `setBondedOnDevice`); the periodic cell and react mode too.
- The host part runs with the `-threads` pool like the CPU path; the device kernels of this step overlap it only partly
  (the host part starts after the EEQ charges exist, because the cation induction term reads them).
- `-print_frequency`/`-dump_frequency` below 1 fs end `-md` with SIGFPE (exit 136) on the 3f5ea7b6 build as well, gfnff
  and revgfnff, CPU; not caused by the hybrid, not fixed here.
- Not tested: MD longer than 1 ps, `-opt`, multi-GPU split, charged systems with the ensemble charge model on the GPU
  (parallel work package), systems with halogen bonds under the hybrid, `hb_cooperativity != 0` (still CPU-only).

## 5. E_over on the CPU thread pool (Nov 15, 2026)

🤖 AI-generated, ⚙️ machine-tested, not human production tested. Worktree `feature/overcoord-threadpool` on 21a244e2;
scripts and raw tables in the session scratchpad `overcoord_pool/` (`overtime.py`, `accept.py`, `extra.py`, `mdtime.py`,
`BERICHT.md`). `FFWorkspace::calcOverCoordination` serves CPU revgfnff and the host part of the GPU hybrid alike.

- The loop: one index range over the bonded and the non-bonded repulsion list (all `blend` pairs; 234k pairs at 1296
  atoms), cut into T contiguous blocks; each block sums into its own per-atom vector, gradient matrix and virial, which
  the main thread adds in block order. T = 1 (one thread, or fewer than 4096 pairs per thread) writes the members in the
  former order. The per-atom softplus stays serial (O(N), 0.03 ms).
- Two bit-neutral savings in the serial work: a pair with b2 switch argument x < -30 has b = 0 and db/dr = 0 exactly
  (erf = -1, exp underflows), so it is skipped after an r^2 test (68 % of the pairs of the water box); the gradient pass
  evaluates db/dr alone (`RevGFNFF::bondOrderD`, same statements as `bondOrder`). 1 thread: 8.0 -> 4.1 ms at 1296 atoms.
- E_over per call (`-sp`, energy + gradient, verbosity-2 phase line, median of n = 5, CPU build with AVX-512; ms):

| structure | N | pairs | HEAD 1 / 4 / 8 thr | new 1 / 4 / 8 thr | gain at 8 thr |
|---|---:|---:|---:|---:|---:|
| trisaccharide | 66 | 2.1k | 0.066 / 0.068 / 0.067 | 0.051 / 0.050 / 0.051 (T = 1) | 1.3x |
| urea/water | 197 | 19k | 0.63 / 0.62 / 0.63 | 0.36 / 0.19 / 0.21 | 3.0x |
| polystyrene20 | 325 | 53k | 1.40 / 1.41 / 1.44 | 0.50 / 0.31 / 0.20 | 7.4x |
| 432 H2O, no cell | 1296 | 234k | 7.97 / 8.21 / 8.27 | 4.07 / 1.66 / 1.30 | 6.4x |
| urea400/water1000 | 6200 | 1.47M | 51.6 / 51.5 / 52.2 | 31.0 / 11.3 / 7.9 | 6.6x |

- Acceptance: 1 thread bitwise against HEAD (md5 of the `-dump_gradient` file incl. the 15-digit energy) in 32 of 32
  cases (16 structures x gfnff/revgfnff), gfnff also at 4 threads, the CUDA hybrid at 1 thread 16/16 and below the
  pool threshold at 4 threads; `rev_over_partner_weight true` 5/5; the 432-water box with cell (sp, and 20 Berendsen
  NPT steps: Epot, Etot, P, V as printed). With the pool path (>= 197 atoms, 4 threads) the gradient moves by <= 5.6e-17
  Eh/A against HEAD at the same thread count, energy unchanged in 15 digits. New 4 / 8 threads against new 1 thread:
  <= 3.1e-13 / 1.1e-12 Eh, <= 1.1e-15 Eh/A; HEAD differs from its own 1-thread result by the same amounts (the partition
  sums of the other terms). FD gate of the assembled gradient at 4 threads (Richardson, h = 1e-3 A, 9 components each):
  urea/water 7.7e-11, pep20 1.3e-10, polystyrene20 8.7e-11, 1296 waters 1.6e-9 Eh/A, identical to HEAD. Reversed atom
  order: identical deviations to HEAD on 7 structures. ctest `-L "gfnff|rev|react"` (CPU build): 144/145, the failing
  `cli_simplemd_18` (gfnff drift slope 6.4e-6 > 2e-6 Eh/ps) fails identically with the HEAD binary.
- MD step (slope 50 -> 250 steps, CSVR 300 K, dt 0.5 fs, CUDA build for both arms, n = 3, median (min-max), ms). The
  RTX 5080 ran another user's GFN2 MD during all runs (39-96 % load; plain gfnff GPU at 1296 atoms 4.2 ms instead of the
  1.5 ms of section 3.1), so the GPU columns are slower than in section 3.1 for HEAD and new alike:

| structure | N | thr | CPU HEAD | CPU new | gain | GPU hybrid HEAD | GPU hybrid new | gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| caffeine | 24 | 4 | 0.09 (0.08-0.13) | 0.10 (0.10-0.11) | 0.9x | 1.17 (1.14-1.18) | 1.15 (1.13-1.33) | 1.0x |
| urea/water | 197 | 4 | 2.69 (2.46-2.74) | 2.02 (1.90-2.04) | 1.33x | 6.97 (6.94-7.00) | 6.00 (5.72-6.03) | 1.16x |
| polystyrene20 | 325 | 4 | 3.97 (3.86-3.98) | 2.57 (2.51-2.64) | 1.54x | 7.26 (7.21-7.45) | 5.81 (5.79-5.86) | 1.25x |
| 432 H2O, no cell | 1296 | 4 | 28.1 (28.1-28.3) | 20.9 (20.7-21.1) | 1.35x | 26.5 (26.3-26.6) | 19.3 (18.4-19.7) | 1.37x |
| polystyrene20 | 325 | 8 | 3.61 (3.55-3.66) | 2.07 (2.06-2.14) | 1.74x | 7.12 (7.11-7.38) | 5.03 (4.85-5.04) | 1.42x |
| 432 H2O, no cell | 1296 | 8 | 23.2 (22.9-23.3) | 15.1 (15.0-15.3) | 1.54x | 25.0 (24.7-25.6) | 15.8 (15.2-15.8) | 1.58x |

- Against the predecessor's estimate (1296 atoms, 4 threads, both against the HEAD CPU revgfnff step: CPU ~1.3x, GPU
  hybrid ~2.4x): CPU measured 1.35x. The hybrid saves 7.2 ms per step like the CPU, but on the shared GPU the new hybrid
  step (19.3 ms) is only 1.46x below the HEAD CPU step (28.1 ms), not 2.4x. Uncontended, the same saving on the 18.5 ms
  of section 3.1 would give ~11.3 ms, 2.6x below the 29.0 ms CPU step there - computed, not measured.
- Next bottleneck (1296 atoms, 4 threads, first call): CPU revgfnff is the partition (dispersion 8.9, H-bonds 9.0,
  non-bonded repulsion 7.8, Coulomb 4.0 ms CPU sum, 13.4 ms wall) and the HB/XB re-detection; E_over is 1.8 ms. In the
  hybrid the host keeps the bonded + repulsion partition (2.9 ms), the host H-bond detection (1.8 ms, section 2),
  E_over (1.7 ms) and rev_prepare (0.7 ms). A device E_over (M2) can save at most the 1.3-1.7 ms left; M3 (repulsion
  blend on the device) and the device HB detection carry more.
- Not done: the per-atom loop and prepareShareCaps stay serial; ROCm/Vulkan not built; the threaded virial is checked
  only through the printed NPT columns (the virial unit test `revgfnff_pbc` runs below the pool threshold).

## 6. M3: the repulsion blend on the device (Nov 15, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080 shared with other jobs at 35-100 % load), not human production tested.
Worktree `feature/gpu-revgfnff-m3` on 74fa179f; scripts, logs and raw tables in the session scratchpad `gpu_m3/`
(`decomp.py`, `mdtime.py`, `verify.py`, `fdv.py`, `stufe_1.md`, `BERICHT.md`).

- Kernel `k_repulsion_blend` (`cuda/gfnff_kernels.cu`): statement for statement `calcBondedRepulsionImpl` /
  `calcNonbondedRepulsionImpl`, b = (1 + erf x)/2 with R = bo4 (bonded list) or bo5 (non-bonded list) centre times
  (rcov_i + rcov_j) fat_i fat_j. b depends on r and per-atom constants only, so no dE/dCN crosses the seam. Pairs
  without the blend flag take the `k_repulsion` formula. Always FP64 (the mixed-precision variant has no blend).
- The blend flag and the second parameter set travel with the repulsion lists (`RepulsionSoA::blend`, `blend_par`,
  filled by both CUDA upload paths only when a pair carries `GFNFFRepulsion::blend`; plain gfnff lists are untouched);
  rcov/fat are uploaded once (`FFWorkspaceGPU::setRepulsionBlend`). The host keeps both lists (E_over and the share read
  them) and their refresh; every refresh re-uploads them (`updateRepulsion`). The host workspace skips the two
  repulsion kernels (`FFWorkspace::setHostSkipRepulsion`, default false = CPU path unchanged).
- PARAM `rev_gpu_repulsion` (default true); false = the M1 hybrid, bitwise the 74fa179f hybrid (16/16). CUDA only
  (`Backend::has_rev_hybrid`); ROCm/Vulkan keep the counted CPU fallback for revgfnff.
- Acceptance: CPU = GPU on 16 structures (13-1296 atoms, q -1..+2): |dE| <= 7.1e-12 Eh, |dg| <= 1.05e-13 Eh/A at 1 and 4
  threads; compressed/stretched geometries (x0.70/0.80/1.15, blend inside its switch, |g| up to 13 Eh/A) <= 9.9e-14 Eh
  and 1.8e-12 Eh/A; FD gate of the GPU surface (Richardson, h 1e-3 A, 6 structures x 9 components) 6.2e-11 Eh/A;
  reversed atom order identical to the CPU control (urea/water 1.5e-3 Eh on both = Known Issue #34); bitwise against
  74fa179f 0/112 (CUDA build: CPU paths, gfnff GPU, hybrid off, M1) and 0/64 (CPU build); counted fallback for react,
  sqe, cell, the two-variant ensemble (Cl2-), exit 3 with `-gpu_strict true`; ctest `-L "gfnff|rev|react"` 178/185
  pass, the same 5 fail and 2 skip on the 74fa179f build.
- Time per MD step (4 threads, slope 50 -> 250 steps, CSVR 300 K, dt 0.5 fs, median of n = 3 (min-max), ms; plain gfnff
  GPU 4.1 ms at 1296 atoms instead of the ~1.5 ms of an unshared GPU, so all GPU columns are inflated):

| structure | N | revgfnff CPU | hybrid M1 (74fa179f) | hybrid M3 | M3 vs M1 | gfnff GPU |
|---|---:|---:|---:|---:|---:|---:|
| trisaccharide | 66 | 0.38 (0.32-0.40) | 1.91 (1.87-2.20) | 2.26 (2.08-2.64) | none (noise) | 2.05 |
| urea/water | 197 | 1.87 (1.86-2.15) | 6.31 (6.28-6.65) | 5.61 (5.52-5.93) | -0.7 ms | 4.62 |
| polystyrene20 | 325 | 2.49 (2.45-2.60) | 5.95 (5.68-6.04) | 5.61 (5.57-5.89) | -0.3 ms | 3.47 |
| 432 H2O, no cell | 1296 | 20.8 (20.8-20.9) | 18.6 (18.6-19.6) | 16.4 (15.7-17.1) | -2.2 ms (1.14x) | 4.09 |

- Against the estimate (~3.5 ms host time saved at 1296 atoms): 2.2 ms per step measured; the host partition fell from
  2.3-2.5 to 0.36-0.43 ms (`-sp`, verbosity 2), the host part of the step (`host_calc`, STEPPHASE) from 7.1 to 4.8 ms.
- Host part left at 1296 atoms (`-sp`, 4 threads, ms): X-H H-bond CN of the bond term (`computeHBCoordinationNumbers`,
  97k triples) 1.8, hbcoop/hbq lists 1.3, E_over 0.9-2.2, rev_prepare 0.55, bonded partition 0.4; plus the host H-bond
  detection 1.4 ms per step (refresh every 10 steps; the device detection of plain gfnff 0.47). The candidates of the
  stage plan carry little: bonded terms alone <= 0.4 ms (with the H-bond CN <= 2.2 ms, but the whole rev bond term would
  have to move); device HB detection <= 0.9 ms at 1296 atoms and nothing at <= 325 atoms (device 0.32-0.65 against host
  0.29-0.56 ms), and the host would still need the full H-bond list (case, acidity, basicity, charges) for hbcoop and the
  bond HB data. Neither was built. The largest remaining item is the H-bond CN + hbcoop list pair (3.1 ms, serial,
  identical on the CPU path).
- Below ~300 atoms the hybrid stays 3-6x slower than the CPU on this shared GPU (as plain gfnff GPU is); M3 does not
  change that: the step there is device latency, not host work. Recommendation for an automatic `-gpu` choice
  (nothing built): revgfnff on the GPU only from ~1000 atoms; the crossover between 325 and 1296 atoms was not located
  and must be measured on an unshared GPU.
- Diagnostics added: the STEPPHASE line (CURCUMA_GFNFF_STEPPHASE=1) prints `host_rev`, `host_cnwait`, `host_calc`; the
  verbosity-2 FFWorkspace serial-phase line prints `hb_cn` and `hb_lists`.
- Not tested: ROCm/Vulkan (not built), multi-GPU, MD longer than 125 fs, `-opt`, halogen bonds under the hybrid, an
  unshared GPU.

## 7. revgfnff with a periodic cell in the GPU hybrid (Nov 15, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080 shared with another job, machine load 4-32), not human production
tested. Worktree `feature/gpu-cell-minimum-image` on d2f70edb; scripts, logs and raw tables in the session scratchpad
`gpu_cell/` (`build_structs.py`, `verify.py`, `fd.py`, `md_cmp.py`, `mdtime.py`, `stepphase.py`, `BERICHT.md`).

- **Change**: `-method revgfnff -gpu cuda -gfnff.gpu_periodic true` with an orthorhombic cell runs the rev hybrid inside
  the S2 periodic hybrid ([WP-PERIODIC-NONBONDED.md](WP-PERIODIC-NONBONDED.md) S1/S2) instead of the counted CPU fallback:
  device CN/D4 + tail/HB/XB/BATM/repulsion blend with the minimum image, host periodic EEQ + Ewald pair term, host rev
  terms (bonded, E_over, share, hbcoop/hbq, cation induction/wall) in the CPU `FFWorkspace`, whose terms already take the
  minimum image. `rev_cation_nonbonded` with a cell stays on the GPU in the same hybrid (also for plain gfnff). S1
  (`coulomb_ewald false`) keeps the fallback. Cell with react or `rev_charge_model sqe` is refused on CPU and GPU alike.
- **Three seams fixed in `FFWorkspace` (only with `setHostHybridTerms`, false on every CPU path)**: the Ewald self and
  background terms were added a second time by the host part (they come with `evaluateEwaldCoulomb`), the host D4 tail
  energy is a device term, and the host part claimed a valid virial: `-compute_pressure` printed -77187 bar against 917
  bar on the CPU (432 H2O, first test run); now it stops with the "no atomic virial" message like plain gfnff on the GPU.
- **Acceptance**: CPU = GPU on 9 cell structures (64/128/216/432/864 H2O, methyl glucoside and caffeine in water, Na+ and
  Cl- in 127 H2O, L 23.2 A, 192-2592 atoms), gfnff and revgfnff, 1 and 4 threads: |dE| <= 1.65e-11 Eh, |dg| <= 1.5e-13
  Eh/A (gate 1e-8 / 1e-6); Na+ with the default ensemble model (charge groups) 1.9e-12 Eh. FD of the assembled GPU
  surface (Richardson, h 1e-3/5e-4 A, 3 atoms nearest a face x 3 components, 3 structures): 2.0e-7 Eh/A worst, the same
  2.0e-7 on the CPU, for gfnff as well (one water atom of the glucoside box), so a property of the periodic surface, not
  of the hybrid. Reversed atom order: GPU = CPU control (Na+ under gfnff `reference` moves 0.18 Eh on both: charge on
  the fragment of atom 1). Bitwise against d2f70edb: 0 of 90 cases (CPU gfnff/revgfnff 1/4 threads with and without a
  cell, 18 structures, plus gfnff GPU); CPU-only build 0 of 72 (before the virial fix, see BERICHT). NVT 100 fs CPU vs
  GPU: printed Epot identical (3 boxes). ctest: `gfnff_gpu_pbc_refuse/terms/hybrid`, `pbc_gpu_guard`, `revgfnff_pbc`,
  `pbc_virial`, `gfnff_hb_qassist_cell`, `gfnff_ion_q2`, `pbc_npt_cell_update`, the cli GPU tests (new
  `cli_gfnff_gpu_07_revgfnff_gpu_cell`, fails with the d2f70edb binary) pass.
- **Time per MD step** (4 threads, slope 50 -> 350 steps, CSVR 300 K, n = 3 median; GPU shared at 7-85 % load, ms):

| box | N | gfnff CPU | gfnff GPU | gain | revgfnff CPU | revgfnff GPU (was CPU fallback) | gain |
|---|---:|---:|---:|---:|---:|---:|---:|
| 432 H2O | 1296 | 45.4 | 30.7 | 1.48x | 52.3 | 41.8 | 1.25x |
| 864 H2O | 2592 | 119.4 | 76.3 | 1.57x | 132.1 | 114.1 | 1.16x |

- Where the hybrid step goes (432 H2O, 4 threads, STEPPHASE median of calls 21-120, n = 3): gfnff 29.2 ms = host EEQ
  23.5 + host Ewald 2.5 + device < 1; at 8 / 16 threads 19.9 / 13.3 ms (EEQ 16.2 / 10.9). revgfnff adds the host rev
  part, ~11-15 ms with the cell against 4.8 without: the bulk box has 442k non-bonded repulsion pairs (233k as a
  cluster) and 160k H-bond triples (97k), so E_over (4.8 ms), the X-H H-bond CN (3.0) and the hbcoop lists (2.8) grow.
- Not done: atomic virial on the GPU path (pressure and barostats still need the CPU; plan in the session BERICHT),
  device EEQ/Ewald (S3/S4), ROCm/Vulkan, multi-GPU, MD longer than 175 fs on the GPU with a cell.

## 8. Box MD on the GPU: virial, NPT and the reciprocal Ewald sum (Nov 16, 2026)

**Merge of Nov 24, 2026 (origin/devel/methods into revgfnff):** the device virial and the device Ewald of this section were replaced by the parallel devel/methods implementation (GPU_PERIODIC_GAPS A1 device virial, A2/S3 `-gfnff.gpu_ewald_device`, default true, which also covers the reciprocal sum); `-gfnff.gpu_ewald_recip` and its `k_ewald_*` kernels and host hooks are removed. The revgfnff device terms keep their virial inside the A1 framework (slot `VIR_OVER`, in-kernel virial of `k_repulsion_blend`, hbcoop/hbq slot block, host rev part). The numbers below were measured with the removed S1/S2a code; see docs/MERGE_DEVEL_METHODS_2026-11-24.md.

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080 shared with another job at 0-100 % load, machine load 3-8), not human
production tested. Worktree `feature/gpu-box-md` on d56ea24e; scripts, logs and raw tables in the session scratchpad
`gpu_box/` (`vircmp.py`, `fdvir.py`, `nptcmp.py`, `s2md.py`, `stepphase.py`, `mdtime.py`, `stufe_0.md` ... `BERICHT.md`).

- **Where the step goes (S0, gfnff hybrid, 432/864 H2O, median of n = 3, ms)**: 1296 atoms, 4 threads: step 26.1 = host
  EEQ 21.1 (pcg 6 iterations: set-up 7.3, 7 operator calls 11.7, reciprocal part 88 % of their CPU time) + host Ewald
  2.4 + device < 0.6; 16 threads 11.2 (EEQ 9.3); 2592 atoms 68.5 / 32.9 (EEQ 56.3 / 27.5). Classical Ewald (k list,
  per-axis phase table), no FFT; ~5800 half-space k vectors at L = 43.9 Bohr.
- **Atomic virial on the device (S1)**: VIRIAL instantiations of the local-term kernels (dispersion, both repulsions,
  bonds, angles, torsions, inversions, sTors, BATM, XB, HB, CN and HB-alpha chain rules; `GfnffVirAcc`: frame position x
  gradient row per contribution, fixed point as the energies, 12 groups x 9 slots after the energy slots), C8 part of
  the D4 tail for `pressure_lrc`; the host adds the Ewald pair virial at fixed charges (`evaluateEwaldCoulomb(...,
  virial_out)`), the tail (E_tail I and V-LRC) and, for revgfnff, the host-term virial; stored with
  `FFWorkspace::setHybridVirial`, so SimpleMD reads it as on the CPU. A cell change (`GFNFF::updateCell`, freeze of the
  radii) refreshes the device state (D4 tail volume and radius, CN pair list, graphs; host list requests then cleared).
  The barostat refusal with `-gpu` now applies only without a periodic energy. Plugin ABI 9.
- **Acceptance S1**: virial GPU = CPU on 10 cells x {gfnff, revgfnff} x {1, 4 threads}: max|dXi|/max|Xi| <= 1.2e-11,
  trace <= 4.0e-11 (40/40), single terms <= 1.1e-10 Eh; FD of the GPU surface under iso/xx/yy/zz strains (Richardson h
  1e-4) on three clusters across the cell corner (10 H2O, F-I...pyridine with XB, Na+(H2O)6), gfnff and revgfnff: <=
  3.3e-8 relative except one 2.8e-5 Eh component at 1.7e-6 (4.7e-11 Eh, the GPU energy noise; CPU 6.9e-8); on the dense
  boxes FD is dominated by D4 pairs crossing the sharp radius on CPU and GPU alike (as in `pbc_virial`); CPU path bitwise
  0/90 against HEAD; NPT 200 steps CPU vs GPU (Berendsen n = 3, C-rescale n = 3, revgfnff n = 3 + 1, NVT with P n = 1):
  printed Epot, P, V identical in all rows; ctest pbc_virial, pbc_virial_lrc, pbc_npt_cell_update, revgfnff_pbc,
  gfnff_gpu_pbc_*, gfnff_hb_qassist_cell, gfnff_ion_q2, pbc_gpu_guard, gpu_plugin_abi(_cli) 12/12 (idealgas not built).
  Time per step 1296 atoms, 4 threads, n = 3: NPT CPU 49.6 / GPU 35.1 ms (gfnff), 60.6 / 50.1 ms (revgfnff); GPU NVT
  without pressure 29.1 / 40.6 ms.
- **Reciprocal Ewald on the device (S2a, opt-in `-gfnff.gpu_ewald_recip true`)**: the reciprocal potentials of every
  operator call of the host matrix-free pcg (hook `EEQSolver::setReciprocalPotentialHook`, started before the host
  real-space gather and fetched after it) and the reciprocal energy/gradient/virial of the pair term
  (`FFWorkspace::setEwaldReciprocalHook`) come from `k_ewald_*` (same k list and weights, fixed summation order); the
  host keeps pair list, erfc kernel, real-space gather, pcg, block preconditioner and tolerance. Charges GPU vs CPU <=
  6.4e-14 e over 20 MD steps, pcg iterations equal in all 151 calls (w432, w864 x gfnff/revgfnff), virial after 10 steps
  <= 5.6e-11 relative (24 cases), NPT 200 steps identical in the printed digits (n = 5), CPU path bitwise 0/90.
- **Time per MD step (ms, slope 50 -> 250 steps, n = 3)**:

| box | threads | CPU | GPU hybrid | GPU + gpu_ewald_recip |
|---|---:|---:|---:|---:|
| 432 H2O gfnff | 4 | 43.5 | 29.3 | 24.4 |
| 432 H2O gfnff | 16 | 22.1 | 16.2 | 18.8 |
| 864 H2O gfnff | 4 | 104.0 | 75.9 | 59.3 |
| 864 H2O gfnff | 16 | 55.5 | 39.5 | 46.3 |
| 432 H2O revgfnff | 4 | 50.9 | 41.5 | 37.7 |

  The device reciprocal sum costs ~0.66 ms per operator call at 1296 atoms: FP64-bound (RTX 5080 FP64 = 1/64 FP32) on a
  shared card. It pays against 4 host threads (1.20-1.28x) and loses against 16 (0.85x), where the host reciprocal pass
  takes ~0.4 ms per call; hence opt-in. The predecessor's 5-10x needs the rest of the periodic EEQ on the device (pair
  list, erfc kernel, real-space gather, pcg; plan in the session `plan.md`, not built), and stays FP64-bound in the
  reciprocal part on this card.
- **Permutation and density probe (S3)**: reversed atom order, 4 cells x 2 methods: GPU = CPU on the permuted cells
  (16/16 <= 5.4e-12); the trace moves with the order only where the energy does on the CPU as well (caffeine box 3e-4 Eh,
  Known Issue #34; Na+ box under gfnff `reference`: charge on the fragment of atom 1). revgfnff 432 H2O, Berendsen NPT
  5 ps from the packing (rho0 1.033), CPU and GPU with the same seed, n = 2: mean density over 2.5-5 ps CPU 1.0238 /
  1.0246, GPU 1.0209 / 1.0326 g/cm3; differences 0.003 / 0.008, below the CPU seed spread 0.015 (Liquid water section of
  REV_GFNFF_ROADMAP.md) - consistent, no density statement (not equilibrated, n = 2). Step 54 vs 64.6 ms (arms side by side).
- Not tested: ROCm/Vulkan (not built), multi-GPU, sTors and ATM under the virial (no system / refused), mixed precision
  (no device virial, refused at the first pressure read), MD longer than 5 ps on the GPU with a barostat, an unshared GPU,
  FP64-strong GPUs.

## 9. M2: the over-coordination energy E_over on the device (Nov 17, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080 shared with another user's GFN2 job, 29-100 % utilisation before the
timed runs, median 80 %), not human production tested. Worktree on revgfnff 9d5c85eb; reference = a CUDA build of
9d5c85eb (sm_120, same flags). Scripts in the session scratchpad (`parity.py`, `bitwise.py`, `fd.py`, `virial.sh`,
`mdtime.py`, `stepphase.sh`).

- **Kernels** (`cuda/gfnff_kernels.cu`, `k_rev_over_sum`, `k_rev_over_weights`, `k_rev_over_atoms`, `k_rev_over_grad<VIRIAL>`):
  statement for statement `FFWorkspace::calcOverCoordination` - bond-order sums over the blend pairs of both device
  repulsion lists (b2 switch, `bo_mult` as a new `RepulsionSoA` column), the per-atom softplus, the pair gradient and
  virial (group `VG_OVER`, energy slot `E_OVER`); with `rev_over_partner_weight` also g_j and A_m. Per-atom sums are
  fixed-point (2^-52), so the result is order-independent; far pairs (x < -30) are skipped as on the host. No CN enters,
  so nothing crosses the dE/dCN seam. Launched on stream A after the repulsion kernels (phase 1, overlaps the host part).
- **Valence** val_i (Val_Z + share cap, `FFWorkspace::overCoordinationValence`, moved unchanged out of
  `calcOverCoordination`) is computed on the host before every phase-1 launch and uploaded only when it changed.
- **Switch**: PARAM `rev_gpu_over` (default true; needs `rev_gpu_repulsion`); the host workspace skips
  `calcOverCoordination` (`setHostSkipOverCoordination`). false = the M3 hybrid, bitwise. CUDA only (`has_rev_hybrid`).
  Plugin ABI 10 (FFWorkspace layout).
- **Acceptance** (n = number of structures):
  - CPU = GPU, `-sp -dump_gradient`, 19 structures of 4-1296 atoms (14 library structures, a 432-H2O lattice box with and
    without a 23.4 A cell, and compressed trisaccharide x0.80, caffeine x0.75, urea/water x0.85 where E_over is 0.13-8.8
    Eh): |dE| <= 1.0e-11 Eh, |dg| <= 1.6e-12 Eh/A at 1 and 4 threads and with `rev_over_partner_weight true`; except
    Na2Cl2 isolated ions (1.1e-10 / 1.7e-9, E_over = 0 there), identical on the reference hybrid and with
    `rev_gpu_over false`, so not from this change. Device E_over announced, no fallback in every run (`-gpu_strict true`).
  - FD of the assembled GPU surface (Richardson, h 1e-3 A, 9 components each): compressed trisaccharide 9.3e-11,
    caffeine 7.6e-11 Eh/A (partner weight 8.4e-11 / 7.0e-11); urea/water x0.85 1.7e-7 and 432 H2O 5.8e-8 in one component
    each, the same component and value on the CPU (urea also with `rev_over_coord false`), a property of the surface.
  - Virial with a cell (`CURCUMA_GFNFF_VIRIAL_DUMP`, first MD step, CPU vs GPU, compressed urea/water in a 25 A cell and
    432 H2O, partner weight off/on, n = 4): max |dXi| <= 7.8e-12 Eh (relative <= 1.1e-12), E_over trace <= 2.9e-13; the
    device path ran (its bits differ from `rev_gpu_over false`).
  - Bitwise against 9d5c85eb: 0 of 114 md5 differ (19 structures x gfnff/revgfnff CPU 1 and 4 threads, gfnff GPU,
    revgfnff hybrid with `rev_gpu_over false`).
  - ctest `-L "gfnff|rev|gpu"` (438 tests, CLI tests with `CURCUMA` set): the same failures as the reference build
    (hbond_energies_cuda, gfnff_gpu_charge_groups, cli_gfnff_06_eeq_solver_control, cli_simplemd_18, cli_confsearch_05;
    2 skipped); new `cli_gfnff_gpu_08_revgfnff_gpu_over` passes and fails with the reference binary.
- **Time** (4 threads, -md CSVR 300 K, dt 0.5 fs, slope 50 -> 250 steps, median of n = 3 (min-max), ms; arms interleaved):

| structure | N | revgfnff CPU | hybrid M3 (9d5c85eb) | hybrid M2 | host part M3 -> M2 (STEPPHASE host_calc, n = 3) |
|---|---:|---:|---:|---:|---:|
| urea/water | 197 | 2.20 (1.92-2.37) | 8.00 (5.41-8.54) | 5.62 (4.18-7.26) | 0.59 -> 0.34 |
| polystyrene20 | 325 | 3.23 (2.91-3.34) | 5.53 (5.40-5.69) | 5.07 (4.77-5.49) | 0.68 -> 0.41 |
| 432 H2O, no cell | 1296 | 18.8 (18.6-19.1) | 15.8 (13.4-16.3) | 12.9 (11.8-13.3) | 3.37 -> 1.66 |

  The host part falls by 1.7 ms at 1296 atoms (the E_over share of section 6); the step by ~2.9 ms, inside the spread of
  the shared GPU at 197/325 atoms (ranges overlap, no statement there). Below ~1000 atoms the hybrid stays slower than
  the CPU, as before.
- Not tested: ROCm/Vulkan (not built), multi-GPU, react mode (fallback), MD longer than 125 fs, an unshared GPU.
## 9. M4: hb_coop_term and hb_qassist on the device (Nov 17, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080 shared with another user's GFN2 job, GPU load median 71-76 %), not
human production tested. Worktree on revgfnff 9d5c85eb; scripts, logs and raw tables in the session scratchpad `m4/`
(`m4verify.py`, `vircmp.py`, `fdv.py`, `mdtime.py`, `stepphase.py`, `s1_*`/`s3_*`).

- **What moved**: `hb_coop_term` (component hbcoop, incl. `hb_coop_k_dd_q`) and `hb_qassist` (hbq), energy, gradient
  and virial; PARAM `rev_gpu_hb` (default true; false = the M3 hybrid). Both read geometry and per-triple constants of
  the host H-bond list only (raw topology charges, no CN, no EEQ charge), so no dE/dq or dE/dCN crosses the seam.
- **Kernels** (`cuda/gfnff_kernels.cu`): `k_rev_hb_triples` per donor-bonded candidate (r filter of the CPU builders,
  bond factor F = w exp(-beta dr), linearity L and their derivatives; the whole hbq term), `k_rev_hbcoop_pairs` per
  candidate with F != 0 (walks the seq/dd/aa partners through CSR lists by donor and acceptor, sums dE/dF and dE/dL,
  writes its own rows once; angle factor rows per pair; each pair energy counted by one member). Fixed-point sums, own
  slot block (energies + 2 x 9 virial slots).
- **Host side**: `FFWorkspace::exportRevHBCandidates` (statements of `buildHBCoopPairs`/`buildHBQAssistTriples` without
  the geometry filter) is uploaded whenever `hbListVersion()` changes (packed pinned blocks, 25 % capacity headroom);
  the host workspace skips both lists and kernels (`setHostSkipHBTerms`). The host H-bond detection stays (the X-H
  H-bond CN of the bond term needs it). `hb_cooperativity != 0` keeps its counted CPU fallback (`method_factory.cpp`).
  Plugin ABI 10 (FFWorkspace members).
- **Acceptance** (final binary, n = 1 run per case):
  - CPU = GPU `-sp -dump_gradient`, 16 structures of 13-1296 atoms (WATER27 H2O6/H2O20/OH-(H2O)6/H3O+(H2O)6, SCONF,
    sugar, trisaccharide, CHB6, Na+(H2O)6, Ca2+, caffeine, aaa-bglc, urea/water 197, pep20, polystyrene20, 432 H2O),
    q -1..+2: |dE| <= 6.4e-12 Eh (1 thread) / 7.1e-12 (4), |dg| <= 1.05e-13 Eh/A; hbcoop non-zero on 13, hbq on 2 of
    16, both equal to the 10 printed decimals. With a cell (`gpu_periodic`, 432 H2O, Cl-/Na+ in 127 H2O, glucoside box,
    382-1296 atoms, 4 threads): <= 7.5e-12 Eh, <= 8.2e-14 Eh/A.
  - Virial with a cell (5 boxes x 1 and 4 threads, MD step 0): max|dXi|/max|Xi| <= 8.7e-12, hbcoop/hbq traces equal.
  - FD of the assembled GPU gradient (Richardson, h 1e-3 A, 6 clusters x 9 components): 4 of 6 <= 4e-11 Eh/A,
    OH-(H2O)6 6.5e-8 and H2O20 1.7e-8, identical on the CPU and with both terms off, 1.9e-8 / 4.7e-9 at h 5e-4
    (truncation of the surface, not the new terms).
  - Bitwise against 9d5c85eb: 0 of 96 (16 structures x gfnff CPU 1/4 threads, revgfnff CPU 1/4, gfnff GPU, M3 hybrid
    against `rev_gpu_hb false`).
- **Time per MD step** (4 threads, slope 50 -> 250 steps, CSVR 300 K, dt 0.5 fs, median of n = 3 (min-max), ms; GPU
  shared):

| structure | N | revgfnff CPU | hybrid M3 (9d5c85eb) | hybrid M4 | M4 vs M3 |
|---|---:|---:|---:|---:|---:|
| urea/water | 197 | 1.80 (1.76-2.03) | 5.93 (5.79-6.10) | 5.98 (5.84-6.39) | none (noise) |
| polystyrene20 | 325 | 2.50 (2.39-2.50) | 6.09 (5.44-6.17) | 5.84 (5.56-5.89) | -0.25 (noise range) |
| 432 H2O, no cell | 1296 | 18.24 (18.20-18.81) | 14.27 (13.65-14.28) | 13.32 (12.21-13.37) | -0.95 ms (1.07x) |

- Calculator phases (STEPPHASE, calls 21-250, median of n = 3): 1296 atoms host part 3.79 -> 2.77 ms, call 6.90 ->
  5.26 ms; 197/325 atoms within 0.15 ms. A list refresh (every 10 steps here) costs export ~1.0 ms + upload 0.25 ms at
  1296 atoms (46k candidates); before the packed upload a first version lost 0.36 ms per step at 197 atoms (n = 5).
- Not done / not tested: ROCm/Vulkan (counted fallback as before), multi-GPU, the host H-bond detection and the X-H
  H-bond CN (still host), the serial export loop, MD longer than 125 fs with the device terms, an unshared GPU.

## 10. Parity matrix of the revgfnff switches on CUDA; C14, SOFT, CSR in the hybrid (Nov 29, 2026)

🤖 AI-generated, ⚙️ machine-tested (CUDA, RTX 5080, one device), not human production tested. Branch `agent/gpu-parity`
on 6567e579; reference = a CUDA build of 6567e579 (same flags, sm_120). Scripts in the session scratchpad `par/`
(`parity.py`, `analyze.py`, `combined.py`, `bitwise.py`, `fd.py`, `mdcmp.py`, structure lists `structs.txt`, `ext.txt`,
`ext2.txt`). Switch list: [REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md](REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md) sections 3 and 5.

- **Method**: per structure one `-sp -batch -batch_reuse_topology` run with two frames, frame 0 = input, frame 1 =
  displaced by +-0.02 A. Trap found on the way: in frame 0 (and in every plain `-sp`) the GPU wrapper reuses the host
  set-up charges ("geometry unchanged"), so a single point never runs the device EEQ; frame 1 does. CPU, `-gpu cuda
  -gpu_strict false` and `-gpu_strict true`, 1 thread, `-method revgfnff` (`G_` rows: `-method gfnff`). n = 44 structures
  (19 neutral incl. sugars, PEO, peptide 309, polystyrene 325, urea/water 197, Mn and Pt7 complexes; 25 charged incl. SN2
  frames, AHB21, CHB6 Li+, WATER27 H3O+/OH-, IL16 pairs) for every row; C14/SOFT/CSR rows also on 37 + 17 more
  (sugar frames, PArel sugar cations, BUT14DIOL, BH76 anion complexes, Cl- + CH3Cl frames, 7 constructed ion + sugar
  complexes): n = 98. "acts" = the switch changes the CPU energy (> 1e-10 Eh) or gradient (> 1e-9 Eh/A) against the
  same command without it; a row with 0 there shows nothing about the GPU.
- **Paths**: (a) device kernel, (b) host part of the hybrid (the CPU `FFWorkspace` code), (c) counted CPU fallback,
  (d) silently ignored. CPU-GPU differences are over both frames, structures with a counted fallback excluded.

| switch (arm) | path | acts (charged) / n | max abs dE, dG CPU-GPU (Eh, Eh/A) | fallback counted |
|---|---|---:|---|---|
| default revgfnff (B0) | hybrid | - / 98 | 3.6e-13, 3.8e-13 | 4/98: frag ensemble with 2-3 variants (as without switches) |
| WELL (`rev_well_form strength` + ionic 8 + ring 7) | (b) bonded terms | 39 (19) / 44 | 3.6e-13, 3.8e-13 | as B0 |
| K2 (`rev_share_halogen_donor`, `rev_over_exclude_halogen_pairs`) | (b) share; exclusion = `bo_mult` 0 of the host lists, read by (a) E_over | 2 (0) / 44 | 1.6e-14, 4.0e-14 | as B0 |
| PT (`rev_share_h_first`, `rev_share_halonium_rule`, `rev_x_bridge_share`) | (b) share, val_i uploaded to (a) | 5 (2) / 44 | 1.5e-13, 2.7e-13 | as B0 |
| B1s bundle (WELL + K2 + PT + SOFT) | (a)+(b) | 93 (58) / 98 | 3.6e-13, 3.8e-13; before: 1.4e-1, 6.0e-1 | as B0 |
| SOFT `rev_frag_soft_charge` (scope charged) | before: **(d)**; now (b) host EEQ route | 19 (19) / 98 | 1.8e-14, 1.7e-13; before: 1.4e-1 Eh (sn2_5), 6.0e-1 Eh/A, no fallback | as B0 |
| SOFT, `_scope all _pairs all` | as above | 38 (29) / 98 | 2.5e-13, 2.6e-13; before 1.4e-1, 6.0e-1 | as B0 |
| C14 `coulomb_14_oo_scale 0.9`, revgfnff | before (c) MethodFactory (61/61); now (b) host EEQ route + pair correction | 27 (11) / 98 | 3.6e-13, 1.0e-13 | as B0 |
| C14, plain gfnff | as above | 27 (11) / 98 | 4.1e-13, 9.4e-14 | as B0 |
| CSR `rev_charge_state_ref` (+ `_values` override) | before (c) on charged (40/61); now (b) host offset | 52 (52) / 98; with override 55 (55) | 2.3e-13, 3.8e-13 | as B0 |
| C14 + SOFT + CSR | (b) | 72 (56) / 98 | 3.6e-13, 3.8e-13 | as B0 |
| PW `rev_over_partner_weight` | (a) E_over kernel | 19 (11) / 44 | 3.7e-13, 3.8e-13 | as B0 |
| TM `rev_tm_x_depth 46.5` | (b) bond term | 1 (0) / 44 | 2.9e-14, 3.1e-14 | as B0 |
| LG `rev_linear_guard` | (b) torsion/inversion (host since M1) | 0 / 44 | - (no near-linear dihedral in the set; code read only) | as B0 |
| `hb_qassist off`, `hb_qassist_bounded`, `hb_qassist_kcap 0`, `hb_coop_term off`, `hb_coop_k_dd_q 0` | (a) M4 kernels; kcap in the host export `exportRevHBCandidates` | 6 / 3 / 0 / 14 / 2 of 44 | <= 3.6e-13, 3.8e-13 | as B0 |
| `rev_metal_form_guard`, `rev_window_c2`, `react_frag_charge_ensemble` + `_proton_assign` | react only: no effect in constant topology (0/44 on the CPU) | 0 / 44 | - | react = (c) |
| `topology_mode react` | (c) | 0 / 44 (no reaction at frame 1) | - | 44/44, strict exit 3 |
| `cn_zero_guard false` (preset true) | (a) `k_coulomb_postprocess` | 0 / 44 | - | as B0 |
| `inversion_role_rule reference` (preset orbit) | (b) host topology, bonded terms | 17 (5) / 44 | 3.6e-13, 2.5e-13 | as B0 |
| `charge_groups auto` / `ionpairs` | (a) device EEQ constraint rows | 3 (3) / 4 (2) of 44 | 2.1e-13 / 3.1e-14, 2.6e-13 | as B0 |
| `frag_charge_model reference` | (a) | 11 (11) / 44 | 1.4e-13, 1.3e-13 | 0/44 |
| `charge_source file` (external charges) | (c) MethodFactory | 43 / 44 (uniform test charges q/N) | - | 44/44, strict exit 3 |

- **The one (d) case**: `rev_frag_soft_charge` acts in `GFNFF::prepareCNAndEEQ` (dense KKT with the contact Laplacian)
  and in `calculationSingle` (transfer energy, explicit gradient); the GPU wrapper calls neither and the device EEQ has
  the integer constraint. No other switch of the list was found ignored, but LG, kcap, `cn_zero_guard` and the
  react-only switches do not act on any of the 44 structures, so for them the statement rests on reading the code.
- **Change (CUDA)**: `GFNFFGpuMethodImpl` decides after the host set-up: C14 with listed pairs (`FFWorkspace::coulombPairScaleActive`)
  or SOFT that can act (`GFNFF::fragSoftMayAct`: charged or scope all, >= 2 constraint groups, no cell, not react) take
  the host EEQ route of the periodic hybrid (`eeqCpuFragmentRoute`, the CPU solver with the scaled pairs / soft
  Laplacian at the device CN, placed before the "charges current" shortcut); the host adds (s - 1) times the Coulomb
  pair kernel of the listed pairs (`FFWorkspace::evaluateCoulombPairScaleCorrection`, statements of the implicit CPU
  loop), the soft transfer energy and gradient (`fragSoftTransferEnergy/Gradient`) and the CSR offset
  (`GFNFF::chargeStateRefHybridOffset`, topology constant, no gradient). Why not a device change: C14 also scales the
  Phase-2 matrix (15 build sites in `eeq_solver_gpu.cu`, FP32 copies, multi-GPU column blocks), and a pure host energy
  correction at the unscaled charges is not exact; the host route is exact and costs a host EEQ per call (dense below
  `eeq_ppcg_min_atoms`). Without these switches nothing changes (bitwise below). ROCm (`has_rev_hybrid` false), a
  periodic cell and a missing host workspace: counted CPU fallback naming the switch. `coulomb_14_oo_scale` left the
  MethodFactory CPU-only list. Plugin ABI 30 (an older plugin would compute C14 unscaled and SOFT integer-constrained
  without a message).
- **Acceptance**:
  - CPU = GPU: table above, all <= 4.1e-13 Eh and 3.8e-13 Eh/A (gate 1e-10 / 1e-9); `-gpu_strict true` exits only for
    the 4 frag-ensemble structures (every arm, also without switches), react and external charges.
  - FD of the assembled surface (Richardson, h 1e-3 A, 3 atoms x 3 components, `-gpu_strict true`): BH76 fch3clts SOFT,
    SN2 frame SOFT + CSR, methyl glucoside C14, glucoside + Cl- C14 + SOFT + CSR, trisaccharide C14, aaa-bglc + Na+
    C14 + SOFT (all) + CSR: GPU <= 5.6e-11 Eh/A, CPU <= 2.4e-11 (n = 6 structures).
  - Bitwise against the 6567e579 build (md5 of the batch output, energies, gradients and charges at full precision,
    n = 1 run each): CPU path 0/1188 (27 arms x 44); GPU path for every arm without C14/SOFT/CSR 0/924 (21 x 44).
  - NVE MD 1 ps (2000 steps, dt 0.5 fs, seed 42, 1 thread, `-gpu_strict true`, 2001 GPU calls each): aaa-bglc
    (117 atoms) default and B1s + C14 + CSR, aaa-bglc + Na+ (118 atoms, +1) default and C14 + SOFT (all) + CSR: Epot
    (41 rows, 6 printed decimals) and 42 trajectory frames (6 decimals) identical CPU vs GPU in all 4 pairs.
  - ctest `-R 'gpu|cuda'` (338 tests, `-j1`, `CURCUMA` set): 334 pass, 2 skip, 2 fail: `gfnff_gpu_charge_groups` ("device EEQ
    path reported (no solver line)", 4 cases) and `eeq_sytrf_cuda` ("CUDA MD runs the device sytrf path", 3 cases), both report-line
    checks, the failures the operator listed as pre-existing; `cli_gfnff_06_eeq_solver_control` fails at the same report line
    ("GPU MD: lu/ldlt/sytrf runs on the device"). The compiled tests take the build's binary, so they were not re-run with the
    reference build. New `cli_gfnff_gpu_09_revgfnff_gpu_charge_terms` passes and fails with the 6567e579 binary (C14 and
    SOFT + CSR exit 3 under `-gpu_strict`, both parity gates missed). Plugin ABI 30: the new executable refuses the ABI-29
    plugin (counted fallback, strict exit 3). `scripts/gpu_parity_check.py`: the 2 unexplained traits of the merge
    (`has_cn_cutoff`, `has_rev_hybrid`), unchanged.
  - ctest `-L 'gfnff|rev|react' -E 'gpu|cuda'` (176): 171 pass, 5 fail, all five in the pre-existing list of
    MERGE_DEVEL_METHODS_2026-11-24.md (structinv formic acid TS, `eeq_sytrf_cpu`, `cli_gfnff_06`, `cli_simplemd_18`,
    `cli_confsearch_05`); the CPU path is bitwise unchanged (above).
- **Not checked**: react mode on the GPU (counted fallback, unchanged), CSR/SOFT/C14 with a cell (fallback; C14 and
  SOFT are refused or inactive with a cell on the CPU too), the frag-ensemble blend with several variants (fallback),
  multi-GPU, ROCm and Vulkan (not built; the shared header compiles the fallback branch there, untested), Windows,
  SOFT on systems > 200 atoms (host dense LU per call; time not measured), MD longer than 1 ps, an MD in which a SOFT
  contact opens or closes (the transfer gradient was FD-checked only at fixed contact state).
