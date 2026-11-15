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

- E_over and the repulsion blend still run on the host (M2/M3 above); the gain of M1 is bounded by them.
- ROCm/Vulkan: counted fallback (the HIP workspace has no `setBondedOnDevice`); the periodic cell and react mode too.
- The host part runs with the `-threads` pool like the CPU path; the device kernels of this step overlap it only partly
  (the host part starts after the EEQ charges exist, because the cation induction term reads them).
- `-print_frequency`/`-dump_frequency` below 1 fs end `-md` with SIGFPE (exit 136) on the 3f5ea7b6 build as well, gfnff
  and revgfnff, CPU; not caused by the hybrid, not fixed here.
- Not tested: MD longer than 1 ps, `-opt`, multi-GPU split, charged systems with the ensemble charge model on the GPU
  (parallel work package), systems with halogen bonds under the hybrid, `hb_cooperativity != 0` (still CPU-only).
