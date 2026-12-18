# Handoff: porting the Dec 17, 2026 periodic GFN-FF work to ROCm

Written on the CUDA machine (RTX 5090). Nothing below was compiled or run with ROCm. Claude Generated.

## Order

1. Compile the branch `feature/gfnff-large-systems` with ROCm. Commit `920f8306` converted the environment variables in the ROCm sources textually, without compiling them.
2. Without new flags: compare periodic energies and forces (`-sp ... -gpu rocm -gfnff.gpu_periodic true -dump_gradient f.json`) with `-gpu none` on the same build.
3. PME. CUDA side: commit `b62c5f7b`, flags and interface: `e52a747a` (`EwaldDeviceOps::configurePme`), usage and accuracy: [GFNFF_PME.md](GFNFF_PME.md). Ported Dec 17, 2026 (section below); hipFFT/rocFFT are not installed here, so the plugin has its own FFT.
4. List builds and memory: compact D4 list and row kernel (`b62c5f7b`), its virial and a 32-bit grid-stride overflow fix for more than 2^30 pairs (`cf0d1d5c`, check the ROCm virial kernel for the same counter), CN cell list (`d8a5547f`), parallel HB pair fill (`3bc3e979`), repulsion cell list (the commit that adds this file). Check per item whether ROCm has the old path at all.
5. `gpu_d4_fp32` last, and only if it pays on the AMD card.

The D4 skin for a user cutoff is host code and needs no port. Check on ROCm whether a D4 list rebuild uploads the host Gaussian weights with `static_cn` on: on CUDA that unfroze C6 (fixed Dec 17, 2026).

## Checks

- List builds (CN, repulsion): MD energies in `.md.csv` must be identical to the all-pairs build at fixed-point accumulation (CUDA switches `-gfnff.dev_cn_cells 0`, `-gfnff.dev_rep_cells 0`). Cell lists need at least 3 cells per edge, so use a box of 24000 atoms or more, otherwise the old path runs and the test passes without testing anything.
- PME against direct Ewald on CUDA, non-cubic and charged water boxes: largest force deviation 2.7e-7 to 5.0e-7 at default spacing, 4.7e-10 to 1.6e-9 with a fine grid. Charged cells on the GPU need `-gfnff.frag_charge_model reference`.
- MD reference on CUDA: 24000 atoms NPT densities and O-O g(r) are in [GFNFF_PME.md](GFNFF_PME.md).

## Traps

- `.trj.xyz` comment lines contain the git hash: compare coordinates or `.md.csv`, not file checksums.
- ctest runs copies of the test scripts made by cmake: re-run `cmake .` after editing a test script.
- Delete `<input>.topo.json` or use a fresh directory per run.
- The full ctest was not completed on this state; about 20 failures were seen in the first 60 % of an aborted run and have not been examined.

## ROCm state of item 4 and of the static_cn check (Dec 17, 2026)

Run on one RX 9060 XT (gfx1200), fixed-point accumulation (default), constructed water boxes with an orthorhombic cell
(`unitcell` in the XYZ comment line). Claude Generated.

| Item | ROCm |
|---|---|
| CN cell list (`d8a5547f`) | ported: `k_generate_cn_pairs_cells` in `FFWorkspaceHip::generateCNPairListOnGPU`, `-gfnff.dev_cn_cells 0` = all-pairs search |
| Parallel HB pair fill (`3bc3e979`) | ported: `FFWorkspaceHip::updateHBAlphaPairs`, same order and values (threads from `-threads`, from 200000 pairs on) |
| Repulsion cell list (`09930654`) | ported: `k_rep_rows_count_cells`, `k_rep_rows_fill_cells`, row sort, `k_rep_rows_from_csr`; list and gather CSR equal to `k_rep_rows_*_pbc`; `-gfnff.dev_rep_cells 0` = row kernels |
| D4 skin for a user cutoff | host code; the ROCm wrapper passes build and evaluation radius (`has_periodic_local_terms`), not run with a user cutoff |
| static_cn at a D4 rebuild (`2c613e7f`) | same defect on ROCm, fixed the same way (no upload of the host weights with frozen CN) |
| Compact D4 list with frozen CN | not enabled: with frozen CN no weight refresh runs, a rebuild leaves the u/v sums stale and the compact kernels refuse them; the compact list is also off with a cell on ROCm |

ROCm has no sort library: the cell list is a counting sort (`buildPairCellListHip`); the order inside a cell is
arbitrary, the CN list is order-free (atomic slots in both paths, fixed-point sums), the repulsion rows are sorted.

Checks: 24000 atoms (62 A box, cells 11^3 CN, 5^3 repulsion) and 12288 atoms (9^3, 4^3): `-sp -dump_gradient` md5 and
200 fs MD (`.md.csv` columns 1-14, trajectory coordinates, `.diag.jsonl` md5, 20 and 19 repulsion rebuilds) identical
to the plugin before the change and to `-gfnff.dev_cn_cells 0 -gfnff.dev_rep_cells 0`; non-periodic w1k and caffeine
unchanged. static_cn: an NPT run of 3000 atoms changes from the first cell update on (3.4e-3 Eh at step 10), as
expected; whether the frozen values are the right ones was not checked independently (see open points).

Times, 24000 atoms, 100 fs MD, n = 3 per path: CN list build 187.4 -> 12.9 ms, repulsion build 57.8 -> 30.4 ms
(medians of the 8 and 9 builds per run), mean step 663.5 -> 650.3 ms. Boxes of 31944 atoms and more did not fit on the
16 GiB card (out of memory at the workspace set-up, before any list build).

Open points:
- With `-gfnff.static_cn true` CPU and ROCm differ from the first MD step on (3000 atoms, -342.966484 vs -342.954902 Eh),
  without it they agree to 1e-6 Eh over 40 NPT steps; not examined.
- The all-pairs CN kernels (no cell, or fewer than 3 cells per edge) still compute N(N-1)/2 in `int`: wrong above
  46341 atoms (CUDA has the 64-bit form since GA3).

## ROCm state of item 3, PME (Dec 17, 2026)

Claude Generated. Ported: `GfnffEwaldHip::configurePme` and the PME branch of `prepare`/`potentials`/`evaluate` in
`rocm/ewald_hip.hip` (weights, fixed-point spread, influence function, gather as on CUDA; own FP64 FFT; energy and
virial summed per block). No plugin ABI change: the virtual `EwaldDeviceOps::configurePme` exists since ABI 45 and
`GfnffEwaldHip` is internal to the plugin. Measurements, limits and what was not tested: [GFNFF_PME.md](GFNFF_PME.md),
section ROCm. ctests `gfnff_rocm_pme`, `gfnff_rocm_pbc_virial_pme`.

Open points found on the way (not changed here): with up to `eeq_ewald_dense_max_atoms` atoms the EEQ charges come
from the dense direct-Ewald matrix while the energy is PME (all backends, see GFNFF_PME.md). The ROCm device Ewald pair
list has the CUDA cell list since Dec 17, 2026 (`-gfnff.dev_ewald_cells 0` = all-pairs, bitwise the same results on
three water boxes with and without PME); the candidate search itself takes 10-14 ms at 24000 atoms, not the 123 ms quoted
here before (GFNFF_PME.md, ROCm).

## ROCm state of item 5, `gpu_d4_fp32` (Dec 18, 2026)

Not ported. On the RX 9060 XT the D4 energy/force kernels take 12.3 to 13.5 ms of a 217 ms MD step at 24000 atoms (water box, `-verbosity 3`, 3 steps, n = 1). The step is bound by the EEQ solve (168 ms, 77.5 % of the call), and D4 is charge independent, so it runs under the EEQ time. An FP32 D4 kernel would save at most the 13 ms of kernel time, none of it on the critical path, and would add a class C change. Revisit if the EEQ phase gets faster than the rest of the step.
