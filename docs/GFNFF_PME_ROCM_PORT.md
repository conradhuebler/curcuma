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
| H-bond detection cell lists (`b62c5f7b`) | ported Dec 20, 2026: `k_hb_ab_rows_cells` (AB pairs) and `k_hb_hnb_cells` (hydrogens near each AB atom) over cell lists of their own (`buildHbCellsHip`, `HipHBDetectDev::cl_*`, `k_pcell_count` takes an optional atom list); `-gfnff.dev_hb_cells 0` = all-pairs kernels. 5184-atom water box, 40 steps: `.md.csv` columns time to T identical, AB pairs (69120) and hydrogen-neighbour entries identical at all 41 detections. 17496 atoms, 11 detections: AB search 9.3 -> 3.0 ms, hydrogen neighbours 16.9 -> 9.1 ms, whole detection unchanged within 1.4 ms (n = 1 run per mode, one RX 9060 XT). Test: `gfnff_rocm_cell_lists` now also switches `dev_hb_cells` |
| D4 skin for a user cutoff | host code; the ROCm wrapper passes build and evaluation radius (`has_periodic_local_terms`), not run with a user cutoff |
| static_cn at a D4 rebuild (`2c613e7f`) | same defect on ROCm, fixed the same way (no upload of the host weights with frozen CN) |
| Compact D4 list with frozen CN and with a cell | on since Dec 20, 2026 (section "Frozen surface, static_charges, compact D4 list") |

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

Both open points of this section (static_cn CPU against ROCm, 32-bit triangular index) are resolved in the checklist
of Dec 18, 2026 below.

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

## ROCm parity checklist (Dec 18, 2026)

Claude Generated. One RX 9060 XT (gfx1200), fixed-point accumulation; 🤖 AI-generated, ⚙️ machine-tested only.

| Item | Finding | State |
|---|---|---|
| static_cn, CPU against ROCm | Not a ROCm defect. With frozen CN the GPU paths (CUDA and ROCm, since `a683f14a`) drop the CN chain rule (`k_cn_chainrule` skipped: the frozen-CN energy has no CN dependence), the CPU applies it with the dCN/dx of the capture geometry (`setCNDerivatives(m_last_cn, m_last_cnf, m_last_dcn)` in `GFNFF::prepareCNAndEEQ`). Energies agree; the forces differ from the second call on, so the trajectories split at the third call. | open, decision (TODO.md) |
| 32-bit triangular index | `dispPairFromTid`, `k_disp_pairs_count/build`, `k_generate_cn_pairs_count/write` and their launches (`getLaunchConfig64`) take 64-bit indices, as CUDA GA3 | ported |
| `disp_gen` at an ordered-rows D4 build | the bump sat after the early return of the ordered build, so split helper copies could stay stale; now at the entry of `generateDispersionPairListOnGPU`, as CUDA | ported, never run on two GPUs |
| Plugin ABI 36-43 | host class layouts (EEQSolver, GFNFF, FFWorkspace, GFNFFParameterSet) from the same headers in both plugins; both export ABI 45 and the same GFN-FF entry points | nothing to port |
| `eeq_extrapolation`, `eeq_fp32`, `eeq_matrix_free` on the GPU path | read only by the host EEQSolver; the device EEQ (CUDA and ROCm) ignored them without a message | warning, stop under `-gpu_strict` |
| `cuda_eeq_fp32`, `gpu_d4_fp32` on ROCm | ignored without a message | warning, stop under `-gpu_strict`; `gpu_d4_fp32` not ported (section above) |
| local-inverse radius on the GPU | `eeq_localinv_radius_bohr`/`_ext_bohr`/`_rebuild_bohr` reach the ROCm device build (`requestLocalInverseDeviceBuild`); no CUDA change since `e825de28` | nothing to port |
| Phase-1 EEQ per molecule (`eeq_p1_sparse 2`) | host code at the set-up, runs on the ROCm path unchanged | nothing to port |

static_cn evidence (constructed lattice water box, 3000 atoms, cell 31 A, thermostat default, 40 MD steps, n = 1): single
points identical CPU and ROCm (static mode acts from the second call on); MD energies equal at calls 1 and 2, split at
call 3; largest CPU-ROCm difference over the 41 rows 0.147 Eh. A CPU build that passes an empty dCN store under frozen
CN (diagnostic only, not kept) equals ROCm in every row of `.md.csv` (6 decimals). NVE drift over the same 40 steps from
the lattice start: CPU stale dCN 0.155 Eh, CPU without the chain rule 0.063 Eh, no static_cn 0.049 Eh. The CPU force is
therefore not the derivative of its own frozen-CN energy; which convention is wanted is open.

Index checks: host copy of the 64-bit map at every row start and end for N = 1000, 46340, 46341, 50000, 100000,
200000, 0 wrong (the former `int` N(N-1)/2 wraps to -897508648 at N = 50000). Not run on the device above 46341 atoms
(the card holds about 31000 atoms). Device: `-sp -dump_gradient` md5 of w1k, w4k (no cell) and a 3000-atom box
identical to the plugin before the change on the default path; on the arrival-order path (`-gfnff.dev_gpu_disp_sort 0
-gfnff.dev_cn_cells 0`) old and new differ by at most 4.2e-16 Eh/Bohr, the same as two runs of the old plugin (that path
is not bitwise run to run). Gates (w1k, caffeine SP and MD md5) unchanged; ROCm static_cn MD rows unchanged.
Not tested: the multi-GPU split with the `disp_gen` change (one GPU here), the CUDA compile of the shared warning code.

`static_cn` force convention (Dec 18, 2026): decided that CPU and GPU both use the force of the frozen energy, without the CN chain rule. The CPU now passes an empty dCN store when CN is frozen (`reuse_cn` in `gfnff_method.cpp`). Checked: 3000-atom water box, 40 MD steps, CPU and ROCm agree at print resolution (6 decimals) in Epot and Etot; NVE drift 0.063 Eh against 0.155 Eh before (n = 1). Test `gfnff_rocm_static_cn` (1536-atom box, 20 MD steps, CPU against ROCm, limit 1e-4 Eh; measured 0; with the old CPU behaviour 6.0e-2 Eh, so it fails there). Not done: a finite-difference test of the frozen surface.

## CUDA after the ROCm port, parity audit (Dec 19, 2026)

Claude Generated. RTX 5090, one machine, n = 1. Build of `c4592941` (CUDA only; ROCm not compiled here). MD Epot against `2c613e7f`: 24000 atoms (default, PME + FP32, `static_cn`, D4 cutoff 30) and 3000 atoms (6 cases) identical; SP gradient of a 3000-atom box 4e-16 Eh/Bohr, caffeine bitwise.

Audit by reading (CPU, CUDA, ROCm, range `79cafb9d..HEAD`; no run): no model difference found. Differences that are rounding only: far-field Coulomb threshold CPU g r >= 6.5, GPU 6.0; ROCm sums the PME energy in 512 blocks; the compact D4 list with frozen CN is on for CUDA, off for ROCm. By design on one side only: `gpu_d4_fp32`, `cuda_eeq_fp32` (CUDA), own FFT and `rocm_eeq_matfree` (ROCm). Gaps closed: `farfield_shortcut false` is honoured on the GPU path (Dec 19, 2026, later in the day: first a warning, then the switch itself; threshold unified to 6.5 afterwards, see the section below; CUDA bitwise unchanged by default, ROCm edit uncompiled); ctests `gfnff_gpu_pme`, `gfnff_gpu_pbc_virial_pme` (same limits as ROCm, measured on CUDA: A-B 3.6e-11 Eh, A-C 2.2e-8 Eh, D-C 1.3e-5 Eh), `gfnff_gpu_cell_lists` (17496 atoms, 40 MD steps, cell lists against all-pairs, identical; CN 10 and repulsion 4 cells per edge, Ewald 4 without PME, 3 with PME; no negative control run). Open (PME per instance since later on Dec 19, 2026): FD test of the frozen `static_cn` surface on CUDA and ROCm; ROCm HB pair search is all-pairs (CUDA has a cell search); CUDA PME against ROCm PME never compared directly; 64-bit indices above 46341 atoms never run on a device.

`farfield_shortcut` on the GPU (Dec 19, 2026): device constants `d_cff_x2` (gfnff_kernels.cu), `d_cff_x2_eeq` (eeq_solver_gpu.cu, own copy because a constant shared across units failed silently, see the cell symbols), ROCm `d_cff_gr`/`d_cff_x2` in the single translation unit; `FFWorkspaceGPU::setFarfieldShortcut` and `EEQSolverGPU::setFarfieldShortcut` are called by the shared wrapper (`gfnff_gpu_method_impl.h`) at construction. Constants are process-wide per device: two calculators with different settings overwrite each other, like `pme`. Measured on CUDA: default gradient md5 equal to `2c613e7f` (caffeine, 3000-atom cluster), cluster MD `.md.csv` columns 1-14 md5 equal (25 fs); off: cluster gradient differs by 1.3e-15 Eh/A, energy equal at 8 decimals; periodic box with PME unchanged because the Ewald hybrid has no pair Coulomb kernel. Not done: ROCm compile and run (`gfnff_rocm_farfield`), a periodic run without Ewald (`coulomb_ewald false`).

Far-field threshold unified (Dec 19, 2026): `coulomb_farfield.h` gives g r >= 6.5 (r^2 >= 42.25 (alp_i + alp_j)) to CPU, CUDA and ROCm; the GPU used 6.0 before (erf is exactly 1 from 5.9 on CUDA, 6.0 on HIP, the dropped Gaussian 2.3e-16 instead of 4.4e-19). CUDA: 3000-atom water cluster, GPU old against new 4.2e-16 Eh/A, CPU against GPU 6.8e-14 Eh/A before and after (summation order), CPU md5 unchanged; 51 CPU/GPU ctests pass. Consequence: md5 references of GPU runs with the non-periodic pair Coulomb (also the ROCm ones on the AMD machine) change in the last bits. ROCm not compiled. The Ewald Gaussian correction already shares one threshold (`GAUSSIAN_CORRECTION_XMAX`).

PME per instance (Dec 19, 2026): the host PME object was a process-wide singleton set by the last calculator that built its Ewald parameters; it is now `GFNFF::m_pme_host`, passed to EEQ solver and workspace of that instance (plugin ABI 46, class layouts of GFNFF, EEQSolver, FFWorkspace). Check (q) of `pbc_eeq_ewald`: PME-on and PME-off instance of one process alternate three times on a 60-atom box, results equal the single runs bitwise; with the old code this was not run, so the check is not shown to detect the old defect. The device PME (CUDA, ROCm) always was per `EwaldDeviceOps` object. Still process-wide per device: the far-field constants of `farfield_shortcut` on the GPU.

## static_cn on the device path without a cell (Dec 20, 2026)

Claude Generated. One RX 9060 XT, n = 1 per case. Finding: with `-gfnff.static_cn true` the normal GPU path (nfrag 1 or fragment topology on the device) never froze anything. The frozen
state (`m_static_state_captured`) was set only at the end of `GFNFF::prepareCNAndEEQ`, which this path does not call after the topology build; caffeine and w1k (1000 atoms) printed no
"Static-mode captured" and Epot was identical with and without the option. With a cell the host route runs `prepareCNAndEEQ`, so the earlier `gfnff_rocm_static_cn` case did not show it.
Fix: the wrapper (`gfnff_gpu_method_impl.h`, end of `calculateEnergy`) hands the CN of the first completed step to `GFNFF::captureStaticCNFromDevice` (once, `finalizeCNForCPU`), so
`setStaticFlags` freezes the device CN, Gaussian weights, dC6/dCN and the CN chain rule from the second step on; plugin ABI 48. `static_charges` / `static_all` are not captured (charges live on the
device): one warning (replaced the same day, see the next section). Check: caffeine, w1k (20 steps NVE) and a 192-atom water lattice without cell: CPU = ROCm, max |dEpot| and |dEtot| 0 at the printed 6 decimals; ROCm with against without
`static_cn`: 4.4e-3 Eh (caffeine), 8.4e-3 Eh (water lattice) in Epot, so the freeze is visible. Test `gfnff_rocm_static_cn` has the cell-free case with the "captured" line and the
with/without difference. Open at that time and done in the next section: FD test of the frozen surface, static_charges on the device, the compact D4 list with frozen CN. Still open: CUDA (same wrapper, not built).

## Frozen surface, static_charges, compact D4 list (Dec 20, 2026)

Claude Generated. One RX 9060 XT, n = 1 per case; CPU and ROCm run the same test source.

- FD gate of the frozen surface: `test_gfnff_static_cn_fd [cpu|rocm] [static_cn|static_charges|static_all]` (ctest `gfnff_{static_cn,static_charges,static_all}_fd_cpu`, `gfnff_rocm_*_fd`). One instance per molecule: call 1
  captures, call 2 at the same geometry gives the frozen gradient, then central differences (h = 2e-4 A, all 3N coordinates) of the energies of that instance. Caffeine and acetic acid dimer: max |g - g_FD| 9.4e-8 and
  5.5e-8 Eh/A (static_cn), 9.9e-8 and 5.8e-8 (static_charges), 9.7e-8 and 6.4e-8 (static_all), CPU and ROCm alike; limit 1e-6. Negative control: the unfrozen gradient of call 1 misses the FD by 6.1e-2 and 7.9e-3 Eh/A
  (static_cn, static_all). For static_charges alone that control does not apply: with Hellmann-Feynman gradients the frozen and the live gradient coincide, so the check shows that FD and gradient agree, not that charges are frozen; that
  is the third check, E(frozen) against E(live) at a geometry moved by up to 0.05 A: 3.4e-3 / 1.4e-3 Eh (static_cn), 2.7e-4 / 5.1e-4 (static_charges), 3.7e-3 / 8.5e-4 (static_all).
- `static_charges` and `static_all` on the device (no cell): `captureStaticCNFromDevice` takes the charges of the first device step from `m_charges` (set by `storeChargesFromGPU` or the CPU route of the wrapper); from the second step
  `staticChargesFrozen()` makes the wrapper skip the Phase-2 solve and the upload, the device keeps `d_charges`. No plugin interface change (ABI stays 48). A step without finite charges leaves them live (one warning).
- Compact D4 list with frozen CN: the "frozen CN" gate is gone. The weight pass that refreshes `d_disp_uv` does not run while CN is frozen, so the list build now forms the u/v sums of the kept weights (`launchDispC6PerPair`).
  Check: 1536 atoms (8x8x8 water lattice, no cell), `static_cn`, 300 NVE steps with 3 rebuilds under frozen CN: compact against `-gfnff.dev_d4_compact false`, 31 printed rows, max difference 0 at 6 decimals (4 builds, all compact / all full).
- Compact D4 list with a cell: the "periodic cell" gate is gone. The compact kernels already use the minimum image; new `k_dispersion_virial_gather_compact` (the directed-edge sweep of `k_dispersion_virial_gather` with C6 from the u/v sums and
  the type-pair tables). Check: 1536-atom periodic water box, 200 NPT steps (Berendsen, cell updates: 21 list builds, all compact), with and without `static_cn`: compact against full list, 21 printed rows, max difference 0 over
  the six printed columns (6 decimals); `gfnff_rocm_pbc_virial` (CPU against GPU virial, FD of the virial) passes.
- Bitwise (Dec 21, 2026, same 1536-atom periodic box, `-gpu rocm -gfnff.gpu_periodic true`, n = 1): `-sp -dump_gradient` md5 7e0870346c24dbdd6b7c6b092a814c4c with the compact list and with `-gfnff.dev_d4_compact false`;
  100 NPT steps (Berendsen, `-md_diagnostics`) `.diag.jsonl` md5 92931cccb5fe73304c0afbd30384ce6f for both, 100 lines each.
- Non-orthorhombic cells: not a ROCm gap. `unitcell a b c 90 90 80` is refused by GFN-FF on the CPU and with `-gpu rocm` alike ("periodic cell is not orthorhombic ... only rectangular cells are supported", exit 1), so there is nothing to compare.
- Not done: CUDA build and run of the shared host code.
