# GFN-FF on CUDA: multi-GPU split from the SYCL branch (Dec 24, 2026)

🤖 AI-generated, ⚙️ machine-tested on one machine (4x RTX A4500, 20 GB). Human production testing is pending.
Source: [GFNFF_SYCL.md](GFNFF_SYCL.md), "Large systems on one and two cards".

## Change

With `-gfnff.cuda_eeq_fp32 true` and more than one device (`gpu_split_devices`, default `auto` = all visible):

- the EEQ uses the FP32 tile split (before: the FP64 column split, which ignored the FP32 request),
- the compact D4 list is split, by default all of it on the helper devices (`dev_disp_share`, `dev_disp_split 0` = off),
- the split product uses `k_eeq_matvec_free_tiles_f32_cu` (`dev_cuda_eeq_free_rel`), the split Coulomb tiles follow
  `dev_cuda_coulomb_xe`, as on one device.

Without `cuda_eeq_fp32` (default) the split is the former one.

## Measured

**Absolute times:** unless stated otherwise the A/B runs below have `md_diagnostics` on in the long run only, which adds
about 4 ms per step at 20736 atoms and 8 ms at 41472; the differences hold, the absolute values do not compare across
sections. Without it, MD step at the end of this work: 30.6 ms at 20736 and 77.8 ms at 41472 atoms (4 devices, settings
below plus `check_xe 1`, `d4_xe 7`; n = 3 / 2).

Water boxes without a cell (generated, not equilibrated), `-md`, dt 0.25 fs, `-threads 16`, time per step from two run
lengths. "mf" = `cuda_eeq_fp32 true dev_eeq_gpu_free 1 dev_eeq_f32_acc 1`. Before = the binary of `12f09780`.

| Atoms | setting | devices | before | after | n |
|---|---|---|---|---|---|
| 7200 | FP64 default | 1 | 38.0 ms | - | 1 |
| 7200 | FP64 default | 4 | 15.5 | 16.3 | 1 |
| 20736 | FP64 default | 4 | 69-76 | 75-77 | 3-4 |
| 20736 | mf + `coulomb_xe` | 4 | 73-76 | 36-42 | 3 |
| 20736 | mf | 4 | - | 53-54 | 2 |
| 20736 | FP32 stored matrix | 4 | - | 70 | 2 |
| 41472 | mf + `coulomb_xe` | 1 | 338 | - | 1 |
| 41472 | mf + `coulomb_xe` | 2 | - | 217 | 1 |
| 41472 | mf + `coulomb_xe` | 4 | - | 102 | 1 |
| 41472 | FP64 default | 4 | out of device memory | out of device memory | 1 |

"Before" on 4 devices with mf is the FP64 column split.

## Checked

- Potential and total energy of every MD step, as printed (6 decimals), equal between before/after and 1/2/4 devices:
  221 steps (7200 atoms), 71 (20736), 46 (41472).
- ctest `gfnff_gpu_split_fp32_tiles` (polymer_2x, 2+ devices): charges, energy terms and gradient norms of the split
  against one device; both split paths must be reported.

## Check product in FP32 pairs (`-gfnff.dev_cuda_eeq_check_xe 1`, opt-in)

Port of `k_eeq_matvec_free_tiles_sycl`. Profile before (nsys, 20736 atoms, 4 devices): the FP64 check product took
5.6 ms per step on every device. A/B, interleaved, 4 devices, settings of "mf + `coulomb_xe`", `md_diagnostics` on
(dump every 10 steps) in the long run of both sides:

| Atoms | off | on | n |
|---|---|---|---|
| 20736 | 46.1 ms (44.3-46.6) | 42.6 ms (41.6-42.9) | 5 |
| 41472 | 114.8 ms (111.5-119.3) | 108.3 ms (107.0-111.0) | 3 |

Against off (20736: 21 records; 41472: 5 records, |dq| 3.6e-11 e, |dE| 1.4e-11 Eh). 20736: max |dq| 2.4e-11 e, max |dE term| 3.6e-12 Eh, max |d gradient norm| 9e-12. It changes
the rounding, so it is off by default. Not measured on one device, another card, or with a cell.

## Compact D4 kernel (`-gfnff.dev_cuda_d4_xe <mask>`, opt-in)

Mask 1 = queue of the pairs within the cutoff, 2 = damping in FP32 pairs, 4 = C6 from the dC6/dCN row. 4 devices,
20736 atoms, mask 7 against 0: kernel 16.2 -> 8.7 ms per helper (nsys), MD step 42.6 -> 39.7 ms (n = 3); 41472 atoms
101.8 -> 93.6 ms (n = 2 with a spread of up to 7 ms: the gain there lies between 2.5 and 14 ms). Against mask 0: |dq| <= 9e-12 e, |dE| <= 7e-12 Eh.

## Priority of the helper tile streams (on by default)

The FP32 tile split created its helper streams with default priority, so the tiles of the CG waited behind the D4
kernel of the same device (first helper product at 7-9 ms of the step, 2.4 ms with the highest priority, nsys). The
stored FP64 split already did this. MD step, 20736 atoms, mask 7, without / with: 4 devices 34.6 / 34.7 ms (no gain),
2 devices 55.1 / 53.2 ms (n = 3).

## Repulsion and H bonds on all devices (`-gfnff.dev_list_split 1`, opt-in)

Every device takes an equal range of both lists; fixed-point sums, the diagnostics are equal to the printed digits.
MD step with `md_diagnostics` on (dump every 10 steps) on both sides:

| Atoms | devices | off | on | n |
|---|---|---|---|---|
| 20736 | 4 | 38.9 ms | 38.1 ms | 3 |
| 20736 | 2 | 57.4 ms | 62.6 ms | 2 |
| 41472 | 4 | 91.1 ms | 94.5 ms | 2 |

Off by default. The first device is less busy (27.4 -> 18.7 ms, nsys), but the H-bond work moves onto helpers that
already carry D4 and tiles, and the lists are copied again after every new H-bond or repulsion list. Buffer growth
without a margin cost 28 ms per copy (`cudaFree` waits for the device).

## Where the slow steps come from (nsys, 20736 atoms, 4 devices, 80 steps)

Corrects an earlier version of this page, which put the slow steps down to the H-bond search. A step of about 80 ms
(others 25 ms) is mainly the rebuild of the local-inverse preconditioner (`k_li_blocks`, FP64, first device only,
about 40 ms, 4 of 80 steps, 2.1 ms per step on average; faster since, see below) plus the CN pair list (about 9 ms). The H-bond search runs in 8
of 80 steps, 1.0 ms per step on average.

`-gfnff.eeq_localinv_rebuild_bohr` 1.0 / 1.5 / 2.0 / 3.0 / never (400 steps, n = 2): 36.1 / 35.8 / 35.3 / 35.6 / 36.5 ms,
charges within 7e-11 e. The differences are of the order of the scatter; the default stays.

## Local-inverse build in FP32 on all devices (on by default inside this path)

Port of `liBuildF32` to the CUDA block kernel (`liBuildFree`), for the matrix-free product and the tile split. The blocks
are split over the devices by the sum of n^3 (same bits), and factorised in FP32 (`-gfnff.dev_li_fp32 0` = FP64,
`-gfnff.dev_li_split 0` = first device). A non-positive pivot in FP32 switches this system to FP64 blocks. The buffers
of G get a margin: their regrowth freed and allocated on almost every build, and `cudaFree` waits for the running kernels.

Build time (`dev_ppcg_iters`, median of the builds of the run; iterations per step unchanged):

| Atoms | devices | before | now | charges vs before |
|---|---|---|---|---|
| 20736 | 4 | 57.9 ms | 11.9 ms | 1.2e-10 e |
| 20736 | 2 | 45.8 ms | 16.0 ms | 1.2e-10 e |
| 20736 | 1 | 46.9 ms | 15.4 ms | 1.2e-10 e |
| 41472 | 4 | 96.3 ms | 21.2 ms | 1.3e-10 e |

Split only: 27 ms, FP32 only: 28 ms (20736, 4 devices, without the buffer margin). MD step, n = 2-3: 20736 atoms 38.5 ->
37.4 ms (4 devices), 57.9 -> 56.5 (2), 85.9 -> 84.6 (1); 41472 atoms 91.1 -> 90.8 (4). Less than the build time suggests:
part of the old time was a wait for kernels that run anyway. nsys, 41472 atoms, 4 devices: a step with a build 156 ->
77 ms (2 of 58 steps), mean step 84.6 -> 82.0 ms.

In the same profile the steps with an H-bond re-detection (7 of 58) took about 175 ms against 66-70. The re-detection
runs on a fixed period (`hb_update_force_every`, 10 here; with the recommended 1 for NVE it is in every step).

## H-bond re-detection (41472 atoms, `dev_stepphase`, 7 per 60 steps)

About 105 ms each before: search kernels 37, `rebuildBondHBData` 31, filling the list 2 or 18, `updateHBAlphaPairs` 8,
download 8, inputs 4. Changed, same bits:
- the device buffers of the list get a margin (fill 18 -> 2 ms when the list grew),
- `rebuildBondHBDataFromTriples` looks each X-H bond up by binary search when the list is sorted by (A, H), which the CUDA
  list is (checked per call; ROCm groups by case type and keeps the scan): 29 -> 7 ms, result equal in 7 of 7 calls
  (27648 entries, 1.95M B atoms).

## Everyone some of everything (measured, not adopted)

`dev_list_split 1`, `dev_disp_share`, MD step without diagnostics:

| Atoms | base | list | share 0.75 | list + 0.75 | list + 0.9 | n |
|---|---|---|---|---|---|---|
| 20736 | 30.6 | 30.6 | 36.4 | 30.6 | 30.6 | 3 |
| 41472 | 77.8 | 77.5 | 92.8 | 76.0 | 74.8 | 2 |

Repeat at 41472 (4 more runs): base 78.1, list + 0.9 75.3; over all 6 runs 77.8 against 75.2 ms. No gain at 20736, not made
a default.

## H-bond kernel: every root and exponential once (`dev_cuda_hb_xe 1`, opt-in)

Port of the ROCm `k_hbonds_c12` / SYCL `k_hbonds_sycl`: cases 1 and 2 with up to 4 neighbours of B, without a cell, form
every root, exponential and reciprocal once for energy and gradient (`k_hbonds_c12_cu`), the other entries stay in
`k_hbonds_rest_cu`. 41472 atoms, first device, `nsys` median of 61 steps: 36.9 ms -> 14.5 + 0.5 ms. Rounding changes.
MD step, 4 devices, without diagnostics (median of 3):

| Atoms | off | `dev_cuda_hb_xe 1` | plus `dev_list_split 1 dev_disp_share 0.9` |
|---|---|---|---|
| 20736 | 31.5 | 28.1 | 29.6 |
| 41472 | 77.8 | 73.3 | 76.4 |

With the faster kernel the list split no longer gains. ctest `gfnff_gpu_split_optin_gradient` (7320 atoms, all opt-in
kernels of this document against the default ones): |dE| 2e-13 Eh, max|dg| 4e-14 Eh/A; 6 gradient components against a
central difference of the energy (h 0.002 A) are off by 4.4e-7 to 5.0e-7 Eh/A with and without the opt-ins.

## D4 against the CG on the helpers (tried, removed)

The D4 kernel of the helpers in 4 or 16 launches, so that the CG tiles start earlier: 20736 atoms 29.6 / 30.9 / 44.4 ms
for 1 / 4 / 16 launches, 41472 atoms 75.9 / 77.6 / 84.1 ms (n = 3). A larger weight of the first device in the tile split
(with `dev_cuda_hb_xe 1`), weight 1 / 1.5 / 2: 20736 atoms 27.8 / 29.2 / 31.1 ms, 41472 atoms 73.0 / 78.4 / 84.6 ms
(n = 3). Both switches removed.

## Overflow flag of the helper devices

The fixed-point range flag (`d_gfnff_fix_bad`) is a symbol per device and was read on the first one only: a non-finite
contribution on a helper (Coulomb tiles before, the compact D4 list and the list split new) was added as 0 instead of
giving a NaN step. It is now read after the kernels of every helper. Not exercised with an injected fault.

## (H, B) list of the hydrogen-bond coordination number on the device (Dec 26, 2026; run Dec 27)

Port of the SYCL kernels (`k_hb_alpha_select_cu`, `k_hb_alpha_bonds_cu`), on by default without a cell, one or more devices.
After a re-detection the triples stay on the device; it replaces their download, `rebuildBondHBData` and `updateHBAlphaPairs`
(8 + 7 + 8 ms at 41472 atoms on the A4500, see above). SYCL: 1.3 ms instead of about 17 ms. The list holds only pairs that can
contribute until the CN pair list is rebuilt, the others round to zero in the fixed-point sums: the bits should not change.
`-gfnff.dev_hb_alpha_device 0` = host.

**Run on 4x RTX A4500 (Dec 27, 2026, driver 610.57.04): default stays on.** `gfnff_gpu_tuned_ab` switch `hb_alpha` bitwise
equal on all six systems without a cell, device route taken; `ctest -L gfnff_gpu` 47/49 (the two failures are
`dev_cuda_hb_shared`, see TODO). Water boxes, four cards, all opt-ins with `dev_cuda_hb_xe 1`, not equilibrated:

| atoms | list phases per refresh, host -> device | MD step 41-240, host -> device (median, n = 3) |
|---|---|---|
| 20736 | not read | 28.20 -> 26.05 ms |
| 41472 | about 16.8 (8.2 + 8.6) -> 0.4 ms | 74.15 -> 69.95 ms |

To switch off: `-gfnff.dev_hb_alpha_device 0` (host).

## Not done, not tested

- The neighbour search of the local-inverse build stays in FP64 on the first device (1.4 ms at 20736 atoms).
- The pair lists and the H-bond search stay on the first device; repulsion and H bonds too unless `dev_list_split 1`.
- The opt-in kernels are tested together (`gfnff_gpu_split_optin_gradient`), not one by one; one system, no cell.
- Only PCIe A4500, no NVLink, no other card. No periodic cell (the split is off there), no NPT, no long NVE, no
  per-component gradient comparison.
- SYCL was not compiled after the change of the shared files; ROCm has its own copy and is not touched.
