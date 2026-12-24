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

## Not done, not tested

- The distributed local-inverse build of SYCL is not ported (on CUDA the build is 0.3-1.6 ms per step on one card).
- H bonds, repulsion and the pair lists stay on the first device, as on SYCL.
- Only PCIe A4500, no NVLink, no other card. No periodic cell (the split is off there), no NPT, no long NVE, no
  per-component gradient comparison.
- SYCL was not compiled after the change of the shared files; ROCm has its own copy and is not touched.
