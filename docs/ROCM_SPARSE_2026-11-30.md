# ROCm screened integral storage: off, auto, on, 2026-11-30

Work package P9 (`docs/ROCM_POTENTIAL_REVIEW_2026-11.md`, 3.10). Measurement only, no code change. Findings S20, L8 in
`docs/ROCM_POTENTIAL_FINDINGS_2026-11.md`. Status: AI-generated measurement.

- Commit `3c3a1078` (branch `feature/rocm-potential`, clean apart from untracked `.claude/`); md5 `release/curcuma`
  808717d087bc46c8ad1d26a41b8ed22e, `release/libcurcuma_rocm.so` 442b096650f9c431a6c8962b9bc648aa.
- RX 9060 XT (gfx1200, 16 GB, only GPU), `-threads 10`, one process at a time, pause 2.5 s between processes.
- Default without the key is `off` on ROCm (`xtb_hip_method.cpp:1141-1147`, key absent leaves `sp_mode` 0); `auto` stores
  screened when fewer than 50 % of the AO pairs survive (`rocm/xtb_hip_sparse_impl.hiph:178`).

## Method

- Command: `curcuma -sp in.xyz -method M -gpu rocm -gpu_strict true -gpu_sparse_integrals MODE -dump_gradient grad.txt
  -no_bmt -threads 10`, fresh directory per run, default verbosity. Wall time of the whole process (`perf_counter`).
- Timing: n = 3 per cell, modes alternating (off, auto, on, repeated 3 times); caffeine and PR24 after one discarded
  warm-up. Median (min..max).
- Peak VRAM: `/sys/class/drm/card1/device/mem_info_vram_used` read every 0.2 s by a thread of the runner during the run,
  maximum. The idle card shows 0.06 GB, included in every value. Host RAM from `/proc/meminfo`, abort limit 40 GB.
- Accuracy: energy and gradient from `-dump_gradient` against `-gpu none -threads 10` (n = 1 per system); worst case over
  the 3 runs of a cell. The 3 gradient files of a cell are byte-identical (1 md5 per cell and mode).
- Storage choice: `-verbosity 2` line "GPU integrals: ..." (one run per system and mode).
- Structures: caffeine (`structures/medium`), PR24 (`MOR41-testset/PR24/mol.xyz`), `bulk/peo201-chain` (1410 atoms),
  `bulk/peo201-water500` (2910, nao 6222), `bulk/water216-box.sc-s1` (648). Large cuts for (4): both chains of
  `bulk/peo201x2-water1500.gfn2-relaxed.xyz` (2820 atoms) plus the N waters nearest to the chains, whole molecules:
  N = 230 (3510 atoms), N = 676 (4848 atoms, composition of the A7 system, not the same cut).
- Raw data: `scratchpad/p9/records.jsonl` (per-run wall, VRAM peak, host peak, command), `runs/*/log.txt`.

## 1 and 2: time and peak VRAM, `-sp -dump_gradient`, n = 3

| system | method | mode | wall s median (min..max) | peak VRAM GB (min..max) |
|---|---|---|---|---|
| caffeine (24) | gfn2 | off / auto / on | 0.37 (0.37..0.37) for all three | 0.34 for all three |
| PR24 (120) | gfn2 | off / auto / on | 0.72 (0.72..0.72) for all three | 0.48 for all three |
| peo201-chain (1410, nao 3222) | gfn2 | off | 4.38 (4.38..4.43) | 2.70 |
| | | auto | 3.88 (3.88..3.88) | 2.22 |
| | | on | 3.88 (3.88..3.88) | 2.22 |
| peo201-water500 (2910, nao 6222) | gfn2 | off | 21.10 (21.08..21.29) | 8.75 |
| | | auto | 17.58 (17.56..17.59) | 5.76 |
| | | on | 17.61 (17.59..17.64) | 5.76 |
| peo201-water500 | gfn1 | off | 36.67 (36.66..36.71) | 7.49 |
| | | auto | 37.87 (37.87..37.90) | 6.62 |
| | | on | 37.87 (37.87..38.87) | 6.62 |

Screened against dense (median): chain gfn2 -11 % time, -0.48 GB; water500 gfn2 -17 % time, -2.99 GB; water500 gfn1
+3.3 % time, -0.87 GB. Samples of one cell lie within 0.05 s except the 38.87 s run (cell water500 gfn1 on). Wall times
are about 2 to 3 times shorter than in `ROCM_BASELINE_2026-11-30.md` (binary of the merge state).

## 3: accuracy against the CPU, max |dE| Eh / max |dG| Eh/A (worst of 3 runs)

| system | method | off | auto | on | screened (auto) minus dense (off) |
|---|---|---|---|---|---|
| caffeine | gfn2 | 2.7e-11 / 2.4e-06 | same | same | 0 / 0 (on: 7.1e-15 / 2.1e-15) |
| PR24 | gfn2 | 5.8e-11 / 1.0e-06 | same | same | 0 / 0 (on: 2.8e-14 / 2.9e-15) |
| peo201-chain | gfn2 | 1.1e-10 / 2.0e-06 | 1.2e-10 / 2.0e-06 | 1.2e-10 / 2.0e-06 | 1.1e-11 / 9.5e-08 |
| water500 | gfn2 | 1.1e-09 / 8.0e-06 | 1.0e-09 / 8.0e-06 | 1.0e-09 / 8.0e-06 | 1.8e-11 / 1.5e-07 |
| water500 | gfn1 | 1.5e-11 / 3.0e-05 | 1.7e-11 / 3.0e-05 | 1.7e-11 / 3.0e-05 | 2.7e-12 / 2.3e-07 |

Worst case against the CPU: 1.1e-9 Eh, 3.0e-5 Eh/A (water500 gfn1, dense and screened alike, the default SCF threshold of
the ROCm path). The screening itself: at most 1.8e-11 Eh and 2.3e-7 Eh/A. Default SCF settings, not `-scf_threshold 1e-10`
as in `ROCM_PARITY_A7.md`.

## 4: largest runnable size, GFN2

Single point, `-verbosity 2`, `-scf_max_iterations 3 -scf_allow_unconverged true` (the cuts do not converge in a
reasonable time, see below), n = 1. Times are for 3 iterations and not comparable with the converged runs above.

| atoms | mode | exit | wall s | peak VRAM GB | peak host RAM GB | message |
|---|---|---|---|---|---|---|
| 3510 | off | 0 | 16.9 | 11.46 | 7.3 | runs |
| 3510 | auto | 0 | 14.0 | 6.58 | 7.4 | screened, 13.0 % of the pairs |
| 4848 | off | 1 | 10.1 | 15.9 | 20.9 | see below |
| 4848 | auto | 1 | 61.7 | 11.36 | 7.6 | screened, 8.4 % of the pairs; SCF error, see below |

- 4848 off, wording of the log: "SCF: storing the GFN2 multipole matrices failed (device allocation of 2.820 GB failed);
  rebuilding them per iteration instead", then "device-resident step failed at iteration 0", "ROCm device SCF potential
  failed ... (potential kernel launch failed)", "ROCm device-resident SCF loop failed at the SCF step 0 (FP32 eigensolve
  failed)", and "[ERROR] XTB engine: native GPU-resident SCF solve failed ... at iteration 0". Exit 1 with `-gpu_strict true`.
- 4848 auto: the device loop runs; the 3-iteration run ends with "[ERROR] XTB engine: native SCF converged to an implausible
  charge distribution (max |q| = 6.00 e > 4.00) also from the bare-H0 guess". Cause: iteration cap on an unrelaxed cut, not
  the storage; no converged 4848-atom run was obtained here (A7 ran another cut, 23 iterations).
- 3510 off to convergence: not finished after 16 min (killed, iteration count not read); no converged 3510 run in any mode.
  The 3510 energies of off and auto after 3 iterations differ by 7.2e-5 Eh, unconverged, not an accuracy figure.
- Not run: `on` at 3510 and 4848 (same code path as auto where auto screens), 3960 atoms. The dense ceiling lies between
  3510 (11.46 GB) and 4848 atoms (fails); not narrowed further. No host RAM above 21 GB, no GPU hang.

## 5: what `auto` chooses (pair fraction of the `on` run, verbosity 2)

| system | AO pairs kept | auto stores | switch check |
|---|---|---|---|
| caffeine, PR24 | 100 % | dense (no storage line) | off, auto, on: VRAM and time equal, `on` differs by 1e-14 |
| water216-box (648) | 59.0 % | dense ("dense storage (59.0 % ...)") | on prints "screened pair storage, 59.0 %" |
| peo201-chain (1410) | 41.4 % | screened | VRAM 2.70 off, 2.22 auto/on |
| water500 gfn2 / gfn1 | 15.8 % / 22.8 % | screened | VRAM 8.75 / 7.49 off, 5.76 / 6.62 auto/on |
| 3510 atoms / 4848 atoms | 13.0 % / 8.4 % | screened | VRAM 11.46 off, 6.58 auto (3510) |

The switch acts (log line and VRAM change) on chain, water500 and the cuts; on caffeine and PR24 `auto` equals `off` by
construction. The switchover lies between 59.0 % (648 atoms) and 41.4 % (1410 atoms).

## Conclusion

On GFN2 auto saves 0.48 GB at 1410 atoms and 2.99 GB at 2910 atoms and is 11 % and 17 % faster, on GFN1 at 2910 atoms it
saves 0.87 GB and costs 3.3 % time; below about 1000 atoms auto stays dense and equals off in time, VRAM and result.
Screened against dense differs by at most 1.8e-11 Eh and 2.3e-7 Eh/A, both far below the 3.0e-5 Eh/A that either
mode shows against the CPU at the default SCF threshold. Dense runs at 3510 atoms with 11.46 GB and fails at 4848 atoms
(nao 10500, 15.9 GB device peak, 20.9 GB host RAM), where auto stores 8.4 % of the pairs and peaks at 11.36 GB.
