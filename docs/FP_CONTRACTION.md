# Floating-point contraction (FMA) and bit reproducibility

AI-generated, machine-tested only (Oct 31, 2026, revgfnff 4f615941 plus this change, GCC 16.1.1, Release,
`-march=native -mavx2 -mavx512f`, CPU only; GPU plugins not built, not checked).

## The switch

| CMake | Effect |
|---|---|
| default (`CURCUMA_FP_CONTRACT_OFF=OFF`) | compiler default; GCC contracts `a*b+c` to one FMA (`-ffp-contract=fast`) |
| `-DCURCUMA_FP_CONTRACT_OFF=ON` | `-ffp-contract=off` on every compiled curcuma target in the root `CMakeLists.txt` and under `test_cases/` (68 targets) |

- Not touched: FetchContent/`external/` libraries (in the measured build only `external/fmt/src/{format,os}.cc` are
  compiled) and the GPU plugins (`curcuma_cuda`, `curcuma_cuda_mgpu`, `curcuma_rocm`, `curcuma_vulkan`).
- MSVC: the option sets `/fp:precise` and prints a warning (no contraction from VS 2022 on unless `/fp:contract`;
  not verified, no MSVC build was run). Clang accepts `-ffp-contract=off` (not built here).
- Check: `CURCUMA_FP_CONTRACT_OFF:BOOL=ON` in `CMakeCache.txt`; configure prints
  `CURCUMA_FP_CONTRACT_OFF=ON: -ffp-contract=off on 68 targets`; `make VERBOSE=1`: 233 of 235 compile lines carry the
  flag, the two without are the fmt sources.

## Why

A branch that restructures a kernel without changing its formulas can change which operations the compiler fuses. The
result moves in the last bit, and a chaotic process (optimisation, MD, polymerbuild) amplifies that. Example: revgfnff
restructured the bonded and repulsion kernels of `ff_workspace_gfnff.cpp`
([GFNFF_FMA_CONTRACTION_2026-10-31.md](GFNFF_FMA_CONTRACTION_2026-10-31.md)).

## Measurements (Oct 31, 2026)

`gfnff -opt`, 7 structures of the earlier record, `-threads 1`, xyz compared as printed:

- revgfnff no-FMA == devel/methods no-FMA (62bcb8d2 built with `-DCMAKE_CXX_FLAGS=-ffp-contract=off`): 7/7 bitwise.
- revgfnff no-FMA against devel/methods default build: 4/7 differ (up to 5.3e-3 A); devel itself contracts.
- revgfnff default against devel default: 2/7 differ (pmA 7.4e-4 A, urea3-water8 5.3e-3 A), as recorded before.
- revgfnff default with this change == the previous `release/curcuma` (03f419f0): 7/7 bitwise (default unchanged).
- polymerbuild `(AB)2` PDMAEMA: devel default, revgfnff default and revgfnff no-FMA give three different chains (up to 15 A
  apart); revgfnff no-FMA == devel no-FMA bitwise.

Noise between the two builds of the same source:

- Single points, `gfnff` and `revgfnff`, 2647 structures (GMTKN55, MOR41, S30L-CI, `run_dump.py`): 2647/2647 energies
  and term tables equal at the printed 8 decimals, in both builds equal to `rel_G.json` / `rel_F.json`
  (`test_cases/revgfnff_share_onium/takeover/`). `energies_bench.json` is stale (TODO.md) and was not used.
- SP gradients (`-dump_gradient`), 69 library structures (`small`, `medium`, `clusters`, `large`): gfnff 59/69 differ,
  revgfnff 64/69, max |g_fma - g_nofma| 1.0e-14 Eh/A (hydrogen-cyanide), typically 1e-16 to 1e-15 Eh/A.
- `scripts/md_seed_reference.py`: all six values equal to the reference in both builds (n=1 run each).

Wall time, median of 3 (1-thread ranges within 1 %, 10-thread ranges up to 13 %; builds interleaved per repetition), 1 and 10 threads, MD (`-md.max_time` 20000/2000/400 fs) and SP:

| system (atoms) | method | MD 1 thr fma / nofma (s) | MD 10 thr fma / nofma (s) |
|---|---|---|---|
| caffeine (24) | gfnff | 2.06 / 2.06 | 1.29 / 1.35 |
| caffeine (24) | revgfnff | 2.65 / 2.66 | 1.62 / 1.69 |
| pep20 (309) | gfnff | 6.98 / 6.98 | 2.57 / 2.50 |
| pep20 (309) | revgfnff | 11.16 / 11.16 | 5.60 / 5.60 |
| peo201-chain (1410) | gfnff | 12.13 / 12.18 | 3.57 / 3.64 |
| peo201-chain (1410) | revgfnff | 17.79 / 17.81 | 7.29 / 7.34 |

SP of peo201-chain 0.22 s (1 thread) and 0.11 s (10 threads) in both builds. On this machine contraction gives no
measurable speed-up for GFN-FF at 1 thread (ratio 1.000 to 1.006); at 10 threads the default is 0 to 5 % faster, within
the spread of the 10-thread runs. Not measured: gfn1/gfn2, other CPUs, Clang.

## Rules

- Bit-identical results only for the same build configuration, FMA option included. Bitwise references (`rel_F.json`,
  `rel_G.json`, `energies_bench.json`, MD hashes, `scripts/md_seed_reference.py`) hold for the configuration they were
  made with; record it next to the binary md5.
- Comparing two branches bitwise: build both with `-DCURCUMA_FP_CONTRACT_OFF=ON` (an older branch without the option:
  `-DCMAKE_CXX_FLAGS=-ffp-contract=off`).
- Tests must not depend on the output of a chaotic run (an optimisation feeding a later check); store the geometry in
  the library instead. `gfnff_charge_groups` reads `pdmaema-ab2-h2.polymerbuild` for this reason.

## ctest

`ctest -j6` in both builds: 418/421 pass, the same three fail in both (`xtb_cpscf`, `cli_deltaml_04_label_consistency`,
known; `gfnff_charge_groups`, fixed by the stored geometry). No test passes in only one configuration.
