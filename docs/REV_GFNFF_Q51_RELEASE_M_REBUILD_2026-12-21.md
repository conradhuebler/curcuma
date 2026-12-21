# RWP-Q Q51: rebuild of release_m at HEAD 9c605c99 (Dec 21, 2026)

AI-generated, machine-run only. No source change, no commit. Binaries and run directories are not tracked.

## Build
- `release_m`, `make -j8`, exit status 0 (n = 1 build). Binary md5 `b7e831264bca42be8f73596ca0e79eeb`, copy `test_cases/revgfnff_q51/curcuma_release_m`.
- Old binary `release_m/curcuma` before the build: md5 `477e49a0...`, identical to `test_cases/revgfnff_q37/curcuma_b2` (checked before the build, n = 1).
- Compiler warnings: 213812 lines matching "warning" in the log, almost all from external code (fmt, Eigen, ulysses), the generated parameter registry and the precompiled header; the full rebuild makes a per-file list of changed files meaningless. Not analysed further.
- CUDA plugin not rebuilt. `release_m_cuda/libcurcuma_cuda.so` (built Dec 19) returns ABI version 51 (read from the disassembly of `curcuma_cuda_abi_version`); source `gpu_plugin_abi.h` says 54. It does not match the source (n = 1 plugin).

## Bitwise gate (q46_k1_bitwise.py, 975 structures x 2 arms, `-sp`, 1 thread, 6 jobs)
| Reference | revgfnff b2 | plain gfnff |
|---|---|---|
| curcuma_b2 (md5 477e49a0) | equal 975, differ 0, failed 0 | equal 975, differ 0, failed 0 |
| curcuma_q50 (md5 af0b8f05) | equal 975, differ 0, failed 0 | equal 975, differ 0, failed 0 |

Comparison is on the full gradient dump text (energy and gradient), n = 975 per cell. Many of the 975 structures are small (a run takes about 20 ms), so the gate covers single points only, not MD or other capabilities.

## ctest
`ctest -R "gfnff|cli_gfnff|struct|unit|hybrid|xtb|simplemd|umbrella|cli_parser" -j6`, `CURCUMA` = new binary: 704 tests selected, 8 failed, 8 skipped (GPU, no plugin), 240 s.
- Known failures, 7: structcomp_aluminium_trichloride_gfn1/gfn2, structff_aluminium_trichloride_uff/uff-d3/qmdff, structff_plumbane_uff/uff-d3. Not compared with the old binary here.
- `test_simplemd_umbrella_q` (com type): passed (n = 1).
- New failure, 1: `cli_simplemd_08_cg_spheres` (exit code 1, "MD aborted: ... became unstable", `src/main.cpp:2090`). The CG test (2 beads, 1 fs, no thermostat, random seed from the clock) diverges in the first step in the old binary as well (Epot 0.40 to 4.6 Eh, "Simulation got unstable"), but the old binary exits with 0 and the new one with 1. Repeated runs, exit 0: new binary 0/6, q50 binary 2/6, old curcuma_b2 6/6 (n = 6 each, seed varies with the clock). The cause of the exit-code change was not traced to a commit; the CG instability itself was seen in the old binary once (n = 1) and is not understood.
