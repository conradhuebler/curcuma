# Merge of origin/devel/methods into revgfnff (Nov 30, 2026)

Claude Generated (🤖 AI-generated, ⚙️ machine-tested; human review pending). `origin/devel/methods` cf768062 (36 commits
since the last merge base d4dbdfc5: ROCm parity, `-xtb.fast_cpu` default on, GFN2 multipole origin shift, D4 pair
cutoff) merged into revgfnff b9eeeacc on branch `agent/merge-devel-methods-2`. One merge base; 10 files had conflicts.
Rules and method as in [MERGE_DEVEL_METHODS_2026-11-24.md](MERGE_DEVEL_METHODS_2026-11-24.md).

## Resolutions

| File | Resolution |
|---|---|
| `gpu_plugin_abi.h` | both histories kept (revgfnff 29/30, devel 29/29/30/31 are different layouts); ABI = 32 |
| `qm_methods/xtb_scf.cpp` | `reduceToStandardForm` taken from devel (fast_cpu `reduce` lever; trsm outside, dsygst inside the LAPACK guard, same no-LAPACK behaviour) |
| `ff_methods/gfnff.h` | revgfnff help texts (`metal_ions`, revgfnff preset of `cn_zero_guard`) with devel's ROCm sentence; help text only |
| `AIChangelog.md`, `TODO.md` | both sides' entries kept (devel block first, newest) |
| `docs/KNOWN_ISSUES_ARCHIVE.md` | rows #44/#45 (revgfnff) and #47 (devel) kept; `cn_zero_guard` switch row: revgfnff defaults + devel ROCm |
| `docs/NPT.md`, `docs/POLYMERBUILD_CHARGE.md` | revgfnff text plus devel's ROCm statements |
| `CLAUDE.md` | devel GPU and ROCm-parity bullets plus the revgfnff GPU bullet; devel's GPU-gaps bullet replaces the old one, the XB-on-ROCm open item dropped (devel ported the fix) |
| `ff_methods/CLAUDE.md` | devel ROCm bullets added, revgfnff bullets kept; three pairs of short related bullets joined so the file stays at 128 lines |

Semantic conflict found in an auto-merged file: devel set `has_periodic_virial` true for ROCm, so
`GFNFFGpuMethodImpl::assembleHybridVirial` is now instantiated for HIP and its revgfnff block calls
`FFWorkspaceGPU::revHBVirial`, which has no HIP definition. The block is now under `if constexpr
(Backend::has_rev_hybrid)` (ROCm false; `m_rev_hybrid` is never set there). CUDA code unchanged. Not compiled for ROCm
(no SDK here).

## Acceptance (numbers with n)

Builds Release, every optional dependency off, generic x86-64 (as `release_m_cuda`): merge CPU, devel cf768062 CPU,
revgfnff b9eeeacc CPU (its unit-test targets did not link: disk full; the `curcuma` binary did), merge CUDA (sm_120,
RTX 5080). All targets of the merge CPU and CUDA builds built (make rc 0). The `curcuma` executable of the CUDA build
is the same file as the CPU build's (md5 5bc9040e).

- `-sp -dump_gradient`, md5 of the whole dump, `-threads 1`, every single-frame xyz of `test_cases/structures` (gfnff,
  revgfnff: n = 90 up to 7320 atoms; gfn1, gfn2: n = 77 up to 200 atoms; charged, open shell, Pt7, Na2Cl2, fragments):
  gfnff merge = devel 89/89, gfn1 76/76, gfn2 76/76; revgfnff merge = b9eeeacc 89/89; gfnff merge = b9eeeacc 89/89;
  second merge run 89/89 (gfnff, revgfnff). `polymerbuild-fragment-2xx` (dummy atom Xx) fails in every binary.
- gfn2 merge against b9eeeacc: 0/75 bitwise (largest peo8 1.96e-6 Eh, 1.6e-6 Eh/A): the devel changes
  (`-xtb.fast_cpu` default on, multipole origin shift), reproduced by the merge = devel.
- MD 250 fs (gfn2 50 fs), dt 0.5 fs, seed 42, status every 5 fs, `-md_diagnostics`: gfnff NVE, CSVR, Berendsen +
  spherical wall, gfn2 CSVR against devel; revgfnff constant NVT/NVE, react NVT, react + wall (SN2 complex, -1)
  against b9eeeacc: trajectories and every md.csv value identical (8/8), except the wall-clock columns. diag.jsonl
  values identical; against devel the gfnff files carry the revgfnff keys (`RepulsionBonded` + `RepulsionNonbonded`
  = devel `Repulsion` exactly, `OverCoord`, `SqeHardness`, `sTors` 0).
- ctest CPU (merge, 636 run): 12 failed = the known list of the Nov 24 merge minus `gfnff_inversion_roles`;
  `parameter_io_tests` and `cli_errors_01-06` pass with `release/` pointing to the build (hardcoded path). devel
  (499 run): 4 failed (`gfnff_charge_groups`, `eeq_sytrf_cpu`, `cli_confsearch_05`, `cli_deltaml_04`), all but the
  first also in the merge list; `gfnff_charge_groups` passes on the merge.
- `scripts/check_docs.py` 11 errors (b9eeeacc 11, same items); `check_gfnff_fallbacks.py` passes (332 fallbacks);
  `scripts/gpu_parity_check.py`: 1 unexplained (`has_rev_hybrid`, pre-existing; `has_cn_cutoff` gone with devel's port).

- CUDA (RTX 5080, one device), `-gpu cuda` against the CPU of the same binary, two-frame `-sp -batch
  -batch_reuse_topology` (frame 1 displaced by up to 0.02 A, so the device EEQ runs: "EEQ solver (final charges) ...
  [GPU CUDA" in 94/98 B0 logs, the other 4 are counted frag-ensemble fallbacks), the 98 structures of the Nov 29 parity
  matrix (62 charged: BH76 anion complexes, PArel sugar cations, SN2 frames, sugar + Na+/Cl-): revgfnff default, plain
  gfnff, SOFT, C14 (revgfnff and gfnff), CSR, C14 + SOFT + CSR: max |dE| 4.1e-13 Eh, max |dG| 3.8e-13 Eh/A over all
  arms (gate 1e-10 / 1e-9); the switches act on 19 / 27 / 52 / 72 of 94 structures, as on Nov 29. Second GPU run
  bitwise 98/98 (revgfnff, gfnff); `-gpu_strict true` rc 0 on 94/98 (rc 3: the 4 frag-ensemble structures, as on Nov
  29), results bitwise the non-strict ones 94/94 (default, gfnff, C14 + SOFT + CSR).
- Merge executable with the ABI-30 plugin of `release_m_cuda`: refused, counted fallback, strict exit 3.
- ctest `-R 'gpu|cuda'` `-j1` in the CUDA build (338): 334 pass, 2 skip, 2 fail (`gfnff_gpu_charge_groups`,
  `eeq_sytrf_cuda`: report-line checks, pre-existing per REV_GFNFF_GPU.md section 10); `cli_gfnff_gpu_06..09` pass.

## Not checked

ROCm and Vulkan (not built; the ROCm side of the `has_rev_hybrid` gate and of the VIR_OVER slot is code reading only),
Windows/MinGW, multi-GPU, periodic GPU runs and NPT after this merge, GPU MD trajectories against the CPU, timing of
the devel `fast_cpu` default.
