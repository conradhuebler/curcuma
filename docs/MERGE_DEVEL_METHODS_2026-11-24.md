# Merge of origin/devel/methods into revgfnff (Nov 24, 2026)

Claude Generated (🤖 AI-generated, ⚙️ machine-tested; human review pending). `origin/devel/methods` d4dbdfc5 (91 commits
not on revgfnff) merged into revgfnff 8b848564 on branch `agent/merge-devel-methods`. Two merge bases (0f79cb05 and
957afab7, criss-cross); 27 files had conflicts.

## Design decision: one CUDA periodic virial

Both lines built the device virial and a device Ewald of the GFN-FF CUDA periodic hybrid independently:

| | revgfnff (77bc6eb1, gpu_box S1/S2a, Nov 16) | devel/methods (277765fc A1, bb239b95 A2/S3, Nov 23) |
|---|---|---|
| multi-atom terms | `template <bool PBC, bool VIRIAL>` on the kernels | `*_body<PBC, VIR>` device function, `k_*<PBC>` unchanged (SASS-identical), `k_*_vir` |
| pair terms, chain rules | VIRIAL instantiation of the gradient kernels | separate `k_*_virial` pair kernels |
| device Ewald | opt-in `gpu_ewald_recip` (reciprocal sum only, default off) | `gpu_ewald_device` (pair sum + pcg operator, default true) |
| HB/XB crossing term, CN cutoff, fast list rebuilds | no | HB-X, A16, A17/L1 |

Two implementations of the same quantity cannot both run. The merge keeps the devel/methods one (integration branch,
no-cell kernels bitwise to the pre-A1 build, wider gates) and carries the revgfnff device terms into it:

- `k_repulsion_blend` (M3) keeps its in-kernel virial (`GfnffVirAcc`, fixed point 2^-48 Eh as the A1 slots) into
  `VIR_REP`; a list evaluated by the blend kernel skips `k_repulsion_virial`.
- E_over (M2) writes the new slot `VIR_OVER` (`gfnff_virial_slots.h`); hbcoop/hbq (M4) keep their own slot block,
  read by `FFWorkspaceGPU::revHBVirial`.
- `k_bonds_virial` / `k_hb_alpha_virial` run only with `bondedOnDevice()` (the rev hybrid evaluates them on the host).
- `assembleHybridVirial` (devel) adds the host rev part (snapshot after the host `FFWorkspace::calculate`) and the
  Ewald part (snapshot right after `evaluateEwaldCoulomb`, because the host rev part overwrites the workspace virial);
  invalid with the plain-gfnff cation host terms, as before.
- Removed: `gpu_ewald_recip`, its `k_ewald_*` kernels, `EEQSolver::setReciprocalPotentialHook`,
  `FFWorkspace::setEwaldReciprocalHook`, the revgfnff S1 kernel templates and `configureDeviceEwaldRecip`.

The revgfnff + cell + virial combination on CUDA is therefore new code paths in the devel framework; see "Not checked".

## Other resolutions

- Plugin ABI: revgfnff 8..21 and devel 8..28 were used in parallel; both histories kept, merge = 29.
- `GFNFFParameters::metal_type` was removed by devel (99c44bb2, one metal table): the revgfnff-only users
  (`perceiveGeometricBonds`, `getnbThresholdPass1`, two rev helpers) now call `PeriodicTable::getMetalType` too.
- `inversion_sort_xtb` (devel, default true) sits in the `reference` branch of revgfnff's `inversion_role_rule`;
  `revgfnff` uses `orbit` (no sort) and is not affected.
- Documentation: both sides kept; ff_methods CLAUDE.md bullet of gpu_box rewritten to the merged state.

## Acceptance (numbers with n)

Builds Release with every optional dependency off (as `release_sn2`); CPU merge and devel reference with GCC, same
flags; CUDA build as `release_cuda3` (sm_120).

- Single points `-sp -dump_gradient`, md5 of the whole dump (energy in the header), `-threads 1`, 48 library
  structures (charged, open shell, Pt7, Na2Cl2 fragments, up to 2910 atoms; 42 for gfn1/gfn2, without the six > 200
  atoms): gfnff merge = devel 48/48, gfn1 42/42, gfn2 41/41 (na2cl2-isolated-ions: SCF does not converge in either
  binary); revgfnff merge = revgfnff 8b848564 (`release_sn2`) 48/48; second merge run 48/48 (gfnff and revgfnff).
- The same 48 gfnff dumps differ between devel and 8b848564 on 7 (inversion sort, up to 1.3e-3 Eh, jl22-bgal): the
  intended devel change, reproduced by the merge. revgfnff (role rule `orbit`) has no sort.
- Metal table (devel 99c44bb2): ZnCl2 (hand-built, n = 1) gfnff merge = devel, -0.12341 against -0.11454 Eh on
  8b848564; revgfnff merge differs from 8b848564 by the same amount; SnCl4 (CN 4, Sn counted non-metal) unchanged.
- MD, 250 fs, dt 0.5 fs, seed 42, status every 5 fs (101-401 rows), md.csv without `remaining`, trajectory with the
  version string stripped, md_diagnostics frames: gfnff NVE, gfnff CSVR, gfnff Berendsen + spherical wall, gfn2 CSVR:
  merge = devel in all three files (4/4). revgfnff constant NVT/NVE, react NVT, react + wall against 8b848564: step 0
  identical, from step 1 different (temperature 5e-8 relative); plain gfnff 8b848564 against devel shows the same
  pattern (same ratio 4.9e-8): devel f935178c (kB from units.h) in SimpleMD, not the force field (single points
  bitwise).
- ctest CPU (merge, 635 run): 13 failed; devel reference (498 run): 11 failed. Common: parameter_io_tests,
  eeq_sytrf_cpu, cli_confsearch_05, cli_errors_01-06 (hardcode `release/curcuma`), cli_deltaml_04. Merge only:
  cli_simplemd_18 (revgfnff known), structinv_formic_acid_water_proton_transfer_ts_gfnff (devel binary fails it
  too: rotated gradient 3.7e-8 Eh/A with `inversion_sort_xtb true`, 2.3e-12 with false), gfnff_inversion_roles
  (test assumed the pprcht sort; adapted, passes). devel only: gfnff_charge_groups (passes on the merge).
- `scripts/check_docs.py` 11 errors (12 on 8b848564, all pre-existing kinds); `check_gfnff_fallbacks.py` passes.

- CUDA build (sm_120, RTX 5080, one device): all targets build; CPU path of the CUDA binary = CPU build 48/48
  (gfnff, revgfnff). `-gpu cuda` against CPU of the same binary, 48 structures each: gfnff |dE| median 1.4e-14, max
  8.9e-12 Eh, max|dG| 3.8e-13 Eh/A; revgfnff max 8.6e-12 Eh, 3.8e-13 Eh/A (all below the 1e-10 Eh gate); second GPU
  run bitwise 48/48 each; `-gpu_strict true` 96/96 rc 0 (no fallback), results bitwise those without strict.
- Periodic hybrid virial, 1728 H2O (5184 atoms, 2x2x2 of `water216-box.sc-s1`, n = 1 box), `-compute_pressure`, 5
  reads over 2.5 fs: GPU against CPU max |Xi_ab| 6.9e-11 Eh (gfnff) and 7.0e-11 Eh (revgfnff); revgfnff terms at
  step 0: E_over 3.1e-12, hbcoop 1.5e-13, bond (host part) 6.0e-13 Eh (`CURCUMA_GFNFF_VIRIAL_DUMP`).
- ctest CUDA build (958 run): 16 failed = the CPU list minus gfnff_inversion_roles plus pbc_xtb_gpu_combinations
  (fixed afterwards, b9ad6e35: fallback category text), gfnff_gpu_charge_groups (fails with the revgfnff CUDA binary
  77d29ace too), eeq_sytrf_cuda and cli_gfnff_06 (GPU MD: report line of the device EEQ path muted in MD, TODO.md).
  Passed among others gfnff_gpu_pbc_virial/ewald/hybrid/terms, hbond_energies_cuda, pbc_xtb_gpu_parity/fallback,
  cli_gfnff_gpu_06/07/08 (revgfnff hybrid, cell, E_over, HB terms).
- `scripts/gpu_parity_check.py`: 2 unexplained (has_cn_cutoff from devel, has_rev_hybrid from revgfnff), both
  pre-existing (devel 1, 8b848564 3).

## Not checked

ROCm, Vulkan (not built), Windows/MinGW, multi-GPU (one device here), periodic NPT with a barostat on the GPU over
more than 5 steps, charged or ionic periodic cells with revgfnff on the GPU (hbq stays zero in water), GPU MD
trajectories against the CPU.
