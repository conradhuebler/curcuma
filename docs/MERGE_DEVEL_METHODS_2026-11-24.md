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

Filled in from the acceptance runs; see the branch report.
