# RWP-Q Q36: removal of the failed onium counter-ion modes, and the two plain-gfnff structinv failures (2026-12-19)

AI-generated, machine-tested only; human review pending. Operator decision of 2026-12-19: (A) delete the failed modes of
`rev_share_onium_counterion`, (B) explain the two structure-test failures and, if they share a cause, record them as
`known_deviations`. Predecessors: [Q34](REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md),
[Q35](REV_GFNFF_Q35_ONIUM_VARIANTS_RESULT_2026-12-19.md). Energies in Eh (1 Eh = 627.51 kcal/mol = 2625.5 kJ/mol), gradients
in Eh/A; n is given with every number. Run files (untracked): `test_cases/revgfnff_q36/`.

## Answer

- (A) Valid values are now `off` (= JSON/CLI `false`), `any_neutral` and `any_q`. The modes `en` (Q34), `any`,
  `en_noparity_charged` and `en_neutral` are gone, together with the Pauling-EN acceptor test. `true` is an error. Behaviour of the
  three remaining values is bitwise that of the Q35 binary: 975 structures x 2 single points per mode, 0 differences.
- (B) Both failures have one cause: an exact distance tie between two mirror-equal neighbours of a GFN-FF inversion centre in a
  Cs geometry. The xtb neighbour sort (`inversion_sort_xtb`, default since Nov 24, 2026) then picks the roles by the last bit
  of the distances. A rotation can swap them. The energy stays the same, the gradient belongs to the other role set. This is
  the kink of Known Issue #42 (`ammonia.ideal-c3v`), not a gradient error. Three `known_deviations` entries were added with
  measured values.

## A. Removed modes

Code (no layout change, plugin ABI stays 51):
- `GFNFF::setupRevSettings` (`gfnff_method.cpp`): accepted `off`, `false`, `any_neutral`, `any_q`; a JSON bool `false` = off.
  `true`, `en`, `any`, `en_noparity_charged`, `en_neutral` raise "was removed on 2026-12-19 ... valid values: off, any_neutral,
  any_q (or false = off)"; any other name raises "must be one of ...". Both messages list the valid values.
- `ff_workspace_gfnff.cpp`: `parityCounterionsPresent()` lost the EN branch and the enum `OniumPartner`; it takes
  `bool partner_any_charge` (false = `any_neutral`, true = `any_q`); `parityOkForMode()` has three cases. The include
  `element_tables.h` (added in Q34 only for `PAULING_EN`) was removed. `grep` over `src/`: no `ONIUM_CI_EN*`, `ONIUM_CI_ANY`
  (plain), `OniumPartner` or `PAULING_EN` use left in the onium code; the remaining hits of the removed names are comments.
- `ff_workspace.h`: enum `OniumCounterionMode` keeps 0 (off), 5 (any_neutral), 6 (any_q); 1-4 are commented as unused, so
  the field values keep their meaning under ABI 51. `RevSettings::system_charge` stays (read by `any_neutral` for the
  warning).
- PARAM help (`gfnff.h`), GPU fallback comment, ABI history comment updated. The fallback literal `"off"` is unchanged.

**Meaning of `true` (decision):** an error, not `any_q`. A Q34/Q35 `-export_run` file that holds `true` was run with `en`.
Mapping `true` to `any_q` would replay it under another rule and change the energy without a message (the two differ at
WCPT18/ts6h2o by 81.61 kcal/mol [341.5 kJ/mol], n = 1, Q35 K8b). An error names the cause and the valid values; `false` keeps its
meaning (= off) and stays accepted. Checked: `-import_config` with `{"gfnff": {"rev_share_onium_counterion": true}}` gives rc 1
with the removal message; `false` and `"any_q"` run (n = 1 each).

Binaries: REF = `test_cases/revgfnff_q35/curcuma_ref_d5cb30cf` (copy of the Q35 `release_m/curcuma`, md5
d5cb30cfd4c36373e663423034ba6cc6, not for commit); NEW = `release_m/curcuma` md5 477e49a06c8d398cd3efd451e046e5a5 (make -j8
exit 0; `make -n` lists nothing to rebuild).

Bitwise gate (`q36_k7.py`, Q35 K7 mechanism, 975 structures of `f120_run.structures()`, md5 of `-dump_gradient`):

| Mode | REF vs NEW, 975 x 2 single points | Missing |
|---|---|---|
| default | 0 differences | 0 |
| `off` | 0 | 0 |
| `false` | 0 | 0 |
| `any_neutral` | 0 | 0 |
| `any_q` | 0 | 0 |

`any_neutral` and `any_q` equal the default in 975 of 975 structures with NEW, as in Q35.

Scorecard (`scripts/revgfnff_scorecard.py`, NEW + mode vs REF431 b2, axes pa, holdout, sentinel, pt, sugar, bitwise, time;
output `test_cases/revgfnff_q36/scorecard/`): `q36_any_neutral.md` and `q36_any_q.md` equal `test_cases/revgfnff_scorecard/q35_any_neutral.md` and `q35_any_q.md` line for line, apart from the header (binary path, md5, date) and the wall-time rows; every axis is "=" as in Q35.

Test `cli_gfnff_38` rewritten for the kept modes (23 checks, all pass): default == off == legacy false (md5, radical pair and
ion pair); radical pair NH4 + H: `any_neutral`, `any_q` == rule off (1e-10 Eh), b2 - off = -151.43 kcal/mol; ion pair and the
positive controls P3 (NH4 + C3H5), P4 (NH4 + CH3): both modes == b2 (md5); `true`, `en`, `any`, `en_noparity_charged`,
`en_neutral` and an unknown name are errors whose output names `any_q`; FD gates (all coordinates, h = 1e-4 A):
`any_neutral` at NH4 + H 3.5e-9, `any_q` at P3 9.6e-9 Eh/A.

## B. The two structinv failures (plain `gfnff`)

Reproduced with REF: `allyl-fragment.wcpt18-ts6h2o` (spin 1) rotate |dE| 2.4e-14, max|g' - R g| 2.32e-5, fd 1.27e-5;
`formic-acid-water.proton-transfer-ts` rotate |dE| 1.3e-13, max|g' - R g| 3.66e-8. All other tests of both pass.

Both geometries have a mirror plane z = 0. In each, one inversion centre has two mirror-equal neighbours at exactly equal
distance (`CURCUMA_GFNFF_INVDBG`): allyl C1 with C3/C6, formic acid C1 with O7/O8.

Probe `q36_structinv_probe.py` (7 rotations about different axes, n = 7 per structure and arm; REF binary):

| Structure | Arm | max |dE| | max |g' - R g| | Rotations with swapped roles | Atoms with |dg| > 1e-9 | Richardson fd |
|---|---|---|---|---|---|---|
| allyl | default (xtb sort) | 1.1e-15 | 2.42e-5 | 3 of 7 | 1, 2, 3, 6 | 1.27e-5 |
| allyl | `inversion_sort_xtb false` | 1.1e-15 | 2.1e-15 | 0 of 7 | none | 4.2e-6 |
| allyl | `inversion_role_rule orbit` | 1.1e-15 | 2.1e-15 | 0 of 7 | none | 3.2e-9 |
| formic | default | 2.0e-15 | 3.66e-8 | 3 of 7 | 1, 2, 7, 8 | 5.3e-8 |
| formic | `inversion_sort_xtb false` | 2.0e-15 | 2.0e-15 | 0 of 7 | none | 5.3e-8 |
| formic | `inversion_role_rule orbit` | 2.0e-15 | 2.0e-15 | 0 of 7 | none | 5.3e-8 |

- The gradient difference sits only on the inversion centre and its three neighbours, and only in rotations where the
  role line changes. Every rotation that keeps the roles gives 1e-15.
- Breaking the tie by 1e-6 A in z (allyl C3, formic O7) gives 2e-15 over the same 7 rotations.
- So the energy is rotation invariant to 2e-15 Eh. The gradient is one of two one-sided gradients of a surface with a kink at
  the mirror plane. It is not a non-invariant energy component and not an analytic-vs-FD inconsistency of one branch.
- Which component: the inversion term. Switching only its role rule removes the effect. The other terms do not depend on
  the role assignment.

Kink signature, allyl atom 1 z, default arm (`q36_kink_check.py`): central-difference residual 1.27e-5 at h = 0.01, 0.005,
0.0025, 0.001 and 0.0002 A (n = 5 steps, independent of h). The roles at +h and -h differ, so the central difference averages the slopes of two branches. A kink gives a residual that does not shrink with h; a gradient error of one smooth branch would not either, but then `orbit` (same energy expression, smooth role rule) would keep it. With `orbit`, the central residual is below 5e-13 at every h. The
remaining 4.2e-6 fd value of allyl with `inversion_sort_xtb false` (atoms 5 z, 8 x) vanishes with `orbit` (7e-10). That is a
near-tie of the reference sort at C3/C6 within the FD window. It is below the 1e-5 limit and needs no entry.

Decision: one cause (n = 2 structures), small size. Three `known_deviations` added to `test_cases/struct_test_policy.json`,
each limit about 2x the measured maximum:

| Structure | Test | Measured | Limit |
|---|---|---|---|
| allyl-fragment.wcpt18-ts6h2o | rotate | 2.32e-5 (test rotation), 2.42e-5 (max of 7) | 5e-5 |
| allyl-fragment.wcpt18-ts6h2o | fd | 1.27e-5 (independent of h, n = 5) | 2.5e-5 |
| formic-acid-water.proton-transfer-ts | rotate | 3.66e-8 (max of 7) | 1e-7 |

The `rotate` entry also loosens the |dE| line of that test, since the script keys the limit by test name. The measured |dE|
values are 2.4e-14 and 1.3e-13. Both structures stay in the library and in the structinv run. The method `revgfnff` defaults to
`orbit` and is not affected.

## Tests

- `ctest -L structinv -j8` (release_m, after `cmake .`): 310 of 310 pass, including both entries above.
- `ctest -R "cli_gfnff_|gfnff_param" -j8`, CURCUMA = release_m/curcuma: 46 of 46 pass, `cli_gfnff_10_gpu_eeq_scope_flags`
  skipped (no GPU build, as in Q34/Q35).

## Not covered

- GPU: every mode but off is a counted CPU fallback, still never run; the CUDA plugin in `release_m_cuda` is ABI 50 and must
  be rebuilt for ABI 51.
- Whether pprcht or xtb have the same role swap at an exact tie was not checked (no reference binary run here). The kink is
  part of the reference inversion rule; `orbit` is the smooth alternative.
- The choice between `any_q` and `any_neutral`, and any preset change, remain operator decisions (TODO.md).
