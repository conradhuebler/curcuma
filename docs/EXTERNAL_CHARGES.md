# GFN-FF external atomic charges (`-gfnff.charge_source`)

🤖 AI-generated, ⚙️ machine-tested; human production testing pending. Methods `gfnff` and `revgfnff`, CPU.
Code: `GFNFF::initExternalChargeOptions()`, `prepareExternalCharges()`, `setMethodCharges()` in
`src/core/energy_calculators/ff_methods/gfnff_method.cpp`; side method in
`src/core/energy_calculators/qm_methods/gfnff_method.cpp`; PARAMs in `gfnff.h` (category "External charges").

## Purpose

The EEQ charges of GFN-FF are a model. This switch replaces them by given numbers (a file, or the
charges of another curcuma method at every geometry) so that the share of an error that comes from the
charges can be measured (charge oracle), or so that better charges can be used. The switch is a
mechanism; whether other charges improve a result is for the user to measure. Default `eeq`: nothing
changes (16 structures, gfnff and revgfnff, `-sp -dump_gradient` md5 equal to the build before).

## Switches

| PARAM | Default | Meaning |
|---|---|---|
| `charge_source` | `eeq` | `eeq`, `file` or `method` |
| `charge_file` | `""` | path (relative to the working directory) for `file` |
| `charges_method` | `gfn2` | method for `method` (`gfn2`, `gfn1`: Mulliken charges) |
| `charge_scope` | `all` | `all`, `phase2` (alias `coulomb`), `phase1` |
| `charges_rescale` | `false` | shift all charges equally when the sum is off by more than 1e-4 e (else error) |
| `charges_frame` | `-1` | list index in a per-structure file; set by the multi-structure `-sp` paths |
| `charges_fragment_project` | `none` | `none` or `eeq` (alias `integer`): fragment projection, see below |

The file name is `charge_file`, not `charges_file`: `charges_file` is already a `qmdfffit` PARAM, and a
flat `-charges_file` would not reach GFN-FF. Flat `-charge_source`, `-charge_file`, `-charge_scope` and
the dotted `-gfnff.<name>` forms work from `-sp`, `-opt`, `-md`, `-hessian`, `-confsearch`, and appear
in `-export_run`.

## File formats

- Text: one charge per line, or columns `index element q` (last column is q); `#` comments; a header
  line is skipped.
- JSON: `{"charges": [...]}`, optional `"charges_phase1": [...]` (Phase-1 charges for scope all/phase1;
  without it the same list is used for both phases); `{"charges": [[...], [...]]}` one list per
  structure of a multi-structure `-sp` input (count must match); the curcuma dump
  `charges_dump_N<atoms>.json` of `-gfnff.dump_charges true` is read directly (`q_phase1`, `q_phase2`).
- Checks: length = atom count, finite, sum = molecule charge within 1e-4 e; otherwise an error naming
  the file, the values and the difference.
- `scripts/make_charges.py dump|atomic|orca ...` writes such a file from a curcuma dump, a text column
  (`-dump_atomic_charges`) or an ORCA output (`--kind mulliken|loewdin|hirshfeld|chelpg`, last block).

## Where GFN-FF reads charges (map)

| Consumer | Charge set | dq/dx in the gradient | Code |
|---|---|---|---|
| Bond radii shrink in q-loop pass 2 | Phase 1 (pass-1 q_a) | no (topology) | `gfnff_method.cpp` `perceiveGeometricBonds` (qshift) |
| Hybridisation / carbene rule | Phase 1 | no | `gfnff_method.cpp` (`qa < -0.4`, `m_bond_qa`) |
| Bond parameters (r0, k) | Phase 1 | no | `getGFNFFBondParameters` (qa1/qa2) |
| Angle parameters | Phase 1 | no | `getGFNFFAngleParameters` (qa_center) |
| EEQ hardness dgam, width alpeeq | Phase 1 | no | `calculateDgamFull`, `calculateAlpeeq` |
| HB / XB detection and strength | Phase 1 | no | `detectHydrogenBondsNative`, `detectHalogenBondsNative` |
| D4 charge scaling (zeta) | Phase 1 | no | `m_d4_generator->setTopologyCharges` |
| BATM charge factor | Phase 1 | no | `ff_workspace_gfnff.cpp` `calcBATMImpl` |
| rev share caps (revgfnff) | Phase 1 | no | `ff_workspace_gfnff.cpp` `prepareShareCaps` |
| Coulomb pair term | Phase 2 | no (EEQ: stationary) | `ff_workspace_gfnff.cpp` `calcCoulombImpl`, Ewald `calcCoulombEwaldImpl` |
| Coulomb self term, -q chi(CN) | Phase 2 | explicit dchi/dCN (TERM 1b) | `ff_workspace.cpp` `postProcess` |
| SQE frac term (revgfnff sqe) | Phase 2 | no | `ff_workspace_gfnff.cpp` `calcSqeHardness` |
| ALPB solvation | Phase 2 | no | `GFNFF::calculationSingle` |

No term contains dq/dx: the EEQ gradient is the fixed-charge (Hellmann-Feynman) gradient. With
external charges this same gradient is the exact derivative of E(x; q fixed).

## Scopes

- `all`: Phase 1 and Phase 2 replaced. The Phase-1 charges are replaced in both q-loop passes, so
  they also set the bond-radius shrink. Charge oracle of the whole model.
- `phase2` (`coulomb`): only the Coulomb (and ALPB) charges; topology parameters stay EEQ. Phase 2 is
  read by Coulomb and ALPB only, so `coulomb` is the same scope. Exception: a charged multi-fragment
  system without projection. There the ensemble is off and Phase 1 uses the reference rule (whole
  charge on fragment 0), so bond, repulsion, dispersion and the Coulomb parameters dgam/alpeeq also
  differ from the EEQ run (BH76 `hoch3fcomp1`: 97 % of dE, n = 1). With `charges_fragment_project eeq`
  only the Coulomb term changes.
- `phase1`: only the topology charges; Phase 2 stays a geometric EEQ solve, which then uses dgam and
  alpeeq built from the external q_a.

## Fragment projection (`charges_fragment_project`)

GFN-FF solves both EEQ phases under one constraint per fragment (or charge group): the group sum is
the integer charge of the placement (0 for neutral fragments; for a charged system the reference rule
or one `frag_charge_model ensemble` variant). External charges know no fragments: gfn2 Mulliken
charges of a proton-transfer TS that GFN-FF sees as two fragments carry 0.29-0.56 e across them, and
the Coulomb energy then drops below the EEQ minimum (12/261 GMTKN55 structures, all with >= 2
fragments; down to -205.6 kcal/mol). `eeq` shifts the external charges inside every group g by one
constant, q_i + (Q_g - S_g)/n_g, so that each group sum S_g equals the EEQ constraint Q_g (the
smallest change that does so). The EEQ constraint values are the integer fragment charges, so
`integer` is an alias, not a second mode. With `eeq`:

- Phase 1 keeps the ensemble: every placement variant takes the given charges and projects them onto
  its own group charges (scope `all`: q_a in both q-loop passes; scope `phase2`: Phase 1 stays the EEQ
  of that variant), so `phase2` changes the Coulomb term only, also for charged multi-fragment systems.
- One fragment: nothing to project, bitwise the same as `none` (225/225 GMTKN55 structures).
- With `frag_charge_model reference` the projection is onto the reference placement (charge on
  fragment 0), which can be the wrong fragment, as for EEQ.
- The shift is a constant for given charges: the fixed-charge gradient stays exact (FD gate below).
  With `charge_source method` the projection is redone at every geometry.
- `-verbosity 2` prints the fragment count, the Phase-1 placement rule and the group sums before and
  after the projection (the master's placement; variant energies in the ensemble lines).

Measured (gfnff, gfn2 Mulliken, scope `phase2`, GMTKN55 subsets of the anomaly study, n = 261):
E - E(EEQ) < 0 in 12 structures with `none`, in 0 with `eeq` (the 12 range +0.33 to +11.70 kcal/mol;
`PArel/h2s2o72` +10.20). Identity: the EEQ dump (`frag_charge_model reference`) with `eeq` returns the
EEQ energy to 2e-15 Eh (35/35 multi-fragment structures, gfnff and revgfnff, scope `phase2`). Against
the ensemble it holds for the 29 neutral ones only: one dump holds one placement's charges, the other
placement's variant gets them shifted (5/6 charged differ, up to 31 kcal/mol). FD gate (h = 1e-3 A,
all 3N, perturbed charges with transfer, scopes `phase2` and `all`, 4 structures, gfnff and revgfnff):
max 3.0e-6 Eh/A (EEQ itself 2.1e-6 on the largest). Not tested: periodic cells, charge groups,
the continuous window (`frag_charge_s_max` > 1), metals, ROCm.

## Method source

`charge_source method` builds the side method once (`MethodFactory`, CPU), evaluates it at the start
geometry (these are also the Phase-1 charges) and again after every geometry change. Native gfn1/gfn2
return Mulliken charges. `eht` and the native NDDO methods (`pm3`, `am1`, `mndo`) return no charges in
this build and are refused. The force has no dq/dx of the method charges: it is an approximation,
the energy is not conserved in NVE MD and an optimiser follows an approximate force (warning in the
log). Cost: one side-method single point per geometry.

## Output

`-verbosity 1`: one line "external charges active - source, scope". `-verbosity 2`: source, file or
method, charge kind, scope, sums and the rms deviation from the EEQ charges of the set-up; for
`method` the time per evaluation. No files are written by the switch.

## Limits

- CPU only: with `-gpu cuda|rocm|vulkan` the calculation runs on the CPU method (counted fallback,
  `-gpu_strict true` stops); the device keeps its own EEQ.
- Refused with `-gfnff.rev_charge_model sqe`. Without projection `frag_charge_model ensemble` is
  switched off (the charges are given), so charged multi-fragment systems use the reference fragment
  rule for the parts that remain EEQ; with `charges_fragment_project eeq` it stays on. The topology
  cache (`.topo.json`) is neither read nor written.
- Scope `all`/`phase1` replaces q_a in both q-loop passes, so pass 2 shrinks the bond radii with the
  final instead of the pass-1 charges: `WCPT18/ts4` (gfnff) with its own EEQ dump differs from EEQ by
  0.147 Eh (pass 2 perceives 5 instead of 7 bonds; 1/35 multi-fragment structures; also without
  projection and in the build before it).
- Not tested: periodic cells, charged multi-fragment systems, ROCm, Vulkan, `topology_mode react`,
  metals, Hessian. Tested cases and numbers: AIChangelog entry of Nov 18, 2026 and the CLI test
  `cli_gfnff_12_external_charges`.
