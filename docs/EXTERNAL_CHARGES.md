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
  read by Coulomb and ALPB only, so `coulomb` is the same scope.
- `phase1`: only the topology charges; Phase 2 stays a geometric EEQ solve, which then uses dgam and
  alpeeq built from the external q_a.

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
- Refused with `-gfnff.rev_charge_model sqe`. `frag_charge_model ensemble` is switched off (the
  charges are given), so charged multi-fragment systems use the reference fragment rule for the parts
  that remain EEQ. The topology cache (`.topo.json`) is neither read nor written.
- Not tested: periodic cells, charged multi-fragment systems, ROCm, Vulkan, `topology_mode react`,
  metals, Hessian. Tested cases and numbers: AIChangelog entry of Nov 18, 2026 and the CLI test
  `cli_gfnff_12_external_charges`.
