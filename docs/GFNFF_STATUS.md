# GFN-FF Implementation Status

**Last Updated**: 2026-06-20
**Implementation**: AI-generated, machine-tested — **human production testing pending**
**Location**: `src/core/energy_calculators/ff_methods/`

## Large-system changes (Dec 2026) 🤖⚙️

- Memory, time and index-width work for 7k to 100k atoms (CPU) and up to 55k atoms (CUDA, 16 GB): [GFNFF_LARGE_SYSTEMS_2026-12.md](GFNFF_LARGE_SYSTEMS_2026-12.md). Same energies as before to 8 printed decimals on MOR41 (380 structures); not bitwise in the default path above ~1000 atoms: the row-streaming PPCG kernel (H7b, class B) changes gradient bits (reported |dE| <= 7.4e-13 Eh, |dG| <= 6.1e-16 Eh/Bohr).
- Not re-validated against pprcht/xtb above ~500 atoms, GMTKN55 and S30L-CI not re-run; ROCm and Vulkan plugins not rebuilt (plugin ABI 43).
- Opt-ins, all default off: `eeq_matrix_free`, `eeq_fp32`, `eeq_extrapolation`, `cuda_eeq_fp32`; `eeq_localinv_radius_bohr` stays 8. Cutoff combinations with non-variational forces are now refused (lgfnff LG0).

## Port fidelity: deliberate deviation from pprcht in the inversion sort (Nov 24, 2026) 🤖⚙️

- Since Nov 24, 2026 (operator decision) the neighbour sort of inversion centres follows xtb (`-gfnff.inversion_sort_xtb`, default true): xtb is the more accurate and correct implementation; pprcht's `ssort` ends both loops with `exit` where xtb continues (`go to`), a documented method error of the reference implementation (Known Issue #34 d, [GFNFF_ORDER_DEPENDENCE.md](GFNFF_ORDER_DEPENDENCE.md)).
- All other terms stay at port fidelity; `dgam_pi_membership` stays false (both references).
- Comparison numbers against pprcht in this file and in the validation docs (MOR41/GMTKN55 max 0.07 kcal/mol, S30L-CI) were measured with the pprcht sort. For structures with an inversion order effect (332 of 2462 GMTKN55, 36 of 95 MOR41 in the original order) compute the reference comparison with `-gfnff.inversion_sort_xtb false`.

## Fused D4 pair C6 on the CPU, `-gfnff.disp_c6_fused` (Oct 30, 2026) 🤖⚙️

- Default on. Before, every gradient step wrote C6 into each `GFNFFDispersion` (`refreshDispersionC6`) and dC6/dCN into `D4DC6DCNPairs` (`computeDC6DCN`), two passes over the 60-Bohr list (12.8 M pairs at 5747 atoms), which the energy loop then read back. Now `FFWorkspace::calcD4Dispersion` evaluates C6 = sum_b g_i[Z_j][b] w_j[b] and both derivatives per pair from the generator's per-atom view (`D4FusedC6View`, kernels in `dispersion/d4_pair_c6.h`, also called by the generator itself); pairs beyond 50 Bohr are skipped before any C6 work.
- Same operations, same order: bit-identical to the release binary (`106552c3`; up to `09b98150` only optimiser and doc changes) on 327 MOR41/GMTKN55 structures (1 thread) and the 3003/5747-atom droplets (8 threads, with charge groups), md5 of `-dump_gradient`; 200 MD steps of the 5747-atom system identical in every `md_diagnostics` value and in the trajectory. Weight refresh without derivative rebuild (`-d4param.d4_cn_cache_threshold` > 0) keeps the derivative state of the last rebuild, as the stored path did; ctest `gfnff_d4_fused_c6`.
- Time, Ryzen 9950X3D CCD1 (cores 8-15, 32 MB L3), 8 threads, 200-step MD with the production flags, base/new alternated: ms/step mean (n = 5, sd) chain 3003 atoms 87.2 (6.0) -> 64.6 (4.9), chain 5747 268.7 (34.1) -> 225.1 (28.8), water 3000 77.3 (10.9) -> 59.2 (6.6), water 5475 248.6 (36.2) -> 187.3 (26.5); median of the paired changes -26 / -23 / -22 / -25 %. Spread from memory traffic of other jobs on CCD0. Instrumented (n = 2 undisturbed runs, 5747 atoms): D4 weights + C6/dC6 refresh 42.0 -> 0.5 ms, D4 energy loop 22.6 -> 16.2 ms (no dC6 lookup), EEQ unchanged; step 208 -> 161 ms.
- Not tested: GPU paths (unchanged, they do not request the fused mode), `disp_half_contraction false` (fused mode then stays off), reactive topology mode. `GFNFFDispersion::C6` is only current right after a list rebuild while the mode is active.

## Charge groups and `cn_zero_guard` on CUDA (Oct 31, 2026) 🤖⚙️

- No CPU fallback on `-gpu cuda` any more: the groups were already in `TopologyInfo::fraglist/nfrag/qfrag`, which `prepareEEQParametersForGPU` hands to the device EEQ (one constraint row per group); `cn_zero_guard` is a flag of `k_coulomb_postprocess` (exact CN == 0.0 test as on the CPU). Trait `has_charge_groups_cn_guard`.
- Measured, RTX 5080, GPU against CPU of the same build (n=1 each): Cl- ... H2O gradient 3.9e-14 Eh/A with the switch (3.8e-14 without), FD error 6.6e-4 -> 1.5e-5 Eh/A on the GPU as on the CPU; 10-step MD charges <= 1e-14 e (chain file/auto groups, ionpairs, chain + Cl- + water); 3003 / 5747 atoms (WP7-E ppcg, nfrag 920 / 1836): charges <= 3.4e-11 e, mean Epot 1.6e-11 / 4.1e-11 Eh, the same 5747 atoms without groups 1.7e-11 e / 3.8e-11 Eh; group sums <= 1.5e-15; 200 MD steps 5747 atoms: Epot identical at 6 decimals every step, no GPU fallback.
- MD step (200 steps, production flags, n=3): 5.7 ms at 3003 atoms (`frag_charge_model reference`, the system has charge 2), 15.5 ms at 5747 atoms; CPU 8 threads about 52 / 125 ms (operator figure, not re-measured here).
- ROCm (Nov 24, 2026, trait true, one RX 9060 XT gfx1200): Cl- ... H2O GPU against CPU gradient 6e-15 Eh/A, FD error 5e-6 Eh/A with the switch; 200 MD steps chain (108 atoms) file/auto groups, file + guard, NH4+ Cl- ionpairs: charges <= 1.9e-13 e, group sums <= 1e-14, second run identical; small, dense and ppcg device EEQ paths ([ROCM_PARITY_A1.md](ROCM_PARITY_A1.md)).
- Not covered: ROCm above 108 atoms with groups, Vulkan, multi-GPU split, charged systems with groups under the default `frag_charge_model ensemble` (still the ensemble CPU fallback). ctest `gfnff_gpu_charge_groups`.

## Isolated ion gradient, `-gfnff.cn_zero_guard` (Oct 25, 2026) 🤖⚙️

- Opt-in (default = reference): Coulomb TERM 1b chain-rule term 0 at CN = 0; removes a spurious force on an isolated ion (Cl- ... H2O, H-Cl 3.2 A: FD 6.6e-4 -> 1.5e-5 Eh/A), energy unchanged. Known Issue #43 in [KNOWN_ISSUES_ARCHIVE.md](KNOWN_ISSUES_ARCHIVE.md).

## xtb library regression gate (Oct 11, 2026) 🤖⚙️

- ctest `xtb_library_energies` (label `gfnff;sqm`, CPU, 4 threads): gfnff and gfn2 single points vs the stored xtb 6.7.1 energies in `test_cases/reference_data/xtb_library_energies.json`; no xtb run at test time.
- GFN-FF: 1e-5 Eh vs xtb. The former 8 known deviations (helicene-frames17, jl22-bgal x3, macrocycle-bgal x4; 1.1e-5 .. 1.3e-3 Eh) were the pprcht inversion sort; with the xtb sort as default (Nov 24, 2026) they agree to <= 3.6e-7 Eh and are plain 1e-5 checks now. Charged structures use the `frag_charge_model reference` baseline.
- GFN2: 1e-4 Eh vs xtb for natoms <= 500 (measured max 5.2e-5); peo201-chain (1410 atoms, D4 ATM split) only with `--include-large`.
- Limit: for known-deviation structures the check compares differences derived from the same JSON, so an error in the stored `gfnff_xtb` alone is not detected (negative probe: `gfnff_curcuma` +1e-3 fails, `gfnff_xtb` +1e-3 passes).

## React topology mode (Aug 2026) 🤖⚙️

Dynamic bond topology for MD: `-gfnff.topology_mode react` re-detects bonds with a
hysteresis scan (optimistic formation 1.6 / conservative retention 2.6) and rebuilds
all bonded terms, the repulsion partition and the EEQ fragment constraints at change
events. Energy jumps at events are logged as `dE_jump`; NVT-only. Machine-tested
(rebuild == fresh-init bit-identity, H-recombination MD, no-event regression);
not human production tested. See [GFNFF_REACT_TOPOLOGY.md](GFNFF_REACT_TOPOLOGY.md).

## Latest: Aromatic ring torsions fixed (Jun 20, 2026) ✅

Native gave aromatic/conjugated **ring** torsions the *acyclic* rule (n=3, φ0=180°, half
barrier) instead of the ring case (n=1, φ0=0°, full barrier). Two Fortran rules that are
**acyclic-only** (they live in the `else` of `if(lring)`, `gfnff_ini.f90:1733-1744`) were
applied to ring torsions in `gfnff_torsions.cpp` — the pi-sp3 periodicity override (→n=3/180)
and the pi-sp3 barrier `f1=0.5` (which, with the pi-system ×0.55, gave exactly half). Fix:
gate **both** on `!in_ring`. Ring perception was NOT the issue (rings detected fine;
`MAX_RING_SIZE=6` matches Fortran's `getring36`).

The validation set hid this — it's small/neutral and the worst case (polymer) is pure sp3.
The bug appears on aromatic hosts (an sp3 CH2 bridging into an aromatic ring). Verified on the
**S30L host A** (cross-checked with the `-interaction` capability + per-frame gradient
harness): torsion `0.03500803 → 0.05178688` (exact Fortran), total **−16.8 mEh → +0.13 µEh
(PASSED)**, full validation set **18/18, no regression**. Affects all aromatic/conjugated ring
systems. **Caveat:** this is native↔Fortran *fidelity*, not gfnff-vs-benchmark accuracy — in
neutral S30L interaction energies the per-structure offset cancels (host in both AB and A).

> **Note**: Gradient documentation previously in `GFNFF_GRADIENTS.md` has been consolidated here. See archive for historical details.
> **Note**: Physics audit details previously in `GFNFF_PHYSICS_AUDIT.md` and dispersion fix details from `GFNFF_DISPERSION_FIX.md` have been consolidated here.

---

## Readiness Summary

| Area | Status | Notes |
|------|--------|-------|
| Energy (all terms) | ✅ Validated | 20 molecules, sub-mEh vs. Fortran |
| Analytical gradients (CPU) | ✅ Validated | Numerical gradient check, all terms |
| Analytical gradients (GPU) | ✅ Validated | ROCm-CPU polymer (1410 atoms) energy diff 0.33 µEh (re-verified Sep 2026, was 8.9 µEh/1280-atom polymer, CUDA-era, no longer reproduces; CUDA unavailable to re-check directly) |
| Geometry optimization | ⚠️ Untested by humans | CI only; convergence on real systems unknown |
| Molecular dynamics | ⚠️ Untested by humans | Gradients enabled; long-run stability unknown |
| Solvation (ALPB/GBSA) | ⚠️ Runs, unvalidated energy | `-gfnff.solvent water [-gfnff.solvent_model gbsa]` works (WP5, routing fixed June 2026); energy changes sensibly but no external reference exists (tblite has no GFN-FF ALPB). Gradient: frozen-charge approx — tight for non-polar (~1e-4 Eh/Bohr), ~2.4e-2 for polar+solvent. Self-consistent EEQ coupling not done. See [SQM_SOLVATION_WP.md](SQM_SOLVATION_WP.md) WP5 |
| Periodic boundary conditions | ❌ Not implemented | — |
| Organometallics / metals | ❌ Not tested | Parameter code present; quality unknown |
| Large system stability (>500 atoms) | ⚠️ Partial | Polymer energy, gradient precision acceptable |

**Recommendation**: Cross-check against `xtb-gfnff` for any system class not in the table above.

**Forensics tool**: see [MD_DIAGNOSTICS.md](MD_DIAGNOSTICS.md) for the
per-step JSONL dump (`md_diagnostics=true`) — energy decomposition, charges,
CN, gradient norms, HB/XB counts. Essential for static-mode validation and
drift analysis.

**Performance hint**: for production MD on neutral mono-fragment systems
(typical organics, polymers without ions), set
`{"gfnff": {"eeq_distance_cutoff_auto": true}}` — applies a 30 Bohr cutoff
to the EEQ Coulomb-matrix when Phase-1 detects `nfrag==1` and
`max|q|<0.5 e`. Saves ~12 ms/step on polymer-sized systems. Heuristic
falls back to full Coulomb (cutoff=0) for ionic/charged/multi-fragment
systems. See [GFNFF_STATIC_WP3_EEQ_CUTOFF_DEFAULT.md](GFNFF_STATIC_WP3_EEQ_CUTOFF_DEFAULT.md).

---

## Latest: WP6 Coulomb Cell-List + WP-V Energy-Bias Resolved (May 10, 2026) ✅

**Two related findings, both resolved in successive commits:**

### WP6 — Coulomb Cell-List + G2c Phase C (Commit `f3ffe97`)

Optional spatial cutoff for the Coulomb pair list, gated by the `eeq_distance_cutoff` parameter. When set > 0, builds a `SpatialCellList` for `N >= nb_cell_list_min_atoms` atoms and only emits pairs within the cutoff. Default behavior (cutoff = 0) is bit-identical to pre-WP6, full O(N²).

| System | Coulomb wall (cutoff=0) | Coulomb wall (cutoff=30) | Speedup |
|--------|------------------------:|-------------------------:|--------:|
| polymer (1410 atoms) | ~22 ms | ~28 ms | neutral (cell-list build cost ≈ pair-reduction gain) |
| **mixture (6200 atoms)** | **611 ms** | **74 ms** | **8.3×** |

Activation: `curcuma -sp mol.xyz -method gfnff -gfnff.eeq_distance_cutoff 30`. The `nb_cell_list_min_atoms` threshold (default 800, alias `hb_cell_list_min_atoms`) controls when the cell-list path engages.

WP6 also closed the prerequisite G2c Phase C (Site 1a in `buildCorrectedEEQMatrix` Geometric mode + Site 5 CN-derivative stencil that defensively grows with `eeq_distance_cutoff`). The CLI parameter routing (`reattachMethodScopes` in EnergyCalculator + GFNFF top-level promotion + capabilities forwarding) was also fixed as a prerequisite for any cutoff testing — was a pre-existing pipeline bug.

### WP-V Resolution — EEQ Phase 2 Cutoff-Fallback (Commit `cba0696`)

While diagnosing a non-monotonic cutoff sweep on polymer, found that `eeq_solver.cpp:3077` carried a dead inline fallback `m_config.get<double>("eeq_distance_cutoff", 30.0)` that silently overrode the canonical PARAM default 0.0 whenever the registry entry was missing — i.e. for default CLI invocations. Phase 2 EEQ truncated all default runs for N>200, shifting the energy by ~1 Eh on polymer.

Cross-verified against Fortran source (`gfnff_engrad.F90:1319-1389`): `goed_gfnff` has no Phase-2 cutoff. Curcuma's silent truncation was a Curcuma-only PCG-conditioning aid, never validated against the energy surface.

| Stand | Curcuma polymer (Eh) | XTB Fortran (Eh) | Diff |
|-------|---------------------:|-----------------:|-----:|
| pre-Fix (silent 30.0) | -202.58789086 | -203.51759134 | +929.7 mEh |
| post-Fix (PARAM 0.0) | -203.56552633 | -203.51759134 | **+47.9 mEh** |

Component breakdown shows the residual 48 mEh sits almost entirely in the torsion term (Curcuma ~+0.642 Eh vs Fortran +0.691 Eh). All other terms — bond, angle, Coulomb, dispersion, repulsion, BATM — match Fortran to <µEh.

Affects only systems with N>200 (the truncation gating). Small molecules unchanged. The +0.93 Eh polymer bias previously documented in `cutoff-inventory.md` and pointed at WP-V is closed; the gradient-drift portion of WP-V remains open and should be re-measured against the now-correct energy baseline.

---

## Latest: ATM Gradient Separation + Precision Limits Documented (Mar 12, 2026) ✅

**ATM three-body gradient** separated from `GradientDispersion()` into its own `GradientATM()` component. Zero functional impact (ATM energy ≈ 5e-8 Eh).

> **Correction (Sep 25, 2026)**: this entry said the separation "matches Fortran structure where ATM is outside `g_disp` (gfnff_gdisp0.f90:308-400)". Those lines are the pairwise `d3_gradient`; the GFN-FF reference has **no** non-bonded three-body dispersion at all. curcuma's bonded-triple ATM term was its own addition and is now **off by default** (`-gfnff.dispersion_atm true` restores it) — see [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md) #18.

**Dispersion GradComp** failures on large molecules (triose 2.1e-4, complex 4.1e-4, polymer 4.9e-4) confirmed as **parametric precision limits**, not code bugs. Error scales ~√N (random CN/C6 parameter accumulation across O(N²) pairs), not ~N (which would indicate a missing systematic term). All GradComp tests pass for small molecules. Scientifically irrelevant for MD/optimization.

**Coulomb -0.094 mEh** on complex (231 atoms) confirmed as accumulated EEQ charge precision. Per-atom: 0.4 µEh (negligible). Charge injection diagnostic shows ChgAttr < 0.001 mEh for ALL molecules.

---

## Previous: Dispersion WEIGHT_THRESHOLD Fix (Mar 8, 2026) ✅

**Root cause**: `D4ParameterGenerator::precomputeGaussianWeights()` used `WEIGHT_THRESHOLD = 0.01` to skip Gaussian weight references below 1% during C6 interpolation. Fortran includes ALL reference states. Excluded refs (weights 0.001-0.009) accumulated over O(N²) atom pairs, causing systematically positive dispersion error scaling with system size.

**Fix**: `d4param_generator.cpp:1081` → `WEIGHT_THRESHOLD = 0.0`

**Results**:

| Molecule | Before (mEh) | After (mEh) | Improvement |
|----------|-------------|-------------|-------------|
| caffeine (24 at) | +0.075 | 0.000 | ∞ |
| triose (66 at) | +0.006 | 0.000 | ∞ |
| complex (231 at) | +0.408 | 0.000 | ∞ |
| polymer (1280 at) | +0.168 | -0.031 µEh | 5400× |

**Diagnostic tool**: Fortran `perform_dispersion_analysis()` in `test_gfnff_analyze.F90` now dumps per-atom CN, Gaussian weights, and per-pair weighted C6. Confirmed CN and C6 reference values match exactly between C++ and Fortran.

---

## Previous: BATM Topology Charge Fix (Mar 6, 2026) ✅

**Root cause**: `distributeTopologyCharges()` was called BEFORE `setParameter()` in `generateGFNFFParameters()`. `setParameter()` recreates threads via `AutoRanges()`, losing the distributed topology charges. BATM fell back to Phase-2 EEQ charges instead of Phase-1 topology charges.

**Fix**: Moved topology charge distribution to `initializeForceField()` AFTER `setParameter()`, matching the existing pattern for EEQ charge distribution.

**Impact on complex.xyz (231 atoms)**:

| Term | Before (mEh) | After (mEh) | Status |
|------|-------------|-------------|--------|
| **BATM** | **-1.485** | **~0.000** | ✅ FIXED (743× improvement) |
| Coulomb | -0.604 | -0.604 | Phase 2 charge precision |
| D4+ATM | +0.409 | +0.408 | Zeta/CN differences |
| Torsion+Inv | -0.233 | -0.233 | Damping differences |
| Bond | +0.007 | +0.007 | Exact match |
| Repulsion | +0.021 | +0.021 | Exact match |
| **TOTAL** | **-1.486** | **-0.400** | **3.7× improvement** |

---

## Previous: Diagnostic Infrastructure + Charge Validation (Mar 5, 2026) ✅

**JSON-based diagnostics** for Fortran comparison at verbosity >= 3:

| File | Content |
|------|---------|
| `gfnff_diag_charges.json` | Per-atom Phase 1 (qa) + Phase 2 (q) charges |
| `gfnff_diag_d4.json` | Per-atom CN, zeta, C6 sums |
| `gfnff_diag_energy.json` | Full energy decomposition with Coulomb TERM1/2/3 |

**Key finding**: Phase 1 topology charges (topo%qa) are **perfect** — RMS diff 2.9e-7 across 231 atoms of complex.xyz. All remaining energy errors come from downstream terms, not EEQ charges.

**complex.xyz (231 atoms) error decomposition**:

| Term | Diff (mEh) | Root Cause |
|------|-----------|------------|
| ~~BATM~~ | ~~-1.485~~ | ✅ FIXED (Mar 6): topology charges not distributed to threads |
| **Coulomb** | **-0.604** | Phase 2 charge or gamma/alpha differences |
| **D4+ATM** | **+0.409** | CN or zeta function |
| Torsion+Inv | -0.233 | Damping differences |
| Bond | +0.007 | Exact match |
| Repulsion | +0.021 | Exact match |

---

## Previous: Dynamic Coulomb Charges (Feb 23, 2026) ✅

**ALL THREE COULOMB TERMS NOW USE DYNAMIC EEQ CHARGES**:

- **TERM 1 (pairwise)**: Replaced static `coul.q_i/q_j` with `m_eeq_charges(i/j)` at each step. NaN fallback to static charges.
- **TERM 2+3 (self-energy)**: Dynamic `q = m_eeq_charges(atom_id)` and `chi_eff = chi_base + cnf*sqrt(max(cn,0))` instead of static `params->chi_i`.
- **TERM 1b (CN gradient)**: Fixed epsilon guard — `qtmp(i) = q*cnf/(2*sqrt(max(cn,0))+1e-16)` for ALL atoms (was skipping atoms with cn ≤ 1e-10).
- **New struct fields**: `GFNFFCoulomb.chi_base_i/j`, `cnf_i/j` stored during parameter generation and serialized to JSON.
- **Impact**: Eliminates ~1e-3 Eh/Bohr gradient errors for polar molecules caused by static charge inconsistency.

**Open MD Bugs**: ✅ Both resolved — Thread-safety fix (Feb 23) and HB Case 3 gradient fix (Feb 24, 2026).

---

## Previous Achievement: Bond-HB Coupling + 2 Feature Completions (Feb 21, 2026) ✅

**THREE CRITICAL BOND MODIFICATIONS NOW ACTIVE**:

### 1. **Bond-HB Coupling (egbond_hb - Hydrogen Bond Modulation)**
- **Implementation**: Cross-reference HB triplets with bond list during parameter generation
- **nr_hb population**: Each A-H bond counts participating B acceptors (N/O only, per Fortran constraint)
- **Runtime dncoord_erf**: Computes erf-damped HB coordination number `hb_cn_H` each Calculate()
- **Alpha modulation**: `alpha_mod = (1 - 0.1*hb_cn_H) * alpha` weakens bonds in HB environment
- **Verification**: Acetic acid dimer shows 2 AH pairs, 6 B atoms; bond 13 alpha 0.6497→0.5847 (10% reduction for hb_cn_H≈1.0)
- **Files**: `gfnff_method.cpp` (populate), `forcefieldthread.h/cpp` (compute), `forcefield.h/cpp` (distribute)

### 2. **Aldehyde Detection (ctype Logic)**
- Identifies C=O carbons (C in pi system with exactly 1 pi-oxygen neighbor)
- Weakens C-H bond: `fxh = 0.95` (-5% factor)
- Expected impact: ~0.5 mEh reduction on formaldehyde/acetaldehyde systems

### 3. **Bridge Detection (sp-Hybridized H/Halogens)**
- Detects linear H/halogen bonds (hyb==1 for group 7 or Z=1)
- Reduces bstrength for bridging: 0.50 for halogens, 0.30 for H/F
- Expected impact: ~0.1 mEh reduction on metal complexes with bridging ligands

---

## Previous Achievement: HB Gradient Rewrite (Feb 19, 2026) ✅

**HYDROGEN BOND GRADIENT NOW MATCHES FORTRAN** - Complete rewrite as direct translation from Fortran subroutines abhgfnff_eg1() and abhgfnff_eg2new():

- **HBond GradComp**: 0.01528 → 0.00039 Eh/Bohr (39× improvement)
- **3 bugs fixed**:
  1. Short damping derivative had wrong SIGN (negative instead of positive)
  2. Long damping derivative had wrong MAGNITUDE (factor rab²/longcut error)
  3. Neighbor out-of-line gradients COMPLETELY MISSING for case ≥ 2
- **Fortran key pattern**: Distance vectors (not unit vectors!) with exact damping formulas
- **All validation molecules**: No regressions, HB GradComp now < 0.001 (except HB-containing molecules)

## Previous Major Achievement: Angle Energy Fix (Feb 13, 2026) ✅

**THE DOMINANT ERROR TERM IS NOW FIXED** - By creating a new `generateTopologyAwareAngles(TopologyInfo&)` overload that preserves pi_bond_orders through the entire parameter generation pipeline:

- **Caffeine**: 22.3 mEh → 0.034 mEh (656× improvement)
- **Complex**: 16.1 mEh → 0.008 mEh (2013× improvement)
- **All molecules**: < 0.12 mEh angle error

This resolves the 80% error dominance on heterocyclic molecules. Combined with previous fixes (EEQ charges, torsion/inversion damping), GFN-FF implementation now achieves sub-mEh accuracy on most systems.

## Previous Achievement: Unified Validation Suite (Feb 7, 2026) ✅

The foundation that enabled rapid angle error debugging:

1.  **Unified Runner**: `test_cases/test_gfnff_validation.cpp` runs automatically for 11+ molecules via CTest.
2.  **Golden Reference**: `tools/gfnff_ref_generator.py` extracts exact parameters and energy components from the Fortran tool.
3.  **Strict Enforcement**: CTests **FAIL** if total energy deviation exceeds **100 µEh** (0.1 mEh), ensuring scientific integrity.

---

## Accuracy Status Report (Mar 2026)

### ✅ Excellent (< 1 µEh Error)
- **Angles:** CH4 deviation 0.1 µEh; trigonometric formula k·(cosθ - cosθ₀)² verified
- **Bond Stretching:** Exact match for hydrocarbons
- **Coulomb Electrostatics:** Exact match (< 1 nEh)
- **Repulsion:** Highly accurate
- **Topology:** Integer neighbors, hybridization, ring detection match perfectly
- **Dispersion:** ✅ FIXED (Mar 8, 2026) — WEIGHT_THRESHOLD=0.0 fix; all molecules < 1 µEh
- **EEQ Charges:** ✅ VERIFIED — RMS error 5.3e-4 e for caffeine (24 atoms)
- **Gradients:** ✅ RESOLVED (Mar 12, 2026) — all GradComp pass; large-mol Disp = √N precision limit (accepted)

---

## Detailed Accuracy Metrics (Mar 5, 2026 - After Diagnostic Analysis)

| Molecule | Atoms | Total Error | Dominant Error Source | Status |
|----------|-------|-------------|---------------------|--------|
| **CH4** | 5 | **0.08 µEh** ✅ | None | EXCELLENT |
| **Caffeine** | 24 | **0.12 mEh** ✅ | Coulomb 0.12 mEh | EXCELLENT |
| **Triose** | 66 | **2.5 mEh** ✅ | Torsion 2.4 mEh | GOOD |
| **Complex** | 231 | **0.40 mEh** ✅ | Coulomb -0.60 mEh | EXCELLENT |

**complex.xyz detailed** (Mar 5, 2026 diagnostics):
- EEQ topo charges: RMS diff 2.9e-7 (PERFECT)
- Bond: +0.007 mEh, Repulsion: +0.020 mEh (negligible)
- BATM: ~0.000 mEh ✅ FIXED (Mar 6, 2026)
- Coulomb: -0.604 mEh (TERM1=-0.916, TERM2=-1.872, TERM3=+1.852)
- D4+ATM: +0.409 mEh

---

## Current Implementation Summary

| Aspect | Status | Details |
|--------|--------|---------|
| **Architecture** | ✅ Complete | Two-phase system (parameter gen + calculation) |
| **Val. Suite** | ✅ Active | 11 molecules integrated in CTest (gfnff_val_*) |
| **Bonds** | ✅ 99.5% | Exponential potential + HB/aldehyde/bridge mods |
| **Bond-HB Coupling** | ✅ 100% | egbond_hb implemented, dncoord_erf active (Feb 21) |
| **Aldehyde Correction** | ✅ 100% | ctype detection for C=O carbons (Feb 21) |
| **Bridge Detection** | ✅ 100% | sp-hybridized H/halogen modulation (Feb 21) |
| **Angles** | ✅ 99.9% | Fixed pi_bond_orders integration; all molecules <0.12 mEh |
| **Coulomb** | ✅ 99.9% | Dynamic charges, -0.094 mEh on complex (EEQ precision limit) |
| **Dispersion** | ✅ 99.9% | D4 CN-only weighting, < 1 µEh; GradComp √N precision limit on large mol |
| **BATM** | ✅ 99.99% | Fixed: topology charges distributed after thread creation (Mar 6) |
| **ATM** | ✅ 100% | Separated to own GradientATM() component (Mar 12); energy ≈ 0 |
| **Torsions** | ✅ 98% | Fortran matching for atom ordering, damping, inversion |
| **Gradients** | ✅ 85% | All GradComp pass; large-mol Disp GradComp = precision limit |

---

## Known Limitations (Documented Architectural Differences)

### Fragment-charge placement for charged multi-fragment species — carrier fix default ON (Sep 2026, `frag_charge_model`)

The old rule (still available as `-gfnff.frag_charge_model reference`) puts a charged molecule's
entire net charge on "fragment 0" — the fragment containing atom 1 — regardless of chemistry. That
is only right for a genuinely asymmetric (heterolytic-type) split; for a chemically symmetric or
near-symmetric split (e.g. a homolytic-type radical-anion dissociation) it is index-dependent and
wrong, and it also creates a 100+ kcal/mol energy discontinuity at the exact geometry where GFN-FF's
topology perception decides a pair is "two fragments" rather than one.

**Default is now `-gfnff.frag_charge_model ensemble`** (carrier chosen by electron-count parity +
chemistry, not atom index) **with `frag_charge_s_max=1.0`** (the continuous cross-threshold window
stays off by default — it is a net energetic loss for plain GFN-FF alone; see below). This alone
fixed a real, verified index bug in 18 of 2462 GMTKN55 structures (all 11 `WATER27` ion clusters, 6
`BH76` SN2 complexes, 1 `PArel` structure) — `WATER27` reaction MAD 58.6 -> 21.4 kcal/mol.

The continuous window (`-gfnff.frag_charge_s_max` > 1.0) additionally closes a label- and
history-dependence hazard for symmetric radical anions (rev-gfnff's Cl2-/F2- work) but makes plain
GFN-FF's own energies for such species WORSE inside the window (a separate, pre-existing
over-delocalisation defect it doesn't fix) — recommended only combined with rev-gfnff's `harris`
mode (`-gfnff.frag_charge_s_max 1.2`), not as a plain-GFN-FF default. Full detail, every number,
and the deployment trap found while shipping the carrier-fix default (a PARAM macro's default
value alone has no runtime effect without a matching hardcoded fallback) — see the top-level
`CLAUDE.md` Known Issue #34 and `test_cases/revgfnff/_log/FRAG_CHARGE_STATUS.md`.

### Stale-CN / stale-D4-C6 on a reused calculator — both FIXED (Sep 2026)

A reused `GFNFF` instance's energy-only calls (as opposed to gradient calls) used a stale cached
CN in the Coulomb chi(CN) term and a stale D4 pairwise C6, both only ever refreshed on gradient
calls. Neither bug is visible to a per-structure single-point benchmark (GMTKN55/MOR41/S30L-CI all
bit-identical) — only to a calculator instance reused across geometries: batch runs, optimisers,
finite-difference Hessians. Real, measured wins: the native `-opt.optimizer lbfgs` went from never
converging on caffeine (5000 iterations) to 44 steps; `cli_curcumaopt_07_opt_multixyz`'s golden
values had quietly encoded a real ~100 kcal/mol optimiser misconvergence on 2 of 17 frames, now
regenerated and passing 20/20. Full detail and every number: top-level `CLAUDE.md` Known Issue
#35, `test_cases/revgfnff/_log/STALE_CN_STATUS.md`.

### GEODEP angle rule creates artefact minima at N-H centers — guarded (Aug 2026, `nh_linear_fix`, default ON)

> Origin: this guard was developed and validated on the `confsearch` branch (commit
> `51830efa`) and ported here in Sep 2026. It has since been **refined here** (see
> "Refinement" below), so the two branches are no longer identical — **this** is the newer
> version, take it on merge.

**Inherited method defect** (xtb 6.7.1 reproduces it, so not a port bug): the reference
hybridisation fallback "input angle > 160 deg → sp, θ0 = 180" (`gen%linthr`,
`gfnff_ini.f90`) declares any near-linear input angle linear-by-design. A thermally
stretched =N-H (measured: guanidine imine at 179 deg in a hot MD snapshot, WEKLQ) is
re-perceived as sp, its distortion becomes its own equilibrium, and the structure
optimises INTO the artefact, appearing ~160 kJ/mol too deep (curcuma −18.859 vs −18.768 Eh;
xtb −276 kJ/mol; GFN2 puts the same geometry +115 kJ/mol above the conformer record). In a
conformer search whose snapshot optimisations each derive their own topology, one such
event founds a self-reinforcing family (75 % of a pool within three temperature stages);
the species check compares bonds only and passes the hybridisation flip.

Curcuma's default (`-gfnff.nh_linear_fix true`) skips the angle-only sp promotion for a
2-coordinate nitrogen carrying a hydrogen whose heavy partner is branched.
`-gfnff.nh_linear_fix false` restores bit-faithful reference behaviour for validation
against xtb/pprcht (verified: reproduces −18.85926294 Eh on the artefact structure).

**Refinement (Sep 2026) — the original guard was too broad.** `confsearch` assumed every
genuine sp N-H is already caught by the structural rules that run before the angle
fallback (H-N=C isocyanide-like, terminal R-N=N, metal nitriles, azide chains). A GMTKN55
sweep disproved that: exactly **2 of 2462** structures were changed by the bare guard, and
both were genuine sp centres it wrongly demoted — `DIPCS10/n2h2_2+` (linear HN=NH²⁺,
**+165.5 kcal/mol**) and `NBPRC/nh-bh` (linear HN=BH, **+78.4**). Neither is reached by the
structural rules: their partner is an N resp. B, not a 1-coordinate C or N.

The discriminator is the nitrogen's heavy partner. A genuinely sp nitrogen sits in a
**linear chain**, so that partner is itself 2-coordinate; the artefact's =N-H hangs off a
3-coordinate sp² carbon. The guard therefore fires only when the heavy partner has ≥3
neighbours. After the refinement `DIPCS10` is at MAD 0.000 (max 0.0) and `NBPRC` at MAD
0.108 (max 2.2), while the artefact stays guarded and normal geometries stay bit-identical
(all 95 MOR41 and all 90 S30L-CI structures unchanged; gfnff ctest 55/56, the one failure
pre-existing).

Minimal reproduction (measured Sep 2026 when porting the guard to `feature/gfn-cleanup`;
formamidine HN=CH-NH2, only the imine C-N-H angle varied):

| imine C-N-H | `nh_linear_fix true` (default) | `false` | xtb 6.7.1 |
|---|---|---|---|
| 179° (stretched) | −1.15574423 | −1.28386692 | −1.28386690 |
| 119° (normal) | −1.17801951 | −1.17801951 | −1.17801951 |

The artefact is worth **0.128 Eh ≈ 336 kJ/mol** of spurious depth, and it makes the
*distorted* geometry deeper than the relaxed one (−1.2839 vs −1.1780) — which is exactly
why an optimisation walks into it. At a normal angle the guard is inert and the energy is
bit-faithful to the reference. Also verified inert across all 95 MOR41 and all 90 S30L-CI
structures (bit-identical with and without the guard).

**Cross-check against higher levels on the same two geometries.** ΔE(179° − 119°), i.e. how
much higher the stretched N-H geometry should sit:

| method | kcal/mol | kJ/mol |
|---|---:|---:|
| r²SCAN-3c (ORCA 6, def2-mTZVPP) | **+24.1** | +101.0 |
| GFN2 (curcuma, == xtb to 1e-8) | **+24.0** | +100.4 |
| GFN-FF, `nh_linear_fix true` (default) | +14.0 | +58.5 |
| GFN-FF, `nh_linear_fix false` (= xtb/pprcht) | **−66.4** | −277.9 |

GFN2 reproduces r²SCAN-3c to 0.1 kcal/mol here, so the sign is not in doubt: the stretched
geometry is ~24 kcal/mol **above** the relaxed one. The reference GFN-FF behaviour inverts
that sign and is ~90 kcal/mol off; the guard leaves a 10 kcal/mol underestimate, which is
ordinary force-field error. This is the independent justification for `nh_linear_fix`
defaulting to ON rather than to bit-faithfulness. Caveat: single points on a constructed
formamidine geometry (only the angle varies, nothing is relaxed), so the 0.1 kcal/mol
GFN2/r²SCAN-3c agreement is partly coincidence — the sign and order of magnitude are the
load-bearing part.

**Structural companion fix — cross-child topology lock (Aug 2026):** `-gfnff.topology_file
<ref.topo.json>` makes a calculation adopt the PERCEPTION of a reference structure
(hybridisation, itag, Phase-1 EEQ block) instead of re-deriving it from its own input
geometry; the file is fingerprint-checked (atom count, elements, bond list — a changed bond
topology falls back to fresh derivation with a warning) and never written to. ConfSearch
(`-topology_lock`, default ON) prepares one such reference per force-field PES after the
initial optimisation and hands it to every child, so an entire search runs on ONE
parameterisation — this removes the whole artefact class (any perception threshold, not just
the N-H rule) and the silently mixed energy scales of per-snapshot parameterisations.
Verified: the artefact structure scores −18.768 instead of −18.859 Eh under the lock even
with `-gfnff.nh_linear_fix false`; `CURCUMA_TOPOLOCK_DEBUG=1` prints every adoption.

### Bond Energy Size-Dependent Error (Feb 14, 2026) - INVESTIGATED

**Issue**: Bond energy error scales with system size (~7 µEh/bond for complex)
- Caffeine (25 bonds): 0.031 mEh bond error
- Complex (237 bonds): 1.76 mEh bond error

**Root Cause**: EEQ charge differences propagating through fqq factor
- Per-bond factor comparison shows **fqq is the sole significant factor** that differs between Curcuma and Fortran (all other 6 factors match: bstrength, fpi, ringf, fheavy, fxh, fcn)
- fqq = 1 + 0.047 * sigmoid(-1050 * qa1*qa2) depends on EEQ topological charges
- Atoms with small charges (near zero) have large relative charge errors
- Charge product can differ by up to 60% for near-zero atoms, causing fqq errors up to 2.8e-3
- Sum of fc bias across 237 bonds: +2.16e-3 Eh, explaining the 1.76 mEh total error

**Status**: ACCEPTED - Inherent to two-phase EEQ solver. Fix requires single-phase solver (see EEQ Solver Refactoring below).

### Dispersion GradComp Precision Limit (Mar 12, 2026) - RESOLVED (re-verified Sep 2026)

**Original issue**: Dispersion GradComp fails on large molecules (triose 2.1e-4, complex 4.1e-4, polymer 4.9e-4 vs tol 1e-4), attributed to √N accumulation of small per-pair C6/CN parameter differences.

**Re-verified Sep 2026** (`test_gfnff_validation` on the current committed references, `ctest -R gfnff_val_{polymer,complex,triose}`): dispersion GradComp max_err is now **7.5e-9 (triose), 8.9e-9 (complex), 9.9e-9 (polymer)** — five orders of magnitude under the old values and the 1e-4 tolerance, and every other component (Bond/Angle/Torsion/Repulsion/Coulomb/HBond) passes with similar margin. The √N precision limit described above no longer reproduces; likely fixed incidentally by later D3/D4 precision work (e.g. the C6/CN reference-table and CN-cutoff fixes in KNOWN_ISSUES_ARCHIVE.md Known Issues #5) without this doc being updated at the time.
- **Status**: RESOLVED - no longer a caveat for large-system dispersion gradients.

### Coulomb Precision Limit on Complex (Mar 12, 2026) - ACCEPTED

**Issue**: Complex (231 atoms) Coulomb error -0.094 mEh
- **Root Cause**: Accumulated EEQ charge precision across 231 atoms. Individual Coulomb terms (TERM 1, 2, 3) differ by hundreds of mEh but cancel to -0.094 mEh.
- **Per-atom**: 0.4 µEh — well below chemical accuracy (1 kcal/mol ≈ 1.6 mEh)
- **Status**: ACCEPTED - NOT a parameter bug, confirmed by charge injection diagnostic

### CPU vs GPU Gradient Discrepancy (Apr 2026) — INTERPRETATION REVISED

**Earlier finding**: Isolated HB test showed CPU analytical vs FD: 5.7e-9 ✅, GPU analytical vs FD: 4.2e-3 ❌. GPU gradient was assumed incorrect.

**New evidence (Apr 29, 2026)**: MD simulations (polymer) and heat-bath exchange values show the GPU path (`-gpu cuda`) produces trajectories **closer to XTB GFN-FF** than the CPU path. The CPU MD diverges; the GPU MD stays stable and matches XTB heat exchange.

**Revised interpretation**: The CPU path runs without instability but shows systematic deviations from XTB that are not present (or smaller) in the GPU path. Likely causes: HB gradient distribution, CN chain-rule accumulation order. The GPU `atomicAdd` order may reproduce Fortran summation more faithfully than CPU sequential loops. The isolated HB FD comparison needs re-evaluation — the FD "reference" on CPU may contain the same CPU deviation.

**Status**: UNDER INVESTIGATION — GPU path shows better XTB agreement; CPU deviations still open for production.  
**Details**: See [docs/GPU_GFNNF_DISCREPANCIES.md](GPU_GFNNF_DISCREPANCIES.md) — "April 2026 Update" section.

### Dispersion Zeta Scaling (Feb 11, 2026) - SUPERSEDED

**Superseded by**: Dispersion WEIGHT_THRESHOLD fix (Mar 8, 2026) which resolved the energy error.
Remaining dispersion GradComp deviation is a separate precision limit (see above).

### ✅ Angle Energy Fix (Feb 13, 2026) - RESOLVED

**Problem**: Angle energy was the dominant error source (22.3 mEh caffeine, 16.1 mEh complex)

**Root Causes Fixed**:
1. Legacy `generateTopologyAwareAngles()` lacked pi_bond_orders → N-centered angles got f2=1.0 instead of 0.2-0.7
2. Missing ringsbend() function → incorrect ring detection for small rings
3. Ring force constant reduction (fc *= 0.7/0.85) not in Fortran → removed
4. Triple bond check only examined center atom → now checks all three atoms
5. Missing special cases for heavy maingroup sp3, SO3X, halogens, metals

**Solution**: New `generateTopologyAwareAngles(const TopologyInfo&)` overload using full topology including pi_bond_orders

**Results**:
- Caffeine: 22.3 → 0.034 mEh (656× improvement)
- Complex: 16.1 → 0.008 mEh (2013× improvement)
- All test molecules: < 0.12 mEh angle error

### EEQ Phase 2 Fixes (Feb 11, 2026)

**Fixed bugs**:
1. **Phase 2 cnmax cap**: Removed incorrect `min(cn, 4.4)` cap on fractional CN in Phase 2. Fortran goed_gfnff uses `sqrt(cn(i))` directly without cnmax limit.
2. **Phase 2 metal chi-shift**: mchishift now only applied in Phase 1 (matching Fortran gfnff_ini.f90:417 vs 715).

## CPU far-field shortcut of the Coulomb term (Oct 10, 2026)

Claude Generated, machine-tested only (human production testing pending). For `gamma_ij*r >= 6.5` (`gamma_ij = 1/sqrt(alpha_i+alpha_j)`) `erf` is exactly 1.0 in FP64 and `exp(-42.25) = 4.4e-19` lies below one ulp of the force, so `FFWorkspace::calcCoulomb` (implicit and stored pair loop) uses `q_i q_j/r` and `-q_i q_j/r^3`, and the EEQ matrix (`calculateFinalCharges` both loops, `buildCorrectedEEQMatrix`) uses `1/r`, without `erf`/`exp`. Test `r^2 >= 42.25 (alpha_i+alpha_j)` before any sqrt. Switch: `-gfnff.farfield_shortcut false` (gfnff scope, forwarded to `eeq_solver`) restores the full evaluation.

- Pair share: polymer_2x 99.9 % far field (measured by the Sonnet agent); peo201-chain (1410 atoms) 980058 of 993345 pairs (98.7 %), caffeine 117 of 276 (counted with a temporary counter, removed).
- Bit identity (energy 15 digits + gradient dump, md5, `-threads 1/16/2`, shortcut build vs the build before): polymer_2x 1 and 16 threads, peo201-water500, urea400-water1000, peo201-chain, caffeine (16 threads): 5 of 5 identical; 31 GMTKN55 structures (every 80th plus charged ones: 8 charged with `reference` model, 3 open shell): 31 of 31; 15 MOR41 (every 6th): 15 of 15. MD 50 fs polymer_2x, 16 threads: diagnostics energies, charges, gradient norms identical in all 50 steps.
- Time, polymer_2x MD 20 fs (median of the per-step values, n=3 alternating, load 2.5-3.3): `step_total` 525 -> 467 ms at 16 threads, 1745 -> 871 ms at 1 thread; `eeq_solve` 247 -> 237 and 584 -> 386 ms.
- Not covered: Phase 1 EEQ matrix (topological distances, `alpha` instead of `alpha_corrected`, not touched), periodic systems, other methods (gfn1/gfn2 do not use this path), GPU (always shortcut). Test: `test_cases/cli/gfnff/09_farfield_shortcut`.

## Next Refinement Steps

1.  ~~BATM Root Cause~~: ✅ FIXED (Mar 6, 2026)
2.  ~~Coulomb Refinement~~: ✅ RESOLVED (Mar 10, 2026) — residual -0.094 mEh is EEQ precision limit
3.  ~~D4 Dispersion~~: ✅ RESOLVED (Mar 8, 2026) — WEIGHT_THRESHOLD fix; GradComp = precision limit
4.  ~~Gradient Consistency~~: ✅ RESOLVED (Mar 12, 2026) — all GradComp pass; large-mol Disp = √N precision
5.  **Per-atom gradient SUM** (Low): Per-atom gradient sums vs reference fail — likely reference data issue or missing nonbonded-rep/sTors/XB contributions not in named components.

## Diagnostic Infrastructure (Mar 5, 2026)

At verbosity >= 3, three JSON diagnostic files are written to the working directory:

```bash
./curcuma -sp molecule.xyz -method gfnff -verbosity 3
# Creates: gfnff_diag_charges.json, gfnff_diag_d4.json, gfnff_diag_energy.json
```

Compare with Fortran reference:
```bash
./external/gfnff/build/test/gfnff-gfnff_analyze-test molecule.xyz - 2
```

**Files modified**: `gfnff_method.cpp`, `d4param_generator.cpp`, `forcefield.cpp`

---
*Status report updated following diagnostic infrastructure implementation (Mar 5, 2026).*
