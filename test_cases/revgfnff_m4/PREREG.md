# M4 PREREG (Dec 22, 2026, written before any src change or measurement of M4)

Two defects from M3 (docs/REV_GFNFF_M3_CPU_CUDA_MD_2026-12-22.md, TODO.md section 1).

## Defect 1 (CUDA): stale "reusing cached CPU charges"

Hypothesis: `GFNFF::areEEQChargesCurrent()` compares the geometry key `m_last_eeq_geometry` (set by host solves only),
while `m_charges` is overwritten by device solves (`storeChargesFromGPU`) without touching the key. A reused CUDA
calculator returning to the last host-solve geometry therefore reuses device charges of another geometry.
Refuted if, after a device solve at f1, the key no longer equals the set-up geometry, or if the call-3 charges with the
shortcut differ from the call-2 charges (M3: they are equal).

Acceptance (structures caffeine 24, peo201-chain 1410, water216-box 648, diamond 2035 of M3, script `selfc.sh` with
f0, f0 + 0.02 A noise, f0 on one reused calculator, n = 1 run each):
- CUDA E(f0, call 3) - E(f0, call 1) <= 1e-10 Eh and max |q(call 3) - q(call 1)| <= 1e-10 e on all 4.
- CPU numbers unchanged against the M3 build (the fix must not touch the CPU path; diamond CPU stays 9.58e-6 until
  defect 2 is handled).
- Regression ctest (label gpu, SKIP 77 without a device) fails on the unfixed build and passes on the fixed build.
- FD gate (energy/gradient code path touched): `-dump_gradient` vs central differences of `-sp` energies on 2
  structures with `-gpu cuda`, max |dg| <= 1e-6 Eh/A (the usual gate of the FD scripts).

## Defect 2 (CPU): second-call Phase-2 EEQ differs from the set-up Phase 2 on the diamond crystal

Plan: instrument the two Phase-2 call sites (set-up, around gfnff_method.cpp:2470; per call, around 15767) with
temporary dumps of every input (CN vector, topology input / cached topology, fragment assignment, charge groups,
constraints, cell data) and diff them for the diamond and one molecule; remove the dumps afterwards.
Decide which path is right by the reference (pprcht/gfnff in external/gfnff; xtb if available).

Hypotheses and refutations:
- H2a the CN vector differs (`topo_info.coordination_numbers` vs `m_last_cn`): refuted if the dumped CN vectors are
  bitwise equal.
- H2b the topology input differs (`eeq_topology_input` vs `m_eeq_topo_cache`: dxi, dgam, alpha, chi, fragments):
  refuted if each dumped array is bitwise equal.
- H2c something else (solver state, warm start, constraint rows): only after H2a/H2b are refuted.

Acceptance if fixed: Phase-2 charges of call 2/3 equal the set-up charges <= 1e-10 e on the diamond; P1 runner
(2837 structures) bitwise unchanged or changes only on structures where the second call differs (listed and explained);
K1 (975 structures x 2 arms) as above; FD gate on 2 structures. If the cause is not unique, the fix is not local, or it
changes plain-gfnff molecule results: no change, report cause and options.
