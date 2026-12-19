# Q48 PREREG: revgfnff on the thin (packed / matrix-free) EEQ system

Written Dec 19, 2026, before the first measurement and before the implementation (Claude Generated, AI). Branch
`feature/revgfnff-thin-eeq` (worktree `/home/conrad/src/curcuma_branches/rev_thineeq`, from revgfnff `33b66046`). NEW =
`release_q48/curcuma` of that worktree (CMake options of `release_m`: Release, PCH, no BLAS/MKL, no CUDA).
REF (dense behaviour of today) = the same binary with the dense solver forced where stated, or the binary built from
`33b66046` itself (first build of `release_q48` before any source change, copied to `q48_runs/curcuma_ref`) where a
bitwise statement is made.

## Definitions

- **dense**: `-gfnff.solve_method cholesky` (what `auto` takes below `eeq_ppcg_min_atoms` 500).
- **thin**: `-gfnff.solve_method ppcg -gfnff.eeq_matrix_free true -gfnff.eeq_ppcg_tol 1e-12` (no stored Phase-2
  matrix; the revgfnff hooks enter as sparse / low-rank corrections of the operator).
- **hooks** under test: `rev_frag_soft_charge` (on in b2), `coulomb_14_oo_scale` (opt-in), `eeq_phase2_reg` (opt-in),
  `rev_charge_model sqe` (opt-in; only if it gets a thin path, else reported as kept dense), `rev_react_p1_definite`
  (opt-in diagnostic; reported).

## Tolerances and their basis (fixed now)

The projected PCG stops at |P r| <= tol (|b| + 1), tol = 1e-12. With the smallest eigenvalue of P A P on the tangent
space >= 0.05 Eh/e^2 (EEQ hardness diagonal minus Coulomb coupling) the charge error is <= 2e-11 (|b| + 1) e, i.e.
<= 1e-9 e for |b| <= 50. The energy is stationary in q only for the EEQ functional; other charge-dependent terms
(HB/XB charge scaling, bond fqq) are linear in dq with |dE/dq| <= ~1 Eh/e, so |dE| <= ~1e-9 Eh and |dg| <= ~1e-9
Eh/A are expected. Pass limits (2-3 orders above the expectation, so a hit is a defect, not solver noise):

| quantity | limit |
|---|---|
| max \|dq\| (Phase-2 charges of the last solve, `-eeq_solver.dump_charges true`) | 1e-6 e |
| \|dE\| (`-dump_gradient` energy) | 1e-8 Eh |
| max \|dg\| (`-dump_gradient`) | 1e-7 Eh/A |

## Criteria

- **K1 equivalence.** revgfnff preset b2, dense vs thin, `-sp -threads 1 -no_bmt -gfnff.cache_topology false
  -dump_gradient`, on (a) the 975 structures of `test_cases/revgfnff_q2b_evb/f120_run.structures()` (revgfnff main
  checkout, as Q46) and (b) 20 ion / fragment structures: library ids ahb21-chloride-water, ahb21-fluoride-water,
  amide-water30, chloride-ch3cl.sn2-ts, chloride-water.pt-scan-r1.05, chloride-water.pt-scan-r1.55,
  fluoride-ch3cl.sn2-complex, hydronium-water.hh0.60, hydronium-water.hh1.00, hydronium-water2 (+1),
  hydroxide-water30, methylamide-water25, nh3-hydroxide-water6.gfn2-scan0, water27-ohm-h2o6,
  pdmaema-ab2-h2-water24-cl2.grad-defect, pdmaema-ab2-h2.polymerbuild, c2h2f4-h-bridged.parel, ethanediolate, and the
  generated water167_h3o (+1, 502 atoms) and water167_cl (-1, 499 atoms) of `q48_runs/gen_boxes.py`. Pass: every run
  within the three limits, no failed run on one side only. The number of structures in which `rev_frag_soft_charge`
  acted (verbosity-3 contact line) is reported.
- **K1b hooks (opt-in).** The 20 structures of K1(b) plus every 10th structure of K1(a) (index 0, 10, ...), each with
  `-gfnff.eeq_phase2_reg true` and, separately, `-gfnff.coulomb_14_oo_scale 0.9`, dense vs thin, same limits.
- **K2 scaling.** revgfnff b2 `-sp` on water clusters of 501, 2001, 4998 atoms (`gen_boxes.py`, cut from a 3x3x3 replica
  of the library box water216-box.sc-s1; not stored in test_cases) and the H3O+ variants (+1): dense, thin, and the
  default (`auto`, no matrix_free). Measured: wall time, max RSS (`/usr/bin/time -v`), `-threads 6`, n = 1 per point
  (n = 3 at 4998 atoms). Pass: (i) in the thin run the Phase-2 EEQ holds no N x N or N(N+1)/2 buffer (solver memory
  report: Phase-2 matrix, packed block, own and shared distance buffers 0 bytes after the solve); (ii) thin |dE| vs
  dense within the K1 limits at every size. Reported (not pass/fail): RSS and time per size, exponent p of t ~ N^p and of
  (RSS - RSS(501)) ~ N^p over the three sizes, the Phase-1 storage (which the thin Phase-2 path does not remove).
- **K3 FD gate.** revgfnff b2 thin, central differences h = 1e-4 A, 6 seeded Cartesian components each, `-threads 1`:
  hydronium-water2 (+1), ahb21-fluoride-water (-1), formic-acid-water.proton-transfer-ts (0), water167_h3o (+1); plus
  hydronium-water2 with `eeq_phase2_reg true` and with `coulomb_14_oo_scale 0.9`. Pass: max |g - g_FD| <= 1e-6 Eh/A per
  case (Q46 measured 8e-9 to 2e-8 with the dense path).
- **K4 react MD.** revgfnff b2 `-gfnff.topology_mode react`, Cl- + H3O+ + 30 H2O (neutral, generated), NVE 250 fs,
  dt 0.5 fs, 4 seeds, dense vs thin. Measured per run: Etot drift (last - first) and std of Etot, number of
  hydrogen-bond plan changes / topology events as printed. Pass: median |drift| thin <= 1.5 x median |drift| dense + 1e-5 Eh,
  and no run crashes on one side only. Trajectories of both sides diverge (chaos), so only statistics are compared.
- **K5 ctest** `ctest -R "gfnff|cli_gfnff|struct|unit"` in `release_q48`: allowed failures only the 7 structure tests
  of the large-systems library entries (`structcomp_aluminium_trichloride_gfn1/gfn2`,
  `structff_aluminium_trichloride_{uff,uff-d3,qmdff}`, `structff_plumbane_{uff,uff-d3}`) and `cli_gfnff_25`.
- **K6 GPU.** Report whether the thin revgfnff EEQ runs on the GPU path or stays a counted CPU fallback / host EEQ
  route. If the CUDA plugin is rebuilt (only when ABI or shared headers changed, own build directory): CPU vs CUDA
  `-sp` and 2 MD frames on hydronium-water2 with soft charge and on one structure with `coulomb_14_oo_scale 0.9`,
  |dE| <= 1e-11 Eh. ROCm: not buildable here, only reported.
- **K7** `scripts/check_docs.py`: not more errors than on revgfnff (2 known).
- **Bitwise below the threshold.** NEW vs REF binary, `auto` (no flags) on the 975 + 20 structures of K1, revgfnff b2:
  md5 of `-dump_gradient` equal for every structure below 500 atoms (all hooks off the thin path there).

Late decisions will be named as such in the report; these criteria are not changed after the first measurement.

## Amendment before any K measurement (Dec 19, 2026, same session)

A verbosity-3 probe with REF (no criterion measured yet) showed that `rev_frag_soft_charge` acts in only one of the
listed library structures (chloride-ch3cl.sn2-ts, 2 contacts; 0 in hydronium-water2, hydronium-water.hh0.60,
chloride-water.pt-scan-r1.05, fluoride-ch3cl.sn2-complex, ahb21-fluoride-water, c2h2f4-h-bridged.parel,
water27-ohm-h2o6, nh3-hydroxide-water6, hydroxide-water30, water167_h3o). To exercise the hook at size, the SN2 TS is
solvated (`gen_boxes.py`, waters within 3.0 A removed; 2 contacts each in REF): water167_sn2ts (468 atoms, -1) is added
to K1(b), K1b and K3; water667_sn2ts (1968 atoms, -1) is added to K2. Limits unchanged.
