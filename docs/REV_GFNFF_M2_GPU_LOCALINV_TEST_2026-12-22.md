# M2: red ctest gfnff_gpu_eeq_localinv_clamp after the devel merge (Dec 22, 2026)

AI-generated investigation (Claude), one machine (RTX 5080), merge 57ab240c / HEAD a9cfde1c, build `release_m_cuda`
(plugin ABI 55). Preregistration: `test_cases/revgfnff_m2/PREREG.md`. Logs and run directories: `test_cases/revgfnff_m2/`.

## Result

Cause (a), a test problem. The clamp works on revgfnff; the two missing lines are `CurcumaLogger::info` (level 2)
messages emitted inside the energy calculator, and revgfnff's SimpleMD runs the calculator one level below the run
(`m_interface->setVerbosity(std::max(0, m_verbosity - 1))` in `src/capabilities/simplemd.cpp`, from commit 563d5863,
Sep 12, 2026; devel/methods 0b0c6ce2 has no such line). The script ran `-md ... -verbosity 2`, so the calculator ran at 1
and the info lines were muted. Fix: the script now passes `-verbosity 3`; no threshold or check was changed.

## Evidence

| Observation | n |
|---|---|
| Failure reproduced with the merged binary, same two checks (4 and 7), same iteration lists as Q59 | 1 own + 2 in Q59 |
| Message source code (`finishLocalInverseGPU`, host-build clamp message, `gfnff_gpu_method_impl.h`) identical to devel 0b0c6ce2 (diff of the 91-line block: no difference) | 1 |
| At `-verbosity 2`, 2035 atoms 6/8: first device solve `iters=5 converged=0`, re-solve `iters=11 converged=1`, no Jacobi warning, `-gpu_strict` exit 0: the device clamp repaired the solve, only the message is missing | 1 |
| At `-verbosity 2`, 235 atoms 6/8 host build: `LOCALINV GPU build ok=1` and solves `precond=localinv gpu build=host` (without the clamp the build is rejected): the host-build clamp ran, only the message is missing | 1 |
| At `-verbosity 3` both lines appear: "device clamp of the negative row sums repaired 1 solve(s) (total 1)" and "negative row sums of G compensated in 147 of 235 rows (host build)" | 1 each |
| Script with `-verbosity 3`: 9/9 checks pass; iteration lists [11, 10 x9] and [8, 7 x9], max dq 3.09e-11 / 4.56e-11 e, identical to the verbosity-2 run; ctest `gfnff_gpu_eeq_localinv_clamp` passes | 1 |

Refuted alternatives: (b) the clamp provably runs (re-solve after the breakdown, host build accepted, charges equal the
GPU diag run within 3.1e-11 e); (c) the ctest uses `$<TARGET_FILE:curcuma>` of `release_m_cuda` with the plugin next to
it, and the manual run with that binary reproduces the failure (test_utils.sh is not involved, this is a Python ctest).

Not done: the test was not run on devel itself (no CUDA build in `/home/conrad/src/curcuma_branches/p1_devel`, only a
CPU `release/`); the argument rests on the code diff above. The ROCm twin `gfnff_rocm_eeq_localinv_clamp` uses the same
script and gets the same fix; not run (no ROCm device here).

## CPU against CUDA for this case

The script compares GPU localinv against GPU Jacobi only. Separate checks on the 2035-atom crystal (all n = 1):

- Single point, ppcg diag / localinv 6/8 / cholesky, CPU and CUDA: final energy -444.9309663290 Eh in all 5 runs;
  `-dump_gradient` CPU vs CUDA: dE 1.2e-11 Eh, max |dg| 3.0e-14 Eh/A.
- MD (5 fs, 0.5 fs): step 0 equal, after one step Epot differs by 8e-6 Eh, growing to 6.4e-5 Eh at step 9. Same with the
  Jacobi preconditioner, with `-gfnff.hb_update_force_every 1` and with `-md.thermostat none`, so it is independent of
  the clamp. The `charges` field of `m.diag.jsonl` already differs by 7.6e-4 e at step 0 while energy and gradient agree,
  so the two backends record different charge sets there. Whether this MD divergence predates the merge is not known (no
  pre-merge CUDA build available); open question for the operator.

## Note for the other red devel GPU tests

`check_eeq_sytrf.py` (ctest `eeq_sytrf_cuda`) checks calculator lines such as "EEQ solver (topology charges): sytrf"
from `-md ... -verbosity 1`, where revgfnff's calculator runs at 0; the same cause is plausible, not checked.

## Operator decision

Keep revgfnff's "calculator one level below the run" MD rule and adapt devel tests that read calculator info lines from
`-md` (this change), or align SimpleMD with devel (calculator at the run's level). Changing SimpleMD alters the MD output
of every revgfnff run and was not done.
