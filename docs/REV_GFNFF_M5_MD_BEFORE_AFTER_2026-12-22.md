# M5: effect of the M4 per-call Phase-2 EEQ change on optimisations and NVE MD (Dec 23, 2026)

AI-generated measurement (Claude), machine-tested only; human review pending. Measurement only: no src change, no commit.
One machine, CPU, `-threads 1`. Preregistration: `test_cases/revgfnff_m5/PREREG.md` (written before the full run; the
drift floor of 2e-6 Eh and the reading of criterion 4 were fixed there). Scripts and result summaries:
`test_cases/revgfnff_m5/` (`m5_prep.py`, `m5_run.py`, `m5_eval.py`, `eval.txt`, `fd.txt`); raw run directories stay outside the repo.

## Question and setup

M4 made the per-call Phase-2 EEQ of a reused CPU calculator (MD, optimisation, batch) use the pre-GEODEP hybridisation, as
set-up, xtb and pprcht do. On 26 of 2837 molecules this changes reused-calculator energies by 1.1e-8 to 1.2e-4 Eh. What does
that do to real runs?

- Molecules: the 26 rows of `test_cases/revgfnff_m4/secondcall_before_after.txt` with before |E3-E1| > 1e-9 and after < 1e-12
  (PR21 copies excluded), 4 to 122 atoms (median 16); structures, charge and spin as in `test_cases/revgfnff_p1/p1_run.py`.
  Controls: 5 GMTKN55 structures (12-60 atoms) not in the list, seeded sample (seed 5): IDISP/antdimer, MCONF/38, UPU23/6p,
  Amino20x4/GLN_xap, S66/30A.
- OLD = `test_cases/revgfnff_q51/curcuma_release_m` (md5 b7e831264bca42be8f73596ca0e79eeb, before M4), NEW = `release_m4/curcuma`
  (md5 ae12cc128c5d3e26848ed4650ece95c4). Plain `-method gfnff`, `-gfnff.cache_topology false`.
- OPT: `-opt` default optimiser. MD: `-md -md.max_time 100 -md.time_step 0.5 -md.thermostat none -md.temperature 300 -md.seed 7
  -md.print_frequency 1` (200 steps NVE, same seed for both binaries). The console table has 6 decimals; every MD number
  below carries that rounding (2 roundings = 2e-6 Eh on a difference).

## Result against the preregistered criteria (affected, n = 26)

| Criterion | Result |
|---|---|
| 1. OPT \|E_new - E_old\| <= 1e-3 Eh | 26/26 pass; median 3e-6, max 8.2e-5 Eh (ALK8/li4_me4 and RSE43/P22 are the two largest, see below) |
| 2. NVE drift Etot(end) - Etot(start): \|new\| <= 1.2 \|old\| + 2e-6 | 21/26 pass, 5 FAIL: YBDE18/nf3-ch2 (old 1.9e-5, new -3.5e-5), MB16-43/03 (-5.4e-5, -7.5e-5), BHDIV10/ts4 (-1.8e-5, -2.9e-5), INV24/BN_Sumanene (6.5e-5, 8.6e-5), INV24/BN_Sumanene_TS (6.0e-5, 9.5e-5) |
| 3. no crash/NaN in NEW, 201 rows | 26/26 pass; NEW rc = 0 everywhere |
| 4. \|Epot_new - Epot_old\| at step 1 <= 1.2e-4 Eh | 26/26 pass; median 2e-6, max 1.16e-4 (li4_me4; M4 had 1.15e-4 for E2 there); step 0 (set-up path) differs nowhere (0.0) |
| 5. controls: MD table bitwise equal, OPT equal | 5/5 equal (md5 over columns up to Virial, 201 rows, OPT energy and iteration count identical) |
| 6. FD gate on a reused calculator, NEW, all coordinates | 3/3 pass, see below |

The 5 criterion-2 failures are failures of the preregistered end-minus-start estimator, not evidence of worse conservation:
in all 5, old and new drifts have the same sign and magnitude 1e-5 to 1e-4 Eh, i.e. within the fluctuation of Etot over
the run (range 1.2e-4 to 1.9e-4 Eh for these molecules in both binaries). The estimator reads two single frames of a
fluctuating quantity. Not preregistered, descriptive only (n = 26, same data): the Etot range over the 200 steps is not larger
in NEW than OLD for any molecule (0 of 26 exceed 1.2 old + 2e-6), and the linear-fit slope of Etot changes from a clear
negative trend in OLD to a near-zero value in NEW on the radicals and Li compounds: ALK8/li4_me4 -7.6e-4 -> -4.7e-6 Eh per
200 steps, YBDE18/nf3-ch2 -1.6e-4 -> -1.9e-6, MB16-43/33 -1.0e-4 -> -3.4e-6, ALK8/li2_ch4 -9.8e-5 -> -6.8e-6. Etot range
li4_me4 1.3e-3 -> 1.4e-4. So on the molecules with the largest second-call deviation (up to 1.2e-4 Eh in E2), OLD
dissipated or created energy in NVE through the inconsistent per-call surface; the slope is 14 to 160 times smaller in NEW on these four (3.6 times on ALK8/li3_me).
On the molecules with deviation < 1e-5 Eh old and new are indistinguishable (slopes within 2.2e-6).

## Optimisations

- Final energy new - old, n = 26: min -8.2e-5, max +1.0e-6 Eh (negative = NEW lower); 9 of 26 differ by <= 1e-6 Eh (6 identical to the printed digit).
- Iteration count new - old: sorted -4, -1, -1, -1, 0 (x11), 1, 1, 1, 1, 2, 3, 3, 4, 6, 7, 9; equal in 11 of 26, NEW needs more
  steps in 11, fewer in 4 (e.g. li2_ch4 35 -> 38, P22 12 -> 15, nf3-ch2 17 -> 19; MB16-43/20 310 -> 319).
- OLD returned a non-zero exit code in 2 of 26 optimisations (ALK8/li4_me4, RSE43/P22) with final gradient norm 7.1e-4 and
  8.3e-4 Eh/Bohr; NEW converged on both (5.5e-5, 1.1e-5) with energy lower by 8.2e-5 and 1.0e-5 Eh. Cause not examined; the
  two cases are the ones with the largest per-call deviation, so an inconsistent energy/gradient pair in the line search is
  the likely reason (hypothesis, n = 2).
- Controls (n = 5): energies and iteration counts equal (22, 117, 229, 131, 5 iterations).

## FD gate on a reused calculator (NEW and OLD, CPU, h = 1e-4 A, all coordinates, `fd_reused.py` of M4)

| Molecule (N, coordinates) | max \|g - FD\| OLD | max \|g - FD\| NEW |
|---|---|---|
| ALK8/li4_me4 (20, 60) | 4.06e-4 Eh/A | 8.8e-9 |
| YBDE18/nme3-ch2 (16, 48) | 4.3e-5 | 1.1e-8 |
| INV24/BN_Corannulene (30, 90) | 2.72e-4 | 1.1e-8 |

Together with M4's al2me6 (8.0e-9), the reused CPU calculator is gradient-consistent in NEW (n = 4); OLD violates the 1e-6 gate
by 40 to 400 times on these three. This is the mechanism behind the better conservation above.

## Not covered

- 100 fs NVE only, one seed, no thermostat, no thermalised or long production runs; n = 1 trajectory per molecule and binary.
  The 6-decimal console output limits drift resolution to about 2e-6 Eh.
- 26 molecules plus 5 controls; molecules with N <= 36 except s30lci 29/AB (122). No periodic, charged-multi-fragment large
  systems; other force-field variants (revgfnff, react) not run.
- "Trajectories diverge" was expected and not counted; the maximum Epot difference over the run (median 4.5e-5, max 3.3e-3 Eh,
  li4_me4) is divergence, not an error.
- Which hybridisation is physically right was settled in M4 by xtb/pprcht (n = 5), not here.
