# M5 PREREG (Dec 23, 2026, written before the first full run; only one smoke test on al2me6 was done to learn the output format)

Question: what does the M4 change (per-call Phase-2 EEQ of a reused CPU calculator uses the pre-GEODEP hybridisation) do to
real optimisations and MD on the 26 molecules where the reused calculator changed (list: rows of
`test_cases/revgfnff_m4/secondcall_before_after.txt` with before |E3-E1| > 1e-9 and after < 1e-12, PR21 copies excluded;
writer `m5_prep.py`).

Binaries: OLD `test_cases/revgfnff_q51/curcuma_release_m` (md5 b7e831264bca42be8f73596ca0e79eeb, before M4), NEW
`release_m4/curcuma` (md5 ae12cc128c5d3e26848ed4650ece95c4, M4). Both CPU, `-method gfnff`, `-threads 1`,
`-gfnff.cache_topology false`, charge/spin from the set (`.CHRG`/`.UHF`), fresh directory per run.

Runs per molecule and binary:
- OPT: `-opt t.xyz` (default optimiser), record final energy and the last iteration number.
- MD: `-md t.xyz -md.max_time 100 -md.time_step 0.5 -md.thermostat none -md.temperature 300 -md.seed 7
  -md.print_frequency 1` = 200 steps NVE. Console table has 6 decimals; all MD numbers carry that rounding.
- Groups: affected n = 26; controls n = 5 (not affected, seeded sample, seed 5, GMTKN55 structures with 12-60 atoms outside the
  list, chosen by `m5_prep.py` before any run).

Criteria (a molecule passes when all hold):
1. OPT: |E_new - E_old| <= 1e-3 Eh (final energies as printed, 6 decimals).
2. NVE drift d = Etot(last row) - Etot(first row): |d_new| <= 1.2 * |d_old| + 2e-6 Eh (2e-6 = two printed roundings; the
   floor was fixed here, before the run, because many drifts are near the print resolution).
3. No new instability: rc = 0, no NaN, row count 201 for both binaries; a failure of NEW only counts, a failure of both is
   reported as shared.
4. First reused step: |Epot_new(step 1) - Epot_old(step 1)| <= 1.2e-4 Eh (step 0 is the set-up path, expected equal; step 1 is
   the first per-call solve; this reading of "Epot difference at the first step" is fixed here). The later divergence of
   trajectories is expected and is not counted as an error; the maximum over the run is only reported.
5. Controls (n = 5): the full MD table (all rows, all columns) bitwise equal old vs new (md5 of the rows); OPT energy and
   iteration count equal.
6. FD gate (3 of the 26, `fd_reused.py` of M4, NEW binary only, CPU, h = 1e-4 A, all coordinates for molecules <= 26 atoms):
   max |g_analytic - g_FD| <= 1e-6 Eh/A (the usual gate; M4 measured 8e-9 on al2me6).

Not claimed: statistics beyond these n; no thermostatted runs, no long runs (100 fs), no molecules outside the 26 and the 5.
