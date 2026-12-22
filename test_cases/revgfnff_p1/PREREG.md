# P1 pre-registration: plain gfnff parity, revgfnff against origin/devel/methods (Dec 22, 2026)

Written before any parity energy was computed. Measurement only, no source change.

- Question: does `-method gfnff` on revgfnff (836949c3) give the same single-point energy as origin/devel/methods (0b0c6ce2)?
- Builds: git worktrees p1_rev (836949c3) and p1_devel (0b0c6ce2), `cmake -DCMAKE_BUILD_TYPE=Release` defaults (FMA contraction on), `make curcuma`.
- Sets: MOR41 (95), GMTKN55 (every structure, 2462), S30L-CI (30 complexes, A/B/AB parts from the Turbomole coord files, 90 structures).
- Run: `-sp -method gfnff -threads 1 -no_bmt -verbosity 1`, `.CHRG`/`.UHF` applied, fresh scratch directory per structure and binary, n = 1 per structure and binary.
- Criterion: |dE| <= 1e-8 Eh on every structure (bitwise equal wanted). Every structure above the criterion is listed.
- Deviations are sorted by cause (revgfnff changes in shared code, devel commits not in revgfnff, non-converged or failed runs), not explained away. A read-only git log of gfnff files between the merge base and both tips is the bisect basis; nothing is changed.
- Extras if time allows: (a) FP_CONTRACT_OFF builds of both branches on a sample of 100 structures; (b) 10-step NVE MD hash comparison.
- Output precision caveat: energies are compared as printed by curcuma (digits checked after the build); a comparison cannot resolve below the printed digits.
- Anything added after the first results is marked "post hoc".
- Amendment before the full run (a smoke test of 8 structures showed that the default print has only 8 decimals): energy is read from the header of `-dump_gradient` (15 decimals), and the gradient dump (17 digits) is compared as well (max abs difference, text equality). This adds a gradient evaluation to every run; same flags for both binaries.
- Amendment before the FP_CONTRACT_OFF run: the full run of the default build took about 1 min on 24 jobs, so the FP_CONTRACT_OFF comparison runs on every structure (2837), not on a sample of 100.
