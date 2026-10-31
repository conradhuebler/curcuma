# MD seed after the merge of devel/methods into revgfnff (Oct 31, 2026)

AI-generated, machine-tested only. Operator decision (Oct 31, 2026): revgfnff takes the seed behaviour of
devel/methods, no fixed default seed.

## Behaviour (`src/capabilities/simplemd.cpp`, `SimpleMD::seedRandomEngine()`, `InitVelocities()`)

- `-md.seed N > 0`: the instance engine `m_rng` is seeded with N XOR a hash of the start geometry (quantised to
  1e-6 A); it draws the initial velocities and the stochastic thermostats. Same seed + same structure = same run.
- `-md.seed 0`: seed = natoms * T0 (reproducible).
- default `-1`: seed = wall-clock second. Two unseeded runs agree only when they start in the same second.
- Before this merge revgfnff drew the initial velocities from an unseeded engine, so "`-md.seed` does not change
  the initial velocities" was true there (memory notes, test comments, `scripts/revgfnff_tail_sweep.py`); it is
  no longer true. Statements in dated campaign logs (`test_cases/revgfnff/_log/`, archives) stay as written.

## Replicate protocols

- Temperature shifts (+5 K, 0.95/1.0/1.05 T) and the 1e-5 A positional jitter (`revgfnff_tail_sweep.py`,
  `revgfnff_bondgate_sweep.py`) stay valid: they never relied on the seed.
- Seed replicates at fixed temperature and geometry are now possible as a third lever.

## Tests changed

| Test | Change | Evidence |
|---|---|---|
| `cli_simplemd_16_md_seed` | "two runs without a seed are identical" replaced: `-md.seed 0` twice identical, unseeded run reports a time seed (> 1e9) | the old check passed only within one wall-clock second |
| `cli_simplemd_16_gfnff_rev_h2_smooth` | explicit `-md.seed $MD_SEED` (default 42, env override) | seeds 1-8, 42: 9/9 pass; events 78-158, max abs dE_jump 0.4-1.9 kJ/mol (limit 60), T_mean 4590-4844 K (limit 6000) |
| `cli_simplemd_17_gfnff_rev_n2h2_norefractory` | same | seeds 1-8, 42: 9/9 pass; events 20-1154, fraction of jumps < 5 kJ/mol 0.969-1.000, T_max 3522-5843 K |
| `cli_simplemd_18`, `19`, `20` | comments only (they already pass `-md.seed 42`) | thresholds unchanged |

No threshold was changed. `cli_simplemd_14` uses seed 6 since devel/methods (8fa0ac5c, Oct 30).

## New bit references (`scripts/md_seed_reference.py BIN`)

| Case | before the merge (b984bb18) | revgfnff 014bffd8 |
|---|---|---|
| caffeine.gfnff-opt, revgfnff react, NVE 300 K, dt 0.125 fs, 200 fs, seed 42: md5 of the MD table columns Time..<Virial> (1601 rows) | `bf96f9e4cbf8e1a06846c6cefa7a6803` | `b254f2595ccd9496035c47d48294ab78` |
| cli_simplemd_18 runs (12 H2, 7000 K, NVE, seed 42): REACT rebuilds rev_dt / rev_info / gfnff_dt | 742 / 744 / 0 | 1400 / 1407 / 0 |

- The column Remaining is a wall-clock estimate and differs between repeats of the same binary (four runs of the same
  code gave four different full-row md5, Time..<Virial> identical), so the md5 covers Time..<Virial> only.
- The caffeine md5 is the same for the merge binary and for a revgfnff build with `-ffp-contract=off`.
- Test 18 on 014bffd8: slope_rev 1.39e-4 Eh/ps (limit 9.0e-4), slope_gfnff 1.95e-7 (limit 2.0e-6), T_max 1.009x.
- Not checked: GPU paths, thread counts other than 1, other compilers or flags.
