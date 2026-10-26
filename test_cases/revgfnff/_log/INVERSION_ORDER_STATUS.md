# INVERSION_ORDER_STATUS — atom-order dependence of the GFN-FF inversion term: two opt-in fixes and an r2SCAN-3c verdict (2026-10-09)

**Status labels**: 🤖 AI-generated, ⚙️ machine-tested. **Human production testing pending** — nothing
here is TESTED or APPROVED. The default is unchanged; choosing a default is the operator's decision.

Base: `revgfnff` tip `45ceb5f1`. Worktree `agent-a808fff35142477d9`, not committed.
Campaign scripts and raw data: `test_cases/revgfnff/inversion_order/` (sweep.py, perm_check.py,
crossing_scan.py, orca_r2scan.py, analyze.py, score_extra.py; gmtkn55.json / mor41.json /
s30lci.json / r2scan.json / perm_check*.json / crossing_scan.json; ORCA inputs+outputs in orca/).

## 1. What was implemented

`-gfnff.inversion_role_rule reference|sorted|orbit` (PARAM in `gfnff.h`, logic in
`GFNFF::generateInversionsNative()`, `gfnff_inversions.cpp`). Only the role assignment of the
three neighbours (jj = damping hub, kk, ll = out-of-plane atom) changes; force constant, omega0 and
potential type are untouched (they are symmetric in the neighbours: sums and counts only).

| value | rule | atom-order invariant | continuous in geometry |
|---|---|---|---|
| `reference` (default) | verbatim port of `ssort` (`gfnff_helpers.f90:267-289`) incl. its early exit | no | no |
| `sorted` = option (a) | full ascending distance sort: jj nearest, ll farthest, exact ties by atom index | yes (up to exact ties between non-equivalent atoms) | **no** |
| `orbit` = option (b) | six terms, one per role permutation, each with fc/6 = the orbit average | yes, exactly | yes |

`orbit` needs no kernel change: the workspace evaluates each entry independently, so six entries
with fc/6 ARE the mean, and the analytic gradient is the mean of the six analytic gradients.
GPU kernels consume the same list; **the GPU path was not run** (no test here).

## 2. Verification of the implementation

| check | result |
|---|---|
| default vs `bin_base` (revgfnff tip), GMTKN55 all 2462 | **0** differ at the printed 1e-8 Eh, 0 failed runs |
| default vs base, MOR41 95 / S30L-CI 90 | **0 / 0** differ, 0 failed runs |
| new ctest `gfnff_inversion_roles`: default == explicit `reference` | bit-identical (P25, 04ts) |
| `reference` spread over 10 atom orders | P25 6.837e-3 Eh = **4.2906** kcal/mol, 04ts 3.864e-3 Eh = **2.4244** |
| `sorted` / `orbit` spread over the same 10 orders | P25 4.34e-7 Eh both, 04ts 4.1e-10 / 4.0e-10 Eh |
| analytic vs full-FD gradient (`GFNFF::NumGrad`) | reference 1.07e-10 / 2.1e-10, sorted 1.07e-10 / 2.1e-10, orbit 1.05e-10 / 1.97e-10 Eh/Bohr (P25 / 04ts) |

The 4.3e-7 Eh left on P25 under `sorted`/`orbit` is not the inversion term: it is the separate
neutral-Coulomb order dependence (REV_GFNFF_TODO #12, most likely the `piadr` index cutoff), seen
already by the Fable report.

## 3. Correction to the record: `ICONF/N3P3H12_1` IS atom-order dependent (7.840 kcal/mol)

The vault note's "Korrektur" (2026-10-07) and FABLE_CONTINUITY_UNIFICATION_GAMETHEORY.md §0 state
that N3P3H12_1 shows no order dependence and that the audit's 7.84 kcal/mol is unexplained. **That
correction is wrong.** Measured here with the GMTKN55 file's coordinates written back verbatim
(22 orders, `perm_check_n3p3.json`):

| reference-rule energy / Eh | orders | ssort-hit N centres |
|---|---:|---:|
| −1.35183938 | 13 | 0 |
| −1.34559268 | 6 | 1 (+3.92 kcal/mol) |
| −1.33934598 | 3, **incl. the original file order** | 2 (+7.84) |

`sorted` and `orbit` give one value in all 22 orders (−1.35183938 / −1.33831209). Mechanism: each N
has neighbours H (1.009 Å) and two P at 1.7227 Å that differ in the last bits. With the list
`[P_a, P_b, H]` and r(P_b) > r(P_a), ssort exits at once and keeps **hub = P, ll = H**. In the
original order N1 and N3 are in that state, N5 is not. Why the Fable probe saw nothing:
`run_perm2.py:57` rewrote every coordinate as `:.10f` (the file carries 14 decimals), which made
the two P–N distances equal, so the early exit never fired. Its "orig" (−1.35183938) was therefore
not the original file. The audit's 7.84 is real and is the original-order value. **The vault note
needs that correction reverted** (not edited by this agent).

General lesson: the reference rule is sensitive to the **last bits of the input coordinates**,
not only to the atom order — re-writing an xyz at lower precision can change a GFN-FF energy by
several kcal/mol.

## 4. Exposure (original atom order, every structure; shift = option − reference, kcal/mol)

| set | option | moved | > 0.01 | > 0.1 | > 1 | MAD | max |
|---|---|---:|---:|---:|---:|---:|---|
| GMTKN55 (2462) | sorted | 332 | 58 | 26 | 8 | 0.018 | 9.885 MB16-43/12 |
| | orbit | 730 | 234 | 57 | 14 | 0.028 | 16.661 MB16-43/41 |
| MOR41 (95) | sorted | 36 | 3 | 0 | 0 | 0.0016 | 0.061 ED26 |
| | orbit | 46 | 8 | 0 | 0 | 0.0023 | 0.031 PR32 |
| S30L-CI (90) | sorted | 64 | 21 | 7 | 0 | 0.025 | 0.419 13/B |
| | orbit | 68 | 33 | 18 | 0 | 0.047 | 0.451 16/B |

GMTKN55 largest movers — sorted: MB16-43/12 9.89, ICONF/N3P3H12_1 7.84, MB16-43/06 4.80, MB16-43/39
3.45, ICONF/N3P3H12_2 2.71, MB16-43/37 2.57, BHPERI/04ts 2.42. orbit: MB16-43/41 16.66, /12 4.44,
/37 3.86, ICONF/N3P3H12_2 3.79, BHPERI/09ts 3.09.
`orbit` moves more structures than `sorted` because it changes every centre, including those
where ssort already produced the sorted order (it averages in hub/ll choices ssort never makes).

## 5. Continuity (RSE43/P25, CH2 group pulled along N→C through r(N–C) = r(N–O) = 1.4571 Å, 121 points, 0.001 Å)

| rule | discontinuity at the crossing | max \|2nd diff\| / median |
|---|---|---|
| reference (this atom order) | **−0.267 kcal/mol step** at r = 1.4575 Å | 0.268 / 0.0007 |
| sorted | **−0.267 kcal/mol step** at r = 1.4575 Å | 0.268 / 0.0007 |
| orbit | none | 0.0009 / 0.0007 |

So option (a) is as discontinuous as today's rule wherever two neighbour distances cross; only
(b) is smooth. r2SCAN-3c single points cannot judge this — it matters for MD/optimisation/refits.

## 6. r2SCAN-3c verdict (ORCA 6, `r2SCAN-3c TightSCF`, UKS for open shell, GMTKN55 geometries)

**Sample** (fixed before any r2SCAN-3c number was seen): GMTKN55 reactions with all species computed,
ranked by max(|shift_sorted|, |shift_orbit|) of the reaction energy; S1 = top 25, S2 = top 25
excluding MB16-43 (S1 is half MB16-43, where GFN-FF's own error is ~200 kcal/mol). 74 distinct
structures, all 74 converged (9.9 core-weighted wall-hours). Errors vs r2SCAN-3c reaction energies,
kcal/mol. "closer/farther" = |error| smaller/larger than with `reference`.

| sample | rule | MAD | RMSD | max | closer | farther | tie |
|---|---|---:|---:|---:|---:|---:|---:|
| S2 (n=25) | reference | 38.04 | 63.70 | 242.49 | – | – | – |
| | sorted | **37.60** | 63.57 | 242.61 | 13 | 4 | 8 |
| | orbit | 38.00 | 63.78 | 243.30 | 8 | 17 | 0 |
| S1 (n=25) | reference | 213.33 | 341.94 | 991.04 | – | – | – |
| | sorted | 212.06 | 341.85 | 991.04 | 12 | 4 | 9 |
| | orbit | 215.21 | 343.48 | 992.49 | 9 | 16 | 0 |

The same ranking holds against the published GMTKN55 reference values (S2: 38.98 / 38.54 / 38.94).
r2SCAN-3c itself vs published reference on S2: MAD 3.94, max 13.72 kcal/mol, an order of
magnitude below GFN-FF's error, so it is a usable yardstick here.

**Sign tests and the caveat that decides how strong this is** (`score_extra.txt`):

| comparison | sorted closer:farther (p) | sum Δ\|err\| | orbit closer:farther (p) | sum Δ\|err\| |
|---|---|---:|---|---:|
| S2 vs r2SCAN-3c | 13:4 (0.049) | −11.07 | 8:17 (0.108) | −1.00 |
| S1 vs r2SCAN-3c | 12:4 (0.077) | −31.66 | 9:16 (0.230) | +47.14 |
| all 526 affected non-MB reactions vs published | 129:127 (0.95) | −11.94 | 239:278 (0.095) | +0.38 |
| same, shift > 0.1 (n=40) | 17:5 (0.017) | −11.60 | 14:26 (0.081) | −0.48 |
| same, shift > 0.5 (n=12) | 6:2 (0.29) | −9.53 | 6:6 (1.0) | −3.05 |

- The reactions are **not independent**: 8 of S2's 25 are C60ISO isomers all measured against
  isomer 1 (GFN-FF is 5–28 kcal/mol too low on each; `sorted` lifts them 0.3–0.7 → all 8 "closer").
  Counting C60ISO as one datum, `sorted` in S2 is **4 closer : 4 farther** plus the C60ISO block.
- In magnitude `sorted` does lean the right way: its three largest moves are all toward
  r2SCAN-3c — ICONF N3P3H12_2−_1 −5.13 (GFN-FF −8.00 → −2.87, r2SCAN-3c +11.88), BHPERI/04ts −2.42
  (46.01 → 43.59, r2SCAN-3c 17.40), BHPERI/13ts_7a −0.94 — and its four "farther" moves are 0.06–0.40.
- Signal/noise: mean max|shift| on S2 is **0.94 kcal/mol**, mean |GFN-FF − r2SCAN-3c| **38.0**. The
  options cannot repair GFN-FF's accuracy; they only decide which side of an already large error
  a structure lands on.

Per-subset mean Δ|err| on S2 (negative = closer), sorted / orbit: ICONF −5.13 / −3.14, BHPERI −1.12 /
+1.13, C60ISO −0.43 / +0.27, YBDE18 +0.03 / −1.16, RSE43 0.00 / −0.25, ISO34 +0.18 / −0.17,
DC13 +0.12 / +0.81, PArel 0.00 / −0.51, ISOL24 −0.00 / +0.32.

## 7. Verdict

1. **Atom-order invariance**: both options deliver it (spread ≤ 4.3e-7 Eh against 3.9e-3–1.25e-2 Eh
   for the reference). This is the strong, unconditional argument for leaving `reference`.
2. **Closeness to r2SCAN-3c**: `sorted` ≥ `reference` ≈ `orbit`. The lean towards `sorted` is
   **weak**: nominal p ≈ 0.02–0.05, but carried by one correlated block (C60ISO) and three
   reactions; outside them it is a tie. `orbit` shows no accuracy gain anywhere and the most
   reactions moved away.
3. **Continuity**: only `orbit` is smooth; `sorted` keeps the same kind of step (−0.27 kcal/mol in
   the P25 scan) the reference has.

Recommendation for the operator's decision: for single-point/port-fidelity use, `sorted` is the
better-supported deviation (it is the reference authors' stated intent and leans toward
r2SCAN-3c); for dynamics and as the functional form for the rev-gfnff refit, `orbit` is the only
smooth choice, and the r2SCAN-3c data show it costs nothing measurable in accuracy at fixed
geometries (S2 MAD 38.04 → 38.00). The evidence does **not** justify a default flip on accuracy
grounds alone.

## 8. Tested / not tested / not implemented

- **Tested**: CPU energies of every GMTKN55/MOR41/S30L-CI structure in the original atom order for
  all three rules; atom-order invariance on P25 / 04ts (10 orders) and N3P3H12_1 (22 orders);
  analytic vs FD gradient on P25 / 04ts; continuity along one bond-stretch path (P25).
- **Not tested**: GPU (CUDA/ROCm) runs with `sorted`/`orbit`; MD / optimisation with them
  (gradient is FD-validated, trajectories are not); react topology mode; the `gfnff-fast` preset;
  r2SCAN-3c for geometry-dependent quantities (barriers along a path, frequencies) where continuity
  would matter; any refit of the inversion parameters under `orbit`.
- **Not implemented**: a smooth version of `sorted` (it would need a temperature/window, which
  `orbit` avoids); no change to the reference's other order-dependent mechanisms (charge placement,
  neutral Coulomb, REV_GFNFF_TODO #12).
- **ctest**: see §9.

## 9. ctest

Full `ctest` in `build_inv` (same flags as `release/`), CLI tests pointed at the new binary via
`CURCUMA=`: **296 / 314 passed**, including the new `gfnff_inversion_roles`,
`gfnff_numgrad_builtin` and `gradient_unit_contract`. The 18 failures, each accounted for:

| test(s) | why it is not this change |
|---|---|
| `confscan_dtemplate`, `test_orca_interface`, `xtb_cpscf` | on the documented pre-existing list (CLAUDE.md Known Issues #10-#12, #21) |
| `parameter_io_tests` | environmental: `test_parameter_io.sh` hardcodes `<repo>/release/curcuma`, absent in this worktree; with a temporary `release -> build_inv` link it **passes** |
| `cli_confscan_01..07`, `cli_errors_01..06`, `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` (14) | fail **identically with the baseline revgfnff-tip binary** (`ctest --rerun-failed` with `CURCUMA=bin_base/curcuma`, logs `build_inv/ctest_rerun_{new,base}.log`) — pre-existing on this tip but NOT on the CLAUDE.md list; e.g. `cli_errors_01` "Expected 'File not found' error message", `cli_simplemd_18` "slope(rev, dt=0.125) exceeds threshold". Not investigated (out of scope). |
