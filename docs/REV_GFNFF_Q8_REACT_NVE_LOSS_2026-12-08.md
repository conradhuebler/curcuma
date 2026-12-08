# RWP-Q Q8: where does the react-NVE energy loss of Q7 come from? (Dec 8, 2026)

🤖 AI-generated, ⚙️ machine-measured only, human review pending. Measurement only: no code changed, nothing built, no
ORCA. Binary `release_m/curcuma` (md5 `8ff8fe9a5c556f048ae91f610c98c065`, the Q7 binary). Scripts
`test_cases/revgfnff_q8/` (`q8_md.py` runs, `q8_analyze.py` drift/criterion, `q8_events.py` undo row vs logged jump,
`q8_offsets.py` Etot change by row offset from an undo); raw data `runs/` (72 runs, all exit 0, 1.3 GB, untracked),
`q8_results.json`, `analyze.out`, `events.out`, `offsets.out`, `offsets_dt.out`. Question from
[REV_GFNFF_Q7_HYSTERESIS_MD_2026-12-08.md](REV_GFNFF_Q7_HYSTERESIS_MD_2026-12-08.md): react NVE drifts -4.7 to -7.6
kcal/mol/ps at undone X-H contact formations. Is it (a) the scan grid `react_check_every`, (b) the charge variants
`react_frag_charge_ensemble`, (c) the rebuild at the undo, (d) the formation/undo window?

## Protocol (fixed before the runs)

Every arm = the Q7 react NVE run: same eq start states (`test_cases/revgfnff_q7/runs/eq`, read only), same flags, 800 K
start, NVE 5 ps, dt 0.125 fs, row every 0.25 fs, cl_w30 and h3o_w30, seeds 42-44 (n = 6 per arm). Drift = slope of a
linear fit of Etot (csv, incl. wall). Reference = Q7 react arm, median -6.33 kcal/mol/ps (n = 6). Criterion: an arm
explains the loss if its median drift >= -2.11 (1/3 of the reference). Arms: E0 repeat; E1 `react_check_every 1`; E2
`react_frag_charge_ensemble false`; E3 E1+E2; E4a/b `rev_bo2_form` 0.05/0.2 (formation threshold, default 0.1); E4c/d
`rev_tr_begin` 0.01/0.05 (undo threshold of an order-switch formation at s = 0, default 0.02). Added before the runs
(after reading `method_factory.cpp`): E1x `react_check_every 5`, E0ev E0 with `CURCUMA_REACT_EVENTLOG=1`. Added after the
E0-E4 results (diagnostic, not criteria): E5 `hb_update_force_every 1`, C5 the same in `topology_mode constant`.

## Result against the criterion

| arm | median drift (n = 6) | w/o Cl-O runs (n) | undo events median / sum | explains (>= -2.11) |
|---|---|---|---|---|
| ref Q7 react | -6.33 | -6.37 (5) | 265 / 1893 | - |
| E0 repeat | -6.33 | -6.37 (5) | 265 / 1893 | bitwise = Q7 (6/6, every Etot row) |
| E1 check_every 1 | -6.33 | -6.37 (5) | 265 / 1893 | no: bitwise = E0 (6/6) |
| E1x check_every 5 | -5.49 | -4.99 (5) | 223 / 3875 | no |
| E2 ensemble false | -7.66 | -7.44 (5) | 173 / 1084 | no |
| E3 both | -7.66 | -7.44 (5) | 173 / 1084 | no: bitwise = E2 (6/6) |
| E4a bo2_form 0.05 | -8.43 | -8.49 (3) | 643 / 6899 | no |
| E4b bo2_form 0.2 | -3.66 | -3.66 (6) | 108 / 661 | no (closest) |
| E4c tr_begin 0.01 | -5.74 | -5.74 (4) | 201 / 8001 | no |
| E4d tr_begin 0.05 | -9.55 | -10.10 (3) | 441 / 8035 | no |
| E5 HB lists every call | -5.48 | -6.02 (3) | 253 / 1711 | no |
| C5 constant + HB every call | -0.56 | -0.56 (6) | 0 | control (Q7 constant: -1.19 to +14.56) |

**No arm explains the loss.** (a) is refuted by construction: `createNativeGfnff()` sets `react_check_every = 1` for
every revgfnff run (`method_factory.cpp:570`), so Q7 already scanned every call; "the undo is seen up to 4 calls late"
in Q7 was wrong. An explicit 5 (E1x) changes the trajectory and drifts slightly less. (b) is refuted: without the
charge variants the drift stays (E2). (d) moves the drift with the number of undo events (E4a/E4d more events, more
loss; E4b fewer events, -3.66) but no tested value reaches the criterion. Sums of events include runs with Cl-O
chemistry (thousands of events in single runs); the medians do not depend on them.

## Where the energy goes (diagnostics, defined after the arm results)

Etot change per md.log data row (0.25 fs) at offsets from the row that contains an undo ('REACT bond broken'), sum
over runs without Cl-O formation (kcal/mol, `offsets.out`); "logged" = sum of the `REACT rebuild` dE_jump of those undos.

| arm (runs, undo rows) | row -1 | row 0 (undo) | logged dE_jump | row +1 | rows +2..+4 | rest (25 ps or less) |
|---|---|---|---|---|---|---|
| E0 (5, 1181) | +2.2 | -71.3 | -72.7 | -55.5 | +2.1 | -17.5 |
| E0 h3o only (3, 755) | +1.5 | -48.0 | | -24.2 | +2.6 | -11.2 |
| E2 h3o only (3, 309) | -0.0 | -3.0 | | **-73.1** | +1.8 | -12.2 |
| E4b (6, 657) | +0.3 | -23.9 | -24.6 | -45.5 | -2.5 | -14.4 |
| E5 (3, 788) | -0.4 | -57.4 | -57.9 | -13.0 | +2.7 | -8.7 |
| Q7 dt 0.25 (3, 718) | -0.4 | -51.9 | -51.8 | -13.4 | +3.9 | -5.0 |
| Q7 dt 0.0625 (4, 974) | -1.1 | -46.4 | -45.0 | -34.7 | +3.1 | -9.9 |

- **Two channels, both at the undo.** Row 0 equals the logged dE_jump in every arm (difference -2.4 to +1.9 kcal/mol per
  arm, `events.out`): the measured rebuild jump is exactly what the dynamics sees in that row. Row +1 (the next 0.25 fs)
  loses about as much again and is logged nowhere; rows -4..-1 and +2..+4 are flat. Without charge variants (E2 h3o)
  almost all of it is in row +1 (-73 vs -3 logged). The rest of the time drifts like the constant control.
- **Not an integration error**: row +1 per undo is -0.019 / -0.047 / -0.036 kcal/mol at dt 0.25 / 0.125 / 0.0625 fs
  (1, 2, 4 MD steps per row), no dt^2 or dt scaling.
- **The HB lists move it**: with the HB/XB lists rebuilt every call (E5) row +1 shrinks from -0.047 to -0.016 per undo
  and row 0 grows (-0.060 to -0.073): the hidden part is the H-bond list catching up with the new topology one or more
  calls after the undo (`hb_update_force_every` 10 by default). The total per undo stays (-0.107 vs -0.089).
- Drift scales with the number of undo events: dEtot = -12.1 - 0.053 x n_undo kcal/mol per 5 ps (n = 29 ensemble runs
  without Cl-O, r = -0.69); the intercept (-2.4 kcal/mol/ps) is larger than the controls (C5 -0.56, n = 6).

## The -15.2 kJ/mol step of Q7 (n = 1, resolved)

`REACT_EVT` prints bond, angle, dihedral, inversion, brep, nbrep, Coulomb, dispersion, HB, over, BATM. Its gap (-53.2
kJ/mol) is not a missing term: in a blended call (transition in flight) `FFWorkspace::calculate()` writes the
difference between the blended energy and the sum of the blended components into the Coulomb field
(`ff_workspace.cpp:1626`, end of the corner blend), after the undo (no transition) that part is reported nowhere. Coulomb
(+52.6) and the gap (-53.2) are one quantity: -0.6 kJ/mol. The step is **HB -10.9 + bond -3.7 (the HB-modulated X-H bond
term) + Coulomb/rest -0.6 kJ/mol**, i.e. an H-bond appearing at the undo. Over all E0ev undo events (deduplicated per
pair and event, master and variant instances, unweighted): `revert_form_undone` n = 1343, sum -228.7 kJ/mol, of which
HB -259.7, angle -53.1, Coulomb+gap +84.3.

## Cause and code places (sketch only, nothing built)

Cause: an undone formation at s = 0 is not an identity on the energy. While the formation is in flight the slot
topology carries the H...O pair as a bond, and the H-bond lists (and the bond-HB cross reference of the X-H bond term)
are detected on that topology; the s = 0 corner therefore lacks the H...O hydrogen bond that the pre-formation surface
had. The undo regenerates the slot (`GFNFF::finishTransition`, `gfnff_method.cpp:20154-20199`, revert branch called from
`detectReactiveBondChanges` 3449-3453) and the H-bond term returns, part at once (row 0, logged), part at the next HB
list rebuild (`GFNFF::updateHBXBIfNeeded`, `hb_update_force_every` 10, row +1, not logged). Each formation/undo cycle thus loses about
one contact H-bond's worth of energy, 0.1 kcal/mol on average (-3.7 kcal/mol in the largest event). The HB mechanism is
the leading explanation, supported by the term split and by E5; it is not shown that corner 0 lacks the triple (no
trace of the per-corner HB list was taken).

Minimal fix (to be decided): an undo at s = 0 must return the energy of the corner it returns to. Either (i) keep the HB
/XB lists and bond-HB data of each corner consistent with that corner's topology from the start of the transition (the
s = 0 corner keeps the H...O triple, so the undo changes nothing), or (ii) undo in place, as `rev_fading_remove_in_place`
does for fading wells: restore the stored base corner's parameter set and HB lists instead of regenerating at the
current geometry, and run the HB re-detection in the same call (no deferred part). Acceptance: dE_jump at undo events
and row +1 both ~0, react NVE median drift within 1/3 of the reference or at the control.

## Limits and counter-questions

- 2 clusters, 3 seeds, 5 ps, 800 K; n = 6 per arm; medians with n = 6 are coarse (E1x -5.49 vs -6.33 is inside the
  seed spread). Runs with Cl-O formation (17 of 66 react runs) carry thousands of events and positive or negative drift.
- Row-offset and HB diagnostics were defined after the arm results; they locate the loss, they are not criteria.
- What would refute the HB explanation? A per-corner HB-list trace showing the H...O triple present in the s = 0 corner
  during the flight, or a fix of (i)/(ii) that leaves row 0 + row +1 unchanged. Neither is measured.
- `react_check_every` and the docs: Q7's text ("react_check_every 5") is corrected here; the PARAM help of
  `react_check_every` does not mention the preset value 1.
- Not tested: other `rev_bo2_form`/`rev_tr_begin` values, `rev_form_switch weight`, cooldown, larger systems, NVT.

**Correction (Dec 9, 2026, found in Q9):** the NVE runs of Q7/Q8 ran at a time step of 0.25 fs, not 0.125 fs: the restart file dT overrides `-md.time_step` (log "time_step 0.2500 fs"). The Q7 dt series (0.25 / 0.125 / 0.0625) therefore all ran at 0.25 fs, so the statement "not integration error" is unsupported by it; the Q8/Q9 cause analysis (stale charges in the undo call, see REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md) does not depend on dt.
