# RWP-Q Q6: discrete bond perception in react proton-transfer scans - application problem or single-point artefact? (Dec 8, 2026)

🤖 AI-generated, ⚙️ machine-measured only, human review pending. Measurement only; no code changed, no opt-in built.
Binary `release_m/curcuma` (CPU, HEAD `5d8bf0bb`, rebuilt before the run, clean `src/`). Scripts and raw data:
`test_cases/revgfnff_q6/` (`g1_carried_scan.py` -> `g1/`, `g1_roundtrip.py` -> `g1_rt/`; per-run logs with the
`CURCUMA_REACT_EVENTLOG` lines in `logs/`). No ORCA run; frames and reference profiles are the A2 jobs of `_q0_orca`
(F0.2, [REV_GFNFF_Q4_PROTON_TRANSFER_2026-12-07.md](REV_GFNFF_Q4_PROTON_TRANSFER_2026-12-07.md)).

## Question and gates (fixed by the operator before the work)

Q5 part A ([REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md](REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md)
A.3) placed the 83 kcal/mol step of the ClH2O- scan at the pass-1 bond perception of each fresh react single point.

- **G1**: the same scan with the react state carried from frame to frame: largest neighbour step < 20 kcal/mol? If yes,
  the step is an artefact of independent single points; stop and report.
- **G2** (react MD through the bond boundary) and the opt-in were to follow only if G1 kept the step. G1 removed it, so
  **G2 was not run and nothing was built.**

## Method of G1

`curcuma -sp path.xyz -batch true -batch_reuse_topology true` keeps one `EnergyCalculator` (one `GFNFF` instance with
its react slots, transition windows and fading wells) and calls `updateGeometry()` + `CalculateEnergy()` per frame,
i.e. the call sequence of an MD run without the integrator (`main.cpp`, batch branch). `reuse_topology_check` acts
only in `topology_mode auto` (`gfnff_method.cpp`), so it does not touch the react state. The react scan runs every
call (`-gfnff.react_check_every 1`; arm `fwd_def` keeps the default cadence, every 5 calls or 0.25 Bohr). Variants
`b2_react` and `b2_csr_react` of F0.2 (revgfnff + `topology_mode react` + `react_frag_charge_ensemble` +
`react_frag_proton_assign`, the latter + `rev_charge_state_ref`).

Paths per system: `fresh` (a new calculator per frame, batch without reuse = the F0.2 numbers), `fwd`/`bwd` (carried along
the original frames, spacing 0.05 A in r_DH), `fine10_fwd`/`fine10_bwd` (9 linearly interpolated geometries between
neighbour frames, energies read at the original frames), `fine40` (39 interpolated), `rt10` (fine10 forward and back in
one instance). Metric as F0.2: difference curve E - E_ref minus its mean, largest neighbour step (at the original frames)
and rms; in addition the largest raw step |E_i+1 - E_i| on the fine path.

Check of the harness: `fresh` reproduces F0.2 exactly (ClH2O- 82.95 / rms 42.34; median rms 6.56, n = 7). All 126 runs
exit 0, no frame failed.

## G1 result (n = 7 systems, 110 frames)

Largest neighbour step of the difference curve (kcal/mol) / rms; in brackets the largest raw step on the path.

| system | fresh | fwd | bwd | fine10_fwd | fine10_bwd | fine40 fwd / bwd raw step |
|---|---|---|---|---|---|---|
| **ClH2O-** | **82.95** / 42.34 [79.8] | **11.63** / 23.81 | **13.05** / 34.48 | 11.63 / 23.85 [0.99] | 12.99 / 34.54 [1.08] | 0.25 / 0.27 |
| FH2O- | 34.09 / 61.53 | 24.16 / 37.44 | 28.11 / 53.30 | 24.16 / 37.39 [2.66] | 28.31 / 53.30 [3.17] | 0.67 / 0.80 |
| H5O2+ | 8.44 / 5.90 | 4.68 / 5.76 | 5.20 / 4.11 | 4.68 / 5.78 [0.50] | 5.20 / 4.11 [1.07] | 0.13 / 0.27 |
| H7O3+ | 9.20 / 4.84 | 13.38 / 13.26 | 7.16 / 5.16 | 13.38 / 12.91 [1.51] | 7.12 / 5.15 [1.05] | 0.38 / 0.26 |
| H9O4+ | 8.92 / 5.51 | 15.95 / 13.07 | 8.41 / 6.16 | 12.31 / 12.10 [1.55] | 9.10 / 6.52 [1.19] | 0.39 / 0.30 |
| N2H7+ | 23.28 / 6.56 | 5.15 / 4.42 | 11.04 / 4.98 | 6.11 / 4.37 [0.75] | 11.89 / 5.11 [1.59] | 0.19 / 0.40 |
| OH-...H2O | 9.16 / 10.04 | 16.01 / 18.70 | 11.04 / 14.65 | 14.80 / 18.09 [1.43] | 11.09 / 14.43 [1.11] | 0.36 / 0.28 |
| median rms | 6.56 | 13.26 | 6.16 | 12.91 | 6.52 | |

`b2_csr_react`: the four cations and OH-...H2O identical to `b2_react`; ClH2O- fresh 78.11 -> fwd 27.51, bwd 26.56 (fine10
raw step 3.46 -> fine40 0.87); FH2O- 25.72 -> 31.32 / 33.69 (fine40 0.86 / 0.92). `fwd_def` (default scan cadence, fine10
grid) equals `fine10_fwd` in all 14 cases.

- **G1 met for ClH2O-**: the largest neighbour step falls from 83 to 11.6 (forward) / 13.0 (backward). The events are
  the same as in the fresh scan (log: H-Cl `begin_form` at r/thr 1.61, `complete_form_kept`, O-H `begin_break`,
  `complete_break_kept`), but carried through the stage-1b blend; the total energy jump at each event is 0.0000 kJ/mol
  (`REACT_EVT`, first column).
- **The remaining steps are slopes, not discontinuities**: the largest raw step on the path shrinks with the spacing in
  all 14 cases (ClH2O- 0.99 -> 0.25 kcal/mol from 0.005 to 0.00125 A spacing, factor 4 for factor 4). The 11-28 kcal/mol
  between neighbour frames is a steep but continuous segment of the carried surface.
- With CSR, the ClH2O- 26.6-27.5 (above 20) sits at frames 5 -> 6 and has the same size in `fresh`: the CSR offset is the
  same function of the geometry in all paths (difference b2_csr - b2 per frame identical in `fresh` and `fine10_fwd`); it
  is the charge-state blend of `rev_charge_state_ref`, not bond perception (also a slope: 3.46 -> 0.87).

## Side finding: the carried surface is history-dependent (hysteresis)

Round trip `rt10` (forward and back in one instance): the energy at the same geometry depends on the direction it was
reached from.

| system | max abs(E_back - E_there) at one frame | E_back - E_there at the start frame | events left in flight at the end |
|---|---|---|---|
| ClH2O- | 17.5 | +17.5 | H-Cl `begin_break` (r/thr 1.60), no `complete_break` |
| FH2O- | 8.8 | -3.0 | |
| H5O2+ | 16.4 | +16.4 | |
| H7O3+ | 22.7 | +22.7 | |
| H9O4+ | 45.9 | +44.8 | form/revert chatter of two further O-H pairs (2 x `revert_form_undone` each) |
| N2H7+ | 13.7 | +13.7 | |
| OH-...H2O | 48.7 | +48.7 | `begin_break` of the formed O-H, no completion |

n = 7, b2_react (b2_csr_react identical). After one return the start geometry is 13.7-48.7 kcal/mol higher in 6 of 7
systems (FH2O- -3.0) because the break transition of the bond formed on the way out begins at r/thr 1.60 and has not
completed when the proton is back. Within one direction the surface is continuous (above), so an MD trajectory sees no
step, but its potential energy at a given geometry carries the history of the last proton exchange. The carried forward
scan is also worse in shape than the fresh one (median rms 12.9-13.3 vs 6.56; backward 6.2-6.5): the topology lags the
geometry. Whether this matters in MD (heating/cooling per back-and-forth exchange, history-dependent populations) is
not measured here; G2 would be the place.

## Answer

Discrete pass-1 bond perception produces steps only when every geometry is a fresh react single point. With the state
carried (as in MD, NEB/opt paths that keep one instance), the steps disappear: n = 7 systems, both directions, largest
raw step <= 3.2 kcal/mol at 0.005 A spacing (FH2O-; the other six <= 1.6) and <= 0.8 at 0.00125 A for b2_react. A lever on the perception thresholds is not
needed for react MD or carried paths; it would only matter for single-point workflows (hold-out sets, single-point
benchmarks, `-sp` scans), where the step is a property of the protocol.

## Limits and counter-questions

- Frozen r2SCAN-3c frames, no curcuma relaxation; shape reference only (r2SCAN-3c is weak for anions, F0.2).
- n = 7 systems, one path each; "carried" is an MD call sequence without integrator, thermostat or velocities. Steps in
  real react MD (stage-1b windows entered at larger displacement per call, several simultaneous events, H9O4+-type
  chatter) are not excluded by this; G2 was not run because the gate said stop.
- What would refute "artefact of single points"? A carried path or an MD trajectory with a step > 20 kcal/mol at a
  proton exchange. None in 14 carried scans (+14 fine40 + 14 round trips); MD not measured.
- Open: is the hysteresis (13.7-48.7 kcal/mol per round trip, n = 7) a defect for MD? Suggested measurement: G2 as
  specified plus the potential energy at recurring proton positions before and after an exchange-and-return, and the
  drift of NVE MD over many exchanges.
- `b2_csr_react` keeps a 26-28 kcal/mol slope (ClH2O-) from the CSR charge-state blend; not a bond-perception effect.
