# revgfnff react MD: heating to explosion after the NaN fix (Nov 19, 2026)

🤖 AI-generated, ⚙️ machine-tested. Human production testing pending. Follows
[REV_GFNFF_REACT_NAN_2026-11-19.md](REV_GFNFF_REACT_NAN_2026-11-19.md). System fa2 is the S22 formamide dimer (12 atoms).

## Reproduction

The three cases reproduce bitwise (status-table columns md5-equal) with `release_cuda3` and an own build of `c8dbc8d6`
with env-gated traces (not committed), n = 1 each:

| case | cell | end |
|---|---|---|
| A | M6 (ALL + `rev_over_partner_weight`), dt 0.0625, `rev_dt_cap 0`, r0 | 14.374 ps, T 1.0e7 K, "unstable" at 14.39 ps |
| B | M2 (ALL), dt 0.25 requested, shipped cap 0.03125, r4 | 5.83 ps Epot -1.84 -> -2.9 Eh, 8.49 ps T 9.8e7 K |
| C | M2, dt 0.25, `rev_dt_cap 0`, r3 | 13.90 ps T 18039 K, runs to 20 ps |

## Energy balance (per step: thermostat work, COM removal, event jumps dE_jump, remaining drift)

Topology events are not the energy source: summed dE_jump over the run +1069 (A, 246 events, 12 with |dE| > 50 kJ/mol),
-369 (B, 1290), +31 kJ/mol (C, 432); CSVR (10 fs) removes them. Each heating is a few steps with a large drift:

- **A, integration over a singular force.** One step at 14374.0 fs adds 122 Eh (drift +3.2e5 kJ/mol) with no event; the
  gradient there is 2841 Eh/A on C2 (6 Eh/A one step before). N4-C2-O12 is 179.998 degrees. Central differences at that
  frame converge to the analytic force only below the feature width: C2 x analytic -2486.5 Eh/A, FD -1.05 (h 1e-3),
  -4.10 (5e-4), -100.3 (1e-4), -2326 (1e-5), -2486.29 (1e-6) A. The gradient is the exact derivative of the energy; the
  energy is bounded but has a cusp at the collinear line (dihedral 9-2-4-12, V 1.37, about 55 %; inversion at C2, fc 3.82,
  about 45 %). d phi/dr and d omega/dr grow as 1/(r sin theta) (same form as `dphidr`/`domegadr` in gfnff_helpers.f90);
  the reference avoids the line only at set-up (`chktors`, > 170 degrees, gfnff_ini2.f90).
- **B, a well without lower bound.** At 5.83 ps H7 bridges N4/O12 (Phase-1 q_H +0.81), and `hb_qassist` (default on for
  revgfnff) lists N4-H7...N3 with K = 38.5 kcal/mol (fitted range at most 18.5) and r(H...N3) = 0.57 A, where its radial
  factor exp(-alpha (r - r0)) is 17: E_hbq = -1.91 Eh in the weighted corner. Epot falls by 1.0 Eh in 50 fs (thermostat
  -2476 kJ/mol in 200 fs, T 21204 K). At 8.49 ps H7 sits 0.069 A from N3, BATM -68 to -157 Eh, 6.2e3 Eh/A, explosion.
- **C, a pole of the Phase-2 EEQ.** From 13.897 ps the slot topology has an indefinite Phase-1 block (lmin on the
  constraint space -0.0145; q_a N3 +2.27, H5 -1.12). Through the q_a-dependent corrections the Phase-2 matrix passes a
  singular point in three steps (lmin 0.037, 0.0037, -0.018); |q| reaches 15.5, the solver falls back to Phase-1 charges
  for one step (Epot +1.66 Eh, "implausible charges") and the two steps leave +0.43 Eh. No event is recorded.

## Measures (opt-in, default off; plain `gfnff` never affected)

| PARAM (`-gfnff.`) | change | where it acts |
|---|---|---|
| `rev_linear_guard` (+ `rev_linear_guard_angle` 170) | torsion and inversion term x f, f = smoothstep(sin^2 theta / sin^2 170 deg), theta = the angle whose collinearity leaves the dihedral/out-of-plane angle undefined; C1, force -> 0 at the line | `ff_workspace_gfnff.cpp` `linearGuard()`, `calcDihedralsImpl`, `calcExtraTorsionsImpl`, `calcInversionsImpl` (host; the GPU hybrid keeps bonded terms on the host) |
| `hb_qassist_bounded` (+ `hb_qassist_rsat` 1.5 A) | radial factor continued below r_sat as exp(-alpha (r_sat - r0) + 1 - exp(-alpha (r_sat - r))) (C1, at most e F(r_sat)); excess charges of K clipped at the fitted species (OH- O -0.925, H3O+ H +0.515) | `buildHBQAssistTriples`, `exportRevHBCandidates`, `calcHBQAssistImpl`, CUDA `k_rev_hb_triples` |
| `rev_react_p1_definite` | a react slot or corner whose Phase-1 block is not positive definite on the fragment-charge constraints (Cholesky of Z^T A Z) is refused like a set outside the repulsion domain | `EEQSolver::calculateTopologyChargesMultiRHS`, `GFNFF::reactParameterSetDefect` |

Plugin ABI 16 -> 17 (RevSettings, HBQAssistParams, EEQSolver members).

## Checks

- Each measure on its case (n = 1): A 20 ps, T_max 4927 K (diverges at 0.38 ps); B 20 ps, 5467 K (diverges at 5.82 ps,
  the H7-O12 formation); C 20 ps, 5315 K (diverges at 11.73 ps, the first indefinite block; 6 refused corners).
- fa2 2000 K, M2 and M6, dt 0.25 / 0.0625 / shipped cap, r0-r5 (n = 36): switches off 3/36 runs with T_max > 10000 K
  (the three cases) and one with Epot_min -814 kJ/mol (M2 r2 cap); all three on 0/36, T_max 4437-8890 K.
- `rev_react_p1_definite` alone, M2 dt 0.25 r0-r5: 5/6 bitwise unchanged (no indefinite block), r3 18039 -> 5315 K.
- Standard switches (M1), fa2 and meoh2 2000 K dt 0.25, n = 12: `hb_qassist_bounded` and `rev_react_p1_definite` 12/12
  bitwise unchanged; `rev_linear_guard` 0/12 (first difference 0.013-3.6 ps: angles beyond 170 degrees occur at 2000 K).
- `-sp -dump_gradient`, 16 structures x gfnff/revgfnff, 1 thread: 32/32 md5-equal to `release_cuda3` with the switches
  off, 32/32 with them on, 32/32 with them on plus the M6 well switches.
- FD gate (h 1e-3 A, all 3N), guard window forced to 120 degrees and r_sat 3.0 A (both active): caffeine 2.9e-6,
  OH-(H2O)6 2.7e-6, H3O+(H2O)2 9.6e-7 Eh/A (the same as without the switches).
- CPU = CUDA (`-gpu cuda -gpu_strict true`, hbq on the device) with the switches active: |dE| <= 1.6e-13 Eh,
  |dg| <= 1.1e-13 Eh/Bohr, 3 structures.
- Test `cli_simplemd_24_gfnff_rev_linear_guard` (formamide, restart with N-C-O 179.9995 degrees, 10 fs, about 1 s):
  T_max 597061 K without (fails on `release_cuda3`), 3509 K with the guard.
- `ctest -L "gfnff|rev|charges|structinv"` (CUDA build): 422/426; the four failures are the known ones
  (`gfnff_gpu_charge_groups`, `cli_gfnff_06_eeq_solver_control`, `cli_simplemd_18_gfnff_rev_nve_vs_gfnff`,
  `cli_confsearch_05_seed_cold_bias`).
- Standard switches (M1) and gfnff (M0), fa2 and meoh2 2000 K, dt 0.25 with and without the cap, n = 36: 0 runs above
  5 T, no step with drift above 10 kJ/mol, largest gradient 2.1 Eh/A; one run (meoh2 M1 r4, cap) has Epot_min
  -556 kJ/mol from the bond term, not from hbq (not assigned to a mechanism, n = 1).

## Open

- Silent re-parametrisation: `removeOrphanFadingWells()` regenerates the slot list when a fading well is dropped; the
  neighbours' bond parameters change with it (C2-N4 fc -0.265 -> -0.183) and Epot jumps by +362 kJ/mol without an event
  (fa2 M2 r2 dt 0.0625, with all three switches on, T_max 8890 K; n = 1).
- `rev_linear_guard` changes ordinary 2000 K trajectories (above); a narrower window was not measured.
- Not tested: other systems than fa2 (meoh2 only under M1), charged/solvated/periodic systems, ROCm, runs longer than
  20 ps, GPU react MD (CPU fallback), temperatures other than 2000 K.

## Statische Wirkung von `hb_qassist_bounded` (Messung 19.11.2026, Sonnet-Agent)

🤖 AI-generated, ⚙️ machine-measured. 15 Arme x 2972 Strukturen (GMTKN55 2462, MOR41 95, S30L-CI 90, Zucker 345) = 44580 Laeufe, 0 Fehler, CPU, 1 Thread,
Binary des react-Heiz-Agenten (md5 `0fe37559802aa68b5978e0efb57f797e`); Kontrollen Standard = A1 und ALL = A2 der Gesamtmessung bitgleich (2972/2972, in 8 gedruckten Stellen).
Rohdaten (nicht versioniert): `_agent_artifacts_2026-11-18/hbq_bounded/` bzw. Scratchpad `hbq_bounded/` (`report.md`, `arms/E_*.json`).

- **Reichweite (n = 2972):** 9 Strukturen aendern sich um mehr als 1e-6 Eh (AHB21 7 von 21, BH76/hoch3fcomp1, WATER27/H3OpH2O2), 2963 sind exakt gleich; MOR41, S30L-CI, Zucker 0.
  Alle Aenderungen positiv (H-Bruecke schwaecher): +5,91 (BH76/hoch3fcomp1), +5,46 (AHB21/2), +2,49, +1,29, +1,07, +0,81, +0,57, +0,32 (AHB21), +0,17 (WATER27). hbq-Tripel treten nur in 25 von 2972 Strukturen auf.
- **Zwei gekoppelte Anteile:** (a) die K-Begrenzung wirkt bei **jedem** Abstand auf Halogenid-Akzeptoren (F-, Cl-: Topologieladung -1,0, K = 12,8 -> 10,4 kcal/mol, 11 von 11 Tripeln; 7 Strukturen, r = 1,59 bis 3,7 A);
  die Fit-Spezies sind OH- und H3O+, F-/Cl- sind nicht gefittet; (b) die Saettigung unterhalb r_sat = 1,5 A trifft nur 4 Strukturen (r = 1,359 bis 1,456 A). Nicht strikt additiv.
  Offen: die K-Obergrenze liegt in der Messung bei 10,4 kcal/mol, der react-Agent nannte "im Fit hoechstens 18,5"; nicht aufgeloest.
- **MAD (kcal/mol, n = Reaktionen; gfnff / Standard / Standard + bounded / ALL / ALL + bounded / ohne hbq):** AHB21 (21) 10,319 / 11,084 / 11,511 / 8,751 / 9,238 / 14,399; BH76 (76) 48,496 / 43,249 / 43,327 / 35,352 / 35,430 / 43,574;
  BH76RC (30) 49,071 / 55,671 / 55,868 / 47,028 / 47,225 / 56,496; WATER27 (27) 21,372 / 8,669 / 8,663 / 6,762 / 6,756 / 16,989. Alle uebrigen Saetze und der Zucker-Spearman aendern sich nicht (auf 3 Stellen 0,000).
  Regel B: 3 Verletzungen (AHB21 +0,43, BH76RC +0,20, BH76 +0,08). Ohne `hbq` aendern sich 23 Strukturen, Maximum 29,6 kcal/mol: der Term selbst ist wichtig, die Aenderung durch den Schalter klein.
- **r_sat-Abhaengigkeit (Strukturen geaendert; AHB21 / WATER27 dMAD):** 0,01 bis 1,25 A: 7; +0,319 / 0,000. 1,5 A: 9; +0,427 / -0,006. 2,0 A: 20; +1,545 / +2,146. 3,0 A: 23; +3,122 / +7,752. Der kuerzeste statische hbq-Abstand ist 1,359 A:
  eine reine Saettigungsvariante mit r_sat <= 1,25 A haette statisch keine Wirkung. Analytisch (nicht gemessen) ist der Radialfaktor bei r = 0,57 A ungebunden 16,99, bei r_sat 1,0 / 1,25 / 1,5 / 2,0 A 10,42 / 6,10 / 3,31 / 0,89; ob r_sat = 1,25 A die react-Mulde ausreichend begrenzt, ist nicht gemessen.
- Nicht geprueft: periodische Systeme, GPU-Kernel, MD, Optimierungen, Gradienten, Metalle, Einzelschalter von ALL einzeln mit dem Schalter. Default-Entscheidung beim Betreiber.

