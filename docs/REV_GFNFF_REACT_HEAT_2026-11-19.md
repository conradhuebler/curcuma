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
| `hb_qassist_bounded` (+ `hb_qassist_rsat` 1.5 A) | radial factor continued below r_sat as exp(-alpha (r_sat - r0) + 1 - exp(-alpha (r_sat - r))) (C1, at most e F(r_sat)); saturation only since the split below | `calcHBQAssistImpl`, CUDA `k_rev_hb_triples` |
| `hb_qassist_kcap` (kcal/mol, 0 = off; split of Nov 19, 2026) | K_t = min(K_t, kcap) at every distance | `buildHBQAssistTriples`, `exportRevHBCandidates` (the device kernel receives the capped K) |
| `rev_react_p1_definite` | a react slot or corner whose Phase-1 block is not positive definite on the fragment-charge constraints (Cholesky of Z^T A Z) is refused like a set outside the repulsion domain | `EEQSolver::calculateTopologyChargesMultiRHS`, `GFNFF::reactParameterSetDefect` |

Plugin ABI 16 -> 17 (RevSettings, HBQAssistParams, EEQSolver members); 17 -> 18 with the split (HBQAssistParams).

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

🤖 AI-generated, ⚙️ machine-measured. 15 Arme x 2972 Strukturen (GMTKN55 2442, MOR41 95, S30L-CI 90, Zucker 345) = 44580 Laeufe, 0 Fehler, CPU, 1 Thread,
Binary des react-Heiz-Agenten (md5 `0fe37559802aa68b5978e0efb57f797e`); Kontrollen Standard = A1 und ALL = A2 der Gesamtmessung bitgleich (2972/2972, in 8 gedruckten Stellen).
Rohdaten (nicht versioniert): `_agent_artifacts_2026-11-18/hbq_bounded/` bzw. Scratchpad `hbq_bounded/` (`report.md`, `arms/E_*.json`).

- **Reichweite (n = 2972):** 9 Strukturen aendern sich um mehr als 1e-6 Eh (AHB21 7 von 21, BH76/hoch3fcomp1, WATER27/H3OpH2O2), 2963 sind exakt gleich; MOR41, S30L-CI, Zucker 0.
  Alle Aenderungen positiv (H-Bruecke schwaecher): +5,91 (BH76/hoch3fcomp1), +5,46 (AHB21/2), +2,49, +1,29, +1,07, +0,81, +0,57, +0,32 (AHB21), +0,17 (WATER27). hbq-Tripel treten nur in 25 von 2972 Strukturen auf.
- **Zwei gekoppelte Anteile:** (a) die K-Begrenzung wirkt bei **jedem** Abstand auf Halogenid-Akzeptoren (F-, Cl-: Topologieladung -1,0, K = 12,8 -> 10,4 kcal/mol, 11 von 11 Tripeln; 7 Strukturen, r = 1,59 bis 3,7 A);
  die Fit-Spezies sind OH- und H3O+, F-/Cl- sind nicht gefittet; (b) die Saettigung unterhalb r_sat = 1,5 A trifft nur 4 Strukturen (r = 1,359 bis 1,456 A). Nicht strikt additiv.
  Aufgeloest im Abschnitt "Trennung" unten: der alte Schalter klippte die beiden Ueberschussladungen einzeln (Akzeptor <= 10,4, Donor <= 8,05 kcal/mol), 18,45 ist deren Summe.
- **MAD (kcal/mol, n = Reaktionen; gfnff / Standard / Standard + bounded / ALL / ALL + bounded / ohne hbq):** AHB21 (21) 10,319 / 11,084 / 11,511 / 8,751 / 9,238 / 14,399; BH76 (76) 48,496 / 43,249 / 43,327 / 35,352 / 35,430 / 43,574;
  BH76RC (30) 49,071 / 55,671 / 55,868 / 47,028 / 47,225 / 56,496; WATER27 (27) 21,372 / 8,669 / 8,663 / 6,762 / 6,756 / 16,989. Alle uebrigen Saetze und der Zucker-Spearman aendern sich nicht (auf 3 Stellen 0,000).
  Regel B: 3 Verletzungen (AHB21 +0,43, BH76RC +0,20, BH76 +0,08). Ohne `hbq` aendern sich 23 Strukturen, Maximum 29,6 kcal/mol: der Term selbst ist wichtig, die Aenderung durch den Schalter klein.
- **r_sat-Abhaengigkeit (Strukturen geaendert; AHB21 / WATER27 dMAD):** 0,01 bis 1,25 A: 7; +0,319 / 0,000. 1,5 A: 9; +0,427 / -0,006. 2,0 A: 20; +1,545 / +2,146. 3,0 A: 23; +3,122 / +7,752. Der kuerzeste statische hbq-Abstand ist 1,359 A:
  eine reine Saettigungsvariante mit r_sat <= 1,25 A haette statisch keine Wirkung. Analytisch (nicht gemessen) ist der Radialfaktor bei r = 0,57 A ungebunden 16,99, bei r_sat 1,0 / 1,25 / 1,5 / 2,0 A 10,42 / 6,10 / 3,31 / 0,89; ob r_sat = 1,25 A die react-Mulde ausreichend begrenzt, ist nicht gemessen.
- Nicht geprueft: periodische Systeme, GPU-Kernel, MD, Optimierungen, Gradienten, Metalle, Einzelschalter von ALL einzeln mit dem Schalter. Default-Entscheidung beim Betreiber.


## Trennung: `hb_qassist_bounded` (Saettigung) und `hb_qassist_kcap` (K-Obergrenze) (19.11.2026)

🤖 AI-generated, ⚙️ machine-tested. Der Schalter `hb_qassist_bounded` von 208ec2a1 koppelte zwei Dinge; seit der Trennung:
`-gfnff.hb_qassist_bounded true` (+ `hb_qassist_rsat`, 1,5 A) = nur die Saettigung des Radialfaktors (`calcHBQAssistImpl`, CUDA `k_rev_hb_triples`);
`-gfnff.hb_qassist_kcap <kcal/mol>` (Default 0 = aus) = K_t = min(K_t, kcap) bei jedem Abstand (`buildHBQAssistTriples`, `exportRevHBCandidates`; der Kernel erhaelt das begrenzte K).
Namen ohne Alias (der Schalter war einen Tag alt, ohne Nutzer); wer den alten gekoppelten Schalter will: `hb_qassist_bounded true` + `hb_qassist_kcap 10.4`. Plugin-ABI 17 -> 18 (HBQAssistParams).

- **K-Widerspruch 10,4 gegen 18,5:** der alte Code (gfnff_method.cpp, 208ec2a1) klippte die beiden Ueberschussladungen einzeln, dq_B <= 0,925 - 0,60 = 0,325 (K_acc <= 32 x 0,325 = 10,4 kcal/mol, OH-) und dq_H <= 0,515 - 0,40 = 0,115 (K_don <= 70 x 0,115 = 8,05, H3O+);
  18,45 ist die Summe und wird nur erreicht, wenn Akzeptor und Donor-H zugleich ueber den Fit-Spezies liegen (react-Ladungen). Statisch gibt es nur Halogenid-Akzeptoren ohne Donor-Ueberschuss: dort wirkt 10,4.
  Die neue Obergrenze ist eine Summe (eine Zahl), nicht zwei Ladungsgrenzen; 10,4 = groesstes K einer gefitteten Spezies.
- **Bitgleich bei beiden aus:** `-sp -dump_gradient` 16 Strukturen x gfnff/revgfnff, 1 Thread: 32/32 md5 = `release_cuda3`; 2972/2972 Energien = Standardarm der Vormessung (8 Stellen).
- **Statisch (n = 2972, Standard revgfnff; geaenderte Strukturen > 1e-6 Eh; MAD kcal/mol AHB21 21 / BH76 76 / BH76RC 30 / WATER27 27 Reaktionen):**

| Arm | geaendert | groesste Aenderung | AHB21 | BH76 | BH76RC | WATER27 |
|---|---:|---|---:|---:|---:|---:|
| beide aus | 0 | - | 11,084 | 43,249 | 55,671 | 8,669 |
| Saettigung r_sat 1,0 / 1,25 | 0 / 0 (2972/2972 bitgleich in 8 Stellen) | - | 11,084 | 43,249 | 55,671 | 8,669 |
| Saettigung 1,5 | 4 | BH76/hoch3fcomp1 +1,570 | 11,204 | 43,270 | 55,723 | 8,663 |
| Saettigung 2,0 | 18 | BH76/hoch3fcomp1 +15,000 | 12,461 | 43,446 | 56,171 | 10,815 |
| kcap 10,4 | 7 | BH76/hoch3fcomp1 +4,638 | 11,402 | 43,310 | 55,826 | 8,669 |
| kcap 18,45 | 0 | - | 11,084 | 43,249 | 55,671 | 8,669 |
| beide (1,5 + 10,4) | 9 = alter Schalter (2972/2972 gleich) | BH76/hoch3fcomp1 +5,914 | 11,511 | 43,327 | 55,868 | 8,663 |

  Alle uebrigen Saetze aendern sich in keinem Arm um mehr als 0,0005 kcal/mol MAD.
- **react, Fall B** (M2/fa2/2000 K/r4, dt 0,25 mit ausgeliefertem Cap, n = 1 je Variante; T_max, kleinstes E_hbq eines Tripels):
  aus 9,8e7 K (8,49 ps, E_hbq -13,5 Eh bei r 0,069 A, K 135); Saettigung allein r_sat 1,0 / 1,25 / 1,5: 163047 / 50433 / 36957 K, E_hbq -2,91 / -1,41 / -0,77 Eh, K 175 / 160 / 194 kcal/mol;
  kcap 10,4 allein 5500 K, kcap 18,45 allein 5683 K; Saettigung 1,0 / 1,25 / 1,5 + kcap 10,4: 5467 / 5467 / 7040 K; mit `rev_linear_guard` + `rev_react_p1_definite` (LP) 5087 K mit und ohne Saettigung (kein hbq-Tripel).
  Die react-Ladungen treiben K weit ueber den Fit (bis 194 kcal/mol); die Saettigung allein begrenzt die Mulde nicht, die K-Obergrenze schon.
- **react, Hauptzelle** fa2/2000 K, M2 und M6, r0-r5, dt 0,25 / 0,125 / 0,0625, `-md.rev_dt_cap 0` (n = 36 je Variante; Laeufe mit T_max > 10000 K):

| Variante | > 5 T | T_max max (K) | kleinstes E_hbq (Eh), K (kcal/mol) |
|---|---:|---:|---|
| aus | 2 (M2 r3 dt 0,25 = Fall C; M6 r0 dt 0,0625 = Fall A) | 1,0e7 | -0,07, 11,3 |
| Saettigung 1,0 / 1,25 / 1,5 | 2 / 2 / 1 | 1,0e7 / 1,0e7 / 18039 | -0,07 / -0,06 / -0,04 |
| kcap 10,4; Saettigung 1,25 + kcap 10,4 | 1; 1 (Fall C) | 18039 | -0,06, 10,4 |
| LP | 1 (M6 r1 dt 0,125, hbq) | 41698 | -2,22, 50,1 |
| Saettigung 1,0 / 1,25 / 1,5 + LP | 1 / 1 / 1 (M6 r1 dt 0,125) | 27782 / 35037 / 18154 | -0,79 / -0,80 / -0,42, K 50-101 |
| kcap 10,4 + LP; + Saettigung 1,25; + Saettigung 1,5 | 0 / 0 / 0 | 8890 | -0,09 / -0,08 / -0,05, 10,4 |

  Ergebnis (Messung, kein Default-Vorschlag): bei keinem r_sat <= 1,5 A begrenzt die Saettigung allein die react-Mulde (Fall B und M6 r1 dt 0,125 bleiben ueber 5 T);
  ein statisch bitgleiches r_sat (<= 1,25 A) genuegt nicht. Wirksam ist die K-Obergrenze; statisch kostet sie bei 10,4 die Halogenid-Akzeptoren (7 Strukturen, AHB21 +0,318 MAD), bei 18,45 nichts (0 von 2972), in Fall B wirkt auch 18,45 (5683 K, n = 1).
  Die gekoppelte Variante (Saettigung 1,5 + kcap 10,4) ist statisch gleich dem alten Schalter, in react nicht zwingend: die alte Ladungsklippung liess bis 18,45 zu (Fall B alt 5467 K, neu 7040 K, n = 1).
- **Gates:** FD (h 1e-3 A, alle 3N, r_sat 3,0 + kcap 8, beide aktiv): AHB21/2 6,4e-6, WATER27/OHmH2O3 3,4e-6, BH76/hoch3fcomp1 5,1e-6 Eh/A (ohne Schalter 6,5e-6 / 3,3e-6 / 5,2e-6).
  CPU = CUDA (`-gpu cuda -gpu_strict true`, hbq auf dem Geraet, 4 Strukturen x {aus, Saettigung, kcap, beide}): |dE| <= 5,0e-14 Eh, |dg| <= 3,8e-13 Eh/A, kein Fallback.
  Test `cli_gfnff_16_rev_hbq_bounds` (F-...H2O, neue Bibliotheksstruktur `ahb21-fluoride-water`): je Schalter aus = bitgleich, r_sat 1,25 und kcap 13 wirkungslos, Wirkung von Saettigung (+1,231) und kcap 10,4 (+4,458 kcal/mol), FD.
- Nicht geprueft: periodische Systeme, andere Systeme als fa2 in react, geladene und solvatisierte Systeme in react, ROCm, Laeufe ueber 20 ps, GPU-react (CPU-Fallback), kcap-Werte zwischen 10,4 und 18,45 in der Hauptzelle.

## Default (Betreiberentscheidung 20.11.2026): W5 fuer revgfnff

Entscheidung: `revgfnff` schaltet `rev_react_p1_definite`, `rev_fading_remove_in_place` und `hb_qassist_kcap 18.45` standardmaessig ein (Preset in `method_factory.cpp`
`createNativeGfnff`, nach demselben Muster wie `inversion_role_rule`). Die beiden react-Schalter nur bei `-gfnff.topology_mode react`; `kcap` immer. Ein ausdrueckliches Flag (flach
oder unter `gfnff`) gewinnt. Plain `gfnff` bleibt unveraendert (die PARAM-Defaults und die Hardcoded-Fallbacks stehen weiter auf false/false/0). **Nicht** im Default: `rev_linear_guard`
(aendert alle 36 M1-Trajektorien) und `hb_qassist_bounded` (Saettigung).

**Begruendung (Messkampagnen `react_all` und `react_w5`, 19.11.2026, Sonnet-Agenten, Binary `release_cuda3` md5 `5d94434f5a3e10aa77e6485ea26e8f0e`, alle Zahlen n = Laeufe, Trajektorien divergieren
chaotisch, keine Signifikanzpruefung):**
- Hauptzelle fa2/2000 K (M2 = ALL und M6 = ALL + PW, 3 dt, r0 bis r5, `-md.rev_dt_cap 0`, 20 ps, n = 36): keine Schalter 2 Laeufe ueber 5 T (T_max max 1,02e7 K); W5 (= p1_definite + kcap 18,45 + fading in place)
  0 Laeufe ueber 5 T, 2 ueber 3 T, T_max max 6903 K, 0 Laeufe mit Epot-Sprung >= 100 kJ/mol ausserhalb von Ereignissen (ohne Schalter 4). W5 ist in allen 36 Laeufen bitgleich zu `rev_fading_remove_in_place` allein:
  `rev_react_p1_definite` und `kcap` aendern dort ohne `rev_linear_guard` nichts.
- Fall B (M2/fa2/r4, ausgelieferter dt-Cap, n = 1): ohne Schalter und mit fading allein 9,83e7 K (Ende 8,49 ps); W5 5467 K bis 20 ps. Die Wirkung kommt von `rev_react_p1_definite` und `kcap`, nicht vom Fading-Schalter.
- Vier Restfaelle nach der Variante mit `rev_linear_guard` (7279/6963/6932/6201 K, n = 1 je Fall): unter W5 4891 bis 5666 K, ohne Epot-Sprung.
- NVE (5 Systeme, M1 und M2, 2 ps, n = 1 je Arm und System): W5 bitgleich zu den Standardschaltern in 10/10. Statisch aendert `kcap` 18,45 keine der 2972 Strukturen (GMTKN55 2462, MOR41 95, S30L-CI 90, Zucker 345),
  `rev_react_p1_definite` und das Fading wirken nur in react.
- Warum 18,45: acceptor-Grenze 10,4 (32 x 0,325) + donor-Grenze 8,05 (70 x 0,115) der Fit-Spezies OH- und H3O+; die kleinere Obergrenze 10,4 aendert statisch 7 Halogenid-Strukturen (AHB21 +0,32 kcal/mol MAD).

**Preis und Vorbehalte (nicht wegerklaert):**
- **M1-Trajektorien** (Standard-revgfnff ohne die ALL-Schalter, fa2/meoh2/acoh2, dt 0,25 und 0,125, n = 36): W5 33/36 bitgleich; die 3 Abweichungen (acoh2 r0 dt 0,125, meoh2 r2 und r4 dt 0,125) kommen vom Fading-Schalter
  (`rev_react_p1_definite` und `kcap` einzeln 3/3 bitgleich, Fading 0/3). Vermutung (n = 3): der Schalter greift dort, wo eine Fading-Well-Entfernung stattfindet, also wo der Sprung vermieden wird.
  Eine Variante, die M1 strikt 36/36 bitgleich laesst, wurde nicht gefunden.
- Der Default erzeugt in der react-MD **andere Trajektorien als die Versionen davor**; bit-identische MD-Referenzen mit `topology_mode react` aendern sich in den betroffenen Faellen.
- Gemessen nur fuer fa2 (S22-Formamid-Dimer), meoh2, acoh2 (M1), 2000 K, Seed 42, 20 ps, CPU; andere Systeme, geladene, Loesungsmittel, Zelle, ROCm, Laeufe ueber 20 ps, GPU-react (CPU-Fallback) nicht.
- **`-export_run` / `-import_config`:** Ein Lauf, der das `gfnff`-Modul beruehrt, schreibt alle Registry-Defaults als explizite Schluessel (hier false/false/0); ein Replay ueberschreibt damit das Preset (bekannter Defekt, `REV_GFNFF_RULES_OVERVIEW.md` 5.3, TODO #42).
- Restfaelle ueber 5000 K (n = 1 je Fall): tiefe Mulden (Epot faellt im Peak um etwa 700 kJ/mol), Ursache nicht abschliessend geklaert.
- Test `cli_simplemd_26_gfnff_rev_react_defaults`: ohne Flag wird das Fading in place geloescht (|Sprung| <= 0,5 kJ/mol), mit ausdruecklichem `false` gewinnt das Flag (Sprung -13,09 kJ/mol).

## Restfaelle ueber 5000 K (Sonnet-Messung S4, 20.11.2026, Binary `release_cuda3` md5 `8de39f91e24390b08a82b5dcf48605ae`, n je Zeile)

- Reproduktion: die vier Restfaelle (fa2) bitgleich zum Vorbericht (alle vier Schalter 7279/6963/6932/6201 K; neuer Default 5056/5666/4891/4893 K); Zusatzausgaben (Trajektorie je Schritt, `md_diagnostics`) aendern die Laeufe nicht (14/14).
- **Die Vermutung "tiefe Mulde" ist fuer den neuen Default nicht bestaetigt.** Epot-Abfall im Fenster [t_peak - 200 fs, t_peak + 50 fs] (14 Laeufe): nur der Fall mit allen vier Schaltern M1 r3 faellt um -861 kJ/mol, die anderen drei -196 bis -267, die zehn weiteren Laeufe des neuen Defaults -73 bis -227;
  M2 r2 (neuer Default) startet in einem angeregten Zustand (+850 kJ/mol) und kehrt auf das Normalniveau zurueck.
- GFN2 an denselben Frames (n = 13 Laeufe mit Wert): der Epot-Minimum-Frame liegt im Median -368 kJ/mol (revgfnff) gegen -104 (GFN2) unter dem Mittel der uebrigen 60 Frames (Verhaeltnis 0,37; in 7 von 13 faellt GFN2 hoechstens halb so tief); die revgfnff-Flaeche ist auf den heissen Geometrien 2 bis 4 mal rauer. Auch gfnff faellt gleich tief (-844 gegen -861): kein revgfnff-spezifischer Zusatzterm.
- Tragender Term (`md_diagnostics`): Bond in 11 von 14 Laeufen (M2 r3: Coulomb); E_over und `hbq` tragen nichts, `hbq` ist in keinem der 14 Minimum-Frames sichtbar.
- **Hysterese:** die MD-Energie weicht von der Energie derselben Geometrie mit frischer Topologie (Einzelpunkt) in 62 % von 854 Frames um mehr als 100 kJ/mol und in 46 % um mehr als 300 kJ/mol ab (14 Laeufe); bei M1 mit dem neuen Default 0, bei vielen M2-Laeufen Median -250 bis -930 kJ/mol.
  Detailfall (n = 1): die MD-Epot liegt 476 kJ/mol ueber dem Einzelpunkt, das schliesst sich in 3 Schritten (0,75 fs), die Geometrie-Energie aendert sich nur um -5 kJ/mol.
  **Vorbehalt:** ein Einzelpunkt nimmt die konstante Topologiewahrnehmung, die react-MD rechnet mit Ueberblendungen und Fading-Wells; die Abweichung kann Modelleigenschaft sein. Die widerlegende Messung (Einzelpunkt mit dem MD-Zustand des Frames) fehlt, `-topology_file` greift nicht.
- Geometrie am Minimum-Frame: keine Atome zu nah (0,93 bis 1,57 A, kein H-H unter 1,0 A), 6 von 14 mit einer Ausgangsbindung ueber 2,6 A, 6 von 14 ueberkoordiniert (N mit 4, O mit 3 Bindungen), 8 von 14 mit 1 bis 3 neuen Bindungen (teils protonentransferartig); kein H2- oder Produktmolekuel.
- Haeufigkeit: Epot in der T_max-Zeile mehr als 300 kJ/mol unter dem Mittel der Zeilen davor: neuer Default 1 von 14, alle vier Schalter 3 von 19 (Schwelle und Referenz Wahl des Agenten). Nicht geprueft: GFN2 in zerfallenen Frames, offene Schale, andere Systeme als fa2, Seeds ausser 42, GPU.


## Breite des neuen Defaults (Sonnet-Messung S1, 20.11.2026, Binary `release_cuda3` md5 `8de39f91e24390b08a82b5dcf48605ae`)

🤖 ⚙️, keine Signifikanztests. 1680 Läufe (alle 20 ps, rc 0, NaN 0), 840 Paare neuer Default (W5) gegen alten, csvr, Seed 42, `-md.rev_dt_cap 0`, harmonische Wand wie `md_combined`; Rohdaten `_agent_artifacts_2026-11-18/s1_breadth/` (`report.md`, `all.jsonl`).

- **Kampagnensysteme** (10 Systeme, 600/1200/2000 K, dt 0,25 und 0,125, n = 12 Paare je System und Temperatur): Läufe über 5T M1 1/1, M2 2/1 (alt/neu); über 3T M1 101/101, M2 100/99. Bei 600 K 240/240 bitgleich; Änderung fast nur bei 2000 K in M2 (32 von 120 Paaren nicht bitgleich). Kontrolle fa2 M2 2000 K dt 0,25 r3: 18039 K -> 4891 K.
- **Neue Systeme** (M1, dt 0,25, 1200/2000 K, n = 6 Paare je Zelle, 10 Systeme, 120 Paare): über 5T 28/27, NaN 0/0, bitgleich 94/120. Materiell kühler: caffeine 2000 K r5 (10881 -> 3532 K). Kein Fall materiell heißer (> 1,05 x); nominell heißere Fälle haben Tmax-Unterschiede <= 1 %.
- **Verschlechterung durch den Default belegt: keine** (NaN/Kollaps 0, neu über 5T bei altem nicht: 0). Verbesserung belegt: 4 Läufe materiell kühler (n = 1 je Paar).
- **Weiter katastrophal heiß unter beiden Defaults:** ahb21-fluoride-water q-1 (4 Atome; 6/6 über 5T, Tmax bis 693422 K), water27-ohm-h2o6 q-1 2000 K (Tmax ~59950 K), acoh2 2000 K (über 5T). Ursache nicht untersucht.
- Nicht gemessen: M2 bei neuen Systemen, dt < 0,25 bei neuen Systemen, ohne Wand, andere Seeds, > 20 ps, Vergleich mit gfnff/Referenz (Heiz-/Kollapsstatistik, keine Physik).

## Messregel: dE_jump mit `-gfnff.disp_c6_fused false` (24.11.2026)

react-MD-Statistiken der Rebuild-Sprünge (`dE_jump`, Summe und Summe der Beträge) werden ab sofort mit `-gfnff.disp_c6_fused false` gemessen (gleiche Trajektorie, md5-identisch in 5 ps, 20 ps Seeds 1 und 2, 8 Guard-Seeds, n = 11 Läufe). Grund: Die Diagnose liest die Energie unmittelbar nach dem Rebuild, solange die fusionierte D4-Sicht abgelöst ist; der Dispersionsanteil der Sprünge ist ein Messartefakt (Pt-Fall: Summe +866/-6694 kJ/mol mit fused, -54/+5 ohne). Frühere dE_jump-Summen (Szenarien-Bericht -18731/-20858 kJ/mol, ggf. die Fading-Wells-Messungen) sind nachzuprüfen; Sprünge aus der Epot-Spalte der MD sind nicht betroffen. [docs/REV_GFNFF_PT_STORM.md](REV_GFNFF_PT_STORM.md)
