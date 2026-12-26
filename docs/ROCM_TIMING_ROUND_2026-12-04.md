# ROCm: gemeinsame Zeitrunde alt gegen neu, 2026-12-04

ALT = `origin/devel/methods` (`cf768062`), NEU = `feature/rocm-potential` bei `90ff4494`. Ein Rechner, RX 9060 XT (gfx1200), beide aus
Worktrees mit denselben `USE_*`/`CURCUMA_*`-Schaltern gebaut (andere Cache-Eintraege nicht verglichen), jedes Binary mit seiner eigenen
`libcurcuma_rocm.so` (ueber `/proc/PID/maps` geprueft). Abwechselnd ALT, NEU, unter `flock`, frisches Arbeitsverzeichnis je Lauf,
`-gpu rocm -gpu_strict true`, n = 5 fuer Laeufe unter 5 s, sonst n = 3 (Caffein n = 12). Wandzeit des Prozesses. Roh: `scratchpad/timing/raw.csv` (nicht im Repository).

## Ergebnis

| workload | OLD med (min-max) s | NEW med (min-max) s | NEW/OLD | n | max rc | max |dE| Eh | max |dgrad| | md5 within side equal |
|---|---|---|---|---|---|---|---|---|
| gfn2_sp_caffeine | 1.357 (0.758-1.419) | 1.394 (1.351-1.401) | 1.027 | 12/12 | 0 | 6.0e-11 | 6.1e-06 | [True, True] |
| gff_md_pep20 | 1.854 (1.815-1.857) | 1.859 (1.853-1.866) | 1.003 | 5/5 | 0 | 0.0e+00 |  | [None, None] |
| gff_sp_peo201chain | 1.339 (1.334-1.346) | 1.345 (1.339-1.348) | 1.004 | 5/5 | 0 | 2.8e-14 | 1.4e-14 | [True, True] |
| gff_sp_water500 | 1.735 (1.731-1.758) | 1.720 (1.718-1.723) | 0.991 | 5/5 | 0 | 5.7e-14 | 1.5e-14 | [True, True] |
| gfn2_sp_urea197 | 2.428 (2.417-2.430) | 2.178 (2.176-2.187) | 0.897 | 5/5 | 0 | 2.4e-11 | 1.9e-05 | [True, True] |
| gfn1_sp_urea197 | 2.091 (2.075-2.097) | 2.067 (2.061-2.073) | 0.989 | 5/5 | 0 | 4.2e-11 | 4.9e-06 | [True, True] |
| gfn2_sp_water500 | 52.980 (52.957-53.210) | 18.510 (18.503-18.537) | 0.349 | 3/3 | 0 | 6.3e-11 | 2.2e-06 | [True, True] |
| gfn1_sp_water500 | 86.709 (86.701-86.749) | 38.607 (38.601-38.620) | 0.445 | 3/3 | 0 | 3.6e-10 | 5.1e-06 | [True, True] |
| OPTIN_gfn2_sp_water500_oz9 | 53.273 (53.007-53.286) | 14.302 (14.241-14.346) | 0.268 | 3/3 | 0 | 3.4e-11 | 2.3e-06 | [True, True] |
| OPTIN_gfn1_sp_water500_oz9 | 86.886 (86.854-86.983) | 26.847 (26.843-26.918) | 0.309 | 3/3 | 0 | 3.4e-10 | 5.1e-06 | [True, True] |
| gfn2_opt5_urea197 | 4.052 (4.052-4.150) | 2.830 (2.794-2.837) | 0.698 | 3/3 | 1 | 1.0e-06 |  | [None, None] |
| gff_md_pep20L | 6.894 (6.884-6.915) | 6.930 (6.908-6.953) | 1.005 | 3/3 | 0 | 0.0e+00 |  | [None, None] |
| gff_md_peo201chain | 2.374 (2.346-2.376) | 2.312 (2.304-2.315) | 0.974 | 3/3 | 0 | 0.0e+00 |  | [None, None] |
| gff_md_peo201chainL | 11.422 (11.383-11.569) | 10.668 (10.632-10.709) | 0.934 | 3/3 | 0 | 0.0e+00 |  | [None, None] |
| gff_sp_urea400w1000 | 3.714 (3.700-3.748) | 3.706 (3.696-3.715) | 0.998 | 3/3 | 0 | 0.0e+00 | 2.6e-14 | [True, True] |
| gff_sp_peo201x2w1500 | 4.350 (4.343-4.365) | 4.347 (4.336-4.361) | 0.999 | 3/3 | 0 | 0.0e+00 | 2.1e-14 | [True, True] |
| gfn2_sp_water216pbc | 2.496 (2.117-2.497) | 2.232 (2.199-2.242) | 0.894 | 5/5 | 0 | 8.8e-11 | 1.1e-06 | [True, True] |

Notes
- OLD = cf768062 (origin/devel/methods), NEW = 90ff4494 (feature/rocm-potential HEAD), both built in Release with identical cache options, each binary loads its own libcurcuma_rocm.so (checked in /proc/PID/maps). The existing release/curcuma was built at 238d1870, before HEAD, and was not used.
- Wall = perf_counter around the process, GPU lock held, alternating OLD/NEW, fresh cwd per run. Raw: raw.csv, RESULT.csv; gradients in gkeep/.
- gfn2_sp_caffeine: first run of each batch 0.76 s on OLD (n=12 median shown; alternating n=7 repeat: OLD 1.362, NEW 1.394, ratio 1.023). Steady-state NEW is +0.037 s (startup of the xtb path).
- OPTIN_* rows: NEW with -xtb.rocm_ozaki_slices 9; OLD does not know the switch (ignored), its time is the OLD default. Compare NEW opt-in with the NEW default rows above (gfn2 water500 14.30 vs 18.51 s; gfn1 26.85 vs 38.61 s).
- MD rows: wall of the whole run (200 or 2000 steps of 1 fs); energy column compares the step-0 Epot (later steps differ by random velocity seed). Step time = (L - short)/1800 steps: pep20 OLD 2.80 / NEW 2.82 ms, peo201-chain OLD 5.03 / NEW 4.64 ms.
- gff_sp_water216pbc not measurable: cell L = 18.63 A is too small for the default GFN-FF repulsion/HB/XB radii (error on both sides); periodic GFN2 measured.
- gfn2_opt5_urea197 (-opt.max_iterations 5) exits 1 on both sides (not converged, expected); energy column = energy after step 5.
- Gradient md5 is identical within a side but differs between sides for gfn1/gfn2 (max |dg| 1.9e-5 Eh/A gfn2 urea197, relative to max|g| 0.31); GFN-FF gradients agree to 2.6e-14.

## Lesart

- Groesstes Verhaeltnis NEU/ALT in der Runde: GFN2 `-sp` Caffein 1,027 (ALT 1,357 s, NEU 1,394 s, n = 12). Eine volle Wiederholung der Runde
  (gleiche Workloads, Reihenfolge, Alternation) gab wieder 1,027 (ALT 1,357, NEU 1,394 s, n = 12), alle anderen 16 Verhaeltnisse
  wichen um hoechstens 0,007 ab. Ursache: Platzierung auf den CPU-Kernen, nicht der Code. Dieselben Binaries
  (n = 10 je Seite, abwechselnd, `taskset`): Kern 3 ALT 1,349 s, NEU 1,342 s (0,995); Kern 9 ALT 1,406 s, NEU 1,397 s (0,993). Ohne
  Festlegung je nach Kern 1,33 bis 1,42 s fuer beide Binaries (5 Kerne, n = 4 je Seite), bei strikter Alternation mit gleicher Startreihenfolge
  landete NEU in der Runde jeweils auf dem langsameren Muster (ungeklaert, warum). Ohne Festlegung und mit getauschter
  Startreihenfolge: ALT 1,356 / NEU 1,390 s, mit der anderen Reihenfolge ALT 1,354 / NEU 1,342 s (n = 12). Mit getauschten Plugins (n = 6) kein Unterschied.
  Die Kerne takten verschieden (Intel Core Ultra 5 225, `cpuinfo_max_freq`: cpu0 und cpu3 5,0 GHz, cpu6 und cpu9 4,5 GHz; Kerntyp nicht ausgelesen), und die Zeiten folgen dem (Kern 0 und 3 1,34 bis 1,35 s, Kern 6 und 9 1,39 bis 1,41 s). Caffein-Laufzeiten sind also auf etwa 0,05 s nur mit festem Kern vergleichbar. Etwa 0,95 s der 1,35 s gehoeren dem ersten `hipGetDeviceCount`
  (HIP-Laufzeit-Start, rocprofv3, n = 3 je Seite: 948 bis 992 ms auf beiden Seiten); ohne ihn 365 bis 377 ms (NEU) gegen 374 bis 377 ms (ALT).
  Der Start ist zweimodal: gelegentlich (4 von etwa 60 Laeufen, auch ALT) dauert er 6 ms und der Lauf 0,36 bis 0,76 s (Ursache unbekannt).
- GFN-FF `-sp` und MD: NEU/ALT 0,99 bis 1,005, ausser peo201-chain MD (0,93 bis 0,97, n = 3). MD-Schrittzeit aus (2000 - 200 Schritte)/1800: pep20 2,80 gegen 2,82 ms, peo201-chain 5,03 gegen 4,64 ms.
- Die grossen xTB-Gewinne (water500 GFN2 0,35, GFN1 0,45) kommen aus den geaenderten Voreinstellungen des Zweigs (dsyrk-Dichte, FP64-Pseudo, FP32-Umschaltpunkt, auto-Sparse), nicht aus Ozaki; Ozaki (`-xtb.rocm_ozaki_slices 9`) bringt gegenueber NEU-Standard weitere 0,77 (GFN2) und 0,70 (GFN1).
- Zahlen sind NICHT bitgleich zu ALT auf dem xTB-Pfad: Energien 1e-11 bis 4e-10 Eh, Gradienten bis 1,9e-5 Eh/A (GFN2 urea197, max |g| 0,31), 5-Schritt-`-opt` nach Schritt 5 um 1e-6 Eh. GFN-FF-Gradienten stimmen auf 2,6e-14 ueberein. Innerhalb einer Seite sind die md5 gleich.
  Die Abweichung kommt aus den entschiedenen Voreinstellungswechseln (SCF-Schwelle max(1e-5, scf_threshold), FP64-Pseudo), siehe ROCM_SCF_CONTROL.
- MD-Energien nur bei Schritt 0 vergleichbar (Geschwindigkeits-Seed je Lauf zufaellig).

## Nicht gemessen

- Periodisches GFN-FF (water216, 648 Atome): mit Zelle 4 Bohr zu klein fuer die Standard-Cutoffs (20 bis 21 Bohr gegen L/2 = 17,6), Fehler auf beiden Seiten.
- Dichtes EEQ jenseits der 7320-Atom-`-sp` (dauern etwa 4 s); kein Test mit rocSOLVER-Last.
- Einzelner Rechner und eine Karte; CUDA und CDNA nicht.
