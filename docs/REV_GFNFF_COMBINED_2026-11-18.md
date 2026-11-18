# revgfnff: gemeinsame Messung aller opt-in Schalter (18.11.2026)

🤖 AI-generated, ⚙️ machine-measured (Sonnet-Agenten), nicht TESTED. Bis dahin wurde jeder Schalter nur einzeln und auf einem
Stand ohne die anderen gemessen; hier erstmals alle gemeinsam auf einem Binary (`release_cuda2`, Code von `42242d99`, md5
`8019c6dbc21c89981a8f1c67b5ef0c0a`). Statische Einzelpunkte an festen Geometrien: **keine Optimierung, keine MD**.
Rohdaten (nicht versioniert, Scratchpad): `/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/combined/` und `.../well_split/`
(`arms/E_*.json`, Skripte `run_arms.py`, `run_split.py`, Auswertung `analyse*.py`, Tabellen `report.md`).

## Aufbau

- 2972 Strukturen: GMTKN55 2442 (55 Sätze, 1505 Reaktionen), MOR41 95 (41 Reaktionen), S30L-CI 90, Zucker 345 (174/171).
  CPU, 1 Thread, `-cache_topology false`, frisches Verzeichnis je Struktur. 0 Fehlläufe, 0 NaN, 0 Warn-Flags in allen Armen.
- Gruppen: WELL = `rev_well_form strength` + `rev_well_strength_ionic 8` + `rev_well_mixed_hb_min_ring 7`; K2 =
  `rev_share_halogen_donor` + `rev_over_exclude_halogen_pairs`; PT = `rev_share_h_first` + `rev_share_halonium_rule` +
  `rev_x_bridge_share`; PW = `rev_over_partner_weight` (nur als eigener Arm).
- Arme: A0 gfnff, A1 revgfnff Standard (mg3), A2 ALL = WELL+K2+PT, A3/A4/A5 ALL ohne WELL/K2/PT, A6/A7/A8 nur WELL/K2/PT,
  A9 ALL+PW; dazu W0..W4 (WELL in Teilen) und P1/P2/P3 einzeln (`well_split`).
- Offenschalige Sätze (PA26, G21IP, G21EA, DIPCS10, SIE4x4) sind aus den Bilanzen ausgeschlossen: GFN-FF kennt keinen Spin
  (`-sp`, `-uhf 1`, `-spin 1` geben dieselbe Energie, BH76/c2h5_1, n = 1). Sätze mit einzelnen Radikalen bleiben in den Bilanzen
  (BH76 43 Strukturen, W4-11 46, MB16-43 24). Bilanzbasis 52 Sätze.

## Ergebnis (MAD kcal/mol, n = Reaktionen; Toleranz 0,05)

| Arm | Regel A (> gfnff): n >= 10 / n < 10 | Regel B (> Standard): n >= 10 / n < 10 | besser als gfnff | besser als Standard |
|---|---:|---:|---:|---:|
| A1 Standard | 18 / 2 | - | 23 | - |
| A2 ALL | 2 / 2 | 8 / 1 | 31 | 32 |
| A3 ohne WELL | 16 / 2 | 2 / 0 | 25 | 8 |
| A6 nur WELL | 4 / 2 | 8 / 1 | 29 | 32 |
| A7 nur K2 | 17 / 2 | 1 / 0 | 23 | 1 |
| A8 nur PT | 17 / 2 | 1 / 0 | 24 | 8 |
| A9 ALL + PW | 2 / 2 | 8 / 1 | 31 | 32 |

- WELL trägt die Breite, K2 und PT wirken punktuell.
- A2 gegen A1: nur 10 Sätze werden schlechter, alle klein: HEAVYSB11 +3,14 (n = 11), ALKBDE10 +2,86 (10), BSR36 +1,10 (36),
  BHDIV10 +0,69 (10), BHPERI +0,47 (26). Größte Verbesserungen: PX13 -258,2 (13), MB16-43 -32,0 (43), ISOL24 -25,4 (24),
  W4-11 -20,9 (140), ISO34 -19,3 (34).
- A2 Regel A: PArel +5,72 (n = 20), INV24 +0,07 (24); n < 10: C60ISO +1,54, ALK8 +1,51.
- Zielsätze (A0 gfnff / A1 / A2): HAL59 4,01 / 7,61 / 3,19 (59); PX13 143,04 / 360,69 / 102,50 (13); PArel 22,55 / 40,72 / 28,27 (20);
  ISO34 21,31 / 35,22 / 15,97 (34); MB16-43 389,94 / 322,53 / 290,56 (43); WCPT18 31,76 / 40,01 / 26,16 (18); BH76 48,50 / 43,25 /
  35,35 (76); MOR41 62,57 / 58,49 / 57,03 (41); S30L-CI 10,44 / 10,23 / 9,21 (30).
- Zucker (Spearman train/test, n = 174/171): gfnff 0,665/0,394, Standard 0,691/0,410, ALL 0,686/0,414: ALL hebt das Ranking nicht.
- A9 (PW): PX13 38,48, MB16-43 241,34, keine neue Regel-A-Verletzung, BHDIV10 +0,32. **PW ist als Default nicht
  freigegeben** (react-MD 17.10.2026: schlechte Trajektorien 0,033 -> 0,128, Kollaps bei NH3 ab 2000 K, siehe TODO.md).

## Wechselwirkungen (Res = Δ_ALL − Summe der Einzeleffekte; Nichtadditiv: 8 von 52 Sätzen)

| Satz (n) | Δ_ALL | Summe Einzeleffekte | Res |
|---|---:|---:|---:|
| PX13 (13) | -258,19 | -319,63 | +61,44 |
| PArel (20) | -12,44 | -18,55 | +6,11 |
| BHDIV10 (10) | +0,69 | -3,53 | +4,22 |
| MB16-43 (43) | -31,97 | -28,71 | -3,26 |
| HAL59 (59) | -4,42 | -6,52 | +2,10 |

K2 wirkt additiv. Die WELL-Teile ionic und Ringregel sind untereinander additiv (|Res| <= 0,11 in allen 52 Sätzen).

## WELL x PT, lokalisiert (`well_split`, 20 Arme; Vermutungen, n klein)

- **PX13 (n = 13):** Res +61,44 in jedem WELL-Teilarm; PX13 ist in allen Armen mit strength-Form gleich (276,05, mit PT 102,50). Die Wechselwirkung
  hängt also am **Formwechsel mg3 -> strength**, nicht an π/3-Ring, ionic oder Ringregel. Tragend: HF-Reihe #8 bis #12 (63 %) und
  H2O-Reihe #3 bis #7 (37 %), alle neutrale H-verbrückte Übergangszustände. PT-Seite: P3 +25,64, P1 +10,16, P1xP3-Kreuzterm +25,6.
  Vermutung: beide Maßnahmen korrigieren dieselbe Überbindung des H-Brücken-TS (nicht bewiesen).
- **PArel (n = 20):** Res +6,11 = Formwechsel +4,24, π/Ring3 +1,05, ionic +0,82, Ringregel 0,00. Drei Reaktionen (#17 c2h2f4+, #19/#18
  c2cl4+; alle Ladung +1) tragen 100 % der Summe |R|. PT-Seite: P3 +3,93, Kreuzterm +2,2. Ob die Halogene verbrückend stehen, ist
  nicht geprüft. Folge: PT allein bringt PArel auf 23,26 (gfnff 22,55), mit WELL 28,27; Regel A bleibt um +5,72 verletzt.

## Offen

- PArel-Restfall (3 Reaktionen, siehe TODO.md); PX13-Mechanismus nur Vermutung (kein Test mit einzelnen PT-Schaltern auf W0/W1, keine Termzerlegung am hf_n-TS).
- MD der kombinierten Schalter: in Arbeit (react-MD nach dem Protokoll vom 17.10.2026), Ergebnis noch nicht in diesem Dokument.
- Abweichungen zu älteren Dokumenten, nicht erklärt: BH76 hier n = 76 (Ablationsdoku 72; A1 43,25 gegen 44,74), ALK8 n = 8 (STAGE3A 7; gfnff 59,09
  gegen 53,15), der Harness liefert 55 Sätze, nicht 57.
- Nicht geprüft: periodische Systeme, GPU, Gradienten/FD der kombinierten Fläche, Optimierungen, andere Parameterwerte (P = 8, Ring 7 fest).
