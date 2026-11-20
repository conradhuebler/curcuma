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

## react-MD der kombinierten Schalter (Sonnet-Agent, 4500 Läufe, Rohdaten `md_combined/`)

Protokoll nach `test_cases/revgfnff_pw_md/pw_md_sweep.py` (untracked): 10 Systeme (nh3_3, hf3, w2, w3, w6, w8, fa2, meoh2, acoh2, nh3_h2o;
alle neutral, bis 24 Atome) x 600/1200/2000 K, react, csvr 10 fs, Seed 42, 20 ps, 6 gepaarte Replikate (r0 unverschoben, r1-5 mit 1e-5 A
Stoerung), Cluster-Bootstrap ueber 30 Zellen, n = 180 je Arm und dt. Binary md5 `8019c6dbc21c89981a8f1c67b5ef0c0a`, 1 Thread, 0 Laeufe mit rc != 0.
**Abweichung vom ausgelieferten Verhalten:** `-md.rev_dt_cap 0` in allen Armen (das Binary kappt react-dt auf 0,125 fs bis 1000 K, 0,03125 fs darueber).
Arme: M0 gfnff, M1 Standard, M2 ALL, M3 ALL ohne WELL, M4 ohne PT, M5 ohne K2, M6 ALL + `rev_over_partner_weight`, M7 Standard + PW, M8/M9 Fading-Well legacy.
dt 0,0625 nur fuer M0, M1, M2, M6, M7.

- **Die Kampagne vom 17.10.2026 wird nicht reproduziert.** Schlechte Trajektorien (max Epot-Schritt >= 100 kJ/mol) bei dt 0,25: M1 0,006 [0, 0,017] (1/180)
  gegen alt 0,033; M7 (Standard + PW) 0,011 [0, 0,028] (2/180) gegen alt 0,128 (23/180); das KI schliesst die alten Werte aus. Der NH3-Kollaps ab 2000 K
  tritt bei `nh3_3` in keinem Arm auf (0/18). Das Kampagnen-Binary (9119a98e) existiert nicht mehr (562 Commits dazwischen); Diagnosearme (Oct-31-Binary,
  Fading-Well legacy, Onium-Regel und `rev_over_budget` aus) bringen die alten Werte nicht zurueck. **"`rev_over_partner_weight` als Default nicht vertretbar"
  ist an diesem Binary weder bestaetigt noch widerlegt**; der PW-Effekt zeigt sich nur in der Kombination ALL + PW (M6).
- **Bad-Anteil (k von 180, dt 0,25 / 0,125 / 0,0625):** M0 0/0/0, M1 1/2/0, M2 4/0/2, M6 1/3/4, M7 2/0/0. Alle bad-Laeufe liegen bei 2000 K, bei 600 und 1200 K gibt es
  in keinem Arm einen (3017 Laeufe, 2 Kollapsfaelle: M4 hf3_T600 dt 0,125, M8 fa2_T1200 dt 0,125). Gepoolt ueber 3 dt (540 gepaarte, nicht unabhaengige Einheiten): M1 0,006,
  M2 0,011 (dp +0,006 [-0,007, +0,022]), M6 0,015, M7 0,004.
- **Kollaps** (NaN, T_max > 5 T oder Epot_min - Epot0 < -150 kJ/mol; operationaler Zaehler, Tautomerie bei fa2/meoh2 nicht ausgeschlossen) bei 2000 K gepoolt (n = 180):
  M1 0,022 [0, 0,050], M2 0,072 [0, 0,167] (dp +0,050 [0, +0,122]), M6 0,094 [0, 0,200] (dp +0,072), M7 0,033. Betroffen nur `fa2`, `meoh2`, bei M6 auch `nh3_h2o`; nh3_3, hf3, w2,
  w3, w6, w8: in allen Armen 0; gfnff 0. Nach der vorab festgelegten Regel (dp gegen M1 enthaelt 0 UND Kollapszahl nicht ueber M1) ist kein Arm durchgehend unauffaellig; die Zaehlungen
  (0 bis 9 je Arm) liegen im Rauschen, die KI-Untergrenze 0 ist ein Randartefakt des Bootstraps.
- **NaN, zwei lokalisierte Faelle (je n = 1 Lauf, chaotisch):** M2/fa2/2000 K/dt 0,25/r3, im Schritt des Ereignisses "N3-H7 broken" (13913,5 fs) nach einer Kaskade von 363 REACT-Ereignissen
  (H-Austausch N3/N4, T bis 16761 K); M3 und M4 haben dort kein NaN. M6/nh3_h2o/2000 K, im Schritt "O1-H7 formed" (12064,8 fs, dt 0,25 r0; ebenso dt 0,125 r2, dt 0,0625 r4);
  M2 und M7 dort ohne NaN. Dazu eine Explosion auf 1e7 K bei M6/fa2/dt 0,0625/r0. Der statische Einzelpunkt vor dem NaN ist unauffaellig (zwischen M1 und M2 unterscheidet sich nur der
  Bindungsterm, +0,24 bis +0,32 Eh durch WELL); Vermutung: Topologiewechsel im Ereignisschritt, nicht verifiziert.
- **NVE** (T0 1200 K, dt 0,0625 fs, 2 ps, ohne Thermostat/Wand, n = 1 je Arm und System, 5 Systeme): M1 und M2 |Steigung Etot| <= 3,3e-6 Eh/ps, max Abweichung <= 0,032 kJ/mol, kein NaN.
- **Nicht geprueft:** K2 (die Systeme haben keine Cl/Br/I-Paare; M5 bitgleich zu M2 in 360/360 Paaren), der ausgelieferte dt-Cap, M3/M4/M5/M8/M9 bei dt 0,0625, Replikatsatz 2 (r6-r11),
  geladene Systeme, Loesungsmittel, Zelle, GPU, Metalle, offene Schale, Laeufe ueber 20 ps, die Ursache der NaN.

## Konfigurationen C0 bis C5 nach dem Preset (20.11.2026, Sonnet-Agent S5, Binary `release_cuda3` md5 `8de39f91e24390b08a82b5dcf48605ae`)

2972 Strukturen (GMTKN55 **2442** in 55 Saetzen, MOR41 95, S30L-CI 90, Zucker 345) x 6 Arme = 17832 Laeufe, 0 Fehler. Frueher genannte "2462 GMTKN55-Strukturen" stammen aus aelteren Validierungen (54 Teilmengen);
der aktuelle Harness liefert 2442 (2442 + 95 + 90 + 345 = 2972, mit 2462 waeren es 2992). Rohdaten: Sicherung `_agent_artifacts_2026-11-18/s5_inventory/` (`arms/E_C*.json`, `report.md`).

- **Arme:** C0 revgfnff Standard mit Preset, C1 = C0 + WELL, C2 = C1 + K2 + PT, C3 = C2 + `rev_tm_x_depth 46.5`, C4 = C2 + `rev_over_partner_weight`, C5 = gfnff. Kontrollen: C0 = A1, C1 = A6, C2 = A2, C4 = A9, C5 = A0 je 2972/2972 gleich (8 gedruckte Stellen);
  das Preset aendert statische Energien nicht (16/16 Strukturen auch per `-dump_gradient` md5); C3 gegen C2: GMTKN55, S30L-CI und Zucker gleich, nur MOR41 aendert sich (56 von 95).
- **Mittel der Satz-MAD** (52 Saetze, ohne die offenschaligen; nur zur Orientierung): C5 37,61, C0 37,64, C1 31,87, C2 27,83, C3 27,45, C4 25,63. Regelbilanz wie in der Gesamtmessung (C2: A 2 grosse/2 kleine, B 8 grosse/1 kleiner; Verletzer PArel +5,72, INV24 +0,07; C60ISO +1,54, ALK8 +1,51).
- **Zucker** (Spearman train/test): C5 0,665/0,394, C0 0,691/0,410, C1 bis C4 0,686/0,414. **MOR41** (n = 41): C5 62,57, C0 58,49, C1 = C2 = C4 57,03, **C3 37,51** (mittlerer Fehler +48,42 -> +16,67, maximaler Fehler 188,94). Das ist kein unabhaengiger Satz; D_X = 46,5 wurde an MOR41
  auf der mg3-Basis angepasst (58,49 -> 33,93), auf der strength-Basis (C2) liegt das Ergebnis bei 37,51 (Optimum dort nicht bestimmt).

## Offen

- PArel-Restfall (3 Reaktionen, siehe TODO.md); PX13-Mechanismus nur Vermutung (kein Test mit einzelnen PT-Schaltern auf W0/W1, keine Termzerlegung am hf_n-TS).
- NaN im react-Ereignisschritt (zwei lokalisierte Fälle, siehe MD-Abschnitt): Ursache nicht gefunden, Untersuchung läuft.
- Abweichungen zu älteren Dokumenten, nicht erklärt: BH76 hier n = 76 (Ablationsdoku 72; A1 43,25 gegen 44,74), ALK8 n = 8 (STAGE3A 7; gfnff 59,09
  gegen 53,15), der Harness liefert 55 Sätze, nicht 57.
- Nicht geprüft: periodische Systeme, GPU, Gradienten/FD der kombinierten Fläche, Optimierungen, andere Parameterwerte (P = 8, Ring 7 fest).
