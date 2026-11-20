# revgfnff: react-Pfadbenchmark gegen QM-Referenzpfade (19.11.2026)

🤖 AI-generated, ⚙️ machine-measured (Opus-Agent), nicht TESTED. Erster Vergleich von Reaktionspfaden (nicht nur Endpunkten und
Einzelpunkten) mit QM-Referenzen; bisher als "Quality criterion per supported reaction" in `GFNFF_REACT_TOPOLOGY.md` offen.
Binary `release_cuda3` (md5 `db222c8aa9e0a2bd1aff0ce0340262bb`, TM-Schalter aus), 1 Thread, `-cache_topology false`.
Keine ORCA-Läufe, keine Downloads. n = 1 Pfad je Reaktion. Rohdaten (nicht versioniert): Sicherung
`_agent_artifacts_2026-11-18/react_paths/` neben dem Klon (`report.md`, `metrics.json`, `paths/<Name>/`, Skripte `run_static.py`, `analyse.py`, `run_md.py`).

## Referenzpfade (Inventar)

| Quelle | Inhalt | Mängel |
|---|---|---|
| `ref/P` | 18 BH76-Radikal-H-Transfers, r2SCAN-3c UKS, relaxiertes NEB, je 12 Frames | Endpunkte sind starre Fragmente auf 4,5 A; 10 von 18 Pfaden ohne inneres Maximum |
| `ref/B` | 6 NEB-TS-Bänder (H+H2, H+HCl, H+HF, H+OH, N2+H, N2H+H), je 10 Frames; 3 PX13-Pfade | PX13: nur Edukt bis TS nutzbar, Produktseite ist ein SCF-Artefakt |
| `ref/A` | starre Dissoziationskurven (UKS-BS), genutzt nur C2H6 (15 Frames) | starr |
| 8 Pfade vom 23.10.2026 (5k) | ORCA r2SCAN-3c, relaxierte Scans, 22-34 Frames, 188 Frames, ohne ZPE | Verzeichnis `qm2` gelöscht, Geometrien in `5k/runs/<scan>/gfn2/f.xyz`, Energien `5k/<scan>.json`; CH4 -> CH2 + H2 und Cyclopropan-Öffnung monoton |
| fehlend: SN2, Pericyclen, Diels-Alder | mit nativem GFN2 CI-NEB erzeugt (13 Bilder, fmax 0,02) | GFN2 ist keine QM-Referenz: gegen eine 3-Punkt-Hochniveauprüfung 2 bis 22 kcal/mol daneben |

Referenz ohne ZPE; Spin im Kraftfeld nicht vorhanden. GFN2 konvergiert auf 8 von 40 offenschaligen Pfaden nicht.

## Ergebnis: statische Pfade (kcal/mol, n = Reaktionen)

| Arm | \|dErxn\| (n = 10) | \|dBarriere\| (n = 8) | rms Pfadform (n = 11) |
|---|---|---|---|
| GFN2 | 11,7 ± 15,9 | 4,5 ± 4,3 | 3,7 ± 3,9 |
| gfnff (Topologie je Frame) | 46,4 ± 53,3 | 52,7 ± 42,7 | 30,7 ± 20,3 |
| revgfnff Standard (react-Replay) | 47,6 ± 45,9 | 47,6 ± 33,5 | 24,4 ± 18,0 |
| revgfnff ALL (react-Replay) | 43,4 ± 43,5 | 32,0 ± 27,7 | 20,9 ± 16,5 |

- Die **Lage** des Maximums trifft das Kraftfeld (|ds| <= 0,1 in allen FF-Armen, n = 8), die **Höhe** nicht. Scheinmaxima bei Pfaden ohne Referenzmaximum:
  revgfnff Standard und ALL je 8 von 8, GFN2 0 von 4. Das Roadmap-Kriterium (Pfadform-rms, Ziel 6) ist nicht erfüllt.
- 18 Radikal-H-Transfer-Pfade (`ref/P`): |dBarriere| gfnff 56,9, Standard 32,4, ALL 24,1 (n = 10), GFN2 5,5 (n = 7). rkt21 (NH2 + CH4) klein (Barriere ±4, rms 5-7), sonst 25 bis 50 zu hoch.
- WELL trägt die Änderung M2 gegen M1 fast überall, ist nicht durchgehend besser: C2H6 rms 3,2 -> 20,3, SN2 F 53,8 -> 63,6. PX13: dort trägt PT (rms 10,3, WELL allein 27,1).
- Hochniveau-Dreipunktprüfung (Fehler gfnff / Standard / ALL / GFN2): SN2-Cl-Barriere (Ref 13,5) +48 / +44 / +34 / -2; Cyclobuten (35,3) -4 / +32 / +28 / +9;
  DA-Barriere (22,3) +9 / +7 / +9 / -14; DARC (-45,4) +139 / +75 / +64 / -22.

## react-MD am Übergangszustand (NVE, 2 ps, n = 6 je Zelle, ausgelieferter dt-Cap)

- **SN2 Cl:** CH3Cl + Cl- bleibt intakt bei gfnff 7 von 12, Standard 1 von 12, ALL 0 von 12; sonst Zerfall (T_max bis 17700 K), |dE_jump| Maximum 191/178 kJ/mol (gfnff 590).
- **Diels-Alder:** 35 von 36 Läufen zurück zu Butadien + Ethen, **0 von 24 revgfnff-Läufen bilden Cyclohexen** (Reaktionsenergie des Kraftfelds +35 statt -64).
- **rkt03:** 36 von 36 Läufen enden bei CH4 + H; revgfnff |dE_jump| <= 0,6 kJ/mol (glatt); M2 bei 600 K und dt 0,125 driftet in 2 von 6 Läufen um +162/+174 kJ/mol ohne Sprung,
  bei dt 0,03125 0,0 und 0,6 (n = 2): Integrationsfehler.
- Endpunktmuster vom 23.10.2026 mit heutigen Standardwerten unverändert: mittlerer |Endpunktfehler| über 7 Pfade gfnff 49,4, Standard 66,0 (react 72,9), GFN2 14,7; CH4 -> CH2 + H2 60,5 statt 136,8.
  Mit ALL pf 27,7, react 50,8; weiter schlecht: CH4 -> CH2 + H2 73,9, Carbenpfad 143 gegen 75, Cyclopropyl+ -> Allyl+ react +79 gegen -29.

## Einordnung

Qualitativ nutzbar: Lage und Form des radikalischen H-Transfers (nicht die Höhe). Quantitativ unbrauchbar: SN2 (Endpunktsprung +100 im react-Replay, Zerfall in der MD),
Cycloaddition/Diels-Alder (falsches Vorzeichen der Reaktionsenergie), N2 + H (Reaktionsenergie -124 statt -4 kcal/mol, Fehler -120; die Referenz ist dort unsicher: GFN2 liegt selbst 33,9 daneben), Protonentransfer ohne PT, Carben-/CH2-Pfade. Die Fläche ist glatt, die Energetik reicht nicht für kinetische Aussagen.

## Werkzeuglücken und Vorbehalte

- **Kein gesteuertes MD:** im Binary fehlt PLUMED, RATTLE geht nicht mit react, `-opt` hat keine Abstands-Constraints; Ersatz war der Start am Referenz-TS in NVE.
- **FF-NEB rechnet offenbar mit der Topologie von Bild 0:** Endpunkt +133 kcal/mol gegen den Einzelpunkt, Bild 0 identisch (n = 1 Lauf, **nicht im Code bestätigt**). Topologie je Frame: 4 von 18 NEB-Läufen konvergieren
  (13 von 18 mit dem Maximum am letzten oder vorletzten Bild); react: in 14 von 18 springen Nachbarbilder um mehr als 50 kcal/mol. Ausnahmen: Cyclobuten (55,8 gegen 43,2) und rkt21 (10,0 gegen 9,7).
- Nicht geprüft: Spin/offenschalige Energetik im Kraftfeld, Lösungsmittel, Zelle, Systeme über 16 Atome, Metalle, Tunnelkorrektur, ZPE der Referenz, mehr als ein Pfad je Reaktion, echtes gesteuertes MD, GPU, GFN2 auf 8 offenschaligen Pfaden.

## Nachtrag 20.11.2026 (Sonnet-Messung S2, Binary `release_cuda3` md5 `8de39f91e24390b08a82b5dcf48605ae`, n = 1 Pfad je Reaktion, Rohdaten `s2_paths/`)

- **Korrektur der Zahlen oben:** Diels-Alder: Reaktionsenergie gfnff +99,3 (Fehler +163,0), revgfnff +34,9 (Fehler +98,6), ALL +24,1 (Fehler +87,9) gegen -63,7 kcal/mol; die Angaben "+163/+99/+88" waren Fehler, nicht Reaktionsenergien.
  N2 + H: revgfnff -124,4 (Fehler -120,4). SN2 Cl ist eine Identitaetsreaktion: mit Topologie je Frame (pf) ist die Reaktionsenergie in allen 19 Armen exakt 0,00; **der Endpunktsprung +107 gibt es nur im react-Replay** (Topologie-Artefakt).
- **SN2-Barriere (pf):** Der Fehler sitzt im Coulomb-Term (TS-Frame: revgfnff Bond +36,1, Winkel +27,5, Coulomb +21,0, E_over +2,8 = 88,1; gfnff 29,2). Mit unprojizierten gfn2-Mulliken-Ladungen faellt der Coulomb-Term am TS auf -66,9 und der Barrierenfehler von 78,5 auf -8,6 (SN2 Cl pf);
  mit auf die Fragmentsummen projizierten Ladungen bleibt er (82,3). Hebel ist also die ganzzahlige Fragmentladungs-Bedingung der EEQ (n = 2 SN2-Pfade, Vermutung fuer die Klasse). Das Orakel ueberschiesst (BH76 anionische SN2, n = 16: MAD 52,8, MSE -52,8, vorher +66,6): die Wahrheit liegt dazwischen.
- **Diels-Alder:** Der Fehler ist der Bond-Term (Endpunkt gfnff +80,2, revgfnff +15,8, ALL +5,0); Repulsion +14,2 und Torsion +7,7 sind in allen Armen gleich. Von 18 Schaltern senkt nur die strength-Form den Fehler (-10,8), Ladungen hoechstens 3. **N2 + H:** Bond ca. -130 in allen Armen, kein Schalter mehr als 4,6, Ladungen hoechstens 1,0. Ungeloest.
- **H-Transfer-Barrieren:** rkt03 dBar 49,5 (revgfnff) -> 30,8 (ALL); BH76 Radikal-H-Transfer (n = 40) MAD gfnff 34,9, revgfnff 26,4, ALL 21,9. Das Maximum des Arms liegt einen Frame neben der Referenz (Bond-Term). `rev_h_not_sp false` verschlechtert alle drei geprueften Pfade (der Default stimmt).
- **Wirkungslos auf allen 8 Pfaden (0,0):** K2, `rev_share_halonium_rule`, `rev_x_bridge_share`, `hb_qassist false`, `hb_coop_term false` (Ursache nicht untersucht). `rev_share_h_first` wirkt nur auf PX13 (dBar -51,0).
- **Abweichung zum Vorbefund:** gfnff BH76 gesamt heute 48,5 gegen 56,4 aus dem alten Cache `_run/energies.json`; 7 von 79 Strukturen (geladene Mehrfragment-Komplexe, hoch3fts) weichen um mehr als 0,1 kcal/mol ab (vermutlich das spaetere Ensemble-Ladungsmodell, nicht geprueft).
  Der Vorbefund "BH76_anionic 62 kcal/mol MAD" ist nicht rekonstruierbar: heute revgfnff 75,6, ALL 70,9, gfnff 84,9 (n = 16).

