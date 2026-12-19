# rev-gfnff: Gutachten Energetik, nicht umgesetzte Hebel, Onium-Block (2026-12-19)

AI-generiert (Fable), maschinell gemessen, nicht von einem Menschen geprüft. Kein Code geändert, kein Commit, keine
ORCA-Rechnung, keine MD. Stand: Branch `revgfnff`, HEAD `395d8a6b`, Binary `release_m/curcuma` (md5 `431ed07765684da978b98e0e4c89a7b2`,
vor und nach den Läufen unverändert). Eigene Läufe: nur `-sp` im Batch mit Termzerlegung, 1 Thread je Lauf, höchstens 2
gleichzeitig, alles unter `test_cases/revgfnff_fable_energetics/` (ungetrackt; Skripte `m1_paths.py` bis `m9.py`, Rohdaten
`m1.json` bis `m6.json`, Läufe in `runs_m*`). Einheiten: kcal/mol, in Klammern kJ/mol (x 4,184). Jede Zahl trägt ihr n.

Auftrag (Betreiber): Energetik-Defekt an Bindungsbruch- und Ringpfaden (A), nicht umgesetzte Hebel (B), Onium-/Kontaktblock (C);
Problem, Ursachen, Lösungsformen, Zusammenhänge, Sackgassen, Fahrplan.

## 0. Kurzfassung

1. **Das Bild von Oktober ist überholt, aber nicht gelöst.** Auf den 8 ORCA-Pfaden (188 Frames, n = 1 Pfad je Fall) hat b2 den
   3-Ring-Teil behoben (Trimethylen-Ringschluss -59,4 statt -122,8; Referenz -55,5), den Rest nicht: CH4 -> CH2 + H2 steht bei
   73,9 statt 136,8 (jetzt gleich `gfnff`), Ethan C-C ist mit 31,6 statt 89,0 schlechter als unter b0 (47,5). Abschnitt 1.
2. **Gemeinsame Wurzel von A und B:** GFN-FF kennt kein Radikal. Ein unterkoordiniertes Atom wird als Mehrfachbindungs-Atom
   parametrisiert (3-bindiges C = Olefin-C, 1-bindiges O = Carbonyl-O), seine verbleibenden Bindungen werden tiefer. Das kostet
   je Bindungsbruch 18 bis 43 kcal/mol (75 bis 180 kJ/mol) Dissoziationsenergie, gemessen an 13 starren Bindungsbrüchen
   (n = 1 je Bindung; betroffen sind die 4 Brüche mit OH-, NH2- oder CH3O-Rest, dazu Methyl nach Relaxation mit 24). Der Fehler der BH76-Barrieren ist zu einem großen Teil dieser Fehler der Reaktionsenergie, nicht der
   Übergangszustand: Abschnitt 2.2.
3. **Punkt 9 (BH76-H-Abstraktion braucht ein neues Kriterium) trägt unter b2 nicht mehr.** An den 13 H-Übertragungs-TS mit
   E_over > 1 kcal/mol ist der intrinsische Fehler (Mittel aus Hin- und Rückbarriere) +2,3 im Mittel, 9,3 im Betrag; ohne E_over
   wird er schlechter (-11,8 / 14,7). Der Fehler der zugehörigen Reaktionsenergien ist 27,8 im Mittel (n = 13 Paare).
4. **Punkt 6 (`rev_bo5_center` 1.3 -> 2.5) nicht einbauen.** Der Rest von +16,3 bei 1,6 r_e existiert unter b2 nicht mehr (+0,3),
   2.5 macht ihn zu -13,1; global verschlechtert der Wert 4 von 4 Kontaktkurven. Der eigentliche Befund an H2 und allen X-H-Bindungen
   ist ein anderer: die b2-Mulde ist im Bereich 1,2 bis 1,6 r_e zu weich (Anstieg 0,36 bis 0,84 der Referenz bei 1,4 r_e, n = 8
   X-H-Kurven); Schweratombindungen mit dem Schwanzabgleich liegen bei 0,84 bis 0,94 (n = 3). Abschnitt 2.3.
5. **Onium:** die Klausel "ungerade Elektronenzahl der Komponente" der Onium-Regel macht aus einem Radikalpaar ein Ionenpaar.
   H3O + H in einem geschlossenschaligen System: drittes H mit der Regel um 68,8 kcal/mol (288 kJ/mol) gebunden, ohne Regel um 61,6
   (258) ungebunden (n = 2 konstruierte Systeme). Das ist der Mechanismus der tiefen Methanol-Dimer-Zustände. Zugleich ist die
   Regel dort, wo ein Onium aus einem neutralen Paar entsteht (Protonentransfer N-H...O), zu großzügig (27 bis 35 statt 95 bis 113),
   ohne Regel zu streng (142 bis 165); der Referenzwert liegt an allen drei Punkten bei 0,40 bis 0,41 der Spanne (n = 1 Scan).
   Abschnitt 3.
6. **Empfehlung:** zuerst eine Größe einführen und messen, die alle drei Komplexe brauchen, nämlich die freie Valenz je Atom
   (mit Ladungszustand), und sie an drei Stellen verwenden: Hybridisierungsbonus der Bindungsstärke (A), Onium-Budget (C),
   Schaltkriterien (B). Erster Schritt ist eine Emulation ohne Codeänderung. Fahrplan in Abschnitt 6.

Größte Unsicherheit: fast alle Pfad- und Kurvenaussagen haben n = 1 je System, die Referenz ist r2SCAN-3c (UKS, gebrochene Symmetrie,
starre oder relaxierte Scans), die für Radikale und gestreckte Bindungen selbst einige kcal/mol unsicher ist; das Kraftfeld bekommt
keinen Spin.

## 1. Komplex A: Energetik an Bindungsbruch- und Ringpfaden

### 1.1 Was vorlag

Quelle: Vault-Notiz "Nachträge Oktober bis November 2026", Aufgaben 5k, 5k-b, 5l; Journal `Labor/curcuma rev-gfnff.md`, Einträge
2026-10-23 (5k) und 2026-10-24 (5k-b); `docs/REV_GFNFF_STAGE3A.md` 2.6; `test_cases/revgfnff_caffeine_react/REPORT_5k.md`,
`5kb/REPORT_5kb.md`, `5kc/REPORT_5kc.md`.

- 8 ORCA-Pfade (r2SCAN-3c ohne ZPE, 188 Frames, n = 1 Pfad je Fall), Binary f8375bf5 (mg3-Mulde): Endpunktfehler im Mittel über 7
  ungegatete Pfade `gfnff` 49,4, revgfnff react 72,9; MAE über 188 Frames 24,6 gegen 30,9. Der Bond-Term trägt den Endpunktfehler
  auf 8 von 8 Pfaden (REPORT_5k, Frage 1).
- Ursache laut 5k: Welltiefen-Buchhaltung. C-H-BDE von CH4 77,7 statt 108,3, Ethan C-C 47,5 statt 89,0, 3-Ring-Wells 18 bis 21
  je Bindung zu tief.
- Entwürfe: `p_C` (5k-b) verfehlt (Pfade MAE 30,9 -> 35,4, GMTKN55 gepaart +0,59 mit 2 SE 0,37, Ethan +19,6); `rev_sp2_needs_pi`
  verfehlt (RSE43 +8,13 mit 2 SE 5,74, YBDE18 +4,69); `rev_ring3_well` besteht bis auf Pfad C.
- Der Abgleich vom 2026-12-19 vermerkt: Pfadzahlen nach Einführung von `strength` nicht neu gemessen.

### 1.2 Eigene Messung M1: die 8 Pfade mit der heutigen Binary

Hypothese vorab: die Form `strength` mit `rev_well_strength_ring3 0.12` (seit 1.12. im Preset) hat die Ringpfade A1/A2 repariert,
den CH4-Pfad nicht. Widerlegt, wenn A1/A2 unter b2 innerhalb von 10 kcal/mol bei den b0-Werten bleiben. Kontrolle des Messaufbaus:
Preset b0 muss die Oktober-Zahlen reproduzieren.

Aufbau: Frames aus `test_cases/revgfnff_caffeine_react/5k/runs/<pfad>/rev_react/f.xyz`, ORCA-Energien aus `5k/<pfad>.json` (das
Verzeichnis qm2 der ursprünglichen Frames existiert nicht mehr). "je Frame" = Topologie in jedem Frame neu, "react" = Replay mit
`topology_mode react`. Kontrolle erfüllt: b0 react gibt 72,9 / 30,9 und `gfnff` 49,4 / 24,6, in allen 8 Endpunkten gleich den
Oktober-Werten.

Endpunkt E(letzter Frame) - E(Frame 0), kcal/mol:

| Arm | CH4->CH2+H2 | cp-H-Shift | A1 tmm->cp | A2 cp->tmm | A3b tmm->Propen | B Allyl+->cp+ | B2 cp+->Allyl+ | C cpc->Cyclobutyl | Endpunktfehler, Mittel 7 | MAE 188 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ORCA | 136,8 | 75,0 | -55,5 | 56,3 | -62,0 | 32,6 | -29,4 | 5,7 | | |
| gfnff je Frame | 74,5 | 173,6 | -99,3 | 102,7 | -79,5 | 4,2 | -6,7 | 59,7 | 49,4 | 24,6 |
| b0 je Frame | 60,5 | 198,2 | -122,8 | 126,4 | -63,6 | -38,5 | 36,1 | 63,6 | 66,0 | 33,5 |
| b0 react (= Oktober) | 60,5 | 169,3 | -122,8 | 105,5 | -42,8 | 247,0 | 113,9 | 66,2 | 72,9 | 30,9 |
| b1s je Frame | 73,9 | 133,7 | -59,4 | 62,8 | -40,4 | 0,5 | -2,9 | 19,6 | 27,7 | 18,4 |
| b2 je Frame | 73,9 | 133,7 | -59,4 | 62,8 | -25,3 | -17,6 | 15,1 | 50,8 | 36,9 | 22,2 |
| b2 react | 73,9 | 155,1 | -59,4 | 59,4 | -15,1 | 246,7 | 94,2 | 87,2 | 57,4 | 27,4 |
| b2 je Frame, ring3 0 | 73,9 | 173,5 | -99,3 | 102,6 | -25,3 | -60,5 | 58,0 | 90,8 | 65,8 | 33,7 |
| b2 je Frame, pi 0,40 | 73,9 | 133,7 | -59,4 | 62,8 | -40,4 | 0,5 | -2,9 | 50,8 | 32,2 | 19,6 |
| b2 je Frame, pi 0 | 73,9 | 133,7 | -59,4 | 62,8 | -79,5 | 47,1 | -49,6 | 50,8 | 30,7 | 17,9 |
| b2 je Frame, ring4 0 | 73,9 | 133,7 | -59,4 | 62,8 | -25,3 | -17,6 | 15,1 | 19,6 | 32,5 | 21,0 |
| b2 react, Gate aus | 73,9 | 65,3 | -59,4 | 59,4 | -15,1 | -17,6 | 94,2 | 133,9 | 54,0 | 23,2 |

"Mittel 7" lässt Pfad B aus (im react-Arm vom Valenzgate blockiert), wie in 5k.

Lesart:

- Hypothese bestätigt, nicht widerlegt: A1 -122,8 -> -59,4 (Referenz -55,5), A2 126,4 -> 62,8 (56,3). Mit `rev_well_strength_ring3 0`
  fallen beide exakt auf die `gfnff`-Werte zurück; der eine Parameter trägt die Reparatur. Punkt 5l (`rev_ring3_well`) ist damit
  auch in der Wirkung überholt, nicht nur im Namen.
- CH4 -> CH2 + H2 unverändert falsch: 73,9 gegen 136,8 (Singulett) beziehungsweise 114 (Triplett-Produkt, STAGE3A 2.6). Termzerlegung
  am Endpunkt (b2 je Frame): Bond +87,4, Coulomb -16,8, Angle +4,0. b2 ist hier `gfnff` (74,5).
- **Die zwei b2-Tiefenhebel wirken auf den offenschaligen und kationischen C3-Pfaden in die falsche Richtung** (n = 3 Pfade, eine
  Stofffamilie): `rev_well_strength_pi` 0,40 -> 0,555 verschiebt A3b von -40,4 auf -25,3 (Referenz -62,0), B von +0,5 auf -17,6
  (+32,6), B2 von -2,9 auf +15,1 (-29,4). Linear zwischen pi 0 und 0,555 interpoliert läge das Optimum dieser drei Pfade bei
  p_pi 0,12 (B), 0,17 (B2), 0,18 (A3b); GMTKN55 verlangt 0,33 bis 0,39 (LOSO, STAGE3A 2.9) und das Preset setzt 0,555.
  `rev_well_strength_ring4` 0,074 verschiebt Pfad C von 19,6 auf 50,8 (Referenz 5,7; n = 1 Pfad). b1s ist auf diesen Pfaden besser
  als b2 (Endpunkt 27,7 gegen 36,9, MAE 18,4 gegen 22,2). Das ist keine Aussage gegen b2 (dessen Gewinn sind 42 MAD-Einheiten auf
  12 GMTKN55-Sätzen, RULES_OVERVIEW Zeile `rev_preset`), aber ein Hinweis, dass die pi-Ordnung `pit` für Radikale und Kationen
  nicht stimmt.
- react gegen je Frame: der react-Arm ist auf cp-H-Shift, B2 und C um 21 bis 79 schlechter als die Neuperzeption, weil react
  alte Bindungen behält (fehlende Ringerweiterung, 5k-c) und das Gate Ereignisse blockiert. Deshalb liegt b2 react im
  Endpunktmittel (57,4) noch über `gfnff` je Frame (49,4), b2 je Frame (36,9) darunter.

### 1.3 Eigene Messung M2: Fragmentenergien an ORCA-Geometrien

Hypothese vorab: `strength` setzt für sigma-Bindungen D = |k_b|, also sind die Fragment-BDE unter b2 die von `gfnff`, und Ethan wird
gegenüber b0 schlechter. Widerlegt, wenn b2 von `gfnff` um mehr als 2 kcal/mol abweicht. Geometrien aus
`test_cases/revgfnff_caffeine_react/5k/frag/` (n = 1 je Fragment).

| Größe | Referenz r2SCAN-3c | gfnff | b0 (mg3) | b1s = b2 |
|---|---:|---:|---:|---:|
| CH4 -> CH3 + H | 108,3 | 75,3 | 77,8 | 75,4 |
| CH4 -> CH3 (tetraedrisch, starr) + H | 115,8 | 102,0 | 105,1 | 102,0 |
| CH3 tetraedrisch -> planar | 7,5 | 26,6 | 27,3 | 26,6 |
| C2H6 -> 2 CH3 | 89,0 | 31,6 | 47,5 | 31,6 |
| H2 -> 2 H | 109,7 | 101,6 | 121,4 | 101,9 |
| CH4 -> CH2 (Singulett) + H2 | 136,8 | 75,1 | 60,6 | 74,7 |

Bestätigt. Der Bond-Term zeigt den Mechanismus direkt: je C-H-Bindung 102,65 in CH4, 101,4 im starren CH3, 110,5 im planaren CH3
(b2, Bond-Term geteilt durch die Bindungszahl). Das planare Methyl gewinnt also 3 x 7,85 = 23,6 kcal/mol (99 kJ/mol) allein aus der
Umparametrisierung, die Referenz kennt 7,5 Relaxation. In Ethan stehen dem C-C-Well von rund 90 ein Gewinn von rund 50 aus sechs
C-H-Bindungen und 7,7 Repulsionsentlastung gegenüber, das ergibt 31,6.

### 1.4 Eigene Messung M5: der Defekt ist nicht auf Kohlenstoff beschränkt

Hypothese vorab: der Buchhaltungsfehler ("verbleibende Bindungen des Radikalfragments werden tiefer") tritt auch an O und N auf.
Widerlegt, wenn die Umparametrisierung an O-H und N-H unter 5 kcal/mol bleibt. Aufbau: Klasse-A-Kurven aus `test_cases/revgfnff/ref/A`
(r2SCAN-3c, UKS mit gebrochener Symmetrie, starre Streckung, n = 1 Kurve je Bindung); Molekül am Referenzminimum, die zwei Fragmente
des entferntesten Punkts einzeln und starr gerechnet; "Well allein" = Änderung des Bond-Terms bei eingefrorener Topologie,
"Umparam." = Differenz zur Neuperzeption. Sauber nur für `gfnff` (Gauß-Mulde erreicht das Plateau); b2 hat dieselben sigma-Tiefen
(M2). 13 von 17 vorgesehenen Bindungen gerechnet (das Skript brach an einer Kurve mit fehlendem Referenzpunkt ab).

| Bindung | Referenz starr | gfnff starr | gebrochener Well allein | Umparam. der Restbindungen | b2 starr |
|---|---:|---:|---:|---:|---:|
| H-H | 107,0 | 101,6 | 111,3 | +0,1 | 101,9 |
| H3C-H | 115,2 | 102,0 | 107,9 | -1,5 (relaxiert -24, M2) | 102,0 |
| H3C-CH3 | 108,2 | 85,4 | 100,4 | -4,6 (relaxiert -50, M2) | 85,4 |
| HO-H | 121,5 | 58,2 | 92,7 | -31,4 | 59,3 |
| H2N-H | 110,6 | 84,9 | 112,3 | -18,0 | 84,9 |
| H-F | 136,6 | 98,5 | 89,1 | 0,0 | 98,5 |
| H-Cl | 104,4 | 59,4 | 59,6 | 0,0 | 59,4 |
| CH3O-H | 107,1 | 76,4 | 93,8 | -4,7 | 74,7 |
| NC-H | 130,1 | 141,1 | 141,5 | 0,0 | 141,2 |
| H3C-NH2 | 92,3 | 60,4 | 100,7 | -23,7 | 62,3 |
| H3C-OH | 98,0 | 34,8 | 96,3 | -42,9 | 40,6 |
| H3C-F | 113,6 | 83,5 | 84,3 | -11,9 | 99,9 |
| H3C-Cl | 86,9 | 57,2 | 56,2 | -1,1 | 60,1 |

Nicht widerlegt: OH-Radikal -31,4, NH2-Radikal -18,0, CH3 + OH -42,9, CH3 + NH2 -23,7. Zwei getrennte Fehleranteile:

1. **Umparametrisierung des Radikalfragments** (18 bis 43 je Bruch, bei relaxiertem Methyl 24 je Zentrum): Atomeigenschaft.
2. **Tiefe des gebrochenen Wells selbst**, wo |k_b| keine Dissoziationsenergie ist: H-F 89 gegen 137, H-Cl 60 gegen 104, HO-H 93
   gegen 122, C-Cl 56 gegen 87, C-F 84 gegen 114 (b2 hebt C-F auf 100, vermutlich über die ionische Tiefe; nicht einzeln geprüft). Das ist der Anteil, den mg3 an den
   Klasse-A-Kurven angepasst hatte und der unter `strength` für X-H wieder fehlt.

### 1.5 Ursachenhypothesen, Rang und billigste Widerlegung

| Rang | Hypothese | Stand | billigste widerlegende Messung | liegt vor? |
|---|---|---|---|---|
| 1 | Unterkoordiniertes Atom wird als Mehrfachbindungs-Atom parametrisiert; die Restbindungen des Radikals werden zu tief | gemessen an C, N, O (M2, M5; n = 13 Bindungen, je 1) | ein Radikalfragment, dessen Restbindungen bei Neuperzeption nicht tiefer werden | ja, widerlegt die Hypothese nicht: HF, HCl, HCN zeigen 0, dort gibt es keine Restbindung mit Hybridisierungswechsel |
| 2 | Die X-H-Tiefe selbst fehlt (polar: HF, HCl, OH) | gemessen (M5), bekannt aus STAGE3A 2.9 (mg3 zählt den Coulomb-Anteil doppelt) | X-H-BDE mit `rev_well_ionic_xh` | teilweise: Q5 hat den Schalter gemessen, aber nur auf Sätzen (PX13 +3,88, WCPT18 +1,84), nicht auf BDE |
| 3 | pi-Ordnung `pit` falsch für Radikale und Kationen | Vermutung aus 3 Pfaden (M1), eine Stofffamilie | dieselbe Interpolation an einem zweiten, unabhängigen Radikalsatz (RSE43 nach Radikaltyp) | nein; RSE43 gesamt unter b2 MAD 11,8, mittlerer Fehler +5,4 (n = 43, M4), nicht nach Typ getrennt |
| 4 | react behält alte Bindungen (fehlende Ringerweiterung) | belegt in 5k-c (Pfad C), in M1 als Abstand react gegen je Frame sichtbar | react-Replay mit erzwungenem Bruch | nein |
| 5 | Fragment-EEQ: Coulomb -16,8 bei CH2 | gemessen (M1, M2: Coulomb CH2 -17,8), Referenzverhalten von GFN-FF | - | ja, als eigener kleiner Posten |

Gegenfrage zu Rang 1 (welche Messung würde es widerlegen, liegt sie vor): Wenn die Radikal-Umparametrisierung die Ursache der
Reaktionsfehler wäre, müssten Sätze mit Radikalen auf nur einer Seite der Reaktion schlecht und Sätze mit Radikalen auf beiden
Seiten gut sein. RSE43 (Radikal auf beiden Seiten) hat unter b2 MAD 11,8, die BH76-Reaktionsenergien 31,9 (Abschnitt 2.2). Das
passt, ist aber kein Beweis; RSE43 enthält andere Fehler, die sich mitkürzen.

### 1.6 Lösungsvorschläge A

**A-1: Hybridisierungsbonus nur nach Maßgabe der freien Valenz (kein neuer Zahlenparameter, ein Gruppenschalter).**
Form: rho_i = clamp(F_i, 0, 1) mit der freien Valenz F_i = Val_Z + X_i(q) - Summe_j b_ij - Summe_j P_pi,ij (sigma-Ordnungen des
Share-Modells, Hückel-pi-Ordnungen, Budget X aus dem Ladungszustand; alle drei Größen existieren, das 1,3-Valenzgate benutzt die
ersten beiden). Die Bindungsstärke eines Atoms mit Hybridisierung unter sp3 wird
bs_eff = bs(sp3) + (1 - rho_i) (bs(hyb_i) - bs(sp3)); mit einer Totzone F_i < 0,2 -> rho = 0, damit geschlossenschalige Moleküle
bitgleich bleiben. Unterschied zu den verworfenen Entwürfen: `rev_sp2_needs_pi` war eine Stufe (pi-Partner ja/nein) und nur für C;
`p_C` war eine Zentrumsenergie mit pi-Ausnahme. Hier ist die Größe stetig zwischen lokalisiertem und delokalisiertem Radikal
(Allyl endständig: pi-Summe 0,71, rho 0,29; Methyl: rho 1), gilt für C, N, O gleich und lässt Anionen (OH-: F = 0 über X(q))
unberührt. Verwandt mit dem RWP1-Prototyp `rev_radical_hyb` (REACTIVITY_WP, RWP1: X-H-Stufenenergien 43,7 -> 19,6, n = 10; Kosten
Regel B auf 10 Sätzen, OH- +39,4), dessen offene Frage genau die Beschränkung auf wirklich radikalische Atome ist.
- Erwartung, obere Grenze: die Umparametrisierungs-Anteile verschwinden (CH4-BDE 75 -> etwa 99, Ethan 32 -> etwa 80, HO-H 58 -> etwa
  90, H2N-H 85 -> etwa 103); BH76-Reaktionsenergien 31,9 -> unter 22. Untere Grenze: kein Gewinn auf Sätzen, RSE43 und YBDE18
  um 5 bis 8 schlechter wie in 5k-c, weil sich der heutige Fehler dort kürzt und die stetige Form das Verhältnis Methyl zu
  pi-Radikal nicht trifft.
- Risiko Scorecard: Achse b (BH76, W4-11; Informationszeilen G21IP/G21EA mit Radikalkationen), Achse f (bitgleich nur mit Totzone),
  Achse c und a unberührt, solange TS-Zentren und Anionen F < 0,2 haben; das ist zu prüfen, nicht anzunehmen. Regel B gefährdet in
  RSE43, YBDE18, BH76RC.
- Aufwand: Emulation ohne Code aus Bindungsdumps (die Reaktionsenergie ist linear in der Tiefenänderung je Bindung, belegt in
  `docs/REV_GFNFF_SIGMA_DEPTH_CV_2026-11-20.md`), etwa ein Agententag; Code danach rund 150 Zeilen.

**A-2: X-H-Tiefe über den vorhandenen ionischen Term (0 neue Parameter, Elementpaar-Regel).** `rev_well_ionic_xh` existiert
(INACTIVE seit 13.12.), D += P (chi_i - chi_j)^2 auch auf X-H. Gescheitert in Q5 an Regel B (PX13 +3,88, WCPT18 +1,84), also an
Strukturen mit geteiltem Proton. Vorschlag: nur zusammen mit A-3 und mit dem Brückengewicht aus A-3 messen. Erwartung: HF, HO-H,
MeO-H um 12 bis 25 tiefer (P = 8, Pauling-Differenzen), H-Cl kaum (Elektronegativitätsdifferenz klein, Defizit 45: bleibt offen).
Risiko: Achse b (PX13, WCPT18, PArel), Achse c. Aufwand: klein, Schalter vorhanden.

**A-3: Schwanzabgleich auch für X-H, aber nur für nicht verbrückende H (0 Parameter, Gruppenschalter Nachbarzahl des H).**
Siehe 2.3; gehört sachlich zu B und C.

**A-4: pi-Ordnung für offene Schalen.** Erst nach A-1 neu messen; A-1 ändert genau die Atome, an denen `pit` auffällt. Kein eigener
Vorschlag, solange n = 3 Pfade einer Familie.

Nicht vorgeschlagen: eine Tiefentabelle nach Element-Umgebung (Stufe 3b vollständig). Sie ist unter Leave-one-set-out nicht
tragfähig (in-sample +45,6 bis +113,6, LOSO -111 bis -122 MAD-Summe über 14 Sätze, SIGMA_DEPTH_CV) und durch die Entwurfsregel
ausgeschlossen. Die Abbildung D = s |k_b| (CN, Ladung, pi-Ordnung) aus Punkt 8 ist als `strength` gebaut; was davon fehlt, ist das
Argument "freie Valenz" (A-1), kein weiterer Tabelleneintrag.

## 2. Komplex B: nicht umgesetzte Hebel

### 2.1 Punkt 6, H-H-Repulsionsblend `rev_bo5_center` 1.3 -> 2.5

Vorlage: ROADMAP, Tabelle "Post-r0-fix attribution" (2026-09-13): H-H-Rest bei 1,6 r_e +16,3, davon RepulsionNonbonded +13,5;
Vault Punkt 6: 2.5 senkt den Rest auf +2,81, D_e unverändert. Gemessen unter der damaligen Mulde (vor mg3 und `strength`).
Der Schalter gilt für **alle** Paare der nicht-gebundenen Liste (`gfnff.h` Zeile 469, `ff_workspace.h` Zeile 732: R5 = Zentrum x
Kovalenzsumme), nicht nur für H-H.

Hypothese vorab (M3): (a) der Rest bei 1,6 r_e besteht unter b2 fort und 2.5 beseitigt ihn; (b) 2.5 als globaler Wert ändert
nicht-kovalente Kontakte um mehr als 1 kcal/mol. (a) widerlegt, wenn der b2-Rest schon ohne Änderung unter 5 liegt; (b) widerlegt,
wenn die vier Klasse-S-Kontaktkurven sich um weniger als 0,1 ändern.

H2-Kurve (`ref/A/h2_H-H_uks`, n = 1 Kurve), react-Replay vom Minimum nach außen, kcal/mol über dem Punkt r = 0,7415 A:

| r / A (r/r_e) | Referenz | b2, bo5 1.3 | b2, bo5 2.5 |
|---|---:|---:|---:|
| 0,816 (1,1) | 2,0 | -3,0 | -3,0 |
| 0,890 (1,2) | 7,1 | -2,1 | -2,1 |
| 0,964 (1,3) | 13,9 | 0,4 | 0,4 |
| 1,038 (1,4) | 21,8 | 6,3 | 6,3 |
| 1,112 (1,5) | 30,3 | 16,4 | 16,4 |
| 1,186 (1,6) | 39,0 | 39,3 | 25,9 |
| 1,335 (1,8) | 56,1 | 76,3 | 66,3 |
| 1,483 (2,0) | 71,8 | 103,4 | 97,5 |

- (a) widerlegt: der Rest bei 1,6 r_e ist unter b2 +0,3; mit 2.5 wird er -13,1. Der eine Messpunkt 1,6 r_e ist als Gütemaß
  ungeeignet, die Kurve kreuzt die Referenz dort zufällig (davor bis -16, danach bis +32).
- (b) bestätigt: rms gegen die Referenz (eigene Definition: alle Punkte unter 60 kcal/mol, 20 Punkte je Kurve) mit 1.3 -> 2.5:
  Wasserdimer 2,63 -> 4,13, CH4...H2O 12,66 -> 14,57, NH3...H2O 5,22 -> 7,77, HF-Dimer 1,96 -> 3,89 (4 von 4 schlechter; beim
  Wasserdimer liegt der Bereich O...O 2,4 bis 2,8 A dann 1,1 bis 3,0 unter dem 3,0-A-Punkt). Besser wird allein H + H2
  (`ref/C/h2_H`: 6,33 -> 1,68; bei 1,2 A 15,5 -> 0,8 gegen Referenz 3,2), schlechter H + CH4 (7,72 -> 12,78) und CH3 + CH4
  (8,09 -> 17,73).
- **Neuer Befund an H2 (n = 1 Kurve):** das Minimum der b2-Kurve liegt bei rund 0,82 A statt 0,74, und zwischen 0,74 und 0,96 A
  ändert sich die Energie um 3,4 kcal/mol (Referenz 13,9). `gfnff`: Minimum nahe 0,78 A. Nicht durch eine Optimierung bestätigt.

Urteil: Punkt 6 in der vorliegenden Form streichen. Was bleibt, ist (i) die zu harte nicht-gebundene H...H-Repulsion, wenn ein
H-Atom mit freier Valenz auf ein H trifft (H + H2), und (ii) die Form der H-H-Mulde. Vorschlag B-1: der bo5-Blend nur für Paare, in
denen mindestens ein Partner freie Valenz hat (rho aus A-1, dasselbe Kriterium wie `rev_bo13_valence`), Zentrum dann als ein
Elementpaar-Wert für H-H. Zwei gesättigte H (alle gewöhnlichen H...H-Kontakte) bleiben bitgleich. 1 Parameter. Erwartung: H + H2
rms 6,3 -> etwa 2 (obere Grenze, aus dem globalen Lauf), sonst nichts; untere Grenze: kein messbarer Effekt auf einem Satz. Risiko:
react-MD mit H-Atomen (Rekombination wird leichter), Achse d. Aufwand klein. Priorität niedrig.

### 2.2 Punkt 9, BH76-H-Abstraktions-TS

Vorlage: 14 TS mit 4 bis 25 kcal/mol E_over, "geometrisch von einem Addukt-H nicht trennbar, braucht ein neues Kriterium"
(Journal 2026-10-17 später; STAGE3A 1.5.2: die Partnergewichtung ändert sie nicht).

Hypothese vorab (M4): der Fehler dieser Barrieren ist unter b2 überwiegend der E_over-Betrag am TS. Widerlegt, wenn das Abschalten
von E_over den Fehler nicht senkt. Aufbau: BH76 mit `scripts/gmtkn55_reactions.py`, alle Strukturen einzeln (`-sp`, kein Spin an das
Kraftfeld, wie im Oktober-Benchmark), Arme `gfnff`, b0, b2, b2 ohne E_over, b2 mit Partnergewichtung. Kontrolle: `gfnff` 48,50 und
b0 43,25 stimmen mit den dokumentierten Werten überein (STAGE3A 2.9).

BH76 gesamt (n = 76): b2 MAD 26,97, mittlerer Fehler +4,13; ohne E_over 28,40 / -0,77; Partnergewichtung 26,97 (kein Effekt).
Zerlegung an den 30 TS, für die Hin- und Rückbarriere im Satz stehen: intrinsisch = Mittel der beiden Barrierenfehler,
Reaktionsanteil = Betrag ihrer Differenz (= Fehler der Reaktionsenergie).

| Arm | Gruppe | n | intrinsisch, Mittel | intrinsisch, Betrag | Fehler Reaktionsenergie, Mittel |
|---|---|---:|---:|---:|---:|
| b2 | TS mit E_over > 1 | 13 | +2,3 | 9,3 | 27,8 |
| b2 ohne E_over | TS mit E_over > 1 | 13 | -11,8 | 14,7 | 27,8 |
| b2 | übrige | 17 | +3,8 | 30,4 | 35,1 |
| b2 | alle | 30 | +3,2 | 21,3 | 31,9 |
| b0 | alle | 30 | +15,0 | 28,2 | 39,6 |
| gfnff | alle | 30 | +26,7 | 36,0 | 34,3 |

Widerlegt: ohne E_over wird der intrinsische Fehler der 13 H-Übertragungs-TS schlechter (9,3 -> 14,7), E_over hebt die Barrieren im
Mittel um 13,5 und trifft damit den Bedarf. Der Fehler sitzt in der Reaktionsenergie. Beispiele (kcal/mol): O + CH4 -> OH + CH3,
Barrierenfehler -54,5 hin und +21,2 zurück, also 75,7 Fehler der Reaktionsenergie; O + HCl -> OH + Cl 86,8; H + HCl -> H2 + Cl
40,7; OH + NH3 -> H2O + NH2 36,9. Das sind Bilanzen aus X-H-Bindungsenergien von Radikalen und Atomen, also Komplex A (M5).

Urteil: Punkt 9 ist in seiner Formulierung überholt. Ein Kriterium "freie Valenz" wird gebraucht, aber für die Fragmentenergien
(A-1), nicht um TS-H von Addukt-H zu trennen. Offen bleibt die Addukt-Seite: an den Klasse-C-Annäherungen liegt b2 bei 1,2 A um
+24,0 (H + CH4), +12,1 (H + NH3), +25,0 (H + H2O) über der Referenz (n = 3, M3), also eher zu repulsiv als zu bindend; ohne den
Valenzanteil wären es -58 bis -94.

### 2.3 X-H-Mulde im Bereich 1,2 bis 2 r_e (neu, verbindet A, B, C)

Hypothese vorab (M3b): die Abflachung der `strength`-Mulde, die Q15/Q16 an Schweratombindungen gefunden und mit dem Schwanzabgleich
behoben haben, besteht an X-H-Bindungen fort (dort ausgenommen durch `rev_well_tail_match_skip_h`; Q17 Zeile 102 nennt es als nicht
gemessen, "none of the 14 DLPNO curves measures an X-H bond"). Widerlegt, wenn das Verhältnis Modellanstieg zu Referenzanstieg bei
1,4 r_e für X-H über 0,85 liegt. Aufbau: 11 Klasse-A-Kurven, react-Replay vom Referenzminimum nach außen, Verhältnis der Energie
über dem Referenzminimum (n = 1 Kurve je Bindung).

| Bindung | b2 bei 1,4 r_e | b2 bei 1,6 r_e | b0 (mg3) bei 1,4 r_e | gfnff, feste Topologie, 1,4 r_e |
|---|---:|---:|---:|---:|
| H-H | 0,29 | 1,01 | 1,08 | 1,46 |
| H3C-H | 0,67 | 0,68 | 0,92 | 1,43 |
| HO-H | 0,69 | 0,67 | 0,84 | 1,01 |
| H2N-H | 0,51 | 0,52 | 0,93 | 1,20 |
| H-F | 0,43 | 0,43 | 1,16 | 1,07 |
| H-Cl | 0,36 | 0,38 | 1,08 | 0,70 |
| CH3O-H | 0,72 | 0,70 | 0,86 | 1,04 |
| NC-H | 0,84 | 0,85 | 1,13 | 1,67 |
| H3C-CH3 | 0,94 | 0,85 | 1,00 | 1,17 |
| H3C-NH2 | 0,84 | 0,77 | 0,86 | 1,04 |
| H3C-OH | 0,85 | 0,78 | 0,81 | 1,06 |

Nicht widerlegt: X-H 0,29 bis 0,84 bei 1,4 r_e (Median 0,59, n = 8), Schweratombindungen 0,84 bis 0,94 (n = 3). In Energie: N-H bei
1,42 A 20,0 statt 39,4, O-H bei 1,44 A 37,2 statt 55,4, C-H bei 1,53 A 23,7 statt 35,6. Vorbehalte: b0 ist an genau diesen
Kurven angepasst (kein unabhängiger Beleg für mg3); die Referenz ist eine starre UKS-Streckung; der Schwanzabgleich für X-H
(Q16, Schalter `rev_well_tail_match`, am 14.12. entfernt) ist mit dieser Binary nicht messbar.

Bekannter Stand dazu: Q16 hat den Abgleich auf allen Bindungen gemessen und an zwei Achsen verworfen (AHB21 +0,33 MAD, größter
Schritt der Protonentransfer-Scans +0,12/+0,19), beide aus X-H-Bindungen mit geteiltem Proton; aufgegeben wurden dafür WCPT18
-0,21 und PArel -0,15 (Q17 Zeile 12). Die Abwägung lautete also +0,33 auf einem Satz gegen eine Mulde, die im mittleren Bereich
um den Faktor 1,2 bis 3,4 zu weich ist; die zweite Seite war damals nicht gemessen.

Vorschlag A-3/B-2: Schwanzabgleich auf X-H mit dem Gewicht (1 - b_zweit), b_zweit = Bindungsordnung des H zu seinem zweitstärksten
Partner (stetig, 0 am gewöhnlichen X-H, nahe 1 am geteilten Proton). Kein Zahlenparameter. Erwartung: Verhältnisse bei 1,4 bis
1,6 r_e 0,36 bis 0,84 -> etwa 0,8 bis 1,0 (obere Grenze, aus den Schweratombindungen übertragen); AHB21 und die Scans der Achse c
bleiben nahe bitgleich, weil dort b_zweit groß ist; auf Sätzen kaum Wirkung (Q16: BH76 -0,38 mit allen Bindungen gegen -0,33
ohne X-H). Der Nutzen liegt in der Dynamik (C-H- und N-H-Aktivierung bei hoher Temperatur ist heute um 8 bis 19 kcal/mol zu
billig), nicht in den Satz-MADs. Risiko: Achse c (Stetigkeit des Gewichts entlang eines Transfers), Achse d. Aufwand: klein, der
Codepfad des Abgleichs besteht.

### 2.4 Partnergewichtung `rev_over_partner_weight` (Opt-in), neu gemessen

Nicht Teil der Liste, aber derselbe Block. Unter b2 (M3, M4, M6; eigene Messungen):

- PX13 (n = 13): b2 102,5 -> 38,5; ohne E_over 40,1; mittlerer Fehler +95,6 -> +5,4. WCPT18 (n = 18): 24,9 -> 24,4, ohne E_over 21,3.
  Der gesamte PX13-Fehler unter b2 ist also E_over am geteilten Proton.
- Kontaktkurven Klasse S (n = 4): rms 2,63 -> 1,28, 12,66 -> 4,90, 5,22 -> 2,87, 1,96 -> 1,88, 4 von 4 besser; die Änderungen
  liegen nur bei Schweratomabständen von 2,3 bis 2,4 A. Im Oktober waren 4 von 4 schlechter (STAGE3A 1.5.2). Die Begründung
  "Kontaktverlust" für den Default aus gilt unter b2 so nicht mehr (andere rms-Definition als das Kontakt-Harness, deshalb mit
  `scripts/revgfnff_contact.py` nachzumessen).
- Dagegen an zwei ORCA-Frames aus der react-MD mit geminalem H...H-Kontakt (`test_cases/revgfnff_pw_md/5a`, n = 2): Referenz
  115,7 und 104,2 (484 und 436), b2 122,8 und 115,2 (514 und 482), mit Partnergewichtung 58,3 und 69,8 (244 und 292). Der
  Mechanismus aus 5a (zwei H am selben N entwerten sich) besteht fort.

Vorschlag B-3: Partnergewichtung nur zwischen Schweratom und H, nie zwischen zwei H (Elementpaar-Schalter, 0 Parameter; entspricht
dem nie eingebauten `rev_over_partner_hh`). Erwartung: PX13 nahe 40 bis 70 (untere Grenze 38,5 aus dem vollen Schalter, obere 69,6
aus RULES_OVERVIEW), die zwei Frames wieder bei b2. Risiko: Achse d (react-MD; die Kampagne vom 17.10. war am Binary vom 18.11.
nicht reproduzierbar, 0,011 statt 0,128 schlechte Trajektorien, n = 180, TODO.md), Achse b klein. Aufwand: klein.

### 2.5 Stufe 3b

Überholt (Abgleich Nr. 8 und 10); was davon fachlich übrig ist, steht in A-1 und A-2.

## 3. Komplex C: Onium- und Kontaktblock

### 3.1 Reste aus Punkt 7 unter b2 (M9, n = 1 je Struktur)

| Posten | Oktober | b2 heute | Bemerkung |
|---|---|---|---|
| IL16 187/202/212/227 und PArel sugar2, H...Anion-Kontakt | 1,6 bis 3,7 | 1,67 / 3,69 / 3,30 / 3,01 und 1,57; dazu IL16 148 mit 1,46 | unverändert; reine E_over-Kalibrierung an einem H mit nicht-gebundenem Anionkontakt |
| S30L-CI 24 (Dikation mit zwei Gegenionen) | 71 | AB 71,46, B 70,87, A 0,00 | kürzt sich in der Assoziationsenergie bis auf 0,59; relevant für Kräfte, nicht für die Bilanz |
| S30L-CI 24 mit `charge_groups ionpairs` | - | AB 0,01, B 0,00 | E_over verschwindet, aber die Energien sinken um 61,6 (AB) und 13,6 (B): Assoziation -48,0; gegen die Referenz nicht geprüft |
| MOR41 PR17 (Metall-Amin f = 0,75) | offen | E_over 0,00, Bond-Term mit und ohne Onium-Regel gleich | vermutlich durch `rev_share_metal_pairs false` (14.11.) erledigt; der Share-Faktor selbst wurde nicht ausgelesen |

### 3.2 Punkt 5d und 5e neu gemessen (M6)

Hypothese vorab: b2 hat die tiefen Methanol-Dimer-Zustände und den Protonentransfer-Scan gegenüber Oktober verschoben; die
Onium-Regel senkt beide. Widerlegt, wenn Regel an und aus innerhalb von 5 kcal/mol gleich sind. Daten: 26 MD-Frames und starre Scans
mit r2SCAN-3c-Referenz (min aus RKS, BS-UKS, Triplett) aus `test_cases/revgfnff_pw_md/5a/orca`, frische Topologie je Frame, relativ
zum Startframe. Kontrolle: b0 gibt für Frame 1848 -306,9 (-1284; dokumentiert -1274), `gfnff` -115,2 (-482; dokumentiert -482).

| Struktur | Referenz | gfnff | b0 | b2 | b2 ohne Onium-Regel |
|---|---:|---:|---:|---:|---:|
| meoh2 r2, Frame 1848 | +283,7 (+1187) | -115,2 (-482) | -306,9 (-1284) | -52,1 (-218) | +71,2 (+298) |
| meoh2 r2, MD-Minimum | +296,1 (+1239) | -105,2 (-440) | -299,2 (-1252) | -45,4 (-190) | +81,5 (+341) |
| meoh2 r1, Frame 1514 | +290,2 (+1214) | +39,7 (+166) | -106,1 (-444) | +100,4 (+420) | +100,4 (+420) |
| meoh2 r2, Frame 274 (Einsatz) | +100,9 (+422) | +30,4 (+127) | +55,9 (+234) | -7,9 (-33) | -7,9 (-33) |
| meoh2 r1, Frame 211 (Einsatz) | +185,2 (+775) | +83,7 (+350) | +113,8 (+476) | +51,4 (+215) | +51,4 (+215) |
| Scan N-H...O, d(N-H) 2,08 A | +94,6 (+396) | +28,9 (+121) | -16,0 (-67) | +27,0 (+113) | +142,0 (+594) |
| Scan N-H...O, d(N-H) 2,19 A | +101,8 (+426) | +25,8 (+108) | -17,7 (-74) | +26,5 (+111) | +154,4 (+646) |
| Scan N-H...O, d(N-H) 2,30 A | +113,3 (+474) | +32,3 (+135) | -10,3 (-43) | +34,7 (+145) | +165,4 (+692) |

- 5d: b2 hat Frame 1848 um 255 kcal/mol (1066 kJ/mol) angehoben, er liegt aber weiter 336 (1405) unter der Referenz und, wichtiger,
  52 (218) **unter** dem Startzustand; er bleibt ein Attraktor. Die Onium-Regel macht 123 (516) davon aus (n = 2 Frames einer
  Trajektorie). Geometrie: zwei dreibindige O in einem neutralen System (CH3-OH2 und HC-OH2), also zwei "Onium"-Zentren ohne Kation.
- Die beiden Einsatz-Frames (ein H zugleich an O, 0,88 bis 0,98 A, und an C, 1,06 bis 1,25 A; fünfbindiges C) sind unter b2
  schlechter als unter b0 und `gfnff`. Ursache eingegrenzt (n = 2): mit `rev_share_h_first false` +48,5 und +106,8 (203 und 447
  kJ/mol), mit dem Opt-in `rev_h_scope true` +113,3 und +171,1 (474 und 716) gegen Referenz +100,9 und +185,2. `rev_h_scope`
  überschießt dafür am geminalen NH3-Frame (192,4 statt 115,7; 805 statt 484).
- 5e: der Scan liegt unter b2 auf `gfnff`-Niveau (+27 bis +35) statt bei -13 bis -25 wie im Oktober, die Referenz bei +95 bis +113.
  Die Punkte zwischen 1,40 und 1,85 A sind in der frischen Topologie nicht auswertbar (das H gehört dort zu keinem Partner, alle
  Arme +103 bis +112); eine Aussage über die Kurvenform braucht die getragene Topologie der Scorecard-Achse c.

### 3.3 Eigene Messung M8: die Onium-Regel an einem Radikalpaar

Hypothese vorab: Bedingung (d) der Regel ("Komponente ist ein Kation: gerundete topologische Ladung >= +1 **oder** ungerade
Elektronenzahl", STAGE3A 1.5.1) erkennt ein hypervalentes Radikal neben einem zweiten Radikal als Onium. Widerlegt, wenn die
Bindung des überzähligen H mit und ohne Regel gleich ist. Erster Versuch mit isoliertem H3O und NH4 (ungerade Gesamtelektronenzahl):
kein Unterschied, weil Bedingung (a) "geschlossene Schale" die Regel dort abschaltet; die Hypothese war so nicht prüfbar. Zweiter
Versuch: dasselbe Radikal mit einem H-Atom in 6 A Abstand, System mit gerader Elektronenzahl.

| System (neutral, n = 1) | Reaktion | b2 | b2 ohne Onium-Regel |
|---|---|---:|---:|
| H3O + H | -> H2O + 2 H | +68,8 (+288) | -61,6 (-258) |
| NH4 + H | -> NH3 + 2 H | +102,9 (+431) | -48,5 (-203) |

Positiv heißt: das überzählige H ist gebunden. Nicht widerlegt. Mit der Regel bekommt das hypervalente Radikal ein volles viertes
beziehungsweise drittes X-H-Well (E_over 0,0 statt 43,9 und 43,2; Bond-Term 92,9 und 113,3 statt 6,4 und 5,1). Die Referenz habe
ich nicht gerechnet; nach Literatur (aus dem Gedächtnis, ungeprüft) zerfallen H3O und NH4 exotherm oder nahezu thermoneutral, das
Vorzeichen ohne Regel ist also plausibel, die Größe nicht belegt.

### 3.4 Ionenpaar im neutralen System: zwei Beschreibungen, beide falsch (M7, M8, M9)

| Größe | Referenz | neutrale Fragmente (b2) | b2 ohne Onium-Regel | Ionenpaar-Gruppen | Ionenpaar + Ladungszustands-Referenz |
|---|---:|---:|---:|---:|---:|
| Scan N-H...O bei 2,08 / 2,19 / 2,30 A (n = 1 Scan) | 94,6 / 101,8 / 113,3 | 27,0 / 26,5 / 34,7 | 142,0 / 154,4 / 165,4 | 199,6 / 201,5 / 209,1 | 147,9 / 149,9 / 157,7 |
| IL16, MAD (mittlerer Fehler), n = 16 | - | 71,07 (-38,99) | 81,93 (-9,08) | 36,89 (-6,27); mit `ionpair_aromatic` 17,44 (+17,44, alle 16 zwischen +4,4 und +27,0) | nicht gerechnet |

Schalter: `-gfnff.charge_groups ionpairs`, `-gfnff.ionpair_aromatic true`, `-gfnff.rev_charge_state_ref true`. Weitere Arme am Scan:
`ion_q2_k 2.74` senkt nur um 3 bis 4 (604 bis 647 kJ/mol statt 619 bis 660); `rev_frag_soft_scope all` mit `rev_frag_soft_pairs all`
ändert nichts (Ursache nicht untersucht, möglicherweise greift der Term mit Ladungsgruppen nicht). IL16 mit Ionenpaar-Gruppen: die
Onium-Regel ist dann fast wirkungslos (36,89 mit, 37,24 ohne), weil die Gruppenladung das Budget selbst liefert.

Lesart:

- IL16 unter b2 reproduziert den Befund der Vault-Notiz (19,56 dort, 17,44 hier): mit richtigen Ladungen bleiben alle 16 Paare
  unterbunden.
- Am Kontakt-Ionenpaar des Protonentransfers ist die ionische Beschreibung um 44 bis 53 zu hoch, die neutrale um 68 bis 79 zu tief.
  Ein Zwei-Zustands-Ansatz (EVB) hilft hier grundsätzlich nicht: sein unterer Eigenwert liegt unter beiden Diabaten, die Referenz
  aber dazwischen. Einer der beiden Zustände ist also selbst falsch.
- Der Referenzwert liegt an allen drei Punkten bei 0,40 bis 0,41 der Spanne zwischen "Regel aus" und "Regel an":
  (142,0 - 94,6)/(142,0 - 27,0) = 0,41; (154,4 - 101,8)/(154,4 - 26,5) = 0,41; (165,4 - 113,3)/(165,4 - 34,7) = 0,40. Das ist eine
  Auffälligkeit an n = 1 Scan mit drei benachbarten Punkten, keine Kalibrierung; sie sagt nur, dass ein Onium, das aus einem
  neutralen Paar entsteht, weniger als ein volles Budget verdient.

### 3.5 Ursachenhypothesen C, Rang und billigste Widerlegung

| Rang | Hypothese | Stand | billigste widerlegende Messung | liegt vor? |
|---|---|---|---|---|
| 1 | Die Regel leitet "Kation" aus der Parität der Komponente ab; damit sind Radikalpaar und Ionenpaar ununterscheidbar | gemessen (M8, n = 2; Frames, n = 2) | Radikalpaar, bei dem Regel an = aus | nein, Gegenteil gemessen |
| 2 | Neutrale Systeme mit Ionenpaar bekommen keine Gruppenladungen; das ist die gemeinsame Ursache von IL16 71, S30L-CI 24 und dem zu billigen Protonentransfer | gemessen: IL16 71,07 -> 17,44, S30L-CI 24 E_over 71 -> 0 (M9) | Sentinel-Sätze der Scorecard mit `ionpairs` als Zusatz zu b2 (Regel A/B) | nein |
| 3 | Zwischen Kontakt-Ionen fehlt Ladungsübertragung und Polarisation (IL16 +17, Kontaktpaar +44 bis +53) | IL16-LED (n = 4, Vault): zwei Drittel auf HF-Niveau; feste Bruchladung widerlegt; `ion_q2_k` an IL16 angepasst überträgt sich nicht auf das Kontaktpaar (3 bis 4 von rund 50, M8) | Hirshfeld-Ladung des H3O-Fragments entlang des Scans (Q4 hat Hirshfeld-Ladungen für 7 andere Scans) | nein für diesen Scan |
| 4 | E_over-Kalibrierung am H mit Anionkontakt (1,5 bis 3,7) | unverändert, klein | - | ja |

### 3.6 Lösungsvorschläge C

**C-1: Onium-Budget aus der Gruppenladung, Paritätsklausel streichen (0 Parameter).** X_i = clamp(q_Gruppe,i, 0, 1) für N mit 4 und
O mit 3 Partnern, q_Gruppe die ganzzahlige Ladung der EEQ-Gruppe, zu der das Zentrum gehört. Das ist die Regel "Überschussbudget
nach Ladung, nicht nach Element" aus der Valenzanteil-Notiz (Nachtrag 8, 2026-09-17), konsequent auch gegen die Parität. Folge:
ein Radikalpaar hat q = 0 und kein Budget (M8-Fall richtig), ein Kation hat q = +1 (NH4+, H3O+ exakt wie heute). Voraussetzung ist
C-2, sonst verliert IL16 das Budget (IL16/227: qgroup -0,024, STAGE3A 1.5.1).
- Erwartung: die tiefen Zustände der Methanol-Dimer-Klasse steigen um rund 120 (n = 2 Frames), der M8-Fall kippt um 130 bis 150
  je Zentrum; obere Grenze der Nebenwirkung: die 7 TS mit ionenpaarartiger Bindungsliste verlieren ihren Gewinn (WCPT18 24,9 ->
  bis 51,8, PX13 102,5 -> bis 118,5; das sind die Werte mit ganz abgeschalteter Regel, M4), wenn C-2 sie nicht als Ionenpaar erkennt.
- Risiko: Achse b (WCPT18, PX13, IL16, PArel: sugar2 hätte ohne Regel E_over 41,7), Achse c (Budget springt, wenn eine Gruppe
  entsteht; braucht ein stetiges q über das Blendfenster), Achse d.
- Aufwand: mittel (Regel selbst klein, die Stetigkeit im react-Modus ist die Arbeit).

**C-2: Ionenpaar-Wahrnehmung als Standard für neutrale Systeme (kein neuer Parameter, Gruppenschalter; `ionpairs` plus
`ionpair_aromatic` existieren als "experimental").** Erwartung: IL16 71 -> 17, S30L-CI 24 E_over 71 -> 0. Untere Grenze: Kosten
auf Sätzen ohne Ionenpaar, falls die Wahrnehmung falsch-positiv ist (nicht gemessen); S30L-CI 24 verschiebt sich um -48, Richtung
gegen die Referenz ungeprüft. Risiko: Achse b breit (jeder Satz mit zwitterionischen oder H-verbrückten Strukturen), Achse f
(bitgleich nur, wenn kein Ionenpaar erkannt wird). Aufwand: Messung zuerst, kein Code.

**C-3: Kontaktterm zwischen entgegengesetzt geladenen Gruppen, abstandsabhängig (1 Parameter je Vorzeichenpaar, höchstens 1 Form-
parameter).** `ion_q2_k` existiert (E = -k |Q_A Q_B| S(N_AB), IL16 19,56 -> 7,13 bei k = 2,74, an 16 Reaktionen angepasst). Der
Scan zeigt, dass diese Form mit dem IL16-Wert am H-verbrückten Kontaktpaar eine Größenordnung zu wenig liefert (n = 1). Bevor
daran gedreht wird, Hypothese 3 prüfen (Ladung des Fragments in der Referenz). Kein Vorschlag für einen Wert.

**C-4: gebrochenes Onium-Budget für Onium aus neutralem Paar.** Die Zahl 0,40 aus 3.4 wäre ein Parameter aus n = 1; nicht
vorgeschlagen, nur als Prüfgröße für C-1 bis C-3 notiert: eine richtige Lösung muss diesen Scan auf 95 bis 113 bringen.

**C-5: `rev_h_scope` für das fünfbindige C am Einsatz des Methanol-Kollapses.** Opt-in vorhanden; hebt die zwei Einsatz-Frames
auf 113 und 171 gegen 101 und 185, überschießt aber am geminalen NH3-Frame um 77 (n = 3 Frames). Kandidat für eine Messung auf
der Scorecard, kein Default-Vorschlag.

## 4. Zusammenhänge zwischen den drei Komplexen

1. **Fehlende Elektronenbuchhaltung je Atom.** GFN-FF liest Unterkoordination als Mehrfachbindung (A: Radikal = Olefin) und die
   Onium-Regel liest ungerade Parität als Ladung (C: Radikalpaar = Ionenpaar). Beides ist dieselbe Lücke, die die Valenzanteil-Notiz
   als "eigene Bindungszustandsgröße" beschreibt. Eine einzige Größe, freie Valenz F_i mit Ladungszustand, bedient A-1
   (Bindungsstärke), C-1 (Budget), B-1 (H...H-Blend) und existiert für das 1,3-Gate bereits. Das ist der gemeinsame Hebel.
2. **X-H-Mulde im mittleren Bereich** (2.3): betrifft die C-H-Bruchpfade (A; 5k: "C-H-Bruch 1,49 bis 1,89 A 40 bis 47 zu tief"),
   die H-Übertragung (B) und den Protonentransfer (C; Q4: b2 liegt auf 0 von 7 Scans unter der Nullkurve). Ein Hebel (A-3/B-2),
   drei Wirkungen; er ist zugleich der Grund, warum `rev_well_ionic_xh` (A-2) allein an PX13/WCPT18 scheiterte.
3. **Barrierenfehler = Reaktionsenergiefehler** (2.2): B-Punkt 9 ist ein A-Problem.
4. **E_over am geteilten Proton** verbindet die Partnergewichtung (B, PX13 102,5 -> 38,5) mit den Onium-TS (C, WCPT18 mit Regel
   24,9, ohne 51,8).
5. Kein Zusammenhang, obwohl es so aussieht: der S30L-CI-24-Rest (kürzt sich in der Bilanz) und der H...Anion-Rest von 1,5 bis 3,7
   sind Kalibrierdetails von E_over und hängen an keinem der Hebel oben.

## 5. Sackgassen (belegt, nicht wiederholen)

- Zentrumsenergie für unterkoordiniertes C mit pi-Ausnahme (`p_C`, 5k-b): Ethan kippt auf +19,6, RSE43 +11,7.
- sp3-Parameter für sp2-C ohne pi-Partner als Stufe (`rev_sp2_needs_pi`, 5k-c): RSE43 +8,13, YBDE18 +4,69. Jede Fassung mit einer
  Stufe zwischen lokalisiertem und delokalisiertem Radikal trifft dasselbe.
- Tiefentabelle Elementpaar x Ordnung oder Element-Umgebung: LOSO -111 bis -122 (SIGMA_DEPTH_CV); Klassen-Refit höchstens 3 von
  11,3 WTMAD-2-Einheiten (Refit-Sonde 17.10.).
- `rev_well_form mg` als Abhilfe: GMTKN55 gepaart +2,97 (5k). mg3 insgesamt: an Klasse A in-sample gut (M3b), auf Sätzen 23
  Verletzungen der gfnff-Regel (STAGE3A 2.9).
- `rev_bo5_center 2.5` global: 4 von 4 Kontaktkurven schlechter, Zielgröße unter b2 nicht mehr vorhanden (2.1).
- E_over abschwächen oder abschalten, um TS zu senken: BH76 intrinsisch 9,3 -> 14,7 (2.2); schon am 17.10. verworfen (IL16, RSE43).
- Onium-Regel abschalten: WCPT18 24,9 -> 51,8, IL16 71,1 -> 81,9 (M4). Die Regel ist nicht falsch, ihr Kriterium ist es.
- SQE, feste Bruchladungen, termaufgelöste Dämpfung der Anionen-PA, EVB für SN2: jeweils nach Vorab-Registrierung widerlegt oder
  angehalten (RULES_OVERVIEW Zeilen `rev_charge_model`, `rev_vb_*`; Q28, Q31; Vault-Notiz IL16). Für das Kontakt-Ionenpaar kommt
  hinzu, dass ein unterer Eigenwert die Referenz zwischen den Diabaten nicht erreichen kann (3.4).
- Einen Rest an einem einzelnen Kurvenpunkt als Hebelmaß verwenden (H-H bei 1,6 r_e): die Kurve kreuzt dort.

## 6. Fahrplan: was zuerst messen

| Rang | Messung | Entscheidet | Aufwand | Code |
|---|---|---|---|---|
| 1 | Emulation von A-1 aus Bindungsdumps: freie Valenz je Atom, Tiefenänderung je Bindung, Wirkung auf BH76-Reaktionsenergien (30 Paare), RSE43, YBDE18, W4-11, G21IP/EA, die 8 Pfade, die 13 starren Brüche. Vorab-Kriterium: BH76-Reaktionsfehler 31,9 -> unter 22 und kein Satz über Regel B | ob "Radikal als Mehrfachbindung" die gemeinsame Ursache von A und B ist | 1 Agententag | nein |
| 2 | X-H-Streckkurven (die 8 aus 2.3 plus DLPNO an 3 bis 4 davon, da r2SCAN-3c UKS die einzige Referenz ist) mit dem Schwanzabgleich auf X-H; zuerst mit einer Binary des Commits `48919c52`, der den Schalter noch hat (Bau ist Betreiberentscheidung), dann das Gewicht (1 - b_zweit) | ob A-3/B-2 die weiche Mulde behebt, ohne Achse c zu verletzen | Stunden für die Kurven, DLPNO einige Kernstunden | erst im zweiten Schritt |
| 3 | Scorecard (Achsen b, c, f) für b2 + `charge_groups ionpairs` + `ionpair_aromatic`, und für b2 ohne Onium-Regel mit denselben Gruppen | ob C-2 als Standard tragfähig ist und C-1 damit möglich wird | Scorecard-Lauf | nein |
| 4 | Hirshfeld-Ladung des H3O-Fragments entlang des N-H...O-Scans aus den vorhandenen ORCA-Ausgaben | Hypothese 3 aus 3.5 (Ladungsübertragung) | Minuten | nein |
| 5 | Partnergewichtung unter b2: Kontakt-Harness und die zwei geminalen Frames; dann die H-H-Ausnahme | B-3 | klein | klein |
| 6 | H2: Optimierung und Frequenz unter b2 (n = 1), um das verschobene Minimum zu bestätigen oder zu verwerfen | Befund aus 2.1 | Minuten | nein |

Reihenfolge-Begründung: 1 und 3 kosten keinen Code und entscheiden über die zwei strukturellen Vorschläge; 2 braucht eine alte
Binary oder wenige Zeilen; 4 bis 6 sind Kleinigkeiten, die Annahmen dieses Gutachtens prüfen.

## 7. Was geprüft wurde und was nicht

Geprüft (eigene Läufe, alle `-sp`, n wie angegeben): M1 8 Pfade x 25 Arme; M2 8 Fragmente x 5 Arme; M3 15 Kurven x 8 Arme und
M3b 11 Kurven x 7 Arme; M4 6 GMTKN55-Sätze (IL16, RSE43, BH76, WCPT18, PX13, PArel) x 6 Arme; M5 13 starre Brüche x 3 Arme; M6
2 Scans und 26 Frames x 7 Arme; M7/M8 konstruierte Radikalpaare und Schalterarme; M9 IL16 x 5 Arme, S30L-CI 24, PR17, sugar2.
Kontrollen gegen dokumentierte Zahlen: Oktober-Pfade (72,9 / 30,9), `gfnff`- und b0-MADs von BH76, PX13, PArel, RSE43, IL16,
Frame 1848.

Nicht geprüft: Gradienten, MD, Optimierungen, GPU, periodische Zellen; Spin am Kraftfeld (alle Radikale ohne Spinangabe); jede
Referenz jenseits von r2SCAN-3c (Q0 nennt für Anionen und SN2 einen mittleren Fehler von 10,8 kcal/mol gegen DLPNO); die
Literaturwerte zu H3O und NH4; das Kontakt-Harness und die Scorecard selbst (eigene rms-Definitionen); warum
`rev_frag_soft_charge` mit Ladungsgruppen nichts ändert; die Definition von `rev_radical_hyb` (nur dessen Zahlen aus REACTIVITY_WP
gelesen); 4 der 17 für M5 vorgesehenen Bindungen (O-O, N-N, F-F, Cl-Cl). Keine der vorgeschlagenen Formen ist gebaut oder emuliert;
Erwartungsgrenzen sind aus den Messungen abgeleitete Schätzungen. Punkt 5b (NVE-Drift bei kleinem Schritt) wurde nicht bearbeitet.

Menschliche Prüfung steht aus.
