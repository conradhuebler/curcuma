# Gutachten: Lösungsmittel- und Ladungsseite von gfnff/revgfnff zusammengedacht (22.12.2026)

KI-erzeugt (Claude Fable, Gutachter-Agent), nicht von einem Menschen geprüft. Kein Quellcode geändert, kein Commit, keine ORCA-Rechnung,
keine MD, keine Netzabfrage. Stand: Branch `revgfnff`, HEAD `e09e31de`; Worktree des neuen Kraftfelds nur gelesen.
Einheiten: kcal/mol, kJ/mol in Klammern (x 4,184). Jede Zahl trägt n und Quelle. "Vermutung" heißt: nicht gemessen.

Kurzzeichen der Quellen: T44-T47 = `docs/REV_GFNFF_TODO.md` Einträge 44 bis 47; HY = `docs/HYBRID_QM_FF.md`; LV = `docs/REV_GFNFF_QMMM_LEVERS_2026-12-21.md`;
INV7 = `docs/REV_GFNFF_GFNFF_FINDINGS_INVENTORY_2026-12-19.md` Abschnitt 7; Q49, Q29, Q31, Q37, Q48 = die gleichnamigen `docs/REV_GFNFF_Q*`-Berichte;
RO = `docs/REV_GFNFF_RULES_OVERVIEW.md`; FCM = `docs/FRAG_CHARGE_MODEL.md`; NQ2 = `docs/new_ff/FF_NEW_REACTIVE_STAGE1B_Q2_2026-12-21.md`,
NK = `docs/new_ff/FF_NEW_REACTIVE_STAGE2_COUPLING_2026-12-22.md`, NSY = `docs/new_ff/FF_NEW_REACTIVE_DESIGN_SYNTHESIS_2026-12-19.md` (alle im Worktree
`/home/conrad/src/curcuma_branches/newff/curcuma`); GA, GB, GE, GF = frühere Gutachten `REV_GFNFF_FABLE_REVIEW_POTENTIAL_A/B_2026-12-13`, `..._ENERGETICS_2026-12-19`, `..._ESP_2026-12-10`.

## 0. Kurzbriefing

**Empfehlung.** Die verstreuten Befunde sind im Kern drei Dinge, nicht zwölf: (1) GFN-FF kennt keine lokalisierte ganzzahlige Ladung, nur eine
Summenbedingung je Fragment; (2) der H-Brückenterm antwortet auf den Akzeptor anders als die Referenz, und zwar so, dass eine Konstante ihn schlägt;
(3) die Abstoßungswand an H-Kontakten mit Cl setzt zu spät ein. Für revgfnff lohnen genau zwei kleine Bauten (Ladungsplatzierung mit Gegenionen;
Cl-H-Wand als Elementpaar-Term), beide erst nach je einer Messung. Alles, was die Antwort des Ladungsmodells selbst betrifft (Kopplung benachbarter
Protonierungen, Lokalisierung, Akzeptorstärke je Umgebung), gehört in das neue Kraftfeld. Kein an GFN2 angepasster Faktor gehört in ein Preset.

| Option | Nutzen (Zahl) | Kosten | Risiko |
|---|---|---|---|
| A (empfohlen): Fahrplan Abschnitt 7, Schritte 1 bis 5 | freies Cl- von +1,00 auf -1 (heute 4 von 4 falsch, NQ2; hier 1 Cluster nachgerechnet); Cl...H-Fehler bei 2,0 A von -5,2 bis -8,3 auf etwa +-1,5 (n = 4 Kurven, Vorabauswertung Q53); N-Akzeptoren: Ursache der Streuung geklärt statt Faktor geraten | 2 Messungen ohne Bau (Stunden), 2 Opus-Sitzungen, 1 kleine DLPNO-Serie (etwa 10 Kernstunden) | mittel: richtige Ladungen können Sätze verschlechtern, die von einer Fehlerkompensation leben (BH76RC 43,67 -> 49,07 beim letzten Platzierungswechsel, FCM) |
| B: N-Basizität je Valenzzustand jetzt bauen (LV, Hebel L3) | laut Vorabauswertung Q54 keiner: eta^2 0,43, Permutation p 0,23, Testhälfte +39 % schlechter (n = 22) | 1 Opus-Sitzung + GPU-Port | hoch: registrierte Regel verfehlt |
| C: Ladungsgruppen je Monomer als Standard für Polyelektrolyte | w in Wasser +29,6 -> +7,5 (Soll 0,4 bis 1,3), aber in der Gasphase +46,9 -> +17,1 (Soll 44,5), n = 6 (NK) | klein | hoch: Fragmentklassen-Parameter (Designregel), Gruppendefinition verschiebt w um 20 |
| D: nichts an revgfnff, alles ins neue Kraftfeld | 0 für revgfnff | 0 | Cl- bleibt in geladenen Clustern stillschweigend +1 |

**Größte Unsicherheit:** Die Zahlen zu Q53 und Q54 in diesem Text sind meine Vorabauswertung fertiger Rechnungen mit den Skripten der Kampagnen, nicht deren
Bericht; und fast alle Aussagen über echte Grenzflächen (Tropfen, Rezeptor) haben n = 1 gegen GFN2.

## 1. Datenlage und eigene Rechnungen

### 1.1 Was vorlag und was fehlte

- `docs/REV_GFNFF_Q53_*.md` und `docs/REV_GFNFF_Q54_*.md` **existieren nicht** (`ls docs`). Vorhanden: beide PREREG, `q53_models.json` (70 Geometrien),
  `q54_models.json` (nur die 10 Q49-Komplexe), `refT.log` mit 210 von 210 DLPNO-Jobs `rc 0` (Q53) und `ref.log` mit 48 von 48 (Q54, 16 neue Komplexe).
  Die Dateien `q53_ref_T.json`, `q54_ref_T.json` und die Modellläufe der 16 neuen Q54-Komplexe fehlen.
- Der r2SCAN-3c/CPCM-Schiedsrichter der Kopplung (NK Stufe B, `ff_stage2_coupling/orca_B/`) lief während dieser Arbeit: 17 von 24 Punkten fertig.

### 1.2 Eigene Rechnungen (Binary-Kopie `test_cases/revgfnff_q51/curcuma_release_m`, md5 b7e83126, 1 Thread je Lauf, höchstens 2 zugleich)

Alle Ausgaben liegen nur im Sitzungs-Scratch, nichts wurde in die Kampagnenverzeichnisse geschrieben.

| Nr | Was | Hypothese | Widerlegungskriterium | Ergebnis |
|---|---|---|---|---|
| R1 | 6 `-sp` an `hoC_cluster_L8` aus NQ2 (336 Atome, Q = +2: Kette +4, 2 Cl-, 40 H2O): gfnff, gfnff `frag_charge_model reference`, revgfnff b2, gfnff `charge_groups auto`, `frag_charge_atomic_ea true`, `charge_groups ionpairs` | Cl = +1,00 kommt aus der Platzierungsregel `ensemble`, nicht aus der Phase-2-EEQ | mit `reference` bleibt Cl bei +1 | bestätigt, n = 1 Cluster: `ensemble` Cl +1,00 / +1,00, Kette 0,00 (gfnff und b2 gleich); `reference` Cl 0,00 / 0,00, Kette +2,00; `auto`, `atomic_ea`, `ionpairs` ändern nichts (`ionpairs` meldet "neutral systems only"). Energie `reference` 0,488 Eh = 306 kcal/mol (1282 kJ/mol) unter `ensemble` (nicht vergleichbare Platzierungen, nur Größenordnung) |
| R2 | Q53: `q53_analyse.py` unverändert auf einer Scratch-Kopie, Referenz aus den fertigen `runs_refT/*/out.log` mit `parse()` aus `q53_orca.py` gelesen (70 Geometrien, 0 unfertig, max T1 0,010) | die GFN2-Befunde T44/LV (Wand 3- bis 4-mal zu schwach; O-H...Cl-Mulde zu tief) halten gegen DLPNO | Regeln M2, M3 der PREREG | M3 bestätigt (4 von 4), M2 nicht bestätigt, Einzelheiten 2.4 |
| R3 | Q54: `q54_models.py` (2 statt 4 Worker) und `q54_analyse.py` auf einer Scratch-Kopie: 234 `-sp` (26 Geometrien x 3 Teile x 3 Methoden, 2 s gesamt), Referenz wie R2 (16 Komplexe, max T1 0,014) | der Valenzzustand des N erklärt den Fehler | Regel (2) der PREREG: eta^2 >= 0,5 und LOO-Verhältnis <= 0,7 | nicht erfüllt, Einzelheiten 2.2 |
| R4 | nachträglich, nicht registriert: Zerlegung E_int = Rest + E_HB,int an den 22 N-Komplexen; 22 `-sp` mit Ladungsausgabe | "die Antwort des H-Brückenterms auf den Akzeptor trägt kein richtiges Signal": LOO mit konstantem E_HB ist besser als das Modell | LOO-MAD(Konstante) >= MAD(Modell) | Konstante 1,06, Modell 1,58 (n = 22): nicht widerlegt, Einzelheiten 2.2 |
| R5 | vorhandene Q37-Energien (`energies_A/B.json`), S66 je Dimer gegen die GMTKN55-Referenz (CCSD(T)/CBS); Identität der Dimere an den Strukturen geprüft | unabhängige Probe der N- und C-H-Befunde | Vorzeichen anders als in Q49 bzw. T47 | gleiches Vorzeichen, Einzelheiten 2.2, 2.5 |
| R6 | w = E(11) - E(10) - E(01) + E(00) aus den fertigen Schiedsrichter-Jobs (4 von 6 Dimeren vollständig) | gfnff überschätzt w, auch mit Gruppen | Schiedsrichter-w >= 6 kcal/mol (Kriterium aus NK 6) | w = +1,27 / +0,40 / +0,43 / +0,78 (Mittel 0,72 = 3,0 kJ/mol, n = 4, Zwischenstand): nicht widerlegt |

Einschränkung zu R2/R3: Akzeptanzregeln der Geometrien, späte Entscheidungen und der Bericht sind Sache der Kampagnen; ich habe nur gerechnet,
was deren Skripte rechnen. Die Zahlen können sich ändern, wenn dort ein Komplex verworfen wird.

## 2. Gemeinsame Ursachen

### 2.1 U1: Es gibt keinen lokalisierten ganzzahligen Ladungsträger

GFN-FF löst die EEQ mit einer Summenbedingung je Fragment (RO Zeile "EEQ charges"). Wo die Nettoladung sitzt, entscheidet eine Regel; wie sie sich
im Fragment verteilt, entscheidet der Ausgleich. Daraus folgen fünf Befunde, die bisher getrennt geführt werden:

| Befund | Zahl (n, Referenz, Quelle) | wie er aus U1 folgt |
|---|---|---|
| Freies Cl- bekommt +1,00 | 4 von 4 freie Cl in Hold-out C, max abs(q+1) = 2,0 (NQ2 Tabelle 4); R1: 2 von 2 | `ensemble` verteilt nur die Nettoladung (+2) mit einem Vorzeichen und wählt nach Elektronenzahl-Parität (FCM Regel 1): Cl+ (16 e, gerade) schlägt Cl0 (ungerade). Die richtige Verteilung (Kette +4, 2 x Cl -1) wird nicht aufgezählt |
| Protonierte Seitenkette -0,20 statt +0,81 (Cluster, n = 10); über ganz Hold-out C 0,396 statt 0,854 (n = 100 in 14 Ketten, davon 2 Cluster; GFN2 ist die Referenz, selbst ein Modell) | NQ2 Abschnitt 5 und Tabelle 4 | erstens die falsche Platzierung (Cluster), zweitens der Ausgleich über das ganze Fragment (Ketten) |
| Kopplung w benachbarter Protonierungen +29,6 (123,7) statt +0,8 (GFN2, SD 1,25) bzw. +0,4 bis +1,3 (r2SCAN-3c/CPCM, n = 4, R6) | NK Abschnitt 1, n = 6 Dimere eingefroren | w ist hier die Krümmung der Fragmentenergie in der Gesamtladung, keine Paarwechselwirkung: w ist abstandsunabhängig (29,3 bis 30,5 bei r_NN 6,8 bis 11,0 A, `nachtrag1.out`; Trimer nächster Nachbar +21,2, übernächster +21,8, NK Abschnitt 4) und sinkt mit der Fragmentgröße (Dimer 27,2, Trimer 21,2, adiabatisch) |
| Protonenaffinität: Elementkonstante schlägt das Modell | MAD 9,77 (40,9) gegen 20,12 (84,2), n = 38 Anionen, DLPNO (Q31); Coulomb-Zeile streut 1,55-mal, Bindungszeile 1,59-mal so stark wie die Referenz, n = 54 (Q29 Abschnitt 4) | das Modell verteilt die Überschussladung zu bereitwillig (GF Punkt 3: Referenz NH2- -> (CH3)2N- 7, Modell 121, n = 3) |
| Ladungszustand leckt in die Bindungsenergie | Bindungszeile trägt +11,8 [11,3; 12,2] von w, mit Gruppen +3,4 (NK Nachtrag 1, n = 6) | Topologieladungen (Phase 1, dieselbe Summenbedingung) gehen in die Bindungsparameter; dasselbe wie die Bindungszeile der PA (Q29) und GB Vorschlag M1 |

Dazu gehören die schon bekannten Fälle "Ionenpaar im neutralen System sind zwei neutrale Fragmente" (GB 2.6, GE 3.4: IL16 71,07 -> 17,44 mit
Ionenpaar-Gruppen, n = 16), die Atom-1-Regel der Referenz (Known Issue #31) und CHB6 (Delokalisierung auf das Metallkation, RO Zeile `charge_groups`).

- **Belegt:** Platzierung (R1, n = 1 Cluster, plus 4 von 4 in NQ2); Abstandsunabhängigkeit von w (n = 6 Dimere, 6 Trimere); w gegen zwei Schiedsrichter
  (GFN2 n = 6; r2SCAN-3c/CPCM n = 4, Zwischenstand).
- **Vermutung:** dass die Rest-Überschätzung mit Gruppen (+7,5) aus der Solvatationskompensation kommt. Die Zeilen Coulomb (+79,9 bzw. +56,9) und
  Solvatation (-63,1 bzw. -52,9) sind keine Paarterme: die Coulomb-Zeile enthält die Selbstenergie, und die Ladungen stellen sich im Reaktionsfeld neu
  ein (ALPB sitzt in der EEQ-Matrix, `eeq_solver.cpp:6398-6406`, docs/SOLVATION.md Zeile 23). Ob ALPB oder die EEQ die +7,5 trägt, ist nicht getrennt.
- **Vermutung:** `hb_qassist` (wirkt erst ab Akzeptorladung jenseits 0,60, RO) kann an einem Cl mit +1 nicht greifen; die Halogenid-Hydratation in
  geladenen Clustern wäre dann auch unter b2 falsch. Nicht gemessen.
- **Billigste entscheidende Messung:** zu Platzierung keine mehr nötig. Zu "ALPB oder EEQ": w in der Gasphase mit Gruppen ist schon gemessen und
  zeigt das Gegenstück (+17,1 statt +44,5, n = 6, NK Abschnitt 4): Gruppen unterkoppeln im Vakuum und überkoppeln in Wasser. Das spricht für die
  Ladungsverteilung in der Gruppe (zu polarisierbar), nicht für ALPB allein; eine Zerlegung mit festgehaltenen Ladungen gibt die CLI nicht her.

### 2.2 U2: Die Antwort des H-Brückenterms auf den Akzeptor trägt kein richtiges Signal

Die bisherige Lesart war "die Basizität von N (1,68 gegen O 0,67) ist zu groß" (T46), dann "nur bestimmte N-Typen" (Q49), dann "Valenzzustand" (LV, L3).
Die Vorabauswertung Q54 (R3, n = 22 N-Komplexe, DLPNO-CCSD(T)/aug-cc-pVTZ mit CP) trägt keine dieser Lesarten:

- Fehler e = Modell - DLPNO je Klasse (gfnff; b2 gleich bis 0,02): nh3 -2,88 (n = 1); prim -0,98 +- 0,13 (3); sec -0,16 +- 1,11 (3); tert -0,27 +- 0,27 (3);
  arom -0,30 +- 2,31 (5); conj -3,22 +- 1,17 (3); nitrile -1,48 +- 0,23 (2); imine -1,08 +- 2,40 (2). Alle 22: -1,06 +- 1,65.
- Registrierte Regel (2): eta^2 0,434 (Nullmittel 0,333, Permutation p 0,23), LOO-MAD Klasse 1,41 gegen global 1,40 (Verhältnis 1,01): **nicht erfüllt**.
  Regel (3): Skala je Klasse verschlechtert die Testhälfte von 1,62 auf 2,25 (+39 %, n = 8): **nicht erfüllt**.
- Die Klasse "aromatischer Ring-N" zerfällt: Pyridin -2,95 und 2-Methylpyridin -2,65 überbunden, Imidazol +1,56, Pyrimidin +0,79, Pyridazin +1,73 unterbunden.
  Ebenso die Imine: Methylenimin +0,62, N-Methylmethylenimin -2,78. Der H-Brückenterm selbst springt dort um den Faktor 2: E_HB,int -7,08 / -6,79 gegen
  -3,56 / -3,12 / -2,78 und -3,06 gegen -6,71, bei fast gleicher EEQ-Ladung des N (-0,18 bis -0,35; r(E_HB, q_N) = 0,37, n = 22, R4).
- R4 (nachträglich): Über die 22 Komplexe streut die Referenz mit SD 1,21, der H-Brückenterm mit SD 1,41, der Rest (E_int - E_HB,int) nur mit 0,29.
  r(E_HB, DLPNO) = 0,33; r(Fehler, E_HB) = 0,67. Leave-one-out: Modell 1,58 (6,6); Modell plus konstante Verschiebung 1,40; **konstantes E_HB (-4,12) für
  jeden N-Akzeptor 1,06 (4,4)**; gar kein Modell (konstantes E_int) 1,01. Ein einzelner Faktor auf E_HB: 1,31.
- Unabhängige Probe R5 (S66, CCSD(T)/CBS, vorhandene Q37-Energien, gfnff; b2 gleich bis 0,13): Wasser-Pyridin +2,58 und Methanol-Pyridin +1,81 zu stark
  gebunden (n = 2), Wasser-Methylamin +1,71 und +0,33 (zwei Geometrien derselben Brücke). Q49 hatte Pyridin 2,95, Methylamin 0,97: gleiches Bild.

Das ist dieselbe Struktur wie bei der Protonenaffinität (Q31): die Größe schwankt in der Referenz wenig, das Modell antwortet stark und fast
unkorreliert, eine Konstante gewinnt. Für Cl als Akzeptor gilt Ähnliches (2.4). Die überbundenen Fälle sind nicht "N", sondern die Fälle, in denen der
Term rund -6,2 bis -7,1 liefert, während die wahre Bindung schwächer ist (Anilin -4,79, NH3 -6,13); die Alkylamine binden in der Referenz am stärksten
(-7,0 bis -8,1) und werden vom gleichen Term zufällig getroffen.

- **Belegt:** Tabelle und Regeln (n = 22, ein Geometrietyp, ein Wasser, Vorabauswertung); S66-Gegenprobe (n = 4 Dimere).
- **Vermutung:** warum der Term zwischen Pyridin und Pyrimidin halbiert wird. Kandidaten: Fallzuordnung (Fall 4 "N mit zwei Nachbarn, virtuelles
  freies Elektronenpaar", RO Zeile H-bond), Ladungsskalierung über die Topologieladung statt der Geometrieladung, Out-of-line-Dämpfung. `-verbosity 3`
  gibt die Tripel nicht einzeln aus (an 4 Komplexen versucht).
- **Billigste entscheidende Messung:** Tripel-Energien mit `GFNFF::setRecordHBondEnergies` (docs/HBOND_ENERGIES.md) an den 22 Komplexen, je Tripel
  Fall, Basizität, Ladungsfaktor, Dämpfungen. Kriterium vorab: ein einzelner Faktor erklärt >= 70 % der Varianz von E_HB,int (n = 22). Trifft das zu,
  ist die Ursache eine benennbare Stelle im Kern; sonst ist die Akzeptorantwort als Ganzes der Fehler.

### 2.3 U3: Paarweise Additivität (Kooperativität, Sättigung) und was davon an der Grenzfläche ankommt

- Reine Wassercluster n = 2 bis 13 binden in gfnff 20 bis 25 % zu schwach (GFN2-Geometrien und -Referenz, n = 1 je Größe, T46); WATER27 neutral
  gegen CCSD(T): gfnff 12 bis 28 % zu schwach (MAD 13,4 = 56,0), b2 -14 % bis +5 % (MAD 2,3 = 9,7), n = 14, davon 10 im Fit von `hb_coop_term` (LV Abschnitt 0).
- Zugleich ist das Wasserdimer **zu stark** gebunden: -0,82 gegen DLPNO (Q49, n = 1), +1,14 in S66 (R5). Paar zu stark, Cluster zu schwach: das ist
  fehlende Kooperativität, kein zu schwacher Paarterm. T46 ("water-water HB term is not the problem") und TODO 20 ("dimer overbound") widersprechen sich
  nur scheinbar.
- Viel-Körper-Wasser am Rezeptor -31 gegen -39 (12 Wasser, n = 1, GFN2, T47) ist derselbe Befund am gelösten Molekül. Ob b2 ihn schließt, ist nicht
  gemessen (LV W5).
- Der Faktor je Gelöstem 0,16 bis 0,68 (5 Tropfen, n = 1 je Gelöstem, GFN2, HY) ist keine eigene Ursache. Er setzt sich zusammen aus: Überbindung
  bestimmter N-Akzeptoren (am Rezeptor tragen 9 Tripel O-H...N -40 von -48,6, T46), der Geometrie (bei GFN2-relaxierter Geometrie -99,2 gegen -100,1,
  bei der FF-MD-Geometrie -70,4 gegen -30,1, n = 1) und dem Referenzfehler (2.5). "Fehlende Sättigung" (T45, Empfehlung 1) ist Vermutung, nicht gemessen.

### 2.4 U4: Die Abstoßungswand an H-Kontakten mit Cl setzt zu spät ein, und auf Cl liegt zusätzlich ein Anziehungsterm

Vorabauswertung Q53 (R2; 7 Systeme x 10 Geometrien, DLPNO mit CP, starre Scans):

- Regel M3 **bestätigt**: bei 2,0 A liegt gfnff 5,16 / 8,27 / 5,32 / 6,50 (21,6 bis 34,6 kJ/mol) unter DLPNO (CHCl3-H2O, CH3Cl-H2O, CH2Cl2-H2O, CHCl3-CHCl3;
  n = 4), bei 1,8 A 10,1 bis 14,6; b2 bei 2,0 A gleich, bei 1,8 A 6,0 bis 10,6 (E_over hebt dort zufällig an, wie LV schreibt). DLPNO selbst: +3,4 bis +6,7 bei 2,0 A.
- GFN2 ist an derselben Stelle ebenfalls zu anziehend: -1,3 bis -2,4 bei 2,0 A, -2,4 bis -4,4 bei 1,8 A (n = 4). Der Befund aus T44 war gegen GFN2
  gemessen und unterschätzt die Lücke eher. Bei 1,6 A ist gfnff 42 bis 67 zu abstoßend (Bindungswahrnehmung, kein Wechselwirkungswert).
- Regel M2 **nicht bestätigt**: Muldentiefe b2 minus DLPNO -1,60 (CHCl3-H2O), -1,50 (CH3Cl-H2O), +1,39 (CH2Cl2-H2O); Mittel -0,57 (n = 3). GFN2 liegt
  innerhalb 0,6. Achtung: die gfnff-Spalte von M2 (-4,3 / -6,5) ist ein Spline-Artefakt (Minimum bei 1,88 A zwischen dem Punkt +67 bei 1,6 A und 0,0
  bei 1,8 A); die Gitterwerte von gfnff sind ab 2,0 A gleich b2. Das sollte der Kampagnenbericht nicht als Muldentiefe führen.
- Jenseits 2,4 A ist der Überschuss etwa der H-Brücken- und Halogenbrückenterm auf Cl: CHCl3-H2O e = -1,61 bei E_HB,int -2,29; CH3Cl-H2O e = -0,96
  bei E_HB + E_XB = -0,85; CHCl3-Dimer e = -1,79 bei -1,10 (Optimum-Geometrien, n = 3).
- Ein einzelner Cl-Faktor (LV, Hebel L1) besteht sein zweites Kriterium nicht: mit f = 0,3 emuliert CHCl3-H2O +0,04, CH3Cl-H2O -1,40, CH2Cl2-H2O +1,72
  (b2, Muldentiefe, n = 3). Das erste Kriterium (DLPNO-Mulde über -2,5) ist erfüllt (-1,56).
- Die Kontrollen stimmen: HCl...OH2 -0,22, Wasserdimer -0,82 am Optimum (n = 1 je).

"Cl...H 0,3 bis 0,5 A zu nah" (T44), "CHCl3 zu kompakt" (T45/HY) und "O-H...Cl-Mulde zu tief" (LV) sind dieselbe Sache: späte Wand plus Anziehung
auf Cl. **Nicht dieselbe Sache** ist C-H...O (T47, 0,3 je Kontakt zu schwach): entgegengesetztes Vorzeichen, anderer Term (2.6).

### 2.5 U5: Die Referenzfrage

- GFN2 unterbindet O-H...N gleichmäßig: +1,55 +- 0,42 (6,5 +- 1,8 kJ/mol), n = 22, in jeder der 8 Klassen zwischen +0,76 und +1,93 (R3). Ein an GFN2
  angepasster Faktor erbt diese 1,5 je Kontakt. Praktischer Nebenbefund (Vermutung, da nur ein Wasser je Komplex): GFN2 plus eine Konstante je
  O-H...N-Kontakt wäre eine brauchbare billige Referenz für Grenzflächen-Frames.
- Für O-Akzeptoren ist GFN2 brauchbar (0,75, n = 4, Q49), für Cl jenseits 2,4 A ebenfalls (innerhalb 0,5, n = 4 Kurven, R2), an der Cl...H-Wand nicht.
- Für w streut GFN2 mit SD 1,25 (n = 6), r2SCAN-3c/CPCM über die 4 fertigen Dimere zwischen 0,40 und 1,27; das Punktladungs-Nullmodell N0/eps
  (0,39 bis 0,55 für dieselben 4) folgt dem Schiedsrichter in der Reihenfolge (NK `nachtrag1.out`, R6). Beide Schiedsrichter sind Kontinuumsmodelle.
- MP2 ohne CP (T47) und DLPNO mit CP stimmen im Vorzeichen überein (GFN2 an amino-N zu schwach); die MP2-Zahlen sind damit überholt, nicht widerlegt.

### 2.6 Was nicht unter U1 bis U4 fällt

- **C-H als Donor fehlt.** S66: Ethin-Wasser (C-H...O) -1,38, Pyridin-Ethin (C-H...N) -0,92, Pyridin-Pyridin (C-H...N) -0,59 zu schwach (n = 3, R5);
  CHCl3...NH3 -2,3 zu schwach an der Mulde (-2,86 gegen -5,19, n = 1, R2); CH4...H2O 0,3 zu schwach (MP2, n = 1, T47). Fünf Fälle, ein Vorzeichen. Die in LV
  genannte widerlegende Messung für W4 ("überbindet GFN-FF die C-H...O-Dimere von S66 schon?") ist damit gemacht: nein. GFN2 überbindet CHCl3...NH3 um 0,95.
- **Form der H-Brückenkurve** (langreichweitige Seite 1,4- bis 2,0-mal zu steil, n = 4, Q49 M5): kein Elementparameter.
- **Einbettung und Link-Atome** des Hybridverfahrens (LV W8, W9): Methodenfragen, keine Kraftfeldparameter.

## 3. Dieselbe Sache in verschiedener Kleidung

| Gruppe | Befunde, die zusammengehören | Ursache |
|---|---|---|
| a | Cl- auf +1 (NQ2); Ionenpaar im neutralen System neutral (GB, GE); Atom-1-Regel und H3O+-Indexabhängigkeit (FCM); `charge_groups auto` wirkungslos (NK) | U1, Platzierung |
| b | w = +29,6 (NK); Seitenkette 0,40 statt 0,85 (NQ2); PA-Antwort zu stark (Q29, Q31, GF); CHB6 | U1, Ausgleich über das Fragment |
| c | Bindungszeile in w (+11,8); Bindungszeile der PA (SD 17,1 gegen 10,8 der Referenz, Q29); V1a und GB M1 | U1, Topologieladungen in den Bindungsparametern |
| d | Faktor je Gelöstem 0,16 bis 0,68 (T45); N-Überbindung (T46, Q49); `Nconj` (INV7 A16) | U2 mal Zahl der betroffenen Akzeptoren, dazu Geometrie und U5 |
| e | Cl...H zu nah (T44); CHCl3 zu kompakt (T45); O-H...Cl zu tief (LV) | U4 |
| f | Wassercluster zu schwach (T46); Viel-Körper am Rezeptor (T47); Dimer zu stark (TODO 20, Q49) | U3 |
| g (nur Parallele) | N-Basizität je Umgebung (Q54) und N-Streuung der PA (SD 16,1, n = 10, Q31; INV7) | beide Male schlägt eine Konstante die Modellantwort; kein gemeinsamer Codepfad, keine Zahl verbindet sie |

## 4. Widersprüche zwischen den Berichten

1. T46: "ein Faktor N:0,5 passt auf sechs N-Typen (rms 0,48)" gegen Q49/Q54: Alkylamine sind nicht überbunden, Diazine und Imidazol unterbunden.
   Auflösung: die 0,48 messen die Nähe zu GFN2, und GFN2 liegt bei allen N um 1,5 daneben.
2. LV (L3 "Basizität je Valenzzustand") gegen R3: die registrierte Regel ist verfehlt, die Klasse arom zerfällt. Nur conj ist einheitlich (-3,22 +- 1,17,
   n = 3), und gerade conj ist laut PREREG Q54 "gruppenartig" (braucht den Pi-Status des Nachbarn).
3. LV (L1 "ein Cl-Faktor") gegen R2: zweites Kriterium verfehlt (2.4).
4. NK: "die Einheitsgruppe ist besser, nicht gut" gilt nur in Wasser; in der Gasphase ist sie schlechter als keine Gruppe (+17,1 gegen +46,9, Soll +44,5).
5. NQ2 schreibt den Cl-Befund "gfnff ohne Ladungsgruppen" zu. Genauer (R1): es ist die Standardregel `ensemble` (seit 24.9.2026 Standard in gfnff und
   revgfnff); die Referenzregel gibt Cl 0,00. Der Satz in FCM "A closed-shell ion next to closed-shell neutrals always wins" gilt nicht, sobald
   Gegenionen des anderen Vorzeichens im System sind.
6. HY: "bei GFN2-relaxierter Geometrie stimmt Rezeptor + 12 H2O überein (-99,2 gegen -100,1)". Wenn GFN2 jede O-H...N-Brücke um 1,5 unterbindet (U5)
   und GFN-FF die Viel-Körper-Bindung um 8 unterschätzt (T47), ist diese Übereinstimmung eine Kompensation und kein Beleg für richtige Einzelterme (Vermutung, n = 1).
7. LV: "L1 und L3 haben im neuen Kraftfeld kein Gegenstück" (dort kein H-Brückenterm, NSY) gegen T47: "ein neues Kraftfeld braucht eine
   umgebungsabhängige Akzeptorstärke". R4 stützt keine der beiden Formulierungen: die Referenz verlangt wenig Umgebungsabhängigkeit (SD 1,21), aber eine richtige.

## 5. Hebel-Kopplung

**Hebel, die mehrere Befunde zugleich treffen**

| Hebel | trifft | Ort | Bemerkung |
|---|---|---|---|
| H1 Platzierung mit Gegenionen: einatomige geschlossenschalige Ionen (Halogenid -1, Alkali +1) als eigene Kandidaten, Verteilungen mit beiden Vorzeichen | Gruppe a; öffnet `hb_qassist` und `ion_q2_k` für Halogenide in geladenen Systemen; richtige Seitenkettenladung im Cluster | gfnff und revgfnff (`gfnff_frag_charge.cpp`) | Atom-Regel (Element x Koordination 0 x Ladungszustand), kein Regelbruch |
| H2 Formalladung als eigene Größe (Zählung) plus begrenzte Polarisation | Gruppen a, b, c zusammen | neues Kraftfeld (NSY: N+ 0,96 bis 0,98 aus der Zählung, n = 4; Split-Charges 0,77 statt 0,85, n = 100, NQ2) | in revgfnff sind die Entsprechungen (SQE, EEQ-Richtungen, Dämpfung der PA) nach Vorab-Registrierung gescheitert (RO, Q29, Q31) |
| H3 Cl-H-Wand als Elementpaar-Term, an DLPNO angepasst | Gruppe e, kurze Kontakte in der MD | revgfnff opt-in, auch gfnff | braucht topologischen Ausschluss (1,3-Paare Cl-C-H bei 2,35 A, LV) und Verträglichkeit mit dem reaktiven Modus |
| H4 Akzeptorantwort des H-Brückenterms flacher machen (statt Basizität skalieren) | Gruppe d, vermutlich Cl-Akzeptor | erst Messung (2.2), dann entscheiden | Emulation: N-Satz 1,58 -> 1,06 (n = 22, in-sample, LOO) |
| H5 Viel-Körper-Term (`hb_coop_term`) | Gruppe f | revgfnff, vorhanden | nur an Wasser angepasst |

**Hebel, die sich im Weg stehen**

1. H5 gegen Gruppe d: `hb_coop_term` gewichtet mit der Basizität des Akzeptors, bei 1 gekappt (LV, `ff_workspace_gfnff.cpp:5519`). N-Akzeptoren bekommen
   also volle Wasser-Kooperativität und werden in Ketten zusätzlich überbunden (LV B12, Energie nicht gemessen). Mehr Kooperativität für Wasser
   verschärft die Überbindung des Gelösten.
2. Paarstärke gegen Kooperativität: das Dimer ist um rund 1 zu stark, die Cluster zu schwach. `hb_coop_term` wurde auf dem zu starken Paar angepasst;
   jede Änderung am Paarkern (H4) verlangt eine Neuanpassung, und 10 der 14 Prüfcluster waren im Fit.
3. H3 gegen den reaktiven Modus: `pair_repulsion` ist mit `topology_mode react` verweigert (RO), und eine Wand bei 1,8 bis 2,0 A liegt im Fenster von
   Protonentransfer und HCl-Abspaltung; b2 legt dort schon E_over auf (+0,5 bis +5, LV).
4. Ladungsgruppen je Monomer gegen die Designregel (Fragmentklasse) und gegen die Gasphase (Widerspruch 4).
5. H1 gegen Fehlerkompensation: der letzte Schritt zu richtigerer Platzierung hat BH76RC von 43,67 auf 49,07 verschlechtert, weil die falsche
   Platzierung die unphysikalische Ionenenergetik teilweise aufhob (FCM). Richtige Ladungen legen U1 (Ausgleich) frei.
6. Cl-Basizität senken (L1) gegen CH2Cl2: dort ist die Mulde schon 1,4 zu flach (C-H-Donor fehlt, 2.6).

## 6. Was revgfnff leisten kann, was Regelbruch braucht, was ins neue Kraftfeld gehört

| Thema | in revgfnff innerhalb der Regeln | Erwartung unten / oben | Regelbruch nötig? | neues Kraftfeld |
|---|---|---|---|---|
| Platzierung Gegenionen (H1) | ja | unten: neutrale und einfach geladene Systeme ohne Gegenion bitgleich, Energiegewinn unbelegt / oben: Cl- = -1 in allen Clustern (heute 0 von 4 freien Cl richtig, NQ2; darunter die 2 aus R1) | nein | dort durch die Zählung erledigt |
| Cl-H-Wand (H3) | ja, Elementpaar | 0 auf Gasphasensätzen / e(2,0 A) -5,2 bis -8,3 -> +-1,5 (n = 4, in-sample); kürzester Cl...H 1,84 -> 2,38 A in der MD (n = 1 Start, GFN2-Fit, HY) | nein | eine Repulsion für alle Paare (NSY) deckt es nur, wenn sie an solchen Kurven geprüft wird |
| N-Akzeptoren | nur nach der Messung aus 2.2 | 0 / N-Satz MAD 1,58 -> etwa 1,0 (Emulation, n = 22) | ja, falls nur conj hilft: Schlüssel auf den Pi-Status des Nachbarn; Beleg wären 3 von 3 conj bei -3,2, zu dünn | Akzeptorstärke an DLPNO (26 Komplexe aus Q49/Q54, 70 Punkte aus Q53), nicht an GFN2 |
| Cl als Akzeptor | ein Faktor nicht (2.4) | - | - | wie oben |
| Wasser Viel-Körper | vorhanden (H5); Messung an der Grenzfläche fehlt | 0 / schließt die 8 am Rezeptor (n = 1) | nein | Polarisationsstufe |
| Kopplung w, Lokalisierung, PA | nein: revgfnff b2 = gfnff bis 0,06 in w (NK); alle Linien geschlossen | - | Fragmentgrößen als Eingang (GA 7.2) würden es erlauben, getragen hat es nicht | Kernaufgabe: Formalladung plus abgeschirmtes Coulomb; N0/eps liegt innerhalb 0,8 des Schiedsrichters (n = 4, Zwischenstand) |
| C-H-Donor | nein (global, S66 ist Wächter mit Regel +0,05) | - | - | Elektrostatik und Polarisation; 5 Fälle als Testdaten |
| Kurvenform H-Brücke | nein | - | - | ja |

Zur Designregel: Keiner der empfohlenen Bauten verlangt eine Lockerung. Ein Beleg für eine Gruppentabelle liegt nicht vor; die Daten zu N sprechen
im Gegenteil dafür, dass feinere Klassen außerhalb der Stichprobe schaden (Testhälfte +39 %).

## 7. Fahrplan

| Nr | Schritt | Aufwand | Risiko | Vorab-Kriterium |
|---|---|---|---|---|
| 1 | Q53 und Q54 regulär abschließen (Bericht der Kampagne; R2/R3 dieses Textes gegenprüfen; M2 ohne den Spline-Artefakt); die 26 + 7 Systeme als feste Grenzflächen-Achse ablegen | 1 Sonnet-Sitzung, keine Rechnung | niedrig | Zahlen stimmen mit R2/R3 auf 0,05 überein, sonst Ursache benennen. Danach gelten L1 (ein Cl-Faktor) und L3 (Valenzzustandstabelle) als geschlossen |
| 2 | Tripel-Zerlegung des H-Brückenterms an den 22 N-Komplexen und den 3 O-H...Cl-Systemen (2.2) | 1 Opus-Sitzung, kleines Testprogramm gegen die vorhandene API, kein src | niedrig | ein Faktor erklärt >= 70 % der Varianz von E_HB,int; dann H4 als gezielter Opt-in mit Prüfung auf S66, AHB21, WATER27 (Regel A). Sonst: N-Akzeptoren für revgfnff schließen |
| 3 | H1 bauen (gfnff und revgfnff), CPU; GPU als gezählter Rückfall | 1 Opus-Sitzung | mittel (Widerspruch 5 in Abschnitt 5) | vorab: Cl- = -1,00 +- 0,01 in den 2 C-Clustern und den B-Clustern aus NQ2; protonierte Seitenkette im Cluster > +0,5 (GFN2 +0,81); GMTKN55/MOR41/S30L-CI: jede Struktur ohne einatomiges Gegenion bitgleich; die bewegten Strukturen einzeln gelistet |
| 4 | Schiedsrichter der Kopplung fertigstellen (2 Dimere fehlen), dann für PDMAEMA entscheiden: Protonierungsenergien nicht aus gfnff/revgfnff, sondern aus Formalladung plus abgeschirmtem Coulomb im neuen Kraftfeld; Trimer eingefroren für den Dreierterm | läuft; Auswertung Minuten; Trimer einige Kernstunden (Betreiberentscheidung) | niedrig | gfnff-Urteil gilt als bestätigt, wenn alle 6 Schiedsrichter-w unter 6 liegen (4 von 4 bisher unter 1,3); N0/eps gegen Proxy erst trennbar, wenn die Schiedsrichter-SD unter 0,5 liegt |
| 5 | H3: Cl-H-Wand an die 4 DLPNO-Kurven (1,8 bis 2,4 A), Hold-out 2 bis 3 neue Kurven (zum Beispiel CH4...ClCH3, C6H6...ClCHCl2; etwa 10 Kernstunden DLPNO, Betreiberentscheidung) | 1 Opus-Sitzung + ORCA | mittel (reaktiver Modus, 1,3-Paare) | Hold-out e(2,0 A) innerhalb +-1,5 und e(>= 2,6 A) unverändert auf 0,2; HAL59 und S66 unter Regel A; MD: Paare unter 2,48 A wie mit dem GFN2-Fit (51 -> 3, n = 1) |

Messungen ohne Bau, die mitlaufen können: b2 auf den Rezeptor-Frames (LV Q52, braucht die Frames der Hybrid-Maschine); B12 (N-Akzeptor in einer Wasserkette mit b2).

**Was man nicht tun sollte**

- Keinen an GFN2 angepassten Faktor (`N:0.5`, `Nconj:0.15`, `hb_scale_cross`, `Cl-H:56350:4.3`) in ein Preset übernehmen.
- Keinen elementweiten N-Faktor: `N:0.5` macht die Alkylamine 1,9 bis 2,9 zu schwach (Q49 M4, n = 3).
- Keine Valenzzustandstabelle für N nach den Q54-Klassen und keinen einzelnen Cl-Faktor.
- Ladungsgruppen je Monomer nicht als Heilmittel behandeln; sie bleiben ein Werkzeug für die Platzierung in einzelnen Systemen.
- Kein Konstant-pH-Verfahren auf gfnff- oder revgfnff-Energien (so auch NK, Entscheidung 3).
- Keine weitere EEQ-Parameterrichtung, kein SQE, keine Dämpfung der PA in revgfnff (GA 6, GE 5, Q31).
- `hb_coop_term` nicht verstärken, bevor B12 gemessen ist.
- Muldentiefen aus Splines über einen Punkt mit Bindungswahrnehmung (1,6 A) nicht als Befund führen.

## 8. Die drei größten Unsicherheiten

1. **Vorabauswertung.** R2 und R3 sind nicht die Berichte der Kampagnen. Ich habe die Geometrie-Akzeptanz der 16 neuen Q54-Komplexe nicht geprüft
   (ein eigener Versuch dazu war fehlerhaft und ist verworfen); die Ursache des Faktors 2 im H-Brückenterm zwischen ähnlichen sp2-N ist nicht gefunden.
   Die Emulation "konstantes E_HB" (1,06) ist nachträglich und in-sample gewählt, n = 22, ein Wasser, eine Geometrie je Komplex.
2. **Vom Dimer zur Grenzfläche.** Alle Aussagen über Tropfen und Rezeptor haben n = 1 je System gegen GFN2 (T44 bis T47, HY). Ob richtige Dimere den
   Fehler von +40 an der FF-MD-Geometrie beheben, ist nicht gemessen; ein Teil ist Viel-Körper-Effekt und Sampling. Eine Grenzflächen-Achse mit
   korrelierter Referenz an Frames fehlt.
3. **Ladungsseite in echtem Wasser.** Beide Schiedsrichter für w sind Kontinuumsmodelle; explizit liegt nur n = 2 bis 3 vor (ohne Ion +43,5, mit Cl- +4,2,
   NK). Ob H1 die Energien verbessert oder nur die Ladungen, ist offen; die PDMAEMA-Tropfenläufe nutzen nach INV7 eine Gruppendatei für die
   protonierten Einheiten (ob sie die Gegenionen einschließt, habe ich nicht geprüft); jede Rechnung ohne Gruppendatei ist vom Cl-Befund betroffen.

## 9. Nicht geprüft

- pprcht/xtb für die Cl- und N-Kontakte (INV7 C8), GPU-Verhalten jedes Hebels, periodische Systeme, andere Halogene als Cl, andere Donoren als Wasser an N.
- Die Vault-Rohdaten zu T46/T47; `docs/EEQ_SOLVER_CONTROL.md` und Q48 wurden gelesen, tragen aber zur Ursachenfrage nichts bei (der dünne Löser ändert
  Geschwindigkeit, nicht Ladungen: dünn = dicht auf 7e-12 Eh, n = 996, Q48).
- Ob `-dump_atomic_charges` in R1/R4 die geblendeten oder die Master-Ladungen schreibt (die CLI meldet den Schalter als unbekannt, schreibt die Datei
  aber; Summen stimmen, 1 Variante im Plan).
- Die Entwurfsstudien A, B, C und Stufe 0 des neuen Kraftfelds wurden nur in den Teilen zu Ladung, H-Brücke und Kopplung gelesen.
