# Gutachten B: Weiterentwicklungspotential von revgfnff als allgemeines reaktives Kraftfeld (13.12.2026)

KI-erzeugt (Claude Fable 5.2, Gutachter B), nicht von einem Menschen geprüft. Unabhängig von Gutachter A erstellt; dessen
Dateien wurden nicht gelesen. Stand des Repositoriums: Zweig `revgfnff`, HEAD `d91cc585`. Keine Quelltextänderung, kein ORCA,
keine MD, kein curcuma-Lauf. Neu sind nur drei auswertende Python-Läufe auf vorhandenen JSON-Dateien (Abschnitt 3).
Einheiten: kcal/mol, kJ/mol in Klammern. Jede Zahl trägt n und Quelle. "Vermutung" heißt: nicht gemessen.

Auftrag des Betreibers: auf der Datenbasis das Weiterentwicklungspotential analysieren; Ziel ist ein generelles Kraftfeld mit
Reaktivität, wenigen Parametern, guten Funktionen oder Linearkombinationen, nur atomweisen Parametern und Gruppenschaltern
wie bei der EEQ in GFN-FF; Grenzen dürfen überschritten und begründet werden.

## 0. Kurzbriefing

**Empfehlung.** Die Ladungszustandsenergie sollte nicht weiter über Ladungen, Elektronegativitäten oder Offsets repariert
werden. Der Fehler ist eine falsche *Antwort* des Modells auf Substituenten: sie ist rund doppelt so groß wie in der Referenz
und bei Anionen kaum mit ihr korreliert. Ein Modell ganz ohne Substituentenantwort (Protonenaffinität = Elementkonstante)
sagt die 89 vorhandenen Anionen besser vorher als b2: 12,9 gegen 22,8 kcal/mol (54 gegen 95 kJ/mol), n = 85, eigene Auswertung,
Abschnitt 3. Daraus folgen drei Schritte:

1. **Bindungsparameter vom Elternzustand erben** (Abschnitt 4, M1). Die Bindungen eines (de)protonierten Atoms behalten die
   Kraftkonstante, die sie im protonierten Molekül haben. V1a ist der Sonderfall für N und P über die Hybridisierung; die
   allgemeine Form erfasst auch O und C. Kein neuer Zahlenparameter. Rechnerische Erwartung bei Anionen: 28,5 -> 19,7 kcal/mol
   (119 -> 82 kJ/mol), n = 31, in sample, aus der vorhandenen Zerlegung F1.19.
2. **Dämpfung der Überschussladungs-Antwort für Kationen prüfen** (M2), zuerst ohne Code an PA26 und an einem neuen
   Kationen-Hold-out. Eine einzige globale Zahl (0,3 bis 0,5) senkt den Kationenfehler im Leave-one-out von 24,6 auf
   8,8 kcal/mol (103 -> 37 kJ/mol), n = 29. Ein Hold-out dafür gibt es noch nicht.
3. **Barrieren erst danach**, und zwar über die symmetrischen Eigenbarrieren (M3): ein Parameter je Element im
   Überkoordinationsterm, der bis heute ein Platzhalter ist (0,3 für alle Elemente). Der Vorwärtsfehler der SN2-Barrieren
   besteht zu etwa 19 von 23 kcal/mol aus dem Reaktandenfehler, also aus Schritt 1 und 2.

**Größte Unsicherheit.** Die Auswertung in Abschnitt 3 ist nachträglich, von mir gewählt und nicht vorregistriert. Dass b2
schlechter ist als "keine Antwort", ist für die Anionen an 54 Spezies geprüft, die bei der Wahl der Konstanten nicht benutzt
wurden. Die Zuordnung zum Bindungsterm (19,7) ist dagegen nur in sample gerechnet (n = 31), und für die Kationen (n = 29)
gibt es gar keinen Hold-out. Offen ist auch, ob die Regel in der react-MD besteht: V1a, ihr Sonderfall, verfehlt dort die
bisherigen Modellkriterien, während die Referenz die weichere Mulde nicht als Fehler zeigt (Q26, n = 6).

**Begriffe.** PA (Protonenaffinität): hier E(HA) - E(A-) für Anionen und E(B) - E(BH+) für Kationen, elektronisch.
LOO (leave-one-out): jede Spezies wird aus den übrigen vorhergesagt. Hold-out: Daten, die bei der Anpassung nicht benutzt
wurden. MAD: mittlerer Betrag des Fehlers. b2: die heutige Voreinstellung von `-method revgfnff`. V1a: Opt-in, das ein
anionisches N oder P als sp3 behandelt. EEQ: Ladungsmodell von GFN-FF. CSR: fester Energie-Offset je geladenem Element.
DLPNO: DLPNO-CCSD(T), die Referenz. TS: Übergangszustand. I: mittlerer Fehler von Hin- und Rückbarriere eines TS.

## 1. Datenbasis und Prüfung der vorgegebenen Fakten

Vollständig gelesen: REACTIVITY_WP (alle Abschnitte), RULES_OVERVIEW (Abschnitte 1-3.1), COUPLING_MAP, Q2A (Kopf, F1.2,
F1.2b, F1.4, F1.5, F1.10, F1.11, F1.17-F1.25, Limits), Q15, Q16, Q17, Q18, Q20, Q22, Q23, Q25, Q26, Q27, Q28.
In Auszügen gelesen (Kopf, Ergebnis, Empfehlung): Q13, Q14, Q19, Q21, Q24, F03_SIEVE, ML_B (Abschnitte 1, 2.1), ESP-Gutachten
(Abschnitt 1, Rangfolge), NEIGHBOUR_EFFECT (Abschnitt 4), CONFSEARCH_POTENTIAL_REVIEW (0, B, E), Q2B_EVB_STAGE2 (Marcus-Nulltest),
REACTANT_ERROR_DECOMPOSITION (Ergebnisse 1-4), TODO.md (revgfnff-Zeilen). Q4 bis Q12, F1.6-F1.9, F1.12-F1.16 kenne ich nur aus
den Ergebniszeilen der Tabelle in REACTIVITY_WP 2a. Nicht gelesen: STAGE1-3A, ROADMAP, ML_A (nur Gliederung), der Vault.

| vorgegebene Aussage | an der Quelle | Befund |
|---|---|---|
| alle Ladungs-, ESP-, SQE-, EEQ-Refit-, Dipol-, EEQ-BC-, Valenzausgleichs-Routen scheitern im LOO | F1.2b, F1.5, F1.10-F1.14, F1.16, F1.18 (Q2A; WP 2a) | trifft zu. Zwei Routen tragen aber: n_heavy-Konstanten (Hold-out 2, Verhältnis 0,779, n = 20, F1.17 A) und V1a (Hold-out 3, 0,702, n = 20, F1.24) |
| Modell-PA spreizt 1,8- bis 2,4-mal stärker als DLPNO | F1.10 A0; aus `f14_species_table.json` nachgerechnet | 1,80 (Anionen, n = 31) und 2,36 (Kationen, n = 29): trifft zu |
| V1a: PA 0,702 (n = 20), aber weichere Mulde | `f124_holdout3_eval.json`: 0,7021, MAD 18,00 -> 12,64; Q25: Krümmung B/A 0,78 (n = 10 Frames) | trifft zu |
| "b2 Gauß-Kern 0,82 am Modellminimum bzw. 0,68 der r2SCAN-3c-Kraftkonstante" | Q22; aus `q22_results.json` nachgerechnet: 0,678 und 0,824 (n = 14) | **ungenau**: 0,68 und 0,82 sind die Kraftkonstante des *ganzen* Modells. Der Gauß-Kern allein hat 0,51 der DLPNO-Krümmung (Q18, Q20, n = 14). Plain `gfnff` hat 0,70 und 0,83 (n = 14): die Weichheit ist geerbt, kein revgfnff-Fehler |
| Morse-Schwanz lässt zu früh nach | Q16 Abschnitt 1: Tiefenanteil bei u = 0,40 0,29 gegen 0,45 (CH3NH2, n = 1 Bindung), Formwechsel stellt 6,7-14,1 kcal/mol wieder her | trifft zu |
| skip_h in b2 seit Q23 | Q23, RULES_OVERVIEW Abschnitt 1 | trifft zu; 12 von 1402 Einzelpunkten ändern sich |
| Marcus-linear (I 4,3) schlägt EVB (9,5-14,4, n = 14) | Q2B_EVB_STAGE2 Marcus-Nulltest, Q27, Q28 | trifft zu, mit Einschränkung: Marcus benutzt die *Referenz*-Eigenbarrieren und ist für I eine Identität, unabhängig von der Reaktionsenergie. Es ist ein Nulltest, kein Modell |
| Sampling-Frage offen | WP 2a "Open between the reviews", F2.2 nicht gelaufen | trifft zu |

## 2. Belegte Engpässe

### 2.1 Ladungszustandsenergie (größter Einzelfehler)

- Reaktionsfehler der SN2-Hold-out-Reaktionen 69,1 (289), mit CSR T3 40,1 (168), n = 14, effektiv 6 Gruppenwerte (Q2A, Hold-out-Tabelle).
  Der Fehler der getrennten Reaktanden ist der Protonenaustausch-Anteil: P 58,8 gegen neutral N 10,8, n = 18 (REACTANT_ERROR_DECOMPOSITION, Ergebnis 1).
- Innerhalb eines Elements ist der PA-Fehler keine Konstante: Spannweite C 79,4, N 76,6, O 43,0, P 29,8, S 15,0 (n = 5 Elemente, F1.2). CSR vergrößert sie.
- Träger im Modell: Coulomb (Spannweite 66-104 je Anionenelement) und Bindungsterm (26-71; r mit dem Fehler +0,73 bis +0,93 für C, N, P), n = 5-7 je Element (F1.10 A').
- Mechanismus im Bindungsterm: nach der Deprotonierung stuft die Nachbarzahl-Regel das Atom eine Hybridisierung tiefer ein,
  die Bindungsstärke aller Trägerbindungen steigt (24 von 35 Anionen, F1.19). V1a nimmt das für N und P zurück.
- Fluor-Muster: 4 von 4 Residuen +36 bis +57, dazu CF3CH2O- +49 (n = 5, F1.17). Vorzeichen: das Modell-Anion ist zu stabil.
- Kationen: LOO-MAD 24,6 (103), Spreizung 2,36-fach, n = 29 (F1.5, F1.10 A0). Kein Kationen-Hold-out vorhanden.

### 2.2 Muldenform und Krümmung

- Altes b2 (bis 12.12.): Anstieg bis 1,25 Re nur 0,27-0,78 der DLPNO-Kurve an N-C, O-C, N-N; 2 von 14 Kurven im Band (Q15, Q18).
- Mit Schwanzanpassung (heute in b2 für Bindungen ohne H): 7 von 7 neutralen Kurven im Band im react-Modus, Median |ln| 0,106; statisch 5 von 7 (Q16, Q17).
- Offen bleiben: (a) X-H-Bindungen behalten die flache Form; es gibt **keine** DLPNO-Kurve einer X-H-Bindung (Q17 Abschnitt 3).
  (b) Jenseits 1,3 Re: altes b2 steigt bei 1,5 Re 1,72-fach zu hoch (Median, n = 14, Q22 Abschnitt 3); mit Schwanzanpassung nicht neu gemessen.
  (c) Krümmung am eigenen Minimum 0,82, Streckfrequenz 0,97 (n = 14, Q22): kein großer Hebel mehr.
- Verallgemeinertes Lennard-Jones und Zwei-Term-Mulde bringen nichts über Morse hinaus (Q18 B1: 1,233 gegen 0,245; Q20: 0,335 gegen 0,245; n = 14).

### 2.3 Barrieren und Übergangszustände

- Vorwärtsbarriere b2: MAD 24,5 (103), TS-Fehler I 28,2 (118), n = 20 (Q1/Q2A). Neues b2: I 27,76, Mittel +18,79, n = 20 (Q27): die TS liegen zu hoch.
- Keine CSR-Tabelle senkt I unter 22 (Q2A, Befund 4). EVB 9,5-14,4, Neuanpassung überangepasst (LOO 14,44 gegen 8,27 in sample, n = 14, Q28).
- Marcus-Nulltest: mit DLPNO-Eigenbarrieren I 4,3 (18), n = 14; mit curcuma-Reaktionsenergien Vorwärts-MAD 23,2 (b2 + CSR T3) oder 36,4 (b2).
  Der Reaktandenfehler kostet also etwa 19 kcal/mol (79 kJ/mol) Vorwärts-MAD (Q2B_EVB_STAGE2, Zeile 413).
- Am TS dominieren zwei diskrete Topologiestufen von 17 bis 96 kcal/mol; 0,05 A Geometrieunsicherheit verschiebt die Barriere um 24-96 (RWP3, RWP3b, n = 4 TS).

### 2.4 Topologieschnitte

- Statischer Schnitt bei 1,20 Re an P-C und S-C: Sprung 60-170 kcal/mol, von `gfnff` geerbt (Q15, n = 4 Kurven).
- Basisfragmentierung des react-Ensembles: +169,9 an der Pass-1-Schwelle, mit Blende 6,95 je 0,01 A (Q14, n = 1 Pfad).
- FD-Fehler 1,92e-4 Eh/A an gedehnter C-N-Bindung (TODO.md, n = 1 Frame); Verstoß gegen das FD-Gebot, Ursache offen.
- Glätten allein verteilt die Stufen nur um: TS-Fehler 10,96 -> 59,16 (n = 4, RWP3b). Die Stufe ist die Energiedifferenz zweier vollständiger Beschreibungen.

### 2.5 react-Dynamik und Plan-Wechsel

- NVE-Verlust -6,33 kcal/mol/ps an rückgängig gemachten X-H-Kontakten, mit zwei Opt-ins -1,13 bis -1,40 (n = 6, Q8-Q12).
- V1a: 550-670 Plan-Wechsel je Lauf gegen 0-1, r(N-C) über 1,7 A in 12 von 60 Läufen gegen 0 von 60 (Q24, n = 30 je Temperatur).
  Gegen DLPNO im Wassercluster ist V1a dabei nicht als Fehler gezeigt: Anstieg 0,92 der Referenz, B0 1,36 (n = 6 Cluster, Q26).
- Vermutung (nicht gemessen): ein Teil der Plan-Wechsel ist richtige Chemie. CH3NH- ist in Wasser eine sehr starke Base;
  korrigiert man die PA, muss es Protonen ziehen. F1.25 nennt die Protonenaufnahme "the GFN2 chemistry". Das Kriterium
  "höchstens 20 Plan-Wechsel" misst dann nicht die Güte.

### 2.6 EEQ-Randeffekte

- Phase-2-Pol bei kurzen H-Kontakten: 6 von 50 -> 0 von 50 Kollapse mit `eeq_phase2_reg` (WP Abschnitt 0).
- Freies Atom: Modellübergang X -> X- -0,66 bis -1,24 Eh gegen Referenz -0,05 bis -0,13 Eh (Q2A, Schritt 1). Das Modell-Ion ist um ein Vielfaches zu stabil; die Konstante je Element fängt das, nicht die Streuung.
- Ionenpaar mit Gesamtladung 0 sind zwei neutrale Fragmente; ladungsabhängige Regeln feuern dort nicht (F1.22).

### 2.7 Sampling

- GFN-FF als Rangfläche auf eigenen Pools: rho +0,20/+0,18 (n = 368/308), 0 von 368 innerhalb 20 kJ/mol (WP 2a; ein Molekül).
- Auf gfn2-Schnappschüssen ordnet die GFN-FF-*optimierte* Energie mit 0,49 (0,41-0,59, n = 5 Wiederholungen, ein Molekül, F03_SIEVE).
- Seed-Streuung 15-20 kJ/mol übersteigt jeden getesteten Schalter; die Entscheidungsmessung F2.2 fehlt. Für revgfnff gibt es keine eigene Sampling-Messung.

## 3. Eigene Auswertung: die Antwort des Modells ist das Problem, nicht ihr Fehlen

Nachträglich, nicht vorregistriert, nur vorhandene Zahlen. Skripte (Wegwerf, außerhalb des Repositoriums):
`/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/87c47f20-2a53-462d-8459-0a4904dd0de7/scratchpad/shrink.py`,
`/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/87c47f20-2a53-462d-8459-0a4904dd0de7/scratchpad/shrink_ho.py`,
`/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/87c47f20-2a53-462d-8459-0a4904dd0de7/scratchpad/termfreeze.py`.
Die Auswertung der F1.19-Anteile lief als Einzeiler ohne Datei (Formel im Text unten).
Kontrolle: die Skripte reproduzieren M0 28,46 (Anionen) und 24,58 (Kationen), Hold-out 1 32,71 und Hold-out 2 26,29 (S0_35) der Dokumente.

**Ansatz.** Vorhersage PA = c_Z + lambda (PA_Modell - Mittel_Z). lambda = 1 ist b2 mit Elementkonstante (M0 der Dokumente).
lambda = 0 heißt: PA ist je Element konstant, das Modell antwortet auf Substituenten gar nicht.

| Datensatz | n | lambda = 1 (b2) | lambda = 0 | lambda angepasst |
|---|---|---|---|---|
| 35 Trainingsanionen, LOO je Element | 31 | 28,46 (119,1) | 22,20 (92,9) | 18,42 (77,1), lambda im Fold bestimmt |
| 29 Kationen, LOO je Element | 29 | 24,58 (102,8) | 15,23 (63,7) | 8,77 (36,7), lambda im Fold bestimmt |
| Hold-outs 1-3 zusammen, Konstanten und lambda = 0,288 nur aus den 35 | 54 | 27,59 (115,4) | 16,15 (67,6) | 16,45 (68,8) |
| alle 89 Anionen, LOO je Element | 85 | 22,77 (95,3) | 12,92 (54,1) | 12,13 (50,8) bei 0,3 |
| Hold-out 3 allein, LOO innerhalb des Satzes | 20 | 17,04 (71,3); V1a 11,77 (49,2) | 3,81 (15,9) | - |

Einzelwerte der Hold-outs (lambda = 0,288 gegen 1): Hold-out 1 Verhältnis 0,469 [0,305; 0,792], Hold-out 2 0,602 [0,503; 0,739],
Hold-out 3 0,706 [0,583; 0,905] (gepaarter Bootstrap, 5000 Züge). Streuung je Element über 89 Anionen, Modell gegen DLPNO:
C 70,1 gegen 31,5 (n = 11), N 31,3 gegen 16,4 (27), O 29,1 gegen 15,8 (14), P 18,2 gegen 9,6 (22), S 21,4 gegen 13,3 (11).
Korrelation Modell gegen DLPNO innerhalb der Elemente: Anionen r = 0,52 (n = 31), Kationen r = 0,74 (n = 29).

**Lesart.**
- Bei den Anionen ist die Substituentenantwort von b2 schlechter als keine Antwort, in sample und an 54 nicht benutzten Spezies.
  Die Dämpfung bringt gegenüber "keine Antwort" nichts (16,45 gegen 16,15, n = 54): das Modellsignal ist dort kaum verwertbar.
- V1a "trägt" in Hold-out 3 (0,702), aber eine Elementkonstante träfe denselben Satz auf 3,8 kcal/mol. Die 20 Alkylamide und
  -phosphide haben in der Referenz fast gleiche PA; der Erfolg von V1a ist das Entfernen einer falschen Modellantwort.
- Bei den Kationen ist das Signal richtig, aber zu groß: eine globale Zahl halbiert bis drittelt den Fehler. Das ist ein Ein-Parameter-Befund ohne Hold-out.
- Untergrenze für jede Route, die nur Antwort entfernt: etwa 13 kcal/mol (54 kJ/mol) über 89 Anionen, 22 über die 31 des
  Trainingssatzes (dort tragen delokalisierte und Carbanionen). Darunter kommt nur, wer die echte Antwort modelliert.

**Welcher Term?** Aus der Termzerlegung F1.10 A' (`f110_esp_followup.json`, 64 Spezies): der Fehler wird neu berechnet, als ob ein
Term auf die (De)protonierung innerhalb des Elements nicht antwortete (Fehler minus dT_Term), dann LOO je Element. Kein Anpassungsparameter.

| eingefrorener Term | Anionen, n = 31 | Kationen, n = 29 |
|---|---|---|
| keiner (b2) | 28,46 | 24,58 |
| Bindung | **19,50** (81,6); N 30,9 -> 14,5, P 28,9 -> 18,5, C 47,9 -> 33,7, O 19,7 -> 16,9, S 10,0 -> 10,5 | 17,71 (74,1) |
| Coulomb | 30,23 | 19,86 |
| Bindung und Coulomb je zur Hälfte | 18,71 | **6,80** (28,5); N 14,0 -> 2,7, P 12,1 -> 2,5, S 23,8 -> 5,3, O 27,7 -> 12,3, C 42,6 -> 15,3 |
| alle Terme (= lambda 0) | 22,20 | 15,23 |

- Anionen: der Bindungsterm ist der Träger. Friert man nur ihn ein, ist das Ergebnis besser als ganz ohne Antwort; die Coulomb-Antwort
  enthält dort also echtes Signal und sollte bleiben. Das deckt sich mit F1.19 (k_b-Anteil LOO 0,722), Q15 (PA-Wirkung von V1a -29,0
  von -27,8 über den Bindungsterm, n = 20) und Q25 (Bindungsterm trägt 100 % der Erweichung, n = 10).
- Feiner, aus `f119_bondfactors.json` (35 Anionen, Zerlegung erster Ordnung von F1.19; Fehler minus dem jeweiligen Anteil, fester
  Koeffizient 1, LOO je Element, n = 31): nur der Kraftkonstanten-Anteil k_b der Trägerbindungen entfernt **19,71** (82,5; Verhältnis
  0,693; N 30,9 -> 19,3, O 19,7 -> 11,5, P 28,9 -> 16,3, C 47,9 -> 38,4, S 10,0 -> 9,7). Nur der Hybridisierungsfaktor
  (bstrength) entfernt: 23,08 (0,811). Die drei Faktoren bstrength, fqq (Ladungsfaktor aus den Phase-1-Ladungen) und fpi
  (pi-Bindungsordnung) zusammen: 19,71. V1a bewegt nur bstrength und nur an N und P (LOO 27,01, F1.23).
- Kationen: Bindung und Coulomb antworten beide etwa doppelt zu stark. Ich habe 8 Kombinationen mal 2 Faktoren mal 2 Rollen angesehen;
  6,80 ist der beste von 32 Werten und entsprechend zu lesen. Belastbarer ist die Zeile "lambda im Fold bestimmt" (8,77).
- Gegenfrage: Welche Messung widerlegt das, und liegt sie vor? (a) Anionen: ein Hold-out, in dem lambda = 0 schlechter ist als b2.
  Liegt vor und widerlegt nicht (drei Hold-outs, n = 54). (b) Termzuordnung: die Termzerlegung der 54 Hold-out-Paare. Liegt **nicht**
  vor; 108 Einzelpunkte, Sekunden. (c) Kationen: irgendein Hold-out. Liegt nicht vor.

## 4. Modellformen mit wenigen Parametern

### M1 Bindungsmulde: Kraftkonstante der Trägerbindungen aus dem Elternzustand

- **Form.** k_b = -(bond_i bond_j bstrength fqq ringf fheavy fpi fxh fcn) (F1.19). Drei Faktoren ändern sich, wenn ein Atom ein
  Proton verliert: bstrength (über die neu wahrgenommene Hybridisierung), fqq (über die Phase-1-Ladungen des Ions) und fpi (über
  die pi-Bindungsordnung). Vorschlag: für die Bindungen einer Stelle, die ein Proton abgegeben oder aufgenommen hat, werden
  diese drei Faktoren aus dem Elternzustand genommen (dieselbe Stelle mit Proton beim Anion, ohne das zusätzliche Proton beim
  Kation). Die Energie des Ladungszustands bleibt Sache von Coulomb-Term und Konstante.
- **Verhältnis zu V1a.** V1a ist diese Regel für einen Faktor (bstrength) und zwei Elemente (N, P), erreicht über die
  Hybridisierung. Die Ausdehnung der Hybridisierungsregel auf O/S ist gescheitert (V1b, O 19,7 -> 24,0), weil OH- und SH- in
  der Referenzregel bei sp starten. Die direkte Vererbung umgeht die Hybridisierung und verbessert O rechnerisch (19,7 -> 11,5, n = 7).
- **Parameter.** 0 neue Zahlen. Erweiterung nur bei Bedarf: ein Vererbungsanteil zwischen 0 und 1, global oder je Ladungsrolle.
- **Schalter.** "Stelle hat ein Proton abgegeben/aufgenommen": vorhandene Erkennung von V1a (F1.22, nach Fragmentladung) und der
  Onium-Regel; nur Topologie. Im react-Ensemble liegen die Elterntopologien als Protonenvarianten ohnehin vor.
- **Ist die weichere Mulde ein Fehler?** Nach den Referenzen eher nicht. DLPNO legt den Anstieg der anionischen N-C-Bindung
  10-19 % unter den der neutralen (0,81 und 0,90, n = 2); b2 legt ihn 2-28 % darüber, V1a 23-44 % darunter (Q15). Mit
  Schwanzanpassung liegt V1a bei 0,94 und 0,86 der DLPNO-Kurve, mit der Bindungsstärke des Referenzzustands (Faktor 1,2896,
  näherungsweise b2) bei 1,45 und 1,31 (Q16, Tabelle Weg 2, n = 2). Im Wassercluster
  V1a 0,92, B0 1,36 (n = 6, Q26). Die Vererbung geht in die Richtung der Referenz und schießt etwas über.
- **Option, falls die MD es verlangt: Tiefe und Krümmung trennen.** Die b2-Mulde hat zwei Größen: E = k_b exp(-alpha x^2) -
  (D - |k_b|) im Kern, Morse-Schwanz mit Tiefe D (Q18 Abschnitt 1). Setzt man nur D auf den Elternwert und lässt k_b, bleiben
  Kräfte und Krümmung im Kern (u < 0,20) die von B0, die PA ändert sich um die Tiefendifferenz. Q25 nennt das als nicht gebaute
  Reparatur. Nach dem vorigen Punkt wäre die Mulde dann aber zu steif (1,45); ein Anteil dazwischen wäre eine Zahl.
- **Training / Hold-out.** Keine Anpassung in der Grundform. Prüfung: Schritt 0 des Fahrplans (Zerlegung auf den 54 Hold-out-Anionen);
  neu die 10 vorregistrierten, nie gerechneten O/S-Anionen von Hold-out 3 (V1_HOLDOUT3_PREREG: N 12, P 8, O 5, S 5; gerechnet
  wurden 20 N/P); die 14 DLPNO-Streckkurven (Q15); Kationen an den 29 Spezies und einem neuen Hold-out.
- **Erwartung.** PA Anionen LOO: Obergrenze 19,7 (Verhältnis 0,693; n = 31, in sample, Rechnung erster Ordnung), Untergrenze 27,0
  (0,949; wenn nur der V1a-Anteil trägt, F1.23). Kationen: "Bindung eingefroren" 17,7 als Obergrenze (n = 29, in sample).
  Streckkurven und MD an N, P wie V1a (0,94/0,86; r max +0,09 bis +0,11 A gegen B0, Q24). Plan-Wechsel: Vermutung, dass sie
  bleiben, weil sie an der PA hängen (Abschnitt 2.5).
- **Risiko.** fqq und fpi wirken auch in delokalisierten Anionen (Carboxylat, Enolat, Phenolat); dort ist "Elternzustand" für
  die zweite, gleichwertige Stelle nicht eindeutig. SN2-TS und G21EA bewegen sich. react-Tauglichkeit von V1a ist nach den
  Modellkriterien nicht gegeben (F1.25, Q13, Q24); die allgemeine Form erbt das.

### M2 Ladungszustand: Überschussladung getrennt lösen und ihre Reichweite dämpfen

- **Form.** Die EEQ ist linear: q(Q) = q(0) + Q w, w = A^-1 1 / (1^T A^-1 1). Die Ladeenergie eines Fragments ist
  E(Q) - E(0) = -mu Q + 1/2 eta Q^2 mit eta = 1/(1^T A^-1 1); eta fällt mit der Fragmentgröße, die Überschussladung verteilt sich
  über das ganze Fragment. Vorschlag: nur der Überschussanteil wird mit einer Zusatzhärte gelöst, die mit dem Bindungsabstand von
  der Formalladungsstelle wächst: w_kappa minimiert 1/2 w^T (A + kappa diag(d_i^2)) w unter sum w = 1. d_i = topologischer Abstand,
  wie ihn Phase 1 der EEQ schon benutzt. Neutrale Fragmente (Q = 0) bleiben bitgleich. Die Lösung ist variationell, die Kräfte
  brauchen keine Ableitung der Ladungen.
- **Parameter.** 1 global je Ladungsrolle (kappa+, kappa-), höchstens 1 je Element der Formalladungsstelle. Nach Abschnitt 3
  erwarte ich kappa- nahe 0 (Coulomb-Antwort der Anionen einzufrieren schadet) und kappa+ > 0.
- **Stützen.** Kationen: Dämpfung 24,6 -> 8,8 (n = 29, Abschnitt 3); uniforme SQE-Härte 0,2 senkt die Kationen auf 17,3 und die
  Spreizung von 2,41 auf 1,57 (F1.11, nachträglich, nicht gezählt). Fluor-Muster: Modell-Anion zu stabil, passt zu überweiter Ladungsausbreitung (Vermutung).
- **Gegenanzeigen, ernst zu nehmen.** EEQ-BC, ebenfalls ein Kapazitätsmodell, verschlechtert massiv (Anionen 28,5 -> 142,9,
  Kationen 24,6 -> 187,4, F1.13; es ist ein anderer Parametersatz, kein Test dieser Form). SQE an Anionen 0 von 10 (F1.11).
  Glätten der Fragmentzugehörigkeit hat die SN2-Stufen nicht gesenkt (RWP3b). Geladene Wächtersätze (IL16 71,1, PA26 25,1, AHB21 8,75) bewegen sich sicher.
- **Training / Hold-out.** kappa+ an den 29 Kationen (LOO); Hold-out: PA26 je Reaktion (52 Einzelpunkte, keine Referenzrechnung)
  und 20 neue Kationen (DLPNO, Maßstab F1.24: etwa 50 Kernstunden).
- **Erwartung.** Kationen LOO 24,6 -> zwischen 8,8 (37; rechnerische Dämpfung) und 17,3 (72; gemessene SQE-Härte). Untergrenze: kein
  Gewinn, wenn eine abstandsgewichtete Härte die gleichmäßige Halbierung nicht nachbildet. Anionen: keine Änderung erwartet.

### M3 Barrieren: Eigenbarriere je Element über den Überkoordinationsterm

- **Befund, auf den es sich stützt.** Die Referenzbarrieren sind additiv: I = Mittel der symmetrischen Eigenbarrieren trifft auf 4,3
  (n = 14); 13 von 14 TS liegen unter 7,3. Ein Kraftfeld mit richtigen symmetrischen Barrieren und richtiger Reaktionsenergie
  bekäme die unsymmetrischen fast geschenkt. EVB ist dafür nicht nötig (und schlechter).
- **Form.** E_over = p_Z softplus(sum b BO - Val_Z)^2 existiert; `rev_over_preset stage1a` ist ein Platzhalter mit p = 0,3 für
  alle Elemente (RULES_OVERVIEW Abschnitt 3). Vorschlag: p_Z je Element (und Ladungszustand) an symmetrischen TS bestimmen.
- **Parameter.** 7-10 (H, C, N, O, F, S, Cl, Br, I, P).
- **Stützen.** TS liegen im Mittel +18,8 zu hoch (n = 20, Q27); ohne E_over fällt BHDIV10 von 30,54 auf 22,91 (n = 10, Ablation). Wie stark p die SN2-TS bewegt, ist **nicht gemessen** (Vermutung).
- **Training / Hold-out.** 7 symmetrische SN2-TS (Q0) und symmetrische H-Übertragungen aus BH76; Hold-out die 14 unsymmetrischen TS (I)
  und BHDIV10/PX13/WCPT18 als Wächter.
- **Erwartung.** I von 27,8 auf bestenfalls 4-8 (Additivitätsgrenze); realistisch 12-20, weil die Topologiestufen am TS (17-96,
  RWP3) bleiben. Untergrenze: keine Änderung. Vorwärtsbarriere: ohne M1/M2 bleibt ein Sockel von etwa 19; mit richtigem
  Protonenaustausch-Anteil fiele er auf 5,4 (N-MAD/2, n = 18, REACTANT_ERROR_DECOMPOSITION Zeile 53-54).
- **Grenze der Daten.** Element und Gruppe sind in Q0 nicht trennbar (C nur als CN-, O nur als OH-, S nur als SH-; Q28 Abschnitt 3).

### M4 X-H-Mulde

- Die Schwanzanpassung auf X-H brachte WCPT18 -0,211 und PArel -0,152, kostete AHB21 +0,327 (n = 21) und PT-Stufen +0,12/+0,19
  (n = 7) (Q16 K2, Q17). Sie wurde an der Regel +0,05 verworfen, ohne dass eine X-H-Referenzkurve existiert.
- Vorschlag: 8-10 starre X-H-Streckkurven (N-H, O-H, C-H, S-H, F-H, je neutral und im H-Brücken-Dimer) nach dem Q15-Protokoll,
  dann entscheiden. Parameter: 0. Erwartung: unbekannt; die Messung entscheidet, ob die X-H-Form überhaupt falsch ist.

### M5 Delokalisierte Ionen: Quellverteilung aus dem vorhandenen Hückel-System

- Für HCOO-, N3-, NCO-, NO2-, SCN-, Enolate sitzt die Ladung auf mehreren Atomen; F1.5 nennt die Summe darüber eine verbotene
  Gruppengröße. C bleibt auch mit eingefrorener Bindung bei 33,7 (n = 7). GFN-FF löst für pi-Systeme ohnehin ein Hückel-Problem.
- Vorschlag: die Formalladung eines konjugierten Ions nach dem Grenzorbital des Hückel-Systems auf dessen Atome verteilen und als
  Quelle in M2 benutzen. Parameter: 0 neue (Hückel-Parameter sind elementweise). Nicht gemessen; erst nach M1/M2 sinnvoll.

## 5. Priorisierter Fahrplan

| Rang | Schritt | Aufwand | Risiko | Erwartung (unten / oben) | Welche Messung widerlegt die Annahme? Liegt sie vor? |
|---|---|---|---|---|---|
| 0 | Bindungszerlegung nach F1.19 für die 54 Hold-out-Paare (108 Einzelpunkte mit Parameter-Dump) und "k_b aus dem Elternzustand" darauf auswerten; Kriterium vorher festlegen | 0,5 Tage Sonnet, Sekunden Rechenzeit | keins | bestätigt oder kippt Abschnitt 3 | Verhältnis über 0,85 an n = 54, oder O/C ohne Gewinn. Liegt nicht vor |
| 1 | M1 als Opt-in (bstrength, fqq, fpi der Trägerbindungen aus dem Elternzustand), Anionen und Kationen | 2-3 Tage Opus; O/S-Hold-out 40 ORCA-Jobs, etwa 25 Kernstunden | mittel: delokalisierte Anionen, SN2-TS, G21EA, Plan-Wechsel | Anionen LOO 27,0 / 19,7 (113 / 82) | Hold-out-Verhältnis über 0,85; O schlechter als b2 wie bei V1b. Liegt nicht vor; F1.19, Q15, Q25 und Hold-out 3 (N, P) sprechen dafür |
| 2 | M2-Vorprüfung ohne Code: Dämpfung an PA26 je Reaktion, dann numpy-Emulation von w_kappa auf den 64 Matrizen aus F1.10 | 1 Tag Sonnet, dann 2 Tage Opus | gering (offline) | Kationen 24,6 -> 17,3 / 8,8 | lambda = 1 nicht schlechter als 0,3-0,5 an PA26. Liegt nicht vor (52 Einzelpunkte genügen) |
| 3 | M2 bauen, nur wenn Rang 2 trägt; Kationen-Hold-out (20 Spezies) | 1-2 Wochen Opus, etwa 50 Kernstunden | hoch: IL16, AHB21, PA26, WATER27 geladen, FD-Tor | wie Rang 2 | Hold-out-Verhältnis über 0,85; Wächter mehr als +1,0. Liegt nicht vor |
| 4 | M3-Empfindlichkeit: `rev_over_p` 0,2/0,3/0,4 an 7 symmetrischen TS und ihren Reaktanden | 0,5 Tage Sonnet | gering | I 27,8 -> 20 / 8 | Barrierenänderung je 0,1 in p unter 5 kcal/mol. Liegt nicht vor |
| 5 | M4-Daten: X-H-Streckkurven (DLPNO, Maßstab Q15: 3,5 h auf 8 Kernen für 210 Punkte) | 1 Tag Sonnet | gering | entscheidet X-H-Form | b2 liegt an X-H im Band 1/1,5-1,5. Liegt nicht vor |
| 6 | Sampling: F2.2 und zweites Molekül (F2.4); bis dahin keine Kraftfeldarbeit fürs Sampling | etwa 4000 Kernstunden, Freigabe nötig | teuer, n klein | entscheidet Erkundung gegen Auswahl | Hybrid verliert gegen gfn2/gfn2 bei gleichem Budget. Liegt nicht vor |

Reihenfolge: 0 sofort; 1 und 2 parallel; 4 und 5 als Nebenläufe; 3 nur nach bestandenem Rang 2; 6 ist eine Budgetentscheidung.
Jeder Schritt mit vorab festgelegten Kriterien auf der Scorecard, FD-Tor der zusammengesetzten Fläche, neutrale Strukturen bitgleich.

**Entscheidungen, die beim Betreiber liegen:** (a) das react-Kriterium für Anionen (Plan-Wechsel-Zahl) durch einen Referenzvergleich
ersetzen, z. B. Protonentransfer-Häufigkeit von CH3NH- im Wassercluster gegen GFN2; (b) Freigabe von etwa 75 Kernstunden ORCA für
die beiden Hold-outs; (c) Austauschregel für geladene Wächtersätze (Abschnitt 7, Punkt 3).

## 6. Was nicht mehr versucht werden sollte (belegte Sackgassen)

| Route | Beleg |
|---|---|
| Elementkonstante oder CSR gegen die Streuung innerhalb eines Elements | Spannweiten 79,4/76,6/43,0/29,8 (n = 5 Elemente, F1.2); CSR erhöht sie; Anionen-M0 28,5 -> 33,7 (n = 31) |
| Funktion der Atomladung E_Z(q), auch je Hybridisierung, Paarkonstante, CN | bestes LOO 71,0 gegen Konstante 21,5-33,7; Permutation p 0,13-0,68 (n = 23-31, F1.5) |
| Referenz- und ESP-Ladungen, Dipolfehler, Molekülhärte als Deskriptor | Verhältnis 1,09 / 1,08 / 0,89 (n = 31, F1.10) |
| uniforme SQE-Härte für Anionen | 0 von 10, Spreizung wächst 1,80 -> 2,18 (F1.11) |
| EEQ-Refit unter Schonung der neutralen Sätze | 0 Richtungen, bestes Verhältnis 0,75 (F1.12) |
| EEQ-BC als Ersatz | 28,5 -> 142,9 (n = 31, F1.13) |
| induzierte Atomdipole (Thole) | 0 von 4, 4-15-mal zu klein (F1.14) |
| Nachbareffekt-Richtungen D1, D2, D3' | 0 von 32, bestes Verhältnis 0,222 (F1.16) |
| Valenzausgleich k ~ b | 0 von 2, physikalisches Vorzeichen vergrößert den Fehler (F1.18) |
| n_heavy-Steigung, Fluor-Gruppenterm | Steigung p = 0,097 (n = 13, F1.17 B); Fluor n = 5 |
| Hybridisierungsregel auf O/S ausdehnen (V1b) | O 19,7 -> 24,0 bis 28,4 (n = 7, F1.23) |
| `rev_anion_hyb_bond_keep`, `rev_anion_bond_factor` | 0,961 statt 0,702; der Faktor fällt auf V1a zurück (Q15, Q16) |
| EVB / VB-Diabaten | I 9,5-14,4 gegen 4,3; Neuanpassung LOO 14,44 gegen 8,27 (n = 14, Q28) |
| verallgemeinertes LJ, Zwei-Term-Mulde, Krümmungsfaktor je Element | 1,233 und 0,335 gegen 0,245 (n = 14, Q18, Q20); gepoolt so gut wie je Gruppe |
| Tiefentabelle je Paar und Bindungsordnung | leave-one-set-out -131,5 bis +13,9 (14 Sätze, TODO.md) |
| Fenster-Glättung der Fragmentzugehörigkeit allein, adjungierte Phase-1-Lösung | TS 10,96 -> 59,16 (n = 4); Gewinn etwa 0,5 (RWP3, RWP3b) |
| feste Parameter je Molekül (QMDFF an GFN2), Term-Neugewichtung | rho 0,12 gegen 0,29 (n = 139); 0,39 (n = 25) (WP 2a) |
| GFN-FF als Rangfläche, reine GFN-FF-Suche, Rg-Bias, seed_rank 20 | CONFSEARCH_POTENTIAL_REVIEW Abschnitt B und "Nicht weiterverfolgen" |

Zusatz aus Abschnitt 3: jede weitere Route, die dem Modell *mehr* Substituentenantwort gibt, läuft gegen die Daten. Die Referenz
antwortet halb so stark.

## 7. Wo die Designregel gelockert werden sollte

1. **Keine Lockerung für Gruppentabellen.** Der einzige Kandidat (beta-Fluor) hat n = 5 und zeigt ein *Zuviel* an Antwort; ein
   Gruppenterm würde ein Symptom korrigieren. M1 bis M5 kommen ohne Gruppenparameter aus.
2. **Erlauben: Parameter, die über die erste Schale hinaus wirken, solange sie elementindiziert sind** (Reichweitenfunktion des
   topologischen Abstands, M2). Beleg: der Kationenfehler ist eine Amplitude über das ganze Fragment (2,36-fach, r = 0,74, n = 29);
   alle Formen der ersten Schale (q, CN, Paarkonstante) sind gescheitert (F1.5, n = 64). GFN-FF tut dasselbe in Phase 1 der EEQ.
3. **Die eigentliche Engstelle ist die Schonungsregel, nicht die Parameterregel.** F1.12: Elektronegativitäten bewegen PA und
   Wächter gleich stark (27/27/13 gegen 37/16/9); Q16: +0,33 an AHB21 verwarf eine Korrektur mit -0,38 an BH76 und reparierten
   Kurven. Vorschlag: neutrale Strukturen bleiben bitgleich (hart), für geladene Sätze gilt eine vorab festgelegte Austauschregel
   (z. B. Summe der Satz-MAD über die geladenen Wächter darf nicht steigen), statt +0,05 je Satz.
4. **Erlauben: Größen aus dem pi-System als Schalter** (M5). Beleg: sieben delokalisierte Anionen und die Carbanionen tragen den
   Rest (C 33,7 auch nach Einfrieren der Bindung, n = 7; Hold-out 1 Carbanionen 70,6, n = 4). Hückel ist in GFN-FF bereits ein
   Gruppenlöser mit Elementparametern.
5. **Ladungsrolle als Index zulassen** (kappa+ ungleich kappa-, Tiefenfaktor je Rolle). Das ist durch "Element x Valenzzustand x
   Ladungszustand" schon gedeckt; ich nenne es, weil Anionen und Kationen nach Abschnitt 3 verschiedene Mechanismen haben.
6. **Nicht lockern: Parameter je Reaktion oder je Elementpaar am TS.** 14 TS sind 14 verschiedene Paare (n = 1 je Paar, Q28).

## 8. Grenzen dieses Gutachtens

- Abschnitt 3 ist nachträglich und von mir gewählt; Kationen ohne Hold-out; "Bindung eingefroren" nur in sample (n = 31/29).
  Die Hold-out-Zahlen der Tabelle benutzen Konstanten aus 35 Anionen, die Dokumente für Hold-out 3 Konstanten aus 69; die
  Verhältnisse sind deshalb nicht eins zu eins mit 0,702 vergleichbar (darum die Zeile "LOO innerhalb des Satzes").
- "Keine Antwort" ist eine statistische Aussage über PA. Ob M1 und M2 sie als glatte Energiefläche erreichen, ist nicht gezeigt.
- Alle PA-Daten: Gasphase, eine Geometrie, ein Konformer, ohne Nullpunktsenergie; DLPNO ist Teil des Ziels.
- M3 beruht auf einer nicht gemessenen Empfindlichkeit. M5 ist ein Entwurf ohne Zahl.
- Metalle, Radikale und Spin (RWP1, RWP5, RWP6; 17,0 % und 12,0 % des statischen Fehlers, WP Abschnitt 0) habe ich nicht
  untersucht; für ein "generelles" Kraftfeld fehlen dort Referenzdaten, nicht Modellideen.
- Die Sampling-Aussagen beruhen auf einem Molekül und auf GFN-FF, nicht auf revgfnff.
