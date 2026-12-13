# revgfnff: Weiterentwicklungspotential, Gutachten A (13.12.2026)

KI-erzeugt (Claude Fable, Gutachter A), nicht von einem Menschen geprüft. Unabhängig von Gutachten B erstellt (dessen Dateien
nicht gelesen). Stand: Branch `revgfnff`, HEAD d91cc585. Kein Code geändert, kein ORCA, keine MD, keine curcuma-Läufe; nur
Lesen der Dokumente und fünf rein auswertende Python-Läufe auf vorhandenen JSON-Dateien (Abschnitt 3). Einheiten kcal/mol,
kJ/mol in Klammern (x 4,184). Jede Zahl trägt n und Quelle. Abkürzungen: WP = `REV_GFNFF_REACTIVITY_WP_2026-12-05.md`,
Q2A = `REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md`, Qnn = `REV_GFNFF_Qnn_*.md`, CM = `REV_GFNFF_COUPLING_MAP_2026-12-14.md`,
D = `test_cases/revgfnff_q2b_evb/`. PA = Protonenaffinität (Energie, die ein Molekül beim Anlagern eines Protons abgibt; hier
die Messgröße für die Energie eines Ladungszustands).

Herkunft der Zahlen: selbst gelesen habe ich WP (ganz), CM, Q13-Q28, Q0, `paper_numbers.md`, Q2A Abschnitte Hold-out, F1.2,
F1.2b, F1.4, F1.5, F1.10, F1.17-F1.19, F1.24, F1.25 und Auszüge der Regelübersicht. Die Dokumente Q4-Q12, die früheren
Gutachten samt EVB-Dokumenten und die ConfSearch-Berichte haben drei Hilfsagenten ausgezogen; diese Zahlen sind unten mit
"(Auszug)" markiert; an der Quelle nachgeschlagen und gefunden habe ich davon nur zwei (Q12 -1,13; EVB-Stufe 2 Marcus
4,3/9,5), drei weitere Stichproben (Q6, Q7, RWP3b) fand mein Suchmuster nicht und sie bleiben ungeprüft.

## 0. Kurzbriefing

**Empfehlung.** Die Ladungszustandsenergie ist nicht an fehlenden Parametern gescheitert, sondern an einer zu starken
Antwort zweier vorhandener Terme. Auf den vorhandenen Daten zeigt meine Auswertung (Abschnitt 3): Der Bindungsterm trägt
zur Variation der PA innerhalb eines Elements nichts Richtiges bei (Korrelation mit DLPNO -0,15 / -0,09), der Coulomb-Term
trägt das richtige Signal (Korrelation +0,70 / +0,80), aber 2,2- bis 2,7-mal zu stark. Nimmt man den Bindungsbeitrag heraus
und skaliert den Coulomb-Beitrag mit dem festen Faktor 0,4, fällt der Leave-one-out-Fehler der Anionen von 28,5 auf 14,3
(119 auf 60 kJ/mol, n = 31) und der Kationen von 24,6 auf 7,3 (103 auf 31 kJ/mol, n = 29). Das ist eine Diagnose auf den
Abstimmdaten, kein Kraftfeld und noch ohne Hold-out für die Termzerlegung. Der nächste Schritt ist deshalb eine Messung,
kein Umbau.

| Option | Nutzen (Zahl) | Kosten | Risiko |
|---|---|---|---|
| A. Dämpfungs-Diagnose auf den 54 Hold-out-Anionen prüfen, dann zwei Schalter bauen (Bindungsparameter protonierungsfest; Coulomb-Antwort geladener Fragmente gedämpft) | Obergrenze PA-Fehler Anionen 28,5 -> etwa 14, Kationen 24,6 -> etwa 7; Untergrenze kein Gewinn, wenn die Dämpfung im Kraftfeld die Ionenpaar-Sätze verschiebt | 108 Einzelpunkte (Sekunden), dann 1-2 Wochen Opus-Agent | mittel |
| B. Bindungsmulde weiterführen (Krümmung, X-H-Kurven, Topologieschnitt P-C/S-C) | Anstieg bis 1,25 Re in 7 von 7 neutralen Kurven im Band ist erreicht; offen sind X-H und der Bereich über 1,3 Re | DLPNO-Kurven für X-H und C-C (etwa 200 Einzelpunkte), 1 Woche | niedrig bis mittel |
| C. react-Robustheit (Energieverlust, Hysterese, harter Schnitt) | NVE-Verlust -6,3 -> -1,1 kcal/mol/ps ist mit Opt-ins gezeigt (n = 6); kein Preset | 1-2 Wochen, viele Wiederholungen nötig | mittel |
| D. Quantitative Barrieren im Kraftfeld | keine belegte Aussicht; Untergrenze des Vorwärtsfehlers 18,8, solange die Reaktionsenergie falsch ist | - | nicht weiterverfolgen |

**Reihenfolge:** A zuerst (billig, entscheidet über den größten Fehlerposten), B parallel als Datenarbeit, C danach, D nicht.
**Größte Unsicherheit:** ob eine Dämpfung, die in der Regression trägt, als Energieterm die neutralen und die
Ionenpaar-Sätze unberührt lässt; alle früheren EEQ-Eingriffe sind genau daran gescheitert (Abschnitt 2.1).

## 1. Was ich an den vorgegebenen "bekannten Fakten" bestätigt oder korrigiert habe

- "Alle Routen scheitern im Leave-one-species-out": bestätigt für die getesteten Formen (Q2A F1.2b, F1.5; WP 2a F1.10-F1.18).
  Einschränkung, die in den Dokumenten fehlt: Alle Tests messen gegen die Basis M0 (eine Konstante je Element auf den
  FEHLER). M0 setzt voraus, dass die Modell-PA mit Steigung 1 eingeht. Eine Konstante je Element auf die PA selbst (Modell
  ignoriert) ist besser als M0: Anionen 22,2 gegen 28,5 (n = 31), Kationen 15,2 gegen 24,6 (n = 29; eigene Auswertung aus
  `D/f14_species_table.json`). Die "Basis" war also schlechter als gar kein Modell für die Variation.
- "Modell-PA-Spreizung 1,8-2,4x": nachgerechnet, gepoolte Standardabweichung innerhalb der Elemente 1,80 (Anionen, n = 31)
  und 2,36 (Kationen, n = 29); stimmt mit Q2A F1.10 A0.
- "V1a 0,702 (n = 20)": bestätigt (Q2A F1.24; JSON `f124_holdout3_eval.json`, Intervall 0,544-0,930). Zu ergänzen: Der
  Gewinn sitzt in 6 Spezies (N mit zwei schweren Nachbarn), ohne sie 0,852 (n = 14). Und: Auf demselben Hold-out erreicht die
  Element-Konstante auf die PA ohne jedes Modell 8,4 (35 kJ/mol) gegen 12,6 für V1a und 18,0 für b2 (eigene Auswertung,
  Konstanten aus den 69 Abstimm-Anionen). V1a verkleinert einen Fehler, den das Modell selbst erzeugt.
- "Gauß-Kern 0,82 / 0,68": Die Zahlen sind die Kraftkonstante des GESAMTEN Modells (b2), nicht des Gauß-Kerns: 0,82 am
  Modellminimum, 0,68 an der r2SCAN-3c-Geometrie (Q22, n = 14). Der Gauß-Kern allein hat 0,51 der DLPNO-Krümmung (Q18/Q20,
  n = 14). Der Unterschied ist wichtig: die Streckfrequenz am Modellminimum liegt bei 0,97 (Q22), ein Krümmungsfaktor 2 auf
  die Mulde würde also überkorrigieren, solange die Abstoßung nicht mitgezogen wird.
- "Morse-Schwanz zu früh nachlassend (Q16)" und "skip_h im Preset seit Q23": bestätigt.
- "Marcus-linear 4,3 schlägt EVB 9,5-14,4 (n = 14)": bestätigt (EVB-Stufe 2 Z. 412; Q28). Zu beachten: Marcus-linear
  besteht nur aus Referenzzahlen (Q27 P5), es ist ein Nulltest und kein Modell. Mit curcuma-Reaktionsenergien liegt der
  Vorwärtsfehler bei 23,2 gegen EVB 27,6 (n = 14, Auszug).
- "Sampling-Frage offen": bestätigt, siehe 2.5.

## 2. Belegte Engpässe

### 2.1 Energie des Ladungszustands (größter Posten)
- SN2-Hold-out gegen DLPNO: Reaktionsfehler 69,1 (289 kJ/mol, n = 14, effektiv 6 Gruppenwerte), Vorwärtsbarriere 24,5,
  TS-Eigenfehler I 28,2 (n = 20) (Q2A Tabelle Hold-out). Zerlegung: Protonenaustausch-Anteil 58,8 gegen neutralen Anteil
  10,8 (n = 18, Auszug aus der Fehlerzerlegung). Mit perfektem TS bliebe der Vorwärtsfehler bei 18,8, mit richtigem
  Ladungszustand bei 5,4 (n = 18, Auszug).
- Innerhalb eines Elements streut der PA-Fehler über 149 (C), 115 (N), 45 (O), 93 (P), 23 (S) kcal/mol bei den Anionen
  (n = 5-7 je Element; nachgerechnet). Reihe NH2- -> (CH3)2N-: Modell 121 gegen DLPNO 6,6 (n = 3 Spezies).
- Träger: Coulomb (Spanne 66-104 je Element), dann Bindung (26-71); alle anderen Terme <= 7 (Q2A F1.10 A', n = 31).
- Bindungsanteil: bstrength steigt an 24 von 35 Anionen, weil die Nachbarzahl-Regel das Zentrum nach der Deprotonierung
  eine Hybridisierungsstufe tiefer einordnet (Q2A F1.19).
- Gescheitert unter Schonung der neutralen Sätze: Elementkonstante (Spanne > 15 bei 4 von 5 Elementen), Funktion von q
  (LOO 71-115 gegen 21-34), Referenz-/ESP-Ladungen, SQE-Härte (0 von 10), EEQ-Refit (0 Richtungen), EEQ-BC (28,5 -> 142,9),
  Atomdipole (4-15x zu klein), Nachbar-Richtungen (0 von 32), Valenzausgleich (0 von 2) (WP 2a F1.2-F1.18).
- CSR (Ladungszustandstabelle) halbiert den SN2-Reaktionsfehler (69,1 -> 40,1, n = 14), vergrößert aber die Streuung
  innerhalb der Elemente (N 76,6 -> 86,7, P 29,8 -> 90,9, n = 2 je Element) (Q2A).
- Fluor-Muster: 5 von 5 Anionen mit beta-ständigem Fluor haben Reste +36 bis +57 (Q2A F1.17, CM). Ursache nicht gemessen.

### 2.2 Bindungsmulde: Form und Krümmung
- b2 vor Q23: Anstieg bis 1,25 Re nur 0,27-0,78 des DLPNO-Werts auf N-C, O-C, N-N; 2 von 14 Kurven im Faktor-1,5-Band
  (Q15, n = 14, eine Kurve je Spezies). Ursache ist der krümmungsgebundene Morse-Schwanz (Q16, Gegenprobe mit `gauss`/`mg3`).
- Nach dem parameterfreien Schwanzabgleich: 7 von 7 neutralen Kurven im Band im react-Modus, 5 von 7 statisch (Q16/Q17).
  Vorbehalt der Quelle selbst: Der Entwurf entstand nach Ansicht derselben 14 Kurven, es gibt keinen unabhängigen Test.
- Verbleibend: (a) statischer Topologieschnitt bei 1,20 Re an P-C und S-C, Sprung 60-170 kcal/mol, von gfnff geerbt (Q15);
  (b) Modellbindungen 2,8 pm zu kurz (Median, n = 14), Kraftkonstante 0,82 am eigenen Minimum (Q22); (c) über 1,3 Re
  steigt b2 zu stark (1,72 bei 1,5 Re, Median, n = 14, Q22); (d) X-H-Bindungen behalten die alte flache Form, dafür
  existiert keine einzige Referenzkurve (Q17); (e) C-C, Kationen, relaxierte Scans nicht gemessen.
- Kein Formwechsel begründet: verallgemeinertes LJ scheitert im gleichwertigen Test (Median |ln| 1,23 gegen 0,245, Q18),
  Zwei-Term-Mulde ebenfalls (0,335; Morse mit gleicher Freiheit 0,254; Q20). Ein Krümmungsfaktor je Element ist nicht
  gestützt (gepoolt so gut wie je Gruppe, n = 6-8).
- Kopplung PA <-> Mulde: Der PA-Gewinn von V1a läuft fast nur über bstrength (Bindung -29,0 von -27,8 gesamt, n = 20, Q15)
  und macht dieselbe Bindung weicher (Kurvenanstieg x 0,55-0,60; MD: r(N-C) +0,09 bis +0,11 A, n = 30 Paare je Temperatur,
  Q24). Gegen DLPNO im Wassercluster ist das kein gezeigter Defekt (V1a 0,92, B0 1,36 des Referenzanstiegs, n = 6, Q26),
  in der Gasphase schon (0,60, n = 1 Kurve).

### 2.3 Barrieren und Übergangszustände
- Zwei diskrete Topologiestufen am SN2-TS (Fragmenttrennung, Verlust der Bindung im zweiten Durchgang): 17-96 kcal/mol;
  0,05 A Geometrieunsicherheit verschiebt die Barriere um 24-39 (Cl, Br, I) bzw. 96 (F) (WP RWP3b; n = 1 Scan je Halogen).
- Keine CSR-Tabelle senkt I unter 22 (n = 20, Q2A Befund 4). EVB: außerhalb der Stichprobe 9,5-14,4, Neuanpassung der
  h-Tabelle überangepasst (LOO 14,44 gegen 8,27 in der Stichprobe, n = 14, Q28); h ist keine Elementeigenschaft (N, P
  4-12x kleiner, n = 1 TS je Element).
- Diels-Alder: Reaktionsenergie nach b2 noch +34,8 neben der Referenz (n = 1), TS-naher Punkt +50,5 gegen GFN2 +6,3
  unverändert (Auszug RWP2). Radikalische H-Übertragung 25-50 zu hoch (WP 0), kein Spin im Modell (17 % des statischen
  Fehlers, WP 0).
- Der Marcus-Nulltest sagt, was zu tun wäre: Wenn Reaktionsenergie und symmetrische Barrieren stimmen, liegt I bei 4,3.
  Das verweist zurück auf 2.1 und auf die Muldenschwänze, nicht auf eine Zustandsmischung.

### 2.4 Topologieschnitte, Planwechsel, Energieerhaltung (react)
- Harter Schnitt einer gestreckten Schweratombindung im Ensemble: +170 kcal/mol (711 kJ/mol) bei r/Schwelle = 1, auch ohne
  V1a, auch als frischer Einzelpunkt (Q14, n = 1 Pfad). Die Überblendung macht daraus eine Rampe (größte Stufe 6,95), aber
  "eine Wand, keine Chemie": Heterolyse wird unterdrückt, nicht beschrieben.
- NVE-Energieverlust -6,33 kcal/mol/ps gegen etwa -0,6 bis -1,4 bei fester Topologie (n = 6, Auszug Q7/Q8); beste Kombination von
  Opt-ins -1,13 (n = 6, Q12; nachgeschlagen), jede mit verfehlten Abnahmekriterien; nichts davon im Preset.
- Hysterese eines Protonen-Hin-und-Rückwegs im Scan 13,7-48,7 in 6 von 7 Systemen (Auszug Q6); in MD nicht auswertbar,
  weil nur 1 Protonenaustausch in 36 ps vorkam (18 Läufe, Auszug Q7). Ob der Austausch zu selten ist, weil die Barriere zu
  hoch ist oder weil die Zeit fehlt, ist nicht getrennt.
- Planwechsel: unter V1a 550-670 je Lauf gegen unter 1 ohne (n = 30 je Temperatur, Q24), fast alle N...H-O-Brücken; sie
  verschwinden zusammen mit der Bindungsänderung (Q25).
- Seed-Streuung beherrscht die MD-Kriterien: Ein Befund aus n = 3 (Cl-O 1 gegen 4) verschwand bei n = 30 (34 gegen 28,
  Q21); NVE-Drift einzelner Läufe -1,1 bis +5,2 (Q24).
- Vorbestehende Gradientendefekte: 1,9e-4 Eh/A an gestreckter C-N-Bindung (Q14 Abschnitt 4, n = 1), NaN im
  Harnstoff-Trimer bei 3000 K (Q19, n = 1). Offen.

### 2.5 Sampling (Konformersuche)
Alles an einem Molekül (WEKLQ, 107 Atome); Auszug aus den ConfSearch-Berichten.
- GFN-FF als Rangfläche unbrauchbar: Pearson +0,10 (n = 1077); von 2011 GFN-FF-Strukturen keine unter +25 kJ/mol.
- Erkundung gegen Auswahl: Der GFN-FF-Lauf kam dem Ziel auf 2,0 A nahe (45 Strukturen innerhalb 3 A), die aber auf GFN2
  +45 bis +146 kJ/mol liegen; "geometrische Nähe ist keine Beckenidentität". Bei gleichem Budget ist kein Unterschied
  aufgelöst (n = 3 gegen 2). Streuung gleicher Läufe 10-15 kJ/mol.
- Lesart: Die Daten sprechen eher für Auswahl und Tiefe im Becken als für fehlende Erkundung, entscheiden es aber nicht.
  Für das Potential heißt das: Aus der Sampling-Frage folgt derzeit kein Auftrag an die Modellform von revgfnff; revgfnff
  wurde nie als Suchfläche gemessen (0 Treffer in den ConfSearch-Dokumenten).

### 2.6 EEQ-Randeffekte
- Pol der Phase-2-EEQ bei kurzen Kontakten: behoben durch `eeq_phase2_reg` (Kollapse 6 von 50 -> 0 von 50, Auszug).
- Übrig: Die EEQ verteilt eine Überschussladung zu leicht über das Molekül (siehe 3); die "Vorher"-Energie ungenutzter
  Ladungsvarianten ist veraltet (Q13, n = 3 Ereignisse); ganzzahlige Fragmentladung als harte Entscheidung (Ursache der Stufen in 2.3).

## 3. Eigene Auswertung: Die Antwort des Modells auf den Ladungszustand ist zu stark

Daten: `D/f14_species_table.json` (64 Ionen), `D/f110_esp_followup.json` (Termzerlegung dT = T(neutral) - T(Ion), Summe = Modell-PA,
geprüft an CN-), Hold-outs `f115_holdout_eval.json`, `f117_holdout2_eval.json`, `f124_holdout3_eval.json`. Kontrolle: M0
reproduziert 28,46 / 24,58 und die Hold-out-Werte 32,71 / 26,29 / 18,00 der Dokumente. Skripte nur im Sitzungsverzeichnis,
nichts im Repository abgelegt.

**Schritt 1 (ein Faktor auf die ganze Modell-PA):** PA = c(Element) + lambda x PA_Modell, lambda innerhalb der Elemente
angepasst. lambda = 0,29 (Anionen), 0,32 (Kationen). LOO: Anionen 18,4 (77 kJ/mol) gegen M0 28,5; Kationen 8,8 gegen 24,6.
Hold-out mit lambda und Konstanten nur aus den 35 Abstimm-Anionen:

| Hold-out | n | M0 (lambda = 1) | gedämpft (0,288) | Verhältnis | Modell ignoriert (nur Elementkonstante auf die PA) |
|---|---|---|---|---|---|
| 1 (F1.15) | 14 | 32,7 | 15,4 | 0,47 | 21,1 |
| 2 (F1.17) | 20 | 26,3 | 15,8 | 0,60 | 12,6 |
| 3 (F1.24, N/P) | 20 | 25,3 | 17,9 | 0,71 | 16,3 |
| 3, Konstanten aus 69 Anionen | 20 | 18,0 | 8,7 | 0,49 | 8,4 |

Lesart: Der Dämpfungsfaktor überträgt sich auf 54 neue Anionen (Verhältnis 0,47-0,71). Ehrliche Gegenprobe: In Hold-out 2
und 3 (Alkyl-, Ring-, Hetero-Anionen von N, O, P, S) ist die bloße Elementkonstante gleich gut oder besser; nur in
Hold-out 1 (mit delokalisierten Carbanionen) trägt das Modellsignal. Die DLPNO-PA variiert in diesen Klassen wenig, das
Modell erfindet die Variation.

**Schritt 2 (termaufgelöst, n = 31 Anionen / 29 Kationen, LOO innerhalb der Elemente):**

| Vorhersage der PA | Anionen | Kationen |
|---|---|---|
| volles Modell (M0) | 28,5 (119) | 24,6 (103) |
| nur Elementkonstante | 22,2 (93) | 15,2 (64) |
| Bindungsbeitrag entfernt, Coulomb x 1 | 19,5 (82) | 17,7 (74) |
| Bindung behalten, Coulomb x 0,4 | 26,1 (109) | 13,4 (56) |
| Bindung entfernt, Coulomb x 0,4 (fest, nicht angepasst) | 14,3 (60) | 7,3 (31) |
| Bindung entfernt, Coulomb-Faktor angepasst (0,45 / 0,37) | 14,6 | 7,3 |

Korrelationen innerhalb der Elemente mit der DLPNO-PA: Coulomb +0,70 / +0,80, Bindung -0,15 / -0,09, Bindung mit Coulomb
+0,02 / -0,07. Standardabweichungen: Bindung 19,7 / 20,6, Coulomb 32,2 / 27,3, DLPNO 20,8 / 12,6. Permutation des
Coulomb-Beitrags innerhalb der Elemente (2000 Ziehungen): p < 0,001 in beiden Rollen. Je Element (Anionen): C 23,1, N 15,9,
O 10,5, P 11,9, S 9,8; Kationen: C 18,2, sonst 1,5-10,4. Kohlenstoff bleibt der schwache Fall.

**Was das heißt und was nicht.**
- Belegt (auf den Abstimmdaten): Die beiden unabhängigen Fehlerträger aus F1.10/F1.19 haben verschiedene Natur. Der
  Bindungsterm ist für die PA Rauschen von etwa 20 kcal/mol; der Coulomb-Term ist richtig gerichtet und um den Faktor
  2,2-2,7 zu groß. Das erklärt, warum physikalisch vorzeichenrichtige Zusatzterme (Valenzausgleich, EEQ-BC, Dipole) den
  Fehler vergrößern oder nichts bringen: Es fehlt keine Wechselwirkung, es ist zu viel davon da.
- Nicht belegt: (1) Übertragung der termaufgelösten Form auf Hold-outs, weil für die 54 Hold-out-Anionen keine
  Termtabellen vorliegen; (2) dass ein Energieterm mit dieser Wirkung existiert, der neutrale Moleküle, Ionenpaare (IL16),
  H-Brücken geladener Partner (AHB21) und die Protonentransfer-Scans nicht verschiebt; (3) Kationen-Hold-out (keiner
  vorhanden); (4) Halogenide (n = 1 je Element, nie vorhersagbar).
- Eigener Ankerverdacht: Die Diagnose entstand nach Ansicht der Streuungsverhältnisse 1,8/2,4; der feste Faktor 0,4 liegt
  neben den angepassten 0,37/0,45. Sechs Varianten gerechnet, alle hier berichtet. Schritt 1 ist außerhalb der Stichprobe
  geprüft, Schritt 2 nicht.
- Welche Messung würde es widerlegen? Termtabellen der 54 Hold-out-Anionen (108 Einzelpunkte mit `-verbosity 2`): Liegt
  dort "Bindung entfernt, Coulomb x 0,4" nicht unter 0,85 x "nur Elementkonstante", ist Schritt 2 eine Eigenheit der 64
  Spezies. Diese Messung liegt nicht vor.

## 4. Modellformen mit wenigen Parametern

### 4.1 Ladungszustand: zwei Schalter und eine Zahl je Rolle
**S1, protonierungsfeste Bindungsparameter (0 Parameter, Topologieschalter).** Die Bindungsstärke (bstrength, r0-Verschiebung)
der Zuschauerbindungen eines Zentrums wird aus dem Valenzzustand des ladungsneutralen Gegenstücks bestimmt: Nachbarzahl für
die Hybridisierungsregel = Nachbarzahl minus formale Ladung des Zentrums (Anion mit freiem Elektronenpaar wie nb + 1,
Onium wie nb - 1). Das ist V1a, verallgemeinert auf beide Rollen und alle Elemente, aber nur für den Bindungsterm; Winkel,
Torsionen und EEQ behalten ihre Wahrnehmung. Parameter: keine. Beleg: Tabelle Abschnitt 3 (19,5 / 17,7 allein); V1a
Hold-out 0,702 (n = 20). Gegenbeleg, der ernst zu nehmen ist: Die allgemeine Regel F1.20 scheiterte an O/S (O-Reihe
48 -> 84), weil OH-/SH- aus der CO-Regel als sp starten; S1 muss diese Startregel mit erfassen, sonst wiederholt sich der
Fehler. Nebenwirkung: weichere Anion-Bindung (Faktor 0,78 in der Krümmung, Q25); nach Q26 gegen DLPNO im Cluster kein
gezeigter Defekt, in der Gasphase mit Schwanzabgleich 0,94/0,86 (Q16).
Erwartung: Obergrenze Anionen-LOO 19,5, Kationen 17,7 (Regression); Untergrenze kein Gewinn bei O/S wie in F1.20.

**S2, gedämpfte Coulomb-Antwort geladener Fragmente (1 Zahl je Rolle, Gruppenschalter = Nettoladung des EEQ-Fragments).**
Für ein Fragment mit Nettoladung Q ist die EEQ-Energie exakt E(Q) = E(0) + mu Q + 1/2 eta Q^2 mit der molekularen
Elektronegativität mu = -(1'A^-1 x)/(1'A^-1 1) und der molekularen Härte eta = 1/(1'A^-1 1), beide aus der vorhandenen
EEQ-Matrix. Vorschlag: E_korr = (lambda_Q - 1) (mu - mu_ref,Z) Q + (lambda_Q - 1) 1/2 (eta - eta_ref,Z) Q^2, wobei
mu_ref,Z und eta_ref,Z die Werte des Hydrids des ladungstragenden Elements sind (stecken in der vorhandenen
Elementkonstante der CSR-Tabelle). Wirkung: Die Abhängigkeit der Ladungszustandsenergie von der Molekülgröße und den
Substituenten wird auf lambda_Q etwa 0,4 gestaucht, das Hydrid bleibt unverändert, neutrale Fragmente (Q = 0) sind bitweise
gleich. Parameter: lambda für Q < 0 und Q > 0 (2 Zahlen, global) zusätzlich zu den vorhandenen CSR-Konstanten je Element
und Ladungszustand. Kräfte: mu und eta hängen über A von der Geometrie ab; der adjungierte EEQ-Löser ist nötig (im WP
schon als Voraussetzung von F1.3 genannt). Im react-Modus über die Gewichte der Ladungsvarianten stetig.
Vorbefund dazu: eta allein als Regressor brachte 0,89 (Anionen, p 0,0025) und 0,74 (Kationen, nachträglich) (Q2A F1.10
A4); das ist schwächer als der ganze Coulomb-Beitrag, mu wurde nie getestet. Ob mu Q + 1/2 eta Q^2 den Coulomb-Beitrag der
PA-Differenz ausreichend abbildet, ist offen (HA und A- sind verschiedene Moleküle; die Zerlegung E_lin/E_hard/E_pair
liefert im LOO 12,6 / 8,0 mit drei Faktoren, kein klarer Vorteil gegenüber einem Faktor).
Erwartung: Obergrenze Anionen 14, Kationen 7 (Abschnitt 3); realistisch wegen der Formlücke eher 18-20 / 10-12
(Schätzung, nicht gemessen); Untergrenze: Ionenpaar-Sätze verschlechtern sich und der Schalter bleibt Opt-in.
Training: die 64 Ionen plus 69 Abstimm-Anionen; Hold-out: die Termtabellen der 54 Anionen (billig) und ein neuer
Kationen-Hold-out (etwa 20 Paare, DLPNO, in der Größe von F1.24: 50 Kernstunden). Wächter: SN2-Reaktionsfehler (Q0),
IL16, AHB21, CHB6, die 7 Protonentransfer-Scans, G21EA/G21IP.

**Nicht nötig nach heutiger Datenlage:** n_heavy-Steigung (trägt nur über Konstanten, F1.17 B verfehlt), Fluor-Term (erst
prüfen, ob S2 die Fluor-Reste +36 bis +57 entfernt; beta-Fluor verschiebt genau mu), Funktionen der Atomladung.

### 4.2 Bindungsmulde: eine Morse-Mulde, Tiefe und Reichweite getrennt
Heute: Gauß-Kern, C2-Blende bei u = 0,20-0,40, Morse-Schwanz, dessen Reichweite seit Q23 aus dem Gauß-Tiefenanteil am
Blendenende folgt (keine angepasste Zahl), Tiefe D = |k_b| g mit drei globalen Tiefenzahlen (pi 0,555, Ring4 0,074, ionisch 8).
Vorschlag in zwei Stufen, erst messen, dann bauen:
1. Daten: DLPNO-Streckkurven für X-H (N-H, O-H, C-H, S-H), C-C und zwei Kationen, je 15 Punkte bis 1,6 Re, dazu
   relaxierte Scans für 3 Spezies. Ohne sie ist jede weitere Formentscheidung an denselben 14 Kurven angepasst.
2. Form (nur wenn 1 sie stützt): durchgehende Morse-Mulde E = D [(1 - exp(-a x))^2 - 1] ohne Blende, a aus derselben
   Abgleichbedingung wie heute, D wie heute. Das entfernt die Blende (eine Quelle der Delle bei 1,2-1,25 Re und des
   Überanstiegs bei 1,5 Re, Q22) und kostet keine Zahl. Ein globaler Krümmungsfaktor (Q20: 2,3 gepoolt für Morse) nur
   zusammen mit einer Anpassung der gebundenen Abstoßung, sonst werden die heute richtigen Frequenzen (0,97) zu hoch.
Erwartung: Obergrenze Median |ln| 0,10 auf neuen Bindungstypen wie heute auf N-C/O-C (0,106, n = 7); Untergrenze X-H
braucht eine eigene Behandlung, weil AHB21 und die Protonentransfer-Scans daran hängen (Q16: +0,33 und +0,12/+0,19).
Parameterzahl: 0 neue.

### 4.3 Topologieschnitt: Bindungsverlust als stetige Größe statt Schwelle
Der Schnitt bei r/Schwelle = 1 (statisch an P-C/S-C bei 1,20 Re, im Ensemble +170 kcal/mol) ist kein Parameterproblem. Die
vorhandene Überblendung (`react_frag_heavy_split_blend`, Fenster 1 bis 1,25) ist die richtige Bauart; ihr Mangel ist, dass
die getrennte Ecke 170 kcal/mol über der verbundenen liegt. Das ist derselbe Ladungszustandsfehler wie in 2.1 (Carbanion +
Neutralteil gegen Anion): mit S2 sollte die Lücke schrumpfen. Messbar ohne Neubau, sobald S2 existiert (Q14-Pfad, 101
Einzelpunkte). Erwartung offen; ich gebe keine Zahl.

### 4.4 Barrieren: kein eigener Term
Linearkombination von Zuständen (EVB) ist auf diesen Daten widerlegt. Der belegte Weg ist indirekt: Reaktionsenergie über
4.1, symmetrische Eigenbarriere über Muldenschwanz (BH76 -0,33 durch den Schwanzabgleich, 5 TS) und stetigen
Bindungsverlust (4.3). Erwartung für den SN2-Vorwärtsfehler: Untergrenze 5,4 (wenn der Ladungszustand exakt wäre und I
bliebe, wie es ist, wäre es mehr; die Zahl gilt für I = 0), realistisch 15-20 statt 24,5, solange die zwei TS-Stufen
bestehen (Schätzung). Quantitative Barrieren (< 5) bleiben außerhalb des Kraftfelds (ONIOM ist als eigenes Projekt
ausgelagert, WP F2.1).

## 5. Fahrplan

| Rang | Schritt | Aufwand | Risiko | Welche Messung würde die Annahme widerlegen, liegt sie vor? |
|---|---|---|---|---|
| 1 | Termtabellen der 54 Hold-out-Anionen, Auswertung "Bindung entfernt, Coulomb x 0,4" (Kriterium vorab: <= 0,85 x Elementkonstante auf die PA und <= 0,6 x M0) | 108 Einzelpunkte, 0,5 Tage Sonnet | niedrig | genau diese; liegt nicht vor |
| 2 | S1 als Opt-in (nur Bindungsterm, beide Rollen, mit OH-/SH-Startregel); Scorecard, Hold-out 1-3, Kationen der 64 | 3-4 Tage Opus | mittel | O/S-Reihe wächst wie in F1.20 (48 -> 84); liegt für die alte Regel vor, für S1 nicht |
| 3 | S2 offline: mu und eta aller 133 Ionen aus der EEQ-Matrix (vorhandene Dumps bzw. Einzelpunkte mit `-verbosity 3`), Regression mit 2 Zahlen, dann erst Code mit adjungiertem Löser | offline 2 Tage, Code 1-2 Wochen | mittel bis hoch | mu Q + 1/2 eta Q^2 erklärt weniger als die Hälfte der Coulomb-Varianz der PA; liegt nicht vor (A4 mit eta allein: 0,89, schwach) |
| 4 | Kationen-Hold-out (20 Paare DLPNO) | 50 Kernstunden, Freigabe nötig | niedrig | Kationen-Dämpfung überträgt sich nicht (Verhältnis > 0,85); liegt nicht vor |
| 5 | Referenzkurven X-H, C-C, Kationen, relaxiert (4.2 Stufe 1) | etwa 250 DLPNO-Punkte, Freigabe nötig | niedrig | Schwanzabgleich liegt auf neuen Bindungstypen außerhalb des Bands; liegt nicht vor |
| 6 | react: Abnahme mit n >= 10 Seeds und gepaarten Intervallen als Regel; `react_undo_energy_consistent` + `react_corner_consistent` + Paarfenster als ein Bündel neu bewerten | 1-2 Wochen Opus | mittel | Bündel verliert bei n = 10 gegen die Basis im Drift; für n = 6 liegt -1,13 gegen -6,33 vor, für n >= 10 nicht |
| 7 | Sampling: nur die eine entscheidende Messung (Hybrid gegen GFN2/GFN2 bei gleichem Budget, >= 3 Seeds, zweites Molekül) | etwa 4000 Kernstunden, Freigabe | hoch (Kosten) | Hybrid verliert klar; liegt nicht vor |

Abhängigkeit: 2 und 3 nur, wenn 1 besteht. Besteht 1 nicht, bleibt als billigster Stand "CSR-Konstanten + V1a für N/P"
und die Ladungszustandsenergie wird als Modellgrenze dokumentiert.

## 6. Was man nicht mehr versuchen sollte (belegte Sackgassen)

- Funktionen der Atomladung, Referenz- oder ESP-Ladungen als Träger der Ladungszustandsenergie (LOO 71-115, Permutation
  p 0,13-0,68, n = 23-31).
- Weitere EEQ-Parameterrichtungen unter Schonung (40 Parameter, 0 Richtungen; 32 Nachbar-Richtungen, 0), SQE-Härte in
  Anionen (0 von 10), EEQ-BC, Atomdipole in dieser Form, Valenzausgleich.
- EVB mit Element-Kopplungstabelle; jede Neuanpassung der h-Tabelle (überangepasst, n = 14).
- Verallgemeinertes LJ und Zwei-Term-Mulden; Krümmungsfaktor je Element.
- `rev_anion_hyb_bond_keep` (hält die Mulde, verliert die PA: 0,961) und `rev_anion_bond_factor` (liefert f = 1,0).
- Glättungsfenster an Fragment- oder Bindungszugehörigkeit ohne Änderung der Eckenenergien (verteilen Stufen nur um:
  I 10,96 -> 59,2, n = 4, Auszug RWP3b).
- MD-Aussagen aus n = 3 Seeds (Q19 M4 gegen Q21).
- Die Basis M0 als einzige Vergleichsgröße für PA-Tests; künftig immer auch "Elementkonstante auf die PA" mitführen.

## 7. Designregel: wo lockern, mit welchem Beleg

1. **Nicht lockern für Gruppentabellen.** Kein Datum verlangt sie. Die beste Diagnose (Abschnitt 3) kommt mit einer Zahl je
   Rolle aus; die Elementkonstante schlägt jede reichere Form im LOO. Umgebungsabhängige Tiefentabellen sind schon früher
   außerhalb der Stichprobe gescheitert (in der Stichprobe +114 bis +300, LOSO -111 bis -131, 14 Sätze; Auszug Gutachten ML A).
2. **Ausdrücklich zulassen: Fragmentgrößen als Schalter und als Eingang globaler Formeln** (Nettoladung Q, molekulare
   Härte eta, molekulare Elektronegativität mu des EEQ-Fragments). Das ist streng genommen eine Größe über mehr als zwei
   Atome, aber keine Tabelle; GFN-FF tut mit der Fragment-Ladungsbedingung dasselbe. Beleg: Der Fehler ist eine
   Fragmenteigenschaft (Antwort auf die Überschussladung), atomare Größen des Zentrums tragen nachweislich nicht (F1.5).
   Ohne diese Klarstellung ist S2 nicht regelkonform.
3. **Zulassen, falls Schritt 1-3 das Fluor-Muster nicht entfernen: ein Elementparameter mit Wirkung über zwei Bindungen**
   (induktiver Beitrag eines Atoms auf das übernächste, ein Wert je Element, abklingend mit der Bindungszahl). Beleg
   heute: 5 von 5 Reste +36 bis +57 (n = 5), Ursache nicht gemessen. Das ist zu dünn für eine Lockerung jetzt.
4. **Verfahrensregel statt Designregel lockern: Regel B mit 0,05 kcal/mol je Satz.** Sie hat den Schwanzabgleich zuerst
   blockiert (AHB21 +0,33 bei BH76 -0,38, Q16) und wirkt als Sperrklinke auf 52 Sätzen (so schon das Gutachten vom 6.12.,
   Auszug). Vorschlag: Toleranz an der Referenzunsicherheit des Satzes ausrichten und einen Gesamtwert mitführen. Beleg für
   den Schaden: ein Fall (Q16 -> Q17 löste ihn durch eine Elementpaar-Einschränkung, also ohne Lockerung); eine Lockerung
   ist damit nahegelegt, nicht erzwungen.
5. **Elementpaar-Parameter für Reaktivfenster** (Q12: Kontaktfenster je Elementpaar) sind bereits erlaubt und haben
   getragen (Cl-H-Einträge 336 -> 0); hier ist nichts zu ändern.

## 8. Unsicherheiten und Grenzen dieses Gutachtens

- Abschnitt 3 ist eine Regression auf PA-Differenzen. Die Zerlegung in Terme ist erster Ordnung nicht eindeutig (HA und A-
  haben verschiedene Geometrien und Topologien); der Bindungsbeitrag enthält die entfernte X-H-Bindung selbst
  (Streuung 6,6 innerhalb der Elemente, Q2A F1.19).
- Alle PA-Daten: Gasphase, eine Geometrie, ein Konformer, ohne Nullpunktsenergie, DLPNO als Ziel. Halogenide nie prüfbar.
- Die MD-Befunde ruhen auf zwei bis vier Clustern aus je einer Startstruktur.
- Sampling: ein Molekül; ich habe die Berichte nicht selbst gelesen.
- Zahlen mit "(Auszug)" stammen aus Agentenberichten und sind nur stichprobenweise an der Quelle geprüft.
- Die Erwartungswerte in 4.1 (realistisch), 4.4 und die Aufwände in 5 sind Schätzungen, keine Messungen.
- Nicht betrachtet: Metalle, offene Schalen, GPU, periodische Zellen, Flüssigkeitseigenschaften.
- Menschliche Prüfung steht aus; Status aller Aussagen: KI-erzeugt, maschinell ausgewertet.
