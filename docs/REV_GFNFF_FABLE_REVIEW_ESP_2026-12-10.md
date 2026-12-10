# Gutachten F: ESP-Ladungsfehler dq und der Fehler der Protonenaffinität (10.12.2026)

Gutachter: Fable (KI, 🤖), unabhängig, nichts gerechnet, nichts am Repository geändert. Gelesen: Q2A (F1.2-F1.9 vollständig),
Zerlegungsnotiz, Q1-Hold-out, REACTIVITY_WP (RWP-Q, 2a), FABLE_REVIEW Abschnitt 1, `f17`/`f19`-Ausdrucke, die Tabellen f14/f16/f18
(Werte abgelesen), `eeq_solver.cpp` (Matrixelemente, alpeeq, dgam), `REV_GFNFF_CHARGE_STATE_REF.md` (Gewichte). Nur überflogen:
FABLE_REVIEW_ML_A/B, STAGE2 (Gliederung, nicht Volltext). Literatur: 12 Suchanfragen, nur Suchzusammenfassungen, kein Volltext;
(m) = aus dem Gedächtnis, ungeprüft. Alle Energien kcal/mol.

## 1. Kurzfassung für den Betreiber

1. **Empfehlung: die Hypothese in der Form "dem Anion fehlen Multipole/Polarisation" nicht weiterverfolgen, den Befund aber
   ernst nehmen und umdeuten.** Erst vier rechnungsfreie Prüfungen (zusammen etwa 2 Agententage, 0 Kernstunden ORCA), dann entscheiden.
2. Was gemessen wurde: dq ist der Unterschied zwischen der Ladung, die das elektrische Feld außerhalb des Ions richtig wiedergibt
   (ESP-Ladung, aus der Quantenchemie), und der Ladung, die curcuma demselben Atom gibt. Wo dq groß ist, ist der Fehler der
   Protonenaffinität (PA, Energie für das Anlagern eines Protons) größer. Das gilt nur für Anionen, nur innerhalb eines Elements.
3. Meine Lesart nach den Tabellen: der Fehler innerhalb eines Elements ist fast ganz die Schwankung der curcuma-PA selbst. Die
   Referenz ändert sich von NH2- zu (CH3)2N- um 7, curcuma um 121 (n = 3 Spezies; O: 6 gegen 48, n = 2). curcuma verteilt die
   Überschussladung zu bereitwillig auf Nachbargruppen und gewinnt dabei zu viel Energie.
4. dq ist dann kein Ursachen-, sondern ein Begleitmaß: es zeigt an, wie weit curcuma die Ladung vom Trägeratom weggeschoben hat.
   Das ist ein bekanntes Verhalten solcher Ladungsmodelle (Elektronegativitätsausgleich: zu hohe Polarisierbarkeit, Literatur Abschnitt 3).
5. Wie belastbar ist "schwach bestätigt"? Wenig: eine Messung (alle ESP-Varianten korrelieren mit r >= 0,99), an denselben 35
   Anionen gefunden und geprüft, Restfehler 23 statt 28,5 (ohne Offset-Tabelle) bei einem Ziel von 15; ohne Carbanionen fällt die
   Variante ohne Offset-Tabelle durch (p 0,010).
6. Stärkste Widerlegung ohne neue Rechnung: der Fehler hängt nach Herausrechnen einfacher Größen (Zahl der Nicht-H-Nachbarn,
   Modellladung q2, Ionengröße) nicht mehr von dq ab, oder er hängt nicht von dem Dipolfehler des Modells ab (verfahrensfreie Größe).
7. Stärkste Widerlegung mit kleiner Rechnung: 12-15 neue Anionen (unter 1 Kernstunde nach dem Maßstab von F1.4), Steigung und
   Elementkonstanten vorher eingefroren.
8. Nutzen, falls alles trägt: Anionen-Restfehler von 28,5 auf etwa 23 (LOO, n = 31); das Ziel 15 wird damit allein nicht erreicht.
   Größerer Hebel liegt in der Substituentenabhängigkeit der Modell-PA (Spannweite je Element 30-150).
9. Kosten eines Modellversuchs (Härte oder Ladungsbreite je Element, Designregel erfüllt): 3-5 Agententage, keine ORCA-Rechnung, aber
   Risiko für alle 52 neutralen Sätze, weil dieselben Parameter die neutralen Ladungen bestimmen.
10. Fällt die Hypothese: Reihenfolge (a) Ladungszustand nicht im Kraftfeld modellieren (PA aus höherer Methode), (b) Bindungs-
    kapazitätsmodell (SQE-Linie), (c) Atomdipole/Polarisation zuletzt, weil sie Gasphasen-PA einzelner Ionen kaum bewegen.

## 2. Analyse (Frage 1)

### 2.1 Was die Hypothese behauptet und was davon messbar ist

Die Betreiberlesart hat zwei Teile, die getrennt werden müssen:
- (A) Beschreibend: q2 am Trägeratom ist bei Anionen im Betrag kleiner als die ESP-Ladung. Das ist gemessen (dq < 0 bei 30 von 31,
  Median |dq_mk| 0,38) und für mich unstrittig, aber kein anionenspezifischer Befund, siehe 2.3.
- (B) Ursächlich: weil das Außenpotential falsch ist, ist die PA falsch; Abhilfe Multipole, Polarisation, Härte, Gauss-Breite.
  Hier liegt die Schwäche. Die PA eines isolierten Ions in der Gasphase enthält keine Wechselwirkung mit einem Außenfeld. Das
  Außenpotential kann den Fehler nicht verursachen, es kann nur dieselbe Ursache anzeigen (steht in F1.9 (iii) schon so).

### 2.2 Was die Tabellen zeigen, wenn man Referenz und Modell getrennt liest (abgelesen aus `f14_species_table.json`)

| Reihe | DLPNO E(HA) - E(A-) | curcuma b2 | q2 am Träger | q_mk am Träger | Hirshfeld |
|---|---|---|---|---|---|
| NH2- / CH3NH- / (CH3)2N- | -412,0 / -412,2 / -405,4 | 527,8 / 604,2 / 649,2 | -0,88 / -0,67 / -0,50 | -1,26 / -1,37 / -1,18 | -0,77 / -0,62 / -0,47 |
| OH- / CH3O- | -397,4 / -391,6 | 573,3 / 621,7 | -0,95 / -0,67 | -1,19 / -1,06 | -0,88 / -0,65 |
| PH2- / CH3PH- / (CH3)2P- | -372,0 / -378,8 / -383,7 | 562,8 / 585,9 / 589,1 | -0,57 / -0,37 / -0,27 | -1,00 / -1,08 / -0,99 | -0,75 / -0,65 / -0,55 |
| SH- / CH3S- | -356,1 / -362,7 | 594,9 / 603,2 | -0,94 / -0,62 | -1,07 / -1,02 | -0,93 / -0,82 |

n = 2-3 Spezies je Reihe, also Beobachtung, keine Statistik. Drei Dinge fallen auf:
1. **Die Fehlerstreuung innerhalb eines Elements ist die Streuung der Modell-PA.** Die Referenz bewegt sich um 6-12, das Modell um
   8-121. Der Regressand von F1.5-F1.9 ist damit innerhalb eines Elements nahezu eine reine Modellgröße. Das erklärt, warum er
   mit Modellgrößen korreliert, und es heißt: die Frage "warum streut der Fehler" ist ohne jede Referenzladung beantwortbar,
   nämlich durch Termzerlegung der Modellenergie von A- und HA (Abschnitt 4, Schritt S1). Ob das für alle 31 Anionen gilt, ist
   nicht geprüft (Schritt S0).
2. **Das Modell folgt Hirshfeld, nicht dem ESP.** Mit jeder Methylgruppe sinkt |q2| am Träger (N: -0,88, -0,67, -0,50) so wie
   Hirshfeld (-0,77, -0,62, -0,47); die ESP-Ladung bleibt (-1,26, -1,37, -1,18). F1.6 zeigt dasselbe als Korrelation: q2 gegen
   Hirshfeld r = 0,89-0,94 für N-, O-, S-Anionen (n = 5-7). dq_ESP misst daher im Wesentlichen "Zahl und Art der Substituenten,
   auf die Hirshfeld und das Modell Ladung legen, das ESP-Fit aber nicht". Ob die Ladung wirklich auf die Methylgruppe fließt,
   entscheidet kein Ladungsschema; ESP-Fits geben gerade Methyl-Kohlenstoffen schlecht bestimmte Werte (Abschnitt 3).
3. **Unabhängig vom Schema: das Modell gewinnt aus der Delokalisierung etwa zehnmal zu viel Energie** (N: 121 gegen 7). Das ist
   ein Befund über die Energiefunktion E(q) des Modells, nicht über die Ladungen. Bei C und P kommt hinzu, dass q2 auch gegen
   Hirshfeld zu klein ist (C -0,09..-0,40 gegen -0,29..-0,61, P -0,27..-0,57 gegen -0,46..-0,75; F1.6), dort ist auch die Ladung falsch.

### 2.3 Warum eine lineare Beziehung Fehler ~ dq bei einem variationellen Ladungsmodell erwartbar ist

EEQ minimiert E(q) unter der Gesamtladung. Sei x die Ladung am Träger, K die Krümmung der Energie beim Verschieben von Ladung
zwischen Träger und Rest, und weiche das Modell von der Wahrheit um einen linearen Term (relative Elektronegativität Träger/Rest,
delta) ab. Dann verschiebt sich das Minimum um dq = delta/K, und die Energie am Minimum um K dq (x_wahr - c Q) - K dq^2/2, wobei
c zwischen 0 und 1 angibt, an welchem Ende das absolute Niveau hängt (die Zwangsbedingung lässt das offen). Folgen:
- Eine Steigung der Größe "Härte mal Ladung" (gemessen b = -108 bis -134 = 0,43-0,53 J_bar) ist die generische Signatur eines
  falschen linearen Terms, also von chi, der CN-Korrektur cnf sqrt(CN) oder dxi. Sie zeichnet weder Multipole noch die
  Gauss-Breite aus. Die Bedingung (c) von F1.9 (Fenster 0,3-1,0 J_bar) prüft deshalb nichts Spezifisches.
- Das Vorzeichen hängt von c ab und ist nicht durch die Ladungsverteilung festgelegt. Dass es in allen fünf Elementen gleich ist
  (r = -0,61 bis -0,89), ist verträglich mit "das Niveau hängt an den Nachbarn": das Modell macht die Nachbarn (H, Methyl) für die
  Überschussladung zu attraktiv.
- dq und der Fehler sind zwei Folgen desselben Parameterfehlers. "dq erklärt den Fehler" ist dann keine Kausalaussage; ein Term,
  der dq als Eingang bräuchte, gibt es im Kraftfeld ohnehin nicht (dq ist ohne DFT nicht verfügbar).

### 2.4 Stützen und Einwände

Dafür:
- Gleiches Vorzeichen in allen fünf Elementen; Auslassen eines Anions ändert wenig (R^2 0,46-0,62, F1.7).
- Permutations-p 1e-4 bis 3e-4 (b2 + CSR), auch gegen die 72 Tests von F1.7 unter der Bonferroni-Grenze 6,9e-4.
- Physikalisch passt die Richtung zu einem dokumentierten Modellfehler (Überdelokalisierung, Abschnitt 3).

Dagegen:
1. **Mechanische Kopplung in der CSR-Variante.** Der CSR-Offset wird mit Gewichten aus den Phase-1-Zentrenladungen des Modells
   verteilt (`REV_GFNFF_CHARGE_STATE_REF.md`, w_h aus Q_h). Der Fehler b2 + CSR enthält damit einen Term, der von der
   Modell-Ladungsverteilung abhängt, und dq enthält -q2. Die stärkere Zahl (0,68, p 1e-4) ist die verdächtigere. Maßgeblich ist
   b2: LOO 23,0 gegen 28,5 (0,81), p 0,0014-0,0020, und **ohne Carbanionen 0,87, p 0,010 (durchgefallen, n = 24)**.
2. **Carbanionen tragen b2.** Dort ist das ESP-Fit am schlechtesten bestimmt (q_mk bis -1,52 bei CH3-, Becke -0,69) und die
   Topologie am fragwürdigsten (CH3- als sp2 mit CN 2,77; HCC- und CN- mit dem Träger am Kettenende).
3. **Eine Messung, nicht vier.** mk, mk6, resp, CHELPG korrelieren mit r >= 0,99. Becke, Hirshfeld, IAO, Löwdin zeigen nichts
   oder gemischte Vorzeichen. Bei einem verfahrensunabhängigen Dichteeffekt wäre wenigstens die Richtung gemeinsam.
4. **Auswahl.** Bester von 72 an denselben 64 Spezies, Nachtest an denselben Daten mit gelockerter Regel (nur Anionen, 12 Tests).
   Kein Hold-out. Eine ehrliche Wahrscheinlichkeit lässt sich daraus nicht angeben; ich würde den Befund als "Hypothese mit
   Vorprüfung" führen, nicht als "bestätigt".
5. **Kationen: nichts** (R^2 0,00-0,04, n = 29), obwohl q2 dort weiter vom ESP abweicht (N in Ammonium: q2 -0,71..-0,20 gegen
   Hirshfeld +0,02..+0,07). Fehlende Multipole oder eine falsche Gauss-Breite träfen beide Vorzeichen. Die Asymmetrie spricht für
   einen Mechanismus der Überschusselektronen-Verteilung oder für einen Zufallsfund.
6. **Kein Transfer auf ein neues Element** (30,1 gegen 29,4): die Steigung wirkt nur um eine bekannte Elementkonstante herum.
7. **Größe.** Rest 23 bei Ziel 15; PH2- und NH2- bleiben unerklärt (-17 von -94, -9 von -72).
8. **CN erklärt schon einen Teil** (Element + CN 24,3; mit dq 22,6, b2, n = 60; F1.7 (iii)): der Zusatznutzen von dq über eine
   Größe, die das Modell hat, ist 2-4.

### 2.5 Konkurrierende Erklärungen, nach meiner Einschätzung geordnet

| Erklärung | Einschätzung | rechnungsfreie Prüfung |
|---|---|---|
| K1 Substituenten-Überstabilisierung: Modell-PA hängt zu stark von Zahl/Art der Nicht-H-Nachbarn ab; dq ist deren Stellvertreter | am wahrscheinlichsten (2.2) | S0, S2 |
| K2 ESP-Artefakt vergrabener Atome, das mit der Substitution mitläuft (Methyl-C positiv, Träger überladen) | wahrscheinlich Teil von K1 | S3 (Dipol statt Ladung) |
| K3 falscher linearer Term (chi, cnf, dxi) des Trägers relativ zu H/C im Anion | wahrscheinlich, ist die Modellseite von K1 | S1 (Termzerlegung), S4 |
| K4 mechanische Kopplung über CSR-Gewichte und -q2 in dq | sicher vorhanden, Größe offen | S2 (Zwei-Steigungs-Test) |
| K5 Anionengröße/Polarisierbarkeit als gemeinsame Ursache | in K1 enthalten; real ist der Effekt klein (Referenz 6-12) | S2 mit n_atoms |
| K6 Einzelpunkt auf fremder Geometrie: Bindungs-/Winkelterme der r2SCAN-3c-Geometrie, anders für A- und HA | möglich, 5-30 denkbar, ungemessen | S1 (gebundene Terme) |
| K7 Basis/Niveau der DFT-Dichte | unwahrscheinlich: PBE0 und wB97X-V unterscheiden sich um <= 0,066 (CHELPG) | erledigt (F1.6) |
| K8 fehlende Atomdipole/Polarisation als Energieursache | unwahrscheinlich für die Gasphasen-PA (2.1) | S3 trennt sie nicht von K1; siehe 2.6 |
| K9 Referenzfehler DLPNO, fehlende ZPE | zu klein für Spannweiten von 30-150 | keine nötig |

### 2.6 Welche einzelne Messung widerlegt am stärksten

- Rechnungsfrei: **S2**. Wenn innerhalb der Elemente der Fehler nach Herausrechnen von n_heavy (Zahl der Nicht-H-Nachbarn des
  Trägers, eine Atomgröße im Sinn der Designregel) nicht mehr mit dq korreliert (Permutations-p > 0,05), ist die ESP-Lesart
  widerlegt und K1 übrig. Wenn umgekehrt dq neben n_heavy, q2 und CN besteht, ist sie gestärkt.
- Mit kleiner Rechnung: Hold-out mit eingefrorenem b und eingefrorenen Elementkonstanten (Abschnitt 5, Stufe B).
- Nicht geeignet: weitere Ladungsschemata. Sie vermehren die Tests, nicht die Information.

## 3. Literatur (Frage 2)

Geprüft heißt hier: Suchzusammenfassung gesehen, Link vorhanden, Volltext nicht gelesen.

- **Elektronegativitätsausgleich überschätzt Polarisierbarkeit und Ladungsausbreitung.** EEM/QEq: Polarisierbarkeit wächst nahezu
  kubisch mit der Systemgröße (Exponent etwa 2,45 für Alkane); ACKS2 mildert das, bleibt aber in getesteten Umsetzungen
  superlinear (N^1,76) [L1, L2]. Das ist dieselbe Wurzel wie K1: Ladung fließt zu leicht über Bindungen. Für GFN-FF-EEQ selbst
  habe ich keine Messung gefunden; die Fragmentbedingung begrenzt es zwischen, nicht innerhalb von Fragmenten.
- **EEM scheitert an Antwortgrößen, SQE nicht** (Verstraelen-Gruppe, Silikate: EEM kann die Antwort auf äußere Felder nicht
  wiedergeben, SQE reproduziert die Trainingsdaten) [L3]. EEM/SQE werden dort wahlweise auf Hirshfeld-I-Ladungen oder auf
  ESP-Gitterdaten geeicht; Hirshfeld-I gilt als bester Kompromiss aus Übertragbarkeit und ESP-Güte [L3, L4].
- **Hirshfeld-Ladungen sind im Betrag zu klein und unterschätzen Dipole**; CM5 korrigiert das durch eine Abbildung, geeicht an
  614 Gasphasen-Dipolen [L5]. Folge für hier: ein an Hirshfeld-artige Ladungen angelehntes Modell hat gegen ESP-Ladungen immer
  ein dq mit festem Vorzeichen, für neutrale Moleküle genauso. dq < 0 ist deshalb kein Anionenbefund.
- **Woran die EEQ-Parameter geeicht sind:** (m) D4-EEQ (Caldeweyher et al. 2019, J. Chem. Phys. 150, 154122) an
  Hirshfeld-Ladungen auf Hybrid-DFT-Niveau; die Suche hat das nicht bestätigt [L6]. Projektintern stützt es F1.6 (q2 gegen
  Hirshfeld r 0,89-0,94 für N, O, S). GFN-FF selbst nennt als Fitziele Geometrien, Frequenzen und nichtkovalente Energien, keine
  Energien geladener Zustände [L7]; das deckt sich mit Q2a (Modell-EA des freien Halogenids 554-652 gegen 75-83).
- **ESP-Fits sind für vergrabene Atome schlecht konditioniert**, typischerweise Methyl- und Methylen-Kohlenstoffe; RESP dämpft
  das mit einer Strafe, das Problem ist ein Rangdefekt des Ausgleichsproblems [L8]. Das trifft genau die Atome, die dq hier bestimmen.
- **Ladungsabhängige Härte:** QEq-Varianten mit ladungsabhängiger Härte existieren (QEq-H; (m) Rappé/Goddard 1991 für
  Wasserstoff) [L9]. (m) Die exakte E(N)-Kurve ist stückweise linear (Perdew, Parr, Levy, Balduz 1982); eine Parabel mit
  chi = (IE + EA)/2 und J = IE - EA trifft die ganzzahligen Zustände, GFN-FFs chi und gam sind nicht so gewählt.
- **Bindungskapazität:** EEQ-BC (Grimme-Gruppe, 2025) begrenzt den künstlichen Ladungstransfer des einfachen EEQ [L10]; ob es
  Anionen-PA verbessert, habe ich nicht gefunden.
- **Gauss-verschmierte Ladungen, Ladungspenetration, Atomdipole:** fluktuierende Ladungen plus fluktuierende Dipole mit
  Gauss-Verteilungen sind etabliert (FQFmu) [L11]; Penetrationskorrekturen betreffen kurze Abstände zwischen Molekülen.
  Für die Energie eines isolierten Ions sind sie nach meinem Wissen (m) nachrangig.
- **Zur Frage "lädt EEQ Anionen zu schwach, ist die Selbstenergie von Anionen falsch":** einen belastbaren Benchmark dazu habe
  ich nicht gefunden (Suche ohne Treffer) [L12]. Bekannt ist nur das Allgemeine: QEq gibt gebrochene Ladungen bei Dissoziation
  und überverteilt Ladung. Diese Lücke ist echt, nicht durch (m) zu füllen.
- **Gasphasenacidität und Alkylgruppen:** Alkylgruppen stabilisieren Anionen in der Gasphase über Polarisierbarkeit
  (Brauman, Blair 1968) [L13]. Der reale Effekt ist klein, in den hiesigen DLPNO-Daten 6-12 je Reihe; das Modell macht daraus 8-121.
- **ESP am Ort des Protons und PA:** das "proton potential model" schätzt die PA aus dem Potential am Protonierungsort plus
  einem Relaxationsterm [L14]. Das stützt, dass eine ESP-gerechte Ladung am Träger mit der PA zusammenhängt, sagt aber nichts
  darüber, ob ein Kraftfeld ohne diesen Term darüber korrigierbar ist.

## 4. Rechnungsfreie Schritte (Frage 3), in dieser Reihenfolge

Bestand geprüft (10.12.): `_q0_orca/jobs/C10_*` enthält für alle 64 Ionen `inp.gbw`, `inp.densities`, `inp.vpot` (ORCA-CHELPG-
Gitter mit Potential, z. B. 3683 Punkte bei CN-) und `inp.property.txt` mit dem SCF-Dipol (Ursprung Massenschwerpunkt);
`D10_*` (wB97X-V) hat 64 `gbw`. `_q0_orca/f18/<job>/` enthält nur noch `charges_f18.json`: **die MK-Punktsätze und
-Potentiale sind nicht mehr vorhanden**; ein ESP-Vergleich geht ohne neue Rechnung nur auf dem CHELPG-Gitter. Die Terme der
curcuma-Energie der 64 Paare sind nicht gespeichert (f14 hält nur PA, q1, q2, CN; f15 hält A_ii, alpeeq, gameeq der Ionen).

| Nr. | Schritt | braucht | Aufwand | entscheidet |
|---|---|---|---|---|
| S0 | Varianzzerlegung: innerhalb der Elemente Varianz von PA_Modell, PA_DLPNO und Kovarianz, je Rolle und Variante | f14-Tabelle | 1 h | ob der Regressand eine Modellgröße ist (2.2, bisher n = 2-3 je Reihe abgelesen) |
| S2 | Konfundierung: err = c(Element) + Kombinationen aus n_heavy, n_H am Träger, n_atoms, q2, CN, dq; Zwei-Steigungs-Test err = c + b1 q_ESP + b2 q2 mit Test b1 = -b2; partielle Permutation von dq bei festem n_heavy | f14, f15, f18, Geometrien in `result.json` | 0,5 d | ob dq über Modellgrößen hinaus etwas trägt (K1, K4, K5) |
| S3 | Verfahrensfreie Größe statt ESP-Ladung: (a) Dipol des Ions bezogen auf das Trägeratom, DFT (aus `inp.property.txt`, Ursprung umgerechnet) gegen Punktladungen q2; Fehlerprojektion auf die Achse Träger -> Ladungsschwerpunkt des Rests; (b) RRMS des Potentials der q2-Punktladungen auf dem CHELPG-Gitter (`inp.vpot`), dazu dieselbe Zahl für Hirshfeld- und CHELPG-Ladungen als Unter-/Obergrenze | C10-Dateien, f15 | 0,5 d | ob das Signal ohne schlecht bestimmte Einzelladungen besteht (K2) |
| S4 | Modell-Antwortgrößen aus der vorhandenen EEQ-Matrix: A aus alpeeq, gameeq, Geometrie nachgebaut (A_ij = erf(r/sqrt(alp_i + alp_j))/r, A_ii = gam_i + sqrt(2/pi)/sqrt(alp_i)); daraus molekulare Härte 1/(1^T A^-1 1) und Anteil des Trägers an zusätzlicher Ladung (A^-1 1)_i/(1^T A^-1 1); gegen err und gegen n_heavy | f15, Geometrien | 0,5 d | ob die Überstabilisierung die zu schnell fallende Molekülhärte ist (K1/K3) |
| S5 | Fehlerdefinitionen: ohne Carbanionen, ohne delokalisierte Anionen (HCOO-, N3-, NCO-, NO2-, SCN-, CH2CN-, CH3COCH2-), nur b2, Fehler relativ zum Hydrid des Elements | f14, f19 | 2 h | Robustheit; kein neuer Test, nur Berichtszeilen |
| S1 | Termzerlegung der Modellenergie für A- und HA (Bindung, Winkel, Repulsion, E_lin, E_hard, E_pair, CN-Anteil), Differenz je Paar gegen err | **128 curcuma `-sp -verbosity 2`, Sekunden, keine ORCA-Rechnung; ist eine Rechnung im Wortsinn, braucht die Freigabe** | 0,5 d | welcher Term die Spannweite der Modell-PA trägt (K3, K6); wichtigster Schritt für die Hauptarbeit |

Nicht empfohlen: MK-Potentiale neu erzeugen (bringt gegenüber dem CHELPG-Gitter nichts Neues, r >= 0,99); weitere Schemata;
Regression gegen den "Gauss-Breiten-Beitrag" allein (alp geht über ff qa nur für C, N, Gruppe 6 und 7 ladungsabhängig ein und ist
innerhalb eines Elements nahezu eine Funktion von q1, das F1.5 schon ohne Wirkung geprüft hat).

## 5. Auftrag an den Opus-Agenten (Frage 4), kopierbar

```
AUFTRAG F1.10: Prüfung der ESP-Ladungshypothese an vorhandenen Daten (Stufe A), danach nur auf Freigabe Stufe B/C.
Sprache der Dokumentation Englisch (docs/), Bericht an den Orchestrator Deutsch, höchstens 40 Zeilen, Zahlen als Tabellen.
Lies zuerst: docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md (F1.4-F1.9),
/home/conrad/src/curcuma_branches/revgfnff/_agent_artifacts_2026-11-18/fable_esp/F.md (Abschnitte 2 und 4),
test_cases/revgfnff_q2b_evb/f17_ref_charge_explains.py und f19_esp_charge_error.py (LOO- und Permutationscode wiederverwenden).

DATEN (nur lesen): test_cases/revgfnff_q2b_evb/f14_species_table.json, f15_descriptors.json, f16_ref_charges.json,
f18_ref_charges2.json; ../_q0_orca/jobs/<ion_job>/result.json (Geometrie), ../_q0_orca/jobs/C10_<ion_job>/inp.vpot und
inp.property.txt. Primärvariante ist b2 (ohne CSR); b2 + CSR nur als Nebenzeile, weil der CSR-Offset mit Modellladungen
gewichtet ist. Primärrolle Anionen (n = 35, 31 vorhersagbar); Kationen als Kontrolle in jeder Tabelle.

STUFE A (keine ORCA-, keine curcuma-Läufe; nur numpy auf vorhandenen Dateien). Skript f110_esp_followup.py, Ausgabe .json/.out
im selben Verzeichnis. Hypothesen und Kriterien sind fest; ändere keines nach Sicht der Daten, ohne es im selben Satz zu sagen.
 A0 Varianzzerlegung je Element und Rolle: var(PA_model), var(PA_DLPNO), cov, Anteil var(PA_model)/var(err). Nur Bericht.
 A1 (H_conf, Haupttest 1) Deskriptor n_heavy = Zahl der Nicht-H-Nachbarn des Trägeratoms (Bindung aus f15 'bonds').
    Modelle: M0 c(Element); Mn c + s n_heavy (eine globale Steigung); Md c + b dq_mk6; Mnd c + s n_heavy + b dq_mk6.
    LOO innerhalb des Elements wie F1.9. Test: Permutation von dq innerhalb (Element, n_heavy)-Zellen, 20000, Statistik =
    LOO-MAD(Mnd) - LOO-MAD(Mn). 'dq trägt über n_heavy hinaus' wenn p < 0,0125 UND LOO-MAD(Mnd) <= 0,90 LOO-MAD(Mn).
 A2 (H_dip, Haupttest 2) Verfahrensfreie Größe: Dipol des Ions um das Trägeratom, mu_site = mu_COM + Q (R_COM - R_site),
    aus inp.property.txt; Modell: Summe q2_i (r_i - r_site). x_dip = Projektion von (mu_DFT - mu_Modell) auf die
    Einheitsrichtung Träger -> Schwerpunkt der übrigen Atome, in e*Angstrom. Kontrolle vorab: derselbe Ausdruck mit
    CHELPG-Ladungen muss mu_DFT auf 0,05 e*Angstrom treffen (sonst Vorzeichen/Ursprung falsch, stoppen).
    Modell c + b x_dip, LOO, Permutation innerhalb Element, 20000. 'besteht' wenn p < 0,0125 UND LOO/M0 <= 0,85.
 A3 (H_esp, Haupttest 3) RRMS des Potentials der q2-Punktladungen auf dem ORCA-CHELPG-Gitter (inp.vpot), dazu RRMS für
    Hirshfeld- und CHELPG-Ladungen. Modell c + b RRMS(q2), gleiche Auswertung, gleiche Schwelle.
 A4 (H_hard, Haupttest 4) EEQ-Matrix aus alpeeq, gameeq und Geometrie nachbauen (Formeln in F.md Abschnitt 4, S4; Kontrolle:
    A_ii gegen f15 'Aii' auf 1e-5). eta_mol = 1/(1^T A^-1 1), f_site = (A^-1 1)_site/(1^T A^-1 1). Modelle c + b eta_mol und
    c + b f_site (zwei Zeilen, als EIN Test gezählt: die bessere gilt, Schwelle dafür halbiert auf p < 0,00625).
 A5 Zwei-Steigungs-Test (Bericht, kein gezählter Test): err = c + b1 q_mk6 + b2 q2; b1, b2, Bootstrap-Intervall von b1 + b2
    (2000 Züge innerhalb der Elemente). Liest sich als: dq-Form gerechtfertigt nur, wenn 0 im Intervall liegt.
 A6 Robustheitszeilen für A1-A4: ohne Carbanionen; ohne die sieben delokalisierten Anionen; b2 + CSR; Kationen.
 Mehrfachtests: 4 gezählte Haupttests, Bonferroni 0,05/4 = 0,0125; alles andere ist als post hoc zu kennzeichnen.
 Stichprobengröße in jeder Zeile. Effektive Testzahl (Korrelation der vier x innerhalb der Elemente) mit angeben.
 Lesart der Ergebnisse (vorab festgelegt):
  - A1 fällt durch (dq trägt nicht über n_heavy hinaus): ESP-Lesart verworfen, Befund = Substituenten-Überstabilisierung.
  - A1 besteht, A2 und A3 fallen durch: Signal hängt an den ESP-Einzelladungen, als Artefakt führen, keine Stufe C.
  - A1 und (A2 oder A3) bestehen: Hypothese gestützt, Stufe B beantragen.
  - A4 besteht unabhängig davon: Kandidat für Stufe C ist die Molekülhärte, nicht dq.

STUFE A' (nur nach ausdrücklicher Freigabe durch den Betreiber; 128 curcuma -sp, Sekunden, release_m, frisches Verzeichnis je
Struktur, keine topo.json-Wiederverwendung): Termzerlegung (-verbosity 2) für A- und HA aller 64 Paare, Differenz je Term,
je Element die Spannweite je Term und r mit err; Coulomb-Aufteilung E_lin/E_hard/E_pair wie in reactant_decomposition.py.
Ausgabe: je Element der Term mit der größten Spannweite. Kein Fit.

STUFE B (nur auf Freigabe; ORCA, geschätzt < 1 Kernstunde nach dem Maßstab von F1.4, Schätzung nicht gemessen): Hold-out.
 Vor dem ersten Job in eine Datei schreiben und committen lassen: Speziesliste (Vorschlag 14 Anionen, je Element C, N, O, S, P
 zwei bis drei: Ethyl-/Isopropyl-substituierte Träger, ein fluorierter, ein Silyl- oder Vinyl-Substituent; keine Spezies, die
 schon in f14 steht), die eingefrorenen Werte b und c(Element) aus den 35 Anionen, das beste x aus Stufe A, die Vorhersage je
 Spezies. Protokoll wie F1.4 (r2SCAN-3c Opt+Freq, DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO, PBE0/def2-TZVPD für x).
 Kriterium: MAD(Vorhersage mit x) <= 0,85 MAD(nur Elementkonstante) UND Vorzeichen von b im Hold-out-Fit gleich.
 Verfehlt: Hypothese als widerlegt in Q2A eintragen, keine Stufe C.

STUFE C (nur wenn A und B tragen; Opt-in-Schalter, Standard aus, Designregel: Parameter je Element oder Elementpaar):
 Ein Modellversuch, eine Größe, höchstens ein Parameter je Element für C, N, O, P, S, vorab aus Stufe A'/A4 gewählt:
  C-a Zusatz zur Härte des Trägers im anionischen Fragment (gam_Z, nur wirksam bei Fragmentladung < 0), oder
  C-b Korrektur des linearen Terms (cnf_Z bzw. chi_Z) im anionischen Fragment.
 Kein Term, der dq oder eine DFT-Ladung als Eingang braucht. Fit auf 2/3 der Anionen (Aufteilung vor dem Fit per Seed
 festgelegt), Prüfung auf 1/3 plus Stufe-B-Spezies.
 Messkriterien: Anionen-LOO-MAD b2 <= 20 (von 28,5); Spannweite je Element nicht größer als vorher; Kationen unverändert auf
 1e-6; neutrale Strukturen bitgleich (md5 Energie und Gradient, 3 Strukturen); FD-Gate der zusammengesetzten Fläche auf 8
 geladenen Strukturen; AHB21, CHB6, IL16, PA26, PArel, BH76 je nicht schlechter als +1.
 Abbruch: zwei Parameter mit entgegengesetztem Vorzeichen zwischen Fit-Hälften, oder IL16/AHB21 schlechter als +1, oder
 Hold-out-MAD > 0,9 der Ausgangszahl. Dann zurückbauen (git checkout), Befund dokumentieren.

NICHT TUN: keine weiteren Ladungsschemata; kein Fit je funktioneller Gruppe oder je Fragmentklasse; keine Summen über
Gruppen aus >= 3 Atomen als Deskriptor; b2 + CSR nicht als Primärvariante; keine Änderung von Kriterien nach den Daten;
keine src-Änderung in Stufe A/A'/B; kein git commit; keine ORCA- oder curcuma-Läufe ohne Freigabe; keine Netzabfragen;
Log- und JSON-Dumps nicht in den Bericht. Statussymbole nur 🤖 ⚙️, nie TESTED/APPROVED.
DOKUMENTATION: Abschnitt F1.10 in docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md (höchstens 40 Zeilen), eine Zeile
AIChangelog.md, Zeile in der Roadmap-Tabelle 2a. Aufwand Stufe A 1,5-2 Tage, A' 0,5 Tag, B 1 Tag plus Rechnung, C 3-5 Tage.
```

### Rangfolge der Alternativen, falls die Hypothese fällt

1. **Ladungszustand nicht im Kraftfeld modellieren.** PA, EA und Protonentransfer-Bilanzen kommen aus gfn2 oder einem
   Delta-Term; revgfnff liefert die glatte Fläche bei festem Ladungszustand. Begründung: die Modell-EEQ ist an Ladungen, nicht an
   Energien geladener Zustände geeicht (Q2a, [L7]); vier Versuche (Elementkonstante, E_Z(q), Paarkonstante, Referenzladungen) sind
   an denselben 64 Spezies gescheitert. Kosten: keine Entwicklung, aber RWP-Q verliert das PA-Ziel.
2. **Bindungskapazität (SQE-`vanishing` bzw. EEQ-BC-Idee) auf die Ladungsausbreitung im Anion anwenden.** Das ist die in der
   Literatur etablierte Antwort auf Überdelokalisierung [L1, L3, L10] und erfüllt die Designregel (Elementpaar-Parameter). Risiko:
   bei Härte 0 an intakten Bindungen ändert sich im Anion nichts; ein Hebel entsteht erst mit endlicher Härte an intakten
   Bindungen des geladenen Fragments, und die hat in STAGE2 neutrale Sätze um Dutzende kcal/mol bewegt. Aufwand 1-2 Wochen.
3. **Element x Valenzzustand-Abschluss aus dem Modell selbst** (Q2a "Consequence", T4-Typ): fängt die Elementkonstante, nicht die
   Substituentenabhängigkeit; nur zusammen mit 2 sinnvoll.
4. **Atomdipole/Polarisation.** Richtig für Außenfelder, Komplexe, Solvatation (dort wäre die ESP-Lesart physikalisch
   einschlägig, die Daten dazu fehlen: eingebettete Referenz mit Wasser oder Gegenion). Für die Gasphasen-PA einzelner Ionen
   erwarte ich wenig (m). Aufwand L, neuer Parametersatz.
5. **Ladungsabhängige Gauss-Breite/Härte neu eichen.** Trifft jede neutrale Struktur (alpeeq und gam bestimmen alle Ladungen);
   faktisch ein Refit der EEQ. Zuletzt.

## 6. Quellen

Geprüft (nur Suchzusammenfassung, Volltext nicht gelesen):
- [L1] Übersicht Interatomare Potentiale, QEq-Polarisierbarkeit: https://arxiv.org/pdf/2204.09563
- [L2] Shadow-MD für ein Ladungs-Potential-Ausgleichsmodell (QEq 2,45, ACKS2 1,76): https://arxiv.org/pdf/2502.09602
- [L3] Verstraelen et al., EEM/SQE für Silikate, Eichung an Hirshfeld-I oder ESP-Gitter: https://core.ac.uk/download/55849294.pdf
- [L4] MBIS, Verstraelen et al.: https://ar5iv.arxiv.org/html/1608.05556
- [L5] CM5, Marenich, Jaramillo, Kelly, Cramer, Truhlar: https://experts.umn.edu/en/publications/charge-model-5-an-extension-of-hirshfeld-population-analysis-for-/
- [L6] EEQ-Modell, Parametrisierung 2019 (Fitziel dort nicht genannt): https://tad-multicharge.readthedocs.io/en/latest/modules/model/eeq.html
- [L7] GFN-FF, Spicher, Grimme 2020: https://pmc.ncbi.nlm.nih.gov/articles/PMC7267649 ; https://xtb-docs.readthedocs.io/en/latest/gfnff.html
- [L8] Punktladungs-Fit als inverses Problem, schlechte Konditionierung: https://arxiv.org/pdf/1508.07033v3
- [L9] Dissoziationskatastrophe fluktuierender Ladungen, QEq-Varianten: https://arxiv.org/pdf/0812.1543
- [L10] EEQ-BC, Bindungskapazität: https://chemrxiv.org/engage/chemrxiv/article-details/67c8228e81d2151a02276c23
- [L11] Fluktuierende Ladungen und Dipole (FQFmu): https://arxiv.org/pdf/1906.03862
- [L12] Suche nach EEM/QEq-Genauigkeit für Ionen ohne einschlägigen Treffer; nächster Bezug: https://link.springer.com/article/10.1186/1758-2946-5-18
- [L13] Gasphasenacidität von Alkoholen: https://chem.libretexts.org/Bookshelves/Organic_Chemistry/Supplemental_Modules_(Organic_Chemistry)/Alcohols/Properties_of_Alcohols/Acidities_of_Alcohols
- [L14] Protonenpotential-Modell: https://apps.dtic.mil/sti/tr/pdf/ADA342895.pdf

Gedächtnis (m), ungeprüft: Fitziel der D4-EEQ (Hirshfeld); Rappé/Goddard 1991 (ladungsabhängige Härte für H); Perdew, Parr,
Levy, Balduz 1982 (stückweise lineare E(N)); Mortier 1986; Nistor et al. 2006 (SQE); Verstraelen et al. 2013 (ACKS2); Bayly
et al. 1993 (RESP); Brauman, Blair 1968 (Originalarbeit); Einschätzung zu Atomdipolen und Gasphasen-PA.

Grenzen dieses Gutachtens: keine eigene Rechnung, die Lesart in 2.2 beruht auf vier Reihen mit n = 2-3; die Herleitung in 2.3
ist ein Zwei-Zentren-Modell, keine Analyse der vollen EEQ; FABLE_REVIEW_ML_A/B und STAGE2 nicht vollständig gelesen; die
Literatur ist über Suchzusammenfassungen belegt, kein Volltext; menschliche Prüfung steht aus.
