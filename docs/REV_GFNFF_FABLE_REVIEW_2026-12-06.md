# Review: Ladungsmodell (RWP-Q) und Gesamtprogramm revgfnff

Fable-Agent, 6.12.2026, HEAD 07cdc89e. Wissensbasierte Überprüfung: keine Rechnung, kein Netzzugriff, kein Code
gelesen ausser drei grep-Zählungen. 🤖 AI-generated, nichts hier ist gemessen oder TESTED. Literaturangaben stammen
ausnahmslos aus dem Gedächtnis und sind nicht nachgeschlagen; wo ich mir bei Autoren/Jahr nicht sicher bin, steht
"ungeprüft" direkt dabei. Zahlen aus dem Repo tragen ein Dateikürzel:

WP = REV_GFNFF_REACTIVITY_WP_2026-12-05.md, S2 = REV_GFNFF_STAGE2.md, R3 = REV_GFNFF_RWP3_SN2_2026-12-05.md,
R3B = REV_GFNFF_RWP3B_2026-12-05.md, R2 = REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md, LS = REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md,
LR = REV_GFNFF_LEVER_SEARCH_REACT_2026-11-28.md, FS = REV_GFNFF_FRAG_SOFT_CHARGE.md, CSR = REV_GFNFF_CHARGE_STATE_REF.md,
ENS = REV_GFNFF_REACT_FRAG_ENSEMBLE.md, REG = REV_GFNFF_EEQ_PHASE2_REG.md, RP = REV_GFNFF_REACT_PATHS_2026-11-19.md,
SD = REV_GFNFF_SIGMA_DEPTH_CV_2026-11-20.md, DR = REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md, RM = REV_GFNFF_ROADMAP.md.
Nur teilweise gelesen: S2 (vollständig), DR (Abschnitte 0 und 6), RM (bis Zeile 170), CSR/ENS/REG (jeweils die ersten
80-90 Zeilen), R2 (Kurzantwort), GFNFF_REACT_TOPOLOGY.md (nur Gliederung).

## 0. Kurzbriefing (Empfehlung zuerst)

1. **Kein sechster kappa_Z-Fit und kein neues Ladungsmodell von aussen (ACKS2, QTPIE, EEQ_BC) als nächster Schritt.**
   Die fünf Fits haben das Modell nie an seinem eigentlichen Ziel geprüft; drei scheiterten an Harness-Fehlern, zwei an
   einem Ziel (Cl2-/F2-), das der Betreiber vorher zum Nicht-Ziel erklärt hatte und dessen Referenz falsch war.
2. **Die SN2-Stufen sind kein Ladungsmodell-Problem.** Stufe B ist ladungsunabhängig (Bond, Repulsion, Winkel; R3),
   Stufe A ist die Energiedifferenz zweier vollständiger Topologiebeschreibungen. Der Akzeptanztest "grösster
   Nachbarsprung <= 10" in RWP-Q (WP) misst die Bindungswahrnehmung mit, die kein Ladungsmodell ändern kann.
3. **Was fehlt, ist ein Standardbaustein, kein exotisches Modell:** energiebasierte Mischung der Beschreibungen
   (EVB-Kopplung) statt geometrischer Gewichte, plus Zustandsoffsets (das ist CSR). Soft-Schalter (Leitwert c) und
   SQE `vanishing` (Härte kappa0 (1-b)/b) sind dasselbe Modell in zwei Implementierungen (kappa = 1/c); sie gehören
   zu einem Paar-Kapazitätsmodell auf einer geometrischen Paarmenge zusammengeführt.
4. **Zuerst Daten.** Ein r2SCAN-3c-Hold-out für geschlossenschalige anionische SN2- und Protonentransfer-Scans ist
   lokal erzeugbar und durch Roadmap-Entscheidung 1 (RM) gedeckt. Die Forderung nach DLPNO-CCSD(T)/CBS (WP) ist bei
   Fehlern von 17 bis 96 kcal/mol (R3) überspezifiziert und blockiert die Arbeit.
5. **Delta-ML ist nicht "für die letzten Prozent", sondern der realistische Weg zu quantitativen Barrieren**, aber nur
   systemspezifisch (Grössenordnung 10^3 bis 10^4 Punkte je Reaktionsfamilie). Dafür zählt Glattheit und Robustheit
   der Basis mehr als ihre Barrierengenauigkeit; das verschiebt die Prioritäten (RWP8, RWP10 vor RWP1/RWP5/RWP9).

## 1. Ladungsmodell (RWP-Q)

### 1.1 Was die Literatur anbietet

| Modell | vermeidet Fragmententscheidung? | bekannte Schwächen | Passung zu GFN-FF ohne Refit |
|---|---|---|---|
| EEM / QEq (Mortier 1986; Rappé, Goddard 1991), ReaxFF-Praxis | ja (eine Gesamtladungsbedingung) | gebrochene Ladungen bei Dissoziation, Ladungstransfer über beliebige Abstände, Polarisierbarkeit wächst überlinear mit der Kettenlänge; in ReaxFF mit Abschirmung/Taper nur gemildert | formal identisch zur EEQ ohne Fragmente; genau der Fall, den GFN-FF mit der Fragmentbedingung abschaltet (R3B: Ein-Gruppen-Beschreibung am TS um ~25 (Cl) bis ~95 (F) überbunden) |
| EEQ mit Fragmentbedingung (GFN-FF, Spicher/Grimme 2020; molekülweise Bedingung auch in CHARMM-FQ-artigen Feldern, ungeprüft) | nein, das ist der Status quo | diskrete Entscheidung, ganzzahlige Ionen (IL16 71,05, LS) | Referenz |
| SQE / split charge (Nistor, Polihronov, Müser, Mosey 2006), abstandsabhängige Bindungshärte (Mathieu 2007, ungeprüft) | ja, wenn die Paarmenge geometrisch ist | Paarmenge und Referenzladung q0 müssen definiert werden; endliche Bindungshärte in intakten Molekülen verändert neutrale Elektrostatik (S2: IL16 +58,6 bei globalem kappa 0,5 in `inverse`) | gut in der Form mit Härte 0 bei b = 1: dann exakt EEQ im intakten Molekül (S2: `vanishing` kostet IL16 +0,05) |
| Bond-capacity-Modell (Poier, Jensen 2019, ungeprüft); EEQ_BC der Grimme-Gruppe (Froitzheim, Müller, Hansen, Grimme 2025, Autoren/Jahr ziemlich sicher, Details ungeprüft) | ja; Kapazität fällt mit dem Abstand auf 0 | eigener Parametersatz; Platzierung der Nettoladung braucht einen Zusatz (Detail von EEQ_BC nicht sicher erinnert) | EEQ_BC ist konzeptionell der Nachfolger der D4-EEQ, aber ein neuer Parametersatz für alle Elemente: alle ladungsabhängigen GFN-FF-Parameter (Phase 1) verschöben sich, faktisch ein globaler Refit |
| ACKS2 (Verstraelen, Ayers, Van Speybroeck, Waroquier 2013) | ja | 2N+2 Unbekannte, indefinites System; Parameter für die Antwortmatrix X_ij fehlen; braucht ebenfalls Referenzladungen q0 | mathematisch nahe an SQE mit abstandsabhängiger Weichheit; kein Zusatznutzen gegenüber der Zeile darüber |
| QTPIE (Chen, Martínez 2007) | ja, ohne neue Variablen (nur die rechte Seite ändert sich) | Polarisierbarkeitsskalierung bleibt falsch; verändert Ladungen auch im intakten grossen Molekül (ferne Atome gleichen nicht mehr aus) | kein exakter EEQ-Grenzfall im Gleichgewicht: jede neutrale Struktur ändert sich, Regel A/B für alle 52 Sätze neu |
| Charge-transfer-Energieterme polarisierbarer Felder (AMOEBA+, SIBFA; ungeprüft im Detail) | umgehen die Frage: Ladungen bleiben, CT ist ein Paar-Energieterm | kein Ladungsfluss, also keine Reaktion der übrigen Elektrostatik | das ist `rev_excess_mode harris` (S2): bereits gebaut, für X2- |
| ML-Ladungen (PhysNet, AIMNet2; 4G-HDNNP = QEq mit gelernter Elektronegativität, erbt die QEq-Schwächen) | ja | Trainingsdaten (Ladungen, Dipole) nötig; Extrapolation | globaler Ersatz, kein Aufsatz |
| EVB / MS-EVB (Warshel, Weiss 1980; Schmitt, Voth 1998/99) | behält diskrete Zustände, mischt sie über die Energie | Kopplung je Reaktionsklasse zu kalibrieren; Zustandszahl wächst (MS-EVB: Zustandssuche mit Abschneiden) | hoch: die Ensemble-Varianten (ENS) sind bereits diabatische Zustände, es fehlt nur die Kopplung |

Zwei Punkte, die für alle Zeilen gelten und in WP nicht stehen:

- **Kein Modell vermeidet die Frage, wo die ganze Ladung bei getrennten Fragmenten sitzt.** SQE und ACKS2 brauchen
  q0, das Kapazitätsmodell eine Nettoladungsregel. Die Natur entscheidet das über Energien (EA/IP). Das einzige
  kontinuierliche Verfahren ist der Energievergleich der Platzierungen, also das, was das Ensemble tut, und der
  setzt vergleichbare Ionenenergien voraus.
- **Die EEQ-Parameter von GFN-FF sind an Ladungen angepasst, nicht an Energien geladener Zustände.** Deshalb ist
  F- + H2O -> HF + OH- -141,5 statt +20,8 (CSR) und CH3F + OH- -> CH3OH + F- +157 daneben (R3). Kein Tausch des
  Ladungsmodells behebt das; dafür braucht es Offsets je Ladungsträger (CSR, in EVB-Sprache der Gasphasen-Shift).
  R3 sagt selbst: bei perfektem TS bliebe die 16-Reaktionen-MAD bei 29,0 statt 34,2.

### 1.2 War das SQE-Scheitern ein Modell- oder ein Datenproblem?

Überwiegend Daten und Harness, dazu ein Konstruktionsfehler, der nicht das Modell selbst betrifft:

- Fits 1-3 scheiterten an Fremdursachen (CHB6-Residuen ~+3000 aus einem Stufe-1-Fehler, PX13 fälschlich als
  anionischer Satz), Fit 4 an einer Wertung, die zu 94 % von 4 unphysikalischen Frames bestimmt war, Fit 5 an fehlendem
  Hebel unter der `uniform`-Regel (alles S2). Keiner dieser Befunde ist eine Aussage über SQE.
- Kalibrierziel waren Cl2-/F2-: 2c-3e-Radikalanionen, für jedes klassische Ladungsmodell der ungünstigste Fall, nach
  RM-Entscheidung 6 (12.9.) "report, not target", und mit einer r2SCAN-3c-Referenz, die 32 % bzw. 46 % zu tief lag
  (S2). kappa_Cl 0,85 ist auf den falschen Wert -41,5 geeicht (S2) und wurde am 6.12. trotzdem als Prüfwert benutzt (WP).
- Seit dem 22.9. hat sich das Modell geändert (`mu`-Regel mit tau, `vanishing`, `group_pairs_only`, am 13.11. der
  Fehler, dass kappa in jeder Ensemble-Variante als 0 ankam; S2). **Mit dem heutigen Modellstand ist nie gefittet
  worden.** "Fünf Fits ohne kappa_Z" ist ein Befund über den Stand vom 22.9.
- Der echte Modellbefund ist einer: ein globales kappa > 0 in der Form kappa0/b ist eine Umparametrisierung aller
  Bindungen (S2). Das ist aus der SQE-Literatur zu erwarten und wird durch eine bei b = 1 verschwindende Härte
  vermieden. Per-Element-kappa_Z ist die falsche Parametrisierung der richtigen Idee: die Form kappa(b) trägt, nicht
  der Elementwert, und mit 4 TS (R3) ist höchstens ein Parameter bestimmbar.
- Der Konstruktionsfehler: die SQE-Paarmenge ist die wahrgenommene Bindungsliste (S2). Am SN2-TS sind das drei
  Pass-1-Fragmente mit einer einseitigen Pass-2-Bindung (R3); die Paarmenge erbt also genau die diskrete Entscheidung,
  die SQE ersetzen sollte. Der Test vom 6.12. (Sprung Cl 26,9 -> 40,7/56,0, WP; n = 2 Scans, ein kappa-Satz) konnte
  deshalb nicht positiv ausfallen und sagt über das Modell nichts.

**"ACKS2-ähnlich" ist nicht der bessere Weg.** ACKS2 fügt keine atomare Polarisation hinzu (keine Dipole), sondern die
nichtlokale Kohn-Sham-Antwort; das entspricht einer Bindungsweichheit zwischen Paaren. Gegenüber SQE auf geometrischer
Paarmenge bringt es das doppelte, indefinite Gleichungssystem und einen Parametersatz, den es für GFN-FF nicht gibt.
**kappa als Funktion der Bindungsordnung: ja; der Elektronegativitätsdifferenz: nein.** Die Differenz steckt bereits
im Antrieb (rechte Seite -B^T(A q0 - chi), S2); eine zweite Abhängigkeit wäre ein zusätzlicher, mit n = 4 nicht
bestimmbarer Parameter.

### 1.3 Empfehlung

Stufenplan; jede Stufe hat ein eigenes Abbruchkriterium.

- **Q0, Daten (S, Sonnet + Rechenzeit):** r2SCAN-3c-Scans für [X-CH3-Y]- mit X, Y aus F, Cl, Br, OH, CN, SH
  (symmetrische Streckung und je ein relaxierter Pfad), mikrosolvatisierte F-/OH-/H3O+-Transferprofile; aus allen
  vorhandenen und neuen ORCA-Ausgaben Hirshfeld-Ladungen und Dipole mitschreiben. Vorprüfung: r2SCAN-3c gegen die
  vier BH76-TS (intrinsischer Fehler I wie in R3). Weicht I um mehr als 10 kcal/mol ab, taugt r2SCAN-3c hier nicht.
- **Q1, Zusammenführen (M, Opus, 3-5 Agententage):** ein Paar-Kapazitätsmodell: Paarmenge = alle Paare mit
  kontinuierlicher Bindungsordnung b > bmin (keine Wahrnehmung), Härte kappa0 (1-b)/b mit einem globalen kappa0,
  Gruppen nur noch als q0-Platzierung. Soft-Schalter und SQE-Sonderpfade entfallen dafür. Phase 1 bleibt unverändert.
- **Q2, energiebasierte Platzierung (M bis L, 1-2 Wochen):** Zwei-Zustands-Mischung der Platzierungs- und
  Bindungsvarianten über den unteren Eigenwert mit Kopplung H12(b) statt geometrischem Gewicht; CSR als Diagonal-Offset.
  Erst hier wird die Stufenhöhe selbst angegriffen (am symmetrischen TS liegt der Eigenwert um |H12| unter dem Mittel).
- **Nicht jetzt:** EEQ_BC-Port (L, 3-6 Wochen, faktisch Refit), ACKS2 (L), QTPIE (jede neutrale Struktur ändert sich).

Aufwand gesamt Q0-Q2: grob 3-4 Wochen Agentenarbeit plus 2-3 Tage Rechenzeit auf 16 Kernen (Schätzung, nicht gemessen).

### 1.4 Akzeptanztests

Mit lokal vorhandenen Daten:

1. Treue: Q1 bei intakter Topologie (alle b der gebundenen Paare ~1) gegen `eeq` auf den 2972 Harness-Strukturen;
   neutrale Gleichgewichtsstrukturen <= 1e-8 Eh. Der Wert muss gemessen werden: S2 nennt b = 0,97 an der
   Gleichgewichtsbindung, damit ist die Härte dort nicht exakt 0. Fällt das durch, braucht die Form ein Plateau.
2. FD-Gate der zusammengesetzten Fläche auf den R3B-Scans und 8 geladenen Strukturen.
3. Dissoziation: Ladung des Halogenids in Cl-...CH3Cl und der Ionen in einem IL16-Paar bei 3, 5, 8 A; Soll: ganze
   Ladung auf +-0,02 e ab 5 A. Wasserdimer: Transfer <= 0,03 e.
4. Ionensätze nicht schlechter als B1s + 1: AHB21 8,75, CHB6 2,41 (R3), IL16 71,05 (LS), WATER27.
5. BH76 SN2 intrinsisch: mittleres |I| <= 20 (B1s 10,96 in-sample, ohne Schalter 67,37; R3). Bewusst lockerer als
   B1s, weil c0 = 1 auf dem Plateau zwischen den Stufen geeicht ist.
6. Stufentest getrennt nach Ursache: Scan mit festgehaltener Bindungszugehörigkeit (`setBondMembershipOverride`, R3B).
   Nur dieser Arm prüft das Ladungsmodell; Soll: grösster Nachbarsprung <= 5 auf dem 0,025-A-Gitter.
7. Referenzladungen: mittlere Abweichung der Modellladungen von r2SCAN-3c-Hirshfeld entlang zweier SN2-Scans nicht
   grösser als bei `eeq` an den Endpunkten.

Mit dem Hold-out (Q0): kappa0 und H12 werden auf den vier BH76-TS festgelegt und danach nicht mehr angefasst;
Hold-out-|I| über mindestens 8 neue TS <= 1,5 x dem In-sample-Wert; Stufentest 6 auf Br, I, OH, CN; Transferprofile
F-/OH- mit Barriere und Reaktionsenergie innerhalb 15 kcal/mol; react-NVE-Steigung nicht schlechter als `eeq`.

## 2. Gesamtprogramm

### 2.1 Grundsätzliche Sackgassen

- **Geometrisch gewichtete Mischung zweier Topologiebeschreibungen.** Der Ecken-Blend und die Fenster sind eine
  EVB-artige Konstruktion ohne Energiekriterium. Liegen die Beschreibungen am Umschaltpunkt 17 bis 96 kcal/mol
  auseinander (R3), macht jede Glättung daraus eine Rampe gleicher Höhe (R3B: 570 kcal/mol/A für F). Dazu passen die
  Scheinmaxima auf 8 von 8 Pfaden ohne Referenzmaximum (RP). EVB folgt dem tieferen Zustand und legt den Übergang an
  den Kreuzungspunkt.
- **Diskrete, topologieabhängige Parameter in einem reaktiven Feld.** Hybridisierung, Ringzugehörigkeit, pi-System
  und Phase-1-Ladungen bestimmen Parameter sprunghaft (LR: HCO linear gegen gewinkelt, COH als sp-Kohlenstoff).
  ReaxFF und REBO haben das durch stetige Funktionen der Koordination plus vollständigen Refit gelöst. Ohne Stufe 3
  (RM: Refit nicht begonnen) bleibt jeder Aufsatz eine Reparatur an einer Fläche, die zwischen den Topologien nicht
  aufeinander abgestimmt ist.
- **Regel B als Sperrklinke.** Toleranz 0,05 kcal/mol auf jedem von 52 Sätzen bei Satz-MAD von 25 bis 290 (LS). Eine
  physikalisch wirksame Änderung verletzt fast sicher einen Satz; durch die Regeln kommen nur Schalter, die wenige
  Strukturen berühren (R3B Teil 0: 2 von 2972). Folge: 345 PARAM-Einträge in gfnff.h (eigene Zählung per grep; DR
  nennt 331 exportierte Defaults), Kombinationen sind nicht prüfbar (DR: FD-Gate für keine Kombination gelaufen).

### 2.2 Bekannte Standardlösungen, die hier neu entstanden sind

| im Projekt | Standard |
|---|---|
| Valenzanteil c_ij, E_over | Tersoff/REBO-Bindungsordnung, ReaxFF-Überkoordinationsenergie |
| `rev_radical_hyb` (diskrete Regel) | ReaxFF-Unterkoordinations- und Lone-pair-Energie, REBO-Radikal- und Konjugationsterme als Splines über stetige Koordinationszahlen |
| Barriere vor der Bindungswahrnehmung (LR: +5,6 bis +16,4) | das bekannte AIREBO-Problem des LJ-Umschaltens; AIREBO-M ersetzt dort die Abstossung (ungeprüft) |
| Ladungsvarianten-Ensemble, Protonenzuordnung | MS-EVB-Zustände; der unbegrenzte Variantenzuwachs (ENS: 10 GB in 1 ps) ist das dort bekannte Zustandssuche-Problem |
| CSR-Offsets | EVB-Gasphasen-Shift der diabatischen Zustände |
| Soft-Leitwert zwischen Fragmenten | Bond-capacity-Modell auf Fragmentebene |
| `harris`-Energieterm | Charge-transfer-Paarterm polarisierbarer Felder |
| `eeq_phase2_reg` | Pol-Regularisierung; ReaxFF vermeidet den Pol durch abgeschirmtes Coulomb mit positiver Härte |

Das ist kein Vorwurf an die Einzelstücke; sie sind richtig gewählt. Der Punkt ist, dass sie einzeln und als Schalter
entstanden sind statt als ein Modell mit bekanntem Namen und bekannten Grenzen.

### 2.3 Was fehlt

- **Spin:** fehlt auch in ReaxFF; dort tragen valenzabhängige Terme die Radikalenergetik. Realistisch ist eine
  stetige Valenzabhängigkeit der Muldentiefe, kein Spinterm. Für `-spin > 0` in react: Warnung.
- **Zustandsabhängigkeit der Tiefe:** OH 211,5 gegen 101,8, H2C-H 57,5 gegen 109,0 (LR; Referenz aus dem Gedächtnis
  des damaligen Agenten; mein eigenes Gedächtnis stimmt auf 1-2 kcal/mol überein, ebenfalls ungeprüft). Die
  Bindungsenergie hängt von der Restvalenz beider Atome ab.
- **Energiegleichung für Protonentransfer:** Zundel wird "geblendet, nicht geteilt" (ENS); die Teilung ist die
  EVB-Kopplung.
- **Antwortlösung für Phase 2:** die adjungierte Lösung wurde nur für Phase 1 bewertet und verworfen (R3: etwa zehn
  Parameterklassen). Für Phase 2 ist sie eine zusätzliche Rücksubstitution und würde nichtvariationelle,
  ladungsabhängige Terme (stetiges CSR auf Atomladungen) gradientenkonsistent machen.
- **Integration:** ReaxFF-Praxis sind 0,1 bis 0,25 fs bei hoher Temperatur (ungeprüft). Thermostatisierte Läufe
  (csvr 10 fs, ENS) verdecken Nichterhaltung; "> 5 T0" misst freigesetzte Senkenenergie und Integrationsfehler
  zusammen (RP: rkt03 driftet bei dt 0,125 und nicht bei 0,03125, n = 2).
- **Dispersion und Hybridisierung:** D4-C6 hängt stetig von CN ab; offen ist nur das Einfrieren beim Setup
  (Projekt-CLAUDE.md, Punkt #33). Nachrangig gegenüber den Punkten oben.
- **Mehrfachreferenz:** für ein Kraftfeld kein eigenes Thema, aber für die Referenz: r2SCAN-3c ist für Radikalanionen
  (S2) und gestreckte Biradikale unzuverlässig; solche Pfade gehören nicht in ein Trainings- oder Prüfset.

### 2.4 Delta-ML

- Lehre aus Arbeiten mit semiempirischer Basis (AIQM1-Typ, ungeprüft): die Basis liefert Fernwirkung und robuste
  Wände, das Netz die Bindungsenergetik. Eine Basis mit Sprüngen zwingt das Modell, Unstetigkeiten zu lernen.
  Daraus folgt: die statische Wahrnehmung pro Frame ist als Basis ungeeignet, der react-Modus mit glatter Fläche
  geeignet; Barrierenfehler der Basis von 30 kcal/mol sind dagegen unkritisch, solange sie glatt sind.
- Datenmenge (Grössenordnungen aus dem Gedächtnis, ungeprüft): systemspezifisch 10^3 bis 10^4 Konfigurationen mit
  Kräften je Reaktionsfamilie; übertragbar für H, C, N, O, F, Cl reaktiv 10^5 bis 10^7 (Transition1x liegt bei
  mehreren Millionen DFT-Punkten, ANI-1xnr wurde über Nanoreaktor-Sampling aufgebaut). Lokal mit r2SCAN-3c auf 16
  Kernen sind 10^4 Punkte kleiner Systeme in Wochen erreichbar, 10^5 nicht. Das vorhandene ACSF + sparse KRR trägt
  10^3 bis 10^4 Punkte eines Systems, kein übertragbares Modell (SD nennt 5000 bis 10000 Moleküle als Bedarf,
  ebenfalls eine Schätzung).
- Aufbau: react-MD bei 2-3 Temperaturen, Auswahl über Komitee- oder Varianzkriterium plus gezielt Frames um
  Topologieereignisse (das Ereignisprotokoll existiert), r2SCAN-3c mit Kräften, offenschalig UKS, Radikalanionen
  ausgeschlossen. Erste Demonstration an einem System, für das Pfade vorliegen (rkt03 oder ein SN2).

## 3. Priorisierung

| Rang | Paket | Begründung |
|---|---|---|
| 1 | RWP0-Erweiterung "Daten" (Q0) | n = 1 Pfad je Reaktion (RP), Ereignisrauschen 29-72 % bei n = 6 (WP); ohne Hold-out ist jede weitere Kalibrierung in-sample |
| 2 | RWP8 + RWP10 | Robustheit und Pfadwerkzeuge (NEB-Topologie je Bild, Constraints) erhöhen n und sind Voraussetzung für Delta-ML |
| 3 | RWP-Q in der Form Q1/Q2, mit RWP4 zusammengelegt | CSR, Ensemble und Soft sind dasselbe Problem |
| 4 | RWP1 als stetige Valenzabhängigkeit | grösster gemessener Einzelgewinn (LR: 43,7 -> 19,6, n = 10), aber als diskrete Regel 10 Regel-B-Verstösse |
| 5 | RWP7, nur Ereignisverfolgung Haber-Gas | S, klärt eine offene Kausalfrage |
| 6 | RWP6 | nur die Entscheidung "warnen" (S) |
| 7 | RWP2 Rest (Barrierenbereich) | Phase 1 ist erledigt (b2 Default, Commit c1c7c034) |
| 8 | RWP3 Rest | Fenster-Varianten nur noch nach Q0 |
| 9 | RWP5 | keine Referenzdaten |
| 10 | RWP9 | Optimierung eines Modells, das sich noch ändert (ABI 37) |

**Nicht weiter verfolgen:**
1. Die X2--Linie und jeder weitere kappa_Z-Fit. Nicht-Ziel seit 12.9. (RM), und `rev_excess_bond_extend` feuert in
   GMTKN55/MOR41/S30L-CI nur auf G21EA/EA_25 (S2).
2. Weitere Glättungsfenster der statischen Wahrnehmung (plateau-erhaltende Fenster, R3B Abschnitt 4) und die
   adjungierte Phase-1-Kopplung (R3: Gewinn etwa 0,5).
3. Weitere lineare Hebelsuchen unter Regel B und der Musterabgleich von Szenarien gegen GFN2-MD (WP: 1 von 11 gleich).

**Bisher übersehen:**
1. Energiebasierte Zustandsmischung (EVB-Kopplung) als Ersatz für geometrische Gewichte; kommt in keinem der
   REV_GFNFF-Dokumente vor (grep "EVB": kein Treffer).
2. Das Ladungsmodell wurde nie gegen Referenzladungen oder Dipole geprüft, nur über Energien; die Daten liegen in den
   vorhandenen ORCA-Ausgaben. Dazu: der r2SCAN-3c-Hold-out ist lokal erzeugbar.
3. Die Basis muss für Delta-ML vor allem glatt sein; und die Schaltervielfalt selbst ist ein Risiko (Abschnitt 2.1).

**Welche Messung würde die Top-3 widerlegen?**
- Rang 1: r2SCAN-3c auf den vier BH76-SN2-TS und ihren Reaktanden. Liegt der intrinsische Fehler über 10 kcal/mol,
  ist r2SCAN-3c als Hold-out untauglich und die DLPNO-Forderung berechtigt.
- Rang 2: Delta-ML (vorhandenes `deltaml`) auf einem reaktiven System mit drei Basen (gfnff je Frame, B0 react, B1s
  react), gleiche ~300 Trainingspunkte. Ist der Restfehler unabhängig von der Glattheit der Basis, fällt die
  Begründung für den Vorrang von RWP8/RWP10.
- Rang 3: der Stufentest mit festgehaltener Bindungszugehörigkeit (1.4, Punkt 6). Bleibt der Sprung dort über 10,
  obwohl nur das Ladungsmodell wirkt, ist meine Zuordnung "Wahrnehmung, nicht Ladung" falsch.

## 4. Fehler im eigenen Denken

### 4.1 Ankereffekte

- **"EEQ bleibt Default" / "SQE ist gescheitert".** Der Beschluss vom 22.9. ist für den damaligen Stand begründet. Als
  "Befund" zirkuliert er weiter (WP: "no reproducible kappa_Z from five fit campaigns"), obwohl das Modell sich
  geändert hat und das Fünf-Punkte-Tor noch r2SCAN-3c-Kurven für Cl2-/F2- verlangt, die am 23.9. als falsch erkannt
  wurden (beides S2). Das Tor ist veraltet, nicht unerfüllt.
- **"Kein Parameterhebel trägt LOSO."** LS zeigt mehrere Hebel mit positivem LOSO (OverCoord +109,1, X-H-Hybridisierung
  +25,2, N2 +9,3); sie scheitern an Regel A/B, nicht an LOSO. Eine Woche später fand R2 einen Hebel (LOSO +46,2), der
  jetzt Default ist. Die Aussage war also schon bei Auftragserteilung überholt. Zudem: lineare Emulation bei fester
  Geometrie, Winkel/Torsion/E_over nicht nach Klassen teilbar (LS).
- **"67 % des Fehlers in Elektronenzahl-Sätzen."** Folgt aus der Summe |e| mit fünf Sätzen von MAD 296 bis 1498 (LS),
  die ohnehin ausgeschlossen sind; über die Reichweite von Parametern in den 52 Sätzen sagt die Zahl nichts. "Keine
  Parameterfrage" stimmt auch nicht ganz: CSR bringt APA7 mit einem Offset je Element von 128,34 auf 19,41 (CSR).
- **"GFN2-Muster ist keine Referenz."** Uneinheitlich angewandt. Für Glattheit ist GFN2 legitim. Für die
  DA-Reaktionsenergie steht das Akzeptanzkriterium gegen GFN2 (-63,7), obwohl die DARC-Referenz -45,4 lokal vorliegt
  (R2); WP Abschnitt 0 nennt "-63,7" ohne den Hinweis, dass es GFN2 ist. Umgekehrt wird GFN2 dort verworfen, wo es
  trüge: sein Fehler ist 11,7 (Reaktionsenergie) und 4,5 (Barriere) gegen 43 bis 53 der Kraftfeldarme (RP, n = 10/8).
  Solange der Kraftfeldfehler das Dreifache übersteigt, ist GFN2 ein brauchbarer Hold-out, ausser in bekannten
  Fehlklassen (N2 + H: 33,9 daneben, RP). Für B1s-SN2 gilt das nicht mehr (|I| 10,96 gegen GFN2 6,32, R3).
- **"Hold-out muss DLPNO sein und vom Betreiber kommen."** Siehe 0.4.
- **"Hälfte des SN2-Fehlers in Phase-1-Termen."** In R3 widerlegt (ein Frame), steht aber weiter in WP Abschnitt 0
  und im Startpunkt von RWP3 derselben Datei.

### 4.2 Zahlen, die sich widersprechen oder falsch beschriftet sind

1. **WP Abschnitt 0, erste Zeile:** "MAD kcal/mol ... SN2 (16) 7,2 against 17,9, H transfer (36) 9,1 against 18,3,
   PX13 + WCPT18 (31) 128,7, pericyclic (38) 61,9". Das sind die Gewichte aus LS (|e|/n_set bzw. Summen von
   Satz-MAD), keine MAD. Umgerechnet: SN2 7,2 x 76/16 = 34,2 (deckt sich mit R3 34,21), H-Transfer 9,1 x 76/36 = 19,2;
   128,7 = PX13 102,50 (LS) + WCPT18 26,2 (SD). Wer "SN2-Barrieren-MAD 7,2" liest, hält das Problem für gelöst.
2. **BH76_anionic:** 62 (RM, G1 (d)) gegen "nicht rekonstruierbar, heute 75,6" (RP); daneben 75,58 (FS), 70,86 (R3),
   73,8 -> 64,3 (S2). RM trägt die 62 weiter.
3. **gfnff-Basis wandert:** BH76 56,4 (RM, 12.9.), 49,58 (RM, n = 72), 48,50 (LR, n = 76); Regel A hat damit eine
   bewegliche Bezugsgrösse (DR: 328 von 2442 Strukturen ändern sich durch `inversion_sort_xtb`).
4. **Kollapsrate:** B1s 3 von 49 (WP) gegen 6 von 50 im Aus-Arm (REG) auf späterem HEAD; REG vermerkt selbst, dass
   der Diagnoselauf nach den Merges nicht mehr kollabiert. Die Rate ist gegenüber numerisch neutralen Änderungen
   instabil. Das Kriterium "CI-Obergrenze <= 0,07" (WP, RWP8) wird von 0/50 mit 0,071 (REG) knapp verfehlt.
5. **Strukturzahlen** 2442/2462 und MOR41 95/285: in DR Abschnitt 6 bereits gelistet, dort nicht korrigiert.

### 4.3 Methodik, die die Schlüsse nicht trägt

- **c0 = 1:** gewählt auf 4 TS; Leave-one-TS-out ergibt 0,75 oder 1 (R3). Die TS liegen in einem 0,15 A breiten
  Plateau zwischen zwei Stufen; 0,05 A Geometrieunsicherheit verschieben die Barriere um 24 bis 96 (R3B). c0 eicht
  damit auch die Lage einer Unstetigkeit. Belegt ist die Richtung (67,37 -> 12,25 in der CV, R3), nicht der Wert.
- **Replikate sind keine unabhängigen Stichproben:** 0/50 gegen 6/50, Fisher p = 0,027 (REG) behandelt Seeds weniger
  Systeme als unabhängig; h3o_w30 bei 2000 K trägt allein 5 der 6. Die Aussage gilt für diese Systeme, nicht für
  "geladene Cluster". LOSO-Folds teilen 13/14 der Daten (SD sagt das selbst).
- **n = 1:** DA-Fehler +63,9 -> +34,8 (R2), Pt4 + H2 (WP), COH-Senke gegen GFN2 (LR). Als Richtungsangabe brauchbar,
  nicht als Akzeptanzwert.
- **Stufenweise X-H-Energien:** Modellwerte ohne ZPE gegen D0 (LR); der Unterschied De gegen D0 liegt für X-H bei
  etwa 5 kcal/mol (aus dem Gedächtnis). Bei Fehlern von 20 bis 110 ändert das kein Vorzeichen, aber die "19,6".
- **X2--Kurven mit rms 0,2 bis 2,7 (S2):** je Paar eigene Halbordnungs- und harris-Zeilen, teils gemeinsam auf dem
  erweiterten Bereich nachgefittet. Das sind Anpassungen zweiatomiger Kurven, kein Übertragbarkeitsbeleg.
- **Akzeptanztest von RWP-Q:** vermischt Ladungsmodell und Wahrnehmung (Abschnitt 0.2).

### 4.4 Wofür die Daten nicht reichen

- Ob ein Paar-Kapazitätsmodell die SN2-TS besser trifft als der Soft-Schalter: unbekannt, 4 TS, kein Hold-out.
- Ob die Unterdrückung des H-Austauschs unter EPC (6 von 42 gegen 40 von 42, WP) physikalisch richtig ist: keine Referenz.
- Ob die Haber- und Suppen-Befunde Modellgrenzen sind: Ursache offen (LR).
- Meine Aussagen zu EEQ_BC, Bond-capacity, AIREBO-M, Datenmengen und Zeitschritten sind Erinnerung. Vor einer
  Entscheidung, die auf einer davon ruht, gehört die Quelle nachgeschlagen.
- Meine Aufwandsschätzungen sind nicht aus früheren Paketdauern abgeleitet.
