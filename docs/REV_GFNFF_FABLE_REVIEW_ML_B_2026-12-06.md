# Gutachten B: Sampling, Ladung, Reaktivität bei Kraftfeld-Geschwindigkeit und die Idee "ML erzeugt Kraftfeldparameter"

Fable-Agent, 6.12.2026, unabhängige Variante B. 🤖 AI-generated, nichts hier ist gemessen oder TESTED. Es wurde nichts gerechnet: nur Projektdokumente, vorhandene Tabellen und 14 Websuchen (Modus standard, nur Fachstichworte). Projektzahlen tragen ihre Quelle in Klammern; Umrechnungen aus zitierten Zahlen (Quotient, Halbierung) sind als "Umrechnung" markiert. Literatur: (m) = aus dem Gedächtnis, nicht geprüft; (g) = per Suche bestätigt, aber nur Treffertext gelesen, nicht der Volltext. Gelesen: REACTIVITY_WP, Q1_HOLDOUT, Q2A, Q2B_EVB_STAGE2 (ganz), REACTANT_ERROR_DECOMPOSITION, Q0_ATOMIC_TABLE, FABLE_REVIEW, DELTA_ML_SAMPLING, `_q0_orca/Q0_P6.md`; in Auszügen: ROADMAP (Zeilen 1-70), RULES_OVERVIEW (1-60), PERFORMANCE_TABLE, REV_GFNFF_GPU (Abschnitte 1 und 3), sechs DELTA_ML-Berichte (nur Fundzeilen). Nicht gelesen: Q2B_EVB_DESIGN, Q2B_VB_DIABATS, rows-JSON.
**Überarbeitung R2 (6.12.2026, auf Bitte des Betreibers):** vollständig gelesen CONFSEARCH_POTENTIAL_REVIEW, _DEVELOPMENT_NOTES,
_ROADMAP, _DUAL_METHOD, _LEVERS, _MTD_SCREEN, _ENERGY_HYGIENE, _SEEDING, _RG_FLOOD, _RESTART und die Vault-Projektnotiz ConfSearch;
in Auszügen CONFSEARCH_PROPOSALS (Überschriften und Messzeilen), Vault-Wissensnotiz Konformere (Zeilen 16-240, 641-810, 927-960),
Laborjournal ConfSearch (QMDFF-Eintrag, 29./30.8.), Zucker-Plan, MD_LARGE_SYSTEMS (Benchmarks), REV_GFNFF_STAGE2 (Problem, Abnahme).
Nicht gelesen: CONFSEARCH_REPORTING, RMSD_MTD_TEXTBOOK, übrige Journal-Einträge, Delta-ML-Journal. Neue und geänderte Aussagen
tragen **[R2]**. Die Unterschiede zur ersten Fassung nennt die Rückmeldung.

## 1. Empfehlung und Prioritätsliste (Kurzbriefing)

1. **Die Idee "ML erzeugt Kraftfeldparameter" trägt nur in einer engen Form.** Als Netz, das aus dem Bindungsgraphen einmal je
   Molekül Parameter liefert, existiert sie (Espaloma, Grappa, ByteFF) und kostet pro MD-Schritt nichts, kann aber keine Reaktion
   und keine Ladungszustandsenergie. Als Netz, das in jedem Schritt Parameter aus der Geometrie liefert, kostet sie so viel wie ein
   ML-Potential (im Projekt gemessen: 11-25x GFN-FF für das vorhandene Delta-ML). Tragfähig ist die Zwischenform: je Element eine kleine
   glatte Funktion von Größen, die GFN-FF ohnehin rechnet (Koordinationszahl, Atomladung, Bindungsordnung). Kosten < 5 % (Schätzung).
2. **[R2] Wochentest für die Idee:** die Form "ein Parametersatz je Molekül" ist im Projekt schon dreimal negativ gemessen
   (QMDFF an GFN2 ordnet schlechter als GFN-FF, 0,12 gegen 0,29, n = 139; Term-Neugewichtung 0,39, n = 25; HB-Dämpfung ohne
   Wirkung, n = 550). Der Test prüft deshalb die verbleibende Form: geometrieabhängige Korrektur als Rangfläche auf vorhandenen
   Pools. Rangkorrelation >= 0,7 stützt, < 0,45 widerlegt. Aufwand 2-3 Tage. **[R3]** Diese Kennzahl ist zurückgezogen, siehe Abschnitt 6.
3. **Ladung: für Reaktionen ist das Problem die Energie des geladenen Zustands, nicht die Ladungsverteilung** (**[R2]** für das
   Sampling zählt dagegen die Verteilung: der Vault nennt die ladungsgekoppelte Brückenstärke als einzigen HB-Kandidaten). Das Modell-Ion ist um das
   Siebenfache zu stabil (554-652 statt 75-83 kcal/mol, Halogene). Empfehlung: Korrektur je Element als Funktion der Atomladung
   (2 Zahlen je Element) statt eines festen Offsets je Ion; Prüfung an einem zweiten Anion je Element (~20 DLPNO-Punkte,
   laut Projekt < 1 Kernstunde). Erwarteter Nutzen: Vorwärtsbarrieren-Untergrenze 18,8 -> 3-5 kcal/mol (Projektangabe, n = 18).
4. **Reaktivität: der reaktive Kraftfeldweg ist nach den eigenen Hold-out-Zahlen quantitativ nicht in Sicht** (Barrierenfehler
   21-24 kcal/mol nach drei Modellstufen). Billigere Alternative: die Reaktionsregion (20-60 Atome) mit gfn2 rechnen, den Rest mit
   GFN-FF (ONIOM = Abzugsschema aus zwei Methoden). Mehrkosten in der Größenordnung eines Kraftfeldschritts bei > 1000 Atomen
   (Schätzung aus der Leistungstabelle, nicht gemessen); GFN2-Fehler am SN2-TS 6,3 statt 28 (n = 4 bzw. 20). Aufwand 1-2 Wochen.
5. **[R2] Sampling: zwei Engpässe, Statistik und Auswahlfläche.** Identische Läufe streuen um 15-20 kJ/mol (gfnff, n = 8-16);
   kein getesteter Schalter überragt das. Zugleich ordnet die Kraftfeldfläche gemessen nicht (Rangkorrelation 0,2 über 368
   Strukturen), deshalb durchläuft jede Struktur eine gfn2-Optimierung, die 46-91 % der Rechenzeit kostet. Empfehlung: mehrere
   kurze Läufe statt eines langen, und als billige Vorstufe nur eine geometrieabhängige Korrektur (Delta-ML auf den ohnehin
   gerechneten gfn2-Daten) prüfen. Meine frühere Fassung ("nicht das Potential") war falsch.
6. **Geschwindigkeit ist schon teilweise aufgegeben:** revgfnff läuft auf der GPU 16,5-18,5 ms je Schritt gegen 1,3 ms für gfnff
   (1296 Atome), also 13-14x langsamer (Umrechnung). Jede weitere Stufe (EVB = 2 Auswertungen, Ensemble 2,7x) vergrößert das.
7. **Zwei Nulltests vor jeder weiteren Modellarbeit, beide ohne neue Referenzrechnung:** (a) ob der EVB-Erfolg am Übergangszustand
   (7,5) nur die Marcus-Regel der Referenzdaten wiedergibt; (b) die vorhandenen, nie ausgewerteten Protonentransfer-Scans (7 Systeme).
8. **[R2] Reihenfolge:** Nulltests und W1 (1 Woche) -> Ladungszustands-Funktion mit zweitem Anion -> ONIOM -> Sampling-Portfolio
   und neuer Referenzlauf -> erst dann Elementfunktionen (ladungsgekoppelte Brückenstärke). EVB-Linie, Graph-Netz-Parameter,
   QMDFF je Molekül und ein eigenes allgemeines ML-Potential: nicht weiterverfolgen.
9. **Was dagegen spricht, überhaupt so weiterzumachen:** drei Modellstufen (CSR, EVB, Diagonalterme) haben den Hold-out-Fehler der
   Vorwärtsbarriere nicht unter den Stand von b2 (24,5) gebracht; die einzige klare Verbesserung ist b2 gegen gfnff (61 -> 24,5, n = 20).
10. **Stärkstes Argument dafür:** kein anderes Verfahren deckt bei Kraftfeldkosten alle Elemente bis Z = 86 ohne Trainingssatz je
    System ab; reaktive ML-Potentiale mit allgemeinem Anspruch sind auf wenige Elemente beschränkt (ANI-1xnr: C, H, N, O (g)).

Begriffe: **Hold-out** = Daten, die bei der Anpassung nie benutzt wurden. **MAD** = mittlerer Betrag des Fehlers. **TS** = Übergangszustand. **EEQ** = Ladungsmodell von GFN-FF (Ladungen aus Elektronegativitätsausgleich). **CSR** = fester Energie-Offset je geladenem Element. **EVB** = Mischung zweier Bindungsbeschreibungen über eine Kopplung. **Delta-ML** = gelernte Korrektur "genaue Methode minus Kraftfeld". **Deskriptor** = Zahlen, die die Umgebung eines Atoms beschreiben.

## 2. Analyse je Teilfrage

### 2.0 Vorbemerkung: welches Geschwindigkeitsbudget verteidigt wird

| Vergleich | Zahl | Quelle, n |
|---|---|---|
| gfn2 / gfnff, MD peo8 (58 Atome) | 30,6 / 0,2 s je ps, ~150x (Umrechnung) | DELTA_ML_SAMPLING, "unter Last" |
| gfn2 / gfnff, Single Point 1410 / 2910 Atome | 18,3 / 0,14 s und 135,8 / 0,36 s, ~130x / ~380x (Umrechnung) | PERFORMANCE_TABLE, n = 5 / 3, ganzer Prozess |
| Delta-ML / gfnff | 11-25x je Schritt; 6-11 % eines GFN2-Schritts | DELTA_ML_USECASE_TEST, n = 5 |
| revgfnff / gfnff, CPU 4 Threads, 1296 Atome | 38,7 / 22,7 ms je MD-Schritt | REV_GFNFF_GPU Abschnitt 1, n = 1 je Zelle |
| gfnff GPU, 1296 Atome | 1,3 ms je Schritt | dieselbe Tabelle, n = 1 |
| revgfnff GPU-Hybrid, 1296 Atome | 16,5-18,5 ms (1,54-1,58x gegen CPU) | REV_GFNFF_GPU Zeilen 130-132, n = 3 |
| react auf der GPU | 1,0-1,3x gegen CPU 8 Threads; Ereignissturm 122 von 176 ms je Aufruf im Parameter-Neuaufbau | REACTIVITY_WP RWP9 |

Lesart: "100x schneller als gfn2" gilt für gfnff und wächst mit der Systemgröße (gfn2 skaliert kubisch). revgfnff hat davon auf der GPU bereits eine Größenordnung abgegeben. Der Zielkonflikt lautet deshalb nicht "ML kostet Geschwindigkeit, das Kraftfeld nicht", sondern: jede Reaktivitätsstufe kostet, und die Frage ist, welche Stufe pro Kostenfaktor am meisten Genauigkeit bringt. Widerlegt wäre diese Lesart, wenn revgfnff react mit `rev_gpu_react` bei 1296 Atomen unter ~3 ms je Schritt läge; gemessen ist das Gegenteil. **[R2]** MD_LARGE_SYSTEMS: gfnff-MD sättigt bei 7320 Atomen bei ~4x (16 Threads, serieller Anteil ~25 %); eine GPU brachte dort am 21.9. nichts (0,85x, laut Dokument veraltet, nicht neu gemessen).

### 2.1 Conformational Sampling

**[R2] Dieser Abschnitt ist nach vollständiger Lektüre der ConfSearch-Berichte und des Vaults neu geschrieben.**

**Was gemessen ist (alles am Peptid WEKLQ, 107 Atome, Rangfläche gfn2, sofern nicht anders gesagt).**

| Befund | Zahl, n | Quelle |
|---|---|---|
| Kraftfeldfläche ordnet nicht | rho +0,200 / +0,180 über 368 / 308 frei nachoptimierte Strukturen (2 Seeds); beste 10 ohne Überschneidung; Pearson +0,10 (n = 1077) | Vault Wissen 29./30.8.; POTENTIAL_REVIEW B1 |
| Kraftfeld-Pool enthält das gfn2-Becken nicht | 0 von 368 innerhalb 20 kJ/mol; tiefste +39,0 / +31,0; n = 3 Voll-Nachrechnungen | Vault; ROADMAP Nr. 9 |
| Geometrie überlebt die Nachoptimierung nicht | Median-Verschiebung 1,27 / 1,22 A bei Dedup-Radius 1,25 A; Einzelpunkt hilft nicht (Relaxation 149-368 gegen ~80 kJ/mol Spreizung) | Vault; DUAL_METHOD |
| Ursache im Kraftfeld | nichtkovalente Terme 80,5 % der Spreizung, Torsion 7,3 %; r(E, Brückenzahl) -0,46 bis -0,64; in der Zielregion trägt nur die Repulsion Signal (r = +0,51, n = 25) | Vault, Labor 30.8. |
| Geometrieunabhängige Reparaturen tragen nicht | Term-Neugewichtung kreuzvalidiert rho 0,16 -> 0,39 (n = 25); HB-Sättigung exakt emuliert: kappa = 0 optimal (n = 550); QMDFF@GFN2 Spearman 0,12 gegen 0,29 (n = 139), Anpassungspunkt streut 0,24 | Labor 30.8., QMDFF-Eintrag |
| Erkundung mit Kraftfeld, Trichter auf gfn2 | bei gleichem Budget nicht unterscheidbar von gfn2/gfn2 (n = 2 gegen 3); H1 -7,8 bei 406 core-h (n = 1) | ROADMAP Nr. 9; POTENTIAL_REVIEW |
| Kosten | gfn2-Optimierung 46-91 % der Wanduhr; eine Wiederholung knapp 3 h statt Minuten | POTENTIAL_REVIEW E; Vault |
| Seed-Streuung | gfnff: tiefste Energie je Lauf 0,9-61,6 über dem Besten, Median 26,9 (n = 8); SD 6,9 (lang, n = 8) bis 15,0 (kurz, n = 16); gfn2: -2,2 / -1,1 / +5,0 (n = 3), Portfolio Spanne 16,7 (n = 4) | POTENTIAL_REVIEW E |
| Schalter gegen Streuung | `-seed_vary`: Median +2,7, SD der Paardifferenz 19,8, 5:2, p = 0,45 (n = 7 Paare); kurz gegen lang: 4:4 (n = 8 Paare) bei ~40 % CPU-h; gfn2: bestes von 4 kurzen = langer Lauf bei gleichem Budget (n = 4 gegen 1) | POTENTIAL_REVIEW E |
| Verworfen mit Messung | Rg-Flutung (n = 1 je Arm), seed_rank 20 (n = 1), Flächen-Rückkopplung (wirkt auf ihre Zielgröße, Ergebnis +28,4 gegen +28,6), ConfGen-Züge (Median +80 bis +120) | RG_FLOOD, DUAL_METHOD, PROPOSALS |
| Tautomere | 12 % / 7 % eines Kraftfeld-Ensembles nach freier gfn2-Optimierung, sie stehen oben; 22 von 100 beim Release | Vault; POTENTIAL_REVIEW E |

**Folgerung.** Es gibt zwei Engpässe, und ich hatte nur einen genannt. (1) Statistik: bestätigt und stärker als "~10 kJ/mol,
n <= 5". Für gfnff liegen n = 7-16 vor, und kein Schalter überragt die Streuung; für gfn2 bleibt n <= 5, der lange Lauf hat n = 1.
(2) Die Fläche: die billige Fläche taugt gemessen nicht zum Auswählen, deshalb läuft jeder Schnappschuss durch eine
gfn2-Optimierung, und die kostet 46-91 % der Zeit. Der Geschwindigkeitsgewinn des Kraftfelds ist im Sampling also heute schon
weitgehend aufgegeben, weil die Auswahlstufe ihn nicht nutzen kann. Das ist der Ort, an dem ein besseres billiges Potential zählt.

**Empfehlung.** (a) Arbeitsweise: mehrere kurze Läufe statt eines langen, Bestwert über die Läufe; das ist der einzige Hebel
mit n >= 8 (gfnff) und einer gfn2-Bestätigung, auch wenn der Vorteil nur als "nicht schlechter bei weniger CPU-h" belegt ist.
(b) Den Referenzlauf nach dem Restraint-Fix wiederholen, bevor weitere Vergleiche darauf bauen (Abschnitt 3 Punkt 12).
(c) Für die billige Auswahlstufe nur noch zustandsabhängige Korrekturen prüfen: Delta-ML, trainiert auf den gfn2-Optimierungen,
die der Lauf ohnehin rechnet (Labels kosten nichts zusätzlich), als grobe Stufe vor gfn2. Test W1. (d) Kraftfeldseitig bleiben
laut Vault zwei Kandidaten mit Funktionsformänderung: an die EEQ-Ladung gekoppelte Brückenstärke und vergrabungsabhängige
Repulsion. Beide sind Elementfunktionen stetiger Atomgrößen (Zwischenform Z, Abschnitt 2.4) und hängen an der Ladungsverteilung,
Problem (b) in Abschnitt 2.2. (e) Nicht: weitere Zugsätze, Bias-Varianten, Graph-Netz-Parameter oder QMDFF je Molekül.

**Gegenargumente.** Delta-ML hob am Trainingsmolekül die Rangkorrelation von 0,15 auf 0,47-0,53 (M1, n = 60) und von 0,45 auf
0,69-0,79 (M2, n = 42) (USECASE_TEST2), brachte laut Projektübersicht aber keinen Gewinn als Voroptimierung und kostet 11-25x
gfnff. Ob 0,5-0,8 für eine Auswahlstufe reicht, ist offen; an WEKLQ ist nichts davon gemessen. Und die Zielfläche gfn2 ist selbst
unsicher (Abschnitt 3 Punkt 13).

**Risiken.** Alles stammt von einem Molekül; ein zweites (triose) dient bisher nur der Mechanik. GOAT-Referenz ohne Budget.
Ein reaktives Kraftfeld in der Suche würde die Tautomerenfalle vergrößern, nicht verkleinern.

**Messkriterium.** "Fläche ist Engpass der Auswahl" wäre widerlegt, wenn ein Kraftfeld-Pool nach gfn2-Nachoptimierung Strukturen
innerhalb 20 kJ/mol enthielte: gemessen 0 von 368 und 0 von ~1000 (n = 3), also nicht widerlegt. "Statistik ist Engpass" wäre
widerlegt, wenn ein Schalter bei n >= 8 Paaren die Paarstreuung überragt: liegt für keinen vor. Für (c) siehe W1.

**Aufwand.** W1 2-3 Tage; Referenzlauf ~300 Thread-h; Portfolio-Vergleich mit >= 3 langen Seeds ~1200 Thread-h.

### 2.2 Ladungsprobleme

Drei verschiedene Probleme laufen im Projekt unter "Ladung"; sie brauchen verschiedene Mittel.

| Problem | Größe im Hold-out | Mittel |
|---|---|---|
| (a) Energie des Ladungszustands | PA-Fehler (Protonenaustausch) MAD 58,8 (b2) / 47,8 (mit CSR), n = 18 Paare aus 8 unabhängigen Werten; Modell-EA der Halogene 554-652 gegen 75-83 | Energie-Korrektur, die von der Atomladung abhängt |
| (b) Ladungsverteilung | q-Fehler 0,14-0,19 e gegen Hirshfeld (n = 26), TS-Dipol 3,2 D zu groß; 9 von 26 TS mit ganzzahliger Seite | Ladungsfluss zwischen Fragmenten (Kapazität), ggf. gelernte Elektronegativität |
| (c) Numerik und Diskretheit | EEQ-Pol bei kurzen H...H-Kontakten, Sprünge 24-96 kcal/mol zwischen Nachbarframes | Regularisierung (vorhanden), stetige Fragmentzugehörigkeit |

**Empfehlung für (a), Priorität 1 der Modellarbeit.** CSR von "Offset je Ion" auf "Funktion der Atomladung je Element" umstellen:
dE = Summe über Atome [a_Z q_i + b_Z q_i^2], q_i = EEQ-Ladung. Das ist die Aussage des Projekts selbst, zu Ende geführt: EEQ
passt chi und J an Ladungen an; für die Energie braucht es ein zweites Paar (chi, J) je Element, das Ionisierungsenergie und
Elektronenaffinität trifft. Die Form ist atom- und elementspezifisch (Designregel erfüllt), stetig im Protonentransfer und
verteilt die Korrektur so, wie das Modell die Ladung verteilt, womit der Vorzeichenwechsel zwischen freiem Atom und Hydrid
(OH -1,010 gegen O -1,240 Eh; CH3 -0,900 gegen C -0,664 Eh, Q2A Befund 2) wenigstens die richtige Variable bekommt. Der Gradient
braucht dq/dx, also eine zusätzliche Rücksubstitution der Phase-2-Lösung (im Vorgutachten als "Antwortlösung für Phase 2" genannt).

**Begründung aus den Projektdaten.** Der PA-Fehler korreliert mit dem Härteterm des Anions, r = +0,87 (n = 9,
REACTANT_ERROR_DECOMPOSITION Ergebnis 4). Für die Halogenide entfernt die atomare Schließung den EA-Fehler bis auf <= 6,4
(n = 3, je n = 1). Für mehratomige Anionen bleibt -42 bis -152 relativ zu F. Ein fester Offset je Element kann das nicht, weil
er nicht weiß, wie viel Ladung auf dem Zentrum sitzt.

**Gegenargumente.** (i) r = 0,87 bei n = 9 trägt keine Modellwahl; mit 2 Parametern je Element und einem Anion je Element ist
die Form exakt anpassbar, also ohne zweites Anion je Element nicht prüfbar (das Projekt sagt das selbst: "group table in
disguise"). (ii) Die EEQ-Ladungen selbst sind um 0,14-0,19 e falsch; eine Energie als Funktion falscher Ladungen erbt das.
(iii) In QEq-artigen Modellen ist die Energie getrennter Ionen grundsätzlich ein Problem (gebrochene Ladungen bei Dissoziation,
(m)); die ganzzahlige Fragmentladung von GFN-FF umgeht es und erzeugt dafür die Diskretheit (c).

**ML für Ladungen (Mischform "ML nur für Ladungen").** Literatur: EspalomaCharge sagt je Atom Elektronegativität und Härte
vorher und löst danach den Ladungsausgleich analytisch, Gesamtladung per Konstruktion erhalten (g); 4G-HDNNP lernt
umgebungsabhängige Elektronegativitäten für einen Ladungsausgleich, die Energie kommt aus einem zweiten Netz (g); kQEq lernt
die Elektronegativität per Kernregression an Dipolmomenten statt an Ladungen (g); EEQ_BC (Froitzheim, Müller, Hansen, Grimme,
J. Chem. Phys. 162, 2025) begrenzt den künstlichen Ladungstransfer über Bindungskapazitäten für Z <= 103 (g). Folgerungen:
- Ladungserhaltung ist gelöst, wenn das Modell chi und J vorhersagt und nicht q. So und nur so einbauen.
- Keines dieser Modelle liefert Ladungszustandsenergien. 4G-HDNNP braucht dafür ein zweites Netz. ML-Ladungen lösen (b), nicht (a),
  und (a) ist nach den Projektdaten der größere Fehler. "ML-Ladungen als Fallback Q3" (REACTIVITY_WP) träfe das falsche Problem.
- Trainingsziel: Dipole und elektrostatisches Potential statt Hirshfeld-Ladungen, weil Ladungen vom Aufteilungsschema abhängen (g, kQEq).
- GFN-FF hat bereits eine "gelernte" Umgebungsabhängigkeit mit einem Parameter: chi_i = chi_Z - cnf_Z sqrt(CN). Die
  regelkonforme Erweiterung ist eine etwas reichere Funktion derselben Größe, kein Netz mit Umgebungsdeskriptor.

**Risiken.** Jede Änderung an chi/J in Phase 1 verschiebt alle ladungsabhängigen Bindungsparameter (faktisch Refit). Deshalb
die Energie-Korrektur als eigener Term auf den vorhandenen Phase-2-Ladungen, nicht als Eingriff in die EEQ.

**Messkriterium.** Widerlegt, wenn bei Leave-one-group-out über >= 16 Anionen (zwei je Element) der PA-Fehler (mittlere Eichung)
nicht unter dem des festen Offsets bleibt (heute 27,2, n = 8, in-sample-nah) oder IL16/AHB21/CHB6 um mehr als 1 kcal/mol
schlechter werden. Messung liegt nicht vor: es gibt je Element genau ein Anion (N zwei, C eines).

**Aufwand.** ~20 DLPNO-Einzelpunkte (laut Projekt < 1 Kernstunde), Offline-Regression auf vorhandenen Termzerlegungen 1 Tag,
Code mit Gradient 3-5 Agententage.

### 2.3 Reaktivität

**Empfehlung.** Ziel teilen. (1) Für quantitative Barrieren an einer bekannten Reaktionsstelle: ONIOM(gfn2 : gfnff), später
ONIOM(Delta-ML : gfnff). (2) revgfnff react behält das Ziel, das kein anderes Verfahren billig liefert: qualitative
Reaktionsentdeckung in großen Systemen mit allen Elementen, gemessen an Stabilität, Glattheit und Ereignismuster, nicht an einem
Barrieren-MAD gegen DLPNO. (3) Die EVB-Linie bleibt gestoppt (Projektempfehlung, der ich zustimme, aber aus einem anderen Grund,
Abschnitt 3 Punkt 2).

**Begründung.**
- Hold-out-Verlauf der Vorwärtsbarriere (20 bzw. 18 TS): gfnff 61,3; b2 24,5; b2 + CSR T3 28,7; EVB Stufe 2 25,8; Stufe 2b 23,1;
  Stufe 2c 22,9 (Q1, Q2A, Q2B). Drei Modellstufen nach b2 haben die Zielgröße nicht bewegt. Bei 300 K entspricht ein Fehler
  von 21 kcal/mol einem Faktor von etwa 10^15 in der Rate (Umrechnung mit RT = 0,6 kcal/mol): Kinetik ist damit nicht aussagbar.
- Die Kopplungen h sind keine Elementeigenschaft (N 6-8, P 15-18 gegen 39-70 der anderen; mit dem Mittelwert für N: I -31,8,
  n = 1). Das deckt sich mit der EVB-Praxis: Kopplung und Gasphasen-Verschiebung werden je Reaktion an einer Referenzreaktion
  geeicht und dann in andere Umgebungen übertragen, nicht auf andere Reaktionen (m).
- Ein allgemeines reaktives Kraftfeld aus der GFN-FF-Form ist ein Unternehmen vom ReaxFF-Typ: stetige Funktionen der
  Koordination und ein vollständiger Refit je Elementsatz (m). Stufe 3 der Roadmap (Refit) ist nicht begonnen.
- GFN2 liegt an den vier BH76-SN2-TS bei mittlerem |I| 6,32 (RWP3_SN2 Zeile 45, n = 4) gegen b2 9,4 in-sample und 28,2 im Hold-out.

**Die billigere Alternative konkret.** E = E_FF(alles) + E_gfn2(Region) - E_FF(Region), mechanische Einbettung. Beide Methoden sind nativ vorhanden und liefern Gradienten in derselben Einheit; ein Aufruf mit zwei Methoden existiert in ConfSearch bereits (`-md_method`, `-opt_method`), ein ONIOM-Code nicht (grep über `src/` und `docs/`: nur Erwähnungen in Übersichts- und Archivdateien, nicht geöffnet). Für Solvat-plus-Lösungsmittel-Systeme ohne kovalente Grenze braucht es keine Link-Atome. Kosten: gfn2 für 24-173 Atome 0,03-0,22 s als ganzer Prozess (PERFORMANCE_TABLE; der Schritt selbst nicht gemessen); gegen 22,7 ms je gfnff-Schritt bei 1296 Atomen (CPU) wäre eine 30-Atom-Region grob gleich teuer wie das Kraftfeld, also ~2x statt ~130-380x. Das ist eine Schätzung, kein Messwert. xtb enthält ein ONIOM mit GFN2 und GFN-FF (m).

**Risiken der Alternative.** Region muss vorher bekannt sein; wandernde Reaktionszentren (Grotthuss, Suppe, Katalysatoroberfläche) brauchen adaptive Regionen, die die Energie nicht erhalten (m). Mechanische Einbettung polarisiert die Region nicht; für SN2 in Lösung ist das der Haupteffekt (m), elektrostatische Einbettung mit den EEQ-Ladungen wäre Stufe 2 (EMLE-artige Schemata existieren für ML-Regionen, (g)). GFN2 hat eigene Fehlklassen (N2 + H 33,9 daneben, Vorgutachten).

**Stärkstes Gegenargument gegen meine Empfehlung.** Wer eine Region wählen muss, findet keine unerwarteten Reaktionen. Genau das
ist der Zweck eines reaktiven Kraftfelds. Deshalb Zielteilung statt Abbruch.

**Messkriterium.** Meine Einschätzung "quantitativ nicht in Sicht" wäre widerlegt, wenn (i) relaxierte curcuma-TS statt
Einzelpunkten auf r2SCAN-3c-Geometrien den Vorwärtsfehler von b2 unter 10 brächten (nicht gemessen; "Relaxed curcuma TS" steht
unter "Not done"), oder (ii) eine einzige weitere Stufe ihn im Hold-out unter 15 drückt. Für ONIOM: widerlegt, wenn der Fehler
auf den 20 TS in einem Wassercluster nicht unter 10 fällt oder der Schritt bei 1000 Atomen mehr als 3x gfnff kostet.

**Aufwand.** ONIOM mechanisch 1-2 Wochen (Opus-Agent, FD-Gate der zusammengesetzten Fläche Pflicht), elektrostatisch 2-4 Wochen.

### 2.4 Die Betreiberidee: Struktur -> ML-Netz -> Kraftfeldparameter -> klassisches Potential

**Was es gibt.**

| Form | Beispiele | Eingabe | Was vorhergesagt wird | Kosten je MD-Schritt |
|---|---|---|---|---|
| A: einmal je Molekül, aus dem Graphen | Espaloma (Wang, Fass, Chodera, Chem. Sci. 2022) (g); Grappa (Seute et al., Chem. Sci. 2025; nur gebundene Terme, > 14 000 Moleküle) (g); ByteFF-Pol (Graph-Netz, polarisierbare Parameter) (g) | Bindungsgraph | Kraftkonstanten, Gleichgewichtswerte, Torsionen, teils Ladungen | 0 zusätzlich; läuft in GROMACS/OpenMM |
| A': einmal je Molekül, aus einer QM-Rechnung | QMDFF (Grimme 2014, in curcuma vorhanden), bespoke-fit-Verfahren (m). **[R2]** Im Projekt gemessen: QMDFF@GFN2 ordnet 139 Konformere schlechter als GFN-FF (Spearman 0,12 gegen 0,29) | Hessian, Ladungen, Bindungsordnungen | systemspezifisches Kraftfeld | 0 zusätzlich |
| A'': einmal je Molekül, aus Regeln | GFN-FF selbst: Topologie -> Parametergenerator | Geometrie beim Setup | alle Parameter | 0 zusätzlich |
| B: in jedem Schritt, aus der Geometrie | IPML (Multipole, Hirshfeld-Verhältnisse; ~90 % der Zeit in der Multipol-Vorhersage) (g); FENNIX (g); PhyNEO (g); 4G-HDNNP (g) | Atomumgebung | Multipole, Polarisierbarkeiten, C6, Elektronegativität | wie ein ML-Potential |
| C: Korrektur der Energie | Delta-ML auf GFN2-xTB (mehrere Arbeiten (g)), AIQM1 (m), im Projekt ACSF + KRR | Atomumgebung | E_ref - E_basis | Projekt: 11-25x gfnff |

Die Idee ist also nicht neu, und GFN-FF ist bereits ihre regelbasierte Ausprägung. Neu für das Projekt wäre nur, die Regeln (Hybridisierung, Ringe, pi-System, feste Tabellen) durch eine gelernte Abbildung zu ersetzen. Eine Arbeit, die geometrieabhängige Parameter eines reaktiven Kraftfelds vom ReaxFF-Typ aus der lokalen Umgebung vorhersagt, habe ich mit einer gezielten Suche nicht gefunden (nur ML als Optimierer für ReaxFF-Parameter, (g)); das ist kein Beweis, dass es sie nicht gibt.

**Wo die Idee trägt und wo nicht.**

| Kriterium | Form A (Graph, einmalig) | Form B (Geometrie, jeder Schritt) | Zwischenform Z (Elementfunktion von CN, q, Bindungsordnung) |
|---|---|---|---|
| Glattheit der Parameter in x | trivial (konstant) | nur mit glatten Deskriptoren und glatter Aktivierung; Abschneideradien mit stetiger 2. Ableitung | wie CN: erf-basiert, glatt |
| Kräfte, Term dParam/dx | entfällt | jeder Kernel muss dE/dParam ausgeben, dann Rückwärtslauf durch das Netz; in handgeschriebenem C++/CUDA je Term eigener Code | Kettenregel über dCN/dx und dq/dx existiert bereits (r0(CN), chi(CN), C6(CN)) |
| Ladungserhaltung | chi/J vorhersagen, dann EEQ lösen | ebenso | ebenso, per Konstruktion |
| Topologiewechsel | nicht möglich: der Graph ist die Eingabe | möglich | möglich, wenn die Eingaben stetig sind (CN, stetige Bindungsordnung) |
| Reaktionsenergien | nicht definiert: solche Modelle werden auf Konformationsenergien relativ zu einem Offset je Molekül trainiert (m) | möglich, braucht absolute Energien über Topologien im Training | möglich, gleiche Bedingung |
| Kosten je Schritt | 1,0x | ~Delta-ML, im Projekt 11-25x gfnff; IPML: Vorhersage dominiert (g) | < 5 % (Schätzung: wenige Zusatzoperationen je Atom auf vorhandenen Größen) |
| GPU-Pfad | unverändert | Netz-Inferenz auf dem Gerät neu, Plugin-ABI, Bitgleichheit CPU/GPU fraglich | CN und EEQ liegen auf dem Gerät; kleine Kernel-Erweiterung |
| Trainingsdaten | 10^4 Moleküle, ~10^6 Konformationen für H, C, N, O, S, Halogene (Größenordnung, (m); Grappa > 14 000 Moleküle (g)) | 10^3-10^4 je System, 10^5-10^7 übertragbar (m) | 2-5 Zahlen je Element; Dutzende Referenzpunkte je Element |
| Ungesehene Elemente | keine Extrapolation; GFN-FF deckt Z <= 86 ab, die Datensätze ~10 Elemente | keine | nur über Elementeigenschaften als Eingabe (EN, Radius), schwach belegt |
| Interpretierbarkeit | Einzelparameter lesbar, Herkunft nicht | gering | voll: eine Kurve je Element |

Eigener Datenpunkt des Projekts zu "ungesehene Elemente": die Leave-one-element-out-Vorhersage der EVB-Kopplung aus dem Mittel der anderen Elemente verfehlt N und P um 33,9 und 25,5 (n = 2, 1), bei 3,7-10,5 für die übrigen (Q2B Stufe 2b). Drei Fälle, aber die Richtung ist die erwartete: ein Elementparameter ist aus anderen Elementen nicht vorhersagbar.

**Form A und Reaktivität: der Eckenblend als Hypernetz-Andockstelle.** Der react-Modus mischt Topologie-Ecken, jede Ecke hat einen Parametersatz aus den Regeln. Ein Netz könnte Eckenparameter bei jedem Topologieereignis liefern ("Hypernetz je Topologie"). Das scheitert an zwei Punkten: die Ecken müssen in der absoluten Energie zueinander passen (Reaktionsenergie), was graphbasierte Parametermodelle nicht leisten (m); und der Parameter-Neuaufbau ist schon heute der Kostentreiber im Ereignissturm (122 von 176 ms). Nicht empfohlen.

**Designregel: erfüllt ein gelernter Atomumgebungsdeskriptor "nur atom- oder elementspeziesspezifisch"?**
- **Erfüllt:** Gewichte indiziert nur nach dem Element des Zentralatoms; Eingaben nur stetige Zustandsgrößen des Atoms selbst
  (Gesamt-CN, Summe der Bindungsordnungen, eigene Ladung). Das ist "Element x stetiger Valenzzustand x stetiger Ladungszustand".
- **Grauzone, Betreiberentscheidung nötig:** nach Nachbarelement aufgelöste Koordination (CN_H, CN_C, ...). Ein Sauerstoff mit
  CN_H = 1 und CN_C = 0 ist Hydroxid: das ist ein Gruppenkennzeichen der ersten Schale. GFN-FF benutzt solche Information in
  seinen Regeln bereits (N-H-Zentren, pi-Systeme, Ringe); wer die Regel streng liest, müsste auch diese als Altbestand führen.
- **Nicht erfüllt:** Graph-Netze mit zwei oder mehr Nachrichtenschritten (Espaloma, Grappa) und Umgebungsdeskriptoren mit
  Reichweite über die erste Schale hinaus (ACSF/SOAP mit 4-6 A). Ihre Atomeinbettung ist ein stetiger Atomtyp und kodiert das
  Äquivalent von Typregeln und Parametertabellen ((g), so in der Übersichtsliteratur formuliert). Das ist eine Gruppentabelle,
  nur nicht lesbar.
- **Prüfbare Grenze statt Definition:** (1) Parameterzahl je Element <= 5 und höchstens ein Drittel der unabhängigen
  Referenzwerte dieses Elements; (2) Leave-one-group-out: die Vorhersage für einen zweiten Vertreter desselben Elements
  (CH3O- aus OH-, CH3S- aus SH-) darf nicht schlechter sein als das 1,5-fache des In-sample-Fehlers. Ein Modell, das (2) nur
  mit nachbaraufgelösten Eingaben besteht, ist eine Gruppentabelle.

**Mischformen, bewertet.**

| Mischform | Urteil | Grund |
|---|---|---|
| ML nur für Ladungen | zurückstellen | löst (b), nicht (a); Abschnitt 2.2 |
| ML/Elementfunktion nur für Ladungszustandsenergien | **empfohlen**, als Zwischenform Z | größter gemessener Fehleranteil, 2 Zahlen je Element, prüfbar |
| ML nur für Bindungsordnungen/Topologie | nein | Bindungsordnung ist im Modell schon stetig; die Sprünge kommen aus der Fragment- und Pass-2-Zugehörigkeit (RWP3), einer Regel, nicht einem Wert |
| ML nur für Offsets (Delta-ML auf die Energie) | ja, aber nur systemspezifisch und nur in der Region oder beim Nachsortieren | gemessene Kosten 11-25x; Kräfte 1,7-4,2x besser |
| Hypernetz mit geometrieunabhängigen Parametern je Konformer/Topologie | **[R2]** für die Rangfolge nein | am Peptid dreifach negativ gemessen (QMDFF@GFN2, Term-Neugewichtung, HB-Sättigung; Abschnitt 2.1); offen bleibt nur "Refit je Wanne" |
| ML nur in der Reaktionsregion | **empfohlen** als zweite Stufe nach ONIOM(gfn2) | gleiche Schnittstelle, Kosten proportional zur Region |
| Allgemeines ML-Potential in curcuma | nein | fremde Modelle existieren (AIMNet2: 14 Elemente, neutral und geladen (g); ANI-1xnr reaktiv für C, H, N, O (g)); Eigenbau ohne Datenbasis |

**Verlust an Interpretierbarkeit.** Das Projekt führt rund 350 Schalter mit Einzelbegründung (Vorgutachten: 345 PARAM-Einträge; Fallback-Prüfung: 362 Literale) und verlangt Bitgleichheit bei abgeschaltetem Schalter. Ein Netz mit 10^4-10^6 Gewichten hat keine Einzelbegründung, und "aus" ist nicht definiert. Das kollidiert mit dem erklärten Lehrzweck des Codes (Algorithmus sichtbar). Die Zwischenform Z kollidiert nicht.

**Stärkstes Argument für die Idee.** Die physikalische Form garantiert Fernverhalten, Abstoßungswände und Dissoziationsgrenzen auch dort, wo keine Daten liegen; deshalb brauchen solche Modelle weit weniger Daten als ein freies ML-Potential und sind in der MD stabil (FENNIX: aus Gasphasendaten in die kondensierte Phase übertragbar (g)). Und: stetige, gelernte Parameterfunktionen wären die saubere Antwort auf das im Vorgutachten benannte Grundproblem "diskrete, topologieabhängige Parameter in einem reaktiven Feld". Das ist der Kern von ReaxFF, nur gelernt statt von Hand geformt.

**Stärkstes Argument dagegen.** In Form A löst sie keines der drei Projektziele außer vielleicht dem Sampling eines einzelnen
Moleküls; in Form B ist sie ein ML-Potential mit zusätzlicher Buchhaltung und gibt genau den Vorteil auf, den sie bewahren soll.

## 3. Was ich an den bisherigen Projektschlüssen bezweifle

1. **"Der größte Teil des Barrierenfehlers sitzt in den getrennten Edukten" (Q1 Befund 2).** Mit fwd = I + R/2 stehen sich in b2
   gegenüber: I MAD 28,2 (n = 20) und R/2 34,6 (Umrechnung aus 69,1, n = 14, effektiv 6 Gruppenwerte). Nach CSR T3: I 28,5 und
   R/2 20,1 (Umrechnung aus 40,1). Mit CSR dominiert also der TS-Anteil. "Überwiegend Edukte" gilt erst im EVB-Modell (I 7,5,
   Untergrenze 18,8) und dort nur, wenn die 7,5 belastbar sind (Punkt 2). Belegt ist: beide Anteile sind gleich groß.
2. **"TS-Kriterium erfüllt" im EVB (I MAD 7,5-9,5).** Die h_Z sind so gewählt, dass die symmetrischen Barrieren exakt stimmen.
   Nach der Marcus-Beziehung ist die intrinsische Barriere einer Kreuzreaktion näherungsweise das Mittel der beiden
   Identitätsbarrieren (m). Wenn die DLPNO-Daten das erfüllen, trifft jedes Modell, das die Identitätsbarrieren reproduziert
   und halbwegs additiv mischt, auch I der asymmetrischen TS. Die 7,5 prüfen dann die Referenzdaten, nicht das Modell. Der
   Projekttext nennt die Blindheit der I-Metrik für die Eduktenergien (I/CN: I 9,4 bei fwd +49,7), aber nicht diesen Punkt.
   Nulltest in Abschnitt 4 (W2). Bis dahin ist "EVB trägt den TS" eine Vermutung.
3. **Hold-out-Größe.** 20 TS / 14 Reaktionen aus 7 Gruppen sind 6 unabhängige Gruppenwerte je Größe (Q2A sagt das selbst). Alle
   sind Gasphasen-SN2 am Methylkohlenstoff, je eine Geometrie. Die Zahlen tragen: die Rangfolge gfnff >> b2 (61 gegen 24,5, weit
   über dem Referenzrauschen 3,2) und "CSR T0 bricht Br/I" (-203/-170, je n = 1, aber riesig). Sie tragen nicht: Unterschiede
   von 2-6 kcal/mol zwischen Tabellen T2/T3/T4 oder EVB-Stufen (22,9 gegen 23,1 gegen 25,8), jede Aussage je Element (n = 1),
   und jede Verallgemeinerung auf "Reaktivität" oder "das Ladungsmodell". Kein sekundäres Kohlenstoffzentrum, keine Lösung,
   kein Protonentransfer.
4. **Einzelpunkte auf fremden Geometrien einer Fläche mit Stufen.** RWP3B: 0,05 A Unsicherheit der TS-Geometrie verschieben die
   B1s-Barriere um 24-96 kcal/mol. Der Hold-out misst die Energie an der r2SCAN-3c-Geometrie; wo der eigene Sattelpunkt des
   Modells liegt und wie hoch er ist, ist nicht gemessen. Der Fehlerbalken der 24,5 und 28,2 ist damit unbekannt und kann
   größer sein als die Unterschiede zwischen den Varianten.
5. **Verschränkte Anpassungen.** CSR T3 verbessert die Reaktionsenergie (69 -> 40) und verschlechtert zugleich die vier
   BH76-TS, an denen SOFT (c0 = 1) gewählt wurde (9,4 -> 25,6). c0 hat also einen fehlenden Ladungszustandsterm mitkompensiert.
   Wer danach Parameter einzeln weiterdreht, optimiert gegen einen Anker. Folgerung: (a) vor (b) festlegen, dann c0 neu.
6. **"h ist keine Elementeigenschaft" (N, P).** Zwei Elemente mit je einem symmetrischen TS; der NH2/NH2-TS stammt aus einem
   zweiten Start mit gedrehter Gruppe, drei von vier asymmetrischen N/P-TS-Suchen sind gescheitert (Q0_P6). Die Richtung passt
   zur Literatur (m), die Zahl "4-12x kleiner" ist n = 2. Stufe 2b zeigt zudem, dass h zu r = 0,89 (n = 9) ein Diagonalartefakt
   ist; "Kopplung" ist hier der Name eines Restterms.
7. **Atomare Schließung "exakt für einatomige Ionen" (Q2A Befund 1).** Das ist Konstruktion, kein Befund. Der Befund ist
   Cl +12, Br -5, I -17 beim Methylkation-Affinitätsfehler (je n = 1; I gegen wB97X-3c, EA von I auf r2SCAN-Niveau).
8. **[R2] Sampling, korrigiert.** Meine Aussage "Engpass ist die Statistik, nicht das Potential" war zur Hälfte falsch. Gestützt: die
   Streuung ist real und größer als von mir angegeben (gfnff SD 15-20 kJ/mol, n = 8 und 16; gfn2 Spanne 16,7, n = 4; kein Schalter
   aufgelöst bei n = 7-8 Paaren). Widerlegt: "nicht das Potential". Die Kraftfeldfläche ist als Rang- und Auswahlfläche gemessen
   unbrauchbar (rho +0,20/+0,18 über 368/308 Strukturen, zwei Seeds; 0 von 368 innerhalb 20 kJ/mol). Details in Abschnitt 2.1.
12. **[R2] Alle `-hold_polar_h`-Ergebnisse vor dem 9.-12.10.** trugen einen Einheitenfehler im Restraint-Gradienten: 36-50 % der
    Optimierungen endeten als "failed" und gingen mit ihrer letzten Geometrie ins Ensemble (POTENTIAL_REVIEW Nachtrag E). Rekord,
    G1-G3, H1 und der Referenzlauf sind betroffen; ob ein Neulauf andere Energien liefert, ist dort als ungemessen vermerkt.
13. **[R2] gfn2 als Wahrheit der Rangfolge.** Am Zuckersatz gegen DLPNO: gfn2 rho 0,42/0,22, MAD 2,84/2,87 kcal/mol je Hälfte
    (REV_GFNFF_SUGAR_HB Zeile 64), revgfnff Test-rho 0,41-0,44, gfnff 0,39 (n = 171). Unterschiede von 2-10 kJ/mol zwischen
    WEKLQ-Läufen liegen unter dem Fehler der Zielfläche; "unter GOAT" ist eine Aussage über die gfn2-Fläche, nicht über das Molekül.
14. **[R2] "Es war die Fläche" (Vault) ist für die Auswahl belegt, für die Erkundung nicht.** Bei gleichem Budget liegen
    gfn2/gfn2 {-1,3; +6,4; +11,4} (n = 3) und gfnff-MD/gfn2-Trichter {+0,6; +8,7} (n = 2) ineinander (CONFSEARCH_ROADMAP Nr. 9);
    der ursprüngliche 50-kJ/mol-Abstand verglich das 4,7-6,4-fache Budget. Die Vault-Notiz sagt beides, die Überschrift nur eines.
15. **[R2] revgfnff ist auf Konformersätzen nicht besser als gfnff:** PCONF21 1,80 gegen 1,65, Amino20x4 1,71 gegen 1,59,
    BUT14DIOL 1,41 gegen 1,15 (Vault-Plan Zucker, 11.11.; Stand v3, heutiger b2-Wert nicht nachgesehen). "Verbessert" gilt für
    Reaktions- und Ionensätze, nicht für das Sampling-Ziel.
9. **"100x schneller" als fester Wert.** Der Faktor ist 5 bei 173 Atomen (Single Point, startdominiert) und ~380 bei 2910;
   für die Entscheidung "gfn2 in einer Region" zählt der kleine Faktor bei kleinen Atomzahlen. Der Zielkonflikt ist für
   Regionen von 20-60 Atomen viel weicher als in der Aufgabenstellung formuliert.
10. **Ungenutzte Daten.** `q0_summary.json` enthält unter A2 sieben Protonentransfer-Systeme (F-, OH-, Cl- mit Wasser, H5O2+,
    H7O3+, H9O4+, N2H7+) mit relaxierten und starren Scans, Hirshfeld-Ladungen und Dipolen. Q1 führt sie unter "Not done". Alle
    Schlüsse zum Ladungsmodell stammen aus SN2 allein, obwohl ein zweiter Reaktionstyp bezahlt auf der Platte liegt.
11. **Vorgutachten.** Dessen Empfehlung "EVB als fehlender Standardbaustein" war ungeprüft und hat zwei Tage Arbeit in eine
    Linie gelenkt, die jetzt gestoppt ist. Auch meine Empfehlungen sind zu einem Teil Gedächtnis; die mit (m) markierten Sätze
    in Abschnitt 2.3 (EVB-Praxis, ONIOM in xtb, adaptive Regionen) gehören vor einer Entscheidung nachgeschlagen.

## 4. Experimentplan

### Eine Woche (keine neue Referenzrechnung außer W4; jede Zeile mit Abbruchkriterium)

| Nr. | Experiment | Daten | stützt, wenn | widerlegt, wenn | Aufwand |
|---|---|---|---|---|---|
| W1 | **[R2] Rangflächen-Test einer zustandsabhängigen Korrektur.** Delta-ML (vorhandenes ACSF + KRR) auf den gfn2-optimierten Strukturen der frühen Wiederholungen eines vorhandenen WEKLQ-Laufs trainieren, die späteren Wiederholungen vorhersagen (zeitlich getrennt), gegen deren gfn2-Energien vergleichen | vorhandene Pools (z. B. 1002 akzeptierte Strukturen des Laufs `20260930_235013`, 940er gfn2-Pool); gfnff-Einzelpunkte und Training nötig | Spearman >= 0,7 und >= 5 der gfn2-besten 10 unter den vorhergesagten besten 30 (Vergleich: gfnff 0,18-0,20, n = 368/308; Term-Neugewichtung 0,39, n = 25) | Spearman < 0,45: keine billige Vorstufe, gfn2 bleibt allein im Trichter | 2-3 Tage, Sonnet nach Spezifikation |
| W1b | **[R2]** Geometrietest dazu: Delta-ML-optimierte Struktur gegen ihr gfn2-Minimum | 20-40 Strukturen aus W1 | Median-Verschiebung < 0,6 A (Dedup-Radius 1,25 A; gfnff: 1,27 A) | >= 1,25 A: Vorstufe legt das gfn2-Becken nicht fest | 1 Tag |
| W2 | **Marcus-Nulltest.** Aus den DLPNO-Identitätsbarrieren die intrinsische Barriere jedes asymmetrischen TS als Mittel vorhersagen, gegen DLPNO vergleichen | vorhanden (9 symmetrische, 18 asymmetrische TS) | MAD > 15: die EVB-Zahl 7,5 ist ein Modellergebnis | MAD <= ~8: TS-Kriterium war informationslos, in den Berichten vermerken | 0,5 Tage |
| W3 | **A2 auswerten.** b2, b2 + CSR, gfnff auf den 7 Protonentransfer-Scans: Barriere, Reaktionsenergie, größter Nachbarsprung, Ladungen gegen Hirshfeld | vorhanden, ungenutzt | Fehlerbild wie bei SN2 (Zustandsenergie dominiert) | anderes Fehlerbild: SN2-Schlüsse nicht verallgemeinern | 1 Tag |
| W4 | **Zweites Anion je Element.** CH3O-, HCOO-, CH3S-, CH3NH-, HC2-, CH3PH-, CH3- mit Neutralen und Methylverbindungen | ~20 DLPNO-Punkte, laut Projekt < 1 Kernstunde; Betreiberfreigabe | Datensatz für W5 | - | 1 Tag |
| W5 | **Elementfunktion der Atomladung, offline.** dE = Summe a_Z q_i + b_Z q_i^2 auf den vorhandenen Phase-2-Ladungen, Leave-one-group-out über die 9 + 7 Anionen | W4 | PA-Fehler unter dem des festen Offsets; N unverändert | nicht besser als der feste Offset: Ladung ist die falsche Variable, Valenzzustand nötig | 1 Tag nach W4 |
| W6 | **Relaxierte eigene TS** für 4-6 der 20 Systeme (b2), Barriere am eigenen Sattelpunkt | curcuma-Läufe | Barriere innerhalb +-5 des Einzelpunktwerts | Abweichung > 10: alle Hold-out-MAD mit Fehlerbalken versehen | 1-2 Tage |

**[R2]** W1 ist ersetzt: die frühere Fassung (lineare Parameter direkt anpassen = Obergrenze für Form A) ist für die Rangfolge durch drei vorhandene Messungen vorentschieden (Abschnitt 2.1). W1 prüft jetzt die Form, die danach übrig bleibt.
W2, W3, W6 kosten zusammen etwa drei Tage und entscheiden, ob die bisherigen Schlüsse die weitere Planung tragen.

### Ein Monat

| Woche | Paket | Abnahme | Abhängigkeit |
|---|---|---|---|
| 1 | W1-W6 | Tabellen mit n, je Experiment "gestützt / widerlegt / nicht aufgelöst" | - |
| 2 | Ladungszustands-Funktion im Code (opt-in), Gradient über Phase-2-Antwort; c0 danach neu bestimmen | FD-Gate der vollen Fläche; PA-Fehler Leave-one-group-out; IL16, AHB21, CHB6 nicht schlechter als +1; Vorwärtsbarriere im Hold-out < 20 | W4, W5 positiv |
| 2-3 | ONIOM(gfn2 : gfnff), mechanische Einbettung, ohne Link-Atome | FD-Gate; 20 SN2-TS im Wassercluster; Schrittzeit bei 300 und 1300 Atomen gemessen, Ziel <= 3x gfnff | keine |
| 3 | **[R2]** Sampling: Referenzlauf nach dem Restraint-Fix wiederholen (alle `-hold_polar_h`-Läufe trugen den Fehler), Portfolio 4 kurz gegen >= 3 lange Seeds, zweites Molekül; bei positivem W1 Delta-ML als grobe Stufe im Lauf | Streuung des langen Laufs bekannt (heute n = 1); Aussage "Arm X besser" nur bei gepaarten Seeds, n >= 8 | keine |
| 4 | Entscheidungspunkt: **[R2]** (i) Elementfunktionen entwerfen: an die EEQ-Ladung gekoppelte Brückenstärke, vergrabungsabhängige Repulsion (Zwischenform Z); (ii) ONIOM mit Delta-ML in der Region; (iii) react-Ziele auf Robustheit und Ereignismuster umstellen | Briefing mit Zahl je Option | Wochen 1-3 |

### Prioritätsreihenfolge über alle Vorschläge

| Rang | Vorschlag | Nutzen (Zahl, Herkunft) | Kosten | hängt ab von |
|---|---|---|---|---|
| 1 | Nulltests W2, W3, W6 | entscheidet, ob I 7,5 und fwd 24,5 belastbar sind | 3 Tage | - |
| 2 | **[R3]** Sieb-Replikation: GFN-FF-Einzelpunkt als Vorsieb roher Schnappschüsse auf einer zweiten Wiederholung und einem zweiten Lauf nachzählen (vorhandene Dateien) | greift den größten Kostenposten an (gfn2-Optimierung 46-91 %); bisher 8-9 der zehn tiefsten bei 20-30 % behalten, n = 303, eine Wiederholung (aus A, von mir nicht an der Quelle geprüft) | 1-2 Tage | - |
| 2b | **[R3]** W1 in der Fassung von A (dort E6) statt meiner: Delta-ML am Peptid als Fläche, Kennzahlen siehe Abschnitt 6 | nur noch nachrangig | 2-3 Tage + gfn2-Gradienten | Rang 2 |
| 3 | Ladungszustands-Funktion (W4, W5, Code) | Untergrenze Vorwärtsbarriere 18,8 -> 5,4 bzw. ~3 (Projekt, n = 18, falls exakt) | < 1 Kernstunde + 1 Woche | Rang 1 (W3) |
| 4 | ONIOM(gfn2 : gfnff) | TS-Fehler 28 -> ~6 an bekannter Reaktionsstelle (n = 20 / n = 4), ~2x Kosten (Schätzung) | 1-2 Wochen | - |
| 5 | **[R2]** Sampling: Portfolio kurzer Läufe als Arbeitsweise, Referenzlauf nach dem Restraint-Fix neu, Delta-ML als Vorstufe des Trichters (W1) | gfn2-Optimierung ist 46-91 % der Wanduhr; Portfolio: gleiches Ergebnis bei ~40 % CPU-h (gfnff, n = 8, nicht aufgelöst) | ~300 Thread-h je gfn2-Lauf | Rang 2 |
| 6 | **[R2]** Elementfunktionen von CN/q (Brückenstärke, Repulsion; Zwischenform Z) | offen; Ziel Rangkorrelation am Peptid > 0,2 und Konformersätze nicht schlechter als gfnff | 2-4 Wochen | Rang 3 |
| 7 | Delta-ML in der Region | Kräfte 1,7-4,2x (gehaltene Daten, 3 Moleküle) | 2 Wochen + Labels | Rang 4 |
| - | nicht weiter: EVB-Linie; Graph-Netz -> Parameter (Form A für Reaktivität); geometrieabhängiges Netz je Schritt (Form B); eigenes allgemeines ML-Potential; ML-Ladungen als "Fallback Q3" | | | |

## 5. Quellen

Geprüft per Websuche (nur Treffertexte gelesen, Volltexte nicht geöffnet):
- Espaloma: Wang, Fass, Chodera, "End-to-end differentiable construction of molecular mechanics force fields", Chem. Sci. 2022. https://arxiv.org/abs/2010.01196 , https://pubs.rsc.org/en/content/articlehtml/2022/sc/d2sc02739a ; Folgearbeit https://arxiv.org/pdf/2307.07085 | Grappa: Seute, Hartmann, Stühmer, Gräter, Chem. Sci. 2025. https://arxiv.org/html/2404.00050v2 , https://pubs.rsc.org/en/content/articlehtml/2025/sc/d4sc05465b | EspalomaCharge: Wang, Pulido et al., J. Phys. Chem. A 2024. https://arxiv.org/abs/2302.06758 , https://pmc.ncbi.nlm.nih.gov/articles/PMC11129294
- 4G-HDNNP: Ko, Finkler, Goedecker, Behler, Nat. Commun. 2021. https://arxiv.org/pdf/2009.06484 ; iterative Lösung https://arxiv.org/html/2502.07907v2 | kQEq: https://chemrxiv.org/engage/chemrxiv/article-details/619e1890802991036ef0e346 ; Ladungsausgleich mit gelernten Atomenergien https://doi.org/10.1038/s41524-024-01225-6 | EEQ_BC: Froitzheim, Müller, Hansen, Grimme. https://chemrxiv.org/engage/chemrxiv/article-details/67c8228e81d2151a02276c23 ; Code https://github.com/grimme-lab/multicharge
- IPML: https://arxiv.org/pdf/1710.05871 ; FENNIX: https://arxiv.org/pdf/2301.08734 ; PhyNEO: https://arxiv.org/pdf/2601.18416 , https://arxiv.org/pdf/2511.13294 ; ByteFF-Pol: https://arxiv.org/html/2508.08575v4 | ML als Optimierer für ReaxFF-Parameter (INDEEDopt) und neuronales reaktives Kraftfeld: https://www.nature.com/articles/s41524-020-00484-3 , https://doaj.org/article/e38e18c02dd2449aa860d83c0501a7d3 | Delta-ML auf GFN2-xTB: https://pmc.ncbi.nlm.nih.gov/articles/PMC9093086 , https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10686042/ , https://arxiv.org/html/2408.05932v1 , https://arxiv.org/pdf/2508.14306
- ML/MM und elektrostatische Einbettung: https://pmc.ncbi.nlm.nih.gov/articles/PMC10061678 , https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11171281/ , https://pubs.rsc.org/en/content/articlehtml/2026/sc/d6sc01156j , https://arxiv.org/pdf/2409.01931 | AIMNet2: https://pubs.rsc.org/en/content/articlehtml/2025/sc/d4sc08572h ; AIMNet2-NSE: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12851018/ ; ANI-1xnr: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11087274/ | Geschwindigkeit und Konformer-Ranking allgemeiner ML-Potentiale: https://arxiv.org/pdf/2312.15211 , https://arxiv.org/pdf/2601.16331 , https://arxiv.org/pdf/2511.20487 ; CREST-Gewichte in GEOM: https://arxiv.org/pdf/2006.05531
- Diabatische Kopplungsmatrizen mit Netzen (kein EVB-Kraftfeld gefunden): https://www.osti.gov/biblio/1612363 , https://arxiv.org/pdf/2411.04807

Aus dem Gedächtnis, nicht geprüft (m): Marcus-Additivität intrinsischer Barrieren; EVB-Eichpraxis (Warshel, Weiss 1980 und Folgearbeiten: Kopplung und Gasphasen-Verschiebung je Reaktion); ReaxFF als stetige Koordinationsfunktionen mit Refit je Elementsatz; QMDFF (Grimme 2014); ONIOM mit GFN2 und GFN-FF in xtb; Nichterhaltung der Energie bei adaptiven QM/MM-Regionen; Trainingsumfang von Espaloma (~10^6 Konformationen) und das Training auf Konformationsenergien relativ zu einem Molekül-Offset; AIQM1; Datenmengen für reaktive ML-Potentiale; Schwächen von QEq bei Dissoziation. **[R2] Gestrichen:** "GFN-FF-Konformerfehler sitzt in Torsionen und 1-4-Kontakten"; am Peptid gemessen tragen nichtkovalente Terme 80,5 %, Torsion 7,3 % der Spreizung.

Nicht gefunden trotz gezielter Suche: ein Verfahren, das geometrieabhängige Parameter eines reaktiven Kraftfelds aus der lokalen Umgebung vorhersagt; ein Delta-ML auf GFN-FF-Basis; ein direkter Zahlenvergleich der Schrittzeit ML-Potential gegen klassisches Kraftfeld (nur qualitative Aussagen). Jeweils eine Suchanfrage, also kein Negativbeleg.

## 6. Abgleich mit Gutachten A (**[R3]**, 6.12.2026; A.md Revision 2 gelesen: Kurzbriefing, Abschnitt 2.2, Testzeilen E1/E6; Rest nicht)

**Widerspruch 1, Sampling-Engpass.** Keine der beiden Lesarten ist durch die vorhandenen Messungen entschieden.
- Was As Belege zeigen: drei reine GFN-FF-Suchen enthalten das gfn2-Becken nicht (0 von 368; 0 von 308 unter +50; 0 von 1949 unter +25). In diesen Läufen lagen aber Erkundung, Fenster, Keimwahl und Deduplizierung alle auf der Kraftfeldfläche. Sie trennen "Erkundung" nicht von "Auswahl und Keimung".
- Die Messungen, die trennen, sprechen gegen "Erkundung" oder lösen nicht auf: GFN-FF-MD mit gfn2-Trichter gegen gfn2/gfn2 bei gleichem Budget {+0,6; +8,7} (n = 2) gegen {-1,3; +6,4; +11,4} (n = 3); H1 -7,8 (n = 1); die Hybride erreichen die Motivregion so oft wie gfn2 (5,7 % gegen 2,3 %); im isolierten Test (300 fs, 450 K, 4 Keime) kamen die Kraftfeld-Arme tiefer als die gfn2-Kontrolle (-7,7 / -1,7 gegen +0,5 kJ/mol; Vault-Wissensnotiz Zeilen 241-260).
- Was für A spricht: die tiefen Werte (-19,8; -11,3) stammen nur aus gfn2/gfn2-Läufen mit repeat 5 (n = 2, vor dem Race-Fix, konfundiert); den Hybriden fehlt die Tiefe in der Region (+21 bis +27 gegen -14,5, Hybrid v2); die Vault-Hypothese "der Bias treibt weg, wohin hängt an der Fläche" ist dort als ungeprüft vermerkt.
- Korrektur an meiner Fassung: die Auswahlfläche ist seit August per Default gfn2 (`-relax_pes opt`). "Auswahlfläche ist Engpass" heißt heute nur noch: sie kostet. Offen ist also allein, ob die Erkundungsfläche die Tiefe begrenzt.
- Entscheidende Messung, liegt nicht vor: Hybrid mit repeat 5 und >= 10 000 gfn2-Optimierungen gegen gfn2/gfn2 bei gleichem gezähltem Budget, >= 3 Seeds je Arm, nach dem Restraint-Fix (ROADMAP Nr. 9: "has not been run"). Größenordnung 3 x ~400 + 3 x ~900 core-h. A wäre widerlegt, wenn der Hybrid in der Streuung der gfn2-Arme liegt; ich wäre widerlegt, wenn er in 3 von 3 Seeds um mehr als die Armstreuung darüber bleibt.
- As "Flächenkennzahlen" (Rangkorrelation, Top-10-Überschneidung, Verschiebung) messen Ordnen und Beckenzuordnung, also Auswahl. Sie können As eigene Lesart (Erkundung) nicht prüfen; dafür braucht es Suchläufe oder mindestens die Brückenzahl-Drift einer MD.

**Widerspruch 2, Delta-ML als Rangfläche.** A hat recht, mein W1 maß die falsche Größe.
- Spearman auf gfn2-optimierten Minima sagt nichts über die Trichterentscheidung: dort liegen unoptimierte Schnappschüsse, und um das Minimum zu kennen, braucht man die gfn2-Optimierung bereits. Selbst der echte gfn2-Einzelpunkt erreicht nur r = +0,40 (Relaxation 149-368 kJ/mol); ein Modell, das ihn nachbildet, kann als Sortierer nicht mehr.
- Entscheidende Kennzahlen (As E6, übernommen): (i) sagt die Modellenergie am Schnappschuss oder Kraftfeld-Minimum die gfn2-optimierte Rangfolge besser vorher als r = +0,40; (ii) bleibt eine Delta-ML-optimierte Struktur unter ~0,75 A vom gfn2-Minimum (mein W1b; gfnff 1,27 A); (iii) Rückgewinn der zehn tiefsten bei 20-30 % Behaltquote gegen das vorhandene Kraftfeld-Sieb (8-9 von 10). Nur (ii) könnte gfn2-Optimierungen ersetzen; die Projektübersicht meldet für Delta-ML als Voroptimierung bisher keinen Gewinn.
- Folge: W1 verliert Rang 2 (Tabelle oben geändert). An seine Stelle tritt die Replikation des Kraftfeld-Siebs, weil sie ohne neue Methode den größten Kostenposten trifft.

**Was A belegt und mein Gutachten ändert.** (a) Kostenstruktur: MD 6,8 %, gfn2-Nachoptimierung 60,9 %, Dedup 20,7 %. Die Richtung übernehme ich (deckt sich mit 46-91 % aus mehreren Läufen); damit ist mein Kostenargument gegen eine teurere Erkundungsfläche (11-25x) innerhalb der Suche schwach. Die Zahl selbst ist n = 1 aus dem Lauf von ROADMAP Nr. 7, in dem die Zyklen 3-5 nichts beitrugen und dieselben 52 Strukturen viermal nachoptimiert wurden; As Überschlag "10x teurere Erkundung verlängert um die Hälfte bis zwei Drittel" ruht auf einem defekten Lauf. (b) Das Kraftfeld-Sieb (n = 303) fehlte bei mir. (c) "Statistik gilt für Schaltervergleiche, Flächenaussagen reproduzieren aus einem Lauf" ist die genauere Formulierung; übernommen.

**Wo A meine Aussagen nicht trägt oder selbst schwach ist.** (a) As Punkt 1 ("einmal je Molekül erzeugte Parameter tragen") und Test E1 (feste, je Molekül angepasste nichtbindende Parameter) stehen gegen drei Projektmessungen: Term-Neugewichtung 0,39 kreuzvalidiert (n = 25), HB-Sättigung wirkungslos (n = 550), QMDFF@GFN2 0,12 (n = 139). A setzt die Widerlegungsschwelle selbst bei 0,39; ich halte E1 für vorentschieden und nachrangig. (b) "Erkundungsfläche, gut gemessen" ist zu stark (siehe oben). (c) As Ziel "richtiger zeigende Erkundungsfläche zu <= 10x Kosten" hat noch keine Messgröße, die Erkundung misst.

**Übereinstimmung.** Ladungszustandsenergie als atomare Funktion E_Z(q) mit Zweit-Anion-Test zuerst; kein Netz je MD-Schritt; Designregel nur mit Größen der eigenen Nachbarschaft, ACSF/KRR und Graph-Netze verletzen sie; EVB-Elementtabelle nicht ausbauen; QMDFF am Einzelpunkt nicht als Rangfläche; ladungsgekoppelte Brückenstärke als einziger Kraftfeld-Kandidat; ein zweites Molekül fehlt; Restraint-Fehler betrifft alle älteren Läufe.

**Entscheidung des Betreibers.** (1) Den Gleichbudget-Vergleich Hybrid gegen gfn2/gfn2 (repeat 5, je >= 3 Seeds, ~4000 core-h) rechnen oder die Frage offen lassen und am Kostenposten arbeiten (Sieb-Replikation, 1-2 Tage auf vorhandenen Dateien). Ohne diesen Vergleich ist jede Investition in eine neue Erkundungsfläche (A) ebenso unbelegt wie mein früherer Rang 2. (2) Welches zweite Molekül die Flächenkennzahlen bekommt (~30 CPU-h laut A).
