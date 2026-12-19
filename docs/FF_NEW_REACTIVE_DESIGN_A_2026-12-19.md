# Neues allgemeines reaktives Kraftfeld: Designstudie, Gutachter A (19.12.2026)

KI-erzeugt (Claude Fable 5.2, Gutachter A), nicht von einem Menschen geprüft. Unabhängig von einem möglichen Gutachter B erstellt
(dessen Dateien `docs/FF_NEW_REACTIVE_DESIGN_B_*` wurden nicht gelesen). Stand: Branch `revgfnff`, HEAD `7e1aa7b0`. Kein Code
geändert, kein Commit, keine ORCA-Rechnung, keine MD, kein curcuma-Lauf, keine Netzabfrage. Eigene Rechnungen: fünf rein auswertende
Python-Läufe auf vorhandenen GMTKN55-Geometrien (Abschnitt 6.2, 1 Thread, Sekunden). Einheiten: kcal/mol, kJ/mol in Klammern
(x 4,184). Jede Projektzahl trägt n und Quelle (Datei, Abschnitt). Literaturangaben stammen aus dem Gedächtnis und sind mit (m)
markiert: ungeprüft. "Vermutung" heißt: nicht gemessen.

Arbeitsname des Entwurfs: **vbo** (Valenz-Bindungsordnungs-Feld), gedacht als eigene Methode `-method vbo`, unabhängig von
`gfnff` und `revgfnff`.

Abkürzungen: RO = `REV_GFNFF_RULES_OVERVIEW.md`; WP = `REV_GFNFF_REACTIVITY_WP_2026-12-05.md`; DB = `REV_GFNFF_DATA_BASIS.md`;
Qnn = `REV_GFNFF_Qnn_*.md`; EN = `REV_GFNFF_FABLE_REVIEW_ENERGETICS_2026-12-19.md`; PT = `PERFORMANCE_TABLE.md`; Labor = Vault
`Labor/curcuma rev-gfnff.md`. PA = Protonenaffinität (hier E(HA) - E(A-), die Messgröße für die Energie eines Ladungszustands).
BDE = Bindungsdissoziationsenergie. TS = Übergangszustand. MAD = mittlerer Betrag des Fehlers. LOO = jede Spezies aus den übrigen
vorhergesagt. Hold-out = Daten, die bei Anpassung und Formwahl nicht benutzt wurden.

Gelesen: RO Zeilen 1-175 (Kopf, GFN-FF-Regeln, Schaltertabelle, V1a); WP Abschnitte 0 und 2a ganz; DB Abschnitte 1-3; Kopf und
Ergebnisteil von Q15, Q16, Q18, Q20, Q22, Q29, Q31, Q33, Q37, Q39, Q41; Kopf von Q8, Q9, Q27, Q34, Q35, Q36, Q40, Q42; Kurzfassungen
von EN, POTENTIAL A/B, ESP, ML A/B; Vault-Projektnotiz (bis "Stand 2026-12-14"), Teilnotiz RWP, Labor-Einträge 14.12. und 19.12.
Nicht gelesen: Q13, Q14, Q17, Q19, Q21, Q23-Q26, Q28, Q30, Q32, Q38 (nur über die Labor-Zusammenfassung), die Vault-Teilnotizen
Stufe 1/3a, Zucker, Nachträge, `GFNFF_STATUS.md` und `SQM_VALIDATION.md` (für diese Studie trug DB die Vergleichszahlen). Ein
Dokument Q43 gibt es in `docs/` nicht; `test_cases/revgfnff_q43/` enthält eine Vorab-Registrierung (weichere Gewichtung der
Ladungsvarianten) ohne Ergebnisbericht.

## 0. Kurzbriefing

**Empfehlung.** Ein neues Feld lohnt nur, wenn es die drei Dinge von Anfang an anders macht, die in revgfnff nicht nachrüstbar
waren: (1) keine diskrete Topologie in der Energie, (2) eine Valenzbuchhaltung, die Radikal, Mehrfachbindung, Onium und Anion aus
einer stetigen Größe unterscheidet, (3) eine Energie des Ladungszustands, die an Atomdaten verankert ist und deren Antwort auf
Substituenten begrenzt ist. Der Entwurf vbo baut alle Terme auf einer stetigen Bindungsordnung auf, die in drei geschlossenen
Durchläufen über die Nachbarliste entsteht (ohne Listenwechsel, ohne Fragmente, ohne Hybridisierungsregeln). Er sollte zuerst als
Python-Prototyp für H, C, N, O an vorhandenen Daten bestehen, bevor eine Zeile C++ entsteht.

| Option | Nutzen (Erwartung, Abschnitt 4) | Kosten | Risiko |
|---|---|---|---|
| A. vbo in Stufen 0 bis 3 (empfohlen) | Barrieren 10-25 statt 42,9 (gfnff, n = 194; b2 auf BH76 26,97) kcal/mol; glatte Fläche ohne Topologiesprünge; BDE auf 5-10 statt 28 | Stufe 0: 1-2 Wochen Agent, keine Rechenlast; bis Stufe 2 etwa 3 Monate; 100-250 Kernstunden DLPNO für neue Hold-outs | hoch in Stufe 2 (Ladungsträger), mittel sonst |
| B. Nur Stufe 0 als Machbarkeitsprobe, dann entscheiden | zeigt in 1-2 Wochen, ob die Buchhaltung Radikale und pi-Systeme zugleich trägt (das Hindernis von Q33) | 1-2 Wochen, keine Rechenlast | niedrig |
| C. Kein neues Feld; ONIOM(gfn2:gfnff) und Delta-ML für Reaktionen | Barrieren auf GFN2-Niveau (9,6 kcal/mol, DB Abschnitt 2), kein neues Parametrisierungsprojekt | eigenes Projekt (Vault `curcuma ONIOM gfn2-gfnff`) | mittel; löst weder Geschwindigkeit noch Ladungszustände im Kraftfeld |

**Reihenfolge:** B ist der erste Schritt von A; die Entscheidung über Stufe 1 fällt an drei vorab festgelegten Messungen
(Abschnitt 5). **Größte Unsicherheit:** ob die Ladungsträger-Zuordnung (Stufe 2) die PA besser trifft als eine Konstante je
Element; daran sind in revgfnff alle Routen gescheitert (WP 2a, Q31).

## 1. Lehren aus der revgfnff-Linie

### 1.1 Belegte Befunde und was daraus für ein neues Feld folgt

| Nr | Befund (Zahl, n, Quelle) | Folgerung für vbo | Nachrüstbar in GFN-FF? |
|---|---|---|---|
| L1 | In geladenen Lösungsboxen sind 82,8 % (Cl-, n = 30) bis 99,9 % (CH3NH- + 25 H2O, n = 30) der Summe der Energiesprünge Plan-Wechsel des Fragmentladungs-Ensembles, also der ganzzahligen Ladung je Fragment (Q41, Antwort; Labor 19.12.). Die harte Fragmentierung springt bei CH3NH- um +187 (783) (Labor 14.12., Q14). react-NVE verliert -6,3 (-26,4) kcal/mol/ps (n = 6, WP 2a Status 8.12.), mit Opt-ins -1,1 (-4,6) (n = 6, Gutachten POTENTIAL A, Option C; WP 2a Zeile Q12b) | Keine Fragmente, keine Ladungsbedingung je Fragment, keine Bindungsliste in der Energie. Ladungstransfer wird über die Bindungsordnung stetig abgeschaltet | nein: Phase-1-Ladungen, Fragmentbedingung und Listen sind der Kern von GFN-FF |
| L2 | GFN-FF kennt kein Radikal: ein unterkoordiniertes Atom wird als Mehrfachbindungs-Atom parametrisiert; das kostet 18 bis 43 (75 bis 180) je Bindungsbruch (13 starre Brüche, n = 1 je Bindung; EN 0.2). CH4 -> CH3 + H 75,4 statt 108,3 (315 statt 453), Ethan C-C 31,6 statt 89,0 (132 statt 372) (n = 1 je Größe, Q33 Tabelle Fragmente). Die nachträgliche Korrektur über die freie Valenz scheitert an delokalisierten Radikalen (RSE43 +16,3), an TS mit geteiltem Proton, die als Radikal gelesen werden (WCPT18 12 von 18), und an Fehlerkompensation in 3-Ring-Pfaden (Q33, Antwort) | Freie Valenz ist Grundgröße; eine Bindung wird nur stärker, wenn beide Enden freie Valenz paaren (pi), nie durch Unterkoordination eines Endes allein. Dissoziationsenergien sind Anpassungsziel von Anfang an | nein: die Bindungsstärke hängt in GFN-FF an der diskreten Hybridisierung |
| L3 | Muldenform: b2 erreicht 0,27 bis 0,78 des DLPNO-Anstiegs bis 1,25 Re (n = 14, Q15); der Gauß-Kern hat 0,51 der Referenzkrümmung (Median, n = 14, Q20); eine Morse-Mulde mit Referenz-r0 und Referenz-Krümmung trifft die Kurven auf 0,40 (1,7) im Median (n = 14, Q18, in sample). Das dynamische r0 zieht sich beim Strecken zurück (+9 bis +24, RO Zeile Bond stretch) | Tiefe, Krümmung und Lage der Mulde sind drei unabhängige Größen je Elementpaar; r0 hängt nicht von einer Koordinationszahl ab, die die gestreckte Bindung selbst enthält. Streckkurven und Hessian sind Anpassungsziel | teilweise (Schwanzabgleich Q16/Q17), aber X-H blieb offen (Anstieg 0,36 bis 0,84 bei 1,4 re, n = 8, EN 0.4) |
| L4 | Ladungszustand: eine Konstante je Element sagt die PA besser vorher als das Modell: Hold-out 4 9,77 (40,9) gegen 20,12 (84,2), n = 38 (Q31); 54 Hold-out-Anionen 16,15 (67,6) gegen 27,58 (115,4) (Q29). Die Modellantwort auf Substituenten ist etwa doppelt so groß wie die der Referenz (NH2- bis (CH3)2N-: Referenz 7, Modell 121, n = 3; ESP-Gutachten Punkt 3). Gescheitert unter Schonung: Elementfunktion E_Z(q) (LOO 71,0 gegen 21,5-33,7), SQE-Bindungshärte (0 von 10), EEQ-BC (28,5 -> 142,9), Atomdipole, Coulomb-Dämpfung (R1 1,671, n = 38) (WP 2a F1.5, F1.11, F1.13, F1.14; Q31). Atomare Ionisierungsenergien: Fehler 787,6 (3295) (G21IP, n = 5, in allen vier Armen gleich, Q39 Abschnitt 1) | Die Energie des Ladungszustands ist ein eigener, an Atomdaten verankerter Term; die Antwort der Umgebung wird von null aus aufgebaut und muss gegen "Konstante je Element" auf einem Hold-out bestehen. Ladungsmodell und Bindungsterm werden gemeinsam angepasst (in revgfnff verbot das die Schonungsregel) | nein: jede EEQ-Änderung bewegt die neutralen Sätze gleich stark (WP 2a F1.12, bestes Verhältnis 0,75 statt 3) |
| L5 | Onium: die Regel über die Elektronenzahl der Komponente macht aus einem Radikalpaar ein Ionenpaar (H3O + H +68,85 -> -61,57, n = 2 konstruierte Systeme, Q34 über Labor 19.12.); vier von sechs Reparaturmodi scheitern (Q35), für die Kappe selbst gibt es keine Referenz | Formalladung folgt aus der Valenzbuchhaltung (O mit drei Bindungen) und einer Elektronenbilanz des ganzen Systems, nicht aus einer Regel je Komponente | nein |
| L6 | Metalle: die GMTKN55-Metallfehler sind Hauptgruppe (n = 105, davon 41 MB16-43 und 7 Ionisierungen); der Übergangsmetallfehler steckt in MOR41: 36 von 41 zu schwach gebunden, Median +46,9 (196), im Bindungsterm (Q39). Kein Zusammenhang mit der Änderung der Koordinationszahl (rho +0,21, p 0,20, n = 41, Q40) oder einer idealen Koordinationszahl (Q42). Kation als nichtkovalenter Partner trägt: Na(H2O)6 -103,1 gegen Referenz -108,2 (n = 1), CHB6 52,73 -> 2,41 (n = 6) (RO Zeile `rev_cation_nonbonded`) | s-Block-Metalle von Anfang an als Ionen mit Wall und Induktion; Übergangsmetalle erst in Stufe 3 mit Tiefe je Elementpaar; keine Koordinationszahl-Terme für Metalle | teilweise (dort schon Opt-in) |
| L7 | Barrieren: Vorwärtsfehler = TS-Fehler + halber Reaktionsfehler; lineare Marcus-Beziehung mit Referenz-Reaktionsenergien gibt I-MAD 4,3 (18,0), n = 14, besser als das Zweizustandsmodell (9,5-11,5) (WP 2a F0.1). An 13 H-Übertragungs-TS ist der intrinsische Fehler 9,3 im Betrag, der Reaktionsfehler 27,8 (n = 13, EN 0.3). Mitgeführte Topologie macht aus Stufen von 9-83 solche von 5-28 (WP 2a Status 8.12.) | Zuerst Reaktionsenergien, dann Barrieren. Kein Zweizustandsmodell je Reaktion. Eine stetige Fläche hat keine "mitgeführte Topologie" und braucht diese Unterscheidung nicht | nein |
| L8 | Statische Bilanz: b2 WTMAD-2 76,92 gegen gfnff 92,52 (n = 1505), aber MOR41 und S30L-CI (außerhalb der Anpassung) nicht unterscheidbar (Q37). Hebel aus einer Zerlegung hielten dreimal dem gebauten Schalter nicht stand (Vault RWP, "Wie ich gearbeitet habe") | Gewinn zählt nur auf Sätzen außerhalb der Anpassung; erst Gate messen, dann bauen | - |
| L9 | Netz je MD-Schritt: 1,09 ms gegen 0,16 ms (58 Atome, CPU; WP 2a "Agreed"); Delta-ML 11-25x GFN-FF (Root-CLAUDE.md, Methodentabelle) | Kein ML im Rechenpfad der Stufen 0 bis 3 | - |
| L10 | Wo sich keine Bindung ändert, ist GFN-FF gut: Konformere 1,49 (6,2) gegen GFN2 1,41 (5,9), n = 285; Rotationsbarrieren 1,65 (n = 27) (DB Abschnitt 2 und 3) | Das ist die Messlatte, die ein neues Feld zuerst reißen kann: Konformere und nichtkovalente Wechselwirkung sind Wächter, nicht Ziel | - |

### 1.2 Was das neue Feld von Anfang an haben muss (nicht nachrüstbar)

1. **Eine Energie, die an jeder Geometrie ohne Vorgeschichte definiert ist.** Keine Listen, die bei einem Ereignis wechseln, kein
   Zustand, der aus früheren Schritten mitgeführt wird. Folge: Einzelpunkt und MD sehen dieselbe Fläche (in revgfnff nicht der
   Fall, L7).
2. **Bezugspunkt freie Atome.** Die Energie ist relativ zu getrennten Atomen in ihrem Grundzustand definiert, damit
   Atomisierungs- und Dissoziationsenergien überhaupt Zielgrößen sind (W4-11 b2 46,84 (196), n = 140, Q33 Tabelle C3).
3. **Elektronenbilanz des Gesamtsystems** (Ladung und Zahl ungepaarter Elektronen als Eingabe), aus der Formalladungen und
   Radikalstellen folgen.
4. **Analytischer Gradient der fertig zusammengesetzten Fläche** und die FD-Prüfung als Bauvoraussetzung (Root-CLAUDE.md,
   "Finite-difference gate").
5. **Vorab registrierte Hold-outs je Stufe** und die Basis "Konstante je Element" bzw. "Term weggelassen" als Gegner jedes Terms.

Nicht übernommen wird die Designregel "keine Gruppenparameter" als Pflicht; der Entwurf kommt trotzdem ohne Parameter je
funktioneller Gruppe aus. Überschritten wird sie an einer Stelle: Parameter je Elementpaar für die Lage r0 der Mulde bei
häufigen Paaren (Begründung: eigene Messung P2, Abschnitt 6.2).

## 2. Architektur

### 2.1 Grundidee

Alle Energieterme hängen an drei stetigen Größen je Atom und einer je Paar, die in drei Durchläufen über die Nachbarliste
entstehen:

1. **Rohordnung** w_ij(r) zwischen 0 und 1: 1 unterhalb der Einfachbindungslänge r0_ij, kompakt abfallend darüber,
   w = exp(-a ((r/r0)^q - 1)) (Form wie in ReaxFF (m); a und q global). Summe W_i.
2. **Valenzerhaltung:** hat ein Atom mehr Rohordnung als Valenz V_i, werden seine Bindungen anteilig gekürzt:
   s_i = (1 + (W_i/V_i)^m)^(-1/m), n_ij = w_ij min(s_i, s_j) (geglättetes Minimum). Das ist die erhaltende Valenzteilung, die in
   revgfnff die H-Übertragung trägt (BH76 80,30 ohne sie, n = 72, RO Zeile `rev_valence_share`, Ablation gegen die damalige Basis). Freie Valenz nach
   Sigma-Bindung u_i = V_i - sum_j n_ij.
3. **Paarung freier Valenz (pi):** pi_ij = w_ij u_i u_j / max(U_i, U_j) mit U_i = sum_k w_ik u_k. Die Summe der pi-Ordnungen
   eines Atoms überschreitet u_i nie. Rest u'_i = u_i - sum_j pi_ij ist die **Radikal- bzw. Trägerkapazität** des Atoms.
   Überschuss o_i = max(0, W_i - V_i) (geglättet) ist die **Überkoordination**.

Beispiele (von Hand): Ethen pi = 1, u' = 0; Benzol pi = 0,5 je Bindung, u' = 0; Allyl pi = 0,5 je Bindung, u' = 0,5 an beiden
Enden; Methyl u' = 1; H zwischen zwei Partnern: n_1 + n_2 = 1. Die Bindungsverstärkung eines Radikals (L2) kann nicht
auftreten, weil pi zwei Partner mit freier Valenz braucht.

Daraus folgen: Bindungsenergie aus n und pi, Winkel aus der sterischen Zahl (Sigma-Partner plus freie Elektronenpaare), Torsion
aus pi, Ladungstransfer-Kapazität aus n, Trägerplätze aus u' und o. Es gibt keine Hybridisierung, keine Ringsuche, keine
pi-System-Erkennung, keine H-Brücken-Liste.

**Mehrzustandsansatz:** nein für Reaktionen (kein EVB je Reaktion; L7). Ja in einer einzigen, allgemeinen Form für die Frage,
wo ein Überschusselektron oder ein Loch sitzt (Abschnitt 2.4): das ist eine Besetzungsverteilung über Plätze, kein Satz
handgebauter Diabaten. **Reaktionskoordinate:** keine. **ML-Anteil:** nein im Rechenpfad der Stufen 0 bis 3 (L9); Regression nur
als Anpasswerkzeug. Stufe 4 optional: das vorhandene Delta-ML (`ml_methods/deltaml_method.cpp`) als regionale Korrektur.

### 2.2 Funktionsformen je Term

| Term | Form | Parameter | Herkunft der Form |
|---|---|---|---|
| Paar (Bindung und Pauli) | E_ij = R_ij(r) - g_ij A_ij(r); R = Z_i Z_j exp(-alpha_ij r^1,5)/r für ALLE Paare (eine Repulsion, keine Trennung bonded/non-bonded); A = B_ij exp(-mu_ij (r - r0_ij)); g_ij = n_ij (1 + c_pi pi_ij)^beta. Im zweiatomigen Grenzfall eine verallgemeinerte Morse-Mulde mit unabhängiger Tiefe, Lage und Krümmung (L3) | je Element: Z_eff, alpha, B, mu, Radius R_Z, EN-Wert chi_Z (6); B_ij = sqrt(B_i B_j) + P (chi_i - chi_j)^2, r0_ij = R_i + R_j - c |chi_i - chi_j| + d_ij; global: P, c, c_pi, beta, a, q, m (7); Paartabelle d_ij für höchstens etwa 15 häufige Paare | Abell-Tersoff-Bindungsordnungspotential (m); Pauling-Ionenresonanz, in revgfnff als `rev_well_strength_ionic` belegt (MB16-43 350,55 -> 306,76, n = 43, RO) |
| Valenzzustand | E_val,i = c1_Z u'_i + c2_Z u'_i^2 + h_Z o_i^2 (Radikalstabilisierung, nichtadditive Folge-BDE, Hypervalenz) | je Element 3 | ersetzt E_over (in revgfnff Platzhalter 0,3 für alle Elemente, RO Zeile `rev_over_p`) |
| Winkel | E = k_j n_ij n_jk (cos theta - cos theta0_j)^2, cos theta0_j = -1/(SN_j - 1) - delta_Z LP_j; SN_j = Sigma-Partner + lokalisierte Elektronenpaare, stetig aus W_j, pi und Trägerbesetzung; linear für SN -> 2 | je Element k_Z, delta_Z (2) | VSEPR als stetige Funktion; das Amid-N wird planar, weil sein Elektronenpaar in pi gebunden ist, ohne Regel |
| Torsion | E = n_ij n_jk n_kl [V2 pi_jk (1 - cos 2 phi)/2 + V3 (1 - pi_jk) t(SN_j) t(SN_k) (1 + cos 3 phi)/2] | je Element v2_Z, v3_Z (2), V = Produkt der Atomwerte | GFN-FF-Form, Gewicht stetig statt Liste |
| Inversion | E = k_oop (4 - SN_j)_+ n n n (1 - cos omega) für Zentren mit drei Sigma-Partnern | je Element 1 | GFN-FF-Form |
| Dispersion | D4 mit rationaler Dämpfung, C6 aus Ladung und Koordinationszahl, für Paare mit n_ij > 0 mit (1 - n_ij) gewichtet | keine neuen (2 globale Dämpfungswerte) | vorhanden (`dispersion/d4_evaluator.cpp`) |
| Elektrostatik | q_i = f_i + sum_j p_ij; Formalladung f_i aus Abschnitt 2.4, Polarisation p_ij als Split-Charge über Bindungen mit Härte kappa_ij/n_ij (für n -> 0 kein Transfer, kein Fragmentbegriff); E = sum chi_i q_i + 1/2 sum J_i q_i^2 + 1/2 sum q_i q_j erf(gamma r)/r + 1/2 sum (kappa_ij/n_ij) p_ij^2 | je Element chi, J, Ladungsbreite, kappa (4) | SQE/ACKS2 (m); EEQ-Kern von GFN-FF |
| Ladungszustand | E_Z(Träger) linear in der Besetzung: -EA_Z je Elektron auf einem freien Platz, +IE_Z je Loch, plus Fermi-artige Glättung mit Breite tau | je Element EA, IE im Valenzzustand aus Atomrechnungen (nicht angepasst), global tau | `REV_GFNFF_Q0_ATOMIC_TABLE_2026-12-05.md` (CCSD(T)-Atomwerte liegen vor, n = 1 je Element) |
| H-Brücke, Halogenbrücke | kein eigener Term: Elektrostatik + schwache Teilbindung n(H...B) aus dem Paarterm + Valenzteilung (schwächt A-H) | keine | Risiko, siehe 2.6 |
| Metallkation (s-Block) | nichtkovalent: Wall + Induktion -1/2 k q^2 alpha/(r^4 + R0^4) | 3 global, wie `rev_cation_wall` | RO Zeilen `rev_cation_nonbonded`, `rev_cation_wall` |

### 2.3 Parameterzahl

Je Element angepasst: Paarterm 6, Valenzzustand 3, Winkel 2, Torsion 2, Inversion 1, Ladung 4, zusammen **18**; dazu 2 Atomwerte
(EA, IE) und die Valenz V_Z aus der Gruppe (nicht angepasst). Global etwa **15**. Paartabelle d_ij: bis 15. Für H, C, N, O
(Stufe 0 und 1) sind das 72 + 15 + bis 6 Paarwerte, in Stufe 0 (nur Paar- und Valenzterm) 36 + 9. Für H bis Rn (86 Elemente)
etwa 1550 angepasste Zahlen. Das ist dieselbe Größenordnung je Element wie GFN-FF (Vermutung nach den Tabellen in `gfnff_par.h`,
nicht gezählt). "Wenige Parameter" heißt hier ehrlich: **keine Regeln** (keine Hybridisierungs-, Ring-, pi-, Onium-, H-Brücken-
oder Fragmentregel; revgfnff hat dafür rund 60 Schalterzeilen in RO Abschnitt 3), nicht weniger Zahlen je Element.

### 2.4 Ladungszustände, Radikale, Spin

- **Plätze.** Jedes Atom mit Restvalenz u'_i > 0 ist ein Platz für u'_i Orbitale, neutral einfach besetzt (Radikal), doppelt
  besetzt Anion (freies Elektronenpaar), leer Kation. Jedes Atom mit freiem Elektronenpaar und Überkoordination o_i ist ein
  Onium-Platz mit Formalladung +c_i, 0 <= c_i <= o_i; der Rest o_i - c_i kostet Hypervalenzenergie h_Z.
- **Bilanz.** sum (Besetzungsüberschuss der Plätze) = sum c_i - Q für die Gesamtladung Q. NH4+ (Q = +1): c_N = 1, kein
  Überschusselektron. NH4 neutral (der Fall H3O + H aus L5): das Elektron findet keinen freien Platz und muss entweder auf das
  entfernte H (Hydrid, teuer) oder in die Hypervalenz; beides ist ungünstiger als das Radikalpaar, ohne dass eine Regel das
  entscheidet.
- **Verteilung.** Minimierung über die Besetzungen mit linearer Platzenergie (EA, IE im Valenzzustand), Coulomb zwischen
  verschiedenen Trägern, dem Feld der Polarisationsladungen und einem Entropieterm tau (x ln x + (1 - x) ln(1 - x)) je Platz. Die
  lineare Platzenergie ist die Lehre aus L4: ein quadratischer Selbstterm (EEQ) verteilt eine Ladung zu bereitwillig; ein
  linearer lokalisiert sie, und Delokalisierung entsteht nur dort, wo die Geometrie sie über pi anzeigt (Acetat: zwei O mit je
  u' = 0,5). Die Energie ist variationell in Besetzungen und Split-Charges; die Kräfte brauchen deshalb keine adjungierte
  Lösung.
- **Spin.** Die Zahl ungepaarter Elektronen ist Eingabe und begrenzt die Zahl der Paarungen. Im Normalfall (niedrigster Spin)
  wirkt sie nicht. Für Hochspin wird die Paarung der betroffenen Plätze gesperrt (kein pi, keine Sigma-Anziehung zwischen zwei
  Radikalplätzen). Energieunterschiede zwischen Spinzuständen am selben Atom (Carben, O2, Übergangsmetalle) bekommt das Feld
  nicht; das ist eine Grenze, kein offener Punkt.

### 2.5 Gradienten und GPU

Alle Größen sind geschlossene, glatte Funktionen der Abstände (Glättungen statt min/max). Der Gradient entsteht durch
Rückwärtsdurchlauf derselben drei Durchläufe (wie die Kette dE/dCN in D4 und EEQ). Jeder Durchlauf ist eine Summe über die
Nachbarliste: das passt auf die vorhandenen Paarkerne der GPU-Backends. Zwei lineare bzw. konvexe Lösungen je Schritt:
Split-Charges (symmetrisch positiv definit, vorhandene PCG-Löser) und Trägerbesetzungen (wenige Plätze, Newton mit 3-6
Schritten; Vermutung). Kein Eigenwertproblem. Pflichtprüfungen: FD der zusammengesetzten Fläche, Strukturtests
(Translation, Rotation, Permutation), NVE-Drift.

### 2.6 Kosten

Gemessen im Projekt (PT, CPU, Sekunden je Einzelpunkt, n = 5 bzw. 3): 173 Atome gfnff 0,04, gfn2 0,22; 1410 Atome 0,14 gegen
18,27; 2910 Atome 0,36 gegen 135,81. Schätzung für vbo (nicht gemessen): Paarterm und Buchhaltung über einen Bindungs-Cutoff
von etwa 3 Angström, Tripel und Quadrupel über alle Paare mit n > 0,01 statt über eine feste Liste: **1,5- bis 4-mal GFN-FF**,
also bei 1410 Atomen weiter 30- bis 90-mal schneller als GFN2 und bei 2910 Atomen 90- bis 250-mal. Gegen ML-Potentiale: das
vorhandene Delta-ML kostet 11-25x GFN-FF (Root-CLAUDE.md).

Bekannte Schwäche des Entwurfs: die H-Brücke ohne eigenen Term. GFN-FF erreicht S66/WATER27-Klasse 7,76 (32,5), n = 261 (DB
Abschnitt 2), und die Wasserdichte brauchte in revgfnff eine eigene H-O-Zeile (1,078 -> 1,011, n = 3, RO Zeile
`rev_well_table`). Rückfallebene: ein gerichteter Zusatzterm -c_Z n(H...B) LP_B, ohne Liste, 1 Parameter je Akzeptorelement.

## 3. Daten und Training

### 3.1 Referenzen

| Zweck | Daten (vorhanden, sofern nicht anders gesagt) | Referenzniveau | Rolle |
|---|---|---|---|
| Mulde und Krümmung | 14 starre Streckkurven, 210 Punkte (`test_cases/revgfnff_q15/q15_ref.json`); r2SCAN-3c-Hessians derselben 14 Spezies (Q22) | DLPNO-CCSD(T)/aug-cc-pVTZ; r2SCAN-3c | Training (7) und Hold-out (7), nach Elementpaar getrennt |
| BDE, Radikale | 20 Fragmentgrößen (EN M2/M5, Q33); RSE43 (43), YBDE18 (18), ALKBDE10, W4-11 (140) | r2SCAN-3c (UKS) bzw. GMTKN55-Referenzen | Training W4-11 und Fragmente; RSE43 Hold-out (das Hindernis aus Q33) |
| Reaktionen | GMTKN55: G2RC, FH51, BSR36, DARC, ISO34, ISOL24, BH76RC, DC13 (1505 Reaktionen insgesamt, DB Abschnitt 1) | veröffentlichte Referenzen | Leave-one-set-out |
| Barrieren | BH76, BHPERI, BHDIV10, PX13, WCPT18, INV24 (194 Barrieren, 156 TS-Geometrien, DB Abschnitt 1); 20 SN2-TS mit DLPNO (WP 2a "Done") | veröffentlichte Referenzen; DLPNO | erst ab Stufe 1; getrennt nach intrinsischem Fehler und Reaktionsfehler |
| Pfade | 8 r2SCAN-3c-Pfade, 188 Frames (`test_cases/revgfnff_caffeine_react/5k`) | r2SCAN-3c | nur beschreibend (n = 1 je Pfad) |
| Ladungszustand | 35 Trainings-Anionen, Hold-outs 1-4 mit 14 + 20 + 20 + 38 Anionen, 29 Kationen (Q29, Q31); PA26, G21IP, G21EA; 7 Protonentransfer-Scans (WP 2a F0.2) | DLPNO | alle vorhandenen Anionen gelten als **verbraucht** (Formwahl kennt sie); Stufe 2 braucht einen neuen versiegelten Satz |
| Nichtkovalent, Konformere | S66, S22, WATER27, AHB21, IL16, CHB6, HAL59; ACONF, MCONF, PCONF21, SCONF, Amino20x4; S30L-CI (30) | veröffentlichte Referenzen | Wächter, nie im Training der Bindungsterme |
| Metalle | MOR41 (41), ALK8, AL2X6, CHB6, M(H2O)n | DLPNO u. a. | Stufe 3; MOR41 zweifach kreuzvalidiert wie RO Zeile `rev_tm_x_depth` |
| Kräfte abseits des Minimums | fehlen; Vorschlag: GFN2-Kräfte auf 300-K-MD-Frames kleiner Moleküle als billige Masse, r2SCAN-3c auf einer Stichprobe | GFN2 (nur Form, nicht Energie) | neu zu erzeugen, braucht Betreiberfreigabe |

### 3.2 Verlustfunktion

Summe normierter Teilverluste, jeder als Verhältnis zu einer festen Skala, damit kein Satz dominiert:
(1) Reaktionsenergien: MAD je Satz geteilt durch den mittleren Referenzbetrag des Satzes (WTMAD-2-Gewichtung);
(2) Kurven: |ln(Anstieg Modell / Anstieg Referenz)| bis 1,25 Re und Form-RMS (die Q15-Metriken);
(3) Geometrie: Kraft an der Referenzgeometrie soll null sein, plus Verhältnis der Kraftkonstanten (Q22-Metrik);
(4) Barrieren: intrinsischer Fehler I und Reaktionsfehler getrennt (L7);
(5) Wächter als Nebenbedingung: Konformere und S66 dürfen eine Schwelle nicht überschreiten, sie werden nicht minimiert.
MB16-43, G21IP, DIPCS10, SIE4x4 bleiben außerhalb des Verlusts (dominieren sonst alles: MB16-43 trägt 62 % der
Metall-Fehlersumme, Q39 Abschnitt 1).

### 3.3 Hold-out-Strategie und Fallen

- **Je Stufe ein versiegelter Satz**, vor der ersten Anpassung benannt, einmal benutzt (wie Hold-out 4).
- **Leave-one-set-out** auf GMTKN55 und **Leave-one-Elementpaar-out** für die Kombinationsregeln (sagt die Regel das Paar
  vorher, bevor d_ij gesetzt wird?).
- **Formwahl ist Anpassung.** Wer die 14 Kurven gesehen hat, bevor er die Form wählt, hat sie verbraucht (Q16 sagt das von
  sich selbst). Dieser Entwurf kennt alle in Abschnitt 1 genannten Daten; unverbraucht sind nur Daten, die es noch nicht gibt.
- **n = 1 je Pfad:** Pfade zählen nie als Kriterium, nur Klassen mit mindestens 3 unabhängigen Fällen.
- **Referenzfehler:** r2SCAN-3c ist für SN2 keine Referenz (mittleres |I| 10,83, n = 4); wB97X-3c MAD 3,18 gegen DLPNO, n = 20
  (WP 2a "Done"). Gestreckte Bindungen und Radikale in r2SCAN-3c (UKS) sind einige kcal/mol unsicher (EN, "Größte Unsicherheit").
- **Basis:** jeder Term tritt gegen "Term weggelassen" und, bei Ladungszuständen, gegen "Konstante je Element" an.
- **Konstantenquelle** ausweisen: dieselben Daten gaben 8,4 oder 3,8 je nachdem, woher die Konstante kam (Q29 Abschnitt 1).
- **Caches und Topologiedateien** entfallen, weil vbo keine Topologie speichert; die GMTKN55-Energien dürfen trotzdem nicht aus
  `_run/energies.json` kommen (Root-CLAUDE.md, Validation Traps).

## 4. Erwartung gegen GFN-FF, ReaxFF, GFN2 und ML-Potentiale

Vergleichszahlen aus DB Abschnitt 2 (gfnff, gfn2 auf demselben Harness, n je Klasse) und Q33/Q37 (b2). Die Spalte vbo ist eine
Schätzung, keine Messung; Untergrenze = bester Fall nach Stufe 2, Obergrenze = was ich als Misserfolg werten würde.

| Klasse (n) | gfnff | b2 | gfn2 | vbo, Erwartung (bester Fall bis Misserfolg) |
|---|---:|---:|---:|---|
| Konformere (285) | 1,49 (6,2) | nicht getrennt gemessen | 1,41 (5,9) | 1,5 bis 3,0 (6 bis 13): eher schlechter als GFN-FF |
| Nichtkovalent neutral (261) | 7,76 (32,5) | - | 1,11 (4,6) | 3 bis 8 (13 bis 33) |
| Nichtkovalent geladen (43) | 38,9 (163) | CHB6 2,4 (n = 6) | 3,81 (15,9) | 5 bis 15 (21 bis 63) |
| Isomerisierung (102) | 31,5 (132) | - | 6,9 (28,9) | 8 bis 20 (33 bis 84) |
| Barrieren (194) | 42,9 (180) | BH76 26,97 (113) (Q33 Abschnitt 1, Kontrollen) | 9,6 (40,2) | 10 bis 25 (42 bis 105) |
| Atomisierung W4-11 (140) | - | 46,84 (196) | - | 10 bis 25 (42 bis 105) |
| Fragment-BDE, Median (20) | - | 28,4 (119) | - | 5 bis 12 (21 bis 50) |
| PA, Hold-out (38) | - | 20,12 (84,2); Konstante 9,77 (40,9) | nicht gemessen | 8 bis 16 (33 bis 67); unter 8 halte ich für nicht erreichbar |
| MOR41 (41) | 62,6 (262) | 56,2 (235) | nicht gemessen | Stufe 3: 25 bis 45 (105 bis 188); revgfnff-Opt-in erreichte 33,93 kreuzvalidiert 34,07 (RO) |
| S30L-CI ohne Metall (28) | 6,14 (25,7) | 6,20 (25,9) | - | 5 bis 10 (21 bis 42) |

- **Gegen GFN-FF:** besser bei allem, was Bindungen ändert, bei Radikalen, bei Ladungszuständen und in der Energieerhaltung
  reaktiver MD (Ziel: Drift unter 0,1 kcal/mol/ps statt -6,3 bzw. -1,1; Vermutung). Nicht besser, anfangs schlechter: Konformere,
  H-Brücken, Wasser.
- **Gegen ReaxFF (m):** ReaxFF hat je Chemie einen eigenen Parametersatz mit Paar-, Winkel- und Torsionstabellen je
  Elementkombination; innerhalb seines Trainingsbereichs wird es genauer sein als vbo. Der Anspruch von vbo ist ein einziger Satz
  mit Kombinationsregeln, D4 und Ladungszuständen. Projektzahlen zu ReaxFF gibt es nicht.
- **Gegen GFN2:** nicht besser in der Genauigkeit, außer in einzelnen Klassen, in denen GFN2 selbst schwach ist (BH76 17,2 (72),
  n = 76; Reaktionen geschlossenschalig 67 (280), n = 333, dominiert von MB16-43; DB Abschnitt 2 und 3). Der Gewinn ist die Zeit
  (Abschnitt 2.6) und die Systemgröße (GFN2 scheiterte bei 7320 Atomen am Speicher, PT).
- **Gegen ML-Potentiale (m):** in deren Trainingsbereich um ein Mehrfaches ungenauer. Vorteile: Kosten auf der CPU,
  langreichweitige Elektrostatik und Dispersion, Ladungszustände, das ganze Periodensystem mit wenig Daten, vorhersagbares
  Verhalten außerhalb der Trainingsdaten.
- **Ehrlich nicht erreichbar:** quantitative Barrieren (unter 3 kcal/mol; die Marcus-Untergrenze mit exakten Reaktionsenergien
  liegt schon bei 4,3, n = 14, WP 2a F0.1); Spinzustandsenergien; Mehrzentrenbindungen und künstliche Cluster (MB16-43);
  Übergangsmetall-Katalyse auf unter 20 kcal/mol; PA unter etwa 8; Feinheiten von Aromatizität und Antiaromatizität; angeregte
  Zustände; Wasser auf dem Niveau eines dafür gebauten Wassermodells.

## 5. Fahrplan

| Stufe | Inhalt | Kleinster lauffähiger Stand | Aufwand | Risiko | Gate (vorab, Messung) |
|---|---|---|---|---|---|
| 0 | Python-Prototyp, H, C, N, O, neutral: Buchhaltung, Paarterm, Valenzzustand; keine Winkel, keine Ladung; starre Geometrien | Skript, das Energie und Buchhaltungsgrößen für eine xyz-Datei ausgibt | 1-2 Wochen Agent, keine Rechenlast | niedrig | G0a: Fragment-BDE Median <= 10 (b2 28,4) im LOO, n = 20; G0b: Anstieg bis 1,25 Re im Band 1/1,5 bis 1,5 bei >= 6 der 7 Hold-out-Kurven; G0c: RSE43 nicht schlechter als b2 11,78 (n = 43, Hold-out); G0d: geschlossenschalige Moleküle ohne Radikalplatz >= 90 % (heute 77 %, P3 post hoc). Verfehlt G0c oder G0d: Paarungsformel ersetzen (Abschnitt 7.1), dann erneut; zweimal verfehlt: Entwurf verworfen |
| 1 | C++ als `-method vbo` im `FFWorkspace`: alle bonded-Terme, D4, EEQ nur mit Gesamtladungsbedingung, neutrale Systeme und Radikale; Optimierung und MD | `-sp`, `-opt`, `-md` für organische neutrale Moleküle | 4-6 Wochen | mittel | FD-Prüfung 1e-6 Eh/A; Strukturtests; NVE-Drift <= 0,1 kcal/mol/ps in einer reaktiven Box bei 800 K (n >= 10 Seeds); Konformere <= 3,0 und S66 <= 8 (Wächter); GMTKN55-Reaktionsklassen im Leave-one-set-out besser als b2 |
| 2 | Ladung: Split-Charges mit Bindungskapazität, Träger, Atomanker; Anionen, Kationen, Protonentransfer, SN2, Ionenpaare | geladene Systeme in `-sp` und `-md` | 6-8 Wochen, 100-250 Kernstunden DLPNO (Freigabe nötig; Hold-out 4 kostete 96,3 für 38 Anionen, Q31) | hoch | PA auf einem neuen versiegelten Satz (>= 30 Anionen, >= 30 Kationen) <= 0,85 x Konstante je Element, Elementwächter wie Q30; PX13 und WCPT18 nicht schlechter als b2; keine Kollapse in 50 geladenen Wasserclustern |
| 3 | Periodensystem (p-Block, s-Block-Ionen, dann Übergangsmetalle), Zellen mit Ewald, GPU-Kerne (CUDA zuerst), ALPB | Parameterdatei je Element, GPU = CPU auf 1e-11 Eh | 2-3 Monate | mittel bis hoch | MOR41 zweifach kreuzvalidiert <= 40; HEAVY28, HAL59, PNICO23 als Wächter; Parität CPU/GPU |
| 4 (optional) | regionales Delta-ML, Spinzustände | - | offen | - | eigene Studie |

### 5.1 Schlüsselentscheidungen und die Messung, die sie widerlegt

| Entscheidung | Widerlegende Messung | Mit vorhandenen Daten machbar? | Stand |
|---|---|---|---|
| Bindungsordnungserhaltung trägt die H-Übertragung | Summe der zwei Ordnungen am Brücken-H der Referenz-TS weit weg von 1 | ja, gemacht (P1) | gestützt, knapp: Median 0,863 (b = 0,26), 1,096 (b = 0,37) |
| Ein Radius je Element genügt für r0 | Valenzsummen an Gleichgewichtsgeometrien streuen | ja, gemacht (P2) | für C, H wie registriert gestützt; für N, F, P, Cl widerlegt (beschreibend) -> Paartabelle nötig |
| Geschlossene Paarungsformel trennt Radikal und geschlossene Schale | Restvalenz an GMTKN55-Molekülen | ja, gemacht (P3) | Radikale gestützt (90,4 %), geschlossene Schale wie registriert **widerlegt** (47,7 %); mit kompakter Ordnung post hoc 63,5 % bzw. 77,3 % |
| Kovalente Ordnung genügt für SN2 | Summe der axialen Ordnungen am C im TS | ja, gemacht | 0,36 bis 0,60 statt 1 (n = 1 bis 3): SN2 braucht den Ladungsteil (Stufe 2), Hypothese |
| Eine Repulsion für gebundene und nichtgebundene Paare | S66-Kurven und Streckkurven zugleich im Band | ja, in Stufe 0 (S66-Geometrien vorhanden) | offen |
| Lineare Trägerenergie schlägt die Elementkonstante | PA-Hold-out | nein, braucht einen neuen Satz | offen, Stufe 2 |
| H-Brücke ohne eigenen Term | WATER27, S66-H-Brücken, Wasserdichte | teils (statisch ja, Dichte braucht MD) | offen, Stufe 1 |
| Kosten 1,5-4x GFN-FF | Zeitmessung des Prototyps | nein | offen, Stufe 1 |

## 6. Wiederverwendung aus curcuma und eigene Messungen

### 6.1 Komponenten

| Komponente | Datei | Nutzbar? |
|---|---|---|
| EEQ-Löser (Cholesky, PCG/PPCG, Batched), Gesamtladungsbedingung | `src/core/energy_calculators/ff_methods/eeq_solver.cpp`, `.h` | Lösungsverfahren ja; die Matrixaufstellung (Phase 1, Fragmentbedingungen, dgam) nicht |
| Split-Charge-Code (`rev_charge_model sqe`) | derselbe Löser, Parameter `rev_sqe_*` in `gfnff.h` | als Vorlage; kappa an die Bindungsordnung zu koppeln ist neu |
| Ewald, externe Ladungen | `ff_methods/ewald.cpp`, `external_charges.cpp` | ja |
| D4 (Referenz-C6, Koordinationszahl, Ladungsskalierung) | `dispersion/d4_evaluator.cpp`, `d4param_generator.cpp`, `d4_ncoord.cpp` | ja, unverändert |
| Koordinationszahl mit Ableitung | `ff_methods/cn_calculator.cpp` | ja; Muster für die Durchläufe |
| Stetige Bindungsordnung, erf-Schalter | `ff_methods/rev_bond_order.h` | als Vorlage (84 Zeilen) |
| Energie- und Gradientenmaschine, Threading, Termstruktur | `ff_methods/ff_workspace.cpp`, `ff_terms.h`, Beispiel eines kleinen Feldes `ff_workspace_uff.cpp` (364 Zeilen) | ja: vbo als weiterer Termsatz `ff_workspace_vbo.cpp`; der GFN-FF-Teil `ff_workspace_gfnff.cpp` (5892 Zeilen) nicht |
| Topologie-Perzeption (Hybridisierung, Ringe, pi-Systeme, Hückel) | `gfnff_method.cpp`, `huckel_solver.cpp` | **nicht** im Rechenpfad; `huckel_solver.cpp` nur als Rückfallebene für die Paarung (7.1) und als Diagnose |
| Fragmentladungs-Ensemble, react-Topologie, Eckenblend | `gfnff_frag_charge.cpp`, react-Teile in `gfnff_method.cpp` | nein (genau das soll entfallen) |
| GPU-Backends, Plugin-Schnittstelle | `gpu_plugin_abi.h`, `ff_methods/cuda/gfnff_kernels.cu`, `ff_workspace_gpu.cu`, `eeq_solver_gpu.cu`, `ff_methods/rocm/` | Infrastruktur, Paar- und EEQ-Kerne als Muster; neue Kerne für die Buchhaltung; erst Stufe 3 |
| ALPB | `ff_methods/alpb_solvation.cpp` | ja, braucht nur Ladungen; neu zu parametrisieren ist nichts, zu prüfen alles |
| Methodenfabrik, Parameter-Registry | `method_factory.cpp`, `src/core/parameter_macros.h` | ja; Lehre aus Known Issue #31: Fallback im Konstruktor und PARAM-Default aus einer Quelle |
| Delta-ML | `ml_methods/deltaml_method.cpp` | Stufe 4 |
| Tests und Messwerkzeuge | `scripts/struct_invariants.py`, `scripts/gen_struct_tests.py`, `test_cases/struct_test_policy.json`, `scripts/gradient_compare.py`, `scripts/gmtkn55_reactions.py`, `scripts/refset_regression.py`, `scripts/revgfnff_scorecard.py`, `scripts/perf_table.py` | ja; die Scorecard ist an revgfnff-Schalter gebunden und braucht eine Methodenoption (nicht geprüft) |
| Referenzdaten | `test_cases/GMTKN55-testset`, `MOR41-testset`, `s30lci_test_set`, `revgfnff_q15` (Kurven), `revgfnff_q2b_evb/f14_species_table.json` (PA-Tabelle), `revgfnff_caffeine_react/5k` (Pfade) | ja; die ORCA-Rohdaten der Hold-outs (`_q0_orca/jobs`) liegen nicht im Repository |

### 6.2 Eigene Rechnungen (nur Auswertung vorhandener Geometrien)

Skripte im Sitzungs-Scratchpad (`bo_check.py` bis `bo_check5.py`), nicht im Repository; sie lesen nur `struc.xyz`, `.CHRG`,
`.UHF` aus `test_cases/GMTKN55-testset`. Kovalenzradien: Pyykkö-Einfachbindungsradien aus dem Gedächtnis (ungeprüft: H 0,32,
C 0,75, N 0,71, O 0,63, F 0,64, P 1,11, S 1,03, Cl 0,99 Angström). Hypothese und Kriterium standen jeweils im Skriptkopf, bevor
es lief.

**P1, Bindungsordnungserhaltung am Brücken-H.** Hypothese: mit n = exp((r0 - r)/b), b = 0,26 Angström (Pauling (m)), r0 aus
den Nicht-TS-Strukturen von BH76, liegt die Summe der zwei größten Ordnungen eines Brücken-H in den BH76-TS im Median in
[0,85; 1,15] bei Quartilsabstand unter 0,25; sonst widerlegt. Ergebnis: Median 0,863, Quartilsabstand 0,118, Bereich 0,56 bis
1,24 (n = 20 H in 20 TS): **gestützt, am unteren Rand**. Beschreibend: b = 0,37 gibt 1,096 / 0,078 (n = 22); PX13 und WCPT18
0,774 / 0,258 (b = 0,26, n = 67) und 0,999 / 0,155 (b = 0,37, n = 76). SN2-Kohlenstoff: Summe der zwei axialen Ordnungen 0,36
(b = 0,26, n = 1) und 0,46 bis 0,60 (b = 0,37, n = 3; r0 von C-Cl und C-F aus je einer Struktur): die kovalente Erhaltung gilt
dort nicht, passend zu "Anionic SN2 is a Coulomb problem" (DB Abschnitt 3).

**P2, Valenzsumme im Gleichgewicht mit einem Radius je Element.** Hypothese: mit b = 0,26 liegen >= 80 % der C-Atome bei
4 +- 0,4 und >= 80 % der H-Atome bei 1 +- 0,15 (neutrale geschlossenschalige GMTKN55-Strukturen ohne TS- und Radikalsätze,
n = 1239 Strukturen); unter 60 % widerlegt. Ergebnis: C 91,1 % (n = 6617), H 98,6 % (n = 10604): **gestützt**. Beschreibend
(nicht registriert): O 93,1 % (n = 1321), S 80,3 % (n = 71), aber N 28,3 % (Median 3,73, n = 907), F 12,8 % (n = 149), P 27,5 %
(n = 120), Cl 40,2 % (n = 92). Post hoc: eine einheitliche Elektronegativitätskorrektur (0,09 Angström je Pauling-Einheit (m))
hebt N auf 82,8 %, senkt aber O auf 3,9 % und C auf 53,7 %. Lesart: die Lage r0 braucht mehr als eine Zahl je Element; daher
die Paartabelle d_ij in 2.2.

**P3, Paarungsformel trennt Radikale von geschlossenen Schalen.** Hypothese: mit der Buchhaltung aus 2.1 (Pauling-Rohordnung,
b = 0,37, nicht angepasst) haben (a) >= 80 % der neutralen geschlossenschaligen Moleküle aus H, C, N, O, F, Cl eine gesamte
Restvalenz F < 0,5 und (b) >= 70 % der Dubletts 0,5 <= F <= 1,5; widerlegt bei (a) < 60 % oder (b) < 50 %. Ergebnis:
(a) 47,7 % (n = 1340): **widerlegt**; (b) 90,4 % (n = 83): gestützt. Ursache von (a), post hoc: der lange Ausläufer der
Exponentialform zählt 1,3-Kontakte mit (je 0,05 bis 0,07), die Valenzerhaltung kürzt daraufhin echte Bindungen; 16,6 % der
C- und 27,7 % der O-Atome zeigen u' >= 0,2. Post hoc mit der kompakten Rohordnung (a = 0,30, q = 6, vor dem Lauf aus der
Forderung w = 0,5 bei 1,22 r0 gewählt, nicht angepasst): (a) 63,5 % (zwischen den Schwellen, nicht entscheidbar), Moleküle ohne
Atom mit u' >= 0,2: 77,3 % (vorher 36,3 %); C 5,7 %, O 8,3 %, N 4,1 % der Atome; Dubletts 92,8 % mit Median F = 1,00 und
Quartilen 1,00 / 1,01 (n = 83); Dublett-TS 88,0 % (n = 25). Geschlossenschalige TS (BHPERI, INV24, WCPT18) zeigen Restvalenz
(Median F 0,90, n = 76): das Hindernis (ii) aus Q33 besteht in der Buchhaltung fort und muss über die Energie des
Valenzzustands, nicht über eine Radikalmarke, behandelt werden. Verbleibende Fehlfälle der geschlossenen Schale: neutrale
Ionenpaare (IL16, F bis 8,0: braucht die Träger aus 2.4), verzweigte und annelierte pi-Systeme (ISOL24, MCONF, Amino20x4).
Nicht geprüft: jede Energie; die Messungen betreffen nur die Buchhaltung an Referenzgeometrien.

## 7. Verworfene Alternativen und Unsicherheiten

### 7.1 Verworfen oder zurückgestellt

| Alternative | Grund |
|---|---|
| revgfnff weiter ausbauen | Die Lehren L1, L2, L4, L5 betreffen den Kern von GFN-FF (Fragmentladung, Hybridisierung, Listen); 60 Schalterzeilen und zwei pausierte Linien (Energetik, Ladungszustand) nach je zwei Negativergebnissen (Labor 19.12.) |
| ReaxFF-Form übernehmen (m) | Bindungsordnungskorrekturen und Tabellen je Elementtripel und -quadrupel: viele Parameter je Chemie, kein Ladungszustand, bekannte Schwäche bei Ladungstransfer über große Abstände. Übernommen wird nur die kompakte Rohordnung |
| Zweizustandsmodell (EVB) je Reaktion | im Projekt gemessen und gestoppt: Marcus linear 4,3 gegen EVB 9,5-11,5 (n = 14), Kopplungen für N, P nicht übertragbar (WP 2a) |
| EEQ mit ganzzahliger Fragmentladung | Ursache von 83-99,9 % der Sprünge (Q41) |
| EEQ ohne Fragmentbedingung, sonst unverändert | bekannte Überdelokalisierung; PA-Antwort doppelt zu groß (L4) |
| Hückel oder Tight-Binding für alle Nicht-Sigma-Elektronen in jedem Schritt | genauer für delokalisierte Radikale und Anionen, aber Eigenwertproblem je Schritt, Blockgrenzen sind wieder diskret, GPU-Portierung aufwendig. **Zurückgestellt als Rückfallebene**, falls die Paarungsformel G0c/G0d verfehlt; `huckel_solver.cpp` existiert. Zwischenform: die Paarung zwei- bis dreimal iterieren |
| Reines ML-Potential (eigenes oder fertiges Grundmodell) | Kosten je Schritt (L9), Ladungszustände und Langreichweite nur mit Zusätzen, Datenbedarf für das ganze Periodensystem; für den Betreiber kein Kraftfeld im Sinn des Auftrags. Als Vergleichsgegner in Stufe 1 sinnvoll (nicht geprüft, ob eines lokal verfügbar ist) |
| Netz erzeugt Parameter je Molekül | trägt nur statisch, kann keine Reaktion (WP 2a "Agreed"); dreimal negativ gemessen (ML B, Punkt 2) |
| Lennard-Jones-artige oder Zwei-Term-Potenzmulde | nicht besser als Morse (Q18, Q20, n = 14) |
| Eigener H-Brücken-Dreikörperterm mit Liste | Listen mit Auffrischung sind eine Unstetigkeitsquelle (RO Zeile H-bond, #33); zurückgestellt als gerichteter Zusatzterm ohne Liste |
| Koordinationszahl-Terme für Übergangsmetalle | kein Zusammenhang mit dem MOR41-Fehler (Q40, Q42) |

### 7.2 Die drei größten Unsicherheiten

1. **Ladungsträger (Stufe 2).** Ob lineare Platzenergie plus begrenzte Polarisation die PA besser trifft als eine Konstante je
   Element, ist offen; in revgfnff sind mindestens neun geprüfte Routen daran gescheitert (WP 2a F1.3 bis F1.20, Q31), und die dortige SQE-Probe war negativ
   (0 von 10, WP 2a F1.11; allerdings unter Schonung und mit dem GFN-FF-Bindungsterm). Scheitert das auch hier, bleibt ein Feld
   für neutrale Systeme und Radikale; Ladungszustände kämen dann aus einer Konstante je Element ohne Substituentenantwort.
2. **Die Paarungsformel für pi-Systeme.** P3 zeigt, dass Radikale sauber erkannt werden (92,8 %, n = 83, post hoc), aber 23 %
   der geschlossenschaligen Moleküle einen falschen Radikalplatz tragen. Ob die Energie darauf empfindlich reagiert, ist nicht
   gemessen. Das ist das Hindernis, an dem Q33 scheiterte, in anderer Gestalt.
3. **Nichtkovalente Qualität ohne eigene Terme.** GFN-FF ist bei Konformeren so gut wie GFN2 (1,49 gegen 1,41, n = 285). Ein
   Feld, das Reaktionen kann, aber Konformere bei 3 und Wasser schlecht trifft, ist für die meisten Anwendungen des Betreibers
   (Konformerensuche, Lösungs-MD) kein Ersatz, sondern eine Ergänzung.

Dazu eine Unsicherheit der Studie selbst: die Erwartungswerte in Abschnitt 4 sind Schätzungen aus Analogie, keine Messung; die
einzigen Messungen dieser Studie (6.2) betreffen Buchhaltungsgrößen an Referenzgeometrien, keine Energie.

## 8. Was geprüft wurde und was nicht

Die Projektzahlen in den Abschnitten 0, 1 und 4 sind aus den in dieser Sitzung gelesenen Stellen der genannten Dateien
übernommen und nicht ein zweites Mal gegengeprüft; Zahlen aus den Labor-Zusammenfassungen (Q14, Q34, Q38) habe ich nicht im
Originaldokument nachgeschlagen; die Dateipfade in 6.1 existieren (Skriptprüfung am 19.12.2026). Nicht geprüft: die Formeln in
2.2 als Code; die Kostenschätzung; die Zahl der GFN-FF-Parameter je Element; alle Literaturaussagen (m); ob die Scorecard mit
einer anderen Methode läuft; ob ein fertiges ML-Potential lokal verfügbar ist. Die fünf eigenen Auswertungen sind je einmal
gelaufen, deterministisch, ohne Zufallszahlen. Menschliche Prüfung steht aus.
