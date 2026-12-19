# Neues allgemeines reaktives Kraftfeld: Designstudie B (19.12.2026)

AI-generiert (Claude Fable, Designer B), nicht von einem Menschen geprüft. Eine Designstudie: kein Quellcode geändert,
kein Commit, keine ORCA-Rechnung, keine MD, keine Netzabfrage. Stand: Branch `revgfnff`, HEAD `99f132bf`.
Eigene Rechnungen: 370 Einzelpunkte (`-sp`, gfn2 und gfnff auf 185 vorhandenen Strukturen) mit einer Kopie von
`test_cases/revgfnff_q37/curcuma_b2` (md5 `477e49a0`), 1 Thread je Lauf, 2 Läufe gleichzeitig, dazu auswertendes Python.
Vorregistrierung, Skripte und Ergebnisdateien: `test_cases/ff_design_b/` (ungetrackt; `PREREG.md`, `m1_*`, `m2_*`, `m3_*`, `m4_*`).
Einheiten: kcal/mol, kJ/mol in Klammern (x 4,184). Jede Zahl trägt n und Quelle. Literatur steht nur aus dem Gedächtnis
da und ist als ungeprüft markiert.

Unabhängigkeit: `docs/FF_NEW_REACTIVE_DESIGN_A_2026-12-19.md` wurde nicht gelesen. Bekannt ist mir aus dem Commit-Titel
von `99f132bf` und der Changelog-Zeile nur dessen Schlagzeile (Arbeitsname vbo, kontinuierliche Valenzbuchhaltung, keine
diskrete Topologie in der Energie, Ladungszustandsenergie an Atomdaten verankert). Überschneidungen in diesen Punkten
sind möglich und folgen aus denselben Lehren; die Ausführung hier ist ohne Kenntnis von A entstanden.

Arbeitsname dieses Entwurfs: **lbf** (Lewis-Buchhaltungs-Feld). Der Name ist ein Platzhalter.

## 0. Kurzfassung

**Empfehlung.** Ein Kraftfeld bauen, das drei Dinge von Anfang an anders macht als GFN-FF:
1. **Keine Topologie, nur Zählung.** Aus der Geometrie entsteht je Atom eine glatte Zahl von Sigma-Partnern (sättigende
   Zählfunktion wie die GFN-FF-Koordinationszahl), daraus glatt verteilte Pi-Bindungen zwischen ungesättigten Nachbarn
   und daraus die Zahl freier (nichtbindender) Orbitale. Es gibt keine Bindungsliste, keine Hybridisierungsklasse, kein
   Fragment und keinen Plan, der wechseln könnte.
2. **Elektronen werden gezählt, nicht equilibriert.** Die Elektronen, die nicht in Bindungen stehen, besetzen die freien
   Orbitale nach einer Fermi-Funktion; die Niveaus kommen aus Atomdaten (Ionisierungsenergie, Elektronenaffinität je
   Element und Koordination). Ammonium (+1), Hydroxid (-1), Radikal, Chlorid und Natriumkation sind dann Besetzungen
   desselben Schemas, mit ganzen Ladungen ohne Fragmentnebenbedingung. Erst danach verschmiert ein Ladungsausgleich mit
   bindungsgebundener Leitfähigkeit die Ladung auf die Nachbarn.
3. **Die Energie ist linear in den Anpassungsparametern.** Bindung, Winkel, Torsion und Inversion sind Summen fester
   Basisfunktionen mal Koeffizient, gewichtet mit den Zählgrößen. Angepasst wird mit regularisierter linearer
   Regression; Leave-one-out, Parameterunsicherheit und Hold-out kosten dann fast nichts.

**Was die eigenen Messungen dazu sagen** (Abschnitt 6, alle vorregistriert):
- M1: GFN2 taugt nicht pauschal als Etikettenquelle für Protonenaffinitäten. Nach einer Konstante je Rolle ist der
  mittlere Fehler gegen DLPNO 7,94 (33,2) auf den 64 Abstimmspezies (Schwelle 5,0; widerlegt), aber 3,09 (12,9) auf den
  38 größeren Anionen von Hold-out 4. Die Fehler sitzen in kleinen Anionen (CN- -53, HCC- -42, CH3- -27).
- M3: "Konstante je Element plus Größenanteil" beschreibt die Protonenaffinität der Kationen (Leave-one-out 15,23 ->
  5,52, n = 29), nicht die der Anionen (22,2 -> 22,0, n = 31; Hold-out 4 wird schlechter, Verhältnis 2,28). Als Ganzes
  widerlegt. Für Amine (PDMAEMA) ist das die günstige Seite.
- M4: Die naheliegende Form der Valenzbuchhaltung (Pauling-Bindungsvalenz, exponentiell) ist widerlegt: im verzerrten
  PDMAEMA-Cluster bekommen 35 bis 41 von 182 Atomen eine falsche Formalladung. Eine sättigende Zählfunktion macht dort
  nur 8 bis 9 Fehler, alle an Carbonylgruppen (fehlende Pi-Bindung), nachträglich gemessen. Daraus folgt Punkt 1 oben
  in der Form "Sigma-Zählung plus Pi-Zuordnung"; die Pi-Zuordnung ist nicht geprüft.
- M2 (Umrechnung): ein Fehler von 1 kcal/mol (4,2 kJ/mol) in der Protonierungsenergie eines Platzes verschiebt den
  Protonierungsgrad um bis zu 0,16 bis 0,40. Für einen Fehler unter 0,10 braucht man 0,24 bis 0,62 kcal/mol
  (1,0 bis 2,6 kJ/mol). Das leistet kein Kraftfeld und auch GFN2 nicht absolut.

**pH und PDMAEMA.** Deshalb wird der pH nicht aus der absoluten Protonenaffinität gerechnet. Der Plan: Protonierungszustände
je Konfiguration sind explizit (das Proton ist ein Atom), der Wechsel geschieht durch Monte-Carlo-Schritte mit einem
Referenzwert je titrierbarer Gruppe, der an den gemessenen pKa einer Modellverbindung geeicht wird. Das Kraftfeld muss
nur die Verschiebung durch die Umgebung liefern (Nachbarladungen, Gegenionen, Wasser, Kettenform). Dafür ist die
Ladungslokalisierung entscheidend, und die liefert die Elektronenzählung von selbst.

**Erwartung.** Zwischen GFN-FF und GFN2: statisch besser als GFN-FF bei Reaktionsenergien, Ladungszuständen und
gestreckten Bindungen, in der Dynamik ohne Energiesprünge; schlechter als GFN2 fast überall, dafür geschätzt 30- bis
50-mal schneller. Untergrenze: es kommt bei der Güte von revgfnff b2 heraus, aber mit glatter Fläche.

**Größte Unsicherheit.** Ob die Elektronenzählung (Pi-Zuordnung plus Fermi-Besetzung) in der Dynamik eindeutig und
glatt bleibt, wenn das elektrostatische Potential die Niveaus verschiebt. Das ist an keiner Stelle gemessen.

## 1. Lehren aus der revgfnff-Linie

Was das neue Feld von Anfang an haben muss, mit dem Befund, aus dem es folgt. "Nicht nachrüstbar" heißt: der Versuch,
es in GFN-FF nachzurüsten, ist dokumentiert gescheitert oder hat eine Kette von Schaltern erzeugt.

| Nr. | Lehre | Befund (Quelle) | nachrüstbar? |
|---|---|---|---|
| L1 | Die Energie darf von keiner Liste abhängen, die sich im Lauf ändert. | In geladenen Wasserboxen tragen Plan-Wechsel des Fragmentladungs-Ensembles 80 bis 100 Prozent der Summe der Energiesprünge (Q41, Antwort). Die echten Unstetigkeiten sind Schweratom-Zusammenschlüsse und -Schnitte der Fragmentierung (543,6) und Drei-Partner-Wechsel (148,0), 5 Läufe (Q43, Antwort). react-NVE verliert -6,3 kcal/mol/ps, n = 6 (REACTIVITY_WP 2a, Status 8.12.). | nein: Fenster, Hysterese, Ecken-Blend, Paarfenster (Q10 bis Q14) haben je ein Symptom verschoben |
| L2 | Die Ladungszustandsenergie braucht einen eigenen Term. EEQ liefert sie nicht. | Fehler der Protonenaffinität 58,8 gegen 10,8 bei Neutralen, n = 18 (REACTIVITY_WP 2a, "Agreed"). Auf Hold-out 4 schlägt "Elementkonstante, Modell ignoriert" (9,77) das Modell mit Konstante (20,12) und jede Dämpfungsvariante (16,32), n = 38 (Q31, Tabelle). Elementkonstante, Funktion der Ladung, EEQ-BC, Dipole, SQE-Härte, EEQ-Refit: alle widerlegt (REACTIVITY_WP 2a, F1.2 bis F1.16). | nein: unter Schonung der GFN-FF-Eigenschaften gab es keine Richtung mit Verhältnis >= 3 (F1.12, F1.16) |
| L3 | Ladung muss lokalisiert sein und in ganzen Einheiten auf getrennten Teilen sitzen, ohne Fragmentbegriff. | PDMAEMA (AB)5, +5: GFN2 setzt +0,84 e auf jede protonierte Seitenkette, GFN-FF/EEQ +0,19 e und +3,34 e auf das Rückgrat, n = 1 Kette (docs/POLYMERBUILD_CHARGE.md, Tabelle). Ursache ist die Selbstenergie proportional q^2 (Vault, Projekte/curcuma Ladungsgruppen im EEQ, "Problem"). Ladungsplatzierung bis 237 kcal/mol (RULES_OVERVIEW 2, Zeile EEQ). | teilweise: Ladungsgruppen von Hand; kein allgemeiner Weg |
| L4 | Freie Valenz (Radikal, unterkoordiniertes Atom) muss eine eigene Größe sein. | GFN-FF parametrisiert ein unterkoordiniertes Atom als Mehrfachbindungsatom; das kostet 18 bis 43 je Bindungsbruch, 13 starre Brüche, n = 1 je Bindung (FABLE_REVIEW_ENERGETICS 0, Punkt 2). Die Emulation einer freien Valenz verbessert die Fragmentenergien (28,4 -> 18,3, n = 20), bricht aber Regel B und die Pfade (Q33, Antwort). | nein: jede Variante kostet RSE43, YBDE18 oder WCPT18 (Q33) |
| L5 | Valenzerhaltung gehört in die Funktionsform. | Paarweise Mulden ohne Valenzerhaltung legen den Übergangszustand H + CH4 78 unter die Edukte, Referenz +12 (Vault, Projekte/curcuma rev-gfnff, Entscheidungen 12./14.9.). Die Onium-Regel macht aus einem Radikalpaar ein Ionenpaar: H3O + H mit Regel um 68,8 gebunden, ohne um 61,6 ungebunden, n = 2 (FABLE_REVIEW_ENERGETICS 0, Punkt 5). | teilweise: Valenzanteil, E_over, Onium-Regeln, je mit Nebenwirkung |
| L6 | Die Bindungsmulde muss bis 1,6 r_e stimmen, nicht nur am Minimum. | b2 erreicht bei 1,25 r_e nur 0,27 bis 0,78 des DLPNO-Anstiegs, 14 Kurven (Q15, Antwort); Ursache ist der an die Krümmung gebundene Morse-Schwanz (Q16, Antwort). X-H-Mulden bei 1,4 r_e 0,36 bis 0,84, n = 8 (FABLE_REVIEW_ENERGETICS 0, Punkt 4). Kraftkonstante am eigenen Minimum 0,82, n = 14 (Q22, Antwort). | ja, aber nur je Bindungsklasse (skip_h) |
| L7 | Metalle brauchen paarbezogene Bindungstiefen und einen Elektronenzähler (X- gegen L-Ligand). | MOR41: 36 von 41 Reaktionen um im Median +46,9 unterbunden, über alle Metalle, kein Hebel in b2 (Q39, Antwort). Koordinationsänderung und ideale Koordinationszahl ordnen den Fehler nicht (Q40: rho +0,21, p 0,20; Q42: rho +0,28, p 0,077; je n = 41). Tiefe je X/L-Valenz: 58,49 -> 33,93, kreuzvalidiert 34,07, n = 41, nur auf MOR41 (RULES_OVERVIEW 3, `rev_tm_x_depth`). | offen |
| L8 | Parameter müssen gemeinsam angepasst werden können. | Die Schonungsregel hat jeden Refit verhindert: 0 von 40 EEQ-Richtungen (F1.12), 0 von 32 Nachbareffekt-Richtungen (F1.16). 3-Ring-Pfade sind nur gut, weil sich zwei Fehler aufheben (Q33, Antwort). | nein |
| L9 | Erst messen, dann bauen; Hold-out und Nullmodell gehören zum Entwurf. | Hebel aus einer Zerlegung hielten dreimal dem gebauten Schalter nicht stand (Vault, RWP-Notiz, Stand 8.12.). Hold-outs waren effektiv 6 bis 8 Gruppenwerte, eine Geometrie je Übergangszustand verschiebt die Barriere um 24 bis 96 (REACTIVITY_WP 2a, "Weakly supported"). | ja (Arbeitsweise) |
| L10 | Der Gradient der vollständig zusammengesetzten Fläche wird gegen finite Differenzen geprüft. | Hessian von revgfnff unsymmetrisch um 2,7e-4 Eh/A^2 (Q22, Check C2); Gradientendefekt am PDMAEMA-Cluster mit Ladungsgruppen (Vault, Labor/curcuma rev-gfnff, Eintrag 31.10. FMA). | ja, als Pflichttor (root CLAUDE.md) |

Was dabei gut war und übernommen wird: das Kation als nicht kovalenter Partner seiner Liganden
(Na+(H2O)6 -3,7 -> -103,1 bei Referenz -108,2; CHB6 52,73 -> 2,41, n = 6; RULES_OVERVIEW 3, `rev_cation_nonbonded`),
die Trennung von Sigma- und Pi-Anteil der Bindungstiefe (DARC 53,15 -> 24,73, n = 14; RULES_OVERVIEW 3, `rev_preset`),
die ionische Bindungstiefe nach Pauling (MB16-43 350,55 -> 306,76, n = 43; RULES_OVERVIEW 3) und das Messgerüst
(Scorecard, Vorregistrierung, Bitgleichheit).

Stand, gegen den gemessen wird (Q37, Tabelle; 2647 Einzelpunkte je Arm): GMTKN55 WTMAD-2 gfnff 92,52, b2 76,92
(n = 1505 Reaktionen); ohne Metall MAD 81,79 gegen 72,98 (n = 1400); MOR41 62,58 gegen 56,21 (n = 41); S30L-CI 10,46
gegen 8,68 (n = 30).

## 2. Architektur

### 2.1 Die tragende Idee in vier Schichten

Alle Schichten sind glatte Funktionen der Koordinaten. Die Reichweite der Zählung ist etwa 2 Kovalenzradiensummen.

**Schicht 1, Sigma-Zählung.** s_ij = 0,5 (1 + erf(-k (r_ij / (f R_ij) - 1))) mit R_ij = r_i + r_j (ein Radius je Element),
k und f global. C_i = Summe_j s_ij ist die Zahl der Sigma-Partner. Die Funktion sättigt bei 1: eine Bindung, die um
0,1 A schwingt, bleibt eine Bindung. Das ist die Form der GFN-FF-Koordinationszahl
(`src/core/energy_calculators/ff_methods/cn_calculator.cpp`). Begründung: Messung M4.

**Schicht 2, Pi-Zuordnung.** Jedes Atom hat N_orb Valenzorbitale (H 1, Hauptgruppe 4, später Übergangsmetalle 9).
Ungesättigt ist u_i = N_orb - C_i - (Zahl der Orbitale, die als freies Elektronenpaar tief liegen, siehe Schicht 3).
Zwischen Sigma-Partnern werden Pi-Ordnungen p_ij >= 0 verteilt: maximiere Summe s_ij g(r_ij) p_ij mit
Summe_j p_ij <= u_i, mit einer quadratischen oder entropischen Regularisierung, damit die Lösung eindeutig und glatt
ist. Das ist ein gebrochenes Zuordnungsproblem (b-Matching); die Regularisierung macht aus zwei gleich guten
Zuordnungen die halbe (Carboxylat: 0,5 und 0,5; Benzol: 0,5 je Bindung). Gelöst wird lokal durch einige
Skalierungsdurchläufe über die Nachbarpaare, Aufwand linear in der Atomzahl. Q33 hat dieselbe Größe diskret gebildet
(b-Matching, dann Hückel für den Rest; Q33, Methode) und nennt den Hybridisierungsbonus als Mechanismus an C und N.
Freie Valenz: phi_i = u_i - Summe_j p_ij.

**Schicht 3, Elektronenzählung.** Elektronen in Bindungen: je Sigma- und Pi-Bindung eines von jedem Partner. Der Rest
N_nb = N_el - Summe_i (C_i + Summe_j p_ij) ist durch Geometrie und Gesamtladung festgelegt und ändert sich stetig,
wenn eine Bindung bricht. Diese Elektronen besetzen die nichtbindenden Orbitale der Atome. Jedes Orbital hat zwei
Niveaus (erstes und zweites Elektron), tabelliert je Element und Zählzustand aus Atomdaten: für C_i = 0 sind es die
Ionisierungsenergien und die Elektronenaffinität des Atoms, für C_i > 0 die des entsprechenden Hydrids oder Radikals
(Beispiel O mit einem Partner: Elektronenaffinität von OH 1,83 eV, aus dem Gedächtnis, ungeprüft). Zwischen ganzen
C_i wird linear gemischt. Besetzt wird mit einer Fermi-Funktion bei einer elektronischen Breite T_e, das chemische
Potential mu folgt aus der Elektronenzahl (eindimensionale Nullstelle, monoton).
Formalladung: q0_i = Z_val,i - C_i - Summe_j p_ij - n_i.

Was dabei ohne Regel herauskommt:

| Fall | Zählung | Ergebnis |
|---|---|---|
| NR3 / NR3H+ | N: C 3, ein Orbital, voll (2) / C 4, kein Orbital | 0 / +1 |
| H2O / H3O+ / OH- | O: C 2, zwei Orbitale voll / C 3, eines voll / C 1, drei voll | 0 / +1 / -1 |
| OH-Radikal | wie OH-, ein Elektron weniger im System | 0, ein halb besetztes Orbital (freie Valenz) |
| Cl- / Cl / Na+ / Na | C 0; 8 oder 7 Elektronen in 4 Orbitalen / 0 oder 1 Elektron | -1 / 0 / +1 / 0 |
| CH3+ / CH3 / CH3- | C: C 3, ein Orbital mit 0 / 1 / 2 | +1 / 0 / -1 |
| Carboxylat | zwei O mit C 1, ein C mit C 3; eine Pi-Bindung, verteilt 0,5 / 0,5 | je O -0,5 |
| Protonentransfer O-H...O | C der beiden O ändert sich gegenläufig, Summe erhalten, wenn s(O1H) + s(HO2) erhalten ist | Ladung wandert stetig mit dem Proton |
| Homolyse gegen Heterolyse | die zwei frei werdenden Elektronen besetzen die tieferen Niveaus | in der Gasphase Radikale (H: -13,6 eV liegt unter dem zweiten Niveau von Cl oder OH); mit Feld der Umgebung Ionen |

Der letzte Punkt ist der Kern von L2 bis L5: Radikal, Ion und Onium sind keine Regeln mehr, sondern Besetzungen. Der
Unterschied zwischen X-Ligand (ein Elektron) und L-Ligand (dativ) am Metall (L7) ist in diesem Schema die Frage, ob
das Ligandorbital ein oder zwei Elektronen mitbringt.

**Schicht 4, Ladungsausgleich und Energie.** Um die Formalladungen q0 herum verschiebt ein Ausgleich Ladung nur
entlang von Bindungen: q_i = q0_i + Summe_j t_ij, t_ij = -t_ji, mit einer Bindungshärte kappa_ij / s_ij, die mit
s_ij -> 0 divergiert (Split-Charge-Form). Getrennte Teile behalten damit ihre ganze Ladung, ohne dass jemand Fragmente
bestimmt. Minimiert wird die übliche quadratische Form (Elektronegativität, Härte, abgeschirmtes Coulomb), eine
lineare Gleichung der Größe N wie in der EEQ.

### 2.2 Funktionsformen je Term

Zustandsgewichte: jedes Atom trägt die Zahlen (C_i, Summe p_ij, phi_i, q0_i). "Zustandsabhängiger Koeffizient"
heißt immer: a_i = a_Z,0 + a_Z,pi (Summe p_ij) + a_Z,q q0_i + a_Z,phi phi_i, also linear in wenigen Zahlen je Element.

| Term | Form | Parameter | linear? |
|---|---|---|---|
| Abstoßung | Paar: A_i A_j exp(-b_ij r) / r mit b_ij aus Atomradien, für alle Paare gleich (kein "gebunden / nicht gebunden") | A, Radius je Element | bilinear (abwechselnd linear) |
| Bindung, Sigma | -s_ij Summe_k D_ij,k phi_k(r_ij); phi_k = 2 bis 3 feste Exponentialfunktionen in (r - R_ij) (Morse ist der Sonderfall mit zwei). D_ij,k = d_i,k d_j,k (1 + P (chi_i - chi_j)^2) + Delta_ij,k | d_i,k zustandsabhängig; Paarkorrektur Delta regularisiert gegen 0 | linear in D, bilinear in d |
| Bindung, Pi | -p_ij Summe_k D^pi_ij,k phi_k(r_ij), eigene Tiefe und kürzerer Radius | wie Sigma | linear |
| Valenzenergie | je Atom E_Z(C_i): Polynom um die Oktettzahl plus Softplus-Strafe, wenn C_i die Orbitalzahl übersteigt; dazu Summe der besetzten Niveaus aus Schicht 3 | 2 bis 3 je Element; Niveaus aus Atomdaten | linear |
| Winkel | Summe über j < k an i: s_ij s_ik Summe_m c_i,m P_m(cos theta), m = 1 bis 3; der Vorzugswinkel entsteht aus den zustandsabhängigen c_i,m | 3 je Element mal Zustandsanteile | linear |
| Inversion | (Summe p_ij) mal Quadrat der Höhe von i über der Ebene seiner drei Sigma-Partner, gewichtet s_ij s_ik s_il | 1 je Element | linear |
| Torsion | s_ij s_jk s_kl [V2 p_jk (1 - cos 2 phi) + V3 (1 - p_jk)(1 + cos 3 phi) + V1 cos phi] | 3 je Element (geometrisches Mittel der Zentralatome) | bilinear |
| Elektrostatik | q_i q_j erf(gamma_ij r)/r, mit Zelle Ewald; q aus Schicht 4 | chi, eta, Radius, kappa je Element | nichtlinear, vorab an Dipolen und ESP angepasst und dann eingefroren |
| Polarisation | zunächst nur über den Ladungsausgleich; induzierte Atomdipole als spätere Stufe | (Stufe 3) | - |
| Dispersion | D4 mit ladungsabhängigem C6, Becke-Johnson-Dämpfung, vorhandener Code | 2 bis 3 global | eingefroren |
| Wasserstoffbrücke | kein eigener Term: Elektrostatik, Ladungsverschiebung und die Teilzählung s(H...B) | - | - |
| Rest (optional) | Delta-ML auf lokale Deskriptoren, nur als letzte Stufe und nur regional | - | - |

Begründung der Abweichungen von den früheren Randbedingungen:
- **Paarkorrekturen Delta_ij** (Parameter je Elementpaar über die Atomregel hinaus): zugelassen, aber gegen 0
  regularisiert, sodass ein Paar nur abweicht, wenn die Daten es verlangen. Begründung: L7 (Metall-Ligand-Tiefen).
  Die Regel "je Atom oder je Elementpaar" vom 9.12.2026 (RULES_OVERVIEW 1) deckt das bereits.
- **Gruppenparameter:** im Kraftfeld keine. Eine Ausnahme an einer Stelle: der Referenzwert je titrierbarer Gruppe
  im Konstant-pH-Teil (Abschnitt 5). Begründung: M2, der nötige Wert ist kleiner als jeder erreichbare Modellfehler.
- **Schonungsregel:** entfällt, es gibt nichts zu schonen. An ihre Stelle tritt das Nullmodell: jede Größe muss die
  Vorhersage "Konstante je Element" und GFN-FF auf dem Hold-out schlagen.

### 2.3 Parameterzahl

Schätzung, nicht gezählt an einem Prototyp: je Element etwa 20 Zahlen (Radius 1, Abstoßung 1, Sigma-Tiefe mit
Zustandsanteilen 4 bis 6, Pi-Tiefe 2, Valenzenergie 3, Winkel 3 bis 5, Inversion 1, Torsion 2, Ladung 4), davon 4
vorab eingefroren; global etwa 15 (k, f, Exponenten der Basis, T_e, Dämpfungen). Niveaus und D4-Daten sind Tabellen,
keine Anpassung. Für H, C, N, O sind das rund 80 plus 15, für H bis Rn (86 Elemente) rund 1700. Paarkorrekturen kommen
dazu, ihre Zahl bestimmt die Regularisierung.

### 2.4 Gradienten

- Schicht 1, alle Paar-, Tripel- und Quadrupelterme: analytisch, Kettenregel über s_ij.
- Schicht 4: eine lineare Gleichung, Gradient mit einer adjungierten Lösung wie in der EEQ
  (`eeq_solver.cpp`), oder variationell ohne Adjungierte, wenn die Ladungen exakt minimiert sind.
- Schicht 2 und 3: implizite Ableitung an der Lösung (Zuordnung: lokales lineares System; mu: eine Zahl). Das ist der
  aufwendigste Teil und der, an dem L10 gilt: Tor ist die finite Differenz der Gesamtenergie
  (`-dump_gradient` gegen `-sp`), dazu die Symmetrie der Hesse-Matrix (Q22, Check C2).
- GPU: Zählung, Paar- und Tripelkerne und die lineare Lösung haben dieselbe Struktur wie die vorhandenen
  GFN-FF-Kerne; neu sind die Durchläufe der Pi-Zuordnung (wenige Iterationen über Nachbarpaare, gut parallel).

### 2.5 Kosten

Nicht gemessen. Schätzung gegen GFN-FF je Energie und Gradient: es entfallen Wasserstoff- und Halogenbrückenlisten,
Hückel, Fragmentensemble; es kommen Pi-Zuordnung, Elektronenzählung, eine zweite (adjungierte) Lösung und mehr
Tripelterme dazu. Erwartung 2- bis 3-mal GFN-FF. GFN2 ist etwa 100-mal langsamer als GFN-FF (root CLAUDE.md, Kopf der
Fähigkeitenliste), also 30- bis 50-mal langsamer als das neue Feld. Ein Delta-ML-Rest kostete in curcuma 1,09 ms gegen
0,16 ms bei 58 Atomen auf der CPU (REACTIVITY_WP 2a, "Agreed"), also knapp das Siebenfache; deshalb nur regional.

## 3. Daten und Training

**Vorhandene Daten und ihre Rolle**

| Daten | Umfang | Rolle |
|---|---|---|
| GMTKN55 | 2462 Strukturen, 1505 Reaktionen (Q37) | Reaktionsenergien, Barrieren, Konformere, nichtkovalente Komplexe; Training in Blöcken, je Durchgang ganze Teilmengen zurückgehalten |
| MOR41 | 95 Strukturen, 41 Reaktionen (Q37) | Metalle; zu klein für Training und Test zugleich, zweifache Kreuzvalidierung wie bei `rev_tm_x_depth` |
| S30L-CI | 90 Strukturen, 30 Komplexe (Q37) | nur Test (große Wirt-Gast-Komplexe mit Ionen) |
| Protonenaffinitäten DLPNO | 64 Abstimmspezies (35 Anionen, 29 Kationen) und Hold-outs 1 bis 4 mit 14, 20, 20, 38 Anionen (Q29, Q31) | Ladungszustandsenergie; Hold-out 4 bleibt Test |
| Streckkurven DLPNO | 14 Spezies mal 15 Punkte, 0,90 bis 1,60 r_e (Q15, Vorregistrierung) | Form der Bindungsbasis |
| Hesse-Matrizen r2SCAN-3c | 14 Spezies (Q22) | Krümmung am Minimum |
| Pfade r2SCAN-3c | 8 Pfade, 188 Punkte (FABLE_REVIEW_ENERGETICS 1.1); 7 Protonentransfer-Scans (REACTIVITY_WP 2a, F0.2) | Stetigkeit und Pfadform; wegen n = 1 je Pfad kein Gewicht in der Anpassung, nur Test |
| SN2-Übergangszustände DLPNO | 20 (REACTIVITY_WP 2a, "Done") | Test |
| Ladungen und Dipole | Hirshfeld, CHELPG, MK für die 64 Spezies (`f110_esp_followup.json`); GFN2-Ladungen frei erzeugbar | Anpassung der Ladungsparameter |
| GFN2 als Etikett | frei erzeugbar | Kräfte und Konformerenergien in der Breite; für Ladungszustände nur eingeschränkt (M1) |

**Reihenfolge.** (1) Ladungsparameter an Dipolen, ESP und Gruppenladungen, dann einfrieren. (2) Basisformen
(Exponenten, Radien) an Streckkurven und Gleichgewichtslängen, dann einfrieren. (3) Alle linearen Koeffizienten in
einer regularisierten Regression auf Energiedifferenzen und Kräften.

**Verlust.** Summe gewichteter Quadrate von Reaktions- und Relativenergien (Gewicht je Teilmenge wie in WTMAD-2,
damit kleine Energien zählen), Kräften (GFN2 oder r2SCAN-3c, verzerrte Geometrien), Streckkurvenanstiegen und
Protonenaffinitäten, plus Ridge-Term. Atomisierungsähnliche Größen (MB16-43, W4-11) mit kleinem Gewicht, sonst
bestimmen sie die Anpassung.

**Hold-out.** Drei Ebenen: Leave-one-set-out über GMTKN55-Teilmengen; ein Element ganz zurückhalten (zeigt, ob die
Atomregel trägt); ein nie berührter Schlusstest (Hold-out 4, S30L-CI, die 20 SN2-Übergangszustände). Jede Zahl
wird neben drei Vergleichswerte gestellt: Konstante je Element, GFN-FF, GFN2 auf denselben Strukturen.

**Fallen**
- In-sample: ein Faktor, der nach Ansicht der Daten gewählt ist, ist kein Leave-one-out (Q29, Tabelle Abschnitt 2:
  14,30 in-sample wurde 19,00 auf dem Hold-out).
- n = 1 je Pfad: eine Geometrie je Übergangszustand verschiebt die Barriere um 24 bis 96 (REACTIVITY_WP 2a).
- Referenzfehler: r2SCAN-3c ist für SN2 keine Referenz (mittleres |I| 10,83, n = 4), wB97X-3c MAD 3,18 gegen DLPNO,
  n = 20 (REACTIVITY_WP 2a, "Done"); 42 von 44 BH76-Wasserstofftransfer-Strukturen sind offenschalig (Vault,
  Projekte/curcuma rev-gfnff, Entscheidungen 12./14.9.).
- Caches und Topologiedateien täuschen Ergebnisse vor (root CLAUDE.md, Validation Traps); das neue Feld schreibt keine.
- Hold-out 4 ist durch M1 dieser Studie für GFN2 angesehen worden, nicht für ein Kraftfeld.
- Für Kationen gibt es keinen Hold-out (29 Spezies, alle in der Abstimmmenge; Q29, Tabelle Abschnitt 2).

## 4. Wo es besser sein soll, und wo nicht

| Größe | heute (Quelle) | Ziel | Obergrenze der Hoffnung | Untergrenze (Risiko) |
|---|---|---|---|---|
| GMTKN55 WTMAD-2, geschlossenschalig | gfnff 76,48, b2 59,18, n = 1074 (Q37) | 40 bis 50 | 35 | 60 (= b2) |
| Protonenaffinität Anionen, Hold-out 4 | b2 mit Konstante 20,12; Konstante allein 9,77; GFN2 3,09; n = 38 (Q31; M1) | unter 8 | 5 | 10 (= Konstante) |
| Protonenaffinität Kationen | b2 nach Rollenkonstante 19,29; GFN2 6,03; Konstante plus Größe 5,52 (LOO); n = 29 (M1, M3) | unter 6 | 4 | 8 |
| Ladung je protonierter Seitenkette, (AB)5 | GFN-FF 0,19 e, GFN2 0,84 e, n = 1 (POLYMERBUILD_CHARGE) | 0,75 bis 0,95 e | - | - |
| Streckkurve bei 1,25 r_e | b2 0,27 bis 0,78 des DLPNO-Anstiegs; gfnff 0,87 bis 1,43; GFN2 1,16 bis 1,43; 14 Kurven (Q15) | 0,8 bis 1,25 auf allen | - | 0,67 bis 1,5 |
| Energiesprünge in react-MD | b2: bis 543,6 je Lauf in heißem Cl-/Wasser (Q43) | 0 (keine Listen) | - | Drift durch T_e und Solvergenauigkeit |
| MOR41 | gfnff 62,58, b2 56,21, n = 41 (Q37) | 30 bis 35 mit Paartiefen | 25 | 55 |
| Zeit je Schritt | GFN-FF = 1 | 2 bis 3 | 1,5 | 5 |

Gegen andere Verfahren, mit dem, was nicht erreichbar ist:
- **Gegen GFN-FF:** besser bei Ladungszuständen, Radikalen, gestreckten Bindungen, Ionen in Lösung, Dynamik mit
  Bindungsbruch. Nicht besser, eher schlechter am Anfang: Konformerenergien und nichtkovalente Komplexe neutraler
  Moleküle, wo GFN-FF mit seinen Sonderregeln (Ringe, Wasserstoffbrücken-Fälle) lange abgestimmt wurde.
- **Gegen ReaxFF** (aus dem Gedächtnis, ungeprüft: van Duin et al. 2001; Parametersätze je Chemie mit vielen Paar-,
  Winkel- und Torsionstabellen; Ladungen aus QEq): Vorteil sind ein Parametersatz für alle Elemente, ganze Ladungen
  auf getrennten Teilen und die lineare Anpassung. Nicht erreichbar ohne eigene Anpassung: die Güte eines für eine
  Chemie optimierten ReaxFF-Satzes in genau dieser Chemie.
- **Gegen GFN2:** nur Geschwindigkeit und Systemgröße. Barrieren quantitativ bleiben Sache von GFN2 oder ONIOM
  (Vault, curcuma ONIOM gfn2-gfnff). Elektronische Eigenschaften gibt es nicht. Spin gibt es nicht: Singulett und
  Triplett haben dieselbe Energie.
- **Gegen ML-Potentiale** (aus dem Gedächtnis, ungeprüft: MACE, ANI, AIMNet2 und Verwandte): Vorteil sind
  Ladungszustände und lange Reichweite in der Funktionsform, physikalisches Verhalten außerhalb der Trainingsdaten und
  ein Datenbedarf in Tausenden statt Millionen. Nicht erreichbar: 1 kcal/mol innerhalb der Trainingsverteilung.
- **Grundsätzlich nicht erreichbar:** absolute pKa-Werte (M2), Übergangsmetall-Spinzustände, angeregte Zustände,
  delokalisierte Radikalionen von Pi-Systemen in Stufe 0 bis 2, hypervalente Hauptgruppenverbindungen ohne
  Zusatzregel (SF6 hat mehr Sigma-Partner als Orbitale).

## 5. PDMAEMA, pH und Ladungsverteilung

### 5.1 Vorhandenes Material

- Vault: `Projekte/PDMAEMA-Nachbau (Min 2015) mit curcuma und qurcuma.md` (30-mer, alternierend protoniert, etwa 9000
  Wasser, Cl-, dort mit festem Protonierungsmuster; die Angaben stammen laut Notiz aus einer Zusammenfassung, nicht aus
  dem Paper), `Projekte/curcuma Ladungsgruppen im EEQ.md`, `Projekte/curcuma Polymersimulation - Anforderungen und
  periodische Box.md`, `Wissen/Gegenionen in solvatisierten Systemen.md`, `Offene Fragen/GFN-FF in Lösung - Wasser und
  Polymerkette validieren.md`, `Projekte/Review-PDMEMA.md`.
- Repository: `docs/POLYMERBUILD_CHARGE.md` (Ladungsverteilung der Kette), Teststruktur
  `test_cases/structures/clusters/pdmaema-ab2-h2-water24-cl2.grad-defect.xyz` (182 Atome, konstruiert, verzerrt; im
  Labor-Journal Eintrag 31.10. FMA als Fundort des Cl--Gradientendefekts), `test_cases/structures/large/pdmaema-ab2-h2.polymerbuild.xyz`,
  Skripte `scripts/polymer_charge_compare.py`, `scripts/polymer_charge_profile.py`, Probeläufe
  `docs/PDMAEMA_PROBE_100PS_2026-10.md` und `docs/PDMAEMA_PROBE_LARGE_DROPLET_2026-10.md` ((AB)5, +5, 933 Wasser,
  5 Cl-, 3071 Atome, GFN-FF mit Ladungsgruppen, konstante Topologie; nur Machbarkeit und Stabilität, laut Kopf der
  Dokumente).
- Stand laut Vault: Tropfen-MD mit 3071 und 5747 Atomen läuft stabil über 60 bis 100 ps, belegt Machbarkeit, nicht
  Physik; Wasser und Kette sind nicht gegen Referenzen geprüft; Cl-...H-N hat bei 1,7 bis 1,8 A eine Energiestufe von
  34 bis 50 aus der Bindungserkennung (Offene Frage "GFN-FF in Lösung").

### 5.2 Welche Genauigkeit nötig ist (M2, reine Rechnung)

Ein pKa-Schritt ist RT ln 10 = 1,364 kcal/mol (5,71 kJ/mol) bei 298 K. Modell: unendliche Kette titrierbarer Plätze,
Abstoßung w zwischen zwei protonierten Nachbarn (Ising, exakt über die Transfermatrix), intrinsischer pKa 7,5
(Annahme). `test_cases/ff_design_b/m2_titration.out`.

| w (kcal/mol) | scheinbarer pKa | pH-Breite alpha 0,9 -> 0,1 | größter Fehler in alpha bei dE = 1,0 | bei dw = 0,5 | dE für Fehler <= 0,10 |
|---|---|---|---|---|---|
| 0 | 7,50 | 1,91 | 0,40 | 0,21 | 0,24 (1,0) |
| 1 | 6,77 | 3,21 | 0,20 | 0,17 | 0,50 (2,1) |
| 2 | 6,03 | 4,64 | 0,16 | 0,16 | 0,60 (2,5) |
| 3 | 5,30 | 6,10 | 0,16 | 0,13 | 0,62 (2,6) |

Lesart: Je stärker die Nachbarn koppeln, desto flacher die Titrationskurve und desto gutmütiger der Fehler. Trotzdem
braucht ein auf 0,1 richtiger Protonierungsgrad die Einzelplatzenergie auf etwa 0,5 kcal/mol (2 kJ/mol) und die
Nachbarkopplung auf etwa 0,3. Zum Vergleich die Fehler der Gasphasen-Protonenaffinität der N-Kationen (NH4+ bis
(CH3)3NH+ und Pyridinium, n = 5, M1): Spanne des Fehlers 42,0 bei gfnff und b2, 9,0 bei GFN2. DLPNO selbst liegt bei
etwa 1, und die Solvatation des Kations kommt mit eigenem Fehler dazu: in der Gasphase steigt die Basizität
mit jeder Methylgruppe (DLPNO 211,8 / 223,3 / 231,1 / 236,0, `f110_esp_followup.json`), in Wasser nicht (pKa von
Ammoniak und den drei Methylaminen liegen innerhalb von etwa 1,5 Einheiten und nicht monoton; aus dem Gedächtnis,
ungeprüft). **Kein Verfahren dieser Klasse liefert den pKa absolut.**

### 5.3 Wie das Design pH behandelt

Vier Wege, mit Urteil:

| Weg | was er braucht | Urteil |
|---|---|---|
| feste Protonierungsmuster je Lauf (wie Min 2015) | nur ein Kraftfeld mit lokalisierter Ladung | sofort möglich; liefert Struktur bei gegebenem Muster, keine Ladungsregulation |
| explizite Protonendynamik im reaktiven Feld | richtige relative Protonenaffinität Amin / Wasser auf unter 1 kcal/mol; bei pH 7 kommt ein H3O+ auf etwa 5,5e8 Wasser | für das Gleichgewicht ungeeignet: die Box enthält nie ein freies Proton. Wert hat die Reaktivität für die Kinetik (Protonensprung zwischen Nachbaraminen über Wasser) und für den Kontakt Cl-...H-N |
| Monte-Carlo-Wechsel des Protonierungszustands mit Referenzwert (Konstant-pH) | Energieunterschied aus dem Kraftfeld, ein Eichwert je Gruppentyp, Relaxation des Wassers nach dem Wechsel | **empfohlen**, siehe unten |
| lambda-Dynamik (kontinuierliche Protonierungsvariable) | Proton als skalierbares Teilchen, Elektronenzahl als stetige Größe | passt gut zur Elektronenzählung (N_el darf gebrochen sein), aber mehr Aufwand; Stufe nach dem Monte-Carlo-Weg |

Empfohlener Weg im Einzelnen:
1. Jeder titrierbare Platz (tertiäres Amin) wechselt durch Einfügen oder Entfernen eines H-Atoms am Stickstoff; die
   Gesamtladung ändert sich um 1 und wird durch ein Gegenion oder einen Hintergrund ausgeglichen (Entscheidung offen).
2. Annahmewahrscheinlichkeit aus dE(Kraftfeld) - dE_ref - RT ln 10 (pKa_ref - pH). dE_ref ist die Kraftfeld-Energie
   desselben Schritts an der Modellverbindung in Wasser (Monomer-Analogon), pKa_ref ihr gemessener Wert. Das ist der
   eine Gruppenparameter dieses Entwurfs. Der absolute Fehler der Protonenaffinität fällt dabei heraus; es bleibt der
   Unterschied zwischen Kette und Modellverbindung.
3. Was das Kraftfeld dann richtig machen muss: (a) die Ladung sitzt auf der protonierten Gruppe (Schicht 3: +1 am
   Stickstoff vor dem Ausgleich; Ziel 0,75 bis 0,95 e je Seitenkette nach dem Ausgleich, GFN2 0,84); (b) die
   Wechselwirkung zweier protonierter Nachbarn über Wasser, also die dielektrische Antwort des Wassers; (c) Gegenionen
   ohne künstliche Wand; (d) die Torsionen der Kette, weil die Aufweitung die Nachbarkopplung senkt.
4. Lange Ketten: das volle Feld liefert an Oligomeren (2 bis 10 Einheiten) die Kopplungen zwischen Plätzen als
   Funktion von Abstand und Muster; ein vergröbertes Modell (Plätze auf einer Kette, Monte Carlo, vorhandene
   Bausteine `-casino` und das `cg`-Kraftfeld) rechnet damit die Titrationskurve und die Aufweitung der langen Kette.

Erfahrungswerte, an denen sich das messen lassen muss (aus dem Gedächtnis, ungeprüft): scheinbarer pKa von
linearem PDMAEMA um 7 bis 7,5, Monomer um 8,4; der scheinbare pKa sinkt mit der Armzahl von Sternpolymeren
(Plamper et al., Macromolecules 2007). Die Lücke Monomer gegen Polymer von etwa einer Einheit entspricht in der
Tabelle oben w von gut 1 kcal/mol.

### 5.4 Was realistisch erreichbar ist

- **Erreichbar:** richtige Ladungslokalisierung; Gegenionverteilung ohne Stufe; Trends (Verschiebung des scheinbaren
  pKa mit Kettenlänge, Salz, Taktizität, Nachbarmuster); Protonierungsmuster entlang der Kette bei gegebenem pH nach
  Eichung an einer Verbindung.
- **Mit Vorbehalt:** die Größe der Nachbarkopplung auf 0,3 kcal/mol. Sie hängt an der Wasserbeschreibung, und die ist
  in dieser Studie nicht behandelt (GFN-FF-Wasser brauchte eigene Korrekturen für Dichte und Kooperativität;
  RULES_OVERVIEW 3, `rev_well_table` und `hb_coop_term`).
- **Nicht erreichbar:** pKa ohne Eichung; Titrationskurve einer langen Kette direkt aus der Allatom-Simulation
  (jeder Wechsel braucht Wasserrelaxation; die bisherigen Läufe sind 60 bis 100 ps lang).
- **Offen und teuer:** Referenzdaten. Für Kationen gibt es keinen Hold-out; für die Kopplung zweier Ammoniumgruppen
  über Wasser gibt es keine Referenzrechnung.

## 6. Eigene Messungen

Alle vier vor dem ersten Lauf registriert (`test_cases/ff_design_b/PREREG.md`); M4b ist nachträglich und so bezeichnet.

**M1, GFN2 als Etikettenquelle für Protonenaffinitäten.** Hypothese: MAD nach einer Konstante je Rolle <= 5,0 auf den
64 Abstimmspezies und auf Hold-out 4. Ergebnis (`m1_eval.out`): **widerlegt**.

| Menge | n | GFN2 | gfnff | b2 | Konstante je Element (LOO bzw. gespeichert) |
|---|---|---|---|---|---|
| 64 Abstimmspezies, MAD nach Rollenkonstante | 64 | 7,94 (Anionen 9,51, Kationen 6,03) | 40,19 | 29,05 | 18,83 (n = 60) |
| dieselben, Konstante je Element und Rolle (LOO) | 60 | 6,93 | 31,50 | 26,59 | - |
| Hold-out 4, Anion-Konstante unverändert | 38 | 3,09 (Bias +1,55) | 30,03 | 29,35 | 9,77 |

Größte GFN2-Abweichungen: CN- -53,4, HCC- -42,1, CH3- -27,3, C2H3- -21,0, CH3FH+ -18,4, NH2- -18,3 (kleine Ionen,
Minimalbasis). N-Kationenreihe: Fehlerspanne 9,0 bei GFN2 gegen 42,0 bei gfnff und b2 (n = 5); GFN2 unterschätzt den
Methyleffekt (Residuen -2,7 / -8,0 / -10,9 / -11,7 für 0 bis 3 Methylgruppen). Folge für den Datenplan: GFN2-Etiketten
für Ladungszustände nur an Spezies mit mehr als etwa 3 Schweratomen und nur mit DLPNO-Ankern je Reihe.
Nicht gemessen: Geometrien, die GFN2 selbst optimiert hätte; Lösung.

**M2.** Abschnitt 5.2.

**M3, Konstante plus Größenanteil.** Hypothese: PA_DLPNO = c(Element, Rolle) + s(Rolle) ln(1 + n_heavy) senkt den
Leave-one-out-Fehler auf höchstens 0,85 des Fehlers der Konstante, auf den 64 Spezies und auf Hold-out 4.
Ergebnis (`m3_eval.out`): Abstimmmenge 18,83 -> 14,04 (Verhältnis 0,746, n = 60), getragen allein von den Kationen
(15,23 -> 5,52, n = 29; Anionen 22,20 -> 22,00, n = 31); Hold-out 4: 11,82 -> 26,99 (Verhältnis 2,28, n = 38).
**Widerlegt** nach der registrierten Regel. Nachträgliche Lesart, nicht gezählt: bei Kationen wächst die Stabilisierung
monoton mit der polarisierbaren Umgebung, bei Anionen entscheidet Delokalisierung, die ein Größenmaß nicht kennt. Für
den Entwurf heißt das: der Umgebungsanteil der Ladungszustandsenergie muss aus der Ladungsverteilung kommen (Schicht 4
und Pi-Zuordnung), nicht aus einem Zählmaß. Für Kationen fehlt der Hold-out.

**M4, listenfreie Valenzsumme.** Hypothese: mit einer von drei Formen (Pauling exponentiell; mit Abschneidefunktion;
mit Dreikörper-Abschirmung) liegt die Valenzsumme auf den 38 neutralen Säuren von Hold-out 4 bei höchstens 1 Prozent
der Atome mehr als 0,2 neben der Lewis-Valenz, und im PDMAEMA-Cluster stimmt jede Formalladung. Ergebnis
(`m4_valence.out`): Hold-out-Atome außerhalb 0,2: 7,4 / 5,7 / 2,9 Prozent (n = 511 Atome); Cluster: 39 / 41 / 35
falsche Formalladungen von 182, Summe der Formalladungen -6,5 / -4,8 / -4,2 statt 0. **Widerlegt** (Cluster-Klausel).
Ursache (M4b, nachträglich, `m4b_posthoc.out`): der Cluster ist verzerrt (C-H 0,905 bis 1,300 A, O-H 0,806 bis
1,223 A), und die exponentielle Form macht aus 0,1 A Auslenkung einen Faktor 1,43 in der Bindungsordnung. Eine
sättigende Zählfunktion (erf, k 10, f 1,25 bis 1,3, dieselben Radien, keine neue Anpassung) gibt im Cluster 8 falsche
Atome, alle acht sind die Atome der vier C=O-Gruppen (C zählt 3, O zählt 1), also genau die fehlende Pi-Bindung;
beide N+, beide Cl- und alle Wasser stimmen. Auf den Hold-out-Säuren liegen dann 17,2 Prozent der Atome außerhalb
(ungesättigte Atome), und nur 18 von 38 Anionen haben ohne Pi-Zuordnung die Formalladungssumme -1.
Folge: Schicht 1 ist eine Zählung, keine Bindungsvalenz, und Schicht 2 (Pi-Zuordnung) ist tragend. Schicht 2 ist
nicht gemessen; das ist die erste Aufgabe von Stufe 0.

## 7. Fahrplan

Kleinster lauffähiger Prototyp zuerst. Jede Stufe hat ein Tor; ein verfehltes Tor beendet die Linie oder ändert die
genannte Entscheidung.

| Stufe | Inhalt | Tor (widerlegende Messung) | mit vorhandenen Daten? |
|---|---|---|---|
| 0a | Python, nur Buchhaltung: Schichten 1 bis 3 ohne Energie, auf den 185 PA-Strukturen, 2462 GMTKN55-Strukturen, dem PDMAEMA-Cluster, der (AB)5-Kette | Formalladung gleich Lewis-Formel bei >= 99 Prozent der Atome; Summe ohne globale Korrektur gleich der Gesamtladung; je protonierter Seitenkette +1. Verfehlt: Pi-Zuordnung ändern oder Linie beenden | ja (Sigma-Teil in M4b gemacht: 8 Fehler von 182, alle Pi) |
| 0b | Stetigkeit: Buchhaltung entlang der 7 Protonentransfer-Scans, 14 Streckkurven, 8 Pfade | keine Stufe in q0 oder phi zwischen Nachbarbildern über 0,2; Radikale an den Enden der Homolysepfade, Ionen an den Enden der Protonentransfers | ja |
| 0c | Schicht 4 dazu: Ladungen gegen Hirshfeld/CHELPG der 64 Spezies und GFN2-Gruppenladungen von (AB)5 | Seitenkette 0,75 bis 0,95 e; Dipole besser als EEQ auf zurückgehaltenen Molekülen | ja |
| 1 | Energie für H, C, N, O (dazu Cl, Na für Lösung): lineare Anpassung in Python, Kräfte über finite Differenzen | Hold-out-Teilmengen: besser als gfnff; 14 Streckkurven im Band 0,8 bis 1,25 bei 1,25 r_e; Hold-out 4 unter 9,77 (Konstante); N-Kationenreihe Spanne unter 9,0 (GFN2). Verfehlt bei den Ladungszuständen: Niveaus brauchen mehr als Atomdaten, Entscheidung über Paar- oder Zustandskorrektur | ja, bis auf Kationen-Hold-out (neue DLPNO-Rechnungen, Freigabe nötig) |
| 2 | C++ als eigene Methode im `FFWorkspace`, analytischer Gradient, Tor finite Differenzen und Hesse-Symmetrie; NVE und react-artige MD an H3O+, OH-, Cl- in Wasser | Energieerhaltung ohne Sprungterm; keine Kollapse in den Zellen von Q21/Q24; Zeit je Schritt höchstens 3-mal gfnff | Läufe neu, Vergleichswerte vorhanden |
| 3 | Periodensystem (Paarkorrekturen, Metalle mit 9 Orbitalen), periodische Zelle, GPU-Kerne, Konstant-pH-Monte-Carlo, optional induzierte Dipole und regionaler Delta-ML-Rest | MOR41 kreuzvalidiert unter 35; Titrationskurve eines Oligomers nach Eichung am Monomer-Analogon; Wasserdichte und g(r) | MOR41 ja; Wasser- und Polymerreferenzen fehlen |

Schlüsselentscheidungen und ihre Widerlegung:
1. *Zählung statt Bindungsvalenz*: geprüft (M4, M4b). Offen bleibt, ob die sättigende Zählung beim Bindungsbruch
   genügend Auflösung hat (Stufe 0b).
2. *Pi-Zuordnung als regularisiertes Zuordnungsproblem*: widerlegt, wenn Stufe 0a unter 99 Prozent bleibt oder die
   Lösung an symmetrischen Fällen (Allyl, Carboxylat, Benzol) nicht die halben Ordnungen gibt.
3. *Fermi-Besetzung mit Atomniveaus*: widerlegt, wenn in Stufe 0b ein Pfad am falschen Ende landet (Ionen statt
   Radikale in der Gasphase) oder wenn Stufe 1 die Konstante je Element auf Hold-out 4 nicht schlägt.
4. *Lineare Basis mit Atomregel*: widerlegt, wenn das zurückgehaltene Element in Stufe 1 schlechter als gfnff ist.
5. *Kein eigener Wasserstoffbrückenterm*: widerlegt, wenn WATER27 und die Wasserdichte ohne ihn nicht erreichbar sind;
   dann ein glatter Paarterm auf s(H...B), keine Liste.
6. *pH über geeichte Monte-Carlo-Wechsel*: widerlegt, wenn die Verschiebung Monomer gegen Dimer gegen Trimer schon
   am Oligomer das falsche Vorzeichen oder die falsche Größenordnung hat (Vergleichswert: Messung oder GFN2 mit
   implizitem Lösungsmittel als grobe Referenz).

## 8. Wiederverwendung vorhandener Komponenten

| Baustein | Datei(en) | Verwendung |
|---|---|---|
| Zählfunktion mit Ableitung | `src/core/energy_calculators/ff_methods/cn_calculator.cpp`, `.h` | Schicht 1 |
| Lineare Löser für Ladungen (Cholesky, PPCG, ...), Gradient | `ff_methods/eeq_solver.cpp`, `.h`; Steuerung docs/EEQ_SOLVER_CONTROL.md | Schicht 4 und die adjungierte Lösung |
| Ewald, periodische Zelle | `ff_methods/ewald.cpp`, `.h` | Elektrostatik mit Zelle |
| D4 (Referenzdaten, Ladungsskalierung, C6) | `src/core/energy_calculators/dispersion/d4_evaluator.cpp`, `d4_charge_model.cpp`, `d4param_generator.cpp` | Dispersion, unverändert |
| Energie- und Gradientenmaschine, Threads, Paar-/Tripel-/Quadrupelkerne | `ff_methods/ff_workspace.cpp`, `ff_workspace.h`, `ff_terms.h`; Muster `ff_workspace_uff.cpp` | Gerüst für die neue Methode (eigene Datei `ff_workspace_<name>.cpp`) |
| Methodenanbindung | `src/core/energy_calculators/method_factory.cpp`, `computational_method.h` | neue Methode neben `gfnff`, kein Eingriff in `revgfnff` |
| GPU-Plugins | `ff_methods/cuda/`, `ff_methods/rocm/`, `gpu_plugin_abi.h` | Stufe 3; Paarkerne und Löser als Vorlage |
| Implizite Solvatation | `ff_methods/alpb_solvation.cpp` | Referenzschritt der pH-Eichung ohne explizites Wasser (grob) |
| Hückel-Löser | `ff_methods/huckel_solver.cpp` | nur als Vergleich für die Pi-Zuordnung in Stufe 0a |
| GFN2 nativ | `qm_methods/xtb_native.cpp` und Verwandte | Etiketten (Kräfte, Ladungen), Vergleichsarm |
| Delta-ML, aktives Lernen | `ml_methods/deltaml_method.cpp`, `src/capabilities/activelearn.cpp` | optionaler Rest in Stufe 3 |
| Polymerbau, Gegenionen, Trajektorienauswertung, Monte Carlo | `src/capabilities/polymerbuild.cpp`, `ionize.cpp`, `trajprops.cpp`, `casino.cpp` | PDMAEMA-Aufbau und Konstant-pH-Schritt |
| MD | `src/capabilities/simplemd.cpp` | Stufe 2 |
| Messgerüst | `scripts/refset_regression.py`, `scripts/gmtkn55_compare.py`, `scripts/revgfnff_scorecard.py`, `scripts/gradient_compare.py`, Strukturtests (docs/STRUCTURE_TESTS.md) | Tore jeder Stufe |
| Referenzdaten | `test_cases/revgfnff_q15/q15_ref.json`, `test_cases/revgfnff_q2b_evb/f110_esp_followup.json`, `test_cases/revgfnff_q30/`, `test_cases/revgfnff_q37/energies_*.json` | Training und Test |

Nicht wiederverwendet: `gfnff_method.cpp` (Topologie, Hybridisierung, Ringe), `gfnff_frag_charge.cpp` (Ensemble),
die rev-Schalter. Angaben zu den Dateien sind am Verzeichnisinhalt geprüft, nicht am Inhalt jeder Datei.

## 9. Verworfene Alternativen

| Alternative | Grund |
|---|---|
| revgfnff weiterführen | L1, L2, L8: Listen und Schonung sind die Ursache, nicht der Parameterstand |
| ReaxFF-Form übernehmen und neu anpassen | viele gekoppelte nichtlineare Parameter je Chemie, QEq mit gebrochenen Ladungen auf getrennten Teilen (aus dem Gedächtnis, ungeprüft); widerspricht "wenige Parameter" und L3 |
| Globale Ladungsequilibrierung (EEQ, QEq) als Ladungsmodell | L3: 0,19 e statt 0,84 e je Seitenkette; Cl2- um 94,8 überstabilisiert (Vault, Ladungsgruppen im EEQ) |
| Split-Charge allein, ohne Elektronenzählung | braucht Bezugsladungen, also wieder eine Platzierung; in revgfnff verschlechterte es neutrales Wasser 5,77 -> 27,7 (n = 14) und half dem Anionenfehler nicht (RULES_OVERVIEW 3, `rev_charge_model`; F1.11) |
| Pauling-Bindungsvalenz als Träger der Formalladung | M4: 35 bis 41 falsche Atome von 182 im verzerrten Cluster |
| Größenmaß als Umgebungsanteil der Ladungszustandsenergie | M3: trägt bei Kationen, auf Anionen-Hold-out Verhältnis 2,28 |
| GFN2 als alleinige Etikettenquelle für Ladungszustände | M1: 7,94 auf kleinen Spezies |
| Zwei- oder Mehrzustands-EVB | je Reaktion ein Kopplungsterm; in revgfnff gestoppt, Marcus-linear 4,3 schlägt EVB 9,5 bis 11,5, n = 14 (REACTIVITY_WP 2a, F0.1) |
| Reines ML-Potential | Ladungszustände und lange Reichweite müssen zusätzlich modelliert werden; Datenbedarf; Kosten je Schritt (2.5); kein Vorteil gegenüber vorhandenem Delta-ML als Rest |
| Netz, das je Schritt Kraftfeldparameter liefert | ist ein ML-Potential mit Umweg (REACTIVITY_WP 2a, "Agreed") |
| Kleine Hückel- oder Tight-Binding-Matrix für die Elektronen | Eigenwertproblem, Kosten wie GFN-artige Verfahren; die Zählung ohne Matrix ist der Versuch, dasselbe ohne Kopplung zu bekommen. Rückfallebene, falls Schicht 2 und 3 scheitern |
| ONIOM(gfn2:gfnff) | kein Ersatz, sondern Ergänzung für Barrieren; eigenes Projekt (Vault, curcuma ONIOM gfn2-gfnff) |
| pH über explizite Protonen im Wasser | 5.3: bei pH 7 kein Proton in der Box |

## 10. Die drei größten Unsicherheiten

1. **Eindeutigkeit und Glätte der Elektronenzählung.** Die Pi-Zuordnung und die Fermi-Besetzung sind einzeln glatt.
   Sobald das elektrostatische Potential die Niveaus verschiebt (nötig, damit in Wasser Ionen statt Radikale
   entstehen), wird die Minimierung gekoppelt und kann mehrere Lösungen haben (Ionenpaar gegen Radikalpaar ist auch
   physikalisch eine Kreuzung zweier Zustände). Ob eine MD dann stetig bleibt und Einzelpunkte reproduzierbar sind,
   ist nicht gemessen. Gegenprobe: Stufe 0b, dazu NaCl und H3O + H mit und ohne Wasserhülle.
2. **Reicht eine lineare Basis mit wenigen Zahlen je Element?** Die Anionen zeigen (M3, Q31), dass der Substituenten-
   einfluss auf die Ladungszustandsenergie 12 bis 29 kcal/mol innerhalb eines Elements streut (Standardabweichung der
   DLPNO-Werte der Anionen je Element, C, N, O, P, S mit n = 5 bis 7, `f110_esp_followup.json`) und nicht durch ein einfaches Maß erklärt wird. Wenn Schicht 4 das
   nicht trägt, endet das Feld bei der Güte "Konstante je Element" (etwa 10) und bei Reaktionsenergien nahe b2.
3. **Lösung und pH.** Die ganze PDMAEMA-Aussage hängt an der Wasserbeschreibung und an der Stichprobe; beides ist hier
   nur geplant. Es gibt keine Referenz für die Kopplung zweier Ammoniumgruppen über Wasser, keinen Kationen-Hold-out,
   und die Literaturwerte in 5.3 sind ungeprüft.

## 11. Was geprüft wurde und was nicht

- Gelesen: RULES_OVERVIEW (Abschnitte 1 bis 3.1), REACTIVITY_WP (Abschnitte 0 und 2a), Kopf und Antwort von Q15, Q16,
  Q22, Q29, Q31, Q33, Q35 (Ergebnis), Q37, Q39, Q41, Q43, FABLE_REVIEW_ENERGETICS (Kurzfassung und 1.1), die im Text
  genannten Vault-Notizen in Auszügen. Nicht gelesen: Q13, Q14, Q36, Q40 und Q42 über ihre Changelog- und
  Commit-Zeilen hinaus, die übrigen Fable-Gutachten, Design A.
- Zahlen aus diesen Quellen sind zitiert, nicht nachgerechnet. Nachgerechnet ist nur, was in Abschnitt 6 steht.
- Die Architektur ist an keiner Stelle als Energie- oder Kraftfunktion ausprobiert. Geprüft sind zwei Annahmen an
  ihrem Rand (Zählform M4, Umgebungsanteil M3), eine Annahme zum Datenplan (M1) und eine Umrechnung (M2).
- Kostenangaben und Parameterzahlen sind Schätzungen.
