# Designstudie B: Vorregistrierung der eigenen Messungen (19.12.2026)

AI-generiert, vor dem ersten Lauf geschrieben. Binary: Kopie von `test_cases/revgfnff_q37/curcuma_b2`
(md5 477e49a0), nur `-sp`, 1 Thread je Lauf, höchstens 2 Läufe gleichzeitig. Läufe im Scratchpad, hier nur Skripte
und kleine Ergebnisdateien. Einheiten kcal/mol.

## M1: Taugt GFN2 als billige Etikettenquelle für Ladungszustandsenergien (Protonenaffinitäten)?

Designannahme, die geprüft wird: Das neue Feld bekommt seine Ladungszustandsenergie nicht aus EEQ, sondern aus einem
eigenen Term, der an Referenzdaten trainiert wird. Wenn GFN2 die Protonenaffinität (PA) bis auf eine Konstante je Rolle
trifft, kann GFN2 tausende billige Etiketten liefern und DLPNO wird nur zum Eichen der Konstanten gebraucht.

- Daten: (a) die 64 Abstimmspezies (35 Anionen, 29 Kationen) aus
  `test_cases/revgfnff_q2b_evb/f110_esp_followup.json` mit den Geometrien `f110_sp/<job>/s.xyz` (r2SCAN-3c-Geometrien,
  DLPNO-CCSD(T)-PA, elektronisch, ohne ZPE); (b) Hold-out 4 (38 Anionen, N/O/P/S) aus
  `test_cases/revgfnff_q30/holdout4_terms.csv` mit den Geometrien `runs_def/H14[b]_<id>_<A|HA>/s.xyz`.
- Größe: PA_gfn2 = E(HA) - E(A-) bzw. E(BH+) - E(B) in der Vorzeichenkonvention der Tabelle, Fehler
  err = PA_gfn2 - PA_DLPNO. Korrektur: eine Konstante je Rolle (Anion, Kation), also 2 Zahlen, bestimmt als Median auf (a);
  auf (b) wird die Anion-Konstante aus (a) unverändert benutzt (echter Hold-out).
- Hypothese H1: MAD nach Konstante <= 5,0 auf (a) gepoolt (n = 64) und <= 5,0 auf (b) (n = 38).
- Widerlegt, wenn: MAD > 5,0 auf (a) oder (b). Teilweise: zwischen 5,0 und 8,0 wird als "nur mit Elementkonstante brauchbar"
  berichtet, wenn eine Konstante je Element und Rolle (leave-one-out) unter 5,0 kommt.
- Zusatz, nicht gezählt: Spanne des Fehlers in der N-Kationen-Reihe NH4+, CH3NH3+, (CH3)2NH2+, (CH3)3NH+, PyH+ (n = 5);
  Vergleich mit "Elementkonstante auf der PA, Modell ignoriert" (K) und mit b2 (M0) aus den vorhandenen Tabellen;
  plain `gfnff` auf denselben Strukturen.
- Was die Messung nicht sagt: nichts über Lösung (pKa), nichts über Geometrien, die GFN2 selbst optimiert hätte.

## M2: Welcher Fehler der Protonierungsenergie führt zu welchem Fehler im Protonierungsgrad? (reine Rechnung)

Kein Lauf, nur ein Modell: lineare Kette aus N titrierbaren Plätzen, Nächste-Nachbar-Abstoßung w zwischen zwei
protonierten Nachbarn (Ising, Transfermatrix exakt), intrinsischer pKa0. Ausgabe: Protonierungsgrad alpha(pH) und
d alpha für einen Fehler d E der Einzelplatz-Protonierungsenergie und für einen Fehler d w der Nachbarkopplung.
Keine Hypothese, eine Umrechnungstabelle; die Parameter (pKa0 7,5, w 0 bis 3 kcal/mol) sind Annahmen, keine Messung.

## M3: Trägt die Zerlegung "Zustandskonstante + Polarisationsanteil" die Protonenaffinität selbst? (nach M1 und M2 geschrieben, vor jeder M3-Zahl)

Designannahme: die Ladungszustandsenergie des neuen Felds ist eine Konstante je Element und Rolle (Valenzzustand) plus
ein Umgebungsanteil, der mit der polarisierbaren Umgebung wächst. Gröbster Stellvertreter für die Umgebung, der in den
vorhandenen Tabellen steht: x = ln(1 + n_heavy) (n_heavy = Zahl der Schweratome ohne das Zentrum). Ziel ist PA_DLPNO
selbst, nicht der Fehler eines Modells (anders als F1.15, das den b2-Fehler als Ziel hatte; dessen Ergebnis "kleines
Signal" ist mir bekannt).
- Modell S: PA = c(Element, Rolle) + s(Rolle) * x; Vergleich K: PA = c(Element, Rolle). Beide leave-one-out auf den
  64 Abstimmspezies (Elemente mit n = 1 je Rolle fallen heraus, n = 60).
- Hypothese H3: LOO-MAD(S) <= 0,85 * LOO-MAD(K). Widerlegt, wenn das Verhältnis > 0,85 ist.
- Hold-out: Konstanten und Steigung der Anionen aus den 35 Abstimmanionen, angewandt auf Hold-out 4 (n = 38,
  n_heavy aus `revgfnff_q30/species.json`, Feld A.nheavy minus 1); gleiche Schwelle 0,85 gegen K mit denselben Konstanten.
- Bekannte Schwäche: n_heavy ist mit Delokalisierung vermengt (F1.15) und kein physikalischer Polarisationsterm; ein
  Bestehen zeigt nur, dass ein Umgebungsanteil dieser Größe existiert, ein Scheitern widerlegt nicht den Polarisationsterm.

## M4: Gibt es eine listenfreie Bindungsvalenz, deren Summe die Lewis-Valenz trifft? (nach M1-M3 geschrieben, vor jeder M4-Zahl)

Designannahme (tragend): die Formalladung eines Atoms wird aus seiner Valenzsumme V_i = sum_j b_ij gelesen
(N mit V = 4 ist +1, O mit V = 1 ist -1, Cl mit V = 0 ist -1), über eine Stufenfunktion mit Plateaus der halben Breite 0,2
um die ganzen Zahlen. Dazu muss V in gewöhnlichen Molekülen auf 0,2 an der Lewis-Valenz liegen, ohne Nachbarliste.
- Formen: P: b = exp((r_i + r_j - r)/c) (Pauling/Brown); Q: P mal glatte Abschneidefunktion 0,5 erfc((r - s (r_i + r_j))/(0,1 (r_i + r_j)));
  N: P mal Dreikörper-Abschirmung prod_k S(x_ijk), x = (r_ik^2 + r_jk^2)/r_ij^2, S = Smoothstep von x_lo bis x_hi
  (ein drittes Atom zwischen i und j löscht den Beitrag, wie die Abschirmung im MEAM).
- Parameter: ein Radius je Element (H, C, N, O, F, P, S, Cl, Br, I), global c, dazu s (Q) oder x_lo, x_hi (N).
- Training: alle neutralen Partner der 64 Abstimmspezies (`f110_sp/<neutral_job>/s.xyz`), Ziel V = Lewis-Valenz
  (H 1, C 4, N 3, O 2, F/Cl/Br/I 1, P 3, S 2), kleinste Quadrate. Moleküle, deren Lewis-Formel Formalladungen oder
  Hypervalenz braucht (Nitro, Sulfoxid, Phosphanoxid, CO, Isonitril), werden vorab am Namen nicht aussortiert, sondern als
  Ausreißer gemeldet.
- Test (Hold-out): die 38 neutralen Säuren von Hold-out 4, ihre 38 Anionen (Ziel am deprotonierten Zentrum nicht
  festgelegt, nur berichtet) und der Cluster `test_cases/structures/clusters/pdmaema-ab2-h2-water24-cl2.grad-defect.xyz`
  (182 Atome; Ziel: N mit 4 Nachbarn V = 4, Cl V = 0, sonst Lewis-Valenz).
- Hypothese H4: für mindestens eine der drei Formen liegen auf den 38 Hold-out-Säuren höchstens 1 Prozent der Atome mit
  |V - V_Lewis| > 0,2, und im PDMAEMA-Cluster ergibt die Plateau-Stufe für jedes Atom die richtige Formalladung
  (2 N +1, 2 Cl -1, alle anderen 0).
- Widerlegt, wenn bei allen drei Formen mehr als 5 Prozent der Hold-out-Atome außerhalb 0,2 liegen oder im Cluster mehr
  als 2 Atome eine falsche Formalladung bekommen. Dazwischen: "offen, Form braucht Arbeit".
