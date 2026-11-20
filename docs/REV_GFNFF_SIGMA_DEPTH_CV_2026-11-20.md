# σ-Tiefen: Paar x Ordnung-Tabelle unter Leave-one-set-out (20.11.2026)

🤖 AI-generated, ⚙️ machine-measured (Sonnet-Agent S3), nicht TESTED. Reine Emulation aus Bindungsdumps, keine Codeaenderung und kein Lauf mit einer angepassten Tabelle (sie existiert im Code nicht).
Binary `release_cuda3` md5 `8de39f91e24390b08a82b5dcf48605ae`, 5 Arme x 2877 Strukturen (GMTKN55 2442, S30L-CI 90, Zucker 345; MOR41 ausgeschlossen) = 14385 Laeufe, 0 Fehler. Rohdaten (nicht versioniert): Sicherung
`_agent_artifacts_2026-11-18/s3_sigma/` (`report.md`, `validation.json`, `fit_results_*.json`, Skripte).

**Frage:** Was bleibt von dem in-sample-Gewinn einer Tiefentabelle (Elementpaar x Bindungsordnung, frueher 98 Klassen: W4-11 55,1 -> 27,4, MB16-43 -> 172) unter Leave-one-set-out (LOSO)-Kreuzvalidierung?

**Antwort: praktisch nichts.** Eine Tabelle dieser Art ist unter Kreuzvalidierung nicht tragfaehig (14 Zielsaetze, 14 Folds).

- **Emulation exakt (n = 1442 Reaktionen, 2822 Strukturen):** Im Gauss-Kern aendert die Tiefe alpha nicht (E = (1-S)(w Eg - dD) + S Em, dD konstant je Bindung); die alpha'-Formel gilt nur fuer die Morse-Flanke (138 von 46368 Form-6-Bindungen).
  Die Reaktionsenergie ist linear in dD je Klasse. Validierung gegen echte Laeufe: ring3 0,12 -> 0,06 und ionic 8 -> 0 / 8 -> 16 mittlere und maximale Abweichung 0,0000 bis 0,0001 (R² 1,000000); pi 0,40 -> 0,30 mit dD aus den Dumps exakt, a priori 0,046 mittlere / 8,1 maximale Abweichung (R² 0,9966; Fehler im Nachbau der sp-Kapazitaet).
  55 Strukturen mit mehreren Topologie-Ecken und 63 von 1535 Reaktionen sind nicht emulierbar, H-O- (mg3-Mulde) und Metallbindungen ausgeklammert.
- **Gewinnbilanz ueber 14 Zielsaetze (Summe der MAD-Gewinne in kcal/mol; Saetze > 5 % besser/schlechter):** grob (32 Klassen, 5317 Bindungen) lambda_CV: in-sample +45,6 (4/0), LOSO -111,2 (2/4); grob lambda = 1e-3: in-sample +113,6 (10/0), LOSO -121,5 (2/6);
  fein (110 Klassen) lambda_CV: +46,1 (4/0), LOSO +13,9 (1/2); fein lambda = 1e-3: +299,7 (13/0), LOSO -131,5 (5/4). Der in-sample-Gewinn waechst mit der Klassenzahl, LOSO nicht: Muster der Ueberanpassung. Ohne MB16-43 (n = 13) bleibt bei grob lambda = 1e-3 ein LOSO-Gewinn von +11,2 (rund 10 % von +115,9 in-sample).
- **Einzelne Saetze (MAD vorher / in-sample / LOSO, grob lambda = 1e-3):** DARC (14) 53,15 / 22,08 / 24,99 (der einzige robuste Fall); W4-11 (140) 48,91 / 39,87 / 47,09; G2RC (25) 51,43 / 43,44 / 54,81; MB16-43 (43) 290,56 / 292,89 / 423,27 (beschaedigt); NBPRC (12) 25,76 / 26,42 / 47,64 (beschaedigt);
  ALKBDE10 (10) 35,74 unveraendert (nur Metallbindungen, der H-F-Hebel liegt in verworfenen Klassen), BSR36 (36) 6,83 unveraendert (isodesmisch, Klassenzahlen kuerzen sich); HEAVYSB11 (11) fein in-sample 45,40 -> 15,90, LOSO 42,98.
- **Schutzsaetze beschaedigt** (Fit auf allen Zielsaetzen, > 5 % oder > 0,5): grob lambda_CV 6 von 43 Saetzen (CDIE20 2,71 -> 8,3, IDISP 9,1 -> 10,1, PArel 15,9 -> 16,5, BHPERI 28,9 -> 30,1 u. a.), grob lambda = 1e-3 10 Saetze (ISO34 16,0 -> 18,3, TAUT15 22,4 -> 28,5, S30L-CI 9,2 -> 12,1, BHDIV10 31,2 -> 35,1, WCPT18 26,2 -> 33,5).
- **Zucker (n = 345, train/test 174/171):** unveraendert (MAD 2,077/2,224, Spearman 0,686/0,414). Die Konformerenergien eines Zuckers verschieben sich um jeweils exakt dieselbe Konstante (36,44 kcal/mol, Spanne 0,0000), weil dieselben Bindungen mit konstantem dD gezaehlt werden:
  **eine Tiefentabelle erreicht Konformere und Zucker prinzipiell nicht** (auch die meisten nichtkovalenten Saetze aendern sich um hoechstens ±0,01).
- **Stabilitaet:** Stabiles Vorzeichen ueber 14 Folds (Folds teilen 13/14 der Daten, die Streuung unterschaetzt die Unsicherheit): negativ H-C -4,6±1,5, C-C(1,25-1,75) -9,8±2,5, H-N -12,1±2,0; positiv H-B +18,6±7,2, C-P +11,0±0,2; 4 Klassen liegen an der ±40-Grenze (Kompensation zwischen Klassen, keine physikalischen Tiefen).

**Einordnung (Vermutung, nicht getestet):** Die Fehler in W4-11, G2RC, DC13 und MB16-43 haengen weniger vom mittleren σ-Tiefenwert je Paar ab als von Bindungsumgebung, Radikalzustand (gfnff kennt keinen Spin) und Metalleffekten.
Die Zucker- und H-O-Frage ist kein Tiefentabellen-Problem. **Nicht geprueft:** ein echter Lauf mit angepasster Tabelle, Mehr-Ecken-Strukturen, H-O- und Metallbindungen, andere Verlustfunktionen (L1, Huber), Gewichtung und Boxgrenze ±40 sind Wahl des Agenten, Sensitivitaet ohne UHF-Reaktionen (LOSO tendenziell schlechter).
