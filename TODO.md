# Curcuma Development TODO List

**Stand**: 2026-10-01. Die frühere Fassung (1380 Zeilen, mit Messprotokollen und erledigten Untersuchungen) steht
unverändert in [docs/TODO_ARCHIVE_2026-10.md](docs/TODO_ARCHIVE_2026-10.md); die Detailmessungen zu den Einträgen unten
sind dort unter der jeweiligen Überschrift zu finden.

Regeln für diese Datei: ein Eintrag hat höchstens drei Zeilen (Was, warum es offen ist, wo die Details stehen). Erledigtes
gehört in `AIChangelog.md` bzw. das Archiv, Fehlerberichte in [docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md).
"Geprüft" heißt: am angegebenen Datum gegen den Quelltext gelesen, nicht neu gemessen. Dateien und Zeilen gelten für diesen
Stand.

## 1. Korrektheit (offen)

  Vermutlich ein statischer Zufallsgenerator; nicht untersucht. `test_cases/test_md_hbond_log.cpp` startet deshalb einen Prozess je Lauf. Betrifft jeden, der mehrere MD in einem Prozess einbettet.



- **GPU-Ladungsplatzierung (`gpu_frag_charge_placement`, 2026-11-15, REV_GFNFF_TODO #36)**: der Plan wird nur am 0,5-Bohr-Verschiebungs-Trigger neu geprueft (CPU: jeder Schritt), eine Planaenderung ist ein gezaehlter Rueckfall (Platzierung bleibt), `-gpu_strict` stoppt dort auch bei einem transienten LBFGS-Probeschritt (OH-(H2O)3, 1 von 62 Auswertungen); Mehr-Varianten-Faelle (22 von 64 GMTKN55, symmetrische Dimere, SN2-TS) und ROCm bleiben CPU-Rueckfall; Kosten der Neuplanung O(N^2) je Trigger ueber 22 Atome nicht gemessen; [docs/FRAG_CHARGE_MODEL.md](docs/FRAG_CHARGE_MODEL.md) "GPU".

- **`-gfnff.charge_groups` auf der GPU** (2026-10-23): GPU-Methode faellt auf die CPU zurueck (Aenderung in `gfnff_gpu_method_impl.h` nicht uebersetzt, nicht gelaufen); mehrere Fragmente nur, wenn jede Gruppe eine Vereinigung ganzer Fragmente ist (2026-10-24) oder mit `"rest": "per_fragment"` (2026-10-25).

- **`-gfnff.charge_groups auto`: offene Grenzen** (2026-10-23): nur Kationen (Anionen, Carbenium fehlen); nur ein Fragment (Ionenpaare, S30L-CI 24/27/28 nicht erfasst); Gruppe einmal je Instanz, kein Neu-Gruppieren bei Bindungsbruch (unstetig, nicht gelaufen); GPU nicht gelaufen. Gruppenausdehnung (Radius 2, 14 Atome) offen (Schritt 3, Potentialmass). [docs/POLYMERBUILD_CHARGE.md](docs/POLYMERBUILD_CHARGE.md)

- **`-gfnff.charge_groups auto` auf hypervalenten P/S-Geruesten** (2026-10-23, n=3): PArel h4p2o71/h4p2o72/s4o41 werden erkannt (Bedingung (c) blockt P/S nicht), Energie +53 bis +178 kcal/mol; freie Gruppensumme bis -0,90 e wird auf +1 gezwungen. Ob P/S-Partner blocken sollen, ist zu entscheiden.

- **Topologie-Cache `<basename>.topo.json` traegt die Molekuelladung nicht** (2026-10-23, n=1): eine bei Ladung 2 geschriebene Datei wird bei Ladung 0 wiederverwendet (gleiche Energie -14,11678988 Eh, (AB)2). Cache-Schluessel um Ladung/Spin ergaenzen; nicht untersucht, ob die Ladung beim Laden doch gelesen wird.

- **`cli_simplemd_14_gfnff_react_h_recombination` schlaegt fehl** (2026-10-23, n=1 Binary mit und ohne Ladungsgruppen-Aenderung): "no bond formation events", MD laeuft 0,2 s ohne Fehler. Ursache nicht untersucht.

- **`polymerbuild`: Optimierungsschritte laufen mit Ladung 0, ohne Ladungsgruppen** (2026-10-23): die Formalladung steht nur im Ergebnis. `-gfnff.charge_groups` existiert, wird beim Bauen aber nicht benutzt (Gruppen der wachsenden Kette je Schritt noetig). [docs/POLYMERBUILD_CHARGE.md](docs/POLYMERBUILD_CHARGE.md)

- **`-opt` (LBFGS++): Abriss der C=O-Bindung bei 5747 Atomen** (diagnostiziert 2026-10-29, [docs/LBFGS_ATOM_STEP_CAP.md](docs/LBFGS_ATOM_STEP_CAP.md)): Schalter `-lbfgs_max_atom_step` (Default auto: 0,2 A ab 2000 Atomen) behebt es in L1. Offen: Schwelle 2000 Atome belegen (nur eine Struktur gemessen), Cap auf MOR41/GMTKN55 pruefen, Bindungscheck am Ende von `-opt`, Nebenbefunde (`alpha=`-Ausgabe, Hilfe `lbfgs_line_search`, Doppel-Default `lbfgs_max_line_search`).
- **Entscheidung: Default von `-md.seed`** (2026-10-31): seit dem Seed-Fix ist der Default -1 = Uhrzeit, eine MD ist also nicht mehr bitgleich wiederholbar (vorher war sie es, weil der Seed wirkungslos war); `cli_gfnff_07_eeq_localinv` wurde dadurch flaky und nutzt jetzt `-md.seed 1`. Alternative: Default 0 (aus Atomzahl und T0, mit der Startgeometrie im Seed reproduzierbar). Betrifft jede MD und alle Vergleichslaeufe.
- **Entscheidung: doppelte MD-Tabellenzeilen bei dt < 1 fs** (2026-11-09, F-MD Punkt 2): ganzzahliges `print_frequency` testet `int(Schritt*dt) % f`, bei dt 0,5 fs drucken Schritt 100 und 101 die 50-fs-Zeile; nicht behoben, weil `gfnff_d4_fused_c6` eine Zeile je Schritt zaehlt. Fix (erste Zeile je Rasterzeit) braucht angepassten Test. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) F-MD.
- **ROCm: Ladungsgruppen und `cn_zero_guard` bleiben auf der CPU** (Luecke, 2026-10-31): CUDA hat beides auf dem Device (Commit `fix/gpu-charge-groups`, gemessen 15,5 ms/Schritt bei 5747 Atomen), ROCm nicht: kein Hardwaretest, Trait `has_charge_groups_cn_guard = false` haelt den CPU-Rueckfall, der HIP-Kern ist nie kompiliert (kein hipcc) und nie gelaufen. Zu tun auf ROCm-Hardware: GPU gegen CPU wie bei CUDA (Gruppensummen, Gradient Cl-, 200 MD-Schritte), dann Trait auf true. Vulkan: nicht betrachtet. Ausserdem: `k_subtract_qtmp` (CUDA) hat keinen Aufrufer, Loeschkandidat.
- **`SimpleMD::CSVR()` hatte statische Verteilungen (Z. 5059, jetzt Instanz-Member `m_csvr_*`, Oct 31 2026, ohne dof-1-Änderung; Fix auf `feature/nebmd-path-sampling` bleibt maßgeblich für dof-1)** (`static std::normal_distribution d`, `csvr_last_dof`, `static std::chi_squared_distribution dchi`, `simplemd.cpp` um Z. 5059): Datenrennen bei mehreren gleichzeitigen SimpleMD-Instanzen (ConfSearch, NEB-MD); der Fix liegt auf `feature/nebmd-path-sampling`, nicht hier. Einzelne MD ist nicht betroffen.
- **Rechenzeit je MD-Schritt ~ N^1,55** (diagnostiziert 2026-10-29, [docs/MD_STEPTIME_SCALING_2026-10.md](docs/MD_STEPTIME_SCALING_2026-10.md)): All-Pairs-Anteil (EEQ-Matrix/PPCG, Coulomb, D4-Liste), N^2 = 74 % bei 5750 Atomen. Offen, Hebel je 5-15 %: Constraint-Block nur fuer Schur/LU, pAp-Pruefung statt serieller Definitheitspruefung, D4-C6-Auffrischung fusionieren; Linearisierung braucht Cutoff/Ewald (aendert Energien, Entscheidung).

- **Literaturverweise der Trajektorien- und Ionen-Methoden pruefen** (Oktober 2026): die Quellen fuer Blockfehler, H-Brueckenkriterium, g(r), Shrake-Rupley, Sondenradius, Bondi-Radien, Fibonacci-Punkte und `-ionize`
  stehen in `docs/TRAJPROPS.md`, `src/core/citation_database.cpp` und `src/capabilities/trajprops.h`; sie stammen aus dem Gedaechtnis der KI und sind NICHT gegen die Arbeiten geprueft. Ebenso offen: welchen Radiensatz Min 2015 fuer die WASA verwendet.

- **Flat-Flag ohne Modulpräfix erreicht den nativen xTB nicht** (bestätigt 2026-10-11, n=1): `-diis_start 1` landet laut `-export_run` in `/opt` und `/sp`, nicht in `/xtb`; der Name ist in
  `curcumaopt.h`, `lbfgs.h` und `native_xtb_method.h` registriert, bei `-verbosity 2` kommt keine Warnung. `-xtb.diis_start 1` wirkt (seit `1bb4781b`). Ursache im Routing nicht untersucht;
  gleiches Muster für andere mehrfach registrierte Namen möglich. Vault: Labor `curcuma GFN2-SCF-Vorkonditionierung`, Schritt 19.
- **Flache SCF-Namen, die auch das Optimiermodul kennt** (2026-10-26, Ursache gefunden): `-diis_start`, `-max_iterations` gehören auch zu `opt`, das `-sp` und `-opt`
  benutzen; das Befehlsmodul gewinnt, also erreichen sie den SCF nicht (keine Warnung). Wirksam: `-scf_max_iterations`, `-scf.diis_start`, `-xtb.diis_start`.
  Offen: soll `-sp` die Optimiererparameter überhaupt besitzen? [docs/PARAMETER_SYSTEM.md](docs/PARAMETER_SYSTEM.md), "Shared module scf".
- **SCF-Modul `scf` bei tblite/xtb/Ulysses nicht gelaufen** (2026-10-26): Abbildung auf `max_iterations`/`damping` nur per `-verbosity 3` gesehen, die
  TBLite-Änderung (GFN2-Anhebung auf 150/0.6 nur ohne Nutzerwert) nur syntaxgeprüft; kein Provider in `release/`. `-hessian` endet mit 0, wenn ein
  Verschiebungs-SCF scheitert (pm3, `-scf_max_iterations 3`), nicht untersucht. [docs/SCF_MODES.md](docs/SCF_MODES.md)
- **Offene Schalen über die CLI: Aliase und ctest fehlen** (2026-10-11): `-multi`, `-multiplicity`, `-uhf`, `-xtb.spin` werden still ignoriert; Zeile 2 "Ladung Multiplizität" der ORCA-xyz wird nicht gelesen;
  ungerade Elektronenzahl ohne `-spin` besetzt fraktional (tblite), xtb nimmt ein Dublett (Entscheidung offen); es gibt keinen ctest für `-spin` (Known Issue #9). Flag mit Leerzeichen und Paritätswiderspruch
  sind seit 2026-10-11 Fehler bzw. Warnung (`CLI2Json`, `buildReferenceOccupations`). Vault: Labor `curcuma GFN2-SCF-Vorkonditionierung`, Schritt 13.
- **GFN-FF-Energie hängt von der Atomnummerierung ab** (911 von 2557 Strukturen, bis 237 kcal/mol bei geladenen Mehrfragment-Systemen;
  in pprcht und curcuma). Referenzeigenschaft, kein Portierungsfehler. [docs/REV_GFNFF_TODO.md](docs/REV_GFNFF_TODO.md) #12, Known Issue #34.
- **GPU-Schrittzeit GFN-FF, Reste und nicht ROCm-spezifische Hebel** (Stand 13. Okt. 2026, Messwerte in [docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md](docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md)): (a) MD-Integrator und Thermostat auf der GPU statt `SimpleMD` auf der CPU (7320 Atome: 4-7 ms Luecke und 4,3 MB Transfer pro Schritt, etwa 10 %); (b) viele kleine Moleküle gebündelt auf der GPU (Konformerensuche, Durchsatz); (c) Coulomb (10 ms bei 7320 Atomen) und Dispersion (7,5 ms) weiter ausreizen, auch 20 % lohnen sich; (e) `-gpu auto` samt Schwelle entfernt (2026-10-26); Break-even Wasser auf ROCm zwischen 300 und 600 Atomen, andere Systemtypen offen; CUDA gemessen 17. Okt. 2026 ([GPU_TUNING.md](docs/GPU_TUNING.md)): MD-Schritt ab etwa 66 Atomen schneller, aber 0,8 s Start je Prozess, `-gpu auto` hat auf CUDA keine Schwelle (Entscheidung offen); (f) projiziertes PCG macht bei 600 Atomen ca. 11 Host-Roundtrips je Schritt, Abhilfe: Konvergenzflag auf dem Device; (g) Logzeile sagt bei kleinem Device-EEQ noch "WP2 dense Cholesky + CPU Schur" (kosmetisch); (d) danach GFN1/GFN2 auf ROCm (Host-Eigenloeser unterhalb eines Break-evens, Cache-L, Pseudo-Diagonalisierung), erst nachdem GFN-FF ausgereizt ist.
- **Periodisches GFN-FF fehlt** (zurueckgestellt, Entscheidung Okt. 2026; ueberholt durch `feature/bulk`, siehe naechster Eintrag): die CPU nutzte das Gitter nirgends, die ROCm-Kernel haben `applyMIC` und `setUnitCell`, aber `unitcell 9 9 9` aendert die Energie von `water8-cluster` weder auf CPU noch auf ROCm (8 Stellen). Plan und Stand: [docs/GFNFF-CPU.md](docs/GFNFF-CPU.md), [docs/GFNFF_STATUS.md](docs/GFNFF_STATUS.md) ("Periodic boundary conditions: not implemented").

- **Periodisches GFN-FF, Stand `feature/bulk` (2026-11-01):** Zelle, CN, D4-Paarterm und -Schwanz, Abstossung, Bindungsterme (A4a), HB/XB (A4b), Topologie-Erzeugung, reaktive Topologie und Ladungs-Ensemble-Fenster (A4c; zerrissene Molekuele werden fuer den Aufbau zusammengesetzt, ein an sein eigenes Bild gebundenes Molekuel wird abgelehnt) sind CPU-periodisch; Coulomb-Paarterm per Ewald hinter `-gfnff.coulomb_ewald` (B2, Standard aus, weil die EEQ-Ladungen noch nicht periodisch sind) ([docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md)); offen: EEQ-Matrix und -Gradient mit Ewald (B3; dann `coulomb_ewald` Standard true bei Zelle), `topology_mode auto` mit Zelle, Pass-2-Bindung ueber die Zelle zwischen getrennt platzierten Fragmenten (nur Warnung), GPU-Portierung (S0-S2 auf CUDA hinter `gpu_periodic`, s. u.; sonst CPU-Fallback bei Zelle), Barostat/NPT (N2; der atomare Virial samt Ewald- und D4-Schwanz-Anteil ist seit N1 da, s. naechster Eintrag).

- **GPU-residente MD (Vorbereitung, nicht begonnen)** (2026-11-05): Integrator/Thermostat/Wrap auf dem Geraet statt in `SimpleMD`. Nach M1 (Fragmentsuche behoben) kostet der Host-Integrator nur noch 1-3 ms/Schritt und die Transfers < 1 ms; der Energieaufruf (Host-EEQ im Hybrid) dominiert. Lohnt daher nur als Teil von S3/S4 (Geraete-EEQ/Ewald). Plan und offene Fragen: Vault `Projekte/curcuma GPU-residente MD (Vorbereitung)`.

- **Barostat / NPT (N2, 2026-11-05) und Virial (N1):** `-barostat berendsen|crescale` mit `GFNFF::updateCell` (CPU, isotrop) ist da (ctests `pbc_npt_*`, [docs/NPT.md](docs/NPT.md)); offen: (a) C-rescale-Gleichungen gegen den Originaltext pruefen (aus Auftrag/Gedaechtnis, eine Websuche ohne Treffer; Idealgas-Test stimmt mit N_eff = dof/3 + 1), (b) Virial der RATTLE-Zwangskraefte (mit `-rattle` abgelehnt; NPT-Produktion laeuft daher ohne Constraints), (c) kein Virial/Zellupdate im GPU-Hybrid (S2; Barostat mit `-gpu` abgelehnt), keiner fuer `frag_charge_model ensemble`, ALPB, ATM, (d) molekularer Virial (COM-Korrektur) nicht berechnet, (e) Plugin-ABI 4: CUDA-Plugin muss neu gebaut werden (hier nicht gebaut), (f) Zelle in der Trajektorien-Kommentarzeile nur mit Barostat (ohne Barostat bleibt die Trajektorie md5-gleich zu N1; Entscheidung des Betreibers, ob jede periodische MD sie schreiben soll), (g) Paarlisten werden bei jeder Zellaenderung neu gebaut (kein Verlet-Argument fuer ein geaendertes Gitter; Mehraufwand gemessen in N2), (h) anisotrope/semi-isotrope Kopplung nicht implementiert. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) N1/N2.
- **Druck-Fernkorrektur (V-LRC, 2026-11-09):** `pressure_lrc` (Standard true) korrigiert nur den D4-Schwanz (g(r) = 1, Grossabstandsform der Daempfung; bei 15 Bohr Rest -3,5 bar an Wasser); fuer die anderen scharfen Radien (HB/XB 21,2, Abstossung 20 Bohr) gibt es keinen Kreuzungsterm im Druck (P1: HB-Radien x1,2 -29 bar, ungeprueft ob Kreuzungsterm). Laeufe vor V-LRC (W1-Matrix, P1, P7, P8, P2, P10) mit altem Druck, NPT-Dichten 0,04-0,32 % zu niedrig ([docs/NPT.md](docs/NPT.md)); CUDA-Plugin auf ABI 6 neu bauen.
- **Periodisches GFN-FF auf CUDA, Stand S2** (2026-11-04, Opt-in `-gfnff.gpu_periodic true`): S1 lokale Terme, Paarbauer, HB-Erkennung, D4-Schwanz mit MIC auf dem Geraet (ctest `gfnff_gpu_pbc_terms`); S2 Hybrid mit `coulomb_ewald` (Standard): periodische EEQ und Ewald-Coulomb auf dem Host, `hasPeriodicEnergy()` true (ctest `gfnff_gpu_pbc_hybrid`), Gewinn gegen CPU nur 1,35-1,46x (MD-Schritt 114 -> 78 ms bei 2910, 324 -> 241 ms bei 5748 Atomen), weil die Host-EEQ (42 / 107 ms je Aufruf) den Schritt traegt (der SimpleMD-Aufwand ausserhalb des Energieaufrufs, 31 / 120 ms, war die Fragmentsuche des Zellwraps, seit M1 1,2 / 2,3 ms; Hybrid jetzt 54 / 135 ms je Schritt); offen: Ewald-Coulomb (S3) und periodische EEQ (S4) auf dem Geraet, Verlet-Trigger der CN-Paarliste (`cnPairListStale`) nur ueber den MIC-Kernel, nicht einzeln getestet, ROCm-Spiegel (S6, `has_periodic_local_terms` false), BATM/ATM ohne MIC (wie CPU), Mehr-GPU-Split mit Zelle gesperrt. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) S1/S2.
- **`hb_scale`, `repulsion_scale`, `dispersion_scale`, `coulomb_scale` auf der GPU** (2026-11-08/09, S-HB, T-SCALE): Rueckfall auf die CPU bei `s != 1` in `createNativeGfnff` ist nicht laufzeitgeprueft (kein Plugin mit ABI 7 gebaut); nach dem naechsten CUDA-Build einmal `-gpu cuda -gfnff.hb_scale 1.5 -gpu_strict true` (muss mit Exit 3 stoppen), ebenso je ein Term-Schalter. Die GPU-Kerne kennen die Faktoren nicht; `evaluateEwaldCoulomb` (GPU-Hybrid) wendet `coulomb_scale` nicht an.
- **Befunde aus S1** (2026-11-04): (a) `-gfnff.hbond false` ist CPU/GPU-asymmetrisch: die GPU behaelt die HB-CN-Modulation der X-H-Bindungen (urea197 6,5e-3 Eh/A); (b) `-gfnff.coulomb false` schaltet auf der CPU seit S1 auch Selbstterm und TERM 1b ab (vorher nur den Paarterm; GPU-Paritaet) - Entscheidung des Betreibers, ob das so bleibt (kein ctest/Skript benutzt den Schalter; die D1-Vergleichslaeufe `nve_coulomboff` in docs/WP-PERIODIC-NONBONDED.md wurden mit dem alten Verhalten gemacht).
- **GPU-Plugin-ABI, offene Reste** (2026-11-03, S0): Version gilt fuer `libcurcuma_{cuda,rocm,vulkan}.so`, nicht fuer `libcurcuma_cuda_mgpu.so`; ROCm-/Vulkan-Einstiegsdatei mit Versionssymbol ungebaut (kein SDK hier); bei jeder Aenderung an `ComputationalMethod`/Plugin-Schnittstellen `CURCUMA_GPU_PLUGIN_ABI_VERSION` erhoehen (keine automatische Pruefung, z. B. CI-Vergleich der vtable). [docs/GPU_PLUGIN_STARTUP.md](docs/GPU_PLUGIN_STARTUP.md)

- **RATTLE, Befunde M1** (2026-11-05, [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) M1): (a) die 1-3-Liste in `InitConstrainedBonds()` findet nur Ketten i > j > k (`for (int k = 0; k < j; ++k)`), H-O-H mit O zuerst bekommt 0 Winkel-Constraints, `-rattle_13 true` wirkt auf die Wasserboxen nicht (Fix aendert jeden `rattle_13`-Lauf); (b) Bindungen, die in der Eingabe ueber eine Zellflaeche reichen, bleiben unconstrained (nur Warnung; Abhilfe: Eingabe auspacken oder Liste/Schleifen mit MIC); (c) Standard `rattle_tol_13` 1e-3 A^2 kostet starres Wasser 100x Energieerhaltung gegen 1e-7 (n = 1); (d) `DistanceMatrix()` beim Aufbau: 2 dichte NxN-Matrizen (2 x 264 MB bei 5748 Atomen).
- **Fragmentsuche je MD-Schritt** (2026-11-05, M1): Rest 1,2 / 2,3 ms (2910/5748 Atome) fuer die Zellgitter-Suche in jedem Schritt; Wiederverwendung mit Haut-Kriterium spart sie, macht den Wrap aber verlaufsabhaengig (Entscheidung Betreiber).

- **`wall_potential pbc` ohne periodische Energie** (2026-11-03, A6): Notloesung (Freiraum 1,8 A, Reflexion) bleibt fuer alles ausser CPU-GFN-FF mit Zelle und `coulomb_ewald`; offen: Box zur Zelle machen (Option 1), Entscheidung Betreiber. Option 2 (+L/-L) erledigt in A6b. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) A6.

- **MD-Restart: Datei schlaegt CLI** (2026-11-02, Befund D1): `-restart_file` uebernimmt `thermostat`, `dT`, `MaxTime`, `T` aus der Datei und ueberschreibt die CLI-Flags; ein Protokoll "CSVR, dann NVE aus dem Restart" braucht deshalb eine editierte Datei. Entscheidung offen, ob die CLI gewinnen soll (docs/WP-PERIODIC-NONBONDED.md D1). Seit F-MD (2026-11-09) gewinnt `-seed` (nur dieser Schluessel).

- **Ewald-Coulomb/EEQ (B2/B3/P1) offen** (2026-11-03): nach P1 2910 Atome 70 ms je `Calculation(true)` (ohne Zelle 46), groesster Posten Kernel-Aufbau je Geometrie (erfc, 56 ms bei 5748 Atomen) und SimpleMD mit Zelle (~37 ms je Schritt mehr als `Calculation`, nicht lokalisiert); GPU mit Zelle -> CPU-Fallback ohne `gpu_periodic`, mit Opt-in der S2-Hybrid (EEQ/Ewald weiter auf dem Host); Virial/NPT fehlt; `GAUSSIAN_CORRECTION_XMAX` 6 erzwingt r_g < L/2 (Cl/Br/I 17-18 Bohr, Ne 25); dxi liest bei 2-fach koordiniertem C einen Rohgeometrie-Winkel. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) P1.
- **Solvername wirkt auf den Topologieaufbau** (2026-11-03, Befund P1, auch vor P1): `-solve_method pcg` statt `auto` aendert die periodische Energie der 2910-Atom-Box um 3,75e-6 Eh, cholesky vs pcg bei 900 Atomen 5,4e-7 Eh (Winkel-, Torsions-, HB-Parameter); vermutlich ein nichtperiodischer EEQ-Loesungsschritt im Topologieaufbau, der den Namen liest. Nicht untersucht.

- **XB-Gradient falsch (GFN-FF, CPU und CUDA, unabhaengig von der Zelle)** (2026-11-01): `calcHalogenBonds` Daempfungsableitungen: Kurzreichweite mit falschem Vorzeichen, Langreichweite r/c statt 1/r (`k_*` in `cuda/gfnff_kernels.cu:1952-1958` gleich); FD-Fehler 1,2e-4 von 5,4e-4 Eh/A (F-I...Pyridin + Essigsaeuredimer); beide Korrekturen zusammen: 4e-12 (ausprobiert, nicht uebernommen). [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) A4b.

- **Periodisch, kleinere Punkte** (2026-11-01): D3 (gfn1 nativ, `uff-d3`) ohne Verbraucher, da dort nirgends MIC; natives gfn1/gfn2 liest `m_has_pbc` nirgends (rechnet mit Zelle still nicht-periodisch); D4-Schwanz ohne R0-Daempfung (Fehler 2,1 % bei r_c 11,5 Bohr, 3e-5 bei 35); `calculate()` ausserhalb `calculationSingle()` behaelt den letzten Schwanz (react `dE_jump`, `NumGradFixedCharges`); NVE-Erhaltung mit Schwanz ungeprueft.

- **GFN-FF `cn_accuracy`: Abweichung von der Referenz** (2026-11-01): Standard 1 gibt 10 Bohr, die Referenz 0,1 = 12,25 Bohr (`gfnff_interface.f90:256`); Topologie-CN fest 40 Bohr statt `cnthr`; Hilfetext "10 matches the reference" und Kommentar bei `mchar` (accuracy 1) stimmen nicht. Keine messbare Energiewirkung (erf-Terme jenseits 10 Bohr exakt 0).
- **Frag-Ladungs-Ensemble auf der GPU**: geladene Mehrfragment-Systeme laufen seit 14. Okt. 2026 auf der CPU-Methode (GPU-Rueckfall, gezaehlt); das Ensemble selbst (`GFNFF::fragEnsembleBlend`) laeuft nur dort. Auf der GPU abbilden waere die Alternative, [docs/FRAG_CHARGE_MODEL.md](docs/FRAG_CHARGE_MODEL.md).
- **ROCm**: GFN1/GFN2 ignorieren `-scf_mixed_precision false` (G2-13); Energiesummen nehmen wave32 an (F-17). Dokumentiert in
  [docs/MULTI_GPU_GAPS.md](docs/MULTI_GPU_GAPS.md). Leistung (EEQ auf der CPU, rocSOLVER-Eigenloeser):
  [docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md](docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md).
- **Exitcode bei fehlgeschlagenem Setup**: `-md` gibt seit `a2b7c5f0` 1 zurück; prüfen, ob dasselbe für `-opt` und `-sp` gilt (nicht geprüft).
- **UFF- und QMDFF-Gradient falsch** (Eintrag vom 2026-09-27: UFF-Winkel ohne den Faktor -sin(theta); Fix vorbereitet, Betreiber: "erstmal nicht").
  Nicht erneut geprüft; Details im Archiv unter "UFF- und QMDFF-Gradient falsch".
  ~13,6 Å mittlere Verschiebung bis zum Auslösen. Aus der Fortran-Referenz übernommen (`gfnff_ini2.f90:717`); vor einer Änderung gegen
  MOR41/GMTKN55 prüfen und das Abweichen von der Referenz entscheiden.
- **D4-ATM-C6 auf den Tripeln bleibt auf dem Setup-Wert eingefroren.** Ohne Wirkung, solange `dispersion_atm` aus ist (Voreinstellung).
  Ein Paar, das erst später in 60 Bohr eintritt, wurde nicht durch einen Test erzeugt. [docs/GFNFF_PAIR_LIST_REFRESH.md](docs/GFNFF_PAIR_LIST_REFRESH.md).
- **Optimierer**: (a) der eigene L-BFGS bleibt bei Koffein/GFN-FF ab Schritt 33 stehen (die Stillstandserkennung `-opt.stall_steps` beendet
  den Lauf inzwischen, Ursache nur per Codelesung); (b) `mixture2`: kein Abstieg an einer N-H···O=C-Brücke, nicht eingegrenzt;
  (c) der `auto`-Optimierer kann bei hochsymmetrischen Systemen mit nur totalsymmetrischer Mode abbrechen (Td-CH4, gfn1; `-opt.optimizer lbfgs` geht).
- **GFN-FF-NVE-Drift auf `complex`** (231 Atome): 6,1e-3 Eh über 1 ps bei dt 0,5 fs, unabhängig vom EEQ-Löser. Nicht untersucht. Auch `-gpu cuda` polymer_2x NVE 400 fs: Etot -0,0548 Eh in allen Läufen, schon vor den Optimierungen vom 2026-10-11 (n=2 je Binary).
- **SIGSEGV am Ursprung nicht gefunden** (2026-09-24; ASan, compute-sanitizer, gdb ohne Treffer). Eintrag im Archiv.
- **`DC13/c20bowl`**: Coulomb -6,29 kcal/mol gegen die Referenz, Ladungen ~6x zu groß, nicht eingegrenzt (Known Issue #14).
- **Reproduzierbarkeit**: GPU läuft nicht bitgleich (`atomicAdd`-Reihenfolge); CPU nicht bitgleich über verschiedene Threadzahlen
  (`FFWorkspace` partitioniert nach Threadzahl). Betreiber 2026-09-27: später. Erster Schritt: Repulsion als Sammel-Kernel hinter
  einem Schalter, messen auf A4500 und H200. Archiv: "CPU/GPU-Trajektorien-Divergenz" und "Bitgleichheit". Stand 17. Okt. 2026: GFN1/GFN2-SCF auf der GPU bitgleich; GFN-FF-CUDA-Ladungs- und Kraftpfad ebenfalls (Fixkomma, 9 von 9 Trajektorien identisch); Gradienten von GFN1/GFN2 ebenfalls; Energien ebenfalls; offen sind ROCm und Split gegen Ein-GPU-Lauf (1e-12, FP32 + anderer Kernel), Optionen in [docs/GPU_REPRODUCIBILITY.md](docs/GPU_REPRODUCIBILITY.md).
- **Verbosity** ist ein geteilter Static und lässt sich über `CxxThreadPool`-Worker nicht sauber scopen (Known Issue #3).
- **ConfSearch**: Wide-Hill-MTD-Aufblähung innerhalb eines Laufs; `threads=1` im Legacy-Modus mit Fortschrittsbalken (SIGSEGV nach der
  Optimierung, Eintrag von 2025, nicht erneut geprüft). [docs/CONFSEARCH_ROADMAP.md](docs/CONFSEARCH_ROADMAP.md).
- **Windows**: `-DUSE_PORTABLE_MATH=ON` nicht auf einer echten Windows-Maschine bestätigt ([docs/PORTABLE_ERF.md](docs/PORTABLE_ERF.md)).
- **Ladungsplatzierung** (Known Issue #31) nicht getestet für periodische Systeme, GPU-Laufzeit, viele Fragmente in Kontakt und lange MD mit
  `frag_charge_s_max` > 1.
- **Ladungsplatzierung gegen r2SCAN-3c gemessen (2026-10-07 bis 13, ungetrackt unter `test_cases/frag_charge_{r2scan,md,aimd,forces}/`)**:
  Reaktionen mit Ionen (n=20): MAD `reference` 140,8 → `ensemble` 67,2 kcal/mol, 20/20 näher dran. Cl-(H2O)6, Ion zuletzt: `reference`
  verliert das Ion in 5/5 Läufen, `ensemble` 0/5; Kraft-RMSE gegen r2SCAN-3c (50 Frames, Eh/Bohr) 0,0183 → 0,0067 (GFN2-Frames) bzw.
  0,0184 → 0,0055 (r2SCAN-Frames). Na+(H2O)6: Kraft-RMSE nur 13 % bzw. 3 % kleiner, beide Regeln weit weg (cos 0,4-0,5). Bei Ion zuerst
  identisch. Offen: das Chlorid ist in GFN-FF überkoordiniert (CN_O 5,3 gegen 4,34) und zu zentral (1,0 gegen 2,1 A), EEQ-Delokalisierung, Thema für
  rev-gfnff; Auswertung der Ionendynamik mit gelockerter Haltebedingung nur als neue Auswertung mit Vermerk.
  Vault: `Offene Fragen/Ladungsplatzierung bei geladenen Mehrfragment-Systemen ...`.
- **Gruppe D gerechnet (2026-10-15, `test_cases/frag_charge_groupD/`)**: 42 Systeme (Halogenid-, Kation-Wasser, Ion + Organik, Zwitterion), r2SCAN-3c-Geometrien,
  Größe E_int ohne Relaxation. **Bei Ion zuerst sind `reference` und `ensemble` in 42/42 identisch**; bei Ion zuletzt ist `ensemble` in 18/42 näher, in
  4/42 schlechter (F- mit 1-4 H2O), 20 identisch. MAD gegen r2SCAN-3c (kcal/mol, alle n=42): GFN2 43,1; `reference` Ion zuerst 54,1; `reference` Ion zuletzt
  75,8; `ensemble` 54,1 (beide Reihenfolgen); ohne Mg2+ (n=38) 25,3 / 49,2 / 25,3. Der Restfehler der Ionenenergetik ist größer als der
  Platzierungseffekt; Mg2+ 255-398 kcal/mol falsch (auch GFN2). Isomerenordnung D1 n=6 nicht entscheidbar (Differenzen 0-4 kcal/mol).
- **F-···H2O in GFN-FF (2026-10-15)**: Fehler gegen r2SCAN-3c +47..+70 kcal/mol (E_int F-·H2O +28,4 gegen -41,5), identisch bei beiden Regeln mit Ion zuerst,
  also keine Platzierungsfrage. n=1: gestrecktes Wasser (O-H 1,096 A, F···H 1,32 A) kostet im Bindungsterm +35,8 kcal/mol; n=2-4: nichtgebundene
  Abstoßung +38..+49 (Cl-/Br- +3..+11), kleinster F···H 1,3-1,55 A. `reference` Ion zuletzt wirkt dort besser, weil die falsch platzierte Ladung
  den Fehler um -5..-57 kcal/mol verschiebt (bei Cl-/Br- +29..+55 in die falsche Richtung): zufälliger Ausgleich. Abstandsabhängigkeit der Abstoßung nicht
  durch Variation geprüft (n=4 F-Komplexe). Thema für rev-gfnff. Details: Vault `Offene Fragen/Ladungsplatzierung ...`, Abschnitt Gruppe D.
- **`topology_mode auto`: kein Ensemble-Fehler, sondern fehlender Neuaufbau bei `reference` (diagnostiziert 2026-10-15)**: Na+(H2O)6 NVE, Ion zuerst: bei
  t = 0,1965 ps gibt `ensemble` -0,793364 Eh = frischer Einzelpunkt, `reference` -0,768949 (15,3 kcal/mol daneben), weil `auto` die Wechselwirkungslisten nur mit
  `reuse_topology_check true` neu aufbaut (Default `false`, `gfnff_method.cpp:3401`). Mit dem Schalter zeigt `reference` denselben Sprung (0,0233 gegen 0,0234 Eh):
  Bindungsflackern, nicht die Regel. **Offen**: (a) auch mit Schalter weicht `reference` bei t = 0,0855 ps schlagartig um -3,9e-3 Eh (2,5 kcal/mol) vom frischen Einzelpunkt ab
  (24 Schritte nach dem Neuaufbau bei 0,0735 ps, der selbst bis 8e-7 Eh stimmt; Versatz im Coulomb-Term, verschwindet mit `-gfnff.coulomb false`; endet beim Update bei 0,09 ps);
  vermutlich eine statische EEQ-Größe des `auto`-Zwei-Stufen-Caches, nicht identifiziert, braucht Debug-Ausgabe der Phase-2-Eingänge; (b) soll `auto` den Neuaufbau
  standardmäßig einschalten oder warnen (Betreiberentscheidung). Details: Vault `Offene Fragen/Topologiesprünge in der GFN-FF-MD von Ion-Wasser-Clustern`.
  **`master` (Klon `../master/curcuma`, 9ef9b98c, 2026-10-14) hat den Check nicht**; sein `auto` weicht in der MD bis 2,8e-2 Eh (17 kcal/mol) von frischen Einzelpunkten ab
  (11/60 Frames `reference`, 4/60 `ensemble`, je ein Lauf). Der Neuaufbau-Code ist Commit 0bd3c80a (2026-09-13, `-gfnff.reuse_topology_check`, bei `-batch_reuse_topology` automatisch an);
  Cherry-Pick auf 9ef9b98c konfliktiert in 3 Dateien (gfnff.h 1, gfnff_method.cpp 2, main.cpp 1 Hunk: PARAM-Block, refaktorisiertes getnb, Batch-Modus), also manuelle Portierung
  (~150 Zeilen: `perceiveGeometricBonds()`, Check in `Calculation()`, `rebuildForceFieldForCurrentGeometry()`, PARAM). Kein Default ändert sich, solange der Schalter `false` bleibt.
- **Bindungsflackern an der GFN-FF-Fragmentgrenze**: Energiesprung bis 70 kcal/mol ohne Fragmentzahl-Wechsel (Na-O-Bindung, Bindungsterm
  -66,8 kcal/mol), unabhängig von der Ladungsregel; gehört zu rev-gfnff (kontinuierliche Gewichtung statt Stufe).
- **rev-gfnff OverCoord (🤖/⚙️, 2026-10-17)**: Option A übernommen (`-gfnff.rev_over_budget`, `-gfnff.rev_over_metal_pairs`); Onium-Regel übernommen (`-gfnff.rev_share_onium_rule`, 31/38 Onium < 1 kcal/mol, WTMAD-2 102,59). Partnergewichtung als Opt-in übernommen (`-gfnff.rev_over_partner_weight`, Default false; an: WTMAD-2 100,37, PX13 357,6 -> 267,5); Default-Umstellung offen: `ch4_CH3` bewertet (kein neues Artefakt), aber Klasse-S-H-Kontakte bei 2,3 A verlieren bis 40 kcal/mol Repulsion (STAGE3A 1.5.2).
  Offen: 14 BH76-H-Abstraktions-TS 4-25 kcal/mol, 5 Strukturen H-Anion-Kontakt 1,6-3,7 kcal/mol, S30L-CI 24 (Dikation, 71 kcal/mol), PR17 (Metall-Amin f=0,75), MB16-43, HAL59; React-MD und GPU nicht geprüft.
  [docs/REV_GFNFF_STAGE3A.md](docs/REV_GFNFF_STAGE3A.md) 1.5/1.5.1, `test_cases/revgfnff_overcoord/REPORT.md` (ungetrackt; Onium-Beleg in 1.5.1 verlinkt).
  **Refit-Sonde (2026-10-17)**: der Reaktionsfehler ist nicht bindungsadditiv (Ridge, leave-one-subset-out, WTMAD-2 nach Korrektur 275,6 statt 103,9, p=1,0); ein Well-Tiefen-Refit je Klasse
  brächte ≤ ~3 von 11,3 Einheiten Lücke zu `gfnff`. Vor jedem Element-Refit: Share/Over-Coordination in Onium und TS (zwei Aufträge vorbereitet: `test_cases/revgfnff_share_onium/AUFTRAG.md`); dann D = s·|k_b| prüfen.
  **react-MD zur Partnergewichtung (2026-10-17)**: 1440 Läufe, 10 Systeme: `-gfnff.rev_over_partner_weight` als Default nicht vertretbar (dt 0,25 fs: schlechte Trajektorien 0,033 → 0,128, dp +.094 [+.028, +.178]; ab 2000 K energetischer Kollaps bei NH3-Systemen);
  Opt-in für Einzelpunkte/Barrieren bleibt. **5a (2026-10-17)**: Mechanismus = zwei H am selben N entwerten sich (OverCoord 194–274 → 4 kJ/mol), react-Topologie bildet/behält eine H–H-Bindung bei 1,5 Å; Kandidat `-gfnff.rev_over_partner_hh` (`test_cases/revgfnff_pw_md/5a/fix_5a.patch`) nicht angewendet (Methanol-Dimer-Kollaps hat Ursache in der Basis). Offen: Code-Ursache der H–H-Bindung bei 1,5 Å; Methanol-Dimer −1274 kJ/mol (Onium-Regel macht es tiefer, n=1 Frame); Protonentransfer N–H···O −54..−103 kJ/mol gegen +396..+474 (r2SCAN-3c); `rev_dt_cap`. Journal: Vault `Labor/curcuma rev-gfnff.md`. **5c (2026-10-17)**: Ursache der H–H-Bindung bei 1,5 Å = verwaister, nicht mit w gewichteter Fading-Well; Fix `-gfnff.rev_fading_well_weight` (Default true, false = Legacy) **übernommen** (Betreiber, 2026-10-17; persistente geminale H–H 8/144 → 0/144, FD-Kriterium 5e-5 für die zwei Basisdefekte gelockert; docs/REV_GFNFF_STAGE1.md "Fading-well weight"). Offen: CH4-Gradientenfehler am C-Atom (bis 2,6e-4 Eh/Å, h-unabhängig); Knick am Anfang des Blendfensters (linear in h); Rückweg 1,2–1,4 Å Bond-Term 125–289 kJ/mol zu hoch (Fix verschlechtert 1,3–1,4 Å); A1 + Fix 4/6 Explosionen (NH3–H2O); Methanol-Dimer; Protonentransfer-Scan. **Gradientenfehler (2026-10-18)**: CH4-Sockel = Coulomb-Gradient in react-MD inkonsistent (EEQ-Eingaben aus `getCachedTopology()` statt Workspace, `prepareCNAndEEQ()`); Fix `-gfnff.rev_react_eeq_sync` (Default true) **übernommen** (2026-10-18; echte Plateaus 93 → 21 über 7684 Frames, Einzelpunkte 2647/2647 unverändert; docs/REV_GFNFF_STAGE1.md "EEQ sync"), Rest 1,3e-4 Eh/Å offen. Knick bei s = 0 (C1-Fensteranfang, Krümmungssprung 4,7 Eh/Bohr²): C2-Fenster senkt die NVE-Drift (−1,5e-4 Eh/ps, n = 18), ändert aber die react-Ereigniszahl um +47 bis +174 % (n = 6) → nach Vorab-Regel **nicht übernommen**; offen, warum C2 mehr Ereignisse erzeugt (Patch `test_cases/revgfnff_gradient_defects/c2/`). **C2-Messung (2026-10-18 abends)**: Mehr-Ereignisse mit C2 = C1 löst die Übergänge bei dt 0,125 nicht auf (23 % des dt-konvergierten Rebuild-Werts, C2 107 %); bei dt 0,25 sehen beide Arme nur 4 bis 13 %; 98 % der Ereignisse bei konvergiertem dt sind Rattern eines geminalen H–H-Paares; H2-Bad bei dt 0,125 mit C2 driftet stärker (3,3e-2 gegen 8,0e-3 Eh/ps). C2 als Opt-in übernommen (`-gfnff.rev_window_c2`, Default aus; Betreiber, 2026-10-18; docs/REV_GFNFF_STAGE1.md "C2 blend window"). Bericht: Vault `Labor/curcuma rev-gfnff.md`, Rohdaten `test_cases/revgfnff_gradient_defects/c2b/` (ungetrackt). **dt-Cap (2026-10-18 nachts, 1617 Läufe)**: Option B **umgesetzt** (Betreiber, 2026-10-18): Cap nur in react, 0,125 fs bis 1000 K, 0,03125 fs darüber (`-md.rev_dt_cap`, `_hot`, `_hot_threshold`), `constant` ohne Cap; Test `cli_simplemd_21`; docs/REV_GFNFF_STAGE1.md "Time-step cap". Offen: Tests 16, 17, 20 laufen jetzt bei 0,03125 fs, ihre Kalibrierung bezieht sich auf 0,25; `temp_regions` ungeprüft. **react-Koffein (5j, 2026-10-23)**: Ursache = 1,3-Bildungsschwelle 1,611x über den Fünfring-1,3-Abständen; als **Opt-in** übernommen `-gfnff.rev_bo13_valence` (Valenzgate, Ringschlüsse 47/54) und `-gfnff.rev_bo13_guard` (Abstand, 12/54), Default aus, Test `cli_simplemd_22`; docs/REV_GFNFF_STAGE3A.md 2.6. **QM-Referenz 5i/5j erledigt (2026-10-23, r2SCAN-3c ohne ZPE, n=1 Pfad je Fall)**: CH4-H2-Abspaltung 114/137 kcal/mol (> 100, unerreichbar), Cyclopropan-H-Shift TS 67,7 (~1e-3 je 10 ps bei 3000 K, Basis 3/6), Trimethylen-Ringschluss ≤ 5,9 (vom Gate erhalten); docs/REV_GFNFF_STAGE3A.md 2.6. **Valenzgate Default an (2026-10-23)**: SP 2647/2647 bitgleich, ctest 96/96 (Test 20 Pin-Arme auf Gate aus), Koffein 0/18 Kollaps, Positivkontrollen 47/54; blockiert geminale H-H, H-Shifts im gesättigten Ring, konzertierte Eliminierungen/Additionen. Offen: Methanol-Dimer-Kollaps 1/6; Gate mit Default an ungeprüft auf GPU, periodisch, > 66 Atome.
- **rev-gfnff Energetik-Defekt (🤖/⚙️, 2026-10-23, r2SCAN-3c ohne ZPE, n=1 Pfad je Fall)**: CH4 → CH2 + H2 60 statt 137 kcal/mol, Cyclopropan-Öffnung 105 statt 56, Trimethylen → Cyclopropan −124 statt −56, Allyl⁺ → Cyclopropyl⁺ −38,5 statt +32,6; Valenzgate verdeckt das in MD. **5k-Diagnose**: Bond-Term trägt den Endpunktfehler auf allen 8 Pfaden = Welltiefen-Buchhaltung (sp2-Reparametrisierung von CH3 ohne pi-Partner: C–H-BDE CH4 77,7 statt 108,3, Ethan C–C 47,5 statt 89,0; 3-Ring-Wells +18/+21 je Bindung).
  Basisfehler ist GFN-FF (gfnff Endpunkt-Mittel 49,4 über 7 Pfade), mg3 verstärkt gleichsinnig (rev react 72,9, MAE 188 Frames 30,9 gegen gfnff 24,6). Optionen 1–5 mit Kosten: docs/REV_GFNFF_STAGE3A.md 2.6. **5k-b** (Option 3, Unterkoordinationsterm p_C, Patch nicht übernommen): Pfade MAE 30,9 → 35,4, GMTKN55 gepaart +0,59 (2 SE 0,37), Ethan-Test +19,6; nächster Kandidat Option 4 (3-Ring-Wells).
  Nebenbefund: test_cases/revgfnff_bench/run_bench.py nutzt build_bench/curcuma (853839bc), dessen energies_bench.json ist veraltet (revgfnff 1081/2647 gleich zu release f8375bf5); Vergleiche nur mit frisch gerechneter Basis.
- **Segfault: `-md_method gfnff -opt_method uff` in ConfSearch (Sep 11, 2026, not re-checked after the Oct 2026 master merge)**. Crash in
  `~EnergyCalculator` while `CxxThreadPool::~CxxThreadPool()` tears down the MD threads, after the
  run has produced correct results. Reproducible 3/3. Measured scope: ONLY this pair --
  gfnff/gfn2, gfnff/qmdff, gfnff/eht, uff/uff, uff/gfnff and gfn2/uff all run clean, so no
  production path is affected. Appeared with the Sep 2026 master merge (`611cdd6a`): pure master
  does not crash on the same command, and the confsearch branch did not before the merge, so it
  is the combination of this branch's ConfSearch with master's ForceField/FFWorkspace rework.
  Not triggered by any ConfSearch switch (`-topology_lock`, `-confgen_phase`, `-opt_feedback_bias`,
  `-relax_pes`, `-snapshot_dedup_rmsd` all still crash). `MALLOC_CHECK_=3` reports no heap
  corruption, so it is a stale/invalid object rather than an overflow -- next step is an
  AddressSanitizer build. `cli_confsearch_04` was moved to qmdff, so the suite is green and this
  issue is NOT covered by a test any more.
- **LBFGSpp prüft die Krümmung nicht** (geprüft 2026-10-18, n=1): `BFGSMat::add_correction` überspringt das Update bei `s'y <= 0` nicht; auf einer rauen Delta-ML-Fläche (alte Defaults, 120 Zentren) bricht der Optimierer `auto` mit Exit 1 ab. Beobachtet an `cli_deltaml_01` mit dem alten ACSF-Gitter, mit den neuen Defaults (6 Schalen, eta 4) konvergiert er. Details: `AIChangelog.md` (Delta-ML), Vault `Projekte/curcuma Delta-ML`.
- **`-opt.optimizer lbfgs` macht bei großem Startgradienten einen Nullschritt** (n=160 Läufe, 2026-10-19): ab etwa 0,3 Eh/Bohr Exit 1, 0 Iterationen, kein Fehlertext, auch für GFN2 und GFN-FF allein (400-K-MD-Frames); der Standardoptimierer läuft durch. Ursache nicht untersucht.
- **Delta-ML: Modellenergie am eigenen Optimum zu niedrig** (n=20 je Molekül, 2026-10-19): bei `lambda 1e-6` und 4000 Zentren liegt sie um bis zu 34 kcal/mol unter GFN2 (19/19 auf dem Trisaccharid), `lambda 1e-3` beseitigt das und verschiebt die Energie um 7 bis 16 kcal/mol nach oben; `uncertainty_abort` hilft nicht. Details: `docs/DELTA_ML_RETEST_2026-10.md`.
- **Delta-ML aktives Lernen: Abbruchkriterium** (2026-10-27, n=3+3 Läufe peo8): ersetzt durch Pool über `al_window` 3 Zyklen, zentrierte Fehler, 10-%-Quantil, Ziele 2,5/3,5 kcal/mol aus Tuning-Seeds 4-6; `both` = Validierung `al_patience`-mal + Indikator im Stoppzyklus. Löst in 2 von 3 Läufen aus (Zyklus 18, 19), Zeitpunkt vom Indikator bestimmt, JSD wie N0 (0,221).
  Offen: andere Moleküle, ob `validation` allein (stoppt bei 7-9) gleich gute Modelle gibt, Wandzeit +20-38 % ungeklärt. Details: `docs/DELTA_ML_ACTIVE_LEARNING_2026-10.md` (Addendum). Warntext `not converged ... was not met in N consecutive cycles` (`activelearn.cpp:1311`) sagt nicht, ob Validierung oder Indikator fehlte.
- **`charge_groups ionpairs`** (experimentell, Paritätsregel, 2026-10-24): setzt Formalladungen auch in Protonentransfer-TS und Komplexen mit geteiltem
  Proton (WTMAD-2 +0,47; WCPT18/PX13 bis +143 kcal/mol; Kontrollen 6/10 +39 bis +196). Offen: Wahrnehmung Guanidinium/Amidinium, Phosphonium,
  Sulfonium, protonierte Carbonyle, Dianionen; Gruppen je Instanz eingefroren (MD/react nicht geprüft). [docs/FRAG_CHARGE_MODEL.md](docs/FRAG_CHARGE_MODEL.md)
- **`charge_groups metal_ions`** (experimentell, 2026-11-12, REV_GFNFF_TODO #28): Alkali-/Erdalkalikation behält seine Formalladung als EEQ-Gruppe; CHB6 52,7 → 23,0 (n=6),
  held-out M+-Cluster 46,3 → 24,5 (n=9, 2/9 schlechter). Offen: M-L-Bindungsterm (-25 bis -40 kcal/mol bleibt), Mg2+/Ca2+, GPU/MD, Systeme mit Gegenion (Regel aus).
- **Kontinuierliches Ladungsmodell für Ionenpaare** (rev-gfnff, SQE/ACKS2-artig): kein geprüftes GFN-FF-Maß trennt Ammoniumhalogenid-Paare von
  Protonentransfer-TS. Falsifikator-Paket im Vault; dessen `species/*.xyz` passen bei 85/124 Spezies nicht zu den ORCA-Energien (vor Nutzung ersetzen).
- **Fragmentreihenfolge im Mehrfragment-EEQ**: IL16/144 (neutrales Ionenpaar) ändert beim Vertauschen der Fragmentreihenfolge die Energie um
  -2,4e-4 Eh und Ladungen um 7,8e-3 e, ohne Schalter, auf allen Lösern; mit `ionpairs` -4,1e-4 Eh; 230/187/008: 0 (n=1 je, 2026-10-24, nicht eingegrenzt).
- **Coulomb-CN-Kettenregel bei CN = 0, Rest** (2026-10-25): CPU-Schalter `-gfnff.cn_zero_guard` (opt-in, Known Issue #43). Offen: CUDA/ROCm-Kernel
  `k_subtract_qtmp`/`k_coulomb_postprocess` (bisher CPU-Rückfall, GPU-Zweig nicht übersetzt), Bestätigung in pprcht `gfnff_engrad.F90` (nur Vorrunde),
  Default-Entscheidung (Betreiber); Hessian (FD der Gradienten) erbt den Schalter, nicht gelaufen.
- **`frag_charge_model ensemble` bei Polymer^n+ + Cl-** (2026-10-25, n=1 je): Einheit nur +1, daher Q = +1 aus (AB)2 (+2) und Cl- als Polymer 0 / Cl +1
  (Paritätsregel), (AB)3+Cl-: Polymer +1 / Cl +1. NVE 1 ps, 50 K: Etot-Sprünge bis -0,093 Eh (4 > 1e-3), der erste bei H(N)...Cl 1,65 A;
  `reference` und Dateigruppen 1e-5 bzw. 2e-7 Eh/ps. Ursache des Sprungs in der MD nicht eingegrenzt. [docs/FRAG_CHARGE_MODEL.md](docs/FRAG_CHARGE_MODEL.md)
- **`charge_groups` `"rest": "per_fragment"`** (2026-10-25): Gruppen je Instanz eingefroren, geänderte Fragmentierung in der MD wird nicht erkannt
  (nur Codelesen; in keinem Lauf aufgetreten, Kontaktpaar-MD kam nicht unter 1,9 A, 2026-10-25); Fragmente des Skripts aus Kovalenzradien, nicht aus der GFN-FF-Topologie; periodisch, GPU, equilibrierte MD offen.
  Validierung nur PDMAEMA-Einheit/Dimer in Wasserclustern (n=16/8): Kraefte nicht signifikant besser, Relativenergien besser. [docs/POLYMERBUILD_CHARGE.md](docs/POLYMERBUILD_CHARGE.md)
- **100-ps-Probelauf (AB)5 im Wassertropfen** (2026-10-25, n=1 je T, 303/338 K): ausgewertet, offen: Kette wandert in beiden Läufen zur Tropfenoberfläche
  (COM-Versatz 1,1-1,4 -> 3,2-3,5 A, 35 A^2 unbedeckt in H2), 338 K Epot-Drift -1,25e-3 Eh/ps, Rg nicht stationär (tau 5-15 ps, 3-15 unabhängige Werte);
  (`-md.seed` wirkte in diesen Läufen nicht, seit 2026-10-30 behoben.) Läufe unter `~/curcuma_runs/probe100/`. [docs/PDMAEMA_PROBE_100PS_2026-10.md](docs/PDMAEMA_PROBE_100PS_2026-10.md)
- **`-trajprops hb_criterion energy`** baut GFN-FF ohne `charge_groups`/`cn_zero_guard` (`countHydrogenBondsByEnergy`), also nicht das
  Ladungsmodell des Laufs. [docs/PDMAEMA_PROBE_100PS_2026-10.md](docs/PDMAEMA_PROBE_100PS_2026-10.md)
- **H...Cl-Bindungserkennung als Energiestufe** (2026-10-25, starrer Scan n=1): frische GFN-FF-Topologie gibt +34 kcal/mol bei 1,7->1,6 A (ohne Gruppen),
  +50 bei 1,8->1,7 A mit Gruppen (Pass-2-Radien mit q(Cl) = -1), dazu -21 bei 1,2 A (N-Cl); ORCA/GFN2 glatt. In MD nicht erreicht; `auto` baut dort die
  Topologie ohne Bindungsterme neu, Gruppen bleiben ungeprueft (Codelesen). Entscheidung offen. [docs/POLYMERBUILD_CHARGE.md](docs/POLYMERBUILD_CHARGE.md)
- **revgfnff mit Zelle, offene Teile (11a5b765, 🤖/⚙️, 2026-11-10)**: `topology_mode react` und `rev_charge_model sqe` mit Zelle werden abgelehnt (Virial je Ecke und Übergangsterm fehlen; die Ewald-EEQ kennt das Split-Charge-System nicht); GFN-FF lehnt Zellen unter etwa 42,5 Bohr ab (feste HB-/Repulsions-/XB-Radien), `revgfnff_pbc` testet daher 64 H2O bei 0,15 g/cm3 und eine Zundel-Box; Flüssigdichte nur durch einen FD-Gradient an drei Atomen der 432-H2O-Box belegt (Rest 1e-5 Eh/A wie bei gfnff, #21). NVE-Drift siehe den Eintrag zur Flüssigkeit (Kandidatenlisten, #21; der frühere Vergleich bei 0,15 g/cm3 ist überholt).
- **revgfnff-Validierungsmatrix neu setzen (811d3156, 🤖/⚙️, 2026-11-10, n = 1 je Struktur)**: geladene NCI 41,96 gegen Ziel <= 38,9 schon ohne `hb_coop_term` (gfnff 38,86); die NCI-Baseline 7,76 stammt aus einer älteren WATER27-Rechnung (gfnff-MAD 58,58, heute 21,37, vermutlich `frag_charge_model`-Standard seit September), heutige Zahlen NCI 5,81 (rev) / 3,91 (gfnff). revgfnff ist ohne Term bei HAL59 (7,6 gegen 4,0), WATER27 (31,8 gegen 21,4) und BUT14DIOL (1,64 gegen 1,15) schlechter als gfnff. Messskripte nur im Vault: `_artefacts/2026-11-10_hb-kooperativitaet-wasser/guard/`.
- **hb_coop_term, offene Teile (811d3156)**: Zweikörperfehler der Wasserbrücke (O...O-Kurve 0,7-0,8 kcal/mol zu tief bei 2,8-3,0 A, Donor-Knick, Akzeptor-Klappwinkel) als Ursache der Restdichte und der Überbindung thermischer Cluster (Median -2,72 -> -5,63 kcal/mol, n = 94); Exponent p der Stärkegewichtung an SCONF gewählt (in der Stichprobe); Nicht-Wasser-Validierung, GPU, Ionen offen.
- **revgfnff in einer Flüssigkeit (🤖/⚙️, 2026-11-11, n = 3 je Gruppe, 432 H2O)**: läuft (Standardtabelle mg3, Relaxation `-opt.optimizer lbfgspp -max_iterations 500` mit Zelle, dann NPT 20 + 20 ps): Dichte 1,067 +- 0,003 ohne, 1,078 +- 0,014 mit hb_coop_term (gfnff + Term 1,007, Exp. 0,997), Minimum 3,38 A, Koordination 5,35, Δ_vapH 10,8 mit Term; K7 in 6 von 6 verfehlt. Die Mehrdichte (+7-8 %) ist mit den zu kurzen O-H-Bindungen (#24) plausibel, nicht getestet (v3-Läufe auf `feature/rev-ho-well-row`). Der anfängliche Druck der gfnff-Box (-108 135 bar) ist echt (FD bestätigt), keine Virialfehler. NVE-Drift: revgfnff -8,3e-4 Eh/ps bei dt 0,5 fs (linear, halbiert sich mit dt/2), mit `-hb_update_force_every 1 -hb_min_pair_energy_eh 0` -3,7e-5 Eh/ps (Faktor 22, n = 1): dieselbe Ursache wie bei gfnff (Kandidatenlisten, #21), kein revgfnff-eigener Defekt; der frühere Vergleich "50-fach gfnff" stammte von Boxen mit 0,15 g/cm3 und gilt bei Flüssigdichte nicht (gfnff -6,9e-4 Eh/ps, #21).
- **MD-Neustart mit Zelle und Barostat (gfnff und revgfnff, 2026-11-11, n = 1 Box je Methode)**: `-restart_file <...>/start.final.json` stellt Positionen, Geschwindigkeiten und Zelle wieder her; die fortgesetzte Trajektorie stimmt nach 100 fs mit dem durchgehenden Lauf überein (Epot gfnff 5e-6 Eh, revgfnff 1,2e-4 Eh, V 0,001 %), nicht bitgleich (Positionen in der Datei auf 6 Stellen). Zwei Eigenheiten: die erste gedruckte Zeile des neuen Abschnitts zeigt Epot/Ekin des Ausgangszustands (Anzeige), und `MaxTime` aus der Datei überstimmt `-max_time` (der Lauf endet sofort, wenn die Datei 100 fs trägt; bekannt, WP-PERIODIC-NONBONDED). Zusätzlich nennt der Hilfetext von `barostat` nur "method gfnff", obwohl `revgfnff` mit Zelle ihn nutzt (Berendsen und C-rescale je 200 Schritte, n = 1).
- **`-opt` mit periodischer Zelle (2026-11-11, n = 1 Box)**: (a) `-opt.optimizer lbfgs` bricht bei revgfnff mit Zelle nach 0 Iterationen ab (`lbfgspp` und `auto` laufen); (b) die Ausgabedatei von `-opt` trägt die `unitcell`-Zeile nicht, eine Folgerechnung läuft ohne Warnung unperiodisch weiter. Beides unbehoben.
- **revgfnff: Monomerverformung thermischer Cluster (Agent, n = 98, nicht von mir nachgerechnet)**: E1 gegen r2SCAN-3c im Mittel +8,96 kcal/mol je Cluster, gfnff -1,83; größter revgfnff-Fehler auf thermischen Wassergeometrien. Zu klären vor weiteren Wasserarbeiten (Brunnenform `mg3`, Äquilibriumverschiebung 0,0212 A, Winkelterm?).
- **hb_twobody (Experiment, nicht in revgfnff, 9e7c78ec auf `feature/hb-twobody-term`, 🤖/⚙️)**: Zweikörperkorrektur der Wasserbrücke, Standard aus; keine der zwei Formen erfüllt Dimere, thermische Cluster, Matrix und Flüssigkeit zugleich (Form B Dichte 0,915 +- 0,002, n = 3). Lehren: Fit an Paaren in Clustern braucht Orientierungen ohne Brücke; die Mittelbereichs-Unterbindung gehört eher in die Elektrostatik. [docs/REV_GFNFF_HB_TWOBODY.md] liegt nur auf dem Branch.
- **FD-Virial in einer netto geladenen Zelle (gfnff und revgfnff, vorbestehend)**: H3O+ in der Box, isotropes FD verfehlt das analytische Virial um 0,019 Eh; Ursache nicht untersucht (Verdacht: neutralisierender Hintergrund der Ewald-Summe, unbelegt). Betrifft Ionen in Lösung unter NPT.

## 2. Leistung

- **revgfnff auf der GPU, Stufen M2-M4** (2026-11-15, [docs/REV_GFNFF_GPU.md](docs/REV_GFNFF_GPU.md) Abschnitt 2): M1 (Hybrid) besteht die Paritaet, bringt aber nur 1,6x bei 1296 Atomen (n = 3) und ist unter ~300 Atomen langsamer als die CPU, weil E_over (8-9 ms seriell), die Host-Partition (2,8 ms) und die Host-HB-Erkennung (1,8 ms) auf dem Host bleiben.
  Offen: M2 E_over-Kernels (bo-Summe, Softplus, Paargradient) auf dem Device, M3 Blend-Variante von `k_repulsion` samt 1,3-/Kationenausschluss im Device-Listenbau, M4 hbcoop/hbq; E_over laeuft seit 2026-11-15 auf dem Thread-Pool (1,3 ms statt 8 ms bei 8 Threads, Abschnitt 5), M2 spart daher hoechstens noch 1,3-1,7 ms. ROCm/Vulkan, Zelle, react, sqe: gezaehlter Rueckfall.

- **Delta-ML-Labels auf der GPU lohnen nicht** (2026-10-27, n=2 Wiederholungen, peo8 + 90-Atom-Wirt, [docs/DELTA_ML_LABEL_GPU_2026-10.md](docs/DELTA_ML_LABEL_GPU_2026-10.md)): beste GPU 0,06x / 0,25x der besten CPU, kein `label_gpu`.
  Offen (Entscheidung): `-activelearn -gpu cuda` schickt die Labels heute schon auf die GPU (`LabelThread` übernimmt den globalen `gpu`-Schlüssel), 4-16x langsamer; Labels bei `-gpu` auf die CPU festlegen?

- **CUDA/ROCm-Parität: ROCm-Seite** (2026-10-24, [docs/GPU_PARITY_CUDA_ROCM.md](docs/GPU_PARITY_CUDA_ROCM.md), Abschnitt A): auf ROCm fehlen residente SCF-Schleife, Geräte-Potential, Multipol on-the-fly, Solvation, Besetzungen/Broyden/Pseudodiagonalisierung, D3/D4 nach dem SCF, Gradientenschwanz; GFN-FF: Geräte-Schur, Mehr-GPU-Split, Geräte-Abstoßungsliste, tabelliertes dc6dcn, Fixed-Point.
- **CUDA/ROCm-Parität: CUDA-Seite** (Stand 2026-10-25, [docs/GPU_PARITY_CUDA_ROCM.md](docs/GPU_PARITY_CUDA_ROCM.md), Abschnitt B): erledigt 1, 10, 12 (Faktor-Probe, Stream-Reihenfolge, Fixkomma-Flag); gemessen und nicht portiert 2, 3, 4, 5, 6, 7, 8; offen nur 9 ((entschieden 2026-10-26: `-gpu auto` entfernt)) und 5 bei Einzelkarten ueber 5000 Atomen.
- **Erschoepfte SCF meldet 151 statt 150 Iterationen** (Zaehlung der Host-Schleife, nicht untersucht). Der D4-Gewichtsfallback auf CUDA ist seit 2026-10-25 erledigt (`k_d4_build_refw`, AIChangelog).
- **ROCm: rocSOLVER liefert bei mehreren Prozessen auf einer GPU sporadisch falsche Ergebnisse** (2026-10-17, [docs/ROCM_GFN_POTENTIAL_2026-10-14.md](docs/ROCM_GFN_POTENTIAL_2026-10-14.md), Reproduzierer `scripts/rocsolver_concurrency_check.cpp`): `potrf` 6 und `sygvd` 8 von je 12000 Aufrufen bei 4 Prozessen, 0 bei einem. Offen: Meldung an AMD, anderer Treiber/ROCm-Stand, Wirkung im `sygvd`-Standardpfad, Messung des Caches mit Probe gegen den Standardpfad, CUDA-Gegenprobe.
- **GFN1/GFN2 auf ROCm** (Stand 2026-10-15, [docs/ROCM_GFN_POTENTIAL_2026-10-14.md](docs/ROCM_GFN_POTENTIAL_2026-10-14.md)): erledigt sind Dichte-GEMM über ncol, gecachter Cholesky-Faktor, syrk (Opt-in) und explizites L^-1 (Opt-in seit 2026-10-17, vorher Default; peo201-chain 14.18 -> 12.85 s, n=3) mit einmaligem Fallback-Hinweis; Multipol-Potential/-Energie auf dem Gerät als Opt-in `-xtb.rocm_device_multipole` (2026-10-17, peo201-chain 14.92 -> 14.38 s, n=3).
  Offen: Host-Threads auf ROCm Default 1 (CUDA 8); Entscheidung, ob `-xtb.rocm_device_multipole` Default wird (Opt/MD, Solvens, Fallback nicht gelaufen); restliche Host-Lücke pro Iteration; D4-ATM 1.2 s; späterer FP64-Wechsel (-19 %, n=1); Pseudo-Diagonalisierung wie CUDA.
  CUDA-`w_from_goo` (`xtb_gpu_context.cu`) nimmt noch geschlossene Schale an; CUDA/Vulkan mit der Open-Shell-Gradientenkorrektur nicht gelaufen.
- **Host-Rechnung im GPU-Lauf, Rest** (Stand 17. Okt. 2026, zweite Runde): auf der Karte sind D4/ATM, D3, Multipol-Matrizen, Abstoßung, Gradient-Schwanz, Gradient-Potentiale, D4-CN, Hamilton-CN; S/H0/L/gamma werden nur auf Anforderung auf den Host kopiert (Tabelle in docs/GPU_TUNING.md). Offen: ROCm/Vulkan unberührt; Verbosity-3-Stelle (GFN1, 9,5 s, nicht gefunden); PR18 (MOR41) GFN2-Gradient springt selten um 4e-7 (GPU-Nichtreproduzierbarkeit, auch Host-gegen-Host). Mit `-threads 1` gleich schnell wie `-threads 16`: nichts davon skaliert.
- **GFN2 auf der GPU, Eigenlöser = 73 % des Laufs** (polymer_2x, 1x A4500). Offen:
  (a) erledigt 15. Okt. 2026: `-scf_pseudo_diag` ist Standard (Betreiberentscheidung); polymer_2x 4x A4500 113,6 -> 90,0 s;
  (b) `-scf_pseudo_diag_fp64` auf einer GPU mit vollem FP64 (H200) messen;
  (c) CPU-Pfad `-scf_pseudo_diag_cpu` erledigt 15. Okt. 2026 (opt-in, EXPERIMENTAL): polymer GFN2 -9 %, GFN1 -19 %, [docs/GFN2_GPU_COST_PLAN.md](docs/GFN2_GPU_COST_PLAN.md); offen: Default-Entscheidung, MOR41/GMTKN55-Lauf, FP32-GEMMs für die FP32-Phase;
  (d) Pseudo-Schritt auf mehrere GPUs verteilen: nach Messung verworfen (Schritt 2,3 s von 3,4 s je Iteration, geschätzter Gewinn 5 s von 90),
  (d) Teilspektrum: der residente Loop übergibt `n_eig = 0`, Grund unbekannt, schließt sich derzeit mit der verteilten FP64-Lösung aus;
  (e) Schwellen `gpu_eigensolver_min_nao` (4000) und `gpu_density_min_nao` nachmessen;
  (f) `purify`/`lobpcg` gibt es nur auf der CPU, auf der GPU ist es der einzige Hebel, der die Skalierung ändert;
  (g) Setup ist profiliert (~13 s, nsys, GFN2_GPU_COST_PLAN.md 0.3); Integrale/Setup nur bei Bedarf weiter.
  **`scf_fp32_stall_patience` nicht ändern**, bis die Fixpunktfrage (Schritt 1 weicht um 2,7e-6 Eh ab) geklärt ist.
  Zahlen und Begründungen: Archiv, Abschnitt "GPU-SCF GFN1/GFN2"; [docs/GFN2_GPU_COST_PLAN.md](docs/GFN2_GPU_COST_PLAN.md).
- **GPU-Gradient GFN1/GFN2**: Punkte 1 bis 6 umgesetzt; offen: der H0-Paar-Kernel (454 ms) ist einzelkartig, und `densityPatternDistributed`
  kopiert die C-Spaltenscheiben bei jedem Aufruf neu. [docs/SQM_PERFORMANCE.md](docs/SQM_PERFORMANCE.md).
- **GFN-FF-MD, EEQ-Löser** (polymer_2x): offen sind ein matrixfreier Matvec nur für Systeme > 20000 Atome sowie localinv mit offener Schale, `eeq_distance_cutoff` > 0 und MD über 2 ps
- **`localinv` bei 32 Threads (SMT) langsamer als bei 16** (2026-10-13, polymer_2x 80 auf 176 ms, urea400 34 auf 106 ms, n=3; M-Aufbau ist es nicht); Ursache offen. Messung: Vault-Labor `curcuma EEQ-Solver Benchmark`.
  (messen). Erledigtes (lokale Inverse, symmetrisches Matvec, Fernfeld-Kurzschluss CPU/CUDA) steht in `AIChangelog.md` und [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md);
  Journal: Vault-Laborjournal "curcuma EEQ-Solver Benchmark".
- **ROCm rechnet Host-`D4DC6DCNPairs` ohne Leser**: mit `gpu_disp_pairs_on_device true` (CUDA-Standard) entfällt die Host-Liste (polymer_2x, Spitzen-RSS 3,68 GB statt 3,91 GB mit `false`, je 1 Lauf, 17. Okt. 2026); ROCm hat den Schalter aus, HIP liest `m_disp_idx_*_host` und füllt `m_h_dc6dcn_*` noch (nicht kompilierbar hier).
- **GPU-GFN-FF-MD, Schrittzerlegung polymer_2x** (Stand 21,7 ms je Schritt, vorher 38,4; erledigt: `AIChangelog.md`, [docs/GFNFF-PERFORMANCE-ROADMAP.md](docs/GFNFF-PERFORMANCE-ROADMAP.md)):
  offen: CG-Iterationen unter Last (K5); Host-Neubau überlappt nicht mit Gerätearbeit (Stand 16. Okt. 2026, 296 Schritte, 20,0 ms/Schritt: HB/XB 2,2 ms/Schritt (31 Refreshs à 25 ms: Erkennung 14,5, Upload 5,1, Bond-HB-Neuaufbau 3; die HB-Liste ändert sich bei jedem Refresh, 49,6k -> 50,4k Paare, Überspringen bei unveränderter Liste greift nicht; Erkennung skaliert schlecht mit Threads, 4/8/16/32: 24,5/21,5/12,8/10,5 ms; `hb_update_force_every` 10 -> 20 spart 1,1 ms/Schritt, ändert aber die Trajektorie, |dE_total| bis 6e-4 über 300 Schritte, n=1; Entscheidung offen; NVE-Messung D1 (2026-11-03): 420 H2O in L = 44 Bohr, 1260 Atome, dt 0,5 fs: Verlust -6,4e-4 Eh/ps mit 10, -2,9e-5 mit 1, n=1, docs/WP-PERIODIC-NONBONDED.md D1), CN-Liste K1 1,0, Repulsion-Geräteneubau 0,9, D4 0,7; Repulsion lief vorher auf dem Host, 3,3 ms/Schritt). ROCm-Rückstand: siehe unten. Journal: Labor/curcuma EEQ-Solver Benchmark.
- **CUDA GFN-FF MD, Schrittpausen urea400-water1000** (Stand 2026-10-14, [docs/GPU_STEP_PAUSES_2026-10-14.md](docs/GPU_STEP_PAUSES_2026-10-14.md)): offen: ROCm-Spiegel der D4-Setup-Reihenfolge (`gfnff_rocm.hip`); D4-Sortierung und HB-Erkennung sind auf ROCm gespiegelt, beide Schalter dort Standard;
  geladene Mehrfragmentsysteme laufen auf der CPU (15-fach langsamer je MD-Schritt bei 2910 Atomen), Ladungsmodell: Vault "curcuma Ladungsträger-Heuristik", Abschnitt GPU-Aspekte. Journal: Labor/curcuma GPU-Backends.
- **ROCm-GFN-FF, Rückstand** (Hardware nötig, groß; Stand 2026-10-17, Codelesung): Geräte-ppcg, localinv, K1 (CN-Paarliste mit Verlet-Skin), Fernfeld und gestaffelter Repulsions-Upload sind vorhanden, K3 ist ein No-op; fehlen: K2 nur teilweise, Geräte-Schur für Mehrfragmentsysteme (dichter Cholesky-Pfad rechnet die Schur auf dem Host), ALPB-Solvatation und PBC auf dem Gerät (Solvens: CPU-Fallback seit 2026-10-17). [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md), Host-/Geräteaufteilung: [docs/ROCM_HOST_PARTS_2026-10-17.md](docs/ROCM_HOST_PARTS_2026-10-17.md).
- **GPU-Fernfeld und Toleranz angleichen**: (Fernfeld in `k_eeq_build_cols` steht seit Okt. 2026 drin, mit `rsqrt`); CUDA-Schwelle 6,0 auf 6,5 wie CPU (nicht bitgleich, mit Messung);
  GPU-ppcg auf relatives `eeq_ppcg_tol` statt absolutem `pcg_tolerance` (ändert Ergebnisse).
- **CPU-MD-Schritt polymer_2x** (Stand 212 ms bei 16 Threads, vorher 294; erledigt: `AIChangelog.md`, [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md)): offen Coulomb vektorisiert (~6 ms),
  `d4_gw` (E) (~10-15 ms); 1 Thread: `cn` +4,8 ms ungeklärt. Journal: Labor/curcuma EEQ-Solver Benchmark, Abschnitt "CPU-MD-Schritt polymer_2x zerlegt".
- **EEQ-Löser im CPU-MD** (Stand 164 ms je Schritt bei 16 Threads, vorher 240; erledigt: `AIChangelog.md`, [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md)): offen beide Energieformen des Plausibilitätstests
  in einem Durchlauf (gemm statt 2 dgemv, 13 ms, Rundung nicht gesichert); Matrix wird jeden Schritt neu gebaut (48 ms). Nicht exakt: eps-Wiederverwendung der Matrix, Extrapolation, lockerere Toleranz.
- **GFN-FF CPU `d4_gw`** (Stand 34 ms je Schritt bei 16 Threads, vorher 103; erledigt: `AIChangelog.md`, [docs/GFNFF-PERFORMANCE-ROADMAP.md](docs/GFNFF-PERFORMANCE-ROADMAP.md)):
  offen (D) C6 und dc6 in einem Durchlauf, (E) C6 erst in `calcD4Dispersion`. Nicht exakt: Paare bei kleiner CN-Änderung auslassen (#32).
- **Genauigkeitsprofile `-accuracy loose|normal|high` (geplant, nicht begonnen, Betreiber 2026-10-10: jetzt nicht umsetzen)**: der Parameter `accuracy` (`gfnff.h`, Modul `gfnff`) wird nur
  durchgereicht, nichts liest ihn. Plan: eine zentrale Auflösung wie bei der Solver-Wahl, `normal` = heutiges Referenzverhalten bitgleich, Einzelschalter überschreiben; zuerst ein Scan der Schalter
  (`eeq_ppcg_tol`, `cn_`/`hb_accuracy`, `eeq_distance_cutoff`, `coulomb_r_cut`, `dispersion_cutoff_bohr`) mit Fehler in E, F, NVE-Drift und Zeit, dann Fehlerbudget je Stufe; Abschneidegrenzen nur mit glatter Auslaufzone und konsistenter EEQ-Matrix. Offen: Stufennamen, Budget, `gfnff` oder `revgfnff`.
- **GFN-FF Static-Mode-Initiative** (Mai 2026): die PARAMs `static_charges`/`static_cn` (WP-S1) sind im Code (`gfnff.h:323`), und der
  Changelog nennt WP-S1 bis S3 als umgesetzt. WP-S4 (Validierungssuite, 32-Konfigurationen-Matrix) nicht geprüft.
  [docs/GFNFF_STATIC_WP4_VALIDATION_SUITE.md](docs/GFNFF_STATIC_WP4_VALIDATION_SUITE.md).
- **Speicher für Systeme > 1000 Atome** (Molecule-Datenstruktur, Distanzmatrix-Cache): geplant, nicht begonnen.
- **SCF-Vorkonditionierer `-scf_precond frag`** (Okt 2026, [docs/SCF_PRECOND.md](docs/SCF_PRECOND.md)), nicht umgesetzt: Ionen und geladene
  Fragmente (nur Skalarschritt), offene Schalen, GFN1 auf der GPU; GPU siehe unten.
- **`-scf_precond` `auto`-Modus** (2026-10-12): Aufbau von M lohnt sich nur bei wiederholter SCF (Census: Einzelpunkt eines Moleküls 1,25x bis 22x langsamer; Break-even etwa 2 SCFs unter 10 Atomen, 8 bei 10-30, 62 bei 30-100). Regel (wiederholte SCF in MD/Opt/Hessian, Fragmente <= 30 Atome) und
  Volkszählung der Schalter-Standardfrage: [docs/SCF_PRECOND.md](docs/SCF_PRECOND.md), Abschnitt Census.
- **`-scf_precond frag`, ungemessen**: Systeme > 600 Atome (CPU) bzw. > 1499 (GPU); M-Erneuerung in langer MD (> 500 fs, `-scf_precond_rebuild_rms`);
  Hessian mit der eingebauten Funktion (jedes Objekt ausgelenkter Geometrien baut sein eigenes M; gemessen nur der Prototyp bis 197 Atome); Fragmente über
  `-scf_precond_max_fragment_atoms` (Standard 100; Gewinn nur bis ~30 Atomen gemessen); Elemente außer H, C, N, O; Solvatation.
- **`-scf_precond_segment_atoms` (RAS), offen** (2026-10-12): gemessen PEO (58, 212, 1410 Atome), Polystyrol 325 und ein Peptid 309 Atome (n=1, 12->5, 15->6/7 Iterationen);
  gemessen auch MD 200 fs und Hessian (M von den Hessian-Workern geteilt); offen: GPU-Hessian baut M weiterhin je Worker, lange MD (> 200 fs), ladungsgetrennte Systeme, Proteine mit Resten als Einheit. [docs/SCF_PRECOND.md](docs/SCF_PRECOND.md)
- **GFN2-MD: Etot springt in den ersten 3 Schritten um 4 bis 6 mEh** (2026-10-12, Peptid/Polystyrol 309/325 Atome, NVE, 1 fs, mit und ohne `scf_precond`); Ursache offen, 200 fs belegen keine Langzeitstabilitaet (Zeitschritt, `-scf_threshold`, laengerer Lauf pruefen).
- **`-scf_precond_jacobian response`** (2026-10-12): GFN2 und GFN1 (CPU), geschlossenschalig, gemessen n=1 an PEO/Polystyrol/Peptid; offen: Standard auf `response` umstellen?, occ-occ/virt-virt-Paare auslassen
  (etwa halbe GEMM-Kosten), analytische Potentialableitung statt Differenzen, weitere Nutzer von J (Hessian, Analyse). [docs/SCF_PRECOND.md](docs/SCF_PRECOND.md)
- **`-scf_precond frag` auf der GPU, offen** (2026-10-11): umgesetzt nur für die vollresidente CUDA-Schleife ([docs/SCF_PRECOND.md](docs/SCF_PRECOND.md), Abschnitt GPU). Mit Warnung ignoriert: ROCm, Vulkan, hostgetriebene CUDA-Schleife
  (Mischer auf dem Host, der CPU-Hook wäre dort direkt nutzbar), Mehr-GPU-SCF-Aufteilung (Eigenlöser/Dichte; ungetestet, nur ein Gerät hier).
  Ohne Wächter divergiert der unrelaxierte 599-Atom-Cluster mit Mischpräzision (151 Iterationen, harter Fehler, n=3).

## 3. Tests und Validierung

- **rev-gfnff NVE (`cli_simplemd_18`, 2026-10-17)**: im aufgelösten Bereich (dt ≤ 0,03 fs, 7000-8000 K) bleibt eine dt-unabhängige Drift von ~1e-4 Eh/ps (~3e-7 Eh je Rebuild, n=6-8), nicht erklärt;
  bei 0,25 fs (`rev_dt_cap`) heizt das H2-Bad bei 7000 K bis zur Dissoziation (2,7e-2 Eh/ps, n=6). `cli_simplemd_20`: der Default-Arm verletzt 150 kJ/mol in 2/12 Temperatur-Replikaten, T = 2000 K besteht.
- **`gfnff_d4_fused_c6` hängt an den Build-Flags** (2026-11-01, gemessen): der Test verlangt
  Bitgleichheit von fused- und stored-D4-Pfad; mit `-DUSE_AVX512/AVX2/BLAS=ON` weichen die
  Gradienten ab, aus demselben Quellbaum ohne die drei sind sie gleich (Details Archiv #45).

- **xtb-Referenzenergien der Teststruktur-Bibliothek** (2026-10-11, `test_cases/reference_data/xtb_library_energies.json`): 66 Strukturen GFN-FF, 64 GFN2 gerechnet (peo201-chain 1410 Atome GFN2: +1,6e-3 Eh, mit `d4_atm_cutoff 40.0` +2,6e-5). GFN-FF: 57 <= 1e-6 Eh, 8 > 1e-4 (hydronium-water2 -0,169 Eh Standard `ensemble` gegen xtb Referenzregel;
  jl22-bgal/macrocycle-bgal 173/231 Atome +0,25 bis +0,80 kcal/mol, nicht erklärt: `storsion_reference_loop_bug` ändert nichts, Term-Vergleich und pprcht/gfnff als dritte Meinung stehen aus). GFN2: max 5,2e-5 Eh, mit `-xtb.d4_atm_cutoff 40.0` auf macrocycle-bgal 5e-5 -> -2e-7 Eh. Offen: ctest gegen die Datei (Toleranzen), 4 Strukturen > 3000 Atome ohne xtb-GFN-FF (xtb wird bei 6200 und 7320 Atomen am 48-GB-Deckel getötet; curcuma 5 s), na2cl2 GFN2 xtb unkonvergiert.

- `cli_simplemd_08/09` (Essigsäuredimer, CSVR, dt 1 fs) gegen das gemergte Binary mit der MD-Uhr-Korrektur (`ef462fcf`) erneut laufen lassen (Known Issue #32).
- `test_cg_potentials` ist seit 2026-10-01 als ctest `cg_potentials` registriert (besteht); der CG-Beispielaufruf mit VTF-Eingabe endet mit "Failed to initialize ForceField
  engine" (`docs/archive/CG.md`, geprüft 2026-10-01).
- **Zwei ctests scheitern reproduzierbar** (am 2026-10-01 auf `master` und auf `fix/remove-dead-code` gleich, `confscan_dtemplate` 3 von 3 Läufen auf `master`): `xtb_cpscf` (Gate (C), Antwort Mulliken gegen EEQ: H2 8.2e-5 gegen 1e-6, H2O und HCN je über 1.5e-4), `test_orca_interface` ("O2 triplet mult=3" in `methodToOrcaKeyword`), `confscan_dtemplate` (bis 2026-10-09 erwartet 17/2/1/305, tatsächlich 14/5/1/237 unabhängig von `CurcumaThreads` 1/4/24; die Zähler sind jetzt die aktuellen des Binaries und gleich denen von `confscan_free`/`confscan_subspace`; ob `dtemplate` tatsächlich wie `subspace` rechnet oder die alten Werte vor 2026-08 anders zustande kamen, ist nicht geklärt). Die Einordnung "flaky" für `confscan_dtemplate` in älteren Notizen trifft nicht zu.
- **Voller ctest 2026-10-11** (Paket 4, CPU-only ohne `-march=native` und CUDA-Build, je 9 rot, `confscan_dtemplate` grün): `test_orca_interface` scheitert auch bei "O2 quartet mult=5" (nicht nur Triplett); `cli_errors_01` bis `_06` und `parameter_io_tests` codieren `${PROJECT_ROOT}/release/curcuma` fest (grün mit umgebogenem Pfad, ohne `release/` rot);
  Warnung `-Wdelete-non-virtual-dtor` auf `delete md` in `src/main.cpp` (`SimpleMD`, virtuelle Funktionen, Destruktor nicht virtuell: `simplemd.h:813`); nicht gebaut: MinGW, ROCm (Compiler fehlen).
- **Strukturbibliothek** (`test_cases/structures/`, Phasen 0 bis 4 erledigt): 69 Strukturen, alle Tests und Skripte lesen sie; 65 % der Herkunftsangaben sind `unknown`
  (Altbestand, nur abgeleitet). Offen: Phase 4 (getrackte `.out`-Dateien als Beleg,
  115 untracked Laufausgaben in `test_cases/` entfernen, Berichte in `test_cases/cli/` ins Archiv), case.json je Test. Das Optimierungslevel der `unknown`-Strukturen
  kann nur der Betreiber nachtragen (`python3 scripts/structlib.py report --list-unknown`).
- Wissenschaftliche Validierung der CLI-Tests ausbauen (RMSD-Toleranzen, Energiekonvergenz); Muster für absichtlich fehlschlagende
  Tests (`03_invalid_method` in `curcumaopt`, `rmsd`, `confscan`); Performance-Benchmarks für Regressionserkennung.
- **Testfall-Audit (2026-10-09)**: Drei CLI-Tests bleiben deaktiviert: `cli_curcumaopt_02` (ruft trotz Namens `-method uff` auf, doppelt `01`), `cli_sqm_10`
  (erwartet Log-Marker, die `-opt` nicht schreibt; Konvergenz an `input.opt.xyz` prüfen), `cli_sqm_11` (braucht TBLite). `cli_sqm_04` bis `07` sind wieder aktiv (Toleranz 1e-5,
  `OH` als Radikal ohne `-spin` mit 2e-3, Abweichung 8,2e-4 Eh zur geschlossenschaligen TBLite-Referenz). `simplemd` (16 von 17 Tests) und `curcumaopt` (7 von 7) prüfen nur Exit-Code,
  Dateien oder Zeichenketten, keine Zahlen (Energieerhaltung, Temperatur, Drift).
- **CG-Testbeispiel und `mc_cg_chain`** (2026-10-09): `test_cases/cg/` (`cg_params.json`, `simple_beads.vtf`; die `.vtf` ist als `cg-spheres2` in der Strukturbibliothek, die Parameterdatei nicht) ist untracked und soll als ctest eingebunden werden. `test_cases/mc_cg_chain/` (README, Casino- und Kraftfeld-Konfiguration, 100-Perlen-Kette als VTF, Laufskript; ebenfalls untracked) muss aufgearbeitet werden: Struktur in die Bibliothek, Lauf als Test.
- **Trisaccharid als optimierte Struktur** (2026-10-09): `trisaccharide-c18h32o16` (xtb 6.6.0, Methode unvermerkt) soll durch `.gfn2-opt` ersetzt werden (und `.gfnff-opt` für GFN-FF). Blockiert: TBLite-Referenzen `sqm_reference/reference_data/triose_gfn{1,2}.ref.json` und die GFN-FF-Terme `reference_data/triose.ref.json` gelten für die alte Geometrie und müssen dort neu erzeugt werden (`USE_TBLITE` im `release/`-Build aus); danach `triose=` in `test_cases/CMakeLists.txt` (Zeilen 18, 27) umstellen. GFN-FF-Minimum liegt 1,0 Å (RMSD) von der xtb-Geometrie, Ursache offen.
- ConfScan: Accept/Reject-Meldungen bei Standard-Verbosity nicht sichtbar (Eintrag von 2025, nicht erneut geprüft).

- **Fehlschlagende ctest-Einträge nach dem Merge von origin/master** (14. Okt. 2026, 11 von 353, Ursachen und Belege in [docs/BROKEN_TESTS_2026-10-14.md](docs/BROKEN_TESTS_2026-10-14.md)): confscan 01-07 und der Thread-Override des Loggers (`set_verbosity` ist neben `set_thread_verbosity` wirkungslos, ca. 600 Aufrufe); `cli_analysis_02` (Info-Zeile, Test ohne `-verbosity 2`); `cli_simplemd_14` (keine REACT-Zeile, Ursache offen); `cli_sqm_12` (behoben 2026-10-26: Test umgeschrieben); `xtb_cpscf` (Toleranzen).

## 4. Betreiber-Prüfung offen (🤖/⚙️, nur Sie vergeben ✅)

- CODATA-2018-Einheiten (`191cebe3`; Rest 0,0036 kcal/mol gegen pprcht auf polymer_2x nicht verfolgt), Known Issue #35.
- `eeq_refactor_eps_bohr` Voreinstellung 0 (Faktor-Cache aus) und `nonbonded_skin_bohr` 2,0; Ladungsplatzierung `ensemble` (#31);
  Stillstandserkennung `-opt.stall_steps` 20; `-scf_guess fragments`; `-scf_precond frag` (Okt 2026, opt-in).

## 5. Funktionen und Refactoring (niedrige Priorität)

- **CG Phase 6**: winkelabhängige Ellipsoid-Energie (`calculateEffectiveDistance`, `calculateCGPairEnergy`, Rotationszüge in Casino). Phase 1 bis 5 sind umgesetzt.
- SimpleMD: Physik des Wandpotentials prüfen; RMSD-Strategy-Pattern Phase 3; erweiterte ConfSearch-Algorithmen; bessere Trajektorienanalyse;
  ConfSearch mit GPU und mehreren Threads (nur noch relevant, solange der GPU-Geräte-Pool inaktiv ist, Korrektur 2026-09-28).
- **Trajektorienanalyse zusammenführen** (optional): Phasen 1 bis 3 sind laut `docs/ANALYSIS_CONSOLIDATION_PLAN.md` fertig; offen sind das Umstellen von `trajectoryanalysis.cpp` und `rmsdtraj.cpp` auf die gemeinsame Ausgabe/Statistik und das Aufräumen der Geometriebefehle. Stand des Plans: Dezember 2025, nicht geprüft.
- **Molecule-Refactoring** (Phasen 3 bis 6; die zehn `setXYZComment_N`-Funktionen der Phase 2 gibt es im Code nicht mehr, `src/core/xyz_comment_parser.*` existiert; Stand der übrigen Phasen nicht geprüft): granulare Caches, O(1)-Fragmentzugriff, `ElementType`-Enum,
  SOA/AOS. Plan: `src/core/REFACTORING_ROADMAP.md`, Formate: `src/core/XYZ_COMMENT_FORMATS.md`.
- **Native QM** (Stand November 2025, nicht geprüft): GFN2-Parametererweiterung, PM3-Elementumfang (F u. a.), Validierungsmoleküle, Doku
  "Wann GFN2, GFN1 oder PM3". Der Elementumfang von PM3 im Code ist nicht verifiziert.
- **Build-System** (Stand November 2025, nicht geprüft): bedingte Kompilierung, fünf Build-Varianten, nur der Standardbuild war damals fehlerfrei.
  Seit 2026-09-30 baut `make` in `release/` wieder mit Exit 0; die übrigen Varianten vor einer Wiederaufnahme neu messen.

## 6. Entscheidungen und Fragen

Code-gebundene Entscheidungen, die bei Ihnen liegen. Fachliche Fragen und Projektstatus stehen im Vault und sind nur verlinkt.

- `-scf_precond_guard`: Vorgabe `g2:4:best` kostet auf dem unrelaxierten 599-Atom-Cluster bei 8 Threads 4 Iterationen gegen `none` (Kriterium war <= 3);
  über 5 Threadzahlen liegt frag (55-62) unter none (58-138). Varianten streuen 58-109, eine konvergiert nicht. Vorgabe behalten? [docs/SCF_PRECOND.md](docs/SCF_PRECOND.md)
- `gfnff_charge_groups`, Permutationspruefung `rest per_fragment` (Toleranz 1e-5): Wert haengt von der Kettengeometrie ab (5e-6, 5e-6, 1,18e-5 auf drei polymerbuild-Ketten, n=3); jetzt feste Bibliotheksgeometrie. Toleranz belassen?
- `eeq_ewald_dense_max_atoms` (1000) senken? Matrixfreies pcg ist bei 900 Atomen 7,2 statt 84 ms (300 Atome: 1,5 statt 16 ms), liefert aber nur `eeq_ewald_tol`-Genauigkeit statt exakt; die kleinen pbc-Tests laufen heute dicht (WP-Doku P1).
- `shouldUpdateHBXB()` korrigieren und damit von der Fortran-Referenz abweichen, oder als Referenzeigenschaft belassen?
- UFF-/QMDFF-Gradient reparieren (Stand: "erstmal nicht")?
- GPU-Bitgleichheit angehen (Sammel-Kernel statt `atomicAdd`) oder bei Ensemblevergleichen bleiben?
- Vault, fachliche Fragen: `Offene Fragen/` ("Valenzanteil im reaktiven GFN-FF", "Veraltete C6-Dispersion und Paarlisten in inaktiven Topologie-Ecken",
  "Lücke zwischen GFN2-xTB und Doppelhybrid-Methoden schließen", "RRHO-Näherung durch MD ... ersetzen", "Ladungsplatzierung bei geladenen Mehrfragment-Systemen in GFN-FF - was ist physikalisch besser", Known Issue #31).
- Vault, Projektstatus: `Projekte/curcuma rev-gfnff`, `curcuma GPU-Backends`, `curcuma MD-Stabilität großer Systeme`, `curcuma ConfSearch Weiterentwicklung`,
  `curcuma GFN-FF Transitionsmetalle (MOR41)`, `curcuma Reaktives GFN-FF (react-Topologie)`, `curcuma Konformerenfilter (reorder_paper)`.

## 7. Löschkandidaten

Am 2026-10-01 auf dem Branch `fix/remove-dead-code` entfernt: curcumaopt.cpp, `native_lbfgs_optimizer.*`, `optimisation/modern_optimizer_simple.*`, munkress_2.h,
vier ungenutzte `optimiser/*.h`, core/accuracy_profile.cpp (inkludierte einen nicht vorhandenen Header), `RMSDDriver::MolAlignLib()` und `Prepare*Template()`,
`D4Evaluator::launchGpuKernel()`, helpers/cli_test.cpp und gfnff_test.cpp, zwei untracked `.backup`-Dateien. Volle Testsuite danach: dieselben drei bekannten Ausfälle wie vorher.

Offen, Aufrufer vor dem Löschen erneut suchen:
- `src/capabilities/curcumaopt.h`: hält den PARAM-Block des Moduls `opt` (28 Parameter); die Klasse `CurcumaOpt` ist ohne Implementierung. Die Parameter müssen erst in ein anderes Header umziehen.
- `src/capabilities/rmsd/rmsd_costmatrix.*`, `rmsd_assignment.*` (`CostMatrixCalculator`, `MunkresAssignmentSolver`): kompiliert und von `rmsd_strategies.h` eingebunden, die Klassen selbst werden nirgends aufgerufen. Entscheidung nötig, ob die Strategien sie künftig nutzen sollen.
- dc6dcn-Skip-Pruefung (`FFWorkspaceGPU::shouldSkipDc6dcn()` in `cuda/ff_workspace_gpu.h`, hat keinen Aufrufer; ROCm fuehrt sie mit `CURCUMA_ROCM_LEAN_STEP=0` noch aus).
- `main.cpp` führt `modern_optimizer` noch in der Liste der Scope-Module; das Modul existiert nicht mehr.
- `src/helpers/`: `imagewrite.cpp`, `storage_bench.cpp`, `polymer_topo.cpp`, `gfnff_term_validator.cpp` ohne CMake-Target (eigenständige `main()`-Programme).
- PARAM `gfnff.accuracy` (loose|normal|medium|high) bleibt: kein Leser bis jetzt, soll mit den Genauigkeitsprofilen (Eintrag oben) eine Bedeutung bekommen. Nicht entfernen; der Hilfetext sagt bis dahin "no effect".

## 8. Aus der alten Liste entfernt (überholt oder erledigt)

| Eintrag | Grund |
|---|---|
| "cgfnff Parameter Generation Bug", "Missing Real GFN-FF Parameters" | GFN-FF ist vollständig, die Dateien und das Problem existieren nicht mehr |
| "`gpu_strict` fehlt" | umgesetzt, `src/core/gpu_fallback.h`, [docs/GPU_TUNING.md](docs/GPU_TUNING.md) Abschnitt 1 |
| CG Phase 1 bis 5 | umgesetzt |
| EEQ-Warmstart über die q-Loop-Durchgänge | umgesetzt und nachgemessen 2026-09-18 |
| `make` in `release/` scheitert an CUDA-Unittests | behoben 2026-09-30 |
| Dispersionspaarliste, Repulsionspaarliste | behoben, Known Issue #33 |
| Optimierer: Liniensuchfehlschlag als Konvergenz, Abbruch ohne Struktur, SCF-Unsinn als Ergebnis | behoben 2026-09-27 |
| Hessian: SCF-Schwelle erreicht die Worker nicht | behoben 2026-09-29 |
| Cholesky-Faktor-Cache in der MD nicht exakt | Cache standardmäßig aus (`eeq_refactor_eps_bohr` 0), Betreiber-Prüfung offen (Abschnitt 4) |
- **Generierte Struktur-Tests ausbauen** (2026-10-25, [docs/STRUCTURE_TESTS.md](docs/STRUCTURE_TESTS.md)): (a) Ladung/Spin fuer 57 von 80 Strukturen im Manifest bestaetigen (Vorschlagsliste `assumed_neutral_closed_shell` in `struct_test_policy.json`); (b) Groessenkonsistenz bei Clustern, Strukturen ueber 12 Atome, geladene/offene Systeme; (c) alte Ausgabetext-Tests der `cli_*`-Gruppe einordnen und ersetzen.
- **GFN-FF Inversionsterm: Knick bei C3v-Ammoniak** (Known Issue #42): Ursache und Referenzverhalten (pprcht, xtb) offen; Test `structinv_ammonia_ideal_c3v_gfnff` traegt eine Ausnahme.

