# Curcuma Development TODO List

**Stand**: 2026-10-01. Die frühere Fassung (1380 Zeilen, mit Messprotokollen und erledigten Untersuchungen) steht
unverändert in [docs/TODO_ARCHIVE_2026-10.md](docs/TODO_ARCHIVE_2026-10.md); die Detailmessungen zu den Einträgen unten
sind dort unter der jeweiligen Überschrift zu finden.

Regeln für diese Datei: ein Eintrag hat höchstens drei Zeilen (Was, warum es offen ist, wo die Details stehen). Erledigtes
gehört in `AIChangelog.md` bzw. das Archiv, Fehlerberichte in [docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md).
"Geprüft" heißt: am angegebenen Datum gegen den Quelltext gelesen, nicht neu gemessen. Dateien und Zeilen gelten für diesen
Stand.

## 1. Korrektheit (offen)
- **Testsuite nach dem Merge** (2026-12-05, CPU+CUDA, 2265 Tests): `structcomp_{germane,aluminium_trichloride,methyl_pyramidal,sulfur_dioxide}_gfn1`, `structcomp_aluminium_trichloride_gfn2` scheitern, weil seit f0a662bf der gestauchte Ausgangspunkt ein Ergebnis liefert, ausgelenkte Punkte aber nicht (vorher SKIP);
  `structcomp_gpu_aluminium_trichloride_gfn2`: CPU und CUDA dort um 1.2e-2 Eh verschieden (Verdacht: CUDA ohne Bare-H0-Wiederholung, nicht geprüft). Schon vor dem Merge rot: `cli_simplemd_08_cg_spheres`, `cli_confsearch_05_seed_cold_bias`, `cli_sqm_16_scf_criterion_xtb`,
  `cli_deltaml_04_label_consistency` (`compare_labels.py` durch `.gitignore` `compare_*.py` nie eingecheckt). `gfnff_*`-Skripttests brauchen `numpy`. ROCm mit Plugin-ABI 33 nicht gebaut.
- **GFN2-Multipol-Ursprungsverschiebung auf Vulkan** (#47): `vulkan/shaders/multipole_ints.comp` verschiebt mit dem residenten S (Diagonale 1,0); `Smn = (mu == nu) ? Sx : S[mn]` wie CUDA und ROCm. Vulkan wird nicht gebaut. [docs/GPU_PERIODIC_GAPS.md](docs/GPU_PERIODIC_GAPS.md) B11.
- **GFN-FF-Gradient Pt7 (`pt-cluster-7`) verfehlt das FD-Gate um 2,0e-2 Eh/A** (gefunden 2026-11-23, CPU und CUDA gleich, glatt in h): fehlender Gradiententerm oder Topologie-Neuableitung je `-sp`; nicht untersucht. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) A16.

- **GPU und periodische Simulation mit Druck (Betreiberziel, Nov 22, 2026)**: GFN-FF und GFN1/GFN2 sollen auf jedem Backend vollständige
  NPT-Simulationen können. Fehlend auf CUDA: Druckterme der scharfen Radien (A3); A1 (Virial/Barostat mit `-gpu cuda`) und A2/S3 (Geräte-Ewald und pcg-Operator) erledigt 2026-11-23. ROCm (eine RX 9060 XT gfx1200, 2026-11-24): GFN-FF-Hybrid mit Virial und NPT, GFN1/GFN2 mit Virial, Geräte-Integrale (G1b) und residente GFN2-Schleife (R2-R5) seit 2026-11-25; offen Teil B.
  Zuerst alle CUDA-Lücken auf dem CUDA-Rechner, dann die ROCm-Lücken auf einem Rechner mit ROCm-GPU: [docs/GPU_PERIODIC_GAPS.md](docs/GPU_PERIODIC_GAPS.md).
- **`-large_system_mode` mit Zelle liefert still eine Vakuumenergie** (`native_xtb_method.cpp`, Rückkehr vor `setPeriodicCell`): harter Fehler nötig,
  Doku widerspricht sich (`WP-PERIODIC-XTB.md` Z. 45/167/1376). Geprüft 2026-11-22. Eintrag A5 in [docs/GPU_PERIODIC_GAPS.md](docs/GPU_PERIODIC_GAPS.md).

- **GFN-FF unter Last nicht bitgleich** (2026-11-14): zwei identische `-sp`-Läufe (Defektstruktur der Ladungsgruppen, 273 Atome, `-threads 1`) unterscheiden sich unter paralleler Last um bis zu 6.7e-16 Eh/A (Gradient bis 0.74); im Leerlauf 6 von 6 identisch, unter Last 4 von 8 verschieden, auch auf `devel/methods` pur. Die Ursache (Summationsreihenfolge trotz einem Thread) ist nicht gesucht.
  Folge: Testskripte mit Bitvergleich (`check_cn_zero_guard.py`, `check_adaptive_step.py`, `check_lbfgs_atom_step_cap.py`, `check_d4_fused_c6.py`) können unter `ctest -j` flackern; `check_charge_groups.py` vergleicht jetzt mit 1e-12.
- **PLUMED-Bias nur auf `feature/bmt-plumed-nebmd` korrigiert** (`96c29c50`, 2026-10-30): `upstream/master` hat Vorzeichenfehler und kB statt kB*T noch; biased PLUMED-Läufe davor sind ungültig. Offen: nach master bringen, betroffene Läufe neu rechnen. [docs/PLUMED_HELP.md](docs/PLUMED_HELP.md).
- **`-md -method uff` schreibt `<basename>.param.json` trotz BMT ins Arbeitsverzeichnis** (2026-10-30, gemessen, alter und neuer Stand gleich): verstößt gegen die BMT-Regel in `CLAUDE.md`.
- **MD-Instabilitätsprüfung schlägt bei wenigen Freiheitsgraden fälschlich an** (2026-11-10, gemessen n=10 Seeds): `m_unstable = T > 10000 * m_T` (`simplemd.cpp` Z. 4252/4724) vergleicht mit dem Vorschritt; Ar2 NVE (1 DOF) bricht mit Seed 1, 4, 9 an einem Umkehrpunkt (Ekin ~ 0) ab. `plumed_bias` nutzt deshalb Seed 2.
- **PLUMED rechnet Schritt 0 doppelt** (2026-10-30): Init und erster Integrationsschritt rufen beide `performPlumedCalc()`, COLVAR hat zwei Zeilen bei t = 0; Folgen für HILLS nicht geprüft. `energyUnits = 2625.5` steht als Literal statt über `CurcumaUnit`.
- **CPU-`localinv` prüft das wahre Residuum nur nach dem ersten Solve eines Builds** (2026-11-19, Codelesung, Opus-Gegenprüfung): `eeq_solver.cpp:2579`, Reset bei neuem Build Z. 2415; spätere Solves verlassen sich auf die rz/pAp-Guards (r wird je Solve neu berechnet, Z. 2533). Option: jeden Solve prüfen (ein Matvec).
- **`eeq_solver.h:870` nennt `eeq_ppcg_tol`-Default 1e-10** (2026-11-19, Codelesung): tatsächlich 1e-12 (`eeq_solver.h:1024`, `gfnff.h:303`); das „~1e-10 Eh" im Kommentar ist nie gemessen worden.
- **Leeres Fragment: ppcg gibt leer zurück, der Fallback meldet den falschen Grund** (2026-11-19, Codelesung): `eeq_solver.cpp:2383` und 1811 („did not converge"), das Schur-System wäre singulär; in der Praxis nicht erreichbar (Komponenten nie leer, leere Nutzergruppen verworfen `gfnff_method.cpp:3571`, andere Override-Pfade ungeprüft).



- **`-gfnff.charge_groups` auf der GPU** (2026-10-23): GPU-Methode faellt auf die CPU zurueck (Aenderung in `gfnff_gpu_method_impl.h` nicht uebersetzt, nicht gelaufen); mehrere Fragmente nur, wenn jede Gruppe eine Vereinigung ganzer Fragmente ist (2026-10-24) oder mit `"rest": "per_fragment"` (2026-10-25).

- **`-gfnff.charge_groups auto`: offene Grenzen** (2026-10-23): nur Kationen (Anionen, Carbenium fehlen); nur ein Fragment (Ionenpaare, S30L-CI 24/27/28 nicht erfasst); Gruppe einmal je Instanz, kein Neu-Gruppieren bei Bindungsbruch (unstetig, nicht gelaufen); GPU nicht gelaufen. Gruppenausdehnung (Radius 2, 14 Atome) offen (Schritt 3, Potentialmass). [docs/POLYMERBUILD_CHARGE.md](docs/POLYMERBUILD_CHARGE.md)

- **`-gfnff.charge_groups auto` auf hypervalenten P/S-Geruesten** (2026-10-23, n=3): PArel h4p2o71/h4p2o72/s4o41 werden erkannt (Bedingung (c) blockt P/S nicht), Energie +53 bis +178 kcal/mol; freie Gruppensumme bis -0,90 e wird auf +1 gezwungen. Ob P/S-Partner blocken sollen, ist zu entscheiden.

- **Topologie-Cache `<basename>.topo.json` traegt die Molekuelladung nicht** (2026-10-23, n=1): eine bei Ladung 2 geschriebene Datei wird bei Ladung 0 wiederverwendet (gleiche Energie -14,11678988 Eh, (AB)2). Cache-Schluessel um Ladung/Spin ergaenzen; nicht untersucht, ob die Ladung beim Laden doch gelesen wird.

- **`cli_simplemd_14_gfnff_react_h_recombination` schlaegt fehl** (2026-10-23, n=1 Binary mit und ohne Ladungsgruppen-Aenderung): "no bond formation events", MD laeuft 0,2 s ohne Fehler. Ursache nicht untersucht.

- **`polymerbuild`: Optimierungsschritte laufen mit Ladung 0, ohne Ladungsgruppen** (2026-10-23): die Formalladung steht nur im Ergebnis. `-gfnff.charge_groups` existiert, wird beim Bauen aber nicht benutzt (Gruppen der wachsenden Kette je Schritt noetig). [docs/POLYMERBUILD_CHARGE.md](docs/POLYMERBUILD_CHARGE.md)

- **`-opt` (LBFGS++): Abriss der C=O-Bindung bei 5747 Atomen** (diagnostiziert 2026-10-29, [docs/LBFGS_ATOM_STEP_CAP.md](docs/LBFGS_ATOM_STEP_CAP.md)): Schalter `-lbfgs_max_atom_step` (Default auto: 0,2 A ab 2000 Atomen) behebt es in L1. Offen: Schwelle 2000 Atome belegen (nur eine Struktur gemessen), Cap auf MOR41/GMTKN55 pruefen, Bindungscheck am Ende von `-opt`, Nebenbefunde (`alpha=`-Ausgabe, Hilfe `lbfgs_line_search`, Doppel-Default `lbfgs_max_line_search`).
- **Entscheidung: Default von `-md.seed`** (2026-10-31): seit dem Seed-Fix ist der Default -1 = Uhrzeit, eine MD ist also nicht mehr bitgleich wiederholbar (vorher war sie es, weil der Seed wirkungslos war); `cli_gfnff_07_eeq_localinv` wurde dadurch flaky und nutzt jetzt `-md.seed 1`. Alternative: Default 0 (aus Atomzahl und T0, mit der Startgeometrie im Seed reproduzierbar). Betrifft jede MD und alle Vergleichslaeufe.
- **Entscheidung: doppelte MD-Tabellenzeilen bei dt < 1 fs** (2026-11-09, F-MD Punkt 2): ganzzahliges `print_frequency` testet `int(Schritt*dt) % f`, bei dt 0,5 fs drucken Schritt 100 und 101 die 50-fs-Zeile; nicht behoben, weil `gfnff_d4_fused_c6` eine Zeile je Schritt zaehlt. Fix (erste Zeile je Rasterzeit) braucht angepassten Test. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) F-MD.
- **Rechenzeit je MD-Schritt ~ N^1,55** (diagnostiziert 2026-10-29, [docs/MD_STEPTIME_SCALING_2026-10.md](docs/MD_STEPTIME_SCALING_2026-10.md)): All-Pairs-Anteil (EEQ-Matrix/PPCG, Coulomb, D4-Liste), N^2 = 74 % bei 5750 Atomen. Offen, Hebel je 5-15 %: Constraint-Block nur fuer Schur/LU, pAp-Pruefung statt serieller Definitheitspruefung, D4-C6-Auffrischung fusionieren; Linearisierung braucht Cutoff/Ewald (aendert Energien, Entscheidung).

- **Literaturverweise der Trajektorien- und Ionen-Methoden pruefen** (Oktober 2026): die Quellen fuer Blockfehler, H-Brueckenkriterium, g(r), Shrake-Rupley, Sondenradius, Bondi-Radien, Fibonacci-Punkte und `-ionize`
  stehen in `docs/TRAJPROPS.md`, `src/core/citation_database.cpp` und `src/capabilities/trajprops.h`; sie stammen aus dem Gedaechtnis der KI und sind NICHT gegen die Arbeiten geprueft. Ebenso offen: welchen Radiensatz Min 2015 fuer die WASA verwendet.

- **Flat-Flag ohne Modulpräfix erreicht den nativen xTB nicht** (bestätigt 2026-10-11, n=1): `-diis_start 1` landet laut `-export_run` in `/opt` und `/sp`, nicht in `/xtb`; der Name ist in
  `curcumaopt.h`, `lbfgs.h` und `native_xtb_method.h` registriert, bei `-verbosity 2` kommt keine Warnung. `-xtb.diis_start 1` wirkt (seit `1bb4781b`). Ursache im Routing nicht untersucht;
  gleiches Muster für andere mehrfach registrierte Namen möglich. Vault: Labor `curcuma GFN2-SCF-Vorkonditionierung`, Schritt 19.
- **Flache SCF-Namen, die auch das Optimiermodul kennt** (2026-10-26, Ursache gefunden): `-diis_start`, `-max_iterations` gehören auch zu `opt`, das `-sp` und `-opt`
  benutzen; das Befehlsmodul gewinnt, also erreichen sie den SCF nicht (keine Warnung). Wirksam: `-scf_max_iterations`, `-scf_diis_start`, `-scf.diis_start`, `-xtb.diis_start`, natives QM `-qm.scf_diis_start` (seit 2026-10-27).
  Offen: soll `-sp` die Optimiererparameter überhaupt besitzen? [docs/PARAMETER_SYSTEM.md](docs/PARAMETER_SYSTEM.md), "Shared module scf".
- **SCF-Modul `scf` bei tblite/xtb/Ulysses nicht gelaufen** (2026-10-26): Abbildung auf `max_iterations`/`damping` nur per `-verbosity 3` gesehen, die
  TBLite-Änderung (GFN2-Anhebung auf 150/0.6 nur ohne Nutzerwert) nur syntaxgeprüft; kein Provider in `release/`. `-hessian` endet mit 0, wenn ein
  Verschiebungs-SCF scheitert (pm3, `-scf_max_iterations 3`), nicht untersucht. [docs/SCF_MODES.md](docs/SCF_MODES.md)
- **Offene Schalen über die CLI: Aliase und ctest fehlen** (2026-10-11): `-multi`, `-multiplicity`, `-uhf`, `-xtb.spin` werden ignoriert (seit 2026-11-09 mit der Warnung "is unknown"); Zeile 2 "Ladung Multiplizität" der ORCA-xyz wird nicht gelesen;
  ungerade Elektronenzahl ohne `-spin` besetzt fraktional (tblite), xtb nimmt ein Dublett (Entscheidung offen); es gibt keinen ctest für `-spin` (Known Issue #9). Flag mit Leerzeichen und Paritätswiderspruch
  sind seit 2026-10-11 Fehler bzw. Warnung (`CLI2Json`, `buildReferenceOccupations`). Vault: Labor `curcuma GFN2-SCF-Vorkonditionierung`, Schritt 13.
- **GFN-FF-Energie hängt von der Atomnummerierung ab** (Rest): Inversion seit 24.11.2026 per Standard behoben (`inversion_sort_xtb` an); offen: neutrales Coulomb (dgam-`piadr`-Indexschwelle, beide Referenzen, `dgam_pi_membership` aus), geladene Coulomb-Streuung bis 435 kcal/mol (DIPCS10/ch2o_2+, #13/#31),
  Bindungsstreuung MB16-43/23 (19,6) und WATER27/OHmH2O (64,3), Arbeitspaket `-gfnff.canonical_order` (bewertet, nicht gebaut). [docs/GFNFF_ORDER_DEPENDENCE.md](docs/GFNFF_ORDER_DEPENDENCE.md), REV_GFNFF_TODO #12.
- **GPU-Schrittzeit GFN-FF, Reste** (Stand 13. Okt. 2026): offen (a) MD-Integrator/Thermostat auf der GPU, (b) kleine Molekuele gebuendelt, (c) Coulomb/Dispersion weiter, (f) PCG-Host-Roundtrips, (g) Logzeile; (d) danach GFN1/GFN2 auf ROCm. Volltext mit Messwerten: [docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md](docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md), Abschnitt "Moved from TODO.md".
- **Periodisches natives GFN1/GFN2** (Stand 2026-11-23): CPU und CUDA mit Energie, Gradient, Virial, NPT; CUDA-Stufenrueckfaelle gezaehlt (`pbc_xtb_gpu_fallback`), offene Schale/geladene Zelle CPU = CUDA (`pbc_xtb_gpu_combinations`, nicht gegen tblite); offen: gfn2 bis 1e-3 Eh von tblite (Faktorfrage, Betreiber), G3-Energiematrizen ohne Strukturfaktoren, Schub-Dehnungen, XB mit Zelle (d-Schalen), MD-Energieerhaltung; ROCm seit 2026-11-24 (A3), seit 2026-11-25 mit Geraete-Integralen (G1b) und residenter GFN2-Schleife mit Zelle (R2-R4, geschlossene Schale, neutral); GFN1 mit vielen Bildern ist mit den Geraete-Integralen langsamer als der Host-Aufbau (216 H2O: Setup 484 -> 687 ms, n = 3, Default an wie auf CUDA); GFN1 mit Zelle erfuellt laut Code die Bedingungen der residenten Schleife (R5), nie gelaufen; NPT nur 20-Schritt-Rauchtest ([docs/ROCM_PARITY_A3.md](docs/ROCM_PARITY_A3.md), [docs/ROCM_PARITY_G1B.md](docs/ROCM_PARITY_G1B.md), [docs/ROCM_PARITY_R25.md](docs/ROCM_PARITY_R25.md)); Vulkan CPU-Rueckfall. [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md), [docs/GPU_PERIODIC_GAPS.md](docs/GPU_PERIODIC_GAPS.md).

- **Periodisches GFN-FF fehlt** (zurueckgestellt, Entscheidung Okt. 2026; ueberholt durch `feature/bulk`, siehe naechster Eintrag): die CPU nutzte das Gitter nirgends, die ROCm-Kernel haben `applyMIC` und `setUnitCell`, aber `unitcell 9 9 9` aendert die Energie von `water8-cluster` weder auf CPU noch auf ROCm (8 Stellen). Plan und Stand: [docs/GFNFF-CPU.md](docs/GFNFF-CPU.md), [docs/GFNFF_STATUS.md](docs/GFNFF_STATUS.md) ("Periodic boundary conditions: not implemented").

- **Periodisches GFN-FF (CPU)** (Stand 2026-11-23): alle Terme mit Minimalbild ausser ATM/BATM; Ewald-Coulomb und periodische EEQ (B2/B3), `coulomb_ewald` Standard true (`gfnff.h`); offen: `topology_mode auto` mit Zelle, Pass-2-Bindung ueber die Zelle zwischen getrennt platzierten Fragmenten (nur Warnung). [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md).

- **GPU-residente MD (Vorbereitung, nicht begonnen)** (2026-11-05): Integrator/Thermostat/Wrap auf dem Geraet statt in `SimpleMD`. Nach M1 (Fragmentsuche behoben) kostet der Host-Integrator nur noch 1-3 ms/Schritt und die Transfers < 1 ms; der Energieaufruf (Host-EEQ im Hybrid) dominiert. Lohnt daher nur als Teil von S3/S4 (Geraete-EEQ/Ewald). Plan und offene Fragen: Vault `Projekte/curcuma GPU-residente MD (Vorbereitung)`.

- **Barostat / NPT (N2, N1)**: `-barostat berendsen|crescale` CPU, CUDA-Hybrid (A1) und ROCm-Hybrid (2026-11-24, [docs/ROCM_PARITY_B2.md](docs/ROCM_PARITY_B2.md)); offen: (a) C-rescale gegen den Originaltext, (b) RATTLE-Virial, (c) kein Virial fuer `frag_charge_model ensemble`/ALPB/ATM, (d) molekularer Virial, (f) Zelle in der Trajektorie nur mit Barostat (Betreiber), (g) Listen-Neubau je Zellaenderung, (h) anisotrop fehlt. Volltext: [docs/NPT.md](docs/NPT.md), Abschnitt "Moved from TODO.md".
- **Druck-Fernkorrektur (V-LRC)**: `pressure_lrc` korrigiert nur den D4-Schwanz; HB-Kreuzungsterm fehlt im Druck (A3: -31 bis -38 bar), Entscheidung (a) belassen, (b) statistischer Term, (c) groesserer Radius offen; Laeufe vor V-LRC mit altem Druck. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) A3-P, Volltext dort "Moved from TODO.md".
- **Periodisches GFN-FF auf CUDA** (Opt-in `-gfnff.gpu_periodic true`, S1-S3, A1): lokale Terme, Ewald-Summe, pcg-Operator und Virial auf dem Geraet; offen: Verlet-Trigger `cnPairListStale` nicht einzeln getestet, ATM/BATM ohne Minimalbild, Mehr-GPU-Split mit Zelle gesperrt. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) S1-S3, Volltext dort "Moved from TODO.md".
- **`hb_scale`, `repulsion_scale`, `dispersion_scale`, `coulomb_scale` auf der GPU** (2026-11-08/09, S-HB, T-SCALE): Rueckfall auf die CPU bei `s != 1` in `createNativeGfnff` ist nicht laufzeitgeprueft (kein Plugin mit ABI 7 gebaut); nach dem naechsten CUDA-Build einmal `-gpu cuda -gfnff.hb_scale 1.5 -gpu_strict true` (muss mit Exit 3 stoppen), ebenso je ein Term-Schalter. Die GPU-Kerne kennen die Faktoren nicht; `evaluateEwaldCoulomb` (GPU-Hybrid) wendet `coulomb_scale` nicht an.
- **Befunde aus S1** (2026-11-04): (a) `-gfnff.hbond false` ist CPU/GPU-asymmetrisch: die GPU behaelt die HB-CN-Modulation der X-H-Bindungen (urea197 6,5e-3 Eh/A); (b) `-gfnff.coulomb false` schaltet auf der CPU seit S1 auch Selbstterm und TERM 1b ab (vorher nur den Paarterm; GPU-Paritaet) - Entscheidung des Betreibers, ob das so bleibt (kein ctest/Skript benutzt den Schalter; die D1-Vergleichslaeufe `nve_coulomboff` in docs/WP-PERIODIC-NONBONDED.md wurden mit dem alten Verhalten gemacht).
- **GPU-Plugin-ABI, offene Reste** (2026-11-03, S0): Version gilt fuer `libcurcuma_{cuda,rocm,vulkan}.so`, nicht fuer `libcurcuma_cuda_mgpu.so`; ROCm-/Vulkan-Einstiegsdatei mit Versionssymbol ungebaut (kein SDK hier); bei jeder Aenderung an `ComputationalMethod`/Plugin-Schnittstellen `CURCUMA_GPU_PLUGIN_ABI_VERSION` erhoehen (keine automatische Pruefung, z. B. CI-Vergleich der vtable). [docs/GPU_PLUGIN_STARTUP.md](docs/GPU_PLUGIN_STARTUP.md)

- **RATTLE, Befunde M1** (2026-11-05): (a) 1-3-Liste findet nur Ketten i > j > k (`-rattle_13` wirkt auf Wasser nicht), (b) Bindungen ueber eine Zellflaeche bleiben ohne Constraint, (c) `rattle_tol_13` 1e-3 kostet 100x Energieerhaltung (n = 1), (d) zwei dichte NxN-Matrizen beim Aufbau. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) M1, Volltext dort "Moved from TODO.md".
- **Fragmentsuche je MD-Schritt** (2026-11-05, M1): Rest 1,2 / 2,3 ms (2910/5748 Atome) fuer die Zellgitter-Suche in jedem Schritt; Wiederverwendung mit Haut-Kriterium spart sie, macht den Wrap aber verlaufsabhaengig (Entscheidung Betreiber).

- **`wall_potential pbc` ohne periodische Energie** (2026-11-03, A6): Notloesung (Freiraum 1,8 A, Reflexion) bleibt fuer alles ausser CPU-GFN-FF mit Zelle und `coulomb_ewald`; offen: Box zur Zelle machen (Option 1), Entscheidung Betreiber. Option 2 (+L/-L) erledigt in A6b. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) A6.

- **MD-Restart: Datei schlaegt CLI** (2026-11-02, Befund D1): `-restart_file` uebernimmt `thermostat`, `dT`, `MaxTime`, `T` aus der Datei und ueberschreibt die CLI-Flags; ein Protokoll "CSVR, dann NVE aus dem Restart" braucht deshalb eine editierte Datei. Entscheidung offen, ob die CLI gewinnen soll (docs/WP-PERIODIC-NONBONDED.md D1). Seit F-MD (2026-11-09) gewinnt `-seed` (nur dieser Schluessel).

- **Ewald-Coulomb/EEQ (B2/B3/P1) offen** (2026-11-03): Kernel-Aufbau je Geometrie (erfc) groesster Posten; `GAUSSIAN_CORRECTION_XMAX` 6 erzwingt r_g < L/2 (Cl/Br/I 17-18 Bohr); dxi liest bei 2-fach koordiniertem C einen Rohgeometrie-Winkel. [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) P1, Volltext dort "Moved from TODO.md".
- **Solvername wirkt auf den Topologieaufbau** (2026-11-03, Befund P1, auch vor P1): `-solve_method pcg` statt `auto` aendert die periodische Energie der 2910-Atom-Box um 3,75e-6 Eh, cholesky vs pcg bei 900 Atomen 5,4e-7 Eh (Winkel-, Torsions-, HB-Parameter); vermutlich ein nichtperiodischer EEQ-Loesungsschritt im Topologieaufbau, der den Namen liest. Nicht untersucht.


- **Periodisch, kleinere Punkte** (2026-11-01): D3 (gfn1 nativ, `uff-d3`) ohne Verbraucher, da dort nirgends MIC; natives gfn1/gfn2 liest `m_has_pbc` nirgends (rechnet mit Zelle still nicht-periodisch); D4-Schwanz ohne R0-Daempfung (Fehler 2,1 % bei r_c 11,5 Bohr, 3e-5 bei 35); `calculate()` ausserhalb `calculationSingle()` behaelt den letzten Schwanz (react `dE_jump`, `NumGradFixedCharges`); NVE-Erhaltung mit Schwanz ungeprueft.

- **GFN-FF `cn_accuracy`: Abweichung von der Referenz** (2026-11-01): Standard 1 gibt 10 Bohr, die Referenz 0,1 = 12,25 Bohr (`gfnff_interface.f90:256`); Topologie-CN fest 40 Bohr statt `cnthr`; Hilfetext "10 matches the reference" und Kommentar bei `mchar` (accuracy 1) stimmen nicht. Keine messbare Energiewirkung (erf-Terme jenseits 10 Bohr exakt 0).
- **Frag-Ladungs-Ensemble auf der GPU**: geladene Mehrfragment-Systeme laufen seit 14. Okt. 2026 auf der CPU-Methode (GPU-Rueckfall, gezaehlt); das Ensemble selbst (`GFNFF::fragEnsembleBlend`) laeuft nur dort. Auf der GPU abbilden waere die Alternative, [docs/FRAG_CHARGE_MODEL.md](docs/FRAG_CHARGE_MODEL.md).
- **ROCm**: Energiesummen nehmen wave32 an (F-17). Dokumentiert in
  [docs/MULTI_GPU_GAPS.md](docs/MULTI_GPU_GAPS.md). Leistung (EEQ auf der CPU, rocSOLVER-Eigenloeser):
  [docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md](docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md).
- **Exitcode bei fehlgeschlagenem Setup**: `-md` gibt seit `a2b7c5f0` 1 zurück; prüfen, ob dasselbe für `-opt` und `-sp` gilt (nicht geprüft).
- **UFF- und QMDFF-Gradient falsch** (Eintrag vom 2026-09-27: UFF-Winkel ohne den Faktor -sin(theta); Fix vorbereitet, Betreiber: "erstmal nicht").
  Nicht erneut geprüft; Details im Archiv unter "UFF- und QMDFF-Gradient falsch".
- **`shouldUpdateHBXB()`: RMSD-Formel ohne Faktor `sqrt(natoms)`** (`gfnff_method.cpp:3058`, geprüft 2026-10-01). Bei 7320 Atomen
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
  einem Schalter, messen auf A4500 und H200. Archiv: "CPU/GPU-Trajektorien-Divergenz" und "Bitgleichheit". Stand 17. Okt. 2026: GFN1/GFN2-SCF auf der GPU bitgleich; GFN-FF-CUDA-Ladungs- und Kraftpfad ebenfalls (Fixkomma, 9 von 9 Trajektorien identisch); Gradienten von GFN1/GFN2 ebenfalls; Energien ebenfalls; ROCm seit 25. Okt. 2026 (WP10), aber nicht, solange ein zweiter Prozess rocSOLVER auf derselben GPU rechnet ([docs/ROCM_PARITY_N.md](docs/ROCM_PARITY_N.md)); offen: Split gegen Ein-GPU-Lauf (1e-12, FP32 + anderer Kernel), Optionen in [docs/GPU_REPRODUCIBILITY.md](docs/GPU_REPRODUCIBILITY.md).
- **Verbosity** ist ein geteilter Static und lässt sich über `CxxThreadPool`-Worker nicht sauber scopen (Known Issue #3).
- **ConfSearch**: Wide-Hill-MTD-Aufblähung innerhalb eines Laufs; `threads=1` im Legacy-Modus mit Fortschrittsbalken (SIGSEGV nach der
  Optimierung, Eintrag von 2025, nicht erneut geprüft). [docs/CONFSEARCH_ROADMAP.md](docs/CONFSEARCH_ROADMAP.md).
- **Windows**: `-DUSE_PORTABLE_MATH=ON` nicht auf einer echten Windows-Maschine bestätigt ([docs/PORTABLE_ERF.md](docs/PORTABLE_ERF.md)).
- **Ladungsplatzierung** (Known Issue #31) nicht getestet für periodische Systeme, GPU-Laufzeit, viele Fragmente in Kontakt und lange MD mit
  `frag_charge_s_max` > 1.
- **Fensteraufloesung ueber steilen Barrieren**: NEB-MD integriert dG/ds mit Trapez/Spline ueber `nimages` Fenster; Retro-DA GFN2: 12/23/34 Fenster geben dG_TST 91.5/71.8/67.0
  (n=1). Noetig: Warnung bei grossem Sprung von dG/ds zwischen Nachbarfenstern, adaptive Verdichtung am Maximum, `nimages` mit `path_file` nicht ignorieren. [docs/NEB_MD.md](docs/NEB_MD.md).
- **Restraint-Modus-Tube** (`umbrella_kz`) laeuft ueber `applyExternalForces` (einen Schritt verzoegert, nicht in `trueGradient()`), ueberschneidet sich mit `z_wall`.
- **`Molecule::CalculateDihedral` falsch** (`src/core/molecule.cpp` ~551, benutzt von `-dihedral` in `src/main.cpp` ~523): das Skalarprodukt der unnormierten Flaechennormalen wird vor der Division durch die Betraege auf [-1,1] begrenzt
  (Agent-Nachrechnung: 116.4 Grad fuer eine +60-Grad-Geometrie), Ausgabe 0..2pi statt IUPAC. Korrekt ist `GFNFF_Geometry::calculateDihedralAngle`. Nicht repariert, nicht gegengeprueft ausser der Rechnung des Agenten.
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
- **Kontinuierliches Ladungsmodell für Ionenpaare** (rev-gfnff, SQE/ACKS2-artig): kein geprüftes GFN-FF-Maß trennt Ammoniumhalogenid-Paare von
  Protonentransfer-TS. Falsifikator-Paket im Vault; dessen `species/*.xyz` passen bei 85/124 Spezies nicht zu den ORCA-Energien (vor Nutzung ersetzen).
- **Fragmentreihenfolge im Mehrfragment-EEQ**: IL16/144 (neutrales Ionenpaar) ändert beim Vertauschen der Fragmentreihenfolge die Energie um
  -2,4e-4 Eh und Ladungen um 7,8e-3 e, ohne Schalter, auf allen Lösern; mit `ionpairs` -4,1e-4 Eh; 230/187/008: 0 (n=1 je, 2026-10-24, nicht eingegrenzt).
- **Coulomb-CN-Kettenregel bei CN = 0, Rest** (2026-10-25): CPU-Schalter `-gfnff.cn_zero_guard` (opt-in, Known Issue #43). GPU: `k_coulomb_postprocess` mit Schutz auf CUDA (`9e8a609c`) und ROCm (2026-11-24, [docs/ROCM_PARITY_A1.md](docs/ROCM_PARITY_A1.md)), `k_subtract_qtmp` ohne Aufrufer. Offen: Bestätigung in pprcht `gfnff_engrad.F90` (nur Vorrunde),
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

- **RI-MP2: Speicherprüfung zählt den 3-Index-Tensor doppelt** (2026-10-25, n=1): `qm_rimp2.cpp` ruft `riMemoryLimitMB()` (auto = MemAvailable) erst nach der Tensor-Allokation erneut auf; C80H162 bricht ab
  ("needs 160572 MB ... auto = 100731 MB", beim RI-Setup 209778 MB), obwohl es passt. Grenze aus dem Setup übernehmen oder den belegten Tensor abziehen.
  [docs/QM_TIMING_ORCA_PYSCF_2026-10.md](docs/QM_TIMING_ORCA_PYSCF_2026-10.md), Abschnitt "Re-measurement".

- **GFN2-D4-Tabellen weichen von dftd4 4.3.1 ab** (2026-10-31, Befund): `d4_refq`/`d4_refh_charges` 10 statt 14 Dezimalen, Sc ohne 4. Referenzladung,
  `d4_refcovcn` mit 4. Eintrag für Sr/Ba; Auswirkung auf GFN2 gegen tblite messen, dann korrigieren (`scripts/d4_export_eeq_tables.py` druckt den Vergleich). [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md) Stufe 4

## 2. Leistung
- **Native xTB: Ladungsprüfung wiederholt in jedem MD-Schritt kalt vom H0-Start, wenn die Lösung dauerhaft über `4 e + |q_mol|` liegt** (2026-11-30, nur aus dem Quelltext gelesen, nicht gemessen; `xtb_native.cpp:3147-3176`, Wiederholung löscht Warmstart und Historie): trifft in GMTKN55 nur `G21EA/EA_16` (1 von 2462, gfn1).
  Vorschlag: nach einer durch Übereinstimmung beider Starts bestätigten Lösung die Wiederholung überspringen, solange der SCF vom Warmstart dieses Zustands folgt; Kennzeichen zurücksetzen bei plausibler Verteilung oder geänderter Topologie. Prüfen an einer kurzen GFN1-MD von `EA_16` (Schritte, Zeit je Schritt).
- **`-xtb.fast_cpu` (Standard an seit 2026-11-30, Entscheidung des Betreibers): Messluecken** (docs/SQM_THREADING.md): nicht gemessen GFN1-MD, NVT/NPT, geladene/offene Schale, MD > 5 ps, andere Maschinen als Zen 5 9950X3D; place unter Fremdlast ungeprueft. Hebel eig pinnt dsytrd auf die groesste L3-Domaene: zwei curcuma-Prozesse mit gleicher Maske teilen dieselben Kerne (im Prozess pinnt nur eine Rechnung); ob ein Pin-Verzicht bei Fremdlast lohnt, offen.
- **GFN-FF-CUDA-NPT: erzwungene Listen-Neuaufbauten nach jedem Barostatschritt** (2026-11-23, WP-PERIODIC-NONBONDED S3): bei 3456 H2O kostet ein Schritt mit Zellskalierung 396 statt 96 ms (HB/XB 101 ms, weitere Host-Listen ~200 ms), im Mittel die Hälfte des 278-ms-Schritts; groesster Hebel nach S3. Danach: reziproke Ewald-Summe FP64-gebunden (6,8 ms je pcg-Operator), groesseres `ewald_r_cut` verschiebt Arbeit in den billigen Realraum (aendert Energien ~1e-7 Eh).
- **Periodische CPU-Pfade nach dem Threading-Durchgang** (2026-11-22, WP-PERIODIC-XTB): seriell bleiben Ewald-Punktladungsgradient/-virial und KO-Gradient (~100 ms bei 432 H2O), schlecht skaliert der periodische D3-Paarterm (gfn1 216 H2O 276 -> 179 ms bei 1 -> 8 Threads: Replay, `computeDC6DCN`); der Eigenlöser trägt 38 % des Schritts bei t = 8. Details: [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md) "CPU threading pass".
- **GFN-FF-CPU: periodische EEQ ist die Hälfte des Aufrufs** (2026-11-22, `CURCUMA_GFNFF_PHASE`): 432 H2O t = 8 8,1 von 20,2 ms (S8 4,6), 3456 H2O 161 von 315 ms (S8 5,5); der matrixfreie PCG ist nicht weiter zerlegt; Workspace-Vorlauf (HB-CN, Ewald-Aufbau) ~2 / 16-22 ms seriell. Erst zerlegen, dann entscheiden.
- **Eigenlöser-Kappe ohne Zelle offen** (2026-11-22): mit Zelle nutzt der Eigenlöser höchstens die physischen Kerne (-threads 32: 1,4x schneller); ohne Zelle gilt weiter `-threads` (gleicher SMT-Effekt im Basisbericht, 648 Atome), Entscheidung des Betreibers. `docs/SQM_THREADING.md` nennt noch die alte Kappe min(t, 8) (seit Sep 2026 entfernt).

- **Delta-ML-Labels auf der GPU lohnen nicht** (2026-10-27, n=2 Wiederholungen, peo8 + 90-Atom-Wirt, [docs/DELTA_ML_LABEL_GPU_2026-10.md](docs/DELTA_ML_LABEL_GPU_2026-10.md)): beste GPU 0,06x / 0,25x der besten CPU, kein `label_gpu`.
  Offen (Entscheidung): `-activelearn -gpu cuda` schickt die Labels heute schon auf die GPU (`LabelThread` übernimmt den globalen `gpu`-Schlüssel), 4-16x langsamer; Labels bei `-gpu` auf die CPU festlegen?

- **CUDA/ROCm-Parität: ROCm-Seite** (Stand 2026-11-24, [docs/GPU_PARITY_CUDA_ROCM.md](docs/GPU_PARITY_CUDA_ROCM.md), Abschnitt A, Plan [docs/ROCM_PARITY_PLAN_2026-11.md](docs/ROCM_PARITY_PLAN_2026-11.md)): offen auf ROCm: Mehr-GPU-Eigenlöser (verweigert, kein rocSOLVER-Gegenstück), A1r (nicht portiert: rocBLAS hat keine FP64-GEMM-Emulation, [docs/ROCM_PARITY_SPE.md](docs/ROCM_PARITY_SPE.md)), Mehr-GPU-Split (EEQ, Coulomb, D4) nie auf zwei Geräten gelaufen; alles nur auf einer RX 9060 XT (gfx1200) gemessen, kein gfx1150-/wave64-Lauf, kein volles `ctest -j1` im ROCm-Build.
- **CUDA/ROCm-Parität: CUDA-Seite** (Stand 2026-10-25, [docs/GPU_PARITY_CUDA_ROCM.md](docs/GPU_PARITY_CUDA_ROCM.md), Abschnitt B): erledigt 1, 10, 12 (Faktor-Probe, Stream-Reihenfolge, Fixkomma-Flag); gemessen und nicht portiert 2, 3, 4, 5, 6, 7, 8; offen nur 9 ((entschieden 2026-10-26: `-gpu auto` entfernt)) und 5 bei Einzelkarten ueber 5000 Atomen.
- **Erschoepfte SCF meldet 151 statt 150 Iterationen** (Zaehlung der Host-Schleife, nicht untersucht). Der D4-Gewichtsfallback auf CUDA ist seit 2026-10-25 erledigt (`k_d4_build_refw`, AIChangelog).
- **ROCm: rocSOLVER liefert bei mehreren Prozessen auf einer GPU sporadisch falsche Ergebnisse** (2026-10-17, [docs/ROCM_GFN_POTENTIAL_2026-10-14.md](docs/ROCM_GFN_POTENTIAL_2026-10-14.md), Reproduzierer `scripts/rocsolver_concurrency_check.cpp`): `potrf` 6 und `sygvd` 8 von je 12000 Aufrufen bei 4 Prozessen, 0 bei einem. 2026-11-24: auch `ssygvd`; tritt nur auf, wenn der andere Prozess rocSOLVER rechnet (`potrf` 39/20000 bei `sygvd`-Last, 0/20000 bei `dgemm`- oder Kernel-Last), und ist die Ursache der bitweisen SCF-Abweichungen (1e-14 bis 4e-12 Eh) aus ROCM_PARITY_A3 ([docs/ROCM_PARITY_N.md](docs/ROCM_PARITY_N.md)). Offen: Meldung an AMD, anderer Treiber/ROCm-Stand, Wirkung im `sygvd`-Standardpfad, Messung des Caches mit Probe gegen den Standardpfad, CUDA-Gegenprobe.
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
  offen: CG-Iterationen unter Last (K5); Host-Neubau ueberlappt nicht mit Geraetearbeit (16. Okt. 2026: HB/XB-Refresh 2,2 ms/Schritt, Erkennung skaliert schlecht mit Threads); `hb_update_force_every` 10 -> 20 spart 1,1 ms/Schritt, aendert die Trajektorie (Entscheidung offen). Messwerte: [docs/GFNFF-PERFORMANCE-ROADMAP.md](docs/GFNFF-PERFORMANCE-ROADMAP.md), Abschnitt "Moved from TODO.md". Journal: Labor/curcuma EEQ-Solver Benchmark.
- **CUDA GFN-FF MD, Schrittpausen urea400-water1000** (Stand 2026-10-14, [docs/GPU_STEP_PAUSES_2026-10-14.md](docs/GPU_STEP_PAUSES_2026-10-14.md)): offen: ROCm-Spiegel der D4-Setup-Reihenfolge (`gfnff_rocm.hip`); D4-Sortierung und HB-Erkennung sind auf ROCm gespiegelt, beide Schalter dort Standard;
  geladene Mehrfragmentsysteme laufen auf der CPU (15-fach langsamer je MD-Schritt bei 2910 Atomen), Ladungsmodell: Vault "curcuma Ladungsträger-Heuristik", Abschnitt GPU-Aspekte. Journal: Labor/curcuma GPU-Backends.
- **ROCm-GFN-FF, Rückstand** (Hardware nötig, groß; Stand 2026-10-17, Codelesung): Geräte-ppcg, localinv, K1 (CN-Paarliste mit Verlet-Skin), Fernfeld und gestaffelter Repulsions-Upload sind vorhanden, K3 ist ein No-op; fehlen: K2 nur teilweise, Geräte-Schur für Mehrfragmentsysteme (dichter Cholesky-Pfad rechnet die Schur auf dem Host), ALPB-Solvatation auf dem Gerät (Solvens: CPU-Fallback seit 2026-10-17); PBC seit 2026-11-24 auf dem Gerät (A2, B1, B2, L1). [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md), Host-/Geräteaufteilung: [docs/ROCM_HOST_PARTS_2026-10-17.md](docs/ROCM_HOST_PARTS_2026-10-17.md).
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
- **`-scf_precond frag` auf der GPU, offen** (2026-10-11): umgesetzt für die vollresidenten CUDA- und ROCm-Schleifen ([docs/SCF_PRECOND.md](docs/SCF_PRECOND.md), Abschnitt GPU; ROCm erneut gemessen 2026-11-24, `cli_sqm_23_gfn2_scf_precond_rocm`). Mit Warnung ignoriert: Vulkan, hostgetriebene CUDA- und ROCm-Schleifen
  (Mischer auf dem Host, der CPU-Hook wäre dort direkt nutzbar), Mehr-GPU-SCF-Aufteilung (Eigenlöser/Dichte; ungetestet, nur ein Gerät hier).
  Ohne Wächter divergiert der unrelaxierte 599-Atom-Cluster mit Mischpräzision (151 Iterationen, harter Fehler, n=3).
- **Natives RHF, GPU-Eigenlöser** (2026-10-27): syevd ist 7 % der Gerätschleife (C80H162 86 ms/Iteration); FP32-syevd in der FP32-Phase oder
  die Pseudo-Diagonalisierung des xtb-Pfads (`eigensolveStep`) in `cuda/qm_gpu_scf.cu` spart höchstens etwa 4 % der Schleife. [docs/QM_SHARED_SCF_INFRA_2026-10-27.md](docs/QM_SHARED_SCF_INFRA_2026-10-27.md)
- **Natives RHF, Fragment-Startdichte für Cluster** (2026-10-27): Gegenstück zu `-scf_guess fragments` der GFN-Methoden (Blockdichte einzeln konvergierter Moleküle);
  nicht umgesetzt, Nutzen an Wasser/Harnstoff-Clustern ungemessen. [docs/QM_SHARED_SCF_INFRA_2026-10-27.md](docs/QM_SHARED_SCF_INFRA_2026-10-27.md)

- **Native QM COSX/RIJCOSX** (2026-11-05, [docs/QM_COSX.md](docs/QM_COSX.md)): auf 4 Kernen nie schneller als exaktes direct-J/K oder RI-JK (bis C16H34/TZVP), auf 24 Kernen ebenfalls nie schneller als exakt ([QM_EXCHANGE_BENCHMARK](docs/QM_EXCHANGE_BENCHMARK_2026-11.md)); offen: gepruntes Gitter, Fernfeld für Zweizentren-Paare, analytischer Gradient
  (Gitterableitung, Überlappungsfit nicht variationell), offene Schale; ohne diese bleibt die Option nur ein Mess-/Lehrpfad.
- **Native QM RI-JK auf CPU** (2026-11-08): `-qm.ri_kernel blocked`, `-qm.ri_schedule dynamic` und `-qm.scf_guess_idempotent auto` sind seit 2026-11-08 Default (C32H66/SVP 29.4 -> 20.4-21.2 s, C16H34/TZVP 9.1 -> 6.6 s, C64H130/SVP 474 -> 327 s gegen 110 s exakt, eine Maschine; [docs/QM_RI_SPEED_2026-11.md](docs/QM_RI_SPEED_2026-11.md)); offen: Prüfung auf anderen CPUs/BLAS (AVX-512, AMD, OpenBLAS; `-qm.ri_schedule static`/`-qm.ri_kernel classic` als Rückfall), UHF/UKS-Zeiten, templatisierter 3-Zentren-Kern (gemessen 2026-11-19: Kern nur 1.15 s/C32, 5.0 s/C64, der Rest war das serielle Nullen des Tensors), `-qm.ri_colcompact` (2026-11-19, Default `auto`): Schwelle 85 % nur auf dieser Maschine, zwischen 84 % und 99 % nichts gemessen; keine 2D/3D-kovalenten Systeme, keine gefaltete Kette; `-gpu`-Zweig: seit 2026-11-28 opt-in auf dem Gerät (`-qm.gpu_ri_kernel compact`, eigener Eintrag unten); FD-Gate auf dem kompakten Tensor seit 2026-11-20 als ctest `qm_ri_kernel_fd_tiles_benzene` ([docs/QM_RI_COLCOMPACT_2026-11.md](docs/QM_RI_COLCOMPACT_2026-11.md)); `-qm.ri_rank_tile 160`/`-qm.ri_row_blocks band` (2026-11-20, Default): nur MKL 2026.0 und Eigen-Kerne auf dieser Maschine gemessen, Kachelbreite >= 200 dort langsamer als ein SYRK; andere BLAS/CPUs, UHF-Zeiten und die übrigen SYRK-Stellen (classic, sparse, batched, FP32) offen ([docs/QM_RI_RANKUPDATE_2026-11.md](docs/QM_RI_RANKUPDATE_2026-11.md)). Sparsity von B: opt-in `-qm.ri_sparse_threshold` (2026-11-06, 1e-8 als Default? Fehler <= 2.3e-8 Eh bis C64H130, C64 1.9x/Aufbau, RSS 69 -> 16 GB); bleibt dicht: SYRK K += X X^T und die Fit-Lösung ([docs/QM_RI_SPARSE_2026-11.md](docs/QM_RI_SPARSE_2026-11.md)); lokalisierte Orbitale je (Q, i) (occ-RI-K) gemessen, No-Go: C64 2.65x/Aufbau, aber SCF auf C16H34/def2-TZVP konvergiert nicht, Code inaktiv im Baum (`-qm.ri_occ_threshold`, Abschnitt 7), nötig wäre eine in P lineare Trunkierung ([docs/QM_RI_OCCK_2026-11.md](docs/QM_RI_OCCK_2026-11.md)); Q-Index-Kompression (Projektion von B auf führende Gram-/Metrik-Eigenvektoren) gemessen, No-Go: def2-universal-JKFIT hat kein abschneidbares Spektrum, <= 1.05x weniger Zeilen bei ~1e-7 Eh, nur mit der konvergierten Dichte 1.8-2.7x, Code inaktiv im Baum (`-qm.ri_qcomp_threshold`, Abschnitt 7) ([docs/QM_RI_QCOMP_2026-11.md](docs/QM_RI_QCOMP_2026-11.md)).
- **Flackernder Test `qm_gpu_dft_scf_benzene_b3lyp_direct`** (2026-11-29, [docs/QM_RI_GPU_2026-11.md](docs/QM_RI_GPU_2026-11.md) Abschnitt 7): Iterationszahl Gerät/CPU schwankt 19-22 von Lauf zu Lauf (direkte J/K mit Atomics), Toleranz 2 reißt gelegentlich (auch mit dem Baseline-Binary); Toleranz erhöhen oder deterministische Reduktion.
- **FP64-Emulation im GPU-RI-JK** (2026-12-04, [docs/QM_RI_GPU_2026-11.md](docs/QM_RI_GPU_2026-11.md) "Per-call selection"): Regel in `auto` nur auf RTX 5090 gemessen; offen: Zweig nocc >= 384 mit 256 <= k < 512 nicht einzeln gemessen (C96H194 und offene Schale/KS mit der Regel geprüft, 2026-12-05), (H2O)20 `auto` 7 % hinter `on`, Dichtefaktorisierung bei UHF/UKS 8-9 s je Lauf ((H2O)40+O2), periodischer Pfad und Setup-Fit ohne Speicherprüfung.
- **Native QM RI-JK auf CUDA** (2026-11-28, [docs/QM_RI_GPU_2026-11.md](docs/QM_RI_GPU_2026-11.md)): `-qm.gpu_ri_kernel compact`, `-qm.gpu_ri_emulation`, `-qm.gpu_ri_fit on` opt-in (nur RTX 5090 gemessen); offen: Defaults (Betreiber),
  lokales RI-K auf dem Gerät (neues Design nötig, Schätzung C64H130 <= 1.8x/Aufbau, (H2O)40 kein Gewinn), andere GPUs/`auto`-Regel, ROCm; die exakt-direkte GPU-SCF bleibt 2.7-3.6x schneller als die beste RI-JK-Variante ((H2O)40, C64H130, HF/def2-SVP).
- **Forschungsprojekt RI-JK jenseits N^4** (2026-11-20, Vault `Projekte/curcuma RI-JK jenseits N^4`, Journal `Labor/curcuma RI-JK jenseits N^4`): C64H130/SVP RI-JK 119 s gegen exakt 109,6 s (frühere Sitzung), Aufbau 76 % der Wand, Kernel am dgemm-Limit; weiter nur mit anderer Näherung (H1 Mehrstufen-SCF, H2 festgehaltene Lokalauswahl, H3 Paar-atomares RI-K), Kenngrößen und Abbruchkriterien in der Notiz. Stand 2026-11-21 (P3, `feature/qm-ri-p3`, `docs/QM_RI_LOCALK_2026-11.md`): H2 als Opt-in `-qm.ri_k_local`, C64H130 R 0,65, (H2O)40 R 1,02 (tau 1e-6) bzw. 0,81 (1e-5); offen: P4 (Testsatz, Gradient), Wasser/kompakte Systeme, Entscheidung des Betreibers. Hebel 1 (2026-11-21, `feature/qm-ri-l1`, Abschnitt 10 der Doc): `-qm.ri_k_loc boys` bringt (H2O)40 auf R 0,92 und C64H130 auf 0,60, K1 bei (H2O)40 weiter verfehlt; offen: Rang-Update mit Atomblöcken bei Gruppenrate, Staging des oberen Dreiecks, ob `boys` Standard des Opt-ins wird (Betreiber). Hebel 2 (2026-11-22, `feature/qm-ri-l2`, `docs/QM_RI_SETUP_2026-11.md` Abschnitt 7): Setup exakt 19-27 % kürzer (Tabellen-Kernel `-qm.ri_3c_kernel`, Cholesky neben den Integralen); offen: Solve (76 % des Setups, am Ratenlimit), threaded Cholesky für längere Ketten, FP32-Solve verfehlt K4 knapp (Sonde). Hebel 3 (2026-11-22, `feature/qm-ri-l3`, Abschnitt 11 der Doc): Gradient ohne Zusatz bei tau 1e-5 bis 7,3e-6 Eh/Angstrom vom dichten RI-JK-Gradienten (K5 verfehlt), FD-Fehlschlag auf Stufen der Auswahl zurückgeführt; `-qm.ri_k_polish true` liefert dichte Energie und Gradient (3-6 dichte Iterationen je Gradienten-SCF, Gewinn nur bei C64H130); offen: Optimierung bis zur Konvergenz und MD, ob die Politur bei `-opt` Standard des Opt-ins wird (Betreiber). Kernelarbeit (2026-11-22, `feature/qm-ri-k1`, Abschnitt 12 der Doc): Standard `-qm.ri_k_loc boys`; lokaler Aufbau (H2O)40 1940 -> 1597 ms, R 0,884 -> 0,798 (an der Grenze 0,8, Auflösung 0,1 s), C64H130 R 0,552; offen: Aux-Atome statt Aux-Gruppen, skalare Variante des Paar-Kernels ungetestet. Dichte Aufbauten über den X-Schritt (2026-11-23, `feature/qm-ri-k2`, Abschnitt 13 der Doc): `localKDense`, (H2O)40 3100 -> 2537 ms je dichtem Aufbau, R 0,794 -> 0,766, C64H130 R 0,547; offen: "not worth it"-Regel vergleicht weiter mit dem Band-Kernel (Entscheidung des Betreibers, 13.5), Rang-Update im neuen Aufbau 0-10 % langsamer (Ursache offen).
- **Strukturbibliothek: Merge-Gate externe Validierung** (2026-11-20, `test_cases/structures/README.md` Regel 11): `structlib.py check` soll Einträge mit `external_validation: pending` oder fehlenden `reference_calculations` bei neuen Strukturen melden; heute nur Review-Regel. Auch das Merge-Profil (Vault `_artefacts/skills/pre-merge-check`, profil-curcuma) kennt das Gate noch nicht. xtb/tblite fehlt auf dieser Maschine (Thema offen).
- **Native LDA/PBE (WP5/WP6): J-only-Weg für integral-direct** (2026-10-30, [WP5](docs/DFT_ROADMAP/WP5_lda_vwn5.md)): `-method lda`/`pbe` mit `-qm.scf_direct on` bzw. Device-Tensor berechnet K mit und verwirft es; ein J-Digest mit eigenem Screening fehlt (CPU und GPU); auch der 2e-Gradient (kx = 0) lässt nur die K-Produkte weg.
- **KS-DFT auf der GPU, offen** (2026-10-30, [QM_GPU_ROADMAP Abschnitt 4](docs/QM_GPU_ROADMAP.md#4-kohn-sham-dft-on-the-gpu-oct-2026)): FP32-Phase (`-qm.gpu_eri_precision auto`) kostet bei KS direct +2 Iterationen (Koffein);
  Becke-Gewichtsableitung O(npts natoms^2) (CPU und GPU) dominiert ab ~60 Atomen den XC-Gradienten (Nachbarlisten nur mit Stratmann exakt); nur RTX 5090 getestet, ROCm (`qm_xc_kernels.h` hipcc-tauglich) nicht gebaut;
  `qm_gpu_dft_scf_benzene_pbe_rij` scheitert seit dem AO-Screening an der Iterationszahl (CPU 16 / GPU 14, dP-Grenzfall bei 1e-10, Energie gleich; QM_GPU_ROADMAP 4.1).

- **GFN2 CPU-MD gegen xtb, Reste** (2026-11-17, [docs/SCF_THRESHOLD_2026-11.md](docs/SCF_THRESHOLD_2026-11.md), `complex`, 1 Thread, n=1-2): Ursache der Lücke sind SCF-Iterationen (9,9 gegen 8), nicht der Eigenlöser. Offen: Dipol-/Quadrupolintegrale `xtb_multipole.cpp:183-219` in einem Durchlauf mit S und H0 (Gewinn 20-30 ms, geschätzt); Precision-Stufen `scf_precision` loose 5e-5 / normal 2e-5 / tight 1e-5 / verytight 1e-6 (Vorschlag).
- **Idee, nach der GFN2-xtb-Klärung: Basiswechsel statt voller Diagonalisierung** (2026-11-17, ungemessen): Fock-Matrix in die Orbitale des Vorschritts transformieren (fast diagonal), Eigenpaare per Jacobi/Störungsrechnung, kleine Rotationen abschneiden; verwandt `-large_system_mode dc|sparse` (dünn besetzte Dichtematrix, lohnt erst bei vielen tausend AOs) und die Dichteantwort in `docs/SCF_PRECOND.md`. Zuerst prüfen, was `partial diagonalisation` und der Warmstart schon tun.
- **Idee: SCF-Vorkonditionierer `-scf_precond frag` auf `complex` messen** (2026-11-17): additive Schwarz-Blöcke je Fragment (204 + 27 Atome), `docs/SCF_PRECOND.md` hat keinen `complex`-Eintrag; Ziel Iterationen je MD-Schritt (aktuell 9,9).

- **Fehlschlagende Tests im Build `USE_MKL=ON, USE_BLAS=OFF` (CUDA, RTX 5080, 2026-11-18, 2 von 709 in `ctest -j8`)**: `cli_confsearch_05_seed_cold_bias` (stabil 2/2), `cli_deltaml_04_label_consistency` (Hilfsskript compare_labels.py fehlt, nicht getrackt). Ursachen nicht untersucht.

- **D4-Gradient der Pfade `-d4_charge_source eeq` und `cpscf` ist etwa 1e-4 Eh/A neben FD** (2026-11-18, n = 3 kleine Moleküle, nur CPU; Diagnose eines Agenten, Codestellen von mir nicht nachgelesen): H2 8,2e-5 obwohl die Antwort dort 0 ist; der Standardpfad `mulliken` liegt bei 1e-8. Vermutete Ursache: das D4-Potential steckt im SCF und in W, fehlt aber im Gradienten-Charge-Pulay dieser Pfade (`xtb_native.cpp:2550-2551`, `xtb_gradient.cpp:385`). Entscheidung: als genähert dokumentieren oder entfernen; Details `docs/BROKEN_TESTS_2026-10-14.md`.

- **Solvatation, eigenes Arbeitspaket** (2026-11-21, Audit gegen xtb 6.7.1 und tblite, [docs/SOLVATION.md](docs/SOLVATION.md) "Not implemented natively"): CPCM (tblite), ddCOSMO (`--cosmo`), CPCM-X (`--cpcmx`), Ionenstärke, Kernel- und Gitterwahl fehlen. Offen: GFN-FF `gbsa` rechnet ALPB (xtb 6.7.1: Still-GBSA), GFN2-Gradient bei `na2cl2` gegen xtb ungeklärt (GFN1: xtb weicht von FD ab), Radius für Z > 94 still 2 A.

## 3. Tests und Validierung

- **ROCm-Paritätsarbeit, ungeprüft** (2026-11-24, [docs/ROCM_PARITY_PLAN_2026-11.md](docs/ROCM_PARITY_PLAN_2026-11.md)): CUDA-Build der geteilten Änderungen (`gfnff_gpu_method_impl.h`, `xtb_gpu_adapter.h`, `xtb_native.h`, Traits, `test_gfnff_gpu_pbc_*.cpp`) nie übersetzt (kein Toolkit); volles `ctest -j1` im ROCm-Build nicht gelaufen; periodisches GFN1 auf der residenten ROCm-Schleife (R5) seit G1b laut Code erreichbar, aber nach dem Merge nie gelaufen und nicht in der ROCm-Tokenliste von `test_pbc_xtb_gpu_fallback` ([docs/ROCM_PARITY_R25.md](docs/ROCM_PARITY_R25.md));
  Hardware nur eine RX 9060 XT (gfx1200), kein gfx1150/wave64; L1 nur an einer orthorhombischen Wasserbox (5184 Atome) gemessen; numpy fehlt dort, `gfnff_rocm_charge_groups` lief nur über Ersatzskripte.
- **ROCm-GFN-FF-Mehr-GPU-Split** (EEQ, Coulomb-Kacheln, D4; `-gfnff.rocm_multi_gpu_split`, opt-in): auf zwei echten GPUs laufen lassen (Split gegen Einzel, md5 zweier Läufe, Zeit), Hänger mit mehreren Helfer-Streams je Gerät prüfen (auf einer GPU mit 4 Teilnehmern und eigenen Streams 58,6 s für einen MD-Schritt statt 0,08 s, Ursache offen), `d_gfnff_fix_bad` der Helfer zurücklesen, dann über den Trait `has_multi_gpu_split` entscheiden ([docs/ROCM_PARITY_A6.md](docs/ROCM_PARITY_A6.md), [docs/ROCM_PARITY_SPL.md](docs/ROCM_PARITY_SPL.md)).
- **ROCm-Screened-Storage (`-gpu_sparse_integrals`, A7)**: Spinpolarisation damit seit 2026-11-25 auf dem Muster (P, Pm, W; nur O2, pep20, peo201 je n = 1, `-opt`/MD damit ungetestet, [docs/ROCM_PARITY_SPE.md](docs/ROCM_PARITY_SPE.md)); keine Speicherabschätzung vor der Allokation, dichtes S bleibt; `-opt`/MD/Solvatation/`-scf_precond frag` damit ungetestet ([docs/ROCM_PARITY_A7.md](docs/ROCM_PARITY_A7.md)).

- **`-xtb.gpu_eigen_strategy auto` ungemessen ausser RTX 5080** (2026-11-21, WP-PERIODIC-XTB A1r): Rechenzentrums-GPU (H200/A100: erwartet fp64_direct) und
  FP64-schwache Karten ohne cc >= 12 (A4500, GTX 1660: auto = fp64_direct, ob die cuBLAS-Emulation dort lohnt, offen) je einmal `fp64_direct` gegen
  `fp32_refine` messen und die Regel in `XtbGpuContext::selectEigenStrategy` nachziehen.
- **PLUMED, ungetestet** (Stand 2026-10-30, getestet nur Ar2-RESTRAINT und Ethan-Torsion mit GFN-FF): QM-Methoden, größere Systeme, Restart, NPT/`setVirial`, PLUMED zusammen mit GPU. Gemeldete extreme PLUMED-Langsamkeit nicht nachgemessen. Well-tempered METAD lag 10 % über der freien MD (2.66 gegen 2.43 kcal/mol, Hügel nicht konvergiert).
- **GPU nach dem NEB-MD-Merge** (2026-10-30, RTX 5080, Stand vor `96c29c50`): CUDA bitgleich auf Koffein und Benzol, Vulkan nur ohne `-gpu_strict` geprüft (CPU-Fallback nicht ausgeschlossen), ROCm nicht testbar (kein SDK). NEB-MD auf CUDA nur 1 ps ohne Zahlenvergleich zur CPU.
- **Compiler-Warnungen aus dem Master** (2026-10-30, kein Neubau zum Nachzählen): `measurement.h` (`-Wsuggest-override`), `xtb_native.cpp` (`t_gp0`), `src/helpers/main.cpp` (`columns`), dazu 65 `-Winline`; die Vorgabe "warnungsfreier Build" aus `CLAUDE.md` ist nicht erfüllt.
- **`gfnff_d4_fused_c6` hängt an den Build-Flags** (2026-11-01, gemessen): der Test verlangt
  Bitgleichheit von fused- und stored-D4-Pfad; mit `-DUSE_AVX512/AVX2/BLAS=ON` weichen die
  Gradienten ab, aus demselben Quellbaum ohne die drei sind sie gleich (Details Archiv #45).

- **xtb-Referenzenergien der Teststruktur-Bibliothek** (2026-10-11, `test_cases/reference_data/xtb_library_energies.json`): 66 Strukturen GFN-FF, 64 GFN2 gerechnet (peo201-chain 1410 Atome GFN2: +1,6e-3 Eh, mit `d4_atm_cutoff 40.0` +2,6e-5). GFN-FF: 57 <= 1e-6 Eh, 8 > 1e-4 (hydronium-water2 -0,169 Eh Standard `ensemble` gegen xtb Referenzregel;
  jl22-bgal/macrocycle-bgal 173/231 Atome +0,25 bis +0,80 kcal/mol: seit 24.11.2026 erklärt, pprcht-Inversionssortierung; mit dem neuen Standard <= 3,6e-7 Eh gegen xtb). GFN2: max 5,2e-5 Eh, mit `-xtb.d4_atm_cutoff 40.0` auf macrocycle-bgal 5e-5 -> -2e-7 Eh. Offen: ctest gegen die Datei (Toleranzen), 4 Strukturen > 3000 Atome ohne xtb-GFN-FF (xtb wird bei 6200 und 7320 Atomen am 48-GB-Deckel getötet; curcuma 5 s), na2cl2 GFN2 xtb unkonvergiert.

- **NEB-MD Helicen-Neulauf** mit dem Stand nach `e81f1a23` (Trust-Radius, Abbruch bei toten Images): einziger vollständiger Lauf (2026-10-03, n=1) hatte tote Images in Stufe 1
  und Reaktions-dG 2.3-2.5 statt 0; zusätzlich mehrere unabhängige String-Pfade für Ethan (Pfadvarianz ungemessen). Vault: `Projekte/curcuma NEB-MD Pfad-Sampling`.
- `cli_simplemd_08/09` (Essigsäuredimer, CSVR, dt 1 fs) gegen das gemergte Binary mit der MD-Uhr-Korrektur (`ef462fcf`) erneut laufen lassen (Known Issue #32).
- `test_cg_potentials` ist seit 2026-10-01 als ctest `cg_potentials` registriert (besteht); der CG-Beispielaufruf mit VTF-Eingabe endet mit "Failed to initialize ForceField
  engine" (`docs/archive/CG.md`, geprüft 2026-10-01).
- **Reproduzierbar rote ctests (2026-10-01)**: `xtb_cpscf` (Gate C, Mulliken- gegen EEQ-Antwort), `test_orca_interface` ("O2 triplet mult=3"); `confscan_dtemplate`-Zaehler sind die des Binaries, ob die alten Werte anders zustande kamen, ist offen (nicht flaky). Volltext: [docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md), Abschnitt "Moved from TODO.md".
- **Voller ctest 2026-10-11** (Paket 4, CPU-only ohne `-march=native` und CUDA-Build, je 9 rot, `confscan_dtemplate` grün): `test_orca_interface` scheitert auch bei "O2 quartet mult=5" (nicht nur Triplett); `cli_errors_01` bis `_06` und `parameter_io_tests` codieren `${PROJECT_ROOT}/release/curcuma` fest (grün mit umgebogenem Pfad, ohne `release/` rot);
  Nicht gebaut: MinGW, ROCm (Compiler fehlen).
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
- **Native KS-Gradient (WP8 DFT), offene Tests** (2026-10-30): `-md` mit lda/pbe/b3lyp, Stratmann-Partition und `radii_adjust becke|none` im Gradienten,
  `-qm.cartesian_d`, integral-direct und Device-1e mit KS, Systeme größer als Benzol; RI-JK-Gradient nicht thread-bitweise (schon die RI-JK-SCF-Energie).
- ConfScan: Accept/Reject-Meldungen bei Standard-Verbosity nicht sichtbar (Eintrag von 2025, nicht erneut geprüft).

- **Fehlschlagende ctest-Einträge nach dem Merge von origin/master** (14. Okt. 2026, 11 von 353, Ursachen und Belege in [docs/BROKEN_TESTS_2026-10-14.md](docs/BROKEN_TESTS_2026-10-14.md)): confscan 01-07 und der Thread-Override des Loggers (`set_verbosity` ist neben `set_thread_verbosity` wirkungslos, ca. 600 Aufrufe); `cli_analysis_02` (Info-Zeile, Test ohne `-verbosity 2`); `cli_simplemd_14` (keine REACT-Zeile, Ursache offen); `cli_sqm_12` (behoben 2026-10-26: Test umgeschrieben); `xtb_cpscf` (Toleranzen).

## 4. Betreiber-Prüfung offen (🤖/⚙️, nur Sie vergeben ✅)

- PLUMED-Vorzeichen und kB*T (`96c29c50`); CSVR chi2(Nf-1) (`521fa5e8`, Ethan 6 x 25 ps: 314.1 -> 297.0 K, Verhältnis 0.9455 gegen 18/19); NEB-MD-Pipeline, nur Ethan reproduziert (4 Läufe, AIChangelog 2026-10-30); `.md.csv`-Ausgabe und PLUMED-Routing.
- CODATA-2018-Einheiten (`191cebe3`; Rest 0,0036 kcal/mol gegen pprcht auf polymer_2x nicht verfolgt), Known Issue #35.
- `eeq_refactor_eps_bohr` Voreinstellung 0 (Faktor-Cache aus) und `nonbonded_skin_bohr` 2,0; Ladungsplatzierung `ensemble` (#31);
  Stillstandserkennung `-opt.stall_steps` 20; `-scf_guess fragments`; `-scf_precond frag` (Okt 2026, opt-in).

## 5. Funktionen und Refactoring (niedrige Priorität)

- **Open-Shell: Spin pro Fragment, GPU und Konstanten-Fragen offen** (2026-11-19, aktualisiert 2026-11-21): `-xtb.spin_polarization true` (tblite-Spinpolarisation, CPU, Broyden, `docs/SPIN_POLARISATION.md`) legt den O2-Triplett unter den Singulett; ohne die Option bleibt `-spin N` ein Orbitalsatz mit zwei Fermi-Besetzungen (Triplett über Singulett, O2 +1,65 kcal/mol). `-spin` gilt global (kein Spin pro Fragment).
  Offen: Vulkan (heute Fehler; CUDA seit 2026-11-22 und ROCm seit 2026-11-24 auf der host-getriebenen Geräteschleife, docs/SPIN_POLARISATION.md Abschnitt GPU; ROCm auch mit `-gpu_sparse_integrals` seit 2026-11-25), voll geräteresidente Schleife mit Spinpolarisation (CUDA), `-large_system_mode`, DIIS/Level-Shift, `-scf_precond` mit Spinpolarisation (heute Fehler); Zitat und LGPL-Lizenzfrage der Konstanten (`parameters/spin_constants.hpp`, Operator); tblite-Pin in `CMakeLists.txt` hat alte Konstanten; mehrere SCF-Lösungen, bei 300 K oft > 500 Broyden-Zyklen.
- **PLUMED-Hilfeseiten überarbeiten** (2026-11-10, Branch `feature/plumed-help-page`, Stash-Stand vom 01.06., Basis `25d4d8d7`): `-help-plumed` und der SimpleMD-Hinweis darauf doppeln `-help metadynamics` (`printMetadynamicsHelp()` in `src/main.cpp`) und `docs/PLUMED_HELP.md`; zusammenführen, auf den aktuellen Stand bringen.
  Nur die Hilfetexte übernehmen: die Einheitenänderungen des Branches (Bohr-Positionen, kB*T, `setBox`) sind älter als `07e7544d`/`96c29c50` und würden sie teilweise zurückdrehen.
- **Analytische RHF-Hessesche, Rest** (2026-11-05, `-hessian.analytic`, nur `hf` geschlossenschalig): offen UHF, Kohn-Sham (f_xc, Gitterantwort), hf-3c (D3/gCP/SRB),
  ECP, RI, g-Schalen, GPU; 2e-Ableitungsteil ungescreent O(N^4) (Dimethylether TZVP: 100 von 155 s); keine Hessian-Datei; K-Kr ungetestet; Entscheidung, ob `analytic` für `hf` Default wird. [docs/QM_HF_HESSIAN.md](docs/QM_HF_HESSIAN.md)

- **Native QM, nächste Basis-Stufe** (Nov 2026): H-Rn mit s-g und def2-ECP laufen (Stufe 4), hf-3c H-Rn (Stufe 5a); offen:
  ECP auf ROCm/Vulkan und das Atom-ECP der Startdichte (CUDA-ECP seit Nov 4 2026, [4.6](docs/QM_GPU_ROADMAP.md#46-ecp-matrix-and-ecp-gradient-on-the-device-nov-2026); Hg-TZVP liegt im Sicherheitsband, CPU-Ordnung); otool_gcp-Gradientenfehler (He/Ne-Paare, Exponenten < 0.1) gegen ORCA-EnGrad nicht isoliert; f/g-Generic-Kern der CUDA-Direkt-J/K langsam (H2O QZVPP 75 % der Kernzeit, [6b](docs/QM_GPU_ROADMAP.md#45-f-and-g-shells-on-the-device-nov-2026-stage-6b)), RI-Gradient mit Aux-h auf der GPU; CPU-f/g-Rest (Nov 2026, [CPU f/g](docs/NATIVE_QM_IMPLEMENTATION.md#cpu-fg-speed-nov-4-2026)): SCF-Digest der direkten J/K und die s/p/d-Klassen dominieren das Koffein-TZVP-SCF, unverändert (Bitgleichheit); XeF2: PySCF weicht
  1.6e-6 Eh von curcuma/ORCA ab, ungeklärt. [Stufe 4](docs/NATIVE_QM_IMPLEMENTATION.md#stage-4-elements-beyond-ne-and-def2-ecp-nov-1-2026)
- **Native QM offene Schale, Rest** (2026-11-03, Stufen 5b/6a): UHF/UKS laufen (hf, hf-3c, lda, pbe, b3lyp; CUDA ohne SCF-Schleife); offen: device-residente
  UHF-Schleife (gezählt `qm_uhf_scf`), Zwei-Dichten-RI-JK-Kern, UKS mit AO-Screening, inkrementelle direkte Fock-Builds, ROHF, spinpolarisierte Meta-GGAs,
  UMP2/UCCSD/UHF-Doppelhybride, Broken-Symmetry, ROCm/Vulkan. [Stufe 5b](docs/NATIVE_QM_IMPLEMENTATION.md#stage-5b-open-shell-uhf-and-uks-nov-2-2026), [6a](docs/QM_GPU_ROADMAP.md#44-open-shell-uhf-and-uks-on-the-device-nov-2026-stage-6a)
- **Doppelhybride, GPU-Rest** (2026-10-31): im GPU-Gradienten bleiben die
  PT2-Zwischengrößen (RI-/kanonische Amplituden, Lagrangian, Z-Vektor-Algebra) Host-Code, gezählt als `qm_dh_grad_pt2` (`-gpu_strict
  true` endet beim Gradienten mit Exit 3); ROCm/Vulkan fehlen. [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md) Stufe 3
- **Integral-direkte Host-J/K nicht wiederholbar** (2026-10-31): `DirectJK::build` summiert die Thread-Teilmatrizen in `omp critical`
  (Reihenfolge zufällig): zweimal dieselbe Anwendung weicht ab 4 Threads um ~3e-16 ab (1 Thread bitgleich), damit vermutlich auch direkte SCF/Gradienten (nicht gemessen). Feste Reduktion? [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md) Stufe 3, Z-Vektor-Befund
- **Doppelhybrid-Gradient, Rest** (2026-10-31): mit `-qm.ri j|jk` im KS-SCF ein Fehler (PT2-Antwort zur RI-SCF fehlt); RI-PT2-Gradient
  hält n²·naux im Speicher (B für alle MO-Paare); `-md`/Hessian nicht getestet. [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md)
- **Meta-GGA, offen nach Stufe 3** (2026-10-30): offene Schale, r2SCAN/TPSSh, SCAN-taugliche Gitter; Device-XC nur 1,7-2x schneller als 8 CPU-Threads
  (FP64-GEMMs): τ aus ∂φ C_occ statt ∂φ P (~5x weniger FLOPs im X-Schritt) prüfen. [WP11](docs/DFT_ROADMAP/WP11_meta_gga.md)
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

- **Code-Schulden aus dem Debt-Bericht** (2026-11-14, [docs/debt_2026-11/CODE.md](docs/debt_2026-11/CODE.md), nicht angefasst): zwei GFN-FF-EEQ-Pfade, einer unregistriert (H3); funktionslokale `static`-Zähler in Rechencode (H4); Riesenfunktionen und Dateigrößen (M9, M10); CUDA/ROCm-Copy-Paste und doppelte CPU-Zahlenroutinen (M11, M12);
  zwei abstrakte Basisklassen (M13); 809 `std::cout`/`cerr` am Logger vorbei (M14); 107 `getenv`-Schalter (M15); `exit()` in Bibliothekscode (M16); statische JSON-Defaults in weiteren Headern (M17).
- **Build und Doku aus dem Debt-Bericht** ([docs/debt_2026-11/BUILD_DOCS.md](docs/debt_2026-11/BUILD_DOCS.md), nicht angefasst): `curcuma_cap` kompiliert 38 Dateien ein zweites Mal (M1); ungenutzte Compile-Definitionen, `-g` in jedem Build-Typ, PCH nur teilweise wirksam, ungepinnte Abhängigkeiten (M3 bis M6); Doku-Drift; `-dipole`-Ausgabe wiederherstellen (Punkt 14).
- **Nicht verifiziert nach dem Debt-Branch** (2026-11-14): Builds mit `USE_TBLITE`, `USE_D3`, `USE_GFNFF`, `USE_XTB`, `USE_ULYSSES`, CUDA, ROCm, Vulkan; gfn1/gfn2-Regression (MOR41 nur `uff` und `gfnff`); `ctest` mit `-DCURCUMA_UNICODE_OUTPUT=ON`; Casino hat keinen Test.

- **NEB-MD nach PR #16** (2026-11-14): Nicht geprüft: PLUMED-Korrektur (Vorzeichen, `kB*T`) im Build, GPU, ROCm; NEB-MD nur auf Ethan mit GFN-FF validiert; `nebmd.cpp` hat Funktionen bis 465 Zeilen und `CoutSuppress` (tauscht `std::cout.rdbuf`).
- **Wellenfunktions-Datei, Rest** (docs/WAVEFUNCTION_IO.md): ROCm, Molden/wfn-Export mit Prüfung C^T S C, ctest, NDDO/EHT,
  Beta-Orbitale, Einlesen in qurcuma, Schutz gegen gleichzeitiges Schreiben (Batch, Hessian).

## 6. Entscheidungen und Fragen

Code-gebundene Entscheidungen, die bei Ihnen liegen. Fachliche Fragen und Projektstatus stehen im Vault und sind nur verlinkt.

- Branch `feature/nebmd-path-sampling` nach master mergen? (enthält überwiegend Master-Arbeit; `/pre-merge-check` fällig.) NEB-MD-Status: Vault `Projekte/curcuma NEB-MD Pfad-Sampling`.
- `RESOURCE_LOCK "gpu"` für die 32 `sqm_val_rocm_*`-Tests (`test_cases/sqm_reference/CMakeLists.txt`, die einzigen ROCm-Tests ohne Sperre), damit `ctest -j` sie nicht neben anderen rocSOLVER-Tests startet? Vorher/Nachher-Unterschied war nicht messbar ([docs/ROCM_PARITY_N.md](docs/ROCM_PARITY_N.md)).
- ROCm/CUDA mit Zelle und `-gfnff.gpu_periodic true`: eine vom Wrapper verweigerte Kombination endet mit Fehler statt gezähltem CPU-Rückfall (`MethodFactory::periodicCellNeedsCpu` prüft das Backend nicht); so lassen oder Rückfall? ([docs/ROCM_PARITY_A2.md](docs/ROCM_PARITY_A2.md))
- ROCm periodisch: S/H0 per Schalenpaar-Kernel (Standard seit 25. Nov. 2026, [docs/ROCM_PARITY_INTS.md](docs/ROCM_PARITY_INTS.md)), 216 H2O GFN1 Setup 235 statt 405 ms Host (n = 3); offen: GFN2-Multipol-Kernel noch pro AO-Paar, kein CUDA-Gegenstück, kleine Zellen GFN1 0,03-0,05 s Wandzeit hinter dem Host (nicht verfolgt).
- `-scf_pseudo_diag` ist auf ROCm seit 25. Nov. 2026 Standard (Betreiberentscheidung). Offen: nur drei periodische Wasserboxen (216/432 H2O) gemessen; mit `-scf_precond frag` +1 bis +2 Iterationen (WP7, [docs/ROCM_RESIDENT_LOOP_WP.md](docs/ROCM_RESIDENT_LOOP_WP.md)); Ausschalten mit `-scf_pseudo_diag false`.
- `-scf_pseudo_diag` als Standard einschalten? (Messungen sprechen dafür, Abschnitt 2.)
- `-qm.scf_guess_idempotent auto` (2026-11-23): seit dem Fix nur HF mit RI-JK; Kohn-Sham ausgeschlossen (b3lyp RI-JK aaa-bglc 25 -> 14 Iterationen, cluster197 ohne Konvergenz -> 25). Offen, nicht entschieden: HF verliert auf cluster197 ebenfalls (22 statt 16 Iterationen, +21 % Wand), gewinnt auf aaa-bglc 8 %; `auto` fuer HF behalten, abschalten oder an die Besetzungsluecke am Schnitt koppeln? Umgehung: `-qm.scf_guess_idempotent false`. [docs/QM_B3LYP_RI_CONVERGENCE_2026-11.md](docs/QM_B3LYP_RI_CONVERGENCE_2026-11.md)
- `USE_BLAS` ist in `CMakeLists.txt` per Default OFF (2026-11-19): ein Build nur mit `BLA_VENDOR`/`MKLROOT` linkt MKL, Eigen ruft es aber nie auf (RI-JK C32H66 2240 statt 1150 ms/Aufbau, J/K-Bits hängen von der Threadzahl ab). Default ON, wenn BLAS gefunden wird, oder Warnung beim Konfigurieren? [docs/QM_RI_COLCOMPACT_2026-11.md](docs/QM_RI_COLCOMPACT_2026-11.md)
- `-scf_precond_guard`: Vorgabe `g2:4:best` kostet auf dem unrelaxierten 599-Atom-Cluster bei 8 Threads 4 Iterationen gegen `none` (Kriterium war <= 3);
  über 5 Threadzahlen liegt frag (55-62) unter none (58-138). Varianten streuen 58-109, eine konvergiert nicht. Vorgabe behalten? [docs/SCF_PRECOND.md](docs/SCF_PRECOND.md)
- `eeq_ewald_dense_max_atoms` (1000) senken? Matrixfreies pcg ist bei 900 Atomen 7,2 statt 84 ms (300 Atome: 1,5 statt 16 ms), liefert aber nur `eeq_ewald_tol`-Genauigkeit statt exakt; die kleinen pbc-Tests laufen heute dicht (WP-Doku P1).
- Doppelhybride (WP12): `dsd-pbeb95` ohne Dispersion fehlt, weil ORCA 6.1 (0,70 HF / 0,52 B95) und Psi4 (0,69 / 0,54) verschiedene
  Parameter nennen (Paper Kozuch/Martin 2013 nicht gelesen). Seit 2026-10-31 rechnet `revdsd-pbep86` per Default auf VWN5-P86 mit den
  PZ81-Fitparametern (wie ORCA `revDSD-PBEP86/2021`); eigene Zeile mit Mehtas VWN5-Satz (0,4200 / 0,6090 / 0,0476) anlegen? [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md)
- D4 für Doppelhybride (WP12 Stufe 4): DSD-BLYP/-PBEP86/-PBEB95-D4 fehlen (zu welchem DSD-XC/PT2-Satz gehören dftd4s s6 0,54/0,47/0,54?);
  `revdsd-pbep86-d4` nimmt a2 4,201 (Paper), ORCA 4,2014 (bis 2,4e-6 Eh); VWN5-Satz von Mehta (s6 0,5850, a1 0,370, a2 4,183) anlegen? [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md)
- Doppelhybrid-Gradient auf der GPU (WP12 Stufe 3): die Host-PT2-Zwischengrößen zählen als Fallback `qm_dh_grad_pt2`, der MP2-Gradient
  zählt seine Host-Amplituden nicht; zählen lassen (heute: `-gpu_strict true` + DH-Gradient = Exit 3) oder wie MP2 behandeln? [WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md)
- `shouldUpdateHBXB()` korrigieren und damit von der Fortran-Referenz abweichen, oder als Referenzeigenschaft belassen?
- UFF-/QMDFF-Gradient reparieren (Stand: "erstmal nicht")?
- GPU-Bitgleichheit angehen (Sammel-Kernel statt `atomicAdd`) oder bei Ensemblevergleichen bleiben?
- Defaults je Modul für `verbosity`, `threads`, `method`, `charge`, `spin` (Casino-Verbosity 2, Opt 1, Trajektorienanalyse 2): ein Wert aus `global` für alle (ändert Ausgaben) oder die Modul-Vorgaben behalten? ([PARAMS.md](docs/debt_2026-11/PARAMS.md) M3)
- ConfScan: `-method` ist die Alignment-Methode (`confscan.h`, `rmsd.h`), die Energiemethode heißt `energy_method` und ist kein PARAM; `-method gfn2` wird dort als ungültiger Alignment-Name gemeldet (H2). `energy_method` als PARAM einführen und `-method` dafür auswerten?
- `lbfgs_max_line_search` (gemessen 2026-11-14, `scripts/lbfgs_linesearch_grid.py`): 2 stammt aus dem Legacy-`CurcumaOpt` (`LBFGS_ls_iter`), `LBFGSppOptimizer` bekam es am 2026-04-01 (`35afc6ed`), das Registry-PARAM am 2026-04-14 den Default 20 (`3ac3584e`); `-opt` läuft seitdem mit 20. 27 Kombinationen (gfnff 14, gfn1 6, gfn2 7; 8 bis 231 Atome, davon 5 gestörte Starts), Werte 2/3/5/20:
  2 macht in 19 von 27 keinen einzigen Schritt und konvergiert nie, wo 20 scheitert; 3 scheitert in 10; 5 und 20 sind gleich (0 Unterschiede im Konvergieren, größte Energiedifferenz 1e-4 Eh). Nicht verwertbar: `uff` (Gradient, siehe oben), `pm3` und `gfn2` auf dem 117-Atom-System (leere Tabelle bei jedem Wert, Ursache nicht untersucht), 1410-Atom-Kette (300 Schritte, alle gleich).
  Auf `devel/methods` bekommen ConfSearch, ConfGen, MD-Voroptimierung, Docking, PolymerBuild und RMSDTraj den Wert 2 (aus dem Code gelesen, nicht beobachtet); hier gilt überall 20, Test `optimizer_default_layers`. Bei 20 bleiben (Empfehlung) und `devel/methods` informieren?
- Vault, fachliche Fragen: `Offene Fragen/` ("Valenzanteil im reaktiven GFN-FF", "Veraltete C6-Dispersion und Paarlisten in inaktiven Topologie-Ecken",
  "Lücke zwischen GFN2-xTB und Doppelhybrid-Methoden schließen", "RRHO-Näherung durch MD ... ersetzen", "Ladungsplatzierung bei geladenen Mehrfragment-Systemen in GFN-FF - was ist physikalisch besser", Known Issue #31).
- Vault, Projektstatus: `Projekte/curcuma rev-gfnff`, `curcuma GPU-Backends`, `curcuma Native QM auf der GPU`, `curcuma Schwarz-Ansätze für QM-Matrizen`, `curcuma MD-Stabilität großer Systeme`, `curcuma ConfSearch Weiterentwicklung`,
  `curcuma GFN-FF Transitionsmetalle (MOR41)`, `curcuma Reaktives GFN-FF (react-Topologie)`, `curcuma Konformerenfilter (reorder_paper)`.

- **Parameter-Routing, Rest** (2026-11-14, [docs/debt_2026-11/PARAMS.md](docs/debt_2026-11/PARAMS.md)): erledigt sind H1 bis H7 ohne H2, M1/M7/M8/M9, L1 bis L8 (Warnungen statt Fehler für unbekannte Schlüssel, Werte außerhalb `enum`/`min`/`max` und Typfehler); Modul `global`, Golden-Test `cli_parser_golden` (24 Fälle).
  Offen: Globals in nur einer Kopie (rund 158 Leser, je Capability migrieren), M2 (Top-Level-Skalare im `ConfigManager`), `Json2KeyWord` (123 Aufrufe) und `MergeJson` in Capabilities, `Casino::LoadRestartInformation` ohne Aufrufer, Mehrfach-XYZ-`-opt` schreibt keine `.trj.xyz`.
- **Optimierer-Defaults** (2026-11-14): die Erkennung "Nutzerwert" für `-convergence_preset` vergleicht noch mit dem Default (`optimizer_factory.cpp`), ein explizit gleicher Wert wird verworfen; `OptimizerInterfaceJson` und Registry-Modul `opt` sind zwei Literale, die nur per Kommentar gleich gehalten werden.
- **Methodenhilfe: mehrdeutige flache Namen bei Methoden ohne Routing-Scope** (2026-10-31): `uff`, `cg`, `d3`/`d4`, ORCA haben im Methodenkatalog keinen `route_scope`, ein mehrdeutiger flacher Name bleibt dort im Befehlsmodul (Warnung); `gfnff` hat seit dem Merge von `feature/qm` nach `devel/methods` (2026-11-27) den Scope `gfnff` (Entscheidung aus `257e8e07`, `-method gfnff -solvent water` wirkt). Übrige Methoden: Entscheidung offen. [docs/METHODS_OVERVIEW.md](docs/METHODS_OVERVIEW.md)
- **Registrierte Parameter ohne Wirkung** (2026-10-31): `d3param.*`/`d4param.*` erreichen keine Methode (`-method uff-d3 -d3_s8 10` ändert die Energie nicht), `-d3 1`/`-d4 1` bei `uff` ebenso (Wasser, Benzol); `orca.cpcm_epsilon`, `orca.alpb_epsilon`, `d3param.d3_rs6`/`d3_rs8` haben keinen Leser (String-Suche). Entfernen oder anschließen? `method_catalog.cpp` (kUnclaimed)
- **Unread-Parameter-Warnung, Lücken** (2026-10-31): nur Kommandozeile (nicht `-import_config`), nur mit explizitem `-method`; nicht registrierte Altflags des Befehlsmoduls werden nicht bewertet; `-scf_damping` bei HF/KS in `scf_mode diis` wirkt nicht und warnt nicht (Tabelle: "differs"). [docs/METHODS_OVERVIEW.md](docs/METHODS_OVERVIEW.md)

## 7. Löschkandidaten

Am 2026-10-01 auf dem Branch `fix/remove-dead-code` entfernt: curcumaopt.cpp, `native_lbfgs_optimizer.*`, `optimisation/modern_optimizer_simple.*`, munkress_2.h,
vier ungenutzte `optimiser/*.h`, core/accuracy_profile.cpp (inkludierte einen nicht vorhandenen Header), `RMSDDriver::MolAlignLib()` und `Prepare*Template()`,
`D4Evaluator::launchGpuKernel()`, helpers/cli_test.cpp und gfnff_test.cpp, zwei untracked `.backup`-Dateien. Volle Testsuite danach: dieselben drei bekannten Ausfälle wie vorher.

Offen, Aufrufer vor dem Löschen erneut suchen:
- `src/capabilities/curcumaopt.h`: hält den PARAM-Block des Moduls `opt` (28 Parameter); die Klasse `CurcumaOpt` ist ohne Implementierung. Die Parameter müssen erst in ein anderes Header umziehen.
- `src/capabilities/rmsd/rmsd_costmatrix.*`, `rmsd_assignment.*` (`CostMatrixCalculator`, `MunkresAssignmentSolver`): kompiliert und von `rmsd_strategies.h` eingebunden, die Klassen selbst werden nirgends aufgerufen. Entscheidung nötig, ob die Strategien sie künftig nutzen sollen.
- Periodische CUDA-Vergleichskerne `k_d4_atm_pbc_w` (Token `triview`), `k_d4_dedq_pbc` (`dedq1`) und der k-Summen-Zweig des Multipol-Paarkerns (`mppair`) in `cuda/xtb_gpu_context.cu`: INACTIVE (2026-11-23), nur ueber `CURCUMA_PBC_GPU_HOST` erreichbar, von keinem Test benutzt; loeschen oder in `pbc_xtb_gpu_parity` vergleichen (Betreiber).
- dc6dcn-Skip-Pruefung (`FFWorkspaceGPU::shouldSkipDc6dcn()` in `cuda/ff_workspace_gpu.h`, hat keinen Aufrufer; ROCm fuehrt sie mit `CURCUMA_ROCM_LEAN_STEP=0` noch aus).
- Member-Funktionen ohne Aufrufer: Liste mit 215 sicheren Kandidaten ("kann weg"), 47 nur im eigenen Header benutzten und Bibliotheks-/GPU-Headern in `docs/debt_2026-11/DEAD_MEMBERS.md`, erzeugt von `scripts/find_dead_members.py`. Vor dem Löschen Build mit `USE_TBLITE`, `USE_D3`, `USE_GFNFF` und GPU prüfen.
- `test_cases/cli/*/run_test.sh` (81 getrackte Dateien) sind erzeugte Kopien mit altem `PROJECT_ROOT` (`claude_curcuma`); ctest benutzt die im Build erzeugten. Prüfen, ob sie aus git entfernt werden können (`.gitignore`).
- `xtb_cpscf` schlägt fehl (Gruppe C: H2 response 8.2e-5 gegen 1e-6, H2O/HCN isolation 1.7e-4/2.9e-4 gegen 1.5e-4); identisch im Stand vor dem Debt-Branch.
- INACTIVE (2026-11) occ-RI-K `-qm.ri_occ_threshold` (Default 0, `qm_ri.cpp` 4d `buildOccK`): gemessen nicht vorteilhaft (C16H34/def2-TZVP-SCF konvergiert nicht, bis C32H66 kein Netto-Gewinn), bleibt zur Transparenz/Reproduktion; `ctest -L qm_ri_occk`.
  Löschen oder neu angehen (in P lineare Trunkierung) nach Entscheidung des Betreibers ([docs/QM_RI_OCCK_2026-11.md](docs/QM_RI_OCCK_2026-11.md#code)).
- INACTIVE (2026-11-21) `-qm.ri_k_blocks atom` (Default `group`, `qm_ri.cpp` 4g, `makeColCompactTables` `shell_sub`): gemessen langsamer als `group` ((H2O)40, C32H66, C64H130; [docs/QM_RI_LOCALK_2026-11.md](docs/QM_RI_LOCALK_2026-11.md) 10.2), bleibt als Ausgangspunkt für ein Rang-Update mit Atomblöcken; `ctest -R qm_ri_localk_.*atom`.
- INACTIVE (2026-11) Q-Index-Kompression `-qm.ri_qcomp_threshold` (Default 0, `qm_ri.cpp` 4e `qcompProject`): gemessen nicht vorteilhaft (0-3 % weniger Zeilen bei ~1e-7 Eh, Setup 4-7x), bleibt zur Transparenz/Reproduktion;
  `ctest -L qm_ri_qcomp`; löschen nach Entscheidung des Betreibers ([docs/QM_RI_QCOMP_2026-11.md](docs/QM_RI_QCOMP_2026-11.md#code)).
- PARAM `gfnff.accuracy` (loose|normal|medium|high) bleibt: kein Leser bis jetzt, soll mit den Genauigkeitsprofilen (Eintrag oben) eine Bedeutung bekommen. Nicht entfernen; der Hilfetext sagt bis dahin "no effect".

- Restliche Tabellen-Duplikate: `d4_ncoord.cpp` (`rad`, `en`, verbatim cpp-d4, Pauling-EN gleich `element_tables.h` fuer Z <= 86) und die Device-Kopien in `cuda/`/`rocm/` (laden die Host-Tabellen, nicht geprueft); Konsolidierung nur mit GPU-Test.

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
- **GFN-FF Inversionsterm: Knick bei C3v-Ammoniak** (Known Issue #42): Ursache gefunden (Rollen der Nachbarn nach Abstandsrang, Rangwechsel bei Gleichstand; auch mit xtb-Sortierung), Referenzeigenschaft; Behebung nur durch Symmetrisieren des Terms (Abweichung). Test `structinv_ammonia_ideal_c3v_gfnff` behält die Ausnahme. [docs/GFNFF_ORDER_DEPENDENCE.md](docs/GFNFF_ORDER_DEPENDENCE.md).

