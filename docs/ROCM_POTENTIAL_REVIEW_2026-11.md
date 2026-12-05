# ROCm-Potential 2026-11: Gesamtbericht und Arbeitspakete

Stand: 2026-11-30, Branch `devel/methods`, HEAD `9007fcec`. Gegenstand: die ROCm/HIP-Pfade von GFN-FF und der nativen
GFN1/GFN2 (Ziel gfx1200 RX 9060 XT und gfx1150 Radeon 890M). Befunde mit Datei und Zeile:
[ROCM_POTENTIAL_FINDINGS_2026-11.md](ROCM_POTENTIAL_FINDINGS_2026-11.md) (Kennungen K#, F#, L#, S# wie dort).

🤖 Alle Befunde sind Codelesung und Dokumentenlage. Nichts wurde gebaut, nichts auf der GPU gemessen. Jede Wirkungsangabe
ist eine Schätzung, solange das zugehörige Arbeitspaket sie nicht gemessen hat. Die Kernelzeiten stammen aus einem
rocprofv3-Lauf vom 13.10.2026 (n = 1, vor WP9/WP10 und der Parity-Arbeit im November), die SQM-Zeiten überwiegend aus
Einzelläufen auf altem Stand.

Nachgelesen am Quelltext vor dem Schreiben (zwei Schlüsselaussagen): `setFp32ThresholdDevice` wird nur in
`xtb_gpu_method.cpp:1206` aufgerufen, ROCm bleibt bei 1e-3 (`xtb_native.h:2111`); Pseudo-Diagonalisierung ist auf ROCm
standardmäßig an (`xtb_hip_method.cpp:1209`), nur ihre FP64-Variante ist aus (`:1211`).

## 1. Lage in einem Absatz

- GFN-FF: Auf Kernel-Ebene ist ROCm stellenweise vor CUDA (uv-faktorisiertes D4, Kleinsystem-Modus, atomik-freie
  Gather). Auf Ablauf-Ebene ist CUDA vorn: die EEQ ist auf ROCm oberhalb 500 Atomen eine Gerätebarriere und überlappt nie
  mit der übrigen Arbeit (F1, F2, F7). Die Kernels selbst sind nie für gfx1200 abgestimmt (K5, K6, K16).
- SQM: Bei großen Systemen (> 1000 Atome) dominiert der FP64-Eigenlöser, Integrale, Fock und Mixer sind dort O(10 %). Die
  billigsten Hebel liegen in der SCF-Steuerung: FP32/FP64-Umschaltpunkt (S1) und FP64-Pseudo-Diagonalisierung (S2). Unter
  etwa 1000 Atomen ist die CPU schneller (`PERFORMANCE_TABLE.md:44-58`), dort zählen Latenz, Fixkosten und Batch.
- Zuverlässigkeit: der rocSOLVER-Fehler bei zweitem Prozess trifft den Standardpfad `sygvd` ohne Prüfung (L3) und den
  dichten EEQ-Pfad `dpotrf` mit einer schwachen Prüfung (F8).

## 2. Regeln für alle Arbeitspakete

- **Messregel**: Vergleiche alternierend (A/B/A/B), n >= 3, bei Streuung n >= 5; angegeben wird der Median und der
  schlechteste Fall über die Größenreihe, nicht eine Probe. Der Eintrag nennt Rechner, Karte, Commit, Dirty-Zustand und
  Befehl (Laborjournal im Vault, siehe Root-`CLAUDE.md`, Abschnitt Project Management).
- **Genauigkeitstor**: Jede Änderung, die einen Gradienten berührt, besteht das FD-Tor (`-dump_gradient` gegen zentrale
  Differenzen). Referenzvergleich gegen die CPU-Methode (`-gpu none`) und, für Defaults, `scripts/refset_regression.py`
  (MOR41/GMTKN55) mit zwei Binaries. `ctest -L structinv` für GFN-FF-Kernels.
- **Bitgleichheit**: Ist ein Paket als "ändert Bits" markiert, entscheidet der Betreiber vor dem Merge, ob das ROCm-Ergebnis
  gegenüber dem heutigen Stand wandern darf. Das Paket liefert die Zahl, die er dafür braucht (max. Abweichung der Energie
  und des Gradienten gegen die CPU, vorher und nachher).
- **Schalter zuerst**: Verhaltensänderungen kommen hinter einen Schalter, der Default wechselt erst nach der Messung.
- **Messrechner**: Alle Messungen brauchen den Rechner mit der ROCm-Karte. Ohne GPU lassen sich P0b, P1, P6 (nur der
  Ressourcenbericht) und die Codeteile der anderen Pakete bearbeiten.
- **Arbeitsteilung** (Vorschlag, nach `~/.claude/CLAUDE.md`): Messkampagnen und Tabellenpflege an Sonnet-Subagenten;
  abgegrenzte Kernel-Umbauten an Opus-Subagenten; Diagnose unerwarteter Messwerte und Zahlenentscheidungen in der
  Hauptsession.
- Ein abgeschlossenes Paket entfernt seinen TODO-Eintrag, bekommt eine Zeile in `AIChangelog.md` und trägt hier den
  Status nach.

## 3. Arbeitspakete

Hebel und Aufwand sind Schätzungen aus den Gutachten. Status: OFFEN für alle Pakete.

| WP | Inhalt | Befunde | Voraussetzung | Ändert Bits | Hebel | Aufwand |
|---|---|---|---|---|---|---|
| P0 | Messbasis: Phasenprofiler, Ressourcenbericht, Referenzprofil am HEAD | S12, K5, K6, K16, K1 | nur a: kein Rechner | nein | Voraussetzung | klein |
| P1 | Dokumentations-Schulden bereinigen | L11, S24, F6, F-17, siehe 3.2 | P1b nach P0a | nein | niedrig | klein |
| P2 | SQM-SCF-Steuerung: Umschaltpunkt, FP64-Pseudo, Dichte | S1, S2, S3, S4, L1, L2, L4 | P0 | ja | hoch | klein bis mittel |
| P3 | Zuverlässigkeit rocSOLVER und Geräte-Syncs | L3, F8, S5, S6, S7 | P0c | nein | Korrektheit | klein bis mittel |
| P4 | GFN-FF Stream-Überlappung der EEQ | F1, F2, F7, F4, F5 | P0c | nein bis ja | hoch (groß) | mittel |
| P5 | GFN-FF Kernels Coulomb und D4 | K1, K3, K4, K2 | P0c | ja | hoch | mittel |
| P6 | GFN-FF Occupancy und Launch-Bounds | K5, K6, K16, K13 | P0b | ja (Codegen) | mittel | klein |
| P7 | Kleine Systeme, Batch, Fixkosten | F11, F17, F3, S10, S11, S8 | P0, P3 | teils | hoch (Durchsatz) | mittel bis hoch |
| P8 | Wave64 und CDNA | K10, S19 | Entscheidung Betreiber | nein | Portabilität | klein, dann hoch |
| P9 | Speicher und Systemgröße | F9, F10, F15, S20, L8 | P0 | nein | Größe | klein bis mittel |
| P10 | SQM-Kernels für große MD/Opt | S13 bis S18 | P0a | teils | niedrig bis mittel | mittel |
| P11 | FP64-GEMM-Emulation und Teilspektrum (nur Benchmarks) | L5, L7 | P2 | nein | hoch bei nao >= 6000 | hoch |
| P12 | Rückstellung: Strukturumbauten | K7, K9, K11, K12, K14, K15, F12 bis F14, F16, F18 bis F21, S9, S21 bis S23 | je eigene Messung | je | je | je |

### 3.1 P0: Messbasis

- **P0a Phasenprofiler auf ROCm** (S12): Gegenstück zu `CURCUMA_GPU_PROFILE` der CUDA-Seite
  (`cuda/xtb_gpu_context.cu:354-365`, Marken ab `:11539`). Stream-synchronisierte Phasentabelle je SCF-Iteration, nur
  aktiv mit Umgebungsvariable. Ohne GPU schreibbar, Abnahme auf dem Rechner.
- **P0b Ressourcenbericht** ohne GPU: `hipcc -Rpass-analysis=kernel-resource-usage` (oder `--save-temps`) für alle
  Kernels beider Pfade: VGPR, LDS, Spills, Occupancy. Tabelle als Dokument; entscheidet P6.
- **P0c Referenzprofil am HEAD**: rocprofv3 für GFN-FF bei 1410, 2910, 6200 und 7320 Atomen (n >= 5) und für SQM auf
  peo201-chain, peo201-water500, PR24, caffeine (n >= 3). Ersetzt die Zahlen vom 13.10.2026 als Basis aller Vergleiche.
  Enthält die Zeitleiste GPU-Leerlauf gegen Wandzeit je Schritt für P4.
- Abnahme: ein Dokument mit den Tabellen und dem Befehl je Zeile, ohne Codeänderung am Rechenpfad.

### 3.2 P1: Dokumentations-Schulden (Stale Truth)

- G2-13 (`-scf_mixed_precision false` auf ROCm ignoriert) prüfen: caffeine gfn2 `-gpu rocm -scf_mixed_precision false
  -verbosity 3`, kein FP32-Schritt im Log; dann schließen in `TODO.md:98`, `MULTI_GPU_GAPS.md:53`,
  `KNOWN_ISSUES_ARCHIVE.md:92` und Root-`CLAUDE.md` (Open Items). Zwei Gutachten sahen es unabhängig als erledigt
  (Hypothese bis zum Lauf).
- Pseudo-Diagonalisierung "default off" in `GPU_PARITY_CUDA_ROCM.md:20,93` und `ROCM_RESIDENT_LOOP_WP.md:273`: Code ist an.
- `ROCM_GFN_POTENTIAL_2026-10-14.md:140` (`-gpu auto`, seit 26.10.2026 entfernt).
- `GPU_TUNING.md:209` (HB-Detektion "CUDA only") und `:222` (EEQ-Löser auf ROCm), `gfnff_hip_method.h:69-70` ("no CN
  virial kernel"), `ROCM_HOST_PARTS_2026-10-17.md:39` (Topologie nach 0,5 Bohr gilt nicht für `topology_mode constant`),
  Kommentar `gfnff_rocm.hip:13442` (Snapshot-Puffer).
- F-17 (`MULTI_GPU_GAPS.md:313`): erst nach dem Wave64-Test aus P8 ändern.
- Abnahme: `scripts/check_docs.py` grün; jede geänderte Aussage gegen den Code belegt (Datei und Zeile im Commit-Text).

### 3.3 P2: SQM-SCF-Steuerung

Reihenfolge und Zusammenhang: S1 und S2 wirken zusammen, weil FP32-Pseudo-Schritte nur in der FP32-Phase laufen
(`xtb_hip_context.hip:4236`) und ein späterer Umschaltpunkt diese Phase verlängert. Deshalb eine Messkampagne mit
Faktorplan (Umschaltpunkt 1e-3 und `max(1e-5, scf_threshold)` gegen `scf_pseudo_diag_fp64` an/aus), nicht zwei getrennte.

- Umschaltpunkt: `setFp32ThresholdDevice(std::max(1.0e-5, xtb->scfConvergenceLimit()))` wie `xtb_gpu_method.cpp:1205-1206`,
  hinter `scf_fp32_threshold`/`fp32_threshold` (wie dort). Die Wächter gegen falsche Fixpunkte
  (`xtb_native.cpp:1243-1299`) müssen mitgeprüft werden: MOR41-Auswahl plus ein großes System.
- Zusatzschritte, jeder einzeln messen: Dichte per `dsyrk` (S4, 94 gegen 49 ms je Schritt auf altem Stand) und Dichte in
  FP32 in FP32-Schritten (S3).
- Messreihe: peo201-chain, peo201-water500, MOR41-Auswahl, gfn1 und gfn2, `-sp -dump_gradient`, dann PR24 MD auf
  Energieerhaltung. Alternierend, n >= 3.
- Abnahme: Wandzeit und Iterationszahl je Zelle, dE und dG gegen CPU (CUDA sah bei diesem Schritt den Gradienten von
  2.6e-6 auf 7.0e-6 Eh/A wandern, `xtb_gpu_method.cpp:1199-1200`: der Wert ist hier zu messen, nicht zu übernehmen), Opt- und
  MD-Lauf (das Repo-Dokument hat FP64-Pseudo nur im `-sp` geprüft, `ROCM_RESIDENT_LOOP_WP.md:315`), `refset_regression.py`.
  Betreiberentscheidung: Default-Wechsel.

### 3.4 P3: Zuverlässigkeit rocSOLVER und Geräte-Syncs

- L3/S5: Konkurrenztest (4 Prozesse, caffeine, 145 Geometrien; `scripts/rocsolver_concurrency_check`-Verfahren aus
  `ROCM_PARITY_N.md`) mit gecachtem Faktor plus `factorCheck` gegen den Standardpfad `sygvd`: falsche Energien je 8700
  zählen. Wenn der Cache-Pfad nicht schlechter ist, kommt der Cache als Default zur Entscheidung (auf altem Stand 14.18 auf
  12.85 s, n = 3; bei n = 6222 ist die `trmm`-Variante langsamer, 1139 gegen 993 ms, also L^-1 nach Größe).
- F8: dichter EEQ-Pfad (129 bis 499 Atome): ein FP64-Matvec |b - A q| nach `dpotrf`, wie im PPCG-Pfad. GFN-FF-MD 200 bis
  450 Atome unter rocSOLVER-Last eines zweiten Prozesses, md5 je Schritt, n = 20.
- S6, S7: `hipDeviceSynchronize()` nach jedem Eigensolve (`xtb_hip_context.hip:2917,2967,3519,5661`) auf
  `hipStreamSynchronize(stream)` umstellen; zuerst prüfen, ob der rocSOLVER-Fehler auch zwischen Streams eines Prozesses
  auftritt (Variante des Konkurrenztests mit 4 Threads und Streams in einem Prozess). Das ist Voraussetzung für jeden
  Betrieb mit `-gpu_workers_per_device > 1`.
- Abnahme: Fehlerraten mit n und Konfidenz, nicht "trat nicht auf".

### 3.5 P4: GFN-FF Stream-Überlappung

- F1: Einordnung der PPCG per Event auf dem Eingabe-Puffer statt blockierendem `hipMemcpy` auf dem Null-Stream
  (`eeq_solver_hip.hiph:2422-2427`), CUDA-Verfahren als Vorlage; die Workspace-Streams sind blockierend angelegt
  (`gfnff_rocm.hip:10065-10068`), das Verhalten gegenüber dem Null-Stream muss mit einem Mikrotest belegt werden.
- F2: `launchDispersionGradientEarly` ohne `single_stream`-Bedingung (`gfnff_rocm.hip:14373-14379`), F7: hohe
  Stream-Priorität für die EEQ (`eeq_solver_hip.hiph:866` gegen `:1569`). F2 und F7 bringen einzeln nichts, solange F1 die
  Barriere hält.
- F4 (Fragmentladungen je Topologie einmal hochladen, Ladungsprüfung als Geräte-Flag) und F5 (Host-Test der Verschiebung
  für alle Größen) sind kleine Latenzgewinne im selben Bereich.
- Abnahme: MD 200 Schritte auf peo201x2-water1500 und urea400-water1000, ms/Schritt alternierend n >= 3, GPU-Leerlauf in der
  rocprofv3-Zeitleiste vorher und nachher, md5 von Energie und Gradient gegen die Basis (Reihenfolge der Summen im
  Fixed-Point-Modus bleibt gleich, zu belegen).

### 3.6 P5: GFN-FF Kernels Coulomb und D4

- K1: Fernfeld mit `rsqrt` und zwei Multiplikationen statt `sqrt` und drei FP64-Divisionen
  (`gfnff_rocm.hip:1333-1349`, `:1370-1387`; Vorlage `cuda/gfnff_kernels.cu:684-697`). Kernel 9,75 ms von 38,3 ms (n = 1,
  alter Stand). Ändert Bits. Begründung der heutigen Form: `ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md:72-73`.
- K3 und K4 als ein D4-Prototyp: Halbliste (nur Partner p > a) mit Registersumme und `fix_add` für den Partner; die vier
  indirekten Paarparameter (`csr_pairidx`) aus Konstante, Elementpaar-Tabelle und `zeta_i*zeta_j`. Voraussetzung für K4:
  Symmetrie der Tabellen (i,j) gegen (j,i) bitweise belegt auf MOR41/GMTKN55.
- K2 (Tile-Paarliste statt vollem Gitter) nur, wenn die Messung die leeren Workgroups als Kostenpunkt zeigt.
- Abnahme: je Kernel rocprofv3 bei 6200 und 7320 Atomen, n >= 5, Median; Energie und Gradient gegen CPU; FD-Tor;
  `ctest -L structinv`. Die Abweichung gegen den heutigen ROCm-Stand wird als Zahl ausgewiesen, der Betreiber entscheidet.

### 3.7 P6: GFN-FF Occupancy und Launch-Bounds

- Erst P0b. Dann: Gather-Kernels mit 64 Lanes starten, aber 6 bis 8 KB LDS für 256 Lanes reservieren
  (`gfnff_rocm.hip:720-731`, `:987-997`, `:616-627`): Wave-Shuffle plus kleiner LDS-Puffer (K5). `__launch_bounds__(512, 2)`
  bedeutet auf HIP `amdgpu_waves_per_eu(2)` (K6, `gfnff_kernels_hip.h:24-34`); `k_dispersion_gather_uv`
  (`gfnff_rocm.hip:647`) hat keine Bounds. `-O3` gegen `-O2` (K16, `CMakeLists.txt:1430,1458`), `__constant__`-Tabellen mit
  nicht-uniformem Index (K13).
- Jede Codegen-Änderung verschiebt Bits (Trap in `ff_methods/CLAUDE.md`, "ROCm B2/L1"): Messung je Änderung einzeln.
- Abnahme: VGPR, LDS, Spills und Occupancy vor und nach; Kernelzeit n >= 5.

### 3.8 P7: Kleine Systeme, Batch, Fixkosten

- F11 ohne Codeänderung zuerst: MD 200 Schritte bei 150, 300, 450, 600 Atomen mit `-eeq_solver.eeq_ppcg_min_atoms 100`
  gegen Standard sowie `CURCUMA_ROCM_SINGLE_STREAM=1` bei 600 und 800 Atomen. Ergebnis ist eine Schwellentabelle.
- F17: Fixkosten von etwa 1,1 s je Prozess (`PERFORMANCE_TABLE.md:41-60`, n = 5) aufschlüsseln: Zeitstempel um `dlopen`,
  `hipInit`, `rocblas_create_handle`, erstes Kernel-Laden. Dazu Wiederverwendung von Workspace, rocBLAS-Handle und N^2-Matrix
  zwischen Molekülen im selben Prozess (`gfnff_gpu_method_impl.h:1068`); Messung mit 100 Konformeren.
- F3: Konvergenztest der CG nur alle m Iterationen oder Flag auf dem Gerät; ändert die Ladungen in den letzten Bits.
- S8, S10, S11: rocprofv3 auf PR24 (120 Atome; 35 bis 37 ms je GFN1-SCF-Iteration, 0,5 s je GFN2-MD-Schritt, Median aus 3)
  klärt, ob die Zeit in rocSOLVER-intern oder in Launches und Syncs liegt. Danach Entscheidung: hybrider Eigensolve (CPU
  LAPACK bei kleinem nao) oder Batch-Kontext (`rocsolver_dsygvd_strided_batched`, `dsyevj_batched` sind installiert,
  `core/gpu_device_pool.h:16-31` baut je Worker einen eigenen Kontext). Architekturänderung, daher Betreiberentscheidung.
- Abnahme: Durchsatz Moleküle je Sekunde für Konformerensätze mit 24 bis 120 Atomen; Energien gegen CPU.

### 3.9 P8: Wave64 und CDNA

- K10: Testbuild für gfx1200 mit `-mwavefrontsize64` und `ctest -R "gfnff.*rocm"`. Die Blockreduktionen
  (`gfnff_rocm.hip:171-259`, `:346-368`) sind nach Lesung wave64-tauglich. Danach F-17 anpassen.
- S19: Die Periodik-Kernels nehmen 32 Lanes fest an (`xtb_hip_periodic_kernels.hiph:12,47-52,69-70,97`), `CMakeLists.txt:1366-1377`
  lehnt Nicht-RDNA ab. CDNA hat volle FP64-Rate; dort ändert sich die Kostenbilanz von P2, P11 und der Gather-Kernels (native
  FP64-Atomics machen sie überflüssig).
- **Betreiberentscheidung vor dem Ausbau**: sind CDNA-Karten ein Ziel? Ohne Ja bleibt P8 beim Wave64-Test.

### 3.10 P9: Speicher und Systemgröße

- F10: `d_A.alloc(static_cast<size_t>(N) * N)` landet in `CudaBuffer::alloc(int)` (`gfnff_soa.h:66-79`); für N > 46340
  still ohne Speicher. Test `EEQSolverHip(46341)` muss werfen; `size_t`-Variante von `alloc`. Auf CUDA gleich
  (`cuda/eeq_solver_gpu.cu:536`).
- F9: N^2-FP64-Matrix nur auf Pfaden allozieren, die sie lesen (`eeq_solver_hip.hiph:511`).
- S20, L8: `-gpu_sparse_integrals auto` als ROCm-Default wie CUDA, nach Zeitvergleich dicht gegen `auto` auf peo201-chain und
  peo201-water500 (A7 maß nur Genauigkeit) und VRAM-Peak je Pufferklasse. Auf dem Host lief 7320 Atome gfn2 in den
  OOM-Killer (48 GB, `PERFORMANCE_TABLE.md:39`): getrennt zu betrachten.
- F15: Skalierung des O(N^2)-Listenaufbaus auf dem Gerät bei 7320, 15000 und 30000 Atomen (log-log-Steigung).

### 3.11 P10: SQM-Kernels für große MD/Opt

Alle Funde S13 bis S18 sind unvermessen und auf beiden Backends gleich aufgebaut. Erst nach P0a (Phasentabelle). Reihenfolge
nach gemessenem Anteil: Integrale ohne Distanz-Screening (S16, Setup 793 ms je Geometrie auf peo201-chain), Gradient
Pulay über nao^2 (S17), D4-ATM mit `sqrt`/`pow` in der Tripelschleife (S18, 0,36 s je Geometrie), Momente nicht koalesziert
(S13), transponierte Lesezugriffe im Fock-Multipolterm (S14), `k_popband` und Ein-Thread-Summen (S15).
Abnahme: S/H0 bitgleich gegen die Basis (oder Abweichung als Zahl), Energie und Gradient gegen CPU, FD-Tor.

### 3.12 P11: FP64-GEMM-Emulation und Teilspektrum

Nur Standalone-Benchmarks, kein Eingriff in den SCF-Pfad: (a) Ozaki-artige FP64-GEMM aus mehreren `rocblas_sgemm`
(16 mal die FP64-Rate auf gfx1200) bei n = 3222 und 6222: Zeit und maximaler relativer Fehler gegen `rocblas_dgemm`;
(b) Teilspektrum (`syevx`-Typ) gegen `syevd` für die untersten ncol Eigenpaare, FP32 und FP64; Verfügbarkeit der Routine in
ROCm 7.2.4 ist ungeprüft. Erst bei positivem Ergebnis ein Verfeinerungs-Prototyp (CUDA-Vorbild `selectEigenStrategy`,
`cuda/xtb_gpu_context.cu:6457-6495`). Die vorhandenen Messungen schließen Jacobi (`syevdj` 80 s bei n = 6222),
FP64-Purification, LOBPCG und einen Multi-Device-Eigenlöser auf einer Karte aus (`sqm_linalg`, Abschnitt 4 des Anhangs).

### 3.13 P12: Rückstellung

Befunde mit kleinem erwartetem Hebel oder großem Umbau, jeweils erst nach einer eigenen Messung zu planen:
EEQ und Coulomb aus derselben Matrix (K7) und matrixfreie FP32-Matvec (K9), Bonded-Atomics (K11), doppelte CN-Auswertung
(K12), Koordinatenlayout (K14), Mixed-Precision-Kernels (K15, aus, nicht empfohlen), ALPB und geladene Mehrfragment-Systeme
auf dem Gerät und frühe CPU-Entscheidung (F12), HB/XB- und D4-Refresh auf dem Host (F13, F14), Integrator und Thermostat
auf dem Gerät (F16), Multi-GPU-Hänger mit vier Teilnehmern (F18, braucht zweite Karte), APU-Zero-Copy (F19), NPT-Host-CG
(F20), Fixpunkt-Launches (F21), hipGraph (F6, auf beiden Backends tot; Code entfernen oder auf gfx1200 testen), Phasen- und
Batch-Strukturen im SQM (S9, S21 bis S23).

## 4. Reihenfolge

1. **P0** (Messbasis) und **P1** (Doku-Schulden) zuerst; P0b und P1 ohne GPU.
2. **P2** und **P3** parallel auf dem Messrechner: P2 für die Rechenzeit, P3 für die Korrektheit; P3 vor jedem Betrieb mit
   mehreren Workern je GPU.
3. **P4**, danach neu profilieren, dann **P5** und **P6**. Die Reihenfolge ist wegen der Überlappung nötig: Verdeckt P4 einen
   Teil der D4-Zeit, schrumpft der Gewinn von K3.
4. **P7** nach der Messung auf PR24; **P9** unabhängig; **P10** nach P0a; **P8** und **P11** nach Entscheidung
   beziehungsweise Benchmark.

## 5. Entscheidungen des Betreibers

- Darf sich das ROCm-Ergebnis in den letzten Bits ändern (K1, K3, K4, syrk, FP32-Dichte, F3, `-O3`)? Der alte Stand wird
  als Binary für `refset_regression.py` aufgehoben.
- Default-Wechsel nach Messung: Umschaltpunkt, FP64-Pseudo, gecachter Faktor und L^-1, `-gpu_sparse_integrals auto`.
- CDNA als Ziel (P8) und Batch-Kontext oder hybrider Eigensolve für kleine Systeme (P7).

## 6. Nicht untersucht

HB-Kernel im Detail, Ewald-Kernels und Virial-Kernels, Multi-GPU im Betrieb, gfx1150 (letzte GFN-FF-Zeitmessung vom Juni 2026,
FP64-Verhältnis abweichend), Vulkan, Solvation- und Spin-Kernels auf ROCm, Optimierer-Pfad (LBFGS/ANCOPT) über den
gemeinsamen Einstieg hinaus, GFN1-Aufteilung der Eigenlöserzeit, offene Schalen und periodische Pfade über die Dokumentenlage
hinaus. Aussagen über deren Kosten fehlen bewusst.

## 7. Fortschritt

| WP | Stand | Beleg |
|---|---|---|
| P1 | erledigt 2026-11-30 | G2-13 geschlossen (Code `native_xtb_method.cpp:445`, `xtb_native.h:2361`; ein Lauf caffeine gfn2: mit `-scf_mixed_precision false` alle 12 Iterationen 4,5 bis 4,6 ms, mit `true` Iterationen 3 bis 7 als Pseudo-Schritte mit 1,2 ms, Energiespuren verschieden); Pseudo-Diagonalisierung, `-gpu auto`, `GPU_TUNING.md`, `ROCM_HOST_PARTS`, zwei Quellkommentare korrigiert. F-17 bleibt bis P8 offen. |
| P0b | erledigt 2026-11-30 | [ROCM_RESOURCE_REPORT_2026-11.md](ROCM_RESOURCE_REPORT_2026-11.md), `scripts/rocm_resource_report.py`. Folgen: P6 verkleinert, P10 beginnt bei `k_multipole_ints*` und `k_grad_h0_pulay*`. |
| P0a | erledigt 2026-11-30 | `CURCUMA_GPU_PROFILE` auf ROCm (GFN1/GFN2), Phasentabelle im CUDA-Format. Profil aus: `-dump_gradient`-md5 gleich zur Basis in 4 von 4 Fällen (caffeine und peo201-chain, gfn1 und gfn2); Phasensumme gegen Wandzeit -0,05 % (caffeine) und -0,7 % (peo201-chain), je ein Lauf. Host-getriebener Loop und Periodik nur mit der Eigenlöser-Marke, ohne Profil-Lauf. |
| P0c | erledigt 2026-11-30 | [ROCM_BASELINE_2026-11-30.md](ROCM_BASELINE_2026-11-30.md): GFN2 `-sp` 10,50 s (peo201-chain, n = 5) und 53,16 s (peo201-water500, n = 5); GFN-FF MD 37,42 ms/Schritt bei 7320 Atomen (n = 5); keine GPU-Fallbacks; FP64 `sygvd` 5,3 von 9,3 s (chain) und 31,8 von 52,0 s (water500) der Profilsumme. Nachgerechnet aus den Rohdaten (B1 und A1). |
| P2 | Default geändert 2026-11-30 (Betreiberentscheidung: Umschaltpunkt `max(1e-5, scf_threshold)` plus FP64-Pseudo) | [ROCM_SCF_CONTROL_2026-11-30.md](ROCM_SCF_CONTROL_2026-11-30.md): water500 gfn2 53,2 auf 28,8 s, chain gfn2 10,5 auf 6,4 s (n = 3); Abnahme deckte den periodischen Gradientenfehler der FP64-Pseudo auf, deshalb mit Zelle aus; 4 von 4 ROCm-Periodiktests und 307 von 309 ctest-Tests bestanden (2 vorbestehend). Nicht untersucht: Ursache des periodischen Fehlers, Zusatzschritte S3 (FP32-Dichte) und S4 (`syrk`). |
| P5 (K1) | erledigt 2026-11-30, Default an | [ROCM_COULOMB_FAST_2026-11-30.md](ROCM_COULOMB_FAST_2026-11-30.md): Coulomb-Kernel 10,12 auf 4,63 ms (7320 Atome, n = 3), MD-Schritt -14,6 % (n = 5); alter Pfad bitgleich per `-gfnff.rocm_coul_fast false`; ctest 27 von 28 (1 vorbestehend). K3/K4 (D4-Halbliste) offen. |
| P3 (Messung) | erledigt 2026-11-30 | [ROCM_RELIABILITY_2026-11-30.md](ROCM_RELIABILITY_2026-11-30.md): rocSOLVER-Fehler auch zwischen Threads eines Prozesses (4 Threads 33/30/99 von 36000, 1 Thread 0; n = 3); auf curcuma-Ebene (caffeine gfn2, 2320 Läufe je Pfad, 4 Prozesse) 0 falsche Energien über 1e-10 Eh in beiden Pfaden, Cache-Pfad von `sygvd` nicht unterscheidbar, obere Grenze 1,3e-3; Default nicht geändert. Offen: Mutex oder Lease (Entscheidung), Residuumprüfung im dichten EEQ-Pfad, Stream-Sync. Warnung bei mehr als einem Worker je Karte eingebaut. |
| P5 (K3/K4) | erledigt 2026-11-30, K3 Default an, K4 inaktiv | [ROCM_D4_HALF_2026-11-30.md](ROCM_D4_HALF_2026-11-30.md): D4-Kernel 7,38 auf 5,53 ms (7320 Atome, n = 3), MD-Schritt -4,6 bis -11,2 % (n = 5); Tabellenstufe K4 ohne messbaren Gewinn, inaktiv und Löschkandidat (TODO); Gewinn kleiner als die erwartete Halbierung (Occupancy 16 auf 12, 4 Atomics je Kante). |
| P5 gesamt | gemessen 2026-11-30 | Standard (Coulomb schnell, D4 Halbliste) gegen beide Schalter auf 0, MD-Schritt in ms (n = 5, abwechselnd): 7320 Atome 37,46 auf 30,73 (-18,0 %), 6200 38,80 auf 31,48 (-18,9 %), 2910 10,55 auf 9,11 (-13,6 %), 1410 5,01 auf 5,09 (innerhalb der Streuung, 4,56 bis 5,22); `-gpu_strict true`, kein Fallback. |
| P2 S3/S4 | erledigt 2026-11-30, `syrk` Default an, FP32-Dichte aus | [ROCM_DENSITY_2026-11-30.md](ROCM_DENSITY_2026-11-30.md): `syrk` -14,2 % (water500 gfn2), -6,3 % (chain gfn2), -9,3 % (chain gfn1), n = 3, Genauigkeit wie Standard; FP32-Dichte -25,5 % (water500), aber dE gegen CPU bis 1,3e-8 Eh (Grenze 1e-9), deshalb nur per `-xtb.rocm_density_fp32 true`; ctest 307 von 309 (2 vorbestehend). Offene Schale, Ladung, Periodik und Hostloop nicht gemessen. |
| P10 (S16, S18) | erledigt 2026-11-30, Default an | [ROCM_INTEGRALS_2026-11-30.md](ROCM_INTEGRALS_2026-11-30.md): Overlap+H0-Phase 504 auf 87 ms (chain gfn2), `-sp` -10,8 % (chain gfn2), -15,7 % (chain gfn1), -11,9 % (water500), n = 3; Genauigkeit wie vorher; mit Zelle läuft der Alt-Pfad. Offen: `k_grad_h0_pulay` und `k_multipole_ints` (Spills), Gradient-Pfad. |
| P7 (F11, F17) | gemessen 2026-11-30, kein Code | [ROCM_SMALL_SYSTEMS_2026-11-30.md](ROCM_SMALL_SYSTEMS_2026-11-30.md): Prozessfixkosten von etwa 1,04 s sind eine Wartezeit des amdkfd-Treibers beim nächsten `open("/dev/kfd")` nach Ende des Vorgängerprozesses (Treiber, außerhalb des Repos); Umgehung: viele Strukturen in einem Prozess. Schwellen: ROCm schlägt die CPU bei jeder gemessenen Größe (150 bis 801 Atome, n = 5); `eeq_ppcg_min_atoms` und Single-Stream bringen nichts. Offen: S8/S10/S11 (SQM kleine Systeme, Batch-Kontext), Zeit je Struktur bei Mehrstruktur-`-sp` nicht gemessen. |
| P9 (S20, L8) | erledigt 2026-11-30, `auto` Default | [ROCM_SPARSE_2026-11-30.md](ROCM_SPARSE_2026-11-30.md): `auto` -11,3 % (chain gfn2), -16,7 % (water500 gfn2), +3,3 % (water500 gfn1), n = 3; VRAM-Spitze 2,70 auf 2,22, 8,75 auf 5,76, 7,49 auf 6,62 GB; 4848 Atome laufen mit `auto` (11,4 GB), dicht scheitert; kein konvergierter Lauf bei 3510/4848 Atomen (nur 3 Iterationen). Offen: F9 (N^2-Matrix lazy), F10 (Überlauf ab N > 46340, nur Karten > 25 GB relevant). |
| P11 (L5, L7) | gemessen 2026-12-01, negativ | [ROCM_GEMM_EMULATION_2026-12-01.md](ROCM_GEMM_EMULATION_2026-12-01.md): rocBLAS int8 5,6 bis 11,2 TOPS (kein Matrixeinheit-Gewinn), Ozaki-Emulation mit 8 Scheiben 237 gegen 168 ms dgemm (n = 3222) und 1732 gegen 1115 ms (n = 6222); Teilspektrum `sygvdx`/`sygvx` 6,7- bis 36,8-fach langsamer als `sygvd`. Weniger Scheiben (s = 4 bis 5) sind schneller als dgemm, aber nicht FP64-gleich; nicht weiter verfolgt. hipBLASLt nicht installiert. |
| P11 Nachtrag | gemessen 2026-12-01, positiv mit hipBLASLt | [ROCM_GEMM_EMULATION_2026-12-01.md](ROCM_GEMM_EMULATION_2026-12-01.md) Abschnitt hipBLASLt: int8 126 TOPS; Ozaki mit 8 bis 9 Scheiben 3,8- bis 5,0-fach schneller als dgemm (n = 3222 und 6222), Dichteform 1,7- bis 2,1-fach schneller als dsyrk; Dichteklasse braucht 9 Scheiben; abfallende Matrizen scheitern komponentenweise. Einsatz im SCF: Zeile P11 SCF. |
| P11 SCF | gemessen 2026-12-01, Schalter `-xtb.rocm_ozaki_slices` (Voreinstellung aus) | [ROCM_OZAKI_SCF_2026-12-01.md](ROCM_OZAKI_SCF_2026-12-01.md): Dichte, FP64-Pseudo-Schritt und W im Vakuumpfad; water500 gfn2 17,63 s auf 13,28 s (s = 9, Median n = 3, -24,7 %), chain gfn1 -15,9 %, chain gfn2 -7,3 %; ohne Schalter bitgleich (md5 5/5); Energie gegen CPU 1,078e-9 Eh bei s = 9, der Alt-Pfad liegt bei 1,049e-9; benötigt libhipblaslt zur Laufzeit. |
| F8, F9, F10 | erledigt 2026-12-02, F8-Check seit der billigen Form (Nachtrag K4/F8) Voreinstellung an | [ROCM_EEQ_DENSE_2026-12-02.md](ROCM_EEQ_DENSE_2026-12-02.md): F10 `alloc` wirft ueber INT_MAX Elemente, dichter Solve ab 46341 Atomen meldet Fallback; F9 `d_A` lazy, Spitze 5184-Atom-Hybrid 1913 auf 1707 MB, 7320 Atome `-sp` 1581 auf 1171 MB, MD unveraendert 1791 MB (n = 3); F8 `-gfnff.rocm_eeq_dense_check 1`: unter rocSOLVER-Last 309 Atome 20/20 und 482 Atome 10/10 Laeufe gleich dem Solo-Lauf, ohne Check 19/20 und 10/10 abgewichen (bis 6,5e-4 Eh), Rueckweisungen 110/10000 und 87/5000, angenommene Residuen <= 8,9e-16; Mehrkosten 4 bis 6 % je MD-Schritt (n = 3), deshalb aus. Alt-Pfad bitgleich. CUDA-Seite nicht kompiliert. |
| P6 | erledigt 2026-12-02, K5 adoptiert, Rest ohne Hebel | [ROCM_OCCUPANCY_2026-12-02.md](ROCM_OCCUPANCY_2026-12-02.md): LDS-Grenze real (64 KB je WGP, 7 statt 28 Blöcke); Wave-Shuffle-Gathers `-gfnff.rocm_gather_shfl` (Voreinstellung an, `false` Alt), bitgleich (md5 9 Strukturen), D4-Kernel -3 %, Repulsion -8 bis -12 %, MD-Schritt -1 bis -4 % bei 6200/7320 Atomen (4 von 4 Serien, n = 5), bei 1410 nicht auflösbar; K6, K13, `-O3` (K16) ohne Hebel; HB `waves_per_eu` 8 als `-gfnff.rocm_hb_waves8` INACTIVE (Kernel -6 %, MD nicht aufgelöst). |
| S6/S7 | erledigt 2026-12-02, Schalter aus | [ROCM_STREAM_SYNC_2026-12-02.md](ROCM_STREAM_SYNC_2026-12-02.md): `-xtb.rocm_stream_sync true` ersetzt die Geraete-Waits nach Eigensolves, Einzelworker-Wandzeit ohne messbaren Unterschied (n = 3), Voreinstellung aus; kein Wait ist fuer die Korrektheit noetig (ein Strom). `-xtb.rocm_solver_lock true`: rocSOLVER gegen rocSOLVER 0 von 36000 je Routine (vorher 28/23/42 von 12000), aber mehr Worker je Karte bleiben unsicher (Fehler auch mit nur dgemm-Strom; ssygvd-Residuum > 1e-4 mit Lock 10 von 4350, ohne 13 bis 16). Warnung in `gpu_device_pool.cpp` angepasst. |
| P2 periodisch | erledigt 2026-12-02, Voreinstellung `ritz` | [ROCM_PBC_PSEUDO_2026-12-02.md](ROCM_PBC_PSEUDO_2026-12-02.md): Ursache belegt (n = 1 je Methode, Wasserdimer 8 A): der Cholesky-Schritt mischt die besetzten Spalten, G_oo nicht diagonal (4,0e-4 Eh gfn1, 7,1e-3 Eh gfn2), der periodische Gradient baut W aus den Rayleigh-Quotienten; Energie unberuehrt. Behebung `psRitzOccupied` (no x no `dsyevd`), `-xtb.rocm_pbc_pseudo_fp64 off|raw|ritz`; Paritaet 10/10 (dG <= 3,4e-10 Eh/A), FD-Tor = CPU, 216 H2O gfn2 2,29 auf 2,25 s (n = 3); nicht getestet: Zellen > 648 Atome, offene Schale, Opt/MD mit Zelle. |
| F8 billig, K4 | erledigt 2026-12-02, Check Voreinstellung an | [ROCM_EEQ_CHECK_CHEAP_2026-12-02.md](ROCM_EEQ_CHECK_CHEAP_2026-12-02.md): Residuum in zwei Kernels, Ergebnis am vorhandenen Sync gelesen; 13 bis 25 us je Schritt (0,5 bis 0,7 %, n = 1 rocprofv3), Wandzeit-Differenz unter der Aufloesung 0,03 ms/Schritt (n = 3); unter Last 309/482 Atome je 10/10 Laeufe gleich Solo-Lauf (angenommene Residuen <= 7e-16, zurueckgewiesen 54/5000 und 98/5000), ohne Check 10/10 abweichend; MD 100 Schritte bitgleich (3/3); K4-Tabellenstufe geloescht (-239 Zeilen, 157 Kernels ISA-gleich, md5 8/8). |
| P4 (F1, F2, F4, F5, F7) | erledigt 2026-12-05, F1 und F2 Voreinstellung an, F4/F5/F7 verworfen | [ROCM_STREAM_OVERLAP_2026-12-05.md](ROCM_STREAM_OVERLAP_2026-12-05.md): `-gfnff.rocm_eeq_event_order` und `-gfnff.rocm_disp_early`, zusammen MD 30,96 auf 30,54 ms (7320 Atome) und 31,56 auf 30,74 ms (6200), water1002 3,53 auf 3,05 ms (n = 3 abwechselnd); bitgleich (md5 4 Strukturen und 2 MD-Trajektorien, n = 2); Mikrotest und Race-Check mit `GPU_MAX_HW_QUEUES=8` belegen die Ordnung per Event; Prioritaet (F7) langsamer, F4 und F5 neutral. CUDA unveraendert. |
| P12 (Rückstellung) | erledigt 2026-12-05 | [ROCM_P12_2026-12-05.md](ROCM_P12_2026-12-05.md): F14 Zelllisten-CN des D4-Generators ohne Zelle (`-gfnff.d4_cn_cell_list`, Voreinstellung an, bitgleich; CN 128 auf 8,4 ms je Neubau), MD 30,58 auf 29,50 ms (7320 Atome) und 30,76 auf 29,39 ms (6200), n = 3; K9 matrixfreie FP32-Matvec als `-gfnff.rocm_eeq_matfree` (an seit 2026-12-05, ändert Bits um <= 1,7e-12 Eh/A): MD -12,3 % (7320), -6,3 % (6200), n = 3; F12 Rückfallentscheidung vor dem Upload (167 ms bei 6200 Atomen gespart, Ergebnis bitgleich); K15 und F6 INACTIVE markiert (Löschkandidaten); K14 ohne Wirkung (D4-Kernel 6,37/6,36 ms), F13-Hostteile 0,07 ms/Schritt, F16 Host-Integrator 0,057 ms/Schritt: nicht gebaut; S22 R4/R5 gelaufen (ROCm gegen CPU <= 3,3e-10 Eh/A); K11, K12, F20, F21, S9, S23 mit Triage-Zahlen verworfen; F18/F19 hardwaregebunden. |
| Zeitrunde alt/neu | erledigt 2026-12-04 | [ROCM_TIMING_ROUND_2026-12-04.md](ROCM_TIMING_ROUND_2026-12-04.md): 17 Zeilen, abwechselnd n = 3 bis 12, groesstes NEU/ALT 1,027 (Caffein), water500 GFN2 0,35, GFN1 0,45; xTB nicht bitgleich zu ALT (Gradient bis 1,9e-5 Eh/A), GFN-FF 3e-14. |
