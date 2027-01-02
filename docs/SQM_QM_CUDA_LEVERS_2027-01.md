# CUDA/NVIDIA-Hebel für gfn1/gfn2 und native QM: Nachanalyse des Gescheiterten und Liegengebliebenen

Stand 2027-01-02, Repository `/home/conrad/src/curcuma`, Zweig `feature/cuda-followup`, HEAD `748b0262`, Baum sauber bis auf `docs/GFNFF_MASTERARBEIT.md` (unversioniert).
🤖 KI-erzeugte Analyse (Fable-Agent, 02.01.2027), vom Menschen nicht geprüft. Für die Analyse wurde nichts auf einer GPU ausgeführt, nichts gebaut, nichts geändert.
Abschnitt 10 hält fest, was danach gemessen und gebaut wurde; wo er Abschnitt 1 bis 9 widerspricht, gilt er.

Herkunft der Zahlen, in jedem Abschnitt so gekennzeichnet:

- **[M-heute]**: von mir heute gemessen, nur CPU, `release/curcuma` (Datei von 12:17 Uhr, Herkunft des Binaries nicht per Referenzwert geprüft; die Summe 17,4 s trifft den Dokumentwert 17,3 s), `polymer_2x.xyz` (7320 Atome, 15444 Funktionen), gfn2, `-large_system_mode local`, 8 Threads, je n = 1. Die Rohprotokolle lagen nur im temporären Sitzungsordner und sind nicht aufbewahrt.
- **[Doc]**: aus den Dokumenten des Repositorys übernommen, nicht nachgemessen; Karte, System und n stehen dabei, soweit dokumentiert.
- **[Code]**: am Quelltext geprüft (Datei:Zeile).
- **[Schätzung]**: meine Rechnung. Frühere Schätzungen in diesem Projekt lagen wiederholt zu hoch; ich gebe deshalb Spannen an und nenne die Messung, die die Schätzung widerlegt.

Zwei Teilberichte (native QM; dichter gfn1/gfn2-Pfad mit Mehr-GPU) stammen von Unteragenten, die nur gelesen haben. Die tragenden Aussagen daraus habe ich am Code gegengeprüft (Liste in Abschnitt 8); der Rest ist als ungeprüft markiert.

Rechner: i9-10980XE, 4x RTX A4500 (20 GB). `nvidia-smi topo -m`: GPU0-GPU1 und GPU2-GPU3 je an einer PCIe-Brücke (PIX), die Paare untereinander über Host-Brücken (NODE), kein NVLink. Steckplatz höchstens PCIe Gen 3 x16 (Karte könnte Gen 4). Treiber 610.57.04.

---

## 1. Kurzfassung

1. **Der größte Befund ist kein einzelner Kernel, sondern eine Lücke in den Messungen.** Die Dezember-Arbeit entstand auf einem Ryzen mit zwei Arc Pro B70. Auf CUDA ist ein Teil davon Standard, ein größerer Teil liegt übersetzt, aber unerreichbar hinter `#ifdef USE_SYCL`. Für native QM gibt es **keine einzige dokumentierte Messung auf einer A4500**; alles stammt von einer RTX 5090. Mehrere "lohnt nicht"-Urteile beruhen auf Schätzungen oder auf einer anderen Kartenklasse.
2. **`local` auf CUDA, 7320 Atome (10,87 s [Doc]):** rund 3,2 s davon sind Host-Arbeit außerhalb des lokalen Lösers (Potential, Energien, Startladungen, Gradient) [M-heute, CPU-Lauf, dieselben Host-Routinen]. Das sind etwa 30 % des GPU-Laufs und die Untergrenze, solange nur der Löser auf der Karte liegt. Auf einer schnelleren Karte (5090) wird dieser Anteil zum Hauptposten.
3. **Dichte auf der Karte, Energieverschiebung bis 2e-6 Eh:** Ich finde beim Lesen keinen Logikfehler. Meine Hypothese: FP32-Summationsfehler der ersten, größten Zuwächse (SCF-Schritt 2: Korrektur 1,3e-2 [M-heute]), der im residenten `P` liegen bleibt, weil `P` nie wieder aus `C` aufgebaut wird. Die Größe passt zur eigenen CPU-Sonde vom 31.12. (inkrementelles `P`: 1e-6 Eh bei 2910 Atomen [Doc]). Test und Abhilfe in Abschnitt 3.2.
4. **Dichter Pfad, Mehr-GPU:** die Dezember-Standards (FP64-Schritt nur für besetzte Orbitale, `W` aus `F C`) laufen auf einer Karte und umgehen zwei der drei Mehr-GPU-Wege [Code]. Die letzte 4-GPU-Messung ist vom 16.10.2026 (86,5 s, polymer_2x). Der exakte dichte Lauf bei 7320 Atomen auf einer A4500 scheitert seit Dezember (ein Lauf, Ursache nicht dokumentiert).
5. **Native QM:** kein Mehr-GPU-Pfad [Code]. Direkte J/K sind auf der 5090 89 % der SCF-Schleife [Doc] und über Quartettlisten unabhängig teilbar: das ist der natürlichste Mehr-GPU-Hebel im ganzen Programm. Vorher kosten fünf vorhandene Schalter (`gpu_j_engine`, `gpu_xc_fp32`, `gpu_xc_ao_cache`, `gpu_xc_incremental`, f-Kernel) nur Messzeit.
6. **Zwei Mikromessungen entscheiden über ganze Hebelfamilien** und kosten je wenige Minuten Kartenzeit: (a) nimmt cuBLAS die FP64-Emulation auf einer A4500 (Compute Capability 8.6) an und wie schnell ist sie, (b) was bringt TF32 (Tensor-Kerne) bei `cublasSgemmBatched` bzw. `sgemm`.

---

## 2. Was heute gemessen wurde (nur CPU)

`local` auf der CPU, 7320 Atome, gfn2, 8 Threads, n = 1 je Lauf [M-heute]:

| Posten | Zeit | Anteil |
|---|---:|---:|
| Setup (CN, S/H0, gamma) | 0,22 s | 1,3 % |
| Vor der SCF (EEQ-Startladungen) | 0,27 s | 1,6 % |
| SCF, lokaler Löser (12 Schritte) | 14,19 s | 81,4 % |
| SCF, Rest auf dem Host | 1,60 s | 9,2 % |
| Nach der SCF (Energien, D4 mit Dreikörperterm) | 0,34 s | 2,0 % |
| Gradient | 0,81 s | 4,6 % |
| Summe laut Programm | 17,44 s | |
| Wanduhr | 17,62 s | |

Der SCF-Rest (1,60 s, 133 ms je Schritt) besteht aus: Potentialaufbau 62,6 ms (davon D4 16,3), Energie 47,2 ms (Multipol 29,1, Coulomb 16,4), Populationen 9,4 ms, Fock 7,5 ms je Schritt.

Der lokale Löser zerlegt sich in (Summe über 12 Schritte): konjugierte Gradienten 5,11 s, `F C`, `G` und Residuum 4,41 s, Orthonormalisierung 2,00 s, Dichte 1,64 s, Stücke/Blöcke/Überlappung 0,80 s, `F` in Blöcke 0,19 s. Das deckt sich mit der Dokumentzeile (5,1 / 4,4 / 2,2 / 1,7 / 0,8 s).

Zwei Beobachtungen aus der Spur, die ich in keinem Dokument gefunden habe:

- **Die konjugierten Gradienten brauchen nur 1 bis 3 Schritte je SCF-Schritt** (1 Schritt in SCF 1 bis 5, 2 in 6 bis 11, 3 im letzten). Ein CG-Schritt kostet auf der CPU rund 200 ms. Die CG-Phase ist also kein langer Iterationslauf, sondern je SCF-Schritt 2 bis 4 Anwendungen des Operators plus Vorkonditionierer.
- **`|C^T S C - 1|` bleibt ab dem zweiten Schritt bei 6,5e-3**, knapp unter der Grenze `kMetric` = 1e-2 (`xtb_local_density.cpp:129`). Die inverse Metrik ist eine Reihe bis zur dritten Ordnung (`invert()`, Zeile 357). Der Reihenrest ist von der Ordnung ||E||^4; mit dem größten Element 6,5e-3 sind das 2e-9 je Element, mit einer um den Faktor 5 größeren Spektralnorm schon 1e-6. Das betrifft Host und Karte gleich und ist kein Tempohebel, aber eine offene Genauigkeitsfrage: eine Reihenordnung mehr kostet ein Blockprodukt je Schritt und zeigt, ob sich die Energie bewegt. Nicht gemessen.

Folgerung für den GPU-Lauf (10,87 s [Doc], A4500, mit Gradient, Dichte auf der Karte): Host-Anteil außerhalb des Lösers 0,22 + 0,27 + 1,60 + 0,34 + 0,81 = **3,24 s**, dazu rund 0,2 s Programmstart. Für den Löser samt Übertragungen bleiben rund 7,3 s. Davon sind dokumentiert: CG-Schritte 2,1 s, Packen und Hochladen rund 0,5 s. Die übrigen rund 4,7 s (Residuum auf der Karte, erste Orthonormalisierung auf dem Host, Metrik, Dichte, Herunterladen, `C += X`, Blocklisten) sind **nicht aufgeschlüsselt**. Annahme dabei: der Host-Anteil ist mit `-gpu cuda` derselbe wie im CPU-Lauf. Der Code spricht dafür (`xtb_gpu_method.cpp:1261-1277`: "everything else on the CPU"), gemessen ist es nicht.

---

## 3. gfn1/gfn2 mit `-large_system_mode local` auf CUDA

Dateien: `src/core/energy_calculators/qm_methods/xtb_local_density.cpp`, `xtb_local_device.h`, `cuda/xtb_gpu_local.cu`, `xtb_gpu_method.cpp:1261-1277`, Vorbild `rocm/xtb_hip_local.hip`.

### 3.1 Host-Anteile außerhalb des Lösers auf die Karte (Rang 1 für `local`)

- **Was:** im `local`-GPU-Lauf rechnet die Karte nur Residuum, CG-Schritte, Metrik und (opt-in) Dichte. Potentialaufbau, D4 im SCF, Multipol- und Coulomb-Energie, Populationen, Startladungen, Energien nach der SCF und der ganze Gradient laufen auf 8 CPU-Threads. Im dichten CUDA-Pfad liegen genau diese Teile seit Oktober auf der Karte (`TODO.md:290`: D4/ATM, D3, Multipol-Matrizen, Abstoßung, Gradientenschwanz, Potentiale, CN).
- **Warum nie versucht:** `local` wurde als CPU-Verfahren auf Atompaar-Blöcken gebaut; die GPU-Anbindung hat bewusst nur die Naht `LocalCgDevice`. Die Gerätekernel des dichten Pfads erwarten den residenten Zustand von `XtbGpuContext` (CSR-Muster, `P` und `C` auf der Karte), den `local` nicht anlegt.
- **Gewinn:** gemessen ist die Obergrenze: 3,24 s von 10,87 s bei 7320 Atomen [M-heute + Doc]. [Schätzung] Erreichbar in zwei Stufen:
  - Stufe A, nach der SCF und Gradient (0,34 + 0,81 = 1,15 s): mit den vorhandenen Paarkerneln (`k_grad_h0_shellpair`, `k_atm32_triples`, `k_*_short`) 0,6 bis 0,9 s weniger, also 10,9 auf 10,0 bis 10,3 s (6 bis 8 %).
  - Stufe B, Potential/Energie/Populationen im SCF (1,60 s): nur sinnvoll, wenn `P` auf der Karte bleibt (Abschnitt 3.2) und `F` dort entsteht; dann entfallen zusätzlich das Hochladen von `F` (166 MB je Schritt) und das Herunterladen von `P` (166 MB, FP64). 1,0 bis 1,5 s weniger. Zusammen mit A also 10,9 auf 8,4 bis 9,3 s.
- **Abhängigkeit von der Karte:** auf der A4500 mittel; auf 5090/5080 groß, weil dort die FP32-Blockprodukte mehrfach schneller sind und der Host-Anteil dann über die Hälfte des Laufs ausmacht. Auf der H200 ebenso.
- **Aufwand:** A mittel (der Gradient braucht die energiegewichtete Dichte aus `LocalDensity::weighted()` im Paarformat auf der Karte), B groß (faktisch eine residente `local`-SCF-Schleife).
- **Genauigkeitsrisiko:** A gering, die Kernel sind im dichten Pfad gegen die CPU geprüft; aber der D4-Dreikörperterm in FP32 ist die Stelle, an der `pbc_xtb_gpu_parity` auf der A4500 rot ist (`TODO.md:190, 232`), also gegen FD prüfen. B mittel.
- **Einzel-/Mehr-GPU:** Einzelkarte.
- **Widerlegende Messung:** ein Lauf `-gpu cuda -large_system_mode local -verbosity 2` bei 7320 Atomen und die Zeilen "Timing breakdown" lesen. Sind Setup + pre-SCF + post-SCF + Gradient + SCF-Rest zusammen deutlich unter 3 s, stimmt meine Übertragung vom CPU-Lauf nicht.

### 3.2 Dichte auf der Karte zum Standard machen: Hypothese zur Energieverschiebung (Rang 2 für `local`)

- **Stand [Doc]:** `CURCUMA_LOCAL_DEVICE_DENSITY=1` spart 11,27 auf 10,87 s (7320 Atome) und 4,55 auf 4,35 s (2910), n = 3, verschiebt die Energie aber um 0,8e-6 bis 2,1e-6 Eh; `P` weicht elementweise bis 2,4e-8 vom Host ab, entstanden im ersten Geräteschritt, danach nicht wachsend.
- **Was ich geprüft habe [Code]:** die Algebra von `LocalCgCuda::density()` (`cuda/xtb_gpu_local.cu:576-594`) ist exakt: `DC (Inv_neu C_neu^T) + C_alt (Inv_neu DC^T + dV C_alt^T)` ist gleich `C_neu Inv_neu C_neu^T - C_alt Inv_alt C_alt^T`. Die Blockmuster (`m_row_row`, `m_up_row`) entsprechen denen von `Impl::density()` auf dem Host (Zeile 700-728), einschließlich "jedes Paar der Metrik zählt". `Vlast` beim ersten Geräteschritt ist die FP32-Form desselben `Inv`, mit dem der Host `P` gebaut hat. Die Reihenfolge `update()` vor `density()` ist richtig (`Inv` enthält dann `V_neu`). Ich finde keinen Logikfehler im Normalfall.
- **Hypothese H1 (Rundung der großen ersten Zuwächse):** die Karte bildet den Zuwachs in FP32 und addiert ihn auf ein FP64-`P`, das nie wieder aus `C` aufgebaut wird. Der erste Geräteschritt ist der zweite SCF-Schritt; dort ist die Korrektur am größten (1,26e-2, danach 8,5e-3, 2,4e-3, 1,6e-3; mit fester Referenz unterscheiden sich aufeinanderfolgende Korrekturen nur noch um etwa 1e-5) [M-heute]. Ein Element des Zuwachses ist eine Summe von grob 1000 Produkten der Größe |DC| x |Inv C^T|; FP32 rundet jede Teilsumme relativ auf 6e-8. Erwartung: 1e-9 bis einige 1e-8 je Element im ersten Schritt, eine Größenordnung weniger in jedem weiteren. Das passt zu "2,4e-8, im ersten Schritt, wächst nicht". Der Fehler bleibt im residenten `P` stehen. Die Energieverschiebung passt zur eigenen CPU-Sonde derselben Formel (1e-6 Eh bei 2910 Atomen, Abschnitt "increments only" [Doc]). Der Fund ist demnach vermutlich keine zweite, unbekannte Ursache, sondern derselbe FP32-Fehler, den die Sonde schon zeigte.
- **Was H1 widerlegt:**
  1. Differenz `P_Karte - P_Host` auch nach dem zweiten und dritten Geräteschritt ausgeben. H1 verlangt, dass der Beitrag je Schritt mit der Korrektur fällt (Verhältnis etwa 1 : 0,7 : 0,2). Ist der Sprung im ersten Schritt größer als das Verhältnis der Korrekturen erklärt, ist H1 falsch.
  2. Die Dichte erst ab fester Referenz (`fixed`) auf der Karte rechnen. H1 sagt voraus: `P`-Differenz unter 1e-9, Energieverschiebung auf dem Niveau des Metrik-Pfads (<= 4e-7 Eh).
- **Ein seltener echter Fehlerfall [Code], nicht die Ursache des Regelfalls:** fällt bei fester Referenz die Metrik auf den Host zurück (`emax >= kMetric`, `rotate()` Zeile 538-539), dann verändert `orthonormalise()` `C` über `C + X` hinaus; `step()` setzt danach `p_ok = true` (Zeile 847). Der nächste Geräteschritt nimmt `C_alt = C_ref + X0` an, was dann nicht die Orbitale des Host-`P` sind. Das Dokument sagt selbst, dieser Fall sei nicht erzwungen worden. Prüfen und im Zweifel dort `p_ok = false` setzen.
- **Abhilfe, wenn H1 stimmt:** beim Abschluss der SCF einmal `P` in FP64 aus `C` neu bauen (auf dem Host 137 ms je Dichte bei 7320 Atomen [M-heute], einmal je Geometrie statt zwölfmal). Die Energie ist dann nur noch in zweiter Ordnung vom FP32-Pfad abhängig. Von den 0,40 s Gewinn bleiben etwa 0,26 s. Alternativ die ersten Zuwächse (Korrektur > 1e-3) auf dem Host lassen.
- **Gewinn:** gemessen 0,40 s (3,5 %) bei 7320 Atomen, 0,20 s bei 2910 [Doc]. Mit der Abhilfe 0,25 bis 0,35 s [Schätzung]. Der eigentliche Wert liegt darin, dass 3.1 Stufe B ein residentes `P` voraussetzt.
- **Aufwand:** klein. **Risiko:** gering, wenn der Abschluss-Neubau drin ist; MD und geladene Systeme sind für den Gerätepfad ungetestet.

### 3.3 Eigener Blockprodukt-Kernel statt `cublasSgemmBatched` mit Auffüllung (Rang 3 für `local`)

- **Was:** CUDA füllt jede Kachel auf den größten Block auf (110 x 72) und ruft je Schicht ein `cublasSgemmBatched`. SYCL und ROCm haben eigene Kernel (ein Start je Produkt, alle Terme einer Ergebniskachel in Registern). Auf CUDA wurde das nie gebaut ("CUDA keeps cuBLAS" [Doc]).
- **Prämisse des verworfenen Versuchs geprüft:** "Größenklassen sind langsamer" wurde mit cuBLAS gemessen (7320 Atome, alle Schritte 2,1 s aufgefüllt, 2,3 bis 3,8 s mit Klassen, A4500 [Doc]). Die Begründung im Dokument ist der eigentliche Befund: 0,24 us für 96x48x96 gegen 0,29 us für 110x72x110. Ein Produkt 110x72x110 sind 1,74 Mio. Gleitkommaoperationen, also rund 6 TFLOP/s; die Karte leistet nominell etwa 23 TFLOP/s in FP32 (Herstellerangabe, hier nicht gemessen). Dass die Zeit kaum von der Größe abhängt, heißt: cuBLAS ist bei diesen Größen durch den Aufwand je Matrix begrenzt, nicht durch die Rechenarbeit. Das Urteil gilt also für cuBLAS, nicht für Größenklassen an sich, und spricht für einen eigenen Kernel.
- **Gewinn:** ROCm, gleiches Verfahren: eigene Kernel 4,28 gegen 5,52 s (7320 Atome, Faktor 1,29), 1,84 bis 1,90 gegen 2,38 s (2910) [Doc, RX 9060 XT, n = 1 bis 2]. Intel: bei 7320 Atomen kein Gewinn, bei 1410 Faktor 1,9 [Doc]. [Schätzung] für die A4500: Faktor 1,2 bis 1,5 auf alle Blockprodukte der Karte (Schritte 2,1 s plus Residuum, Metrik, Dichte; zusammen vermutlich 3 bis 4,5 s, nicht aufgeschlüsselt), also 0,5 bis 1,2 s von 10,9 s. Zusätzlich entfallen die `cudaMemset` je Produkt und die Rechenarbeit auf Nullen (mittlerer Block 89 Funktionen gegen 110 aufgefüllt).
- **Aufwand:** mittel; `rocm/xtb_hip_local.hip` (`k_hlocal_gemm`, Zeile 96) ist HIP und damit fast wörtlich CUDA.
- **Risiko:** keins für die Genauigkeit außer geänderter Summationsreihenfolge.
- **Widerlegende Messung:** eigenständiger Mikrotest des HIP-Kernels als CUDA gegen `cublasSgemmBatched`, 2000 Kacheln 110x72 mit 64 Termen, eine A4500. Unter Faktor 1,15: nicht bauen.

### 3.4 TF32 (Tensor-Kerne) für die CG-Produkte

- **Was:** `cublasSetMathMode(CUBLAS_TF32_TENSOR_OP_MATH)` rechnet FP32-Produkte mit 10 Bit Mantisse auf den Tensor-Kernen. Auf Intel brachten 16-Bit-Produkte das 4,2-fache Tempo von FP32 und 15 bis 21 % kürzere MD-Schritte [Doc]; auf NVIDIA "nicht probiert" (`TODO.md:242`, `productParts` ist auf CUDA ein Platzhalter, `cuda/xtb_gpu_context.cu:55`).
- **Warum es hier passen könnte:** die CG-Schritte laufen nur bis zur relativen Genauigkeit 0,1 und brauchen 1 bis 3 Schritte [M-heute]; den Fixpunkt legt das Residuum fest, nicht der Operator im Schritt. Ein Operatorfehler von 1e-3 ändert den Weg, nicht das Ziel.
- **Unbekannt:** ob `cublasSgemmBatched` den TF32-Modus überhaupt beachtet (für `sgemm` ist er dokumentiert; für die Batch-Form habe ich keinen Beleg) und wie groß der Gewinn bei 110x72 ist. Ich nenne deshalb keine Zahl.
- **Karte:** Ampere und neuer (A4500, 5080, 5090, H200); GTX 1660 hat keine Tensor-Kerne.
- **Widerlegende Messung:** derselbe Mikrotest wie 3.3 mit und ohne TF32, dazu ein großes `sgemm` (n = 4000) für den dichten Pfad. Unter Faktor 1,3: Thema erledigt, auch für Abschnitt 4.

### 3.5 `C` auf der Karte halten, Übertragungen

- **Stand [Code]:** je SCF-Schritt gehen `F` (166 MB), `C` (84 MB), `Inv`, bei fester Referenz `X0` (84 MB) hoch; `X` (84 MB), `V` und mit Dichte `P` (166 MB, FP64) herunter. `transfer()` (`cuda/xtb_gpu_local.cu:295-326`) ruft `cudaMemcpyAsync` je Blockspalte auf gewöhnlichem (nicht gepinntem) Speicher; das ist dann eine gestufte synchrone Kopie. Gemessen wurden 6,5 GB/s [Doc]; PCIe Gen 3 x16 schafft mit gepinntem Speicher etwa das Doppelte.
- **Gewinn [Schätzung]:** `C` und `X0` resident (Karte rechnet `C += X` im FP64-Stand wie bei `S C`): etwa die Hälfte der 0,5 s "pack and upload", also 0,2 bis 0,3 s. Gepinnte Puffer für `F` und `P`: weitere 0,1 bis 0,2 s. Zusammen 2 bis 4 %. Entfällt ganz, wenn 3.1 Stufe B gebaut wird.
- **Aufwand:** klein bis mittel. **Risiko:** gering; der Host braucht `C` weiter für die energiegewichtete Dichte und für Rückfälle, also Herunterladen auf Anforderung.

### 3.6 MD im `local`-Modus auf der Karte

- **Stand:** nie gelaufen ("Not run: molecular dynamics" [Doc]). Jede Geometrie beginnt neu bei den Stücken; `products()` und `densityProducts()` bauen 23 Blocklisten auf einem Host-Thread neu und laden sie hoch, sobald `S_id` wechselt [Code, `cuda/xtb_gpu_local.cu:688-725`], ebenso `S` und `U`.
- **Gewinn:** unbekannt; die Spurzeile "block lists" (`CURCUMA_LOCAL_TRACE=1`) misst ihn. Bleibt das Blockmuster zwischen zwei MD-Schritten gleich, was bei 1 fs die Regel sein dürfte, können die Listen bleiben.
- **Widerlegende Messung:** 10 MD-Schritte bei 2910 Atomen mit Spur; liegt "block lists" unter 2 % des Schritts, nichts tun.

### 3.7 Mehrere Karten für ein Molekül im `local`-Modus

- **Was:** Blockspalten auf die Karten verteilen; je Operatoranwendung müssen Randkacheln von `SX`, `SC` und `B` getauscht werden.
- **Rechnung [Schätzung]:** alle CG-Schritte kosten 2,1 s bei 7320 Atomen [Doc]. Vier Karten würden das im besten Fall auf 0,7 bis 0,9 s bringen; der Austausch über PCIe (Randanteil vielleicht ein Drittel von 84 MB je Anwendung, rund 5 ms bei 6,5 GB/s, bei etwa 40 Anwendungen je Geometrie 0,2 s) frisst einen Teil. Netto höchstens 1 bis 1,5 s von 10,9 s, bei großem Aufwand.
- **Urteil:** bei 7320 Atomen nicht lohnend. Der Nutzen beginnt dort, wo eine Karte nicht mehr reicht: der Gerätespeicher bei 7320 Atomen liegt nach meiner Überschlagsrechnung aus den Mustern (Orbitale 0,088, `F C` 0,324, Integrale 0,113 der 174^2 Blockpaare [M-heute]) bei 3 bis 4 GB, 20 GB reichen also grob bis 35000 bis 40000 Atome Polymer. Erst danach wäre die Aufteilung ein Ermöglicher, kein Beschleuniger.

### 3.8 FP64-Residuum auf der Karte (nur H200)

Das Geräte-Residuum ist FP32 und deshalb auf `scf_threshold >= 1e-5` und 25 SCF-Schritte beschränkt (`xtb_local_density.cpp:144, 474`). Auf einer Karte mit vollem FP64 (H200) fällt die Beschränkung mit `cublasDgemmBatched` weg. Auf A4500/5090 nicht sinnvoll.

---

## 4. gfn1/gfn2, dichter Pfad auf CUDA

Dateien: `cuda/xtb_gpu_context.cu` (im Folgenden `ctx`), `xtb_gpu_method.cpp` (`wrap`). Wo `local` nicht geht (kleine Lücke, Metalle, offene Schale, Zelle, unter etwa 1400 Atomen), bleibt dies der Pfad.

### 4.1 Der Abstand zur Intel-Karte ist der stärkste Hinweis auf Reserve

MD-Schritt gfn2: eine A4500 bei 2910 Atomen 2,90 s (28.12., n = 3) bzw. 3,40 s (30.12., andere Zählweise) [Doc]; eine Arc Pro B70 bei 2820 Atomen 0,82 s je Geometrie [Doc, `SQM_PLATFORM_TASKS`]. Beide Karten liegen in FP32 nominell in derselben Klasse. Der Vergleich ist unsauber (anderer Prozessor für die Host-Anteile, leicht anderes System, 16-Bit-Produkte nur auf Intel), deshalb leite ich keine Zielzahl daraus ab. Er zeigt aber, dass der Rückstand Faktor 3 bis 4 beträgt und nicht in der Hardware allein liegt.

### 4.2 Auf Intel bewährt, auf CUDA übersetzt, aber nicht erreichbar (Rang 1 für den dichten Pfad)

[Code, vom Unteragenten gelesen, von mir an drei Stellen bestätigt: `wrap:1169-1171`, `ctx:12398-12400`, `ctx:17593-17638`.]

| Technik | Zustand auf CUDA | Gewinn auf Intel [Doc] |
|---|---|---|
| Früher FP32-Pseudoschritt (bis max\|dq\| 1,5) | `setPseudoEarlyMaxDq(1.5)` nur unter `USE_SYCL` (`wrap:1169`) | 2910 Atome: gfn2 5,9 auf 4,9 s, gfn1 10,9 auf 7,4 s |
| Orbitale der vorigen Geometrie (`carryOrbitals`) | übersetzt, Aufrufstelle nur SYCL (`ctx:10339-10350`) | MD-Schritt rund 20 % kürzer ab 1410 Atomen |
| Fragment-Start (`fragmentOrbitals`) | Platzhalter auf CUDA (`ctx:8657`) | Einzelpunkt 12 bis 40 % kürzer |
| Nur Normen statt Orthonormierung, `G_vv` behalten, Überlappung aus theta | fehlt (`ctx:7490, 7501` unter `USE_SYCL`) | zusammen 10 bis 17 % je MD-Schritt |
| Produkte auf dem Paarmuster (`patternTimes`, `patternOuter`) | übersetzt, aber tot: `buildPatternBlocks` nur unter `USE_SYCL` (`ctx:12398`) | 7320 Atome: Geometrie 9,8 auf 8,5 s |
| Dichte aus FP32-Produkten mit exakter Summe, Dichte aus ihrer Änderung (`densitySplit`, `densityDelta`) | fehlt; CUDA nimmt FP64 `k_density_sp_sym` | Teil der obigen Summen |
| Dichte und Orbitale bei kleinen Systemen auf der Karte lassen (`lazyHostWavefunction`) | fehlt (`wrap:370-372`) | nicht einzeln beziffert |

Bereits Standard auf CUDA (entgegen `TODO.md:215`, das sie noch als Kandidaten führt): FP64-Schritt nur für besetzte Orbitale, `W` aus `F C`, Paarkernel für S/H0 und Gradient, `k_atm32_triples`, `k_*_short`.

- **Warum liegen geblieben:** die Runde vom 27./28.12. hat nur C2 und den ersten Teil von C4 auf CUDA gebracht; der Rest von C4 (`SQM_PLATFORM_TASKS_2026-12.md`) braucht Ersatz für die Hilfsfunktionen der SYCL-Laufzeit (GEMM eines Dreiecks, `syr2k`, 16-Bit-Produkte).
- **Gewinn [Schätzung]:** die Intel-Zahlen addieren sich nicht, und sie wurden neben 16-Bit-Produkten gemessen. Für die A4500 erwarte ich für den MD-Schritt bei 2910 Atomen 2,9 s auf 1,9 bis 2,4 s (20 bis 35 %), für den Einzelpunkt 7,5 s auf 5,5 bis 6,5 s. Weil FP64 auf der A4500 relativ noch teurer ist als auf der B70, sollten Hebel, die FP64-Arbeit durch FP32 ersetzen, dort eher mehr bringen; belegt ist das nicht.
- **Aufwand:** je Technik klein bis mittel, zusammen groß. Reihenfolge nach Verhältnis: früher FP32-Schritt (eine Zeile plus Schranken prüfen), dann `carryOrbitals`, dann Normen/`G_vv`, dann Musterprodukte.
- **Risiko:** mittel. Der FP32-`syrk`-Versuch vom September gab 2,7 mEh Fehler und 16 statt 12 Iterationen; H4 (entartet) konvergiert auf Intel nicht mit gemischter Genauigkeit [Doc]. Jede Technik braucht den Gradientenvergleich gegen die CPU bei `-scf_threshold 1e-9` und FD.
- **Die billigste widerlegende Messung überhaupt:** `-scf_pseudo_diag_max_dq 1.5` auf der Kommandozeile, 2910 Atome, gfn2 und gfn1, eine A4500: Iterationen, Zeit, Energie gegen den Standard (0,3). Kein Quelltext nötig. Einschränkung: der explizite Wert setzt die allgemeine Grenze, nicht die frühe Grenze mit den Intel-Schranken für Lücke und Winkel; konvergiert es schlechter, ist das noch kein Urteil über die Intel-Form. Bringt es aber auch so nichts, ist der Hebel auf CUDA zweifelhaft.

### 4.3 Eigener Kachel-Dichtekernel als Standard für große Systeme

- **Stand [Doc]:** `CURCUMA_GPU_DENSITY_TILES=1`, eine A4500: Dichte 186 auf 107 ms (gfn2, 2910 Atome), 450 auf 191 ms (gfn1); MD-Schritt 3401 auf 3021 ms (-11 %) und 6202 auf 4974 ms (-20 %); bei 1410 Atomen 959 auf 977 ms (2 % langsamer). Nicht in der verteilten Dichte.
- **Offen ist nur die Schwelle.** Das ist ein gemessener Gewinn, der an einer fehlenden Entscheidung hängt. Messung: 1410, 2000, 2910 Atome, je n = 3, dann Schwelle nach Funktionszahl setzen.
- **Aufwand:** klein. **Risiko:** gering (gleiche Rechnung, andere Reihenfolge).

### 4.4 Mehr-GPU im dichten Pfad: Stand vor Dezember, seitdem umgangen

- **Befund [Code]:** seit 28.12. nimmt die FP64-Phase den Schritt für besetzte Orbitale auf einer Karte (`ctx:10394-10403`); die verteilte FP64-Lösung (`ctx:10487`) wird nur noch erreicht, wenn ein Pseudoschritt abgelehnt wird. `W` für den Gradienten geht über `weightedDensityF` auf einer Karte (`ctx:17593-17597`); das verteilte `W` verlangt `!w_from_goo` (`ctx:17638`). Der Kachel-Dichtekernel ist nicht in `densityPatternDistributed`. `-scf_precond frag` wird bei Mehr-GPU-Aufteilung ignoriert.
- **Letzte 4-GPU-Zahl [Doc]:** polymer_2x Einzelpunkt 86,5 s (16.10.2026, n = 1), davon FP64-Endlösung 27 s, drei volle FP32-Lösungen 18 s, acht Pseudoschritte je 2,9 s. Ob die Dezember-Standards das auf vier Karten verbessern oder verschlechtern, ist nicht gemessen. Auf Intel hat dieselbe Dichte-Aufteilung die MD-Schritte bei 2820 Atomen um 58 bis 85 % verlängert (`wrap:1217-1218` [Code-Kommentar]).
- **Zusatzbefund:** der exakte dichte Lauf bei 7320 Atomen auf einer A4500 scheitert am 30.12. (ein Lauf [Doc]); im September lief er (375 s, 16,1 GB). Ursache nicht dokumentiert. Vermutung des Unteragenten: Speicherspitze des neuen FP64-Schritts, weil `tightMemory` nur unter `USE_SYCL` aufgerufen wird (`ctx:10450, 12844`); ungeprüft.
- **Das verworfene "Pseudoschritt auf mehrere GPUs":** die 5 s von 90 waren eine Schätzung aus einer Zerlegung (F C + G 0,62 s, Rotation 0,24 s, S-Orthonormierung 1,42 s), kein Lauf [Doc, `GFN2_GPU_COST_PLAN.md:95-98`]. Die Prämisse hat sich bewegt: mit Normen statt Orthonormierung ist F C der größte Teil. Auf Intel brachte eine zweite Karte dafür 7 % bei 7320 Atomen (7,3 auf 6,8 s, n = 1 [Doc]). Erst nach 4.2 neu beurteilen.
- **Gewinn:** nicht schätzbar ohne Messung. Ich halte es für möglich, dass vier Karten mit den heutigen Standards bei 7320 Atomen kaum schneller sind als eine (sofern die eine läuft), weil die FP32-Phase und der besetzte FP64-Schritt einzelkartig sind.
- **Widerlegende Messung:** polymer_2x Einzelpunkt mit 1 und 4 Karten am heutigen Stand, mit `-verbosity 2`; dazu die Fehlermeldung des Einzelkartenlaufs lesen.
- **Nüchtern:** für 7320 Atome ist `local` (11 s auf einer Karte) dem dichten Pfad (86 s auf vier) um Faktor 8 voraus, wo es anwendbar ist. Mehr-GPU im dichten Pfad lohnt nur noch für Systeme, die `local` ablehnt.

### 4.5 FP64-Emulation von cuBLAS auf FP64-schwachen Karten

- **Was [Code]:** `CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH` (cuBLAS 13), genutzt nur im periodischen Pfad (`refineEigenFP64`, `ctx:10229-10246`) und in native QM (`cuda/qm_gpu_emulation.cuh`). `auto` verlangt überall Compute Capability >= 12; die A4500 (8.6) bekommt natives FP64 (`qm_gpu_emulation.cuh:76-95` von mir gelesen). Ob die Bibliothek den Modus auf 8.6 annimmt und wie schnell er ist, hat niemand gemessen (`TODO.md:389`).
- **Gemessen anderswo [Doc]:** RTX 5080: `dgemm` n = 2592 41,7 auf 6,7 ms (Faktor 6); 432 H2O FP64-Lösung 248 auf 158 ms. RTX 5090, RI-JK mit Emulation, kompaktem Kernel und Fit: (H2O)40 36,7 auf 17,0 s, C64H130 134,9 auf 53,0 s (n = 3). Gegenbeispiel: volle emulierte Lösung bei 216 H2O langsamer (564 auf 648 ms).
- **Bedeutung:** wenn die Emulation auf der A4500 läuft und dort ähnlich viel bringt, betrifft das die FP64-Produkte im dichten gfn-Pfad (FP64-Schritt), V_xc, RI-JK, RI-MP2. Das ist die Mikromessung mit dem größten Informationswert.
- **Widerlegende Messung:** `cublasDgemm` n = 2592 und n = 6000 mit und ohne Emulationsmodus auf einer A4500, Ergebnis gegen natives FP64 auf 1e-12 vergleichen. Fünf Minuten Kartenzeit. Lehnt die Bibliothek den Modus ab oder ist er unter Faktor 1,5: Thema für diese Karte erledigt.
- **Karte:** A4500, GTX 1660 offen; 5080/5090 gemessen; H200 unnötig.

### 4.6 Setup und Anteile außerhalb der SCF im dichten Pfad

Die einzige Aufschlüsselung ist vom 29.09.2026 (polymer_2x, rund 13 s [Doc]). Seit Oktober liegen D4, D3, Multipol-Matrizen, Abstoßung und CN auf der Karte, seit 27.12. die Paarkernel. **Eine CUDA-Messung des Setups bei 1410 bis 7320 Atomen nach dem 27.12. gibt es nicht**; Plugin-Start, cuSOLVER-Handles und der erste Aufruf sind nie getrennt gemessen. Auf dem Host bleiben: Aufbau des Broyden-Vorkonditionierers, Solvatationsterme (`deviceHostTerms()` auf CUDA falsch), die spinpolarisierte Schleife. Messung: ein Lauf je Größe mit `-verbosity 2`. Erst danach lässt sich sagen, ob hier etwas zu holen ist.

### 4.7 Durchsatz vieler kleiner Moleküle auf vier Karten

Vorhanden und gemessen [Doc]: `GpuDevicePool`, 8 x 1410 Atome gfn2: 100 / 28,5 / 25 s mit 1 / 4 / 8 Plätzen (September). Für kleine Moleküle verliert die Karte gegen die CPU (40 Konformere mit 90 Atomen: 2,0 s auf vier Karten gegen 0,58 s auf 36 CPU-Arbeitern). MPS wurde nie probiert; bei dieser Ausgangslage sehe ich keinen Grund dafür.

---

## 5. Native QM (HF, KS-DFT, MP2, RI) auf CUDA

Dateien: `qm_methods/qm_scf.cpp`, `qm_engine.{h,cpp}`, `cuda/qm_gpu_*.cu`. **Alle CUDA-Zahlen stammen von einer RTX 5090, meist n = 1. Für A4500, 5080, H200 gibt es keine.**

### 5.1 Vorhandene Schalter auf CUDA messen und entscheiden (Rang 1 für QM, kein Quelltext)

| Schalter | Standard auf CUDA [Code] | Gemessen wo [Doc] |
|---|---|---|
| `-qm.gpu_j_engine` (J ohne K für reine Funktionale) | `auto` = nur SYCL (`qm_scf.cpp:2098`) | B70: J/K-Aufbauten C18H32O16 (636 Funktionen) 8,16 auf 0,95 s, Lauf 16,6 auf 8,2 s; Benzol/def2-TZVP 14,0 auf 1,2 s. CUDA "6,96 auf 2,85 s" (`TODO.md:229`) **ohne Karte, System, n** |
| `-qm.gpu_xc_fp32` | `auto` = aus (`qm_scf.cpp:1875`) | B70: tpss C18H32O16 32,5 auf 18,2 s; CUDA nur gqc 39,1 auf 36,5 s mit mehr Iterationen |
| `-qm.gpu_xc_ao_cache` | 0 | nur B70 |
| `-qm.gpu_xc_incremental` | 0 | B70: pbe 31,6 auf 23,4 s; CUDA nicht gebaut |
| f-Kernel für J/K | CMake `CURCUMA_CUDA_MD_F` aus | 5090: Koffein pbe/def2-TZVP 230,7 auf 164,8 s (n = 1) |
| `-qm.gpu_eri_precision auto` | an, wenn das Kartenattribut FP32:FP64 >= 16 und >= 150 Funktionen (`qm_scf.cpp:1846`) | 5090: Schleife 10 bis 23 % kürzer, +1 bis +2 Iterationen |

- **Offene Vorfrage:** welchen Wert `cudaDevAttrSingleToDoublePrecisionPerfRatio` auf der A4500 liefert. `docs/MULTI_GPU.md` nennt für diese Karte sowohl 6,6-fach (Zeile 66) als auch 1/64 (Zeile 362), der Auftrag 1/32. Liefert das Attribut unter 16, ist die FP32-Phase der direkten J/K dort stillschweigend aus.
- **Gewinn:** für reine Funktionale ist J ohne K der größte Einzelposten; auf der B70 halbiert er den Lauf. Auf CUDA unbelegt. Ich nenne keine Zahl, bis der Lauf mit Karte, System und n vorliegt.
- **Risiko:** `gpu_j_engine` mit der FP32-Schranke 1e-7 brauchte bei Benzol/pbe und Schwelle 1e-10 28 bis 59 statt 20 Iterationen (`qm_scf.cpp:2104`, Kommentar); ein Test flackert (`TODO.md:222`).
- **Messung:** je Schalter Koffein und C18H32O16, pbe und b3lyp, def2-SVP, an gegen aus, n = 3, auf einer A4500 und einer 5090; `ctest -L qm_gpu` dazu.

### 5.2 Mehr-GPU für direkte J/K und V_xc (Rang 2 für QM, größter Mehr-GPU-Hebel)

- **Stand [Code]:** kein Mehr-GPU-Pfad. `QMEngine` hält ein `m_gpu_device` (`qm_engine.h:858`); jedes Geräteobjekt setzt eine Karte. Q-G6 (Quartettbündel über den Gerätepool) steht im Fahrplan und wurde nie begonnen.
- **Warum es natürlich teilbar ist:** die Quartettlisten je Klasse sind unabhängig, jede Karte braucht nur `P` (n^2, bei 1930 Funktionen 30 MB) und liefert J/K-Teile derselben Größe zurück; die Summen nutzen schon Atomics, Bitgleichheit steht also nicht auf dem Spiel. V_xc: Gitterblöcke sind unabhängig und ohne FP-Atomics. PCIe ohne NVLink stört bei diesen Datenmengen nicht.
- **Rechnung [Schätzung] aus den 5090-Anteilen [Doc]:** C80H162/def2-SVP, J/K 89 % einer 15,4-s-Schleife. Vier Karten mit Wirkungsgrad 3,5 auf den J/K-Teil: Schleife 15,4 auf 5,6 s (Faktor 2,75). Die Wanduhr hat aber 25,3 s, etwa die Hälfte ist Host-Setup: 25,3 auf 15,5 s (Faktor 1,6). Auf der A4500 ist der J/K-Anteil vermutlich höher (FP64-gebundene Kernel), die Wirkung also eher größer; ungemessen.
- **Aufwand:** mittel bis groß (Gerätetabellen je Karte, Verteilung nach Kosten der Klassen, Reduktion auf dem Host; die residente SCF-Schleife bleibt auf Karte 0).
- **Risiko:** gering für die Genauigkeit; Iterationszahlen schwanken schon heute um 19 bis 22 wegen der Atomics (`TODO.md:352`).
- **Widerlegende Messung:** zwei Prozesse auf zwei Karten rechnen gleichzeitig dieselbe direkte J/K-Rechnung. Bricht die Zeit je Prozess um mehr als 15 % ein (Host-Threads, Speicherbandbreite), trägt die Rechnung nicht.

### 5.3 V_xc: FP64-Produkte sind der Hauptposten

- **Stand [Doc]:** einziges großes KS-Profil ist von Intel (117 Atome, 1080 Funktionen, B70): pbe V_xc 33 von 34 s, b3lyp 29 von 69 s, Eigenlöser 0,7 s. Auf der 5090 bei Benzol: "die FP64-GEMMs dominieren"; Meta-GGA: Matrixprodukte 93 % von V_xc. **Oberhalb von 246 Funktionen gibt es kein CUDA-KS-Profil.**
- **Hebel:** (a) `gpu_xc_fp32` und `gpu_xc_incremental` aus 5.1; (b) V_xc über besetzte Orbitale in der residenten Schleife (auf Intel tpss 14,4 auf 12,0 s, mit nvcc nie übersetzt); (c) FP64-Emulation aus 4.5 (5090, gqc: 43,5 auf 20,6 s, n = 1); (d) Rückprodukt `W = phi^T Y` als größter Einzelposten (`TODO.md:219`).
- **Karte:** auf der A4500 sind FP64-GEMMs der Engpass schlechthin; dort sollte (a) mehr bringen als auf der 5090, sofern die Iterationszahl hält.
- **Messung:** ein KS-Profil pbe und b3lyp bei rund 1000 Funktionen auf einer A4500 (`-verbosity 2`). Liegt V_xc dort unter 40 % der Schleife, ist die Reihenfolge dieses Abschnitts falsch.

### 5.4 Kernel aus der SYCL-Spur, die CUDA fehlen

[Doc, B70; CUDA-Zustand vom Unteragenten gelesen, von mir nicht einzeln geprüft]

- 2e-Gradient mit dem MD-Kernel: Koffein 7,57 auf 0,82 s; mit f-Schalen 62,5 auf 32,9 s. CUDA hat keine f-Spezialisierung im Gradienten.
- 16 statt 4 Blöcke je SM im generischen f/g-Kernel: 146 auf 64 s.
- Regel "direkte SCF ab 110 Funktionen" (SYCL) gegen 200 (CUDA).
- Warmstart mit FP32-Phase: 2 bis 12 %.

Die Gewinne sind Intel-Zahlen; die Kernelformen wurden für eine andere Architektur abgestimmt. Ich erwarte auf CUDA kleinere Faktoren und nenne keine.

### 5.5 Host-Setup

Bei großen Alkanen ist etwa die Hälfte der Wanduhr Host-Setup (1e-Integrale, Tabellen; 5090, Oktober [Doc]). Das ist der von der SCF unabhängige Teil für QM, und er begrenzt jeden J/K-Hebel (siehe 5.2). Seit Oktober nicht neu gemessen. Auf dem i9-10980XE mit 18 Kernen dürfte er größer sein als auf dem Rechner der 5090.

### 5.6 MP2, RI-MP2, Doppelhybride

- RI-MP2 C40H82: 5090 68,3 s gegen CPU 100,0 s (n = 1), Geräte-GEMM 49,7 s; die 24-Thread-CPU ist in FP64 so schnell wie die 5090 [Doc]. Auf einer A4500 verliert die Karte also voraussichtlich, es sei denn 4.5 trägt. Über besetzte i ist RI-MP2 auf mehrere Karten teilbar.
- Doppelhybrid-Gradient: PT2-Zwischengrößen auf dem Host (gezählt `qm_dh_grad_pt2`); Koffein 121,0 auf 14,6 s (5090, Median aus 3), wobei ein Teil ein hängender CPU-Z-Vektor ist.
- Kein eigener Hebel vor 4.5 und 5.2.

---

## 6. Rangfolge

### Stufe 0: Messungen ohne Quelltext (zuerst; jede entscheidet über einen Hebel)

Alle brauchen die Karten und damit die Absprache mit der anderen Sitzung.

| Nr. | Messung | Dauer | entscheidet |
|---|---|---|---|
| M1 | `-gpu cuda -large_system_mode local`, 7320 und 2910 Atome, `CURCUMA_LOCAL_TRACE=1 -verbosity 2` | 2 min | 3.1, 3.5, 3.6: wohin die nicht aufgeschlüsselten 4,7 s gehen |
| M2 | `cublasDgemm` n = 2592/6000 mit FP64-Emulation auf A4500 | 5 min | 4.5, 5.3, 5.6 |
| M3 | `cublasSgemmBatched` 110x72 und `sgemm` n = 4000 mit TF32 | 5 min | 3.4 und 16-Bit-Produkte im dichten Pfad |
| M4 | `-scf_pseudo_diag_max_dq 1.5`, 2910 Atome, gfn1/gfn2 | 5 min | 4.2, erster Teil |
| M5 | polymer_2x dicht, 1 und 4 Karten, heutiger Stand | 10 min | 4.4, dazu die Ursache des Fehlschlags |
| M6 | QM-Schalter aus 5.1 an/aus, Attribut FP32:FP64 ausgeben | 30 min | 5.1 |
| M7 | `P`-Differenz Karte/Host nach Geräteschritt 1, 2, 3 | 5 min (kleine Diagnoseänderung) | 3.2 |

### Hebel nach erwartetem Nutzen je Aufwand

| Rang | Hebel | Erwartung | Herkunft | Aufwand | Karten |
|---:|---|---|---|---|---|
| 1 | QM: vorhandene Schalter messen und Standards setzen (5.1) | reine Funktionale: Lauf bis etwa halbiert (nur B70 belegt) | Doc, fremde Karte | sehr klein | eine |
| 2 | SQM dicht: Kachel-Dichte als Standard ab Schwelle (4.3) | MD-Schritt -11 % (gfn2), -20 % (gfn1) bei 2910 Atomen | gemessen A4500 | klein | eine |
| 3 | SQM `local`: Dichte auf der Karte mit Abschluss-Neubau (3.2) | 0,25 bis 0,4 s von 10,9 s; Voraussetzung für Rang 5 | 0,40 s gemessen, Rest Schätzung | klein | eine |
| 4 | SQM dicht: Intel-Techniken freischalten (4.2) | MD-Schritt 2910 Atome 2,9 auf 1,9 bis 2,4 s | Schätzung aus Intel-Zahlen | groß, in Stufen | eine |
| 5 | SQM `local`: Host-Anteile auf die Karte (3.1) | 10,9 auf 8,4 bis 10,3 s je nach Stufe; Obergrenze 3,2 s gemessen | Obergrenze gemessen, Rest Schätzung | mittel bis groß | eine |
| 6 | QM: Mehr-GPU für direkte J/K, dann V_xc (5.2) | Schleife bis 2,75-fach, Wanduhr etwa 1,6-fach (aus 5090-Anteilen) | Schätzung | mittel bis groß | vier |
| 7 | SQM `local`: eigener Blockprodukt-Kernel (3.3), mit TF32 falls M3 trägt | 0,5 bis 1,2 s von 10,9 s | Schätzung, ROCm 1,29-fach gemessen | mittel | eine |
| 8 | FP64-Emulation auf A4500 einschalten (4.5), falls M2 trägt | unbekannt; 5080: dgemm 6-fach | fremde Karte | klein nach M2 | eine |
| 9 | SQM dicht: Mehr-GPU-Wege an die Dezember-Standards anpassen (4.4) | unbekannt | keine | mittel | vier |
| 10 | SQM `local`: `C` resident, gepinnte Puffer (3.5) | 0,2 bis 0,4 s | Schätzung | klein | eine |
| 11 | SQM `local` auf mehreren Karten (3.7) | höchstens 1 bis 1,5 s bei 7320 Atomen; Ermöglicher ab etwa 35000 Atomen | Schätzung | groß | vier |

Nach Kartenklasse: auf 5090/5080 rücken Rang 5 (Host-Anteile) und 5.5 (QM-Setup) nach oben, weil die Karte die FP32-Arbeit mehrfach schneller erledigt; Rang 8 ist dort schon gemessen. Auf der H200 entfallen Rang 8 und die meisten FP32-Umwege; dort sind 3.8 und `-scf_pseudo_diag_fp64` bei vollem FP64 (`TODO.md:293`, seit September offen) die Fragen.

---

## 7. Nicht erneut versuchen

| Thema | Grund |
|---|---|
| Dichte per FP32-`syrk` je Karte | gemessen: 2,7 mEh Fehler, 16 statt 12 Iterationen, 178 gegen 113 s (4x A4500). Die inkrementelle Form (4.2) ist etwas anderes |
| Prozessgitter 2x2, Blockgröße des verteilten Lösers | gemessen, kein Gewinn |
| `cublasMpTrsm` für die Rücktransformation | gemessen: 10,6 / 20,8 / 10,9 s auf 1 / 2 / 4 Karten; ersetzt |
| cusolverMg in FP32 | liefert bei großem n falsche Eigenvektoren |
| Explizites L^-1 mit `trmm` auf CUDA | gemessen A4500: 0,98 bis 1,07 von `trsm` |
| Teilspektrum (`syevdx`) | die Tridiagonalisierung dominiert; das gilt unabhängig von der Karte (gemessen nur 5080) |
| Orthonormalisierung/Dichte in reinem FP32 | 5e-5 bis 7e-5 Eh falsch (CPU-Sonde) |
| Größenklassen mit cuBLAS | gemessen langsamer; durch 3.3 ersetzt, nicht wiederholen |
| Orbitale der vorigen Geometrie im `local`-Modus | höchstens 5 % (76 von 1600 ms), Drift der abgeschnittenen Orbitale |
| RI-JK auf der Karte gegen exakt-direkt | 2,7- bis 3,6-mal langsamer als direkt (5090, n = 3). Vorbehalt: auf der A4500 ungemessen, dort sind die direkten Kernel FP64-gebunden; erst nach M2 und M6 beurteilen |
| occ-RI-K, Q-Index-Kompression | gemessene No-Gos (SCF konvergiert nicht; kein abschneidbares Spektrum) |
| COSX/RIJCOSX | in keinem gemessenen Fall schneller als exakt |
| Fragment-Startdichte für HF/DFT | 13 gegen 14 und 45 gegen 43 Iterationen |
| FP32-Eigenlöser in der QM-Geräteschleife | Eigenlöser ist 7 % der Schleife; höchstens 4 % |
| MD-Integrator auf der Karte | Host-Integrator 0,057 ms von 30 ms je Schritt (ROCm gemessen) |
| Delta-ML-Labels, MPS für kleine Moleküle | Karte 4- bis 16-mal langsamer als CPU bei kleinen Molekülen |
| Vier W-Produkte als ein Batch-DGEMM, `cublasDsyr2k` für V_xc | gemessen 3-mal langsamer bzw. 40 ms je Aufruf |

GFN-FF: nichts Großes gefunden. Einziger offener CUDA-Punkt mit Zahl ist der matrixfreie FP32-Matvec der EEQ (auf ROCm Standard, kein CUDA-Gegenstück): höchstens 4,7 von 30 ms bei 7320 Atomen [Schätzung im Doc, nicht gelaufen].

---

## 8. Prämissen früherer "lohnt nicht"-Urteile

| Urteil | gemessen? | Karte, Engpass | gilt es noch? |
|---|---|---|---|
| Orthonormalisierung inkrementell auf der Karte lohnt nicht (31.12.) | ja | A4500, PCIe 3; Engpass Übertragung von `S C` (192 MB je Schritt) | nein, am 02.01. mit residentem Stand widerlegt (12,58 auf 11,27 s) |
| Größenklassen langsamer (02.01.) | ja | A4500; Engpass cuBLAS-Aufwand je Matrix | nur für cuBLAS; spricht für einen eigenen Kernel |
| Pseudoschritt auf mehrere GPUs (15.10.) | nein, Schätzung aus Zerlegung | 4x A4500; Engpass S-Orthonormierung | Prämisse überholt (Normen statt Orthonormierung auf Intel) |
| Teilspektrum netto neutral | ja | RTX 5080 | ja, die Begründung hängt nicht an der Karte |
| Emulierte volle Lösung langsamer | ja | RTX 5080, 216 H2O (klein) | nur für kleine Systeme; bei 432 H2O schon schneller |
| RI-JK auf der Karte langsamer als direkt | ja, n = 3 | RTX 5090 | auf A4500 offen |
| QM-Gradienten langsamer als CPU | ja | ROCm RX 9060 XT, nicht getunt | sagt nichts über CUDA |
| Lokaler Löser für HF/DFT lohnt nicht | ja | CPU: Eigenlösung + Dichte 5,9 von 308 s | ja, solange J/K und V_xc dominieren |
| `local` auf Intel bei 7320 Atomen: eigener Kernel ohne Gewinn | ja, n = 2 | B70 | auf CUDA nie geprüft; ROCm zeigt das Gegenteil |
| J-Engine "auf CUDA nicht gemessen" / "6,96 auf 2,85 s" | widersprüchlich | unbekannt | Zahl ohne Herkunft, neu messen |

### Von mir am Code bestätigte Aussagen der Unteragenten

`wrap:1169-1171` (früher FP32-Schritt nur SYCL), `ctx:12398-12400` (`buildPatternBlocks` nur SYCL), `ctx:17593-17638` (`W` einzelkartig beim besetzten Schritt), `qm_scf.cpp:2098` (`gpu_j_engine` auto = SYCL), `qm_scf.cpp:1875` (`gpu_xc_fp32` auto = SYCL), `qm_scf.cpp:1846` (FP32-Phase ab Verhältnis 16 und 150 Funktionen), `qm_gpu_emulation.cuh:76-95` (Emulation `auto` ab Compute Capability 12).

### Widersprüche zwischen Dokumenten und Code (zum Nachziehen)

- `TODO.md:215` und `SQM_PLATFORM_TASKS_2026-12.md` führen `pseudoDiagStepOcc64`, `fockTimesC`, `splitProduct`, `weightedDensityF`, `k_*_short`, Paarkernel und `k_atm32_triples` als Kandidaten; sie sind auf CUDA Standard.
- `TODO.md:296` "n_eig = 0, Grund unbekannt": der Grund steht in `xtb_native.cpp:1948-1962` (netto neutral auf der 5080; auf dem Gerätepotential-Pfad bräuchte die Nachlösung die Host-D4-Gewichte).
- `GFN2_GPU_COST_PLAN.md` und `GPU_PARITY_CUDA_ROCM.md` nennen `-scf_pseudo_diag(_fp64)` opt-in bzw. aus; beide sind Standard (`wrap:1162-1168`).
- `GPU_TUNING.md` nennt das `W` des Gradienten verteilt; mit dem Standard nicht mehr.
- `QM_GPU_ROADMAP.md`: "FP32 nur für RI-JK" und "FP32-Phasen des XC-Teils nicht umgesetzt"; beides gibt es.
- `QM_LEVER_AUDIT_2026-12.md` und `QM_STATUS.md`: "ROCm ohne QM"; der Baum hat 34 `rocm/qm_hip_*`-Dateien.
- `MULTI_GPU.md:66` und `:362` widersprechen sich beim FP32:FP64-Verhältnis der A4500.
- `PERFORMANCE_TABLE.md` hat keinen CUDA-Block.

---

## 9. Was nicht geprüft werden konnte

- Jede Aussage über das Verhalten auf der Karte: nichts lief auf einer GPU. Insbesondere die Aufteilung der rund 7,3 s Löserzeit im `local`-GPU-Lauf (nur 2,1 s Schritte und 0,5 s Hochladen sind dokumentiert).
- Ob die Host-Anteile im `local`-GPU-Lauf dieselben 3,2 s kosten wie im CPU-Lauf (aus dem Code geschlossen).
- Die Hypothese H1 zur Dichte; sie beruht auf Codelesung, einer Größenabschätzung und den Korrekturgrößen aus dem CPU-Lauf.
- Ob cuBLAS FP64-Emulation auf Compute Capability 8.6 annimmt; ob TF32 bei `cublasSgemmBatched` wirkt.
- Der Wert des FP32:FP64-Attributs der A4500.
- Ursache des Fehlschlags des dichten Laufs bei 7320 Atomen auf einer A4500 und des cusolverMg-Abbruchs bei gfn1 mit vier Karten.
- Herkunft des heutigen `release/curcuma` (nur Dateizeit und Übereinstimmung der Gesamtzeit mit dem Dokument).
- Meine beiden CPU-Läufe sind n = 1; der erste lief mit `-verbosity 3` (29739 Ausgabezeilen), der zweite mit `-verbosity 2`. Die SCF-Zeiten stimmen auf 0,3 % überein (15,74 und 15,79 s).
- Die CUDA-Zustände in 5.4 und die Mehr-GPU-Gatter in 4.4 über die drei bestätigten Stellen hinaus.
- Vault-Laborjournale habe ich nur nach Zahlen zu 7320 Atomen durchsucht, nicht vollständig gelesen.
- ROCm-Ergebnisse für gfn1/gfn2 außerhalb von `local`: vom Unteragenten nur in der Paritätsliste B2 bis B8 erfasst; dort liegt nichts, was auf CUDA fehlt und Gewicht hat.

---

## 10. Abarbeitung

Alle Messungen: i9-10980XE, RTX A4500, 02.01.2027.

### M1: Spur des `local`-Laufs (7320 Atome, gfn2, eine Karte, 8 Threads, Dichte auf dem Host, n = 1)

| Posten | Zeit |
|---|---:|
| Summe laut Programm | 10,72 s |
| außerhalb des Lösers (Setup 0,24, vor SCF 0,27, SCF-Rest 1,43, nach SCF 0,43, Gradient 0,83) | 3,20 s |
| Stücke, Blöcke, Überlappung (einmal) | 0,81 s |
| Karte: CG-Schritte / Residuum / Metrik / Packen und Laden / Herunterladen / Blocklisten | 2,08 / 0,77 / 0,61 / 0,49 / 0,17 / 0,04 s |
| Dichte auf dem Host (12 Schritte) | 1,69 s |
| Orthonormalisierung (erster Schritt auf dem Host) / `F` in Blöcke | 0,43 / 0,19 s |

Damit ist der Host-Anteil von 3,2 s aus Abschnitt 2 im Kartenlauf bestätigt.

### M2, M3: cuBLAS auf der A4500 (eigenständiger Test, je Größe n = 1)

- **FP64-Emulation** (`CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH` mit `CUBLAS_EMULATION_STRATEGY_EAGER`; ohne die Strategie passiert nichts): `dgemm` n = 2592
  96,7 auf 18,8 ms (5,2-fach), n = 6000 1178 auf 170 ms (6,9-fach), relative Abweichung höchstens 8e-15.
- **TF32:** `sgemm` n = 2592/6000 2,6-fach (Genauigkeit nicht gemessen); `cublasSgemmBatched` 110x72 und 72x72 ignoriert den Modus (bitgleich, gleiche Zeit).
  Damit entfällt Abschnitt 3.4 für die Batch-Produkte.

### M6: Schalter der nativen QM (Rang 1), und was davon Standard wurde

def2-SVP, 16 Threads, Wanduhr, Median aus 3 Läufen; Energien je Methode auf 8 Nachkommastellen gleich.

| | Standard vorher | FP32 in V_xc + inkrementell | dazu Emulation |
|---|---:|---:|---:|
| Trisaccharid (636 Funktionen), b3lyp | 46,7 s | 28,1 s | 26,5 s |
| Trisaccharid, pbe | 51,9 s | 30,8 s | 29,3 s |
| Trisaccharid, tpss | 109,8 s | 58,8 s | 40,2 s |
| Koffein (246 Funktionen), tpss | 12,5 s | 7,7 s | 8,4 s |

- Trisaccharid pbe mit `-qm.ri jk`: 30,8 s, mit `gpu_ri_emulation` allein 30,8 s, mit allen Schaltern 11,3 s (n = 1).
- `-qm.gpu_j_engine on`: bei b3lyp ohne Wirkung, bei pbe am Trisaccharid **keine Konvergenz** (98 Iterationen). Bleibt aus.
- `gpu_xc_ao_cache` 0,5: unter 2 %. Bleibt aus.

Neue Standards mit `-gpu cuda` (Plugin-ABI 77):

| Schalter | `auto` heißt jetzt |
|---|---|
| `gpu_xc_fp32` | an bei FP32:FP64 >= 16 ab 150 Basisfunktionen |
| `gpu_xc_incremental` (-1) | 1e-3 unter derselben Bedingung; bei 114 Funktionen wich die Elektronenzahl um 2-3e-10 ab (Grenze der `xc`-Tests 1e-10) |
| `gpu_xc_emulation` | an ab 400 Basisfunktionen bei FP32:FP64 > 4 (Schwelle zwischen 246 und 636 gesetzt, nicht ausgemessen) |

Genauigkeit gegen die reine FP64-Rechnung auf der Karte (Koffein und Trisaccharid, pbe/b3lyp/tpss): Energie <= 2,3e-11 Eh, Gradient <= 4,5e-10 Eh/Å.
Nicht geprüft: 5090/5080, offene Schale, Doppelhybride, andere Basissätze, MD, Optimierung.

### M4 und Rang 2: dichter gfn-Pfad, beides jetzt Standard mit CUDA

SP mit Gradient, eine Karte, 8 Threads, Median aus 3; Energien auf 8 Nachkommastellen gleich.

| | vorher | eigener Dichtekernel | früher FP32-Schritt ohne Schranken | Standard jetzt |
|---|---:|---:|---:|---:|
| gfn2, 1410 Atome | 2,25 s | 2,34 s | 2,16 s | 2,26 s |
| gfn2, 2910 Atome | 7,45 s | 6,52 s | 6,77 s | 5,81 s |
| gfn1, 1410 Atome | 4,34 s | 4,33 s | 3,87 s | 3,90 s |
| gfn1, 2910 Atome | 14,30 s | 11,77 s | 11,64 s | 9,04 s |

(Mittlere zwei Spalten aus einer eigenen Reihe mit fast gleichen Ausgangswerten.) Standard jetzt: Dichtekernel ab 4000 Basisfunktionen
(`CURCUMA_GPU_DENSITY_TILES=0` schaltet ihn ab) und der frühe FP32-Schritt bis max|dq| 1,5 mit den strengeren Schranken, die im CUDA-Code schon standen.
Beim Umstellen gefunden: ohne gesetzte Variable stürzte der Kernel ab (`getenv` ungeprüft), behoben.

### Rang 8 für den dichten gfn-Pfad: FP64-Emulation bringt nichts (gemessen, nicht gebaut)

Emulation probeweise für alle Produkte des cuBLAS-Handles der gfn-Rechnung eingeschaltet, A4500, n = 3: gfn2/gfn1 bei 1410 und 2910 Atomen
innerhalb von 2 % gleich, Energien gleich; die Zeit je SCF-Iteration ist unverändert (2910 Atome: letzte Iteration 446 gegen 447 ms). Für die native QM
(V_xc) lohnt sie, siehe M6.
