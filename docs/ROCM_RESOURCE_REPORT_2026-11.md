# ROCm: Kernel-Ressourcenbericht (Nov 30, 2026)

Arbeitspaket P0b aus [ROCM_POTENTIAL_REVIEW_2026-11.md](ROCM_POTENTIAL_REVIEW_2026-11.md). 🤖 Compiler-Ausgabe, keine
Messung auf der GPU.

## Methode

- Stand: HEAD `9007fcec`, Ziel gfx1200 (RX 9060 XT), ROCm 7.2.4, `-O2`, Flags der Objekte aus
  `release/CMakeFiles/curcuma_rocm.dir/build.make` plus `-Rpass-analysis=kernel-resource-usage`; die drei Objekte
  `gfnff_rocm.hip`, `ewald_hip.hip`, `xtb_hip_context.hip` wurden nach `/tmp` übersetzt, der Build blieb unberührt.
- Auswertung: `scripts/rocm_resource_report.py` (Aufruf im Kopf der Datei). Es sind 434 Kernels (GFN-FF 145, Ewald 137,
  xTB 152; die Zahl zählt Template-Instanzen und rocPRIM-Kernels mit).
- "Occupancy" ist die Schätzung des Compilers aus VGPR- und LDS-Verbrauch (Waves je SIMD, Maximum 16). Sie sagt nichts
  über die tatsächliche Belegung zur Laufzeit, die zusätzlich von Blockgröße, LDS je CU und dem Startmuster abhängt.

## Ergebnis in Zahlen

- 434 Kernels, davon 12 mit VGPR-Spill oder Scratch.
- Occupancy-Schätzung 16: GFN-FF 127 von 145 Kernels, xTB 127 von 152, Ewald 137 von 137.
- Kleinste Schätzung: GFN-FF 5 (`k_hbonds_vir`), xTB 8 (13 Kernels).

## GFN-FF: Schlüsselkernels

| Kernel | VGPR | Spill | Scratch B/Lane | Occupancy | LDS B/Block |
|---|---|---|---|---|---|
| `k_coulomb_tiles_hip<32, 32>` | 50 | 0 | 0 | 13 | 2560 |
| `k_coulomb_tiles_hip<64, 64>` | 50 | 0 | 0 | 14 | 4608 |
| `k_coulomb_tiles_hip<128, 128>` | 50 | 0 | 0 | 15 | 8704 |
| `k_dispersion_gather_uv` | 76 | 0 | 0 | 16 | 8704 |
| `k_dispersion_gather` | 46 | 0 | 0 | 16 | 8704 |
| `k_repulsion_gather` | 43 | 0 | 0 | 16 | 6656 |
| `k_slot_gather` | 18 | 0 | 0 | 16 | 6144 |
| `k_bonds` | 46 | 0 | 0 | 16 | 512 |
| `k_cn_compute` / `k_cn_chainrule` | 44 / 29 | 0 | 0 | 16 | 0 |
| `k_hbonds<false>` / `k_hbonds<true>` | 205 / 217 | 0 | 0 | 7 / 6 | 512 |
| `k_hbonds_vir` | 255 | 10 | 44 | 5 | 2816 |

Lesart:
- Registerdruck begrenzt die GFN-FF-Paarkernels nicht (VGPR höchstens 76, geschätzte Occupancy 13 bis 16). Die Vermutung
  K6 (Occupancy "nie abgestimmt") ist für diese Kernels auf Compilerebene nicht gestützt. Ob die LDS-Reservierung der
  Gather-Kernels (6 bis 8,7 KB je Block bei 64-Lane-Start, K5) die Belegung zur Laufzeit begrenzt, hängt von der LDS-Größe
  je CU ab; dieser Wert wurde nicht geprüft.
- Registerschwer sind nur die HB-Kernels: `k_hbonds` (VGPR 205 bis 217, Occupancy 6 bis 7) und `k_hbonds_vir` mit 10
  gespillten VGPR und 44 B Scratch je Lane.

## xTB: Kernels mit Spill

| Kernel | VGPR | Spill VGPR | Scratch B/Lane | Occupancy |
|---|---|---|---|---|
| `k_grad_h0_pulay`, `k_grad_h0_pulay_spP` | 192 | 436 | 1296 | 8 |
| `k_multipole_ints`, `k_multipole_ints_sp` | 192 | 190 | 704 | 8 |
| `pbc_dev::k_grad_h0_pulay_pbc<true, true>` | 192 | 161 | 568 | 8 |
| `pbc_dev::k_grad_h0_pulay_pbc<false, true>` | 192 | 128 | 500 | 8 |
| `pbc_dev::k_mp_grad_pbc<true, true, true>` | 192 | 54 | 148 | 8 |
| `pbc_dev::k_mp_grad_pbc<true, false, false>` | 192 | 42 | 148 | 8 |
| `pbc_dev::k_mp_grad_pbc<false, false, false>` / `<false, true, true>` | 192 / 191 | 14 | 60 | 8 |
| `k_res_broyden_solve` (ein Thread) | 13 | 0 | 3376 | 16 |

Weitere schwere Kernels ohne Spill: `k_overlap_h0` (VGPR 174, Occupancy 8), `pbc_dev::k_multipole_ints_pbc` (174),
`pbc_dev::k_d4_atm_pbc_u` (179), `pbc_dev::k_overlap_h0_pbc_sh` (168, Occupancy 9).

Lesart:
- Die Kernels des Vakuumpfads mit Spill sind der Multipol-Integralaufbau und der Pulay-Gradient. Beide sind die
  Kandidaten aus P10 (S16, S17). Das Spill-Volumen (436 VGPR beim Pulay-Gradienten, bei 192 belegten VGPR) zeigt, dass
  der Compiler diese Kernels über das VGPR-Budget hinaus auslagert; die Kosten dafür wurden nicht gemessen.
- `k_res_broyden_solve` läuft mit einem Thread und hat Scratch für ein Stack-Array, das ist Absicht (feste
  Reihenfolge) und keine Occupancy-Frage.

## Folgerung für die Arbeitspakete

- **P6** (GFN-FF Occupancy): K5/K6 verlieren ihre Grundlage für die Paarkernels; offen bleiben `k_hbonds*` und die
  LDS-Größe der Gather-Kernels. P6 wird auf diese beiden Punkte plus `-O3` (K16) verkleinert.
- **P10** (SQM-Kernels): Der Multipol-Integralaufbau (`k_multipole_ints*`) und der Pulay-Gradient (`k_grad_h0_pulay*`)
  sind die ersten Ziele, weil sie als einzige im Vakuumpfad spillen. Erst die Phasentabelle (P0a) sagt, wie viel Zeit
  sie ausmachen.
- Der Befund ist ein Compilerbefund. Jede Umformung dieser Kernels verschiebt Bits (Trap in `ff_methods/CLAUDE.md`,
  "ROCm B2/L1"), die Abnahme bleibt der Vergleich gegen die CPU und das FD-Tor.
