# revgfnff react: lever search for reactive MD and reaction paths (Nov 28, 2026)

> Status: 🤖 AI-generated, ⚙️ machine-tested. Human production testing pending. No default changed. **GFN2 is not a
> reference**; where a reference is named it is an ATcT-derived bond dissociation energy quoted **from memory by the
> agent** (rounded, D0 at 0 K, no ZPE correction applied, column "ref D0" below). These numbers must be checked
> against ATcT before any use; the force-field errors discussed are 2-10x larger than the plausible quote error.

Base `89cc6093` (branch `agent/lever-react`), binary `release_m/curcuma` (md5 `8eeeaf26...`) for every baseline,
worktree build `release/curcuma` (md5 `5b186d8b...`, same CMake options, CPU) for the prototype. 1 thread per
process, at most 3 processes, each in a `systemd-run --user --scope -p MemoryMax=12G` scope; every MD with
`-gfnff.disp_c6_fused false`. Scripts and raw data: `_lev/` (untracked).

## 0. Briefing (recommendation first)

- **Best lever found: radical hybridisation rule** (`-gfnff.rev_radical_hyb`, prototype, opt-in, 34 lines). GFN-FF sets
  sp/sp2 from the neighbour count, so OH, NH, CH, CH2, NH2, CH3 and the C of isoformyl COH take multiple-bond rows of
  the bond-strength matrix with no pi partner. The rule gives such C/N/O atoms the sp3 row. Effect: stepwise X-H bond
  energies against ATcT: mean |error| 43.7 -> 19.6 kcal/mol (n = 10 bonds); the WGS COH sink disappears (COH in
  0.99/0.95/0.37 of the frames -> 0.00/0.01/0.11, CO2 formed 1/3 -> 3/3 runs, n = 3 seeds). Cost: GMTKN55 mean set MAD
  unchanged (109.605 -> 109.668), but Rule B is violated on 10 sets (largest WCPT18 +9.5, n = 18); the WGS runs run
  hotter (fraction above 1.5 T0 0.04-0.06 -> 0.11-0.13). Not ready as a default; a candidate for a react-only scope.
- **The causal statement "no attraction before bond perception explains Haber 0/6 and the inert soup" is not supported**
  by this work. The pre-formation barrier exists (+5.6 to +16.4 kcal/mol, table 2), but removing it by an emulation
  (formation/transition window moved outward) changes neither result: Haber gas 0/3 N-H, soup 0/3 C-C/C-N/C-O (n = 3
  each). In the soup heavy-atom contacts below 2.5 A occur in 1-20 of 600 frames; N + H2 (not N + H) is the relevant
  Haber step and its revgfnff barrier is lower than GFN2's (C2v rigid +14.3 vs +30.2).
- **The second lever (radical-pair window)** is only described: an earlier transition window removes the barrier for
  every radical pair scanned (with the rule above: <= 3.0 kcal/mol), but the global form of the emulation pulls
  hydrogen bonds into the window (w8 rebuilds 12 -> 608 per ps) and must be restricted to pairs with free valence on
  both atoms (new code, M).
- Operator data needed: ATcT stepwise BDE (O, N, C hydrides, HCO, COH, HOCO), CCSD(T)/MRCI radical recombination
  curves (H + CH3, CH3 + CH3, OH + H, NH2 + H), COH-HCO energy gap.

## 1. Deficits (a)-(h): term-level cause, checked or not

| | deficit | cause on term level (this work, n = 1 geometry unless stated) | status |
|---|---|---|---|
| a | WGS sink COH | C of COH has 1 neighbour -> hyb 1 (sp); O hyb 3; `bsmat`/CO override give bstr 1.782 and fpi 1.586, fc = -0.3867 Eh, 94 % of CO (-0.4095); HCO (C sp2) -0.1835 (`-verbosity 3` BOND_FACTORS). Same in gfnff; revgfnff mg3 depth scales with fc | confirmed, lever L1 |
| a' | HCO energetics | linear vs bent HCO switch hyb of C (1 vs 2) and with it the triple/double C-O row: rigid linear CO + H on C -152.2 kcal/mol (rev), bent optimised HCO +87.7 above CO + H (ATcT D0 ~15 bound); a geometry-triggered discontinuity of the perception | new, not fixed |
| b | no attraction before perception | before formation the pair is non-bonded repulsion only (+5.6 to +16.4 at 1.55-2.35 A, table 2), GFN2 attractive from 2.2-2.9 A; the revgfnff well itself has a GFN2-like tail when it exists (ch3hp: -63.7/-69.8 at 1.6 A, ohh -59.4/-58.1) | confirmed statically, **not** the cause of the MD patterns (section 4) |
| b' | radical over-binding | diatomic radicals far too deep: OH 211.5 / NH 162.3 / CH 136.7 vs ATcT 101.8 / 79.0 / 79.9; the second X-H too weak (HO-H 89.3 vs 118.1, H2C-H 57.5 vs 109.0); CH3 + OH -> CH3OH +2.2 (thermoneutral, ATcT ~-90); same hyb cause as (a) | new, lever L1 |
| c | H2 on Pt4 uphill | not re-measured; ammonia scenario report 2.3 (H-H mg3 well deeper than two Pt-H wells) stands; WELL-strength effect on Pt4 not explained here | open |
| d | no spin | structural; no lever without a spin-dependent term | open |
| e | SN2 / DA / N2 + H | not re-measured; REACT_PATHS S2 attribution (Coulomb at the SN2 TS, bond term for DA) stands | open |
| f | PT in water clusters | not re-examined; note: L1 changes OH- (+39.4 kcal/mol, closed shell) and so the PT ion pairs | side effect of L1 |
| g | CSR offsets | not examined | open |
| h | H-transfer barriers | L1 moves BH76 43.25 -> 41.25 (n = 76); location vs height not re-split | partial |

## 2. Atom-pair approach curves in react mode (statics)

Rigid fragments (planar or tetrahedral CH3, NH2 103 deg, OH 104.5 deg, rigid H2), 0.05 A steps inward. Arms:
`B0` = revgfnff react with the calculator reused frame to frame (the react history of an approach,
`-batch_reuse_topology true -gfnff.reuse_topology_check false`), `rh` = B0 + L1, `e20` = B0 with
`-gfnff.rev_bo2_center 1.75 -gfnff.rev_bo3_center 2.0` (emulated outward window), `gfn2` = native GFN2, lowest of the
spin states between product and high spin per frame, `-xtb.spin_polarization true` for spin > 0. "barrier" = highest
point before the minimum (kcal/mol vs the largest distance), "onset" = first distance below -5, "step" = largest
change between neighbouring frames (0.05 A) before the minimum. Script `_lev/summary.py`.

| pair | B0 barrier (at A) | e20 | rh + e20 | gfn2 | onset B0 / rh+e20 / gfn2 (A) | min B0 / rh / gfn2 | step B0 / rh+e20 |
|---|---|---|---|---|---|---|---|
| N + H | 5.8 (1.65) | 0.7 | 0.7 | 0.0 | 1.50 / 1.95 / 2.20 | -162.0 / -125.5 / -66.6 | 29.3 / 12.5 |
| O + H | 5.6 (1.60) | 0.7 | 0.7 | 3.6 | 1.50 / 1.85 / 2.50 | -211.4 / -168.6 / -116.0 | 40.0 / 20.4 |
| OH + H | 8.2 (1.55) | 2.6 | 1.0 | 0.5 | 1.40 / 1.80 / 2.20 | -92.1 / -133.1 / -123.8 | 18.8 / 13.1 |
| CH3(tet) + H | 7.6 (1.70) | 1.4 | 1.4 | 1.5 | 1.55 / 1.95 / 2.35 | -104.9 / -104.9 / -112.4 | 20.9 / 10.0 |
| CH3 + CH3 (tet) | 5.8 (2.35) | 0.5 | 0.5 | 0.4 | 2.15 / 2.65 / 2.90 | -98.1 / -98.1 / -124.2 | 14.1 / 5.2 |
| CH3(tet) + OH | 16.4 (2.05) | **30.9** | 3.0 | 0.0 | 1.75 / 2.30 / 2.90 | -26.9 / -67.9 / -133.0 | 5.9 / 4.2 |
| CH3(tet) + NH2 | 8.3 (2.20) | 7.9 | 1.0 | 0.0 | 2.00 / 2.40 / 2.45 | -54.5 / -71.5 / -113.3 | 8.1 / 4.2 |
| N + H2 (C2v) | 12.0 (1.55) | 41.3 | - | 30.2 (1.50) | | | |
| H + H | 26.0 (1.05) | 11.3 | - | 5.9 | 0.95 / - / 1.80 | -121.3 / - / -77.8 | 53.6 / - |

- Fresh perception per frame (what `-sp` sees) equals B0 except inside the formation region (B0 forms earlier).
- With constant topology perceived at the equilibrium distance the revgfnff well tail tracks GFN2 within ~6 kcal/mol
  for CH3 + H and OH + H between 1.6 and 2.2 A; the missing attraction is a switch-in property, not a shape property.
- **e20 makes CH3 + OH worse** (+30.9): the bond formed at 2.75 A is parametrised at that geometry and its bond term is
  +35.0 kcal/mol at 2.3 A, against -23.0 for the same bond perceived at 1.45 A (`_lev/frame_terms.py`); which
  geometry-dependent parameter (CN-dependent r0 or the mg3 tail) carries it was not isolated. With L1 the barrier is 3.0.
- H + H forms only at 1.0-1.3 A (r/rcov 1.95 at formation): any window in multiples of the covalent sum is too short
  for H-H; a window placed by well-tail energy would be needed.

## 3. Stepwise bond energies (optimised species, each with its own method, no ZPE; kcal/mol)

`_lev/bde.py`; GFN2 open shells with spin polarisation. ref D0: see the status box (from memory, unchecked).

| bond | gfnff | revgfnff | revgfnff + L1 | gfn2 | ref D0 |
|---|---|---|---|---|---|
| H-H | 102.8 | 121.4 | 121.4 | 77.9 | 103.3 |
| O-H / HO-H | 148.6 / 57.0 | 211.5 / 89.3 | 169.0 / 131.8 | 119.6 / 124.3 | 101.8 / 118.1 |
| N-H / HN-H / H2N-H | 156.8 / 83.3 / 81.8 | 162.3 / 86.4 / 85.2 | 125.8 / 105.2 / 102.9 | 67.2 / 86.4 / 108.8 | 79.0 / 91.0 / 107.6 |
| C-H / HC-H / H2C-H / H3C-H | 132.4 / 132.7 / 55.7 / 75.1 | 136.7 / 137.2 / 57.5 / 77.5 | 102.5 / 101.7 / 102.0 / 102.6 | 78.5 / 104.4 / 99.8 / 106.0 | 79.9 / 101.0 / 109.0 / 103.3 |
| H3C-CH3 / H3C-OH | 31.1 / 7.0 | 47.1 / -2.2 | 97.3 / 65.4 | 114.4 / 127.6 | 87.5 / 90.0 |
| H-CO / CO-H (COH) / HO-CO | 12.6 / 116.4 / 139.7 | -87.7 / 136.6 / 143.1 | -87.7 / -12.4 / 185.5 | 31.5 / -10.2 / 81.6 | 15.0 / - / - |

Mean |error| of the 10 X-H rows (H-H to H3C-H): gfnff 38.5, revgfnff 43.7, + L1 19.6, gfn2 8.4. Derived reaction
energies (same species): CO + H2O -> COH + OH revgfnff -47.3, + L1 +144.2, gfn2 +134.4; N + H2 -> NH + H -40.9 / -4.5 /
+10.7 (ATcT-based +24.3); OH + H2 -> H2O + H +32.0 / -10.4 / -46.4 (-14.8); CO + OH -> HOCO -143.1 / **-185.5** /
-81.6: L1 deepens the HOCO sink (no reference value at hand), and HCO stays wrong.

## 4. Scenario MD (protocol of REV_GFNFF_AMMONIA_SCENARIOS.md section 1; seeds 1-3; shipped dt cap)

| scenario | arm | result (n = 3) | T: mean / > 1.5 T0 / max |
|---|---|---|---|
| WGS gas, 4000 K, 8 ps | B0 | COH in 0.99 / 0.95 / 0.37 of the frames; CO2 1/3 (s3, 0.03 of frames); H2 0/3 | 3767-4074 K / 0.042-0.055 / 6972-8489 K |
| | L1 | COH 0.00 / 0.01 / 0.11; CO2 3/3 (first 7.21, 2.11, 0.07 ps; 0.00 / 0.10 / 0.22 of frames); HOCO 0.04-0.26, HCOOH 0.08-0.31; H2 0/3; C2 species in 2/3 final frames | 4231-4315 K / 0.111-0.125 / 7554-10324 K |
| Haber gas forced, 1000 K, 3 ps | B0, L1, e20, L1+e20, `react_valence_cap false` | no N-H in 15/15; closest N...H 1.68-1.89 A (B0), 1.79-2.00 (e20) | B0 1003-1038 K |
| Soup, 4000 K, 6 ps | B0, L1, e20, L1+e20 | no C-C/C-N/C-O in 12/12; heavy-atom contacts < 2.5 A in 1-20 of 600 frames (B0), 0 (e20) | 3869-4109 K, no row > 1.5 T0 |

GFN2 pattern (scenario report): WGS CO2 3/3, H2 2/3; Haber first N-H 60-90 fs; soup C-C/C-O/C-N 1/3 each within 6-10 ps.
Switch off against `release_m`: Haber s1 and WGS s1 CSV energy/temperature columns and frame coordinates md5-equal.

## 5. Ten neutral campaign systems (pw_md_sweep protocol, replicate 0, seed 42, 1 thread)

1 ps at 2000 K (B0, L1, e20) and 5 ps at 1200 and 2000 K (B0, L1); n = 1 per cell.
- Switch off vs `release_m`: 10/10 trajectories coordinate-identical (1 ps, 2000 K).
- L1: 16/20 cells (5 ps) coordinate-identical to B0; fa2 and acoh2 differ (a radical-like centre after an event):
  T_max fa2 1200 K 3047 -> 3506 K (+15 %, proton-transfer fraction 0 -> 0.11), acoh2 1200 K 2575 -> 2653, fa2 2000 K
  4865 -> 4937, acoh2 2000 K 4131 -> 4407 K; no run with an Epot step >= 100 kJ/mol in either arm. One cell got
  materially hotter, so "nothing worse" is not met at n = 1.
- e20 (global): 0/10 identical; rebuilds w8 12 -> 608, acoh2 4 -> 255, w6 10 -> 105; hf3 T_max 6158 -> 7260 K. The
  global window is rejected.

## 6. Static GMTKN55 (2442 structures, fresh `-sp` per structure, MAD per subset, `_lev/gmtkn_eval.py`)

Switch off: 2442/2442 energies bitwise equal to `release_m`. L1 changes 223 structures. Changed sets (gfnff / B0 / L1):
BH76RC 49.07 / 55.67 / **43.12**, BH76 48.50 / 43.25 / 41.25, DC13 138.6 / 92.23 / 89.97, W4-11 67.74 / 69.80 / 68.31,
RSE43 22.50 / 24.38 / 24.15, FH51 46.02 / 43.12 / 42.83; worse: **WCPT18 31.76 / 40.01 / 49.50**, YBDE18 24.98 / 25.57
/ 27.78, BHDIV10 39.89 / 30.55 / 33.11, PA26 1034.6 / 1015.9 / 1018.5, RC21 39.19 / 34.78 / 36.35, G2RC 60.19 / 56.59 /
58.03, G21EA 587.0 / 587.7 / 589.0, PX13, PArel, MB16-43 +0.3-0.4; mean set 109.612 / 109.605 / 109.668. WCPT18 comes
from transition states whose under-perceived topology leaves a centre with 1-2 neighbours (ts5h2o: C0, O7). The
variant `-gfnff.rev_radical_hyb_xh_only true` (only atoms with H neighbours) keeps BHDIV10/DC13/PA26 at B0 but moves
RSE43 to 37.03 (radical stabilisation becomes inconsistent) and WCPT18 to 44.67: rejected.
Sugar ranking, ICONF/UPU23 (L1: 3.055 / 2.808, unchanged within 0.004), Rule-A table: not re-run beyond this list.

## 7. Prototype L1 (`-gfnff.rev_radical_hyb`, default false = bitwise)

`gfnff_method.cpp` (`getGFNFFBondParameters`, bond-strength lookup only; r0 shifts, bbtyp, angles keep the raw
hybridisation; the CO 1.782 override is skipped for an affected bond), `gfnff.h` (two PARAMs, default false = code
fallback), `ff_workspace.h` (two settings fields). rev only (`m_rev_settings.enabled`), all topology modes, react
rebuilds pick it up through the normal generator. FD gate of the assembled surface (`_lev/fd_gate.py`, h = 1e-3 A,
all 3N, fresh `-sp`): COH 2.9e-6, CH3OH 2.2e-6, OH 3.8e-6, WCPT18/ts5h2o 1.9e-6, RC21/6int 2.0e-6, BH76/hoch3fts
(charge 0 used) 2.4e-6, WATER27/OHmH2O3 (-1) 3.1e-6 Eh/A; switch off 1.9e-6 to 3.5e-6. Not checked: topology cache
key (the `.topo.json` fingerprint does not carry the switch; measured with `cache_topology false` only), GPU
(host-generated parameters, CUDA not run), in-MD FD at react events.

## 8. Lever ranking (benefit / effort)

| # | lever | kind | expected effect (measured) | side effects | effort / risk | objective data that could support it |
|---|---|---|---|---|---|---|
| 1 | L1 radical hybridisation (prototype) | new rule | X-H BDE error 43.7 -> 19.6 (n = 10); COH sink gone; WGS CO2 1/3 -> 3/3 | WCPT18 +9.5, 9 more Rule-B sets; OH-/NH2-/carbenes hit; WGS hotter; HOCO deeper | S / M (scope to react or to neutral fragments) | ATcT stepwise BDE; COH-HCO gap (CCSD(T)) |
| 2 | radical-pair transition window (free valence on both atoms) | new rule on existing switches | barrier <= 3 kcal/mol on 7 radical pairs (with L1) | H-bond pairs must stay out (global form: w8 rebuilds x50); H-H needs an energy-placed window; MD patterns unchanged in Haber/soup (n = 3) | M / M | recombination curves H + CH3, CH3 + CH3, OH + H (CCSD(T)/MRCI), Morse/RKR of OH, NH, CH, H2 |
| 3 | hybridisation by geometry for HCO (linear/bent jump) | new rule | not emulated | perception change, port fidelity | M / H | ATcT HCO, HCO bending curve |
| 4 | mg3 depth of radical/low-CN pairs | refit | rev OH -211.5 vs gfnff -148.6 (the mg3 scale is fitted on closed-shell class-A scans) | all react wells | M / M | UKS r2SCAN-3c or CCSD(T) radical bond scans (operator) |
| 5 | Pt-H vs H-H depth (c) | data | not measured | metals | L | Pt_n-H, H2/Pt_n binding (DFT/exp.) |
| 6 | spin term (d) | new term | none possible today | everything | L / H | singlet-triplet gaps (O2, CH2, NH) |

The trap "rebuild GFN2 patterns without a reference" applies to lever 2: its onsets are set only against GFN2 here.
Lever 1 is set against ATcT-type numbers, but those were quoted from memory.

## 9. Not checked

ATcT values themselves; ZPE; relaxed (non-rigid) approach paths; spin-state dependence of the FF; GPU; thread counts
other than 1; seeds beyond 1-3 (scenarios) and replicate 0 (campaign); Doebereiner, Fe4, Pt inputs; H2/Pt4 statics;
SN2/DA paths; sugar ranking and the complete Rule-A/B table; charged campaign systems (PT storms, CSR); NVE
behaviour of L1; whether the WGS heating under L1 is a measurement of more exothermic events or an integration effect.
