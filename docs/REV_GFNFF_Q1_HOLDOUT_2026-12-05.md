# RWP-Q Q1 hold-out: revgfnff variants against the Q0 SN2 data (Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-measured, human review pending. Harness `scripts/q0_holdout.py`, binary `release_m/curcuma`
(CPU, HEAD 7b142873), data `_q0_orca/` (Q0 status in REV_GFNFF_REACTIVITY_WP_2026-12-05.md, section RWP-Q).
Raw results: `test_cases/revgfnff_q1_holdout/q1_holdout.json` (per system), `sp_cache.json` (per single point),
`run_all.log` (table). 1407 single points (201 structures x 7 variants), 0 failed.

## Setup and limits

- Single points (`-sp`, constant topology) on the r2SCAN-3c geometries; gas phase; geometry of every DLPNO/wB97X-3c job
  checked identical to the r2SCAN-3c one (183 jobs, max deviation < 1e-5 A). Fresh directory per single point, no topo cache.
- Reference DLPNO-CCSD(T): 20 TS with all species (no I-containing DLPNO jobs); wB97X-3c: 26 TS (Br/SH, I/SH missing).
  wB97X-3c - DLPNO forward barrier MAD 3.18 kcal/mol (n = 20, Q0 status) is the noise floor of the reference choice.
- Quantities (kcal/mol): forward barrier TS - a- - CH3b; intrinsic error I = (err_fwd + err_rev)/2; reaction error
  err_fwd - err_rev (separated species only); complex binding vs separated species. IRC end points `_F/_B` are classified
  geometrically into reactant (R) and product (P) complexes; I_OH_B and OH_Br_B left the SN2 channel (no intact CH3) and are excluded.
- Charges: Phase-2 charges from `-gfnff.dump_charges`, captured through a FIFO (every solve) and blended with the logged
  ensemble weights (heuristic: last solve whose most negative fragment matches the variant). For `rev_sqe` the dump does
  NOT contain the split-charge result (charges equal `rev_soft_off` within 0.004 e on 201 structures): SQE charges are unmeasured.
  Hirshfeld (r2SCAN-3c) as charge reference; dipoles as |mu| about the centre of mass (ORCA's origin).
- Symmetric stretch scans (25 frames each, F/Cl/Br/I) exist only at r2SCAN-3c (failed the SN2 pre-check; shape only).

## Variants (all change energies; |dE| > 1e-4 kcal/mol against the base, n = 201)

| name | flags | base | changed | max abs dE |
|---|---|---|---|---|
| rev_b2 | `-method revgfnff` (preset b2, SOFT on) | - | - | - |
| rev_b0 | `-gfnff.rev_preset b0` | b2 | 194 | 138 |
| gfnff | `-method gfnff` | b2 | 195 | 224 |
| rev_sqe | `-gfnff.rev_charge_model sqe` (kappa_Z = 0 defaults; SOFT ignored) | b2 | 97 | 145 |
| rev_soft_off | `-gfnff.rev_frag_soft_charge false` | b2 | 94 | 97 |
| rev_b0_soft_on | `-gfnff.rev_preset b0 -gfnff.rev_frag_soft_charge true` | b0 | 94 | 97 |
| rev_csr | `-gfnff.rev_charge_state_ref true` | b2 | 177 | 254 |

## Results (kcal/mol, curcuma minus DLPNO unless noted; MAD / mean / max |err| (n))

| variant | fwd barrier (20) | I intrinsic (20) | reaction err (14) | bind R (18) | BH76 mean abs I (4) | q_nu / q_lg / q_CH3 MAD e (26) |
|---|---|---|---|---|---|---|
| rev_b2 | 24.5 / +21.0 / 86 | 28.2 / +13.9 / 80 | 69.1 / +20.4 / 156 | 7.1 / +7.0 / 34 | 9.4 | 0.19 / 0.14 / 0.19 |
| rev_b0_soft_on | 31.9 / +29.2 / 125 | 35.7 / +17.5 / 104 | 81.3 / +33.2 / 179 | 6.6 | 10.6 | 0.19 / 0.14 / 0.19 |
| rev_csr | 34.2 / +12.7 / 132 | 35.3 / -0.6 / 89 | 82.4 / +38.0 / 209 | 7.1 | 25.6 | 0.19 / 0.14 / 0.19 |
| rev_sqe | 36.4 / +21.9 / 105 | 41.2 / +14.8 / 135 | 69.1 (= b2) | 7.1 | 54.7 | not measured |
| rev_soft_off | 50.5 / +50.5 / 144 | 53.4 / +43.4 / 135 | 69.1 (= b2) | 7.1 | 70.0 | 0.24 / 0.18 / 0.15 |
| rev_b0 | 58.7 / +58.7 / 145 | 60.6 / +47.0 / 141 | 81.3 | 6.6 | 68.7 | 0.24 / 0.18 / 0.15 |
| gfnff | 61.3 / +61.3 / 162 | 61.7 / +51.9 / 155 | 64.7 / +26.8 / 146 | 7.3 | 86.7 | 0.24 / 0.18 / 0.15 |

wB97X-3c as reference (n = 26) gives the same ranking (b2 fwd MAD 25.5, I MAD 27.8). Product-complex binding MAD 2.4-2.6
for all variants (n = 14). TS dipole |mu| too large in all variants: b2 MAD 3.2 D, mean +2.9 (n = 26); CH3X dipoles MAD 0.53 D (n = 7).

## Findings (each with the measurement that would refute it)

1. **b2 is closest to DLPNO, but the hold-out error is three times the in-sample one.** b2 BH76 mean |I| 9.4 (n = 4,
   in-sample per REV_GFNFF_RWP3_SN2: the SOFT setting was chosen on these TS) against hold-out I MAD 28.2 (n = 20). Refuted if a variant with c0 not tuned on BH76
   reaches I MAD <= 10 on the 20 TS.
2. **The largest part of the barrier error is not in the TS but in the separated species.** Reaction error MAD 69 (n = 14)
   against I MAD 28 (n = 20) in b2; identical for b2/soft_off/sqe (species are single fragments). Per group, the relative
   methyl-cation-affinity error [E(CH3X) - E(X-)] - ref, gauge F = 0, b2 vs DLPNO: Cl +61, Br +51, CN +70, SH +140, OH +156
   (n = 1 each; wB97X-3c: I +84). No monotone halogen series (F < Br < Cl < I); the O/S anions are 80-100 above the halides.
   A pair-capacity model cannot change these numbers (no inter-fragment pair in an isolated ion or CH3X); this is the
   charge-state energy problem of Q2/CSR. Refuted if a charge model alone moves the MCA errors of single-fragment species.
3. **CSR in its present table breaks Br and I.** rev_csr MCA error vs DLPNO Br -203, CN -87, vs wB97X-3c I -170 (n = 1 each);
   reaction MAD 82 against 69 without CSR; the table has no Br/I entries. Refuted by a CSR table with Br/I entries
   that keeps the halide MCA errors within +-20.
4. **The residual intrinsic error of the SOFT variants rises with halogen size.** Symmetric TS, b2, vs wB97X-3c: F -13.4,
   Cl -2.0, Br +9.6, I +31.9 (DLPNO F -18.1, Cl -1.2, Br +10.5); same order with b0_soft_on (-6.9, 9.5, 20.3, 38.6) and sqe;
   not in the integer-fragment variants (F highest). n = 1 per halogen, one geometry each. Refuted if relaxed curcuma TS or
   the BH76 Br/I entries do not show the order.
5. **Polyatomic nucleophiles carry the largest intrinsic errors:** CN_CN I +80, OH_OH +29, F_SH +55, OH_Br/OH_Cl -42 (b2, DLPNO);
   halide-only TS mean |I| 19.5 (n = 6) against 32.0 with OH/SH/CN (n = 14). The additive split of the forward error
   (nucleophile + leaving-group term) leaves residual RMS 15.5 of raw RMS 36.0 (n = 20): most of the forward error is a per-group term.
6. **Which charge would have to move with a pair capacity:** in the integer-fragment variants (b0, gfnff, soft_off) the TS
   intrinsic error correlates with the CH3 charge error, r = -0.65 to -0.70 (n = 20); after SOFT r = -0.28 (b2). Along the
   symmetric stretch Hirshfeld q(CH3) rises from -0.11/+0.03/+0.07/+0.09 (F/Cl/Br/I at 1.6/2.0/2.2/2.4 A) to +0.16..+0.19
   at +0.6 A; b2 keeps q(CH3) at -0.04 to -0.15 with no trend (MAD 0.17-0.25 e per scan, n = 25), while the energy jumps
   by 96/27/39/24 kcal/mol between neighbouring frames (r2SCAN-3c <= 4.7). In 9 of 26 b2 TS one side still carries an
   integer charge (|q| > 0.95), 0.30 e off Hirshfeld. The target of Q1 is therefore the CH3 -> X charge flow as the C-X
   bond weakens (about +0.1 to +0.2 e over 0.6 A) and the removal of the integer side, not the barrier as such.
   Refuted if a model with the right q(CH3) trend leaves I unchanged (then the error is in the bonded terms).
7. **SQE with kappa_Z = 0** changes 97 of 201 energies but overshoots: symmetric halide TS I -58 (F) to -20 (Br); I MAD 41 vs 28 (b2).
8. Complex binding is not the problem: reactant complexes too weak by +7 (MAD 7.1, n = 18; outliers F_Br, F_Cl +33/+24),
   product complexes MAD 2.6 (n = 14), the same in every variant.

## Not done

Relaxed curcuma TS/complexes, proton-transfer set A2, solvated data, the valence-state table, SQE with kappa > 0, react mode.
