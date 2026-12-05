# RWP2: bond-forming reaction energies (Diels-Alder, cycloadditions) - analysis and emulation (Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-measured, not TESTED. Work package RWP2 of
[REV_GFNFF_REACTIVITY_WP_2026-12-05.md](REV_GFNFF_REACTIVITY_WP_2026-12-05.md). Binary `release_m` (99102bbd, CPU,
md5 `73558cfdd454e0d0e38f1c14813647fe`, default preset B1s; same sources as 0b37bc93) for every number unless a row says
"prototype". Single points at fixed reference geometries, `-threads 1 -cache_topology false`, 2800 structures per arm
(GMTKN55 2442, sugar 345, DA path 13; MOR41 and S30L-CI not run). Scripts and raw data (not versioned): `_rwp2/`
(`run.py` runner, `decomp.py`, `feat.py`, `emu.py`/`emu2.py` LOSO, `final_emu.py`, `fd.py`).

## Answer in short

- **The Diels-Alder error is not in the C-C framework alone and not in the neighbour terms as a scale.** Endpoint
  (B1s, frame 12 vs frame 0 of the GFN2 CI-NEB path): C-C bonds -61.0, C-H bonds +66.0 (8 C-H go sp2 -> sp3, each
  +8.2 kcal/mol from the GFN-FF hybridisation factor bsmat 1.0792), neighbour terms +20.0 (nonbonded repulsion +27.5,
  bonded repulsion -13.4, torsion +7.7, rest -1.8); total +24.1 against GFN2 -63.7. The real reference is DARC
  reaction 1 (same reaction, CCSD(T) level): -45.4, B1s +18.5 (n = 1).
- **The C-H term is a carrier, not the cause.** Removing the sp2 C-H premium fits DARC (per-set optimum 1.11) but not
  CDIE20 (0.16), where the sp2 C-H count changes at a constant number of pi bonds and B1s is already right (MAD 2.71).
  The pi depth (`rev_well_strength_pi`, the localised-pi share of the depth) has the same per-set optimum in DARC
  (+0.22 on top of 0.40) and CDIE20 (+0.33): the error is the **pi bond still priced too deep**, i.e. the depth at bond
  order 2 -> 1, not the hybridisation term.
- **Out-of-sample positive lever (LOSO over the 29 affected sets):** pi depth p_pi 0.40 -> 0.555 (existing flag, no
  code) plus a 4-ring depth share p_ring4 0.074 (new opt-in PARAM, the 4-ring analogue of `rev_well_strength_ring3`).
  LOSO gain +46.2 kcal/mol (sum of set MADs), 7 sets > 5 % better, 1 worse (PArel). DARC 53.15 -> 24.7 (gfnff 132.4),
  ISO34 15.97 -> 14.0, CDIE20 2.71 -> 2.37; sugar unchanged (exact). p_pi alone breaks ISO34 (16.46, rule B): the
  pi -> 3/4-ring closures of ISO34 are already too exothermic, and the 4-ring factor 1.08 of GFN-FF makes them deeper.
- **Diels-Alder acceptance (within 40 of GFN2) is NOT met:** path -4.95 against GFN2 -63.7 (B1s +24.1); against the
  DARC reference -45.4 the error falls from +63.9 to +34.8 (n = 1). The near-TS frame 9 is unchanged (+50.5 against
  GFN2 +6.3): depth levers act only after the topology change, the barrier region is another problem.
- **Cost:** PArel 27.81 -> 31.01 (n = 20, already above gfnff 22.55), small rule-B excesses in BH76RC (+0.36), ISOL24
  (+0.42), RC21 (+0.30), YBDE18 (+0.41), MB16-43 (+0.18) and in ALK8/C60ISO (n < 10). Rule A: no new violation.
- **Prototype measured (real run, section 4):** same numbers within 0.01 kcal/mol on 2796 of 2800 structures; switch
  off bitwise (2800 of 2800, gfnff and B1s); FD gate passed (max 4.2e-8 Eh/A). Default unchanged; whether to adopt
  `rev_well_strength_pi 0.555` + `rev_well_strength_ring4 0.074` is the operator's decision.

## 1. Per-class decomposition (Q1)

Bond classes from the per-bond dumps (`CURCUMA_WELLDUMP`, `CURCUMA_SHAREDUMP`, `CURCUMA_BONDDUMP`) joined with the
verbosity-3 topology (`BOND_FACTORS`: hyb, ring size, bstr, ringf). Per-bond energies sum to the Bond term in 2799 of 2800
structures (max 3.7e-7 Eh). Verbosity 3 gives the same energy as verbosity 2 in 2800 of 2800.

DA path, B1s, change against frame 0 (kcal/mol; GFN2 is the path, not a reference):

| frame | E B1s | E GFN2 | C-C conj (n 1.3) | C=C | C-C sp2/sp3 | C-C sp3/sp3 | C(sp2)-H | C(sp3)-H | rep nonbond | rep bonded | torsion |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 16.9 | 9.1 | -1.5 | 5.2 | 0 | 0 | -0.3 | 0 | 12.6 | -2.2 | 4.9 |
| 9 | 50.5 | 6.3 | -3.3 | 21.9 | 0 | 0 | -2.2 | 0 | 33.7 | -9.4 | 10.7 |
| 10 | 45.1 | -34.6 | 101.7 | 301.4 | -195.6 | -235.8 | 883.6 | -815.0 | 14.4 | -15.9 | 5.6 |
| 12 | 24.1 | -63.7 | 101.7 | 300.2 | -193.8 | -269.1 | 883.2 | -817.2 | 27.5 | -13.4 | 7.7 |

gfnff (plain) at frame 12: +99.3, the C=C class +366.8 instead of +300.2 (no pi share), C-H identical. Mean bond depth
per class at frame 12 (B1s): C=C -149.8, C(sp2)-C(sp3) -96.9, C(sp3)-C(sp3) -89.7, C(sp2)-H -109.9, C(sp3)-H -102.2.

Sets (B1s, mean signed contribution per reaction, kcal/mol): DARC (14, MSE = MAD = 53.2): C(sp3)-H -437, C(sp2)-H +416,
C-C conj +312, C-C sp3/sp3 -322, C-C sp2/sp3 -243, C=C +153; neighbour terms nonbonded repulsion +30.7, bonded
repulsion -13.2, torsion +11.5, angle +6.8. DC13 (13): dominated by outliers no depth lever reaches (C20 cage/bowl
+256, S8/S2 +274 with S2 perceived as an sp/sp order-3 bond, C6Cl6 -281, Be4 +57). MB16-43 (43): H-H, Coulomb +139,
bonded repulsion -74, E_over -65 per reaction; no C-C class correlates. ISO34 (34): errors concentrated in pi -> 3- and
4-ring closures (E3, E7, E16, E25, E28: -13 to -44) and in reactions without any depth change (E18 -34.5, E27 -64.2).
Full tables: `_rwp2/decomp.txt`.

## 2. Where the error sits (Q2)

- Neighbour terms as global scales (nonbonded repulsion, bonded repulsion, torsion, angle; one factor each, LOSO):
  gains +2.4 to -2.3, BSR36/MCONF/HEAVYSB11 rule-A violations for torsion and bonded repulsion. Not the lever.
- Hybridisation factor of X-H bonds (Fable addendum of REV_GFNFF_SIGMA_DEPTH_CV): global fit 0.35, LOSO +38.2,
  DARC 39.6, CDIE20 2.71 -> 5.8 (LOSO). Per-set optima split: DARC 1.11, G2RC 0.82, FH51 0.92, W4-11 1.12 against
  CDIE20 0.16, ISO34 0.25, RC21 0.23, RSE43 0.29, BHPERI -0.84, YBDE18 -0.57. Restricting it to pi-bonded X (free
  radical centres excluded) does not remove the CDIE20 conflict.
- Hybridisation factor of single non-H bonds (sp2-sp3 1.0792, sp-sp3 1.3234): LOSO -5.6. Depth of conjugated bonds
  (order 1.25-1.75) or of C-C single bonds: LOSO -14.8 and -6.1.
- Pi depth: per-set optimum +0.22 (DARC), +0.33 (CDIE20), +0.26 (FH51), +0.24 (G2RC), +0.23 (ISOL24), +0.14 (W4-11),
  against -0.01 (ISO34), +0.05 (DC13), -0.04 (NBPRC), -0.47 (PArel). The ISO34 conflict is the 3/4-ring closures; a 4-ring
  depth share resolves it (ISO34 per-set optimum 0.084 with the pi depth fixed, BHPERI 0.077, NBPRC 0.10, WCPT18 0.17,
  CDIE20 -0.10 with |F| < 17 kcal/mol per reaction).
- Answer: the error sits in the depth of the pi bond (order 2 -> 1) plus the missing 4-ring strain in the depth; the
  hybridisation term correlates with it in DARC (each pi bond lost turns two C-H sp2 -> sp3) but is not the cause.

## 3. Emulation (Q3)

Method: a depth lever changes D_b = |k_b| g_b by dD_b; in the Gaussian core of the strength form (u <= 0.2) the bond
energy changes by exactly -dD_b c_b (share factor c), so a reaction energy is linear in the lever. Features per structure
from the dumps; check against a real run of the existing flag `rev_well_strength_pi 0.30`: 2798 of 2800 structures
within 0.01 kcal/mol, mean 1.1e-4, max 0.27 (G21EA/EA_20, an anion). Objective: mean over training sets of
MAD_set(lambda)/MAD_set(B1s), each set counted once; ion check sets PA26, G21IP, G21EA, DIPCS10, SIE4x4 evaluated, not
trained; LOSO = leave one affected set out. The "sum MAD gain" includes the ion check sets.

| lever(s) | lambda (all sets) | LOSO range | gain in / LOSO | LOSO better/worse | DARC LOSO | ISO34 | CDIE20 LOSO |
|---|---|---|---|---|---|---|---|
| H_all (X-H hyb, sp2+sp) | 0.345 | 0.30-0.71 | +44.4 / +38.2 | 8 / 1 | 39.6 | 15.99 | 5.80 |
| H_sp2, H_sp | 0.30, 1.28 | | +65.5 / +54.0 | 10 / 1 | 30.7 | 16.44 | 5.08 |
| PI | 0.140 | 0.13-0.17 | +47.3 / +44.0 | 5 / 1 | 28.0 | 16.46 | 2.12 |
| PI + R4 | 0.155, 0.077 | 0.13-0.17, 0.03-0.08 | +57.3 / +46.2 | 7 / 1 | 28.0 | 14.03 | 2.44 |
| PI + R3 + R4 | 0.168, 0.056, 0.079 | | +66.6 / +49.9 | 6 / 1 | 25.7 | 11.73 | 2.83 |
| PI + R4 + H_sp | 0.129, 0.073, 0.937 | H_sp 0.85-1.00 | +79.6 / +70.9 | 12 / 3 | 15.5 | 14.77 | 2.48 |
| H_all + PI + R4 | 0.217, 0.103, 0.082 | | +67.6 / +58.9 | 8 / 3 | 25.5 | 13.62 | 4.50 |
| neighbour-term scales | | | <= +2.6 / <= +2.4 | | ~52 | ~16 | |

Fitting without MB16-43 changes nothing visible (`emu2_nomb.txt`). R4 has thin data: 20 reactions with 4-ring bonds
outside MB16-43. H_sp (removing the full 32 % sp X-H premium) is the strongest single addition (DARC ethyne
dienophiles), but costs DC13 +4.1 and MB16-43 +3.5; not prototyped.

## 4. Prototype (Q4)

PARAM `rev_well_strength_ring4` (Double, default 0.0 = fallback, opt-in; read only by `rev_well_form strength`) in
`revStrengthDepthScale` (`gfnff_method.cpp`): g -= p_ring4 for every bond whose smallest ring (GFN-FF ring list, the
one that sets ringf) has four members; range check 0 <= p_ring4 < 0.5. Topology constant, no new derivative path.
Run: `-method revgfnff -gfnff.rev_well_strength_pi 0.555 -gfnff.rev_well_strength_ring4 0.074` (0.074 removes GFN-FF's
4-ring factor 1.08 exactly, chosen without fit; the fit gave 0.077). Diff: `_rwp2/rwp2_ring4.diff` (not committed).
Build `release/` of the worktree, same CMake cache as `release_m`, binary md5 `a8815aae0d13bc9ad7065d7c832b209b`.
A first version that searched C/N/O/Si/P/S 4-rings itself differed from the emulation on 4 structures (B-N ring,
proton-bridged TS rings, NBPRC 25.03 -> 26.49, WCPT18 -> 27.00) and was replaced by the ringf definition.

- **Switch off = bitwise:** gfnff and B1s (no flag) against `release_m`: `-dump_gradient` files (energy 15 decimals,
  gradient 17 digits) identical in 2800 of 2800 structures each; dumps and term tables identical 2800 of 2800.
- **FD gate (fully assembled, `_rwp2/fd.py`, central differences h = 1e-4 A on `-sp` energies, both flags on):**
  oxetane (ISO34/P28) max |g - FD| 8.5e-9 Eh/A, oxetane with two ring bonds stretched by 0.40 A (Morse tail active:
  |g| 0.1111 with the lever against 0.1073 without) 4.2e-8, DA product frame 12 1.2e-8. Without flags on the
  stretched oxetane 4.1e-8.
- **Real run against emulation:** 2796 of 2800 structures within 0.01 kcal/mol; WCPT18/ts4 10.8 (TS with a stretched
  4-ring bond in the Morse tail, where the depth change is not a constant), G21EA/EA_20 0.44, BHDIV10/ts2 0.15.
- **Measured (real run, n = reactions):** DARC (14) 53.15 -> 24.73 (gfnff 132.37); ISO34 (34) 15.97 -> 14.04;
  CDIE20 (20) 2.71 -> 2.37; FH51 (51) 29.99 -> 25.61; BHDIV10 (10) 31.23 -> 24.23; W4-11 (140) 48.91 -> 46.86;
  TAUT15 (15) 22.35 -> 21.12; WCPT18 (18) 26.16 -> 24.88; IDISP (6) 9.13 -> 5.97; DC13 (13) 84.18 -> 83.30;
  MB16-43 (43) 290.56 -> 290.74. Sum of MAD gains without the ion check sets +48.4, 7 sets > 5 % better, 1 worse.
- **Rule A:** no new violation (G21EA, ICONF, INV24, PArel, SIE4x4 violate already in B1s). **Rule B** (> +0.05):
  PArel +3.20, ISOL24 +0.42, BH76RC +0.36, RC21 +0.30, YBDE18 +0.41, MB16-43 +0.18, G21EA +0.20, ALK8 +0.60 (n = 8),
  C60ISO +0.47 (n = 9); rule A holds in all of them except PArel and G21EA (already violated by B1s).
- **Sugar (n = 345):** MAD 2.077/2.224, Spearman 0.686/0.414, identical to B1s (depth constants cancel in conformers).
- **DA path (n = 1):** frame 12 -4.95 (B1s +24.12, GFN2 -63.73): RWP2 acceptance "within 40 of GFN2" not met;
  frames 0-9 unchanged.
- **Only p_ring4 0.074 (pi unchanged):** emulation vs real n > 0.01 in 2 of 2800 structures; on its own ISO34 improves,
  DC13/ISOL24 worsen (emulated single-lever row R4 in section 3).
- Not run: ctest beyond `gfnff_param_fallbacks` (passed), GPU (the depth scale is host topology; the CUDA hybrid takes
  the bonded terms on the host, not checked), MD/react, MOR41, S30L-CI.

## 5. What is not reachable, and what a refit (stage 3) would need

- No parameter lever brings the DA path within 40 of GFN2; after PI + R4 the DARC errors are spread (emulated, n = 14):
  ethyne dienophiles +59 to +66, ethene dienophiles +35 to +38, cyclopentadiene + maleic anhydride/imide +4 to +13,
  furan adducts -8 to +0.3. A single pi-depth share cannot separate them; H_sp (sp X-H premium) addresses the ethyne
  group, nothing tested here the ethene group without moving the furan group below the reference.
- Near-TS frames (frame 9: +50.5 vs +6.3): stretched C=C (+21.9) and nonbonded repulsion between the approaching
  termini (+33.7) before the topology changes; that is a barrier problem (RWP0/RWP10 path set), not reached by depths.
- A refit of the element tables (stage 3) would need absolute reference energies, not GFN2: r2SCAN-3c or DLPNO-CCSD(T)
  single points of the GMTKN55 reaction species (2442 structures exist; DARC, DC13, ISO34, CDIE20, BHPERI, G2RC, FH51
  carry the pi/ring information) plus cycloaddition endpoints the sets lack: [2+2] (ethene dimerisation to cyclobutane),
  cyclobutene/butadiene, 1,3-dipolar additions, hetero-DA, retro-DA; GFN-FF r0 of the bonds at the reference geometries
  (already in the dumps). Unknowns: per element pair the pi depth share and the ring shares, the sp X-H premium; with
  LOSO over at least the 29 affected sets. Reference data named as missing here are not available in the repository.
- Literature values quoted here (cyclobutane strain 26.5 kcal/mol, DA reaction enthalpy about -40 kcal/mol) are from
  memory and unchecked.

## Not checked

MOR41, S30L-CI (depth levers cancel there only if k_b is identical in complex and monomers; not computed), GPU, MD and
react behaviour (a weaker pi well changes where bonds break), open-shell systems as targets, charged sets beyond the
check list, more than one DA path, the rule ranking of the static lever search of Nov 28.
