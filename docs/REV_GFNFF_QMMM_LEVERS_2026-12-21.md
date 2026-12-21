# QM/MM interface: which GFN-FF weaknesses revgfnff can still address (lever matrix, Dec 21, 2026)

AI-generated evaluation and planning (Claude), no source change, no ORCA, no MD. 57 + 8 small `-sp` single points with
`test_cases/revgfnff_q50/curcuma_q50` (md5 af0b8f05, 1 thread). Not human-reviewed. Units kcal/mol (1 kcal/mol = 4.184 kJ/mol).
Every number carries n and its source. Reference is mostly native GFN2, which is not a safe reference at the interface
(Q49: GFN2 under-binds every N complex by 1.0 to 2.3 kcal/mol = 4.2 to 9.6 kJ/mol, n = 6; RI-MP2 check in REV_GFNFF_TODO 47).
The hybrid-branch numbers (REV_GFNFF_TODO 44-47, HYBRID_QM_FF.md) are quoted, not reproduced here, except where marked "this work";
they are n = 1 per system. The vault lab entries named in REV_GFNFF_TODO 46/47 (2026-12-20 03 00, 12 30; 2026-12-21 09 00) are not on
this machine (grep of the vault: 0 hits), so their raw data were not read.

## 0. Answer in short

- Of nine interface weaknesses, seven are properties of the shared GFN-FF parametrisation (category A), two are hybrid-method or reference
  questions (category C). None is revgfnff-specific (B) in origin.
- revgfnff already acts on one of them: **neutral water clusters** (`hb_coop_term`, auto = on, `gfnff_method.cpp:7517`). WATER27 neutral
  clusters (CCSD(T) reference of GMTKN55, Q37 energies, n = 14 incl. the dimer): gfnff under-binds by 12 to 28 % (MAD 13.4 kcal/mol = 56.0 kJ/mol),
  b2 lies between -14 % and +5 % (MAD 2.3 = 9.7 kJ/mol). Caveat: 10 of these clusters were in the r2SCAN-3c fit of `hb_coop_term` (in-sample);
  out of sample only the liquid density (1.007 against 1.023 g/cm3, n = 3 against 4, A13).
- On the solute-solvent contacts revgfnff equals gfnff: 10 N/O...H2O complexes differ by at most 0.03 kcal/mol (Q49, n = 10); the Cl...H scans of
  this work differ by 0.00 beyond 2.0 A (n = 2 curves x 5 points); below 1.9 A only E_over adds +0.5 to +5 kcal/mol (an accident of the continuous
  bond order, not a repulsion).
- Levers revgfnff can still take (element or element-pair parameters, allowed by the design rule): (L1) Cl as H-bond acceptor (basicity 1.50 against
  O 0.67), (L2) Cl-H non-bonded repulsion at 1.8 to 2.1 A, (L3) N basicity by valence state (NH3, aromatic and conjugated N only). All three need a
  DLPNO reference first; L1 needs no build (`hb_basicity_scale "Cl:x"` exists), L2 and L3 one Opus session each plus a GPU port before any preset.
- Outside revgfnff: electrostatic embedding charges, link atoms, zone factors (`hb_scale_cross`, `pair_repulsion` region), the many-body remainder
  beyond `hb_coop_term`, the H-bond curve shape, polarisation. These belong to the hybrid method or to the new force field.

## 1. New measurements of this work (n = 1 geometry family each)

Files: `test_cases/revgfnff_qmmm_levers/` (`build.py` geometries, `run.py` runs, `ana.py` -> `ana.out`, `res.json`, `bas.out`, `water27_split.py` ->
`water27_split.out`). CHCl3 rigid (C-Cl 1.77, C-H 1.09 A, ideal tetrahedron), probe X-H pointing linearly at one Cl, side-on (angle C-Cl...H 110 deg),
rigid monomers (CH4 C-H 1.09; H2O O-H 0.96 A, 104.5 deg), no optimisation, no counterpoise; closest other contact 2.7 A at r = 1.6 A.
E_int = E(AB) - E(A) - E(B), kcal/mol. At 1.6 A plain gfnff perceives a Cl-H bond at set-up (bond term), so that row is not an interaction energy.

| r(Cl...H) A | CH4: gfnff | revgfnff b2 | GFN2 | gfnff rep. nonbonded | H2O: gfnff | b2 | GFN2 | gfnff HB term | b2 Cl:0.5 | b2 Cl:0.3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1.8 | +2.07 | +6.03 | +15.95 | +4.20 | -0.44 | +3.68 | +6.73 | -1.67 | | |
| 1.9 | +1.07 | +1.46 | +10.46 | +2.62 | -1.44 | -1.12 | +3.60 | -1.95 | -0.15 | +0.23 |
| 2.0 | +0.47 | +0.49 | +6.62 | +1.62 | -2.09 | -2.12 | +1.57 | -2.21 | | |
| 2.2 | -0.24 | -0.24 | +2.25 | +0.61 | -2.92 | -2.92 | -0.40 | -2.59 | -1.63 | -1.12 |
| 2.5 | -0.56 | -0.56 | -0.07 | +0.13 | -3.05 | -3.05 | -0.99 | -2.56 | -1.77 | -1.26 |
| 2.8 | -0.54 | -0.54 | -0.56 | +0.03 | -2.48 | -2.48 | -0.83 | -2.07 | -1.45 | -1.04 |
| 3.2 | -0.41 | -0.41 | -0.52 | +0.00 | -1.61 | -1.61 | -0.54 | -1.32 | | |

- C-H...Cl (CH4): GFN-FF has no H-bond energy (0.00, q_H too small) and dispersion within 0.2 of the long-range GFN2 value; the gap at 1.9 to 2.0 A
  (6.1 to 9.4 kcal/mol = 26 to 39 kJ/mol) is the missing short-range repulsion, as in REV_GFNFF_TODO 44 (term split there, n = 3 contacts).
- O-H...Cl (H2O): the GFN-FF minimum is 2.1 kcal/mol (8.6 kJ/mol) deeper than GFN2 at 2.5 A and lies 0.3 A shorter; the H-bond term carries -2.6
  of it. With `hb_basicity_scale "Cl:0.5"` the well is -1.77, with 0.3 -1.26 (GFN2 -0.99). The Cl acceptor shows the N pattern of A15 (basicity 1.50 against O 0.67).
- revgfnff b2 = gfnff to 0.03 kcal/mol from 2.0 A outward; at 1.8 to 1.9 A E_over adds +0.5 to +5.2 and the bond term -0.1 to -0.2 (rev minus gfnff,
  `ana.out`), a side effect of the continuous bond order.
- Caveats: one approach direction, rigid monomers, GFN2 reference only, native GFN2 not compared with tblite here.

## 2. Lever matrix

Columns: category A = shared GFN-FF parametrisation or code (a gfnff fix reaches revgfnff), B = revgfnff-own, C = reference or hybrid-method question.
"rev acts?" names the revgfnff function and the evidence. Effort: S < 1 agent session, M about 1 Opus session plus a reference set, L several sessions.

| # | Weakness (source, n) | Cat. | rev acts today? (evidence) | Possible lever (form) | Expectation lower / upper | Cost | Scorecard risk | Cheapest refuting measurement |
|---|---|---|---|---|---|---|---|---|
| W1 | Cl...H (and H...H) contacts 0.3 to 0.5 A too close; repulsion 3 to 4 x too weak at 1.9 to 2.0 A (TODO 44, 8 contacts, 1 frame; this work, 2 curves) | A (non-bonded repulsion, `repan` Cl 0.705, H 1.071, `REPSCALN`); H...H softened by `HHFAC` 0.629 | no beyond 2.0 A (0.00, this work); E_over +0.5 to +5 below 1.9 A by accident; `pair_repulsion` exists but is a system fit (scope x, region) and is refused with `topology_mode react` | L2: element-pair term A_ClH exp(-b r) on non-bonded Cl-H pairs at topological distance >= 4 or intermolecular (1,3 Cl-C-H pairs at 2.35 A would get +2.1 kcal/mol each with the fitted A = 56350, b = 4.3: must be excluded); H...H left out (amplitude 4, n = few, conflicting direction in the Fable energetics review 2.1) | 0 on gas-phase sets / removes the 1.75 to 2.0 A tail in halogenated solvents (MD: shortest Cl...H 1.84 -> 2.38 A, pairs < 2.48 A 51 -> 3, n = 1 start; held-out frame rms 9.2 -> 1.6, n = 1) | M: 1 Opus session (topological scope, react-safe, CUDA/ROCm or counted fallback); DLPNO scans 3 to 4 X-H...Cl pairs, about 10 core hours | low on the scorecard (no sentinel set has Cl...H contacts; HAL59 and chlorinated conformers in a Q37-type GMTKN55 run) | DLPNO-CCSD(T) on the CH4...ClCHCl2 scan of section 1: if E_int(2.0 A) < +3 kcal/mol, GFN2 over-states the wall and L2 shrinks |
| W2 | H-bond term over-binds N acceptors: only NH3, pyridine, aniline (+2.9/+3.0/+4.0 kcal/mol vs DLPNO, n = 3); alkyl amines not (n = 3) (Q49) | A (`xhbas(7)` 1.68 = pprcht); partly C (GFN2-fitted factors follow GFN2) | no: b2 = gfnff within 0.03 (Q49, n = 10). `hb_coop_term` reads `basicity_B` in its strength weight (`ff_workspace_gfnff.cpp:5519`, capped at 1), so N acceptors already get full water-strength cooperativity in chains (B12, energy not measured) | L3: N basicity per valence state resolved from the atom's own neighbours (aromatic 2-coordinate N; 3-coordinate N in a pi system; sp3 N by H count is borderline for the design rule, operator to decide) | 0 for sugars and alkyl amines / 2.9 to 4.0 per contact for the three types (n = 3); at the jl22 receptor about half of a +40 kcal/mol interface error at the FF-MD geometry (GFN2 ref, n = 1) | M: Q49 extension by about 12 complexes (imidazole, aminopyridine both sites, amide, acetonitrile, NH3 second geometry), about 20 core hours; 1 Opus session for the rule; GPU port of the factor before any preset (CPU-only today = counted fallback of the rev GPU hybrid) | S66 (N complexes, sentinel, rule +0.05), AHB21, CHB6 (charged N); not measured | emulate the valence-state rule on the existing Q49 E_HB,int split (`q49_analyse.out`) and on S66 with `hb_basicity_scale` from the Q37 harness (minutes, no ORCA): an S66 loss > 0.05 kills a global N factor |
| W3 | Per-solute H-bond factor 0.16 to 0.68 (5 solutes, 1 droplet each, GFN2) (TODO 45) | A plus geometry: at the GFN2-relaxed geometry receptor + 12 H2O agrees (-99.2 vs -100.1, n = 1), the 2x over-binding appears at FF-MD geometries (-70.4 vs -30.1) | no: `hb_scale_cross` etc. are system fits (not presettable); `hb_qassist` acts only on ionic donors/acceptors; `hb_coop_term` may add binding along solute-water chains (unmeasured) | none of its own: the sum of W1, W2, W4, W5 and of the PES shape where FF samples contacts that GFN2 finds repulsive | - | S (measurement only) | none | rerun `scripts/fit_hb_interface_factor.py` with `-method revgfnff` (and with L1/L3 emulated) on the five droplets: if the spread 0 to 0.7 stays, no single lever closes it |
| W4 | C-H...O at 2.4 to 3.0 A 0.3 kcal/mol per contact too weak (CH4...H2O vs RI-MP2, n = 1 system) (TODO 47) | A; reference C (MP2 without CP or CCSD(T); GFN2 too attractive at short range) | no (GFN-FF H-bond energy of a C-H donor with small q_H is 0, section 1) | cause not identified (no term of the split); a C-H acidity or a dispersion-damping change would be global | 0 / 3 to 6 kcal/mol for 10 to 20 C-H...O(water) contacts of a sugar (static extrapolation) | M (term split first) | high: S66 sentinel has C-H...O dimers, rule +0.05 at MAD 0.82 | per-reaction S66 errors of the Q37 arms for the C-H...O-dominated dimers (existing data): if GFN-FF already over-binds them, the lever is refuted |
| W5 | Many-body water at the receptor: water-water part GFN-FF -31 vs GFN2 -39 (12 waters, n = 1) (TODO 47) | A in plain gfnff | probably yes, not measured: `hb_coop_term` (auto on) closes the same deficit in WATER27 neutral clusters (section 0) | none new; measure b2 first | 0 / closes the 8 kcal/mol gap | S (1 Sonnet session, frames from the hybrid machine, a few GFN2 single points) | none (measurement) | b2 single points on the receptor + 12 H2O frames: water-water part with b2 still -31 -> coop does not transfer to the interface |
| W6 | Water clusters 20 to 25 % too weakly bound (n = 2-13, GFN2 geometries and reference) (TODO 46) | A (plain gfnff) | yes: WATER27 neutral MAD 13.4 -> 2.3 kcal/mol (n = 14, CCSD(T) ref, in-sample for 10 of them; `water27_split.out`) | nothing to build; the rev answer exists | - | S (repeat on the hybrid-branch GFN2 clusters with b2) | none | b2 on the hybrid-branch n = 2-13 clusters: if still > 15 % too weak, the WATER27 gain is a fit artefact |
| W7 | CHCl3 too compact, Cl...Cl < 3 A; H-bond and halogen-bond terms both pull (30-molecule cluster n = 1; droplet n = 1); interface over-bound 28 kcal/mol even with the cross H-bond at 0 (TODO 44/45) | A (Cl basicity 1.50 used by HB and XB; XB acceptor selection, 56 triples per molecule); C8 (pprcht not run) | no: K1/K2/P3 touch bonded halogens (share, E_over), not the XB/HB terms; `xbond false` is a diagnostic | L1: Cl HB basicity factor (HB term only, XB untouched; element parameter, switch exists); XB selection only after a pprcht check | 0 / the liquid HB energy -2.1 kcal/mol per CHCl3 roughly halves (Cl:0.5; section 1 well -3.05 -> -1.77, GFN2 -0.99, n = 1 curve); cluster Cl...Cl < 3 A 7 -> 2 with `hb_scale` 0.5 and XB off (n = 1) | S to M: no build for the factor; DLPNO of H2O...CH3Cl, H2O...CHCl3 (Cl side), CHCl3 dimer, about 5 to 10 core hours; GPU port before a preset | low on the scorecard (no Cl acceptor in the sentinels); HAL59 only through HB contacts | DLPNO on the H2O...ClCHCl2 scan of section 1: a DLPNO well deeper than -2.5 kcal/mol at 2.5 A kills L1 |
| W8 | Electrostatic embedding: EEQ charges of the rest frozen at set-up, no damping (HYBRID_QM_FF.md; no effect on the binding in frozen water, 6 frames, n = 1 droplet) | C (hybrid method) | EEQ charges are the same in revgfnff; `rev_frag_soft_charge` acts only on charged multi-fragment systems; the thin EEQ (Q48) changes speed, not charges (dense = thin to the solver tolerance) | outside revgfnff: per-step charges of the rest, Gaussian-damped point charges with the GFN-FF widths | - | M in the hybrid code | none | - |
| W9 | No link atoms, region must not be bonded; `pair_repulsion` refused with react (HYBRID_QM_FF.md, Q50) | C (hybrid method) | react mode not tested with the hybrid | outside revgfnff | - | L | none | - |
| (W10) | H-bond curve rises 1.4 to 2.0 x too steeply on the long-range side for every acceptor incl. water (Q49 M5, n = 4 curves) | A | no | global kernel damping, not an element parameter | unbelegt | L | high (all HB sets) | - (new force field) |

Note on the design rule (operator, Dec 6/9, 2026): element and element-pair parameters are allowed, group or fragment-class tables are not. L1 and L2 are
element / element-pair parameters. L3 is an element x valence-state parameter if the key is the atom's own hybridisation and pi membership; a key on
"amine, amide, pyrrole" would be a group rule. Zone factors and `pair_repulsion` with region or scope are system fits and never enter the preset.

## 3. What helps the QM/MM simulation and what only a static number

In mechanical embedding the solute-solvent terms cancel in a binding energy at a frozen environment (within 2 kcal/mol, 6 frames, n = 1 droplet;
HYBRID_QM_FF.md). The interface terms therefore act on the result only through sampling: which contacts the MD visits and what the free energy
along the separation (umbrella `com` CV, UMBRELLA_Q.md, not yet run with the hybrid) costs. Ranked by that:

- Changes sampling directly: W1/L2 (short Cl...H contacts disappear in MD, n = 1 start), W2/L3 (N-bound waters that GFN2 does not hold; the receptor
  error is +40 at the FF-MD geometry and +1 at the GFN2-relaxed one, n = 1), W5/W6 (hydration shell and the dehydration cost along the COM coordinate),
  W7/L1 (solvent structure and density of CHCl3).
- Mostly static: W4 (0.3 per contact, shifts no contact class), W8 with frozen charges (no measurable solvent effect, n = 6 frames).
- The validating metric for any lever is the interface energy over frames along the COM coordinate against GFN2 and, at a few frames, DLPNO, not a dimer minimum.
  The scorecard has no such axis; S66 is its only neutral NCI set, so L1 and L2 would be invisible to it. A DLPNO interface set built in Q53/Q54 can become one.

## 4. Ranking (benefit / effort) and roadmap

1. **Q52 (S, measurement, no build, no ORCA):** b2 against gfnff on the hybrid-branch interface data: receptor + 12 H2O at both geometries, the n = 2-13
   GFN2 water clusters, `fit_hb_interface_factor.py` with `-method revgfnff` on the five droplets. Needs the frames of the hybrid machine (not in the repository).
   Pre-registered criteria: (K1) water-water part at the relaxed geometry closes >= 50 % of the 8 kcal/mol gap -> W5 counted as covered by `hb_coop_term`;
   (K2) b2 complex-water interaction at the FF-MD geometry not more than 5 kcal/mol (20.9 kJ/mol) more over-bound than gfnff -> B12 harmless; else
   `hb_coop_term` must take the basicity factor out of its strength weight before L3.
2. **Q53 (S to M):** Cl acceptor and Cl-H wall against DLPNO-CCSD(T)/aug-cc-pVTZ with CP on the section-1 scans (CH4 and H2O on CHCl3, 8 points each)
   plus H2O...CH3Cl and the CHCl3 dimer, about 10 to 15 core hours (ORCA: operator decision). Criteria fixed before the jobs: L1 goes on if the DLPNO well of
   H2O...ClCHCl2 is above -2.5 kcal/mol and a single Cl factor brings all Cl complexes within 0.5 kcal/mol; L2 goes on if DLPNO at 2.0 A (CH4) is >= +3 kcal/mol.
   Then L1 is a flag (no build), L2 one Opus session (topological scope, react-safe), both with a GPU port or a documented counted fallback, GMTKN55
   (HAL59) and S66 under rule A before a preset proposal.
3. **Q54 (M):** N basicity by valence state: Q49 extension (about 12 complexes, about 20 core hours), rule emulated on E_HB,int first, then one Opus
   session. Criteria: the over-bound class (|mean e| >= 2 kcal/mol) separable from the others by the valence-state key with no misclassified complex;
   leave-one-out mean |e| reduced by >= 1 kcal/mol; S66, AHB21, CHB6 within rule A.
4. Later or never: W4 (term split before any lever; S66 risk), W10 and the many-body remainder (new force field), W8/W9 (hybrid method).

Outside revgfnff: electrostatic embedding and link atoms (hybrid code), zone factors (per-system fits), polarisation and the H-bond curve shape. The new
force field (`feature/new-reactive-ff`, `docs/new_ff/FF_NEW_REACTIVE_DESIGN_SYNTHESIS_2026-12-19.md` line 52) plans no H-bond term and polarisation only in
stage 3; L1 and L3 have no counterpart there, but the DLPNO sets of Q53/Q54 transfer to it as reference data, and the interface weaknesses W4, W5, W10 are
arguments for its polarisation stage (read only, nothing changed there).

## 5. Largest uncertainty and not checked

- The reference: almost every interface number is against GFN2, which under-binds N complexes and over-states short C-H...O attraction; the Cl numbers of this
  work are GFN2 only. Each lever is conditional on Q53/Q54.
- n = 1 per system throughout (one droplet, one frame set, one approach direction); the hybrid-branch numbers were not reproduced (Q49 reproduced only the GFN2 and
  HB-term values of two dimers).
- Not checked: the `hb_coop_term` energy for an N acceptor in a chain (B12); whether `pair_repulsion` and the rev repulsion blend add or overlap at 1.8 A
  (only E_over and bond were seen to differ); XB triple selection against pprcht (C8); GPU behaviour of any lever; the vault raw data named in TODO 46/47.
