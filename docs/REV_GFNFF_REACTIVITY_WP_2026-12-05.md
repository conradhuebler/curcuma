# revgfnff reactivity: work packages (Dec 5, 2026)

AI-generated plan (🤖), operator request of Dec 5, 2026: formulate and document the open reactivity items as work packages
(WP), then work them off. Status of every number is the one of its source document; nothing here is TESTED. Goal G1 of
[REV_GFNFF_ROADMAP.md](REV_GFNFF_ROADMAP.md) ("reactivity is a goal"), standing rules: `gfnff` stays bitwise, rule A
(MAD <= gfnff + 0.05, n >= 10), rule B (<= previous revgfnff + 0.05, may be violated where A holds), sugar ranking must
not get worse, every number with n, defaults only by the operator, out-of-sample check mandatory (the sigma-depth table
failed leave-one-set-out), `dE_jump` statistics only with `-gfnff.disp_c6_fused false`, the 5 T0 criterion does not
work below 10 atoms, a GFN2 pattern is not a reference.

**Design rule clarified (operator, Dec 9, 2026, option A):** allowed are parameters per atom (element, valence state, charge state) and per element pair; forbidden are parameters per group of three or more atoms, per functional group or per fragment class. Data plan: 4-6 anions per element with different atomic charge, E_Z(q) with 3 parameters per element, leave-one-anion-out.

**Design rule (operator, Dec 6, 2026):** no group parameters. Parameters are atom-specific or element-species-specific only
(element x valence state / hybridisation x charge state); functional-group or fragment-class tables are not wanted, neither for
the charge model (RWP-Q, RWP4) nor for the well depths (RWP1, RWP2). Reference data may contain groups, the model may not.

## 0. Where we stand (sources in brackets)

- Static barriers, B1s against gfnff (corrected Dec 6, 2026 after the Fable review: the lever-search table lists WEIGHTS, i.e. the contribution of
  a group to its set MAD (|e|/n_set), not the MAD of the group): SN2 barriers of BH76 (16 reactions) MAD 34.2 against 85.0 (7.2 and 17.9 are
  the weights times 16/76; 34.2 = BH76_anionic of REV_GFNFF_RWP3_SN2), H-transfer barriers of BH76 (36) MAD 19.2 against 38.6 (weights 9.1 and 18.3
  times 76/36), proton-transfer barriers PX13 + WCPT18: sum of the two set MADs 128.7 against 174.8, pericyclic/diverse barriers: sum of set
  MADs 61.9 against 77.3 [REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md]. The earlier statement 'half of the SN2 barrier error sits in
  Phase-1 dependent bond (+36) and angle (+27.5) terms' does not hold (RWP3: one path frame only); what dominates are two discrete
  topology steps [REV_GFNFF_RWP3_SN2_2026-12-05.md]; the DA reaction energy +34.9 against -63.7 (B0) and N2 + H -124.4 against -4 are
  bond-term errors [REV_GFNFF_REACT_PATHS_2026-11-19.md, S2 addendum]; radical H-transfer barriers 25-50 too high, position of the maximum right [same].
- React MD: neutral systems stable (0 of 360 runs above 5 T0, B1s), charged water clusters collapse in 3 of 49 (B1s),
  6 of 49 (B0) runs, 0 of 50 with `eeq_phase2_reg` (now in the react preset) [REV_GFNFF_H3O_COLLAPSE_2026-12-01.md,
  REV_GFNFF_EEQ_PHASE2_REG.md]. Metal clusters: `rev_metal_form_guard` in the react preset removes the rebuild storm
  (Pt4 112838 -> 1131 rebuilds, n = 8) [REV_GFNFF_PT_STORM.md].
- Scenario comparison with the GFN2 pattern (no reference): event pattern equal in 1 of 11 inputs, partly in 3, different
  in 7 [REV_GFNFF_AMMONIA_SCENARIOS.md in the agent branch]; the lever search showed that missing attraction before bond
  perception is NOT the cause of Haber 0/6 N-H and the inert soup, the cause is open [REV_GFNFF_LEVER_SEARCH_REACT_2026-11-28.md].
- Note (Fable review, Dec 6, 2026): 'no parameter lever' means no lever that passes rule A/B and leave-one-set-out together; levers with a positive leave-one-set-out gain exist (+109.1, +25.2, +9.3 in the static lever search) and the RWP2 lever (+46.2) is now the default b2.
- Share of the static error a parameter cannot reach (disjoint, 52 closed-shell sets): MB16-43 20.2 %, open-shell
  reactions (no spin) 17.0 %, metal 12.0 %, charged 11.3 %, closed-shell neutral without metal 39.4 % [static lever search].

## 1. Work packages

Each WP: goal, starting point, questions, method, acceptance, dependencies, data the operator would have to supply,
effort (S <= 1 day of agent work, M = days, L = weeks), agent type. Priorities: P1 do first, P2 next, P3 later.

### RWP0 - measurement basis and metrics (P1, S/M, Sonnet then Opus)
- **Goal:** one repeatable harness that scores reaction quality (barrier error, reaction-energy error, path-shape rms,
  event pattern, `dE_jump` with `disp_c6_fused false`) per arm, so that every later WP is measured the same way.
- **Starting point:** react path benchmark of Nov 19 (n = 1 path per reaction, GFN2 CI-NEB as stand-in, 8 of 40 open-shell
  paths do not converge), scripts under `_agent_artifacts_2026-11-18/react_paths/`, `s2_paths/`; the `dE_jump` sums of
  earlier documents (scenario report -18731/-20858 kJ/mol, fading-well test) are suspect: they were taken with the fused D4
  view detached (artefact in the Pt storm).
- **Questions:** which earlier `dE_jump` statements survive with `disp_c6_fused false`? Which path set is usable without new
  references (BH76 radical H transfer 18 paths, 6 NEB bands, PX13 paths)? What is the noise level of one replica?
- **Method:** re-run the fading-well, `rev_react_p1_definite`, Pt-storm and scenario dE_jump measurements on one
  replica set; write `scripts/react_quality.py` (inputs: arm flags, path set; outputs: table with n); fix the path set and
  the arms (B0, B1s, B1s + candidate lever) in a manifest.
- **Acceptance:** one table "arm x path class" with n for B0 and B1s reproducible by one command; list of earlier
  `dE_jump` statements with verdict (holds / artefact / not re-measured).
- **Data needed:** none (GFN2 stays a diagnostic); better references are WP-Data (section 3).

- **Status (Dec 5, 2026, done, [REV_GFNFF_REACT_QUALITY_HARNESS.md](REV_GFNFF_REACT_QUALITY_HARNESS.md), `scripts/react_quality.py`):** 40 local paths, 280 runs in 20 s; the Nov 19 table is reproduced (ALL = B1s react 43.4 / 32.0 / 20.9); B1s improves the NEB-TS barrier 43.5 -> 13.6 (n = 6) and PX13 142 -> 53 (n = 3) in the per-frame static path, but the react replay is worse for B1s (PX13 192 against 53, SN2 reaction energy 78 against 34); `disp_c6_fused` changes only sums, not trajectories (48 of 48 pairs md5-equal) and not medians; the STAGE1 statement "maximum 4-9 kJ/mol" does not hold any more (4 of 6 runs have an event of 85-328 kJ/mol, same with false); FADING_REMOVAL:72 (sum 4526.9 -> 728.2) is contradicted (fa2, 20 ps, n = 3: sums with the react default switches on +431/+809/+2457, off +46/-3/+159 kJ/mol; open, belongs to RWP8); noise: events per run sd/mean 72 % / 29 % / 53 % (n = 6), a change below about 2 sd is no finding at n = 6.

### RWP1 - radical valence and radical pairs (P1, M, Opus)
- **Goal:** a rule for atoms with free valence (OH, NH, CH, CH2, CH3, isoformyl C of COH) that fixes the COH sink and the
  radical H-transfer barriers without breaking rule B.
- **Starting point:** prototype `rev_radical_hyb` (diff `rev_radical_hyb_prototype.diff` in the archive, not applied):
  COH sink CO + H2O -> COH + OH -47.3 -> +144.2 (GFN2 +134.4, n = 1), stepwise X-H energies mean |error| 43.7 -> 19.6 (n = 10, ATcT
  values quoted from memory, to be checked), CO2 forms in 3 of 3 WGS runs instead of 1; costs: rule B on 10 sets (WCPT18 +9.5,
  YBDE18 +2.2, BHDIV10 +2.6, PA26 +2.6, RC21 +1.6, G2RC +1.4), closed-shell OH- +39.4, HOCO deeper, WGS hotter; variant `_xh_only` rejected.
- **Questions:** can the rule be limited to atoms that are really radical in the fragment (free valence on both atoms of a
  forming pair, neutral fragments), so that closed-shell OH-, TS centres and ions are untouched? Radical-pair window
  (lever 2: barrier <= 3 kcal/mol on 7 pairs, but pulls H bonds into the window: w8 12 -> 608 rebuilds/ps) with a free-valence restriction and a
  window placed by the well-tail energy for H-H (forms at 1.0-1.3 A)? Linear against bent HCO (C-O row switch)?
- **Method:** class-resolved scan of the rule on the 10 sets it breaks; restriction by perceived radical state;
  emulation with the exact linear model, then flag test; FD gate; react campaign (RWP0 harness).
- **Acceptance:** rule A not worse than B1s on any n >= 10 set, rule B violations <= 2 sets with a stated reason, COH sink
  within 30 kcal/mol of the reference, WGS CO2 in >= 2 of 3 seeds, no hotter than B1s (fraction above 2 T0, n = 12 pairs).
- **Data needed (operator):** ATcT stepwise bond energies (O, N, C hydrides, HCO, COH, HOCO), COH-HCO gap (CCSD(T)),
  recombination curves H + CH3, CH3 + CH3, OH + H, NH2 + H (CCSD(T)/MRCI), Morse/RKR curves OH, NH, CH, H2.
- **Depends on:** RWP0.

### RWP2 - bond-forming reaction energetics: Diels-Alder, cycloaddition, N2 + H (P1, M, Opus)
- **Goal:** the reaction energies of bond-order-changing reactions have the right sign and size.
- **Starting point:** DA reaction energy +34.9 against -63.7 (B0), DARC (14) 53.1 against 132.4 (gfnff), N2 + H -124.4
  against -4 (reference uncertain: GFN2 itself 33.9 off); of 18 switches only `strength` lowers the DA error (-10.8);
  error sits in the bond term (repulsion +14.2 and torsion +7.7 identical in all arms). The mg3/strength depth by bond order
  fixes DARC/DC13/MB16-43 but breaks isomerisations (ISO34): one well cannot do both (Nov 17 finding).
- **Questions:** what exactly is wrong per bond class in the DA endpoint (C=C -> C-C, new sigma bonds), is it the depth of the
  sp2/sp3 transition (hybridisation change along the path), the pi-bond term, or the neighbour terms (angle/torsion/inversion
  of the new ring)? Does the result persist with the exact-emulation model (reaction energy linear in per-class depth changes)?
- **Method:** per-class decomposition of DA, DARC, DC13, MB16-43, ISO34 (bond dumps + term tables), linear emulation with
  leave-one-set-out; candidate levers: pi-bond depth vs bond order, hybridisation-change term; one prototype if the
  emulation is out-of-sample positive.
- **Acceptance:** DA reaction energy within 40 kcal/mol (n = 1 path, GFN2 comparison only) or a clear statement that no
  parameter lever exists; DARC not worse than gfnff; ISO34 and rule A/B unchanged.
- **Data needed:** r2SCAN-3c or DLPNO for DA/cycloaddition endpoints (ethene + butadiene, retro-DA, cyclobutene opening).
- **Depends on:** RWP0.

- **Status (Dec 5, 2026, phase 1 done, [REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md](REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md)):** the pi bond is priced too deep (drop from bond order 2 to 1), not the C-H hybridisation premium and not the neighbour terms; opt-in prototype `rev_well_strength_ring4` (default 0, 4-ring depth); bundle `-gfnff.rev_well_strength_pi 0.555 -gfnff.rev_well_strength_ring4 0.074` on B1s: DARC (14) 53.15 -> 24.73, FH51 (51) 29.99 -> 25.61, BHDIV10 (10) 31.23 -> 24.23, sum of set MAD gains without the ion sets +48.4 (leave-one-set-out emulation +46.2 out of sample), cost PArel +3.20 (rule A already violated), rule-B list ISOL24 +0.42, YBDE18 +0.41, BH76RC +0.36, RC21 +0.30, MB16-43 +0.18; sugar identical; DA path +24.1 -> -4.95 (GFN2 -63.7; against the DARC CCSD(T) reference -45.4 the error falls from +63.9 to +34.8, n = 1); not yet measured in react MD.

### RWP3 - charge-dependent transition states: SN2 and ion-molecule reactions (P1, M, Opus)
- **Goal:** halve the remaining SN2 barrier error and replace the in-sample choice c0 = 1.
- **Starting point:** soft fragment charge (`rev_frag_soft_charge`, c0 = 1) takes BH76 anionic SN2 (n = 16) 70.9 -> 34.2,
  Cl path barrier error +90.5 -> +53.4 (n = 1 path), G21EA Cl2- +43.8 (n = 1); c0 chosen on the same 16 reactions (no
  hold-out); the rest sits in Phase-1 dependent bond (+36) and angle (+27.5) terms and in the discrete fragment detection (C-Cl at
  2.205 A is just outside the 1.25 x radius sum); soft charge is inactive in react mode.
- **Questions:** which Phase-1 quantity (CN-dependent charges feeding bond/angle parameters) is wrong at the TS? A smooth
  fragment merge in Phase 1 (rejected: breaks the FD gate because of the missing dq/dx term) could be possible with the adjoint EEQ solve; a
  react-mode analogue of soft (ensemble variants + soft contact)? How do the SN2 paths behave in react MD after the endpoint
  artefact is removed (+107 jump exists only in the react replay)?
- **Method:** hold-out set of anionic SN2 reactions (more nucleophiles/leaving groups, F-, Cl-, Br-, OH-, CN-; locally available
  sets first, e.g. BH76 SN2 subsets, S2 paths), then c0 scan out-of-sample; Phase-1 term attribution with the oracle charges
  (done for Cl: Coulomb 21.0 -> -66.9); adjoint-EEQ design note.
- **Acceptance:** hold-out MAD for SN2 barriers <= B1s + 0 on the training sets and improvement on the hold-out; FD gate
  of the full surface; G21EA Cl2- handled (X2- exception or rule).
- **Data needed:** a high-level anionic SN2 path set (barriers and ion-molecule complexes, DLPNO-CCSD(T)/CBS) as hold-out.
- **Depends on:** RWP0 (path metric).

- **Status (Dec 5, 2026, phase 1 done, [REV_GFNFF_RWP3_SN2_2026-12-05.md](REV_GFNFF_RWP3_SN2_2026-12-05.md)):** no independent anionic SN2 reference exists locally (4 TS in BH76 = the training set); the "half of the error in Phase-1 bond/angle" statement does not hold (it came from one path frame, C-Cl 2.205 A); what dominates are two discrete topology steps at the TS (fragment split, pass-2 bond loss of the charged halide, 17 to 96 kcal/mol, GFN2 smooth within 5); the adjoint Phase-1 solve would gain about 0.5 kcal/mol (not worth building); most of the remaining BH76 anionic MAD is the reaction-energy error of the anions (CH3F + OH- -> CH3OH + F- +157), which belongs to RWP4. Next: make fragment merge and pass-2 bond membership smooth (new WP item), single-atom X2- rule.

- **Status (Dec 5, 2026, RWP3b, [REV_GFNFF_RWP3B_2026-12-05.md](REV_GFNFF_RWP3B_2026-12-05.md)):** single-atom soft rule built as opt-in `rev_frag_soft_skip_single_atoms` (2 of 2972 structures change, both in sets outside the rules, G21EA 590.26 -> 588.51, SIE4x4 296.28 -> 295.54; B1s adoption is the operator's decision); smooth bond membership built as opt-in `frag_charge_window_bonds` (+ `frag_charge_window_scope heavy`, needs `frag_charge_s_max > 1`): the SN2 stretch surface is continuous (FD <= 4.6e-8 Eh/A) but the BH76 TS error rises from 10.96 to 59.16 (n = 4 TS) and BH76 MAD from 27.64 to 34.22 (rule B), PArel improves 27.81 -> 18.38 (n = 20); smoothing only redistributes the step heights (two-description energy differences, GFN2 smooth within 5); with Br- and I- the same two steps appear (A +38.9/+23.6, B +25.9/+16.1); a TS geometry uncertainty of 0.05 A moves the B1s barrier 24-39 (Cl, Br, I) or 96 (F) kcal/mol; correction: a negative charge enlarges the pass-2 radius (rtmp -= q * 0.23), it does not shorten it; further options (plateau-keeping windows, an infinite-conductance contact) stay in-sample without hold-out data.

### RWP4 - proton transfer and charge state (P2, M/L, Opus)
- **Goal:** physically meaningful proton transfer in charged clusters (Grotthuss, HF + OH- against F- + H2O) and a charge-state
  reference that covers more elements.
- **Starting point:** the F- + H2O -> HF + OH- energy was -141.5 (B0) against +20.8 (CSR: +17.6, n = 1); CSR offsets only for
  F, Cl, O, N, C, S and anions (cations fit PA26 only, no hold-out gain); CSR makes ion pairs without halide worse (48 -> 182, n = 19)
  and IL16 worse (+1.81, n = 16); in react the ensemble + proton assignment + CSR (EPC) suppresses H exchange (6 of 42 runs with
  transfer against 40 of 42 for B0, 0 H switches in H3O+ at 1200 K against 503) and is 2.7x slower; the physical status
  of the suppression is unknown.
- **Questions:** is H exchange in water clusters suppressed correctly (reference: ab-initio MD or QM energies of proton-hopping
  profiles), is the offset the right model (continuous in the transferring proton), can the offset be assigned per atom (element x valence state x charge) instead
  of per fragment charge (no group tables, see the design rule), and what replaces the ensemble variants that hit the variant guard (XC on B1sC: 8 early ends)?
- **Method:** F-/OH-/H3O+ micro-solvated transfer profiles (n = 1..6 waters) with local GFN2 as diagnostic; offset on the continuous
  proton position; extension to Br, I, P with measurable local data only; ion-pair handling (IL16); decide the fate of EP/XC for the default.
- **Acceptance:** transfer profiles within a stated factor of the reference barrier, no run hotter than B1s, IL16 and WATER27
  not worse than B1s, XC variant count bounded.
- **Data needed:** micro-solvated proton-transfer scans and PA/PT energies for the list in REV_GFNFF_TODO (Br-, I-, alkoxides,
  carboxylates, thiolates, amide anions, amines, pyridinium, imidazolium, guanidinium, Zundel/Eigen).
- **Depends on:** RWP0, RWP8 (variant limit).

### RWP-Q - charge model: EEQ with integer fragment charges against a split-charge model (P2, L, Fable review first, then Opus)
- **Goal:** decide how revgfnff gets charges that are continuous in the bond graph, without the discrete fragment decision that
  produces the SN2 steps, the HF + OH- sink and most of the charge-related workarounds (SOFT, CSR, ensemble, proton assignment,
  `eeq_phase2_reg`).
- **Starting point (Dec 6, 2026, operator request to take it up as a work package):** stage 2 (SQE, `rev_charge_model sqe`) is built
  but stays opt-in since Sep 22, 2026 (no reproducible kappa_Z from five fit campaigns, a global kappa > 0 moves neutral TS
  barriers by tens of kcal/mol; five-point gate unmet, REV_GFNFF_STAGE2.md); today's check: SQE with a uniform kappa (0.85 and
  0.3 for H, C, F, Cl) does not remove the SN2 steps (largest neighbour jump Cl 26.9 -> 40.7/56.0, F 96.4 -> 121.6/154.5 kcal/mol,
  GFN2 1.4/1.5; n = 2 scans, one kappa set each, not a fit); RWP3/RWP3b: the steps sit in discrete fragment and pass-2 bond
  membership and are energy differences of two complete descriptions; no independent anionic hold-out exists locally.
- **Questions:** which established models avoid integer constraint groups and what do they cost (see the Fable review request:
  SQE, ACKS2, EEM/ReaxFF-style, charge-transfer terms of polarisable force fields, QTPIE, bond-order-dependent hardness,
  machine-learned charges)? Does any of them fit GFN-FF's parameter set (chi, gamma, alpha, CN dependence) without a global
  refit? What data does a defensible kappa (or analogue) need so that it is not in-sample again?
- **Method (decided Dec 6, 2026 after the Fable review, REV_GFNFF_FABLE_REVIEW_2026-12-06.md):** Q0 generate an r2SCAN-3c hold-out locally
  (SN2 scans with several nucleophiles, proton-transfer scans, Hirshfeld charges and dipoles; operator approval for the ORCA runs given,
  compute budget to be fixed) and an atomic valence-state table (IE and EA per element, valence state and charge, atomic quantities only, see
  below); Q1 merge the soft switch and SQE `vanishing` into one pair-capacity model on the geometric pair set (kappa = 1/c, bond-order
  dependent, no fit of kappa_Z per element before the hold-out exists); Q2 energy-based state mixing with coupling (EVB) plus CSR as diagonal
  offset, merged with RWP4. No sixth kappa_Z fit, no import of ACKS2/QTPIE/EEQ_BC as the next step. The old five-point gate of STAGE2 is
  superseded (it still demands the Cl2-/F2- r2SCAN-3c curves that were found 32 %/46 % too shallow on Sep 23, 2026).
- **Species-specific IE/EA idea (operator question Dec 6, 2026; restricted by the design rule above to atom/element-species parameters):** the energy of a
  charge state E(q) = chi q + 1/2 J q^2 with chi = (IE + EA)/2 and J = IE - EA is the root of EEQ/EEM/QEq; what GFN-FF's EEQ fits are charges, not the
  energies of charge states, which is why CSR offsets are needed. The parameter set would be indexed by element x valence state (hybridisation class
  of the atom: sp3, sp2, sp, resolved from the atom's own neighbours and CN, as GFN-FF already does) x charge state (-1, 0, +1) and filled from
  ATOMIC valence-state quantities: IE and EA of the atom in a defined valence configuration (orbital-averaged promotion energies: Delta-SCF
  of free atoms and ions in prepared configurations, r2SCAN-3c or a better atomic method), plus a cubic term; molecular environment enters
  only through the existing CN and charge dependence, not through group tables. Open: whether atomic valence-state values reproduce
  the charge-state energies in molecules (e.g. the F- + H2O -> HF + OH- balance, PA26) or need a single global scaling per element; this is the
  first measurement of Q0. Not yet tested; the literature on valence-state/orbital electronegativity by hybridisation (PEOE-type, Hinze/Jaffe-type,
  bond-dependent EEM) is quoted from memory.
- **Fallback Q3 (operator idea, Dec 6, 2026): an ML charge model if no analytic form proves practical.** Trigger: Q1/Q2 fail the RWP-Q acceptance on the
  Q0 hold-out. Conditions to be fixed before any work: (a) design rule: only atom-specific (per element species, atomic environment
  descriptor of the atom itself, no group or fragment tables), to be confirmed by the operator for learned environment descriptors; (b) total charge
  conserved by construction (normalisation or a constraint), charges and their geometry derivatives smooth, so that forces carry the dq/dx term exactly
  (FD gate of the full surface); (c) the charge-state energy is a separate question: a charge model alone does not give E(q), so the ML part must
  either predict the charge-state energy offsets (CSR replacement) or be combined with them; (d) training data: r2SCAN-3c charges (Hirshfeld/CM5)
  and charge-state energies on diverse frames incl. react-MD frames and anionic/proton-transfer geometries (Q0 scope must then be extended; data
  volume 10^3 to 10^4 frames is the Fable estimate, from memory, unchecked); (e) existing infrastructure: ACSF + sparse KRR of the delta-ML branch
  (`feature/delta-ml`, docs/DELTA_ML_SAMPLING_2026-10.md), GPU path and cost per MD step to be measured; (f) a hold-out of unseen elements/systems.
- **Acceptance:** BH76_anionic gain >= 20 % with AHB21/CHB6/IL16 each not worse by more than 1 kcal/mol, neutral chemistry matrix (conformers <= 1.6,
  NCI <= 8 kcal/mol MAD), react-MD NVE slope not worse than B2, kappa (or its analogue) reproducible from two starting points, the SN2 step test with
  the bond membership held fixed (a jump above 10 kcal/mol means perception, not charge), hold-out MAD not worse than in-sample by more than a stated
  margin; the Cl2-/F2- curve gate is replaced by hold-out curves from Q0.
- **Q0 status (Dec 5, 2026, ORCA 6.1.0, 🤖 ⚙️):** priorities 1-4 run (r2SCAN-3c; 438/460 jobs, 4.6 core-h) plus wB97X-3c (85 of 91 scans) and DLPNO-CCSD(T) (16 pre-check, 66 of 69 scans); data in `_q0_orca/` (outside the repository, copy in the archive). Pre-check on the four BH76 SN2 TS (n = 4), intrinsic error I: r2SCAN-3c mean |I| 10.83 (fails the <= 10 criterion), wB97X-3c max 4.75 / mean 2.49, DLPNO max 0.56 / mean 0.32 kcal/mol. Forward barrier from separated reactants, 20 TS with all three levels (single points on r2SCAN-3c geometries, geometry effect not checked): wB97X-3c - DLPNO MAD 3.18 (max 9.46), r2SCAN-3c - DLPNO MAD 10.14 (max 15.05, always too low). Hold-out level = DLPNO, wB97X-3c as fast second level. Gaps: 12 CCSD(T) atom jobs crash in ORCA MDCI, Br/SH and I/SH TS did not converge (6 dependent jobs blocked), 10 complex minima carry one or two imaginary modes (flag `imag_flag`, energies kept). Valence-state table, ground configurations: [REV_GFNFF_Q0_ATOMIC_TABLE_2026-12-05.md](REV_GFNFF_Q0_ATOMIC_TABLE_2026-12-05.md).
- **Q1/Q2 status (Dec 5, 2026):** hold-out baseline [REV_GFNFF_Q1_HOLDOUT_2026-12-05.md](REV_GFNFF_Q1_HOLDOUT_2026-12-05.md) (b2 forward-barrier MAD 24.5, TS error I 28.2, reaction error 69.1 vs DLPNO, n = 20/20/14; error mostly in the separated reactants, so pair capacity (Q1) cannot move it); Q2a atomic closure [REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md) (Br/I entries built in, reaction error 82.4 -> 40.1); Q2b offline EVB [REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md](REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md): no gain on the available diabats, next step = valence-bond diabats as ensemble variants (code change, opt-in).
- **Data needed:** anionic SN2 hold-out (RWP3, Q0), Cl2-/F2-/Br2- DLPNO curves (exist for Cl, F), micro-solvated transfer scans (RWP4, Q0).
- **Depends on:** RWP0, RWP3 (hold-out), Q0 (ORCA plan: `_q0_orca/PLAN.md`).

### RWP5 - metals and catalysis (P2, L, Opus + operator data)
- **Goal:** H2 dissociation on Pt clusters and N2/H2 on Fe have the right thermochemical direction; metal events are cheap and smooth.
- **Starting point:** Pt4 + H2 dissociation +110.0 against -10.7 (GFN2, n = 1); with `rev_well_form sigmapi` + `rev_tm_x_depth 46.5` -5.1;
  WELL (`strength`) speeds H2 splitting on Pt4 (H2 intact at the end 1 of 8 against 6 of 8) with positive `dE_jump` sums that
  the metal guard does not remove (+917 kJ/mol median, n = 8, WELL is the cause in n = 4 seeds); Fe4: N-H in 1 of 12 runs; remaining
  guard problems: late begin +236.7 kJ/mol (n = 1), parameter rebuild when a formation is undone, C1 window start.
- **Questions:** what is the metal reference (GFN2 only; DLPNO/PBE0 cluster energies?), does a metal-ligand well depth fix
  the adsorption/dissociation direction, can `rev_window_c2` be adopted for metal pairs only?
- **Method:** Pt_n-H and Pt_n-H2 binding curves (rigid, GFN2 diagnostic) -> depth per element pair; guard follow-ups; Fe4/Pt7 with
  the Haber and Doebereiner inputs; consider the TM schalter outside MOR41.
- **Acceptance:** dissociation energy sign and size within 30 kcal/mol of the reference on Pt4/Pt7, guard keeps sum
  |dE_jump| per ps below B0, no regression on the neutral campaign.
- **Data needed:** Pt_n-H/H2/O/OH binding energies and H2 dissociation energies (n = 4, 7 at least), Fe_n-N/NH_x/N2.
- **Depends on:** RWP0.

### RWP6 - open-shell chemistry without spin (P2, L, design first, Fable/Opus)
- **Goal:** decide how revgfnff can represent triplet versus singlet chemistry (O2, carbenes, radicals) or how it must refuse.
- **Starting point:** no spin variable; open-shell reactions are 17.0 % of the static error and the triplet-O2 control is
  bitwise the singlet (n = 8); the radical hybridisation rule (RWP1) is a closed-shell workaround; spin is only a closed-shell flag in the code.
- **Questions:** a spin-dependent bond-order correction term, a pairing penalty that depends on the number of unpaired electrons
  per fragment (analogous to the charge-state offset), or a warning/refusal for `-spin > 0` in react? What does the reference
  set (G2RC, radical sets) allow to fit?
- **Method:** design document with the minimal model (fragment-level multiplicity offset), emulation on open-shell sets, no code
  before the emulation is out-of-sample positive.
- **Acceptance:** documented decision (implement / refuse with message) and, for implement, the emulated gain with leave-one-set-out.
- **Data needed:** reference energies of singlet/triplet pairs (O2, CH2, NH, OH recombination) and a radical reaction set with spin states.

### RWP7 - scenario closure: Haber-Bosch, soup, WGS, Doebereiner (P2, M, Sonnet then Opus)
- **Goal:** explain the open scenario differences and decide which are model limits.
- **Starting point:** Haber forced 0 of 6 N-H and Fe4 N-H 1 of 12; soup without C-C/C-N/C-O in 3 of 3; WGS CO2 in 1 of 3 (COH sink,
  RWP1); N + H2 -> NH + H exothermic in revgfnff (-40.9 against ATcT-based +24.3) with a lower rigid barrier than GFN2 (+12.0
  against +30.2); the true cause of the Haber failure is open.
- **Questions:** why does N + H2 / N + H not lead to N-H in MD (drift, valence cap, the cooldown, the pair-validity gate, the
  `rev_bo*` windows)? Is N2 + H2 on the surface (not N + H) the relevant step?
- **Method:** event tracing (`CURCUMA_REACT_EVENTLOG`) for N, H2 and N2 + 3 H2 in gas with the pull potential, per-step term
  tables at the closest N...H approach, windows and gates switched off one at a time.
- **Acceptance:** a causal statement per scenario (evidence), at least one scenario (Haber gas) reaching NH3 in >= 2 of 3 seeds
  or a documented reason why not.
- **Depends on:** RWP0, RWP1.

### RWP8 - react dynamics robustness (P2, M, Opus)
- **Goal:** react MD does not collapse, drift or heat for reasons of the potential.
- **Starting point:** `eeq_phase2_reg` removes the Phase-2 pole (charged clusters 6 of 50 -> 0 of 50) but the rejected-solve counter
  is a weak early warning (1 of 6 collapses had a rejected solve); f_w10 2000 K r2 collapsed without charge divergence (missing short-range
  H-H wall); B1s worsens NVE energy conservation in the reactive H2 bath (slope 2.86e-3 against <= 9e-4 Eh/ps at dt 0.0156, strength well;
  `cli_simplemd_18` gate arm pinned to b0); the harmonic wall makes Etot drift (nh3_3 3e-7 -> 7.9e-3 Eh/ps); the ensemble
  (arm E) is memory-unbounded without proton mode (guard at 256 variants, MD exit code 0); react with a cell, with SQE refused.
- **Questions:** dt cap for B1s (smaller shipped cap or recalibrated gate); H-H/O-H short-range wall (lever b of the collapse
  report); detection of the missing-wall case; exit code of the variant guard.
- **Method:** NVE sweeps (dt, wall off) on the H2 bath, the water clusters and the neutral campaign; wall prototype
  (opt-in) tested on f_w10 2000 K; fix exit code.
- **Acceptance:** B1s gate arm of `cli_simplemd_18` passes with a stated dt; collapse rate on independent cells (not replicas of one cell: charged, >= 14 cells with n >= 5 per cell, i.e. more than the 50 runs of the S12 design) with a Clopper-Pearson upper bound <= 0.07;
  guard stops with a non-zero exit code.
- **Depends on:** RWP0.

### RWP9 - react performance and GPU (P3, L)
- **Goal:** react at 300-1300+ atoms is useful on the GPU.
- **Starting point:** stages R1 (react in the CUDA hybrid, opt-in `rev_gpu_react`, GPU 1.0-1.3x CPU 8 threads for 309-1296 atoms,
  1.03-1.26x with events) and R2 (scan over a Verlet cell list, scan 0.298 -> 0.089 ms at 117 atoms, 23.4 -> 0.57 ms at 1296, whole-run gain
  only 1-7 % with events) are in; R5 (local rebuild of the corner parameter sets; 122 of 176 ms per call in an event storm) is being
  designed (agent branch `agent/react-r5`); R3 (incremental device update, 1-2 days), R4 (corner blend on the device, 1-2 weeks, high risk), device path for
  `eeq_phase2_reg` (needed so that the react preset and `rev_gpu_react` can coexist).
- **Acceptance:** per stage as in `docs/REV_GFNFF_REACT_GPU.md`.

### RWP10 - path quality and tooling (P3, M, Sonnet/Opus)
- **Goal:** the tools to evaluate and use reaction paths exist.
- **Starting point:** FF-NEB seems to use the topology of image 0 (endpoint +133 kcal/mol against the single point, n = 1 run, not confirmed in code);
  the react replay SN2 endpoint jump +107 exists only in the replay; no steered MD, RATTLE not with react, `-opt` has no distance constraints;
  path-shape rms 24.4 (B0) against the roadmap target 6; spurious maxima on paths without a reference maximum (8 of 8).
- **Method:** confirm the NEB topology handling in code; constraint-based paths (scan with react topology per frame), path
  benchmark in the RWP0 harness.
- **Acceptance:** NEB with per-image topology (or a documented refusal), path-shape rms reported per class.
- **Depends on:** RWP0.

## 2. Order of work

1. **RWP0** first (all others measure with it); in parallel the analysis halves of **RWP2** and **RWP3** (they need no new binary).
2. **RWP1** (prototype exists), then **RWP8** (robustness items that block defaults), then **RWP7** (needs RWP1).
3. **RWP4**, **RWP5**, **RWP6** need reference data or design decisions: start with the data list below.
4. **RWP9**, **RWP10** in the background.

### 2a. Roadmap of Dec 6, 2026 (after Q0-Q2 and the two Fable reviews)

AI-generated (🤖); sources: [REV_GFNFF_Q1_HOLDOUT_2026-12-05.md](REV_GFNFF_Q1_HOLDOUT_2026-12-05.md), [Q2A](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md),
[Q2B VB diabats](REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md), [Q2B EVB stage 2](REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md), the two independent Fable
reviews [A](REV_GFNFF_FABLE_REVIEW_ML_A_2026-12-06.md) and [B](REV_GFNFF_FABLE_REVIEW_ML_B_2026-12-06.md) (both from memory and search abstracts,
no full texts, nothing computed; after a cross-read they agree on the points marked "agreed"). Every gate is a measurement, every compute step needs the operator's
release (the compute machine is currently reserved by the operator; nothing runs).

**Done (state of the code and data):** Q0 hold-out (DLPNO-CCSD(T) reference, 20 SN2 TS with all levels, plus iodine and NH2/PH2 TS: P6); Q1 baseline measured (b2 forward barrier MAD
24.5, TS error I 28.2, reaction error 69.1 vs DLPNO; forward error = I + reaction error / 2, the two shares are about equal, 28.2 vs 34.6; after CSR T3 the TS dominates, 28.5 vs 20.1);
Q2a Br/I entries built into the CSR table (reaction error 82.4 -> 40.1, n = 14, effective 6 group values); Q2b opt-ins `rev_vb_diabat`, `rev_vb_contact_rep`, `rev_vb_bond_dissoc`,
`rev_vb_evb` (+ R5, R6; plugin ABI 41; K1 complex binding and K2 scan shape not met, the couplings of N and P are 4-12x smaller than of the other elements, mean-h prediction for an unseen
element is worse than b2); **the EVB line is stopped** (agreed). r2SCAN-3c is not a reference for SN2 (mean |I| 10.83, n = 4), wB97X-3c is the fast second level (MAD 3.18 vs DLPNO, n = 20).

**Agreed by both reviews**
- Operator idea "structure -> net -> force-field parameters -> classical potential": carries only statically (parameters once per molecule or topology, no cost per step); a net per MD step is an ML potential with a detour
  (1.09 ms vs 0.16 ms, 58 atoms, CPU, DELTA_ML_GPU). Under the design rule a learned descriptor qualifies only if it is first-shell and low-dimensional (own CN, own charge, bond-order sum,
  at most about 6 numbers per element); graph nets, ACSF + KRR with 1000-4000 centres and EVB parameters per reaction do not.
- Charge: the main error is the energy of the charge state, not the charge distribution (proton-affinity error 58.8 vs neutral 10.8 kcal/mol, n = 18); a learned charge model (Q3) would hit the wrong problem. Wanted: an atomic
  function E_Z(q_i) per element (a_Z q + b_Z q^2 or f_Z(q_i)) instead of the fragment offset, gated by a second anion per element.
- Reactivity: split the goal. Force field = smooth surface plus reaction energies (MAD <= 15); quantitative barriers from ONIOM(gfn2:gfnff) (region 20-60 atoms, cost estimate about 2x instead of 130-380x, not measured, no ONIOM code in curcuma) or regional Delta-ML, not from further force-field stages.
- Sampling: GFN-FF fails as ranking, seed and optimisation surface (0 of 368 within 20 kJ/mol after gfn2 re-optimisation; spearman rho +0.20/+0.18; one molecule WEKLQ); as MD surface nothing is resolved except the tautomer rate (38 vs 2-10 of 100).
  The scatter between identical runs is 15 kJ/mol, nearly every comparison is 1 against 1, the measurement base is one molecule. Fixed per-molecule parameters (QMDFF@GFN2 rho 0.12 vs 0.29, n = 139; term reweighting 0.39 cross-validated, n = 25; HB saturation no gain, n = 550) are weak.
- Weakly supported statements to keep out of conclusions: hold-out effectively 6-8 group values, one geometry per TS (0.05 A shifts a barrier by 24-96 kcal/mol), "CSR halves" is gap-filling by two entries, "EVB satisfies the TS criterion" holds for methyl SN2 with 7 elements and the I metric is blind for the reactant error; the cost split MD 6.8 % vs gfn2 re-optimisation 60.9 % is n = 1.

**Open between the reviews:** (1) sampling bottleneck: exploration surface (A, withdrawn as over-stated) or selection plus statistics (B): not resolved, the deciding measurement (hybrid vs gfn2/gfn2 at equal budget, at least 3 seeds, after the restraint fix) is missing;
(2) fixed per-molecule parameters (A keeps the test E1 as low priority, B calls it pre-decided negative); (3) A does not follow "several short runs" as a working mode (n = 4 vs 1, chain counting speaks against it).

| Step | What | Gate (a measurement) | Compute | Effort / agent |
|---|---|---|---|---|
| F0.1 | **Done Dec 7:** Marcus-additivity null test for the EVB TS number | refuted: Marcus linear with DLPNO reaction energies I MAD 4.3 (n = 14) / 4.2 (n = 4 iodine) beats the EVB (9.5-11.5 / 10.8); the earlier 'null 24.8' was no additivity test; with curcuma reaction energies forward MAD 23.2 vs EVB 27.6 | none (existing tables) | 0.5 d, Sonnet |
| F0.2 | Evaluate the 7 proton-transfer scans (`q0_summary.json`, key A2: Hirshfeld, dipoles) with b2, b2 + CSR T3, SQE | first RWP4 data, charge-state error per system | light (curcuma single points) | 1 d, Sonnet |
| F0.3 | **Done Dec 7:** sieve replication and funnel metric on WEKLQ (5 repetitions, n = 303-363, one molecule) | the sieve value 8-9 of 10 at 20-30 % holds in 2 of 5 repetitions only (counts at 20 %: 8, 8, 6, 7, 3); GFN-FF energy vs gfn2-optimised energy Spearman 0.05 (single point, mean), GFN-FF-optimised 0.49 (0.41-0.59), gfn2 single point 0.22; the review values 0.2 and 0.40 are not reproduced; no Delta-ML pools exist | existing files | 1 d, Sonnet |
| F1.1 | Resume the reactant-error decomposition (reaction = proton exchange P + neutral metathesis N; hydride DLPNO jobs of priority 7 done) | which model quantity carries R, per element | light | 1 d, Opus |
| F1.2 | **Done Dec 7:** second anion per element (24 DLPNO jobs) | refuted: spread of the PA error between anions of one element > 15 kcal/mol for C 79.4, N 76.6, O 43.0, P 29.8 (b2; n = 5 elements, 7 second-anion pairs), S 15.0 (n = 1); CSR does not reduce it | 10 min ORCA at 8 cores | 1 d, Sonnet |
| F1.3 | E_Z(q) prototype, opt-in (needs the adjoint EEQ solve for exact forces) | hold-out reaction error < 40 (b2 + CSR T3) without leave-one-element-out loss; FD gate of the full surface | light | **Stopped Dec 7:** element constant refuted (F1.2) and F1.2b refuted too: a global slope in the anion atom's Phase-2 charge (or q, q^2, CN) leaves spreads of 37-43 kcal/mol (C, N, S) and LOO MAD 25.8 (n = 12; criterion <= 15 / <= 20). **F1.5 (Dec 9) refuted under the clarified rule:** element c0 + a q + b q^2 (also per hybridisation, + pair constant, + CN) on 64 species: best LOO MAD 71.0 vs element constant 21.5-33.7, q permutation p = 0.13-0.68 (n = 23-31 per role); F1.3 stays stopped |
| F1.10 | **Done Dec 10 (stages A, A'):** ESP-charge hypothesis of F1.9 on existing data (Fable review ESP, section 5) plus term split of the model PA | pre-set: A1 dq beyond n_heavy passes (LOO 21.0 vs 25.7, p 0.0017, n = 31; not robust without carbanions/delocalised anions), A2 dipole 1.09, A3 ESP RRMS 1.08, A4 molecular hardness 0.89 fail -> ESP single-charge artefact, no stage C, stage B not indicated; A': PA spread in Coulomb (66-104 per anion element), then bond term (26-71) | 109 curcuma single points | 1 d, Opus |
| F1.11 | **Done Dec 11 (B1 only):** SQE bond hardness as damping of the anion charge spread (Fable review ESP, alternative 2), uniform kappa 0.05-0.8 Eh, b2 and b2 + CSR | pre-set (anions: M0 <= 0.85 x base, sd ratio <= 1.3, N series <= 40): 0 of 10 pass, best of 5 M0 29.1 vs 28.5, sd ratio 1.80 -> 2.18 with kappa -> **SQE line in the anion refuted**; cations improve post hoc (M0 17.3 at 0.2, n = 29, not counted); B2/B3 not run | 1526 curcuma single points | 0.5 d, Opus |
| F1.12 | **Done Dec 11 (C1 only):** EEQ refit (Fable review ESP, rank 5): sensitivity of the 64 PA errors and 10 sentinel sets (406 reactions) to 40 element EEQ parameters | pre-set gate (>= 2 directions with PA change >= 20 and ratio >= 3 to the weighted sentinel change): 0; best non-blind ratio 0.75, chi_H/C/N spread the PA (27/27/13 at +10 %) but move the sentinels as much (37/16/9) -> refit under sparing not possible, C2/C3 not run; override defect for chi/gam/cnf in the Phase-2 energy found | 64557 curcuma single points | 0.5 d, Opus |
| F1.13 | **Done Dec 11 (offline):** EEQ-BC (Fable review ESP, item 2) as replacement of the EEQ part of the PA, numpy port of multicharge 0.6.0 (validated to 4e-16 against library tests and a reference build, n = 109) | pre-set (anions: M0 <= 0.85 x base, sd ratio <= 1.3, permutation p < 0.025): anion M0 28.5 -> 142.9, sd ratio 1.80 -> 6.62, cations 24.6 -> 187.4; slope b +0.07 / -0.06 (expected 1) -> **EEQ-BC refuted for the PA error**; q_bc overshoots the N/O series more than q2 (ratio to Hirshfeld 1.55 vs 1.27) | 0 curcuma runs | 0.5 d, Opus |
| F1.14 | **Done Dec 11 (offline):** induced atomic dipoles (Fable review ESP, item 4), Thole a = 0.39, D4 free-atom alpha, q2 or MK6 charges, no fit | pre-set (anions: M0 <= 0.85 x base, sd ratio <= 1.3, p < 0.0125): 0 of 4; right sign but dE_pol span 7-37 vs error span 23-149 per element (4-15x too small), best M0 27.6 vs 28.5 (n = 31) -> **atomic dipoles refuted for the PA error in this form**; coupled EEQ+dipole model not tested | Python only (F1.10 single points) | 0.2 d, Opus |
| F1.15 | **Step 1 done Dec 12 (offline); step 2 (hold-out) done Dec 12: n_heavy carries, S1 passes 1-3 (ratio 0.42, slope +34.7 positive, rho 0.84, n = 14; confounded with delocalisation, no closure, MAD 58 kJ/mol), [result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f115-hold-out-result-dec-12-2026):** empirical substituent term (c_Z + slope on n_heavy, global or per element) with/without the F1.14 dipole term (operator) | pre-set (anions: LOO-MAD <= 0.85 x M0, sd ratio <= 1.4, p < 0.0125, slope sign): 0 of 4; S1 25.7 (0.90, p 0.0088), best of 4 S2 24.5 (0.86, p 0.019), dipoles add nothing (p 0.36/0.53), sd ratio >= 1.44 -> **n_heavy carries a small real signal, no closure**; hold-out of 14 new anions, pre-registered ([PREREG](REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md)), power of the 0.85 criterion 0.29 (S1) | 28 curcuma single points + 28 xtb opt (model side of step 2); step 2 needs 28 r2SCAN-3c Opt+Freq + 28 DLPNO | 0.3 d, Opus |
| F1.16 | **Done Dec 12 (offline, one base pass):** neighbour-effect directions of the [design note](REV_GFNFF_NEIGHBOUR_EFFECT_DESIGN_2026-12-12.md): D3' (per-element scale of the existing dgam/alpeeq ff factors, 14 columns), D1 (inductive chi shift a), D2 (neighbour hardness b); Hellmann-Feynman Jacobian of the 64 PA errors and 406 sentinel reactions | pre-set gate (ratio >= 3, PA change >= 20, N series shrink >= 40 inside the abort limits): 0 of 32 directions; best ratio 0.222 (D3', dPA 0.25), D3'-dgam 0.157, D1 0.007, D2 0.001 -> **D1/D2/D3' do not help under sparing, no T2 code**; removing the N dgam shrinks the N series by 33 (re-solved, not compensated) | 797 curcuma single points (frozen a8c2bedf) | 0.4 d, Opus |
| F1.17 | **Done Dec 13 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f117-hold-out-2-result-dec-13-2026), [PREREG](REV_GFNFF_F117_HOLDOUT2_PREREG_2026-12-13.md)):** second hold-out for n_heavy without the delocalisation confound, 20 O/N/S/P anions (n = 20, 7 with n_heavy 2): A carries (ratio 0.779, s_h +28.7, rho 0.795), **B fails** (s_w +13.65, p = 0.097), **fluoro pattern** (4 of 4 residuals +36 to +57 kcal/mol), no silyl pattern; reading table: constants per element only, no slope, no fluoro term | A: ratio <= 0.85, s_h > 0, rho >= 0.5; B: within-element N/P slope, exact permutation p < 0.05 | 84 ORCA jobs (P12, 3.3 h on 8 cores) | done, 0.3 d, Opus |
| F1.18 | **Done Dec 13 (offline, [design note](REV_GFNFF_VALENCE_EQUALISATION_DESIGN_2026-12-13.md)):** operator idea valence equalisation (Brown bond-valence balance, k_ij ~ b_ij, nonlocal substituent effect); carrier-bond gain A- vs HA from r2SCAN-3c Mayer (x_dft) and from a uniform penalty-form equalisation (x_brown) | pre-set (anions, n = 31 LOO: ratio <= 0.85, p < 0.025, beta < 0): x_dft 1.000 / 0.165 / +48, x_brown 0.867 / 0.0056 / +404 -> 0 of 2; error rises where bonds gain order, so a physically signed term enlarges it; hard Lagrange form singular on bipartite graphs -> **no opt-in build**; next: per-bond split of dT_Bond | none (existing ORCA logs, f110 term table) | 0.5 d, Opus |
| F1.19 | **Done Dec 13 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f119-bond-term-by-force-constant-factor-dec-13-2026)):** per-bond split of the model bond term of the anion PA (k_b and its factors, r0, alpha, geometry; first order from HA, cross term reported) from 109 new single points (frozen binary, dump_params, BOND_FACTORS, WELLDUMP) | pre-set (n = 31): r(x, n_heavy) >= 0.6 AND LOO ratio <= 0.85 AND p < 0.0125: 0 of 4; k_b part ratio 0.722, p 0.0001 but r_nh +0.08 (slope +3.5 vs +29); carrier: bstrength rises at 24 of 35 sites (neighbour-count hybridisation sp3 -> sp2 after deprotonation, GM:11910, 11962) -> bond term carries an n_heavy-independent part; candidate (sketch, not run): site hybridisation of a lone-pair anion as for nb + 1, gate as F1.12/F1.16 | 109 curcuma -sp, seconds | 0.5 d, Opus |
| F1.20 | **Done Dec 14 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f120-anionic-site-hybridisation-as-the-protonated-valence-state-dec-14-2026)):** opt-in `-gfnff.rev_anion_hyb_protonated` (default false = bitwise, 975 structures): anionic lone-pair site (net charge < 0, one neighbour below normal valence, saturated neighbours; topology only) gets hyb sp3 as its protonated valence state | pre-set (anions n = 35/31: LOO <= 0.85 M0, sd ratio <= 1.4, N and O series shrink; hold-outs 1/2 same; sentinels <= +1.0; cations bitwise): **(A) fails** (LOO 29.86 vs 28.46, sd 2.02, N series 121 -> 84 but O 48 -> 84), **(B) fails** (hold-out 1 ratio 0.868, hold-out 2 ratio 0.711 but sd 2.86), (C), (D) pass (BH76 -1.27); OH-/SH- start from sp (CO rule) and overshoot -> stays opt-in, no standard candidate | 5006 + 136 curcuma -sp, 20 fs react MD | 0.5 d, Opus |
| F1.21 | **Done Dec 14 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f121-scorecard-and-coupling-map-dec-14-2026), [coupling map](REV_GFNFF_COUPLING_MAP_2026-12-14.md)):** `scripts/revgfnff_scorecard.py` judges a variant on PA + hold-outs, 10 sentinels, carried PT scans, react NVE (opt.), sugar, bitwise neutrals, time at once | tests: base vs base all '='; F1.20 numbers reproduced; Q9 F0 reproduced (-2.54 vs -6.33); new: the F1.20 rule changes the carried PT scans of the 3 anionic systems (cations bitwise) | 2 x 1388 -sp + 28 scans + 12 NVE runs | done, 0.3 d, Opus |
| F1.22 | **Done Dec 14 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f122-anionic-site-hybridisation-by-fragment-charge-dec-14-2026)):** F1.20 gate fixed: fragment (EEQ group) charge instead of net charge, exactly -Q candidates per group or none | off and charge >= 0 bitwise (975), lone anions = F1.20 (130/131 anions equal, hoch3fts follows the variants), ion pair = lone anion +0.12 kcal/mol at 12 A only with charge groups (reference keeps q-0 pairs neutral); scorecard = F1.20; OH-/water NVE drift +1.04 vs -0.21 (n = 3) | 2 x 975 -sp, 14 pair cases, 16 MD runs | done, 0.3 d, Opus |
| F1.23 | **Done Dec 15 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f123-v1-narrower-anionic-site-hybridisation-dec-15-2026), [PREREG](REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md)):** V1 of the coupling map: `rev_anion_hyb_elements` (N,P = V1a) and `rev_anion_hyb_co_fix` (OH-/SH- one step, V1b); hold-out 3 (30 new anions) pre-registered, no ORCA | defaults and F1.22 bitwise (975), non-anions bitwise; seen data: V1a LOO 27.01 (0.949), V1b 28.56 (1.004); hold-out 3 as specified not decidable (P(sd <= 1.4) about 0.02, ratio 0.76 unreachable): operator decision on the criteria before ORCA | 3 x 975 -sp, 3 scorecards, 60 xtb opt + 300 -sp | done, 0.4 d, Opus |
| F1.24 | **Done Dec 15 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f124-hold-out-3-result-dec-15-2026)):** hold-out 3, version B of the PREREG: V1a (`rev_anion_hyb_elements N,P`) vs off on 20 N/P anions, ORCA r2SCAN-3c + DLPNO | B1 ratio 0.702 [0.544, 0.930], B2 sd 3.29 <= 4.80, B3 rho 0.811, B4 N 0.635 / P 0.898: **V1a carries** (n = 20); N n_heavy 2 (n = 6) carries the gain (0.852 without, n = 14); O/S not run; opt-in, default open | 80 ORCA jobs + 1 re-opt (49.8 core-h), 6.3 h wall | done, Sonnet |
| F1.25 | **Done Dec 16 ([result](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md#f125-v1a-in-react-and-opt-in-bundles-dec-16-2026)):** V1a in react (NH2-/CH3NH- in water, NH3 + OH- path) and opt-in bundles C0-C5 on the scorecard | react: 0 collapses, drift worse by 1.28/1.25 (> 1.0, n = 3), variant-rebuild jumps up to 19 kcal/mol -> V1a not react-suitable; path dE steps <= 2.5 except the relay (14.3); C0/C1 pass the scorecard rules, C2-C5 fail; no react preset | 27 MD runs + 10 scorecards, about 2 h wall on 6 cores | done, Opus |
| Q10 | **Done Dec 16 ([result](REV_GFNFF_Q10_UNDO_IN_PLACE_2026-12-16.md)):** opt-in `react_corner_consistent` (no fading copy of a `well_blend` pair in later corners, HB/XB lists of stored corners refreshed): undo jump <= 5e-6 kcal/mol; NVE -2.30 alone, -1.40 with Q9's switch (n = 6); acceptance missed (A3 x6.3, A4): the Cl- shell of cl_w30 storms without the copies | A1-A7 pre-registered | 6 cores, about 6 h | Opus |
| Q11 | **Done Dec 17 ([result](REV_GFNFF_Q11_ANION_H_WINDOW_2026-12-17.md)):** anion-H contact windows: entry 1.611x, release 1.739x (Q10 said 1.89x), the halide H-bond lies inside; opt-in `react_hbond_window_scale` 0.78 (H-halogen only) removes the Cl-H storm under `react_corner_consistent`; acceptance missed (A1 -3.48, A3 0.59, A4 1 collapse via Cl-O, fh2o PT step +3.26); prerequisite for the hybridisation blend (A) not met | A1, A3, A4, PT, bitwise pre-registered | 6 cores, about 2 h | Opus |
| Q12 | **Done Dec 18 ([result](REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md)):** opt-in `react_contact_window_pair`, one factor per element pair (H-F/Cl/Br/I, Cl/Br/I-O) from reference geometries; Cl-H H-bond entries 336 -> 0, Cl-O formations 60 -> 22 / 6 / 1 (NVT 2000 K, 3 runs; W / W+cc / W+cc+ue), cc+ue NVE -1.13; acceptance missed (A1 [W+cc] -3.51, A3 0.60-0.73, fh2o PT step 24.16 -> 27.42: F...H minimum 1.32 A = entry); (A) not yet, operator decision on F-H and A3 | A1-A8 pre-registered | 6 cores, about 3 h | Opus |
| Q12b | **Done Dec 19 ([result](REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md#q12b-f-h-skip-dec-19-2026)):** opt-in `react_contact_window_pair_skip` (operator decision: F-H out of the pair window); fh2o PT fwd 27.42 -> 24.16, NVE [WS+cc+ue] -1.13, NVT 0 collapse, Cl-O 0/1/0, A3' 0.95 (post hoc), 562 bitwise; missed: clh2o PT fwd 11.63 -> 11.79 (B1, scorecard PT fwd R); F- + 25 H2O: plain-window F-H entries return (n = 3); no preset candidate | B1-B6 pre-registered, A3' post hoc | 6 cores, about 2 h | Opus |
| Q13 | **Done Dec 19 ([result](REV_GFNFF_Q13_ANION_HYB_BLEND_2026-12-19.md)):** V1a in react on the Q12b base: F1.25 cause (whole-step hyb switch) refuted by event attribution and single points; blend not built, opt-in `react_frag_variant_jump_current` (idle-variant dE_jump = n/a, reporting only); C1, C3-C6 met, C2 failed (CH3NH- 48 plan changes vs 0); CH3NH- C-N dissociation in 2 of 6 NVT runs (ensemble hard split of a stretched heavy-atom bond, +187 kcal/mol); V1a not react-suitable, no preset candidate | C1-C8 pre-registered | 6 cores, about 4 h | Opus |
| F2.1 | **Moved out (operator, Dec 9, 2026):** ONIOM(gfn2:gfnff) is a separate project, recorded in the vault note `curcuma ONIOM gfn2-gfnff`; revgfnff continues without it | - | - | - |
| F2.2 | Hybrid vs gfn2/gfn2 at equal budget, >= 3 seeds, after both fixes | the hybrid loses (supports "exploration surface") or holds (supports "selection") | heavy (about 300 thread-h per gfn2 run; B estimates 4000 core-h in total) | operator release required |
| F2.3 | Delta-ML as optimisation surface on existing WEKLQ pools (no training on the pool) | the three metrics of F0.3; precondition: on three other molecules the Delta-ML pre-optimisation was not closer to gfn2 than GFN-FF (only M2 better) | moderate | M, Opus |
| F2.4 | Second and third molecule with full gfn2 re-calculation for surface metrics | surface metrics reproduce on a second molecule | about 30 CPU-h per 2000 structures | operator release required |
| F2.5 | Fixed per-atom parameters over many basins as upper bound (E1/W1) | forces < 1.2-1.3x better on held-out blocks: refuted | none (existing gfn2 labels) | 1-3 d, low priority |

**Status Dec 8, 2026 (what the new measurements changed):** F0.1 refuted the EVB TS claim (Marcus linear I MAD 4.3 vs EVB 9.5-11.5, n = 14); F1.2 and F1.2b refuted an element-constant and a q_i-function charge-state offset under the design rule (leave-one-anion-out MAD 25.8 at best, n = 12); F0.3 showed the force-field sieve holds in 2 of 5 repetitions (one molecule) and that GFN-FF-optimised energies order gfn2-optimised ones better (Spearman 0.49) than the gfn2 single point (0.22); Q5-A (proton window) and Q6 showed that the F0.2 proton-transfer steps are largely an artefact of independent single-point scans (largest step with the topology carried 5-28 instead of 9-83 kcal/mol, slopes, not jumps); Q5-B (consistent ionic depth) gives N 10.8 -> 7.0 at PX13 +3.9, WCPT18 +1.8 (rule B violated, opt-in only); Q7 found no proton-return energy pump but an NVE energy loss of -6.3 kcal/mol/ps (n = 6) at undone X-H contact formations. Open next: replay of that loss with `react_check_every 1` and without the ensemble (small), ONIOM design (F2.1), F2.2/F2.4 only on release. Single-point scans of react systems must use `-batch_reuse_topology` (carried topology) for reference comparisons.

**Order:** F0.1 - F0.3 (no or negligible load) -> F1.1, F1.2 (small ORCA) -> F1.3 only if F1.2 passes -> F2.1 and F2.3 in parallel -> F2.2 and F2.4 only after the operator releases the compute.
**Still open from before:** RWP1 (radicals), RWP8 (react robustness, NVE `cli_simplemd_18` under b2), RWP7 (scenarios), RWP4/RWP5/RWP6 (data/design decisions), rebuild of the CUDA plugin (ABI 41) before any GPU number counts, archive list (nine switches to mark INACTIVE), PR22 gradient defect, C14/sugar rule.
**Rules that apply to all steps:** one hold-out of at least 6 group values plus an unseen element; failures reported as failures; a criterion is not changed after the data without saying so in the same sentence; a fit parameter counts as a parameter.

## 3. Reference data the operator would have to provide (grouped)

| for WP | data | level |
|---|---|---|
| RWP1, RWP7 | ATcT stepwise X-H bond energies, HCO/COH/HOCO, recombination curves H + CH3, CH3 + CH3, OH + H, NH2 + H, Morse/RKR OH, NH, CH, H2, N + H2 -> NH + H | ATcT, CCSD(T), MRCI |
| RWP2 | DA / cycloaddition endpoints and barriers (ethene + butadiene, cyclobutene opening) | r2SCAN-3c or DLPNO |
| RWP3 | anionic SN2 path set (nucleophiles F-, Cl-, Br-, OH-, CN-) as hold-out | DLPNO-CCSD(T)/CBS |
| RWP4 | micro-solvated proton-transfer scans, PA/PT list (Br-, I-, alkoxides, carboxylates, thiolates, amide anions, amines, pyridinium, imidazolium, guanidinium, Zundel/Eigen) | DLPNO |
| RWP5 | Pt_n/Fe_n binding and dissociation energies (H, H2, O, OH, N, NH_x, N2) | PBE0/DLPNO cluster |
| RWP6 | singlet/triplet pairs (O2, CH2, NH, OH recombination), radical set with spin states | CCSD(T) |

## 4. Not covered here

Static accuracy outside reactivity (sugar ranking, IL16, ATM three-body dispersion G3, atom-order independence G4): see the
roadmap goals and [REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md](REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md).
