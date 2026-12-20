# Inventory of known improvement points of plain gfnff and their consequence for revgfnff (Dec 19, 2026)

AI-generated evaluation (Sonnet agent), machine-checked where stated, no human review. No source change, no commit, no ORCA.
Operator principle (Dec 19, 2026): what is found in plain gfnff and should be adjusted must also be done in revgfnff. Port fidelity
stays the default of plain gfnff; every deviation is an opt-in switch, switched on in revgfnff by the preset (b2).
Units: kcal/mol (kJ/mol = x 4.184); 1 Eh = 627.51 kcal/mol. Every number carries its n. "Not checked" is stated per row or in section 6.

## 0. Answer in short

- 30 open points: 14 in category A (shared code, a gfnff fix reaches revgfnff), 11 in B (revgfnff-own or needs a method change that only
  revgfnff does), 5 in C (pure reference questions, pprcht or xtb). Table in section 2, ranking in section 3.
- 13 further points are closed in plain gfnff already (section 4); they are listed so nobody reopens them.
- Q37 open cause answered (new, section 5): the 243 of 2462 structures where plain gfnff differs from the old `_run/energies.json` cache are
  the two deliberate default changes (`frag_charge_model ensemble`, Sep 24, 2026; `inversion_sort_xtb true`, Nov 24, 2026). Evidence: all 29 of the
  29 structures that differ by more than 1e-3 Eh return the cache value to <= 2.1e-6 Eh with the two switches set back. The remaining
  214 structures (1e-6 to 1e-3 Eh) were not run.
- The preset (b2) sets, from the shared PARAM list, only `inversion_role_rule orbit` and `cn_zero_guard true` (plus rev-only switches). It does
  NOT set `dgam_pi_membership`, `hb_update_force_every`, `hb_min_pair_energy_eh`, `reuse_topology_check`, `frag_charge_s_max`, `ion_q2_k`
  (grep of `method_factory.cpp` lines 566-690, 0 hits for these names).

## 1. Method

- Read: `docs/REV_GFNFF_TODO.md` (all entries #1-#43 headings, #1-#13, #19-#22, #24-#26 body), `docs/KNOWN_ISSUES_ARCHIVE.md` (Open items,
  switch table, #33, #34, #42, #43), `docs/GFNFF_ORDER_DEPENDENCE.md`, `docs/GFNFF_INVERSION_ROLE_RULE.md`, `docs/REV_GFNFF_RULES_OVERVIEW.md`
  (sections 2.1, 3, 5.1), `TODO.md` (section 1 gfnff items), `CLAUDE.md` Open Items and Validation traps, Q22, Q29, Q31, Q36, Q37, Q38, Q39 (full or
  head), Q15/Q16/Q41/Q42 (grep for plain gfnff), the Fable reviews (grep and `..._ENERGETICS_2026-12-19.md` summary, `..._POTENTIAL_B` row 57), the
  vault open questions (IL16, Ladungsplatzierung, Kooperativitaet, Inversionsreihenfolge, Umnummerierung, Topologiespruenge, C6-Ecken, HB-Grenze).
  Not read in full: `docs/GFNFF_STATUS.md` (grep only, mostly dated status), Q1-Q12, Q17-Q21, Q23-Q28, Q30, Q32-Q35, Q40, Q43 (headlines only),
  the vault lab journal `Labor/curcuma rev-gfnff.md` (not opened).
- Switch checks (grep, `src/core/energy_calculators/ff_methods/gfnff.h` PARAM lines, `src/core/energy_calculators/method_factory.cpp`
  preset block 566-690): `inversion_role_rule` (h:684, default `reference`; preset sets `orbit`), `inversion_sort_xtb` (h:687, true), `dgam_pi_membership`
  (h:688, false), `cn_zero_guard` (h:676, false; preset true at factory:604), `frag_charge_model` (h:365, `ensemble`), `frag_charge_s_max` (h:366, 1.0),
  `frag_charge_autodetect` (h:410, false), `charge_groups` (h:411), `hb_update_force_every` (h:606, 10), `hb_min_pair_energy_eh` (h:642, 1e-9), `hb_coop_term`
  (h:613, `auto`), `hb_qassist` (h:627, `auto`), `ion_q2_k` (h:623, 0.0), `dispersion_atm` (h:680, false), `dispersion_c6_update` (h:651, true),
  `amideh_acidity_order_bug` (h:678, false), `storsion_reference_loop_bug` (h:674, false), `nh_linear_fix` (h:673, true), `hh_repulsion_bpair` (h:677, true),
  `eta_bond_promotion` / `tmtm_mchar_attenuation` (h:690/691, true), `rev_share_metal_pairs` (h:536, false), `eeq_phase2_reg` (h:609, false; preset true only with react).
  Not checked: the code that resolves `auto` to on for `hb_coop_term`/`hb_qassist` under revgfnff (only the PARAM help text and the read sites
  `gfnff_method.cpp:7164`, `:7202` were seen); no `reuse_topology_check` PARAM line was located by grep (the name appears in TODO.md and the archive only).
- Binary runs (copy of `test_cases/revgfnff_q37/curcuma_b2`, md5 477e49a0 verified, 2 threads, `-sp`, fresh directory per run, scratch
  `.../scratchpad/q37w`): caffeine gfnff (n = 1, -4.67273706 Eh) with `inversion_role_rule orbit` and with `dgam_pi_membership true`: both switches are
  accepted and give the same energy to 8 digits in the original order (n = 1 each, consistent with the order-scan documents: the effect appears only after
  renumbering or at ties). 29 structures against the cache (section 5), 87 single points.

## 2. Table of open points

Columns: code = common code (C) or revgfnff-own copy (R); deviation = is a deviation from pprcht/reference needed (default off in gfnff);
switch = exists / in preset b2; effort S/M/L; risk = for `scripts/revgfnff_scorecard.py` (axes a PA, b sentinel, c pt, d md, e sugar, f bitwise, g time).

### Category A: shared code, a gfnff fix reaches revgfnff

| Nr | Point | Evidence | Code | Deviation needed | Switch exists / in b2 | Effort | Expected benefit | Scorecard risk |
|---|---|---|---|---|---|---|---|---|
| A1 | Coulomb TERM 1b chain rule at CN = 0 gives a spurious force on an isolated ion (#43) | spike 18.8 Eh/A at F- ... H 2.2497 A in react MD (n = 1); FD residual 3.86e-3 -> 1.9e-6 Eh/A (n = 1); 2971/2972 gradients md5-identical, energies identical (n = 2972) | C | yes: plain default is off (reference formula); on automatically only with a fragment-charge override | `cn_zero_guard` exists / b2 yes (`method_factory.cpp:604`) | S (flip default) | gradient-only, removes 18.8 Eh/A spikes (n = 1); NVE Etot max-min 3.1e-3 -> 2.6e-5 Eh (n = 1) | none for rev (already on); for gfnff: axis f unchanged on neutral structures (1/2972 differs) |
| A2 | Inversion roles at distance ties: kink, gradient belongs to one branch (#42, Q36) | ammonia.ideal-c3v translate gradient 1.9e-4 Eh/A (n = 1); allyl 2.42e-5 and formic 3.66e-8 Eh/A over 7 rotations each (n = 7 per structure); central FD residual 1.27e-5 independent of h (n = 5 steps) | C | yes (changes 57 GMTKN55 structures by > 0.1 kcal/mol, max 16.7; S30L-CI 18, max 0.45) | `inversion_role_rule orbit` exists / b2 yes | S (flip plain default) | removes 3 `known_deviations`; accuracy neutral: MAD 38.00 vs 38.04 kcal/mol (n = 25 reactions) | none for rev (already orbit); plain: tests `cli_gfnff_01`, `gfnff_val_*` references move |
| A3 | Neutral Coulomb order dependence: nitrogen dgam tests the compact index list `piadr(i)` (#12, #34) | 492 of 2557 structures spread, max 1.3 kcal/mol (n = 4 orders); after switch 0 (n = 2557); r2SCAN-3c verdict none measurable (n = 9) | C | yes (both references have the cutoff) | `dgam_pi_membership` exists / b2 no (0 hits in factory) | S (preset line) | order invariance of neutral Coulomb; accuracy unbelegt | axis f: energies of N-containing structures change in the original order if the cutoff matters (caffeine original order identical to 8 digits, n = 1); not measured on the 562 Q5 structures |
| A4 | Charged multi-fragment charge placement and its remaining order spread (#13, #31, G4) | 35 structures still spread after both switches, max 435 kcal/mol (DIPCS10/ch2o_2+, n = 4 orders); `frag_charge_model` ensemble vs reference differs by up to 131.6 kcal/mol in a single point (WATER27/H3OpH2O62d, n = 1); group D (n = 42): ensemble = reference when the ion is first, 18/42 closer and 4/42 worse when last | C | already deviating (ensemble default in both); the remaining spread is unfixed | `frag_charge_model`, `_autodetect`, `charge_groups` exist / ensemble in both, rev adds `rev_frag_soft_charge` (b2 yes) | L | unbelegt (physics open, vault "Ladungsplatzierung", n = 42 gives no energy gain for ion first) | high: axis b (CHB6, IL16, PA26, PArel, AHB21), a, f |
| A5 | Bond-term order spreads not traced (MB16-43/23, WATER27/OHmH2O) and first-call EEQ of IL16 230/231 | 19.6 kcal/mol (neutral n = 2) and 64.3 (charged n = 5) after switches; IL16 230/231 one pair | C | unknown (cause open) | none | M (trace with `gfnff_order_scan.py`, 3 structures) | unbelegt | unknown |
| A6 | HB/XB candidate lists make the PES discontinuous at liquid density (#21) | NVE drift -6.9e-4 Eh/ps (n = 6 runs, 432 H2O) with default rebuild every 10 calls and `hb_min_pair_energy_eh 1e-9`, against -2.6e-5 Eh/ps (n = 4) with `-hb_update_force_every 1 -hb_min_pair_energy_eh 0`; density change +0.16 % (1.3 sigma) | C | yes (reference rebuilds by a broken displacement trigger) | `hb_update_force_every`, `hb_min_pair_energy_eh` exist / b2 no | S (preset line); cost per step unquantified | factor 25 in NVE drift (n = 6 vs 4); energies of single points unchanged | axis d (md) and g (time) only; axes a, b, f unaffected (single points) |
| A7 | `shouldUpdateHBXB()` RMSD trigger lacks the factor sqrt(natoms) (ported) | 13.6 A mean displacement needed at 7320 atoms (calculation, n = 1) | C | yes (differs from reference) | partly mitigated by `hb_update_force_every 10`; no switch for the formula / b2 no | S | covered by A6 if A6 is taken; unbelegt alone | none expected |
| A8 | `topology_mode auto` does not rebuild interaction lists with the default `reuse_topology_check false` | Na+(H2O)6 NVE: 15.3 kcal/mol too high against a fresh single point at t = 0.1965 ps (n = 1 trajectory) | C | yes | `reuse_topology_check` named in TODO.md; PARAM line not located by grep / b2 no | S-M | removes a 15.3 kcal/mol jump class (n = 1) | axis d only |
| A9 | Bond flicker at the fragment threshold: energy steps up to 70 kcal/mol without a fragment-count change | Na+(H2O)6 GFN2 trajectory 601 frames: 29/40 change pairs and 4/38 controls jump > 1 kcal/mol; `frag_charge_s_max 1.1` reduces to 5/40 (n = 1 trajectory) | C | yes (continuous window is a deviation) | `frag_charge_s_max` exists / b2 no; rev uses `rev_frag_soft_charge` instead | M | 29/40 -> 5/40 jump pairs (n = 1) | axes b, c, d |
| A10 | `-gfnff.param_json` override does not reach two table readers (`generateInversionsNative` repz, `computeMetallicCharacter` en_gfnff) | code reading (TODO.md section 1), not measured | C | no (defect) | none | S | unbelegt | none |
| A11 | `cn_accuracy` 1 gives 10 Bohr, reference 12.25 Bohr; topology CN fixed at 40 Bohr | no measurable energy effect (erf terms exactly 0 beyond 10 Bohr, TODO.md) | C | no | none | S | none (help text and comment wrong) | none |
| A12 | Three-body (ATM) dispersion absent from GFN-FF (#13) | bonded-triple ATM <= 0.025 kcal/mol over MOR41+GMTKN55 (n = 2557), D4 proper has s9 = 1; no external verdict | C | yes (parameters fitted without it) | `dispersion_atm` exists (bonded triples only, off) / b2 no | L (all triples + refit) | unbelegt | axes b, e |
| A13 | HB cooperativity and charge-assisted HB (found in plain gfnff) | WATER27 21.4 -> 18.8 kcal/mol MAD with `hb_coop_term` (GMTKN55 WATER27 subset); GFN-FF has 18-25 % of the r2SCAN-3c three-body energy (n = 9 clusters); OH-...H2O first-shell pair 40 % too weak (n = 20 pairs), H3O+...OH2 30 % (n = 8); liquid density 1.007 +- 0.004 vs off 1.023 +- 0.010 (n = 3 vs 4) | C (own components, `auto`) | yes (opt-in for plain) | `hb_coop_term`, `hb_qassist` exist / b2 yes (`auto` = on for revgfnff; resolution code not read) | S (documentation: nothing to build) | already realised in rev; for plain only as opt-in | in rev already inside the scorecard |
| A14 | Water two-body defects: dimer overbound, density +2.5 to +2.8 %, donor bend 1.1-2 kcal/mol too steep at 30 deg, acceptor flap minimum 30-45 deg off | dimer -6.36 vs about -5 kcal/mol (n = 1; reference value from memory); density 1.0215-1.0247 g/cm^3 (13 runs); angular errors n = 1 per scan point | C | yes | none (`hb_scale` is diagnostic only, one factor cannot fix gas and liquid) | L | unbelegt | axes b (WATER27, S66), d |

### Category B: revgfnff-own (copy or method change that only revgfnff carries)

| Nr | Point | Evidence | Code | Deviation needed | Switch exists / in b2 | Effort | Expected benefit | Scorecard risk |
|---|---|---|---|---|---|---|---|---|
| B1 | No radical concept: under-coordinated atoms parametrised as multiple-bond atoms, BDE 18-43 kcal/mol too low | 13 rigid bond breaks (n = 1 each; 4 with OH, NH2 or CH3O residue); CH4 -> CH2 + H2 73.9 vs 136.8 kcal/mol (b2 = gfnff, n = 1 path) | R (rev well) | yes | proposal "free valence per atom" (Fable), emulation first / not built | L | unbelegt; BH76 error is partly this (13 H-transfer TS, n = 13 pairs: reaction-energy error 27.8) | axes b (BH76), c |
| B2 | MOR41 under-binding: +46.9 kcal/mol median on 36 of 41, every metal | gfnff MAD 62.6, b2 56.2 (n = 41); 31 of 41 change by < 5 | R | yes (element-pair bond depth, allowed by the design rule) | none / b2 no | L | unbelegt (weak data basis, Q39) | axis b (not MOR41, but GMTKN55 metal subsets), f |
| B3 | Stretch curves: whole-model force constant 0.68-0.70 (G1) / 0.82-0.83 (G2) of r2SCAN-3c, Gaussian core 0.51 of DLPNO curvature | n = 14: plain gfnff 0.70/0.83, b2 0.68/0.82 (Q22), core 0.51 (Q18/Q20); softness is inherited, not a revgfnff defect | R (strength well) | yes (functional form) | tail match `rev_well_tail_match_skip_h` / b2 yes (heavy-atom bonds); X-H tail not (Q38 pre-registered, 28 core hours DLPNO not run) | M-L | X-H: Q38 emulation only | axes b (AHB21 +0.33, PT +0.12/+0.19 cost seen in Q16) |
| B4 | EEQ over-rewards delocalisation (Cl2-, 2c-3e bonds) | Cl2- binding -106.3 (nfrag 1) / -6.6 (nfrag 2) vs r2SCAN-3c -41.5 (n = 1) | R | yes (method change) | SQE `rev_charge_model sqe` exists, does not solve (IL16 71.2 -> 110.8, n = 16) / b2 no | L | unbelegt | axes a, b |
| B5 | Angle term about 3x too soft at the SN2 transition state | F-C-H 80 deg: 2.13 vs 6.43 kcal/mol r2SCAN-3c (n = 1 scan) | R | yes | none | M | unbelegt | axis b (BH76, PX13) |
| B6 | Carbene angle: CH2- minimum at 130 deg (reference rule) or 145 deg (carbene), reference 100 deg | n = 1 scan, 6 angles | R | yes | none | M | unbelegt | low |
| B7 | Ionic-pair residual IL16: about 20 kcal/mol too weak even with `ionpairs` | IL16 MAD 71.24 -> 19.56 with `charge_groups ionpairs`; 19.5 kcal/mol mean gap in DLPNO-LED (n = 4) | R | yes | `ion_q2_k` exists (19.56 -> 7.13 at k 2.74, n = 16, one constant per ion pair) / b2 no | M | unbelegt (overfit risk with 16 reactions) | axis b (IL16) |
| B8 | Anion and cation proton affinities | M0 MAD 27.58 (n = 54); damping H-a refuted on hold-out 4 (R1 1.671 [1.223, 2.247], n = 38) | R | yes | `rev_anion_*` family / partly in b2 | L | unbelegt | axis a (the PA axis itself) |
| B9 | Sugar conformers: ring puckering and exo-anomeric rotamer, not H bonds | 1C4 over-stabilised by 2.9 kcal/mol (n = 61), boats 1.0 under (n = 136), exo-anomeric 4.3/2.1 (n = 13/12); gfnff within 0.2 | R and C (torsion generator shared) | yes | `rev_tors_occo_gauche` / `rev_tors_anomeric` exist, do not carry (#33) / b2 no | L | unbelegt | axis e |
| B10 | Metal ions in water: six-water alkali complexes repulsive | #35, root-caused Nov 14; `rev_share_metal_pairs false` | R | yes | exists / default false | M | unbelegt | axis b |
| B11 | Plan-change jumps in the react fragment-charge ensemble | 83-99.9 % of summed abs dE_jump in charged solution cells (Q41); Q43 hypothesis: weight drift of the proton window | R | yes | proposal V4 + Q14 blend / not built | M | unbelegt | axes c, d |

### Category C: pure reference questions (pprcht or xtb)

| Nr | Point | Evidence | Code | Deviation needed | Switch exists / in b2 | Effort | Expected benefit | Scorecard risk |
|---|---|---|---|---|---|---|---|---|
| C1 | pprcht vs xtb split on MB16-43 and what the sets cannot say | MB16-43 reaction 41: published +160.29, r2SCAN-3c +176.33, pprcht = curcuma +146.04, xtb -23.04 (n = 1); engines miss published energies by MAD 383-398 (n = 42) | C | no | none | none (arbitrated, moot) | none | none |
| C2 | AL2X6 dimerisation has the wrong sign in all three engines; `al2me6` pprcht/xtb split 26.3 kcal/mol in repulsion | published +23 to +52 vs -2 to -35 (n = 4 reactions) | C | no | none | none | none | none |
| C3 | Does pprcht or xtb show the same role swap at an exact inversion tie (Q36)? | not run (no reference binary) | C | no | none | S (instrumented pprcht exists, `PPRCHT_INVDBG`) | decides whether A2 is a reference property | none |
| C4 | `nf` halogen list: C++ lists F, Cl, Br, I, pprcht `group == 7` also At | source comparison only (ORDER_DEPENDENCE.md table) | C | no | none | S | affects At only (n = 0 test structures) | none |
| C5 | DC13/ch2n2 -1.66 kcal/mol xtb vs pprcht, ICONF/N3P3H12 5.1 split where both have the wrong sign | n = 1 each (archive, REV_GFNFF_TODO #9) | C | no | none | none | none | none |

## 3. Ranking by benefit / effort

Top of A (all S effort unless stated; benefit only where measured):
1. A1 `cn_zero_guard` as plain default: S, measured 18.8 Eh/A spike (n = 1), 3.86e-3 -> 1.9e-6 Eh/A (n = 1), 2971/2972 gradients identical (n = 2972); rev already on.
2. A6 (+A7) exact HB/XB lists: S, factor 25 in NVE drift (n = 6 vs 4); cost per step unmeasured; set in the preset first, decide after a timing run.
3. A8 `reuse_topology_check` for `topology_mode auto`: S-M, removes a 15.3 kcal/mol miss class (n = 1).
4. A3 `dgam_pi_membership` in b2 (and as plain opt-in already): S, order invariance of 492/2557 structures, no accuracy statement possible (n = 9).
5. A2 `orbit` as plain default: S, removes 3 known_deviations, accuracy neutral (n = 25); rev unchanged.
Then A9 (M, 29/40 -> 5/40), A10/A11 (S, no energy effect), A5 (M, tracing only). A4, A12, A14 are L with unbelegt benefit.
B by benefit/effort: B3 X-H tail (M, emulation prepared), B7 `ion_q2_k` (M, overfit risk), B1 free valence (L, emulation first), B2 (L, weak data).
C: C3 is the only cheap one (S) and it decides the status of A2.

Separation requested by the operator:
- (A) 14 points, a gfnff fix also improves or must be mirrored in revgfnff: A1-A14. Already mirrored by the preset: A1, A2, A13 (and A4 partly via ensemble default and soft charge). To mirror: A3, A6/A7, A8, A9, A10, A11 and any later A4/A5.
- (B) 11 points, revgfnff-own, not for gfnff: B1-B11.
- (C) 5 points, reference questions: C1-C5.

## 4. Closed in plain gfnff (do not reopen)

`nh_linear_fix` default on (formamidine: +14.0 vs reference -66.4 vs r2SCAN-3c +24.1 kcal/mol, n = 1); `storsion_reference_loop_bug` sums all entries; `amideh_acidity_order_bug`
(1.25x factor, 65-structure sample matches pprcht in every order); `fqq` logistic clamp (2460 GMTKN55 structures bit-identical, 2 NaN structures now finite);
`hh_repulsion_bpair` (al2me5 +0.0664 -> +0.0005 kcal/mol); `dispersion_atm` off (MAD vs pprcht 0.00014 -> 0.00007, n = 2557); `dispersion_c6_update` (MD vs single point
up to 1.09e-3 Eh); non-bonded repulsion list rebuild (crash at 7320 atoms); `inversion_sort_xtb` true since Nov 24, 2026 (GMTKN55 MAD -0.022, interval -0.058 .. +0.005, n = 1505;
r2SCAN-3c -1.44 +- 0.79, n = 16); pprcht `ssort` method error documented; halogen-bond gradient damping (#46); Coulomb cutoff removed (#35);
EEQ solver `calculateDgam` dead code removed (Dec 14).

## 5. Q37 open question: why does plain gfnff differ from the old cache in 243 of 2462 structures

Compared `test_cases/revgfnff_q37/energies_A.json` (gfnff, md5 477e49a0 binary, Dec 19) with `test_cases/GMTKN55-testset/_run/energies.json`
(file date Sep 9, 2026, key `<set>/<name>|cur|gfnff`), n = 2462 structures. Distribution of |difference|: > 1e-6 Eh 243, > 1e-5 93, > 1e-3 29, > 1e-2 21,
> 0.1 13 (largest 0.2097 Eh = 131.6 kcal/mol, WATER27/H3OpH2O62d).

Test: the 29 structures > 1e-3 Eh run again (3 variants each, 87 single points, charge and spin from `.CHRG`/`.UHF`):

| group | n | with `frag_charge_model reference` + `inversion_sort_xtb false` vs cache | with only one switch |
|---|---:|---|---|
| charged (BH76 anion complexes 7, PArel 1, WATER27 ions 11) | 19 | all 19: difference <= 5e-8 Eh | `inversion_sort_xtb false` alone: 0.013 to 0.21 Eh remain; `frag_charge_model reference` alone: <= 5e-8 Eh |
| neutral (BHPERI 2, C60ISO 1, ICONF 2, MB16-43 5) | 10 | all 10: <= 2.1e-6 Eh | `frag_charge_model reference` alone: 1.3e-3 to 1.6e-2 remain; `inversion_sort_xtb false` alone: <= 2.1e-6 |

Reading: the charged differences are the charge placement default (ensemble since Sep 24, 2026; cache from Sep 9), the neutral ones the inversion sort default
(Nov 24, 2026). 29 of 29 structures explained. The cache is stale against two deliberate defaults, not evidence of a defect. Not tested: the other 214 structures
(1e-6 .. 1e-3 Eh); the 150 below 1e-5 Eh are probably the CODATA-2018 constants change (#35) and were not run. Consequence: the old cache must not be used as a
reference for the current default; arm A of Q37 stands on its own (a second run of arm B reproduced all 2647 energies bit for bit).

The 19 charged structures are those with `.CHRG` +-1 (full per-structure output in the scratchpad file `q37chk.out`, not committed).

## 6. Not checked

- The code that turns `hb_coop_term auto` and `hb_qassist auto` into "on" for revgfnff (only PARAM text and read sites seen).
- Whether a `reuse_topology_check` PARAM exists in `gfnff.h` under that exact name (grep for the name in the PARAM list returned no line; the name is quoted from TODO.md and the archive).
- Scorecard effect of every proposed change: no scorecard run was made; the risk column is a reading of the axis definitions in `scripts/revgfnff_scorecard.py`
  (header only), not a measurement. A3 on the 562 Q5 structures was not run.
- The 214 remaining cache differences (section 5); GPU and ROCm consequences of any item; GFNFF_STATUS.md beyond grep; the vault lab journal; Q1-Q12, Q17-Q21,
  Q23-Q28, Q30, Q32-Q35, Q40, Q43 beyond their titles and the lines seen above.
- All reference values flagged "from memory" in REV_GFNFF_TODO #20 (water density, dimer energy) stay unsourced.
- Evidence numbers are quoted from the documents named; only those of section 5 and the switch acceptance on caffeine were produced here.

## 7. Nachtrag 2026-12-20: Befunde aus feature/hybrid-qmmm-gfnff

AI-generated evaluation (Sonnet agent), reading only: no run, no build, no source change. Source: `origin/feature/hybrid-qmmm-gfnff` (HEAD dc8ec8e3, merge base with
this branch 2c613e7f), read with `git show`: `docs/REV_GFNFF_TODO.md` entries 22, 23, 24 (entry 24 as of commit 4ae4f7d6), `docs/HYBRID_QM_FF.md`, commits 67892593 (inversion
neighbour-order flip), 4ae4f7d6 (RI-MP2 check), bb080270 (`hb_basicity_scale` example values marked provisional). Numbers are quoted from there; none was reproduced here.

How to read the evidence in this section (applies to every row):
- **Reference is native GFN2, not DLPNO or experiment.** A native RI-MP2 check on three N models (aniline, 2-aminopyridine, NH3; one GFN2-optimised geometry each, no
  counterpoise, no CCSD(T)) shows GFN2 binds amino N 1.4 to 1.9 kcal/mol weaker than MP2 (aniline GFN2 -3.4 / MP2 -4.8; 2-aminopyridine -3.9 / -5.8; NH3 -5.4 / -6.6) and is too
  attractive for water at C-H at short range (CH4...H2O at 2.2 A: -0.78 against MP2 -0.13). A GFN-FF "error against GFN2" can therefore be partly an error of GFN2.
- **n = 1 per system** (one droplet, one frame set, one geometry per dimer); the fit sets are also the judging sets except where a hold-out is named.
- **`hb_basicity_scale` values (N:0.5, Nconj:0.15) are provisional**: fitted to GFN2; Nconj was fitted on two models only (aniline, 2-aminopyridine); against MP2 the best Nconj
  is about 0.3 (aniline) to 0.5 (aminopyridine), i.e. hardly a reduction; N:0.5 is 1.3 kcal/mol too weak for NH3...H2O against MP2.
- The hybrid branch had no pprcht/gfnff or xtb binary; the only reference-code check is `xhbas(7) = 1.68`, `xhbas(8) = 0.67` in pprcht `param.f90` (shallow clone, not built),
  equal to curcuma. A port difference is excluded for that table, not for the terms that use it.
- Status here: `hb_basicity_scale`, `pair_repulsion` (+ `_region`), `hb_scale_inside/cross/outside`, `xbond`, `hbond` exist on the hybrid branch only. On `revgfnff` (HEAD abbb960a)
  `grep -c 'hb_basicity\|pair_repulsion' gfnff.h` = 0 and the `hb_scale` line is the only scale PARAM of that family (`gfnff.h:613`); the preset block of `method_factory.cpp`
  sets none of them. `hb_coop_term` and `hb_qassist` are `auto` = on for revgfnff (`gfnff.h:619`, `:633`; `hb_qassist_kcap` 18.45 preset at `method_factory.cpp:604-605`).
  The code that resolves `auto` was not read (same gap as section 6).

### New points (numbering continues from section 2)

#### Category A: shared code

| Nr | Point | Evidence | Code | Deviation needed | Switch exists / in b2 | Effort | Expected benefit | Scorecard risk |
|---|---|---|---|---|---|---|---|---|
| A15 | N acceptors over-bind a water: `hb_basicity` N 1.68 against O 0.67 (factor 2.5), and the energy follows | NH3...H2O / pyridine...H2O at the GFN2 optimum (H...N 1.88/1.89 A): GFN2 -5.4/-5.2, GFN-FF -8.4/-9.1; HB term -6.3/-6.8 against -2.7 for the water dimer (n = 2 dimers). Receptor (146 atoms) + 1 water, 3 N sites: over-binding 2.6 to 4.3 kcal/mol (n = 3 sites, n = 1 receptor). Six N...H2O dimers: rms GFN-FF minus GFN2 2.85 (factor 1) -> 0.48 (0.5) (n = 6, fit set; GFN2 -4.3 to -6.0). Receptor + 12 H2O at the FF-MD geometry: error +40.3 -> +18.3 (n = 1, not in the fit); at the GFN2-relaxed geometry +0.9 -> +16.1 (GFN-FF then too weak). Against MP2 N:0.5 is already 1.3 too weak for NH3 (n = 1). Reference GFN2 | C (`xhbas` in `gfnff_par.h:766` and the HB kernels are shared) | yes (the reference parameter equals pprcht, so it is a parametrisation property, not a port bug) | `hb_basicity_scale` exists on the hybrid branch only (CPU only), absent here / b2 no | M (port the switch; rev has a CUDA HB path, so CPU-only = counted fallback or a kernel change; refit against a better reference first, C6) | accuracy: removes about half of a 40 kcal/mol interface error in one case (n = 1); no GFN-FF reaction or MD gain measured | axis b (S66 and GMTKN55 subsets with amines), e (sugar-water not N-dominated); not measured. For rev: `hb_coop_term` weights pairs by acidity x basicity (help text of `hb_coop_strength_power`, `gfnff.h:625`), so a changed N basicity shifts the cooperativity strength too (not checked in code) |
| A16 | Conjugated three-coordinate N (aniline, aminopyridine, amide, pyrrole type) over-binds even with N:0.5 (key `Nconj`) | at the receptor three waters at conjugated amino N: GFN2 -0.6 to -1.1, GFN-FF (N:0.5) -3.5 to -6.7 kcal/mol (n = 3 waters). Fit on two models (water above the plane, GFN2 -3.4 and -3.9; factor 0.1 to 0.2, 0.15 chosen). Receptor + 12 H2O: +18.3 -> +12.8 at the MD geometry, unchanged (+16.1 to +16.5) at the relaxed one (n = 1). RI-MP2: aniline -4.8, 2-aminopyridine -5.8; FF with Nconj 0.15 gives -4.0 / -3.6, with N:0.5 -5.8 / -5.7 (n = 2). So 0.15 follows GFN2 and is probably too low (0.3 to 0.5 against MP2). Reference GFN2, then MP2 | C | yes | `hb_basicity_scale` key `Nconj` on the hybrid branch only / b2 no | M | about 5 of the remaining 18 kcal/mol at one receptor geometry (n = 1) with the GFN2-fitted value; against MP2 the gain would be smaller | not measured. Not tested: amides, pyrrole, other receptors, GPU. A rule that keys on "aniline, amide, pyrrole" is a functional-group rule; see the note below the table on the design rule |
| A17 | Short-range repulsion between Cl and H of different molecules 3 to 4 times too weak at 1.9 to 2.0 A (CHCl3 solvent against a solute) | frame of a 200-CHCl3 droplet around a 173-atom solute, eight CHCl3 moved along the contact vector: at Cl...H 1.90 to 2.03 A GFN2 +6 to +16, GFN-FF -2 to -11 kcal/mol (n = 8 contacts, one frame). Term split on three contacts: GFN2 Electronic +24 / +16 / +25, GFN-FF nonbonded repulsion +6.6 / +3.3 / +7.1; dispersion agrees (-7.3/-8.1, -9.1/-9.2, -8.7/-9.3); Coulomb < 0.3 in both (n = 3). Below 1.7 A GFN-FF is more repulsive (+70 against +35 to +45 at 1.6 A). Reference GFN2 (exchange repulsion inside "Electronic"; no MP2 check made for this contact) | C (nonbonded repulsion pair list); rev has its own repulsion blend on the host (CLAUDE.md, GPU hybrid), whether `pair_repulsion` would act there was not checked | yes | `pair_repulsion "Cl-H:56350:4.3:x"` with `pair_repulsion_region` on the hybrid branch (CPU only, plugin ABI 47), absent here / b2 no | M (the term is simple; the element-pair split of repA/repB for Cl and H is not separated, so a parameter-level fix needs that analysis; H...H left out, amplitude 4 kcal/mol) | fit: training frame rms 9.7 -> 1.4, held-out frame 9.2 -> 1.6 kcal/mol (n = 2 frames, one droplet); in a 20 ps MD the shortest Cl...H rises 1.84 -> 2.38 A and pairs below 2.48 A fall 51 -> 3 (n = 1 start) | not measured; only touches pairs with Cl...H below about 2.5 A, so likely none for gas-phase sets; axis d for halogenated solvents. The fit is valid only for Cl...H >= 1.9 A and this solute class; scope `x` and the region are system definitions (see note) |
| A18 | Per-solute H-bond over-binding in water that no single factor removes | solute-water interaction about twice GFN2 for k = 20 to 40 waters (jl22-bgal: -105 / -112 against -40 / -59 kcal/mol; of -112 the HB term is -69, Coulomb -44, dispersion -34, repulsion +43; n = 1 frame, 2 frames); water-water agrees (k = 20: -19.4 / -15.2 against -22.4 / -16.4). Least-squares `hb_scale_cross`: 0.163 (173 atoms), 0.199 (146), 0.683 (27), 0.341 (117), 0.000 with residual -12 / -3 (231); rms at factor 1: 60.1, 72.8, 9.5, 31.3, 63.3 kcal/mol (n = 5 solutes, one droplet each). Entry 24 suggests the factor is "the number of N acceptors in disguise" (stated as suspected, not tested by a change). Reference GFN2 | C | yes | `hb_scale_cross` etc. on the hybrid branch only; stop-gap, not a parametrisation / b2 no (b2 has `hb_qassist` and `hb_coop_term`, which act on ions and chains, not on this) | L (needs A15/A16 first; the remainder is many-body: receptor + 12 H2O GFN-FF -31 against GFN2 -39) | unbelegt as a parametrisation; the rev scorecard has no solute-in-water axis with GFN2-level interface energies | none for the diagnosis; a per-system factor must not enter the preset |
| A19 | CHCl3 liquid too compact; H-bond and halogen-bond term both pull Cl...Cl below 3 A | clean-start droplet (no Cl...Cl below 3.0 A, 200 CHCl3): after `-opt` 334 pairs below 3.0 A (shortest 2.63 A), after 20 ps MD 250 (2.45 A) (n = 1 start). 30-molecule cluster, Cl...Cl pairs below 3.0 A: default 25, halogen bond off 7, both terms off 0, GFN2 0 (n = 1 cluster); halogen-bond triples 11250 for 200 CHCl3 (56 per molecule). Isolated Cl...Cl pair agrees with GFN2 down to 2.6 A (252 dimer points), so a pair term is not supported. Cluster 10 to 15 % more compact than GFN2 even with both terms off. Reference GFN2 (geometry), no pprcht/xtb run | C (HB/XB kernels) | yes | `xbond`, `hbond`, `hb_scale` (global) / b2 no | M (donor/acceptor selection for C-Cl, check against the reference code first, entry 23 recommendation 3) | unbelegt; points to the XB selection, not to a parameter | axis d for halogenated liquids; no GMTKN55/MOR41 axis tests CHCl3 |
| A20 | Water clusters and sugar-water at GFN2 geometries bind 10 to 25 % too weakly (contrast to A14) | pure water n = 2 to 13: GFN-FF 20 to 25 % too weak per water (n = 13: -6.6 against -8.3 kcal/mol; n = 1 per size); sugar (27 atoms) + 1 to 12 waters: 10 to 25 % too weak; dimer scans (O...O 2.3 to 4.0 A, tilt -60 to +90 deg): within 1 kcal/mol. Reference GFN2 | C | yes | `hb_coop_term` and `hb_qassist` exist and are on in rev (A13) / b2 yes; whether they remove this in b2 was not measured here | S (measure with b2; nothing to build before) | tells whether A13 closes the cluster deficit; plain gfnff is the case as measured | none; this is a measurement request. It runs against the "dimer overbound" statement of A14 (reference there "from memory"): different references (GFN2 here), so the two are not contradictory, but they are not settled either |
| A21 | Finite-difference gate on a three-coordinate N sees the inversion neighbour-order flip as a gradient error | central differences on the amino H atoms of aniline and NH3 differ from the analytic gradient by up to 2.6e-4 Eh/A, with and without any HB factor (n = 2 molecules, one geometry each). Cause measured: the inversion term damps along its first neighbour (hub), the order is sorted from the set-up geometry; a displacement of 0.004 A flips it (0 3 2 1 -> 0 2 3 1 or 0 3 1 2) and changes the damped energy by about 2 % of 3e-5 Eh (about 4e-4 kcal/mol). The analytic gradient, reimplemented in Python, equals central differences at fixed order (3 digits or better; n = 1 reimplementation). Not a physics finding | C | no (test hygiene); the energy change is below 1e-3 kcal/mol | `inversion_role_rule orbit` exists / b2 yes | S (nothing for rev; for plain: keep the order fixed in an FD gate, or the A2 default flip) | none for energies; removes a false FD failure class on NH3-like atoms | none for rev if `orbit` removes it as constructed (mean over six assignments); not run with `orbit` here |

Note on the design rule (memory: parameters only per atom or element species, never per functional group or fragment class): `Nconj` as formulated ("three neighbours and
`pi_fragments > 0`: aniline, amide, pyrrole type") is an environment rule on an atom, and could be restated as element x valence state x charge for rev. `hb_scale_cross`,
`pair_repulsion` scope `x` and `pair_repulsion_region` are defined by system membership (region inside/outside, other fragment): they are per-system fits and are not eligible for the
revgfnff preset in any case. Only the element-pair content of `pair_repulsion` (Cl-H) and the element factor of `hb_basicity_scale` could be carried over.

#### Category B: revgfnff-own

| Nr | Point | Evidence | Code | Deviation needed | Switch exists / in b2 | Effort | Expected benefit | Scorecard risk |
|---|---|---|---|---|---|---|---|---|
| B12 | The rev cooperativity strength weighting inherits the N basicity | help text of `hb_coop_strength_power`: s = acidity x basicity x raw topology charges x case scale relative to water (`gfnff.h:625`); code path not read; no number | R (`hb_coop_term`) | unknown | `hb_coop_strength_power` exists / b2 yes (auto) | S (read the strength weighting, then one NH3...H2O and one amine-water-chain single point with b2) | decides whether A15 must be applied in plain gfnff only or in both HB terms | axis b (water clusters, WATER27); not measured |
| B13 | N basicity as a function of the N valence state (sp3 amine, aromatic N, amide/conjugated N) instead of one element value | element factor 0.5 fits six N types within 0.48 rms (acetonitrile smallest) against GFN2, but conjugated amino N is 3 to 6 times too attractive after the element factor (A16); MP2 shows GFN2 itself differs by 1.4 to 1.9 at amino N | R (rev may carry parameters per element x valence state x charge by the design rule) | yes | none / b2 no | M (needs a reference set of N acceptor dimers at DLPNO or CCSD(T), C6) | unbelegt; prerequisite for any rev change of N basicity | axes b, e; unmeasured |

#### Category C: reference questions

| Nr | Point | Evidence | Code | Deviation needed | Switch exists / in b2 | Effort | Expected benefit | Scorecard risk |
|---|---|---|---|---|---|---|---|---|
| C6 | Is `xhbas(N) = 1.68` against `xhbas(O) = 0.67` right against a reference better than GFN2? | table equals pprcht `param.f90` (shallow clone, not built; xtb not compared); GFN2 against MP2 on three N models differs by 1.4 to 1.9 kcal/mol; no DLPNO or CCSD(T) with counterpoise exists for NH3, pyridine, amine...H2O | C | no | none | S to M (a few dimers, DLPNO-CCSD(T); ORCA, operator decision) | decides A15, A16, B13 | none |
| C7 | GFN2 is not a safe reference for N...H2O and C-H...OH2 | RI-MP2 on three N models and CH4...H2O (see above, n = 4 systems, one geometry each, no counterpoise); GFN2 vs GFN-FF dispersion per water agrees within 0.2 kcal/mol | C | no | none | S (the check exists, extend with counterpoise) | all fits to GFN2 in A15 to A19 are provisional until then | none |
| C8 | pprcht/gfnff and xtb were not run for entries 22 to 24 | not installed on the hybrid machine; Cl...Cl compaction (A19) and Cl...H repulsion (A17) could be port differences | C | no | none | S (run the three single points with the instrumented pprcht that exists here, `PPRCHT_INVDBG` build; not checked whether it runs these inputs) | removes the port-bug alternative for A17, A19 | none |

### Q36 and the #42 kink: confirmation by the inversion finding

The #42 kink (Q36, `ammonia.ideal-c3v`, translation gradient 1.9e-4 Eh/A, central FD residual 1.27e-5 independent of h, n = 1 structure) was explained by roles that
change at a distance tie. The hybrid branch finds the same mechanism on a different system: amino H atoms of aniline and NH3 give FD deviations up to 2.6e-4 Eh/A (n = 2 molecules),
and the cause was isolated rather than inferred: a 0.004 A displacement flips the neighbour order, the analytic gradient equals the central difference of the energy at fixed order
(3 digits, n = 1 reimplementation). So the Q36 statement "gradient belongs to one branch of a kink" is supported by a second, independently diagnosed case.
What it adds: (i) no exact tie is needed, a near-tie (two amino H at almost equal distance) is enough, so the exact-symmetry reading of Q36 was too narrow;
(ii) the energy step is tiny (about 2 % of 3e-5 Eh), the harm is in the gradient and in FD gates; (iii) this does not say the energy error matters for accuracy.
What it does not show: that the reference (pprcht, xtb) has the same flip (C3 still open); that `orbit` removes it (by construction yes, since it averages the six assignments;
not run on aniline or NH3 here).
For A2 (`inversion_role_rule orbit` as the plain default) this strengthens the case on the gradient side (now two mechanisms with a measured kink, not one), but not on the
accuracy side: the measured cost stays (57 GMTKN55 structures move by more than 0.1 kcal/mol, max 16.7; accuracy neutral 38.00 against 38.04, n = 25). revgfnff is not affected (already `orbit`),
the open item for rev is only to run the amino-N FD check with `orbit` before relying on it. Anchor warning: "orbit fixes it" is a construction argument until that check exists.

### Ranking of the new points (benefit / effort, honest about the reference)

12 new points: 7 in A (A15-A21), 2 in B (B12-B13), 3 in C (C6-C8). None is closed by a measurement against a reference better than GFN2.
1. C6 (+C7): a small DLPNO-CCSD(T) set of N...H2O dimers with counterpoise (amines, pyridine, aniline-type, amide). S to M, ORCA is an operator decision. It decides whether A15, A16 and B13 are real or GFN2 artefacts; every N factor fitted so far is provisional.
2. A15 (with B12 as the S pre-check): port the element factor as an opt-in, measure with b2 on NH3/amine...H2O first. Largest measured effect (40.3 -> 18.3 kcal/mol at one receptor geometry, n = 1), but a plain-gfnff deviation until C6 is answered.
3. A17: Cl-H repulsion as an element-pair term; clear term split (repulsion 3 to 4 times too weak, n = 3), but the fit is to one droplet and the repA/repB split is not done; only for halogenated solvents.
Then A20 (S, a measurement with b2, no build), A21 (S, hygiene, free with A2), C8 (S, removes the port-bug alternative), A19 (M), A16/B13 (M, after C6), A18 (L, many-body remainder).
Not for revgfnff at all: scoped H-bond factors, region-dependent repulsion, electrostatic embedding and the hybrid method itself (system definitions, not parametrisations; in the hybrid, mechanical embedding
makes the sugar binding in frozen water equal to the gas phase within 2 kcal/mol, n = 6 frames, so no solvent effect is shown).

### Connection to PDMAEMA and to the N series of the proton affinity (Q29/Q31)

PDMAEMA carries a tertiary dimethylamino group as H-bond acceptor of water (neutral units) and an N-H donor when protonated. The 3071-atom (AB)5 droplet runs
(`PDMAEMA_PROBE_100PS_2026-10.md`) use the group file with protonated units (+1); for the neutral amine units the acceptor strength of N against water is exactly the quantity of A15
(dimethylamine was one of the six fit dimers, GFN2 reference, n = 1; no tertiary amine and no polymer system was tested). Whether GFN-FF over-binds N-bound water in PDMAEMA is therefore an
extrapolation, not a measurement. The protonated unit goes through `hb_qassist`, not through `hb_basicity`.
The N series of the proton affinity points the same way: in Q31 hold-out 4 the DLPNO PA of N anions has mean -391.01, sd 16.13 (n = 10) against the frozen constant -397.59 (89 anions),
a spread that one element constant cannot follow; both findings (N basicity in the HB term, N constant in the PA) say that "N" is not one species and that the dependence on the valence state
(B13) is the common question. This is a parallel, not a derived link: the two terms are independent code paths and no number here connects them.

### Not checked in this section

- No run, no build, no binary comparison; all numbers are quoted from the hybrid branch documents (single machine, n = 1 per system).
- Code that resolves `auto` for `hb_coop_term`/`hb_qassist`; the rev strength weighting (B12); whether `pair_repulsion` would act on the rev repulsion blend (A17); the CUDA HB path with a basicity factor.
- Whether the hybrid branch's `inversion_role_rule`/`inversion_sort_xtb` state equals this branch (the PARAM names exist there, count 1 of 2 lines matched); an `orbit` run on aniline/NH3.
- The vault lab entry "2026-12-20 03 00" (raw data) and the scripts named in entry 22/23 (`fit_hb_interface_factor.py`; the scan and fit scripts of entry 22 are only in a scratch directory per entry 22).
- Scorecard effect of any item (risk column is a reading of the axes, as in section 2).
