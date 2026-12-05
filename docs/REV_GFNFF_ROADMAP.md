# rev-gfnff roadmap: reactive and improved GFN-FF

AI-generated (Sep 2026). Plan approved by the operator on 2026-09-11; this file is the working
TODO list per stage. Findings live in `docs/REV_GFNFF_DATA_BASIS.md`, the physics backlog in
`docs/REV_GFNFF_TODO.md`, the reactive mode in `docs/GFNFF_REACT_TOPOLOGY.md`.
Rules of `gfnff` and `revgfnff` side by side, with every default checked in the code and at runtime:
[REV_GFNFF_RULES_OVERVIEW.md](REV_GFNFF_RULES_OVERVIEW.md) (Nov 16, 2026).

## Decisions (operator, 2026-09-11)

1. New reference data **only r2SCAN-3c (ORCA 6.1)**; GFN2 is a diagnostic, never the training reference.
2. Target chemistry, first round: **H, C, N, O, F, Cl** from the data on disk (GMTKN55 barrier
   subsets, 194 barriers / 156 transition states) plus **N2 + 3 H2** as the demo system.
3. Functional form in three ordered stages, all TODO: (1) continuous bond order + over-coordination
   energy, (2) charge model EEQ -> split-charge (SQE/ACKS2-like), (3) full refit of the element
   tables. Stage 1 is built so that 2 and 3 fit on top.
4. Delta-ML (branch `feature/delta-ml`) as a later stage 4, no dependency.

Ground rules: `revgfnff` is its own method name, `gfnff` stays bit-identical; discrete
perception, continuous weights; every residual jump is measured (`dE_jump`) before it is
smoothed; no spin variable in stages 1-3, open-shell structures are flagged and reported
separately; every reference calculation is stored with input, output, geometries and metadata.

## Decisions (operator, 2026-09-12) - staging revised after the Fable design review

Review: `test_cases/revgfnff/_log/FABLE_ROADMAP_REVIEW.md` (data basis: 27 class-A bond
decompositions, 3 barrier CSVs, 6 jump-stat cells, 1 water-dimer run).

5. **Stage 3 before stage 2, and stage 3 starts with two rule fixes, not with a new well.**
   Measured reason: the model's excess at 1.3-1.6 r_eq is the *dynamic* r0 retreating as the
   stretched pair's own erf contribution leaves its partners' CN (+9..+24 kcal/mol on every X-H
   bond; with CN frozen the C-H curve tracks r2SCAN-3c to < 1 kcal/mol out to 1.6 r_eq), and
   pairwise wells have no valence conservation at all: for H + CH4 the two partial wells put the
   TS **78 kcal/mol below** the reactants where r2SCAN-3c has +12. A deeper or wider well makes
   barriers worse until that is fixed. Order: (i) drop the pair's own cn_ij from its r0, (ii)
   valence-share factor c_ij on the bond energy, each measured on its own falsifier; only then
   (iii) the well form and (iv) the element-table refit, with an E_over refit after (ii).
6. **Acceptance on radical H-transfer is the path shape, not the absolute barrier.** 42 of the 44
   BH76 hydrogen-transfer structures are open-shell radicals evaluated closed-shell, and the
   cleanest bond-term falsifier (`rkt06_h_h2`) is a doublet as well. The spin-free ground rule
   below stands; radical reactions stay targets (they are what a reactive FF is for - ctest 14 is
   H recombination), but acceptance is rms against the r2SCAN-3c path and the barrier position,
   with the UKS-reference caveat stated. Cl2-/F2- are 2c-3e radical anions: report, not target,
   so the stage-2 headline target moves to closed-shell charged NCI (AHB21/CHB6/IL16, n=43) and
   the anionic SN2 barriers.
7. **The react join criterion is tightened now.** The wide term weight (w > 0.05 at ~2.3x the
   covalent sum) declares a water dimer's H...O (1.952 A) *and* its O...O (2.910 A) to be bonds:
   18 formations / 15 breaks / 33 rebuilds per ps at 300 K on a molecule that does not react.
   Harmless only while the well is clipped to -2 kcal/mol there; about -15 per hydrogen bond with
   a real tail. The wide weight stays a term-list/blend device, the join decision moves to the
   narrow switch. Details and numbers in `docs/REV_GFNFF_STAGE1.md`.

8. **The equilibrium guard is a RELATIVE criterion, not an absolute one (2026-09-13).** Stage 3a
   (i) (the r0 fix, commit `e36d9925`) makes `revgfnff`'s equilibrium energy differ from `gfnff`'s
   by a size-extensive offset of roughly **-0.02 kcal/mol per bond** (H2O -0.082, CH4 -0.112,
   CH3OH -0.207, C6H6 -0.238, caffeine -0.494 kcal/mol; on caffeine the entire delta is in the
   Bond term with every other term bit-identical). The review's "revgfnff vs gfnff <= 0.01
   kcal/mol at rest" was written as an absolute number and therefore no longer holds.
   **Decision: keep the absolute offset and state the guard in relative terms.** Justification,
   measured rather than argued: the shift is equal for different conformers of the same molecule,
   so the RELATIVE energy moves by only 0.0010 kcal/mol (butane B_T vs B_G) and 0.0013 (hexane
   H_ttt vs H_ggg). It is an offset, not a distortion, so conformer ranking, non-covalent
   interaction energies (where the bond count is the same on both sides) and isomerisation
   energies are unaffected. The alternative - anchoring the correction to a fixed reference
   length so that it vanishes at the calibrated point - was considered and rejected: the anchor
   choice is arbitrary, it adds a hidden dependence, and it can reintroduce the feedback at the
   anchor itself.
   *The guard for any future bond-term change is therefore: relative energies (conformers,
   non-covalent interactions, isomerisation) must not move, measured on at least two conformer
   pairs; an absolute revgfnff-vs-gfnff offset is expected and acceptable.*

Corrections to earlier numbers in this file (measured, trust these): the WP3 "bond +48.7
kcal/mol on hydrogen transfer" holds only with `hcnts` in the set - RKT-only (n=38) is bond
+43.2, MAD 40.5; and the WP5 "H-H k 2.2x too stiff" is mostly the bonded H-H repulsion (the
Gaussian contributes 375 of ~1876 kcal/mol/A^2), so every k_e statement is about well +
repulsion, not the well.

## Goals (operator, 2026-11-16) - the working list

Stated by the operator on Nov 16, 2026 after the inventory of the water/ion/GPU work; they supersede the earlier
remark that reactivity is "not fixed yet". Baselines are measured, targets marked **proposal** are not yet agreed
numbers (operator to confirm). All numbers: MAD in kcal/mol, n = reactions, binary of Nov 16, 2026 after the merge of
`devel/methods` (`-cache_topology false`, one run per structure), unless a date is given.

**G0 - everything that became worse must become better again.** Rule: no validation set where `revgfnff` is worse than
`gfnff` (target **proposal**: MAD(revgfnff) <= MAD(gfnff) + 0.05 for n >= 10) and no set worse than the previous
`revgfnff` without a stated reason. Sets that violate it today:

| set | n | revgfnff | gfnff | note |
|---|---:|---:|---:|---|
| HAL59 (halogen bonds) | 59 | 7.61 | 4.01 | largest violation; cause not investigated, onset date unknown |
| AHB21 | 21 | 11.08 | 10.32 | rest = two shared-proton complexes (FHF-, ClHCl-) |
| BUT14DIOL | 64 | 1.41 | 1.15 | intramolecular H-bonds |
| Amino20x4 | 80 | 1.71 | 1.59 | |
| PCONF21 | 18 | 1.80 | 1.65 | |
| ACONF | 15 | 0.20 | 0.16 | |
| CARBHB12 / S66 | 12 / 66 | 3.32 / 0.82 | 3.30 / 0.81 | within 0.02 (noise level, still listed) |
| PX13 (proton transfer, open) | 13 | 360.69 | 143.04 | was 251 in Sep; see G1 |
| PArel | 20 | 40.72 | 22.55 | not on the list before the inventory |
| ISO34 (isomerisation) | 34 | 35.22 | 21.31 | not on the list before the inventory |
| WCPT18 | 18 | 40.01 | 31.76 | see G1 |
| BH76RC | 30 | 53.13 | 45.60 | |
| C60ISO / TAUT15 | 9 / 15 | 26.81 / 30.57 | 19.58 / 27.45 | |
| W4-11 / NBPRC / RSE43 / CDIE20 | 140 / 12 / 43 / 20 | 69.8 / 38.7 / 24.4 / 6.65 | 67.7 / 36.7 / 22.5 / 5.42 | |

Full table of all 53 evaluated GMTKN55 subsets, pooled classes and the caveats (closed-shell evaluation of all
structures): [REV_GFNFF_INVENTORY_2026-11-16.md](REV_GFNFF_INVENTORY_2026-11-16.md). **The barrier numbers of Sep 12
quoted earlier (BH76 59.4 against 56.4, BHDIV10 47.8 against 39.9) are outdated: BH76 (72) 44.74 against 49.58, BHDIV10 (10)
30.54 against 39.89 and BHPERI (26) 28.42 against 35.42 are now better than `gfnff`; PX13 and WCPT18 remain worse.**
Pooled classes today: isomerisation (n = 102) 39.56 against 31.45, barriers (n = 190) 52.43 against 39.99, conformers
(n = 279) 1.57 against 1.49.

Which rule causes which regression (ablation, one switch at a time, 18700 single points): [REV_GFNFF_ABLATION_2026-11-16.md](REV_GFNFF_ABLATION_2026-11-16.md). Result in one line: the mg3 bond-well form explains ISO34, BH76RC, C60ISO, TAUT15, RSE43, CDIE20, BUT14DIOL, PCONF21, Amino20x4, ALK8 (`rev_well_form gauss` returns exactly to gfnff on them), the valence share explains HAL59, `rev_h_not_sp` plus over-coordination the proton-transfer sets (PX13, PArel, WCPT18, NBPRC); the first work package is the mg3 well. First step done for GMTKN55 (inventory above); still to re-measure: MOR41, S30L-CI, the react baseline, the sugar DLPNO set;
then one work package per violating set.

**G0 work package 1 result (Nov 17, 2026, opt-in `-gfnff.rev_well_form mixed`, TODO #43, `docs/REV_GFNFF_STAGE3A.md` 2.7):** the Gaussian
well for all bonds, mg3/v3 only for H-O at the Gaussian depth. Measured (n = reactions, MAD kcal/mol, mg3 default -> mixed, gfnff): ISO34 (34) 35.22 ->
21.51 (21.31), BH76RC (30) 53.13 -> 45.49 (45.60), C60ISO (9) 26.81 -> 19.97 (19.58), TAUT15 (15) 30.57 -> 27.46 (27.45), BUT14DIOL (64) 1.41 ->
1.16 (1.15), Amino20x4 (80) 1.71 -> 1.59 (1.59), ALK8 (7) 54.87 -> 53.16 (53.15), WCPT18 (18) 40.01 -> 30.83 (31.76), AHB21 (21) 11.08 -> 9.00 (10.32),
WATER27 (27) 8.67 -> 7.42 (21.37), BH76 (72) 44.74 -> 40.03 (49.58); **costs** (it removes the mg3 depth by bond order): DARC (14) 70.95 -> 132.15 (132.37),
DC13 (13) 92.23 -> 138.54, MB16-43 (42) 327.78 -> 375.96 (388.34), FH51 (50) 42.54 -> 45.38, G2RC (25) 56.59 -> 60.40, BHDIV10 (10) 30.54 -> 37.62 (39.89),
SCONF (17) 1.78 -> 2.32 (2.24), ICONF (17) 3.11 (2.85), PCONF21 (18) 1.70 (1.65); not helped: PArel (36.60), PX13 (276.2), HAL59 (7.12). The depth that mg3
gives per bond order (C=O -66.5, H-O -47.7, C-C -16.8 kcal/mol against the Gaussian) fixes the bond-order-changing reactions (DARC, DC13, MB16-43) and breaks the
isomerisations (ISO34): one well cannot do both; default stays mg3, the switch of the default is the operator's decision.

**Rule B exclusion (operator, Dec 5, 2026):** sets whose MAD is above 100 kcal/mol in every variant (G21EA, G21IP, SIE4x4,
PA26, DIPCS10: electron-count gauge, ionisation and electron affinity; n = 25 / 36 / 16 / 26 / 10) are listed but excluded from
rule B (and from rule A); they measure what a force field without an electron count cannot have. Source of the measurement:
[REV_GFNFF_RWP3_SN2_2026-12-05.md](REV_GFNFF_RWP3_SN2_2026-12-05.md), [REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md](REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md).
The n values follow from the inventory (G21EA 25, G21IP 36, PA26 26) and from n x MAD of the static lever search (SIE4x4 4741/296 = 16, DIPCS10 14980/1498 = 10).

**G1 - reactivity is a goal (priority raised).** Stage 1 (continuous bond order, over-coordination) is built and its
smoothness acceptance is met (`dE_jump` median 0.1 kJ/mol). Barrier sets today (GMTKN55 inventory, closed-shell): BH76 44.74
against 49.58, BHDIV10 30.54 against 39.89, BHPERI 28.42 against 35.42 (better than `gfnff`), PX13 360.69 against 143.04,
WCPT18 40.01 against 31.76 (worse), pooled barriers (n = 190) 52.43 against 39.99. Original targets (validation matrix): BH76 hydrogen transfer >= 30 % better than
`gfnff`, PX13 < 2x the reference, stage 3 barrier MAD < 10. Next: (a) repeat the barrier sets with today's defaults
(v3 well table, cooperativity, ion terms changed the baseline since Sep), (b) the open items of stage 1b (late-join tail,
chatter cost), (c) the stage 3 refit of the element tables (not started), (d) the charge model for anionic transition
states (`BH76_anionic` 62 with `eeq`; SQE as a global kappa fails, see TODO #32), (e) react mode with a cell, SQE and the
GPU (all refused or counted CPU fallback today).

**G2 - organometallics and metals.** Baselines: MOR41 (41 reactions, metal-organic) 66.10 -> 58.49 after the valence-share
fix (gfnff 62.57, agent), MB16-43 372.8 -> 327.8 (gfnff 388.3; 18 of 30 better, 12 worse), AL2X6 58.63 (gfnff 59.01), ALK8
60.55 (gfnff 59.09, rule B missed by 1.5), metal-water clusters Li/Na/K/Mg/Ca n = 1-6 within about 16 % (Mg 18 %). Not tested:
transition-metal complexes beyond MOR41, metal + counter-ion, coordination numbers >= 7, Rb/Cs/Sr/Ba, react mode with
metals, metal systems in a cell and on the GPU. Needs a reference set (DLPNO for organometallics, r2SCAN-3c only as a
diagnostic). Targets **proposal**: MOR41 and MB16-43 not worse than `gfnff` in every sub-group; ALK8 <= gfnff.

**G3 - three-body dispersion (Axilrod-Teller-Muto, "triple potential").** GFN-FF has none (REV_GFNFF_TODO #13: pairwise
D4-type dispersion only; the bonded-triple ATM of Dec 2025 was empty and is off). A real ATM term over all triples within
a cutoff is a candidate for `revgfnff`; GFN-FF was fitted without it, so the dispersion scaling must be refitted against
an external reference (S30L-CI, S22/S66, large dispersion-bound complexes, liquid density). *The wording of the operator
("triple-potential") is read as this term; to be confirmed.*

**G4 - independence of the atom order.** An energy must not change when the atoms are relabelled (TODO #12): 911 of 2557
structures change, 698 by more than 0.01 kcal/mol (the reference shows the same). Mechanisms: charge placement on the
fragment with atom 1 (charged, up to 237 kcal/mol; partly solved in `revgfnff` by `frag_charge_model ensemble` as a
default, `reference` rule still depends on the order), inversion term (neutral, up to 9.9, ssort early exit; opt-in
`-gfnff.inversion_role_rule sorted|orbit`, `docs/GFNFF_INVERSION_ROLE_RULE.md`), Coulomb dgam amide rule (index cutoff
`piadr`, 1.3), bond term (charged, 64; MB16-43, 19.6). Also seen: the first-call EEQ charges of IL16 230/231 (TODO #32) and
the permutation spread of the urea/water system (1.5e-3 Eh). Target **proposal**: `revgfnff` energies identical under
permutation to 1e-8 Eh on the permutation test set (65 structures plus the 20 sets above); each fix needs an external
verdict (r2SCAN-3c) because it changes the energies in the original order, too. *Read together with G3 under the
operator's phrase "triple-potential-reihenfolgenabhaengig"; if the operator meant one single item (e.g. the order
dependence of the three-neighbour inversion term), G3 and G4 collapse into the inversion row of #12.*

**Carried goals (see the status section below):** sugar rings and the anomeric rotation (TODO #33), ion pairs IL16
(+20 kcal/mol), validity of the liquid-water density (K7), box MD on the GPU (EEQ + Ewald on the device), CPU thread
scaling, and the default decisions listed under "Decisions pending".

## WP0 - data basis (done 2026-09-11)

- [x] `scripts/gmtkn55_reactions.py`: 1505 reactions from `.res` + upstream CSV, WTMAD-2 verified
      (PBEh-3c 11.130 vs upstream 11.129), chemistry classes, closed/open-shell split.
- [x] `scripts/revgfnff_barrier_terms.py`: per-term decomposition of all 194 barriers; the bond
      term carries the barrier error (r 0.68-0.99), Coulomb the anionic SN2 error.
- [x] React baseline with correct forces (`scripts/react_baseline.py`, 20 runs); the FD residual
      of the react test was the unit bug (1.0e-1 -> 5.0e-5 Eh/A); CLI event reporting restored
      (`SimpleMD::flushReactEvents`, thread-aware verbosity in `EnergyCalculator`/`SimpleMD`).
- [x] `docs/REV_GFNFF_DATA_BASIS.md`, this roadmap, vault project note.
- [ ] Open from WP0: the default hysteresis 1.6/2.6 fires from ordinary vibrations at 2500 K with
      correct forces (R6); either re-tune or go straight to the energy criterion of WP3.
- [ ] Open from WP0: exchange resolutions are folded into "broken" in the event record; a
      separate counter would make R4 comparable to the old 115/248 numbers.

## WP1 - parameter override + fit infrastructure (serves stages 1-3)

- [x] WP1a `GFNFFTables` (`ff_methods/gfnff_param_tables.{h,cpp}`): gen% literals hoisted
      (`gfnff_method.cpp` 3991-3996, 4548-4551, 4305, 4719, 4872-4874, 5764; `huckel_solver.h:168`;
      `ff_workspace_gfnff.cpp` 208, 1211-1212), element tables as runtime copies of
      `GFNFFParameters::*`, `-gfnff.param_file` / `-gfnff.param_json` sparse deep-merge, fail-loud
      on unknown keys, fingerprint extended by the table hash, bit-identity guard test.
- [x] WP1b `-gfnff.dump_params FILE` via the existing `GFNFFParameterSet::toJSON()`.
- [x] WP1c batch single point `-sp multi.xyz -batch true` (one JSON line per frame with energy,
      gradient in Eh/Angstrom and the term table).
- [x] WP1d `scripts/revgfnff_fit.py` (2026-09-12, numpy-only LM with FD Jacobian + Nelder-Mead;
      relative energies within a system + gradients; every system one `-sp -batch` run with
      `-batch_reuse_topology true` and, for the reactive classes, `-gfnff.topology_mode react` with
      the frames in reaction order so the model curve is the blended reactive surface; guards:
      class-D relative energies <= 1.1 x default, equilibrium gradient RMS reported).
      First stage-1 fit (A + C, 725 points, 9 parameters, 16 s): class C rms(dE) 127 -> 37
      kcal/mol, rms(grad) 126 -> 49; class A 51 -> 49 (its residual is the well shape itself,
      stage 3); p_over H/C/N/O 0.30/0.06/0.77/0.34 Eh, bo_center 2.34, bo_width -10.5,
      bo2_width at its -5 bound. Not adopted as defaults yet (the D guard was active at 12.1
      vs 11.6 baseline); `override_fitted.json` under test_cases/revgfnff/fit_work/.
      Re-fit on the final binary (repulsion blend on its own switch, torsion weights fixed):
      class C 126 -> 36 kcal/mol, class A 51 -> 47, class-D guard 11.79 -> 11.79 (unchanged);
      bo_center 2.42, bo_width -10.0, bo2_center 1.53, bo2_width -4 (bound), p_over H/C/N/O
      0.21/0.09/0.99/0.44, over_shift 0.53. With these parameters the react demo keeps its
      smoothness (N2 + 3 H2: 98 % of the jumps below 5 kJ/mol, T stable) at more events per ps
      (wider join weight). Adoption as defaults is an operator decision (accuracy, not port
      fidelity: docs/REV_GFNFF_TODO.md). Open: conformer/NCI guards from GMTKN55, class E for
      stage 2 (F2- reference geometry was corrupted, redo in progress).

## WP2 - reference data at r2SCAN-3c (campaign run 2026-09-11/12, 16 cores)

- [x] Driver `scripts/revgfnff_ref.py` (rigid scans, single points, NEB-TS); layout
      `test_cases/revgfnff/ref/<class>/<system>/` with `job.inp`, `job.out.gz`, `points.xyz`,
      `gradients.json` (Eh/Bohr, unit as a field), `energies.json`, `meta.json`; status in
      `ref/_log/WP2_STATUS.md`, lost-scan check in `ref/_log/WP2_LOST_SCANS.md`.
- [x] A dissociation curves: 55 systems (27 bond types, RKS + UKS), 1100 points.
- [x] C hyper-coordination: 11 systems, 165 points. D off-equilibrium: 20 systems, 500 points.
- [x] E charged cases: 8 systems, 138 points (F2- redone with a fixed r0 = 1.92 A after the
      unconstrained anion optimisation diverged; Cl2- r_eq 2.728 A confirmed).
- [x] L lost scans: CH2- bend matches REV_GFNFF_TODO 3b to < 0.01 kcal/mol at all six angles,
      Cl2- dissociation at EA_25 -41.49 vs -41.5; formamidine dE(179-119) 27.3 vs 24.1 kcal/mol
      (rigid vs relaxed scan, flagged).
- [~] B NEB-TS paths: 6 of 15 converged (rkt06 H+H2, hclhts, hfhts, rkt14 H+OH, N2+H, N2H+H;
      11 points each with the TS), 9 did not (no-barrier bands for F+H2/Cl+H2, IDPP interpolation
      failure for N2+H2 -> N2H2, TS optimisation not converged for the three N2Hx+H2 steps and
      PX13 h2o_2/nh3_2/hf_2). Follow-up done 2026-09-12 (`--b-mode ts-points`): for the six of
      them with a benchmark TS, E+G at reactant / TS / product plus three interpolated frames
      per leg (9 points each, 593 s ORCA). PX13 forward barriers 36.9/43.9/57.9 kcal/mol
      (benchmark 42.3/48.6/59.3) are usable; the three BH76 sets are usable only as TS +
      interpolants, their rigid "reactant complex" endpoints (atom pushed to 4.5 A) carry a
      residual-interaction error, and the mirrored PX13 "products" are SCF artefacts. The three
      N2Hx + H2 chain steps have no benchmark TS and stay open (needs a relaxed scan or IRC).
- Total ORCA wall ~9 h at 4 x 4 cores; 1731 + 138 + ~66 usable E+G points.

## WP3 - stage 1: continuous bond order + over-coordination energy

Status 2026-09-12: stage 1a and 1b are in (`docs/REV_GFNFF_STAGE1.md`). The first 1b version
(one transition, blend on the term weight, non-bonded terms switched hard) hid a fact the
histograms could not show: every `revgfnff` MD run exploded within 1 ps (integrator
instability of the tight switch at 0.5 fs, also without react mode). After softening the
switches, moving the repulsion blend to the wide weight, introducing a separate transition
coordinate and replacing the single transition by 2^k topology corners with a per-corner EEQ,
the jump histogram is at its target for the demo systems at dt = 0.25 fs (median 0.1-0.4
kJ/mol, 88-94 % below 1 kJ/mol for N2 + 3 H2, completions/reverts exactly 0). Open: a small tail
of late well joins, chatter cost, dt = 0.5 fs, locality for large systems.

- [x] `b_ij = 0.5 (1 + erf(k_b (r - R_ij)/R_ij))`, `R_ij = f_b (rcov_i + rcov_j) fat_i fat_j`,
      pair list with derivatives next to the CN in `prepareCNAndEEQ()`; `bo_sum_i` with the
      second degenerate pi correction for sp-sp (N2 must read 3).
- [x] Weights on the bond well (`ff_workspace_gfnff.cpp:157-162`), blended bonded/non-bonded
      repulsion (one list, `E = w E_b + (1-w) E_n`), products of weights in the angle, torsion,
      inversion and sTors damping.
- [x] `E_over,i = p_Z softplus(bo_sum_i - Val_Z)^2` (sigma partners only) as a new workspace term with chain rule
      through the bond-order derivatives; `OverCoord` line in the decomposition.
- [x] React scan on `w` thresholds (form 0.05, break 0.02), 1,3 pairs excluded (form 0.05, break 0.02); valence cap / refractory /
      exchange scans become opt-in fallbacks in the `revgfnff` preset.
- [x] FD gradient test (`test_gfnff_rev_fd`, residuals equal plain gfnff); [ ] the rest: H recombination with |dE_jump| < 5 kJ/mol; N2 + 3 H2 with
      refractory 0 and no churn explosion; NVE drift scaling as dt^2; bit-identity of `gfnff`.
- [x] Stage 1b: multi-transition blending over 2^k topology corners (bonded + non-bonded + EEQ per
      corner), transition coordinate switch, fading wells, settled-bond 1,3 test; measured
      before/after in `docs/REV_GFNFF_STAGE1.md` (no-blend median 192 -> 0.1 kJ/mol on N2 + 3 H2).
- [ ] Stage 1b open: late-join tail (0-1 jumps > 40 kJ/mol per 3 ps), chatter cost (100-200
      reverts / 3 ps), dt = 0.5 fs stability, corner locality for large systems, NVE dt^2 test,
      CLI tests 16-18 of the plan, H recombination |dE_jump| < 5 kJ/mol with a sane start geometry.
- [x] Smoothness acceptance met (dE_jump median 0.1 kJ/mol, see STAGE1.md).
- [x] Barrier acceptance MEASURED and NOT MET (2026-09-12, `test_cases/revgfnff/fit_work/barriers/`):
      MAD vs reference in kcal/mol, gfnff / revgfnff default / revgfnff fitted - BH76 all (76)
      56.4 / 59.4 / 57.7; BH76 hydrogen transfer (44) 43.0 / 49.0 / 46.3; BHPERI 35.4 / 33.9 /
      35.8; BHDIV10 39.9 / 47.8 / 45.4; PX13 143 / 251 / 262; WCPT18 31.8 / 38.2 / 74.5;
      BHROT27 and INV24 unchanged. At the benchmark geometries every switch is saturated, so
      bond/angle/torsion/repulsion/Coulomb are bit-identical to gfnff; the whole change is the
      over-coordination term (+9.5 / +6.6 kcal/mol on the H-transfer barriers), and the fitted
      N/O penalties (0.99 / 0.44 Eh) wreck the proton-transfer sets. The barrier error itself is
      the bond term (+48.7 kcal/mol mean on H transfer, the Gaussian well at 1.2-1.4x), which
      stage 1 does not touch. Consequences: (1) the "30 % better" expectation was wrong for
      stage 1 - barrier accuracy is stage 3 (bond shape) plus stage 2 (charges for the
      anionic sets); (2) E_over must be parametrised against the TS structures, not only the
      rigid approach curves of class C - done the same evening: `scripts/revgfnff_fit.py` has a
      `barriers` dataset (GMTKN55 subsets, static single points, `-gfnff.cache_topology false`
      in the batch route - the on-disk topology cache is keyed on element list + bond graph and
      replayed a reactant complex's Phase-1 charges for its transition state; the batch path
      now disables it whenever frames are re-perceived). Refit of E_over against class C +
      BH76/WCPT18/PX13/BHPERI/BHDIV10 with the class-D guard, MAD kcal/mol gfnff / rev default /
      fit (p_over + shift) / fit (+ N,O valence): BH76 56.4 / 59.4 / 54.8 / 54.8; BHDIV10 39.9 /
      47.8 / 36.3 / 33.2; BHPERI 35.4 / 33.9 / 33.3 / 33.3; PX13 143 / 251 / 145 / 152; WCPT18
      31.8 / 38.2 / 26.8 / 26.8; class C rms 103 -> 44 / 42; D guard unchanged. Values (fit 2):
      p_over H/C/N/O 0 / 0.21 / 0.34 / 0.99 Eh, shift 0.87, valence N 2.54, O 2.53
      (`test_cases/revgfnff/fit_work/wp3_fit2/override_fitted.json`). React MD smoothness with
      these values unchanged (N2 + 3 H2 100 % below 5 kJ/mol). **Adopted as the built-in
      defaults (operator, 2026-09-12)**; the stage-1a values stay selectable
      (`-gfnff.rev_over_preset stage1a`, `test_cases/revgfnff/params/`); (3) the earlier
      class-C-only fit is NOT adopted.

## WP4 - stage 2: charge model (design + full current status: `docs/REV_GFNFF_STAGE2.md`, 2026-09-12, reconciled 2026-09-22)

- [x] Split charges `p_ij = -p_ji` on pairs with `b_ij > 0`, hardness `kappa_ij^0(b_ij)`
      (2 selectable forms since 2026-09-22, "B2"), Coulomb kernel and self-energy unchanged,
      fragment constraints dropped in the rev mode. Implemented, fidelity-verified.
- [x] Five kappa_Z fit attempts (2026-09-22): none produced a calibrated kappa_Z. Three real
      defects found and fixed along the way (a stage-1 over-coordination bug on bare metal
      cations, a mis-scoped fitting dataset, a broken class-E scoring metric); "B2" (a second q0
      placement rule + a second kappa(b) form) then proved the remaining Cl2-/F2- curve-shape
      error is NOT in the charge model (~104 of ~148 kcal/mol at the compressed geometry sits
      outside what any kappa_Z can reach). **Targets updated**: Cl2- dissociation -41.5 kcal/mol
      point target now MET (-41.49 at kappa_Cl~1.92) but the curve shape stays far off (rms
      63 vs a <=5 gate) for a reason outside stage 2; PX13 was found to be the wrong target
      entirely (neutral proton transfer, no net charge — demoted to report-only, not a stage-2
      metric); the real anionic-SN2 target is `BH76_anionic` (16 of BH76's 76 reactions),
      MAD 48.1 -> 39.4 kcal/mol at the one setting tested (kappa_Cl=0.85, not fitted/calibrated).
- [ ] **Next, and it belongs to WP5/stage 1-3a, not WP4**: a term-by-term decomposition of
      compressed Cl2- (r ~ 2.05 A) against its r2SCAN-3c reference (bond? repulsion?
      over-coordination?) to find where the ~104 kcal/mol not explained by the charge model
      actually comes from.
- [ ] `rev_charge_model` stays `eeq` by default (operator decision, `FABLE_REVIEW_3.md` Q3);
      five-point gate for reconsidering in `docs/REV_GFNFF_STAGE2.md` "Should this be the
      default?".
- [ ] Known defect, not fixed: the new `mu` q0-placement rule has a force cusp at a
      chemical-potential crossing (~2.4e-3 Eh/A) — fix before any kappa>0 MD/`-opt`.

## WP5 - stage 3: full refit H/C/N/O/F/Cl (sketch)

Data input measured 2026-09-12 (`test_cases/revgfnff/fit_work/wellshape/`, class-A curves vs
r2SCAN-3c, model = gfnff static / revgfnff react, energies relative to each curve's minimum):

| bond | D_e ref / model [kcal/mol] | r/r_eq at 50 % D_e ref / model | at 90 % ref / model | k ref / model |
|---|---|---|---|---|
| H-H | 107 / 103 | 1.77 / 1.42 | 2.63 / 1.68 | 867 / 1876 (2.2x too stiff) |
| C-H | 115 / 102 | 1.58 / 1.40 | 2.22 / 1.76 | 776 / 716 |
| C-C | 108 / 85 | 1.43 / 1.32 | 1.88 / 1.55 | 647 / 486 |
| C=C | 189 / 151 | 1.48 / 1.34 | 2.10 / 1.54 | 1435 / 1168 |
| N-H | 111 / 85 | 1.52 / 1.34 | 2.11 / 1.52 | 1024 / 912 |
| O-H | 122 / 58 | 1.54 / 1.26 | 2.08 / 1.37 | 1220 / 1202 |
| C-F | 114 / 85 | 1.45 / 1.33 | 2.09 / 1.56 | 806 / 747 |
| H-Cl | 104 / 59 | 1.48 / 1.33 | 1.88 / 1.70 | 755 / 396 |

**Status 2026-09-20 (packages 9a / 9b, `test_cases/revgfnff/_log/WORK_STATUS.md`); `mg3` is the
DEFAULT since 2026-09-22 (package 12)**: the well form of this sketch is built and measured, as
two values of `-gfnff.rev_well_form`, delivered opt-in and `mg3` promoted to the default two days
later. `mg2` frees the curvature (solved in closed form from the reference's own
measured `k`, not fitted — a fitted curvature runs to a flat quartic bottom on 8 of 32 bonds) and
re-solves `r0` (as an offset on the model's dynamic r0, solved against the RELAXED class-A bond
length; the rigid-scan minimum does not transfer). `mg3` adds the bond-order dimension this table
calls for, keyed on the continuous order `1 + pibo*(both ends sp ? 2 : 1)` so that no discrete
single/double/triple switch can fire during a trajectory. Measured: class-A harness rms
24.68 (gauss) / 22.15 (mg) -> 15.83 (mg2) / **13.22** (mg3); median dev D_e -25.79 / -14.32 ->
-16.17 / **-6.86**; median dev k -169 / -158 -> **-44** / -82; median |b_model - b_r2SCAN-3c| over
all 32 class-A bonds 0.0293 / 0.0246 -> **0.0060 / 0.0044** A. Costs: the conformer/S66 guard
1.0341 / 1.0439 -> 1.0543 / 1.0547 (twice the `mg` flip's precedent) and, apparently, a
rebuild-jump tail of 89 events >= 50 kJ/mol over 130 react-MD cells against `mg`'s 14 — already
shown in package 9b NOT to come from the order variable (0 of the 10 largest jumps over 259
rebuilds involves any order change; the forced-order response is linear to 1 part in 8000), and
then **retired entirely by package 11**: over 11 700 paired-replicate trajectories (780 per arm
and per true time step) neither `mg2` nor `mg3` is distinguishable from `mg` on that tail at any
time step, and the 130-cell ordering was one trajectory per cell. Only the guard cost and the
0.0212 A equilibrium shift survive as costs of the `mg3` default.
**What this table's "k ref/model" column measured is now the thing `mg2` solves for.**

The Gaussian well saturates 0.2-0.5 r_eq too early and its depth (with all other terms) is
12-25 % too small for C-H/C-C/C=C/N-H/C-F and 43-52 % for O-H/H-Cl; beyond 1.6 r_eq both
models sit 15-65 kcal/mol below the reference. The react blend removes the static per-frame
topology flip (+108 kcal/mol spike on H2 at 1.4 r_eq -> 14) but cannot add binding that the
well does not have. Stage-3 target therefore: a bond form with the Gaussian's curvature at r0
(equilibrium fidelity) and a Morse-like tail out to 2.5 r_eq with the right D_e, fitted on the
55 class-A curves with the conformer / class-D guards; H-Cl and O-H first.

## Acceptance criteria refined by measurement (2026-09-14)

Two criteria as written in the design review turned out to include the deliberate stage-1
deviations, so they could not be met by the stage they were meant to judge. Both were restated on
operator decision, on measured grounds:

**9. The contact-scan tolerance applies where the over-coordination term is not the intended
physics.** The review's second falsifier for stage 3a (ii) is "revgfnff's interaction curve within
1 kcal/mol of gfnff's" on the rigid contact scans (`scripts/revgfnff_contact.py`, class S). Measured
on the pre-`c_ij` baseline: the verdict is **FAIL, 1/4** — worst CH4...H2O **32.741** kcal/mol at
d = 2.30 A — but the per-term attribution is *exactly* OverCoord + RepulsionNonbonded and nothing
else above 0.001 kcal/mol (CH4 +65.109 - 32.367 = 32.742; NH3 +29.371 - 13.834 = 15.537; water
+10.731 - 5.335 = 5.396; HF +2.235 - 1.296 = 0.939). That is the deliberate stage-1
over-coordination term acting inside the reference's own hard wall (E_int >= +1 kcal/mol there), not
a bond-term error. **Restated: the tolerance applies for d >= 2.50 A, where the worst is 0.115
kcal/mol for all four systems; the deviation below that is reported as the intended E_over
behaviour, with the term decomposition as the evidence.**

**10. Radical H-transfer acceptance is path *shape*, and 8 of the 18 RKT reactions have no barrier
to place.** The path-shape decision (2026-09-12) needed reference paths, and they now exist:
**18/18** BH76 RKT reactions have a relaxed r2SCAN-3c NEB path (`ref/P/<rkt>/`), from ~6. But
**8 of the 18 are barrierless at r2SCAN-3c** (rkt01/07/08/09/10/12/16/17, maximum at the reactant
endpoint), verified as the reference surface and not the driver: OptTS at the RKT01 benchmark
geometry converges in place as a genuine saddle (one imaginary mode, -1016 cm^-1) while RKT10's is
not even a saddle. **Restated: those 8 support only the rms half of the criterion**; the barrier
position is judged on the 10 that have an interior barrier (rkt02 1.47, rkt03 9.22, rkt04 0.84,
rkt06 2.52, rkt11 4.09, rkt14 3.35, rkt18 5.98, rkt19 6.99, rkt20 6.81, rkt21 9.69 kcal/mol).

**A third, not a criterion change but a methodology warning**: ORCA's chained `$new_job` is
unreliable on these radicals — every geometry is now its own job, and rkt02's chain was **11.4**
kcal/mol high on two images (its first-reported 12.6 kcal/mol barrier is 1.47). The class-H UKS
"state instability" recorded in `ref/QUALITY.md` may be the same artefact rather than SCF
nondeterminism; that hypothesis is open.

## Stage 3a status — 2026-09-19

Details, every measured number and the "what was not tested" list: **[REV_GFNFF_STAGE3A.md](REV_GFNFF_STAGE3A.md)**.

| part | state | flag |
|---|---|---|
| 3a (i) dynamic-r0 pair term | delivered, default on | — |
| 3a (ii) valence share | delivered, default on | `-gfnff.rev_valence_share` |
| 3a (ii) valence-CONSERVING share + charge-granted budget | **DEFAULT since 2026-09-19** | `-gfnff.rev_share_form delivered\|conserving` |
| 3a (ii) donor rule for the conserving budget | **DEFAULT ON since 2026-09-19** (new) | `-gfnff.rev_share_donor_rule` |
| 3a (ii) hydrogen keeps one valence | default on since 2026-09-18; **a no-op under `conserving`** (H's cap is 0 by element there) | `-gfnff.rev_budget_fix_h` |
| 3a (iii) well form MG, curvature-pinned | default 2026-09-19 to 2026-09-22, **superseded by `mg3`**; still available | `-gfnff.rev_well_form gauss\|mg\|erfmorse` |
| 3a (iii) step 2, free curvature + r0 re-solve | **delivered 2026-09-20, OPT-IN, available but not preferred** — class-A rms 22.15 -> 15.83, dev k -158 -> -44, median \|b - b_r2SCAN-3c\| 0.025 -> 0.006 A; guard 1.0439 -> 1.0543. `mg3` is equal-or-better on every row at the same guard cost, so `mg2` is kept for attribution only | `-gfnff.rev_well_form mg2` |
| 3b bond-order-resolved well table | **DEFAULT 2026-09-22 to 2026-12-01** (delivered 2026-09-20 as opt-in; since Dec 1, 2026 the revgfnff preset b1s uses `strength`, `-gfnff.rev_preset b0` keeps mg3) — class-A rms 22.15 -> **13.22**, dev D_e -14.32 -> **-6.86**, median \|b - b_r2SCAN-3c\| 0.0246 -> **0.0044** A, class D dE_MAD 5.152 -> **4.555** and grad_RMS 14.428 -> **11.313**, rkt06 2.3788 -> **2.2665**; cost: guard 1.0439 -> 1.0547 (+0.011 kcal/mol) and equilibrium shift 0.0063 -> 0.0212 A (towards the reference). Keyed on the CONTINUOUS order `1 + pibo*(both sp ? 2 : 1)`, no discrete switch. The smoothness objection was retired by package 11 (11 700 paired-replicate trajectories, 780/arm/dt: `mg2` and `mg3` NOT distinguishable from `mg` at any dt) | `-gfnff.rev_well_form mg3` |

**Superseded 2026-09-19 night**: the paragraph below described this as an unattributed
"interaction" between the two flips. It was a 20-cell sampling artefact. Over 130 cells
`gauss+conserving` ALONE reaches 1071.3 kJ/mol and T_max 46601 K on `c2h6/T2000_f7`, a cell
outside the 20-cell grid and worse than the shipped default's 800.1/28392 — the tail belongs to
`conserving`, `mg` only changes how often the configuration is visited (27 vs 16 of 130 cells
above 100 kJ/step). Mechanism: a transient geminal H2 gets a quarter of its well under
`conserving` where the delivered rule gives exactly 0, so a normally-forbidden configuration
becomes cheap. The jump itself is a RESOLUTION failure, not a discontinuity: the transition
window is fixed in bond order, hence only ~2 MD steps wide in distance for a hot H-H pair at
2000 K; halving `dt` collapses it (800.1 -> 38.7 kJ/mol, T_max 28392 -> 5579 K on the worst 20-cell
example). No source defect found — this is a design tension between the conserving share and a
fixed-width transition window, characterized in full in `REV_GFNFF_STAGE3A.md` section 2.1, with
five costed options none of which is built. **Shipped mitigation (2026-09-20, zero cost, no
default changed)**: `SimpleMD` warns once at run start when react-mode MD uses
`rev_share_form conserving` with a time step above the measured safe point — see STAGE3A.md
section 2.2. The structural fix (the transition window in distance, not bond order) stays
deferred until a real run needs a larger time step and hits the warning.
**Re-derived in TRUE femtoseconds (2026-09, package 10)**: every time above is in the old scale
and must be multiplied by **1.9516144** (the MD time-step unit fix, `AIChangelog`) — the
"dt 0.25 -> 0.125" collapse was really 0.488 -> 0.244 fs. Re-measured over all 130 cells at the
same physical exposure, the warning threshold is now **0.0625 fs** (median per-step |dEpot| /
cells above 100 kJ/mol: 51.8 / 25 at true 0.5 fs, 27.5 / 11 at 0.25, 13.1 / 10 at 0.125,
6.3 / 0 at 0.0625). `rev_dt_cap`'s 0.25 default is now a genuine 0.25 fs, which halves every
robust tail statistic for free but still sits above the safe point, so the warning still fires
for a plain react run; the default was left unchanged for the operator to decide.

Original (2026-09-19, kept for the numbers): the two flips looked better than the old default on
the 20-cell grid's event COUNT (487 -> 271 steps >= 50 kJ/mol) and worse on its TAIL (per-step max
391 -> 800 kJ/mol, rebuild dE_jump max 48.6 -> 190.9 with 5 events >= 50 where both single flips
had 0, T_max 8306 -> 28392 K). Each flip alone LOOKED better than both together
(gauss+conserving 216.6 / 72 / 21.3 on the 20-cell grid; mg+delivered 396.9 / 458 / 49.7) — this
comparison is what the 130-cell measurement above shows to be incomplete, not wrong on the cells
it covered. Hard swaps stay 0 of 583 in every arm.

### The smoothness falsifier — two numbers per arm, always with the rebuild count and T_max

The `dE_jump` statistic alone is NOT a smoothness measure: the 2026-09-15 runaway carried no
topology event at all, so every jump statistic booked 0.0 while the potential moved 2.6 kJ/mol per
*step*. Since then an arm is reported as:

  (a) **max abs(Epot(t+dt) - Epot(t))** over adjacent steps, intervals containing a `REACT rebuild`
      line excluded, together with the count >= 50 kJ/mol — from runs with `-md.print_frequency 1`;
  (b) **hard swaps**: `begin_form`/`begin_break` lines with `s >= 0.99`, over all `begin_*`
      (needs `CURCUMA_VERB=3`);
  (c) the old max abs(`dE_jump`) and its count >= 50 kJ/mol, kept for continuity.

### The grid has 20 live cells, not 22

`{c2h6, ch3nh2, ch4_H} x {1000, 2000 K} x {frames 0, 8, 16}` plus `ch4_H` frames 5 and 10 at both
temperatures. `ch4_H.xyz` holds 15 frames, so `ch4_H/T1000_f16` and `ch4_H/T2000_f16` exit with
rc = 1 and an empty log — they never ran. Every "22-cell" statement before 2026-09-18 is n = 20.
5 ps, dt 0.25 fs, CSVR coupling 10, seed 42, `-threads 1` (a react trajectory amplifies one ulp).
Default arm since the 2026-09-19 flips (`mg` + `conserving`): **1169 rebuilds, per-step max
800.1 kJ/mol, 271 events >= 50, 0 of 583 hard swaps, max dE_jump 190.9 with 5 events >= 50,
T_max 28392 K.** The pre-flip default (`gauss` + `delivered`) was 1186 / 391.4 / 487 / 0 of 591 /
48.6 / 0 / 8306 K; see the interaction note in the status section above.

## The valence-share design question — parked 2026-09-14

Stage 3a (ii) exposes a conflict that parameter work cannot settle, so it is recorded rather than
tuned away. The share must **vanish** when a second bond competes for one valence (that is the
exchange transition state, and it takes the `rkt06` path rms from 15.79 to **2.71** kcal/mol);
"how many bonds does this atom have" must **not** come from a distance count (GFN-FF's perception
calls 1.867 A F...F a bond — BF4- at a realistic B-F distance costs **+569.7** kcal/mol, falling to
+27.5 once the contacts leave the switch's range); and it must **not** switch discretely (the
1.20-1.30 r_eq band is where the exchange transition states live). A discrete count satisfies two of
the three, a distance weight the third. Current status of the three requirements:

| requirement | status |
|---|---|
| exact for hypervalent equilibria | NH4+/H3O+/ClO4- fixed, **BF4- not** |
| exact (c = 1) at ordinary equilibria | met, bit-identical |
| smooth under a topology event | **not met**: max \|dE_jump\| 10.7 -> **479.4** kJ/mol, 0 -> 4 events >= 50 kJ |

**The underlying question**: is a term-weight switch the right carrier for "which bonds exist" at
all? Every smooth quantity in GFN-FF is a function of distance, so any threshold on it is a hidden
switch, and the model has no bond-existence variable — ReaxFF and the bond-order literature do. The
adjacent repulsion blend asks the same question ("is this pair bonded?") and hands the H-H pair to
the non-bonded branch at 1.6 r_eq.

**Written up for the operator as an open question, with the acceptance criteria an answer must
meet**: `~/Nextcloud/Obsidan/Wissen/Offene Fragen/Valenzanteil im reaktiven GFN-FF - was ist ein
Bindungszustand.md` (linked from `Projekte/curcuma rev-gfnff.md`). One cheap test may halve it first
— whether the **settled** weight in the valence sum fixes hypervalency *and* smoothness together
(valfix iteration 2, 2026-09-14).

**Post-r0-fix attribution (2026-09-13, `test_cases/revgfnff/_log/OUTLIER_STATUS.md`)**, measured
after stage 3a (i) on the remaining X-H residuals at 1.6 r_eq. The per-term decomposition, not
the well-shape table, is what assigns the owner:

| bond | 1.6 residual | owner | mechanism -> which stage |
|---|---:|---|---|
| HC-H (HCN) | +19.3 | Bond | D_e +8 % too deep **and** r90 -19 % too narrow; the model rises faster -> **well form (iii)** |
| H-H | +16.3 | Bond **+ RepulsionNonbonded +13.5** (zero in every other mode) | the rev repulsion blend has already handed the pair to the non-bonded branch at 1.6 r_eq -> **stage-1 blend, NOT the well** |
| H-F | -10.5 | Bond (+ Coulomb +10.5) | D_e -28 %, k -20 %: too flat and too shallow -> **depth/curvature (iii)** |
| H-Cl | -24.5 | Bond | D_e -43 %, k -49 %, r50 +22 %; identical in react/rtopo/fast, i.e. the static fc, not the r0 fix -> **depth/curvature (iii)** |
| C-H | +5.9 | Bond | D_e -12 % yet the bond term is +9.2 above the reference: two errors of opposite sign cancelling only partly -> **well form (iii)** |
| O-H | -2.2 | Bond/Coulomb | the 1.6 number itself is fine; the failure is later - the react bond drop at ~1.9 r_eq truncates the well (D_e 58.2 vs 121.5) -> **tail + join radius**, part of the (iii) package |
| N-H | +7.9 | Bond | curvature/width at 1.6 plus the same bond drop at ~2.0 r_eq -> **(iii)** |

So **(iii) owns five of the seven outright and contributes to the other two**; the exceptions are
the H-H repulsion blend (a stage-1 switch, to be looked at separately) and the join radius, which
the review already predicted must move out (~2.6x) once the tail is real - and which `c_ij` is
what makes safe. Two riders for (iii): it must fix the *depth* as well as the width (H-Cl -43 %,
H-F -28 %, O-H -52 %), and its acceptance must be judged on the break side (see the polyatomic
jump corpus).

**Protocol caveat, quantified**: the react and fast columns depend on which frame seeded the
bond graph - `-batch_reuse_topology true` takes it from frame 0, and a scan whose frame 0 is
already stretched does not perceive the pair as a bond at all, moving the energy by 18-117
kcal/mol. The kept-topology (r_eq-seeded) number is the lower one and is the one a bond-stretch
scan means to measure; the fresh column agrees with the other protocol. This is the
stale-`*.topo.json` hazard of Known Issue #11, quantified.

- [ ] Parameter groups bond -> repulsion -> angle -> torsion -> charge, L2 to the defaults,
      guards (conformers <= 1.6, NCI <= 10, MOR41 reaction MAD <= 70, S30L-CI not worse than
      gfnff), held-out 20 % of WP2 plus BHDIV10 and INV24.

## Water, ions and hydrogen bonds (Nov 9-13, 2026): status, results, open items

AI-generated, machine-tested, not human production tested. Detail per item in `docs/REV_GFNFF_TODO.md` #19-#33,
`docs/REV_GFNFF_HB_COOPERATIVITY.md`, `docs/REV_GFNFF_ANION_HB.md` (sections 1-9), `docs/REV_GFNFF_STAGE3A.md` 2.3.1,
`docs/REV_GFNFF_SUGAR_HB.md`, `docs/REV_GFNFF_SUGAR_TORSION.md`, `docs/SUGAR_REFERENCE_SET.md`. All numbers: n = reactions or
structures as stated, one binary, MAD in kcal/mol against GMTKN55 references, `-cache_topology false`.

### Defaults in `revgfnff` now (`gfnff` stays bitwise)

| switch | value | effect | source |
|---|---|---|---|
| periodic cell | static topology, orthorhombic (feature/bulk merged, `beb0a378`) | box 432 H2O runs; react mode and `sqe` with a cell are refused | `11a5b765` |
| `rev_well_table` | `v3` (H-O row keyed on the oxygen environment) | liquid density 1.078 -> 1.011 (n = 3 seeds) | `cd0f2313` |
| `hb_coop_term` | `auto` = on | adjacent-H-bond cooperativity, strength weighted | `a6a27bed`, `811d3156` |
| GPU (`-gpu cuda`) | `revgfnff` runs as host/device hybrid (`rev_gpu_hybrid` true, M1, static topology, no react/cell/SQE); plain `gfnff` rechnet `ensemble`-geladene Mehrfragmentsysteme mit einer Platzierung selbst | 16 structures 13-1296 atoms CPU = GPU to 1.1e-11 Eh (agent); my merged-state check 7 structures revgfnff and 4 gfnff (charged, no fallback) dE = 0 to 8 digits; 1.57x at 1296 atoms, slower than the CPU below ~300 atoms | `75b3651f`, `3249881c`, merge `9d0f3547` |
| `rev_cation_nonbonded` + `rev_cation_wall born` (A 2.8) + `rev_cation_induction_k 1.1` | on (Nov 15, operator decision); also on the GPU through plain `gfnff` + explicit switch + `frag_charge_model reference` (E_int GPU = CPU, max 3.7e-14 Eh; docs section 13) | Na(H2O)6 E_int -3.7 -> -103.1 (ref -108.2), CHB6 52.73 -> 2.41 (6); MD: old default unstable (Mg2+ falls apart in < 3.1 ps), switches on stable (n = 4); metal-free sets bitwise | 37f0a850 + default flip |
| `rev_share_metal_pairs` | `false` (Nov 14, operator decision) | M(H2O)6 E_int +537 -> -3.7 (Na+), AL2X6 140.19 -> 58.63 (6), ALK8 115.05 -> 60.55 (8, gfnff 59.09); metal-free sets unchanged | f7592af3 + default flip |
| `hb_coop_k_dd_q` | `auto` = 1.66 (Nov 13, operator decision; 0 for gfnff) | H3O+ 7.81 -> 6.08 (n = 5); 2964 further energies (19 sets) bitwise | Nov 13 |
| `hb_qassist` | `auto` = on (Nov 12) | ion-water two-body assist: OH- 36.89 -> 12.75 (n = 7), H3O+ 11.36 -> 7.81 (n = 5), AHB21 14.40 -> 11.08 (n = 21) | `3faa6a48` |
| `cache_topology` | registered PARAM | `-cache_topology false` works flat | `9d23c7fe` |
| GPU | `rev_enabled` in the CPU-only list | silent plain-GFN-FF on the GPU fixed | `aeda783c` |

### Opt-in switches (default off, bitwise with the switch off)

| switch | gain (n) | catch | where |
|---|---|---|---|
| `charge_groups metal_ions` (alone) | CHB6 52.73 -> 23.02 (6); held-out n = 9: 46.3 -> 24.5, 7/9 better | Na+/K+(H2O)4 worse; M-L bond term left | merged `dfe9796a` |
| `charge_groups ionpairs` (+ `ionpair_aromatic`) | IL16 71.24 -> 19.56 (16) | WATER27_027 +33.6 -> +114.1 (shared proton) | earlier |
| `ion_q2_k` | IL16 19.56 -> 7.13 at k = 2.74 (16) | one constant per ion pair; leave-one-out 7.66 against 5.13 for a plain constant | merged `109352b3` |
| `coulomb_14_oo_scale` | sugar test MAD 2.21 -> 1.94 at 0.9 (n = 171) | UPU23 +0.19, SCONF no gain; refused in a cell when the class is occupied | merged Nov 13 (opt-in, default 1.0) |
| `rev_tors_occo_gauche`, `rev_tors_anomeric` | none that carries | anomeric k comes out against the effect | merged Nov 13 as INACTIVE opt-in code |
| `rev_oxonium_angle_r0/_f2`, `rev_oxonium_cn_scale` | H3O+ 7.81 -> 5.51 (5), with `hb_coop_k_dd_q` 3.92; monomer 7.27 -> 0.12 kcal/mol | fit on one molecule (n = 1); WATER27_027 +10.9; barrier too high | merged |
| `rev_sqe_group_pairs_only` | sqe(kappa 0) = eeq on all 5384 energies (max 4.4e-6 Eh) | earlier operator decision against a default (BH76_anionic 62 -> 76) | merged `8ec9f313` |

### Results of the three Fable work packages of Nov 13

- **SQE defects and charged-cell traps (TODO #32, merged `8ec9f313`):** sqe(kappa 0) != eeq at OH-...H2O is Known Issue #17 (a pass-2 bond moves 0.62 e across the constraint-group border), cured by `rev_sqe_group_pairs_only`; `rev_sqe_virtual_pairs` acts only in merged ensemble corners (not a defect); real bug fixed: `fragVariant()` dropped the `gfnff` sub-object, so `rev_sqe_kappa_*` never reached the charged multi-fragment variants. With kappa working, a global kappa 0.25/0.5/1.0 (H, O, N, C) worsens neutral water (5.77 -> 27.7 / 38.7 / 48.9, n = 14), the guards (1.39 -> 1.92 / 2.19 / 2.41, n = 294) and IL16 (71.2 -> 110.8 / 147.7 / 186.9, n = 16); only CHB6 (-> 33.6 at 1.0), WATER27_027 (-> 1.30 at 1.0, n = 1) and SCONF (-> 1.15) gain. **SQE does not solve the EEQ problems at present.** Also: a warning for `reference` charge placement away from atom 1, averaged ion-term diagnostics.
- **O1 sugar ring torsion (TODO #33, data merged `6a660c38`, code on a branch):** the 1C4 error (-4.9 kcal/mol, n = 58/46) is Coulomb -4.3, non-bonded repulsion -3.2, H-bond -1.7, dispersion -1.1, the dihedral works against it (+2.1); two torsion terms fitted on train n = 174 do not carry (SCONF 1.78 -> 1.90, anomeric term wrong sign, worse in leave-one-sugar-out). 2-Methoxytetrahydropyran reproduces the sugar errors without hydroxyl (exo-anomeric rotamer 3.1 too high, ax/eq 2.4 too axial). 15 new r2SCAN-3c model geometries in the structure library.
- **GPU (Nov 15, 2026, operator request "revgfnff soll auch auf der GPU funktionieren"; `docs/REV_GFNFF_GPU.md`, `docs/FRAG_CHARGE_MODEL.md` "GPU", TODO #36):** M1 done; next step named by the agent: the over-coordination term on the CPU thread pool (about a day, estimate: GPU 2.4x, CPU revgfnff 1.3x), a GPU kernel for it (M2) about 2.9x; not tested: ROCm, Vulkan, multi-GPU, `-opt`, MD longer than 1 ps. Time per MD step (4 threads, n = 3): 24 atoms 0.26x, 197 0.77x, 325 0.95x, 1296 1.57x.
- **E_over on the CPU thread pool (Nov 15, 2026, TODO #37, `docs/REV_GFNFF_GPU.md` section 5, merged):** the over-coordination energy was serial (8.3 ms at 1296 atoms); now 1.30 ms at 8 threads (6.4x), 1.66 ms at 4 threads (n = 5, agent); bitwise at one thread (my check: energy and gradient md5 identical on 5 structures, revgfnff and gfnff); MD step with a cell, 1296 atoms, 4 threads, n = 3: 56.5 -> 41.9 ms (1.35x, my measurement; agent without cell 28.1 -> 20.9 ms); GPU hybrid 26.5 -> 19.3 ms (agent; the RTX 5080 was shared with a foreign job, the agent's calculation for a free GPU is about 2.6x, not measured). Next bottlenecks: repulsion with the blend and bonded terms (2.9 ms), H-bond detection (1.8 ms); a GPU kernel for E_over (M2) hardly pays now. Not checked: FD of the virial with threads.
- **GPU M3 (Nov 15, 2026, TODO #38, `docs/REV_GFNFF_GPU.md` section 6, merged `dcdcae13`):** repulsion blend kernel on the device (`rev_gpu_repulsion` true; false = M1 hybrid, bitwise equal in 16/16 per agent); CPU against GPU at 16 structures (13-1296 atoms, charge -1 to +2) |dE| <= 7.1e-12 Eh, |dg| <= 1.05e-13 Eh/A, FD 6.2e-11 (agent; my check after the merge: 7 structures revgfnff GPU = CPU to 8 digits, CPU path 922 of 922 bitwise, CLI tests `cli_gfnff_gpu_06_*` 2 of 2). MD step, 4 threads, n = 3, shared GPU (35-100 % foreign load, plain gfnff on the GPU 4.1 instead of ~1.5 ms): 1296 atoms M1 18.6 -> M3 16.4 ms (1.14x, plan 3.5 ms saved, 2.2 ms measured), CPU revgfnff 20.8 ms; below 300 atoms the hybrid stays 3-6x slower than the CPU (325 atoms 5.6 against 2.5 ms, 197 5.6 against 1.9, 66 2.3 against 0.38): recommendation (nothing built): `-gpu` for revgfnff only from about 1000 atoms; crossover between 325 and 1296 not located (needs an unshared GPU). Not built: (b) bonded terms and (c) device H-bond detection (measured 0.4 to 0.9 ms each; the host needs the full H-bond list for hbcoop/hbq); host time left at 1296 atoms: H-bond CN of X-H 1.8, hbcoop/hbq lists 1.3, E_over 0.9-2.2, host H-bond detection 1.4, bonded 0.4 ms.
- **GPU with a periodic cell (Nov 15, 2026, TODO #39, `docs/REV_GFNFF_GPU.md` section 7, merged `aa67de75`):** `revgfnff` now runs inside the periodic GPU hybrid (`-gfnff.gpu_periodic true`, still opt-in; without it a cell goes to the CPU). Three fixes in the hybrid host part: Ewald self/background terms were added twice, the D4 tail was added on the host although it is a device term, and `-compute_pressure` printed -77187 bar against 917 bar on the CPU without an error (now it stops with the same 'no atomic virial' message as gfnff). Checks: 9 orthorhombic boxes (192-2592 atoms), 36 of 36 CPU = GPU to 1.65e-11 Eh / 1.5e-13 Eh/A (agent); my check: 1296-atom box with cell, gfnff and revgfnff GPU = CPU to 8 digits without fallback, pressure refused, CPU path 922 of 922 bitwise, CLI tests `cli_gfnff_gpu_06_*`/`07_*` 3 of 3. MD step with a cell, 4 threads, n = 3, GPU shared: 1296 atoms gfnff 45.4 -> 30.7 ms (1.48x), revgfnff 52.3 -> 41.8 ms (1.25x); 2592 atoms gfnff 1.57x, revgfnff 1.16x. The GPU step is mostly host work: host EEQ 24.8 of 30.0 ms (4 threads; 10.9 of 13.3 ms at 16 threads), Ewald 2.7 ms, device < 1 ms. Pressure and NPT stay on the CPU (no virial on the GPU: ~800 lines for at most 1.2-1.6x; EEQ + Ewald on the GPU > 1500 lines, estimated 5-10x, not measured). Recommendation of the agent: keep `gpu_periodic` opt-in (a default would break `-compute_pressure -gpu`, which works today through the CPU fallback), run the water-box density work on the CPU with more cores.
- **CPU thread scaling (Nov 16, 2026, TODO #40, `docs/CPU_THREAD_SCALING.md`, merged `ac19c392`):** the collapse at 32 threads was a code defect: in the EEQ solver (PCG preconditioner) every iteration started an OpenMP team with `-threads` threads whose threads then spin and block the pool threads (agent: gdb 262 calls in 30 steps, `OMP_WAIT_POLICY=passive` EEQ 73 -> 5.4 ms). Fixed without changing the summation order; also HB coordination numbers and the hbcoop filter now parallel, accumulator reset per thread, false sharing removed in 4 list builders, `reduce` timer fixed. My measurement (1296 atoms, MD, alternating old/new, n = 3): without a cell gfnff 32 threads 65.5 -> 10.9 ms (6.0x), revgfnff 68.4 -> 13.2 ms (5.2x); 16 threads gfnff 1.24x, revgfnff 1.18x; 8 threads 1.15x / 1.18x; with a cell (periodic EEQ takes another path) 1.03x-1.19x (4-32 threads), no collapse before either. Bitwise old/new at 1, 4 and 16 threads on 5 structures x gfnff/revgfnff (energy and gradient md5, 30 of 30); ctest 141 of 148 (the known 7); CUDA hybrid and CLI GPU tests unchanged. The 25 % target at 8-16 threads was not reached (best 22-24 % for gfnff at 16 threads, agent). Remaining: partition imbalance (5.9 instead of 4.8 ms at 8 threads), EEQ 2.3 ms, HB re-detection 1.3 ms; at 6200 atoms EEQ 72 of 189 ms. Not done: dynamic partitioning (at most ~8 % at 8 threads, not bitwise to HEAD), thread count by system size, capping `-threads` at the 16 physical cores (SMT: the same work costs 32 -> 50 ms of CPU sum). Open: one FD component of 6.8e-5 Eh/A at revgfnff on the 1296-atom water box (identical in HEAD, not investigated).
- **Box MD on the GPU (Nov 16, 2026, TODO #41, `docs/REV_GFNFF_GPU.md` section 8, merged `63915c1e`; plugin ABI 8 -> 9):** S1 built: the atomic virial on the device (13 kernel variants), Ewald and rev virial on the host, the device follows cell changes; `-compute_pressure`, Berendsen and C-rescale now run with `-gpu cuda -gfnff.gpu_periodic true` for gfnff and revgfnff (no refusal any more). Agent: virial GPU = CPU within 4e-11 relative (40 of 40 cases), 200-step NPT CPU = GPU in every printed digit (11 of 11), CPU path bitwise to HEAD 0 of 90; my check after the merge: 50-step Berendsen NPT on the 1296-atom box, gfnff and revgfnff, Epot/Ekin/Etot/T identical in every printed digit CPU against GPU, no fallback; CPU path bitwise (30 of 30), ctest 141 of 148 (the known 7). NPT step (1296 atoms, 4 threads, agent): gfnff 49.6 -> 35.1 ms, revgfnff 60.6 -> 50.1 ms. S2 partly: the reciprocal Ewald sum on the device behind `-gfnff.gpu_ewald_recip` (default off; charges within 6.4e-14 e, PCG iteration counts equal, virial within 5.6e-11): measured 1.20x against the estimated 1.7x (1296 atoms, 4 threads 29.3 -> 24.4 ms, 2592 atoms 75.9 -> 59.3 ms), slower at 16 threads (16.2 -> 18.8 ms): the device needs ~0.66 ms per operator call, double precision on the RTX 5080 (1/64) limits it. The GPU step at 1296 atoms is 26-27 ms, of which 21.1 host EEQ (6 PCG iterations, 7 operator calls 11.7 ms, 88 % of their time in the reciprocal sum), 2.3-2.4 host Ewald, < 0.6 device; the Ewald sum is classical (no FFT). Option (a), the rest of the EEQ on the device (~1500 lines), only planned; the 5-10x estimate needs it and the weak FP64 of consumer cards sets the limit. S3: 5 ps revgfnff NPT, n = 2 seeds, mean density (2.5-5 ps) GPU 1.0209/1.0326 against CPU 1.0238/1.0246 g/cm3: below the CPU seed spread (0.015), consistent, no density claim. Recommendation of the agent: keep `gpu_ewald_recip` off, take S1; `gpu_periodic` as default still the operator's decision.
- **H3O+ monomer (TODO #34, `docs/REV_GFNFF_OXONIUM.md`, merged opt-in):** H3O+ is planar because the Coulomb repulsion of the three +0.515 e hydrogens (7.7 kcal/mol) beats the generic 109.5 degree angle term (4.1; the reference has no rule for O with three bonds, no inversion term), and r(O-H) is 1.025 A because of the CN-dependent bond radius (cnfak_O 0.305 against N 0.098). Opt-in `-gfnff.rev_oxonium_angle_r0 104`, `_angle_f2 0.7`, `rev_oxonium_cn_scale 0.32`: H3O+ 337 degrees / 0.989 A (reference 335 / 0.981), monomer error 7.27 -> 0.12 kcal/mol (n = 1 fit; hold-out CH3OH2+, EtOH2+ angles 334 / 332 against 336 / 333), WATER27 H3O+ 7.81 -> 5.51 and with `hb_coop_k_dd_q 1.66` 6.08 -> 3.92 (n = 5, my re-measurement); cost: WATER27_027 33.59 -> 44.53 (n = 1), inversion barrier 3.9 instead of 1.9; all other sets bitwise (n = 607 structures, 5 change). Open: inversion term for O+, rule for the Zundel centre, q_H against reference charges.

### Liquid water (432 H2O, v3, `hb_qassist` on, 3 seeds per group, last 10 ps; Weg 1, operator Nov 14, 2026)

| group | lists | NPT before | density g/cm3 | g_OO min A | coordination | K7 |
|---|---|---|---|---|---|---|
| CT | every 10 steps | 20 ps | 1.0112 +- 0.0198 | 3.325 | 4.83 | 0 of 3 |
| F1 | every step | 20 ps | 1.0078 +- 0.0151 | 3.325 | 4.83 | 0 of 3 |
| F2 | every step | 40 ps | 1.0157 +- 0.0040 | 3.292 | 4.73 | 0 of 3 |
| G (continuation of F2, +60 ps, lists every 10 steps, velocities redrawn) | every 10 steps | 40 + 40 ps | 1.0148 +- 0.0147 | 3.358 | 4.98 | 0 of 3 |

- **Density estimate: 1.0113 +- 0.0049 g/cm3 (standard error, standard deviation 0.0148, n = 9 independent trajectories: CT, F1, G; F2 is in the G chain and not counted twice), +1.4 % against 0.997, about 3 standard errors above it; K4 "good" (< 2 %).** The reference value 0.997 is from memory (Versuchsplan K4), not yet checked against the CRC handbook.
- **Correction (Nov 14, 2026):** the statement of Nov 13 that the seed spread shrinks with longer equilibration is refuted: after 60 more ps the spread is back at 0.0147 (F2: 0.0040, n = 3); the density fluctuates by 0.01 to 0.02 over tens of ps in a 432-molecule box. The slight rise of the density in all three F2 production windows is not continued in G (-0.018, +0.012, +0.004 over 10 ps). g_OO minimum and coordination move between F2 and G by more than the spread inside a group; no claim from n = 3.
- `hb_qassist` is bitwise inactive in neutral liquid water; the HB list interval does not shift the density beyond the spread (CT against F1, n = 3); every-step lists cost a factor 4 in time (4.5 against 17 ps/h).
- **K7 is met in 0 of 12 runs** (CT, F1, F2, G); part (c) (Epot trend, revision 2 of the Versuchsplan: |slope| x 20 ps < 2 SE_block) fails in 11 of 12. With the observed fluctuations it is practically not satisfiable for this box; the density is therefore reported as a mean over many trajectories with its standard error, not as a validated equilibrium run. A re-formulated K7(c) (trend over the whole production, block bootstrap) would be a post-hoc "Revision 3" of the Versuchsplan and is not decided; a larger box (864, 3456) is the other route.

### Checks done for the new defaults

Bitwise `gfnff` and `revgfnff` with switches off (7 + 36 + 469 cases); FD gradient and virial of `hb_qassist`, `ion_q2_k` in a
cell with an ion (n = 2 systems, `gfnff_hb_qassist_cell`, `gfnff_ion_q2`); NVE drift of ion droplets (n = 4 seeds, 122-124
atoms: no switch effect, drift from the HB list interval); GPU parity (RTX 5080, sm_120: counted CPU fallback for the new terms, strict stops);
ctest labels `gfnff|rev|react|pbc|hb` 139 of 146 (7 CLI tests call the stale `release/curcuma`).

### Open items, in the order of expected benefit

1. **Liquid water validity:** K7 not met in 0 of 12 runs, (c) practically unsatisfiable at 432 H2O; density 1.0113 +- 0.0049 (n = 9) reported as a multi-trajectory mean (Weg 1). Open: Revision 3 of K7(c) or a larger box.
2. **Sugars:** next measurements named in TODO #33 (OMe rotation scans of both anomers, 1,3-diaxial O...O, term dump of BATM/repulsion/Coulomb at the acetal unit, BATM of the reference gfnff). The H-bond and torsion levers are exhausted (O2, C2, O1).
3. **Ion-pair gap IL16 (+20 kcal/mol):** no single component (HF level 2/3, correlation 1/3 of n = 4); dispersion at most 2.5; `ion_q2_k` is only a constant. Nothing to build without a larger decomposition.
4. **Charge model:** a kappa that acts only on pairs across a fragment border (not on neutral bonds) is the one untested SQE variant; `rev_sqe_group_pairs_only` as default is an operator decision (BH76_anionic 62 -> 76).
5. **Metals (TODO #35, valence share fixed Nov 14; open: Na/K(H2O)6 Coulomb +67 and Mg2+ free EEQ -264 are gfnff's own, ALK8 1.5 over gfnff, MB16-43 mixed), H3O+ inversion barrier and Zundel centre, F-...H2O (+17), shared-proton dimers (FHF-, ClHCl-, H5O2+, AHB21_003/008: revgfnff -84/-68 against gfnff -27/-33):** core parameters and the pass-1 topology.
6. **IL16 230/231 eeq first-call charges (TODO #32, also `gfnff`).**
7. Not tested anywhere: ion in a water box, triclinic cells, NPT with an ion, ROCm/Vulkan, a neutral metal system on the GPU.

### Decisions pending (operator)

Decided Nov 13, 2026 (operator, on the briefing of that day): `hb_coop_k_dd_q` default `auto` (done); `coulomb_14_oo_scale`, the two sugar torsion switches (INACTIVE), `ion_q2_k`, `rev_oxonium_*`, `ionpairs`, `rev_sqe_group_pairs_only`: opt-in, merged and documented, to be made defaults only when the data base supports it; `ion_q2_k` stays allowed under `gfnff` (value 0 = off); `hb_twobody` (branch `feature/hb-twobody-term`, experiment, superseded by `hb_coop_term` and `hb_qassist`) not merged. `charge_groups metal_ions` as default: checked Nov 13, not ready (Ca2+ fails the criteria; Mg2+ and alkali re-judge after the `rev_share_metal_pairs` default of Nov 14: the M(H2O)6 repulsion was a valence-share defect, TODO #35, `docs/REV_GFNFF_ANION_HB.md` sections 10 and 11); stale `release/` build for the CLI tests (needs `make` in `release/`, operator's call).

## WP6 - Delta-ML

- [ ] Merge `feature/delta-ml` only once the rev surface is continuous (WP3 accepted), the WP2
      data are in the layout the KRR loader reads, batch SP exists, and a held-out test shows
      rev+Delta below rev alone.

## Validation matrix (run at every WP close)

| set | `gfnff` must stay | `revgfnff` target |
|---|---|---|
| MOR41 vs pprcht | MAD 0.00052 | reaction MAD vs DLPNO <= 70 |
| GMTKN55 conformers | 1.49 | <= 1.6 |
| GMTKN55 NCI / charged NCI | 7.76 / 38.9 | <= 8 / <= 38.9 |
| GMTKN55 barriers (194) | 42.9 baseline | stage 1: BH76 H-transfer >= 30 % better; stage 2: PX13 < 2x reference; stage 3: MAD < 10 |
| S30L-CI vs xtb | 0.386 | association energies not worse than gfnff |
| react baseline (20 runs) | numbers of 2026-09-11 | dE_jump median < 1 kJ/mol, refractory 0 without churn, NVE dt^2 |
| ctest labels gfnff, react, rev | green | green |
