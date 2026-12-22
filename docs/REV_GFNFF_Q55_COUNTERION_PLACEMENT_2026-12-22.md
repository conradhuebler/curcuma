# RWP-Q Q55: charge placement with counter-ions (`-gfnff.frag_charge_counterion`), Dec 22, 2026

AI-generated (Claude), machine-tested only; human review and production testing pending. Energies in kcal/mol, in brackets
kJ/mol; charges in e; every number with its n.

- Branch `feature/revgfnff-counterion-placement` (worktree `/home/conrad/src/curcuma_branches/rev_cp`, from revgfnff `6c4c6ab8`),
  not merged, not pushed. CPU build with the CMake options of `release_m`; binary md5 `5d1bec5f` (not tracked).
- Rule and criteria fixed before the build and before any run of the new code: `test_cases/revgfnff_q55/PREREG.md`
  (commit `48d6114d`, sha256 in `PREREG.sha256`). Scripts `q55_*.py` next to it. Run data under `runs/` (not tracked).
- Task: lever H1 / roadmap step 3 of [REV_GFNFF_FABLE_SYNTHESIS_SOLVENT_CHARGE_2026-12-22.md](REV_GFNFF_FABLE_SYNTHESIS_SOLVENT_CHARGE_2026-12-22.md).

> Follow-up: the SN2 / BH76 defect of section 4.2 is removed in [Q56](REV_GFNFF_Q56_COUNTERION_HOST_GUARD_2026-12-22.md) (host filter and contact guard); the numbers below are the Q55 state.

## 0. Briefing

**Recommendation: keep the switch as an opt-in, do not put it into a preset.** It does what it was built for (free Cl- carries
-1.00 instead of +1.00, 8 of 8 Cl in 4 clusters; chloride ion pairs and S30L-CI improve), but two of the ten criteria fail as
predicted in the pre-registration, and it produces one wrong assignment class that costs BH76.

| Option | Benefit (measured) | Cost (measured) | Risk |
|---|---|---|---|
| A (recommended): opt-in as built, default off | Cl- = -1.00 in 8 of 8 (was +1.00); IL16 71.07 -> 33.89 (297.4 -> 141.8), 6 of 16 pairs move; S30L-CI 8.68 -> 7.41 (36.3 -> 31.0), n = 30; off is bitwise (1950 of 1950 runs) | BH76 26.97 -> 31.28 (112.8 -> 130.9) from 2 SN2 transition states; react MD 5 to 10 times slower in a neutral system with a halide (n = 4 seeds) | the ion-pair state lies 99 to 178 (416 to 744) above the all-neutral state of the same geometry (n = 7 pairs): energies against covalent states are not validated |
| B: A plus a contact guard for X...C (one more build) | removes the SN2 defect (BH76 back to 26.97 expected, not measured) | one session; a window parameter | the guard has to keep H-bonded ion pairs (N...Cl 3.0 A) and reject stretched bonds (C...Cl 2.3 A) |
| C: onium charge groups on top (arm D, emulated with existing switches) | side chain +0.59 to +0.70 (n = 4 clusters), w +3.6 (14.9) against GFN2 +0.76 (n = 6 dimers) | radius picked on the same 6 dimers | result is not monotonic in the radius (w 32.0, 29.2, 3.6, 20.4, 6.4 for r = 1 to 5): boundary artefact, not physics |
| D: nothing | 0 | 0 | Cl- stays +1 in every cationic cluster with a free halide |

**Largest uncertainty:** whether right charges give right ENERGIES. Only charges (K1), association energies of chloride pairs
(IL16 6, S30L-CI 6 systems) and energy conservation (n = 4) were measured; no structure, no solvation energy.

## 1. Cause (analysis before the build, reference binary md5 b7e83126)

`GFNFF::fragEnsembleBlend()` distributes `|Q|` charge units of ONE sign over the EEQ constraint groups and keeps the placements
with the fewest odd-electron groups. In `hoC_cluster_L8` (Q = +2: chain with 4 N-H+, 2 Cl, 40 H2O, 43 fragments) the chain is
closed shell at 0, +2 and +4, Cl0 has 17 electrons, Cl+ 16. Two positive units: (Cl+, Cl+, chain 0) is the only placement
without an odd-electron group; the right one (chain +4, 2 x Cl-) needs both signs and is never enumerated. The energy does not
enter (the log shows 1 corner, 1 variant). The total charge enters only as number and sign of the units.

- 4 clusters (2 hold-out-C clusters of the Q2 task, 2 B clusters of task Q; 336 to 557 atoms): `ensemble` Cl +1.00 in 8 of 8,
  gfnff and revgfnff b2 alike; `reference` Cl 0.00 in 8 of 8.
- Neutral ion pairs R3NH+ Cl- (n = 7): cation 0.00 and Cl 0.00 in 7 of 7; the ensemble is not entered at Q = 0.
- Anion only (Cl- + H2O, Cl- + 6 H2O, Q = -1, n = 2): Cl -1.00, the old rule is right there.
- NaCl: one fragment at 2.36 A; two neutral atoms at 4.0 and 8.0 A (n = 1 each).

## 2. Rule

`-gfnff.frag_charge_counterion true` (PARAM, default false, gfnff and revgfnff). No fitted parameter, no table per group.
Per corner of the ensemble: every one-atom group of F, Cl, Br, I, At is fixed at -1, of Li, Na, K, Rb, Cs, Fr at +1; the
remaining charge Q' = Q - sum goes over the other groups by the unchanged rule; the result is used when its open-shell count is
strictly lower than that of the old placements, where a one-atom group counts as closed shell only with a noble-gas electron
count (Cl+ is then open shell). A tie keeps the old placements. A neutral system enters the ensemble only with the switch and
only when it holds such an atom. Code: `gfnff_frag_charge.cpp` (`counterionCharge`, `counterionRankTerm`, block in the corner
loop), gates in `gfnff_method.cpp`, host-side GPU refusal in `method_factory.cpp`. No new class member; plugin ABI stays 54.

## 3. Criteria

| K | Result | Verdict |
|---|---|---|
| K1a | free Cl -1.0000 in 8 of 8 (4 clusters), gfnff and revgfnff | passed |
| K1b | mean protonated side chain per cluster +0.26 / +0.28 / +0.39 / +0.30 (n = 4 / 6 / 5 / 5 side chains; required >= +0.6), both arms identical | **failed, as predicted** |
| K2a | switch off: 1950 of 1950 runs equal to the reference binary (975 structures x 2 arms) | passed |
| K2b | switch on: 1934 equal, 16 moved (8 structures x 2 arms), all with a halogen and with the rule's log line; 0 failed | passed (but see 4.2) |
| K3 | IL16 71.07 -> 33.89 (rev), 71.62 -> 35.59 (gfnff); PX13, PA26, PArel 0 changed; S30L-CI 8.68 -> 7.41 (rev), 10.46 -> 9.52 (gfnff), n = 30; WATER27 unchanged (0 of 30 structures moved) | passed for the registered sets; BH76 (reported only) gets worse, 4.2 |
| K4 | w = +29.55 (gfnff), +29.56 (revgfnff), n = 6, identical to the switch off and to the reference binary; GFN2 +0.76; mean difference 28.79 (required <= 10) | **failed, as predicted** |
| K5 | max abs(g - g_FD): pair 2.9e-9 / 3.4e-9, cluster 1.0e-8 / 1.2e-8, K7 start 2.1e-8 / 2.9e-8 Eh/A (gfnff / revgfnff; 12 components each; limit 1e-6) | passed |
| K6 | 668 tests selected, 7 failed = the 7 known AlCl3 / plumbane tests, 5 skipped (GPU); new test `cli_gfnff_39_frag_charge_counterion` passes | passed |
| K7 | median abs drift 0.014 (on) against 0.069 (off) kcal/mol/ps; largest Etot step 0.014 against 0.505; n = 4 seeds each, 250 fs | passed |
| K8 | thin (ppcg) against dense (cholesky): abs dE <= 4.2e-12 Eh in 8 of 8 (4 clusters x 2 arms; limit 1e-8) | passed |
| K9 | `-gpu cuda` with the switch: warning "frag_charge_counterion = true is implemented on the CPU only", counted in the fallback summary, gradient dump md5 equal to the CPU run in 4 of 4 (ion pair and `hoC_cluster_L8`, gfnff and revgfnff); control without the switch: the pair runs on the device (dE against CPU 0 and 1.3e-14 Eh); plugin = target `curcuma_cuda` of this branch, ABI 54 | passed |
| K10 | `check_docs.py` exit 1 with 2 errors, both present at `6c4c6ab8` (root CLAUDE.md line 349 over 600 characters; ff_methods/CLAUDE.md 133 lines); 0 new errors, 0 new warnings | **failed by the letter** (exit code), unchanged against the base |

## 4. Details

### 4.1 Charges and energies (K1, `q55_charges.py`)

| Structure (Q, atoms) | Cl off -> on | chain off -> on | side chain mean off -> on | E(on) - E(off) gfnff / revgfnff |
|---|---|---|---|---|
| hoC_cluster_L8 (+2, 336) | +1.00 -> -1.00 (2 Cl) | 0 -> +4 | -0.29 -> +0.26 (n = 4) | -79.1 (-331.0) / -624.4 (-2612.5) |
| hoC_cluster_L12 (+4, 502) | +1.00 -> -1.00 (2 Cl) | +2 -> +6 | -0.14 -> +0.28 (n = 6) | -25.7 (-107.7) / -35.8 (-149.9) |
| B md303 (+3, 557) | +1.00 -> -1.00 (2 Cl) | +1 -> +5 | -0.12 -> +0.39 (n = 5) | -155.6 (-651.0) / -164.0 (-686.3) |
| B md338 (+3, 554) | +1.00 -> -1.00 (2 Cl) | +1 -> +5 | -0.13 -> +0.30 (n = 5) | -99.8 (-417.6) / -109.2 (-456.8) |

- Why K1b fails: the chains alone at their full charge (one fragment, no placement) give +0.17 (n = 4) and +0.20 (n = 6); the
  EEQ spreads the charge over the fragment. The rule restores that state plus the polarisation by the anions. GFN2: about +0.81.
- The -624 of revgfnff on `hoC_cluster_L8` is not a typical value: this placed, unoptimised cluster has a gradient of
  2.3e5 Eh/A on some atom with and without the switch (n = 1 structure, cause not looked at).
- Neutral ion pairs (n = 7): Cl 0.00 -> -1.00 in 7 of 7; the energy RISES by +102.6 to +177.8 (429 to 744) with gfnff and +99.3
  to +174.6 with revgfnff. NaCl at 4.0 / 8.0 A: +121.9 / +162.8 (n = 1 each). GFN-FF energies of different charge states are
  not on one scale (known, `rev_charge_state_ref`); the switch makes this visible wherever an ionic and a neutral description
  of one system are compared. Systems without an isolated halogen or alkali atom: energy unchanged to the last digit.

### 4.2 Moved structures (K2b, `q55_k2.py`; K3 detail, `q55_k3_detail.py`)

| Structure | dE gfnff | dE revgfnff | Assignment | Judgement |
|---|---|---|---|---|
| IL16 008, 148, 187, 202, 212, 227 (Q = 0) | +120.8 to +152.8 | +113.8 to +146.2 | cation +1, Cl -1 | intended; pair error -97 to -137 becomes +9 to +19 (revgfnff), MAD of the 6: 113.9 -> 14.8 |
| BH76 clch3clts (Q = -1) | +117.9 | +46.5 | Cl-, CH3+, Cl- | **wrong**: registered weak spot (ii); barrier error +11.3 -> +57.8 (revgfnff) |
| BH76 fch3fts (Q = -1) | +134.8 | +35.4 | F-, CH3+, F- | **wrong**, same class; +5.7 -> +41.2 |

- BH76 as a set: 26.97 -> 31.28 (revgfnff, +4.31), 48.50 -> 61.79 (gfnff, +13.30), 8 of 76 reactions changed, all through the
  two transition states. BH76 was not among the deciding sets of K3; by rule B (+0.05) it is a violation.
- Cause: parity cannot tell CH3+ (sextet) from an ammonium ion; both are closed shell. The registered candidates hoch3fts and
  W4-11 foof did not move (GFN-FF does not split them).
- A sign guard ("Q' must not change the sign of Q") would catch both, but also rejects an anion-rich cluster (chain +2 with
  3 Cl-), the target case. Not built. The discriminator has to be local: the X...C distance (2.3 A in the transition state,
  3.0 A or more in an ion pair) or a perception of the cation site.
- S30L-CI (`q55_k3_extra.py`): 12 of 90 structures moved (systems 23 to 28, chloride); errors of 23 to 30 off -> on (revgfnff):
  36.5 -> 38.2, 31.8 -> -16.1, -5.0 -> -0.1, -5.0 -> +0.6, 12.8 -> -5.9, 12.5 -> -4.4, 74.9 (unchanged), -11.9 (unchanged);
  29 and 30 (Na+) do not move because GFN-FF bonds Na to its ligands (no isolated atom).

### 4.3 React MD (K7, `q55_k7_md.py`)

H3O+ + Cl- + 30 H2O, 95 atoms, Q = 0, 250 fs NVE, dt 0.125 fs, seeds 42 to 45. Off: the system is neutral, no ensemble, Cl
carries 0 and drifts away (nearest H 2.96 to 5.38 A at the end, n = 4). On: Cl- stays hydrogen bonded (nearest H 2.14 to
2.17 A at the end, minimum 1.98 A; the react topology forms and breaks one H-Cl contact 2 to 3 times per run), no HCl in 250 fs.
Drift per run: off -0.665, +0.075, +0.049, +0.063; on -0.061, +0.003, +0.023, -0.005 kcal/mol/ps. Wall time 5.7 to 6.9 s
(off) against 33.3 to 68.1 s (on). 250 fs and n = 4 say nothing about rare proton transfers to the chloride.

### 4.4 Side finding (existing code, switch off)

`hoC_cluster_L8` without the switch and with `-gpu cuda` ends with "a force, energy or CN contribution was not finite or
outside the fixed-point range" (exit code 1, gfnff and revgfnff, n = 1 structure); the CPU run gives a gradient of
2.3e5 Eh/A on this unoptimised cluster. `B_ab5_md303` runs on the device (-69.04065324 Eh, as on the CPU). Not followed up.

## 5. Arm D (descriptive, existing switches, no build, no criterion)

- Clusters, explicit `charge_groups` file (Cl groups -1, one +1 group per onium N with radius 3 bonds, chain rest 0, waters
  per fragment; `q55_armD.py`): side chain mean gfnff +0.67 / +0.70 / +0.69 / +0.66, revgfnff +0.59 / +0.63 / +0.64 / +0.60
  (n = 4 clusters); radius 2: +0.38 to +0.48. Cl -1.00 in 8 of 8.
- Dimers, `charge_groups auto` (`q55_k4.py`): w by radius 1 to 5, gfnff/ALPB: 32.0, 29.2, 3.6, 20.4, 6.4 (SD 0.7 to 2.1,
  n = 6); revgfnff radius 3: 4.4. Mean difference to GFN2 at radius 3: 2.80. The radius was picked on these 6 dimers
  (in-sample); the clusters did not enter that choice.
- Reading: w is neither a placement nor a simple localisation problem. A +1 group of 5 atoms (r = 1) leaves w at 32; the
  value follows the bond the group boundary cuts. This supports the synthesis report: the coupling belongs to the charge
  model of the new force field, not to a group switch in revgfnff.

## 6. Late decisions (after the pre-registration)

1. K7 start structure: Cl 2.3 A outside the hydrogen farthest from the centroid (rule written in the script before the run).
2. K9: the refusal sits on the host (`method_factory.cpp`), so the switch with `-gpu` is a counted fallback in every run,
   not only where the rule fires. Stricter than registered. Only the plugin target was built (`make curcuma_cuda`, RTX 5080), not a full
   CUDA build; the plugin was put next to a copy of the CPU binary.
3. K3 rule A is read as "status unchanged against the switch off"; PArel misses rule A with and without the switch.
4. A CLI test was added (`test_cases/cli/gfnff/39_frag_charge_counterion`, library structure
   `pdmaema-ab2-h2-water24-cl2.grad-defect`); it is part of the K6 count.
5. The rule was NOT amended after K2b (section 4.2).

## 7. Not tested

Structures and MD beyond 250 fs; Br, I, F as counter-ions beyond the F in fch3fts; alkali cations as isolated atoms (in every
structure here GFN-FF bonds them to their ligands); periodic cells; `frag_charge_s_max` > 1 (window corners with the rule);
`react_frag_heavy_split_blend`; implicit solvent with a counter-ion; GPU device path (refused); radical systems with several
halogens (all-or-nothing rule); the thin EEQ inside the variants was checked by energy only (their solver line is silent);
MOR41, the rest of GMTKN55 and S30L proper; whether `hb_qassist` and `ion_q2_k` now act on the halide.

## 8. Decisions for the operator

1. Keep the switch as opt-in (option A), or drop the branch?
2. Contact guard against X- R+ X- (option B): build it, and with which discriminator (distance window or cation site)?
3. K1b and K4 cannot be met by placement. Follow arm D (onium groups, radius 3, in-sample, not monotonic) or close both
   for revgfnff, as the synthesis report proposes?
4. Ion-pair energy level (+99 to +178 against the neutral description): measure against a reference (amine + HCl) before
   any use in reactive MD?
5. `check_docs.py` fails at the base commit already (2 errors); fix there?
