# RWP-Q Q55: charge placement with counter-ions, pre-registration (Dec 22, 2026)

AI-generated (Claude), not reviewed. Written after the analysis of section 1 (single points with the unchanged reference binary
`test_cases/revgfnff_q51/curcuma_release_m`, md5 b7e83126) and BEFORE any source change and any run of a binary that contains
the rule. sha256 of this file in `PREREG.sha256`. Energies in kcal/mol (kJ/mol = x 4.184), charges in e.

Branch `feature/revgfnff-counterion-placement` (worktree `/home/conrad/src/curcuma_branches/rev_cp`, from revgfnff `6c4c6ab8`).
Source of the task: `docs/REV_GFNFF_FABLE_SYNTHESIS_SOLVENT_CHARGE_2026-12-22.md`, lever H1 / roadmap step 3.

## 1. Analysis before the build (reference binary, no new code)

Scripts `q55_structs.py`, `q55_charges.py`, `q55_k4.py`; structures copied to `runs/structures` (not for commit), sources read only.

1. **Why `ensemble` puts +1.00 on free Cl-.** `fragEnsembleBlend()` (gfnff_frag_charge.cpp) distributes `nq = |Q|` units of ONE
   sign (`unit = sign Q`) over the EEQ constraint groups and keeps the placements of minimum rank; rank = number of groups with
   an odd electron count (+ (G+1) for a group left without electrons). In `hoC_cluster_L8` (Q = +2: chain with 4 N-H+, 2 Cl,
   40 H2O, 43 fragments) the chain is closed shell at 0, +2 and +4 (694 electrons), Cl0 has 17 electrons (odd), Cl+ 16 (even).
   Two positive units: (Cl+, Cl+, chain 0) has rank 0, (chain +2, Cl0, Cl0) rank 2, every water placement rank >= 2. The
   chemically right distribution (chain +4, 2 x Cl-) needs units of both signs and is never enumerated. Log of the run:
   "43 fragments, 0 window contact(s), 1 corner(s), 1 variant(s)". The energy does not enter the choice (rule 1 of the ensemble
   is parity only); the total charge enters as the number and the sign of the units.
2. **Measured** (`runs/charges_base.json`, n = 4 clusters = the 2 hold-out-C clusters of NQ2 and the 2 B clusters of task Q,
   8 free Cl atoms): `ensemble` Cl +1.00 in 8 of 8 (gfnff and revgfnff b2 alike), chain Q - 2; `reference` Cl 0.00 in 8 of 8,
   chain Q. Mean charge of the protonated side chains (Q2 metric, n = 4 / 6 / 5 / 5 side chains): `ensemble` -0.29 / -0.14 /
   -0.12 / -0.13; `reference` -0.02 / +0.07 / +0.13 / +0.08.
3. **Neutral ion pairs** (7 pairs R3NH+ Cl- of NQ2, Q = 0): cation 0.00 and Cl 0.00 in 7 of 7 (the ensemble does not act at
   Q = 0; two neutral fragments). **Anion only** (Cl- + H2O, Cl- + 6 H2O, Q = -1, constructed): Cl -1.00 in 2 of 2 (the old rule
   is right when the ion carries the whole net charge). NaCl at 2.36 A is one fragment; at 4.0 and 8.0 A two neutral atoms.
4. **The side-chain charge is not only a placement question.** The same chains WITHOUT cluster and at their full charge
   (`aux_clu_L8_chain` Q = +4, `aux_clu_L12_chain` Q = +6, single fragment, no placement involved) give a mean protonated
   side-chain charge of +0.17 (n = 4) and +0.20 (n = 6), GFN2 about +0.81: the EEQ spreads the charge over the fragment.
5. **The coupling w is not a placement question either.** The 6 frozen stage-A dimers of task K are single fragments without
   counter-ion. Reproduced: gfnff/ALPB w = +29.55 (SD 0.59, n = 6), revgfnff b2 +29.56. No placement rule acts on them.
6. **Existing switch, no build: `charge_groups auto` (one +1 EEQ group per onium N, radius r bonds)** on the same 6 dimers,
   gfnff/ALPB, w mean (SD) / protonated side chain in pattern 11: r = 1: 32.0 (1.1) / 0.50; r = 2 (default): 29.2 (0.7) / 0.58;
   r = 3: 3.6 (1.0) / 0.74; r = 4: 20.4 (1.1) / 0.49; r = 5: 6.4 (2.1) / 0.89; revgfnff r = 3: 4.4 (1.0). Not monotonic in r: the
   result depends on which bond the group boundary cuts. These numbers were seen before this pre-registration; anything derived
   from them on the same 6 dimers is in-sample.

## 2. Rule (build A, the only build that is registered)

Switch `-gfnff.frag_charge_counterion` (Bool, default false; gfnff and revgfnff; acts only with `frag_charge_model ensemble`
and without active charge groups; in `topology_mode react` only with `react_frag_charge_ensemble`). 0 fitted parameters.

```
for every corner of the ensemble (groups g = 1..G of the corner, total charge Q):
  z(g) = -1  if g is ONE atom of F, Cl, Br, I, At        (one electron short of a noble gas)
       = +1  if g is ONE atom of Li, Na, K, Rb, Cs, Fr   (one electron beyond a noble gas)
       =  0  otherwise                                   (H and every polyatomic group: never pre-assigned)
  I = {g : z(g) != 0};  rest = groups not in I;  Q' = Q - sum_I z(g)
  if I is empty, or rest is empty and Q' != 0:  old rule, unchanged
  P_old = placements of the old rule (|Q| units of sign Q over all groups; Q = 0: every group 0)
  P_new = I fixed at z(g) + placements of the old rule for |Q'| units of sign Q' over the rest (Q' = 0: rest all 0)
  r(p)  = open-shell count of a placement p, atom-aware:
            one-atom group:  0 if its electron count Z - q is 2, 10, 18, 36, 54 or 86, else 1  (+ (G+1) if Z - q <= 0)
            other group:     the old rank term (odd electron count: 1; no electron left: G+1)
  if min r(P_new) < min r(P_old):  use P_new      (strict: a tie keeps the old rule)
  else:                             use P_old
class weights (free-charge score), variants, corner blend, gradient: the existing code, fed with the chosen placements
```

- Q = 0: today the ensemble is skipped. With the switch it is entered when the base fragmentation contains a group with
  z != 0 (otherwise the master energy is returned as before, no extra EEQ solve).
- Element and atom based (element x "isolated atom" x charge state); no fragment class, no group table, no fitted number.
- Off = code path not entered: bitwise equal to the reference binary (K2a).
- Known weak spots, stated before the measurement: (i) all-or-nothing over the ions of a corner (a radical system with several
  halogens is not split into X- and X); (ii) a doubly stretched X...R...X- or a neutral closed-shell X...R with separate
  fragments becomes X- R+ (X-) because parity cannot tell an ammonium from a carbenium ion (candidates by a geometric proxy:
  BH76 clch3clts, fch3fts, hoch3fts; W4-11 foof); (iii) alkaline-earth and molecular ions are left to the old rule;
  (iv) rule 2 of the ensemble (free-charge score) still decides WHICH rest group takes Q'.
- GPU: no device path for the new placements in this build; a run where the rule fires is a counted CPU fallback (K9).

## 3. Criteria (fixed here; arms: `-method gfnff` and `-method revgfnff` (b2), each with the switch, unless stated)

| K | Measurement | Passed if |
|---|---|---|
| K1a | charge of every free Cl (no partner within 1.2 (r_i + r_j)) in the 4 clusters (8 Cl) | each within -1.00 +- 0.01, both arms |
| K1b | mean charge of the protonated side chains per cluster (Q2 metric; n = 4 clusters, 20 side chains) | mean >= +0.6 in each of the 4 clusters, both arms |
| K2a | switch off: 975 scorecard structures x 2 arms, md5 of `-dump_gradient` against the reference binary (`q46_k1_bitwise.py`) | 1950 of 1950 equal |
| K2b | switch on against the reference binary without the switch, same 1950 runs | every structure without an atom of F, Cl, Br, I, Li, Na, K, Rb, Cs equal; every moved structure listed with dE and with the log line of the rule (it fired); a moved structure without that line fails |
| K3 | MAD per set, switch on against off (same new binary): IL16, PX13, PA26, PArel (scorecard, sentinel axis), S30L-CI (30 association energies against `reference_s30lci`), WATER27 (GMTKN55) | each set: MAD(on) <= MAD(off) + 0.05 (rule B), no set changes from "rule A met" to "missed" (MAD <= gfnff + 0.05), and IL16, PA26, PArel: MAD(on) <= MAD(off) + 0.005. The other scorecard sets are reported, not decided |
| K4 | w = E(11) - E(10) - E(01) + E(00), 6 frozen stage-A dimers, ALPB water; GFN2/ALPB per dimer from `results/nachtrag1_sp.json` of task K (mean +0.76) | abs(mean w - mean w_GFN2) <= 10, both arms; per dimer reported |
| K5 | finite-difference gate of the assembled surface, switch on: `pair_Me2EtNHp_Clm` (Q = 0), `hoC_cluster_L8` (Q = +2), the K7 start structure (Q = 0, static topology); 12 Cartesian components each (the 3 of one Cl + 9 seeded), central differences h = 1e-4 A | max abs(g - g_FD) <= 1e-6 Eh/A per structure, both arms |
| K6 | `ctest -R "gfnff|cli_gfnff|struct|unit|hybrid"` in the build of this branch | no failure beyond the 7 known AlCl3/plumbane structure tests |
| K7 | react NVE, H3O+ + Cl- + 30 H2O (Q = 0, 95 atoms: `revgfnff_q7/structs/h3o_w30.xyz` plus one Cl at the surface), Q7 BASE flags, 300 K start velocities, 250 fs, dt 0.125 fs, seeds 42 to 45, switch on against off (n = 4 each) | median abs drift (linear fit of Etot, kcal/mol/ps) on <= off + 1.0, and largest step of Etot between two rows (0.25 fs) on <= off + 0.5 kcal/mol |
| K8 | switch on, 4 clusters: `-gfnff.solve_method ppcg` (thin path forced by `eeq_ppcg_min_atoms 1`) against `cholesky` | abs dE <= 1e-8 Eh in 4 of 4, both arms |
| K9 | `-gpu cuda` with the switch on a structure where the rule fires (n = 2: one cluster, one neutral pair) | counted CPU fallback in the log and energy equal to the CPU run (md5); plugin ABI unchanged (54) unless a member had to be added. Needs a CUDA plugin of this branch; if it cannot be built in this session, K9 is reported as "not measured", not as passed |
| K10 | `scripts/check_docs.py` | exit 0 |

## 4. Predictions (registered with the criteria)

- K1a, K2a, K5, K6, K8, K10: expected to pass. K2b: expected to pass; the proxy list of section 2 (ii) is expected among the moved.
- **K1b: expected to FAIL.** With the chain at its full charge and no placement involved the side chains carry +0.17 / +0.20
  (section 1, item 4); the rule only restores that state. Refutation: a cluster mean >= +0.6.
- **K4: expected to FAIL, w unchanged to the last digit.** The dimers contain no counter-ion and are one fragment; the rule
  cannot act (section 1, item 5). The hypothesis "counter-ion placement lowers w" is then refuted for these structures by
  construction, not by a number.
- K3: IL16 expected to improve for the 6 pairs with a free chloride (proxy), because pair and separated ions then carry the
  same formal charges; direction for PX13, BH76 unknown. K7: unknown (the ensemble is new for a neutral system).

## 5. Descriptive arm D (no build, no criterion, existing switches only)

To tell the operator what WOULD meet K1b and K4: explicit `charge_groups` files written by a script (Cl groups -1, one +1 group
per onium N with radius r = 3 bonds, one rest group) on the 4 clusters, and `charge_groups auto` with radius 3 on the 6 dimers
(already seen, section 1 item 6, in-sample). Reported next to K1b and K4 as "arm D", never as passing a criterion. r = 3 was
picked on the K4 dimers; the 4 clusters are the only data in arm D that did not enter that choice.

## 6. Rules

- No criterion is changed after the first run of the new binary. A late decision is listed as such in the report.
- Every number with its n. One thread per run. Fresh directory per single point, `-gfnff.cache_topology false`.
- No commit on revgfnff, no push. Runs, binaries and copied structures are not committed.
