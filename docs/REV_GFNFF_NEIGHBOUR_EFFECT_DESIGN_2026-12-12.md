# Neighbour effects in the GFN-FF EEQ: inventory and a smooth pair-based design (Dec 12, 2026)

AI-generated (🤖), design and reading only, no src change, no fit. Operator idea: bring the neighbour effects that GFN-FF already
has as switches (dxi, dgam, cnf, itag, N-pi test) into the model in a smooth, atom- and element-pair-based form (design rule of
Dec 9, 2026: parameters per atom (element, valence state, charge state) or per element pair, never per group of >= 3 atoms).
Background: [Q2A F1.4-F1.14](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md); the anion PA error is mainly an over-large substituent
dependence of the model PA (NH2- -> (CH3)2N- model +121 vs DLPNO +7 kcal/mol, OH- -> CH3O- +48 vs +6).
Evidence for section 1: code lines below, three new single points with the frozen binary `/tmp/curcuma_frozen_f113`
(md5 a8c2bedf, `-method revgfnff -verbosity 3`, CH3NH-, (CH3)2N-, CH3COO-) and the verbosity-3 logs of F1.10 stage A'
(`test_cases/revgfnff_q2b_evb/f110_sp/`, same md5, 109 structures, read only). Paths: `eeq_solver.cpp` and `gfnff_method.cpp`
in `src/core/energy_calculators/ff_methods/`.

## 1. Inventory: neighbour rules in the EEQ

Phase 1 (topology charges qa, `EEQSolver::calculateTopologyCharges`, eeq_solver.cpp:3334ff) uses bond-graph distances (Dijkstra,
3497-3525, zero coupling between fragments). Phase 2 (`calculateFinalCharges`, 3976ff; GFNFF side gfnff_method.cpp:2460-2500)
uses geometric distances. qa feeds dgam, alpeeq, the bond-term fqq and the HB/D4 charge factors; q2 feeds the Coulomb energy.

| quantity | rule (trigger) | phase | form | code |
|---|---|---|---|---|
| chi | -chi_Z + cnf_Z sqrt(min(n_nb, 4.4)), n_nb = integer neighbour count | 1 | step in n_nb | eeq_solver.cpp:3405-3422 |
| chi | -chi_Z + dxi + cnf_Z sqrt(CN), CN fractional (geometric) | 2 | smooth in x, gradient via TERM 1b | eeq_solver.cpp:4040-4045, 4586; ff_workspace.cpp:1093, 1228ff |
| chi | transition metal +0.09 (imetal = 2) | 1 only | element switch | eeq_solver.cpp:3438-3441 |
| chi (dxi) | B: +0.015 per H neighbour | 1+2 | count | eeq_solver.cpp:5450-5454 |
| chi (dxi) | C with nn = 2 and itag = 1 (angle < 150 deg at set-up, qa < -0.4 override, aryne rule): -0.15 | 1+2 | switch | 5463-5502; itag gfnff_method.cpp:2038, 14390ff |
| chi (dxi) | O, nn = 1, pi, bonded to pi N (nitro): +0.05 | 1+2 | switch | 5520-5529 |
| chi (dxi) | O, nn = 1, bonded to C with nn = 1 (free CO): +0.15 (the C-side block 5504-5513 only sets a label) | 1+2 | switch | 5531-5541 |
| chi (dxi) | O with nn = 2 and nh = 2 (water): -0.02 | 1+2 | switch | 5543-5548 |
| chi (dxi) | O and S: -0.005 per H neighbour; +0.005 nn if nn > 2 | 1+2 | count | 5550-5560, 5564-5575 |
| chi (dxi) | Cl/Br/I with nn > 1: -0.021 nn (no metal neighbour), +0.05 nn (metal neighbour) | 1+2 | count | 5579-5593 |
| chi (H) | amide H (H on amide N with exactly one sp3 C): -0.02 | 2 only | switch | gfnff_method.cpp:2495-2498; eeq_solver.cpp:5935-5966 |
| gam (dgam) | dgam = ff * qa; ff: H -0.08, B -0.05, C sp3 -0.27 / sp2 -0.45 / sp -0.34, N -0.13, "pi" N -0.14, amide N -0.16, O sp3 -0.15 / unsat. -0.08, F +0.10, Z > 10 -0.02 (Br -0.11, I -0.07), metals -0.08 / -0.9, noble gas 0 | 2 only | linear in qa, ff a switch on (element, hyb) | eeq_solver.cpp:5614-5711 |
| gam (N "pi") | i < npiall (index test, reference bug), opt-in `dgam_pi_membership` tests the atom | 2 only | atom-order dependent | 5658-5666; gfnff_method.cpp:1008-1010; gfnff.h:658 |
| gam (amide N) | N pi, hyb 3, exactly one pi C neighbour that has exactly one terminal pi O | 2 only | switch | eeq_solver.cpp:5860-5933 |
| alpha | alpeeq = (alp_Z + ff qa)^2; ff: C +0.09, N -0.21, group 6 -0.03, group 7 +0.50, TM -0.1, main-group metal +0.3 | 2 only | linear in qa, element switch | gfnff_method.cpp:17440-17494 |
| pi flag | topology `is_pi` (port of gfnff_ini.f90:312-336) preferred; inference fallback | - | switch | eeq_solver.cpp:5811-5858 |

- All dxi/dgam/alpeeq rules depend on integer topology and qa only, so at fixed topology they are constants in x; the only smooth
  geometric neighbour term is cnf_Z sqrt(CN) in Phase 2. No rule depends on the neighbour's chi or hardness.
- `GFNFF::calculateDgam` (gfnff_method.cpp:11616) has no caller (grep of `src/`): dead-code candidate, not touched here.
- Sign convention (checked against `f112_runner.corrected`, E += d(chi) * sum q): chieeq = -chi + dxi, E_lin = -q.x, so a positive
  dxi lowers the effective electronegativity and dE/d(dxi_i) = -q2_i; dE/d(dgam_i) = q2_i^2 / 2.

**Which rules fire for the 64 species (F1.10 A' logs, all 109 structures).** dxi: O-H -0.005 (OH-, HOO-, all neutral alcohols/acids),
water -0.02 (H2O, H3O+ neutral side), nitro +0.05 (NO2- / HNO2), S-H -0.005 (SH- and the thiols), O-nn/S-nn (H3O+, R-OH2+, H3S+,
R-SH2+), polyvalent halogen (H2Cl+, H2Br+, CH3ClH+, CH3BrH+), free CO (CO, neutral of HCO+) and a carbene tag on the C6H5- anion
(dxi -0.15; cause not checked, presumably qa of the anionic C above the -0.4 override). No dxi rule fires on any N, C or P anion
or on the amines. dgam factor at the site atom (dgam / qa): C anions -0.34 / -0.45 by hyb, **N anions -0.14 (NH2-, N3-, HC(O)NH-, NCO-)
vs -0.13 (CH3NH-, (CH3)2N-): the index test, not chemistry**, O anions -0.08 in all 7 (terminal O = unsaturated) vs O -0.15 in
neutral sp3 O and the oxonium ions, S/P -0.02, F +0.10, Cl -0.02, Br -0.11, I -0.07.

**The six series species (single points; term energy at fixed q2, kcal/mol, contribution to PA = E(HA) - E(A-)).**

| species | dxi ion / neutral | site ff | 1/2 sum dgam q2^2 (ion, neutral) | -q2.dxi (ion, neutral) | sum of both in PA |
|---|---|---|---|---|---|
| NH2- / NH3 | 0 / 0 | -0.14 | 29.0, 5.2 | 0, 0 | -23.8 |
| CH3NH- / CH3NH2 | 0 / 0 | -0.13 | 11.2, 2.2 | 0, 0 | -9.0 |
| (CH3)2N- / (CH3)2NH | 0 / 0 | -0.13 | 4.7, 0.9 | 0, 0 | -3.9 |
| OH- / H2O | O -0.005 / O -0.03 | -0.08 | 20.9, 8.9 | -3.0, -11.7 | -20.7 |
| CH3O- / CH3OH | 0 / O -0.005 | -0.08 | 7.4, 4.1 | 0, -1.5 | -4.8 |
| CH3COO- / CH3COOH | 0 / O -0.005 | -0.08 | 5.0, -0.8 | 0, -1.5 | -7.4 |

- For the N series no switch rule acts on chi; the substituent effect is plain EEQ plus the charge-dependent hardness dgam.
- The existing rules **amplify** the series: NH2- -> (CH3)2N- +19.9, NH2- -> CH3NH- +14.8, OH- -> CH3O- +15.9 kcal/mol, same sign as
  the error (+121 / +76 / +48). dgam = ff qa with ff < 0 hardens a localised anion centre most. These are term energies at fixed
  charges (n = 1 pair each), not the counterfactual "rule removed" (re-solving the charges would shrink them; not computed).

## 2. Design: smooth pair-based neighbour terms

Let b_ij be a bond weight: integer topology (1 if bonded) or continuous (the GFN-FF CN counting function of the pair, or the
revgfnff continuous bond order in react mode). Three candidate forms, all Phase 2 only (see 2.2):

- **D1 inductive chi shift**: dxi_i += a sum_j b_ij (chi_j - chi_i), chi = the element chi_eeq table. Antisymmetric per bond
  (dxi_i + dxi_j = 0 for b_ij = b_ji), zero for homonuclear bonds; one global parameter a.
- **D2 neighbour hardness**: dgam_i += b sum_j b_ij (J_j - J_i) with J_Z = gam_Z + sqrt(2/pi)/alp_Z (alp unsquared; the positive
  diagonal A_ii of f15; gam_eeq alone is negative for H, -0.448). One global parameter b. Energy 1/2 deta_i q_i^2: acts through q^2, so it
  separates charge states more than D1 (neutral C-H: |q2| <~ 0.1; anion methyl H: q2 about -0.1 to -0.16, Vermutung from qa).
- **D3 charge-dependent hardness per atom** (alternative): gam_i(q) = gam_i + dgam_i + kappa_Z q_i, i.e. a third-order term
  1/3 kappa q^3 in the Phase-2 functional. Allowed (element x charge state). Needs a nonlinear Phase-2 solve (Newton, 2-4
  linear solves); stays variational. **Cheaper precursor D3'**: rescale the existing ff factors of dgam and alpeeq per element
  (they are already a charge-dependent hardness, evaluated at qa; Phase 2 only; not varied in F1.12, which changed chi, gam,
  alpha, cnf only). Section 1 shows this channel already moves the series by 15-20 kcal/mol.

General pair form: eps(Z_i, Z_j), eta(Z_i, Z_j) per ordered element pair. For H, C, N, O, F, P, S, Cl, Br, I (10 elements): 45 unordered
heteropairs, 90 ordered (asymmetric), 100 with homopairs, per quantity; 180-200 for dxi plus dgam. With 4-7 species per element
(and F1.5 M6 already data-limited with pair constants) this is a group table in disguise; D1/D2 replace it by 2 global parameters
(a, b), D3' by <= 10 (element) or 2 (one global scale on all dgam ff, one on all alpeeq ff).

### 2.1 Smoothness and gradients

- Integer b_ij: dxi/dgam are constants at fixed topology (like all present rules); the gradient needs nothing new, because
  Phase-2 q minimise the Coulomb functional under the fragment constraints: dE/dx = dE/dx at fixed q (Hellmann-Feynman). Steps
  only at topology events, as now (react mode blends corners).
- Continuous b_ij(R): extra gradient sum_i [-q2_i d(dxi_i)/dR + 1/2 q2_i^2 d(dgam_i)/dR], a pair chain rule like TERM 1b of
  cnf sqrt(CN); **no adjoint solve**, since q2 is stationary. Needs CPU postProcess and GPU kernels (CUDA, ROCm) and the FD gate.
- D3 (true gam(q)): variational, Hellmann-Feynman holds; the cost is the nonlinear solve, and uniqueness for large kappa.
- Phase 1: putting the term into Phase 1 changes qa and with it fqq (bond term, second-largest PA contributor in F1.10 A',
  r +0.73..+0.93 for C, N, P), dgam, alpeeq, HB/D4 factors. Phase 1 is not variational for the total energy: integer b_ij is fine
  (topology-only), continuous b_ij would need an adjoint. Test Phase 2 first; Phase 1 only as a second, integer-only variant.
- Hellmann-Feynman assumes no other energy term reads q2 under the b2 preset (D4 and hbq use qa per ff_methods/CLAUDE.md):
  Vermutung, to be confirmed by the FD gate of T2.

### 2.2 Relation to the present rules and effect on neutrals

- Add, do not replace: the switch rules are the port (fidelity default) and replacing them changes every set. D1/D2 come on top,
  opt-in, revgfnff only. A later variant could drop the O-H/S-H/water dxi counts, which D1 partly covers (O-H: a (chi_H - chi_O) < 0).
- Every molecule with heteronuclear bonds changes its q2 (all 52 sets); pure hydrocarbons only through C-H (chi_C - chi_H = 0.085,
  J difference larger). D1 is a bond-charge-increment-like polarisation: it shifts q2 along every polar bond, also in neutrals;
  hence the sentinel cost will be D1's main risk. D2 is quadratic in q2 and should spare neutral sets more (Vermutung, untested).

## 3. Test plan (no code first)

**(a) What `-gfnff.param_json` can do.** It changes element tables only (chi, gam, alpha, cnf). D1, D2, D3' cannot be expressed
with it (D1 is a pair sum; dgam/alpeeq ff factors are literals in eeq_solver.cpp:5646-5705 and gfnff_method.cpp:17457-17489).
Opt-in for T2 (after a passed gate only): PARAMs `eeq_nb_induct` (Bool), `eeq_nb_a`, `eeq_nb_b` (Double) in gfnff.h with the
constructor fallbacks; forward to EEQSolver as `dgam_pi_membership` is (gfnff_method.cpp:1008-1010); add the increments in
`calculateDxi`/`calculateDgam` behind a phase flag (the Phase-1 call at eeq_solver.cpp:3394 must not get them); the topology-cache
fingerprint (gfnff_method.cpp:5995-5999). Integer b_ij: about 60-100 lines in 4 files (estimate). Seam: the solver recomputes
dxi/dgam (eeq_solver.cpp:4016, 4036) while the Coulomb energy and the GPU read `TopologyInfo::dxi/dgam` (via
`calculateDxiFull`/`calculateDgamFull`, gfnff_method.cpp:15005-15035) - both must carry the increment, else the F1.12 defect class
recurs. ctests: bitwise with the switch off, FD gate of the full surface, solver energy = Coulomb term. Continuous b_ij: 200+ lines incl. GPU.

**(b) Offline Jacobian (Phase 2 only, exact first order, no code change).** By Hellmann-Feynman:
- D1: dE/da = -sum_i q2_i sum_j b_ij (chi_j - chi_i); D2: dE/db = 1/2 sum_i q2_i^2 sum_j b_ij (J_j - J_i);
- D3' (dgam scale lambda_Z): dE/dlambda_Z = 1/2 sum_{i in Z} ff_i qa_i q2_i^2; alpeeq scale: 1/2 q2^T (dA/dlambda) q2 from the
  geometry (A_ij = erf(r / sqrt(alpeeq_i + alpeeq_j)) / r and the sqrt(2/pi)/sqrt(alpeeq_i) diagonal, alpeeq squared).
- Data: per-atom q1, q2, CN from `-gfnff.dump_charges` for the 797 structures of F1.12 (109 PA + 688 sentinel; F1.12 kept only
  per-element sums, so one base pass of 797 single points is needed - a run series, operator decision) plus the bond list (not in
  the dump: geometric criterion offline, or a small dump extension, which is a code change).
- Second order: re-solve the Phase-2 system in numpy with the rebuilt A (f110 machinery, exact for <= 10 atoms) at the gate step
  for the 6 series pairs; curvature |e+ + e- - 2 e0| / |e+ - e-| <= 0.5, else the linear gate is not trusted.
- Gate (pre-set, as F1.12): a direction in (a, b) (and separately in the D3' columns) with Schonungsgrad dPA / (20 dN) >= 3
  and centred PA RMS change >= 20 kcal/mol, at ||u|| fixed before the run, Br/I-dominated directions blind; sentinels AHB21, CHB6,
  IL16, PA26, PArel, BH76, W4-11, S66, PCONF21, SCONF weighted to their RMS change. Additional pre-set series criterion: the
  N series NH2- -> (CH3)2N- must shrink by >= 40 kcal/mol in the gate direction (target <= 40 of 121, F1.11).
- Stop: 0 passing directions -> D1/D2 closed, no code; required |a| or |b| giving |dxi| or |dgam| > 0.45 (3x the largest present
  rule, 0.15) -> stop as unphysical; curvature > 0.5 -> stop or second-order gate only.
- Hold-out: the 14 new anions of F1.15 (docs/REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md - **not present on Dec 10, 2026**); fit of
  a, b (C2) only after the pre-registration exists and only on the 64; hold-out MAD must beat M0 there.

**(c) Effort and risks.** (b) is Python on dumps: about one day plus the 797-run pass. T2 code: one day incl. ctests (integer b_ij).
Risks: D1 shifts neutral polarities (F1.12: chi directions cost every set); 2 global parameters may be too rigid for 5 elements whose
errors scale differently; Hellmann-Feynman fails if another term reads q2; bond list offline vs GFN-FF topology mismatch;
n = 4-7 species per element, one geometry, gas phase.

## 4. Recommendation

- **Do not build the opt-in term now (no).** The offline Jacobian (b) decides at zero code cost and exactly to first order for all
  Phase-2-only forms; building first would repeat F1.11/F1.12 at higher cost. Build T2 only if a direction passes the gate.
- **Run D3' first** among the forms: section 1 shows the existing charge-dependent hardness (dgam ff) already pushes the N and O
  series by 15-20 kcal/mol in the wrong direction (n = 1 pair each, term energies), it is element/valence-state based (allowed),
  and F1.12 did not vary it. D1/D2 in the same pass (same dumps).
- **F1.15 step 1**: D3'/D1/D2 offline do not depend on it and can start once the 797 dumps exist. A failed n_heavy model in F1.15
  (ratio > 0.85, F1.10 A1 had 0.90) would lower the prior of D1/D2 with integer b_ij (they are weighted neighbour counts), so
  wait for F1.15 step 1 before any T2 code and before fixing the hold-out; the dipole part of F1.15 is independent.
- Counter-question: what would refute section 1's lead? A re-solve without dgam that leaves the series unchanged (the term energy
  is compensated by charge relaxation); not run here.
