# Valence equalisation for bond strengths in revgfnff: design note and offline test (RWP-Q F1.18, Dec 13, 2026)

🤖 AI-generated, ⚙️ the offline test is machine-run; nothing in `src/` changed, no build, no curcuma run, no ORCA. Human review pending.
Script: `test_cases/revgfnff_q2b_evb/f118_valence.py` (`.json`, `.out`). Context: [Q2A](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md)
F1.4-F1.17, [neighbour-effect note](REV_GFNFF_NEIGHBOUR_EFFECT_DESIGN_2026-12-12.md), [roadmap, parked valence share](REV_GFNFF_ROADMAP.md).

## 1. The idea (operator, Dec 13, 2026)

The EEQ `A q = b` with the total-charge constraint is a constrained least-squares problem. Analogously: bond orders b_ij
(symmetric, zero diagonal) from a valence balance sum_j b_ij = V_i with element parameters, solved linearly with Lagrange multipliers
(bond-valence model after Brown, valence equalisation); force constants k_ij ~ b_ij, so a substituent acts beyond its own bond. Motivation:
the anion PA error is mostly a too strong substituent dependence of the model PA (F1.15: err rises by +29 kcal/mol per heavy neighbour of
the site, n = 31; F1.10 A': Coulomb largest term, bond term second, r +0.93 (N) and +0.73 (P) with the error).

## 2. Inventory: what already makes a bond strength depend on more than its own pair

Paths under `src/core/energy_calculators/ff_methods/`; GM = `gfnff_method.cpp`, FWG = `ff_workspace_gfnff.cpp`, HS = `huckel_solver.cpp`.
Lines from a read-only sweep (Sonnet agent), five spot-checked (GM:9203, GM:8618-8640, FWG:4488-4493, FWG:4067, HS:34, GM:4952).

| quantity | code | depends on | reach |
|---|---|---|---|
| bond force constant k = -(p_i p_j bstrength fqq ringf fheavy fpi fxh fcn) | GM:8112 `getGFNFFBondParameters`, assembled GM:9203 | see rows below; set once per topology | per pair |
| fqq = 1 + 0.047 logistic(-15 * 70 qa_i qa_j) | GM:8618-8670 | Phase-1 topology charges qa of the two ends | qa from a global EEQ solve: nonlocal input, local formula |
| Hückel pi bond order pibo -> fpi, pi_shift of r0 | HS:34 `calculatePiBondOrders` (diag. HS:333-363 with q*hueckelp3; nelpi HS:127-133), into k at GM:8895-8940 | pi topology, qa, pi electron count (ipis) | whole pi system (diagonalisation): nonlocal, pi atoms only |
| bstrength (hybridisation table), fxh, ringf | GM:8487-8518, 8716-8781, 8695-8712 | topology flags | local |
| fcn = 1/(1 + 0.007 nb^2) per atom, heavy-heavy only | GM:8791-8830 | bonded degree of both ends | first shell |
| r0 (CN, EN polynomial, pibo shift, X-H shift) | GM:8277-8406 | CN, pibo, hybridisation | as above |
| continuous bond order b(r) = 1/2 (1 + erf(k (r - R)/R)) | `rev_bond_order.h`:50-58; `rev_bo_*` gfnff.h:439-451 | distance only | pair |
| well order key 1 + pibo (x2 if both sp), [1, 3] | GM:4952 `continuousBondOrder` | pibo | via pibo |
| WELL depth, `rev_well_form strength` (pi, ring3/4, Pauling dchi term) | GM:12525-12830 (EN table GM:12547, dchi GM:12615-12619), FWG:3479 `prepareWellForms`; PARAM gfnff.h:468-477 | pibo, ring size, element EN | pair |
| valence share, conserving: f_i = min(1, Val_i/S_i), c_ij = f_i f_j | FWG:4067 `prepareConservingShare`, caps FWG:3819, into the well FWG:440-447; gfnff.h:437, 488-490 | sum of term weights of atom i | first shell |
| over-coordination E = sum_i p_i softplus(s_i - val_i - shift)^2 | FWG:4370 `calcOverCoordination`, energy FWG:4488-4493, val_i FWG:4347-4369; gfnff.h:435, 443-444, 502-503 | narrow bond order bo2 of all list pairs | first shell (second with `rev_over_partner_weight`) |
| fading well (broken bond weighted by w) | FWG:557-575, 648-650; gfnff.h:526; `rev_vb_bond_dissoc` gfnff.h:370 | distance | pair |
| `rev_pi_excess_electron` (off) | GM:19768, per bond GM:12794 | component charge | component |

On deprotonation the remaining bonds at the site change k through fqq (new qa everywhere), fpi/pi_shift (new Hückel solve with one
more pi electron where the site is in a pi system), fcn (one neighbour fewer at the site) and re-perceived hybridisation flags.
None of these solves a system over the whole sigma bond graph; the Hückel solve is the only graph solve and it sees pi atoms only.
Not checked line by line: the body of FWG:4067-4346 and the bond_param element table (GM:8190-8204). Model bond term A- minus HA (from `f110_esp_followup.json`, `aprime_rows`, b2, md5 a8c2bedf, not
recomputed): dT_Bond = T(HA) - T(A-) per anion pair in the `.out` table; within element its span is 25.8 (S) to 71.3 (P) kcal/mol and
its within-element correlation with the PA error is +0.73 (n = 31). dT_Bond contains the X-H bond formed in HA (element-specific, but
hybridisation-dependent within an element) and the response of every other bond; the logs carry no per-bond split, so which bonds
carry the spread is open.

## 3. Formulation

Graph: candidate pairs e = (i, j) with a smooth weight w_e(r) in [0, 1] (the stage-1 continuous bond order, `rev_bo*`). Unsigned
incidence B (N x E), B_ie = 1 if atom i is in pair e. Element data: valence V_Z (or the GFN-FF `Val`), pair reference b0_e = w_e
b0_{Z_i Z_j}, pair softness s_e = w_e s_{Z_i Z_j}; atom valence hardness kappa_i.

Hard form (the operator's): minimise 1/2 sum_e (b_e - b0_e)^2 / s_e subject to B b = V. Lagrange: b = b0 + S B^T lambda,
(B S B^T) lambda = V - B b0. **B S B^T is the weighted signless Laplacian; it is singular for every bipartite graph** (all acyclic
molecules, all even rings), and the constraint is then solvable only if the valence sums of the two colour classes agree. For
CH3O- they do not (C: 4 against O + 3 H: 5); for a neutral saturated tree they do and b = b0 exactly. The hard form is therefore
not well posed for anions or radicals, which are precisely the target.

Penalty form (the EEQ analogue; used in the test): minimise
E_v(b) = 1/2 sum_e (b_e - b0_e)^2 / s_e + 1/2 sum_i (sum_e B_ie b_e - V_i)^2 / kappa_i
-> (S^-1 + B^T K^-1 B) b = S^-1 b0 + B^T K^-1 V (E x E), or by Woodbury in atom space:
lambda = (K + B S B^T)^-1 (V - B b0), b = b0 + S B^T lambda (N x N, symmetric positive definite, sparse with the bond graph).
Parameters: V_Z and kappa_Z per element, b0 and s per element pair (or by a combination rule of atomic values, which the design rule
of Dec 9 prefers, memory note: no group parameters). Uniform choice of the test: b0 = 1, s = kappa = 1, formal V.

Coupling to the bond term: k_ij -> k_ij (b_ij / b_ij^ref) or a linear energy E_bond,v = sum_e gamma_Z k_e (b_e - b_e^ref).
b_e^ref must be a quantity that equals b_e in every neutral closed-shell equilibrium the bond parameters were fitted on, or the
whole neutral parameterisation shifts (see risks).

Gradient: E depends on r through w_e(r) in b0 and S, and through k_e. With b = M^-1 c, dE/dr = (dE/db)^T M^-1 (dc/dr - dM/dr b);
one adjoint solve M z = dE/db with the same symmetric matrix per step, as for an exact EEQ force with an energy-dependent charge
(F1.3). M is diagonal plus incidence products, so dM/dr has one nonzero per pair.

Cost: one sparse SPD solve of size N (atom form) per energy and one adjoint solve per gradient; with CG and the bond graph
(about 2N nonzeros off the diagonal) this is below the EEQ cost (dense N x N in GFN-FF up to `eeq_ppcg_min_atoms`). GPU: a new
device solve (or the existing PCG kernels with a sparse matrix); first version host-only with a counted fallback, as for every
rev opt-in.

Topology change (react): with b0_e and s_e both proportional to w_e(r), a pair with w = 0 has b_e = 0 and no stiffness, so pairs
enter and leave continuously; b(r) is smooth wherever w is smooth. The equalisation itself never switches. What stays discrete
is the bond list that decides which pairs are candidates (`rev_bo_form`/`rev_bo_break`), the same carrier as today.

Relation to existing terms: the conserving valence share (`rev_share_form conserving`) is the local, inequality-only special case
(an atom that over-claims scales its pairs by min(1, Val/S); an under-claiming atom does nothing). The equalisation redistributes
in both directions and through the graph; it could replace the share and the over-coordination energy (E_v already penalises
sum b > V) but not without re-fitting both. BF4- and the other hypervalent cases stay unsolved unless V_i depends on the charge or
kappa is soft, the same open point as in the parked design.

Compared with the parked design (Sep 14, 2026): the share was parked because three requirements conflict (exact at hypervalent
equilibria, c = 1 at ordinary equilibria, smooth under a topology event) and because the model has no bond-existence variable.
The equalisation gives a continuous bond-existence variable (b_e) and smoothness from w_e; it meets "exact at ordinary equilibria"
only where the formal valences are exactly realisable with b = b0 (B b0 = V, e.g. saturated neutral trees), not for conjugated
molecules and never for the anion. So it trades the switch problem for a reference problem (b_ref), it does not dissolve it.

Risks for neutral sets: every conjugated or strained neutral molecule gets b != b0 (benzene: 1.5 in the uniform model), so any
k ~ b coupling changes neutral energies unless referenced; Hückel pi orders already enter k (double counting); delocalised
anions get large b changes, which is where the PA error is largest (see the sign result below).

## 4. Offline test (pre-registered D1-D7 in the script header, fixed before the first run)

Data: 35 anion pairs (f14, b2, err = curcuma - DLPNO, anion PA = E(HA) - E(A-)), within-element LOO over C, N, O, P, S (n = 31;
halides are singletons), M0 = 28.46 kcal/mol (reproduced). x = gain of the remaining carrier bonds of the site:
x = sum_{j in N(site, A-)} B_ij(A-) - [sum_{j in N(site, HA)} B_ij(HA) - mean B_iH(HA)]. x_dft: Mayer orders of the r2SCAN-3c
Opt+Freq jobs (last Mayer block of `out.log`, ion and neutral at one level; `f16_ref_charges.json` holds PBE0 Mayer for the ions
only, no Wiberg or IAO bond orders exist). x_brown: penalty form above, b0 = 1, s = kappa = 1, formal V (H 1, C 4, N 3, O 2,
S 2, P 3, halogens 1), same V in A- and HA, no fit. Bond graph by distance (1.25 x covalent sum) equals the curcuma bond list of
all 35 ions. Counted tests: 2 (alpha 0.05/2). Pass = LOO-MAD <= 0.85 M0 AND permutation p < 0.025 (20000 within element)
AND beta < 0 (D6: DFT bonds gain, the bond term does not follow, model anion under-stabilised).

(a) DFT bond orders A- vs HA (x_dft):

| series | x_dft (n = 1 each) | per bond (ion / HA, Mayer) |
|---|---|---|
| NH2- -> CH3NH- -> (CH3)2N- | +0.09, +0.22, +0.34 | N-C 1.13 / 0.92 (CH3NH-), 1.12 / 0.95 ((CH3)2N-) |
| OH- -> CH3O- -> CH3COO- | +0.09, +0.30, +0.73 | O-C 1.21 / 0.91 (CH3O-), 1.76 / 1.04 (CH3COO-) |

Over the whole set x_dft is not systematic in n_heavy: within-element r(x_dft, n_heavy) = +0.13, pooled slope +0.071 per
n_heavy (n = 31). It is dominated by acceptor conjugation (NCO- +0.82, PhO- +0.87); sp and sp2 carbanions lose order (CN- -0.43,
HCC- -0.40, C6H5- -0.32).

(b) Counted tests (b2 anions, n = 31 LOO):

| x | r(x, n_heavy) | r(x, dT_Bond) | r(x, err) | beta (kcal/mol per unit) | LOO-MAD | /M0 | p | pass |
|---|---|---|---|---|---|---|---|---|
| x_dft (Mayer) | +0.13 | +0.23 | +0.42 | +48 | 28.5 | 1.000 | 0.165 | no (all three) |
| x_brown | +0.39 | +0.34 | +0.62 | +404 | 24.7 | 0.867 | 0.0056 | no (ratio, sign) |
| n_heavy S1 (F1.15, reference) | 1 | -0.10 | | +29.0 | 25.7 | 0.902 | 0.0088 | no |

Within-element r(x_dft, x_brown) = +0.12 (n = 31): the uniform Brown model does not reproduce the DFT bond-order response. Its
correlation with the error is therefore not the DFT mechanism; it is a topology count of conjugation and of the number of bonds
over which the free valence spreads (post hoc reading, not tested). Best of k = 2 is x_brown.

Post hoc, not counted: both x carry beta > 0, the opposite of D6. Where the anion's bonds gain order (DFT or model graph), the model
already over-stabilises the anion. A term k_ij ~ b_ij with the physical sign deepens those bonds further in A- and would enlarge the
error; with the sign needed by the data it would penalise bond strengthening, which has no physical reading. Consistent with this,
the model bond term difference already rises with the error (r(dT_Bond, err) = +0.73) but hardly with the DFT bond-order gain
(r +0.23): the bond term over-responds in the wrong species rather than under-responds.

## 5. Recommendation

No opt-in build of the valence equalisation for the PA error. Reasons: (1) both pre-set tests fail, the DFT one on all criteria;
(2) the sign argument says a physically signed k ~ b coupling enlarges the error; (3) the hard Lagrange form is infeasible on
bipartite graphs, the penalty form needs a reference b_ref that the neutral fit would have to supply (a full re-fit of k).
If the idea is pursued for reactivity instead (smooth bond existence, replacement of the share and E_over), that is a separate
question, to be judged on the share requirements of the roadmap (BF4-, rkt06, jump statistics), not on the PA data.

Next step proposed (cheap, offline plus single points with the frozen binary, not done here): split dT_Bond per bond and per factor
of the force constant (which input moves the anion's bonds: topology charges, pi orders, hybridisation) for the 31 anions, to find
the term that over-responds. A gate for any later opt-in stays as in F1.12/F1.16 (PA change >= 20 with ratio >= 3 to the weighted
sentinel change, 406 sentinel reactions), followed by a hold-out as in F1.15/F1.17.

## Errors, assumptions, after-the-fact choices

- D2 picks the first of symmetry-equivalent neutral sites (5 species); D3 counts a pair missing from Mayer's > 0.1 list as 0.
- dT_Bond includes the X-H bond formed in HA; no per-bond energies were available, so "bond term over-responds" is an inference.
- Mayer orders at r2SCAN-3c/def2-mTZVPP are a scheme, not an observable; no second scheme (Wiberg, IAO) was available for A- and HA.
- The reading of section 4 (sign, "over-responds") and the next step are post hoc. n = 31 LOO, 5 elements, one conformer each.
