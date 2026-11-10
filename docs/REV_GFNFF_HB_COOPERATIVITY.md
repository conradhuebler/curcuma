# Cooperative hydrogen bonds in GFN-FF (rev-gfnff): the adjacent-pair term `hb_coop_term` (Nov 10, 2026)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Entry #22 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md);
the water-density experiment is #20. Two implementations exist; the first (multiplicative factor on the HB term,
`hb_cooperativity` / `hb_anticooperativity`, section "Round 1" below) is the **comparison basis**, the second (this
section) is the term: an own energy component like the ATM three-body dispersion, **on by default in `revgfnff`**
(`hb_coop_term auto`), off and bitwise reference in `gfnff`.

## The term

For every pair of donor-bonded hydrogen-bond triples t = A-H...B (cases 2 to 4 of the GFN-FF HB list) that share a
molecule M, one energy contribution

    E_pair = k_motif * F_t F_t' * (L_t L_t')^m * G(theta)

- motifs: **seq** (chain, M accepts t and donates t', A-H...M-H...C), **dd** (M donates both), **aa** (M accepts both);
  three distinct molecules for seq, the same donor or the same acceptor for dd / aa;
- F = w(r_HB) exp(-beta (r_HB - 1.9 A)); w = 1/2 (1 + erf(-27.5 (r - r_cov)/r_cov)), r_cov = 1.78 * 4/3 (r_D3(H) +
  r_D3(B)) (the HB-coordination-number form of GFN-FF, exactly 0 beyond 1.22 r_cov = 2.75 A for O...H, so the term is
  smooth under candidate-list rebuilds); the radial factor exp(-beta dr) carries the distance dependence of the
  three-body energy that w alone does not have;
- L = (1 - cos(A-H...B))/2, the linearity of each bond (1 = straight);
- G = exp(-kappa (cos theta - cos 109.47 deg)^2), theta = angle at M between the two hydrogens of the pair (for dd the
  intramolecular HOH angle, G = 1). **Default kappa = 0**: measured, see the chain scan below.
- Parameters (PARAMs, kcal/mol, 1/A): `hb_coop_k_seq`, `hb_coop_k_dd`, `hb_coop_k_aa`, `hb_coop_beta`,
  `hb_coop_kappa`, `hb_coop_lin_power` (m); `hb_coop_term auto|on|off`. Reported at verbosity 2 as "HB cooperativity",
  `FFEnergyComponents::hbcoop`, `GFNFF::HBCoopEnergy()`, virial component `hbcoop`, gradient component
  `gradientHBCoop()`. Code: `FFWorkspace::buildHBCoopPairs()` (main thread, per evaluation, from the HB list) and
  `calcHBCoopImpl<VIRIAL>` in `ff_workspace_gfnff.cpp`; positions in a frame anchored on M (minimum image), analytic
  gradient of F, L and G, virial by the row contraction of the term (`VirialTermRows`). The HB term, its detection
  and the HB-CN bond modulation are untouched.
- Default mechanism: `hb_coop_term auto` resolves to on when `m_rev_settings.enabled` (method `revgfnff`), off for
  `gfnff`; the hardcoded fallbacks in `GFNFF::GFNFF(const json&)` are the defaults (registry caveat of the rev flags).

### Why this form (measured)

1. Chain trimer angle scan (scan3.py; D-H...M-H...C built from the dataset dimer, third water at r(H...O_M) = 1.95 A,
   rotated so that theta(H_in-O_M-H_own) runs 60 to 180 deg; r2SCAN-3c and gfnff MBE at every point, n = 9 points):
   the reference three-body energy is -0.52 to -0.59 kcal/mol from 75 to 180 deg (-0.31 at 60 deg, where the third
   water touches C), gfnff +0.16 to -0.29: the deficit -0.47 to -0.59 is **independent of theta**. A tetrahedral
   angle factor at the shared molecule (the second hypothesis of #20) is therefore not supported: kappa = 0.
   The angular defects of the two-body HB form (round 1 dimer scans: donor bend too steep, acceptor flap minimum
   off) remain and cannot be addressed by a three-body term, which vanishes on a dimer.
2. The pair energy depends on the bond lengths: compact ring clusters (r_HB 1.7 to 1.8 A) show -1.4 to -1.9 kcal/mol
   per chain pair, the chain scan (1.95 A) -0.55: beta = 1 /A per bond fits best in leave-one-family-out validation
   (beta 0: test rms 0.80, 1: 0.65, 2: 1.00 at m = 1, kappa = 0, data of 84 geometries).
3. Model selection on 98 geometries (LOFO test rms, kcal/mol): m = 1, kappa = 0, beta = 1: 0.61 (train 0.56);
   m = 2: 0.59; m = 0: 0.64; beta = 0: 0.80; beta = 2: 0.71; kappa = 2 would give 0.50 to 0.55 but contradicts the chain
   scan (a factor 2.4 between 60 and 180 deg where the reference varies by 20 %), so it is not used; kappa = 8 (the
   9-cluster fit of the first attempt) gives a wrong angular shape (chain residuals -0.5 to +0.7). Chosen: m = 1,
   kappa = 0, beta = 1 /A, **k_seq = -1.10, k_dd = +0.05, k_aa = +2.34 kcal/mol** (the double-acceptor motif carries the
   anti-cooperativity, the double donor is neutral within the data).

### Fit and validation (r2SCAN-3c only, frozen geometries)

Data: the 10 WATER27 neutral clusters at the dataset geometries (round 1), thermal snapshots from short GFN-FF MD
of every cluster (gen_snapshots.py: 20 each for n = 3, 4, 5 at 200 K; 5 per hexamer and octamer isomer at 150 K;
2 per 20-mer at 100 K, totals only) with a full MBE to third order (monomers, dimers, trimers, full cluster:
2 899 r2SCAN-3c single points, `energies2.json`), and the 9 chain-scan points. Target D = (E3 + E4+)(r2SCAN-3c) -
(E3 + E4+)(gfnff). Fit: linear least squares of (k_seq, k_dd, k_aa) at fixed (m, kappa, beta) on a grid, model
selection by leave-one-family-out (LOFO) test error, families = cluster isomer (all snapshots of one isomer leave
together) and the chain.

Numbers (98 geometries at the time of the fit: 10 dataset clusters, 63 snapshots n = 3-5, 24 hexamer snapshots,
9 chain points; the octamer snapshots were still running and are reported as test data in the TODO entry):

| model | train rms | LOFO test rms | worst family (rms) |
|---|---|---|---|
| off (D itself) | 4.17 | - | octamers 12 |
| **adjacent-pair term** (this) | **0.56** | **0.61** | H2O6c2 ring hexamer 0.89 |
| multiplicative round-1 form, refit (c 0.175, a 0.099) | 1.15 | 1.25 | H2O6c 4.6 at the round-1 values |
| round-1 values c 0.30 / a 0.31 (fitted on the 9 dataset clusters) | 2.60 | - | H2O6c 4.61 |
| round-1 variant B c 0.15 / a 0.16 | 1.51 | - | H2O8s4 6.48 |

Reading: the round-1 factor, fitted on compact minima, does not transfer to thermal geometries (its S/T counts
saturate at w = 1 and carry no distance dependence); the pair term with the radial factor does (LOFO 0.61 against
1.25). Per family (pair term, rms): trimer 0.36, tetramer 0.54, pentamer 0.61, prism 0.12, book 0.71, cage 0.84,
ring hexamer 0.89, octamers 0.35 / 0.81, chain 0.44.

Total binding energies (gfnff - r2SCAN-3c, 89 geometries with a full MBE): off median -2.91 (mean -1.98, max 15.6),
with the term -5.25 (mean -5.53, max 14.6): the thermal snapshots are **over**bound by the two-body part (the dimer
scan of round 1: GFN-FF 0.7 to 0.8 too deep between 2.8 and 3.0 A), which partly compensated the missing many-body
energy; the term removes the compensation. The dataset minima improve (+4.7 ... +15.6 -> about -5 ... +5), the
thermal ones get worse. The two-body error is the next open item, not a scale factor.

### SCONF diagnosis and the strength weighting (Nov 10, 2026)

Finding: with the term, SCONF (sugar conformers, GMTKN55) got worse, revgfnff MAD 1.318 -> 1.777 (+0.46, limit +0.2).
Diagnosis (per-pair dump `CURCUMA_HBCOOP_DUMP=1`): the conformer C1 (the reference minimum) carries two chain pairs of
intramolecular O-H...O-H...O bonds (-1.1 kcal/mol), C3 to C15 one or none, so every C1 -> Cx reaction moves by +0.6 to
+1.1 kcal/mol; GFN-FF already favours C1 by +0.7 to +2.4 against the reference (and against r2SCAN-3c: MAD off 1.24,
on 1.54; r2SCAN-3c itself is within 0.33 of the dataset reference, 17 reactions, 19 structures). The cause is confirmed:
the term rewards the sugar OH chains like water chains. The hypothesis "weaker alcohol bonds in GFN-FF" turned out to be
only half right: the HB kernel's prefactor acidity x basicity x Q_A Q_B is the same for sugar and water oxygens
(acidity 1.5, basicity 0.67, and the charge scaling Q = e^{15 q}/(e^{15 q} + 1) is 0.998 to 1.000 for every O), only the
raw topology charges differ (water O -0.57, alcohol O -0.42, ether O -0.33).

Fix (default): strength weighting of each pair by (s_t s_t')^p with s = acidity_A basicity_B q_A q_B scale / (water
value 0.0877029...), the RAW topology charges, capped at 1 (an OH- acceptor would otherwise reach s = 2 to 3 and
multiply its pairs by 4 to 9: WATER27 31.84 -> 31.98 without the cap, 27.02 with it). Water bonds have s = 1 (p = 1
equals p = 0 to 1e-15, the per-molecule topology charges of a cluster agree to that), alcohol 0.55, ether 0.43, so a
sugar chain pair is scaled by 0.23 to 0.30. PARAMs `hb_coop_strength_power` (p, default 1; 0 = the form before) and
`hb_coop_strength_ref`. A constant per pair, no extra gradient (FD gate on the sugar C1 and OH-(H2O)3 below).

| set (revgfnff, MAD kcal/mol) | n | off | p = 1 (default) | p = 0.5 | p = 0 (before) | p = 0, m = 2 |
|---|---|---|---|---|---|---|
| SCONF | 17 | 1.32 | **1.39** | 1.50 | 1.78 | 1.61 |
| PCONF21 | 18 | 2.03 | 2.03 | 2.04 | 1.97 | 2.02 |
| BUT14DIOL / Amino20x4 / MCONF / ACONF | 64/80/51/15 | 1.64 / 1.71 / 0.57 / 0.20 | same | same | 1.64 / 1.72 / 0.57 / 0.20 | same |
| UPU23 | 23 | 2.81 | 2.81 | 2.81 | 2.77 | 2.78 |
| WATER27 | 27 | 31.84 | **27.02** | 27.10 | 27.22 | 27.40 |
| S66 | 66 | 0.82 | 0.82 | 0.82 | 0.82 | 0.82 |

The rejected alternatives: intramolecular exclusion (= off for every conformer set: SCONF 1.32 but the PCONF21 and UPU23
gains lost, WATER27 as before) and the geometry-only sharpening m = 2 (SCONF 1.61, over the limit). The thermal
water-cluster finding (total binding median -2.9 -> -5.6 kcal/mol, 99 snapshots) is NOT changed by the weighting
(s = 1 for water) nor by m = 2 (median -5.63 both): it is a two-body effect, not fitted here. Water fit unchanged:
many-body rms 0.62 (given parameters) / LOFO 0.68 on the complete snapshot set (99 geometries plus chain).
Liquid test with the final defaults (Nov 10, 432 H2O, protocol as above, seeds 14021/14121/14221, last 10 ps, n = 3):
density 1.0048 / 1.0118 / 1.0054 = 1.007 +- 0.004 g/cm3 (off 1.023 +- 0.010, n = 4; the earlier term batch with the
pre-fit parameters 1.023 +- 0.011: the difference between the two term batches is seed/window scatter, the parameters
differ by <= 0.2 kcal/mol per pair), g_OO first minimum 3.28 / 3.38 / 3.28 A, coordination 4.66 / 5.05 / 4.71, first
maximum 2.85 A (height 3.4), <q> 0.655 +- 0.004, 3.86 H-bonds per molecule, Delta E_pot -11.60 kcal/mol per molecule;
K7 failed on the trend criteria in all three (as in #20). Structure requirement (minimum 3.3 A, coordination 4.7 to 4.9)
met; the water part of the term is unchanged by the weighting (s = 1).
PCONF21: the term's gain of 0.05 against the reference is lost with the weighting (amide N-H...O=C bonds get s about
0.3); against r2SCAN-3c the term improved 9 of 18 PCONF21 reactions and worsened 9, i.e. no real gain to lose.

### Acceptance (CPU, machine)

- Nov 10 (strength weighting): `gfnff` and `revgfnff -gfnff.hb_coop_term off` bitwise equal to the binary of a6a27bed (36/36); unit test section (g): water p = 1 equals p = 0 (1e-15), doubled reference gives 1/4 (p = 1) and 1/2 (p = 0.5) of the term and of its gradient; CLI FD gate (revgfnff default) on SCONF C1 and OH-(H2O)3: see the changelog line.
- `gfnff` (auto = off) and `revgfnff -gfnff.hb_coop_term off`: `-sp` energies and `-dump_gradient` md5 bitwise equal to
  the binary of f11cc133 on 9 structures x 1/4 threads (36/36, `accept_r2.sh`); ctest `gfnff_hb_cooperativity` (f):
  total energy and gradient of `gfnff` bitwise with and without the key on dimer, 21-atom cluster, cluster in a cell.
- Energy identity: hbcoop = an independent evaluation of the pair sum in the test (relative 5e-16), EEQ charges bitwise
  unchanged, E_tot(on) - E_tot(ref) = hbcoop.
- FD gradient (Angstrom, Richardson, with the term on): unit test dimer 9e-12, 21-atom network 3.7e-11, in a cell
  5.2e-11, 60-atom cluster 1.0e-10 Eh/A (limit 1e-6 max|g|); CLI `-dump_gradient` vs `-sp` (15-digit term block):
  prism hexamer 3.4e-11 (gfnff + on), cage hexamer 2.5e-11 (revgfnff default); see also the entries below.
- FD virial (cell, isotropic strain 1e-5): term component 1.9e-8 relative (limit 1e-6), other components bitwise.
- Atom permutation (60 atoms): hbcoop invariant to 1e-18 Eh.
- ctest labels gfnff, rev, react, pbc in the worktree: 143 tests, 100 % passed (xtb_cpscf, cli_deltaml_04,
  cli_simplemd_18 excluded: red before this work; 3 GPU tests skipped).
- GPU: `hb_coop_term on` with `-gpu` falls back to the CPU (counted); `revgfnff` is CPU-only anyway; not run-tested.

### Liquid test (not fitted; 432 H2O, protocol of #20: 20 ps NPT Berendsen + 20 ps production, CSVR, 0.5 fs, 4 threads,
start = equilibrated gfnff box A2_box432_s1; last 10 ps of the production, `analyse10.py`)

| variant | n | density g/cm3 (mean, run spread) | g_OO max A / height | g_OO min A | CN | <q> | HB/mol | Delta E_pot kcal/mol/mol |
|---|---|---|---|---|---|---|---|---|
| off (gfnff; seeds 14021, 14121, 14221, 14021 with 40 ps NPT) | 4 | 1.023 (1.010 - 1.033) | 2.917 / 2.98 | 3.86 | 7.9 | 0.543 | 3.62 | -9.20 |
| **adjacent-pair term** (k -1.13 / -0.14 / 2.54, beta 1, m 1; seeds 14021, 14121, 14221) | 3 | **1.023 (1.014 - 1.035)** | 2.844 / 3.33 | 3.29 | 4.8 | 0.643 | 3.85 | -11.65 |
| round-1 factor A (c 0.30 / a 0.33) | 2 | 0.973 (0.971 - 0.976) | 2.909 / 3.71 | 3.33 | 4.8 | 0.660 | 3.93 | -12.89 |
| round-1 factor B (c 0.15 / a 0.16) | 3 | 0.980 (0.975 - 0.988) | 2.914 / 3.45 | 3.48 | 5.5 | 0.622 | 3.85 | -11.14 |
| experiment (secondary, #20) | | 0.997 | about 2.8 / 2.75-2.8 | 3.3-3.4 | 4.3-4.5 | ? | | Delta H_vap 10.52 |

Reading (n as given; K7 failed on the Epot/T trends in 10 of 12 runs as in #20): the pair term repairs the structure like
the round-1 factor (first minimum 3.86 -> 3.29 A, coordination 7.9 -> 4.8, <q> 0.54 -> 0.64, first maximum 2.92 ->
2.84 A, now at the experimental position) but, unlike the factor, leaves the density unchanged (1.023 +- 0.011 against
1.023 +- 0.010); Delta H_vap 8.9 -> 11.4 kcal/mol (experiment 10.5): overbound by about 0.9. The liquid runs used the
parameter set fitted before the hexamer snapshots (k_seq -1.13, k_dd -0.14, k_aa 2.54); the final defaults differ by
at most 0.2 kcal/mol per pair; not re-run. Conclusion for #20: the density excess of +2.6 % is not caused by the
missing cooperativity (it survives the structural repair); it belongs to the two-body part (the dimer O...O curve
0.7 to 0.8 kcal/mol too deep at 2.8 to 3.0 A and the thermal snapshots overbound), which is the next item.

### GMTKN55 hydrogen-bond subsets (single points, MAD kcal/mol, off -> final parameters)

WATER27 21.37 -> 18.81, S66 0.81 -> 0.82, AHB21 10.32 -> 10.32, CARBHB12 3.30 -> 3.31, BUT14DIOL 1.15 -> 1.15,
Amino20x4 1.59 -> 1.60, PCONF21 1.65 -> 1.58, IL16 and HEAVY28 unchanged, **SCONF 2.24 -> 3.07** (+0.83, over the
+0.2 limit): the intramolecular OH...O chains of the sugar conformers are over-stabilised (the term has no element or
strength dependence beyond the geometry; the round-1 factor gave +0.55). Open: an intramolecular exclusion or an
E_HB-weighted bond factor; both untested.

### Not tested / not implemented

- Only water (clusters, chain, liquid) was fitted and measured; N-H donors, carbonyl and sp2-N acceptors, ions
  (H3O+, OH-), metals and mixed systems: untested (the GMTKN55 subsets above are the only non-water data).
- GPU kernels do not have the term; `-gpu` with `hb_coop_term on` falls back to the CPU (counted), `revgfnff` is
  CPU-only; not run-tested.
- `revgfnff` with a periodic cell is refused by the workspace (another work package); the term itself is cell-ready
  (minimum image, FD virial) and was tested in the box through `gfnff -gfnff.hb_coop_term on`.
- Relative to a polarisable model: no induction, no charge response, no coupling to the HB strength parameters.
- Octamer s4 snapshots and the 20-mer totals were still running when this was written; `basis_compare.py` in the
  scratchpad recomputes the test table from `energies2.json`.

---

# Round 1 (comparison basis): the multiplicative factor `-gfnff.hb_cooperativity` / `-gfnff.hb_anticooperativity` (Nov 10, 2026)

rev-gfnff candidate, 🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Default 0 / 0 = the
reference (`gfnff` and `revgfnff` bitwise unchanged). Operator decision pending on whether `revgfnff` switches it on.
Entry #22 in [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md); the water-density experiment is #20.

## Diagnosis that motivated the term (frozen dataset geometries, WATER27 neutral clusters)

Many-body expansion (MBE) of the binding energy, r2SCAN-3c (ORCA 6.0.0, TightSCF) against curcuma `gfnff`, every
monomer, dimer and trimer sub-cluster as a separate calculation (406 single points per method), kcal/mol. E1 =
monomer deformation, E2 = sum of pair interactions, E3 = three-body, E4+ = rest. Reference = WATER27 value
(CCSD(T)-level) for the total binding energy only.

| cluster | n | E_bind ref / r2SCAN-3c / gfnff | E2 r2SCAN-3c / gfnff | E3 r2SCAN-3c / gfnff | E4+ r2SCAN-3c / gfnff |
|---|---|---|---|---|---|
| H2O2 | 2 | -5.01 / -4.99 / -5.91 | -5.05 / -5.83 | 0 / 0 | 0 / 0 |
| H2O3 ring | 3 | -15.80 / -16.02 / -11.32 | -13.94 / -10.67 | -2.60 / -0.48 | - |
| H2O4 ring | 4 | -27.40 / -27.96 / -22.52 | -22.10 / -21.09 | -6.48 / -1.40 | -0.69 / -0.05 |
| H2O5 ring | 5 | -35.90 / -36.46 / -30.85 | -27.01 / -28.52 | -9.66 / -2.35 | -1.59 / -0.12 |
| H2O6 prism | 6 | -46.00 / -48.25 / -35.82 | -41.37 / -34.61 | -8.16 / -1.60 | -0.58 / -0.03 |
| H2O6b | 6 | -45.30 / -46.40 / -38.47 | -36.70 / -36.14 | -10.54 / -2.39 | -1.30 / -0.10 |
| H2O6c | 6 | -45.80 / -47.57 / -36.89 | -40.51 / -35.20 | -8.49 / -1.76 | -0.56 / -0.04 |
| H2O6c2 ring | 6 | -44.30 / -44.61 / -39.03 | -31.85 / -35.61 | -12.47 / -3.42 | -2.42 / -0.19 |
| H2O8d2d | 8 | -72.60 / -75.19 / -59.63 | -64.02 / -56.97 | -13.88 / -2.97 | -0.79 / -0.05 |
| H2O8s4 | 8 | -72.60 / -75.14 / -59.52 | -63.47 / -57.01 | -14.34 / -2.92 | -0.81 / -0.01 |

Reading (n = 10 clusters, one geometry each): GFN-FF reproduces 18 to 27 % of the three-body energy; the missing
many-body part (E3 + E4+) is -2.1 (trimer) to -12.2 kcal/mol (octamers) and is the largest single error of every
cluster from the trimer on. The two-body part is wrong too, but with both signs (-3.8 to +7.0 kcal/mol). Per term
the GFN-FF three-body energy is Coulomb (EEQ charge response) only, the HB term's E3 is 0.00 in every cluster: it
is strictly pairwise because it uses the topology charges of the isolated molecule. (r2SCAN-3c itself is within
0.2 to 2.6 kcal/mol of the WATER27 reference for the totals, always overbinding.)

Rigid dimer scans (dataset dimer, r_OO 2.919 A; interaction energies, r2SCAN-3c vs gfnff, kcal/mol; n = 1 geometry
per point) on the two-body form: (i) O...O distance: GFN-FF overbinds by 0.7 to 0.8 between 2.8 and 3.0 A, agrees
beyond 3.7 A, and is 0.6 too repulsive at 2.5 A; (ii) in-plane rotation of the acceptor: same shape, constant
offset (-0.8 to -1.0); (iii) out-of-plane flap of the acceptor: r2SCAN-3c rises by 0.6 at +45 deg, GFN-FF falls by
0.3 and has its minimum near +30 to +45 deg (error -1.6 at +45 deg; the lone-pair direction of the acceptor O is
not described, case 2 has no lone-pair vector); (iv) bending of the donor O-H...O: GFN-FF loses 2.7 to 3.5 at 30 deg
where r2SCAN-3c loses 1.5 to 1.6 (E_HB of GFN-FF has vanished by 30 deg): too steep, the reason the bent trimer
bonds are too weak. Both angular defects are two-body and are NOT addressed by the cooperativity term.

Liquid cross-check (one 432-water frame of the equilibrated `gfnff` box, run A2_box432_s1): <E_pot>/N minus the
GFN-FF monomer minimum = -9.20 kcal/mol; minus the classical intramolecular 3/2 kT (0.89) plus RT gives
Delta H_vap about 8.9 kcal/mol against 10.52 (experiment, from memory, secondary): the liquid is **under**bound by
about 1.6 kcal/mol per molecule (n = 1 run, 20 ps window), the same direction as the clusters.

## The term

Every donor-bonded hydrogen-bond triple t = A-H...B (cases 2 to 4 of the GFN-FF HB term) is multiplied by

    f_t = 1 + c S_t - a T_t

- S_t = n_acc(A) + n_don(B): smooth count of the other hydrogen bonds the donor A **accepts** and the acceptor B
  **donates** (sequential motifs D-H...O-H...O, cooperative). The two bonds between the same pair of molecules are
  excluded, so an isolated dimer has S = 0 and is unchanged; a chain has S = 1, a ring S = 2 per bond; liquid water
  about 3.5.
- T_t = n_don(A) + n_acc(B): the other bonds the donor A **donates** and the acceptor B **accepts** (double-donor /
  double-acceptor motifs, anti-cooperative), the triple itself excluded. Rings and chains have T = 0, prism and cage
  hexamers 1.0 to 1.3, the 20-mers 1.3 to 1.8, liquid water about 1.9 per bond.
- Each other bond t' = A'-H'...B' counts with w(r_H'B') = 1/2 (1 + erf(-27.5 (r - r_cov)/r_cov)),
  r_cov = 1.78 * 4/3 (r_D3(H') + r_D3(B')): the form of the HB coordination number that GFN-FF already uses for the
  X-H bond term. w = 1 below 1.95 A (O...H), 0.5 at 2.25 A and exactly 0 above about 2.75 A, far inside the
  candidate-list thresholds, so the energy is smooth under list rebuilds (the lists themselves still carry the
  discontinuity of #21).
- Energy (c S_t - a T_t) E_t; gradient (f_t - 1) times the triple's own gradient rows plus E_t (c dS - a dT)/dr on
  the (H', B') pairs; virial by the row contraction of the kernel plus the pair form; minimum image with a cell.
  Code: `FFWorkspace::computeHBCooperativityCounts()` (main thread, once per evaluation) and the `COOP = true`
  instantiation of `calcHydrogenBondsImpl` in `ff_workspace_gfnff.cpp`; `COOP = false` is the former kernel
  statement for statement. Reported at verbosity 2 as "of which cooperative" under H-bonds (`hbond_coop`, part of
  `hbond`, also inside the per-case split). Works together with `hb_scale`.

### Fit (c, a) to the missing many-body energy

Least squares of c sum_t S_t E_t - a sum_t T_t E_t (GFN-FF triple energies at the dataset geometries) against the
MBE deficit (E3 + E4+)(r2SCAN-3c) - (E3 + E4+)(gfnff) over the 9 clusters of order >= 3 above: **c = 0.30, a = 0.31**,
rms residual 0.43 kcal/mol (S-only model: c = 0.19, rms 2.21: the anti-cooperative count is needed as soon as a
molecule donates or accepts twice; the 8-cluster fit before the s4 octamer gave c = 0.30, a = 0.33, the values of
the liquid probe and the subset test below). Residuals per cluster -0.7 to +0.6 kcal/mol. The total binding errors
move from +4.7 ... +15.6 (all underbound) to -5.0 ... +4.8 kcal/mol; what remains is the two-body part (the scans).

Prediction at frozen geometries (not fitted): 20-mers -1.6 to -2.0 kcal/mol per molecule of extra binding
(frozen-geometry total deficits of the 20-mers at c = a = 0 were -1.2 to -1.7 per molecule, entry #19); the liquid
frame -1.76 per molecule against the -1.6 estimated above.

### GMTKN55 hydrogen-bond subsets (single points on the dataset geometries, MAD in kcal/mol, off -> c 0.30 / a 0.33)

WATER27 (27) 21.37 -> 18.29 (mean deviation -18.3 -> -11.5; the ion clusters keep their large errors), S66 (66)
0.81 -> 0.84, AHB21 (21) 10.32 -> 10.37, CARBHB12 (12) 3.30 -> 3.46, BUT14DIOL (64) 1.15 -> 1.15, Amino20x4 (80)
1.59 -> 1.58, SCONF (17) 2.24 -> 2.79, PCONF21 (18) 1.65 -> 1.73, IL16 (16) 71.62 -> 71.61, HEAVY28 (27) 0.78 ->
0.78. Reading: the gain is in the water clusters; the sugar conformers (SCONF, chains of intramolecular OH...O
bonds) get 0.55 worse, the intermolecular sets move by at most 0.16. The 'off' column reproduces the hb_scale
reference test of Nov 9 (`05_referenztest/BERICHT.md`), so the protocol is the same.

## Acceptance (CPU, machine)

- c = a = 0: `-sp` energies and `-dump_gradient` md5 bitwise equal to the pre-change binary on 9 structures x
  `gfnff`/`revgfnff` x 1/4 threads (36/36, `accept1.sh` of the merge); ctest `gfnff_hb_cooperativity` (a) every term,
  per-case split, charges and gradient bitwise equal with and without the keys.
- Energy identity: hbond_coop = sum_t (c S_t - a T_t) E_t(0) against an independent count in the test (relative 0),
  linear in (c, a), dimer unchanged exactly; other terms and EEQ charges bitwise unchanged.
- FD gate of the fully assembled gradient (Angstrom, Richardson): unit test dimer 9e-12, 20-water cluster 1.1e-10,
  cluster in a cell 8e-11 Eh/A (limit 1e-6 max|g|); CLI `-dump_gradient` against `-sp` (15-digit term output) on the
  dataset trimer 1.6e-11, hexamer c 2.1e-11 (with `hb_scale 1.3`), prism 3.2e-11 (c 0.29, a 0.30), octamer 1.3e-8
  (switch off: 7.0e-9, the candidate-list step, same class).
- FD virial with a cell (isotropic strain 1e-5): HB term 3.3e-10 / 4.8e-10 relative, model total 1.3e-8 / 1.5e-8
  (limit 1e-6) on the sparse 20-water box and the cluster in a cell; other virial components bitwise unchanged.
- Atom permutation of the 60-atom cluster: total energy 1.8e-15 Eh, hbond_coop 7e-22 Eh.
- ctest labels gfnff/rev/react with the final binary: 140 tests, 100 % passed (3 GPU tests skipped; xtb_cpscf,
  cli_deltaml_04 and cli_simplemd_18 excluded, red before this work).
- Liquid probe (n = 1 run; numbers in entry #22 of REV_GFNFF_TODO.md): density 1.022 -> 0.978 g/cm^3, g_OO minimum
  3.83 -> 3.28 A, coordination 7.85 -> 4.68, <q> 0.542 -> 0.661, 3.93 H-bonds per molecule, <E_pot> -3.7 kcal/mol
  per molecule lower than gfnff. The structure moves to the experiment, the strength overshoots (density -1.9 %,
  peak height 3.66, Delta H_vap about 12.6 vs 10.52). Only one seed, one window, K7 not met.
- Replication (Nov 10, 2026, 6 runs, same protocol, last 10 ps): switched off n = 1 density 1.0095 (not 1.022: the matrix
  baseline of #20 differs by 1.2 % from this protocol, unexplained), option B (c 0.15 / a 0.16) n = 3 density 0.9801 (range
  0.013), coordination 5.1 to 5.9, Delta H_vap about 10.8; option A n = 2 density 0.9734, coordination 4.79, Delta H_vap
  about 12.6. The '1.022 -> 0.978' of the n = 1 probe above overstates the density effect (-0.034 against the same-protocol
  baseline). Details in entry #22 of REV_GFNFF_TODO.md.
- Cost: HB kernel of the 432-water box 12 -> 56 ms per call at 4 threads (row bookkeeping per triple).

## Not tested / not implemented

- GPU (CUDA/ROCm/Vulkan): the kernels do not know the factor; with `-gpu` and c or a != 0 the run falls back to the
  CPU (counted, `-gpu_strict` stops; `createNativeGfnff`), not run-tested (no plugin of ABI 8 built).
- Only water clusters and the water box were measured. Ions (H3O+, OH-, counter-ions), N-H donors, carbonyl
  acceptors (case 3), sp2-N (case 4), mixed solvents, proteins: untested; f_t can fall below 1 where a donor gives
  three or more bonds (T up to 3 at a = 0.33 gives f = 0 for an isolated bond of such a donor).
- WATER27 ions, the GMTKN55 HB subsets (AHB21, S66, BUT14DIOL, Amino20x4, CARBHB12) and relaxed structures are not
  re-measured with the switch on (the hb_scale protocol in `05_referenztest/` of the experiment folder applies).
- Relative to a polarisable model the term has no explicit induction, no dependence of the charges on the network
  (the EEQ response stays as it is), no angular form of its own.
- Cost: MD step of the 432 box about 1.7x slower at 4 threads with the switch on (row bookkeeping per triple).
