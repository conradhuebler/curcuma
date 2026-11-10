# Cooperative hydrogen bonds in GFN-FF: `-gfnff.hb_cooperativity` / `-gfnff.hb_anticooperativity` (Nov 10, 2026)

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
