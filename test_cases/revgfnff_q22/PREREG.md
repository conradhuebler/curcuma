# Q22 pre-registration: model Hessian of the 14 Q15 species (curvature and frequencies of revgfnff b2/B0/B0+V1a, gfnff, GFN2) against r2SCAN-3c
Written before any Q22 curvature, ratio or frequency of the 14 species was computed. Seen before writing: (a) Q20 report numbers (Gaussian core 0.51 of DLPNO, 0.53 of Hessian
curvature; Q18: total b2 curvature 0.80 of DLPNO, n = 14); (b) one convention probe on CH3OH only (runs_test/): `-hessian` of curcuma printed 6 near-zero modes and frequencies for gfnff
and revgfnff at the r2SCAN-3c geometry; no ratio computed. Binary: `release_m/curcuma` (read only). AI-generated, machine-run only, not reviewed.

## What is computed
- Species: the 14 Q15 species (q15_ref.json; atoms i, j = stretched bond, `moved` = displaced fragment; charge from frames/meta.json). Element pair counts (stretched bond i-j, n):
  C-N 6 (ch3nh_m, ch3nh2, me2n_m, me2nh, vinylamide_m, vinylamine), N-N 2, C-O 2, C-S 2, C-P 2. Pairs with n < 3 (N-N, C-O, C-S, C-P): no statement; only C-N (n = 6) and the pooled n = 14.
- Geometry variant G1: r2SCAN-3c geometry = `$atoms` of the ORCA inp.hess (no re-optimisation). Variant G2: own optimised model geometry per arm (`-opt`, same flags; residual max |gradient| reported).
- Arms (one Hessian each, per geometry): `gfnff` (method gfnff), `b2` (revgfnff default preset, static topology), `B0` (revgfnff + react topology flags of q15_models.py REACT + the four B0 flags
  react_contact_window_pair true, react_contact_window_pair_skip F-H, react_corner_consistent true, react_undo_energy_consistent true), `B0_V1a` (B0 + rev_anion_hyb_protonated true,
  rev_anion_hyb_elements N,P; run on the anions only, n = 7, the O/S/P anions are included because the flag is element-restricted by itself), `gfn2` (native).
- Hessian route: `curcuma -hessian` prints only rounded frequencies (no matrix, projection with random vectors, unsorted), so the matrix is built by central differences of the analytic
  gradient (`-sp -dump_gradient`, Eh/Angstrom; fresh single point per displaced geometry, `-gfnff.cache_topology false`, threads 1), step 0.005 Angstrom (gfn2: 0.01), 6N gradient pairs, symmetrised.
  This is a deviation from "-hessian"; it is checked against `-hessian` (below). Threads: at most 2 concurrent processes.

## Evaluation path and checks (must pass before any model number is used)
- H in Eh/Bohr^2 (model: gradient/Angstrom -> i.e. H[Eh/Bohr^2] = H[Eh/A^2] x 0.529177210903^2), masses of the ORCA file for both reference and model (model masses = reference masses so that only H differs);
  mass-weighting, projection of 3 translations and 3 rotations (Eckart, geometry of the same file/structure), diagonalisation, nu = sqrt(lambda) x 5140.4871 cm^-1 (lambda in Eh/(Bohr^2 amu)), negative lambda = imaginary (printed negative).
- Check C1 (reference): the path applied to the 14 inp.hess files reproduces `$vibrational_frequencies` of the same files: max |diff| <= 1.0 cm^-1 over all 3N-6 modes of all species. If not, the path is wrong and nothing proceeds.
- Check C2 (model convention): on CH3OH at its own `-opt` revgfnff minimum, sorted non-zero frequencies of my FD pipeline vs the `-hessian` print (revgfnff): max |diff| <= 3 cm^-1 (curcuma masses and step differ slightly; -hessian is the rounded print).
  Also: model Hessian symmetry (max |H - H^T| before symmetrising <= 1e-6 Eh/A^2) and a step test (h and h/2 on CH3OH, max |dnu| <= 0.5 cm^-1).
- Check C3 (identity with Q18): k_rr(b2, G1) must be consistent with the Q18 static-frame curvature of b2 (median total/DLPNO = 0.80, n = 14) within +-0.05 as ratio to k_DLPNO; if not, the Hessian or the frame curve is wrong and the difference is explained, not tuned.

## Metrics per species (arm, geometry)
1. k_rr = u^T H u, u = unit vector along the bond (X_j - X_i)/|.| on every atom of `moved` (exactly the Q20 definition; kcal/mol/Angstrom^2). Ratio k_model / k_r2SCAN (k_r2SCAN from the same inp.hess, geometry of the ORCA file). Also vs k_DLPNO (Q20 q20_results.json).
2. Stretch frequency: the normal mode (3N-6 projected modes) with the largest normalised Cartesian overlap with the Wilson B vector of r_ij (|b . l|/(|b||l|), l = M^-1/2 v); nu_model vs nu_ref (cm^-1, no scaling), overlap of both reported.
   Supplementary (same registration): diagonal stretch frequency nu_ss = sqrt(F_ss G_ss) with b the B vector of r_ij, F_ss = b^T H b, G_ss = 1/m_i + 1/m_j (unprojected, no coupling).
3. Mean absolute relative error of all frequencies, modes paired by ascending order (3N-6 model vs 3N-6 reference; imaginary as negative number), separated by the REFERENCE frequency into > 500 and < 500 cm^-1; no scaling.
   Imaginary model modes counted per species.

## Success rule (fixed)
- Decision quantity: median over n = 14 of k_rr(b2, G1) / k_r2SCAN. Arm b2 and geometry G1 are the primary arm (the quantity of Q18/Q20, no react topology involved at the minimum).
- Median in [0.8, 1.25]: "model not too soft in the force constants of the bond stretch; then the curve stiffness 0.51 (Q18/Q20) is a property of the stretched well, not of the frequencies at the minimum".
  Median < 0.8: "the Hessian confirms the softness". Median > 1.25: "model too stiff" (not expected).
- Secondary, same rule statement per arm and for G2, labelled as such; the statement uses the primary result, and a different verdict of a secondary arm is reported as such, not merged.
- Pair statement only for C-N (n = 6) and all (n = 14); pairs with n < 3 no statement.
- The "cause of the flattening" statement is made only from the numbers: it requires (i) the primary median ratio, (ii) the gap between the k_rr ratio at the minimum (this task) and the rise ratio
  at 1.25 Re of the b2 curve (median over the 14 species, to be taken from the Q18/Q20 outputs `q20_two_term.out`, not assumed); no causal claim beyond that.
- Not tested in this task: relaxed (non-rigid) scans, MD, anharmonic frequencies, other bond types, the effect of any change of the well.
Late decisions and post hoc analyses get their own section in the report.
