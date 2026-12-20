# Q49 pre-registration (written before any ORCA or model number of this study; Dec 20, 2026)
Question: does the GFN-FF H-bond term over-bind nitrogen acceptors with water (hb_basicity N 1.68 vs O 0.67; origin/feature/hybrid-qmmm-gfnff, REV_GFNFF_TODO
entries 23 and 24, reference there = native GFN2, n = 1 per system) against an independent coupled-cluster reference, and is GFN2 a usable reference? Relevant to PDMAEMA
(tertiary amine N acceptor with water). Measurement only: no source change, no rebuild, no commit. Result may be "open".

## Systems (n = 10 complexes, one H2O per complex, water = donor, one H-bond to the acceptor atom)
- N acceptors (n = 6): NH3, CH3NH2, (CH3)2NH, (CH3)3N, pyridine, aniline (water H on the N electron pair, not on the ring).
- O acceptors (n = 4): H2O (water dimer; one water donor, one acceptor), CH3OH, (CH3)2O, formamide (O acceptor, conjugation control).
- Sets for the rules: M2 N set = NH3, CH3NH2, (CH3)2NH, (CH3)3N, pyridine (n = 5; aniline is reported separately, it is the Nconj case); M2 O set = H2O, CH3OH, (CH3)2O
  (n = 3; formamide is reported separately and is in the "all O" number n = 4). Both sets are fixed now.
- Geometry: monomers from Open Babel (MMFF94 start), water placed by a script along the acceptor lone-pair direction (opposite of the sum of unit vectors to the acceptor's
  neighbours; formamide: in-plane 120 degrees from C=O, anti to N-H) with H...A = 1.95 A, then r2SCAN-3c TightSCF Opt (ORCA 6.1.0, `/opt/orca_6_1/orca`). A converged complex is
  accepted only if the water H sits on the intended acceptor atom (H...A < 2.3 A, closest water H to any non-acceptor heavy atom > 2.6 A); otherwise it is restarted
  once from a different start (water tilted) and the failure is reported, not hidden. No frequency job (cost); the optimum is not proven a minimum.
- Reference level: ORCA 6.1.0 `DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF`, RHF, 1 core per job, `%maxcore 2800` (as Q15/Q26). Interaction
  energy with counterpoise: E_int = E(AB) - E(A in AB basis, ghost B) - E(B in AB basis, ghost A), monomers frozen at the complex geometry (3 jobs per geometry). No
  deformation energy, no non-CP number. T1 diagnostic reported (> 0.03 flagged, kept).
- Scans: H...A distance 1.60 ... 2.60 A, 7 points (step 1/6 A, 1.600 1.767 1.933 2.100 2.267 2.433 2.600), water moved rigidly along the unit vector A -> H(water) from the optimum;
  acceptors NH3, (CH3)3N, pyridine, H2O (n = 4 curves, 28 geometries, 84 jobs). Same level and counterpoise.

## Cost estimate (before any job; sources: Q26 runs_R1 wall times, 72 jobs, 21 atoms, about 620 basis functions, median 4980 s, range 2590-6270 s)
- Scaling rule assumed: wall ~ (n_basis)^3 from the Q26 median (4980 s at 620). Ghost-atom jobs assumed as expensive as the complex job (conservative; the correlated electron count is smaller).
  Basis functions aug-cc-pVTZ: heavy atom 46, H 23. Complex job (s): NH3 170, CH3NH2 500, Me2NH 1100, Me3N 2100, pyridine 2100, aniline 2800, formamide 500, H2O 120,
  CH3OH 400, Me2O 900; sum 10690 s; times 3 jobs = 32100 s = 8.9 core hours (optimisations r2SCAN-3c: about 1 core hour, assumed).
- Scans: sum of the four complex jobs (170+2100+2100+120 = 4490 s) x 7 points x 3 jobs = 94300 s = 26.2 core hours.
- Total estimate 36 core hours (central); uncertainty of the scaling law taken as a factor 1.6 upward -> 58 core hours. Rule: start only if the central estimate <= 60 core hours (it is);
  staged: the 10 complexes first (8 cores at most at a time), then the scans only if (measured cost of the complex stage) x (scan/complex ratio 2.9 from the estimate) + measured stage cost + 1 <= 60 core hours.
  If that fails, the scans run at DLPNO-CCSD(T)/aug-cc-pVDZ (same keywords) and the report says so; the 10 complex energies stay at aug-cc-pVTZ. Cost cut: no job > 8 simultaneously.

## Models (n = 3 per geometry; same geometries as the reference jobs, A and B rigid, E_int = E(AB) - E(A) - E(B), no CP, each monomer in its own run at the complex geometry)
- Binary copy `test_cases/revgfnff_q49/bin/curcuma` (not committed) of `release_m/curcuma`, md5 477e49a06c8d398cd3efd451e046e5a5 (built Dec 20, 2026 11:56, after HEAD abbb960a committed
  11:53; the alternative `rev_devparams/release_dp/curcuma` md5 3e2a6cfd1fcd759fbaed7b0d30edfb12 built 11:54 is not used); md5 checked before and after.
- `-sp` with `-method gfnff`, `-method revgfnff` (preset b2 is the default), `-method gfn2` (native), `-verbosity 2`, 1 thread, fresh directory per run (topology cache), energy = reported final energy.
- E_HB: the H-bond term of the energy decomposition at verbosity 2; E_HB,int = E_HB(AB) - E_HB(A) - E_HB(B). The CLI has no per-triple print, so E_HB,int is the total intermolecular HB term (it
  includes N-H...O(water) triples of amine donors, which the branch factor would not scale; M4 is therefore an emulation with a known bias towards too much correction for N-H donors).

## Metrics and rules (fixed now; n always stated)
- M1: error e = E_int(model) - E_int(DLPNO) per complex (kcal/mol, also kJ/mol); mean and standard deviation (n-1) for N (n = 6) and O (n = 4) separately, for gfnff, revgfnff b2, gfn2.
  Negative e = over-binding.
- M2 "N over-binding is real": TRUE if for gfnff AND revgfnff b2 the mean e over the N set (n = 5) is <= -1.5 kcal/mol AND at least 1.5 kcal/mol below the mean e of the M2 O set (n = 3).
  Evaluated separately for each model; reported per model. With n = 5 against n = 3 this is an indication, not a statistic.
- M3 "GFN2 is a usable reference": TRUE if mean |E_int(GFN2) - E_int(DLPNO)| <= 1.0 kcal/mol, separately for N (n = 6) and O (n = 4); both must hold for an unrestricted "usable".
- M4 emulation of the basicity scale: E_int(new) = E_int - (1 - f) * E_HB,int with f = 0.5 for the N-acceptor complexes (f = 0.15 for aniline, Nconj), unchanged for O acceptors; new mean e against DLPNO
  (gfnff and revgfnff b2, N n = 6 and N set n = 5). Reported against the M1 mean; no pass/fail except: the scale "helps" if the new |mean e| over N (n = 6) is smaller than the old one for both models.
  Not a branch binary: attractive E_HB is multiplied, repulsion/Coulomb changes through charges are not emulated.
- M5 curve shape (n = 4 curves): minimum r_min = 3-point parabola through the lowest grid point and its neighbours (grid edge flagged), rise = E(1.25 r_min) - E(r_min) with E at 1.25 r_min from a
  natural cubic spline of the 7 points (own implementation, numpy). Reported: r_min(model) - r_min(DLPNO) in A and rise ratio model/DLPNO; ratio band 1/1.5 .. 1.5 as orientation, no verdict.
- Late decisions (anything not listed here) are named as such in the report.

## Late decisions (appended Dec 20, 2026 15:00, after the complex stage; the sections above are unchanged)
- Cause: the disk of the machine is 97-99 % full (35-50 GB free); one DLPNO-CCSD(T)/aug-cc-pVTZ job of these dimers writes 6-19 GB of scratch. The first complex run (8 jobs in parallel)
  lost 3 jobs ("Failed to add matrix ... tmp"; rerun alone, listed in the report). Measured complex stage: about 6 core hours (estimate 8.9), so the cost gate (60 core hours) would have allowed
  aug-cc-pVTZ for the scans, but the disk limits the concurrency to 2 heavy jobs: the (CH3)3N and pyridine scans (14 geometries, about 16 core hours) would need about 8 h of wall time.
- Decision: the scans of all four acceptors are run at DLPNO-CCSD(T)/aug-cc-pVDZ (same keywords, counterpoise), additionally NH3 and H2O at aug-cc-pVTZ (already run, cheap) as the calibration of aDZ against aTZ
  on the same two curves. M5 for (CH3)3N and pyridine therefore rests on aDZ (CP-corrected, BSSE-sensitive); this is stated wherever the number appears. The 10 complex energies (M1-M4) stay at aug-cc-pVTZ.
- Geometry me3n: first optimisation rejected by the acceptance rule (closest water H to a methyl C 2.59 A, bound H of the same water), restarted once from the tilted start, accepted (2.62 A); the tilted-start optimum is used.
  Formamide: both starts give "REJECT" (the bound water H is 2.48 A from the carbonyl C, which the rule counts as "other heavy atom"); the geometry is a single O...H-O bond (H...O 1.94 A, free water H 3.4 A from any atom), kept, flagged.
- CH3NH2 optimisation did not converge in 50 cycles; continued from the last geometry (2 more cycles, converged).
