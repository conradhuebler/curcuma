# revgfnff: charge-state reference `rev_charge_state_ref` (Nov 21, 2026)

🤖 AI-generated, ⚙️ machine-tested; human production testing pending. Opt-in, default `false` = bitwise the state before,
`revgfnff` only (plain `gfnff` ignores the flag, bitwise), CPU only. First subset of the operator decision of Nov 20, 2026:
anions F, Cl, O, N, C, S and the cation elements of PA26; no new reference data. Preparation (data basis, emulation,
refuted routes): `docs/REV_GFNFF_CHARGE_STATE_REF_PREP.md` of the agent worktree `agent-a2330fed1b278608c` (not in this
branch). Code: `GFNFF::chargeStateOffset()`, `chargeStateRefTable()`, `parseChargeStateRefOverride()`
(`ff_methods/gfnff_frag_charge.cpp`), call in `GFNFF::calculationSingle()`, blend bookkeeping in `fragEnsembleBlend()`.
Build: Release, `USE_CUDA=OFF`, binary md5 `64221198f649` (`curcuma_v1`); reference binary = the same tree at `f0eb1eaa`
(md5 `bbc8e05cc850`). All energies kcal/mol, MAD = mean absolute error, n = reactions unless stated.

## Model

- GFN-FF energies of differently charged species are not comparable: F- + H2O -> HF + OH- is -141.5 (revgfnff) against
  +20.8 kcal/mol (W4-11/G21EA cycle). Every EEQ constraint group g with integer charge Q_g != 0 gets
  O_g = |Q_g| sum_h w_h c[sign Q_g, Z_h].
- h = heavy-atom centres of the group: a hydrogen's Phase-1 charge goes to its bonded (nb_full) heavy atoms of the same
  group, split evenly; a hydrogen without one is its own centre (H3+). w_h = max(0, s Q_h) / sum max(0, s Q_h'), s = sign
  Q_g, Q_h = Phase-1 (topology) centre charge. Every input is a topology constant: O has no gradient of its own.
- Constraint groups are the instance's own (`TopologyInfo::fraglist/qfrag`): reference rule, charge groups, or the
  override of a frag-ensemble variant. Groups that do not add up to the total charge: one group (warned once).
- **Ensemble**: each charge variant adds its own O_k inside its `Calculation()`, so E = sum_k W_k (E_k + O_k) and the
  gradient is the blend's existing one (b weights, dW/dlambda via Ec). The class weights Omega (free Phase-1 score) do not
  see O; inside a class O is equal for chemically identical carriers. Measured: the blended result equals the linear
  prediction E_base + sum_k F_k c_k within 0.0006 kcal/mol (n = 1503 reactions), i.e. O does not move any weight.
- **React mode + `react_frag_proton_assign`**: a bridging proton between F- and H2O blends the corners {F-, H2O} and
  {HF, OH-}; the offset moves continuously from c[-,F] to c[-,O] with the assignment weight (scan below). Without the
  proton mode (reference rule, plain ensemble) O changes only at topology events; the change is added to that call's
  react event `dE_jump` and logged (`charge_state_ref: offset changed at a topology change`).
- **Constant topology**: a constant per species; dynamics unchanged except through ensemble energies.
- **`rev_frag_soft_charge`**: independent (soft charges act on Phase 2, O on the integer Phase-1 groups); inactive in react
  mode. The table is fitted with it on (final static state).
- Gauge: no electron chemical potential (mu Q = 0); the split between anion, cation and the PA26 bare-proton energy is the
  ridge minimum-norm choice. Charge-conserving reactions do not see it; electron-count sets (G21EA/IP, DIPCS10, SIE4x4) do.
- Not implemented: the smooth group-charge term for proton transfer INSIDE one constraint group (design item 2 of the
  preparation; needs an adjoint Phase-2 solve); a site- or hybridisation-dependent offset; any element outside the table.
- PARAMs: `rev_charge_state_ref` (false), `rev_charge_state_ref_values` ("" = built-in table; `a<Z>=<Eh>`, `c<Z>=<Eh>`
  override entries, `zero` = features only). Verbosity 2 prints one line `charge_state_ref total: offset ... features
  sign*Z:|Q|w ...` (output only).

## Table (Eh per unit group charge; fit state revgfnff + rev_frag_soft_charge)

Fit: weighted IRLS-L1 (each training set weight 1), training APA7 (7 anion PAs: W4-11 TAE + G21EA EA + IP(H), local .res
values), PA26, PArel, BH76RC; bare-proton energy e_H free on PA rows (+1.638 Eh); ridge 1e-3 on anion keys, 3e-2 on cation
keys (chosen so that held-out PA26 is not worse than its base: cation keys have no out-of-sample skill, see LOSO).
n = training reactions with a non-zero net feature. (m): the reference LEVEL of G21EA and BH76/BH76RC was written from
memory in the preparation and not checked against the publications (the values themselves are the local `.res` files);
every anion entry rests on APA7 and/or BH76RC.

| Element | sign | Eh | n | sources | |
|---|---|---|---|---|---|
| F | - | -0.405343 | 5 | APA7 1, BH76RC 4 | (m) |
| Cl | - | -0.316939 | 3 | APA7 1, BH76RC 2 | (m) |
| O | - | -0.118791 | 3 | APA7 1, BH76RC 2 | (m) |
| N | - | -0.147706 | 2 | APA7 2 (NH2-, CN-) | (m) |
| C | - | -0.186625 | 2 | APA7 2 (CH3-, CN-) | (m) |
| S | - | -0.123367 | 1 | APA7 1 (SH-) | (m) |
| H | + | -0.068107 | 1 | PA26 1 (H3+) | |
| C | + | +0.059167 | 32 | PA26 18, PArel 14 | |
| N | + | +0.036665 | 15 | PA26 7, PArel 8 | |
| O | + | +0.065590 | 9 | PA26 4, PArel 5 | |
| F | + | -0.035901 | 2 | PA26 1, PArel 1 | |
| Si | + | -0.000161 | 2 | PA26 2 | |
| P | + | +0.009587 | 3 | PA26 2, PArel 1 | |
| S | + | -0.001032 | 4 | PA26 3, PArel 1 | |
| Cl | + | -0.067251 | 3 | PA26 1, PArel 2 | |

- Only differences within one charge sign and sums c+ + c- are physical; the absolute anion level (-0.1 to -0.4 Eh) is
  the gauge.
- LOSO (held-out set: base -> held-out MAD; spread of each key over the 4 folds): APA7 128.3 -> 140.7 (no cross-charge
  anchor without it; FPT3 107.9), PA26 41.6 -> 41.6 (e_H refitted on PA26 alone, as the baseline metric), PArel 40.5 ->
  41.0, BH76RC 55.7 -> 42.2. Fold spread of the anion keys 136-201 kcal/mol (driven by the APA7 fold), cation keys 0.1-65.

## Measured

**Switch off and neutral systems** (`-sp -dump_gradient`, md5 of the gradient file incl. its 16-digit energy, fresh
directory, 1 thread, `-cache_topology false`): v1 = reference binary for gfnff 3116/3116 and revgfnff 3116/3116
(GMTKN55 2462, falsifier species 124, MOR41 95, S30L-CI 90 A/B/AB, sugar frames 345). Switch on: every neutral structure
identical 2723/2723 (incl. all MOR41, S30L-CI, sugars: their offset is 0, sugar ranking unchanged by construction); 357 of
393 charged structures change (36 unchanged: no tabulated element in a charged group). Plain gfnff with the flag: 3116/3116 identical.
React MD status-line hash (drv protocol below): 10 neutral systems x 1200/2000 K x n = 2, XC = M1 40/40 and v1 = reference
binary 40/40; switch off, charged (ahb21 1200 K M1/X n = 6 each, w27_ohm 2000 K M1/X n = 3 each) 18/18.

**Static reaction energies** (MAD; PA rows with e_H = -mean PA26 error, as in the preparation; csr = rev + switch,
soft+csr = final state). Every set whose MAD moves by more than 0.005:

| Set (n) | gfnff | revgfnff | rev+soft | csr | soft+csr | emulation D1/PT (prep) |
|---|---|---|---|---|---|---|
| APA7 (7) | 124.85 | 128.34 | 128.34 | 19.41 | 19.41 | 18.0 |
| APT21 (21) | 60.09 | 75.77 | 75.77 | 22.69 | 22.69 | 28.7 |
| FPT3 (3, never trained) | 81.37 | 111.75 | 111.75 | 10.23 | 10.23 | 0.0 (trained) / 17.1 held out |
| PA26 (26) | 40.37 | 41.58 | 41.58 | 29.25 | 29.25 | 16.7 |
| PArel (20) | 22.55 | 40.72 | 40.48 | 40.94 | 40.70 | - |
| BH76RC (30) | 49.07 | 55.67 | 55.67 | 40.55 | 40.55 | 52.3 |
| BH76 (76) | 48.50 | 43.25 | 34.71 | 37.18 | 34.16 | 39.5 |
| IL16 (16) | 71.62 | 71.24 | 71.24 | 72.95 | 72.95 | 59.5 |
| RC21 (21) | 39.19 | 34.78 | 34.34 | 34.79 | 34.35 | - |
| RSE43 (43) | 22.50 | 24.38 | 24.38 | 24.42 | 24.42 | - |
| G21EA / G21IP (25/36) | 587.0 / 717.6 | 587.7 / 717.2 | 589.5 / 717.2 | 667.5 / 724.1 | 669.3 / 724.1 | gauge, not gated |
| DIPCS10 / SIE4x4 (10/16) | 1514.7 / 293.4 | 1520.4 / 298.4 | 1520.4 / 297.8 | 1560.7 / 287.7 | 1560.7 / 287.1 | gauge, not gated |

- F- + H2O -> HF + OH-: error -162.3 -> +17.6 kcal/mol (value 38.4 against 20.8; acceptance |err| <= 25 met, n = 1).
  APT21 MAD 22.7 <= 30 met; FPT3 10.2 <= 25 met (n = 3). CN- keeps +60.5 (C/N share of one centre pair; n = 1).
- Rule A (n >= 10, MAD <= gfnff + 0.05) and B (MAD <= revgfnff + 0.05) over all 55 GMTKN55 sets: soft+csr violates both
  only on **IL16** (+1.33 over gfnff, +1.72 over revgfnff); csr alone also PArel (+0.22, B). IL16 cause: GFN-FF treats the
  ion pair as two neutral fragments while the separated ions are charged, so the offset acts on one side only; the base
  errors there are -138 to +65 per reaction. MOR41 and S30L-CI: bitwise unchanged (neutral).

**FD gate of the assembled surface** (`-dump_gradient` vs central differences of fresh `-sp`, h = 1e-4 A, all 3N):
ahb21 react + ensemble + proton + switch on 22 frames (9 frames of the F...H...O path, 7 of them with the proton window
active; 6 MD frames; 7 MD frames with |r(F-H) - r(O-H)| < 0.15 A, window active): max |ana - FD| 4.3e-6 Eh/A (max |g|
0.83); w27_ohm react XC and static 2.7e-8; BH76 fch3clts and hoch3fcomp1 static (soft + switch) 1.1e-8 / 5.2e-8.

**Continuity** (F...H...O scan, ahb21 geometry, proton on the F-O line from O-H 0.95 to F-H 0.93 A, 0.02 A steps,
28 frames, one calculator over the frames `-batch -batch_reuse_topology`, react history kept): XC max |dE - trapezoid of
the analytic gradient| 0.40 kcal/mol, 0 steps > 1 kcal/mol (X without the switch: 0.41, 0). End point HF + OH- +79.2
(XC) against -100.6 kcal/mol (X) relative to F-...H2O (unrelaxed path, no reference). Fresh single points per frame: 3
steps of up to 17 kcal/mol in XC and X alike (topology perception per frame, not the switch).

**React MD** (`drv.py` protocol: react, csvr 10 fs, seed 42, harmonic wall, 20 ps, 1e-5 A replicas, M1 = revgfnff
default; X = M1 + `react_frag_charge_ensemble` + `react_frag_proton_assign`; XC = X + switch; dt 0.25 fs with
`-md.rev_dt_cap 0`, or the default cap active (0.03125 fs); P/Q = atom order as given / reversed; n = 6 per cell):

| System | arm | runs > 5T | runs > 10T | Tmax median (per T) | NaN | runs < 20 ps | runs with 100 kJ/mol step |
|---|---|---|---|---|---|---|---|
| ahb21_fw 600/1200/2000 K, P+Q, dt 0.25 | XC | 18/36 | 0/36 | 3015-3115 / 6124-6149 / 9940-10202 K | 0 | 0 | 0 |
| same | X | 36/36 | 34/36 | 18260-1.3e6 K | 0 | 9 | 35 |
| same | M1 | 36/36 | 32/36 | 12738-116944 K | 0 | 4 | 32 |
| ahb21_fw 1200/2000 K, P, cap on | XC / X / M1 | 8/12 / 12/12 / 12/12 | 0 / 12 / 12 | 7155, 10333 / 95969, 108097 / 23656, 26538 K | 0 | 0 | 0 / 8 / 1 |
| w27_ohm 600/1200/2000 K, P, dt 0.25 | XC / X | 0/18 / 0/18 | 0 / 0 | 1200, 2393, 3936 / 1200, 2357, 3883 K | 0 | 0 | 3 / 2 |
| c2h2f4_h 1200 K (q +1) | XC / X / M1 | 3/6 / 3/6 / 6/6 | | 5926 / 5926 / 9707 K | 0 | 0 | 6 / 6 / 0 |
| f_ch3cl 1200 K (q -1) | XC / X / M1 | 0/6 / 0/6 / 2/6 | | 4024 / 4024 / 4355 K | 0 | 0 | 0 / 0 / 1 |
| f_ch3cl 2000 K | XC / X / M1 | 0/6 / 5/6 / 0/6 | | 7382 / 12876 / 6902 K | 0 | 0 / 1 / 0 | 0 / 5 / 1 |

- **ahb21 acceptance (<= 6/36 over 5T) is missed: 18/36.** The rest is not heating: in 7 XC runs with the full T series
  (600/1200/2000 K, 76001 steps after 1 ps each) the tail of the instantaneous temperature follows the canonical chi^2 law
  of the 6 degrees of freedom SimpleMD uses for 4 atoms (3N - 6): P(T > 3T0) 3.2e-3 - 6.8e-3 (canonical 6.2e-3),
  P(T > 5T0) 0 - 6.6e-5 (canonical 3.9e-5); about 3 steps above 5T0 per 80000-step run are therefore expected from
  the canonical distribution alone. All 26 XC exceedances lie at 5.0-6.9 T0, none above 10 T0 (n = 48); 4 of the 600 K
  ones fall in the first 10 fs (relaxation of the start geometry). The 5T criterion cannot separate a canonical 6-dof
  system from heating; P(T > k T0) against chi^2_6 or > 10T would.
- Not reached in any XC trajectory: H-H closer than 0.965 A (EEQ Phase-2 pole at 0.556 A, TODO), F-H closer than 1.18 A.
  The proton never moved to F in 7 x 80000 frames: the surface now over-penalises the transfer (isolated reaction
  +17.6 kcal/mol too endothermic, cluster profile without reference); X transferred it and heated.
- c2h2f4_h: the 100 kJ/mol steps come with the ensemble/proton mode (X = XC); not caused by the switch.

## Not tested / limits

- GPU (the switch makes `-gpu` take the counted CPU fallback for charged systems; the CUDA wrapper change was not
  compiled here, `USE_CUDA=OFF`), periodic cells, metals, NVE, other thermostats, optimisations, large systems.
- Elements outside the table (Br, I, B, P- ... contribute 0); complex anions get the element offsets of their atoms
  (BF4-, OTf-, carboxylates: F/O share, no reference); alkoxides, phenolates, carboxylates, thiolates, amide anions,
  amines beyond NH3, pyridinium, imidazolium, guanidinium: no data (TODO.md).
- Microsolvated proton-transfer profiles (F-(H2O)n, OH-(H2O)n, HCl/NH3, Zundel): no reference, so the in-cluster
  balance of the F/O offsets is unvalidated; cation keys have no out-of-sample skill (LOSO PA26).
- The reference levels marked (m); WTMAD-2; GFN2 comparison of the MD; w27_ohm only in atom order P (n = 6 per cell).
- Fit and run scripts (`run_sp.py`, `fit_csr.py`, `drv_csr.py`, `fd.py`, `scan.py`, `ttail.py`) lived in the agent's
  scratch directory and are not part of this branch.
- Human production testing pending.

## Br and I entries (Dec 5, 2026)

The table has Br and I entries from the atomic closure (table T3 of [REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md](REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md)): anion a35 -0.310241, a53 -0.239332, cation c35 -0.067836, c53 -0.115265 Eh per unit charge. Hold-out (n = 14 reactions, 6 group values): reaction error 82.4 -> 40.1 kcal/mol MAD; Br -203 -> -9, I -170 -> -20 (n = 1 each). Checked: Br- single atom, E(on) - E(off) = -0.310241 Eh; `cli_gfnff_17/18/19/20` pass with `CURCUMA` pointing at the build (the tests otherwise fall back to `release/curcuma`). The Br/I scale rests on the in-sample F/Cl fit; CSR stays opt-in.
