# X2_INTERHALOGEN_FIT_STATUS - BrCl-, BrF-, ICl-, IF-, IBr-: DLPNO-CCSD(T) campaign and well-table fit

Oct 9, 2026. Opus agent, isolated worktree `agent-ac8550974df930b9a` (reset onto `revgfnff` 45ceb5f1).
Own build `build_x2ih/` (options of `release/`, FetchContent disconnected, `external/` copied
locally from the main checkout). Operator-authorized campaign (5 pairs incl. IBr-), protocol of
X2_INTERHALOGEN_REFIT_STATUS.md section 4 and I2_CLF_STATUS.md. **AI-generated, machine-tested
only; human production testing pending. Nothing committed.**

Binaries (all `/var/tmp/x2ih/bin/`): **A** = unmodified tree, md5 `a69f49a2`; P = placeholder rows
(`1773ba0c`); F1 / F2 = intermediate fits; **G** = final rows, md5 `cce1e60d`.

## 1. Result in one paragraph

All five pairs now have order-1, half-order and harris rows, fitted exactly as the shipped pairs
(class-A wellfit for order 1; joint half + harris refit on `recX`, g constant chosen by the 8.2
LOO rule for all five). With the recommended setting + `-gfnff.rev_excess_bond_extend 1.8`
(`recX`) the static curves meet the X2- bar for **BrCl- (full rms 1.16), ICl- (1.12), IF- (1.93),
IBr- (1.11)**, and for **BrF- only with `-gfnff.frag_charge_ea_sigma 0.005`** (1.60; at the
default 0.02 the far field is 7.9 kcal/mol off, full 3.36). The seven existing pairs are bit-
identical. Two findings need an operator decision (section 9): (i) **the falsifier "ordinary X-Y
anions are not newly perceived" fails** - closed-shell trihalides (BrCl2-, ICl2-, IBr2-, IF2-,
BrF2-) and halide...X-Y complexes become excess-electron candidates and come out unbound; the
shipped Br-Br / I-I rows already do the same to Br3- / I3-; (ii) the unconditional order-1 I-F row
moves default `revgfnff` on 13 HAL59 structures and worsens two halogen-bond energies by 11.7
kcal/mol each.

## 2. Reference data

### 2.1 DLPNO-CCSD(T) (ORCA 6.0.0), `ref/E/{brclm_Br-Cl-,brfm_Br-F-,iclm_I-Cl-,ifm_I-F-,ibrm_I-Br-}_dlpno_ccsdt`

- `! DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX def2/J TightSCF`, UHF doublet, `%shark PGCFlag 0`,
  `%maxcore 3000`, OMP_NUM_THREADS=1, Hirshfeld, `%scf StabPerform true StabRestartUHFifUnstable true`.
  I: `NewGTO aug-cc-pVTZ-PP` / `NewAuxCGTO aug-cc-pVTZ-PP/C` / `NewECP SK-MCDHF-RSC` (the i2m route);
  Cl/F/Br all-electron non-relativistic. No spin-orbit (I2_CLF section 1 caveat applies).
- **Fragment reuse verified**: all 8 atomic fragments recomputed with the mixed-basis inputs reproduce
  the stored clfm/br2m/i2m energies to 0.0 Eh (I 55 basis functions, Br 59, Cl 50, F 46).
- Grid: Cl2- grid (16 points, r/r_eq(Cl2) = 0.75..2.0, r_eq(Cl2) 2.0315 A) scaled by r_eq(XY,
  r2SCAN-3c), gap fill to 5 A, tail 5/6/7.5/9 A (+12 A for I pairs). 20-22 points per pair.
- Branches: r < 1.2 r_eq unguided UHF; beyond, fragment-guided UHF (isolated UHF-HF fragment
  wavefunctions, `orca_mergefrag`, `MORead`), the reference branch = the carrier's anion guess; the
  opposite guess at every other point to 5 A (all points for BrF-).
- **136/136 jobs ok, 0 failed** (incl. the three 12 A points that crashed MDCI in the I2- campaign).
  Wall: 1150-1600 s per point at 8 cores; the machine ran at load 35-75 on 32 cores (other sessions).
- Driver: `/var/tmp/x2ih/x2ih_dlpno.py` (`atoms|pilot|run|status|write`); raw outputs
  `/var/tmp/x2ih/dlpno/<pair>/r<r>_<u|a|b>/job.out` (scratch, real disk, not in the repo).

| pair | asymptote used | gap to the other (DLPNO) | ref min | crossing found |
|---|---|---:|---|---|
| BrCl- | Cl- + Br | 3.10 | -26.91 @ 2.829 | none (alt >= ref everywhere) |
| BrF- | **F- + Br** (see 2.2) | -1.56 | -33.42 @ 2.140 | yes, see 2.2 |
| ICl- | Cl- + I | 8.14 | -26.03 @ 2.835 | none |
| IF- | F- + I | 3.49 | -36.99 @ 2.331 | none |
| IBr- | Br- + I | 5.04 | -26.27 @ 3.014 | none |

Compressed region: the unguided SCF lands on a second, localised state at some compressed points
(BrCl- 1.63-1.85 A, ICl- 2.01, IBr- 2.01-2.13; S2 0.750 vs ~0.76, T1 <= 0.024, UHF-stable). Kept as
the lowest UHF state; the compressed wall carries kinks of a few kcal/mol on +40..+190.

### 2.2 BrF-: the delicate pair (decision taken, stated as an assumption)

DLPNO EAs (kcal/mol): F 76.08 (3.30 eV, exp 3.40 - aug-cc-pVTZ basis error), Br 77.64. So the
reference puts Br- + F 1.56 kcal/mol BELOW F- + Br; experiment says the opposite by ~0.86 (EA F
3.401 vs Br 3.364 eV). Along the curve (both branches computed at every r >= 2.14 A): r <= 2.68 A
both guesses converge to one Br-localised state (q(Br) -0.51 -> -0.88); between 2.68 and 2.85 A the
ground state switches to the F- branch (6.3 kcal/mol below the Br- branch at 2.85); beyond ~5 A
the Br- branch is lower again by up to 1.37 kcal/mol. **Decision: F- convention** - reference =
the adiabatic lower envelope up to 5 A plus the F- branch beyond, relative to E(F-) + E(Br). It
matches experiment and the model's EA carrier, and differs from the reference's own lowest state
by <= 1.37 kcal/mol, only at r > 5 A. The Br- branch is stored per point as `alt_branch`.

### 2.3 Class A (neutral, r2SCAN-3c), `ref/A/{brcl_Br-Cl,brf_Br-F,icl_I-Cl,if_I-F,ibr_I-Br}_{rks,uks}`

`scripts/revgfnff_ref.py` (new MOL/CURVES entries). r_eq: BrCl 2.1760, BrF 1.7834, ICl 2.3627,
IF 1.9424, IBr 2.5116 A (exp 2.136/1.759/2.321/1.910/2.469). The chained `$new_job` UKS series
stalled for hours in TRAH on the stretched broken-symmetry points, so the run was stopped and the
remaining points computed as independent jobs (`/var/tmp/x2ih/classA_indep.py`, same keywords;
48 converged points of the stalled run salvaged, raw output kept as `job_chained_stalled.out.gz`).
Four far points needed a rerun with SlowConv / MaxIter 1000 (BrF pt19, IF pt14/18, IBr pt18;
all converged, S2 ~1.005 = broken-symmetry singlet), patched in with a `source` note.
**200/200 points.**

## 3. Baseline: binary A, no rows (= the "omit" state of the adoption rule)

recX full / bonded+compressed rms (kcal/mol): BrCl- 94.5 / 126.7, BrF- 131.0 / 184.2, ICl- 93.5 /
134.0, IF- 128.6 / 171.4, IBr- 85.8 / 121.0; model minima 98-188 kcal/mol deep (reference 26-37).

## 4. Fitted rows (binary G)

**Order 1** (`revgfnff_wellfit.py --binary A`, mg2, break-side rms; calibration in the same run:
I-I reproduces the shipped row exactly, Br-Br to <= 2e-4):

| pair | s | ca | beta | dr0 | rms |
|---|---:|---:|---:|---:|---:|
| Br-Cl | 1.444556 | 1.504247 | 1.086285 | 0.070941 | 0.82 |
| Br-F | 1.020019 | 1.364448 | 1.322225 | 0.050333 | 1.16 |
| I-Cl | 1.724344 | 1.495874 | 0.753227 | 0.132171 | 0.76 |
| I-F | 1.336261 | 1.344905 | 0.732387 | 0.043491 | 1.46 |
| I-Br | 1.385710 | 1.231422 | 0.757241 | 0.116270 | 0.59 |

**Half-order + harris** (`revgfnff_x2_jointrefit.py BIN PAIR recX`, g free and g constant; adoption
rule 8.2: g form B >= 0, c <= 1.5 or constant; LOO must beat the omit state):

| pair | n | g free rms / LOO | g const rms / LOO (adopted) | half row s, ca, beta, dr0 | g = A |
|---|---:|---|---|---|---:|
| BrCl- | 18 | 1.19 / 3.83 (c on 0.05 bound) | **1.22 / 2.54** | 1.541342, 1.262977, 0.361884, 0.495982 | 113.82 |
| BrF- | 18 | 1.66 / 3.45 (c on bound) | **1.84 / 2.86** | 1.425150, 1.193860, 0.436699, 0.331513 | 189.20 |
| ICl- | 17 | 1.19 / 2.16 (B = 0) | **1.19 / 2.16** | 2.062258, 1.367175, 0.315061, 0.509115 | 122.48 |
| IF- | 18 | 2.09 / 4.43 (B = 0) | **2.09 / 4.43** | 2.051228, 1.219794, 0.240366, 0.262877 | 200.72 |
| IBr- | 17 | 1.18 / 1.84 (B = 0) | **1.18 / 1.81** | 1.969915, 1.258291, 0.332681, 0.527097 | 122.23 |

Procedure order (I2_CLF 12.7 rule respected): fits run on a binary that already contained the
pair's rows (placeholders, then fitted); a refit on F2 with the final order-1 rows returned the same
half/harris rows to 1e-6. Kernel-replica check <= 7e-4 kcal/mol. **Fit rms = runtime rms** on G for
all five (survey bonded column below). Rows tagged `X2IH:` in the headers.

## 5. Static curves vs DLPNO-CCSD(T) (binary G, fresh single points, kcal/mol)

| pair | config | full | bonded+compr | compr | asym | worst | model min / ref r_min |
|---|---|---:|---:|---:|---:|---|---|
| BrCl- | recX | **1.16** | 1.22 | 1.56 | 0.42 | +3.8 @ 1.74 (compr) | -26.79 @ 2.829 / 2.829 |
| BrF- | recX | 3.36 | 1.84 | 1.11 | 6.84 | -7.6 @ 9.0 (asym) | -31.43 @ 2.140 / 2.140 |
| BrF- | recX + `frag_charge_ea_sigma 0.005` | **1.60** | 1.67 | | 1.25 | E(9 A) -0.03 | |
| ICl- | recX | **1.12** | 1.19 | 1.56 | 0.51 | -2.9 @ 2.01 (compr) | -25.85 @ 2.835 / 2.835 |
| IF- | recX | **1.93** | 2.09 | 2.15 | 0.93 | -3.3 @ 3.11 | -35.69 @ 2.137 / 2.331 |
| IBr- | recX | **1.11** | 1.18 | 1.35 | 0.51 | -2.4 @ 2.14 (compr) | -25.97 @ 3.014 / 3.014 |
| all | rec (no extension) | 8.5-16.4 | 1.3-2.1 | | 12.6-23.2 | cutoff jump | |

- BrF- far field at the default sigma: the EA carrier rule weighs F 0.87 / Br 0.13 (EA gap 0.037
  eV vs sigma 0.02 eV) and the model's own Br- + F state lies ~59 kcal/mol lower, so the far field
  sits 7.9 below F- + Br. sigma 0.01 / 0.005 / 0.002: full 1.56 / 1.60 / 1.60, E(9 A) -1.35 / -0.03 /
  0.00. Only the sigma flag changes; rows fitted at the default.
- IF-: the model minimum is 0.19 A short of the reference (-35.7 @ 2.14 vs -37.0 @ 2.33).
- **Continuity** (fresh 0.01 A scans, recX): largest step 1.9 (BrCl-), 2.5 (BrF-), 1.95 (ICl-),
  3.0 (IF-), 1.9 (IBr-) kcal/mol, always on the inner wall (r < 0.8 r_min). `rec`: 43-80 jumps.
- **Up-vs-down** (recX): 0.00 for all five. `rec`: 156-238 max (binary A without rows: 117-223,
  so pre-existing; these pairs need the extension, like the others).
- **FD gradients** (h 1e-4 A, recX, 30 bare + 5 water points): bare <= 2.5e-4 Eh/A on A and G
  alike. Water-probe points 2.4e-2..9.4e-2 on G vs 3.6e-3..3.8e-2 on A - the pre-existing
  water-probe gradient defect of 8.3 (there ClF- 1.9e-3 -> 1.0e-2, F2- 0.22 -> 0.29), amplified 2.5-7x.

## 6. Falsifiers

| check | result |
|---|---|
| GMTKN55 2462 + MOR41 95 + S30L-CI 90, A vs G, plain `gfnff` | **0 / 2647 moved**, 0 failed |
| same, `revgfnff` default | **13 / 2647 moved**, 0 failed - exactly the 13 HAL59 structures with a covalent Br-F / I-F bond (pair scan): FI and 6 FI complexes -16.6..-16.8, FI_pyr / FI_NH3 -4.9, FBr + 3 complexes -0.4..-1.8 kcal/mol |
| same, rec (+EA +pi) and recX | the same 13, identical values: order-1 rows only; half/harris never engage (no anionic benchmark structure has these pairs) |
| HAL59 reactions of the 13 (default revgfnff, binding energy vs reference) | 9/11 change by <= 0.24; **FI_NH3 +11.7 and FI_pyr +11.7 kcal/mol worse** (stretched I-F, 1.97-1.98 A); MAD over the 11: 47.8 -> 50.0 (baseline already 60-160 off on these complexes) |
| the seven existing pairs, 4 configs (survey, 28 curves, 516 points), A vs G | **max dE = 0** (recX reproduces X2_COMPRESSED 8.3 to the digit) |
| P-A adversarial set (`/var/tmp/x2s/adversarial.py`), A vs G | identical output, 0 unexpected |
| **new X-Y adversarial probe** (`/var/tmp/x2ih/adversarial_xy.py`, 25 cases x 2 configs) | **FAILS**: see 7 |
| full `ctest` (313) on G | 302 pass, 11 fail: confscan_dtemplate, test_orca_interface, xtb_cpscf, cli_confscan_01..07, cli_simplemd_18 - all documented baseline; the 8 CLI ones fail identically with binary A (re-run) |

## 7. Ordinary X-Y-containing anions: newly perceived (falsifier FAILS)

`revExcessElectrons`: a period >= 3 halogen at the centre of X-Y-Z- absorbs both bonds (expanded
valence), no free slot remains, x = 1 is spread 0.5/0.5 over every bond with a half row. With the
new rows this fires on (recX = rec; the extension rule itself fires on none of them):

- symmetric trihalides BrCl2-, ICl2-, IBr2-, IF2-, BrF2-: x*g 114-201 kcal/mol, energy +91..+180;
- halide...X-Y halogen-bond complexes (Cl-...BrCl, Br-...ICl, F-...BrF, Cl-...IF at XB distance):
  -16..-54 kcal/mol; asymmetric/stretched trihalides and I-...IBr -26..+14 (BrBrCl- / IICl- / I-...IBr
  were already perceived on A through the Br-Br / I-I rows; x*g there grows 95-98 -> 106-109).
- Not perceived (correct): halide...CF3X, neutral X-Y and X-Y...NH3, Cl- + Br- at q = -2, Cl-
  5.5 A from IBr.

**Arbiter** (r2SCAN-3c: linear trihalide optimised, one terminal bond stretched -0.15..+5 A; both
dissociation partners closed shell, so no 2c-3e self-interaction issue). D = E(far) - E(eq):

| trihalide | r2SCAN-3c D | revgfnff default A -> G (D) | recX A: D / rms | recX G: D / rms |
|---|---:|---|---|---|
| ClBrCl- | 32.82 | 90.4 -> 91.2 | 90.35 / 34.72 | **-12.91** / 24.11 |
| ClICl- | 38.23 | 87.4 -> 87.0 | 87.35 / 31.88 | **-25.33** / 32.73 |
| BrIBr- | 33.36 | 74.2 -> 73.6 | 74.20 / 33.14 | **-31.44** / 35.80 |
| FIF- | 55.21 | 119.0 -> 112.6 | 118.99 / 50.10 | **-76.46** / 73.47 |
| FBrF- | 48.09 | 122.8 -> 123.3 | 122.83 / 50.90 | **-55.59** / 56.12 |
| ClClCl- (shipped row) | 28.06 | 109.0 | 14.91 / 12.91 | same |
| BrBrBr- (shipped row) | 28.34 | 76.5 | -12.89 / 22.68 | same |
| III- (shipped row) | 28.05 | 41.4 | -30.50 / 33.12 | same |

With the rows the mixed trihalides come out **unbound** (wrong sign), and the curve rms gets
worse for 4 of 5 (better only for ClBrCl-). Binary A already has the same failure for Br3- / I3-
under the same opt-in flags, so the rows extend a pre-existing P3 defect rather than introduce a
new mechanism - but they do extend it to five more trihalides and to every halide...X-Y contact.

## 8. Acceptance (the 8.3 bar: full rms <= ~2.7, no step > ~3 kcal/mol per 0.01 A outside the
inner wall, correct lower-asymptote limit, the other pairs bit-identical)

| pair | full rms | steps | asymptote | verdict (static curve) |
|---|---:|---|---|---|
| BrCl- | 1.16 | 1.9 inner wall | 0.4 | **meets** |
| ICl- | 1.12 | 1.95 inner wall | 0.5 | **meets** |
| IF- | 1.93 | 3.0 inner wall (1.73 A, wall slope) | 0.9 | **meets** (min 0.19 A short) |
| IBr- | 1.11 | 1.9 inner wall | 0.5 | **meets** |
| BrF- | 3.36 / **1.60 with ea_sigma 0.005** | 2.5 inner wall | -7.9 / **-0.03 with 0.005** | **meets only with the sigma flag** |

Other seven pairs bit-identical: yes. **But for every pair the X-Y-anion falsifier of section 7
fails**, so "meets the bar" refers to the 2c-3e curves only.

## 9. Decisions for the operator

1. **Trihalide / halide...X-Y mis-perception** (section 7). Options: (a) keep the rows opt-in as they
   are, documented like the existing Br-Br / I-I rows (same defect on Br3- / I3-); (b) fix
   `revExcessElectrons` first (e.g. no x on a component whose centre halogen carries expanded
   valence, u_i > Val_Z; it would also repair Br3- / I3-), then re-run sections 6-7. (b) touches
   `gfnff_method.cpp`, outside this task's file scope; not done. Recommendation: (b) before anyone
   uses the halogen setting on systems that can contain trihalides.
2. **Order-1 I-F row and default revgfnff**: the order-1 rows are read by default `revgfnff`
   (no opt-in), and the I-F row worsens HAL59 FI_NH3 / FI_pyr by 11.7 kcal/mol each. Same
   situation as MOR41/I2 for the I-I row (I2_CLF section 10). Accept, or gate.
3. **BrF-**: recommend `-gfnff.frag_charge_ea_sigma 0.005` with the BrF- setting (a global
   sigma change would touch every EA tie; only the flag, not the default, was tested).
4. The BrF- reference convention (F- + Br, 2.2) is my assumption; the Br- branch is in the
   reference file if the operator prefers the other.

## 10. Files

- Changed (uncommitted): `src/core/energy_calculators/ff_methods/rev_well_table_v2.h` (15 rows),
  `rev_harris_table.h` (5 rows), `scripts/revgfnff_x2_survey.py` (5 PAIRS), `scripts/revgfnff_x2_jointrefit.py`
  (5 UNCAP), `scripts/revgfnff_ref.py` (5 MOL + 5 CURVES entries for class A - outside the three
  named files, needed to make class A reproducible the Br-Br / I-I way).
- New reference data: `ref/E/*m_*-*-_dlpno_ccsdt/` (5), `ref/A/{brcl,brf,icl,if,ibr}_*_{rks,uks}/`
  (10), `ref/_geom/{brcl,brf,icl,if,ibr}/`.
- Scratch (not persistent): `/var/tmp/x2ih/` - drivers `x2ih_dlpno.py`, `classA_indep.py`,
  `apply_rows.py`, `falsify.py`, `adversarial_xy.py`, `trihal.py`, `fd_xy.py`, `hal59_check.py`;
  results `survey_*.json`, `jr*_*.{json,log}`, `fals_*.{json,txt}`, `adversarial_G.txt`,
  `trihal_model.json`, `fd_{A,G}.txt`, `ctest_G.log`, `campaign.log`; binaries `bin/curcuma_{A,P,F1,F2,G}`.
