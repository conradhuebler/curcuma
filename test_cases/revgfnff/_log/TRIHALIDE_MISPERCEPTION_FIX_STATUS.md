# TRIHALIDE_MISPERCEPTION_FIX_STATUS - veto excess electrons on a component with a hypervalent halogen

Oct 10, 2026. Opus agent, isolated worktree `agent-a71efdfc2b5ec38f0`, branch reset onto `revgfnff`
45ceb5f1 + `git merge --ff-only fix/x2-interhalogen-refit` (f31d7a7c, the 15 X2IH rows). Fix scoped
and approved by the operator (X2_INTERHALOGEN_FIT_STATUS.md section 9, option 1b). **AI-generated,
machine-tested only; human production testing pending. Nothing committed.**

Binaries (`/var/tmp/trihal_fix/bin/`, both built in this worktree's `release/`, options of the main
`release/`): **before** = f31d7a7c unmodified, md5 `21469f8c` (a clean rebuild of the reverted tree
reproduced this md5 exactly); **after** = + the fix, md5 `46af5230`.
Scripts, reference copies and raw outputs: `test_cases/revgfnff/trihal_fix/` (`results/` holds the logs).

## 1. Result in one paragraph

The veto removes the sign error: the 8 trihalides (Cl3-, Br3-, I3-, BrCl2-, ICl2-, IBr2-, IF2-,
BrF2-) are bound again under rec/recX at their equilibrium geometry (x*g = 0 there, was 95-201
kcal/mol). It does **not** make them accurate: at and inside equilibrium the model is now exactly
plain `revgfnff` (D 41-123 vs r2SCAN-3c 28-55, i.e. 1.5-3.9x overbound), and over the stretched
range dr = +0.35..+0.96 A x*g is still nonzero, because there the leaving bond has dropped out of
the topology (no hypervalent centre left to veto). Curve rms vs r2SCAN-3c improves for 5 of 8 and
worsens for 3 (Cl3-, Br3-, ClBrCl-). Nothing else moved: 0/2647 reference structures in any of 4
configs, all 48 X2- survey curves (12 pairs x 4 configs, 932 points) bit-identical, ctest identical.

## 2. The diff (`gfnff_method.cpp`, `GFNFF::revExcessElectrons`)

```
+// Veto (Oct 10, 2026): a component containing a period >= 3 halogen with u_i > Val_Z (expanded
+// valence, the centre of X-Y-Z-) gets x = 0 - a 3c-4e trihalide is not two sigma*-populated
+// diatomics (spreading x over both bonds left Br3-/I3-/BrCl2-/... unbound). Component-wide.
 ...
     std::vector<double> u(N, 0.0), val(N, 0.0), f(N, 1.0);
+    std::vector<bool> expanded_halogen_veto(ncomp, false);
 ...
         f[i] = (u[i] > val[i] && u[i] > 0.0) ? val[i] / u[i] : 1.0;
+        // Trihalide veto (Claude Generated, Oct 10, 2026; _log/TRIHALIDE_MISPERCEPTION_FIX_STATUS.md)
+        if (period >= 3 && grp == 7 && u[i] > vz + 1e-6)
+            expanded_halogen_veto[comp[i]] = true;
     }
 ...
     for (int c = 0; c < ncomp; ++c) {
+        if (expanded_halogen_veto[c])
+            continue;
```

Full patch: `trihal_fix/results/fix.patch`. Topology constant only, no new geometry derivative, no
PARAM, no table change. Build clean; `gfnff_method.cpp` warnings 12 before, 12 after, none on the new lines.

## 3. Trihalides vs r2SCAN-3c (`trihal.py`, 11-point grid, terminal bond stretched dr = -0.15..+5 A)

Reference: r2SCAN-3c scans of X2_INTERHALOGEN section 7 (copied to `trihal_fix/ref/`). D = E(far) -
E(eq), kcal/mol. rec and recX give identical numbers here (the extension never fires on them).

| trihalide | ref D | rev_default D / rms | recX before D / rms | recX after D / rms |
|---|---:|---|---|---|
| ClBrCl- (BrCl2-) | 32.82 | 91.19 / 35.20 | **-12.91** / 24.11 | 91.19 / 40.21 |
| ClICl- (ICl2-) | 38.23 | 87.01 / 31.93 | **-25.33** / 32.73 | 87.01 / 27.92 |
| BrIBr- (IBr2-) | 33.36 | 73.60 / 33.22 | **-31.44** / 35.80 | 73.60 / 30.29 |
| FIF- (IF2-) | 55.21 | 112.61 / 49.22 | **-76.46** / 73.47 | 112.61 / 42.53 |
| FBrF- (BrF2-) | 48.09 | 123.34 / 51.17 | **-55.59** / 56.12 | 123.34 / 52.18 |
| ClClCl- (shipped row) | 28.06 | 109.02 / 44.48 | 14.91 / 12.91 | 109.02 / 44.85 |
| BrBrBr- (shipped row) | 28.34 | 76.53 / 33.95 | **-12.89** / 22.68 | 76.53 / 35.44 |
| III- (shipped row) | 28.05 | 41.42 / 28.34 | **-30.50** / 33.12 | 41.42 / 16.48 |

"before" reproduces X2_INTERHALOGEN section 7 binary G to the digit. gfnff and rev_default are
unchanged by the fix (excess off). Cl3- is also vetoed (Cl is period 3) although the task named only
Br3-/I3-; its rms gets worse (12.9 -> 44.9) because the old mis-perception happened to cancel part of
rev_default's overbinding there.

**Fine scans** (`trihal_fine.py`, 0.01 A, 516 points, recX):

| trihalide | model min before / after (rel. to dr 5 A) | x*g > 0 before / after | largest step before / after |
|---|---|---|---|
| ClBrCl- | -56.0 @ +0.46 / -106.7 @ +0.36 | -0.15..0.86 / 0.42..0.86 | 49.6 / 46.1 @ +0.41 |
| ClICl- | -47.2 @ +0.42 / -101.3 @ +0.33 | -0.15..0.85 / 0.38..0.85 | 52.8 / 52.5 @ +0.37 |
| BrIBr- | -41.8 @ +0.47 / -90.1 @ +0.38 | -0.15..0.93 / 0.43..0.93 | 53.2 / 46.0 @ +0.42 |
| FIF- | -83.7 @ +0.47 / -134.1 @ +0.40 | -0.15..0.84 / 0.45..0.84 | 130.7 / 46.5 @ +0.44 |
| FBrF- | -89.6 @ +0.44 / -146.6 @ +0.35 | -0.15..0.76 / 0.41..0.76 | 117.0 / 47.7 @ +0.40 |
| ClClCl- | -58.2 @ +0.35 / -118.3 @ +0.26 | -0.15..0.75 / 0.35..0.75 | 34.5 / **49.6** @ +0.34 |
| BrBrBr- | -52.5 @ +0.48 / -95.5 @ +0.42 | -0.15..0.96 / 0.48..0.96 | 45.6 / 38.7 @ +0.47 |
| III- | -29.1 @ +0.41 / -57.0 @ +0.37 | -0.15..0.95 / 0.41..0.95 | 41.7 / 26.6 @ +0.40 |

- The largest step sits where the leaving bond drops out of the topology - the same 0.01 A interval
  before and after (pre-existing cutoff cliff; rev_default has 104-205 kcal/mol there). The veto
  switches off exactly at that cliff, so it adds no new step location; count of steps > 3 kcal/mol
  per 0.01 A is <= before for all 8. Only Cl3- has a larger cliff after (34.5 -> 49.6).
- Model minimum: deeper and 0.04-0.10 A shorter than before, but still at dr +0.26..+0.42 A (the
  reference minimum is at dr 0), i.e. just before the cliff - plain revgfnff behaviour.
- Above dr ~ +0.5 A before and after are identical (`new == old for dr >= 0.39..0.52`).

## 4. Adversarial sets

- **P-A set** (`adversarial_PA.py` = /var/tmp/x2s/adversarial.py, 19 cases): output before == after,
  byte-identical, 0 unexpected (Cl2- must-fire cases still fire).
- **X-Y probe** (`adversarial_xy.py`, 31 cases x {rec, recX}): unexpected **32 -> 12**.
  Fixed (x*g -> 0): all 5 symmetric trihalides, BrBrCl-/IICl- asymmetric, Br-...ICl, F-...BrF,
  I-...IBr (the contact is a perceived bond, so the centre is hypervalent).
  **Still wrong (8)**: ClBrCl- stretched 2.30/3.20 (x*g 6.76), ClICl- stretched 2.40/3.40 (1.28),
  Cl-...BrCl at 3.0 A (43.89), Cl-...IF at 3.0 A (110.81 -> 106.64), each in rec and recX. There
  the halide contact is not a bond in the ordinary perception; the excess enters through the
  frag_charge window's merged variant (`a,1,1,1|q,-1`, weight 0.706 for Cl-...BrCl), whose X-Y
  component carries part of the charge and has no hypervalent atom. Not in the scope of this veto.
  **Expected misses (4)**: ICl-/IBr- bare and +water under rec (without the extension), unchanged
  and documented in X2_INTERHALOGEN section 5 ("these pairs need the extension").
  All 10 must-perceive radical-anion cases under recX: x*g and energy unchanged (dE = 0.000).

## 5. Reference sets (`falsify.py`, GMTKN55 2462 + MOR41 95 + S30L-CI 90, fresh dir per structure)

| config | moved (|dE| > 1e-9 Eh) | failed |
|---|---:|---:|
| gfnff | 0 / 2647 | 0 |
| revgfnff default (rev_excess_electron default false, macro and fallback) | 0 / 2647 | 0 |
| rec (excess on) | 0 / 2647 | 0 |
| recX (excess on + extension 1.8) | 0 / 2647 | 0 |

## 6. X2- survey curves (`scripts/revgfnff_x2_survey.py`, configs gfnff/rev_default/rec/recX)

- Seven existing pairs (Cl2-, F2-, Br2-, I2-, ClF-, O2-, S2-): 28 curves / 516 points, max |dE|
  before vs after **0.0**, max |d(x*g)| 0.0.
- Five new pairs (BrCl-, BrF-, ICl-, IF-, IBr-): 20 curves / 416 points, max |dE| **0.0**. recX
  after: full rms BrCl- 1.16, BrF- 3.36, ICl- 1.12, IF- 1.93, IBr- 1.11 kcal/mol (= section 5/8 of
  X2_INTERHALOGEN). BrF- with `-gfnff.frag_charge_ea_sigma 0.005` (`brf_sigma.py`): 1.60 before and
  after, max |dE| 0.0. The 8.3 bar status is unchanged: 4 pairs meet it, BrF- only with the sigma flag.

## 7. ctest (313 tests, both builds of this worktree)

96 % pass, 11 fail, identical per-test outcome list before/after (`results/ct_{before,after}.txt`):
confscan_dtemplate, test_orca_interface, xtb_cpscf, cli_confscan_01..07, cli_simplemd_18 - the same
11 as binary G in X2_INTERHALOGEN section 6.

## 8. Not fixed / limitations

1. **Absolute trihalide energies are not accurate.** The veto only removes the double-counted
   sigma* excess; what is left is plain revgfnff, 1.5-3.9x overbound with the minimum 0.26-0.42 A
   too long and a 27-52 kcal/mol cutoff cliff. No 3c-4e model was built (out of scope).
2. **Stretched trihalides and halide...X-Y contacts beyond the bond cutoff are still mis-perceived**
   (section 4: x*g up to 107 kcal/mol; fine scans: x*g > 0 for dr +0.35..+0.96 A). Cause: the
   charged X-Y component of a topology corner / frag-charge variant without the contact bond.
3. **Component-wide veto**: a single bonded component containing a hypervalent period >= 3 halogen
   AND an unrelated half-order pair elsewhere loses that pair's x too. No reference structure
   exercises this (0/2647 moved under rec and recX, so the veto never changed any reference result).
4. Untested trigger: `u_i` includes `pibo`, so a period >= 3 halogen with a pi share (e.g. a
   halogen in a conjugated system, u slightly > 1) would also set the veto. It only matters for a
   component that also holds a half-order X-X pair; no such structure was constructed or measured.
5. Cl3- is vetoed too and gets worse (rms 12.9 -> 44.9); it was not named in the task.

## 9. Files

- Changed (uncommitted): `src/core/energy_calculators/ff_methods/gfnff_method.cpp` (+11 lines).
- New: this file; `test_cases/revgfnff/trihal_fix/` - `trihal.py` (copy of /var/tmp/x2ih/trihal.py,
  model mode), `trihal_fine.py`, `adversarial_xy.py`, `adversarial_PA.py`, `falsify.py`,
  `brf_sigma.py`, `ref/*.scan.json` (r2SCAN-3c trihalide scans), `results/` (all logs above).
- Scratch: `/var/tmp/trihal_fix/` (binaries, JSON dumps).
