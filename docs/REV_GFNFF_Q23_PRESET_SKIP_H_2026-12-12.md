# RWP-Q Q23: `rev_well_tail_match_skip_h` joins preset b2 (Dec 12, 2026)
AI-generated, machine-tested only, not reviewed. Operator decision (Dec 12, 2026): the Q17 switch becomes part of preset b2; V1a stays opt-in.
Scripts and small results `test_cases/revgfnff_q23/` (`runs_*` not for commit; gate logs `q23_bitwise_4ddfe52d.out`, `q23_bitwise.out`).

**Answer (plain).** `-method revgfnff` (preset b2) now sets `rev_well_tail_match_skip_h true`. On the 1402 scorecard single points 12 change, the same
12 as in Q17 (heavy-atom bonds beyond u = 0.20: five BH76 TSs, three G21EA anions, W4-11 cloo/fo2, PX13 hf_2_ts, PA26 c2f6p); the scorecard repeats
the Q17 Xh numbers (BH76 -0.328, W4-11 -0.017, PA26 +0.004 kcal/mol, every other counted axis identical). b0, b1s and the old b2 (with
`-gfnff.rev_well_tail_match_skip_h false`) are bit-identical to the reference binary on 975 single points, 25 single points and 8 react MD runs.
Two ctests that measure against the old b2 now pin it explicitly; one of them (`cli_gfnff_21`) would otherwise fail on a recorded number.

## 1. Change
- `MethodFactory::createNativeGfnff` (`method_factory.cpp`), preset b2 branch inside the `rev_well_form == strength` block, next to pi/ring4:
  `rev_well_tail_match_skip_h = true` unless the flag is given (flat or under `gfnff`). Read only by the form-6 kernel (`sigmapi`/`strength`), so
  an explicit `-gfnff.rev_well_form mg3|sigmapi|...` under b2 does not get it (same rule as pi/ring4; sigmapi + skip_h only explicitly).
- PARAM default stays `false`; the fallback `m_parameters.value("rev_well_tail_match_skip_h", false)` in `gfnff_method.cpp` is unchanged, so plain
  `gfnff`, b1s and b0 keep false. Help texts of `rev_preset` and `rev_well_tail_match_skip_h` in `gfnff.h` updated (no numerical effect).
- **Old b2**: `-gfnff.rev_well_tail_match_skip_h false` restores b2 of Dec 6 - Dec 12, 2026 bit for bit (section 2). An `-export_run` file written
  before this change lists the PARAM default `false` explicitly (TODO #42 gap), so its `-import_config` replay also gives the old b2.
- **No preset name `b2_q22`** (decision of this agent, operator may overrule): the old state differs by one switch and is restored by one flag
  (verified bitwise); a new name per single switch would multiply the preset list (b1s stayed a name because it differs from b2 by two numbers
  and was a default for five days). Not a group parameter either way (element-pair restriction H / non-H, Q17).
- Plugin ABI unchanged (49): no layout change.

## 2. Bitwise gate (`q23_bitwise.py`, mechanism of `q17_bitwise.py`)
REF = HEAD e76a7dc0. No source change between 059c3d56 (Q17) and e76a7dc0 (`git diff --stat 059c3d56 e76a7dc0 -- src CMakeLists.txt test_cases/cli`
empty), so REF = the `release_m` build of that source, md5 796ddf66 (Q17 `runs_ref/curcuma_new2`); no worktree build. NEW = `release_m` after the
change: md5 4ddfe52d (code only) and cce56f08 (code + help texts; all ctests and the scorecard ran on it).

| gate | comparison | 4ddfe52d | cce56f08 |
|---|---|---|---|
| G1, 975 SP (md5 energy + gradient) | b0: REF == NEW; b1s: REF == NEW | 975/975, 975/975 | 975/975, 975/975 |
| | old b2: REF == NEW + skip_h false | 975/975 | 975/975 |
| | new b2: REF + skip_h true == NEW == NEW + `rev_preset b2` | 975/975 | 975/975 |
| | NEW != REF (information) | 12 (the Q17 list) | 12 (same) |
| G2, 5 structures | b2, b2_react: REF == NEW + skip_h false, REF + skip_h true == NEW; gfnff, b1s, b0: REF == NEW | 25/25 | 25/25 |
| G3, react MD 20/250 fs | hydronium-water2, ahb21-fluoride-water (b2 react); amide-water30, methylamide-water25 (B0 + V1a): both pairs | 16/16 | 16/16 |

- G2: none of the five structures changes between old and new b2. G3: only methylamide-water25 at 250 fs (B0 + V1a) differs between old and new
  b2 (the stretching C-N, Q19), the other seven trajectories are identical.

## 3. Tests (CURCUMA = `release_m/curcuma` cce56f08)
| group | result | changed by this work |
|---|---|---|
| `ctest -R gfnff -j8` (184, incl. `gfnff_param_fallbacks`, all `cli_gfnff_*`, `gfnff_*`, `structinv_*gfnff`) | 177 passed, 5 GPU skipped, 2 failed | the 2 fail identically with REF (below) |
| `ctest -L structinv -j8` (294) | 293 passed, 1 failed | none; no structinv test runs revgfnff |
| `ctest -R cli_simplemd_ -j8` (32) | 31 passed, 1 failed | none; `16_md_seed` (GFN-FF hash) unchanged |

- Pre-existing failures, same numbers with REF 796ddf66: `structinv_formic_acid_water_proton_transfer_ts_gfnff` (plain gfnff, rotate gradient
  3.658e-08 > 1e-08) and `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` (plain gfnff slope 5.6364e-06 > 2e-06 Eh/ps; rev lines identical).
- Adjusted tests (no reference value changed):
  - `cli_gfnff_19_rev_preset_b1s`: the b2 equivalence now includes `skip_h true`; the "explicit values win" check adds `skip_h false`.
  - `cli_gfnff_37_rev_well_tail_match_skip_h`: check 1 is now "absent == skip_h true"; the b2 comparisons use the explicit old b2; the X arm
    carries `skip_h false` (otherwise skip_h would win over X).
  - `cli_gfnff_36_rev_well_tail_match_anion_bond_factor`: every run carries `skip_h false` (with the preset value skip_h wins over X, the rise
    check failed: 31.47 vs 31.47 kcal/mol).
  - `cli_gfnff_21_rev_vb_diabat`: every run carries `skip_h false`. With the new b2, check 3 (diabats A and B of F-...CH3Cl differ by > 5 kcal/mol,
    recorded Dec 5 as -22.5) gives -1.96 kcal/mol: the tail match acts on the stretched C-F (2.5 A) of diabat A. All other 16 checks passed with the
    new b2. Reading: the stage-1 diabat order failure shrinks from 22.5 to 2.0 kcal/mol under new b2 (n = 1 structure; information, not a fix).
- `check_gfnff_fallbacks`: covered by `gfnff_param_fallbacks` (passed); no literal changed.

## 4. Scorecard (`scripts/revgfnff_scorecard.py`, base REF `-method revgfnff`, variant NEW `-method revgfnff`; `revgfnff_scorecard/q23_b2new.md`)
Every row equals Q17 `q17_Xh.md`: PA anion/cation LOO 28.46/24.58 unchanged, hold-outs ratio 1.000; AHB21 8.751 (+0.000, 0 changed), CHB6, IL16,
PArel, S66, PCONF21, SCONF identical; PA26 +0.004, BH76 27.294 -> 26.966 (-0.328), W4-11 -0.017; PX13 +0.021, G21EA -0.710 (information rows);
PT largest step fwd 24.16, bwd 28.11 unchanged; sugar Spearman 0.686/0.414 unchanged; neutral bitwise 386/390 (control display). Preset rule met
(no sentinel worse by > 0.05, PA/hold-outs not larger, PT not larger, sugar not lower). Changed single points: 12 of 1402 (`q23_changed.out`),
identical list to `q17_changed_Xh.out`. MD axis not run (`--with-md` not requested).

## 5. GPU (code reading, no GPU run)
- The CUDA revgfnff hybrid evaluates all bonded terms, including `FFWorkspace::prepareWellForms()` with the same `RevSettings`, on the host
  (docs/REV_GFNFF_GPU.md section "Host"); `well_tail_match_skip_h` is in `RevSettings` since ABI 49. No device kernel reads the well form, and
  `MethodFactory` has no CPU-fallback rule for the switch, so the preset change adds **no counted fallback**; CPU = GPU parity of the switch is
  expected by construction but not measured (no CUDA build in `release_m`). ROCm: revgfnff takes the counted CPU fallback as before (unchanged).

## 6. Late decisions and open points
- skip_h is set only with the resolved well form `strength` (like pi/ring4); an explicit `sigmapi` under b2 does not get it.
- No `b2_q22` preset name (section 1).
- REF not rebuilt in a worktree: source identity shown by the empty diff (section 2).
- `cli_gfnff_21` pinned to the old b2 instead of changing its 5 kcal/mol threshold; whether the test should move to the new b2 is the operator's call.
- `rev_well_tail_match` (X) now has no preset use: TODO.md section 7 entry. The Q19 M2/M3-V1a finding stays in TODO.md.
- Not run: GPU, scorecard MD axis, react MD beyond the G3 trajectories.
