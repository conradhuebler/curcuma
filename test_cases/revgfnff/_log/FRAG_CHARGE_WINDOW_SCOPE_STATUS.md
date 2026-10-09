# frag_charge_s_max window: scoping to X2- pairs (Oct 7, 2026)

AI-generated (Claude), machine-tested only. Human production testing pending.

## Where the code is

The work was done in worktree `.claude/worktrees/agent-ad4e659187a5d890e`, branch
`worktree-agent-ad4e659187a5d890e`. That branch was reset to `fix/x2-window-scope` (63de9fe0); the
`src/` and `scripts/` trees were identical (`diff -rq` empty). The agent sandbox did not allow edits
in the `x2-window-scope` worktree itself. The change is unstaged and uncommitted. Apply it with
`git diff` from this worktree, or cherry-pick after you commit it.

## 1. What gated the window before (verified in the code)

`GFNFF::fragWindowEdges()` (`gfnff_frag_charge.cpp`) admitted **every** inter-fragment atom pair with
`r < frag_charge_s_max * thr`, as soon as the ensemble ran: net charge != 0, 2+ fragments, CPU, not
react mode. It applied no element, well-row or charge-sign test. The only link to the X2- model was
in `fragPass1Threshold()`. With `rev_excess_bond_extend > 1`, that function moves the window anchor
for pairs that pass `revX2PairExtendable()`. It does not restrict which pairs get a window. So the
hypothesis was correct: He2+ (cation, no well row) opens a window, while `rev_excess_bond_extend`
does not touch it.

## 2. Change (3 files, +33/-1)

- `gfnff_method.cpp`: `revX2PairElements()` is split. The new `revX2WindowElements(i, j)` holds
  the element/charge half without the `rev_excess_bond_extend > 1` switch: net charge == -1, plus
  either `RevWellTableV2::hasHalfOrder` or (with `rev_pi_excess_electron`) `hasPiExcess`.
  `revX2PairElements()` = extend switch + `revX2WindowElements()`. The bond-extension behaviour is
  unchanged.
- New PARAM `frag_charge_window_scope` (String, default `x2`; `all` = the old behaviour). The
  hardcoded fallback in the ctor is set to `x2` as well (Known Issue #34 trap).
- `fragWindowEdges()`: `if (m_frag_window_x2_only && !revX2WindowElements(i, j)) continue;`.
  Contacts that do not qualify keep the discrete placement rule.
- The window stays off by default (`s_max` 1.0), so default runs are unchanged by construction. This
  was also measured: see below.

Design choice: the scope uses the distance-free element/charge test only. It does not use the full
`revX2PairExtendable()` (isolation + bond ellipsoid), because that test needs
`rev_excess_bond_extend`, and the `rec` setting uses the window without it.

## 3. He2+ (SIE4x4/he2+_1.0), re-measured, E in Eh, fresh dir, topology cache off

| binary / setting | s_max 1.0 | s_max 1.1 | s_max 1.2 |
|---|---:|---:|---:|
| before (unscoped) | 2.47145007 | 2.09935235 (**-233.49 kcal/mol**) | 2.09928012 (-233.54) |
| after, scope x2 (default) | 2.47145007 | **2.47145007** (0 contacts) | **2.47145007** |
| after, scope all | - | 2.09935235 (identical to before) | - |

## 4. GMTKN55 (all 2462 structures, gfnff, fresh dir per structure)

Per structure (kcal/mol):
- after vs before at `s_max` 1.0, 327 charged structures: 0 differ.
- after at `s_max` 1.1 vs before at 1.0, 2135 neutral structures: 0 differ.
- after `scope all` at 1.1 vs before at 1.1, 327 charged structures: 0 differ. This is the old
  behaviour, bit for bit.
- Unscoped window at 1.1: 16/327 charged structures move. The largest moves: he2+_1.0 -233.5,
  fch3fts -135.4, ch2o_2+ +123.3, hoch3fts -104.2, EA_25 -51.5, RC21/5e -39.4, h2+_1.0 -29.3,
  h2s2o72 -27.9, clch3clts -18.3.
- Scoped window at 1.1: **1/327 moves**, `G21EA/EA_25` (Cl2-), by -51.489. This is the same value
  as unscoped. At 1.2 the same structure moves by -89.894, again the same as unscoped.

Reaction level (scripts/gmtkn55_reactions.py scorer, 1505 reactions):

| setting | WTMAD-2 | MAD |
|---|---:|---:|
| window off (s_max 1.0, = default) | 92.595 | 93.927 |
| unscoped s_max 1.1 | 91.495 | 93.693 |
| **scoped s_max 1.1** | **92.653** | 93.961 |
| unscoped s_max 1.2 | 91.837 | 93.754 |
| scoped s_max 1.2 | 92.697 | 93.987 |

Subset MADs:

| subset | off | unscoped 1.1 | scoped 1.1 |
|---|---:|---:|---:|
| SIE4x4 | 293.37 | 295.81 | 293.37 |
| DIPCS10 | 1514.69 | 1527.02 | 1514.69 |
| G21EA | 587.04 | 589.10 | 589.10 |
| BH76 | 48.50 | **42.28** | 48.50 |
| RC21 | 39.19 | 37.31 | 39.19 |
| PArel | 22.55 | 21.44 | 22.55 |
| WATER27 | 21.37 | 21.15 | 21.37 |
| AHB21 (1.2) | 10.32 | 7.12 | 10.32 |

**This result does not match the expectation.** Scoping removes the regressions (SIE4x4, DIPCS10,
G21IP). It also removes the gains, which came from non-X2 contacts (BH76, RC21, PArel, WATER27,
AHB21, BH76RC at 1.2). Net effect:
- The scoped window is 0.058 WTMAD-2 **worse than window off**.
- All of that 0.058 comes from G21EA/EA_25, the plain-GFN-FF Cl2- cost already documented in
  Known Issue #34. The window only helps X2- together with the rev-gfnff flags.
- The scoped window is 1.16 worse than the unscoped window, so the unscoped window is a net win
  overall.

So "same or better than window-off" holds to within 0.06 WTMAD-2, not strictly. For a
general-purpose default, the scoped window is effectively the same as the window off. It is not a
replacement for the unscoped window's BH76 gains.

## 5. X2- curves (scripts/revgfnff_x2_survey.py, configs rec and recX, before vs after)

All 7 pairs x 2 configs (Cl2-, F2-, Br2-, I2-, ClF-, O2-, S2-; 13-22 grid points each): **max
|E_after - E_before| = 0.0 kcal/mol at every point.** recX full rms is unchanged:

| pair | recX full rms (kcal/mol) |
|---|---:|
| Cl2- | 2.01 |
| F2- | 2.29 |
| Br2- | 1.47 |
| I2- | 1.15 |
| ClF- | 1.16 |
| O2- | 2.71 |
| S2- | 0.22 |

Fine-grid step check (`steps`, 0.01 A), identical before and after:

| pair / config | largest step | where (A) |
|---|---:|---|
| Cl2- recX | -1.845 | 1.954 (inside the wall) |
| ClF- recX | -2.160 | 1.612 (inside the wall) |
| Cl2- rec | -46.4 | pre-existing pass-2 cutoff step, unchanged |
| ClF- rec | -25.8 | pre-existing pass-2 cutoff step, unchanged |

## 6. ctest (full suite, this worktree's release/)

313 tests run: 302 pass, 11 fail. The failures are the documented pre-existing set:
- confscan_dtemplate
- test_orca_interface
- xtb_cpscf
- cli_confscan_01-07
- cli_simplemd_18_gfnff_rev_nve_vs_gfnff

The 9 binary-driven failures (confscan_dtemplate, cli_confscan_01-07, cli_simplemd_18) were
re-run with the unmodified binary swapped in, and fail identically. orca and cpscf are unit tests
unrelated to GFN-FF. The window tests pass: gfnff_sqe, gfnff_frag_charge_history and
cli_gfnff_05_frag_charge_ensemble (its label, continuity and gradient checks are on Cl2-, which
still qualifies).

## 7. Not tested / caveats

- No MD with the scoped window.
- Charged systems where an X2- pair sits next to other close contacts were checked only through
  the Cl2- + water probe of cli_gfnff_05.
- Only net charge -1 qualifies, because it reuses the existing rule. Dianions with a halogen pair
  get no window.

Raw data: scratchpad JSONs (A/B/C/D/E/F/G_*.json, x2_before/after.json), not kept in the repo.
