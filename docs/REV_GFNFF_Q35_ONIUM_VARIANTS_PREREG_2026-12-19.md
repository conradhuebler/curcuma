# RWP-Q Q35 pre-registration: variants of the onium counter-ion check (2026-12-19)

AI-generated pre-registration, no code change, no variant measured. Full text and criteria:
`test_cases/revgfnff_q35/PREREG.md` (untracked run directory, as in Q34). Predecessor:
[REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md](REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md). kcal/mol, kJ/mol in brackets.

## Problem

Condition (d) of the onium rule reads every odd-electron component of an even system as a cation, so radical pairs get
the onium cap. The Q34 check (`en`: the partner must contain an atom with EN above carbon) fixes the radical pairs and the
methanol frames. It fails K3 at WCPT18/ts6h2o, where the partner is C3H5 (WCPT18 24.88 -> 28.38 [104.1 -> 118.7], n = 18). It
also fails at the n2h7 scan (charge +1), where the largest forward step goes 5.15 -> 10.57 [21.5 -> 44.2] (n = 1).

## Variants (values of the existing switch `rev_share_onium_counterion`, 0 new parameters each)

| Mode | Variant | Rule |
|---|---|---|
| `any` | V-a | partner = odd, centre-free, Qf <= 0, holds any non-H atom |
| `en_noparity_charged` | V-b1 | `en` when the system is neutral; no parity route when the system charge is not 0 |
| `en_neutral` | V-b2 | `en` when the system is neutral; b2 when the system charge is not 0 |
| `any_neutral` | V-c | `any` when the system is neutral; b2 when charged |
| `any_q` | V-d | partner = odd, centre-free, holds any non-H atom, any Qf (charge-shifted fragment pairs) |

The PARAM changes from Bool to String; `true`/`false` are kept as `en`/`off`. RevSettings gets an int mode. Plugin ABI
50 -> 51, a single bump for all modes. GPU: counted CPU fallback.

## Criteria

K1-K7 as in Q34, unchanged. New K8:
- (a) frame 1848 and the 22 MD frames must not lose the Q34 gain: |err1848| <= 212.5 + 0.05 [889] and MAD22 <= 50.25 + 0.05
  [210.2]. The remaining gap is reported.
- (b) Six positive controls must equal b2 within 1e-8 Eh: at least 4 new radical pairs with a carbanion-type partner
  (H3O/NH4 + C3H5, NH4/H3O + CH3), NH4 + BH4, and ts6h2o. The negative controls (NH4 + H, H3O + H, frames 1848 and r2 MDmin)
  must equal "rule off".

## Feasibility probes (existing Q34 binary, arms b2/en/off only)

- Of 975 scorecard structures, 19 neutral ones reach the parity route (IL16 12, PX13 2, WCPT18 5). Charged structures:
  0 of 280 reach it on fresh topology. `en` changes one structure, ts6h2o. Every mode except V-b1 accepts at least what `en`
  accepts, so on the whole it can change only {ts6h2o, n2h7, K1, two methanol frames, controls}.
- n2h7: the cost exists only through the frag-ensemble variants (forward en == b2 with the ensemble off). In the backward
  path without the ensemble, the +1 sits on the NH3 group (cap 1.0 by charge) and NH4 gets its cap only through parity. NH3
  with Qf = +1 fails the `Qf <= 0` test.
- Predictions:
  - V-a keeps ts6h2o but not n2h7 (fails PT).
  - V-b1 and V-b2 do not fix ts6h2o, and V-b1 does not fix n2h7 either.
  - V-c and V-d keep both, and are predicted to be bitwise b2 on the whole scorecard (V-d contingent on the n2h7 deduction).
- Constructed controls: b2 gives the cap in all 5 carbanion/BH4 pairs (-130.4 to -151.4 [-546 to -634] vs rule off), `en`
  removes it in all 5.

## Power

A pass is "no harm in the sets". The gain rests on K1 and K2 (4 structures, 2 constructed, n = 1 each). Three questions
are not decidable without a reference calculation:
- V-c vs V-d (they differ only in charged corners; n2h7, n = 1 scan);
- the false positives of the `any` modes (hydrocarbon radical partners);
- the possible double budget at n2h7.

## Decision tree and cost

- None passes: the failed modes are deleted. The operator decides on `en` (recommended: delete).
- One passes: it stays opt-in as a preset candidate; the operator decides.
- Several pass: tie-break by fewer changed structures, then `any_q`.

Cost: one Opus session, about 120 lines; a wide release_m rebuild; plugin rebuild for ABI 51. About 3,500 single points per
mode, below 30 min CPU for all modes. No ORCA, no MD.
