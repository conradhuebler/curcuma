# rev-gfnff stage 3a — the valence share, the budget rule and the bond-well form

🤖 AI-generated, machine-tested only. **Human production testing pending** (the operator removes
this line). Every number below was measured with one frozen binary per package; the run logs and
the per-cell tables are in `test_cases/revgfnff/_log/WORK_STATUS.md`.

Stage 3a modifies the GFN-FF **bond term** so that it survives a bond being made or broken. All
three parts are on by default since Sep 19, 2026:

| part | what it changes | flag | default |
|---|---|---|---|
| 3a(i) | the pair's own CN contribution is taken out of its own r0 | — | on |
| 3a(ii) | a valence SHARE factor multiplies the well | `-gfnff.rev_valence_share` | on |
| 3a(ii) | which share formula | `-gfnff.rev_share_form` | **`conserving`** (was `delivered`) |
| 3a(ii) | a dative donor may grow a budget | `-gfnff.rev_share_donor_rule` | **on** (new) |
| 3a(ii) | hydrogen keeps one valence | `-gfnff.rev_budget_fix_h` | on — but a **no-op** under `conserving` |
| 3a(iii) | the SHAPE of the well | `-gfnff.rev_well_form` | **`mg3`** (was `mg`, before that `gauss`) |

**Absolute energies moved with the well-form flips and relative ones did not.** An MG well carries
its own fitted depth `D = s |k_b|`, so `revgfnff` is further from plain `gfnff` in absolute terms
— caffeine **-4.789915106585** under the current `mg3` default, -4.546943898047 under `mg`,
against `gauss` -4.673521653477 and `gfnff` -4.672737068614. The pooled 167-reaction conformer/S66
guard moves only 1.0341 (`gauss`) -> 1.0439 (`mg`) -> 1.0547 (`mg3`) kcal/mol MAD. Do not compare
an absolute `revgfnff` energy with an absolute `gfnff` one.

---

## 1. The share: why a pairwise well needs one

A GFN-FF bond well is pairwise and knows nothing about the atom's other bonds. At an exchange
transition state X···H···Y both wells are evaluated at full depth, so the pair sum is two wells
where one bond's worth of valence exists. The share multiplies each well by a factor `c_ij` built
from how much of each end's valence its partners already claim.

### 1.1 `delivered` — the left-over rule (the default)

    S_i   = sum_k w_ik g_ik                     the claim of i's partners (w = the term weight)
    Val_i = Val_Z + G(settled_i - Val_Z)        G = softplus, settled = the tight bond order
    f_i   = clip((Val_i - sum_{k != j} w_ik) / w_ij)
    c_ij  = 1 - g_ij (1 - (f_i + f_j)/2)

`f_i` asks what the OTHER partners left over. A saturated equilibrium atom and a lone bond both
clip to exactly 1, so **the equilibrium term is bit-identical** to plain GFN-FF's. This holds for
the share factor of the bond well only; the over-coordination term E_over is separate (section 1.5).

### 1.2 The hydrogen budget (`rev_budget_fix_h`, DEFAULT ON since Sep 18, 2026)

`Val_i = Val_Z + G(settled_i - Val_Z)` is right for a hypervalent centre and wrong for hydrogen: a
bridging H — a just-formed H2 still bonded to its carbon — is a 3c-2e bond with ONE valence, but
the softplus lets its budget reach 2 as soon as the second partner's tight bond order crosses the
settled window, and BOTH of its partial wells go from half share to full share inside one 0.25 fs
step with **no topology event**. With the flag on, `Val_H = 1` exactly and its derivative channel
is zero. **Under the `conserving` share below the flag does nothing**: hydrogen's excess-budget
cap there is `X = 0` by element, so its budget cannot grow whatever the flag says. The numbers in
this section are therefore measured with `-gfnff.rev_share_form delivered -gfnff.rev_well_form
gauss`, which is also how `cli_simplemd_20` now pins its two arms.

Measured on the 20-cell react-MD grid (5 ps, dt 0.25 fs, CSVR, `-threads 1`), on vs off:

| metric | fix_h on (default) | off |
|---|---:|---:|
| max per-step abs(dEpot) outside rebuild intervals | **59.26** kJ/mol | 2593.60 |
| events >= 50 kJ/mol | 487 | 324 |
| max rebuild dE_jump / events >= 50 | 48.6 / **0** | 471.1 / 3 |
| hard swaps (`s >= 0.99` at a `begin_*`) | **0 of 591** | 5 of 478 |
| T_max | **8 306** K | 1.594e8 |
| min r(H-H) ever, c2h6/T2000_f16 | **1.770** a0 | 0.559 |

No falsifier moves: the six hypervalent ions, the equilibrium toggle set, rkt06 (rms 2.7140) and
the FD gradient at rkt06 point 10 (1.194e-08 Eh/A) are bit-identical in both arms, and `gfnff` is
untouched. Regression test: `cli_simplemd_20_gfnff_rev_h_budget` (two-armed — the `false` control
must violate both bounds).

### 1.3 `conserving` — the valence-conserving share (DEFAULT since Sep 19, 2026)

The left-over rule **forfeits** valence: with `w ~ 1` on every partner, one partner too many makes
every pair of that atom see "nothing left", so a five-coordinate carbon hands out 0 of its 4
valences and only the growing budget papers over it. The conserving rule spreads instead:

    f_i   = min(1, Val_i / S_i)                 PER ATOM, C1 smooth min (exact on both sides)
    c_ij  = f_i f_j                             the PRODUCT, not the mean
    Val_i = Val_Z + min(G(S_i - Val_Z), X_i)

so `sum_j f_i w_ij = min(Val_i, S_i)` exactly. `X_i`, the excess budget, is granted by **charge**,
not by element: 0 for H and F, 1 for group 13, `6 - Val_Z` for period >= 3 groups 15-17, and
`clip(Q_i)` otherwise, with `Q_i` the topological (phase-1 EEQ) charge of the atom plus that of its
H partners in this corner. What separates NH4+ (four real bonds) from NH3 + H (no bond) is the
electron count, and the charge is the only electron-count information a force field has.

Two implementation points carry the accuracy:
- the budget is built from the same **wide** `S_i` the share divides by, which is what makes NH4+
  come out at `Val = S` exactly (residual 0.0013 kcal/mol);
- the smooth min is exactly 1 for `Val >= S` (so an equilibrium atom keeps a literal 1.0 and the
  term stays bit-identical) and exactly `Val/S` below `1 - width` (so the conservation identity
  holds where the share bites).

**What it buys** — the class-C radical-adduct falsifier, model minus r2SCAN-3c, both curves
referred to their own d = 3.00 A point:

| scan | delivered, dev min / rms | conserving, dev min / rms |
|---|---|---|
| CH4 + H | -87.0 / 41.8 | **-1.5 / 12.1** |
| NH3 + H | -107.0 / 47.1 | **-1.4 / 5.1** |
| H2O + H | -54.6 / 24.3 | **-3.0 / 13.3** |
| N2H4 + H | -90.4 / 41.0 | **+0.0 / 7.0** |

and on the grid, 487 -> **72** per-step events >= 50 kJ/mol, with `ch4_H/T1000_f10` going
388.4 -> 33.5 kJ/mol and 40 -> 0 events (the carbon-budget snap of the first MD step disappears).
rkt06 rms 2.7140 -> 2.7614; equilibria, ClO4- and BF4- unmoved; FD gradients <= 1.2e-07 Eh/A.
(The falsifier energies of this section still contained the E_over penalty; see 1.5.)

**What it cost until Sep 19, 2026**: a dative or ylidic neutral has a donor with four partners at
a group charge well below 1, so `Val ~ 3.2` against `S ~ 4` and all four of its wells were scaled
by ~0.8 — where the delivered share is inert (0.002-0.017 kcal/mol). The missing physics is that a
dative bond puts a full valence into the acceptor's empty orbital, which the donor's EEQ charge
(~+0.2) cannot express.

### 1.4 The donor rule (`-gfnff.rev_share_donor_rule`, DEFAULT ON, `conserving` only)

An atom is granted `X_i >= 1` if, **in the corner being evaluated**, it has a partner that is
either

- a **group-13** element (B, Al, ...) — an empty p orbital, which no bond count can reveal; or
- an atom carrying **fewer partners than its own nominal sigma valence**, i.e. a free
  coordination site: the amine oxide's 1-coordinate O, the N-ylide's 3-coordinate C.

It is a `max()` against the charge rule, never a replacement, and it applies only where the charge
rule decides — group 13 and the period >= 3 octet expansion already carry a larger cap. Both tests
read the corner's own bond list, so the cap stays a per-corner constant: no new chain-rule term,
and a change is carried by the existing s-blend.

Measured (dev against the share-off arm, kcal/mol; geometries gfn2-optimised):

| system | delivered | conserving, no donor rule | conserving + donor rule |
|---|---:|---:|---:|
| H3N-BH3 | +0.02 | +94.4 | **+0.00** |
| H3N-O (amine oxide) | +0.00 | +73.4 | **+0.00** |
| H3N-CH2 (N-ylide) | +0.00 | +109.5 | **+0.00** |
| H5O2+ (Zundel) | +137.7 | +120.5 | +120.5 (unchanged) |
| N2H7+ | +174.1 | +157.8 | +157.8 (unchanged) |

All three dative/ylide neutrals are bit-identical to the share-off energy with the rule on. The
two proton-shared dimers are not touched by it and stay 16-24 kcal/mol *closer* to the pinned
`gfnff` value than the delivered share is — the bridging H there genuinely is a 3c-2e case, which
is what the share exists for.

**Nothing else moves.** With the rule on, every falsifier is bit-identical to conserving without
it: the four class-C adducts, rkt06 (rms 2.7614), the six hypervalent ions, the 20-cell grid
(902 rebuilds / 216.62 kJ per-step max / 72 events >= 50 / 0 of 449 hard swaps / T_max 11139 K),
the equilibrium toggle set and `gfnff` itself. FD gradient at the new rule's own geometry
(H3N-BH3) is 1.7e-08 Eh/A.

**Scope**: sulfoxides and phosphine oxides need no donor rule — DMSO and Me3P=O are inert in every
arm (+0.00 kcal/mol), because the period >= 3 octet expansion already caps their donor. The rule
is not exercised by any metal (no rev-gfnff reference set contains one) and the proton-shared
dimers remain an open residual: their charge is split over two groups, so neither the charge rule
nor the donor rule grants them a full budget.

### 1.5 E_over measured against the share budget (Oct 17, 2026, 🤖/⚙️)

Until Oct 17, 2026 the over-coordination term (STAGE1) measured `sum_j b2_ij` against the bare
`Val_Z`, not against `Val_Z + X_i`, and counted pairs with a metal end. The falsifier energies
recorded above (hypervalent ions, `WORK_STATUS.md`) therefore contained an E_over penalty at
equilibrium; the falsifier only checked toggle invariance. Now `Val_Z + X_i` (`-gfnff.rev_over_budget`,
default true) and no metal pairs (`-gfnff.rev_over_metal_pairs`, default false). E_over in kcal/mol,
own geometries, old -> new: NH4+ 43.7 -> 0.0, H3O+ 44.1 -> 0.0, CH5+ 20.2 -> 0.18, ClO4- 1174.3 -> 0.0,
BF4- (B-F 1.394 A) 46.2 -> 0.0, BF4- compressed (1.143 A) 686.7 -> 639.5. rkt06 (11 points) E_over 0.000
at every point before and after, rms 1.9191 (own definition, fresh topology; the 2.7140/2.7614 above
is another definition) unchanged. Toggle set (share x fix_h, 5 systems x 4) unchanged. Diagnosis,
benchmark (GMTKN55 WTMAD-2 122.39 -> 103.90, gfnff 92.59) and open residuals:
`test_cases/revgfnff_overcoord/REPORT.md`.

#### 1.5.1 The onium rule (`-gfnff.rev_share_onium_rule`, DEFAULT ON, Oct 17, 2026, 🤖/⚙️)

The charge rule (`qgroup = q_i + sum q_H`) cannot see NR4+/R2OH+: the +1 sits on the alkyl H, and in a
neutral ion pair GFN-FF gives every fragment charge 0 (IL16/227: qgroup -0.024). Such a centre got X = 0, so
the share scaled all its wells by 3/4 (O: 2/3) and E_over charged ~42 kcal/mol at equilibrium. Rule (a `max()`
in `prepareShareCaps()`, like 1.4): N with exactly 4 / O with exactly 3 partners in the corner gets X >= 1 if
(a) closed shell (uhf 0, even electron count), (b) no metal partner, (c) no partner has more partners than
its nominal valence, (d) its bond-list component is a cation (rounded topological charge >= +1 or odd electron
count). Per-corner constant, no new gradient path; the pair-validity gate passes `false`. `false` = Option A
(above) bit-identical, 2647/2647 energies and term tables.

Measured over all 2647 structures (GMTKN55, MOR41, S30L-CI; fresh dir, `-threads 1`): 38 genuine onium
structures, 31 now below 1 kcal/mol E_over, 5 at 1.6-3.7 (IL16 187/202/212/227, PArel/sugar2: an H with a
non-bonded anion/O contact pays, term calibration), S30L-CI 24 AB/B stay at 71 (dication with two counter-ions,
component even, charge 0, (d) does not see it). Structures > 1 kcal/mol 121 -> 88, none new; `gfnff` 2647/2647
bit-identical. GMTKN55 WTMAD-2 103.90 -> 102.59 (gfnff 92.59), MOR41 65.55 unchanged, S30L-CI 10.19 -> 10.23
(n = 30, noise), BH76 42.54 unchanged. Side effect: 7 TS with an ion-pair-like bond list (H3O+/OH-, NH4+/NH2-)
change, the topology cannot tell them from IL16: WCPT18 MAD 59.98 -> 35.15, PX13 374.3 -> 357.6; reference
scan nh3_2_transit keeps a 94 kcal/mol jump between points 8 and 9 (2 of 231 scans move). Without (d) BHDIV10/ts1
moved -119 kcal/mol (rejected). Open: MOR41/PR17 metal-bound amine N stays at f = 0.75 (excluded by (b)); GPU,
react-MD (X changes discretely at a corner switch), gate + onium, triplet onium untested. The diagnosis count
124 / ~60 is corrected to 121 / 38: for 22 frag_charge ensemble structures the term table belongs to the reference
placement, the energy is the weighted sum over variants. Evidence: `test_cases/revgfnff_share_onium/REPORT_onium.md`.

#### 1.5.2 The partner-weighted over-coordination sum (`-gfnff.rev_over_partner_weight`, OPT-IN, Oct 17, 2026, 🤖/⚙️)

At an H-transfer transition state the b2 switch reads both partners of the migrating H as ~0.9 of a bond (hf_3_ts:
H...F 1.163 A, b2 0.909), so the H pays 19.5 kcal/mol AND each F pays 19.5 (116.7 per (HF)3 TS; ~45 kcal/mol per
transferred proton in PX13) although the conserving share already scales the same wells by f = 0.5: the share and
E_over penalise the same partner twice. With the flag, partner j enters atom i's sum as b_ij g_j with
g_j = min(1, Val_j/bo_sum_j) (shareMinOne, C1; chain rule through g_j in `calcOverCoordination()`). A shared H then
counts 0.55 at each end and sees 1.1 itself (penalty ~0); a terminal H on a saturated atom (class-C radical adduct,
the term's purpose) still counts 1. Measured over 2647 structures (`test_cases/revgfnff_share_onium/REPORT_ts.md`):
barriers (6 sets, n = 167) paired d = -7.28 +- 2.71 kcal/mol (PX13 357.6 -> 267.5, WCPT18 35.2 -> 33.7, BHDIV10
29.6 -> 27.9, BH76/BHPERI/INV24 unchanged), WTMAD-2 102.59 -> 100.37, MOR41 and S30L-CI unchanged (max 1.7e-4), no
GMTKN55 subset worse by > 2 SE; B2H6 141 -> 5 kcal/mol, MB16-43/23 -787; class C curves unchanged (<= 4e-4 kcal/mol) except ch4_CH3
(rms vs r2SCAN-3c 397.9 -> 78.1 kcal/mol, but a local pocket at C...C 1.3 A, >= 61 kcal/mol deep, from the topology flip
that plain gfnff shows too and that the plain sum hid under E_over 686 kcal/mol); short class-S H contacts lose
repulsion (ch4_h2o_CO at 2.3 A: r2SCAN-3c 48.4, plain sum 69.5, flag 8.7 kcal/mol; rms worse on 4/4 contact curves).
Evidence (untracked): test_cases/revgfnff_share_onium/takeover_ts/scans. The radical H-abstraction TS of BH76 (X...H...Y with free valence
on X and Y) is NOT changed: there the H still has two full partners. FD gradient (h = 0.002 A) on 10 structures
<= 7e-5 Eh/A. false (default) is bit-identical (2647/2647 energies and term tables); `gfnff` untouched. Not
tested: GPU, react-MD, geometry optimisation.

---

## 2. The bond-well form (`-gfnff.rev_well_form`, DEFAULT `mg3` since Sep 22, 2026)

> The default was `gauss` until Sep 19, 2026, `mg` from Sep 19 to Sep 22, and is **`mg3`** since.
> This section describes the `gauss` -> `mg` step (it is the one that introduced the MG well);
> section 2.3 describes `mg2`/`mg3` and the flip to `mg3`.

The delivered well is `k_b exp(-alpha (r - r0)^2)` times the reactive term weight. Against the
class-A r2SCAN-3c bond scans its break-side RMS is **19.2 kcal/mol** (median over 32 bond types):
a Gaussian has no tail.

Both alternatives are `E = -D (2y - y^2)`:

    mg        y = exp(-(a x + beta x^2)),                    a = sqrt(K / (2D))       closed form
    erfmorse  y = erfc((x - u)/sigma) / erfc(-u/sigma),      u from 2 D h(u/sigma)^2/sigma^2 = K

with `x = r - r0` and `K = 2 alpha |k_b|`, the delivered Gaussian's own force constant. Both have
`E(r0) = -D` and `E'(r0) = 0` identically and reproduce r_min and the curvature **by
construction**, so only the depth scale `s = D/|k_b|` and the tail are fitted — per element pair,
by `scripts/revgfnff_wellfit.py`, on the break side against a **charge-frozen** rest (the Coulomb
drift's sign flips between the static and the react protocol, so a depth fitted on the raw rest
absorbs a charge-model error that is not the well's). The table is
`src/core/energy_calculators/ff_methods/rev_well_table.h`; an element pair with no class-A data
keeps the Gaussian and says so at verbosity 2.

The term weight is **not** applied to these wells — they decay by themselves (fitted `abs(E_pair)`
at the last grid point: median 0.000, max 0.69 kcal/mol), so multiplying by it would truncate the
tail the fit just put there. The inner side is capped at `y = 2` (C1, exact below y = 1.6), which
bounds the well in `[-D, 0]` exactly as the Gaussian is in `[k_b, 0]`; the repulsive wall stays
the repulsion term's job.

| row | gauss | mg | erfmorse |
|---|---:|---:|---:|
| class-A median break rms (offline fit, per system) | 19.24 | **2.07** | **2.13** |
| class-A median rms (harness, per-element-pair table) | 24.49 | **19.50** | **19.21** |
| class-A median dev D_e / r90 | -25.53 / -0.330 | **-12.74 / -0.058** | **-13.13 / -0.068** |
| guard, pooled MAD over 167 conformer/S66 reactions | **1.0341** | 1.0439 | 1.0427 |
| max equilibrium bond-length shift | — | 0.0063 A | 0.0067 A |
| class D dE_MAD / grad_RMS | **4.980** / 16.599 | 5.152 / **16.376** | 5.184 / 16.494 |
| 20-cell grid, events >= 50 kJ / max dE_jump | 487 / 48.6 | 458 / 49.7 | 567 / **58.3** |
| wall time over the grid (setup cached) | 17.39 s | 17.03 s | 17.33 s |

**The two forms are indistinguishable on the data** (the fitted rms differs by at most 0.85 over
32 curves) and **MG is the cheaper one**: its `a` is a closed form, while erf-Morse needs a
bisection for `u`. That bisection is a per-bond SETUP cost and must be cached — before the cache
it cost **1.42x** the whole react-MD wall time against MG's 1.02x. That is why `mg` is the
default and `erfmorse` is not.

The table above is measured with each piece ALONE, i.e. `mg` against the then-default `delivered`
share; it was re-measured on the Sep 19 binary and reproduces row for row.

---

## 2.1 The react-MD tail — the share, not the combination (root-caused Sep 19, 2026)

> **Every time in this section is in the OLD time scale.** It was measured before the MD
> time-step unit fix of Sep 2026, so multiply every "fs" and every duration by **1.9516144** to
> read what was actually simulated: the "dt 0.25 / 0.125 / 0.0625 fs" scan below was really
> 0.488 / 0.244 / 0.122 fs and the "5 ps" cells were 9.76 ps. The mechanism and every relative
> statement are unaffected; the true-fs re-measurement is in section 2.2.

Packages 3 and 4 measured the conserving share and the MG well independently, and on the 20-cell
react-MD grid the two defaults together looked worse than either alone (per-step max 800.12 kJ/mol
against 216.62 and 396.88, T_max 28 392 K). **Package 7 shows that reading was a 20-cell sampling
artefact.** Over 130 cells of the same three systems (every frame, both temperatures, one frozen
binary) the heavy tail belongs to `conserving` with EITHER well form:

| arm (130 cells) | sum reb | median step / kJ | p90 | max / kJ | cells > 100 kJ | T_max / K |
|---|---:|---:|---:|---:|---:|---:|
| gauss + delivered | 9473 | 45.5 | 88.4 | 222.5 | 9 | 8 306 |
| gauss + conserving | 9022 | 42.9 | 116.2 | **1071.3** | 16 | **46 601** |
| mg + delivered | 8636 | 46.8 | 80.6 | 362.6 | 8 | 11 035 |
| **mg + conserving (DEFAULT)** | 9708 | 49.4 | 213.5 | 800.1 | **27** | 28 392 |

`gauss + conserving` reaches 1071.3 kJ/mol on `c2h6/T2000_f7`, a cell the 20-cell grid does not
contain. MG adds **frequency**, not mechanism: 27 cells above 100 kJ against 16 (on c2h6 at 2000 K,
20/25 against 9/25), while its contribution to the mechanism is ~0.6 kJ/mol (below).

**Mechanism**, measured per bond at the worst cell's own event geometry. A transient geminal H2
forms inside the molecule (both hydrogens still on the same carbon). The delivered left-over rule
gives that pair `c = 0.000000` exactly; the conserving rule gives it `c = f_H f_H = 0.5031^2 =
0.2531` on a 0.204 Eh well, i.e. **-136 kJ/mol**. Both rules give the two C-H bonds the same
`c ~ 0.50`, so that one pair is the whole difference. Bond-term energy of the bridged corner
relative to the unbridged one, same geometry: **+124.4** (gauss+delivered) / **+128.6**
(mg+delivered) / **-10.6** (gauss+conserving) / **-11.2** (mg+conserving) kJ/mol. Under
`delivered` the artefact costs 124 kJ/mol and the dynamics is pushed out of it; under `conserving`
it is free, so the molecule visits it 1.5-2.8x as often (125 H-H formations against 52 on 25 c2h6
cells).

**The jump is a blend-window resolution failure, not a step in the potential.** `CURCUMA_BLENDDUMP=1`
shows the break transition of that H-H pair moving `s` from 0.000000 to 0.515777 — half its window —
in ONE 0.25 fs step, for a distance change of 0.09 a0, because the window is a fixed interval in the
bo3 ORDER and the bo3 switch is steepest for the smallest covalent sum: for H-H it is only ~0.175 a0
wide in distance, about two steps for a hydrogen at 2000 K. The corner gap it has to carry is a
median 153 and up to 390 kJ/mol. Halving the time step removes the event completely
(`c2h6/T2000_f0`: 800.1 -> 38.7 -> 13.5 kJ/mol and T_max 28 392 -> 5 579 -> 5 441 K at
dt = 0.25 / 0.125 / 0.0625 fs), and the static potential along the same path changes by only
+5.9 kJ/mol where the MD jumps by +393 — a discontinuity would survive a smaller step.

Context: `-gfnff.rev_valence_share false` on the same 130 cells is median **744.4** kJ/mol, max
7738.5, 87/130 cells above 100 — the share of either form is worth a factor ~15, so this is a choice
between two second-order failure modes. The two rules fail on disjoint motifs: every worst cell of
the delivered arms is `ch4_H` (the artificial radical adduct, 282 -> 20 H-H formations when the
share is flipped), every worst cell of the conserving arms is `c2h6` (the geminal H2). Full
measurement, the falsified hypotheses and a costed option list: `WORK_STATUS.md` package 7.

**Everything else is unaffected by the combination** and equals the MG-alone row: guard 1.0439,
class D 5.152 / 16.376, rkt06 2.72, the equilibrium toggle set 20/20 at dE = 0.000000000,
`gfnff` bit-identical, FD gradients 1.4e-08 to 1.24e-07 Eh/A over five geometries. The four
class-C adducts re-confirm package 4.3's strongest claim — **the conserving share fully
compensates the deeper MG well where the delivered share does not**: dev min / rms
-1.5 / 11.8, -1.4 / 5.1, -3.0 / 13.3, +0.0 / 2.9 under the default, against -89.4 / 43.1,
-110.1 / 48.7, -88.5 / 39.0, -93.6 / 42.8 for `mg + delivered`.

Class A moves **19.50 -> 20.52** median rms (dev D_e -12.74 -> -16.09, r90 -0.058 -> -0.120) under
the combination, and that is **two bond types out of 32**: `ncl3_N-Cl` 20.10 -> 23.57 (worse) and
`hocl_O-Cl` 35.86 -> 33.30 (better), the other 30 bit-identical; the mean rms moves 22.48 ->
22.51. It is the conserving share, not the well form and not the donor rule (identical with
`-gfnff.rev_share_donor_rule false`). The median is a fragile statistic under one large mover.

### 2.2 Recommended MD settings (operating recommendation, not a default change)

> **Every time in this section is a REAL femtosecond.** Sections 2.1 and 2.3 above, and everything
> packages 1 and 6-9 measured, were taken **before** the MD time-step unit fix of Sep 2026
> (`CurcumaUnit::Constants::MD_TIME_UNIT_FS`, `AIChangelog`): `SimpleMD` handed the requested step
> to the integrator without converting femtoseconds into the integrator's own time unit
> `sqrt(amu*A^2/Eh) = 1.9516144 fs`, so **every nominal "fs" in those sections is really
> 1.9516144 fs** and every duration is stretched by the same factor. Section 2.1's dt scan
> "0.25 / 0.125 / 0.0625" was really 0.488 / 0.244 / 0.122 fs, and its "5 ps" cells were 9.76 ps.
> The numbers below replace the recommendation in true femtoseconds.

**Use `-md.time_step 0.0625` for quantitative react-mode MD with the conserving share.** This is
still mitigation option 2 of `WORK_STATUS.md` 7.8, adopted by the operator on 2026-09-20 as a
**recommendation only**: no default value changed, and the transition-window code of section 2.1
was deliberately left alone (redefining the window in distance instead of bond order is a separate,
deferred decision). Only the number changed, and it was re-measured rather than rescaled.

Why 0.0625 fs: the jump of section 2.1 is a resolution failure of the integrator, not a step in the
potential, so a smaller step removes it. The old recommendation of "0.125" was calibrated on a
SINGLE cell and was really 0.244 fs. Re-measured on package 7's **full 130 cells** (c2h6 / ch3nh2 /
ch4_H, every frame, 1000 and 2000 K, 9.758 ps each = the same physical exposure as package 7,
shipped defaults `conserving` + `mg` + donor rule, `-threads 1`, one frozen binary; per-step
|dEpot| with rebuild-containing intervals excluded):

| true `-md.time_step` / fs | sum rebuilds | median / kJ | p90 | max | cells > 100 kJ | cells > 200 kJ | T_max / K |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 9209 | 97.8 | 347.1 | 1133.1 | 64 | 31 | 5.5e7 |
| 0.5 | 10475 | 51.8 | 218.4 | 453.1 | 25 | 16 | 18 928 |
| 0.25 (the effective default, see below) | 9677 | 27.5 | 64.8 | 483.0 | 11 | 9 | 11 948 |
| 0.125 | 13597 | 13.1 | 61.5 | 204.2 | 10 | 1 | 10 405 |
| **0.0625 (recommended)** | 20922 | **6.3** | **16.1** | **78.5** | **0** | **0** | 9 321 |

0.0625 fs is the first true step at which **no** cell exceeds 100 kJ/mol in a single step. It is
also the old threshold rescaled (0.125 / 1.9516 = 0.0640), so the arithmetic prior and the
measurement agree — but the measurement is what the recommendation rests on, because the old value
was a one-cell number. Cost: 4x wall time per picosecond relative to the 0.25 fs cap. No falsifier
moves (the equilibrium, class-A, class-C and gradient checks are time-step independent by
construction), and nothing about the model changes.

**Since Oct 18, 2026 the cap is 0.125 fs (0.03125 fs above 1000 K) and applies only with `topology_mode react`; the text below describes the state of Sep 2026 (0.25 fs for every `revgfnff` run, see `docs/REV_GFNFF_STAGE1.md`, "Time-step cap").** **The effective default was 0.25 fs, and that was a genuine 0.25 fs** (before the unit fix the
same setting integrated 0.488 fs). `-md.time_step` itself defaults to 1.0 fs, but `-method
revgfnff` clamps it to `-md.rev_dt_cap` (default **0.25 fs**, stage 1,
`docs/REV_GFNFF_STAGE1.md`) with a warning. The clock fix therefore improved the default by about
a factor of two in every robust statistic for free — on the same 130 cells the effective default
went from median 51.8 / 25 cells above 100 kJ / T_max 18 928 K (what 0.25 used to integrate) to
27.5 / 11 / 11 948 — but 0.25 fs still sits **outside** the band where the sample is bounded, so
the warning still fires for a plain react run with no flags. `rev_dt_cap`'s default was **not**
changed here; whether to lower it is an operator decision.

`SimpleMD` prints a one-time startup warning (Claude Generated, Sep 2026,
`simplemd.cpp::Initialise`) when **all** of these hold: `-method revgfnff` (or `gfnff-rev`),
`-gfnff.topology_mode react`, `-gfnff.rev_share_form conserving` (the default), and an effective
time step above **0.0625 fs**. The gate is the share form alone — the well form is not the
mechanism (section 2.1) — so `-gfnff.rev_share_form delivered` does not warn with any well form,
and neither does a non-react run. Verified: fires at 0.25 and 0.125, silent at 0.0625 and 0.05,
silent for `delivered` and for plain `gfnff`. The warning is advisory: the spikes are smooth and
bounded, the thermostat recovers, hard swaps stay 0 and every rebuild reports `dE_jump 0.000000`.

**The worst cell of section 2.1 at the corrected clock.** `c2h6/T2000_f0` with the shipped
defaults, the SAME discrete dynamics as package 7 (CSVR per-step ratio 0.025, COM removal every
400 steps, 9.758 ps), varying only the physical step length:

| true dt / fs | rebuilds | per-step max / kJ/mol | steps >= 50 kJ/mol | T_max / K |
|---:|---:|---:|---:|---:|
| 0.4879 (what package 7 called "0.25") | 76 | 800.1 | 62 | 28 392 |
| 0.25 | 102 | 47.8 | 0 | 5 206 |
| 0.125 | 170 | 20.1 | 0 | 5 520 |
| 0.0625 | 82 | 13.2 | 0 | 5 602 |

The first row is reproduced **exactly** on the post-fix binary by scaling every dt-derived setting
by 1.9516144204 (`-md.rev_dt_cap 0 -md.time_step 0.4879036051 -maxtime 9758.072102 -md.coupling
19.516144204 -md.remove_com_motion 195.16144204`), which is the proof that the unit fix changed the
clock and nothing else.

---

## 2.3 Free curvature, r0 re-solve and the bond-order dimension (`mg3` is the DEFAULT since Sep 22, 2026)

Stage 3a(iii) step 2 and stage 3b. Delivered opt-in on Sep 20, 2026; **`mg3` became the default on
Sep 22, 2026** (operator decision, `test_cases/revgfnff/_log/WORK_STATUS.md` package 12).
Same MG well, but `x = r - (r0_model + dr0)` and four parameters per key instead of two:

    s    = D / |k_b|                   depth scale      (fitted)
    beta = the MG tail                                  (fitted)
    ca   = a / sqrt(alpha / s)         curvature scale, K_well = ca^2 * 2 alpha |k_b|   (SOLVED)
    dr0  = offset on the model's own dynamic r0 [A]                                     (SOLVED)

`ca = 1, dr0 = 0` is exactly `mg`, bit-for-bit — the verification the code path was landed with.
`mg2` is keyed on the element pair, `mg3` additionally on the CONTINUOUS bond order
`1 + pibo * (both ends sp ? 2 : 1)` (`Bond::rev_order`), interpolated linearly between the
single/double/triple fits of that pair. The order is a topology constant inside one energy call, so
it adds no geometry derivative and no switch; benzene's C-C reads 1.666 and gets a well between the
single and the double fit. Table: `rev_well_table_v2.h`, generated by the same fit script.

**Neither the curvature nor the offset is fitted, and that is a measured decision.** A free `ca` on
the break-side objective runs to zero (a flat, quartic well bottom) on 8 of 32 bonds; on the full
grid the five compressed points, where the repulsion carries the error, drag the well off. `ca` is
therefore solved in closed form from the measured curvatures, `ca^2 = 1 + (k_ref - k_model)/K_gauss`.
`dr0` solved against the class-A rigid-scan minimum moved the optimised water O-H to 0.9179 A
(reference 0.9644); it is solved against the **relaxed** bond length instead.

| row | gauss | mg (default) | mg2 | mg3 |
|---|---:|---:|---:|---:|
| class-A harness rms, median | 24.68 | 22.15 | **15.83** | **13.22** |
| class-A dev D_e / dev r90 / dev k, median | -25.79 / -0.341 / -169 | -14.32 / -0.066 / -158 | -16.17 / -0.101 / **-44** | **-6.86** / -0.131 / -82 |
| median \|b_model - b_r2SCAN-3c\| over 32 class-A bonds [A] | 0.0293 | 0.0246 | **0.0060** | **0.0044** |
| guard, pooled MAD (167 reactions) | **1.0341** | 1.0439 | 1.0543 | 1.0547 |
| max equilibrium bond-length shift vs gauss (4 molecules) | — | 0.0063 A | 0.0212 A | 0.0212 A |
| class D dE_MAD / grad_RMS (20 systems, mean) | 4.980 / 14.575 | 5.152 / 14.428 | **4.590 / 11.397** | **4.555 / 11.313** |
| rkt06 path rms | 2.3840 | 2.3788 | **2.2665** | **2.2665** |
| FD gradient, worst of 4 points | — | 1.02e-07 | 1.14e-07 | 1.14e-07 |
| 130-cell grid: median step / p90 / max / cells > 100 kJ | 44.1 / 154.3 / 417.2 / 19 | 50.3 / 215.7 / 446.8 / 27 | 51.2 / 214.9 / 432.6 / 21 | 47.4 / 254.2 / 441.3 / 24 |
| 130-cell grid: max dE_jump / n >= 50 | 259.4 / 35 | 272.3 / 14 | 359.8 / 26 | **456.3 / 89** |
| hard swaps (20 cells, CURCUMA_VERB=3) | — | 0 / 623 | 0 / 497 | 0 / 469 |

The free curvature buys the INNER branch (dev k -158 -> -44) and the bond-order split buys the
depth (dev D_e -14.32 -> -6.86). The equilibrium bond lengths move more than `mg`'s **towards the
reference**: the median error against r2SCAN-3c falls by a factor 5-7.

> **The two 130-cell rows above are in the OLD time scale** (see the box in section 2.2): their
> "dt 0.25 fs" was really 0.488 fs. Re-measured in TRUE femtoseconds (package 10, same 130 cells,
> 9.758 ps each, one frozen binary), **the smoothness ordering does not survive** — `mg3` is no
> longer the worst arm, and the absolute severity collapses for all three:
>
> | arm | rebuilds | max dE_jump / kJ | n(jump) >= 50 | rate per 1000 rebuilds | step median | step max | cells > 100 kJ |
> |---|---:|---:|---:|---:|---:|---:|---:|
> | **old clock (real 0.488 fs)** ||||||||
> | mg | 14551 | 304.4 | 24 | 1.65 | 49.4 | 800.1 | 27 |
> | mg2 | 12882 | 352.8 | 37 | 2.87 | 48.3 | 460.9 | 27 |
> | mg3 | 12459 | 440.5 | 72 | **5.78** | 47.3 | 700.1 | 22 |
> | **true 0.25 fs (the effective default)** ||||||||
> | mg | 14506 | 260.5 | 9 | 0.62 | 27.5 | 483.0 | 11 |
> | mg2 | 11801 | 300.6 | 21 | **1.78** | 25.2 | 447.8 | 14 |
> | mg3 | 11780 | 283.5 | 16 | 1.36 | 25.7 | **316.5** | **9** |
> | **true 0.0625 fs (the recommended point)** ||||||||
> | mg | 31371 | 317.2 | 11 | 0.35 | 6.3 | 78.5 | 0 |
> | mg2 | 23695 | 254.4 | 2 | **0.08** | 6.7 | 81.6 | 0 |
> | mg3 | 26712 | 354.0 | 6 | 0.22 | 6.9 | 79.5 | 0 |
>
> At the corrected clock `mg3`'s jump-event rate falls from 3.5x `mg`'s to 2.2x and it swaps places
> with `mg2`; on the per-step statistics `mg3` is the **best** of the three at true 0.25 fs
> (max 316.5 vs 483.0/447.8, 9 cells above 100 kJ vs 11/14). At the recommended 0.0625 fs all three
> have **zero** cells above 100 kJ/mol per step and the ordering is `mg2 < mg3 < mg`, i.e. noise.
> **The "mg3 has a clearly worse tail" argument was an artefact of the too-coarse clock and should
> not weigh in the adoption decision.** The class-A / guard / class-D rows above are time-step
> independent and are unaffected.

**The two costs, stated plainly** (in the old time scale, see the box): the conformer/S66 guard
opens from 1.0341 to 1.0543/1.0547,
twice the +0.0098 the `mg` flip cost; and `mg3`'s rebuild `dE_jump` tail grows to 89 events above
50 kJ/mol against `mg`'s 14. The tail is **not** the new dimension — over 259 rebuilds in five
independent cells, 0 of the 10 rebuilds above 50 kJ/mol involves any change of `rev_order`, while
the 4 rebuilds that do move an order carry at most 0.1 kJ/mol. Forcing the order with the new
diagnostic `-gfnff.rev_well_order_override` and scanning 1.00 -> 3.00 gives a strictly linear
response (largest step over d(order) = 0.05 is 0.7930 kcal/mol against a linear prediction of
0.7929, `|dE/d(order)| <= 15.9` kcal/mol per unit order).

Every number: `test_cases/revgfnff/_log/WORK_STATUS.md` packages 9a / 9b, including the rejected
r0-solve variant and the `dr0 = 0` variant (guard 1.0508/1.0490, but the relaxed bond lengths stay
0.020 A from the reference).

### 2.3.1 The default flip to `mg3` (Sep 22, 2026) and what the alternatives are for

The operator made `mg3` the default on the package-9 accuracy rows, which are time-step
independent, once package 11 had removed the smoothness argument from both sides: over **11 700
paired-replicate react-MD trajectories (780 per arm and per true time step)** neither `mg2` nor
`mg3` is distinguishable from `mg` on the per-step |dEpot| tail at any time step, and the single
trajectory that had been read as "mg3's tail is clearly worse" is a singleton (same cell and arm,
six replicates: 256.8 / 43.4 / 35.8 / 49.9 / 44.7 / 38.5 kJ). What remains is the package-9
accuracy/guard trade, restated for the flip that was actually made, `mg` -> `mg3`:

| row | `mg` (old default) | `mg3` (new default) |
|---|---:|---:|
| class-A harness rms, median | 22.15 | **13.22** |
| class-A dev D_e, median [kcal/mol] | -14.32 | **-6.86** |
| median \|b_model - b_r2SCAN-3c\| over 32 class-A bonds [A] | 0.0246 | **0.0044** |
| class D dE_MAD / grad_RMS (20 systems, mean) | 5.152 / 14.428 | **4.555 / 11.313** |
| rkt06 path rms (conserving / delivered) | 2.3788 / 2.3447 | **2.2665 / 2.2599** |
| guard, pooled MAD over 167 conformer/S66 reactions | **1.0439** | 1.0547 |
| max equilibrium bond-length shift vs `gauss` (4 molecules) | **0.0063 A** | 0.0212 A |

The guard is the one row that gets worse, by +0.011 kcal/mol on a 1.04 kcal/mol MAD; the
equilibrium shift is larger but moves **towards** the reference (the row above it). Every
alternative stays available:

- **`mg`** — the Sep 19 - Sep 22 default, the two-parameter MG well with the curvature and the
  minimum pinned to the delivered Gaussian's. Keep it to reproduce anything measured in that
  window, or when the +0.011 kcal/mol guard cost matters more than the class-A/class-D gain.
- **`mg2`** — the same four-parameter family as `mg3` but keyed on the element pair only, without
  the bond-order dimension. It costs the same guard (1.0543) and is equal or worse than `mg3` on
  every package-9 row, so it is not preferred; it exists to separate "free curvature + r0" from
  "bond order" when attributing a change.
- **`erfmorse`** — the erf-Morse alternative of the same curvature-pinned family as `mg`;
  indistinguishable from `mg` on the data (fitted rms differs by at most 0.85 over 32 curves) but
  more expensive (a per-bond bisection for `u` instead of a closed form). Kept as the independent
  check that the MG functional form is not itself doing the work.
- **`gauss`** — the delivered GFN-FF Gaussian, i.e. the state before stage 3a(iii). It has the
  best guard (1.0341) and no tail at all on the break side (class-A median rms 24.68). Use it to
  reproduce pre-Sep-19 behaviour or to attribute anything to the well form as a whole.

**Open against this default, DIAGNOSED (package 13) — not a defect, the test's statistic is
misleading on this bath.** `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` fails on its dt = 0.125 arm
at the `mg3` default (|slope| 2.95e-3 against a 2.5e-3 floor); the measurement reproduces (also
independently by the orchestrator on two fresh replicates). But `Etot(t)` on this 12-H2/8000K NVE
bath is NOT a drift ramp — it is a step function: one H2 dissociates within the first ~1 ps,
injecting an amount of energy set by its bond well's depth, and the trajectory is then FLAT
(late-window slope consistent with 0) for the remaining 9 ps. The test's fixed-window OLS slope
is therefore a one-time plateau HEIGHT divided by the window, not an ongoing rate, and `mg3`'s
deeper H-H well (`D_e` larger by 0.0141 Eh, 98 % of the observed amplitude difference) makes that
single release bigger — exactly reproducing the "1.6-1.7x higher slope" without any higher
dissipation. Measured separately (dt-scaling, n = 6 replicates/cell), the actual energy-injection
rate scales as dt^2 and is 19-34 % LOWER for `mg3` than `mg` at every dt below 0.25, never higher.
The 2.5e-3 floor also fails the DELIVERED `gauss` well at small dt (1.21e-2 at 0.03125 fs, the
worst of all four arms) and is non-monotone in dt for every arm — it is not diagnosing `mg3`
specifically, or well-posed for any of the new forms. No source change; the test still carries the
old measurement and awaits an operator decision on a better statistic, not a defect fix.
Full detail: `test_cases/revgfnff/_log/MG3_DISSIPATION_STATUS.md`.

---

## 3. What was tested, what was not, what is not implemented

**Tested** (all on the reference sets under `test_cases/revgfnff/ref/`, the GMTKN55 conformer/S66
guard and a 20-cell react-MD grid of c2h6 / ch3nh2 / ch4+H at 1000 and 2000 K): single-point
energies to 12 digits, analytic gradients against central finite differences at four geometries
(equilibrium, an exchange TS, a react-MD runaway frame and a radical-approach point), NVE-relevant
per-step energy continuity, the class-A bond scans, class-D MD frames against r2SCAN-3c, and the
class-C radical approaches.

**NOT tested**: anything containing a metal (the conserving share's element rules do not cover the
d block — a transition metal deliberately keeps the delivered growth, and that carve-out is not
measured; the donor rule is likewise unexercised by any metal); periodic systems; charged species
beyond the six hypervalent ions and the two proton-shared dimers; any well form on a
hydrogen-bonded X-H (the HB alpha modulation is not applied in the new forms, and the class-A set
contains no hydrogen bond); long-time MD stability beyond 5 ps per cell; every combination of the
flags except the ones tabulated above.

**OPEN, measured**:
- the react-MD tail of section 2.1 — **root-caused** (the conserving share makes a transient
  geminal H2 free instead of +124 kJ/mol unfavourable, and the stage-1b break window for an H-H
  pair is only ~2 time steps wide at dt = 0.25 fs), **not fixed**: every remedy is a redesign of
  either the share rule or the transition window. `dt = 0.125 fs` removes it and is now the
  documented recommendation (section 2.2) plus a startup warning; the window redesign is deferred.
  Five costed options in `WORK_STATUS.md` 7.8;
- `ncl3_N-Cl`, the one class-A bond type the conserving share makes worse (rms 20.10 -> 23.57);
- the proton-shared dimers H5O2+ and N2H7+, where the charge is split over two groups so that
  neither the charge rule nor the donor rule grants a full budget — both modes stay 120-158
  kcal/mol from the share-off arm, and `conserving` is only the smaller of the two errors;
- the compressed-BF4- probe, where the share costs +33.4 kcal/mol under `mg` against +18.6 under
  `gauss`. That geometry is documented as a perception question, not a share question
  (`FABLE_BOND_STATE.md`), and is not a regression gate. **Superseded (Sep 29, 2026)**: the
  "+33.4/+18.6" figures were stale (`FABLE_BOND_STATE_2.md` section 0 re-measured the current
  shipped default at +343.6 kcal/mol vs share-off, +895.7 vs the corner's own 4-bond evaluation) -
  and the perception question itself is now RESOLVED, not merely documented: see below.

### 2.3.1 The H-O row re-solved on relaxed O-H lengths: `rev_well_table v3` (Nov 11, 2026; default v3 since Nov 11, 2026, `-gfnff.rev_well_table v2` restores the former rows)

🤖 AI-generated, ⚙️ machine-tested; branch `feature/rev-ho-well-row`, scratchpad r6/. Entry #24 of REV_GFNFF_TODO.md.
Cause (measured): the shipped v2 H-O row (`rev_well_table_v2.h`, dr0 -0.138 A, ca 1.22, fit rms 3.03) was solved on
the class-A rigid-scan minimum of the well against a charge-frozen rest; in the full model the bonded repulsion and
the Coulomb term shift the total minimum, so every relaxed O-H comes out 0.03 to 0.05 A short (water 0.918 A). The
`dr0_fixed` path of `revgfnff_wellfit.py` ("relaxed-geometry solve", package 9a) exists but the shipped row does not
carry its result. `rev_well_table v3` keeps s and beta of the v2 row and re-solves dr0 and ca on the FULL model
(secant on the relaxed O-H length, curvature from a rigid single-bond scan at the relaxed geometry, r2SCAN-3c
targets), per oxygen environment: water-like (O bound only to H: dr0 +0.0170, ca 1.302, solved on water 0.9618 A /
k 1264), alcohol (O bound to a C with four partners, or to N: -0.0170 / 1.2649, mean of methanol and ethanol), acid /
phenol-like (O bound to a C with three partners: +0.0122 / 1.3054, formic acid), O-bound (peroxide) takes the alcohol
row: its own row (+0.1315 / 1.296, solved on H2O2) gave the right O-H but relaxed the O-O bond to 1.73 A (reference
1.469), the base r0 of a peroxide O-H being coupled to the O-O bond through the CN. Only H-O bonds change; v2 is
bit-identical (36/36 structures x gfnff/revgfnff x 1/4 threads against 811d3156). Diagnostic overrides
`rev_well_ho_dr0` / `rev_well_ho_ca` apply one value to every H-O bond.

Relaxed O-H lengths (curcuma -opt from the r2SCAN-3c geometry; deviation model - r2SCAN-3c, A): training (water,
methanol, ethanol, formic acid; n = 5 bonds) v2 -0.032 to -0.044, v3 within 0.0012; H2O2 (training molecule, alcohol
row) v3 -0.025 (v2 -0.051; O-O 1.537 vs 1.469). Test (acetic acid, phenol, ethylene glycol, tert-butanol, glycerol,
hydroxylamine, water dimer, formic acid dimer; n = 15 bonds): v2 -0.033 to -0.051 (max 0.051), v3 -0.0075 to +0.0059
(max 0.0075; target 0.015 met; gfnff +0.006 to +0.022). Stretch curves (r_min / k in kcal/mol/A^2 / E at 1.03 A):
water r2SCAN-3c 0.962 / 1264 / 2.45, v2 0.919 / 1373 / 6.85, v3 0.963 / 1317 / 2.40; methanol 0.963 / 1240 / 2.35,
v2 0.931 / 1411 / 5.27, v3 0.963 / 1288 / 2.33; formic 0.968 / 1244 / 1.97, v3 0.968 / 1344 / 2.03; ethanol v3
0.963 / 1288 / 2.36 (ref 2.24); H2O2 v3 0.950 / 1239 / 3.38 (ref 0.967 / 1253 / 2.01).
Monomer deformation of the 98 thermal water clusters (600 monomers): E1 error per cluster v2 +8.96 -> v3 +0.14
kcal/mol (gfnff -1.83); revgfnff-own 200 K monomers (n = 144): -4.70 -> +0.34 per monomer. Many-body rms with the
cooperativity term unchanged (0.58 thermal, 1.00 dataset), so its coefficients need no refit. Thermal-cluster total
binding error (median, n = 98): +3.41 (v2 + term) -> -3.15 (v3 + term): the two-body overbinding (E2 -3.29) is now
exposed. Class-A harness (`revgfnff_classa.py`, 40 bond types): median rms 12.12 for v2 and v3 (unchanged; the
rows h2o_O-H 18.2 -> 17.1, ch3oh_HO-H 3.3 -> 8.0: the break-side objective the v2 row was fitted to gets worse,
the relaxed length right). Gradient FD gate (`# energy` header, revgfnff v3): dimer 1.1e-11, methanol 1.4e-11, formic
dimer 9e-12, H3O+(H2O)3 with -charge 1 1e-11 Eh/A.
Validation matrix (guard9, revgfnff with hb_coop_term on, pooled MAD kcal/mol, n): conformers (285) v2 1.582 ->
v3 1.543, NCI (261) 5.309 -> 4.157, charged NCI (43) 41.960 -> 40.896, IDISP 20.72 = ; sets moving by more than 0.10:
WATER27 27.02 -> 15.91, CHB6 60.78 -> 52.73, BUT14DIOL 1.64 -> 1.41, PCONF21 2.03 -> 1.80, AHB21 14.28 -> 14.40,
**SCONF 1.39 -> 1.78 (+0.39, over the +0.2 rule)**: the v2 SCONF value rests on sugar O-H bonds 0.035 A too short
(gfnff 2.24), so it is error compensation, but the rule is the operator's. Barriers / isomerisations / closed-shell
reactions (guard10, n = 190 / 102 / 301): 51.60 -> 52.56 (+1.9 %), 40.19 -> 39.47 (-1.8 %), 222.2 -> 222.0 (-0.1 %);
sets over 2 %: WCPT18 35.2 -> 40.0 (+14 %, proton-transfer barriers), BH76 44.0 -> 45.1, BHDIV10 29.6 -> 30.5,
ISO34 33.6 -> 35.2, G2RC 54.1 -> 56.6, FH51 41.5 -> 42.5; better: TAUT15 37.4 -> 30.6, ISOL24 56.6 -> 55.1. All of
these sets are tests, not fit targets. Pressure of the gfnff-equilibrated 432-water box (revgfnff, cell, 298 K frame):
analytic configurational -109 576 bar (v2) -> -29 193 bar (v3); the finite-difference -dE/dV (isotropic +-0.2 %) gives
-112 474 -> -32 091: the v3 - v2 difference agrees to 1 bar (80 383 vs 80 384), the common 2 900 bar offset is the
cell-dependent cutoff handling of the single points, not the well. Not run: the liquid (the rule "only after (a) to
(g)" is not met by SCONF; the running liquid campaign blocks the cores anyway), GPU, charged species beyond the
H3O+ cluster, metals.
ctest labels gfnff, rev, react, pbc with the v3 build (default v2): 144 of 144 passed, `cli_gfnff_04_rev_well_form` unchanged (its reference is the v2 default).

### 2.4 The pair-validity gate (Sep 29, 2026) resolves the compressed-BF4- perception question

`FABLE_BOND_STATE_2.md` section 2.1-rev's VALID(i,j,b) rule - a per-corner, geometry-free test of
whether a perceived bonded pair is a genuine bond or a closed-shell repulsion (BF4-'s six spurious
F...F contacts; a hot react-MD trajectory's geminal H...H "bond") - is implemented as
`-gfnff.rev_pair_validity` (default off). An invalid pair's corner is regenerated from the reduced
bond list (hybridisation/angles/torsions/pi-systems/EEQ all freshly derived), reusing the existing
`m_forced_bonds` corner-forcing seam every react-mode corner already goes through - no new
architecture needed. With the gate on, the compressed-BF4- probe reproduces its own 4-bond
topology's energy **bit-for-bit** (`-1.25025415` Eh), and over the full reference set (GMTKN55
2462 + MOR41 285 + S30L-CI 90 structures) exactly the 5 structures the offline sweep predicted
move (`PX13/hf_2_ts` + 4 named `MB16-43` clusters), nothing else - bit-identical with the flag
off. Full acceptance table, the react-mode MD smoothness measurement (max per-step |dEpot| 70.5 ->
14.3 kJ/mol on the extracted geminal-H...H frame) and a bug found+fixed on a live react-mode
corner: `test_cases/revgfnff/_log/PAIR_VALIDITY_IMPL_STATUS.md`. Implementation:
`src/core/energy_calculators/ff_methods/gfnff_pair_validity.cpp`.

**Implemented since Sep 20, 2026, OPT-IN (section 2.3)**: the second step of stage 3a(iii)
(`rev_well_form mg2`, free curvature + r0 re-solve) and the **bond-order-resolved well table**
(`mg3`). The shipped default `mg` is still keyed on the element pair, so under it C-C, C=C and C#C
share one median (per-system `s` 1.18 / 1.01 / 0.91) — that remains true until the operator flips a
default.

**NOT implemented / not covered by mg2/mg3**: the HB alpha modulation in any new form; a second
Newton iteration of the r0 re-solve (residual median 0.0060 A); anything the class-A set does not
contain (metals, hydrogen bonds, charged species, periodic systems); and the C-H / H-O keys still
average two systems each, which is a HYBRIDISATION difference (sp3 vs sp C-H, water vs methanol
O-H) that a bond-ORDER dimension cannot separate.

### 2.5 Q5, the hydrogen-perception rule set (Sep 29, 2026, opt-in)

`FABLE_BOND_STATE_2.md` section 7/7.6 ("Q5"): a bridging hydrogen (an X-H-Y 3c-4e/3c-2e bond, a
migrating H) is given `hyb=1` ("sp") by the topology perception, which lets it trigger four rules
meant for a genuine sp centre and not for an exchange intermediate - `-gfnff.rev_h_scope`
(default off) removes them, one PARAM per rule (`rev_h_scope_h1/h2/r1`, all default true, read
only when the master is on):
- **H1**: every atom with `Z==1` reads the terminal-H bond-strength column `bsmat[hyb_X][0]`
  instead of the "sp" column, whatever its partner count (tests the element, never the periodic
  group, so Li/Na/K are untouched). Implemented narrowly, at the bond-strength lookup and the
  `is_bridge` 0.30-scaling gate only (`getGFNFFBondParameters`) - NOT as a blanket override of the
  hybridisation array, which was tried first and reverted: it also changes the r0 "shift"
  correction (an unrelated hybridisation-keyed term), moving the exactly-collinear rkt06 H+H2 path
  by ~0.013 Eh where the falsifier requires 0.00. Subsumes the narrower, pre-existing
  `-gfnff.rev_h_not_sp` for real hydrogen (kept, unchanged, as the mechanism reachable when
  `rev_h_scope_h1` is off).
- **H2**: no GFN-FF angle term is ever centred on a `Z==1` atom (`generateAnglesNative`). Needed
  together with H1, which was tried alone once before and rejected for exactly this reason (a
  spurious tetrahedral `theta0`; see the note at `determineHybridizationFortran`'s return).
- **R1**: ring enumeration excludes every `Z==1` atom entirely, on an H-free copy of the metal-free
  adjacency list fed to `findSmallestRings` - clears `ringf` AND the 3-ring `fxh` correction on
  every bond of a bridged carbon at once (bridging and sibling C-H alike), since `fxh` is keyed on
  the carbon's own ring membership.
- **P1**: a `Z==1` atom never counts as an sp/sp2 "picon" neighbour (`detectPiSystems`); a
  structural consequence of H1 that still needs its own explicit skip since H1 does not touch the
  hybridisation array (no separate PARAM - there is no independent code path to gate).

Bit-identical when off (GMTKN55 2462 + MOR41 285 + S30L-CI 90 structures, 0 moved); on, exactly
the 80 structures with a genuinely 2+-coordinate hydrogen in the EVALUATED (pass-2, never pass-1)
topology move (79 + `MB16-43/34`, a mu3-bridging hydride where the rule is a near-total no-op).
FHF- De -120.6 -> -77.6 kcal/mol (predicted -76.9); the exactly-collinear rkt06 path is 0.00 at
every point measured, both the symmetric TS and an asymmetric point (H-H bond strength is a pure
`Z==1&&Z==1` check, independent of hybridisation). One of the seven pass-1-only structures the
design's own offline verification named as required-bit-identical genuinely is NOT
(`WATER27/OHmH2O`) - root-caused to the unrelated `-gfnff.frag_charge_model ensemble` default
(Sep 24, 2026), which spawns independent sub-`GFNFF` topology evaluations that Q5 correctly and
consistently applies to as well; with `-gfnff.frag_charge_model reference` that structure is
bit-identical too. Full acceptance table, the CH5+/B2H6 probe numbers and the sweep methodology:
`test_cases/revgfnff/_log/H_SCOPE_IMPL_STATUS.md`. Implementation: three call sites in
`gfnff_method.cpp` (`determineHybridizationFortran`, `generateAnglesNative`,
`calculateTopologyInfoOnce`'s ring-building block, `detectPiSystems`); PARAMs and `RevSettings`
fields in `gfnff.h`/`ff_workspace.h`.

### 2.6 React 1,3 formation: distance guard and free-valence gate (Oct 2026; gate DEFAULT ON since Oct 23, guard opt-in, 🤖/⚙️)

**Cause.** In `topology_mode react` a topological 1,3 pair (common SETTLED neighbour) becomes a formation
candidate at bond order `rev_bo13_form` 0.1 = 1.611x the covalent sum (`detectReactiveBondChanges()`). The five
5-ring 1,3 pairs of caffeine rest at 1.42-1.57x, so they form and revert from t = 0: release, NVE 300 K,
dt 0.25/0.125, n=6: 1.63/1.57 rebuilds per step, collapse (Epot_min <= -100 kJ/mol) 3/6 and 3/6; 1000 and
2000 K 6/6. Measurements: `test_cases/revgfnff_caffeine_react/REPORT.md`, `pos/REPORT_pos.md`, `REPORT_valenz.md` (untracked).

Two switches, introduced with defaults off (PARAM, `m_parameters.value()` fallback and member initialiser); the gate is ON since Oct 23, 2026 (below):

- `-gfnff.rev_bo13_guard` (+ `rev_bo13_form_guard` 0.7 = 1.31x, `rev_bo13_revert_guard` 0.5 = 1.40x): a pure
  distance guard. Caffeine 0/36 collapse (300/1000/2000 K x dt 0.25/0.125, n=6), but it loses real ring closures:
  pooled key events of the positive controls 45/54 -> 12/54 (trimethylene 1000 K 6/6 -> 0/6). No distance threshold
  separates the two sides (the real pair starts at 1.655x, caffeine rests at 1.42-1.57x).
- `-gfnff.rev_bo13_valence` (+ `rev_bo13_valence_rule any|both`, `rev_bo13_valence_free` 0.5): a 1,3 pair may form
  only if a partner has free valence Val_Z - sum of the continuous orders of its settled bonds >= 0.5 (topology
  constants only, energy of a fixed topology unchanged; FD max |fd - an| 2.2e-6 to 3.1e-6 Eh/A over 8 frames).
  Caffeine 0/36 collapse, max 0.0003 rebuilds per step; six ring systems 300 K 0/18 collapse, 0 rebuilds;
  positive controls 9/9 cells kept, pooled 45/54 -> 47/54 (trimethylene, homoallyl radical, ethyl cation, n=6 each).

**Limits of the valence gate (measured, n=6 per cell).** It loses allyl cation -> cyclopropyl cation (2000 K
6/6 -> 0/6), cyclopropylcarbinyl -> bicyclobutane (5/6 -> 1/6) and every 1,3 event between two saturated atoms by
construction: geminal H shifts (trimethylene 3000 K 3/6 -> 0/6), H2 elimination from CH4 (CH4 3000 K 44.2 -> 0.3
rebuilds/ps). Whether those events are real or over-binding artefacts is open (no QM barrier). Methanol dimer
2000 K: 1/6 collapse to -534 kJ/mol, mechanism outside the rule (O-H after a C-H break). `both` and
valence + guard lose real events (23/54, 10/54). Not tested: GPU, periodic systems, explicit spin, carbenes,
metals, systems above 24 atoms, runs longer than 10 ps.

**Takeover into the main tree (Oct 23, 2026).** Switches off: `gfnff` and `revgfnff -sp` 2647/2647 bit-identical
to the previous binary; caffeine react 300 K 200 fs dt 0.125: 1601 rows, columns 0-12 identical, 3064 rebuilds in
both. Switches on, caffeine NVE 300 K 5 ps dt 0.125, n=3 per switch: 0 rebuilds, no collapse, Tmax/T 1.02,
|drift| <= 1.0e-7 Eh/ps. Test `cli_simplemd_22_gfnff_rev_bo13_valence` (caffeine gate on <= 0.1 rebuilds per step,
gate off > 0.5 as control, trimethylene 1000 K closes C1-C3; about 5 s). Default stayed off until a QM reference
decided the geminal events (done, below).

**QM reference for the gated events (Oct 23, 2026, 🤖 AI-generated, ⚙️ machine-measured).** ORCA 6.1 r2SCAN-3c,
electronic energies without ZPE, kcal/mol, **one path per case (n=1)**; rates are TST with prefactor 1e13/s, events
per molecule per 10 ps; literature values were not checked. FF energies on the ORCA frames from the binary without
the gate (`ebebe41a`). Raw data: `test_cases/revgfnff_caffeine_react/qm/REPORT_qm.md`, `qm2/REPORT_qm2.md` (untracked).

- CH4 -> CH2 + H2 (geminal H-H, gated): no saddle, barrier = endothermicity, 114 to triplet CH2 + H2, 137 singlet
  (S-T gap 23.7, probably too large); both > 100, TST 5e-7 at 3000 K: not reachable, the gate is right. revgfnff
  gives 60.5 (gfnff 75, gfn2 141): about 77 too cheap.
- Cyclopropane -> propene (H shift in the closed ring, gated): UKS broken-symmetry TS +67.7 (one imaginary mode, IRC
  reaches propene and open trimethylene, not cyclopropane). TST 4e-6 at 2000 K, 1.2e-3 at 3000 K; the ungated base
  arm shows it in 3/6 runs per 10 ps at 3000 K, about 3 orders of magnitude too often. revgfnff energetics wrong:
  ring opening 105.5 at 2.6 A and rising vs 56.3; along the closed-shell carbene-path scan max 133 (react) to 169
  (constant topology) vs 75.0.
- Trimethylene -> cyclopropane: real, barrier <= 5.9 (upper bound, BS scan); the gate keeps it (6/6 -> 6/6 at
  1000/2000/3000 K, n=6, `REPORT_valenz.md`). Reaction energy revgfnff -124 vs -56. Correction: `qm2/REPORT_qm2.md`
  states the gate suppresses this ring closure; that is wrong, the suppressed event is the H shift in the closed ring.
- Allyl+ -> cyclopropyl+ (gated): no minimum at cyclopropyl+ (monotone in both directions, +29 to +33), only a
  transient visit. revgfnff reaction energy -38.5 vs about +30 (wrong sign).
- Cyclopropylcarbinyl -> "bicyclobutane" (gated): the revgfnff event (new bond without a break) is unphysical; the
  real counterpart is ring expansion to cyclobutyl, TS +49.1 (one imaginary mode, IRC connects), rare (4e-4 at
  2000 K); revgfnff rises to +116 along that scan.
- Not computed: MECP, CCSD(T), NEB; IRCs incomplete, scans with branch jumps are upper bounds.
- Reading: every gated event is unreachable, rare (<= 1e-3 per 10 ps) or not a minimum; the ring closure the gate
  must keep is kept. Separately, revgfnff energetics of H2 formation, ring opening/closing and the cyclopropyl cation is off by
  49-77 kcal/mol (energetics defect, `TODO.md`); the gate hides this in MD, it does not fix it.

**5k diagnosis of the energetics defect (Oct 23, 2026, 🤖 AI-generated, ⚙️ machine-measured, no code change).** Single
points with term decomposition on the 8 ORCA paths (188 frames, r2SCAN-3c without ZPE, n=1 path each; release
f8375bf5). The bond term carries the endpoint error on all 8 paths; it is well-depth bookkeeping: broken + formed +
re-parametrised remaining wells. GFN-FF gives a three-coordinate C without pi partner sp2 parameters, so at ORCA
geometries the C-H BDE of CH4 is 77.7 (revgfnff) / 75.3 (gfnff) vs 108.3, ethane C-C 47.5 / 31.6 vs 89.0; CH3
tet -> planar relaxes by 27.3 vs 7.5; 3-ring C-C wells are 18-21 shallower than ethane's. The base error is GFN-FF
(mean |endpoint error| over the 7 ungated paths: gfnff 49.4, revgfnff per-frame topology 66.0, react 72.9; MAE over
188 frames 24.6 / 33.5 / 30.9; gfn2 14.7 / 8.3); the mg3 well form amplifies it in the same direction. Options with
costs (fresh release baseline, n = 1505 GMTKN55 reactions): `-gfnff.rev_well_form mg` endpoint 72.9 -> 61.2, MAE
30.9 -> 28.0, GMTKN55 paired |error| +2.97 (2 SE 2.06), MOR41 +3.03 (5.45), S30L-CI +0.19 (0.86), BH76 -0.97 (2.35);
no sp2 re-parametrisation without pi partner, or an under-coordination term with one parameter p_C (draft 5k-b);
dropping the 3-ring well correction; a refit of the mg3 table (excluded). Raw data and report:
test_cases/revgfnff_caffeine_react/REPORT_5k.md and 5k/ (untracked). Side finding: test_cases/revgfnff_bench/
energies_bench.json belongs to build_bench/curcuma 853839bc (revgfnff 1081/2647 equal to release), so it is not a
baseline for the current binary.

**Default flip (Oct 23, 2026, 🤖/⚙️): `-gfnff.rev_bo13_valence` is ON by default** (PARAM `gfnff.h`, member
initialiser `gfnff.h`, fallback `gfnff_method.cpp::setupRevSettings`); the guard stays off. Read only by `revgfnff`
in `topology_mode react`; `-gfnff.rev_bo13_valence false` restores the previous scan bit for bit (test 17, test 20
pinned arms: identical rows and rebuild counts). **Blocked by construction**: every 1,3 formation between two
saturated atoms - geminal H-H (H2 loss from CH4), H shifts inside a saturated ring (cyclopropane -> propene),
concerted eliminations and additions (N2 + 3 H2: N1-H4 across a bridging H). Acceptance (release binary
`f8375bf5`, previous `a293de1e`, n per cell as given):
- single points: `gfnff` and `revgfnff -sp` 2647/2647 bit-identical to the previous binary and to `rel_F.json`;
- `ctest -R "gfnff|rev|cli_simplemd"` 96/96. Changed: test 17 (N2 + 3 H2, 3500 K) 96 -> 364 rebuilds, criteria
  still met (median |dE_jump| 0.0, T_max 5.1 kK); test 20 lost its subject (bridging H on carbon, 44/58/24 -> 0
  rebuilds), so its pinned arms now pin the gate off (bit-identical to before), shipped arm 0 rebuilds, 4.33 kJ/mol;
  test 22 sets the switch explicitly in every case;
- caffeine NVE 5 ps, 300/1000/2000 K x dt 0.25/0.125, n=3: 0/18 collapse, max 0.0007 rebuilds per step, |drift|
  <= 4.0e-6 Eh/ps;
- CH4/NH3/H2O 2000 K 5 ps n=3: NVE bit-identical to the previous binary (no event in either arm); CSVR runtime
  equal within 2 SE (e.g. CH4 9.0 +- 0.1 vs 9.1 +- 0.2 s), previous binary 2-6 rebuilds per run, now 0;
- positive controls (CSVR 10 ps, 1000/2000/3000 K, n=6): 9/9 key cells kept, pooled 47/54 vs base 45/54; runs
  bit-identical to the worktree gate arm (54/54);
- trisaccharide C18H32O16 (66 atoms) NVE 300 K 2 ps n=2: 0 rebuilds, no collapse, 11.3 s vs 133.7 s (previous
  binary 322/362 rebuilds of ring 1,3 pairs).
Not tested with the default on: GPU, periodic systems, charged/open-shell systems beyond the controls, > 66 atoms,
> 10 ps, explicit spin, carbenes, metals. Raw data: `test_cases/revgfnff_caffeine_react/defon/` (untracked).

### 2.7 G0 work package 1: the `mixed` well form (Nov 17, 2026, 🤖 AI-generated, ⚙️ machine-tested, OPT-IN, default stays `mg3`)

(Numbered 2.7 because 2.4 is taken.) `-gfnff.rev_well_form mixed`: the delivered Gaussian for every bond, the mg3 well
only for the pairs of `rev_well_mixed_pairs` (default `H-O`, all orders, so no switch in the continuous order), with
`rev_well_mixed_depth gauss` (default: D = |k_b|, s = 1) and `rev_well_mixed_hb true` (default: the Gaussian's
egbond_hb softening carried over as a -> a sqrt(1 - 0.1 hb_cn_H), with its gradient). With s = 1 the v3 rows relax the
water O-H to 0.9646 A, so the same v3 solve was re-run on the s = 1 well (water +0.0242 A / ca 1.4127, alcohol -0.0019 /
1.4313 = mean of methanol and ethanol, acid +0.0204 / 1.4322, peroxide = alcohol); `rev_well_table v2` or depth `mg3`
keep the old rows. Raw data and scripts: session scratchpad `well_form/` (BERICHT.md).

**Diagnosis (fixed geometry, per-bond dumps, n = reactions).** E(mg3) - E(gauss) is the bond term alone (residual 0.000
kcal/mol on every additive set) and is almost entirely DEPTH: mg3's D = s |k_b| with s from the order-resolved table.
ISO34 (34): mean |dE| 28.4, depth part 28.3, shape part 1.4; TAUT15 (15) 10.3 / 10.7 / 1.9; C60ISO (9) 6.9 / 7.7 / 0.8;
the conformer sets carry no depth term, only shape (BUT14DIOL 0.34, PCONF21 0.56 mean |dE|). Depth shift per bond at
the Gaussian minimum (median bond of the class, kcal/mol): C=O -66.5, H-O -47.7 (s 1.55), C-O(ar) -30.2, C-Cl -27.8,
C-C -16.8, C(ar)-C(ar) -11.4, C-N(ar) +17.8, C=N +35.4, H-C -3.3, H-N -4.4; mg3 curvatures 1.1-1.8x the Gaussian's,
minima +0.05 A for C-C/C-N/C-O. Answer to the counter-question: `mg` has the Gaussian's r_min and curvature but its
element-pair s is ~1 for C-C (1.008) and C-H (1.025), while mg3 splits by order (C-C single 1.17, C=O 1.47), so mean
|E(mg) - E(gauss)| on ISO34 is 9.5 against 28.4 for mg3 (MAD 26.04 against 35.22). The same depth that breaks
isomerisations carries mg3's gains on DARC, DC13, MB16-43, G2RC, FH51, BHDIV10, BHPERI.

**Variants** (B rejected on the fixed-geometry prescreen from the per-bond dumps, exact where the bond term is additive -
it reproduces the measured A and A_s1 ISO34/TAUT15/conformer MADs to 0.01 - and approximate on sets with share-scaled
structures, BH76/WATER27/MB16-43): A = H-O mg3 full depth: ISO34 23.43, BH76RC 49.90, BHDIV10 45.51; B = A + the pairs whose relaxed length mg3 hits
> 0.01 A better (C=C, C-N, C=N, C-O, C-F, C-Cl, N-N, N-O, X-X, H-H, H-Cl): ISO34 28.69, TAUT15 34.26, ALK8 60.84, PCONF21
1.93; B with s = 1: ISO34 23.05, PCONF21 1.91, MB16-43 561; C (inner gauss, outer mg3) not built: A_s1/mixed keep all
three barrier sets better than gfnff (the brief's condition for C).

| set (n) | mg3 (default) | A_s1 (hb off) | **mixed** | gauss | gfnff |
|---|---:|---:|---:|---:|---:|
| ISO34 (34) / BH76RC (30) | 35.22 / 53.13 | 21.51 / 45.49 | 21.51 / 45.49 | 21.29 / 45.66 | 21.31 / 45.60 |
| C60ISO (9) / TAUT15 (15) / RSE43 (43) / CDIE20 (20) | 26.81 / 30.57 / 24.38 / 6.65 | 19.97 / 27.52 / 22.50 / 5.44 | 19.97 / 27.46 / 22.50 / 5.44 | 19.97 / 27.44 / 22.47 / 5.44 | 19.58 / 27.45 / 22.50 / 5.42 |
| BUT14DIOL (64) / PCONF21 (18) / Amino20x4 (80) | 1.41 / 1.80 / 1.71 | 1.43 / 1.74 / 1.57 | 1.16 / 1.70 / 1.59 | 1.14 / 1.65 / 1.59 | 1.15 / 1.65 / 1.59 |
| SCONF (17) / ICONF (17) / PArel (20) | 1.78 / 3.06 / 40.72 | 1.70 / 3.18 / 36.53 | 2.32 / 3.11 / 36.60 | 2.51 / 3.13 / 36.87 | 2.24 / 2.85 / 22.55 |
| BH76 (72) / BHPERI (26) / BHDIV10 (10) | 44.74 / 28.42 / 30.54 | 40.03 / 30.34 / 37.59 | 40.03 / 30.34 / 37.62 | 40.00 / 30.34 / 37.91 | 49.58 / 35.42 / 39.89 |
| WATER27 (27) / neutral (14) / H3O+ (5) | 8.67 / 5.77 / 6.08 | 9.65 / 5.73 / 8.92 | 7.42 / 2.33 / 8.53 | 7.00 / 3.01 / 8.26 | 21.37 / 13.38 / 27.84 |
| AHB21 (21) / CHB6 (6) / HAL59 (59) / ALK8 (7) / AL2X6 (6) | 11.08 / 2.41 / 7.61 / 54.87 / 58.63 | 9.11 / 2.41 / 7.12 / 53.16 / 58.69 | 9.00 / 2.41 / 7.12 / 53.16 / 58.69 | 9.06 / 2.41 / 7.12 / 53.16 / 58.69 | 10.32 / 51.36 / 4.01 / 53.15 / 59.01 |
| MB16-43 (42) / MOR41 (41) | 327.78 / 58.49 | 375.87 / 58.74 | 375.96 / 58.74 | 375.74 / 58.80 | 388.34 / 62.57 |
| DARC (14) / DC13 (13) / G2RC (25) / FH51 (50) | 70.95 / 92.23 / 56.59 / 42.54 | 132.15 / 138.56 / 60.41 / 45.38 | 132.15 / 138.54 / 60.40 / 45.38 | 132.15 / 138.51 / 60.29 / 45.73 | 132.37 / 138.59 / 60.19 / 45.55 |
| sugar DLPNO Spearman train (174) / test (171) | 0.69 / 0.41 | 0.71 / 0.43 | 0.67 / 0.40 | 0.65 / 0.38 | 0.67 / 0.39 |
| pooled conformers (279) / isomerisation (102) / barriers (190) / closed-shell reactions (320) | 1.57 / 39.56 / 52.43 / 157.20 | 1.54 / 34.32 / 44.57 / 169.47 | 1.51 / 34.33 / 44.59 / 169.48 | 1.52 / 34.25 / 44.47 / 169.51 | 1.49 / 31.45 / 39.99 / 171.38 |

Geometry (`-opt`, A): water O-H 0.9617 (default) / 0.9618 (mixed) / 0.9727 (gauss), HOH 106.18 / 106.18 / 106.12; 22 O-H
bonds of 13 molecules against r2SCAN-3c: training max 0.0012 for default and mixed, test max without H2O2 0.0075
(default) / 0.0059 (mixed, the H-bonded donors move towards the reference: formic dimer -0.0075 -> -0.0033, water dimer
donor -0.0058 -> -0.0019); WATER27 001-006 optimised binding energies overbind more with mixed (hexamer 49.69 against
48.26 default, ref 46.00), O...O +0.002 A. Liquid density not run (operator).

**Conflicts that remain (not set as default):** ISO34 +0.20 over gfnff (the H-O shape at fixed geometry); SCONF 2.32
against 2.24 and sugar ranks -0.01/-0.02 (with `rev_well_mixed_hb false` both pass, but then BUT14DIOL 1.43, PCONF21
1.74 and WATER27 9.65 fail); MB16-43 +48 and MOR41 +0.25 against the default, DARC/DC13/G2RC/FH51/BHDIV10/BHPERI lose
mg3's depth gains (back to gfnff level); WATER27 H3O+ clusters 6.08 -> 8.53 (n = 5); ICONF and PArel are not the well.
Checks: 2503 GMTKN55 structures bitwise (printed energy) for default and gfnff against 862b3bbb, 10 structures with
`-gfnff.rev_well_form mg3` explicit / default / gfnff / 4 threads identical gradient files; FD gate of the assembled
surface (Richardson, h 1e-3 A, 6 structures incl. donors, H3O+, OH-, O-H at 1.30/1.60 A) worst 8.5e-12 Eh/A; permutation
equal to the default; ctest -L gfnff|rev|react 152/154 (cli_simplemd_18, cli_confsearch_03 fail with the old binary too);
react jump stats median 0.2 kJ/mol, max 1.5 (n2_3h2, n = 1 trajectory each). GPU: not run; the bond term is a host term
of the hybrid (`m_host_hybrid` does not gate `calcBonds`), parity not measured. Not tested: liquids, periodic cells,
metals beyond ALK8/AL2X6/MB16-43/MOR41, open shell.

### 2.8 G0 third design: the `sigmapi` well form (Nov 18, 2026, 🤖 AI-generated, ⚙️ machine-tested, OPT-IN, default stays `mg3`)

`-gfnff.rev_well_form sigmapi`. One form for every bond, no element-pair table; three PARAMs. With x = r - r0 (dynamic
r0), u = x / (rcov_i + rcov_j) (GFN-FF covalent radii) and S(u) the C2 smootherstep from `rev_well_switch_begin` (0.20)
to `rev_well_switch_end` (0.40):

    E = (1 - S) [ w k_b exp(-alpha x^2) - dD ] + S [ -D (2y - y^2) ],  y = exp(-a x),  a = sqrt(alpha |k_b| / D)
    D = |k_b| (1 + lambda (n - 1)) / n,  dD = D - |k_b|,  n = clamp(continuous bond order, 1, 3),  lambda = rev_well_pi_weight (0.70)

- **Depth (thermochemistry):** GFN-FF's |k_b| is linear in the bond order (median |k_b|/n 86-105 kcal/mol for C-C, C-N, C-O,
  N-N at n = 1-3, 30763 GMTKN55 bonds), i.e. it prices a pi bond like a sigma bond. lambda = E_pi/E_sigma (Pauling) from the
  class-A r2SCAN-3c depth ratios s(n)/s(1) of C-C (0.71, 0.68) and C-N (0.64, 0.75), mean 0.69; not fitted to GMTKN55.
- **Core (equilibrium):** GFN-FF bonds sit on the Gaussian's outer slope (u median 0.105, 99 % below 0.159, n = 29163 non-TS
  bonds); below u = 0.20 force and curvature are GFN-FF's exactly, the depth change is a constant. Conformers, geometries,
  frequencies of bonds below the switch: unchanged. Pairs in `rev_well_mixed_pairs` (default H-O) keep the `mixed` core (v3).
- **Tail (kinetics):** Morse with the Gaussian's curvature at r0 (no fitted tail); a shorter tail a = kappa/R_cov
  (kappa 2.5-3.5) was worse on BH76/BHDIV10/BHPERI in the fixed-geometry emulation.

Diagnosis that led here (fixed geometry, per-bond dumps, exact for the additive bond term): a shape change alone (curvature-pinned
Morse, depth |k_b|) leaves DARC at 130.6 (gauss 132.2, n = 14); a depth law moves it. Refutation test named beforehand: the law must
recover >= 50 % of mg3's gain on DARC/DC13/MB16-43 and keep ISO34/TAUT15/RSE43/C60ISO/CDIE20 within gfnff + 0.5. Result: DARC
132.2 -> 55.4, DC13 138.5 -> 90.3, MB16-43 377.4 -> 338.8 (71 % of mg3's gain); ISO34 20.46, TAUT15 24.86, RSE43 13.76 pass;
**C60ISO 28.24 (gfnff 19.64, n = 9) and CDIE20 11.16 (5.42, n = 20) fail**: lambda also scales the Hueckel delocalisation part of
the bond orders (sum(n - 1) = 2.205 for a conjugated diene against 2.000 for two isolated C=C). Normalising the pi correction to
the pi-electron count per pi system (emulated with a heuristic electron count) repairs both (5.31, 23.5) but costs DC13 (120),
YBDE18 (31.2) and ISO34 (22.9): not built.

Measured (n = reactions, MAD kcal/mol; `-cache_topology false`, one run per structure, closed shell; BH76 n = 76 here):

| set (n) | gfnff | mg3 | mixed | sigmapi |
|---|---:|---:|---:|---:|
| ISO34 (34) / BH76RC (30) / TAUT15 (15) / RSE43 (43) | 21.31 / 49.07 / 27.45 / 22.50 | 35.22 / 55.67 / 30.57 / 24.38 | 21.51 / 48.02 / 27.46 / 22.50 | 20.46 / 46.89 / 24.86 / 13.76 |
| C60ISO (9) / CDIE20 (20) / ALK8 (8) | 19.64 / 5.42 / 59.09 | 26.81 / 6.65 / 60.55 | 19.97 / 5.44 / 59.05 | 28.24 / 11.16 / 60.21 |
| DARC (14) / DC13 (13) / MB16-43 (43) / FH51 (51) / G2RC (25) / ISOL24 (24) | 132.37 / 138.59 / 389.94 / 46.02 / 60.19 / 60.18 | 70.95 / 92.23 / 322.53 / 43.12 / 56.59 / 55.12 | 132.15 / 138.54 / 377.56 / 45.86 / 60.40 / 60.28 | 55.40 / 90.33 / 338.80 / 34.46 / 54.92 / 42.49 |
| BH76 (76) / BHDIV10 (10) / BHPERI (26) / WCPT18 (18) / PX13 (13) | 48.50 / 39.89 / 35.42 / 31.76 / 143.04 | 43.25 / 30.54 / 28.42 / 40.01 / 360.69 | 39.45 / 37.62 / 30.34 / 30.83 / 276.23 | 36.40 / 30.26 / 30.26 / 28.72 / 276.05 |
| WATER27 (27) / AHB21 (21) / HAL59 (59) / S30L-CI (30) / MOR41 (41) | 21.37 / 10.32 / 4.01 / 10.44 / 62.57 | 8.67 / 11.08 / 7.61 / 10.23 / 58.49 | 7.42 / 9.00 / 7.12 / 10.59 / 58.74 | 7.42 / 8.75 / 7.09 / 8.72 / 61.58 |
| BUT14DIOL (64) / PCONF21 (18) / SCONF (17) / Amino20x4 (80) / INV24 (24) | 1.15 / 1.65 / 2.24 / 1.59 / 9.68 | 1.41 / 1.80 / 1.78 / 1.71 / 9.83 | 1.16 / 1.70 / 2.32 / 1.59 / 9.74 | 1.16 / 1.70 / 2.32 / 1.59 / 9.75 |

Sets worse than gfnff + 0.05: 10 (mg3 23,
mixed 17, gauss 15); worse than mg3 + 0.05: 12 (MB16-43 +16.3, CDIE20, HEAVYSB11, MOR41 +3.1, ALKBDE10, BHPERI +1.8, C60ISO,
BSR36, SCONF, open-shell sets). Sugar DLPNO Spearman train/test 0.67/0.40 (= mixed; mg3 0.69/0.41, gfnff 0.67/0.39).
Checks: default and gfnff bitwise against the reference binary (16 structures, gradient md5, 1 thread; 2442 + 95 + 90 printed
energies); FD of the assembled surface (Richardson, h 1e-3 A) at 7 structures incl. SN2/H-transfer/proton-transfer TS, a pi bond
in the switch region and H-bonded X-H on form 6: worst 1.4e-10 Eh/A (mg3 control 1.4e-10); CUDA = CPU (7 structures, |dE| <=
7e-13 Eh, |dg| <= 2.9e-13 Eh/A, no fallback: the bond term is a host term of the hybrid); plugin ABI 12 (RevSettings layout).
A first version scaled u by the topology r0 (`Bond::r0_ij`): its set-up CN made the switch depend on the geometry the topology
was derived from (FD 3.7e-4 Eh/A); R_cov removes it. Not tested: MD beyond one 2 ps NVE run (cyclohexene 1500 K, drift equal to
mg3), periodic cells and the virial (code path shared with mg3, not measured), ROCm, react mode, metals beyond MOR41/MB16-43/ALK8/
AL2X6, open shell. Human production testing pending.

### 2.9 G0 fourth design: the `strength` well form (Nov 18, 2026, 🤖 AI-generated, ⚙️ machine-tested, OPT-IN, default stays `mg3`)

`-gfnff.rev_well_form strength`. Core, switch and tail of `sigmapi` (2.8) unchanged; only the depth differs. Two PARAMs
(`rev_well_strength_pi` 0.40, `rev_well_strength_ring3` 0.12) plus the two switch values of 2.8:

    D = |k_b| g,   g = 1 - p_pi pit/n - p_ring3 [bond in a 3-ring of C/N/O/Si/P/S]
    pit = (n - 1) (c_i/max(V_i, c_i) + c_j/max(V_j, c_j))/2,   V_i = sum_k (n_ik - 1),   c_i = 1 (2 for sp C/N)

**Cause (measured).** GFN-FF's k_b is a force-constant parameter: the Gaussian's curvature is 2 alpha |k_b|, so whatever
makes a bond stiffer makes it deeper. Where stiffness and strength part ways the depth is wrong in a known direction:
(a) pi bonds are priced like sigma bonds (|k_b| linear in n; W4-11 atomisation errors, Gaussian well, + = overbound: C2H4
+37, C2H2 +146, HCN +117, N2 +50 kcal/mol); (b) the ring factor 1 + 0.02 (6 - ring size)^2 deepens a 3-ring bond by 18 %
although the bent bond is weaker (ISO34 propene -> cyclopropane -28, acetaldehyde-type -> oxirane -40). mg3 repaired the
depth from rigid first-bond dissociation scans against a charge-frozen rest; with relaxed EEQ charges the Coulomb energy of a
polar bond is then counted twice: on W4-11 (n = 140) the depth mg3 adds per molecule follows the molecule's EEQ energy
(slope +1.08, r = +0.41), mg3 is better than the Gaussian for the less polar half (MAD 52.9 against 67.4, n = 70) and worse
for the polar half (86.7 against 70.4, n = 70; H2O +68, CO2 +201, H2CO +100). mg3's gain on MB16-43 is a shift of the mean
(-321 -> +66) at a larger scatter (SD 417 -> 428, n = 43), the same on PA26, HEAVYSB11, ALKBDE10.

**Why the pi order is saturated.** `sigmapi` scales sum(n - 1), which contains the Hueckel delocalisation (benzene 4.0,
butadiene 2.2); the GFN-FF total energy has no conjugation energy to remove (CDIE20 signed error -4.1, n = 20), so the
linear law destabilised every conjugated system. An atom has c_i p orbitals and cannot hold more than c_i localised pi bonds:
a pi valence above c_i is scaled back, never up (benzene 3, C60 30 for every isomer, butadiene 1.89; the difference to 2 is
the conjugation energy, 0.11 p_pi |k_b|/n ~ 4 kcal/mol). A normalisation in both directions (weak pi orders scaled up to a
full bond) was emulated and rejected (YBDE18 +6, DC13 +13 against sigmapi). Emulated and rejected as well: a 4-ring term
(regression coefficient -0.02 to +0.004), a lone-pair weakening of N-N/O-O/F-F single bonds (G2RC -9, FH51 -8, but YBDE18
+9, DC13 +9), a Pauling ionic term (helps MB16-43 only).

**Parameters.** p_pi from a leave-one-set-out least-squares fit of the Gaussian-well reaction errors on 23 GMTKN55 sets
(0.33-0.39 for every left-out set; class-A depth ratios of 2.8: 0.31); p_ring3 from the same fit (0.09-0.15 equivalent;
0.153 = exact removal of the ring factor). Both are fitted to GMTKN55, unlike lambda of 2.8.

Measured (n = reactions, MAD kcal/mol; `-cache_topology false`, one run per structure, closed shell):

| set (n) | gfnff | mg3 | sigmapi | strength |
|---|---:|---:|---:|---:|
| ISO34 (34) / ISOL24 (24) / TAUT15 (15) / RSE43 (43) | 21.31 / 60.18 / 27.45 / 22.50 | 35.22 / 55.12 / 30.57 / 24.38 | 20.46 / 42.49 / 24.86 / 13.76 | 15.45 / 28.64 / 22.24 / 11.99 |
| C60ISO (9) / CDIE20 (20) / ALK8 (8) | 19.64 / 5.42 / 59.09 | 26.81 / 6.65 / 60.55 | 28.24 / 11.16 / 60.21 | 21.17 / 2.71 / 60.60 |
| DARC (14) / DC13 (13) / MB16-43 (43) / FH51 (51) / G2RC (25) / W4-11 (140) | 132.37 / 138.59 / 389.94 / 46.02 / 60.19 / 67.73 | 70.95 / 92.23 / 322.53 / 43.12 / 56.59 / 69.80 | 55.40 / 90.33 / 338.80 / 34.46 / 54.92 / 57.32 | 53.15 / 86.30 / 350.55 / 31.16 / 51.68 / 55.10 |
| BH76 (76) / BHDIV10 (10) / BHPERI (26) / WCPT18 (18) / PX13 (13) / PArel (20) | 48.50 / 39.89 / 35.42 / 31.76 / 143.04 / 22.55 | 43.25 / 30.54 / 28.42 / 40.01 / 360.69 / 40.72 | 36.40 / 30.26 / 30.26 / 28.72 / 276.05 / 38.28 | 35.69 / 29.69 / 28.89 / 28.72 / 276.05 / 39.37 |
| MOR41 (41) / S30L-CI (30) / HAL59 (59) / WATER27 (27) | 62.57 / 10.44 / 4.01 / 21.37 | 58.49 / 10.23 / 7.61 / 8.67 | 61.58 / 8.72 / 7.09 / 7.42 | 56.95 / 9.21 / 7.09 / 7.42 |

Sets worse than gfnff + 0.05: 9 (7 with n >= 10: PX13, PArel, SIE4x4, HAL59, G21EA, SCONF +0.09, INV24 +0.07; with n < 10:
C60ISO +1.54, ALK8 +1.51); mg3 23, sigmapi 10. Worse than mg3 + 0.05: 11 (MB16-43 +28.0, PA26 +5.5, HEAVYSB11 +3.1,
ALKBDE10 +2.9, BSR36 +1.1, G21EA +0.8, SCONF +0.5, BHPERI +0.5, three sets by 0.05). Worse than sigmapi + 0.05: 7 (MB16-43
+11.8, IDISP +2.6 (n = 6), PArel +1.1, G21IP +0.9, S30L-CI +0.5, YBDE18 +0.4, ALK8 +0.4); better than sigmapi in 20 sets.
Sugar DLPNO Spearman train/test 0.67/0.40 (= sigmapi; mg3 0.69/0.41, gfnff 0.67/0.39), conformer sets = sigmapi.
Checks: default and gfnff bitwise against `release_cuda2` (16 structures x 2 methods, gradient md5, 1 thread); printed
energies of gfnff, mg3 and sigmapi equal to the 2.8 arms (2627/2627 each); FD of the assembled surface (Richardson, h 1e-3 A,
all 3N) at 7 structures incl. cyclopropane with one C-C stretched to 1.91 A, a pericyclic TS, SN2 and proton-transfer TS:
worst 1.4e-10 Eh/A (mg3 control 1.0e-10); CUDA = CPU at 7 structures (|dE| <= 7e-13 Eh, |dg| <= 2.9e-13 Eh/A, `-gpu_strict
true`); `Bond` gained `rev_depth_scale` (plugin ABI bump). Not tested: MD, react mode (the 3-ring flag and the pi valence
change only at a topology rebuild, like the bond order), periodic cells, ROCm, open shell, metals beyond MOR41/MB16-43/ALK8/
AL2X6, geometry optimisation (bonds below the switch keep the GFN-FF force, so minima of unstretched structures are those of
`sigmapi`); the 3-ring term has no ctest (no three-membered ring in the structure library). Human production testing pending.

### 2.10 G0 fifth step: ionic depth and bridge-ring rule on top of `strength` (Nov 18, 2026, 🤖 AI-generated, ⚙️ machine-tested, OPT-IN)

Two switches, both off by default (off = `strength` bitwise): `-gfnff.rev_well_strength_ionic P` (kcal/mol, with
`rev_well_strength_ionic_h`) and `-gfnff.rev_well_mixed_hb_min_ring R`. Suggested arm ("draft"): `rev_well_form strength`, P = 8,
ionic_h false, R = 7. Scripts and raw data: session scratchpad `well_A/` (STATUS.md).

**Diagnosis 1, the "double counting" reading of mg3 is refuted.** (a) The depth mg3 adds on W4-11 follows the molecule's EEQ
energy (slope +1.08, r^2 0.17, n = 140), but so does the table alone (sum (s - 1)|k_b| against -E_coul: +1.04, r^2 0.16): polar
pairs carry large s (H-O 1.55, C=O 1.47). The ERROR of mg3 does not follow it (slope +0.49, r^2 0.01; partial r after sum |k_b|
+0.10); on MB16-43 the sign is reversed (err_mg3 against -E_coul -2.28, r^2 0.10, n = 43). (b) Fixed charges (Phase-1 topology
charges as `charge_source file`, `charge_scope phase2`) move every arm by the same amount (W4-11 mean 1.54, max 27.1; MB16-43 7.08,
max 17.9 kcal/mol) and leave mg3's added depth unchanged (mean |d| 0.000): at fixed geometry well and charges are independent.
(c) The alternative variable carries the errors: sum (dchi)^2 (Pauling) gives W4-11 slopes -20.6 (gauss, r^2 0.36), -18.4 (strength,
0.43), -16.6 (mg3, 0.24) kcal/mol per unit: polar bonds are UNDER-bound, by about Pauling's 23 dchi^2.

**Diagnosis 2, what mg3 wins on.** Per element pair (fixed-geometry emulation on the `gauss` dumps, strength depth -> mg3 depth one
pair at a time): MB16-43 H-O -37, O-O -33, F-F -28 (the elemental O2/F2 shallower, H2O deeper), H-H +80; HEAVYSB11 Cl-Cl -2.3,
Br-Br -0.8; ALKBDE10 H-F -1.4; BSR36 C-C -1.0; PA26 H-O -9.2. mg3's MB16-43 322.5 is not depth alone: the mg3 shape at s = 1
gives 590.8 (mean -586), the mg3 depth on the Gaussian core 479 (emulated, mean +357); the set has SD 420-480 in every arm (n = 43).
The gains on HEAVYSB11, BSR36, ALKBDE10, PA26 sit on homonuclear or X-H pairs (dchi = 0 or H): no polarity law reaches them.

**Law (c), ionic resonance.** D = |k_b| g + P (chi_i - chi_j)^2 for bonds between two non-metals (Pauling, J. Am. Chem. Soc. 54
(1932) 3570), stored in `Bond::rev_depth_scale`; metal-ligand bonds excluded (ionic energy = EEQ Coulomb), X-H only with ionic_h
(H-O never: it keeps the `mixed` core). One parameter: leave-one-set-out over 57 sets 7-14 (heavy-atom bonds), 5-7 (all
non-metal pairs); Pauling's own 23.06 overshoots (G2RC 61, BHDIV10 40, emulated). Refutation test: the slope of the error
against sum dchi^2 (heavy-atom bonds) must move by +P towards 0 and no further. Measured: W4-11 -20.1 (strength, r^2 0.32) -> -12.1 (draft,
0.15), MB16-43 -17.2 -> -9.8 (n = 140 / 43): the term acts as stated, and the residual -12 is what the barrier sets do not allow.

**Rule (d), bridge rings.** The HB softening a -> a sqrt(1 - 0.1 hb_cn_H) of the H-O core is the image of the X-H red shift, which
needs a near-linear contact (Badger-Bauer). Decomposition (contact classes switched off one at a time, strength form, n = sets):
WATER27 needs only the intermolecular contacts (7.42 with them, 9.65 without), BUT14DIOL and PCONF21 only the 7-ring ones (1.16 ->
1.43, 1.70 -> 1.75 without), SCONF and the sugar ranking are hurt by the 6-ring (and 7-ring) ones (no 6-ring: SCONF 1.98, sugar
2.05/0.70, 2.16/0.42), 5-ring contacts are inert. Rule: an intramolecular contact whose ring (H included, bond-graph distance donor..B
+ 2) has fewer than R atoms does not soften; R = 7 removes the 5- and 6-ring contacts. Topology constant per contact; the gradient
keeps the dCN entries of the counted contacts.

| set (n) | gfnff | mg3 | strength | + ionic 8 | draft (+ ring 7) |
|---|---:|---:|---:|---:|---:|
| W4-11 (140) / MB16-43 (43) / FH51 (51) / DC13 (13) / NBPRC (12) / G2RC (25) / RC21 (21) | 67.73 / 389.94 / 46.02 / 138.59 / 36.67 / 60.19 / 39.19 | 69.80 / 322.53 / 43.12 / 92.23 / 38.72 / 56.59 / 34.78 | 55.10 / 350.55 / 31.16 / 86.30 / 30.25 / 51.68 / 27.67 | 49.83 / 306.85 / 29.98 / 84.17 / 25.76 / 51.42 / 27.28 | 49.82 / 306.76 / 29.99 / 84.18 / 25.76 / 51.43 / 27.28 |
| PA26 (26) / HEAVYSB11 (11) / ALKBDE10 (10) / BSR36 (36) / MOR41 (41) | 1034.57 / 45.43 / 35.74 / 6.82 / 62.57 | 1015.95 / 42.26 / 32.88 / 5.72 / 58.49 | 1021.40 / 45.40 / 35.74 / 6.83 / 56.95 | 1021.72 / 45.40 / 35.74 / 6.83 / 57.03 | 1021.72 / 45.40 / 35.74 / 6.83 / 57.03 |
| ISO34 (34) / ISOL24 (24) / TAUT15 (15) / CDIE20 (20) / C60ISO (9) | 21.31 / 60.18 / 27.45 / 5.42 / 19.64 | 35.22 / 55.12 / 30.57 / 6.65 / 26.81 | 15.45 / 28.64 / 22.24 / 2.71 / 21.17 | 15.97 / 29.64 / 22.24 / 2.71 / 21.17 | 15.97 / 29.75 / 22.35 / 2.71 / 21.17 |
| BH76 (76) / BH76RC (30) / BHDIV10 (10) / YBDE18 (18) / PArel (20) / PX13 (13) / WCPT18 (18) | 48.50 / 49.07 / 39.89 / 24.97 / 22.55 / 143.04 / 31.76 | 43.25 / 55.67 / 30.54 / 25.57 / 40.72 / 360.69 / 40.01 | 35.69 / 46.23 / 29.69 / 23.17 / 39.37 / 276.05 / 28.72 | 36.18 / 47.03 / 31.30 / 23.58 / 39.67 / 276.05 / 28.72 | 36.18 / 47.03 / 31.27 / 23.58 / 39.63 / 276.05 / 28.71 |
| WATER27 (27) / AHB21 (21) / BUT14DIOL (64) / PCONF21 (18) / SCONF (17) / Amino20x4 (80) / ICONF (17) / UPU23 (23) | 21.37 / 10.32 / 1.15 / 1.65 / 2.24 / 1.59 / 3.31 / 2.95 | 8.67 / 11.08 / 1.41 / 1.80 / 1.78 / 1.71 / 3.06 / 2.81 | 7.42 / 8.75 / 1.16 / 1.70 / 2.32 / 1.59 / 3.11 / 2.86 | 7.42 / 8.75 / 1.16 / 1.70 / 2.32 / 1.59 / 3.11 / 2.86 | 7.42 / 8.75 / 1.16 / 1.69 / 1.94 / 1.59 / 3.18 / 2.93 |
| S30L-CI (30) / sugar DLPNO Spearman train (174) / test (171) | 10.44 / 0.67 / 0.39 | 10.23 / 0.69 / 0.41 | 9.21 / 0.67 / 0.40 | 9.21 / 0.67 / 0.40 | 9.22 / 0.69 / 0.41 |

Rule A (MAD <= gfnff + 0.05): draft 8 sets (6 with n >= 10: PX13, PArel, SIE4x4, HAL59, G21EA, INV24 +0.07), strength 9. Rule B
against mg3: 11 (PA26 +5.8, HEAVYSB11 +3.1, ALKBDE10 +2.9, BSR36 +1.1, G21EA, BHDIV10 +0.73, BHPERI, SCONF +0.16, UPU23 +0.12,
ICONF +0.12, AL2X6), strength 11 (MB16-43 is no longer among them). Rule B against strength: 12 (BHDIV10 +1.59, ISOL24 +1.11,
BH76RC +0.80, ISO34 +0.52, BH76 +0.49, YBDE18 +0.40, PA26 +0.32, PArel +0.26, TAUT15 +0.11, MOR41, UPU23, ICONF +0.06-0.08);
better than strength in 8 sets. **The conflict that remains:** any depth added to polar bonds raises the barriers of reactions in
which such bonds are partly broken in the transition state (BHDIV10, BH76, BH76RC; with ionic_h PX13 +21, TAUT15 +2.7), because the
stretched TS bonds carry less of a constant depth than the reactant bond; and the homonuclear/X-H depth errors mg3 repairs
(F2, O2, Cl2, Br2, H2, H-O) are pair properties, not polarity.

Checks: switches off bitwise against the own reference build of `a40ecf06` (16 structures x revgfnff/gfnff, gradient file and printed energy md5, 1 thread: 32/32; strength without the switches 16/16); `strength` arm of the new binary equal to the 2.9 arm in all 2627 printed energies; FD of the assembled surface (Richardson, h 1e-3 A, all 3N) at 9 structures incl. SCONF C1 and BUT14DIOL B1 (ring rule), the water dimer, SN2 and Diels-Alder-type TS, stretched cyclopropane and CO2 with one C=O at 1.55 A (also with ionic_h, and PX13 h2o_2_ts): worst 1.5e-10 Eh/A; CUDA = CPU (RTX 5080, `-gpu_strict true`, draft settings) at 5 structures: |dE| <= 5.2e-13 Eh, |dg| <= 2.6e-13 Eh/A, no fallback (bond term and H-O core softening are host terms); ctest -L "gfnff|rev|charges" 206/210 (the 4 known failures), new `cli_gfnff_14_rev_well_ionic_ring` 10/10 checks; plugin ABI 15 (RevSettings and FFWorkspace members). Not tested: MD, react mode, periodic cells, ROCm, open shell, metals beyond MOR41/MB16-43/ALK8/AL2X6, optimised
geometries, liquids (the ring rule leaves intermolecular contacts unchanged by construction), the angle dependence the ring size
stands in for. Human production testing pending.

### 2.11 Transition-metal ligand depth (Nov 18, 2026, 🤖 AI-generated, ⚙️ machine-tested, OPT-IN, fitted to MOR41 only)

Two PARAMs, both 0 by default (0 = bitwise as before): `-gfnff.rev_tm_x_depth D_X` and `-gfnff.rev_tm_l_depth D_L`
(kcal/mol per valence). Code: `revTMLigandDepth` (gfnff_method.cpp), the TM branch of `FFWorkspace::prepareWellForms`.
Scripts and raw data: session scratchpad `tm_depth/` (STATUS.md).

    D = |k_b| g + D_X x_w + D_L l_w      (bonds between a transition metal, metal_type 2 = mtyp 4, and a ligand atom)

**Diagnosis.** GFN-FF gives every TM-ligand sigma bond the same strength (bstren(5) = 1.00, Spicher & Grimme 2020),
whether the ligand saturates a metal valence or donates a pair. On MOR41 (DLPNO-CCSD(T), 41 reactions) the error follows
the change in X-type bonds (oxidative additions +92 kcal/mol on average, n = 18; dN_X = 0 +22, n = 20). Every TM-ligand bond
of the 95 structures sits in the core of the `sigmapi` kernel (u <= 0.157 < 0.20, n = 412), so the added depth is a
constant per bond at equilibrium; the real binary reproduces the static prediction to < 1e-4 kcal/mol on all 41 reactions.

**Classification (X/L, Green, J. Organomet. Chem. 500 (1995) 127).** Delete every TM atom; a ligand fragment with an odd
electron count (sum of Z, neutral-ligand convention) carries one X valence, x_w = 1/n_M over its n_M bonds to TMs; an even
fragment is L. l_w = (1 - x_w), halved for a side-on bond (ligand atom with a neighbour on the same metal). MOR41 (bond entries over 95
structures): 190 X-type (42 terminal halides x_w 1, 4 bridging Cl 1/2, 12 hydrides, 24 sigma-C 1, 70 Cp C 1/5, 14 eta3 C 1/3,
18 O/S/Se 1 or 1/2, 6 donor atoms of chelates 1/3 or 1/2), 222 L-type (89 CO, 60 phosphines, 9 N donors, 40 olefin/arene
C, 19 carbene/alkylidene C including the NHCs of R16/R21/R25, 4 eta2-H2 H, 1 Cl bound to Al). Blind
spot: X2 ligands with an even count are L (Ti=CH2, Ru=CH2, Ru=CHPh, cobaltacyclopentadiene; reactions 4, 40, 41).
Rejected: a free-valence count from the continuous bond order (CO with a continuous order near 2 becomes X2: 16 of 89 CO bonds).

**Physical laws tried (static, exact here; MAD kcal/mol, n = 41; CV = fit on one fold, test on the other, pooled).**

| law (free values) | fit all | CV pooled | fold A test (n = 21) | fold B test (n = 20) |
|---|---:|---:|---:|---:|
| none (default) | 58.49 | - | 47.91 | 69.60 |
| D_X constant (1) | 33.93 | 34.07 | 28.85 | 39.55 |
| D_X + P dchi^2, Pauling (2) | 33.82 | 37.78 | 35.33 | 40.36 |
| c abs(k_b) (1) | 42.07 | 44.43 | 34.95 | 54.39 |
| D_X + c abs(k_b) (2) | 33.26 | 40.53 | 33.87 | 47.52 |
| D_X + gamma (CN_M - 5) (2) | 33.71 | 38.34 | 31.66 | 45.34 |
| D_X + beta (R_cov,M + R_cov,X - 2 A) (2) | 31.97 | 36.83 | 28.58 | 45.49 |
| D_X + D_L (2) | 32.16 | 36.65 | 30.57 | 43.03 |
| four ligand types H/halogen/chalcogen/C (4) | 29.78 | 40.31 | 37.34 | 43.43 |

The constant is the only law that holds out of sample: D_X = 46.5 (all), 46.75 (fold A), 45.25 (fold B); leave-one-out 34.44.
Pauling's 23.06 dchi^2 gives M-H 0.0 (median, n = 12), M-halide 21.3 (46), M-chalcogen 31.0 (20) kcal/mol, while the
4-type fit wants H 65, halogen 42: the ionic term misses the largest need. The halving target (CV <= 29.2) is NOT met
(-42 %). Plausibility only, not a fit: GFN-FF's M-H well depth is 21.6 kcal/mol (median, n = 16 incl. 4 eta2-H2); +46.5 gives 68, inside the
roughly 55-75 kcal/mol range of measured M-H bond energies (Simoes & Beauchamp, Chem. Rev. 90 (1990) 629).

**MOR41 in the binary** (D_X 46.5): MAD 58.49 -> 33.93 (fold A 47.91 -> 28.61, fold B 69.60 -> 39.50), mean error +54.2 ->
+22.5; CV with the other fold's value: B 39.55, A 28.85. No reaction gets a larger absolute error; the sign flips in 7
(overcorrected: R11 +54.2 -> -38.8, R21 +55.4 -> -37.6, R18 +60.8 -> -32.2, R19, R22, R23, R20). Untouched by
construction (dN_X = 0): R4 +200.8 (metallacycle, X2), R15 +100.4, R37 +70.4, R39 +69.7 (dimerisation: the extra mu-Cl
bonds are L), R17, R40, R6/R7 (eta2-H2 is L, +59.6/+42.7).

**Checks.** Switch off: 32/32 gradient and energy md5 equal to the own reference build of dec2b84e (16 library
structures x gfnff/revgfnff, 1 thread), and 2992/2992 printed energies (GMTKN55 2462, MOR41 95, S30L-CI 90, sugar 345)
for gfnff and revgfnff; switch on (D_X 46.5, D_L 10): exactly the 70 MOR41 structures with a TM change, the 2922 others
and every gfnff energy are bitwise unchanged (no other set contains a TM). FD of the assembled surface (all 3N, h 1e-3 A,
Richardson) at PR05, PR06 (eta2-H2), PR08, PR10, PR20 and PR05 with the Mn-C(formyl) bond in the switch region (topology
kept in batch mode; a fresh -sp no longer perceives that bond beyond +0.25 A): <= 5.9e-11 Eh/A, PR08 5.9e-7 and PR39 3.5e-4
equal with the switch off (pre-existing, not investigated). CUDA = CPU (RTX 5080, `-gpu_strict true`, PR05/08/10/20/39):
abs(dE) <= 1.1e-13 Eh, abs(dg) <= 5.3e-14 Eh/A (bond term on the host). No plugin ABI change (no shared layout changed).
Hints only (n = 1 each, D_X 46.5 against off): `-opt` PR05 45 = 45 steps, final geometries identical (max shift 0.0000 A),
E shifted by exactly -46.50 kcal/mol; PR08 339 against 359 steps, final structures 0.054 A apart (the optimisation itself
moves 2.49 A), E shifted by -139.51 = 3 x -46.5. NVE 10 steps of 0.25 fs, 300 K: Etot drift PR05 -0.0025 (off) / -0.0031 (on),
PR08 +0.059 / +0.059 kcal/mol (print resolution 6e-4 kcal/mol). ctest -L "gfnff|rev|charges|structinv" 420/424 (the 4 known
failures), new `cli_gfnff_15_rev_tm_ligand_depth` 9/9 checks.

**Not tested / limits.** Fitted and tested on the same 41 reactions (two folds), no independent metal data; other metals,
ligands and oxidation states outside MOR41; open shell; react mode and bond breaking at TM centres (the Morse tail of depth
D is long: on PR05 the extra binding is still -40.6 kcal/mol at +1.2 A with the topology kept); periodic cells; ROCm;
geometries (bonds below the switch keep the GFN-FF force, so equilibrium structures are unchanged); `rev_well_form gauss`
(not read). Human production testing pending.

### 3.1 revgfnff with a periodic cell (Nov 10, 2026, 🤖 AI-generated, ⚙️ machine-tested)

The static topology (`topology_mode constant`, the default, and `auto`) runs with an orthorhombic cell. Every rev
distance is a minimum image: inside the bonded kernels through their image frames (already since the bulk merge), in
the main-thread terms (valence share and its chain rule, E_over, SQE hardness) through `FFWorkspace::revPairVector()`.
The main-thread terms add their pair virial Xi -= d g^T to two new components of `FFVirialComponents`: `share` (part
of `bondTotal()`) and `over_coord` (in `total()`); the rev parts inside the bonded kernels were already in the row
recorders. The CN chain rule needs nothing new (rev adds dE/dCN only through the bond r0). Both new virial passes run
separately from the gradient loops: sharing the force vector changed GCC's FMA contraction of the gradient rows.
Refused with a cell, with a message: `topology_mode react` (corner blend: per-corner virial and the transition-pair
term are not periodic) and `rev_charge_model sqe` (the Ewald EEQ ignores the split-charge system).

Tested (`ctest -R revgfnff_pbc`, 66 checks; L = 44 Bohr, the smallest cell GFN-FF's fixed search radii allow): 64
water box, H5O2+ Cl- in water (share chain-rule virial 0.32 Eh, E_over 0.062 Eh, `rev_bo_center 1.5`,
`rev_share_onethree true`), H3O+(H2O)2 in water (charge +1). FD gradient (Richardson) max rel. error 2e-9 to 9e-10;
FD virial (isotropic and xx/yy/zz) <= 8e-10 rel. on the neutral boxes, E_over part <= 1e-10; lattice-vector shift
<= 3e-14 Eh; torn across a face = intact (all terms except BATM, see below) 7e-15 Eh; large cell = no cell 8e-16 Eh.
A negative control (minimum image removed from `revPairVector`) fails 7 checks. NVE 64 H2O (L 23.3 A, 200 steps, dt
0.5 fs, n = 1): drift -8.4e-7 Eh/step (gfnff -1.7e-8); the same without a cell -9.1e-7, at dt 0.25 fs -4.9e-8 with a
cell, i.e. integration error of the stiffer rev wells, not the cell. NPT Berendsen 300 steps: no NaN, pressure column.

Not tested / known: GPU (revgfnff is CPU-only), triclinic cells, react mode and SQE (refused), metals, cells below 44
Bohr (refused by GFN-FF, which rules out a 64-water box at liquid density), production-length NPT. Pre-existing GFN-FF
limitations that also hit revgfnff: the bonded ATM (batm) uses plain distances (a torn H5O2+ differs by 1.6e-5 Eh);
with a net charge in the cell the FD virial misses the analytic one by 0.019 Eh for gfnff and revgfnff alike (rev adds
< 1e-9 Eh to that difference; the iso FD is not the sum of the uniaxial FDs there, cause not investigated). Human
production testing pending.

---

## 4. Files

| what | where |
|---|---|
| the share and the well kernels | `src/core/energy_calculators/ff_methods/ff_workspace_gfnff.cpp` (`calcBonds`, `prepareValenceShare`, `prepareConservingShare`, `prepareWellForms`) |
| the settings struct and the smooth helpers | `src/core/energy_calculators/ff_methods/ff_workspace.h` (`RevSettings`, `shareClip`, `shareExcess`, `shareMinOne`) |
| the flags | `src/core/energy_calculators/ff_methods/gfnff.h` (PARAM block), read in `gfnff_method.cpp::setupRevSettings` |
| the AI-fitted well table | `src/core/energy_calculators/ff_methods/rev_well_table.h` (generated, `mg`/`erfmorse`) |
| the free-curvature / bond-order table | `src/core/energy_calculators/ff_methods/rev_well_table_v2.h` (generated, `mg2`/`mg3`) |
| the fit | `scripts/revgfnff_wellfit.py` |
| the class-A harness | `scripts/revgfnff_classa.py` (`--mode kept --extra "-gfnff.topology_mode react"`) |
| diagnostics | `CURCUMA_SHAREDUMP=1` (per-pair `share`/`shareD` rows and, in `conserving`, a per-atom `shareA` row whose `cap` column shows the donor grant), `CURCUMA_BLENDDUMP=1` (per energy call a `blendD` row per stage-1b transition: pair, forming/tight, window `[w_a, w_b]`, r, coordinate c, corner weight s), `CURCUMA_REVDUMP=1` (the resolved settings, incl. `share_form` / `share_donor_rule` / `well_form`), `CURCUMA_BONDDUMP=1` (per perceived bond the dynamic r0/fc/alpha/fqq/CN **and its continuous bond order**), `-gfnff.rev_well_order_override` (forces that order so `dE/d(order)` is measurable; `mg3` only, off by default) |
| measurements | `test_cases/revgfnff/_log/WORK_STATUS.md`, `HBUDGET_STATUS.md`, `RUNAWAY_STATUS.md`, `FABLE_REVIEW_2.md` |
| regression tests | `revgfnff_pbc` (cell, section 3.1), `cli_simplemd_20_gfnff_rev_h_budget`, `cli_simplemd_22_gfnff_rev_bo13_valence`, `cli_gfnff_03_rev_adduct_falsifier`, `cli_gfnff_04_rev_well_form`, `cli_gfnff_07_pair_validity_gate`, `cli_gfnff_08_h_scope` |
