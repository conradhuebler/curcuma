# revgfnff react mode: fragment-charge ensemble and proton assignment (Nov 20, 2026)

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_FRAGENS_TRACE` by `-gfnff.dev_fragens_trace`.

🤖 AI-generated, ⚙️ machine-tested; human production testing pending. Opt-in, both switches default `false` = bitwise
the state before. CPU only (revgfnff react runs on the CPU anyway, counted GPU fallback). Code:
`GFNFF::fragEnsembleBlend()` (`ff_methods/gfnff_frag_charge.cpp`), constructor block in `gfnff_method.cpp`.

## Switches

| PARAM | Default | Meaning |
|---|---|---|
| `react_frag_charge_ensemble` | false | `frag_charge_model ensemble` also in `topology_mode react` (before: always the reference rule there) |
| `react_frag_proton_assign` | false | with the above: a hydrogen never joins two fragments into one EEQ constraint group, its assignment is blended |
| `react_frag_proton_width` | 0.25 | assignment window in s_B - s_A (s = r / pass-1 bond threshold) |

## Model

- **Ensemble in react mode**: the master keeps its react topology; each charge variant is a full react GFN-FF instance
  with fixed EEQ constraint groups and its own react history. A variant is created as a fresh react instance at the
  current geometry (Mol bonds only; seeding it with the master's react set put bonds of transitions in flight in at full
  order: AHB21/13 +59 kcal/mol over the master). Variants are not discarded at the master's topology events.
- Base fragments as in the static ensemble: react bonds that a fresh pass-1 perception would still bond.
- **Events**: the event list a driver reads describes the blended surface: master events weighted by the master corner,
  variant events by their weight, a plan change (other variants carry the weight) as an event without bond changes whose
  dE_jump is measured at that geometry (old variants evaluated there, last weights). Log lines `FRAGENS ...` (verbosity >= 1
  outside MD; SimpleMD prints them as `REACT rebuild` lines).
- **Proton assignment**: core atoms = non-hydrogens and hydrogens with a pass-1 H partner; base fragments = pass-1
  restricted react bonds between core atoms; every other H joins the fragment of its closest core atom (geometric, any
  fragment). If the second closest fragment is within the window (d = s_B - s_A < width), the H is blended:
  weight of B = (1 - L(d/width))/2 (L = smootherstep, C2; 1/2 at the symmetric bridge). One 2-state edge per bridging H,
  2^k corners (k <= `frag_charge_max_edges`), analytic gradient incl. dW/dx.

## Measured (binary md5 93360245ecfe unless noted; CPU, 1 thread, fresh directory, no topology cache)

- **Switch off bitwise**: react MD status-line hash = reference binary 8de39f91 for ahb21/w27 (n = 24) and the 10
  neutral campaign systems (n = 180); GMTKN55 + MOR41 `-sp -dump_gradient` md5 identical 2557/2557 for gfnff, revgfnff,
  and revgfnff with both switches on (constant topology: no effect).
- **Campaign** (10 neutral systems w2 ... meoh2, 600/1200/2000 K, M1, dt 0.25 fs, n = 12 per cell, 720 runs): both
  switches on vs off 360/360 pairs bitwise identical (the ensemble acts only on charged systems); 0 NaN, 0 aborted,
  0 > 5T in either arm.
- **FD gate** (full path, `-dump_gradient` vs central differences of `-sp`, h = 1e-4 A, fresh single points):
  ahb21 6 MD frames (ensemble) max |ana - FD| 6.6e-8 Eh/A; proton mode on 9 frames of a F...H...O path (window active)
  and 8 frames of an MD run up to its blow-up 9.1e-6 Eh/A (|g| up to 1.6 Eh/A). In-MD states with transitions in flight
  are not reproduced by a fresh single point (not gated).
- **Order independence** (static, w27 OH-(H2O)6): ensemble energy with the hydroxide last = first to 2e-15 Eh (n = 1).
- **Static reaction energies, MAD kcal/mol** (react R = reference rule, E = ensemble, X = ensemble + proton, S = static
  revgfnff, G = GFN2): AHB21 (n = 21) R 11.08, E 11.08, X 5.41, S 11.08, G 2.97; WATER27 (n = 27) 59.84 / 7.49 / 9.14 /
  8.67 / 3.15; PArel (n = 20) 33.02 / 34.16 / 34.16 / 40.72 / 5.86. X fixes AHB21/3, /8 (-149 -> -39, -110 -> -36;
  ref -65.7, -41.8) and makes H3O+(H2O) worse (31.7 -> 8.0; ref 33.5: the Zundel proton is blended, not shared).
  F-...H2O (AHB21/2): -15.04 in R, E, X (GFN2 -26.5, ref -32.5).
- **React MD** (M1: react, csvr 10 fs, seed 42, `-md.rev_dt_cap 0`, dt 0.25 fs, 20 ps, n = 6 per cell; P/Q = two
  permutations of the atom order): see the table in the agent report of Nov 20, 2026; summary:
  - w27_ohm: N (reference) >5T 1/36 (one 59951 K run at 2000 K), E (ensemble) 16/36 (plan jumps of +-500..1700 kJ/mol),
    X (proton) 0/36, Tmax <= 4359 K at 2000 K.
  - ahb21_fw: every variant hot (N 34/36, E 36/36, X 36/36 >5T); runs ended before 20 ps: N 4/36, E 4/36, X 12/36
    (X: heating to ~17000 K once the proton reaches F, then an integrator blow-up at F-H 0.58 A; FD at that frame 9e-6 Eh/A).
  - Atom order (w27: water first / OH- first / mixed; ahb21: F first / F last / O first): no order shows a different
    behaviour in E or X (n = 6 each); the reference rule is order-dependent by construction (static: 98.1 kcal/mol for w27).

## Why ahb21 still heats (cause isolated)

On the F...H...O path (n = 1, ahb21 geometry) the proton-assigned state FH + OH- lies 0.24 Eh (630 kJ/mol) below
F- + H2O. Isolated fragments, revgfnff: E(HF) + E(OH-) - E(F-) - E(H2O) = -0.226 Eh = -142 kcal/mol (gfnff -117);
experimental proton affinities give +19 kcal/mol. Of the -0.234 Eh, the Coulomb/EEQ term carries -0.157 Eh
(OH- -1.093, F- -0.883 Eh), the bond term -0.077 Eh. GFN-FF energies of differently charged fragments are not comparable
(FRAG_CHARGE_MODEL.md); a model that lets the proton move the charge (X, also E and the reference rule through merged
corners) releases this offset as heat. Not fixed here: it needs a charge-state energy reference (per-element anion offset
or fragment proton-affinity calibration), a parametrisation task of its own.

## Memory: unbounded variant growth, cap and guard (Nov 24, 2026)

**Warning**: `react_frag_charge_ensemble` alone (without `react_frag_proton_assign`) can hold an unbounded number of
charge variants. On the 96-atom water clusters of the S8 matrix it grew to 10 GB in 1 ps; 13 of 17 E runs were killed
at 12 GB, one probably at 41 GB by the kernel OOM killer. Since Nov 24, 2026 such a run stops at
`react_frag_variant_limit` (256 variants) with an ERROR; `react_frag_max_variants` caps the held variants.

**Mechanism** (CPU, 1 thread; trace `CURCUMA_FRAGENS_TRACE=N`: one `FRAGTRACE` line on stderr every N blend steps):
- A variant key is (base fragmentation, integer charge placement). Base fragments in the plain ensemble are the react
  bonds a pass-1 perception would still bond; in hot water this fragmentation changes all the time (sn2_w30 1200 K,
  seed 42: F 32 -> 62 base fragments and 65 -> 33 master react bonds in 1 ps, 3147 react events against 82 without the
  ensemble). Every new fragmentation builds up to `frag_charge_max_placements` (6) new variants.
- React variants are not discarded at topology events (by design: their react history), and the only release was the
  `frag_charge_variant_memory_mb` budget, whose estimate 72 N^2 bytes (0.63 MB at 96 atoms) misses the fixed size of
  a GFNFF instance: measured RSS / held variants = 10.4 MB (383 variants) and 9.85 MB (1028 variants) at 96 atoms, i.e.
  the budget allowed 12945 variants (~130 GB).
- Hypotheses checked: variant COUNT is the cause (1028 held, 6 in use; RSS linear in the count); size per instance
  constant (same MB per variant at 383 and 1028, so no growth of an old instance from topology history, fading wells
  or caches); no duplicates (keys use canonical labels by first atom, and `fragVariant()` reuses an existing key:
  1028 keys = 137 distinct fragmentations x up to 6 placements, plus later reselections). ~6 MB of the ~10 MB are
  allocated by construction + `InitialiseMolecule`, the rest at the first evaluation; not decomposed further.
- EP (with `react_frag_proton_assign`) does not grow: hydrogens join the closest heavy atom geometrically, so the
  fragmentation only changes with a proton hop and returns to known keys (held max 2-6; RESULTS table below).

**Switches** (both `react_frag_charge_ensemble` only):

| PARAM | Default | Meaning |
|---|---|---|
| `react_frag_max_variants` | 0 (off) | LRU cap: above it, at the end of a step, the least recently used variants NOT in use in this step are released |
| `react_frag_variant_limit` | 256 | guard: more held variants than this (after the cap) = ERROR and stop; WARN once above a quarter; 0 = off |

- Exactness: a released variant has energy and gradient weight 0 in that step (it is in no corner of the plan), so E and
  dE/dx of the step are unchanged; the variants of the previous plan are all in use, so the next plan change still
  measures its dE_jump. A released key that comes back is built as a fresh react instance; that is always a plan change
  (measured, logged). The trajectory then differs from the uncapped one (fresh instead of stale history).
- The guard counts the in-use variants too: a limit below the variants of one plan (up to 2^k corners x 6) stops at
  once (ctest `cli_gfnff_18_react_frag_variant_cap`, Cl2-, limit 1). In MD the error ends the run as
  "Simulation got unstable, exiting!" with exit code 0 (SimpleMD's handling of a method error); `-sp` exits with 1.
- Freed instances do not return all memory to the OS (glibc heap): cap 32 at 96 atoms peaks at ~0.78 GB, not 0.45 GB.

**Measured** (binary md5 577a03c7ae6d unless noted; protocol of the S8 matrix: react, csvr 10 fs, seed 42, dt 0.25 fs,
`-md.rev_dt_cap 0`, harmonic wall, 1200 K, one 1e-5 A perturbation per replicate; RSS sampled every 1 s, kill at the
stated limit; "before" = cap 0 and guard off, i.e. the old behaviour, 1 ps; "cap 32" = `react_frag_max_variants 32`, 3 ps):

| Cell | before: held at end / peak RSS | cap 32: held max / peak RSS / released |
|---|---|---|
| sn2_w30 E rep 0 | 612 at 0.64 ps, killed at 6 GB (10.2 GB / 1028 at 1.0 ps with a 10 GB limit) | 38 / 0.78 GB / 1540 |
| sn2_w30 E rep 1 | 6 / 0.28 GB | 38 / 0.47 GB / 69 |
| sn2_w30 E rep 2 | 24 / 0.35 GB | 32 / 0.66 GB / 92 |
| oh_w30 E rep 0 | 221 / 2.17 GB | 38 / 0.70 GB / 732 |
| oh_w30 E rep 1 | 1 / 0.17 GB | 1 / 0.17 GB / 0 |
| oh_w30 E rep 2 | 4 / 0.18 GB | 4 / 0.17 GB / 0 |
| sn2_w30 EP rep 0, 1, 2 (1 ps) | 6, 3, 1 / 0.18, 0.25, 0.12 GB | - |
| f_w30 EP rep 0 (2.1 ps) | 2 / 0.12 GB | - |

"held max" is sampled before the release of the step (in use + new), hence 38 > 32. All 6 cap runs reached 3 ps; f_w30 E
rep 0 (n = 1) heats to 3e6 K at 1.5-2.06 ps with or without growth (224 variants, 2.3 GB at the end; the heating is
the known E-arm plan-jump problem, not memory). Growth needs a changing base fragmentation: in the growing runs the
master's react set shrinks (sn2 rep 0 65 -> 18 bonds over 3 ps), in the flat ones it stays (61-65).

- Guard (default 256): sn2_w30 E rep 0 stops at 0.32 ps with 261 held (2.6 GB), status lines up to the stop identical
  to the run without guard (n = 1, intermediate build a19ac2b5 with the same code path); WARN once, first at 70 held.
- Exactness of the release: status lines of cap 32 vs uncapped identical until the first re-entry of a released key
  (row 939 of 4012, t = 0.235 ps, first release before row 760), which is a plan change with its own measured dE_jump
  (+64.5 vs -22.4 kJ/mol, n = 1 run).
- Bitwise against the reference binary 6e69a78b (switch absent, or cap not reached): `-sp -dump_gradient` md5 over 24
  structures (9 S7 clusters, 15 library structures incl. 6 charged) x {gfnff, revgfnff, revgfnff react + E, + EP, + E
  with cap 1}: 120/120 identical except Cl2- with cap 1 AND limit 1, which stops by design. MD status lines (minus the two
  timing columns) identical in 7/7 runs of 250-300 fs (sn2 E default and cap 1000 with 130 held, f EP cap 4, oh EP,
  h3o M1, cl E with 127 held, h3o E cap 64).
- FD gate of the assembled `-sp` surface (h = 1e-4 A, central differences) on 5 frames of sn2_w30 E rep 0 with 5-6
  variants of weight > 0, 30 coordinates each (15 largest |g|, 15 random): max |g - g_fd| 1.3e-6 Eh/A (|g| up to 0.52).
  A fresh single point never releases (one step), so the FD gate covers the blend, not the release.

## Not tested

Variant cap and guard (Nov 24, 2026): GPU, periodic cells, systems > 200 atoms (per-variant size measured only at 96
atoms), other temperatures than 1200 K, release under `frag_charge_s_max` > 1 (window corners), heavy release over
long runs (> 3 ps); the in-MD release is checked by trajectory comparison (n = 1), not by an FD gate.
Ensemble: GPU, periodic cells, metals, other thermostats, NVE, `frag_charge_s_max` > 1 with react (window), charged systems with
core-core fragment changes (SN2, heavy-atom bond formation: still discrete plan changes; the cut of a stretched
heavy-atom bond: opt-in `react_frag_heavy_split_blend`, [Q14](REV_GFNFF_Q14_BASE_FRAGMENTATION_BLEND_2026-12-20.md)), large systems (variant cost:
X MD wall ~2x N for w27), three-partner hydrogens (warned, only the two closest blended).

## Single-switch arms on large charged water clusters (S8, 24.11.2026)

🤖 ⚙️, no reference. Systems: F-, OH-, Cl-, CH3Cl+Cl-, H3O+ in 30 H2O (`s7_large`), react MD, cap off (`-md.rev_dt_cap 0`), dt 0.25 fs, 20 ps, 1200 and 2000 K, 3 replicas (1e-5 A) per cell. Arms: M1 = revgfnff; E = `react_frag_charge_ensemble`; P0 = `react_frag_proton_assign` alone; S = `rev_frag_soft_charge` alone; EP = E + proton; XS = E + soft; XC = EP + `rev_charge_state_ref` + soft. M1 and XC from S7, E and EP and the first 58 runs with the binary before the variant cap (md5 `6e69a78b`), S, XS, P0 and three M1 control cells with the binary after it; M1 control equals S7 M1 in 3/3 runs (same signature: Tmax, rows, H switches, formations, breaks, final species). Raw data: `_agent_artifacts_2026-11-18/s8_switches/` (`summ8_out.txt`).

| Arm | n | runs Tmax > 5 T0 | ended early | frames > 1.5 T0 | runs with proton transfer | H switches (median) | excess charge on the ion |
|---|---|---|---|---|---|---|---|
| M1 | 30 | 5 | 2 | 1.59 % | 29 | 353 | 96 % (n = 28) |
| XC | 30 | 0 | 0 | 0.00 % | 6 | 0 | 92 % (n = 30) |
| EP | 30 | 3 (F- only) | 1 | 0.19 % | 20 | 1 | 39 % (n = 29) |
| E | 5 valid, 23 killed by memory (see above) | 3 | 3 | 6.18 % | 5 | 84 | 8 % (n = 4) |
| S | 10 | 1 | 0 | 0.09 % | 10 | 374 | 97 % (n = 10) |
| P0 | 10 | 1 | 0 | 0.09 % | 10 | 374 | 97 % (n = 10) |
| XS | 10 | 1 | 10 | 2.46 % | 10 | 100 | 40 % (n = 2) |

- **S and P0 are bitwise M1** in 10/10 runs each (same signature and first energy): the soft fragment charge does nothing in react mode (as the code says, `buildFragSoftCoupling` returns false), and the proton assignment does nothing without the ensemble.
- **Proton transfer is suppressed by E + proton, not by the ensemble alone** (E: 84 H switches, EP: 1, XC: 0, M1: 353; n = 5 valid E runs, so only a hint). Whether the suppression is physical (real H3O+/OH- in water hop) is not known; GFN-FF has no reference here.
- **EP vs XC differ in 27 of 30 pairs.** The only difference besides the inactive soft switch is `rev_charge_state_ref`. In EP the F- cells show H on F in 0.93 of the frames (spurious HF + OH-) and 3 of 30 runs heat (37149, 348165, 87701 K); in XC H on F is 0.0 and no run heats. The excess charge sits on the ion in 39 % of the EP frames but 92 % of the XC frames. This agrees with the design of the offset (it penalises the HF + OH- charge state), but the arm "EP + offset without soft" was not run, so the attribution is by elimination (n = 30 pairs).
- **XS ended early in 10 of 10 runs** (wall 62 s median), E in 3 of 5. Both use the ensemble without the proton mode; most likely the `react_frag_variant_limit` guard (default 256) stops them (MD exit code 0). Not verified per run.
- Not measured: cap on, other temperatures, 10 and 60 waters for Cl- and H3O+, the arm EP + offset alone, a reference for proton transfer.
