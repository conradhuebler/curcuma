# revgfnff react mode: fragment-charge ensemble and proton assignment (Nov 20, 2026)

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

## Not tested

GPU, periodic cells, metals, other thermostats, NVE, `frag_charge_s_max` > 1 with react (window), charged systems with
core-core fragment changes (SN2, heavy-atom bond formation: still discrete plan changes), large systems (variant cost:
X MD wall ~2x N for w27), three-partner hydrogens (warned, only the two closest blended).
