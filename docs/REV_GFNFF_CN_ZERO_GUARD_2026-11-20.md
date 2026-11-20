# `cn_zero_guard` in the revgfnff preset (Nov 20, 2026)

🤖 AI-generated, ⚙️ machine-tested; human production testing pending. Operator decision: Known Issue #43 switch
`-gfnff.cn_zero_guard true` becomes part of the `revgfnff` preset (`createNativeGfnff()` in `method_factory.cpp`,
same pattern as `rev_react_p1_definite`/`hb_qassist_kcap`). An explicit flag, flat or under `gfnff`, wins. Plain `gfnff`
keeps the reference formula. Build: Release, CUDA off, CPU only, 1 thread per run.

## What the guard does and why it is the correct derivative

- `FFWorkspace::postProcess` (TERM 1b, `gfnff_engrad.F90`) adds `dcn * (-q cnf / (2 sqrt(CN) + 1e-16))`; with the guard the
  factor is 0 where `max(CN,0) == 0.0` exactly. CUDA does the same test in `k_coulomb_postprocess`
  (`setCnZeroGuard(cnZeroGuardEffective())`); ROCm requests the CPU fallback when the guard is requested (revgfnff takes
  the CPU fallback on ROCm anyway). QMDFF/UFF/CG do not use this term.
- Cause of the spike: the log-compressed CN `log(1+e^4.4) - log(1+e^(4.4-cn_raw))` is a difference of two numbers near 4.41,
  so it moves in quanta of 8.9e-16 and is exactly 0 for `cn_raw` below about half a quantum (dr = r/r_cov - 1 > 0.7575;
  F...H 2.2497 A). `dcn` keeps `exp(-56 dr^2)` (about 1e-14 there), so the reference formula multiplies it by `q cnf 1e16`.
- In the region where CN is exactly 0 the evaluated energy `-q cnf sqrt(max(CN,0))` is constant, so 0 is the exact
  derivative of the evaluated energy, not an approximation. Mathematically the term goes to 0 smoothly
  (`dCN/sqrt(CN) ~ exp(-x^2/2)`); Python scan of the formula: guard vs that smooth limit differs by at most 9.3e-7 per unit
  dr times `q cnf` (n = 400000 points).
- Residual, not removed (also without the guard): the energy is a staircase of CN quanta. At the switch the
  step is `q cnf sqrt(8.9e-16)` = 1.9e-9 Eh for F- (q = -1, cnf 0.064); a 1e-4 A scan sees 9.6e-6 Eh/A FD error at the
  0 -> 8.9e-16 step and 3.9e-6 / 2.9e-6 at the next quanta (n = 1001 points). A clean removal needs an accurate small-CN
  evaluation (`erfc`, `log1p/expm1`) in every CN path (CNCalculator, fused CPU path, device kernels); that changes the last
  bits of every CN and is not worth 1e-9 Eh. Not implemented.

## Where the guard was already on

- `GFNFF::cnZeroGuardEffective()` = requested OR fragment-charge override. A charged multi-fragment system in constant
  topology gets the ensemble override, so the guard was already on there: F-...H2O frame 153, constant mode, FD
  4.0e-8 Eh/A with and without `cn_zero_guard false` (n = 1). In react mode the reference charge model runs without
  override, so the guard was off there (18.8 Eh/A).
- Why not react-only: measured, the switch acts only in react MD (constant-topology MD 72/72 pairs bitwise identical,
  statics 2972/2972 energies identical). It is set for every revgfnff run anyway because it is the exact derivative of the
  evaluated energy wherever it acts, costs nothing where it does not, and does not depend on which charge path supplies
  the override (a react run with `frag_charge_react min_eeq` has none: 18.8 Eh/A without, 4.0e-8 with the guard).

## Measurements (my build md5 259891d932aa, reference `release_cuda3` 8de39f91e243)

- **Statics** (GMTKN55 2442, MOR41 95, S30L-CI 90, sugar 345; n = 2972, `-sp -dump_gradient`, revgfnff): guard on vs
  off energies 2972/2972 identical (15 decimals), gradients 2971/2972 md5-identical, one differs by 8.3e-17 Eh/A
  (RG18/hfNe, Ne at CN = 0 with q ~ 0). 114 structures have an atom at CN = 0 exactly (116 atoms, Python recount of the
  formula). Rules A/B unchanged (energies identical). Guard off (this build) = `release_cuda3` 2972/2972 in energy and
  gradient; plain gfnff (this build) = `release_cuda3` 2972/2972.
- **FD gate** (full path, central FD h = 1e-4 A, all components): ahb21 F-...H2O frame 153 (38.0 fs) react: preset 4.0e-8,
  explicit off 18.8 Eh/A; frame 154 1.4e-7 vs 6.9e-2; frames 0/100/140/150/151/152 identical on and off (<= 2.3e-7, n = 6).
  With `charge_groups` (one group / F alone): 4.2e-8 / 4.0e-8; `frag_charge_react min_eeq`: 4.0e-8 (off 18.8);
  `frag_charge_autodetect`: 4.4e-8 either way; plain gfnff react 18.8 (unchanged reference formula).
- **Energy continuity**: F...H4 scan 2.20-2.30 A (1001 points) and 2.24965-2.24975 A (201 points, 5e-7 A): no jump;
  largest neighbour step 4.1e-6 Eh = slope x step; with the guard max |ana - FD| 9.6e-6 Eh/A at the CN quantum (above),
  without it 20.3 Eh/A.
- **MD campaign**: see table below. **NVE**: see table below.

## Found on the way (not caused by the guard, not fixed)

- **Phase-2 EEQ pole at H...H about 0.556-0.561 A** (water dimer, H5 pushed onto H3, single points): GFN-FF EEQ hardness
  of H is negative (gameeq -0.471), so `A_ii - A_ij` of an H pair crosses 0 (two-atom estimate 0.547 A). xtb 6.x
  `--gfnff` shows the pole (0.556 A -0.006 Eh, 0.558 A +1.977, 0.561 A -0.698); curcuma follows it to 0.555 A, then the
  plausibility switch ("implausible charges", max |q| 13.2) takes Phase-1 charges: -0.26 Eh at 0.555 -> 0.556 A and
  -0.23 Eh at 0.561 -> 0.562 A (plain gfnff the same). Same mechanism family as REV_GFNFF_REACT_HEAT case C, but from the
  geometry alone (no indefinite Phase-1 block, so `rev_react_p1_definite` does not cover it). In NVE ahb21 (dt 1/16 fs,
  rep 4) the one "implausible" step carries +0.30 Eh. TODO.md entry.
- **ahb21 NVE heating is stiffness, not a force error**: the -0.244 Eh step at 149.3 fs (rep 4, dt 1/16 fs, no event, no
  warning) restarted at 149.0 fs: dt 1/16 and 1/64 fs give +0.26 / +0.39 Eh over 0.6 fs, dt 1/256 fs -1e-4 Eh (n = 1
  restart; restart state re-derives the topology, so it is not bitwise the original state).
- `cli_simplemd_18_gfnff_rev_nve_vs_gfnff` fails on the plain gfnff slope (6.4e-6 > 2e-6 Eh/ps) with this build and with
  `release_cuda3` alike (identical numbers): pre-existing, threshold vs build.
- The `.H-H` single-point scans also show perception jumps at 0.720/0.807/0.942 A (fresh topology per point): not an MD
  effect.

## Not checked

GPU (CUDA hybrid sets the device flag from `cnZeroGuardEffective()`; no CUDA build here), ROCm, periodic cells, other
thermostats than CSVR (NVE only as above), `-export_run`/`-import_config` replay (TODO #42: the exported registry default `false` would be replayed as an explicit
flag and override the preset; expected from #42, not run), runs longer than 20 ps, other charged systems than the five
listed.
