# Multi-step SCC extrapolation (native GFN1/GFN2)

> Status: 🤖 AI-generated, ⚙️ machine-tested only. Human production testing pending.
> Default `none`, except **`-md` with native gfn1/gfn2, which uses `local` since Dec 28, 2026 (`aspc` from Nov 18, 2026;
> with a cell or spin polarisation still `aspc`), and ConfSearch children, which use `aspc`** (explicit `-scf_extrapolation` / `-xtb.scf_extrapolation`, also `none`, wins;
> `-sp` and `-opt` keep `none`).

## What it is

The native GFN SCF reuses the converged charge state of the previous geometry
step as the initial guess for the next one (the **1-step warm-start**,
`-warm_start true`, on by default). For a smooth trajectory the density is
*moving* in a predictable direction, so a **multi-step extrapolation** of the
self-consistent-charge (SCC) vector from several past steps lands closer to the
new fixpoint than the previous step alone — fewer SCF iterations, most
noticeably in MD (uniform timestep).

The extrapolated quantity is the full SCC mixing vector:
- **GFN1**: the shell charges `q_sh`.
- **GFN2**: `[q_sh; dp_at; qp_at]` (shell charges + atomic dipoles + quadrupoles).

The prediction is `P_pred = Σ_j w_j · P(n-1-j)` over the history of converged
steps, with **charge-conserving** weights (`Σ w_j = 1`).

`scf_extrapolation = none` reproduces the existing 1-step warm-start byte-for-byte; it is the global
default and the default of `-sp` and `-opt`. `-md` (SimpleMD, `simplemd.cpp`) switches native gfn1/gfn2 to `local`.

## Flags

| Flag | Default | Values | Meaning |
|------|---------|--------|---------|
| `-scf_extrapolation` | `none` | `none` \| `aspc` \| `gauss` \| `local` | Predictor scheme |
| `-scf_extrapolation_order` | `3` | integer ≥ 0 | ASPC order *k* (history *k+2*); Gauss polynomial degree |
| `-scf_extrapolation_apply` | `guess` | `guess` \| `xlbomd` | How the prediction couples to the SCF |
| `-scf_xlbomd_correctors` | `1` | integer ≥ 1 | Corrector SCF maps per step (`xlbomd` only) |

All four route to the `xtb` config scope (flat CLI flags auto-route). They apply
to `-method gfn1` and `-method gfn2`, in `-sp` (no effect: no history), `-opt`,
and `-md`.

### Predictor schemes

- **`aspc`** — Always Stable Predictor-Corrector (Kolafa, *J. Comput. Chem.*
  2004). Fixed coefficients `w_j = (-1)^j C(k+2, j+1)` over the last `k+2`
  converged steps (k=0 → `[2, -1]`, the 2-point linear predictor; k=3 →
  `[5, -10, 10, -5, 1]`). Time-reversible for a fixed MD timestep — the
  recommended scheme for MD.
- **`local`** (Dec 2026, 🤖, ⚙️, default of `-md`) — the new geometry is known before the SCF, so each atom gets its own weights: its
  surroundings within 4 Å (`exp(-r/1 Å)` and the direction to every neighbour) are fitted by those of the last 8 geometries
  (sum of the weights 1, ridge 1e-7, starting from `aspc` or the last step, whichever fits better), and the weights are applied to the charges and
  multipoles of the atom. With a cell, spin polarisation or fewer than two steps `aspc` is used. Not time-reversible. Only
  native gfn1/gfn2. Measurements below.
- **`gauss`** — least-squares polynomial of degree `order` fit to the SCC-vector
  history and extrapolated to the next step. More robust than high-order ASPC for
  the *irregular* step lengths of a geometry optimisation, where ASPC can
  overshoot.

### SCF coupling

- **`guess`** (default, **safe**) — the prediction only seeds the SCF initial
  guess; the SCF still iterates to `scf_threshold`, so the converged energy and
  density are unchanged within the threshold (same guarantee as the 1-step
  warm-start). A poor prediction can only cost a few extra iterations, never
  accuracy.
- **`xlbomd`** (**experimental**) — extended-Lagrangian Born-Oppenheimer MD: the
  SCC density is a **time-reversibly propagated auxiliary variable** (Verlet +
  Niklasson dissipation, `J. Chem. Phys.` **130**, 214109 (2009)) that seeds the
  SCF each step. The SCF then **converges normally** (the auxiliary is a good
  guess, so this is few iterations), so the energy is **exact**, and the
  time-reversibility of the auxiliary lowers long-MD energy drift. The dissipation
  order is `scf_extrapolation_order` clamped to 3..7 (default 3). The first K+1
  steps bootstrap with a normal SCF seeding the auxiliary trajectory.

  Note: a naive "few bare SCF maps, no convergence" corrector is **not
  contractive** for tight-binding SCF and diverges, so the implemented corrector
  converges — the iteration savings come from the good guess (like `guess` mode),
  while XL-BOMD's distinct value is the time-reversible auxiliary for MD energy
  conservation. `scf_xlbomd_correctors` is a minimum-corrector-iteration floor
  (default 1 = no effect; raise for tighter MD forces). MD only; use with
  `scf_extrapolation=aspc` and a fixed timestep. **Energy drift is unvalidated.**

## Usage

```bash
# MD with ASPC charge extrapolation (largest win at a fixed timestep)
curcuma -md mol.xyz -method gfn2 -scf_extrapolation aspc -scf_extrapolation_order 3

# Optimisation — prefer gauss (or a lower aspc order) for irregular LBFGS steps
curcuma -opt mol.xyz -method gfn1 -scf_extrapolation gauss -scf_extrapolation_order 2

# XL-BOMD MD (experimental — time-reversible auxiliary density, converged corrector)
curcuma -md mol.xyz -method gfn2 -scf_extrapolation aspc -scf_extrapolation_apply xlbomd
```

At `-verbosity 2` (`-verbosity 3` in opt/MD iterative mode) the per-step log
shows `SCF initial guess: aspc extrapolation over N steps`.

## Correctness and caveats

- **`guess` mode converges to the same fixpoint** as the 1-step warm-start within
  `scf_threshold`. Validated: caffeine GFN2 `-opt` reaches the same minimum
  (−42.1538368 Eh) with `none`/`aspc`/`gauss`. The
  `scf_extrapolation_caffeine` ctest (`ctest -L scf_extrapolation`) drives a
  smooth GFN1+GFN2 trajectory and asserts equal final energy **and** that
  aspc/gauss never cost more iterations than `none`.
- **Same loose-SCF gradient caveat as the warm-start**: at a loose
  `scf_threshold` (default 2e-5) the converged point sits anywhere in the
  convergence ball, so the gradient can shift at the ~1e-5 level. Tighten
  `-scf_threshold` for high-precision forces — independent of extrapolation.
- **MD vs opt**: the win is largest in MD (uniform timestep → ASPC is exact to
  its order). In `-opt` the LBFGS steps are irregular and high-order ASPC can
  overshoot; prefer `gauss` or a lower `scf_extrapolation_order`, or leave it off.
- **`xlbomd` is experimental** — energy conservation / drift is not yet
  validated. Treat results as exploratory.

## NVE drift with and without aspc (Nov 18, 2026)

`complex` (231 atoms), GFN2, NVE (`-thermostat none -seed 42`), 2 ps, 1 fs, 1 thread, n = 1 per row, mixed precision on:

| `scf_extrapolation`, `scf_threshold` | Etot slope (mEh/ps) | Epot rms vs `none` 1e-6 (mEh) | SCF iterations per step |
|---|---|---|---|
| none, 1e-6 (reference) | 0.080 | 0 | 13.0 |
| none, 1e-5 | 0.083 | 0.021 | 10.2 |
| aspc, 1e-5 | 0.099 | 0.017 | 7.95 |
| none, 2e-5 | 0.231 | 0.113 | 9.5 |
| aspc, 2e-5 | 0.092 | 0.018 | 7.1 |

Detrended Etot scatter 0.46 mEh in all rows; the slope scatter is about 0.2 mEh/ps (rough, n = 1), so only the
difference between the first and last row is not clearly noise. No trajectory left the reference by 5 mEh within 2 ps.
Wall time of the two 2e-5 rows: 1383 s (none) and 1212 s (aspc), five runs on one machine at the same time, only the
ratio is meaningful. Test: `cli_sqm_17_md_default_extrapolation`.

## Weights per atom, `local` (Dec 25, 2026)

Error of the predicted shell charges, largest per geometry, median over an MD of 80 steps (1410 atoms, 1 fs, offline from stored charges):
`aspc` 4.2e-3 (gfn1) and 4.6e-3 (gfn2), `local` 4.5e-4 and 3.9e-4. The fit takes about 5 ms per geometry (1410 atoms, one thread).
SCF iterations and MD step time on an Intel GPU: [SQM_SYCL.md](SQM_SYCL.md#charge-prediction-per-atom); CPU, 231 atoms (`macrocycle-bgal`), 60 steps:
gfn2 8.4 instead of 10.1 iterations per step (24.3 instead of 25.7 s), gfn1 6.5 instead of 7.6 (19.5 instead of 20.1 s), 3 threads, both runs at the same
time, one run each. The test `scf_extrapolation_caffeine` covers `local` (same energy, no more iterations than `none`).

NVE on the CPU, `macrocycle-bgal` (231 atoms), 0.5 fs, 2 ps from an unrelaxed start (about 1300 K), `-scf_threshold` default, slope of the total energy after the first
0.2 ps in mEh/ps, one run each:

| | none | aspc | local |
|---|---|---|---|
| gfn2 | -0.37 | -0.21 | 0.03 |
| gfn1 | -0.77 | -0.24 | -0.09 |

Scatter of the total energy 0.5 to 0.7 mEh in all six runs. `local` drifts no more than `aspc` here; one run each does not show that it drifts less.
Longer NVE on the CPU (Dec 28, 2026), 0.5 fs, velocities drawn at 500 K (330 and 260 K on average afterwards), default threshold, no removal of the
centre-of-mass motion, one thread per run, six runs at the same time. Slope of the total energy after the first 1 ps (173 atoms: 0.5 ps), each run:

| system | runs | none, mEh/ps | aspc, mEh/ps | local, mEh/ps | wall time none / aspc / local |
|---|---|---|---|---|---|
| triose, 66 atoms, gfn2, 20 ps | 4 (none: 2) | 0.006, 0.009 | -0.053, -0.063, -0.049, -0.081 | 0.000, -0.003, -0.003, -0.004 | 842 / 536 / 482 s |
| `jl22-bgal.conf6`, 173 atoms, gfn2, 5 ps | 3 | - | -0.048, -0.061, -0.088 | -0.011, 0.009, -0.008 | - / 545 / 520 s |
| triose, gfn1, 10 ps | 2 | - | -0.007, -0.016 | 0.003, -0.002 | - / 148 / 145 s |

Scatter around the line 0.05 to 0.11 mEh in all runs. `aspc` loses energy in all nine runs, with gfn2 0.05 to 0.09 mEh/ps; `local` shows no drift
beyond 0.011 mEh/ps, although it is not time-reversible, and is the fastest of the three. Wall times under load, 2 to 10 % below `aspc`.
Not tested: `-opt`, NVE beyond 20 ps, above 173 atoms or above 350 K for longer than 2 ps, bond breaking, charged and open-shell systems, CUDA/ROCm.

## What was tested / not tested

- **Tested**: caffeine GFN1+GFN2 along a smooth interpolated trajectory.
  `guess` (`aspc`/`gauss`): same converged energy as `none`, iteration count
  ≤ `none`. `xlbomd`: energy bit-identical to `none` (converged corrector) with
  fewer iterations; a short NVE MD stays bounded. Default-path regression (`none`)
  byte-unchanged across the `gfn1_validation`/`gfn2_validation`/`xtb_gradient`/
  `native_xtb`/`xtb_cpscf` suites. All in `ctest -L scf_extrapolation`.
- **Not tested**: MD energy drift beyond 20 ps (the NVE series above; the distinct
  XL-BOMD benefit — only smoke-tested for boundedness); systems with large
  per-step geometry changes / bond breaking; charged / open-shell systems; the GPU
  resident path (it consumes the same `m_wfn` guess, so it benefits transparently,
  but this was not separately benchmarked).

## Citations

When a scheme is actually applied, curcuma registers its reference in the
citation system (printed in the end-of-run summary and written to
`*_citations.bib`):

- **`aspc`** → Kolafa, J. *J. Comput. Chem.* **25**, 335–342 (2004),
  doi:10.1002/jcc.10385 (citation key `aspc` / `kolafa2004aspc`).
- **`gauss`** → Pulay, P.; Fogarasi, G. *Chem. Phys. Lett.* **386**, 272–278
  (2004), doi:10.1016/j.cplett.2004.01.069 (key `density_extrapolation` /
  `pulay2004fockdynamics`).
- **`xlbomd`** → Niklasson, A. M. N. *Phys. Rev. Lett.* **100**, 123004 (2008),
  doi:10.1103/PhysRevLett.100.123004 (key `xlbomd` / `niklasson2008xlbomd`).
