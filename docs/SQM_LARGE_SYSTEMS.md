# Native GFN large-system modes

> Status: 🤖 AI-generated, ⚙️ machine-tested (June 2026). **Approximate, opt-in**
> research paths — NOT human production tested. The dense default is unchanged.
> Validate against the dense reference before research use.

The native GFN1/GFN2 SCF (`curcuma::xtb::XTB`) is dense: the wall above ~1000
atoms is the **O(N³) eigensolve**. The `-large_system_mode` modes trade a
controlled, *measurable* accuracy loss for the ability to run large systems by
exploiting locality. They are opt-in via `-large_system_mode`; the default
`none` is the exact dense path and is byte-for-byte unchanged.

```
-large_system_mode none        # default: exact dense O(N^3) eigensolve
-large_system_mode fragments   # disconnected-fragment SCF
-large_system_mode sparse      # sparse + non-orthogonal density purification (0 K, gapped)
-large_system_mode local       # localised occupied orbitals (Dec 2026), with gradient: SQM_LOCAL_DENSITY_2026-12.md
```

**For a large connected, closed-shell molecule with a gap use `local`** (faster than the dense SCF from about 1400 to 2000
atoms, a few uEh off, with gradient): [SQM_LOCAL_DENSITY_2026-12.md](SQM_LOCAL_DENSITY_2026-12.md). The rest of this page is about the
other two modes. The former `dc` mode (divide and conquer, energy only) was removed on Dec 29, 2026: it was slower than the dense SCF
(1410 atoms, 8 threads: 7.8 s at buffer 6 Bohr and 29.7 s at 10 Bohr against 1.9-3.1 s). An unknown mode name is an error.

These two **reuse the validated dense `XTB` engine** (SCF, gradient, dispersion,
energy evaluation); only the partition/assembly or the eigensolve replacement is
new. Energies are evaluated through the existing, tblite-validated
`evaluateComponentsAtFixedDensity`, so a large-system mode's correctness reduces
to producing a density that converges to the dense one — which the accuracy
tables below confirm.

---

## Combination with `-eigensolver`

The two modes propagate `-eigensolver` differently. `-eigensolver` itself
(`mkl` / `native` / `purify` / `lobpcg`, see [SQM_EIGENSOLVE_GPU.md](SQM_EIGENSOLVE_GPU.md))
governs **how the eigenvalue problem is solved**; `-large_system_mode` governs
**how the system is partitioned**. They compose like this:

| `-large_system_mode` | `-eigensolver` propagation | notes |
|----------------------|----------------------------|-------|
| `none` (default) | applies to the single dense matrix | unchanged from the default path |
| `fragments` | applies **per fragment** (each fragment is a small dense SCF) | `-eigensolver=purify` on every fragment forces T=0 |
| `sparse` | **ignored** — sparse IS the eigensolver replacement | `-eigensolver` is consulted for nothing; the driver always runs purification |

**Hard rule (cell):** every `-large_system_mode` other than `none` with a unit cell is an error in `setMolecule`
(the drivers are cell-free; until Nov 23, 2026 they returned a silent vacuum energy). See docs/WP-PERIODIC-XTB.md.

**GPU:** the drivers have no device path on any backend (`-gpu cuda|rocm|vulkan`): their XTB objects carry no device
hooks, so the whole calculation runs on the CPU. The GPU adapter (`xtb_gpu_adapter.h`, `setMolecule`) warns once and
counts it as a GPU fallback, so `-gpu_strict true` stops (Nov 24, 2026; before, the CPU run was silent).

**Hard rule:** `-large_system_mode=fragments + -eigensolver=purify` requires
`-electronic_temperature 0`. Purification is 0-K by construction (integer
occupation, no Fermi smearing). The wrapper enforces this as a **hard error in
`setMolecule`** — not a warning, not a silent fallback. Example:

```bash
# OK: T=0, purify runs per fragment (fragments mode — each fragment is a full SCF)
./curcuma -sp cluster.xyz -method gfn2 \
          -large_system_mode fragments -eigensolver purify -electronic_temperature 0

# HARD ERROR: T=300 incompatible with purify
./curcuma -sp cluster.xyz -method gfn2 \
          -large_system_mode fragments -eigensolver purify -electronic_temperature 300
# NativeXtbMethod: -eigensolver=purify is 0-K only; set -electronic_temperature 0
```

---

## `fragments` — disconnected-fragment SCF

Partition by **bond connectivity** (`Molecule::GetFragments`), run one dense SCF
per fragment, **sum** energies and **scatter** each fragment's charges/gradient
onto its atoms (block-diagonal). Exact for non-interacting fragments; **neglects
all inter-fragment coupling**. A connected molecule is a single fragment →
transparent exact dense fallback. **Energy + gradient** (the only mode with a
gradient — geometry optimisation works).

Use for: non-bonded molecular clusters / many-molecule assemblies. Charged
multi-fragment systems are not supported (each fragment treated as neutral; warns).

**Validation** — 8 well-separated waters (2×2×2 grid), error vs dense = the
neglected inter-water interaction, which vanishes with separation:

| spacing | dense / Eh | fragments / Eh | error |
|--------:|-----------:|---------------:|------:|
| 5 Å | -40.56363345 | -40.56296612 | 0.667 mEh |
| 8 Å | -40.56328980 | -40.56296612 | 0.324 mEh |
| 12 Å | -40.56309210 | -40.56296612 | 0.126 mEh |
| 20 Å | -40.56299735 | -40.56296612 | 0.031 mEh |

Connected molecules (caffeine, triose) reproduce the dense energy **exactly**
(single-fragment fallback). Optimisation converges (grad norm → 1e-5).

---

## `sparse` — sparse + non-orthogonal purification

The O(N) path for **gapped** systems at **0 K** (`-electronic_temperature 0`).
Replaces the eigensolve with non-orthogonal **canonical density-matrix
purification** (Palser & Manolopoulos, *Phys. Rev. B* **58** (1998) 12704,
generalised to the S metric: products P² → PSP, traces Tr(P) → Tr(PS)). It
purifies the projector `M = P·S` (plain matrix powers; the metric enters only in
the M₀ initial guess and the AO density recovery `D = 2·M·S⁻¹`). The converged
projector is pruned at `-large_system_sparse_threshold` and the pruned density
feeds the SCF, so the charges feel the sparsity. **Gapped only** — purification
needs a HOMO–LUMO gap; on non-convergence it warns and **falls back to the
eigensolver** (energy stays correct, sparsity unavailable). **Energy-only.**

> First cut: **dense Eigen storage + thresholding** — it measures the energy
> error and the achievable **nnz fraction** vs the threshold (the validation
> contract). True sparse storage / S⁻¹-free O(N) work is **deferred**, so on
> very large N this is currently slow (dense O(N³) per purification step).

**Accuracy knob = `-large_system_sparse_threshold`** (energy → dense as threshold
→ 0; nnz decreases as the threshold grows).

**Validation** — 0 K, vs dense-0K. Energy error / projector nnz fraction:

`complex` (231 atoms, dense-0K -329.52707823 Eh):

| threshold | error | nnz(M) |
|----------:|------:|-------:|
| 0 | 0.057 mEh | 1.000 |
| 1e-6 | 0.057 mEh | 0.842 |
| 1e-5 | 0.057 mEh | 0.604 |
| 1e-4 | 0.074 mEh | 0.330 |
| 1e-3 | 0.474 mEh | 0.136 |

`caffeine` / `triose` converge to the dense-0K energy to ~1e-4 mEh at threshold 0
and sparsify with the threshold (triose: nnz 1.00 → 0.38 over 0 → 1e-3).
Larger / more insulating systems sparsify more (density-matrix nearsightedness,
Kohn 1996) — at 1e-5 `complex`'s projector is already 60 % sparse for a 0.057 mEh
error. The 0.057 mEh floor at threshold 0 is the purification's idempotency
tolerance vs the eigensolver (≈0.25 µEh/atom).

**Scope of the validation.** Purification + sparsity is demonstrated on
**gapped systems up to `complex` (231 atoms)**. On the 1410-atom `polymer` the
purification does **not** converge and `sparse` **falls back to the eigensolver**
(the energy is still exact, -2088.25340678 Eh): the frontier-orbital gap is too
small for the first-cut canonical-PM watchdog at that scale, and the dense-storage
purification is in any case O(N³) per step (~3 min) until true sparse storage
lands. So `sparse` today is a **validated-but-small-scale** prototype; for large
connected systems see `local`.

---

## Out of scope (first-cut prototypes)

- Analytic gradients of `sparse` (energy only).
- True sparse storage / cell lists / FMM-Ewald long-range Coulomb (the Coulomb
  `gamma·q` stays an O(N²) matvec).
- Metallic / gapless systems (`sparse` requires a gap and
  falls back to the eigensolver).
- Periodic boundary conditions; inter-fragment electronic polarisation in
  `fragments`.

## Reproduce

```bash
cd release
# dense reference
./curcuma -sp ../test_cases/molecules/larger/complex.xyz -method gfn2
# sparse sweep (0 K, gapped)
./curcuma -sp ../test_cases/molecules/larger/complex.xyz -method gfn2 \
          -large_system_mode sparse -large_system_sparse_threshold 1e-5 -electronic_temperature 0 -verbosity 1
# fragments + native eigensolver: many-fragment cluster, MKL-free pipeline
./curcuma -sp cluster.xyz -method gfn2 \
          -large_system_mode fragments -eigensolver native
# fast ctest
ctest -L large_system --output-on-failure
```
