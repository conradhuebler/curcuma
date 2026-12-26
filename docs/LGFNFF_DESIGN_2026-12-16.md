# lgfnff: linearly scaling native GFN-FF, design (phase 0, Dec 16, 2026)

Status: 🤖 AI-generated design (Claude), not reviewed. No production code exists. Numbers come from
[lgfnff_pilot_2026-12-16.md](lgfnff_pilot_2026-12-16.md) (n = 1 per point unless stated); estimates are marked as such.

Goal of the operator: a GFN-FF variant whose step and set-up cost grow linearly with N, with its own energies and
parameters, falling back to today's `gfnff` when every cutoff is infinite (0 = off). Acceptance later: deviations of
the target quantities no larger than the scatter today's `gfnff` shows itself.

## 1. Where the N^2 is (summary of L0-A)

At 100k atoms (8 threads, default path) a step takes 29.0 s, of which the Phase-2 EEQ is 25.9 s (ppcg matvec 22.2 s,
matrix build 1.8 s, plausibility check 1.9 s), the workspace 2.1 s (Coulomb all pairs), the CN 0.85 s. The set-up
takes 192 s: Phase-1 EEQ 101 s, set-up Phase-2 EEQ 61 s, torsions 8.8 s, metallic character 7.9 s, bond list 4.6 s,
D4 list 4.3 s, topology CN 2.1 s. Everything else is already linear: D4 energy (50-Bohr list), repulsion, HB/XB,
bonded terms, localinv, D4 Gaussian weights. Memory: steady O(N) with `eeq_matrix_free` (13.4 GB, mostly the D4
list), set-up peak N^2 (packed Phase-1 matrix, 38 GB at 100k).

## 2. Architecture

**Neighbour lists.** One cell list per geometry (bin = largest cutoff incl. skin), from which half lists with a Verlet
skin (rebuild when an atom moved more than skin/2, as `nonbonded_skin_bohr` already does) are cut per term: CN
(10 Bohr), repulsion (20), D4 (lgfnff radius), HB/XB search (21.2), Coulomb/EEQ (rc). The non-periodic cell list
exists for repulsion/HB/XB/cutoff Coulomb (`SpatialCellList`, from `nb_cell_list_min_atoms` 800) and for the D4 CN
(`d4_cn_cell_list`); missing are the per-step CN list, the D4 pair build (count and fill scans), the bond list and
the topology CN. Lists below 800 atoms stay as they are (cost irrelevant), but must use the same radius.

**Sparse Phase-2 EEQ.** A_ij = V(r_ij) for r < rc (one kernel function, section 3), diagonal unchanged except the
self term. Storage: symmetric half list in CSR over the Coulomb neighbour list (index int32 + value FP64, 12 bytes
per pair), or matrix-free on that list (only indices; V recomputed per product, as `eeq_matrix_free` does today).
At water density and rc = 30 Bohr about 1700 neighbours per atom (850 stored), 1.0 GB at 100k (estimate); rc 20:
0.3 GB. The projected PCG keeps its structure: sparse matvec O(N k), fragment constraints by projection (no stored
constraint rows), `localinv` unchanged (already local, 8/10 Bohr), aspc start (`eeq_extrapolation`, H8). The
plausibility check becomes the sparse residual. The pair Coulomb energy/gradient run over the same list with the
same V; TERM 1b (dchi/dCN q) is unchanged. Cost estimate at 100k, rc 30: 8.5e7 pair products per matvec, 20-40 ms
on 8 threads, 24 iterations 0.5-1 s instead of 22 s (not measured).

**Phase-1 topology EEQ, exact reformulation (no cutoff parameter needed).** The Dijkstra stops at a 12 Angstrom path;
every farther pair (also every pair in different fragments) gets r = 1.175 * 13 Angstrom = 28.9 Bohr. With
alpha_i = alpha_eeq^2 <= 2.94^2 the product gamma r >= 28.9 / sqrt(17.3) = 6.9 > 5.92, so erf is exactly 1.0 in FP64
and every far element is the same constant K = 1/28.9 Bohr^-1 (to be re-checked against the Phase-1 alpha actually
used, incl. charge corrections). Hence A = S + K (J - I - M), S the near elements (path <= 12 Angstrom), M their
pattern, J the all-ones matrix: A x = S x - K (x + M x) + K sum(x). That is the reference matrix, applied in
O(N k) with k = atoms within 12 Angstrom of path; only the rounding order changes (class B). The Dijkstra rows are
already truncated (O(N k)). Charged fragments stay exact (nothing is cut). The dense packed Phase-1 matrix (the
set-up memory peak) disappears.

**Far field of the electrostatics: options.**
- Hard cut (today's `eeq_distance_cutoff`): rejected. Charges jump by 0.14-1.7 e at rc <= 40 Bohr, max|dG| 0.04-0.67
  Eh/Angstrom, NVE explodes (n = 2 seeds, two systems).
- Shifted force with neutralising self term (`sfneu`): smooth, FD-clean, converges as 1/rc^2; error dominated by the
  intramolecular term sum q_i q_j r_ij / rc^2 (water: -0.35/rc^2 Eh per molecule, measured within 25 %).
- Force switch with neutralising self term (`fsw`, r_on..rc): exact below r_on apart from a constant that the self
  term removes; molecules smaller than r_on are exact; error from the dipole far field beyond r_on only.
- DSF (damped, a = 0.1/Bohr): error does not fall with rc (it approximates a periodic sum); rejected for non-periodic.
- Ewald/PME: only with a cell; already exists (CPU/CUDA/ROCm Ewald, O(N^1.5) with the stored real-space kernel);
  lgfnff with a cell keeps Ewald, PME would be a separate package.
- FMM: exact to a tolerance, no reference change, but large implementation and GPU effort; not for phase 1.

**Recommendation: `fsw` with r_on = 15, rc = 30 Bohr (Coulomb and EEQ, one kernel), neutralising self term.** Measured
(n = 1 geometry each): dE per atom <= 6.4e-6 Eh, max|dG| 3.2e-4 to 9.6e-4 Eh/Angstrom, max|dq| 2.5e-3 to 6.3e-3 e
on five systems of 648-12690 atoms; structure pairs |ddE| <= 0.03 kcal/mol (3 pairs); NVE indistinguishable from
the reference over 500 fs (n = 2 seeds, two systems). `sfneu` at rc 30 is the fallback (simpler, smoother; dE per
atom 3e-5 to 1.6e-4 Eh, max|dG| 3e-4 to 1.5e-3, pairs <= 0.026 kcal/mol). The force error of 1e-3 Eh/Angstrom is
1-2 % of typical thermal forces; whether it moves ensemble observables is the open acceptance question (section 4).

**Other terms (class C unless noted).** D4: a quintic switch of the pair energy between r_on,d and rc,d (e.g. 25/30
Bohr) instead of today's hard 50; tail error per atom about -(pi/3) rho C6_avg / rc^3 (estimate without damping: -1e-5 Eh per atom
at 25 Bohr for organic density 0.015 atoms/Bohr^3, C6_avg 10 Eh Bohr^6), largely constant at fixed density, and it shrinks the steady memory
(pairs scale as rc^3: 50 -> 30 Bohr is 4.6x fewer). CN: cell list, same 10-Bohr radius (class A if the pair order is
kept, else B). Topology CN 40 Bohr: cell list (A). HB/XB: unchanged. Set-up scans (bond list, metallic character,
D4 count/fill, torsions, angles): cell lists or the bond graph (A); torsion/angle N^2 helpers still to be located.

**Set-up parallelisation.** Phase-1 Dijkstra rows and the sparse Phase-1 solve already run on the pool; after LG2/LG3
the remaining set-up is list building, parallel per cell. Estimate at 100k: tens of seconds instead of 192 s.

## 3. Parameter design

- Call: `-method lgfnff` as a catalog alias (row in `method_catalog.cpp`, scope `gfnff`) that sets `gfnff.linear true`
  plus the lgfnff defaults; equivalently `-method gfnff -gfnff.linear true`. Every individual value can be overridden.
- One cutoff set, read once in `GFNFF::GFNFF(const json&)` into a struct (e.g. `GFNFFCutoffs`) that is the ONLY source
  for EEQSolver, FFWorkspace, the CUDA/ROCm SoA uploads and `activeCutoffsBohr()`; no site reads its own default.
- PARAMs (snake_case, `gfnff.h`, category "Linear scaling"; default = today):

| PARAM | lgfnff value | today (= gfnff) |
|---|---|---|
| `linear` | true | false |
| `coulomb_cutoff_bohr` (EEQ matrix, pair energy, gradient) | 30 | 0 (= infinite) |
| `coulomb_switch_on_bohr` | 15 | - |
| `coulomb_kernel` (`fsw`, `sf`) | fsw | - |
| `dispersion_cutoff_bohr` (exists, semantics fixed) | 30 | 0 = today's 60/50 |
| `dispersion_switch_on_bohr` | 25 | - (hard) |
| `cn_cutoff_bohr` (exists) | 10 | 10 |
| `eeq_phase1_sparse` (exact, class B) | true | false |
| `list_skin_bohr` (shared Verlet skin) | 2 | 2 (`nonbonded_skin_bohr`) |

- `eeq_distance_cutoff` and `coulomb_r_cut` become aliases that are refused together with `linear` (and, as LG0,
  are made consistent or refused in plain gfnff: today they produce non-variational forces, pilot section L0-B).
- With a cell: Coulomb stays Ewald (`coulomb_ewald`), the other lgfnff radii apply with minimum image.

## 4. Acceptance protocol (reference = today's gfnff, same binary)

Single points are deterministic (solver settings of today's gfnff agree to 1e-11 Eh, H9 of
[GFNFF_EEQ_WARMSTART_2026-12-16.md](GFNFF_EEQ_WARMSTART_2026-12-16.md)); the noise that counts is that of
ensemble quantities (seed scatter). Each quantity is reported with n in the same sentence.

| Quantity | Measurement | Noise of today's gfnff | Threshold "practically equal" |
|---|---|---|---|
| FD gradient (MANDATORY gate) | `-dump_gradient` vs central FD of `-sp`, 30+ components, 3 systems | FD residual of the reference (5e-7 to 1.6e-6 Eh/Angstrom here) | not above the reference |
| Fragment charges | sum q per fragment | exact (<= 3e-8 e, file precision) | exact |
| Delta E between structures | conformer pairs/ensembles (aaa-bglc, aaa-host, trisaccharide, an S30L/MOR41 subset) | 0 (deterministic); port tolerance vs the references 0.07 kcal/mol | abs ddE <= 0.07 kcal/mol each; ordering unchanged |
| NVE drift | >= 10 ps, dt 0.5 fs, 2-4 seeds | today's seed range | inside it |
| Density (box) | NPT protocol of the vault lab note (432 H2O, Berendsen, 20 ps + 20 ps, seeds) | 1.023 +- 0.010 g/cm3 (n = 4) | difference of means < 1 SD and Welch p > 0.05 |
| Density (droplet, no cell) | central density, 512/1024 H2O, NVT (vault Arm B) | measure (n >= 3) | as above |
| R_g of PEO | peo201 in water, NVT 300 K, >= 4 seeds, >= 200 ps | measure | difference < 1 SE of the reference |
| g_OO max/min, coordination | box and droplet runs above | measure | inside the seed range |
| Speed/memory | 12k-100k, step and set-up | - | exponent <= 1.15, no N^2 buffer |

## 5. Work packages (order = numbering)

| WP | Content | Class | Effort | Risk |
|---|---|---|---|---|
| LG0 | One cutoff struct; fix or refuse the inconsistent cutoff paths (N > 200 gate, `coulomb_r_cut` alone, auto cutoff, dead dCN radius, D4 help text and skin 0) | A for defaults | 1 d | low |
| LG1 | Cell lists: per-step CN, D4 pair build, repulsion below 800, topology CN | A (B if the CN sum order changes) | 2-3 d | low |
| LG2 | Set-up scans: bond list, metallic character, torsion/angle helpers (locate first) | A | 2-3 d | medium (topology code is large) |
| LG3 | Phase-1 sparse + constant reformulation | B | 3-4 d | medium (saturation check, charged fragments, ipis re-solves) |
| LG4 | Coulomb kernel `fsw`/`sf` shared by EEQ and pair term; sparse Phase-2 (CSR or list-based matrix-free), sparse plausibility | C (lgfnff only) | 4-6 d | medium |
| LG5 | D4 switch and radius | C | 1-2 d | low |
| LG6 | No N^2 buffer anywhere (distances, packed matrices), set-up threading | A | 2 d | low |
| LG8 | Acceptance campaign (section 4) | - | 2-3 d compute | results may reject the defaults |
| LG7 | CUDA, then ROCm: device lists, same kernel and cutoff struct | A/C as on the CPU | 5-10 d | high (bitwise traps, ABI) |

LG1, LG2, LG3, LG6 also speed up plain gfnff without changing it beyond rounding; LG4/LG5 are the only class C parts.

## 6. Open questions for the operator

1. Far-field form as lgfnff default: `fsw` 15/30 (exact for small molecules, best absolute energies) or `sfneu` 30
   (one parameter fewer, slightly larger energy offset)? Larger rc (40) halves the force error and costs 2.4x pairs.
2. Thresholds: is abs ddE <= 0.07 kcal/mol (today's port tolerance) right, and is a force error of 1e-3 Eh/Angstrom
   acceptable if the ensemble quantities pass?
3. Charged fragments (ions, polyelectrolytes): the neutralising self term cancels the constant shift only for
   neutral sets. Refuse lgfnff with net-charged fragments, or add a monopole treatment (measurement needed)?
4. May LG3 (exact Phase-1 reformulation, class B) become the default of plain gfnff after the gate?
5. LG0 changes the behaviour of the existing opt-in parameters (`eeq_distance_cutoff`, `coulomb_r_cut`): fix, refuse,
   or remove them?
6. Periodic systems: lgfnff with Ewald unchanged (only D4/CN/lists linear), or also a cutoff Coulomb with a cell?
7. Priority of the GPU port (LG7) against the CPU work.
