# CLAUDE.md - Curcuma Development Guide

## Overview

**Curcuma** is a molecular modelling and simulation toolkit for computational chemistry, force fields, and quantum calculations.

**Educational Purpose**: Teaching and research platform prioritizing pedagogical clarity over complex software engineering. Goal: learn, understand, and implement computational chemistry methods without getting lost in C++ abstractions.

## Very General Instructions for AI Coding
- Avoid flattery, compliments, or positive language. Be clear and concise. Do not use agreeable language to deceive.
- Do comprehensive verification before claiming completion
- Show me proof of completion, don’t just assert it
- Prioritize thoroughness over speed
- If I correct you, adapt your method for the rest of the task
- No completion claims until you can demonstrate zero remaining instances
- Dont use git -A to blindly add files

## AI-Generated Content and Validation Policy

### Status Labels — Definitions
These labels are used throughout CLAUDE.md files and documentation. Only the human operator may assign ✅ TESTED or ✅ APPROVED.

| Label | Meaning | Who sets it |
|-------|---------|-------------|
| 🤖 AI-generated | Code written by AI, not reviewed by human | AI |
| ⚙️ Machine-tested | Passes automated tests (CI, ctest) | AI |
| 👁️ Human-reviewed | Human has read and understood the code | Human only |
| ✅ TESTED | Human has run it on real problems and it behaves correctly | **Human only** |
| ✅ APPROVED | Human confirms correctness, ready for production | **Human only** |

**The AI must never write ✅ TESTED or ✅ APPROVED on its own work.**

### Conservative Self-Assessment Rules for AI
When documenting implemented features, the AI must apply these rules:

1. **Automated tests pass ≠ correct** — tests only cover what was anticipated. Unknown failure modes exist.
2. **Agreement with reference on test molecules ≠ general correctness** — the reference comparison is only as broad as the test set.
3. **No gaps visible ≠ no gaps exist** — absence of a known bug is not the same as correctness. Especially for AI-generated scientific code: the most dangerous bugs are those that produce plausible but wrong results.
4. **"Implemented" means the code compiles and runs** — it does not imply physical correctness, numerical stability across all inputs, or completeness relative to the reference method.
5. **When in doubt, add a caveat** — a caveat that turns out to be unnecessary is harmless. A missing caveat on wrong code causes user errors.

### Required Documentation for New AI-Generated Features
Every new method or capability added by AI must include in its CLAUDE.md:
- What was tested (which molecules, which conditions)
- What was **not** tested (system classes, edge cases, conditions)
- What is **not implemented** relative to the reference method
- A note that human production testing is pending until the human removes it

## General Instructions

- Each source code dir has a CLAUDE.md with basic information of the code and logic
- **Keep CLAUDE.md files FOCUSED and CONCISE** - ONE clear idea per bullet, max 1-2 lines
  - ❌ DON'T: Multi-paragraph explanations, code examples, historical details
  - ✅ DO: Brief statements with links to detailed docs if needed
  - ✅ DO: "✅ **Feature name** - Brief description" for completed items
- **Instructions blocks** contain operator-defined future tasks and visions for code development
- Only include information important for ALL subdirectories in main CLAUDE.md
- Preserve new knowledge from conversations but keep it brief
- Always suggest improvements to existing code
- **Keep entries concise and focused to save tokens**
- **Keep git commits concise and focused**
- **Rule of thumb**: If a CLAUDE.md section exceeds 20 lines, consider if it's better placed elsewhere
- Newly added features need a precise and short documentation under docs/, a link to the documentation from claude.md and a note in the readme

## Development Guidelines

### Code Organization
- Each `src/` subdirectory contains detailed CLAUDE.md documentation
- Variable sections updated regularly with short-term information
- Preserved sections contain permanent knowledge and patterns
- Instructions blocks contain operator-defined future tasks and visions

### Implementation Standards

#### Educational-First Design Principles
- **Core functionality visibility**: Always provide clear, direct access to the computational chemistry implementation
- **Minimal abstraction layers**: Avoid unnecessary templates, inheritance hierarchies, or design patterns that obscure the scientific content
- **Algorithm transparency**: The actual mathematical/physical implementation should be easily locatable and readable
- **Documentation focus**: Emphasize *what* the code does scientifically, not just *how* it's structured
- **Learning-oriented comments**: Include references to equations, papers, and theoretical background in code comments
- **Method implementation clarity**: Each computational method should have a clear entry point with minimal indirection
- **Accuracy:** 100 % with respect to referenz implementation for any scientific method

#### Code Organization for Learning
- **Flat over hierarchical**: Prefer simple, direct implementations over complex class hierarchies
- **Self-contained modules**: Each computational method should be understandable without deep knowledge of the entire system
- **Clear naming**: Function and variable names should reflect their scientific meaning
- **Minimal templates**: Only use templates when absolutely necessary; prefer explicit types for clarity
- **Direct implementations**: Avoid hiding core algorithms behind layers of abstractions

#### Standard Development Practices
- Mark new functions as "Claude Generated" for traceability
- Document new functions briefly (doxygen ready) with scientific context
- Document existing undocumented functions if appearing regularly (briefly and doxygen ready)
- Remove TODO Hashtags and text if done and approved
- Implement comprehensive error handling and logging
- Maintain backward compatibility where possible
- **Always check and consider instructions blocks** in relevant CLAUDE.md files before implementing
- Reformulate and clarify task and vision entries if not already marked as CLAUDE formatted
- In case of compiler warning for deprecated functions, replace the old function call with the new one
- Implement timing analysis for complex functions
- Keep track of significant improvements in AIChangelog.md, one line per fact (the file is an index; long entries live in docs/changelog/, open tasks in TODO.md, old TODO text in docs/TODO_ARCHIVE_2026-10.md)
- **Complex Architecture Documentation**: Factory patterns, dispatchers, and multi-step workflows require comprehensive inline documentation following docs/ARCHITECTURE_DOCUMENTATION.md standards
- **Finite-difference gate for energy methods (MANDATORY, Jul 2026)**: Any method that returns a gradient must pass an FD check of the **fully assembled** surface (`-dump_gradient` vs. central differences on `-sp` energies), not of its components. Component-level unit tests cannot see a unit or convention break at an integration seam: a Delta-ML gradient exact to 1e-11 in isolation was still 1.89x wrong once added to a base method reporting Eh/Bohr instead of Eh/Angstrom, and the error was invisible in every energy.
- **BMT output compatibility (MANDATORY)**: Every capability that writes output files MUST route them through `outputPath()` (CurcumaMethod subclasses) or `BMTUtils::outputPath()` (standalone handlers). Hardcoded CWD paths are not permitted. Verify with `-no_bmt` (legacy) and default BMT mode before merging.
- **Output symbols**: no box-drawing characters, emoji or checkmarks in output. Letters with diacritics (u-umlaut, e-acute, A with ring) are plain UTF-8 and allowed. Symbols such as sigma, degree, plus-minus, Greek letters, superscripts and arrows go through the `SYM_*` macros of `src/core/output_symbols.h` (Unicode by default, ASCII with `-DCURCUMA_UNICODE_OUTPUT=OFF`); see [docs/OUTPUT_SYMBOLS.md](docs/OUTPUT_SYMBOLS.md). PARAM help texts follow the same rule: symbols as `SYM_*` macros between the string literals (`"Eh/Å" SYM_SQ`), which the parameter generator passes through.

#### Parameter Definition Standards (MANDATORY for new capabilities)
- **ALL new capabilities MUST use Parameter Registry System** - no static JSON configurations
- **Definition Location**: Define parameters in capability header using PARAM macros within `BEGIN_PARAMETER_DEFINITION(module)` block
- **Naming Convention**: Use **snake_case** exclusively (`max_iterations`, not `MaxIterations` or `maxIterations`)
- **Include Required**: Add `#include "src/core/parameter_macros.h"` to capability header
- **Help Text**: Provide comprehensive, user-facing descriptions for each parameter
- **Categories**: Group parameters logically (Basic, Algorithm, Output, Advanced)
- **Aliases**: Add old parameter names as aliases for backward compatibility during migration
- **Type Safety**: Use correct ParamType (String, Int, Double, Bool) matching C++ type
- **Constructor**: Use `ParameterRegistry::getInstance().getDefaultJson("module")` instead of static JSON
- **Build Verification**: Run `make GenerateParams` and check for validation warnings
- **Documentation**: See reference implementation in `src/capabilities/analysis.h`
- **Migration Guide**: Follow [docs/archive/PARAMETER_MIGRATION_GUIDE.md](docs/archive/PARAMETER_MIGRATION_GUIDE.md) for existing capabilities
- **New energy methods and method parameters**: declare them in the method catalog (`src/core/energy_calculators/method_catalog.cpp`: names, status, gradient, GPU, parameter groups); help, routing and the unread-parameter warning are organised per method, ctest `method_catalog_consistency` enforces it ([docs/METHODS_OVERVIEW.md](docs/METHODS_OVERVIEW.md))

#### Copyright and File Headers
- **Copyright ownership**: All copyright remains with Conrad Hübler as the project owner and AI instructor
- **Years**: a new file gets the current year; an existing header keeps its range, no mass edits of the years
- **Claude contributions**: Mark Claude-generated code sections but copyright stays with Conrad
- **Format**: `Copyright (C) <first year> - <last year> Conrad Hübler <Conrad.Huebler@gmx.net>`
- **AI acknowledgment**: Add Claude contribution notes in code comments, not copyright headers

#### Code Structure Guidelines
- **Main computational functions**: Should be easily findable and readable without deep C++ knowledge
- **Algorithm documentation**: Include mathematical formulations and literature references
- **Parameter transparency**: Make method parameters and their physical meaning obvious
- **Debugging accessibility**: Provide easy ways to inspect intermediate results and algorithm steps
- **Educational examples**: Include well-commented example usage in documentation

## Current Capabilities

Long form with all measurements: [docs/CAPABILITY_NOTES_2026.md](docs/CAPABILITY_NOTES_2026.md). Campaign history and
numbers: [docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md).

> **Default method is `gfnff` for every capability** (`-sp`, `-opt`, `-md`, `-hessian`, `-confsearch`, `-casino`): fast,
> general purpose. **`gfn2` is the accurate one** (native GFN2-xTB, ~100x slower, with electronic structure). `uff` is
> no capability's default; it stays the default only of `ForceFieldGenerator`'s own `method` parameter, which selects
> the force field that class builds (uff | uff-d3 | qmdff | cg).

> **Native ab-initio QM is WIP** (Dec 2026): [docs/QM_STATUS.md](docs/QM_STATUS.md).

> ⚠️ **All native QM/FF methods are 🤖 AI-implemented and ⚙️ machine-tested only. None is ✅ TESTED.** Validate against an
> external reference before research use.

| Method | Status / what was checked | Docs |
|---|---|---|
| `gfn2` native | 15/16 `sqm_reference` at 1e-8 vs tblite (231-atom `complex` open); GMTKN55 vs xtb 6.7.1 within 0.017 kcal/mol (D4 ATM cutoff split, `-xtb.d4_atm_cutoff 40.0` removes it; `-scf_criterion xtb` sets ATM 40 / pair 72 Bohr, peo201 within ~2 uEh of xtb, #47); open shell, d-shell, MOR41 95/95 < 1e-6 Eh vs tblite | SQM_VALIDATION.md, SCF_MODES.md, SQM_DSHELL_WP.md |
| `gfn1` native | 14/16 `sqm_reference` at 1e-8 (He2, `complex` open); halogen-bond term; residual 0.011 kcal/mol is the xtb/tblite STO-6G split (`-xtb.sto6g_legacy_4sp true`) | SQM_WP2_gfn1_accuracy.md |
| `gfnff` native | port of GFN-FF; vs pprcht/gfnff over every structure: MOR41 and GMTKN55 max 0.07 kcal/mol (Known Issue #25, with `-gfnff.inversion_sort_xtb false`); S30L-CI max 0.58, from the deliberate sTors deviation (0.05 with `-gfnff.storsion_reference_loop_bug true`, #12); inversion sort follows xtb since Nov 24, 2026 (#34 d); vs xtb differs where xtb and pprcht differ (#6, #21) | GFNFF_STATUS.md, S30L_GFNNF_VALIDATION.md |
| `hf` / `hf-3c` / `lda`/`pbe`/`b3lyp` / `tpss`/`scan` / `mp2` / `ri-mp2` / `lmp2` / `ccsd` native | native RHF/RKS (`QMEngine`, `-qm.*`), MP2 (with gradient), RI-MP2, PNO-RI-MP2, RCCSD (energies), CUDA for HF/KS-DFT/MP2/RI; times: QM_TIMING_ORCA_PYSCF_2026-10.md; `hf` vs ORCA 6.1 <=4e-9 Eh; `hf-3c` vs ORCA <=7e-8 Eh; HF gradient <=2e-10 Eh/Bohr; `lda`/`pbe`/`b3lyp` vs PySCF same grid <=3e-11 Eh, gradient <=4e-11 Eh/Bohr (-md untested); `tpss`/`scan` vs PySCF <=1.4e-11/9.7e-12 (SCAN grid-sensitive), CUDA; closed shell, H-Rn | NATIVE_QM_IMPLEMENTATION.md, QM_GPU_ROADMAP.md, WP11_meta_gga.md |
| double hybrids `b2plyp`, `b2gp-plyp`, `dsd-blyp`, `dsd-pbep86`, `revdsd-pbep86` (+ `-d3bj`, `-d4` names) native | hybrid KS + c_os/c_ss RI-PT2 on KS orbitals, D3(BJ) for `-d3bj`, D4 for `-d4`, `pbe/b3lyp/tpss/scan-d4` (vs dftd4 <=1e-17 Eh, CPU); KS/PT2 parts vs PySCF same grid <=1.5e-11 Eh, vs ORCA 6.1 matched <=4e-8 Eh (small molecules); analytic gradient (Z-vector with f_xc), `-opt` works: vs FD <=1.7e-10 Eh/Bohr, vs ORCA <=1.8e-6; defaults: frozen core, P86 on VWN5 (`-qm.p86_lda pz81`); CUDA except the host PT2 intermediates of the gradient | DFT_ROADMAP/WP12_doppelhybride.md |
| `pm3`/`am1`/`mndo` native | 21/21 tests vs Ulysses (< 4 µEh) | MNDO_INTEGRALS.md |
| `eht` native | machine-tested | |
| External | TBLite (`tblite-*`, `ipea1`), XTB (`xtb-*`), Ulysses (`ugfn2`, PM6, RM1 ...), ORCA, DFT-D3/D4, `xtb-gfnff` | |
| `deltaml` (branch `feature/delta-ml`) | 🤖 `E_ref - E_base`: ACSF + sparse KRR, `-activelearn` fits, `-method deltaml:<model.json>` applies; machine-tested, three molecules (GFN2), DFT on two. Held out: forces 1.7x-4.2x better than GFN-FF, conformers (also minima of unseen basins) better ordered; lowest conformer not found more reliably; no gain as pre-optimisation before GFN2; NVE MD stable (n=1), frames at the GFN2 energy level but torsion populations not closer to GFN2 than GFN-FF; DFT: forces 2x-2.8x, energy only with the energy model; 11-25x GFN-FF | DELTA_ML_SAMPLING_2026-10.md |
| Force fields | UFF, QMDFF, coarse-grained `cg` (`-load_ff_json`), parameter caching for all | CLEANUP_2026_09.md |

- **Open shell native QM** (Nov 2026): UHF/UKS for `hf`/`hf-3c`/`lda`/`pbe`/`b3lyp` with `-spin <unpaired>`, CPU only; vs PySCF <=1.6e-12 Eh (UKS same grid 1.5e-11), ORCA <=1.7e-9 Eh, gradients <=5e-12 Eh/Bohr; meta-GGA, double hybrids, MP2/CCSD/LMP2 reject open shell: [stage 5b](docs/NATIVE_QM_IMPLEMENTATION.md#stage-5b-open-shell-uhf-and-uks-nov-2-2026).
- **SCF robustness native QM** (Nov 2026, 🤖, ⚙️, opt-in): `-qm.scf_level_shift`, `-qm.scf_stability check|follow` (RHF -> RHF/UHF, UHF internal; follow can switch to UHF), host loops, vs PySCF: [QM_SCF_LEVEL_SHIFT_STABILITY_2026-11.md](docs/QM_SCF_LEVEL_SHIFT_STABILITY_2026-11.md).
- **Periodic native HF/DFT** (Nov 2026, 🤖, ⚙️): `hf`, `lda`, `pbe`, `b3lyp`, `tpss`, `scan` with an orthorhombic `unitcell` = Gamma-point RHF/RKS, UHF/UKS (`-spin`), charged only with `-qm.pbc_charged background`, RI-JK, exxdiv ewald, own grid, vs PySCF <= 1e-10 Eh, gradient (FD <= 1e-7 Eh/A), semi-numerical virial (barostats); `-gpu cuda`: setup fit, J/K, gradient partly on the device (section GPU); Gamma only (finite-size error: section K); opt-in factorised exchange `-qm.pbc_k_screen 1e-10` (S1); other native QM methods refuse a cell: [QM_PERIODIC_2026-11.md](docs/QM_PERIODIC_2026-11.md).
- **Seminumerical exchange** (Nov 2026, opt-in `-qm.exchange_method cosx`, with `-qm.ri j` = RIJCOSX): closed-shell hf/b3lyp, CPU, energy only, an approximation (HF <= 76 micro-Eh at the default grid on small molecules); slower than exact direct J/K in every measured case (4 cores; 24 cores up to C64H130/SVP, C32H66/TZVP) and than RI-JK except C64H130/SVP: [QM_COSX.md](docs/QM_COSX.md), [QM_EXCHANGE_BENCHMARK_2026-11.md](docs/QM_EXCHANGE_BENCHMARK_2026-11.md).
- **GPU** (`-gpu cuda|rocm|vulkan`; `-gpu auto` was removed Oct 26, 2026): runtime `dlopen` plugins, CPU-only runs need none. CUDA (run on H200, RTX 5090, RTX 5080, RTX A4500, GTX 1660) and ROCm (Radeon 890M gfx1150, RX 9060 XT gfx1200) for gfn1/gfn2/gfnff, Vulkan opt-in. Multi-GPU, tuning flags: [SQM_GPU.md](docs/SQM_GPU.md), [MULTI_GPU.md](docs/MULTI_GPU.md), [GPU_TUNING.md](docs/GPU_TUNING.md), [GPU_PLUGIN_STARTUP.md](docs/GPU_PLUGIN_STARTUP.md). GPU fallbacks are counted; `-gpu_strict true` exits at the first.
- **Intel GPUs** (Dec 2026, 🤖, ⚙️ two Arc Pro B70): `gfnff` with `-gpu sycl` (`-DUSE_SYCL=ON`), built from the CUDA kernels by `scripts/cuda2sycl.py`; two GPUs for one molecule with `-gfnff.gpu_split_devices 0,1`; FP32 EEQ matrix by default (`-gfnff.cuda_eeq_fp32 false` = FP64); no gfn1/gfn2/QM; one process per card; shared `.cu` changes not compiled with nvcc: [GFNFF_SYCL.md](docs/GFNFF_SYCL.md).
- **ROCm parity** (Nov 2026, 🤖 ⚙️ on one RX 9060 XT gfx1200, plugin ABI 29): periodic GFN-FF hybrid, device Ewald, virial, NPT; periodic gfn1/gfn2 with device integrals (G1b, S/H0 by shell pair) and resident GFN2 loop (R2-R4); spin polarisation, also with screened integrals (ROCm default `auto` since Nov 30, 2026). Not on ROCm: multi-device eigensolver (refused), A1r; GFN-FF EEQ/Coulomb/D4 split opt-in, never run on two GPUs. CUDA side of shared changes not compiled: [ROCM_PARITY_PLAN_2026-11.md](docs/ROCM_PARITY_PLAN_2026-11.md), [GPU_PARITY_CUDA_ROCM.md](docs/GPU_PARITY_CUDA_ROCM.md).
- **revgfnff on the GPU** (`-method revgfnff -gpu cuda`, CUDA only, Nov 2026, 🤖 ⚙️): host/device hybrid, device = CN, EEQ, Coulomb, dispersion, HB/XB, BATM; host = bonded terms, repulsion blend, E_over, rev HB terms; CPU = GPU within 1.1e-11 Eh (16 structures); C14/SOFT/CSR on the host since Nov 29 (section 10, the parity matrix of all switches); MD 1.6x at 1296 atoms (n = 3), slower below ~300 atoms; PARAM `rev_gpu_hybrid` (false = `-gpu` ignored): [REV_GFNFF_GPU.md](docs/REV_GFNFF_GPU.md).
- **revgfnff react on the GPU** (opt-in `-gfnff.rev_gpu_react`, Dec 2026, 🤖 ⚙️): slot topology on the hybrid, calls with a stage-1b transition in flight on the host CPU code, so it pays only when transitions are rare: [REV_GFNFF_REACT_GPU.md](docs/REV_GFNFF_REACT_GPU.md).
- **revgfnff preset** (`-gfnff.rev_preset`, operator decisions, 🤖 ⚙️): default `b2` (Dec 6, 2026) = `b1s` + `rev_well_strength_pi 0.555` + `rev_well_strength_ring4 0.074` + `rev_well_tail_match_skip_h` (Dec 12; `false` = old b2) (costs PArel +3.20, five rule-B sets); `b1s` (default Dec 1 - Dec 6) = the preset of `7160a2e3` + `rev_well_form strength` (ionic 8, min_ring 7) + K2 + P1-P3 + `rev_frag_soft_charge`; `b1s` and `b0` restore their state bit for bit; explicit flags win; `-export_run` replay overrides it (TODO.md): [REV_GFNFF_RULES_OVERVIEW.md](docs/REV_GFNFF_RULES_OVERVIEW.md).
- **revgfnff EEQ short-contact regularisation** (`-gfnff.eeq_phase2_reg`, Dec 2026, 🤖 ⚙️, opt-in, CPU; GPU = counted fallback): C2 floor on the Phase-2 pair curvature, same term in matrix and energy; MD end line `EEQ Phase-2 rejected solves`: [REV_GFNFF_EEQ_PHASE2_REG.md](docs/REV_GFNFF_EEQ_PHASE2_REG.md).
- **Native QM open shell on CUDA** (stage 6a, Nov 2026): UHF/UKS J/K (one two-density pass), V_xc and every gradient part on the device, SCF loop on the host (counted `qm_uhf_scf`); RTX 5090 only: [QM_GPU_ROADMAP.md 4.4](docs/QM_GPU_ROADMAP.md#44-open-shell-uhf-and-uks-on-the-device-nov-2026-stage-6a).
- **GFN-FF at large N** (Dec 2026, 🤖, ⚙️ one machine, n = 1-5): default path -24 to -28 % step time, -68 to -76 % memory at 7k-25k atoms; 100k atoms run on the CPU (29 s per step, 53 GB peak; the base crashes above 46340); CUDA MD to 38070 atoms (54990 with opt-in `cuda_eeq_fp32`); opt-ins `eeq_matrix_free`, `eeq_fp32`, `eeq_extrapolation`; H7b is class B; GMTKN55, S30L-CI, ROCm not re-run: [GFNFF_LARGE_SYSTEMS_2026-12.md](docs/GFNFF_LARGE_SYSTEMS_2026-12.md); `lgfnff`: [LGFNFF_DESIGN_2026-12-16.md](docs/LGFNFF_DESIGN_2026-12-16.md).
- **GFN-FF PME, NVE** (Dec 2026, 🤖, ⚙️ water boxes, one RTX 5090): `-gfnff.pme true`, `-gfnff.gpu_d4_fp32 true`; **for NVE equilibrate first and set `-gfnff.hb_update_force_every 1`**; GFN-FF has no `CURCUMA_*` variables any more, only `-gfnff.dev_*`: [GFNFF_PME.md](docs/GFNFF_PME.md).
- **Prebuilt binaries**: AVX2/AVX512 AppImages, GPU plugins as separate archives of the same level (manual runs only), Windows zip: [RELEASE_BINARIES.md](docs/RELEASE_BINARIES.md).
- **Performance table** per machine, backend and method: [PERFORMANCE_TABLE.md](docs/PERFORMANCE_TABLE.md), made by `scripts/perf_table.py`.
- **SCF** (native xTB): Broyden default; shared knobs in module `scf`; `-scf_guess h0|eeq|fragments`; NaN or unconverged SCF is an error (`-scf_allow_unconverged true`); `-scf_extrapolation aspc|gauss`; `-large_system_mode fragments|dc|sparse`; threads `-threads N`: [SCF_MODES.md](docs/SCF_MODES.md), [SQM_LARGE_SYSTEMS.md](docs/SQM_LARGE_SYSTEMS.md), [SQM_THREADING.md](docs/SQM_THREADING.md). Opt-in `-scf_precond frag` (CPU loop, resident CUDA/ROCm loops, GFN1 and GFN2; neutral closed shell): fragment Broyden seed with guard, fewer iterations (AI): [SCF_PRECOND.md](docs/SCF_PRECOND.md).
- **Spin polarisation** (`-xtb.spin_polarization true` with `-spin N > 0`, native gfn1/gfn2, Broyden only; 🤖, ⚙️): tblite model, alpha/beta Fock matrices, constants of tblite v0.8.0 (licence and literature reference open); O2 triplet below the singlet; energies vs tblite <= 2.8e-8 Eh, gradients <= 4e-8 Eh/Bohr; `-gpu cuda|rocm` on the host-driven device loop (GPU = CPU to 1e-13 Eh; ROCm Nov 24, 2026, one RX 9060 XT; ROCm screened storage on the pattern, three systems), Vulkan and large-system modes are errors: [SPIN_POLARISATION.md](docs/SPIN_POLARISATION.md).
- **Assemblies of separate molecules** (Dec 2026, 🤖, ⚙️ aaa-glucose complexes only): `-xtb.fragment_mode porth2` (fragment-wise SCF, local final step and gradient, H...N/O wall; approximation of gfn2) and methods `gfn1-pairs`/`gfn2-pairs` (many-body expansion cut after pairs, parallel; 29 mEh off on a dense hydrogen-bond cluster, closed shell, gas phase, CPU only): [docs/XTB_FRAGMENTS.md](docs/XTB_FRAGMENTS.md), [docs/XTB_PAIRS.md](docs/XTB_PAIRS.md).
- **Subtractive QM/MM** (Dec 2026, 🤖, ⚙️ one jl22-bgal droplet): `-method gfn2-in-gfnff -xtb.hybrid_qm_atoms 1-173` = GFN-FF(all) + GFN2(region) - GFN-FF(region), mechanical embedding, exact gradient; GFN-FF binds the solute to 20 CHCl3 29 % more than GFN2: [docs/HYBRID_QM_FF.md](docs/HYBRID_QM_FF.md).
- **Solvation**: TBLite (CPCM/GB/ALPB), Ulysses GBSA, native gfn1/gfn2 ALPB+GBSA (≤1e-8 Eh vs tblite), native GFN-FF ALPB (≤1e-8 Eh vs xtb 6.7.1); native gfn1/gfn2 ddCOSMO `-xtb.solvent_model cosmo` (🤖, ⚙️; ≤3e-8 Eh vs xtb 6.7.1 --cosmo, 20 cases) and tblite's CPCM `-solvent_model cpcm` on the same solver (🤖, ⚙️; ≤8e-10 Eh vs tblite 0.4.0 --cpcm, 24 cases); CPCM-X `-solvent_model cpcmx`, `-sp` only (🤖, ⚙️; ≤5e-8 Eh vs xtb 6.7.1 --cpcmx, 56 cases; solvent database read at run time, `-xtb.cpcmx_db`): [SOLVATION.md](docs/SOLVATION.md), [SQM_SOLVATION_WP.md](docs/SQM_SOLVATION_WP.md).
- **Optimisation**: LBFGS and others, constraints; default `auto` optimiser can abort on a high-symmetry system whose only active mode is totally symmetric (use `-opt.optimizer lbfgs`).
- **Held atoms and bond lengths** (Dec 2026, 🤖, ⚙️ butane only): `-hold_atoms` (MD: infinite mass, exact; Opt: gradient zeroed) and `-hold_bonds` (MD: RATTLE, exact; Opt: stiff spring `hold_bond_force`, ANCOpt only up to k = 10) for `-md` and `-opt`: [docs/HOLD_ATOMS_BONDS.md](docs/HOLD_ATOMS_BONDS.md).
- **ConfSearch details** (dual-method, restart, seeding, reporting, ConfGen, release pass, `-seed_vary`, MTD screen): `docs/CONFSEARCH_*.md`, notes in [CONFSEARCH_DEVELOPMENT_NOTES.md](docs/CONFSEARCH_DEVELOPMENT_NOTES.md), measured levers and the Oct 2026 review in [CONFSEARCH_POTENTIAL_REVIEW.md](docs/CONFSEARCH_POTENTIAL_REVIEW.md). Long-form bullets: [CAPABILITY_NOTES_2026.md](docs/CAPABILITY_NOTES_2026.md).
- **ConfSearch / ConfScan / RMSD**: ConfScan filter protocol for structures with topological symmetry (energy, rotational constants, Vietoris-Rips barcodes, permutation reuse): preprint [ChemRxiv 10.26434/chemrxiv.15009180/v1](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15009180/v1); dual-method (`-md_method`, `-opt_method`), restartable (`-restart`), MTD screen: [CONFSEARCH_DUAL_METHOD.md](docs/CONFSEARCH_DUAL_METHOD.md), [CONFSEARCH_RESTART.md](docs/CONFSEARCH_RESTART.md), [CONFSEARCH_MTD_SCREEN.md](docs/CONFSEARCH_MTD_SCREEN.md).
- **MD**: SimpleMD, temperature ramps/regions ([TEMPERATURE_RAMP.md](docs/TEMPERATURE_RAMP.md)), step-rejecting integrator `-adaptive_step` (off by default), PLUMED `-mtd`, isotropic NPT barostat for the periodic CPU GFN-FF `-barostat berendsen|crescale` ([NPT.md](docs/NPT.md); skewed GFN-FF cells on CPU and CUDA since Dec 23, 2026, 🤖 ⚙️, [GFNFF_TRICLINIC.md](docs/GFNFF_TRICLINIC.md)). **MD times recorded before `ef462fcf` (Sep 2026) must be multiplied by 1.9516.** Large-system MD: [MD_LARGE_SYSTEMS.md](docs/MD_LARGE_SYSTEMS.md).
- **PLUMED**: biased runs before Oct 30, 2026 are invalid (bias sign reversed, kB instead of kB*T), see [PLUMED_HELP.md](docs/PLUMED_HELP.md).
- **NEB-MD** (`-nebmd`, Oct 2026, AI-generated, machine-tested, validated on ethane/GFN-FF only): CI-NEB, string stage, constrained path-CV mean force, basin barrier + TST rate, `-nebmd.pipeline` - [docs/NEB_MD.md](docs/NEB_MD.md)
- **MD output** (AI-generated, machine-tested; human production testing pending): per-step status file `<basename>.md.csv` ([MD_CSV_OUTPUT.md](docs/MD_CSV_OUTPUT.md)); PLUMED `FILE=` paths routed into `Basename.plumed_files/` ([PLUMED_HELP.md](docs/PLUMED_HELP.md)), `-no_plumed_redirect` disables.
- **Counter-ions**: `-ionize` replaces solvent molecules by monovalent ions to a target charge (🤖, ⚙️ constructed water box only): [IONIZE.md](docs/IONIZE.md).
- **Trajectory properties**: `-trajprops` streams a long trajectory frame by frame (R_g, hydrogen bonds, g(r), SASA, each with block error; 🤖, ⚙️; literature references unchecked, see TODO.md): [TRAJPROPS.md](docs/TRAJPROPS.md).
- **GFN-FF hydrogen-bond energies per triple**: `GFNFF::setRecordHBondEnergies` / `hydrogenBondEnergies()`, CPU workspace (🤖, ⚙️), CUDA device workspace (🤖, ⚙️ one RTX 5080, Nov 18, 2026) and ROCm device workspace (🤖, compiled, never run on a GPU): [HBOND_ENERGIES.md](docs/HBOND_ENERGIES.md); opt-in log during MD `-hb_log_frequency`.
- **Other**: `-interaction` (E(AB)-E(A)-E(B), S30L modes), NEB, trajectory analysis (parallel, TrajectoryWriter), scattering, Hessian, persistent diagram, orbitals.
- **Built-in basis sets** (native QM): every def2 orbital and fitting set and def2-ECP (all BSE elements), MINIX H-Ne; the engine runs H-Rn with s-g shells (f/g Nov 1 2026, [stage 3](docs/NATIVE_QM_IMPLEMENTATION.md#stage-3-f-and-g-shells-nov-1-2026); CUDA f/g kernels: [stage 6b](docs/QM_GPU_ROADMAP.md#45-f-and-g-shells-on-the-device-nov-2026-stage-6b)) and def2-ECP for Rb-Rn ([stage 4](docs/NATIVE_QM_IMPLEMENTATION.md#stage-4-elements-beyond-ne-and-def2-ecp-nov-1-2026)); a file in the search path wins; data and license: [THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md).
- **ECP on CUDA** (Nov 2026, `-qm.gpu_ecp`): def2-ECP matrix and gradient on the device, radial order still decided by the host test (🤖, ⚙️ RTX 5090): [QM_GPU_ROADMAP 4.6](docs/QM_GPU_ROADMAP.md#46-ecp-matrix-and-ecp-gradient-on-the-device-nov-2026).
- **Output**: default BMT directory (Basename.Method.Timestamp), `-bak` copies files back, `-no_bmt` writes to CWD (see `src/tools/CLAUDE.md`).
- **Core**: MNDO integrals ([MNDO_INTEGRALS.md](docs/MNDO_INTEGRALS.md)); one force-field engine `FFWorkspace` (legacy `ForceField`/`ForceFieldThread` GFN-FF path removed Sep 2026, [CLEANUP_2026_09.md](docs/CLEANUP_2026_09.md)).

Older (2025) work: `AIChangelog.md` and git history.

## Architecture

### Core Components

#### Energy Calculator (`src/core/energycalculator.h/cpp`)
**COMPLETELY REFACTORED (January 2025)** - New unified polymorphic architecture:

##### **New Architecture**
- **Polymorphic Design**: Single `ComputationalMethod` interface for all QM/MM methods
- **MethodFactory**: Priority-based method resolution with hierarchical fallbacks
- **Unified Interface**: `calculateEnergy()`, `getGradient()`, consistent API across all methods
- **Method Priority System**: `gfn2`/`gfn1` → Native xTB (AP3); `ipea1` → TBLite; `ugfn2` → Ulysses
- **Thread-Safe**: Full multi-threading support maintained
- **Universal Verbosity**: Consistent output control across all computational methods

##### **Method Resolution (New)**
```cpp
// MethodFactory system (replaces old SwitchMethod)
std::unique_ptr<ComputationalMethod> method = 
    MethodFactory::create("gfn2", config);
double energy = method->calculateEnergy();
```

##### **Supported Method Hierarchies** (AP3, April 2026)
- **gfn1/gfn2**: Native curcuma xTB (canonical); `ipea1`/`ugfn2` for other providers
- **xtb-gfn1/xtb-gfn2**: External GFN — TBLite (USE_TBLITE) → XTB binary (USE_XTB), like `xtb-gfnff`
- **tblite-gfn1/tblite-gfn2**: TBLite explicitly (forces that backend)
- **eht**: Native only (always available, no dependencies)
- **pm3**: Native only (30 elements, `getPM3Params()` in `nddo_params.cpp`; no dependencies)
- **uff/qmdff**: ForceField wrapper with parameter generation
- **gfnff**: Native C++ GFN-FF (always available; 🤖 AI-implemented, ⚙️ machine-tested, see the method table)
- **xtb-gfnff**: Fortran/XTB GFN-FF — ExternalGFNFF (USE_GFNFF) → XTB (USE_XTB)

#### Force Field System (`src/core/energy_calculators/ff_methods/forcefield.h/cpp`)
Modern force field engine with:
- **Threading** via the single `FFWorkspace` engine (the legacy `ForceFieldThread` engine was removed Sep 2026)
- **Universal parameter caching** - automatic save/load as JSON
- **Method-aware loading** - validates parameter compatibility
- **Multi-threading safety** - controllable caching for concurrent calculations

#### QM Interface (`src/core/energy_calculators/qm_methods/interface/abstract_interface.h`)
Unified interface for all quantum mechanical methods:
```cpp
class QMInterface {  // abstract_interface.h; only Calculation() is pure
    virtual bool InitialiseMolecule(...);          // several overloads
    virtual double Calculation(bool gradient = false) = 0;
    virtual Vector Charges() const;                // default: empty
    virtual Vector BondOrders() const;             // default: empty
    virtual bool hasGradient() const;              // default: false
};
```

### File Organization

```
curcuma/
├── src/
│   ├── capabilities/          # High-level molecular modeling tasks
│   │   ├── confscan.cpp      # Conformational scanning
│   │   ├── confsearch.cpp    # Conformational searching  
│   │   ├── optimizer_driver.cpp # Geometry optimization (OptimizerDriver)
│   │   ├── simplemd.cpp      # Molecular dynamics
│   │   └── rmsd.cpp          # Structure analysis
│   ├── core/                 # Core computational engines
│   │   ├── energycalculator.cpp      # NEW: Unified polymorphic dispatcher
│   │   ├── molecule.cpp              # Molecular data structures
│   │   ├── curcuma_logger.cpp        # Universal logging system
│   │   ├── energy_calculators/       # NEW: All computational methods organized here
│   │   │   ├── computational_method.h     # Base interface for all methods
│   │   │   ├── method_factory.cpp         # Priority-based method creation
│   │   │   ├── qm_methods/                # QM method implementations & wrappers
│   │   │   │   ├── eht.cpp                # Extended Hückel Theory + verbosity
│   │   │   │   ├── xtbinterface.cpp       # XTB interface + verbosity
│   │   │   │   ├── tbliteinterface.cpp    # TBLite interface + verbosity
│   │   │   │   ├── ulyssesinterface.cpp   # Ulysses interface + verbosity
│   │   │   │   ├── gfnff_method.cpp         # ComputationalMethod wrapper
│   │   │   │   ├── orcainterface.cpp      # ORCA interface
│   │   │   │   ├── dftd3interface.cpp     # DFT-D3 dispersion corrections
│   │   │   │   ├── dftd4interface.cpp     # DFT-D4 dispersion corrections
│   │   │   │   ├── *_method.cpp           # Polymorphic method wrappers
│   │   │   │   └── interface/             # Abstract interfaces
│   │   │   └── ff_methods/                # Force field implementations
│   │   │       ├── forcefield.cpp         # Force field engine + verbosity  
│   │   │       ├── forcefieldgenerator.cpp # Parameter generation + verbosity
│   │   │       ├── ff_workspace*.cpp      # Partitioned energy/gradient engine (all FF methods)
│   │   │       ├── gfnff_method.cpp      # Native GFN-FF implementation
│   │   │       ├── gfnff.h               # GFN-FF class interface
│   │   │       ├── gfnff_inversions.cpp   # GFN-FF inversion terms
│   │   │       ├── gfnff_torsions.cpp     # GFN-FF torsion terms
│   │   │       ├── qmdff.cpp              # QMDFF implementation
│   │   │       ├── eigen_uff.cpp          # UFF implementation
│   │   │       └── *_par.h                # Parameter databases
│   ├── tools/                # Utilities and file I/O
│   │   ├── formats.h         # File format handling (XYZ, MOL2, SDF)
│   │   └── geometry.h        # Geometric calculations
│   └── helpers/              # Development and testing tools
├── test_cases/               # Validation and benchmark molecules
├── external/                 # Third-party dependencies
└── CMakeLists.txt           # Build configuration
```

## Past Developments

Moved to [docs/CAPABILITY_NOTES_2026.md](docs/CAPABILITY_NOTES_2026.md) (GFN-FF/GFN1/GFN2 cleanup Sep 2026, `-interaction`, GFN-FF ring torsions, GPU HB freeze) and `AIChangelog.md`.

## Build and Test Commands

**ALWAYS build and test in the `release/` directory.** This is the canonical build for regression comparisons. The `build/` directory is for development experiments only.

```bash
# Build — always use release/
cd release
make -j4

# Run all tests
ctest --output-on-failure

# Run specific test categories
ctest -R "cli_rmsd_" --output-on-failure      # RMSD CLI tests (6/6 passing)
ctest -R "cli_confscan_" --output-on-failure  # ConfScan CLI tests (7/7 passing)
ctest -R "cli_simplemd_" --output-on-failure  # SimpleMD CLI tests (7/7 passing)
ctest -R "cli_curcumaopt_" --output-on-failure # Opt CLI tests (6/6 passing)

# Run individual CLI test with verbose output
ctest -R "cli_rmsd_01" --verbose

# Legacy: Manual curcuma execution
./curcuma -sp input.xyz -method uff           # UFF single point
./curcuma -rmsd ref.xyz target.xyz            # RMSD calculation
./curcuma -opt input.xyz -method gfn2         # GFN2 optimization
```

**Test count**: `ctest -N` in `release/` lists 333 tests (Oct 1, 2026); run `ctest` for the current result. The per-category counts above are historical.

**Generated structure tests** (`ctest -L structinv -j8`, 228 tests with CUDA since Nov 2026, 100 of them from the 13 QM stage-4 structures; 73 s was measured for the earlier 128): translation/rotation/permutation invariance, forces, finite-difference gradient, repeat, threads, CPU against CUDA, generated from `test_cases/structures` and `struct_test_policy.json`; a loosened limit needs a `known_deviations` entry with the reason: [docs/STRUCTURE_TESTS.md](docs/STRUCTURE_TESTS.md).

## Project Management

- **Knowledge store (Obsidian vault)**: `~/Nextcloud/Obsidan/Wissen/`, German, operator-owned. Read its `00 Regeln.md` before writing anything into it.
  - `Projekte/curcuma *.md`: project status; `Labor/curcuma *.md`: lab journal for computational campaigns (append-only, mandatory fields incl. commit, dirty state, diff); `Offene Fragen/`: scientific questions without an owner; `Wissen/curcuma.md` and related notes: reusable method knowledge.
  - Code, changelog and bug history stay in this repository; method knowledge, campaign records and project status go to the vault. Cross-project agent rules: `~/.claude/CLAUDE.md`.
- **Prioritized TODO list**: [TODO.md](TODO.md). **Module docs**: each `src/` subdirectory has a CLAUDE.md.
- **Status and validation**: [docs/GFNFF_STATUS.md](docs/GFNFF_STATUS.md), [docs/SQM_VALIDATION.md](docs/SQM_VALIDATION.md), [docs/GMTKN55_VALIDATION.md](docs/GMTKN55_VALIDATION.md), [docs/MOR41_VALIDATION.md](docs/MOR41_VALIDATION.md), [docs/S30L_GFNNF_VALIDATION.md](docs/S30L_GFNNF_VALIDATION.md), [docs/GRADIENT_VALIDATION.md](docs/GRADIENT_VALIDATION.md); technical debt: [docs/TECHNICAL_DEBT.md](docs/TECHNICAL_DEBT.md).
- **Periodic cells**: native GFN1/GFN2 [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md), GFN-FF [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md), NPT [docs/NPT.md](docs/NPT.md), GPU gaps [docs/GPU_PERIODIC_GAPS.md](docs/GPU_PERIODIC_GAPS.md).
- **rev-gfnff backlog**: places where GFN-FF could be better than the reference, each checked against an external reference (r2SCAN-3c, GFN2, DLPNO, experiment): [docs/REV_GFNFF_TODO.md](docs/REV_GFNFF_TODO.md). Port fidelity stays the default.
- **rev-gfnff roadmap** (reactive + improved GFN-FF, `revgfnff`-only, Sep 2026): operator-approved plan — [docs/REV_GFNFF_ROADMAP.md](docs/REV_GFNFF_ROADMAP.md); stage 1 (continuous bond order, topology-corner blending) — [docs/REV_GFNFF_STAGE1.md](docs/REV_GFNFF_STAGE1.md); stage 2 (split charges, SQE/X2- delocalisation) — [docs/REV_GFNFF_STAGE2.md](docs/REV_GFNFF_STAGE2.md); stage 3a (bond term under topology change, pair-validity gate) — [docs/REV_GFNFF_STAGE3A.md](docs/REV_GFNFF_STAGE3A.md); data basis (GMTKN55 reaction scoring, barrier decomposition) — [docs/REV_GFNFF_DATA_BASIS.md](docs/REV_GFNFF_DATA_BASIS.md).
- **Regression check before/after a change**: `scripts/refset_regression.py` runs MOR41/GMTKN55 through two curcuma binaries (reference built from a worktree) and reports which energies moved; `scripts/scan_convergence.py` separates real changes from non-converged SCF. See [docs/REGRESSION_CHECK.md](docs/REGRESSION_CHECK.md).
- **Benchmark sets**: `scripts/fetch_testset.py` fetches MOR41 and GMTKN55 on demand (S30L is manual/paywalled); `scripts/gmtkn55_compare.py` caches energies in `_run/energies.json` and reuses them unless `--recompute` is passed (see Validation Traps); `scripts/testset_perf.py` benchmarks wall-clock. See [docs/TESTSET_RETRIEVAL.md](docs/TESTSET_RETRIEVAL.md), [docs/GMTKN55_VALIDATION.md](docs/GMTKN55_VALIDATION.md).
- **EEQ solver**: `-gfnff.solve_method auto|cholesky|ppcg|pcg|lu|ldlt|sytrf|batched` (flat `-solve_method`; old `-eeq_solver.<name>` works and wins), same names on CPU and `-gpu cuda`, `sytrf` = Fortran-reference solve, `auto` switches to ppcg at 500 atoms (`eeq_ppcg_min_atoms`; local-inverse preconditioner by default, `diag` restores Jacobi), unknown name = error, verbosity 1 names the path: [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md). Benchmark: `scripts/eeq_solver_benchmark.py <library id> --curcuma BIN [--xtb xtb]`, [docs/EEQ_SOLVER_BENCHMARK.md](docs/EEQ_SOLVER_BENCHMARK.md).
- **Before merging a branch with compute or performance changes**: skill `/pre-merge-check` (user-level, source in the vault `_artefacts/skills/pre-merge-check/`, project profile profil-curcuma in the same vault folder): parity matrix across backends (CPU, CUDA, ROCm, Vulkan), dead code, merge risks, acceptance (bitwise md5 incl. MD diagnostics, GPU against its own scatter, full `make` + `ctest -j1`). Method note: vault `Wissen/Merge-Prüfung vor dem Merge - Parität und Altlasten.md`.
- **S30L-CI** (manually supplied, not in `fetch_testset.py`): 30 host-guest complexes with explicit counterions, `test_cases/s30lci_test_set/` (per-structure dirs gitignored, `reference_s30lci`/`README` tracked), run via `scripts/s30lci_gfnff_compare.py`.

## Workflow States
- **ADD**: Features to be added
- **WIP**: Currently being worked on
- **ADDED**: Basically implemented
- **TESTED**: Works (by operator feedback)
- **APPROVED**: Move to changelog, remove from CLAUDE.md

## Where Things Go

One home per kind of information; copies drift apart. `scripts/check_docs.py` enforces the mechanical parts: run it
before committing, or enable the hook with `git config core.hooksPath scripts/git-hooks`.

| Kind | Home |
|---|---|
| Rules, invariants, traps, layout of a directory | the `CLAUDE.md` of that directory (root 500 lines, others 120, no line over 600 characters) |
| Open code tasks and defects | `TODO.md`, open items only, at most 3 lines each |
| Bug report, measurement, campaign | one dated document in `docs/` plus one index line in `AIChangelog.md` |
| Method status and validation | `docs/<METHOD>_STATUS.md` or `docs/*_VALIDATION.md` |
| Test structures (geometry, charge, spin, provenance) | `test_cases/structures/` (manifest, naming and provenance rules in its README); no structure file anywhere else |
| Scientific questions without an owner, project status | the vault (`Offene Fragen/`, `Projekte/`); `TODO.md` links to the note by name, no copy |
| History | git log and the `AIChangelog.md` index |

- No dated status sections, "Completed" lists or fix narratives in a CLAUDE.md. No new markdown file in the repository root (README, CLAUDE, TODO, AIChangelog only) and no completion or summary reports; the changelog line is the record.
- A statement about the code ("X exists", "default is Y") is checked against the code when it is written; a path in backticks must exist. What was not checked says so.
- Closing a task is one change: remove its TODO entry, add the changelog line, close or strike the linked vault note.
- Dead code: code without a caller is deleted in the same change that removes its last caller (git is the archive); no `.backup`/`.orig` files. Code that stays off on purpose carries the comment `INACTIVE (date): reason, switch` and a TODO entry. Known candidates: `TODO.md`, section "Löschkandidaten".
- Open questions: code-bound ones in `TODO.md`, section "Entscheidungen und Fragen"; scientific ones in the vault. Each side holds links, not copies.

## Git Best Practices
- **Only commit source files**: Use `git add <file>` for specific files, never `git add -A` without review
- **Review before committing**: Always check `git diff` and `git status` to avoid accidental commits
- **Build before commit**: Ensure `make -j4` succeeds and no compiler warnings/errors exist
- **Commit message format**: Start with action verb (Fix, Add, Improve, Refactor), follow with brief description
- **Include Co-Author info**: All commits include Claude contribution notes with proper attribution. The `Co-Authored-By` trailer names the model that did the work (an Opus agent that implements signs as Opus; an agent that only merges does not take the credit). A wrong model in an unpushed or pushed commit is not worth a rewrite.
- **Test artifacts stay local**: Build outputs and temporary test files are ignored by .gitignore
- **Branch names**: `feature/<topic>` for new capabilities, `fix/<topic>` for bug fixes; `<topic>` is 2-4 lowercase ASCII words in kebab-case naming the subject, no dates or issue numbers (e.g. `feature/gfnff-solvation`, `fix/bmt-dir-collision`)
- **Why the scheme matters**: `.github/workflows/ccpp.yml` builds `feature/**` and `fix/**` automatically and publishes each as its own `ci-<branch>` prerelease — a branch outside the scheme has to be added to the workflow by hand

- **`devel/methods` is the integration branch for method work (gfn1/gfn2/gfnff, CUDA/ROCm)**: finished `feature/*` and `fix/*` branches go there first, never straight to `master`. The operator syncs and tests it on the different machines (CUDA, ROCm); only then does `devel/methods` merge into `master`. Not covered by the CI branch list (`ccpp.yml` has no `devel/**`); AI sessions neither push nor merge it into `master` unasked.

## Standards

### Universal Logging System (`src/core/curcuma_logger.h/.cpp`)
#### **Verbosity Levels**
- **Level 0**: **Silent Mode** - Zero output (critical for optimization/MD)
- **Level 1**: **Minimal Results** - Final energies, convergence status
- **Level 2**: **Scientific Analysis** - HOMO/LUMO, energy decomposition, molecular properties  
- **Level 3**: **Complete Debug** - Full orbital listings, timing, algorithm details

#### **Color Scheme & Functions**
- `CurcumaLogger::error()` - Always visible (red)
- `CurcumaLogger::warn()` - Level ≥1 (orange)
- `CurcumaLogger::success()` - Level ≥1 (green)
- `CurcumaLogger::result()` - Level ≥1 (white, neutral reporting of scientific results)
- `CurcumaLogger::info()` - Level ≥2 (default)
- `CurcumaLogger::param()` - Level ≥2 (blue, structured output)
- `CurcumaLogger::energy_abs()` - Energy output with units
- `CurcumaLogger::citation()` - registers a reference, printed at program end at any level (see docs/LOGGING_SYSTEM.md)

#### **Implementation Status**
- **QM Methods**: EHT, XTB, TBLite, Ulysses ✅
- **Force Fields**: ForceField, ForceFieldGenerator ✅  
- **Native Libraries**: XTB/TBLite verbosity synchronized ✅
- **Thread Safety**: Zero overhead at Level 0 ✅

### Unit System (`src/core/units.h`)
- **Centralized**: All constants in `CurcumaUnit` namespace with CODATA-2018 values
- **Internal**: Atomic units (Hartree, Bohr, atomic time) 
- **Output**: Auto-select user-friendly units (kJ/mol, Å, fs)
- **Educational**: Clear naming and comprehensive documentation
- **Migration**: Replace scattered constants with centralized functions

### JSON Controller System (`src/core/cli_parser.cpp`, CLI2Json; golden test `cli_parser_golden`)
- **Consistent Parameter Passing**: All methods use `controller["methodname"]` subdocuments
- **Examples**: `ConfigManager("hessian", controller)` (`hessian.cpp`), `ConfigManager("docking", controller)` (`docking.cpp`)
- **CLI Arguments**: Automatically split into controller subdocuments via `CLI2Json()`
- **Structure**: `controller[keyword][parameter]` - e.g. `controller["opt"]["verbosity"]`, `controller["hessian"]["finite_diff_step"]`
- **Global Parameters**: `verbosity`, `threads`, `method`, `gpu` are additionally duplicated at top-level
- **Flat-flag auto-routing (2026)**: Any registered PARAM is reachable by its flat name (`-cn_cutoff_bohr 5.5` routes to `controller["gfnff"]["cn_cutoff_bohr"]` because the registry records ownership). Same-name in the active command's module wins; several owners and none matching the command: routed to the module of the selected `-method` if it owns the name (`MethodFactory::parameterScopeForMethod`, test `cli_sqm_15`), else warn and stay. Dotted form `-<module>.<param>` always works for disambiguation. Unregistered/legacy flags stay in the command module (unchanged).
- **Sub-scopes must be forwarded explicitly (MANDATORY, Jul 2026)**: a capability that builds a narrower config for its `EnergyCalculator` must forward the method sub-scopes (`EnergyCalculator::isMethodScope()`, list in `MethodFactory::methodParameterScopes()`) and write settings the sub-method reads into the module sub-document, not only flat keys. Otherwise `-gfnff.*`/`-deltaml.*` work from `-sp` and vanish from `-md`, and `-activelearn` samples on the default `uff`. The CLI auto-routing does not exist for code.
- **JSON round-trip (2026)**: `-export_run file.json` writes the resolved controller plus `_command`, `_input`, and full registry defaults for every touched module. `-import_config file.json` performs a recursive deep merge (CLI wins at every depth). Invoking `curcuma -import_config run.json` reads `_command`/`_input` from the JSON, so the file alone is enough to replay a run. See [docs/CLI_ROUND_TRIP.md](docs/CLI_ROUND_TRIP.md).

## Validation Method and Traps

Learned during the Jul - Sep 2026 GFN-FF / xTB validation (evidence per item in
[docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md)). Reference sets and runners: `scripts/refset_regression.py`,
`scripts/gmtkn55_compare.py`, `scripts/mor41_validation.py`, `scripts/s30lci_gfnff_compare.py`, `scripts/gradient_compare.py`.

- **Arbitrate with a third opinion.** For GFN-FF run pprcht/gfnff (`external/gfnff`, `cmake -Dbuild_exe=ON`): curcuma != pprcht == xtb is a curcuma bug; curcuma == pprcht != xtb is a reference split (#13, #21). tblite, not xtb, is the reference for gfn1/gfn2 (#27, #30).
- **Term diff before theory.** Compare bond/angle/torsion/Coulomb/dispersion/HB/XB separately (`-verbosity 2`); a constant error per structural motif, doubling with the motif, is one wrong parameter (#12, #16).
- **Characterise a set by every structure, never a sample** (#23, #24).
- **Caches fake results.** `gmtkn55_compare.py` reuses `_run/energies.json` (drop the keys or `--recompute`); GFN-FF writes `<basename>.topo.json` next to the input, so delete it before re-measuring and use a fresh directory per structure when file names repeat (#11, #28). Cache keys must carry every input the content depends on (#21c).
- **Check that the build happened.** Test `make`'s exit status, not a grep for "error"; a changed default argument in a header may not trigger a rebuild (#15, #30).
- **Hardcoded fallbacks are the defaults** for `GFNFF::GFNFF(const json&)`: changing a PARAM default in `gfnff.h` alone has no runtime effect (#31). Test `gfnff_param_fallbacks` fails when a literal fallback and its PARAM default differ.
- **Element-indexed tables: check the length first.** Three 15-entry-short tables were undefined behaviour for Z >= 72 (#22).
- **No numerical path may depend on the print level** (#38) or on atom order (#34); per-structure benchmarks cannot see reused-calculator bugs (#32).
- **Bit-identical results only for the same build configuration incl. the FMA option**: default build lets GCC contract to FMA, `-DCURCUMA_FP_CONTRACT_OFF=ON` does not; bitwise references (MD hashes, `md_seed_reference`, SP JSONs) hold per configuration ([docs/FP_CONTRACTION.md](docs/FP_CONTRACTION.md)).
- **Gradients**: validate against a central finite difference of curcuma's own energy with Angstrom displacements (`gradient_unit_contract`); the `getGradient()` contract is Eh/Angstrom (#28). A converged SCF criterion must cover everything the mixer mixes (#29).
- **Deliberate deviations from a reference** are opt-in/out switches, listed with defaults in the archive's switch table (`-xtb.sto6g_legacy_4sp`, `-xtb.d4_atm_cutoff`, `-gfnff.storsion_reference_loop_bug`, `-gfnff.frag_charge_model reference`, ...).
- **Deviation from the port source pprcht by default**: inversion neighbour sort = xtb since Nov 24, 2026 (pprcht `ssort` translation bug, #34 d); compare against pprcht with `-gfnff.inversion_sort_xtb false`.

## Open Items

Complete table with sources: [docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md#open-items). New bug reports go to the archive
and `AIChangelog.md`, not into this file; only open items and traps stay here.

- GFN-FF energy depends on atom numbering in pprcht and curcuma (911/2557 GMTKN55+MOR41 structures; REV_GFNFF_TODO #12) (#34); inversion part fixed by default since Nov 24, 2026, dgam and charged multi-fragment parts open
- ROCm: wave32 assumption (F-17) (#37); with a cell and `-gfnff.gpu_periodic true` a refused combination is an error, not a counted CPU fallback (`MethodFactory::periodicCellNeedsCpu` has no backend check, open decision)
- Bit-identical results only at a fixed CPU thread count; the CUDA GFN1/GFN2 SCF and GFN-FF charge/force path are bitwise reproducible since Oct 17, 2026, the ROCm ones (gfx1200 only, `-gfnff.rocm_fixed_point`, `-xtb.rocm_fixed_point`) since Oct 25, 2026, except while a second process uses rocSOLVER on the same GPU (wrong `potrf`/`sygvd` results, [ROCM_PARITY_N.md](docs/ROCM_PARITY_N.md)) (the multi-GPU EEQ split equals the single-GPU result only to 1e-12, independent of the GPU count; [GPU_REPRODUCIBILITY.md](docs/GPU_REPRODUCIBILITY.md), #36)
- `shouldUpdateHBXB()` RMSD trigger off by `sqrt(natoms)` (ported from the reference, left); D4 ATM C6 frozen at setup (#33)
- gfn1/gfn2 gradients vs xtb at exactly coincident coordinates (#28)
- Charge placement (#31) untested for periodic systems, GPU runtime, many fragments; `-DUSE_PORTABLE_MATH` unconfirmed on Windows (#7)
- `-hold_polar_h` (#44): restraint unit bug fixed Oct 2026 (earlier `-hold_polar_h` results carry it); in the ConfSearch RELAX step k = 5 converges (1/41 unsuccessful, n = 2 seeds), a plain `-opt` probe was slower (4/12); whether a weaker k still prevents proton transfer is untested (no tautomers arise at 600 K even without restraints); ANCOPT still scales the gradient by 1.889
- Verbosity cannot be scoped across `CxxThreadPool` workers (#3); ConfSearch wide-hill MTD blow-up ([CONFSEARCH_ROADMAP.md](docs/CONFSEARCH_ROADMAP.md))
- The per-thread verbosity shadow fix (#44) was only measured for MD; other capabilities that build silent helper objects may still be muted
- GPU gaps for periodic simulations with pressure (ROCm: periodic GFN1 resident loop runs in 3 cells and R4 device-only multipole matrices are reached by the code conditions, not confirmed by a log line (Dec 5, 2026, n = 1 per cell, docs/ROCM_P12_2026-12-05.md), A1r not ported, L1 measured on one water box only): [docs/GPU_PERIODIC_GAPS.md](docs/GPU_PERIODIC_GAPS.md)
- GFN-FF is a force field: 60-70 kcal/mol from DLPNO on MOR41 reactions (#6); accuracy work in [docs/REV_GFNFF_TODO.md](docs/REV_GFNFF_TODO.md)
