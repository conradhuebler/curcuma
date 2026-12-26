# Native ab-initio QM: status of the intermediate state (2026-12-05)

**Work in progress.** Code, tests and documentation of the native ab-initio methods are AI-generated (Claude) under the
direction of the project owner. They are machine-tested only. Nothing here is TESTED or APPROVED; no human production
testing has been done. Check results against an external program before using them in research.

## Covered by this note

`hf`, `hf-3c`, `lda`, `pbe`, `b3lyp`, `tpss`, `scan`, MP2 / RI-MP2 / LMP2, CCSD, the double hybrids, UHF/UKS, the
periodic Gamma-point path and the CUDA offload of these. What was compared with ORCA or PySCF, on which molecules and
to which tolerance, is documented per feature: [NATIVE_QM_IMPLEMENTATION.md](NATIVE_QM_IMPLEMENTATION.md),
[QM_GPU_ROADMAP.md](QM_GPU_ROADMAP.md), [QM_PERIODIC_2026-11.md](QM_PERIODIC_2026-11.md),
[QM_RI_GPU_2026-11.md](QM_RI_GPU_2026-11.md), [DFT_ROADMAP/](DFT_ROADMAP).

## Limits of that testing

- Agreement with a reference holds for the molecules and settings listed there, mostly small closed-shell systems.
- The comparisons were run by the AI on the owner's machine; they have not been repeated independently.
- CUDA paths were run on single cards (mostly one RTX 5090); the ROCm and Vulkan builds do not offload these methods.
- Open shell is not available for meta-GGA, double hybrids and the correlated methods; periodic only Gamma point,
  orthorhombic cell.
- Timings are mostly single runs on one machine.
- BLAS: the CUDA builds used here are configured with MKL (`-DBLA_VENDOR=Intel10_64lp_seq`). A build against OpenBLAS was
  seen to hang during this work; the cause was not investigated.

## References and data

- A run prints the references of the methods and basis sets it used (`src/core/citation_database.cpp`).
- 2026-12-05: author, year, volume and first page of the DOI entries were compared with Crossref; two non-existent
  software DOIs (TBLite, dftd4) were removed. This does not check that each cited work is the right one for the method.
  Entries without a DOI (`ulysses`, `sdftd3`, `sanderson`, `lebedev`, `gfnff_ext`, `lbfgspp`, `allen_tildesley`) were
  not checked.
- Built-in basis sets and ECPs come from the Basis Set Exchange: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). The
  terms of the underlying Turbomole data are not verified.

## Open before this counts as more than an intermediate state

- External validation by a human (larger test sets, other machines).
- License: `LICENSE` (GPL-3.0, text from gnu.org) is in the repository since 0.1.0; the source headers name GPL-3-or-later.
