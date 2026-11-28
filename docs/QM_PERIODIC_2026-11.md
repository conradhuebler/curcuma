# Periodic native ab-initio QM (Gamma point, orthorhombic cell), Nov 2026

Branch `feature/qm-periodic`, base `devel/methods` 2b93eb36. All work here is 🤖 AI-generated; a stage is ⚙️
machine-tested only where its section says so. No human production testing anywhere in this document.

Goal: the native `QMEngine` (`-method hf|lda|pbe|b3lyp ...`, def2 bases, RI available) with a periodic cell, staged like
the periodic GFN2 ([WP-PERIODIC-XTB.md](WP-PERIODIC-XTB.md)): first a refusal, then a formulation proven against a
reference (PySCF 2.14 `pyscf.pbc`), then the energy.

## P0 refusal (2026-11-28, Claude Generated; 🤖 AI-generated, ⚙️ machine-tested)

**Before (verified with a build of 2b93eb36, `-DUSE_BLAS=ON`, MKL sequential, CPU):** a unit cell in the XYZ comment
(`unitcell 8.0 8.0 8.0`) is parsed (`Mol::m_has_pbc`; `gfn2` gives -5.07079168 Eh with the cell and -5.07036982 Eh
without), but `QMMethod::setMolecule` copied the `Mol` and `QMEngine` never read the cell: `-sp` with the cell returned
the vacuum energy of the cell contents, exit code 0, no warning. Water (registry `water.xyz`), 8 A cubic cell:

| method | with cell | without cell |
|---|---|---|
| hf | -75.96100896 | -75.96100896 |
| b3lyp | -76.32097341 | -76.32097341 |
| mp2 | -76.16457378 | -76.16457378 |
| ri-mp2 | -76.16459776 | -76.16459776 |
| lmp2 | -76.16434427 | -76.16434427 |
| ccsd | -76.17392544 | -76.17392544 |
| hf-3c | -75.51170196 | -75.51170196 |
| b2plyp | -76.28919240 | -76.28919240 |

**After:** `QMMethod::refusePeriodicCell(mol, method, why)` is called first in `setMolecule` of every native QM wrapper
(`QMMethod`: hf, lda, pbe, b3lyp, tpss, scan and their -d4 names; `HF3CMethod`; `MP2Method`: mp2, ri-mp2 and the SCS/SOS
names; `LMP2Method`; `CCSDMethod`; `DoubleHybridMethod`). With a cell the wrapper logs the error, `setMolecule` returns
false, and `-sp`, `-opt`, `-md` stop with exit code 1 and no energy line. The method catalog (`curcuma -help hf`) names
the restriction (`kQmNoCell` in `method_catalog.cpp`).

Test: `ctest -R cli_errors_07_qm_periodic_refused` (hf, b3lyp, mp2, ri-mp2, lmp2, ccsd, hf-3c, b2plyp with the cell:
exit != 0, refusal text, no energy; hf without the cell: energy, exit 0). Checked by hand in addition: lda, pbe, tpss,
scan, dsd-blyp, pbe-d4 (`-sp`), hf with `-opt` and `-md`.

Not covered: callers that build a `QMEngine` without one of these wrappers (none found by `grep` in `src/`); a cell
given by another route than the XYZ comment (it ends in the same `Mol::m_has_pbc`, not tested separately).
