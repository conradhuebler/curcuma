# Handoff: porting the Dec 17, 2026 periodic GFN-FF work to ROCm

Written on the CUDA machine (RTX 5090). Nothing below was compiled or run with ROCm. Claude Generated.

## Order

1. Compile the branch `feature/gfnff-large-systems` with ROCm. Commit `920f8306` converted the environment variables in the ROCm sources textually, without compiling them.
2. Without new flags: compare periodic energies and forces (`-sp ... -gpu rocm -gfnff.gpu_periodic true -dump_gradient f.json`) with `-gpu none` on the same build.
3. PME. CUDA side: commit `b62c5f7b`, flags and interface: `e52a747a` (`EwaldDeviceOps::configurePme`), usage and accuracy: [GFNFF_PME.md](GFNFF_PME.md). The FFT needs hipFFT or rocFFT.
4. List builds and memory: compact D4 list and row kernel (`b62c5f7b`), its virial and a 32-bit grid-stride overflow fix for more than 2^30 pairs (`cf0d1d5c`, check the ROCm virial kernel for the same counter), CN cell list (`d8a5547f`), parallel HB pair fill (`3bc3e979`), repulsion cell list (the commit that adds this file). Check per item whether ROCm has the old path at all.
5. `gpu_d4_fp32` last, and only if it pays on the AMD card.

The D4 skin for a user cutoff is host code and needs no port. Check on ROCm whether a D4 list rebuild uploads the host Gaussian weights with `static_cn` on: on CUDA that unfroze C6 (fixed Dec 17, 2026).

## Checks

- List builds (CN, repulsion): MD energies in `.md.csv` must be identical to the all-pairs build at fixed-point accumulation (CUDA switches `-gfnff.dev_cn_cells 0`, `-gfnff.dev_rep_cells 0`). Cell lists need at least 3 cells per edge, so use a box of 24000 atoms or more, otherwise the old path runs and the test passes without testing anything.
- PME against direct Ewald on CUDA, non-cubic and charged water boxes: largest force deviation 2.7e-7 to 5.0e-7 at default spacing, 4.7e-10 to 1.6e-9 with a fine grid. Charged cells on the GPU need `-gfnff.frag_charge_model reference`.
- MD reference on CUDA: 24000 atoms NPT densities and O-O g(r) are in [GFNFF_PME.md](GFNFF_PME.md).

## Traps

- `.trj.xyz` comment lines contain the git hash: compare coordinates or `.md.csv`, not file checksums.
- ctest runs copies of the test scripts made by cmake: re-run `cmake .` after editing a test script.
- Delete `<input>.topo.json` or use a fresh directory per run.
- The full ctest was not completed on this state; about 20 failures were seen in the first 60 % of an aborted run and have not been examined.
