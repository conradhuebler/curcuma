# Fragment-wise GFN2 (`-xtb.fragment_mode porth|porth2`)

🤖 AI-generated, ⚙️ machine-tested on one system class. An approximation of GFN2 for assemblies of separate neutral closed-shell
molecules; not validated against a reference and not human-tested.

## What it does

Each molecule is solved in its own SCF block (parallel over molecules, fragment-wise eigen-solves, each molecule keeps its
electron count). The orbitals are then orthogonalised across molecules with the full overlap and the unmasked GFN2
functional is evaluated once (`porth`). `porth2` adds an uncoupled second-order correction with the denominator shift
`fragment_shift` (default 0.04 Eh). Molecules that do not overlap form independent clusters whose final step and
gradient algebra run block by block. A short-range wall (`fragment_wall`, default on) between H and N/O of different
molecules prevents the second-order term from moving a proton across the border. Code: `xtb_native.cpp`, `xtb_scf.cpp`.

## Use

`curcuma -md m.xyz -method gfn2 -xtb.fragment_mode porth2 -xtb.fragment_sizes 90,27,90,27,90,27`.
Parameters: `fragment_shift`, `fragment_wall`, `fragment_wall_a` (392.5 kcal/mol/A^3), `fragment_wall_d0` (1.71 A).
Energy and gradient, closed shell, CPU. The environment variables `CURCUMA_FRAG*` of the prototype still work and are overridden by these options.

## Measured (aaa-glucose complexes, 351 atoms, n = 1)

- Local path against dense path: energy equal to 8 digits, gradient to 1e-13 Eh/A; finite-difference check 4e-6 Eh/A at normal geometries.
- With the wall, NVE MD of three complexes for 0.6 ps (restart at 0.4 ps): total energy range 0.275 kcal/mol, drift 0.043 kcal/mol/ps,
  mean temperature 285 K; full GFN2 over 1 ps: 0.38, 0.031, 284 K. Without the wall the run aborted at 0.43 ps (proton moved from the sugar OH to the receptor N).
- The gradient is not exact at strongly overlapping contacts (H 1.3 A from N/O: error 1e-2 Eh/A against finite differences, with and without wall).
- The wall is on by default and also acts on ordinary strong hydrogen bonds: the cyclic acetic acid dimer (H...O 1.52 A) gains 4.2 mEh (2.6 kcal/mol)
  and the force on that H changes by about 0.06 Eh/A (Fable review, n = 1).
- Refused with an error: open shell, implicit solvent, unit cell, GPU backends, fragment sizes that do not add up to the atom count.
- The wall was fitted on one complex and overshoots the proton-transfer barrier in compressed O...N contacts (up to 0.2 Eh).
- Gain: only when molecules do not form one cluster (assemblies); liquid-like water boxes form one cluster and gain nothing.

## Experimental environment variables

The block-solve and final-step code started as a prototype driven by `CURCUMA_*` variables; `-xtb.fragment_mode`, `fragment_sizes`,
`fragment_shift` and `fragment_wall*` map onto `CURCUMA_FRAGSPLIT`, `FRAGSIZES`, `FRAGSHIFT` and `FRAGWALL`, and an option wins over a
variable. The other variables stay as experiments and select numerical paths (not recommended, undocumented beyond this list):
`CURCUMA_FRAGCORR` (frozen-lambda finite differences), `FRAGNOLOCAL` (dense final step, needed for `FRAGPT2C`), `FRAGPT2C` (coupled PT2,
energy only), `FRAGH`, `FRAGNORESP`, `FRAGLOCALEPS`, `FRAGNOBLOCK`, `FRAGGLOBALOCC` (global electron filling), `FRAGDEBUG`, `FRAGTIME`.
`CURCUMA_FRAGSPLIT` alone also accepts the modes `frozen`, `orth`, `orth2`. With `fragment_mode none` the variables still apply to every
native XTB object of the process, also to the children of `gfn2-pairs`.

Electron filling: a fragment with an odd electron count, a charged system, or a per-fragment filling that is not ordered by orbital
energy falls back to the global filling without a message.

## Not included

Gradient of a coupled second-order term (energy only experiment `CURCUMA_FRAGPT2C`), proton transfer between molecules, charged
or open-shell molecules, solvent, atom order other than consecutive blocks. Pair decomposition (`gfn2-pairs`, XTB_PAIRS.md)
is the alternative that also treats strong hydrogen bonds exactly.
