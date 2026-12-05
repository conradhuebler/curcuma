# Water Phase Changes in a Cluster (GFN-FF, teaching scenarios)

> Status: 🤖 AI-generated (Dec 2026), ⚙️ machine-tested. Human production testing pending. No reference calculation (no DFT, no experiment) exists for any number here.
> Everything measured is a property of **GFN-FF water in a 64-molecule cluster**, not of bulk water. The transition temperatures below are model results for this finite system, heated or cooled at 0.5 to 4 K/ps (far faster than any experiment); they must not be read as 273 K and 373 K.

Eleven inputs for interactive MD of water (clusters and periodic boxes) (64 H2O, 192 atoms, native GFN-FF, CPU, 1 fs, CSVR) that curcuma drives and a viewer such as qurcuma can show: evaporation, condensation (two ways), melting, freezing, a forced freezing variant, and (new, see [1000 molecules](#1000-molecules-3000-atoms)) one input for a 1000-molecule cluster. Pattern as in [REACTION_MD_EXAMPLES.md](REACTION_MD_EXAMPLES.md): a JSON for `-import_config` in `test_cases/phase_md/` (own directory: GFN-FF water, own analysis script, no reaction), start structure in `test_cases/structures/clusters/`, analysis `scripts/water_phase_check.py`.

```bash
R=<repo>; cd <any empty directory>
curcuma -md $R/test_cases/structures/clusters/water64-ice-ih.xyz -import_config $R/test_cases/phase_md/water-melt.json -threads 4
python3 $R/scripts/water_phase_check.py <output dir> --dump 100 --json $R/test_cases/phase_md/water-melt.json --mark msd:3,lind:0.1
```

From the repository root the structure is found through the repository-relative `_input` (`curcuma -import_config test_cases/phase_md/water-melt.json`, checked; output goes to the BMT directory `<name>.md.<timestamp>/`, with `-no_bmt` to `<name>.snapshots/`; both read by the script). Add `-seed N`, `-threads N`, `-max_time` (in fs, with 1 fs steps equal to the step count) on the command line. Atom order O,H,H per molecule is load-bearing for the script.

## Scenarios

Seeds 1-6 (MD seed; one start geometry each), mean +- sample standard deviation over seeds, 5 ps windows. "Mark" = first (or last) time a window mean crosses a threshold, T = thermostat target at that time; thresholds are descriptive choices, not phase boundaries ([Analysis](#analysis)). Wall column: pressure is a wall force per area ([WALL_RADIUS_SCHEDULE.md](WALL_RADIUS_SCHEDULE.md)), not a thermodynamic pressure.

| Scenario | Input (structure) | Protocol (1 fs steps) | Lesson | Measured (6 seeds) |
|---|---|---|---|---|
| 1 Evaporate | `water-evaporate` (`water64-droplet`) | 10 ps 300 K, ramp to 520 K in 80 ps (2.75 K/ps), 20 ps hold; wall R 25 A | molecules leave one by one, then the droplet dissolves into vapour | 5 free molecules (no O neighbour within 3.6 A) at 52.4 +- 4.4 ps, T 417 +- 12 K; largest cluster below 56 at 425 +- 10 K and below 32 at 496 +- 13 K; at 520 K (last 25 ps) 12.6 +- 4.6 molecules in the largest cluster, 31 +- 2 free, 0.48 H-bonds per molecule |
| 2a Condense by cooling | `water-condense-cool` (`water64-vapour`) | 5 ps 500 K, cool to 250 K in 100 ps; wall R 16 A fixed | scattered molecules form clusters that merge into one droplet | largest cluster >= 32 at 22.9 +- 4.6 ps (T 455 +- 12 K), >= 56 at 37.9 +- 3.9 ps (418 +- 10 K), 1.5 H-bonds per molecule at 410 +- 8 K and 2.5 at 305 +- 6 K; end 64 in one cluster |
| 2b Condense by compression | `water-condense-compress` (`water64-vapour`) | constant 450 K, wall R 16 -> 8 A in 60 ps after 5 ps; `wall_radius_schedule` | density, not temperature, closes the cluster; the wall pressure column rises | largest cluster >= 32 at 13.6 +- 3.0 ps (R_wall 14.9 +- 0.4 A), >= 56 at 26.2 +- 3.3 ps (R_wall 13.2 +- 0.4 A): the droplet forms before the wall touches it; wall pressure 0.12 +- 0.01 GPa over the last 15 ps (R about 9.5 -> 8 A) |
| 3 Melt | `water-melt` (`water64-ice-ih`) | 5 ps 50 K, ramp to 350 K in 75 ps (4 K/ps), 10 ps hold; wall R 18 A | the ice-like cluster loses tetrahedral order and starts to diffuse | O mobility above 3 A^2 per 5 ps at 243 +- 8 K; Lindemann index above 0.1 at 264 +- 6 K; 2.5 H-bonds per molecule at 324 +- 7 K; tetrahedral order q below 0.5 at 310 +- 15 K; at 350 K q 0.48, 2.6 ice-like molecules (of 19-21 at 50-100 K) |
| 4 Freeze | `water-freeze` (`water64-droplet`) | 10 ps 300 K, cool to 100 K in 100 ps (2 K/ps); wall R 14 A | the droplet stops moving but does not crystallise | mobility (3 A^2 per 5 ps) lost for good at 225 +- 10 K, Lindemann below 0.1 for good at 244 +- 6 K; at 126 K: q 0.65 +- 0.02, 9.4 +- 1.0 ice-like molecules, 3.43 H-bonds per molecule |
| 4b Freeze, forced | `water-freeze-seeded` (`water64-ice-seeded`) | ice core of 24 H2O in a liquid-like shell, 10 ps 215 K, cool to 100 K in 100 ps | an ice seed in the cluster does not grow here | 3 seeds: q 0.645 +- 0.012, 10.2 +- 1.1 ice-like molecules: equal to scenario 4; an ice core of 40 (not stored, `water_phase_gen.py seeded 64 --core 40`): q 0.69 +- 0.04, 12 +- 3.5; the end temperature of these runs is 112 K against 126 K (ramp from 215 K), and q rises with falling T |

Reference values of the same measures: constructed ice start (75-100 K, scenario 3): q 0.78-0.82, 19-21 ice-like molecules, about 3.3 H-bonds per molecule (the surface molecules have dangling OH). Hot liquid (350-450 K): q 0.4-0.5.

### Findings and learning points

- **Melting**: the 64-molecule cluster becomes mobile at about 240 K (4 K/ps; 236 +- 6 K at 1 K/ps, 3 seeds, by the same mark) and the Lindemann index crosses 0.1 at 264 +- 6 K (4 K/ps) or 244 +- 5 K (1 K/ps); the H-bond count and q move later (310-320 K, rate independent within 10 K). The melting is gradual, not a step, and the marks depend on the heating rate by 4 to 20 K (mobility 7 K, Lindemann 20 K). The start is constructed and heats itself by about 20 K in the first 5 ps (relaxation of the unoptimised lattice, `T_kin` 71 K against 50 K set).
- **Freezing does not crystallise**: cooling the droplet gives an amorphous solid (q 0.65 at 126 K against 0.8 for the ice cluster at 100 K; slow cooling at 0.5 K/ps over 400 ps, 3 seeds: q 0.63 +- 0.02, 8.2 +- 1.5 ice-like). The H-bond count per molecule is even higher than for the ice cluster (3.4 against 3.2), so the H-bond count alone does not separate ice from glass; the tetrahedral order does. Mobility is lost at 225 +- 10 K (2 K/ps) and 208 +- 10 K (0.5 K/ps), the cluster melts at 236-243 K: a glass transition delayed by the cooling rate, not a freezing point. No crystal was seen in any run (seeds 1-6, 2 K/ps; 3 seeds 0.5 K/ps; isothermal 215 K for 300 ps from the ice-core start, 3 seeds: q 0.61, mobile).
- **The ice seed does not survive**: the 24-molecule core, equilibrated at 215 K, is no more ordered than the plain quench; the 40-molecule core retains a little more (q 0.69, n = 3, standard deviation 0.04). Teaching point: with 64 molecules the surface and the amorphous shell dominate; crystal growth needs larger clusters and more time than a teaching run. Not shown: whether a larger seed, a larger cluster or a slower cooling crystallises.
- **Vapour to liquid depends on density**: in the wall R 25 A at about 458 K the droplet of scenario 1 (seed 1) has lost about 18 of 64 molecules (largest cluster 46, one window, one seed), in R 13 A at 450 K scenario 2b holds a droplet of 56-64 (6 seeds). Closing the wall moves the cluster-vapour equilibrium (finite system, no barostat); the wall is far from the droplet when it forms.
- **Evaporation sets in at about 400-430 K in this model** (2.75 K/ps): a faster or slower ramp, a larger wall or another cluster size shifts the marks; the cluster is superheated relative to a slow ramp (no slower ramp was run).
- Literature values for bulk water (273 K, 373 K at 1 atm) are an unchecked memory of the author and are not reproduced or targeted. A vault note on GFN-FF liquid water (432 molecules, periodic) reports it too dense (+2.5 %) and less tetrahedral (q 0.54) than experiment; the cluster values here are not comparable to that bulk number, and the model's ice order was not compared with real ice.

## 1000 molecules (3000 atoms)

> Status: 🤖 AI-generated (Dec 2026), ⚙️ machine-tested. Two seeds per case, short runs (32-36 ps); the 64-molecule numbers above were re-analysed for the comparison with the same window, so the 64-molecule table values differ slightly from the tables above (different windows and thresholds).

Structures (`constructed`, not optimised, `scripts/water_phase_gen.py`): `water1000-ice-ih` (`ice 1000 --tries 3`, 709 of 1000 molecules have four O neighbours within 3.6 A, 36 % for the 64-molecule ice), `water1000-droplet` (`droplet 1000`, R 19.3 A), `water1000-ice-seeded.opt` (the optimised `water1000-ice-seeded`, see round 2), `water1000-ice-seeded` (`seeded 1000 --core 300`: 300 ice molecules, R about 9.4 A, in a liquid-like shell of 700). One JSON, `test_cases/phase_md/water1000-melt.json` (150 -> 330 K in 30 ps, wall R 30 A, 1 thread, `dump_frequency 200`); the other cases by command line (the command line wins over the JSON):

```bash
curcuma -md $R/test_cases/structures/clusters/water1000-droplet.xyz -import_config $R/test_cases/phase_md/water1000-melt.json \
        -temperature 300 -temp_schedule "300:steps:3000;500:steps:30000" -wall_radius 35 -max_time 33000   # evaporate
curcuma -md $R/test_cases/structures/clusters/water1000-droplet.xyz -import_config $R/test_cases/phase_md/water1000-melt.json \
        -temperature 300 -temp_schedule "300:steps:3000;100:steps:30000" -wall_radius 28 -max_time 33000   # freeze
curcuma -md $R/test_cases/structures/clusters/water1000-ice-seeded.xyz -import_config $R/test_cases/phase_md/water1000-melt.json \
        -temperature 255 -temp_schedule "255:steps:36000" -max_time 36000                                   # isothermal seed test
python3 $R/scripts/water_phase_check.py <run dir> --dump 200 --window-ps 2 --json <input.json> --mark msd:3,lind:0.1
```

Speed (`release/curcuma`, droplet start, wall R 30 A, difference of two run lengths, load average 0.4-8.6 during the test): **7.0 steps/s with 1 thread, 20 with 4 threads, 35 with 16 threads**. The runs were 12 single-thread jobs at once: 3.6-3.9 steps/s each, 8300-9350 s for 32000-36000 steps. A 1000-molecule scenario at 1 fs is therefore interactive only with 16 threads (35 steps/s, just above the goal); the ramps were made faster than for 64 molecules (6 to 6.7 K/ps against 2-4 K/ps) and shortened to 32-36 ps so that a run took about 2.5 h on one core. The analysis uses the Lindemann index over O-O pairs closer than 7 A (local index; the all-pairs value used for 64 molecules is not comparable, so the 64-molecule runs were re-analysed with `--lind-cut 7`) and 2 ps windows.

Same protocol for both sizes (melt 150 -> 330 K in 30 ps; freeze 300 -> 100 K in 30 ps; 2 ps windows; 64 molecules 4 seeds, 1000 molecules 2 seeds, mean +- standard deviation of the sample; thermostat target T at the mark):

| Mark | 64 molecules | 1000 molecules |
|---|---|---|
| melt, O mobility above 1.5 A^2 per 2 ps | 200 +- 26 K | 247 +- 11 K |
| melt, O mobility above 3 A^2 per 2 ps | 264 +- 18 K | 291 +- 2 K |
| melt, local Lindemann index above 0.1 | 264 +- 13 K | 299 +- 0 K |
| melt, q below 0.55 | 274 +- 20 K | 310 +- 2 K |
| melt, H-bonds per molecule below 3.0 | 257 +- 3 K | 317 +- 1 K |
| freeze, last time mobility above 1.5 / 3 A^2 | 188 +- 20 / 218 +- 8 K | 211 +- 3 / 245 +- 6 K |
| freeze, last time local Lindemann above 0.1 | 228 +- 6 K | 253 +- 3 K |
| freeze, end (T_kin 138 K / 158 K): q, ice-like molecules (q > 0.8), H-bonds per molecule | 0.61 +- 0.03, 10 %, 3.40 | 0.63 +- 0.01, 19 %, 3.73 |
| melt end (330 K target, last quarter T_kin 300 K): ice-like molecules | 4 of 64 | 137 +- 16 of 1000, 310 immobile |

- **Melting point and surface**: the larger cluster becomes mobile 27-60 K higher (marks above), as expected for a smaller surface fraction (surface melting first); at the end of the 330 K ramp (last quarter, T_kin 300 K) the 1000-molecule cluster still has 14 % ice-like and 31 % immobile molecules (q 0.57), the 64-molecule cluster 6 % and 25 % (q 0.53): both are only partly molten there. The bulk melting temperature of the model is therefore above 300 K at 6 K/ps and was not reached or measured; no bulk number follows from these runs.
- **Hysteresis**: at the same rate the mobility mark (3 A^2) lies 46 K lower on cooling than on heating for both sizes (64: 264 -> 218 K; 1000: 291 -> 245 K), the local Lindemann mark 36 K (64) and 46 K (1000). The size changes the position of the marks, not the width of the loop. Since the cooled cluster is amorphous in both cases, the loop is a glass-like slowdown against the melting of a crystal, not a freezing hysteresis.
- **Freezing**: the 1000-molecule droplet cooled at 6.7 K/ps is amorphous too (q 0.63, 19 % ice-like against 62 % at the start of the ice cluster, 616 of 1000 at 150 K); no crystal formed.
- **Evaporation** (300 -> 500 K at 6.7 K/ps, wall R 35 A): 10 free molecules at 408 +- 9 K (64 molecules: 5 free at 417 +- 12 K); at the end of the ramp the droplet has lost only about 3 % (966 +- 10 in the largest cluster, 25 +- 7 free), whereas the 64-molecule droplet (ramp of 80 ps at 2.75 K/ps, 520 K hold) has only 20 % of its molecules left in the largest cluster; the ramps differ, so this is a hint, not a size law. In 33 ps the large droplet only shows the onset.
- **Crystallisation question (ice core of 300 molecules in a liquid shell, isothermal 36 ps, 240 / 255 / 270 K, 2 seeds each; the mobility mark of the ice cluster was 247-291 K)**: the core does not grow and it does not stay. Fraction of ice-like molecules (q > 0.7 at these temperatures; thermal motion lowers q) in the 300 core molecules: 156 (2 ps) -> 80 +- 10 (10-34 ps) at 240 K, 150 -> 74 at 255 K, 145 -> 68 at 270 K; the 700 shell molecules stay at 165-190 (240 K), 140-170 (255 K), 126-155 (270 K) ice-like, i.e. the baseline of the amorphous droplet (22 % at 253 K, 27 % at 226 K, from the freezing run), and the total number of ice-like molecules after the first 10 ps is constant (about 250, 230, 210 at 240, 255, 270 K). The core falls to the amorphous baseline (27 % at 240 K) within 10 ps, while a plain ice cluster at 240 K keeps 82 % (246 of 300) in the melting run. Core and shell are equally mobile after 10 ps (O mobility 2-3 A^2 per 4 ps at 240 K, 4-6 at 270 K). No temperature below the melting range was tested for longer: a growth that needs more than about 30 ps was not observed and cannot be excluded. A confounding start: the unrelaxed constructed start overshoots the target by 20-30 K in the first 2 ps (T_kin 269 K at 240 K target), which may have damaged the core; a pre-relaxed shell was not tried. The 64-molecule runs with a proportional core of 19 molecules (1 seed each, 36 ps, 240 / 255 / 270 K) show the same: the immobile fraction fluctuates (13-30, 5-15, 1-7 of 64) without a trend. So size changes the melting point, not the outcome: no ice core survives or grows in these runs.
- The constructed random droplet is not equilibrated: its kinetic temperature overshoots the target in the first ps (477 K at step 200 of the evaporation command above, 360 K in the first 2 ps window of the statistics runs), which the first window of every droplet run contains.
- Not tested: seeds beyond 2 (1000) and 4 (64), the 1000-molecule cluster below 240 K for the seed, slower rates than 6 K/ps (for 1000 molecules), the CPU time of the analysis (about 7 s per 2 ps window of 10 frames), GPU, and the 1000-molecule input in qurcuma.

## Crystallisation, round 2 (Dec 2026): pre-relaxed seed and periodic NPT boxes

> Status: 🤖 AI-generated, ⚙️ machine-tested; 2 seeds per cluster run and for the periodic heating and cooling runs, 1 seed per slab temperature; model values of GFN-FF only, no comparison with experiment or with a literature melting point (273 K and 373 K are not used). Human production testing pending.

### A. Pre-relaxed ice seed, 1000 molecules, isothermal

Method (`test_cases/phase_md/water1000-seed-relaxed.json`, structure `water1000-ice-seeded.opt`): (1) `curcuma -opt -method gfnff` of `water1000-ice-seeded` (1167 LBFGS steps, 4 threads, 1 min, stopped at gradient norm 2.2e-3, so not converged to the default criterion; E -345.882178 Eh); (2) MD from this structure with velocities of 20 K (`initial_temperature 20`), so no start overshoot: the shell is heated 20 K -> T in 6 ps (global `temp_schedule`) while the core region (molecules 1-300 = atoms `1:900`) is thermostatted at 20 K (`temp_regions`, CSVR regions, [TEMPERATURE_RAMP.md](TEMPERATURE_RAMP.md)); then the core region is ramped to T in 2 ps; (3) 50 ps isothermal at 200, 220 and 240 K (CSVR 100 fs, spherical wall R 30 A, 2 threads, 7.8 steps/s with 6 jobs at once, 8100-8200 s per run). The core is held cold, not fixed (there is no frozen-atom option in SimpleMD). Measure: molecules with q > 0.7 in the 300 core molecules and in the 700 shell molecules (`--split 300 --q-ice 0.7`, 4 ps windows, thermal motion lowers q so 0.8 is too strict at these temperatures).

| T | core q > 0.7 of 300: 2 ps / 10 ps / 34 ps / 54 ps (seed 1, seed 2 similar) | shell q > 0.7 of 700: 2 ps / 54 ps |
|---|---|---|
| 200 K | 251 / 220 / 191 / 156 (s2: 250 / 226 / 179 / 155) | 192 / 247 (s2 194 / 250) |
| 220 K | 251 / 211 / 149 / 103 (s2: 250 / 213 / 123 / 103) | 194 / 223 (s2 194 / 205) |
| 240 K | 250 / 200 / 80 / 81 at 50 ps (s2: 247 / 193 / 82 / 78) | 194 / 167 (s2 190 / 189) |

Baselines with the same measure (clusters of 1000 molecules): pure ice cluster, first 300 molecules (heated at 6 K/ps): 264 of 300 at 200 K, 259 at 215 K, 249 at 240 K (82-88 %); amorphous droplet (cooled at 6.7 K/ps): first 300 molecules 92 / 85 of 300 at 207 / 221 K (about 30 %), 700 others 216 / 194 (about 28 %), about 22 % at 253 K.

- The core does not grow at any of the three temperatures: it loses ice-like order monotonically, fastest at 240 K (to the amorphous baseline, 27 %, within 20 ps), at 220 K to 34 % at 54 ps, at 200 K more slowly to 52 % at 54 ps and still falling (about -2 per ps over the last 20 ps), always below the 88 % of the pure ice cluster. The shell stays at the amorphous baseline (28-31 % at 200-220 K, a slight gain to 35 % at 200 K that may be a surface layer of the core, not growth). The result of the unrelaxed start (core collapses at 240-270 K within 10 ps) is therefore not an artefact of the start overshoot: the relaxed start gives the same sign. Not tested: lower temperatures (190 K and below, where the amorphous shell is a glass), longer times than 56 ps (growth needs slow diffusion at the interface), larger cores, seeds beyond 2.

### B. Periodic boxes with NPT (GFN-FF, CPU, Berendsen barostat)

Cell input and limits (checked on a small box): the cell is the token `unitcell a b c [alpha beta gamma]` in the XYZ comment line ([NPT.md](NPT.md)); orthorhombic boxes only here, the barostat scales all three edges by the same factor (isotropic), the box keeps its shape. **A box of 128 molecules does not fit**: with the HB/XB search radius of 21.2 Bohr the shortest edge must stay above 22.45 A (`GFN-FF: periodic cell too small for the cutoffs in use`, checked with 4 x 2 x 2 cells, 18.1 x 15.7 x 14.8 A; the abort at run time is `NPT: cell shrank below the cutoff limit`, restart `<name>.npt_limit.json`). The boxes have 576 molecules (1728 atoms). A first cooling run from the melted ice box (edges 26.5 x 22.9 x 28.8 A) was aborted by this limit at 235 K (step 26489, the liquid reached 1.04 g/cm3 and the 22.9 A edge fell below 22.45 A), hence the cubic liquid box below. The structures carry the cell in the comment line after `structlib add` (it rewrites the line, the cell was appended and the manifest hash updated; stated in the manifest notes). `water_phase_check.py` reads the cell of every frame (`rho` column) and uses the minimum image for every distance, the minimum-image displacement for the mobility measures (MD output is wrapped into the cell), and the barostat scaling is removed for them.

Inputs (`test_cases/phase_md/`): `water576-melt-npt.json` (ice box `water576-ice-ih-box`, 6 x 3 x 4 cells of 8 H2O, 27.12 x 23.49 x 29.52 A, 0.916 g/cm3 as built; 50 -> 150 K in 5 ps, 5 ps hold, 150 -> 400 K in 40 ps, 6.25 K/ps), `water576-freeze-npt.json` (cubic random liquid box `water576-liquid-box`, 25.94 A; 5 ps at 400 K, 400 -> 150 K in 40 ps), `water576-slab-npt.json` (ice-liquid slab box `water576-ice-liquid-slab`, 288 + 288 H2O, two interfaces; isothermal). All: Berendsen, 1.01325 bar, tau_p 1000 fs, compressibility 4.5e-5 1/bar (sets the coupling, not the result), CSVR 100 fs, 1 fs, 4 threads, 11-13 steps/s (576 molecules, 1728 atoms, load average 11-17). The initial pressure of the constructed ice box is +23 kbar (O-H 0.97 A and a lattice of 0.916 g/cm3 are not the model's minimum): the box expands in the first ps (0.916 -> 0.84 g/cm3 in 0.2 ps).

**Density, melting, freezing, hysteresis** (2 seeds each for heating the ice box and cooling the liquid box, mean +- spread of 2; 2 ps windows, 6.25 K/ps; marks as above, T = thermostat target):

| Quantity | Value |
|---|---|
| ice box density (150 K, 1 bar, 5-10 ps hold) | 0.806-0.815 g/cm3, all molecules four-coordinated (4.00 H-bonds per molecule, q 0.95) |
| liquid density | 0.98 (386 K), 1.01 (319 K), 1.03 (276 K), 1.04-1.05 (200-160 K, cooling run) |
| heating the ice box: first signs / transition | mobility above 1.5 A^2 per 2 ps at 336 +- 3 K, H-bonds per molecule below 3.5 at 340 +- 4 K, tetrahedral order q below 0.7 at 349 +- 4 K, Lindemann above 0.1 at 350 +- 4 K, density above 0.9 at 359 +- 5 K; density 0.81 -> 0.98 between 40 and 47 ps (T_set 343-380 K): one sharp transition (seed 1; seed 2 alike within 5 K) |
| cooling the liquid box (6.25 K/ps) | mobility above 3 A^2 last at 279 +- 3 K, above 1.5 at 242 +- 3 K (above 0.5 at 179 K, seed 1); Lindemann 0.1 last at 282 +- 1 K; H-bonds per molecule 3.5 reached at 245 +- 3 K; last 11 ps (T_kin 192 K): **density 1.05 +- 0.01 g/cm3, q 0.60, 17 % ice-like (q > 0.8): a glass, no crystallisation in 45 ps, both seeds** |
| hysteresis (heating against cooling, same rate) | mobility 1.5 A^2: 336 K against 242 K (94 K); Lindemann 0.1: 350 K against 282 K (68 K); H-bonds 3.5: 340 K against 245 K (95 K); no transition on cooling, so these are the melting of a superheated crystal against the slowing of a glass |

**Ice-liquid slab (coexistence test, 1 seed per temperature, 60 ps NPT, `water576-slab-npt.json`, 4 threads, 11 steps/s):** 288 ice molecules (z 0-14.8 A, first 288) and 288 liquid molecules in a box 27.1 x 23.5 x 29.5 A, 100 K -> T in 6 ps. `--split 288 --q-ice 0.8`: ice-like molecules (q > 0.8) in the ice half (A) and in the originally liquid half (B), 6 ps windows.

| T | ice-like in A (start 197-211 at 100-170 K) | ice-like in B (liquid at start) | density | outcome |
|---|---|---|---|---|
| 320 / 295 K | 27 / 29 at 14 ps | 21 / 35 | 1.00 / 1.02 | ice melted in about 10 ps (both runs stopped by me at about 14 ps) |
| 270 K | 40 at 22 ps | 32 | 1.02-1.03 | melted in about 20 ps; the run ended at 29.0 ps with `NPT: cell shrank below the cutoff limit` (22.45 A edge, step 28969) |
| 250 K | 43 at 22 ps | 45 | 1.02 | melted in about 20 ps (stopped by me at 24.8 ps) |
| 230 K | 149 (9 ps), 87 (21 ps), 51 (45 ps), 44 (57 ps) | 61 -> 44 | 0.90 -> 1.04 | melted completely in about 30 ps; the cell limit was reached at 59.9 ps (91 steps before the end) |
| 210 K | 162 (9 ps), 151 (27 ps), 144 (51 ps), 136 (57 ps) | 43 -> 67 | 0.93-0.96 | slow melting, one third of the ice-like molecules lost in 57 ps and still falling slowly |
| 190 K | 174 (9 ps), 163 (15-33 ps), 160 (51 ps) | 50 -> 82 (plateau after 25 ps) | 0.92 | slab stays; the liquid half becomes a glass (258 of 288 immobile) |
| 170 K | 195 -> 205 | 47 -> 85 (plateau) | 0.91 | slab stays; liquid half a glass (278 of 288 immobile) |

- **Model coexistence range**: in this 14.8 A slab the interface melts the ice at 230 K and above and does not at 190 K, 210 K is slow: the temperature at which ice and liquid coexist in this model is about 200 K, 190-230 K at most. This is **a finite-size, single-seed model value**, 60 K below the cluster-1000 mobility marks (247-291 K at 6 K/ps), 140 K below the superheated crystal (345 K) and not a bulk melting point (thin slab, two interfaces of 637 A^2, no pressure-anisotropy check, GFN-FF water is known to be too dense and weakly cooperative; none of this was compared with experiment).
- **Growth**: below the coexistence range (190, 170 K) the ice-like count of the liquid half rises by 32-38 molecules in the first 20-25 ps and then stays: about a quarter of one bilayer per interface (a basal bilayer of this cross-section holds about 72 molecules), not growth. The liquid half vitrifies instead (immobile fraction 90-97 %), which stops any growth. At 210 K, closest to the coexistence temperature and still above the glass, the ice does not grow either; it melts slowly. So no seed grew in 60 ps in any slab at any temperature, in the periodic box as in the cluster.
- The Berendsen barostat keeps the box shape (isotropic): once the whole box is liquid at 1.03-1.04 g/cm3 the shortest edge (23.49 A at the start, 22.45 A limit) reaches the cell limit: this ended the 270 K run at 29.0 ps and the 230 K run 91 steps early. A box with a longer shortest edge (more cells along b) would avoid it; it was not rebuilt, the melting is complete before the abort in both cases.


### Answer to the crystallisation question (model values, negative result)

- **No crystal formed in any run**: not from a relaxed seed (clusters, 200-240 K, 56 ps), not from the cooled liquid box (periodic, 6.25 K/ps, 2 seeds), not at an ice-liquid interface (slabs, 170-320 K, 60 ps at most). The liquid vitrifies at 6.25 K/ps (liquid box) and below about 200 K the liquid half of the slab becomes a glass that stops any growth.
- **What was found instead**: the ice box is stable and fully four-coordinated up to about 330 K at 6.25 K/ps and melts at 334-355 K (superheating of a defect-free crystal); an ice-liquid interface melts the ice at 230 K and above and does not at 190 K (coexistence about 200 K in this thin slab); the 1000-molecule cluster is mobile at 247-291 K at 6 K/ps. These are three different "melting temperatures" of the same model, set by surface, interface and rate, not by bulk thermodynamics.
- **Not answered**: whether GFN-FF water crystallises on much longer times (ns), in larger boxes (more than 576 molecules; the cell limit above forces edges over 22.45 A), at the coexistence temperature with a slow seeded run, or with another barostat (C-rescale was not run); the slab runs have 1 seed per temperature, the heating and cooling runs 2.

## Structures

`scripts/water_phase_gen.py ice|droplet|vapour|seeded N out.xyz` (deterministic for a given `--seed`, default 1) builds the starts; all are in the library as `constructed`, not optimised: `water64-ice-ih` (`ice 64`: wurtzite O lattice a 4.52 A, 64 oxygens nearest an off-lattice centre, protons by a Monte Carlo search under the ice rules, smallest net-dipole proxy of 50 valid orientations, O-H 0.97 A), `water64-droplet` (`droplet 64`: random orientation in a sphere of 0.997 g/cm3, R 7.7 A), `water64-vapour` (`vapour 64 --radius 15`), `water64-ice-seeded` (`seeded 64 --core 24`). Regenerating them gives the same coordinates (checked). Periodic boxes (round 2): `water576-ice-ih-box` (`iceperiodic 0 --cells 6,3,4 --tries 3`), `water576-liquid-box` (`liquidbox 576 --box 25.94,25.94,25.94`), `water576-ice-liquid-slab` (`slab 288 --cells 6,3,2 --tries 3`); the unit cell is appended to the comment line after `structlib add`. Only the ice-rule orientations were checked (O-H 0.97 A, no H...H below 1.58 A, 2 H per O); the dipole proxy is a point-charge sum, not a dipole of GFN-FF.

## Parameters

All keys are registered `simplemd` parameters ([TEMPERATURE_RAMP.md](TEMPERATURE_RAMP.md), [WALL_RADIUS_SCHEDULE.md](WALL_RADIUS_SCHEDULE.md)).

| Key | Value | Reason |
|---|---|---|
| `method` | `gfnff` | default method, about 100x faster than gfn2; water cluster at 1 fs needs no electronic structure for a teaching run |
| `time_step` | 1.0 | see Time step below |
| `thermostat`, `coupling` | `csvr`, 100 fs | canonical sampling (stochastic velocity rescaling), tracks the ramp: mean `T_kin - T_set` -5 to +5 K per run, window deviations up to 24 K in 192 atoms (statistical); Berendsen suppresses fluctuations, Nose-Hoover chain has no regions and rings in small systems |
| `temp_ramp`, `temp_schedule` | per scenario | `target:steps:n` segments, first segment holds the start temperature for equilibration |
| `wall_type`, `wall_potential`, `wall_radius`, `wall_temp` | `spheric`, `logfermi`, 14-25 A, 1000 | confines the cluster and the vapour; no barostat, no periodicity; wall far outside the droplet (radius about 6 A) except in 2b |
| `wall_radius_schedule` | `16:steps:5000;8:steps:60000` (2b only) | wall radius ramp, curcuma only |
| `threads` | 1 | many seeds in parallel; add `-threads 4` for a single interactive run |
| `dump_frequency`, `print_frequency` | 100 | 0.1 ps frames, CSV every 100 steps (the CSV has the wall radius and wall pressure columns) |

### Time step and energy conservation

GFN-FF water is flexible (O-H stretch period about 9 fs). NVE test (ice start, 192 atoms, velocities 150 K, wall inactive, 1 thread; the start relaxes and heats to 190-230 K, so this is not an equilibrated energy):

| dt (fs) | RATTLE (`-rattle`) | length | Etot drift | Etot range | result |
|---|---|---|---|---|---|
| 0.5 | off | 40 ps | -0.22 kcal/mol | 0.9 mEh | stable |
| 1 | off | 20 ps | +0.45 kcal/mol | 2.0 mEh | stable, chosen |
| 1 | 2 (H only) | 20 ps | -0.68 kcal/mol | 1.1 mEh | stable |
| 2 | off | 3.8 ps | NaN | 17.7 mEh | unstable |
| 2 | 2 (H only) | 10 ps | -1.27 kcal/mol | 2.4 mEh | stable |

Chosen: 1 fs, no constraints (flexible water as the model has it). `-rattle 2` with 2 fs would double the speed; not used, because rigid O-H changes the model and the phase behaviour with RATTLE was not measured. Hydrogen mass repartitioning (`-hydrogen_mass`) was not tried. The thermostatted scenario runs print Etot (not conserved by design).

### Speed

`release/curcuma`, GFN-FF, CSVR, spherical wall, random droplets, steps/s from the difference of 4000 and 1000 step runs (start-up removed), machine load average 3-4 (no other heavy job):

| Molecules (atoms) | 1 thread | 4 threads |
|---|---|---|
| 32 (96) | 1090 | 1860 |
| 64 (192) | 510 | 910 |
| 100 (300) | 240 | 460 |
| 200 (600) | 73 | 177 |

The goal of 30 steps/s is met by a factor of 17 (64 molecules, 1 thread) to 2.4 (200 molecules, 1 thread); for 1000 molecules see below (35 steps/s needs 16 threads). The statistics runs (12-16 single-thread jobs at once, load average 13-18, own jobs included) gave 260-450 steps/s for 64 molecules: evaporate 110 ps in 246-262 s, condense-cool 105 ps in 315-326 s, melt 90 ps in 344-349 s, freeze 110 ps in 395-400 s, compress 65 ps in 193-203 s. A scenario of 65-110 ps needs 2-7 minutes on one core. At 4 threads (about 900 steps/s) the melting and evaporation marks (50-53 ps) are reached after about one minute. The ramps were not made faster than needed for this; a faster ramp would give larger overheating and undercooling (caveat below).

## Analysis

`scripts/water_phase_check.py <run dir | traj.xyz> [runs...] [--dt 1] [--dump 100] [--window-ps 5] [--json input.json] [--mark key:value[:last]] [--mark-from ps] [--csv out.csv]`: pure Python, windows of frames; several runs give mean +- standard deviation of the marks and of the last quarter of the windows. Columns (details in the script header): `T_kin`, `T_set`, `R_wall`, `P_wall` (from `md.csv`), `Rg`, `n_big` (largest cluster, O...O <= 3.6 A), `n_free` (monomers), `n_out` (molecules more than 2 A beyond the start radius), `hb` (H-bonds per molecule, D...A <= 3.5 A and angle >= 150 degrees as in [TRAJPROPS.md](TRAJPROPS.md)), `f4`, `f3`, `q` (Errington-Debenedetti tetrahedral order of molecules with 4 neighbours), `n_ice` (molecules with q > 0.8), `msd` (O displacement over the window, A^2), `lind` (Lindemann index of O-O distances), `g1`/`r1`/`g2` (g_OO peaks with a uniform-sphere density, proxy only), `rho` (density of a periodic box from the `unitcell` in each frame comment), `ice_a`/`ice_b`/`sol_a`/`sol_b` (`--split N --q-ice 0.7`: ice-like and immobile molecules of the first N molecules and of the rest). With a `unitcell` in the trajectory comment lines all distances use the minimum image. Not checked: the geometric H-bond count against the energy criterion of `-trajprops`; `q` and the Lindemann index against a reference implementation; the MSD and Lindemann values depend on the window length (5 ps throughout this document).

## qurcuma and interactivity

Live in qurcuma: only `setTargetTemperature()` (the temperature slider, which stops the ramp for the rest of the run) and `setWallTemp()`/`setWallBeta()`. The wall radius ramp (`wall_radius_schedule`) and `setWallRadius()` exist in curcuma only; qurcuma cannot compress the wall yet. Scenario 2b is therefore a curcuma run.

## Caveats

- 🤖 / ⚙️ only: constructed starts (not optimised; ice protons by a Monte Carlo ice-rule search, droplet and vapour random packings), no human production test, no reference calculation.
- One start geometry per scenario, 6 seeds (velocities and thermostat noise only); a different proton arrangement, droplet or vapour packing, other cluster sizes (only 64 molecules) and cooling or heating rates other than those named (0.5, 1, 2, 4 K/ps) were not scanned. The 1 K/ps and 0.5 K/ps runs have 3 seeds.
- Heating and cooling are 100 to 10000 times faster than experiments: overheated melting, supercooled liquid, no crystallisation. Rates were not raised above these for the speed.
- A cluster of 64 molecules melts, evaporates and freezes smoothly over 50-100 K; the marks are thresholds of finite-window averages and move with the window length and threshold.
- GFN-FF water is too dense and weakly cooperative (vault note on missing cooperativity); `topology_mode` default, no topology-jump check along the runs, no energy drift test of the thermostatted runs.
- Wall pressure is a force per area on the soft wall, not an equation-of-state pressure; the wall is not touched in scenarios 1, 2a, 3, 4 and nearly not in 2b before R 10 A.
- Not tested: GPU, other thermostats, 4+ threads in the seed runs (1000-molecule speed measured with 1, 4, 16 threads), `-rattle`/HMR for the phase behaviour, qurcuma, restart files, bulk or periodic water.

Test: `ctest -R cli_simplemd_19_water_phase_inputs` (about 6 s; JSON validation of seven inputs, 400-step runs of five of them, start-state checks and the analysis script). Run through `ctest` after reconfiguring `release/` (the 7 JSON inputs including `water1000-melt` are validated, the 1000-molecule input is not run).
