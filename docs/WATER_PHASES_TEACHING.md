# Water Phase Changes in a Cluster (GFN-FF, teaching scenarios)

> Status: 🤖 AI-generated (Dec 2026), ⚙️ machine-tested. Human production testing pending. No reference calculation (no DFT, no experiment) exists for any number here.
> Everything measured is a property of **GFN-FF water in a 64-molecule cluster**, not of bulk water. The transition temperatures below are model results for this finite system, heated or cooled at 0.5 to 4 K/ps (far faster than any experiment); they must not be read as 273 K and 373 K.

Seven inputs for interactive MD of one water cluster (64 H2O, 192 atoms, native GFN-FF, CPU, 1 fs, CSVR) that curcuma drives and a viewer such as qurcuma can show: evaporation, condensation (two ways), melting, freezing, a forced freezing variant, and (new, see [1000 molecules](#1000-molecules-3000-atoms)) one input for a 1000-molecule cluster. Pattern as in [REACTION_MD_EXAMPLES.md](REACTION_MD_EXAMPLES.md): a JSON for `-import_config` in `test_cases/phase_md/` (own directory: GFN-FF water, own analysis script, no reaction), start structure in `test_cases/structures/clusters/`, analysis `scripts/water_phase_check.py`.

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

Structures (`constructed`, not optimised, `scripts/water_phase_gen.py`): `water1000-ice-ih` (`ice 1000 --tries 3`, 709 of 1000 molecules have four O neighbours within 3.6 A, 36 % for the 64-molecule ice), `water1000-droplet` (`droplet 1000`, R 19.3 A), `water1000-ice-seeded` (`seeded 1000 --core 300`: 300 ice molecules, R about 9.4 A, in a liquid-like shell of 700). One JSON, `test_cases/phase_md/water1000-melt.json` (150 -> 330 K in 30 ps, wall R 30 A, 1 thread, `dump_frequency 200`); the other cases by command line (the command line wins over the JSON):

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

## Structures

`scripts/water_phase_gen.py ice|droplet|vapour|seeded N out.xyz` (deterministic for a given `--seed`, default 1) builds the starts; all are in the library as `constructed`, not optimised: `water64-ice-ih` (`ice 64`: wurtzite O lattice a 4.52 A, 64 oxygens nearest an off-lattice centre, protons by a Monte Carlo search under the ice rules, smallest net-dipole proxy of 50 valid orientations, O-H 0.97 A), `water64-droplet` (`droplet 64`: random orientation in a sphere of 0.997 g/cm3, R 7.7 A), `water64-vapour` (`vapour 64 --radius 15`), `water64-ice-seeded` (`seeded 64 --core 24`). Regenerating them gives the same coordinates (checked). Only the ice-rule orientations were checked (O-H 0.97 A, no H...H below 1.58 A, 2 H per O); the dipole proxy is a point-charge sum, not a dipole of GFN-FF.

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

`scripts/water_phase_check.py <run dir | traj.xyz> [runs...] [--dt 1] [--dump 100] [--window-ps 5] [--json input.json] [--mark key:value[:last]] [--mark-from ps] [--csv out.csv]`: pure Python, windows of frames; several runs give mean +- standard deviation of the marks and of the last quarter of the windows. Columns (details in the script header): `T_kin`, `T_set`, `R_wall`, `P_wall` (from `md.csv`), `Rg`, `n_big` (largest cluster, O...O <= 3.6 A), `n_free` (monomers), `n_out` (molecules more than 2 A beyond the start radius), `hb` (H-bonds per molecule, D...A <= 3.5 A and angle >= 150 degrees as in [TRAJPROPS.md](TRAJPROPS.md)), `f4`, `f3`, `q` (Errington-Debenedetti tetrahedral order of molecules with 4 neighbours), `n_ice` (molecules with q > 0.8), `msd` (O displacement over the window, A^2), `lind` (Lindemann index of O-O distances), `g1`/`r1`/`g2` (g_OO peaks with a uniform-sphere density, proxy only). Not checked: the geometric H-bond count against the energy criterion of `-trajprops`; `q` and the Lindemann index against a reference implementation; the MSD and Lindemann values depend on the window length (5 ps throughout this document).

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
