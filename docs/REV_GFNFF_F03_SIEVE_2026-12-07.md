# F0.3 replication: GFN-FF sieve and funnel metric on WEKLQ (Dec 7, 2026)

Status: AI-generated analysis (Sonnet agent), machine-run, not reviewed by the operator. One molecule, one ConfSearch run, five repetitions of it.
Script: `scripts/sieve_replication.py` (GFN-FF single points and GFN-FF optimisations with `release_m/curcuma`, 1 thread; gfn2 energies and
gfn2-optimised structures read from existing files only, no gfn2 calculation made). Context: step F0.3 in
[REV_GFNFF_REACTIVITY_WP_2026-12-05.md](REV_GFNFF_REACTIVITY_WP_2026-12-05.md), reviews
[A](REV_GFNFF_FABLE_REVIEW_ML_A_2026-12-06.md), [B](REV_GFNFF_FABLE_REVIEW_ML_B_2026-12-06.md).

## Data

Peptide WEKLQ (107 atoms), run `/m2scratch/conrad/Projekte/2026/confsearch/WEKLQ/input.confsearch.20260823_211047` (gfn2 explore, gfn2 relax,
cycles 600 -> 300 K, 5 repetitions per cycle). Per repetition two files: `*.s1_explore.gfn2.xyz` (raw snapshots, header = gfn2 single point) and
`*.s2_relax.gfn2.xyz` (gfn2-optimised, same frame label). Pairs matched by label.
The "303 pairs" of the vault are `cycle04_T450K_r3` (305 snapshots, 303 optimised): reproduced exactly (median relaxation 498 kJ/mol as in the vault,
Spearman gfn2 single point 0.16 as in the vault). Four further repetitions were added (r1, r4, r5 of cycle 4; r3 of cycle 5, 400 K).
Delta-ML-optimised structures of WEKLQ do not exist (vault journal: "not tested: ConfSearch"); no Delta-ML numbers here.
Not found on disk: nothing needed was missing; the GFN-FF build of the original measurement is unknown (deepest-structure rank differs, below).

## 1. Sieve: GFN-FF single point on the raw snapshot, count of the ten gfn2-deepest minima kept

Counts out of 10 (duplicates of the same basin counted separately, as in the original). Kept fraction 10 / 15 / 20 / 25 / 30 %; random expectation 1.0 / 1.5 / 2.0 / 2.5 / 3.0.

| repetition | n | GFN-FF SP | gfn2 SP | rank of deepest (GFN-FF / gfn2 SP) |
|---|---|---|---|---|
| c4 T450 r3 (the original) | 303 | 4 / 6 / 8 / 8 / 9 | 6 / 7 / 7 / 8 / 8 | 84 / 33 |
| c4 T450 r1 | 346 | 4 / 6 / 8 / 9 / 9 | 6 / 7 / 8 / 9 / 9 | 11 / 71 |
| c4 T450 r4 | 342 | 6 / 6 / 6 / 6 / 6 | 6 / 8 / 8 / 8 / 9 | 132 / 39 |
| c4 T450 r5 | 348 | 5 / 6 / 7 / 8 / 8 | 6 / 6 / 8 / 8 / 8 | 286 / 277 |
| c5 T400 r3 | 363 | 1 / 3 / 3 / 3 / 4 | 4 / 4 / 4 / 5 / 5 | 352 / 356 |

Reading (n = 5 repetitions of one run, one molecule):
- The reference value (8-9 of 10 at 20-30 %) is reproduced on the original pair (8 / 9) and on r1 (8 / 9); r5 reaches 7-8; r4 stays at 6 for every fraction; the 400 K repetition reaches 3-4, close to random (2-3).
- Mean GFN-FF over the five at 20 / 30 %: 6.4 / 7.2 of 10, gfn2 single point 7.0 / 7.8. The sieve is as good as the gfn2 single point, but not at 8-9 reliably: "8-9 of 10" is the best two of five, n = 1 was not representative.
- The deepest structure of a repetition is at GFN-FF rank 84, 11, 132, 286, 352 (reference 75 of 303). At 30 % kept it survives in 2 of 5 repetitions. gfn2 single point: 33, 71, 39, 277, 356, also 2-3 of 5 at 30 %. A 20-30 % sieve loses the deepest structure in a majority of repetitions here.
- Counting the ten deepest DISTINCT minima (greedy, all-atom RMSD > 0.75 A, no permutation mapping) lowers the GFN-FF sieve: at 20 / 30 % 6 / 8, 6 / 6, 5 / 5, 5 / 6, 3 / 3. The top ten contain near-duplicates (smallest pairwise RMSD in the top ten 0.01-0.48 A), which inflate the original count.
- Rank correlation of the raw-snapshot energy with the optimised gfn2 energy: GFN-FF 0.03 / 0.08 / 0.05 / 0.06 / 0.03 (mean 0.05), gfn2 single point 0.16 / 0.29 / 0.33 / 0.19 / 0.13 (mean 0.22). The review value "gfn2 single point 0.40" is not reproduced in any of the five; the vault value 0.16 is.

## 2. Funnel metric "after optimisation on the candidate surface" (same snapshot, GFN-FF optimised vs gfn2 optimised)

GFN-FF optimisation of every raw snapshot (`-opt -method gfnff`, default optimiser, convergence not checked per structure). Medians over all pairs of a repetition, all atoms, Kabsch, fixed atom order (symmetric groups not mapped, so these are upper values).

| repetition | n | RMSD GFN-FF-opt to gfn2 min [A] (all / heavy) | RMSD raw snapshot to gfn2 min [A] | Spearman GFN-FF-opt vs gfn2-opt | top ten kept at 10 / 15 / 20 / 25 / 30 % (GFN-FF-opt energy) |
|---|---|---|---|---|---|
| c4 T450 r3 | 303 | 2.09 / 1.84 | 2.06 | 0.41 | 9 / 9 / 10 / 10 / 10 |
| c4 T450 r1 | 346 | 1.95 / 1.73 | 2.08 | 0.46 | 10 / 10 / 10 / 10 / 10 |
| c4 T450 r4 | 342 | 2.03 / 1.79 | 2.04 | 0.55 | 7 / 8 / 8 / 8 / 9 |
| c4 T450 r5 | 348 | 1.89 / 1.67 | 2.01 | 0.45 | 6 / 7 / 9 / 9 / 9 |
| c5 T400 r3 | 363 | 2.00 / 1.76 | 2.01 | 0.59 | 7 / 7 / 8 / 8 / 10 |

Distinct-top-ten variant at 10 % kept: 8, 8, 5, 3, 8 of 10 (at 30 %: 10, 9, 7, 7, 10).
Rank of the deepest structure after GFN-FF optimisation: 3, 6, 46, 1, 2.

Reading (n = 5, one molecule):
- (a) Displacement: median 1.9-2.1 A (heavy atoms 1.7-1.8 A), not smaller than the displacement of the raw snapshot itself (2.0-2.1 A). The target < 0.6-0.75 A and the guide value 1.07-1.27 A are not comparable one to one: those came from GFN-FF minima of a GFN-FF search re-optimised with gfn2; here the start is a hot gfn2-MD snapshot. For the ten deepest minima only the median is 0.5-1.1 A.
- (b) Rank correlation of the GFN-FF-optimised with the gfn2-optimised energy of the same snapshot: 0.41-0.59 (mean 0.49), above the gfn2 single point (mean 0.22) and far above the 0.2 of the reviews.
- (c) Survival of the best ten: 6-10 of 10 at 10-15 %, 8-10 at 20-30 %; at 10 % kept 4 of 5 repetitions reach 7-10 (distinct variant: 3-8).

## Where this differs from the reviews, and counter-questions

1. The 0.2 / 0 of 368 of the reviews and the 0.41-0.59 here measure different things. There: GFN-FF search pools (GFN-FF MD, GFN-FF minima, then gfn2 re-optimisation, 2 seeds). Here: gfn2 MD snapshots, both surfaces optimise the SAME snapshot. The snapshot already fixes the basin region, which was sampled on the gfn2 surface; the GFN-FF-optimised energy then partly reads that. The data do not show that GFN-FF would find the gfn2 basin from its own sampling (0 of 368 stays untouched). What they show: if a gfn2 sampler delivers the snapshots, a GFN-FF optimisation is a usable pre-ranking (rho about 0.5, top ten kept at 10-15 % in 4 of 5 repetitions). Which measurement would refute this: a repetition where the GFN-FF-opt retention at 10 % is near random; c4 r5 (6 of 10, distinct 3) and c4 r4 (distinct 5) are close to that.
2. The top ten contain near-duplicate basins, which inflate the retention count of the original and of the optimised variant (a GFN-FF optimisation that finds one basin of a duplicate pair finds both). The distinct-minima numbers are lower in every row; the dedup is crude (all-atom RMSD, no permutations).
3. The gfn2 single point is not at 0.40 here but at 0.13-0.33; the sieve statement "as good as a gfn2 single point" holds, but both are weaker than the reference value suggests.
4. Only one molecule, one run, five repetitions that share the run and the cycle structure (repetitions are not independent seeds of independent runs; cycle 5 is the only different temperature). The 400 K repetition is the worst sieve and the best correlation of the optimised variant (0.59); n = 1 for that regime.
5. GFN-FF optimisation cost and convergence were not recorded (about 0.7-1.3 s per structure, 1 thread); a sieve by optimisation is not cheaper than a single point, and the saving against gfn2 optimisation is not measured here.
6. The GFN-FF build differs from the one of the original measurement (deepest structure rank 84 against 75).

Raw numbers: `scratchpad` JSON of the run (not kept in the repository); reproduce with
`python3 scripts/sieve_replication.py <run>/input.cycle04_T450K_r3 release_m/curcuma <workdir>`.
