# rev-gfnff — where curcuma could be better than the reference

⚠️ AI-generated, machine-tested only — not human production tested.

A running list of places where curcuma's GFN-FF **deliberately does, or could do, something
different from the reference** because the reference is demonstrably wrong on the physics.
Everything here is separate from port fidelity: the default is to reproduce
`pprcht/gfnff` (and, where they agree, `xtb`), because that is what the GFN-FF parameters
were fitted against. This file collects the cases where that costs accuracy, so a future
revised force field can pick them up deliberately rather than rediscover them.

**The distinction that decides each case**: were the GFN-FF parameters fitted *against* the
quirk? If yes, "fixing" it invalidates the parametrisation and must stay opt-in. If the
quantity is a hard-coded ab-initio constant or a plain coding slip, curcuma may lead.

**Scope, going forward**: this file is also where the parametric adaptation towards
**react-gfnff** ([GFNFF_REACT_TOPOLOGY.md](GFNFF_REACT_TOPOLOGY.md)) is collected. Port
fidelity gets curcuma to reproduce GFN-FF; the entries here are what makes it describe the
chemistry better than GFN-FF does — including refitting parameters where the functional
form itself is the limit. Bond-breaking and transition states (entries 4, 6, 9, 10) are the
obvious targets, and the `reactff2` branch feeds in through entries 14-18, which say what a
refit has to supply before the reactive mode can drop its empirical filters.

## Already deviating from the reference by default

### 1. `nh_linear_fix` — GEODEP angle rule creates artefact minima at N-H centres
Started on branch `confsearch` (`51830efa`), ported and then refined here (see
[GFNFF_STATUS.md](GFNFF_STATUS.md)). The reference's "input angle > 160 deg -> sp" fallback
makes a thermally stretched =N-H its own equilibrium, so an optimisation walks into the
artefact. **External verdict** on the same two geometries (formamidine, only the imine
C-N-H angle varied), ΔE(179° − 119°):

| method | kcal/mol |
|---|---:|
| r²SCAN-3c | +24.1 |
| GFN2 | +24.0 |
| GFN-FF, guard on (curcuma default) | +14.0 |
| GFN-FF, guard off (= xtb/pprcht) | **−66.4** |

The reference inverts the sign; curcuma keeps it. `-gfnff.nh_linear_fix false` restores
bit-faithfulness. Status: **done, default on.**

### 2. `storsion_reference_loop_bug` — sTors evaluates only its last entry
`gfnff_engrad.F90:494-503` loops `do i=1,m` but calls `sTors_eg(m, ...)` with the array
SIZE, so pprcht *and* xtb evaluate one entry m times and drop the rest. Its `erefhalf` is a
DLPNO-CCSD(T) diphenylacetylene value, **not a fitted parameter**, so summing correctly
cannot invalidate anything. curcuma sums; `-gfnff.storsion_reference_loop_bug true`
reproduces the reference. Status: **done, default correct.**

### 11. `amideh_acidity_order_bug` — the amide-H factor depends on the atom order
`gfnff_ini.f90:793-798` resets `hbaci(i)` and scales `hbaci(nb(1,i))` by 0.80 for an amide H
in the SAME loop. The factor lands on the nitrogen, so it survives only when the nitrogen has
the smaller atom index; otherwise the nitrogen's own later reset erases it and every H-bond
of that N-H comes out **1/0.8 = 1.25x** stronger. Found by the permutation audit of entry 12:
in a 65-structure sample, 8 peptides (PCONF21, Amino20x4) differed from pprcht by up to
0.30 kcal/mol **only in permuted atom orders**, all of it in the H-bond term, every affected
triple exactly 1.25x (instrumented `abhgfnff_eg*`). An energy that changes when the atoms
are renumbered is wrong by symmetry, no external method needed. curcuma always applies the
factor (usual input files put N before its H, so this is also what the fit saw);
`-gfnff.amideh_acidity_order_bug true` reproduces the reference — with it the same 65
structures match pprcht in every order. Status: **done, default correct.**

## Open — physics known to be wrong in BOTH implementations

### 3. EEQ over-rewards charge delocalisation (charged radicals, 2c-3e bonds)
Measured on GMTKN55 `G21EA/EA_25`, the dichlorine radical anion Cl₂⁻ at 2.73 Å.
E(Cl₂⁻) − E(Cl⁻) − E(Cl):

| method | kcal/mol |
|---|---:|
| r²SCAN-3c (ORCA 6, UHF) | **−41.5** |
| GFN2 (xtb, UHF) | −33.9 |
| GFN-FF, nfrag = 2 (reference behaviour, charge pinned on one Cl) | −6.6 |
| GFN-FF, nfrag = 1 (charge delocalised over both) | −106.3 |

Experiment puts the dissociation near −30 kcal/mol. **Neither GFN-FF setting is right**, and
the fragment count is the only lever — a discrete switch that brackets the truth without
hitting it. Term decomposition (curcuma):

| | bond | Coulomb | total |
|---|---:|---:|---:|
| nfrag = 2 | −11.5 | +5.3 | −6.6 |
| nfrag = 1 | −11.2 | **−94.8** | −106.3 |

The bond term is essentially unchanged; the entire difference is the EEQ. Going from
q = (−1, 0) to (−0.5, −0.5) is worth **−94.8 kcal/mol** to GFN-FF's EEQ self-energy
(which scales as q², so splitting one unit charge over two centres halves the penalty),
where the true stabilisation is ~−35. A revised model needs a delocalisation term that is
not just the EEQ self-energy — a **method change**, not a parameter or perception fix.

Curcuma currently reproduces the reference here (Known Issue #17: the second q-loop pass
keeps pass 1's fragmentation, `gfnff_ini.f90:467`), because that is both faithful and the
smaller error. Affects the whole charged-complex family: AHB21, BH76 SN2 transition states,
G21EA, SIE4x4, CHB6.

### 3b. Carbene angle: GFN-FF bends CH2- 30 deg wrong either way
Bending scan of the methylene anion CH2- (C-H fixed at 1.129 A, H-C-H varied), relative
energies in kcal/mol:

| H-C-H | GFN-FF carbene (θ0=145) | GFN-FF reference (θ0=120) | GFN2 | r²SCAN-3c |
|---:|---:|---:|---:|---:|
| 90 | 13.77 | 10.42 | 2.56 | 1.58 |
| **100** | 8.87 | 5.72 | **0.00** | **0.00** |
| 110 | 5.27 | 2.62 | 1.66 | 1.14 |
| 120 | 2.77 | 0.81 | 6.65 | 4.57 |
| 130 | 1.17 | **0.00** | 14.27 | 9.72 |
| 145 | **0.00** | 0.02 | 28.81 | 19.02 |

GFN2 and r²SCAN-3c agree on a minimum at **100°** (experiment ~102°). The reference-faithful
treatment minimises at 130°, the carbene one at 145° — so restoring port fidelity (Known
Issue #18) also moved GFN-FF *towards* the truth, unlike case 3. But 130° vs 100° is still a
30° error: GFN-FF has no equilibrium angle that fits a bent carbanion. Unlike case 3 there is
no conflict here, only a ceiling.

### 4. GFN-FF cannot do MOR41 reaction thermochemistry at all
Against DLPNO-CCSD(T) (Table S1, 41 reactions): pprcht MAD 62.6, curcuma 63.1, xtb 71.7
kcal/mol, where GFN2 reaches ~12. A method limitation, not a port issue — recorded so nobody
re-opens it as a bug. See [MOR41_VALIDATION.md](MOR41_VALIDATION.md).

### 5. Bond perception in charged species is chemically right but energetically worse
Same root as (3), stated separately because it may deserve its own treatment: curcuma's
charge-shrunk radii correctly perceive Cl₂⁻ as **bonded** (it is — a real radical anion at
~2.7 Å), and the reference's own second pass agrees (`#bonds : 1`). But GFN-FF's bond
parameters are fitted for ordinary 2-electron bonds and overbind a 2-centre-3-electron bond.
Getting the perception right therefore does not help until the bond term can express a
half bond.

### 6. The angle term is ~3x too soft at an SN2 transition state
Umbrella scan of the F...CH3...F- transition state (C-F and C-H fixed, the three F-C-H
angles varied together), energy relative to the D3h point:

| F-C-H | GFN-FF | GFN2 | r²SCAN-3c |
|---:|---:|---:|---:|
| 80° | **2.13** | 6.03 | **6.43** |
| 85° | 0.48 | 1.49 | 1.61 |
| 90° | 0.00 | 0.00 | 0.00 |

GFN2 reproduces r²SCAN-3c almost exactly; GFN-FF is a factor of three too soft. Known Issue
#19 restored port fidelity by removing a non-reference `|qa| < 1` guard around the angle
`fqq`, which **softens** the F-C-H constants further (0.2631 -> 0.224) — i.e. away from the
physics, like case 3. It was still the right call: the accidental stiffening only ever
applied to angles at a full-unit-charge fragment, so it was not a principled correction.
A revised model would need a stiffer bend at a hypercoordinate centre generally.

*Caveat on the numbers*: the scan geometry is symmetric, so its perception differs slightly
from the GMTKN55 structure (there one fluoride is its own fragment). The GFN-FF column is
therefore the reference-faithful `fqq` regime throughout — the comparison measures the term,
not the guard.

### 7. MB16-43 is out of reach for GFN-FF, so the pprcht-vs-xtb split there is moot
`MB16-43` is the last large GMTKN55 residual (curcuma-vs-xtb MAD 10.4, max 105) and the one
cluster where **pprcht and xtb disagree with each other** by 30-170 kcal/mol per structure.
Arbitrating that split needs a yardstick, so the set's own published decomposition reactions
(`MB16-43/.res`, e.g. `-2·E(35) -20·E(H2) +2·E(LiH) + ... = 228.1748 kcal/mol`) were computed
with all three engines:

| engine | MAD vs published reference | max |
|---|---:|---:|
| pprcht | **383.4** kcal/mol | 1135.6 |
| curcuma | 384.0 | 1152.7 |
| xtb | 398.3 | 1135.6 |

(42 of 43 reactions; one engine failed on reaction 03.)

**All three are wrong by two orders of magnitude more than they differ from each other.** The
split is irrelevant for accuracy here; only port fidelity is at stake, and the reference is
itself ambiguous, so there is nothing to chase.

Pipeline validated against r²SCAN-3c on two reactions, including the worst case:

| reaction | published | r²SCAN-3c | GFN-FF |
|---|---:|---:|---:|
| 35 | 228.2 | **228.1** | 300.1 (ppr) / 314.7 (cur) / 181.8 (xtb) |
| 22 | 706.2 | **704.2** | −150.0 (all three) |

Two contributing reasons, both structural: MB16-43 molecules are "mindless" random main-group
species whose bonding GFN-FF was never fitted for, and several are **open-shell radicals**
(structure 22 has 75 electrons, a doublet) which GFN-FF has no concept of at all. Same class
as case 4 (MOR41 reaction thermochemistry), one order of magnitude worse.

### 8. AL2X6 dimerisation comes out with the wrong SIGN in every GFN-FF
`AL2X6` is the second cluster where pprcht and xtb disagree (`al2me6`, 26.3 kcal/mol in the
repulsion term; curcuma matches pprcht there exactly). The set's own published reference is
the dimerisation energy `2 AlX3 -> Al2X6`, so the split can be arbitrated directly:

| reaction | published | r²SCAN-3c | pprcht | xtb | curcuma |
|---|---:|---:|---:|---:|---:|
| al2h6 <- 2 alh3 | 38.5 | **40.6** | −32.7 | −32.7 | −32.7 |
| al2f6 <- 2 alf3 | 51.6 | **52.0** | −2.4 | −2.4 | −5.2 |
| al2cl6 <- 2 alcl3 | 32.5 | **32.4** | −23.3 | −23.3 | −23.3 |
| al2me6 <- 2 alme3 | 23.1 | **24.7** | −8.9 | **−35.2** | −8.9 |

(positive = dimer bound; r²SCAN-3c reproduces the published values to 1-2 kcal/mol, which
validates the reaction pipeline.)

**Every GFN-FF variant gets the sign wrong**: it predicts the dimers unbound by 3-35 kcal/mol
where they are bound by 23-52, an error of 40-70 kcal/mol. The 3-centre-2-electron Al-X-Al
bridge is simply not in the model. The pprcht-vs-xtb split is therefore moot here too, though
pprcht (and with it curcuma) happens to be the closer of the two on `al2me6`: 32 kcal off
against xtb's 58.

Same conclusion as case 7 (MB16-43) and case 4 (MOR41): where the two references disagree,
they are both far enough from reality that the disagreement carries no information.

### 9. The pprcht-vs-xtb split sits almost entirely outside what GFN-FF can do

The whole GMTKN55 sweep was re-evaluated as REACTIONS rather than single points: each
subset's `.res` file is a `tmer2++` script that carries both the stoichiometry and the
published high-level reference value, so every reaction can be scored from the cached
single points. Pipeline checks: it reproduces the AL2X6 dimerisation numbers of entry 8
exactly, and r2SCAN-3c reproduces the published value on the three reactions run below
(0.3 / 3.2 / 16 kcal/mol).

**Where GFN-FF is usable, the two references are indistinguishable:**

| reaction class | n | MAD curcuma | MAD xtb | max split | split > 1 kcal |
|---|---:|---:|---:|---:|---:|
| pure conformers | 285 | 1.49 | 1.47 | 5.13 | 1 |
| non-covalent complexes | 239 | 9.41 | 9.41 | 0.01 | 0 |
| isomerisations | 102 | 28.10 | 28.12 | 8.38 | 2 |
| charged non-covalent | 63 | 33.81 | 33.78 | 1.03 | 4 |
| bond breaking / atomisation / open shell | 397 | 118.96 | 120.58 | ~170 | 39 |

GFN-FF is genuinely accurate only for conformers (1.5 kcal/mol), and there the two
implementations differ by more than 1 kcal/mol on exactly ONE of 285 reactions. For
non-covalent complexes they agree to 0.01 kcal/mol. The split lives in the last row.

**Where the split IS large, pprcht is usually the better one** — over all 541 evaluable
reactions, restricted to those where the two implementations disagree:

| split threshold | n | curcuma closer | xtb closer | mean split | mean own error |
|---|---:|---:|---:|---:|---:|
| > 1 kcal/mol | 42 | 21 | 21 | 24.0 | 228.5 |
| > 5 kcal/mol | 22 | 15 | 7 | 43.7 | 290.4 |
| > 20 kcal/mol | 11 | 10 | 1 | 75.4 | 404.2 |

**The decisive single case** is the largest split in the set, MB16-43 reaction 41
(`-2*[41] -16 H2 +4 BH3 +6 CH4 +F2 +2 NaH +2 AlH3 +2 S2`; structure 41 is a doublet and
S2 a triplet, so GFN-FF is doubly out of its depth):

| method | kcal/mol |
|---|---:|
| published (GMTKN55) | +160.29 |
| r2SCAN-3c | **+176.33** |
| curcuma = pprcht | +146.04 |
| xtb | **-23.04** |

pprcht is in the right range with the right sign; xtb has the wrong sign and is ~190
kcal/mol out. Two smaller checks, for contrast:

| reaction | published | r2SCAN-3c | curcuma | xtb |
|---|---:|---:|---:|---:|
| ISOL24 i11 (isomerisation) | +36.90 | +33.71 | +89.27 | +97.65 |
| ICONF N3P3H12 (conformer) | +12.16 | +11.88 | -8.00 | -2.87 |

The ICONF case is the one conformer where the split matters (5.1 kcal/mol) — and there
BOTH implementations get the sign wrong, xtb merely less badly. So the pattern is not
uniform; it is a tendency that only becomes clear at the extreme end.

**Verdict**: tracking pprcht rather than xtb is supported by the external references, most
clearly at the biggest divergences. But this is not where GFN-FF's error lives. Chasing
the remaining split further would buy nothing for any application the method is suited to,
and the numbers above are the reason MB16-43 and AL2X6 are treated as closed
(entries 7 and 8).

### 10. The bond charge factor `fqq` overflows to NaN for strongly ionic bonds

**curcuma deviates by default.** The reference writes the logistic naively
(`gfnff_ini.f90`, non-metal bond branch):

    qafac = qa(i)*qa(j)*70
    fqq   = 1 + qfacbm0 * exp(-15*qafac) / (1 + exp(-15*qafac))

For an ionic bond that overflows. `|qa_i * qa_j| > 0.675` already puts the exponent past
709, `exp` returns +Inf, and `Inf/(1+Inf)` is NaN — so the force constant, the bond energy
and the entire single point become NaN. GMTKN55 `PX13/hf_4_ts` and `hf_6_ts` (cyclic (HF)n
proton-transfer transition states with qa = +-1.007 on every atom) return **NaN from
pprcht AND from xtb**; the value the GMTKN55 harness records from xtb for them is the
angle term alone, i.e. junk.

curcuma clamps the logistic to its analytic limits outside `|t| <= 300`. The branch is
**bit-identical** wherever the reference produces a finite number — verified over all 2460
GMTKN55 structures that pprcht can evaluate: MAD 0.01230, max 26.9978, and the same
per-threshold counts before and after the change, with only the two NaN structures moving
from "curcuma has no energy" to "pprcht has no energy". No parametrisation was ever done
against a NaN, so this is a numerical accident and not a fitted quirk, which is why it is
the default rather than opt-in.

**It buys correctness, not accuracy.** The two structures now yield finite energies, and
the PX13 barriers they complete show what those energies are worth:

| (HF)n proton transfer | published | curcuma | xtb |
|---|---:|---:|---:|
| hf_2 | 42.3 | 66.8 | 66.8 |
| hf_3 | 20.7 | 137.6 | 137.6 |
| hf_4 | 14.7 | **223.1** | 404.3 (junk) |
| hf_5 | 14.6 | 220.0 | 220.0 |
| hf_6 | 16.6 | **293.2** | 609.7 (junk) |

**curcuma covers a case both reference implementations drop.** That is the point of the
guard: a strongly ionic bond no longer takes the whole single point down, so an optimiser,
an MD or a conformer search walks through such a geometry instead of aborting. The value it
returns is not accurate — the PX13 barriers are 3-18x too high, because GFN-FF cannot
describe a transition state where the bonding topology changes. Making those numbers right
is a parametrisation question and belongs to the react-gfnff work, not here.

**When does it actually fire?** The trigger is a BOND whose two topology charges multiply
to `qa_i * qa_j < -0.675`. `CURCUMA_BONDDUMP=1` now prints `qaprod=` per bond, so the
headroom of any system is measurable. Scanned over the reference sets:

| set | n | largest negative qa product | over 0.675 |
|---|---:|---:|---:|
| S30L-CI (host-guest, multi-fragment, explicit counterions) | 86 | 0.140 | 0 |
| ALKBDE10 (bonded ion pairs: LiF, NaCl, KF, CaO, ...) | 10 | 0.157 | 0 |
| IL16 / AHB21 / CHB6 / DIPCS10 / SIE4x4 / G21EA / PX13 | 176 | 1.014 | 2 |

So it is NOT "ionic system" or "multi-fragment" that does it — GFN-FF's topology charges
stay modest there (LiF reaches only qa = +-0.32). It takes a strongly polar bond in a
SYMMETRIC BRIDGING arrangement: the (HF)n proton-transfer rings put qa = +-1.007 on every
atom because each hydrogen sits midway between two fluorines. `hf_5_ts` (0.578) and
`AHB21/3` (0.544) are the closest non-overflowing cases, at about 80 % of the threshold.

That geometry — a hydrogen or an ion halfway between two acceptors — is exactly what a
**reactive** run walks through, which is why this guard matters more for react-gfnff than
for any static benchmark.

**A harness bug found on the way.** `xtb` prints `TOTAL ENERGY NaN Eh` for these two
structures but still prints finite values for the individual terms above it, and
`scripts/gmtkn55_compare.py`'s last-resort parser scanned every line containing "energy"
and took the first number followed by "Eh" — the ANGLE energy. So the comparison recorded
`PX13/hf_4_ts` from xtb as -0.000479853103 Eh, a fabricated number, and the two "xtb"
columns of the table above (404.3 and 609.7) came from it. The parser now detects NaN and
reports a failure instead. Anything that reads an external code's output needs to fail
loudly when that code fails; a fallback that keeps looking until it finds *a* number will
eventually find the wrong one.

**What the whole port campaign bought, honestly.** The reaction-level numbers of entry 9
are the answer: over 285 conformer reactions curcuma sits at MAD 1.49 kcal/mol and xtb at
1.47; over 239 non-covalent complexes both are at 9.41. curcuma, pprcht and xtb are
indistinguishable in accuracy. The port fixes moved curcuma from *a wrong implementation*
of GFN-FF (up to 500 kcal/mol on a single structure) to *a correct* one, which is worth
doing because nothing downstream — MD, conformer search, optimisation — can be reasoned
about otherwise. It did not, and could not, make GFN-FF more accurate. Any real accuracy
gain has to come from the deliberate deviations collected in this file.

### 12. GFN-FF energies depend on the atom numbering
A physical energy must be invariant under relabelling of the atoms. Measured (Sep 2026) by
running every MOR41 + GMTKN55 structure in its original order plus three random
permutations: **911 of 2557 structures change**, 698 of them by more than 0.01 kcal/mol.
**pprcht shows the same spreads** (AHB21/21: 239.353 kcal/mol in both codes), and with entry
11's switch curcuma matches pprcht in every order on a 65-structure sample — so this is the
reference's behaviour, faithfully ported, not a curcuma slip. Classified by the term that
carries the spread (curcuma default, spread = max − min over the four orders):

| class | term | n | max (kcal/mol) | mechanism |
|---|---|---:|---:|---|
| charged | Coulomb | 89 | 237 | net charge goes to the fragment that contains atom 1 (Known Issue #13: the both-placements trial is dead code in the reference) |
| charged | bond | 5 | 64 | not traced |
| neutral | Coulomb | 492 | 1.3 | nitrogen dgam tests the compact pi list `piadr(i)` (index cutoff), pprcht and xtb; verified on caffeine/complex (Nov 2026), switch `dgam_pi_membership` |
| neutral | inversion | 106 | 9.9 | pprcht's `ssort` stops early, so the distance sort of the three neighbours fails for some orders; xtb's sort is correct; **fixed by default since Nov 24, 2026** (`inversion_sort_xtb` true, `false` = pprcht) |
| neutral | bond | 2 | 19.6 | MB16-43 only, not traced |

Examples: `ICONF/N3P3H12_1` 7.8, `RSE43/P25` 4.3, `BHPERI/04ts` 2.4 kcal/mol, all inversion.
**What a fix needs**: each mechanism has to be made order-independent, and for most of them the
choice of the invariant value is not free — symmetrising the inversion term or placing the
charge by a physical rule changes energies in the ORIGINAL order too, i.e. against what the
parameters were fitted on. Nov 2026: mechanisms, source comparison and the two opt-in switches in
[GFNFF_ORDER_DEPENDENCE.md](GFNFF_ORDER_DEPENDENCE.md). That needs an external verdict (r²SCAN-3c on the affected
structures) before it can become a default. The charge placement is the largest and the
clearest: which fragment carries an ion's charge must follow the chemistry, not the input
file. Status: **open, measured, mechanisms partly identified.**
**Inversion row, Oct 2026**: mechanism confirmed (ssort early exit, hub + ll channel; sensitive even
to the last bits of the coordinates — `ICONF/N3P3H12_1` 7.84 kcal/mol is real). Two opt-in fixes,
`-gfnff.inversion_role_rule sorted|orbit`, with an r2SCAN-3c comparison on 25 reactions: `sorted`
leans weakly closer, `orbit` neutral and the only smooth one. Default unchanged, operator's call —
[GFNFF_INVERSION_ROLE_RULE.md](GFNFF_INVERSION_ROLE_RULE.md), `test_cases/revgfnff/_log/INVERSION_ORDER_STATUS.md`.
file. **Nov 24, 2026 (operator decision)**: `inversion_sort_xtb` defaults to true (xtb; the pprcht
`ssort` is a method error of the reference implementation, Known Issue #34 d); verdict: GMTKN55 MAD
-0.022 kcal/mol (95 % interval -0.058 .. +0.005, n = 1505 reactions), r2SCAN-3c at the GFN-FF optima
-1.44 +- 0.79 kcal/mol (n = 16, carried by 3 structures), no energy jumps at distance ties
([GFNFF_ORDER_DEPENDENCE.md](GFNFF_ORDER_DEPENDENCE.md)). `dgam_pi_membership` stays false (both
references, no measurable accuracy effect). Status: **inversion part closed; neutral Coulomb (dgam),
charged multi-fragment Coulomb and the MB16-43 / WATER27 bond spreads open.**

### 13. Three-body (ATM) dispersion is absent from GFN-FF
GFN-FF's dispersion is pairwise (`gfnff_gdisp0.f90` `d3_gradient`); D4 proper carries an
Axilrod-Teller-Muto term with s9 = 1. curcuma had carried a D4 ATM term restricted to BONDED
i-j-k triples since Dec 2025 (`e529b740`, imported with the generic D3/D4 ATM). That variant is
physically empty: the zero damping (alp = 14, r0 ≈ 7 Bohr) suppresses exactly the bonded
triples it lists, and the term never exceeded 0.025 kcal/mol over MOR41 + GMTKN55 — while
removing it halved the per-structure MAD against pprcht (0.00014 → 0.00007 kcal/mol,
58 → 8 structures above 0.001). It is now off (`-gfnff.dispersion_atm true` restores it).
A **real** ATM term over all triples within a cutoff is a candidate for rev-gfnff, most
relevant for large dispersion-bound complexes (S30L), but GFN-FF was fitted without any
three-body dispersion, so adding it means refitting the dispersion scaling against an external
reference. Status: **candidate, no external verdict yet.**

## What react-gfnff needs from a refit

The reactive topology mode ([GFNFF_REACT_TOPOLOGY.md](GFNFF_REACT_TOPOLOGY.md)) works, and
`reactff2` is where it is developed. It reaches a running bond-forming, bond-breaking MD
through **empirical filters standing in for missing physics**, each of them switchable and
each of them documented there as such. Those filters are the shopping list for a refit: an
entry below is not a bug to fix in the port, it is a place where the functional form or its
parameters have to change before the stopgap can go.

These entries are **not** externally arbitrated the way entries 1-10 are. They are known
gaps rather than measured deviations, and they are marked as such so nobody quotes a number
from here that has not been measured.

### 14. A topology change is a step in the potential energy

Rebuilding the bond list regenerates every bonded term, the repulsion partition and the EEQ
constraints at once, so the energy jumps: measured H + H → H₂, about −450 kJ/mol arriving in
a single step; a break at the default factor returns +21 to +34 kJ/mol. `dE_jump` records it
per event. The consequence is that the mode is **NVT-only** — a thermostat has to absorb the
jumps, and NVE drifts at every event.

Everything else on this list follows from this one. A refit target that removes it: bonded
terms whose contribution goes smoothly to zero over the formation/break window, so the two
topologies agree in energy where they are exchanged, and the 3-/4-body damping that already
switches semi-smoothly is joined by the repulsion re-partition. That is a change of
functional form, and the parameters were fitted for a fixed topology, so it cannot be done
by re-tuning alone.

### 15. The formation and break radii are geometric factors, not energetics

Formation is optimistic (1.6 × the covalent sum) because the non-bonded repulsion wall
limits the capture radius; retention is conservative (2.6) because the Gaussian well of the
bond term decays slowly, so that breaking removes only ~20-35 kJ/mol of residual well
instead of ~480. Both numbers are chosen for the behaviour they produce, not derived.

The refit target is the per-pair, energy-based criterion already named as an open refinement
there: remove a bond where **its own** well has decayed past a threshold. That needs the
bond term's depth and width to be trustworthy far from equilibrium, which is exactly where
GFN-FF was never fitted — see entry 6 for the same problem at a transition state.

### 16. The valence cap is a rule where an energy belongs

A new bond forms only while both partners' used valence (Σ bond orders, σ = 1 plus the
Hückel π order) stays within the element valence plus one exchange slot. Without it a hot,
confined system over-bonds into a cluster whose energy eventually turns NaN. The caps
(H/F/halogens 1+1, O 2+1, N 3+1, B 3+1, C 4+1, hypervalence-capable and metals 6) are
chemical common sense, not a fit.

A refit replaces the rule with an **over-coordination energy** rising beyond the element
valence (ReaxFF-style). Its shape and offset are what the QM reference has to supply:
deliberately hyper-coordinated species, computed at a level that resolves the penalty. That
is a genuine parametrisation task and the clearest candidate for "QM-learned" in this file.

### 17. The refractory period hides an energy pump

A pair whose bond broke may not re-form for 10 scans (~25 fs). Without it the form/break
cycle pumps the recombination energy through the thermostat repeatedly: measured for
N₂ + 3 H₂ at 3500 K in a 3.5 Å wall over 20 ps, 301 events without cap and refractory
against 35 with, and a NaN in the first case.

This is a timer compensating for entry 14. With a continuous energy at the exchange point
there is nothing to pump and the refractory period has no work left to do. It is listed
separately because it is the cheapest test of whether a refit succeeded: if the refractory
period can be set to zero without the event count exploding, the discontinuity is gone.

### 18. There is no reference data for the reactions this is aimed at

GFN-FF is not parametrised for transition states, and entry 6 measures the angle term at ~⅓
of the correct stiffness at an SN2 saddle. A reactive force field is judged on barriers and
paths, so a refit needs reference paths, not just reference minima: NEB or comparable at
GFN2-xTB or higher for the target reactions. The current target is ammonia synthesis
(N₂ + 3 H₂); Miller-Urey-type chemistry is the candidate after it.

Until such a set exists, the react mode demonstrates machinery rather than energetics, and
the documentation says so in those words. Producing that set is the prerequisite for every
entry above, because none of them can be shown to have improved anything without it.

**Status (Sep 11, 2026):** the data basis was taken stock of in
[REV_GFNFF_DATA_BASIS.md](REV_GFNFF_DATA_BASIS.md) — 194 barriers with published references
are on disk and decomposed per term (the bond term carries the barrier error), the react
baseline is re-measured with correct forces, and the reference campaign (dissociation curves,
NEB-TS paths, hyper-coordinated species, all r2SCAN-3c) is WP2 of
[REV_GFNFF_ROADMAP.md](REV_GFNFF_ROADMAP.md).
## Diagnostic switches (no deviation by default)

### 19. `hb_scale` (diagnostic switch)

`-gfnff.hb_scale s` (PARAM, default 1.0 = reference; added Nov 8, 2026, 🤖 AI-generated, ⚙️ machine-tested) multiplies the
hydrogen-bond term by `s`: E_HB of all four cases and its per-case split, the HB gradient rows, the HB virial component
and the recorded per-triple energies (`FFWorkspace::calcHydrogenBondsScaled`: the unchanged kernel runs, then its
contribution to the partition accumulator is multiplied). **Not scaled**: the HB detection (same triples, the
`hb_min_pair_energy_eh` filter sees the unscaled E_HB), the HB-CN modulation of the X-H bond strength (`calcBonds`, part
of the bond energy: 3.4e-4 Eh in a water dimer, i.e. 0.21 kcal/mol of 'H-bond strength' that `hb_scale` does not touch),
halogen bonds. The EEQ charges do not depend on the HB term (bitwise equal for every `s`, ctest `gfnff_hb_scale`).
Purpose: sensitivity of the periodic water density on the H-bond strength; it is not a reparametrisation.
- `s = 1.0` runs the former kernel (no changed expression): -sp energy and `-dump_gradient` md5 bitwise on 7 structures x 1/4 threads.
- CPU only: with `-gpu` and `s != 1` the run falls back to the CPU (counted, `-gpu_strict` stops; `createNativeGfnff`).
  The branch is not run-tested: no plugin of ABI version 5 was built (the ABI rose to 5 with `FFWorkspace::m_hb_scale`).
- ctest `gfnff_hb_scale`: E_HB(s) = s E_HB(1) to 1e-12 (s = 0, 0.5, 1.5, 2; dimer, 20-water cluster, sparse box, cluster
  in a cell), other terms and charges bitwise unchanged, FD gradient (Richardson, 1e-6) and FD virial (1e-6) at s = 1.5.
- `hb_scale 0` vs `hbond false`: equal except the bond term (the HB-CN modulation stays with `hb_scale 0`) and XB
  (`hbond false` also drops halogen bonds).
- Gas-phase cost (water dimer, both partners optimised with the same `s`; monomer unaffected): E_bind = -5.74 / -6.36 /
  -6.67 / -7.14 / -7.92 / -9.50 kcal/mol for s = 0.8 / 1.0 / 1.1 / 1.25 / 1.5 / 2.0 (R_OO 2.942 -> 2.927 A). The
  reference binding energy of the water dimer (about -5 kcal/mol, from memory) is still to be sourced.

**Term-scale diagnostic switches** (Nov 9, 2026, 🤖 AI-generated, ⚙️ machine-tested; same scheme as `hb_scale`): `-gfnff.repulsion_scale s`
(bonded and non-bonded repulsion), `-gfnff.dispersion_scale s` (D4/D3 pair term with its dC6/dCN force and, with a cell, the
homogeneous tail: E6 and E8, its dE/dCN, `virial.disp_tail` and the `pressure_lrc` component `tail_lrc`; works without a cell too;
ATM and BATM are **not** scaled) and `-gfnff.coulomb_scale s` (the whole electrostatic component, i.e. the functional the EEQ
minimises: pair term or Ewald real/reciprocal, self term -q chi + q^2/2 (gam + sqrt(2/pi)/sqrt(alp)), Ewald self, background and
Gaussian background, TERM 1b chi(CN) chain rule, their virial parts). Default 1.0 = reference; `FFWorkspace::calcTermScaled` runs
the unchanged kernel and multiplies its accumulator contribution (energy, gradient rows, gradient component, dE/dCN, virial);
the tail is scaled in `setDispersionTail`, the Coulomb self/background/TERM 1b in `postProcess`. Purpose: which term sets the
first shell of the liquid (entry 20; `hb_scale` does not move the g_OO position or the coordination number).
- EEQ charges: unchanged by `coulomb_scale` (bitwise, ctest): s E_EEQ(q) has the same constrained minimum, so the fixed-charge
  gradient times s is still the full gradient (Hellmann-Feynman). Checked: FD of the total energy with charges solved anew at
  s = 1.5 agrees with the analytic gradient to 1.4e-11 / 1.6e-10 / 1.1e-10 Eh/A (dimer, 20-water cluster, cluster in a cell);
  the charge response plays no role. Refused with an implicit solvent (the charges then minimise E_coul + E_Born).
- `s = 1.0` runs the former code (dispatch `if (s != 1.0)` before it, no changed expression): -sp energy (16 digits) and
  `-dump_gradient` md5 identical to the V-LRC binary on 7 structures x 1/4 threads (14/14, also with the three flags given as 1.0);
  100-step NPT MD of the 432-water box identical (restart JSON md5, trajectory coordinates and table).
- ctest `gfnff_term_scale` (195 checks, 18 s): E_term(s) = s E_term(1) to 1e-12 (s = 0, 0.5, 1.5; dimer, 20-water cluster, cluster
  in a cell with Ewald), dispersion pair/tail/E6/E8 and bonded/non-bonded repulsion separately, other terms and charges bitwise;
  FD gradient (Richardson <= 1e-8 Eh/A, measured <= 1.6e-10) at s = 1.5; virial Xi_term(1.5) = 1.5 Xi_term(1) (1e-12), FD gate of
  term and model total (1e-6, measured <= 1.6e-8), `dispersion_scale` with `pressure_lrc` true and false (tail_lrc scales, model
  components bitwise equal). The other virial components agree to <= 2.3e-13 relative, not bitwise: the HB kernel (after the
  scaled ones) extracts its virial from differences of the accumulated gradient rows, whose base value changes (energies and
  gradients of the other terms stay bitwise).
- CPU only: with `-gpu` and any factor != 1 the run falls back to the CPU (counted; `createNativeGfnff`); not run-tested (no
  plugin of ABI 7 built). `FFWorkspace::evaluateEwaldCoulomb` (GPU hybrid seam) does not apply `coulomb_scale`.

### 20. Liquid water: density +2.5 % to +2.8 %, weakly tetrahedral structure, gas-phase dimer overbound (candidate, reference values still to be sourced)

Source: the water-density experiment of Nov 2026 (`/m2scratch/conrad/Projekte/2026/GFN-FF-Wasser/`, plan, criteria and all
runs there; curcuma `feature/bulk` 1fd0ba15, 🤖 AI-generated, ⚙️ machine-tested, **not** human production tested). This is
a **candidate** entry: the experimental and high-level reference numbers below are from memory and must be sourced before
this counts as "reference demonstrably wrong".
- NPT (Berendsen and C-rescale, 298 K, 1 bar, periodic boxes of 432 to 3456 H2O, Ewald, 13 matrix runs): density 1.0215 to
  1.0247 g/cm^3 depending on the analysis window (scatter between runs 0.003), i.e. +2.5 % to +2.8 % against 0.997 (memory).
  No run satisfies the strict equilibrium criterion K7 reliably (3 of 20 in the 40 ps window): about 1 % systematic uncertainty.
- Structure (boxes): g_OO first maximum 2.92 A, height 2.97 (experiment about 2.8 A, 2.75 to 2.8), first minimum 3.83 to
  3.93 A (experiment about 3.3 to 3.4 A), coordination number to the minimum 7.6 to 8.0 (about 4.5), 3.63 H-bonds per molecule
  (criterion O...O < 3.5 A, angle < 30 deg). Reading: a denser, less tetrahedral liquid (hypothesis, not tested by an order parameter).
- Gas phase: water dimer E_bind = -6.36 kcal/mol, R_OO = 2.938 A (reference about -5 kcal/mol and 2.91 A, memory): already
  overbound at `hb_scale 1`. Scaling the H-bond term (entry 19) therefore worsens the gas phase for s > 1; the liquid sensitivity
  series (s = 0.8 to 2.0) is running and will be added here.
- Ruled out as the cause of the 2.8 %: cutoffs (D4 radii frozen per box 21 to 42 Bohr: at most 0.3 %), the HB/XB list refresh
  interval (entry 21: +0.16 %, 1.3 sigma), box size in the first window, barostat type.
- Droplets (no periodic boundary, soft wall): central density 1.055 to 1.08 g/cm^3, consistent with the Laplace pressure of a
  real water droplet (700 to 1200 bar for R = 19 to 12 A, gamma = 72 mN/m from memory) on top of the box density; **not** an
  extra defect. Pressure series of the box (P10): kappa_T(GFN-FF) = 6.3e-5 +- 0.4e-5 1/bar (water about 4.5e-5, memory), curve not smooth; Laplace inversion of the 12
  droplet runs gives gamma = 54 +- 10 mN/m (water 72, memory; 512 and 1024 H2O: 56, equal within 1.3 %; 256 H2O: 42 +- 17; the pre-registered 20 % agreement over all three sizes is not met).
  Do not compare droplet and box densities directly.

### 21. HB/XB candidate lists make the potential-energy surface discontinuous at liquid density (candidate)

NVE energy drift of 432 H2O at liquid density with the default list handling (forced rebuild every 10 calls,
`hb_min_pair_energy_eh` 1e-9): -6.9e-4 Eh/ps (6 runs, all between -7.4e-4 and -6.4e-4); with a rebuild every call and no
energy filter (`-hb_update_force_every 1 -hb_min_pair_energy_eh 0`): -2.6e-5 Eh/ps (4 runs, -1.25e-4 to +2.2e-5): a factor
of about 25. The thermostat/barostat hide the sink; density (+0.16 %, 1.3 sigma) and structure did not change measurably.
The reference also rebuilds its lists only by a displacement trigger (a known flaw: the trigger is off by sqrt(natoms),
`shouldUpdateHBXB`), so the same discontinuity is expected there. A smooth H-bond term without a candidate-list threshold
(or a list that is exact by construction) would remove it; the extra cost per step of the exact list is not quantified here.
Detail: `docs/WP-PERIODIC-NONBONDED.md` D1 and the plan of the experiment folder (P7).

- Liquid sensitivity (Nov 8, 2026, box of 432 H2O, NPT 298 K 1 bar, 2 runs per s, 6 runs at s = 1): density 1.003 / 1.022 / 1.031 / 1.028 / 1.066 / 1.053 g/cm^3 for
  s = 0.8 / 1.0 / 1.1 / 1.25 / 1.5 / 2.0 (scatter between runs 0.002 to 0.005): the density **rises** with the H-bond strength (about +0.1 per unit s),
  the direct attraction outweighs the opening of the network. First g_OO maximum height 2.79 / 2.99 / 3.07 / 3.22 / 3.38 / 3.85 (experiment
  2.75 to 2.8, memory); its position (2.89 to 2.93 A) and the coordination number (6.6 to 7.6) hardly change. s = 0.8 gives the density
  closest to the experiment (0.997, memory) and, in the gas phase, the dimer closest to the reference (-5.74 against about -5 kcal/mol): both point to s < 1.
  Not tested: any other observable (WATER27, S66 H-bond subset, ion-water clusters); the HB parameters of GFN-FF were fitted
  against broad sets, so s < 1 may cost accuracy elsewhere. Linear extrapolation of the density crosses 0.997 near s = 0.74 (an extrapolation).

- Reference data test of `hb_scale` (Nov 9, 2026; GMTKN55 geometries and reference energies from the local ORCA 6 dataset files, 14 subsets, 402 reactions,
  s = 1.1 / 1.0 / 0.9 / 0.8 / 0.7, single points on the data-set geometries; WTMAD-2 not computed, weights not in the files; `05_referenztest/` of the
  experiment folder): controls without H-bonds (ADIM6, RG18, ACONF, DARC) are bitwise equal for every s. MAD in kcal/mol, s = 1.0 -> 0.8: WATER27 21.4 -> 25.8,
  AHB21 10.3 -> 10.7, CARBHB12 3.30 -> 3.49, BUT14DIOL 1.15 -> 1.39, S66 0.81 -> 0.85, HEAVY28 0.77 -> 0.81, IL16 71.6 -> 71.7; better only SCONF
  2.24 -> 1.93 and Amino20x4 1.59 -> 1.54. All sets except WATER27 pooled (n = 375): 9.634 -> 9.688. Neutral water clusters, GFN-FF-relaxed
  (14 clusters, MAD): s = 1.0 3.85, s = 0.8 11.56, s = 1.1 2.24 (best); dimer overbound (+1.39 at s = 1, +0.77 at s = 0.8), from the trimer
  on **underbound** (20-mers -2.5 to -13.7 at s = 1, -21.1 to -32.1 at s = 0.8; single points on the data-set geometries -24 to -33 at s = 1). Ion clusters: 10
  of 11 with H3O+ or OH- get 1.0 to 4.5 kcal/mol worse at s = 0.8. Reading: the better liquid density and dimer at s = 0.8 are not
  better physics but a compensation; the pattern "dimer overbound, larger clusters underbound" points to **missing cooperativity** (hypothesis,
  not tested) rather than a wrong global H-bond strength. The liquid wants s < 1 (density, peak height), the gas-phase clusters want s > 1: a single factor cannot fix both.
- Side finding: the default `frag_charge_model` changed since Sep 2026; H3O+(H2O)2 binding energy -42.2 kcal/mol with the default (ensemble) and +63.5 with
  `-gfnff.frag_charge_model reference` (reproduces the magnitude of the September WATER27 run); the charged WATER27 rows of `reactions_cur_gfnff.csv` (Sep) are
  reference-model values.

- Term sensitivity of the liquid (Nov 9, 2026; box of 432 H2O, NPT 298 K 1 bar, 2 to 3 runs per setting, `repulsion_scale`, `dispersion_scale`, `coulomb_scale`): density per unit
  scale factor -0.5 (repulsion), +0.32 (dispersion), +0.19 (Coulomb), +0.09 (H-bond, entry 19). The first g_OO maximum follows the density (2.886 / 2.945 A at repulsion 0.9 / 1.1, density
  1.087 / 0.983), not the individual term; dispersion and Coulomb leave the position at 2.91 to 2.93 A. The coordination number to the first minimum (6.7 to 8.9) follows the density, the
  minimum stays at 3.7 to 3.9 A (experiment 3.3 A, memory): the missing gap between first and second shell is not a matter of one energy scale. n is small, the scatter of the baseline
  (0.012 g/cm^3 between three runs) is large, no orientational order parameter was computed: candidate evidence for missing angular (tetrahedral) coupling, not a result.

### 22. Missing hydrogen-bond cooperativity: `hb_cooperativity` / `hb_anticooperativity` (rev-gfnff candidate, Nov 10, 2026)

🤖 AI-generated, ⚙️ machine-tested, default 0 / 0 = reference; detail and acceptance in
[REV_GFNFF_HB_COOPERATIVITY.md](REV_GFNFF_HB_COOPERATIVITY.md). Diagnosis (MBE of 9 WATER27 clusters at r2SCAN-3c,
frozen dataset geometries, one geometry each): GFN-FF has 18 to 25 % of the three-body energy (E3 r2SCAN-3c / gfnff:
trimer -2.60 / -0.48, pentamer -9.66 / -2.35, prism -8.16 / -1.60, octamer d2d -14.37 / -2.86 kcal/mol); the missing
many-body part is the largest error of every cluster from the trimer on; the HB term is pairwise by construction
(topology charges), only the EEQ Coulomb response is non-additive. Two-body errors remain with both signs (-3.8 to
+7.0). The liquid (one 432-water frame) is underbound by about 1.6 kcal/mol per molecule (Delta H_vap 8.9 vs 10.52,
experiment from memory). Term: each donor-bonded triple times 1 + c S - a T (S = other bonds the donor accepts plus
the acceptor donates, T = other bonds the donor donates plus the acceptor accepts, erf counts). Fit to the MBE deficit
over 9 clusters: c = 0.30, a = 0.31, rms 0.43 kcal/mol (S alone: rms 2.21); predicts -1.76 kcal/mol per molecule for
the liquid frame. GMTKN55 subsets at c 0.30 / a 0.33: WATER27 MAD 21.4 -> 18.3, SCONF 2.24 -> 2.79 (worse), S66 /
AHB21 / CARBHB12 / PCONF21 +0.03 to +0.16, BUT14DIOL / Amino20x4 / IL16 / HEAVY28 unchanged. Hypothesis test:
"missing cooperativity" is confirmed as the dominant error (what would have refuted it: GFN-FF E3 equal to the
reference E3 - it is 4 to 5 times too small); "missing angular form" is a second, two-body effect, measured by rigid
dimer scans against r2SCAN-3c (n = 1 geometry per point): the donor O-H...O bend is 1.1 to 2 kcal/mol too steep at
30 deg (E_HB gone by 30 deg) and the acceptor out-of-plane flap has its minimum 30 to 45 deg off (error -1.6 at
+45 deg; no lone-pair direction for a case-2 O); the in-plane rotation is right in shape; the O...O curve is 0.7 to
0.8 too deep at 2.8 to 3.0 A and 0.6 too repulsive at 2.5 A. Open: an angular form for the case-2 acceptor and a
softer donor bend (two-body, not a scale factor). Liquid probe (n = 1, protocol of entry #20: 432 H2O from the
equilibrated gfnff box A2_box432_s1, 20 ps NPT Berendsen + 20 ps production, CSVR, 0.5 fs, c = 0.30, a = 0.33, K7
failed on the Epot and T trends like most runs of #20): density 1.022 -> 0.978 g/cm^3 (+2.5 % -> -1.9 % against 0.997),
g_OO first minimum 3.83 -> 3.28 A (experiment 3.3 to 3.4), coordination number to the minimum 7.85 -> 4.68 (4.3 to
4.5), first maximum 2.915 -> 2.911 A with height 2.99 -> 3.66 (experiment about 2.8, from memory: now too high),
H-bonds per molecule 3.63 -> 3.93, <q> 0.542 -> 0.661 +- 0.002 (the 21 scaled variants of #20 never left 0.52 to
0.58), <E_pot> per molecule -3.7 kcal/mol lower (predicted -1.8 at the frozen gfnff frame: the liquid reorganises
into the cooperative motifs), i.e. Delta H_vap about 12.6 against 10.52: the structural defect of #20 (interstitial
non-bonded neighbours) is removed, the strength fitted to the clusters overshoots in the liquid (density -1.9 %,
energy +2 kcal/mol per molecule, peak too high). Open: whether a smaller (c, a) or the two-body angular fix brings
clusters and liquid together without a liquid-fitted factor; the operator decides on the revgfnff default.

Replication and same-protocol baseline (Nov 10, 2026, 6 runs, 432 H2O, 20 ps NPT + 20 ps production, means over the last 10 ps;
K7 met in 1 of 6; densities against 0.99705): switch off (c = a = 0) n = 1: 1.0095 g/cm^3 (+1.2 %), g_OO minimum 3.925 A,
coordination 8.11, <q> 0.549, dEpot -9.18 kcal/mol (Delta H_vap about 8.9); option B (c 0.15 / a 0.16) n = 3: 0.9772 / 0.9751 /
0.9879 (mean 0.9801, -1.7 %, range 0.013), minimum 3.375 / 3.475 / 3.575 A, coordination 5.07 / 5.40 / 5.90, <q> 0.62,
dEpot -11.14 (Delta H_vap about 10.8); option A (c 0.30 / a 0.33) n = 2: 0.9758 / 0.9711 (mean 0.9734, -2.4 %), minimum 3.325 A,
coordination 4.79, <q> 0.660, dEpot -12.89 (Delta H_vap about 12.6). Corrections to the n = 1 paragraph above: (i) the
'+2.5 % -> -1.9 %' compared A with the matrix baseline of #20 (1.0215 to 1.0247); in this protocol the switched-off run gives
1.0095, so the baseline differs by 1.2 % between protocols (not explained: merged binary, shorter equilibration and the new
default pressure_lrc are candidates) and the effect of the term on the density is -0.034 (A) / -0.029 (B), not -0.046;
(ii) the density barely depends on the strength between B and A (0.980 vs 0.973) while structure and energy do: B's first
minimum is flat and its location and the coordination number are poorly determined (spread 0.2 A / 0.8). Reading (hypothesis,
not tested): the energy of B is near the experiment (+0.3 kcal/mol, secondary memory value) but the density is still 1.7 %
low; a weaker term (c about 0.07) would interpolate the density to about 0.995 and Delta H_vap to about 9.9 but not the
structure (linear interpolation of three means, n = 1 baseline). Gas phase (WATER27 clusters, error of the binding energy
against r2SCAN-3c, median |error| / mean): off 6.77 / +8.26, B 3.46 / +4.50, A 3.10 / +0.84 kcal/mol; the dimer is unchanged.

**Round 2 (Nov 10, 2026): adjacent-pair term `hb_coop_term`, own component like ATM, on by default in `revgfnff`, off and
bitwise in `gfnff`** ([REV_GFNFF_HB_COOPERATIVITY.md](REV_GFNFF_HB_COOPERATIVITY.md)): E = k_motif F F (L L)^m over pairs
of H-bonds sharing a molecule (chain / double donor / double acceptor; F = erf count x exp(-beta (r - 1.9 A)), L =
linearity), no angle factor at the shared molecule because the r2SCAN-3c three-body energy of a chain trimer is
independent of that angle (9-point scan, -0.52 to -0.59 kcal/mol from 75 to 180 deg). Fit to the many-body deficit of
98 r2SCAN-3c geometries (dataset clusters, thermal snapshots n = 3-6, chain): k_seq -1.10, k_dd +0.05, k_aa +2.34,
beta 1 /A, m 1; train rms 0.56, leave-one-family-out test 0.61 kcal/mol (round-1 factor refit: 1.15 / 1.25; its
dataset-fitted values 2.6 on the thermal geometries); octamer d2d snapshots (test only, n = 5): 0.81 against 5.2 (A)
and 2.8 (B). Liquid test (3 seeds each): structure repaired like round 1 (g_OO minimum 3.29 A, coordination 4.8, <q>
0.64) but density unchanged, 1.023 +- 0.011 (off: 1.023 +- 0.010, n = 4): the +2.6 % density excess is a two-body
problem, not cooperativity. GMTKN55 HB subsets within 0.02 except WATER27 21.4 -> 18.8 (better) and SCONF 2.24 -> 3.07
(worse). SCONF fix (Nov 10): strength weighting (s_t s_t')^1, s = raw topology-charge HB prefactor relative to water, capped at 1: SCONF 1.32 -> 1.39 (limit +0.2 met), WATER27 27.0, PCONF21 2.03 (= off), other conformer sets unchanged, water bitwise to 1e-15; liquid with the final defaults (n = 3): density 1.007 +- 0.004, g_OO minimum 3.3 A, coordination 4.8, <q> 0.655; thermal-cluster overbinding untouched (two-body). Open: two-body O...O curve and angular form (#20), non-water donors/acceptors.

### 24. revgfnff monomer deformation: the mg3 well puts the water O-H minimum at 0.919 A (Nov 11, 2026, measurement, no change)

🤖 AI-measured, ⚙️ machine-tested; binary 811d3156, r2SCAN-3c references (ORCA 6.0.0), scratchpad r5/ (scan/, revmd/, permol.json).
Finding confirmed: on the 600 water monomers of the 98 gfnff-MD cluster snapshots revgfnff's monomer deformation
energy E1 is +1.46 kcal/mol per molecule above r2SCAN-3c (median +1.45, max +4.84; gfnff -0.30; per cluster +8.96 with
n = 3..20 giving +4.1 to +28.1, i.e. +1.3 to +1.7 per molecule at every size). It grows with the longest O-H: 0.94-0.97 A
0.0, 0.97-0.99 +1.35, 0.99-1.01 +2.26, 1.01-1.03 +3.3 (n = 92/332/150/22); the bend plays no role (all well forms
share one bend curve).
Cause (scans of the isolated monomer, r2SCAN-3c r_min 0.962 A, k_sym 2493, k_asym 1264 kcal/mol/A^2): the default well
form `mg3` (and `mg2`) has the water O-H minimum at 0.919 A (-0.043) with k 2744 / 1373 (+10 %): E(1.00 A) 7.98 / 3.98
against 1.63 / 0.83; `gauss` 0.973 (k -23 %), `mg` 0.967 (k +1 %, best), gfnff 0.971 (k -17 %). Ammonia N-H: mg3 0.999
against 1.016 (-0.017), gfnff 1.006, the bend again identical for all forms. The shift comes from the H-O row of
`rev_well_table_v2.h`: dr0 = -0.138 A, ca = 1.22, fit rms 3.03 (H-N: dr0 +0.001, rms 0.45); the stage-3a notes
(REV_GFNFF_STAGE3A.md 2.3) record the 0.9179 A water O-H and say dr0 was re-solved against the relaxed bond length,
but the shipped table still gives 0.918 A. Not involved: valence share, E_over, bond weight (switching each off leaves
the scan bit-identical).
Consequence: in revgfnff's own MD (10 clusters, 200 K, 144 monomers) the O-H sits at 0.929 A mean, which r2SCAN-3c
scores as 3.93 kcal/mol deformation per molecule while revgfnff gives -0.77 (error -4.70; gfnff +0.68 on the same
geometries). Thermal amplitude (classical, 300 K, asymmetric stretch sqrt(kT/k)): reference 0.022 A, mg3 0.021, gfnff
0.024: the amplitude is right, the position is 2 sigma off. A gfnff-equilibrated box therefore carries -112 000 bar
under revgfnff (every O-H wants to contract), a transient of the first femtoseconds, not a steady-state pressure error.
Liquid cost (estimate from the dimer, no run): with all O-H at 0.918 A the dimer H-bond term is 9.5 % weaker and the
revgfnff binding 0.5 kcal/mol stronger (-5.12 -> -5.68; gfnff -5.91 -> -5.74), i.e. up to about +-1 kcal/mol per
molecule and, by the hb_scale sensitivity of #20, of order +-1 % density; sign not established.
Measured switch: `-gfnff.rev_well_form mg` gives E1 error -0.17 per monomer (n = 600; gauss -0.37, mg3 +1.46) and the
best stretch curve; its cost elsewhere is the stage-3a class-A harness (mg 22.2 against mg3 13.2 rms, STAGE3A 2.3).
Proposal for the operator (not implemented): re-solve dr0 of the H-O (and C-H) rows against the relaxed bond length as
the notes intend, or key the H-O row on the hybridisation (water / alcohol) instead of the bond order; until then
`rev_well_form mg` for water work.
`rev_well_table v3` (Nov 11, 2026, merged into revgfnff and the DEFAULT since the operator decision of Nov 11, 2026; `v2` = former rows, bitwise): the H-O row
re-solved on relaxed r2SCAN-3c O-H lengths per oxygen environment (water-like +0.0170/1.302, alcohol -0.0170/1.265,
acid-like +0.0122/1.305; peroxide keeps the alcohol row, its own row broke the O-O bond): relaxed O-H within 0.0012 A
(training, 5 bonds) and 0.0075 A (test, 15 bonds; v2 0.051), thermal-cluster E1 +8.96 -> +0.14 kcal/mol per cluster,
revgfnff-own monomers -4.70 -> +0.34, many-body rms unchanged 0.58, harness median 12.12 = , matrix conformers 1.58
-> 1.54, NCI 5.31 -> 4.16, charged NCI 41.96 -> 40.90, barriers +1.9 %, isomerisations -1.8 %, reactions -0.1 %; costs:
SCONF 1.39 -> 1.78 (+0.39), WCPT18 35.2 -> 40.0, AHB21 +0.12, H2O2 O-H still -0.025 A. Liquid not run (SCONF rule).
Details and the operator's decision: docs/REV_GFNFF_STAGE3A.md 2.3.1.

**Check by the orchestrator (Nov 11, 2026, n = 1 per entry, binary 811d3156, not the agent's data)**: water O-H minimum reproduced (gfnff 0.9707, revgfnff default 0.9178, mg 0.9669, gauss 0.9727 A; r2SCAN-3c 0.9618 A, agent value). The shortening is not water-specific: relaxed O-H lengths, r2SCAN-3c / gfnff / revgfnff default (mg3) / revgfnff mg, in A: methanol 0.9622 / 0.9852 / 0.9303 / 0.9806; H2O2 0.9689 / 0.9699 / 0.9160 / 0.9361; formic acid 0.9672 / 0.9795 / 0.9257 / 0.9753 (approximate start geometries, ORCA 6.0.0 r2SCAN-3c Opt). Every O-H bond is 0.03 to 0.05 A too short with mg3: the H-O row of the well table, not water. Matrix with `-gfnff.rev_well_form mg` instead of mg3 (revgfnff, hb_coop_term on, 1038 points, n = 1 per structure, pooled MAD, target in brackets): conformers 1.582 -> 1.506 (<= 1.6), NCI 5.309 -> 3.993 (<= 8), charged NCI 41.96 -> 40.52 (<= 38.9, still missed); WATER27 27.0 -> 15.2, BUT14DIOL 1.64 -> 1.29, PCONF21 2.03 -> 1.61, but SCONF 1.39 -> 2.05, ICONF 3.08 -> 3.22. Other classes mg3 -> mg (190 barriers of 194, 102 isomerisations, 301 closed-shell reactions, n = 1): barriers 51.6 -> 50.8 (gfnff 40.0), isomerisations 40.2 -> 37.2 (gfnff 31.5), closed-shell reactions 222 -> 238 (gfnff 228; DARC 71 -> 138, G2RC 54 -> 67, MB16-43 376 -> 445 worse). So mg is no clean replacement; the evidence points to re-solving only the H-O row (data: scratchpad guard5/guard6 of the session, vault `_artefacts/2026-11-10_hb-kooperativitaet-wasser/`).

### 25. Sugar conformers: the errors are ring puckering and the exo-anomeric rotamer, not the hydrogen bonds (Nov 11, 2026, diagnosis, no change)

🤖 AI-measured, ⚙️ machine-tested; binary cd0f2313; detail in [REV_GFNFF_SUGAR_HB.md](REV_GFNFF_SUGAR_HB.md); set in
[SUGAR_REFERENCE_SET.md](SUGAR_REFERENCE_SET.md). On the 345 DLPNO-CCSD(T) methyl-glycoside conformers revgfnff (and gfnff
within 0.2) over-stabilises the 1C4 ring by 2.9 kcal/mol (n = 61; -5 on the beta ring flip against DLPNO +3.3 / +3.5) and
under-stabilises boats/skews by 1.0 (n = 136); inside beta 4C1 the exo-anomeric OMe rotamer (g-) comes out 4.3 / 2.1 kcal/mol
too high (n = 13/12, 13/8) and the alpha-beta offset is -3.4 / -2.2 (n = 36/13, 48/13; r2SCAN-3c -0.3 / 0.0): terms are
Coulomb, non-bonded repulsion, BATM and dihedral, the H-bond term within 0.04. r2SCAN-3c agrees with DLPNO to SD 0.38 (n = 72).
Short intramolecular O-H...O bonds (6/7-ring, < 2.1 A) are too stable in both the sugar set (strict-3 class -2.2, n = 27)
and SCONF (C1 +0.8, G3/G4 -7 to -8): the earlier "H-bond-rich too little stabilised" came from a loose contact count that
is dominated by energetically inert 1,2-diol contacts. Removing the whole H-bond term (`hb_scale 0`) leaves 1C4 at -2.2 and
G3/G4 at -4 to -7 (train MAD 2.03 -> 1.56, test 2.21 -> 2.03, test SD within sugar unchanged). No few-parameter H-bond
correction was built (stage 2 not started); candidates for other work packages: ring/anomeric torsions, intramolecular
H-bond scale (new structure dependency, effect on BUT14DIOL / PCONF21 / Amino20x4 unmeasured).
O2 steps A/B (same day): ring-size classes do not separate SCONF from BUT14DIOL (both carry their term energy in 7-ring
bridges with opposite demands); C not built. C2 (same day, branch `feature/rev-sugar-hb`, section 9 of the doc): pairwise
diagnosis of Coulomb/repulsion/dispersion per topological class, charges and dipoles against r2SCAN-3c (not the cause,
n = 78), fixed-charge emulation of every class; the only clean class is the 1-4 O..O Coulomb repulsion (O-C-C-O), built as
opt-in PARAM `coulomb_14_oo_scale` (kernel and Phase-2 EEQ matrix scaled consistently, FD gate 1e-8, default 1.0 bitwise,
water bitwise 66/66): at 0.9 sugar test rho 0.41 -> 0.49, MAD 2.21 -> 1.94, SCONF 1.78 -> 1.84 (not an improvement; first values were wrong,
Section 9.5), UPU23 2.84 -> 3.03 (rule A fails, rule B passes with 0.013, aGlu SD +0.07); at 0.95 all conditions are met
(UPU23 +0.09). No default change; options in the report.

O2 steps A and B (Nov 11, 2026, no code, REV_GFNFF_SUGAR_HB.md section 8): the ring-size classes of the intramolecular bridges do NOT
separate SCONF and BUT14DIOL: both carry their H-bond energy in the same class (7-ring O-H...O), and they demand opposite scales
of it (BUT14DIOL c = -0.87 +- 0.08, n = 64: 1.9x stronger; SCONF c = +0.78 +- 0.22, n = 17: 0.2x). The only free lever is to
switch off the 5/6-ring bridges (emulated exactly, no build): SCONF 1.78 -> 1.58, sugar train MAD 2.03 -> 1.85 / test 2.21 ->
2.13, rho +0.03, SD within sugar -0.04 / -0.05, BUT14DIOL bitwise, PCONF21 +0.04, Amino20x4 +0.03, ICONF +0.05; worth at most
0.2 kcal/mol because the class carries almost no term energy. The over-stabilisation of the 6-ring bridged structures comes from
Coulomb and repulsion, not from the H-bond term. Step C (switches `hb_intra_scale_small/large`) NOT built; operator decision.

### 26. Ion-water hydrogen bonds: the two-body kernel cannot see the ion charge; opt-in term `hb_qassist` (Nov 11, 2026)

🤖 AI-generated, ⚙️ machine-tested, **default auto since Nov 12, 2026 (on for revgfnff, off for gfnff, bitwise)**; detail in
[REV_GFNFF_ANION_HB.md](REV_GFNFF_ANION_HB.md). MBE of the WATER27 ion clusters (r2SCAN-3c, 340 points): the first-shell
OH-...H2O pair is 40 % too weak (-16.5 to -19.2 against -27 to -36, n = 20 pairs), H3O+...OH2 30 % (n = 8); the
double-acceptor three-body energy at OH- is anti-cooperative in the reference (+5.7 per pair, n = 3 clusters) and the
cooperativity term reproduces it (+5.5), so "k_aa is wrong for anions" is refuted (the WATER27 gain with k_aa = 0 was
error cancellation). Cause: the HB prefactor Q = e^{15 q}/(e^{15 q} + 1) saturates (OH- O -0.925 and water O -0.571 both
give 1.00; per-bond E_HB -2.8 for both). Term: E = -K w exp(-alpha (r - 1.6 A)) L per donor-bonded triple, K from the
raw topology charge beyond the water values (acceptor q < -0.60, donor H q > +0.40), own component `hbq`, analytic
gradient (FD 1e-12), 3 fitted parameters (k_acc 32, k_don 70 kcal/mol/e, alpha 2.75 /A; DLPNO-CCSD(T)/aug-cc-pVTZ pair
energies, n = 16 + 11, LOCO 0.9 / 0.8 kcal/mol; r2SCAN-3c overbinds OH-...H2O by 5 to 6 per pair and WATER27 OH- by
+8 to +14.5, unusable as the reference here). Effect (MAD): WATER27 OH- 36.9 -> 12.8 (7.9 without the shared-proton
dimer; gfnff 30.0), H3O+ 11.4 -> 7.8 (now overbound where the double-donor three-body deficit +10.5 no longer cancels),
AHB21 14.4 -> 11.1 (4.3 without the two shared-proton complexes; gfnff 10.3 / 8.2), CHB6, IL16 and all 394 guard
reactions exactly unchanged. Open: (i) the double-donor three-body at H3O+ (`hb_coop_k_dd` 0.05 was fitted to neutral
water; reference +4.9 to +6.4 per pair); (ii) the shared-proton topology of OH-(H2O) and H5O2+ (second topology pass
bonds the proton to both O; rev +4 / gfnff +50 kcal/mol against -47 for the frozen OH- dimer); (iii) the long-range
(beyond 2.4 A) 6 to 8 kcal/mol deficit of the ion-water pair; (iv) element dependence (F-...H2O keeps +17); liquid,
MD, cell and GPU not run. Operator decision on the revgfnff default pending.

**Follow-up Nov 12, 2026 (REV_GFNFF_ANION_HB.md section 5), opt-in `-gfnff.hb_coop_k_dd_q 1.66`, default 0:** (i) is a
real three-body deficit (qassist is a pure pair term; dd triples +4.9 to +6.4 vs +1.4 to +1.8, n = 7), and NH4+(H2O)n
has it too (+1.9 to +2.7 vs +0.6 to +0.8, n = 10) although its donor H sits at the qassist charge threshold, so the
charged-donor pair energy is k_dd + k_dd_q Q_M^2 with Q_M the donor molecule's formal charge (one parameter, 21
triples, 4 cations incl. CH3NH3+ and CH3OH2+, LOCO rms 0.6; the residual is a donor-element split, oxonium 1.9 vs
ammonium 1.24 per unit radial factor, n = 2 species each, not built). WATER27 H3O+ MAD 7.8 -> 6.1 (signed +4.9 ->
-1.0), 847 other structures bitwise. Side finding: `hb_qassist` is silent for CH3OH2+ and CH3NH3+ (donor-H charge
0.363 / 0.259 below its 0.40 threshold) although the CH3OH2+...H2O pair is 15 kcal/mol per bond too weak. New finding: the GFN-FF H3O+ monomer is planar with r(O-H) 1.025 A (reference pyramidal
0.980 A), 7 kcal/mol below the dataset geometry, so the one-body deformation enters the n = 2, 3 reactions with -6.6 /
-6.0 kcal/mol, as large as the three-body deficit and left open. (ii) corrected: the shared proton of H5O2+, FHF-,
ClHCl- is bonded to both heavy atoms already in pass 1 (r < 1.25 rco); OH-(H2O) stays two fragments and its -42 is
the reference charge-placement rule (the -1 lands on the H2O fragment of atom 1).

### 27. SQE charge model: kappa = 0 does not reproduce `eeq` for charged multi-fragment systems, and `rev_sqe_virtual_pairs` has no effect (Nov 12, 2026, defects found, no change)

Found in the charge-model matrix of Nov 11, 2026 (binary 9d23c7fe, `-cache_topology false`, GMTKN55 geometries, one run per structure). Not caused by the water work; recorded because `rev_charge_model sqe` is the only route to a charge-transfer model.
- `-gfnff.rev_charge_model sqe` with all kappa = 0 differs from `eeq` on 3 of 50 structures of WATER27, AHB21, CHB6 and IL16: WATER27 OH-...H2O by 0.0585 Eh (36.7 kcal/mol; -1.79156299 Eh eeq, -1.85006699 Eh sqe; reproduced twice), IL16 structures 230 and 231 by 4.4e-6 Eh. The other 47 and all 294 guard-set reactions (S66, S22, CARBHB12, SCONF, ACONF, BUT14DIOL, Amino20x4, PCONF21) are identical to < 1e-8 Eh. STAGE2 acceptance 1 (identity at kappa = 0) was measured on six neutral molecules and 43 charged GMTKN55 reactions only; the charged multi-fragment case with the ensemble placement is not covered. Candidate cause (not checked): the SQE q0 placement differs from the frag-charge ensemble corner.
- `-gfnff.rev_sqe_virtual_pairs true` gives bit-identical energies to the run without it on 12 sets (6057 runs, max difference 0.0 Eh); no warning at verbosity 2. Either the flag is not read on this path or it needs a second switch (`rev_sqe_group_pairs_only`); not investigated.
- kappa_O = kappa_H = 0.5 leaves the OH-...H2O energy unchanged (identical to 8 digits, n = 1) although it changes other WATER27 structures.
- Global kappa 0.5 / 1.0 (H, C, N, O) worsens neutral water clusters (MAD 5.8 -> 38.7 / 48.9, n = 14) and the guard pool (1.39 -> 2.19 / 2.41, n = 294); it is no candidate for a default. Details: `chg1/BERICHT.md` of the session scratchpad.
Next step: a test with `-gfnff.rev_charge_model sqe` against `eeq` on a charged two-fragment system (OH- + H2O, Cl- + H2O) at kappa 0, with the charge placement printed. **Done, see #32** (Nov 13, 2026): (1) is the #17 cross-group pair, (2) was a null test, (3) was a lost-parameter bug, fixed.

### 28. Charged H-bond complexes and ion pairs: CHB6 is EEQ delocalisation onto a bonded metal cation, IL16 with +-1 keeps a uniform +20, fractional fragment charges refuted; opt-in `charge_groups metal_ions` (Nov 12, 2026)

🤖 AI-generated, ⚙️ machine-tested, **default off** (gfnff and revgfnff bitwise 36/36); detail in
[REV_GFNFF_ANION_HB.md](REV_GFNFF_ANION_HB.md) section 6. CHB6 (n = 6): GFN-FF bonds M+ to H2O / C6H6 (one fragment) and the
free EEQ moves 0.36-0.60 e onto the cation (Hirshfeld 0.12-0.48, CHELPG 0.01-0.34 e): Coulomb -84 (Li+ H2O) to -155
(Li+ C6H6) plus an M-L bond term of -25 to -40; `-gfnff.charge_groups metal_ions` (alkali / alkaline-earth atom = own
EEQ group with its formal charge, rest of each fragment neutral; fires only for cation + neutral ligands) gives MAD
52.7 -> 23.0, held-out M+(H2O)2/4 and M+ NH3 (r2SCAN-3c, n = 9) 46.3 -> 24.5 (7/9 better, Na/K(H2O)4 worse), 876 guard
structures and the 124 falsifier species unchanged; the M-L bond term remains. IL16 (n = 16): default error is placement
(both fragments 0); with `ionpairs` + `ionpair_aromatic` all 16 at +-1: 71.2 -> 19.6 but uniformly +20 underbound
(+4 to +27) although the +-1 point-charge Coulomb (-86 to -124) already matches the reference total (-87 to -121):
GFN-FF's non-electrostatic terms sum to +20 where the reference has about 0; `hb_qassist` -6 on the N-H...Cl pairs only.
AHB21: two-body kernel at short X...H (repulsion +12 to +29 vs HB -2 to -4, #26) and the one-fragment FHF-/ClHCl-
defect (rev -84 / -68 vs gfnff -27 / -33). **Refuted**: a fractional fragment charge (0.8, 0.65, 0.5) worsens all three
sets (IL16 19.6 -> 26.4 / 43.6 / 55.5; AHB21 8.7 -> 32.7 / 43.0; CHB6 23.0 -> 57.0 / 68.9) because the EEQ pays -75 to
-540 kcal/mol per transferred electron, class dependent (chloride -360, oxyanion -100): the EEQ energy is no model of
partial charge transfer (same root as #3, #27). Coulomb damping irrelevant (<= 0.4 kcal/mol). Open: IL16 remainder
(induction / penetration of contact ions, Q^2-like; needs a reference decomposition before a term), M-L bond term of
metal cations, FHF-/ClHCl- rev topology, Mg2+/Ca2+ and GPU/MD for `metal_ions`.

### 29. Dispersion for ions: no change (Nov 12, 2026, diagnosis, no code)

IL16 ion pairs are bound too weakly by about 20 kcal/mol (n = 4 decomposed: 3 Cl-, 1 NO3-); DLPNO-CCSD(T)-LED gives an inter-fragment dispersion of -3.1 to -3.9 kcal/mol against -0.9 to -1.1 in curcuma. Measured on 11 complexes (IL16 4, AHB21 Cl- 4, CHB6 3): all damped models agree within 0.5 kcal/mol (curcuma, xtb-GFN-FF, GFN2-D4, ORCA D4/D3 with GFN-FF damping); the charge scaling zeta does not lower the anion C6 (zeta(Cl-) = 1.08 > 1) and changes the inter-fragment dispersion by at most 0.06 kcal/mol; the gap is the short-range damping (a1 0.58, a2 4.80), which removes 95 to 99 % of the undamped sum. Loosening the damping globally would raise every pair energy by a factor of 2.5 to 3.5 (S66, S22, sugars). Even the LED dispersion as target would leave +17 of +19.5 kcal/mol. No switch built. Details: REV_GFNFF_ANION_HB.md section 7, scratchpad `fable_iondisp/BERICHT.md`.

### 30. IL16 ion pairs: an ion-pair contact term -k |Q_A Q_B| S(N_AB) is one constant per ion pair; opt-in investigation tool `ion_q2_k` (Nov 12, 2026)

🤖 AI-generated, ⚙️ machine-tested, **default 0** (gfnff and revgfnff bitwise 36/36), not recommended as a default; detail in
[REV_GFNFF_ANION_HB.md](REV_GFNFF_ANION_HB.md) section 8. Term over pairs of oppositely charged EEQ fragments / charge
groups, N_AB the erf contact count between the two ions (CN radii x 1.78), linear or saturated (`ion_q2_sat`). IL16
(n = 16, `ionpairs`): MAD 19.56 -> 7.13 at the fitted k = 2.74 (linear), leave-one-out 7.66, worse than a plain constant
shift per ion pair (LOO 5.13); the contact count correlates with the wrong sign with the gap (r = +0.32) and widens the
spread (std 5.88 -> 8.55); the saturated form (n0 = 1, LOO 5.13) is exactly that constant. 799 guard energies in 13 sets
unchanged because none has a +- fragment pair. Open: a reference quantity that varies like the IL16 gap (the LED with
n = 4 does not separate it), a test set with several ion pairs / counter-ion solvation, and the 2:1 / periodic cases.

### 31. Diagnostics and charge placement of charged cells (Nov 12, 2026, found by the hb_qassist virial test, no change)

(A) `frag_charge_model reference` puts the net charge on the fragment of atom 1; with a water first in the file `hb_qassist` (default on in revgfnff) silently drops out for an ion elsewhere (E_hbq = 0, energy 0.17 Eh higher, n = 1 cluster): needs a warning or an ion-first rule. (B) In `ensemble` mode `HBQAssistEnergy()`, `getWorkspace()->gradient()` and the verbosity 2 component print show the master placement only (E_hbq = 0), the final energy and `GFNFF::Gradient()` are right. (C) The virial of a charged cell needs `reference` (refused with `ensemble`); a charged-cell virial with two clusters in an empty cell agreed with FD to 1.3e-9 relative, so the Vault question "Virial in geladener periodischer Zelle" is not reproduced by this geometry (not investigated further). Test: `gfnff_hb_qassist_cell`. **(A) warning and (B) blended diagnostics done in #32** (Nov 13, 2026).

### 32. SQE defects of #27 and the charged-cell traps of #31: cross-group pair, null test, kappa lost in the ensemble variants (Nov 13, 2026)

Mini set OH-/H2O (WATER27 OHmH2O and its atom permutation), Cl-/H2O both orders, H3O+/H2O, (H2O)2, IL16 230/231; matrix of
469 GMTKN55 structures (WATER27 30, AHB21 63, CHB6 18, IL16 48, S66 198, S22 57, CARBHB12 36, SCONF 19; one run per
structure, fresh directory, `-cache_topology false`) against a binary of 15fd8249. Detail: [REV_GFNFF_STAGE2.md](REV_GFNFF_STAGE2.md),
last section; scratchpad `fable_sqe/BERICHT.md`.
- **#27 (1), root-caused, no default change**: OH-...H2O `sqe` kappa 0 = `eeq` - 36.71 kcal/mol because the variant with the -1 on
  OH- (and the reference rule with the ion first) perceives the bridging H...O (1.34 A) as a pass-2 bond while the constraint groups
  stay the pass-1 fragments: one split-charge pair across two groups moves 0.62 e (Known Issue #17 class, SQE_INVARIANT_STATUS.md).
  `-gfnff.rev_sqe_group_pairs_only true`: WATER27/AHB21/CHB6 `sqe` kappa 0 identical to `eeq` to < 1e-8 Eh (111/111); IL16 230/231 keep
  4.4e-6 Eh, which is not SQE (below). Flipping the default is the operator decision of Sep 25, 2026 (recommended setting favours yes;
  harris without window loses BH76_anionic 62 -> 76); not done here.
- **#27 (2), no defect**: `rev_sqe_virtual_pairs` acts only on a merged ensemble corner; the Nov 11 matrix had none
  (`frag_charge_s_max` 1.0). Cl2- 3.0 A, s_max 1.2: -4.39 -> -9.81 kcal/mol vs the reference rule (n = 1); it reaches the variants.
- **#27 (3), bug fixed**: `fragVariant()` dropped the `gfnff` sub-object, `MergeJson()` lowercased the flat mixed-case keys, so
  `rev_sqe_kappa_{H,C,N,O,F,Cl}` were 0 in every ensemble variant (kappa had no lever on any charged multi-fragment system). Fixed by
  passing the resolved flat keys as the sub-object. Effect at kappa_O = kappa_H = 0.5: WATER27 11/30, AHB21 19/63, CHB6 1/18 change
  (up to 238 kcal/mol on H3O+(H2O)6; the neutral 310 guard structures and IL16 48/48 unchanged, every `eeq`/`gfnff` default bitwise 469/469).
  FD gate (Richardson, h 0.002 A) 4.3e-10 Eh/A on OH-...H2O ensemble kappa 0.5, with group pairs, `eeq` default, Cl-/H2O kappa 0.5 and
  the reference-rule warning path (n = 5 systems); permutation OH-/H2O identical.
- **#31 (A)**: one warning at verbosity 1 when `frag_charge_model reference` charges the fragment of atom 1 while the free EEQ puts the
  charge on another fragment and `hb_qassist`/`charge_groups`/`ion_q2_k` is on (Cl- behind a water: -0.40 vs -0.60 e; OH- behind a
  water: -0.46 vs -0.54 e). **(B)**: `HBQAssistEnergy()`/`HBCoopEnergy()`/`IonQ2Energy()` blend over the variants; the verbosity-2 block
  names the component table as master placement and prints the blended Coulomb/HB/HBq/HBcoop/Q2. `getWorkspace()->gradient()` stays the
  master's (documented, not changed).
- **Open (side finding)**: IL16 230/231 `eeq` vs `sqe` 4.4e-6 Eh: the first single point reuses the initialisation Phase-2 charges
  (solved with the topology CN), the SQE path re-solves with the energy CN; the two CN differ on these two contact ion pairs. Which
  charge set the workspace energy should see (and whether an MD step 2 then jumps by 4e-6 Eh) is untested; affects `gfnff` too
  (reference parity validated at 1e-4 Eh only).

### 33. Sugar ring puckering and anomeric torsion: not a torsion-term problem; opt-in `rev_tors_occo_gauche` / `rev_tors_anomeric` do not carry (Nov 13, 2026)

🤖 AI-measured, ⚙️ machine-tested; the two opt-in switches are merged (Nov 13, 2026, default 0, INACTIVE: no lasting benefit, kept for documentation and further work; branch `feature/sugar-ring-torsion`); data and diagnosis likewise; detail in [REV_GFNFF_SUGAR_TORSION.md](REV_GFNFF_SUGAR_TORSION.md). Term split of the ring
classes (per-sugar centred, n = 58/46 beta 1C4/4C1): the 1C4 over-stabilisation (-4.9 kcal/mol against DLPNO) is Coulomb -4.3,
non-bonded repulsion -3.2, H-bond -1.7, dispersion -1.1; the dihedral term works against it (+2.1). Two opt-in n = 2 torsion
entries (O-C(sp3)-C(sp3)-O gauche term, O-C(acetal)-O-R anomeric term, kcal/mol of effective barrier, default 0, revgfnff only,
FD 5.9e-6 Eh/A = the off floor, permutation 0.0, 729/729 energies bitwise with the switches off) were fitted on the train half:
k_occo +0.22 buys 0.02 of test SD and costs 0.05 MAD; k_anom comes out -0.47 (AGAINST the anomeric effect), buys 0.09 SD / 0.05 rho
on test and makes both alpha sugars worse in leave-one-sugar-out; SCONF 1.78 -> 1.90 with both, all other guard sets and WATER27
neutral (5.7739) untouched. Independent fit source, r2SCAN-3c model compounds (`methoxytetrahydropyran-r2scan3c-frames6`, `dimethoxycyclohexane-r2scan3c-frames2`, `dimethoxyethane-occo-scan-r2scan3c-frames7`): revgfnff
over-prefers anti O-C-C-O by 0.45 (trans-1,2-dimethoxycyclohexane) / 0.66 kcal/mol (1,2-dimethoxyethane at 60 deg), consistent
with k_occo 0.2-0.4 but too small to matter for the sugars; 2-methoxytetrahydropyran reproduces the sugar errors without any
hydroxyl: equatorial exo-anomeric rotamer (g-) 3.1 kcal/mol too high against g+ (r2SCAN-3c -2.36, revgfnff +0.75; carriers
non-bonded repulsion +1.3, dihedral +1.1, BATM +0.5), axial/equatorial balance 2.4 too axial (BATM +2.4, Coulomb +1.3), equatorial
t rotamer 4.6 too high (Coulomb +1.9, BATM +2.1, dihedral +1.9). No torsion function of phi alone can separate g+ from g- (both
gauche). Next: the 1,3/1,4 non-bonded terms (BATM, repulsion, Coulomb) of the acetal unit against the 15-frame model set and the
S30L-style term dump; measurement missing: r2SCAN-3c or DLPNO scans of the OMe rotation in both anomers (not only minima) and the
1,3-diaxial O...O interaction (cyclohexane-1,3-diol / 1,3-dimethoxycyclohexane ax/eq) to separate the 1C4 Coulomb/repulsion error
from the H-bond term.

### 34. H3O+ monomer planar with r(O-H) 1.025 A: Coulomb beats the generic sp3 angle, cnfak_O stretches the bond; opt-in oxonium rules (Nov 13, 2026)

🤖 AI-generated, ⚙️ machine-tested, **default off** (gfnff and revgfnff bitwise, 1214/1214 energies, 28/28 gradients); detail in
[REV_GFNFF_OXONIUM.md](REV_GFNFF_OXONIUM.md). Term scan of H3O+ at fixed r (r2SCAN-3c references from `/opt/orca/orca`, n = 1 species
each): from the 337 deg pyramid to planar the Coulomb term falls by 7.7 kcal/mol (three +0.515 e hydrogens), the angle term
(generic theta0 109.5, the reference has no rule for a three-coordinate O) rises by only 4.1, so the planar form lies 3.8 below the
pyramid (r2SCAN-3c +1.9 above); NH3 is held by its theta0 = 104 angle rule (+6.6), its saturated-N inversion term contributes 0.07.
The bond: the GFN-FF bond-well minimum of the oxonium O-H is 0.985 A against < 0.92 in water because cnfak_O = 0.305 bohr per
coordination unit (N 0.098) enters the dynamic radius with CN 3 instead of 2; the bonded repulsion then sets 1.025 A (CH3OH2+,
EtOH2+ 1.034; r2SCAN-3c 0.977 to 0.981). NH4+ (0.019 vs 0.025) and OH- are fine. Built, opt-in: `rev_oxonium_angle_r0` 104 (the
isoelectronic saturated-N rule with its substituent f2), `rev_oxonium_angle_f2` 0.7 per H-O-H angle (fitted on H3O+ alone;
CH3OH2+, EtOH2+ hold-out: 334 / 332 vs 336 / 333 deg), `rev_oxonium_cn_scale` 0.32 (= cnfak_N / cnfak_O): H3O+ 337 deg / 0.989 A,
dataset geometry 0.12 kcal/mol above the minimum (before 7.27); WATER27 H3O+ MAD 7.81 -> 5.51, with `hb_coop_k_dd_q 1.66`
6.08 -> 3.92 (signed -0.33, n = 5); 027 (auto-ionised octamer) 33.6 -> 44.5; AHB21 and 8 guard sets bitwise. Open: the fixed-bond
inversion barrier is 3.9 against 1.9 (an angle term cannot give both the minimum and a soft inversion against the Coulomb drive;
an inversion term or a smaller q_H would), shared-proton oxygens (Zundel, 015/019) are excluded rather than modelled (#26 (ii)),
R2OH+ (no H-O-H angle, no fit data) and the `hb_qassist` interplay in the 3d hexamer (018 -7.3 with dd) untested; liquid, MD, cell,
GPU not run.

### 35. revgfnff binds alkali ions with six water molecules repulsively; `metal_ions` not default-ready (Nov 13, 2026, defect found; Nov 14, 2026, root-caused, opt-in correction `-gfnff.rev_share_metal_pairs false`)

Measurement of Nov 13, 2026 (binary `813cd5fd`, r2SCAN-3c references without counterpoise, ligands frozen from the complex; scratchpad `metal_ions/BERICHT.md`, `newset/`, `new_ref.json`). **Defect:** the interaction energy E(M(H2O)6) - E(M+) - 6 E(H2O) at the r2SCAN-3c geometries is **+537 kcal/mol (Na+), +533 (K+), +428 (Li+) in revgfnff** against -1.4 / -3.9 / -105.9 in gfnff (`frag_charge_model reference`, my re-measurement, n = 3, one geometry each); the agent finds revgfnff off by about 470 kcal/mol at metal coordination number 6, n = 4 inconspicuous, n = 5 not measured; log hint "no class-A parameters for element pair(s) 8-11". Rule B (revgfnff better than gfnff) is violated here by a large margin; cause not diagnosed (candidate: bond term of six simultaneous M-O bonds in the rev bond-order form). `charge_groups metal_ions` removes it for Li+, Mg2+, Ca2+ but not Na+/K+. **Mg2+ (n = 6, M(H2O)n n = 1, 2, 4, 6, M(NH3)2, M(MeOH)2):** MAD 342.7 -> 52.0 with the switch, 6/6 better, Spearman 1.00, error grows with n (relative -30 %, a scale error). **Ca2+ (n = 6):** 135.6 -> 58.2 (gfnff 55.8), n = 1, 2, 4 water worse (+17 -> -54, -30 -> -63, +6 -> -25), n = 6, NH3, MeOH better (3 of 6). **CHB6 (n = 6):** 52.73 -> 23.02 reproduced; the remainder is the Coulomb term for Li+ H2O / Li+ C6H6 (-30 / -71), not the M-L bond term (correction to docs/REV_GFNFF_ANION_HB.md section 6). The switch fires in 12 of 12 charged Mg/Ca cases (formal charge sum +2) and not for neutral systems (NaCl, MgCl2, Mg(OH)2, Na+Cl-(H2O)2, 8 of 8 bitwise, warning "no effect"); GPU: `gfnff -gpu cuda` falls back (charged multi-fragment needs `ensemble`), with `frag_charge_model reference` GPU = CPU to 1e-14 (n = 2). DLPNO-CCSD(T)/def2-TZVP differs from r2SCAN-3c by -5.5 to +4.7 kcal/mol (n = 6). Verdict: keep opt-in; before a default: clarify the CN >= 5 bond term, then judge alkali + Mg2+ (Ca2+ separately).

**Addendum Nov 14, 2026 (binary adf48799 + change, scratchpad `fable_mh2o6/BERICHT.md`, docs/REV_GFNFF_ANION_HB.md section 11).** Root cause found and measured: not the bond term's form but the **valence share**. A water oxygen bonded to the metal carries S_O = 3 against Val_Z = 2 (the M-O term weight counts as a sigma partner); up to metal CN 5 the donor rule hides it (the metal, Val_Z 6, has a free site, the O gets cap 1), at CN 6 the rule stops and every O-H and M-O well of the complex is multiplied by f_O = 0.67-0.74: sum D(1 - c) = 536 / 540 / 437 / 479 kcal/mol (Li, K, Mg, Ca) against the measured bond-term differences 534 / 537 / 434 / 476. OverCoord 0.0 (metal pairs already excluded there), the class-A hint is a red herring (Li-O has none either and is fine at n <= 4). `metal_ions` "fixes" Li/Mg/Ca only because the formal charge removes the M-O bonds from the topology (0 of 6), Na/K keep them. The step is in the surface: the sixth water approaching Na(H2O)5 jumps +559 kcal/mol where the sixth Na-O bond enters the topology (gfnff +17.7). Correction (opt-in, default off = legacy, revgfnff only, zero parameters): `-gfnff.rev_share_metal_pairs false` takes pairs with a metal end out of the share, as `rev_over_metal_pairs` does for E_over. M(H2O)6 errors +556 / +646 / +617 / +173 / +559 -> **+19.7 / +104.5 / +76.8 / -263.8 / +79.9** (gfnff +22.1 / +106.9 / +80.0 / -261.2 / +82.5; n = 5, each 2-3 better than gfnff); n <= 5 (32 systems incl. 13 new r2SCAN-3c geometries n = 1, 3, 5: f_O = 1.000 everywhere, the defect is a step at n = 6 only) 0 change; CHB6 unchanged; AL2X6 140.2 -> 58.6 (gfnff 59.0, 5/5 better), MOR41 66.10 -> 58.49 (gfnff 62.57; 3 H2 adducts move), MB16-43 372.8 -> 327.8 (gfnff 388.3; 18 better / 12 worse of 30 moved), ALK8 115.1 -> 60.6 against gfnff 59.1 (Li5CH reaction 61 -> 90, ref 66); 8 other metal subsets 0 change; the 13 guard sets have no metal atom (element scan). Bitwise off 44/44, FD 3e-11 (Li(H2O)6 1.6e-7 with and without the switch, h artefact), permutation 0.0. Open: the default decision; the Na/K(H2O)6 Coulomb error (+66, gfnff's own); `metal_ions` re-judgement with the share corrected; whether a metal at CN >= 7 or a shared ligand atom in a transition-metal complex needs the share after all (not measured beyond MOR41).

**Addendum Nov 14, 2026 (binary c4648cb3 + change, worktree `feature/metal-water-clusters`, scratchpad `fable_metal_water/BERICHT.md`, docs/REV_GFNFF_ANION_HB.md section 12).** The remaining +77 to +107 (Na/K/Ca(H2O)6), -264 (Mg) and -84 (Li(H2O)) are the EEQ Coulomb of the cation-ligand contact itself: at frozen fragment charges the metal raises CN(O) by 0.8 (+16 kcal/mol per water through cnf(O) sqrt(CN)) and takes the water O out of the "H2O" dxi rule (+14 per water), the free EEQ moves 0.4-1.8 e onto the cation for -57 to -1024 kcal/mol of relaxation, and the reference's M-O bond well (-39 for one Na-O) carries what electrostatics should; the +13 to +17 per further water is one-body penalty minus saturating relaxation (Python replica of the EEQ energy, 1e-10 Eh). With the cation held at its formal charge, no bond, no CN radius and every atom at the EEQ parameters of its free fragment, the fixed-charge EEQ electrostatics alone is 85-101 % of E_int for all 30 systems. Built opt-in (revgfnff, all default off, 0 + 2 fitted numbers): `-gfnff.rev_cation_nonbonded true` (implies metal_ions), `-gfnff.rev_cation_wall born -gfnff.rev_cation_wall_a 2.8` (Born-Mayer A q^2 exp(-(r - R_ion - R_vdw)/0.30 A)), `-gfnff.rev_cation_induction_k 1.1` (-1/2 k q^2 alpha_j/(r^4 + R0^4), free-atom alpha). Per-metal MAD Li/Na/K/Mg/Ca 6.7 / 2.4 / 6.3 / 22.3 / 14.8 (gfnff 51 / 43 / 35 / 312 / 34; n = 6 each), 26/30 within 15 % or 3 kcal/mol, ion order and saturation right, CHB6 (held out) 52.7 -> 2.41, optimised M-O distances mean |dr| 0.10 A (gfnff 0.07; K(H2O)6 -> 4 + 2); without the wall the energies are even better at the reference geometry (MAD 3.0, 30/30) but the distances collapse by 0.3-0.9 A (both GFN-FF repulsions are too soft for a point charge). Bitwise off: 44/44 and 1844/1844 metal-free energies; switches on without a firing metal_ions rule: AL2X6, ALK8, MOR41, WATER27, AHB21, IL16 0 differ; FD 16/16 PASS (1e-11), permutation 0.0. Open: the per-metal spread of the wall prefactor (A/q^2 Li 3.7, Na 3.2, K 2.3, Mg 3.3, Ca 2.2: 5 numbers or a radius rule would satisfy energies and geometries at once), Rb/Cs/Sr/Ba and non-water ligands unmeasured, no MD, no liquid, no mixed cation + anion system (rule off by construction), counterpoise/DLPNO references for more than 6 systems.

**Addendum Nov 15, 2026 (GPU, worktree `feature/gpu-cation-terms`, docs/REV_GFNFF_ANION_HB.md section 13).** The cation switches now act on plain gfnff and on `-gpu cuda` (CN mask uploaded to the device, induction and Born-Mayer wall as a host term). For the 30 M(H2O)n and CHB6, gfnff + switches gives the revgfnff + switches E_int within 0.25 kcal/mol (MAD 10.50 vs 10.52, CHB6 2.41 both), GPU = CPU within 4e-14 Eh / 1.4e-14 Eh/A. Open: `frag_charge_model reference` is required on the GPU (ensemble = counted CPU fallback; superseded the same day on CUDA by #36), ROCm and periodic cells fall back; untested in MD and on hardware other than an RTX 5080.

### 36. GPU path of the deliberate deviation `frag_charge_model ensemble` (Nov 15, 2026, 🤖 AI-generated, ⚙️ machine-tested, CUDA only)

The reference rule (net charge on the fragment of atom 1) depends on the atom order (H3O+(H2O)2 and H3O+(H2O)6 3d: -105.7 and
-108.0 kcal/mol for a reversed input, n = 2). `-gpu cuda` now runs the ensemble when its plan is one variant (42 of 64 charged
multi-fragment GMTKN55 structures, 18 of them with another placement than the reference rule); the blend of several variants
(22 of 64) stays a counted CPU fallback. Open: blend on the device, re-plan only at the 0.5 Bohr trigger, ROCm. Details:
[FRAG_CHARGE_MODEL.md](FRAG_CHARGE_MODEL.md) "GPU", TODO.md "GPU-Ladungsplatzierung".

### 37. E_over on the CPU thread pool (Nov 15, 2026, 🤖 AI-generated, ⚙️ machine-tested, performance, no energy change)

`calcOverCoordination` ran on one core (8 ms of a 28 ms MD step at 1296 atoms). Now pool blocks with per-block buffers,
reduced in block order (deterministic per thread count, bitwise HEAD at 1 thread in 32/32 cases) and two bit-neutral
skips (pairs with b = db/dr = 0 exactly; derivative-only gradient pass): 8.3 -> 1.3 ms at 8 threads, MD step 1.35x (CPU,
4 threads, n = 3). Open: the GPU hybrid gain on an unshared GPU (measured 1.37x on a GPU shared with another job), a
threaded-virial FD test. Details: [REV_GFNFF_GPU.md](REV_GFNFF_GPU.md) section 5.

### 38. revgfnff GPU hybrid M3: the repulsion blend on the device (Nov 15, 2026, 🤖 AI-generated, ⚙️ machine-tested, CUDA, performance, no energy change)

`k_repulsion_blend` evaluates both repulsion lists with the rev blend on the device (PARAM `rev_gpu_repulsion`, default
true). CPU = GPU to 7.1e-12 Eh / 1.05e-13 Eh/A on 16 structures; MD step at 1296 atoms 18.6 -> 16.4 ms (1.14x, shared
GPU, n = 3), no gain below 325 atoms. Open: H-bond CN + hbcoop lists on the host (3.1 ms at 1296 atoms), host HB
detection (1.4 ms), timing on an unshared GPU, ROCm. Details: [REV_GFNFF_GPU.md](REV_GFNFF_GPU.md) section 6.

### 39. revgfnff with a periodic cell in the GPU hybrid; no virial on the GPU path (Nov 15, 2026, 🤖 AI-generated, ⚙️ machine-tested, CUDA)

`-method revgfnff -gpu cuda -gfnff.gpu_periodic true` now runs with a cell (S2 periodic hybrid plus the host rev terms);
CPU = GPU to 1.65e-11 Eh / 1.5e-13 Eh/A on 9 boxes, MD step 52.3 -> 41.8 ms at 1296 atoms (1.25x, n = 3, shared GPU).
Open: atomic virial of the device terms (pressure, NPT on the GPU; about 800 lines, plan in the session report), device
periodic EEQ/Ewald (S3/S4: the host EEQ is 80 % of the gfnff hybrid step), E_over/H-bond CN on the device (11-15 ms
host part with a cell). Details: [REV_GFNFF_GPU.md](REV_GFNFF_GPU.md) section 7.

### 40. CPU thread scaling: OpenMP team in the EEQ PCG, serial HB lists (Nov 15, 2026, 🤖 AI-generated, ⚙️ machine-tested, performance, no energy change)

MD at 32 threads was 5-6x slower than at 16 (1296 waters): the EEQ PCG preconditioner opened an OpenMP team of
`-threads` threads per iteration whose spinning threads fought the pool workers. Fixed (serial sparse product, bitwise),
plus pool-parallel HB coordination numbers / hbcoop filter, per-worker accumulator reset, row-parallel reduce, false
sharing in four list builders. 1296 waters, MD step, n = 5: 32 thr 71.7 -> 11.6 ms (gfnff), 83.2 -> 15.3 ms (revgfnff);
16 thr 1.28-1.32x / 1.19-1.28x; 8 thr 1.16-1.17x / 1.13-1.16x (two sets); 6200 atoms 32 thr 2.0-2.1x, 8-16 thr 1.05-1.10x (n = 3). Bitwise HEAD at
1, 4, 8, 16 threads (96/96). Open: the 25 % goal at 8 threads is not met (partition imbalance, EEQ matrix + PCG, HB
refresh); FD of revgfnff on the 1296-water box 6.8e-5 Eh/A at one of 9 components, identical in HEAD, not root-caused;
CUDA build not built (the GPU hybrid's host part uses the changed functions). Details: [CPU_THREAD_SCALING.md](CPU_THREAD_SCALING.md).

### 41. Box MD on the GPU: virial and NPT on the periodic GPU hybrid; reciprocal Ewald on the device (Nov 16, 2026, 🤖 AI-generated, ⚙️ machine-tested, CUDA)

`-compute_pressure` and `-barostat berendsen|crescale` now run with `-gpu cuda -gfnff.gpu_periodic true` (gfnff and
revgfnff): device virial kernels plus host Ewald / rev parts, device refresh on a cell change; virial GPU = CPU to
4e-11 relative (40 cases), FD gate on clusters <= 3.3e-8 (one 2.8e-5 Eh component at the 4.7e-11 Eh noise), 200-step
NPT identical to the CPU in the printed digits. Opt-in `-gfnff.gpu_ewald_recip true` moves the reciprocal Ewald sum
(EEQ pcg operator and pair term) to the device: charges 6e-14 e, pcg iterations equal. Open: the rest of the periodic
EEQ on the device (pair list, erfc kernel, real-space gather, pcg loop; plan `gpu_box/plan.md` option (a), ~1500
lines), whether `gpu_ewald_recip` becomes the default (operator), the FP64 rate of the RTX 5080 (1/64) caps the
device reciprocal sum. Details: [REV_GFNFF_GPU.md](REV_GFNFF_GPU.md) section 8.
Nov 24, 2026 (merge of devel/methods): superseded by devel's A1 device virial and A2/S3 `gpu_ewald_device`; `gpu_ewald_recip` removed (REV_GFNFF_GPU.md section 8).

### 42. `-export_run` / `-import_config` replays a revgfnff run as plain gfnff (Nov 16, 2026, defect found, no change)

Found by the rules-overview check (`docs/REV_GFNFF_RULES_OVERVIEW.md`, n = 1 molecule each): a run with any gfnff-scoped flag makes `-export_run` write all registry defaults of the module; `-import_config` of that file then overwrites the `revgfnff` preset and replays the run at the plain gfnff energy (methanol -0.86303999 Eh revgfnff against -0.76020330 Eh replayed). A plain gfnff replay of an exported file switches `rev_cation_nonbonded` on (the registry default `true`, not the fallback `rev_enabled`). Cause: the exported registry defaults are written as explicit keys, so they win over the method preset and the fallbacks (CLAUDE.md known trap #31). Fix direction: export only the keys the run actually set, or resolve the preset/fallback values before writing. Also corrected: help texts of `rev_share_metal_pairs` and `rev_cation_wall` that named the old default.

### 43. G0 work package 1: the mg3 well depth breaks isomerisations; opt-in `rev_well_form mixed` (Nov 17, 2026, 🤖 AI-generated, ⚙️ machine-tested)

E(mg3) - E(gauss) at fixed geometry is the depth s |k_b| of the order-resolved table (ISO34, n = 34: 28.3 of 28.4
kcal/mol mean |dE|; C=O -66.5, H-O -47.7 per bond). `-gfnff.rev_well_form mixed` = Gaussian everywhere, H-O with the mg3
shape at the Gaussian depth and the egbond_hb softening (v3 rows re-solved for s = 1): ISO34 21.51, BH76RC 45.49, TAUT15
27.46, BUT14DIOL 1.16, WATER27 7.42 (gfnff 21.31 / 45.60 / 27.45 / 1.15 / 21.37), water O-H 0.9618 A. Open, operator:
default flip (conflicts: ISO34 +0.20, SCONF 2.32 against 2.24, sugar test Spearman 0.41 -> 0.40, MB16-43 +48 and MOR41
+0.25 against mg3, DARC/DC13 back to gfnff level), liquid density. Found on the way, NOT fixed: `GFNFF::classifyBondType`
reads `getCachedTopology()` (imetal_of) while the topology is being built; heap-dependent SIGSEGV for metal-metal bonds
(ALK8 li2, 36 structures of ALK8/AL2X6/MB16-43 under one flag combination, also `-gfnff.rev_well_form gauss
-gfnff.rev_well_table v3` on li2). Details: [REV_GFNFF_STAGE3A.md](REV_GFNFF_STAGE3A.md) section 2.7.

- Term sensitivity of the liquid (Nov 9, 2026; box of 432 H2O, NPT 298 K 1 bar, 2 to 3 runs per setting, `repulsion_scale`, `dispersion_scale`, `coulomb_scale`): density per unit
  scale factor -0.5 (repulsion), +0.32 (dispersion), +0.19 (Coulomb), +0.09 (H-bond, entry 19). The first g_OO maximum follows the density (2.886 / 2.945 A at repulsion 0.9 / 1.1, density
  1.087 / 0.983), not the individual term; dispersion and Coulomb leave the position at 2.91 to 2.93 A. The coordination number to the first minimum (6.7 to 8.9) follows the density, the
  minimum stays at 3.7 to 3.9 A (experiment 3.3 A, memory): the missing gap between first and second shell is not a matter of one energy scale. n is small, the scatter of the baseline
  (0.012 g/cm^3 between three runs) is large, no orientational order parameter was computed: candidate evidence for missing angular (tetrahedral) coupling, not a result.

### 44. (branch numbering: entry 22 of feature/hybrid-qmmm-gfnff) Cl...H and H...H contacts between a solute and CHCl3 sit 0.3 to 0.5 A too close (candidate, one frame, eight contacts)

Reference: native GFN2 on the same geometries (not an experiment). Frame of a 200-CHCl3 droplet around a 173-atom jl22-bgal complex after GFN-FF MD; the eight nearest CHCl3
were moved rigidly along the contact vector, `E(solute+CHCl3) - E(solute) - E(CHCl3)` with GFN2 and GFN-FF (Dec 19, 2026, one machine, n = 1).

- At the contact distance found in the GFN-FF MD (Cl...H 1.90 to 2.03 A) GFN2 is repulsive (+6 to +16 kcal/mol), GFN-FF attractive (-2 to -11).
- GFN2 turns attractive only from about 2.3 to 2.8 A and is shallow there (-1 to -5 kcal/mol); GFN-FF is 3 to 6 kcal/mol deeper at the same distance.
- Below 1.7 A GFN-FF is more repulsive than GFN2 (+70 against +35 to +45 at 1.6 A): the wall is steep but sets in too late. The difference vanishes beyond about 3 A.
- Term split (three Cl...H contacts, same frames, GFN-FF `-verbosity 2` components against GFN2 Electronic/Dispersion; one machine, n = 1): dispersion agrees (-7.3 / -8.1, -9.1 / -9.2, -8.7 / -9.3 kcal/mol at the contact). GFN2 Electronic (contains exchange repulsion) is +24, +16, +25 there, GFN-FF nonbonded repulsion only +6.6, +3.3, +7.1; GFN-FF adds H-bond -2.6 to -3.4 and halogen-bond up to -5.8 on top, GFN2 has no such term. Coulomb of the pair is below 0.3 kcal/mol in both. The deficit is the short-range repulsion (3 to 4 times too weak at 1.9 to 2.0 A), not Coulomb or dispersion. Not separated: element-pair split of the repulsion (repA/repB of Cl and H) and H...H.
- Consequence for `gfn2-in-gfnff` ([HYBRID_QM_FF.md](HYBRID_QM_FF.md)): mechanical embedding keeps this interface in GFN-FF, so the hybrid MD inherits it.
- Opt-in fix implemented (Dec 19, 2026): `-gfnff.pair_repulsion "Cl-H:56350:4.3"` with `-gfnff.pair_repulsion_region`, see [HYBRID_QM_FF.md](HYBRID_QM_FF.md); fitted to frames of the same droplet (held-out frame rms 1.6 kcal/mol), not a general parametrisation. Per-system fit from the target's own contacts: the scan and fit scripts exist only in a scratch directory, not in the repository.
- Also open: a GFN-FF CHCl3 droplet from a clean start (no Cl...Cl below 3.0 A) contracts and shows 250 to 334 Cl...Cl pairs below 3.0 A; the isolated Cl...Cl pair energy agrees with GFN2 down to 2.6 A (252 dimer points), so a pair term does not apply; in a 30-CHCl3 cluster the H-bond and the halogen-bond term each shorten Cl...Cl (25 pairs below 3.0 A with both, 0 with both off, GFN2 0), the cluster stays 10 to 15 % more compact than the GFN2 one with every variant; opt-in `-gfnff.xbond false` exists, a parametrisation fix does not; see [HYBRID_QM_FF.md](HYBRID_QM_FF.md).

### 45. (branch entry 23) H-bond term over-binds a solute in water, factor differs per solute; halogen bonds in chloroform (candidate, one machine, n = 1 per system)

Reference: native GFN2 on frames of GFN-FF droplet MDs (Dec 19, 2026); no pprcht/gfnff or xtb comparison was possible (not installed), so a port difference is not excluded. Numbers and scripts: [HYBRID_QM_FF.md](HYBRID_QM_FF.md).

- Water-water interaction agrees with GFN2 (k = 20: -19.4 / -15.2 against -22.4 / -16.4 kcal/mol). The solute-water interaction is about twice GFN2 for k = 20 to 40 waters (jl22-bgal: -105 / -112 against -40 / -59); of the -112 the H-bond term is -69, Coulomb -44, dispersion -34, repulsion +43. A single water agrees within 2 kcal/mol.
- The H-bond factor that matches GFN2 differs per solute: 0.16 (jl22-bgal), 0.20 (receptor), 0.68 (galactoside), 0.34 (aaa-bglc), 0 (macrocycle-bgal, residual remains).
- Chloroform: 11250 halogen-bond triples for 200 CHCl3 (56 per molecule); with the halogen bond and the H-bond term off a 30-molecule cluster has no Cl...Cl pair below 3.0 A as GFN2 (25 with both on), and the GFN2 energy of the GFN-FF geometry rises from -2.8 to -6.9 kcal/mol per molecule (GFN2 optimum -7.5). The interface to a solute stays over-bound by about 28 kcal/mol (k = 20) even with the cross H-bond term at 0.

Recommendations for rev-gfnff (candidates, to be checked against the reference implementation before any change):

1. Check the H-bond term for a missing saturation or cooperativity: a donor or acceptor with several partners (water network) should not add up linearly; compare E_HB per acceptor for a solute in 1, 5, 20 waters with the Fortran reference.
2. Check how the H-bond strength follows the charges (q_H, acidity, basicity from the EEQ charges): the needed factor between 0 and 0.7 suggests a charge or environment dependence that the term misses.
3. Check the halogen-bond donor/acceptor selection for C-Cl in CHCl3 (56 triples per molecule is large) and whether Cl...Cl contacts below 3 A are an intended attraction.
4. Cl...H repulsion at 1.9 to 2.0 A is 3 to 4 times weaker than GFN2 (entry 44).
5. Until a parametrisation fix exists, a per-system fit is possible with the opt-in `-gfnff.hb_scale_cross` (region `-gfnff.pair_repulsion_region`) and `scripts/fit_hb_interface_factor.py`; it is a stop-gap, not a replacement for the above.

### 46. (branch entry 24) H-bond term: nitrogen acceptors over-bind a water by 3 to 4 kcal/mol (candidate, one machine, n = 1 per system; refines entry 45)

Reference: native GFN2 on the same geometries; no external reference program was available (pprcht/gfnff and xtb not installed).

- Pure water clusters n = 2-13 at GFN2 geometries: GFN-FF binds 20 to 25 % **too weakly** per water (n = 13: -6.6 against -8.3 kcal/mol). Water dimer scans (O...O 2.3-4.0 A, donor tilt -60 to +90 degrees): GFN-FF within 1 kcal/mol, more repulsive at short range. The water-water HB term is not the problem. Sugar (27 atoms) + 1 to 12 waters at GFN2 geometries: GFN-FF 10 to 25 % too weak.
- NH3...H2O and pyridine...H2O at the GFN2 optimum (H...N 1.88/1.89 A): GFN2 -5.4/-5.2, GFN-FF -8.4/-9.1 kcal/mol; the HB term is -6.3/-6.8 against -2.7 for the water dimer (O acceptor). `hb_basicity` is 1.68 for N and 0.67 for O (`gfnff_par.h`, from gfnff_param.f90:488-502), a factor 2.5 that the energy follows.
- Receptor of jl22-bgal (146 atoms) + one rigid water, three N acceptor sites, H...N 2.0-2.2 A: GFN-FF over-binds by 2.6 to 4.3 kcal/mol (1.5 to 2 times GFN2); HB -6.0 to -7.1 per bridge.
- Receptor + 12 waters: at GFN2-relaxed geometry GFN-FF -99.2, GFN2 -100.1 kcal/mol; at the GFN-FF-MD geometry GFN-FF -70.4, GFN2 -30.1. Of the FF HB energy at the interface (-48.6), -40 come from 9 water-O-H...N(receptor) triples (case 2 and 4, H...N below 2.3 A).
- Reading (suspected, not tested by a change): the basicity of N is too large against GFN2 in the water environment, so MD in GFN-FF keeps N-bound waters that GFN2 does not stabilise, and the per-solute factor of entry 45 is the number of N acceptors in disguise.

Reference code checked (Dec 20, 2026, pprcht/gfnff `src/core/param.f90`, shallow clone, not built: no Fortran compiler here): `xhbas(7) = 1.68`, `xhbas(8) = 0.67`, the same values as curcuma. The over-binding is a property of the GFN-FF parametrisation, not of the port.

Opt-in switch `-gfnff.hb_basicity_scale "N:0.5"` (factor on the basicity of the acceptor element, HB term only, CPU only; ctest `gfnff_pair_repulsion`, FD gradient 7e-7 Eh/A). Fit on six GFN2-optimised N...H2O dimers (NH3, methylamine, dimethylamine, pyridine, imidazole, acetonitrile; the water placed by hand, n = 1 each): GFN2 -4.3 to -6.0, GFN-FF default -6.3 to -9.0 kcal/mol; rms of GFN-FF minus GFN2: 2.85 (factor 1), 1.7 (0.8), 0.65 (0.6), **0.48 (0.5)**, 0.85 (0.4), 1.38 (0.3). One factor fits all six N types (acetonitrile smallest). Transfer to the receptor (jl22-bgal, 146 atoms, 12 waters, not used in the fit): GFN-FF error against GFN2 at the FF-MD geometry +40.3 (factor 1) to +18.3 (0.5) kcal/mol; at the GFN2-relaxed geometry +0.9 to +16.1 (GFN-FF then too weak). The relaxation gain is GFN2 70, GFN-FF 29 (factor 1) and 36 (0.5). So the N basicity explains about half of the interface error and is not the whole story. Second step (Dec 20, 2026): `Nconj` factor for three-coordinate N in a pi system, see HYBRID_QM_FF.md; fitted on aniline and 2-aminopyridine only (0.15); explains about 5 of the remaining 18 kcal/mol at the receptor MD geometry, nothing at the relaxed one. Dec 20, 2026 check against native RI-MP2 (three N models, CH4...H2O): GFN2 binds amino N 1.4 to 1.9 kcal/mol weaker than MP2, so Nconj 0.15 (fitted to GFN2) is too low against MP2 (about 0.3 to 0.5 fits); N:0.5 is 1.3 too weak for NH3...H2O against MP2; water at C-H: GFN2 too attractive at short range, GFN-FF too weak at long range. Treat GFN2-fitted factors as provisional. Open: many-body part, a reference better than GFN2 (DLPNO or CCSD(T) with counterpoise).

Recommendation for rev-gfnff: (1) the reference parameter xhbas(7) = 1.68 against an external reference (DLPNO or CCSD(T) for NH3...H2O, pyridine...H2O, amine...H2O); (2) if confirmed, a lower N basicity or a basicity that depends on the N environment (amine, aromatic N, amide N); (3) fit on a set of N-acceptor/water dimers, not on a solute. Raw data: vault Labor entry 2026-12-20 03 00.

DLPNO-CCSD(T) check (Dec 20, 2026, [REV_GFNFF_Q49_N_ACCEPTOR_DLPNO_2026-12-20.md](REV_GFNFF_Q49_N_ACCEPTOR_DLPNO_2026-12-20.md), n = 10 complexes): over-binding real only for NH3, pyridine, aniline (+2.9/+3.0/+4.0 kcal/mol, n = 3); alkyl amines not over-bound (n = 3); GFN2 under-binds all six N complexes by 1.0 to 2.3 kcal/mol, so a factor fitted to GFN2 follows GFN2.

### 47. (branch entry 25) Further solute-water deviations from the jl22-bgal work, relevant to rev-gfnff and a new force field (candidates, one system, n = 1 per case)

Reference: GFN2, and native RI-MP2/def2-TZVPP (QZVPP where noted) without counterpoise on GFN2-optimised geometries. GFN2 is not a safe reference: against MP2 it is too attractive at short C-H...O and too weak at amino N (entry 46).

- **C-H...O at medium range:** CH4...H2O at 2.4-3.0 A, MP2 -0.55 to -0.70, GFN-FF -0.24 to -0.33, GFN2 -0.64 to -0.95 kcal/mol. GFN-FF is about 0.3 per contact too weak; no term of the HB/Coulomb/dispersion split has been identified as the cause. Not changed.
- **N basicity by environment:** against MP2 the conjugated-N factor `Nconj` fits at 0.3 to 0.5 (aniline, 2-aminopyridine), the GFN2 fit gave 0.15. The N factors in the switch stay provisional. A new force field needs an acceptor strength that depends on the N environment (amine, aromatic, amide) and is fitted to a correlated reference, not GFN2.
- **Many-body water at the receptor:** 12 waters at the relaxed receptor, water-water part GFN-FF -31, GFN2 -39 kcal/mol. Not analysed; pair-additive HB/Coulomb is suspected, not tested.
- **Hybrid use:** the solvent part of `gfn2-in-gfnff` is only as good as these terms; the cross factors `hb_scale_cross` and `hb_basicity_scale` are GFN2 fits, not validated on other receptors, nor against GFN2 along the unbinding coordinate (umbrella series, COM distance: [UMBRELLA_Q.md](UMBRELLA_Q.md)).

Raw data: vault Labor entries 2026-12-20 12 30 and 2026-12-21 09 00.

## How to add to this list

An entry belongs here when an **external** reference (r²SCAN-3c, GFN2, DLPNO, experiment)
has been consulted and shows the reference implementation to be wrong — not merely different
from curcuma. Record the numbers, not the impression.
