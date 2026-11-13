# rev-gfnff: the oxonium centre (H3O+, R-OH2+) - diagnosis and opt-in rules (Nov 13, 2026)

🤖 AI-generated, ⚙️ machine-tested, **not** human production tested. Branch `feature/h3o-monomer` on 15fd8249; scripts and raw
data in the session scratchpad `fable_h3o/` (orca_ref.py, diag.py, scan2.py, eval_ox.py, fd_ox.py, perm_ox.py, accept_ox.py,
pa26_geom.py), report `fable_h3o/BERICHT.md`. Switches off by default; gfnff and revgfnff are bitwise unchanged.

## 1. Finding

GFN-FF H3O+ (gfnff and revgfnff) is planar with r(O-H) = 1.022 / 1.025 A; r2SCAN-3c (TightOpt, this work) is pyramidal, sum of
H-O-H angles 335.1 deg, r = 0.981 A, inversion barrier +1.88 kcal/mol (CH3OH2+ 335.9 deg / 0.977 A / +2.37; NH3 317.9 / 1.014 /
+5.61; all n = 1). The reference geometry lies 7.27 kcal/mol (gfnff 6.36) above the force-field minimum, which enters the WATER27
H3O+ reactions as a one-body error (REV_GFNFF_ANION_HB.md section 5.1). Per-term scans at fixed geometry, kcal/mol, revgfnff
(gfnff is identical for these terms):

| scan | Angle | Coulomb | Repulsion | Bond | total | what it says |
|---|---|---|---|---|---|---|
| H3O+ pyramid 337 deg -> planar, r 0.98 | +4.13 | -7.68 | -0.26 | 0 | **-3.81** | the three +0.515 e hydrogens flatten it; the generic sp3 angle (theta0 109.5) cannot hold |
| NH3 320 -> 360 deg, r 1.015 | +6.60 | -1.80 | -0.72 | 0 | +4.13 | held by the saturated-N angle rule theta0 = 104; the sat-N inversion term adds 0.05 |
| H3O+ O-H 0.98 -> 1.02 A, pyramid | -0.05 | +4.23 | -7.79 (bonded) | +1.36 | -2.51 | the bond well is flat at 0.98 (its minimum is 0.985), the bonded repulsion pushes out |
| H2O O-H 0.962 -> 0.982 A | -0.01 | +0.87/bond | -1.71/bond | +0.93/bond | +0.02/bond | the water bond well pulls in (minimum below 0.92 A) and balances the repulsion |

- Pyramid: the reference has no angle rule for a three-coordinate oxygen (gfnff_ini.f90:1582-1598 covers nn = 2 only), so it gets
  the generic theta0 = 109.5 with the generic force constant and no inversion term (the out-of-plane list takes pi atoms and N
  only, gfnff_ini.f90:1836-1900). Counter-question: is the Coulomb drive itself the defect (q_H = +0.515 too large)? Not tested; a
  smaller q_H would change every ion-water pair energy that `hb_qassist` was just fitted on, so the angle side was chosen.
- Bond: the dynamic bond length r0 = (r0_O + cnfak_O CN_O + r0_H + cnfak_H CN_H) ff (gfnff_rab.f90:147-152) with cnfak_O =
  0.3047 bohr per coordination unit (N 0.0975, three times smaller) gives the three-coordinate oxygen a radius 0.3 bohr larger than
  water's: the oxonium bond-well minimum sits at 0.985 A where water's is below 0.92, and the bonded repulsion (same in both) sets
  the equilibrium at 1.025. Counter-question: NH4+ has the same CN rule and is right (1.019 / 1.027 vs 1.025) - because cnfak_N is
  small; OH- (0.972 vs 0.965) and H2O (0.962) are right too, so the defect is specific to a three-coordinate O.

## 2. The rules (opt-in, revgfnff only, PARAMs in `gfnff.h`, `GFNFF::isOxoniumCentre()`)

Centre: oxygen with exactly three bonded neighbours, not a pi atom, none of its hydrogens bonded to a second atom (a shared proton
as in the one-fragment Zundel H5O2+ excludes both oxygens, which then keep the reference terms; TODO #26 (ii)).

| switch | rule | origin of the number |
|---|---|---|
| `rev_oxonium_angle_r0` 104 | theta0 of the X-O-Y angles, f2 = 0.40 + 0.19 nH + 0.25 nO + 0.01 nC (nH, nO, nC over the two outer atoms) | the reference's saturated-N rule (gfnff_ini.f90:1528-1533); O+ with three bonds is isoelectronic with N |
| `rev_oxonium_angle_f2` 0.7 | + k per H-O-H angle (one H...H pair) | fitted on H3O+ alone (n = 1): k = 0.6 / 0.72 / 0.85 give 339 / 337 / 335 deg; the N rule alone (k = 0) leaves H3O+ at 357 but puts CH3OH2+ / EtOH2+ right (337 / 335), so the extra stiffness counts the H...H pairs the Coulomb repulsion acts between |
| `rev_oxonium_cn_scale` 0.32 | r_O = r0_O + cnfak_O (2 + s (CN_O - 2)), r0_base shifted and cnfak scaled so the CN gradient path is unchanged | s = cnfak_N / cnfak_O; s = 1 (off) 1.025 A, 0.32 0.985 to 0.989 A, 0 0.966 A |

Effect on the monomers (revgfnff, LBFGS verytight from the r2SCAN-3c geometry; sum of angles deg / r(O-H) A / E(reference
geometry) - E(FF minimum) kcal/mol):

| species | r2SCAN-3c | rev (off) | rev + rules | note |
|---|---|---|---|---|
| H3O+ | 335.1 / 0.981 / 0 | 360.0 / 1.025 / 7.27 | **337.3 / 0.989 / 0.12** | fit target |
| CH3OH2+ | 335.9 / 0.977 / 0 | 345.2 / 1.016 / 3.31 | 334.2 / 0.986 / 1.67 | hold-out |
| EtOH2+ (PA26 ethanolp) | 332.6 / 0.977 / 0 | 343.7 / 1.016 / 5.00 | 331.9 / 0.986 / 4.34 | hold-out; the remaining 4.3 is the ethyl frame, not the O centre |
| H2O, OH-, NH3, NH4+ | | | bitwise unchanged | not a centre |
| H3O+ inversion barrier (fixed r 0.98) | +1.88 | -3.81 | +3.87 | too stiff: the angle term cannot give both the minimum and a soft inversion against the Coulomb drive |

## 3. Effect on the sets (MAD kcal/mol, error = computed - reference, `hb_qassist` auto = on in every revgfnff column)

| set | n | rev | rev + rules | rev + rules + `hb_coop_k_dd_q 1.66` | gfnff |
|---|---|---|---|---|---|
| WATER27 H3O+ | 5 | 7.81 (signed +4.87) | 5.51 (+5.51) | **3.92 (-0.33)** | 27.84 |
| per reaction 015 / 016 / 017 / 018 / 019 | | -1.8 / +9.7 / +17.1 / +5.0 / -5.6 | +5.5 / +4.9 / +12.5 / +2.9 / +1.7 | +5.5 / +0.9 / +2.6 / -7.3 / -3.4 | |
| WATER27 027 (H2O8 -> H3O+(H2O)6 OH-) | 1 | 33.6 | 44.5 | 44.5 | 40.4 |
| WATER27 neutral / OH- | 14 / 7 | 5.77 / 12.75 | bitwise | bitwise | 13.38 / 30.03 |
| AHB21 | 21 | 11.08 | bitwise | bitwise | 10.32 |
| S66, S22, CARBHB12, SCONF, ACONF, BUT14DIOL, Amino20x4, PCONF21 | 294 reactions | | bitwise | bitwise | |

Exactly 5 of 607 structures change (H3Op, H3OpH2O2, H3OpH2O3, H3OpH2O63d, H3OpH2O6OHm); the Zundel dimer (015) and the 2d
hexamer (019) contain shared protons and are untouched, so their reactions move by the monomer alone (+7.27). The 015 and 019
errors turn positive: the dimer's H3O+ is now excluded although it is still a hydronium with two free O-H; a rule for the
shared-proton centre is the open part. Rule A/B: rev + rules stays far better than gfnff on every set.

## 4. Acceptance (CPU, machine, binary 9200df62)

- Bitwise with the switches at their defaults: 1214/1214 energies of the 607 structures (rev and gfnff) against the 15fd8249
  binary; 7 structures x gfnff/revgfnff x 1/4 threads energy and gradient md5 28/28.
- FD gate of the fully assembled gradient with the rules on (Richardson h = 0.002 / 0.001 A, revgfnff): H3O+ 3.7e-11 Eh/A,
  H3O+(H2O)3 2.0e-11, CH3OH2+ 1.3e-11, EtOH2+ 1.3e-11, Zundel dimer 4.0e-11 (limits 1.5e-8 to 1e-7).
- Atom permutation (3 each): H3O+(H2O)3 2e-15 Eh, H3O+ 1e-15; EtOH2+ 1.5e-10 - the same 1.5e-10 without the switches (EEQ
  order noise, pre-existing).
- `make GenerateParams` without warnings.
- Not run: ctest, liquid, MD, periodic cell, GPU (revgfnff is CPU-only), R2OH+ (no H-O-H angle, no reference), Mg/Ca etc.

## 5. Not implemented / open

An inversion (out-of-plane) term for the oxonium centre, which would separate the minimum from the barrier; the shared-proton
centre; a check of q_H against a reference charge model; the 3d hexamer with dd (-7.3) and 027 (+44.5) need the pair/three-body
side revisited now that the one-body error is gone.
