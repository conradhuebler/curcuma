#!/usr/bin/env python3
"""Claude Generated (Dec 2026): ctest gfnff_pair_repulsion.

Checks the opt-in intermolecular pair repulsion `-gfnff.pair_repulsion` (docs/REV_GFNFF_TODO.md entry 22) on a
CHCl3 dimer: off = reference energy; on raises the energy; a single molecule is unchanged (only pairs of different
fragments); the gradient of the assembled energy equals central differences (Richardson, 4 components); a region
that makes every pair inside-inside switches the term off; a malformed specification is an error.
Usage: check_gfnff_pair_repulsion.py <curcuma binary>
"""
import math, os, subprocess, sys, tempfile

B = sys.argv[1]
SPEC = "Cl-H:56350:4.3"
mol = []  # CHCl3: C at the origin, H on +z, three Cl tetrahedrally
c = math.cos(math.radians(109.5)); s = math.sin(math.radians(109.5))
mol.append(["C", 0.0, 0.0, 0.0]); mol.append(["H", 0.0, 0.0, 1.07])
for k in range(3):
    a = math.radians(120 * k)
    mol.append(["Cl", 1.76 * s * math.cos(a), 1.76 * s * math.sin(a), 1.76 * c])
cl = mol[2]; h = mol[1]
d = [cl[i + 1] - h[i + 1] for i in range(3)]; n = math.sqrt(sum(x * x for x in d)); u = [x / n for x in d]
t = [d[i] + 2.4 * u[i] for i in range(3)]
dimer = mol + [[x[0]] + [x[i + 1] + t[i] for i in range(3)] for x in mol]
mind = min(math.dist(a[1:], b[1:]) for a in mol for b in dimer[5:])
assert mind > 1.7, "test geometry overlaps (%.2f A)" % mind


def run(atoms, args, grad=False):
    with tempfile.TemporaryDirectory() as d_:
        with open(d_ + "/s.xyz", "w") as f:
            f.write("%d\n\n" % len(atoms))
            for a in atoms:
                f.write("%s %.10f %.10f %.10f\n" % tuple(a))
        cmd = [B, "-sp", "s.xyz", "-method", "gfnff", "-threads", "1", "-no_bmt", "-verbosity", "0"] + args
        if grad:
            cmd += ["-dump_gradient", "g.txt"]
        p = subprocess.run(cmd, cwd=d_, capture_output=True, text=True)
        if p.returncode != 0 and not grad:
            return None, p.stdout + p.stderr
        e = None; g = []
        if os.path.exists(d_ + "/g.txt"):
            for l in open(d_ + "/g.txt"):
                if l.startswith("# energy"): e = float(l.split()[2])
                elif not l.startswith("#") and l.strip(): g.append([float(x) for x in l.split()])
        if e is None:
            import re
            m = re.search(r"Single Point Energy = (\S+)", p.stdout)
            e = float(m.group(1)) if m else None
        return e, g


fail = []
e0, _ = run(dimer, [])
e1, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC])
print("dimer E off %.8f  on %.8f  (+%.3f kcal/mol)" % (e0, e1, (e1 - e0) * 627.5095))
if not (e1 - e0) * 627.5095 > 0.5: fail.append("energy not raised")
m0, _ = run(mol, []); m1, _ = run(mol, ["-gfnff.pair_repulsion", SPEC])
if abs(m1 - m0) > 1e-12: fail.append("single molecule changed by %.2e" % (m1 - m0))
r0, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":x", "-gfnff.pair_repulsion_region", "6-10"])
if abs(r0 - e1) > 1e-12: fail.append("scope x with region 6-10 (cross pairs) differs from no scope")
r1, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":x", "-gfnff.pair_repulsion_region", "1-10"])
if abs(r1 - e0) > 1e-12: fail.append("scope x with region = all atoms must switch the term off")
r2, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":o", "-gfnff.pair_repulsion_region", "6-10"])
if abs(r2 - e0) > 1e-12: fail.append("scope o with a region over one molecule must not act on the cross pairs")
r3, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":o"])
if abs(r3 - e1) > 1e-12: fail.append("scope o without region acts on every pair")
x1, _ = run(dimer, ["-gfnff.xbond", "true"])
if abs(x1 - e0) > 1e-12: fail.append("xbond true differs from the reference")
x0, _ = run(dimer, ["-gfnff.xbond", "false"])
print("dimer E xbond off %.8f (reference %.8f)" % (x0, e0))
if x0 is None: fail.append("xbond false does not run")
bad, msg = run(dimer, ["-gfnff.pair_repulsion", "Cl-H:abc"])
if bad is not None: fail.append("malformed specification accepted")
# FD gate on the assembled energy
_, g = run(dimer, ["-gfnff.pair_repulsion", SPEC, "-gfnff.xbond", "false"], grad=True)
worst = 0.0
for i, k in ((2, 0), (1, 2), (6, 1), (9, 2)):
    def e(h_):
        a = [list(x) for x in dimer]; a[i][k + 1] += h_
        return run(a, ["-gfnff.pair_repulsion", SPEC, "-gfnff.xbond", "false"])[0]
    fd = lambda h_: (e(h_) - e(-h_)) / (2 * h_)
    f1, f2 = fd(0.004), fd(0.008)
    rich = (4 * f1 - f2) / 3
    err = abs(rich - g[i][k]); worst = max(worst, err)
    print("atom %d comp %d analytic %.8f fd %.8f diff %.2e" % (i + 1, k, g[i][k], rich, err))
if worst > 1e-5: fail.append("FD gradient %.2e Eh/A" % worst)
# scoped H-bond factors on a water dimer (region = molecule 1): every triple is a cross triple
w1 = [["O", 0.0, 0.0, 0.0], ["H", 0.9572, 0.0, 0.0], ["H", -0.24, 0.9266, 0.0]]
wd = w1 + [["O", 2.85, 0.1, 0.2], ["H", 3.4, 0.7, -0.3], ["H", 3.4, -0.6, 0.6]]
REG = ["-gfnff.pair_repulsion_region", "1-3"]
w0, _ = run(wd, [])
wh, _ = run(wd, ["-gfnff.hb_scale", "0"])
print("water dimer E %.8f, hb_scale 0 %.8f (HB %.2f kcal/mol)" % (w0, wh, (w0 - wh) * 627.5095))
if not (w0 - wh) * 627.5095 < -0.5: fail.append("water dimer has no H-bond energy")
wc, _ = run(wd, REG + ["-gfnff.hb_scale_cross", "0"])
if abs(wc - wh) > 1e-10: fail.append("hb_scale_cross 0 differs from hb_scale 0 on a cross-only dimer: %.3e" % (wc - wh))
wo, _ = run(wd, REG + ["-gfnff.hb_scale_inside", "0", "-gfnff.hb_scale_outside", "0"])
if abs(wo - w0) > 1e-10: fail.append("inside/outside factors changed a cross-only dimer: %.3e" % (wo - w0))
_, gw = run(wd, REG + ["-gfnff.hb_scale_cross", "0.3"], grad=True)
for i, k in ((0, 0), (1, 0), (3, 1), (5, 2)):
    def ew(h_):
        a = [list(x) for x in wd]; a[i][k + 1] += h_
        return run(a, REG + ["-gfnff.hb_scale_cross", "0.3"])[0]
    f1 = (ew(0.004) - ew(-0.004)) / 0.008; f2 = (ew(0.008) - ew(-0.008)) / 0.016
    rich = (4 * f1 - f2) / 3; err = abs(rich - gw[i][k]); worst = max(worst, err)
    print("water atom %d comp %d analytic %.8f fd %.8f diff %.2e" % (i + 1, k, gw[i][k], rich, err))
if worst > 1e-5: fail.append("FD gradient (scoped HB) %.2e Eh/A" % worst)

# hb_basicity_scale (Dec 2026): NH3...H2O, GFN2-optimised geometry; N factor acts on the N acceptor only
nh = [["N", 0.0, 0.0, 0.0], ["H", 0.0, 0.94, 0.38], ["H", 0.814, -0.47, 0.38], ["H", -0.814, -0.47, 0.38],
      ["O", 0.0, 0.0, -2.85], ["H", 0.0, 0.0, -1.88], ["H", 0.93, 0.0, -3.1]]
BS = "-gfnff.hb_basicity_scale"
e1, _ = run(nh, [])
eN1, _ = run(nh, [BS, "N:1.0"])
eN5, _ = run(nh, [BS, "N:0.5"])
eN0, _ = run(nh, [BS, "N:0"])
if abs(e1 - eN1) > 1e-10: fail.append("hb_basicity_scale N:1 differs from the default: %.3e" % (e1 - eN1))
if not (eN0 > eN5 > e1): fail.append("NH3...H2O energy not monotonic in the N basicity factor: %.6f %.6f %.6f" % (e1, eN5, eN0))
wA, _ = run(wd, [])
wB, _ = run(wd, [BS, "N:0.5;C:0.5;S:3"])
if abs(wA - wB) > 1e-10: fail.append("a factor on N/C/S changed a water dimer (O acceptor only): %.3e" % (wA - wB))
wC, _ = run(wd, [BS, "O:0.5"])
if not wC > wA + 1e-4: fail.append("O:0.5 did not weaken the water dimer H-bond")
if run(nh, [BS, "Xx:0.5"])[0] is not None: fail.append("unknown element in hb_basicity_scale not refused")
if run(nh, [BS, "N:-1"])[0] is not None: fail.append("negative factor not refused")
if run(nh, [BS, "N0.5"])[0] is not None: fail.append("malformed item not refused")
_, gn = run(nh, [BS, "N:0.5"], grad=True)
worst = 0.0
for i, k in ((0, 2), (4, 2), (5, 2), (6, 0)):
    def en(h_):
        a = [list(x) for x in nh]; a[i][k + 1] += h_
        return run(a, [BS, "N:0.5"])[0]
    f1 = (en(0.004) - en(-0.004)) / 0.008; f2 = (en(0.008) - en(-0.008)) / 0.016
    worst = max(worst, abs((4 * f1 - f2) / 3 - gn[i][k]))
print("hb_basicity_scale N:0.5 FD gradient worst %.2e" % worst)
if worst > 1e-5: fail.append("FD gradient (hb_basicity_scale) %.2e Eh/A" % worst)

# Nconj (Dec 2026): N with three neighbours in a pi system (aniline); aliphatic NH3 must not change
an = [["C", 1.355398, -0.000001, 0.104098], ["C", 0.653206, 1.200727, 0.045764], ["C", -0.723585, 1.196374, -0.067329],
      ["C", -1.418273, -0.000010, -0.125630], ["C", -0.723581, -1.196386, -0.067329], ["C", 0.653201, -1.200724, 0.045770],
      ["H", 1.194326, 2.135231, 0.092778], ["H", -1.256735, 2.134613, -0.112439], ["H", -2.493794, -0.000003, -0.215942],
      ["H", -1.256728, -2.134613, -0.112438], ["H", 1.194350, -2.135214, 0.092784], ["N", 2.739169, 0.000001, 0.297236],
      ["H", 3.202120, 0.840897, -0.017596], ["H", 3.202128, -0.840898, -0.017579], ["O", 3.276545, -0.000004, 3.176672],
      ["H", 2.934544, 0.000008, 2.270685], ["H", 4.232908, 0.000001, 3.110495]]
a5, _ = run(an, [BS, "N:0.5"])
a3, _ = run(an, [BS, "N:0.5;Nconj:0.3"])
a0, _ = run(an, [BS, "N:0.5;Nconj:0"])
if not (a0 > a3 > a5): fail.append("aniline...H2O not monotonic in Nconj: %.6f %.6f %.6f" % (a5, a3, a0))
n5, _ = run(nh, [BS, "N:0.5"])
n3, _ = run(nh, [BS, "N:0.5;Nconj:0"])
if abs(n5 - n3) > 1e-10: fail.append("Nconj changed NH3...H2O (no pi system): %.3e" % (n5 - n3))
if run(an, [BS, "Nconj:-1"])[0] is not None: fail.append("negative Nconj not refused")
# the amino H atoms are left out on purpose: the inversion term of N sorts its neighbours from the geometry, a displacement
# of 0.004 A can flip the order and then the FD differs by up to 1e-4 Eh/A (docs/HYBRID_QM_FF.md)
_, ga = run(an, [BS, "N:0.5;Nconj:0.15"], grad=True)
worst = 0.0
for i, k in ((11, 0), (11, 2), (14, 2), (15, 2)):
    def en(h_):
        a = [list(x) for x in an]; a[i][k + 1] += h_
        return run(a, [BS, "N:0.5;Nconj:0.15"])[0]
    f1 = (en(0.004) - en(-0.004)) / 0.008; f2 = (en(0.008) - en(-0.008)) / 0.016
    worst = max(worst, abs((4 * f1 - f2) / 3 - ga[i][k]))
print("hb_basicity_scale Nconj FD gradient worst %.2e" % worst)
if worst > 1e-5: fail.append("FD gradient (Nconj) %.2e Eh/A" % worst)

if fail:
    print("FAIL:", "; ".join(fail)); sys.exit(1)
print("OK")
