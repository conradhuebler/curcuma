#!/usr/bin/env python3
"""xtb_local_density: -large_system_mode local against the SCF without the approximation, and against finite differences.

Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
Claude Generated (Dec 2026). docs/SQM_LOCAL_DENSITY_2026-12.md

Usage: xtb_local_density.py <curcuma> <complex.xyz> <triose.xyz>

complex: small gap (0.3 eV with gfn2), all orbitals reach over all blocks.
alkoxides: the two trioses without a proton each, charge -2.
triose: two molecules side by side, more than the 200 functions the solver needs. The solver fills the orbitals as at 0 K.
"""
import os, re, subprocess, sys, tempfile

BOHR = 0.529177210903
curcuma = os.path.abspath(sys.argv[1])


def read(path, copies=1):
    lines = open(path).read().splitlines()
    one = [l.split()[:4] for l in lines[2:2 + int(lines[0])]]
    return [[a[0], float(a[1]) + 25.0 * c, float(a[2]), float(a[3])] for c in range(copies) for a in one]


systems = {"complex": read(sys.argv[2]), "triose2": read(sys.argv[3], 2)}


def dist(a, b):
    return sum((a[k] - b[k]) ** 2 for k in (1, 2, 3)) ** 0.5


def alkoxides(x):
    """Without the hydrogen of the first and of the last hydroxyl group: charge -2, one for each molecule."""
    oh = [j for a in x if a[0] == "O" for j, b in enumerate(x) if b[0] == "H" and dist(a, b) < 1.15]
    return [a for i, a in enumerate(x) if i not in (oh[0], oh[-1])]


systems["alkoxides"] = alkoxides(systems["triose2"])
charge = {"alkoxides": "-2"}
keep = tempfile.TemporaryDirectory(prefix="local_density_")   # removed at the end
work = keep.name
bad = 0


def run(system, name, *flags, move=None, gradient=False, kelvin="0", env=None):
    """Energy, gradient (list of 3 nat) and output of a single point."""
    d = os.path.join(work, system + name)
    os.makedirs(d, exist_ok=True)
    x = [list(a) for a in systems[system]]
    if move:
        x[move[0]][1 + move[1]] += move[2]
    with open(os.path.join(d, "m.xyz"), "w") as f:
        f.write("%d\n\n" % len(x) + "".join("%s %.10f %.10f %.10f\n" % tuple(a) for a in x))
    cmd = [curcuma, "-sp", "m.xyz", "-no_bmt", "-threads", "4", "-scf_threshold", "1e-9", "-electronic_temperature", kelvin, "-charge", charge.get(system, "0"), *flags]
    if gradient:
        cmd += ["-dump_gradient", "g.txt"]
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, stdin=subprocess.DEVNULL, env=dict(os.environ, **(env or {})))
    out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
    e = re.findall(r"Single Point Energy = (-?\d+\.\d+)", out)
    g = None
    if gradient and os.path.exists(os.path.join(d, "g.txt")):
        g = []
        for l in open(os.path.join(d, "g.txt")):
            v = l.split()
            if len(v) >= 3 and not l.startswith("#"):
                g += [float(t) for t in v[-3:]]
    return (float(e[-1]) if e and r.returncode == 0 else None), g, out


def check(ok, text):
    global bad
    bad += not ok
    print(("PASS  " if ok else "FAIL  ") + text)


for system, method in (("complex", "gfn2"), ("triose2", "gfn2"), ("triose2", "gfn1"), ("complex", "gfn1"), ("alkoxides", "gfn2"), ("alkoxides", "gfn1")):
    name = system + " " + method
    local = ["-method", method, "-large_system_mode", "local"]
    e0, g0, _ = run(system, method, "-method", method, gradient=True)
    e1, g1, out = run(system, method + "_local", *local, gradient=True)
    if "local is not used: this build" in out:
        print("SKIP: no kernel for the blocks of atom pairs in this build")
        sys.exit(77)
    check("local is not used" not in out and "eigensolves of the whole matrix instead" not in out, name + ": the solver took every step")
    check(e0 is not None and e1 is not None and abs(e1 - e0) < 1e-6, "%s: energy %s, eigensolves %s" % (name, e1, e0))
    ok = bool(g0 and g1) and len(g0) == len(g1) == 3 * len(systems[system])
    check(ok and max(abs(a - b) for a, b in zip(g0, g1)) < 5e-6, name + ": gradient" + (", largest difference %.1e" % max(abs(a - b) for a, b in zip(g0, g1)) if ok else " missing"))
    if method == "gfn2" and ok:
        h, nat = 0.002, len(systems[system])   # Angstrom
        for atom, axis in ((3, 0), (nat // 2, 1), (nat - 5, 2)):
            p, m = (run(system, "fd", *local, move=(atom, axis, t))[0] for t in (h, -h))
            fd = (p - m) / (2 * h) if p is not None and m is not None else float("nan")
            check(abs(fd - g1[3 * atom + axis]) < 1e-5, "%s: atom %d axis %d, difference quotient %.7f, gradient %.7f" % (name, atom, axis, fd, g1[3 * atom + axis]))

# the kernels for processors without AVX-512, there without the split eigensolve as well
for system, method, tiles in (("complex", "gfn2", "avx2"), ("triose2", "gfn1", "avx2"), ("triose2", "gfn2", "plain")):
    flags = ["-method", method, "-large_system_mode", "local"]
    e0, g0, _ = run(system, method + "_local", *flags, gradient=True)
    e1, g1, out = run(system, method + tiles, *flags, gradient=True, env={"CURCUMA_AVX512_PRODUCT": "0", "CURCUMA_TILES": tiles})
    ok = bool(g0 and g1) and max(abs(a - b) for a, b in zip(g0, g1)) < 1e-7 and abs(e0 - e1) < 1e-7
    check(ok and "eigensolves of the whole matrix instead" not in out, "%s %s: kernel %s, energy %s and %s" % (system, method, tiles, e1, e0))

e2, _, out = run("triose2", "radical", "-method", "gfn2", "-large_system_mode", "local", "-spin", "2", "-scf_allow_unconverged", "true")
check("is not used: open shell" in out and e2 is not None, "open shell: warning and eigensolves")
charge["triose2"] = "2"   # two electrons less, but no atom to take them from: no gap
e4, _, _ = run("triose2", "cation0", "-method", "gfn2", kelvin="300")
e5, _, out = run("triose2", "cation", "-method", "gfn2", "-large_system_mode", "local", kelvin="300")
check("eigensolves of the whole matrix instead" in out and e4 is not None and e5 is not None and abs(e4 - e5) < 1e-7, "no gap: warning and eigensolves, %s and %s" % (e5, e4))
charge["triose2"] = "0"
e3, _, out = run("triose2", "reach", "-method", "gfn2", "-large_system_mode", "local", "-large_system_reach_bohr", "0")
check(e3 is None, "reach 0 is an error")
print("FAILED" if bad else "ALL CHECKS PASSED")
sys.exit(1 if bad else 0)
