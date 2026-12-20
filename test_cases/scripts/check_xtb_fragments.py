#!/usr/bin/env python3
"""Claude Generated (Dec 2026): fragment-wise GFN2 (-xtb.fragment_mode porth2) and pair decomposition (gfn2-pairs) on
the acetic acid dimer (2 x 8 atoms). AI-generated, machine-tested. docs/XTB_FRAGMENTS.md, docs/XTB_PAIRS.md.

Checks: gfn2-pairs at a large cutoff equals gfn2 (two molecules: the pair is the whole system), porth2 within 10 mEh of
gfn2 and its gradient against central finite differences of its own energy, refusals (open shell, bad fragment sizes,
unit-cell-free only), and Hessian-free thread independence of the porth2 single point (1 vs 4 threads, parallel objects).
Usage: check_xtb_fragments.py <curcuma> <source dir>
"""
import os, subprocess, sys, tempfile

BIN, SRC = sys.argv[1], sys.argv[2]
XYZ = os.path.join(SRC, "test_cases/structures/clusters/acetic-acid-dimer.xyz")
fails = 0


def check(ok, what):
    global fails
    print(("  PASS  " if ok else "  FAIL  ") + what)
    if not ok:
        fails += 1


def read_xyz(path):
    L = open(path).read().split("\n")
    n = int(L[0])
    return [[l.split()[0]] + [float(x) for x in l.split()[1:4]] for l in L[2:2 + n]]


def write_xyz(path, atoms):
    with open(path, "w") as f:
        f.write("%d\n\n" % len(atoms))
        for a in atoms:
            f.write("%s %.10f %.10f %.10f\n" % tuple(a))


def run(atoms, extra, gradient=False, threads=1):
    d = tempfile.mkdtemp(prefix="xtbfrag_")
    write_xyz(os.path.join(d, "s.xyz"), atoms)
    cmd = [BIN, "-sp", "s.xyz", "-threads", str(threads), "-no_bmt", "-verbosity", "0", "-dump_gradient", "g.txt"] + extra
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
    g = os.path.join(d, "g.txt")
    if p.returncode != 0 or not os.path.exists(g):
        return None
    e, grad = None, []
    for l in open(g):
        if l.startswith("# energy"):
            e = float(l.split()[2])
        elif not l.startswith("#") and l.strip():
            grad.append([float(x) for x in l.split()])
    return e, grad


atoms = read_xyz(XYZ)
FR = ["-method", "gfn2", "-xtb.fragment_mode", "porth2", "-xtb.fragment_sizes", "8,8"]
full = run(atoms, ["-method", "gfn2"])
pairs = run(atoms, ["-method", "gfn2-pairs", "-xtb.pair_cutoff", "100"])
frag = run(atoms, FR)
check(full and pairs and abs(full[0] - pairs[0]) < 1e-9, "gfn2-pairs (cutoff 100) = gfn2 on a two-molecule system: dE = %s" % (abs(full[0] - pairs[0]) if full and pairs else "n/a"))
if full and pairs:
    check(max(abs(a - b) for r, s in zip(full[1], pairs[1]) for a, b in zip(r, s)) < 1e-8, "gfn2-pairs gradient = gfn2 gradient (1e-8)")
check(full and frag and abs(full[0] - frag[0]) < 1e-2, "porth2 within 10 mEh of gfn2: dE = %s" % (abs(full[0] - frag[0]) if full and frag else "n/a"))

if frag:
    worst = 0.0
    for i, k in ((0, 0), (3, 1), (12, 2)):
        h = 0.005
        e = []
        for s in (+1, -1):
            a2 = [list(a) for a in atoms]
            a2[i][k + 1] += s * h
            r = run(a2, FR)
            e.append(r[0] if r else float("nan"))
        worst = max(worst, abs((e[0] - e[1]) / (2 * h) - frag[1][i][k]))
    check(worst < 1e-4, "porth2 gradient against central finite differences (3 components): %.2e Eh/A <= 1e-4" % worst)

t4 = run(atoms, FR, threads=4)
check(frag and t4 and abs(frag[0] - t4[0]) < 1e-9, "porth2 energy with 1 and 4 threads agrees")

check(run(atoms, FR + ["-spin", "2"]) is None, "fragment mode refuses -spin 2")
check(run(atoms, ["-method", "gfn2", "-xtb.fragment_mode", "porth2", "-xtb.fragment_sizes", "8,9"]) is None, "fragment sizes above the atom count are refused")
check(run(atoms, ["-method", "gfn2", "-xtb.fragment_mode", "porth2"]) is None, "fragment_mode without fragment_sizes is refused")

# two XTB objects at once must not disturb each other: a plain gfn2 run next to a fragment run
import concurrent.futures as cf
with cf.ThreadPoolExecutor(2) as ex:
    f1 = ex.submit(run, atoms, FR)
    f2 = ex.submit(run, atoms, ["-method", "gfn2"])
    r1, r2 = f1.result(), f2.result()
check(r1 and r2 and abs(r1[0] - frag[0]) < 1e-9 and abs(r2[0] - full[0]) < 1e-9, "concurrent fragment and plain runs keep their own results")

# Hessian: several XTB objects run in parallel inside one process (previously a data race through globals)
def freqs(threads):
    d = tempfile.mkdtemp(prefix="xtbfrag_h_")
    write_xyz(os.path.join(d, "s.xyz"), atoms)
    p = subprocess.run([BIN, "-hessian", "s.xyz", "-method", "gfn2", "-xtb.fragment_mode", "porth2", "-xtb.fragment_sizes", "8,8",
                        "-threads", str(threads), "-no_bmt", "-verbosity", "1"], cwd=d, capture_output=True, text=True, timeout=900)
    out = p.stdout.split("Vibrational Frequencies")[-1] if p.returncode == 0 else ""
    import re
    return [float(re.sub(r"\(.*\)", "", x)) * (-1 if "(i)" in x else 1) for x in out.split() if re.fullmatch(r"\d+\.\d+(\(i\)|\(\*\))?", x)][:60]

f1, f8 = freqs(1), freqs(8)
check(len(f1) > 20 and len(f1) == len(f8) and max(abs(a - b) for a, b in zip(f1, f8)) < 0.5,
      "porth2 Hessian frequencies agree for 1 and 8 threads (parallel XTB objects)")

print("%d check(s) failed" % fails if fails else "all checks passed")
sys.exit(1 if fails else 0)
