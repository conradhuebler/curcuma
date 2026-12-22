#!/usr/bin/env python3
"""P1 parity runner (Claude Generated, Dec 22, 2026): old vs new curcuma binary over MOR41, GMTKN55, S30L-CI.
usage: p1_run.py OLD NEW OUTCSV JOBS [--sample N] [--extra "flags"]
Per structure and binary: fresh scratch dir, -sp -method gfnff -threads 1. Writes CSV: set,name,e_old,e_new,t_old,t_new."""
import concurrent.futures as cf, os, re, shutil, subprocess, sys, tempfile, time, random
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
E_RE = re.compile(r"^# energy\s+(-?\d+\.\d+)", re.M)
BOHR = 0.52917721067

def read_coord(path):
    atoms, in_c = [], False
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s: continue
        if s.startswith("$"):
            in_c = s.startswith("$coord"); continue
        if in_c:
            p = s.split()
            if len(p) >= 4: atoms.append((p[3].capitalize(), *(float(x) * BOHR for x in p[:3])))
    return atoms

def chrg_spin(d):
    c = s = 0
    for name in (".CHRG", ".UHF"):
        f = d / name
        if f.exists():
            try: v = int(f.read_text().split()[0])
            except Exception: v = 0
            if name == ".CHRG": c = v
            else: s = v
    return c, s

def structures():
    out = []
    for p in sorted((REPO / "test_cases/MOR41-testset").rglob("*.xyz")):
        out.append(("mor41", str(p.relative_to(REPO / "test_cases/MOR41-testset")), p.read_text(), *chrg_spin(p.parent)))
    for p in sorted((REPO / "test_cases/GMTKN55-testset").rglob("struc.xyz")):
        out.append(("gmtkn55", str(p.parent.relative_to(REPO / "test_cases/GMTKN55-testset")), p.read_text(), *chrg_spin(p.parent)))
    root = REPO / "test_cases/s30lci_test_set"
    for i in range(1, 31):
        for part in ("A", "B", "AB"):
            d = root / str(i) / part
            if not (d / "coord").exists(): continue
            at = read_coord(d / "coord")
            txt = f"{len(at)}\nS30LCI {i} {part}\n" + "".join(f"{e} {x:.10f} {y:.10f} {z:.10f}\n" for e, x, y, z in at)
            out.append(("s30lci", f"{i}/{part}", txt, *chrg_spin(d)))
    return out

def run_one(binary, txt, c, s, extra):
    with tempfile.TemporaryDirectory(dir=os.environ.get("P1_TMP")) as td:
        (Path(td) / "struc.xyz").write_text(txt)
        cmd = [binary, "-sp", "struc.xyz", "-method", "gfnff", "-threads", "1", "-no_bmt", "-verbosity", "1", "-dump_gradient", "g.txt"] + extra
        if c: cmd += ["-charge", str(c)]
        if s: cmd += ["-spin", str(s)]
        t0 = time.time()
        try: out = subprocess.run(cmd, cwd=td, capture_output=True, text=True, timeout=1200).stdout
        except subprocess.TimeoutExpired: return None, 1200.0, None
        dt = time.time() - t0
        try: g = (Path(td) / "g.txt").read_text()
        except Exception: return None, dt, None
        m = E_RE.findall(g)
        return (m[-1] if m else None), dt, g

def main():
    old, new, outcsv, jobs = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    sample = int(sys.argv[sys.argv.index("--sample") + 1]) if "--sample" in sys.argv else 0
    extra = sys.argv[sys.argv.index("--extra") + 1].split() if "--extra" in sys.argv else []
    st = structures()
    if sample:
        random.Random(20261222).shuffle(st); st = sorted(st[:sample], key=lambda x: (x[0], x[1]))
    print(f"{len(st)} structures, {jobs} jobs", flush=True)
    def both(x):
        a = run_one(old, x[2], x[3], x[4], extra); b = run_one(new, x[2], x[3], x[4], extra)
        gd = ""
        if a[2] and b[2]:
            ga = [float(v) for l in a[2].splitlines() if not l.startswith("#") for v in l.split()]
            gb = [float(v) for l in b[2].splitlines() if not l.startswith("#") for v in l.split()]
            gd = "%.3e" % max(abs(p - q) for p, q in zip(ga, gb)) if len(ga) == len(gb) else "len"
            gd += ",%d" % (a[2] == b[2])
        return x[0], x[1], a, b, gd
    with open(outcsv, "w") as f, cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        f.write("set,name,e_old,e_new,t_old,t_new,gmax_diff,grad_text_equal\n")
        for k, (s, n, a, b, gd) in enumerate(ex.map(both, st)):
            f.write(f"{s},{n},{a[0]},{b[0]},{a[1]:.2f},{b[1]:.2f},{gd}\n")
            if k % 200 == 0: f.flush(); print(k, flush=True)
main()
