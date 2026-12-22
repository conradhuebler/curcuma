#!/usr/bin/env python3
"""M4 (Claude Generated, Dec 22, 2026): second-call self-consistency of a reused CPU GFN-FF calculator over the P1 set
(MOR41, GMTKN55, S30L-CI; structure list of test_cases/revgfnff_p1/p1_run.py).
Per structure: one -sp -batch run (-batch_reuse_topology true, -gradient true, -threads 1) on frames f0, f0 + uniform
noise 0.01 A (seed 3), f0. Records E1, E2, E3 and max |q3 - q1|.
usage: m4_secondcall.py BIN OUT.json JOBS [--method gfnff] [--extra "flags"]"""
import argparse, json, os, random, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
# p1_run.py calls main() at import time; take its structure list without running it
_P1 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "revgfnff_p1", "p1_run.py")
_ns = {"__file__": _P1, "__name__": "p1_run_lib"}
exec(compile(open(_P1).read().replace("\nmain()", "\npass"), _P1, "exec"), _ns)
structures = _ns["structures"]

ap = argparse.ArgumentParser()
ap.add_argument("bin"); ap.add_argument("out"); ap.add_argument("jobs", type=int)
ap.add_argument("--method", default="gfnff"); ap.add_argument("--extra", default="")
a = ap.parse_args()


def frames(txt):
    L = txt.split("\n"); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
    rng = random.Random(3)
    x = [[float(v) for v in t[1:4]] for t in at]
    y = [[v + rng.uniform(-0.01, 0.01) for v in r] for r in x]
    fr = lambda p: [str(n), "f"] + ["%s %.10f %.10f %.10f" % (t[0], *q) for t, q in zip(at, p)]
    return "\n".join(fr(x) + fr(y) + fr(x)) + "\n"


def one(s):
    st, name, txt, c, u = s
    d = tempfile.mkdtemp(prefix="m4sc_")
    try:
        open(os.path.join(d, "t.xyz"), "w").write(frames(txt))
        cmd = [a.bin, "-sp", "t.xyz", "-method", a.method, "-no_bmt", "-threads", "1", "-verbosity", "0",
               "-gfnff.cache_topology", "false", "-batch", "true", "-batch_reuse_topology", "true", "-gradient", "true",
               "-batch_out", "o.jsonl"] + (["-charge", str(c)] if c else []) + (["-spin", str(u)] if u else []) + a.extra.split()
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
        fn = os.path.join(d, "o.jsonl")
        r = [json.loads(l) for l in open(fn) if l.strip()] if os.path.exists(fn) else []
        if len(r) != 3:
            return {"set": st, "name": name, "rc": p.returncode, "ok": False}
        e = [f["energy_eh"] for f in r]
        dq = max(abs(x - y) for x, y in zip(r[2]["charges"], r[0]["charges"]))
        return {"set": st, "name": name, "rc": p.returncode, "ok": True, "E": e, "dq31": dq}
    except Exception as ex:
        return {"set": st, "name": name, "ok": False, "err": str(ex)}
    finally:
        shutil.rmtree(d, ignore_errors=True)


S = structures()
with ThreadPoolExecutor(a.jobs) as ex:
    res = list(ex.map(one, S))
json.dump(res, open(a.out, "w"))
ok = [r for r in res if r["ok"]]
bad = [r for r in ok if abs(r["E"][2] - r["E"][0]) > 1e-9 or r["dq31"] > 1e-9]
print("structures %d ok %d failed %d | second call differs (>1e-9 Eh or e): %d" % (len(res), len(ok), len(res) - len(ok), len(bad)))
