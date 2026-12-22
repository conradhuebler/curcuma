#!/usr/bin/env python3
"""Claude Generated (Dec 23, 2026, M4): the per-call Phase-2 EEQ of a reused CPU GFN-FF calculator must reproduce the
set-up Phase 2 at the same geometry.

Defect (M3/M4, docs/REV_GFNFF_M4_TWO_DEFECTS_2026-12-22.md): the per-call solve in GFNFF::prepareCNAndEEQ() took the FINAL
hybridisation (after the GEODEP sp2 -> sp3 promotion of pyramidal 3-coordinated group-4 atoms, gfnff_ini.f90:1024-1032) and
no pre-Hueckel pi list, while the set-up Phase 2 and the reference (gameeq, gfnff_ini.f90:643-672) use the hybridisation
before the promotion. On an H-terminated diamond nanocrystal (diamond_generator.py, R = 6 A, 235 atoms) the call at the
set-up geometry after one other geometry differed by 1.7e-6 Eh and 7.5e-4 e.
Checks (one -sp -batch run, -batch_reuse_topology true, frames f0, f0 + 0.02 A noise, f0):
  1. without the topology cache: |E3 - E1| <= 1e-10 Eh and max |q3 - q1| <= 1e-10 e
  2. second run in the same directory WITH the topology cache (.topo.json hit): the same two checks, and E1 equal to the
     first run within 1e-10 Eh
AI-generated, machine-tested; human production testing pending.  Usage: check_gfnff_eeq_second_call.py CURCUMA_BINARY
"""
import json, os, random, shutil, subprocess, sys, tempfile

from diamond_generator import diamond, write_xyz

curcuma = os.path.abspath(sys.argv[1])
failed = 0


def check(ok, what):
    global failed
    print(("  PASS  " if ok else "  FAIL  ") + what)
    failed += 0 if ok else 1


W = tempfile.mkdtemp(prefix="curcuma_eeq_second_call_")
try:
    write_xyz(os.path.join(W, "d.xyz"), diamond(6.0), "diamond R=6")
    L = open(os.path.join(W, "d.xyz")).read().split("\n")
    n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
    rng = random.Random(3)
    x = [[float(v) for v in a[1:4]] for a in at]
    y = [[v + rng.uniform(-0.02, 0.02) for v in r] for r in x]
    fr = lambda p: [str(n), "f"] + ["%s %.10f %.10f %.10f" % (a[0], *q) for a, q in zip(at, p)]
    open(os.path.join(W, "t.xyz"), "w").write("\n".join(fr(x) + fr(y) + fr(x)) + "\n")

    def run(tag, cache):
        out = "%s.jsonl" % tag
        cmd = [curcuma, "-sp", "t.xyz", "-method", "gfnff", "-no_bmt", "-threads", "4", "-verbosity", "0",
               "-gfnff.cache_topology", "true" if cache else "false", "-batch", "true", "-batch_reuse_topology", "true",
               "-gradient", "true", "-batch_out", out]
        p = subprocess.run(cmd, cwd=W, capture_output=True, text=True, timeout=900)
        fn = os.path.join(W, out)
        r = [json.loads(l) for l in open(fn) if l.strip()] if os.path.exists(fn) else []
        check(p.returncode == 0 and len(r) == 3, "%s: exit code %d, %d batch records" % (tag, p.returncode, len(r)))
        if len(r) != 3:
            return None
        dE = abs(r[2]["energy_eh"] - r[0]["energy_eh"])
        dq = max(abs(a - b) for a, b in zip(r[2]["charges"], r[0]["charges"]))
        check(dE <= 1e-10, "%s: |E(f0, call 3) - E(f0, call 1)| = %.2e Eh <= 1e-10" % (tag, dE))
        check(dq <= 1e-10, "%s: max |q(f0, call 3) - q(f0, call 1)| = %.2e e <= 1e-10" % (tag, dq))
        return r

    r0 = run("nocache", False)
    run("cache_write", True)                       # writes t.topo.json
    check(os.path.exists(os.path.join(W, "t.topo.json")), "topology cache written")
    r2 = run("cache_hit", True)                    # reads it
    if r0 and r2:
        d = abs(r2[0]["energy_eh"] - r0[0]["energy_eh"])
        check(d <= 1e-10, "cache hit: E(call 1) equals the run without cache, |dE| = %.2e Eh <= 1e-10" % d)
finally:
    shutil.rmtree(W, ignore_errors=True)

print("%d check(s) failed" % failed if failed else "all checks passed")
sys.exit(1 if failed else 0)
