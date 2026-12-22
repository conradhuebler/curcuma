#!/usr/bin/env python3
"""M4 FD gate (Claude Generated, Dec 23, 2026) on a REUSED calculator, i.e. the per-call Phase-2 path both fixes touch.
usage: fd_reused.py BIN XYZ WORKDIR cpu|cuda NCOORD [charge]
One -sp -batch run (-batch_reuse_topology true, -gradient true): frame 0 = f0 + 0.01 A noise (forces a per-call solve),
frame 1 = f0 (analytic gradient, Eh/A), then f0 +/- h e_k for NCOORD coordinates (all if NCOORD <= 0), h = 1e-4 A.
Prints max |g_analytic - g_FD| (Eh/A) over the tested coordinates; FD = (E+ - E-)/(2h) of the same reused calculator."""
import json, os, random, subprocess, sys
B, X, W, BK, NC = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
CH = sys.argv[6] if len(sys.argv) > 6 else "0"
h = 1e-4
os.makedirs(W, exist_ok=True)
L = open(X).read().split("\n"); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
x = [[float(v) for v in a[1:4]] for a in at]
rng = random.Random(3)
noise = [[v + rng.uniform(-0.01, 0.01) for v in r] for r in x]
coords = [(i, k) for i in range(n) for k in range(3)]
if 0 < NC < len(coords):
    coords = sorted(random.Random(7).sample(coords, NC))
fr = lambda p: [str(n), "f"] + ["%s %.12f %.12f %.12f" % (a[0], *q) for a, q in zip(at, p)]
out = fr(noise) + fr(x)
for (i, k) in coords:
    for s in (+1, -1):
        y = [r[:] for r in x]; y[i][k] += s * h; out += fr(y)
open(os.path.join(W, "t.xyz"), "w").write("\n".join(out) + "\n")
cmd = [B, "-sp", "t.xyz", "-method", "gfnff", "-no_bmt", "-threads", "8", "-verbosity", "0", "-gfnff.cache_topology", "false",
       "-batch", "true", "-batch_reuse_topology", "true", "-gradient", "true", "-batch_out", "o.jsonl", "-charge", CH]
if BK != "cpu": cmd += ["-gpu", BK, "-gpu_strict", "true"]
p = subprocess.run(cmd, cwd=W, capture_output=True, text=True)
r = [json.loads(l) for l in open(os.path.join(W, "o.jsonl")) if l.strip()]
g = r[1]["gradient_eh_ang"]
dmax = 0.0
for j, (i, k) in enumerate(coords):
    fd = (r[2 + 2 * j]["energy_eh"] - r[3 + 2 * j]["energy_eh"]) / (2 * h)
    dmax = max(dmax, abs(g[i][k] - fd))
print("%s %s N=%d rc=%d coords=%d max|g-FD| = %.2e Eh/A" % (os.path.basename(X), BK, n, p.returncode, len(coords), dmax))
