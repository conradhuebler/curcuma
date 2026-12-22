#!/usr/bin/env python3
"""M4 (Claude Generated, Dec 22, 2026): self-consistency of a reused GFN-FF calculator, extended form of M3's selfc.sh.
usage: selfc.py BIN XYZ WORKDIR [cpu|cuda] [extra flags...]
Frames f0, f0 + uniform noise 0.02 A (seed 3, numpy), f0 in one -sp -batch run (-batch_reuse_topology true);
prints E(call 3) - E(call 1) and max |q(call 3) - q(call 1)|, plus E, q of call 2 for cross-backend comparison (JSON line)."""
import json, os, subprocess, sys
import numpy as np

B, X, W = sys.argv[1], sys.argv[2], sys.argv[3]
BK = sys.argv[4] if len(sys.argv) > 4 else "cpu"
EXTRA = sys.argv[5:]
os.makedirs(W, exist_ok=True)
L = open(X).read().split("\n"); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
x = np.array([[float(v) for v in a[1:4]] for a in at]); y = x + np.random.default_rng(3).uniform(-0.02, 0.02, x.shape)
fr = lambda p: [str(n), "f"] + ["%s %.10f %.10f %.10f" % (a[0], *q) for a, q in zip(at, p)]
open(os.path.join(W, "t.xyz"), "w").write("\n".join(fr(x) + fr(y) + fr(x)) + "\n")
cmd = [B, "-sp", "t.xyz", "-method", "gfnff", "-no_bmt", "-threads", "8", "-verbosity", "1", "-gfnff.cache_topology", "false",
       "-batch", "true", "-batch_reuse_topology", "true", "-gradient", "true", "-batch_out", "o.jsonl"] + EXTRA
if BK != "cpu": cmd += ["-gpu", BK, "-gpu_strict", "true"]
p = subprocess.run(cmd, cwd=W, capture_output=True, text=True)
open(os.path.join(W, "run.log"), "w").write(p.stdout + p.stderr)
r = [json.loads(l) for l in open(os.path.join(W, "o.jsonl")) if l.strip()]
e = [f["energy_eh"] for f in r]; q = [np.array(f["charges"]) for f in r]
print(json.dumps({"bin": B, "xyz": os.path.basename(X), "backend": BK, "rc": p.returncode, "N": n,
                  "dE31": e[2] - e[0], "dq31": float(abs(q[2] - q[0]).max()), "E": e, "q2_file": os.path.join(W, "o.jsonl")}))
