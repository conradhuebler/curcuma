#!/usr/bin/env python3
"""Claude Generated (Dec 22, 2026, M4): a reused GFN-FF GPU calculator that returns to an earlier geometry must not reuse
the charges of another geometry ("EEQ GPU Phase 2: reusing cached CPU charges (geometry unchanged)").

Defect (M3, docs/REV_GFNFF_M3_CPU_CUDA_MD_2026-12-22.md): the shortcut keyed on the geometry of the last HOST EEQ solve
(GFNFF::m_last_eeq_geometry) while GFNFF::m_charges held the charges of the last DEVICE solve, so the sequence
f0 (set-up, host solve) -> f1 (device solve) -> f0 returned the f1 charges at f0: +2.7e-5 Eh (caffeine) to +1.45e-2 Eh
(water216). Fix and measurements: docs/REV_GFNFF_M4_TWO_DEFECTS_2026-12-22.md.

Checks per structure (one -sp -batch run with one reused calculator, frames f0, f0 + uniform noise of 0.02 A, f0;
-gpu BACKEND -gpu_strict true):
  1. |E(f0, call 3) - E(f0, call 1)| <= 1e-10 Eh
  2. max |q(f0, call 3) - q(f0, call 1)| <= 1e-10 e
  3. the run exits 0 (no counted GPU fallback)
AI-generated, machine-tested on one RTX 5080 (sm_120); human production testing pending.
Usage: check_gfnff_gpu_eeq_reuse.py CURCUMA_BINARY SOURCE_DIR [cuda|rocm]; exit 77 without plugin or device.
"""
import json, os, random, shutil, subprocess, sys, tempfile

curcuma = os.path.abspath(sys.argv[1])
SRC = sys.argv[2]
BACKEND = sys.argv[3] if len(sys.argv) > 3 else "cuda"
plugin = os.path.join(os.path.dirname(curcuma), "libcurcuma_%s.so" % BACKEND)
if not os.path.exists(plugin):
    print("skipped: no %s plugin next to the binary" % BACKEND)
    sys.exit(77)
if BACKEND == "cuda" and (shutil.which("nvidia-smi") is None
                          or subprocess.run(["nvidia-smi", "-L"], capture_output=True).returncode != 0):
    print("skipped: no CUDA device")
    sys.exit(77)

STRUCTS = ["test_cases/structures/medium/caffeine.xyz", "test_cases/structures/bulk/water216-box.sc-s1.xyz"]
failed = 0


def check(ok, what):
    global failed
    print(("  PASS  " if ok else "  FAIL  ") + what)
    failed += 0 if ok else 1


def frames(path):
    lines = open(path).read().split("\n")
    n = int(lines[0])
    at = [l.split() for l in lines[2:2 + n]]
    rng = random.Random(3)
    x = [[float(v) for v in a[1:4]] for a in at]
    y = [[v + rng.uniform(-0.02, 0.02) for v in r] for r in x]

    def fr(p):
        return [str(n), "f"] + ["%s %.10f %.10f %.10f" % (a[0], *q) for a, q in zip(at, p)]
    return "\n".join(fr(x) + fr(y) + fr(x)) + "\n"


for s in STRUCTS:
    name = os.path.basename(s)
    d = tempfile.mkdtemp(prefix="curcuma_gpu_eeq_reuse_")
    try:
        open(os.path.join(d, "t.xyz"), "w").write(frames(os.path.join(SRC, s)))
        cmd = [curcuma, "-sp", "t.xyz", "-method", "gfnff", "-no_bmt", "-threads", "4", "-verbosity", "1",
               "-gfnff.cache_topology", "false", "-batch", "true", "-batch_reuse_topology", "true", "-gradient", "true",
               "-batch_out", "g.jsonl", "-gpu", BACKEND, "-gpu_strict", "true"]
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=900)
        check(p.returncode == 0, "%s: exit code %d (no GPU fallback)" % (name, p.returncode))
        fn = os.path.join(d, "g.jsonl")
        rec = [json.loads(l) for l in open(fn) if l.strip()] if os.path.exists(fn) else []
        if len(rec) != 3:
            check(False, "%s: 3 batch records (got %d)" % (name, len(rec)))
            continue
        dE = abs(rec[2]["energy_eh"] - rec[0]["energy_eh"])
        dq = max(abs(a - b) for a, b in zip(rec[2]["charges"], rec[0]["charges"]))
        check(dE <= 1e-10, "%s: |E(f0, call 3) - E(f0, call 1)| = %.2e Eh <= 1e-10" % (name, dE))
        check(dq <= 1e-10, "%s: max |q(f0, call 3) - q(f0, call 1)| = %.2e e <= 1e-10" % (name, dq))
    finally:
        shutil.rmtree(d, ignore_errors=True)

print("%d check(s) failed" % failed if failed else "all checks passed")
sys.exit(1 if failed else 0)
