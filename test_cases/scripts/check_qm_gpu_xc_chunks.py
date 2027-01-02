#!/usr/bin/env python3
"""qm_gpu_xc_chunks: CURCUMA_QM_GPU_XC_CHUNKS=32 against the default densityXCKernel (energy and gradient).

Copyright (C) 2027 Conrad Hübler <Conrad.Huebler@gmx.net>
Claude Generated (Jan 2027). docs/QM_SYCL.md

Usage: check_qm_gpu_xc_chunks.py <curcuma-binary> <molecule.xyz>      backend: CURCUMA_CHECK_BACKEND (sycl|cuda)
Exit 77 = skipped (no plugin or no device).
"""
import os, re, shutil, subprocess, sys, tempfile

LIMIT_E, LIMIT_G = 1e-10, 1e-9   # Eh, Eh/A; only the order of the FP64 sum differs
backend = os.environ.get("CURCUMA_CHECK_BACKEND", "sycl")
curcuma, molecule = (os.path.abspath(p) for p in sys.argv[1:3])
if not os.path.exists(os.path.join(os.path.dirname(curcuma), "libcurcuma_%s.so" % backend)):
    print("SKIP: no %s plugin next to the binary" % backend)
    sys.exit(77)

result = {}
with tempfile.TemporaryDirectory(prefix="xc_chunks_") as work:
    for value in ("0", "32"):
        run = os.path.join(work, value)
        os.mkdir(run)
        shutil.copy(molecule, os.path.join(run, "a.xyz"))
        r = subprocess.run([curcuma, "-sp", "a.xyz", "-method", "pbe", "-qm.basis", "def2-SVP", "-gradient", "true",
                            "-dump_gradient", "g.dat", "-gpu", backend, "-gpu_strict", "true", "-threads", "4", "-no_bmt"],
                           capture_output=True, text=True, errors="replace", cwd=run, stdin=subprocess.DEVNULL,
                           env=dict(os.environ, CURCUMA_QM_GPU_XC_CHUNKS=value))
        dump = os.path.join(run, "g.dat")
        if r.returncode == 3 and not os.path.exists(dump):
            print("SKIP: no usable device\n" + (r.stdout + r.stderr)[-600:])
            sys.exit(77)
        if r.returncode != 0 or not os.path.exists(dump):
            print("FAIL: exit %d\n%s" % (r.returncode, (r.stdout + r.stderr)[-3000:]))
            sys.exit(1)
        text = open(dump).read()
        energy = float(re.search(r"# energy (\S+) Eh", text).group(1))
        result[value] = (energy, [float(x) for line in text.splitlines() if not line.startswith("#") for x in line.split()])

(e0, g0), (e1, g1) = result["0"], result["32"]
de = abs(e1 - e0)
dg = max(abs(a - b) for a, b in zip(g0, g1))
ok = len(g0) == len(g1) > 0 and de < LIMIT_E and dg < LIMIT_G
print("%s  energy difference %.1e Eh, gradient difference %.1e Eh/A" % ("PASS" if ok else "FAIL", de, dg))
sys.exit(0 if ok else 1)
