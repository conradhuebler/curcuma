#!/usr/bin/env python3
"""qm_gpu_xc_incremental: -qm.gpu_xc_incremental 1e-3 against full FP64 V_xc builds (energy and gradient).

Copyright (C) 2027 Conrad Hübler <Conrad.Huebler@gmx.net>
Claude Generated (Jan 2027). docs/QM_SYCL.md

Usage: check_qm_gpu_xc_incremental.py <curcuma-binary> <molecule.xyz>      backend: CURCUMA_CHECK_BACKEND (sycl|cuda)
Exit 77 = skipped (no plugin or no device).
"""
import os, re, shutil, subprocess, sys, tempfile

LIMIT_E, LIMIT_G = 1e-8, 1e-7   # Eh, Eh/A; measured on a larger molecule: 1.2e-10 and 2e-10
backend = os.environ.get("CURCUMA_CHECK_BACKEND", "sycl")
curcuma, molecule = (os.path.abspath(p) for p in sys.argv[1:3])
if not os.path.exists(os.path.join(os.path.dirname(curcuma), "libcurcuma_%s.so" % backend)):
    print("SKIP: no %s plugin next to the binary" % backend)
    sys.exit(77)

result = {}
with tempfile.TemporaryDirectory(prefix="xc_incr_") as work:
    for value in ("0", "1e-3"):
        run = os.path.join(work, value)
        os.mkdir(run)
        shutil.copy(molecule, os.path.join(run, "a.xyz"))
        r = subprocess.run([curcuma, "-sp", "a.xyz", "-method", "pbe", "-qm.basis", "def2-SVP", "-gradient", "true",
                            "-dump_gradient", "g.dat", "-qm.gpu_xc_incremental", value, "-gpu", backend,
                            "-gpu_strict", "true", "-threads", "4", "-no_bmt", "-verbosity", "2"],
                           capture_output=True, text=True, errors="replace", cwd=run, stdin=subprocess.DEVNULL)
        out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
        dump = os.path.join(run, "g.dat")
        if r.returncode == 3 and not os.path.exists(dump):
            print("SKIP: no usable device\n" + out[-600:])
            sys.exit(77)
        if r.returncode != 0 or not os.path.exists(dump):
            print("FAIL: exit %d\n%s" % (r.returncode, out[-3000:]))
            sys.exit(1)
        text = open(dump).read()
        energy = float(re.search(r"# energy (\S+) Eh", text).group(1))
        gradient = [float(x) for line in text.splitlines() if not line.startswith("#") for x in line.split()]
        builds = re.findall(r"(\d+) incremental builds", out)
        result[value] = (energy, gradient, max((int(n) for n in builds), default=0))

(e0, g0, n0), (e1, g1, n1) = result["0"], result["1e-3"]
de = abs(e1 - e0)
dg = max(abs(a - b) for a, b in zip(g0, g1))
ok = n0 == 0 and n1 > 0 and len(g0) == len(g1) > 0 and de < LIMIT_E and dg < LIMIT_G
print("%s  %d incremental builds, energy difference %.1e Eh, gradient difference %.1e Eh/A"
      % ("PASS" if ok else "FAIL", n1, de, dg))
sys.exit(0 if ok else 1)
