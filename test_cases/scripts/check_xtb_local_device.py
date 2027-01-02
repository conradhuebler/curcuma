#!/usr/bin/env python3
"""xtb_local_device: the GPU steps of -large_system_mode local against the CPU steps of the same run.

Copyright (C) 2027 Conrad Hübler <Conrad.Huebler@gmx.net>
Claude Generated (Jan 2027). docs/SQM_LOCAL_DENSITY_2026-12.md

Usage: check_xtb_local_device.py <curcuma-binary> <polymer.xyz>      backend: CURCUMA_CHECK_BACKEND (sycl|cuda)
Exit 77 = skipped (no plugin or no device).

CURCUMA_LOCAL_DEVICE_CHECK=1 lets every SCF step solve on the CPU and on the device and prints the largest difference of
the corrections X. The energy does not show a wrong device operator: the SCF converges all the same (stale transposed
tiles gave 1e-3 in X and passed every energy test).
"""
import os, re, subprocess, sys, tempfile

LIMIT = 5e-5   # FP32 on both sides: about 2e-6 measured; the stale tiles gave 7e-4 on this molecule
backend = os.environ.get("CURCUMA_CHECK_BACKEND", "sycl")
curcuma, molecule = (os.path.abspath(p) for p in sys.argv[1:3])
if not os.path.exists(os.path.join(os.path.dirname(curcuma), "libcurcuma_%s.so" % backend)):
    print("SKIP: no %s plugin next to the binary" % backend)
    sys.exit(77)

failed = False
with tempfile.TemporaryDirectory(prefix="local_device_") as work:
    for method in ("gfn2", "gfn1"):
        r = subprocess.run([curcuma, "-sp", molecule, "-method", method, "-gradient", "true", "-large_system_mode", "local",
                            "-gpu", backend, "-gpu_strict", "true", "-threads", "4", "-no_bmt", "-verbosity", "2"],
                           capture_output=True, text=True, errors="replace", cwd=work, stdin=subprocess.DEVNULL,
                           env=dict(os.environ, CURCUMA_LOCAL_DEVICE_CHECK="1"))
        out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
        diffs = [float(d) for d in re.findall(r"\[local device check\] max \|X_cpu - X_dev\| (\S+?),", out)]
        if r.returncode == 3 and not diffs:
            print("SKIP: no usable device\n" + out[-600:])
            sys.exit(77)
        ok = r.returncode == 0 and len(diffs) >= 3 and max(diffs) < LIMIT and "GPU steps failed" not in out
        failed |= not ok
        print("%s  %s: %d steps checked, largest difference %s (limit %.0e), exit %d"
              % ("PASS" if ok else "FAIL", method, len(diffs), "%.1e" % max(diffs) if diffs else "none", LIMIT, r.returncode))
        if not ok:
            print(out[-3000:])

    # The state kept on the device (metric; density with CURCUMA_LOCAL_DEVICE_DENSITY) is off under DEVICE_CHECK: compare energies.
    for method in ("gfn2", "gfn1"):
        energy = {}
        for name, extra in (("host", {"CURCUMA_LOCAL_HOST_ORTHO": "1"}), ("metric", {}), ("density", {"CURCUMA_LOCAL_DEVICE_DENSITY": "1"})):
            r = subprocess.run([curcuma, "-sp", molecule, "-method", method, "-gradient", "true", "-large_system_mode", "local",
                                "-gpu", backend, "-gpu_strict", "true", "-threads", "4", "-no_bmt", "-verbosity", "2"],
                               capture_output=True, text=True, errors="replace", cwd=work, stdin=subprocess.DEVNULL,
                               env=dict(os.environ, CURCUMA_LOCAL_TRACE="1", **extra))
            out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
            found = re.findall(r"Single Point Energy = *(-?[0-9]+\.[0-9]+)", out)
            energy[name] = float(found[-1]) if r.returncode == 0 and found else None
        ok = None not in energy.values() and all(abs(energy[k] - energy["host"]) < 1e-5 for k in energy)
        failed |= not ok
        print("%s  %s: energies host/metric/density on the card %s (limit 1e-05 Eh)" % ("PASS" if ok else "FAIL", method, energy))
sys.exit(1 if failed else 0)
