#!/usr/bin/env python3
"""Device-resident SCF loop (Q-G4) vs the host SCF loop and the CPU.

Claude Generated (Oct 2026). Three runs of the same single point:
  device loop : -gpu cuda -qm.gpu_scf on   (must report "device-resident loop", no fallback)
  host loop   : -gpu cuda -qm.gpu_scf off  (same device J/K builder, host DIIS/eigensolve)
  CPU         : -gpu none                  (--cpu-extra appended)
Passes when E_elec (10 decimals) of the device loop agrees with both within --tol-e (default
1e-9 Eh) and the device loop needs the same number of SCF iterations as the host loop.
--extra selects the J/K path, e.g. "-qm.gpu_direct on" (device integral-direct, incremental
Fock builds). --expect TEXT: both -gpu cuda runs must print TEXT (e.g. that the FP32 phase of
-qm.gpu_eri_precision mixed ran). Exit 77 (ctest SKIP) when no CUDA plugin / device is usable (--gpu rocm: also when the plugin lacks the entry point).
"""
import os
import argparse, re, subprocess, sys

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "cuda"))  # GPU backend under test (cuda, rocm, sycl)

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--method", default="hf")
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--tol-e", type=float, default=1e-9)
ap.add_argument("--extra", default="", help="extra flags for both -gpu cuda runs (one string, use --extra=...)")
ap.add_argument("--cpu-extra", default="", help="extra flags for the CPU reference run only")
ap.add_argument("--expect", default="", help="text both -gpu cuda runs must print (Claude Generated, Oct 2026)")
# Claude Generated (Nov 2026, QM ROCm WP0): device backend; CURCUMA_QM_GPU_BACKEND sets the default for a whole ctest run
ap.add_argument("--gpu", default=os.environ.get("CURCUMA_QM_GPU_BACKEND", "cuda"), choices=["cuda", "rocm"],
                help="device backend of the GPU runs (default cuda, or $CURCUMA_QM_GPU_BACKEND)")
a = ap.parse_args()
if a.gpu not in ("cuda", "rocm"):  # a default from $CURCUMA_QM_GPU_BACKEND is not checked by choices
    ap.error("--gpu / CURCUMA_QM_GPU_BACKEND must be cuda or rocm, not " + a.gpu)


def plugin_lacks(entries):
    """Entry points (without the curcuma_<gpu>_ prefix) that libcurcuma_<gpu>.so does not export; [] when the plugin
    is not found next to --curcuma / in $CURCUMA_PLUGIN_DIR or nm is unavailable (the run decides then).
    Claude Generated (Nov 2026, QM ROCm WP0)."""
    lib = f"libcurcuma_{a.gpu}.so"
    dirs = [os.environ.get("CURCUMA_PLUGIN_DIR", ""), os.path.dirname(os.path.realpath(a.curcuma))]
    path = next((os.path.join(d, lib) for d in dirs if d and os.path.exists(os.path.join(d, lib))), None)
    if path is None:
        return []
    try:
        r = subprocess.run(["nm", "-D", "--defined-only", path], capture_output=True, text=True)
    except OSError:
        return []
    if r.returncode != 0:
        return []
    have = {l.split()[-1] for l in r.stdout.splitlines() if l.strip()}
    return [e for e in entries if f"curcuma_{a.gpu}_{e}" not in have]


def skip_missing_entry(txt, marker, entries):
    """--gpu other than cuda: the device path of this test did not run (marker not in the output) and the plugin
    lacks an entry point (reported by the run, or one of `entries` not exported): the stage is not ported yet
    (docs/QM_ROCM_STATUS.md), skip instead of fail. The cuda behaviour is unchanged. Claude Generated (Nov 2026)."""
    if a.gpu == "cuda" or marker in txt:
        return
    m = re.search(r"no entry point (curcuma_\w+)", txt)
    missing = ([m.group(1)] if m else []) + [f"curcuma_{a.gpu}_{e}" for e in plugin_lacks(entries)]
    if missing:
        print(f"plugin libcurcuma_{a.gpu}.so has no entry point {', '.join(missing)}: skipped")
        sys.exit(77)


def run(gpu, extra):
    cmd = [a.curcuma, "-sp", a.xyz, "-method", a.method, "-qm.basis", a.basis,
           "-gpu", gpu, "-qm.threads", "4", "-verbosity", "2", "-no_bmt"] \
        + ([] if "-qm.gpu_direct" in extra else ["-qm.gpu_direct", "off"]) + extra.split()  # the stored tensor unless a test asks for direct
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
    # the final result line "E_elec: ... Eh"; the per-iteration lines ("E_elec = ... Eh", printed from
    # verbosity 1 since Oct 2026) must not match (Claude Generated fix, Oct 20 2026)
    found = list(re.finditer(r"E_elec:\s*(-?\d+\.\d+) Eh", txt))
    m = found[-1] if found else None
    it = re.search(r"SCF converged in (\d+) iterations", txt)
    if not m or not it:
        print(txt[-3000:])
        sys.exit(f"no E_elec / iteration count found for gpu={gpu} {extra}")
    return float(m.group(1)), int(it.group(1)), txt


e_dev, it_dev, txt = run(BACKEND, a.extra + " -qm.gpu_scf on")
if "no GPU plugin" in txt or "not loadable" in txt:
    print(f"no usable {a.gpu.upper()} device/plugin: skipped")
    sys.exit(77)
if "device-resident loop" not in txt:
    print(txt[-3000:])
    sys.exit("the device-resident SCF loop (Q-G4) did not run")
if "GPU fallbacks during this run" in txt:
    print(txt[-3000:])
    sys.exit("the device-loop run reported a fallback")
for line in txt.splitlines():
    if "QM: device SCF:" in line or "QM: SCF loop" in line:
        print(line.strip())
e_host, it_host, txt_h = run(BACKEND, a.extra + " -qm.gpu_scf off")
if "device-resident loop" in txt_h:
    sys.exit("-qm.gpu_scf off still ran the device loop")
if a.expect and (a.expect not in txt or a.expect not in txt_h):
    sys.exit(f"expected '{a.expect}' in both -gpu {a.gpu} runs")
e_cpu, it_cpu, _ = run("none", a.cpu_extra)
d_host, d_cpu = abs(e_dev - e_host), abs(e_dev - e_cpu)
ok = d_host <= a.tol_e and d_cpu <= a.tol_e and it_dev == it_host
print(f"E_elec device-loop={e_dev:.10f} host-loop={e_host:.10f} cpu={e_cpu:.10f}  "
      f"diff host {d_host:.2e} cpu {d_cpu:.2e}  iterations {it_dev}/{it_host}/{it_cpu}  {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
