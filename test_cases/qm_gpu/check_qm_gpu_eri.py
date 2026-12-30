#!/usr/bin/env python3
"""Device-built ERI tensor (Q-G2) vs the CPU buildERI, element by element, plus the energy.

Claude Generated (Oct 2026). Runs curcuma with CURCUMA_QM_GPU_ERI_CHECK=1, which makes the
engine download the device tensor and compare it with qmint::buildERI (same basis, same
screening) and print one line "QM GPU ERI check: ... max|dev-cpu|=X ...". Passes when
  max|dev-cpu| <= --tol-eri (default 1e-12, absolute, FP64) and
  |E_gpu - E_cpu| <= --tol-e (default 1e-9 Eh).
Exit 77 (ctest SKIP) when no CUDA plugin / device is usable (--gpu rocm: also when the plugin lacks the entry point).
"""
import argparse, os, re, subprocess, sys

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "cuda"))  # GPU backend under test (cuda, rocm, sycl)

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--method", default="hf")
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--tol-eri", type=float, default=1e-12)
ap.add_argument("--tol-e", type=float, default=1e-9)
ap.add_argument("--extra", default="", help="extra curcuma flags, e.g. -qm.cartesian_d true (one string, use --extra=...)")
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


def run(gpu, check):
    cmd = [a.curcuma, "-sp", a.xyz, "-method", a.method, "-qm.basis", a.basis,
           "-gpu", gpu, "-qm.threads", "2", "-verbosity", "2", "-no_bmt"] \
        + ([] if "-qm.gpu_direct" in a.extra else ["-qm.gpu_direct", "off"]) + a.extra.split()  # the stored tensor unless a test asks for direct
    env = dict(os.environ)
    if check:
        env["CURCUMA_QM_GPU_ERI_CHECK"] = "1"
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=1200, env=env)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
    m = re.search(r"Single Point Energy = (-?\d+\.\d+)", txt)
    if not m:
        print(txt[-2000:])
        sys.exit("no energy found for gpu=" + gpu)
    return float(m.group(1)), txt


e_gpu, txt = run(BACKEND, True)
if "J/K on " + BACKEND not in txt:
    print("no usable CUDA device/plugin: skipped")
    sys.exit(77)
if "built 4-centre ERI on " + BACKEND not in txt:
    print(txt[-2000:])
    sys.exit("the device ERI build (Q-G2) did not run (fallback?)")
m = re.search(r"QM GPU ERI check: n=(\d+) elements=(\d+) max\|dev-cpu\|=(\S+) max\|cpu\|=(\S+) "
              r"above_1e-12=(\d+)", txt)
if not m:
    print(txt[-2000:])
    sys.exit("no ERI check line found")
n, nel, dmax, cmax, nbad = int(m.group(1)), int(m.group(2)), float(m.group(3)), float(m.group(4)), int(m.group(5))
e_cpu, _ = run("none", False)
de = abs(e_gpu - e_cpu)
ok = dmax <= a.tol_eri and de <= a.tol_e
print(f"n={n} elements={nel} max|ERI_gpu-ERI_cpu|={dmax:.3e} (max|ERI|={cmax:.3e}, >1e-12: {nbad})  "
      f"E_cpu={e_cpu:.8f} E_gpu={e_gpu:.8f} diff={de:.2e}  {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
