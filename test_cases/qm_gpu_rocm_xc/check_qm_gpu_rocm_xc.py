#!/usr/bin/env python3
"""Opt-in V_xc levers of the ROCm plugin (rocm/qm_hip_xc.hip): switch on vs off vs the CPU of the same binary.

Copyright (C) 2027 Conrad Hübler <Conrad.Huebler@gmx.net>
Claude Generated (Jan 2027). docs/QM_ROCM.md, section "V_xc levers".

Levers (--lever):
  orb   CURCUMA_QM_GPU_XC_ORB=1           V_xc over the occupied orbitals   stats: "builds with an orbital factor"
  cache -qm.gpu_xc_ao_cache 0.5           AO values kept between builds      stats: "AO values of N groups kept"
  fp32  -qm.gpu_xc_fp32 on                FP32 products in early SCF steps   stats: "builds with FP32 products"
  incr  -qm.gpu_xc_incremental 1e-3       incremental V_xc builds            stats: "incremental builds"
Three -sp -gradient runs (device with the lever, device without it, CPU). Passes when the lever was used in the on run and
not in the off run (--expect-unused: used in neither, e.g. open shell, where the levers do not apply), the energies of on
and off agree to --tol-e Eh and the dumped gradients to --tol-g Eh/A, and the on run agrees with the CPU to --tol-cpu-e /
--tol-cpu-g. Backend: $CURCUMA_TEST_GPU, else $CURCUMA_QM_GPU_BACKEND, else rocm; another backend, a missing plugin or
device: exit 77 (ctest SKIP).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "rocm"))
LEVERS = {
    "orb": ({"CURCUMA_QM_GPU_XC_ORB": "1"}, [], r"(\d+) builds with an orbital factor"),
    "cache": ({}, ["-qm.gpu_xc_ao_cache", "0.5"], r"AO values of (\d+) groups kept"),
    "fp32": ({}, ["-qm.gpu_xc_fp32", "on"], r"(\d+) builds with FP32 products"),
    "incr": ({}, ["-qm.gpu_xc_incremental", "1e-3"], r"(\d+) incremental builds"),
}

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--method", default="pbe")
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--lever", choices=sorted(LEVERS), required=True)
ap.add_argument("--charge", default="0")
ap.add_argument("--spin", default="0")
ap.add_argument("--expect-unused", action="store_true")
ap.add_argument("--tol-e", type=float, default=1e-9)
ap.add_argument("--tol-g", type=float, default=1e-8)
ap.add_argument("--tol-cpu-e", type=float, default=1e-9)
ap.add_argument("--tol-cpu-g", type=float, default=1e-7)
a = ap.parse_args()
if BACKEND != "rocm":
    print(f"backend {BACKEND}: this test covers the ROCm plugin only: skipped")
    sys.exit(77)
curcuma = os.path.abspath(a.curcuma)
if not os.path.exists(os.path.join(os.path.dirname(curcuma), "libcurcuma_rocm.so")):
    print("SKIP: no rocm plugin next to the binary")
    sys.exit(77)
env_on, args_on, pattern = LEVERS[a.lever]


def run(tag, gpu, env_extra, extra):
    d = os.path.join(work, tag)
    os.mkdir(d)
    shutil.copy(a.xyz, os.path.join(d, "a.xyz"))
    cmd = [curcuma, "-sp", "a.xyz", "-method", a.method, "-qm.basis", a.basis, "-qm.scf_threshold", "1e-10",
           "-charge", a.charge, "-spin", a.spin, "-gradient", "true", "-dump_gradient", "g.dat", "-qm.threads", "4",
           "-verbosity", "2", "-no_bmt"] + extra
    if gpu:
        # open shell: the UHF/UKS SCF loop stays on the host by design (counted fallback qm_uhf_scf), so no -gpu_strict
        cmd += ["-gpu", BACKEND] + (["-gpu_strict", "true"] if a.spin == "0" else [])
    env = {k: v for k, v in os.environ.items() if k != "CURCUMA_QM_GPU_XC_ORB"}
    env.update(env_extra)
    r = subprocess.run(cmd, capture_output=True, text=True, errors="replace", cwd=d, env=env, stdin=subprocess.DEVNULL)
    out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
    dump = os.path.join(d, "g.dat")
    if gpu and r.returncode == 3 and not os.path.exists(dump):
        print("SKIP: no usable device\n" + out[-600:])
        sys.exit(77)
    if r.returncode != 0 or not os.path.exists(dump):
        print(f"FAIL ({tag}): exit {r.returncode}\n{out[-3000:]}")
        sys.exit(1)
    text = open(dump).read()
    energy = float(re.search(r"# energy (\S+) Eh", text).group(1))
    grad = [float(x) for line in text.splitlines() if not line.startswith("#") for x in line.split()]
    used = max((int(n) for n in re.findall(pattern, out)), default=0)
    return energy, grad, used


work = tempfile.mkdtemp(prefix="qm_gpu_rocm_xc_")
try:
    e_on, g_on, n_on = run("on", True, env_on, args_on)
    e_off, g_off, n_off = run("off", True, {}, [])
    e_cpu, g_cpu, _ = run("cpu", False, {}, [])
finally:
    shutil.rmtree(work, ignore_errors=True)

dg = lambda x, y: max(abs(p - q) for p, q in zip(x, y)) if len(x) == len(y) and x else float("inf")
de_off, dg_off, de_cpu, dg_cpu = abs(e_on - e_off), dg(g_on, g_off), abs(e_on - e_cpu), dg(g_on, g_cpu)
used_ok = (n_on == 0) if a.expect_unused else (n_on > 0)
ok = used_ok and n_off == 0 and de_off <= a.tol_e and dg_off <= a.tol_g and de_cpu <= a.tol_cpu_e and dg_cpu <= a.tol_cpu_g
print(f"{'PASS' if ok else 'FAIL'} lever {a.lever}: used {n_on} (off run {n_off}); on-off dE {de_off:.2e} Eh dG {dg_off:.2e} Eh/A; "
      f"on-CPU dE {de_cpu:.2e} Eh dG {dg_cpu:.2e} Eh/A (E_on {e_on:.10f})")
sys.exit(0 if ok else 1)
