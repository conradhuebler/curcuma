#!/usr/bin/env python3
"""Fixed CUDA J/K kernels for the quartet classes with one f shell: switch on vs off vs the CPU of the same binary.

Claude Generated (Jan 2027), after qm_gpu_rocm_f/check_qm_gpu_rocm_f.py. Integral-direct SCF (-qm.scf_direct on
-qm.gpu_direct on) three times: device with CURCUMA_QM_GPU_DIRECT_MD_F=1, device without the switch, CPU. Passes when
every pair of E_elec agrees to --tol-e Eh, the first J/K build of each device run agrees with the CPU DirectJK from the
same density (CURCUMA_QM_GPU_JK_CHECK, dJ/dK <= --tol-jk) and only the switch-on run reports the md kernels for the
one-f classes. Exit 77 (ctest SKIP): backend other than cuda, no plugin/device, or a plugin built without
CURCUMA_CUDA_MD_F (no "one-f classes" line although the switch is on).
--copies 4 builds a tetramer from the input (copies shifted by 0/4 A in x and y).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "cuda"))
SWITCH = "CURCUMA_QM_GPU_DIRECT_MD_F"

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--copies", type=int, choices=[1, 4], default=1)
ap.add_argument("--method", default="pbe")
ap.add_argument("--basis", default="def2-TZVP")
ap.add_argument("--tol-e", type=float, default=1e-10)
ap.add_argument("--tol-jk", type=float, default=1e-11)
a = ap.parse_args()
if BACKEND != "cuda":
    print(f"backend {BACKEND}: the opt-in one-f kernels of the CUDA plugin only: skipped")
    sys.exit(77)
a.curcuma = os.path.abspath(a.curcuma)
work = tempfile.mkdtemp(prefix="qm_gpu_cuda_f_")

lines = [l.split() for l in open(a.xyz).read().splitlines()[2:] if l.strip()]
atoms = []
for dx, dy in ([(0, 0)] if a.copies == 1 else [(0, 0), (4, 0), (0, 4), (4, 4)]):
    atoms += [(s, float(x) + dx, float(y) + dy, float(z)) for s, x, y, z in lines]
xyz = os.path.join(work, "input.xyz")
with open(xyz, "w") as f:
    f.write(f"{len(atoms)}\n{'tetramer' if a.copies == 4 else 'monomer'}\n")
    for s, x, y, z in atoms:
        f.write(f"{s} {x:.6f} {y:.6f} {z:.6f}\n")


def run(tag, gpu, env_extra):
    cmd = [a.curcuma, "-sp", xyz, "-method", a.method, "-qm.basis", a.basis, "-qm.scf_threshold", "1e-10",
           "-qm.threads", "4", "-verbosity", "2", "-no_bmt", "-qm.scf_direct", "on"]
    if gpu:
        cmd += ["-qm.gpu_direct", "on", "-gpu", BACKEND, "-gpu_strict", "true"]
    env = {k: v for k, v in os.environ.items() if not k.startswith(SWITCH)}
    env.update(env_extra)
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1400, env=env, cwd=work)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
    with open(os.path.join(work, tag + ".txt"), "w") as f:
        f.write(txt)
    if gpu and ("not loadable" in txt or "no GPU plugin" in txt):
        print(f"no usable {BACKEND} device/plugin: skipped")
        sys.exit(77)
    if r.returncode != 0:
        print(txt[-3000:])
        sys.exit(f"run {tag} ended with exit code {r.returncode}")
    m = list(re.finditer(r"E_elec:\s*(-?\d+\.\d+) Eh", txt))
    if not m:
        print(txt[-3000:])
        sys.exit(f"run {tag}: no converged energy")
    return float(m[-1].group(1)), txt


fails = []
chk = {"CURCUMA_QM_GPU_JK_CHECK": "1"}
runs = {"on": run("on", True, dict(chk, **{SWITCH: "1"})), "off": run("off", True, chk), "cpu": run("cpu", False, {})}
if "one-f classes: md kernels" not in runs["on"][1]:
    print("the plugin was built without CURCUMA_CUDA_MD_F: skipped")
    sys.exit(77)
if "one-f classes" in runs["off"][1]:
    fails.append("off: the one-f md kernels were used without the switch")
for tag in ("on", "off"):
    m = re.search(r"QM GPU JK check: .*?dJ_cpu_direct=(\S+) dK_cpu_direct=(\S+)", runs[tag][1])
    if not m:
        fails.append(f"{tag}: no 'QM GPU JK check' line (device direct J/K did not run)")
        continue
    dj, dk = float(m.group(1)), float(m.group(2))
    print(f"{tag:4s} E_elec {runs[tag][0]:.10f}  first J/K vs CPU: dJ {dj:.2e} dK {dk:.2e}")
    if dj > a.tol_jk or dk > a.tol_jk:
        fails.append(f"{tag}: J/K vs CPU {dj:.2e}/{dk:.2e} > {a.tol_jk:.0e}")
print(f"cpu  E_elec {runs['cpu'][0]:.10f}")
tags = list(runs)
for i in range(len(tags)):
    for j in range(i + 1, len(tags)):
        d = abs(runs[tags[i]][0] - runs[tags[j]][0])
        if d > a.tol_e + 1e-13:
            fails.append(f"|E({tags[i]}) - E({tags[j]})| = {d:.2e} > {a.tol_e:.0e}")
if fails:
    print("FAIL:\n  " + "\n  ".join(fails) + f"\n(run outputs in {work})")
    sys.exit(1)
shutil.rmtree(work, ignore_errors=True)
print("ok")
