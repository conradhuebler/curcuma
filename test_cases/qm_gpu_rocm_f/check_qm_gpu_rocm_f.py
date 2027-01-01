#!/usr/bin/env python3
"""Fixed ROCm kernels for the quartet classes with one f shell: switch on vs off vs the CPU of the same binary.

Claude Generated (Dec 31 2026). Modes:
  jk   : integral-direct SCF (-qm.scf_direct on -qm.gpu_direct on) four times: device with CURCUMA_QM_GPU_DIRECT_MD_F=1,
         the same with a capped grid (CURCUMA_QM_GPU_DIRECT_MD_F_BLOCKS, every lane loops over several quartets), the
         default device path (switch off) and the CPU. Passes when every pair of E_elec agrees to --tol-e Eh, the first
         J/K build of each device run agrees with the CPU DirectJK from the same density (CURCUMA_QM_GPU_JK_CHECK,
         dJ/dK <= --tol-jk) and the switch-on runs report the md kernels for the one-f classes.
  grad : -gradient -dump_gradient three times on the device: CURCUMA_QM_GPU_GRAD_MD_F=1, the same with a capped grid
         (CURCUMA_QM_GPU_GRAD_MD_F_BLOCKS) and the default path. Passes when the gradients of the three runs agree to
         --tol-g Eh/A, the two-electron gradient of each run agrees with the CPU from the same density
         (CURCUMA_QM_GPU_GRAD_CHECK, max|dev-cpu| <= --tol-g, internal unit Eh/Bohr) and the switch-on runs report "fixed one-f kernels on".
--copies 4 builds a tetramer from the input (copies shifted by 0/4 A in x and y), so the test needs no second file.
Backend: $CURCUMA_TEST_GPU, else $CURCUMA_QM_GPU_BACKEND, else rocm; any other backend than rocm, a missing plugin or
device: exit 77 (ctest SKIP).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "rocm"))

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--copies", type=int, choices=[1, 4], default=1)
ap.add_argument("--method", default="pbe")
ap.add_argument("--basis", default="def2-TZVP")
ap.add_argument("--mode", choices=["jk", "grad"], required=True)
ap.add_argument("--blocks", default="64", help="capped grid of the second switch-on run")
ap.add_argument("--tol-e", type=float, default=1e-10)
ap.add_argument("--tol-jk", type=float, default=1e-11)
ap.add_argument("--tol-g", type=float, default=1e-11)
a = ap.parse_args()
if BACKEND != "rocm":
    print(f"backend {BACKEND}: these kernels exist in the ROCm plugin only: skipped")
    sys.exit(77)
a.curcuma = os.path.abspath(a.curcuma)
work = tempfile.mkdtemp(prefix="qm_gpu_rocm_f_")

# input structure (tetramer: four copies 4 A apart)
lines = [l.split() for l in open(a.xyz).read().splitlines()[2:] if l.strip()]
atoms = []
for dx, dy in ([(0, 0)] if a.copies == 1 else [(0, 0), (4, 0), (0, 4), (4, 4)]):
    atoms += [(s, float(x) + dx, float(y) + dy, float(z)) for s, x, y, z in lines]
xyz = os.path.join(work, "input.xyz")
with open(xyz, "w") as f:
    f.write(f"{len(atoms)}\n{'tetramer' if a.copies == 4 else 'monomer'}\n")
    for s, x, y, z in atoms:
        f.write(f"{s} {x:.6f} {y:.6f} {z:.6f}\n")

SWITCH = {"jk": "CURCUMA_QM_GPU_DIRECT_MD_F", "grad": "CURCUMA_QM_GPU_GRAD_MD_F"}[a.mode]


def run(tag, gpu, env_extra, extra):
    cmd = [a.curcuma, "-sp", xyz, "-method", a.method, "-qm.basis", a.basis, "-qm.scf_threshold", "1e-10",
           "-qm.threads", "4", "-verbosity", "2", "-no_bmt"] + extra
    if gpu:
        cmd += ["-gpu", BACKEND, "-gpu_strict", "true"]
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


def grad_of(path):
    return [float(t) for l in open(path) if not l.startswith("#") and l.strip() for t in l.split()]


fails = []
if a.mode == "jk":
    direct = ["-qm.scf_direct", "on"]
    runs = {}
    chk = {"CURCUMA_QM_GPU_JK_CHECK": "1"}
    runs["on"] = run("on", True, dict(chk, **{SWITCH: "1"}), direct + ["-qm.gpu_direct", "on"])
    runs["on_capped"] = run("on_capped", True, dict(chk, **{SWITCH: "1", SWITCH + "_BLOCKS": a.blocks}),
                            direct + ["-qm.gpu_direct", "on"])
    runs["off"] = run("off", True, chk, direct + ["-qm.gpu_direct", "on"])
    runs["cpu"] = run("cpu", False, {}, direct)
    for tag in ("on", "on_capped"):
        if "one-f classes: md kernels" not in runs[tag][1]:
            fails.append(f"{tag}: the one-f md kernels were not used")
    if "one-f classes" in runs["off"][1]:
        fails.append("off: the one-f md kernels were used without the switch")
    for tag in ("on", "on_capped", "off"):
        m = re.search(r"QM GPU JK check: .*?dJ_cpu_direct=(\S+) dK_cpu_direct=(\S+)", runs[tag][1])
        if not m:
            fails.append(f"{tag}: no 'QM GPU JK check' line (device direct J/K did not run)")
            continue
        dj, dk = float(m.group(1)), float(m.group(2))
        print(f"{tag:10s} E_elec {runs[tag][0]:.10f}  first J/K vs CPU: dJ {dj:.2e} dK {dk:.2e}")
        if dj > a.tol_jk or dk > a.tol_jk:
            fails.append(f"{tag}: J/K vs CPU {dj:.2e}/{dk:.2e} > {a.tol_jk:.0e}")
    print(f"{'cpu':10s} E_elec {runs['cpu'][0]:.10f}")
    tags = list(runs)
    for i in range(len(tags)):
        for j in range(i + 1, len(tags)):
            d = abs(runs[tags[i]][0] - runs[tags[j]][0])
            if d > a.tol_e + 1e-13:
                fails.append(f"|E({tags[i]}) - E({tags[j]})| = {d:.2e} > {a.tol_e:.0e}")
else:
    g = {}
    chk = {"CURCUMA_QM_GPU_GRAD_CHECK": "1"}
    for tag, env in (("on", {SWITCH: "1"}), ("on_capped", {SWITCH: "1", SWITCH + "_BLOCKS": a.blocks}), ("off", {})):
        out = os.path.join(work, f"g_{tag}.txt")
        _, txt = run(tag, True, dict(chk, **env), ["-gradient", "-dump_gradient", out])
        on = "fixed one-f kernels on" in txt
        if on != (tag != "off"):
            fails.append(f"{tag}: fixed one-f kernels {'used' if on else 'not used'}")
        m = re.search(r"QM GPU grad check: .*?max\|dev-cpu\|=(\S+)", txt)
        if not m:
            fails.append(f"{tag}: no 'QM GPU grad check' line (device 2e gradient did not run)")
        else:
            d = float(m.group(1))
            print(f"{tag:10s} 2e gradient vs CPU (same density): {d:.2e} Eh/Bohr")
            if d > a.tol_g:
                fails.append(f"{tag}: 2e gradient vs CPU {d:.2e} > {a.tol_g:.0e}")
        g[tag] = grad_of(out)
    for x, y in (("on", "off"), ("on_capped", "off"), ("on_capped", "on")):
        d = max(abs(p - q) for p, q in zip(g[x], g[y])) if len(g[x]) == len(g[y]) and g[x] else float("inf")
        print(f"max|g({x}) - g({y})| = {d:.2e} Eh/A")
        if d > a.tol_g:
            fails.append(f"gradient {x} vs {y}: {d:.2e} > {a.tol_g:.0e}")

if fails:
    print("FAIL:\n  " + "\n  ".join(fails) + f"\n(run outputs in {work})")
    sys.exit(1)
shutil.rmtree(work, ignore_errors=True)  # kept on failure
print("ok")
