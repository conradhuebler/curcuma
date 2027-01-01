#!/usr/bin/env python3
"""Fixed ROCm one-f kernels on the open-shell (UHF/UKS) path: switch on vs off vs the CPU of the same binary.

Claude Generated (Jan 1 2027). Open-shell counterpart of check_qm_gpu_rocm_f.py (same structure input, --copies 4 builds
the tetramer; with --drop-h one H of the first copy is removed, so the unpaired electron stays on one formyl radical:
the cationic tetramer delocalises the hole over four copies and its UHF/UKS SCF does not converge in 100 iterations). The UHF/UKS SCF loop runs on the host; J/K come from the device two-density build (QMGpuJK::buildSpin)
and the two-electron gradient from QMGpuGrad2e::computeUHF, so no -gpu_strict (the host loop is a counted fallback).
Modes:
  jk   : integral-direct SCF (-qm.scf_direct on -qm.gpu_direct on) four times: device with CURCUMA_QM_GPU_DIRECT_MD_F=1,
         the same with a capped grid (CURCUMA_QM_GPU_DIRECT_MD_F_BLOCKS), the default device path and the CPU. Passes
         when every pair of E_elec agrees to --tol-e Eh and the switch-on runs list md-f classes in the builder summary
         (CURCUMA_QM_GPU_DIRECT_PROFILE=1 prints it at release, rocm/qm_hip_direct.hip); hybrids use two-density builds,
         pure functionals J[Pa + Pb] from the closed-shell build (buildCoulombOnly). The host
         J/K check (CURCUMA_QM_GPU_JK_CHECK) exists for the closed-shell loop only.
  grad : -gradient -dump_gradient: CURCUMA_QM_GPU_GRAD_MD_F=1, the same with a capped grid, the default device path and
         the CPU. Passes when the two-electron gradient of each device run agrees with the CPU from the same densities
         (CURCUMA_QM_GPU_GRAD_CHECK, <= --tol-g Eh/Bohr; hybrids with the UHF weight, pure functionals J only on Pa + Pb), the gradients of the four (separate) runs agree to
         --tol-grun Eh/A, and the switch-on runs report "fixed one-f kernels on".
Backend: $CURCUMA_TEST_GPU, else $CURCUMA_QM_GPU_BACKEND, else rocm; any other backend, a missing plugin or device:
exit 77 (ctest SKIP).
"""
import argparse, os, re, shutil, subprocess, sys, tempfile, time

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "rocm"))

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--copies", type=int, choices=[1, 4], default=1)
ap.add_argument("--method", default="pbe")
ap.add_argument("--basis", default="def2-TZVP")
ap.add_argument("--charge", type=int, default=1)
ap.add_argument("--spin", type=int, default=1, help="number of unpaired electrons")
ap.add_argument("--mode", choices=["jk", "grad"], required=True)
ap.add_argument("--drop-h", action="store_true",
                help="drop the last H of the first copy (tetramer: formyl radical + 3 formaldehyde, spin localised)")
ap.add_argument("--blocks", default="64", help="capped grid of the second switch-on run")
ap.add_argument("--tol-e", type=float, default=1e-10)
ap.add_argument("--tol-g", type=float, default=1e-11)
ap.add_argument("--tol-grun", type=float, default=1e-9, help="gradients of separate SCF runs (host UHF loop: SCF noise)")
ap.add_argument("--keep", action="store_true", help="keep the run directory")
a = ap.parse_args()
if BACKEND != "rocm":
    print(f"backend {BACKEND}: these kernels exist in the ROCm plugin only: skipped")
    sys.exit(77)
a.curcuma = os.path.abspath(a.curcuma)
work = tempfile.mkdtemp(prefix="qm_gpu_rocm_f_uhf_")

lines = [l.split() for l in open(a.xyz).read().splitlines()[2:] if l.strip()]
atoms = []
for dx, dy in ([(0, 0)] if a.copies == 1 else [(0, 0), (4, 0), (0, 4), (4, 4)]):
    atoms += [(s, float(x) + dx, float(y) + dy, float(z)) for s, x, y, z in lines]
if a.drop_h:  # last H of the first copy
    del atoms[max(i for i in range(len(lines)) if atoms[i][0] == "H")]
xyz = os.path.join(work, "input.xyz")
with open(xyz, "w") as f:
    f.write(f"{len(atoms)}\n{'tetramer' if a.copies == 4 else 'monomer'}\n")
    for s, x, y, z in atoms:
        f.write(f"{s} {x:.6f} {y:.6f} {z:.6f}\n")

SWITCH = {"jk": "CURCUMA_QM_GPU_DIRECT_MD_F", "grad": "CURCUMA_QM_GPU_GRAD_MD_F"}[a.mode]


def run(tag, gpu, env_extra, extra):
    cmd = [a.curcuma, "-sp", xyz, "-method", a.method, "-qm.basis", a.basis, "-charge", str(a.charge), "-spin",
           str(a.spin), "-qm.scf_threshold", "1e-10", "-qm.threads", "4", "-verbosity", "2", "-no_bmt"] + extra
    if gpu:
        cmd += ["-gpu", BACKEND]
    env = {k: v for k, v in os.environ.items() if not k.startswith(SWITCH)}
    env.update(env_extra)
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1400, env=env, cwd=work)
    wall = time.time() - t0
    txt = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
    with open(os.path.join(work, tag + ".txt"), "w") as f:
        f.write(txt)
    if gpu and ("not loadable" in txt or "no GPU plugin" in txt):
        print(f"no usable {BACKEND} device/plugin: skipped")
        sys.exit(77)
    if r.returncode != 0:
        print(txt[-3000:])
        sys.exit(f"run {tag} ended with exit code {r.returncode}")
    if "unrestricted" not in txt:
        sys.exit(f"run {tag}: no unrestricted SCF (check -charge/-spin)")
    m = list(re.finditer(r"E_elec:\s*(-?\d+\.\d+) Eh", txt))
    if not m:
        print(txt[-3000:])
        sys.exit(f"run {tag}: no converged energy")
    if gpu and re.search(r"x qm_direct|x qm_grad|x qm_jk", txt):
        sys.exit(f"run {tag}: device J/K or gradient fell back to the host")
    return float(m[-1].group(1)), txt, wall


def grad_of(path):
    return [float(t) for l in open(path) if not l.startswith("#") and l.strip() for t in l.split()]


fails = []
if a.mode == "jk":
    direct = ["-qm.scf_direct", "on"]
    prof = {"CURCUMA_QM_GPU_DIRECT_PROFILE": "1"}
    runs = {}
    runs["on"] = run("on", True, dict(prof, **{SWITCH: "1"}), direct + ["-qm.gpu_direct", "on"])
    runs["on_capped"] = run("on_capped", True, dict(prof, **{SWITCH: "1", SWITCH + "_BLOCKS": a.blocks}),
                            direct + ["-qm.gpu_direct", "on"])
    runs["off"] = run("off", True, prof, direct + ["-qm.gpu_direct", "on"])
    runs["cpu"] = run("cpu", False, {}, direct)
    for tag in ("on", "on_capped", "off"):
        txt = runs[tag][1]
        m = re.search(r"QM: device direct J/K \(at release\): (\d+) direct J/K builds", txt)
        m2 = re.search(r"(\d+) of them two-density", txt)
        nmdf = len(re.findall(r"^\s*class \(\w\w\|\w\w\) md-f:", txt, re.M))
        ngen = len(re.findall(r"^\s*class \(\w\w\|\w\w\) generic:", txt, re.M))
        if not m:
            fails.append(f"{tag}: no device J/K summary (device direct J/K did not run)")
            continue
        print(f"{tag:10s} E_elec {runs[tag][0]:.10f}  builds {m.group(1)} (two-density {m2.group(1) if m2 else 0}), classes md-f {nmdf}"
              f" generic {ngen}, wall {runs[tag][2]:.1f} s")
        if (nmdf > 0) != (tag != "off"):
            fails.append(f"{tag}: {nmdf} md-f classes")
    print(f"{'cpu':10s} E_elec {runs['cpu'][0]:.10f}  wall {runs['cpu'][2]:.1f} s")
    tags = list(runs)
    for i in range(len(tags)):
        for j in range(i + 1, len(tags)):
            d = abs(runs[tags[i]][0] - runs[tags[j]][0])
            print(f"|E({tags[i]}) - E({tags[j]})| = {d:.2e} Eh")
            if d > a.tol_e + 1e-13:
                fails.append(f"|E({tags[i]}) - E({tags[j]})| = {d:.2e} > {a.tol_e:.0e}")
else:
    g = {}
    chk = {"CURCUMA_QM_GPU_GRAD_CHECK": "1"}
    for tag, env in (("on", {SWITCH: "1"}), ("on_capped", {SWITCH: "1", SWITCH + "_BLOCKS": a.blocks}), ("off", {}),
                     ("cpu", None)):
        out = os.path.join(work, f"g_{tag}.txt")
        e, txt, wall = run(tag, env is not None, dict(chk, **(env or {})), ["-gradient", "-dump_gradient", out])
        g[tag] = grad_of(out)
        if env is None:
            print(f"{tag:10s} E_elec {e:.10f}  wall {wall:.1f} s")
            continue
        on = "fixed one-f kernels on" in txt
        if on != (tag != "off"):
            fails.append(f"{tag}: fixed one-f kernels {'used' if on else 'not used'}")
        # hybrids: UHF weight ("(UHF, kx ..)"); pure functionals (kx = 0): the closed-shell kernel on Pa + Pb
        m = re.search(r"QM GPU grad check: .*?max\|dev-cpu\|=(\S+)", txt)
        if not m:
            fails.append(f"{tag}: no 'QM GPU grad check' line (device 2e gradient did not run)")
        else:
            d = float(m.group(1))
            print(f"{tag:10s} E_elec {e:.10f}  2e gradient vs CPU (same densities): {d:.2e} Eh/Bohr, wall {wall:.1f} s")
            if d > a.tol_g:
                fails.append(f"{tag}: 2e gradient vs CPU {d:.2e} > {a.tol_g:.0e}")
    # separate runs: each host UHF/UKS SCF lands on its own density (seen: 2.3e-11 Eh/A between two device runs with
    # 2e gradients that agree with the CPU to 5e-13 from their own densities), so the kernel test is the check above
    for x, y, tol in (("on", "off", a.tol_grun), ("on_capped", "off", a.tol_grun), ("on_capped", "on", a.tol_grun),
                      ("on", "cpu", a.tol_grun), ("off", "cpu", a.tol_grun)):
        d = max(abs(p - q) for p, q in zip(g[x], g[y])) if len(g[x]) == len(g[y]) and g[x] else float("inf")
        print(f"max|g({x}) - g({y})| = {d:.2e} Eh/A")
        if d > tol:
            fails.append(f"gradient {x} vs {y}: {d:.2e} > {tol:.0e}")

if fails:
    print("FAIL:\n  " + "\n  ".join(fails) + f"\n(run outputs in {work})")
    sys.exit(1)
if a.keep:
    print(f"run outputs in {work}")
else:
    shutil.rmtree(work, ignore_errors=True)
print("ok")
