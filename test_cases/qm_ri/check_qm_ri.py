#!/usr/bin/env python3
"""WP10 density fitting (RI-J / RI-JK) checks for the native HF engine. Claude Generated (Oct 2026).

Modes (--check):
  energy          curcuma -sp -method hf -qm.ri <ri> vs the PySCF total energy in reference.json
                  (--tol, default 1e-8 Eh; same method and auxiliary basis, so near rounding) and vs ORCA 6.1
                  (--tol-orca, default 1e-7 Eh; ORCA uses its own thresholds).
  gradient        -sp -gradient -dump_gradient with -qm.ri <ri> vs the PySCF analytic DF gradient in reference_grad.json
                  (--tol-grad, default 5e-10 Eh/Bohr; scripts/ri_gradient_reference.py), plus sum of the components ~ 0.
  fd              dump_qm_gradient --ri <ri> --fd (--dump): analytic RI gradient vs the central finite difference of
                  curcuma's own RI energy (1e-7 Eh/Bohr, as ctest -L qm_grad; observed ~3e-9 = FD truncation).
  opt             -opt -qm.ri jk (tight) must reach the PySCF RI-JK minimum in reference_grad.json ("opt"):
                  energy 1e-9 Eh, interatomic distances 1e-4 Angstrom.
  gradient_error  a gradient that cannot be formed (3-index densities above -qm.ri_max_memory_mb) must fail loud
                  (non-zero exit, clear message), never return a number. (Before Oct 2026 every RI gradient
                  request was this error; the analytic RI gradient replaced it.)
  local_gradient_error  -gradient with -qm.ri_fit_radius 6 must fail loud (local fit has no gradient).
  hf3c            -method hf-3c ignores -qm.ri (warning) and returns the exact-integral energy.
  gpu_grad        -gpu <backend> -gradient with CURCUMA_QM_GPU_RI_GRAD_CHECK=1: device 3-index RI gradient vs the CPU one
                  (<= 1e-10 Eh/Bohr), full gradient vs PySCF (--tol-grad), no fallback. Exit 77 without plugin/device.
  storage         resource-saving RI (Oct 2026): the variant (--extra, e.g. -qm.ri_storage batched, -qm.ri_mixed_precision
                  true, -qm.gpu_ri_stream on) against the default stored run of the same binary: |dE| <= --tol (pass 1e-9),
                  E vs PySCF <= 1e-8, every --expect text in the variant's output; --gpu: -gpu <backend>, no fallback, exit 77
                  without plugin/device.
  gpu             -gpu <backend> with CURCUMA_QM_GPU_RI_CHECK=1: device J/K of the first build vs the CPU contraction
                  (<= 1e-10), energy vs PySCF, no fallback, every --expect text. Exit 77 (ctest SKIP) without plugin/device.
  gpu_cpu         (Nov 2026) the device variant (--extra) against the CPU RI run of the same binary on --xyz: check line
                  <= 1e-10, |dE| <= --tol per atom, same iterations, --expect texts, no fallback. Exit 77 without device.
  gpu_localk      (Nov 2026) -qm.ri_k_local with -gpu cuda: counted fallback to the CPU builds; -gpu_strict true stops.
Plain python3 (no numpy): parses E_elec and E_nn (verbosity 2, 10 decimals).

Device backend (QM ROCm WP6, Nov 2026): --gpu-backend cuda|rocm, default cuda or $CURCUMA_QM_GPU_BACKEND (the flag
--gpu is taken: it switches --check storage to the device path). The device checks (gpu, gpu_grad, storage --gpu) run
with -gpu <backend>; they exit 77 without a usable plugin/device of the backend, and for a backend other than cuda also
when the run reports a plugin entry point that the backend's plugin does not export ("no entry point", stage not
ported yet, docs/QM_ROCM_STATUS.md).
"""
import argparse, json, os, re, shutil, subprocess, sys, tempfile

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "cuda"))  # GPU backend under test (cuda, rocm, sycl)

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--ref", required=True)
ap.add_argument("--mol", required=True)
ap.add_argument("--ri", default="jk")
ap.add_argument("--check", default="energy")
ap.add_argument("--set", default="pyscf", help="reference set: pyscf | pyscf_cartesian")
ap.add_argument("--tol", type=float, default=1e-8)
ap.add_argument("--tol-orca", type=float, default=1e-7)
ap.add_argument("--extra", default="", help="extra curcuma flags (one string, use --extra=...)")
ap.add_argument("--dump", default="", help="dump_qm_gradient binary (--check fd)")
ap.add_argument("--tol-grad", type=float, default=5e-10)
ap.add_argument("--expect", default="", help="--check storage: text that must appear in the variant's output (one or more, '|'-separated)")
ap.add_argument("--gpu", action="store_true", help="--check storage: the variant runs with -gpu <backend> (exit 77 without device)")
# Claude Generated (Nov 2026, QM ROCm WP6): device backend; CURCUMA_QM_GPU_BACKEND sets the default for a ctest run
ap.add_argument("--gpu-backend", default=BACKEND,
                help="device backend of the GPU checks: cuda or rocm (default cuda, or $CURCUMA_QM_GPU_BACKEND)")
ap.add_argument("--xyz", default="", help="--check gpu_cpu: structure file (default: the --mol structure)")
ap.add_argument("--base-extra", default="", help="--check gpu_cpu: flags of both runs (one string, use --base-extra=...)")
a = ap.parse_args()
if a.gpu_backend not in ("cuda", "rocm", "sycl"):
    ap.error("--gpu-backend / CURCUMA_QM_GPU_BACKEND must be cuda, rocm or sycl, not " + a.gpu_backend)
GB = a.gpu_backend
BACKEND = GB


# one row of the SCF table (qm_scf_print.h) without its time column. Claude Generated (Dec 2026)
SCF_ROW = re.compile(r"\s\d+\s+-?\d+\.\d{10}(?:\s+\d\.\d\de[+-]\d+){3}")


def scf_rows(txt):
    return [m.group() for m in map(SCF_ROW.search, txt.splitlines()) if m]


def no_device(txt):
    """True when the device run had no usable plugin/device of the backend (or, for a backend other than cuda, the
    plugin lacks an entry point the run needed): the check is skipped (exit 77)."""
    if "no GPU plugin" in txt or "not loadable" in txt or "cudaSetDevice failed" in txt or "hipSetDevice failed" in txt:
        return True
    return GB != "cuda" and "no entry point" in txt

ref = json.load(open(a.ref))[a.mol]
xyz = os.path.join(os.path.dirname(os.path.abspath(a.ref)), ref["xyz"])


def run(args, env=None):
    cmd = [a.curcuma, "-sp", xyz, "-no_bmt"] + args + a.extra.split()
    e = dict(os.environ)
    if env:
        e.update(env)
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, env=e)
    return out.returncode, re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)


def energy(txt):
    ee = re.search(r"E_elec: (-?\d+\.\d+) Eh", txt)
    en = re.search(r"E_nn\s*: (-?\d+\.\d+) Eh", txt)
    if not ee or not en:
        print(txt[-3000:])
        sys.exit("no E_elec / E_nn in the output")
    return float(ee.group(1)) + float(en.group(1))


hf = ["-method", "hf", "-qm.scf_threshold", "1e-10", "-verbosity", "2"]

if a.check == "energy":
    rc, txt = run(hf + ["-qm.ri", a.ri])
    if rc != 0:
        print(txt[-3000:])
        sys.exit(f"curcuma exited with {rc}")
    if a.ri != "off" and f"RI-{a.ri.upper()} with" not in txt:
        print(txt[-3000:])
        sys.exit("the RI path did not run")
    e = energy(txt)
    d = e - ref[a.set][a.ri]
    ok = abs(d) <= a.tol
    line = f"{a.mol} ri={a.ri} set={a.set} E={e:.10f} ref={ref[a.set][a.ri]:.10f} diff={d:+.2e} (tol {a.tol:.0e})"
    if a.set == "pyscf":
        do = e - ref["orca"][a.ri]
        ok = ok and abs(do) <= a.tol_orca
        line += f"  ORCA diff={do:+.2e} (tol {a.tol_orca:.0e})"
    print(line + ("  ok" if ok else "  FAIL"))
    sys.exit(0 if ok else 1)

BOHR = 0.529177210903  # curcuma's CODATA 2018 value; -dump_gradient writes Eh/Angstrom


def read_dump(path):
    """-dump_gradient file -> (energy, gradient Eh/Bohr atom-major)."""
    e, g = None, []
    for line in open(path):
        if line.startswith("# energy"):
            e = float(line.split()[2])
        elif not line.startswith("#") and line.strip():
            g += [float(x) * BOHR for x in line.split()]
    return e, g


def gradient_ref():
    return json.load(open(os.path.join(os.path.dirname(os.path.abspath(a.ref)), "reference_grad.json")))


if a.check == "gradient":
    gref = gradient_ref()["cases"][a.mol + ("_cartesian" if a.set == "pyscf_cartesian" else "")]
    xyz = os.path.join(os.path.dirname(os.path.abspath(a.ref)), "..", gref["xyz"])
    with tempfile.TemporaryDirectory() as tmp:
        dump = os.path.join(tmp, "g.txt")
        cmd = [a.curcuma, "-sp", xyz, "-no_bmt", "-method", "hf", "-qm.ri", a.ri, "-qm.scf_threshold", "1e-10",
               "-gradient", "-dump_gradient", dump, "-verbosity", "1"] + a.extra.split()
        if gref.get("cartesian"):
            cmd += ["-qm.cartesian_d", "true"]
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
        if out.returncode != 0 or not os.path.exists(dump):
            print((out.stdout + out.stderr)[-3000:])
            sys.exit(f"curcuma exited with {out.returncode} / no gradient file")
        e, g = read_dump(dump)
    r = gref[a.ri]
    d = max(abs(x - y) for x, y in zip(g, r["gradient"]))
    sums = [abs(sum(g[k::3])) for k in range(3)]
    de = e - r["energy"]
    ok = d <= a.tol_grad and max(sums) <= 1e-10 and abs(de) <= 1e-8 and len(g) == len(r["gradient"])
    print(f"{a.mol} ri={a.ri} max|g - PySCF| = {d:.2e} Eh/Bohr (tol {a.tol_grad:.0e}, max|g| {r['max_abs']:.3e}), "
          f"max|sum| {max(sums):.1e}, dE {de:+.1e}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "fd":
    cmd = [a.dump, xyz, "--ri", a.ri, "--fd", "--threads", "4"] + a.extra.split()
    got = json.loads(subprocess.run(cmd, capture_output=True, text=True, timeout=3000, check=True).stdout)
    d = max(abs(x - y) for x, y in zip(got["gradient"], got["fd_gradient"]))
    ok = d <= 1e-7
    print(f"{a.mol} ri={a.ri} max|g - FD(own RI energy)| = {d:.2e} Eh/Bohr (h = {got['fd_step_bohr']} Bohr, tol 1e-7)  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "opt":
    o = gradient_ref()["opt"][a.mol]
    start = os.path.join(os.path.dirname(os.path.abspath(a.ref)), "..", o["start"])
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copy(start, os.path.join(tmp, "start.xyz"))
        subprocess.run([a.curcuma, "-opt", "start.xyz", "-method", "hf", "-qm.ri", "jk", "-no_bmt", "-verbosity", "0",
                        "-qm.scf_threshold", "1e-9", "-opt.convergence_preset", "tight"] + a.extra.split(),
                       cwd=tmp, capture_output=True, text=True, timeout=3000, check=True)
        subprocess.run([a.curcuma, "-sp", "start.opt.xyz", "-method", "hf", "-qm.ri", "jk", "-no_bmt", "-verbosity", "0",
                        "-qm.scf_threshold", "1e-10", "-gradient", "-dump_gradient", "g.txt"] + a.extra.split(),
                       cwd=tmp, capture_output=True, text=True, timeout=3000, check=True)
        e, g = read_dump(os.path.join(tmp, "g.txt"))
        L = open(os.path.join(tmp, "start.opt.xyz")).read().splitlines()
        nat = int(L[0])
        x = [list(map(float, l.split()[1:4])) for l in L[2:2 + nat]]
    xr = [o["geometry_angstrom"][3 * i:3 * i + 3] for i in range(nat)]
    dist = lambda X, i, j: sum((X[i][k] - X[j][k]) ** 2 for k in range(3)) ** 0.5
    dd = max(abs(dist(x, i, j) - dist(xr, i, j)) for i in range(nat) for j in range(i + 1, nat))
    ok = abs(e - o["energy"]) <= 1e-9 and dd <= 1e-4
    print(f"{a.mol} -opt -qm.ri jk: E {e:.10f} ref {o['energy']:.10f} diff {e - o['energy']:+.1e}, max|d r_ij| {dd:.1e} A, "
          f"max|g| at the curcuma minimum {max(map(abs, g)):.1e} Eh/Bohr  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gradient_error":
    # H2O/def2-SVP with def2-universal-JKFIT: packed tensor 0.27 MB (naux 113, n(n+1)/2 = 300; 0.52 MB before the
    # packed layout, Oct 2026), the gradient needs as much again
    rc, txt = run(["-method", "hf", "-qm.ri", a.ri, "-gradient", "-qm.ri_max_memory_mb", "0.4", "-verbosity", "1"])
    msg = "RI gradient not possible" in txt
    print(f"exit code {rc}, message {'found' if msg else 'missing'}")
    sys.exit(0 if (rc != 0 and msg) else 1)

if a.check == "local_gradient_error":
    # -qm.ri_fit_radius > 0 (local exchange fit, Oct 2026): the gradient is not implemented and must fail loud
    rc, txt = run(["-method", "hf", "-qm.ri", "jk", "-gradient", "-qm.ri_fit_radius", "6", "-verbosity", "1"])
    msg = "RI gradient not implemented for the local fit" in txt
    print(f"exit code {rc}, message {'found' if msg else 'missing'}")
    sys.exit(0 if (rc != 0 and msg) else 1)

if a.check == "hf3c":
    rc1, t1 = run(["-method", "hf-3c", "-qm.ri", a.ri, "-verbosity", "1"])
    rc0, t0 = run(["-method", "hf-3c", "-verbosity", "1"])
    m1 = re.search(r"Single Point Energy = (-?\d+\.\d+)", t1)
    m0 = re.search(r"Single Point Energy = (-?\d+\.\d+)", t0)
    warned = "hf-3c: -qm.ri" in t1 and "ignored" in t1
    ok = rc0 == 0 and rc1 == 0 and m0 and m1 and m0.group(1) == m1.group(1) and warned
    print(f"hf-3c with -qm.ri {a.ri}: {m1.group(1) if m1 else 'NA'}, without: {m0.group(1) if m0 else 'NA'}, "
          f"warning {'found' if warned else 'missing'}")
    sys.exit(0 if ok else 1)

if a.check == "gpu_grad":
    gref = gradient_ref()["cases"][a.mol][a.ri]
    with tempfile.TemporaryDirectory() as tmp:
        dump = os.path.join(tmp, "g.txt")
        rc, txt = run(hf + ["-qm.ri", a.ri, "-gpu", BACKEND, "-qm.threads", "4", "-gradient", "-dump_gradient", dump],
                      env={"CURCUMA_QM_GPU_RI_GRAD_CHECK": "1"})
        if no_device(txt):
            print("no usable %s device/plugin (or entry point): skipped" % GB.upper())
            sys.exit(77)
        m = re.search(r"QM GPU RI grad check: natoms=(\d+) max\|dev-cpu\|=(\S+)", txt)
        if rc != 0 or not m or not os.path.exists(dump):
            print(txt[-3000:])
            sys.exit("device RI gradient did not run (no check line)")
        if "GPU fallbacks during this run" in txt:
            print(txt[-3000:])
            sys.exit("the run reported a GPU fallback")
        e, g = read_dump(dump)
    dd = float(m.group(2))
    d = max(abs(x - y) for x, y in zip(g, gref["gradient"]))
    ok = dd <= 1e-10 and d <= a.tol_grad
    print(f"{a.mol} ri={a.ri} device vs CPU 3-index gradient: max|d|={dd:.2e}; full gradient vs PySCF {d:.2e} Eh/Bohr  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gpu":
    rc, txt = run(hf + ["-qm.ri", a.ri, "-gpu", BACKEND, "-qm.threads", "4"], env={"CURCUMA_QM_GPU_RI_CHECK": "1"})
    if "no GPU plugin" in txt or "not loadable" in txt or "cudaSetDevice failed" in txt:
        print("no usable CUDA device/plugin: skipped")
        sys.exit(77)
    m = re.search(r"QM GPU RI check: n=(\d+) naux=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", txt)
    if rc != 0 or not m:
        print(txt[-3000:])
        sys.exit("device RI path did not run (no check line)")
    if "GPU fallbacks during this run" in txt:
        print(txt[-3000:])
        sys.exit("the run reported a GPU fallback")
    missing = [x for x in a.expect.split("|") if x and x not in txt]  # Claude Generated (Nov 2026)
    if missing:
        print(txt[-4000:])
        sys.exit(f"expected text missing in the device output: {missing}")
    if "gpu_ri_fit on" in a.extra and "solve device" not in txt:  # -qm.gpu_ri_fit (Claude Generated, Oct 2026)
        print(txt[-3000:])
        sys.exit("-qm.gpu_ri_fit on, but the metric solve did not run on the device")
    dJ, dK = float(m.group(3)), float(m.group(4))
    e = energy(txt)
    d = e - ref["pyscf"][a.ri]
    ok = dJ <= 1e-10 and dK <= 1e-10 and abs(d) <= a.tol
    print(f"{a.mol} ri={a.ri} device vs CPU: max|dJ|={dJ:.2e} max|dK|={dK:.2e}; E={e:.10f} diff PySCF={d:+.2e}  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "storage":
    # reference: default (stored, FP64, CPU) run without the variant flags
    cmd0 = [a.curcuma, "-sp", xyz, "-no_bmt"] + hf + ["-qm.ri", a.ri, "-qm.threads", "4"]
    out0 = subprocess.run(cmd0, capture_output=True, text=True, timeout=3000)
    t0 = re.sub(r"\x1b\[[0-9;]*m", "", out0.stdout + out0.stderr)
    if out0.returncode != 0:
        print(t0[-3000:])
        sys.exit("reference run failed")
    var = hf + ["-qm.ri", a.ri, "-qm.threads", "4"] + (["-gpu", BACKEND] if a.gpu else [])
    rc, txt = run(var)
    if a.gpu and no_device(txt):
        print("no usable %s device/plugin (or entry point): skipped" % GB.upper())
        sys.exit(77)
    if rc != 0:
        print(txt[-3000:])
        sys.exit(f"variant run exited with {rc}")
    missing = [x for x in a.expect.split("|") if x and x not in txt]
    if missing:
        print(txt[-4000:])
        sys.exit(f"expected text missing in the variant output: {missing}")
    if a.gpu and "GPU fallbacks during this run" in txt:
        print(txt[-3000:])
        sys.exit("the run reported a GPU fallback")
    e0, e = energy(t0), energy(txt)
    d, dp = e - e0, e - ref["pyscf"][a.ri]
    ok = abs(d) <= a.tol and abs(dp) <= 1e-8
    print(f"{a.mol} ri={a.ri} [{a.extra}] E={e:.10f} stored={e0:.10f} diff={d:+.2e} (tol {a.tol:.0e}), PySCF diff={dp:+.2e}  "
          f"{'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gpu_cpu":
    # Claude Generated (Nov 2026, docs/QM_RI_GPU_2026-11.md): device RI-JK variant (--extra) against the CPU RI-JK run of the
    # same binary on any structure (--xyz, no PySCF reference): the J/K check line of the first device build (<= 1e-10),
    # |dE| <= --tol Eh per atom, the same iteration count, every --expect text, no GPU fallback. Exit 77 without device.
    xyz_c = a.xyz if a.xyz else xyz
    nat = int(open(xyz_c).readline().split()[0])
    def runx(args, env=None):
        cmd = [a.curcuma, "-sp", xyz_c, "-no_bmt"] + args
        e = dict(os.environ)
        if env:
            e.update(env)
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, env=e)
        return out.returncode, re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
    base = hf + ["-qm.ri", a.ri, "-qm.threads", "4"] + a.base_extra.split()
    rc0, t0 = runx(base)
    if rc0 != 0:
        print(t0[-3000:])
        sys.exit("CPU reference run failed")
    rc, txt = runx(base + ["-gpu", BACKEND] + a.extra.split(), env={"CURCUMA_QM_GPU_RI_CHECK": "1"})
    if "no GPU plugin" in txt or "not loadable" in txt or "cudaSetDevice failed" in txt:
        print("no usable CUDA device/plugin: skipped")
        sys.exit(77)
    m = re.search(r"QM GPU RI check: n=(\d+) naux=(\d+) max\|dJ\|=(\S+) max\|dK\|=(\S+)", txt)
    if rc != 0 or not m:
        print(txt[-3000:])
        sys.exit("device RI path did not run (no check line)")
    if "GPU fallbacks during this run" in txt:
        print(txt[-3000:])
        sys.exit("the run reported a GPU fallback")
    missing = [x for x in a.expect.split("|") if x and x not in txt]
    if missing:
        print(txt[-4000:])
        sys.exit(f"expected text missing in the device output: {missing}")
    dJ, dK = float(m.group(3)), float(m.group(4))
    e0, e = energy(t0), energy(txt)
    i0, i1 = len(scf_rows(t0)), len(scf_rows(txt))
    ok = dJ <= 1e-10 and dK <= 1e-10 and abs(e - e0) <= a.tol * nat and i0 == i1
    print(f"{os.path.basename(xyz_c)} ri={a.ri} [{a.extra}] device vs CPU: max|dJ|={dJ:.2e} max|dK|={dK:.2e}; E={e:.10f} "
          f"CPU={e0:.10f} diff={e - e0:+.2e} (tol {a.tol:.0e}/atom x {nat}), iterations {i1}/{i0}  {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)

if a.check == "gpu_localk":
    # Claude Generated (Nov 2026, docs/QM_RI_GPU_2026-11.md): -qm.ri_k_local has no device path. With -gpu cuda the RI
    # builds run on the CPU and the fallback is counted (never a silent device run); -gpu_strict true stops with an error.
    flags = hf + ["-qm.ri", "jk", "-qm.threads", "4", "-qm.ri_k_local", "true", "-gpu", BACKEND]
    rc1, t1 = run(flags)
    if "no GPU plugin" in t1 or "not loadable" in t1 or "cudaSetDevice failed" in t1:
        print("no usable CUDA device/plugin: skipped")
        sys.exit(77)
    rc2, t2 = run(flags + ["-gpu_strict", "true"])
    msg = "local RI-K has no device path"
    ok1 = rc1 == 0 and msg in t1 and "GPU fallbacks during this run" in t1
    ok2 = rc2 != 0 and msg in t2 and "-gpu_strict" in t2
    print(f"-qm.ri_k_local with -gpu cuda: rc {rc1}, counted fallback {'yes' if ok1 else 'no'}; with -gpu_strict true: rc {rc2}, "
          f"stopped {'yes' if ok2 else 'no'}  {'ok' if ok1 and ok2 else 'FAIL'}")
    if not (ok1 and ok2):
        print(t1[-2000:])
        print(t2[-2000:])
    sys.exit(0 if ok1 and ok2 else 1)

sys.exit("unknown --check " + a.check)
