#!/usr/bin/env python3
"""Kohn-Sham DFT on the GPU (cuda/qm_gpu_xc.cu, device SCF loop, device KS gradient) vs the CPU of the same binary.

Claude Generated (Oct 2026, GPU KS-DFT G1-G4). Modes:
  xc    : -gpu cuda -qm.gpu_scf off with CURCUMA_QM_GPU_XC_CHECK=1; every V_xc build also runs on the CPU from the SAME
          density and prints "QM GPU XC check: ...". Passes when max rel |dV| <= --tol-v and rel |dE_xc| <= --tol-exc for
          every build, the electron count and the number of points above the threshold agree.
  scf   : -gpu cuda (device run, --dev-extra) vs -gpu none (--cpu-extra): |E(dev) - E(cpu)| <= --tol-e and the SCF
          iteration counts differ by at most --tol-it; --loop device requires the device-resident loop
          ("device-resident loop" in the output), --loop host forbids it.
  grad  : -dump_gradient of a device run (CURCUMA_QM_GPU_XC_CHECK=1, CURCUMA_QM_GPU_GRAD_CHECK=1) vs a CPU run:
          XC gradient parts vs the CPU from the same density (<= --tol-xcg Eh/Bohr), device 2e part vs the CPU 2e part
          (<= --tol-2e), total gradient of the two runs (<= --tol-total Eh/Bohr).
  opt   : -opt (tight) with -gpu cuda and with -gpu none from the same start; the two minima must agree in total energy
          (<= --tol-opt-e Eh, read from the -sp of each optimised structure on the CPU) and geometry (largest change
          of an interatomic distance <= --tol-rmsd Angstrom); the device run must have used the device XC gradient (no fallback).
  fallback : the device run must report a counted GPU fallback "qm_xc" and still give the CPU energy (--tol-e);
          with --strict, -gpu_strict true must end the run with exit code 3.
Common: --extra for both runs. A run reporting any GPU fallback fails (except mode fallback), unless every counted
name is listed in --allow-fallback (comma separated).
Double hybrids (WP12 stage 3, Claude Generated, Oct 31 2026): the scf mode also compares the total energy line
"E(<method>) = ... Eh" (12 decimals) when both runs print it; grad with --dh also requires the F_xc check lines of the
Z-vector ("QM GPU FXC check", rel <= --tol-v), the XC response gradient ("QM GPU DH XC grad check", <= --tol-xcg), the
PT2 2e part ("QM GPU DH PT2 2e check", <= --tol-2e) and, with RI-PT2, the 3-index part ("QM GPU DH RI grad check",
<= --tol-2e). fallback --fallback-name NAME expects that name instead of qm_xc (--strict: exit code 3 naming it).
Exit 77 (ctest SKIP) when no CUDA plugin / device is usable (--gpu rocm: also when the plugin lacks the entry point).
--gpu (default cuda, or $CURCUMA_QM_GPU_BACKEND) selects the device backend of every device run.
"""
import argparse, os, re, subprocess, sys, tempfile

BACKEND = os.environ.get("CURCUMA_TEST_GPU", os.environ.get("CURCUMA_QM_GPU_BACKEND", "cuda"))  # GPU backend under test (cuda, rocm, sycl)

BOHR_IN_ANGSTROM = 0.529177210903  # CODATA 2018, as src/core/units.h

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--xyz", required=True)
ap.add_argument("--method", default="pbe")
ap.add_argument("--basis", default="def2-SVP")
ap.add_argument("--mode", choices=["xc", "scf", "grad", "opt", "fallback"], required=True)
ap.add_argument("--loop", choices=["device", "host", "any"], default="any")
ap.add_argument("--extra", default="")
ap.add_argument("--dev-extra", default="")
ap.add_argument("--cpu-extra", default="")
ap.add_argument("--tol-v", type=float, default=1e-11)
ap.add_argument("--tol-exc", type=float, default=1e-11)
ap.add_argument("--tol-e", type=float, default=1e-9)
ap.add_argument("--tol-it", type=int, default=1)
ap.add_argument("--tol-xcg", type=float, default=1e-9)
ap.add_argument("--tol-2e", type=float, default=1e-9)
ap.add_argument("--tol-total", type=float, default=1e-8)
ap.add_argument("--strict", action="store_true")
ap.add_argument("--tol-opt-e", type=float, default=1e-8)
ap.add_argument("--tol-rmsd", type=float, default=1e-4)
ap.add_argument("--allow-fallback", default="")
ap.add_argument("--dh", action="store_true")
ap.add_argument("--fallback-name", default="qm_xc")
ap.add_argument("--expect", action="append", default=[], help="regex the device run must print (Claude Generated, Dec 2026)")
ap.add_argument("--gpu", default=BACKEND, choices=["cuda", "rocm", "sycl"])
a = ap.parse_args()
if a.gpu not in ("cuda", "rocm", "sycl"):  # a default from $CURCUMA_QM_GPU_BACKEND is not checked by choices
    ap.error("--gpu / CURCUMA_QM_GPU_BACKEND must be cuda, rocm or sycl, not " + a.gpu)
BACKEND = a.gpu
# J engine exists in the CUDA source only (CUDA and SYCL builds). Claude Generated (Dec 2026). FP32 V_xc is ported to ROCm
# (Jan 2027, rocm/qm_hip_xc.hip), but there the host loop of these cases needs 4-6 more iterations than the CPU (limit 3);
# its own test is qm_gpu_rocm_xc_fp32_*
if BACKEND == "rocm" and any(f in a.dev_extra for f in ("-qm.gpu_j_engine on", "-qm.gpu_xc_fp32 on")):
    print("J engine not ported to ROCm / FP32 V_xc iteration limit not met on ROCm: skipped")
    sys.exit(77)
a.curcuma, a.xyz = os.path.abspath(a.curcuma), os.path.abspath(a.xyz)
work = tempfile.mkdtemp(prefix="qm_gpu_dft_")


def run(gpu, extra, env_extra=None, dump=False, threshold="1e-10"):
    cmd = [a.curcuma, "-sp", a.xyz, "-method", a.method, "-qm.basis", a.basis, "-gpu", gpu,
           "-qm.scf_threshold", threshold, "-qm.threads", "4", "-verbosity", "2", "-no_bmt"]
    out = os.path.join(work, f"g_{gpu}.txt")
    if dump:
        cmd += ["-dump_gradient", out]
    cmd += (a.extra + " " + extra).split()
    env = dict(os.environ)
    env.update(env_extra or {})
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, env=env, cwd=work)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
    m = list(re.finditer(r"E_elec:\s*(-?\d+\.\d+) Eh", txt))
    global last_total
    mt = list(re.finditer(r"\]\s+E\((?!KS hybrid|PT2|disp)[^)]+\)\s*=\s*(-?\d+\.\d+) Eh", txt))
    last_total = float(mt[-1].group(1)) if mt else None
    it = re.search(r"SCF converged in (\d+) iterations", txt)
    g = []
    if dump and os.path.exists(out):
        for line in open(out):
            if not line.startswith("#") and line.strip():
                g += [float(x) * BOHR_IN_ANGSTROM for x in line.split()]  # Eh/Angstrom -> Eh/Bohr
        os.remove(out)
    return (float(m[-1].group(1)) if m else None), (int(it.group(1)) if it else None), g, txt, r.returncode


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


def skip_check(txt, marker=None):
    # --gpu other than cuda (Claude Generated, Nov 2026, QM ROCm WP0): the device path did not run (marker missing,
    # mode fallback has none) and the plugin lacks an entry point (reported by the run, or the XC entry not
    # exported): the stage is not ported yet, skip. cuda is unchanged.
    if a.gpu != "cuda" and (marker is None or marker not in txt):
        m = re.search(r"no entry point (curcuma_\w+)", txt)
        missing = ([m.group(1)] if m else []) + [f"curcuma_{a.gpu}_{e}" for e in plugin_lacks(["create_qm_xc_spin"])]
        if missing:
            print(f"plugin libcurcuma_{a.gpu}.so has no entry point {', '.join(missing)}: skipped")
            sys.exit(77)
    # Claude Generated (Nov 2026, QM ROCm WP7, WP9 item from WP5): with the device marker present, a part of the run can
    # still have fallen back because the plugin lacks that part's entry point (as the qm_uhf/qm_fg/qm_ri scripts:
    # skip). Only entries the plugin really does not export count (nm -D); a fallback whose entry point exists stays a
    # failure (no_fallback). When the plugin cannot be inspected, the run's "no entry point" text decides.
    if a.gpu != "cuda":
        named = sorted(set(re.findall(rf"no entry point curcuma_{a.gpu}_(\w+)", txt)))
        if named:
            lacking = plugin_lacks(named)
            inspected = plugin_lacks(["__curcuma_probe_no_such_entry__"]) != []  # [] = plugin or nm not available
            missing = lacking if inspected else named
            if missing:
                print(f"plugin libcurcuma_{a.gpu}.so has no entry point "
                      f"{', '.join('curcuma_' + a.gpu + '_' + e for e in missing)}: skipped")
                sys.exit(77)
    if "not loadable" in txt or "no GPU plugin" in txt:
        print(f"no usable {a.gpu.upper()} device/plugin: skipped")
        sys.exit(77)


last_total = None
allowed = set(x for x in a.allow_fallback.split(",") if x)


def no_fallback(txt, what):
    if "GPU fallbacks during this run" not in txt:
        return
    names = set(re.findall(r"^\[WARN\]\s+\d+ x (\S+) - first:", txt, re.M))
    if not names or not names <= allowed:
        print(txt[-3000:])
        sys.exit(f"the {what} run reported a GPU fallback {sorted(names - allowed)} (allowed: {sorted(allowed)})")
    print(f"counted fallbacks (allowed): {sorted(names)}")


ok = True
if a.mode == "xc":
    e, it, _, txt, _ = run(BACKEND, a.dev_extra + " -qm.gpu_scf off", {"CURCUMA_QM_GPU_XC_CHECK": "1"})
    skip_check(txt)
    no_fallback(txt, "device")
    rows = re.findall(r"QM GPU XC check: n=(\d+) points=(\d+) max\|dV\|=(\S+) max\|V\|=(\S+) rel_dV=(\S+) dExc=(\S+) "
                      r"rel_dExc=(\S+) dEx=(\S+) dEc=(\S+) dN=(\S+) used dev=(\d+) cpu=(\d+) dev_ms=(\S+) cpu_ms=(\S+)", txt)
    if not rows:
        print(txt[-3000:])
        sys.exit("no 'QM GPU XC check' line: V_xc did not run on the device")
    worst_v = max(float(r[4]) for r in rows)
    worst_e = max(float(r[6]) for r in rows)
    worst_n = max(abs(float(r[9])) for r in rows)
    same_used = all(r[10] == r[11] for r in rows)
    ok = worst_v <= a.tol_v and worst_e <= a.tol_exc and worst_n <= 1e-10 and same_used
    print(f"{len(rows)} V_xc builds, n={rows[0][0]}, {rows[0][1]} points: max rel|dV| {worst_v:.2e} (tol {a.tol_v:.0e}), "
          f"max rel|dExc| {worst_e:.2e} (tol {a.tol_exc:.0e}), max|dN| {worst_n:.2e}, points used equal: {same_used}; "
          f"last build dev {rows[-1][12]} ms / cpu {rows[-1][13]} ms  {'ok' if ok else 'FAIL'}")
elif a.mode == "scf":
    e_d, it_d, _, txt, _ = run(BACKEND, a.dev_extra)
    skip_check(txt)
    no_fallback(txt, "device")
    if e_d is None or it_d is None:
        print(txt[-3000:])
        sys.exit("device run: no converged energy")
    dev_loop = "device-resident loop" in txt
    if a.loop == "device" and not dev_loop:
        print(txt[-3000:])
        sys.exit("the device-resident SCF loop did not run")
    if a.loop == "host" and dev_loop:
        sys.exit("the device-resident SCF loop ran although the host loop was expected")
    for rx in a.expect:
        if not re.search(rx, txt):
            print(txt[-3000:])
            sys.exit(f"the device run did not print '{rx}'")
    if "V_xc/E_xc on " + BACKEND not in txt:
        print(txt[-3000:])
        sys.exit("V_xc did not run on the device")
    tot_d = last_total
    e_c, it_c, _, txt_c, _ = run("none", a.cpu_extra)
    tot_c = last_total
    d = abs(e_d - e_c)
    ok = d <= a.tol_e and abs(it_d - it_c) <= a.tol_it
    tot = ""
    if tot_d is not None and tot_c is not None:
        dt_ = abs(tot_d - tot_c)
        ok = ok and dt_ <= a.tol_e
        tot = f"; total device={tot_d:.12f} cpu={tot_c:.12f} diff {dt_:.2e}"
    elif a.dh:
        ok = False
        tot = "; no total double-hybrid energy line"
    print(f"E_elec device={e_d:.10f} cpu={e_c:.10f} diff {d:.2e} (tol {a.tol_e:.0e}); iterations {it_d}/{it_c}{tot}; "
          f"loop {'device' if dev_loop else 'host'}  {'ok' if ok else 'FAIL'}")
    for line in txt.splitlines():
        if "QM: device SCF:" in line or "QM: SCF loop" in line:
            print(line.strip())
elif a.mode == "grad":
    env = {"CURCUMA_QM_GPU_XC_CHECK": "1", "CURCUMA_QM_GPU_GRAD_CHECK": "1", "CURCUMA_QM_GPU_RI_GRAD_CHECK": "1"}
    e_d, it_d, g_d, txt, _ = run(BACKEND, a.dev_extra, env, dump=True)
    skip_check(txt)
    no_fallback(txt, "device")
    m = re.search(r"QM GPU XC grad check: natoms=(\d+) max\|dbasis\|=(\S+) max\|dpoints\|=(\S+) max\|dweights\|=(\S+) "
                  r"max\|basis\|=(\S+) points_used dev=(\d+) cpu=(\d+) dev_ms=(\S+) cpu_ms=(\S+)", txt)
    m2 = re.search(r"QM GPU grad check: natoms=(\d+) max\|dev-cpu\|=(\S+)", txt)
    if not m or not m2:
        print(txt[-3000:])
        sys.exit("XC gradient or 2e gradient did not run on the device")
    dxc = max(float(m.group(2)), float(m.group(3)), float(m.group(4)))
    d2e = float(m2.group(2))
    e_c, it_c, g_c, _, _ = run("none", a.cpu_extra, dump=True)
    if not g_d or len(g_d) != len(g_c):
        sys.exit("no gradient dump")
    dt = max(abs(x - y) for x, y in zip(g_d, g_c))
    ok = dxc <= a.tol_xcg and d2e <= a.tol_2e and dt <= a.tol_total and m.group(6) == m.group(7)
    if a.dh:
        fx = [float(r) for r in re.findall(r"QM GPU FXC check: n=\d+ max\|dV\|=\S+ max\|V\|=\S+ rel_dV=(\S+)", txt)]
        rx = re.search(r"QM GPU DH XC grad check: natoms=\d+ max\|dbasis\|=(\S+) max\|dpoints\|=(\S+) "
                       r"max\|dweights\|=(\S+) max\|basis\|=\S+ points_used dev=(\d+) cpu=(\d+)", txt)
        p2 = re.search(r"QM GPU DH PT2 2e check: natoms=\d+ max\|dev-cpu\|=(\S+)", txt)
        r3 = re.search(r"QM GPU DH RI grad check: natoms=\d+ max\|dev-cpu\|=(\S+)", txt)
        ri = "-qm.dh_pt2 canonical" not in (a.extra + " " + a.dev_extra)
        if not fx or not rx or not p2 or (ri and not r3):
            print(txt[-3000:])
            sys.exit("a double-hybrid gradient part did not run on the device (F_xc, XC response, PT2 2e or RI 3-index)")
        dfx = max(fx)
        drx = max(float(rx.group(1)), float(rx.group(2)), float(rx.group(3)))
        dp2 = float(p2.group(1))
        dr3 = float(r3.group(1)) if r3 else 0.0
        ok = ok and dfx <= a.tol_v and drx <= a.tol_xcg and dp2 <= a.tol_2e and dr3 <= a.tol_2e and rx.group(4) == rx.group(5)
        print(f"double hybrid (same density): {len(fx)} F_xc builds max rel|dV| {dfx:.2e} (tol {a.tol_v:.0e}); XC response "
              f"gradient {drx:.2e} (tol {a.tol_xcg:.0e}); PT2 2e {dp2:.2e}; RI 3-index {dr3:.2e} (tol {a.tol_2e:.0e})")
    print(f"XC gradient dev vs cpu (same density): basis {float(m.group(2)):.2e}, points {float(m.group(3)):.2e}, "
          f"weights {float(m.group(4)):.2e} (tol {a.tol_xcg:.0e}; dev {m.group(8)} ms, cpu {m.group(9)} ms); "
          f"2e part {d2e:.2e} (tol {a.tol_2e:.0e}); total gradient dev run vs cpu run {dt:.2e} Eh/Bohr "
          f"(tol {a.tol_total:.0e})  {'ok' if ok else 'FAIL'}")
elif a.mode == "opt":
    import shutil, time

    def read_xyz(path):
        L = open(path).read().splitlines()
        n = int(L[0])
        return [list(map(float, l.split()[1:4])) for l in L[2:2 + n]]

    def dist_dev(x, y):
        """max |r_ij(x) - r_ij(y)| over all atom pairs (rotation/translation invariant, no numpy needed)."""
        import math
        m = 0.0
        for i in range(len(x)):
            for j in range(i + 1, len(x)):
                m = max(m, abs(math.dist(x[i], x[j]) - math.dist(y[i], y[j])))
        return m

    res = {}
    for gpu in [BACKEND, "none"]:
        d = os.path.join(work, gpu)
        os.makedirs(d)
        shutil.copy(a.xyz, os.path.join(d, "start.xyz"))
        t0 = time.time()
        r = subprocess.run([a.curcuma, "-opt", "start.xyz", "-method", a.method, "-qm.basis", a.basis, "-gpu", gpu,
                            "-no_bmt", "-verbosity", "1", "-qm.threads", "4", "-qm.scf_threshold", "1e-9",
                            "-opt.convergence_preset", "tight"] + (a.extra + " " + (a.dev_extra if gpu == BACKEND else a.cpu_extra)).split(),
                           cwd=d, capture_output=True, text=True, timeout=3000,
                           env=dict(os.environ, CURCUMA_QM_SCF_TRACE="1"))
        wall = time.time() - t0
        txt = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout + r.stderr)
        if gpu == BACKEND:
            skip_check(txt)
            no_fallback(txt, "device -opt")
            if "2e=device" not in txt:  # CURCUMA_QM_SCF_TRACE line of every gradient
                print(txt[-3000:])
                sys.exit(f"the -gpu {gpu} -opt did not run the gradient on the device")
        opt = os.path.join(d, "start.opt.xyz")
        if not os.path.exists(opt):
            print(txt[-3000:])
            sys.exit(f"no optimised structure for -gpu {gpu}")
        sp = subprocess.run([a.curcuma, "-sp", "start.opt.xyz", "-method", a.method, "-qm.basis", a.basis, "-gpu", "none",
                             "-no_bmt", "-verbosity", "2", "-qm.scf_threshold", "1e-10"] + a.extra.split(),
                            cwd=d, capture_output=True, text=True, timeout=3000)
        st = re.sub(r"\x1b\[[0-9;]*m", "", sp.stdout + sp.stderr)
        # total energy E_elec + E_nn: E_elec alone moves with E_nn when two minima differ by ~1e-6 A (WP11 stage 3:
        # tpss GPU/CPU -opt ended 8e-7 A apart, E_elec 1.2e-6 Eh apart)
        e = float(list(re.finditer(r"E_elec:\s*(-?\d+\.\d+) Eh", st))[-1].group(1)) \
            + float(list(re.finditer(r"E_nn\s*:\s*(-?\d+\.\d+) Eh", st))[-1].group(1))
        # double hybrids: the total energy (E_KS alone is not stationary at the double-hybrid minimum)
        mt = list(re.finditer(r"\]\s+E\((?!KS hybrid|PT2|disp)[^)]+\)\s*=\s*(-?\d+\.\d+) Eh", st))
        if mt:
            e = float(mt[-1].group(1))
        res[gpu] = (e, read_xyz(opt), wall)
    de = abs(res[BACKEND][0] - res["none"][0])
    rmsd = dist_dev(res[BACKEND][1], res["none"][1])
    ok = de <= a.tol_opt_e and rmsd <= a.tol_rmsd
    print(f"-opt minimum: E(gpu run) {res[BACKEND][0]:.10f} E(cpu run) {res['none'][0]:.10f} diff {de:.2e} Eh "
          f"(tol {a.tol_opt_e:.0e}); max |dr_ij| {rmsd:.2e} A (tol {a.tol_rmsd:.0e}); wall gpu {res[BACKEND][2]:.1f} s "
          f"cpu {res['none'][2]:.1f} s  {'ok' if ok else 'FAIL'}")
else:  # fallback
    e_d, it_d, _, txt, rc = run(BACKEND, a.dev_extra)
    skip_check(txt)
    if a.strict:
        _, _, _, txt_s, rc_s = run(BACKEND, a.dev_extra + " -gpu_strict true", dump=a.dh)  # --dh: with a gradient
        fn = a.fallback_name
        ok = rc_s == 3 and fn in txt_s
        print(f"-gpu_strict true: exit code {rc_s} (expected 3), {fn} named: {fn in txt_s}  {'ok' if ok else 'FAIL'}")
        sys.exit(0 if ok else 1)
    counted = "GPU fallbacks during this run" in txt and a.fallback_name in txt
    e_c, it_c, _, _, _ = run("none", a.cpu_extra)
    d = abs(e_d - e_c) if e_d is not None and e_c is not None else 1.0
    ok = counted and d <= a.tol_e
    print(f"{a.fallback_name} fallback counted: {counted}; E_elec device-run={e_d} cpu={e_c} diff {d:.2e}  {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
