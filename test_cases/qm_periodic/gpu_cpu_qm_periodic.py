#!/usr/bin/env python3
"""Periodic native QM on CUDA (QM_PERIODIC GPU, docs/QM_PERIODIC_2026-11.md section GPU): -gpu cuda against the CPU run of
the same binary on a cell of reference.json (or reference_ks.json with --ks), energy and -dump_gradient.

  --tol-e / --tol-g   max |E_gpu - E_cpu| (Eh) and max |g_gpu - g_cpu| (Eh/Angstrom), default 1e-9
  --expect-fallback   comma list of GPU fallback categories that MUST be reported (e.g. a device memory cap); every other
                      qm_pbc* category is an error (the device path was expected to run)
  --strict            the -gpu run is made with -gpu_strict true and must stop with exit code 3 (no energy check)
Exit 77 (ctest SKIP) without the plugin next to the binary (CUDA: or without nvidia-smi); CURCUMA_TEST_GPU=sycl runs it
on Intel GPUs.
Claude Generated (Dec 2026). Plain python3.
"""
import argparse, json, os, re, shutil, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--ref", required=True)
ap.add_argument("--ks", default="")
ap.add_argument("--case", required=True)
ap.add_argument("--method", default="hf")
ap.add_argument("--extra", default="")
ap.add_argument("--tol-e", type=float, default=1e-9)
ap.add_argument("--tol-g", type=float, default=1e-9)
ap.add_argument("--expect-fallback", default="")
ap.add_argument("--strict", action="store_true")
a = ap.parse_args()

backend = os.environ.get("CURCUMA_TEST_GPU", "cuda")  # cuda | sycl (Jan 2027)
if not os.path.exists(os.path.join(os.path.dirname(os.path.abspath(a.curcuma)), "libcurcuma_%s.so" % backend)) \
        or (backend == "cuda" and not shutil.which("nvidia-smi")):
    print("SKIP: no %s plugin or device" % backend)
    sys.exit(77)

method, extra = a.method, a.extra
if a.ks:
    kref = json.load(open(a.ks))[a.case]
    ref = {"atoms": kref["atoms"], "edges": kref["edges"]}
    method = kref["method"]
    extra += " -qm.grid %s" % kref["grid"]
    if kref.get("spin") or kref.get("charge"):
        extra += " -spin %d -charge %d -qm.pbc_charged background" % (kref.get("spin", 0), kref.get("charge", 0))
else:
    ref = json.load(open(a.ref))[a.case]
tmp = tempfile.mkdtemp(prefix="qm_pbc_gpu_")
xyz = os.path.join(tmp, a.case + ".xyz")
with open(xyz, "w") as f:
    f.write("%d\nunitcell %.10f %.10f %.10f\n" % (len(ref["atoms"]), *ref["edges"]))
    for s, (x, y, z) in ref["atoms"]:
        f.write("%s %.10f %.10f %.10f\n" % (s, x, y, z))
TIGHT = ["-qm.scf_threshold", "1e-9", "-qm.scf_energy_threshold", "1e-12", "-qm.scf_gradient_threshold", "1e-8",
         "-qm.scf_gradient_threshold_tight", "1e-8"]


def run(tag, gpu):
    gf = os.path.join(tmp, "g_%s.txt" % tag)
    cmd = [a.curcuma, "-sp", xyz, "-method", method, "-no_bmt", "-verbosity", "2", "-dump_gradient", gf] + TIGHT + extra.split()
    if gpu:
        cmd += ["-gpu", backend] + (["-gpu_strict", "true"] if a.strict else [])
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
    txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
    return out.returncode, txt, gf


def grad(path):
    e, g = None, []
    for l in open(path):
        m = re.search(r"# energy (\S+) Eh", l)
        if m:
            e = float(m.group(1))
        elif l.strip() and not l.startswith("#"):
            g.append([float(x) for x in l.split()])
    return e, g


rc_g, txt_g, gf_g = run("gpu", True)
if a.strict:
    ok = rc_g == 3
    print("%s: -gpu_strict run exit %d (expected 3)" % (a.case, rc_g))
    sys.exit(0 if ok else 1)
rc_c, txt_c, gf_c = run("cpu", False)
if rc_c != 0 or rc_g != 0:
    print(txt_g[-3000:])
    print("FAIL: exit cpu %d gpu %d" % (rc_c, rc_g))
    sys.exit(1)
cats = set(re.findall(r"\d+ x (qm_pbc\w*)", txt_g))
expected = set(x for x in a.expect_fallback.split(",") if x)
allowed = {"qm_pbc_xc"} if method != "hf" else set()
unexpected = cats - expected - allowed
missing = expected - cats
e_c, g_c = grad(gf_c)
e_g, g_g = grad(gf_g)
de = abs(e_g - e_c)
dg = max(abs(x - y) for r1, r2 in zip(g_c, g_g) for x, y in zip(r1, r2))
print("%s %s: dE gpu-cpu %.3e Eh, max |dgrad| %.3e Eh/A over %d atoms; fallbacks %s" % (a.case, method, e_g - e_c, dg, len(g_c),
                                                                                       ",".join(sorted(cats)) or "none"))
if unexpected or missing:
    print("FAIL: unexpected fallbacks %s, missing %s" % (sorted(unexpected), sorted(missing)))
    sys.exit(1)
sys.exit(0 if de <= a.tol_e and dg <= a.tol_g and len(g_c) == len(g_g) else 1)
