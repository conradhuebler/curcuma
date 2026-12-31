#!/usr/bin/env python3
"""GQC-Rxn-3c (native, closed shell, exact CPU integrals) against PySCF + the reference plugin, and own FD gate.

Claude Generated (Dec 2026). AI-generated, machine-tested.
  energy_ri <case> total energy with -qm.ri jk vs the plugin's own density fitting, 3e-8 Eh (8 printed decimals)
  energy <case>    total energy (E_KS + D4 + 1-SRB) vs reference.json, 2e-8 Eh
  gradient <case>  analytic gradient (-dump_gradient, Eh/Angstrom -> Eh/Bohr) vs PySCF forces, 5e-8 Eh/Bohr
  fd               fully assembled gradient of H2O (z of O, y of H) vs central differences at h = 0.002 and 0.001 A,
                   Richardson-extrapolated, 2e-7 Eh/Bohr
  fd_ri            as fd with -qm.ri jk (erf-fitted exchange gradient)
  energy_pre, gradient_pre  with -qm.scf_pre_grid sg1 (closed shell; UKS ignores it)
  energy_ri_gpu_int8     as energy_ri_gpu with -qm.gpu_xc_emulation on, -qm.gpu_xc_int8 on, overlap auto, -qm.gpu_ri_emulation on
  energy_ri_gpu_overlap  as energy_ri_gpu with -qm.gpu_xc_overlap on (CPU RI-JK in a second host thread while V_xc runs on the device)
  energy_gpu, gradient_gpu, energy_ri_gpu  as energy/gradient/energy_ri on the device (XC and RI contractions);
                                           backend from CURCUMA_TEST_GPU (default cuda, sycl adds -gpu_strict for all)
  refuse           cosx and -qm.gpu_scf are errors, not wrong numbers
Usage: check_qm_gqc.py CURCUMA_EXE REFERENCE_JSON <check> [case]
"""
import json, os, re, subprocess, sys, tempfile

BOHR = 0.52917721067
exe, ref_file, check = sys.argv[1], sys.argv[2], sys.argv[3]
case = sys.argv[4] if len(sys.argv) > 4 else None
backend = os.environ.get("CURCUMA_TEST_GPU", "cuda")
ref = json.load(open(ref_file))["cases"]
work = tempfile.mkdtemp(prefix="qm_gqc_")


def run(atoms, charge=0, extra=(), tag="x", gradient=True, spin=0):
    xyz = os.path.join(work, tag + ".xyz")
    with open(xyz, "w") as f:
        f.write("%d\nx\n" % len(atoms) + "".join("%s %.12f %.12f %.12f\n" % tuple(a) for a in atoms))
    dump = os.path.join(work, tag + ".grad")
    cmd = [exe, "-sp", xyz, "-method", "gqc-rxn-3c", "-qm.grid", "sg3", "-qm.scf_threshold", "1e-12",
           "-verbosity", "0", "-no_bmt", "-charge", str(charge)]
    if spin:
        cmd += ["-spin", str(spin)]
    if gradient:
        cmd += ["-gradient", "-dump_gradient", dump]
    r = subprocess.run(list(cmd) + list(extra), capture_output=True, text=True, cwd=work)
    return r, dump


def energy_and_gradient(dump):
    e, g = None, []
    for line in open(dump):
        m = re.match(r"# energy (\S+)", line)
        if m:
            e = float(m.group(1))
        elif not line.startswith("#") and len(line.split()) == 3:
            g.append([float(x) * BOHR for x in line.split()])  # Eh/Angstrom -> Eh/Bohr
    return e, g


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


if check in ("energy", "gradient", "energy_gpu", "gradient_gpu", "energy_pre", "gradient_pre"):
    gpu = check.endswith("_gpu")  # XC (V_xc, XC gradient) on the device, J/K and the rest on the host
    pre = check.endswith("_pre")  # -qm.scf_pre_grid sg1: coarse-grid first SCF, same final numbers
    check = check.replace("_gpu", "").replace("_pre", "")
    c = ref[case]
    extra = ((["-gpu", backend] + (["-gpu_strict", "true"] if backend != "cuda" else []) if gpu else [])) + (["-qm.scf_pre_grid", "sg1"] if pre else [])
    r, dump = run(c["atoms"], c["charge"], extra, tag=case + ("_gpu" if gpu else "") + ("_pre" if pre else ""), spin=c.get("spin", 0))
    if not os.path.exists(dump):
        fail("no gradient dump; stdout tail: " + r.stdout[-400:])
    e, g = energy_and_gradient(dump)
    if check == "energy":
        d = abs(e - c["energy"])
        print("%s energy %.10f reference %.10f diff %.2e" % (case, e, c["energy"], d))
        sys.exit(0 if d < 2e-8 else 1)
    d = max(abs(-g[i][k] - c["forces"][i][k]) for i in range(len(g)) for k in range(3))
    print("%s gradient max diff vs PySCF %.2e Eh/Bohr" % (case, d))
    sys.exit(0 if d < 5e-8 else 1)

if check in ("energy_ri", "energy_ri_gpu", "energy_ri_gpu_overlap", "energy_ri_gpu_int8"):
    gpu = check.startswith("energy_ri_gpu")  # device RI contractions (main fit and erf fit) and device XC
    int8 = check.endswith("_int8")  # own int8 meta-GGA products with the fast combination (Dec 31 2026)
    overlap = check.endswith("_overlap")  # -qm.gpu_xc_overlap on: CPU RI-JK while the device builds V_xc (Dec 31 2026)
    c = ref[case]
    r, _ = run(c["atoms"], c["charge"], ["-qm.ri", "jk", "-verbosity", "1"] + (["-gpu", backend, "-gpu_strict", "true"] if gpu else [])
               + (["-qm.gpu_xc_overlap", "on"] if overlap else [])
               + (["-qm.gpu_xc_emulation", "on", "-qm.gpu_xc_int8", "on", "-qm.gpu_xc_overlap", "auto", "-qm.gpu_ri_emulation", "on"] if int8 else []),
               tag=case + "_ri" + ("_gpu" if gpu else "") + ("_ov" if overlap else "") + ("_i8" if int8 else ""), gradient=False, spin=c.get("spin", 0))
    m = re.search(r"gqc-rxn-3c Final Energy: (\S+) Eh", r.stdout)
    if not m:
        fail("no energy; stdout tail: " + r.stdout[-400:])
    d = abs(float(m.group(1)) - c["energy_df"])
    print("%s RI-JK energy %s reference %.10f diff %.2e (8 printed decimals)" % (case, m.group(1), c["energy_df"], d))
    sys.exit(0 if d < 3e-8 else 1)

if check in ("fd", "fd_ri"):
    case = case or "h2o"
    fd_extra = ["-qm.ri", "jk"] if check == "fd_ri" else []
    base, spin = ref[case]["atoms"], ref[case].get("spin", 0)
    r, dump = run(base, extra=fd_extra, tag="a", spin=spin)
    _, g = energy_and_gradient(dump)
    worst = 0.0
    picks = [(0, 3, "O z"), (1, 2, "H1 y")] if case == "h2o" else [(0, 1, "atom 0 x"), (1, 1, "atom 1 x")]
    for (i, k, name) in picks:
        fd = {}
        for h in (0.002, 0.001):
            en = []
            for sgn in (+1, -1):
                at = [list(a) for a in base]
                at[i][k] += sgn * h
                _, d2 = run(at, extra=fd_extra, tag="fd", spin=spin)
                en.append(energy_and_gradient(d2)[0])
            fd[h] = (en[0] - en[1]) / (2 * h) * BOHR
        rich = fd[0.001] + (fd[0.001] - fd[0.002]) / 3.0  # error ~ h^2
        diff = abs(rich - g[i][k - 1])
        worst = max(worst, diff)
        print("%s analytic %.9e FD(Richardson) %.9e diff %.2e Eh/Bohr" % (name, g[i][k - 1], rich, diff))
    sys.exit(0 if worst < 2e-7 else 1)

if check == "refuse":
    h2o = ref["h2o"]["atoms"]
    for label, extra, atoms in [("-qm.exchange_method cosx", ["-qm.exchange_method", "cosx"], h2o), ("-qm.gpu_scf true", ["-qm.gpu_scf", "true"], h2o)]:
        r, dump = run(atoms, 0, extra, tag="ref", gradient=False)
        if r.returncode == 0 and "ERROR" not in r.stdout + r.stderr:
            fail(label + " was accepted")
        print("%s refused" % label)
    sys.exit(0)

fail("unknown check " + check)
