#!/bin/bash

# Test: -gfnff.param_json overrides of chi_eeq / gam_eeq / cnf_eeq reach the Phase-2 energy (F1.12 correction)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 10, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md, section "F1.12 correction"
#
# Before the correction both EEQ solves took the override, the Phase-2 energy terms EN = -q.x and Self the built-in
# values (GFNFF::getEEQParameters). Checks, all -sp, revgfnff unless noted:
#   a. override with the built-in values == no override (md5 of the -dump_gradient file: energy + gradient), 3 structures
#      (+ plain gfnff on one)
#   b. element present only as a monatomic ion (own fragment, Phase-1 charge fixed by the constraint, so the parameter
#      acts on Phase 2 only): central difference dE/dp == analytic Phase-2 term at the stationary charges
#      (chi: q, gam: q^2/2, cnf: -q sqrt(CN), q and CN from -gfnff.dump_charges), 3 structures x 3 kinds, |diff| < 1e-7
#   c. chi of every element present shifted by +-c: charges unchanged, so dE/dc == total charge, 3 charged structures
#   d. one-fragment structures with chi/gam/cnf of one element overridden: Coulomb component == e_coulomb_phase2 of
#      the EEQ solver dump (the solver's energy of its own solution, < 1e-7 Eh), 3 structures
#   e. FD gate of the assembled surface with chi/gam/cnf overrides of every element present (-dump_gradient vs central
#      differences of -sp energies, h = 1e-4 A, max |g - g_fd| < 1e-6 Eh/A), 3 charged structures

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 26: param_json chi/gam/cnf overrides in the Phase-2 energy (F1.12 correction)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, json, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
# built-in EEQ parameters (gfnff_par.h): Z -> (chi, gam, cnf, alpha)
DEF = {1: (1.227054, -0.448428, 0.008904, 0.585069), 6: (1.311555, -0.025895, 0.031779, 0.90343),
       7: (1.528485, -0.02728, 0.132184, 1.278388), 8: (1.691201, -0.031236, 0.157353, 0.905347),
       9: (1.456784, -0.159892, 0.06412, 1.067014), 17: (1.312474, -0.064093, 0.014212, 1.593532)}
KI = {"chi_eeq": 0, "gam_eeq": 1, "cnf_eeq": 2, "alpha_eeq": 3}
Q = {"ahb21-fluoride-water": -1, "ahb21-chloride-water": -1, "fluoride-ch3cl.sn2-complex": -1, "hydronium-water.hh1.00": 1,
     "water27-ohm-h2o6": -1, "ammonium.ideal-td": 1, "methanol": 0}
SYM = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "Cl": 17}
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail, flush=True)
    if not ok:
        fails += 1

def read_xyz(sid):
    L = open(sid + ".xyz").read().splitlines()
    n = int(L[0]); at = []
    for l in L[2:2 + n]:
        p = l.split(); at.append((p[0], [float(x) for x in p[1:4]]))
    return at

def write_xyz(at):
    return f"{len(at)}\n\n" + "".join(f"{s} {x[0]:.10f} {x[1]:.10f} {x[2]:.10f}\n" for s, x in at)

def pj(ov):
    t = {}
    for (k, z), v in sorted(ov.items()):
        t.setdefault(k, {})[str(z)] = v
    return json.dumps({"tables": t}) if t else None

def sp(sid, ov=None, method="revgfnff", geom=None, verb="0"):
    d = tempfile.mkdtemp()
    try:
        if geom is None: shutil.copy(sid + ".xyz", os.path.join(d, "s.xyz"))
        else: open(os.path.join(d, "s.xyz"), "w").write(geom)
        cmd = [B, "-sp", "s.xyz", "-method", method, "-charge", str(Q[sid]), "-threads", "1", "-no_bmt", "-verbosity", verb,
               "-gfnff.cache_topology", "false", "-dump_gradient", "g.txt", "-gfnff.dump_charges", "true"]
        p = pj(ov or {})
        if p: cmd += ["-gfnff.param_json", p]
        r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
        g = os.path.join(d, "g.txt")
        if not os.path.exists(g): return None
        raw = open(g, "rb").read()
        E = float(re.search(rb"energy (\S+) Eh", raw).group(1))
        G = [[float(x) for x in l.split()] for l in raw.decode().splitlines() if l.strip() and not l.startswith("#")]
        dumps = sorted(f for f in os.listdir(d) if f.startswith("charges_dump_N"))
        D = json.load(open(os.path.join(d, dumps[0]))) if dumps else None
        m = re.search(r"Coulomb\s+([-+]?\d+\.\d+)\s", re.sub(r"\x1b\[[0-9;]*m", "", r.stdout))
        return {"E": E, "G": G, "D": D, "md5": hashlib.md5(raw).hexdigest(), "coul": float(m.group(1)) if m else None}
    finally:
        shutil.rmtree(d, ignore_errors=True)

def elements(sid):
    return sorted({SYM[s] for s, _ in read_xyz(sid)})

# a. unchanged values
for sid, meth in [("ahb21-fluoride-water", "revgfnff"), ("water27-ohm-h2o6", "revgfnff"), ("methanol", "revgfnff"), ("water27-ohm-h2o6", "gfnff")]:
    ov = {(k, z): DEF[z][KI[k]] for z in elements(sid) for k in KI}
    r0 = sp(sid, None, meth); r1 = sp(sid, ov, meth)
    check(f"a. override with built-in values == none ({sid}, {meth})", r0 is not None and r1 is not None and r0["md5"] == r1["md5"],
          f"{r0 and r0['md5'][:12]} vs {r1 and r1['md5'][:12]}")

# b. monatomic ion: central difference vs analytic Phase-2 term
def analytic(D, kind, z):
    s = 0.0
    for a in D["atoms"]:
        if a["Z"] == z:
            q = a["q_phase2"]
            s += {"chi_eeq": q, "gam_eeq": 0.5 * q * q, "cnf_eeq": -q * max(a["cn"], 0.0) ** 0.5}[kind]
    return s
for sid, z in [("ahb21-fluoride-water", 9), ("fluoride-ch3cl.sn2-complex", 9), ("ahb21-chloride-water", 17)]:
    for kind in ("chi_eeq", "gam_eeq", "cnf_eeq"):
        p0 = DEF[z][KI[kind]] * 1.05; h = 1e-4 * abs(p0)
        rp = sp(sid, {(kind, z): p0 + h}); rm = sp(sid, {(kind, z): p0 - h}); r0 = sp(sid, {(kind, z): p0})
        ok = None not in (rp, rm, r0) and r0["D"] is not None
        fd = (rp["E"] - rm["E"]) / (2 * h) if ok else float("nan"); an = analytic(r0["D"], kind, z) if ok else float("nan")
        check(f"b. dE/d{kind}[{z}] central difference == analytic ({sid})", ok and abs(fd - an) < 1e-7 and abs(an) > 1e-4,
              f"fd {fd:.10f} analytic {an:.10f} diff {fd - an:.1e}")

# c. uniform chi shift
for sid in ["hydronium-water.hh1.00", "water27-ohm-h2o6", "ammonium.ideal-td"]:
    c = 0.01; zs = elements(sid)
    rp = sp(sid, {("chi_eeq", z): DEF[z][0] + c for z in zs}); rm = sp(sid, {("chi_eeq", z): DEF[z][0] - c for z in zs})
    fd = (rp["E"] - rm["E"]) / (2 * c) if rp and rm else float("nan")
    check(f"c. uniform chi shift: dE/dc == total charge {Q[sid]} ({sid})", abs(fd - Q[sid]) < 1e-7, f"fd {fd:.10f}")

# d. Coulomb component vs the solver's own Phase-2 energy
# (one fragment only: with several charged fragments the energy is a variant blend and the dump holds one solve)
for sid, z in [("hydronium-water.hh1.00", 8), ("ammonium.ideal-td", 7), ("methanol", 8)]:
    ov = {(k, z): DEF[z][KI[k]] * f for k, f in (("chi_eeq", 1.02), ("gam_eeq", 1.5), ("cnf_eeq", 1.3))}
    r = sp(sid, ov, verb="2")
    ok = r is not None and r["coul"] is not None and r["D"] is not None
    check(f"d. Coulomb component == EEQ e_coulomb_phase2 with element {z} overridden ({sid})", ok and abs(r["coul"] - r["D"]["e_coulomb_phase2"]) < 1e-7,
          f"{r['coul']:.10f} vs {r['D']['e_coulomb_phase2']:.10f}" if ok else "missing output")

# e. FD gate of the assembled surface with overrides
h = 1e-4
for sid in ["ahb21-fluoride-water", "hydronium-water.hh1.00", "water27-ohm-h2o6"]:
    ov = {}
    for z in elements(sid):
        ov[("chi_eeq", z)] = DEF[z][0] * 1.03; ov[("gam_eeq", z)] = DEF[z][1] * 1.3; ov[("cnf_eeq", z)] = DEF[z][2] * 1.3
    at = read_xyz(sid)
    r0 = sp(sid, ov, geom=write_xyz(at))
    worst = 0.0
    for i in range(len(at)):
        for k in range(3):
            e = []
            for s in (1, -1):
                a2 = [(sy, list(x)) for sy, x in at]; a2[i][1][k] += s * h
                e.append(sp(sid, ov, geom=write_xyz(a2))["E"])
            worst = max(worst, abs((e[0] - e[1]) / (2 * h) - r0["G"][i][k]))
    check(f"e. FD gate with chi/gam/cnf overrides ({sid}, h = 1e-4 A)", worst < 1e-6, f"max |g - g_fd| {worst:.1e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
