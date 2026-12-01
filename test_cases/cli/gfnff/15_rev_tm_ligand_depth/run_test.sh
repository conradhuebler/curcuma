#!/bin/bash
# Dec 1, 2026: pinned to -gfnff.rev_preset b0 (preset of 7160a2e3); this test checks single switches and values recorded on that basis

# Test: revgfnff transition-metal ligand depth prototype (rev_tm_x_depth, rev_tm_l_depth; opt-in)
# docs/REV_GFNFF_STAGE3A.md section 2.11
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probes: MOR41 PR05 (Mn(CO)5 formyl: one X-type Mn-C bond, five Mn-CO L-type bonds), dimethyl ether (no metal).
#   1. default revgfnff with both PARAMs set to 0 == default (bitwise)
#   2. dimethyl ether: D_X 46.5 and D_L 10 change nothing (no transition metal; bitwise)
#   3. PR05: E(D_X 46.5) - E(default) = -46.5 kcal/mol (one X valence, every bond below the switch: a constant)
#   4. PR05: E(D_L 10) - E(default) = -5 * 10 kcal/mol (five sigma L valences)
#   5. the depth carries no force below the switch: |g(on) - g(off)| < 1e-10 Eh/A
#   6. PR05 with the formyl group pulled 0.3 A away from Mn (Mn-C in the switch region, topology of the equilibrium
#      geometry kept in batch mode): Richardson central differences (h 1e-3 A) of the six components of Mn and the
#      formyl C against the analytic gradient, D_X 46.5; the energy change there is below -46.5 (Morse tail of depth D)
#   7. plain gfnff ignores the PARAMs (bitwise); 8. a depth outside [-50, 200] kcal/mol is an error (nonzero exit)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 15: revgfnff transition-metal ligand depth"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import json, os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
EH2KCAL = 627.5094740631
fails = 0

def sp(xyz, method, extra, grad=False, coords=None):
    d = tempfile.mkdtemp()
    if coords is None:
        shutil.copy(os.path.abspath(xyz), os.path.join(d, "s.xyz"))
    else:
        with open(os.path.join(d, "s.xyz"), "w") as f:
            f.write(f"{len(coords)}\n\n" + "".join(f"{e} {x:.10f} {y:.10f} {z:.10f}\n" for e, (x, y, z) in coords))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-gfnff.rev_preset", "b0", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra + (["-dump_gradient", "g.txt"] if grad else [])
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", r.stdout)
    g, eg = None, None
    if grad and os.path.exists(os.path.join(d, "g.txt")):
        t = open(os.path.join(d, "g.txt")).read().splitlines()
        eg = float(re.search(r"energy\s+(-?[\d.eE+-]+)\s+Eh", t[1]).group(1))
        g = [float(v) for l in t[2:] for v in l.split()]
    shutil.rmtree(d, ignore_errors=True)
    return (m.group(1) if m else None), g, r.returncode, eg

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

PR, DME = "mor41-pr05.xyz", "dimethyl-ether.xyz"
X = ["-gfnff.rev_tm_x_depth", "46.5"]
LL = ["-gfnff.rev_tm_l_depth", "10"]
p_def, g_def, _, _ = sp(PR, "revgfnff", [], grad=True)
p_00, _, _, _ = sp(PR, "revgfnff", ["-gfnff.rev_tm_x_depth", "0", "-gfnff.rev_tm_l_depth", "0"])
p_x, g_x, _, _ = sp(PR, "revgfnff", X, grad=True)
p_l, _, _, _ = sp(PR, "revgfnff", LL)
d_def, _, _, _ = sp(DME, "revgfnff", [])
d_on, _, _, _ = sp(DME, "revgfnff", X + LL)
gf, _, _, _ = sp(PR, "gfnff", [])
gfo, _, _, _ = sp(PR, "gfnff", X + LL)
_, _, rc_bad, _ = sp(PR, "revgfnff", ["-gfnff.rev_tm_x_depth", "300"])
vals = [p_def, p_00, p_x, p_l, d_def, d_on, gf, gfo]
if None in vals or g_def is None or g_x is None:
    check("all single points ran", False, str(vals))
    sys.exit(1)
check("both PARAMs 0 == default (bitwise)", p_00 == p_def, f"{p_00} vs {p_def}")
check("dimethyl ether: no transition metal, unchanged (bitwise)", d_on == d_def, f"{d_on} vs {d_def}")
de = (float(p_x) - float(p_def)) * EH2KCAL
check("PR05: one X valence", abs(de + 46.5) < 1e-4, f"{de:.6f} vs -46.5 kcal/mol")
dl = (float(p_l) - float(p_def)) * EH2KCAL
check("PR05: five L valences", abs(dl + 50.0) < 1e-4, f"{dl:.6f} vs -50.0 kcal/mol")
dg = max(abs(a - b) for a, b in zip(g_def, g_x))
check("no force from the depth below the switch", dg < 1e-10, f"max |dg| = {dg:.2e} Eh/A")
# FD gate (assembled surface) with the Mn-C(formyl) bond in the switch region. A fresh -sp on the stretched geometry
# no longer perceives that bond (lost beyond +0.25 A), so the frames run as one batch with the topology of frame 0
# (the equilibrium geometry) kept, as in an MD: frame 1 = formyl pulled 0.3 A along +y (u ~ 0.26), then +-h, +-2h.
L = open(PR).read().splitlines(); n = int(L[0].split()[0])
C0 = [(l.split()[0], [float(v) for v in l.split()[1:4]]) for l in L[2:2 + n]]
C = [(e, list(c)) for e, c in C0]
for a in (11, 12, 13):          # formyl C, O, H (0-based)
    C[a][1][1] += 0.3
h = 1e-3; comps = [(0, k) for k in range(3)] + [(11, k) for k in range(3)]
frames = [C0, C]
for a, k in comps:
    for sg in (1, -1, 2, -2):
        cc = [(e, list(c)) for e, c in C]; cc[a][1][k] += sg * h; frames.append(cc)
def batch(extra):
    d = tempfile.mkdtemp()
    with open(os.path.join(d, "f.xyz"), "w") as f:
        for fr in frames:
            f.write(f"{n}\n\n" + "".join(f"{e} {x:.10f} {y:.10f} {z:.10f}\n" for e, (x, y, z) in fr))
    cmd = [B, "-sp", "f.xyz", "-method", "revgfnff", "-gfnff.rev_preset", "b0", "-threads", "1", "-verbosity", "0", "-no_bmt", "-batch", "true",
           "-gradient", "true", "-batch_reuse_topology", "true", "-gfnff.reuse_topology_check", "false",
           "-gfnff.cache_topology", "false", "-batch_out", "o.jsonl"] + extra
    subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    R = [json.loads(l) for l in open(os.path.join(d, "o.jsonl"))] if os.path.exists(os.path.join(d, "o.jsonl")) else []
    shutil.rmtree(d, ignore_errors=True)
    return R
R = batch(X); R0 = batch([])
if len(R) != len(frames) or len(R0) != len(frames):
    check("batch frames ran", False, f"{len(R)} / {len(R0)} of {len(frames)}")
    sys.exit(1)
g = R[1]["gradient_eh_ang"]; g = [v for row in g for v in row] if isinstance(g[0], list) else g
worst = 0.0
for q, (a, k) in enumerate(comps):
    e = [R[2 + 4 * q + t]["energy_eh"] for t in range(4)]
    c1 = (e[0] - e[1]) / (2 * h); c2 = (e[2] - e[3]) / (4 * h)
    worst = max(worst, abs((4 * c1 - c2) / 3 - g[3 * a + k]))
check("FD gate (Richardson), Mn and formyl C, Mn-C in the switch region", worst < 1e-8, f"max |FD - analytic| = {worst:.2e} Eh/A")
dt0 = (R[0]["energy_eh"] - R0[0]["energy_eh"]) * EH2KCAL
dts = (R[1]["energy_eh"] - R0[1]["energy_eh"]) * EH2KCAL
check("kept topology: -46.5 at equilibrium, deeper Morse tail in the switch region", abs(dt0 + 46.5) < 1e-6 and dts < -46.5,
      f"{dt0:.6f} / {dts:.4f} kcal/mol")
check("gfnff: PARAMs ignored (bitwise)", gf == gfo, f"{gf} vs {gfo}")
check("depth outside [-50, 200] is an error", rc_bad != 0, f"exit code {rc_bad}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
