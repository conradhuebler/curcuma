#!/bin/bash

# Test: -gfnff.frag_charge_counterion (opt-in): isolated halogen / alkali atoms placed as closed-shell ions
#       (docs/REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md, test_cases/revgfnff_q55/PREREG.md)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - AI-generated, machine-tested; human production testing pending
#
# chain_cl2 = neutral library cluster: PDMAEMA dimer with two N-H+ (chain +2), 24 H2O, 2 Cl- (182 atoms).
# Without the switch a neutral system gets no placement at all (every fragment 0).
#
#   1. OFF      - default == -gfnff.frag_charge_counterion false, byte-identical energy + gradient dump (gfnff, revgfnff).
#   2. ON       - the rule's log line appears, both Cl carry -1.00 +- 0.01, the energy differs from OFF (liveness).
#   3. NO ION   - H3O+(H2O)2 (no halogen / alkali atom): ON is byte-identical to OFF.
#   4. FD       - ON: analytic gradient of one Cl against central differences (h = 1e-4 A), |diff| < 1e-6 Eh/A.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 39: frag_charge_counterion"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
ON = ["-gfnff.frag_charge_counterion", "true"]
fails = 0

def rd(p):
    L = open(p).read().split("\n"); n = int(L[0])
    return [(l.split()[0], *map(float, l.split()[1:4])) for l in L[2:2 + n]]

def sp(frame, charge, method, extra, verbosity=0):
    """One single point in a fresh directory; returns (energy, gradient text, gradient rows, charges, stdout)."""
    d = tempfile.mkdtemp()
    try:
        with open(os.path.join(d, "s.xyz"), "w") as f:
            f.write(f"{len(frame)}\n\n" + "".join(f"{a[0]} {a[1]:.10f} {a[2]:.10f} {a[3]:.10f}\n" for a in frame))
        cmd = [B, "-sp", "s.xyz", "-method", method, "-gfnff.cache_topology", "false", "-charge", str(charge), "-threads", "1",
               "-verbosity", str(verbosity), "-no_bmt", "-dump_gradient", "g.txt", "-dump_atomic_charges", "q.txt"] + extra
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        g = open(os.path.join(d, "g.txt")).read() if os.path.exists(os.path.join(d, "g.txt")) else None
        e, rows, q = None, [], []
        for l in (g or "").splitlines():
            if l.startswith("# energy"): e = float(l.split()[2])
            elif l.strip() and not l.startswith("#"):
                try: rows.append([float(x) for x in l.split()[-3:]])
                except ValueError: pass
        if os.path.exists(os.path.join(d, "q.txt")):
            for l in open(os.path.join(d, "q.txt")):
                if l.strip() and not l.startswith("#"):
                    try: q.append(float(l.split()[-1]))
                    except ValueError: pass
        return e, g, rows, q, p.stdout + p.stderr
    finally:
        shutil.rmtree(d, ignore_errors=True)

def check(name, ok, msg):
    global fails
    print(("PASS " if ok else "FAIL ") + f"{name}: {msg}", flush=True)
    if not ok: fails += 1

chain = rd("chain_cl2.xyz"); h3o = rd("h3op_h2o2.xyz")
cl = [i for i, a in enumerate(chain) if a[0] == "Cl"]
assert len(chain) == 182 and len(cl) == 2
for method in ("gfnff", "revgfnff"):
    e0, g0 = sp(chain, 0, method, [])[:2]
    e0x, g0x = sp(chain, 0, method, ["-gfnff.frag_charge_counterion", "false"])[:2]
    check(f"{method} off: default == explicit false", g0 is not None and g0 == g0x, "dumps identical" if g0 == g0x else "dumps DIFFER")
    e1, g1, rows1, q1, out1 = sp(chain, 0, method, ON, verbosity=2)
    check(f"{method} on: rule line in the log", "frag_charge_counterion: atomic ions pre-assigned" in out1, "found" if "pre-assigned" in out1 else "missing")
    okq = len(q1) == len(chain) and all(abs(q1[i] + 1.0) <= 0.01 for i in cl)
    check(f"{method} on: Cl charges -1.00 +- 0.01", okq, str([round(q1[i], 4) for i in cl]) if q1 else "no charges")
    check(f"{method} on: energy differs from off (liveness)", None not in (e0, e1) and abs(e1 - e0) > 1e-3, f"dE = {(e1 - e0) if None not in (e0, e1) else None} Eh")
    ea, ga = sp(h3o, 1, method, [])[:2]
    eb, gb = sp(h3o, 1, method, ON)[:2]
    check(f"{method} no ion: on == off", ga is not None and ga == gb, "dumps identical" if ga == gb else "dumps DIFFER")
    if method == "gfnff" and rows1:
        i, h = cl[0], 1e-4
        worst = 0.0
        for c in range(3):
            ep = []
            for s in (+1, -1):
                fr = [list(a) for a in chain]; fr[i][1 + c] += s * h
                ep.append(sp([tuple(a) for a in fr], 0, method, ON)[0])
            worst = max(worst, abs(rows1[i][c] - (ep[0] - ep[1]) / (2 * h)))
        check("gfnff on: FD gradient of one Cl", worst < 1e-6, f"max |g - g_FD| = {worst:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
